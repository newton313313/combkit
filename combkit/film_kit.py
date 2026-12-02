"""
film_kit.py —— 用 numpy + Pillow + ffmpeg 做「逐格算圖、和音樂對拍」的短片的通用零件（從 back_film 的後室 Level 0–9 影片拆出來）。

不依賴 ManimGL，也不依賴任何一個計畫的場景；畫面是 float32 的 (高, 寬, 3) 陣列（0–255），場景是 PIL 圖。

    時間     smooth、ease_out、hump（緩動）；Beats（BPM → 落在整格上的小節線、拍點）；
             loop_pos（循環拉長成固定週期、某幾圈關掉事件）；scan_events（逐格掃出事件的開始、結束）
    畫面     Screen（輸出大小、fps、以 720p 為準的像素倍率 P、座標格）；
             KeyCam（關鍵格推拉搖，縮放走對數、smootherstep）＋ clamp_cam、shake、view（場景圖 → 畫面）、to_screen、pan_of
    轉場     portal_zoom（衝進畫面裡的一扇窗）、slide（上下疊著捲過去，中間一塊板，帶動態模糊）、glitch（訊號干擾）、
             burn（雜訊門檻燒穿）、door（閃光 → 黑 → 門縫 → 開門）、lights_out（斷續 → 跳電 → 黑 → 亮起）、
             flood（水面漲上來）、sink（往下沉＋氣泡）、iris（圓形撐開）；另有 ripple、rect_mask、flash、chroma_split
    字       text_mask（一行字的灰階遮罩，可加字距）、stamp（貼上去，左／中／右對齊）
    收尾     vignette、grain、bottom_scrim
    算圖     render_chunks（分段、平行、libx264，再用 ffmpeg 接起來）、concat、replace_retry、mux、next_version
    聲音     load_audio、seg、fades、loop_to、filt、reverb、db、noise、env_arr、onset_grains、Mix（多軌、等功率聲像、
             hard_cut）、master（ebur128 量響度 → 目標 LUFS ＋ 軟限幅）、file_onsets、level_db
    字幕     srt_time、srt（檢查不重疊、照時間順序）

轉場的進度 p 都是 0 → 1；時間 T、t0、t1 是影片時刻（秒）。需要「這一格的另一關畫面」時傳 callable（只在用到時才算）。
用 back_film 的例子：combkit/back_film.py（每個 tr_* 都是三五行，把這裡的函式接上後室的場景）。

用法：python -m combkit.film_kit   只跑自我測試（不產生任何檔案）
"""
import math
import shutil
import subprocess
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

TAU = 2 * math.pi
SR = 48000


# ================================================================ 時間
def smooth(x):
    """smootherstep（Perlin）：0→1，兩端一、二階導數都是 0。x 超出 [0, 1] 會先截斷。"""
    x = min(1.0, max(0.0, x))
    return x * x * x * (x * (6 * x - 15) + 10)


def ease_out(x):
    x = min(1.0, max(0.0, x))
    return 1 - (1 - x) ** 3


def hump(p, k=0.6):
    """0 → 1 → 0 的包絡（sin(πp)^k），轉場中間最強。"""
    return math.sin(math.pi * min(1.0, max(0.0, p))) ** k


def hexrgb(h):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


class Beats:
    """音樂的時間格：bpm、第一個強拍在影片裡的時刻 downbeat、每小節幾拍。bar(k) 四捨五入到 0.1 毫秒。"""

    def __init__(self, bpm, downbeat, fps=30, per_bar=4):
        self.beat = 60.0 / bpm
        self.bar_len = self.beat * per_bar
        self.downbeat, self.fps = downbeat, fps

    def bar(self, k):
        return round(self.downbeat + self.bar_len * k, 4)

    def on_frame(self, t):
        return abs(t * self.fps - round(t * self.fps)) < 1e-6

    def on_beat(self, t):
        u = (t - self.downbeat) / self.beat
        return abs(u - round(u)) < 1e-6

    def snap_downbeat(self, approx, music_at=0.0):
        """把音樂的起點 music_at 挪最少的量（不到半格），讓 approx（強拍在檔案裡的時刻）+ 起點落在整格上。回傳新的 music_at。"""
        t = approx + music_at
        return music_at + (round(t * self.fps) / self.fps - t)


def loop_pos(T, start, period, phase=0.0, on=None):
    """循環動畫在影片時刻 T 的位置 t ∈ [0, 1)。on：只有這幾圈（0 起算）保留事件，其餘圈回傳 t + 1
    （畫面函式用 0.55 <= t < 0.72 這種判斷事件，t + 1 就不成立；週期 1 的部分不受影響）。"""
    u = (T - start) / period + phase + 1e-7
    n = math.floor(u)
    tf = u - n
    if on is not None and n not in on:
        return tf + 1.0
    return tf


def scan_events(flag, a, b, fps=30):
    """逐格掃過 [a, b]，flag(T) 為真的每一段 → ((開始, 結束), …)；畫面、音效、字幕都照這張表就會同一格。"""
    out, on, t_on = [], False, None
    for i in range(int(math.ceil(a * fps)), int(b * fps) + 1):
        T = i / fps
        f = bool(flag(T))
        if f and not on:
            t_on = T
        if on and not f:
            out.append((round(t_on, 4), round(T, 4)))
        on = f
    if on:
        out.append((round(t_on, 4), round(b, 4)))
    return tuple(out)


# ================================================================ 畫面
class Screen:
    """輸出畫面：ow×oh、fps；P(v) 把「720p 的像素數」換成這個解析度（ref_w=1280）。fw：畫面寬幾個單位（高 = fw·oh/ow）。"""

    def __init__(self, ow=1280, oh=720, fps=30, ref_w=1280, fw=8 * 16 / 9):
        self.ow, self.oh, self.fps, self.fw = ow, oh, fps, fw
        self.px = ow / ref_w
        self.uo = ow / fw
        self._grid = None

    def P(self, v):
        return v * self.px

    @property
    def grid(self):
        if self._grid is None:
            yy, xx = np.mgrid[0:self.oh, 0:self.ow].astype(np.float32)
            self._grid = (xx, yy)
        return self._grid

    @property
    def xx(self):
        return self.grid[0]

    @property
    def yy(self):
        return self.grid[1]

    def black(self):
        return np.zeros((self.oh, self.ow, 3), np.float32)


class KeyCam:
    """攝影機關鍵格 [(時刻, 縮放, 中心 x, 中心 y), …]（畫面單位）；兩格之間縮放走對數、位置走 smootherstep。"""

    def __init__(self, keys):
        self.keys = list(keys)

    def at(self, T):
        keys = self.keys
        if T <= keys[0][0]:
            return keys[0][1:]
        if T >= keys[-1][0]:
            return keys[-1][1:]
        i = max(j for j in range(len(keys) - 1) if keys[j][0] <= T)
        (t0, z0, x0, y0), (t1, z1, x1, y1) = keys[i], keys[i + 1]
        p = smooth((T - t0) / (t1 - t0))
        z = math.exp(math.log(z0) + (math.log(z1) - math.log(z0)) * p)
        return z, x0 + (x1 - x0) * p, y0 + (y1 - y0) * p


def clamp_cam(z, cx, cy, half_w, half_h):
    """中心限制在場景內（z ≥ 1 時看不到場景外面）。half_w、half_h：場景的半寬、半高（畫面單位）。"""
    mx, my = half_w * (1 - 1 / z), half_h * (1 - 1 / z)
    return z, max(-mx, min(mx, cx)), max(-my, min(my, cy))


def shake(T, t0, amp, tau, seed, fps=30):
    """從 t0 起指數衰減的震動 (dx, dy)；每格換一次亂數（同一格永遠一樣）。"""
    if T < t0:
        return 0.0, 0.0
    a = amp * math.exp(-(T - t0) / tau)
    r = np.random.default_rng(seed + int((T - t0) * fps))
    return a * r.uniform(-1, 1), a * r.uniform(-1, 1)


def view(src, z, cx, cy, ow, oh, us, fill=(0, 0, 0)):
    """場景圖 src 在縮放 z、中心 (cx, cy)（畫面單位；us＝場景每單位幾像素）下的 ow×oh 畫面（PIL）。
    框在場景內：一次 BICUBIC 裁切縮放；框超出場景（z < 1）：先 LANCZOS 縮小再仿射、四周補 fill。"""
    SW, SH = src.size
    X, Y = SW / 2 + cx * us, SH / 2 - cy * us
    hw, hh = SW / (2 * z), SH / (2 * z)
    box = (X - hw, Y - hh, X + hw, Y + hh)
    if box[0] >= -1e-6 and box[1] >= -1e-6 and box[2] <= SW + 1e-6 and box[3] <= SH + 1e-6:
        box = (max(0.0, box[0]), max(0.0, box[1]), min(float(SW), box[2]), min(float(SH), box[3]))
        return src.resize((ow, oh), Image.BICUBIC, box=box)
    k = ow * z / SW
    if k < 1:
        sm = src.resize((max(1, round(SW * k)), max(1, round(SH * k))), Image.LANCZOS)
        kx, ky = sm.width / SW, sm.height / SH
        a, e = kx / k, ky / k
        return sm.transform((ow, oh), Image.AFFINE, (a, 0, X * kx - ow / 2 * a, 0, e, Y * ky - oh / 2 * e), resample=Image.BICUBIC, fillcolor=fill)
    a = 1 / k
    return src.transform((ow, oh), Image.AFFINE, (a, 0, X - ow / 2 * a, 0, a, Y - oh / 2 * a), resample=Image.BICUBIC, fillcolor=fill)


def arr(im):
    return np.asarray(im, np.float32)


def to_screen(z, cx, cy, x, y, scr):
    """場景座標 (x, y) 在攝影機 (z, cx, cy) 下的畫面像素位置。"""
    return scr.ow / 2 + (x - cx) * scr.uo * z, scr.oh / 2 - (y - cy) * scr.uo * z


def pan_of(z, cx, cy, x, scr, lim=0.9):
    """場景 x 在畫面上的左右位置 → 聲像 −lim…+lim（音效跟著東西走）。"""
    return max(-lim, min(lim, (to_screen(z, cx, cy, x, 0, scr)[0] - scr.ow / 2) / (scr.ow / 2)))


# ================================================================ 畫面效果
def rect_mask(scr, x0, y0, x1, y1, f=1.5):
    """矩形遮罩（邊緣 f 個 720p 像素的柔邊），(高, 寬, 1)。"""
    f = scr.P(f)
    xx, yy = scr.grid
    mx = np.clip((xx - x0) / f, 0, 1) * np.clip((x1 - xx) / f, 0, 1)
    my = np.clip((yy - y0) / f, 0, 1) * np.clip((y1 - yy) / f, 0, 1)
    return (mx * my)[..., None]


def flash(out, a):
    """往白色推 a（0–1）。"""
    return out + (255 - out) * a


def chroma_split(out, s):
    """紅往右、藍往左各 s 像素（原地改）。"""
    if s:
        out[..., 0] = np.roll(out[..., 0], s, axis=1)
        out[..., 2] = np.roll(out[..., 2], -s, axis=1)
    return out


def ripple(img, T, amp, scr, l1=64, l2=23, w1=6.0, w2=-4.0):
    """水波折射：每一列左右錯開（兩個正弦，波長 l1、l2 個 720p 像素），整數像素的 gather。amp < 0.3 時原樣回傳。"""
    if amp < 0.3:
        return img
    OH, OW = img.shape[:2]
    yy = np.arange(OH)
    amp = scr.P(amp)
    dx = (amp * np.sin(TAU * yy / scr.P(l1) + w1 * T) + 0.5 * amp * np.sin(TAU * yy / scr.P(l2) + w2 * T)).astype(np.int32)
    idx = np.clip(np.arange(OW)[None, :] + dx[:, None], 0, OW - 1)
    return img[yy[:, None], idx]


def vignette(scr, k=0.30, ax=0.8, ay=0.6, pw=1.3, cap=1.6):
    """暗角乘數 (高, 寬, 1)。"""
    xx, yy = scr.grid
    OW, OH = scr.ow, scr.oh
    r2 = ((xx - OW / 2) / (OW / 2)) ** 2 * ax + ((yy - OH / 2) / (OH / 2)) ** 2 * ay
    return (1 - k * np.clip(r2, 0, cap) ** pw)[..., None].astype(np.float32)


def bottom_scrim(scr, y0=470, h=190, x_fade=640):
    """字幕的底（0–1）：從 y0 往下 h 漸濃，右半邊淡一半。乘上不透明度後用 out·(1−s) + 顏色·s 疊。"""
    xx, yy = scr.grid
    P = scr.P
    g = np.clip((yy - P(y0)) / P(h), 0, 1) * (1 - 0.5 * np.clip((xx - P(x_fade)) / P(x_fade), 0, 1))
    return g[..., None].astype(np.float32)


def grain(scr, i, sigma=2.2, seed=99):
    """第 i 格的底片顆粒（每格固定）。"""
    return np.random.default_rng(i + seed).normal(0, sigma, (scr.oh, scr.ow, 1)).astype(np.float32)


# ================================================================ 轉場
def portal_zoom(view_a, view_b, p, dur, scr, hx, hy, z0, R, kB, shutter=0.6, samples=8, fade=0.3):
    """衝進 A 畫面裡的一扇窗（中心在畫面中央、半寬 hx、半高 hy 個「單位」，在縮放 1 時）：
    縮放 z0·R^(p²) 越衝越快，窗裡是 B（B 的縮放 = A 的縮放 × kB）；最快時取 samples 個子格做動態模糊（快門 shutter 格）。
    view_a(z)、view_b(z)：回傳那個縮放下的畫面（PIL 或陣列）。R = 窗撐滿畫面所需的倍率。"""
    OW, OH, FPS = scr.ow, scr.oh, scr.fps
    ns = 1 + int((samples - 1) * p * p)
    acc = 0
    for j in range(ns):
        pj = max(0.0, p - (shutter / FPS / dur) * (j / (ns - 1) if ns > 1 else 0))
        zA = z0 * R ** (pj * pj)
        A = arr(view_a(zA))
        Bv = arr(view_b(zA * kB))
        w, h = hx * scr.uo * zA, hy * scr.uo * zA
        m = rect_mask(scr, OW / 2 - w, OH / 2 - h, OW / 2 + w, OH / 2 + h) * smooth(p / fade)
        acc = acc + A * (1 - m) + Bv * m
    return acc / ns


def floor_slab(scr, c0, c1, line, gap=110, dim=0.55, line_k=0.8, line_w=1):
    """slide 用的「樓板」：高 gap 個 720p 像素，c0 → c1 的漸層（調暗 dim），中間一條 line 色的細線。"""
    gap = int(scr.P(gap))
    slab = np.zeros((gap, scr.ow, 3), np.float32)
    c0, c1 = np.array(c0, np.float32), np.array(c1, np.float32)
    for j in range(gap):
        u = j / (gap - 1)
        slab[j] = (c0 * (1 - u) + c1 * u) * dim
    slab[gap // 2 - int(scr.P(line_w)): gap // 2 + int(scr.P(line_w))] = np.array(line, np.float32) * line_k
    return slab


def slide(A, B, p, dur, scr, slab, shutter=0.5, blur_px=3, max_samples=9):
    """A 在上、slab、B 在下，整疊往上捲（smootherstep）；按半格快門裡移動的像素數取樣做垂直動態模糊。"""
    OH = scr.oh
    stack = np.concatenate([A, slab, B], 0)
    total = OH + len(slab)
    off = smooth(p) * total
    v = (smooth(p + shutter / scr.fps / dur) - smooth(p)) * total
    ns = max(1, min(max_samples, int(abs(v) / scr.P(blur_px)) + 1))
    out = 0
    for k in range(ns):
        o = int(round(off - v * k / ns))
        o = max(0, min(total, o))
        out = out + stack[o:o + OH]
    return out / ns


def glitch(A, B, p, scr, seed):
    """訊號干擾：水平條紋各自錯位、RGB 分離、方塊錯位、掃描線、雜訊；條紋一條條換成 B。
    seed 決定亂數（例如 frame // 2：每 2 格換一次）；強度 = hump(p)。"""
    P, OW, OH = scr.P, scr.ow, scr.oh
    I = hump(p)
    rng = np.random.default_rng(seed)
    out = np.empty_like(A)
    y = 0
    pb = smooth((p - 0.1) / 0.8)
    while y < OH:
        h = int(P(int(rng.integers(6, 48))))
        src = B if rng.random() < pb else A
        dx = int(P(rng.normal(0, 70 * I))) if rng.random() < 0.6 else 0
        out[y:y + h] = np.roll(src[y:y + h], dx, axis=1)
        y += h
    chroma_split(out, int(round(P(12) * I)))
    for _ in range(int(6 * I)):
        bw, bh = int(P(int(rng.integers(60, 300)))), int(P(int(rng.integers(10, 60))))
        x0, y0 = int(rng.integers(0, OW - bw)), int(rng.integers(0, OH - bh))
        out[y0:y0 + bh, x0:x0 + bw] = np.roll(out[y0:y0 + bh, x0:x0 + bw], int(P(int(rng.integers(-80, 80)))), axis=1)
    if I > 0.3:
        out[::2] *= 1 - 0.18 * I
    out += rng.normal(0, 22 * I, (OH, OW, 1)).astype(np.float32)
    return out


def burn_field(scr, seeds=(34, 35), coarse=(27, 48), fine=(90, 160), k_fine=0.45):
    """burn 用的雜訊場：兩層放大的亂數 → 排名 → [0, 1) 均勻分布（門檻等速走過）。每個解析度算一次就好。"""
    def up(seed, shape):
        return np.array(Image.fromarray((np.random.default_rng(seed).random(shape) * 255).astype(np.uint8)).resize((scr.ow, scr.oh), Image.BICUBIC), np.float32)
    v = up(seeds[0], coarse) + k_fine * up(seeds[1], fine)
    return (np.argsort(np.argsort(v.ravel())).reshape(scr.oh, scr.ow) / (scr.ow * scr.oh)).astype(np.float32)


def burn(A, B, p, field, glow, w=0.035, core=(255, 250, 235)):
    """門檻掃過雜訊場 field，燒到的地方露出 B；燒的邊緣是 glow 色、最中心接近白。"""
    th = -w + (1 + 2 * w) * smooth(p)
    mB = np.clip((th - field) / 0.004, 0, 1)[..., None]
    edge = np.clip(1 - np.abs(field - th) / w, 0, 1) ** 2
    glow = np.array(glow, np.float32)
    core = np.array(core, np.float32)
    out = A * (1 - mB) + B * mB
    e = edge[..., None]
    return out + (glow * 0.9) * e + (core - glow * 0.9) * (e ** 4) * 0.8


def door(shot_a, shot_b, T, t_flash, t_open, t_end, scr, warm, crack=0.5):
    """閃光（t_flash）→ A 暗掉 → t_open − crack 起門縫透光 → t_open 門往兩邊打開到 t_end，門後是 B；門框一圈 warm 色的光。
    shot_a(T)、shot_b(T)：那一格的畫面陣列。"""
    P, OW = scr.P, scr.ow
    if T < t_open - crack:
        A = shot_a(T)
        fl = 0.75 * math.exp(-max(0.0, T - t_flash) / 0.10) if T >= t_flash else 0.0
        k = math.exp(-max(0.0, T - (t_flash + 0.15)) / 0.22)
        return A * k + (255 - A * k) * fl
    Bv = shot_b(T)
    if T < t_open:
        hw = P(1.0 + 2.0 * smooth((T - (t_open - crack)) / crack))
        gain = 1.4
    else:
        hw = P(3.0) + (OW / 2 + P(40)) * ease_out((T - t_open) / (t_end - t_open)) ** 1.15
        gain = 1.0 + 0.4 * (1 - smooth((T - t_open) / (t_end - t_open)))
    d = np.abs(scr.xx - OW / 2)
    m = np.clip((hw - d) / P(2.0), 0, 1)[..., None]
    warm = np.array(warm, np.float32)
    rim = (np.exp(-np.abs(d - hw) / P(10.0)) * (d > hw - P(2)))[..., None] * 0.6
    return np.clip(Bv * gain, 0, 255) * m + warm * rim


def lights_out(shot_a, shot_b, T, t0, off, t_on, t_end, scr, pattern, low=0.12, kick=1.12, kick_len=0.05):
    """燈斷斷續續：pattern = [(相對 t0 的開始, 長度), …] 每段亮度 × low，恢復時多亮一下（× kick）→ t0 + off 跳電全黑
    → t_on 起 B 從黑裡亮起，t_end 完全亮。"""
    r = T - t0
    if r < off:
        A = shot_a(T)
        k = 1.0
        for a, d in pattern:
            if a <= r < a + d:
                k = low
            elif a + d <= r < a + d + kick_len:
                k = kick
        return A * k
    if T < t_on:
        return scr.black()
    return shot_b(T) * smooth((T - t_on) / (t_end - t_on))


def flood(A, B, T, p, scr, deep, amp=7.0):
    """水面從畫面下方漲上來（兩個正弦的波面），水面以下是折射過的 B（帶一點 deep 色），水面一道白線；A 跟著變暗 25%。"""
    P, OH = scr.P, scr.oh
    B = ripple(B, T, amp, scr)
    xx, yy = scr.grid
    yw = OH + P(60) - (OH + P(160)) * smooth(p) ** 1.1
    surf = yw + P(16) * np.sin(TAU * xx[0] / P(330) - 5.2 * T) + P(7) * np.sin(TAU * xx[0] / P(97) + 3.1 * T)
    m = np.clip((yy - surf[None, :]) / P(3.0), 0, 1)[..., None]
    foam = np.exp(-np.abs(yy - surf[None, :]) / P(3.5))[..., None]
    under = B * 0.9 + np.array(deep, np.float32) * 0.1
    return A * (1 - m) * (1 - 0.25 * p) + under * m + 210 * foam * 0.55


def make_bubbles(scr, n=46, seed=78, glyphs="○◦○泡"):
    """sink 用的氣泡（字）：(x, 出發的進度, 字級, 速度, 相位, 字)。"""
    r = np.random.default_rng(seed)
    P = scr.P
    return [(P(r.uniform(40, 1240)), r.uniform(0.0, 0.7), P(r.uniform(10, 34)), P(r.uniform(260, 520)), r.uniform(0, TAU), glyphs[int(r.integers(len(glyphs)))]) for _ in range(n)]


def sink(A, B, T, p, dur, scr, bubbles, font, amp=(4, 14), shift=260, color=(225, 240, 245)):
    """往下沉：A 的水波越來越大、往上漂走並變暗，B 從下方的黑暗浮上來，一串氣泡字往上冒。font(px) → PIL 字型。"""
    P, OW, OH = scr.P, scr.ow, scr.oh
    e = smooth(p)
    A = ripple(A, T, amp[0] + amp[1] * math.sin(math.pi * p), scr)
    sh = int(P(shift) * e)
    A2 = np.zeros_like(A)
    A2[:OH - sh] = A[sh:]
    B2 = np.zeros_like(B)
    sb = int(P(shift) * (1 - e))
    B2[sb:] = B[:OH - sb]
    mB = np.clip((OH * (1.35 - 1.7 * e) - scr.yy) / -P(240.0), 0, 1)[..., None] * smooth(p / 0.85)
    out = A2 * (1 - mB) * (1 - 0.6 * e) + B2 * mB
    im = Image.new("L", (OW, OH), 0)
    d = ImageDraw.Draw(im)
    for x0, s0, sz, sp, ph, ch in bubbles:
        u = p - s0
        if u <= 0:
            continue
        y = OH + P(40) - sp * u * dur * 1.6
        x = x0 + P(14) * math.sin(ph + 9 * u)
        a = min(1.0, u * 4) * (1 - smooth((p - 0.8) / 0.2))
        if -P(40) < y < OH + P(40) and a > 0:
            d.text((x, y), ch, font=font(int(sz)), fill=int(200 * a), anchor="mm")
    m = np.asarray(im, np.float32)[..., None] / 255
    return out * (1 - m) + np.array(color, np.float32) * m


def iris(A, B, p, center, scr, warm, ring=14.0):
    """以 center（畫面像素）為圓心撐開一個圓，圓裡是 B，圓周一圈 warm 色的光；p = 1 時圓蓋過最遠的角。"""
    P, OW, OH = scr.P, scr.ow, scr.oh
    cx, cy = center
    xx, yy = scr.grid
    d = np.hypot(xx - cx, yy - cy)
    R = 1.05 * math.hypot(max(cx, OW - cx), max(cy, OH - cy)) * smooth(p) ** 1.5
    m = np.clip((R - d) / P(3.0), 0, 1)[..., None]
    rg = np.exp(-np.abs(d - R) / P(ring))[..., None] * (0.9 if R > P(2) else 0)
    return A * (1 - m) + B * m + np.array(warm, np.float32) * rg


# ================================================================ 字
def text_mask(s, font, px, spacing=0.0, pad=4.0):
    """一行字的灰階遮罩（0–1 的 numpy）：逐字排（可加字距 spacing），基線在 pad + 1.1·px。px、spacing、pad 都是輸出像素。"""
    widths = [font.getlength(ch) for ch in s]
    Wd = int(sum(widths) + spacing * (len(s) - 1) + 2 * pad)
    Ht = int(px * 1.5 + 2 * pad)
    im = Image.new("L", (Wd, Ht), 0)
    d = ImageDraw.Draw(im)
    x = pad
    for ch, cw in zip(s, widths):
        d.text((x, pad + px * 1.1), ch, font=font, fill=255, anchor="ls")
        x += cw + spacing
    return np.asarray(im, np.float32) / 255


def stamp(out, mask, x, y, rgb, a, anchor="l"):
    """把遮罩以不透明度 a、顏色 rgb 貼到 out 的 (x, y)（anchor：l 左、m 中、r 右；y 是上緣）。原地改。"""
    if a <= 0.003:
        return
    OH, OW = out.shape[:2]
    h, w = mask.shape
    x0 = int(round(x - (w / 2 if anchor == "m" else w if anchor == "r" else 0)))
    y0 = int(round(y))
    xa, ya, xb, yb = max(0, x0), max(0, y0), min(OW, x0 + w), min(OH, y0 + h)
    if xa >= xb or ya >= yb:
        return
    m = mask[ya - y0:yb - y0, xa - x0:xb - x0, None] * a
    out[ya:yb, xa:xb] = out[ya:yb, xa:xb] * (1 - m) + np.array(rgb, np.float32) * m


# ================================================================ 算圖
def replace_retry(tmp, path, tries=40, wait=0.5):
    """改名；Windows 上剛寫完的檔偶爾被防毒短暫鎖住，等一下再試。"""
    for _ in range(tries):
        try:
            Path(tmp).replace(path)
            return
        except PermissionError:
            time.sleep(wait)
    raise PermissionError(tmp)


def encode(frames, path, ow, oh, fps, crf=17, preset="medium", gop=60):
    """frames（uint8 的 (高, 寬, 3) 的 iterable）→ libx264 yuv420p 的 mp4（先寫 .part.mp4 再改名）。"""
    path = Path(path)
    tmp = Path(str(path) + ".part.mp4")
    p = subprocess.Popen(["ffmpeg", "-v", "error", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{ow}x{oh}", "-r", str(fps), "-i", "-",
                          "-c:v", "libx264", "-preset", preset, "-crf", str(crf), "-pix_fmt", "yuv420p", "-g", str(gop), str(tmp)], stdin=subprocess.PIPE)
    n = 0
    for f in frames:
        p.stdin.write(f.tobytes())
        n += 1
    p.stdin.close()
    p.wait()
    replace_retry(tmp, path)
    return n


def _chunk(job):
    k, i0, i1, path, frame_fn, ow, oh, fps, crf = job
    return k, encode((frame_fn(i) for i in range(i0, i1)), path, ow, oh, fps, crf)


def concat(files, out, list_path=None):
    """ffmpeg concat demuxer（不重新編碼）。"""
    out = Path(out)
    lst = Path(list_path or out.with_suffix(".txt"))
    lst.write_text("".join(f"file '{Path(f).as_posix()}'\n" for f in files), encoding="utf-8")
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-f", "concat", "-safe", "0", "-i", str(lst), "-c", "copy", str(out)], check=True)
    return out


def render_chunks(frame_fn, nframes, ow, oh, fps, build, workers=8, step=90, crf=17, fresh=False, initializer=None, initargs=()):
    """把第 0…nframes−1 格分成每 step 格一段，用 workers 個行程平行算（frame_fn(i) → uint8 陣列，要是模組層級的函式才能 pickle），
    已算好的段落會沿用（fresh=True 重算），最後接成 build/silent.mp4。initializer：每個行程開始時呼叫（例如切換解析度）。"""
    from multiprocessing import Pool
    build = Path(build)
    ch = build / "chunks"
    if fresh and ch.exists():
        shutil.rmtree(ch)
    ch.mkdir(parents=True, exist_ok=True)
    jobs = [(k, i0, min(nframes, i0 + step), ch / f"c{k:04d}.mp4", frame_fn, ow, oh, fps, crf) for k, i0 in enumerate(range(0, nframes, step))]
    todo = [j for j in jobs if not j[3].exists()]
    print(f"{nframes} frames, {len(jobs)} chunks, {len(todo)} to render with {workers} workers", flush=True)
    if todo:
        with Pool(workers, initializer=initializer, initargs=initargs) as pool:
            for n, (k, c) in enumerate(pool.imap_unordered(_chunk, todo), 1):
                print(f"  chunk {k:3d} ({c} frames)  {n}/{len(todo)}", flush=True)
    out = concat([j[3] for j in jobs], build / "silent.mp4", build / "chunks.txt")
    print("silent video:", out, f"{out.stat().st_size / 1e6:.1f} MB")
    return out


def next_version(folder, stem, suffix=".mp4"):
    """folder/stem_vN.suffix，N 取下一個沒用過的（絕不覆寫）。"""
    n = 1
    while (Path(folder) / f"{stem}_v{n}{suffix}").exists():
        n += 1
    return Path(folder) / f"{stem}_v{n}{suffix}"


def mux(video, audio, out, abr="256k"):
    """畫面直接複製、聲音轉 AAC，-shortest、faststart（網路上邊下載邊播）。"""
    subprocess.run(["ffmpeg", "-v", "error", "-i", str(video), "-i", str(audio), "-map", "0:v", "-map", "1:a", "-c:v", "copy", "-c:a", "aac", "-b:a", abr,
                    "-shortest", "-movflags", "+faststart", str(out)], check=True)
    return out


# ================================================================ 聲音（立體聲 float32，(n, 2)）
@lru_cache(maxsize=None)
def _load(path, sr):
    raw = subprocess.run(["ffmpeg", "-v", "error", "-i", path, "-vn", "-ac", "2", "-ar", str(sr), "-f", "f32le", "-"], capture_output=True, check=True).stdout
    return np.frombuffer(raw, np.float32).reshape(-1, 2)


def load_audio(path, sr=SR):
    """任何 ffmpeg 讀得到的檔（mp3、mp4 的音軌…）→ sr Hz 立體聲 float32（快取；回傳的是複本）。"""
    return _load(str(path), sr).copy()


def seg(x, a=0.0, b=None, sr=SR):
    return x[int(a * sr): None if b is None else int(b * sr)]


def fades(x, fi=0.005, fo=0.005, sr=SR):
    x = x.copy()
    n = len(x)
    a, b = min(n, int(fi * sr)), min(n, int(fo * sr))
    if a:
        x[:a] *= np.linspace(0, 1, a, dtype=np.float32)[:, None]
    if b:
        x[n - b:] *= np.linspace(1, 0, b, dtype=np.float32)[:, None]
    return x


def loop_to(x, dur, xf=0.4, sr=SR):
    """接成 dur 秒（每次接縫交叉淡化 xf 秒）。"""
    n = int(dur * sr)
    if len(x) >= n:
        return x[:n].copy()
    k = int(xf * sr)
    out = x.copy()
    while len(out) < n:
        w = np.linspace(0, 1, k, dtype=np.float32)[:, None]
        out = np.concatenate([out[:-k], out[-k:] * (1 - w) + x[:k] * w, x[k:]])
    return out[:n]


def filt(x, lo=None, hi=None, sr=SR, order=2):
    """Butterworth：只給 hi → 低通，只給 lo → 高通，兩個都給 → 帶通。"""
    from scipy.signal import butter, sosfilt
    if lo and hi:
        sos = butter(order, [lo, hi], "bandpass", fs=sr, output="sos")
    elif hi:
        sos = butter(order, hi, "lowpass", fs=sr, output="sos")
    else:
        sos = butter(order, lo, "highpass", fs=sr, output="sos")
    return sosfilt(sos, x, axis=0).astype(np.float32)


def reverb(x, rt=1.2, wet=0.45, seed=3, sr=SR):
    """指數衰減的白雜訊脈衝響應（RT60 ≈ rt）做卷積；輸出比輸入長 rt 秒。"""
    from scipy.signal import fftconvolve
    n = int(rt * sr)
    r = np.random.default_rng(seed)
    ir = (r.normal(0, 1, (n, 2)) * np.exp(-np.arange(n) / (rt * sr / 6.9))[:, None]).astype(np.float32)
    ir /= np.sqrt((ir ** 2).sum(0))
    y = np.stack([fftconvolve(x[:, c], ir[:, c]) for c in range(2)], 1).astype(np.float32)
    y[:len(x)] = y[:len(x)] * wet + x * (1 - wet)
    return y


def db(g):
    return 10 ** (g / 20)


def noise(dur, seed, sr=SR, sigma=0.25):
    return np.random.default_rng(seed).normal(0, sigma, (int(dur * sr), 2)).astype(np.float32)


def env_arr(dur, f, sr=SR):
    """包絡 f(秒) 取樣成 dur 秒的 float32 陣列。"""
    tt = np.arange(int(dur * sr)) / sr
    return np.asarray(f(tt), np.float32)


def onset_grains(x, onsets, pre=0.02, post=0.3, sr=SR):
    """從 x 切出每個起音前後的一小段（腳步、鐘聲的一下一下）。"""
    return [fades(seg(x, o - pre, o + post, sr), 0.003, 0.06, sr) for o in onsets]


class Mix:
    """多軌混音台：每軌 (n, 2)；add(x, t, gain dB, pan, bus, env, note)。pan −1 左、+1 右（等功率），可以是和 x 等長的陣列。"""

    def __init__(self, dur, sr=SR, buses=("bgm", "sfx")):
        self.sr = sr
        self.n = int(dur * sr) + sr
        self.bus = {b: np.zeros((self.n, 2), np.float32) for b in buses}
        self.log = []

    def add(self, x, t, gain=0.0, pan=0.0, bus="sfx", env=None, note=""):
        i = int(round(t * self.sr))
        if i < 0:
            x, env = x[-i:], (None if env is None else env[-i:])
            pan = pan if np.isscalar(pan) else pan[-i:]
            i = 0
        n = min(len(x), self.n - i)
        if n <= 0:
            return
        y = x[:n] * db(gain)
        if env is not None:
            y = y * env[:n, None]
        th = (np.asarray(pan, np.float32) + 1) * math.pi / 4
        if np.isscalar(pan):
            gl, gr = math.cos(th) * math.sqrt(2), math.sin(th) * math.sqrt(2)
        else:
            gl, gr = np.cos(th[:n]) * math.sqrt(2), np.sin(th[:n]) * math.sqrt(2)
        y = np.stack([y[:, 0] * gl, y[:, 1] * gr], 1)
        self.bus[bus][i:i + n] += y
        if note:
            self.log.append((round(t, 3), note))

    def hard_cut(self, t, ramp=0.006):
        """所有軌在 t 一起斷掉（ramp 秒的極短淡出防爆音）；之後再 add 的聲音不受影響。"""
        i, k = int(t * self.sr), int(ramp * self.sr)
        for b in self.bus.values():
            b[i - k:i] *= np.linspace(1, 0, k, dtype=np.float32)[:, None]
            b[i:] = 0

    def total(self, dur=None):
        x = sum(self.bus.values())
        return x if dur is None else x[:int(dur * self.sr)]

    def level_db(self, bus, a, b):
        return level_db(self.bus[bus], a, b, self.sr)


def level_db(x, a, b, sr=SR):
    """[a, b] 秒的 RMS（dBFS）。"""
    i0, i1 = int(a * sr), int(b * sr)
    return 20 * math.log10(math.sqrt(float(np.mean(x[i0:i1] ** 2))) + 1e-9)


def loudness(x, sr=SR, tmp=None):
    """ffmpeg ebur128 量整合響度（LUFS）。tmp：暫存 wav 的路徑。"""
    from scipy.io import wavfile
    tmp = Path(tmp or "_loud.wav")
    wavfile.write(tmp, sr, x.astype(np.float32))
    try:
        r = subprocess.run(["ffmpeg", "-hide_banner", "-i", str(tmp), "-af", "ebur128", "-f", "null", "-"], capture_output=True, text=True, errors="replace")
        return float([ln for ln in r.stderr.splitlines() if ln.strip().startswith("I:")][-1].split()[1])
    finally:
        tmp.unlink()


def master(x, out_wav, sr=SR, target=-16.0, ceiling=-1.0, tmp=None):
    """整體增益到 target LUFS（YouTube 約 −14～−16），超過 ceiling dBFS 的 80% 之後用 tanh 軟限幅。回傳 (原響度, 增益)。"""
    from scipy.io import wavfile
    I = loudness(x, sr, tmp or Path(out_wav).with_name("_pre.wav"))
    g = db(target - I)
    y = x * g
    lim = db(ceiling)
    over = np.abs(y) > lim * 0.8
    y = np.where(over, np.sign(y) * (lim * 0.8 + (lim * 0.2) * np.tanh((np.abs(y) - lim * 0.8) / (lim * 0.2))), y)
    wavfile.write(out_wav, sr, y.astype(np.float32))
    return I, g


def file_onsets(x, sr=SR, hop=0.02, rise=8.0, floor=30.0):
    """音檔裡的起音時刻（秒）：20 ms 一格的 RMS（dB），比 3 格前高 rise dB、離峰值不到 floor dB、又是近 6 格最大的那些。"""
    x = x.mean(1)[::2]
    sr = sr // 2
    h = int(sr * hop)
    e = np.array([math.sqrt(float(np.mean(x[i:i + h] ** 2))) + 1e-9 for i in range(0, len(x) - h, h)])
    dbv = 20 * np.log10(e)
    pk = dbv.max()
    on = [i for i in range(3, len(dbv)) if dbv[i] > pk - floor and dbv[i] - dbv[i - 3] > rise and (i < 6 or dbv[i] >= dbv[i - 6:i].max())]
    out = []
    for i in on:
        if not out or i - out[-1] > 5:
            out.append(i)
    return [i * hop for i in out]


# ================================================================ 字幕
def srt_time(t):
    ms = int(round(t * 1000))
    return f"{ms // 3600000:02d}:{ms // 60000 % 60:02d}:{ms // 1000 % 60:02d},{ms % 1000:03d}"


def srt(cues):
    """[(開始, 結束, 文字), …] → SRT 文字；檢查每一則開始 < 結束、不和下一則重疊。存檔用 utf-8-sig（YouTube、播放器都認得）。"""
    for (a, b, _), (c, _, _) in zip(cues, cues[1:]):
        assert a < b <= c + 1e-6, (a, b, c)
    a, b, _ = cues[-1]
    assert a < b, (a, b)
    return "\n".join(f"{k}\n{srt_time(a)} --> {srt_time(b)}\n{s}\n" for k, (a, b, s) in enumerate(cues, 1))


# ================================================================ 自我測試
def check():
    assert smooth(0) == 0 and smooth(1) == 1 and abs(smooth(0.5) - 0.5) < 1e-12 and hump(0.5) == 1.0
    g = Beats(80, 24.10, 30)
    assert g.bar_len == 3.0 and g.beat == 0.75 and all(g.on_frame(g.bar(k)) for k in range(-8, 65)) and g.on_beat(g.bar(3) + 0.75)
    assert g.on_frame(17.0123 + g.snap_downbeat(17.0123, 0.0))
    assert abs(loop_pos(13.0, 10.0, 6.0) - 0.5) < 1e-6 and loop_pos(13.0, 10.0, 6.0, on=(1,)) > 1
    ev = scan_events(lambda T: 0.55 <= loop_pos(T, 0.0, 6.0) < 0.72, 0, 12, 30)
    assert len(ev) == 2 and abs(ev[0][0] - 3.3) < 1 / 30 + 1e-9, ev
    cam = KeyCam([(0, 1.0, 0, 0), (2, 4.0, 1, 0)])
    assert abs(cam.at(1)[0] - 2.0) < 1e-12 and cam.at(5) == (4.0, 1, 0)
    assert clamp_cam(2.0, 9.0, 0, 7.1, 4)[1] == 7.1 * 0.5
    scr = Screen(128, 72, 30)
    assert scr.P(1280) == 128
    src = Image.new("RGB", (160, 90), (50, 100, 150))
    assert arr(view(src, 1.0, 0, 0, 128, 72, 160 / scr.fw)).shape == (72, 128, 3)
    assert arr(view(src, 0.8, 0, 0, 128, 72, 160 / scr.fw)).shape == (72, 128, 3)
    A, B = np.full((72, 128, 3), 40, np.float32), np.full((72, 128, 3), 200, np.float32)
    assert np.allclose(burn(A, B, 1.0, burn_field(scr), (255, 0, 0)), B) and np.allclose(burn(A, B, 0.0, burn_field(scr), (255, 0, 0)), A)
    assert np.allclose(iris(A, B, 0.0, (64, 36), scr, (255, 200, 0)), A) and np.allclose(iris(A, B, 1.0, (10, 10), scr, (0, 0, 0))[36, 64], B[0, 0])
    sl = floor_slab(scr, (0, 0, 0), (9, 9, 9), (255, 255, 255))
    assert np.allclose(slide(A, B, 0.0, 3.0, scr, sl), A) and np.allclose(slide(A, B, 1.0, 3.0, scr, sl), B)
    assert glitch(A, B, 0.0, scr, 1).shape == A.shape and np.allclose(glitch(A, B, 1.0, scr, 1), B)
    pat = [(0.0, 0.1)]
    assert np.allclose(lights_out(lambda T: A, lambda T: B, 0.05, 0.0, 0.5, 1.0, 2.0, scr, pat), A * 0.12)
    assert lights_out(lambda T: A, lambda T: B, 0.7, 0.0, 0.5, 1.0, 2.0, scr, pat).max() == 0
    assert np.allclose(door(lambda T: A, lambda T: B, 0.0, 1.0, 2.0, 3.0, scr, (0, 0, 0)), A)
    assert flood(A, B, 0.0, 1.0, scr, (0, 0, 0))[40, 64, 0] > 150
    out = scr.black()
    stamp(out, np.ones((4, 10), np.float32), 64, 0, (255, 0, 0), 1.0, "m")
    assert out[0, 59:69, 0].min() == 255 and out[0, 58, 0] == 0 and out[0, 69, 0] == 0
    # 聲音
    x = np.ones((SR, 2), np.float32)
    mx = Mix(2.0)
    mx.add(x, 0.5, 0.0, pan=1.0)
    assert abs(mx.bus["sfx"][SR, 0]) < 1e-6 and abs(mx.bus["sfx"][SR, 1] - math.sqrt(2)) < 1e-5
    mx.add(x, 0.0, -6.0, pan=0.0, bus="bgm")
    assert abs(mx.bus["bgm"][10, 0] - db(-6)) < 1e-6
    mx.hard_cut(0.75)
    assert mx.total()[int(0.8 * SR):].max() == 0
    assert len(loop_to(x[:SR // 2], 2.0)) == 2 * SR and len(seg(x, 0.25, 0.5)) == SR // 4
    y = fades(x)
    assert y[0, 0] == 0 and y[-1, 0] == 0 and y[SR // 2, 0] == 1
    s = srt([(0.0, 1.0, "a"), (1.0, 2.5, "b")])
    assert "00:00:01,000 --> 00:00:02,500" in s
    try:
        srt([(0.0, 1.5, "a"), (1.0, 2.0, "b")])
        raise RuntimeError("overlap not caught")
    except AssertionError:
        pass
    return "ok"


if __name__ == "__main__":
    print("film_kit check", check())
