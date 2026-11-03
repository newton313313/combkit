"""
combkit.sprite_dance —— 「短片當舞者」的合成器（harterart《萬花筒之舞》的做法；純 Python＋numpy＋Pillow＋ffmpeg，不需要 manim）。

每個舞者＝一段黑底發光的短片＋位置、大小、角度、色相、透明度、震動這幾個時間函數（出場後經過的秒數 τ 的函數，也可以給常數）。
每一格用一次仿射變換（縮放＋旋轉＋平移）只取畫面看得到的部分，色相用 RGB 繞灰軸的旋轉矩陣，
再用「濾色」（screen）疊到背景上——黑底的短片疊起來不會有方框，重疊處更亮。

用法（座標以 1280×720、y 向下為準；k 是輸出解析度對 1280 的倍數）：
    from combkit import sprite_dance as SD
    clips = SD.ClipCache(lambda i: (path_i, t_intro_i, t_motion_i))    # 短片路徑、生成結束、運動結束（秒）
    S = [SD.Sprite(1, 0, 6, pos=lambda t: (200 + 150 * t, 360), size=300, ang=lambda t: 40 * t, hue=lambda t: 30 * t)]
    SD.render_video("out.mp4", S, total=6, clips=clips)

短片：`ClipCache` 解碼到「運動結束」那一格；生成段（build=True）播一次，之後在運動段來回播（ping-pong），所以永遠循環得起來。
"""
import math
import subprocess
from collections import OrderedDict

import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageFont

FONT = "C:/Windows/Fonts/msjh.ttc"
INK = (243, 236, 255)


def F(v):
    return v if callable(v) else (lambda t, v=v: v)


def ease(x):
    x = min(max(x, 0.0), 1.0)
    return x * x * (3 - 2 * x)


def ease_out(x):
    x = min(max(x, 0.0), 1.0)
    return 1 - (1 - x) ** 3


def hue_mat(deg, sat=1.0):
    """RGB 繞灰軸 (1,1,1) 轉 deg 度＝色相旋轉；sat 調飽和度。回傳 3×3（用法：rgb @ M.T）。"""
    th = math.radians(deg)
    c, s, k, q = math.cos(th), math.sin(th), 1 / 3, math.sqrt(1 / 3)
    R = np.array([[c + (1 - c) * k, k * (1 - c) - q * s, k * (1 - c) + q * s],
                  [k * (1 - c) + q * s, c + k * (1 - c), k * (1 - c) - q * s],
                  [k * (1 - c) - q * s, k * (1 - c) + q * s, c + k * (1 - c)]])
    L = np.array([0.299, 0.587, 0.114])
    S = sat * np.eye(3) + (1 - sat) * np.tile(L, (3, 1))
    return (S @ R).astype(np.float32)


class Sprite:
    """一個舞者：短片編號 clip、出場 t0、退場 t1；pos/size/ang（度）/hue（度）/alpha/shake（像素）是 τ 的函數或常數。"""

    def __init__(self, clip, t0, t1, pos, size, ang=0.0, hue=0.0, alpha=1.0, shake=0.0, build=False, sat=1.15, speed=1.0, gain=1.45):
        self.clip, self.t0, self.t1, self.build, self.sat, self.speed, self.gain = clip, t0, t1, build, sat, speed, gain
        self.pos, self.size, self.ang, self.hue, self.alpha, self.shake = map(F, (pos, size, ang, hue, alpha, shake))
        self.ph = np.random.default_rng(hash(clip) % 100003 * 7919 + int(t0 * 100)).uniform(0, 2 * np.pi, 4)
        self.size_max = max(self.size(tt) for tt in np.linspace(0, t1 - t0, 25))   # 決定解碼的解析度


class ClipCache:
    """meta(clip) → (路徑, 生成結束秒數, 運動結束秒數)；crop 是先裁的正方形 ffmpeg 濾鏡（None 不裁）。依 (clip, 解析度) 快取，上限 cap 位元組。"""

    def __init__(self, meta, crop="crop=720:720", fps=30, cap=2.5e9, black=10):
        self.meta, self.crop, self.fps, self.cap, self.black = meta, crop, fps, cap, black
        self.cache = OrderedDict()

    def get(self, i, R):
        key = (i, R)
        if key in self.cache:
            self.cache.move_to_end(key)
            return self.cache[key]
        path, t_intro, t_motion = self.meta(i)
        nB = int(round(t_motion * self.fps))
        vf = (self.crop + "," if self.crop else "") + f"scale={R}:{R}:flags=area"
        raw = subprocess.run(["ffmpeg", "-v", "error", "-i", str(path), "-vf", vf, "-frames:v", str(nB + 1),
                              "-f", "rawvideo", "-pix_fmt", "rgb24", "-"], capture_output=True, check=True).stdout
        a = np.frombuffer(raw, np.uint8).reshape(-1, R, R, 3).astype(np.int16)
        b = self.black                                             # 壓掉編碼留下的近黑雜訊，濾色時才不會浮出方框
        a = np.clip((a - b) * 255 // (255 - b), 0, 255).astype(np.uint8)
        val = (a, int(round(t_intro * self.fps)), len(a) - 1)
        self.cache[key] = val
        while sum(v[0].nbytes for v in self.cache.values()) > self.cap and len(self.cache) > 1:
            self.cache.popitem(last=False)
        return val


def frame_index(sp, tau, nA, nB, fps=30):
    f = tau * fps * sp.speed
    if sp.build:
        if f < nA:
            return int(f)
        f -= nA
    else:
        f += sp.ph[0] * 10
    L = max(nB - nA, 1)
    m = int(f) % (2 * L)
    return nA + (m if m < L else 2 * L - m)


def draw_sprite(canvas, sp, t, k, clips):
    """把舞者 sp 在時刻 t 的樣子濾色疊到 canvas（H×W×3 float32，0–1）上。"""
    tau = t - sp.t0
    d = sp.size(tau) * k
    a = sp.alpha(tau)
    if d < 3 or a <= 0.01:
        return
    x, y = sp.pos(tau)
    amp = sp.shake(tau)
    th = sp.ang(tau)
    if amp > 0:
        x += amp * (0.6 * math.sin(2 * math.pi * 11 * t + sp.ph[1]) + 0.4 * math.sin(2 * math.pi * 17 * t + sp.ph[2]))
        y += amp * (0.6 * math.sin(2 * math.pi * 13 * t + sp.ph[3]) + 0.4 * math.sin(2 * math.pi * 19 * t + sp.ph[0]))
        th += 0.25 * amp * math.sin(2 * math.pi * 9 * t + sp.ph[2])
    x, y = x * k, y * k
    H, W = canvas.shape[:2]
    c, s = math.cos(math.radians(th)), math.sin(math.radians(th))
    e = d / 2 * (abs(c) + abs(s))
    x0, y0, x1, y1 = max(int(x - e), 0), max(int(y - e), 0), min(int(x + e) + 1, W), min(int(y + e) + 1, H)
    if x1 <= x0 or y1 <= y0:
        return
    m = sp.size_max * k
    R = 720 if m >= 700 else 360 if m >= 240 else (180 if m >= 110 else 96)
    arr, nA, nB = clips.get(sp.clip, R)
    src = Image.fromarray(arr[frame_index(sp, tau, nA, nB, clips.fps)])
    sc = d / R                                                   # 輸出像素 → 來源像素：先平移到中心、轉回去、再縮放
    data = (c / sc, -s / sc, (c * (x0 - x) - s * (y0 - y)) / sc + R / 2,
            s / sc, c / sc, (s * (x0 - x) + c * (y0 - y)) / sc + R / 2)
    img = src.transform((x1 - x0, y1 - y0), Image.AFFINE, data, resample=Image.BILINEAR, fillcolor=(0, 0, 0))
    v = np.asarray(img, np.float32) * (a * sp.gain / 255.0)
    h = sp.hue(tau)
    if abs(h % 360) > 0.5 or sp.sat != 1.0:
        v = v @ hue_mat(h, sp.sat).T
    v = np.clip(v, 0, 1)
    reg = canvas[y0:y1, x0:x1]
    reg += v - reg * v                                          # 濾色（screen）


def background(W, H, c0="#1E0C40", c1="#020108", stars=260, seed=3):
    """中心 c0、四周 c1 的放射漸層，加淡淡的星。"""
    hx = lambda h: np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)]) / 255  # noqa: E731
    yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
    g = np.clip(np.sqrt(((xx - W / 2) / (W / 2)) ** 2 + ((yy - H / 2) / (W / 2)) ** 2), 0, 1)[..., None]
    bg = (hx(c0) * (1 - g) + hx(c1) * g).astype(np.float32)
    rng = np.random.default_rng(seed)
    for _ in range(int(stars * W / 1280)):
        px, py = rng.integers(0, W), rng.integers(0, H)
        bg[py, px] = np.minimum(bg[py, px] + rng.uniform(0.15, 0.45), 1)
    return bg


def text_img(s, size, color=INK, glow=(125, 249, 255), font=FONT):
    """發光文字 → RGBA float 陣列（0–1）。"""
    f = ImageFont.truetype(font, size)
    l, t_, r, b = f.getbbox(s)
    pad = size // 2
    im = Image.new("RGBA", (r - l + 2 * pad, b - t_ + 2 * pad), (0, 0, 0, 0))
    g = Image.new("RGBA", im.size, (0, 0, 0, 0))
    ImageDraw.Draw(g).text((pad - l, pad - t_), s, font=f, fill=glow + (150,))
    im = Image.alpha_composite(im, g.filter(ImageFilter.GaussianBlur(size / 6)))
    ImageDraw.Draw(im).text((pad - l, pad - t_), s, font=f, fill=color + (255,))
    return np.asarray(im, np.float32) / 255.0


def paste_text(canvas, ti, cx, cy, a, k, anchor="c"):
    """把 text_img 的結果以透明度 a 疊上；anchor="c" 置中、"l" 靠左。"""
    if a <= 0.01:
        return
    h, w = ti.shape[:2]
    x0 = int(cx * k - (w / 2 if anchor == "c" else 0))
    y0 = int(cy * k - h / 2)
    H, W = canvas.shape[:2]
    xa, ya, xb, yb = max(x0, 0), max(y0, 0), min(x0 + w, W), min(y0 + h, H)
    if xb <= xa or yb <= ya:
        return
    t = ti[ya - y0:yb - y0, xa - x0:xb - x0]
    al = t[..., 3:4] * a
    canvas[ya:yb, xa:xb] = canvas[ya:yb, xa:xb] * (1 - al) + t[..., :3] * al


def render_video(out, sprites, total, clips, k=1.0, fps=30, bg=None, overlay=None, t_from=0.0, t_to=None, fade=0.8):
    """逐格合成並用 ffmpeg 寫成 mp4（libx264、crf 18）。overlay(canvas, t) 可以再畫字幕之類的東西。"""
    W, H = int(1280 * k), int(720 * k)
    bg = background(W, H) if bg is None else bg
    ff = subprocess.Popen(["ffmpeg", "-y", "-v", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}", "-r", str(fps), "-i", "-",
                           "-c:v", "libx264", "-preset", "medium", "-crf", "18", "-pix_fmt", "yuv420p", str(out)], stdin=subprocess.PIPE)
    t_to = total if t_to is None else min(t_to, total)
    for n in range(int(t_from * fps), int(t_to * fps)):
        t = n / fps
        cv = bg.copy()
        for sp in sprites:
            if sp.t0 <= t < sp.t1:
                draw_sprite(cv, sp, t, k, clips)
        if overlay:
            overlay(cv, t)
        f = ease(t / fade) * (1 - ease((t - (total - fade)) / fade)) if fade else 1.0
        ff.stdin.write((np.clip(cv * f, 0, 1) * 255).astype(np.uint8).tobytes())
    ff.stdin.close()
    ff.wait()
    return out
