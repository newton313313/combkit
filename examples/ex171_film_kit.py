"""
範例 171：combkit.film_kit 的 9 種轉場＋對拍的混音，接成一段 60 秒的 720p 試片（不需要 ManimGL、也不需要任何字型或音效檔）。

場景：10 張程序畫出來的「卡」（漸層底＋格線＋大字，輪流換色），每張停 1 小節（120 BPM，一小節 2 秒），
      卡與卡之間依序用 portal_zoom、slide、glitch、burn、door、lights_out、flood、sink、iris。
聲音：每一拍一聲合成的喀（左右交替），每個轉場一道白雜訊的「咻」（音量跟著轉場的 hump 包絡），結尾 hard_cut。
輸出（在 examples/ 裡）：
    ex171_film_kit.mp4        720p30，60 秒（8 個行程約 4 分鐘）
    ex171_film_kit_sheet.png  每個轉場進行到 65% 那一格的接觸表

執行：python ex171_film_kit.py            [--sheet 只做接觸表]
"""
import math
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from combkit import film_kit as FK          # noqa: E402

FPS = 30
SCR = FK.Screen(1280, 720, FPS)
SW, SH = 1600, 900                             # 場景比畫面大一點：攝影機可以推近
US = SW / SCR.fw
GRID = FK.Beats(120, 1.0, FPS)                # 第一個強拍在 1.0 秒
HOLD, TR = 2, 1                                # 每張卡停 2 小節、轉場 1 小節（2 秒）
PAL = ["#1D3557", "#E63946", "#2A9D8F", "#F4A261", "#6D597A", "#264653", "#E9C46A", "#3D405B", "#81B29A", "#BC4749"]
NAMES = ["portal_zoom", "slide", "glitch", "burn", "door", "lights_out", "flood", "sink", "iris"]
CARDS = len(NAMES) + 1


def start(k):
    """第 k 張卡完全出現的時刻。"""
    return GRID.bar(k * (HOLD + TR))


TRANS = [(NAMES[k], k, GRID.bar(k * (HOLD + TR) + HOLD), start(k + 1)) for k in range(len(NAMES))]
TOTAL = start(CARDS - 1) + GRID.bar_len * HOLD + 1.0
NFRAMES = int(round(TOTAL * FPS))


@lru_cache(maxsize=None)
def font(px):
    from matplotlib import font_manager                         # Pillow 9.4 的 load_default 不能指定大小：借 matplotlib 附的 DejaVu Sans
    return ImageFont.truetype(font_manager.findfont("DejaVu Sans"), max(1, int(px)))


@lru_cache(maxsize=None)
def card(k):
    """第 k 張卡的場景圖（SW×SH）：徑向漸層、格線、編號與轉場名。"""
    c = np.array(FK.hexrgb(PAL[k % len(PAL)]), np.float32)
    yy, xx = np.mgrid[0:SH, 0:SW].astype(np.float32)
    r = np.clip(np.hypot((xx / SW - 0.5) * 16 / 9, yy / SH - 0.5) / 1.0, 0, 1)[..., None]
    a = c * (1 - 0.6 * r) + 12 * r
    im = Image.fromarray(np.clip(a, 0, 255).astype(np.uint8), "RGB")
    d = ImageDraw.Draw(im)
    for x in range(0, SW, 80):
        d.line([(x, 0), (x, SH)], fill=tuple(int(v * 0.75) for v in c), width=1)
    for y in range(0, SH, 80):
        d.line([(0, y), (SW, y)], fill=tuple(int(v * 0.75) for v in c), width=1)
    d.text((SW / 2, SH / 2 - 40), f"{k:02d}", font=font(260), fill=(245, 240, 230), anchor="mm")
    sub = NAMES[k] + "  →" if k < len(NAMES) else "end"                     # 離開這張卡用的轉場
    d.text((SW / 2, SH / 2 + 150), sub, font=font(48), fill=(245, 240, 230), anchor="mm")
    d.rectangle([SW / 2 - 140, 250, SW / 2 + 140, 650], outline=(255, 255, 255), width=4)   # 這扇「窗」給 portal_zoom 用
    return im


def cam(k, T):
    """每張卡慢慢推近 1.0 → 1.1。"""
    t0 = start(k) - GRID.bar_len * TR
    z, cx, cy = FK.KeyCam([(t0, 1.0, 0.0, 0.0), (t0 + GRID.bar_len * (HOLD + 2 * TR), 1.1, 0.3, 0.1)]).at(T)
    return FK.clamp_cam(z, cx, cy, SCR.fw / 2, 4)


def shot(k, T):
    z, cx, cy = cam(k, T)
    return FK.arr(FK.view(card(k), z, cx, cy, SCR.ow, SCR.oh, US))


def transition(name, k, T, t0, t1):
    p, dur = (T - t0) / (t1 - t0), t1 - t0
    A, B = (lambda T: shot(k, T)), (lambda T: shot(k + 1, T))
    if name == "portal_zoom":                                  # 窗：半寬 140、半高 200 個場景像素 → 單位
        hx, hy = 140 / US, 200 / US
        z0 = 1.0
        return FK.portal_zoom(lambda z: FK.view(card(k), z, 0, 0, SCR.ow, SCR.oh, US), lambda z: FK.view(card(k + 1), z, 0, 0, SCR.ow, SCR.oh, US),
                              p, dur, SCR, hx, hy, z0, (SCR.fw / (2 * hx)) / z0, 2 * hy / 8)
    if name == "slide":
        return FK.slide(A(T), B(T), p, dur, SCR, FK.floor_slab(SCR, (30, 30, 30), (60, 60, 60), (255, 220, 150)))
    if name == "glitch":
        return FK.glitch(A(T), B(T), p, SCR, int(T * FPS) // 2)
    if name == "burn":
        return FK.burn(A(T), B(T), p, burn_field(), (120, 200, 255))
    if name == "door":
        return FK.door(A, B, T, t0, t0 + 0.6 * dur, t1, SCR, (255, 210, 140))
    if name == "lights_out":
        return FK.lights_out(A, B, T, t0, 0.8, t0 + 1.2, t1, SCR, [(0.0, 0.1), (0.25, 0.08), (0.45, 0.12)])
    if name == "flood":
        return FK.flood(A(T), B(T), T, p, SCR, (10, 40, 70))
    if name == "sink":
        return FK.sink(A(T), B(T), T, p, dur, SCR, bubbles(), font)
    return FK.iris(A(T), B(T), p, (SCR.ow / 2, SCR.oh / 2), SCR, (255, 200, 120))


@lru_cache(maxsize=None)
def burn_field():
    return FK.burn_field(SCR)


@lru_cache(maxsize=None)
def bubbles():
    return FK.make_bubbles(SCR, glyphs="o°oO")


@lru_cache(maxsize=None)
def vig():
    return FK.vignette(SCR)


def frame(i):
    T = i / FPS
    tr = next((x for x in TRANS if x[2] <= T < x[3]), None)
    if tr:
        out = transition(tr[0], tr[1], T, tr[2], tr[3])
        lab = FK.text_mask(tr[0], font(26), 26)
        FK.stamp(out, lab, 34, SCR.oh - 70, (255, 255, 255), 0.9 * FK.hump((T - tr[2]) / (tr[3] - tr[2]), 0.3))
    else:
        k = max(j for j in range(CARDS) if start(j) - GRID.bar_len * TR <= T) if T >= start(0) else 0
        out = shot(k, T)
    if T >= TOTAL - 1.0:                                        # 結尾：和聲音的 hard_cut 同一格斷黑
        out = SCR.black()
    out = out * vig() + FK.grain(SCR, i)
    return np.clip(out, 0, 255).astype(np.uint8)


def build_mix():
    mx = FK.Mix(TOTAL)
    click = FK.fades(FK.filt(FK.noise(0.05, 1), 1500, 6000), 0.001, 0.04)
    T, k = GRID.bar(0), 0
    while T < TOTAL - 1.0:
        mx.add(click, T, -18 if k % 4 else -12, pan=-0.4 if k % 2 else 0.4)
        T, k = T + GRID.beat, k + 1
    for name, k, t0, t1 in TRANS:
        dur = t1 - t0
        wn = FK.filt(FK.noise(dur, 10 + k), 200, 3000)
        mx.add(wn, t0, -14, env=FK.env_arr(dur, lambda tt: np.sin(np.pi * np.clip(tt / dur, 0, 1)) ** 0.6), note=name)
        boom = FK.fades(FK.filt(FK.noise(0.6, 50 + k), hi=150), 0.002, 0.5)
        mx.add(boom, t1, -6, note=name + " land")
    mx.hard_cut(TOTAL - 1.0)
    return mx


def sheet(path):
    ts = [t0 + 0.65 * (t1 - t0) for _, _, t0, t1 in TRANS]
    w, h = 400, 225
    S = Image.new("RGB", (3 * (w + 8) + 8, 3 * (h + 26) + 8), (18, 18, 18))
    d = ImageDraw.Draw(S)
    for j, (t, (name, *_)) in enumerate(zip(ts, TRANS)):
        x, y = 8 + (j % 3) * (w + 8), 8 + (j // 3) * (h + 26)
        S.paste(Image.fromarray(frame(int(round(t * FPS)))).resize((w, h), Image.LANCZOS), (x, y))
        d.text((x + 4, y + h + 4), f"{name}  {t:.2f} s", fill=(220, 220, 220), font=font(15))
    S.save(path)
    return path


if __name__ == "__main__":
    print("film_kit check", FK.check())
    print("wrote", sheet(HERE / "ex171_film_kit_sheet.png"))
    if "--sheet" not in sys.argv:
        build = HERE / "_ex171_build"
        v = FK.render_chunks(frame, NFRAMES, SCR.ow, SCR.oh, FPS, build, workers=8, step=60, fresh=True)
        I, g = FK.master(build_mix().total(TOTAL), build / "mix.wav", tmp=build / "_pre.wav")
        out = FK.mux(v, build / "mix.wav", HERE / "ex171_film_kit.mp4")
        print(f"loudness {I:.1f} LUFS → {20 * math.log10(g):+.1f} dB; wrote {out}")
