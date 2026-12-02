"""
back_gif.py —— 後室三個 level 各一段 5 秒、無縫循環的 GIF（1280×720），一樣只用字：Pillow 直接用同樣的字型檔畫字，不經 manimlib。

    level0(t)    Level 0：一直往前走的走廊。相機 5 秒前進正好一個「燈距」（7 排字），牆、地毯、燈的排列以 7 排為週期，所以首尾接得起來；
                 燈的亮度隨嗡聲（每 5 秒 6 次）微微起伏，偶爾一盞閃一下
    level11(t)   Level 11：俯視街區被四個質量扭曲；質量沿小圓繞一圈、強弱起伏，紅綠燈以 0.5 秒為單位隨機亂換（10 步一循環）
    level37(t)   Level 37：深水區的波紋往外傳，相位 5 秒走 2π；斜光左右輕擺；亮度用墨量排序的字表示
    t ∈ [0, 1) 是一個循環裡的位置；frame(level, t) 回傳 RGB 圖。
    make(level, out, fps=20)      寫 GIF（全域調色盤，避免閃爍）＋ <名稱>_small.gif（同樣的格數，邊長縮到檔案 < 5 MB）
    check()                       斷言：t=0 與 t=1 的畫面完全相同（無縫）、平面資料與桌布同源

用法（在 codes\\ 裡）：python back_gif.py all（或 0 11 37 其中幾個）；不帶參數只跑 check()。輸出在 ..\\wallpapers\\4k\\（和桌布同一個資料夾）；
在 combkit 裡用時請給 make(level, out_dir=...)，否則會寫到 combkit\\wallpapers\\4k\\
"""
import math
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
try:
    import back_forms as B
except ImportError:
    from combkit import back_forms as B
from combkit import font_forms as FF   # noqa: E402

W, H = 1280, 720
FW = 8 * 16 / 9                        # ManimGL 的畫面寬（畫面單位），和桌布同一套座標
U = W / FW
OUT = HERE.parent / "wallpapers" / "4k"
SOURCE = "設定：Backrooms Wiki 中文站（CC BY-SA）· 字型：GenYo / GenKi Serif、Fira Math（SIL OFL）"


def hexrgb(h):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


def lerp(a, b, t):
    a, b = np.array(hexrgb(a) if isinstance(a, str) else a, float), np.array(hexrgb(b) if isinstance(b, str) else b, float)
    return tuple(int(round(v)) for v in (1 - t) * a + t * b)


@lru_cache(maxsize=None)
def font(series, var, w, px):
    return ImageFont.truetype(str(FF.font_path(series, w)), max(1, int(px)), index=FF.VARIANT[var])


@lru_cache(maxsize=None)
def fira(px):
    return ImageFont.truetype(str(FF.FIRA), max(1, int(px)))


@lru_cache(maxsize=None)
def background(pal, cx=0.5, cy=0.45):
    """GIF 用單色底（中心色與邊緣色 7:3 混合）：256 色的調色盤畫漸層會出現一圈圈色階。cx、cy 保留給桌布版的參數，這裡不用。"""
    c0, c1 = (np.array(hexrgb(c), float) for c in B.BR_PAL[pal]["bg"])
    return Image.new("RGB", (W, H), tuple(int(v) for v in 0.7 * c0 + 0.3 * c1))


class AlphaDraw:
    """代替 AlphaDraw(img)：Pillow 的 text() 畫在 RGB 圖上會忽略 fill 的透明度（一律不透明），
    這裡先把字畫成灰階遮罩（亮度 = 透明度），再用遮罩把顏色貼上去。2026-11-17 起的 _v2 GIF 都用它。"""

    def __init__(self, img):
        self.img = img

    def text(self, xy, s, font, fill, anchor="la"):
        if not s:
            return
        rgb, a = tuple(fill[:3]), (fill[3] if len(fill) > 3 else 255)
        l, t, r, b = font.getbbox(s, anchor=anchor)
        if r <= l or b <= t or a <= 0:
            return
        m = Image.new("L", (r - l + 2, b - t + 2), 0)
        ImageDraw.Draw(m).text((1 - l, 1 - t), s, font=font, fill=int(a), anchor=anchor)
        self.img.paste(rgb, (int(round(xy[0] + l - 1)), int(round(xy[1] + t - 1))), m)


def px(x, y):
    return W / 2 + x * U, H / 2 - y * U


def put(d, ch, x, y, size, rgb, alpha=1.0, series="Yo", var="TW", w="R"):
    """一個漢字（em 方框中心在畫面座標 (x, y)，大小 size 個畫面單位）。"""
    s = max(1, int(round(size * U)))
    X, Y = px(x, y)
    d.text((X - s / 2, Y + 0.38 * s), ch, font=font(series, var, w, s), fill=(*rgb, int(255 * alpha)), anchor="ls")


def put_math(d, s, x, y, size, rgb, alpha=1.0):
    X, Y = px(x, y)
    d.text((X, Y), s, font=fira(size * U), fill=(*rgb, int(255 * alpha)), anchor="mm")


def caption(d, pal, title, sub, level, klass):
    P = B.BR_PAL[pal]
    ink = hexrgb(P["ink"])
    d.text((36, H - 62), title, font=font("Ki", "TW", "B", 30), fill=(*ink, 242), anchor="ls")
    d.text((36, H - 34), sub, font=font("Yo", "TW", "L", 15), fill=(*ink, 185), anchor="ls")
    d.text((W - 26, H - 20), SOURCE, font=font("Yo", "TW", "L", 10), fill=(*ink, 128), anchor="rs")
    d.text((W - 30, 34), f"BACKROOMS  ·  LEVEL {level}  ·  CLASS {klass}", font=font("Yo", "TW", "L", 12), fill=(*ink, 140), anchor="rs")


def dim(x, y):
    if x < -1.6 and y < -2.55:
        return 0.2
    if x > 1.2 and y < -3.3:
        return 0.25
    if x > 2.4 and y > 3.35:
        return 0.3
    return 1.0


# ---------------------------------------------------------------- Level 0
L0 = dict(F=4.2, W=1.6, H=1.1, Z0=1.6, Z1=17.0, S=0.22, HY=0.25, K=7)


def _h(*a):
    """穩定的雜湊 → [0, 1)。"""
    v = 0
    for x in a:
        v = (v * 1000003 + int(x) * 7919 + 12345) & 0xFFFFFFFF
    return ((v * 2654435761) & 0xFFFFFFFF) / 2 ** 32


def level0(t):
    p = L0
    P = B.BR_PAL["BR_LOBBY"]
    c, bgc = P["c"], P["bg"][0]
    img = background("BR_LOBBY", 0.5, 0.47).copy()
    d = AlphaDraw(img)
    S, K = p["S"], p["K"]
    shift = K * S * t                                  # 5 秒走一個燈距
    rows, cols = int(round(2 * p["H"] / S)), int(round(2 * p["W"] / S))
    hum = 0.88 + 0.12 * math.sin(2 * math.pi * 6 * t)
    flick = 0.25 if (int(t * 100) % 100) in range(40, 46) else 1.0   # 一盞燈閃一下（第 40–45 格）
    items = []
    k0 = int(math.floor((p["Z0"] + shift) / S)) - 1
    k1 = int(math.ceil((p["Z1"] + shift) / S)) + 1
    for k in range(k0, k1):
        z = k * S - shift
        if not (p["Z0"] <= z < p["Z1"]):
            continue
        km = k % K
        for j in range(rows):
            y = -p["H"] + (j + 0.5) * S
            for side in (-1, 1):
                outlet = j == 1 and _h(km, side, 1) < 0.12
                items.append((z, "插" if outlet else "嗡", side * p["W"], y, c[0] if outlet else c[1], 0.95))
        for i in range(cols):
            x = -p["W"] + (i + 0.5) * S
            items.append((z, "濕" if _h(km, i, 2) < 0.72 else "毯", x, -p["H"], c[3], 0.95))
            lit = km in (2, 3) and abs(x) < 0.45
            b = hum * (flick if (k // K) % 3 == 1 else 1.0)
            items.append((z, "光" if lit else "□", x, p["H"], lerp(c[2], c[4], b) if lit else hexrgb(c[2]), 1.0 if lit else 0.8))
    for j in range(rows):
        for i in range(cols):
            items.append((p["Z1"], "嗡", -p["W"] + (i + 0.5) * S, -p["H"] + (j + 0.5) * S, c[1], 0.9))
    items.sort(key=lambda q: -q[0])
    for z, ch, x, y, col, op in items:
        size = S * p["F"] / z * 0.94
        if size * U < 2:
            continue
        X, Y = p["F"] * x / z, p["F"] * y / z + p["HY"]
        tt = (z - p["Z0"]) / (p["Z1"] - p["Z0"])
        put(d, ch, X, Y, size, lerp(col, bgc, min(1.0, tt ** 0.8 * 0.85)), op * dim(X, Y), w="M")
    caption(d, "BR_LOBBY", "Level 0 · 前廳", "Walking on and on down a corridor of hum", "0", "1")
    return img


# ---------------------------------------------------------------- Level 11
L11 = dict(CS=0.15, X0=-6.9, Y0=3.72, NX=46, NY=20)
MASSES = [((-3.1, 0.9), 0.5, 0.45, 0.0), ((2.4, -0.4), 0.7, 0.55, 2.1), ((5.0, 2.3), -0.3, 0.35, 4.0), ((-0.4, 2.8), -0.25, 0.4, 1.0)]


@lru_cache(maxsize=None)
def city_cells():
    p = L11
    rng = np.random.default_rng(9)
    P = B.BR_PAL["BR_ASPHALT"]["c"]
    rooms, walls = B.divide(p["NX"], p["NY"], seed=5, max_w=7, max_h=5, doors=0)
    G = B.plan_chars(p["NX"], p["NY"], walls)
    cells = []
    for x0, y0, x1, y1 in rooms:
        kind = rng.choice(["樓", "空", "實"], p=[0.7, 0.18, 0.12])
        r0, r1, c0, c1 = 2 * y0 + 1, 2 * y1 - 1, 2 * x0 + 1, 2 * x1 - 1
        for r in range(r0, r1):
            for cc in range(c0, c1):
                edge = r in (r0, r1 - 1) or cc in (c0, c1 - 1)
                if kind == "空":
                    if edge:
                        cells.append((r, cc, "牆", P[2], 0.75, None))
                    elif (r, cc) == ((r0 + r1) // 2, (c0 + c1) // 2):
                        cells.append((r, cc, "空", P[0], 0.95, None))
                elif kind == "實":
                    cells.append((r, cc, "實", P[3], 0.95, None))
                else:
                    cells.append((r, cc, "樓", P[1], 0.8, None))
    for r in range(len(G)):
        for cc in range(len(G[0])):
            ch = G[r][cc]
            if ch in "┼├┤┬┴" and rng.random() < 0.35:
                cells.append((r, cc, "燈", None, 1.0, rng.integers(0, 3, size=10)))   # 10 步的亂序紅黃綠
            elif ch != " " and rng.random() < 0.012:
                cells.append((r, cc, "井", P[3], 0.9, None))
    return cells


def level11(t):
    p = L11
    P = B.BR_PAL["BR_ASPHALT"]
    lights = [P["c"][4], P["c"][5], P["c"][6]]
    img = background("BR_ASPHALT").copy()
    d = AlphaDraw(img)
    cells = city_cells()
    a = 2 * math.pi * t
    masses = [((cx + r * math.cos(a + ph), cy + r * math.sin(a + ph)), m * (1 + 0.3 * math.sin(a + ph)))
              for (cx, cy), m, r, ph in MASSES]
    Pp = np.array([[p["X0"] + cc * p["CS"], p["Y0"] - r * p["CS"]] for r, cc, *_ in cells])
    Q, mu = B.lens(Pp, masses)
    sc = np.clip(np.sqrt(mu), 0.35, 1.7)
    step = int(t * 10) % 10
    for (r, cc, ch, col, op, seq), q, s in zip(cells, Q, sc):
        if abs(q[0]) > 7.0 or q[1] > 3.9 or q[1] < -2.6:
            continue
        rgb = hexrgb(lights[seq[step]]) if seq is not None else hexrgb(col)
        put(d, ch, q[0], q[1], p["CS"] * 0.9 * s, rgb, op * dim(q[0], q[1]))
    caption(d, "BR_ASPHALT", "Level 11 · 引力不均", "Four masses circle and pulse; the traffic lights obey no logic", "11", "2e")
    return img


# ---------------------------------------------------------------- Level 37
L37 = dict(CS=0.16, K=5.0)
SOURCES = [(1.4, 0.9, 0.0), (1.4, 0.9, 0.0), (-4.5, 2.0, 0.0), (5.2, -0.6, 2.1), (-1.0, -1.8, 0.7)]
BEAMS = [(0.35, 1.2, 0.9), (1.05, -0.8, 0.6)]
RAMP_CANDIDATES = "·、丶ㄧ二三水沐淋澡瀑"


@lru_cache(maxsize=None)
def ramp():
    return [" "] + [ch for ch, _ in B.ink_order(RAMP_CANDIDATES, FF.font_path("Yo", "R"))]


def level37(t):
    p = L37
    P = B.BR_PAL["BR_DEEP"]
    c = P["c"]
    img = background("BR_DEEP", 0.6, 0.3).copy()
    d = AlphaDraw(img)
    a = 2 * math.pi * t
    xs = np.arange(-6.95, 7.0, p["CS"])
    ys = np.arange(3.78, -2.7, -p["CS"])
    X, Y = np.meshgrid(xs, ys)
    src = [(x, y, ph + a) for x, y, ph in SOURCES]           # 相位 5 秒前進 2π：波紋往外傳
    F = B.ripples(X, Y, src, k=p["K"])
    L = sum(np.exp(-((X * np.cos(an + 0.06 * math.sin(a + i)) + Y * np.sin(an + 0.06 * math.sin(a + i)) - b) / w) ** 2)
            for i, (an, b, w) in enumerate(BEAMS))
    dark = np.clip((np.hypot(X + 7.1, Y + 4.0) - 2.2) / 3.0, 0, 1)
    I = np.clip(0.32 + 0.5 * F + 0.3 * L, 0, 1) * dark
    rp = ramp()
    n = len(rp) - 1
    for (r, cc), v in np.ndenumerate(I):
        k = int(round(v * n))
        if k == 0:
            continue
        x, y = X[r, cc], Y[r, cc]
        put(d, rp[k], x, y, p["CS"] * 0.95, lerp(c[3], c[0], v ** 1.3), (0.35 + 0.65 * v) * dim(x, y))
    put_math(d, "MgSO", 5.5, 3.05, 0.32, hexrgb(c[6]), 0.8)                   # Fira Math 沒有 ₄：下標自己排
    X, Y = px(5.5, 3.05)
    d.text((X + fira(0.32 * U).getlength("MgSO") / 2 + 1, Y + 0.12 * U), "4", font=fira(0.2 * U), fill=(*hexrgb(c[6]), 204), anchor="lm")
    caption(d, "BR_DEEP", "Level 37 · 深水區", "Ripples spreading forever through characters sorted by ink", "37", "1")
    return img


# ---------------------------------------------------------------- 第二批：Level 1、2、4、6、7、10
@lru_cache(maxsize=40000)
def _mask(ch, s, a5, aq, series="Yo", w="R"):
    """字的灰階遮罩（s px，轉 a5×5 度，透明度 aq/10），快取起來給大量旋轉的字用。"""
    f = font(series, "TW", w, s)
    n = int(s * 1.5) + 4
    m = Image.new("L", (n, n), 0)
    ImageDraw.Draw(m).text((n / 2 - s / 2, n / 2 + 0.38 * s), ch, font=f, fill=int(255 * aq / 10), anchor="ls")
    return m.rotate(a5 * 5, resample=Image.BICUBIC) if a5 else m


def put_rot(img, ch, x, y, size, ang, rgb, alpha=1.0, series="Yo", w="R"):
    s = max(1, int(round(size * U)))
    m = _mask(ch, s, int(round(math.degrees(ang) / 5)), int(round(10 * min(1.0, max(0.0, alpha)))), series, w)
    X, Y = px(x, y)
    img.paste(rgb, (int(X - m.width / 2), int(Y - m.height / 2)), m)


def frac(v):
    return v - math.floor(v)


@lru_cache(maxsize=None)
def stack_items():
    """Level 1 的疊置層（和第 7 張同樣的幾何，另用一個亂數）：[(種類, 字, x, y, 大小, 深度 t)]。"""
    rng = np.random.default_rng(1)
    out, y = [], 3.3
    for i in range(24):
        s = 0.84 ** i
        Wd, cs, fh = 7.3 * s ** 0.3, 0.17 * s, 1.15 * s
        if cs * U < 2 or y < -3.9:
            break
        t = i / 24
        for k in range(int(2 * Wd / cs)):
            out.append(("slab", "混凝土"[k % 3], -Wd + (k + 0.5) * cs, y, cs, t))
        for k in range(-3, 4):
            x = k * 2.1 * s ** 0.5
            if abs(x) < Wd - 0.3 and rng.random() < 0.8:
                out.append(("light", "━", x, y - cs * 1.05, cs, t))
        m = max(2, int(Wd / (1.7 * s ** 0.5)))
        for k in range(-m, m + 1):
            x = k * 1.7 * s ** 0.5
            if abs(x) > Wd - 0.2:
                continue
            for j in range(1, int(fh / cs)):
                out.append(("pillar", "┃", x, y - j * cs, cs, t))
            if cs > 0.03:
                out.append(("num", str(2000 - i), x + cs * 0.15, y - fh * 0.5, cs * 0.7, t))
        yf = y - fh + cs * 0.6
        for _ in range(int(3 * s ** 0.3) + 1):
            x = rng.uniform(-Wd + 0.5, Wd - 0.5)
            for q in range(int(rng.integers(2, 5))):
                out.append(("puddle", "窪", x + q * cs, yf, cs * 0.9, t))
        y -= fh
    return out


def level1(t):
    P = B.BR_PAL["BR_GARAGE"]
    c, bgc = P["c"], P["bg"][1]
    img = background("BR_GARAGE").copy()
    d = AlphaDraw(img)
    blackout = 0.55 <= t < 0.72                                        # 斷電：大部分區域一片漆黑
    g = 0.22 if blackout else 1.0
    rng = np.random.default_rng(11)
    for kind, ch, x, y, s, tt in stack_items():
        if kind == "num":
            X, Y = px(x, y)
            d.text((X, Y), ch, font=fira(s * U), fill=(*lerp(c[6], bgc, min(1, tt * 1.1)), int(230 * g)), anchor="lm")
            continue
        col = {"slab": c[1], "light": c[3], "pillar": c[2], "puddle": c[4]}[kind]
        a = 0.9
        if kind == "light":
            a = 0.0 if blackout else 0.95 * (0.35 if frac(t * 5 + 0.37 * x) < 0.06 else 1.0)
        elif kind != "puddle":
            a *= g
        put(d, ch, x, y, s, lerp(col, bgc, min(1, tt * 1.1)), a * dim(x, y))
        if kind == "puddle" and rng.random() < 0.25:                    # 水窪蒸發的霧：往上飄
            ph = rng.random()
            u = frac(t + ph)
            put(d, "霧", x + 0.1 * math.sin(2 * math.pi * (t + ph)), y + 0.6 * s / 0.17 * u, s * 0.9, hexrgb(c[3]), 0.35 * (1 - u) * dim(x, y))
    d.text((W / 2 + 1.0 * U * 4, 40), "斷電" if blackout else "", font=font("Yo", "TW", "L", 16), fill=(*hexrgb(c[0]), 160), anchor="ls")
    caption(d, "BR_GARAGE", "Level 1 · 宜居區", "Stacked floors, flickering lights, a blackout, fog rising from the puddles", "1", "2")
    return img


def level2(t):
    P = B.BR_PAL["BR_PIPE"]
    c = P["c"]
    img = background("BR_PIPE").copy()
    d = AlphaDraw(img)
    cs, x0, y0 = 0.15, -6.85, 3.72
    rows, cols = int(6.2 / cs), int(13.7 / cs)
    M = _pipes(rows, cols)
    a = 2 * math.pi * t
    hot = [(cx + 0.6 * math.cos(a + k), cy + 0.4 * math.sin(a + k), s, amp * (0.8 + 0.2 * math.sin(a + 2 * k)))
           for k, (cx, cy, s, amp) in enumerate(_HOT)]
    quake = 0.03 * math.sin(2 * math.pi * 40 * t) if 0.30 <= t < 0.38 else 0.0    # 地震
    for (r, cc), m in np.ndenumerate(M):
        if not m:
            continue
        x, y = x0 + cc * cs + quake, y0 - r * cs
        T = max(-1.0, min(1.0, sum(am * math.exp(-((x - hx) ** 2 + (y - hy) ** 2) / (2 * s * s)) for hx, hy, s, am in hot)))
        col = lerp(c[1], c[3], T) if T > 0 else lerp(c[1], c[2], -T)
        key = (int(bool(m & 1)), int(bool(m & 2)), int(bool(m & 4)), int(bool(m & 8)))
        put(d, B.DBL[key], x, y, cs, col, 0.95 * dim(x, y), w="B")
    rng = np.random.default_rng(22)
    for _ in range(220):                                                # 雪：每 5 秒落下整整 1 或 2 圈
        x0f, y0f, v = rng.uniform(-6.8, 6.8), rng.uniform(0, 1), int(rng.integers(1, 3))
        y = 3.75 - 6.3 * frac(y0f + v * t)
        x = x0f + 0.12 * math.sin(2 * math.pi * (t * v + y0f))
        put(d, "雪", x, y, rng.uniform(0.09, 0.16), hexrgb(c[6]), rng.uniform(0.3, 0.75) * dim(x, y))
    d.text((32, 40), "↑ 北", font=font("Yo", "TW", "B", 16), fill=(*hexrgb(c[0]), 200), anchor="ls")
    caption(d, "BR_PIPE", "Level 2 · 管道噩夢", "Hot and cold drifting through the pipes, snow in both, and a small earthquake", "2", "2")
    return img


_HOT = [(-3.5, 1.8, 1.3, 1.0), (2.8, -0.6, 1.6, 1.0), (5.2, 2.6, 0.9, 0.8), (-0.6, -1.6, 1.4, -1.0), (0.9, 2.7, 1.2, -0.9), (-5.4, -0.6, 1.1, -0.8)]


@lru_cache(maxsize=None)
def _pipes(rows, cols):
    return B.pipe_mask(rows, cols, 95, seed=2)


def _box(d, rows, x0, y0, f, col, alpha=0.95, w="H", skip=" "):
    for j, row in enumerate(rows):
        for i, ch in enumerate(row):
            if ch not in skip:
                put(d, ch, x0 + i * f, y0 - j * f, f, col, alpha, w=w)


def level4(t):
    P = B.BR_PAL["BR_OFFICE"]
    c = P["c"]
    img = background("BR_OFFICE").copy()
    d = AlphaDraw(img)
    x0, x1, y0, y1 = -0.9, 6.6, -1.5, 3.45
    flash = 0.62 <= t < 0.65                                            # 罕見的雷暴：一道閃光
    for k in range(3):                                                  # 不會動的雲（閃電時才看清楚）
        for i in range(28):
            put(d, "雲", x0 + 0.3 + i * 0.27 + 0.13 * k, y1 - 0.35 - 0.24 * k, 0.24, hexrgb(c[3]), (0.7 if flash else 0.22) - 0.05 * k)
    rng = np.random.default_rng(4)
    span = (y1 - 0.2) - (y0 + 0.4)
    for _ in range(240):                                                # 雨：5 秒落下兩圈
        x, y0r, sz, op = rng.uniform(x0 + 0.2, x1 - 0.2), rng.uniform(0, 1), rng.uniform(0.09, 0.17), rng.uniform(0.25, 0.7)
        y = (y1 - 0.2) - span * frac(y0r + 2 * t)
        xx = x + 0.18 * (y - y1)
        if not (x0 + 0.15 < xx < x1 - 0.15):
            xx = x0 + 0.15 + frac((xx - x0 - 0.15) / (x1 - x0 - 0.3)) * (x1 - x0 - 0.3)
        for q in range(int(rng.integers(2, 6))):
            yy = y - 1.15 * sz * q
            if yy < y0 + 0.15:
                break
            put_rot(img, "淅瀝"[q % 2], xx + 0.05 * q, yy, sz, -0.18, hexrgb(c[0] if flash else c[6]), op * (1 - 0.12 * q))
    f = 0.22
    nx, ny = int(round((x1 - x0) / f)), int(round((y1 - y0) / f))
    xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
    for i in range(nx + 1):
        x = x0 + i * f
        for y, top in ((y1, True), (y0, False), (ym, None)):
            ch = ("┏" if top else ("┗" if top is False else "┣")) if i == 0 else (("┓" if top else ("┛" if top is False else "┫")) if i == nx else
                 (("┳" if top else ("┻" if top is False else "╋")) if abs(x - xm) < f / 2 else "━"))
            put(d, ch, x, y, f, hexrgb(c[2]), 0.95, w="H")
    for j in range(1, ny):
        y = y0 + j * f
        if abs(y - ym) >= f / 2:
            for x in (x0, xm, x1):
                put(d, "┃", x, y, f, hexrgb(c[2]), 0.95, w="H")
    for i in range(int(13.8 / 0.2)):
        x = -6.85 + i * 0.2
        for j in range(4):
            y = -1.95 - j * 0.2
            dent = any(abs(x - dx) < w and abs(y - dy) < 0.25 for dx, dy, w in ((-4.9, -2.15, 0.7), (-2.6, -2.25, 0.5), (1.8, -2.05, 0.9), (4.6, -2.2, 0.6)))
            put(d, "凹" if dent else "毯", x, y, 0.19, hexrgb(c[1] if dent else c[4]), (0.75 if dent else 0.35) * dim(x, y))
    _box(d, ["┏━━━━┓", "┃杏仁水┃", "┃希臘火┃", "┃ ？？ ┃", "┃┏━━┓┃", "┗┻━━┻┛"], -4.6, 1.6, 0.26, hexrgb(c[2]), 0.9, w="R")
    caption(d, "BR_OFFICE", "Level 4 · 廢棄的辦公室", "Rain that never stops; once, a flash of lightning shows the clouds have not moved", "4", "宜居")
    return img


@lru_cache(maxsize=None)
def tundra_items():
    rng = np.random.default_rng(6)
    pits = [(-4.6, -1.3, 1.1, 0.35), (1.0, -2.0, 1.6, 0.45), (3.5, -0.9, 0.8, 0.25)]
    out = []
    for j in range(16):
        dd = 0.05 * 1.24 ** j
        y, s = -0.25 - dd, 0.08 + 0.2 * dd
        if y < -3.0:
            break
        x = -7.1
        while x < 7.1:
            if not any(((x - a) / w_) ** 2 + ((y - b) / h_) ** 2 < 1 for a, b, w_, h_ in pits):
                out.append(("石岩枯草石岩"[int(rng.integers(6))], x, y, s))
            x += s * rng.uniform(0.9, 1.4)
    return out


def level6(t):
    P = B.BR_PAL["BR_DARK"]
    c = P["c"]
    img = background("BR_DARK").copy()
    d = AlphaDraw(img)
    xs = -9.8 + 17.6 * t                                                # 一條「調亮 ×4」的帶子從左掃到右（t = 0、1 時都在畫面外）
    gain = lambda x: 4.0 if xs <= x < xs + 2.4 else 1.0              # noqa: E731

    def lit(h, x):
        return tuple(min(255, int(v * gain(x))) for v in hexrgb(h))
    for ch, x, y, s in tundra_items():
        put(d, ch, x, y, s, lit(c[1] if ch in "石岩" else c[5], x), 0.9 * dim(x, y))
    ext = FF.block_chars(FF.font_path("Yo", "R"), 0, 0x20000, 0x2A6DF)
    rng = np.random.default_rng(int(t * 10) % 10)                       # 方尖碑上的古字每半秒換一次（10 步一循環）
    for dx, top in ((-0.2, 2.75), (0.0, 3.05), (0.2, 2.75)):
        y = -0.3
        while y < top:
            put(d, ext[int(rng.integers(len(ext)))], 0.9 + dx * 1.1, y, 0.21, lit(c[3], 0.9), 0.95)
            y += 0.22
    rng = np.random.default_rng(66)
    for _ in range(26):                                                 # 幻聽：忽隱忽現
        x, y, ph = rng.uniform(-6.8, 6.8), rng.uniform(0.4, 3.5), rng.uniform()
        word = ["鳥鳴", "沙沙", "有人", "啾啾", "腳步"][int(rng.integers(5))]
        a = max(0.0, math.sin(2 * math.pi * (t + ph))) ** 2
        for q, ch in enumerate(word):
            put(d, ch, x + q * 0.2, y, 0.18, lit(c[2], x), 0.95 * a)
    for xe in (xs, xs + 2.4):
        if -7.2 < xe < 7.2:
            for j in range(int(7.6 / 0.25)):
                put(d, "┊", xe, 3.7 - j * 0.25, 0.25, hexrgb(c[3]), 0.6)
    caption(d, "BR_DARK", "Level 6 · 熄燈", "A brightening strip sweeps through total darkness; the obelisk keeps rewriting itself", "6", "未定")
    return img


def level7(t):
    P = B.BR_PAL["BR_ABYSS"]
    c = P["c"]
    img = background("BR_ABYSS").copy()
    d = AlphaDraw(img)
    a = 2 * math.pi * t
    for sign, y0, rot, cols, rows in ((-1, 0.0, 0.0, (c[2], c[4]), 15), (1, 2.0, math.pi, (c[2], c[5]), 14)):   # GIF 是單色底：近處的海改淺色才看得到
        rng = np.random.default_rng(7 + rows)
        for j in range(rows):
            dd = 0.05 * 1.32 ** j
            y, s = y0 + sign * dd, 0.07 + 0.26 * dd
            if y < -3.0 or y > 3.95:
                break
            tt = j / rows
            x = -7.2 + rng.uniform(0, s)
            while x < 7.2:
                yy = y + 0.12 * s * math.sin(1.1 * x - a + 0.4 * j)    # 彼物經過時的涌浪
                put_rot(img, "海", x, yy, s, rot, lerp(cols[0], cols[1], tt), (0.45 + 0.5 * tt) * dim(x, yy))
                x += s * 1.12
    nwall = int(2.0 / 0.22) + 3
    for i in range(5):                                                  # 水牆往上流：5 秒走 4 格
        for j in range(nwall):
            y = -0.25 + 0.22 * ((j + 4 * t) % nwall)
            put_rot(img, "水", 3.55 + i * 0.22, y, 0.21, -math.pi / 2, hexrgb(c[1]), 0.85)
    rng = np.random.default_rng(77)
    for _ in range(120):
        x, y, ph = rng.uniform(-6.9, 6.9), rng.uniform(0.15, 1.9), rng.uniform()
        put(d, "霧", x + 0.3 * math.sin(2 * math.pi * (t + ph)), y, rng.uniform(0.1, 0.2), hexrgb(c[4]), rng.uniform(0.05, 0.14))
    _box(d, ["┏━━━┓", "┃ 艙 ┃", "┗━━━┛"], -3.4, -0.75, 0.22, hexrgb(c[6]))
    put(d, "船", 6.0, 0.06, 0.09, hexrgb(c[4]), 0.3 + 0.25 * math.sin(a) ** 2)
    caption(d, "BR_ABYSS", "Level 7 · 深海恐懼症", "A slow swell under the hanging sea; the wall of water flows upward", "7", "3")
    return img


@lru_cache(maxsize=None)
def wheat_items():
    rng = np.random.default_rng(10)
    out, j = [], 0
    while True:
        dd = 0.035 * 1.22 ** j
        y = 1.0 - dd
        if y < -1.45 + 0.12:
            break
        s = 0.06 + 0.2 * dd
        hedge = j % 5 == 3
        x = -7.2 + rng.uniform(0, s)
        while x < 7.2:
            track = abs(abs(x) - (0.12 + 0.55 * dd)) < 0.5 * s
            mid = abs(x) < 0.12 + 0.55 * dd - 0.5 * s
            out.append(("track" if track else "mid" if mid else "hedge" if hedge else "wheat", x, y, s, dd))
            x += s * 1.05
        j += 1
    return out


def level10(t):
    P = B.BR_PAL["BR_WHEAT"]
    c = P["c"]
    img = background("BR_WHEAT").copy()
    d = AlphaDraw(img)
    a = 2 * math.pi * t
    for k in range(3):
        for i in range(40):
            put(d, "雲", -7.0 + i * 0.36 + 0.18 * k, 3.3 - 0.45 * k, 0.32, hexrgb(c[6]), 0.18 - 0.04 * k)
    for kind, x, y, s, dd in wheat_items():
        if kind == "track":
            put(d, "轍", x, y, s * 0.9, hexrgb(c[4]), 0.9)
        elif kind == "mid":
            put(d, "草", x, y, s * 0.8, hexrgb(c[3]), 0.6)
        elif kind == "hedge":
            put(d, "樹", x, y, s * 1.1, hexrgb(c[3]), 0.95)
        else:
            wave = math.sin(1.4 * x - 3.0 * dd + 0.6 - a)                # 風吹過麥田
            put_rot(img, "麥", x, y, s, -0.32 * wave, lerp(c[2], c[1], 0.5 + 0.5 * wave), 0.95 * dim(x, y))
    rng = np.random.default_rng(100)
    for i in range(int(14.2 / 0.16)):
        x = -7.05 + i * 0.16
        put(d, "━", x, -1.45, 0.16, hexrgb(c[4]), 0.9)
        for k in range(1, 7):
            y = -1.45 - k * 0.17
            if y < -2.62:
                break
            if k == 3:
                put(d, "┄", x, y, 0.16, hexrgb(c[0]), 0.6 * dim(x, y))
            elif k > 3:
                ph = rng.uniform()
                put_rot(img, "蟲", x, y, 0.15, 0.6 * math.sin(2 * math.pi * (t + ph)), hexrgb(c[5]), 0.9 * dim(x, y))
            else:
                put(d, "土", x, y, 0.15, hexrgb(c[4]), 0.8 * dim(x, y))
    X, Y = px(6.55, -1.45 - 2 * 0.17)
    d.text((X, Y), "1 m", font=fira(0.16 * U), fill=(*hexrgb(c[0]), 216), anchor="mm")
    caption(d, "BR_WHEAT", "Level 10 · 豐裕", "Wind through endless wheat; a metre down, the worms never rest", "10", "1")
    return img


LEVELS = {"0": (level0, "L00_Lobby_loop"), "11": (level11, "L11_UnevenGravity_loop"), "37": (level37, "L37_DeepWater_loop"),
          "1": (level1, "L01_Habitable_loop"), "2": (level2, "L02_PipeDreams_loop"), "4": (level4, "L04_RainyOffice_loop"),
          "6": (level6, "L06_LightsOut_loop"), "7": (level7, "L07_Thalassophobia_loop"), "10": (level10, "L10_Abundance_loop")}


def frames(level, n=100):
    f = LEVELS[level][0]
    return [f(i / n) for i in range(n)]


def save_gif(fr, out, fps=20, scale=1.0, colors=256):
    if scale != 1.0:
        fr = [im.resize((int(W * scale), int(H * scale)), Image.LANCZOS) for im in fr]
    sample = Image.new("RGB", (fr[0].width, fr[0].height * 4))
    for k, i in enumerate(np.linspace(0, len(fr) - 1, 4).astype(int)):
        sample.paste(fr[i], (0, k * fr[0].height))
    pal = sample.quantize(colors, method=Image.MEDIANCUT)
    q = [im.quantize(palette=pal, dither=Image.NONE) for im in fr]
    q[0].save(out, save_all=True, append_images=q[1:], duration=int(1000 / fps), loop=0, optimize=True, disposal=1)
    return out.stat().st_size


def make(level, n=100, fps=20, out_dir=None, suffix="_v2"):
    """suffix：2026-11-17 修正透明度後的版本另存成 <名稱>_v2.gif（原本沒有後綴的檔案是透明度被忽略的舊版，保留不動）。"""
    out_dir = Path(out_dir) if out_dir else OUT
    out_dir.mkdir(parents=True, exist_ok=True)
    fr = frames(level, n)
    stem = LEVELS[level][1] + suffix
    big = out_dir / f"{stem}.gif"
    small = out_dir / f"{stem}_small.gif"
    for f in (big, small):
        if f.exists():
            print("skip (exists, never overwrite):", f.name)
    if not big.exists():
        print(big.name, f"{save_gif(fr, big, fps) / 1e6:.1f} MB")
    if not small.exists():
        done = False
        for scale in (0.75, 0.6, 0.5, 0.4, 0.33):            # 格數不變；先減顏色、再縮邊長，直到 < 5 MB（字多的畫面縮太小會糊）
            for colors in (128, 64, 32):
                size = save_gif(fr, small, fps, scale, colors)
                if size < 5e6:
                    done = True
                    break
            if done:
                break
        assert size < 5e6, (small.name, size)
        print(small.name, f"scale {scale}", f"{colors} colors", f"{size / 1e6:.1f} MB")


def check():
    for lv, (f, _) in LEVELS.items():
        a, b = np.asarray(f(0.0)), np.asarray(f(1.0))
        assert (a == b).all(), lv                               # 無縫：t = 1 和 t = 0 一樣
    assert len(ramp()) == len(RAMP_CANDIDATES) + 1
    assert B.BR_PAL["BR_LOBBY"]["c"][1] == "#D8C25A"
    return "ok"


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or args == ["--check"]:                       # 不帶參數只做檢查（combkit 的自我測試會用 python -m 逐一跑模組）
        print("back_gif check", check() if FF.fonts_installed() else "ok (fonts not installed, skipped)")
    else:
        for lv in (list(LEVELS) if args == ["all"] else args):
            make(lv)
