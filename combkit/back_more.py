"""
back_more.py —— 後室 Level 0–19 裡還沒做的 12 個 level（3、5、8、9、12、13、14、15、16、17、18、19），
各兩張 4K 桌布（13–36）＋一段 5 秒、無縫循環的 GIF（720p）。一樣只用字：Pillow 直接拿源樣明體、源起明體、Fira Math 的字型檔畫字。

    每一個畫面是一個函式 f(cv, t)：cv 是 Canvas（畫面座標和 ManimGL 相同：寬 14.22、高 8 個單位，原點在中心），t ∈ [0, 1) 是循環裡的位置。
    桌布 = f(cv, 0) 畫在 3840×2160、徑向漸層底；GIF = 同一個 f 在 1280×720、單色底上畫 100 格（GIF 只有 256 色，漸層會出色階）。
    所有隨時間變的量都是 t 的整數倍週期函式，所以 t = 1 的畫面和 t = 0 逐像素相同（check() 斷言）。

    Canvas.put(字, x, y, 大小, 顏色, 透明度, w=字重, ang=角度)  顏色可給調色盤索引（0–6）或 "#RRGGBB"
    corridor(cv, cell, …)          一點透視的走廊（Level 0 第 1 張的做法），cell(面, k, j, x, y, z) 決定每一格是什麼字；可彎、可往前走
    boundary_loops(M)              格子集合的邊界 → 一圈圈封閉迴路（Level 3 的電路），check() 驗證邊數與度數
    braid_maze(R, C, seed, extra)  生成樹再加幾條邊 → 有環也有死路的走廊（Level 19）
    PLATES、GIFS                   編號 → 畫面；GIF 用每個 level 裡比較適合動的那一張

用法（在 codes\\ 裡）：
    python back_more.py                 只跑 check()
    python back_more.py preview [n…]    960×540 預覽到 ..\\previews\\（可覆蓋），再拼成 sheet_3.png、sheet_4.png
    python back_more.py final [n…]      3840×2160 成品到 ..\\wallpapers\\4k\\（已存在就跳過，絕不覆寫）
    python back_more.py gif [level…]    GIF ＋ _small.gif 到 ..\\wallpapers\\4k\\（已存在就跳過）
    python back_more.py all             final ＋ gif
設定出自 Backrooms Wiki 中文站（CC BY-SA），沒有引用原文句子，只用頁面上的設定與名稱。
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
try:
    import back_gif as G
except ImportError:
    from combkit import back_gif as G
from combkit import font_forms as FF   # noqa: E402

FW = 8 * 16 / 9
TAU = 2 * math.pi
OUT = HERE.parent / "wallpapers" / "4k"
PREV = HERE.parent / "previews"
_h = G._h


def hexrgb(h):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


def C(c):
    return hexrgb(c) if isinstance(c, str) else tuple(int(v) for v in c)


def mix(a, b, t):
    a, b, t = C(a), C(b), min(1.0, max(0.0, t))
    return tuple(int(round(a[i] + (b[i] - a[i]) * t)) for i in range(3))


def frac(v):
    return v - math.floor(v)


@lru_cache(maxsize=None)
def font(series, w, px):
    return ImageFont.truetype(str(FF.font_path(series, w)), max(1, int(px)), index=0)


@lru_cache(maxsize=None)
def fira(px):
    return ImageFont.truetype(str(FF.FIRA), max(1, int(px)))


@lru_cache(maxsize=80000)
def _mask(ch, s, a3, aq, series, w):
    """字的灰階遮罩：s px、轉 a3×3 度、透明度 aq/20。"""
    n = int(s * 1.5) + 4
    m = Image.new("L", (n, n), 0)
    ImageDraw.Draw(m).text((n / 2 - s / 2, n / 2 + 0.38 * s), ch, font=font(series, w, s), fill=int(255 * aq / 20), anchor="ls")
    return m.rotate(a3 * 3, resample=Image.BICUBIC) if a3 else m


@lru_cache(maxsize=None)
def ext_b():
    return FF.block_chars(FF.font_path("Yo", "R"), 0, 0x20000, 0x2A6DF)


class Field:
    """平滑的雜訊場：幾個方向、頻率、相位隨機的餘弦相加，值大約在 −2…2。可以吃 numpy 陣列。"""

    def __init__(self, seed, n=7, lo=0.4, hi=1.3):
        r = np.random.default_rng(seed)
        self.k, self.th, self.ph = r.uniform(lo, hi, n), r.uniform(0, TAU, n), r.uniform(0, TAU, n)
        self.s = math.sqrt(2.0 / n)

    def __call__(self, x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        v = sum(np.cos(k * (x * math.cos(a) + y * math.sin(a)) + p) for k, a, p in zip(self.k, self.th, self.ph))
        return v * self.s


class Canvas:
    def __init__(self, pal, W=1280, H=720, flat=True, center=(0.5, 0.45), spread=1.0, seed=0):
        P = B.BR_PAL[pal]
        self.pal, self.W, self.H, self.U, self.k = pal, W, H, W / FW, W / 1280
        self.c = [hexrgb(h) for h in P["c"]]
        self.ink = hexrgb(P["ink"])
        b0, b1 = (np.array(hexrgb(h), np.float32) for h in P["bg"])
        self.bg = tuple(int(v) for v in 0.7 * b0 + 0.3 * b1)
        if flat:
            self.img = Image.new("RGB", (W, H), self.bg)
        else:
            yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
            r = np.hypot((xx / W - center[0]) * 16 / 9, yy / H - center[1]) / (1.05 * spread)
            tt = (np.clip(r, 0, 1) ** 1.15)[..., None]
            a = b0 * (1 - tt) + b1 * tt + np.random.default_rng(seed).normal(0, 1.1, (H, W, 1)).astype(np.float32)
            self.img = Image.fromarray(np.clip(a, 0, 255).astype(np.uint8), "RGB")
        self.used = set()

    def col(self, c):
        return self.c[c] if isinstance(c, (int, np.integer)) else C(c)

    def fog(self, c, t):
        return mix(self.col(c), self.bg, t)

    def px(self, x, y):
        return self.W / 2 + x * self.U, self.H / 2 - y * self.U

    def put(self, ch, x, y, size, c, a=1.0, w="R", ang=0.0, series="Yo", nodim=False):
        if not nodim:
            a *= G.dim(x, y)
        s = int(round(size * self.U))
        if a < 0.02 or s < 1:
            return
        X, Y = self.px(x, y)
        if X < -s or X > self.W + s or Y < -s or Y > self.H + s:
            return
        self.used.add(ch)
        a3 = int(round(math.degrees(ang) / 3)) % 120
        m = _mask(ch, s, a3, int(round(20 * min(1.0, a))), series, w)   # Pillow 的 text() 在 RGB 圖上不理 fill 的透明度，一律用遮罩貼
        self.img.paste(self.col(c), (int(round(X - m.width / 2)), int(round(Y - m.height / 2))), m)

    def text(self, X, Y, s, fnt, rgb, a=1.0, anchor="mm"):
        """一串字（像素座標、Pillow 的 anchor），透明度照算。"""
        l, t_, r, b = fnt.getbbox(s, anchor=anchor)
        if r <= l or b <= t_:
            return
        m = Image.new("L", (r - l + 2, b - t_ + 2), 0)
        ImageDraw.Draw(m).text((1 - l, 1 - t_), s, font=fnt, fill=int(round(255 * min(1.0, max(0.0, a)))), anchor=anchor)
        self.img.paste(C(rgb), (int(round(X + l - 1)), int(round(Y + t_ - 1))), m)

    def word(self, s, x, y, size, c, a=1.0, gap=1.0, **kw):
        for i, ch in enumerate(s):
            if ch != " ":
                self.put(ch, x + i * size * gap, y, size, c, a, **kw)

    def latin(self, s, x, y, size, c, a=1.0, anchor="mm", nodim=False):
        if not nodim:
            a *= G.dim(x, y)
        X, Y = self.px(x, y)
        self.text(X, Y, s, fira(size * self.U), self.col(c), a, anchor)

    def caption(self, title, sub, level, klass):
        k, ink, W, H = self.k, self.ink, self.W, self.H
        self.text(36 * k, H - 62 * k, title, font("Ki", "B", 30 * k), ink, 0.95, "ls")
        self.text(36 * k, H - 34 * k, sub, font("Yo", "L", 15 * k), ink, 0.73, "ls")
        self.text(W - 26 * k, H - 20 * k, G.SOURCE, font("Yo", "L", 10 * k), ink, 0.5, "rs")
        self.text(W - 30 * k, 34 * k, f"BACKROOMS  ·  LEVEL {level}  ·  CLASS {klass}", font("Yo", "L", 12 * k), ink, 0.55, "rs")


def corridor(cv, cell, F=4.2, Wd=1.6, Hd=1.1, Z0=1.6, Z1=17.0, S=0.22, HY=0.25, shift=0.0, bend=0.0, fogk=0.85, end=True, w="M"):
    """一點透視的走廊。cell(面, k, j, x, y, z) → (字, 顏色, 透明度[, 字重]) 或 None；面是 L、R（牆）、F（地）、C（天花板）、E（盡頭）。
    k 是沿深度的排號（往前走時排號跟著字走，所以以 k % K 為週期的圖樣在 shift = K·S 時接回原樣）。回傳投影函式 proj(x, y, z)。"""
    rows, cols = int(round(2 * Hd / S)), int(round(2 * Wd / S))
    items = []
    for k in range(int(math.floor((Z0 + shift) / S)) - 1, int(math.ceil((Z1 + shift) / S)) + 1):
        z = k * S - shift
        if not (Z0 <= z < Z1):
            continue
        for j in range(rows):
            y = -Hd + (j + 0.5) * S
            items.append((z, "L", k, j, -Wd, y))
            items.append((z, "R", k, j, Wd, y))
        for i in range(cols):
            x = -Wd + (i + 0.5) * S
            items.append((z, "F", k, i, x, -Hd))
            items.append((z, "C", k, i, x, Hd))
    if end:
        for j in range(rows):
            for i in range(cols):
                items.append((Z1, "E", 0, (i, j), -Wd + (i + 0.5) * S, -Hd + (j + 0.5) * S))
    items.sort(key=lambda q: -q[0])

    def proj(x, y, z):
        return F * (x + bend * (z - Z0) ** 2) / z, F * y / z + HY

    for z, sf, k, j, x, y in items:
        r = cell(sf, k, j, x, y, z)
        if not r:
            continue
        X, Y = proj(x, y, z)
        tz = (z - Z0) / (Z1 - Z0)
        cv.put(r[0], X, Y, S * F / z * 0.94, cv.fog(r[1], tz ** 0.8 * fogk), r[2], w=r[3] if len(r) > 3 else w)
    return proj


def ring(cv, cx, cy, r, n, ch, size, c, a=1.0, ang0=0.0, tangent=True, sy=1.0, **kw):
    for i in range(n):
        u = ang0 + TAU * i / n
        cv.put(ch, cx + r * math.cos(u), cy + sy * r * math.sin(u), size, c, a, ang=(u + math.pi / 2) if tangent else 0.0, **kw)


def segment(cv, p, q, ch, step, size, c, a=1.0, rot=True, **kw):
    (x0, y0), (x1, y1) = p, q
    L = math.hypot(x1 - x0, y1 - y0)
    n = max(1, int(round(L / step)))
    ang = math.atan2(y1 - y0, x1 - x0) if rot else 0.0
    for i in range(n):
        u = (i + 0.5) / n
        cv.put(ch, x0 + (x1 - x0) * u, y0 + (y1 - y0) * u, size, c, a, ang=ang, **kw)


def box(cv, x0, y0, x1, y1, f, c, a=0.95, heavy=True, w="H"):
    """方框字元畫的框（左下 x0,y0、右上 x1,y1，格子 f）。"""
    hz, vt, tl, tr, bl, br = ("━", "┃", "┏", "┓", "┗", "┛") if heavy else ("═", "║", "╔", "╗", "╚", "╝")
    nx, ny = max(1, math.ceil((x1 - x0) / f - 1e-9)), max(1, math.ceil((y1 - y0) / f - 1e-9))
    fx, fy = (x1 - x0) / nx, (y1 - y0) / ny                             # 間距 ≤ 字的大小：邊和角一定接得上
    for i in range(nx + 1):
        x = x0 + i * fx
        cv.put(tl if i == 0 else tr if i == nx else hz, x, y1, f, c, a, w=w)
        cv.put(bl if i == 0 else br if i == nx else hz, x, y0, f, c, a, w=w)
    for j in range(1, ny):
        cv.put(vt, x0, y0 + j * fy, f, c, a, w=w)
        cv.put(vt, x1, y0 + j * fy, f, c, a, w=w)


def fill_shape(cv, inside, g, pick, x0=-7.15, x1=7.15, y0=-4.0, y1=4.0):
    """格子 g 掃過矩形，inside(x, y) 為真的格子交給 pick(x, y) → (字, 顏色, 透明度[, 大小]) 或 None。"""
    for y in np.arange(y1 - g / 2, y0, -g):
        for x in np.arange(x0 + g / 2, x1, g):
            if inside(x, y):
                r = pick(x, y)
                if r:
                    cv.put(r[0], x, y, r[3] if len(r) > 3 else g * 0.96, r[1], r[2])


# ================================================================ Level 3 電氣室
def l3_station(cv, t=0.0):
    K, ext = 6, ext_b()

    def cell(sf, k, j, x, y, z):
        km = k % K
        if sf in "LR":
            if j == 0:
                return ("═", 5, 0.9, "B")                              # 牆裡的管子：有時裝滿沸水
            if j >= 8:
                return ("─", 4, 0.85)                                  # 貫穿整層的導線
            if sf == "L" and km == 2 and j in (4, 5):                   # 看不懂的標誌，後面連著數字
                n = int(_h(k, j, 3) * len(ext))
                return ("發明"[j - 4] if _h(k // K, 7) < 0.3 else (ext[n] if j == 5 else "0123456789"[n % 10]), 3, 0.95, "B")
            if sf == "R" and km in (4, 5) and 2 <= j <= 6:
                return ("▦", 2, 0.9)                                   # 變壓器、電路板
            return ("電", 1, 0.75)
        if sf == "F":
            return ("井", 0, 0.95, "B") if km == 3 and abs(x) < 0.25 else ("鐵", 2, 0.8)
        if sf == "C":
            return ("━", 6, 1.0, "B") if km == 1 and abs(x) < 0.5 else ("□", 2, 0.55)
        return ("電", 2, 0.45)

    corridor(cv, cell, fogk=0.9)
    r = np.random.default_rng(3)
    for _ in range(40):                                                 # 火花
        x, y = r.uniform(-3.2, 3.2), r.uniform(0.9, 2.7)
        cv.put("＊", x, y, r.uniform(0.05, 0.12), 3, r.uniform(0.3, 0.8))
    cv.latin("32–46 °C", 5.4, 2.7, 0.2, 0, 0.6)


SGL = {(0, 1, 0, 1): "─", (1, 0, 1, 0): "│", (0, 1, 1, 0): "╭", (0, 0, 1, 1): "╮", (1, 1, 0, 0): "╰", (1, 0, 0, 1): "╯",
       (1, 1, 1, 1): "┼"}


def boundary_loops(M):
    """格子集合 M（bool R×C）的邊界 → 封閉迴路的串列（每條是格點 (i, j) 的序列，首尾相同）＋鄰接表。
    格點 (i, j) 是第 i 列、第 j 行格子的左上角。邊界上每個格點的度數是 2 或 4，所以一定能拆成迴路。"""
    R, Cn = M.shape
    P = np.zeros((R + 2, Cn + 2), bool)
    P[1:-1, 1:-1] = M
    adj = {}

    def add(u, v):
        adj.setdefault(u, []).append(v)
        adj.setdefault(v, []).append(u)

    for i in range(R + 1):
        for j in range(Cn):
            if P[i, j + 1] != P[i + 1, j + 1]:
                add((i, j), (i, j + 1))
    for i in range(R):
        for j in range(Cn + 1):
            if P[i + 1, j] != P[i + 1, j + 1]:
                add((i, j), (i + 1, j))
    used, loops = set(), []
    for u in sorted(adj):
        for v in adj[u]:
            if frozenset((u, v)) in used:
                continue
            path, prev, cur = [u], u, v
            used.add(frozenset((u, v)))
            while True:
                path.append(cur)
                if cur == u:
                    break
                cand = [q for q in adj[cur] if frozenset((cur, q)) not in used]
                turn = [q for q in cand if (q[0] - cur[0], q[1] - cur[1]) != (cur[0] - prev[0], cur[1] - prev[1])]
                nxt = (turn or cand)[0]
                used.add(frozenset((cur, nxt)))
                prev, cur = cur, nxt
            loops.append(path)
    return loops, adj


@lru_cache(maxsize=None)
def circuits():
    g = 0.2
    out = []
    for seed, thr, off, col, arr in ((31, 0.35, 0.0, 1, 4), (47, 0.55, 0.1, 2, 3)):
        f = Field(seed, n=9, lo=0.7, hi=1.9)
        X0, Y0 = -7.1 + off, 3.95 - off
        R, Cn = int(7.9 / g), int(14.1 / g)
        ys, xs = Y0 - (np.arange(R) + 0.5) * g, X0 + (np.arange(Cn) + 0.5) * g
        M = f(xs[None, :], ys[:, None]) > thr
        loops, adj = boundary_loops(M)
        out.append((g, X0, Y0, M, loops, adj, col, arr))
    return tuple(out)


def l3_circuit(cv, t=0.0):
    out = t % 1 >= 0.62 and t % 1 < 0.72                               # 斷電（頁面註腳：這一帶時常斷電）
    gain = 0.25 if out else 1.0
    r = np.random.default_rng(14)
    comp = []
    for g, X0, Y0, M, loops, adj, col, arr in circuits():
        xy = lambda v: (X0 + v[1] * g, Y0 - v[0] * g)                  # noqa: E731
        for v, nb in adj.items():
            key = tuple(int(q in nb) for q in ((v[0] - 1, v[1]), (v[0], v[1] + 1), (v[0] + 1, v[1]), (v[0], v[1] - 1)))
            x, y = xy(v)
            cv.put(SGL[key], x, y, g, col, 0.9 * gain, w="M")
        for path in loops:                                              # 電流：沿迴路走的箭頭，每 5 秒走過一個箭頭間距（約 5 格）
            L = len(path) - 1
            m = max(1, L // 5)
            sp = L / m                                                  # 箭頭等距，t = 1 時每個箭頭正好走到下一個的位置
            for k in range(m):
                s = (k + t) * sp % L
                i0 = int(s)
                (ax, ay), (bx, by) = xy(path[i0]), xy(path[i0 + 1])
                u = s - i0
                ch = "→" if bx > ax else "←" if bx < ax else "↑" if by > ay else "↓"
                cv.put(ch, ax + (bx - ax) * u, ay + (by - ay) * u, g * 0.95, arr, 0.95 * gain, w="B")
        inside = np.argwhere(M)
        for i, j in inside[r.choice(len(inside), size=min(len(inside), 26), replace=False)]:
            x, y = X0 + (j + 0.5) * g, Y0 - (i + 0.5) * g
            if not (y < -2.3 and x < 1.5) and not (y > 3.2 and x > 2.0):      # 避開標題與右上角標籤
                comp.append((x, y))
    for n, (x, y) in enumerate(comp):
        if n % 4 == 0:
            cv.put("變", x, y, 0.34, 0, 0.8 * gain, w="B")
        else:
            cv.put("阻容閘板沸"[n % 5], x, y, 0.17, 6, 0.6 * gain)
    for i in range(14):                                                 # 火花：各自以 5 秒 1–3 次的節奏閃
        x, y, f, ph = r.uniform(-6.5, 6.5), r.uniform(-2.2, 3.6), int(r.integers(1, 4)), r.uniform()
        a = max(0.0, math.sin(TAU * (f * t + ph))) ** 8
        if not out:
            cv.put("＊", x, y, 0.22, 3, a, w="B")
    cv.word("沒有起點，也沒有終點", -6.6, 3.62, 0.15, 0, 0.75)
    cv.latin("I = const", 5.7, 2.95, 0.22, 4, 0.8)


# ================================================================ Level 5 恐怖旅館
PORTRAITS = [(-4.95, 0.55), (-2.5, 0.55), (2.5, 0.55), (4.95, 0.55)]


def face(cv, cx, cy, look, a=1.0, sc=1.0):
    for y in np.arange(cy - 0.66 * sc, cy + 0.67 * sc, 0.11 * sc):    # 石化的臉
        for x in np.arange(cx - 0.48 * sc, cx + 0.49 * sc, 0.11 * sc):
            if ((x - cx) / (0.48 * sc)) ** 2 + ((y - cy) / (0.66 * sc)) ** 2 < 1:
                cv.put("石", x, y, 0.105 * sc, 6, 0.35 * a)
    for s in (-1, 1):
        cv.put("目", cx + s * 0.2 * sc, cy + 0.15 * sc, 0.2 * sc, 0, 0.9 * a, w="B")
        cv.put("●", cx + s * 0.2 * sc + look * sc, cy + 0.13 * sc, 0.07 * sc, 2, a)
    cv.put("一", cx, cy - 0.3 * sc, 0.22 * sc, 0, 0.8 * a)


def l5_hall(cv, t=0.0):
    for row in range(9):                                                # 地板：金與酒紅的菱形
        y = -1.95 - row * 0.24
        for i in range(60):
            x = -7.05 + i * 0.24 + 0.12 * (row % 2)
            cv.put("◆" if (i + row) % 2 else "◇", x, y, 0.22, 1 if (i + row) % 3 else 2, 0.8)
    segment(cv, (-7.2, -1.72), (7.2, -1.72), "═", 0.2, 0.2, 1, 0.9)
    for px in (-6.2, -3.72, -1.28, 1.28, 3.72, 6.2):                    # 壁柱＋頂上的扇形
        for j in range(19):
            cv.put("║", px, -1.55 + j * 0.22, 0.22, 1, 0.85)
        for q in range(7):
            u = math.pi * (0.15 + 0.7 * q / 6)
            for s in range(1, 5):
                cv.put("│", px + 0.15 * s * math.cos(u), 2.75 + 0.15 * s * math.sin(u), 0.14, 4, 0.7, ang=u - math.pi / 2)
    for n, (cx, cy) in enumerate(PORTRAITS):                             # 肖像：眼睛跟著你
        box(cv, cx - 0.8, cy - 1.0, cx + 0.8, cy + 1.0, 0.16, 1, 0.95, heavy=False)
        face(cv, cx, cy, 0.05 * math.sin(TAU * t + 0.4 * n))
    for j in range(10):                                                 # 中間的拱門：門後還是門
        u = math.pi * j / 9
        cv.put("◆", 1.0 * math.cos(u), 1.4 + 1.0 * math.sin(u), 0.16, 1, 0.9)
    for k in range(6):
        s = 0.62 ** k
        cv.put("門", 0, 0.3 - 0.25 * (1 - s), 0.9 * s, mix(cv.c[4], cv.bg, k / 6), 0.85)
    fl = 0.85 + 0.15 * math.sin(TAU * 3 * t)                             # 水晶吊燈
    cv.put("燈", 0, 3.0, 0.3, 4, fl, w="B")
    for rr, n in ((0.35, 8), (0.62, 12), (0.9, 16)):
        for i in range(n):
            u = TAU * i / n
            x, y = rr * math.cos(u), 3.0 + 0.3 * rr * math.sin(u)
            cv.put("◆", x, y, 0.1, 4, fl * 0.9)
            cv.put("︙", x, y - 0.14, 0.1, 6, fl * 0.6)
    r = np.random.default_rng(5)
    for i in range(16):                                                 # 爵士樂：音符沿波浪飄（5 秒飄過一個波長）
        x0, a0 = r.uniform(-7, 7), r.uniform()
        x = -7.4 + frac((x0 + 7.4) / 14.8 + t) * 14.8
        cv.put("♪♫"[i % 2], x, 3.45 + 0.18 * math.sin(TAU * (x / 3.7 + a0)), 0.18, 4, 0.55)
    for x in (-5.6, -4.3, 4.3, 5.6):                                    # 搬不動的椅子
        cv.put("椅", x, -1.45, 0.3, 6, 0.8)


def l5_boiler(cv, t=0.0):
    r = np.random.default_rng(16)
    for y in (3.45, 3.2, -1.95, -2.2):                                  # 20 世紀初的管線與洩壓閥
        for i in range(72):
            x = -7.1 + i * 0.2
            cv.put("◎" if i % 9 == 4 else "═", x, y, 0.2, 2 if i % 9 else 1, 0.85)
    for x in (-6.7, 6.7):
        for j in range(26):
            cv.put("║", x, -1.9 + j * 0.2, 0.2, 2, 0.8)
    for cx, cy, a0 in ((-7.1, 4.0, -math.pi / 2), (7.1, 4.0, math.pi)):  # 天花板角落的蛛網
        for q in range(7):
            u = a0 + (math.pi / 2) * q / 6
            for s in np.arange(0.15, 2.3, 0.12):
                cv.put("·", cx + s * math.cos(u), cy + s * math.sin(u), 0.1, 6, 0.5)
        for rr in (0.5, 0.9, 1.3, 1.7, 2.1):
            for u in np.linspace(a0, a0 + math.pi / 2, int(rr * 14)):
                cv.put("·", cx + rr * 0.93 * math.cos(u), cy + rr * 0.93 * math.sin(u), 0.08, 6, 0.4)
    bx, by, A, Bb = 0.6, 0.45, 3.0, 2.25                                # 像一張臉的鍋爐
    for y in np.arange(by - Bb, by + Bb, 0.16):
        for x in np.arange(bx - A, bx + A, 0.16):
            q = ((x - bx) / A) ** 2 + ((y - by) / Bb) ** 2
            if q < 1:
                if q > 0.86:
                    cv.put("●", x, y, 0.1, 1, 0.9)
                else:
                    cv.put("爐", x, y, 0.15, mix(cv.c[2], cv.c[5], q), 0.85)
    for ex in (-0.55, 1.75):
        for y in np.arange(by + 0.4, by + 1.5, 0.14):
            for x in np.arange(ex - 0.55, ex + 0.56, 0.14):
                d = math.hypot(x - ex, y - (by + 0.95))
                if d < 0.5:
                    cv.put("火", x, y, 0.13, mix(cv.c[4], cv.c[1], d / 0.5), 0.95, w="B")
    for j in range(4):
        y = by - 0.85 - j * 0.2
        for x in np.arange(-0.9, 2.15, 0.2):
            cv.put("═" if j % 2 == 0 else "火", x, y, 0.2, 5 if j % 2 == 0 else 1, 0.95 if j % 2 == 0 else 0.5)
    words = "竊竊私語" * 30                                              # 從嘴裡流出來的低語
    for arm in range(3):
        n = 0
        for th in np.arange(0.3, 9.0, 0.16):
            rr = 0.6 + 0.42 * th
            u = th + arm * TAU / 3
            x, y = bx + 1.25 * rr * math.cos(u), by - 1.1 + 0.8 * rr * math.sin(u)
            if ((x - bx) / A) ** 2 + ((y - by) / Bb) ** 2 < 1.05:
                continue
            cv.put(words[n], x, y, 0.15, 0, 0.75 * (1 - th / 9.2), ang=u + math.pi / 2)
            n += 1
    box(cv, -6.2, -1.7, -4.9, 0.6, 0.2, 1, 0.9)                         # 僅供員工使用的門
    cv.word("僅供員工使用", -6.25, 0.95, 0.2, 4, 0.95, w="B")
    cv.latin("STAFF ONLY", -5.55, 1.3, 0.14, 4, 0.7)
    cv.put("●", -5.15, -0.6, 0.1, 1, 0.9)
    for _ in range(70):
        x, y = r.uniform(-1.8, 3.2), r.uniform(2.8, 3.9)
        cv.put("煙", x, y, r.uniform(0.12, 0.24), 6, r.uniform(0.1, 0.3))


# ================================================================ Level 8 洞穴系統
@lru_cache(maxsize=None)
def cave_grid():
    f = Field(8, n=9, lo=0.35, hi=1.2)
    g = 0.15
    xs, ys = np.arange(-7.1, 7.16, g), np.arange(3.95, -4.01, -g)
    X, Y = np.meshgrid(xs, ys)
    v = (f(X, Y) + 1.7 * np.exp(-((Y - 0.5 - 0.6 * np.sin(0.45 * X)) / 1.25) ** 2)
         + 1.5 * np.exp(-((X - 0.5) / 2.8) ** 2 - ((Y + 2.2) / 1.3) ** 2))
    return g, xs, ys, v > 1.0


def l8_cave(cv, t=0.0):
    g, xs, ys, void = cave_grid()
    r = np.random.default_rng(8)
    R, Cn = void.shape
    WL = -2.3
    for i in range(R):
        for j in range(Cn):
            x, y = xs[j], ys[i]
            if void[i, j]:
                if y < WL:                                              # 從不結冰的寒潭
                    cv.put("～" if y > WL - g else "潭", x, y, g, mix(cv.c[4], cv.bg, (WL - y) / 2.2), 0.85)
                continue
            edge = any(0 <= i + di < R and 0 <= j + dj < Cn and void[i + di, j + dj] for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)))
            if edge:
                cv.put("霜", x, y, g, 3, 0.75)
            else:
                cv.put("岩", x, y, g, 1 if r.random() < 0.5 else 2, 0.55)
    for i in range(1, R - 1):                                           # 鐘乳石與石筍
        for j in range(Cn):
            if not void[i, j] or ys[i] < WL:
                continue
            if not void[i - 1, j] and r.random() < 0.35:
                L = int(r.integers(2, 7))
                for q in range(L):
                    if i + q < R and void[i + q, j] and ys[i + q] > WL:
                        cv.put("乳", xs[j], ys[i + q], g * (1 - 0.12 * q), 0, 0.8 - 0.1 * q)
            if not void[i + 1, j] and r.random() < 0.25:
                for q in range(int(r.integers(1, 4))):
                    if void[i - q, j]:
                        cv.put("筍", xs[j], ys[i - q], g * (1 - 0.18 * q), 3, 0.75)
    i = int(np.argmin(np.abs(ys - 0.35)))                               # 鬆散木板搭的舊橋：放在這一列最長的空洞上
    best, run, b0 = (0, 0), 0, 0
    for j in range(Cn + 1):
        if j < Cn and void[i, j]:
            if run == 0:
                b0 = j
            run += 1
            if run > best[1]:
                best = (b0, run)
        else:
            run = 0
    for j in range(best[0], best[0] + best[1]):
        if r.random() > 0.14:
            cv.put("板", xs[j], ys[i], g * 1.05, 5, 0.9, ang=r.uniform(-0.15, 0.15))
        cv.put("┄", xs[j], ys[i] + 0.3, g, 5, 0.55)
    x0 = xs[best[0]] + 0.4
    for q in range(7):                                                  # 聲音被無限放大、扭曲
        cv.put("喂", x0 + 0.5 * q, 1.35 + 0.08 * math.sin(q * 1.7), 0.3 * 0.8 ** q, 0, 0.8 * 0.75 ** q, ang=0.12 * (q % 3 - 1))


def l8_moths(cv, t=0.0):
    r = np.random.default_rng(18)
    Lx, Ly = 0.6, 0.6
    f = Field(81, n=6, lo=0.6, hi=1.5)
    for y in np.arange(3.92, -4.0, -0.18):                              # 洞口的岩框
        for x in np.arange(-7.05, 7.1, 0.18):
            if (x / 7.1) ** 2 + (y / 4.0) ** 2 + 0.12 * f(x, y) > 0.9:
                cv.put("岩", x, y, 0.17, 2, 0.6)
    for cx, cy, a0 in ((-5.0, 2.3, 0.0), (5.3, -2.0, 0.6)):              # 菌蛛的網
        for q in range(10):
            u = a0 + TAU * q / 10
            for s in np.arange(0.1, 1.5, 0.1):
                cv.put("·", cx + s * math.cos(u), cy + s * math.sin(u), 0.08, 3, 0.45)
        for rr in np.arange(0.3, 1.45, 0.22):
            ring(cv, cx, cy, rr, int(rr * 40), "·", 0.07, 3, 0.35, ang0=a0, tangent=False)
        cv.put("蛛", cx, cy, 0.3, 0, 0.9, w="B")
    for rr in np.arange(1.45, 0.1, -0.13):                              # 唯一的光
        n = max(6, int(rr * 22))
        ring(cv, Lx, Ly, rr, n, "光", 0.12 + 0.06 * rr, mix(cv.c[6], cv.c[5], rr / 1.5), 0.85 * (1 - rr / 1.6), tangent=True)
    cv.put("光", Lx, Ly, 0.5, 6, 1.0, w="H")
    for i in range(48):                                                 # 死亡飛蛾：繞著光轉，5 秒整數圈
        R0, om, ph, ps = r.uniform(0.8, 4.6), int(r.choice([1, 1, 2, -1])), r.uniform(0, TAU), r.uniform()
        for q in range(5, -1, -1):
            tt = t - 0.012 * q * (1 if om > 0 else -1)
            th = ph + TAU * om * tt
            rr = R0 * (1 + 0.12 * math.sin(TAU * (2 * tt + ps)))
            x, y = Lx + 1.3 * rr * math.cos(th), Ly + 0.75 * rr * math.sin(th)
            if q:
                cv.put("·", x, y, 0.08, 5, 0.5 * (1 - q / 6))
            else:
                cv.put("蛾", x, y, 0.16 + 0.04 * rr, 5, 0.95, ang=th + (math.pi if om > 0 else 0), w="B")


# ================================================================ Level 9 黑暗郊區
HOUSES = [-5.55, -1.85, 1.85, 5.55]
LAMPS = [-3.7, 0.0, 3.7]


def illum(x, y, t, lamp_y=1.95):
    s = 0.0
    for n, lx in enumerate(LAMPS):
        if y > lamp_y:
            continue
        on = 0.2 if n == 2 and (0.4 <= t % 1 < 0.46 or 0.5 <= t % 1 < 0.53) else 1.0
        s += on * math.exp(-((x - lx) / (0.3 + 0.38 * (lamp_y - y))) ** 2)
    return min(1.0, s)


def l9_street(cv, t=0.0):
    r = np.random.default_rng(9)
    for _ in range(26):                                                 # 幾顆會消失又出現的星
        x, y, f, ph = r.uniform(-7, 7), r.uniform(2.2, 3.3), int(r.integers(1, 3)), r.uniform()
        cv.put("·" if r.random() < 0.7 else "＊", x, y, 0.13, 4, 0.12 + 0.6 * max(0.0, math.sin(TAU * (f * t + ph))) ** 3)
    f = Field(90, n=5, lo=0.8, hi=2.0)
    for x in np.arange(-7.1, 7.15, 0.18):                               # 房子後面的樹林
        top = 1.25 + 0.35 * float(f(x, 0))
        for y in np.arange(0.2, top, 0.18):
            cv.put("林", x, y, 0.18, 5, 0.75)
    for n, hx in enumerate(HOUSES):                                     # 一模一樣的房子
        g, y0 = 0.16, -1.2
        for y in np.arange(y0 + g / 2, y0 + 1.3, g):
            for x in np.arange(hx - 1.3 + g / 2, hx + 1.3, g):
                cv.put("壁", x, y, g, mix(cv.c[1], cv.c[3], 0.5 * illum(x, y, t)), 0.55)
        for j, y in enumerate(np.arange(y0 + 1.3 + g / 2, y0 + 2.25, g)):
            half = 1.45 * (1 - (y - y0 - 1.3) / 0.95)
            for x in np.arange(hx - half + g / 2, hx + half, g):
                cv.put("瓦", x, y, g, 2, 0.8)
            cv.put("╱", hx - half, y, g, 4, 0.8)
            cv.put("╲", hx + half, y, g, 4, 0.8)
        for wx in (hx - 0.7, hx + 0.7):                                 # 塗黑的窗
            for y in (y0 + 0.95, y0 + 0.79):
                for x in (wx - 0.08, wx + 0.08):
                    cv.put("■", x, y, 0.16, "#040504", 0.95)
        cv.put("門", hx - 0.25, y0 + 0.25, 0.34, 2, 0.9)
        for y in np.arange(y0 + 0.08, y0 + 0.6, 0.13):
            for x in np.arange(hx + 0.35, hx + 1.15, 0.13):
                cv.put("▤", x, y, 0.13, 2, 0.8)                        # 空車庫
        if n % 2 == 0:
            cv.put("燈", hx - 0.6, y0 + 0.55, 0.13, 3, 0.9)
    for n, lx in enumerate(LAMPS):                                      # 鈉燈
        on = 0.2 if n == 2 and (0.4 <= t % 1 < 0.46 or 0.5 <= t % 1 < 0.53) else 1.0
        for j in range(16):
            cv.put("┃", lx, -1.45 + j * 0.22, 0.22, 2, 0.9)
        cv.put("━", lx - 0.15, 2.0, 0.2, 2, 0.9)
        cv.put("◉", lx - 0.3, 1.97, 0.2, 3, on)
    for y in np.arange(-1.45, -3.6, -0.15):                             # 路面、虛線、過多的斑馬線
        for x in np.arange(-7.05, 7.1, 0.15):
            L = illum(x, y, t)
            if abs(y + 2.45) < 0.08 and int((x + 7) / 0.6) % 2 == 0:
                ch, cc = "━", 4
            elif any(abs(x - zx) < 0.45 for zx in (-1.85, 1.85, 5.55, -5.55)) and -3.2 < y < -1.7:
                ch, cc = "║", 4
            else:
                ch, cc = "砂", 2
            cv.put(ch, x, y, 0.15, mix(cv.c[cc], cv.c[3], 0.6 * L), 0.35 + 0.5 * L)
    for _ in range(420):                                                # 霧：色彩褪去，只有燈下是暖的
        x0, y0, ph = r.uniform(-7.4, 7.4), r.uniform(-3.4, 1.8), r.uniform()
        x = x0 + 0.3 * math.sin(TAU * (t + ph))
        L = illum(x, y0, t)
        cv.put("霧", x, y0, r.uniform(0.12, 0.26), mix(cv.c[4], cv.c[3], L), 0.08 + 0.45 * L)


def l9_map(cv, t=0.0):
    r = np.random.default_rng(20)
    f = Field(91, n=6, lo=0.5, hi=1.4)
    VX, HY = [-6.0, -3.0, 0.0, 3.0, 6.0], [2.2, 0.0, -2.2]
    g = 0.2
    for y in np.arange(3.9, -4.0, -g):                                  # 街區：離主街越遠越怪，最後只剩夜木
        for x in np.arange(-7.05, 7.1, g):
            if any(abs(x - vx) < 0.2 for vx in VX) or any(abs(y - hy) < 0.2 for hy in HY):
                continue
            d = abs(y) + 0.3 * float(f(x, y))
            if d < 1.3:
                cv.put("宅", x, y, g * 0.9, 1, 0.8)
            elif d < 2.3:
                cv.put("宅" if r.random() < 0.55 else "店館廳市堂"[int(r.integers(5))], x, y, g * 0.9, 6, 0.6)
            else:
                cv.put("林" if d < 3.1 else ("夜" if r.random() < 0.5 else "木"), x, y, g * 0.95, 5, 0.75 if d < 3.1 else 0.95)
    for vx in VX:                                                       # 路
        for y in np.arange(3.9, -4.0, -g):
            if any(abs(y - hy) < 0.1 for hy in HY):
                continue
            cv.put("║", vx, y, g, 4, 0.55)
    for hy in HY:
        for x in np.arange(-7.05, 7.1, g):
            cv.put("╬" if any(abs(x - vx) < 0.1 for vx in VX) else "═", x, hy, g, 3 if hy == 0 else 4, 0.95 if hy == 0 else 0.55)
    for vx, hy in ((-3.0, 0.0), (3.0, 0.0), (0.0, 2.2), (0.0, -2.2)):    # 圓環，中間是乾掉的噴泉
        ring(cv, vx, hy, 0.42, 16, "─", 0.16, 4, 0.9)
        cv.put("泉", vx, hy, 0.3, 0, 0.9, w="B")
    for x in (-4.5, 1.5, 4.5):
        cv.word("鄰里守望", x - 0.3, 0.38, 0.14, 3, 0.95, w="B")
    cv.word("模範公民", -1.8, -0.38, 0.14, 3, 0.9, w="B")
    for _ in range(14):                                                 # 樹林裡埋伏的東西
        x, y = r.uniform(-6.8, 6.8), r.choice([r.uniform(2.9, 3.8), r.uniform(-3.8, -2.9)])
        cv.put("目", x, y, 0.13, 0, 0.6)
        cv.put("目", x + 0.15, y, 0.13, 0, 0.6)
    cv.latin("N ↑", 6.5, 3.05, 0.22, 0, 0.8)


# ================================================================ Level 12 造物
def l12_flesh(cv, t=0.0):
    f = Field(12, n=8, lo=0.5, hi=1.3)
    g = 0.17
    r = np.random.default_rng(12)
    cracks = []
    for y in np.arange(3.92, -4.0, -g):
        for x in np.arange(-7.06, 7.1, g):
            v = abs(float(f(x, y)))
            w = 0.07 + 0.14 * math.exp(-(x * x + y * y) / 9)
            if v < w:                                                   # 白牆是偽裝：裂縫裡是血肉
                cv.put("脈" if v < 0.35 * w else "肉", x, y, g, 3 if v < 0.35 * w else (2 if r.random() < 0.6 else 4), 0.95)
                cracks.append((x, y))
            else:
                cv.put("牆", x, y, g, 1, 0.75)
    box(cv, 3.3, -2.2, 4.7, 1.3, 0.2, 6, 0.95)                         # 白色鑲板門
    box(cv, 3.6, -0.3, 4.4, 0.9, 0.14, 1, 0.9, heavy=False)
    box(cv, 3.6, -1.9, 4.4, -0.7, 0.14, 1, 0.9, heavy=False)
    cv.put("●", 3.55, -0.45, 0.1, 6, 0.95)
    cracks = np.array(cracks)
    for x, y in cracks[r.choice(len(cracks), 9, replace=False)]:        # 觀察者：躲在裂縫裡的眼睛
        for s in (-1, 1):
            cv.put("眼", x + s * 0.15, y, 0.16, 0, 0.95, w="B")


def l12_tv(cv, t=0.0):
    i = int(round(t * 100)) % 100                                       # 每一格重新撒雜訊；第 100 格就是第 0 格
    rf = np.random.default_rng(1200 + i)
    for y in np.arange(3.9, -1.3, -0.2):
        for x in np.arange(-7.05, 7.1, 0.2):
            cv.put("牆", x, y, 0.2, 1, 0.5)
    segment(cv, (-7.2, -1.35), (7.2, -1.35), "═", 0.2, 0.2, 6, 0.9)
    for y in np.arange(-1.55, -4.0, -0.2):
        for x in np.arange(-7.05, 7.1, 0.2):
            cv.put("木", x, y, 0.2, 6, 0.4)
    box(cv, -5.8, 0.2, -3.4, 2.6, 0.2, 5, 0.95)                         # 窗外：摸不到的黑暗天幕
    for y in np.arange(0.4, 2.5, 0.18):
        for x in np.arange(-5.6, -3.5, 0.18):
            cv.put("█", x, y, 0.18, "#101014", 0.95)
            cv.put("夜", x, y, 0.12, 5, 0.5)
    x0, x1, y0, y1 = -1.4, 3.2, -0.9, 2.5                               # 電視
    box(cv, x0 - 0.2, y0 - 0.2, x1 + 0.2, y1 + 0.2, 0.2, 5, 0.95)
    flash = i in (37, 38)
    for y in np.arange(y0 + 0.06, y1, 0.12):
        for x in np.arange(x0 + 0.06, x1, 0.12):
            v = rf.random()
            cv.put("▓▒░█"[int(v * 4)], x, y, 0.12, mix(cv.c[5], cv.bg, rf.random() * (0.2 if flash else 0.9)), 0.95)
    for s in (-1, 1):
        for q in range(5):
            cv.put("╲" if s < 0 else "╱", 0.9 + s * (0.25 + 0.18 * q), y1 + 0.35 + 0.18 * q, 0.18, 5, 0.9)
    for x in np.arange(-1.9, 3.8, 0.24):
        cv.put("桌", x, y0 - 0.55, 0.24, 6, 0.85)
    for _ in range(900):                                                # 待久了眼前出現的顆粒
        x, y = rf.uniform(-7.1, 7.1), rf.uniform(-4, 4)
        e = max(abs(x) / 7.1, abs(y) / 4)
        if rf.random() < 0.25 + 0.75 * e ** 2:
            cv.put("‧", x, y, 0.1, 5, rf.uniform(0.2, 0.6))


# ================================================================ Level 13 幻境溫室
def arch(x):
    return 1.6 + 1.9 * math.sqrt(max(0.0, 1 - (x / 7.3) ** 2))


def l13_glass(cv, t=0.0):
    r = np.random.default_rng(13)
    for _ in range(160):                                                # 玻璃外的大霧
        x, y = r.uniform(-7, 7), r.uniform(0.6, 3.9)
        cv.put("霧", x, y, r.uniform(0.2, 0.4), 5, 0.12)
    for k in range(14):                                                 # 玻璃溫室的骨架
        x = -7.15 + k * 1.1
        for y in np.arange(-1.0, arch(x), 0.18):
            cv.put("│", x, y, 0.18, 2, 0.75)
    for yb in (0.3, 1.5):
        for x in np.arange(-7.1, 7.1, 0.18):
            if yb < arch(x):
                cv.put("─", x, yb, 0.18, 2, 0.6)
    xs = np.arange(-7.2, 7.25, 0.15)
    for x in xs:
        dy = (arch(x + 0.01) - arch(x - 0.01)) / 0.02
        cv.put("─", x, arch(x), 0.17, 2, 0.85, ang=math.atan(dy))
    for k in range(13):                                                 # 雨水沿著玻璃流下（5 秒一或兩趟）
        for q in range(8):
            x = -7.15 + k * 1.1 + 0.08 + r.uniform(0, 0.94)
            top, v, ph = arch(x) - 0.1, int(r.integers(1, 3)), r.uniform()
            span = top + 0.8
            y = top - frac(ph + v * t) * span
            for s in range(4):
                if y + 0.13 * s < top:
                    cv.put("丶" if s else "。", x, y + 0.13 * s, 0.13, 5, 0.75 * (1 - s / 4))
    for px in (-4.3, 3.7):                                              # 棕櫚
        for y in np.arange(-1.1, 1.7, 0.2):
            cv.put("幹", px + 0.05 * math.sin(y * 2), y, 0.2, 2, 0.85)
        for q in range(8):
            u = math.pi * (0.1 + 0.8 * q / 7)
            for s in range(1, 9):
                d = 0.2 * s
                cv.put("葉", px + d * math.cos(u), 1.7 + d * math.sin(u) - 0.035 * s * s, 0.2, 1 + q % 2, 0.9,
                       ang=u - math.pi / 2 - 0.08 * s * math.copysign(1, math.cos(u)))
    for _ in range(900):                                                # 花草
        x, y = r.uniform(-7.1, 7.1), r.uniform(-3.9, -0.6)
        if r.random() < 0.3:
            cv.put("花", x, y, r.uniform(0.14, 0.26), int(r.choice([3, 4, 6])), 0.9)
        else:
            cv.put("葉", x, y, r.uniform(0.14, 0.3), int(r.choice([1, 2])), 0.85, ang=r.uniform(-1, 1))
    for x in np.arange(-6.0, 6.5, 1.5):                                 # 一再重複的長椅
        cv.put("椅", x, -3.0, 0.26, 0, 0.75)


def island(cv, cx, cy, rad, ch, c, rng, ground="沙", size=0.13):
    noise = rng.uniform(0, TAU, 3)
    for y in np.arange(cy - rad, cy + rad, size):
        for x in np.arange(cx - rad * 1.6, cx + rad * 1.6, size):
            u = math.atan2(y - cy, (x - cx) / 1.6)
            rr = rad * (1 + 0.18 * sum(math.sin((k + 2) * u + noise[k]) for k in range(3)) / 3)
            d = math.hypot((x - cx) / 1.6, y - cy)
            if d < rr:
                cv.put(ground if d > rr - size * 1.2 else ch, x, y, size, c if d <= rr - size * 1.2 else 0, 0.85)


def l13_islands(cv, t=0.0):
    r = np.random.default_rng(24)
    for j, y in enumerate(np.arange(3.9, -4.0, -0.24)):                 # 霧中的海
        for x in np.arange(-7.1 + 0.12 * (j % 2), 7.1, 0.24):
            cv.put("～", x, y, 0.2, 5, 0.3)
    for _ in range(140):                                                # 數不清的小島
        cv.put("島", r.uniform(-7, 7), r.uniform(-3.9, 3.9), r.uniform(0.06, 0.12), 2, 0.35)
    named = [(-4.9, 1.9, 0.75, "嗡", "#C9A830", "單調黃色的大廳"), (4.8, 2.1, 0.7, "鐵", "#6E6A66", "幽暗的金屬廳室"),
             (-4.9, -1.5, 0.65, "磚", "#3FA9A0", "白瓷磚的水池房"), (4.7, -1.6, 0.7, "霧", "#8C9294", "霧靄大道")]
    for x, y, rad, ch, c, label in named:
        island(cv, x, y, rad, ch, c, r)
        cv.word(label, x - len(label) * 0.075, y - rad - 0.25, 0.15, 0, 0.85)
    island(cv, 0.0, 0.0, 1.55, "草", 1, r, size=0.15)                   # 中間是溫室
    for k in range(9):
        x = -1.6 + k * 0.4
        top = 0.2 + 1.5 * math.sqrt(max(0.0, 1 - (x / 1.8) ** 2))
        for y in np.arange(-0.3, top, 0.16):
            cv.put("│", x, y, 0.16, 2, 0.8)
        cv.put("─", x, top, 0.16, 2, 0.9)
    for _ in range(70):
        cv.put("花", r.uniform(-1.6, 1.6), r.uniform(-0.9, 0.6), 0.13, int(r.choice([3, 4, 6])), 0.95)
    cv.word("溫室", -0.15, -1.85, 0.15, 0, 0.9, w="B")


# ================================================================ Level 14 孤冷醫院
def l14_corridor(cv, t=0.0):
    K = 7

    def hole(x, z):
        return ((x + 0.2) / 0.75) ** 2 + ((z - 7.0) / 1.2) ** 2

    def cell(sf, k, j, x, y, z):
        km = k % K
        if sf in "LR":
            if km in (3, 4) and j <= 6:
                if j in (5, 6) and km == 3:
                    bad = _h(k, 1 if sf == "L" else 2, 14) < 0.45      # 受污染的房間：窗裡是綠色氣體
                    return ("毒", 3, 0.55 + 0.4 * math.sin(TAU * (t + _h(k, 5)))) if bad else ("窗", 2, 0.7)
                return ("門", 4, 0.9)
            return ("磚", 1, 0.6)
        if sf == "F":
            q = hole(x, z)
            if q < 1:
                return None                                             # 塌下去的地板
            if q < 1.6:
                return ("裂", 4, 0.9)
            return ("血", 5, 0.8) if _h(k, int(x * 10), 9) < 0.02 else ("磚", 2, 0.65)
        if sf == "C":
            if km == 1 and abs(x) < 0.45:
                broken = _h(k, 3) < 0.4
                on = 1.0 if not broken else (1.0 if frac(3 * t + _h(k, 4)) < 0.55 else 0.15)
                return ("━", 6, on, "B")
            return ("□", 2, 0.45)
        return ("門", 4, 0.7) if abs(x) < 0.5 and y < 0.7 else ("磚", 1, 0.5)

    proj = corridor(cv, cell, fogk=0.9)
    for x, z, ch in ((1.0, 4.4, "床"), (-1.1, 9.0, "椅"), (0.8, 12.5, "針")):
        X, Y = proj(x, -0.95, z)
        cv.put(ch, X, Y, 0.55 * 4.2 / z, cv.fog(0, (z - 1.6) / 15.4 * 0.8), 0.85)
    for n in range(6):                                                  # 背後某處的腳步聲，由遠而近
        z = 15.0 - n * 2.2
        a = max(0.0, 1 - frac(t - n / 6) / 0.35)
        X, Y = proj(0.25 if n % 2 else -0.25, -1.0, z)
        cv.put("嗒", X, Y, 0.6 * 4.2 / z, 0, 0.8 * a, w="B")


def poly(cv, pts, ch, step, size, c, a=1.0, rot=False, close=True):
    for p, q in zip(pts, pts[1:] + (pts[:1] if close else [])):
        segment(cv, p, q, ch, step, size, c, a, rot=rot)


def l14_plan(cv, t=0.0):
    r = np.random.default_rng(26)
    rooms = {"接待室": [(-6.9, -1.6), (-3.6, -1.6), (-3.6, 2.9), (-6.9, 2.9)],
             "手術室": [(-3.2, 0.7), (0.7, 0.7), (0.7, 3.4), (-3.2, 3.4)],
             "住院室": [(-3.2, -2.4), (0.7, -2.4), (0.7, 0.2), (-3.2, 0.2)],
             "儲存室": [(1.2, 1.0), (3.0, 0.7), (4.3, 1.4), (4.0, 3.2), (2.6, 3.6), (1.4, 3.0), (1.0, 2.0)],
             "酷刑室": [(3.7, -2.4), (6.9, -2.4), (6.9, 0.3), (3.7, 0.3)]}
    for y in np.arange(0.35, 0.6, 0.18):                                # 走廊
        for x in np.arange(-3.5, 6.9, 0.18):
            cv.put("廊", x, y, 0.16, 2, 0.35)
    for name, pts in rooms.items():
        c = 5 if name == "酷刑室" else 0
        poly(cv, pts, "牆", 0.17, 0.17, c, 0.9)
        xs, ys = zip(*pts)
        cv.word(name, sum(xs) / len(xs) - 0.33, max(ys) - 0.3, 0.22, c, 0.95, w="B")
    for u in np.linspace(0, TAU, 28, endpoint=False):                   # 接待室：橢圓前台、椅子、旋轉門
        cv.put("─", -5.25 + 0.9 * math.cos(u), 0.9 + 0.4 * math.sin(u), 0.14, 1, 0.9, ang=u + math.pi / 2)
    cv.word("繃抗痛", -5.5, 0.9, 0.16, 6, 0.9)
    for k in range(6):
        cv.put("椅", -6.4 + 0.5 * k, -1.0, 0.24, 1, 0.8)
    cv.put("◎", -5.25, 2.5, 0.34, 0, 0.9)
    cv.word("→虛無", -4.95, 2.5, 0.14, 1, 0.75)
    cv.put("床", -1.25, 2.0, 0.6, 0, 0.9, ang=0.3)                     # 手術室：傾斜的病床、手術燈、苔蘚
    ring(cv, -1.25, 2.0, 0.55, 14, "·", 0.1, 6, 0.8, tangent=False)
    for _ in range(40):
        x, y = r.choice([r.uniform(-3.1, -2.4), r.uniform(-0.1, 0.6)]), r.uniform(0.8, 3.3)
        cv.put("苔", x, y, 0.13, 3, 0.6)
    for i in range(4):                                                  # 住院室：病床，少數有破窗
        for j in range(2):
            cv.put("床", -2.6 + i * 0.85, -1.7 + j * 0.95, 0.34, 6, 0.85)
    for x in (-2.8, -1.5, -0.2):
        cv.put("窗", x, -2.4, 0.18, 1, 0.9)
    for _ in range(26):
        cv.put("毒", r.uniform(-1.0, 0.5), r.uniform(-2.2, -0.9), r.uniform(0.12, 0.22), 3, 0.35)
    for _ in range(14):                                                 # 儲存室：六到七面牆，裡面是物資
        cv.put("箱", r.uniform(1.6, 3.6), r.uniform(1.3, 3.0), 0.18, 4, 0.85)
    for _ in range(34):                                                 # 酷刑室：千萬別進去
        cv.put("刀" if r.random() < 0.6 else "架", r.uniform(4.0, 6.6), r.uniform(-2.2, -0.2), 0.16, 5, 0.8, ang=r.uniform(-1.5, 1.5))
    cv.word("勿入", 4.95, -2.85, 0.2, 5, 0.95, w="H")


# ================================================================ Level 15 未來走廊
def l15_tunnel(cv, t=0.0):
    F, HY, R, S, Z0, Z1 = 4.2, 0.15, 1.55, 0.3, 1.6, 26.0
    verts = [(R * math.cos(math.pi / 8 + k * math.pi / 4), R * math.sin(math.pi / 8 + k * math.pi / 4)) for k in range(8)]
    ks = list(range(int(Z0 / S) + 1, int(Z1 / S)))
    for k in reversed(ks):
        z = k * S
        tz = (z - Z0) / (Z1 - Z0)
        frame = k % 12 == 0
        for e in range(8):
            (x0, y0), (x1, y1) = verts[e], verts[(e + 1) % 8]
            n = 7
            ang = math.atan2(y1 - y0, x1 - x0)
            for i in range(n):
                u = (i + 0.5) / n
                x, y = x0 + (x1 - x0) * u, y0 + (y1 - y0) * u
                if frame:
                    ch, c, a = "◇", 4, 0.95
                elif e in (1, 2) and i == 3:
                    ch, c, a = "━", 3, 1.0                              # LED 燈帶
                elif _h(k, e, i) < 0.04:
                    ch, c, a = "▦", 2, 0.9                              # 位置反常的通風格柵
                elif e == 6:
                    ch, c, a = "━", 2, 0.6
                else:
                    ch, c, a = "■", 1, 0.55
                cv.put(ch, F * x / z, F * y / z + HY, 0.21 * F / z, cv.fog(c, tz ** 0.7), a, ang=ang)
        if k % 12 == 6:
            cv.latin(f"{k // 12 * 7 + 3:02d}", F * (-R * 0.88) / z, F * 0.15 / z + HY, 0.3 * F / z, cv.fog(0, tz ** 0.7), 0.9)
    box(cv, -0.12, -0.05, 0.12, 0.33, 0.04, 4, 0.8)                     # 盡頭的金屬門


GEARS = [(48, (-3.2, 0.4), None, None), (24, None, 0, 25), (60, None, 1, -40), (72, None, 2, 10), (36, None, 0, 200)]
P_TOOTH = 0.105


@lru_cache(maxsize=None)
def gear_layout():
    """齒輪鏈：齒距相同，所以相嚙合的齒輪齒尖速度一樣；5 秒每個齒輪正好轉過 12 齒，畫面接回原樣。"""
    out = []
    for n, pos, parent, deg in GEARS:
        r = n * P_TOOTH / TAU
        if parent is None:
            out.append(dict(n=n, r=r, c=pos, th0=0.0, sgn=1))
            continue
        p = out[parent]
        phi = math.radians(deg)
        c = (p["c"][0] + (p["r"] + r) * math.cos(phi), p["c"][1] + (p["r"] + r) * math.sin(phi))
        u = frac((phi - p["th0"]) / (TAU / p["n"]))
        out.append(dict(n=n, r=r, c=c, th0=phi + math.pi - (0.5 - u) * TAU / n, sgn=-p["sgn"]))
    return out


def gear(cv, g, t):
    n, r, (cx, cy) = g["n"], g["r"], g["c"]
    def angles(m):
        """m 個等距的點：相位以「格」為單位取 mod m，t = 1 時算出的角度和畫的順序都和 t = 0 完全一樣（不留浮點誤差）。"""
        ph = 12 * m / n * t
        return [g["th0"] + g["sgn"] * TAU * q / m for q in sorted((i + ph) % m for i in range(m))]

    for u in angles(n):
        cv.put("■", cx + (r + 0.03) * math.cos(u), cy + (r + 0.03) * math.sin(u), 0.08, 2, 0.95, ang=u)
        cv.put("─", cx + (r - 0.07) * math.cos(u), cy + (r - 0.07) * math.sin(u), 0.11, 4, 0.9, ang=u + math.pi / 2)
    for u in angles(n // 2):
        cv.put("·", cx + 0.45 * r * math.cos(u), cy + 0.45 * r * math.sin(u), 0.08, 6, 0.8)
    for u in angles(n // 6):
        for s in np.arange(0.2, 0.85, 0.11):
            cv.put("│", cx + s * r * math.cos(u), cy + s * r * math.sin(u), 0.11, 4, 0.75, ang=u - math.pi / 2)
    cv.put("◎", cx, cy, 0.2, 0, 0.95)


def l15_machines(cv, t=0.0):
    r = np.random.default_rng(28)
    ext = ext_b()
    step = int(t * 10) % 10                                             # 半秒一步，10 步一循環
    for y in np.arange(3.9, -4.0, -0.2):                                # 白色機殼的背板
        for x in np.arange(-7.05, 7.1, 0.2):
            cv.put("▦" if _h(int(x * 5), int(y * 5), 15) < 0.03 else "□", x, y, 0.2, 1, 0.45)
    for g in gear_layout():
        gear(cv, g, t)
    for n, (cx, cy) in enumerate([(3.6, 2.2), (5.6, 2.2), (4.6, 0.1)]):  # 刻度盤
        ring(cv, cx, cy, 0.7, 30, "│", 0.1, 0, 0.85, tangent=False)
        for i in range(30):
            u = TAU * i / 30
            cv.put("┃" if i % 5 == 0 else "│", cx + 0.7 * math.cos(u), cy + 0.7 * math.sin(u), 0.1, 0, 0.9, ang=u - math.pi / 2)
            if i % 5 == 0:
                cv.latin(str(i // 5), cx + 0.88 * math.cos(u), cy + 0.88 * math.sin(u), 0.12, 6, 0.85)
        a = 1.3 + 0.9 * math.sin(TAU * (t + n / 3))
        for s in np.arange(0.08, 0.6, 0.07):
            cv.put("·", cx + s * math.cos(a), cy + s * math.sin(a), 0.1, 5, 0.95)
        cv.put("●", cx, cy, 0.12, 0, 0.95)
    for row in range(3):                                                # 看不懂的標籤
        for i in range(9):
            cv.put(ext[int(_h(row, i, 15) * len(ext))], 2.75 + i * 0.22, -1.25 - row * 0.28, 0.2, 0, 0.8)
    for i in range(6):                                                  # 控制面板：按鈕半秒換一次
        for j in range(3):
            on = _h(i, j, step) < 0.4
            cv.put("■" if on else "□", 5.0 + i * 0.25, -1.3 - j * 0.27, 0.2, 3 if on else 2, 0.9)
    cv.word("滴答" if step % 2 == 0 else "　　", 5.2, -2.35, 0.2, 5, 0.85)
    for _ in range(30):
        cv.put("齒", r.uniform(-6.8, 1.5), r.uniform(-3.6, -2.7), 0.12, 2, 0.4, ang=r.uniform(-3, 3))


# ================================================================ Level 16 傑·巴里精神病院
def l16_corridor(cv, t=0.0):
    K, S = 8, 0.22

    def cell(sf, k, j, x, y, z):
        km = k % K
        if sf in "LR":
            if km in (2, 3) and j <= 7:
                return ("門", 0, 0.8)                                   # 沒有標誌的門
            if sf == "R" and km in (5, 6) and j <= 6:
                return ("櫃", 4, 0.9)                                   # 寄存櫃
            if sf == "L" and km in (5, 6, 7) and 3 <= j <= 7 and (km == 6 or j == 6):
                return ("十", 4, 0.95, "B")
            if sf == "L" and km == 0 and j == 4:
                return ("☎", 0, 0.95)
            return ("壁", 1, 0.8) if j < 5 else ("壁", 5, 0.75)
        if sf == "F":
            return ("磚", 2, 0.55)
        if sf == "C":
            if km == 4 and abs(x) < 0.25:
                return ("出" if x < 0 else "口", 3, 1.0, "H")          # 跟著出口標誌走
            if km == 1 and abs(x) < 0.45:
                return ("━", 2, 0.95, "B")
            return ("□", 5, 0.5)
        return ("壁", 2, 0.35)

    corridor(cv, cell, S=S, shift=K * S * t, fogk=0.95, end=True)
    r = np.random.default_rng(29)
    for _ in range(50):                                                 # 揚起的灰塵
        x0, y0, ph = r.uniform(-3, 3), r.uniform(-1.2, 1.8), r.uniform()
        cv.put("塵", x0 + 0.12 * math.sin(TAU * (t + ph)), y0 + 0.1 * math.cos(TAU * (t + ph)), r.uniform(0.07, 0.13), 2, 0.5)


def l16_zones(cv, t=0.0):
    r = np.random.default_rng(30)
    cx, cy = -2.2, 0.2
    zones = [(1.4, "中心區"), (2.3, "循環區"), (3.0, "仿真區"), (3.75, "新穎區")]
    for rad, _ in zones:
        ring(cv, cx, cy, rad, int(rad * 34), "┄", 0.13, 1, 0.8)
    for k in range(29):                                                 # 中心區約 29 處病院結構
        u, d = r.uniform(0, TAU), 1.3 * math.sqrt(r.uniform(0.03, 1))
        cv.put("院", cx + d * math.cos(u), cy + d * math.sin(u) * 0.95, 0.19, 0, 0.9)
    cv.latin("M.E.G.", cx, cy, 0.2, 3, 0.95)
    for _ in range(46):
        u, d = r.uniform(0, TAU), r.uniform(1.55, 2.2)
        cv.put("院" if r.random() < 0.6 else "具藍圖"[int(r.integers(3))], cx + d * math.cos(u), cy + d * math.sin(u), 0.16, 1, 0.8)
    for _ in range(40):
        u, d = r.uniform(0, TAU), r.uniform(2.4, 2.9)
        cv.put("院", cx + d * math.cos(u), cy + d * math.sin(u), 0.15, 2, 0.75)
    for _ in range(34):
        u, d = r.uniform(0, TAU), r.uniform(3.1, 3.65)
        cv.put("◇", cx + d * math.cos(u), cy + d * math.sin(u), 0.15, 3, 0.8)
    for rad, name in zones:
        cv.word(name, cx + rad * 0.72 - 0.25, cy + rad * 0.69 + 0.05, 0.17, 0, 0.95, w="B")
    cv.latin("1 mi", cx + 1.85, cy - 0.15, 0.15, 0, 0.8)
    cv.latin("2–3 mi", cx + 3.4, cy - 0.15, 0.15, 0, 0.8)
    x0, x1 = 3.4, 6.6                                                   # 右邊：八層（含地下室）的剖面
    for k in range(8):
        y = 2.9 - k * 0.68
        box(cv, x0, y - 0.55, x1, y, 0.13, 1 if k < 7 else 0, 0.85, heavy=False)
        label = f"{7 - k}F" if k < 7 else "B1"
        cv.latin(label, x0 + 0.35, y - 0.27, 0.15, 0, 0.9)
        if k < 7:
            for i in range(10):
                cv.put("房" if i % 3 else "梯", x0 + 0.8 + i * 0.26, y - 0.27, 0.15, 2, 0.8)
        else:
            for i in range(10):
                cv.put("電" if i % 2 else "纜", x0 + 0.8 + i * 0.26, y - 0.27, 0.15, 6, 0.9)
    cv.put("↓", x1 + 0.3, 0.2, 0.3, 0, 0.6)


# ================================================================ Level 17 廢棄運輸船
def l17_ship(cv, t=0.0):
    bob = 0.06 * math.sin(TAU * t)
    sea = -0.95
    for j in range(14):                                                 # 無邊無際的海：浪往後退，船從不停下
        y0 = sea - j * 0.22
        for x in np.arange(-7.1, 7.15, 0.2):
            y = y0 + (0.06 - 0.003 * j) * math.sin(TAU * (x / 2.37 + 2 * t) + j)
            cv.put("～" if j < 3 else "海", x, y, 0.2, mix(cv.c[6], cv.bg, j / 15), 0.7)
    hull = [(-5.6, 0.95), (5.7, 0.95), (4.5, -1.9), (-5.6, -1.9)]
    sh = lambda p: (p[0], p[1] + bob)                                   # noqa: E731
    poly(cv, [sh(p) for p in hull], "▓", 0.14, 0.14, 2, 0.9)
    for x in np.arange(-5.4, 4.2, 0.6):                                 # 機艙：亂成一團的東西
        cv.put("機", x, -1.45 + bob, 0.32, 2, 0.75)
    rr = np.random.default_rng(31)
    for _ in range(60):
        cv.put("‧", rr.uniform(-5.4, 4.2), rr.uniform(-1.8, -1.1) + bob, 0.14, 0, 0.6)
    segment(cv, (-5.5, -1.0 + bob), (4.9, -1.0 + bob), "━", 0.14, 0.14, 2, 0.8)
    cols = [4, 5, 1, 6]                                                 # 貨艙：堆滿的貨箱
    for row in range(2):
        for i in range(12):
            x0, y0 = -5.4 + i * 0.82, -0.9 + row * 0.42
            if x0 + 0.75 > 4.6 - row * 0.3:
                continue
            for x in np.arange(x0 + 0.07, x0 + 0.75, 0.13):
                for y in np.arange(y0 + 0.07, y0 + 0.38, 0.13):
                    cv.put("箱", x, y + bob, 0.13, cols[(i + row) % 4], 0.8)
    segment(cv, (-5.5, 0.05 + bob), (5.3, 0.05 + bob), "━", 0.14, 0.14, 1, 0.95)   # 主層：藍色地面、艙室
    for i in range(12):
        x = -5.2 + i * 0.85
        for y in np.arange(0.15, 0.85, 0.14):
            cv.put("│", x, y + bob, 0.14, 2, 0.8)
        cv.put("艙", x + 0.42, 0.45 + bob, 0.24, 0, 0.85)
    segment(cv, (-5.6, 0.95 + bob), (5.7, 0.95 + bob), "━", 0.14, 0.14, 0, 0.9)
    for y in (1.15, 1.55):                                              # 上層：打不開的窗，光會讓人窒息
        for x in np.arange(-5.3, -2.6, 0.3):
            cv.put("光", x, y + bob, 0.2, 3, 0.9, w="B")
    box(cv, -5.45, 1.0 + bob, -2.5, 1.85 + bob, 0.14, 2, 0.9, heavy=False)
    box(cv, -5.0, 1.95 + bob, -3.0, 2.6 + bob, 0.13, 2, 0.9)            # 駕駛台
    for x in np.arange(-4.75, -3.2, 0.25):
        cv.put("窗", x, 2.4 + bob, 0.18, 0, 0.85)
    cv.put("舵", -4.0, 2.12 + bob, 0.18, 3, 0.9)
    for j in range(6):
        cv.put("┃", -4.0, 2.75 + j * 0.18 + bob, 0.18, 2, 0.9)
    cv.put("◉", -4.0, 3.85 + bob, 0.16, 3, 0.9)
    for row in range(3):                                                # 甲板上的貨箱
        for i in range(8):
            x0 = -2.2 + i * 0.8
            if x0 + 0.75 > 5.0 - 0.3 * row:
                continue
            for x in np.arange(x0 + 0.07, x0 + 0.75, 0.13):
                for y in np.arange(1.05 + row * 0.4, 1.4 + row * 0.4, 0.13):
                    cv.put("箱", x, y + bob, 0.13, cols[(i + 2 * row + 1) % 4], 0.85)
    for q in range(26):                                                 # 船尾的航跡
        x = -5.8 - q * 0.2
        cv.put("～", x, sea + 0.05 * math.sin(TAU * (2 * t + q / 5)), 0.2, 0, 0.7 * (1 - q / 26))
    cv.word("航行中，從未停下", 3.6, 3.0, 0.16, 0, 0.8)


def l17_imprint(cv, t=0.0):
    K = 7

    def cell(sf, k, j, x, y, z):
        km = k % K
        if sf in "LR":
            if km in (2, 3) and j <= 6:
                return ("艙", 0, 0.75)
            if j == 9:
                return ("═", 2, 0.8)
            return ("壁", 0, 0.45)
        if sf == "F":
            return ("～", 6, 0.8) if z > 12.5 else ("━", 1, 0.9)       # 遠處被水淹沒的走廊
        if sf == "C":
            if km == 1 and abs(x) < 0.45:
                return ("━", 3, 1.0, "B")
            return ("═" if abs(x) > 0.9 else "─", 2, 0.6)
        return ("壁", 2, 0.4)

    proj = corridor(cv, cell, fogk=0.85)
    zg = 4.6                                                            # 印記：模仿走過這裡的流浪者
    for y in np.arange(-1.1, 0.62, 0.05):
        for x in np.arange(-0.3, 0.31, 0.05):
            head = x * x + (y - 0.45) ** 2 < 0.13 ** 2
            body = -0.32 < y < 0.28 and abs(x) < 0.16 + 0.06 * (y + 0.32) / 0.6
            legs = -1.1 < y <= -0.32 and 0.03 < abs(x) < 0.15
            arms = -0.2 < y < 0.25 and 0.18 < abs(x) < 0.27
            if head or body or legs or arms:
                X, Y = proj(x, y, zg)
                cv.put("印" if int((x + y) * 40) % 2 else "記", X, Y, 0.05 * 4.2 / zg, 0, 0.42)
    for q in range(7):
        z = zg - 0.4 - q * 0.42
        X, Y = proj(0.1 if q % 2 else -0.1, -1.08, z)
        cv.put("足", X, Y, 0.12 * 4.2 / z, 0, 0.5)


# ================================================================ Level 18 再次浮現的回憶
MEM = [(-4.9, 1.7, "home"), (-0.6, 2.5, "school"), (4.0, 2.0, "park"), (-3.0, -1.4, "class"), (1.8, -0.7, "car"), (5.4, -1.9, "bed")]


def memory(cv, cx, cy, kind, dark=0.0, glitch=None, sc=1.0):
    def P(ch, x, y, s, c, a=0.95, **kw):
        dx = glitch(y) if glitch else 0.0
        cv.put(ch, cx + (x + dx) * sc, cy + y * sc, s * sc, mix(cv.col(c), (0, 0, 0), dark), a, **kw)

    for j in range(6):                                                  # 漂浮的地塊
        half = 1.1 * (1 - (j / 6) ** 1.3)
        for x in np.arange(-half, half + 0.01, 0.15):
            P("草" if j == 0 else "土", x, -j * 0.15, 0.15, 4 if j == 0 else 5, 0.9)
    if kind == "home":
        for y in np.arange(0.15, 0.8, 0.15):
            for x in np.arange(-0.6, 0.65, 0.15):
                P("牆", x, y, 0.15, 1)
        for j, y in enumerate(np.arange(0.85, 1.4, 0.15)):
            h = 0.75 - 0.18 * j
            for x in np.arange(-h, h + 0.01, 0.15):
                P("瓦", x, y, 0.15, 2)
        P("窗", -0.3, 0.5, 0.22, 3)
        P("門", 0.3, 0.3, 0.26, 3)
    elif kind == "school":
        for y in np.arange(0.15, 1.0, 0.15):
            for x in np.arange(-0.9, 0.95, 0.15):
                P("校", x, y, 0.15, 3, 0.8)
        P("○", 0, 1.15, 0.24, 0)
        for j in range(5):
            P("┃", 0.8, 1.05 + j * 0.15, 0.15, 0)
        P("旗", 0.98, 1.65, 0.2, 1)
    elif kind == "park":
        for x in (-0.75, 0.75):
            for j in range(3):
                P("┃", x, 0.15 + j * 0.15, 0.15, 5)
            P("樹", x, 0.75, 0.42, 4)
        P("┏", -0.25, 0.75, 0.15, 0)
        P("┓", 0.25, 0.75, 0.15, 0)
        for j in range(4):
            P("┃", -0.25, 0.6 - j * 0.15, 0.15, 0)
            P("┃", 0.25, 0.6 - j * 0.15, 0.15, 0)
        P("━", 0.0, 0.75, 0.15, 0)
        P("鞦", 0.0, 0.35, 0.2, 1)
    elif kind == "class":
        for i in range(3):
            for j in range(2):
                P("桌", -0.6 + i * 0.6, 0.25 + j * 0.42, 0.26, 3)
        for i, c in enumerate((1, 2, 3, 4, 1)):
            P("筆", -0.8 + i * 0.4, 1.1, 0.16, c, ang=0.5 * (i % 2 - 0.5))
        P("積", 0.85, 1.05, 0.18, 2)
        P("木", 0.85, 0.87, 0.18, 1)
    elif kind == "car":
        for x in np.arange(-0.75, 0.8, 0.25):
            P("車", x, 0.45, 0.26, 2)
        for x in np.arange(-0.4, 0.45, 0.25):
            P("窗", x, 0.72, 0.2, 0)
        P("◎", -0.5, 0.18, 0.22, 0)
        P("◎", 0.5, 0.18, 0.22, 0)
    else:
        for x in np.arange(-0.7, 0.75, 0.22):
            P("床", x, 0.3, 0.24, 2)
        P("枕", -0.75, 0.55, 0.2, 0)
        P("熊", 0.5, 0.65, 0.3, 3)


def l18_memories(cv, t=0.0):
    r = np.random.default_rng(33)
    for _ in range(260):                                                # 黑色虛空
        cv.put("·", r.uniform(-7.1, 7.1), r.uniform(-4, 4), 0.08, 5, r.uniform(0.15, 0.5))
    pos = []
    for n, (x, y, kind) in enumerate(MEM):                              # 低重力：每段記憶自己起伏
        dy = 0.14 * math.sin(TAU * ((1 + n % 2) * t + n / 6))
        pos.append((x, y + dy))
    for (a, b) in ((0, 1), (1, 2), (0, 3), (3, 4), (4, 2), (4, 5)):    # 跳過去的弧線，中間漂著杏仁水
        (x0, y0), (x1, y1) = pos[a], pos[b]
        for s in np.linspace(0.08, 0.92, 22):
            x, y = x0 + (x1 - x0) * s, y0 + (y1 - y0) * s + 1.1 * s * (1 - s) + 0.4
            cv.put("·", x, y, 0.1, 6, 0.6)
        x, y = (x0 + x1) / 2, (y0 + y1) / 2 + 0.68
        cv.put("瓶", x, y, 0.26, 6, 0.95, ang=TAU * t * (1 if a % 2 else -1) + a, w="B")
    for (x, y), (_, _, kind) in zip(pos, MEM):
        memory(cv, x, y, kind)


def l18_paranoia(cv, t=0.0):
    r = np.random.default_rng(34)
    for _ in range(200):
        cv.put("·", r.uniform(-7.1, 7.1), r.uniform(-4, 4), 0.08, 5, r.uniform(0.1, 0.4))
    for k in range(6, -1, -1):                                          # 同一段記憶，越往右越暗、越破碎、越多複本
        shifts = r.uniform(-0.25, 0.25, 40) * (k / 6)

        def glitch(y, sh=shifts):
            return float(sh[int((y + 1.5) / 0.15) % 40])

        memory(cv, -4.6 + k * 1.75, 0.2 + 0.25 * math.sin(k * 1.3), "home", dark=k / 7.5, glitch=glitch if k else None,
               sc=1.2 - 0.06 * k)
    for _ in range(40):                                                 # 故障條
        y, x0, L = r.uniform(-3.2, 3.6), r.uniform(-2, 6.5), r.uniform(0.4, 1.6)
        for x in np.arange(x0, x0 + L, 0.12):
            cv.put("▒", x, y, 0.12, 5, 0.6)
    for _ in range(18):                                                 # 跟著你、但不會傷害你的影子
        cv.put("影", r.uniform(-1, 6.8), r.uniform(-2.2, -1.2), r.uniform(0.15, 0.3), 5, 0.8)
    cv.word("偏執效應", 4.2, 3.0, 0.24, 1, 0.9, w="B")


# ================================================================ Level 19 深淵旅店
CARPET = ["◆·◇·", "·△·▽", "◇·◆·", "·▽·△"]


def l19_corridor(cv, t=0.0):
    K = 9

    def cell(sf, k, j, x, y, z):
        km = k % K
        if sf in "LR":
            if k % 3 == 0:
                return ("┃", 6, 0.9, "B")                               # 多得不合理的支撐柱
            if km == 4 and j <= 7:
                return ("門", 3, 0.8)
            return ("壁", 4 if (k // 3 + j // 3) % 2 else 1, 0.55)
        if sf == "F":
            i = j
            ch = CARPET[k % 4][i % 4]
            return (ch, (1, 3, 2, 4)[(k // 2 + i // 2) % 4], 0.9) if ch != "·" else ("·", 1, 0.6)
        if sf == "C":
            if km == 7 and abs(x) < 0.3:
                return ("○", 5, 0.8, "B")                               # 電阻上萬歐姆的燈，幾乎不亮
            return ("□", 6, 0.3)
        return None

    proj = corridor(cv, cell, bend=0.012, fogk=0.97, end=False)
    X, Y = proj(0.0, 1.1, 7 * 0.22 * 9 / 9 + 0.22 * 16)
    cv.latin("R ≈ 10 kΩ", X + 0.9, Y - 0.2, 0.16, 5, 0.75)


HVY = {(0, 1, 0, 1): "━", (1, 0, 1, 0): "┃", (0, 1, 1, 0): "┏", (0, 0, 1, 1): "┓", (1, 1, 0, 0): "┗", (1, 0, 0, 1): "┛",
       (1, 1, 1, 0): "┣", (1, 0, 1, 1): "┫", (0, 1, 1, 1): "┳", (1, 1, 0, 1): "┻", (1, 1, 1, 1): "╋",
       (0, 1, 0, 0): "╺", (0, 0, 0, 1): "╸", (1, 0, 0, 0): "╹", (0, 0, 1, 0): "╻"}


@lru_cache(maxsize=None)
def braid_maze(R=14, Cn=31, seed=19, extra=24):
    """生成樹（隨機深度優先）＋ extra 條額外的邊：有環也有死路。回傳 (邊集合, 一條長度最接近 28 的環)。"""
    rng = np.random.default_rng(seed)
    seen, stack, E = {(0, 0)}, [(0, 0)], set()
    nb = lambda v: [(v[0] + a, v[1] + b) for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1)) if 0 <= v[0] + a < R and 0 <= v[1] + b < Cn]  # noqa: E731
    while stack:
        v = stack[-1]
        opts = [w for w in nb(v) if w not in seen]
        if not opts:
            stack.pop()
            continue
        w = opts[int(rng.integers(len(opts)))]
        seen.add(w)
        E.add(frozenset((v, w)))
        stack.append(w)
    tree = set(E)
    cand = [frozenset((v, w)) for v in seen for w in nb(v) if frozenset((v, w)) not in E]
    cand = sorted(set(cand), key=lambda e: sorted(e))
    for k in rng.choice(len(cand), extra, replace=False):
        E.add(cand[k])

    def tree_path(a, b):
        adj = {}
        for e in tree:
            u, v = tuple(e)
            adj.setdefault(u, []).append(v)
            adj.setdefault(v, []).append(u)
        prev, q = {a: None}, [a]
        while q:
            u = q.pop(0)
            for v in adj[u]:
                if v not in prev:
                    prev[v] = u
                    q.append(v)
        p = [b]
        while p[-1] != a:
            p.append(prev[p[-1]])
        return p

    best = None
    for e in E - tree:
        a, b = sorted(e)
        p = tree_path(a, b)
        if best is None or abs(len(p) - 28) < abs(len(best) - 28):
            best = p
    return frozenset(E), tuple(best + [best[0]])


def l19_plan(cv, t=0.0):
    g, X0, Y0, R, Cn = 0.44, -6.6, 3.5, 14, 31
    E, loop = braid_maze(R, Cn)
    xy = lambda v: (X0 + v[1] * g, Y0 - v[0] * g)                      # noqa: E731
    r = np.random.default_rng(36)
    for i in range(R):
        for j in range(Cn):
            v = (i, j)
            key = tuple(int(frozenset((v, w)) in E) for w in ((i - 1, j), (i, j + 1), (i + 1, j), (i, j - 1)))
            if not any(key):
                continue
            x, y = xy(v)
            cv.put(HVY[key], x, y, g, (1, 2, 4, 3)[(i // 4 + j // 5) % 4], 0.85, w="B")
            if sum(key) == 1 and r.random() < 0.45:
                cv.put("房", x + 0.22 * (key[1] - key[3]) * -1, y + 0.22 * (key[0] - key[2]) * -1, 0.2, 0, 0.75)
            if r.random() < 0.05:
                cv.put("○", x + 0.11, y + 0.11, 0.12, 5, 0.85)
    L = len(loop) - 1
    for v in loop:
        x, y = xy(v)
        cv.put("·", x, y, 0.2, 5, 0.6)
    for q in range(8, -1, -1):                                          # 一圈 5 秒：走幾個彎就回到原處
        s = (L * t - 0.25 * q) % L
        i0 = int(s)
        (ax, ay), (bx, by) = xy(loop[i0]), xy(loop[i0 + 1])
        u = s - i0
        x, y = ax + (bx - ax) * u, ay + (by - ay) * u
        if q:
            cv.put("·", x, y, 0.16, 0, 0.6 * (1 - q / 9))
        else:
            cv.put("人", x, y, 0.34, 0, 1.0, w="H")
    cv.word("客房化為走廊，走廊又化作客房", 0.6, -2.95, 0.15, 0, 0.8)


# ================================================================ 目錄
#     編號: (函式, 檔名, 調色盤, level, class, 標題, 英文副標)
PLATES = {
    13: (l3_station, "ElectricalStation", "BR_ELECTRIC", "3", "2", "Level 3 · 電氣室",
         "Wires, transformers and pipes of boiling water; signs of strange symbols followed by numbers"),
    14: (l3_circuit, "EndlessCircuit", "BR_ELECTRIC", "3", "2", "Level 3 · 無盡迴路",
         "Current that never weakens, flowing round circuits with no beginning and no end"),
    15: (l5_hall, "HotelHall", "BR_HOTEL", "5", "5", "Level 5 · 恐怖旅館",
         "A 1930s hotel with 1920s furniture; jazz from nowhere, and portraits that watch you pass"),
    16: (l5_boiler, "BoilerRoom", "BR_HOTEL", "5", "5", "Level 5 · 鍋爐房",
         "Staff only: hot, smoky corridors, and a boiler like a face that whispers"),
    17: (l8_cave, "CaveSystem", "BR_CAVE", "8", "3", "Level 8 · 洞穴系統",
         "Stalactites, frost, a rotten plank bridge, and a cold pool that never freezes"),
    18: (l8_moths, "MothLight", "BR_CAVE", "8", "3", "Level 8 · 死亡飛蛾",
         "In total darkness the death moths circle the only light; fungal spiders wait in their webs"),
    19: (l9_street, "DarkSuburbs", "BR_SUBURB", "9", "4", "Level 9 · 黑暗郊區",
         "Endless night, sodium streetlights, and a fog that drains the colour from everything"),
    20: (l9_map, "NeighbourhoodWatch", "BR_SUBURB", "9", "4", "Level 9 · 鄰里守望",
         "Identical houses along the main street; further out, stranger buildings, then only night-wood"),
    21: (l12_flesh, "Aedificium", "BR_FLESH", "12", "?", "Level 12 · 造物",
         "The white walls are a disguise: flesh shows through the cracks, and the observers hide there"),
    22: (l12_tv, "Static", "BR_FLESH", "12", "?", "Level 12 · 靜電",
         "A television full of static, and a window onto a dark sky no one can reach"),
    23: (l13_glass, "Greenhouse", "BR_GREEN", "13", "1", "Level 13 · 幻境溫室",
         "Glass walls, soft rain, bright flowers, and fog beyond the glass"),
    24: (l13_islands, "Archipelago", "BR_GREEN", "13", "1", "Level 13 · 群島",
         "Every level a small island; the greenhouse is one more among countless others"),
    25: (l14_corridor, "Hospital", "BR_HOSPITAL", "14", "4", "Level 14 · 孤冷醫院",
         "Contaminated rooms, a floor that may give way, and footsteps somewhere behind you"),
    26: (l14_plan, "HospitalRooms", "BR_HOSPITAL", "14", "4", "Level 14 · 房間類型",
         "Reception, operating room, ward, a six-sided storage room, and the torture room to avoid"),
    27: (l15_tunnel, "FutureCorridor", "BR_FUTURE", "15", "1e", "Level 15 · 未來走廊",
         "Clean white corridors, LED strips, vents in all the wrong places, black numbers on the walls"),
    28: (l15_machines, "Machines", "BR_FUTURE", "15", "1e", "Level 15 · 機器",
         "Gears, dials and labels no one can read; in a blackout only a heartbeat-like ticking"),
    29: (l16_corridor, "Asylum", "BR_ASYLUM", "16", "2", "Level 16 · 傑·巴里精神病院",
         "Blue-and-white concrete corridors, lockers, a wall phone, and exit signs to another asylum"),
    30: (l16_zones, "FourZones", "BR_ASYLUM", "16", "2", "Level 16 · 四個區域",
         "Centre, Loop, Replica and Novel zones; eight floors, generators in the basement"),
    31: (l17_ship, "CargoShip", "BR_SHIP", "17", "1", "Level 17 · 廢棄運輸船",
         "A vast cargo ship that never stops moving across an endless sea"),
    32: (l17_imprint, "Imprint", "BR_SHIP", "17", "1", "Level 17 · 印記",
         "A ghostly imprint that walks where travellers once walked; further on, the corridor floods"),
    33: (l18_memories, "Memories", "BR_MEMORY", "18", "Ψ", "Level 18 · 再次浮現的回憶",
         "Childhood memories floating in a black void, with almond water to jump between them"),
    34: (l18_paranoia, "Paranoia", "BR_MEMORY", "18", "Ψ", "Level 18 · 偏執效應",
         "After a day or two the memories darken, glitch and copy themselves; shadows follow"),
    35: (l19_corridor, "AbyssInn", "BR_INN", "19", "1", "Level 19 · 深淵旅店",
         "A dim 1990s motel: busy carpets, too many pillars, lamps of ten thousand ohms"),
    36: (l19_plan, "InnLoops", "BR_INN", "19", "1", "Level 19 · 環路",
         "Corridors that loop back on themselves; a few turns and you are where you started"),
}
GIFS = {"3": 14, "5": 15, "8": 18, "9": 19, "12": 22, "13": 23, "14": 25, "15": 28, "16": 29, "17": 31, "18": 33, "19": 36}


def draw(n, t=0.0, W=1280, H=720, flat=True):
    f, _, pal, lv, kl, title, sub = PLATES[n]
    cv = Canvas(pal, W, H, flat=flat, seed=n)
    f(cv, t)
    cv.caption(title, sub, lv, kl)
    return cv


def plate_name(n):
    return f"{n:02d}_{PLATES[n][1]}.png"


def gif_stem(level):
    return f"L{int(level):02d}_{PLATES[GIFS[level]][1]}_loop"


def make_gif(level, n=100, fps=20, out_dir=None):
    out_dir = Path(out_dir) if out_dir else OUT
    out_dir.mkdir(parents=True, exist_ok=True)
    big, small = out_dir / f"{gif_stem(level)}.gif", out_dir / f"{gif_stem(level)}_small.gif"
    if big.exists() and small.exists():
        print("skip (exists, never overwrite):", big.name)
        return
    fr = [draw(GIFS[level], i / n).img for i in range(n)]
    if not big.exists():
        print(big.name, f"{G.save_gif(fr, big, fps) / 1e6:.1f} MB", flush=True)
    if not small.exists():
        done = False
        for scale in (1.0, 0.75, 0.6, 0.5, 0.4, 0.33):
            for colors in (128, 64, 32):
                size = G.save_gif(fr, small, fps, scale, colors)
                if size < 5e6:
                    done = True
                    break
            if done:
                break
        assert size < 5e6, (small.name, size)
        print(small.name, f"scale {scale}", f"{colors} colors", f"{size / 1e6:.1f} MB", flush=True)


def sheet(files, out, cols=4, w=480):
    ims = [Image.open(f).convert("RGB").resize((w, w * 9 // 16), Image.LANCZOS) for f in files]
    rows = (len(ims) + cols - 1) // cols
    S = Image.new("RGB", (cols * w + (cols + 1) * 8, rows * (w * 9 // 16) + (rows + 1) * 8), (20, 20, 20))
    for k, im in enumerate(ims):
        S.paste(im, (8 + (k % cols) * (w + 8), 8 + (k // cols) * (w * 9 // 16 + 8)))
    S.save(out)
    return out


SAGE_IN = HERE / "sage_check" / "back_more_graph.json"
SAGE_OUT = HERE / "sage_check" / "back_more_sage.json"


def _test_mask():
    M = np.zeros((9, 11), bool)
    M[2:7, 2:9] = True
    M[4, 5] = False                                                     # 中間挖一格：外圈＋內圈
    M[1, 1] = True                                                      # 斜角相接：度數 4 的格點
    return M


def graph_stats():
    """本模組自己算的圖數據（和 Sage 對照的那幾項）：迷宮、選出的環、兩個邊界圖（測試格子、第 14 張的第一層電路）。"""
    def comps(adj):
        seen, c = set(), 0
        for v in adj:
            if v in seen:
                continue
            c += 1
            st = [v]
            seen.add(v)
            while st:
                u = st.pop()
                for w in adj[u]:
                    if w not in seen:
                        seen.add(w)
                        st.append(w)
        return c

    E, loop = braid_maze()
    out = dict(maze=dict(n=14 * 31, edges=len(E), cyclomatic=len(E) - 14 * 31 + 1, loop_len=len(loop) - 1))
    for name, M in (("test", _test_mask()), ("circuit", circuits()[0][3])):
        loops, adj = boundary_loops(M)
        out[name] = dict(n=len(adj), edges=sum(len(v) for v in adj.values()) // 2, components=comps(adj),
                         odd=sum(len(v) % 2 for v in adj.values()), loops=len(loops))
    return out


def write_sage_input():
    """給 sage_check/back_more_sage.py 的圖（邊用頂點編號）。"""
    import json
    E, loop = braid_maze()
    idx = lambda v: v[0] * 31 + v[1]                                   # noqa: E731
    d = dict(maze=dict(n=14 * 31, edges=sorted(sorted(idx(v) for v in e) for e in E), loop=[idx(v) for v in loop]))
    for name, M in (("test", _test_mask()), ("circuit", circuits()[0][3])):
        _, adj = boundary_loops(M)
        verts = sorted(adj)
        k = {v: i for i, v in enumerate(verts)}
        d[name] = dict(n=len(verts), edges=sorted({tuple(sorted((k[u], k[v]))) for u in adj for v in adj[u]}))
    SAGE_IN.write_text(json.dumps(d), encoding="utf-8")
    return SAGE_IN


def check():
    M = _test_mask()
    loops, adj = boundary_loops(M)
    P = np.pad(M, 1)
    edges = int((P[1:, :] != P[:-1, :]).sum() + (P[:, 1:] != P[:, :-1]).sum())
    assert sum(len(p) - 1 for p in loops) == edges == sum(len(v) for v in adj.values()) // 2
    assert all(len(v) in (2, 4) for v in adj.values()) and all(p[0] == p[-1] for p in loops)
    E, loop = braid_maze()
    assert len(E) == 14 * 31 - 1 + 24 and loop[0] == loop[-1] and len(set(loop[:-1])) == len(loop) - 1
    assert all(frozenset((a, b)) in E for a, b in zip(loop, loop[1:]))
    if SAGE_OUT.exists():                                               # 和 SageMath 對照（Graph：連通分量、度數、環數、環是不是子圖裡的一個圈）
        import json
        S, mine = json.loads(SAGE_OUT.read_text(encoding="utf-8")), graph_stats()
        m = mine["maze"]
        assert (S["maze"]["n"], S["maze"]["edges"], S["maze"]["cyclomatic"], S["maze"]["loop_len"]) == (m["n"], m["edges"], m["cyclomatic"], m["loop_len"])
        assert S["maze"]["connected"] and S["maze"]["loop_is_cycle"] and S["maze"]["loop_in_graph"]
        for name in ("test", "circuit"):
            g, q = S[name], mine[name]
            assert (g["n"], g["edges"], g["components"]) == (q["n"], q["edges"], q["components"]) and g["eulerian_components"] and q["odd"] == 0
    gl = gear_layout()
    for g in gl:
        assert (12 * (g["n"] // 2)) % g["n"] == 0 and (12 * (g["n"] // 6)) % g["n"] == 0, g["n"]   # 每個循環轉過的角度是對稱角的整數倍
    used, YO = set(), FF.font_path("Yo", "R")
    for n in PLATES:                                                    # 每一張都畫得出來，用到的字都在字型裡
        cv = draw(n, 0.0, 320, 180)
        used |= cv.used
    missing = sorted(ch for ch in used if not FF.has_glyph(YO, 0, ch))
    assert not missing, missing
    for lv, n in GIFS.items():                                          # 無縫：t = 1 和 t = 0 一樣
        a, b = np.asarray(draw(n, 0.0, 320, 180).img), np.asarray(draw(n, 1.0, 320, 180).img)
        assert (a == b).all(), lv
    return "ok"


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["sage"]:
        print(write_sage_input())
    elif not args:
        print("back_more check", check() if FF.fonts_installed() else "ok (fonts not installed, skipped)")
    elif args[0] == "preview":
        PREV.mkdir(exist_ok=True)
        todo = [int(a) for a in args[1:]] or list(PLATES)
        for n in todo:
            draw(n, 0.0, 960, 540, flat=False).img.save(PREV / plate_name(n))
            print(plate_name(n), flush=True)
        files = [PREV / plate_name(n) for n in PLATES if (PREV / plate_name(n)).exists()]
        print(sheet(files[:12], PREV / "sheet_3.png"), sheet(files[12:], PREV / "sheet_4.png") if len(files) > 12 else "")
    elif args[0] in ("final", "all"):
        OUT.mkdir(parents=True, exist_ok=True)
        todo = [int(a) for a in args[1:]] if args[0] == "final" and args[1:] else list(PLATES)
        for n in todo:
            out = OUT / plate_name(n)
            if out.exists():
                print("skip (exists, never overwrite):", out.name)
                continue
            draw(n, 0.0, 3840, 2160, flat=False).img.save(out)
            print(out.name, flush=True)
        if args[0] == "all":
            for lv in GIFS:
                make_gif(lv)
    elif args[0] == "gif":
        for lv in (args[1:] or list(GIFS)):
            make_gif(lv)
