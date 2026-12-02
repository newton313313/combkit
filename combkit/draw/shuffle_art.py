"""
shuffle_art.py —— 洗牌的偏差（shuffleart）的畫法：機率表的拼布、格子點陣、弦圖與編織線；純色底、無光暈。

    log_bands(R, step, lim)          比值 R（例如 n·P，均勻 = 1）取 log2 後每 step 一階，夾在 ±lim 階 → −lim…lim
    diverging(lo, mid, hi, L)        2L + 1 個顏色：lo …… mid …… hi（中間那個是「剛好均勻」）
    cell_rgb(X, Y, C, gap, bg)       格子點陣：Frame 的 box = (0, 欄數, 0, 列數)，C[列, 欄] 是 RGB（第 0 列在最上面）；
                                     gap 是格子之間的縫（格寬的比例），縫是底色
    smooth_step(p, q, m)             兩點之間的 S 形曲線（餘弦插值），m 個點
    circle_pts(m, c, r, start)       圓上 m 個等距點，從 start 角順時針
    ShufflePlate                     raster(fr, name, build)（點陣快取）、curve(fr, P, …)、cells(fr, name, C, gap)
    PAL 新增 FELT、PAPER、CASINO

數學在 combkit/shuffle_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.neuro_art import *  # noqa: F401,F403   （含 lobe_art、cycle_art、geo_art、perm_art、chaos_art、ring_art、catalan_art）
from combkit.draw.neuro_art import NeuroPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "FELT":   _flat("#0F3B2C", "#F1EBDD", ["#F1EBDD", "#E9B44C", "#D1495B", "#56A3A6", "#9BC53D", "#F28F3B", "#8E7DBE"], False),
    "PAPER":  _flat("#F4EFE6", "#1B1B1B", ["#1B1B1B", "#B3001B", "#26547C", "#F49D37", "#3F88C5", "#E7C8A0", "#7A9E7E"]),
    "CASINO": _flat("#141826", "#ECE6D8", ["#ECE6D8", "#F2C14E", "#E4572E", "#4FB3BF", "#8AC926", "#B892FF", "#F7A072"], False),
})


def log_bands(R, step=0.25, lim=8):
    R = np.asarray(R, float)
    with np.errstate(divide="ignore"):
        L = np.log2(np.maximum(R, 1e-300))
    return np.clip(np.round(L / step), -lim, lim).astype(int)


def diverging(lo, mid, hi, L):
    return [lerp_hex(mid, lo, (L - i) / L) for i in range(L)] + [mid] + [lerp_hex(mid, hi, i / L) for i in range(1, L + 1)]


def cell_rgb(X, Y, C, gap=0.08, bg="#000000"):
    C = np.asarray(C, float)
    nr, nc = C.shape[:2]
    j = np.clip(np.floor(X).astype(int), 0, nc - 1)
    i = np.clip(nr - 1 - np.floor(Y).astype(int), 0, nr - 1)
    out = C[i, j].copy()
    if gap > 0:
        fx, fy = X - np.floor(X), Y - np.floor(Y)
        g = gap / 2
        m = (fx < g) | (fx > 1 - g) | (fy < g) | (fy > 1 - g)
        out[m] = hexrgb(bg)
    return out


def smooth_step(p, q, m=24):
    t = np.linspace(0, 1, m)
    s = (1 - np.cos(np.pi * t)) / 2
    return np.c_[p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * s]


def circle_pts(m, c, r, start=np.pi / 2):
    a = start - 2 * np.pi * np.arange(m) / m
    return np.c_[c[0] + r * np.cos(a), c[1] + r * np.sin(a)]


class ShufflePlate(NeuroPlate):
    KEY = "v1"

    def raster(self, fr, name, build, ss=2):
        path = self.cache(f"{name}_{self.KEY}")
        if not path.exists():
            X, Y = fr.grid(ss)
            fr.png(build(X, Y), path, ss)
        self.add(self.image(path, fr.w, fr.h, fr.c))

    def cells(self, fr, name, C, gap=0.08):
        bg = self.P["bg"][0]
        self.raster(fr, name, lambda X, Y: cell_rgb(X, Y, C, gap, bg))

    def curve(self, fr, P, color, width=2.0, closed=False, dash=False, opacity=1.0, d=0.08, g=0.06):
        Q = fr.to(P)
        self.add(dashed(Q, color, width, d, g, closed, opacity) if dash else polyline(Q, color, width, closed, opacity))
