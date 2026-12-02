"""
sand_art.py —— 沙堆的恆等元（sandart）的畫法：格子上的高度點陣（方格、三角格、蜂巢格）；純色底、無光暈。

    height_rgb(Z, cols)                     整數陣列 → RGB（Z 的值當 cols 的索引）
    nearest_site(X, Y, e1, e2, offsets, shape)
                                            平面上每個像素最近的格點：格點是 a e₁ + b e₂ + offsets[k]（0 ≤ a、b < shape）；
                                            回傳 (k, a, b, d)，d 是到那個格點的距離（離開格子太遠的像素給底色用）
    lattice_png(fr, path, kind, vals, cols, bg, ss)
                                            三角格（kind="tri"，vals 是 n×n）或蜂巢格（kind="hex"，vals = (A, B)）的點陣：
                                            每個格點的 Voronoi 胞（三角格是正六邊形、蜂巢格是正三角形）塗上 cols[值]
                                            值 −1 取 cols 的最後一個（把底色放在最後，就能讓「沒有沙也沒倒過」的格子是底色）
    SandPlate                               沿用 HedgePlate；grid(fr, name, Z, cols, gap)：方格的高度點陣
    PAL 新增 DUNE、BASALT、CORAL、GLACIER

數學在 combkit/sand_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import math

import numpy as np

from combkit.draw.hedge_art import *  # noqa: F401,F403   （含 shuffle_art 以前的調色盤與畫法）
from combkit.draw.hedge_art import HedgePlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "DUNE":    _flat("#EFE4D0", "#2B2118", ["#2B2118", "#C1502E", "#E9B44C", "#3E6B7A", "#7C9A62", "#A0522D", "#D9C3A0"]),
    "BASALT":  _flat("#17181C", "#ECE7DE", ["#ECE7DE", "#F2A65A", "#E05A47", "#4FA3A5", "#E9D985", "#8D6CAB", "#9FC490"], False),
    "CORAL":   _flat("#F7E8E1", "#1F2A3A", ["#1F2A3A", "#E4572E", "#F3A712", "#29335C", "#669BBC", "#A8C686", "#C17767"]),
    "GLACIER": _flat("#0E1B26", "#E8F1F2", ["#E8F1F2", "#9AD1D4", "#F4B860", "#C8553D", "#5B8E7D", "#BCA0DC", "#F2E8CF"], False),
})


def height_rgb(Z, cols):
    C = np.array([hexrgb(c) for c in cols], float)
    return C[np.asarray(Z, int)]


def nearest_site(X, Y, e1, e2, offsets, shape):
    e1, e2 = np.asarray(e1, float), np.asarray(e2, float)
    Minv = np.linalg.inv(np.c_[e1, e2])
    best_d = np.full(X.shape, np.inf)
    K = np.zeros(X.shape, int)
    A = np.zeros(X.shape, int)
    B = np.zeros(X.shape, int)
    for k, o in enumerate(offsets):
        px, py = X - o[0], Y - o[1]
        fa = Minv[0, 0] * px + Minv[0, 1] * py
        fb = Minv[1, 0] * px + Minv[1, 1] * py
        a0, b0 = np.floor(fa).astype(int), np.floor(fb).astype(int)
        for da in (0, 1):
            for db in (0, 1):
                a, b = a0 + da, b0 + db
                sx = a * e1[0] + b * e2[0] + o[0]
                sy = a * e1[1] + b * e2[1] + o[1]
                d = np.hypot(X - sx, Y - sy)
                ok = (a >= 0) & (a < shape[0]) & (b >= 0) & (b < shape[1])
                d = np.where(ok, d, np.inf)
                m = d < best_d
                best_d[m], K[m], A[m], B[m] = d[m], k, a[m], b[m]
    return K, A, B, best_d


def lattice_png(fr, path, kind, vals, cols, bg, ss=2):
    X, Y = fr.grid(ss)
    C = np.array([hexrgb(c) for c in cols], float)
    r3 = math.sqrt(3)
    if kind == "tri":
        V = [np.asarray(vals)]
        e1, e2, offs, lim = (1.0, 0.0), (0.5, r3 / 2), [(0.0, 0.0)], 0.5 / math.cos(math.pi / 6)
    else:
        V = [np.asarray(v) for v in vals]
        e1, e2, offs, lim = (r3, 0.0), (r3 / 2, 1.5), [(0.0, 0.0), (r3 / 2, 0.5)], 1.0
    K, A, B, d = nearest_site(X, Y, e1, e2, offs, V[0].shape)
    val = np.zeros(X.shape, int)
    for k, Vk in enumerate(V):
        m = K == k
        val[m] = Vk[A[m], B[m]]
    out = C[val]
    out[d > lim * 1.001] = hexrgb(bg)
    return fr.png(out, path, ss)


class SandPlate(HedgePlate):
    def grid(self, fr, name, Z, cols, gap=0.0):
        """方格的高度點陣：fr 的 box 要是 (0, 欄數, 0, 列數)，Z[0] 畫在最上面。"""
        self.cells(fr, name, height_rgb(Z, cols), gap)
