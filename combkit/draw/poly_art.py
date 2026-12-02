"""
poly_art.py —— 多面體與四維正多胞體（polyart）的畫法：純色底、無光暈。

    rot3(a, b, c)                          3D 旋轉（Euler ZXZ：先繞 z 轉 a，再繞 x 轉 b，再繞 z 轉 c）；看的人在 +z
    shrink(P, f)                           多邊形往重心縮 f（讓底色露出來當作邊）
    shaded_faces(S, R, colfn, shadow, ...) 凸多面體的可見面（背面剔除）與分階的明暗
    PolyPlate                              沿用 QuasiPlate；solids()（多個多面體畫進一張點陣圖）、wires()（線段依深度排序）、
                                           tubes()（有遮擋縫的管子）
    PAL 新增 VERDIGRIS、GOUACHE、CERAMIC、SEPIA

數學在 combkit/poly_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import math

import numpy as np

from combkit.draw.quasi_art import *  # noqa: F401,F403   （含 quasi_art 以前的調色盤與畫法）
from combkit.draw.quasi_art import QuasiPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "VERDIGRIS": _flat("#0D2421", "#E8F1EC", ["#E8F1EC", "#3FB8AF", "#F2C14E", "#E36414", "#7BC67E", "#9A8FD9", "#F28482"], False),
    "SEPIA":     _flat("#1C1510", "#F1E6D6", ["#F1E6D6", "#D9A05B", "#B5523B", "#6C9A8B", "#E8C547", "#8C6A9F", "#C97B4A"], False),
    "CERAMIC":   _flat("#EEF1F3", "#1F2A36", ["#1F2A36", "#2B59C3", "#E07A5F", "#F2CC8F", "#3D9970", "#8D5A97", "#D64933"]),
    "GOUACHE":   _flat("#F3ECE0", "#2A2420", ["#2A2420", "#D1495B", "#2E86AB", "#EDAE49", "#00798C", "#8E5572", "#66A182"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def rot3(a, b, c=0.0):
    a, b, c = (math.radians(x) for x in (a, b, c))

    def rz(t):
        return np.array([[math.cos(t), -math.sin(t), 0], [math.sin(t), math.cos(t), 0], [0, 0, 1.0]])
    rx = np.array([[1.0, 0, 0], [0, math.cos(b), -math.sin(b)], [0, math.sin(b), math.cos(b)]])
    return rz(c) @ rx @ rz(a)


def shrink(P, f):
    P = np.asarray(P, float)
    c = P.mean(0)
    return c + (P - c) * (1 - f)


def shaded_faces(S, R, colfn, shadow, light=(-0.45, 0.55, 0.70), levels=4, gap=0.04, hi="#FFFFFF", amp=(0.55, 0.22)):
    """回傳 [(2D 多邊形, 顏色)]：法向量朝外、朝向看的人（+z）的面；明暗 = 法向量與光的夾角，分 levels 階。"""
    V = np.asarray(S["V"], float) @ R.T
    N = np.asarray(S["N"], float) @ R.T
    L = np.asarray(light, float)
    L = L / np.linalg.norm(L)
    out = []
    for fi, (f, n) in enumerate(zip(S["F"], N)):
        if n[2] <= 1e-9:
            continue
        b = max(0.0, float(n @ L))
        b = round(b * (levels - 1)) / (levels - 1)
        base = colfn(fi)
        col = lerp_hex(lerp_hex(base, shadow, amp[0]), lerp_hex(base, hi, amp[1]), b)
        out.append((shrink(V[f][:, :2], gap), col))
    return out


class PolyPlate(QuasiPlate):
    def solids(self, fr, name, items, shadow=None, gap=0.04, levels=4, light=(-0.45, 0.55, 0.70), amp=(0.55, 0.22),
               under=()):
        """items：[(S, R, 中心 (x, y)（資料座標）, 縮放, colfn)]，全部畫進同一張點陣圖；under：先畫的 [(多邊形, 顏色)]。"""
        shadow = shadow or (self.P["bg"][0] if not self.P["light"] else self.P["ink"])
        polys, cols = [np.asarray(P, float) for P, c in under], [c for P, c in under]
        for S, R, c, sc, colfn in items:
            for P, col in shaded_faces(S, R, colfn, shadow, light, levels, gap, amp=amp):
                polys.append(np.asarray(c, float) + sc * P)
                cols.append(col)
        self.polys(fr, name, polys, cols)

    def wires(self, fr, name, segs, dots=()):
        """segs：[(p, q, 顏色, 寬（4K 像素）, 深度)]，由遠（深度小）到近畫；dots：[(p, 顏色, 半徑, 深度)] 一起排序。"""
        items = [(z, 0, s) for s in segs for z in (s[4],)] + [(d[3], 1, d) for d in dots]
        items.sort(key=lambda t: t[0])

        def draw(img, dr, to_px, ss):
            for z, kind, s in items:
                if kind == 0:
                    p, q, col, w, _ = s
                    (x1, x2), (y1, y2) = to_px([p[0], q[0]], [p[1], q[1]])
                    W = max(1, int(round(w * ss)))
                    c = tuple(int(v) for v in hexrgb(col))
                    dr.line([x1, y1, x2, y2], fill=c, width=W)
                    if W >= 4:
                        r = W / 2
                        for x, y in ((x1, y1), (x2, y2)):
                            dr.ellipse([x - r, y - r, x + r, y + r], fill=c)
                else:
                    p, col, r, _ = s
                    (x,), (y,) = to_px([p[0]], [p[1]])
                    r = r * ss
                    dr.ellipse([x - r, y - r, x + r, y + r], fill=tuple(int(v) for v in hexrgb(col)))
        self.pil(fr, name, draw)

    def tubes(self, fr, name, curves, gapcol, gap=3.0, beads=()):
        """curves：[(點 (n, 2), 深度 (n,), 顏色們 (n,), 寬們 (n,), 是否封閉)]。每段先畫底色的寬線（做出遮擋的縫）再畫顏色。
        beads：[(p, 顏色, 半徑, 深度)]。"""
        segs = []
        for P, Z, C, Wd, closed in curves:
            n = len(P)
            for i in range(n if closed else n - 1):
                j = (i + 1) % n
                segs.append(((Z[i] + Z[j]) / 2, 0, (P[i], P[j], C[i], Wd[i])))
        segs += [(b[3], 1, b) for b in beads]
        segs.sort(key=lambda t: t[0])
        g = tuple(int(v) for v in hexrgb(gapcol))

        def draw(img, dr, to_px, ss):
            for z, kind, s in segs:
                if kind == 0:
                    p, q, col, w = s
                    (x1, x2), (y1, y2) = to_px([p[0], q[0]], [p[1], q[1]])
                    W = max(1, int(round(w * ss)))
                    G = W + int(round(2 * gap * ss))
                    dr.line([x1, y1, x2, y2], fill=g, width=G)
                    c = tuple(int(v) for v in hexrgb(col))
                    dr.line([x1, y1, x2, y2], fill=c, width=W)
                    r = W / 2
                    for x, y in ((x1, y1), (x2, y2)):
                        dr.ellipse([x - r, y - r, x + r, y + r], fill=c)
                else:
                    p, col, r, _ = s
                    (x,), (y,) = to_px([p[0]], [p[1]])
                    R2 = (r + gap) * ss
                    dr.ellipse([x - R2, y - R2, x + R2, y + R2], fill=g)
                    R1 = r * ss
                    dr.ellipse([x - R1, y - R1, x + R1, y + R1], fill=tuple(int(v) for v in hexrgb(col)))
        self.pil(fr, name, draw)
