"""
graph_art.py —— 有名的圖（graphart）的畫法：純色底、無光暈。

    normalize(P, R)        頂點座標移到中心、縮放到最大半徑 R
    arc_points(p, q, bend) p 到 q 的圓弧（bend 是弧高與弦長的比，正的往左彎）
    GraphPlate             沿用 PolyPlate；graph()：邊與頂點一次畫進點陣圖（頂點可以加一圈底色的邊）
    PAL 新增 INKWELL、MARZIPAN、CHARCOAL、WHEAT

數學在 combkit/graph_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.poly_art import *  # noqa: F401,F403   （含 poly_art 以前的調色盤與畫法）
from combkit.draw.poly_art import PolyPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "INKWELL":  _flat("#0F1729", "#E8ECF4", ["#E8ECF4", "#F6C445", "#FF6B6B", "#4ECDC4", "#A78BFA", "#F49D37", "#7BD389"], False),
    "CHARCOAL": _flat("#1C1C1E", "#EDEDED", ["#EDEDED", "#FF8C42", "#5BC0EB", "#FDE74C", "#9BC53D", "#E55934", "#C3A6FF"], False),
    "MARZIPAN": _flat("#F5EEE3", "#2B2622", ["#2B2622", "#C8553D", "#2D7DD2", "#F2A541", "#3E885B", "#8E5572", "#4F6D7A"]),
    "WHEAT":    _flat("#F4EFE6", "#1F2933", ["#1F2933", "#D7263D", "#1B998B", "#F49D37", "#3F88C5", "#7B2D26", "#8E9AAF"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def normalize(P, R=1.0):
    P = np.asarray(P, float)
    c = (P.min(0) + P.max(0)) / 2
    Q = P - c
    return Q * (R / np.linalg.norm(Q, axis=1).max())


def arc_points(p, q, bend, m=24):
    p, q = np.asarray(p, float), np.asarray(q, float)
    t = np.linspace(0, 1, m)
    d = q - p
    nrm = np.array([-d[1], d[0]])
    return p[None] + t[:, None] * d[None] + (4 * bend * t * (1 - t))[:, None] * nrm[None]


class GraphPlate(PolyPlate):
    def graph(self, fr, name, P, E, ecol, ew, vcol=None, vr=0.0, halo=None, halo_w=2.0, curves=None, extra=()):
        """P：頂點座標（資料座標）；E：邊 [(u, v)]；ecol、ew：每條邊的顏色與寬（4K 像素），或單一值；
        vcol、vr：頂點的顏色與半徑（單一值或 list）；halo：頂點外圈（底色）；curves：{邊的序號: 折線}（畫成曲線）；
        extra：另外的線段 [(p, q, 顏色, 寬, 深度)]。"""
        P = np.asarray(P, float)
        m = len(E)
        ecol = ecol if isinstance(ecol, (list, tuple)) else [ecol] * m
        ew = ew if isinstance(ew, (list, tuple, np.ndarray)) else [ew] * m
        segs = list(extra)
        for k, (u, v) in enumerate(E):
            if curves and k in curves:
                C = curves[k]
                for a, b in zip(C[:-1], C[1:]):
                    segs.append((a, b, ecol[k], ew[k], k))
            else:
                segs.append((P[u], P[v], ecol[k], ew[k], k))
        dots = []
        if vcol is not None:
            n = len(P)
            vc = vcol if isinstance(vcol, (list, tuple)) else [vcol] * n
            rr = vr if isinstance(vr, (list, tuple, np.ndarray)) else [vr] * n
            for i in range(n):
                if halo is not None:
                    dots.append((P[i], halo, rr[i] + halo_w, 1e9))
                dots.append((P[i], vc[i], rr[i], 1e9 + 1))
        self.wires(fr, name, segs, dots)
