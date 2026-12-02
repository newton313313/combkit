"""
lattice_art.py —— 格與球堆積（latticeart）的畫法：純色底、無光暈。

    disc_layers(fr, name, layers)    很多圓盤（球）一次畫進點陣圖：layers = [(圓心 (n, 2), 半徑（資料座標）, 填色, 邊色, 邊寬)]
    LatticePlate                     沿用 LittlePlate；discs()：同上
    PAL 新增 GRANITE、CORNFLOWER、TOFFEE、GLAZE

數學在 combkit/lattice_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.little_art import *  # noqa: F401,F403   （含 little_art 以前的調色盤與畫法）
from combkit.draw.little_art import LittlePlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "GRANITE":    _flat("#1B1D22", "#ECEDEF", ["#ECEDEF", "#F0A04B", "#E15554", "#4ABDAC", "#A28BD4", "#F6D55C", "#7BC67E"], False),
    "CORNFLOWER": _flat("#EEF2F8", "#1C2333", ["#1C2333", "#3D5A98", "#E07A5F", "#81B29A", "#F2CC8F", "#9B5DE5", "#3D405B"]),
    "TOFFEE":     _flat("#F4ECE1", "#2B1E16", ["#2B1E16", "#B5562F", "#3B7080", "#D4A03A", "#6B8F47", "#8C5383", "#59788E"]),
    "GLAZE":      _flat("#0E2230", "#E9F1F2", ["#E9F1F2", "#F7B267", "#F25F5C", "#70C1B3", "#B8A1E3", "#FFE066", "#9CD08F"], False),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


class LatticePlate(LittlePlate):
    def discs(self, fr, name, layers):
        def draw(img, dr, to_px, ss):
            sx = to_px([0, 1], [0, 0])[0]
            unit = abs(sx[1] - sx[0])
            for P, r, fill, edge, w in layers:
                P = np.asarray(P, float).reshape(-1, 2)
                X, Y = to_px(P[:, 0], P[:, 1])
                R = r * unit
                fc = tuple(int(v) for v in hexrgb(fill))
                ec = tuple(int(v) for v in hexrgb(edge)) if edge else None
                for x, y in zip(X, Y):
                    dr.ellipse([x - R, y - R, x + R, y + R], fill=fc, outline=ec, width=max(1, int(round(w * ss))) if ec else 0)
        self.pil(fr, name, draw)
