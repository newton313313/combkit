"""
prime_art.py —— 素數的星空（primeart）的畫法：純色底、無光暈。

    hexagon(c, r, rot)             正六邊形的頂點（Eisenstein 格子的 Voronoi 胞）
    pil_area(fr, path, x, y, pos, neg, bg)   階梯函數 y(x) 的面積圖（每個像素欄取區間內的最大與最小值）
    PrimePlate                     沿用 EllPlate；新增 area（面積圖）、text（Arial 的小字）
    PAL 新增 COMET、ZENITH、MAGNOLIA、CHAMOIS

數學在 combkit/prime_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.ell_art import *  # noqa: F401,F403   （含 ell_art 以前的調色盤與畫法）
from combkit.draw.ell_art import EllPlate
from combkit.draw.ring_art import _flat
from combkit.draw.cover_art import pil_canvas, pil_save
from combkit.draw import art_kit as _ak

_NEW = {
    "COMET":    _flat("#0A0F1F", "#E9ECF5", ["#E9ECF5", "#FFB347", "#5DA9E9", "#FF6F61", "#B8E986", "#C3A6FF", "#FFE066"], False),
    "ZENITH":   _flat("#101418", "#EFEDE6", ["#EFEDE6", "#F25F5C", "#70C1B3", "#FFE066", "#247BA0", "#B39CD0", "#F4A261"], False),
    "MAGNOLIA": _flat("#F8F4EF", "#24212B", ["#24212B", "#C44536", "#197278", "#E0A100", "#283D3B", "#8E6C8A", "#D88C6C"]),
    "CHAMOIS":  _flat("#F3ECDC", "#2B2620", ["#2B2620", "#B5452E", "#2F6F9F", "#D19A2A", "#4E8B57", "#7A5C9E", "#C9733E"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def hexagon(c, r, rot=np.pi / 6):
    a = rot + np.arange(6) * np.pi / 3
    return np.c_[c[0] + r * np.cos(a), c[1] + r * np.sin(a)]


def pil_area(fr, path, x, y, pos, neg, bg, ss=2):
    """y 是在 x[i] 跳到 y[i] 的階梯函數（x 遞增）；每個像素欄畫出 0 到該欄最大值（pos 色）與最小值（neg 色）。"""
    img, dr, to_px = pil_canvas(fr, ss, hexrgb(bg))
    W, H = img.size
    x0, x1, y0, y1 = fr.box
    edges = x0 + (x1 - x0) * np.arange(W + 1) / W
    x, y = np.asarray(x, float), np.asarray(y, float)
    i0 = np.clip(np.searchsorted(x, edges[:-1], side="right") - 1, 0, len(x) - 1)
    i1 = np.clip(np.searchsorted(x, edges[1:], side="right") - 1, 0, len(x) - 1)
    hi = np.array([y[a:b + 1].max() for a, b in zip(i0, i1)])
    lo = np.array([y[a:b + 1].min() for a, b in zip(i0, i1)])
    _, zy = to_px(0, 0)
    _, hy = to_px(0, hi)
    _, ly = to_px(0, lo)
    pc, nc = tuple(int(v) for v in hexrgb(pos)), tuple(int(v) for v in hexrgb(neg))
    for k in range(W):
        if hi[k] > 0:
            dr.line([k, zy, k, hy[k]], fill=pc)
        if lo[k] < 0:
            dr.line([k, zy, k, ly[k]], fill=nc)
    return pil_save(img, path, ss)


class PrimePlate(EllPlate):
    def area(self, fr, name, x, y, pos, neg):
        path = self.cache(f"{name}_{self.KEY}")
        if not path.exists():
            pil_area(fr, path, x, y, pos, neg, self.P["bg"][0])
        self.add(self.image(path, fr.w, fr.h, fr.c))

    def text(self, s, xy, color, size=12, opacity=0.9):
        t = Text(s, font="Arial", font_size=size).set_fill(color, opacity)
        return t.move_to([xy[0], xy[1], 0])
