"""
tree_art.py —— Butcher 樹林（treeart）的畫法：有根樹（根在下）、巢狀圓、方法 × 樹的拼布、穩定區域與階星的點陣；純色底、無光暈。

    tree_mob(t, c, unit, color, width, dot, root_dot)
                                     有根樹：根在 c，往上長；unit = 層高與葉距（場景單位）
    tree_size(t, unit)               (寬, 高)
    circles_mob(t, c, r, cols, width)
                                     巢狀圓：每個頂點是一個圓，子節點的圓等大地排在父圓裡面（深度決定顏色）
    TreePlate                        沿用 CoverPlate
    PAL 新增 MOSS、BIRCH、CANOPY、LICHEN

數學在 combkit/tree_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import math

import numpy as np

from combkit.draw.cover_art import *  # noqa: F401,F403   （含 spin_art 以前的調色盤與畫法）
from combkit.draw.cover_art import CoverPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak
from combkit import tree_forms as _tf

_ak.PAL.update({
    "MOSS":   _flat("#162019", "#E9EFE4", ["#E9EFE4", "#9BC53D", "#E8A33D", "#5DA9A6", "#D9644A", "#C3A6D8", "#F2D16B"], False),
    "BIRCH":  _flat("#F5F1E8", "#26231F", ["#26231F", "#3E7C59", "#C8553D", "#2E6E9E", "#D9A441", "#8A5A9E", "#7FA34B"]),
    "CANOPY": _flat("#0F1B1E", "#E6F0EE", ["#E6F0EE", "#7BC67E", "#F2B134", "#4FA3C7", "#EF6F6C", "#B9A7E8", "#E9E07A"], False),
    "LICHEN": _flat("#EEF0E6", "#22281F", ["#22281F", "#5B8E3E", "#B5543A", "#3C7A9B", "#C9A227", "#7C5C9E", "#93A97B"]),
})


def tree_size(t, unit):
    P, E, w, root = _tf.layout(t)
    return max(w, 1) * unit, (P[:, 1].max() if len(P) else 0) * unit


def tree_mob(t, c, unit, color, width=2.0, dot=0.03, root_dot=None):
    P, E, w, root = _tf.layout(t)
    Q = P * unit + np.asarray(c, float)
    g = VGroup()
    for i, j in E:
        g.add(polyline(np.array([Q[i], Q[j]]), color, width))
    for k, q in enumerate(Q):
        r = root_dot if (root_dot and k == root) else dot
        g.add(Dot([q[0], q[1], 0], radius=r).set_fill(color, 1))
    return g


def circles_mob(t, c, r, cols, width=2.0, depth=0):
    g = VGroup()
    col = cols[depth % len(cols)]
    g.add(Circle(radius=r).set_fill(col, 0.22).set_stroke(col, width).move_to([c[0], c[1], 0]))
    k = len(t)
    if k == 1:
        g.add(circles_mob(t[0], c, r * 0.72, cols, width, depth + 1))
    elif k > 1:
        s = math.sin(math.pi / k)
        rho = r * s / (1 + s) * 0.92
        d = r - rho / 0.92
        for i, ch in enumerate(t):
            a = math.pi / 2 + 2 * math.pi * i / k
            g.add(circles_mob(ch, (c[0] + d * math.cos(a), c[1] + d * math.sin(a)), rho, cols, width, depth + 1))
    return g


class TreePlate(CoverPlate):
    pass
