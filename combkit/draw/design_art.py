"""
design_art.py —— 有限幾何與組合設計（designart）的畫法：純色底、無光暈。

    circle_points(n, c, r, start)   圓周上等分的 n 個點（順時針，第 0 點在 start 角）
    arc3(p, q, r, m)                通過三點的圓弧（由 p 經 q 到 r）；三點共線時是線段
    DesignPlate                     沿用 GroupPlate；新增 tri（半透明三角形）
    PAL 新增 PRIMER、BLUEPRINT、SORBET、NAVY

數學在 combkit/design_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import math

import numpy as np

from combkit.draw.group_art import *  # noqa: F401,F403   （含 group_art 以前的調色盤與畫法）
from combkit.draw.group_art import GroupPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "PRIMER":    _flat("#F7F3EA", "#1B1B1E", ["#1B1B1E", "#D62828", "#1D3557", "#F4A300", "#2A9D8F", "#7B2CBF", "#E76F51"]),
    "BLUEPRINT": _flat("#0E2A47", "#E8F1F8", ["#E8F1F8", "#FFD166", "#7FDBFF", "#FF7F50", "#B8F2E6", "#C3B1E1", "#F7A1C4"], False),
    "SORBET":    _flat("#FFF7F0", "#2D2A32", ["#2D2A32", "#EF476F", "#118AB2", "#FFB703", "#06A77D", "#8338EC", "#FB8500"]),
    "NAVY":      _flat("#101828", "#F0EDE6", ["#F0EDE6", "#F94144", "#43AA8B", "#F9C74F", "#577590", "#F8961E", "#90BE6D"], False),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def circle_points(n, c, r, start=math.pi / 2):
    a = start - 2 * math.pi * np.arange(n) / n
    return np.c_[c[0] + r * np.cos(a), c[1] + r * np.sin(a)]


def arc3(p, q, r, m=48):
    p, q, r = (np.asarray(x, float) for x in (p, q, r))
    d = 2 * (p[0] * (q[1] - r[1]) + q[0] * (r[1] - p[1]) + r[0] * (p[1] - q[1]))
    if abs(d) < 1e-9:
        return np.array([p, q, r])
    ux = ((p @ p) * (q[1] - r[1]) + (q @ q) * (r[1] - p[1]) + (r @ r) * (p[1] - q[1])) / d
    uy = ((p @ p) * (r[0] - q[0]) + (q @ q) * (p[0] - r[0]) + (r @ r) * (q[0] - p[0])) / d
    c = np.array([ux, uy])
    R = np.linalg.norm(p - c)
    a0, a1, a2 = (math.atan2(*(x - c)[::-1]) for x in (p, q, r))

    def between(a, b, x):           # x 在由 a 逆時針到 b 的弧上？
        return (x - a) % (2 * math.pi) < (b - a) % (2 * math.pi)
    if between(a0, a2, a1):
        t = a0 + np.linspace(0, (a2 - a0) % (2 * math.pi), m)
    else:
        t = a0 - np.linspace(0, (a0 - a2) % (2 * math.pi), m)
    return np.c_[c[0] + R * np.cos(t), c[1] + R * np.sin(t)]


class DesignPlate(GroupPlate):
    def tri(self, P, color, opacity=0.3, stroke=None, width=1.2):
        poly = Polygon(*[[x, y, 0] for x, y in P]).set_fill(color, opacity)
        if stroke:
            poly.set_stroke(stroke, width, 0.9)
        else:
            poly.set_stroke(width=0)
        self.add(poly)
