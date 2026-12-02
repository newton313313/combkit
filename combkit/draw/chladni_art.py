"""
chladni_art.py —— 對稱的節線（chladniart）的畫法：Chladni 板上的沙（節線附近的亮度 ∝ exp(−(F/σ)²)）、三角格上的模態內插；
純色底、無光暈。

    sand_rgb(F, plate, sand, sigma, bg)   網格函數 → RGB：|F|/max|F| 越小越接近沙的顏色；NaN（板外）是底色
    lattice_field(xy, v, X, Y, inside)    三角格上的值 v（座標 xy）線性內插到像素 (X, Y)；inside 以外是 NaN
    ChladniPlate                          沿用 TreePlate
    PAL 新增 VIOLIN、ROSIN、MAPLE、HORN

數學在 combkit/chladni_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.tree_art import *  # noqa: F401,F403   （含 cover_art 以前的調色盤與畫法）
from combkit.draw.tree_art import TreePlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "VIOLIN": _flat("#1A1210", "#F2E6D8", ["#F2E6D8", "#B5632E", "#E8C27A", "#6E8B74", "#C9503C", "#9C7FB0", "#5B8DB8"], False),
    "ROSIN":  _flat("#F4EEE2", "#2A231C", ["#2A231C", "#A84C2C", "#3D6E8C", "#C99A3B", "#5E7F52", "#8B5E96", "#C87A5A"]),
    "MAPLE":  _flat("#121A22", "#E9EEF2", ["#E9EEF2", "#E2A04A", "#5FB4C9", "#E86A58", "#A7C96B", "#C7A1E0", "#F0D58A"], False),
    "HORN":   _flat("#EFECE6", "#1F2329", ["#1F2329", "#2F6690", "#C2523C", "#3A8F6E", "#D19A2E", "#7254A3", "#9AA3AD"]),
})


def sand_rgb(F, plate, sand, sigma, bg):
    F = np.asarray(F, float)
    bad = np.isnan(F)
    A = np.abs(np.nan_to_num(F)) / np.nanmax(np.abs(F))
    t = np.exp(-(A / sigma) ** 2)[..., None]
    out = hexrgb(plate) * (1 - t) + hexrgb(sand) * t
    out[bad] = hexrgb(bg)
    return out


def lattice_field(xy, v, X, Y, inside):
    from scipy.interpolate import LinearNDInterpolator
    f = LinearNDInterpolator(xy, v, fill_value=0.0)
    F = f(X, Y)
    F[~inside] = np.nan
    return F


class ChladniPlate(TreePlate):
    pass
