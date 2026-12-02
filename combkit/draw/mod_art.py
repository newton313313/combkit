"""
mod_art.py —— 模形式的色相圖（modart）的畫法：Poincaré 圓盤與上半平面上的相位圖（domain coloring）；純色底、無光暈。

    disk_build(f, cols, nb, step, light, bg)     回傳 build(X, Y)：圓盤座標 w → τ = i(1 + w)/(1 − w) → f(τ) 的相位圖（圓外是底色）
    half_build(f, cols, nb, step, light, bg)     上半平面（X = Re τ、Y = Im τ）的相位圖
    ModPlate                                     沿用 TilingPlate
    PAL 新增 LAPIS、OPAL、CINNABAR、IRIS

數學在 combkit/mod_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.tiling_art import *  # noqa: F401,F403   （含 pers_art 以前的調色盤與畫法）
from combkit.draw.tiling_art import TilingPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak
from combkit import mod_forms as _mf

_ak.PAL.update({
    "LAPIS":    _flat("#0D1B2E", "#E8EEF6", ["#E8EEF6", "#F2B134", "#3E8ED0", "#E2574C", "#5CC8A1", "#B48CE0", "#F7D774"], False),
    "OPAL":     _flat("#F5F2EE", "#22252C", ["#22252C", "#D1495B", "#00798C", "#EDAE49", "#30638E", "#8E7DBE", "#66A182"]),
    "CINNABAR": _flat("#1C1210", "#F4E7DC", ["#F4E7DC", "#E34A33", "#F6A04D", "#4F9FA8", "#F2D492", "#8C6BB1", "#A3C585"], False),
    "IRIS":     _flat("#F1F0F6", "#1F1C2C", ["#1F1C2C", "#6A4C93", "#1982C4", "#8AC926", "#FFCA3A", "#FF595E", "#4D908E"]),
})


def disk_build(f, cols, nb=12, step=1.0, light=0.35, bg="#000000"):
    C = [hexrgb(c) for c in cols]

    def build(X, Y):
        w = X + 1j * Y
        inside = np.abs(w) < 0.995
        tau = _mf.to_half(np.where(inside, w, 0))
        F = f(tau)
        return _mf.domain_rgb(F, C, nb, step, light, hexrgb(bg), inside)
    return build


def half_build(f, cols, nb=12, step=1.0, light=0.35, bg="#000000", ymin=0.01):
    C = [hexrgb(c) for c in cols]

    def build(X, Y):
        ok = Y > ymin
        tau = X + 1j * np.maximum(Y, ymin)
        F = f(tau)
        return _mf.domain_rgb(F, C, nb, step, light, hexrgb(bg), ok)
    return build


class ModPlate(TilingPlate):
    pass
