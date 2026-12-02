"""
lobe_art.py —— 切削穩定葉（lobeart）的畫法：(Ω, w) 平面的分階點陣（等高線版畫）＋向量細線；純色底、無光暈。

    smooth_bands(F, shape, levels)   粗格點的連續值先用三次樣條放大到 shape，再依 levels 分階（回傳整數階 0…len(levels)）
    nearest_up(K, shape)             整數格（類別）用最近格點放大
    soft_up(K, shape, classes)       整數格放大、邊界平滑：每個類別的指示函數各自三次樣條放大，取最大的那一類
    stack_rgb(idx, cols, bg)         階 → 顏色（−1 是底色；cycle_art.region_rgb 的別名）
    ridge_poly(x, y, base)           一條稜線 y(x) 與底線 base 圍成的多邊形頂點（給 Polygon，蓋住後面的稜線）
    PAL 新增 STEEL、OCHRE、SLATEBLUE

數學在 combkit/lobe_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.cycle_art import *  # noqa: F401,F403   （含 geo_art、perm_art、chaos_art、ring_art、catalan_art 的調色盤與畫法）
from combkit.draw.cycle_art import CyclePlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "STEEL":     _flat("#1C2229", "#E9ECEF", ["#E9ECEF", "#F28C28", "#5FA8D3", "#D64545", "#9BC1BC", "#F4D35E", "#7D6B91"], False),
    "OCHRE":     _flat("#F1E4C3", "#2B2118", ["#2B2118", "#C1666B", "#D4A017", "#48A9A6", "#4B3F72", "#E4DFDA", "#7A9E7E"]),
    "SLATEBLUE": _flat("#202542", "#F2EFEA", ["#F2EFEA", "#FFB627", "#FF7F51", "#62B6CB", "#A5D6A7", "#CE6A85", "#BEE9E8"], False),
})


def smooth_bands(F, shape, levels, order=3):
    G = smooth_up(F, shape, order)
    return np.searchsorted(np.asarray(levels, float), G)


def nearest_up(K, shape):
    K = np.asarray(K)
    i = np.minimum((np.arange(shape[0]) + 0.5) / shape[0] * K.shape[0], K.shape[0] - 1).astype(int)
    j = np.minimum((np.arange(shape[1]) + 0.5) / shape[1] * K.shape[1], K.shape[1] - 1).astype(int)
    return K[i][:, j]


def soft_up(K, shape, classes=None):
    K = np.asarray(K)
    classes = np.unique(K) if classes is None else np.asarray(classes)
    best = np.full(shape, -np.inf)
    out = np.zeros(shape, K.dtype)
    for c in classes:
        g = smooth_up((K == c).astype(float), shape)
        m = g > best
        best[m], out[m] = g[m], c
    return out


def stack_rgb(idx, cols, bg):
    return region_rgb(idx, cols, bg)


def ridge_poly(x, y, base):
    x, y = np.asarray(x, float), np.asarray(y, float)
    return np.vstack([np.c_[x, y], [[x[-1], base], [x[0], base]]])


class LobePlate(CyclePlate):
    pass
