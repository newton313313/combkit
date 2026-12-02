"""
neuro_art.py —— 神經的節拍（neuroart）的畫法：放電條碼、膜電位色條、相平面的方向色帶、像素數字；純色底、無光暈。

    direction_bands(f, X, Y, k, sx, sy)   向量場 f 在格點上的方向角（先把兩個分量各除以 sx、sy）分成 k 階 → 0…k−1
    strip_rgb(F, cols, lo, hi, bands)     一列一列的連續值（例如 V(t)）分階上色（cycle_art.band_field 的別名）
    hist_bands(P, box, shape, levels)     點雲 → 計數格 → log 後依 levels 分階（−1 是空格）
    pixel_digit(plate, s, c, size, on, off, gap)   ±1 的 81 格畫成 9×9 的小方塊
    PAL 新增 NEURON、SYNAPSE、AXON

數學在 combkit/neuro_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.lobe_art import *  # noqa: F401,F403   （含 cycle_art、geo_art、perm_art、chaos_art、ring_art、catalan_art 的調色盤與畫法）
from combkit.draw.lobe_art import LobePlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "NEURON":  _flat("#0B1020", "#E8ECF4", ["#E8ECF4", "#FFD23F", "#EE4266", "#3BCEAC", "#540D6E", "#5DA9E9", "#F7A072"], False),
    "SYNAPSE": _flat("#F3EEE7", "#1E1B2E", ["#1E1B2E", "#E63946", "#457B9D", "#F4A261", "#2A9D8F", "#A8DADC", "#8E7DBE"]),
    "AXON":    _flat("#16241F", "#EDF2E9", ["#EDF2E9", "#B5E48C", "#F28F3B", "#52B69A", "#C8553D", "#D9ED92", "#76C893"], False),
})


def direction_bands(f, X, Y, k=8, sx=1.0, sy=1.0):
    U, V = f(X, Y)
    a = np.arctan2(np.asarray(V) / sy, np.asarray(U) / sx)
    return (np.floor((a + np.pi) / (2 * np.pi) * k).astype(int)) % k


def strip_rgb(F, cols, lo, hi, bands=0):
    return band_field(F, cols, lo, hi, bands)


def hist_bands(P, box, shape, levels):
    (x0, x1), (y0, y1) = box
    Hh, Ww = shape
    P = np.asarray(P, float)
    i = ((P[:, 0] - x0) / (x1 - x0) * Ww).astype(np.int64)
    j = ((y1 - P[:, 1]) / (y1 - y0) * Hh).astype(np.int64)
    ok = (i >= 0) & (i < Ww) & (j >= 0) & (j < Hh)
    C = np.bincount(j[ok] * Ww + i[ok], minlength=Ww * Hh).reshape(Hh, Ww).astype(float)
    u = np.log1p(C)
    u = u / u.max() if u.max() > 0 else u
    out = np.searchsorted(np.asarray(levels, float), u)
    return np.where(C > 0, out, -1)


def pixel_digit(plate, s, c, size, on, off, gap=0.12):
    s = np.asarray(s).reshape(9, 9)
    cell = size / 9
    g = VGroup()
    for r in range(9):
        for q in range(9):
            x = c[0] - size / 2 + (q + 0.5) * cell
            y = c[1] + size / 2 - (r + 0.5) * cell
            sq = Square(side_length=cell * (1 - gap)).move_to([x, y, 0])
            g.add(sq.set_fill(on if s[r, q] > 0 else off, 1).set_stroke(width=0))
    plate.add(g)
    return g


class NeuroPlate(LobePlate):
    pass
