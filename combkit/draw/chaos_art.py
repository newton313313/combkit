"""
chaos_art.py —— 混沌與碎形的平面藝術（chaosart）：密度圖、逃逸時間圖畫成平面色階；純色底、無光暈。

    ChaosPlate                ring_art.RingPlate 的子類別（image、cache 照用）
    tone(H, gamma)            計數格 → [0, 1]：log(1 + H) 正規化後再取 gamma 次方；空格是 0
    equalize(v, mask)         直方圖等化：排名 → [0, 1]，分階時每一階面積相近（逃逸時間圖、多重碎形用）
    density_png(H, stops, path, bands, gamma, eq)   stops[0] 是底色（空格就是它），bands > 0 時分階；eq 用直方圖等化
    tinted_png(H, col, bg, path, gamma, bands)  每一欄（或每一格）自己的顏色 col，由底色往 col 依密度混
    rgb_png(rgb, path)        直接存 uint8 陣列
    curve(z, c, s, color, width)   complex 折線 → 畫面上的 VMobject（z 先置中、乘 s、移到 c）
    PAL 新增 FOREST、PAPER、ABYSS

數學在 combkit/chaos_forms.py（計算都來自 ds_maps、ds_chaos）。需要 from combkit.draw.art_kit 的環境
（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np
from PIL import Image

from combkit.draw.ring_art import *  # noqa: F401,F403
from combkit.draw.ring_art import RingPlate, colorize, _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "FOREST": _flat("#0F1D16", "#E8F0DA", ["#E8F0DA", "#9BC53D", "#3E8E41", "#F2C14E", "#5FB0B7", "#C8553D"], False),
    "PAPER":  _flat("#F2EEE4", "#22223B", ["#22223B", "#C8553D", "#2E86AB", "#F2B91C", "#4A4E69", "#9A8C98"]),
    "ABYSS":  _flat("#06141B", "#E6F1F2", ["#E6F1F2", "#4FB3BF", "#F4A259", "#E0607E", "#8D6CAB", "#253745"], False),
})


def tone(H, gamma=1.0):
    H = np.asarray(H, float)
    u = np.log1p(H)
    m = u.max()
    return (u / m) ** gamma if m > 0 else u


def equalize(v, mask=None):
    """直方圖等化：v 在 mask 裡的排名 → [0, 1]（色階分階時每一階的面積差不多）；mask 外是 0。"""
    v = np.asarray(v, float)
    mask = np.ones(v.shape, bool) if mask is None else mask
    u = np.zeros(v.shape)
    r = np.argsort(np.argsort(v[mask], kind="stable"), kind="stable")
    u[mask] = (r + 1) / max(len(r), 1)
    return u


def density_png(H, stops, path, bands=0, gamma=1.0, eq=False):
    """eq=True：非空的格子改用直方圖等化（再取 gamma 次方），稀疏與稠密的地方都分得出好幾階。"""
    H = np.asarray(H, float)
    u = equalize(H, H > 0) ** gamma if eq else tone(H, gamma)
    if bands:
        u = np.where(u > 0, np.ceil(u * bands) / bands, 0.0)
    Image.fromarray(colorize(u, stops, 0.0, 1.0)).save(path)
    return path


def tinted_png(H, col, bg, path, gamma=1.0, bands=0):
    """col：(W, 3) 每欄一色，或 (H, W, 3) 每格一色。"""
    u = tone(H, gamma)
    if bands:
        u = np.where(u > 0, np.ceil(u * bands) / bands, 0.0)
    col = np.asarray(col, float)
    if col.ndim == 2:
        col = np.broadcast_to(col[None, :, :], (*u.shape, 3))
    b = hexrgb(bg).astype(float)
    rgb = b + (col - b) * u[..., None]
    Image.fromarray(rgb.round().astype(np.uint8)).save(path)
    return path


def rgb_png(rgb, path):
    Image.fromarray(np.asarray(rgb, np.uint8)).save(path)
    return path


def curve(z, c, s, color, width=1.0, closed=False):
    z = np.asarray(z, complex)
    mid = (z.real.min() + z.real.max()) / 2 + 1j * (z.imag.min() + z.imag.max()) / 2
    w = (z - mid) * s + complex(c[0], c[1])
    m = VMobject().set_points_as_corners(np.c_[w.real, w.imag, np.zeros(len(w))])
    if closed:
        m.close_path()
    return m.set_stroke(color, width).set_fill(opacity=0)


class ChaosPlate(RingPlate):
    pass
