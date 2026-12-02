"""
amoe_art.py —— 變形蟲與熱帶曲線（amoeart）的畫法：純色底、無光暈。

    AmoePlate                       沿用 AutomaPlate（paths 可以帶底圖 base）
    density_rgb(cnt, stops, gamma)  取樣點的計數 → 色階（直方圖等化；空格是第一個色）
    trop_items(curve, col, width, R) 熱帶曲線 (頂點, 線段, 射線) → paths 的折線；col(權重, 方向) 給顏色，射線畫到長度 R
    PAL 新增 MEMBRANE、AGAR、SPORE、PETRI

數學在 combkit/amoe_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.automa_art import *  # noqa: F401,F403   （含 automa_art 以前的調色盤與畫法）
from combkit.draw.automa_art import AutomaPlate
from combkit.draw.chaos_art import equalize, tone
from combkit.draw.ring_art import _flat, colorize
from combkit.draw import art_kit as _ak

_NEW = {
    "MEMBRANE": _flat("#0B1F24", "#E4F1EE", ["#E4F1EE", "#7FD6C2", "#F6B26B", "#E86A92", "#B4A7F5", "#F9E07F", "#5FB4E8"], False),
    "AGAR":     _flat("#F4EFE2", "#262118", ["#262118", "#C0504D", "#3B7EA1", "#D9A441", "#5B8C51", "#8D5A97", "#C77D4A"]),
    "SPORE":    _flat("#1A1026", "#EFE7F7", ["#EFE7F7", "#FF9F6E", "#7EE0C3", "#F2C14E", "#E55381", "#8FB8FF", "#C3F584"], False),
    "PETRI":    _flat("#EAF1F2", "#1D2830", ["#1D2830", "#D1495B", "#00798C", "#EDAE49", "#30638E", "#7A5C99", "#66A182"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def density_rgb(cnt, stops, gamma=1.0, eq=True):
    cnt = np.asarray(cnt, float)
    u = equalize(cnt, cnt > 0) ** gamma if eq else tone(cnt, gamma)
    return colorize(u, stops, 0.0, 1.0)


def trop_items(curve, col, width=2.4, R=80.0):
    V, segs, rays = curve
    items = []
    for p, q, w, e in segs:
        d = np.array(q) - np.array(p)
        items.append((np.array([p, q]), col(w, d), width * (1 + 0.5 * (w - 1))))
    for p, n, w, e in rays:
        d = np.array(n, float)
        q = np.array(p) + R * d / np.linalg.norm(d)
        items.append((np.array([p, q]), col(w, d), width * (1 + 0.5 * (w - 1))))
    return items


class AmoePlate(AutomaPlate):
    pass
