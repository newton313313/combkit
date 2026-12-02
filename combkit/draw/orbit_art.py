"""
orbit_art.py —— 多體舞蹈（orbitart）的畫法：純色底、無光暈。

    OrbitPlate                         沿用 AmoePlate（paths 可以帶底圖、圓、點）
    fade_items(P, col, bg, k, w0, w1)  一條軌跡切成 k 段，從淡到濃、從細到粗（舊的淡、新的濃）
    PAL 新增 ORRERY、ALMAGEST、ZODIAC、PERIGEE

數學在 combkit/orbit_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.amoe_art import *  # noqa: F401,F403   （含 amoe_art 以前的調色盤與畫法）
from combkit.draw.amoe_art import AmoePlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "ORRERY":   _flat("#10141F", "#F1E9D8", ["#F1E9D8", "#E8B04B", "#5CC8E0", "#E5606F", "#9BD46B", "#B79CED", "#F49D5A"], False),
    "ALMAGEST": _flat("#F3EDDF", "#2A231B", ["#2A231B", "#B4442F", "#2F6E8E", "#C9922A", "#4C7F4A", "#7C4F8F", "#5E7C85"]),
    "ZODIAC":   _flat("#160F24", "#EDE6F7", ["#EDE6F7", "#FFB454", "#6EE7D2", "#FF6F91", "#A3E36B", "#9AA8FF", "#FFE08A"], False),
    "PERIGEE":  _flat("#E9EFF4", "#1B2430", ["#1B2430", "#C8553D", "#28666E", "#E2A33B", "#3E6FB0", "#7D5BA6", "#4F8A5B"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)

# 1.149.0 起：雨世界區域地圖的調色盤（1.150.0 起共 20 個；RW_OUTSKIRTS 等，見 combkit/draw/rain_pal.py）也一起登記
from combkit.draw.rain_pal import RAIN, RAIN_REGIONS, region_map  # noqa: E402,F401


def fade_items(P, col, bg, k=24, w0=0.8, w1=2.6, lo=0.15):
    P = np.asarray(P, float)
    idx = np.linspace(0, len(P) - 1, k + 1).round().astype(int)
    out = []
    for i in range(k):
        u = (i + 1) / k
        out.append((P[idx[i]:idx[i + 1] + 1], lerp_hex(bg, col, lo + (1 - lo) * u), w0 + (w1 - w0) * u))
    return out


class OrbitPlate(AmoePlate):
    pass
