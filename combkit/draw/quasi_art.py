"""
quasi_art.py —— 準晶與非週期鋪磚（quasiart）的畫法：純色底、無光暈。

    band_rgb_cyclic(F, cols, nb, lo, hi)   F 依值分成 nb 個色帶（循環用色），給波干涉與繞射用
    QuasiPlate                              沿用 IsingPlate
    PAL 新增 GILT、PEACOCK、ALABASTER、TERRAZZO

數學在 combkit/quasi_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.ising_art import *  # noqa: F401,F403   （含 ising_art 以前的調色盤與畫法）
from combkit.draw.ising_art import IsingPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "GILT":      _flat("#14110B", "#F4EDDD", ["#F4EDDD", "#E9B44C", "#9B2915", "#50A2A7", "#E4D6A7", "#1C4B5A", "#C86B3C"], False),
    "PEACOCK":   _flat("#071A1F", "#E6F2EF", ["#E6F2EF", "#00A6A6", "#EFCA08", "#F49F0A", "#0D5C63", "#BC4B51", "#8CB369"], False),
    "ALABASTER": _flat("#F5F2EC", "#272522", ["#272522", "#B5443B", "#2F6690", "#D9A441", "#3A7D44", "#6E4C9E", "#C76D3A"]),
    "TERRAZZO":  _flat("#F2EDE5", "#2E2A27", ["#2E2A27", "#C65D3B", "#3E7CB1", "#E1A73A", "#5A8F5C", "#A0527D", "#7FA7B5"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def band_rgb_cyclic(F, cols, nb, lo, hi):
    t = np.clip((np.asarray(F, float) - lo) / (hi - lo), 0, 1 - 1e-9)
    idx = np.floor(t * nb).astype(int)
    C = np.array([hexrgb(c) for c in cols], float)
    return C[idx % len(C)]


class QuasiPlate(IsingPlate):
    pass
