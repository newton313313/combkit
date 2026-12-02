"""
wigner_art.py —— 角動量的織錦（wignerart）的畫法：有號的係數地圖（分階的雙色）、山脊線（後面的被前面的蓋住）；純色底、無光暈。

    signed_rgb(M, scale, L, gamma, neg, pos, mid, bg)
                                     有號的陣列 → RGB：|M|/scale 取 gamma 次方後分 L 階，負的往 neg、正的往 pos，0 附近是 mid；
                                     NaN（不允許的格子）是 bg
    WignerPlate                      沿用 BraidPlate；signed(fr, name, M, …)：用 cells 畫一張有號的地圖
    PAL 新增 VELVET、IVORY、ENAMEL、PORCELAIN

數學在 combkit/wigner_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.braid_art import *  # noqa: F401,F403   （含 sand_art 以前的調色盤與畫法）
from combkit.draw.braid_art import BraidPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "VELVET":    _flat("#1E1424", "#F1E6EE", ["#F1E6EE", "#F2A541", "#5FB7B2", "#E4572E", "#B39CD0", "#F7D488", "#76B041"], False),
    "IVORY":     _flat("#F6F1E7", "#27221F", ["#27221F", "#B5446E", "#2A7F8E", "#D98E04", "#5B6C8F", "#8A9A5B", "#C25B3F"]),
    "ENAMEL":    _flat("#0F2A2E", "#EAF2EF", ["#EAF2EF", "#F4A259", "#7BD3EA", "#F25F5C", "#C3E88D", "#FFE066", "#B48EAD"], False),
    "PORCELAIN": _flat("#F2F5F8", "#1B2A3A", ["#1B2A3A", "#2E5EAA", "#C8553D", "#2A9D8F", "#E9C46A", "#6D597A", "#8AB17D"]),
})


def signed_rgb(M, scale, L, gamma, neg, pos, mid, bg):
    M = np.asarray(M, float)
    bad = np.isnan(M)
    u = np.clip(np.abs(np.nan_to_num(M)) / scale, 0, 1) ** gamma
    k = np.ceil(u * L - 1e-12).astype(int)
    k = np.clip(k, 0, L)
    t = (k / L)[..., None]
    lo, hi, md = hexrgb(neg), hexrgb(pos), hexrgb(mid)
    out = np.where((M < 0)[..., None], md + (lo - md) * t, md + (hi - md) * t)
    out[bad] = hexrgb(bg)
    return out


class WignerPlate(BraidPlate):
    def signed(self, fr, name, M, scale, neg, pos, L=8, gamma=0.5, gap=0.0, mid=None):
        bg = self.P["bg"][0]
        mid = mid or lerp_hex(bg, self.P["ink"], 0.08)
        self.cells(fr, name, signed_rgb(M, scale, L, gamma, neg, pos, mid, bg), gap)
