"""
spin_art.py —— 自旋玻璃的超度量樹（spinart）的畫法：能量地景的分階點陣、點雲的密度底圖、能障樹；純色底、無光暈。

    band_rgb(F, cols, lo, hi, bands, bg)   連續值分 bands 階、沿 cols 漸變（NaN 是 bg）
    SpinPlate                              沿用 WignerPlate；data(name, fn)：數值結果的快取（_artcache 的 .npz，檔名帶 KEY）
    PAL 新增 OBSIDIAN、QUARTZ、CINDER、MIST

數學在 combkit/spin_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import pickle

import numpy as np

from combkit.draw.wigner_art import *  # noqa: F401,F403   （含 braid_art 以前的調色盤與畫法）
from combkit.draw.wigner_art import WignerPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_ak.PAL.update({
    "OBSIDIAN": _flat("#111318", "#E8E6E1", ["#E8E6E1", "#F2B134", "#4FB0C6", "#ED6A5A", "#9BC53D", "#C59BD8", "#5D7FD6"], False),
    "QUARTZ":   _flat("#F4F1EC", "#22252B", ["#22252B", "#C2492F", "#3A7CA5", "#E3A23A", "#5E9E6E", "#8C6BB1", "#D0758B"]),
    "CINDER":   _flat("#1C1512", "#F3E7DA", ["#F3E7DA", "#F28C28", "#E8C547", "#D1495B", "#66A5AD", "#B07BAC", "#8FB996"], False),
    "MIST":     _flat("#EEF2F3", "#1E2A33", ["#1E2A33", "#3C6E91", "#D1603D", "#55A38E", "#E2B33C", "#7D5BA6", "#A3A9AF"]),
})


def band_rgb(F, cols, lo, hi, bands, bg):
    F = np.asarray(F, float)
    bad = np.isnan(F)
    t = np.clip((np.nan_to_num(F, nan=lo) - lo) / (hi - lo), 0, 1)
    k = np.minimum((t * bands).astype(int), bands - 1)
    C = np.array([hexrgb(c) for c in cols], float)
    u = k / max(bands - 1, 1) * (len(C) - 1)
    i = np.minimum(u.astype(int), len(C) - 2)
    f = (u - i)[..., None]
    out = C[i] * (1 - f) + C[i + 1] * f
    out[bad] = hexrgb(bg)
    return out


class SpinPlate(WignerPlate):
    def data(self, name, fn):
        path = BG_DIR / f"{type(self).__name__}_{name}_{self.KEY}.pkl"
        BG_DIR.mkdir(exist_ok=True)
        if path.exists():
            with open(path, "rb") as f:
                return pickle.load(f)
        v = fn()
        with open(path, "wb") as f:
            pickle.dump(v, f)
        return v
