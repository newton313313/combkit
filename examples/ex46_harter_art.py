"""
範例 46：Harter 演示庫 → 萬花筒（harterart《對稱的萬花筒》的做法，兩幕）

`combkit.harter_demos` 算數字（兩態拍頻的 P₁(t)、P₂(t)；C3v 乘法表），
`combkit.draw.harter_art` 把它們畫成 D6 花窗與 C3 環狀色塊：`body, motion = HA.DRAW[kind](piece, ch)`。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex46_harter_art.py HarterArtExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np  # noqa: E402

from manimlib import *  # noqa: E402,F403

from combkit.draw import harter_art as HA  # noqa: E402
from combkit.harter_demos import ch1, ch3, core  # noqa: E402,F401


def pieces():
    """兩幕資料；演示自己的核對要全過。P₁ + P₂ = 1、乘法表 6×6。"""
    d1 = core.REGISTRY["ch1.schrodinger_two_state_beat"]()
    P1 = np.asarray(d1.values["P₁(t)"], float)
    P2 = np.asarray(d1.values["P₂(t)"], float)
    d3 = core.REGISTRY["ch3.c3v_multiplication_table"]()
    T = next(v for k, v in d3.values.items() if k.startswith("乘法表"))
    names = list(T[0])
    M = np.array([[names.index(x) for x in r] for r in T])
    assert d1.ok and d3.ok and np.allclose(P1 + P2, 1) and M.shape == (6, 6)
    return [dict(ch=1, kind="rosette", ys=[P1, P2], n=6, mirror=True),
            dict(ch=3, kind="mosaic", M=M, layout="ring", n=3, cat=True)]


class HarterArtExample(Scene):
    def construct(self):
        for p in pieces():
            bg = HA.AK.background(HA.CH_PAL[p["ch"]])
            self.add(bg)
            body, motion = HA.DRAW[p["kind"]](p, p["ch"])
            self.play(HA.intro_anim(body, p["kind"]))
            self.play(motion())
            self.play(FadeOut(body, scale=0.85), run_time=0.7)
            self.remove(bg)
