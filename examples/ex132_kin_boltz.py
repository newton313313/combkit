"""
範例 132：H 只降不升，以及 Kac 環的回歸（Tong《Kinetic Theory》第 2 章；tong_kinetic K201–K207）

`combkit.kin_boltz`（純 Python）。先算、assert，再畫：
    Broadwell 四速度模型 a − b = 0.8 e^{−2kt}：H = 2a ln a + 2b ln b = −0.6502 → −1.3745（t = 1）→ −2 ln 2 = −1.3863；
    Kac 環 N = 500、50 個記號（μ = 0.1）：Δ(10) = 0.136，分子混沌預言 (1 − 2μ)^10 = 0.1074；Δ(500) = 1（回歸）。
`combkit.draw.kin_draw2`：broadwell_cross／broadwell_update（四方向箭頭）、kac_ring_mob／kac_recolor（40 顆球、6 個記號）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex132_kin_boltz.py KinBoltzExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import kin_boltz as B
from combkit.draw import kin_draw2 as K2
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    a, b = B.broadwell_exact(0.9, np.array([0.0, 1.0]))
    H = B.H_broadwell(a, b)
    assert f"{H[0]:.4f}" == "-0.6502" and f"{H[1]:.4f}" == "-1.3745"
    D, _ = B.kac_ring(500, 50, 500, seed=0)
    assert f"{D[10]:.3f}" == "0.136" and f"{B.kac_stosszahl(0.1, 10):.4f}" == "0.1074" and abs(D[500] - 1) < 1e-15
    D40, marks = B.kac_ring(40, 6, 40, seed=1)
    assert abs(D40[40] - 1) < 1e-15
    return marks


def kac_colors(marks, steps, N=40):
    mk = np.zeros(N, bool)
    mk[marks] = True
    c = np.ones(N, int)
    out = [c.copy()]
    for _ in range(steps):
        c = np.roll(np.where(mk, -c, c), 1)
        out.append(c.copy())
    return out


class KinBoltzExample(ChuScene):
    def construct(self):
        marks = check()
        self.show_header("Broadwell 的 H 與 Kac 環")
        o = 3.3 * LEFT + 0.3 * UP
        bw = K2.broadwell_cross(o, 0.9, 0.1, 1.6)
        self.add(bw)
        Hlab = Tex(r"H=-0.6502", font_size=34).next_to(bw, DOWN, buff=0.6)
        self.add(Hlab)
        self.say("Broadwell：", "$a-b=0.8e^{-2kt}$")
        self.play(UpdateFromAlphaFunc(bw, lambda m, al: K2.broadwell_update(m, o, *B.broadwell_exact(0.9, al), 1.6)),
                  run_time=3.0)
        self.play(Transform(Hlab, Tex(r"H=-1.3745\ (t=1)", font_size=34).move_to(Hlab)))
        ring = K2.kac_ring_mob(np.ones(40), marks, radius=1.8, origin=3.3 * RIGHT + 0.3 * UP)
        assert_in_frame(ring, bw)
        self.play(FadeIn(ring))
        self.say("Kac 環：40 步後回到全白")
        for cols in kac_colors(marks, 40)[1:]:
            K2.kac_recolor(ring, cols)
            self.wait(1 / 15)
        self.wait(1.0)
