"""
範例 87：外冪的配對＝有向面積（tu_dg 的 G1906，Tu《Differential Geometry》§19.6）

`combkit.dg_core`：pair_det 算 ⟨α¹∧α², v₁∧v₂⟩ = det[αⁱ(vⱼ)]（Prop 19.12，沒有 k! 因子），
form_image 把 v 送到 (α¹(v), α²(v))，wedge_coords 給 Cauchy–Binet 的另一種算法。
α¹=(1,0,1)、α²=(0,2,−1)、v₁=(1,1,0)、v₂=(0,1,2)：像是 (1,2)、(2,0)，有向面積 −4（定向反轉，紫色）。
`combkit.draw.artkit`（第 4 章的美術底層）：背景、標題卡、TensorGrid、WedgePara、panel、glow。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex87_dg_wedge_pairing.py DgWedgePairingExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install -e 就不需要）

import numpy as np
from manimlib import *

from combkit import dg_core as DG
from combkit.draw import artkit as AK
from combkit.draw.fulton_draw import assert_in_frame

ALPHAS = [np.array([1.0, 0, 1]), np.array([0.0, 2, -1])]
VS = [np.array([1.0, 1, 0]), np.array([0.0, 1, 2])]


def check():
    M = np.array([[a @ v for v in VS] for a in ALPHAS])
    assert np.allclose(M, [[1, 2], [2, 0]]) and DG.near(DG.pair_det(ALPHAS, VS), -4)
    imgs = [DG.form_image(ALPHAS, v) for v in VS]
    assert np.allclose(imgs, [[1, 2], [2, 0]])
    assert DG.near(DG.wedge_coords(*ALPHAS) @ DG.wedge_coords(*VS), -4)            # Cauchy–Binet
    return M, imgs


class DgWedgePairingExample(AK.ArtScene):
    def construct(self):
        AK.begin(self, "ex87", "19.6", "外冪的對偶配對", "A Nondegenerate Pairing of Λ<sup>k</sup>(V<sup>∨</sup>) with Λ<sup>k</sup>V",
                 "p. 170–172", hold=1.0)
        M, imgs = check()
        grid = AK.TensorGrid(M, center=(-3.6, 0.6, 0), cell=0.8)
        lab = Tex(r"[\alpha^i(v_j)]").set_color(AK.ART["ink"]).next_to(grid, UP, buff=0.3)
        para = AK.WedgePara(imgs[0], imgs[1], origin=(1.2, -1.6, 0), scale=1.3)
        axes = VGroup(Line((0.6, -1.6, 0), (4.6, -1.6, 0)), Line((1.2, -2.2, 0), (1.2, 1.6, 0))).set_stroke(AK.ART["muted"], 1.5)
        val = Tex(r"\langle\alpha^1\wedge\alpha^2,v_1\wedge v_2\rangle=\det=-4").scale(0.8).set_color(AK.ART["iris"])
        val.move_to((2.6, 2.4, 0))
        box = AK.panel(val, AK.ART["iris"])
        assert_in_frame(VGroup(grid, lab, para, axes, val, box))
        self.play(FadeIn(grid, scale=1.2), Write(lab), run_time=1.2)
        self.play(ShowCreation(axes), FadeIn(para), run_time=1.4)
        self.say("像的有向面積是負的：定向反轉", wait=1.0)
        self.play(FadeIn(box), Write(val), run_time=1.2)
        self.say("配對＝", "$\\det[\\alpha^i(v_j)]$", "，沒有 ", "$k!$", " 因子", wait=2.0)
        self.clear_stage()
        self.wait(0.5)
