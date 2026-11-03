"""
範例 42：曲面上的杯積矩陣（Hatcher《Algebraic Topology》§3.2 E3.7–E3.8；hatcher_at 的 A305、A313）

`combkit.at_cohomology.surface_cup_matrix(g)`：可定向虧格 g 曲面 M_g 上 H¹ 的杯積配對 ⟨x⌣y,[M]⟩（基 α₁,β₁,…）——
由單純模型上的杯積直接算出，是 g 個 2×2 斜對稱塊 (0 1; −1 0)；「兩條迴圈相交一次 ⟺ 杯積不為 0」。
`nonorientable_cup_matrix(g)`：不可定向 N_g 在 ℤ₂ 係數下是單位矩陣（α_i⌣α_i ≠ 0）。`form_invariants` 給行列式、奇偶、簽名。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex42_hatcher_cup.py HatcherCupExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import at_cohomology as AC
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene
from combkit.draw.styles import zh


def check():
    """M_2 的杯積矩陣是兩個斜對稱塊、行列式 1；N_2 的 ℤ₂ 杯積矩陣是單位矩陣。"""
    m = np.array(AC.surface_cup_matrix(2), dtype=int)
    block = np.array([[0, 1], [-1, 0]])
    assert (m[:2, :2] == block).all() and (m[2:, 2:] == block).all() and not m[:2, 2:].any()
    assert (m == -m.T).all() and round(np.linalg.det(m)) == 1
    n = np.array(AC.nonorientable_cup_matrix(2), dtype=int)
    assert (n % 2 == np.eye(2, dtype=int)).all()
    return m, n


def mat_tex(M, names) -> str:
    rows = [" & ".join(str(int(v)) for v in r) for r in M]
    return r"\begin{array}{c|" + "c" * len(names) + "}" + r"\smile & " + " & ".join(names) + r"\\ \hline " + \
        r"\\ ".join(f"{nm} & {r}" for nm, r in zip(names, rows)) + r"\end{array}"


class HatcherCupExample(ChuScene):
    def construct(self):
        m, n = check()
        self.show_header("曲面上的杯積矩陣")
        left = Tex(mat_tex(m, [r"\alpha_1", r"\beta_1", r"\alpha_2", r"\beta_2"]), font_size=32).move_to(LEFT * 3.0 + UP * 0.6)
        right = Tex(mat_tex(n, [r"\alpha_1", r"\alpha_2"]), font_size=32).move_to(RIGHT * 3.3 + UP * 0.6)
        lab_l = VGroup(zh("可定向", font_size=26), Tex("M_2", font_size=30), zh("，整數係數", font_size=26)).arrange(RIGHT, buff=0.1).next_to(left, DOWN, buff=0.4)
        lab_r = VGroup(zh("不可定向", font_size=26), Tex("N_2", font_size=30), zh("，係數", font_size=26), Tex(r"\mathbb{Z}_2", font_size=30)).arrange(RIGHT, buff=0.1).next_to(right, DOWN, buff=0.4)
        assert_in_frame(left, right, lab_l, lab_r)
        self.play(Write(left), FadeIn(lab_l))
        self.say("$\\alpha_i\\smile\\beta_i=\\gamma=-\\beta_i\\smile\\alpha_i$", "：兩條迴圈相交一次")
        self.wait(1.0)
        self.play(Write(right), FadeIn(lab_r))
        self.say("$N_g$", " 上每條 ", "$\\alpha_i$", " 自己就碰到自己：", "$\\alpha_i^2\\neq0$")
        self.wait(1.2)
