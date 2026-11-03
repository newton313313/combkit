"""
範例 43：Hopf 纖維的環繞數與 Steenrod 平方（Hatcher《Algebraic Topology》§4.2 E4.45、§4.B、§4.L；hatcher_at 的 A411、A419、A429）

`combkit.at_homotopy.hopf_fiber_r3(w)`：Hopf 映射 S³ → S² 在 w 點上的纖維（立體投影到 ℝ³ 的圓）；
`hopf_linking(w1, w2)` 用 Gauss 積分與投影交叉點兩種方法算兩條纖維的環繞數（= ±1，所以 Hopf 不變量 H(η) = 1、π₃(S²) = ℤ）。
`combkit.at_stable.sq_rp(n)`：H*(ℝP^∞; ℤ₂) 裡 Sq(xⁿ) 的指數表（Sq^i xⁿ = C(n,i) x^{n+i}）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex43_hatcher_hopf.py HatcherHopfExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import at_homotopy as AHt
from combkit import at_stable as ASt
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    """兩條 Hopf 纖維的環繞數是 ±1（Gauss 積分≈交叉點）；Sq(x⁵) = x⁵ + x⁶ + x⁹ + x¹⁰。"""
    lk = AHt.hopf_linking()
    assert abs(abs(lk["gauss"]) - 1) < 1e-2 and abs(lk["crossings"]) == 1
    exps = ASt.sq_rp(5)
    assert exps == [5, 6, 9, 10]
    return lk, exps


def fiber_curve(w, color, shift):
    """纖維（ℝ³ 的圓）用斜投影畫成平面曲線。"""
    pts = AHt.hopf_fiber_r3(w, N=160)
    xy = np.array([[p[0] + 0.45 * p[2], p[1] + 0.3 * p[2], 0.0] for p in pts])
    xy = xy / max(1.0, np.abs(xy).max()) * 1.6
    return VMobject().set_points_smoothly(list(xy) + [xy[0]]).set_stroke(color, 4).shift(shift)


class HatcherHopfExample(ChuScene):
    def construct(self):
        lk, exps = check()
        self.show_header("Hopf 纖維與 Steenrod 平方")
        c1 = fiber_curve(1.0 + 0j, YELLOW, LEFT * 3.4 + DOWN * 0.2)
        c2 = fiber_curve(-1.0 + 0j, TEAL, LEFT * 3.4 + DOWN * 0.2)
        lab = Tex(r"\mathrm{lk}=" + f"{lk['gauss']:+.3f}" + r"\approx" + f"{int(lk['crossings']):+d}", font_size=34).move_to(LEFT * 3.4 + DOWN * 2.4)
        sq = Tex(r"Sq(x^5)=" + "+".join(f"x^{{{e}}}" for e in exps), font_size=36).move_to(RIGHT * 3.0 + UP * 0.6)
        pi = Tex(r"\pi_3(S^2)=" + AHt.pi_tex(3, 2) + r",\quad H(\eta)=1", font_size=34).move_to(RIGHT * 3.0 + DOWN * 0.6)
        assert_in_frame(c1, c2, lab, sq, pi)
        self.play(ShowCreation(c1), ShowCreation(c2), run_time=2)
        self.play(Write(lab))
        self.say("兩條纖維套在一起一次：", "$\\pi_3(S^2)=\\mathbb{Z}$")
        self.play(Write(pi))
        self.wait(0.8)
        self.play(Write(sq))
        self.say("$Sq^i x^n=\\binom{n}{i}x^{n+i}$", "：Pascal 三角形 mod 2")
        self.wait(1.2)
