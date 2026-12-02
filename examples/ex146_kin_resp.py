"""
範例 146：結果不能比原因早（Tong《Kinetic Theory》第 4 章 Linear Response；tong_kinetic K401–K409）

`combkit.kin_resp`（純 Python）。先算、assert，再畫：
    阻尼振子 χ(ω) = 1/(ω0² - ω² - iγω)，ω0 = 1、γ = 0.5（Tong 的圖 11、12）：極點 ±0.9682 - 0.25i 都在下半平面；
    Re χ 最大 4/3、最小 -0.8，Im χ 峰 2.032；Kramers–Kronig：只用 Im χ 的主值積分算出 Re χ(0.3) = 1.0698。
`combkit.draw.kin_draw5`：complex_plane／pole_mark／contour（因果 ⇔ 上半平面解析）、chi_panels（Re χ、Im χ 雙面板）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex146_kin_resp.py KinRespExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import kin_resp as RS
from combkit.draw import kin_draw5 as K5
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    p1, p2 = RS.poles()
    assert f"{p1.real:.4f}" == "0.9682" and abs(p1.imag + 0.25) < 1e-15
    E = RS.osc_extrema()
    assert abs(E["re_max"] - 4 / 3) < 1e-9 and abs(E["re_min"] + 0.8) < 1e-9 and f"{E['im_max']:.3f}" == "2.032"
    assert f"{RS.kk_re_from_im(0.3):.4f}" == "1.0698"


class KinRespExample(ChuScene):
    def construct(self):
        check()
        self.show_header("因果 ⇔ 上半平面沒有極點")
        ax, plane = K5.complex_plane(x_range=(-2, 2, 1), y_range=(-1.5, 1.5, 0.5), width=4.0, height=3.0)
        plane.move_to(4.0 * LEFT + 0.2 * DOWN)
        pl = VGroup(*[K5.pole_mark(ax, p) for p in RS.poles()])
        ct = K5.contour(ax, 1.3, upper=True)
        ws = np.linspace(-3, 3, 400)
        x = RS.chi_osc(ws)
        a1, a2, panels = K5.chi_panels(2.4 * RIGHT + 0.2 * DOWN, (-3, 3, 1), x.real, x.imag, ws, width=5.4, height=2.0)
        dots = VGroup(*[Dot(a1.c2p(w, RS.kk_re_from_im(w)), radius=0.05).set_fill(WHITE, 1) for w in np.linspace(-2.7, 2.7, 13)])
        assert_in_frame(plane, pl, ct, panels, dots)
        self.play(FadeIn(plane), FadeIn(pl))
        self.say("極點都在下半平面")
        self.play(ShowCreation(ct), run_time=1.5)
        self.play(FadeIn(panels), run_time=1.5)
        self.say("只用 ", "$\\mathrm{Im}\\,\\chi$", " 就算出 ", "$\\mathrm{Re}\\,\\chi$", "（白點）")
        self.play(LaggedStartMap(FadeIn, dots, lag_ratio=0.1), run_time=2.0)
        self.wait(1.0)
