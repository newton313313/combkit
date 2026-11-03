"""
範例 61：Möbius 帶不可定向，用 Stokes 看出來（tu_manifolds 的 T2308）

`combkit.tu_ch6`：mobius_edge_winding() 算帶子唯一一條邊界沿 τ₀ 的積分。
τ₀ 在帶子附近是閉形式，帶子可定向的話，Stokes 給 ∮τ₀ = ±∫dτ₀ = 0；但實際積分是 4π。
先算、assert，再畫：帶子用 `combkit.draw.tdraw.mobius_wire`，邊界用 `projected_curve`。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex61_tu_mobius_stokes.py TuMobiusStokesExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install -e 就不需要）

import numpy as np
from manimlib import *

from combkit import tu_ch5 as TF
from combkit import tu_ch6 as TI
from combkit.draw import tdraw as TD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    assert TF.d(TF.tau0, TF.XY) == {}
    v = TI.mobius_edge_winding()
    assert abs(v - 4 * math.pi) < 1e-6
    return v


class TuMobiusStokesExample(ChuScene):
    def construct(self):
        v = check()
        self.show_header("範例 61  Möbius 帶不可定向")
        view = TD.View3D(theta=-60, phi=65, scale=1.7, center=np.array([-3.2, -0.3, 0]))
        band = TD.mobius_wire(view, 0.5)
        pts = [TI.mobius(t, 0.5) for t in np.linspace(0, 4 * math.pi, 241)]
        edge = TD.projected_curve(pts, view, color=TD.COLORS["form"], width=4)
        e1 = Tex(r"d\tau_0=0", font_size=34).move_to(RIGHT * 3.0 + UP * 1.7)
        e2 = Tex(r"\text{orientable}\Rightarrow\oint_{\partial M}\tau_0=\pm\int_Md\tau_0=0", font_size=30).move_to(RIGHT * 3.0 + UP * 0.8)
        e3 = Tex(rf"\oint_{{\partial M}}\tau_0={v:.4f}=4\pi\ne0", font_size=34).set_color(TD.COLORS["form"]).move_to(RIGHT * 3.0 + DOWN * 0.3)
        assert_in_frame(band, edge, e1, e2, e3)
        self.say("帶子只有一條邊界，繞 ", "$z$", " 軸兩圈才閉合")
        self.play(FadeIn(band), FadeIn(e1), run_time=1.0)
        self.play(ShowCreation(edge), run_time=3.0)
        self.play(FadeIn(e2), run_time=1.0)
        self.say("可定向的話積分要是 0，實際卻是 ", "$4\\pi$")
        self.play(Write(e3), run_time=1.2)
        self.wait(1.5)
