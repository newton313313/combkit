"""
範例 57：矩陣指數的部分和以直角螺旋收進單位圓（tu_manifolds 的 T1504）

`combkit.tu_ch4`：exp_rotation_spiral(t, m) 給 e^{tJ} 第一行的部分和 (c_m, s_m)。J² = −I，所以每一項比前一項轉 90°、
長度是 t^k/k!；折線的終點趨近單位圓上的 (cos t, sin t)。
先算、assert，再畫：折線用 `combkit.draw.tdraw.curve2d` 畫出來。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex57_tu_exp_spiral.py TuExpSpiralExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install -e 就不需要）

import numpy as np
from manimlib import *

from combkit import tu_ch4 as TL
from combkit.draw import tdraw as TD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

T = 1.0
M = 8


def check():
    pts = TL.exp_rotation_spiral(T, M)
    assert np.allclose(pts[3], (0.5, 5 / 6))
    assert np.allclose(pts[M], (math.cos(T), math.sin(T)), atol=1e-4)
    assert np.allclose(TL.expm(T * TL.J), TL.R(T))
    return np.array(pts)


class TuExpSpiralExample(ChuScene):
    def construct(self):
        pts = check()
        self.show_header("範例 57  矩陣指數的螺旋")
        center, scale = np.array([-3.2, -0.5, 0]), 2.3
        circle = Circle(radius=scale).set_stroke(GREY_B, 2).move_to(center)
        assert_in_frame(circle)
        lab = Tex(r"e^{tJ}=I+tJ+\frac{t^2}{2!}J^2+\cdots=R(t)", font_size=36).move_to(RIGHT * 3.0 + UP * 1.6)
        end = Tex(r"(c_m,s_m)\to(\cos t,\sin t)", font_size=32).next_to(lab, DOWN, buff=0.5)
        assert_in_frame(lab, end)
        self.add(circle, lab)
        self.say("$J^2=-I$", "：每一項轉 90 度，長度 ", "$t^k/k!$")
        for a, b in zip(pts, pts[1:]):
            self.play(ShowCreation(TD.curve2d(np.array([a, b]), center=center, scale=scale, color=TD.COLORS["chart"], width=4)), run_time=0.5)
        dot = Dot(center + scale * np.array([math.cos(T), math.sin(T), 0]), color=TD.COLORS["point"])
        self.play(FadeIn(dot), Write(end), run_time=1.0)
        self.wait(1.5)
