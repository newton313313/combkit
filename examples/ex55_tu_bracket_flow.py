"""
範例 55：Lie 括號＝兩個流換順序差多少（tu_manifolds 的 T1403）

`combkit.tu_ch3`：lie_bracket 用 sympy 算 [X, Y]^j = X(Y^j) − Y(X^j)；flow_commutator 沿 X、Y、−X、−Y 各走 t（RK4）。
X = ∂_x、Y = x ∂_y：[X, Y] = ∂_y；從 (1, 0) 出發走完四段，差 t²[X, Y] = (0, t²)，t 減半、缺口變四分之一。
先算、assert，再畫：四段路用 `combkit.draw.tdraw.curve2d` 畫出來，起點與終點之間的缺口標紅。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex55_tu_bracket_flow.py TuBracketFlowExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
import sympy as sp
from manimlib import *

from combkit import tu_ch3 as TV
from combkit.draw import tdraw as TD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

P0 = (1.0, 0.0)
T = 0.5


def X(q):
    return np.array([1.0, 0.0])


def Y(q):
    return np.array([0.0, q[0]])


def corners(t):
    pts = [np.array(P0)]
    for field, sgn in ((X, 1), (Y, 1), (X, -1), (Y, -1)):
        pts.append(TV.flow(lambda z, f=field, s=sgn: s * f(z), pts[-1], t, 100))
    return pts


def check():
    x, y = sp.symbols("x y")
    assert TV.lie_bracket([1, 0], [0, x], (x, y)) == [0, 1]
    pts = corners(T)
    assert np.allclose(pts, [(1, 0), (1.5, 0), (1.5, 0.75), (1, 0.75), (1, 0.25)], atol=1e-9)
    for t in (0.5, 0.25, 0.125):
        assert np.allclose(TV.flow_commutator(X, Y, P0, t, 100), (0, t * t), atol=1e-9)
    return pts


class TuBracketFlowExample(ChuScene):
    def construct(self):
        pts = check()
        self.show_header("範例 55  Lie 括號＝流的不交換")
        center, scale = np.array([-4.2, -2.0, 0]), 3.0
        lab = Tex(r"X=\partial_x,\quad Y=x\,\partial_y,\quad [X,Y]=\partial_y", font_size=34).move_to(RIGHT * 2.8 + UP * 1.6)
        gap = Tex(r"t=\tfrac12:\ \text{gap}=t^2=\tfrac14", font_size=32).next_to(lab, DOWN, buff=0.4)
        assert_in_frame(lab, gap)
        self.add(lab)
        self.say("沿 ", "$X,Y,-X,-Y$", " 各走 ", "$t$", "：回不到起點")
        for a, b, color in zip(pts, pts[1:], (TD.COLORS["chart"], TD.COLORS["chart2"], TD.COLORS["chart"], TD.COLORS["chart2"])):
            self.play(ShowCreation(TD.curve2d(np.array([a, b]), center=center, scale=scale, color=color, width=4)), run_time=0.8)
        miss = TD.curve2d(np.array([pts[-1], pts[0]]), center=center, scale=scale, color=TD.COLORS["point"], width=6)
        self.play(ShowCreation(miss), Write(gap), run_time=1.2)
        self.wait(1.5)
