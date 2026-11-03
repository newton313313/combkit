"""
範例 51：物種的交互作用（Lynch《Dynamical Systems with Applications using Python》第 4 章；lynch_ds 的 L0401–L0403）

`combkit.ds_species`（第 4 章的數學）。先算、assert，再畫：
    圖 4.1(b) 互相排斥 ẋ = x(2 − x − 2y)、ẏ = y(2 − y − 2x)：R = (2/3, 2/3) 鞍點 λ = 2/3、−2，分界線（穩定流形）就是 y = x；
    推 ẏ = 0 那條直線 x + 2y = b：b 從 1 推到 2.5，交點 R = ((2 − b)/3, (2b − 1)/3) 跑出第一象限（共存 → y 必勝）；
    Lotka–Volterra (α, c, γ, δ) = (1, 1, 1, 3)：起點 (1, 2) 的週期 4.296（事件法＝守恆量積分）。
`combkit.draw.ds_draw`：movable_line、tracked_dot、contour（守恆量 ln K 的等高線）、PopulationPlot（和相平面上的點同步長出來）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex51_lynch_species.py LynchSpeciesExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_species as SP
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    B = SP.COMP_B
    kR = B.kind("R")
    assert kR["kind"] == "saddle" and np.allclose(kR["eig"], (-2, 2 / 3)) and np.allclose(B.eqs["R"], (2 / 3, 2 / 3))
    sep = SP.separatrix(B)
    assert np.max(np.abs(sep[:, 0] - sep[:, 1])) < 1e-6
    assert SP.outcome(SP.comp_b(1.0))[0] == "coexist" and SP.outcome(SP.comp_b(2.5))[0] == "y wins"
    T_ev, T_q = SP.lv_period((1, 2), method="event"), SP.lv_period((1, 2), method="quad")
    assert abs(T_ev - T_q) < 1e-5 and abs(T_q - 4.296) < 5e-4
    return sep


class LynchSpeciesExample(ChuScene):
    def construct(self):
        sep = check()
        self.show_header("範例 51  物種的交互作用（Lynch 第 4 章）")
        # 1. 互相排斥：分界線 y = x
        S = SP.COMP_B
        plane = DD.PhasePlane((0, 3), (0, 3), width=4.6, height=4.6, numbers=True).to_edge(LEFT, buff=0.9)
        field = plane.field(S.f, n=10)
        lines = VGroup(DD.movable_line(plane, 1, 2, 2, color=DD.NULL_X_COLOR),
                       DD.movable_line(plane, 2, 1, 2, color=DD.NULL_Y_COLOR, dashed=True))
        eqs = VGroup(*[plane.equilibrium(p, S.kind(k)["kind"]) for k, p in S.eqs.items()])
        sp = plane.orbit(sep, DD.STABLE_COLOR, 4)
        orbits = VGroup(*[plane.orbit_from(S.f, p, 10, DD.ORBIT_COLORS[k])
                          for k, p in enumerate([(0.5, 0.6), (0.6, 0.5), (2.5, 2.7), (2.7, 2.5)])])
        # 2. 推零斜線
        p2 = DD.PhasePlane((0, 1.5), (0, 1.5), width=4.0, height=4.0, step=(0.5, 0.5), numbers=True).to_edge(RIGHT, buff=1.0)
        b = ValueTracker(1.0)
        l2 = VGroup(DD.movable_line(p2, 2, 1, 1, color=DD.NULL_X_COLOR),
                    DD.movable_line(p2, 1, 2, b, color=DD.NULL_Y_COLOR, dashed=True))
        R = DD.tracked_dot(p2, lambda: ((2 - b.get_value()) / 3, (2 * b.get_value() - 1) / 3))
        assert_in_frame(plane, p2)
        self.say("互相排斥：分界線 ", "$y=x$", " 把第一象限切成兩半")
        self.play(ShowCreation(plane), LaggedStartMap(GrowArrow, field, lag_ratio=0.01), run_time=1.5)
        self.play(ShowCreation(lines), FadeIn(eqs), run_time=1.0)
        self.play(ShowCreation(sp), *[ShowCreation(o) for o in orbits], run_time=2.0)
        self.say("推動零斜線：交點跑出第一象限，共存變成一方必勝")
        self.play(ShowCreation(p2), run_time=0.8)
        self.add(l2, R)
        self.play(b.animate.set_value(2.5), run_time=3.0)
        for m in list(l2) + [R]:
            m.clear_updaters()
        self.clear_stage()
        # 3. Lotka–Volterra：守恆量的等高線＋同步的時間圖
        lv = DD.PhasePlane((0, 8), (0, 4.5), width=5.2, height=3.3, numbers=True, font_size=18).to_edge(LEFT, buff=0.9).shift(UP)
        levels = [float(SP.lv_logK(*s)) for s in SP.LV_STARTS]
        cont = DD.contour(lv, lambda X, Y: SP.lv_logK(X, Y), levels, color=DD.ORBIT_COLORS[:3])
        pop = DD.PopulationPlot(t_max=9, y_max=8, width=5.4, height=2.4, t_step=3, y_step=2).to_edge(RIGHT, buff=0.9).shift(UP)
        ts, X = SP.lv_orbit((1.0, 2.0), n_periods=2)
        dots, tr = lv.flow_dots([X], radius=0.07)
        grow = pop.grow(ts, X, tr)
        assert_in_frame(lv, pop)
        self.say("Lotka–Volterra：閉軌＝守恆量的等高線，週期 4.30")
        self.play(ShowCreation(lv), FadeIn(pop), run_time=1.0)
        self.play(*[ShowCreation(g) for g in cont], run_time=1.5)
        self.add(grow, dots)
        self.play(tr.animate.set_value(1.0), run_time=5.0, rate_func=linear)
        self.wait(1.0)
