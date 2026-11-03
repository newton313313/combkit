"""
範例 54：極限環（Lynch《Dynamical Systems with Applications using Python》第 5 章；lynch_ds 的 L0502–L0506）

`combkit.ds_limit`（第 5 章的數學）。先算、assert，再畫：
    例 5.1 ṙ = r(1 − r)(2 − r)(3 − r)：r = 1、2、3 的斜率 −2、+2、−6（吸、推、吸）；
    例 5.2 ẋ = y − 8x³、ẏ = 2y − 4x − 2y³：矩形四邊都向內、小橢圓向外 ⇒ 極限環，週期 3.7375（截面 vs FFT）；
    鞍點的指標 −1（指南針走一圈）；Duffing 的 Lindstedt–Poincaré 週期 6.306888＝數值週期；
    van der Pol 的慢振幅 R′ = R/2 − R³/8（書上 (5.13) 的符號印反了，這裡用正確的符號）。
`combkit.draw.ds_draw`：PhaseLine、flux_box、flux_curve、ring_region、Compass、ErrorPlot、envelope、grow_curve。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex54_lynch_limit.py LynchLimitExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_limit as DL
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    V = DL.card_values("ex1", "ex2", "ex8", "ex11")
    assert abs(V["ex1"]["slopes"][2.0] - 2) < 1e-6
    assert V["ex2"]["sides"] == dict(top=-8.0, bottom=8.0, right=-6.0, left=6.0)
    assert abs(V["ex2"]["T"] - 3.7375) < 2e-4 and abs(V["ex2"]["T_fft"] - V["ex2"]["T"]) < 1e-2
    assert abs(V["ex8"]["T_lp"] - V["ex8"]["T_num"]) < 2e-5
    assert abs(V["ex11"]["err"] - 0.00335) < 5e-5
    assert abs(DL.index_along(DL.INDEX_FIELDS["saddle"], DL.circle((0, 0), 1.0)) + 1) < 1e-9
    return V


class LynchLimitExample(ChuScene):
    def construct(self):
        check()
        self.show_header("範例 54  極限環（Lynch 第 5 章）")
        # 1. 相線：哪個環吸、哪個環推
        pl = DD.PhaseLine(DL.rdot_ex1, r_range=(0, 4), y_range=(-3, 3), width=5.6, height=3.0, step=(1, 3)).to_edge(LEFT, buff=0.9)
        plane = DD.PhasePlane((-5, 5), (-5, 5), width=4.4, height=4.4).to_edge(RIGHT, buff=1.0)
        rings = VGroup(*[plane.orbit(DL.circle((0, 0), r), DD.STABLE_COLOR if r != 2 else DD.UNSTABLE_COLOR, 3) for r in (1, 2, 3)])
        m = DL.polar_cycles()
        orbits = [DL.orbit(m, (r, 0.0), 12.0, n=1200)[1] for r in (0.5, 1.5, 2.5, 4.0)]
        dots, tr = plane.flow_dots(orbits, radius=0.06)
        assert_in_frame(pl, plane)
        self.say("看 ", "$\\dot r$", " 的正負：哪個環吸、哪個環推")
        self.add(pl.axes, pl.axis_labels)
        self.play(ShowCreation(pl.graph), run_time=1.0)
        self.play(FadeIn(pl.arrows), FadeIn(pl.marks), ShowCreation(plane), ShowCreation(rings), run_time=1.0)
        self.add(dots)
        self.play(tr.animate.set_value(1.0), run_time=3.0, rate_func=linear)
        dots.clear_updaters()
        self.clear_stage()
        # 2. 陷阱區域：矩形向內、小橢圓向外
        ex = DL.ex2()
        F = lambda p: ex.fs(p[0], p[1])                                                      # noqa: E731
        p2 = DD.PhasePlane((-1.5, 1.5), (-3, 3), width=2.7, height=5.4, step=(0.5, 1), numbers=True, font_size=14).to_edge(LEFT, buff=1.4)
        box = DD.flux_box(p2, DL.EX2_RECT, F, n=4, length=0.3)
        ell = DD.flux_curve(p2, DL.ex2_ellipse(), F, n=10, length=0.2)
        assert all(g.inward for g in box) and ell.outward
        reg = DD.ring_region(p2, np.array([(-1, -2), (1, -2), (1, 2), (-1, 2)], float), DL.ex2_ellipse())
        cyc = p2.orbit(DL.cycle_stats(ex, (0.05, 0.0), 100.0)["cycle"], YELLOW, 4)
        # 3. 指南針：鞍點的指標 −1
        p3 = DD.PhasePlane((-2, 2), (-2, 2), width=4.0, height=4.0).to_edge(RIGHT, buff=1.0)
        S = DL.INDEX_FIELDS["saddle"]
        cp = DD.Compass(p3, DL.circle((0, 0), 1.4), S)
        field = p3.field(lambda q: np.array(S(q)), n=9)
        assert_in_frame(p2, p3, box)
        self.say("把軌跡困住就有極限環；指南針走一圈量指標")
        self.play(ShowCreation(p2), ShowCreation(p3), FadeIn(field), run_time=0.8)
        for g in box:
            self.play(ShowCreation(g[0]), GrowFromCenter(g[1]), run_time=0.4)
        self.play(FadeIn(reg), FadeIn(ell), run_time=0.6)
        self.play(ShowCreation(cyc), run_time=1.0)
        self.add(cp)
        self.play(cp.tracker.animate.set_value(1.0), run_time=3.0, rate_func=linear)
        assert abs(cp.turns() + 1) < 1e-6
        cp.clear_updaters()
        self.clear_stage()
        # 4. 攝動：誤差圖與 van der Pol 的包絡線
        t = np.linspace(0, 100, 4001)
        e = DL.duffing_numeric(t) - DL.duffing_xLP(t)
        ep = DD.ErrorPlot(t_max=100, data=(t, e), width=4.6, height=2.0, t_step=20, label="x_N-x_{LP}").to_corner(UL, buff=1.0)
        curve, mark = ep.curve(t, e, DD.ORBIT_COLORS[1]), ep.mark_max(t, e)
        t8 = np.linspace(0, 400, 8001)
        x, _ = DL.vdp_numeric(t8, 0.05, 0.1)
        ts = DD.TimeSeries(t_max=400, x_range=(-3, 3), width=8.6, height=2.0, t_step=100, x_step=1, numbers=True, font_size=18).move_to(1.6 * DOWN)
        tr2 = ValueTracker(0.0)
        env = DD.envelope(ts, t8, DL.R_slow(0.05 * t8, 0.1), color=DD.UNSTABLE_COLOR)
        grow = DD.grow_curve(ts, t8, x, tr2, width=1.5)
        assert_in_frame(ep, ts, mark)
        self.say("Lindstedt–Poincaré 的誤差；多尺度法的包絡線 ", "$\\pm R(\\varepsilon t)$")
        self.play(FadeIn(ep), FadeIn(ts), ShowCreation(curve), FadeIn(mark), run_time=1.2)
        self.add(env, grow)
        self.play(tr2.animate.set_value(1.0), run_time=3.0, rate_func=linear)
        for g in grow:
            g.clear_updaters()
        self.wait(1.0)
