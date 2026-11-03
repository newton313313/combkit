"""
範例 65：環從哪裡生出來（Lynch《Dynamical Systems with Applications using Python》第 10 章；lynch_ds 的 L1001–L1007）

`combkit.ds_lcbif`（第 10 章的數學，numba 加速）。先算、assert，再畫：
    玩具 ṙ = r(L0 + L1 r² + L2 r⁴)：L1、L0 依序換號，環 r = 0.1954、0.5117 一個一個孵出來；
    例 10.8：M(r) = π r²(r² − 4)/4，一圈的能量進出在 r = 2 打平；
    例 10.10：環由 λ = −1 的細焦點長大，在 λ0 = −0.8645 撞上鞍點，週期發散；
    受迫 Duffing：Melnikov 的 Γc = 0.26162、實測相切 0.26353。
`combkit.draw.ds_draw`：MovingGraph、CycleRings、BudgetRing、BudgetBar、FrameCurve。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex65_lynch_lcbif.py LynchLcbifExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_lcbif as D10
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    V = D10.card_values("toy", "mel8", "ex10", "duffing")
    assert abs(V["toy"]["r_two"][0] - 0.19544) < 1e-4 and abs(V["toy"]["r_two"][1] - 0.51167) < 1e-4
    assert abs(V["mel8"]["M2"]) < 1e-12 and abs(V["mel8"]["M3"] - 35.343) < 1e-2
    assert abs(V["ex10"]["lam2"] + 0.86455) < 1e-4
    assert abs(V["duffing"]["Gc"] - 0.26162) < 1e-5 and abs(V["duffing"]["Gt"] - 0.26353) < 1e-4
    return V


def quiet(*mobs):
    for m in mobs:
        for q in m.get_family():
            q.clear_updaters()


class LynchLcbifExample(ChuScene):
    def construct(self):
        check()
        self.show_header("範例 65  環從哪裡生出來（Lynch 第 10 章）")
        # 1. 位移函數的零點就是環
        tr = ValueTracker(0.0)
        pl = DD.PhasePlane((-0.8, 0.8), (-0.8, 0.8), width=4.6, height=4.6, step=(0.4, 0.4)).shift(3.4 * LEFT + 0.1 * DOWN)
        rings = DD.CycleRings(pl, lambda t: D10.toy_cycles(*D10.stage(t)), tr)
        g = DD.MovingGraph(lambda c, t: D10.toy_d(c, *D10.stage(t)), tr, x_range=(0.0, 0.8), y_range=(-0.4, 0.4), width=5.2, height=3.4, step=(0.2, 0.2), labels=("c", "d(c)"), n=160).shift(3.2 * RIGHT + 0.1 * DOWN)
        assert_in_frame(VGroup(pl, g))
        self.add(pl, rings, g)
        self.say("每換一次號，就孵出一個環")
        self.play(tr.animate.set_value(2.0), run_time=5, rate_func=linear)
        quiet(rings, g)
        self.play(FadeOut(pl), FadeOut(rings), FadeOut(g), run_time=0.5)
        # 2. 能量收支
        r = ValueTracker(1.0)
        pl = DD.PhasePlane((-3.2, 3.2), (-3.2, 3.2), width=4.6, height=4.6, step=(1, 1)).shift(3.6 * LEFT + 0.1 * DOWN)
        ring = DD.BudgetRing(pl, r, D10.budget)
        bar = DD.BudgetBar(ring.totals, center=3.2 * RIGHT + 1.2 * UP, width=3.8, scale=0.12)
        self.add(pl, ring, bar)
        self.say("進來和出去打平，環就留下：", "$M(2)=0$")
        self.play(r.animate.set_value(3.0), run_time=2.5)
        self.play(r.animate.set_value(2.0), run_time=2)
        quiet(ring, bar)
        self.play(FadeOut(pl), FadeOut(ring), FadeOut(bar), run_time=0.5)
        # 3. 環撞上鞍點
        F = D10.family_ex10()
        t2 = ValueTracker(0.0)
        pl = DD.PhasePlane((-2.0, 0.5), (-1.0, 1.0), width=6.0, height=4.6, step=(0.5, 0.5)).shift(2.6 * LEFT + 0.1 * DOWN)
        c = DD.FrameCurve(pl, F["curves"], t2, color=DD.STABLE_COLOR)
        T = DD.Readout(lambda: float(np.interp(t2.get_value(), np.linspace(0, 1, len(F["T"])), F["T"])), "T=", 2, include_sign=False).move_to(3.8 * RIGHT + 0.5 * UP)
        self.add(pl, c, pl.equilibrium((0, 0), "saddle"), pl.equilibrium((-1, 0), "unstable focus"), T)
        self.say("環撞上鞍點，週期發散")
        self.play(t2.animate.set_value(1.0), run_time=4, rate_func=linear)
        quiet(c, T)
        self.wait(1.0)
