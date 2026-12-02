"""
範例 121：中間留一塊安全區的陷阱——跑-轉粒子平均多久被抓？卡在哪？（Angelani, arXiv:2303.03078；walk017 延伸篇三 A01–A08）

`combkit.rt_trap`（一維跑-轉粒子，翻滾率 α、速度 v，在 |x| > a 以速率 γ 永久卡住）。先算、assert，再畫：
    主例 α = v = γ = 1、a = λ = 1/√2：平均捕獲時間 (53) τ = 1/γ + αa²/2v² + (a/v)√((α+γ)/γ) = 1 + 0.25 + 1 = 2.25（Sage 精確 9/4）；
    蒙地卡羅 2 萬顆（rng = 2）的平均 2.242；卡住位置 (50) 是往外平移 a 的指數，E[|x| − a] = λ = 0.7071（模擬 0.711）。
`combkit.draw.rt_trap_draw`：trap_line（陷阱區暗紅、安全區暗綠）、swarm_group／swarm_update（紅＝右行、藍＝左行、灰叉＝卡住）、hist_vs_curve。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex121_rt_trap.py RtTrapExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import rt_trap as T
from combkit.draw import rt_trap_draw as TD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

A = T.lam()


def check():
    assert f"{A:.4f}" == "0.7071" and abs(T.tau_semi(a=A) - 2.25) < 1e-14
    tt, xt = T.simulate(20000, a=A, tmax=400, rng=2)
    assert np.isfinite(tt).all()
    assert f"{tt.mean():.3f}" == "2.242" and f"{np.mean(np.abs(xt) - A):.3f}" == "0.711"
    return np.abs(xt)


class RtTrapExample(ChuScene):
    def construct(self):
        ax_ = check()
        self.show_header("安全區 |x| < a：平均多久被抓？")
        o = UP * 2.0
        line = TD.trap_line("semi", a=A, xmax=4, ux=1.4, origin=o)
        ticks = TD.trap_ticks([-A, A], ["-a", "a"], origin=o, ux=1.4)
        trajs = T.swarm(20, 8.0, a=A, seed=201)
        clock = ValueTracker(0.0)
        dots = TD.swarm_group(trajs, 0.0, origin=o, ux=1.4, rows=2)
        dots.add_updater(lambda m: TD.swarm_update(m, trajs, clock.get_value(), origin=o, ux=1.4, rows=2))
        self.add(line, ticks, dots)
        self.say("紅往右、藍往左；進了暗紅區就可能被抓（灰叉）")
        self.play(clock.animate.set_value(8.0), run_time=7, rate_func=linear)
        dots.clear_updaters()
        tau = Tex(r"\tau=\frac{1}{\gamma}+\frac{\alpha a^2}{2v^2}+\frac{a}{v}\sqrt{\frac{\alpha+\gamma}{\gamma}}=1+0.25+1=2.25",
                  font_size=36).move_to(UP * 0.65)
        ax = TD.plot_axes((0, 4, 1), (0, 1.6, 0.4), width=5.5, height=2.2, x_ticks=[0, 1, 2, 3], y_ticks=[0.8, 1.6],
                          x_label="|x|").move_to(DOWN * 1.55)
        edges = np.linspace(0, 4, 33)
        h, _ = np.histogram(ax_, edges, density=True)
        xs = np.linspace(A + 1e-9, 4, 60)
        hv = TD.hist_vs_curve(ax, edges, h, xs, 2 * T.pb_st_semi(xs, a=A))
        assert_in_frame(tau, ax, hv)
        assert hv[0].get_top()[1] <= ax.get_top()[1] + 1e-6 and hv[0].get_top()[1] < tau.get_bottom()[1]
        self.say("平均捕獲時間三項：在陷阱裡等、擴散走出安全區、來回（模擬 2.242）")
        self.play(Write(tau), run_time=1.5)
        self.play(FadeIn(ax), run_time=0.6)
        self.play(FadeIn(hv), run_time=1.0)
        self.say("卡住的位置：往外平移 a 的指數（直方圖＝模擬 2 萬顆）")
        self.wait(2.0)
