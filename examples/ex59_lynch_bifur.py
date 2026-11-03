"""
範例 59：分岔（Lynch《Dynamical Systems with Applications using Python》第 7 章；lynch_ds 的 L0701–L0706）

`combkit.ds_bifur`（第 7 章的數學）。先算、assert，再畫：
    鞍結 ẋ = μ − x²：μ 走過去，平衡點相撞消失；μ = −0.01 時鬼影讓穿越時間變成 31.4；
    習題 7.3 的魚：準靜態掃描 sweep，h = 1.36 塌下去，要回到 h = 0.20 才恢復（遲滯）；
    例 7.4 的 SNIC：A 才是穩定節點（書上寫反），γ = 0.01 週期 44.3，大部分時間卡在 θ = π。
`combkit.draw.ds_draw`：BifurcationDiagram、MovingGraph、LiveField（13×9 支活箭頭，720p 只多 0.02 秒／影片秒）、LiveMarks、ParamSlider、HysteresisPath、FishIcon、CircleFlow。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex59_lynch_bifur.py LynchBifurExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_bifur as DB
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    V = DB.card_values("sn", "fish", "snic")
    assert abs(V["sn"]["T"][-0.01] - 31.376) < 1e-3
    assert abs(V["fish"]["up"][0][0] - 1.36) < 0.021 and abs(V["fish"]["down"][0][0] - 0.20) < 0.021
    assert DB.snic(-0.5).kind("A")["kind"] == "stable node" and DB.snic(-0.5).kind("B")["kind"] == "saddle"
    assert abs(V["snic"]["period"][0.01] - 44.318) < 1e-3
    return V


class LynchBifurExample(ChuScene):
    def construct(self):
        check()
        self.show_header("範例 59  分岔（Lynch 第 7 章）")
        # 1. 鞍結：相圖、拋物線、分岔圖同步
        tr = ValueTracker(-1.0)
        F = lambda X, Y, m: (m - X * X, -Y)
        plane = DD.PhasePlane((-2, 2), (-2, 2), width=3.8, height=3.8, step=(1, 1), numbers=True, font_size=14).to_corner(UL, buff=0.2).shift(0.75 * DOWN + 0.5 * RIGHT)
        field = DD.LiveField(plane, F, tr)
        marks = DD.LiveMarks(plane, lambda: [((x, 0.0), "saddle" if k == "unstable" else k) for x, k in DB.sn_eqs(tr.get_value())], n=2)
        g = DD.MovingGraph(lambda x, m: m - x * x, tr, x_range=(-2, 2), y_range=(-2, 2), width=3.2, height=2.3, step=(1, 1), roots=DB.sn_eqs, n_marks=2, font_size=16).move_to(2.2 * RIGHT + 1.55 * UP)
        d = DD.BifurcationDiagram((-1, 1), (-1.5, 1.5), width=3.2, height=2.4, step=(0.5, 0.5), font_size=14).move_to(2.2 * RIGHT + 1.45 * DOWN)
        up = d.branch(lambda m: np.sqrt(np.maximum(m, 0.0)), (0, 1), True, tracker=tr)
        lo = d.branch(lambda m: -np.sqrt(np.maximum(m, 0.0)), (0, 1), False, tracker=tr)
        cur = d.cursor(tr)
        sl = DD.ParamSlider(tracker=tr, value_range=(-1, 1), width=3.2, step=0.5).move_to(3.6 * LEFT + 2.5 * DOWN)
        assert_in_frame(plane, g, d, sl)
        group = (plane, field, marks, g, d, up, lo, cur, sl)
        self.add(*group)
        self.say("$\\mu$", " 一動，相圖就變：兩個平衡點相撞消失")
        self.play(tr.animate.set_value(1.0), run_time=5, rate_func=linear)
        for m in group:
            m.clear_updaters()
        self.play(*[FadeOut(m) for m in group], run_time=0.5)
        # 2. 魚的遲滯
        H = DB.hyst_fish()
        d = DD.BifurcationDiagram((0, 1.6), (0, 5), width=5.2, height=3.6, step=(0.4, 1), labels=("h", "x"), font_size=14).move_to(3.4 * LEFT + 0.2 * DOWN)
        hs = np.linspace(0.0, 1.352, 300)
        A = d.curve(np.column_stack([hs, 2.4 + np.sqrt(np.maximum(6.76 - 5 * hs, 0.0))]), True, color=GREY_B, width=2.5)
        t1, t2 = ValueTracker(0.0), ValueTracker(0.0)
        p1 = DD.HysteresisPath(d, H["up"]["path"], t1)
        p2 = DD.HysteresisPath(d, H["down"]["path"], t2, color=DD.ORBIT_COLORS[3])

        def now():
            k = t2.get_value() if t2.get_value() > 0 else t1.get_value()
            xs = H["down"]["x"] if t2.get_value() > 0 else H["up"]["x"]
            return float(xs[min(len(xs) - 1, int(k * (len(xs) - 1)))])

        lake = DD.FishIcon(now, center=3.6 * RIGHT, width=4.2, height=2.0)
        assert_in_frame(d, lake)
        group = (d, A, p1, p2, lake)
        self.add(*group)
        self.say("往上掃，", "$h=1.36$", " 塌下去；往回掃，要到 ", "$h=0.2$", " 才回來")
        self.play(t1.animate.set_value(1.0), run_time=4, rate_func=linear)
        self.play(t2.animate.set_value(1.0), run_time=4, rate_func=linear)
        for m in group:
            m.clear_updaters()
        self.play(*[FadeOut(m) for m in group], run_time=0.5)
        # 3. SNIC：圓上的一維流，卡在鬼影
        T = DB.snic_period(0.01)
        tt = np.linspace(0.0, 2 * T, 1800)
        th = DB.snic_theta(tt, 0.01, 0.0)
        cf = DD.CircleFlow(DB.theta_dot, 0.01, center=0.1 * UP, radius=1.8)
        t3 = ValueTracker(0.0)
        dot = cf.dot(th, t3)
        assert_in_frame(cf)
        self.add(cf, dot)
        self.say("$\\gamma=0.01$", "：週期 ", "$44.3$", "，大部分時間卡在鬼影")
        self.play(t3.animate.set_value(1.0), run_time=6, rate_func=linear)
        cf.clear_updaters()
        dot.clear_updaters()
        self.wait(0.5)
