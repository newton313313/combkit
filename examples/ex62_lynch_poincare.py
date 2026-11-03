"""
範例 62：Poincaré 截面（Lynch《Dynamical Systems with Applications using Python》第 9 章；lynch_ds 的 L0901–L0907）

`combkit.ds_poincare`（第 9 章的數學，numba 加速）。先算、assert，再畫：
    例 9.3：P(r) = r/(r+(1−r)e^{−2π})，乘數 M = e^{−2π} = 0.00187；
    Duffing Γ = 0.3：週期 2 環，截面兩個點 x = 0.2696、0.5726；
    Γ = 0.5：4000 個點連續走完一週（PointCloud2D.from_points），吸引子被拉長、摺回；
    首次相切 Γ_c = 0.2635，Melnikov 一階公式 0.2616。
`combkit.draw.ds_draw`：CobwebPlot、SectionLine、PointCloud2D、MultiplierDisk、DataBox。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex62_lynch_poincare.py LynchPoincareExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_poincare as D9
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    V = D9.card_values("ex2", "gallery", "tangency")
    assert abs(V["ex2"]["M"] - 0.00187) < 1e-5
    assert V["gallery"][0.3]["period"] == 2 and abs(V["gallery"][0.3]["x"][0] - 0.2696) < 1e-4
    assert abs(V["tangency"]["G_fine"] - 0.26353) < 1e-5 and abs(V["tangency"]["melnikov"] - 0.2616) < 1e-4
    return V


class LynchPoincareExample(ChuScene):
    def construct(self):
        check()
        self.show_header("範例 62  Poincaré 截面（Lynch 第 9 章）")
        # 1. 極限環：截面與蛛網
        pl = DD.PhasePlane((-2.2, 2.2), (-2.2, 2.2), width=4.8, height=4.8, step=(1, 1)).shift(3.3 * LEFT + 0.1 * DOWN)
        tr, wt = ValueTracker(0.0), ValueTracker(0.0)
        sec = DD.SectionLine(pl, (0, 0), (2.2, 0), D9.spiral("ex2", 2.0, 3.05, 2400), tr)
        cw = DD.CobwebPlot(D9.ex2_P, r_range=(0, 2), width=4.4, height=4.4).shift(3.3 * RIGHT + 0.1 * DOWN)
        web = cw.web(2.0, 3, wt)
        assert_in_frame(VGroup(pl, cw))
        self.add(pl, sec, cw, cw.map_curve(), cw.diagonal(), web, cw.slope(1.0))
        self.say("一圈就貼上極限環：", "$M=e^{-2\\pi}$")
        self.play(tr.animate.set_value(1.0), wt.animate.set_value(1.0), run_time=4, rate_func=linear)
        self.wait(1)
        self.remove(sec, web)
        sec.clear_updaters()
        web.clear_updaters()
        self.fade_all()
        # 2. Duffing：4000 個點走一週
        box = DD.DataBox((-1.6, 1.6), (-1.1, 1.2), width=6.4, height=4.6, xticks=(-1.6, 0.0, 1.6), yticks=(-1.1, 0.0, 1.2), font_size=14).move_to(0.1 * DOWN)
        th = ValueTracker(0.0)
        cloud = DD.PointCloud2D.from_points(box, D9.attractor_loop(0.5, 4000, 60), th)
        self.add(box, cloud)
        self.say("把截面轉一圈：拉長、摺回")
        self.play(th.animate.set_value(1.0), run_time=6, rate_func=linear)
        cloud.clear_updaters()
        self.fade_all()
        self.wait(1.0)
