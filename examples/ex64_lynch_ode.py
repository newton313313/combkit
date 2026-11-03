"""
範例 64：解微分方程（Lynch《Dynamical Systems with Applications using Python》第 2 章；lynch_ds 的 L0201–L0208）

`combkit.ds_ode`（第 2 章的數學，純 Python）。先算、assert，再畫：
    例 2.2：x' = −t/x 的兩支半圓，只活在 |t| < r；
    例 2.8：(2.9) 的解由 1 一路往下到 K = 0.28505，Program 02e 畫的是另一條方程（升到 3.23）；
    例 2.14：x' = x² − 1 的相線與地形 V = x − x³/3；
    憶阻器：v = 0 時 i = 0，T = 20、5 的迴圈面積 0.01405、0.00188。
`combkit.draw.ds_draw`：SlopeField、ArrowWalker、PhaseLine.bead、PotentialValley、DataBox。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex64_lynch_ode.py LynchOdeExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_ode as D2
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    V = D2.card_values("ex8", "mem", "ex14")
    assert abs(V["ex8"]["K"] - 0.28505) < 1e-5 and abs(V["ex8"]["prog"][3] - 3.228) < 1e-3
    assert abs(V["mem"][20.0]["total"] - 0.01405) < 1e-5 and abs(V["mem"][5.0]["total"] - 0.00188) < 1e-5
    assert [d["kind"] for d in V["ex14"]["c"]] == ["stable", "unstable"]
    return V


class LynchOdeExample(ChuScene):
    def construct(self):
        check()
        self.show_header("範例 64  解微分方程（Lynch 第 2 章）")
        pl = DD.PhasePlane((-3, 3), (-3, 3), width=5, height=5, labels=("t", "x")).shift(3.3 * LEFT + 0.1 * DOWN)
        fd = ValueTracker(0)
        sf = DD.SlopeField(pl, D2.ex2_f, nt=19, nx=19, fade=fd)
        self.add(pl, sf)
        self.play(fd.animate.set_value(1), run_time=1.5)
        tr = ValueTracker(0)
        w = DD.ArrowWalker(pl, D2.ex2_arcs(2.0)["upper"], tr)
        self.add(w)
        self.say("方程給斜率，解是走出來的線")
        self.play(tr.animate.set_value(1), run_time=4, rate_func=linear)
        f = D2.EX14["c"]
        line = DD.PhaseLine(f, r_range=(-2.5, 2.5), y_range=(-1.5, 3), width=5, height=2.4, step=(1, 1), labels=("x", r"\dot x"), numbers=False).move_to(3.3 * RIGHT + 1.3 * UP)
        val = DD.PotentialValley(lambda x: x - x ** 3 / 3, xlim=(-2.5, 2.5), ylim=(-1.5, 1.5), width=5, height=2.2, roots=[(-1.0, "stable"), (1.0, "unstable")], xticks=[-2, 0, 2], yticks=[-1, 0, 1]).move_to(3.3 * RIGHT + 1.5 * DOWN)
        assert_in_frame(line)
        assert_in_frame(val)
        X = D2.ex14c_tanh(np.linspace(0, 6, 601), 0.9)
        tr2 = ValueTracker(0)
        b, ball = line.bead(X, tr2), val.ball(X, tr2)
        self.add(line, val, b, ball)
        self.say("相線與地形：平衡點是山谷或山頂")
        self.play(tr2.animate.set_value(1), run_time=4)
        self.wait(1)
