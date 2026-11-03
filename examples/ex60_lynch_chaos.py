"""
範例 60：三維與混沌（Lynch《Dynamical Systems with Applications using Python》第 8 章；lynch_ds 的 L0801–L0807）

`combkit.ds_chaos`（第 8 章的數學，numba 加速）。先算、assert，再畫：
    Lorenz r = 28：C = (±8.485, ±8.485, 27)，Lyapunov 指數 (0.906, 0, −14.57)，和 = −13.67；
    Rössler 峰值圖：倍週期 1→2→4→8→16→混沌（ScatterImage 由左往右揭開）；
    一團點：週期（c = 5.3）不散開，混沌（c = 6.3）收不回來；
    預報的極限：初值準 100 倍只多 5.07（吸引子上 500 個起點平均；理論 ln 100 / 0.906 = 5.08）。
`combkit.draw.ds_draw`：Space3D、Curve3D、Dots3D（全部用 View3D 投影到 2D，一個 updater 驅動）、DataBox、ScatterImage。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex60_lynch_chaos.py LynchChaosExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_chaos as D8
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    V = D8.card_values("lorenz", "predict", "route", "blob")
    assert abs(V["lorenz"]["C"][0] - 8.485) < 1e-3 and abs(V["lorenz"]["exps"][0] - 0.906) < 0.02
    assert abs(V["predict"]["step_100"] - 5.08) < 0.3
    assert list(V["route"]["period"][:7]) == [1, 2, 2, 4, 4, 8, 16]
    assert V["blob"][5.3]["max"] < 4 and V["blob"][6.3]["at100"] > 20
    return V


class LynchChaosExample(ChuScene):
    def construct(self):
        V = check()
        self.show_header("範例 60  三維與混沌（Lynch 第 8 章）")
        # 1. Lorenz：邊畫邊轉，依 z 上色
        m = D8.lorenz(28.0)
        _, X = D8.trajectory(m, (1.0, 1.0, 1.0), 40.0, 6000, skip=5.0)
        sp = DD.Space3D(*m.box, size=(3.6, 3.6, 3.2), center=3.3 * LEFT + 0.1 * DOWN, theta=-60, phi=78)
        tr = ValueTracker(0.0)
        c = sp.curve(X, DD.ORBIT_COLORS[1], 1.4, tracker=tr, values=X[:, 2], dot=YELLOW, depth=0.5)
        sp.mark(m.eqs["C1"], "unstable focus")
        sp.mark(m.eqs["C2"], "unstable focus")
        sp.spin(12.0)
        P = V["predict"]
        rows = VGroup(*[Tex(rf"\varepsilon=10^{{{int(round(np.log10(e)))}}}:\quad t\approx{t:.2f}", font_size=28) for e, t in zip(P["eps"], P["mean"])]).arrange(DOWN, buff=0.22).move_to(3.4 * RIGHT + 0.1 * UP)
        assert_in_frame(VGroup(sp, rows))
        self.add(sp)
        self.say("初值準 100 倍，預報只多約 5.1 單位")
        self.play(c.grow(), FadeIn(rows, lag_ratio=0.2), run_time=5, rate_func=linear)
        self.wait(1)
        sp.clear_updaters()
        self.play(FadeOut(sp), FadeOut(rows))
        # 2. 一團點
        trb = ValueTracker(0.0)
        spaces = []
        for s, x, col in ((5.3, -3.4, DD.STABLE_COLOR), (6.3, 3.4, YELLOW)):
            q = D8.rossler(s)
            _, A = D8.trajectory(q, (1.0, 1.0, 1.0), 200.0, 3000, skip=2000.0)
            _, B = D8.blob(q, D8.on_attractor(q), n=300, ts=np.linspace(0, 120, 241))
            w = DD.Space3D(*q.box, size=(3.2, 3.2, 2.8), center=x * RIGHT + 0.1 * DOWN, theta=-40, phi=70)
            w.curve(A, GREY_D, 1.0)
            w.dots(B, col, 0.03, tracker=trb)
            w.spin(8.0)
            spaces.append(w)
        self.add(*spaces)
        self.say("一團點：週期不散開，混沌收不回來")
        self.play(trb.animate.set_value(1.0), run_time=5, rate_func=linear)
        for w in spaces:
            w.clear_updaters()
        self.play(*[FadeOut(w) for w in spaces])
        # 3. 峰值圖
        d = DD.DataBox((2, 6.5), (2, 14), width=9.0, height=4.4, xticks=np.arange(2, 6.6, 0.5), yticks=np.arange(2, 14.1, 2), labels=("c", r"x_{\max}")).move_to(0.2 * UP)
        od = D8.orbit_diagram()
        trc = ValueTracker(0.0)
        im = DD.ScatterImage(d, od["c"], od["peak"], color=YELLOW, tracker=trc)
        self.add(d, im)
        self.say("一個平方項，就走到了混沌")
        self.play(trc.animate.set_value(1.0), run_time=5, rate_func=linear)
        self.wait(1)
