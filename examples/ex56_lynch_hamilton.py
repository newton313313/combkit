"""
範例 56：Hamilton 系統與 Lyapunov 函數（Lynch《Dynamical Systems with Applications using Python》第 6 章；lynch_ds 的 L0601–L0606）

`combkit.ds_hamilton`（第 6 章的數學）。先算、assert，再畫：
    單擺 H = φ²/2 − 5 cos θ：分界線 H = 5、φ_max = 4.472，(π, 0) 的 Hessian diag(−5, 1) 是鞍點（書上寫局部極大）；
    點群面積：Hamilton 不變、阻尼單擺 e^{−0.15t}；
    例 6.5 的 Lyapunov 估計（橢圓 2x² + 3y² < 12）vs 真正的吸引域（鞍點的穩定流形圍成，最高 y = 2.487）。
`combkit.draw.ds_draw`：Pendulum、SurfacePlot（View3D 投影的四邊形）、surface_ball、level_set、region、AreaPatch、Readout。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex56_lynch_hamilton.py LynchHamiltonExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_hamilton as DH
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene
from combkit.draw.sym_draw import View3D


def check():
    V = DH.card_values("pendulum", "area", "ex5")
    assert abs(V["pendulum"]["phi_max"] - 4.472) < 1e-3
    assert DH.pendulum().morse("S") == "saddle"
    assert abs(V["area"]["ratio"] - V["area"]["ratio_theory"]) < 1e-3
    assert abs(V["ex5"]["ymax"] - 2.487) < 1e-3
    return V


class LynchHamiltonExample(ChuScene):
    def construct(self):
        check()
        self.show_header("範例 56  能量守恆與 Lyapunov（Lynch 第 6 章）")
        # 1. 單擺與相點同步：H 不動
        m = DH.pendulum()
        t, X, _ = DH.safe_orbit(m, (2.5, 0.0), 2 * DH.pendulum_period(2.5), n=900)
        plane = DD.PhasePlane((-4, 4), (-5, 5), width=4.6, height=4.6, step=(2, 5), numbers=True, labels=(r"\theta", r"\phi"), font_size=16).to_edge(RIGHT, buff=1.0)
        lines = DD.contour(plane, m.H, [-3, -1, 1, 3, 7, 9], color=GREY_B, width=1.5)
        sep = DD.level_set(plane, m.H, 5.0, color=YELLOW, width=3)
        dots, tr = plane.flow_dots([X], color=YELLOW, radius=0.08)
        pen = DD.Pendulum(pivot=(-3.6, 0.2, 0), length=2.3, X=X, tracker=tr, ceiling=False)
        ro = DD.Readout(DD.track_value(X, m.H, tr), "H=").move_to(0.2 * LEFT + 2.5 * UP)
        assert_in_frame(plane, pen, ro)
        self.say("軌跡就是 ", "$H$", " 的等高線")
        self.add(plane, lines, sep, pen, dots, ro)
        self.play(tr.animate.set_value(1), run_time=4, rate_func=linear)
        for g in (pen, ro, dots):
            g.clear_updaters()
        self.play(*[FadeOut(q) for q in (plane, lines, sep, pen, dots, ro)], run_time=0.5)
        # 2. 曲面：(π, 0) 是鞍點
        surf = DD.SurfacePlot(m.H, (-2 * np.pi, 2 * np.pi), (-4, 4), n=(36, 18), view=View3D(theta=-30, phi=62, scale=1.1, center=np.array([0.0, -0.2, 0.0])),
                              size=(6.0, 3.0, 1.6), zlim=(-5.0, 8.0))
        ball = DD.surface_ball(surf, x=np.pi, y=0.0, color=DD.UNSTABLE_COLOR)
        assert_in_frame(surf)
        self.say("倒立的位置：沿 ", r"$\theta$", " 是山頂、沿 ", r"$\phi$", " 是山谷，所以是鞍點")
        self.play(FadeIn(surf), FadeIn(ball), run_time=1.0)
        self.wait(1.5)
        ball.clear_updaters()
        self.play(FadeOut(surf), FadeOut(ball), run_time=0.5)
        # 3. 例 6.5：Lyapunov 的保證 vs 真正的吸引域
        p2 = DD.PhasePlane((-8, 8), (-4, 4), width=9.0, height=4.5, step=(2, 2), numbers=True, font_size=14).shift(0.1 * UP)
        B = DD.region(p2, DH.ex5_basin(8.0), color=DD.STABLE_COLOR, opacity=0.3)
        E = DD.region(p2, DH.ex5_ellipse(), color=YELLOW, opacity=0.3)
        assert_in_frame(p2)
        self.say("橢圓是保證，鐘形才是全部")
        self.add(p2)
        self.play(FadeIn(E), run_time=0.8)
        self.play(FadeIn(B), run_time=0.8)
        self.wait(1.5)
