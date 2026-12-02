"""
範例 144：Armstrong《Basic Topology》§5.3 路徑提升——繞 2.5 圈的路徑 e^{2πi·2.5s} 在圓上走，提升到 ℝ（畫成直立的數線）上走到 2.5；
書上的做法把路徑切成每段落在 U = S¹ − {−1} 或 V = S¹ − {1} 的段，一段一段拉回（`lift_uv`，6 段，U、V 交替）。先算、assert、再畫。
完整的第 5 章動畫在 manim\\projects\\armstrong_bt\\codes\\scenes\\。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex144_basic_fund.py BasicFundLift --tile 480
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import basic_fund as BF                              # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402

C0, R0 = np.array([-3.5, -0.5, 0]), 2.0
X0, H = 2.5, 1.9                                                   # 提升：x = 2.5，高度 = −2.5 + H·值


class BasicFundLift(Scene):
    def construct(self):
        ss = np.linspace(0, 1, 801)
        zs = [BF.e(2.5 * s) for s in ss]
        lift, pieces = BF.lift_uv(zs)
        assert abs(lift[-1] - 2.5) < 1e-9 and pieces == 6
        circ = Circle(radius=R0).move_to(C0).set_stroke(WHITE, 2)
        axis = Line(np.array([X0, -3.0, 0]), np.array([X0, 3.0, 0])).set_stroke(GREY, 2)
        ticks = VGroup(*[Tex(str(k), font_size=28).next_to(np.array([X0, -2.5 + H * k, 0]), RIGHT) for k in range(3)])
        dot = Dot(C0 + R0 * RIGHT, fill_color=YELLOW)
        ldot = Dot(np.array([X0, -2.5, 0]), fill_color=YELLOW)
        assert_in_frame(circ, axis, ticks)
        self.play(ShowCreation(circ), ShowCreation(axis), FadeIn(ticks), FadeIn(dot), FadeIn(ldot))
        t = ValueTracker(0)

        def pos(i):
            z = zs[i]
            return C0 + R0 * np.array([z.real, z.imag, 0]), np.array([X0, -2.5 + H * lift[i], 0])
        dot.add_updater(lambda m: m.move_to(pos(int(t.get_value()))[0]))
        ldot.add_updater(lambda m: m.move_to(pos(int(t.get_value()))[1]))
        trail = TracedPath(ldot.get_center, stroke_color=YELLOW, stroke_width=3)
        self.add(trail)
        self.play(t.animate.set_value(len(zs) - 1), run_time=6, rate_func=linear)
        self.wait(1.0)
