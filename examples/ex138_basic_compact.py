"""
範例 138：Armstrong《Basic Topology》§3.2 Heine–Borel「往前爬」——[0,1] 的 8 段不規則開覆蓋，蟲每步跳到目前那段的右端：
0 → 0.18 → 0.31 → 0.58 → 0.66 → 0.81 → 0.95，用到 7 段就爬完（`creep`）。先算、assert、再畫。
完整的第 3 章動畫在 manim\\projects\\armstrong_bt\\codes\\scenes\\。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex138_basic_compact.py BasicCompactCreep --tile 480
"""
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import basic_compact as BK                           # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402

L, X0 = 10.0, -5.0
COLORS = [BLUE, TEAL, GREEN, YELLOW, ORANGE, RED, PINK, PURPLE]


def X(t):
    return X0 + L * float(t)


class BasicCompactCreep(Scene):
    def construct(self):
        steps = BK.creep(BK.CREEP_COVER)
        assert [k for _, k in steps] == [0, 1, 3, 4, 5, 6, 7]
        line = Line(np.array([X(0), -1.5, 0]), np.array([X(1), -1.5, 0])).set_stroke(WHITE, 3)
        ticks = VGroup(*[Tex(t, font_size=30).move_to(np.array([X(v), -2.0, 0])) for t, v in (("0", 0), ("1", 1))])
        bars = VGroup()
        for k, (a, b, _, _) in enumerate(BK.CREEP_COVER):
            y = -1.0 + 0.35 * (k % 4)
            bars.add(Line(np.array([X(max(a, Fraction(-1, 20))), y, 0]), np.array([X(min(b, Fraction(21, 20))), y, 0])).set_stroke(COLORS[k], 6))
        bug = Dot(np.array([X(0), -1.5, 0]), radius=0.1, fill_color=YELLOW)
        assert_in_frame(line, ticks, bars)
        self.play(ShowCreation(line), FadeIn(ticks))
        self.play(LaggedStartMap(ShowCreation, bars, lag_ratio=0.15), run_time=2)
        self.play(FadeIn(bug))
        for x, k in steps[1:]:
            self.play(bug.animate.move_to(np.array([X(x), -1.5, 0])), Indicate(bars[k]), run_time=0.6)
        self.play(bug.animate.move_to(np.array([X(1), -1.5, 0])), run_time=0.6)
        self.wait(1.0)
