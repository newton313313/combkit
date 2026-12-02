"""
範例 140：Armstrong《Basic Topology》§4.4 環面上的無理流——斜率 √2 的直線在單位正方形裡一段一段畫（碰到邊就從對邊進來，`flow_segments`），
對照斜率 2/3 走 4 段就回到原點（`segments_until_closed`）。最接近回到原點的時刻 1、3、7、17、41（`closest_returns`，√2 連分數的分子）。先算、assert、再畫。
完整的第 4 章動畫在 manim\\projects\\armstrong_bt\\codes\\scenes\\。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex140_basic_ident.py BasicIdentFlow --tile 480
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import basic_ident as BI4                            # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402

S, O = 3.0, np.array([-4.0, -1.8, 0])


def P(x, y, o=O):
    return o + np.array([S * x, S * y, 0])


class BasicIdentFlow(Scene):
    def construct(self):
        assert BI4.closest_returns(50) == [1, 3, 7, 17, 41] and BI4.segments_until_closed(3, 2) == 4
        o2 = O + np.array([5.0, 0, 0])
        sq1 = Square(S).move_to(P(0.5, 0.5)).set_stroke(WHITE, 2)
        sq2 = Square(S).move_to(P(0.5, 0.5, o2)).set_stroke(WHITE, 2)
        irr = VGroup(*[Line(P(*a), P(*b)).set_stroke(YELLOW, 2) for a, b in BI4.flow_segments(BI4.SQ2, 40)])
        rat = VGroup(*[Line(P(*a, o2), P(*b, o2)).set_stroke(TEAL, 3) for a, b in BI4.flow_segments(2 / 3, 4)])
        labs = VGroup(Tex(r"\text{slope } \sqrt{2}").next_to(sq1, UP), Tex(r"\text{slope } 2/3").next_to(sq2, UP))
        assert_in_frame(sq1, sq2, irr, rat, labs)
        self.play(ShowCreation(sq1), ShowCreation(sq2), FadeIn(labs))
        self.play(LaggedStartMap(ShowCreation, rat, lag_ratio=0.8), run_time=2)
        self.play(LaggedStartMap(ShowCreation, irr, lag_ratio=0.3), run_time=6)
        self.wait(1.0)
