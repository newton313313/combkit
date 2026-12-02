"""
範例 120：Armstrong《Basic Topology》§2.3 的 Peano 曲線——邊長 1/2 的正三角形，f₁ → f₄（2、8、32、128 段），
每一級把三角形切成四塊、依「左下 → 中間 → 上 → 右下」各走一段經過重心的折線；|f_m − f_{m+2}| ≤ 1/2^m。
先算、assert、再畫。完整的第 2 章動畫在 manim\\projects\\armstrong_bt\\codes\\scenes\\。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex120_basic_cont.py BasicContPeano --tile 480
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import basic_cont as BC                              # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402

SC = 9.0
COLORS = [YELLOW, ORANGE, GREEN, TEAL]


def curve(n):
    pts = BC.peano_points(n) * SC
    pts = np.column_stack([pts, np.zeros(len(pts))]) + np.array([-2.25 - 2.0, -1.9, 0.0])
    return VMobject().set_points_as_corners(pts).set_stroke(COLORS[n - 1], 4 if n < 3 else 2)


class BasicContPeano(Scene):
    def construct(self):
        segs = [len(BC.peano_points(n)) - 1 for n in range(1, 5)]
        assert segs == [2, 8, 32, 128]
        gaps = [BC.sup_gap(m, m + 2, samples=1025) for m in range(1, 3)]
        assert all(g <= 0.5 ** m for m, g in zip((1, 2), gaps))
        tri = Polygon(*[np.array([x * SC - 4.25, y * SC - 1.9, 0]) for x, y in BC._tri(0.5)]).set_stroke(WHITE, 2)
        label = Tex(r"f_1", font_size=48).move_to(RIGHT * 3.5 + UP * 1.5)
        count = Tex(r"%d\ \text{segments}" % segs[0], font_size=40).next_to(label, DOWN, buff=0.4)
        assert_in_frame(tri, label, count)
        self.play(ShowCreation(tri), Write(label), FadeIn(count))
        prev = curve(1)
        self.play(ShowCreation(prev), run_time=1.0)
        for n in range(2, 5):
            nxt = curve(n)
            self.play(FadeOut(prev), ShowCreation(nxt), Transform(label, Tex(r"f_%d" % n, font_size=48).move_to(label)),
                      Transform(count, Tex(r"%d\ \text{segments}" % segs[n - 1], font_size=40).move_to(count)), run_time=1.5)
            prev = nxt
        self.wait(1.0)
