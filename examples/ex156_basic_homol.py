"""
範例 156：Armstrong《Basic Topology》§8.1 圖 8.4——環面 3 × 3 格子（頂點 v(i, j) = i + 3j，左右、上下直接粘）上，
水平圈 z₁ = [0, 1, 2]、直圈 z₂ = [0, 3, 6]、對角圈 z = [0, 4, 8]：z₁ + z₂ − z 是 9 個三角形的邊界（`is_boundary`），
所以 z ~ z₁ + z₂；z₁ 本身不是邊界。先算、assert、再畫。完整的第 8 章動畫在 manim\\projects\\armstrong_bt\\codes\\scenes\\。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex156_basic_homol.py BasicHomolTorus --tile 480
"""
import itertools
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import basic_homol as BH                             # noqa: E402
from combkit import basic_tri as BT                               # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402

S = 1.6
O = np.array([-4.6, -2.4, 0])


def P(i, j):
    return O + S * np.array([i, j, 0])


def label(v):
    return v % 3, v // 3


def tri_poly(t):
    """把三角形畫在 3 × 3 的正方形上：每個頂點有 (i, j)、(i + 3, j)、(i, j + 3)、(i + 3, j + 3) 四個代表，挑彼此相鄰的一組。"""
    pts = [label(v) for v in t]
    for shift in itertools.product(*[[(a, b), (a + 3, b), (a, b + 3), (a + 3, b + 3)] for a, b in pts]):
        xs = [p[0] for p in shift]
        ys = [p[1] for p in shift]
        if max(xs) - min(xs) <= 1 and max(ys) - min(ys) <= 1 and max(xs) <= 3 and max(ys) <= 3:
            return Polygon(*[P(*p) for p in shift]).set_stroke(width=0).set_fill(YELLOW, 0.35)
    raise AssertionError(t)


class BasicHomolTorus(Scene):
    def construct(self):
        K = BT.TORUS9
        z1, z2, zd = BH.TORUS_Z1, BH.TORUS_Z2, BH.TORUS_ZD
        half = BH.is_boundary(K, BH.sub(BH.add(z1, z2), zd))
        assert half is not None and len(half) == 9
        assert BH.is_boundary(K, z1) is None and BH.homologous(K, zd, BH.add(z1, z2))
        grid = VGroup(*[Line(P(i, 0), P(i, 3)) for i in range(4)], *[Line(P(0, j), P(3, j)) for j in range(4)],
                      *[Line(P(i, j), P(i + 1, j + 1)) for i in range(3) for j in range(3)]).set_stroke(GREY_B, 1.5)
        l1 = Line(P(0, 0), P(3, 0)).set_stroke(RED, 7)
        l2 = Line(P(0, 0), P(0, 3)).set_stroke(BLUE, 7)
        ld = Line(P(0, 0), P(3, 3)).set_stroke(GREEN, 7)
        fills = VGroup(*[tri_poly(t) for t in half])
        t1 = Tex(r"z_1 + z_2 - z = \partial(\text{9 triangles})").scale(0.8).move_to(RIGHT * 2.8 + UP * 1.2)
        t2 = Tex(r"[z] = [z_1] + [z_2] \in H_1").scale(0.8).next_to(t1, DOWN, buff=0.5)
        t3 = Tex(r"H_1(T^2) = \mathbb{Z}^2").scale(0.8).next_to(t2, DOWN, buff=0.5)
        assert BT.homology(K)[1] == [0, 0]
        assert_in_frame(grid, fills, t1, t2, t3)
        self.play(ShowCreation(grid))
        self.play(ShowCreation(l1), ShowCreation(l2))
        self.play(ShowCreation(ld))
        self.play(FadeIn(fills), Write(t1))
        self.play(Write(t2))
        self.play(Write(t3))
        self.wait(1.0)
