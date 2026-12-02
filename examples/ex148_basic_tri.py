"""
範例 148：Armstrong《Basic Topology》§6.2 重心重分——正三角形（邊長 1）做 0、1、2、3 次重心重分，
三角形數 1、6、36、216，mesh 1 → 0.5774 → 0.3469 → 0.2103（不超過 (2/3)ᵐ）（`sd_geometric`）。先算、assert、再畫。
完整的第 6 章動畫在 manim\\projects\\armstrong_bt\\codes\\scenes\\。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex148_basic_tri.py BasicTriSubdiv --tile 480
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import basic_tri as BT                               # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402

S = 2.6
CENTRES = [np.array([-5.0, -1.2, 0]), np.array([-1.7, -1.2, 0]), np.array([1.6, -1.2, 0]), np.array([4.9, -1.2, 0])]


def tri_group(m, centre):
    tris, mesh = BT.sd_geometric(m)
    off = centre - S * np.array([0.5, math.sqrt(3) / 6, 0])
    g = VGroup(*[Polygon(*[off + S * np.array([p[0], p[1], 0]) for p in t]).set_stroke(TEAL, 1.2).set_fill(BLUE, 0.15) for t in tris])
    return g, len(tris), mesh


class BasicTriSubdiv(Scene):
    def construct(self):
        groups = []
        for m, c in enumerate(CENTRES):
            g, n, mesh = tri_group(m, c)
            assert n == 6 ** m and mesh <= (2 / 3) ** m + 1e-12
            lab = Tex(rf"K^{m}:\ {n},\ \mu = {mesh:.4f}", font_size=26).next_to(g, DOWN, buff=0.3)
            groups.append(VGroup(g, lab))
        assert_in_frame(*groups)
        for gr in groups:
            self.play(ShowCreation(gr[0]), FadeIn(gr[1]), run_time=1.5)
        self.wait(1.0)
