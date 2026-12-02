"""
範例 169：Heine–Borel 的「7 把傘」（Apostol《Mathematical Analysis》§3.11）——[0,1] 被 (1/n, 2/n) 加上 (−1/10, 1/10)、(9/10, 11/10) 蓋住，
貪心法（每次挑蓋住目前這點、伸得最遠的傘）只要 7 把；沒蓋到的部分 A − S_m 一路縮成 ∅。右邊是 ℓ¹、ℓ²、ℓ^∞ 與 √(Δx²+4Δy²) 的單位球（§3.13）。
先算、assert、再畫。完整的第 3 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\（A301–A308）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex169_point_topology.py PointTopologyUmbrellas --tile 480
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import point_topology as MT                          # noqa: E402
from combkit.draw import point_topology_draw as TD                # noqa: E402
from combkit.draw import real_complex_draw as MD                  # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


class PointTopologyUmbrellas(Scene):
    def construct(self):
        used = MT.greedy_subcover(MT.COVER_01, 0, 1)
        Q = MT.heine_borel_Q(used)
        assert len(used) == 7 and [q.tex() for q in Q] == MT.R307["Q_tex"] and Q[-1].is_empty()
        nl = MD.real_line(-0.2, 1.2, width=7, ticks=[0, 1], labels={0: "0", 1: "1"}).shift(2.6 * LEFT + 0.8 * UP)
        um = TD.umbrellas(nl, used)
        rest = TD.nested_intervals(nl, Q[:6], gap=0.3).shift(0.1 * DOWN)
        pl = MD.cplane((-1.5, 1.5, 1), (-1.5, 1.5, 1), unit=1.3, labels=False).shift(4.4 * RIGHT + 0.3 * UP)
        mb = TD.metric_balls(pl, ("l2", "l1", "linf", "ell4"))
        assert_in_frame(nl, um, rest, pl, mb)
        self.play(FadeIn(nl), FadeIn(pl), run_time=0.6)
        for u, r in zip(um, list(rest) + [VGroup()]):
            self.play(FadeIn(u), FadeIn(r), run_time=0.45)
        self.play(LaggedStartMap(ShowCreation, mb, lag_ratio=0.3), run_time=1.6)
        self.wait(1.0)
