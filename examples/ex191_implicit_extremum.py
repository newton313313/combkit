"""
範例 191：Jacobian 不為零、駐點分類表與 Lagrange 乘數（Apostol《Mathematical Analysis》第 13 章 Implicit Functions and Extremum Problems）。
左：z² 把以 a = (1, 1) 為中心、半徑 1/2 的圓盤映過去，像裡含一個以 f(a) 為中心、半徑 m/2 的小球（Thm 13.2，m = √2 − 1/4）；
接著 e^z 把長條 −1 ≤ x ≤ 1、−π ≤ y ≤ π 捲成圓環（J = e^{2x} 處處不為 0，卻不是一對一）；
再來 x³ − 3x + y³ − 3y 的色塊圖與駐點分類表（A、B、C、Δ = AC − B²）；最後橢圓 5x² + 4xy + 2y² = 1 上 x² + y² 的極值：等高圓與橢圓相切、∇f ∥ ∇g。
先算、assert、再畫。完整的第 13 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\（A1301–A1307）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex191_implicit_extremum.py ImplicitDemo --tile 480
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import implicit_extremum as IM                       # noqa: E402
from combkit.draw import implicit_extremum_draw as IMD            # noqa: E402
from combkit.draw import multivariable_calculus_draw as MVD       # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


class ImplicitDemo(Scene):
    def construct(self):
        r = IM.R1302
        assert abs(r["m"] - (math.sqrt(2) - 0.25)) < 1e-6 and all(d < r["r"] for _, _, d in r["pre"].values())
        wp = MVD.WarpPair(((0, 2, 0.5), (0, 2, 0.5)), ((-2, 2, 1), (0, 4, 1)), size=3.0, gap=1.6).shift(0.2 * UP)
        bi = IMD.ball_image(wp, IM.f_sq, r["a"], r["r"], r["m"])
        assert_in_frame(wp)
        self.play(FadeIn(wp))
        self.play(FadeIn(bi.ball), ShowCreation(bi.edge), FadeIn(bi.center_dot))
        self.play(ShowCreation(bi.img_edge), FadeIn(bi.img_dot), run_time=1.2)
        self.play(ShowCreation(bi.m_seg), FadeIn(bi.T))
        self.wait(0.5)
        self.play(*[FadeOut(m) for m in self.mobjects])

        assert max(abs(u - v) for u, v in zip(*r["exp_same"])) < 1e-12
        L = MVD.FieldPlane((-1, 1, 1), (-4, 4, 2), width=1.6, height=4.8).shift(3.5 * LEFT)
        R = MVD.FieldPlane((-3, 3, 1), (-3, 3, 1), width=4.8, height=4.8).shift(2.0 * RIGHT)
        lines = IMD.rect_lines(-1, 1, -math.pi, math.pi, 4, 8)
        assert_in_frame(VGroup(L, R))
        self.play(FadeIn(L), FadeIn(R))
        self.play(ShowCreation(IMD.map_lines(L, None, lines, MVD.F_COLOR)))
        self.play(ShowCreation(IMD.map_lines(R, IM.f_exp, lines)), run_time=1.5)
        self.wait(0.5)
        self.play(*[FadeOut(m) for m in self.mobjects])

        cub = IM.R1306["cub"]
        assert cub[(1, 1)]["kind"] == "min" and cub[(-1, -1)]["kind"] == "max" and cub[(1, -1)]["kind"] == "saddle"
        pl = MVD.FieldPlane((-2, 2, 1), (-2, 2, 1), width=4.4, height=4.4).shift(3.6 * LEFT)
        heat = pl.heat(IM.f_cubic, n=40, vmin=-4, vmax=4)
        dots = VGroup(*[pl.dot(p, IMD.KIND[d["kind"]][1], 0.08) for p, d in cub.items()])
        rows = [[rf"({p[0]},{p[1]})", str(d["A"]), str(d["B"]), str(d["C"]), str(d["D"]), IMD.kind_mark(d["kind"])] for p, d in cub.items()]
        tb = IMD.InfoTable([r"\mathbf a", "A", "B", "C", r"\Delta", "判別"], rows, [1.4, 0.8, 0.8, 0.8, 1.0, 1.2]).shift(2.6 * RIGHT)
        assert_in_frame(VGroup(pl, tb))
        self.play(FadeIn(pl), FadeIn(heat))
        self.play(FadeIn(dots), FadeIn(tb.grid), FadeIn(tb.head))
        for row in tb.body:
            self.play(FadeIn(row), run_time=0.5)
        self.wait(0.5)
        self.play(*[FadeOut(m) for m in self.mobjects])

        e = IM.R1307
        assert abs(IM.q_ell(*e["p_long"]) - 1) < 1e-12 and abs(e["t"][0] - 1) < 1e-9 and abs(e["t"][1] - 6) < 1e-9
        pl = MVD.FieldPlane((-1, 1, 0.5), (-1, 1, 0.5), width=5.0, height=5.0)
        lp = IMD.lagrange_pic(pl, lambda x, y: x * x + y * y, lambda x, y: IM.q_ell(x, y) - 1, [e["semi"][1] ** 2, 0.4, 0.7, 1.0],
                              [e["p_long"], e["p_short"]], lambda x, y: (2 * x, 2 * y), lambda x, y: (10 * x + 4 * y, 4 * x + 4 * y), 0.12)
        assert_in_frame(pl)
        self.play(FadeIn(pl), ShowCreation(lp.cons))
        self.play(ShowCreation(lp.levels), run_time=1.5)
        self.play(*[GrowArrow(a) for pair in lp.arrows for a in pair], FadeIn(lp.dots))
        self.wait(0.8)
