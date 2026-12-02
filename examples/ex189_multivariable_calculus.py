"""
範例 189：色塊圖、網格變形與「可微嗎」記分板（Apostol《Mathematical Analysis》第 12 章 Multivariable Differential Calculus）。
左：xy²/(x² + y⁴) 的色塊圖：每條過原點的直線上都往 0 走（方向導數都存在），沿拋物線 x = y² 卻恆為 1/2（不連續）；
接著 z² = (x² − y², 2xy) 在 (1, 1) 附近的小方格：映過去是彎的、用 Jacobian [[2, −2], [2, 2]] 映過去是平行四邊形，兩者幾乎重合；
最後「可微嗎」記分板（5 個函數 × 偏導都存在、方向導數都存在、連續、可微、偏導連續、D₁,₂f = D₂,₁f）。
先算、assert、再畫。完整的第 12 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\（A1201–A1208）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex189_multivariable_calculus.py MultivarDemo --tile 480
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import multivariable_calculus as MV                  # noqa: E402
from combkit.draw import multivariable_calculus_draw as MVD       # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


class MultivarDemo(Scene):
    def construct(self):
        assert all(abs(v - 0.5) < 1e-12 for v in MV.R1202["parab_on"].values())
        assert MV.R1202["parab_dd"][(1, 2)] == 4.0
        pl = MVD.FieldPlane((-1, 1, 0.5), (-1, 1, 0.5), width=4.6, height=4.6).shift(0.2 * DOWN)
        heat = pl.heat(MV.f_parab, n=44, vmin=-0.5, vmax=0.5)
        rays = VGroup(*[pl.ray((0, 0), u, -1, 1) for u in ((1, 1), (1, -0.5), (0.3, 1))])
        par = pl.param(lambda t: t * t, lambda t: t, -1, 1, MVD.GRAD_COLOR)
        assert_in_frame(pl)
        self.play(FadeIn(pl), FadeIn(heat), run_time=1.0)
        self.play(ShowCreation(rays), run_time=1.0)
        self.play(ShowCreation(par), run_time=1.2)
        self.wait(0.5)
        self.play(*[FadeOut(m) for m in self.mobjects])

        r = MV.R1204
        assert r["J"] == [[2.0, -2.0], [2.0, 2.0]]
        wp = MVD.WarpPair(((0, 2, 0.5), (0, 2, 0.5)), ((-1, 1, 0.5), (0, 3, 0.5)), size=3.0, gap=1.6).shift(0.15 * UP)
        assert_in_frame(wp)
        self.play(FadeIn(wp))
        self.play(ShowCreation(wp.src_grid(r["c"], 0.3, 6)))
        self.play(ShowCreation(wp.img_grid(MV.f_sq, r["c"], 0.3, 6)), ShowCreation(wp.lin_grid(r["J"], r["c"], MV.f_sq(*r["c"]), 0.3, 6)), run_time=1.5)
        self.play(*[GrowArrow(a) for a in wp.vec_pair(r["c"], r["v"], MV.f_sq, r["J"])])
        self.wait(0.5)
        self.play(*[FadeOut(m) for m in self.mobjects])

        bd = MVD.MVBoard().scale(0.78)
        bd.fill_now(MV.MV_STAGES["A1202"] + MV.MV_STAGES["A1203"])
        assert_in_frame(bd)
        self.play(FadeIn(bd))
        self.play(bd.fill_anim(MV.MV_STAGES["A1207"]))
        self.play(ShowCreation(bd.row_box("wiggle")), ShowCreation(bd.row_box("mixed", RED)))
        self.wait(0.8)
