"""
範例 187：階梯梯子、控制帶與「可積嗎」記分板（Apostol《Mathematical Analysis》第 10 章 The Lebesgue Integral）。
左：1/√x 在 (0, 1] 下方的階梯（N = 2, 4, 16, 256）一層一層往上爬，積分 1.207, 1.392, 1.666, 1.911 → 2（函數無界，上函數的積分卻有限）；
右：控制帶 0 ≤ (1 − x/n)ⁿ ≤ e^{−x}，n = 1, 2, 5, 20 的曲線都在帶子裡，∫ = n/(n + 1) → 1；
最後「可積嗎」記分板（8 個函數 × 瑕積分 ∫f、瑕積分 ∫|f|、Lebesgue、L²）：∫|f| 與 Lebesgue 兩欄一樣，L 與 L² 互不包含。
先算、assert、再畫。完整的第 10 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\（A1001–A1010）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex187_lebesgue_integral.py StepLadderDemo --tile 480
"""
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import lebesgue_integral as LB                       # noqa: E402
from combkit.draw import lebesgue_integral_draw as LBD            # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


class StepLadderDemo(Scene):
    def construct(self):
        f = lambda x: 1 / math.sqrt(x)  # noqa: E731
        sl = LBD.StepLadder((0, 1, 0.5), (0, 4, 1), width=4.6, height=3.0).shift(3.4 * LEFT + 0.3 * DOWN)
        dp = LBD.DomPlot((0, 6, 1), (0, 1, 0.5), width=5.0, height=3.0).shift(3.2 * RIGHT + 0.3 * DOWN)
        assert_in_frame(VGroup(sl, dp))
        self.play(FadeIn(sl), FadeIn(dp), ShowCreation(sl.curve(f, 0.0625, 1)), FadeIn(dp.band(lambda x: math.exp(-x), lower=False)), run_time=1)
        for N in (2, 4, 16, 256):
            st = sl.steps(f, 0, 1, N, decreasing=True)
            assert abs(st.value - LB.R1001["rsqrt"][N]) < 1e-12
            self.play(FadeIn(st), run_time=0.6)
        for n in (1, 2, 5, 20):
            assert n not in LB.R1004["dct_int"] or abs(LB.quad(LB.dct_seq(n), 0, n) - float(LB.R1004["dct_int"][n])) < 1e-10
            self.play(ShowCreation(dp.graph(LB.dct_seq(n), 0, min(n, 6))), run_time=0.5)
        self.wait(0.5)
        self.play(*[FadeOut(m) for m in self.mobjects])

        bd = LBD.IntBoard().scale(0.7)
        bd.fill_now(LB.LB_STAGES["A1002"] + LB.LB_STAGES["A1003"])
        assert_in_frame(bd)
        self.play(FadeIn(bd))
        self.play(bd.fill_anim(LB.LB_STAGES["A1005"] + LB.LB_STAGES["A1006"] + LB.LB_STAGES["A1010"]))
        self.play(ShowCreation(bd.col_box("impabs")), ShowCreation(bd.col_box("leb")))
        assert all(LB.LB_BOARD[(r, "impabs")][0] == LB.LB_BOARD[(r, "leb")][0] for r, _ in LB.LB_ROWS if r != "dirichlet")
        self.wait(0.8)
