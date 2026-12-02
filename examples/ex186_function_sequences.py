"""
範例 186：ε 管子、Schoenberg 的空間填充曲線、「交換極限嗎」記分板與收斂圓盤（Apostol《Mathematical Analysis》第 9 章 Sequences of Functions）。
左：x/(1 + nx²) 在 [−1, 1] 上 n = 1, 4, 16 一條一條進入寬 2ε 的帶子（sup 距離 1/(2√n)）；右：Schoenberg 曲線的前 3 項部分和塞滿正方形；
接著「交換極限嗎」記分板（7 個例子 × 逐點、均勻、均方、極限連續、積分、導數）；最後 Σ zⁿ/n 在 z = i 的部分和箭頭鏈走向 −log(1 − i)。
先算、assert、再畫。完整的第 9 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\（A901–A910）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex186_function_sequences.py UniformTubeDemo --tile 480
"""
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import function_sequences as FS                      # noqa: E402
from combkit.draw import function_sequences_draw as FD            # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


class UniformTubeDemo(Scene):
    def construct(self):
        tb = FD.Tube((-1, 1, 0.5), (-0.5, 0.5, 0.25), width=5.2, height=3.0).shift(3.3 * LEFT + 0.3 * DOWN)
        zero = lambda x: 0.0  # noqa: E731
        gaps = [tb.sup_gap(FS.e914(n), zero) for n in (1, 4, 16)]
        assert all(abs(g.value - FS.R905["sup914"][n]) < 1e-5 for g, n in zip(gaps, (1, 4, 16)))
        sb = FD.schoenberg(side=3.0, N=3).shift(3.6 * RIGHT + 0.3 * DOWN)
        assert FS.R903["f1c"] == Fr(5, 8) and FS.R903["f2c"] == Fr(3, 8)
        assert_in_frame(VGroup(tb, sb))
        self.play(FadeIn(tb), FadeIn(tb.band(zero, 0.15)), FadeIn(sb.square), run_time=0.8)
        for n, g in zip((1, 4, 16), gaps):
            self.play(ShowCreation(tb.graph(FS.e914(n))), FadeIn(g), run_time=0.7)
        self.play(ShowCreation(sb.curve), run_time=2)
        self.wait(0.5)
        self.play(*[FadeOut(m) for m in self.mobjects])

        bd = FD.SwapBoard().scale(0.8)
        bd.fill_now(FS.FS_STAGES["A901"] + FS.FS_STAGES["A902"])
        assert_in_frame(bd)
        self.play(FadeIn(bd))
        self.play(bd.fill_anim(FS.FS_STAGES["A905"] + FS.FS_STAGES["A906"]))
        self.play(ShowCreation(bd.col_box("unif")), ShowCreation(bd.col_box("deriv", RED)))
        self.wait(0.5)
        self.play(*[FadeOut(m) for m in self.mobjects])

        dv = FD.DiskView(1, unit=1.3)
        pth = dv.partial_path(lambda k: 0 if k == 0 else Fr(1, k), 1j, 16)
        assert abs(pth.end - FS.R907["lim_i"]) < 0.06
        assert_in_frame(dv)
        self.play(FadeIn(dv))
        self.play(LaggedStart(*[GrowArrow(a) for a in pth], lag_ratio=0.1), run_time=2)
        self.play(FadeIn(Dot(dv.pt(FS.R907["lim_i"]), radius=0.07).set_fill(ORANGE, 1)))
        self.wait(0.6)
