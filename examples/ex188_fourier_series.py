"""
範例 188：合成圖、頻譜條、Dirichlet 核對 Fejér 核與「收斂嗎」記分板（Apostol《Mathematical Analysis》第 11 章 Fourier Series and Fourier Integrals）。
左：方波 sign x 的部分和 s₁₅（黃，跳躍旁有 Gibbs 尖角，峰值 → (2/π)Si(π) ≈ 1.179）與 Fejér 平均 σ₁₅（粉紅，最大值 < 1）；右：係數 |b_k| 的頻譜條；
接著 Dirichlet 核 D₁₀（正負振盪）與 Fejér 核 K₁₀（恆正）；最後「收斂嗎」記分板（5 個情境 × Jordan、Dini、s_n 收斂、σ_n 收斂）。
先算、assert、再畫。完整的第 11 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\（A1101–A1110）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex188_fourier_series.py FourierSynthDemo --tile 480
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import fourier_series as FO                          # noqa: E402
from combkit.draw import fourier_series_draw as FOD               # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402

PI = math.pi


class FourierSynthDemo(Scene):
    def construct(self):
        assert FO.R1106["fejer_max"][11] < 1 < FO.R1106["partial_max"][11]
        sp = FOD.SynthPlot((-4, 4, 1), (-2, 2, 1), width=6.4, height=3.0).shift(2.6 * LEFT + 0.3 * DOWN)
        spec = FOD.Spectrum(FO.square_b, 15, width=3.4, height=2.0).shift(4.6 * RIGHT + 0.1 * DOWN)
        assert_in_frame(VGroup(sp, spec))
        self.play(FadeIn(sp), FadeIn(spec), run_time=0.8)
        self.play(ShowCreation(VGroup(sp.graph(FO.square, -PI, -0.001), sp.graph(FO.square, 0.001, PI))))
        self.play(ShowCreation(sp.partial(FO.square_b, 15)), run_time=1.2)
        self.play(ShowCreation(sp.fejer(FO.square_b, 15)), run_time=1.2)
        self.wait(0.5)
        self.play(*[FadeOut(m) for m in self.mobjects])

        kp = FOD.KernelPlot((-4, 4, 1), (-2, 12, 2), width=6.0, height=3.2)
        assert all(abs(v - PI / 2) < 1e-10 for v in FO.R1104["int_D"].values())
        assert_in_frame(kp)
        self.play(FadeIn(kp))
        self.play(ShowCreation(kp.dirichlet(10)), ShowCreation(kp.fejer(10)), FadeIn(kp.area(FO.fejer_kernel(10), -PI, PI)), run_time=1.5)
        self.wait(0.5)
        self.play(*[FadeOut(m) for m in self.mobjects])

        bd = FOD.FOBoard().scale(0.8)
        bd.fill_now(FO.FO_STAGES["A1105"])
        assert_in_frame(bd)
        self.play(FadeIn(bd))
        self.play(bd.fill_anim(FO.FO_STAGES["A1106"]))
        self.play(ShowCreation(bd.col_box("fejer")))
        self.wait(0.8)
