"""
範例 173：ε–δ 遊戲台與收縮的蛛網圖（Apostol《Mathematical Analysis》第 4 章）。
左：x² 在 p = 2，對手出 ε = 1/2（青色帶子）；先試 δ = 1/2 會跑出帶子（紅），δ = min(1, ε/5) = 1/10 就全在帶子裡（綠）。
右：習題 4.68(b) 的收縮 f(x) = (x + 2/x)/2（α = 1/2），從 1 出發 1, 3/2, 17/12, 577/408 → √2，誤差 ≤ 2⁻ⁿ。
先算、assert、再畫。完整的第 4 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\（A401–A408）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex173_limits_continuity.py LimitsEpsDelta --tile 480
"""
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import limits_continuity as ML                       # noqa: E402
from combkit.draw import limits_continuity_draw as LD             # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


class LimitsEpsDelta(Scene):
    def construct(self):
        eps = ML.R403["eps"]
        assert ML.delta_rule_sq(eps) == Fr(1, 10) and ML.NEWTON[:4] == [Fr(1), Fr(3, 2), Fr(17, 12), Fr(577, 408)]
        st = LD.EpsDeltaStage(lambda x: x * x, (0, 3, 1), (0, 8, 2), 2, 4, width=5.6, height=4.6).shift(3.2 * LEFT)
        bad, good = st.verdict(Fr(1, 2), eps), st.verdict(ML.delta_rule_sq(eps), eps)
        assert not bad.ok and good.ok
        ax = LD.plot_axes((0, 2, 0.5), (0, 2, 0.5), width=4.6, height=4.6).shift(3.4 * RIGHT)
        f = lambda x: (x + 2 / x) / 2
        g = LD.curve(ax, f, 0.75, 2, ylim=(0, 2))
        diag = LD.curve(ax, lambda x: x, 0, 2, color=GREY_B, width=2)
        cw = LD.cobweb(ax, f, 1, 3)
        assert_in_frame(st, ax)
        self.play(FadeIn(st), FadeIn(st.band(eps)), run_time=0.8)
        w = st.window(Fr(1, 2))
        self.play(FadeIn(w), ShowCreation(bad))
        self.play(Transform(w, st.window(ML.delta_rule_sq(eps))), Transform(bad, good))
        self.play(FadeIn(ax), ShowCreation(g), ShowCreation(diag), run_time=0.8)
        self.play(LaggedStart(*[ShowCreation(s) for s in cw.steps], lag_ratio=0.6), run_time=2)
        self.wait(1.0)
