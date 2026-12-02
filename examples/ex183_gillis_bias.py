"""
範例 183：向心偏置的一維走路與 (d, ε) 相圖（Gillis 1956〈Centrally biased discrete random walk〉）。
上：格點 −4…4，原點左右各 1/2；在 m = 2 往外 ½(1 − ε/2)（橘）、往內 ½(1 + ε/2)（綠）。ε = 1/3 時 γ_N（第 2N 步在原點）
用精確分數 DP 與超幾何級數兩法相等；下：(d, ε) 相圖，臨界曲線 ε = (d − 2)/(2d)，其上（綠）常返、其下（橘）暫態。
先算、assert、再畫。完整的英文動畫在 manim\\projects\\gillis_walk\\codes\\scenes56_en\\（B01–B08）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex183_gillis_bias.py GillisBiasDemo --tile 480
"""
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import gillis_bias as GB                             # noqa: E402
from combkit.draw import gillis_bias_draw as BD                   # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402
from combkit.draw.styles import zh                                # noqa: E402


class GillisBiasDemo(Scene):
    def construct(self):
        eps = Fr(1, 3)
        g = GB.gamma_exact(eps, 6)
        assert g == GB.gamma_hyper(eps, 6)                        # 兩種算法的 γ_0…γ_6 一致
        assert GB._p_out(eps, 2) == Fr(5, 12)                     # ½(1 − ε/2)
        assert [GB.eps_crit(d) for d in (1, 2, 3)] == [-0.5, 0.0, 1 / 6]

        title = zh("向心偏置走路（Gillis 1956）", font_size=34).to_edge(UP, buff=0.3)
        sl = BD.site_line(4, unit=0.95).shift(0.9 * UP)
        z = BD.zero_arrows(sl, font_size=28)
        r = BD.rule_arrows(sl, 2, r"\tfrac12\left(1-\tfrac{\epsilon}{2}\right)", r"\tfrac12\left(1+\tfrac{\epsilon}{2}\right)", font_size=28)
        r2 = BD.rule_arrows(sl, -2, r"\tfrac12\left(1-\tfrac{\epsilon}{2}\right)", r"\tfrac12\left(1+\tfrac{\epsilon}{2}\right)", font_size=28)
        gam = Tex(r"\epsilon=\tfrac13:\ \gamma_6=" + f"\\tfrac{{{g[6].numerator}}}{{{g[6].denominator}}}",
                  font_size=34).next_to(sl, DOWN, buff=1.2)
        assert_in_frame(VGroup(sl, z, r, r2, gam))             # 標題在安全範圍上方，不檢查
        self.play(FadeIn(title), FadeIn(sl))
        self.play(FadeIn(z), FadeIn(r), FadeIn(r2))
        self.play(FadeIn(gam))
        self.wait(0.8)
        self.play(FadeOut(VGroup(sl, z, r, r2, gam)))

        ax = BD.phase_axes(width=7.0, height=4.6).next_to(title, DOWN, buff=0.4)
        pf = BD.phase_fill(ax)
        rec = zh("常返", font_size=26, color=BD.IN_C).move_to(ax.c2p(6.5, 0.45))
        tra = zh("暫態", font_size=26, color=BD.OUT_C).move_to(ax.c2p(6.5, -0.4))
        crit = Tex(r"\epsilon_c=\frac{d-2}{2d}", font_size=28).set_color(BD.HOME).move_to(ax.c2p(3.2, 0.42))
        assert_in_frame(ax, pf, rec, tra, crit)
        self.play(FadeIn(ax))
        self.play(FadeIn(pf), FadeIn(rec), FadeIn(tra), FadeIn(crit))
        self.wait(1.0)
