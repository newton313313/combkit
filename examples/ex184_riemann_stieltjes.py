"""
範例 184：α 尺、數值刻度與「積分存在嗎」記分板（Apostol《Mathematical Analysis》第 7 章 Riemann–Stieltjes 積分）。
左：f = x、α = x² 在 [0, 1] 的 α 尺：上面是 x 的尺（等距 4 段），下面的橫軸是 u = α(x)（寬 1/16, 3/16, 5/16, 7/16），
中點和 21/32、上和 25/32、下和 17/32，右邊的數值刻度夾住 ∫x d(x²) = 2/3；接著 step3（在 1 跳 3）的 α 尺：尺上的一點在橫軸上變成寬 3 的一段；
最後是「積分存在嗎」記分板（8 對 (f, α) × 4 欄）。先算、assert、再畫。完整的第 7 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\（A701–A710）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex184_riemann_stieltjes.py StieltjesRulerDemo --tile 480
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import riemann_stieltjes as RS                       # noqa: E402
from combkit.draw import riemann_stieltjes_draw as RD             # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


class StieltjesRulerDemo(Scene):
    def construct(self):
        r = RS.R701
        assert (r["mid4"], r["left4"], r["right4"], r["I"]) == (RS.Fr(21, 32), RS.Fr(17, 32), RS.Fr(25, 32), RS.Fr(2, 3))
        ss = RD.StieltjesStrips(RS.ident, RS.sq, (0, 1, 0.25), (0, 1, 0.25), (0, 1, 0.25), width=6.0, height=3.2).shift(2.2 * LEFT + 0.7 * DOWN)
        P = r["P"]
        ts = RS.tags(P, "mid")
        st, mk = ss.strips(P, ts), ss.marks(P, ts)
        meter = RD.SumMeter((0, 1), height=4.0, step=0.25).shift(4.8 * RIGHT + 0.2 * DOWN)
        assert abs(st.sum - 21 / 32) < 1e-12
        assert_in_frame(VGroup(ss, meter))
        self.play(FadeIn(ss), FadeIn(meter), FadeIn(meter.target_line(r["I"], r"\tfrac23")), run_time=0.8)
        self.play(FadeIn(mk), FadeIn(st), FadeIn(meter.mark(st.sum, "S", RD.S_COLOR)))
        up = ss.strips(P, mode="upper", colors=[RD.U_COLOR])
        lo = ss.strips(P, mode="lower", colors=[RD.L_COLOR])
        assert abs(up.sum - 25 / 32) < 1e-12 and abs(lo.sum - 17 / 32) < 1e-12
        self.play(FadeOut(st), FadeIn(up), FadeIn(meter.mark(up.sum, "U", RD.U_COLOR)))
        self.play(FadeIn(lo), FadeIn(meter.mark(lo.sum, "L", RD.L_COLOR)))
        self.wait(0.6)
        self.play(*[FadeOut(m) for m in self.mobjects])

        P4 = RS.uniform(0, 2, 4)
        st3 = RD.StieltjesStrips(RS.f703, RS.step3, (0, 2, 0.5), (0, 3, 1), (0, 5, 1), width=5.0, height=3.2, jumps=[1]).shift(0.4 * DOWN)
        s3 = st3.strips(P4, RS.tags(P4))
        assert abs(s3.sum - float(RS.R703["step_sums"][4])) < 1e-12 and RS.R703["step_I"] == 6
        assert_in_frame(st3)
        self.play(FadeIn(st3), FadeIn(st3.marks(P4, RS.tags(P4))), FadeIn(s3))
        self.wait(0.6)
        self.play(*[FadeOut(m) for m in self.mobjects])

        bd = RD.RSBoard().scale(0.8)
        bd.fill_now(RS.RS_STAGES["A703"])
        assert_in_frame(bd)
        self.play(FadeIn(bd))
        self.play(bd.fill_anim(RS.RS_STAGES["A707"] + RS.RS_STAGES["A710"]))
        self.wait(0.8)
