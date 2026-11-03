"""
範例 45：緊集只碰到有限個胞腔、映射柱的徑向收縮（Hatcher《Algebraic Topology》附錄 PA.1、PA.18；hatcher_at 的 A901、A906）

`combkit.at_appendix.line_cells_met(a, b)`：實數線（整數是 0 胞腔、(k, k+1) 是 1 胞腔）上緊集 [a, b] 碰到的 0 胞腔與 1 胞腔；
`cyl_retract(u, s)`：從 (0, 2) 往正方形 I×I 打射線，把點 (u, s) 推到底邊或右邊——X×0∪A×I 是 X×I 的收縮核（Strøm：HEP 的判準）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex45_hatcher_appendix.py HatcherAppendixExample
"""
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *

from combkit import at_appendix as AApp
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def frac_tex(q) -> str:
    q = Fraction(q)
    return str(q.numerator) if q.denominator == 1 else r"\tfrac{%d}{%d}" % (q.numerator, q.denominator)


def check():
    """[-2.5, 3.2] 碰到 6 個 0 胞腔、7 個 1 胞腔；r(1/2, 1/2) = (2/3, 0)、r(9/10, 1/2) = (1, 1/3)。"""
    v, e = AApp.line_cells_met(-2.5, 3.2)
    assert (len(v), len(e)) == (6, 7)
    pts = [(Fraction(1, 2), Fraction(1, 2)), (Fraction(9, 10), Fraction(1, 2))]
    imgs = [AApp.cyl_retract(*p) for p in pts]
    assert imgs == [(Fraction(2, 3), 0), (1, Fraction(1, 3))]
    return (v, e), list(zip(pts, imgs))


class HatcherAppendixExample(ChuScene):
    def construct(self):
        (v, e), maps = check()
        self.show_header("附錄：有限個胞腔與徑向收縮")
        line = NumberLine(x_range=[-4, 5, 1], width=5.4, include_numbers=True, decimal_number_config=dict(num_decimal_places=0, font_size=20)).move_to(LEFT * 3.2 + UP * 1.2)
        seg = Line(line.n2p(-2.5), line.n2p(3.2), color=YELLOW, stroke_width=6)
        cnt = Tex(r"\#\text{0-cells}=%d,\ \#\text{1-cells}=%d" % (len(v), len(e)), font_size=30).next_to(line, DOWN, buff=0.6)
        sq = Square(side_length=2.0).move_to(RIGHT * 3.2 + DOWN * 0.6)
        src = Dot(sq.get_corner(DL) + UP * 4.0, color=WHITE)
        rays, rows = VGroup(), VGroup()
        for (u, s), (x, t) in maps:
            p = sq.get_corner(DL) + RIGHT * 2.0 * float(u) + UP * 2.0 * float(s)
            q = sq.get_corner(DL) + RIGHT * 2.0 * float(x) + UP * 2.0 * float(t)
            rays.add(DashedLine(src.get_center(), q, stroke_width=1.5, color=GREY_B), Arrow(p, q, buff=0.02, color=RED, stroke_width=4))
            rows.add(Tex(r"r(%s,%s)=(%s,%s)" % (frac_tex(u), frac_tex(s), frac_tex(x), frac_tex(t)), font_size=28))
        rows.arrange(DOWN, aligned_edge=LEFT, buff=0.2).next_to(sq, LEFT, buff=0.6).shift(DOWN * 0.3)
        assert_in_frame(line, cnt, sq, src, rays, rows)
        self.play(ShowCreation(line), ShowCreation(seg))
        self.play(Write(cnt))
        self.say("緊集只碰到有限個胞腔（命題 A.1）")
        self.wait(0.6)
        self.play(ShowCreation(sq), FadeIn(src))
        self.play(LaggedStartMap(ShowCreation, rays, lag_ratio=0.3), Write(rows))
        self.say("從 ", "$(0,2)$", " 打射線：正方形收縮到底邊與右邊")
        self.wait(1.2)
