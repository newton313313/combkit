"""
範例 44：Tor 類與 3 進整數（Hatcher《Algebraic Topology》§3.B E3B.4、§3.F；hatcher_at 的 A316、A324）

`combkit.at_cohomology_x.e3b4(m, n)`：兩個 Moore 空間 X = S¹∪ₘe²、Y = S¹∪ₙe² 的積；九個胞腔 eⁱ×eʲ 的鏈複形直接用 Smith 標準形算，
與 Künneth 公式（張量積＋Tor）逐維相同——H₃(X×Y) = Tor(ℤₘ, ℤₙ) = ℤ_gcd(m,n) 不是叉積。
`padic_residues(x, p, k)`：x 在 ℤ/pᵏ 的剩餘（-1 在 3 進整數裡是 …2222）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex44_hatcher_tor_padic.py HatcherTorPadicExample
"""
import sys
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *

from combkit import at_cohomology_x as ACx
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def group_tex(g) -> str:
    free, tors = g
    parts = [r"\mathbb{Z}"] * free + [r"\mathbb{Z}_{%d}" % t for t in tors]
    return r"\oplus".join(parts) if parts else "0"


def check():
    """E3B.4（m=4, n=6）：直接算＝Künneth；H₃ = ℤ₂ = Tor(ℤ₄, ℤ₆)；-1 ≡ 2, 8, 26, 80 (mod 3ᵏ)。"""
    d = ACx.e3b4(4, 6)
    assert d["groups"] == d["kunneth"]
    assert d["groups"][3] == (0, (gcd(4, 6),))
    res = ACx.padic_residues(-1, 3, 4)
    assert res == [3 ** k - 1 for k in range(1, 5)]
    return d, res


class HatcherTorPadicExample(ChuScene):
    def construct(self):
        d, res = check()
        self.show_header("Tor 類與 3 進整數")
        rows = VGroup(*[Tex(f"H_{i}(X\\times Y)=" + group_tex(g), font_size=32) for i, g in enumerate(d["groups"])])
        rows.arrange(DOWN, aligned_edge=LEFT, buff=0.22).move_to(LEFT * 3.2 + UP * 0.3)
        lab = Tex(r"X=S^1\cup_4e^2,\ Y=S^1\cup_6e^2", font_size=30).next_to(rows, UP, buff=0.35)
        box = SurroundingRectangle(rows[3], color=YELLOW, buff=0.08)
        pad = Tex(r"-1\equiv " + ",\\ ".join(str(r) for r in res) + r"\ (\mathrm{mod}\ 3^k)", font_size=32).move_to(RIGHT * 3.1 + UP * 0.6)
        digits = Tex(r"-1=\cdots 2222_{(3)}", font_size=36).next_to(pad, DOWN, buff=0.45)
        assert_in_frame(rows, lab, box, pad, digits)
        self.play(FadeIn(lab), LaggedStartMap(FadeIn, rows, lag_ratio=0.2))
        self.play(ShowCreation(box))
        self.say("$H_3=\\mathrm{Tor}(\\mathbb{Z}_4,\\mathbb{Z}_6)=\\mathbb{Z}_2$", "：不是叉積")
        self.wait(0.8)
        self.play(Write(pad))
        self.play(Write(digits))
        self.say("反向極限：每一層多知道一位 3 進數字")
        self.wait(1.2)
