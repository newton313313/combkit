"""
範例 41：Klein 瓶的同調用三種方法算，答案都是 H_* = (ℤ, ℤ⊕ℤ₂, 0)（Hatcher《Algebraic Topology》§2.1–2.2；hatcher_at 的 A207、A209、A212）

`combkit.at_homology`：
- Δ-複形（`ex2_klein()`，四面體的邊兩兩黏合；`.homology()` 用自己寫的整數 Smith 標準形，`smith_sympy_diag` 可對照 sympy）；
- 胞腔鏈複形（`cw_klein()`：一個 0 胞腔、兩個 1 胞腔、一個 2 胞腔，d₂ 由黏貼的度數組成）；
- Mayer–Vietoris（`klein_mv()`：兩條 Möbius 帶，Φ(1) = (2, −2)，H₁ = coker Φ）。
每個群寫成「自由秩＋撓係數」（`HGroup(rank, torsion, …)`）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex41_hatcher_homology.py HatcherHomologyExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *

from combkit import at_homology as AH
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene
from combkit.draw.styles import zh


def group_tex(g) -> str:
    parts = ([r"\mathbb{Z}" if g.rank == 1 else rf"\mathbb{{Z}}^{{{g.rank}}}"] if g.rank else []) + \
            [rf"\mathbb{{Z}}_{{{t}}}" for t in g.torsion]
    return r"\oplus ".join(parts) if parts else "0"


def check():
    """三種算法的 H₀、H₁、H₂ 相同：(ℤ, ℤ⊕ℤ₂, 0)。回傳三列 (方法名, [H₀, H₁, H₂] 的 TeX)。"""
    delta = AH.ex2_klein().homology()[:3]
    cell = AH.cw_klein().homology()[:3]
    mv = AH.klein_mv()
    want = [(1, []), (1, [2]), (0, [])]
    for hs in (delta, cell):
        assert [(g.rank, list(g.torsion)) for g in hs] == want
    assert mv["phi"] == (2, -2) and mv["H1"] == (1, (2,)) and mv["H2"] == (0, ())
    rows = [("Δ-複形＋Smith 標準形", [group_tex(g) for g in delta]),
            ("胞腔鏈複形", [group_tex(g) for g in cell]),
            ("Mayer–Vietoris", [r"\mathbb{Z}", r"\mathbb{Z}\oplus\mathbb{Z}_{2}", "0"])]
    return rows


class HatcherHomologyExample(ChuScene):
    def construct(self):
        rows = check()
        self.show_header("Klein 瓶的同調：三種算法")
        head = VGroup(zh("方法", font_size=28), Tex("H_0", font_size=34), Tex("H_1", font_size=34), Tex("H_2", font_size=34))
        table = [head] + [VGroup(zh(name, font_size=26), *[Tex(t, font_size=32) for t in hs]) for name, hs in rows]
        xs = (-3.6, -0.4, 1.9, 4.2)
        for i, r in enumerate(table):
            for m, x in zip(r, xs):
                m.move_to(np.array([x, 1.6 - 1.0 * i, 0.0]))
        line = Line(LEFT * 5.2, RIGHT * 5.2).set_stroke(GREY_B, 1.5).move_to(UP * 1.1)
        assert_in_frame(*table, line)
        self.play(FadeIn(table[0]), ShowCreation(line))
        self.say("同一個空間，三條路：單純、胞腔、Mayer–Vietoris")
        for r in table[1:]:
            self.play(FadeIn(r, shift=0.2 * RIGHT), run_time=0.9)
            self.wait(0.6)
        box = SurroundingRectangle(VGroup(*[r[2] for r in table[1:]]), color=YELLOW, buff=0.15)
        self.play(ShowCreation(box))
        self.say("$H_1$", " 的 ", r"$\mathbb{Z}_2$", "：繞中心圓兩次就變成邊界")
        self.wait(1.0)
