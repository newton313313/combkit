"""
範例 155：Armstrong《Basic Topology》§7.5 曲面符號——雙環面 H(2) 剪開成八邊形 aba⁻¹b⁻¹cdc⁻¹d⁻¹，
同字母的邊同色、箭頭標方向；八個頂點全粘成一點 ⇒ χ = 1 − 4 + 1 = −2（`word_info`），π₁ 交換化 ℤ⁴（`pi1_ab`）。先算、assert、再畫。
完整的第 7 章動畫在 manim\\projects\\armstrong_bt\\codes\\scenes\\。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex155_basic_surf.py BasicSurfOctagon --tile 480
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import basic_surf as BS                              # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402

COL = {"a1": RED, "b1": BLUE, "a2": GREEN, "b2": GOLD}
NAME = {"a1": "a", "b1": "b", "a2": "c", "b2": "d"}


class BasicSurfOctagon(Scene):
    def construct(self):
        w = BS.word_H(2)
        info = BS.word_info(w)
        assert (info["V"], info["E"], info["chi"], info["orientable"], info["kind"]) == (1, 4, -2, True, ("H", 2, 0))
        ab = BS.pi1_ab(w)
        assert ab == [0, 0, 0, 0]
        R = 2.6
        # 順時針讀：角 k 在角度 112.5° − 45°·k
        P = [R * np.array([np.cos(np.radians(112.5 - 45 * k)), np.sin(np.radians(112.5 - 45 * k)), 0]) + LEFT * 2.2 for k in range(8)]
        edges = VGroup()
        for k, (l, e) in enumerate(w):
            a, b = P[k], P[(k + 1) % 8]
            if e == -1:
                a, b = b, a
            ln = Line(a, b).set_stroke(COL[l], 6)
            arr = Arrow(a + 0.38 * (b - a), a + 0.62 * (b - a), buff=0).set_color(COL[l])
            mid = (a + b) / 2
            lab = Tex(NAME[l]).set_color(COL[l]).move_to(mid + 0.42 * (mid - (LEFT * 2.2)) / np.linalg.norm(mid - LEFT * 2.2))
            edges.add(VGroup(ln, arr, lab))
        dots = VGroup(*[Dot(p, radius=0.08).set_color(WHITE) for p in P])
        sym = Tex(r"a\,b\,a^{-1}b^{-1}\,c\,d\,c^{-1}d^{-1}").scale(0.9).move_to(RIGHT * 3.6 + UP * 1.6)
        chi = Tex(rf"\chi = {info['V']} - {info['E']} + 1 = {info['chi']}").scale(0.9).next_to(sym, DOWN, buff=0.6)
        pi = Tex(r"\pi_1^{ab} = \mathbb{Z}^{" + str(len(ab)) + "}").scale(0.9).next_to(chi, DOWN, buff=0.6)
        assert_in_frame(edges, dots, sym, chi, pi)
        self.play(LaggedStart(*[ShowCreation(e[0]) for e in edges], lag_ratio=0.15), run_time=2.5)
        self.play(*[FadeIn(VGroup(e[1], e[2])) for e in edges], FadeIn(dots), Write(sym))
        self.play(*[d.animate.set_color(YELLOW) for d in dots], Write(chi))
        self.play(Write(pi))
        self.wait(1.0)
