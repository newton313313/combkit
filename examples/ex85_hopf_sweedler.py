"""
範例 85：Hopf 代數——對極公理的弦圖，與 Sweedler 四維 Hopf 代數 H4 的對極循環 x → −cx → −x → cx → x。
先算（解方程組求出唯一的對極）、assert，再畫。完整的 10 支影片、費曼式導讀與 GIF 學習頁在 manim\\projects\\hopf_alg。

在 examples/ 資料夾裡執行：
    manimgl ex85_hopf_sweedler.py HopfSweedlerExample -w -l
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F403

from combkit import hopf as HP  # noqa: E402
from combkit.draw.hopf_draw import ANTI, diagram_antipode, el_tex_str, mult_table, tensor_tex  # noqa: E402
from combkit.draw.scene_base import ChuScene  # noqa: E402

H = HP.sweedler()
S, RANK = H.solve_antipode()
assert H.is_hopf() and RANK == 16 and HP.close(S, H.S) and H.S_order() == 4
CYCLE = [H.el("x")]
for _ in range(4):
    CYCLE.append(H.antipode(CYCLE[-1]))
assert [el_tex_str(H, v) for v in CYCLE] == ["x", "-cx", "-x", "cx", "x"]


class HopfSweedlerExample(ChuScene):
    def construct(self):
        self.show_header("Sweedler 的四維 Hopf 代數")
        table = mult_table(H, cell=0.62).to_edge(LEFT, buff=0.8)
        dx = tensor_tex(H, H.comul(H.el("x")), 34).next_to(table, RIGHT, buff=0.9).shift(UP * 1.2)
        dx = VGroup(Tex(r"\Delta x=", font_size=34), dx).arrange(RIGHT, buff=0.15).move_to(dx)
        self.play(FadeIn(table), run_time=1.0)
        self.say("乘法表：", "$xc=-cx$", "，不交換", wait=1.2)
        self.play(Write(dx))
        self.say("$\\Delta x=c\\otimes x+x\\otimes 1$", "：不餘交換", wait=1.2)
        diag = diagram_antipode().scale(0.55).next_to(dx, DOWN, buff=0.6)
        self.play(FadeIn(diag))
        self.say("對極公理：16 個未知數、秩 16，解唯一", wait=1.5)
        self.clear_stage()
        spots = [np.array([-1.8, 1.0, 0]), np.array([1.8, 1.0, 0]), np.array([1.8, -1.4, 0]), np.array([-1.8, -1.4, 0])]
        ring = VGroup(*[Tex(el_tex_str(H, v), font_size=48).move_to(p) for v, p in zip(CYCLE[:4], spots)])   # 順時針一圈
        arrows = VGroup(*[Arrow(ring[k].get_center(), ring[(k + 1) % 4].get_center(), buff=0.5).set_color(ANTI)
                          for k in range(4)])
        self.play(FadeIn(ring[0]))
        for k in range(4):
            self.play(GrowArrow(arrows[k]), FadeIn(ring[(k + 1) % 4]) if k < 3 else Indicate(ring[0]), run_time=0.8)
        self.say("$S$", " 走四步才回來：", "$S^2\\neq\\mathrm{id}$", wait=2.0)
