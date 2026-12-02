"""
範例 96：碗裡的跑-轉粒子——堆在碗邊還是碗底？熵產生多少？（Garcia-Millan & Pruessner, arXiv:2012.02900；walk017 延伸篇 R01–R08）

`combkit.rnt`（一維跑-轉粒子＋熱擴散＋諧振位能 V = kx²/2）。先算、assert，再畫：
    D = 0 的穩態 (G.4)：α = 2、w = k（ξ = w/k = 1）時指數 α/2k − 1 = +1、0、−0.5，
    P(0) = 0.7500（鐘形）、0.5000（均勻）、0.3183 = 1/π（U 形，堆在碗邊）；
    熵產生 (38) αw²/(D(k+α))：主例 w = k = 1、α = 2、D = 0.2 得 3.3333，比自由漂移擴散的 w²/D = 5 小。
`combkit.draw.rnt_draw`：bowl、particle_on_bowl（紅＝右行、藍＝左行）、poly。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex96_rnt_bowl.py RntBowlExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import rnt as RN
from combkit.draw import rnt_draw as RD
from combkit.draw.fulton_draw import assert_apart, assert_in_frame
from combkit.draw.scene_base import ChuScene

CASES = (0.5, 1.0, 2.0)                       # w = k，α = 2
P0 = ("0.7500", "0.5000", "0.3183")


def check():
    assert tuple(f"{RN.p_stat_d0(0.0, w, w, 2.0):.4f}" for w in CASES) == P0
    assert abs(RN.p_stat_d0(0.0, 2.0, 2.0, 2.0) - 1 / np.pi) < 1e-12
    xs = np.linspace(-0.999999, 0.999999, 200001)
    assert all(abs(np.trapz(RN.p_stat_d0(xs, w, w, 2.0), xs) - 1) < 2e-3 for w in CASES[:2])
    assert f"{RN.epr_total(w=1.0, k=1.0, alpha=2.0, D=0.2):.4f}" == "3.3333" and RN.epr_free(1.0, 0.2) == 5.0


class RntBowlExample(ChuScene):
    def construct(self):
        check()
        self.show_header("範例 96　碗裡的跑-轉粒子")
        bowl = RD.bowl(1.0, 1.6, 1.6, 1.2, np.array([-3.4, -1.6, 0]))
        parts = VGroup(*[RD.particle_on_bowl(x, s, 1.0, 1.6, 1.2, np.array([-3.4, -1.6, 0]))
                         for x, s in ((-1.2, 1), (-0.6, -1), (0.0, 1), (0.7, -1), (1.3, 1))])
        self.play(ShowCreation(bowl), LaggedStartMap(FadeIn, parts), run_time=1.5)
        self.say("紅＝右行、藍＝左行；碗越陡、轉身越慢，越會堆在碗邊", wait=1.5)
        panels, labels = VGroup(), VGroup()
        for j, (w, pos) in enumerate(zip(CASES, ((1.0, 1.6), (4.3, 1.6), (2.65, -0.9)))):
            ax = Axes(x_range=[-1.2, 1.2, 1], y_range=[0, 1.6, 0.8], width=2.6, height=1.6)
            ax.move_to(np.array([pos[0], pos[1], 0]))
            xs = np.linspace(-0.995, 0.995, 59)                       # ξ = w/k = 1，端點的 U 形尖峰可積但無界
            curve = RD.poly(ax, xs, np.minimum(RN.p_stat_d0(xs, w, w, 2.0), 1.55), ORANGE)   # U 形在 ±ξ 無界：截在軸的上緣
            lab = Tex(rf"w=k={w:g}:\ P(0)={P0[j]}", font_size=24).next_to(ax, DOWN, buff=0.1)
            panels.add(VGroup(ax, curve))
            labels.add(lab)
        assert_in_frame(bowl, parts, panels, labels)
        assert_apart(VGroup(bowl, parts), VGroup(panels, labels))
        self.play(LaggedStartMap(FadeIn, panels), LaggedStartMap(FadeIn, labels), run_time=2.0)
        self.say("$D=0$", "、", "$\\alpha=2$", "：鐘形、均勻、U 形", wait=2.0)
        epr = Tex(r"\dot S_i=\frac{\alpha w^2}{D(k+\alpha)}=3.3333<\frac{w^2}{D}=5", font_size=32).set_color(ORANGE)
        epr.to_edge(DOWN, buff=1.0)
        assert_in_frame(epr)
        self.play(Write(epr), run_time=1.5)
        self.say("只要會轉身，跑-轉粒子就一直在產生熵", wait=2.0)
        self.wait(1.0)
