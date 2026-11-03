"""
範例 63：圓的 Mayer–Vietoris，連接同態給出鼓包 1-形式（tu_manifolds 的 T2602）

`combkit.tu_ch7`：U∩V = A ⊔ B 上的局部常數 (a, b)，d*(a, b) 是圓上支撐在交疊區的 1-形式。
dstar_form(a, b, θ) 給它的係數，dstar_num 數值積分；Fig. 26.2 的擺法、逆時針定向下 ∫ d*(a, b) = a − b。
先算、assert，再畫：覆蓋用 `combkit.draw.tdraw.CircleCover`，鼓包用 `circle_graph`（外凸為正）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex63_tu_bump_form.py TuBumpFormExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install -e 就不需要）

import numpy as np
from manimlib import *

from combkit import tu_ch7 as TC
from combkit.draw import tdraw as TD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    vals = {(a, b): TC.dstar_num(a, b) for a, b in ((1, 0), (0, 1), (1, 1))}
    for (a, b), v in vals.items():
        assert abs(v - (a - b)) < 1e-6
    return vals


class TuBumpFormExample(ChuScene):
    def construct(self):
        vals = check()
        self.show_header("範例 63  圓上的鼓包形式")
        c = np.array([-3.2, -0.2, 0])
        cover = TD.CircleCover(c, 1.5, font_size=27)
        g1 = TD.circle_graph(lambda a: TC.dstar_form(1, 0, a), c, 1.5, 0.25, color=TD.COLORS["form"], width=4, fill=0.3)
        g2 = TD.circle_graph(lambda a: TC.dstar_form(1, 1, a), c, 1.5, 0.25, color=TD.COLORS["form"], width=4, fill=0.3)
        e1 = Tex(r"\int_{S^1}d^*(a,b)=a-b", font_size=34).move_to(RIGHT * 3.0 + UP * 1.6)
        e2 = Tex(rf"d^*(1,0):\ \int={vals[(1, 0)]:.4f}", font_size=32).set_color(TD.COLORS["form"]).move_to(RIGHT * 3.0 + UP * 0.5)
        e3 = Tex(rf"d^*(1,1):\ \int={abs(vals[(1, 1)]):.4f}", font_size=32).set_color(TD.COLORS["form"]).move_to(RIGHT * 3.0 + DOWN * 0.4)
        assert_in_frame(cover, g1, g2, e1, e2, e3)
        self.say("兩段弧蓋住圓，交疊成 ", "$A$", "（上）、", "$B$", "（下）")
        self.play(FadeIn(cover), FadeIn(e1), run_time=1.2)
        self.wait(1.0)
        self.say("在 ", "$A$", " 上取 1、", "$B$", " 上取 0：", "$d^*$", " 給出鼓包，積分 1")
        self.play(FadeOut(cover.U), FadeOut(cover.V), FadeOut(cover.tags), FadeIn(g1), FadeIn(e2), run_time=1.6)
        self.wait(1.2)
        self.say("常值 ", "$(1,1)$", "：一上一下抵消，積分 0，是恰當形式")
        self.play(FadeOut(g1), FadeIn(g2), FadeIn(e3), run_time=1.6)
        self.wait(1.5)
