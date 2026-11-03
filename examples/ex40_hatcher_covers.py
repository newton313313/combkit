"""
範例 40：8 字 S¹∨S¹ 的覆疊圖往下投影，讀出子群的基（Hatcher《Algebraic Topology》§1.3 p. 58；hatcher_at 的 A111、A115）

`combkit.at_pi1.BOOK_COVERS[k]` 是書上表裡第 k 個覆疊（a、b 兩個置換）；`schreier_basis()` 用極大樹讀出子群 H 的自由基，
基的個數 ＝ 1 + n(2 − 1)（Schreier 秩公式，n ＝ 葉數）；`cover_layout(k)` 給畫圖用的頂點座標與書上的基（TeX）。
`combkit.draw.at_draw.CoverGraph` 畫有向的 a／b 邊，`set_project(t)` 把它連續投影到 8 字；`Pi1Badge` 是右上角的 π₁ 牌子。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex40_hatcher_covers.py HatcherCoversExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import at_pi1 as AP
from combkit.draw import at_draw as AD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

KS = (1, 2, 5, 6)
CENTERS = ((-4.8, 1.0), (-1.6, 1.0), (1.6, 1.0), (4.8, 1.0))


def check():
    """每個覆疊：連通、葉數 n、Schreier 基的個數 ＝ 1 + n（兩種算法：極大樹 vs 秩公式）；(1)(2)(5)(6) 都是正規覆疊。"""
    out = []
    for k in KS:
        C = AP.BOOK_COVERS[k]
        basis = C.schreier_basis()
        assert C.is_connected() and len(basis) == 1 + C.n == AP.schreier_rank(C.n, 2), (k, basis)
        assert C.is_normal()
        out.append((k, C.n, AP.cover_layout(k, 3)))
    return out


class HatcherCoversExample(ChuScene):
    def construct(self):
        data = check()
        self.show_header("8 字的覆疊圖")
        badge = AD.Pi1Badge(r"\langle a,b\rangle", "8 字")
        eight_c = np.array([0.0, -1.9, 0.0])
        graphs, labels = [], []
        for (k, n, L), (x, y) in zip(data, CENTERS):
            g = AD.CoverGraph(L["pos"], L["edges"], L["base"], center=np.array([x, y, 0.0]), scale=0.75,
                              eight_center=eight_c, eight_size=0.55, labels=False)
            lab = VGroup(Tex(f"({k})", font_size=28),
                         Tex(r"\langle " + ",".join(L["basis"]) + r"\rangle", font_size=24),
                         Tex(f"n={n},\\ \\mathrm{{rank}}=1+n={1 + n}", font_size=24)).arrange(DOWN, buff=0.15)
            lab.next_to(np.array([x, y - 1.0, 0.0]), DOWN, buff=0.1)
            graphs.append(g)
            labels.append(lab)
        eight = AD.figure_eight(eight_c, 0.55)
        assert_in_frame(*graphs, *labels, eight, badge)
        self.play(FadeIn(badge), *[FadeIn(g) for g in graphs], run_time=1.0)
        self.say("每個頂點各有一進一出的 ", "$a$", " 邊與 ", "$b$", " 邊：都是 8 字的覆疊")
        self.play(*[FadeIn(l) for l in labels], run_time=1.0)
        self.say("極大樹以外的每條邊給子群的一個基元素：秩 ", "$1+n$")
        self.wait(1.5)
        tr = ValueTracker(0.0)
        for g in graphs:
            g.add_updater(lambda m, dt: m.set_project(tr.get_value()))
        self.play(FadeIn(eight), *[FadeOut(l) for l in labels], run_time=0.6)
        self.say("往下投影：每個頂點落到基點，邊疊到同名的圈上")
        self.play(tr.animate.set_value(1.0), run_time=3.0)
        for g in graphs:
            g.clear_updaters()
        self.say("葉數 ＝ 子群的指數，", "$p_*$", " 是單射")
        self.wait(1.0)
