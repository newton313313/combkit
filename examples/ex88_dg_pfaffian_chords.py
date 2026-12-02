"""
範例 88：Pfaffian 的完美配對弦圖（tu_dg 的 G2503，Tu《Differential Geometry》§25.3）

`combkit.dg_core`：perfect_matchings(n) 列出 {0,…,n−1} 的全部完美配對與號 (−1)^{交叉數}；pf_terms(X) 給每個配對的乘積；pf(X) 是 Pfaffian。
4 階斜對稱 X（上三角依列填 1–6）：三種配對 +af、−be、+cd ＝ 6 − 10 + 12 ＝ 8，det X ＝ 64 ＝ 8²（Problem 25.2）。
6 點有 15 種配對；上三角依列填 1–15 時 Pf ＝ 256。
`combkit.draw.artkit`（第 5 章元件）：ChordDiagram（弦組 + 交叉亮點，+ 金、− 紫）、ChordDiagram.grid（全部配對的小弦圖）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex88_dg_pfaffian_chords.py DgPfaffianChordsExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install -e 就不需要）

import numpy as np
from manimlib import *

from combkit import dg_core as DG
from combkit.draw import artkit as AK
from combkit.draw.fulton_draw import assert_in_frame


def skew(n):
    """上三角依列填 1, 2, …，下三角取負。"""
    X = np.zeros((n, n))
    k = 1
    for i in range(n):
        for j in range(i + 1, n):
            X[i, j], X[j, i] = k, -k
            k += 1
    return X


def check():
    X4, X6 = skew(4), skew(6)
    terms = DG.pf_terms(X4)
    assert [round(s * v) for _, s, v in terms] == [6, -10, 12]
    assert DG.near(DG.pf(X4), 8) and DG.near(np.linalg.det(X4), 64)
    assert len(DG.perfect_matchings(6)) == 15 and DG.near(DG.pf(X6), 256)
    return terms


class DgPfaffianChordsExample(AK.ArtScene):
    def construct(self):
        AK.begin(self, "ex88", "25.3", "斜對稱矩陣的 Pfaffian", "The Pfaffian of a Skew-Symmetric Matrix", "p. 230–232", hold=1.0)
        terms = check()
        cd = AK.ChordDiagram(4, center=(-4.2, 0.6, 0), radius=1.2)
        self.play(FadeIn(cd, scale=1.1), run_time=1.0)
        total, shown = 0, None
        for m, s, v in terms:
            total += s * v
            ch = cd.chords(m, s)
            val = Tex(rf"\mathrm{{Pf}}={round(total)}").scale(0.9).set_color(AK.ART["gold"]).move_to((-4.2, -1.4, 0))
            self.play(FadeIn(ch), FadeIn(val) if shown is None else Transform(shown, val), run_time=0.9)
            shown = shown or val
            self.wait(0.6)
            self.play(FadeOut(ch), run_time=0.4)
        self.say("三種配對：", "$6-10+12=8$", "，平方是 ", "$\\det=64$", wait=1.0)
        grid = AK.ChordDiagram.grid(6, center=(2.4, 0.1, 0), cols=5)
        note = Text("6 點有 15 種完美配對，Pf = 256", font_size=24).set_color(AK.ART["ink"]).next_to(grid, DOWN, buff=0.35)
        assert_in_frame(VGroup(cd, grid, note))
        self.play(LaggedStart(*[FadeIn(g, scale=1.15) for g in grid], lag_ratio=0.08), run_time=2.4)
        self.play(FadeIn(note, shift=0.2 * UP), run_time=0.8)
        self.say("交叉數偶取正、奇取負", wait=2.0)
        self.clear_stage()
        self.wait(0.5)
