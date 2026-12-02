"""
範例 161：研究生的 Hatcher 第 1 章演示——S¹∨S¹ 的 n 葉連通覆蓋＝一對置換 (σ_a, σ_b) 生成可遞的群。

先算、assert（F₂ 中指數 n 的子群數：窮舉可遞置換對 / (n−1)! ＝ M. Hall 遞迴 ＝ 1, 3, 13, 71），再畫：n = 3 的幾個覆蓋圖
（紅邊＝a、藍邊＝b）與子群數表。調色盤「黑板與粉筆」來自 combkit.draw.hcore_draw（背景 #12201B）。正本：etudiant\\topics\\hatcher_ch01。

在 examples/ 資料夾裡執行：
    manimgl ex161_hatcher_covers.py HatcherCoversExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from manimlib import *

from combkit import hcore as H
from combkit.draw import hcore_draw as HD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

COUNTS = [1, 3, 13, 71]


def check():
    for n, c in enumerate(COUNTS, start=1):
        assert H.subgroup_count(n, "enum") == c == H.subgroup_count(n, "hall")
    return True


class HatcherCoversExample(ChuScene):
    def construct(self):
        check()
        self.camera.background_rgba = list(color_to_rgba("#12201B"))
        self.show_header("覆蓋就是一對置換")
        pairs = H.transitive_pairs(3)[:4]
        graphs = VGroup(*[HD.cover_graph(p, radius=0.8) for p in pairs]).arrange(RIGHT, buff=0.9).shift(UP * 1.2)
        self.play(LaggedStartMap(FadeIn, graphs, lag_ratio=0.25), run_time=2)
        self.say("每一對可遞的置換 ", "$(\\sigma_a,\\sigma_b)$", " 是一個 3 葉覆蓋")
        rows = VGroup(*[Tex(f"n={n}:\\ {c}").scale(0.8) for n, c in enumerate(COUNTS, start=1)])
        rows.arrange(RIGHT, buff=0.8).shift(DOWN * 1.4).set_color(HD.CHALK)
        assert_in_frame(VGroup(graphs, rows))
        self.play(Write(rows))
        self.say("$F_2$", " 中指數 ", "$n$", " 的子群：1、3、13、71（兩種算法一致）")
        self.wait(1.0)
