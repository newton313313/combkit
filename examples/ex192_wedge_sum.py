"""
範例 192：楔和 S¹∨S¹（8 字）上的迴圈 aba⁻¹b⁻¹ 提升到 F₂ 的 Cayley 樹——終點不是起點，所以 ab ≠ ba。
先算、assert，再畫。完整的 10 支影片在 manim\\projects\\wedge_sum（配色 DONT_PANIC 用的是那邊的 theme.py）。

在 examples/ 資料夾裡執行：
    manimgl ex192_wedge_sum.py WedgeSumExample -w -l
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F403

from combkit import wedge_sum as W  # noqa: E402
from combkit.draw import wedge_sum_draw as WD  # noqa: E402
from combkit.draw.scene_base import ChuScene  # noqa: E402

assert W.reduce("abAB") == "abAB" and W.lift_path("abBA")[-1] == ""
assert [W.ball_size(n) for n in range(4)] == [1, 5, 17, 53] == [len(W.tree_words(n)) for n in range(4)]
assert W.SANOV_COMM == (21, -8, 8, -3)


class WedgeSumExample(ChuScene):
    def construct(self):
        self.show_header("楔和：8 字上的迴圈提升到樹上")
        eight = WD.figure_eight(center=[-4.0, 0.3, 0], size=1.4)
        tree = WD.cayley_tree(depth=4, center=[2.2, 0.3, 0], L=1.7)
        self.play(ShowCreation(eight), ShowCreation(tree), run_time=2)
        self.say("走 ", "$a, b, a^{-1}, b^{-1}$", "：樹上是右、上、左、下")
        self.play(ShowCreation(WD.lift_mob("abAB", center=[2.2, 0.3, 0], L=1.7)), run_time=3)
        self.play(FadeIn(Dot(WD.tree_point("abAB", [2.2, 0.3, 0], 1.7), radius=0.1, fill_color=WD.HI_C), scale=2))
        self.say("終點不是起點：", "$aba^{-1}b^{-1}\\neq 1$", "，所以 ", "$ab\\neq ba$")
        self.wait(2)
