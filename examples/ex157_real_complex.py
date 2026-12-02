"""
範例 157：定理 1.20 的數線放大鏡（Apostol《Mathematical Analysis》§1.16）——√2 的小數一位一位夾出來：
[1, 2] → [1.4, 1.5] → [1.41, 1.42] → [1.414, 1.415]，每層把區間切成 10 段、挑出含 √2 的那段（4、1、4、2）。
右上角的公理記分板：ℚ 守住前九條，卡在第 10 條（完備性）。先算、assert、再畫。
完整的第 1 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex157_real_complex.py RealComplexZoom --tile 480
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import real_complex as MN                            # noqa: E402
from combkit.draw import real_complex_draw as MD                  # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


class RealComplexZoom(Scene):
    def construct(self):
        assert MN.digits(("sqrt", 2), 4) == [1, 4, 1, 4, 2]
        assert MN.BOARD[("Q", 10)][0] == "no" and all(MN.BOARD[("Q", k)][0] == "yes" for k in range(1, 10))
        zl = MD.ZoomLadder(("sqrt", 2), n=4, width=8.0, top=1.8, gap=1.2).shift(1.2 * LEFT + 0.2 * DOWN)
        board = MD.AxiomBoard(rows=["Q", "R"], cell_w=0.34, cell_h=0.34, font_size=18).to_corner(UR, buff=0.3)
        assert_in_frame(zl, board)
        self.play(FadeIn(board), run_time=0.5)
        self.play(board.mark_anim([(s, k) for s in ("Q", "R") for k in range(1, 11)], lag_ratio=0.04), run_time=1.2)
        for k in range(4):
            parts = [FadeIn(zl.levels[k]), FadeIn(zl.digit_labels[k])]
            if k:
                parts.append(ShowCreation(zl.connectors[k - 1]))
            self.play(*parts, run_time=0.6)
            self.play(ShowCreation(zl.highlights[k]), run_time=0.4)
        self.wait(1.0)
