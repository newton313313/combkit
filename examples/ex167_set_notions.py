"""
範例 167：定理 2.17 的對角線論證（Apostol《Mathematical Analysis》§2.13）——假設 (0,1) 的實數排成一列：
π−3、√2−1、e−2、1/2、1/3、φ−1、1/8、√3−1 的前 8 位小數；對角線 1,1,8,0,3,3,0,0 照「是 1 就改 2，否則改 1」
組出 y = 0.22111111…，和第 n 個數在第 n 位不同。右邊是 ℤ⁺×ℤ⁺ 的蛇形編號（(5,7) → 60）。先算、assert、再畫。
完整的第 2 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\（A201–A208）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex167_set_notions.py SetNotionsDiagonal --tile 480
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import set_notions as MS                             # noqa: E402
from combkit.draw import set_notions_draw as SD                   # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


class SetNotionsDiagonal(Scene):
    def construct(self):
        rows = MS.diag_rows(8)
        y = MS.diag_y(rows)
        assert "".join(r[i] for i, r in enumerate(rows)) == "11803300" and y == "22111111"
        assert MS.snake(5, 7) == 60 and MS.snake_inv(60) == (5, 7)
        dt = SD.DigitTable(rows, MS.DIAG_NAMES, font_size=26, cell=0.38, row_h=0.44).shift(3.0 * LEFT + 0.5 * UP)
        grid = SD.PairGrid(5, mode="snake", unit=0.8).shift(3.6 * RIGHT + 0.4 * UP)
        yr = dt.y_row(y)
        assert_in_frame(dt, grid, yr)
        self.play(FadeIn(dt), FadeIn(grid), run_time=0.8)
        for i in range(8):
            self.play(ShowCreation(dt.diag_box(i)), FadeIn(yr.ydigit[i]), run_time=0.35)
        self.play(FadeIn(yr.label), ShowCreation(grid.snake_path(15)), run_time=1.2)
        self.wait(1.0)
