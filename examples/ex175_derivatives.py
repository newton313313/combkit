"""
範例 175：割線放大鏡與可微記分板（Apostol《Mathematical Analysis》第 5 章）。
左：x² 在 c = 1，割線 x = 2, 3/2, 11/10, 101/100 的斜率 3, 5/2, 21/10, 201/100 → 2，最後畫切線；
右上：x² 在 1 附近放大（±1、±1/4、±1/16）越來越像直線；右下：|x| 在 0 怎麼放大都是角。
最後是可微記分板（7 個函數 × 在 0 連續、f'(0)、f' 在 0 連續）。
先算、assert、再畫。完整的第 5 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\（A501–A508）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex175_derivatives.py DerivativeLens --tile 480
"""
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import derivatives as DV                             # noqa: E402
from combkit.draw import derivatives_draw as DD                   # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


class DerivativeLens(Scene):
    def construct(self):
        assert DV.R501["slopes"] == [Fr(3), Fr(5, 2), Fr(21, 10), Fr(201, 100)]
        sl = DD.SecantLens(lambda x: x * x, (0, 2.5, 0.5), (0, 5, 1), 1, width=5.5, height=4.2, df=lambda x: 2 * x).shift(3.4 * LEFT + 0.2 * UP)
        secs = [sl.secant(x) for x in DV.R501["xs"]]
        assert [round(s.slope, 9) for s in secs] == [float(v) for v in DV.R501["slopes"]]
        top = VGroup(*[sl.zoom_box(h, size=1.5) for h in (1.0, 0.25, 0.0625)]).arrange(RIGHT, buff=0.3).move_to(3.6 * RIGHT + 1.45 * UP)
        bot = VGroup(*[DD.zoom_box(abs, 0, h, size=1.5) for h in (1.0, 0.25, 0.0625)]).arrange(RIGHT, buff=0.3).move_to(3.6 * RIGHT + 1.35 * DOWN)
        assert_in_frame(sl, top, bot)
        self.play(FadeIn(sl), run_time=0.8)
        self.play(ShowCreation(secs[0]))
        for s in secs[1:]:
            self.play(Transform(secs[0], s), run_time=0.5)
        self.play(ShowCreation(sl.tangent()))
        self.play(FadeIn(top), FadeIn(bot))
        self.wait(0.8)
        self.play(*[FadeOut(m) for m in self.mobjects])
        db = DD.DiffBoard().scale(0.95)
        cells = sum(DV.DIFF_STAGES.values(), [])
        assert len(cells) == 21
        assert_in_frame(db)
        self.play(FadeIn(db))
        self.play(db.fill_anim(cells), run_time=2)
        self.play(ShowCreation(db.row_box("x2sin", ORANGE)))
        self.wait(1.0)
