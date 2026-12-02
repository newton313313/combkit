"""
範例 179：變差計、有界變差記分板與內接折線（Apostol《Mathematical Analysis》第 6 章）。
左：sin 在 [0, 2π] 的分割 {0, π/2, 2π} → {0, 2π/3, 4π/3, 2π} → {0, π/2, π, 3π/2, 2π}，右邊直條的和 2 → 2√3 → 4（細分只升不降，4 = V_f）；
接著有界變差記分板（7 個函數 × 在 [0,1] 連續、f' 有界、有界變差）；最後是自交曲線 (t² − 1, t³ − t) 的內接折線（6 段長 7.0854，弧長 7.2378）。
先算、assert、再畫。完整的第 6 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\（A601–A606）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex179_bounded_variation.py VariationMeterDemo --tile 480
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import bounded_variation as BV                       # noqa: E402
from combkit.draw import bounded_variation_draw as BD             # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


class VariationMeterDemo(Scene):
    def construct(self):
        assert BV.SIN_SUMS[2:] == [2.0, 2 * math.sqrt(3), 4.0]
        vm = BD.VariationMeter(math.sin, (0, 7, 1), (-1, 1, 0.5), width=7.5, height=3.6).shift(1.6 * LEFT + 0.3 * UP)
        vm.fit_meter(4.5)
        assert_in_frame(vm)
        self.play(FadeIn(vm), run_time=0.8)
        last = None
        for (_, P), s in zip(BV.SIN_PARTS[2:], BV.SIN_SUMS[2:]):
            pg, mt = vm.partition(P), vm.meter(P)
            assert abs(pg.sum - s) < 1e-9 and abs(mt.sum - s) < 1e-9
            assert_in_frame(vm, mt)
            self.play(*([FadeOut(last)] if last else []), FadeIn(pg), FadeIn(mt))
            last = VGroup(pg, mt)
        self.wait(0.6)
        self.play(*[FadeOut(m) for m in self.mobjects])

        bb = BD.BVBoard().scale(0.95)
        bb.fill_now(BV.BV_STAGES["A602"])
        assert_in_frame(bb)
        self.play(FadeIn(bb))
        self.play(bb.fill_anim(BV.BV_STAGES["A604"] + BV.BV_STAGES["A606"]))
        self.wait(0.6)
        self.play(FadeOut(bb))

        lp = BV.LOOP
        pp = BD.PathPlot(BV.loop_X, BV.loop_Y, (lp["t0"], lp["t1"]), (-1, 1.5, 0.5), (-2, 2, 1), width=4.2, height=4.6)
        poly = pp.polygon(lp["P6"])
        assert abs(poly.length - lp["poly"][1]) < 1e-9 and abs(lp["L"] - 7.2378344306) < 1e-9
        assert_in_frame(pp)
        self.play(FadeIn(pp))
        self.play(ShowCreation(poly))
        self.wait(0.8)
