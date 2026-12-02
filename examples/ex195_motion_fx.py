"""
範例 195：Motion Prompt 的動態效果搬進 ManimGL（combkit.draw.motion_fx）。
標題解碼（#129）→ 公式板重重落下、畫面震動（#024）→ ⟨|X_100|⟩ 衝到 7.96 定住（#007）→ 心跳（#125）。
效果來源 Motion Prompt（MIT License (c) 2026 Shohei Ohtaki，https://showheyohtaki.github.io/motion-prompt/）。

在 examples/ 資料夾裡執行：
    manimgl ex195_motion_fx.py MotionFxExample -w -m
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F403

from combkit.draw.motion_fx import CountUp, ImpactDrop, Pulse, Scramble, heart  # noqa: E402

MEAN_ABS_100 = 7.9589                    # ⟨|X_100|⟩（±1 漫步，精確值 7.95892…，walk017 LecNew lec02 已和 Sage 對照）
assert abs(MEAN_ABS_100 - (2 * 100 / math.pi) ** 0.5) < 0.03


class MotionFxExample(Scene):
    def construct(self):
        anim = Scramble("RANDOM WALK", font_size=80)
        anim.mobject.move_to(UP * 2.4)
        self.play(anim)
        self.wait(0.5)
        slab = VGroup(RoundedRectangle(width=6.4, height=1.5, corner_radius=0.25).set_fill("#FFD54A", 1).set_stroke(width=0),
                      Tex(r"\sigma_N=\sigma\sqrt N", font_size=64).set_color("#14213D"))
        slab[1].move_to(slab[0])
        slab.move_to(DOWN * 0.1)
        floor = Line(LEFT * 7.5, RIGHT * 7.5).set_stroke("#2A3A6B", 6).next_to(slab, DOWN, buff=0.0)
        self.add(floor)
        self.play(ImpactDrop(slab, frame=self.frame))
        self.wait(0.6)
        self.play(FadeOut(VGroup(slab, floor)))
        lab = Tex(r"\langle |X_{100}|\rangle=", font_size=60)
        num = DecimalNumber(0, num_decimal_places=2, font_size=72)
        row = VGroup(lab, num).arrange(RIGHT, buff=0.25).shift(DOWN * 0.2 + LEFT * 0.6)
        num.next_to(lab, RIGHT, buff=0.25)
        self.play(FadeIn(lab))
        self.play(CountUp(num, MEAN_ABS_100))
        self.wait(0.6)
        self.play(FadeOut(VGroup(lab, num)))
        h = heart(1.6, "#FF6B6B").shift(DOWN * 0.3)
        self.play(FadeIn(h, scale=0.5), run_time=0.4)
        self.play(Pulse(h, beats=3))
        self.wait(0.5)
