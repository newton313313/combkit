"""
範例 196：Motion Prompt 第二批效果（combkit.draw.motion_fx）：#004 畫線、#136 線條顫動、#002 依序長出、#023 故障、#138 百葉窗。
效果來源 Motion Prompt（MIT License (c) 2026 Shohei Ohtaki，https://showheyohtaki.github.io/motion-prompt/）。
完整的用法見 walk017\\LecNew\\lec03\\animation（第 3 講恐怖動畫）。

在 examples/ 資料夾裡執行：
    manimgl ex196_motion_fx2.py MotionFx2Example -w -m
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F403

from combkit.draw import motion_fx as MF  # noqa: E402

# 標準常態密度的峰值 1/√(2π)
PEAK = 1 / math.sqrt(2 * math.pi)
assert abs(PEAK - 0.39894) < 1e-5


class MotionFx2Example(Scene):
    def construct(self):
        title = Text("Central Limit Theorem", font_size=56).to_edge(UP, buff=0.6)
        self.add(title)
        self.play(MF.Glitch(title, steps=5))                     # #023
        ax = Axes((-4, 4, 1), (0, 0.45, 0.1), width=8, height=3).shift(DOWN * 0.8)
        bell = ax.get_graph(lambda z: math.exp(-z * z / 2) / math.sqrt(2 * math.pi), x_range=(-4, 4, 0.02))
        bell.set_stroke("#5EE6C8", 5)
        self.play(FadeIn(ax), MF.LineDraw(bell))                 # #004 畫出（筆尖黃點）
        MF.boil(bell)                                            # #136 不停顫動
        self.wait(2)
        MF.stop_boil(bell)
        bars = VGroup(*[Rectangle(width=0.45, height=h).set_fill(c, 1).set_stroke(width=0)
                        for h, c in zip((0.6, 1.1, 1.6, 2.1, 1.5, 0.9), ("#4C8DFF", "#FF6B6B", "#FFD54A", "#5EE6C8") * 2)])
        bars.arrange(RIGHT, buff=0.18, aligned_edge=DOWN).to_corner(DR, buff=0.6)
        self.play(MF.Stagger(bars))                              # #002
        self.play(MF.LineDraw(bell, erase=True))                 # #004 從起點擦掉
        self.play(MF.Blinds(opening=False, color="#1C1C1E"))     # #138 關上
        self.wait(0.5)
