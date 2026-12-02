"""
範例 84：粉碎積 X∧Y = (X×Y)/(X∨Y)——有限集合的點陣先壓一次（(4−1)(3−1)+1 = 7），
再把正方形 I×I 的兩條「軸」壓成一點：基點在角落、邊上、中心，分別得到 1、2、4 片花瓣。先算、assert，再畫。
完整的 8 支影片與費曼式導讀在 manim\\projects\\smash_prod。

在 examples/ 資料夾裡執行：
    manimgl ex84_smash_square.py SmashSquareExample -w -l
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F403

from combkit import smash as SM  # noqa: E402
from combkit.draw.scene_base import ChuScene  # noqa: E402
from combkit.draw.smash_draw import PointGrid, collapse_dots_anim, collapse_square  # noqa: E402

BASES = [(0.0, 0.0), (0.0, 0.5), (0.5, 0.5)]
PETALS = [SM.collapse_components(bx, by) for bx, by in BASES]
assert SM.smash_size(4, 3) == 7 and SM.wedge_size(4, 3) == 6 and PETALS == [1, 2, 4]


class SmashSquareExample(ChuScene):
    def construct(self):
        self.show_header("粉碎積：把 X∨Y 壓成一點")
        grid = PointGrid(4, 3, center=UP * 0.3)
        self.play(FadeIn(grid))
        self.say("黃色的 X∨Y 有 4 + 3 − 1 = 6 個點，壓成一點後剩 7 個")
        self.play(collapse_dots_anim(grid))
        self.wait(0.5)
        self.clear_stage()
        t = ValueTracker(0.0)
        xs = [-4.2, 0.0, 4.2]
        squares = [always_redraw(lambda b=b, x=x: collapse_square(t.get_value(), b, 2.6, np.array([x, 0.3, 0.0])))
                   for b, x in zip(BASES, xs)]
        self.add(*squares)
        self.say("基點在角落、邊上、中心")
        self.play(t.animate.set_value(1.0), run_time=3)
        labels = VGroup(*[Text(f"{k} 片", font_size=30).set_color(YELLOW).move_to([x, -1.9, 0]) for k, x in zip(PETALS, xs)])
        self.play(FadeIn(labels))
        self.say("粉碎積跟基點的選法有關")
        self.wait(1)
