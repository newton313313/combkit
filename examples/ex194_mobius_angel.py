"""
範例 194：莫比烏斯天使——用公式做的莫比烏斯帶（扭轉集中在右上），體素化成像素圖，在 ManimGL 裡轉。
左：扭轉集中（combkit.mobius_angel 的預設）；右：扭轉平均分布（k=None）。上方是集中版的四個正投影。
先算、assert，再畫。

在 examples/ 資料夾裡執行：
    manimgl ex194_mobius_angel.py MobiusAngelExample -w -l
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F403

from combkit import mobius_angel as MA  # noqa: E402
from combkit.draw.sprite_stack_draw import StackSprite  # noqa: E402

TAU_ = 2 * np.pi
u = np.linspace(0, TAU_, 361)
for k in (None, 0.45):                                            # 一圈正好轉半圈：b 回來時變成 −b
    th = MA.twist_angle(np.array([0.0, TAU_]), k)
    assert abs(th[1] - th[0] - np.pi) < 1e-12
assert np.allclose(MA.mobius_point([TAU_ - 1e-12], [1.0]), MA.mobius_point([0.0], [-1.0]), atol=1e-6)  # 只有一條邊
ANGEL = MA.mobius_angel_volume()
EVEN = MA.mobius_angel_volume(k=None)
VIEWS = MA.ortho_views(ANGEL)
assert VIEWS[2][VIEWS[2].shape[0] // 2, VIEWS[2].shape[1] // 2, 3] == 0                # 正視圖中央是洞


class MobiusAngelExample(Scene):
    def construct(self):
        title = Text("莫比烏斯天使：公式 → 體素 → 像素圖", font_size=34).to_edge(UP, buff=0.3)
        sheet_png = Path(__file__).with_name("ex194_views.png")
        MA.view_sheet(VIEWS, sheet_png, scale=4)
        views = ImageMobject(str(sheet_png), height=1.5).next_to(title, DOWN, buff=0.2)
        angel = StackSprite(ANGEL, height=5.0, shadow=False).move_to(LEFT * 3.2 + DOWN * 1.3)
        even = StackSprite(EVEN, height=5.0, shadow=False).move_to(RIGHT * 3.2 + DOWN * 1.3)
        cap_l = Text("扭轉集中", font_size=24).next_to(angel, DOWN, buff=-0.2)
        cap_r = Text("扭轉平均", font_size=24).next_to(even, DOWN, buff=-0.2)
        self.play(FadeIn(title), FadeIn(views))
        self.play(FadeIn(angel), FadeIn(even), FadeIn(cap_l), FadeIn(cap_r))
        self.play(angel.animate.set_angle(360), even.animate.set_angle(360), run_time=8, rate_func=linear)
        angel.spin(45)
        even.spin(45)
        self.wait(3)
