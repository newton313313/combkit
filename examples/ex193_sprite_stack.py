"""
範例 193：sprite stacking（疊切片的假 3D 像素圖）——四視圖雕成切片，在 ManimGL 裡轉。
左：燈塔，右：荷蘭兔。都是 combkit.sprite_stack 內建的示範物件（原作 danielwh2/sprite-stacking，MIT）。
先算、assert，再畫。

在 examples/ 資料夾裡執行：
    manimgl ex193_sprite_stack.py SpriteStackExample -w -l
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F403

from combkit import sprite_stack as SS  # noqa: E402
from combkit.draw.sprite_stack_draw import StackSprite  # noqa: E402

LIGHT = SS.demo_volume("lighthouse")
RABBIT = SS.demo_volume("dutch_rabbit")
assert LIGHT.shape[0] == SS.lighthouse_views()[1].shape[0] + 2          # 一層切片對一列原生像素
mid = LIGHT[len(LIGHT) // 2, ..., 3] > 0
ys, xs = np.nonzero(mid)
assert not mid[ys.min(), xs.min()]                                       # round_=True：塔身是圓的，不是方的
assert SS.thin_runs(LIGHT) == [] and SS.thin_runs(RABBIT) == []          # 沒有 1 px 細柱（轉起來會閃）


class SpriteStackExample(Scene):
    def construct(self):
        title = Text("sprite stacking：四個視圖 → 一疊切片 → 任意角度", font_size=34).to_edge(UP)
        views = Group(*[ImageMobject(self._view_png(v, i), height=1.1) for i, v in enumerate(SS.lighthouse_views())])
        views.arrange(RIGHT, buff=0.3).next_to(title, DOWN, buff=0.35)
        lh = StackSprite(LIGHT, height=5.6).move_to(LEFT * 3 + DOWN * 1.1)
        rb = StackSprite(RABBIT, height=3.8).move_to(RIGHT * 3 + DOWN * 1.5)
        self.play(FadeIn(title), FadeIn(views, lag_ratio=0.2))
        self.play(FadeIn(lh), FadeIn(rb))
        self.play(lh.animate.set_angle(360), rb.animate.set_angle(-360), run_time=6, rate_func=linear)
        lh.spin(60)
        rb.spin(-90)
        self.wait(3)

    @staticmethod
    def _view_png(v, i):
        """原生像素的視圖放大 8 倍存檔，給 ImageMobject（放在 examples/ 的 renders 旁邊，打包時略過）。"""
        from PIL import Image
        out = Path(__file__).with_name(f"ex193_view{i}.png")
        a = SS.outlined(v)
        Image.fromarray(a).resize((a.shape[1] * 8, a.shape[0] * 8), Image.NEAREST).save(out)
        return str(out)
