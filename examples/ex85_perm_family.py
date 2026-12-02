"""
範例 85：排列的四個鄰居——排列多面體鋪滿平面、Heap 與 SJT 的輪狀圖、正十二面體上的 Hamilton 圈、naive 洗牌的偏差。
先算、assert，再畫（數學在 combkit.perm_hedron、heap_perm、hamilton、fy_shuffle，都已和 SageMath 對照）。
完整的 12 支影片與四份費曼式導讀在 manim\\projects\\sjt_perm（第二輯）。

在 examples/ 資料夾裡執行：
    manimgl ex85_perm_family.py PermFamilyExample -w -l
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F403

from combkit import fy_shuffle as FY, hamilton as HM, heap_perm as HP, perm_hedron as PH, sjt as SJ  # noqa: E402
from combkit.draw import perm2_draw as P2, sjt_draw as SD  # noqa: E402
from combkit.draw.scene_base import ChuScene  # noqa: E402

NAIVE3 = FY.shuffle_dist(3, "naive")
assert PH.face_counts(4) == [24, 36, 14, 1] and HP.nonadjacent_swaps(4) == 10
assert sorted(NAIVE3.values()) == [4, 4, 4, 5, 5, 5] and len(HM.dodeca_hamilton()) == 20


class PermFamilyExample(ChuScene):
    def construct(self):
        self.show_header("排列的四個鄰居")
        tiles = P2.hexagon_tiles(1, 0.45).shift(LEFT * 4.4 + DOWN * 0.2)
        self.play(FadeIn(tiles))
        self.say("n = 3 的排列多面體（六邊形）鋪滿平面")
        w1 = SD.perm_wheel(HP.heap_recursive(4), 0.25, 1.0).shift(LEFT * 0.4 + UP * 1.6)
        w2 = SD.perm_wheel(SJ.sjt(4), 0.25, 1.0).shift(RIGHT * 2.0 + UP * 1.6)
        self.play(FadeIn(w1), FadeIn(w2))
        self.say("Heap（左，10 次不相鄰的交換）與 SJT（右，全部相鄰）")
        view = P2.View3D(theta=-30, phi=65, scale=0.75, center=RIGHT * 5.0 + UP * 1.3)
        self.play(FadeIn(P2.solid_edges(view, "dodeca", HM.dodeca_hamilton())))
        self.say("Hamilton 的 icosian 遊戲：十二面體上的 Hamilton 圈")
        keys = sorted(NAIVE3)
        b = P2.bars([NAIVE3[k] for k in keys], ["".join(map(str, k)) for k in keys], width=4.0, height=1.4)
        self.play(FadeIn(b.shift(RIGHT * 1.0 + DOWN * 2.0)))
        self.say("naive 洗牌：27 種結果分給 6 種排列，4 次或 5 次，不均勻")
        self.wait(1)
