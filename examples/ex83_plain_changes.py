"""
範例 83：Steinhaus–Johnson–Trotter 演算法（plain changes）——四個鐘每次只換相鄰兩個，敲遍 24 種順序；
再在六邊形（n = 3 的排列多面體）上走一圈 Hamilton 圈。先算、assert，再畫。
完整的 8 支影片與費曼式導讀在 manim\\projects\\sjt_perm。

在 examples/ 資料夾裡執行：
    manimgl ex83_plain_changes.py PlainChangesExample -w -l
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F403

from combkit import sjt as SJ  # noqa: E402
from combkit.draw.scene_base import ChuScene  # noqa: E402
from combkit.draw.sjt_draw import PermRow, hedron_edges, hedron_labels, hedron_path, hedron_points, perm_grid, swap_anim  # noqa: E402

SEQ = SJ.sjt(4)
assert SEQ == SJ.sjt_greedy(4) == SJ.sjt_johnson(4) == SJ.sjt_even(4) and SJ.is_hamiltonian_cycle(SEQ)
assert SJ.moves_by_value(4) == {2: 1, 3: 4, 4: 18}


class PlainChangesExample(ChuScene):
    def construct(self):
        self.show_header("plain changes：每次只換相鄰兩個")
        row = PermRow(SEQ[0], size=0.8, style="bell").to_edge(UP, buff=1.0)
        grid = perm_grid(SEQ, 4, font_size=24).next_to(row, DOWN, buff=0.6)
        self.add(row)
        self.say("24 種順序、23 次相鄰交換，其中 18 次是 4 號鐘在動")
        for t, (p, q) in enumerate(zip(SEQ, SEQ[1:])):
            self.play(swap_anim(row, SJ.swap_index(p, q)), FadeIn(grid[t // 6][t % 6]), run_time=0.25)
        self.play(FadeIn(grid[3][5]), run_time=0.25)
        self.wait(0.5)
        self.clear_stage()
        pts = hedron_points(3, 1.7)
        edges, _ = hedron_edges(3, pts)
        hexagon = VGroup(edges, hedron_labels(pts, 26, push=0.5)).shift(0.2 * UP)
        self.play(FadeIn(hexagon))
        self.say("n = 3：排列多面體是六邊形，SJT 沿著它走一圈")
        self.play(ShowCreation(hedron_path(SJ.sjt(3), pts).shift(0.2 * UP)), run_time=3)
        self.wait(1)
