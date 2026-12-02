"""
範例 131：一盒二維硬球的平均自由路徑（Tong《Kinetic Theory》第 1 章；tong_kinetic K101–K105）

`combkit.kin_bump`（純 Python）。先算、assert，再畫：
    50 顆硬球、盒長 1、直徑 0.03、週期邊界：靶不動 1/(2nd) = 0.3333；靶也在動 1/(2√2 nd) = 0.2357；
    再算分子自己佔的面積（Enskog χ = 1.058）0.2228；事件驅動模擬 75322 段自由路徑的平均 0.2236。
    三維主例（室溫氮氣）：l = 1/(nπd²) = 9.50e-8 m ≈ 257 d。
`combkit.draw.kin_draw`：Box（週期邊界虛線框）、disks_group／disks_updater（硬球動畫）、wrapped_path（染色球的軌跡折回盒子）、sweep_strip（掃過寬 2d 的帶子）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex131_kin_hard_disks.py KinHardDisksExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *

from combkit import kin_bump as K
from combkit.draw import kin_draw as KD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    th, st, S = K.disk_theory(), K.disk_stats(), K.summary()
    assert f"{th['l_static']:.4f}" == "0.3333" and f"{th['l0']:.4f}" == "0.2357" and f"{th['lE']:.4f}" == "0.2228"
    assert f"{st['l_sim']:.4f}" == "0.2236" and st["n_paths"] == 75322
    assert f"{S['l']:.2e}" == "9.50e-08" and round(S["l_over_d"]) == 257
    return th, st


class KinHardDisksExample(ChuScene):
    def construct(self):
        th, st = check()
        self.show_header("一盒硬球：走多遠才撞到別人？")
        A = K.disk_sim("anim")
        box = KD.Box(width=5.0, origin=3.2 * LEFT + 0.2 * UP)
        tt = ValueTracker(0.0)
        disks = KD.disks_group(box, A.positions_at(0.0), A.d, tagged=(0,))
        disks.add_updater(KD.disks_updater(box, A, tt))
        self.add(box.frame, disks)
        self.say("黃色那顆一路被撞來撞去")
        self.play(tt.animate.set_value(3.0), run_time=5.0, rate_func=linear)
        disks.clear_updaters()
        pts = A.tagged_segments(0, 0.0, 3.0)
        path = KD.wrapped_path(box, pts)
        self.play(ShowCreation(path), run_time=1.5)
        rows = VGroup(
            Tex(r"\frac{1}{2nd}=" + f"{th['l_static']:.4f}", font_size=34),
            Tex(r"\frac{1}{\sqrt2\cdot 2nd}=" + f"{th['l0']:.4f}", font_size=34),
            Tex(r"\frac{1}{\sqrt2\cdot 2nd\chi}=" + f"{th['lE']:.4f}", font_size=34),
            Tex(r"\text{sim}:\ " + f"{st['l_sim']:.4f}", font_size=34).set_color(YELLOW),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.35).move_to(3.3 * RIGHT + 0.2 * UP)
        assert_in_frame(rows, box.frame)
        self.play(LaggedStartMap(FadeIn, rows, lag_ratio=0.4), run_time=2.5)
        self.say("靶也在動：多一個 ", "$\\sqrt2$", "；模擬量到 0.2236")
        self.wait(2.0)
