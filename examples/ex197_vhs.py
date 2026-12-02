"""
範例 197：VHS 錄影帶／analog horror 外觀（combkit.draw.vhs_fx）。
彩條＋1 kHz 測試音 → 疊影字標題 → OSD 步數計數器 → 追蹤帶、畫面上下跳、莫比烏斯天使訊號入侵（每次花紋微妙不同）
→ 雜訊加大 → NO SIGNAL。整理自 walk017 LecNew「離格通知」影片（analog_rw）。

在 examples/ 資料夾裡執行：
    manimgl ex197_vhs.py VHSExample -w -m
（第一次會花一兩分鐘算天使的兩個花紋變體，之後有快取。）
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F403

from combkit.draw.vhs_fx import (VHSRED, VHSScene, VHSWHITE, angel_sprite, count_osd, ghost, osd_number,  # noqa: E402
                                 vtxt)


class VHSExample(VHSScene):
    clock0 = 150                          # 時間碼從 00:02:30 開始

    def construct(self):
        bars = self.color_bars(hold=2.0)
        self.remove(bars)
        title = ghost("離格通知", 96).move_to(UP * 1.4)
        sub = vtxt("本頻道將示範 VHS 效果。請保持冷靜。", 30).next_to(title, DOWN, buff=0.5)
        self.play(FadeIn(title), run_time=0.6)
        self.play(FadeIn(sub))
        self.wait(1.0)
        n = osd_number(1, 6, 40).next_to(sub, DOWN, buff=0.7)
        self.add(n)
        count_osd(self, n, 1, 1000, 6, run_time=2.0)
        self.wait(0.6)

        # 訊號異常：追蹤帶、畫面跳動、天使閃現兩次（兩次的花紋不同）
        self.tracking(True)
        warn = ghost("訊號異常", 64, VHSRED).move_to(DOWN * 2.2)
        self.add(warn)
        self.roll(n=6)
        a1 = self.intrude(frames=3, height=9.0)
        self.wait(0.5)
        a2 = self.intrude(frames=3, height=9.0, at=RIGHT * 2)
        assert a1.variant != a2.variant
        self.tracking(False)
        self.remove(warn)
        self.wait(0.5)

        # 剛才閃現的兩隻天使並排慢慢轉：形狀相同，花紋細節不同
        self.play(FadeOut(VGroup(title, sub, n)))
        left = angel_sprite(height=7.5, variant=a1.variant).move_to(LEFT * 3.2 + UP * 0.3)
        right = angel_sprite(height=7.5, variant=a2.variant).move_to(RIGHT * 3.2 + UP * 0.3)
        cap = VGroup(vtxt(f"花紋變體 {a1.variant}", 24).move_to(LEFT * 3.2 + DOWN * 2.6),
                     vtxt(f"花紋變體 {a2.variant}", 24).move_to(RIGHT * 3.2 + DOWN * 2.6))
        self.add(left, right, cap)
        left.spin(60)
        right.spin(60)
        self.wait(3.0)
        self.remove(left, right, cap)

        # 雜訊加大 → NO SIGNAL
        self.set_noise(1400)
        nos = ghost("NO SIGNAL", 72, VHSWHITE, font="Consolas")
        self.add(nos)
        self.wait(1.5)
