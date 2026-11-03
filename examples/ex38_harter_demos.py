"""
範例 38：從 Harter 全書演示庫（combkit.harter_demos）直接拿數字做動畫——以第 8 章 §8.7C「Rabi 振盪的崩塌與復活」為例。

演示函式 `ch8.jc_collapse_revival()` 先算好、核對好（ΣP_n cos(g√(n+1)t) ＝ 完整 Jaynes–Cummings 矩陣的數值演化），
回傳 Demo：`.values` 裡有時間格點、反轉 W(t)、崩塌與復活時間；場景只負責畫：W(t) 的曲線一段一段長出來，
標出崩塌時間 t_c ≈ 2√2/g 與復活時間 t_R ≈ 4π√n̄/g。換參數（例如 n̄ = 20）只要 `jc_collapse_revival(nbar=20)`。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex38_harter_demos.py HarterDemoExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene
from combkit.harter_demos import ch8

W_COLOR = "#58C4DD"
MARK_COLOR = YELLOW


def check():
    """跑演示（它自己有四項核對），取出畫圖要的數字。回傳 (t, W, t_c, t_R, 數值峰)。"""
    d = ch8.jc_collapse_revival()
    assert d.ok, d.report()
    v = d.values
    t = np.asarray(v["t"], dtype=float)
    w = np.asarray(v["反轉 W(t) = ΣP_n cos(g√(n+1)t)"], dtype=float)
    t_c = float(v["崩塌時間 ~ 2√2/g（Gauss 包絡 e^{−g²t²/8}）"])
    t_r = float(v["復活時間 4π√n̄/g"])
    peak = float(v["數值復活峰的位置"])
    assert abs(t_r - 4 * np.pi * np.sqrt(10.0)) < 1e-9 and abs(w[0] - 1) < 1e-9
    return t, w, t_c, t_r, peak


class HarterDemoExample(ChuScene):
    def construct(self):
        t, w, t_c, t_r, peak = check()
        self.show_header("演示庫 → 動畫：Rabi 振盪的崩塌與復活")
        axes = Axes(x_range=[0, 100, 20], y_range=[-1, 1, 0.5], width=11.5, height=4.2,
                    axis_config={"include_tip": False, "stroke_width": 2}).shift(DOWN * 0.2)
        axes.add_coordinate_labels(x_values=[20, 40, 60, 80], y_values=[-1, 1], font_size=20)   # ±0.5 不標（整數格式會印成 0）
        xl = Tex(r"gt", font_size=28).next_to(axes.x_axis, RIGHT, buff=0.25)
        yl = Tex(r"W(t)", font_size=28).next_to(axes.y_axis, UP, buff=0.1)
        assert_in_frame(VGroup(axes, xl, yl))
        self.play(ShowCreation(axes), FadeIn(xl), FadeIn(yl), run_time=1.2)
        self.say("原子在上能階、場在相干態 ", "$\\bar n=|\\alpha|^2=10$", "：每個光子數各自振盪")

        step = 4                                            # 1001 點取 251 點，分四段畫
        pts = [axes.c2p(x, y) for x, y in zip(t[::step], w[::step])]
        cuts = [0, 40, 110, 180, len(pts)]
        for a, b in zip(cuts[:-1], cuts[1:]):
            seg = VMobject().set_points_as_corners(pts[max(a - 1, 0):b]).set_stroke(W_COLOR, 2.5)
            self.play(ShowCreation(seg), run_time=1.6)
            if a == 0:
                lc = DashedLine(axes.c2p(t_c, -1), axes.c2p(t_c, 1)).set_stroke(MARK_COLOR, 2)
                self.play(ShowCreation(lc))
                self.say("頻率 ", "$g\\sqrt{n+1}$", " 各不相同：約 ", f"$t_c\\approx{t_c:.2f}$", " 後崩塌")
            if a == 40:
                lr = DashedLine(axes.c2p(t_r, -1), axes.c2p(t_r, 1)).set_stroke(MARK_COLOR, 2)
                lab = Tex(rf"t_R={t_r:.2f}", font_size=26).set_color(MARK_COLOR).next_to(lr, UP, buff=0.08)
                assert_in_frame(lab)
                self.play(ShowCreation(lr), FadeIn(lab))
                self.say("相鄰頻率差 ", "$\\approx g/2\\sqrt{\\bar n}$", "：", "$t_R\\approx4\\pi\\sqrt{\\bar n}/g$", " 又同相——復活")
        self.say("數值峰在 ", f"${peak:.1f}$", "：光子數是離散的，才會復活")
        self.wait(1.0)
