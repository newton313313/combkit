"""
範例 198：VHS 外觀的新工具（1.224.0）＋整數晶格上的長程跳躍（combkit.lattice_levy）。
整理自 walk017 LecNew「離格通知２」（analog_rw2）。

    vhs_photo(..., keep_alpha=True)   圖片的半透明窗 → 把天使放在圖的後面透出來
    img_point(px, py, W, H)           在圖上指定像素的位置疊字（門牌的「0」）
    flash(mob, 2)                     兩格的潛意識畫面
    color_bars(morse="SOS")           測試音打出摩斯電碼
    lattice_levy                      時空圖（±1 漫步對 α = 1 的長程跳躍）、存活機率 Q_t、α = 0.5 的回家機率

圖片由程式畫（一扇有半透明小窗、空白門牌的門），不需要外部素材。

在 examples/ 資料夾裡執行：
    manimgl ex198_vhs_lattice_levy.py VHSLatticeLevy -w -m
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np  # noqa: E402
from PIL import Image, ImageDraw  # noqa: E402
from manimlib import *  # noqa: E402,F403

from combkit import lattice_levy as LL  # noqa: E402
from combkit.draw.vhs_fx import (VHSCYAN, VHSRED, VHSScene, VHSWHITE, angel_sprite, ghost, img_point,  # noqa: E402
                                 vhs_photo, vtxt)

W, H = 1600, 900
PLATE = (800, 250)                 # 門牌中心（像素）
WINDOW = (720, 330, 880, 450)      # 半透明小窗（像素）


def door_png():
    """一扇門：牆、門、空白門牌、半透明小窗（alpha 110）。"""
    p = Path(__file__).resolve().parent / "renders" / "ex198_door.png"
    if not p.exists():
        p.parent.mkdir(exist_ok=True)
        im = Image.new("RGBA", (W, H), (58, 52, 46, 255))
        d = ImageDraw.Draw(im)
        for x in range(0, W, 40):                                   # 壁紙的直紋
            d.line([(x, 0), (x, H)], fill=(66, 60, 53, 255), width=2)
        d.rectangle([560, 120, 1040, 900], fill=(150, 132, 104, 255), outline=(40, 34, 28, 255), width=10)
        d.rectangle([PLATE[0] - 70, PLATE[1] - 32, PLATE[0] + 70, PLATE[1] + 32], fill=(176, 148, 82, 255),
                    outline=(90, 70, 30, 255), width=4)
        d.ellipse([960, 520, 990, 550], fill=(90, 80, 60, 255))
        d.rectangle(WINDOW, fill=(200, 200, 210, 110), outline=(40, 34, 28, 255), width=6)
        im.save(p)
    return p


class VHSLatticeLevy(VHSScene):
    clock0 = 300
    date = "2025年12月33日"

    def construct(self):
        # 1. 一扇門：門牌疊「0」，小窗後面有天使
        door = vhs_photo(door_png(), keep_alpha=True)
        door.set_z_index(5)
        behind = Rectangle(width=1.2, height=1.0).set_fill("#101010", 1).set_stroke(width=0)
        behind.move_to(img_point((WINDOW[0] + WINDOW[2]) / 2, (WINDOW[1] + WINDOW[3]) / 2, W, H))
        behind.set_z_index(3)
        ang = angel_sprite(height=2.2).move_to(behind)
        ang.set_z_index(4)
        zero = Text("0", font="Consolas", font_size=40, fill_color="#3A2C14", weight="BOLD").set_height(0.3)
        zero.move_to(img_point(*PLATE, W, H)).set_z_index(6)
        cap = ghost("原點", 40).to_edge(DOWN, buff=1.2).set_z_index(6)
        self.play(FadeIn(Group(behind, door, zero, cap)), run_time=1.2)
        self.add(ang)
        self.wait(2.0)
        self.flash(vhs_photo(door_png(), fade=0.2, blue=0.5, shift_px=8).set_opacity(0.6), frames=2)
        self.wait(0.5)
        self.play(FadeOut(Group(door, behind, ang, zero, cap)))
        ang.clear_updaters()

        # 2. 時空圖：±1 漫步對 α = 1 的長程跳躍（種子 2025）
        simple, levy = LL.spacetime_demo()
        axL = Axes((-8, 8, 4), (0, 40, 10), width=3.4, height=5.0, axis_config=dict(include_tip=False)).move_to(LEFT * 4.3)
        axR = Axes((-230, 30, 50), (0, 40, 10), width=7.0, height=5.0, axis_config=dict(include_tip=False)).move_to(RIGHT * 2.2)
        for ax in (axL, axR):
            ax.set_color(VHSWHITE).set_opacity(0.6)
        pl = VMobject().set_points_as_corners([axL.c2p(x, t) for t, x in enumerate(simple)]).set_stroke(VHSCYAN, 3)
        pr = VMobject().set_points_as_corners([axR.c2p(x, t) for t, x in enumerate(levy)]).set_stroke(VHSRED, 3)
        labs = VGroup(vtxt("±1 漫步", 24).next_to(axL, UP, buff=0.15), vtxt("長程跳躍 α = 1", 24, VHSRED).next_to(axR, UP, buff=0.15))
        self.play(FadeIn(VGroup(axL, axR, labs)))
        self.play(ShowCreation(pl), ShowCreation(pr), run_time=3)
        self.wait(1.0)
        self.play(FadeOut(VGroup(axL, axR, labs, pl, pr)))

        # 3. 存活機率 Q_t = P(τ > t)
        ax = Axes((0, 4.3, 1), (0, 1, 0.25), width=9.0, height=4.2, axis_config=dict(include_tip=False)).shift(DOWN * 0.4)
        ax.set_color(VHSWHITE).set_opacity(0.6)
        xl = VGroup(*[Tex(f"10^{{{k}}}", font_size=24).set_color(VHSWHITE).next_to(ax.c2p(k, 0), DOWN, buff=0.1) for k in range(5)])
        ts = np.unique(np.geomspace(1, 1 << 14, 200).astype(int))
        curves, legend = VGroup(), VGroup()
        for a, c in ((0.5, VHSCYAN), (1.0, VHSWHITE), (1.5, VHSRED)):
            f, Q = LL.renewal(LL.return_probs(a, 1 << 14))
            curves.add(VMobject().set_points_as_corners([ax.c2p(math.log10(t), Q[t]) for t in ts]).set_stroke(c, 3))
            legend.add(vtxt(f"α = {a:g}", 22, c))
        legend.arrange(DOWN, aligned_edge=LEFT, buff=0.15).next_to(ax, RIGHT, buff=0.3).shift(UP * 1.2)
        R = LL.return_probability(0.5)
        flat = DashedLine(ax.c2p(0, 1 - R), ax.c2p(4.3, 1 - R)).set_stroke(VHSCYAN, 2)
        note = vtxt(f"α = 0.5：永遠不回家的機率 {1 - R:.3f}", 24, VHSCYAN).next_to(ax, UP, buff=0.3)
        self.play(FadeIn(VGroup(ax, xl, legend)))
        self.play(*[ShowCreation(c) for c in curves], run_time=2.5)
        self.play(ShowCreation(flat), FadeIn(note))
        self.wait(1.5)
        self.play(FadeOut(VGroup(ax, xl, legend, curves, flat, note)))

        # 4. 彩條＋摩斯電碼
        bars = self.color_bars(hold=2.0, morse="SOS")
        self.remove(bars)
