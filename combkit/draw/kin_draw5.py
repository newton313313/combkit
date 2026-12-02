# 由 combkit/tools/sync_from_tong_kinetic.py 從 tong_kinetic 專案的 codes/utils/kin_draw5.py 複製；請改 tong_kinetic 那份再同步。
"""
kin_draw5.py —— Tong《Kinetic Theory》第 4 章（K401–K409：Linear Response）的 ManimGL 畫圖元件（ManimGL 1.7.2）。
前幾章的元件在 kin_draw、kin_draw2、kin_draw3、kin_draw4（都不改）。中文標籤由呼叫端傳進來（zh／mixed），這裡只畫幾何。

顏色：RE_COLOR 藍（Re χ、反應）、IM_COLOR 橘（Im χ、耗散）、POLE_COLOR 紅（極點 ×）、UHP_COLOR（上半平面淡綠）、KICK 黃、MUTED 灰。

    complex_plane(x_range=(-2, 2, 1), y_range=(-1.5, 1.5, 0.5), width=4.0, height=3.0, shade_uhp=True)
                                         複平面（WD.plot_axes＋上半平面淡色塊）；回傳 (ax, VGroup(ax, 色塊))；用 ax.c2p(Re, Im)
    pole_mark(ax, z, size=0.13, color=POLE_COLOR)
                                         z 處的 ×（z 是複數）；回傳 VGroup
    contour(ax, R, upper=True, color=YELLOW, n=60)
                                         實軸 [-R, R]＋半徑 R 的半圓（upper：上半平面；否則下半），帶兩個方向箭頭；回傳 VGroup
    chi_panels(origin, w_range, re_vals, im_vals, ws, width=5.0, height=1.7, gap=0.35, y_re=(-1, 1.5, 0.5), y_im=(-2.5, 2.5, 1))
                                         上下兩格：Re χ（藍）、Im χ（橘）；回傳 (ax_re, ax_im, VGroup(兩軸, 兩曲線))
    kick_train(ax, times, heights, color=KICK)
                                         時間軸上一排向上的小箭頭（踢）；回傳 VGroup
    spikes(ax, xs, hs, color=IM_COLOR, stroke_width=4)
                                         譜表示的尖峰（從 0 到 h 的直線）；回傳 VGroup
    chapter_map(items, origin=ORIGIN, w=2.6, h=1.0, gap=0.55, colors=None)
                                         由左到右的方塊＋箭頭（全書地圖）；items 是 Mobject 的 list；回傳 VGroup(方塊們, 箭頭們, 標籤們)
"""
import math

import numpy as np
from manimlib import *

RE_COLOR = BLUE_C
IM_COLOR = ORANGE
POLE_COLOR = RED_C
UHP_COLOR = "#5FAF7F"
KICK = YELLOW
MUTED = GREY_B


def complex_plane(x_range=(-2, 2, 1), y_range=(-1.5, 1.5, 0.5), width=4.0, height=3.0, shade_uhp=True):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
    from combkit.draw import walk_draw as WD
    ax = WD.plot_axes(x_range, y_range, width=width, height=height)
    g = VGroup()
    if shade_uhp and y_range[1] > 0:
        p0, p1 = ax.c2p(x_range[0], 0), ax.c2p(x_range[1], y_range[1])
        rect = Rectangle(width=p1[0] - p0[0], height=p1[1] - p0[1]).set_fill(UHP_COLOR, 0.13).set_stroke(width=0)
        rect.move_to((p0 + p1) / 2)
        g.add(rect)
    g.add(ax)
    return ax, g


def pole_mark(ax, z, size=0.13, color=POLE_COLOR):
    c = ax.c2p(complex(z).real, complex(z).imag)
    return VGroup(Line(c + size * (UL), c + size * (DR)), Line(c + size * (UR), c + size * (DL))).set_stroke(color, 4)


def contour(ax, R, upper=True, color=YELLOW, n=60):
    sgn = 1 if upper else -1
    line = Line(ax.c2p(-R, 0), ax.c2p(R, 0)).set_stroke(color, 3)
    th = np.linspace(0, math.pi, n)
    arc = VMobject().set_points_smoothly([ax.c2p(R * math.cos(a), sgn * R * math.sin(a)) for a in th]).set_stroke(color, 3)
    mid = ax.c2p(0, 0)
    a1 = Arrow(mid + 0.35 * LEFT, mid + 0.05 * RIGHT, buff=0, stroke_width=4).set_color(color)
    top = ax.c2p(0, sgn * R)
    a2 = Arrow(top + 0.2 * RIGHT, top + 0.25 * LEFT, buff=0, stroke_width=4).set_color(color)
    if not upper:
        a2 = Arrow(top + 0.25 * LEFT, top + 0.2 * RIGHT, buff=0, stroke_width=4).set_color(color)
        a1 = Arrow(mid + 0.05 * RIGHT, mid + 0.35 * LEFT, buff=0, stroke_width=4).set_color(color)
    return VGroup(line, arc, a1, a2)


def _poly(ax, xs, ys, color, sw=3, max_pts=160):
    idx = np.unique(np.linspace(0, len(xs) - 1, min(len(xs), max_pts)).round().astype(int))
    lo, hi = ax.y_range[0], ax.y_range[1]
    pts = [ax.c2p(xs[i], min(max(ys[i], lo), hi)) for i in idx]
    return VMobject().set_points_smoothly(pts).set_stroke(color, sw)


def chi_panels(origin, w_range, re_vals, im_vals, ws, width=5.0, height=1.7, gap=0.35, y_re=(-1, 1.5, 0.5), y_im=(-2.5, 2.5, 1)):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
    from combkit.draw import walk_draw as WD
    o = np.array(origin, float)
    ax1 = WD.plot_axes(w_range, y_re, width=width, height=height)
    ax2 = WD.plot_axes(w_range, y_im, width=width, height=height)
    ax1.move_to(o + (height / 2 + gap / 2) * UP)
    ax2.move_to(o + (height / 2 + gap / 2) * DOWN)
    c1 = _poly(ax1, np.asarray(ws), np.asarray(re_vals), RE_COLOR)
    c2 = _poly(ax2, np.asarray(ws), np.asarray(im_vals), IM_COLOR)
    return ax1, ax2, VGroup(ax1, ax2, c1, c2)


def kick_train(ax, times, heights, color=KICK):
    g = VGroup()
    for t, h in zip(times, heights):
        g.add(Arrow(ax.c2p(t, 0), ax.c2p(t, h), buff=0, stroke_width=4, max_tip_length_to_length_ratio=0.3).set_color(color))
    return g


def spikes(ax, xs, hs, color=IM_COLOR, stroke_width=4):
    return VGroup(*[Line(ax.c2p(x, 0), ax.c2p(x, h)).set_stroke(color, stroke_width) for x, h in zip(xs, hs)])


def chapter_map(items, origin=ORIGIN, w=2.6, h=1.0, gap=0.55, colors=None):
    o = np.array(origin, float)
    n = len(items)
    colors = colors or [BLUE_C, TEAL_C, GREEN_C, ORANGE][:n]
    boxes, arrows, labels = VGroup(), VGroup(), VGroup()
    x0 = -(n * w + (n - 1) * gap) / 2 + w / 2
    for i, it in enumerate(items):
        c = o + (x0 + i * (w + gap)) * RIGHT
        bx = RoundedRectangle(width=w, height=h, corner_radius=0.12).set_stroke(colors[i % len(colors)], 3).move_to(c)
        boxes.add(bx)
        labels.add(it.move_to(c))
        if i:
            arrows.add(Arrow(boxes[i - 1].get_right(), bx.get_left(), buff=0.06, stroke_width=4).set_color(GREY_A))
    return VGroup(boxes, arrows, labels)
