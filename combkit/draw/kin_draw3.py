# 由 combkit/tools/sync_from_tong_kinetic.py 從 tong_kinetic 專案的 codes/utils/kin_draw3.py 複製；請改 tong_kinetic 那份再同步。
"""
kin_draw3.py —— Tong《Kinetic Theory》第 2 章後半（K208–K212：守恆律、聲波、鬆弛時間近似、輸運、Navier–Stokes）的 ManimGL 畫圖元件（ManimGL 1.7.2）。
第 1 章的元件在 kin_draw、第 2 章前半在 kin_draw2（都不改）。中文標籤用 combkit.draw.styles 的 zh／mixed（由呼叫端傳進來的 Mobject），這裡只畫幾何。

顏色：RHO_COLOR 藍（密度）、U_COLOR 橘（速度）、T_COLOR 紅（溫度）、KEPT 綠（保留）、DROPPED 灰（被篩掉／丟掉）、MUTED 灰。

守恆律（K208）
    sieve(origin=ORIGIN, width=3.2, height=1.6, n_holes=7)
                                         漏斗形的篩子（上寬下窄的梯形＋水平虛線網）；回傳 VGroup(外框, 網)
    fall_off(mob, side=RIGHT, dist=1.6)  「被篩掉」：回傳一個 AnimationGroup（往旁邊落下、變灰、淡出）
    parcel(center, size=0.6, color=U_COLOR, v=None, scale=1.0)
                                         一小塊流體（圓角方塊；v 給二維向量時加一支速度箭頭）；隨流移動用 .shift
聲波與密度條紋（K209、K212）
    stripes(values, origin=ORIGIN, width=8.0, height=0.7, color=RHO_COLOR, vmax=1.0)
                                         一排細長方塊，每格不透明度 0.5 + 0.5·values/vmax（values 在 [-vmax, vmax]）；回傳 VGroup
    stripes_update(group, values, color=RHO_COLOR, vmax=1.0)
                                         只改不透明度（配 UpdateFromAlphaFunc／ValueTracker）
    wave_values(n, k_cycles, phase=0.0, amp=1.0)
                                         n 格上的 amp·cos(2π k_cycles x + phase)，x ∈ [0, 1)（給 stripes 用）
    decay_wave(ax, k, gamma, tt, x_max, vs=1.0, color=U_COLOR, n=240)
                                         ax 上的 e^{-γ tt} cos(k(x - vs tt))；ax 是 WD.plot_axes；回傳 VMobject
鬆弛時間近似（K210）
    skew_curve(ax, eps, x_max=4.0, color=T_COLOR, n=160)
                                         一維 f0(1 + eps·φ(v))，φ(v) = v(v^2/2 - 5/2)·(一維版：v(v^2 - 3)/2)，示意「熱流方向偏一點」的 δf；回傳 VMobject
全章收束（K212）
    staircase(items, origin=ORIGIN, w=3.1, h=0.75, dx=0.55, dy=0.95, colors=None)
                                         由上往下右移的四層階梯；items 是 Mobject 的 list（每層的標籤，置中放進方塊）；回傳 VGroup(方塊們, 標籤們)
    drop_note(box, mob, buff=0.25)       把「丟掉了什麼」的說明放在方塊右邊（回傳 mob）
"""
import math

import numpy as np
from manimlib import *

RHO_COLOR = BLUE_C
U_COLOR = ORANGE
T_COLOR = RED_C
KEPT = "#7CE38B"
DROPPED = GREY_C
MUTED = GREY_B


# ---------------------------------------------------------------- 守恆律
def sieve(origin=ORIGIN, width=3.2, height=1.6, n_holes=7):
    o = np.array(origin, float)
    top, bot = width / 2, width / 5
    outline = Polygon(o + np.array([-top, height / 2, 0]), o + np.array([top, height / 2, 0]),
                      o + np.array([bot, -height / 2, 0]), o + np.array([-bot, -height / 2, 0]))
    outline.set_stroke(MUTED, 3).set_fill(GREY_E, 0.35)
    mesh = VGroup()
    for k in range(1, 4):
        yy = height / 2 - k * height / 4
        half = bot + (top - bot) * (yy + height / 2) / height
        mesh.add(DashedLine(o + np.array([-half, yy, 0]), o + np.array([half, yy, 0]), dash_length=width / (4 * n_holes)).set_stroke(MUTED, 2))
    return VGroup(outline, mesh)


def fall_off(mob, side=RIGHT, dist=1.6):
    target = mob.copy().shift(dist * np.array(side, float) + 1.2 * DOWN).set_color(DROPPED).set_opacity(0)
    return Transform(mob, target, rate_func=rush_into, run_time=1.2)


def parcel(center, size=0.6, color=U_COLOR, v=None, scale=1.0):
    sq = RoundedRectangle(width=size, height=size, corner_radius=size / 5).move_to(center)
    sq.set_stroke(color, 3).set_fill(color, 0.25)
    g = VGroup(sq)
    if v is not None:
        vv = np.array([v[0], v[1], 0.0]) * scale
        g.add(Arrow(sq.get_center(), sq.get_center() + vv, buff=0, stroke_width=4).set_color(color))
    return g


# ---------------------------------------------------------------- 密度條紋與波
def stripes(values, origin=ORIGIN, width=8.0, height=0.7, color=RHO_COLOR, vmax=1.0):
    values = np.asarray(values, float)
    n = len(values)
    w = width / n
    o = np.array(origin, float)
    g = VGroup()
    for i, val in enumerate(values):
        r = Rectangle(width=w, height=height).set_stroke(width=0)
        r.move_to(o + np.array([-width / 2 + (i + 0.5) * w, 0, 0]))
        r.set_fill(color, float(np.clip(0.5 + 0.5 * val / vmax, 0, 1)))
        g.add(r)
    return g


def stripes_update(group, values, color=RHO_COLOR, vmax=1.0):
    for r, val in zip(group, np.asarray(values, float)):
        r.set_fill(color, float(np.clip(0.5 + 0.5 * val / vmax, 0, 1)))
    return group


def wave_values(n, k_cycles, phase=0.0, amp=1.0):
    x = np.arange(n) / n
    return amp * np.cos(2 * math.pi * k_cycles * x + phase)


def decay_wave(ax, k, gamma, tt, x_max, vs=1.0, color=U_COLOR, n=240):
    xs = np.linspace(0, x_max, n)
    ys = math.exp(-gamma * tt) * np.cos(k * (xs - vs * tt))
    return VMobject().set_points_smoothly([ax.c2p(x, y) for x, y in zip(xs, ys)]).set_stroke(color, 3)


# ---------------------------------------------------------------- δf 的示意
def skew_curve(ax, eps, x_max=4.0, color=T_COLOR, n=160):
    xs = np.linspace(-x_max, x_max, n)
    f0 = np.exp(-xs * xs / 2) / math.sqrt(2 * math.pi)
    ys = f0 * (1 + eps * xs * (xs * xs - 3) / 2)
    return VMobject().set_points_smoothly([ax.c2p(x, y) for x, y in zip(xs, ys)]).set_stroke(color, 3)


# ---------------------------------------------------------------- 四層階梯
def staircase(items, origin=ORIGIN, w=3.1, h=0.75, dx=0.55, dy=0.95, colors=None):
    colors = colors or [BLUE_C, TEAL_C, GREEN_C, ORANGE]
    o = np.array(origin, float)
    boxes, labels = VGroup(), VGroup()
    for i, it in enumerate(items):
        c = colors[i % len(colors)]
        b = RoundedRectangle(width=w, height=h, corner_radius=0.12).set_stroke(c, 3).set_fill(c, 0.15)
        b.move_to(o + np.array([i * dx, -i * dy, 0]))
        boxes.add(b)
        if it.get_width() > w - 0.2:
            it.set_width(w - 0.2)
        labels.add(it.move_to(b))
    return VGroup(boxes, labels)


def drop_note(box, mob, buff=0.25):
    return mob.next_to(box, RIGHT, buff=buff)
