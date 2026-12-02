# 由 combkit/tools/sync_from_tong_kinetic.py 從 tong_kinetic 專案的 codes/utils/kin_draw2.py 複製；請改 tong_kinetic 那份再同步。
"""
kin_draw2.py —— Tong《Kinetic Theory》第 2 章前半（K201–K207）的 ManimGL 畫圖元件（ManimGL 1.7.2）。第 1 章的元件在 kin_draw（不改它）。

顏色：BLOB_COLOR 青（相空間的一團機率）、IN_COLOR 綠（撞進來）、OUT_COLOR 紅（撞出去）、BEFORE_COLOR 藍（碰撞前）、AFTER_COLOR 橘（碰撞後）、
      WHITE_BALL / BLACK_BALL（Kac 環的兩種球；黑球畫成深灰描白邊）、MARK_COLOR 紅（Kac 記號）、MUTED 灰。

相空間（K201）
    phase_axes(xr=(-4, 4), yr=(-3, 3), width=6, height=4.5, origin=ORIGIN, labels=True)
                                         WD.plot_axes 包一層：橫軸 q、縱軸 p（回傳 Axes）
    blob(ax, pts, color=BLOB_COLOR, opacity=0.35, max_pts=1500)
                                         一團點的邊界多邊形（點太多會均勻抽樣到 max_pts；填色）
    separatrix(ax, qmax=4, color=GREY_B) 單擺分界線 p = ±2cos(q/2)（虛線，q ∈ [-π, π]，左右各平移 2π 一份）
BBGKY（K202）
    ladder(n=4, origin=ORIGIN, w=1.3, h=0.8, gap=0.7)
                                         方塊 f_1 … f_n，每個方塊右邊箭頭指回左邊（「f_k 的方程要 f_{k+1}」）；回傳 VGroup(boxes, arrows)；ladder[0][k] 是第 k+1 個方塊
    scissors(point, size=0.5, color=YELLOW)  剪刀圖示（兩片刀刃＋兩個圈），放在要剪斷的箭頭上
碰撞（K203、K204）
    velocity_arrow(origin, v, scale=1.5, color, label_tex=None)
                                         速度箭頭（v 是二維 numpy）
    collision_diagram(v1, v2, w1, w2, origin=ORIGIN, scale=1.5)
                                         左：碰撞前兩支箭頭（藍），右：碰撞後兩支（橘），中間 ⇒；回傳 VGroup(before, arrow, after)
    in_out(origin=ORIGIN, size=1.2)      一個速度格子，綠箭頭指進來（「撞進 p」）、紅箭頭指出去（「撞出 p」）
Broadwell（K203、K206）
    broadwell_cross(origin, a, b, scale=1.6)
                                         四支箭頭 ±x 長 a·scale、±y 長 b·scale（a、b 是 n_{±x}、n_{±y}）
    broadwell_update(group, origin, a, b, scale=1.6)
                                         把 broadwell_cross 的四支箭頭改成新長度（become）
散射（K205）
    scatter_geometry(b, R=1.0, origin=ORIGIN, length=3.0, color=YELLOW)
                                         球（半徑 R 的圓）、從左邊撞擊參數 b 射來的線、碰撞點的法線、反彈後的線、偏折角 θ 的弧；
                                         回傳 VGroup(圓, 入射, 法線, 出射, 弧)，屬性 .theta（弧度）、.hit（碰撞點）
Kac 環（K207）
    kac_ring_mob(colors, marks, radius=1.8, origin=ORIGIN, ball_r=0.07)
                                         N 顆球在圓周上（+1 白、-1 黑），記號畫在格子之間的紅色短線；回傳 VGroup(球們, 記號們)
    kac_recolor(mob, colors)             只改球的顏色（配 ValueTracker 或逐步 play）
"""
import math

import numpy as np
from manimlib import *

BLOB_COLOR = TEAL_C
IN_COLOR = "#7CE38B"
OUT_COLOR = RED_C
BEFORE_COLOR = BLUE_C
AFTER_COLOR = ORANGE
WHITE_BALL = WHITE
BLACK_BALL = GREY_E
MARK_COLOR = RED
MUTED = GREY_B


# ---------------------------------------------------------------- 相空間
def phase_axes(xr=(-4, 4), yr=(-3, 3), width=6.0, height=4.5, origin=ORIGIN, labels=True):
    ax = Axes(x_range=(xr[0], xr[1], 1), y_range=(yr[0], yr[1], 1), width=width, height=height,
              axis_config=dict(stroke_color=MUTED, stroke_width=2, include_tip=True, tick_size=0.04))
    ax.move_to(origin)
    if labels:
        ax.add(Tex("q", font_size=28).set_color(MUTED).next_to(ax.x_axis.get_end(), DOWN, buff=0.12))
        ax.add(Tex("p", font_size=28).set_color(MUTED).next_to(ax.y_axis.get_end(), LEFT, buff=0.12))
    return ax


def blob(ax, pts, color=BLOB_COLOR, opacity=0.35, max_pts=1500):
    pts = np.asarray(pts, float)
    if len(pts) > max_pts:
        pts = pts[np.linspace(0, len(pts) - 1, max_pts).astype(int)]
    P = [ax.c2p(x, y) for x, y in pts]
    return Polygon(*P).set_fill(color, opacity).set_stroke(color, 2)


def separatrix(ax, qmax=4.0, color=GREY_B):
    g = VGroup()
    for shift in (-2 * math.pi, 0.0, 2 * math.pi):
        qs = np.linspace(-math.pi, math.pi, 60)
        for sgn in (1, -1):
            pts = [(q + shift, sgn * 2 * math.cos(q / 2)) for q in qs if abs(q + shift) <= qmax]
            if len(pts) > 1:
                g.add(DashedVMobject(VMobject().set_points_as_corners([ax.c2p(*p) for p in pts]), num_dashes=24)
                      .set_stroke(color, 1.5))
    return g


# ---------------------------------------------------------------- BBGKY
def ladder(n=4, origin=ORIGIN, w=1.3, h=0.8, gap=0.7):
    boxes, arrows = VGroup(), VGroup()
    for k in range(n):
        r = RoundedRectangle(width=w, height=h, corner_radius=0.1).set_stroke(WHITE, 2)
        r.move_to(np.array(origin, float) + (k - (n - 1) / 2) * (w + gap) * RIGHT)
        r.add(Tex(f"f_{{{k + 1}}}", font_size=34).move_to(r))
        boxes.add(r)
    for k in range(n - 1):
        arrows.add(Arrow(boxes[k + 1].get_left(), boxes[k].get_right(), buff=0.08, stroke_width=4).set_color(GREY_A))
    return VGroup(boxes, arrows)


def scissors(point, size=0.5, color=YELLOW):
    p = np.array(point, float)
    s = size
    b1 = Line(p + s * np.array([-0.5, 0.35, 0]), p + s * np.array([0.5, -0.35, 0])).set_stroke(color, 4)
    b2 = Line(p + s * np.array([-0.5, -0.35, 0]), p + s * np.array([0.5, 0.35, 0])).set_stroke(color, 4)
    c1 = Circle(radius=0.14 * s).set_stroke(color, 3).move_to(p + s * np.array([-0.62, 0.42, 0]))
    c2 = Circle(radius=0.14 * s).set_stroke(color, 3).move_to(p + s * np.array([-0.62, -0.42, 0]))
    return VGroup(b1, b2, c1, c2)


# ---------------------------------------------------------------- 碰撞
def velocity_arrow(origin, v, scale=1.5, color=BEFORE_COLOR, label_tex=None, font_size=28):
    o = np.array(origin, float)
    v = np.asarray(v, float)
    end = o + scale * np.array([v[0], v[1], 0.0])
    if np.linalg.norm(v) < 1e-9:
        g = VGroup(Dot(o, radius=0.07).set_color(color))
    else:
        g = VGroup(Arrow(o, end, buff=0, stroke_width=5, max_tip_length_to_length_ratio=0.2).set_color(color))
    if label_tex:
        side = DOWN if np.linalg.norm(v) < 1e-9 else (UR if v[1] >= 0 else DR)       # 零速度：標在點的下方
        g.add(Tex(label_tex, font_size=font_size).set_color(color).next_to(end, side, buff=0.12))
    return g


def collision_diagram(v1, v2, w1, w2, origin=ORIGIN, scale=1.5):
    o = np.array(origin, float)
    before = VGroup(velocity_arrow(o + 2.6 * LEFT, v1, scale, BEFORE_COLOR, r"\vec v_1"),
                    velocity_arrow(o + 2.6 * LEFT, v2, scale, BEFORE_COLOR, r"\vec v_2"))
    after = VGroup(velocity_arrow(o + 1.2 * RIGHT, w1, scale, AFTER_COLOR, r"\vec v_1'"),
                   velocity_arrow(o + 1.2 * RIGHT, w2, scale, AFTER_COLOR, r"\vec v_2'"))
    arr = Tex(r"\Longrightarrow", font_size=40).move_to(o + 0.3 * LEFT)
    return VGroup(before, arr, after)


def in_out(origin=ORIGIN, size=1.2):
    o = np.array(origin, float)
    cell = Square(side_length=size * 0.5).set_stroke(WHITE, 2).move_to(o)
    ins = VGroup(*[Arrow(o + size * d, o + 0.3 * size * d, buff=0, stroke_width=5).set_color(IN_COLOR)
                   for d in (UL, DL)])
    outs = VGroup(*[Arrow(o + 0.3 * size * d, o + size * d, buff=0, stroke_width=5).set_color(OUT_COLOR)
                    for d in (UR, DR)])
    lab = Tex(r"\vec p", font_size=30).move_to(o)
    return VGroup(cell, ins, outs, lab)


# ---------------------------------------------------------------- Broadwell
def _bw_arrows(origin, a, b, scale):
    o = np.array(origin, float)
    out = VGroup()
    for d, L, c in ((RIGHT, a, BEFORE_COLOR), (LEFT, a, BEFORE_COLOR), (UP, b, AFTER_COLOR), (DOWN, b, AFTER_COLOR)):
        out.add(Arrow(o, o + max(L * scale, 0.05) * d, buff=0, stroke_width=6,
                      max_tip_length_to_length_ratio=0.25).set_color(c))
    return out


def broadwell_cross(origin=ORIGIN, a=0.9, b=0.1, scale=1.6):
    return _bw_arrows(origin, a, b, scale)


def broadwell_update(group, origin, a, b, scale=1.6):
    new = _bw_arrows(origin, a, b, scale)
    for old, nw in zip(group, new):
        old.become(nw)
    return group


# ---------------------------------------------------------------- 散射
def scatter_geometry(b, R=1.0, origin=ORIGIN, length=3.0, color=YELLOW):
    o = np.array(origin, float)
    circ = Circle(radius=R).set_stroke(GREY_A, 2).set_fill(GREY_D, 0.4).move_to(o)
    x_hit = -math.sqrt(max(R * R - b * b, 0.0))
    hit = o + np.array([x_hit, b, 0.0])
    inc = Line(hit + length * LEFT, hit).set_stroke(color, 3)
    nrm = (hit - o) / R
    normal = DashedLine(o, hit + 0.6 * nrm, dash_length=0.08).set_stroke(GREY_B, 2)
    vin = np.array([1.0, 0.0, 0.0])
    vout = vin - 2 * np.dot(vin, nrm) * nrm
    out = Arrow(hit, hit + length * vout, buff=0, stroke_width=4).set_color(color)
    theta = math.acos(max(-1.0, min(1.0, float(np.dot(vin, vout)))))
    ang_out = math.atan2(vout[1], vout[0])
    arc = Arc(start_angle=0.0, angle=ang_out, radius=0.45, arc_center=hit).set_stroke(ORANGE, 3)
    g = VGroup(circ, inc, normal, out, arc)
    g.theta = theta
    g.hit = hit
    return g


# ---------------------------------------------------------------- Kac 環
def kac_ring_mob(colors, marks, radius=1.8, origin=ORIGIN, ball_r=0.07):
    o = np.array(origin, float)
    N = len(colors)
    balls, mk = VGroup(), VGroup()
    for j in range(N):
        a = math.pi / 2 - 2 * math.pi * j / N
        p = o + radius * np.array([math.cos(a), math.sin(a), 0.0])
        c = Circle(radius=ball_r).move_to(p)
        c.set_fill(WHITE_BALL if colors[j] > 0 else BLACK_BALL, 1).set_stroke(WHITE, 1)
        balls.add(c)
    for i in marks:
        a = math.pi / 2 - 2 * math.pi * (i + 0.5) / N
        u = np.array([math.cos(a), math.sin(a), 0.0])
        mk.add(Line(o + (radius - 0.18) * u, o + (radius + 0.18) * u).set_stroke(MARK_COLOR, 3))
    ring = Circle(radius=radius).set_stroke(GREY_D, 1).move_to(o)
    return VGroup(balls, mk, ring)


def kac_recolor(mob, colors):
    for c, s in zip(mob[0], colors):
        c.set_fill(WHITE_BALL if s > 0 else BLACK_BALL, 1)
    return mob
