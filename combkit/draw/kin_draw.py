# 由 combkit/tools/sync_from_tong_kinetic.py 從 tong_kinetic 專案的 codes/utils/kin_draw.py 複製；請改 tong_kinetic 那份再同步。
"""
kin_draw.py —— Tong《Kinetic Theory》第 1 章的 ManimGL 畫圖元件（ManimGL 1.7.2，`from manimlib import *`）。

顏色：DISK_COLOR 藍灰（一般分子）、TAG_COLOR 黃（染色／追蹤的那一顆）、FLASH_COLOR 白（碰撞閃光）、
      MOMENTUM_COLOR 藍（動量，K104）、ENERGY_COLOR 橘（能量，K105）、PARTICLE_COLOR 綠（粒子數）、
      THEORY_COLOR 橘（理論曲線）、SIM_COLOR 藍（模擬直方圖）、MUTED 灰。

硬球盒子（座標：模擬的 [0,L]^2 → 畫面上以 origin 為中心、邊長 width 的正方形）
    Box(width=5.0, origin=ORIGIN, L=1.0)          .frame（虛線框＝週期邊界）、.p(xy) 模擬座標 → 畫面點、.r(d) 模擬長度 → 畫面長度
    disks_group(box, xy, d, tagged=(), tag_color=TAG_COLOR)
                                                  一顆一個 Circle（填色）；tagged 裡的索引用黃色
    disks_updater(box, sim, t_tracker)            回傳 updater 函式：group.add_updater(f)，位置 = sim.positions_at(t_tracker.get_value())
                                                  （只在 sim.rec_until 之內有效；kin_bump.disk_sim('anim') 記錄到 t = 6）
    flash_at(point, radius=0.18)                  碰撞閃光（白圈，配 FadeOut 用）
    collisions_between(sim, t0, t1, i=None)       [(t, xy)]：[t0,t1) 的碰撞時刻與接觸點（i 指定時只取第 i 顆參與的）
    wrapped_path(box, pts, color=TAG_COLOR, stroke_width=3)
                                                  未折疊折線 [(t, xy), ...]（HardDisks.tagged_segments 的輸出）→ 折回盒子裡的線段群（VGroup of Line）
    unwrapped_path(origin, scale, pts, color)     不折疊、直接畫（看 <r^2> 的長期行走用）
自由路徑的幾何（Figure 1）
    sweep_strip(p0, p1, half_width, color=TAG_COLOR, opacity=0.18)
                                                  二維：沿 p0→p1 寬 2·half_width 的帶子（圓頭）
    cylinder_sketch(length=4.0, radius=0.5, origin=ORIGIN, color=TAG_COLOR)
                                                  三維示意：兩個橢圓＋上下邊（不用 3D 場景）
剪切流與熱流（Figure 2、3）
    plates(width=8.0, gap=3.5, origin=ORIGIN)    兩塊板（下板固定、上板）＝VGroup(下, 上)；上板中心 = origin + gap/2 UP
    velocity_profile(width, gap, origin, u_top=2.0, n=7, color=MOMENTUM_COLOR)
                                                  線性剖面 u_x(z)：n 支水平箭頭，長度 ∝ z
    flying_molecule(target, theta, length, color, radius=0.1)
                                                  VGroup(點, 虛線路徑)：分子從 target + length·(−sin θ, cos θ) 飛到 target（θ 從 z 軸量）
    layer_line(width, z, origin, color, label_tex=None)
                                                  水平參考線（例如 z0 與 z0 + l cosθ）
    temperature_band(width, height, origin, n=24, cold=BLUE_E, hot=RED_E)
                                                  上熱下冷的漸層色帶（n 條矩形）
小工具
    arrow_between(p, q, color, buff=0)            Arrow，tip 小
"""
import numpy as np
from manimlib import *

DISK_COLOR = "#7FA7C9"
TAG_COLOR = YELLOW
FLASH_COLOR = WHITE
MOMENTUM_COLOR = BLUE_C
ENERGY_COLOR = ORANGE
PARTICLE_COLOR = "#7CE38B"
THEORY_COLOR = ORANGE
SIM_COLOR = BLUE_C
MUTED = GREY_B


class Box:
    def __init__(self, width=5.0, origin=ORIGIN, L=1.0):
        self.width, self.origin, self.L = width, np.array(origin, float), L
        self.frame = DashedVMobject(Square(side_length=width), num_dashes=60).set_stroke(GREY_B, 2)
        self.frame.move_to(self.origin)

    def p(self, xy):
        xy = np.asarray(xy, float)
        return self.origin + np.array([(xy[0] / self.L - 0.5) * self.width, (xy[1] / self.L - 0.5) * self.width, 0.0])

    def r(self, d):
        return d / self.L * self.width


def disks_group(box, xy, d, tagged=(), tag_color=TAG_COLOR):
    g = VGroup()
    rad = box.r(d) / 2
    for k, p in enumerate(xy):
        c = tag_color if k in tagged else DISK_COLOR
        g.add(Circle(radius=rad).set_fill(c, 0.9).set_stroke(c, 1).move_to(box.p(p)))
    return g


def disks_updater(box, sim, t_tracker):
    def f(group):
        xy = sim.positions_at(min(t_tracker.get_value(), sim.rec_until))
        for c, p in zip(group, xy):
            c.move_to(box.p(p))
        return group
    return f


def flash_at(point, radius=0.18):
    return Circle(radius=radius).set_stroke(FLASH_COLOR, 3).move_to(point)


def collisions_between(sim, t0, t1, i=None):
    out = []
    for (t, a, b) in sim.events:
        if t0 <= t < t1 and (i is None or i in (a, b)):
            xy = sim.positions_at(t)
            pa, pb = xy[a], xy[b]
            dr = pb - pa
            dr -= sim.L * np.round(dr / sim.L)
            out.append((t, (pa + dr / 2) % sim.L))
    return out


def _wrap_segment(a, b, L):
    """未折疊的線段 a→b 切成落在 [0,L)^2 裡的小段。"""
    pieces = []
    ts = [0.0, 1.0]
    for k in range(2):
        lo, hi = sorted((a[k], b[k]))
        for m in range(int(np.floor(lo / L)) + 1, int(np.floor(hi / L)) + 1):
            if b[k] != a[k]:
                ts.append((m * L - a[k]) / (b[k] - a[k]))
    ts = sorted(set(t for t in ts if 0 <= t <= 1))
    for s0, s1 in zip(ts[:-1], ts[1:]):
        p0, p1 = a + (b - a) * s0, a + (b - a) * s1
        mid = (p0 + p1) / 2
        shift = L * np.floor(mid / L)
        pieces.append((p0 - shift, p1 - shift))
    return pieces


def wrapped_path(box, pts, color=TAG_COLOR, stroke_width=3):
    g = VGroup()
    for (_, a), (_, b) in zip(pts[:-1], pts[1:]):
        for p0, p1 in _wrap_segment(np.asarray(a, float), np.asarray(b, float), box.L):
            if np.linalg.norm(p1 - p0) > 1e-9:
                g.add(Line(box.p(p0), box.p(p1)).set_stroke(color, stroke_width))
    return g


def unwrapped_path(origin, scale, pts, color=TAG_COLOR, stroke_width=2):
    o = np.array(origin, float)
    x0 = np.asarray(pts[0][1], float)
    pp = [o + scale * np.array([*(np.asarray(p, float) - x0), 0.0]) for _, p in pts]
    return VMobject().set_points_as_corners(pp).set_stroke(color, stroke_width)


def sweep_strip(p0, p1, half_width, color=TAG_COLOR, opacity=0.18):
    p0, p1 = np.array(p0, float), np.array(p1, float)
    L = np.linalg.norm(p1 - p0)
    body = Rectangle(width=max(L, 1e-3), height=2 * half_width).set_fill(color, opacity).set_stroke(color, 1.5)
    cap0 = Circle(radius=half_width).set_fill(color, opacity).set_stroke(color, 1.5).move_to(ORIGIN + L / 2 * LEFT)
    cap1 = Circle(radius=half_width).set_fill(color, opacity).set_stroke(color, 1.5).move_to(ORIGIN + L / 2 * RIGHT)
    g = VGroup(body, cap0, cap1)
    ang = np.arctan2(*(p1 - p0)[[1, 0]])
    g.rotate(ang)
    g.move_to((p0 + p1) / 2)
    return g


def cylinder_sketch(length=4.0, radius=0.5, origin=ORIGIN, color=TAG_COLOR):
    o = np.array(origin, float)
    e0 = Ellipse(width=0.5 * radius, height=2 * radius).set_stroke(color, 2).move_to(o + length / 2 * LEFT)
    e1 = Ellipse(width=0.5 * radius, height=2 * radius).set_stroke(color, 2).set_fill(color, 0.15).move_to(o + length / 2 * RIGHT)
    top = Line(o + length / 2 * LEFT + radius * UP, o + length / 2 * RIGHT + radius * UP).set_stroke(color, 2)
    bot = Line(o + length / 2 * LEFT + radius * DOWN, o + length / 2 * RIGHT + radius * DOWN).set_stroke(color, 2)
    fill = Rectangle(width=length, height=2 * radius).set_fill(color, 0.10).set_stroke(width=0).move_to(o)
    return VGroup(fill, e0, top, bot, e1)


def plates(width=8.0, gap=3.5, origin=ORIGIN):
    o = np.array(origin, float)
    lo = Rectangle(width=width, height=0.18).set_fill(GREY_C, 1).set_stroke(GREY_A, 1).move_to(o + (gap / 2 + 0.09) * DOWN)
    hi = Rectangle(width=width, height=0.18).set_fill(GREY_C, 1).set_stroke(GREY_A, 1).move_to(o + (gap / 2 + 0.09) * UP)
    return VGroup(lo, hi)


def velocity_profile(width=8.0, gap=3.5, origin=ORIGIN, u_top=2.0, n=7, color=MOMENTUM_COLOR):
    o = np.array(origin, float)
    g = VGroup()
    x0 = o[0] - width / 2 + 0.6
    for k in range(n):
        z = (k + 0.5) / n
        y = o[1] - gap / 2 + z * gap
        L = max(u_top * z, 0.08)
        g.add(Arrow(np.array([x0, y, 0]), np.array([x0 + L, y, 0]), buff=0, stroke_width=4,
                    max_tip_length_to_length_ratio=0.25).set_color(color))
    return g


def flying_molecule(target, theta, length, color=MOMENTUM_COLOR, radius=0.1):
    tgt = np.array(target, float)
    start = tgt + length * np.array([-np.sin(theta), np.cos(theta), 0.0])
    dot = Dot(start, radius=radius).set_color(color)
    path = DashedLine(start, tgt, dash_length=0.08).set_stroke(color, 2)
    return VGroup(dot, path)


def layer_line(width, z, origin=ORIGIN, color=GREY_B, label_tex=None, font_size=26):
    o = np.array(origin, float)
    ln = DashedLine(o + np.array([-width / 2, z, 0]), o + np.array([width / 2, z, 0]), dash_length=0.12).set_stroke(color, 2)
    g = VGroup(ln)
    if label_tex:
        g.add(Tex(label_tex, font_size=font_size).set_color(color).next_to(ln, RIGHT, buff=0.15))
    return g


def temperature_band(width=8.0, height=3.5, origin=ORIGIN, n=24, cold=BLUE_E, hot=RED_E):
    o = np.array(origin, float)
    g = VGroup()
    for k in range(n):
        c = interpolate_color(cold, hot, (k + 0.5) / n)
        r = Rectangle(width=width, height=height / n).set_fill(c, 0.55).set_stroke(width=0)
        r.move_to(o + np.array([0, -height / 2 + (k + 0.5) * height / n, 0]))
        g.add(r)
    return g


def arrow_between(p, q, color=WHITE, buff=0.0, stroke_width=4):
    return Arrow(np.array(p, float), np.array(q, float), buff=buff, stroke_width=stroke_width,
                 max_tip_length_to_length_ratio=0.2).set_color(color)
