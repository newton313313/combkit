# 由 combkit/tools/sync_from_atom_zen.py 從 atom_zen 專案的 codes/utils/nv_draw.py 複製；請改 atom_zen 那份再同步。
"""
nv_draw.py —— atom_zen（Saiphet & Braun, PRA 2025）共用的 ManimGL 畫圖元件。

    R_COLORS                     間距 r（nm）→ 顏色（和論文圖 8、9 的配色一致：1.5 藍、2.0 綠、2.5 橙、3.0 紅、3.5 紫、4.0 灰）
    G_STYLES                     γ → 線型（0 實線、1 虛線、5 點線），回傳 dict(dash=..)
    level_diagram(levels, labels, ...)   水平能階線＋右側標籤；回傳 VGroup(lines, labels)，lines[i] 是第 i 條
    nv_center(scale)             鑽石裡一個 NV 的示意：碳（灰）四面體、氮（藍）、空位（虛線圈）、主軸箭頭
    nv_chain(N, r_vis, ...)      沿 (1,1)/√2 方向（畫面上是斜線）排列的 N 顆 NV，每顆一個小箭頭；回傳 VGroup(dots, arrows)
    tn_chain(N, kind, ...)       張量圖：kind = "mps"（每個圓一條向上的腿）、"mpo"（上下各一條）、"mpdo"（一條粗腿）
                                  回傳 VGroup(nodes, bonds, legs)；bonds[i] 是第 i、i+1 個之間的鍵
    plot_frame(x_range, y_range, width, height, x_label, y_label, ...)   Axes＋刻度數字＋軸標籤（字串以 $ 開頭是 LaTeX）
    curve(axes, xs, ys, color, width, dash)  資料點連成折線（不平滑，避免過衝）
    sv_bars(values, ...)         奇異值長條圖（可取 log10），回傳 VGroup(bars)
    dim_bar(value, max_log, ...) 以 log10 長度表示的維度條（用來比 3^N 與 9^N）
    legend(items, ...)           [(顏色, 文字, dash)] → 小圖例
所有元件只畫圖，不做數學；數字一律從 utils.nv_core 來。
注意：ManimGL 1.7.2 的 Dot、Circle 不吃 color=，要寫 fill_color=／stroke_color=（本模組已照做）。
"""
import math

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

R_COLORS = {1.5: "#4A90E2", 2.0: "#3CC46A", 2.5: "#F5A623", 3.0: "#E8553E", 3.5: "#A77BD8", 4.0: "#9AA0A6"}
G_STYLES = {0: None, 1: 0.12, 5: 0.04}
CARBON = "#8E8E93"
NITROGEN = "#4A90E2"
VACANCY = "#FFD166"
SPIN_COLOR = "#FF6B6B"


def _label(text, font_size=24, color=WHITE):
    if isinstance(text, Mobject):
        return text
    if text.startswith("$"):
        return Tex(text.strip("$"), font_size=font_size * 1.25, fill_color=color)
    return zh(text, font_size=font_size, color=color)


def level_diagram(levels, labels, width=1.6, scale=1.0, colors=None, label_size=24, x=0.0, y0=0.0):
    """levels：能量（任意單位）；scale：單位→畫面高度。標籤放在線的右邊。"""
    lines, labs = VGroup(), VGroup()
    for i, (E, lab) in enumerate(zip(levels, labels)):
        c = colors[i] if colors else WHITE
        ln = Line(LEFT * width / 2, RIGHT * width / 2, stroke_width=4, color=c).move_to([x, y0 + E * scale, 0])
        lines.add(ln)
        t = _label(lab, label_size, c).next_to(ln, RIGHT, buff=0.15)
        labs.add(t)
    return VGroup(lines, labs)


def nv_center(scale=1.0, show_axis=True):
    """二維投影的 NV 示意：中心是空位，三個碳＋一個氮在四面體頂點；主軸（N–V 連線）畫成箭頭。"""
    s = scale
    V = ORIGIN
    pts = [np.array([0, 1.2, 0]), np.array([-1.1, -0.45, 0]), np.array([1.1, -0.45, 0]), np.array([0.25, -0.15, 0])]
    pts = [p * s for p in pts]
    g = VGroup()
    bonds = VGroup(*[DashedLine(V, p, dash_length=0.06 * s, color=CARBON, stroke_width=2) for p in pts])
    carbons = VGroup(*[Dot(p, radius=0.13 * s, fill_color=CARBON) for p in pts[1:]])
    nitro = Dot(pts[0], radius=0.16 * s, fill_color=NITROGEN)
    vac = Circle(radius=0.17 * s, stroke_color=VACANCY, stroke_width=3).move_to(V)
    vac_d = DashedVMobject(vac, num_dashes=10)
    g.add(bonds, carbons, nitro, vac_d)
    if show_axis:
        ax = Arrow(V + DOWN * 0.9 * s, pts[0] + UP * 0.7 * s, buff=0, color=SPIN_COLOR, stroke_width=4)
        g.add(ax)
    return g


def nv_chain(N, r_vis=0.9, origin=ORIGIN, radius=0.14, arrow_len=0.45, color=NITROGEN, direction=None):
    """N 顆 NV 沿 direction（預設畫面上的 (1, 0.55) 斜線）等距排列；每顆附一個向上的自旋箭頭（主軸同向）。"""
    d = np.array([1.0, 0.55, 0.0]) if direction is None else np.asarray(direction, float)
    d = d / np.linalg.norm(d)
    start = np.asarray(origin, float) - d * r_vis * (N - 1) / 2
    dots, arrows = VGroup(), VGroup()
    for i in range(N):
        p = start + d * r_vis * i
        dots.add(Dot(p, radius=radius, fill_color=color))
        arrows.add(Arrow(p, p + UP * arrow_len, buff=0, stroke_width=3, color=SPIN_COLOR,
                         max_tip_length_to_length_ratio=0.35))
    return VGroup(dots, arrows)


def tn_chain(N, kind="mps", spacing=1.0, radius=0.22, origin=ORIGIN, color=BLUE, leg=0.55, thick=10):
    """張量圖。mps：一條向上的物理腿；mpo：上下各一條；mpdo：一條粗腿（維度 d²）。"""
    start = np.asarray(origin, float) - RIGHT * spacing * (N - 1) / 2
    nodes, bonds, legs = VGroup(), VGroup(), VGroup()
    for i in range(N):
        p = start + RIGHT * spacing * i
        nodes.add(Circle(radius=radius, stroke_color=WHITE, fill_color=color, fill_opacity=0.85, stroke_width=2).move_to(p))
        if kind == "mps":
            legs.add(Line(p + UP * radius, p + UP * (radius + leg), stroke_width=4, color=WHITE))
        elif kind == "mpo":
            legs.add(VGroup(Line(p + UP * radius, p + UP * (radius + leg), stroke_width=4, color=WHITE),
                            Line(p + DOWN * radius, p + DOWN * (radius + leg), stroke_width=4, color=WHITE)))
        else:
            legs.add(Line(p + UP * radius, p + UP * (radius + leg), stroke_width=thick, color=WHITE))
    for i in range(N - 1):
        a = nodes[i].get_center() + RIGHT * radius
        b = nodes[i + 1].get_center() + LEFT * radius
        bonds.add(Line(a, b, stroke_width=4, color=GREY_B))
    g = VGroup(bonds, legs, nodes)
    return g


def plot_frame(x_range, y_range, width=6.0, height=3.6, x_label=None, y_label=None, font_size=20,
               x_decimals=2, y_decimals=1, label_size=24, with_numbers=True):
    ax = Axes(x_range=x_range, y_range=y_range, width=width, height=height,
              axis_config=dict(stroke_width=2, include_tip=False, tick_size=0.05))
    g = VGroup(ax)
    if with_numbers:
        xs = np.arange(x_range[0], x_range[1] + 1e-9, x_range[2])
        ys = np.arange(y_range[0], y_range[1] + 1e-9, y_range[2])
        nx = VGroup(*[Tex(f"{v:.{x_decimals}f}", font_size=font_size).next_to(ax.c2p(v, y_range[0]), DOWN, buff=0.12)
                      for v in xs])
        ny = VGroup(*[Tex(f"{v:.{y_decimals}f}", font_size=font_size).next_to(ax.c2p(x_range[0], v), LEFT, buff=0.12)
                      for v in ys])
        g.add(nx, ny)
    if x_label:
        g.add(_label(x_label, label_size).next_to(ax.x_axis, DOWN, buff=0.5 if with_numbers else 0.2))
    if y_label:
        yl = _label(y_label, label_size)
        yl.next_to(ax.y_axis, UP, buff=0.15).align_to(ax.y_axis, LEFT)
        g.add(yl)
    return g


def curve(axes, xs, ys, color=WHITE, width=3, dash=None):
    pts = [axes.c2p(float(x), float(y)) for x, y in zip(xs, ys)]
    m = VMobject(stroke_color=color, stroke_width=width)
    m.set_points_as_corners(pts)
    if dash:
        m = DashedVMobject(m, num_dashes=max(8, int(m.get_arc_length() / dash)))
        m.set_stroke(color, width)
    return m


def sv_bars(values, width=5.0, height=2.5, log=True, floor=-8, color=BLUE, gap=0.15):
    """奇異值長條圖：log=True 時高度 ∝ (log10 v − floor)。"""
    vals = np.asarray(values, float)
    if log:
        h = np.clip(np.log10(np.maximum(vals, 10.0 ** floor)) - floor, 0, None) / (-floor)
    else:
        h = vals / vals.max()
    n = len(vals)
    bw = width / n
    bars = VGroup()
    for i, hi in enumerate(h):
        r = Rectangle(width=bw * (1 - gap), height=max(hi * height, 0.01), stroke_width=0,
                      fill_color=color, fill_opacity=0.9)
        r.move_to(RIGHT * (i + 0.5) * bw, aligned_edge=DOWN)
        bars.add(r)
    return bars


def dim_bar(value, max_log=12.0, length=6.0, height=0.32, color=BLUE):
    """以 log10(value) 為長度的橫條（左端對齊原點）。"""
    L = length * min(math.log10(value), max_log) / max_log
    return Rectangle(width=max(L, 0.02), height=height, stroke_width=0, fill_color=color, fill_opacity=0.9) \
        .move_to(ORIGIN, aligned_edge=LEFT)


def legend(items, font_size=20, line_len=0.5, buff=0.12):
    rows = VGroup()
    for color, text, dash in items:
        ln = Line(ORIGIN, RIGHT * line_len, stroke_width=4, color=color)
        if dash:
            ln = DashedLine(ORIGIN, RIGHT * line_len, dash_length=dash, stroke_width=4, color=color)
        rows.add(VGroup(ln, _label(text, font_size, color)).arrange(RIGHT, buff=0.15))
    return rows.arrange(DOWN, aligned_edge=LEFT, buff=buff)
