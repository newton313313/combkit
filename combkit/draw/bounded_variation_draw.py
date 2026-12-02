"""
bounded_variation_draw.py（由 apostol_ma 的 codes\\utils\\ma_bv_draw.py 同步）—— Apostol 第 6 章的畫圖元件（ManimGL 1.7.2；場景記作 BD：from combkit.draw import bounded_variation_draw as BD）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_bv.py（BV）來；
座標軸與曲線沿用第 4 章的 LD.plot_axes、LD.curve、LD.hole、LD.solid（utils\\ma_limits_draw.py）。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色（固定，全章一致）：GRAPH_COLOR（函數圖形，藍白）、PART_COLORS（分割的第 k 段，輪流四色）、V_COLOR（V(x)，橘）、
    D_COLOR（D = V − f，青）、P_COLOR／N_COLOR（正、負變差，綠、紅）、POLY_COLOR（內接折線，黃）、OK_COLOR、BAD_COLOR、NA_COLOR

一、VariationMeter(f, x_range, y_range, width=6, height=4, meter_unit=None)：變差計（主線，非書上的名字）
    .axes、.graph
    .partition(P) → VGroup：分割點的刻度（x 軸上）、圖上的點、相鄰點的弦（灰）、每段的 |Δf_k| 鉛直線段（畫在 x_k，第 k 段顏色 PART_COLORS）
        回傳物件有 .sum（Σ|Δf_k|，float）、.ticks、.dots、.chords、.segs
    .meter(P, x=None) → VGroup：座標框右邊的直條，把 |Δf_k| 按同樣的顏色一段一段疊起來；.top 是條頂的點、.label 是「Σ = …」
        meter_unit = 每 1 單位變差的高度（預設 = y 軸的單位長，和左邊的鉛直線段一樣長）；x = 直條的 x 位置（預設在座標框右邊 0.6）
        直條常常比座標框高：用 .fit_meter(v_max, top=2.5) 把 meter_unit 設成「v_max 剛好到 y = top」
    .meter_line(value, text=None, color=V_COLOR, x=None) → VGroup：直條旁的虛線水平線（例如上界 V_f 或 A(b − a)）
二、jump_graph(axes, f, jumps, x0, x1, f_left=None, color=GRAPH_COLOR) → VGroup：在 jumps 處斷開的圖形；每個跳點畫
    實心點 (x, f(x)) 與空心點 (x, f(x−))（f_left 預設 f(x − 1e−9)）；.pieces、.dots[x]
三、BVBoard(font_size=22)：「有界變差嗎」記分板（主線，非書上）：BV.BV_ROWS 7 列 × BV.BV_COLS 3 欄（在 [0,1] 連續、f' 有界、有界變差）
    .fill_now(cells)、.fill_anim(cells) → 動畫（✓ 綠、✗ 紅、— 灰）；.cell_box、.row_box、.col_box；.reason(row, col, font_size=24) → 該格的理由（Tex）
四、PathPlot(X, Y, t_range, x_range, y_range, width=5, height=4, n=600)：平面路徑 (X(t), Y(t))（主線「內接折線」，非書上的名字）
    .axes、.curve、.point(t) → 座標點、.dot(t, color) → Dot
    .polygon(ts, color=POLY_COLOR) → VGroup(lines, dots)：內接折線；.length 是 Λ_f(P)（float）
五、time_line(a, b, ts, width=5, labels=None, color=POLY_COLOR) → VGroup：參數區間 [a, b] 的數線與分割點 t_k（.line、.marks）
"""
import math

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

from combkit.draw import real_complex_draw as MD
from combkit import bounded_variation as BV
from combkit.draw import limits_continuity_draw as LD

GRAPH_COLOR = LD.GRAPH_COLOR
PART_COLORS = [YELLOW, TEAL_B, PINK, GREEN_B]
V_COLOR = ORANGE
D_COLOR = TEAL
P_COLOR = GREEN
N_COLOR = RED
POLY_COLOR = YELLOW
OK_COLOR = GREEN
BAD_COLOR = RED
NA_COLOR = GREY_B
GRID_COLOR = GREY_D
CHORD_COLOR = GREY_B


def tex(s, size=30, color=WHITE):
    return MD.tex(s, size, color)


def _fmt(v):
    v = float(v)
    return f"{v:.0f}" if abs(v - round(v)) < 1e-9 else f"{v:.3f}".rstrip("0")


# =============================================================================
# 一、變差計
# =============================================================================
class VariationMeter(VGroup):
    def __init__(self, f, x_range, y_range, width=6, height=4, meter_unit=None, font_size=20, n=600, **kw):
        super().__init__(**kw)
        self.f, self.xr, self.yr = f, x_range, y_range
        self.axes = LD.plot_axes(x_range, y_range, width, height, font_size=font_size)
        self.graph = LD.curve(self.axes, f, x_range[0], x_range[1], n=n, ylim=(y_range[0], y_range[1]))
        self.add(self.axes, self.graph)
        self._unit_y = self.axes.c2p(0, 1)[1] - self.axes.c2p(0, 0)[1]
        self.meter_unit = meter_unit

    def fit_meter(self, v_max, top=2.5):
        self.meter_unit = (top - self._base()) / float(v_max)
        return self

    def _mu(self):
        return self._unit_y if self.meter_unit is None else self.meter_unit

    def partition(self, P, colors=None):
        colors = colors or PART_COLORS
        P = [float(p) for p in P]
        ys = [float(self.f(p)) for p in P]
        ticks, dots, chords, segs = VGroup(), VGroup(), VGroup(), VGroup()
        for p, y in zip(P, ys):
            b = self.axes.c2p(p, 0)
            ticks.add(Line(b + 0.12 * DOWN, b + 0.12 * UP).set_stroke(WHITE, 3))
            dots.add(Dot(self.axes.c2p(p, y), radius=0.055).set_fill(WHITE, 1))
        for k, (a, b, ya, yb) in enumerate(zip(P, P[1:], ys, ys[1:])):
            chords.add(Line(self.axes.c2p(a, ya), self.axes.c2p(b, yb)).set_stroke(CHORD_COLOR, 2))
            segs.add(Line(self.axes.c2p(b, ya), self.axes.c2p(b, yb)).set_stroke(colors[k % len(colors)], 5))
        g = VGroup(ticks, chords, segs, dots)
        g.ticks, g.dots, g.chords, g.segs = ticks, dots, chords, segs
        g.sum = sum(abs(yb - ya) for ya, yb in zip(ys, ys[1:]))
        g.values = ys
        return g

    def _meter_x(self, x):
        return self.axes.get_right()[0] + 0.6 if x is None else x

    def _base(self):
        return self.axes.c2p(self.xr[0], 0)[1] if self.yr[0] <= 0 <= self.yr[1] else self.axes.get_bottom()[1]

    def meter(self, P, x=None, colors=None, width=0.32, font_size=24):
        colors = colors or PART_COLORS
        P = [float(p) for p in P]
        ys = [float(self.f(p)) for p in P]
        x = self._meter_x(x)
        y0, mu = self._base(), self._mu()
        bar = VGroup()
        frame = Line(np.array([x, y0, 0]), np.array([x, y0 + 0.001, 0])).set_stroke(GREY_B, 1)
        h = 0.0
        for k, (ya, yb) in enumerate(zip(ys, ys[1:])):
            d = abs(yb - ya) * mu
            if d > 1e-6:
                bar.add(Rectangle(width=width, height=d).move_to(np.array([x, y0 + h + d / 2, 0]))
                        .set_stroke(BLACK, 1).set_fill(colors[k % len(colors)], 0.9))
            h += d
        top = np.array([x, y0 + h, 0])
        s = sum(abs(yb - ya) for ya, yb in zip(ys, ys[1:]))
        label = tex(r"\Sigma=" + _fmt(s), font_size).next_to(top, UP, buff=0.12)
        g = VGroup(frame, bar, label)
        g.bar, g.top, g.label, g.sum = bar, top, label, s
        return g

    def meter_line(self, value, text=None, color=V_COLOR, x=None, half=0.45, font_size=22):
        x = self._meter_x(x)
        y = self._base() + float(value) * self._mu()
        ln = DashedLine(np.array([x - half, y, 0]), np.array([x + half, y, 0])).set_stroke(color, 3)
        g = VGroup(ln)
        if text:
            g.add(tex(text, font_size, color).next_to(ln, RIGHT, buff=0.1))
        return g


# =============================================================================
# 二、有跳躍的圖形
# =============================================================================
def jump_graph(axes, f, jumps, x0, x1, f_left=None, color=GRAPH_COLOR, width=4, n=200, radius=0.06):
    js = sorted(float(j) for j in jumps if x0 < float(j) < x1)
    fl = f_left or (lambda x: f(x - 1e-9))
    edges = [float(x0)] + js + [float(x1)]
    pieces, dots = VGroup(), {}
    for a, b in zip(edges, edges[1:]):
        bb = b - 1e-9 if b in js else b
        xs = np.linspace(a, bb, max(2, int(n * (b - a) / (x1 - x0)) + 2))
        pieces.add(VMobject().set_points_as_corners([axes.c2p(x, float(f(x))) for x in xs]).set_stroke(color, width))
    g = VGroup(pieces)
    for j in js:
        d = VGroup(LD.hole(axes, j, float(fl(j)), color, radius), LD.solid(axes, j, float(f(j)), color, radius))
        dots[j] = d
        g.add(d)
    g.pieces, g.dots = pieces, dots
    return g


# =============================================================================
# 三、有界變差記分板
# =============================================================================
class BVBoard(VGroup):
    NAME_W = 2.1
    COL_W = 1.9
    ROW_H = 0.5
    COLOR = dict(yes=OK_COLOR, no=BAD_COLOR, na=NA_COLOR)

    def __init__(self, font_size=22, **kw):
        super().__init__(**kw)
        self.fs = font_size
        self.rows = [r for r, _ in BV.BV_ROWS]
        self.cols = [c for c, _ in BV.BV_COLS]
        n, m = len(self.rows), len(self.cols)
        W = self.NAME_W + m * self.COL_W
        grid = VGroup()
        for i in range(n + 2):
            y = -i * self.ROW_H
            grid.add(Line(np.array([0, y, 0]), np.array([W, y, 0])).set_stroke(GRID_COLOR, 2 if i in (0, 1, n + 1) else 1.2))
        for x in [0, self.NAME_W] + [self.NAME_W + (j + 1) * self.COL_W for j in range(m)]:
            grid.add(Line(np.array([x, 0, 0]), np.array([x, -(n + 1) * self.ROW_H, 0])).set_stroke(GRID_COLOR, 1.2))
        self.grid = grid
        self._origin = Dot(ORIGIN, radius=0.001).set_opacity(0)
        self._unit = Dot(RIGHT, radius=0.001).set_opacity(0)
        heads = VGroup(tex(r"f(x)", font_size + 4, GREY_A).move_to(self._raw(0, None)))
        for j, (c, parts) in enumerate(BV.BV_COLS):
            mob = mixed(*parts, font_size=font_size, color=GREY_A)
            if mob.get_width() > self.COL_W - 0.1:
                mob.set_width(self.COL_W - 0.1)
            heads.add(mob.move_to(self._raw(0, j)))
        names = VGroup(*[tex(t, font_size + 4).move_to(self._raw(i + 1, None)) for i, (_, t) in enumerate(BV.BV_ROWS)])
        for nm in names:
            if nm.get_height() > self.ROW_H - 0.08:
                nm.set_height(self.ROW_H - 0.08)
            if nm.get_width() > self.NAME_W - 0.1:
                nm.set_width(self.NAME_W - 0.1)
        self.heads, self.names = heads, names
        self.marks = {}
        self.add(grid, heads, names, self._origin, self._unit)
        self.center()

    def _raw(self, i, j):
        x = self.NAME_W / 2 if j is None else self.NAME_W + (j + 0.5) * self.COL_W
        return np.array([x, -(i + 0.5) * self.ROW_H, 0])

    def _scale(self):
        return self._unit.get_center()[0] - self._origin.get_center()[0]

    def _pos(self, i, j):
        return self._origin.get_center() + self._scale() * self._raw(i, j)

    def _make(self, row, col):
        i, j = self.rows.index(row) + 1, self.cols.index(col)
        state, _ = BV.BV_BOARD[(row, col)]
        sym = {"yes": r"\checkmark", "no": r"\times", "na": r"\text{---}"}[state]
        mob = tex(sym, self.fs + (8 if state in ("yes", "no") else 2), self.COLOR[state])
        mob.scale(self._scale())
        return mob.move_to(self._pos(i, j))

    def fill_now(self, cells):
        for c in cells:
            if c not in self.marks:
                self.marks[c] = self._make(*c)
                self.add(self.marks[c])
        return self

    def fill_anim(self, cells, lag_ratio=0.06):
        new = []
        for c in cells:
            if c not in self.marks:
                self.marks[c] = self._make(*c)
                self.add(self.marks[c])
                new.append(self.marks[c])
        return LaggedStart(*[FadeIn(m, scale=1.3) for m in new], lag_ratio=lag_ratio)

    def _box(self, i0, i1, j0, j1, color):
        s, a = self._scale(), self._origin.get_center()
        x0 = 0 if j0 is None else self.NAME_W + j0 * self.COL_W
        x1 = self.NAME_W if j1 is None else self.NAME_W + (j1 + 1) * self.COL_W
        y0, y1 = -i0 * self.ROW_H, -(i1 + 1) * self.ROW_H
        return Rectangle(width=(x1 - x0) * s, height=(y0 - y1) * s).move_to(a + s * np.array([(x0 + x1) / 2, (y0 + y1) / 2, 0])).set_stroke(color, 3)

    def cell_box(self, row, col, color=YELLOW):
        i, j = self.rows.index(row) + 1, self.cols.index(col)
        return self._box(i, i, j, j, color)

    def row_box(self, row, color=YELLOW):
        i = self.rows.index(row) + 1
        return self._box(i, i, None, len(self.cols) - 1, color)

    def col_box(self, col, color=YELLOW):
        j = self.cols.index(col)
        return self._box(0, len(self.rows), j, j, color)

    def reason(self, row, col, font_size=24):
        state, t = BV.BV_BOARD[(row, col)]
        return tex(t, font_size, self.COLOR[state])


# =============================================================================
# 四、平面路徑與內接折線
# =============================================================================
class PathPlot(VGroup):
    def __init__(self, X, Y, t_range, x_range, y_range, width=5, height=4, n=600, color=GRAPH_COLOR, font_size=20, labels=True, **kw):
        super().__init__(**kw)
        self.X, self.Y, self.tr = X, Y, t_range
        self.axes = LD.plot_axes(x_range, y_range, width, height, labels=labels, font_size=font_size)
        ts = np.linspace(t_range[0], t_range[1], n)
        self.curve = VMobject().set_points_as_corners([self.axes.c2p(X(t), Y(t)) for t in ts]).set_stroke(color, 4)
        self.add(self.axes, self.curve)

    def point(self, t):
        return self.axes.c2p(self.X(t), self.Y(t))

    def dot(self, t, color=WHITE, radius=0.06):
        return Dot(self.point(t), radius=radius).set_fill(color, 1)

    def polygon(self, ts, color=POLY_COLOR, width=3, radius=0.055):
        ts = [float(t) for t in ts]
        pts = [self.point(t) for t in ts]
        lines = VGroup(*[Line(a, b).set_stroke(color, width) for a, b in zip(pts, pts[1:])])
        dots = VGroup(*[Dot(p, radius=radius).set_fill(color, 1) for p in pts])
        g = VGroup(lines, dots)
        g.lines, g.dots = lines, dots
        g.length = BV.poly_len(self.X, self.Y, ts)
        return g


def time_line(a, b, ts, width=5, labels=None, color=POLY_COLOR, font_size=22):
    """參數區間 [a, b]（a、b 是 float）與分割點 ts；labels = 端點標籤（TeX 字串兩個，預設 a、b 的數值）。"""
    line = Line(np.array([-width / 2, 0, 0]), np.array([width / 2, 0, 0])).set_stroke(GREY_A, 2.5)
    pos = lambda t: np.array([-width / 2 + width * (float(t) - a) / (b - a), 0, 0])
    marks = VGroup(*[Dot(pos(t), radius=0.05).set_fill(color, 1) for t in ts])
    la, lb = labels or (_fmt(a), _fmt(b))
    ends = VGroup(tex(la, font_size, GREY_A).next_to(pos(a), DOWN, buff=0.12), tex(lb, font_size, GREY_A).next_to(pos(b), DOWN, buff=0.12))
    g = VGroup(line, marks, ends)
    g.line, g.marks, g.ends, g.pos = line, marks, ends, pos
    return g
