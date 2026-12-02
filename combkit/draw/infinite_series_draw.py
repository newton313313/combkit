"""
infinite_series_draw.py（由 apostol_ma 的 codes\\utils\\ma_series_draw.py 同步）—— Apostol 第 8 章的畫圖元件（ManimGL 1.7.2；場景記作 ED：from combkit.draw import infinite_series_draw as ED）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_series.py（SE）來；
座標軸與曲線沿用第 4 章的 LD.plot_axes、LD.curve（utils\\ma_limits_draw.py）；複數平面用第 1 章的 MD.cplane。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色（固定，全章一致）：TERM_COLOR（項 a_n，藍白）、SUM_COLOR（部分和 s_n，黃）、LIMIT_COLOR（極限、和的虛線，白）、
    POS_COLOR（正項，綠）、NEG_COLOR（負項，紅）、UP_COLOR（上極限、尾端 sup，橘）、LO_COLOR（下極限、尾端 inf，青）、
    MEAN_COLOR（Cesàro 平均 σ_n，粉紅）、OK_COLOR、BAD_COLOR

一、SumWalk(n_range, y_range, width=10, height=3.6, font_size=20, x_name="n", y_name=None)：「部分和軌跡」（主線，非書上的名字）
    橫軸 n、縱軸數值的座標框；把數列或部分和畫成一排點，可以加極限的虛線、ε 帶、尾端的上下包絡。
    n_range、y_range 給 LD.plot_axes（起點必須是 step 的整數倍）。**y 範圍要含 0**：橫軸一律畫在 y = 0，範圍不含 0（例如 (0.3, 0.6)）時
    橫軸會跑到圖框外，被 assert_in_frame 抓到（場景代理人 B 回報）。x_name 和 level(0, 標籤) 的標籤都在橫軸右端外，會疊在一起：要標 0 的那條線時傳 x_name=None。
    .axes；.pt(n, v)；.dots(vals, start=1, color=SUM_COLOR, radius=0.05) → VGroup（超出 y 範圍的點不畫，.skipped 記下來）
    .hops(vals, start=1, color=SUM_COLOR, width=2) → 依序連起來的折線（看部分和怎麼跳）
    .stems(vals, start=1, colors=(POS_COLOR, NEG_COLOR), width=4) → 從 0 到 a_n 的直條（正綠負紅）
    .level(v, tex=None, color=LIMIT_COLOR) → 橫跨整個座標框的虛線＋右端標籤
    .band(center, eps, color=TEAL, opacity=0.18) → 橫帶 [center − ε, center + ε]（Cauchy、極限的 ε）
    .envelope(vals, start=1, color=UP_COLOR) → 折線（尾端 sup u_n、inf v_n 的包絡）
    .n_mark(N, tex=None, color=YELLOW) → 直的虛線（N 之後）
二、SeriesBoard(font_size=22)：「收斂嗎」記分板（主線，非書上）：SE.SE_ROWS 8 列 × SE.SE_COLS 4 欄
    （項 → 0、部分和有界、收斂、絕對收斂）；.fill_now(cells)、.fill_anim(cells)、.cell_box、.row_box、.col_box、
    .reason(row, col, font_size=24)；SE.SE_STAGES["A802"…"A806"]；A807 整張收尾（col_box("abs")：重排後和不變的只有這一欄打勾的列）
三、DoubleGrid(m_max, n_max, cell=0.5, font_size=18)：二重數列的格子（A808、A809；列 m 往下、行 n 往右）
    .center_of(m, n)；.cells（dict）；.fill(f, colors=None, opacity=0.55) → 依 f(m, n) 的正負上色（正綠負紅、0 不上色）
    .values(f, fmt=str, font_size=None) → 每格寫數字；.path(order, color=YELLOW) → 依序連各格中心的折線（排列 g）
    .highlight(cells, color=YELLOW) → 框住指定格；.diagonal(d) → m + n = d 的格；.square(p) → p × p 的角落；
    .shell(p) → max(m, n) = p 的 L 形殼；.hyperbola(N) → m·n = N 的格（Dirichlet 乘積）
四、小工具
    unit_walk(plane, x, n, color=SUM_COLOR) → 複數平面上 Σ_{k≤n} e^{ikx} 的箭頭鏈（.heads 是各部分和的點）
    walk_circle(plane, x, color=TEAL) → 部分和所在的圓（圓心 e^{ix}/(1 − e^{ix})、半徑 1/(2 sin(x/2))）
    staircase(axes, f, k0, k1, side="left", color=SUM_COLOR, opacity=0.35) → 積分判別法的長條：[k, k+1] 上高 f(k)（left）或 f(k+1)（right）
    pos_neg_line(nl, terms, start_value=0, …) → 數線上一段一段的跳（重排時看部分和怎麼走）
"""
import math

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

from combkit.draw import real_complex_draw as MD
from combkit import infinite_series as SE
from combkit.draw import limits_continuity_draw as LD

TERM_COLOR = LD.GRAPH_COLOR
SUM_COLOR = YELLOW
LIMIT_COLOR = WHITE
POS_COLOR = GREEN
NEG_COLOR = RED
UP_COLOR = ORANGE
LO_COLOR = TEAL
MEAN_COLOR = PINK
OK_COLOR = GREEN
BAD_COLOR = RED
NA_COLOR = GREY_B
GRID_COLOR = GREY_D


def tex(s, size=30, color=WHITE):
    return MD.tex(s, size, color)


# =============================================================================
# 一、部分和軌跡
# =============================================================================
class SumWalk(VGroup):
    def __init__(self, n_range, y_range, width=10, height=3.6, font_size=20, x_name="n", y_name=None, **kw):
        super().__init__(**kw)
        self.nr, self.yr = n_range, y_range
        self.axes = LD.plot_axes(n_range, y_range, width, height, font_size=font_size)
        self.add(self.axes)
        if x_name:
            self.x_name = tex(x_name, font_size + 4, GREY_A).next_to(self.axes.c2p(n_range[1], 0), RIGHT, buff=0.15)
            self.add(self.x_name)
        if y_name:
            self.y_name = tex(y_name, font_size + 4, GREY_A).next_to(self.axes.c2p(n_range[0], y_range[1]), UP, buff=0.12)
            self.add(self.y_name)

    def pt(self, n, v):
        return self.axes.c2p(float(n), float(v))

    def _inside(self, v):
        return self.yr[0] - 1e-9 <= float(v) <= self.yr[1] + 1e-9

    def dots(self, vals, start=1, color=SUM_COLOR, radius=0.05):
        g, skipped = VGroup(), []
        for k, v in enumerate(vals):
            n = start + k
            if self._inside(v):
                g.add(Dot(self.pt(n, v), radius=radius).set_fill(color, 1))
            else:
                skipped.append(n)
        g.skipped = skipped
        return g

    def hops(self, vals, start=1, color=SUM_COLOR, width=2):
        pts = [self.pt(start + k, min(max(float(v), self.yr[0]), self.yr[1])) for k, v in enumerate(vals)]
        return VMobject().set_points_as_corners(pts).set_stroke(color, width, opacity=0.8)

    def stems(self, vals, start=1, colors=(POS_COLOR, NEG_COLOR), width=4):
        g = VGroup()
        for k, v in enumerate(vals):
            v = min(max(float(v), self.yr[0]), self.yr[1])
            n = start + k
            g.add(Line(self.pt(n, 0), self.pt(n, v)).set_stroke(colors[0] if v >= 0 else colors[1], width))
        return g

    def level(self, v, text=None, color=LIMIT_COLOR, font_size=24):
        ln = DashedLine(self.pt(self.nr[0], v), self.pt(self.nr[1], v), dash_length=0.1).set_stroke(color, 2)
        g = VGroup(ln)
        if text:
            g.add(tex(text, font_size, color).next_to(ln, RIGHT, buff=0.1))
        return g

    def band(self, center, eps, color=TEAL, opacity=0.18):
        c, e = float(center), float(eps)
        x0, x1 = self.nr[0], self.nr[1]
        return Polygon(self.pt(x0, c - e), self.pt(x1, c - e), self.pt(x1, c + e), self.pt(x0, c + e)) \
            .set_fill(color, opacity).set_stroke(color, 1.5)

    def envelope(self, vals, start=1, color=UP_COLOR, width=3):
        pts = [self.pt(start + k, v) for k, v in enumerate(vals) if self._inside(v)]
        return VMobject().set_points_as_corners(pts).set_stroke(color, width)

    def n_mark(self, N, text=None, color=YELLOW, font_size=22):
        ln = DashedLine(self.pt(N, self.yr[0]), self.pt(N, self.yr[1])).set_stroke(color, 2)
        g = VGroup(ln)
        if text:
            g.add(tex(text, font_size, color).next_to(ln, UP, buff=0.08))
        return g


# =============================================================================
# 二、「收斂嗎」記分板
# =============================================================================
class SeriesBoard(VGroup):
    NAME_W = 3.2
    COL_W = 1.7
    ROW_H = 0.6
    COLOR = dict(yes=OK_COLOR, no=BAD_COLOR, na=NA_COLOR)

    def __init__(self, font_size=22, **kw):
        super().__init__(**kw)
        self.fs = font_size
        self.rows = [r for r, _ in SE.SE_ROWS]
        self.cols = [c for c, _ in SE.SE_COLS]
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
        heads = VGroup(tex(r"\sum a_n", font_size + 4, GREY_A).move_to(self._raw(0, None)))
        for j, (c, parts) in enumerate(SE.SE_COLS):
            mob = VGroup(*[mixed(*ln, font_size=font_size - 2, color=GREY_A) for ln in parts]).arrange(DOWN, buff=0.04)
            if mob.get_width() > self.COL_W - 0.1:
                mob.set_width(self.COL_W - 0.1)
            if mob.get_height() > self.ROW_H - 0.06:
                mob.set_height(self.ROW_H - 0.06)
            heads.add(mob.move_to(self._raw(0, j)))
        names = VGroup(*[tex(t, font_size + 2).move_to(self._raw(i + 1, None)) for i, (_, t) in enumerate(SE.SE_ROWS)])
        for nm in names:
            if nm.get_height() > self.ROW_H - 0.06:
                nm.set_height(self.ROW_H - 0.06)
            if nm.get_width() > self.NAME_W - 0.12:
                nm.set_width(self.NAME_W - 0.12)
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
        state, _ = SE.SE_BOARD[(row, col)]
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
        state, t = SE.SE_BOARD[(row, col)]
        return tex(t, font_size, self.COLOR[state])


# =============================================================================
# 三、二重數列的格子
# =============================================================================
class DoubleGrid(VGroup):
    def __init__(self, m_max, n_max, cell=0.5, font_size=18, labels=True, **kw):
        super().__init__(**kw)
        self.M, self.N, self.c, self.fs = m_max, n_max, cell, font_size
        self.cells = {}
        sq = VGroup()
        for m in range(1, m_max + 1):
            for n in range(1, n_max + 1):
                r = Square(cell).set_stroke(GRID_COLOR, 1.2).move_to(self._raw(m, n))
                self.cells[(m, n)] = r
                sq.add(r)
        self.squares = sq
        self.add(sq)
        if labels:
            ml = VGroup(*[tex(str(m), font_size, GREY_A).next_to(self.cells[(m, 1)], LEFT, buff=0.12) for m in range(1, m_max + 1)])
            nl = VGroup(*[tex(str(n), font_size, GREY_A).next_to(self.cells[(1, n)], UP, buff=0.1) for n in range(1, n_max + 1)])
            mn = tex("m", font_size + 4, GREY_A).next_to(ml, UP, buff=0.12).shift(0.05 * LEFT)
            nn = tex("n", font_size + 4, GREY_A).next_to(nl, RIGHT, buff=0.15)
            self.labels = VGroup(ml, nl, mn, nn)
            self.add(self.labels)
        self.center()

    def _raw(self, m, n):
        return np.array([(n - 0.5) * self.c, -(m - 0.5) * self.c, 0])

    def center_of(self, m, n):
        return self.cells[(m, n)].get_center()

    def fill(self, f, colors=None, opacity=0.55):
        pos, neg = colors or (POS_COLOR, NEG_COLOR)
        g = VGroup()
        for (m, n), r in self.cells.items():
            v = float(f(m, n))
            if abs(v) < 1e-15:
                continue
            g.add(r.copy().set_stroke(width=0).set_fill(pos if v > 0 else neg, opacity))
        return g

    def values(self, f, fmt=str, font_size=None, color=WHITE):
        g = VGroup()
        for (m, n), r in self.cells.items():
            t = fmt(f(m, n))
            if t is None or t == "":
                continue
            mob = tex(t, font_size or self.fs, color)
            if mob.get_width() > r.get_width() - 0.06:
                mob.set_width(r.get_width() - 0.06)
            g.add(mob.move_to(r))
        return g

    def path(self, order, color=YELLOW, width=3):
        pts = [self.center_of(m, n) for m, n in order if (m, n) in self.cells]
        return VMobject().set_points_as_corners(pts).set_stroke(color, width)

    def highlight(self, cells, color=YELLOW, width=3):
        return VGroup(*[self.cells[c].copy().set_fill(opacity=0).set_stroke(color, width) for c in cells if c in self.cells])

    def diagonal(self, d, color=YELLOW):
        return self.highlight([(m, d - m) for m in range(1, d)], color)

    def square(self, p, color=YELLOW):
        return self.highlight([(m, n) for m in range(1, p + 1) for n in range(1, p + 1)], color)

    def shell(self, p, color=YELLOW):
        return self.highlight([(m, n) for m in range(1, p + 1) for n in range(1, p + 1) if max(m, n) == p], color)

    def hyperbola(self, N, color=YELLOW):
        return self.highlight([(m, N // m) for m in range(1, N + 1) if N % m == 0], color)


# =============================================================================
# 四、小工具
# =============================================================================
def unit_walk(plane, x, n, color=SUM_COLOR, width=2.5):
    pts = [0j] + SE.unit_walk(x, n)
    g, heads = VGroup(), VGroup()
    for a, b in zip(pts, pts[1:]):
        g.add(Arrow(plane.n2p(a), plane.n2p(b), buff=0, stroke_width=width, max_tip_length_to_length_ratio=0.12).set_color(color))
        heads.add(Dot(plane.n2p(b), radius=0.04).set_fill(color, 1))
    g.heads = heads
    return g


def walk_circle(plane, x, color=TEAL):
    c, r = SE.walk_circle(x)
    unit = abs(plane.n2p(1)[0] - plane.n2p(0)[0])
    return Circle(radius=r * unit).move_to(plane.n2p(c)).set_stroke(color, 2.5)


def staircase(axes, f, k0, k1, side="left", color=SUM_COLOR, opacity=0.35):
    g = VGroup()
    for k in range(k0, k1):
        h = float(f(k if side == "left" else k + 1))
        g.add(Polygon(axes.c2p(k, 0), axes.c2p(k + 1, 0), axes.c2p(k + 1, h), axes.c2p(k, h))
              .set_stroke(color, 1.5).set_fill(color, opacity))
    return g


def pos_neg_line(nl, terms, start_value=0.0, y=0.25, dy=0.0, width=4):
    """數線 nl（MD.real_line 或 NumberLine）上，從 start_value 起依序加 terms：每一項畫一段弧形箭頭（正綠負紅）。"""
    g, v = VGroup(), float(start_value)
    for k, t in enumerate(terms):
        a, b = v, v + float(t)
        p, q = nl.n2p(a), nl.n2p(b)
        lift = (y + dy * k) * UP
        g.add(Arrow(p + lift, q + lift, buff=0, stroke_width=width, max_tip_length_to_length_ratio=0.25)
              .set_color(POS_COLOR if t > 0 else NEG_COLOR))
        v = b
    g.end = v
    return g
