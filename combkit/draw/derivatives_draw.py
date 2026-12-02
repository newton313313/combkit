"""
derivatives_draw.py（由 apostol_ma 的 codes\\utils\\ma_deriv_draw.py 同步）—— Apostol 第 5 章的畫圖元件（ManimGL 1.7.2；場景記作 DD：from combkit.draw import derivatives_draw as DD）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_deriv.py（DV）來；
座標軸與曲線沿用第 4 章的 LD.plot_axes、LD.curve、LD.hole、LD.solid（utils\\ma_limits_draw.py）。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色（固定，全章一致）：GRAPH_COLOR（函數圖形，藍白）、SECANT_COLOR（割線，黃）、TANGENT_COLOR（切線，橘）、
    POINT_COLOR（點 c，白）、OK_COLOR（綠）、BAD_COLOR（紅）、TAYLOR_COLORS（Taylor 多項式由淡到濃的五色）

一、line_through(axes, x0, y0, slope, x_lo, x_hi, color, width) → Line：過 (x0, y0)、斜率 slope、x 從 x_lo 到 x_hi 的直線（在座標系裡）
二、SecantLens(f, x_range, y_range, c, width=6, height=4, df=None)：割線放大鏡（主線，非書上的名字）
    .axes、.graph、.c_dot（圖形上的 (c, f(c))）
    .secant(x, x_lo=None, x_hi=None) → VGroup(line, dot)：過 (c, f(c)) 與 (x, f(x)) 的割線（延長到 x_lo..x_hi，預設整個 x_range）；.slope 是斜率（float）
    .tangent(slope=None, half=None) → Line：在 c 的切線（slope 預設 df(c)；half = 從 c 往左右延伸的 x 寬度，預設整個 x_range）
    .zoom_box(half, size=2.2, color=GRAPH_COLOR) → VGroup(frame, curve, label)：把 [c − half, c + half] × [f(c) − half, f(c) + half] 放大成邊長 size 的方框
        （x、y 用同一個比例，所以斜率不變；看得出「放大後像不像直線」）；label 是「x ∈ c ± half」；.factor 是相對原圖的放大倍數
三、zoom_box(f, c, half, size=2.2, color=GRAPH_COLOR, unit=1.0) → 同上，不需要 SecantLens（size 是方框邊長；unit 是原圖 1 單位的長度，用來算 ×k）
四、DiffBoard(font_size=22)：「在 0 可微嗎」記分板（主線，非書上）：DV.DIFF_ROWS 7 列 × DV.DIFF_COLS 3 欄（在 0 連續、f'(0)、f' 在 0 連續）
    .fill_now(cells)、.fill_anim(cells) → 動畫（✓ 綠、✗ 紅、+∞ 橘、— 灰）；.cell_box、.row_box、.col_box；.reason(row, col, font_size=24) → 該格的理由（Tex）
五、tangent_at_param(axes, X, Y, dX, dY, t, half=0.6, color) → Line：參數曲線 (X(t), Y(t)) 在 t 的切線（A505 的廣義均值定理）
"""
import math
from fractions import Fraction as Fr

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

from combkit.draw import real_complex_draw as MD
from combkit import derivatives as DV
from combkit.draw import limits_continuity_draw as LD

GRAPH_COLOR = LD.GRAPH_COLOR
SECANT_COLOR = YELLOW
TANGENT_COLOR = ORANGE
POINT_COLOR = WHITE
OK_COLOR = GREEN
BAD_COLOR = RED
INF_COLOR = ORANGE
NA_COLOR = GREY_B
GRID_COLOR = GREY_D
TAYLOR_COLORS = [TEAL_A, TEAL_B, TEAL_C, TEAL_D, TEAL_E]


def tex(s, size=30, color=WHITE):
    return MD.tex(s, size, color)


# =============================================================================
# 一、直線
# =============================================================================
def line_through(axes, x0, y0, slope, x_lo, x_hi, color=SECANT_COLOR, width=3):
    x0, y0, slope = float(x0), float(y0), float(slope)
    return Line(axes.c2p(x_lo, y0 + slope * (x_lo - x0)), axes.c2p(x_hi, y0 + slope * (x_hi - x0))).set_stroke(color, width)


def _clip_line(axes, x0, y0, slope, xr, yr, color, width):
    """畫在座標框裡（超出 y 範圍的部分切掉）。"""
    lo, hi = xr[0], xr[1]
    if abs(slope) > 1e-12:
        for yb in (yr[0], yr[1]):
            xb = x0 + (yb - y0) / slope
            if slope > 0:
                lo, hi = (max(lo, xb), hi) if yb == yr[0] else (lo, min(hi, xb))
            else:
                lo, hi = (lo, min(hi, xb)) if yb == yr[0] else (max(lo, xb), hi)
    if hi <= lo:
        return VGroup()
    return line_through(axes, x0, y0, slope, lo, hi, color, width)


# =============================================================================
# 二、割線放大鏡
# =============================================================================
class SecantLens(VGroup):
    def __init__(self, f, x_range, y_range, c, width=6, height=4, df=None, font_size=20, **kw):
        super().__init__(**kw)
        self.f, self.c, self.df = f, float(c), df
        self.xr, self.yr = x_range, y_range
        self.axes = LD.plot_axes(x_range, y_range, width, height, font_size=font_size)
        self.graph = LD.curve(self.axes, f, x_range[0], x_range[1], ylim=(y_range[0], y_range[1]))
        self.fc = float(f(self.c))
        self.c_dot = Dot(self.axes.c2p(self.c, self.fc), radius=0.07).set_fill(POINT_COLOR, 1)
        self.add(self.axes, self.graph, self.c_dot)

    def secant(self, x, x_lo=None, x_hi=None, color=SECANT_COLOR):
        x = float(x)
        fx = float(self.f(x))
        s = (fx - self.fc) / (x - self.c)
        xr = (self.xr[0] if x_lo is None else x_lo, self.xr[1] if x_hi is None else x_hi)
        ln = _clip_line(self.axes, self.c, self.fc, s, xr, self.yr, color, 3)
        dot = Dot(self.axes.c2p(x, fx), radius=0.06).set_fill(color, 1)
        g = VGroup(ln, dot)
        g.slope, g.line, g.dot = s, ln, dot
        return g

    def tangent(self, slope=None, half=None, color=TANGENT_COLOR):
        s = float(self.df(self.c) if slope is None else slope)
        xr = self.xr if half is None else (self.c - half, self.c + half)
        return _clip_line(self.axes, self.c, self.fc, s, xr, self.yr, color, 4)

    def zoom_box(self, half, size=2.2, color=GRAPH_COLOR):
        unit = self.axes.x_axis.get_unit_size() if hasattr(self.axes.x_axis, "get_unit_size") else self.axes.x_axis.unit_size
        return zoom_box(self.f, self.c, half, size, color, unit)


def zoom_box(f, c, half, size=2.2, color=GRAPH_COLOR, unit=1.0, n=600):
    c, half = float(c), float(half)
    fc = float(f(c))
    frame = Square(size).set_stroke(GREY_B, 2).set_fill(BLACK, 0.85)
    xs = np.linspace(c - half, c + half, n)
    pts, pieces = [], []
    for x in xs:
        try:
            y = float(f(x))
        except (ZeroDivisionError, ValueError):
            y = math.nan
        u, v = (x - c) / half, (y - fc) / half if math.isfinite(y) else math.nan
        if not math.isfinite(v) or abs(v) > 1:
            if len(pts) > 1:
                pieces.append(pts)
            pts = []
            continue
        pts.append(np.array([u * size / 2, v * size / 2, 0]))
    if len(pts) > 1:
        pieces.append(pts)
    curve = VGroup(*[VMobject().set_points_as_corners(p).set_stroke(color, 4) for p in pieces])
    dot = Dot(ORIGIN, radius=0.05).set_fill(POINT_COLOR, 1)
    k = (size / 2) / (half * unit)                     # 相對原圖的放大倍數（不印）
    q = Fr(half).limit_denominator(1000)
    qt = str(q.numerator) if q.denominator == 1 else rf"\tfrac{{{q.numerator}}}{{{q.denominator}}}"
    label = tex(rf"x\in c\pm{qt}", 22, GREY_A).next_to(frame, DOWN, buff=0.08)
    g = VGroup(frame, curve, dot, label)
    g.frame, g.curve, g.label, g.factor = frame, curve, label, k
    return g


def tangent_at_param(axes, X, Y, dX, dY, t, half=0.6, color=TANGENT_COLOR, width=4):
    x0, y0, vx, vy = X(t), Y(t), dX(t), dY(t)
    n = math.hypot(vx, vy)
    vx, vy = vx / n * half, vy / n * half
    return Line(axes.c2p(x0 - vx, y0 - vy), axes.c2p(x0 + vx, y0 + vy)).set_stroke(color, width)


# =============================================================================
# 四、可微記分板
# =============================================================================
class DiffBoard(VGroup):
    NAME_W = 1.9
    COL_W = 1.9
    ROW_H = 0.5
    COLOR = dict(yes=OK_COLOR, no=BAD_COLOR, inf=INF_COLOR, na=NA_COLOR)

    def __init__(self, font_size=22, **kw):
        super().__init__(**kw)
        self.fs = font_size
        self.rows = [r for r, _ in DV.DIFF_ROWS]
        self.cols = [c for c, _ in DV.DIFF_COLS]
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
        for j, (c, h) in enumerate(DV.DIFF_COLS):
            parts = {"cont": ("在 ", "$0$", " 連續"), "dcont": ("$f'$", " 在 ", "$0$", " 連續")}.get(c)
            mob = tex(h, font_size + 4, GREY_A) if parts is None else mixed(*parts, font_size=font_size, color=GREY_A)
            if mob.get_width() > self.COL_W - 0.1:
                mob.set_width(self.COL_W - 0.1)
            heads.add(mob.move_to(self._raw(0, j)))
        names = VGroup(*[tex(t, font_size + 4).move_to(self._raw(i + 1, None)) for i, (_, t) in enumerate(DV.DIFF_ROWS)])
        for nm in names:
            if nm.get_height() > self.ROW_H - 0.08:
                nm.set_height(self.ROW_H - 0.08)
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
        state, _ = DV.DIFF_BOARD[(row, col)]
        sym = {"yes": r"\checkmark", "no": r"\times", "inf": r"+\infty", "na": r"\text{---}"}[state]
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
        state, t = DV.DIFF_BOARD[(row, col)]
        return tex(t, font_size, self.COLOR[state])
