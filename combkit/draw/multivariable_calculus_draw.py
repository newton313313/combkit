"""
multivariable_calculus_draw.py（由 apostol_ma 的 codes\\utils\\ma_multivar_draw.py 同步）—— Apostol 第 12 章的畫圖元件（ManimGL 1.7.2；場景記作 MVD：from combkit.draw import multivariable_calculus_draw as MVD）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_multivar.py（MV）來；
座標軸與曲線沿用第 4 章的 LD.plot_axes、LD.curve（utils\\ma_limits_draw.py）；等高線用 contourpy（matplotlib 附的）算。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色（固定，全章一致）：F_COLOR（函數、等高線，藍白）、GRAD_COLOR（梯度，黃）、DIR_COLOR（方向 u、方向導數，青）、LIN_COLOR（線性近似、切線，粉紅）、
    IMG_COLOR（映過去的網格，淡藍）、ERR_COLOR（誤差，紅）、OK_COLOR、BAD_COLOR、NA_COLOR

一、FieldPlane(x_range=(-2, 2, 1), y_range=(-2, 2, 1), width=4, height=4)：平面（xy 座標框）
    .pt(x, y)；.heat(f, n=40, vmin=-1, vmax=1, opacity=0.85)：色塊圖（藍 = 負、灰 = 0、紅 = 正；n × n 小方格；f 回傳 nan 的格子不畫）
    .contours(f, levels, color=F_COLOR, n=161, width=2)：等高線（VGroup，每條一個 VMobject）；.arrow(p, v, color, scale=1)：從 p 出發的向量
    .ray(c, u, t0, t1, color)：直線 c + tu；.param(fx, fy, t0, t1, color, n=200)：參數曲線；.dot(p, color, radius=0.06)
    **x、y 的 range 起點要是 step 的整數倍，而且都要含 0**（座標軸畫在 0）；寬高比照範圍設，等高線才不會變形。
二、SliceGraph(t_range=(-1, 1, 0.5), y_range=(-1, 2, 1), width=4, height=2.6)：「切片圖」（主線，非書上的名字）：沿方向 u 的一維函數 F(t) = f(c + tu)
    .graph(F, t0, t1, color, ylim)；.tangent(t0, y0, slope, half=0.8, color=LIN_COLOR)：在 (t0, y0) 斜率 slope 的切線段；.pt(t, y)
三、WarpPair(src_range, dst_range, size=3.2, gap=1.4)：「網格變形」（主線，非書上的名字）：左邊來源平面、右邊目標平面，中間一個箭頭
    .left、.right（FieldPlane）；.src_grid(c, r, n=6, color)：c 附近 [c ± r] 的方格；.img_grid(F, c, r, n, color)：映過去（彎曲）；
    .lin_grid(J, c, Fc, r, n, color)：用 Jacobian 映過去（平行四邊形格）；.vec_pair(c, v, F, J)：v 與 F(c + v) − F(c)、Jv 三支箭頭
四、MatBox(entries, font_size=30, col_w=None, row_h=0.6, color=WHITE)：矩陣（entries 是 tex 字串的二維 list）
    .cell(i, j)、.row(i)、.col(j)（回傳那些 Tex）；.row_box(i, color)、.col_box(j, color)、.cell_box(i, j, color)（框）
五、MVBoard(font_size=22)：「可微嗎」記分板（主線，非書上）：MV.MV_ROWS 5 列 × MV.MV_COLS 6 欄；
    .fill_now(cells)、.fill_anim(cells)、.cell_box、.row_box、.col_box、.reason(row, col, font_size=24)；MV.MV_STAGES["A1202"/"A1203"/"A1207"]。全寬約 12.5，scale(0.78) 放中間（高約 3.4）。
六、stair_path(plane, c, v, color=DIR_COLOR)：Thm 12.11 的伸縮和路徑（先沿 x、再沿 y 的兩段箭頭＋三個點）；
    delta_rect(plane, c, h, k, color)：Thm 12.12 的 Δ（長方形＋四個頂點的正負號：c 為 +、c + (h, 0) 為 −、c + (h, k) 為 +、c + (0, k) 為 −）
"""
import math

import numpy as np
from contourpy import contour_generator
from manimlib import *

from combkit.draw.styles import mixed

from combkit.draw import real_complex_draw as MD
from combkit.draw import limits_continuity_draw as LD
from combkit import multivariable_calculus as MV

F_COLOR = LD.GRAPH_COLOR
GRAD_COLOR = YELLOW
DIR_COLOR = TEAL
LIN_COLOR = PINK
IMG_COLOR = BLUE_B
ERR_COLOR = RED_B
OK_COLOR = GREEN
BAD_COLOR = RED
NA_COLOR = GREY_B
GRID_COLOR = GREY_D
NEG_COLOR = "#2a5d9f"
ZERO_COLOR = "#3a3a3a"
POS_COLOR = "#b5452f"


def tex(s, size=30, color=WHITE):
    return MD.tex(s, size, color)


def heat_color(v, vmin, vmax):
    if v >= 0:
        return interpolate_color(ZERO_COLOR, POS_COLOR, min(v / vmax, 1.0)) if vmax > 0 else ZERO_COLOR
    return interpolate_color(ZERO_COLOR, NEG_COLOR, min(v / vmin, 1.0)) if vmin < 0 else ZERO_COLOR


# =============================================================================
# 一、平面
# =============================================================================
class FieldPlane(VGroup):
    def __init__(self, x_range=(-2, 2, 1), y_range=(-2, 2, 1), width=4, height=4, font_size=18, labels=True, **kw):
        super().__init__(**kw)
        self.xr, self.yr = x_range, y_range
        self.axes = LD.plot_axes(x_range, y_range, width, height, labels=labels, font_size=font_size)
        self.add(self.axes)

    def pt(self, x, y):
        return self.axes.c2p(float(x), float(y))

    def _f(self, f, x, y):
        try:
            v = float(f(x, y))
        except (ZeroDivisionError, ValueError, OverflowError):
            return float("nan")
        return v

    def heat(self, f, n=40, vmin=-1.0, vmax=1.0, opacity=0.85):
        x0, x1, y0, y1 = self.xr[0], self.xr[1], self.yr[0], self.yr[1]
        dx, dy = (x1 - x0) / n, (y1 - y0) / n
        w = self.pt(x0 + dx, y0)[0] - self.pt(x0, y0)[0]
        hgt = self.pt(x0, y0 + dy)[1] - self.pt(x0, y0)[1]
        g = VGroup()
        for i in range(n):
            for j in range(n):
                xc, yc = x0 + (i + 0.5) * dx, y0 + (j + 0.5) * dy
                v = self._f(f, xc, yc)
                if math.isnan(v):
                    continue
                g.add(Rectangle(width=w, height=hgt).set_stroke(width=0).set_fill(heat_color(v, vmin, vmax), opacity).move_to(self.pt(xc, yc)))
        return g

    def contours(self, f, levels, color=F_COLOR, n=161, width=2):
        xs = np.linspace(self.xr[0], self.xr[1], n)
        ys = np.linspace(self.yr[0], self.yr[1], n)
        X, Y = np.meshgrid(xs, ys)
        Z = np.vectorize(lambda a, b: self._f(f, a, b))(X, Y)
        Z = np.ma.masked_invalid(Z)
        gen = contour_generator(X, Y, Z)
        out = VGroup()
        for lv in levels:
            for seg in gen.lines(lv):
                if len(seg) < 2:
                    continue
                m = VMobject().set_points_as_corners([self.pt(a, b) for a, b in seg]).set_stroke(color, width)
                out.add(m)
        return out

    def arrow(self, p, v, color=GRAD_COLOR, scale=1.0, width=5):
        a = self.pt(*p)
        b = self.pt(p[0] + scale * v[0], p[1] + scale * v[1])
        return Arrow(a, b, buff=0, stroke_width=width, max_tip_length_to_length_ratio=0.25).set_color(color)

    def ray(self, c, u, t0, t1, color=DIR_COLOR, width=3):
        return Line(self.pt(c[0] + t0 * u[0], c[1] + t0 * u[1]), self.pt(c[0] + t1 * u[0], c[1] + t1 * u[1])).set_stroke(color, width)

    def param(self, fx, fy, t0, t1, color=F_COLOR, n=200, width=3):
        ts = np.linspace(t0, t1, n)
        return VMobject().set_points_smoothly([self.pt(fx(t), fy(t)) for t in ts]).set_stroke(color, width)

    def dot(self, p, color=YELLOW, radius=0.06):
        return Dot(self.pt(*p), radius=radius).set_fill(color, 1)


# =============================================================================
# 二、切片圖
# =============================================================================
class SliceGraph(VGroup):
    def __init__(self, t_range=(-1, 1, 0.5), y_range=(-1, 2, 1), width=4, height=2.6, font_size=18, **kw):
        super().__init__(**kw)
        self.tr, self.yr = t_range, y_range
        self.axes = LD.plot_axes(t_range, y_range, width, height, font_size=font_size)
        self.add(self.axes)

    def pt(self, t, y):
        return self.axes.c2p(float(t), float(y))

    def graph(self, F, t0=None, t1=None, color=F_COLOR, width=4, ylim=None):
        t0 = self.tr[0] if t0 is None else t0
        t1 = self.tr[1] if t1 is None else t1
        return LD.curve(self.axes, F, t0, t1, n=500, color=color, width=width, ylim=ylim or (self.yr[0], self.yr[1]))

    def tangent(self, t0, y0, slope, half=0.8, color=LIN_COLOR, width=3):
        return Line(self.pt(t0 - half, y0 - half * slope), self.pt(t0 + half, y0 + half * slope)).set_stroke(color, width)


# =============================================================================
# 三、網格變形
# =============================================================================
class WarpPair(VGroup):
    def __init__(self, src_range=((-1, 3, 1), (-1, 3, 1)), dst_range=((-2, 2, 1), (0, 4, 1)), size=3.2, gap=1.4, font_size=16, **kw):
        super().__init__(**kw)
        (sx, sy), (dx, dy) = src_range, dst_range
        self.left = FieldPlane(sx, sy, size, size * (sy[1] - sy[0]) / (sx[1] - sx[0]), font_size=font_size)
        self.right = FieldPlane(dx, dy, size, size * (dy[1] - dy[0]) / (dx[1] - dx[0]), font_size=font_size)
        self.right.next_to(self.left, RIGHT, buff=gap)
        self.arrow = Arrow(self.left.get_right() + 0.1 * RIGHT, self.right.get_left() + 0.1 * LEFT, buff=0.05).set_color(GREY_A)
        self.add(self.left, self.right, self.arrow)
        self.center()

    @staticmethod
    def _lines(c, r, n, m=40):
        ts = np.linspace(-r, r, n + 1)
        ss = np.linspace(-r, r, m)
        out = []
        for a in ts:
            out.append([(c[0] + a, c[1] + s) for s in ss])
            out.append([(c[0] + s, c[1] + a) for s in ss])
        return out

    def _draw(self, plane, pts_list, color, width):
        g = VGroup()
        for pts in pts_list:
            g.add(VMobject().set_points_as_corners([plane.pt(*p) for p in pts]).set_stroke(color, width))
        return g

    def src_grid(self, c, r, n=6, color=F_COLOR, width=2):
        return self._draw(self.left, self._lines(c, r, n), color, width)

    def img_grid(self, F, c, r, n=6, color=IMG_COLOR, width=2):
        return self._draw(self.right, [[tuple(F(*p)) for p in line] for line in self._lines(c, r, n)], color, width)

    def lin_grid(self, J, c, Fc, r, n=6, color=LIN_COLOR, width=2):
        def L(p):
            d = (p[0] - c[0], p[1] - c[1])
            return (Fc[0] + J[0][0] * d[0] + J[0][1] * d[1], Fc[1] + J[1][0] * d[0] + J[1][1] * d[1])
        return self._draw(self.right, [[L(p) for p in line] for line in self._lines(c, r, n)], color, width)

    def vec_pair(self, c, v, F, J):
        Fc = F(*c)
        Fv = F(c[0] + v[0], c[1] + v[1])
        Jv = MV.matvec(J, v)
        return VGroup(self.left.arrow(c, v, DIR_COLOR), self.right.arrow(Fc, (Fv[0] - Fc[0], Fv[1] - Fc[1]), IMG_COLOR),
                      self.right.arrow(Fc, Jv, LIN_COLOR))


# =============================================================================
# 四、矩陣
# =============================================================================
class MatBox(VGroup):
    def __init__(self, entries, font_size=30, col_w=None, row_h=0.6, color=WHITE, **kw):
        super().__init__(**kw)
        cells = [[tex(e, font_size, color) for e in row] for row in entries]
        m, n = len(cells), len(cells[0])
        col_w = col_w or max(c.get_width() for row in cells for c in row) + 0.45
        ch = max(c.get_height() for row in cells for c in row)
        row_h = max(row_h, ch + 0.3)
        for i, row in enumerate(cells):
            for j, c in enumerate(row):
                c.move_to(np.array([j * col_w, -i * row_h, 0]))
        self.cells = cells
        body = VGroup(*[c for row in cells for c in row])
        hgt = (m - 1) * row_h + ch + 0.2
        top, bot = ch / 2 + 0.1, -(m - 1) * row_h - ch / 2 - 0.1
        xl, xr = -col_w / 2 + 0.05, (n - 1) * col_w + col_w / 2 - 0.05
        br = VGroup()
        for x0, s in ((xl, 1), (xr, -1)):
            br.add(VMobject().set_points_as_corners([np.array([x0 + 0.12 * s, top, 0]), np.array([x0, top, 0]),
                                                     np.array([x0, bot, 0]), np.array([x0 + 0.12 * s, bot, 0])]).set_stroke(color, 2.5))
        self.brackets, self.body = br, body
        self._hgt, self._colw, self._rowh = hgt, col_w, row_h
        self.add(body, br)
        self.center()

    def cell(self, i, j):
        return self.cells[i][j]

    def row(self, i):
        return VGroup(*self.cells[i])

    def col(self, j):
        return VGroup(*[row[j] for row in self.cells])

    def row_box(self, i, color=YELLOW):
        return SurroundingRectangle(self.row(i), buff=0.1).set_stroke(color, 2.5)

    def col_box(self, j, color=YELLOW):
        return SurroundingRectangle(self.col(j), buff=0.1).set_stroke(color, 2.5)

    def cell_box(self, i, j, color=YELLOW):
        return SurroundingRectangle(self.cell(i, j), buff=0.1).set_stroke(color, 2.5)


# =============================================================================
# 五、「可微嗎」記分板
# =============================================================================
class MVBoard(VGroup):
    NAME_W = 3.8
    COL_W = 1.45
    ROW_H = 0.72
    COLOR = dict(yes=OK_COLOR, no=BAD_COLOR, na=NA_COLOR)

    def __init__(self, font_size=22, **kw):
        super().__init__(**kw)
        self.fs = font_size
        self.rows = [r for r, _ in MV.MV_ROWS]
        self.cols = [c for c, _ in MV.MV_COLS]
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
        heads = VGroup(tex(r"f\ \text{at}\ \mathbf 0", font_size + 4, GREY_A).move_to(self._raw(0, None)))
        for j, (c, parts) in enumerate(MV.MV_COLS):
            mob = VGroup(*[mixed(*ln, font_size=font_size - 2, color=GREY_A) for ln in parts]).arrange(DOWN, buff=0.04)
            if mob.get_width() > self.COL_W - 0.1:
                mob.set_width(self.COL_W - 0.1)
            if mob.get_height() > self.ROW_H - 0.06:
                mob.set_height(self.ROW_H - 0.06)
            heads.add(mob.move_to(self._raw(0, j)))
        names = VGroup(*[tex(t, font_size + 2).move_to(self._raw(i + 1, None)) for i, (_, t) in enumerate(MV.MV_ROWS)])
        for nm in names:
            if nm.get_height() > self.ROW_H - 0.1:
                nm.set_height(self.ROW_H - 0.1)
            if nm.get_width() > self.NAME_W - 0.15:
                nm.set_width(self.NAME_W - 0.15)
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
        state, _ = MV.MV_BOARD[(row, col)]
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
        state, t = MV.MV_BOARD[(row, col)]
        return tex(t, font_size, self.COLOR[state])


# =============================================================================
# 六、伸縮和路徑、Δ 長方形
# =============================================================================
def stair_path(plane, c, v, color=DIR_COLOR):
    p0, p1, p2 = c, (c[0] + v[0], c[1]), (c[0] + v[0], c[1] + v[1])
    return VGroup(Arrow(plane.pt(*p0), plane.pt(*p1), buff=0, stroke_width=4).set_color(color),
                  Arrow(plane.pt(*p1), plane.pt(*p2), buff=0, stroke_width=4).set_color(color),
                  *[plane.dot(p, color, 0.055) for p in (p0, p1, p2)])


def delta_rect(plane, c, h, k, color=YELLOW, font_size=26):
    pts = [(c[0], c[1]), (c[0] + h, c[1]), (c[0] + h, c[1] + k), (c[0], c[1] + k)]
    poly = Polygon(*[plane.pt(*p) for p in pts]).set_stroke(color, 2.5).set_fill(color, 0.12)
    signs = VGroup()
    for p, s, d in zip(pts, ("+", "-", "+", "-"), (DL, DR, UR, UL)):
        signs.add(tex(s, font_size, GREEN if s == "+" else RED).next_to(plane.pt(*p), d, buff=0.06))
    return VGroup(poly, signs, *[plane.dot(p, color, 0.05) for p in pts])
