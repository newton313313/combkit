"""
implicit_extremum_draw.py（由 apostol_ma 的 codes\\utils\\ma_implicit_draw.py 同步）—— Apostol 第 13 章的畫圖元件（ManimGL 1.7.2；場景記作 IMD：from combkit.draw import implicit_extremum_draw as IMD）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_implicit.py（IM）來；
平面、網格變形、矩陣沿用第 12 章的 MVD（utils\\ma_multivar_draw.py：FieldPlane、WarpPair、MatBox、SliceGraph），本檔只補第 13 章要的東西。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色（固定，全章一致；前六個和 MVD 相同）：F_COLOR（函數、等高線）、GRAD_COLOR（∇f，黃）、DIR_COLOR（青）、LIN_COLOR（線性近似，粉紅）、
    IMG_COLOR（映過去的東西，淡藍）、ERR_COLOR（紅）、CONS_COLOR（附加條件 g = 0、∇g，橘）、BALL_COLOR（Thm 13.2 的小球 T，綠）、
    MIN_COLOR（極小，綠）、MAX_COLOR（極大，紅）、SADDLE_COLOR（鞍點，黃）

一、網格：rect_lines(x0, x1, y0, y1, nx, ny, m=60)：長方形 [x0, x1] × [y0, y1] 的 (nx + 1) 條直線＋(ny + 1) 條橫線（每條 m 個點）；
    map_lines(plane, F, lines, color, width)：把這些線（或用 F 映過去的線）畫在 plane 上（F=None 不映）；circle_pts(c, r, n=200)
二、ball_image(wp, F, a, r, m_radius)：Thm 13.2 的圖（書 Fig. 13.1）：wp 是 MVD.WarpPair；回傳 VGroup，屬性
    .ball（左邊的圓盤 B）、.edge（∂B）、.center_dot、.img_edge（∂B 的像，右邊）、.img_dot（f(a)）、.T（半徑 m/2 的綠圓 T）、.m_seg（f(a) 到像曲線最近點的線段，長 m）
三、InfoTable(header, rows, col_w, font_size=24, row_h=0.62)：表格（字串含中文就用 zh，否則 tex；以 "$" 開頭的字串是 mixed 片段）
    .cell(i, j)（i = 0 是表頭）、.row_box(i, color)、.col_box(j, color)、.cell_box(i, j, color)；.rows_mob(i)；先畫表頭與格線，之後 FadeIn 每一列
    kind_mark(kind, size)：「極小／極大／鞍點／判不出」的彩色字（kind = "min"／"max"／"saddle"／"?"／"none"）
四、block_lines(mb, row_split, col_split, color=GREY_B)：在 MVD.MatBox 畫分塊虛線（第 row_split 列之後、第 col_split 行之後）
五、lagrange_pic(plane, f, g, f_levels, pts, grad_f, grad_g, scale=0.15)：附加條件的極值：f 的等高線（細）、g = 0（粗、橘）、
    每個 pts[k] 上 ∇f（黃）與 ∇g（橘）兩支箭頭（平行 ⇔ Lagrange）；回傳 VGroup，屬性 .levels、.cons、.arrows（list，每點一組 VGroup）、.dots
六、quad_levels(plane, A, B, C, levels, color)：二次型 Q = ½(Ax² + 2Bxy + Cy²) 的等高線；Δ = AC − B² < 0 時另加兩條 Q = 0 的直線（.zero）
七、graph_panel(x_range, y_range, width, height, f, x0, x1, color)：一維函數圖（LD.plot_axes＋LD.curve），回傳 (axes, curve)
"""
import math

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

from combkit.draw import real_complex_draw as MD
from combkit.draw import limits_continuity_draw as LD
from combkit.draw import multivariable_calculus_draw as MVD

F_COLOR = MVD.F_COLOR
GRAD_COLOR = MVD.GRAD_COLOR
DIR_COLOR = MVD.DIR_COLOR
LIN_COLOR = MVD.LIN_COLOR
IMG_COLOR = MVD.IMG_COLOR
ERR_COLOR = MVD.ERR_COLOR
CONS_COLOR = ORANGE
BALL_COLOR = GREEN
MIN_COLOR = GREEN
MAX_COLOR = RED
SADDLE_COLOR = YELLOW
GRID_COLOR = GREY_D
KIND = {"min": ("極小", MIN_COLOR), "max": ("極大", MAX_COLOR), "saddle": ("鞍點", SADDLE_COLOR), "?": ("判不出", GREY_B),
        "none": ("都不是", GREY_B)}


def tex(s, size=30, color=WHITE):
    return MD.tex(s, size, color)


# =============================================================================
# 一、網格
# =============================================================================
def rect_lines(x0, x1, y0, y1, nx, ny, m=60):
    out = []
    for a in np.linspace(x0, x1, nx + 1):
        out.append([(a, b) for b in np.linspace(y0, y1, m)])
    for b in np.linspace(y0, y1, ny + 1):
        out.append([(a, b) for a in np.linspace(x0, x1, m)])
    return out


def circle_pts(c, r, n=200):
    return [(c[0] + r * math.cos(t), c[1] + r * math.sin(t)) for t in np.linspace(0, 2 * math.pi, n)]


def map_lines(plane, F, lines, color=IMG_COLOR, width=2):
    g = VGroup()
    for pts in lines:
        q = [tuple(F(*p)) for p in pts] if F is not None else pts
        g.add(VMobject().set_points_as_corners([plane.pt(*p) for p in q]).set_stroke(color, width))
    return g


# =============================================================================
# 二、Thm 13.2 的圖
# =============================================================================
def ball_image(wp, F, a, r, m_radius):
    g = VGroup()
    edge_pts = circle_pts(a, r, 240)
    g.edge = VMobject().set_points_as_corners([wp.left.pt(*p) for p in edge_pts]).set_stroke(F_COLOR, 3)
    g.ball = g.edge.copy().set_stroke(width=0).set_fill(F_COLOR, 0.25)
    g.center_dot = wp.left.dot(a, YELLOW)
    img = [tuple(F(*p)) for p in edge_pts]
    g.img_edge = VMobject().set_points_as_corners([wp.right.pt(*p) for p in img]).set_stroke(IMG_COLOR, 3)
    fa = tuple(F(*a))
    g.img_dot = wp.right.dot(fa, YELLOW)
    t_pts = circle_pts(fa, m_radius / 2, 120)
    g.T = VMobject().set_points_as_corners([wp.right.pt(*p) for p in t_pts]).set_stroke(BALL_COLOR, 3).set_fill(BALL_COLOR, 0.25)
    near = min(img, key=lambda p: math.dist(p, fa))
    g.m_seg = Line(wp.right.pt(*fa), wp.right.pt(*near)).set_stroke(ERR_COLOR, 3)
    g.add(g.ball, g.edge, g.center_dot, g.img_edge, g.img_dot, g.T, g.m_seg)
    return g


# =============================================================================
# 三、表格
# =============================================================================
def _cell(s, size, color=WHITE):
    if isinstance(s, Mobject):
        return s
    if isinstance(s, (tuple, list)):
        return mixed(*s, font_size=size, color=color)
    if any(ord(ch) > 0x2E80 for ch in s):
        return zh(s, font_size=size, color=color)
    return tex(s, size + 4, color)


def kind_mark(kind, size=24):
    word, col = KIND[kind]
    return zh(word, font_size=size, color=col)


class InfoTable(VGroup):
    def __init__(self, header, rows, col_w, font_size=24, row_h=0.62, **kw):
        super().__init__(**kw)
        n, m = len(rows), len(header)
        assert len(col_w) == m and all(len(r) == m for r in rows)
        xs = [0.0]
        for w in col_w:
            xs.append(xs[-1] + w)
        W = xs[-1]
        grid = VGroup()
        for i in range(n + 2):
            y = -i * row_h
            grid.add(Line(np.array([0, y, 0]), np.array([W, y, 0])).set_stroke(GRID_COLOR, 2 if i in (0, 1, n + 1) else 1.2))
        for x in xs:
            grid.add(Line(np.array([x, 0, 0]), np.array([x, -(n + 1) * row_h, 0])).set_stroke(GRID_COLOR, 1.2))
        self.grid = grid
        self.cells = []
        for i, row in enumerate([header] + rows):
            line = []
            for j, s in enumerate(row):
                mob = _cell(s, font_size, GREY_A if i == 0 else WHITE)
                if mob.get_width() > col_w[j] - 0.12:
                    mob.set_width(col_w[j] - 0.12)
                if mob.get_height() > row_h - 0.1:
                    mob.set_height(row_h - 0.1)
                mob.move_to(np.array([(xs[j] + xs[j + 1]) / 2, -(i + 0.5) * row_h, 0]))
                line.append(mob)
            self.cells.append(line)
        self.head = VGroup(*self.cells[0])
        self.body = VGroup(*[VGroup(*ln) for ln in self.cells[1:]])
        self.add(grid, self.head, self.body)
        self.center()

    def cell(self, i, j):
        return self.cells[i][j]

    def rows_mob(self, i):
        return VGroup(*self.cells[i])

    def row_box(self, i, color=YELLOW):
        return SurroundingRectangle(VGroup(*self.cells[i]), buff=0.08).set_stroke(color, 2.5)

    def col_box(self, j, color=YELLOW):
        return SurroundingRectangle(VGroup(*[ln[j] for ln in self.cells]), buff=0.08).set_stroke(color, 2.5)

    def cell_box(self, i, j, color=YELLOW):
        return SurroundingRectangle(self.cells[i][j], buff=0.08).set_stroke(color, 2.5)


# =============================================================================
# 四、分塊矩陣
# =============================================================================
def block_lines(mb, row_split, col_split, color=GREY_B):
    g = VGroup()
    cells = mb.cells
    if row_split is not None:
        y = (cells[row_split - 1][0].get_center()[1] + cells[row_split][0].get_center()[1]) / 2
        g.add(DashedLine(np.array([mb.get_left()[0] + 0.15, y, 0]), np.array([mb.get_right()[0] - 0.15, y, 0])).set_stroke(color, 2))
    if col_split is not None:
        x = (cells[0][col_split - 1].get_center()[0] + cells[0][col_split].get_center()[0]) / 2
        g.add(DashedLine(np.array([x, mb.get_top()[1] - 0.05, 0]), np.array([x, mb.get_bottom()[1] + 0.05, 0])).set_stroke(color, 2))
    return g


# =============================================================================
# 五、Lagrange 的圖
# =============================================================================
def lagrange_pic(plane, f, g, f_levels, pts, grad_f, grad_g, scale=0.15):
    out = VGroup()
    out.levels = plane.contours(f, f_levels, color=F_COLOR, width=1.6)
    out.cons = plane.contours(g, [0.0], color=CONS_COLOR, width=4)
    out.arrows, out.dots = [], VGroup()
    for p in pts:
        gf, gg = grad_f(*p), grad_g(*p)
        pair = VGroup(plane.arrow(p, gf, GRAD_COLOR, scale), plane.arrow(p, gg, CONS_COLOR, scale))
        out.arrows.append(pair)
        out.dots.add(plane.dot(p, WHITE))
    out.add(out.levels, out.cons, *out.arrows, out.dots)
    return out


# =============================================================================
# 六、二次型的等高線
# =============================================================================
def quad_levels(plane, A, B, C, levels, color=F_COLOR):
    Q = lambda x, y: 0.5 * (A * x * x + 2 * B * x * y + C * y * y)      # noqa: E731
    g = VGroup()
    g.curves = plane.contours(Q, levels, color=color, width=2)
    g.zero = VGroup()
    D = A * C - B * B
    if D < 0:
        x0, x1 = plane.xr[0], plane.xr[1]
        y0, y1 = plane.yr[0], plane.yr[1]
        R = max(abs(x0), abs(x1), abs(y0), abs(y1)) * 2
        for sgn in (1, -1):
            if C != 0:
                k = (-B + sgn * math.sqrt(-D)) / C                         # y = kx
                d = np.array([1.0, k]) / math.hypot(1, k)
            else:                                                          # C = 0：x = 0 與 Ax + 2By = 0
                d = np.array([0.0, 1.0]) if sgn == 1 else np.array([-2 * B, A]) / math.hypot(2 * B, A)
            ts = [t for t in np.linspace(-R, R, 801) if x0 <= t * d[0] <= x1 and y0 <= t * d[1] <= y1]
            if ts:
                g.zero.add(Line(plane.pt(ts[0] * d[0], ts[0] * d[1]), plane.pt(ts[-1] * d[0], ts[-1] * d[1])).set_stroke(SADDLE_COLOR, 3))
    g.add(g.curves, g.zero)
    return g


# =============================================================================
# 七、一維函數圖
# =============================================================================
def graph_panel(x_range, y_range, width, height, f, x0=None, x1=None, color=F_COLOR, font_size=18):
    ax = LD.plot_axes(x_range, y_range, width, height, font_size=font_size)
    cv = LD.curve(ax, f, x_range[0] if x0 is None else x0, x_range[1] if x1 is None else x1, color=color, ylim=(y_range[0], y_range[1]))
    return ax, cv
