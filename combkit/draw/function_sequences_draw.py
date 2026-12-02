"""
function_sequences_draw.py（由 apostol_ma 的 codes\\utils\\ma_funcseq_draw.py 同步）—— Apostol 第 9 章的畫圖元件（ManimGL 1.7.2；場景記作 FD：from combkit.draw import function_sequences_draw as FD）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_funcseq.py（FS）來；
座標軸與曲線沿用第 4 章的 LD.plot_axes、LD.curve（utils\\ma_limits_draw.py）；複數平面用第 1 章的 MD.cplane。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色（固定，全章一致）：FN_COLOR（f_n，藍白）、LIM_COLOR（極限函數 f，橘）、TUBE_COLOR（ε 管子，青）、GAP_COLOR（sup 距離，黃）、
    SUM_COLOR（部分和，黃）、DISK_COLOR（收斂圓盤，青）、OK_COLOR、BAD_COLOR、NA_COLOR

一、Tube(x_range, y_range, width=6, height=3.2, font_size=20)：「ε 管子」（主線，非書上的名字）
    座標框＋極限函數 f 的圖＋寬 2ε 的帶子（書上 Fig. 9.4 的帶子）；f_n 整條圖落在帶子裡＝均勻收斂到 ε 以內。
    x_range、y_range 給 LD.plot_axes（起點必須是 step 的整數倍；**y 範圍要含 0**：橫軸畫在 y = 0）。
    .axes；.pt(x, y)；.graph(f, x0=None, x1=None, color=FN_COLOR, width=3, ylim=None) → LD.curve
    .band(f, eps, x0=None, x1=None, color=TUBE_COLOR, opacity=0.2, n=300) → f ± ε 之間的帶子（f 不連續時分段傳 x0、x1）
    .sup_gap(fn, f, x0=None, x1=None, text=None, color=GAP_COLOR) → 在 |f_n − f| 最大的地方畫一根直線段＋標籤（.value、.x 是數值）
二、SwapBoard(font_size=22)：「交換極限嗎」記分板（主線，非書上）：FS.FS_ROWS 7 列 × FS.FS_COLS 6 欄
    （逐點、均勻、均方、極限連續、積分可交換、導數可交換）；.fill_now(cells)、.fill_anim(cells)、.cell_box、.row_box、.col_box、
    .reason(row, col, font_size=24)；FS.FS_STAGES["A901"/"A902"/"A905"/"A906"]。全寬約 10.2，scale(0.8) 放中間。
三、DiskView(r, x_range=(-2, 2, 1), y_range=(-2, 2, 1), unit=1.2)：「收斂圓盤」（主線，非書上）
    複數平面＋半徑 r 的圓（圓心 0）。.plane、.circle；.boundary_marks(states, radius=0.07) → 邊界上的點，states = [(角度, "yes"/"no"/"abs")]；
    .partial_path(coef, z, N, color=SUM_COLOR) → Σ_{n≤N} a_n z^n 的箭頭鏈（coef(n) 給 a_n，從 n = 0 起）；.pt(z)
四、小工具
    schoenberg(side=3.0, N=5, samples=4000, color=SUM_COLOR) → 單位正方形（邊長 side 的方框）裡 Schoenberg 曲線的前 N 項部分和（.square 是方框；
        取樣點數自動加到每個 φ 週期至少 40 點；N = 4 約 4.4 萬點，N ≥ 5 太重，不要用）
    typewriter_mark(nl, n, color=YELLOW, width=8) → 數線 nl（MD.real_line）上 I_n 那一段
    spike_bar(axes, n, color=FN_COLOR) → 習題 9.29 的高 n、寬 1/n 的長條
"""
import math

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

from combkit.draw import real_complex_draw as MD
from combkit import function_sequences as FS
from combkit.draw import limits_continuity_draw as LD

FN_COLOR = LD.GRAPH_COLOR
LIM_COLOR = ORANGE
TUBE_COLOR = TEAL
GAP_COLOR = YELLOW
SUM_COLOR = YELLOW
DISK_COLOR = TEAL
OK_COLOR = GREEN
BAD_COLOR = RED
NA_COLOR = GREY_B
GRID_COLOR = GREY_D
STATE_COLOR = dict(yes=OK_COLOR, no=BAD_COLOR, abs=BLUE_B, na=NA_COLOR)


def tex(s, size=30, color=WHITE):
    return MD.tex(s, size, color)


# =============================================================================
# 一、ε 管子
# =============================================================================
class Tube(VGroup):
    def __init__(self, x_range, y_range, width=6, height=3.2, font_size=20, **kw):
        super().__init__(**kw)
        self.xr, self.yr = x_range, y_range
        self.axes = LD.plot_axes(x_range, y_range, width, height, font_size=font_size)
        self.add(self.axes)

    def pt(self, x, y):
        return self.axes.c2p(float(x), float(y))

    def _ends(self, x0, x1):
        return (self.xr[0] if x0 is None else x0), (self.xr[1] if x1 is None else x1)

    def graph(self, f, x0=None, x1=None, color=FN_COLOR, width=3, ylim=None):
        a, b = self._ends(x0, x1)
        return LD.curve(self.axes, f, a, b, color=color, width=width, ylim=ylim or (self.yr[0], self.yr[1]))

    def band(self, f, eps, x0=None, x1=None, color=TUBE_COLOR, opacity=0.2, n=300):
        a, b = self._ends(x0, x1)
        xs = np.linspace(a, b, n)
        lo, hi = self.yr[0], self.yr[1]
        up = [self.pt(x, min(hi, f(x) + eps)) for x in xs]
        dn = [self.pt(x, max(lo, f(x) - eps)) for x in xs[::-1]]
        return Polygon(*(up + dn)).set_fill(color, opacity).set_stroke(color, 1.2)

    def sup_gap(self, fn, f, x0=None, x1=None, text=None, color=GAP_COLOR, font_size=22):
        a, b = self._ends(x0, x1)
        g, xm = FS.sup_gap(fn, f, a, b)
        y0, y1 = f(xm), fn(xm)
        seg = Line(self.pt(xm, y0), self.pt(xm, y1)).set_stroke(color, 4)
        out = VGroup(seg)
        if text:
            out.add(tex(text, font_size, color).next_to(seg, RIGHT, buff=0.1))
        out.value, out.x = g, xm
        return out


# =============================================================================
# 二、「交換極限嗎」記分板
# =============================================================================
class SwapBoard(VGroup):
    NAME_W = 2.6
    COL_W = 1.3
    ROW_H = 0.6
    COLOR = dict(yes=OK_COLOR, no=BAD_COLOR, na=NA_COLOR)

    def __init__(self, font_size=22, **kw):
        super().__init__(**kw)
        self.fs = font_size
        self.rows = [r for r, _ in FS.FS_ROWS]
        self.cols = [c for c, _ in FS.FS_COLS]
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
        heads = VGroup(tex(r"f_n", font_size + 4, GREY_A).move_to(self._raw(0, None)))
        for j, (c, parts) in enumerate(FS.FS_COLS):
            mob = VGroup(*[mixed(*ln, font_size=font_size - 2, color=GREY_A) for ln in parts]).arrange(DOWN, buff=0.04)
            if mob.get_width() > self.COL_W - 0.1:
                mob.set_width(self.COL_W - 0.1)
            if mob.get_height() > self.ROW_H - 0.06:
                mob.set_height(self.ROW_H - 0.06)
            heads.add(mob.move_to(self._raw(0, j)))
        names = VGroup(*[tex(t, font_size + 2).move_to(self._raw(i + 1, None)) for i, (_, t) in enumerate(FS.FS_ROWS)])
        for nm in names:
            if nm.get_height() > self.ROW_H - 0.08:
                nm.set_height(self.ROW_H - 0.08)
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
        state, _ = FS.FS_BOARD[(row, col)]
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
        state, t = FS.FS_BOARD[(row, col)]
        return tex(t, font_size, self.COLOR[state])


# =============================================================================
# 三、收斂圓盤
# =============================================================================
class DiskView(VGroup):
    def __init__(self, r, x_range=(-2, 2, 1), y_range=(-2, 2, 1), unit=1.2, labels=True, **kw):
        super().__init__(**kw)
        self.r = float(r)
        self.plane = MD.cplane(x_range, y_range, unit=unit, labels=labels)
        self.unit = unit
        self.circle = Circle(radius=self.r * unit).move_to(self.plane.n2p(0)).set_stroke(DISK_COLOR, 3).set_fill(DISK_COLOR, 0.12)
        self.add(self.plane, self.circle)

    def pt(self, z):
        return self.plane.n2p(complex(z))

    def boundary_marks(self, states, radius=0.07):
        g = VGroup()
        for ang, st in states:
            z = self.r * complex(math.cos(ang), math.sin(ang))
            g.add(Dot(self.pt(z), radius=radius).set_fill(STATE_COLOR[st], 1).set_stroke(BLACK, 1))
        return g

    def partial_path(self, coef, z, N, color=SUM_COLOR, width=2.5):
        pts, s = [0j], 0j
        for k in range(0, N + 1):
            s += complex(coef(k)) * complex(z) ** k
            pts.append(s)
        g, heads = VGroup(), VGroup()
        for a, b in zip(pts, pts[1:]):
            if abs(b - a) < 1e-9:
                continue
            g.add(Arrow(self.pt(a), self.pt(b), buff=0, stroke_width=width, max_tip_length_to_length_ratio=0.15).set_color(color))
            heads.add(Dot(self.pt(b), radius=0.035).set_fill(color, 1))
        g.heads, g.end = heads, pts[-1]
        return g


# =============================================================================
# 四、小工具
# =============================================================================
def schoenberg(side=3.0, N=5, samples=4000, color=SUM_COLOR, width=1.5):
    sq = Square(side).set_stroke(GREY_B, 2)
    o = sq.get_corner(DL)
    samples = max(samples, 40 * 3 ** (2 * N - 1) // 2)              # φ(3^{2N-1} t) 在 [0, 1] 上有 3^{2N-1}/2 個週期：每週期至少 40 點，不然會疊頻
    pts = [o + side * np.array([p, q, 0]) for p, q in FS.curve_points(N, samples)]
    curve = VMobject().set_points_as_corners(pts).set_stroke(color, width)
    g = VGroup(sq, curve)
    g.square, g.curve = sq, curve
    return g


def typewriter_mark(nl, n, color=YELLOW, width=8):
    a, b = FS.typewriter(n)
    return Line(nl.n2p(a), nl.n2p(b)).set_stroke(color, width)


def spike_bar(axes, n, color=FN_COLOR, opacity=0.6):
    p0, p1 = axes.c2p(1 / n, 0), axes.c2p(2 / n, n)
    return Rectangle(width=p1[0] - p0[0], height=p1[1] - p0[1]).move_to((p0 + p1) / 2).set_stroke(color, 2).set_fill(color, opacity)
