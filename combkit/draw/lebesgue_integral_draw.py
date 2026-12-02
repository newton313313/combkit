"""
lebesgue_integral_draw.py（由 apostol_ma 的 codes\\utils\\ma_lebesgue_draw.py 同步）—— Apostol 第 10 章的畫圖元件（ManimGL 1.7.2；場景記作 LBD：from combkit.draw import lebesgue_integral_draw as LBD）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_lebesgue.py（LB）來；
座標軸與曲線沿用第 4 章的 LD.plot_axes、LD.curve（utils\\ma_limits_draw.py）。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色（固定，全章一致）：F_COLOR（被積函數，藍白）、STEP_COLOR（階梯函數，黃）、DOM_COLOR（控制函數 g 的帶子，紫）、SEQ_COLOR（f_n，青）、
    POS_COLOR（f⁺，綠）、NEG_COLOR（f⁻，紅）、OK_COLOR、BAD_COLOR、NA_COLOR

一、StepLadder(x_range, y_range, width=6, height=3.2, font_size=20)：「階梯梯子」（主線，非書上的名字）
    座標框＋函數圖；.curve(f, x0=None, x1=None, ylim=None)；.steps(f, a, b, N, decreasing=False, color=STEP_COLOR, opacity=0.45)
    → N 等分的「下方」階梯長條（遞增函數取左端、遞減函數取右端；長條頂端超出 y 範圍時截斷），回傳物件的 .value 是積分（LB.step_lower）。
    階梯一層一層加細（N = 2, 4, 8, …）就是書上「遞增的階梯函數列 s_n ↗ f」。**y 範圍要含 0**。
二、IntBoard(font_size=22)：「可積嗎」記分板（主線，非書上）：LB.LB_ROWS 8 列 × LB.LB_COLS 4 欄（瑕積分 ∫f、瑕積分 ∫|f|、Lebesgue、L²）；
    .fill_now(cells)、.fill_anim(cells)、.cell_box、.row_box、.col_box、.reason(row, col, font_size=24)；LB.LB_STAGES["A1002"/"A1003"/"A1005"/"A1006"/"A1010"]。
    全寬約 11.4，scale(0.7) 放中間。
三、DomPlot(x_range, y_range, width=6, height=3.2, font_size=20)：「控制帶」（主線，非書上）：控制函數 g 的帶子 −g ≤ y ≤ g 與 f_n 的圖。
    .band(g, x0=None, x1=None, color=DOM_COLOR, opacity=0.2, lower=True)（lower=False 只畫 0 ≤ y ≤ g）；.graph(f, x0, x1, color=SEQ_COLOR, ylim=None)；.pt(x, y)
四、小工具
    pos_neg(axes, f, x0, x1, n=300) → (f⁺ 的區域, f⁻ 的區域)（綠、紅）
    cantor_line(nl, levels, fat=False, color=YELLOW, width=7) → 數線 nl（MD.real_line）上第 levels 層剩下的區間（fat=True 是每層挖中間 1/4^n 的胖 Cantor 集）
    cover_bars(nl, centers, lengths, color=TEAL) → 數線上一排小區間（覆蓋）
"""
import math

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

from combkit.draw import real_complex_draw as MD
from combkit import lebesgue_integral as LB
from combkit.draw import limits_continuity_draw as LD

F_COLOR = LD.GRAPH_COLOR
STEP_COLOR = YELLOW
DOM_COLOR = PURPLE_B
SEQ_COLOR = TEAL
POS_COLOR = GREEN
NEG_COLOR = RED
OK_COLOR = GREEN
BAD_COLOR = RED
NA_COLOR = GREY_B
GRID_COLOR = GREY_D


def tex(s, size=30, color=WHITE):
    return MD.tex(s, size, color)


class _Plot(VGroup):
    def __init__(self, x_range, y_range, width=6, height=3.2, font_size=20, **kw):
        super().__init__(**kw)
        self.xr, self.yr = x_range, y_range
        self.axes = LD.plot_axes(x_range, y_range, width, height, font_size=font_size)
        self.add(self.axes)

    def pt(self, x, y):
        return self.axes.c2p(float(x), float(y))

    def _ends(self, x0, x1):
        return (self.xr[0] if x0 is None else x0), (self.xr[1] if x1 is None else x1)

    def _clip(self, v):
        return min(max(float(v), self.yr[0]), self.yr[1])


# =============================================================================
# 一、階梯梯子
# =============================================================================
class StepLadder(_Plot):
    def curve(self, f, x0=None, x1=None, color=F_COLOR, width=4, ylim=None):
        a, b = self._ends(x0, x1)
        return LD.curve(self.axes, f, a, b, color=color, width=width, ylim=ylim or (self.yr[0], self.yr[1]))

    def steps(self, f, a, b, N, decreasing=False, color=STEP_COLOR, opacity=0.45):
        vals, total = LB.step_lower(f, a, b, N, decreasing)
        h = (b - a) / N
        g = VGroup()
        for k, v in enumerate(vals):
            x0, x1 = a + k * h, a + (k + 1) * h
            top = self._clip(v)
            g.add(Polygon(self.pt(x0, 0), self.pt(x1, 0), self.pt(x1, top), self.pt(x0, top)).set_stroke(color, 1.5).set_fill(color, opacity))
        g.value, g.vals = float(total), vals
        return g


# =============================================================================
# 二、「可積嗎」記分板
# =============================================================================
class IntBoard(VGroup):
    NAME_W = 3.8
    COL_W = 1.9
    ROW_H = 0.58
    COLOR = dict(yes=OK_COLOR, no=BAD_COLOR, na=NA_COLOR)

    def __init__(self, font_size=22, **kw):
        super().__init__(**kw)
        self.fs = font_size
        self.rows = [r for r, _ in LB.LB_ROWS]
        self.cols = [c for c, _ in LB.LB_COLS]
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
        heads = VGroup(tex(r"f", font_size + 4, GREY_A).move_to(self._raw(0, None)))
        for j, (c, parts) in enumerate(LB.LB_COLS):
            mob = VGroup(*[mixed(*ln, font_size=font_size - 2, color=GREY_A) for ln in parts]).arrange(DOWN, buff=0.04)
            if mob.get_width() > self.COL_W - 0.1:
                mob.set_width(self.COL_W - 0.1)
            if mob.get_height() > self.ROW_H - 0.06:
                mob.set_height(self.ROW_H - 0.06)
            heads.add(mob.move_to(self._raw(0, j)))
        names = VGroup(*[tex(t, font_size).move_to(self._raw(i + 1, None)) for i, (_, t) in enumerate(LB.LB_ROWS)])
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
        state, _ = LB.LB_BOARD[(row, col)]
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
        state, t = LB.LB_BOARD[(row, col)]
        return tex(t, font_size, self.COLOR[state])


# =============================================================================
# 三、控制帶
# =============================================================================
class DomPlot(_Plot):
    def band(self, g, x0=None, x1=None, color=DOM_COLOR, opacity=0.2, lower=True, n=300):
        a, b = self._ends(x0, x1)
        xs = np.linspace(a, b, n)
        up = [self.pt(x, self._clip(g(x))) for x in xs]
        dn = [self.pt(x, self._clip(-g(x)) if lower else 0) for x in xs[::-1]]
        return Polygon(*(up + dn)).set_fill(color, opacity).set_stroke(color, 1.5)

    def graph(self, f, x0=None, x1=None, color=SEQ_COLOR, width=3, ylim=None):
        a, b = self._ends(x0, x1)
        return LD.curve(self.axes, f, a, b, color=color, width=width, ylim=ylim or (self.yr[0], self.yr[1]))


# =============================================================================
# 四、小工具
# =============================================================================
def pos_neg(axes, f, x0, x1, n=300):
    xs = np.linspace(x0, x1, n)
    pos = [axes.c2p(x, max(f(x), 0)) for x in xs] + [axes.c2p(x1, 0), axes.c2p(x0, 0)]
    neg = [axes.c2p(x, min(f(x), 0)) for x in xs] + [axes.c2p(x1, 0), axes.c2p(x0, 0)]
    return (Polygon(*pos).set_stroke(width=0).set_fill(POS_COLOR, 0.45), Polygon(*neg).set_stroke(width=0).set_fill(NEG_COLOR, 0.45))


def _cantor_intervals(levels, fat=False):
    iv = [(0.0, 1.0)]
    for n in range(1, levels + 1):
        new = []
        for a, b in iv:
            gap = (b - a) / 3 if not fat else 1 / 4 ** n
            m = (a + b) / 2
            new += [(a, m - gap / 2), (m + gap / 2, b)]
        iv = new
    return iv


def cantor_line(nl, levels, fat=False, color=YELLOW, width=7):
    g = VGroup(*[Line(nl.n2p(a), nl.n2p(b)).set_stroke(color, width) for a, b in _cantor_intervals(levels, fat)])
    g.total = sum(b - a for a, b in _cantor_intervals(levels, fat))
    return g


def cover_bars(nl, centers, lengths, color=TEAL, height=0.18, opacity=0.6):
    g = VGroup()
    for c, L in zip(centers, lengths):
        p0, p1 = nl.n2p(float(c) - float(L) / 2), nl.n2p(float(c) + float(L) / 2)
        g.add(Rectangle(width=max(p1[0] - p0[0], 0.01), height=height).move_to((p0 + p1) / 2).set_stroke(color, 1.5).set_fill(color, opacity))
    return g
