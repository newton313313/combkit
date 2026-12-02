"""
fourier_series_draw.py（由 apostol_ma 的 codes\\utils\\ma_fourier_draw.py 同步）—— Apostol 第 11 章的畫圖元件（ManimGL 1.7.2；場景記作 FOD：from combkit.draw import fourier_series_draw as FOD）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_fourier.py（FO）來；
座標軸與曲線沿用第 4 章的 LD.plot_axes、LD.curve（utils\\ma_limits_draw.py）。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色（固定，全章一致）：F_COLOR（原函數，藍白）、S_COLOR（部分和 s_n，黃）、SIG_COLOR（Fejér 平均 σ_n，粉紅）、
    D_COLOR（Dirichlet 核，橘）、K_COLOR（Fejér 核，青）、SPEC_COLOR（頻譜條，綠）、TR_COLOR（變換，紫）、OK_COLOR、BAD_COLOR、NA_COLOR

一、SynthPlot(x_range=(-4, 4, 1), y_range=(-2, 2, 1), width=7, height=3.2, pi_marks=True)：「合成圖」（主線，非書上的名字）
    座標框（橫軸標 −π、0、π 的小字）＋原函數、部分和 s_n、Fejér 平均 σ_n。
    .graph(f, x0=-π, x1=π, color=F_COLOR, ylim=None)；.partial(bfun, n, color=S_COLOR)；.fejer(bfun, n, color=SIG_COLOR)（bfun 是 FO.saw_b、FO.square_b 這種 b_k）；.pt(x, y)
    **y 範圍要含 0**；有跳躍的原函數分段畫（x0、x1）。
二、Spectrum(bfun, N, width=4, height=2, color=SPEC_COLOR, ymax=None)：「頻譜條」（非書上）：k = 1..N 的 |b_k| 直條（.bars[k−1]），下面標 k
三、KernelPlot(x_range=(-4, 4, 1), y_range=(-2, 12, 2), width=6, height=3.2)：核的圖：.dirichlet(n)、.fejer(n)（FO 的 D_n、K_n）、.area(f, x0, x1, color)
四、FOBoard(font_size=22)：「收斂嗎」記分板（主線，非書上）：FO.FO_ROWS 5 列 × FO.FO_COLS 4 欄（Jordan、Dini、s_n 收斂、σ_n 收斂）；
    .fill_now(cells)、.fill_anim(cells)、.cell_box、.row_box、.col_box、.reason(row, col, font_size=24)；FO.FO_STAGES["A1105"/"A1106"]。全寬約 10，scale(0.8) 放中間。
五、TransformPair(x_range, v_range, y1_range, y2_range, width=5, height=2.8)：「變換對」（非書上）：左邊 x 的函數、右邊 v 的變換，中間一個箭頭
    .left、.right（兩個座標框）；.lgraph(f, x0, x1, color)、.rgraph(F, v0, v1, color)；.arrow
"""
import math

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

from combkit.draw import real_complex_draw as MD
from combkit import fourier_series as FO
from combkit.draw import limits_continuity_draw as LD

F_COLOR = LD.GRAPH_COLOR
S_COLOR = YELLOW
SIG_COLOR = PINK
D_COLOR = ORANGE
K_COLOR = TEAL
SPEC_COLOR = GREEN
TR_COLOR = PURPLE_B
OK_COLOR = GREEN
BAD_COLOR = RED
NA_COLOR = GREY_B
GRID_COLOR = GREY_D
PI = math.pi


def tex(s, size=30, color=WHITE):
    return MD.tex(s, size, color)


def _pi_marks(axes, font_size=20):
    g = VGroup()
    for v, s in ((-PI, r"-\pi"), (PI, r"\pi")):
        p = axes.c2p(v, 0)
        g.add(Line(p + 0.07 * DOWN, p + 0.07 * UP).set_stroke(YELLOW_B, 2.5))
        g.add(tex(s, font_size, YELLOW_B).next_to(p, DOWN, buff=0.62))          # 在刻度數字（約 0.3）下面一層
    return g


# =============================================================================
# 一、合成圖
# =============================================================================
class SynthPlot(VGroup):
    def __init__(self, x_range=(-4, 4, 1), y_range=(-2, 2, 1), width=7, height=3.2, pi_marks=True, font_size=20, **kw):
        super().__init__(**kw)
        self.xr, self.yr = x_range, y_range
        self.axes = LD.plot_axes(x_range, y_range, width, height, font_size=font_size)
        self.add(self.axes)
        if pi_marks:
            self.marks = _pi_marks(self.axes, font_size)
            self.add(self.marks)

    def pt(self, x, y):
        return self.axes.c2p(float(x), float(y))

    def graph(self, f, x0=-PI, x1=PI, color=F_COLOR, width=4, ylim=None):
        return LD.curve(self.axes, f, x0, x1, color=color, width=width, ylim=ylim or (self.yr[0], self.yr[1]))

    def partial(self, bfun, n, x0=-PI, x1=PI, color=S_COLOR, width=3):
        return LD.curve(self.axes, FO.partial(bfun, n), x0, x1, n=800, color=color, width=width, ylim=(self.yr[0], self.yr[1]))

    def fejer(self, bfun, n, x0=-PI, x1=PI, color=SIG_COLOR, width=3):
        return LD.curve(self.axes, FO.fejer(bfun, n), x0, x1, n=800, color=color, width=width, ylim=(self.yr[0], self.yr[1]))


# =============================================================================
# 二、頻譜條
# =============================================================================
class Spectrum(VGroup):
    def __init__(self, bfun, N, width=4, height=2, color=SPEC_COLOR, ymax=None, font_size=18, **kw):
        super().__init__(**kw)
        vals = [abs(bfun(k)) for k in range(1, N + 1)]
        ymax = ymax or max(vals)
        w = width / N
        base = Line(ORIGIN, width * RIGHT).set_stroke(GREY_B, 2)
        bars, labels = VGroup(), VGroup()
        for k, v in enumerate(vals):
            h = max(height * v / ymax, 0.001)
            bars.add(Rectangle(width=w * 0.7, height=h).set_stroke(color, 1).set_fill(color, 0.75)
                     .move_to(np.array([(k + 0.5) * w, h / 2, 0])))
            if N <= 12 or (k + 1) % 5 == 0:
                labels.add(tex(str(k + 1), font_size, GREY_A).move_to(np.array([(k + 0.5) * w, -0.22, 0])))
        self.bars, self.labels, self.vals = bars, labels, vals
        self.add(base, bars, labels)
        self.center()


# =============================================================================
# 三、核的圖
# =============================================================================
class KernelPlot(VGroup):
    def __init__(self, x_range=(-4, 4, 1), y_range=(-2, 12, 2), width=6, height=3.2, font_size=20, **kw):
        super().__init__(**kw)
        self.xr, self.yr = x_range, y_range
        self.axes = LD.plot_axes(x_range, y_range, width, height, font_size=font_size)
        self.marks = _pi_marks(self.axes, font_size)
        self.add(self.axes, self.marks)

    def dirichlet(self, n, color=D_COLOR, width=3):
        return LD.curve(self.axes, FO.dirichlet_kernel(n), -PI, PI, n=1200, color=color, width=width, ylim=(self.yr[0], self.yr[1]))

    def fejer(self, n, color=K_COLOR, width=3):
        return LD.curve(self.axes, FO.fejer_kernel(n), -PI, PI, n=1200, color=color, width=width, ylim=(self.yr[0], self.yr[1]))

    def area(self, f, x0, x1, color=K_COLOR, opacity=0.3, n=400):
        xs = np.linspace(x0, x1, n)
        lo, hi = self.yr[0], self.yr[1]
        pts = [self.axes.c2p(x, min(max(f(x), lo), hi)) for x in xs] + [self.axes.c2p(x1, 0), self.axes.c2p(x0, 0)]
        return Polygon(*pts).set_stroke(width=0).set_fill(color, opacity)


# =============================================================================
# 四、「收斂嗎」記分板
# =============================================================================
class FOBoard(VGroup):
    NAME_W = 3.0
    COL_W = 1.7
    ROW_H = 0.6
    COLOR = dict(yes=OK_COLOR, no=BAD_COLOR, na=NA_COLOR)

    def __init__(self, font_size=22, **kw):
        super().__init__(**kw)
        self.fs = font_size
        self.rows = [r for r, _ in FO.FO_ROWS]
        self.cols = [c for c, _ in FO.FO_COLS]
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
        heads = VGroup(tex(r"f,\ x", font_size + 4, GREY_A).move_to(self._raw(0, None)))
        for j, (c, parts) in enumerate(FO.FO_COLS):
            mob = VGroup(*[mixed(*ln, font_size=font_size - 2, color=GREY_A) for ln in parts]).arrange(DOWN, buff=0.04)
            if mob.get_width() > self.COL_W - 0.1:
                mob.set_width(self.COL_W - 0.1)
            if mob.get_height() > self.ROW_H - 0.06:
                mob.set_height(self.ROW_H - 0.06)
            heads.add(mob.move_to(self._raw(0, j)))
        names = VGroup(*[tex(t, font_size + 2).move_to(self._raw(i + 1, None)) for i, (_, t) in enumerate(FO.FO_ROWS)])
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
        state, _ = FO.FO_BOARD[(row, col)]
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
        state, t = FO.FO_BOARD[(row, col)]
        return tex(t, font_size, self.COLOR[state])


# =============================================================================
# 五、變換對
# =============================================================================
class TransformPair(VGroup):
    def __init__(self, x_range, v_range, y1_range, y2_range, width=5, height=2.8, font_size=20, gap=1.2, **kw):
        super().__init__(**kw)
        self.left = LD.plot_axes(x_range, y1_range, width, height, font_size=font_size)
        self.right = LD.plot_axes(v_range, y2_range, width, height, font_size=font_size)
        self.right.next_to(self.left, RIGHT, buff=gap)
        self.arrow = Arrow(self.left.get_right() + 0.1 * RIGHT, self.right.get_left() + 0.1 * LEFT, buff=0.05).set_color(TR_COLOR)
        self.add(self.left, self.right, self.arrow)
        self.yr1, self.yr2 = y1_range, y2_range
        self.center()

    def lgraph(self, f, x0, x1, color=F_COLOR, width=4):
        return LD.curve(self.left, f, x0, x1, n=600, color=color, width=width, ylim=(self.yr1[0], self.yr1[1]))

    def rgraph(self, F, v0, v1, color=TR_COLOR, width=4):
        return LD.curve(self.right, F, v0, v1, n=600, color=color, width=width, ylim=(self.yr2[0], self.yr2[1]))
