"""
limits_continuity_draw.py（由 apostol_ma 的 codes\\utils\\ma_limits_draw.py 同步）—— Apostol 第 4 章的畫圖元件（ManimGL 1.7.2；場景記作 LD：from combkit.draw import limits_continuity_draw as LD）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_limits.py（ML）來；
數線用 utils\\ma_draw.py 的 real_line、區間用第 3 章的 TD.draw_ivset／TD.nested_intervals。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色（固定，全章一致）：EPS_COLOR（ε 帶，青）、DELTA_COLOR（δ 窗，黃）、OK_COLOR（在帶子裡，綠）、BAD_COLOR（跑出去，紅）、
    GRAPH_COLOR（函數圖形，藍白）、LIMIT_COLOR（極限值 L，橘）

一、plot_axes(x_range, y_range, width=6, height=4, labels=True) → ManimGL Axes（.c2p(x, y)）
    curve(axes, f, x0, x1, n=400, color=GRAPH_COLOR, width=4, ylim=None) → VMobject：取樣折線（ylim=(lo, hi) 時超出的點切斷成數段，回傳 VGroup）
    hole(axes, x, y, color)（空心點）、solid(axes, x, y, color)（實心點）
二、EpsDeltaStage(f, x_range, y_range, p, L, width=6, height=4)：ε–δ 遊戲台（主線，非書上的名字）
    .axes、.graph、.p_dot（x 軸上的 p）、.L_dot（y 軸上的 L）
    .band(eps) → VGroup：水平帶 L ± ε（半透明青＋兩條虛線＋「ε」標籤）
    .window(delta, center=None) → VGroup：鉛直窗 p ± δ（半透明黃）；center 給別的 x 時窗子在那裡（A407 滑動用）
    .verdict(delta, eps, center=None, n=300) → VGroup：窗內的圖形片段，|f − L| < ε 的綠、跑出去的紅（L 取 f(center)，center 預設 p）
        屬性 .ok（窗內全部在帶裡？）
三、SeqTail(seq, L, n_max=30, x_range=None, y_range=(0, 2), width=10, height=3.6)：數列的點 (n, xₙ)（A401、A402）
    .axes、.dots[n−1]、.band(eps)（同上，水平帶）、.tail(N, color=OK_COLOR) → 動畫：n ≥ N 的點變綠、.N_mark(N) → 鉛直虛線＋「N」
四、KeepBoard(font_size=22)：「連續函數保持什麼」記分板（主線，非書上）：ML.KEEP_ROWS 6 列 × ML.KEEP_COLS 3 欄（逆像、正像、同胚）
    .fill_now(cells)、.fill_anim(cells) → 動畫（✓ 綠、✗ 紅）；.cell_box、.row_box、.col_box；.reason(row, col, font_size=24) → 該格的理由（Tex）
五、pullback(axes, f, ylo, yhi, x0, x1, color=YELLOW) → VGroup(ybar, xsegs, pieces)：y 軸上的區間 (ylo, yhi) 與它的逆像（x 軸上的線段＋圖形上的那幾段）
六、cobweb(axes, f, x0, n, color=YELLOW) → VGroup：蛛網圖（從 (x0, 0) 上到圖形、橫到 y = x、…）；.steps[k]
七、sine_curve(axes, x0=0.004, color=GRAPH_COLOR) → VGroup(segment, curve)：圖 4.5 拓撲學家的正弦曲線
八、step_graph(axes, x0=0, x1=1, color=GRAPH_COLOR) → VGroup：ML.jump_F 的圖（遞增跳躍函數）；每個跳點下面實心（左連續）、上面空心；.segs、.dots[q]
"""
import math

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

from combkit.draw import real_complex_draw as MD
from combkit import limits_continuity as ML

EPS_COLOR = TEAL_C
DELTA_COLOR = YELLOW
OK_COLOR = GREEN
BAD_COLOR = RED
GRAPH_COLOR = BLUE_A
LIMIT_COLOR = ORANGE
GRID_COLOR = GREY_D
YES_COLOR, NO_COLOR = MD.YES_COLOR, MD.NO_COLOR
tex = MD.tex


# =============================================================================
# 一、座標與圖形
# =============================================================================
def _decimals(step):
    s = repr(float(step))
    return 0 if float(step).is_integer() else len(s.split(".")[1])


def plot_axes(x_range, y_range, width=6, height=4, labels=True, font_size=20):
    """x_range、y_range = (min, max, step)；ManimGL 的刻度從 min 起每 step 一個，所以 min 必須是 step 的整數倍（assert）。
    刻度標籤的小數位數照 step（0.5 → 一位）。"""
    for lo, _, st in (x_range, y_range):
        assert abs(lo / st - round(lo / st)) < 1e-9, ("range 的起點要是 step 的整數倍", lo, st)
    ax = Axes(x_range=x_range, y_range=y_range, width=width, height=height,
              axis_config=dict(stroke_color=GREY_B, stroke_width=2, include_tip=False),
              x_axis_config=dict(decimal_number_config=dict(num_decimal_places=_decimals(x_range[2]))),
              y_axis_config=dict(decimal_number_config=dict(num_decimal_places=_decimals(y_range[2]))))
    if labels:
        ax.add_coordinate_labels(font_size=font_size)
    return ax


def curve(axes, f, x0, x1, n=400, color=GRAPH_COLOR, width=4, ylim=None):
    xs = np.linspace(x0, x1, n)
    pieces, cur = [], []
    for x in xs:
        try:
            y = float(f(x))
        except (ZeroDivisionError, ValueError):
            y = math.nan
        if not math.isfinite(y) or (ylim and not ylim[0] <= y <= ylim[1]):
            if len(cur) > 1:
                pieces.append(cur)
            cur = []
            continue
        cur.append(axes.c2p(x, y))
    if len(cur) > 1:
        pieces.append(cur)
    mobs = [VMobject().set_points_as_corners(pts).set_stroke(color, width) for pts in pieces]
    if ylim is None and len(mobs) == 1:
        return mobs[0]
    return VGroup(*mobs)


def hole(axes, x, y, color=GRAPH_COLOR, radius=0.07):
    return Circle(radius=radius).move_to(axes.c2p(x, y)).set_stroke(color, 3).set_fill(BLACK, 1)


def solid(axes, x, y, color=GRAPH_COLOR, radius=0.07):
    return Dot(axes.c2p(x, y), radius=radius).set_fill(color, 1)


# =============================================================================
# 二、ε–δ 遊戲台
# =============================================================================
class EpsDeltaStage(VGroup):
    def __init__(self, f, x_range, y_range, p, L, width=6, height=4, font_size=20, **kw):
        super().__init__(**kw)
        self.f, self.p, self.L = f, float(p), float(L)
        self.xr, self.yr = x_range, y_range
        self.axes = plot_axes(x_range, y_range, width, height, font_size=font_size)
        self.graph = curve(self.axes, f, x_range[0], x_range[1], ylim=(y_range[0], y_range[1]))
        self.p_dot = Dot(self.axes.c2p(self.p, y_range[0]), radius=0.06).set_fill(DELTA_COLOR, 1)
        self.L_dot = Dot(self.axes.c2p(x_range[0], self.L), radius=0.06).set_fill(LIMIT_COLOR, 1)
        self.add(self.axes, self.graph, self.p_dot, self.L_dot)

    def band(self, eps, L=None):
        L = self.L if L is None else float(L)
        ax, (x0, x1) = self.axes, self.xr[:2]
        lo, hi = L - float(eps), L + float(eps)
        rect = Polygon(ax.c2p(x0, lo), ax.c2p(x1, lo), ax.c2p(x1, hi), ax.c2p(x0, hi)).set_fill(EPS_COLOR, 0.18).set_stroke(width=0)
        l1 = DashedLine(ax.c2p(x0, lo), ax.c2p(x1, lo)).set_stroke(EPS_COLOR, 2)
        l2 = DashedLine(ax.c2p(x0, hi), ax.c2p(x1, hi)).set_stroke(EPS_COLOR, 2)
        lab = tex(r"\varepsilon", 26, EPS_COLOR).next_to(ax.c2p(x1, hi), RIGHT, buff=0.08)
        g = VGroup(rect, l1, l2, lab)
        g.rect, g.label = rect, lab
        return g

    def window(self, delta, center=None):
        c = self.p if center is None else float(center)
        ax, (y0, y1) = self.axes, self.yr[:2]
        a, b = c - float(delta), c + float(delta)
        rect = Polygon(ax.c2p(a, y0), ax.c2p(b, y0), ax.c2p(b, y1), ax.c2p(a, y1)).set_fill(DELTA_COLOR, 0.14).set_stroke(DELTA_COLOR, 1.5)
        lab = tex(r"\delta", 26, DELTA_COLOR).next_to(ax.c2p(c, y1), UP, buff=0.08)
        g = VGroup(rect, lab)
        g.rect, g.label = rect, lab
        return g

    def verdict(self, delta, eps, center=None, n=300, L=None):
        c = self.p if center is None else float(center)
        Lv = (self.L if center is None else float(self.f(c))) if L is None else float(L)
        xs = np.linspace(c - float(delta), c + float(delta), n)
        ax = self.axes
        g = VGroup()
        ok_all = True
        run, run_ok = [], None
        for x in xs:
            try:
                y = float(self.f(x))
            except ZeroDivisionError:
                continue
            if not math.isfinite(y):
                continue
            good = abs(y - Lv) < float(eps)
            ok_all &= good
            yc = min(max(y, self.yr[0]), self.yr[1])
            pt = ax.c2p(x, yc)
            if run_ok is None or good == run_ok:
                run.append(pt)
            else:
                if len(run) > 1:
                    g.add(VMobject().set_points_as_corners(run).set_stroke(OK_COLOR if run_ok else BAD_COLOR, 7))
                run = [run[-1], pt]
            run_ok = good
        if len(run) > 1:
            g.add(VMobject().set_points_as_corners(run).set_stroke(OK_COLOR if run_ok else BAD_COLOR, 7))
        g.ok = ok_all
        return g


# =============================================================================
# 三、數列
# =============================================================================
class SeqTail(VGroup):
    def __init__(self, seq, L, n_max=30, y_range=(0, 2, 0.5), width=10, height=3.6, font_size=20, radius=0.06, **kw):
        super().__init__(**kw)
        self.L, self.n_max = float(L), n_max
        step = 5 if n_max > 12 else 1
        self.axes = plot_axes((0, n_max + 1, step), y_range, width, height, font_size=font_size)
        self.yr = y_range
        self.dots = VGroup(*[Dot(self.axes.c2p(n, float(seq(n))), radius=radius).set_fill(GRAPH_COLOR, 1) for n in range(1, n_max + 1)])
        self.L_line = DashedLine(self.axes.c2p(0, self.L), self.axes.c2p(n_max + 1, self.L)).set_stroke(LIMIT_COLOR, 2)
        self.add(self.axes, self.L_line, self.dots)

    def band(self, eps, L=None):
        L = self.L if L is None else float(L)
        ax = self.axes
        x0, x1 = 0, self.n_max + 1
        lo, hi = L - float(eps), L + float(eps)
        rect = Polygon(ax.c2p(x0, lo), ax.c2p(x1, lo), ax.c2p(x1, hi), ax.c2p(x0, hi)).set_fill(EPS_COLOR, 0.18).set_stroke(EPS_COLOR, 1.5)
        lab = tex(r"\varepsilon", 26, EPS_COLOR).next_to(ax.c2p(x1, hi), RIGHT, buff=0.08)
        g = VGroup(rect, lab)
        g.rect, g.label = rect, lab
        return g

    def N_mark(self, N):
        ax = self.axes
        ln = DashedLine(ax.c2p(N, self.yr[0]), ax.c2p(N, self.yr[1])).set_stroke(DELTA_COLOR, 2)
        lab = tex(rf"N={N}", 24, DELTA_COLOR).next_to(ln, UP, buff=0.08)
        return VGroup(ln, lab)

    def tail(self, N, color=OK_COLOR):
        return AnimationGroup(*[d.animate.set_fill(color, 1) for d in self.dots[N - 1:]], lag_ratio=0.02)


# =============================================================================
# 四、保持記分板
# =============================================================================
class KeepBoard(VGroup):
    NAME_W = 1.9
    COL_W = 1.5
    ROW_H = 0.5

    def __init__(self, font_size=22, **kw):
        super().__init__(**kw)
        self.fs = font_size
        self.rows = [r for r, _ in ML.KEEP_ROWS]
        self.cols = [c for c, _ in ML.KEEP_COLS]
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
        heads = VGroup(zh("性質", font_size=font_size, color=GREY_A).move_to(self._raw(0, None)))
        for j, (c, h) in enumerate(ML.KEEP_COLS):
            mob = zh(h, font_size=font_size, color=GREY_A) if c == "homeo" else tex(h, font_size + 4, GREY_A)
            heads.add(mob.move_to(self._raw(0, j)))
        names = VGroup(*[zh(t, font_size=font_size).move_to(self._raw(i + 1, None)) for i, (_, t) in enumerate(ML.KEEP_ROWS)])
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
        state, _ = ML.KEEP_BOARD[(row, col)]
        mob = tex(r"\checkmark" if state == "yes" else r"\times", self.fs + 8, YES_COLOR if state == "yes" else NO_COLOR)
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
        s, a = self._scale(), self._origin.get_center()
        W = self.NAME_W + len(self.cols) * self.COL_W
        return Rectangle(width=W * s, height=self.ROW_H * s).move_to(a + s * np.array([W / 2, -(i + 0.5) * self.ROW_H, 0])).set_stroke(color, 3)

    def col_box(self, col, color=YELLOW):
        j = self.cols.index(col)
        return self._box(0, len(self.rows), j, j, color)

    def reason(self, row, col, font_size=24):
        state, t = ML.KEEP_BOARD[(row, col)]
        return MD.tex(t, font_size, YES_COLOR if state == "yes" else NO_COLOR)


# =============================================================================
# 五、逆像
# =============================================================================
def pullback(axes, f, ylo, yhi, x0, x1, color=YELLOW, n=800):
    ylo, yhi = float(ylo), float(yhi)
    ybar = Line(axes.c2p(0, ylo), axes.c2p(0, yhi)).set_stroke(color, 9)
    xs = np.linspace(x0, x1, n)
    ins = [(ylo < float(f(x)) < yhi) for x in xs]
    xsegs, pieces = VGroup(), VGroup()
    k = 0
    while k < n:
        if ins[k]:
            j = k
            while j + 1 < n and ins[j + 1]:
                j += 1
            a, b = xs[k], xs[j]
            xsegs.add(Line(axes.c2p(a, 0), axes.c2p(b, 0)).set_stroke(color, 9))
            pts = [axes.c2p(x, float(f(x))) for x in xs[k:j + 1]]
            if len(pts) > 1:
                pieces.add(VMobject().set_points_as_corners(pts).set_stroke(color, 6))
            k = j + 1
        else:
            k += 1
    g = VGroup(ybar, xsegs, pieces)
    g.ybar, g.xsegs, g.pieces = ybar, xsegs, pieces
    return g


# =============================================================================
# 六、蛛網圖
# =============================================================================
def cobweb(axes, f, x0, n, color=YELLOW, width=2.5):
    g = VGroup()
    steps = []
    x = float(x0)
    prev = axes.c2p(x, 0)
    for _ in range(n):
        y = float(f(x))
        up = Line(prev, axes.c2p(x, y)).set_stroke(color, width)
        over = Line(axes.c2p(x, y), axes.c2p(y, y)).set_stroke(color, width)
        steps.append(VGroup(up, over))
        g.add(up, over)
        prev = axes.c2p(y, y)
        x = y
    g.steps = steps
    return g


# =============================================================================
# 七、拓撲學家的正弦曲線
# =============================================================================
def sine_curve(axes, x0=0.004, color=GRAPH_COLOR, n=3000):
    seg = Line(axes.c2p(-1, 0), axes.c2p(0, 0)).set_stroke(color, 4)
    xs, ys = ML.topo_sine(n, x0)
    pts = [axes.c2p(x, y) for x, y in zip(xs, ys)]
    cv = VMobject().set_points_as_corners(pts).set_stroke(color, 1.2)
    g = VGroup(seg, cv)
    g.segment, g.curve = seg, cv
    return g


# =============================================================================
# 八、跳躍函數
# =============================================================================
def step_graph(axes, x0=0, x1=1, color=GRAPH_COLOR, jumps=None):
    """ML.jump_F 的圖：在每個 ML.JUMP_Q 跳 2⁻ᵏ；跳點下面實心（F(q) = F(q−)，左連續）、上面空心（F(q+)）。.dots[q]、.segs"""
    from fractions import Fraction as Fr
    js = sorted(q for q in (ML.JUMP_Q if jumps is None else jumps) if x0 < q < x1)
    edges = [Fr(x0)] + js + [Fr(x1)]
    segs, dots = VGroup(), {}
    for a, b in zip(edges[:-1], edges[1:]):
        y = float(ML.jump_F((a + b) / 2))
        segs.add(Line(axes.c2p(float(a), y), axes.c2p(float(b), y)).set_stroke(color, 4))
    g = VGroup(segs)
    for q in js:
        lo, hi = float(ML.jump_F(q)), float(ML.jump_F(q, strict=False))
        d = VGroup(solid(axes, float(q), lo, color, 0.06), hole(axes, float(q), hi, color, 0.06))
        dots[q] = d
        g.add(d)
    g.segs, g.dots = segs, dots
    return g
