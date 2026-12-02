"""
point_topology_draw.py（由 apostol_ma 的 codes\\utils\\ma_topo_draw.py 同步）—— Apostol 第 3 章的畫圖元件（ManimGL 1.7.2；場景記作 TD：from combkit.draw import point_topology_draw as TD）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_topo.py（MT）來；
數線用 utils\\ma_draw.py 的 real_line（RealLine：.n2p、.dot、.hollow、.interval）、平面用 MD.cplane（有 .c2p(x, y)）。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色（固定，全章一致）：
    PROBE_COLOR（球探針，黃）；點的種類 PT_COLOR["int"（內點，綠）、"bd"（邊界點，橘）、"acc"（聚點，粉紅）、"iso"（孤立點，藍）、"out"（外面，灰）]；
    SET_COLOR（集合本身，淡藍）；UMB_COLORS（傘的循環色）；METRIC_COLOR[kind]（l2 白、l1 綠、linf 藍、ell4 橘、lp 灰）

一、TopoBoard(font_size=22)：拓撲記分板（MT.TOPO_ROWS 的 10 列 × MT.TOPO_COLS 的 5 欄：開、閉、有界、聚點集、緊）
    格線、表頭、列名一開始就在；格子內容在 fill 時才出現（✓ 綠、✗ 紅、集合用白色 TeX）。
    .fill_now(cells)、.fill_anim(cells, lag_ratio=0.05) → 動畫；cells 是 MT.TOPO_STAGES["A30x"] 那樣的 [(row, col)]
    .cell_box(row, col, color)、.row_box(row, color)、.col_box(col, color) → 框（自己 ShowCreation）；.marks[(row, col)]
    用法：tb = TD.TopoBoard().scale(0.8).to_edge(RIGHT); tb.fill_now(前幾幕的格子); self.add(tb); self.play(tb.fill_anim(MT.TOPO_STAGES["A304"]))
二、數線上的集合
    draw_ivset(line, S, color=SET_COLOR, width=7) → VGroup：把 MT.IntervalSet 畫上去（開端點空心、閉端點實心、單點是實心點）
    point_set(line, xs, color=SET_COLOR, radius=0.05) → VGroup of Dot（xs 可以是 Fraction）
三、球探針
    probe1d(line, x, r, color=PROBE_COLOR, height=0.55) → VGroup(band, lpar, rpar, center)：數線上的 B(x; r)（半透明帶＋兩端括號＋中心點）
    probe2d(plane, center, r, kind="l2", color=PROBE_COLOR, p=None) → VMobject：平面上的球（kind 照 MT.ball_outline："l2"、"l1"、"linf"、"ell4"、"lp"）
    color_by_ball(dots, pts, x, r, inside=PT_COLOR["acc"], outside=PT_COLOR["out"]) → 動畫：球裡的點變色（1 維：pts 是數；回傳 AnimationGroup）
四、二分法
    bisect_bars(line, track, gap=0.32, color=YELLOW, labels=True, font_size=20) → VGroup：MT.SIN_TRACK 每一層畫一條線段（往下排），右邊標長度與點數；
        .bars[k]、.labs[k]
    nested_squares(plane, track2d, color=YELLOW) → VGroup：MT.LISS_TRACK 的正方形（由大到小）；.sq[k]
五、覆蓋
    umbrella(line, a, b, color, h=0.6, opacity=0.25) → VGroup(fill, arc)：開區間 (a, b) 上的一把「傘」（半橢圓，端點不含）
    umbrellas(line, intervals, h0=0.45, dh=0.12, colors=UMB_COLORS) → VGroup：一排傘（高度交錯，免得疊在一起）；intervals 是 (a, b) 或 MT.Interval
六、Cantor 集與套娃
    cantor_bars(line, k_max=4, gap=0.3, color=TEAL) → VGroup：第 0..k_max 層（往下排）；.levels[k]
    nested_intervals(line, ivs, gap=0.28, color=TEAL) → VGroup：一串區間（往下排；MT.IntervalSet 或 (a, b, lc, rc)）
七、有理球（圖 3.2）
    rational_ball_fig(plane, x, r, y, q) → VGroup：大圓 B(x; r)（白虛線）、小圓 B(y; q)（黃）、點 x（白）、y（綠）、標籤；.big、.small、.dx、.dy
八、度量的球
    metric_balls(plane, kinds=("l2", "l1", "linf"), r=1, center=(0, 0)) → VGroup：同一個中心的幾種單位球；.ball[kind]
    metric_label(kind, font_size=24) → Tex（MT.METRIC_TEX）
"""
import math

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

from combkit.draw import real_complex_draw as MD
from combkit import point_topology as MT

PROBE_COLOR = YELLOW
PT_COLOR = {"int": GREEN, "bd": ORANGE, "acc": PINK, "iso": BLUE_B, "out": GREY_B}
SET_COLOR = BLUE_C
UMB_COLORS = [TEAL_C, GOLD_C, MAROON_B, BLUE_C, GREEN_C, PURPLE_B, ORANGE]
METRIC_COLOR = {"l2": WHITE, "l1": GREEN_C, "linf": BLUE_C, "ell4": ORANGE, "lp": GREY_B}
GRID_COLOR = GREY_D
YES_COLOR, NO_COLOR = MD.YES_COLOR, MD.NO_COLOR
tex = MD.tex


def _f(v):
    return float(v)


# =============================================================================
# 一、拓撲記分板
# =============================================================================
class TopoBoard(VGroup):
    NAME_W = 3.0
    COL_W = 1.25
    ROW_H = 0.42

    def __init__(self, font_size=22, **kw):
        super().__init__(**kw)
        self.fs = font_size
        self.rows = [r for r, _ in MT.TOPO_ROWS]
        self.cols = [c for c, _ in MT.TOPO_COLS]
        n, m = len(self.rows), len(self.cols)
        W = self.NAME_W + m * self.COL_W
        grid = VGroup()
        for i in range(n + 2):
            y = -i * self.ROW_H
            grid.add(Line(np.array([0, y, 0]), np.array([W, y, 0])).set_stroke(GRID_COLOR, 2 if i in (0, 1, n + 1) else 1.2))
        xs = [0, self.NAME_W] + [self.NAME_W + (j + 1) * self.COL_W for j in range(m)]
        for x in xs:
            grid.add(Line(np.array([x, 0, 0]), np.array([x, -(n + 1) * self.ROW_H, 0])).set_stroke(GRID_COLOR, 1.2))
        self.grid = grid
        self._origin = Dot(ORIGIN, radius=0.001).set_opacity(0)
        self._unit = Dot(RIGHT, radius=0.001).set_opacity(0)
        heads = VGroup(zh("集合", font_size=font_size, color=GREY_A).move_to(self._raw(0, None)))
        for j, (_, h) in enumerate(MT.TOPO_COLS):
            heads.add(zh(h, font_size=font_size, color=GREY_A).move_to(self._raw(0, j)))
        names = VGroup()
        self.name = {}
        for i, (r, t) in enumerate(MT.TOPO_ROWS):
            mob = tex(t, font_size + 4)
            if r == "cantor":
                mob = mixed("$C$", "（Cantor 集，非書上）", font_size=font_size - 2)
            if r == "qrel":
                mob = mixed(rf"${t}$", "，在 ", r"$\mathbf{Q}$", " 裡", font_size=font_size - 2)
            if mob.get_width() > self.NAME_W - 0.15:
                mob.set_width(self.NAME_W - 0.15)
            mob.move_to(self._raw(i + 1, None))
            names.add(mob)
            self.name[r] = mob
        self.heads, self.names = heads, names
        self.marks = {}
        self.add(grid, heads, names, self._origin, self._unit)
        self.center()

    def _raw(self, i, j):
        x = self.NAME_W / 2 if j is None else self.NAME_W + (j + 0.5) * self.COL_W
        return np.array([x, -(i + 0.5) * self.ROW_H, 0])

    def _pos(self, i, j):
        s = self._unit.get_center()[0] - self._origin.get_center()[0]
        return self._origin.get_center() + s * self._raw(i, j)

    def _scale(self):
        return self._unit.get_center()[0] - self._origin.get_center()[0]

    def _make(self, row, col):
        i, j = self.rows.index(row) + 1, self.cols.index(col)
        state, t = MT.TOPO_BOARD[(row, col)]
        s = self._scale()
        if state == "set":
            mob = tex(t, self.fs + 2) if "自己" not in t else zh("自己", font_size=self.fs)
        else:
            mob = tex(t, self.fs + 6, YES_COLOR if state == "yes" else NO_COLOR)
        mob.scale(s)
        if mob.get_width() > (self.COL_W - 0.1) * s:
            mob.set_width((self.COL_W - 0.1) * s)
        return mob.move_to(self._pos(i, j))

    def fill_now(self, cells):
        for c in cells:
            if c not in self.marks:
                self.marks[c] = self._make(*c)
                self.add(self.marks[c])
        return self

    def fill_anim(self, cells, lag_ratio=0.05):
        new = []
        for c in cells:
            if c not in self.marks:
                self.marks[c] = self._make(*c)
                self.add(self.marks[c])
                new.append(self.marks[c])
        return LaggedStart(*[FadeIn(m, scale=1.3) for m in new], lag_ratio=lag_ratio)

    def _box(self, i0, i1, j0, j1, color):
        s = self._scale()
        a = self._origin.get_center()
        x0 = 0 if j0 is None else self.NAME_W + j0 * self.COL_W
        x1 = self.NAME_W if j1 is None else self.NAME_W + (j1 + 1) * self.COL_W
        y0, y1 = -i0 * self.ROW_H, -(i1 + 1) * self.ROW_H
        return Rectangle(width=(x1 - x0) * s, height=(y0 - y1) * s).move_to(a + s * np.array([(x0 + x1) / 2, (y0 + y1) / 2, 0])) \
            .set_stroke(color, 3)

    def cell_box(self, row, col, color=YELLOW):
        i, j = self.rows.index(row) + 1, self.cols.index(col)
        return self._box(i, i, j, j, color)

    def row_box(self, row, color=YELLOW):
        i = self.rows.index(row) + 1
        s = self._scale()
        a = self._origin.get_center()
        W = self.NAME_W + len(self.cols) * self.COL_W
        return Rectangle(width=W * s, height=self.ROW_H * s).move_to(a + s * np.array([W / 2, -(i + 0.5) * self.ROW_H, 0])).set_stroke(color, 3)

    def col_box(self, col, color=YELLOW):
        j = self.cols.index(col)
        return self._box(0, len(self.rows), j, j, color)


# =============================================================================
# 二、數線上的集合
# =============================================================================
def draw_ivset(line, S, color=SET_COLOR, width=7):
    g = VGroup()
    for i in S.ivs:
        a = max(_f(i.a), line.x_min) if not math.isinf(i.a) else line.x_min
        b = min(_f(i.b), line.x_max) if not math.isinf(i.b) else line.x_max
        if i.a == i.b:
            g.add(line.dot(a, color, 0.09))
            continue
        seg = Line(line.n2p(a), line.n2p(b)).set_stroke(color, width)
        g.add(seg)
        if not math.isinf(i.a):
            g.add(line.dot(a, color, 0.09) if i.lc else line.hollow(a, color))
        if not math.isinf(i.b):
            g.add(line.dot(b, color, 0.09) if i.rc else line.hollow(b, color))
    return g


def point_set(line, xs, color=SET_COLOR, radius=0.05):
    return VGroup(*[Dot(line.n2p(_f(x)), radius=radius).set_fill(color, 1) for x in xs])


# =============================================================================
# 三、球探針
# =============================================================================
def probe1d(line, x, r, color=PROBE_COLOR, height=0.55):
    p0, p1 = line.n2p(_f(x) - _f(r)), line.n2p(_f(x) + _f(r))
    w = max(np.linalg.norm(p1 - p0), 0.01)
    band = Rectangle(width=w, height=height).move_to((p0 + p1) / 2).set_fill(color, 0.22).set_stroke(width=0)
    lp = tex("(", 40, color).move_to(p0)
    rp = tex(")", 40, color).move_to(p1)
    c = Dot(line.n2p(_f(x)), radius=0.06).set_fill(color, 1)
    g = VGroup(band, lp, rp, c)
    g.band, g.lpar, g.rpar, g.center_dot = band, lp, rp, c
    return g


def probe2d(plane, center, r, kind="l2", color=PROBE_COLOR, p=None, opacity=0.18):
    pts = MT.ball_outline(kind, r=_f(r), center=(_f(center[0]), _f(center[1])), n=160, p=p)
    shape = Polygon(*[plane.c2p(u, v) for u, v in pts]).set_stroke(color, 3).set_fill(color, opacity)
    return shape


def color_by_ball(dots, pts, x, r, inside=None, outside=None):
    inside = inside or PT_COLOR["acc"]
    outside = outside or PT_COLOR["out"]
    anims = []
    for d, p in zip(dots, pts):
        anims.append(d.animate.set_fill(inside if abs(_f(p) - _f(x)) < _f(r) else outside, 1))
    return AnimationGroup(*anims)


# =============================================================================
# 四、二分法
# =============================================================================
def bisect_bars(line, track, gap=0.32, color=YELLOW, labels=True, font_size=20):
    g = VGroup()
    g.bars, g.labs = VGroup(), VGroup()
    y0 = line.line.get_center()[1]
    for k, (lo, hi, cnt) in enumerate(track, start=1):
        a, b = line.n2p(_f(lo)), line.n2p(_f(hi))
        dy = -(k * gap) * UP
        bar = Line(a + dy, b + dy).set_stroke(color, 5)
        ends = VGroup(Line(a + dy + 0.07 * UP, a + dy + 0.07 * DOWN), Line(b + dy + 0.07 * UP, b + dy + 0.07 * DOWN)).set_stroke(color, 2)
        g.bars.add(VGroup(bar, ends))
        if labels:
            lab = tex(rf"\tfrac{{1}}{{{2 ** (k - 1)}}}\ \ ({cnt})" if k > 1 else rf"1\ \ ({cnt})", font_size, GREY_A)
            lab.next_to(b + dy, RIGHT, buff=0.15)
            g.labs.add(lab)
    g.add(g.bars, g.labs)
    return g


def nested_squares(plane, track2d, color=YELLOW):
    g = VGroup()
    g.sq = VGroup()
    for k, (x0, x1, y0, y1, _c) in enumerate(track2d):
        sq = Polygon(plane.c2p(_f(x0), _f(y0)), plane.c2p(_f(x1), _f(y0)), plane.c2p(_f(x1), _f(y1)), plane.c2p(_f(x0), _f(y1)))
        sq.set_stroke(color, max(1.5, 4 - 0.4 * k)).set_fill(color, 0.06)
        g.sq.add(sq)
    g.add(g.sq)
    return g


# =============================================================================
# 五、覆蓋
# =============================================================================
def umbrella(line, a, b, color, h=0.6, opacity=0.25):
    pa, pb = line.n2p(_f(a)), line.n2p(_f(b))
    c = (pa + pb) / 2
    w = np.linalg.norm(pb - pa) / 2
    ts = np.linspace(0, PI, 40)
    pts = [c + w * math.cos(t) * RIGHT + h * math.sin(t) * UP for t in ts]
    arc = VMobject().set_points_smoothly(pts).set_stroke(color, 3)
    fill = Polygon(*pts).set_stroke(width=0).set_fill(color, opacity)
    ends = VGroup(line.hollow(_f(a), color, 0.06), line.hollow(_f(b), color, 0.06))
    g = VGroup(fill, arc, ends)
    g.fill, g.arc = fill, arc
    return g


def umbrellas(line, intervals, h0=0.45, dh=0.12, colors=None):
    colors = colors or UMB_COLORS
    g = VGroup()
    for k, i in enumerate(intervals):
        a, b = (i.a, i.b) if isinstance(i, MT.Interval) else i
        g.add(umbrella(line, a, b, colors[k % len(colors)], h=h0 + dh * (k % 3)))
    return g


# =============================================================================
# 六、Cantor 集與套娃
# =============================================================================
def cantor_bars(line, k_max=4, gap=0.3, color=TEAL):
    g = VGroup()
    g.levels = VGroup()
    for k in range(k_max + 1):
        dy = -(k + 1) * gap * UP
        lev = VGroup(*[Line(line.n2p(_f(a)) + dy, line.n2p(_f(b)) + dy).set_stroke(color, 6) for a, b in MT.cantor_level(k)])
        g.levels.add(lev)
    g.add(g.levels)
    return g


def nested_intervals(line, ivs, gap=0.28, color=TEAL):
    g = VGroup()
    for k, S in enumerate(ivs):
        sub = draw_ivset(line, S, color=color, width=5) if isinstance(S, MT.IntervalSet) else \
            line.interval(_f(S[0]), _f(S[1]), S[2], S[3], color, 5)
        sub.shift(-(k + 1) * gap * UP)
        g.add(sub)
    return g


# =============================================================================
# 七、有理球（圖 3.2）
# =============================================================================
def rational_ball_fig(plane, x, r, y, q, font_size=30):
    xp = plane.c2p(_f(x[0]), _f(x[1]))
    yp = plane.c2p(_f(y[0]), _f(y[1]))
    unit = np.linalg.norm(plane.c2p(1, 0) - plane.c2p(0, 0))
    big = DashedVMobject(Circle(radius=_f(r) * unit), num_dashes=60).move_to(xp).set_stroke(WHITE, 2.5)
    small = Circle(radius=_f(q) * unit).move_to(yp).set_stroke(PROBE_COLOR, 3).set_fill(PROBE_COLOR, 0.15)
    dx = Dot(xp, radius=0.05).set_fill(WHITE, 1)
    dy = Dot(yp, radius=0.05).set_fill(GREEN, 1)
    lx = tex(r"\mathbf{x}", font_size).next_to(dx, LEFT + DOWN, buff=0.05)
    ly = tex(r"\mathbf{y}", font_size, GREEN).next_to(dy, RIGHT + UP, buff=0.05)
    g = VGroup(big, small, dx, dy, lx, ly)
    g.big, g.small, g.dx, g.dy, g.lx, g.ly = big, small, dx, dy, lx, ly
    return g


# =============================================================================
# 八、度量的球
# =============================================================================
def metric_balls(plane, kinds=("l2", "l1", "linf"), r=1, center=(0, 0), opacity=0.08):
    g = VGroup()
    g.ball = {}
    for k in kinds:
        b = probe2d(plane, center, r, kind=k, color=METRIC_COLOR[k], opacity=opacity)
        g.ball[k] = b
        g.add(b)
    return g


def metric_label(kind, font_size=24):
    return tex(MT.METRIC_TEX[kind], font_size, METRIC_COLOR.get(kind, WHITE))
