"""
riemann_stieltjes_draw.py（由 apostol_ma 的 codes\\utils\\ma_rs_draw.py 同步）—— Apostol 第 7 章的畫圖元件（ManimGL 1.7.2；場景記作 RD：from combkit.draw import riemann_stieltjes_draw as RD）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_rs.py（RS）來；
座標軸與曲線沿用第 4 章的 LD.plot_axes、LD.curve、LD.hole、LD.solid（utils\\ma_limits_draw.py）；跳躍的圖用第 6 章的 BD.jump_graph。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色（固定，全章一致）：GRAPH_COLOR（被積函數 f，藍白）、ALPHA_COLOR（積分子 α，紫）、STRIP_COLORS（第 k 條，輪流四色）、
    U_COLOR（上和，橘）、L_COLOR（下和，青）、S_COLOR（RS 和，黃）、I_COLOR（積分值的虛線，白）、OK_COLOR、BAD_COLOR

一、StieltjesStrips(f, alpha, x_range, u_range, y_range, width=6, height=3.2, ruler=True, ruler_gap=0.85, jumps=())：α 尺（主線，非書上的名字）
    下面是座標框：橫軸是 u = α(x)，縱軸是 f；上面是 x 的數線（「尺」），x_k 用虛線連到橫軸上的 α(x_k)。
    RS 和 Σ f(t_k)Δα_k ＝ 一排「寬 Δα_k、高 f(t_k)」的長條面積；α = x 時傳 ruler=False，就是普通的 Riemann 長條。
    x_range = (a, b, step)：尺的範圍與刻度；u_range、y_range 給 LD.plot_axes（起點必須是 step 的整數倍）。
    jumps：α 或 f 跳的 x（曲線在這些點斷開）。
    .axes、.curve（參數曲線 (α(x), f(x))）、.ruler（None 或 VGroup：.line、.ticks、.labels）
    .u_pt(x, y=0) → 座標框裡 (α(x), y) 的點；.r_pt(x) → 尺上 x 的點
    .strips(P, ts=None, mode="tag", bounds=None, colors=None, opacity=0.5) → VGroup：mode = "tag"（高 f(t_k)，ts 預設中點）、
        "upper"（高 sup）、"lower"（高 inf）；bounds(a, b) → (inf, sup)（預設端點與 41 個取樣點的 min、max）。
        回傳物件有 .rects（list，寬 0 的條是 None）、.heights、.sum（float，Σ 高·Δα）
    .marks(P, ts=None, links=True) → VGroup：尺上的分點刻度 .ticks、t_k 小點 .tags、虛線 .links（尺上 x_k → 橫軸 α(x_k)）
    .area_under(x0, x1, color, opacity) → 曲線與橫軸之間的區域（∫f dα）；.area_left(x0, x1, color, opacity) → 曲線與縱軸 u = 0
        之間的區域（∫α df，分部積分的圖）
二、SumMeter(v_range, height=4, font_size=20, step=None)：鉛直的「數值刻度」（非書上）
    .scale_line、.y_of(v)；.mark(v, tex, color, side=RIGHT) → 刻度上的箭頭＋標籤；.bar(v, color, dx=0, width=0.28) → 從 0 長到 v 的直條；
    .target_line(v, tex=None, color=I_COLOR, half=0.5) → 虛線（不叫 target：ManimGL 的 Mobject.target 已被佔用）
三、RSBoard(font_size=22)：「積分存在嗎」記分板（主線，非書上）：RS.RS_ROWS 8 列 × RS.RS_COLS 4 欄
    （f 連續、α 有界變差、無共同的單邊不連續、∫f dα 存在）；.fill_now(cells)、.fill_anim(cells)、.cell_box、.row_box、.col_box、
    .reason(row, col, font_size=24)；RS.RS_STAGES["A703"/"A707"/"A710"]
四、小工具
    step_graph(axes, f, jumps, x0, x1, f_left=None, color=ALPHA_COLOR)：= BD.jump_graph（跳點畫空心＋實心）
    saw_graph(axes, x0, x1, color)：((x)) = x − [x] 的鋸齒（整數處跳）
    rational_dots(axes, x0, x1, max_den, y=1 或 函數 q ↦ 高度, color, radius)：在 p/q（q ≤ max_den）畫點；
        Dirichlet 用 y=1，Thomae 用 y=lambda q: 1/q
    cover_intervals(axes, centers, lengths, colors=None, height=0.22) → VGroup：橫軸上的小長條（測度零的覆蓋）
    cantor_bars(x0, x1, levels, y0=0, dy=0.42, height=0.16, color) → VGroup：Cantor 集 A_0..A_levels 一層一層往下畫（以畫面座標給）
"""
import math
from fractions import Fraction as Fr

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

from combkit.draw import real_complex_draw as MD
from combkit import riemann_stieltjes as RS
from combkit.draw import limits_continuity_draw as LD
from combkit.draw import bounded_variation_draw as BD

GRAPH_COLOR = LD.GRAPH_COLOR
ALPHA_COLOR = PURPLE_B
STRIP_COLORS = BD.PART_COLORS
U_COLOR = ORANGE
L_COLOR = TEAL
S_COLOR = YELLOW
I_COLOR = WHITE
OK_COLOR = GREEN
BAD_COLOR = RED
NA_COLOR = GREY_B
GRID_COLOR = GREY_D


def tex(s, size=30, color=WHITE):
    return MD.tex(s, size, color)


def _fmt(v):
    v = float(v)
    return f"{v:.0f}" if abs(v - round(v)) < 1e-9 else f"{v:.3f}".rstrip("0")


# =============================================================================
# 一、α 尺
# =============================================================================
class StieltjesStrips(VGroup):
    def __init__(self, f, alpha, x_range, u_range, y_range, width=6, height=3.2, ruler=True, ruler_gap=0.85,
                 jumps=(), font_size=20, n=400, color=GRAPH_COLOR, **kw):
        super().__init__(**kw)
        self.f, self.alpha = f, alpha
        self.xr, self.ur, self.yr = x_range, u_range, y_range
        self.jumps = sorted(float(j) for j in jumps)
        self.axes = LD.plot_axes(u_range, y_range, width, height, font_size=font_size)
        a, b = float(x_range[0]), float(x_range[1])
        edges = [a] + [j for j in self.jumps if a < j < b] + [b]
        pieces = VGroup()
        for p, q in zip(edges, edges[1:]):
            lo = p + (1e-9 if p in self.jumps else 0)
            hi = q - (1e-9 if q in self.jumps else 0)
            xs = np.linspace(lo, hi, max(3, int(n * (q - p) / (b - a)) + 3))
            pts = [self.axes.c2p(float(alpha(x)), float(f(x))) for x in xs]
            pieces.add(VMobject().set_points_as_corners(pts).set_stroke(color, 4))
        self.curve = pieces
        self.add(self.axes, self.curve)
        self.ruler = None
        if ruler:
            y = self.axes.get_top()[1] + ruler_gap
            left, right = self.axes.c2p(u_range[0], 0)[0], self.axes.c2p(u_range[1], 0)[0]
            self._rx = lambda x: left + (right - left) * (float(x) - a) / (b - a)
            self._ry = y
            line = Line(np.array([left, y, 0]), np.array([right, y, 0])).set_stroke(GREY_A, 2.5)
            ticks, labels = VGroup(), VGroup()
            step = float(x_range[2])
            k = 0
            while a + k * step <= b + 1e-9:
                xv = a + k * step
                p = np.array([self._rx(xv), y, 0])
                ticks.add(Line(p + 0.08 * DOWN, p + 0.08 * UP).set_stroke(GREY_A, 2))
                labels.add(tex(_fmt(xv), font_size, GREY_A).next_to(p, UP, buff=0.1))
                k += 1
            name = tex("x", font_size + 4, GREY_A).next_to(line, LEFT, buff=0.15)
            self.ruler = VGroup(line, ticks, labels, name)
            self.ruler.line, self.ruler.ticks, self.ruler.labels = line, ticks, labels
            self.add(self.ruler)

    def u_pt(self, x, y=0):
        return self.axes.c2p(float(self.alpha(x)), float(y))

    def r_pt(self, x):
        a, b = float(self.xr[0]), float(self.xr[1])
        p0, p1 = self.ruler.line.get_start(), self.ruler.line.get_end()     # 跟著 shift／scale 走
        return p0 + (p1 - p0) * (float(x) - a) / (b - a)

    def _bounds(self, a, b):
        xs = np.linspace(float(a), float(b), 41)
        vs = [float(self.f(x)) for x in xs]
        return min(vs), max(vs)

    def strips(self, P, ts=None, mode="tag", bounds=None, colors=None, opacity=0.5):
        colors = colors or STRIP_COLORS
        if mode == "tag" and ts is None:
            ts = [(p + q) / 2 for p, q in zip(P, P[1:])]
        bd = bounds or self._bounds
        g = VGroup()
        rects, heights, total = [], [], 0.0
        for k, (p, q) in enumerate(zip(P, P[1:])):
            if mode == "tag":
                h = float(self.f(ts[k]))
            else:
                m, M = bd(p, q)
                h = float(M if mode == "upper" else m)
            u0, u1 = float(self.alpha(p)), float(self.alpha(q))
            heights.append(h)
            total += h * (u1 - u0)
            if abs(u1 - u0) < 1e-12:
                rects.append(None)
                continue
            corners = [self.axes.c2p(u0, 0), self.axes.c2p(u1, 0), self.axes.c2p(u1, h), self.axes.c2p(u0, h)]
            r = Polygon(*corners).set_stroke(colors[k % len(colors)], 2).set_fill(colors[k % len(colors)], opacity)
            rects.append(r)
            g.add(r)
        g.rects, g.heights, g.sum = rects, heights, total
        return g

    def marks(self, P, ts=None, links=True, color=WHITE, tag_color=S_COLOR):
        ticks, tags_, lk = VGroup(), VGroup(), VGroup()
        if self.ruler is not None:
            for p in P:
                rp = self.r_pt(p)
                ticks.add(Line(rp + 0.13 * DOWN, rp + 0.13 * UP).set_stroke(color, 3))
                if links:
                    lk.add(DashedLine(rp + 0.13 * DOWN, self.u_pt(p), dash_length=0.08).set_stroke(GREY_B, 1.5))
            for t in ts or []:
                tags_.add(Dot(self.r_pt(t), radius=0.05).set_fill(tag_color, 1))
        else:
            for p in P:
                b = self.u_pt(p)
                ticks.add(Line(b + 0.12 * DOWN, b + 0.12 * UP).set_stroke(color, 3))
            for t in ts or []:
                tags_.add(Dot(self.u_pt(t), radius=0.05).set_fill(tag_color, 1))
        g = VGroup(lk, ticks, tags_)
        g.ticks, g.tags, g.links = ticks, tags_, lk
        return g

    def _samples(self, x0, x1, n=300):
        xs = np.linspace(float(x0), float(x1), n)
        js = [j for j in self.jumps if x0 < j < x1]
        xs = sorted(set(xs.tolist()) | {j - 1e-9 for j in js} | {j + 1e-9 for j in js})
        return [(float(self.alpha(x)), float(self.f(x))) for x in xs]

    def area_under(self, x0, x1, color=S_COLOR, opacity=0.35):
        pts = self._samples(x0, x1)
        poly = [self.axes.c2p(u, v) for u, v in pts] + [self.axes.c2p(pts[-1][0], 0), self.axes.c2p(pts[0][0], 0)]
        return Polygon(*poly).set_stroke(width=0).set_fill(color, opacity)

    def area_left(self, x0, x1, color=ALPHA_COLOR, opacity=0.35):
        pts = self._samples(x0, x1)
        poly = [self.axes.c2p(u, v) for u, v in pts] + [self.axes.c2p(0, pts[-1][1]), self.axes.c2p(0, pts[0][1])]
        return Polygon(*poly).set_stroke(width=0).set_fill(color, opacity)


# =============================================================================
# 二、數值刻度
# =============================================================================
class SumMeter(VGroup):
    def __init__(self, v_range, height=4, font_size=20, step=None, **kw):
        super().__init__(**kw)
        self.lo, self.hi = float(v_range[0]), float(v_range[1])
        self.h = height
        line = Line(np.array([0, -height / 2, 0]), np.array([0, height / 2, 0])).set_stroke(GREY_A, 2.5)
        ticks = VGroup()
        if step:
            k = math.ceil(self.lo / step - 1e-9)
            while k * step <= self.hi + 1e-9:
                v = k * step
                p = np.array([0, self.y_of(v), 0])
                ticks.add(Line(p + 0.07 * LEFT, p + 0.07 * RIGHT).set_stroke(GREY_A, 2))
                ticks.add(tex(_fmt(v), font_size, GREY_A).next_to(p, LEFT, buff=0.12))
                k += 1
        self.scale_line, self.ticks = line, ticks
        self._o = Dot(ORIGIN, radius=0.001).set_opacity(0)
        self._u = Dot(UP, radius=0.001).set_opacity(0)
        self.add(line, ticks, self._o, self._u)

    def y_of(self, v):
        return -self.h / 2 + self.h * (float(v) - self.lo) / (self.hi - self.lo)

    def _pt(self, v, dx=0.0):
        s = self._u.get_center()[1] - self._o.get_center()[1]
        return self._o.get_center() + s * np.array([dx, self.y_of(v), 0])

    def mark(self, v, text=None, color=S_COLOR, side=RIGHT, font_size=22):
        p = self._pt(v)
        arr = Arrow(p + 0.45 * side, p + 0.05 * side, buff=0, stroke_width=3).set_color(color)
        g = VGroup(arr)
        if text:
            g.add(tex(text, font_size, color).next_to(arr, side, buff=0.08))
        return g

    def bar(self, v, color=S_COLOR, dx=0.3, width=0.28):
        p0, p1 = self._pt(max(min(0.0, self.hi), self.lo), dx), self._pt(v, dx)
        h = abs(p1[1] - p0[1])
        r = Rectangle(width=width, height=max(h, 1e-3)).set_stroke(BLACK, 1).set_fill(color, 0.9)
        return r.move_to((p0 + p1) / 2)

    def target_line(self, v, text=None, color=I_COLOR, half=0.5, font_size=22):
        p = self._pt(v)
        ln = DashedLine(p + half * LEFT, p + half * RIGHT).set_stroke(color, 2.5)
        g = VGroup(ln)
        if text:
            g.add(tex(text, font_size, color).next_to(ln, RIGHT, buff=0.1))
        return g


# =============================================================================
# 三、「積分存在嗎」記分板
# =============================================================================
class RSBoard(VGroup):
    NAME_W = 2.0
    COL_W = 1.95
    ROW_H = 0.5
    COLOR = dict(yes=OK_COLOR, no=BAD_COLOR, na=NA_COLOR)

    def __init__(self, font_size=22, **kw):
        super().__init__(**kw)
        self.fs = font_size
        self.rows = [r for r, _ in RS.RS_ROWS]
        self.cols = [c for c, _ in RS.RS_COLS]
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
        heads = VGroup(tex(r"f,\ \alpha", font_size + 4, GREY_A).move_to(self._raw(0, None)))
        for j, (c, parts) in enumerate(RS.RS_COLS):
            if isinstance(parts[0], tuple):          # 兩行的欄名
                mob = VGroup(*[mixed(*ln, font_size=font_size - 2, color=GREY_A) for ln in parts]).arrange(DOWN, buff=0.04)
            else:
                mob = mixed(*parts, font_size=font_size, color=GREY_A)
            if mob.get_width() > self.COL_W - 0.1:
                mob.set_width(self.COL_W - 0.1)
            if mob.get_height() > self.ROW_H - 0.06:
                mob.set_height(self.ROW_H - 0.06)
            heads.add(mob.move_to(self._raw(0, j)))
        names = VGroup(*[tex(t, font_size + 4).move_to(self._raw(i + 1, None)) for i, (_, t) in enumerate(RS.RS_ROWS)])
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
        state, _ = RS.RS_BOARD[(row, col)]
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
        state, t = RS.RS_BOARD[(row, col)]
        return tex(t, font_size, self.COLOR[state])


# =============================================================================
# 四、小工具
# =============================================================================
def step_graph(axes, f, jumps, x0, x1, f_left=None, f_right=None, color=ALPHA_COLOR, width=4, n=200, radius=0.06):
    """跳躍函數的圖。每一段在跳點兩邊都是開的；跳點上：左極限（f_left）、右極限（f_right）
    和函數值 f(c) 不同時各畫空心點，f(c) 畫實心點——所以 f(c) 不必等於任何一邊的極限
    （例如 step3、α₀）。跳點也可以是端點 x0 或 x1（只畫那一側的極限）。"""
    fl = f_left or (lambda x: f(x - 1e-9))
    fr = f_right or (lambda x: f(x + 1e-9))
    js = sorted({float(j) for j in jumps if x0 <= float(j) <= x1})
    edges = sorted({float(x0), float(x1)} | set(js))
    pieces, dots = VGroup(), {}
    for a, b in zip(edges, edges[1:]):
        aa = a + 1e-9 if a in js else a
        bb = b - 1e-9 if b in js else b
        xs = np.linspace(aa, bb, max(2, int(n * (b - a) / (x1 - x0)) + 2))
        pieces.add(VMobject().set_points_as_corners([axes.c2p(x, float(f(x))) for x in xs]).set_stroke(color, width))
    g = VGroup(pieces)
    for j in js:
        v = float(f(j))
        d = VGroup()
        lims = ([float(fl(j))] if j > x0 else []) + ([float(fr(j))] if j < x1 else [])
        lims = [y for k, y in enumerate(lims) if all(abs(y - z) > 1e-6 for z in lims[:k])]
        for y in lims:
            if abs(y - v) > 1e-6:
                d.add(LD.hole(axes, j, y, color, radius))
        d.add(LD.solid(axes, j, v, color, radius))
        dots[j] = d
        g.add(d)
    g.pieces, g.dots = pieces, dots
    return g


def saw_graph(axes, x0, x1, color=ALPHA_COLOR):
    js = [k for k in range(math.floor(x0) + 1, math.ceil(x1)) if x0 < k < x1]
    return BD.jump_graph(axes, RS.saw, js, x0, x1, f_left=lambda x: 1.0, color=color)


def rational_dots(axes, x0, x1, max_den, y=1, color=GRAPH_COLOR, radius=0.04):
    pts = sorted({Fr(p, q) for q in range(1, max_den + 1) for p in range(math.ceil(x0 * q), math.floor(x1 * q) + 1)})
    g = VGroup()
    for r in pts:
        h = y(r.denominator) if callable(y) else y
        g.add(Dot(axes.c2p(float(r), float(h)), radius=radius * (1.0 if not callable(y) else max(0.5, 1.6 / r.denominator ** 0.5))).set_fill(color, 1))
    g.points_q = pts
    return g


def cover_intervals(axes, centers, lengths, colors=None, height=0.22, opacity=0.55):
    colors = colors or STRIP_COLORS
    g = VGroup()
    for k, (c, L) in enumerate(zip(centers, lengths)):
        p0, p1 = axes.c2p(float(c) - float(L) / 2, 0), axes.c2p(float(c) + float(L) / 2, 0)
        w = max(p1[0] - p0[0], 0.01)
        g.add(Rectangle(width=w, height=height).move_to((p0 + p1) / 2).set_stroke(colors[k % len(colors)], 1.5)
              .set_fill(colors[k % len(colors)], opacity))
    return g


def cantor_bars(x0, x1, levels, y0=0.0, dy=0.42, height=0.16, color=GRAPH_COLOR):
    g = VGroup()
    ivs = [(Fr(0), Fr(1))]
    for lev in range(levels + 1):
        row = VGroup()
        for a, b in ivs:
            xa, xb = x0 + (x1 - x0) * float(a), x0 + (x1 - x0) * float(b)
            row.add(Rectangle(width=max(xb - xa, 0.004), height=height).move_to(np.array([(xa + xb) / 2, y0 - lev * dy, 0]))
                    .set_stroke(width=0).set_fill(color, 1))
        g.add(row)
        ivs = [iv for a, b in ivs for iv in ((a, a + (b - a) / 3), (b - (b - a) / 3, b))]
    return g
