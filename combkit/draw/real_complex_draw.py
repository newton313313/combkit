"""
real_complex_draw.py（由 apostol_ma 的 codes\\utils\\ma_draw.py 同步）—— Apostol 第 1 章（與書前）的畫圖元件（ManimGL 1.7.2；場景記作 MD：from combkit.draw import real_complex_draw as MD）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_numbers.py（MN）來。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色：SQRT2_COLOR（√2，黃）、ONEI_COLOR（1+i，青）、YES_COLOR（綠）、NO_COLOR（紅）、NA_COLOR（灰）、BOUND_COLOR（上界，橘）

一、AxiomBoard(rows=MN.STRUCTS, cell_w=0.56, cell_h=0.46, font_size=26)：公理記分板
    上方：公理編號 1–10，再上一列分組標「體公理（1–5）」「序公理（6–9）」「完備（10）」；左邊：數系 ℤ、ℤ₅、ℚ、ℝ、ℂ、ℝ*。
    .cells[(s, k)]（格子）、.row_label[s]、.marks[(s, k)]（已經放上的符號）
    .mark_anim(cells, lag_ratio=0.08) → 動畫：把 MN.BOARD 的狀態（✓ 綠、✗ 紅、— 灰）一格一格淡入；例：self.play(board.mark_anim(MN.BOARD_STAGES["A101"]))
    .mark_now(cells)：不動畫直接放上（下一幕接著用時）
    .row_box(s, color)、.col_box(k, color)：圍住一列／一欄的框（回傳物件，自己 ShowCreation）
    .reason(s, k, font_size=24)：該格的理由（MN.BOARD 的中文，zh 文字）
二、數線
    real_line(x_min, x_max, width=11, ticks=None, labels=None, font_size=24) → RealLine（VGroup）：.n2p(x)、.line、.ticks、.labels
    RealLine.dot(x, color, radius=0.07)、.hollow(x, color)（空心點＝不含端點）、.interval(a, b, left_closed, right_closed, color)
    RealLine.marker(x, tex, color, up=True)：箭頭＋標籤（上界、sup 用）
三、ZoomLadder(x=("sqrt", 2), n=4, width=10.5, top=2.3, gap=1.15)：數線放大鏡（定理 1.20）
    第 k 層是區間 [r_k, r_k + 10^{−k}] 切成 10 段（MN.nested）；黃色標出下一層的那一段，虛線連到下一層的兩端。
    .levels[k]（線＋刻度＋兩端標籤＋位數）、.highlights[k]、.connectors[k]（k = 0..n−1）、.digit_labels[k]（每格下面的 0–9）
四、EuclidRect(a, b, unit=0.1)：定理 1.6 的「大減小」：a×b 長方形依序切下正方形（MN.euclid_rect）
    .outline、.squares（VGroup，依切下的順序）、.side_labels（每塊正方形的邊長，太小的不標）
五、cs_parabola(A, B, C, x_range, y_range, width=5, height=3.2) → VGroup(axes, graph, min_dot)：Σ(a_k x + b_k)² 的拋物線
    屬性 .axes、.graph、.min_dot（最低點 (−B/A, C − B²/A)）
六、複數平面
    cplane(x_range=(-3, 3, 1), y_range=(-2, 2, 1), unit=1.0, labels=True) → ManimGL ComplexPlane（.n2p(z)）
    cvec(plane, z, color, label_tex=None, direction=UR) → VGroup(arrow, dot, label)；angle_arc(plane, z, radius=0.5, color) → 從 0 到 arg z 的弧
    roots_circle(plane, z, n, color=TEAL) → VGroup(circle, dots, polygon)：定理 1.51 的 n 個根，.dots[k] 是 z_k
    log_ladder(plane, z, ks=(-2, -1, 0, 1, 2), color=YELLOW) → VGroup(dots)：log|z| + i(arg z + 2πk)
七、ExpStrip(left_plane, right_plane, xs=(-1, -0.5, 0, 0.5, 1), ys=(...))：e^z 把直線帶捲成平面（定義 1.40、定理 1.44）
    .src_h / .src_v（z 平面的水平線 y = c、垂直線 x = c，c 在 ys／xs 裡）、.dst_h / .dst_v（像：射線、圓）
    用法：self.play(*[ReplacementTransform(a.copy(), b) for a, b in zip(es.src_v, es.dst_v)])
八、RiemannSphere(view=None, plane_half=1.6)（預設 View3D(theta=−30, phi=68, scale=2.3, center=(0, −0.9))）：直徑 1、南極在原點、北極 N = (0, 0, 1) 的球＋複數平面（MN.stereo）
    .plane（格線）、.sphere（經緯線）、.north（點＋「N」）、.view（combkit 的 View3D）
    .proj_line(z, color) → VGroup(線 N→z、球上的點、平面上的點)；.plane_circle(r, color)、.cap_circle(r, color)（|z| = r 的圓與它在球上的緯線，高度 r²/(1+r²)）
九、DepGraph(scale=1.0)：16 章的相依圖（MN.DEPS），依最長路徑分層由左往右排；.nodes[n]、.edges[(a, b)]
    .chain_anim(chain, color) → 一串邊與節點變色的動畫；.color_nodes(ns, color) → 動畫
十、小東西：nonbook_tag()（「非書上」小框，放角落）、preview_tag(text)（「預告：…」小框）、tex(s, size, color)、check_mark(state)
"""
import math

import numpy as np
from manimlib import *

from combkit.draw.styles import MUTED_COLOR, mixed, zh
from combkit.draw.sym_draw import View3D

from combkit import real_complex as MN

SQRT2_COLOR = YELLOW
ONEI_COLOR = TEAL_B
YES_COLOR = "#7CE38B"
NO_COLOR = RED
NA_COLOR = GREY_B
BOUND_COLOR = ORANGE
GRID_COLOR = GREY_D
BG_COLOR = "#1C1C1E"           # custom_config.yml 的背景色（空心點、遮擋用）
STATE_COLOR = {"yes": YES_COLOR, "no": NO_COLOR, "na": NA_COLOR}


def tex(s, size=36, color=WHITE):
    return Tex(s, font_size=size).set_color(color)


def check_mark(state, size=30):
    s = {"yes": r"\checkmark", "no": r"\times", "na": r"-"}[state]
    return tex(s, size, STATE_COLOR[state])


def nonbook_tag(font_size=20):
    t = zh("非書上", font_size=font_size, color=GREY_A)
    box = SurroundingRectangle(t, buff=0.08, stroke_color=GREY_B, stroke_width=1.5)
    return VGroup(box, t)


def preview_tag(text, font_size=20):
    t = zh(text, font_size=font_size, color=GREY_A)
    box = SurroundingRectangle(t, buff=0.08, stroke_color=BLUE_C, stroke_width=1.5)
    return VGroup(box, t)


# =============================================================================
# 一、公理記分板
# =============================================================================
class AxiomBoard(VGroup):
    def __init__(self, rows=None, cell_w=0.56, cell_h=0.46, font_size=26, **kw):
        super().__init__(**kw)
        self.rows = list(rows or MN.STRUCTS)
        self.cell_w, self.cell_h, self.fs = cell_w, cell_h, font_size
        self.cells, self.row_label, self.marks = {}, {}, {}
        grid = VGroup()
        for i, s in enumerate(self.rows):
            for k in range(1, 11):
                gap = 0.12 * ((k > 5) + (k > 9))
                r = Rectangle(width=cell_w, height=cell_h).set_stroke(GRID_COLOR, 1.5)
                r.move_to(np.array([(k - 1) * cell_w + gap, -i * cell_h, 0]))
                self.cells[(s, k)] = r
                grid.add(r)
        self.grid = grid
        heads = VGroup()
        for k in range(1, 11):
            t = tex(str(k), font_size, GREY_A).next_to(self.cells[(self.rows[0], k)], UP, buff=0.1)
            heads.add(t)
        self.heads = heads
        groups = VGroup()
        for (a, b), name in (((1, 5), "體公理"), ((6, 9), "序公理"), ((10, 10), "完備")):
            left = self.cells[(self.rows[0], a)].get_left()
            right = self.cells[(self.rows[0], b)].get_right()
            y = heads.get_top()[1] + 0.12
            br = Line(np.array([left[0] + 0.04, y, 0]), np.array([right[0] - 0.04, y, 0])).set_stroke(GREY_B, 2)
            lab = zh(name, font_size=font_size - 6, color=GREY_A).next_to(br, UP, buff=0.06)
            groups.add(VGroup(br, lab))
        self.groups = groups
        labels = VGroup()
        for s in self.rows:
            t = tex(MN.STRUCT_TEX[s], font_size + 4).next_to(self.cells[(s, 1)], LEFT, buff=0.18)
            self.row_label[s] = t
            labels.add(t)
        self.labels = labels
        self.mark_group = VGroup()
        self.add(grid, heads, groups, labels, self.mark_group)
        self.center()

    def _make_mark(self, cell):
        state, _ = MN.BOARD[cell]
        m = check_mark(state, self.fs + 2)
        m.move_to(self.cells[cell].get_center())
        return m

    def mark_now(self, cells):
        for c in cells:
            if c not in self.marks:
                m = self._make_mark(c)
                self.marks[c] = m
                self.mark_group.add(m)
        return self

    def mark_anim(self, cells, lag_ratio=0.08):
        new = []
        for c in cells:
            if c in self.marks:
                continue
            m = self._make_mark(c)
            self.marks[c] = m
            new.append(m)
        self.mark_group.add(*new)
        return LaggedStart(*[FadeIn(m, scale=1.6) for m in new], lag_ratio=lag_ratio)

    def row_box(self, s, color=YELLOW):
        g = VGroup(self.row_label[s], *[self.cells[(s, k)] for k in range(1, 11)])
        return SurroundingRectangle(g, buff=0.06, stroke_color=color, stroke_width=3)

    def col_box(self, k, color=YELLOW):
        g = VGroup(self.heads[k - 1], *[self.cells[(s, k)] for s in self.rows])
        return SurroundingRectangle(g, buff=0.05, stroke_color=color, stroke_width=3)

    def reason(self, s, k, font_size=24):
        return zh(MN.BOARD[(s, k)][1], font_size=font_size, color=STATE_COLOR[MN.BOARD[(s, k)][0]])


# =============================================================================
# 二、數線
# =============================================================================
class RealLine(VGroup):
    def __init__(self, x_min, x_max, width=11.0, ticks=None, labels=None, font_size=24, color=GREY_A, **kw):
        super().__init__(**kw)
        self.x_min, self.x_max, self.width = float(x_min), float(x_max), float(width)
        self.line = Line(LEFT * width / 2, RIGHT * width / 2).set_stroke(color, 2.5)
        self.ticks, self.labels = VGroup(), VGroup()
        for t in (ticks or []):
            p = self.n2p(t)
            self.ticks.add(Line(p + 0.1 * DOWN, p + 0.1 * UP).set_stroke(color, 2))
        for t, s in (labels or {}).items():
            self.labels.add(tex(s, font_size, GREY_A).next_to(self.n2p(t), DOWN, buff=0.16))
        self.add(self.line, self.ticks, self.labels)

    def n2p(self, x):
        u = (float(x) - self.x_min) / (self.x_max - self.x_min)
        return self.line.get_start() + u * (self.line.get_end() - self.line.get_start())

    def dot(self, x, color=WHITE, radius=0.07):
        return Dot(self.n2p(x), radius=radius).set_fill(color, 1)

    def hollow(self, x, color=WHITE, radius=0.08):
        return Circle(radius=radius).move_to(self.n2p(x)).set_stroke(color, 2.5).set_fill(BG_COLOR, 1)

    def interval(self, a, b, left_closed=True, right_closed=True, color=YELLOW, width=7):
        seg = Line(self.n2p(a), self.n2p(b)).set_stroke(color, width)
        ends = VGroup(self.dot(a, color, 0.09) if left_closed else self.hollow(a, color),
                      self.dot(b, color, 0.09) if right_closed else self.hollow(b, color))
        return VGroup(seg, ends)

    def marker(self, x, label_tex, color=BOUND_COLOR, up=True, size=30, length=0.55):
        p = self.n2p(x)
        d = UP if up else DOWN
        arr = Arrow(p + d * (length + 0.12), p + d * 0.08, buff=0).set_color(color)
        lab = tex(label_tex, size, color).next_to(arr, d, buff=0.08)
        return VGroup(arr, lab)


def real_line(x_min, x_max, width=11.0, ticks=None, labels=None, font_size=24):
    return RealLine(x_min, x_max, width, ticks, labels, font_size)


# =============================================================================
# 三、數線放大鏡
# =============================================================================
def _dec(r, k):
    """Fraction r 寫成 k 位小數的 LaTeX。"""
    s = f"{float(r):.{max(k, 1)}f}" if k else f"{int(r)}"
    return s


class ZoomLadder(VGroup):
    def __init__(self, x=("sqrt", 2), n=4, width=10.5, top=2.3, gap=1.15, font_size=22, color=SQRT2_COLOR, **kw):
        super().__init__(**kw)
        nest = MN.nested(x, n)
        self.levels, self.highlights, self.connectors, self.digit_labels = [], [], [], []
        for k in range(n):
            lo, hi = nest[k]
            y = top - k * gap
            line = Line(np.array([-width / 2, y, 0]), np.array([width / 2, y, 0])).set_stroke(GREY_A, 2.5)
            ticks, dl = VGroup(), VGroup()
            for j in range(11):
                p = line.point_from_proportion(j / 10)
                ticks.add(Line(p + 0.09 * DOWN, p + 0.09 * UP).set_stroke(GREY_A, 2))
                if j < 10:
                    q = line.point_from_proportion((j + 0.5) / 10)
                    dl.add(tex(str(j), font_size - 4, GREY_B).move_to(q + 0.24 * DOWN))
            ends = VGroup(tex(_dec(lo, k), font_size, WHITE).next_to(line.get_start(), LEFT, buff=0.15),
                          tex(_dec(hi, k), font_size, WHITE).next_to(line.get_end(), RIGHT, buff=0.15))
            lev = VGroup(line, ticks, ends)
            d = MN.digits(x, k + 1)[k + 1]
            a = line.point_from_proportion(d / 10)
            b = line.point_from_proportion((d + 1) / 10)
            hl = Line(a, b).set_stroke(color, 8)
            self.levels.append(lev)
            self.digit_labels.append(dl)
            self.highlights.append(hl)
            self.add(lev, dl, hl)
        for k in range(n - 1):
            a, b = self.highlights[k].get_start(), self.highlights[k].get_end()
            nl = self.levels[k + 1][0]
            c = VGroup(DashedLine(a, nl.get_start()).set_stroke(color, 1.5, 0.7),
                       DashedLine(b, nl.get_end()).set_stroke(color, 1.5, 0.7))
            self.connectors.append(c)
            self.add(c)


# =============================================================================
# 四、歐幾里得矩形
# =============================================================================
SQUARE_COLORS = [BLUE_C, TEAL_C, GREEN_C, YELLOW_C, GOLD_C, ORANGE, RED_C, PURPLE_C]


class EuclidRect(VGroup):
    def __init__(self, a, b, unit=0.1, font_size=26, **kw):
        super().__init__(**kw)
        self.outline = Rectangle(width=a * unit, height=b * unit).set_stroke(WHITE, 3)
        origin = self.outline.get_corner(DL)
        self.squares, self.side_labels = VGroup(), VGroup()
        prev, ci = None, -1
        for x, y, s in MN.euclid_rect(a, b):
            ci = ci + 1 if s != prev else ci
            prev = s
            sq = Square(side_length=s * unit).set_stroke(WHITE, 2).set_fill(SQUARE_COLORS[ci % len(SQUARE_COLORS)], 0.55)
            sq.move_to(origin + np.array([(x + s / 2) * unit, (y + s / 2) * unit, 0]))
            self.squares.add(sq)
            if s * unit >= 0.45:
                self.side_labels.add(tex(str(s), font_size, WHITE).move_to(sq))
            else:
                self.side_labels.add(VectorizedPoint(sq.get_center()))
        self.add(self.outline, self.squares, self.side_labels)


# =============================================================================
# 五、Cauchy–Schwarz 的拋物線
# =============================================================================
def cs_parabola(A, B, C, x_range=(-4, 1, 1), y_range=(0, 80, 20), width=5.0, height=3.2, color=YELLOW):
    axes = Axes(x_range=x_range, y_range=y_range, width=width, height=height,
                axis_config=dict(stroke_color=GREY_A, include_tip=False))
    graph = axes.get_graph(lambda x: A * x * x + 2 * B * x + C, x_range=(x_range[0], x_range[1])).set_stroke(color, 4)
    xm = -B / A
    ym = C - B * B / A
    dot = Dot(axes.c2p(xm, ym), radius=0.08).set_fill(RED, 1)
    g = VGroup(axes, graph, dot)
    g.axes, g.graph, g.min_dot = axes, graph, dot
    return g


# =============================================================================
# 六、複數平面
# =============================================================================
def cplane(x_range=(-3, 3, 1), y_range=(-2, 2, 1), unit=1.0, labels=True, font_size=22):
    p = ComplexPlane(x_range=x_range, y_range=y_range, width=(x_range[1] - x_range[0]) * unit,
                     height=(y_range[1] - y_range[0]) * unit,
                     background_line_style=dict(stroke_color=BLUE_E, stroke_width=1.5, stroke_opacity=0.6),
                     faded_line_ratio=1)
    if labels:
        p.add_coordinate_labels(font_size=font_size)
    return p


def cvec(plane, z, color=ONEI_COLOR, label_tex=None, direction=UR, size=30):
    o, q = plane.n2p(0), plane.n2p(complex(z))
    arr = Arrow(o, q, buff=0).set_color(color)
    dot = Dot(q, radius=0.06).set_fill(color, 1)
    g = VGroup(arr, dot)
    if label_tex:
        g.add(tex(label_tex, size, color).next_to(q, direction, buff=0.08))
    return g


def angle_arc(plane, z, radius=0.5, color=YELLOW, start=0.0):
    a = MN.arg(z)
    return Arc(start_angle=start, angle=a - start, radius=radius, arc_center=plane.n2p(0)).set_stroke(color, 3)


def roots_circle(plane, z, n, color=TEAL):
    rs = MN.roots(z, n)
    R = abs(rs[0])
    circ = Circle(radius=R * plane.get_unit_size()).move_to(plane.n2p(0)).set_stroke(GREY_B, 2)
    dots = VGroup(*[Dot(plane.n2p(w), radius=0.08).set_fill(color, 1) for w in rs])
    poly = Polygon(*[plane.n2p(w) for w in rs]).set_stroke(color, 2, 0.6) if n >= 3 else VGroup()
    g = VGroup(circ, poly, dots)
    g.circle, g.polygon, g.dots, g.values = circ, poly, dots, rs
    return g


def log_ladder(plane, z, ks=(-2, -1, 0, 1, 2), color=YELLOW):
    L = MN.Log(z)
    dots = VGroup(*[Dot(plane.n2p(complex(L.real, L.imag + 2 * PI * k)), radius=0.08).set_fill(color if k == 0 else GREY_A, 1)
                    for k in ks])
    dots.values = [complex(L.real, L.imag + 2 * PI * k) for k in ks]
    return dots


# =============================================================================
# 七、e^z 捲帶子
# =============================================================================
def _curve(points, color, width=3):
    m = VMobject()
    m.set_points_smoothly([np.array(p) for p in points])
    return m.set_stroke(color, width)


class ExpStrip(VGroup):
    def __init__(self, left_plane, right_plane, xs=(-1.0, -0.5, 0.0, 0.5, 1.0),
                 ys=tuple(PI * t / 4 for t in range(-3, 5)), x_span=(-1.0, 1.0), samples=60, **kw):
        super().__init__(**kw)
        self.src_h, self.src_v, self.dst_h, self.dst_v = VGroup(), VGroup(), VGroup(), VGroup()
        cols = color_gradient([BLUE_C, YELLOW, RED_C], len(ys))
        for c, col in zip(ys, cols):
            pts = [complex(x, c) for x in np.linspace(x_span[0], x_span[1], samples)]
            self.src_h.add(_curve([left_plane.n2p(z) for z in pts], col))
            self.dst_h.add(_curve([right_plane.n2p(MN.cexp(z)) for z in pts], col))
        for c in xs:
            pts = [complex(c, y) for y in np.linspace(-PI, PI, samples * 2)]
            self.src_v.add(_curve([left_plane.n2p(z) for z in pts], GREY_A, 2))
            self.dst_v.add(_curve([right_plane.n2p(MN.cexp(z)) for z in pts], GREY_A, 2))
        self.add(self.src_h, self.src_v, self.dst_h, self.dst_v)


# =============================================================================
# 八、Riemann 球
# =============================================================================
_C = np.array([0.0, 0.0, 0.5])


def _poly3(view, pts, color, width, back_op, sphere=True):
    """3D 折線；在球面上的點以「對球心的法向量朝觀眾」決定前後（後面淡）。"""
    out, cur, side = VGroup(), [], None
    for v in pts:
        s = (view.depth(np.asarray(v) - _C) >= 0) if sphere else True
        if side is None or s == side:
            cur.append(v)
        else:
            cur.append(v)
            out.add(VMobject().set_points_as_corners([view.project(q) for q in cur]).set_stroke(color, width, 1.0 if side else back_op))
            cur = [v]
        side = s
    if len(cur) > 1:
        out.add(VMobject().set_points_as_corners([view.project(q) for q in cur]).set_stroke(color, width, 1.0 if side else back_op))
    return out


class RiemannSphere(VGroup):
    def __init__(self, view=None, plane_half=1.6, n_grid=9, lat_heights=(0.15, 0.5, 0.85), n_lon=6, **kw):
        super().__init__(**kw)
        self.view = view or View3D(theta=-30, phi=68, scale=2.3, center=np.array([0.0, -0.9, 0.0]))
        v = self.view
        self.plane = VGroup()
        for t in np.linspace(-plane_half, plane_half, n_grid):
            self.plane.add(Line(v.project([t, -plane_half, 0]), v.project([t, plane_half, 0])).set_stroke(BLUE_E, 1.5, 0.8))
            self.plane.add(Line(v.project([-plane_half, t, 0]), v.project([plane_half, t, 0])).set_stroke(BLUE_E, 1.5, 0.8))
        s = np.linspace(0, TAU, 97)
        self.sphere = VGroup()
        for h in lat_heights:
            r = math.sqrt(max(h * (1 - h), 0))
            self.sphere.add(_poly3(v, [[r * math.cos(a), r * math.sin(a), h] for a in s], GREY_B, 1.5, 0.25))
        for u in np.linspace(0, PI, n_lon, endpoint=False):
            pts = [[0.5 * math.sin(t) * math.cos(u), 0.5 * math.sin(t) * math.sin(u), 0.5 - 0.5 * math.cos(t)] for t in s]
            self.sphere.add(_poly3(v, pts, GREY_B, 1.5, 0.25))
        outline = [_C + 0.5 * (math.cos(a) * self._screen_x() + math.sin(a) * self._screen_y()) for a in s]
        self.sphere.add(VMobject().set_points_as_corners([v.project(q) for q in outline]).set_stroke(GREY_A, 2))
        npole = v.project([0, 0, 1])
        self.north = VGroup(Dot(npole, radius=0.07).set_fill(WHITE, 1), tex("N", 28).next_to(npole, UR, buff=0.05))
        self.add(self.plane, self.sphere, self.north)

    def _screen_x(self):
        M = self.view.matrix()
        return M.T @ np.array([1.0, 0, 0])

    def _screen_y(self):
        M = self.view.matrix()
        return M.T @ np.array([0, 1.0, 0])

    def p3(self, z):
        return self.view.project([complex(z).real, complex(z).imag, 0.0])

    def proj_line(self, z, color=YELLOW):
        P = MN.stereo(z)
        v = self.view
        line = DashedLine(v.project([0, 0, 1]), self.p3(z)).set_stroke(color, 2)
        on_s = Dot(v.project(P), radius=0.07).set_fill(color, 1)
        on_p = Dot(self.p3(z), radius=0.07).set_fill(color, 1)
        return VGroup(line, on_s, on_p)

    def plane_circle(self, r, color=ORANGE):
        s = np.linspace(0, TAU, 97)
        return VMobject().set_points_as_corners([self.p3(r * complex(math.cos(a), math.sin(a))) for a in s]).set_stroke(color, 3)

    def cap_circle(self, r, color=ORANGE):
        h = float(MN.cap_height(float(r)))
        rr = math.sqrt(h * (1 - h))
        s = np.linspace(0, TAU, 97)
        return _poly3(self.view, [[rr * math.cos(a), rr * math.sin(a), h] for a in s], color, 3, 0.35)


# =============================================================================
# 九、章節相依圖
# =============================================================================
class DepGraph(VGroup):
    def __init__(self, x_span=11.5, y_gap=1.05, radius=0.3, font_size=28, **kw):
        super().__init__(**kw)
        depth = {}
        for n in range(1, 17):
            depth[n] = 0 if not MN.prerequisites(n) else 1 + max(depth[a] for a, b in MN.DEPS if b == n)
        cols = {}
        for n in range(1, 17):
            cols.setdefault(depth[n], []).append(n)
        D = max(cols)
        self.nodes, self.edges = {}, {}
        for d, ns in cols.items():
            for i, n in enumerate(sorted(ns)):
                x = -x_span / 2 + x_span * d / D
                y = (len(ns) - 1) / 2 * y_gap - i * y_gap
                c = Circle(radius=radius).set_stroke(GREY_A, 2.5).set_fill(BLACK, 1).move_to([x, y, 0])
                t = tex(str(n), font_size).move_to(c)
                self.nodes[n] = VGroup(c, t)
        self.edge_group = VGroup()
        for a, b in MN.DEPS:
            arr = Arrow(self.nodes[a].get_center(), self.nodes[b].get_center(), buff=radius + 0.02,
                        stroke_width=3, max_tip_length_to_length_ratio=0.18).set_color(GREY_B)
            self.edges[(a, b)] = arr
            self.edge_group.add(arr)
        self.node_group = VGroup(*[self.nodes[n] for n in range(1, 17)])
        self.add(self.edge_group, self.node_group)

    def color_nodes(self, ns, color):
        return AnimationGroup(*[self.nodes[n][0].animate.set_stroke(color, 4).set_fill(color, 0.25) for n in ns])

    def chain_anim(self, chain, color=YELLOW):
        anims = [self.nodes[chain[0]][0].animate.set_stroke(color, 4)]
        for a, b in zip(chain, chain[1:]):
            anims.append(self.edges[(a, b)].animate.set_color(color))
            anims.append(self.nodes[b][0].animate.set_stroke(color, 4))
        return Succession(*anims, lag_ratio=1.0)
