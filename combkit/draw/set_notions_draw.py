"""
set_notions_draw.py（由 apostol_ma 的 codes\\utils\\ma_sets_draw.py 同步）—— Apostol 第 2 章的畫圖元件（ManimGL 1.7.2；場景記作 SD：from combkit.draw import set_notions_draw as SD）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。數字一律從 utils\\ma_sets.py（MS）來；
數線、複數平面、小框用 utils\\ma_draw.py（MD）的 real_line、cplane、nonbook_tag、preview_tag、check_mark、tex。）
畫面範圍約 x ±6.8、y ±3.6；字幕在底部（y ≈ −3.45），標題在左上。所有元件都是普通的 VGroup，可以 .scale()、.move_to()。

顏色：SQ_COLOR（平方 x²，黃）、POW2_COLOR（2 的冪，青）、STATE_COLOR["fin"/"cnt"/"unc"]（有限藍、可數綠、不可數紅）、
      YES_COLOR／NO_COLOR（綠／紅）、REGION_COLOR（Venn 圖塗色，藍）、BOX_COLOR（集合的盒子，灰）

一、set_box(spec, font_size=32, color=BOX_COLOR) → VGroup：集合畫成盒子。spec 是 list；裡面的 list 會畫成盒子裡的盒子；空 list 是空盒子。
    例：set_box(MS.kur_parts(3, 4)) 畫 {{3},{3,4}}；屬性 .box（外框）、.items（裡面的東西，依序）
二、DefLadder(font_size=24)：定義階梯（MS.DEF_LADDER 的 10 格，固定的格位，由上往下）
    .place(corner=UL, scale=0.6, buff=0.4)：先決定位置（整架 10 格放得下的位置）；之後 .scale()/.shift() 也可以，新加的格子會跟著
    .show_now(keys)：直接放上；.add_anim(keys) → 動畫（一格一格滑進來）；.rung[key]（已放上的格子）；.box(key, color) → 圍住一格的框
    用法：lad = SD.DefLadder().place(UL, 0.6); lad.show_now(MS.LADDER_STAGES["A201"]); self.add(lad); self.play(lad.add_anim(MS.LADDER_STAGES["A202"]))
三、CountBoard(font_size=22)：可數性記分板（MS.COUNT_BOARD 的 13 列；欄：集合、狀態、怎麼排）
    .mark_now(keys)、.mark_anim(keys, lag_ratio=0.15) → 動畫；.row_box(key, color)；.rows_obj[key]（該列的名稱、狀態、排法）
    格線與表頭一開始就在；名稱、狀態（有限／可數／不可數，彩色）、排法在 mark 時才出現。
四、ArrowMap(left, right, pairs, font_size=30, gap=3.0, left_label=None, right_label=None)：兩團點加箭頭（左 → 右）
    .ldot[x]、.rdot[y]（點）、.arrows[(x, y)]（箭頭）；.add_arrow(x, y, color) → 新箭頭（自己 GrowArrow）；
    .color_bad()：同一個左邊點射出兩支 → 紅（不是函數）；同一個右邊點被射到兩次 → 橘（不是一對一）
五、RelationPlot(kind, size=2.4, font_size=24)：圖 2.1 的小圖；kind = "hyper"（xy=1）、"circle"、"disk"、"half"（x<y，含虛線 y=x）
    .axes、.shape、.label（下方的式子）；vline(plot, x, color) → 垂直線；vline_hits(plot, x, color) → 交點（圓點）或塗粗的線段
六、MirrorPlot(func, x_range, lim=3.0, size=3.6, color=SQ_COLOR)：函數圖形與它對 y=x 的鏡射（正方形座標，兩軸同尺度）
    .axes、.graph、.diag（虛線 y=x）；.mirror_mob() → 鏡射（虛線，依目前位置現算）；.flip(mob) → Rotate 動畫（繞 y=x 翻 180°，看起來就是鏡射）
    用法（先擺好位置再做）：c = mp.graph.copy(); self.add(c); self.play(mp.flip(c)); self.play(FadeOut(c), ShowCreation(mp.mirror_mob()))
七、sector_pair(alpha, radius=1.2)（左邊半徑 r、右邊 r²；平面 ±2，每單位 0.8） → VGroup(left, arrow, right)：圖 2.2 的 z ↦ z²；.left/.right（cplane）、.s_left/.s_right（扇形）
    sector(plane, a0, a1, r, color, opacity=0.45)：扇形（多邊形近似）
八、Venn2(labels=("A","B"))、Venn3(labels=("A","B","C"))：Venn 圖（布林運算切塊）
    .outlines（圓與外框）、.labels；.region(bits, color=REGION_COLOR, opacity=0.6) → 一塊（bits 是 0/1 的 tuple：Venn2 兩個、Venn3 三個；全 0 = 圓外面）
    .fill(bits_list, color) → VGroup；塗色後 self.bring_to_front(v.outlines, v.labels) 讓線在上面
九、CheckTable(row_tex, col_zh, states, cell_w=1.3, cell_h=0.5, font_size=26)：打勾表（習題 2.2）
    states[(i, j)] = True/False；.cells[(i, j)]；.mark_col_anim(j) → 動畫；.mark_now(cols)；.row_box(i, color)
十、PairGrid(n=5, mode="dots", unit=0.9, font_size=20)：ℤ⁺×ℤ⁺ 的格點（m 橫、n 直，(1,1) 在左下）
    mode："dots"（只有點）、"f23"（標 2^m 3^n）、"snake"（標蛇形號）、"frac"（標 m/n）
    .dot[(m, n)]、.label[(m, n)]；snake_order(k, skip_unreduced=False) → 前 k 個格點；.snake_path(k, skip_unreduced=False, color) → 折線
    .grey_unreduced() → 動畫（沒約分的 m/n 變灰）
十一、DigitTable(rows, names, names_tex=True, font_size=28, cell=0.42, prefix="0.")：數字表（對角線論證）
    .digit[(i, j)]（第 i 列第 j 位，都從 0 起算）；.diag_box(i, color) → 框；.y_row(digits, label="y") → 下面一列（回傳的 group 與表本身都有 .ydigit[j]；與上面同欄對齊）
"""
import math

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

from combkit.draw import real_complex_draw as MD
from combkit import set_notions as MS

SQ_COLOR = YELLOW
POW2_COLOR = TEAL_B
YES_COLOR = MD.YES_COLOR
NO_COLOR = MD.NO_COLOR
STATE_COLOR = {"fin": BLUE_B, "cnt": MD.YES_COLOR, "unc": RED}
STATE_ZH = {"fin": "有限", "cnt": "可數", "unc": "不可數"}
REGION_COLOR = BLUE_D
BOX_COLOR = GREY_B
GRID_COLOR = GREY_D
tex = MD.tex


# =============================================================================
# 一、集合的盒子
# =============================================================================
def set_box(spec, font_size=32, color=BOX_COLOR, depth=0):
    items = VGroup()
    for e in spec:
        if isinstance(e, (list, tuple)):
            items.add(set_box(list(e), font_size, color, depth + 1))
        else:
            items.add(tex(str(e), font_size))
    if len(items):
        items.arrange(RIGHT, buff=0.22)
        box = RoundedRectangle(width=items.get_width() + 0.36, height=items.get_height() + 0.32, corner_radius=0.12)
        box.move_to(items)
    else:
        box = RoundedRectangle(width=0.6, height=0.5, corner_radius=0.12)
    box.set_stroke(interpolate_color(WHITE, color, min(1.0, 0.45 + 0.25 * depth)), 2.5)
    g = VGroup(box, items)
    g.box, g.items = box, items
    return g


# =============================================================================
# 二、定義階梯
# =============================================================================
class DefLadder(VGroup):
    H, GAP, NAME_W = 0.52, 0.08, 1.55

    def __init__(self, font_size=24, **kw):
        super().__init__(**kw)
        self.fs = font_size
        self.keys = [k for k, _, _ in MS.DEF_LADDER]
        self.spec = {k: (name, parts) for k, name, parts in MS.DEF_LADDER}
        self.rung = {}
        protos = [self._make(k) for k in self.keys]
        self.W = max(p.get_width() for p in protos)
        self._ref = Line(ORIGIN, RIGHT).set_stroke(opacity=0)       # 起點 = 第 1 格的左上角；長度 = 目前的縮放倍數
        self.add(self._ref)

    def _make(self, key):
        name, parts = self.spec[key]
        nm = zh(name, font_size=self.fs, color=YELLOW_A)
        df = mixed(*parts, font_size=self.fs - 2, color=GREY_A)
        df.next_to(nm.get_left() + self.NAME_W * RIGHT, RIGHT, buff=0)
        df.match_y(nm)
        return VGroup(nm, df)

    def full_size(self):
        return np.array([self.W + 0.3, len(self.keys) * (self.H + self.GAP) - self.GAP, 0])

    def place(self, corner=UL, scale=0.6, buff=0.4):
        s = scale / self._ref.get_length()
        self.scale(s, about_point=self._ref.get_start())
        size = self.full_size() * scale
        cx = (FRAME_WIDTH / 2 - buff - size[0] / 2) * np.sign(corner[0])
        cy = (FRAME_HEIGHT / 2 - buff - size[1] / 2) * np.sign(corner[1])
        if corner[1] > 0:
            cy -= 0.55                                                # 留給標題
        top_left = np.array([cx - size[0] / 2, cy + size[1] / 2, 0])
        self.shift(top_left - self._ref.get_start())
        return self

    def _rung_mob(self, key):
        f = self._ref.get_length()
        i = self.keys.index(key)
        row = self._make(key)
        frame = RoundedRectangle(width=self.W + 0.3, height=self.H, corner_radius=0.1).set_stroke(GREY_B, 1.5)
        frame.move_to(row.get_left() + RIGHT * (self.W + 0.3) / 2 - RIGHT * 0.15)
        g = VGroup(frame, row)
        g.scale(f)
        tl = self._ref.get_start() + DOWN * i * (self.H + self.GAP) * f
        g.shift(tl - g[0].get_corner(UL))
        return g

    def show_now(self, keys):
        for k in keys:
            if k not in self.rung:
                self.rung[k] = self._rung_mob(k)
                self.add(self.rung[k])
        return self

    def add_anim(self, keys, lag_ratio=0.35):
        new = []
        for k in keys:
            if k not in self.rung:
                self.rung[k] = self._rung_mob(k)
                new.append(self.rung[k])
        self.add(*new)
        return LaggedStart(*[FadeIn(m, shift=0.25 * RIGHT) for m in new], lag_ratio=lag_ratio)

    def box(self, key, color=YELLOW):
        return SurroundingRectangle(self.rung[key], buff=0.04, stroke_color=color, stroke_width=3)


# =============================================================================
# 三、可數性記分板
# =============================================================================
class CountBoard(VGroup):
    COLS = (3.1, 1.25, 4.6)
    ROW_H = 0.4

    def __init__(self, font_size=22, **kw):
        super().__init__(**kw)
        self.fs = font_size
        self.keys = [r[0] for r in MS.COUNT_BOARD]
        self.spec = {r[0]: r for r in MS.COUNT_BOARD}
        W = sum(self.COLS)
        n = len(self.keys)
        grid = VGroup()
        top = 0.0
        for i in range(n + 2):
            y = top - i * self.ROW_H
            grid.add(Line(np.array([0, y, 0]), np.array([W, y, 0])).set_stroke(GRID_COLOR, 1.2 if 0 < i < n + 1 else 2))
        x = 0.0
        for w in (0,) + self.COLS:
            x += w
            grid.add(Line(np.array([x, top, 0]), np.array([x, top - (n + 1) * self.ROW_H, 0])).set_stroke(GRID_COLOR, 1.2))
        self.grid = grid
        heads = VGroup()
        x = 0.0
        for w, h in zip(self.COLS, ("集合", "狀態", "怎麼排成一列")):
            heads.add(zh(h, font_size=font_size, color=GREY_A).move_to(np.array([x + w / 2, top - self.ROW_H / 2, 0])))
            x += w
        self.heads = heads
        self.marks = VGroup()
        self.rows_obj = {}
        self.add(grid, heads, self.marks)
        self.center()

    def _cell_center(self, i, j):
        g0 = self.grid[0]
        x0, y0 = g0.get_start()[0], g0.get_start()[1]
        x = x0 + sum(self.COLS[:j]) + self.COLS[j] / 2
        y = y0 - (i + 1.5) * self.ROW_H * self._scale()
        return np.array([x0 + (x - x0) * self._scale(), y, 0])

    def _scale(self):
        return self.grid[0].get_length() / sum(self.COLS)

    def _make_row(self, key):
        i = self.keys.index(key)
        _, name, state, how = self.spec[key]
        s = self._scale()
        fs = self.fs
        a = mixed(*name, font_size=fs).scale(s)
        b = zh(STATE_ZH[state], font_size=fs, color=STATE_COLOR[state]).scale(s)
        c = mixed(*how, font_size=fs - 2, color=GREY_A).scale(s)
        for mob, j in ((a, 0), (b, 1), (c, 2)):
            maxw = self.COLS[j] * s - 0.12 * s
            if mob.get_width() > maxw:
                mob.set_width(maxw)
            mob.move_to(self._cell_center(i, j))
        return VGroup(a, b, c)

    def mark_now(self, keys):
        for k in keys:
            if k not in self.rows_obj:
                self.rows_obj[k] = self._make_row(k)
                self.marks.add(self.rows_obj[k])
        return self

    def mark_anim(self, keys, lag_ratio=0.15):
        new = []
        for k in keys:
            if k not in self.rows_obj:
                self.rows_obj[k] = self._make_row(k)
                new.append(self.rows_obj[k])
        self.marks.add(*new)
        return LaggedStart(*[FadeIn(m, shift=0.15 * RIGHT) for m in new], lag_ratio=lag_ratio)

    def row_box(self, key, color=YELLOW):
        i = self.keys.index(key)
        s = self._scale()
        W = sum(self.COLS) * s
        c = self._cell_center(i, 0)
        left = self.grid[0].get_start()[0]
        return Rectangle(width=W, height=self.ROW_H * s).move_to(np.array([left + W / 2, c[1], 0])).set_stroke(color, 3)


# =============================================================================
# 四、箭頭圖
# =============================================================================
class ArrowMap(VGroup):
    def __init__(self, left, right, pairs, font_size=30, gap=3.0, left_label=None, right_label=None, color=WHITE, **kw):
        super().__init__(**kw)
        self.ldot, self.rdot, self.arrows = {}, {}, {}
        self.fs = font_size

        def column(items, x):
            col = VGroup()
            for it in items:
                d = Dot(radius=0.07).set_fill(color, 1)
                lab = tex(str(it), font_size)
                col.add(VGroup(d, lab).arrange(RIGHT if x > 0 else LEFT, buff=0.14))
            col.arrange(DOWN, buff=0.38, aligned_edge=LEFT if x > 0 else RIGHT)
            col.move_to(np.array([x, 0, 0]))
            return col

        lc = column(list(left), -gap / 2)
        rc = column(list(right), gap / 2)
        for it, g in zip(left, lc):
            self.ldot[it] = g[0]
        for it, g in zip(right, rc):
            self.rdot[it] = g[0]
        h = max(lc.get_height(), rc.get_height()) + 0.6
        self.lblob = Ellipse(width=lc.get_width() + 0.8, height=h).move_to(lc).set_stroke(GREY_B, 2)
        self.rblob = Ellipse(width=rc.get_width() + 0.8, height=h).move_to(rc).set_stroke(GREY_B, 2)
        self.lcol, self.rcol = lc, rc
        self.arrow_group = VGroup()
        self.add(self.lblob, self.rblob, lc, rc, self.arrow_group)
        if left_label:
            self.add(tex(left_label, font_size).next_to(self.lblob, UP, buff=0.12))
        if right_label:
            self.add(tex(right_label, font_size).next_to(self.rblob, UP, buff=0.12))
        for x, y in pairs:
            a = self._arrow(x, y, color)
            self.arrows[(x, y)] = a
            self.arrow_group.add(a)

    def _arrow(self, x, y, color):
        return Arrow(self.ldot[x].get_center(), self.rdot[y].get_center(), buff=0.12).set_color(color)

    def add_arrow(self, x, y, color=NO_COLOR):
        a = self._arrow(x, y, color)
        self.arrows[(x, y)] = a
        self.arrow_group.add(a)
        return a

    def color_bad(self):
        from collections import Counter
        lc = Counter(x for x, _ in self.arrows)
        rc = Counter(y for _, y in self.arrows)
        for (x, y), a in self.arrows.items():
            if lc[x] > 1:
                a.set_color(NO_COLOR)
            elif rc[y] > 1:
                a.set_color(ORANGE)
        return self


# =============================================================================
# 五、圖 2.1 的小圖
# =============================================================================
class RelationPlot(VGroup):
    LIM = 2.0

    def __init__(self, kind, size=2.4, font_size=24, color=BLUE_C, **kw):
        super().__init__(**kw)
        L = self.LIM
        self.kind = kind
        ax = Axes(x_range=(-L, L, 1), y_range=(-L, L, 1), width=size, height=size,
                  axis_config=dict(color=GREY_B, stroke_width=1.5, include_tip=False))
        self.axes = ax
        if kind == "hyper":
            b1 = ax.get_graph(lambda x: 1 / x, x_range=(1 / L, L, 0.01)).set_stroke(color, 3)
            b2 = ax.get_graph(lambda x: 1 / x, x_range=(-L, -1 / L, 0.01)).set_stroke(color, 3)
            shape = VGroup(b1, b2)
        elif kind in ("circle", "disk"):
            r = ax.x_axis.get_unit_size()
            shape = Circle(radius=r).move_to(ax.c2p(0, 0)).set_stroke(color, 3)
            if kind == "disk":
                shape.set_fill(color, 0.55)
        elif kind == "half":
            poly = Polygon(ax.c2p(-L, -L), ax.c2p(L, L), ax.c2p(-L, L)).set_stroke(width=0).set_fill(color, 0.55)
            edge = DashedLine(ax.c2p(-L, -L), ax.c2p(L, L)).set_stroke(color, 2)
            shape = VGroup(poly, edge)
        else:
            raise KeyError(kind)
        self.shape = shape
        info = next(d for d in MS.FIG21 if d["key"] == kind)
        self.label = tex(info["tex"], font_size).next_to(ax, DOWN, buff=0.12)
        self.add(shape, ax, self.label)


def vline(plot, x, color=YELLOW):
    L = plot.LIM
    return Line(plot.axes.c2p(x, -L), plot.axes.c2p(x, L)).set_stroke(color, 2.5)


def vline_hits(plot, x, color=YELLOW):
    ax, k = plot.axes, plot.kind
    L = plot.LIM
    if k == "hyper":
        return VGroup(*([Dot(ax.c2p(x, 1 / x), radius=0.07).set_fill(color, 1)] if x != 0 and abs(1 / x) <= L else []))
    if k == "circle":
        if abs(x) > 1:
            return VGroup()
        y = math.sqrt(1 - x * x)
        return VGroup(*[Dot(ax.c2p(x, s * y), radius=0.07).set_fill(color, 1) for s in ((1, -1) if y > 0 else (1,))])
    if k == "disk":
        if abs(x) > 1:
            return VGroup()
        y = math.sqrt(1 - x * x)
        return VGroup(Line(ax.c2p(x, -y), ax.c2p(x, y)).set_stroke(color, 7))
    if k == "half":
        return VGroup(Line(ax.c2p(x, max(x, -L)), ax.c2p(x, L)).set_stroke(color, 7))
    raise KeyError(k)


# =============================================================================
# 六、鏡射
# =============================================================================
class MirrorPlot(VGroup):
    def __init__(self, func, x_range, lim=3.0, size=3.6, color=SQ_COLOR, mirror_color=GREY_A, **kw):
        super().__init__(**kw)
        ax = Axes(x_range=(-lim, lim, 1), y_range=(-lim, lim, 1), width=size, height=size,
                  axis_config=dict(color=GREY_B, stroke_width=1.5, include_tip=False))
        self.axes = ax
        self.graph = ax.get_graph(func, x_range=(x_range[0], x_range[1], 0.01)).set_stroke(color, 3.5)
        self.diag = DashedLine(ax.c2p(-lim, -lim), ax.c2p(lim, lim)).set_stroke(GREY_B, 1.5)
        self.mirror_color = mirror_color
        self.add(ax, self.diag, self.graph)

    def _axis(self):
        o = self.axes.c2p(0, 0)
        return normalize(self.axes.c2p(1, 1) - o), o

    def mirror_mob(self, num_dashes=60):
        """鏡射（虛線），依目前的位置現算；移動或縮放 MirrorPlot 之後再呼叫。"""
        d, o = self._axis()
        m = self.graph.copy().rotate(PI, axis=d, about_point=o)
        return DashedVMobject(m, num_dashes=num_dashes).set_stroke(self.mirror_color, 3)

    def flip(self, mob, run_time=2.0):
        d, o = self._axis()
        return Rotate(mob, PI, axis=d, about_point=o, run_time=run_time)


# =============================================================================
# 七、z ↦ z² 的扇形
# =============================================================================
def sector(plane, a0, a1, r, color=SQ_COLOR, opacity=0.45, n=60):
    pts = [plane.n2p(0)] + [plane.n2p(complex(r * math.cos(t), r * math.sin(t))) for t in np.linspace(a0, a1, n)]
    return Polygon(*pts).set_stroke(color, 2).set_fill(color, opacity)


def sector_pair(alpha, radius=1.2, color=SQ_COLOR):
    left = MD.cplane((-2, 2, 1), (-2, 2, 1), unit=0.8, labels=False)
    right = MD.cplane((-2, 2, 1), (-2, 2, 1), unit=0.8, labels=False)
    left.shift(3.2 * LEFT)
    right.shift(3.2 * RIGHT)
    sl = sector(left, 0, alpha, radius, color)
    sr = sector(right, 0, MS.sector_image(alpha), radius * radius, color)
    arrow = Arrow(1.1 * LEFT, 1.1 * RIGHT, buff=0).set_color(GREY_A)
    lab = tex(r"F(z)=z^2", 30).next_to(arrow, UP, buff=0.12)
    g = VGroup(VGroup(left, sl), VGroup(arrow, lab), VGroup(right, sr))
    g.left, g.right, g.s_left, g.s_right, g.arrow = left, right, sl, sr, VGroup(arrow, lab)
    return g


# =============================================================================
# 八、Venn 圖
# =============================================================================
class _Venn(VGroup):
    def _finish(self, circles, labels, label_dirs, pad=0.45):
        self.circles = VGroup(*circles)
        frame = SurroundingRectangle(self.circles, buff=pad).set_stroke(GREY_B, 1.5)
        self.frame = frame
        self.outlines = VGroup(self.circles, frame)
        self.labels = VGroup(*[tex(s, 32).move_to(c.get_center() + d * (c.get_width() / 2 + 0.25))
                               for s, c, d in zip(labels, circles, label_dirs)])
        self.add(self.outlines, self.labels)

    def region(self, bits, color=REGION_COLOR, opacity=0.6):
        base = Rectangle(width=self.frame.get_width(), height=self.frame.get_height()).move_to(self.frame)
        if any(bits):
            first = [c for c, b in zip(self.circles, bits) if b][0]
            base = first.copy()
        for c, b in zip(self.circles, bits):
            base = Intersection(base, c) if b else Difference(base, c)
        return base.set_stroke(width=0).set_fill(color, opacity)

    def fill(self, bits_list, color=REGION_COLOR, opacity=0.6):
        return VGroup(*[self.region(b, color, opacity) for b in bits_list])


class Venn2(_Venn):
    def __init__(self, labels=("A", "B"), r=1.0, sep=1.1, color=WHITE, **kw):
        super().__init__(**kw)
        a = Circle(radius=r).shift(sep / 2 * LEFT).set_stroke(color, 2.5)
        b = Circle(radius=r).shift(sep / 2 * RIGHT).set_stroke(color, 2.5)
        self._finish([a, b], labels, [UL * 0.75, UR * 0.75])


class Venn3(_Venn):
    def __init__(self, labels=("A", "B", "C"), r=0.95, sep=1.05, color=WHITE, **kw):
        super().__init__(**kw)
        cs = []
        for ang in (150, 30, 270):
            v = np.array([math.cos(ang * DEGREES), math.sin(ang * DEGREES), 0]) * sep * 0.62
            cs.append(Circle(radius=r).move_to(v).set_stroke(color, 2.5))
        self._finish(cs, labels, [UL * 0.8, UR * 0.8, DOWN])


# =============================================================================
# 九、打勾表
# =============================================================================
class CheckTable(VGroup):
    def __init__(self, row_tex, col_zh, states, cell_w=1.3, cell_h=0.5, font_size=26, label_w=None, **kw):
        super().__init__(**kw)
        self.states = states
        self.cells, self.marks = {}, {}
        rl = [tex(s, font_size) for s in row_tex]
        lw = label_w or max(m.get_width() for m in rl) + 0.3
        grid = VGroup()
        for i in range(len(row_tex)):
            for j in range(len(col_zh)):
                r = Rectangle(width=cell_w, height=cell_h).set_stroke(GRID_COLOR, 1.5)
                r.move_to(np.array([lw + (j + 0.5) * cell_w, -(i + 0.5) * cell_h, 0]))
                self.cells[(i, j)] = r
                grid.add(r)
        for i, m in enumerate(rl):
            m.move_to(np.array([lw - 0.15, -(i + 0.5) * cell_h, 0]), aligned_edge=RIGHT)
        heads = VGroup(*[zh(s, font_size=font_size - 2, color=GREY_A).move_to(np.array([lw + (j + 0.5) * cell_w, cell_h * 0.5, 0]))
                         for j, s in enumerate(col_zh)])
        self.grid, self.row_labels, self.heads = grid, VGroup(*rl), heads
        self.mark_group = VGroup()
        self.ncols = len(col_zh)
        self.nrows = len(row_tex)
        self.fs = font_size
        self.add(grid, self.row_labels, heads, self.mark_group)
        self.center()

    def _mark(self, i, j):
        m = MD.check_mark("yes" if self.states[(i, j)] else "no", self.fs + 2)
        return m.move_to(self.cells[(i, j)].get_center())

    def mark_now(self, cols):
        for j in cols:
            for i in range(self.nrows):
                if (i, j) not in self.marks:
                    self.marks[(i, j)] = self._mark(i, j)
                    self.mark_group.add(self.marks[(i, j)])
        return self

    def mark_col_anim(self, j, lag_ratio=0.15):
        new = []
        for i in range(self.nrows):
            if (i, j) not in self.marks:
                self.marks[(i, j)] = self._mark(i, j)
                new.append(self.marks[(i, j)])
        self.mark_group.add(*new)
        return LaggedStart(*[FadeIn(m, scale=1.5) for m in new], lag_ratio=lag_ratio)

    def row_box(self, i, color=YELLOW):
        g = VGroup(self.row_labels[i], *[self.cells[(i, j)] for j in range(self.ncols)])
        return SurroundingRectangle(g, buff=0.05, stroke_color=color, stroke_width=3)


# =============================================================================
# 十、ℤ⁺×ℤ⁺ 格點
# =============================================================================
class PairGrid(VGroup):
    def __init__(self, n=5, mode="dots", unit=0.9, font_size=20, color=WHITE, **kw):
        super().__init__(**kw)
        self.n, self.mode, self.unit = n, mode, unit
        self.dot, self.label = {}, {}
        dots, labels = VGroup(), VGroup()
        for m in range(1, n + 1):
            for k in range(1, n + 1):
                p = np.array([(m - 1) * unit, (k - 1) * unit, 0])
                d = Dot(p, radius=0.05).set_fill(GREY_B, 1)
                self.dot[(m, k)] = d
                dots.add(d)
                s = None
                if mode == "f23":
                    s = str(MS.f23(m, k))
                elif mode == "snake":
                    s = str(MS.snake(m, k))
                elif mode == "frac":
                    s = r"\frac{%d}{%d}" % (m, k)       # \tfrac 在格子上太小（2026-11-17 A207 的回報）
                if s is not None:
                    lab = tex(s, font_size, color).move_to(p + np.array([0.0, 0.0, 0]))
                    lab.next_to(d, UR, buff=0.03)
                    self.label[(m, k)] = lab
                    labels.add(lab)
        ax_m = Arrow(np.array([-0.4, -0.45, 0]), np.array([(n - 0.4) * unit, -0.45, 0]), buff=0).set_color(GREY_B)
        ax_n = Arrow(np.array([-0.45, -0.4, 0]), np.array([-0.45, (n - 0.4) * unit, 0]), buff=0).set_color(GREY_B)
        tm = tex("m", font_size + 6, GREY_A).next_to(ax_m, RIGHT, buff=0.1)
        tn = tex("n", font_size + 6, GREY_A).next_to(ax_n, UP, buff=0.1)
        ticks = VGroup(*[tex(str(i), font_size, GREY_B).move_to(np.array([(i - 1) * unit, -0.75, 0])) for i in range(1, n + 1)],
                       *[tex(str(i), font_size, GREY_B).move_to(np.array([-0.75, (i - 1) * unit, 0])) for i in range(1, n + 1)])
        self.dots, self.labels, self.axes_mob = dots, labels, VGroup(ax_m, ax_n, tm, tn, ticks)
        self.add(self.axes_mob, dots, labels)
        self.center()

    def snake_order(self, k, skip_unreduced=False):
        out, d = [], 2
        while len(out) < k and d <= 2 * self.n:
            for m in range(1, d):
                nn = d - m
                if m > self.n or nn > self.n:
                    continue
                if skip_unreduced and math.gcd(m, nn) > 1:
                    continue
                out.append((m, nn))
                if len(out) == k:
                    break
            d += 1
        return out

    def snake_path(self, k, skip_unreduced=False, color=POW2_COLOR, width=3):
        pts = [self.dot[p].get_center() for p in self.snake_order(k, skip_unreduced)]
        path = VMobject().set_points_as_corners(pts).set_stroke(color, width)
        return path

    def grey_unreduced(self, color=GREY_D):
        mobs = [VGroup(self.dot[p], self.label[p]) if p in self.label else self.dot[p]
                for p in self.dot if math.gcd(*p) > 1]
        return AnimationGroup(*[m.animate.set_color(color) for m in mobs])


# =============================================================================
# 十一、數字表（對角線）
# =============================================================================
class DigitTable(VGroup):
    def __init__(self, rows, names, names_tex=True, font_size=28, cell=0.42, prefix="0.", row_h=0.48, **kw):
        super().__init__(**kw)
        self.digit, self.cell, self.fs, self.row_h = {}, cell, font_size, row_h
        self.prefix = prefix
        name_mobs = [tex(s, font_size) if names_tex else zh(s, font_size=font_size - 4) for s in names]
        nw = max(m.get_width() for m in name_mobs)
        self.x0 = nw + 0.35 + (0.55 if prefix else 0.0)          # 第 0 位的 x
        body = VGroup()
        for i, (r, nm) in enumerate(zip(rows, name_mobs)):
            y = -i * row_h
            nm.move_to(np.array([nw, y, 0]), aligned_edge=RIGHT)
            body.add(nm)
            if prefix:
                body.add(tex(prefix, font_size, GREY_A).move_to(np.array([nw + 0.55, y, 0])))
            for j, ch in enumerate(r):
                d = tex(ch, font_size).move_to(np.array([self.x0 + j * cell, y, 0]))
                self.digit[(i, j)] = d
                body.add(d)
        self.body = body
        self.nrows = len(rows)
        self.add(body)
        self._anchor = Dot(np.array([self.x0, 0, 0]), radius=0.001).set_opacity(0)
        self.add(self._anchor)
        self.center()

    def diag_box(self, i, color=YELLOW):
        return SurroundingRectangle(self.digit[(i, i)], buff=0.06, stroke_color=color, stroke_width=3)

    def y_row(self, digits, label="y", color=YELLOW, gap=0.35):
        y = self.digit[(self.nrows - 1, 0)].get_center()[1] - self.row_h - gap
        g = VGroup()
        lab = tex(label + "=" + (self.prefix if self.prefix else ""), self.fs, color)
        lab.move_to(np.array([self.digit[(0, 0)].get_center()[0] - 0.2, y, 0]), aligned_edge=RIGHT)
        g.add(lab)
        self.ydigit = {}
        for j, ch in enumerate(digits):
            d = tex(ch, self.fs, color).move_to(np.array([self.digit[(0, j)].get_center()[0], y, 0]))
            self.ydigit[j] = d
            g.add(d)
        g.label, g.ydigit = lab, self.ydigit
        return g
