# 由 combkit/tools/sync_from_tong_kinetic.py 從 tong_kinetic 專案的 codes/utils/kin_draw4.py 複製；請改 tong_kinetic 那份再同步。
"""
kin_draw4.py —— Tong《Kinetic Theory》第 3 章（K301–K310：Langevin、Fokker–Planck）的 ManimGL 畫圖元件（ManimGL 1.7.2）。
第 1、2 章的元件在 kin_draw、kin_draw2、kin_draw3（都不改）。中文標籤用 combkit.draw.styles 的 zh／mixed（由呼叫端傳進來），這裡只畫幾何。

顏色：BEAD_COLOR 金（小球）、MOL_COLOR 淡藍（水分子）、KICK_COLOR 紅（踢）、PATH_COLORS（軌跡束輪流用）、THEORY 橘（公式）、SIM 藍（模擬）、MUTED 灰。

第一輪（K301–K305）
    kicked_bead(center, r=0.9, n_mol=28, seed=0, mol_r=0.07)
                                         一顆大球＋周圍一圈小分子點；回傳 VGroup(球, 分子們)
    kick_arrows(bead, n=6, seed=0, length=0.45)
                                         n 支從外面指向球面的短紅箭頭（隨機方向）；回傳 VGroup
    tracer_disks(box, snap, diam)        二維硬球盒：第 0 顆（大圓盤）金色、其他淡藍；box 是 kin_draw.Box；回傳 VGroup
    tracer_move(group, box, snap)        把每顆圓盤移到 snap 的位置（配 UpdateFromAlphaFunc 逐格）
    path_bundle(ax, t, X, idx, max_pts=60, stroke_width=1.5, opacity=0.6)
                                         ax 上畫 X[:, i]（i ∈ idx）對 t 的多條軌跡（≤ 200 條）；回傳 VGroup
    envelope(ax, t_max, amp, color=THEORY, n=60)
                                         ±amp·sqrt(t) 兩條虛線（amp = sqrt(2D)）；回傳 VGroup
    cloud(origin, xy, scale=1.0, color=BEAD_COLOR, radius=0.03)
                                         二維點雲（≤ 400 點）；回傳 VGroup
    noise_bars(ax, values, dt, color=KICK_COLOR)
                                         白雜訊的「條碼」：每格一根從 0 起的細長方塊（≤ 120 根）；回傳 VGroup
    pairing_arcs(k=4, origin=ORIGIN, dx=0.8, color=YELLOW)
                                         k 個點排成一列、每種 Wick 配對一組弧線；回傳 (點們, [VGroup(弧們), ...])
    interface(ax, h, color=BLUE_C, fill=0.25)
                                         一維界面 h(i)（i = 0…L-1）畫成折線＋下方淡色填充；回傳 VGroup
    tau_marker(frame, x, y0, y1, label=None, color=GREY_A)
                                         雙對數框 frame（rt_trap_draw.LogFrame）上 x 處的直虛線＋標籤；回傳 VGroup

第二輪（K306–K310）
    curve_on(ax, xs, ys, color=WHITE, stroke_width=3, max_pts=120)
                                         ax 上的一條平滑曲線（位能、機率密度；超出 y 範圍的兩端自動剪掉）；回傳 VMobject
    density_fill(ax, xs, ys, color=SIM, opacity=0.35, max_pts=120)
                                         曲線＋到 y = 0 的淡色填充；回傳 VGroup(填充, 曲線)
    ck_fan(ax, x0, x1, t1, n_slices, n_paths=12, seed=0, spread=1.0, color=TEAL_C)
                                         Fig. 8 的「中途站」：從 (0, x0) 到 (t1, x1)，中間 n_slices 條直虛線與 n_paths 條經過隨機中途站的折線；回傳 VGroup(虛線們, 折線們, 兩端點)
    sediment_column(origin, width=1.6, height=3.6, n=160, l_frac=0.25, seed=0)
                                         一管小球：高度照 e^{-z/l} 分佈（l = l_frac × 管高）；回傳 VGroup(管, 點們)
    phase_cloud(ax, X, V, max_pts=400, color=BEAD_COLOR, radius=0.025)
                                         (x, v) 平面的一團點；phase_cloud_update(group, ax, X, V) 只移動點
    level_ladder(levels, origin, width=1.6, dy=0.55, color=YELLOW, labels=None)
                                         能階：每個 level 一條水平線（高度 = level·dy）；labels 是 Mobject 的 list（放右邊）；回傳 VGroup(線們, 標籤們)
    tri_matrix(n=5, origin=ORIGIN, cell=0.42, diag_tex=r"\theta_0", color=YELLOW)
                                         下三角矩陣：對角 diag_tex（黃）、下方 1、上方 0（灰）；回傳 VGroup(格子們, 括號)
    step_rule(origin, kind, length=2.2, color=KICK_COLOR)
                                         一步的取點規則：'ito' 在左端點畫實心點；'strat' 兩端各一點＋中間的平均記號；回傳 VGroup
"""
import math

import numpy as np
from manimlib import *

BEAD_COLOR = "#E8C547"
MOL_COLOR = "#8EC9F0"
KICK_COLOR = RED_C
PATH_COLORS = [BLUE_C, TEAL_C, GREEN_C, YELLOW_C, ORANGE, PURPLE_B, PINK, MAROON_B]
THEORY = ORANGE
SIM = BLUE_C
MUTED = GREY_B


def kicked_bead(center=ORIGIN, r=0.9, n_mol=28, seed=0, mol_r=0.07):
    rng = np.random.default_rng(seed)
    c = np.array(center, float)
    ball = Circle(radius=r).set_fill(BEAD_COLOR, 0.85).set_stroke(BEAD_COLOR, 2).move_to(c)
    mols = VGroup()
    for _ in range(n_mol):
        th = rng.uniform(0, 2 * math.pi)
        rr = r + rng.uniform(0.15, 0.75)
        mols.add(Dot(c + rr * np.array([math.cos(th), math.sin(th), 0]), radius=mol_r).set_fill(MOL_COLOR, 0.9))
    return VGroup(ball, mols)


def kick_arrows(bead, n=6, seed=0, length=0.45):
    rng = np.random.default_rng(seed)
    ball = bead[0] if isinstance(bead, VGroup) else bead
    c, r = ball.get_center().copy(), ball.get_width() / 2
    g = VGroup()
    for _ in range(n):
        th = rng.uniform(0, 2 * math.pi)
        u = np.array([math.cos(th), math.sin(th), 0])
        g.add(Arrow(c + (r + length + 0.05) * u, c + (r + 0.02) * u, buff=0, stroke_width=4,
                    max_tip_length_to_length_ratio=0.35).set_color(KICK_COLOR))
    return g


def tracer_disks(box, snap, diam):
    g = VGroup()
    for k, p in enumerate(snap):
        col = BEAD_COLOR if k == 0 else MOL_COLOR
        g.add(Circle(radius=box.r(diam[k]) / 2).set_fill(col, 0.9).set_stroke(col, 1).move_to(box.p(p)))
    return g


def tracer_move(group, box, snap):
    for c, p in zip(group, snap):
        c.move_to(box.p(p))
    return group


def _sub(n, m):
    return np.unique(np.linspace(0, n - 1, min(n, m)).round().astype(int))


def path_bundle(ax, t, X, idx, max_pts=60, stroke_width=1.5, opacity=0.6):
    idx = list(idx)
    assert len(idx) <= 200, "軌跡最多 200 條"
    s = _sub(len(t), max_pts)
    g = VGroup()
    for j, i in enumerate(idx):
        col = PATH_COLORS[j % len(PATH_COLORS)]
        g.add(VMobject().set_points_as_corners([ax.c2p(t[k], X[k, i]) for k in s]).set_stroke(col, stroke_width, opacity))
    return g


def envelope(ax, t_max, amp, color=THEORY, n=60):
    ts = np.linspace(0, t_max, n)
    g = VGroup()
    for sg in (1, -1):
        c = VMobject().set_points_smoothly([ax.c2p(x, sg * amp * math.sqrt(x)) for x in ts])
        g.add(DashedVMobject(c, num_dashes=30).set_stroke(color, 3))
    return g


def cloud(origin, xy, scale=1.0, color=BEAD_COLOR, radius=0.03):
    xy = np.asarray(xy, float)
    assert len(xy) <= 400, "點雲最多 400 點"
    o = np.array(origin, float)
    return VGroup(*[Dot(o + scale * np.array([p[0], p[1], 0]), radius=radius).set_fill(color, 0.8) for p in xy])


def noise_bars(ax, values, dt, color=KICK_COLOR):
    values = np.asarray(values, float)
    assert len(values) <= 120, "雜訊條最多 120 根"
    g = VGroup()
    for k, v in enumerate(values):
        p0, p1 = ax.c2p(k * dt, 0), ax.c2p((k + 0.8) * dt, v)
        r = Rectangle(width=max(abs(p1[0] - p0[0]), 1e-3), height=max(abs(p1[1] - p0[1]), 1e-3))
        r.set_fill(color, 0.8).set_stroke(color, 0.5).move_to((p0 + p1) / 2)
        g.add(r)
    return g


def pairing_arcs(k=4, origin=ORIGIN, dx=0.8, color=YELLOW):
    o = np.array(origin, float)
    pts = [o + (j - (k - 1) / 2) * dx * RIGHT for j in range(k)]
    dots = VGroup(*[Dot(p, radius=0.07).set_fill(WHITE, 1) for p in pts])

    def rec(rest):
        if not rest:
            return [[]]
        a, out = rest[0], []
        for b in rest[1:]:
            out += [[(a, b)] + q for q in rec([c for c in rest[1:] if c != b])]
        return out
    groups = []
    for pairing in rec(list(range(k))):
        g = VGroup()
        for a, b in pairing:                                       # 負角度 ⇒ 弧線拱在點列上方
            g.add(ArcBetweenPoints(pts[a], pts[b], angle=-0.8 * PI).set_stroke(color, 3))
        groups.append(g)
    return dots, groups


def interface(ax, h, color=BLUE_C, fill=0.25):
    h = np.asarray(h, float)
    pts = [ax.c2p(i, v) for i, v in enumerate(h)]
    line = VMobject().set_points_as_corners(pts).set_stroke(color, 2.5)
    y0 = ax.c2p(0, ax.y_range[0])[1]
    poly = Polygon(*pts, np.array([pts[-1][0], y0, 0]), np.array([pts[0][0], y0, 0]))
    poly.set_fill(color, fill).set_stroke(width=0)
    return VGroup(poly, line)


def tau_marker(frame, x, y0, y1, label=None, color=GREY_A):
    ln = DashedLine(frame.c2p(x, y0), frame.c2p(x, y1), dash_length=0.08).set_stroke(color, 2)
    g = VGroup(ln)
    if label is not None:
        g.add(label.next_to(ln, UP, buff=0.08))
    return g


# ================================================================ 第二輪
def _clip(ax, xs, ys):
    lo, hi = ax.y_range[0], ax.y_range[1]
    m = (ys >= lo - 1e-12) & (ys <= hi + 1e-12)
    assert m.any(), "曲線完全在座標範圍外"
    return xs[m], ys[m]


def curve_on(ax, xs, ys, color=WHITE, stroke_width=3, max_pts=120):
    """超出 ax 的 y 範圍的點會被剪掉（只剪兩端；中間不要有斷開）。"""
    xs, ys = _clip(ax, np.asarray(xs, float), np.asarray(ys, float))
    idx = _sub(len(xs), max_pts)
    return VMobject().set_points_smoothly([ax.c2p(xs[i], ys[i]) for i in idx]).set_stroke(color, stroke_width)


def density_fill(ax, xs, ys, color=SIM, opacity=0.35, max_pts=120):
    xs, ys = _clip(ax, np.asarray(xs, float), np.asarray(ys, float))
    idx = _sub(len(xs), max_pts)
    pts = [ax.c2p(xs[i], ys[i]) for i in idx]
    base = [ax.c2p(xs[idx[-1]], 0), ax.c2p(xs[idx[0]], 0)]
    fill = Polygon(*pts, *base).set_fill(color, opacity).set_stroke(width=0)
    line = VMobject().set_points_as_corners(pts).set_stroke(color, 3)
    return VGroup(fill, line)


def ck_fan(ax, x0, x1, t1, n_slices, n_paths=12, seed=0, spread=1.0, color=TEAL_C):
    rng = np.random.default_rng(seed)
    ts = np.linspace(0, t1, n_slices + 2)
    y0, y1 = ax.c2p(0, ax.y_range[0])[1], ax.c2p(0, ax.y_range[1])[1]
    dashes = VGroup(*[DashedLine([ax.c2p(tk, 0)[0], y0, 0], [ax.c2p(tk, 0)[0], y1, 0], dash_length=0.06).set_stroke(GREY_C, 1.5)
                      for tk in ts[1:-1]])
    paths = VGroup()
    for _ in range(n_paths):
        mids = x0 + (x1 - x0) * ts[1:-1] / t1 + spread * rng.normal(size=n_slices) * np.sqrt(ts[1:-1] * (t1 - ts[1:-1]) / t1)
        ys = np.r_[x0, mids, x1]
        paths.add(VMobject().set_points_as_corners([ax.c2p(tk, yk) for tk, yk in zip(ts, ys)]).set_stroke(color, 2, 0.7))
    ends = VGroup(Dot(ax.c2p(0, x0), radius=0.07).set_fill(WHITE, 1), Dot(ax.c2p(t1, x1), radius=0.07).set_fill(WHITE, 1))
    return VGroup(dashes, paths, ends)


def sediment_column(origin=ORIGIN, width=1.6, height=3.6, n=160, l_frac=0.25, seed=0):
    rng = np.random.default_rng(seed)
    o = np.array(origin, float)
    tube = Rectangle(width=width, height=height).set_stroke(GREY_B, 2).move_to(o)
    zs = rng.exponential(l_frac * height, 4 * n)
    zs = zs[zs < height * 0.97][:n]
    xs = rng.uniform(-width / 2 * 0.9, width / 2 * 0.9, len(zs))
    bottom = o[1] - height / 2
    dots = VGroup(*[Dot(np.array([o[0] + xx, bottom + zz + 0.03, 0]), radius=0.03).set_fill(BEAD_COLOR, 0.9) for xx, zz in zip(xs, zs)])
    return VGroup(tube, dots)


def phase_cloud(ax, X, V, max_pts=400, color=BEAD_COLOR, radius=0.025):
    X, V = np.asarray(X, float)[:max_pts], np.asarray(V, float)[:max_pts]
    return VGroup(*[Dot(ax.c2p(a, b), radius=radius).set_fill(color, 0.8) for a, b in zip(X, V)])


def phase_cloud_update(group, ax, X, V):
    for d, a, b in zip(group, X, V):
        d.move_to(ax.c2p(a, b))
    return group


def level_ladder(levels, origin=ORIGIN, width=1.6, dy=0.55, color=YELLOW, labels=None):
    o = np.array(origin, float)
    lines = VGroup(*[Line(o + lv * dy * UP + width / 2 * LEFT, o + lv * dy * UP + width / 2 * RIGHT).set_stroke(color, 3) for lv in levels])
    labs = VGroup()
    if labels:
        for ln, lb in zip(lines, labels):
            labs.add(lb.next_to(ln, RIGHT, buff=0.15))
    return VGroup(lines, labs)


def tri_matrix(n=5, origin=ORIGIN, cell=0.42, diag_tex=r"\theta_0", color=YELLOW):
    o = np.array(origin, float)
    cells = VGroup()
    for i in range(n):
        for j in range(n):
            pos = o + (j - (n - 1) / 2) * cell * RIGHT + ((n - 1) / 2 - i) * cell * UP
            if i == j:
                m = Tex(diag_tex, font_size=24).set_color(color)
            elif i > j:
                m = Tex("1", font_size=24)
            else:
                m = Tex("0", font_size=24).set_color(GREY_C)
            cells.add(m.move_to(pos))
    h = n * cell
    lb = VMobject().set_points_as_corners([o + (-h / 2 + 0.1) * RIGHT + h / 2 * UP, o + h / 2 * LEFT + h / 2 * UP,
                                           o + h / 2 * LEFT + h / 2 * DOWN, o + (-h / 2 + 0.1) * RIGHT + h / 2 * DOWN]).set_stroke(GREY_A, 2)
    rb = lb.copy().flip(UP, about_point=o)
    return VGroup(cells, VGroup(lb, rb))


def step_rule(origin, kind, length=2.2, color=KICK_COLOR):
    o = np.array(origin, float)
    a, b = o + length / 2 * LEFT, o + length / 2 * RIGHT
    seg = Line(a, b).set_stroke(GREY_A, 3)
    ticks = VGroup(Line(a + 0.1 * DOWN, a + 0.1 * UP), Line(b + 0.1 * DOWN, b + 0.1 * UP)).set_stroke(GREY_A, 2)
    if kind == "ito":
        marks = VGroup(Dot(a, radius=0.1).set_fill(color, 1))
    elif kind == "strat":
        marks = VGroup(Dot(a, radius=0.08).set_fill(color, 0.6), Dot(b, radius=0.08).set_fill(color, 0.6),
                       Dot(o, radius=0.1).set_fill(color, 1),
                       DashedLine(a + 0.25 * UP, o + 0.12 * UP, dash_length=0.05).set_stroke(color, 2),
                       DashedLine(b + 0.25 * UP, o + 0.12 * UP, dash_length=0.05).set_stroke(color, 2))
    else:
        raise ValueError(kind)
    return VGroup(seg, ticks, marks)
