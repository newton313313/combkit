"""
wedge_sum_draw.py（由 wedge_sum 的 codes\\utils\\wedge_draw.py 同步）—— wedge_sum 的畫圖元件（ManimGL）。數學在 utils/wedge.py（W），這裡只畫。

（相對路徑以 manim\\projects\\wedge_sum\\codes\\ 為基準。）
配色由 utils/theme.py 在轉色層換成 DONT_PANIC；這裡照樣寫 ManimGL 的顏色名，畫出來自動換色。
場景只用下面這些顏色常數（不要自己寫 hex）：
    A_C   a 迴圈、第一個空間（藍）           B_C   b 迴圈、第二個空間（橘）
    HI_C  強調、基點、重點數字（米黃）        BAD_C 錯誤、反例（紅）
    OK_C  正確、打勾（綠）                    TREE_C 生成樹、第三種東西（青綠）
    VIO_C 第四種東西（紫）                    MUTED 次要的線與字（灰）

元件（center、size 都是場景座標；回傳 VGroup）：
    pointed_circle(center, radius, base_dir, color)        圓＋基點（base_dir 方向上的點）；.base 是基點座標
    petal_pts(center, ang, size, n=40, spread=0.55)         一片花瓣的點（從 center 出發、朝 ang 方向、回到 center）
    rose(n, center, size, colors=None, arrows=True)         n 瓣花，花瓣均分方向（第一瓣朝左）；.petals[i]、.base_dot
    figure_eight(...)                                       = at_draw.figure_eight（a 左藍、b 右橘、基點白點）
    tree_point(w, center, L, lam)                           約化字 w 在 Cayley 樹上的座標（W.tree_pos）
    cayley_tree(depth, center, L=2.2, lam=0.44, width=3)   F₂ 的 Cayley 樹（a 橫向藍、b 縱向橘；線寬隨層數遞減）
    lift_mob(word, center, L, lam, color, width)            word 的提升：沿樹走過的折線（每一步從前一個前綴的點走到下一個）
    grid_mob(m, center, step)                              m×m 方格圖：.dots、.edges（照 W.grid(m) 的邊編號）、.pos(v)
    color_tree(gm, tree, nontree)                           樹邊 TREE_C 實線、非樹邊 BAD_C（調用者再決定虛線）
    pinch_pts(t, center, R, n=161)                          圓 → 捏住赤道（左右兩點）→ 上下兩個相切的圓（t ∈ [0, 1]）
    sphere2d(center, R, t)                                  「球面」：輪廓 pinch_pts(t)＋赤道橢圓（寬度隨 t 縮成 0）
    earring(n_max, center, scale, colors)                   夏威夷耳環：半徑 scale/n 的圓，都在 center 相切（往右長）
    matrix_tex(t4)                                          2×2 矩陣的 TeX（pmatrix）
    torus_square(center, side)                              正方形對邊黏合：下、上邊 a（藍、向右），左、右邊 b（橘、向上）
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from manimlib import *


from combkit.draw import at_draw as AD  # noqa: E402
from combkit import wedge_sum as W  # noqa: E402

A_C, B_C = AD.A_COLOR, AD.B_COLOR
HI_C, BAD_C, OK_C, TREE_C, VIO_C, MUTED = YELLOW, RED_E, GREEN, TEAL, PURPLE, GREY_B
figure_eight = AD.figure_eight


def _p3(p):
    p = np.asarray(p, float)
    return p if p.shape == (3,) else np.array([p[0], p[1], 0.0])


def pointed_circle(center=ORIGIN, radius=1.0, base_dir=RIGHT, color=A_C, width=4.0, dot_radius=0.08) -> VGroup:
    c = _p3(center)
    d = _p3(base_dir) / np.linalg.norm(_p3(base_dir))
    g = VGroup(Circle(radius=radius).move_to(c).set_stroke(color, width),
               Dot(c + radius * d, radius=dot_radius, fill_color=HI_C))
    g.base = c + radius * d
    return g


def petal_pts(center, ang, size, n=40, spread=0.55) -> np.ndarray:
    return np.array(AD._cubic(AD._loop_ctrl(_p3(center), ang, size, spread), n))


def rose(n, center=ORIGIN, size=0.9, colors=None, arrows=True, width=4.0, dot_radius=0.08) -> VGroup:
    cols = colors or [A_C, B_C, TREE_C, VIO_C, HI_C, GOLD, PINK, GREEN, BLUE_B]
    spread = min(0.55, 0.9 * PI / max(n, 1))
    g = VGroup()
    g.petals = VGroup()
    for i in range(n):
        ang = PI + TAU * i / n
        pts = petal_pts(center, ang, size, spread=spread)
        col = cols[i % len(cols)]
        pet = VGroup(VMobject().set_points_as_corners(pts).set_stroke(col, width))
        if arrows:
            pet.add(AD._arrow_mid(pts, 0.14, col))
        g.petals.add(pet)
    g.base_dot = Dot(_p3(center), radius=dot_radius, fill_color=HI_C)
    g.add(g.petals, g.base_dot)
    return g


def tree_point(w, center=ORIGIN, L=2.2, lam=0.44) -> np.ndarray:
    x, y = W.tree_pos(w, L, lam)
    return _p3(center) + np.array([x, y, 0.0])


def cayley_tree(depth=4, center=ORIGIN, L=2.2, lam=0.44, width=3.0, dot_radius=0.0) -> VGroup:
    g = VGroup()
    for w in W.tree_words(depth):
        if not w:
            continue
        p, q = tree_point(w[:-1], center, L, lam), tree_point(w, center, L, lam)
        col = A_C if w[-1] in "aA" else B_C
        g.add(Line(p, q).set_stroke(col, max(width * 0.8 ** (len(w) - 1), 0.7)))
    if dot_radius:
        g.add(Dot(_p3(center), radius=dot_radius, fill_color=HI_C))
    return g


def lift_mob(word, center=ORIGIN, L=2.2, lam=0.44, color=HI_C, width=6.0) -> VMobject:
    pts = [tree_point(p, center, L, lam) for p in W.lift_path(word)]
    return VMobject().set_points_as_corners(pts).set_stroke(color, width)


class grid_mob(VGroup):
    def __init__(self, m=4, center=ORIGIN, step=0.9, edge_color=GREY_B, width=4.0, dot_radius=0.07, **kw):
        super().__init__(**kw)
        self.G = W.grid(m)
        c = _p3(center)
        off = (m - 1) / 2
        self.P = [c + step * np.array([x - off, y - off, 0.0]) for x, y in self.G.pos]
        self.edges = VGroup(*[Line(self.P[a], self.P[b]).set_stroke(edge_color, width) for a, b in self.G.edges])
        self.dots = VGroup(*[Dot(p, radius=dot_radius, fill_color=WHITE) for p in self.P])
        self.add(self.edges, self.dots)

    def pos(self, v):
        return self.P[v].copy()


def color_tree(gm, tree, nontree, width=5.0):
    for i in tree:
        gm.edges[i].set_stroke(TREE_C, width)
    for i in nontree:
        gm.edges[i].set_stroke(BAD_C, width)
    return gm


def pinch_pts(t, center=ORIGIN, R=1.4, n=161) -> np.ndarray:
    c = _p3(center)
    phi = np.linspace(0, TAU, n)
    circ = np.stack([R * np.cos(phi), R * np.sin(phi), 0 * phi], axis=1)
    r = R / 2
    up = phi <= PI
    sgn = np.where(up, 1.0, -1.0)
    targ = np.stack([sgn * r * np.sin(2 * phi), sgn * r * (1 - np.cos(2 * phi)), 0 * phi], axis=1)
    return c + (1 - t) * circ + t * targ


def sphere2d(center=ORIGIN, R=1.4, t=0.0, color=A_C, eq_color=HI_C, width=4.0) -> VGroup:
    c = _p3(center)
    out = VMobject().set_points_as_corners(pinch_pts(t, c, R)).set_stroke(color, width)
    a = max(R * (1 - t), 1e-3)
    eq = Ellipse(width=2 * a, height=max(0.5 * R * (1 - t), 1e-3)).move_to(c).set_stroke(eq_color, 3)
    return VGroup(out, eq)


def earring(n_max=12, center=ORIGIN, scale=2.5, colors=None, width=3.0) -> VGroup:
    c = _p3(center)
    g = VGroup()
    for n in range(1, n_max + 1):
        col = (colors[(n - 1) % len(colors)] if colors else (A_C if n % 2 else B_C))
        g.add(Circle(radius=scale / n).move_to(c + RIGHT * scale / n).set_stroke(col, max(width * 0.92 ** n, 1.0)))
    return g


def matrix_tex(t4) -> str:
    a, b, c, d = t4
    return r"\begin{pmatrix}%d&%d\\%d&%d\end{pmatrix}" % (a, b, c, d)


def torus_square(center=ORIGIN, side=2.4, width=5.0, labels=True) -> VGroup:
    c = _p3(center)
    h = side / 2
    BL, BR, TR, TL = (c + np.array(v) for v in ([-h, -h, 0], [h, -h, 0], [h, h, 0], [-h, h, 0]))
    g = VGroup()
    sq = Polygon(BL, BR, TR, TL).set_fill(GREY_E, 0.5).set_stroke(width=0)
    g.add(sq)
    g.edges = VGroup()
    for p, q, col, lab, out in ((BL, BR, A_C, "a", DOWN), (TL, TR, A_C, "a", UP), (BL, TL, B_C, "b", LEFT), (BR, TR, B_C, "b", RIGHT)):
        e = VGroup(Line(p, q).set_stroke(col, width), AD._arrow_tri((p + q) / 2, q - p, 0.26, col))
        if labels:
            e.add(Tex(lab, font_size=34).set_color(col).move_to((p + q) / 2 + 0.32 * out))
        g.edges.add(e)
    g.add(g.edges)
    g.corners = VGroup(*[Dot(p, radius=0.08, fill_color=HI_C) for p in (BL, BR, TR, TL)])
    g.add(g.corners)
    return g
