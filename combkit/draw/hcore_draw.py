# 由 combkit/tools/sync_from_etudiant.py 從 etudiant/topics/hatcher_ch01 的 codes/utils/hcore_draw.py 複製；請改那份再同步。
r"""
hcore_draw.py —— Hatcher 第 0–1 章系列（H01–H08）的調色盤與畫圖元件（ManimGL 1.7.2）

（相對路徑以 manim\\projects\\etudiant\\topics\\hatcher_ch01\\codes\\ 為基準。數學在 utils\\hcore.py。）

調色盤「黑板與粉筆」（背景 #12201B 墨綠黑板，寫在 custom_config.yml）：
  CHALK  #EEEBDD 粉筆白  空間本身、主線、一般文字
  A_COL  #F2665C 珊瑚    生成元 a、a 邊、第一條迴圈
  B_COL  #59A5D8 天藍    生成元 b、b 邊
  C_COL  #E9A15B 橘      第三個生成元 c（M₂ 的 a₂、Borromean 第三環）
  D_COL  #6CC5B0 青      第四個生成元 d（M₂ 的 b₂）
  MOVE   #F4C152 琥珀    正在移動的點、形變、提升、走動的路徑
  SHEET  #A393EB 淡紫    覆蓋空間的葉、上層空間、萬有覆蓋
  GOOD   #7DD181 薄荷    不動的子空間 A、核對通過、可縮
  TRAP   #E5739D 桃紅    反例、陷阱、挖掉的點
  GRID   #5C7066 苔灰    軸、格線、背面的線、次要文字
  FACE   #24453A 深綠    2-胞腔的填色
  BG     #12201B         背景（交叉處的「暗邊」也用它）
規則：a 永遠珊瑚、b 永遠天藍；正在動的東西用琥珀；反例用桃紅；覆蓋的上層用淡紫；不動的 A 用薄荷。

元件（全部回傳 VMobject／VGroup；座標是畫面座標）：
  project(P, azim, elev, scale, center) → (畫面點 N×3, 深度 N)    3D → 2D（自己投影，不用 Surface／frame.reorient）
  curve2d(pts2d, color, width)                      折線（≤ 600 點自動抽樣）
  curve3d(P, azim, elev, scale, center, color, width, closed, colors=None)
                                                    3D 曲線投影成 2D：依深度分段排序，前面的段先畫暗邊再畫本色（交叉看得出上下），背面變暗
  torus_point(u, v, R, r)、torus_wire(R, r, azim, elev, scale, center, n_u, n_v)   甜甜圈的經緯線框（投影後的 2D 線）
  torus_loop(p, q, R, r, azim, elev, scale, center, color)                       環面上的 (p, q) 迴圈
  polygon_word(word, radius, center, colors=None, fill=FACE)
        word = [("a", 1), ("b", 1), ("a", -1), ("b", -1)] 之類（hcore.surface_word(g) 也可以）：正多邊形、每條邊標字母與箭頭
        回傳 VGroup(fill, edges, arrows, labels, corners)，屬性 .edges[i]、.arrows[i]、.labels[i]、.corners[i]（Dot）
  square_word(side, center)                          環面正方形 aba⁻¹b⁻¹（polygon_word 的特例）
  wedge_circles(k, radius, center, colors)           k 個圓共用一點（花瓣）
  graph_mob(pos, edges, vertex_color, width)         一般的圖：pos (n×2 或 n×3)、edges = [(u, v, 顏色)]
  cover_graph(perms, radius, center, labels=False)   置換對 (σ_a, σ_b) 的覆蓋圖：a 邊珊瑚、b 邊天藍、不動點畫小圈、邊中間有箭頭
  tree_mob(depth, lam, scale, center)                F₂ 的 Cayley 樹（hcore.tree_words／tree_pos）
  helix_cover(turns, radius, height, azim, elev, center)   ℝ → S¹：投影的螺旋線＋底下的圓
  cover_stack(n, width, gap, center)                 n 張葉疊在底空間上方（橢圓）＋纖維虛線
  geodesic(p, q, radius, center)                     Poincaré 圓盤裡兩個邊界點之間的測地線（與單位圓正交的圓弧）
  farey_mob(tris, radius, center, color, width)      hcore.farey_triangles 的三角形邊（去重）
  arrowhead(point, direction, color, size)           小三角箭頭（邊的中點用）
  cycle_tex(p)                                       置換 → 輪換記號的 TeX（1 起算），恆等 = "e"
  label_box(*parts, font_size)                       圓角框裡的混排文字（中文＋$數學$）
"""
from __future__ import annotations

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

from combkit import hcore as H

CHALK = "#EEEBDD"
A_COL = "#F2665C"
B_COL = "#59A5D8"
C_COL = "#E9A15B"
D_COL = "#6CC5B0"
MOVE = "#F4C152"
SHEET = "#A393EB"
GOOD = "#7DD181"
TRAP = "#E5739D"
GRID = "#5C7066"
FACE = "#24453A"
BG = "#12201B"
LETTER_COLORS = [A_COL, B_COL, C_COL, D_COL, SHEET, MOVE, GOOD, TRAP]
PALETTE = dict(CHALK=CHALK, A=A_COL, B=B_COL, C=C_COL, D=D_COL, MOVE=MOVE, SHEET=SHEET, GOOD=GOOD, TRAP=TRAP,
               GRID=GRID, FACE=FACE, BG=BG)


# ------------------------------------------------------------------ 投影與曲線
def project(P, azim=-60.0, elev=25.0, scale=1.0, center=ORIGIN):
    V = H.view(np.asarray(P, float), azim, elev)
    pts = np.c_[V[:, 0] * scale, V[:, 1] * scale, np.zeros(len(V))] + np.asarray(center, float)
    return pts, V[:, 2]


def curve2d(pts, color=CHALK, width=3.0, closed=False):
    pts = np.asarray(pts, float)
    if pts.shape[1] == 2:
        pts = np.c_[pts, np.zeros(len(pts))]
    if len(pts) > 600:
        pts = pts[np.linspace(0, len(pts) - 1, 600).astype(int)]
    if closed:
        pts = np.vstack([pts, pts[:1]])
    return VMobject().set_points_as_corners(pts).set_stroke(color, width)


def curve3d(P, azim=-60.0, elev=25.0, scale=1.0, center=ORIGIN, color=CHALK, width=4.0, closed=True,
            colors=None, chunk=6, halo=True, back_opacity=0.35):
    """depth-sorted 2D 線段：先畫遠的；每段（近的那一半）先畫一條背景色的粗暗邊，交叉處看得出誰在上。"""
    P = np.asarray(P, float)
    if closed:
        P = np.vstack([P, P[:1]])
        if colors is not None:
            colors = list(colors) + [colors[0]]
    pts, depth = project(P, azim, elev, scale, center)
    lo, hi = depth.min(), depth.max()
    pieces = []
    for i in range(0, len(P) - 1, chunk):
        j = min(i + chunk, len(P) - 1)
        d = depth[i:j + 1].mean()
        c = colors[i] if colors is not None else color
        pieces.append((d, pts[i:j + 1], c))
    pieces.sort(key=lambda x: x[0])
    out = VGroup()
    for d, seg, c in pieces:
        f = (d - lo) / (hi - lo + 1e-12)
        if halo and f > 0.35:
            out.add(VMobject().set_points_as_corners(seg).set_stroke(BG, width * 2.4))
        op = back_opacity + (1 - back_opacity) * min(1.0, f * 1.6)
        out.add(VMobject().set_points_as_corners(seg).set_stroke(c, width * (0.75 + 0.35 * f), opacity=op))
    return out


def torus_point(u, v, R=2.0, r=0.8):
    u, v = np.asarray(u, float), np.asarray(v, float)
    return np.stack([(R + r * np.cos(v)) * np.cos(u), (R + r * np.cos(v)) * np.sin(u), r * np.sin(v)], -1)


def torus_wire(R=2.0, r=0.8, azim=-60.0, elev=35.0, scale=1.0, center=ORIGIN, n_u=16, n_v=8, color=GRID, width=1.4):
    out = VGroup()
    s = np.linspace(0, 2 * PI, 120, endpoint=False)
    for k in range(n_u):
        out.add(curve3d(torus_point(2 * PI * k / n_u + 0 * s, s, R, r), azim, elev, scale, center, color, width, halo=False))
    for k in range(n_v):
        out.add(curve3d(torus_point(s, 2 * PI * k / n_v + 0 * s, R, r), azim, elev, scale, center, color, width, halo=False))
    return out


def torus_loop(p, q, R=2.0, r=0.8, azim=-60.0, elev=35.0, scale=1.0, center=ORIGIN, color=MOVE, width=4.5, n=600):
    s = np.linspace(0, 1, n, endpoint=False)
    return curve3d(torus_point(2 * PI * p * s, 2 * PI * q * s, R, r), azim, elev, scale, center, color, width)


# ------------------------------------------------------------------ 多邊形與邊字
def arrowhead(point, direction, color=CHALK, size=0.16):
    d = np.asarray(direction, float)[:2]
    d = d / (np.linalg.norm(d) + 1e-12)
    n = np.array([-d[1], d[0]])
    p = np.asarray(point, float)[:2]
    tri = [p + size * d, p - 0.6 * size * d + 0.55 * size * n, p - 0.6 * size * d - 0.55 * size * n]
    return Polygon(*[np.r_[x, 0.0] for x in tri]).set_fill(color, 1).set_stroke(width=0)


def _letter_tex(L, e):
    base, idx = L[0], L[1:]
    s = base + (f"_{{{idx}}}" if idx else "")
    return s + ("^{-1}" if e == -1 else "")


def polygon_word(word, radius=1.8, center=ORIGIN, colors=None, fill=FACE, width=5.0, label_scale=0.7):
    n = len(word)
    C = H.polygon_corners(n, radius) + np.asarray(center, float)[:2]
    letters = []
    for L, _ in word:
        if L not in letters:
            letters.append(L)
    colors = colors or {L: LETTER_COLORS[i % len(LETTER_COLORS)] for i, L in enumerate(letters)}
    poly = Polygon(*[np.r_[c, 0.0] for c in C]).set_fill(fill, 0.85).set_stroke(width=0)
    edges, arrows, labels, corners = VGroup(), VGroup(), VGroup(), VGroup()
    cen = np.asarray(center, float)[:2]
    for i, (L, e) in enumerate(word):
        p, q = C[i], C[(i + 1) % n]
        col = colors[L]
        edges.add(Line(np.r_[p, 0.0], np.r_[q, 0.0]).set_stroke(col, width))
        mid = (p + q) / 2
        arrows.add(arrowhead(mid, (q - p) * e, col, 0.13 + 0.05 * radius / 1.8))
        out = mid - cen
        out = out / (np.linalg.norm(out) + 1e-12)
        lab = Tex(_letter_tex(L, e)).scale(label_scale).set_color(col)
        lab.move_to(np.r_[mid + 0.32 * out * max(1.0, label_scale / 0.7), 0.0])
        labels.add(lab)
    for c in C:
        corners.add(Dot(np.r_[c, 0.0], radius=0.06).set_fill(CHALK, 1))
    g = VGroup(poly, edges, arrows, labels, corners)
    g.fill, g.edges, g.arrows, g.labels, g.corners = poly, edges, arrows, labels, corners
    return g


def square_word(side=3.0, center=ORIGIN, **kw):
    return polygon_word([("a", 1), ("b", 1), ("a", -1), ("b", -1)], radius=side / np.sqrt(2), center=center,
                        colors={"a": A_COL, "b": B_COL}, **kw)


def wedge_circles(k, radius=0.7, center=ORIGIN, colors=None, width=4.0, start=PI / 2):
    colors = colors or LETTER_COLORS
    out = VGroup()
    c0 = np.asarray(center, float)
    for i in range(k):
        a = start + 2 * PI * i / k
        out.add(Circle(radius=radius).move_to(c0 + radius * np.array([np.cos(a), np.sin(a), 0]))
                .set_stroke(colors[i % len(colors)], width))
    out.add(Dot(c0, radius=0.07).set_fill(CHALK, 1))
    return out


# ------------------------------------------------------------------ 圖、覆蓋、樹
def _pt(p):
    p = np.asarray(p, float)
    return p if p.shape[-1] == 3 else np.r_[p, 0.0]


def graph_mob(pos, edges, vertex_color=CHALK, width=3.0, radius=0.07):
    pos = [_pt(p) for p in (pos.values() if isinstance(pos, dict) else pos)]
    E = VGroup(*[Line(pos[u], pos[v]).set_stroke(c, width) for u, v, c in edges])
    Vx = VGroup(*[Dot(p, radius=radius).set_fill(vertex_color, 1) for p in pos])
    g = VGroup(E, Vx)
    g.edge_mobs, g.vertex_mobs = E, Vx
    return g


def cover_graph(perms, radius=1.2, center=ORIGIN, colors=(A_COL, B_COL), width=3.0, vertex_color=CHALK, labels=False):
    """perms[g][v] = v 沿第 g 個生成元的邊走到的點。"""
    n = len(perms[0])
    c0 = np.asarray(center, float)
    ang = PI / 2 + 2 * PI * np.arange(n) / n
    P = [c0 + radius * np.array([np.cos(a), np.sin(a), 0.0]) for a in ang] if n > 1 else [c0.copy()]
    out, arrows = VGroup(), VGroup()
    for g, perm in enumerate(perms):
        col = colors[g % len(colors)]
        bend = (0.55 if g == 0 else -0.55) * (1 if n > 2 else 1.3)
        for v, w in enumerate(perm):
            if v == w:
                d = P[v] - c0
                d = d / (np.linalg.norm(d) + 1e-12) if n > 1 else np.array([0.0, 1.0, 0.0])
                rr = 0.2 + 0.08 * g
                loop = Circle(radius=rr).move_to(P[v] + d * (rr + 0.04)).set_stroke(col, width)
                out.add(loop)
                arrows.add(arrowhead(loop.get_center() + d * rr, np.cross([0, 0, 1], d)[:2], col, 0.12))
            else:
                arc = ArcBetweenPoints(P[v], P[w], angle=bend).set_stroke(col, width)
                out.add(arc)
                mid = arc.point_from_proportion(0.5)
                tan = arc.point_from_proportion(0.52) - arc.point_from_proportion(0.48)
                arrows.add(arrowhead(mid, tan[:2], col, 0.13))
    dots = VGroup(*[Dot(p, radius=0.08).set_fill(vertex_color, 1) for p in P])
    g = VGroup(out, arrows, dots)
    g.edge_mobs, g.arrow_mobs, g.vertex_mobs, g.positions = out, arrows, dots, P
    if labels:
        g.label_mobs = VGroup(*[Integer(i + 1).scale(0.45).set_color(BG).move_to(p) for i, p in enumerate(P)])
        g.add(g.label_mobs)
    return g


def tree_mob(depth=5, lam=0.47, scale=2.4, center=ORIGIN, width=4.0):
    c0 = np.asarray(center, float)
    out = VGroup()
    for w in H.tree_words(depth):
        if w:
            p, q = H.tree_pos(w[:-1], lam) * scale, H.tree_pos(w, lam) * scale
            k = len(w) - 1
            out.add(Line(c0 + np.r_[p, 0], c0 + np.r_[q, 0]).set_stroke(A_COL if abs(w[-1]) == 1 else B_COL,
                                                                        width * lam ** k + 0.6, opacity=0.4 + 0.6 * lam ** k))
    return out


def helix_cover(turns=3, radius=1.0, height=3.0, azim=-60.0, elev=15.0, center=ORIGIN, scale=1.0, color=SHEET, width=3.0):
    s = np.linspace(-0.15, turns + 0.15, 90 * (turns + 1))
    helix = np.c_[radius * np.cos(2 * PI * s), radius * np.sin(2 * PI * s), height * s / turns]
    t = np.linspace(0, 1, 120, endpoint=False)
    base = np.c_[radius * np.cos(2 * PI * t), radius * np.sin(2 * PI * t), -0.6 * height / turns + 0 * t]
    up = curve3d(helix, azim, elev, scale, center, color, width, closed=False)
    down = curve3d(base, azim, elev, scale, center, CHALK, width)
    g = VGroup(up, down)
    g.helix, g.base = up, down
    return g


def cover_stack(n=3, width=3.0, gap=0.55, center=ORIGIN, color=SHEET, base_color=CHALK):
    c0 = np.asarray(center, float)
    sheets = VGroup(*[Ellipse(width=width, height=0.5).move_to(c0 + UP * (gap * (k + 1) + 0.4)).set_stroke(color, 3)
                      for k in range(n)])
    base = Ellipse(width=width, height=0.5).move_to(c0 + DOWN * 0.6).set_stroke(base_color, 3)
    fibre = DashedLine(c0 + RIGHT * width / 2 + DOWN * 0.6, c0 + RIGHT * width / 2 + UP * (gap * n + 0.4)).set_stroke(GRID, 2)
    arrow = Arrow(c0 + UP * 0.25, c0 + DOWN * 0.3, buff=0, stroke_width=3).set_color(GRID)
    g = VGroup(sheets, base, fibre, arrow)
    g.sheets, g.base, g.fibre, g.arrow = sheets, base, fibre, arrow
    return g


# ------------------------------------------------------------------ Poincaré 圓盤
def geodesic(p, q, radius=3.0, center=ORIGIN, n=48):
    """單位圓上兩點 p、q（(x, y)）之間的測地線，放大 radius 倍。"""
    p, q = np.asarray(p, float), np.asarray(q, float)
    c0 = np.asarray(center, float)
    if abs(p[0] * q[1] - p[1] * q[0]) < 1e-9:                    # 過圓心：直徑
        pts = np.linspace(p, q, n)
    else:
        m = (p + q) / (1 + p @ q)                                 # 與單位圓正交的圓的圓心
        rr = np.linalg.norm(m - p)
        a0, a1 = np.arctan2(*(p - m)[::-1]), np.arctan2(*(q - m)[::-1])
        da = (a1 - a0 + PI) % (2 * PI) - PI
        pts = m + rr * np.c_[np.cos(a0 + da * np.linspace(0, 1, n)), np.sin(a0 + da * np.linspace(0, 1, n))]
    return VMobject().set_points_as_corners([c0 + np.r_[radius * x, 0] for x in pts])


def farey_mob(tris, radius=3.0, center=ORIGIN, color=CHALK, width=1.5, min_len=0.02):
    edges = {frozenset((t[i], t[(i + 1) % 3])) for t in tris for i in range(3)}
    out = VGroup()
    for e in edges:
        a, b = tuple(e)
        pa, pb = np.array(H.to_disk(a)), np.array(H.to_disk(b))
        if np.linalg.norm(pa - pb) * radius < min_len:
            continue
        out.add(geodesic(pa, pb, radius, center).set_stroke(color, width))
    out.add(Circle(radius=radius).move_to(center).set_stroke(GRID, 2))
    return out


# ------------------------------------------------------------------ 文字
def cycle_tex(p):
    cyc = [c for c in H._cycles(tuple(p)) if len(c) > 1]
    if not cyc:
        return "e"
    return "".join("(" + r"\,".join(str(i + 1) for i in c) + ")" for c in cyc)


def label_box(*parts, font_size=28, color=CHALK, frame=GRID):
    txt = mixed(*parts, font_size=font_size, color=color)
    box = SurroundingRectangle(txt, buff=0.18).set_stroke(frame, 1.5).set_fill("#1A2E27", 0.92)
    return VGroup(box, txt)
