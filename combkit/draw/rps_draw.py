# 由 combkit/tools/sync_from_etudiant.py 從 etudiant/topics/rps_delay 的 codes/utils/rps_draw.py 複製；請改那份再同步。
"""
rps_draw.py —— 猜拳＋環境＋延遲系列的調色盤與畫圖元件（ManimGL 1.7.2）

（相對路徑以 manim\\projects\\etudiant\\topics\\rps_delay\\codes\\ 為基準。）

調色盤「赤陶裁判」（背景 #1B1A17 暖炭黑，寫在 custom_config.yml）：
  S1      #E07A5F 赤陶    物種 1（石頭）、x_1
  S2      #F2CC8F 沙金    物種 2（布）、x_2
  S3      #81B29A 鼠尾草  物種 3（剪刀）、x_3（n > 3 時另有 S4 #C9ADA7 灰玫、S5 #8AB6D6 霧藍）
  ENV     #A48BE0 薰衣草  環境權重 w、會動的裁判；系列主色（PK.code_badge）
  HCON    #F4F1DE 奶油    守恆量 H、D 的「牆」、Lemma 3.2
  DELAY   #4EA8DE 鈷藍    延遲、歷史 x(t−τ)、歷史紙帶
  UNSTABLE #F25F8B 玫紅   右半平面的根、不穩定、邊界、反例、命運 A
  STABLE  #B5E48C 萊姆    左半平面的根、穩定、命運 B、「核對通過」
  GRID    #6B6560 暖灰    軸、格線、次要文字
  MUTED   #A39E93 淺暖灰  說明小字
規則：物種永遠用 S1/S2/S3（SPECIES[i]）；w 永遠 ENV；H 永遠 HCON；延遲永遠 DELAY；根依實部正負 UNSTABLE/STABLE。
收益矩陣的格子：正（列物種佔優勢）POS #D9825B 銅、負 NEG #5E86C1 石板藍，透明度隨 |值|。

元件：
  simplex(side, labels, names, n)：三角形單體（頂點 1 在上、2 右下、3 左下），回傳 VGroup；.poly 是三角形本身
  bary(tri, x)：重心座標 x（長度 3）→ 畫面點；bary_many(tri, X)：(m, 3) → (m, 3) 的點
  simplex_path(tri, X, color, width, max_pts)：軌道折線（自動抽樣 ≤ max_pts）
  nested_triangles(tri, eps_list, colors)：x_i ≥ ε 的同心三角形（Π 變換示意）
  line_axes(x_range, y_range, width, height)：一般座標軸（kac 同款）；curve(axes, xs, ys, color, width)
  log_axes(x_range, y_range, width, height, logx, logy, decades)：對數軸（10^k 標籤已加進 Axes 群組）；ax.lp(x, y) 把原始值換成畫面點
  plane_path(axes, P2, color, width)：(m, 2) 平面折線（Π 之後的 (y1, y2)）
  payoff_grid(M, cell, fmt, names)：收益矩陣熱格＋數字（.cells、.nums、.update_matrix(M)）
  wall_profile(u, n)：x_1 = u 時 D(x) 的最小值；wall_plot(axes, n, u_min, color)：D 的牆
  root_axes(re_range, im_range, width, height)：複數平面（虛軸加粗）；root_dots(ax, roots, radius)：依實部著色
  history_tape(length, tau_len, n_cells)：延遲的歷史紙帶（現在 t、過去 t−τ 兩個標記與連線）
  species_legend(names, n)：物種色點圖例；label_box(*parts)：圓角框混排文字
"""
from __future__ import annotations

import math

import numpy as np
from manimlib import *

from combkit.draw.styles import mixed, zh

BG = "#1B1A17"
S1, S2, S3, S4, S5 = "#E07A5F", "#F2CC8F", "#81B29A", "#C9ADA7", "#8AB6D6"
SPECIES = [S1, S2, S3, S4, S5]
ENV = "#A48BE0"
HCON = "#F4F1DE"
DELAY = "#4EA8DE"
UNSTABLE = "#F25F8B"
STABLE = "#B5E48C"
GRID = "#6B6560"
MUTED = "#A39E93"
POS, NEG = "#D9825B", "#5E86C1"
BOX_FILL = "#26241F"
PALETTE = dict(S1=S1, S2=S2, S3=S3, S4=S4, S5=S5, ENV=ENV, HCON=HCON, DELAY=DELAY, UNSTABLE=UNSTABLE,
               STABLE=STABLE, GRID=GRID, MUTED=MUTED, POS=POS, NEG=NEG, BG=BG)
NAMES3 = ("石頭", "布", "剪刀")


# --------------------------------------------------------------------- 單體
def simplex(side=3.0, labels=True, names=None, n=3, stroke=GRID, label_size=22):
    """三角形單體。頂點 1 在上、2 右下、3 左下（物種 i 的頂點 = 只剩物種 i）。回傳 VGroup(poly, dots, labels)；.poly。"""
    h = side * math.sqrt(3) / 2
    verts = [np.array([0, 2 * h / 3, 0]), np.array([side / 2, -h / 3, 0]), np.array([-side / 2, -h / 3, 0])]
    poly = Polygon(*verts).set_stroke(stroke, 2.5).set_fill(BG, 0)
    dots = VGroup(*[Dot(v, radius=0.07).set_fill(SPECIES[i], 1).set_stroke(width=0) for i, v in enumerate(verts)])
    g = VGroup(poly, dots)
    if labels:
        names = names or [str(i + 1) for i in range(3)]
        dirs = [UP, DR, DL]
        labs = VGroup(*[zh(names[i], font_size=label_size, color=SPECIES[i]).next_to(verts[i], dirs[i], buff=0.12)
                        for i in range(3)])
        g.add(labs)
    g.poly = poly
    return g


def _verts(tri):
    poly = tri.poly if hasattr(tri, "poly") else tri
    return np.array(poly.get_vertices()[:3])


def bary(tri, x):
    """重心座標 → 畫面點（跟著三角形的平移、縮放走）。"""
    x = np.asarray(x, float)
    return (x / x.sum()) @ _verts(tri)


def bary_many(tri, X):
    X = np.asarray(X, float)
    return (X / X.sum(1, keepdims=True)) @ _verts(tri)


def simplex_path(tri, X, color=HCON, width=2.5, max_pts=600):
    """單體上的軌道折線。X 形狀 (m, 3)。"""
    X = np.asarray(X, float)
    if len(X) > max_pts:
        X = X[np.linspace(0, len(X) - 1, max_pts).astype(int)]
    return VMobject().set_points_as_corners(bary_many(tri, X)).set_stroke(color, width)


def nested_triangles(tri, eps_list=(0.02, 0.08, 0.16, 0.24), colors=None, width=2.0):
    """x_i ≥ ε 的同心三角形（ε 越小越貼邊）。回傳 VGroup。"""
    colors = colors or [interpolate_color(UNSTABLE, HCON, k / max(1, len(eps_list) - 1)) for k in range(len(eps_list))]
    out = VGroup()
    for e, c in zip(eps_list, colors):
        a, b = 1 - 2 * e, e
        pts = [bary(tri, [a, b, b]), bary(tri, [b, a, b]), bary(tri, [b, b, a])]
        out.add(Polygon(*pts).set_stroke(c, width).set_fill(opacity=0))
    return out


def nested_triangle_points(eps, m=120):
    """x_i ≥ ε 三角形邊上的 3m 個重心座標點（給 Π 的像用）。"""
    a, b = 1 - 2 * eps, eps
    V = np.array([[a, b, b], [b, a, b], [b, b, a], [a, b, b]])
    return np.concatenate([np.linspace(V[k], V[k + 1], m, endpoint=False) for k in range(3)] + [V[:1]])


# --------------------------------------------------------------------- 座標軸與曲線
def line_axes(x_range=(-3, 3, 1), y_range=(0, 1, 0.5), width=9.0, height=4.0):
    return Axes(x_range=list(x_range), y_range=list(y_range), width=width, height=height,
                axis_config={"include_tip": False, "stroke_width": 2, "stroke_color": GRID})


def curve(axes, xs, ys, color=HCON, width=3.0, max_pts=500):
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    if len(xs) > max_pts:
        idx = np.linspace(0, len(xs) - 1, max_pts).astype(int)
        xs, ys = xs[idx], ys[idx]
    return VMobject().set_points_as_corners([axes.c2p(x, y) for x, y in zip(xs, ys)]).set_stroke(color, width)


def plane_path(axes, P2, color=HCON, width=2.5, max_pts=600):
    P2 = np.asarray(P2, float)
    if len(P2) > max_pts:
        P2 = P2[np.linspace(0, len(P2) - 1, max_pts).astype(int)]
    return VMobject().set_points_as_corners([axes.c2p(a, b) for a, b in P2]).set_stroke(color, width)


def log_axes(x_range=(0, 1, 0.25), y_range=(-4, 0, 1), width=6.0, height=3.5, logx=False, logy=True,
             label_size=20, decades=True):
    """
    對數座標軸。對數那一軸的 range 用 log10（例如 y_range=(-4, 0, 1) 表示 10⁻⁴..1）。
    回傳 Axes，附 ax.lp(x, y)：原始值 → 畫面點；ax.tick_labels：10^k 標籤（decades=True 時）。
    """
    ax = line_axes(x_range, y_range, width, height)
    tx = (lambda v: math.log10(v)) if logx else (lambda v: v)
    ty = (lambda v: math.log10(v)) if logy else (lambda v: v)
    ax.lp = lambda x, y: ax.c2p(tx(x), ty(y))
    labs = VGroup()
    if decades:
        if logy:
            for k in range(int(math.ceil(y_range[0])), int(math.floor(y_range[1])) + 1):
                labs.add(Tex(f"10^{{{k}}}", font_size=label_size).set_color(MUTED).next_to(ax.c2p(x_range[0], k), LEFT, buff=0.1))
        if logx:
            for k in range(int(math.ceil(x_range[0])), int(math.floor(x_range[1])) + 1):
                labs.add(Tex(f"10^{{{k}}}", font_size=label_size).set_color(MUTED).next_to(ax.c2p(k, y_range[0]), DOWN, buff=0.1))
    ax.add(labs)                                      # 標籤放進 Axes 群組，跟著 move_to 一起動
    ax.tick_labels = labs
    return ax


# --------------------------------------------------------------------- 收益矩陣
def payoff_grid(M, cell=1.0, fmt="{:+.2f}", names=None, font_size=22, vmax=1.2):
    """
    收益矩陣熱格：正值 POS（列物種佔優勢）、負值 NEG，透明度隨 |值|/vmax；格中數字。
    回傳 VGroup(cells, nums, row_chips, col_chips)；.cells[i][j]、.nums[i][j]；.update_matrix(M2) 改顏色與數字。
    """
    M = np.asarray(M, float)
    n = len(M)
    cells, nums = VGroup(), VGroup()
    for i in range(n):
        rc, rn = VGroup(), VGroup()
        for j in range(n):
            sq = Square(side_length=cell).set_stroke(GRID, 1.5)
            sq.move_to(np.array([(j - (n - 1) / 2) * cell, ((n - 1) / 2 - i) * cell, 0]))
            rc.add(sq)
            t = Text(fmt.format(M[i, j]) if i != j else "0", font_size=font_size).move_to(sq)
            rn.add(t)
        cells.add(rc); nums.add(rn)
    rows = VGroup(*[Dot(radius=0.09).set_fill(SPECIES[i], 1).set_stroke(width=0)
                    .next_to(cells[i][0], LEFT, buff=0.18) for i in range(n)])
    cols = VGroup(*[Dot(radius=0.09).set_fill(SPECIES[j], 1).set_stroke(width=0)
                    .next_to(cells[0][j], UP, buff=0.18) for j in range(n)])
    g = VGroup(cells, nums, rows, cols)
    g.cells, g.nums = cells, nums

    def update_matrix(M2, fmt_=fmt):
        M2 = np.asarray(M2, float)
        for i in range(n):
            for j in range(n):
                v = M2[i, j]
                cells[i][j].set_fill(POS if v > 0 else NEG, min(0.85, abs(v) / vmax * 0.85) if i != j else 0)
                if i != j:
                    old = nums[i][j]
                    new = Text(fmt_.format(v), font_size=font_size).move_to(old)
                    new.set_color(HCON)
                    old.become(new)
        return g
    g.update_matrix = update_matrix
    update_matrix(M)
    nums.set_color(HCON)
    return g


# --------------------------------------------------------------------- D 的牆
def wall_profile(u, n=3):
    """x_1 = u 時 D(x) = Σ log(1/x_i) 的最小值（其餘均分）：−log u − (n−1) log((1−u)/(n−1))。"""
    u = np.asarray(u, float)
    return -np.log(u) - (n - 1) * np.log((1 - u) / (n - 1))


def wall_plot(axes, n=3, u_min=0.004, u_max=0.97, color=HCON, width=3.0):
    u = np.geomspace(u_min, u_max, 300)
    return curve(axes, u, wall_profile(u, n), color, width)


# --------------------------------------------------------------------- 特徵根
def root_axes(re_range=(-0.6, 0.6, 0.2), im_range=(-2.0, 2.0, 1.0), width=5.0, height=4.5):
    """複數平面：虛軸（穩定界線）加粗、玫紅虛線右側是不穩定區。回傳 Axes（.imag_line）。"""
    ax = line_axes(re_range, im_range, width, height)
    line = DashedLine(ax.c2p(0, im_range[0]), ax.c2p(0, im_range[1]), dash_length=0.08).set_stroke(UNSTABLE, 2.5)
    ax.add(line)
    ax.imag_line = line
    return ax


def root_dots(ax, roots, radius=0.07, clip=True):
    """依實部著色的根（UNSTABLE：Re > 0；STABLE：Re < 0）。roots 是複數陣列（畫的座標就是 (Re, Im)）。"""
    xr, yr = ax.x_range, ax.y_range
    g = VGroup()
    for z in np.atleast_1d(roots):
        if clip and not (xr[0] <= z.real <= xr[1] and yr[0] <= z.imag <= yr[1]):
            continue
        g.add(Dot(ax.c2p(z.real, z.imag), radius=radius).set_fill(UNSTABLE if z.real > 0 else STABLE, 1).set_stroke(BG, 1))
    return g


# --------------------------------------------------------------------- 延遲的歷史紙帶
def history_tape(length=8.0, tau_len=2.5, n_cells=32, height=0.42, color=DELAY):
    """
    歷史紙帶：橫向一格一格的「記憶」，右端是現在 t，往左 tau_len 是 t − τ；兩個標記用弧線連起來。
    回傳 VGroup(cells, window, now_mark, past_mark, arc)；.window 是 [t−τ, t] 的半透明鈷藍框。
    """
    w = length / n_cells
    cells = VGroup(*[Rectangle(width=w, height=height).set_stroke(GRID, 1).set_fill(color, 0.08 + 0.5 * k / n_cells)
                     .move_to(np.array([-length / 2 + (k + 0.5) * w, 0, 0])) for k in range(n_cells)])
    x_now, x_past = length / 2, length / 2 - tau_len
    window = Rectangle(width=tau_len, height=height + 0.14).set_stroke(color, 2.5).set_fill(color, 0.12)
    window.move_to(np.array([(x_now + x_past) / 2, 0, 0]))
    now_mark = Triangle(fill_opacity=1).scale(0.12).rotate(PI).set_fill(HCON, 1).set_stroke(width=0)
    now_mark.move_to(np.array([x_now, height / 2 + 0.2, 0]))
    past_mark = Triangle(fill_opacity=1).scale(0.12).rotate(PI).set_fill(color, 1).set_stroke(width=0)
    past_mark.move_to(np.array([x_past, height / 2 + 0.2, 0]))
    arc = ArcBetweenPoints(np.array([x_past, height / 2 + 0.38, 0]), np.array([x_now, height / 2 + 0.38, 0]),
                           angle=-PI / 3).set_stroke(color, 2.5)
    g = VGroup(cells, window, now_mark, past_mark, arc)
    g.window = window
    return g


# --------------------------------------------------------------------- 雜項
def species_legend(names=NAMES3, n=3, font_size=22):
    items = VGroup()
    for i in range(n):
        items.add(VGroup(Dot(radius=0.08).set_fill(SPECIES[i], 1).set_stroke(width=0),
                         zh(names[i] if names and i < len(names) else str(i + 1), font_size=font_size, color=SPECIES[i])
                         ).arrange(RIGHT, buff=0.12))
    return items.arrange(RIGHT, buff=0.4)


def label_box(*parts, font_size=28, color=WHITE, frame=GRID):
    txt = mixed(*parts, font_size=font_size, color=color)
    box = SurroundingRectangle(txt, buff=0.18).set_stroke(frame, 1.5).set_fill(BOX_FILL, 0.9)
    return VGroup(box, txt)
