"""
gillis_turn_draw.py（由 gillis_walk 的 codes\\utils\\gillis_draw.py 同步） —— Gillis (1960)〈A random walk problem〉動畫（G01–G08）的 ManimGL 畫圖元件（ManimGL 1.7.2）。

（本檔的相對路徑以 manim\\projects\\gillis_walk\\codes 為基準。）
只畫圖；數字由 utils/gillis.py 算。格子、熱度格、布里淵區借 combkit.draw.lattice_draw（LD），
plot_axes、tex_table、number_line 借 combkit.draw.walk_draw（WD）；勘誤框用本檔的 erratum_box
（標題「原文印錯」；WD.erratum_box 的「書上筆誤」不適用於論文）。中文標籤由呼叫端傳（styles.zh／mixed）。

座標：格點 (x, y) 畫在 origin + cell·(x, y)（同 LD.lat_point）。方向索引照 gillis.DIRS：0 東、1 北、2 西、3 南；右轉＝索引 −1。
顏色（講義的 pgfplots 圖用同一組）：WALKER 綠、RIGHT_C 橘（右轉）、LEFT_C 藍（左轉）、HOME 紅（原點）、H_STEP 黃（橫步）、V_STEP 青（直步）。

    walker(point, d, size=0.22, color=WALKER)       細長三角形小車（長 size、寬 0.6·size，中心在 point），尖端朝方向 d
    home_marker(point, r=0.13)                       原點：紅色空心圓
    hv_path(points, cell, origin, width=4)           足跡：橫步黃、直步青（VGroup，每步一條 Line，可逐條 ShowCreation）
    turn_path_mob(points, turns, cell, origin)       足跡＋每個轉角一個小點（右轉橘、左轉藍）→ VGroup(path, dots)
    turn_flash(point, right, r=0.18)                 轉彎時的閃光圈（右轉橘、左轉藍）
    four_starts(cell, origin, font_size=26)          原點＋四支箭頭（第 1 步四方向各 ¼；標籤貼在箭頭尖端外側）
    arrival_star(cell, origin, labels=True)          一個格點＋四支「進來」的箭頭，依論文順序 C1（從西往東）、C2（從東往西）、
                                                     C3（從南往北）、C4（從北往南）→ VGroup(center, arrows, labels)；標籤在箭尾外側
    sign_tiles(signs, size=0.42, font_size=28)       一排 ± 方塊（+1 橘、−1 藍）
    cloud(dist, cell=None, origin=ORIGIN, vmax=None, size=2.4, fill_gaps=True)
                                                     位置分布的熱度格（LD.heat_cells；vmax 預設取最大值）。cell=None 時由 size
                                                     （整片的邊長）決定格寬；fill_gaps：x、y 的奇偶各自固定時（轉彎走路必然如此）
                                                     每格畫成 2×2，不留棋盤空隙
    route_thumb(points, cell, origin)                回家路線縮圖：足跡＋原點
    meter(value, vmax, label=None, width=3.0, num_decimals=4)
                                                     計量條：外框＋填色條＋數字（同 wastlund 的亮度計）
    legendre_curve(axes, n, nu)                      在 axes 上畫 θ ↦ P_n(1 + 2ν²cos²θ)（θ ∈ [0, 2π]）
    hline(axes, y, x0, x1, color)                    axes 上的水平虛線（平均值、漸近值）
    mirror_line(cell, origin, half=3)                沿對角線 y = x 的鏡子（虛線）
    erratum_box(where, wrong_tex, right_tex, width=5.6, font_size=30)
                                                     勘誤框：標題「原文印錯　where」，錯式紅色劃線 ⇒ 正式綠色（Tex 內不放中文）
"""
import numpy as np
from manimlib import *

from combkit.draw import lattice_draw as LD
from combkit.draw.styles import zh
from combkit.draw.walk_draw import RIGHT_COLOR, WRONG_COLOR

WALKER = "#2E9B4F"
RIGHT_C = "#E07A1F"
LEFT_C = "#2F6FCF"
HOME = "#C8323C"
H_STEP = YELLOW
V_STEP = TEAL
MUTED = GREY_B

_UNIT = [RIGHT, UP, LEFT, DOWN]


def _pt(p, cell, origin):
    return LD.lat_point(p[0], p[1], cell, origin)


def walker(point, d, size=0.22, color=WALKER):
    tri = Polygon(0.5 * size * RIGHT, 0.5 * size * LEFT + 0.3 * size * UP, 0.5 * size * LEFT + 0.3 * size * DOWN)
    tri.set_fill(color, 1).set_stroke(WHITE, 1.5)
    tri.rotate(d * PI / 2, about_point=ORIGIN)   # 尖端先朝東（d=0），再逆時針轉 d·90°
    return tri.shift(np.array(point, dtype=float))


def home_marker(point, r=0.13):
    return Circle(radius=r).move_to(point).set_stroke(HOME, 4)


def hv_path(points, cell=0.3, origin=ORIGIN, width=4):
    g = VGroup()
    for a, b in zip(points[:-1], points[1:]):
        color = H_STEP if a[1] == b[1] else V_STEP
        g.add(Line(_pt(a, cell, origin), _pt(b, cell, origin)).set_stroke(color, width))
    return g


def turn_path_mob(points, turns, cell=0.3, origin=ORIGIN, width=4, r=0.045):
    path = hv_path(points, cell, origin, width)
    dots = VGroup(*[Dot(_pt(points[j + 1], cell, origin), radius=r).set_fill(RIGHT_C if t == 1 else LEFT_C, 1)
                    for j, t in enumerate(turns)])
    return VGroup(path, dots)


def turn_flash(point, right, r=0.18):
    return Circle(radius=r).move_to(point).set_stroke(RIGHT_C if right else LEFT_C, 5)


def four_starts(cell=0.8, origin=ORIGIN, font_size=26):
    o = np.array(origin, dtype=float)
    arrows = VGroup(*[Arrow(o, o + cell * u, buff=0.1).set_color(WALKER) for u in _UNIT])
    labels = VGroup(*[Tex(r"\frac{1}{4}", font_size=font_size).next_to(a.get_end(), u, buff=0.08)
                      for a, u in zip(arrows, _UNIT)])
    return VGroup(Dot(o, radius=0.07), arrows, labels)


def arrival_star(cell=1.0, origin=ORIGIN, labels=True, font_size=30):
    o = np.array(origin, dtype=float)
    center = Dot(o, radius=0.09).set_fill(WHITE, 1)
    srcs = [LEFT, RIGHT, DOWN, UP]                       # C1..C4 的出發點方向（論文順序：往東、西、北、南）
    arrows = VGroup(*[Arrow(o + cell * s, o, buff=0.12).set_color(H_STEP if k < 2 else V_STEP)
                      for k, s in enumerate(srcs)])
    g = VGroup(center, arrows)
    if labels:
        labs = VGroup(*[Tex(f"C_{k + 1}", font_size=font_size).next_to(a.get_start(), s, buff=0.1)
                        for k, (a, s) in enumerate(zip(arrows, srcs))])
        g.add(labs)
    return g


def sign_tiles(signs, size=0.42, font_size=28):
    g = VGroup()
    for s in signs:
        sq = Square(side_length=size).set_fill(RIGHT_C if s > 0 else LEFT_C, 0.85).set_stroke(WHITE, 1)
        t = Tex("+" if s > 0 else "-", font_size=font_size).move_to(sq)
        g.add(VGroup(sq, t))
    return g.arrange(RIGHT, buff=0.06)


def cloud(dist, cell=None, origin=ORIGIN, vmax=None, size=2.4, fill_gaps=True):
    vmax = max(dist.values()) if vmax is None else vmax
    xs = [k[0] for k in dist]
    ys = [k[1] for k in dist]
    g = 2 if fill_gaps and len({x % 2 for x in xs}) == 1 and len({y % 2 for y in ys}) == 1 else 1
    if cell is None:
        cell = size / (max(max(xs) - min(xs), max(ys) - min(ys)) + g)
    vals = {(x / g, y / g): v for (x, y), v in dist.items()}   # lat_point(x/g, y/g, g·cell) = x·cell
    return LD.heat_cells(vals, cell=g * cell, origin=origin, vmax=vmax)


def route_thumb(points, cell=0.18, origin=ORIGIN, width=3):
    return VGroup(hv_path(points, cell, origin, width), home_marker(_pt((0, 0), cell, origin), r=0.07))


def meter(value, vmax, label=None, width=3.0, height=0.22, color=WALKER, num_decimals=4, font_size=30):
    frame = Rectangle(width=width, height=height).set_stroke(GREY_B, 2)
    frac = max(0.0, min(1.0, value / vmax))
    bar = Rectangle(width=max(1e-3, width * frac), height=height).set_fill(color, 0.85).set_stroke(width=0)
    bar.align_to(frame, LEFT)
    num = DecimalNumber(value, num_decimal_places=num_decimals, font_size=font_size).next_to(frame, RIGHT, buff=0.2)
    g = VGroup(frame, bar, num)
    if label is not None:
        label.next_to(frame, LEFT, buff=0.2)
        g.add(label)
    return g


def _legendre(n, x):
    p0, p1 = np.ones_like(x), x
    if n == 0:
        return p0
    for k in range(1, n):
        p0, p1 = p1, ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
    return p1


def legendre_curve(axes, n, nu, color=YELLOW, width=3):
    th = np.linspace(0, 2 * PI, 241)
    ys = _legendre(n, 1 + 2 * nu * nu * np.cos(th) ** 2)
    pts = [axes.c2p(t, y) for t, y in zip(th, ys)]
    return VMobject().set_points_smoothly(pts).set_stroke(color, width)


def hline(axes, y, x0, x1, color=RED, width=2.5):
    return DashedLine(axes.c2p(x0, y), axes.c2p(x1, y), dash_length=0.1).set_stroke(color, width)


def mirror_line(cell=0.5, origin=ORIGIN, half=3):
    return DashedLine(_pt((-half, -half), cell, origin), _pt((half, half), cell, origin), dash_length=0.12).set_stroke(GREY_A, 2)


def erratum_box(where, wrong_tex, right_tex, width=5.6, font_size=30, kind="原文印錯"):
    """同 WD.erratum_box 的樣子，但標題是「原文印錯」（這是論文，不是書）；漏寫條件之類用 kind="原文漏寫"。wrong_tex／right_tex 只放數學，不放中文。"""
    title = zh(kind + "　" + where, font_size=font_size * 0.8, color=WRONG_COLOR)
    wrong = Tex(wrong_tex, font_size=font_size).set_color(WRONG_COLOR)
    strike = Line(wrong.get_left(), wrong.get_right()).set_stroke(WRONG_COLOR, 3)
    arrow = Tex(r"\Rightarrow", font_size=font_size)
    right = Tex(right_tex, font_size=font_size).set_color(RIGHT_COLOR)
    row = VGroup(VGroup(wrong, strike), arrow, right).arrange(RIGHT, buff=0.3)
    body = VGroup(title, row).arrange(DOWN, buff=0.25)
    if body.get_width() > width - 0.4:
        body.set_width(width - 0.4)
    frame = RoundedRectangle(width=max(width, body.get_width() + 0.4), height=body.get_height() + 0.45,
                             corner_radius=0.12).set_stroke(WRONG_COLOR, 2).set_fill(BLACK, 0.6)
    frame.move_to(body)
    return VGroup(frame, body)
