# 由 combkit/tools/sync_from_walk017.py 從 walk017 專案的 codes/utils/rnt_draw.py 複製；請改 walk017 那份再同步。
"""
rnt_draw.py —— 延伸篇（跑-轉粒子，arXiv:2012.02900）的畫圖元件（ManimGL）。數學在 rnt.py（先算、再畫）；座標軸、表格、筆誤框用 walk_draw。

放置方式：元件都用「原點 origin＋單位長 ux、uy」或 walk_draw.plot_axes 的 Axes 直接排好，不要事後 .scale()（線寬不會跟著縮）。
顏色（照原文 Fig. 1、Fig. 3）：R_COLOR 紅＝右行粒子 φ（σ = +1）、L_COLOR 藍＝左行粒子 ψ（σ = −1）、SUM_COLOR 白＝R + L、
      POT_COLOR 灰＝位能碗、RHO_COLOR 金＝密度場 ρ（直線）、NU_COLOR 青＝極性場 ν（波浪線）、EPR_COLOR 橘＝熵產生、NEG_COLOR 紫＝σ < 0 的區域。

    bowl(k=1, xmax=1.6, ux=2.0, uy=1.2, origin)        V = kx²/2 的碗（≤ 60 點）＋底線 → VGroup(碗, 底線)；bowl_point(x, k, ux, uy, origin) 碗上的點
    particle(sigma, radius=0.13)                       紅／藍圓點＋白色小箭頭（右行朝右）→ VGroup(圓, 箭頭)
    particle_on_bowl(x, sigma, k, ux, uy, origin)      放在碗上 x 處（圓心在碗面上方 radius）
    spacetime_strip(t, x, s, ut, ux, origin, max_pts=120)
                                                       時空軌跡帶：橫軸時間、縱軸位置；每段「跑」一條折線，紅＝右行、藍＝左行；
                                                       全部最多 max_pts 個點（rnt.trajectory 的輸出直接丟進來）→ VGroup(段們)
    strip_axes(T, xmax, ut, ux, origin)                配套的時間軸＋位置軸（無數字；數字自己用 Tex 加）
    wavy_line(start, end, amp=0.07, waves=5)           波浪線（ν 的傳播子，≤ 40 點）；prop_line(kind, start, end) kind = 'rho' 直線、'nu' 波浪線
    hermite_ladder(nmax=6, dx=1.0, origin, labels=True, font_size=26)
                                                       Hermite 指標的梯子：n = 0..nmax 的節點（偶數 ρ 金、奇數 ν 青），相鄰節點之間是頂點箭頭
                                                       → VGroup(節點們, 標籤們, 箭頭們)；ladder_node(lad, n)、ladder_arrow(lad, n)（n → n+1 那支）
    poly(ax, xs, ys, color, stroke_width=3)            Axes 上的折線（抽到 ≤ 60 點）
    hist_bars(ax, edges, heights, color, opacity=0.45) 直方圖長條（≤ 60 根）；hist_vs_curve(ax, edges, heights, xs, ys, bar_color, curve_color)
    density_epr_panel(x, p_phi, p_psi, sig_phi, sig_psi, width, h_top, h_bot, origin, p_max, s_min, s_max)
                                                       上：P_φ（紅）、P_ψ（藍）、和（白）；下：σ_φ（紅）、σ_ψ（藍）與零線，σ_φ < 0 的 x 區間塗紫
                                                       → VGroup(上 Axes, 下 Axes, 曲線們, 零線, 負區)（陣列由 rnt 算；刻度數字自己加）

    erratum_box(where, wrong_tex, right_tex, width=5.6)  「原文筆誤」框（第一行 where，例如「(F.3)，p. 17」；第二行 錯（紅、刪除線）→ 對（綠））
    plot_axes、tex_table                               就是 walk_draw 的同名函式（方便只 import 本檔）

注意：Tex 的 color= 參數無效，一律 .set_color()；同一個 play 不要同時動畫父物件與它的子物件。
"""
import numpy as np
from manimlib import *

from combkit.draw.styles import zh

try:                                    # walk017：utils 套件；combkit：combkit.draw 套件
    from . import walk_draw as WD
except ImportError:
    import walk_draw as WD

R_COLOR = "#E8505B"
L_COLOR = "#4A90D9"
SUM_COLOR = WHITE
POT_COLOR = GREY_B
RHO_COLOR = "#F2C14E"
NU_COLOR = TEAL_C
EPR_COLOR = ORANGE
NEG_COLOR = PURPLE_B
plot_axes = WD.plot_axes
tex_table = WD.tex_table


def erratum_box(where: str, wrong_tex: str, right_tex: str, width: float = 5.6, font_size: float = 30) -> VGroup:
    """「原文筆誤」框（walk_draw.erratum_box 的論文版，標題寫「原文筆誤」不是「書上筆誤」）。"""
    box = WD.erratum_box(where, wrong_tex, right_tex, width, font_size)
    old = box[1][0]
    new = zh("原文筆誤　" + where, font_size=font_size * 0.8, color=WD.WRONG_COLOR).move_to(old)
    box[1].replace_submobject(0, new)
    return box


def _sub(n: int, m: int) -> np.ndarray:
    """從 n 個點裡平均抽 ≤ m 個（含頭尾）的索引。"""
    if n <= m:
        return np.arange(n)
    return np.unique(np.linspace(0, n - 1, m).round().astype(int))


# ---------------------------------------------------------------- 碗與粒子
def bowl_point(x: float, k: float = 1.0, ux: float = 2.0, uy: float = 1.2, origin=ORIGIN) -> np.ndarray:
    return np.array(origin) + x * ux * RIGHT + 0.5 * k * x * x * uy * UP


def bowl(k: float = 1.0, xmax: float = 1.6, ux: float = 2.0, uy: float = 1.2, origin=ORIGIN,
         color=POT_COLOR, stroke_width: float = 4) -> VGroup:
    xs = np.linspace(-xmax, xmax, 60)
    c = VMobject().set_points_smoothly([bowl_point(x, k, ux, uy, origin) for x in xs]).set_stroke(color, stroke_width)
    base = Line(np.array(origin) + xmax * ux * LEFT, np.array(origin) + xmax * ux * RIGHT).set_stroke(GREY_D, 2)
    return VGroup(c, base)


def particle(sigma: int = 1, radius: float = 0.13) -> VGroup:
    color = R_COLOR if sigma > 0 else L_COLOR
    disk = Circle(radius=radius).set_fill(color, 1.0).set_stroke(WHITE, 1.5)
    d = RIGHT if sigma > 0 else LEFT
    arr = Arrow(ORIGIN, 1.6 * radius * d, buff=0, stroke_width=3, max_tip_length_to_length_ratio=0.45).set_color(WHITE)
    arr.move_to(disk.get_center())
    return VGroup(disk, arr)


def particle_on_bowl(x: float, sigma: int = 1, k: float = 1.0, ux: float = 2.0, uy: float = 1.2, origin=ORIGIN,
                     radius: float = 0.13) -> VGroup:
    p = particle(sigma, radius)
    p.move_to(bowl_point(x, k, ux, uy, origin) + radius * UP)
    return p


# ---------------------------------------------------------------- 時空軌跡帶
def strip_axes(T: float, xmax: float, ut: float = 0.8, ux: float = 1.0, origin=ORIGIN, color=GREY_B) -> VGroup:
    o = np.array(origin)
    tax = Arrow(o, o + (T * ut + 0.3) * RIGHT, buff=0, stroke_width=2).set_color(color)
    xax = Line(o + xmax * ux * DOWN, o + xmax * ux * UP).set_stroke(color, 2)
    return VGroup(tax, xax)


def spacetime_strip(t, x, s, ut: float = 0.8, ux: float = 1.0, origin=ORIGIN, max_pts: int = 120,
                    stroke_width: float = 3) -> VGroup:
    """t、x、s 是等長陣列（rnt.trajectory 的 t、x、s）。每段同號的「跑」一條折線。"""
    t, x, s = np.asarray(t), np.asarray(x), np.asarray(s)
    idx = _sub(len(t), max_pts)
    o = np.array(origin)
    cut = np.nonzero(np.diff(s) != 0)[0]                  # 轉向發生在 cut[i] 與 cut[i]+1 之間
    bounds = [0] + list(cut + 1) + [len(t)]
    segs = VGroup()
    for a, b in zip(bounds[:-1], bounds[1:]):
        ii = [i for i in idx if a <= i < b]
        ii = sorted(set([a] + ii + [b - 1] + ([b] if b < len(t) else [])))
        pts = [o + t[i] * ut * RIGHT + x[i] * ux * UP for i in ii]
        if len(pts) < 2:
            pts = pts + [pts[-1] + 1e-3 * RIGHT]
        seg = VMobject().set_points_as_corners(pts).set_stroke(R_COLOR if s[a] > 0 else L_COLOR, stroke_width)
        segs.add(seg)
    return segs


# ---------------------------------------------------------------- 傳播子與梯子
def wavy_line(start, end, amp: float = 0.07, waves: int = 5, color=NU_COLOR, stroke_width: float = 3) -> VMobject:
    start, end = np.array(start, float), np.array(end, float)
    d = end - start
    n = np.array([-d[1], d[0], 0.0]) / max(np.linalg.norm(d), 1e-9)
    ss = np.linspace(0, 1, 40)
    pts = [start + u * d + amp * np.sin(2 * np.pi * waves * u) * n for u in ss]
    return VMobject().set_points_smoothly(pts).set_stroke(color, stroke_width)


def prop_line(kind: str, start, end, stroke_width: float = 3) -> VMobject:
    if kind == "nu":
        return wavy_line(start, end, stroke_width=stroke_width)
    return Line(start, end).set_stroke(RHO_COLOR, stroke_width)


def hermite_ladder(nmax: int = 6, dx: float = 1.0, origin=ORIGIN, labels: bool = True, font_size: float = 26,
                   radius: float = 0.16) -> VGroup:
    o = np.array(origin)
    nodes, labs, arrows = VGroup(), VGroup(), VGroup()
    for n in range(nmax + 1):
        c = RHO_COLOR if n % 2 == 0 else NU_COLOR
        dot = Circle(radius=radius).set_fill(c, 0.9).set_stroke(WHITE, 1.5).move_to(o + n * dx * RIGHT)
        nodes.add(dot)
        if labels:
            lab = Tex((r"\rho_{%d}" if n % 2 == 0 else r"\nu_{%d}") % n, font_size=font_size).set_color(c)
            lab.next_to(dot, DOWN, buff=0.15)
            labs.add(lab)
    for n in range(nmax):
        a = Arrow(nodes[n].get_right(), nodes[n + 1].get_left(), buff=0.05, stroke_width=3,
                  max_tip_length_to_length_ratio=0.25).set_color(GREY_A)
        arrows.add(a)
    return VGroup(nodes, labs, arrows)


def ladder_node(lad: VGroup, n: int):
    return lad[0][n]


def ladder_arrow(lad: VGroup, n: int):
    return lad[2][n]


# ---------------------------------------------------------------- 曲線、直方圖、雙軸圖
def poly(ax: Axes, xs, ys, color=WHITE, stroke_width: float = 3, max_pts: int = 60) -> VMobject:
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    idx = _sub(len(xs), max_pts)
    return VMobject().set_points_as_corners([ax.c2p(xs[i], ys[i]) for i in idx]).set_stroke(color, stroke_width)


def hist_bars(ax: Axes, edges, heights, color=BLUE_C, opacity: float = 0.45) -> VGroup:
    edges, heights = np.asarray(edges, float), np.asarray(heights, float)
    assert len(heights) <= 60, "長條最多 60 根"
    bars = VGroup()
    for a, b, h in zip(edges[:-1], edges[1:], heights):
        p0, p1 = ax.c2p(a, 0), ax.c2p(b, h)
        r = Rectangle(width=max(p1[0] - p0[0], 1e-3), height=max(p1[1] - p0[1], 1e-3))
        r.set_fill(color, opacity).set_stroke(color, 1)
        r.move_to((p0 + p1) / 2)
        bars.add(r)
    return bars


def hist_vs_curve(ax: Axes, edges, heights, xs, ys, bar_color=BLUE_C, curve_color=ORANGE) -> VGroup:
    return VGroup(hist_bars(ax, edges, heights, bar_color), poly(ax, xs, ys, curve_color, 4))


def density_epr_panel(x, p_phi, p_psi, sig_phi, sig_psi, width: float = 6.0, h_top: float = 2.2, h_bot: float = 2.2,
                      origin=ORIGIN, p_max: float = 1.0, s_min: float = -2.0, s_max: float = 10.0, gap: float = 0.35) -> VGroup:
    """x 與四條陣列等長。s_min／s_max：下圖縱軸範圍（σ 很大的地方會被裁掉，畫前先 np.clip）。"""
    x = np.asarray(x, float)
    xr = (float(x[0]), float(x[-1]), (float(x[-1]) - float(x[0])) / 4)
    top = WD.plot_axes(xr, (0, p_max, p_max / 2), width=width, height=h_top)
    bot = WD.plot_axes(xr, (s_min, s_max, (s_max - s_min) / 4), width=width, height=h_bot)
    top.move_to(np.array(origin) + (h_bot + gap) / 2 * UP)
    bot.move_to(np.array(origin) + (h_top + gap) / 2 * DOWN)
    cs = VGroup(poly(top, x, p_phi, R_COLOR), poly(top, x, p_psi, L_COLOR), poly(top, x, np.asarray(p_phi) + np.asarray(p_psi), SUM_COLOR),
                poly(bot, x, np.clip(sig_phi, s_min, s_max), R_COLOR), poly(bot, x, np.clip(sig_psi, s_min, s_max), L_COLOR))
    zero = DashedLine(bot.c2p(x[0], 0), bot.c2p(x[-1], 0)).set_stroke(GREY_B, 1.5)
    neg = VGroup()
    sp = np.asarray(sig_phi, float)
    m = sp < 0
    if m.any():
        xa, xb = float(x[m][0]), float(x[m][-1])
        p0, p1 = bot.c2p(xa, s_min), bot.c2p(xb, 0)
        neg.add(Rectangle(width=max(p1[0] - p0[0], 1e-3), height=p1[1] - p0[1]).set_fill(NEG_COLOR, 0.3).set_stroke(width=0)
                .move_to((p0 + p1) / 2))
    return VGroup(top, bot, cs, zero, neg)
