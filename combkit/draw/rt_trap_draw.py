# 由 combkit/tools/sync_from_walk017.py 從 walk017 專案的 codes/utils/rt_trap_draw.py 複製；請改 walk017 那份再同步。
"""
rt_trap_draw.py —— 延伸篇三（陷阱環境中的跑-轉運動，Angelani arXiv:2303.03078）的畫圖元件（ManimGL）。
數學在 rt_trap.py（先算、再畫）；紅藍粒子、時空軌跡、直方圖、筆誤框沿用 rnt_draw／walk_draw。

放置方式：元件都用「原點 origin＋單位長 ux」或 LogFrame 直接排好，不要事後 .scale()（線寬不會跟著縮）。
顏色：R_COLOR 紅＝右行、L_COLOR 藍＝左行（同 rnt_draw）、STUCK_COLOR 灰白＝卡住的粒子、TRAP_COLOR 暗紅＝陷阱區（原文 Fig. 1、2 的紅色區）、
      SAFE_COLOR 暗綠＝沒有陷阱的安全區、PB_COLOR 金＝卡住粒子的分佈 P_B、P_COLOR 青＝還在動的 P、
      INF_COLOR 白／SEMI_COLOR 橘／FIN_COLOR 紫＝無限、半無限、有限三種陷阱區（Fig. 4 的三條曲線）。

    trap_line(kind, a=0, b=None, xmax=4, ux=1.0, origin, band=0.5)
                                    數線（−xmax..xmax）＋陷阱區色帶；kind = 'inf' | 'semi' | 'finite' | 'none'
                                    → VGroup(色帶們, 底線, 刻度)；line_pt(origin, ux, x) 數線上 x 的點
    trap_ticks(values, labels, origin, ux, font_size=24)  在數線下方加 Tex 刻度（labels 是 TeX，例如 r"-a"）
    stuck_dot(radius=0.11)          卡住的粒子：灰白圓＋暗色叉
    swarm_group(trajs, t, origin, ux, rows=1, dy=0.28, radius=0.11)
                                    rt_trap.swarm 的粒子在時間 t 的樣子（紅／藍粒子或卡住的灰點）；第 i 顆放在第 i % rows 列
    swarm_update(group, trajs, t, origin, ux, rows=1, dy=0.28, radius=0.11)
                                    就地更新（給 ValueTracker 的 updater 用；粒子換色換向用 become）
    LogFrame(xexp=(-2, 5), yexp=(-3, 5), width=6, height=4, origin, x_every=1, y_every=1, font_size=20, x_label, y_label)
                                    雙對數座標框（左、下兩軸＋10^k 刻度）；.c2p(x, y) 吃「真實值」；.curve(xs, ys, color, dashed=False)
                                    只畫框內的部分（≤ 80 點）；.guide(slope, x0, y0, x1, color) 斜率參考線（例如 t²、t）
    piece_curve(ax, xs, ys, color, stroke_width=3)  plot_axes 上的折線，遇到 NaN 斷開（畫有跳躍的 φ(t)）
    delta_spike(ax, x, h, color)    plot_axes 上 x 處的 δ 箭頭（高 h，用來表示 (17) 的兩根 δ）
    plot_axes, tex_table, poly, hist_bars, hist_vs_curve, particle, spacetime_strip, strip_axes, erratum_box
                                    就是 walk_draw／rnt_draw 的同名函式（方便只 import 本檔）

注意：Tex 的 color= 參數無效，一律 .set_color()；同一個 play 不要同時動畫父物件與它的子物件。
"""
import numpy as np
from manimlib import *

try:                                    # walk017：utils 套件；combkit：combkit.draw 套件
    from . import rnt_draw as RD
    from . import walk_draw as WD
except ImportError:
    import rnt_draw as RD
    import walk_draw as WD

R_COLOR, L_COLOR = RD.R_COLOR, RD.L_COLOR
STUCK_COLOR = "#D9D9D9"
TRAP_COLOR = "#8E2C3A"
SAFE_COLOR = "#2E5E45"
PB_COLOR = "#F2C14E"
P_COLOR = TEAL_C
INF_COLOR, SEMI_COLOR, FIN_COLOR = WHITE, ORANGE, PURPLE_B

plot_axes, tex_table = WD.plot_axes, WD.tex_table
poly, hist_bars, hist_vs_curve = RD.poly, RD.hist_bars, RD.hist_vs_curve
particle, spacetime_strip, strip_axes, erratum_box = RD.particle, RD.spacetime_strip, RD.strip_axes, RD.erratum_box


def line_pt(origin, ux: float, x: float) -> np.ndarray:
    return np.array(origin) + x * ux * RIGHT


def trap_line(kind: str = "inf", a: float = 0.0, b: float | None = None, xmax: float = 4.0, ux: float = 1.0,
              origin=ORIGIN, band: float = 0.5, color=GREY_B) -> VGroup:
    o = np.array(origin)
    zones = VGroup()

    def zone(x0, x1, col, op):
        r = Rectangle(width=(x1 - x0) * ux, height=band).set_fill(col, op).set_stroke(width=0)
        r.move_to(o + (x0 + x1) / 2 * ux * RIGHT)
        zones.add(r)

    if kind == "inf":
        zone(-xmax, xmax, TRAP_COLOR, 0.55)
    elif kind == "semi":
        zone(-xmax, -a, TRAP_COLOR, 0.55)
        zone(a, xmax, TRAP_COLOR, 0.55)
        zone(-a, a, SAFE_COLOR, 0.35)
    elif kind == "finite":
        zone(-b, -a, TRAP_COLOR, 0.55)
        zone(a, b, TRAP_COLOR, 0.55)
        zone(-a, a, SAFE_COLOR, 0.35)
        zone(-xmax, -b, SAFE_COLOR, 0.35)
        zone(b, xmax, SAFE_COLOR, 0.35)
    base = Line(o + xmax * ux * LEFT, o + xmax * ux * RIGHT).set_stroke(color, 2)
    tick0 = Line(o + 0.09 * DOWN, o + 0.09 * UP).set_stroke(color, 2)
    return VGroup(zones, base, tick0)


def trap_ticks(values, labels, origin=ORIGIN, ux: float = 1.0, font_size: float = 24, band: float = 0.5,
               color=GREY_B) -> VGroup:
    g = VGroup()
    for v, lab in zip(values, labels):
        p = line_pt(origin, ux, v)
        g.add(Line(p + 0.08 * DOWN, p + 0.08 * UP).set_stroke(color, 2))
        g.add(Tex(lab, font_size=font_size).set_color(color).next_to(p + band / 2 * DOWN, DOWN, buff=0.08))
    return g


def stuck_dot(radius: float = 0.11) -> VGroup:
    d = Circle(radius=radius).set_fill(STUCK_COLOR, 1.0).set_stroke(GREY_D, 1.5)
    s = 0.55 * radius
    x1 = Line(d.get_center() + s * (UL), d.get_center() + s * (DR)).set_stroke(GREY_E, 2.5)
    x2 = Line(d.get_center() + s * (UR), d.get_center() + s * (DL)).set_stroke(GREY_E, 2.5)
    return VGroup(d, x1, x2)


def _one(traj, t, origin, ux, i, rows, dy, radius):
    from_mod = _state(traj, t)
    x, sig, stuck = from_mod
    m = stuck_dot(radius) if stuck else particle(int(sig), radius)
    m.move_to(line_pt(origin, ux, x) + ((i % rows) - (rows - 1) / 2) * dy * UP)
    m.state = (sig, stuck)
    return m


def _state(traj, t):
    ts, xs, ss, trapped = traj
    if t >= ts[-1]:
        return float(xs[-1]), float(ss[-1]), bool(trapped)
    k = int(np.searchsorted(ts, t, side="right") - 1)
    f = (t - ts[k]) / max(ts[k + 1] - ts[k], 1e-300)
    return float(xs[k] + f * (xs[k + 1] - xs[k])), float(ss[k]), False


def swarm_group(trajs, t: float, origin=ORIGIN, ux: float = 1.0, rows: int = 1, dy: float = 0.28,
                radius: float = 0.11) -> VGroup:
    return VGroup(*[_one(tr, t, origin, ux, i, rows, dy, radius) for i, tr in enumerate(trajs)])


def swarm_update(group: VGroup, trajs, t: float, origin=ORIGIN, ux: float = 1.0, rows: int = 1, dy: float = 0.28,
                 radius: float = 0.11) -> VGroup:
    for i, (m, tr) in enumerate(zip(group, trajs)):
        x, sig, stuck = _state(tr, t)
        if getattr(m, "state", None) != (sig, stuck):
            new = stuck_dot(radius) if stuck else particle(int(sig), radius)
            m.become(new)
            m.state = (sig, stuck)
        m.move_to(line_pt(origin, ux, x) + ((i % rows) - (rows - 1) / 2) * dy * UP)
    return group


class LogFrame(VGroup):
    """雙對數座標框。c2p(x, y) 的 x、y 是真實值（> 0）。"""

    def __init__(self, xexp=(-2, 5), yexp=(-3, 5), width: float = 6.0, height: float = 4.0, origin=ORIGIN,
                 x_every: int = 1, y_every: int = 1, font_size: float = 20, color=GREY_B,
                 x_label: str | None = None, y_label: str | None = None):
        super().__init__()
        self.xexp, self.yexp = xexp, yexp
        self.w, self.h = width, height
        self.o = np.array(origin, float)                  # 左下角
        o = self.o
        self.add(Line(o, o + width * RIGHT).set_stroke(color, 2), Line(o, o + height * UP).set_stroke(color, 2))
        for k in range(xexp[0], xexp[1] + 1):
            p = self.c2p(10.0 ** k, 10.0 ** yexp[0])
            self.add(Line(p, p + 0.08 * UP).set_stroke(color, 2))
            if (k - xexp[0]) % x_every == 0:
                self.add(Tex(f"10^{{{k}}}", font_size=font_size).set_color(color).next_to(p, DOWN, buff=0.1))
        for k in range(yexp[0], yexp[1] + 1):
            p = self.c2p(10.0 ** xexp[0], 10.0 ** k)
            self.add(Line(p, p + 0.08 * RIGHT).set_stroke(color, 2))
            if (k - yexp[0]) % y_every == 0:
                self.add(Tex(f"10^{{{k}}}", font_size=font_size).set_color(color).next_to(p, LEFT, buff=0.1))
        if x_label:
            self.add(Tex(x_label, font_size=font_size + 6).set_color(color).next_to(o + width * RIGHT, DR, buff=0.1))
        if y_label:
            self.add(Tex(y_label, font_size=font_size + 6).set_color(color).next_to(o + height * UP, LEFT, buff=0.15))

    def c2p(self, x, y):
        lx = (np.log10(x) - self.xexp[0]) / (self.xexp[1] - self.xexp[0])
        ly = (np.log10(y) - self.yexp[0]) / (self.yexp[1] - self.yexp[0])
        return self.o + lx * self.w * RIGHT + ly * self.h * UP

    def _inside(self, x, y):
        return (x > 0) & (y > 0) & (np.log10(np.maximum(x, 1e-300)) >= self.xexp[0] - 1e-9) & \
            (np.log10(np.maximum(x, 1e-300)) <= self.xexp[1] + 1e-9) & \
            (np.log10(np.maximum(y, 1e-300)) >= self.yexp[0] - 1e-9) & (np.log10(np.maximum(y, 1e-300)) <= self.yexp[1] + 1e-9)

    def curve(self, xs, ys, color=WHITE, stroke_width: float = 3, dashed: bool = False, max_pts: int = 80) -> VMobject:
        xs, ys = np.asarray(xs, float), np.asarray(ys, float)
        m = self._inside(xs, ys)
        xs, ys = xs[m], ys[m]
        if len(xs) > max_pts:
            idx = np.unique(np.linspace(0, len(xs) - 1, max_pts).round().astype(int))
            xs, ys = xs[idx], ys[idx]
        c = VMobject().set_points_smoothly([self.c2p(x, y) for x, y in zip(xs, ys)]).set_stroke(color, stroke_width)
        if dashed:
            c = DashedVMobject(c, num_dashes=40).set_stroke(color, stroke_width)
        return c

    def guide(self, slope: float, x0: float, y0: float, x1: float, color=GREY_A, stroke_width: float = 2) -> VMobject:
        """過 (x0, y0) 斜率 slope 的參考線（虛線），畫到 x1；超出框的部分自動剪掉。"""
        lx = np.linspace(np.log10(x0), np.log10(x1), 400)
        ly = np.log10(y0) + slope * (lx - np.log10(x0))
        m = (lx >= self.xexp[0]) & (lx <= self.xexp[1]) & (ly >= self.yexp[0]) & (ly <= self.yexp[1])
        assert m.any(), "參考線完全在框外"
        i0, i1 = np.flatnonzero(m)[[0, -1]]
        ln = Line(self.c2p(10 ** lx[i0], 10 ** ly[i0]), self.c2p(10 ** lx[i1], 10 ** ly[i1])).set_stroke(color, stroke_width)
        return DashedLine(ln.get_start(), ln.get_end(), dash_length=0.08).set_stroke(color, stroke_width)


def piece_curve(ax: Axes, xs, ys, color=WHITE, stroke_width: float = 3, max_pts: int = 80) -> VGroup:
    """遇到 NaN 斷開成幾段（每段 ≤ max_pts 點）。"""
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    ok = np.isfinite(ys)
    g = VGroup()
    i = 0
    n = len(xs)
    while i < n:
        if not ok[i]:
            i += 1
            continue
        j = i
        while j < n and ok[j]:
            j += 1
        sx, sy = xs[i:j], ys[i:j]
        if len(sx) > max_pts:
            idx = np.unique(np.linspace(0, len(sx) - 1, max_pts).round().astype(int))
            sx, sy = sx[idx], sy[idx]
        if len(sx) >= 2:
            g.add(VMobject().set_points_as_corners([ax.c2p(x, y) for x, y in zip(sx, sy)]).set_stroke(color, stroke_width))
        i = j
    return g


def delta_spike(ax: Axes, x: float, h: float, color=P_COLOR, stroke_width: float = 4) -> Arrow:
    return Arrow(ax.c2p(x, 0), ax.c2p(x, h), buff=0, stroke_width=stroke_width,
                 max_tip_length_to_length_ratio=0.25).set_color(color)
