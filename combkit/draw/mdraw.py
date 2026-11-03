# 由 combkit/tools/sync_from_milling_dde.py 從 milling_dde 專案的 codes/utils/mdraw.py 複製；請改 milling_dde 那份再同步。
r"""
mdraw.py —— milling_dde 的畫圖模組（ManimGL 1.7.2；數學由 utils\dde_core.py（DC）與 utils\milling_core.py（MC）算）

（相對路徑以 C:\mypython\manim\projects\milling_dde\codes\ 為基準。）場景裡記作 MD：

    from utils import mdraw as MD
    pl = MD.Plot((0, 10), (-1.5, 1.5), width=6, height=3, x_label="t", y_label="x(t)", x_step=2, y_step=1)
    pl.c2p(t, x)                               真實座標 → 畫面點（內部平移：ManimGL 的 Axes 一定從 0 畫軸，範圍不含 0 會變形）
    pl.curve(ts, xs, color=BLUE)               折線（自動抽樣到 ≤ 200 點）
    pl.history_band(t, tau)                    [t−τ, t] 的淺色帶（DDE 的「狀態是一段函數」）；pl.vline(x)、pl.hline(y)
    cp = MD.ComplexPlane(radius=1.6, scale=1.2)  複數平面＋單位圓（特徵乘子 μ、特徵根 λ 都用它）；cp.n2p(z)
    cut = MD.Cutter(center, radius, n_teeth=2) 端銑刀俯視圖：cut.set_angle(φ0)；cut.tooth_tip(j)；工件用 MD.workpiece(...)
    MD.source_tag("…")                         右上角小字（預設「依據講義的數值計算」）
    MD.COLORS                                  配色（穩定綠、不穩定紅、Hopf 橘、倍週期藍，與報告的穩定圖一致）

所有 updater 都用閉包。檔尾自我測試：python utils/mdraw.py（在 codes\ 裡）。
"""
import sys
from pathlib import Path

import numpy as np
from manimlib import *  # noqa: F401,F403

HERE = Path(__file__).resolve().parent

COLORS = {
    "stable": "#2F9E6B", "unstable": "#E8505B", "hopf": "#F2B880", "flip": "#7FA7D6", "fold": "#BFBFBF",
    "history": "#5B6B7A", "past": "#8A939E", "now": "#FFD166", "delay": "#E8505B", "curve": "#58C4DD",
    "curve2": "#FC6255", "curve3": "#83C167", "grid": "#3A3F47",
}


def source_tag(text="依據講義的數值計算", font_size=18):
    tag = Text(text, font="Microsoft JhengHei", font_size=font_size, color=GREY_B)
    tag.to_corner(UR, buff=0.3)
    return tag


def polyline(points, color=WHITE, width=3.0):
    pts = [np.array([p[0], p[1], 0.0]) if len(p) == 2 else np.asarray(p, float) for p in points]
    return VMobject().set_points_as_corners(pts).set_stroke(color, width)


def _fmt(v):
    return f"{v:g}" if abs(v - round(v)) > 1e-9 else str(int(round(v)))


# ============================================================================= 座標圖
class Plot(VGroup):
    """有刻度的座標圖。x_range=(x0, x1)、y_range=(y0, y1) 可以不含 0（內部平移成 0..(x1−x0)）。

    參數：width、height、x_step、y_step（刻度間隔；None 不畫刻度數字）、x_label、y_label（LaTeX 字串；中文請另外放 Text）、
    font_size（刻度字大小）。屬性 axes（manimlib Axes）、labels。方法 c2p、curve、vline、hline、history_band、dot。
    """

    def __init__(self, x_range, y_range, width=6.0, height=3.0, x_step=None, y_step=None,
                 x_label=None, y_label=None, font_size=20, **kwargs):
        super().__init__(**kwargs)
        self.x0, self.x1 = map(float, x_range)
        self.y0, self.y1 = map(float, y_range)
        self.axes = Axes(x_range=(0, self.x1 - self.x0, (x_step or (self.x1 - self.x0))),
                         y_range=(0, self.y1 - self.y0, (y_step or (self.y1 - self.y0))),
                         width=width, height=height,
                         axis_config={"stroke_color": GREY_B, "include_tip": False, "include_ticks": False})
        self.add(self.axes)
        self.labels = VGroup()
        if x_step:
            for v in np.arange(np.ceil(self.x0 / x_step) * x_step, self.x1 + 1e-9, x_step):
                self.labels.add(Tex(_fmt(v), font_size=font_size).next_to(self.c2p(v, self.y0), DOWN, buff=0.08))
        if y_step:
            for v in np.arange(np.ceil(self.y0 / y_step) * y_step, self.y1 + 1e-9, y_step):
                self.labels.add(Tex(_fmt(v), font_size=font_size).next_to(self.c2p(self.x0, v), LEFT, buff=0.08))
        if x_label:
            self.labels.add(Tex(x_label, font_size=font_size + 4).next_to(self.c2p(self.x1, self.y0), RIGHT, buff=0.2))
        if y_label:
            self.labels.add(Tex(y_label, font_size=font_size + 4).next_to(self.c2p(self.x0, self.y1), UP, buff=0.12))
        self.add(self.labels)

    def c2p(self, x, y):
        return self.axes.c2p(x - self.x0, y - self.y0)

    def clip_y(self, y):
        return float(np.clip(y, self.y0, self.y1))

    def curve(self, xs, ys, color=COLORS["curve"], width=3.0, max_points=200, clip=True):
        xs, ys = np.asarray(xs, float), np.asarray(ys, float)
        idx = np.unique(np.linspace(0, len(xs) - 1, min(len(xs), max_points)).astype(int))
        ys2 = np.clip(ys[idx], self.y0, self.y1) if clip else ys[idx]
        return polyline([self.c2p(x, y) for x, y in zip(xs[idx], ys2)], color, width)

    def vline(self, x, color=GREY_B, width=1.5, dashed=True):
        line = Line(self.c2p(x, self.y0), self.c2p(x, self.y1)).set_stroke(color, width)
        return DashedLine(line.get_start(), line.get_end()).set_stroke(color, width) if dashed else line

    def hline(self, y, color=GREY_B, width=1.5, dashed=True):
        line = Line(self.c2p(self.x0, y), self.c2p(self.x1, y)).set_stroke(color, width)
        return DashedLine(line.get_start(), line.get_end()).set_stroke(color, width) if dashed else line

    def history_band(self, t, tau, color=COLORS["history"], opacity=0.35):
        a, b = max(t - tau, self.x0), min(t, self.x1)
        p0, p1 = self.c2p(a, self.y0), self.c2p(b, self.y1)
        return Rectangle(width=max(p1[0] - p0[0], 1e-3), height=p1[1] - p0[1]).move_to((p0 + p1) / 2) \
            .set_stroke(width=0).set_fill(color, opacity)

    def dot(self, x, y, color=COLORS["now"], radius=0.06):
        return Dot(self.c2p(x, self.clip_y(y)), radius=radius, fill_color=color)


# ============================================================================= 複數平面
class ComplexPlane(VGroup):
    """複數平面：Re、Im 軸＋單位圓（unit_circle=False 可關掉）。scale = 每單位幾個畫面單位。"""

    def __init__(self, radius=1.6, scale=1.2, center=ORIGIN, unit_circle=True, labels=("\\mathrm{Re}", "\\mathrm{Im}"),
                 font_size=24, **kwargs):
        super().__init__(**kwargs)
        self.c = np.asarray(center, float)
        self.k = scale
        r = radius * scale
        self.add(Line(self.c + r * LEFT, self.c + r * RIGHT).set_stroke(GREY_B, 1.5),
                 Line(self.c + r * DOWN, self.c + r * UP).set_stroke(GREY_B, 1.5))
        if labels:
            self.add(Tex(labels[0], font_size=font_size).next_to(self.c + r * RIGHT, DOWN, buff=0.08),
                     Tex(labels[1], font_size=font_size).next_to(self.c + r * UP, LEFT, buff=0.08))
        self.circle = None
        if unit_circle:
            self.circle = Circle(radius=scale).move_to(self.c).set_stroke(WHITE, 2)
            self.add(self.circle)

    def n2p(self, z):
        z = complex(z)
        return self.c + self.k * np.array([z.real, z.imag, 0.0])


# ============================================================================= 銑刀
class Cutter(VGroup):
    """端銑刀俯視圖：圓形刀身＋n_teeth 個三角形刀齒。角度 φ 從 +y 軸量起、順時針為正（報告圖 1 的慣例：φ_j = Ω t + 2πj/N）。

    set_angle(phi0)：第 0 齒的角度；tooth_angle(j)；tooth_tip(j)（畫面點）；in_cut(j, phi_en, phi_ex)。
    """

    def __init__(self, center=ORIGIN, radius=1.0, n_teeth=2, color="#9AA7B4", tooth_color="#D9E6F2", **kwargs):
        super().__init__(**kwargs)
        self.c = np.asarray(center, float)
        self.r = radius
        self.n = n_teeth
        self.phi0 = 0.0
        self.body = Circle(radius=0.82 * radius).move_to(self.c).set_stroke(color, 2).set_fill(color, 0.25)
        self.teeth = VGroup(*[Polygon(ORIGIN, ORIGIN, ORIGIN).set_stroke(tooth_color, 1.5).set_fill(tooth_color, 0.9)
                              for _ in range(n_teeth)])
        self.hub = Dot(self.c, radius=0.05 * radius / 1.0 + 0.02, fill_color=WHITE)
        self.add(self.body, self.teeth, self.hub)
        self.set_angle(0.0)

    def tooth_angle(self, j):
        return (self.phi0 + TAU * j / self.n) % TAU

    def _dir(self, phi):
        return np.array([np.sin(phi), np.cos(phi), 0.0])          # 從 +y 軸順時針量

    def tooth_tip(self, j):
        return self.c + self.r * self._dir(self.tooth_angle(j))

    def set_angle(self, phi0):
        self.phi0 = float(phi0)
        for j, tooth in enumerate(self.teeth):
            phi = self.tooth_angle(j)
            d = self._dir(phi)
            side = self._dir(phi - 0.35)
            tooth.set_points_as_corners([self.c + 0.75 * self.r * d, self.c + self.r * d,
                                         self.c + 0.8 * self.r * side, self.c + 0.75 * self.r * d])
        return self

    def in_cut(self, j, phi_en, phi_ex):
        return phi_en <= self.tooth_angle(j) <= phi_ex


def workpiece(cutter, aD, mode="down", length=2.2, thickness=0.6, color="#6B5B4A"):
    """工件（俯視，報告圖 1(b)(c)）：沿 x 進給，徑向切寬 a = aD·D。
    角度 φ 從 +y 順時針量、點的 y = r cos φ：順銑（down）刀齒在 φ ∈ [arccos(2aD−1), π] 切削，也就是 −y 側，
    材料是 y ∈ [−r − thickness, −r + a] 的長條；逆銑（up）在 φ ∈ [0, arccos(1−2aD)]，材料在 +y 側 y ∈ [r − a, r + thickness]。
    （2026-10-30 更正：之前誤把材料畫在 +x 側；M01 場景回報。）"""
    a = aD * 2 * cutter.r
    if mode == "down":
        y0, y1 = cutter.c[1] - cutter.r - thickness, cutter.c[1] - cutter.r + a
    else:
        y0, y1 = cutter.c[1] + cutter.r - a, cutter.c[1] + cutter.r + thickness
    x0, x1 = cutter.c[0] - 0.2 * cutter.r, cutter.c[0] + length
    rect = Rectangle(width=x1 - x0, height=y1 - y0).move_to([(x0 + x1) / 2, (y0 + y1) / 2, 0])
    return rect.set_stroke(color, 1.5).set_fill(color, 0.45)


# ============================================================================= 自我測試
def check():
    pl = Plot((150, 260), (-2, 3), width=6, height=4, x_step=50, y_step=1, x_label="t", y_label="x")
    assert abs(pl.axes.get_height() - 4.0) < 0.05 and abs(pl.axes.get_width() - 6.0) < 0.05
    assert np.allclose(pl.c2p(150, -2), pl.axes.c2p(0, 0)) and np.allclose(pl.c2p(260, 3), pl.axes.c2p(110, 5))
    c = pl.curve(np.linspace(150, 260, 5000), np.sin(np.linspace(0, 20, 5000)))
    assert len(c.get_points()) <= 3 * 200
    band = pl.history_band(200, 30)
    assert abs(band.get_width() - 30 / 110 * 6) < 1e-6
    cp = ComplexPlane(radius=1.6, scale=1.2, center=np.array([1.0, 0.0, 0.0]))
    assert np.allclose(cp.n2p(1j), [1.0, 1.2, 0.0])
    cut = Cutter(center=ORIGIN, radius=1.0, n_teeth=2)
    cut.set_angle(PI / 2)                        # 第 0 齒在 φ = π/2（+x 方向），第 1 齒在 3π/2
    assert np.allclose(cut.tooth_tip(0), [1.0, 0.0, 0.0]) and np.allclose(cut.tooth_tip(1), [-1.0, 0.0, 0.0])
    assert cut.in_cut(0, 0.0, PI) and not cut.in_cut(1, 0.0, PI)
    wp = workpiece(cut, 0.25, "down")                       # a = 0.5：材料上緣 y = −r + a = −0.5
    assert abs(wp.get_top()[1] + 0.5) < 1e-6
    phi_en = np.arccos(2 * 0.25 - 1)                         # 切入角上的刀尖正好在材料上緣
    assert abs(cut.r * np.cos(phi_en) - wp.get_top()[1]) < 1e-9
    assert abs(workpiece(cut, 0.25, "up").get_bottom()[1] - 0.5) < 1e-6
    sys.path.insert(0, str(HERE.parent))
    from utils import dde_core as DC  # noqa: F401
    from utils import milling_core as MC  # noqa: F401
    print("mdraw：全部驗證通過")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
