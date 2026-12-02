# 由 combkit/tools/sync_from_smash_prod.py 從 smash_prod 專案的 codes/utils/smash_draw.py 複製；請改 smash_prod 那份再同步。
"""
smash_draw.py —— smash_prod 的 ManimGL 畫圖元件（數學在 utils/smash.py，記作 SM；3D 沿用 combkit.draw.at_draw，記作 AD）

這台的 wgpu 碰到 Surface、Sphere、DotCloud 會出錯：3D 一律用 AD.View3D 投影成 2D 線框（前實後淡），整個重畫的用
always_redraw(lambda: 函式(view, tracker.get_value()))。

顏色：X 的方向 X_COLOR（藍）、Y 的方向 Y_COLOR（紅）、要壓掉的 X∨Y 與基點 WEDGE_COLOR（黃）、一般格線 WIRE。
一、有限集合的格子（玩具模型）
    PointGrid(nx, ny, cell=0.55, center)    X×Y 的點陣（左下角是基點 (0, 0)）；.dots[(x, y)]、.xlabels、.ylabels、
                                            .wedge（x = 0 或 y = 0 的點，黃色）、.rest（其餘的點）、.base_pos（基點位置）
    collapse_dots_anim(grid)               把 .wedge 的點全部滑到基點（回傳動畫）
二、正方形 I×I 壓掉 X∨Y（基點可以在角落、邊上或中心）
    collapse_square(t, base=(0, 0), side=3.0, center, n=8)   時刻 t 的網格（SM.collapse_point）；
                                            X∨Y 那兩條線畫成黃色（t = 1 時縮成一點）、外框白色；回傳 VGroup
三、環面 → 正方形 → 圓盤 → 球（S¹∧S¹ = S²；每一段配 always_redraw）
    torus_stage(view, show_wedge=True)      環面線框＋楔和的兩個圓（經線藍、最內圈的緯線紅）
    unroll_stage(view, s)                   AD.rolled_square：s = 2 是環面、s = 0 是平的正方形（邊 = 楔和的兩個圓）
    square_disk_stage(center, t, L=3.2)     平面上：正方形（邊黃色）→ 圓盤（SM.sq_to_disk），t ∈ [0, 1]
    wrap_stage(view, s, L=1.6)              AD.disk_sphere_wireframe：圓盤往下包住球，s = 1 時邊界收成一點（南極）
四、小工具
    space_label(tex, color, at)             公式標籤（Tex＋set_color）
    wedge_badge(text)                       黃色小框：「壓成一點」之類的提示
check()
"""
from __future__ import annotations

import sys
from pathlib import Path


from manimlib import *  # noqa: E402,F403

from combkit.draw import at_draw as AD  # noqa: E402
from combkit.draw.styles import zh  # noqa: E402
from combkit import smash as SM  # noqa: E402

X_COLOR, Y_COLOR, WEDGE_COLOR, WIRE = "#58C4DD", "#FC6255", YELLOW, GREY_B
View3D = AD.View3D


# ---------------------------------------------------------------------------
# 一、有限集合的格子
# ---------------------------------------------------------------------------
class PointGrid(VGroup):
    def __init__(self, nx: int, ny: int, cell: float = 0.55, center=ORIGIN, dot_r: float = 0.08, labels: bool = True, **kwargs):
        super().__init__(**kwargs)
        self.dots = {}
        self.wedge, self.rest = VGroup(), VGroup()
        for x in range(nx):
            for y in range(ny):
                p = np.array([x * cell, y * cell, 0.0])
                on = x == 0 or y == 0
                d = Dot(p, radius=dot_r * (1.25 if (x, y) == (0, 0) else 1.0),
                        fill_color=WEDGE_COLOR if on else WHITE)
                self.dots[(x, y)] = d
                (self.wedge if on else self.rest).add(d)
        self.add(self.wedge, self.rest)
        self.xlabels, self.ylabels = VGroup(), VGroup()
        if labels:
            for x in range(nx):
                self.xlabels.add(Text(str(x), font_size=22).set_color(X_COLOR).next_to(self.dots[(x, 0)], DOWN, buff=0.18))
            for y in range(ny):
                self.ylabels.add(Text(str(y), font_size=22).set_color(Y_COLOR).next_to(self.dots[(0, y)], LEFT, buff=0.18))
            self.add(self.xlabels, self.ylabels)
        self.move_to(center)

    @property
    def base_pos(self):
        return self.dots[(0, 0)].get_center().copy()


def collapse_dots_anim(grid: PointGrid, run_time: float = 1.2):
    target = grid.base_pos
    return AnimationGroup(*[d.animate.move_to(target) for d in grid.wedge], run_time=run_time)


# ---------------------------------------------------------------------------
# 二、正方形壓掉 X∨Y
# ---------------------------------------------------------------------------
def collapse_square(t: float, base=(0.0, 0.0), side: float = 3.0, center=ORIGIN, n: int = 8, samples: int = 41,
                    width: float = 1.5, wedge_width: float = 5.0) -> VGroup:
    bx, by = base
    c = np.array(center, dtype=float)

    def P(x, y):
        q = SM.collapse_point(x, y, t, bx, by)
        return c + side * np.array([q[0] - 0.5, q[1] - 0.5, 0.0])

    s = np.linspace(0, 1, samples)
    g = VGroup()
    grid = VGroup()
    for k in range(1, n):
        v = k / n
        if abs(v - bx) > 1e-9:
            grid.add(VMobject().set_points_as_corners([P(v, y) for y in s]).set_stroke(WIRE, width))
        if abs(v - by) > 1e-9:
            grid.add(VMobject().set_points_as_corners([P(x, v) for x in s]).set_stroke(WIRE, width))
    frame = VGroup()
    for v in (0.0, 1.0):
        if abs(v - bx) > 1e-9:
            frame.add(VMobject().set_points_as_corners([P(v, y) for y in s]).set_stroke(WHITE, 3))
        if abs(v - by) > 1e-9:
            frame.add(VMobject().set_points_as_corners([P(x, v) for x in s]).set_stroke(WHITE, 3))
    g.add(grid, frame)
    if t < 0.995:
        g.add(VMobject().set_points_as_corners([P(bx, y) for y in s]).set_stroke(WEDGE_COLOR, wedge_width))
        g.add(VMobject().set_points_as_corners([P(x, by) for x in s]).set_stroke(WEDGE_COLOR, wedge_width))
    g.add(Dot(P(bx, by), radius=0.09, fill_color=WEDGE_COLOR))
    return g


# ---------------------------------------------------------------------------
# 三、環面 → 正方形 → 圓盤 → 球
# ---------------------------------------------------------------------------
def torus_stage(view, show_wedge: bool = True, R: float = 1.4, r: float = 0.55) -> VGroup:
    g = VGroup(AD.torus_wireframe(view, R, r))
    if show_wedge:
        s = np.linspace(0, TAU, 97)
        g.add(AD.curve_on_torus(view, np.zeros_like(s), s, X_COLOR, width=5, R=R, r=r))       # 經線 u = 0
        g.add(AD.curve_on_torus(view, s, np.full_like(s, PI), Y_COLOR, width=5, R=R, r=r))    # 最內圈的緯線
    return g


def unroll_stage(view, s: float) -> VGroup:
    return AD.rolled_square(view, s, a_color=Y_COLOR, b_color=X_COLOR)


def square_disk_stage(center, t: float, L: float = 3.2, n: int = 8, samples: int = 49) -> VGroup:
    c = np.array(center, dtype=float)

    def P(x, y):
        q = (1 - t) * np.array([x, y]) + t * SM.sq_to_disk(x, y)
        return c + 0.5 * L * np.array([q[0], q[1], 0.0])

    s = np.linspace(-1, 1, samples)
    g = VGroup()
    for k in range(1, n):
        v = -1 + 2 * k / n
        g.add(VMobject().set_points_as_corners([P(v, y) for y in s]).set_stroke(WIRE, 1.4))
        g.add(VMobject().set_points_as_corners([P(x, v) for x in s]).set_stroke(WIRE, 1.4))
    edge = [P(1, y) for y in s] + [P(x, 1) for x in s[::-1]] + [P(-1, y) for y in s[::-1]] + [P(x, -1) for x in s]
    g.add(VMobject().set_points_as_corners(edge).set_stroke(WEDGE_COLOR, 5))
    return g


def wrap_stage(view, s: float, L: float = 1.6) -> VGroup:
    return AD.disk_sphere_wireframe(view, s, L, boundary_color=WEDGE_COLOR)


# ---------------------------------------------------------------------------
def space_label(tex: str, color=WHITE, at=ORIGIN, font_size: float = 40):
    return Tex(tex, font_size=font_size).set_color(color).move_to(at)


def wedge_badge(text: str, font_size: float = 24):
    t = zh(text, font_size=font_size, color=WEDGE_COLOR)
    box = SurroundingRectangle(t, buff=0.12).set_stroke(WEDGE_COLOR, 2)
    return VGroup(box, t)


def check():
    g = PointGrid(4, 3)
    assert len(g.wedge) == SM.wedge_size(4, 3) and len(g.rest) == SM.smash_size(4, 3) - 1
    for base in ((0, 0), (0, 0.5), (0.5, 0.5)):
        assert len(collapse_square(0.0, base)) >= 3 and len(collapse_square(1.0, base)) >= 3
    view = View3D(theta=-30, phi=65, scale=1.0)
    assert len(torus_stage(view)) == 3
    for s in (2.0, 1.0, 0.0):
        assert len(unroll_stage(view, s)) > 0
    assert len(square_disk_stage(ORIGIN, 0.5)) == 15
    assert len(wrap_stage(view, 0.5)) > 0 and len(wrap_stage(view, 1.0)) > 0
    return True


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("smash_draw：點陣、壓掉 X∨Y 的正方形、環面 → 正方形 → 圓盤 → 球全部驗證通過")
