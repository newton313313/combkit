# 由 combkit/tools/sync_from_freed_cs.py 從 freed_cs 專案的 codes/utils/cdraw.py 複製；請改 freed_cs 那份再同步。
r"""
cdraw.py —— freed_cs 專用的畫圖小件（ManimGL 1.7.2；通用的座標圖在 utils\mdraw.py）

（相對路徑以 C:\mypython\manim\projects\freed_cs\codes\ 為基準。）場景裡記作 CD：

    from utils import cdraw as CD
    dial = CD.PhaseDial(radius=1.1, center=ORIGIN)   ℝ/ℤ 的刻度盤：S ↦ e^{2πiS}（從 +x 方向逆時針；刻度 0、¼、½、¾）
    dial.point(S)、dial.dot(S)、dial.needle(S)       盤上的點、圓點、指針
    dial.spiral(S0, S1)                              從 S0 走到 S1 的軌跡（每多繞一圈半徑略增，看得出繞了幾圈）
    surf = CD.surface_sketch(genus=1, tubes=1)       曲面簡圖：膠囊形本體＋genus 個洞＋tubes 根管子（管口橢圓 = 邊界圓）
    surf.body、surf.holes、surf.boundaries           分開上色用
    CD.COLORS                                        配色（level k 的金色、平坦綠、規範藍、邊界黃）

檔尾自我測試：python utils/cdraw.py（在 codes\ 裡）。
"""
import sys

import numpy as np
from manimlib import *  # noqa: F401,F403

COLORS = {
    "level": "#F2C14E", "flat": "#2F9E6B", "gauge": "#58C4DD", "boundary": "#FFD166", "action": "#FC6255",
    "surface": "#9AA7B4", "curv": "#E8505B", "line": "#B39DDB", "grid": "#3A3F47",
}


def _dir(s):
    return np.array([np.cos(TAU * s), np.sin(TAU * s), 0.0])


class PhaseDial(VGroup):
    """ℝ/ℤ（= 單位複數 e^{2πiS}）的刻度盤。"""

    def __init__(self, radius=1.1, center=ORIGIN, color=GREY_B, labels=True, font_size=24, **kwargs):
        super().__init__(**kwargs)
        self.r = float(radius)
        self.c = np.array(center, float)
        self.circle = Circle(radius=radius).set_stroke(color, 2.5).move_to(self.c)
        self.ticks, self.tick_labels = VGroup(), VGroup()
        for s, txt in ((0.0, "0"), (0.25, r"\tfrac14"), (0.5, r"\tfrac12"), (0.75, r"\tfrac34")):
            d = _dir(s)
            self.ticks.add(Line(self.c + 0.9 * self.r * d, self.c + 1.1 * self.r * d).set_stroke(color, 2))
            if labels:
                self.tick_labels.add(Tex(txt, font_size=font_size).set_color(color).move_to(self.c + (self.r + 0.3) * d))
        self.add(self.circle, self.ticks, self.tick_labels)

    def point(self, S, scale=1.0):
        return self.c + scale * self.r * _dir(S)

    def dot(self, S, color=COLORS["action"], radius=0.08):
        return Dot(self.point(S), radius=radius, fill_color=color)

    def needle(self, S, color=COLORS["action"], width=4):
        return Line(self.c, self.point(S, 0.92)).set_stroke(color, width)

    def spiral(self, S0, S1, color=COLORS["action"], width=3, gap=0.1, n=200):
        ss = np.linspace(S0, S1, n)
        pts = [self.c + self.r * (1 + gap * abs(s - S0)) * _dir(s) for s in ss]
        return VMobject().set_points_as_corners(pts).set_stroke(color, width)


class SurfaceSketch(VGroup):
    """曲面簡圖：膠囊形本體、genus 個洞、tubes 根往上的管子（管口橢圓是邊界圓）。"""

    def __init__(self, genus=0, tubes=0, width=None, height=1.3, color=COLORS["surface"],
                 boundary_color=COLORS["boundary"], stroke=3, tube_w=0.2, tube_h=0.55, **kwargs):
        super().__init__(**kwargs)
        H, R = float(height), float(height) / 2
        W = width if width is not None else max(H, 1.0 + 1.25 * genus, 0.85 * tubes + 0.9, 1.0 + 1.25 * genus)
        W = max(W, H)
        x0, x1 = -W / 2 + R, W / 2 - R
        xs = [x0 + (x1 - x0) * (i + 0.5) / tubes for i in range(tubes)] if tubes else []
        if tubes == 1 and x1 - x0 < 1e-9:
            xs = [0.0]
        # 上緣（扣掉管子接口）
        segs, cur = [], x0
        for x in xs:
            segs.append((cur, x - tube_w))
            cur = x + tube_w
        segs.append((cur, x1))
        body = VGroup()
        for a, b in segs:
            if b - a > 1e-6:
                body.add(Line([a, R, 0], [b, R, 0]))
        th = np.linspace(PI / 2, -PI / 2, 40)
        body.add(VMobject().set_points_as_corners([[x1 + R * np.cos(t), R * np.sin(t), 0] for t in th]))
        body.add(Line([x1, -R, 0], [x0, -R, 0]))
        th = np.linspace(-PI / 2, -3 * PI / 2, 40)
        body.add(VMobject().set_points_as_corners([[x0 + R * np.cos(t), R * np.sin(t), 0] for t in th]))
        body.set_stroke(color, stroke)
        holes = VGroup()
        for i in range(genus):
            cx = 0.0 if genus == 1 else x0 + (x1 - x0) * i / (genus - 1) if x1 > x0 else 0.0
            cx = cx if genus == 1 else (-W / 2 + R * 0.9) + (W - 1.8 * R) * (i + 0.5) / genus
            smile = ArcBetweenPoints(np.array([cx - 0.36, 0.05, 0]), np.array([cx + 0.36, 0.05, 0]), angle=PI * 0.55)
            frown = ArcBetweenPoints(np.array([cx + 0.24, -0.02, 0]), np.array([cx - 0.24, -0.02, 0]), angle=PI * 0.5)
            holes.add(VGroup(smile, frown).set_stroke(color, stroke))
        tubes_g, bds = VGroup(), VGroup()
        for x in xs:
            tubes_g.add(Line([x - tube_w, R, 0], [x - tube_w, R + tube_h, 0]), Line([x + tube_w, R, 0], [x + tube_w, R + tube_h, 0]))
            bds.add(Ellipse(width=2 * tube_w, height=0.14).move_to([x, R + tube_h, 0]))
        tubes_g.set_stroke(color, stroke)
        bds.set_stroke(boundary_color, stroke + 0.5)
        self.body, self.holes, self.tubes, self.boundaries = body, holes, tubes_g, bds
        self.add(body, holes, tubes_g, bds)


def surface_sketch(genus=0, tubes=0, **kwargs):
    return SurfaceSketch(genus=genus, tubes=tubes, **kwargs)


# ============================================================================= 自我測試
def check():
    d = PhaseDial(radius=1.0, center=np.array([1.0, 0.0, 0.0]))
    assert np.allclose(d.point(0.25), [1.0, 1.0, 0.0]) and np.allclose(d.point(0.5), [0.0, 0.0, 0.0])
    sp = d.spiral(0.0, 2.0)
    assert len(sp.get_points()) <= 3 * 200 and sp.get_width() > 2.0
    for g, t in ((0, 0), (1, 0), (2, 0), (0, 3), (1, 1), (0, 4), (0, 1), (0, 2)):
        s = surface_sketch(g, t)
        assert len(s.holes) == g and len(s.boundaries) == t
        assert s.get_width() < 6.0 and s.get_height() < 2.2
    print("cdraw：全部驗證通過")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
