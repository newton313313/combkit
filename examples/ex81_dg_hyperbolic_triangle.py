"""
範例 81：Poincaré 半平面的測地三角形（tu_dg 的 G1404、G1705）

`combkit.dg_core`：hp_arc 畫過兩點的測地線（垂直線或圓心在 x 軸的半圓），
hp_triangle 算三個內角與面積 π − Σβ（Cor 17.8），hp_area_poly 用 ∮dx/y 另算一次面積。
A(0,1)、B(1,1)、C(0,2)：β = 1.1071、0.6435、1.1071，面積 0.2838。
先算、assert，再畫（座標直接換算，不用 TD.HalfPlane）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex81_dg_hyperbolic_triangle.py DgHyperbolicTriangleExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install -e 就不需要）

import numpy as np
from manimlib import *

from combkit import dg_core as DG
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

A, B, C = (0.0, 1.0), (1.0, 1.0), (0.0, 2.0)
ORIGIN_PT, UNIT = np.array([-3.8, -2.4, 0.0]), 2.0          # 半平面 (0,0) 在畫面上的位置、一單位的長度


def check():
    betas, area = DG.hp_triangle(A, B, C)
    assert DG.near(betas[0], np.arctan(2)) and DG.near(betas[1], np.arccos(0.8)) and DG.near(betas[2], np.arctan(2))
    assert DG.near(area, np.pi - sum(betas)) and DG.near(area, 0.2838, 1e-4)
    assert DG.near(DG.hp_area_poly([A, B, C]), area, 1e-4)
    return betas, area


def to_scene(p):
    return ORIGIN_PT + UNIT * np.array([p[0], p[1], 0.0])


class DgHyperbolicTriangleExample(ChuScene):
    def construct(self):
        betas, area = check()
        self.show_header("半平面的測地三角形")
        axis = Line(to_scene((-1.2, 0)), to_scene((2.4, 0)), color=GREY_B)
        sides = VGroup(*[VMobject().set_points_as_corners([to_scene(q) for q in DG.hp_arc(p, q)])
                         for p, q in ((A, B), (B, C), (C, A))]).set_stroke(TEAL, 4)
        dots = VGroup(*[Dot(to_scene(p), color=RED) for p in (A, B, C)])
        names = VGroup(*[Text(s, font_size=26).next_to(to_scene(p), d, buff=0.12)
                         for s, p, d in (("A", A, DL), ("B", B, DR), ("C", C, UL))])
        rows = VGroup(*[Tex(rf"\beta_{s}={b:.4f}", font_size=34) for s, b in zip("ABC", betas)],
                      Tex(rf"\sum\beta={sum(betas):.4f}<\pi", font_size=34).set_color(YELLOW),
                      Tex(rf"\mathrm{{Area}}=\pi-\sum\beta={area:.4f}", font_size=34).set_color(GREEN))
        rows.arrange(DOWN, aligned_edge=LEFT, buff=0.3).move_to(np.array([3.2, 0.0, 0.0]))
        assert_in_frame(axis, sides, names, rows)
        self.play(ShowCreation(axis), FadeIn(dots), FadeIn(names))
        self.play(ShowCreation(sides), run_time=2)
        self.play(LaggedStartMap(FadeIn, rows, lag_ratio=0.3), run_time=2)
        self.wait(2)
