"""
範例 116：von Staudt 的歐拉公式證明（Armstrong《Basic Topology》§1.1）——立方體的 Schlegel 圖上，
生成樹 T（黃，8 點 7 邊）與對偶樹 Γ（紅，6 點 5 邊；每條不在 T 上的邊連它兩側的面），8 − (7 + 5) + 6 = 2。
先算、assert、再畫。完整的第 1 章動畫在 manim\\projects\\armstrong_bt\\codes\\scenes\\。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex116_basic_topo.py BasicTopoStaudt --tile 480
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import basic_topo as BI                              # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402

SC, SHIFT = 0.8, LEFT * 2.5


def pt(xy):
    return np.array([xy[0] * SC, xy[1] * SC, 0.0]) + SHIFT


class BasicTopoStaudt(Scene):
    def construct(self):
        s = BI.staudt("cube")
        assert (s["vT"], s["eT"], s["vG"], s["eG"], s["total"], s["gamma_is_tree"]) == (8, 7, 6, 5, 2, True)
        cube, sch = BI.POLYS["cube"], BI.CUBE_SCHLEGEL
        tree = set(s["tree"])
        edges = VGroup(*[Line(pt(sch["pos"][a]), pt(sch["pos"][b])).set_stroke(YELLOW if (a, b) in tree else GREY_B,
                                                                                  6 if (a, b) in tree else 2)
                         for a, b in cube.edges])
        dots = VGroup(*[Dot(pt(sch["pos"][i]), radius=0.07) for i in range(cube.v)])
        ef = cube.edge_faces()
        gam = VGroup()
        for (a, b) in cube.edges:
            if (a, b) in tree:
                continue
            f1, f2 = ef[(a, b)]
            mid = (pt(sch["pos"][a]) + pt(sch["pos"][b])) / 2          # 經過被穿過那條邊的中點，彎成兩段
            gam.add(VMobject().set_points_as_corners([pt(sch["face_pt"][f1]), mid, pt(sch["face_pt"][f2])]).set_stroke(RED, 3))
        fdots = VGroup(*[Dot(pt(sch["face_pt"][k]), radius=0.08, fill_color=RED) for k in range(cube.f)])
        eq = Tex(r"%d-(%d+%d)+%d=%d" % (s["vT"], s["eT"], s["eG"], s["vG"], s["total"]), font_size=48).move_to(RIGHT * 3.6)
        assert_in_frame(edges, fdots, eq)
        self.play(ShowCreation(edges), FadeIn(dots), run_time=1.5)
        self.play(ShowCreation(gam), FadeIn(fdots), run_time=1.5)
        self.play(Write(eq))
        self.wait(1.0)
