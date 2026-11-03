"""
範例 74：環面的 Gauss 曲率（tu_dg 的 G0301、G0502）

`combkit.dg_core`：torus(R, r) 由參數式算出第一、第二基本形式與形狀算子，K = det L。
R=2, r=1 時 K = cos u/(2+cos u)：外赤道 1/3、頂上 0、內赤道 −1。
先算、assert，再畫：依 K 上色的網格用 `combkit.draw.tdraw.k_mesh`，投影用 `View3D`。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex74_dg_torus_curvature.py DgTorusCurvatureExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install -e 就不需要）

import numpy as np
from manimlib import *

from combkit import dg_core as DG
from combkit.draw import tdraw as TD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    S = DG.torus(2, 1)
    vals = [float(S.K(u, 0.0)) for u in (0.0, np.pi / 2, np.pi)]
    assert DG.near(vals[0], 1 / 3) and DG.near(vals[1], 0) and DG.near(vals[2], -1)
    return S, vals


class DgTorusCurvatureExample(ChuScene):
    def construct(self):
        S, vals = check()
        self.show_header("環面的 Gauss 曲率")
        view = TD.View3D(theta=-30, phi=62, scale=0.95, center=np.array([-2.6, -0.1, 0.0]))
        mesh = TD.k_mesh(view, S)
        rows = VGroup(Tex(r"K=\frac{\cos u}{2+\cos u}"),
                      Tex(rf"u=0:\ K=\tfrac13").set_color(GREEN),
                      Tex(r"u=\tfrac{\pi}{2}:\ K=0"),
                      Tex(r"u=\pi:\ K=-1").set_color(RED)).arrange(DOWN, aligned_edge=LEFT, buff=0.35).move_to(np.array([3.6, 0.2, 0.0]))
        assert_in_frame(rows)
        self.play(FadeIn(mesh), run_time=1.5)
        self.say("外側像球，", "$K>0$", "；內側像馬鞍，", "$K<0$", wait=0.2)
        self.play(LaggedStartMap(FadeIn, rows, lag_ratio=0.4), run_time=2.5)
        self.wait(2.0)
