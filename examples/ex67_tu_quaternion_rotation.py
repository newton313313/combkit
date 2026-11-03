"""
範例 67：單位四元數轉 ℝ³（tu_manifolds 的 T3403）

`combkit.tu_appx`：from_axis(n, θ) 給 q = cos(θ/2) + sin(θ/2)(n₁i + n₂j + n₃k)，rot_matrix(q) 給 v ↦ qvq⁻¹ 的矩陣。
q 與 −q 給同一個旋轉；繞空間對角線轉 120° 是三軸輪換。
先算、assert，再畫：座標架用 `combkit.draw.tdraw.Frame3D`，投影用 `View3D`。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex67_tu_quaternion_rotation.py TuQuaternionRotationExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install -e 就不需要）

import numpy as np
from manimlib import *

from combkit import tu_appx as TX
from combkit.draw import tdraw as TD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

N = (1, 1, 1)
THETA = 2 * math.pi / 3


def check():
    q = TX.from_axis(N, THETA)
    R = np.array(TX.rot_matrix(q), dtype=float)
    assert np.allclose(R, [[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    assert np.allclose(R, np.array(TX.rot_matrix(TX.Quat(*[-x for x in q.t()])), dtype=float))
    return R


class TuQuaternionRotationExample(ChuScene):
    def construct(self):
        R = check()
        self.show_header("範例 67  單位四元數轉 ℝ³")
        view = TD.View3D(theta=-60, phi=70, scale=1.3, center=np.array([-3.0, -0.4, 0]))
        fr = TD.Frame3D(view)
        e1 = Tex(r"q=\frac{1+\mathbf i+\mathbf j+\mathbf k}2,\quad v\mapsto qvq^{-1}", font_size=32).move_to(RIGHT * 3.0 + UP * 1.5)
        e2 = Tex(r"R=\begin{pmatrix}0&0&1\\1&0&0\\0&1&0\end{pmatrix}", font_size=32).move_to(RIGHT * 3.0 + UP * 0.1)
        e3 = Tex(r"R(q)=R(-q)", font_size=32).set_color(TD.COLORS["form"]).move_to(RIGHT * 3.0 + DOWN * 1.2)
        assert_in_frame(fr, e1, e2, e3)
        self.say("繞空間對角線轉 ", "$120^\\circ$", "：三軸輪換")
        self.play(FadeIn(fr), FadeIn(e1), run_time=1.2)
        self.play(UpdateFromAlphaFunc(fr, lambda m, a: m.set_rotation(np.array(TX.rot_matrix(TX.from_axis(N, a * THETA)), dtype=float))), run_time=3.0)
        self.play(FadeIn(e2), run_time=0.8)
        self.say("$q$", " 與 ", "$-q$", " 給同一個旋轉")
        self.play(FadeIn(e3), run_time=0.8)
        self.wait(1.5)
