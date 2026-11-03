"""
範例 53：楔積就是行列式；ℝP² 的三張座標卡（tu_manifolds 的 T0302、T0702）

`combkit.tu_core`：k-張量存成 numpy 陣列，wedge(T, S) = A(T⊗S)/(k! l!)（Tu (3.4)），wedge_shuffle 用洗牌公式 (3.6)，兩者相等；
e^1∧e^2(v, w) = det[v w]（Proposition 3.27）：v = (3, 1)、w = (1, 2) 給 5，交換 v、w 給 −5。
ℝP² 的標準座標卡 φ_i（除以第 i 個齊次座標再刪掉它，§7.7）：[2:1:4] ↦ (0.5, 2)、(2, 4)、(0.5, 0.25)。
先算、assert，再畫：`combkit.draw.tdraw.parallelogram`（有號面積換色）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex53_tu_wedge_charts.py TuWedgeChartsExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import tu_core as TU
from combkit.draw import tdraw as TD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

V, W = (3.0, 1.0), (1.0, 2.0)
X = (2.0, 1.0, 4.0)


def check():
    e12 = TU.covector_basis(2, (0, 1))
    a, b = np.eye(2)
    assert np.allclose(TU.wedge(a, b), TU.wedge_shuffle(a, b)) and np.allclose(TU.wedge(a, b), e12)
    vw, wv = TU.evaluate(e12, V, W), TU.evaluate(e12, W, V)
    assert abs(vw - 5) < 1e-12 and abs(wv + 5) < 1e-12
    charts = [tuple(TU.rp_chart(i, X)) for i in range(3)]
    assert np.allclose(charts, [(0.5, 2.0), (2.0, 4.0), (0.5, 0.25)])
    return round(vw), round(wv), charts


class TuWedgeChartsExample(ChuScene):
    def construct(self):
        vw, wv, charts = check()
        self.show_header("範例 53  楔積＝行列式；ℝP² 的座標卡")
        origin = np.array([-5.0, -1.8, 0])
        pg = TD.parallelogram(V, W, origin=origin, scale=0.9)
        lab = Tex(rf"e^1\wedge e^2(v,w)=\det\begin{{bmatrix}}3&1\\1&2\end{{bmatrix}}={vw}", font_size=34).move_to(UP * 2.2 + LEFT * 2.2)
        assert_in_frame(pg, lab)
        self.say("兩個餘向量的楔積，吃兩個向量吐出有號面積")
        self.play(Write(lab), FadeIn(pg), run_time=1.5)
        pg2 = TD.parallelogram(W, V, origin=origin, scale=0.9)
        self.say("交換 ", "$v,w$", f"：面積變號，得 ", f"${wv}$")
        lab2 = Tex(rf"e^1\wedge e^2(w,v)=\det\begin{{bmatrix}}1&3\\2&1\end{{bmatrix}}={wv}", font_size=34).move_to(lab)
        self.play(Transform(pg, pg2), Transform(lab, lab2), run_time=1.0)
        rows = VGroup(*[Tex(rf"\varphi_{i}([2:1:4])=({c[0]:g},\ {c[1]:g})", font_size=32) for i, c in enumerate(charts)])
        rows.arrange(DOWN, aligned_edge=LEFT, buff=0.3).move_to(RIGHT * 3.2 + DOWN * 0.6)
        assert_in_frame(rows)
        self.say("同一點在 ", "$\\mathbb{R}P^2$", " 的三張座標卡上")
        self.play(LaggedStartMap(FadeIn, rows, lag_ratio=0.4), run_time=2.0)
        self.wait(1.5)
