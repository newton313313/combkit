"""
範例 52：Chern–Simons 作用量只定義到整數（freed_cs 的 C04、C05）

`combkit.cs_core`：SU(2)、level k 的內積 ⟨a⊗b⟩ = −k/(8π²) Tr(ab)（Freed 1992 (6.2)）。
刺蝟映射 g = cos f(r) + i sin f(r) x̂·σ、f = π(1 − r) 的映射度 (1/24π²)∫Tr(g⁻¹dg)³ = −1（dx∧dy∧dz 定向）；
沿 A_t = t g⁻¹dg 的作用量 S(t) = k(3t² − 2t³)·deg g：t = 0 與 t = 1 規範等價，作用量卻差 k·deg ∈ ℤ。
先算、assert，再畫：`combkit.draw.cdraw.PhaseDial`（ℝ/ℤ 刻度盤）上 e^{2πiS(t)} 繞 k 圈回到原點。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex52_freed_cs_action.py CSActionExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import cs_core as CS
from combkit.draw import cdraw as CD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

K = 2


def check():
    deg = CS.hedgehog_degree(1)
    assert abs(deg + 1) < 1e-6
    assert abs(CS.path_action_numeric(0.5, K, 1) - CS.path_action(0.5, K, -1)) < 1e-6
    ts = np.linspace(0, 1, 61)
    return round(deg), ts, [CS.path_action(t, K, round(deg)) for t in ts]


class CSActionExample(ChuScene):
    def construct(self):
        deg, ts, S = check()
        self.show_header("範例 52  作用量只定義到整數")
        dial = CD.PhaseDial(radius=1.6, center=LEFT * 2.6)
        label = Tex(r"S(A_t)=k(3t^2-2t^3)\deg g,\quad k=" + str(K) + r",\ \deg g=" + str(deg), font_size=32)
        label.move_to(RIGHT * 3.0 + UP * 1.5)
        assert_in_frame(dial, label)
        self.add(dial, label)
        dot = dial.dot(S[0], radius=0.1)
        self.add(dot)
        self.say("從 A = 0 走到純規範 ", "$g^{-1}dg$", "：刻度盤繞 ", f"${abs(K * deg)}$", " 圈回原點")
        self.play(ShowCreation(dial.spiral(S[0], S[-1])), run_time=3.0)
        for s in S[1:]:
            self.play(dot.animate.move_to(dial.point(s)), run_time=0.05)
        self.wait(1.0)
