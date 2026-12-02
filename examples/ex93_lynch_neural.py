"""
範例 93：delta 學習律是動態系統、Hopfield 的能量谷底、混沌神經模組（Lynch《Dynamical Systems with Applications using Python》第 20 章；lynch_ds 的 L2001–L2006）

`combkit.ds_neural`（第 20 章：神經網路）。先算、assert，再畫：
    線性神經元的批次 delta 律：w_{n+1} − w* = (I − ηR)(w_n − w*)，η < 2/λ_max(R) = 1.056 才收斂（波士頓 3 個屬性；sklearn 內附的資料）；
    例 5 的 Hopfield：W = (1/5)Σ x xᵀ − (3/5)I；非同步一步 ΔE = −2|v_i| ≤ 0；32 個狀態裡 8 個不動點全在 E = −6/5（含混合態 sgn(x1 − x2 + x3)）；
    (20.9) 的最小混沌神經模組：P11 = (−1.2804, 1.6951)、倍率 −3.149、−0.255（翻轉鞍點）。
`combkit.draw.ds_draw`：NeuronUnit（圖 20.1）、RecurrentNet（Hopfield）、PatternGrid（±1 圖樣）、LogBox、DataBox、ScatterImage。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex93_lynch_neural.py LynchNeuralExample
"""
import itertools
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_neural as D20
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    S = D20.lin_system()
    assert abs(S["eta_crit"] - 2 / S["eig"].max()) < 1e-15 and abs(S["eta_crit"] - 1.0556) < 1e-4
    gd = {eta: D20.lin_gd(eta, 40) for eta in (0.5, 1.2)}
    assert gd[0.5][-1] < 1e-3 and gd[1.2][-1] > 1e3                     # 倍率 max|1 − ηλ| = 0.845 vs 1.274
    for s in itertools.product([-1, 1], repeat=5):
        for i in range(5):
            v = int(D20.W5[i] @ np.array(s))
            s2 = list(s)
            s2[i] = D20.hsgn(v, s[i])
            assert D20.energy(s2) - D20.energy(s) == (Fraction(-2 * abs(v), 5) if s2[i] != s[i] else 0)
    fs = D20.fixed_states()
    assert len(fs) == 8 and {D20.energy(s) for s in fs} == {Fraction(-6, 5)}
    F = D20.nm_fixed(D20.NM_CHAOS)
    assert len(F) == 1 and np.allclose(F[0]["z"], [-1.2804, 1.6951], atol=6e-5)
    assert np.allclose(np.sort(np.real(F[0]["eig"])), [-3.1487, -0.2550], atol=6e-5)
    return gd, fs, F[0]


class LynchNeuralExample(ChuScene):
    def construct(self):
        gd, fs, P11 = check()
        self.show_header("範例 93  神經網路（Lynch 第 20 章）")
        nu = DD.NeuronUnit(inputs=("$x_1$", "$x_2$", "$x_3$"), wlabels=("$w_1$", "$w_2$", "$w_3$"), center=4.0 * LEFT + 1.5 * UP, width=4.6, height=2.0)
        nu.set_weights([0.22, -0.05, -0.21])
        lb = DD.LogBox((0, 40), dec=(-8, 4), width=4.0, height=1.6, xticks=(0, 20, 40), ystep=4, labels=("n", r"\lVert\mathbf w_n-\mathbf w^*\rVert"))
        lb.move_to(4.0 * LEFT + 1.6 * DOWN)
        c1 = lb.lcurve(np.arange(41), gd[0.5], DD.STABLE_COLOR, 2)
        c2 = lb.lcurve(np.arange(41), gd[1.2], DD.UNSTABLE_COLOR, 2)
        rn = DD.RecurrentNet(5, R=1.1, labels=[f"${k + 1}$" for k in range(5)], center=1.0 * RIGHT + 1.3 * UP)
        rn.set_weights(D20.W5)
        rows = VGroup(*[DD.PatternGrid(s, cell=0.22, center=(4.9 * RIGHT + (2.4 - 0.36 * k) * UP)) for k, s in enumerate(fs)])
        h = DD.DataBox((-15, 5), (-5, 5), width=4.2, height=1.7, xticks=(-15, -5, 5), yticks=(-5, 0, 5), labels=("x", "y"))
        h.move_to(2.4 * RIGHT + 1.6 * DOWN)
        Z = D20.nm_orbit(D20.NM_CHAOS, 0.0, 2.0, 6000)
        sc = DD.ScatterImage(h, Z[:, 0], Z[:, 1], color=GREY_A, px=2.0, dilate=2, floor=0.6)
        pt = h.dots([P11["z"]], DD.SADDLE_COLOR, 0.07)
        assert_in_frame(Group(nu, lb, rn, rows, h))
        self.add(nu, lb)
        self.play(ShowCreation(c1), ShowCreation(c2), run_time=2)
        self.say("學習律是動態系統：", r"$\eta<2/\lambda_{\max}$", "才收斂")
        self.wait(1.5)
        self.add(rn, rows)
        for s in fs[:3]:
            rn.set_state(s)
            self.wait(0.5)
        self.say("8 個不動點都在能量", r"$-\frac65$", "的谷底")
        self.wait(1.5)
        self.add(h, sc, pt)
        self.say("兩個神經元的迭代就是混沌；黃點是翻轉鞍點")
        self.wait(2)
