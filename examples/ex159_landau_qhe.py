"""
範例 159：磁場裡的粒子（Tong《Solid State Physics》第 1 章）——古典的圓同時回家，量子的能量一格一格。

先算、assert（五個速率的週期都等於 2π/ω_B；Landau 能階 (n+½)ħω_B），再畫：左邊五個金色的圓（半徑 0.2…1.0），
右邊霜白能階梯。調色盤「極光迴旋」來自 combkit.draw.landau_draw（背景 #0B1220）。正本：etudiant\\topics\\landau_qhe。

在 examples/ 資料夾裡執行：
    manimgl ex159_landau_qhe.py LandauExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from manimlib import *

from combkit import landau as L
from combkit.draw import landau_draw as LD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

SPEEDS = [0.2, 0.4, 0.6, 0.8, 1.0]


def check():
    T = 2 * math.pi
    for v in SPEEDS:                                   # 一個週期後回到出發點，與速率無關
        x, y, _, _ = L.cyclotron(np.array([0.0, T]), v, 1.0, (0.0, 1.0), 0.0)
        assert abs(x[1] - x[0]) < 1e-12 and abs(y[1] - y[0]) < 1e-12
    xs = np.linspace(-8, 8, 4001)
    for n in range(4):                                  # H_k ψ = (n+½) ψ（有限差分）
        psi = L.landau_psi(n, 0.0, xs)
        h = xs[1] - xs[0]
        Hpsi = -0.5 * (np.roll(psi, -1) - 2 * psi + np.roll(psi, 1)) / h ** 2 + L.potential_k(xs, 0.0) * psi
        E = float(np.sum(psi * Hpsi) / np.sum(psi * psi))
        assert abs(E - (n + 0.5)) < 1e-3, (n, E)
    return True


class LandauExample(ChuScene):
    def construct(self):
        check()
        self.camera.background_rgba = list(color_to_rgba("#0B1220"))
        self.show_header("磁場裡的粒子：古典繞圈、量子分格")
        ax = LD.plane_axes(1.3, 4.6).shift(LEFT * 3.2 + DOWN * 0.2)
        self.play(ShowCreation(ax))
        T = 2 * math.pi
        ts = np.linspace(0, T, 241)
        orbits = VGroup(*[LD.curve(ax, *L.cyclotron(ts, v, 1.0, (0.0, 1.0), 0.0)[:2], LD.GOLDS[i], 3)
                          for i, v in enumerate(SPEEDS)])
        self.play(LaggedStartMap(ShowCreation, orbits, lag_ratio=0.15), run_time=2.5)
        self.say("五個速率、五個半徑，週期都是 ", "$2\\pi/\\omega_B$")
        lad = LD.line_axes((0, 1, 1), (0, 4, 1), width=3.6, height=4.4).shift(RIGHT * 3.4 + DOWN * 0.2)
        rungs = LD.level_ladder(lad, [n + 0.5 for n in range(4)], 0.05, 0.95, LD.AURORA[:4], 4)
        labels = VGroup(*[Tex(f"({n}+\\tfrac12)\\hbar\\omega_B").scale(0.55).set_color(LD.AURORA[n])
                          .next_to(lad.c2p(1.0, n + 0.5), RIGHT, buff=0.15) for n in range(4)])
        assert_in_frame(VGroup(ax, orbits, lad, rungs, labels))
        self.play(ShowCreation(lad), LaggedStartMap(ShowCreation, rungs, lag_ratio=0.2), run_time=1.5)
        self.play(FadeIn(labels))
        self.say("量子化之後：能量只能是 ", "$(n+\\tfrac12)\\hbar\\omega_B$")
        self.wait(1.0)
