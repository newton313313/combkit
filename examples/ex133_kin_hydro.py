"""
範例 133：聲音比分子慢，高音死得快（Tong《Kinetic Theory》第 2 章後半；tong_kinetic K208–K212）

`combkit.kin_hydro`（純 Python）。先算、assert，再畫：
    Euler 矩陣 [[0,1,0],[1,0,1],[0,2/3,0]] 的特徵值 0、±sqrt(5/3) = ±1.291 ⇒ 300 K 氬的聲速 322.6 m/s（平均速率 398.7）；
    Navier–Stokes 3×3 的 numpy 特徵值對 (2.77)：1 MHz 的聲波衰減 γ = 6188.5 s^-1；衰減長度 v_s/γ：1 kHz 52.1 km、1 MHz 5.21 cm（∝ f^-2）。
`combkit.draw.kin_draw3`：stripes／stripes_update／wave_values（密度條紋往右跑）、decay_wave（邊跑邊變小的波）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex133_kin_hydro.py KinHydroExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import kin_hydro as H
from combkit.draw import kin_draw3 as K3
from combkit.draw import walk_draw as WD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    ev = np.sort(np.linalg.eigvals(H.euler_matrix()).real)
    assert f"{ev[2]:.3f}" == "1.291" and abs(ev[1]) < 1e-12
    S = H.summary_b()
    assert f"{S['vs']:.1f}" == "322.6" and f"{S['vbar']:.1f}" == "398.7"
    assert f"{S['gamma_1MHz']:.1f}" == "6188.5" and f"{S['gamma_1MHz_num']:.5g}" == f"{S['gamma_1MHz']:.5g}"
    L = S["Latt"]
    assert f"{L[1e3] / 1000:.1f}" == "52.1" and f"{L[1e6] * 100:.2f}" == "5.21"
    return S


class KinHydroExample(ChuScene):
    def construct(self):
        S = check()
        self.show_header("聲波：比分子慢，高音死得快")
        st = K3.stripes(K3.wave_values(60, 3), origin=2.2 * UP, width=9.0, height=0.7)
        lab = Tex(r"v_s=322.6\ {\rm m/s}<\langle v\rangle=398.7\ {\rm m/s}", font_size=32).next_to(st, DOWN, buff=0.3)
        self.add(st, lab)
        self.say("密度條紋以聲速往右跑")
        self.play(UpdateFromAlphaFunc(st, lambda m, a: K3.stripes_update(m, K3.wave_values(60, 3, phase=-4 * math.pi * a))),
                  run_time=3.0, rate_func=linear)
        ax = WD.plot_axes((0, 6, 1), (-1, 1, 0.5), width=6.0, height=2.2)
        ax.move_to(1.1 * DOWN)
        w = K3.decay_wave(ax, 3.0, 0.35, 0.0, 6.0)
        note = Tex(r"\gamma(1\,{\rm MHz})=6188.5\ {\rm s^{-1}},\quad L=v_s/\gamma\propto f^{-2}", font_size=28).next_to(ax, DOWN, buff=0.2)
        assert_in_frame(st, lab, ax, note)
        self.play(FadeIn(ax), FadeIn(w), FadeIn(note))
        self.say("黏滯與熱傳導讓波邊跑邊變小")
        self.play(UpdateFromAlphaFunc(w, lambda m, a: m.become(K3.decay_wave(ax, 3.0, 0.35, 4 * a, 6.0))), run_time=3.0)
        self.wait(1.0)
