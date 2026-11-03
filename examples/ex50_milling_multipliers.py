"""
範例 50：時滯微分方程與銑削顫振（milling_dde 的 D04、M03）

`combkit.dde_core`：N' = −N(t − τ) 的特徵根 λ_k = W_k(−τ)/τ（Lambert W）；τ = π/2 時最右根正好是 ±i。
`combkit.milling_core`：單自由度銑削（Insperger 2002 的參數）用半離散化算特徵乘子 μ：
    12100 rpm 的臨界切深 1.688 mm（一對共軛乘子穿出單位圓：二次 Hopf），18200 rpm 的 1.096 mm（實乘子從 −1 穿出：倍週期）。
先算、assert，再畫：`combkit.draw.mdraw.ComplexPlane` 上 12100 rpm、切深從 0.6 倍到 1.2 倍臨界值時乘子的移動。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex50_milling_multipliers.py MillingMultipliersExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import dde_core as DC
from combkit import milling_core as MC
from combkit.draw import mdraw as MD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

OMEGA = 12100.0


def check():
    lam = DC.malthus_roots(-1.0, math.pi / 2)
    top = lam[np.argmax(lam.real)]
    assert abs(top.real) < 1e-12 and abs(abs(top.imag) - 1) < 1e-12
    S = MC.screen_numbers()
    assert f"{S['wcrit_hopf_12100_mm']:.3f}" == "1.688" and f"{S['wcrit_pd_18200_mm']:.3f}" == "1.096"
    hb = MC.hbar_of(OMEGA, 0.05, "down", k=40)
    ws = np.linspace(0.6, 1.2, 25) * S["wcrit_hopf_12100_mm"] * 1e-3
    mus = [MC.max_mu_milling(OMEGA, w, hb) for w in ws]
    assert np.abs(mus[0]).max() < 1 < np.abs(mus[-1]).max()
    return S, ws, mus


class MillingMultipliersExample(ChuScene):
    def construct(self):
        S, ws, mus = check()
        self.show_header("範例 50  銑削的特徵乘子")
        cp = MD.ComplexPlane(radius=1.4, scale=2.0, center=LEFT * 2.5)
        label = Tex(r"\Omega=12100\ \mathrm{rpm},\quad w_{\mathrm{crit}}=" + f"{S['wcrit_hopf_12100_mm']:.3f}" + r"\ \mathrm{mm}",
                    font_size=32).move_to(RIGHT * 3.3 + UP * 1.5)
        assert_in_frame(cp, label)
        self.add(cp, label)
        dots = VGroup(*[Dot(cp.n2p(m), radius=0.05, fill_color=MD.COLORS["stable"]) for m in mus[0][np.abs(mus[0]) > 0.3]])
        self.add(dots)
        self.say("切深加大：一對共軛乘子穿出單位圓（二次 Hopf）")
        for w, mu in zip(ws[1:], mus[1:]):
            big = mu[np.abs(mu) > 0.3]
            col = MD.COLORS["unstable"] if np.abs(mu).max() > 1 else MD.COLORS["stable"]
            new = VGroup(*[Dot(cp.n2p(m), radius=0.05, fill_color=col) for m in big])
            self.play(Transform(dots, new), run_time=0.25)
        self.wait(1.0)
