"""
範例 94：振子閾值邏輯——FitzHugh–Nagumo 振子做的半加器、乘法器的真值表、Josephson 結的閾值（Lynch《Dynamical Systems with Applications using Python》第 21 章；lynch_ds 的 L2101–L2106）

`combkit.ds_oscill`（第 21 章：二元振子計算）。先算、assert，再畫：
    FHN（α = γ = ε = 0.1）的振盪閾值＝Hopf 點 C_T = 0.5421；書上半加器的權重 0.8、0.45、1.5 讓 (21.9) 的 T 可以是 (9/20, 4/5) 裡任何數（精確）；
    Program 21b 照印的 du3 括號讓 u3 ≡ 0（O1 永遠不振），改好後 O1 = 0110（和）、O2 = 0001（進位）；
    2×2 乘法器的 16 列真值表（圖 23.3(a)）＝A·B 的二進位；Josephson 結在 κ = 1 鞍結，κ = 1.4 的極限環 0.479 ≤ Ω ≤ 1.717（圖 21.9）。
`combkit.draw.ds_draw`：OscCircuit（圖 21.6(a)）、SpikeStrips（圖 21.6(b)）、DataBox。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex94_lynch_oscill.py LynchOscillExample
"""
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_oscill as D21
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    CH1, CH2, _, _ = D21.fhn_hopf()
    assert abs(CH1 - 0.5420729687) < 1e-9 and abs(CH2 - 6.6674085128) < 1e-9
    assert D21.half_window() == (Fraction(9, 20), Fraction(4, 5)) and Fraction(9, 20) < CH1 < Fraction(4, 5)
    pr, fx = D21.prog21b(False), D21.prog21b(True)
    assert np.abs(pr["U"][:, 2]).max() == 0.0                                    # 照印：O1 的 u3 永遠是 0
    assert fx["bits"][2] == [0, 1, 1, 0] and fx["bits"][3] == [0, 0, 0, 1]
    assert [r[1] for r in D21.mult_table()] == list(D21.BOOK_MULT) == D21.mult_logic()
    assert D21.jj_eq(1.2) == [] and len(D21.jj_eq(1.0)) == 1
    lo, hi = D21.jj_omega_range(1.4)
    assert abs(lo - 0.479) < 0.002 and abs(hi - 1.717) < 0.002
    return fx, D21.prog21c()


NODES = [("I1", "$I_1$", (-1.5, 0.8), "in"), ("I2", "$I_2$", (-1.5, -0.8), "in"), ("O1", "$O_1$", (0.5, 0.8), "osc"), ("O2", "$O_2$", (0.5, -0.8), "osc"),
         ("Q1", r"$\hat O_1$", (1.6, 0.8), "out"), ("Q2", r"$\hat O_2$", (1.6, -0.8), "out")]
EDGES = [("I1", "O1", "$w_1$", 1), ("I2", "O1", None, 1), ("I1", "O2", None, 1), ("I2", "O2", "$w_2$", 1), ("O2", "O1", "$x_1$", -1), ("O1", "Q1", None, 0), ("O2", "Q2", None, 0)]


class LynchOscillExample(ChuScene):
    def construct(self):
        fx, P = check()
        self.show_header("範例 94  振子閾值邏輯（Lynch 第 21 章）")
        cir = DD.OscCircuit(NODES, EDGES, center=4.7 * LEFT + 1.2 * UP, radius=0.32)
        st = DD.SpikeStrips(["$I_1$", "$I_2$", "$O_1$", "$O_2$"], 2000, width=5.6, row_h=0.45, xticks=(0, 1000, 2000), center=1.8 * RIGHT + 1.4 * UP)
        tr = VGroup(*[st.trace(k, fx["t"], fx["U"][:, k], DD.IN_COLOR if k < 2 else DD.OUT_COLOR, 1.2) for k in range(4)])
        edges = [0, 500, 1000, 1500, 2000]
        bt = VGroup(*[st.bit_texts(k, edges, fx["bits"][k]) for k in (2, 3)])
        jj = DD.DataBox((-1.1, 1.1), (0, 1.8), width=3.0, height=1.9, xticks=(-1, 0, 1), yticks=(0, 1), labels=(r"\sin\varphi", r"\Omega"))
        jj.move_to(1.8 * RIGHT + 1.7 * DOWN)
        cj = jj.curve(np.column_stack([P["s"], P["Om"]]), DD.UNSTABLE_COLOR, 1.8)
        assert_in_frame(Group(cir, st, jj))
        self.play(FadeIn(cir), FadeIn(st))
        self.play(ShowCreation(tr), run_time=3, rate_func=linear)
        self.add(bt)
        cir.set_on("O1")
        self.say("和＝XOR：O1 只有一個輸入時振；進位＝AND：O2 兩個都開才振")
        self.wait(1.5)
        self.play(FadeIn(jj), ShowCreation(cj, run_time=2))
        self.say("Josephson 結：κ = 1.4 的極限環（圖 21.9）")
        self.wait(1.5)
