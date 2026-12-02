"""
範例 89：Koch 方形與多重碎形譜（Lynch《Dynamical Systems with Applications using Python》第 17 章；lynch_ds 的 L1701–L1707）

`combkit.ds_maps` 的第 17 章（碎形與多重碎形）。先算、assert，再畫：
    Koch 方形第 k 階的面積：書上的級數（Fraction）＝ 2 − (5/9)^k ＝ 鞋帶公式；格子繞數只有 0、1（沒有重疊）；頂點都在菱形 |x−½|+|y−½| ≤ 1（面積 2）裡；
    倒 Koch 方形面積 (5/9)^k → 0；維數都是 ln5/ln3 ＝ Moran 方程的根；
    多重碎形 Cantor 集（例 17.4(ii)，p = 1/9、8/9）：k = 500 的參數曲線和數值 Legendre 差 < 0.007，兩端 f = 0；
    習題 17.8（Koch，p = 1/3、1/6 各兩段）：兩端的 f 都是 ln2/ln3 ＝ 0.6309，不是 0。
`combkit.draw.ds_draw`：fill_poly（Koch 方形）、poly_fill、DataBox.curve（f(α)）、track_dot。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex89_lynch_fractals.py LynchFractalsExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_maps as D17
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    from fractions import Fraction as F
    for k in range(5):
        A = D17.koch_square_area(k)
        assert A == 2 - F(5, 9) ** k and abs(D17.shoelace(D17.island(k, "square", 4)) - float(A)) < 1e-9
        assert abs(D17.shoelace(D17.island(k, "square", 4, True)) - float(F(5, 9) ** k)) < 1e-9
        z = D17.island(k, "square", 4)
        assert float(np.max(np.abs(z.real - 0.5) + np.abs(z.imag - 0.5))) <= 1 + 1e-12
    X, Y, h = D17.lattice_cells(3)
    W = D17.winding(D17.island(3, "square", 4), X, Y)
    assert set(np.unique(W)) <= {0, 1} and abs(int(W.sum()) * h * h - float(D17.koch_square_area(3))) < 1e-9
    assert abs(D17.moran_dim([1 / 3] * 5) - math.log(5) / math.log(3)) < 1e-9
    p = (1 / 9, 8 / 9)
    qs = np.linspace(-80, 80, 16001)
    aa, ff = D17.binom_spectrum(500, ((p[0], 1), (p[1], 1)))
    assert np.max(np.abs(ff - D17.legendre(aa, qs, D17.tau_c(qs, p)))) < 0.007 and ff[0] == ff[-1] == 0
    e8 = D17.spec_ends(D17.EX8)
    assert round(e8["f_amin"], 4) == round(e8["f_amax"], 4) == 0.6309
    a8, f8 = D17.alpha_c(np.linspace(-60, 60, 601), [1 / 3, 1 / 3, 1 / 6, 1 / 6])
    assert abs(f8[0] - 0.6309297535714574) < 1e-6 and abs(f8[-1] - 0.6309297535714574) < 1e-6
    a2, f2 = D17.alpha_c(np.linspace(-60, 60, 601), p)
    return np.column_stack([a2, f2]), np.column_stack([a8, f8])


class LynchFractalsExample(ChuScene):
    def construct(self):
        L2, L8 = check()
        self.show_header("範例 89  Koch 方形與多重碎形譜（Lynch 第 17 章）")
        s = DD.DataBox((-0.55, 1.55), (-0.55, 1.55), width=3.2, height=3.2, xticks=(0, 1), yticks=(0, 1), labels=("x", "y"))
        s.move_to(4.6 * LEFT + 0.3 * UP)
        dia = s.curve(np.array([[0.5, -0.5], [1.5, 0.5], [0.5, 1.5], [-0.5, 0.5], [0.5, -0.5]]), GREY_B, 1.5)
        sq = [DD.fill_poly(s, c2, DD.FRACTAL_COLOR, 0.45, 1.5) for c2 in (np.column_stack([z.real, z.imag]) for z in (D17.island(k, "square", 4) for k in range(4)))]
        t = DD.DataBox((-0.1, 1.1), (-0.1, 1.1), width=2.4, height=2.4, xticks=(0, 1), yticks=(0, 1), labels=("x", "y"))
        t.move_to(1.0 * LEFT + 0.3 * UP)
        zi = D17.island(3, "square", 4, True)
        inv = DD.fill_poly(t, np.column_stack([zi.real, zi.imag]), DD.CELL_COLOR, 0.45, 1.5)
        f = DD.DataBox((0, 2.1), (0, 0.8), width=3.6, height=2.8, xticks=(0, 1, 2), yticks=(0, 0.4, 0.8), labels=(r"\alpha", r"f(\alpha)"))
        f.move_to(4.3 * RIGHT + 0.3 * UP)
        c2 = f.curve(L2, YELLOW, 2.5)
        c8 = f.curve(L8, DD.UNSTABLE_COLOR, 2.5)
        tr = ValueTracker(0)
        dot = DD.track_dot(f, L2[:, 0] + 1j * L2[:, 1], tr, color=YELLOW)
        assert_in_frame(Group(s, t, f))
        self.add(s, dia, t, f)
        self.play(FadeIn(sq[0]))
        for a, b in zip(sq, sq[1:]):
            self.play(FadeOut(a), FadeIn(b), run_time=0.8)
        self.say("Koch 方形的面積", r"$2-(5/9)^k$", "：填滿菱形")
        self.play(FadeIn(inv))
        self.say("往裡長：面積", r"$(5/9)^k\to0$", "，維數一樣是 1.4650")
        self.wait(1)
        self.play(ShowCreation(c2), ShowCreation(c8), run_time=2)
        self.play(tr.animate.set_value(1), run_time=4, rate_func=linear)
        self.say("紅：習題 17.8 的兩端是 0.6309，不是 0")
        self.wait(2)
        for q in dot.get_family():
            q.clear_updaters()
