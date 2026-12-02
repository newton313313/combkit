"""
範例 91：多重碎形格子、FFT 的蝴蝶圖與頻率格子（Lynch《Dynamical Systems with Applications using Python》第 18 章；lynch_ds 的 L1801–L1805）

`combkit.ds_image`（第 18 章：影像處理與 FFT；影像只從 scipy／skimage 內附的資料讀，不下載）。先算、assert，再畫：
    Program 18a 的 8 圈迴圈 ＝ 9 層 Kronecker 積 P⊗…⊗P（512×512，總和 1）；p. 474 的 M[10,10] = 0.0559 是 gamma 0.2 之後的值（= (p1^7 p4^2)^0.2）；
    定義 3 照字面 ＝ numpy.fft；自己的 radix-2 FFT 恰好 (N/2)log₂N 次乘法；
    例 4（Program 18d）：50 Hz 落在兩個頻率格子中間，振幅 0.7 只讀到 0.498（閉式 ＝ FFT）；N = 800 時讀到 0.700；
    例 5（Program 18e）：書上的橫軸 f 其實是 ν = (1 − f)/2；習題 18.8 的神經模組收斂到穩定不動點（不是混沌）。
`combkit.draw.ds_draw`：ImageFrame（像素座標的框）、FrameFlip（格子一層一層細分）、NumGrid（母圖）、DataBox.curve（振幅譜）、Butterfly。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex91_lynch_image.py LynchImageExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_image as D18
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    P = np.array(D18.BOOK_P).reshape(2, 2)
    M = D18.lattice(P, 9)
    assert M.shape == (512, 512) and abs(M.sum() - 1) < 1e-12
    assert abs(D18.lattice_entry(P, 10, 10, 9) - M[10, 10]) < 1e-20 and round(M[10, 10] ** 0.2, 4) == 0.0559
    x = np.random.default_rng(0).normal(size=16)
    assert np.abs(D18.dft_book(x) - np.fft.fft(x)).max() < 1e-12
    X, m = D18.fft_r2(x)
    assert np.abs(X - np.fft.fft(x)).max() < 1e-12 and m == D18.fft_mults(16) == 32
    D = D18.prog18d()
    k, f50, a50 = D18.peak(D["xf"], D["A0"], 50)
    dt = D["t"][1] - D["t"][0]
    Xk = D18.tone_amp(50, 0.7, k, 1000, dt) + D18.tone_amp(120, 1.0, k, 1000, dt)
    assert abs(2 / 1000 * abs(Xk) - a50) < 1e-9 and round(a50, 3) == 0.498
    D8 = D18.prog18d(Ns=800, fix_t=True)
    assert round(D18.peak(D8["xf"], D8["A0"], 50)[2], 6) == 0.7
    assert abs(D18.book_f_to_nu(0.547) - 0.2265) < 1e-9
    fx, ev = D18.neuro_fixed18()
    assert np.abs(ev).max() < 1 and round(fx[0], 3) == -1.020
    stages = [D18.nearest(D18.book_gray(D18.lattice(P, j)), 512) for j in range(1, 10)]
    return stages, D


class LynchImageExample(ChuScene):
    def construct(self):
        stages, D = check()
        self.show_header("範例 91  多重碎形格子與 FFT（Lynch 第 18 章）")
        g = DD.NumGrid(np.array(D18.BOOK_P).reshape(2, 2), cell=0.7, fmt="{:.2f}", font_size=24, lo=0, hi=0.4, center=5.6 * LEFT + 1.2 * UP)
        f = DD.ImageFrame((512, 512), width=3.0)
        f.move_to(2.6 * LEFT + 0.9 * UP)
        tr = ValueTracker(0)
        flip = DD.FrameFlip([f.image(a) for a in stages], tr, crossfade=False)
        s = DD.DataBox((0, 400), (0, 1.1), width=4.2, height=2.0, xticks=(0, 100, 200, 300, 400), yticks=(0, 0.5, 1), labels=("f", r"\lvert Y\rvert"))
        s.move_to(3.4 * RIGHT + 1.6 * UP)
        sp = s.curve(np.column_stack([D["xf"], D["A0"]]), DD.SPEC_COLOR, 1.6)
        bf = DD.Butterfly(8, width=3.4, height=2.2, center=3.4 * RIGHT + 1.6 * DOWN)
        assert_in_frame(Group(g, f, s, bf))
        self.add(g, f, flip)
        self.play(tr.animate.set_value(1), run_time=5, rate_func=linear)
        self.say("母圖套 9 層：", r"$P^{\otimes9}$", "，512×512")
        self.add(s)
        self.play(ShowCreation(sp), run_time=2)
        self.say("50 Hz 的 0.7 只讀到 0.498：落在兩個格子中間")
        self.wait(1)
        self.add(bf.dots, bf.in_labels, bf.out_labels)
        for st in bf.stages:
            self.play(ShowCreation(st), run_time=0.8)
        self.say("每層 4 個蝴蝶：12 次乘法，直接算要 64 次")
        self.wait(2)
        flip.clear_updaters()
