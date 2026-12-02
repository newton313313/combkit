"""
範例 158：Kac (1974) 的電報方程——從一點出發的粒子，t 時刻的分布＝兩根原子（還沒撞過）＋連續的尾流（Goldstein 1951）。

先算、assert（總質量 1、原子重 e^{−at}/2），再畫：光錐內的象牙色連續部分隨 t 長大，兩根珊瑚箭頭在 x = ±vt 變矮。
調色盤「電報黃銅」來自 combkit.draw.kac_draw（背景 #14181F 用 self.camera 設定）。正本：etudiant\\topics\\kac_telegraph。

在 examples/ 資料夾裡執行：
    manimgl ex158_kac_telegraph.py KacTelegraphExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from manimlib import *

from combkit import kac as K
from combkit.draw import kac_draw as KD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

TIMES = [0.4, 1.0, 2.0, 3.0]


def check():
    for t in TIMES:
        assert abs(K.green_mass(t) - 1) < 1e-8
    assert abs(K.atom_weight(1.0, 3.0) - 0.0249) < 1e-4
    return True


class KacTelegraphExample(ChuScene):
    def construct(self):
        check()
        self.camera.background_rgba = list(color_to_rgba("#14181F"))
        self.show_header("Kac 的電報方程：尖峰加尾流")
        ax = KD.line_axes((-3.2, 3.2, 1), (0, 0.6, 0.2), width=10, height=4.4).shift(DOWN * 0.3)
        self.play(ShowCreation(ax))
        prev = None
        for t in TIMES:
            x = np.linspace(-t, t, 301)
            g = KD.curve(ax, x, K.green(x, t), KD.TELE, 4)
            w = K.atom_weight(1.0, t)
            atoms = VGroup(*[Arrow(ax.c2p(s * t, 0), ax.c2p(s * t, min(w, 0.58)), buff=0).set_color(KD.CONE) for s in (1, -1)])
            grp = VGroup(g, atoms)
            assert_in_frame(grp)
            if prev is None:
                self.play(ShowCreation(g), GrowArrow(atoms[0]), GrowArrow(atoms[1]))
            else:
                self.play(ReplacementTransform(prev, grp), run_time=1.2)
            self.say("$t=" + f"{t:g}" + "$", "：每根原子重 ", "$e^{-t}/2=" + f"{w:.3f}" + "$")
            prev = grp
        self.say("連續部分＋兩根原子＝1，全部在光錐 ", "$|x|\\le vt$", " 之內")
        self.wait(1.0)
