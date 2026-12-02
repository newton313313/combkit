"""
範例 160：猜拳＋環境回饋（arXiv:1710.11249）——軌道一直繞，但守恆量 H = D(x) + μD(w) 把它關在單體內部。

先算、assert（H 沿 (y, z) 座標的高精度解相對變動 < 1e-9；中心是平衡點），再畫：單體三角形裡的物種軌道與環境軌道、
下方 H(t) 的水平線。調色盤「赤陶裁判」來自 combkit.draw.rps_draw（背景 #1B1A17）。正本：etudiant\\topics\\rps_delay。

在 examples/ 資料夾裡執行：
    manimgl ex160_rps_delay.py RpsExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from manimlib import *

from combkit import rps as R
from combkit.draw import rps_draw as RD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

X0 = (0.5, 0.3, 0.2)
MU = 0.1


def run():
    t, lx, lw = R.solve(x0=X0, mu=MU, T=120.0, t_eval=np.linspace(0, 120, 1201))
    x, w = np.exp(lx), np.exp(lw)
    Hs = np.array([R.H(a, b, MU) for a, b in zip(x, w)])
    return t, x, w, Hs


def check(data):
    t, x, w, Hs = data
    assert np.max(np.abs(Hs - Hs[0])) / Hs[0] < 1e-9
    c = np.full(3, 1 / 3)
    dx, dw = R.rhs_xw(c, c, MU)
    assert np.max(np.abs(dx)) < 1e-15 and np.max(np.abs(dw)) < 1e-15
    assert np.allclose(x.sum(axis=1), 1) and np.allclose(w.sum(axis=1), 1)
    return True


class RpsExample(ChuScene):
    def construct(self):
        data = run()
        check(data)
        t, x, w, Hs = data
        self.camera.background_rgba = list(color_to_rgba("#1B1A17"))
        self.show_header("猜拳＋環境回饋：守恆量是圍欄")
        tx = RD.simplex(side=3.0).shift(LEFT * 3.3 + UP * 0.9)
        tw = RD.simplex(side=3.0).shift(RIGHT * 0.4 + UP * 0.9)
        px = RD.simplex_path(tx, x, color=RD.HCON)
        pw = RD.simplex_path(tw, w, color=RD.ENV)
        names = VGroup(Tex("x").next_to(tx, DOWN, buff=0.15), Tex("w").set_color(RD.ENV).next_to(tw, DOWN, buff=0.15))
        self.play(ShowCreation(tx), ShowCreation(tw), FadeIn(names))
        self.play(ShowCreation(px), ShowCreation(pw), run_time=4)
        self.say("物種輪流領先；環境跟在後面慢慢轉")
        ax = RD.line_axes((0, 120, 40), (0, 2, 1), width=4.2, height=2.0).shift(RIGHT * 4.6 + DOWN * 1.8)
        hc = RD.curve(ax, t, Hs - Hs[0] + 1.0, RD.HCON)
        lab = Tex(f"H={Hs[0]:.4f}").scale(0.6).next_to(ax, UP, buff=0.1)
        assert_in_frame(VGroup(tx, tw, px, pw, ax, hc, lab, names))
        self.play(ShowCreation(ax), ShowCreation(hc), FadeIn(lab))
        self.say("$H=D(x)+\\mu D(w)$", " 一直不變：軌道到不了邊界")
        self.wait(1.0)
