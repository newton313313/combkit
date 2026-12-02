"""
範例 92：logistic 的脈衝控制、Hénon 的 OGY 三角形、Lorenz 的主從同步（Lynch《Dynamical Systems with Applications using Python》第 19 章；lynch_ds 的 L1901–L1906）

`combkit.ds_control`（第 19 章：混沌控制與同步）。先算、assert，再畫：
    μ = 4：C^p = 2^p tanφ cot(2^p φ)（x = sin²φ）；|C^p| < 1 的範圍是 1、2、4、8 段（書上數成 3、7、14：有幾條垂直線是 f^p = 0 的極點）；
    圖 19.3 的 k = x_S / f^p(x_S) 三位小數都對；
    Hénon x′ = 1.2 + 0.4y − x²：J − CK 的極點在單位圓內 ⇔ (k1, k2) 在三角形裡（Jury 條件 vs 特徵值）；
    Pecora–Carroll：V = ½(e2² + e3²)，V′ ≤ −2V ⇒ ‖e(t)‖ ≤ ‖e(0)‖e^{−t}。
`combkit.draw.ds_draw`：DataBox、poly_lines、span_bands、ray_line（極點的虛線）、fill_poly（三角形）、LogBox（誤差的對數圖）、FlowBlocks（驅動 → 回應）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex92_lynch_control.py LynchControlExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_control as D19
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    x = np.linspace(0.01, 0.99, 197)
    assert np.nanmax(np.abs(D19.Cp(x, 4.0, 2) - D19.Cp_mu4(x, 2))) < 1e-8
    assert [len(D19.ranges(4.0, p)) for p in (1, 2, 3, 4)] == [1, 2, 4, 8]
    assert all(round(D19.k_of(xs, 4.0, p), 3) == k for p, (xs, k) in D19.FIG193.items())
    rng = np.random.default_rng(0)
    for _ in range(500):
        K = rng.uniform(-4.5, 1.5), rng.uniform(-1.0, 2.0)
        assert D19.in_triangle(K) == bool(np.abs(D19.poles(K)).max() < 1)
    t, X = D19.pc_rk4((15, 20, 30, 10, 20), 12.0, 0.001)
    e = D19.pc_error(X)
    assert np.all(e <= D19.pc_bound(t, e[0]) * (1 + 1e-6) + 1e-12)
    return t, e


class LynchControlExample(ChuScene):
    def construct(self):
        t, e = check()
        self.show_header("範例 92  混沌控制與同步（Lynch 第 19 章）")
        b = DD.DataBox((0, 1), (-1, 1), width=3.6, height=2.2, xticks=(0, 0.5, 1), yticks=(-1, 0, 1), labels=("x", "C^2"))
        b.move_to(4.2 * LEFT + 1.4 * UP)
        bands = DD.span_bands(b, D19.ranges(4.0, 2), -1, 1, DD.CONTROL_COLOR, 0.25)
        cur = DD.poly_lines(b, D19.cp_runs(2), WHITE, 1.8, 1.0)
        pole = DD.ray_line(b, (0.5, 0.0), (0.0, 1.0), DD.UNSTABLE_COLOR, 1.5, dashed=True)
        k = DD.DataBox((-4, 1), (-1, 2), width=3.6, height=2.2, xticks=(-4, -2, 0), yticks=(-1, 0, 1, 2), labels=("k_1", "k_2"))
        k.move_to(0.4 * RIGHT + 1.4 * UP)
        tri = DD.fill_poly(k, D19.triangle(), DD.STABLE_COLOR, 0.25, 2)
        kd = k.dots([D19.BOOK_K, D19.PROG_K], DD.KICK_COLOR, 0.06)
        fb = DD.FlowBlocks([("d", "驅動", (3.9, 2.4)), ("r", "回應", (6.0, 2.4))], [("d", "r", "$x_1$")], width=1.6, height=0.6, font_size=20,
                           fill={"d": DD.DRIVE_COLOR, "r": DD.RESPONSE_COLOR})
        lb = DD.LogBox((0, 12), dec=(-10, 2), width=4.4, height=2.2, xticks=(0, 4, 8, 12), ystep=4)
        lb.move_to(1.0 * RIGHT + 1.7 * DOWN)
        ec = lb.lcurve(t, e, DD.RESPONSE_COLOR, 2)
        bc = lb.lcurve(t, D19.pc_bound(t, e[0]), GREY_B, 1.5)
        assert_in_frame(Group(b, k, fb, lb))
        self.add(b)
        self.play(ShowCreation(cur), run_time=2)
        self.add(bands, pole)
        self.say("週期 2：真正可控制的只有兩段；中間那條是極點")
        self.wait(1.5)
        self.add(k)
        self.play(FadeIn(tri), FadeIn(kd), run_time=1)
        self.say("極點都在單位圓內 ⇔ (k1, k2) 在三角形裡")
        self.wait(1.5)
        self.add(fb, lb, bc)
        self.play(ShowCreation(ec), run_time=2)
        self.say("誤差的上界：", r"$\lVert e(0)\rVert e^{-t}$")
        self.wait(2)
