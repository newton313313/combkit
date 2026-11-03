"""
範例 58：閉而不恰當：τ₀ = (−y dx + x dy)/(x²+y²) 沿閉曲線的積分（tu_manifolds 的 T1904）

`combkit.tu_ch5`：winding(c, a, b) 算 ∫_c τ₀；d(tau0, XY) 驗證 τ₀ 是閉的。
繞原點一圈得 2π，不繞原點得 0，繞兩圈 4π；所以 τ₀ 不是任何函數的微分。
先算、assert，再畫：三條曲線用 `combkit.draw.tdraw.curve2d` 畫出來。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex58_tu_winding.py TuWindingExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install -e 就不需要）

import numpy as np
from manimlib import *

from combkit import tu_ch5 as TF
from combkit.draw import tdraw as TD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene

CURVES = [("r=1", lambda t: (math.cos(t), math.sin(t)), 1, TD.COLORS["chart"]),
          ("(2,0)", lambda t: (2 + 0.7 * math.cos(t), 0.7 * math.sin(t)), 0, TD.COLORS["chart2"]),
          ("r=0.5", lambda t: (0.5 * math.cos(2 * t), 0.5 * math.sin(2 * t)), 2, TD.COLORS["form"])]


def check():
    assert TF.d(TF.tau0, TF.XY) == {}
    vals = [TF.winding(c) for _, c, _, _ in CURVES]
    assert np.allclose(vals, [2 * math.pi * n for _, _, n, _ in CURVES], atol=1e-6)
    return vals


class TuWindingExample(ChuScene):
    def construct(self):
        vals = check()
        self.show_header("範例 58  閉而不恰當")
        center, scale = np.array([-3.4, -0.5, 0]), 1.6
        hole = Dot(center, color=TD.COLORS["point"])
        lab = Tex(r"\tau_0=\frac{-y\,dx+x\,dy}{x^2+y^2},\quad d\tau_0=0", font_size=34).move_to(RIGHT * 3.0 + UP * 1.9)
        assert_in_frame(lab)
        self.add(hole, lab)
        self.say("閉：", "$d\\tau_0=0$", "；但沿閉曲線積分不一定是 0")
        rows = VGroup()
        for (name, c, n, col), v in zip(CURVES, vals):
            ts = np.linspace(0, 2 * math.pi, 241)
            curve = TD.curve2d(np.array([c(t) for t in ts]), center=center, scale=scale, color=col, width=3)
            assert_in_frame(curve)
            row = Tex(rf"\oint\tau_0={round(v, 4) + 0.0:.4f}=2\pi\cdot {n}", font_size=32).set_color(col)
            row.move_to(RIGHT * 3.0 + UP * (0.7 - 1.0 * len(rows)))
            assert_in_frame(row)
            self.play(ShowCreation(curve), run_time=2.0)
            self.play(Write(row), run_time=1.0)
            rows.add(row)
        self.wait(1.5)
