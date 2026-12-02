"""
範例 139：短時間像子彈，長時間像醉漢（Tong《Kinetic Theory》第 3 章前半；tong_kinetic K301–K305）

`combkit.kin_stoch`（純 Python）。先算、assert，再畫：
    水中直徑 1 μm 的小球（20 °C）：γ = 6πηa = 9.444e-9 kg/s、D = k_BT/γ = 4.286e-13 m²/s、速度記憶 τ_v = m/γ = 58 ns；
    OU 的均方位移 2D[t − τ_v(1 − e^{−t/τ_v})]：t/τ_v = 0.1、1、10、100 時是 2Dt 的 0.0484、0.368、0.900、0.990（斜率 2 → 1）。
`combkit.draw.kin_draw4`：path_bundle／envelope（布朗軌跡束與 ±sqrt(2Dt)）、tau_marker（雙對數圖上標 τ_v）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex139_kin_stoch.py KinStochExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import kin_stoch as ST
from combkit.draw import kin_draw4 as K4
from combkit.draw import walk_draw as WD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.rt_trap_draw import LogFrame
from combkit.draw.scene_base import ChuScene


def check():
    S = ST.summary_a()
    W = S["W"]
    assert f"{W['gam']:.3e}" == "9.444e-09" and f"{W['D']:.3e}" == "4.286e-13" and f"{W['tau_v']:.2e}" == "5.82e-08"
    r = [f"{S['ratios'][s]:.{n}f}" for s, n in ((0.1, 4), (1.0, 3), (10.0, 3), (100.0, 3))]
    assert r == ["0.0484", "0.368", "0.900", "0.990"]
    return S


class KinStochExample(ChuScene):
    def construct(self):
        check()
        self.show_header("布朗運動：先像子彈，再像醉漢")
        tb, xb = ST.brownian_paths(200, 400, 0.025, 1.0, seed=4)
        ax = WD.plot_axes((0, 10, 2), (-12, 12, 6), width=5.4, height=4.2)
        ax.move_to(3.3 * LEFT + 0.1 * UP)
        paths = K4.path_bundle(ax, tb, xb, range(40))
        env = K4.envelope(ax, 10.0, math.sqrt(2.0))
        fr = LogFrame(xexp=(-2, 2), yexp=(-4, 3), width=4.6, height=3.6, origin=1.4 * RIGHT + 2.0 * DOWN, y_every=2)
        ts = np.logspace(-2, 2, 80)
        cur = fr.curve(ts, ST.msd_ou(ts, 1.0, 1.0), color=K4.SIM)
        mk = K4.tau_marker(fr, 1.0, 1e-4, 1e3, label=Tex(r"\tau_v", font_size=26))
        assert_in_frame(ax, paths, env, fr, cur, mk)
        self.play(FadeIn(ax), FadeIn(fr))
        self.say("軌跡束散開：距離正比於 ", "$\\sqrt{t}$")
        self.play(ShowCreation(paths), ShowCreation(env), run_time=3.0)
        self.say("放大看：", "$t<\\tau_v$", " 斜率 2，", "$t>\\tau_v$", " 斜率 1")
        self.play(ShowCreation(cur), FadeIn(mk), run_time=2.5)
        self.wait(1.0)
