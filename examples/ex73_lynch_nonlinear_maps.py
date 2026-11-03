"""
範例 73：拉開再摺回（Lynch《Dynamical Systems with Applications using Python》第 14 章；lynch_ds 的 L1401–L1407）

`combkit.ds_maps`（第 14 章的數學：帳篷、logistic、高斯、Hénon）。先算、assert，再畫：
    帳篷 μ = 2：T³ 的不動點＝{2k/7} ∪ {2k/9}（精確分數）；週期 N 的點數兩法相同；浮點第 55 步掉到 0；
    0.2001 的精確軌道：前段 5、週期 250；
    Feigenbaum：失穩點與超穩定參數兩法都到 4.6692；
    Hénon：QR 法 h₁ + h₂ = ln|β|。
`combkit.draw.ds_draw`：CobwebPlot、kink_curve、FoldBar、BifurcationDiagram、ScatterImage、MultiplierDisk.track。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex73_lynch_nonlinear_maps.py LynchNonlinearMapsExample
"""
import math
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *

from combkit import ds_maps as D14
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    assert set(D14.tent_fixed(F(2), 3)) == {F(2 * k, 7) for k in range(4)} | {F(2 * k, 9) for k in range(5)}
    assert [D14.prime_count(n) for n in range(1, 7)] == [D14.moebius_count(n) for n in range(1, 7)] == [2, 2, 6, 12, 30, 54]
    assert D14.float_collapse(0.2) == 55 and D14.tent_cycle(F(2001, 10000), F(2)) == (5, 250)
    assert abs(D14.ratios(D14.feig_sk(11))[-1] - 4.6692) < 1e-3 and abs(D14.ratios(D14.feig_bk(8))[-1] - 4.6692) < 1e-3
    h1, h2 = D14.henon_qr(1.2, 0.4, n=400000)
    assert abs(h1 + h2 - math.log(0.4)) < 1e-9 and 0.33 < h1 < 0.34
    return D14.card14("periods"), D14.card14("cascade"), D14.card14("logistic")


class LynchNonlinearMapsExample(ChuScene):
    def construct(self):
        P, C, L = check()
        self.show_header("範例 73  拉開再摺回（Lynch 第 14 章）")
        tr = ValueTracker(0)
        # 1. T³ 的八個交點
        a = DD.CobwebPlot(lambda r: float(D14.tent(r, 2.0)), r_range=(0, 1), width=3.2, height=3.2, step=(0.5, 0.5), labels=("x", "T^3"), font_size=14)
        a.move_to(4.8 * LEFT + 0.2 * UP)
        curve = DD.kink_curve(a, *P["T3"])
        pts = VGroup(*[a.equilibrium((float(x), float(x)), "unstable", radius=0.06) for x in P["f3"]])
        # 2. 分岔圖與倍率盤
        d = DD.BifurcationDiagram((0.0, 4.0), (0.0, 1.0), width=4.6, height=3.0, step=(1.0, 0.5), labels=(r"\mu", "x"), numbers=True)
        d.move_to(0.2 * RIGHT + 0.2 * UP)
        im = DD.ScatterImage(d, C["P0"], C["X0"], color=YELLOW, tracker=tr)
        disk = DD.MultiplierDisk(lim=1.5, width=2.8, step=(0.5, 0.5), font_size=12)
        disk.move_to(5.0 * RIGHT + 0.2 * UP)
        shade = DD.disk_shade(disk)
        track = disk.track(L["path"]["mult"], tr)
        assert_in_frame(a, d, disk)
        self.add(a, curve, a.diagonal(), pts, d, im, shade, disk, track)
        self.say("摺幾次，週期點就多幾倍")
        self.play(tr.animate.set_value(1), run_time=6, rate_func=linear)
        for m in (im, track):
            for q in m.get_family():
                q.clear_updaters()
        self.say("倍率走出 ", "$-1$", "，週期就加倍")
        self.wait(1)
