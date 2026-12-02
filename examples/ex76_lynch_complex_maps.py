"""
範例 76：倍率盤的影子（Lynch《Dynamical Systems with Applications using Python》第 15 章；lynch_ds 的 L1501–L1506）

`combkit.ds_maps`（第 15 章的數學：z² + c、Mandelbrot、反向迭代、牛頓法）。先算、assert，再畫：
    z_{1,1} 永遠不吸引（Re z_{1,1} ≥ ½），吸引的是 z_{1,2}；心臟線的面積 3π/8 兩法相同；
    c = 1.1i 的摺點 z = 0 第 4 步逃出半徑 2，K_n 在第 4 步斷成兩塊（格點，數值佐證）；
    μ = 3、1 + √6、4 換成 c = −¾、−5/4、−2：第 14 章的分岔圖是 Mandelbrot 集的實軸；
    牛頓法 z³ − 2z + 2 的週期 2：N(0) = 1、N(1) = 0。
`combkit.draw.ds_draw`：FracImage、frac_flip（碎形是像素圖，PNG 快取在 draw/cache/frac，**不是證明**）、track_dot、poly_lines、MultiplierDisk。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex76_lynch_complex_maps.py LynchComplexMapsExample
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *

from combkit import ds_maps as D15
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    c = -0.5 + 0.3j
    z1, z2 = D15.fix_points(c)
    assert abs(2 * z1) >= 1 > abs(2 * z2) and D15.attract_period(c)[0] == 1
    assert abs(D15.shape_area(D15.cardioid(2001)) - 3 * math.pi / 8) < 1e-4
    assert D15.esc_time(1.1j) == 4 and [D15.k_components(1.1j, n) for n in (3, 4, 5)] == [1, 2, 4]
    assert abs(D15.c_of_mu(3) + 0.75) < 1e-12 and abs(D15.c_of_mu(1 + math.sqrt(6)) + 1.25) < 1e-12 and D15.c_of_mu(4) == -2
    assert abs(D15.newton_map(0j, D15.COEF_EX10) - 1) < 1e-12 and abs(D15.newton_map(1 + 0j, D15.COEF_EX10)) < 1e-12
    return D15.card15("dust"), D15.card15("mset"), D15.card15("shadow")


class LynchComplexMapsExample(ChuScene):
    def construct(self):
        V, M, S = check()
        self.show_header("範例 76  倍率盤的影子（Lynch 第 15 章）")
        tr, tm = ValueTracker(0), ValueTracker(0)
        # 1. 倍率走一圈，c 畫出心臟線
        disk = DD.MultiplierDisk(lim=1.5, width=3.2, step=(0.5, 0.5), font_size=12)
        disk.move_to(4.85 * LEFT + 0.2 * UP)
        shade = DD.disk_shade(disk)
        t1 = DD.track_dot(disk, S["mu_c"], tm, trail=False)
        b = DD.DataBox((-2.5, 1.0), (-1.5, 1.5), width=4.2, height=3.6, xticks=(-2, -1, 0, 1), yticks=(-1, 0, 1), labels=(r"\mathrm{Re}\,c", r"\mathrm{Im}\,c"))
        b.move_to(0.3 * LEFT + 0.2 * UP)
        im = DD.FracImage(b, M["full"])
        t2 = DD.track_dot(b, D15.c_of_mu(S["mu_c"]), tm, color=DD.UNSTABLE_COLOR, trail_color=YELLOW, trail_width=3)
        # 2. c 走，Julia 集跟著變
        j = DD.DataBox((-2, 2), (-2, 2), width=3.2, height=3.2, xticks=(-2, 0, 2), yticks=(-2, 0, 2), labels=("x", "y"))
        j.move_to(4.8 * RIGHT + 0.2 * UP)
        fl = DD.frac_flip(j, V["sweep"], tr)
        assert_in_frame(VGroup(disk, b, j))
        self.add(shade, disk, t1, b, im, t2, j, fl)
        self.say("倍率走一圈，", "$c$", " 就畫出心臟線")
        self.play(tm.animate.set_value(1), run_time=4, rate_func=linear)
        self.say("$c$", " 走到外面，", "$z=0$", " 逃走，Julia 集就碎了")
        self.play(tr.animate.set_value(1), run_time=5, rate_func=linear)
        for m in (t1, t2):
            for q in m.get_family():
                q.clear_updaters()
        fl.clear_updaters()
        self.wait(1)
