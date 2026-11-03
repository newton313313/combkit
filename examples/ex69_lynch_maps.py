"""
範例 69：一格一格走（Lynch《Dynamical Systems with Applications using Python》第 13 章；lynch_ds 的 L1301–L1306）

`combkit.ds_maps`（第 13 章的數學：遞迴、Leslie 模型、收穫；第 14、15、17 章會往下加）。先算、assert，再畫：
    定理 13.1：閉式＝直接迭代（有理數）；
    例 13.2(iii)：x_n 週期 6（1, 2, 1, −1, −2, −1），根是 e^{±iπ/3}；
    例 13.4、13.5：X(50) 的有理數精確值、主特徵值三種算法；
    例 13.6：三個永續策略的向量，捕完之後一格不差地回到原樣。
`combkit.draw.ds_draw`：MultiplierDisk、PowerPair、root_marks、StemPlot、LifeCycle、AgeBars。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex69_lynch_maps.py LynchMapsExample
"""
import math
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *

from combkit import ds_maps as D13
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    assert all(D13.rec1(F(1, 2), F(1), F(3), 9)[k] == D13.rec1_closed(F(1, 2), F(1), F(3), k) for k in range(10))
    assert D13.rec2(1, -1, 1, 2, 6) == [1, 2, 1, -1, -2, -1, 1]
    L = D13.leslie(D13.BIRD["b"], D13.BIRD["c"])
    X50 = D13.pop_exact(D13.leslie_frac(D13.BIRD["b"], D13.BIRD["c"]), D13.BIRD["X0"], 50)[50]
    assert [math.floor(v) for v in X50] == [15695, 4603, 2249]
    d = D13.dominant(L)
    assert abs(d["lam"] - D13.power_lam(L)[0]) < 1e-9 and abs(d["lam"] - D13.positive_root(D13.BIRD["b"], D13.BIRD["c"])) < 1e-9
    b, c = [F(v) for v in D13.FISH["b"]], [F(str(v)) for v in D13.FISH["c"]]
    assert D13.sustain_lhs(b, c, [F(11, 19), F(0), F(0)]) == 1
    return D13.card_values("roots")["roots"]["iii"], D13.card_values("bird")["bird"]


class LynchMapsExample(ChuScene):
    def construct(self):
        R, V = check()
        self.show_header("範例 69  一格一格走（Lynch 第 13 章）")
        # 1. 複根：兩隻手的和永遠在實軸上
        tr = ValueTracker(0)
        disk = DD.MultiplierDisk(lim=3, width=3.6, step=(1, 1), font_size=14)
        disk.move_to(4.4 * LEFT + 0.1 * DOWN)
        shade = DD.disk_shade(disk)
        pp = DD.PowerPair(disk, R["k"][0], R["lam"][0], 6, tr)
        # 2. 生命週期圖與年齡長條
        life = DD.LifeCycle(D13.BIRD["b"], D13.BIRD["c"], center=0.6 * RIGHT + 0.2 * DOWN, gap=1.3, radius=0.3, names=("幼", "中", "老"), font_size=18)
        bars = DD.AgeBars(V["run"][:51], tracker=tr, y_max=16000, names=("0–1", "1–2", "2–3"), width=3.4, height=2.4, center=5.0 * RIGHT + 0.2 * DOWN, font_size=16)
        assert_in_frame(disk, life, bars)
        self.add(shade, disk, pp, life, bars)
        self.say("每一格乘一個倍率，倍率就是命運")
        self.play(tr.animate.set_value(1), run_time=6, rate_func=linear)
        for m in (pp, bars):
            m.clear_updaters()
        self.say("最大的根說了算，除非有同樣大的對手")
        self.wait(1)
