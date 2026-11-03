"""
範例 49：畫相圖三步驟（Lynch《Dynamical Systems with Applications using Python》例 3.9；lynch_ds 的 L0307）

`combkit.ds_core`（全書共用的數值核心）與 `combkit.ds_planar`（第 3 章平面系統）。先算、assert，再畫：
    ẋ = x(1 − x/2 − y)、ẏ = y(x − 1 − y/2) 的四個平衡點（fsolve 多起點＝解析）：
    (0,0) 鞍點、(2,0) 鞍點、(0,−2) 不穩定節點、(6/5, 2/5) 穩定焦點 λ = (−2 ± i√11)/5；
    彈簧 ẍ + μẋ + 25x = 0 在 μ = 8 時 (T, D) = (−8, 25) 落在跡–行列式地圖的「穩定焦點」區。
`combkit.draw.ds_draw`：PhasePlane（向量場、零斜線、平衡點記號、特徵向量直線、軌跡、流動的點）、TraceDetMap。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex49_lynch_planar.py LynchPlanarExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

import numpy as np
from manimlib import *

from combkit import ds_core as DC
from combkit import ds_planar as DP
from combkit.draw import ds_draw as DD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    S = DP.EX9
    eqs = DC.equilibria(S.f, S.box, seeds=13)
    assert np.allclose(eqs, sorted(S.eqs), atol=1e-8)
    kinds = {tuple(p): DC.classify(S.jac(np.array(p)))["kind"] for p in S.eqs}
    assert kinds == {(0.0, -2.0): "unstable node", (0.0, 0.0): "saddle", (1.2, 0.4): "stable focus", (2.0, 0.0): "saddle"}
    lam = DC.classify(S.jac(np.array([1.2, 0.4])))["eig"]
    assert np.allclose(lam, ((-2 - 1j * np.sqrt(11)) / 5, (-2 + 1j * np.sqrt(11)) / 5))
    assert np.allclose(DC.eig_charpoly(DC.jacobian(S.f, (1.2, 0.4))), lam, atol=1e-6)      # 第二種算法
    row = next(r for r in DP.spring_table() if r["mu"] == 8)
    assert DP.trace_det_region(row["T"], row["D"])[0] == "stable focus" and np.allclose(row["eig"], (-4 - 3j, -4 + 3j))
    return kinds


class LynchPlanarExample(ChuScene):
    def construct(self):
        kinds = check()
        self.show_header("範例 49  畫相圖三步驟（Lynch 例 3.9）")
        S = DP.EX9
        plane = DD.PhasePlane((-3, 3), (-3, 3), width=5.0, height=5.0).to_edge(LEFT, buff=0.9)
        field = plane.field(S.f, n=12)
        nulls = VGroup(plane.nullcline(S.f, 0), plane.nullcline(S.f, 1))
        eqs = VGroup(*[plane.equilibrium(p, kinds[tuple(p)]) for p in S.eqs])
        c = DC.classify(S.jac(np.array([2.0, 0.0])))
        eig = VGroup(*[plane.eigenline((2, 0), v, lam > 0) for lam, v in zip(c["eig"].real, c["vecs"].T)])
        orbits = VGroup(*[plane.orbit_from(S.f, p, 12, DD.ORBIT_COLORS[k], back=2)
                          for k, p in enumerate([(0.3, 2.5), (2.8, 1.2), (-0.4, 0.6), (1.0, -0.5)])])
        tdm = DD.TraceDetMap(width=4.6, height=3.4).to_edge(RIGHT, buff=0.7).shift(0.6 * UP)
        dot = tdm.dot(-0.8, 0.6)                               # (6/5, 2/5) 的 (T, D) = (−4/5, 3/5)
        assert_in_frame(plane, tdm)
        self.say("第一步：平衡點；第二步：線性化分類；第三步：零斜線")
        self.play(ShowCreation(plane), LaggedStartMap(GrowArrow, field, lag_ratio=0.01), run_time=1.5)
        self.play(FadeIn(eqs), ShowCreation(nulls), ShowCreation(eig), run_time=1.2)
        self.play(*[ShowCreation(o, rate_func=linear) for o in orbits], run_time=2.0)
        self.play(FadeIn(tdm), FadeIn(dot, scale=2), run_time=1.0)
        self.say("穩定焦點：", r"$\lambda=\frac{-2\pm i\sqrt{11}}{5}$", wait=1.5)
