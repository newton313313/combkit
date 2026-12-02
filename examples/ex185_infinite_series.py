"""
範例 185：部分和軌跡、單位圓上的部分和、「收斂嗎」記分板與二重格子（Apostol《Mathematical Analysis》第 8 章 Infinite Series and Infinite Products）。
左：交錯調和級數的部分和 s_1..s_20 一上一下夾住 log 2，ε 帶；右：Σ_{k≤n} e^{ik} 的箭頭鏈落在一個圓上（|S_n| ≤ 1/sin ½）；
接著「收斂嗎」記分板（8 個級數 × 項 → 0、部分和有界、收斂、絕對收斂）；最後二重格子上 m = n ± 1 的 ±1（兩個累次和是 −1 與 1）。
先算、assert、再畫。完整的第 8 章動畫在 manim\\projects\\apostol_ma\\codes\\scenes\\（A801–A810）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex185_infinite_series.py SeriesWalkDemo --tile 480
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import infinite_series as SE                         # noqa: E402
from combkit.draw import infinite_series_draw as ED               # noqa: E402
from combkit.draw import real_complex_draw as MD                  # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


class SeriesWalkDemo(Scene):
    def construct(self):
        r = SE.R803
        s = [float(v) for v in SE.partial(SE.altharm_terms(20))]
        assert r["s"][9] == SE.Fr(1627, 2520) and abs(s[9] - 1627 / 2520) < 1e-15
        w = ED.SumWalk((0, 20, 5), (0, 1, 0.5), width=5.6, height=2.6, y_name="s_n").shift(3.3 * LEFT + 0.3 * DOWN)
        pl = MD.cplane((-2, 1, 1), (-1, 2, 1), unit=1.1).shift(3.6 * RIGHT + 0.2 * DOWN)
        c, rad = SE.walk_circle(1.0)
        assert all(abs(abs(z - c) - rad) < 1e-12 for z in SE.unit_walk(1.0, 30))
        assert_in_frame(VGroup(w, pl))
        self.play(FadeIn(w), FadeIn(pl), run_time=0.8)
        self.play(FadeIn(w.band(r["log2"], 0.1)), FadeIn(w.level(r["log2"], r"\log2")), ShowCreation(w.hops(s)), FadeIn(w.dots(s)))
        wk = ED.unit_walk(pl, 1.0, 12)
        self.play(ShowCreation(ED.walk_circle(pl, 1.0)), LaggedStart(*[GrowArrow(a) for a in wk], lag_ratio=0.12), run_time=2)
        self.wait(0.6)
        self.play(*[FadeOut(m) for m in self.mobjects])

        bd = ED.SeriesBoard().scale(0.8)
        bd.fill_now(SE.SE_STAGES["A802"] + SE.SE_STAGES["A803"])
        assert_in_frame(bd)
        self.play(FadeIn(bd))
        self.play(bd.fill_anim(SE.SE_STAGES["A804"] + SE.SE_STAGES["A805"] + SE.SE_STAGES["A806"]))
        self.play(ShowCreation(bd.col_box("abs")))
        self.wait(0.6)
        self.play(*[FadeOut(m) for m in self.mobjects])

        assert SE.R808["iter_rows"][0] == -1 and SE.R808["iter_cols"][0] == 1
        g = ED.DoubleGrid(6, 6, cell=0.55)
        assert_in_frame(g)
        self.play(FadeIn(g))
        self.play(FadeIn(g.fill(SE.f_iter)), FadeIn(g.values(SE.f_iter, fmt=lambda v: str(v) if v else "")))
        self.wait(0.8)
