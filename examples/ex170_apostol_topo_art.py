"""
範例 170：apostolart 第二批（Apostol《Mathematical Analysis》第 3 章，點集拓撲）——
{nα mod 1}（α = (√5 − 1)/2）的三間隔圓環（每段弧長都是 αʲ，每環最多 3 種），
以及 Lindelöf：有理中心、半徑 2^{−k} 的球蓋住開集 U = 開單位圓盤 − 閉圓盤 B̄((0.3, 0.1); 0.3)。
輸出 ex170_ThreeGaps.png 與 ex170_RationalBalls.png（960×540）。兩張各約 3–10 秒。
完整的 10 張（11–20）在 manim\\projects\\art\\apostolart\\codes\\art\\plates3.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex170_apostol_topo_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.apostol_art import *                            # noqa: E402,F401,F403
from combkit import topo_forms as TF                              # noqa: E402


class ThreeGaps(ApostolPlate):
    plate, pal = 1, "SETS_PLUM"
    title = "Three Gaps and a Dense Orbit"
    sub_tex = r"\{n\alpha\}_{n=1}^{N},\ \ \text{every gap is }\alpha^j"
    KEY = "ex170"

    def art(self):
        Ns = TF.ORBIT_N
        J = sorted({j for N in Ns for j in TF.gap_exponents(N)})
        stops = [self.C(3), self.C(1), self.C(6), self.C(4), self.C(2), self.C(5)]
        stops_n = len(stops) - 1

        def col(j):
            u = J.index(j) / max(1, len(J) - 1) * stops_n
            i = min(int(u), stops_n - 1)
            return lerp_hex(stops[i], stops[i + 1], u - i)
        items = []
        for i, N in enumerate(Ns):
            r = 0.85 + i * (3.0 - 0.85) / (len(Ns) - 1)
            g, x = TF.orbit_gaps(N)
            E = TF.gap_exponents(N)
            assert len(set(E)) <= 3                       # 三間隔定理
            for k in range(N):
                t = np.pi / 2 - 2 * np.pi * np.linspace(x[k] + 0.002, x[k] + g[k] - 0.002, 60)
                items.append((np.c_[r * np.cos(t), r * np.sin(t)], col(E[k]), 13.0))
        self.paths(box_frame((-3.1, 3.1), (-3.1, 3.1)), "gaps", items=items)


class RationalBalls(ApostolPlate):
    plate, pal = 2, "SETS_NIGHT"
    title = "Countably Many Rational Balls Suffice"
    sub_tex = r"B(\mathbf p;2^{-k}),\ \ \mathbf p\in2^{-k}\mathbb Z^2"
    KEY = "ex170"

    def art(self):
        B = TF.lindelof_balls()
        assert [sum(1 for b in B if b[0] == k) for k in range(1, TF.LIN_K + 1)] == [1, 11, 46, 139, 238, 516, 999]
        cols = [self.C(i) for i in (1, 6, 3, 5, 2, 4)] + [self.P["ink"]]
        rings = [((float(x), float(y)), float(r), None, cols[k - 1], max(1.0, 3.6 - 0.4 * k)) for k, x, y, r in B]
        self.paths(box_frame((-1.05, 1.05), (-1.05, 1.05)), "lin", rings=rings)


if __name__ == "__main__":
    for cls in (ThreeGaps, RationalBalls):
        out = f"ex170_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
