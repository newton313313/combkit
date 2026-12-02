"""
範例 123：小群的肖像——S₄ 的乘法表依 V₄ 的陪集排列（區塊相乘就是 S₃），
以及 Q₈ 與 D₄ 的循環圖（極大循環子群畫成經過單位元的圈）。
輸出 ex123_Table.png 與 ex123_Cycles.png（960×540）。兩張各約 2 秒。
完整的 12 張在 manim\\projects\\art\\groupart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex123_group_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.group_art import *                              # noqa: E402,F401,F403
from combkit import group_forms as GF                             # noqa: E402


class Table(GroupPlate):
    plate, pal, title = 1, "CARMINE", "The Multiplication Table of S4"
    sub_tex = r"\text{ordered by the cosets of }V_4"
    KEY = "ex123"

    def art(self):
        G = GF.catalog()["S4"]
        N = next(H for H in GF.subgroups(G) if len(H) == 4 and GF.is_normal(G, H))
        order, cid = GF.coset_order(G, N)
        base = [self.C(k) for k in (1, 3, 2, 5, 4, 6)]
        within, cols = {}, [None] * G.n
        for x in order:
            j = within.get(cid[x], 0)
            within[cid[x]] = j + 1
            cols[x] = lerp_hex(base[cid[x]], self.P["bg"][0], 0.17 * j)
        fr = Frame(at(0, -0.1), 6.2, 6.2, (0, 24, 0, 24))
        self.cells(fr, "s4", table_colors(G.T, order, cols), gap=0.06)


class Cycles(GroupPlate):
    plate, pal, title = 2, "SPRUCE", "Cycle Graphs"
    sub_tex = r"Q_8\ \text{and}\ D_4"
    KEY = "ex123"

    def art(self):
        ink = self.P["ink"]
        cyc = [self.C(k) for k in (1, 3, 2, 5, 4, 6)]
        for k, name in enumerate(("Q8", "D4")):
            G = GF.catalog()[name]
            cycles = GF.maximal_cyclic(G)
            fr = Frame(at(-3.1 + 6.2 * k, -0.1), 5.0, 5.0, (-1.12, 1.12, -1.12, 1.12))
            P = fr.to(cycle_layout(G.T, cycles))
            for j, seq in enumerate(sorted(cycles, key=len, reverse=True)):
                pts = [[P[i][0], P[i][1], 0] for i in seq] + ([[P[0][0], P[0][1], 0]] if len(seq) > 2 else [])
                m = VMobject()
                if len(pts) > 2:
                    m.set_points_smoothly(pts)
                else:
                    m.set_points_as_corners(pts)
                self.add(m.set_stroke(cyc[j % 6], 3).set_fill(opacity=0))
            for i in range(G.n):
                self.add(Dot([P[i][0], P[i][1], 0], radius=0.09 if i else 0.13).set_fill(ink, 1))


if __name__ == "__main__":
    for cls in (Table, Cycles):
        out = f"ex123_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
