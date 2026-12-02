"""
範例 128：名圖譜——Hoffman–Singleton 圖（外圈 5 個五邊形、內圈 5 個五角星，5 重對稱），
以及 Petersen 圖的 3 重對稱畫法與 4 邊著色（它是最小的 snark，第 4 色只用 2 條邊）。
輸出 ex128_HoffmanSingleton.png 與 ex128_Snark.png（960×540）。兩張各約 2–4 秒。
完整的 12 張在 manim\\projects\\art\\graphart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex128_graph_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.graph_art import *                              # noqa: E402,F401,F403
from combkit import graph_forms as GF                             # noqa: E402


class HoffmanSingleton(GraphPlate):
    plate, pal, title = 1, "CHARCOAL", "The Hoffman-Singleton Graph"
    sub_tex = r"\mathrm{srg}(50,7,0,1)"
    KEY = "ex128"

    def art(self):
        G = GF.hoffman_singleton()
        assert GF.srg_params(G) == (50, 7, 0, 1)
        n, E = G
        cols = [self.C(k) for k in (1, 2, 3, 4, 5)]
        ecol = [self.C(0) if u < 25 and v < 25 else self.C(3) if u >= 25 else cols[u // 5] for u, v in E]
        fr = Frame(at(0, 0), 6.2, 6.2, (-1.04, 1.04, -1.04, 1.04))
        self.graph(fr, "hs", GF.layout_hs(), E, ecol, 2.0, self.C(3), 6.0, halo=self.P["bg"][0])


class Snark(GraphPlate):
    plate, pal, title = 2, "MARZIPAN", "The Petersen Graph Is a Snark"
    sub_tex = r"\chi'=4:\ \text{the fourth colour is used on two edges}"
    KEY = "ex128"

    def art(self):
        G = GF.petersen()
        ec, k4 = GF.edge_coloring(G)
        assert k4 == 2
        cols = [self.C(k) for k in (2, 3, 4, 1)]
        fr = Frame(at(0, 0), 6.0, 6.0, (-1.15, 1.15, -1.15, 1.15))
        self.graph(fr, "pet", GF.layout_petersen3(), G[1], [cols[c] for c in ec],
                   [7.0 if c == 3 else 4.5 for c in ec], self.P["ink"], 10.0, halo=self.P["bg"][0])


if __name__ == "__main__":
    for cls in (HoffmanSingleton, Snark):
        out = f"ex128_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
