"""
範例 110：自旋玻璃——SK 模型 N = 14 的全部 2^14 個組態的能量地景（列、欄是前後 7 個自旋的 Gray 碼），
以及同一個樣本在 T = 0.4 的重疊分佈 P_J(q)（Walsh–Hadamard 轉換，精確）。
輸出 ex110_Landscape.png 與 ex110_Overlap.png（960×540）。兩張的計算各不到 1 秒。
完整的 12 張在 manim\\projects\\art\\spinart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex110_spin_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.spin_art import *                               # noqa: E402,F401,F403
from combkit import spin_forms as SP                              # noqa: E402

N, SEED = 14, 3


class Landscape(SpinPlate):
    plate, pal, title = 1, "OBSIDIAN", "An Energy Landscape of 2^14 States"
    sub_tex = r"H(\sigma)=-\sum_{i<j}J_{ij}\sigma_i\sigma_j"
    KEY = "ex110"

    def art(self):
        J = SP.sk_couplings(N, SEED)
        E = SP.energies(J) / N
        g = SP.gray(7)
        M = E[np.ix_(g, g)]
        bg = self.P["bg"][0]
        fr = Frame(at(0), 6.2, 6.2, (0.0, 128.0, 0.0, 128.0))
        cols = [self.C(1), self.C(3), self.C(2), self.C(6)]
        self.cells(fr, "land", band_rgb(M, cols, M.min(), M.max(), 12, bg), 0.0)


class Overlap(SpinPlate):
    plate, pal, title = 2, "QUARTZ", "Overlap Distribution at T = 0.4"
    sub_tex = r"P_J(q),\ N=14"
    KEY = "ex110"

    def art(self):
        J = SP.sk_couplings(N, SEED)
        q, P = SP.overlap_dist(SP.flat(SP.energies(J)), 1 / 0.4, N)
        assert abs(P.sum() - 1) < 1e-12
        w, h = 10.0, 5.0
        for qq, pp in zip(q, P):
            x = qq / 2 * w
            self.add(Rectangle(width=w / (N + 1) * 0.8, height=max(pp / P.max() * h, 0.01)).set_fill(self.C(2), 1)
                     .set_stroke(width=0).move_to([x, at(0, -2.5)[1] + pp / P.max() * h / 2, 0]))


if __name__ == "__main__":
    for cls in (Landscape, Overlap):
        out = f"ex110_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
