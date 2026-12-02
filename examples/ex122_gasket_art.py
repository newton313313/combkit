"""
範例 122：Apollonius 墊片與 Ford 圓——根四元組 (−1, 2, 2, 3) 的整數墊片（曲率 ≤ 800，標出 ≤ 30 的曲率），
以及 [0, 1] 上 q ≤ 30 的 Ford 圓。
輸出 ex122_Gasket.png 與 ex122_Ford.png（960×540）。兩張各約 2–4 秒。
完整的 12 張在 manim\\projects\\art\\gasketart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex122_gasket_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import math                                                       # noqa: E402

import numpy as np                                                # noqa: E402

from combkit.draw.gasket_art import *                             # noqa: E402,F401,F403
from combkit import gasket_forms as GF                            # noqa: E402


class Gasket(GasketPlate):
    plate, pal, title = 1, "LAGOON", "The Integral Apollonian Gasket"
    sub_tex = r"(-1,2,2,3),\ k\le800"
    KEY = "ex122"

    def art(self):
        C, g = GF.gasket(GF.root_config((-1, 2, 2, 3)), 800)
        assert all(GF.descartes(q) == 0 for q, *_ in GF.tree((-1, 2, 2, 3), 4))
        k = C[:, 0].astype(float)
        bg, ink = self.P["bg"][0], self.P["ink"]
        ramp = [self.C(4), self.C(2), self.C(5), self.C(3), self.C(1)]
        fills = [lerp_hex(bg, ink, 0.07) if kk < 0 else ramp_hex(ramp, math.log(kk / 2) / math.log(400)) for kk in k]
        fr = Frame(at(0, -0.1), 6.2, 6.2, (-1.01, 1.01, -1.01, 1.01))
        self.circles(fr, "gasket", C[:, 1] / k, C[:, 2] / k, 1 / np.abs(k), fills, outline=bg, width=0.8)
        for kk, kx, ky in C:
            if 0 < kk <= 30:
                p = fr.to(np.array([kx / kk, ky / kk]))
                self.add(Text(str(int(kk)), font="Arial", font_size=max(8, 120 / kk)).set_fill(bg, 0.95).move_to([p[0], p[1], 0]))


class Ford(GasketPlate):
    plate, pal, title = 2, "DAWN", "Ford Circles"
    sub_tex = r"p/q\mapsto\text{radius }1/(2q^2),\ q\le30"
    KEY = "ex122"

    def art(self):
        F = GF.ford(30)
        bg = self.P["bg"][0]
        ramp = [lerp_hex(bg, self.C(1), 0.4), self.C(3), self.C(2), self.C(5), self.C(4)]
        X = np.array([p / q for p, q in F])
        R = np.array([1 / (2 * q * q) for p, q in F])
        fr = Frame(at(0, -0.1), 12.2, 6.1, (0, 1, 0, 0.5))
        self.circles(fr, "ford", X, R, R, [ramp_hex(ramp, math.log(q) / math.log(30)) for p, q in F], outline=bg, width=0.8)


if __name__ == "__main__":
    for cls in (Gasket, Ford):
        out = f"ex122_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
