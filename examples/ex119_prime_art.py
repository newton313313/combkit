"""
範例 119：素數的星空——|a|, |b| ≤ 100 的 Gauss 質數方陣（顏色依範數），以及 Sacks 螺旋（20000 以內的質數，
n 放在極座標 (√n, 2π√n)）。
輸出 ex119_Gauss.png 與 ex119_Sacks.png（960×540）。兩張各約 2–4 秒（第一次要篩到 10⁸，約 1 秒、150 MB）。
完整的 12 張在 manim\\projects\\art\\primeart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex119_prime_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import math                                                       # noqa: E402

import numpy as np                                                # noqa: E402

from combkit.draw.prime_art import *                              # noqa: E402,F401,F403
from combkit import prime_forms as PF                             # noqa: E402


class Gauss(PrimePlate):
    plate, pal, title = 1, "COMET", "Gaussian Primes"
    sub_tex = r"a+bi,\ |a|,|b|\le100"
    KEY = "ex119"

    def art(self):
        R = 100
        A, B, kind, N = PF.gaussian_primes(R)
        assert int((kind == 3).sum()) == 4                        # 1 ± i、−1 ± i
        bg = self.P["bg"][0]
        rgb = np.zeros(A.shape + (3,)) + hexrgb(bg)
        sp = kind == 1
        rgb[sp] = ramp_rgb(np.sqrt(N[sp]) / (R * math.sqrt(2)), [self.C(6), self.C(1), self.C(2)])
        rgb[kind == 2] = hexrgb(self.C(3))
        rgb[kind == 3] = hexrgb(self.P["ink"])
        n = 2 * R + 1
        fr = Frame(at(0, -0.1), 6.1, 6.1, (0, n, 0, n))
        self.cells(fr, "gauss", rgb.transpose(1, 0, 2)[::-1], gap=0.1)


class Sacks(PrimePlate):
    plate, pal, title = 2, "MAGNOLIA", "The Sacks Spiral"
    sub_tex = r"n\mapsto(\sqrt n,\,2\pi\sqrt n),\ \text{primes}\le20000"
    KEY = "ex119"

    def art(self):
        P = PF.primes(20000)
        assert len(P) == 2262
        r, th = np.sqrt(P), 2 * np.pi * np.sqrt(P)
        R = math.sqrt(20000) * 1.02
        fr = Frame(at(0, -0.1), 6.2, 6.2, (-R, R, -R, R))
        cols = [self.C(1) if p % 6 == 1 else self.C(2) for p in P]
        self.dots(fr, "sacks", np.c_[r * np.cos(th), r * np.sin(th)], cols, r=6.0)


if __name__ == "__main__":
    for cls in (Gauss, Sacks):
        out = f"ex119_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
