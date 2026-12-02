"""
範例 125：二維 Ising 模型——256 × 256 的自旋在 T_c（Swendsen–Wang 150 步），
以及 L = 2…8 的環面由精確態密度 g(E) 算出的比熱 c_L(T)，和 Onsager 的無限晶格曲線。
輸出 ex125_Critical.png 與 ex125_Heat.png（960×540）。第一張的模擬約 10 秒，第二張約 10 秒（8 × 8 的態密度）。
完整的 12 張在 manim\\projects\\art\\isingart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex125_ising_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.ising_art import *                              # noqa: E402,F401,F403
from combkit import ising_forms as IF                             # noqa: E402


class Critical(IsingPlate):
    plate, pal, title = 1, "MAGNET", "At the Critical Point"
    sub_tex = r"256\times256\ \text{at }T_c=2/\ln(1+\sqrt2)"
    KEY = "ex125"

    def art(self):
        S, lab = IF.sw_run(256, IF.TC, 150, seed=1)
        fr = Frame(at(0, -0.1), 6.2, 6.2, (0, 256, 0, 256))
        self.cells(fr, "crit", spin_rgb(S, self.C(2), self.C(1)), gap=0.0)


class Heat(IsingPlate):
    plate, pal, title = 2, "SLEET", "Specific Heat of Small Tori"
    sub_tex = r"\text{exact }c_L(T),\ L=2,\dots,8"
    KEY = "ex125"

    def art(self):
        assert sum(IF.dos_list(4)) == 2 ** 16
        T = np.linspace(1.0, 4.0, 300)
        X = lambda t: -5.4 + (t - 1.0) / 3.0 * 11.0
        Y = lambda c: at(0, -2.6)[1] + c / 2.6 * 5.4
        ramp = [self.C(2), self.C(5), self.C(4), self.C(3), self.C(1)]
        for k, L in enumerate(IF.DOS_LS):
            self.add(polyline(np.c_[X(T), Y(IF.exact_c(L, T))], ramp_hex(ramp, k / (len(IF.DOS_LS) - 1)), 2.2))
        self.add(polyline(np.c_[X(T), Y(np.minimum(IF.onsager_c(T), 2.6))], self.P["ink"], 1.6, opacity=0.8))


if __name__ == "__main__":
    for cls in (Critical, Heat):
        out = f"ex125_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
