"""
範例 109：角動量的織錦——3j 符號 (20 20 20; m1 m2 −m1−m2) 在 (m1, m2) 平面上的地圖，
以及 Wigner 小 d 矩陣 d^20_{m'm}(π/3)（紅正、藍負，越深絕對值越大）。
輸出 ex109_ThreeJ.png 與 ex109_DMatrix.png（960×540）。兩張的計算各不到 1 秒。
完整的 12 張在 manim\\projects\\art\\wignerart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex109_wigner_art.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.wigner_art import *                             # noqa: E402,F401,F403
from combkit import wigner_forms as WF                            # noqa: E402


class ThreeJ(WignerPlate):
    plate, pal, title = 1, "VELVET", "The 3j Symbol (20 20 20; m1 m2 m3)"
    sub_tex = r"\begin{pmatrix}20&20&20\\ m_1&m_2&-m_1-m_2\end{pmatrix}"
    KEY = "ex109"

    def art(self):
        M = WF.map3j(20, 20, 20)
        assert abs(np.nansum(M ** 2) - 1) < 1e-12                       # Σ (3j)² = 1
        fr = Frame(at(0), 6.2, 6.2, (0.0, 41.0, 0.0, 41.0))
        self.signed(fr, "m3j", M, np.nanmax(np.abs(M)), self.C(2), self.C(1), 8, 0.5)


class DMatrix(WignerPlate):
    plate, pal, title = 2, "ENAMEL", "Wigner d-Matrix, j = 20"
    sub_tex = r"d^{20}_{m'm}(\pi/3)"
    KEY = "ex109"

    def art(self):
        D = WF.wigner_d(20, math.pi / 3)
        assert np.allclose(D @ D.T, np.eye(41), atol=1e-10)            # 正交
        fr = Frame(at(0), 6.2, 6.2, (0.0, 41.0, 0.0, 41.0))
        self.signed(fr, "d20", D, np.abs(D).max(), self.C(2), self.C(1), 8, 0.5)


if __name__ == "__main__":
    for cls in (ThreeJ, DMatrix):
        out = f"ex109_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
