"""
範例 95：混沌與碎形的平面藝術——logistic 分岔圖的密度（直方圖等化後分階）與 Douady 兔子（內部依落入週期 3 的相位上色）。
輸出 ex95_Bifurcation.png（960×460）與 ex95_Rabbit.png（600×460）。完整的 12 張在
manim\\projects\\art\\chaosart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex95_chaos_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit import chaos_forms as CF                             # noqa: E402
from combkit.draw.chaos_art import colorize, density_png, equalize, hexrgb, rgb_png  # noqa: E402

if __name__ == "__main__":
    D = CF.bif_density("logistic", *CF.LOGI, 960, 460, per=4, skip=2000, keep=400)
    density_png(D, ["#F4EFE3", "#E9C9A0", "#E58F65", "#E03E2D", "#2455A4", "#1B1B1F"], "ex95_Bifurcation.png", bands=8, eq=True)

    c = CF.bulb_centre(3)                                         # 週期 3 的超吸引參數：Douady 兔子
    W, H = 600, 460
    box = ((-1.6, 1.6), (-1.6 * H / W, 1.6 * H / W))
    E, Sm = CF.M.esc_grid("julia", box, W, H, 400, 8.0, c)
    rgb = colorize(equalize(Sm, E >= 0) ** 3, ["#F7D6CF", "#F0B8AE", "#C98A9B", "#2A1A3A"], 0.0, 1.0, bands=6)
    jj, ii = np.nonzero(E < 0)
    Z = -1.6 + (ii + 0.5) * 3.2 / W + 1j * (box[1][1] - (jj + 0.5) * (box[1][1] - box[1][0]) / H)
    rgb[jj, ii] = np.array([hexrgb(h) for h in ("#2E86AB", "#F6AE2D", "#D1345B")], np.uint8)[CF.julia_phase(c, 3, Z)]
    rgb_png(rgb, "ex95_Rabbit.png")
    print("wrote ex95_Bifurcation.png, ex95_Rabbit.png; c =", c)
