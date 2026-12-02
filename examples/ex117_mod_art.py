"""
範例 117：模形式的色相圖——j 不變量在 Poincaré 圓盤上的相位圖（顏色 = arg j，明暗帶 = log|j|），
以及 Eisenstein 級數 E₄ 在上半平面的一段。
輸出 ex117_J.png 與 ex117_E4.png（960×540）。兩張的計算各約 5–10 秒。
完整的 12 張在 manim\\projects\\art\\modart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex117_mod_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.mod_art import *                                # noqa: E402,F401,F403
from combkit import mod_forms as MF                               # noqa: E402


class J(ModPlate):
    plate, pal, title = 1, "LAPIS", "The j-Invariant"
    sub_tex = r"j(\tau)=q^{-1}+744+196884\,q+\cdots"
    KEY = "ex117"

    def art(self):
        assert abs(MF.evaluate("j", np.array([1j]))[0] - 1728) < 1e-6
        cols = [self.C(k) for k in (1, 3, 2, 5, 4, 6)]
        fr = Frame(at(0), 6.2, 6.2, (-1.0, 1.0, -1.0, 1.0))
        self.raster(fr, "j", disk_build(lambda t: MF.evaluate("j", t), cols, 12, 1.5, 0.32, self.P["bg"][0]))


class E4(ModPlate):
    plate, pal, title = 2, "IRIS", "Eisenstein Series E4"
    sub_tex = r"E_4=1+240\sum\sigma_3(n)q^n"
    KEY = "ex117"

    def art(self):
        cols = [self.C(k) for k in (1, 3, 2, 5, 4, 6)]
        fr = Frame(at(0), 12.0, 6.0, (-1.0, 1.0, 0.0, 1.0))
        self.raster(fr, "e4", half_build(lambda t: MF.evaluate("E4", t), cols, 12, 1.5, 0.32, self.P["bg"][0], 0.01))


if __name__ == "__main__":
    for cls in (J, E4):
        out = f"ex117_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
