"""
範例 134：撞球軌跡——橢圓撞球的 Poncelet 多邊形（轉數 2/7，六個起點都閉合），
以及體育場撞球（半徑 1、直邊長 2）裡一條 400 次碰撞的軌跡。
輸出 ex134_Poncelet.png 與 ex134_Stadium.png（960×540）。兩張各約 2–4 秒。
完整的 12 張在 manim\\projects\\art\\billiart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex134_billi_art.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.billi_art import *                              # noqa: E402,F401,F403
from combkit import billi_forms as BF                             # noqa: E402


def ellipse_pts(a, b, n=400):
    t = np.linspace(0, 2 * math.pi, n)
    return np.c_[a * np.cos(t), b * np.sin(t)]


class Poncelet(BilliPlate):
    plate, pal = 1, "CUESTICK"
    title = "Poncelet Stars"
    sub_tex = r"\text{rotation number }2/7\text{: every start closes after 7 bounces}"
    KEY = "ex134"

    def art(self):
        a, b = BF.ELL
        lam = BF.poncelet_lambda(2, 7)
        items = [(BF.poncelet_polygon(lam, 0.2 + j * 2 * math.pi / 7 / 6, 7)[:-1], self.C(1 + j % 4), 1.8, True) for j in range(6)]
        items.append((ellipse_pts(a, b), self.P["ink"], 2.6, True))
        self.paths(Frame(at(0, 0), 9.6, 6.0, (-1.66, 1.66, -1.0375, 1.0375)), "pon", items)


class Stadium(BilliPlate):
    plate, pal = 2, "BAIZE"
    title = "Bunimovich's Stadium"
    sub_tex = r"\text{one orbit, 400 bounces}"
    KEY = "ex134"

    def art(self):
        P = BF.stadium_orbit(1.0, (0.1, 0.2), (0.71, 0.29), 400)
        t = np.linspace(-math.pi / 2, math.pi / 2, 200)
        out = np.r_[np.c_[1 + np.cos(t), np.sin(t)], np.c_[-1 - np.cos(t), -np.sin(t)]]
        self.paths(Frame(at(0, 0), 12.4, 6.0, (-2.09, 2.09, -1.0116, 1.0116)), "st",
                   [(P, self.C(3), 1.2), (out, self.P["ink"], 3.0, True)])


if __name__ == "__main__":
    for cls in (Poncelet, Stadium):
        out = f"ex134_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
