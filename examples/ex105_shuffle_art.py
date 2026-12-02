"""
範例 105：洗牌的偏差——52 張牌的天真洗牌（每個位置都和任意一張交換）的位置表 52·P[a][b]
（列 = 原位置，欄 = 洗完的位置；log2 每 0.04 一階，中間色 = 剛好均勻），以及 52 張牌連續 8 次
完美 out-shuffle 的編織線（每張牌一條，第 8 次全部回到原位；顏色依循環）。
輸出 ex105_Naive.png 與 ex105_Faro.png（960×540）。數字約 1 秒算完。
完整的 12 張在 manim\\projects\\art\\shuffleart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex105_shuffle_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.shuffle_art import *                            # noqa: E402,F401,F403
from combkit import shuffle_forms as SF                           # noqa: E402


class Naive(ShufflePlate):
    plate, pal, title = 1, "FELT", "Naive Swap"
    sub_tex = r"52\,P_{\rm naive}\in[0.743,\ 1.352]"
    KEY = "ex105"

    def art(self):
        R = SF.naive_matrix(SF.DECK) * SF.DECK
        assert f"{R.min():.3f}" == "0.743" and f"{R.max():.3f}" == "1.352"
        L = 11
        cols = diverging(self.C(3), lerp_hex(self.P["bg"][0], self.P["ink"], 0.16), self.C(1), L)
        K = log_bands(R, 0.04, L) + L
        C = np.array([hexrgb(cols[k]) for k in K.ravel()], float).reshape(SF.DECK, SF.DECK, 3)
        self.cells(Frame(at(0), 6.1, 6.1, (0.0, 52.0, 0.0, 52.0)), "naive", C, 0.1)


class Faro(ShufflePlate):
    plate, pal, title = 2, "CASINO", "Eight Perfect Shuffles"
    sub_tex = r"\mathrm{ord}_{51}(2)=8"

    def art(self):
        p = SF.faro_out()
        assert SF.order(p) == 8
        W = SF.weave(p, 8)
        n = SF.DECK
        fr = Frame(at(0), BOX_W, BOX_H, (-0.15, 8.15, -0.5, n - 0.5))
        cols = [self.C(k) for k in range(1, 7)]
        who, e = {}, 0
        for c in SF.cycles(p):
            for x in c:
                who[x] = (len(c), e)
            e += len(c) == 8
        for card in range(n):
            ln, e = who[card]
            col = cols[e % 6] if ln == 8 else self.C(0)
            P = np.vstack([smooth_step((k, n - 1 - W[card, k]), (k + 1, n - 1 - W[card, k + 1]), 28)[:-1] for k in range(8)]
                          + [[8, n - 1 - W[card, 8]]])
            self.curve(fr, P, col, 2.0, opacity=0.9)


if __name__ == "__main__":
    for cls in (Naive, Faro):
        out = f"ex105_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
