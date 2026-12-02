"""
範例 102：極限環套娃——Liénard 系統 ẋ = y − εF(x)、ẏ = −x 的五個一層套一層的極限環
（F 讓 Melnikov 函數的根在 r = 1…5；環與環之間的區域用 ring_index 分色，穩定的環畫實線、不穩定的畫虛線），
以及 ẋ = μ(y − F(x))、ẏ = −x/μ 的 25 條鬆弛振盪（μ = 1…100）由圓變成跳躍的曲線。
輸出 ex102_Doll.png 與 ex102_Relax.png（960×540）。完整的 12 張在
manim\\projects\\art\\cycleart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex102_cycle_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.cycle_art import *                              # noqa: E402,F401,F403
from combkit import cycle_forms as CY                             # noqa: E402


class Doll(CyclePlate):
    plate, pal, title = 1, "PEONY", "Five Nested Cycles"
    sub_tex = r"M(r)\propto\textstyle\prod_{j=1}^{5}(r^2-j^2)"

    def art(self):
        Nn = CY.nest(0.5)
        cyc = [q["pts"] for q in Nn["cycles"]]
        cols = [self.C(k) for k in range(1, 7)]
        bg = self.P["bg"][0]
        fr = Frame(at(0), 6.0, 6.0, (-5.75, 5.75, -5.75, 5.75))
        path = self.cache("doll")
        if not path.exists():
            X, Y = fr.grid(2)
            k = CY.ring_index(X, Y, cyc)                                   # (x, y) 在幾個環裡面
            fr.png(region_rgb(np.where(k == 0, -1, 5 - k), cols, bg), path, 2)
        self.add(self.image(path, fr.w, fr.h, fr.c))
        for q in Nn["cycles"]:
            Q = fr.to(q["pts"])
            if q["kind"] == "stable":
                self.add(polyline(Q, self.C(0), 2.4, closed=True))
            else:
                self.add(dashed(Q, self.C(0), 1.8, 0.07, 0.05, closed=True))


class Relax(CyclePlate):
    plate, pal, title = 2, "NIGHT", "From Circle to Jump"
    sub_tex = r"T\approx(3-2\ln 2)\,\mu"

    def art(self):
        Cu = CY.relax()["curves"]
        fr = fit_frame(Cu.reshape(-1, 2), at(0), BOX_W, BOX_H, 0.06)
        for k, P in enumerate(Cu):
            self.add(polyline(fr.to(P), lerp_hex(self.C(1), self.C(2), k / (len(Cu) - 1)), 1.6, closed=True))


if __name__ == "__main__":
    for cls in (Doll, Relax):
        out = f"ex102_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
