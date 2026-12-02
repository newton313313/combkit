"""
範例 104：神經的節拍——Hodgkin–Huxley 神經元在 40 個常數電流下 250 ms 內的放電條碼
（每一列一個電流，每一個放電一根短條），以及 Hopfield 網路（81 個神經元、存 5 個數字）
從 1/3 格子翻面的雜訊回想出數字 2 的 8 個瞬間。
輸出 ex104_Spikes.png 與 ex104_Recall.png（960×540）。第一次執行要積 40 條 HH（約 30 秒，之後讀快取）。
完整的 12 張在 manim\\projects\\art\\neuroart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex104_neuro_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit.draw.neuro_art import *                              # noqa: E402,F401,F403
from combkit import neuro_forms as NE                             # noqa: E402


class Spikes(NeuroPlate):
    plate, pal, title = 1, "NEURON", "Forty Currents"
    sub_tex = r"I_{\rm rep}=6.25\ \mu\mathrm{A/cm^2}"

    def art(self):
        H = NE.hh_runs()
        n = len(H["I"])
        fr = Frame(at(0), BOX_W, BOX_H, (0.0, NE.HH_T, 0.0, float(n)))
        for k in range(n):
            col = lerp_hex(self.C(5), self.C(2), k / (n - 1))
            y = n - k - 0.5
            for s in H["spikes"][k][np.isfinite(H["spikes"][k])]:
                self.add(polyline(fr.to(np.array([[s, y - 0.36], [s, y + 0.36]])), col, 2.5))


class Recall(NeuroPlate):
    plate, pal, title = 2, "SYNAPSE", "Remembering a Digit"
    sub_tex = r"81\ \text{neurons},\ 5\ \text{memories}"

    def art(self):
        r = NE.recall_frames(keys=("2",))[0]
        nf = len(r["frames"])
        dx = BOX_W / nf
        off = lerp_hex(self.P["bg"][0], self.C(0), 0.08)
        for j, s in enumerate(r["frames"]):
            pixel_digit(self, s, at(-BOX_W / 2 + (j + 0.5) * dx), 1.4, self.C(1) if j == nf - 1 else self.C(0), off)


if __name__ == "__main__":
    for cls in (Spikes, Recall):
        out = f"ex104_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
