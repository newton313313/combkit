"""
範例 201：用宙黑體當記號畫 combkit 算出來的圖（combkit/draw/font_art.py 的 ZevCanvas）。
巴斯卡三角形 C(n, k) mod 5（combkit/automa_forms.py 的 pascal_mod）：餘數 1–4 由字重 200 到 900，0 畫成淡點。
輸出 ex201_ZevCanvas.png（960×540）。12 張 4K 範例在 manim\\projects\\art\\fontart\\（第四批 28–39）。

ZevCanvas 用 PIL 直接設定可變字型的 wght／wdth／IDSP，把上千個字蓋在一張 3840×2160 的點陣上（任何字都行，不必子集化）。
需要先安裝宙黑體（github.com/chiron-fonts/zev-hei-tc，SIL OFL 1.1，字型檔不隨 combkit 散布）；沒裝時只印訊息、不出圖。

先 assert 再畫：pascal_mod 和 math.comb 一致。

在 examples/ 資料夾裡執行：
    python ex201_zev_canvas.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit import font_forms as FF                               # noqa: E402
from combkit import automa_forms as AF                             # noqa: E402

if not FF.zev_installed():
    print("Zev Hei TC not installed: no picture")
    sys.exit(0)
N, p = 36, 5
A = AF.pascal_mod(N, p)
assert all(A[i, j] == math.comb(i, j) % p for i in range(N) for j in range(i + 1))

from combkit.draw.font_art import ZevPlate, ZevCanvas, render_png   # noqa: E402

WGT = {1: 200, 2: 450, 3: 650, 4: 900}


class ZevCanvasSample(ZevPlate):
    pal = "INKWELL"
    plate = 201
    title_zh = "巴斯卡三角形 mod 5"
    title_en = "Every mark is a Zev Hei character; residue 1→4 from weight 200 to 900"

    def art(self):
        cv = ZevCanvas()
        dy, dx = 5.6 / (N - 1), 12.0 / (N - 1)
        for i in range(N):
            for j in range(i + 1):
                r = int(A[i, j])
                x, y = (j - i / 2) * dx, 3.4 - i * dy
                if r:
                    cv.text(str(r), x, y, 0.26, self.C(r), 0.95, wght=WGT[r])
                else:
                    cv.text("·", x, y, 0.2, self.P["ink"], 0.3)
        self.add(cv.mob("ex201"))


out = Path(__file__).with_name("ex201_ZevCanvas.png")
render_png(ZevCanvasSample, (960, 540), out)
print("wrote", out.name)
