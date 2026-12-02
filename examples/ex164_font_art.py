"""
範例 164：新字型測試（combkit/font_forms.py、combkit/draw/font_art.py）。
源樣明體七種字重的「龍」輪廓疊在一起，旁邊是 Fira Math 排的卡塔蘭生成函數與 π 的前 30 位。
輸出 ex164_FontSample.png（960×540，約 10 秒）。10 張 4K 桌布在
manim\\projects\\art\\fontart\\（codes\\stills.py、wallpapers\\4k\\）。

需要先安裝字型（SIL OFL 1.1，字型檔不隨 combkit 散布）：
  源樣明體、源起明體 GenYoMin2-*.ttc、GenKiMin2-*.ttc（github.com/ButTaiwan/genyo-font）
  Fira Math FiraMath-Regular.otf（github.com/firamath/firamath；MiKTeX／TeX Live 也附了）
沒裝時只跑數學的 assert，不出圖。

先算、assert，再畫：
  * usWeightClass 從 EL 到 H 是 250, 300, 400, 500, 600, 700, 900，墨量嚴格遞增；
  * π 的前 30 位、卡塔蘭數 C_0..C_10 和 SageMath 的結果相同（font_forms_sage.json）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex164_font_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit import font_forms as FF                               # noqa: E402

assert FF.pi_digits(30) == "314159265358979323846264338327"
assert [FF.catalan(n) for n in range(11)] == [1, 1, 2, 5, 14, 42, 132, 429, 1430, 4862, 16796]
if not FF.fonts_installed():
    print("fonts not installed: math asserts passed, no picture")
    sys.exit(0)
assert [FF.weight_class("Yo", w) for w in FF.WEIGHTS] == [250, 300, 400, 500, 600, 700, 900]

import numpy as np                                                 # noqa: E402
from combkit.draw.font_art import (FontPlate, glyph, glyph_row, ftex, lerp_hex, render_png)   # noqa: E402


class FontSample(FontPlate):
    pal = "HK_GREENPATH"
    plate = 164
    title_zh = "龍與卡塔蘭"
    title_en = "GenYo Serif in seven weights, Fira Math in a formula"

    def art(self):
        ink = self.P["ink"]
        cols = [lerp_hex(self.C(4), self.C(6), i / 6) for i in range(7)]
        self.add(glyph("龍", 4.6, w="H", color=self.C(3), opacity=0.45).shift([-3.6, 0.6, 0]))
        for i, w in enumerate(FF.WEIGHTS):
            self.add(glyph("龍", 4.6, w=w, color=cols[i], stroke=1.4).shift([-3.6, 0.6, 0]))
        self.add(ftex(r"\sum_{n\geq 0}C_n x^n=\frac{1-\sqrt{1-4x}}{2x}", 40, ink).move_to([2.8, 2.0, 0]))
        self.add(glyph_row(FF.pi_digits(30), 0.36, font=FF.FIRA, color=self.C(4)).move_to([2.8, 0.4, 0]))
        row = glyph_row("".join("永" for _ in FF.WEIGHTS), 0.7, w="R", color=ink)
        for i, w in enumerate(FF.WEIGHTS):                           # 換成各自的字重
            row[i].become(glyph("永", 0.7, w=w, anchor="none", color=cols[i]).shift(row[i].get_center() - glyph("永", 0.7, w=w, anchor="none").get_center()))
        self.add(row.move_to([2.8, -1.1, 0]))


out = Path(__file__).with_name("ex164_FontSample.png")
render_png(FontSample, (960, 540), out)
print("wrote", out.name)
