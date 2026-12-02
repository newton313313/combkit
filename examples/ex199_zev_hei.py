"""
範例 199：宙黑體 Zev Hei TC（可變字型）的三個軸（combkit/font_forms.py 的 zev_*、combkit/draw/font_art.py 的 zglyph／zrow）。
「宙」五種字重、「宙黑體」三種寬度、C80＋IDSP 200 的一行（和 100% 一樣長）。輸出 ex199_ZevSample.png（960×540）。
10 張 4K 範例在 manim\\projects\\art\\fontart\\（第三批 18–27）。

需要先安裝宙黑體（github.com/chiron-fonts/zev-hei-tc，SIL OFL 1.1，字型檔不隨 combkit 散布）：
ZevHeiTC-N-VF.ttf、ZevHeiTC-F-VF.ttf 放進 %LOCALAPPDATA%\\Microsoft\\Windows\\Fonts。沒裝時只印訊息、不出圖。
第一次會子集化字型（約 40 秒，快取在 combkit/cache/），每個新的軸位置再約 20 秒。

先 assert 再畫：漢字前進寬 = wdth/100 + IDSP/1000 em；字重越重「永」的墨量越多。

在 examples/ 資料夾裡執行：
    python ex199_zev_hei.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit import font_forms as FF                               # noqa: E402

if not FF.zev_installed():
    print("Zev Hei TC not installed: no picture")
    sys.exit(0)
for w, d in ((75, 0), (100, 0), (125, 0), (80, 200)):
    assert abs(FF.zev_advance("宙", wdth=w, idsp=d) - (w / 100 + d / 1000)) < 1e-9
ink = [FF.zev_ink("永", wght=w) for w in (200, 400, 600, 900)]
assert all(a < b for a, b in zip(ink, ink[1:])), ink

from combkit.draw.font_art import ZevPlate, zglyph, zrow, zt, lerp_hex, render_png   # noqa: E402


class ZevSample(ZevPlate):
    pal = "HK_CRYSTAL"
    plate = 199
    title_zh = "宙黑體的三個軸"
    title_en = "wght, wdth and IDSP of a variable font"

    def art(self):
        ink_ = self.P["ink"]
        for i, w in enumerate((200, 400, 600, 900)):
            col = lerp_hex(self.C(1), self.C(4), i / 3)
            self.add(zglyph("宙", 1.3, wght=w, color=col).shift([-5.0 + 1.6 * i, 1.9, 0]))
            self.add(zt(str(w), 16, 300, color=ink_, opacity=0.7).move_to([-5.0 + 1.6 * i, 0.95, 0]))
        for i, w in enumerate((75, 100, 125)):
            row = zrow("宙黑體", 0.6, wght=500, wdth=w, color=self.C(2 + i))
            self.add(row.move_to([3.4, 2.4 - 0.85 * i, 0]))
        for i, (w, d) in enumerate(((100, 0), (80, 200))):
            row = zrow("天地玄黃宇宙洪荒", 0.55, wght=400, wdth=w, idsp=d, color=ink_)
            self.add(row.shift([-5.3, -0.4 - 0.9 * i, 0]))
            self.add(zt("100%" if d == 0 else "C80 + IDSP 200", 14, 300, color=ink_, opacity=0.7)
                     .move_to([-5.3 + row.run_width + 1.2, -0.2 - 0.9 * i, 0]))


out = Path(__file__).with_name("ex199_ZevSample.png")
render_png(ZevSample, (960, 540), out)
print("wrote", out.name)
