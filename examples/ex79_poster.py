"""
範例 79：現代主義海報（poster_kit）——直式畫面、純色、大字母，字母可以超出畫面。
座標用設計稿的像素，左上角為原點。輸出 ex79_Poster.png（640×960；改解析度可出大圖）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex79_poster.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.poster_kit import *                             # noqa: E402


class Poster(PosterPlate):
    bg = "#F4EFE3"

    def art(self):
        self.add(self.disc((760, 330), 300, "#E03E2D"), self.disc((180, 1300), 420, "#2455A4"))
        self.add(self.font_glyph("ariblk.ttf", "A", (-60, 120, 720, 760), "#1B1B1F"))
        self.add(self.font_glyph("ariblk.ttf", "z", (500, 900, 560, 520), "#1B1B1F"))


if __name__ == "__main__":
    assert len(outline("ariblk.ttf", "A")) == 2 and len(outline("ariblk.ttf", "z")) == 1        # A 有一個洞
    out = Path("ex79_Poster.png")
    render_png(Poster, (640, 960), out)
    print("wrote", out)
