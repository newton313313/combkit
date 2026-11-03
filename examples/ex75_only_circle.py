"""
範例 75：同心環數字的純同心圓版（ringnum onlycircle）——幾位數就幾個完整的圓，每位的數字越大、圓框越粗，沒有中心點。
先算、assert，再畫：這裡寫出卡塔蘭數，底部自動加上 0–20 的計數鑰匙。輸出 ex75_Catalan.png（960×540；改 RES 可出 4K）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex75_only_circle.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit import ring_numerals as RN                           # noqa: E402
from combkit.draw.numeral_art import *                            # noqa: E402


class Catalan(CirclePlate):
    plate, pal, u = 1, "BAUHAUS", 0.12
    terms = RN.catalans(60)


if __name__ == "__main__":
    C = RN.catalans(60)
    assert C[:6] == [1, 1, 2, 5, 14, 42]
    assert all(RN.circle_digit(RN.circle_width(d, 0.12), 0.12) == d for n in C for _, d in RN.rings(n))
    k, _ = glyph_layout(C, 0.12)
    assert k < len(C)
    out = Path("ex75_Catalan.png")
    render_png(Catalan, (960, 540), out)
    print("wrote", out)
