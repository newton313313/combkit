"""
範例 71：同心環數字（ringnum 的做法）——最內環是個位、每多一位往外加一環；每環 10 格，從正上方順時針塗 d 格代表 d。
先算、assert，再畫：這裡寫出 Fibonacci 數列的前面幾項，底部自動加上 0–20 的計數鑰匙。輸出 ex71_Fibonacci.png（960×540；改 RES 可出 4K）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex71_ring_numerals.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit import ring_numerals as RN                           # noqa: E402
from combkit.draw.numeral_art import *                            # noqa: E402

RES = (960, 540)


class Fibonacci(NumeralPlate):
    plate, pal, u = 1, "MINT", 0.12
    terms = RN.fibonacci(120)
    stops = ("#2A9D8F", "#264653", "#E76F51", "#F4A261")


if __name__ == "__main__":
    F = RN.fibonacci(120)
    assert RN.rings(129) == [(0, 9), (1, 2), (2, 1)]          # 129：內環 9、次環 2、外環 1
    assert all(RN.unrings(RN.rings(n)) == n for n in F)
    k, _ = glyph_layout(F, 0.12)
    assert k < len(F)
    out = Path("ex71_Fibonacci.png")
    render_png(Fibonacci, RES, out)
    print("wrote", out)
