"""
範例 72：同心環數字的單色版（ringnum v2）——沒有刻度，每環一條圓頭弧線，弧長是 d/10 圈；0 是一個圓點。
先算、assert，再畫：這裡寫出卡塔蘭數，底部自動加上 0–20 的計數鑰匙。輸出 ex72_Catalan.png（960×540；改 RES 可出 4K）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex72_ring_arcs.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit import ring_numerals as RN                           # noqa: E402
from combkit.draw.numeral_art import *                            # noqa: E402


class Catalan(ArcPlate):
    plate, pal, u = 1, "BAUHAUS", 0.12
    terms = RN.catalans(60)


if __name__ == "__main__":
    C = RN.catalans(60)
    assert C[:6] == [1, 1, 2, 5, 14, 42] and all(RN.unrings(RN.rings(n)) == n for n in C)
    k, _ = glyph_layout(C, 0.12)
    assert k < len(C)
    out = Path("ex72_Catalan.png")
    render_png(Catalan, (960, 540), out)
    print("wrote", out)
