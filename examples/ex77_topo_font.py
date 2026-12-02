"""
範例 77：拓撲字體（topofont）——粗字母沿纖維收縮回細骨架，字母本身就是形變收縮。
先算、assert，再畫：這裡寫一個字，每個字母都檢查同倫型與纖維不交叉。輸出 ex77_Knot.png（960×540；改 RES 可出 4K）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex77_topo_font.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit import topo_letters as TL                            # noqa: E402
from combkit.draw.topo_font import *                              # noqa: E402

WORD = "Knot"
STOPS = ("#2455A4", "#E03E2D", "#F2B91C", "#2455A4")


class Knot(FontPlate):
    plate, pal = 1, "BAUHAUS"

    def art(self):
        for pl in line_fit(WORD, 0, 0.3, 12.0):
            self.add(VGroup(*fibre_bundle(pl, STOPS, 0.8)))
            self.add(VGroup(*skeleton(pl, self.P["ink"], 2.2)))


if __name__ == "__main__":
    for ch in WORD:
        assert TL.graph_betti(ch) == TL.tube_betti(ch) == TL.BETTI[TL.HOMOTOPY[ch]]
        assert TL.check_fibres(ch, F=fibres_of(ch))["crossings"] == 0
    out = Path("ex77_Knot.png")
    render_png(Knot, (960, 540), out)
    print("wrote", out)
