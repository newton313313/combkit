"""
範例 80：多層隨機海報——poster_layout 排隨機版面、poster_kit 畫每一層的遮罩、chroma.Canvas 一層一層疊（透明度、疊色方式、色差）。
同一個種子永遠得到同一張。輸出 ex80_Stack.png（512×768）。完整的產生器（設計檔、遮罩快取、定案檔）在
manim\\projects\\art\\nyamutsu\\codes\\stack.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex80_poster_stack.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402
from PIL import Image                                             # noqa: E402

from combkit import chroma as CH                                  # noqa: E402
from combkit import poster_layout as PL                           # noqa: E402
from combkit.draw.poster_kit import aspect, mask_plate, render_png  # noqa: E402

W, H, SEED, RES = 1024, 1536, 5, (512, 768)
FONT = "ariblk.ttf"


def layer_mask(items):
    tmp = Path("_ex80_mask.png")
    render_png(mask_plate(items, W, H), RES, tmp)
    m = np.asarray(Image.open(tmp).convert("L"), float) / 255
    tmp.unlink()
    return m


if __name__ == "__main__":
    discs = [{"circle": [c[0], c[1], r]} for c, r in PL.circles(W, H, PL.stream(SEED, 0), (3, 4), (250, 480))]
    word = PL.letters("Bauhaus", lambda ch: aspect(FONT, ch), W, H, PL.stream(SEED, 1), (260, 380))
    small = PL.letters("Bauhaus", lambda ch: aspect(FONT, ch), W, H, PL.stream(SEED, 2), (110, 160), "scatter")
    assert word == PL.letters("Bauhaus", lambda ch: aspect(FONT, ch), W, H, PL.stream(SEED, 1), (260, 380))   # 可重現
    glyphs = [[{"glyph": ch, "font": FONT, "box": list(b)} for ch, b in L] for L in (word, small)]
    k = RES[0] / W
    c = CH.Canvas("#F4EFE3", RES[::-1])
    c.add(layer_mask(discs), "#2455A4", 3 * k)
    c.add(layer_mask(glyphs[0]), "#1B1B1F", 5 * k)
    c.add(layer_mask(glyphs[1]), "#E03E2D", 8 * k, 90, 0.6, "multiply")
    Image.fromarray(CH.to_uint8(CH.radial(c.img, 8 * k))).save("ex80_Stack.png")
    print("wrote ex80_Stack.png")
