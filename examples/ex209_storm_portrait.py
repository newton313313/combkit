"""
範例 209：閃電＋發光眼睛的哏圖（combkit.draw.storm_fx，1.232.0；整理自 wojak 計畫的 meme67.py）。
同一顆示範用的頭套四組配色：紫色雷雨、藍光束配橘色輪廓光、黃色閃電、紅眼加火光。不用任何外來素材，也不需要 ManimGL。

在 examples/ 資料夾裡執行：
    python ex209_storm_portrait.py   → renders/ex209_storm_portrait.png（四張並排）、renders/ex209_grid.png（讀眼睛位置用的座標圖）

換成自己的圖：img = Image.open(透明底的 PNG)；先 measure_grid(img, "grid.png") 讀出眼睛的比例座標，再丟給 storm_portrait。
"""
import sys
from pathlib import Path

from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
from combkit.draw.storm_fx import DEMO_EYES, LOOKS, demo_face, measure_grid, storm_portrait  # noqa: E402

OUT = Path(__file__).resolve().parent / "renders"
OUT.mkdir(exist_ok=True)
face = demo_face(900)
measure_grid(face, OUT / "ex209_grid.png")

JOBS = [dict(look="violet", text="6 7"),
        dict(look="blue_orange", text="SIX SEVEN", text_size=250, lasers=(196, -14)),
        dict(look="volt", text="6 7", eye_r=(0.06, 0.045)),
        dict(look="red", text="6 7", ember=(0.56, 0.70))]
assert all(j["look"] in LOOKS for j in JOBS)
tiles = [storm_portrait(face, DEMO_EYES, height=1150, seed=11 * (i + 1), **j) for i, j in enumerate(JOBS)]
assert all(t.size == (1080, 1350) for t in tiles)
sheet = Image.new("RGB", (4 * 540, 675))
for i, t in enumerate(tiles):
    sheet.paste(t.resize((540, 675), Image.LANCZOS), (i * 540, 0))
sheet.save(OUT / "ex209_storm_portrait.png")
print(OUT / "ex209_storm_portrait.png")
