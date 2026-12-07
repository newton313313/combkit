"""
範例 216：怪核模板換調色盤（combkit.draw.weird_fx 的 pal=，1.237.0）。

六個模板各配一組不同的調色盤，各出一張圖；三組是 weird_fx 內建的（WEIRD_PALS），三組是 combkit 調色盤庫裡的：

    watchers × STAR_BUNNY     （調色盤庫 swatch_pal：亮黃底、紫色）
    corridor × acid           （內建：顏色全部放錯位置）
    mushroom × COSMIC_BLAZE   （調色盤庫 swatch_pal：深紫底、橘色）
    dream    × MAGMA_MIST     （調色盤庫 swatch_pal：墨綠底、橘黃）
    stairs   × bloodmoon      （內建：紅色的天）
    pool     × gameboy        （內建：四階綠）

換調色盤的寫法（每個模板、compose、mix、roughen 都有 pal=）：

    Wf.tpl_watchers(pal="night")                         內建的名稱（Wf.WEIRD_PALS：sepia、night、bloodmoon、acid、mint、gameboy、newsprint、vapor）
    Wf.tpl_watchers(pal="DONT_PANIC")                    調色盤庫的名稱（swatch_pal、hk_pal、bm_pal、p2_pal、rain_pal、bang_dream_pal、flag_pal、punk_pal）
    Wf.tpl_watchers(pal=dict(sky="#200030", grass="#FF00AA"))        只換幾個角色，其餘照原色
    Wf.tpl_watchers(pal=["#0B132B", "#3A506B", "#5BC0BE", "#F2E86D", "#FF6B6B"])   隨便一串色碼，自動分配
    with Wf.use_palette("sepia"): ...                    這一段裡畫的東西（eye、house、compose…）全部用這組
    class MyScene(WeirdLesson): palette = "night"        怪核教學基底：背景、標題、裝飾字、眼睛換色；白紙黑字不換

在 examples/ 資料夾裡執行：
    python ex216_weird_palettes.py          → renders/ex216_<模板>_<調色盤>.png（六張）、ex216_sheet.png（六張的總覽＋色票）、
                                               ex216_lesson_night.png（WeirdLesson 換調色盤的一格畫面，1280×720）
    python ex216_weird_palettes.py --still  不做 ex216_lesson_night.png（不需要 ManimGL 與 LaTeX）
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE.parent))                             # 讓 combkit 可以 import（已 pip install 就不需要）
STILL = "--still" in sys.argv
sys.argv = ["manimgl", "-w"]                                     # 以「寫檔、不開視窗」初始化 manimlib（調色盤庫會 import 它）

import numpy as np  # noqa: E402
from PIL import Image  # noqa: E402

from combkit.draw import weird_fx as Wf  # noqa: E402

RENDERS = HERE / "renders"                                       # 不要叫 OUT：from manimlib import * 會蓋掉它
RENDERS.mkdir(exist_ok=True)

PAIRS = (("watchers", "STAR_BUNNY"), ("corridor", "acid"), ("mushroom", "COSMIC_BLAZE"), ("dream", "MAGMA_MIST"), ("stairs", "bloodmoon"), ("pool", "gameboy"))
assert [t for t, _ in PAIRS] == list(Wf.TEMPLATES) and len({p for _, p in PAIRS}) == 6

made = {}
for tpl, pal in PAIRS:
    k0, k = Wf.TEMPLATES[tpl](layout="fixed"), Wf.TEMPLATES[tpl](pal=pal, layout="fixed")     # 原來手排的構圖；隨機擺放見 ex217
    assert k.names() == k0.names()                               # 圖層一樣，只有顏色不同
    a0, a1 = np.asarray(k0.flatten().convert("RGB"), float), np.asarray(k.flatten().convert("RGB"), float)
    assert np.abs(a1 - a0).mean() > 10, (tpl, pal)
    made[tpl] = Wf.degrade(k.flatten(), 0.6, 40)
    made[tpl].save(RENDERS / f"ex216_{tpl}_{pal}.png")
    print(f"ex216_{tpl}_{pal}.png  {k.size}  和原色平均差 {np.abs(a1 - a0).mean():.0f}／255")
assert Wf.current_palette() is None                              # 用完就回到原色

# ---- 總覽：三欄兩列，每張下面是這組調色盤的色票（由左到右：dark、stone、light、sky、haze、grass、red、pink、yellow、orange、earth、violet、teal、cloud）
CW, CH = 720, 800
sheet = Image.new("RGB", (3 * CW, 2 * CH), "#101010")
for i, (tpl, pal) in enumerate(PAIRS):
    x0, y0 = CW * (i % 3), CH * (i // 3)
    im = made[tpl].copy()
    im.thumbnail((CW - 40, CH - 150), Image.LANCZOS)
    sheet.paste(im, (x0 + (CW - im.width) // 2, y0 + 20 + (CH - 150 - im.height) // 2))
    sheet.paste(Wf.palette_card(pal, CW - 40, 44), (x0 + 20, y0 + CH - 112))
    lab = Wf.paint_text(f"{tpl} x {pal}", 30, "arial.ttf", "#FFFFFF")
    sheet.paste(lab, (x0 + 20, y0 + CH - 58), lab)
sheet.save(RENDERS / "ex216_sheet.png")
print("ex216_sheet.png")

# ---- 怪核教學基底換調色盤：同一個場景，只多一行 palette = "night"
if not STILL:
    from manimlib import *  # noqa: E402,F401,F403

    from combkit.draw.art_kit import render_png  # noqa: E402
    from combkit.draw.weird_lesson import PRED, WeirdLesson  # noqa: E402

    class NightLesson(WeirdLesson):
        cache_dir = RENDERS / "_ex216_cache"
        palette = "night"

        def construct(self):
            self.backdrop("meadow", [("eye", 3), dict(name="house", x=0.84, depth=0.4), dict(name="mushroom", x=0.12, depth=0.15)], seed=5, cut=False)
            self.title("換一組調色盤")
            self.deco("你記得這裡嗎？", 0.74, 0.16, 50, PRED, deg=-3)
            self.eye(0.70, 0.40, 1.0, seed=2)
            f = self.formula(r"f(s)=\tfrac14+\tfrac14 s+\tfrac12 s^2", 50).move_to(1.6 * LEFT + 0.2 * DOWN)
            self.add(f)
            self.say("背景換了顏色；白紙上的公式還是黑字", wait=0)

    render_png(NightLesson, (1280, 720), RENDERS / "ex216_lesson_night.png")
    print("ex216_lesson_night.png")
