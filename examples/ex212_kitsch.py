"""
範例 212：「糟糕設計」模板（combkit.draw.kitsch_fx，1.234.0）。
五個模板各出一張圖；再用其中一個做 ManimGL 短片：每個字是獨立的 ImageMobject，一個一個彈出來。

    star      黃色網點＋星星邊框：藍色立體黑體、銅色浮雕明體
    lace      藍底網紋＋蕾絲花邊＋鐵鍊：綠色深立體字、紅色斜體加黃邊加發光、拱形英文
    molecule  橘色網紋＋水分子：白字黑邊、紅色浮雕大字、被劃掉的錯字
    balls     紫色網點＋彩色大球：硬壓扁的紅邊黑字、螢光綠斜體、桃紅深立體字、直排發光字
    rollcall  白底黑粗線分格：一張臉 → 四張臉 → 一群臉各喊一聲

在 examples/ 資料夾裡執行：
    python ex212_kitsch.py          → renders/ex212_<模板>.png（五張）、ex212_sheet.png、ex212_pop.mp4（1920×1080，約 4 秒，海報在中間）
    python ex212_kitsch.py --still  只出圖，不做短片
換字：K.tpl_star(lines=("第一行", "第二行"))；每個模板的 lines 見它的說明。
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE.parent))                             # 讓 combkit 可以 import（已 pip install 就不需要）
STILL = "--still" in sys.argv
sys.argv = ["manimgl", "-w"]                                     # 以「寫檔、不開視窗」初始化 manimlib

from PIL import Image  # noqa: E402

from combkit.draw import kitsch_fx as K  # noqa: E402
from combkit.draw.storm_fx import demo_face  # noqa: E402

RENDERS = HERE / "renders"
RENDERS.mkdir(exist_ok=True)

# ---- 五張圖
made = {}
for name, tpl in K.TEMPLATES.items():
    made[name] = tpl(demo_face(600)) if name == "rollcall" else tpl()
    im = made[name].flatten()
    assert im.size == made[name].size and len(made[name].names()) >= 6
    im.save(RENDERS / f"ex212_{name}.png")
    print(f"ex212_{name}.png  {im.size}  {len(made[name].names())} 層")
sheet = Image.new("RGB", (2160, 1440), "#FFFFFF")
for i, name in enumerate(K.TEMPLATES):
    im = made[name].flatten()
    im.thumbnail((720, 720), Image.LANCZOS)
    sheet.paste(im, (720 * (i % 3) + (720 - im.width) // 2, 720 * (i // 3) + (720 - im.height) // 2))
sheet.save(RENDERS / "ex212_sheet.png")
print("ex212_sheet.png")

# ---- ManimGL：每個字各自彈出來
if not STILL:
    from manimlib import *  # noqa: E402,F401,F403

    from combkit.draw.art_kit import render_video  # noqa: E402

    class Pop(Scene):
        def construct(self):
            k = K.tpl_star(size=1080)
            bg, m = k.mobs(height=FRAME_HEIGHT, folder=RENDERS, prefix="_ex212_")
            assert set(m) == set(k.names())
            self.add(bg.copy().set_width(FRAME_WIDTH).set_opacity(0.35), bg, m["disc"], m["bubbles_back"])   # 兩側用放大、變淡的背景補滿
            self.play(FadeIn(m["stars"], scale=1.15), run_time=0.6)
            for name, turn in (("top", -0.5), ("bottom", 0.5)):
                w = m[name]
                home, h = w.get_center().copy(), w.get_height()
                w.set_height(0.05 * h).rotate(turn).move_to(home)
                self.add(w)
                self.play(w.animate.set_height(1.12 * h).rotate(-turn).move_to(home), run_time=0.45, rate_func=rush_from)
                self.play(w.animate.set_height(h).move_to(home), run_time=0.2)
            self.play(FadeIn(m["sparkles"]), run_time=0.3)
            for _ in range(2):                                    # 字抖兩下
                self.play(m["top"].animate.rotate(0.05), m["bottom"].animate.rotate(-0.05), run_time=0.25, rate_func=there_and_back)
            self.wait(1.2)

    render_video(Pop, (1920, 1080), 30, RENDERS, "ex212_pop")
    print("ex212_pop.mp4")
