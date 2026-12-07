"""
範例 217：怪核模板的隨機擺放（combkit.draw.weird_fx，1.238.0）。

六個模板的物件——眼睛、蘑菇、花、人、椅子——數量、大小、位置、角度都由 seed 決定：

    Wf.tpl_watchers()                       預設 layout="random"、seed=1：同一個 seed 每次都是同一張
    Wf.tpl_watchers(seed=21)                換一個 seed 就是另一張（幾隻眼睛、多大、在哪裡、小屋在哪裡、路怎麼彎都不同）
    Wf.tpl_watchers(seed=None)              每次呼叫都不一樣；用到的 seed 在 k.meta["seed"]，傳回去就能重現
    Wf.tpl_watchers(n_eyes=5)               數量自己定；n_eyes=(2, 4) 是「2 到 4 隻裡隨機」
    Wf.tpl_watchers(layout="fixed")         原來手排的構圖（1.237.0 以前的樣子）
    Wf.compose("void", [("eye", (3, 8))])   混搭的個數也可以寫範圍
    Wf.scatter(rng, n, box, r, aspect)      共用的「隨機擺 n 個、盡量不重疊」
    self.eyes(seed=6)                       WeirdLesson：隨機擺幾隻會眨眼的眼睛（avoid=[(x, y, r)] 避開公式）

各模板會變的東西：
    watchers  眼睛 3–11 隻（大小、位置、角度、張開多少）、小屋的位置與大小、路
    corridor  星星頭的人 1–4 個（遠近、左右、高矮）
    mushroom  蘑菇 2–5 排（大小、離中線多遠、傘上 1–7 隻眼睛、遠處偶爾缺一朵）、門的大小、字的位置
    dream     雲裡的眼睛 4–10 隻、花 2–6 朵、小孩與門的位置和大小、彩虹、小路
    stairs    椅子 1–3 張（位置、遠近、轉向）、樓梯從哪邊起與往哪邊彎、字的位置
    pool      沒有物件：從哪裡看進去、拱多高、水多深、磁磚多大、字的位置

在 examples/ 資料夾裡執行：
    python ex217_weird_random.py          → renders/ex217_sheet.png（每列一個模板：最左是 layout="fixed"，右邊四張是 seed＝2、3、6、11）、
                                             ex217_lesson_eyes.png（WeirdLesson.eyes 的一格畫面，1280×720）
    python ex217_weird_random.py --still  不做 ex217_lesson_eyes.png（不需要 ManimGL 與 LaTeX）
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE.parent))                             # 讓 combkit 可以 import（已 pip install 就不需要）
STILL = "--still" in sys.argv
sys.argv = ["manimgl", "-w"]                                     # 以「寫檔、不開視窗」初始化 manimlib

import numpy as np  # noqa: E402
from PIL import Image  # noqa: E402

from combkit.draw import weird_fx as Wf  # noqa: E402

RENDERS = HERE / "renders"                                       # 不要叫 OUT：from manimlib import * 會蓋掉它
RENDERS.mkdir(exist_ok=True)

SEEDS = (2, 3, 6, 11)
SIZES = {"watchers": (720, 720), "corridor": (480, 720), "mushroom": (720, 720), "dream": (810, 540), "stairs": (720, 540), "pool": (600, 720)}
COUNTED = {"watchers": ("eye", "眼睛"), "corridor": ("figure", "人"), "mushroom": ("mush", "蘑菇"), "dream": ("flower", "花"), "stairs": ("chair", "椅子")}
CW, CH = 432, 440
sheet = Image.new("RGB", (5 * CW, 6 * CH), "#101010")
for row, (name, tpl) in enumerate(Wf.TEMPLATES.items()):
    ks = [tpl(size=SIZES[name], layout="fixed")] + [tpl(size=SIZES[name], seed=sd) for sd in SEEDS]
    assert np.array_equal(np.asarray(ks[1].flatten()), np.asarray(tpl(size=SIZES[name], seed=SEEDS[0]).flatten()))      # 同一個 seed：同一張
    assert len({np.asarray(k.flatten()).tobytes() for k in ks}) == 5                                                      # 五張都不一樣
    counts = []
    for col, k in enumerate(ks):
        im = Wf.degrade(k.flatten(), 0.7, 45)
        im.thumbnail((CW - 16, CH - 56), Image.LANCZOS)
        sheet.paste(im, (col * CW + (CW - im.width) // 2, row * CH + 8 + (CH - 56 - im.height) // 2))
        n = sum(nm.startswith(COUNTED[name][0]) for nm in k.names()) if name in COUNTED else None
        counts.append(n)
        tag = ("fixed" if col == 0 else f"seed={k.meta['seed']}") + ("" if n is None else f"   n={n}")
        lab = Wf.paint_text(f"{name}  {tag}", 22, "arial.ttf", "#FFFFFF")
        sheet.paste(lab, (col * CW + 10, row * CH + CH - 40), lab)
    print(f"{name:9s} " + ("沒有物件" if name not in COUNTED else f"{COUNTED[name][1]}：fixed {counts[0]}，seed {SEEDS} → {counts[1:]}"))
sheet.save(RENDERS / "ex217_sheet.png")
print("ex217_sheet.png")

k = Wf.tpl_watchers(size=(360, 360), seed=None)                  # 每次都不一樣；seed 記在 meta
assert np.array_equal(np.asarray(k.flatten()), np.asarray(Wf.tpl_watchers(size=(360, 360), seed=k.meta["seed"]).flatten()))
print(f"seed=None → 這次用的是 seed={k.meta['seed']}（傳回去可以重現）")

# ---- 怪核教學基底：隨機擺幾隻會眨眼的眼睛，避開中間的公式
if not STILL:
    from manimlib import *  # noqa: E402,F401,F403

    from combkit.draw.art_kit import render_png  # noqa: E402
    from combkit.draw.weird_lesson import WeirdLesson  # noqa: E402

    class EyesLesson(WeirdLesson):
        cache_dir = RENDERS / "_ex217_cache"

        def construct(self):
            self.backdrop("meadow", [("mushroom", (1, 3)), ("flower", (2, 5))], seed=8, cut=False)
            self.title("隨機擺放")
            es = self.eyes(seed=6, box=(0.04, 0.10, 0.96, 0.60), avoid=[(0.5, 0.42, 0.20)])
            assert 2 <= len(es) <= 6 and len(es.spots) == len(es)
            f = self.formula(r"q=f(q)", 54).move_to(0.6 * UP)
            self.add(f)
            self.say(f"這次有 {len(es)} 隻眼睛；換一個 seed 就不一樣", wait=0)

    render_png(EyesLesson, (1280, 720), RENDERS / "ex217_lesson_eyes.png")
    print("ex217_lesson_eyes.png")
