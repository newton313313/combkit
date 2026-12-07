"""
範例 213：怪核（weirdcore）模板（combkit.draw.weird_fx，1.235.0）。全部是程式畫的，沒有用照片。
六個模板各出一張圖；再用其中一個做 ManimGL 短片：每個物件是獨立的 ImageMobject，眼睛一隻一隻睜開、飄、眨眼。

    watchers  藍天、草地、彎路、粉紅色小屋，天上飄著大眼睛
    corridor  開窗的水泥走廊、地上長草，站著披黑斗篷的星星頭
    mushroom  黑底、棋盤地板通到一扇紅門，兩排長眼睛的紅蘑菇，紅色重影字
    dream     粉紫色天空、彩虹、電視頭的小孩、飄著的紅門、眼睛花
    stairs    天上的木椅、通到天上的樓梯、一行紅字、很重的雜訊
    pool      粉紅磁磚的拱形水道，底下是水，打字機似的兩行字

混搭與美術風格：
    ex213_style.png   同一個物件「乾淨」和「粗糙去背」的對照、低解析度背景的對照、小畫家的字、隨手畫的記號
    ex213_mix.png     mix(seed) 隨機混搭九張（場景 × 物件 × 字），每張套一種髒法（apply_look）
    ex213_custom.png  自己指定配方的 compose：黃昏的棋盤地上三扇門、一張椅子、天上四隻眼睛、兩行字
    ex213_rough.png   現成的模板 tpl_dream 用 roughen 套上同一套風格

在 examples/ 資料夾裡執行：
    python ex213_weird.py          → renders/ex213_<模板>.png（六張）、ex213_sheet.png、上面四張、ex213_watch.mp4（1920×1080，約 9 秒）
    python ex213_weird.py --still  只出圖，不做短片
換字：Wf.tpl_mushroom(lines=(...))、Wf.tpl_stairs(text="...")；其他模板用 text="..." 加一行字。換大小：size=(寬, 高)。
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

from combkit.draw import weird_fx as Wf  # noqa: E402

RENDERS = HERE / "renders"                                       # 不要叫 OUT：from manimlib import * 會蓋掉它
RENDERS.mkdir(exist_ok=True)

# ---- 六張圖（flatten 之後再 degrade：縮小、JPEG 壓一次、放大，才有那種舊圖的髒）
made = {}
for name, tpl in Wf.TEMPLATES.items():
    k = tpl(layout="fixed")                                    # 原來手排的構圖；隨機擺放見 ex217
    assert "grain" in k.names() and len(k.names()) >= 3
    made[name] = Wf.degrade(k.flatten(), 0.6, 40)
    assert made[name].size == k.size
    made[name].save(RENDERS / f"ex213_{name}.png")
    print(f"ex213_{name}.png  {k.size}  {len(k.names())} 層")
sheet = Image.new("RGB", (2160, 1440), "#101010")
for i, name in enumerate(Wf.TEMPLATES):
    im = made[name].copy()
    im.thumbnail((700, 700), Image.LANCZOS)
    sheet.paste(im, (720 * (i % 3) + (720 - im.width) // 2, 720 * (i // 3) + (720 - im.height) // 2))
sheet.save(RENDERS / "ex213_sheet.png")
print("ex213_sheet.png")

# ---- 美術風格的對照表
st = Image.new("RGB", (2160, 1200), "#C8C8C8")
bg0, _ = Wf.SCENES["meadow"]((720, 540), 1)
st.paste(bg0.convert("RGB"), (0, 0))
st.paste(Wf.lowres(bg0, 0.3).convert("RGB"), (720, 0))
st.paste(Wf.lowres(bg0, 0.12, "pixel", colors=16).convert("RGB"), (1440, 0))
for i, (cap, im) in enumerate((("乾淨", Wf.mushroom(300, seed=2)), ("白邊", Wf.rough_cutout(Wf.mushroom(300, seed=2), 1, 7, "#FFFFFF", 0.7)),
                               ("咬掉＋切角", Wf.rough_cutout(Wf.mushroom(300, seed=2), 2, 7, None, 1.0, chop=1)),
                               ("比背景還粗", Wf.rough_cutout(Wf.mushroom(300, seed=2), 3, 5, "#BFD8F0", 0.6, pixel=0.3)))):
    st.paste(im, (40 + 330 * i, 560), im)
    lab = Wf.paint_text(cap, 34, color="#000000")
    st.paste(lab, (60 + 330 * i, 1010), lab)
for i, (txt, kw) in enumerate((("你記得這裡嗎？", dict(color="#FF0000")), ("歡迎回家", dict(color="#0000FF", sx=1.8)), ("此頁面已不存在", dict(color="#000000", box="#FFFFFF")),
                               ("do you remember?", dict(color="#FFFF00", sy=1.8, font_name="times.ttf")), ("不要回頭", dict(color="#FF00FF", font_name="kaiu.ttf", sx=0.7, sy=1.5)))):
    im = Wf.paint_text(txt, 56, **kw)
    st.paste(im, (1380, 570 + 96 * i), im)
for i, kind in enumerate(("circle", "arrow", "cross", "line")):
    im = Wf.scribble(150, kind, seed=i)
    st.paste(im, (1380 + 180 * i, 1040), im)
st.save(RENDERS / "ex213_style.png")
print("ex213_style.png")

# ---- 混搭：隨機九張、自己指定一張、把現成的模板弄粗
mixs = Image.new("RGB", (2160, 1620), "#101010")
for i in range(9):
    k = Wf.mix(i, (1200, 900))
    im = Wf.apply_look(k.flatten(), Wf.LOOKS[1 + i % 5], i).resize((700, 525), Image.LANCZOS)
    mixs.paste(im, (720 * (i % 3) + 10, 540 * (i // 3) + 8))
    print("mix", i, k.meta["recipe"]["scene"], k.meta["recipe"]["props"], Wf.LOOKS[1 + i % 5])
mixs.save(RENDERS / "ex213_mix.png")
k = Wf.compose("dusk", [dict(name="door", n=3), dict(name="chair", where="stand", depth=0.1, x=0.75), ("eye", 4)],
               text=["你確定你來過嗎", "門沒有鎖喔 :)"], size=(1440, 1080), seed=7, marks=1)
assert {"door0", "door1", "door2", "chair0", "eye3", "text1", "mark0", "grain"} <= set(k.names())
Wf.apply_look(k.flatten(), "jpeg").save(RENDERS / "ex213_custom.png")
Wf.apply_look(Wf.roughen(Wf.tpl_dream(layout="fixed"), seed=1).flatten(), "photo").save(RENDERS / "ex213_rough.png")
print("ex213_mix.png  ex213_custom.png  ex213_rough.png")

# ---- ManimGL：眼睛一隻一隻睜開，慢慢飄，一起眨一次眼，最後出一行字
if not STILL:
    from manimlib import *  # noqa: E402,F401,F403

    from combkit.draw.art_kit import render_video  # noqa: E402

    class Watch(Scene):
        def construct(self):
            k = Wf.tpl_watchers(size=(1920, 1080), text="你今天有交作業嗎", layout="fixed")
            bg, m = k.mobs(height=FRAME_HEIGHT, folder=RENDERS, prefix="_ex213_")
            eyes = [m[n] for n in k.names() if n.startswith("eye")]
            assert len(eyes) == 7 and "text" in m
            self.add(bg, m["path"], m["house"], m["grain"])
            self.wait(0.8)
            for e in eyes:                                        # 睜開：先壓扁成一條線，再拉回原來的高度
                e.stretch(0.03, 1)
                self.add(e, m["grain"])
                self.play(e.animate.stretch(1 / 0.03, 1), run_time=0.28, rate_func=rush_from)
            home = [e.get_center().copy() for e in eyes]
            t = ValueTracker(0)

            def bob(h, i):                                        # 更新函數只能有一個參數（多一個會被當成 dt），所以用閉包帶 h、i
                return lambda mob: mob.move_to(h + 0.12 * np.sin(1.6 * t.get_value() + 1.3 * i) * UP)

            for i, (e, h) in enumerate(zip(eyes, home)):          # 慢慢上下飄，每隻的相位不同
                e.add_updater(bob(h, i))
            self.play(t.animate.set_value(2.5), run_time=2.5, rate_func=linear)
            self.play(*[e.animate.stretch(0.06, 1) for e in eyes], run_time=0.12)                # 一起眨眼
            self.play(*[e.animate.stretch(1 / 0.06, 1) for e in eyes], run_time=0.16)
            self.add(m["text"], m["grain"])
            self.play(FadeIn(m["text"]), t.animate.set_value(4.0), run_time=1.5, rate_func=linear)
            self.play(t.animate.set_value(6.0), run_time=2.0, rate_func=linear)

    render_video(Watch, (1920, 1080), 30, RENDERS, "ex213_watch")
    print("ex213_watch.mp4")
