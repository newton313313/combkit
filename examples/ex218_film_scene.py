"""
範例 218：有旁白、音效、白雜訊與隨機背景的怪核教學短片
（combkit.draw.weird_film ＋ combkit.draw.weird_sound ＋ combkit.threshold_sde，1.239.0）。

「門檻上，誰是連續的？」約 45 秒、1280×720、每秒 6 格（低影格率是這類片子的風格）。
    1  一顆粒子被彈簧拉回原點，左邊踢得輕（σ＝1）、右邊踢得重（σ＝2）
    2  模擬六萬顆粒子：直方圖在原點斷開，右邊只有左邊的四分之一高
    3  為什麼：機率流 J＝0 → σ²π 連續 → π 跳 σ₁²/σ₂²＝1/4；左邊佔 2/3、右邊佔 1/3
每一段的背景都用 rand_backdrop() 抽：調色盤（原色＋WEIRD_PALS 八組）和構圖（六個怪核模板或隨機混搭）由 film_seed 決定，
改 Lesson.film_seed 就換一套。要讀的東西在白紙上、黑字，不受調色盤影響。畫面上的數字都由 threshold_sde 算，先 assert 再畫。

旁白用 edge-tts（要連網；字幕文字會送到微軟），每句念完才進下一句，所以影片長度由旁白決定。
離線時先設環境變數 WEIRD_VOICE=0：不合成旁白（長度用字數估），成品只有音效和白雜訊。
1.240.0：中文字幕下面有一行小字英文（Lesson.subs）；背景聲音裡隨機打兩個字的摩斯密碼（make_film 的 morse_words）。
完整的 12 幕教學在 manim\\projects\\amle_weird。

在 examples/ 資料夾裡執行：
    python ex218_film_scene.py     → renders/ex218_film_scene.mp4（有聲）、同名 .srt 與 .en.srt、ex218_film_scene_morse.txt；
                                     renders/ex218_picture.mp4 是沒有聲音的畫面，旁邊的 .cues.json 是旁白與音效的時刻表
"""
import math
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE.parent))                             # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                     # 以「寫檔、不開視窗」初始化 manimlib

import numpy as np  # noqa: E402
from manimlib import *  # noqa: E402,F401,F403

from combkit import threshold_sde as TS  # noqa: E402
from combkit.draw import weird_sound as WS  # noqa: E402
from combkit.draw.art_kit import render_video  # noqa: E402
from combkit.draw.weird_film import INK, PBLUE, PPINK, PRED, PYELLOW, VOICE_ON, FilmScene  # noqa: E402

RENDERS = HERE / "renders"
RENDERS.mkdir(exist_ok=True)

# ---------------------------------------------------------------- 數學（先驗算再畫）
A, LEFT_MASS, RIGHT_MASS = TS.two_sigma_ou(1.0, 2.0)             # π＝A e^{−x²}（x≤0）、(A/4) e^{−x²/4}（x>0）
assert abs(A - 4 / (3 * math.sqrt(math.pi))) < 1e-12 and abs(LEFT_MASS - 2 / 3) < 1e-12 and abs(RIGHT_MASS - 1 / 3) < 1e-12
XS = TS.simulate_ensemble(60000, 1600, r=(0.0,), B=((0.0, -1.0), (0.0, -1.0)), S=(1.0, 2.0), gamma=0.0, dt=0.005, x0=0.0, seed=1, floor=None)
EDGES = np.linspace(-3.0, 6.0, 46)
HIST = np.histogram(XS, EDGES, density=True)[0] * np.mean((XS >= -3) & (XS <= 6))
MIDS = (EDGES[:-1] + EDGES[1:]) / 2
assert abs(np.mean(XS <= 0) - 2 / 3) < 0.02                      # Euler 模擬的左邊質量 ≈ 2/3
XL, XR = np.linspace(-3, 0, 121), np.linspace(0, 6, 241)
PL, PR = A * np.exp(-XL ** 2), A / 4 * np.exp(-XR ** 2 / 4)
assert abs(PL[-1] / PR[0] - 4) < 1e-12                           # π 在門檻跳四倍；σ²π＝A 兩邊相等


class Lesson(FilmScene):
    cache_dir = RENDERS / "_ex218_cache"
    voice_dir = HERE / "voice_cache"
    film_seed = 218
    weird_lines = ("門檻在看你", "誰移動了門檻", "σ 從來不說謊", "平穩，但不平靜", "請勿跨越門檻")
    subs = {                                                     # 中文字幕（say 的各段接起來）→ 下面那行小字英文；長片用 load_subs(資料夾) 讀 json
        "一顆粒子被彈簧拉回原點，同時不斷被亂踢": "A particle is pulled back to the origin by a spring while being kicked at random",
        "原點左邊踢得輕，右邊踢得重兩倍": "Left of the origin the kicks are gentle; on the right they are twice as hard",
        "跑很久以後，它待在哪裡的機率最大？": "After a long time, where is it most likely to be?",
        "讓六萬顆粒子各走八個時間單位，畫直方圖": "Let 60000 particles run for 8 time units each, then draw the histogram",
        "直方圖在原點斷開：右邊忽然矮了一截": "The histogram breaks at the origin: the right side is suddenly lower",
        "右邊的高度剛好是左邊的四分之一": "The right side is exactly a quarter as high as the left",
        "平穩的時候沒有機率在流動：$J=0$": "At stationarity no probability flows: J = 0",
        "所以在門檻上連續的是 $\\sigma^2\\pi$，不是 $\\pi$": "So what is continuous at the threshold is σ²π, not π",
        "踢得重的那一邊，粒子待不久，密度就低": "Where the kicks are harder the particle does not stay long, so the density is low",
        "左邊佔三分之二，右邊佔三分之一": "The left holds two thirds, the right one third",
        "門檻記得每一邊踢得多重": "The threshold remembers how hard each side kicks",
    }

    def construct(self):
        # 1 模型
        self.rand_backdrop(cut=False)
        self.title("門檻上，誰是連續的？")
        f = self.formula(r"dX=-X\,dt+\sigma(X)\,dW", 54).move_to(1.5 * UP)
        self.pop(f)
        self.say("一顆粒子被彈簧拉回原點，同時不斷被亂踢")
        c = self.card(self.tex(r"\sigma=1\quad(x\le 0)", 44, PBLUE), self.tex(r"\sigma=2\quad(x>0)", 44, PPINK)).move_to(0.9 * DOWN)
        self.pop(c)
        self.say("原點左邊踢得輕，右邊踢得重兩倍", speak="原點左邊踢得輕，右邊踢得重兩倍")
        self.say("跑很久以後，它待在哪裡的機率最大？")
        self.clear_stage(glitch=3)

        # 2 模擬
        self.rand_backdrop()
        ax = self.axes((-3, 6, 1), (0, 0.8, 0.2), width=8.6, height=4.2).move_to(0.9 * LEFT + 0.25 * UP)
        sheet = self.paper(SurroundingRectangle(ax, buff=0.45, stroke_width=0), pad=0.0)
        self.pop(sheet)
        self.add(ax, self.ticks(ax, range(-2, 7, 2), (0.2, 0.4, 0.6)))
        self.sfx("reel")
        h = self.hist(ax, MIDS, HIST, PBLUE)
        self.play(FadeIn(h), run_time=1.5)
        self.say("讓六萬顆粒子各走八個時間單位，畫直方圖")
        gate = self.vline(ax, 0.0)
        self.add(gate)
        self.sfx("ding")
        self.say("直方圖在原點斷開：右邊忽然矮了一截")
        cl, cr = self.curve(ax, XL, PL, INK, 4), self.curve(ax, XR, PR, PRED, 4)
        self.play(ShowCreation(cl), ShowCreation(cr), run_time=1.5)
        jump = self.formula(r"\frac{\pi(0^+)}{\pi(0^-)}=\frac14", 44, color=PRED, fill=PYELLOW).move_to(4.9 * RIGHT + 1.3 * UP)
        self.pop(jump)
        self.say("右邊的高度剛好是左邊的四分之一")
        self.clear_stage(glitch=3)

        # 3 為什麼
        self.rand_backdrop()
        steps = self.card(self.tex(r"J=\mu\pi-\tfrac12(\sigma^2\pi)'=0", 44),
                          self.line("所以 ", "$\\sigma^2\\pi$", " 在門檻連續", size=32, color=PRED),
                          self.tex(r"\Longrightarrow\ \frac{\pi(0^+)}{\pi(0^-)}=\frac{\sigma_1^2}{\sigma_2^2}=\frac14", 44),
                          title="為什麼是四分之一").move_to(2.6 * LEFT + 0.2 * UP)
        self.reveal(steps, [dict(parts=("平穩的時候沒有機率在流動：", "$J=0$"), speak="平穩的時候沒有機率在流動，J 等於零"),
                            dict(parts=("所以在門檻上連續的是 ", "$\\sigma^2\\pi$", "，不是 ", "$\\pi$"), speak="所以在門檻上連續的是 sigma 平方乘 pi，不是 pi"),
                            dict(parts=("踢得重的那一邊，粒子待不久，密度就低",))])
        m = self.card(self.tex(rf"P(X\le 0)={LEFT_MASS:.4f}=\tfrac23", 40, PBLUE), self.tex(rf"P(X>0)={RIGHT_MASS:.4f}=\tfrac13", 40, PPINK)).move_to(3.9 * RIGHT + 0.2 * DOWN)
        self.pop(m)
        self.sfx("ding")
        self.say("左邊佔三分之二，右邊佔三分之一")
        self.flash_text("σ²π", 5)
        self.say("門檻記得每一邊踢得多重")


SCENE = "ex218_picture"
render_video(Lesson, (1280, 720), 6, RENDERS, SCENE)
r = WS.make_film([RENDERS / f"{SCENE}.mp4"], RENDERS / "ex218_film_scene.mp4", None, None, None, Lesson.voice_dir, names=["門檻上，誰是連續的？"], weird=0.6, pitch=0.94,
                 morse_words=("sigma", "pi"), morse_seed=218, morse_gap=(6.0, 12.0))      # 背景隨機打摩斯密碼（長片用預設的間隔 45–110 秒）
print(f"ex218_film_scene.mp4  {r['seconds']:.1f} 秒，旁白 {r['voices']} 句{'' if VOICE_ON else '（WEIRD_VOICE=0：沒有合成旁白）'}，音效 {r['sfx']} 個，"
      f"摩斯密碼 {len(r['morse'])} 則（時刻在 ex218_film_scene_morse.txt）")
