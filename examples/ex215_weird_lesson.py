"""
範例 215：怪核風格的教學短片（combkit.draw.weird_lesson ＋ combkit.galton_watson，1.236.0）。

「這個姓氏會不會絕跡？」約 27 秒、1280×720。背景、裝飾字、眼睛是怪核的畫法（低解析度、粗糙去背、可以糊）；
要讀的東西（公式、圖、字幕）放在白紙和 Windows 95 視窗上，黑字、不糊。
    1  草地：玩具例子 p = (1/4, 1/4, 1/2)，生成函數 f(s)
    2  棋盤虛空：蛛網圖，從 0 出發一步一步按 f，q_n = P(Z_n = 0) 爬向 1/2
    3  天上的樓梯：解 f(s) = s，最小的根 q = 1/2
畫面上的數字都由 galton_watson 算，先 assert 再畫。完整的 12 幕教學在 manim\\projects\\gw_weird。

在 examples/ 資料夾裡執行：
    python ex215_weird_lesson.py     → renders/ex215_weird_lesson.mp4
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE.parent))                             # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                     # 以「寫檔、不開視窗」初始化 manimlib

from fractions import Fraction as Fr  # noqa: E402

from manimlib import *  # noqa: E402,F401,F403

from combkit import galton_watson as GW  # noqa: E402
from combkit.draw.art_kit import render_video  # noqa: E402
from combkit.draw.weird_lesson import INK, PAPER, PBLUE, PPINK, PRED, PYELLOW, WeirdLesson, family_tree  # noqa: E402

RENDERS = HERE / "renders"
RENDERS.mkdir(exist_ok=True)

P = GW.TOY
Q = GW.fn0([float(x) for x in P], 12)
assert GW.mean(P) == Fr(5, 4) and GW.ext_prob_quadratic(P) == Fr(1, 2)
assert GW.fn0(P, 3)[1:] == [Fr(1, 4), Fr(11, 32), Fr(809, 2048)] and abs(Q[12] - 0.5) < 0.02
assert all(a < b < 0.5 for a, b in zip(Q, Q[1:]))                # 階梯一路往上，被交點 1/2 擋住


class Lesson(WeirdLesson):
    cache_dir = RENDERS / "_ex215_cache"

    def construct(self):
        # 1 玩具例子
        self.backdrop("meadow", [("eye", 3), dict(name="house", x=0.86, depth=0.4)], seed=5, cut=False)
        self.title("這個姓氏會不會絕跡？")
        self.deco("你是第幾代？", 0.78, 0.15, 50, PRED, deg=-3)
        self.say("每個人有 0、1、2 個兒子的機率是 ", "$\\tfrac14$", "、", "$\\tfrac14$", "、", "$\\tfrac12$", wait=0)
        par = [np.array([-1]), np.array([0, 0]), np.array([1, 1])]
        tree = family_tree(par, width=2.4, height=2.2).move_to(4.6 * RIGHT + 0.3 * DOWN)
        folk = [self.person(0.95, seed=3 * g + i).move_to(c) for g in range(3) for i, c in enumerate(tree.nodes[g])]
        plate = self.paper(Rectangle(width=3.4, height=3.5, stroke_width=0, fill_opacity=0).move_to(tree), pad=0.05)
        self.pop(plate)
        self.add(tree.edges[1], tree.edges[2], *folk)
        f = self.formula(r"f(s)=\tfrac14+\tfrac14 s+\tfrac12 s^2", 50).move_to(2.3 * LEFT + 1.2 * UP)
        self.pop(f)
        self.wait(2.5)
        m = self.formula(r"m=f'(1)=\tfrac54>1", 46, t2c={r"\tfrac54": PPINK}).move_to(2.3 * LEFT + 0.6 * DOWN)
        self.pop(m)
        self.say("把機率掛在 ", "$s^k$", " 上：這是生成函數。平均 ", "$\\tfrac54$", " 個兒子", wait=4.0)
        self.clear_stage(glitch=3)

        # 2 蛛網圖
        self.backdrop("void", [("mushroom", 2), ("eye", 2)], seed=8)
        self.deco("名單還沒有空", 0.80, 0.14, 44, PYELLOW, blur=1.3)
        ax = self.axes((0, 1, 0.25), (0, 1, 0.25), 4.2, 4.2)
        win = self.win95(size=(5.3, 5.0), title="cobweb.exe").move_to(3.2 * LEFT + 0.1 * DOWN)
        ax.move_to(win.inner)
        diag = Line(ax.c2p(0, 0), ax.c2p(1, 1)).set_stroke(INK, 2)
        curve = ax.get_graph(lambda s: float(GW.pgf([float(x) for x in P], s)), x_range=(0, 1, 0.01)).set_stroke(PPINK, 5)
        lab = VGroup(self.tex("y=f(s)", 30, PPINK).move_to(ax.c2p(0.33, 0.52)), self.tex("y=s", 30).move_to(ax.c2p(0.83, 0.66)))
        self.pop(win)
        self.add(ax, self.ticks(ax, (0, 0.5, 1), (0.5, 1)))
        self.play(ShowCreation(diag), ShowCreation(curve), run_time=1.0)
        self.add(lab)
        self.say("第 ", "$n$", " 代已經絕跡的機率 ", "$q_n$", "：從 0 出發，按 ", "$n$", " 次 ", "$f$", wait=0)
        rule = self.formula(r"q_{n+1}=f(q_n),\quad q_0=0", 40).move_to(3.6 * RIGHT + 2.2 * UP)
        self.pop(rule)
        rows = VGroup()
        for n in range(1, 9):
            a, b = Q[n - 1], Q[n]
            step = VGroup(Line(ax.c2p(a, a), ax.c2p(a, b)), Line(ax.c2p(a, b), ax.c2p(b, b))).set_stroke(PBLUE, 3.5)
            self.play(ShowCreation(step), run_time=0.45 if n > 3 else 0.9)
            if n <= 5:
                exact = GW.fn0(P, n)[n] if n <= 3 else None
                s = (rf"q_{n}=\tfrac{{{exact.numerator}}}{{{exact.denominator}}}\approx{b:.3f}" if exact is not None else rf"q_{n}\approx{b:.3f}")
                row = self.tex(s, 36)
                rows.add(row)
                rows.arrange(DOWN, buff=0.2, aligned_edge=LEFT).move_to(3.6 * RIGHT + 0.1 * DOWN)
                if n == 1:
                    sheet = self.paper(Rectangle(width=4.4, height=3.1, stroke_width=0, fill_opacity=0).move_to(3.6 * RIGHT + 0.1 * DOWN), pad=0.05)
                    self.add(sheet)
                self.add(row)
        star = self.tex(r"\star", 60, PRED).move_to(ax.c2p(0.5, 0.5))
        self.add(star)
        self.say("階梯被曲線和對角線的交點擋住，停在那裡", wait=3.5)
        self.clear_stage(glitch=3)

        # 3 答案
        self.backdrop("clouds", [("door_open", 1), ("eye", 2)], seed=3, stairs=True)
        e1 = self.formula(r"f(s)=s\ \Longleftrightarrow\ 2s^2-3s+1=0", 46).move_to(1.6 * UP)
        e2 = self.formula(r"(2s-1)(s-1)=0", 46).move_to(0.2 * UP)
        self.pop(e1)
        self.say("交點就是 ", "$f(s)=s$", " 的根", wait=2.2)
        self.pop(e2)
        ans = self.formula(r"q=\tfrac12", 76, color=PRED, fill=PYELLOW).move_to(1.6 * DOWN).rotate(-4 * DEGREES)
        self.pop(ans)
        self.say("滅絕機率是最小的根：一半的家族會絕跡", wait=3.0)
        self.flash_text("一半", 5)
        self.say("另一半永遠延續", wait=2.5)


render_video(Lesson, (1280, 720), 30, RENDERS, "ex215_weird_lesson")
print("ex215_weird_lesson.mp4")
