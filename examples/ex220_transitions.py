"""
範例 220：100 種轉場（combkit.draw.transitions，1.243.0）。

一百張投影片依序用 #1 到 #100 的轉場串起來；畫面最下面一直顯示「現在播的是哪一種」。
每張投影片有文字（每個字是一片碎片）、幾何圖形和長條圖，讓碎裂、扭曲類的轉場有東西可以動。
播放時刻記在 renders/ex220_times.json，tools/transition_sheet.py 用它抽圖做 TRANSITIONS.png（總覽圖）。

在 examples/ 資料夾裡執行：
    manimgl ex220_transitions.py TransitionGallery -w -m          （720p，約 3 分鐘）
    manimgl ex220_transitions.py TransitionSampler -w -m          （只播 10 種，每類一種）
自己的場景裡：
    from combkit.draw.transitions import play_transition, TransitionMixin
    play_transition(self, old_page, new_page, "iris_star")
"""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F403

from combkit.draw.transitions import ACCENTS, TRANSITIONS, find, play_transition  # noqa: E402

FONT = "Microsoft JhengHei"
PALS = [ACCENTS, ["#F94144", "#F8961E", "#F9C74F", "#90BE6D", "#577590"],
        ["#E63946", "#F1FAEE", "#A8DADC", "#457B9D", "#FFB703"], ["#FF006E", "#FB5607", "#FFBE0B", "#3A86FF", "#8338EC"]]
HERE = Path(__file__).resolve().parent


def slide(k):
    """第 k 張投影片（k 從 1 開始）：編號、名稱、類別、幾個圖形、一組長條。"""
    num, key, zh, fam, _, rt = find(k)
    pal = PALS[(k - 1) // 10 % len(PALS)]
    c1, c2, c3 = pal[k % 5], pal[(k + 2) % 5], pal[(k + 4) % 5]
    big = Text(f"{num:03d}", font=FONT, font_size=150, weight=BOLD).set_color(c1)
    name = Text(zh, font=FONT, font_size=64).set_color(WHITE)
    sub = Text(f"{fam} · {key}", font=FONT, font_size=30).set_color(GREY_B)
    words = VGroup(name, sub).arrange(DOWN, aligned_edge=LEFT, buff=0.25)
    head = VGroup(big, words).arrange(RIGHT, buff=0.6).to_edge(UP, buff=0.9)
    shapes = VGroup(Circle(radius=0.45), Square(0.85), RegularPolygon(3).scale(0.55), RegularPolygon(6).scale(0.5),
                    Circle(radius=0.3), RegularPolygon(5).scale(0.5))
    for i, s in enumerate(shapes):
        s.set_fill(pal[(k + i) % 5], 0.9 if i % 2 == 0 else 0).set_stroke(pal[(k + i + 1) % 5], 5)
    shapes.arrange(RIGHT, buff=0.45)
    hs = [0.4 + 1.4 * (0.5 + 0.5 * math.sin(1.7 * k + 1.3 * j)) for j in range(7)]
    bars = VGroup(*[Rectangle(width=0.32, height=h).set_fill(c2 if j % 2 else c3, 1).set_stroke(width=0)
                    for j, h in enumerate(hs)]).arrange(RIGHT, buff=0.12, aligned_edge=DOWN)
    body = VGroup(shapes, bars).arrange(RIGHT, buff=1.0).next_to(head, DOWN, buff=0.9)
    rule = Line(LEFT * 6.2, RIGHT * 6.2).set_stroke(c1, 3).next_to(head, DOWN, buff=0.35)
    return VGroup(head, rule, body).move_to(UP * 0.35)


def caption(k):
    num, key, zh, fam, _, rt = find(k)
    t = Text(f"#{num:03d}  {zh}  （{fam}，{key}，{rt} 秒）", font=FONT, font_size=26).set_color(WHITE)
    box = BackgroundRectangle(t, fill_opacity=0.75, buff=0.15)
    g = VGroup(box, t).to_edge(DOWN, buff=0.25)
    g.fix_in_frame()
    g.set_z_index(1000)
    return g


class TransitionGallery(Scene):
    nums = list(range(1, 101))
    hold = 0.45

    def construct(self):
        times = []
        cur = slide(self.nums[0])
        self.add(cur)
        self.wait(0.6)
        cap = None
        for idx, k in enumerate(self.nums):
            nxt = slide(self.nums[idx + 1] if idx + 1 < len(self.nums) else 1)
            new_cap = caption(k)
            if cap is not None:
                self.remove(cap)
            cap = new_cap
            self.add(cap)
            t0 = self.time
            play_transition(self, cur, nxt, k, seed=k)
            times.append({"num": k, "key": find(k)[1], "zh": find(k)[2], "start": t0, "end": self.time,
                          "frame_h": float(self.frame.get_height()), "n_mobjects": len(self.mobjects)})
            cur = nxt
            self.wait(self.hold)
        self.remove(cap)
        self.wait(0.4)
        out = HERE / "renders"
        out.mkdir(exist_ok=True)
        (out / f"ex220_times_{type(self).__name__}.json").write_text(json.dumps(times, ensure_ascii=False, indent=1),
                                                                      encoding="utf-8")


class TransitionSampler(TransitionGallery):
    nums = [1, 16, 24, 38, 47, 53, 65, 71, 82, 97]
    hold = 0.6


if __name__ == "__main__":
    print(len(TRANSITIONS))
