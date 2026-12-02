"""
範例 190：古早教學錄影帶／字幕機幻燈片風格（combkit/draw/retro_slide.py），任何調色盤都能套。

在 examples\\ 資料夾裡執行（720p）：
    manimgl ex190_retro_slide.py RetroCountdown -w        片頭：紅色透視格線、格線紅日、倒數數字飛過來（RETRO_GRID）
    manimgl ex190_retro_slide.py CongruentSlide -w        打字機問句＋四個三角形（CONGRUENT_SLIDE）
    manimgl ex190_retro_slide.py CircumcircleSlide -w     三角形、中垂線、外接圓，字疊在圖上（CIRCUMCIRCLE）
    manimgl ex190_retro_slide.py CongruentSlide_DONT_PANIC -s   同一張幻燈片換別的調色盤（類別名稱 = 幻燈片_調色盤）
渲染完再加錄影帶質感（模糊、色滲、雜訊、暗角）：
    python -m combkit.draw.retro_slide post renders\\CongruentSlide.mp4
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403
import numpy as np  # noqa: E402

from combkit.draw.retro_slide import (RetroSlide, perspective_grid, grid_sun, depth_numerals,  # noqa: E402
                                      glow, cg_text)


class RetroCountdown(RetroSlide, Scene):
    PAL = "RETRO_GRID"

    def construct(self):
        st = self.st
        t = ValueTracker(0)
        sun = grid_sun(st)
        floor = always_redraw(lambda: perspective_grid(st, offset=t.get_value()))
        nums = always_redraw(lambda: depth_numerals(st, offset=t.get_value() * 0.6))
        self.add(sun, floor)
        self.play(FadeIn(sun), run_time=1)
        self.add(nums)
        self.play(t.animate.set_value(13), run_time=9, rate_func=linear)
        title = cg_text("GEOMETRY  UNIT 4", st, size=40).center().shift(DOWN * 1.5)
        self.remove(nums)
        self.add(glow(title, st["text"], 8, 3, 0.08))
        self.wait(1.5)


class CongruentSlide(RetroSlide, Scene):
    PAL = "CONGRUENT_SLIDE"
    STILL = False                         # True：不打字，直接擺好（換調色盤做靜態圖用）

    def construct(self):
        st = self.st
        q = self.cg_text("Which corresponding parts\nmust be congruent").to_corner(UL, buff=0.6)
        q2 = self.cg_text("in order to determine\ncongruent triangles?").to_corner(DL, buff=0.6)
        tris = VGroup(*[RegularPolygon(3).set_height(1.55) for _ in range(4)]).arrange(RIGHT, buff=0.18)
        tris.set_stroke(st["line"], 3).move_to(UP * 0.05)
        tris[0].set_fill(st["fill"], 1).set_stroke(st["fill"], 3)
        if self.STILL:
            self.add(tris, *[glow(t, st["text"], 6, 3, 0.07) for t in (q, q2)])
            return
        self.type_in(q)
        self.play(ShowCreation(tris[1:], lag_ratio=0.4), run_time=1.5)
        self.play(FadeIn(tris[0]), run_time=0.3)
        self.type_in(q2)
        for k in range(1, 4):                       # 一個一個亮起來（硬切，不淡入）
            self.wait(0.6)
            tris[k].set_fill(st["fill"], 1).set_stroke(st["fill"], 3)
        self.wait(1.5)


class CircumcircleSlide(RetroSlide, Scene):
    PAL = "CIRCUMCIRCLE"

    def construct(self):
        st = self.st
        A, B, C = np.array([-4.9, 3.3, 0]), np.array([-2.7, -2.0, 0]), np.array([5.6, -3.3, 0])
        tri = Polygon(A, B, C).set_fill(st["dim"], 0.55).set_stroke(st["line"], 3)
        self.play(ShowCreation(tri), run_time=1.5)
        self.add(tri.copy().set_stroke(width=0))
        txt = self.cg_text("The circumcenter\nof any triangle\nis also the center\nof the circumcircle", size=40)
        txt.move_to(ORIGIN).shift(LEFT * 0.4)
        txt = self.type_in(txt, cps=16)                     # 回傳的是（光暈, 字），淡出要整組
        # 外心：兩條中垂線的交點
        a, b = B - A, C - A
        d = 2 * (a[0] * b[1] - a[1] * b[0])
        O = A + np.array([(b[1] * (a @ a) - a[1] * (b @ b)) / d, (a[0] * (b @ b) - b[0] * (a @ a)) / d, 0])
        R = np.linalg.norm(O - A)
        dot = Dot(O, radius=0.07).set_fill(st["text"])
        circ = Circle(radius=R).move_to(O).set_stroke(st["accent"], 3)
        self.play(FadeOut(txt), run_time=0.4)
        bis = VGroup(*[DashedLine(O, (P + Q) / 2, dash_length=0.15).set_stroke(st["line"], 2) for P, Q in ((A, B), (B, C), (C, A))])
        self.play(ShowCreation(bis), FadeIn(dot), run_time=1.2)
        self.play(self.camera.frame.animate.set_height(2.25 * R + 0.6).move_to(O), ShowCreation(circ), run_time=2)
        self.wait(1.5)


# 同一張幻燈片換調色盤：CongruentSlide_<PAL>（STILL，用 -s 出一張圖）
for _p in ("DONT_PANIC", "MIR_ORBITAL", "GLOW_FLOCK", "STAR_BUNNY", "DUSK_HIGHWAY", "RETRO_GRID", "NOCTURNE", "EMBER"):
    globals()[f"CongruentSlide_{_p}"] = type(f"CongruentSlide_{_p}", (CongruentSlide,), {"PAL": _p, "STILL": True})
