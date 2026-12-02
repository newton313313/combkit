"""
back_art.py —— backroomart（後室桌布）的畫法：畫面上除了底色漸層，全部是字。

    BackPlate        沿用 combkit.draw.font_art.FontPlate（源樣明體、源起明體、Fira Math 的 glyph、hz、ftex）；
                     底色改回 art_kit 的徑向漸層（background()），標題列改成「Level N · 名稱」＋英文副標，
                     右上角 BACKROOMS · LEVEL · CLASS，右下角設定與字型出處
    stamp(ch, x, y, size, color, opacity, **font)   一個字放在畫面座標（em 方框中心）
    dim_caption(x, y)                               標題區（左下）與出處（右下）附近的字要淡一點，回傳透明度倍數
    PAL 新增 BR_LOBBY、BR_CONCRETE、BR_ASPHALT、BR_DEEP（深）、BR_PLAN、BR_POOL（淺）

程序生成在 back_forms.py。需要 manimlib 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]；stills.py 已處理）。
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
from combkit.draw.font_art import *            # noqa: E402,F401,F403
from combkit.draw.font_art import FontPlate, CREDIT   # noqa: E402,F401
from combkit.draw import art_kit as _ak        # noqa: E402
from combkit.draw.art_kit import background    # noqa: E402

try:                                            # 計畫裡用本地的 back_forms，combkit 裡用 combkit.back_forms
    import back_forms as _BF
except ImportError:
    from combkit import back_forms as _BF
_NEW = {k: dict(v, bg=tuple(v["bg"])) for k, v in _BF.BR_PAL.items()}
_clash = set(_NEW) & set(_ak.PAL)
assert not _clash or all(_ak.PAL[k] == _NEW[k] for k in _clash), _clash
_ak.PAL.update(_NEW)

SOURCE = "設定：Backrooms Wiki 中文站（CC BY-SA）· 字型：GenYo / GenKi Serif、Fira Math（SIL OFL）"


def stamp(ch, x, y, size, color, opacity=1.0, **font):
    return glyph(ch, size, color=color, opacity=opacity, **font).shift([x, y, 0])


def stamp_rot(ch, x, y, size, angle, color, opacity=1.0, **font):
    """同 stamp，但字繞自己的 em 方框中心轉 angle（弧度）。"""
    return glyph(ch, size, color=color, opacity=opacity, **font).rotate(angle, about_point=ORIGIN).shift([x, y, 0])


def dim_caption(x, y):
    """左下標題區、右下出處區的字淡化（0.2–1）。"""
    if x < -1.6 and y < -2.55:
        return 0.2
    if x > 1.2 and y < -3.3:
        return 0.25
    if x > 2.4 and y > 3.35:                          # 右上角的標籤
        return 0.3
    return 1.0


class BackPlate(FontPlate):
    level, klass = "0", "1"
    bg_center, bg_spread = (0.5, 0.45), 1.0

    def construct(self):
        self.h = {}
        self.add(background(self.pal, self.bg_center, self.bg_spread, grain=0.004, seed=self.plate))
        self.art()
        self.caption()

    def caption(self):
        ink = self.P["ink"]
        zh = hz(self.title_zh, 34, series="Ki", w="B", color=ink, opacity=0.95)
        en = hz(self.title_en, 17, w="L", color=ink, opacity=0.72)
        block = VGroup(zh, en).arrange(DOWN, buff=0.14, aligned_edge=LEFT)
        rule = Text("─" * 40, font="GenYoMin2 TW", font_size=12).set_fill(self.C(1), 0.8)
        rule.set_width(zh.get_width(), stretch=True).next_to(zh, UP, buff=0.12, aligned_edge=LEFT)
        self.add(VGroup(rule, block).to_corner(DL, buff=0.45))
        self.add(hz(SOURCE, 11, w="L", color=ink, opacity=0.5).to_corner(DR, buff=0.32))
        self.add(hz(f"BACKROOMS  ·  LEVEL {self.level}  ·  CLASS {self.klass}", 13, w="L", color=ink, opacity=0.55)
                 .to_corner(UR, buff=0.38))
