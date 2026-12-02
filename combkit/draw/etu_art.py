"""
etu_art.py —— etudiant 五個子計畫的藝術桌布（kacart、delayart、hatcherart、landauart、rpsart）共用的基底：純色底、無光暈。

    EtuPlate                    沿用 OrbitPlate（paths(fr, name, items, polys, rings, dots, base, top)、field 等都在）；
                                底部標題改用使用者給的 BD Plakatbau（combkit.draw.plakat；只有英數字與空白，標題不可有標點），
                                右下角照舊是一行 sub_tex 公式
    tex(s, xy, color, size, opacity)   一行 Tex 放在畫面座標 xy
    fit(P, c, w, h, pad)        把點雲 P 等比例放進中心 c、寬 w、高 h 的 Frame（cycle_art.Frame）
    plakat_text(s, xy, color, height)  畫面上的英文大字（BD Plakatbau）

各計畫的 *_art.py 都 `from combkit.draw.etu_art import *`，再登記自己的調色盤（名稱加計畫前綴，避免撞名）。
需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
字型 BD Plakatbau（Büro Destruct）：非商業免費、要標示出處、不可再散布；字型檔不在 combkit 裡，找不到時自動退回微軟正黑體。
"""
import numpy as np

from combkit.draw.orbit_art import *  # noqa: F401,F403   （含 orbit_art 以前的調色盤與畫法）
from combkit.draw.orbit_art import OrbitPlate
from combkit.draw.cycle_art import Frame
from combkit.draw import plakat as PK

TITLE_H = 0.25        # 標題（含小寫的下伸部）高度，畫面單位
CAP_Y = -3.62
SUB_BOTTOM, SUB_TOP = -3.88, -3.26   # 右下角公式的上下界（畫面下緣是 −4；2026-11-16 起：高的公式不再碰到下緣）


def tex(s, xy, color, size=22, opacity=0.9):
    t = Tex(s, font_size=size).set_fill(color, opacity)
    return t.move_to([xy[0], xy[1], 0])


def fit(P, c, w, h, pad=0.08):
    P = np.asarray(P, float).reshape(-1, 2)
    lo, hi = P.min(0), P.max(0)
    mid, half = (lo + hi) / 2, np.maximum((hi - lo) / 2 * (1 + pad), 1e-6)
    s = min(w / (2 * half[0]), h / (2 * half[1]))
    hx, hy = w / (2 * s), h / (2 * s)
    return Frame(c, w, h, (mid[0] - hx, mid[0] + hx, mid[1] - hy, mid[1] + hy))


def plakat_text(s, xy, color, height=0.5, opacity=0.95):
    t = PK.plakat(s, height=height, color=color)
    t.set_fill(color, opacity)
    return t.move_to([xy[0], xy[1], 0])


class EtuPlate(OrbitPlate):
    """標題用 BD Plakatbau（左下），sub_tex 公式在右下。title 只能有英數字與空白。"""

    def caption(self):
        ink = self.P["ink"]
        PK.check_text(self.title)
        t = PK.plakat(self.title, height=TITLE_H, color=ink)
        t.set_fill(ink, 0.92)
        t.move_to([-FW / 2 + 0.5 + t.get_width() / 2, CAP_Y, 0])
        self.add(t)
        if self.sub_tex:
            s = Tex(self.sub_tex, font_size=30).set_fill(ink, 0.9)
            if s.get_height() > SUB_TOP - SUB_BOTTOM:               # 太高（分式、上下限）就縮小，免得碰到畫面下緣或作品區
                s.set_height(SUB_TOP - SUB_BOTTOM)
            y = max(CAP_Y, SUB_BOTTOM + s.get_height() / 2)         # 和標題同高置中；底部低於 SUB_BOTTOM 才往上移
            s.move_to([FW / 2 - 0.5 - s.get_width() / 2, y, 0])
            self.add(s)
