# 由 combkit/tools/sync_from_etudiant_art.py 從 art/delayart 的 codes/delay_art.py 複製；請改那份再同步。
"""
delay_art.py —— delayart（記憶的方程）的畫法：純色底、細線、無光暈。

    DelayPlate                沿用 combkit.draw.etu_art.EtuPlate（標題 BD Plakatbau、右下 sub_tex；paths、field、pil 都在）
        ridges(fr, name, curves, fill, line, w)   由上往下畫的山脊線（每條先用 fill 蓋掉後面的，再描線；Joy Division 的畫法）
        label(s, xy, color, size)                 = self.add(tex(...))
    dashes(fr, P, col, w, on, off)  把折線切成虛線段（長度用畫面單位量），回傳 paths 的 items
    clip_box(P, box)                折線在 box 外的部分切掉，回傳留下的各段
    ticks_x(fr, xs, y, h)、ticks_y(...)   刻度短線（items）
    PAL 新增 DLY_SLATE、DLY_INDIGO（深）、DLY_PAPER、DLY_FROST（淺）

數學在 delay_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import sys

import numpy as np

from pathlib import Path
sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))

from combkit.draw.etu_art import *  # noqa: E402,F401,F403
from combkit.draw.etu_art import EtuPlate, tex, fit, plakat_text  # noqa: E402,F401
from combkit.draw.cycle_art import Frame  # noqa: E402,F401
from combkit.draw.catalan_art import at, _flat  # noqa: E402,F401
from combkit.draw.ring_art import colorize  # noqa: E402,F401
from combkit.draw.orbit_art import fade_items  # noqa: E402,F401
from combkit.draw.billi_art import _rgb  # noqa: E402
from combkit.draw import art_kit as _ak  # noqa: E402

# 調色盤：c[0] 是和墨色同調的主線，c[1]… 是系列色。深色兩個沿用 milling_dde 第 D 章的曲線色（藍 #58C4DD、紅 #FC6255、綠 #83C167、金 #FFD166）
_NEW = {
    "DLY_SLATE":  _flat("#17191E", "#ECE8DF", ["#ECE8DF", "#58C4DD", "#FC6255", "#FFD166", "#83C167", "#B48EDB", "#5B6B7A"], False),
    "DLY_INDIGO": _flat("#121933", "#EEF0FA", ["#EEF0FA", "#F2B880", "#7FA7D6", "#E8505B", "#9FD9B4", "#F7E07E", "#C59BE8"], False),
    "DLY_PAPER":  _flat("#F2ECDF", "#2A2622", ["#2A2622", "#C2452D", "#2F6F8F", "#D89B2B", "#3E7D5A", "#7C4F8F", "#8A939E"]),
    "DLY_FROST":  _flat("#E8EEF0", "#1B2A3A", ["#1B2A3A", "#2F9E6B", "#E8505B", "#3B6FB6", "#E0A030", "#8E5BB5", "#5B6B7A"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def dashes(fr, P, col, w=1.0, on=0.08, off=0.06):
    """折線 P（資料座標）→ 虛線段 items；on/off 用畫面單位。"""
    P = np.asarray(P, float)
    Q = fr.to(P)
    s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(Q, axis=0).T))])
    out, a = [], 0.0
    while a < s[-1]:
        b = min(a + on, s[-1])
        u = np.linspace(a, b, 6)
        seg = np.c_[np.interp(u, s, P[:, 0]), np.interp(u, s, P[:, 1])]
        out.append((seg, col, w))
        a = b + off
    return out


def clip_box(P, box):
    """回傳 P 在 box = (x0, x1, y0, y1) 裡的連續段（各段至少 2 點）。"""
    P = np.asarray(P, float)
    x0, x1, y0, y1 = box
    ok = (P[:, 0] >= x0) & (P[:, 0] <= x1) & (P[:, 1] >= y0) & (P[:, 1] <= y1)
    segs, cur = [], []
    for p, o in zip(P, ok):
        if o:
            cur.append(p)
        elif cur:
            if len(cur) > 1:
                segs.append(np.array(cur))
            cur = []
    if len(cur) > 1:
        segs.append(np.array(cur))
    return segs


def ticks_x(xs, y, h, col, w=1.0):
    return [(np.array([[x, y - h], [x, y + h]]), col, w) for x in xs]


def ticks_y(ys, x, h, col, w=1.0):
    return [(np.array([[x - h, y], [x + h, y]]), col, w) for y in ys]


class DelayPlate(EtuPlate):
    def label(self, s, xy, color=None, size=20, opacity=0.9):
        self.add(tex(s, xy, color or self.P["ink"], size, opacity))

    def ridges(self, fr, name, curves, fill, w=1.4):
        """curves = [(點 (n, 2), 線色)]，由先到後畫：每條先把它下方（到畫框底）用 fill 填滿，再描線，所以後畫的蓋住先畫的。"""
        def draw(img, dr, to_px, ss):
            y_bot = fr.box[2]
            for P, col in curves:
                P = np.asarray(P, float)
                poly = np.r_[P, [[P[-1, 0], y_bot], [P[0, 0], y_bot]]]
                X, Y = to_px(poly[:, 0], poly[:, 1])
                dr.polygon(list(zip(X.tolist(), Y.tolist())), fill=_rgb(fill))
                X, Y = to_px(P[:, 0], P[:, 1])
                dr.line(list(zip(X.tolist(), Y.tolist())), fill=_rgb(col), width=max(1, int(round(w * ss))), joint="curve")
        self.pil(fr, name, draw)
