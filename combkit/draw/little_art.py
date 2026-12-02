"""
little_art.py —— 多項式的根與特徵值（littleart）的畫法：純色底、無光暈。

    count_png(cnt, stops, path, gamma, eq)   計數格 → 色階 PNG（chaos_art.density_png 的別名；空格是底色）
    LittlePlate                              沿用 ClassPlate；counts(fr, name, make, stops, gamma, eq)：make(W, H) 回傳 4K 大小的計數格
    ridge(xs, ys, base, fill, line, width)   山脊線：曲線下方填底色（遮住後面的線）再描邊
    PAL 新增 NEBULA、SABLE、BONE、POLLEN

數學在 combkit/little_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.class_art import *  # noqa: F401,F403   （含 class_art 以前的調色盤與畫法）
from combkit.draw.class_art import ClassPlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "NEBULA": _flat("#0A0C1C", "#ECEAF6", ["#ECEAF6", "#FFB86B", "#FF6E8A", "#7AD7F0", "#B79CFF", "#FFE18A", "#7CE0A8"], False),
    "SABLE":  _flat("#121212", "#F1ECE2", ["#F1ECE2", "#E9A23B", "#E05A47", "#4DB6AC", "#9C8ADE", "#F4D35E", "#88B04B"], False),
    "BONE":   _flat("#F2EFE8", "#22201E", ["#22201E", "#C2452D", "#2C6E91", "#D69A2D", "#3F7F4C", "#7D4E8C", "#5F7C8A"]),
    "POLLEN": _flat("#F7F1DE", "#2A2416", ["#2A2416", "#B5462E", "#2F6B8A", "#C99A1E", "#4E7F3A", "#8A4F7D", "#4F6E73"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def count_png(cnt, stops, path, gamma=1.0, eq=True, bands=0):
    return density_png(cnt, stops, path, bands=bands, gamma=gamma, eq=eq)


def ridge(xs, ys, base, fill, line, width=1.6, opacity=1.0):
    """xs、ys：場景座標的曲線；base：底線的 y。回傳 (填色的多邊形, 描邊)。"""
    P = np.c_[np.r_[xs[0], xs, xs[-1]], np.r_[base, ys, base]]
    poly_ = Polygon(*[np.array([x, y, 0.0]) for x, y in P]).set_fill(fill, 1).set_stroke(width=0)
    ln = VMobject().set_points_as_corners(np.c_[xs, ys, np.zeros(len(xs))]).set_stroke(line, width, opacity)
    return poly_, ln


class LittlePlate(ClassPlate):
    def counts(self, fr, name, make, stops, gamma=1.0, eq=True, bands=0):
        path = self.cache(f"{name}_{self.KEY}")
        if not path.exists():
            W, H = fr.pix()
            count_png(make(W, H), stops, path, gamma, eq, bands)
        self.add(self.image(path, fr.w, fr.h, fr.c))
