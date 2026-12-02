"""
root_art.py —— 根系與 Weyl 群（rootart）的畫法：純色底、無光暈。

    hasse_layout(levels, edges, sweeps)   分層圖的版面：每層依鄰居的平均位置排序（重心法）以減少交叉
    RootPlate                             沿用 PrimePlate；新增 young（Young 圖）、glyph（小 Young 表）
    PAL 新增 SAPPHIRE、ONYX、TOPAZ、PEARL

數學在 combkit/root_forms.py。需要 from combkit.draw.art_kit 的環境（import 之前把 sys.argv 設成 ["manimgl", "-w"]）。
"""
import numpy as np

from combkit.draw.prime_art import *  # noqa: F401,F403   （含 prime_art 以前的調色盤與畫法）
from combkit.draw.prime_art import PrimePlate
from combkit.draw.ring_art import _flat
from combkit.draw import art_kit as _ak

_NEW = {
    "SAPPHIRE": _flat("#0B1330", "#E8ECF8", ["#E8ECF8", "#F5B841", "#4FB0C6", "#F07167", "#9ED36A", "#B79CED", "#FFD6A5"], False),
    "ONYX":     _flat("#121212", "#EDEAE4", ["#EDEAE4", "#E76F51", "#2A9D8F", "#E9C46A", "#8AB17D", "#9381FF", "#F4A261"], False),
    "TOPAZ":    _flat("#FBF5E9", "#26231F", ["#26231F", "#C1440E", "#1D6A96", "#E3A008", "#3F7D20", "#7B3F8C", "#D96C3F"]),
    "PEARL":    _flat("#F2F1EE", "#1E2230", ["#1E2230", "#B83B5E", "#2B6CB0", "#F08A24", "#2F855A", "#6B46C1", "#C05621"]),
}
assert not set(_NEW) & set(_ak.PAL), set(_NEW) & set(_ak.PAL)
_ak.PAL.update(_NEW)


def hasse_layout(levels, edges, sweeps=8):
    """levels：每個節點的層號；edges：(i, j)。回傳每個節點在層內的位置（0…k−1，置中後的座標）。"""
    levels = np.asarray(levels)
    n = len(levels)
    nb = [[] for _ in range(n)]
    for i, j in edges:
        nb[i].append(j)
        nb[j].append(i)
    order = {L: [i for i in range(n) if levels[i] == L] for L in sorted(set(levels.tolist()))}
    pos = np.zeros(n)
    for L, ids in order.items():
        for k, i in enumerate(ids):
            pos[i] = k - (len(ids) - 1) / 2
    Ls = sorted(order)
    for s in range(sweeps):
        seq = Ls[1:] if s % 2 == 0 else Ls[-2::-1]
        for L in seq:
            ref = L - 1 if s % 2 == 0 else L + 1
            ids = order[L]
            key = []
            for i in ids:
                q = [pos[j] for j in nb[i] if levels[j] == ref]
                key.append(np.mean(q) if q else pos[i])
            ids = [i for _, i in sorted(zip(key, ids))]
            order[L] = ids
            for k, i in enumerate(ids):
                pos[i] = k - (len(ids) - 1) / 2
    return pos


class RootPlate(PrimePlate):
    def young(self, rows, c, box, cols, gap=0.1):
        """rows：每列的格數（由上往下）；c：左上角；cols(r, k) 給顏色。"""
        for r, L in enumerate(rows):
            for k in range(L):
                self.add(Square(side_length=box * (1 - gap)).set_fill(cols(r, k), 1).set_stroke(width=0)
                         .move_to([c[0] + (k + 0.5) * box, c[1] - (r + 0.5) * box, 0]))

    def glyph(self, T, c, box, fill, ink, size=10):
        """小 Young 表 T（tuple of rows），中心在 c。"""
        w = max(len(r) for r in T) * box
        h = len(T) * box
        x0, y0 = c[0] - w / 2, c[1] + h / 2
        for r, row in enumerate(T):
            for k, v in enumerate(row):
                p = (x0 + (k + 0.5) * box, y0 - (r + 0.5) * box)
                self.add(Square(side_length=box * 0.92).set_fill(fill, 1).set_stroke(ink, 0.8, 0.6).move_to([p[0], p[1], 0]))
                self.add(self.text(str(v), p, ink, size, 0.95))
