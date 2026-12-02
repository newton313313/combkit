# 由 combkit/tools/sync_from_sjt_perm.py 從 sjt_perm 專案的 codes/utils/perm2_draw.py 複製；請改 sjt_perm 那份再同步。
"""
perm2_draw.py —— sjt_perm 第二輯（排列多面體、Heap、Fisher–Yates、Hamilton）的 ManimGL 畫圖元件

（相對路徑以 manim\\projects\\sjt_perm\\codes\\ 為基準。）數學在 utils/perm_hedron.py（PH）、heap_perm.py（HP）、
fy_shuffle.py（FY）、hamilton.py（HM）；排列的方塊列、輪狀圖、六邊形與截角八面體沿用 utils/sjt_draw.py（記作 SD）。
3D 只用 View3D 投影（這台的 wgpu 碰到 Surface／Sphere 會出錯）；正多面體的線框用 solid_edges。

一、字母與顏色
    letter_color(ch)                  A–H 八種顏色（A 藍、B 綠、C 黃、D 紅、E 紫、F 橘、G 青、H 粉）
    LetterRow(text, size=0.62)        一排字母方塊；.order、.values（同 SD.PermRow，可以用 SD.swap_anim、SD.tile_of）
    letter_swap_anim(row, i, j)       交換第 i、j 格（不必相鄰；走弧線）
二、排列多面體
    PLACE_MANIM                       PH.PLACE_COLORS 的 ManimGL 顏色（6 種「位置對」）
    hedron_edges_by_place(n, pts, view=None)  邊依「交換的位置對」上色（n = 4 是 6 色、每色 6 條平行邊）；回傳 (VGroup, {frozenset: Line})；
                                      pts = SD.hedron_points(4, s)（未縮放的 3D 座標），view = View3D(...) 時投影到畫面
    hexagon_tiles(R, cell=1.0)        n = 3 的排列多面體（六邊形）平移鋪滿平面：格點 −R..R；回傳 VGroup（中心那塊黃色）
三、圖
    GraphView(pos, edges, scale, center)   直線邊的圖；.dots[i]、.lines[frozenset((u, v))]、.P[i]（畫面座標）
    cycle_overlay(view, cyc, color, closed=True)   沿著頂點序列畫粗線（Hamilton 圈／路徑）
    solid_edges(view3d, name, cycle=None)  正多面體（HM.platonic）的線框，前實後淡；cycle 給了就把那些邊畫成黃色
四、棋盤
    Board(r, c, cell=0.5)             棋盤；.center_of(k)（格子 k = 列·c + 行，第 0 列在最下面）
    knight_path(board, tour)          騎士巡邏的折線
五、統計
    bars(values, labels, width=5, height=2.2, color)   長條圖（values 可以是 Fraction）；.bars、.labels
    heatmap(M, cell=0.42)             機率矩陣的熱圖（越大越亮）；.cells[i][j]
check()
"""
from __future__ import annotations

import sys
from fractions import Fraction
from pathlib import Path


from manimlib import *  # noqa: E402,F403

from combkit.draw.at_draw import View3D  # noqa: E402
from combkit import hamilton as HM  # noqa: E402
from combkit import perm_hedron as PH  # noqa: E402
from combkit.draw import sjt_draw as SD  # noqa: E402

LETTER_COLORS = [BLUE_C, GREEN_C, YELLOW_C, RED_C, PURPLE_B, ORANGE, TEAL_C, PINK]
PLACE_MANIM = {"blue": BLUE_C, "green": GREEN_C, "purple": PURPLE_B, "orange": ORANGE, "teal": TEAL_C, "red": RED_C}


def letter_color(ch: str):
    return LETTER_COLORS[(ord(ch.upper()) - 65) % len(LETTER_COLORS)]


class LetterRow(VGroup):
    def __init__(self, text: str, size: float = 0.62, buff: float = 0.1, **kwargs):
        tiles = []
        for ch in text:
            c = letter_color(ch)
            box = RoundedRectangle(width=size, height=size, corner_radius=size * 0.12).set_fill(c, 0.35).set_stroke(c, 3)
            tiles.append(VGroup(box, Text(ch, font_size=int(size * 52), font=SD.DIGIT_FONT).move_to(box)))
        super().__init__(*tiles, **kwargs)
        self.arrange(RIGHT, buff=buff)
        self.order = list(tiles)
        self.values = list(text)


def letter_swap_anim(row, i: int, j: int, arc: float = PI / 2, **kwargs):
    if i == j:
        return Indicate(row.order[i], **kwargs)
    a, b = row.order[i], row.order[j]
    row.order[i], row.order[j] = b, a
    row.values[i], row.values[j] = row.values[j], row.values[i]
    return CyclicReplace(a, b, path_arc=arc, **kwargs)


# ---------------------------------------------------------------------------
def hedron_edges_by_place(n: int, pts: dict, width: float = 3.0, view=None):
    lines = {}
    if view is not None:                                       # 用 View3D 投影（可以轉鏡頭：改 view 後重畫）
        pts = {v: view.project(p) for v, p in pts.items()}
    for a, b in PH.edges(n):
        col = PLACE_MANIM[PH.PLACE_COLORS[PH.edge_places(a, b)]] if n == 4 else GREY_B
        lines[frozenset((a, b))] = Line(pts[a], pts[b]).set_stroke(col, width)
    return VGroup(*lines.values()), lines


def hexagon_tiles(R: int = 2, cell: float = 1.0, center=ORIGIN) -> VGroup:
    """A*_2 的格點 L = a·(1,1,−2) + b·(1,−2,1)，每塊是 SD.hedron_points(3) 平移 L 後的六邊形。"""
    base = SD.hedron_points(3, cell)
    g1, g2 = PH.lattice_gens(3)[:2]
    out = VGroup()
    from combkit import sjt as SJ
    order = [SJ.inverse(p) for p in SJ.sjt(3)]                 # 沿著六邊形走一圈（頂點向量 = SJT 排列的逆）
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            L = [a * g1[i] + b * g2[i] for i in range(3)]
            shift = np.array(list(SJ.project(tuple(2 + x for x in L)))[:2] + [0.0]) * cell
            poly = Polygon(*[base[v] + shift for v in order])
            on = a == 0 and b == 0
            poly.set_stroke(YELLOW if on else GREY_B, 3 if on else 1.5).set_fill(YELLOW if on else BLUE_E, 0.25 if on else 0.08)
            out.add(poly)
    return out.shift(np.array(center, dtype=float))


# ---------------------------------------------------------------------------
class GraphView(VGroup):
    def __init__(self, pos, edges, scale: float = 1.0, center=ORIGIN, color=GREY_B, width: float = 3.0,
                 dot_r: float = 0.07, dot_color=WHITE, **kwargs):
        super().__init__(**kwargs)
        c = np.array(center, dtype=float)
        P = [c + scale * np.array([x, y, 0.0]) for x, y in pos]
        self.P = P
        self.lines = {}
        L = VGroup()
        for u, v in edges:
            ln = Line(P[u], P[v]).set_stroke(color, width)
            self.lines[frozenset((u, v))] = ln
            L.add(ln)
        self.dots = [Dot(p, radius=dot_r, fill_color=dot_color) for p in P]
        self.add(L, VGroup(*self.dots))


def cycle_overlay(view: GraphView, cyc, color=YELLOW, width: float = 7.0, closed: bool = True) -> VMobject:
    pts = [view.P[v] for v in cyc] + ([view.P[cyc[0]]] if closed else [])
    return VMobject().set_points_as_corners(pts).set_stroke(color, width)


def solid_edges(view, name: str, cycle=None, scale: float = 1.0, width: float = 2.5, cycle_color=YELLOW) -> VGroup:
    n, E, P = HM.platonic(name)
    P = np.asarray(P, float) * scale
    cyc = set()
    if cycle is not None:
        cyc = {frozenset((cycle[i], cycle[(i + 1) % len(cycle)])) for i in range(len(cycle))}
    g = VGroup()
    for u, v in E:
        mid = (P[u] + P[v]) / 2
        front = view.depth(mid) >= -0.15 * scale
        on = frozenset((u, v)) in cyc
        col = cycle_color if on else GREY_B
        g.add(Line(view.project(P[u]), view.project(P[v])).set_stroke(col, (width * 2 if on else width),
                                                                     opacity=1.0 if front else 0.3))
    for p in P:
        g.add(Dot(view.project(p), radius=0.05, fill_color=WHITE).set_opacity(1.0 if view.depth(p) >= 0 else 0.4))
    return g


# ---------------------------------------------------------------------------
class Board(VGroup):
    def __init__(self, r: int, c: int, cell: float = 0.5, center=ORIGIN, **kwargs):
        super().__init__(**kwargs)
        self.r, self.c, self.cell = r, c, cell
        for i in range(r):
            for j in range(c):
                sq = Square(cell).set_stroke(GREY_D, 1).set_fill(GREY_E if (i + j) % 2 else GREY_D, 0.9)
                sq.move_to(np.array([(j - (c - 1) / 2) * cell, (i - (r - 1) / 2) * cell, 0.0]))
                self.add(sq)
        self.move_to(center)

    def center_of(self, k: int):
        return self[k].get_center().copy()


def knight_path(board: Board, tour, color=YELLOW, width: float = 3.0, closed: bool = False) -> VMobject:
    pts = [board.center_of(k) for k in tour] + ([board.center_of(tour[0])] if closed else [])
    return VMobject().set_points_as_corners(pts).set_stroke(color, width)


# ---------------------------------------------------------------------------
def bars(values, labels, width: float = 5.0, height: float = 2.2, color=TEAL, font_size: float = 20) -> VGroup:
    vals = [float(v) for v in values]
    m = max(vals) or 1.0
    k = len(vals)
    w = width / k
    out = VGroup()
    out.bars, out.labels = VGroup(), VGroup()
    for i, (v, lab) in enumerate(zip(vals, labels)):
        h = max(height * v / m, 0.02)
        r = Rectangle(width=w * 0.75, height=h).set_fill(color, 0.8).set_stroke(width=0)
        r.move_to(np.array([(i - (k - 1) / 2) * w, h / 2, 0.0]))
        out.bars.add(r)
        out.labels.add(Text(str(lab), font_size=font_size, font=SD.DIGIT_FONT).next_to(r, DOWN, buff=0.08)
                       .set_y(-0.2))
    out.add(out.bars, out.labels)
    return out


def heatmap(M, cell: float = 0.42) -> VGroup:
    n = len(M)
    vals = [float(x) for row in M for x in row]
    lo, hi = min(vals), max(vals)
    out = VGroup()
    out.cells = []
    for i in range(n):
        row = []
        for j in range(n):
            t = (float(M[i][j]) - lo) / (hi - lo + 1e-12)
            sq = Square(cell).set_stroke(BLACK, 0.5).set_fill(interpolate_color(BLUE_E, YELLOW, t), 1.0)
            sq.move_to(np.array([j * cell, -i * cell, 0.0]))
            row.append(sq)
            out.add(sq)
        out.cells.append(row)
    return out.center()


def check():
    r = LetterRow("ABCDEFGH")
    letter_swap_anim(r, 2, 7)
    assert r.values == list("ABHDEFGC")
    e, lines = hedron_edges_by_place(4, SD.hedron_points(4, 1.0))
    assert len(lines) == 36 and len({ln.get_color() for ln in lines.values()}) == 6
    assert len(hexagon_tiles(1)) == 9
    n, E, P = HM.platonic("dodeca")
    pos = [(p[0], p[1]) for p in P]
    gv = GraphView(pos, E)
    assert len(gv.lines) == 30 and len(cycle_overlay(gv, HM.dodeca_hamilton()).get_points()) > 0
    assert len(solid_edges(View3D(theta=-30, phi=65), "dodeca", HM.dodeca_hamilton())) == 30 + 20
    b = Board(5, 5)
    assert len(b) == 25 and len(knight_path(b, HM.knight_tour(5, 5)).get_points()) > 0
    assert len(bars([Fraction(4), 5, 5], ["a", "b", "c"]).bars) == 3 and len(heatmap([[1, 2], [3, 4]])) == 4
    return True


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("perm2_draw：字母方塊、依位置上色的邊、六邊形鋪滿、圖與 Hamilton 圈、正多面體線框、棋盤、長條圖、熱圖全部驗證通過")
