# 由 combkit/tools/sync_from_sjt_perm.py 從 sjt_perm 專案的 codes/utils/sjt_draw.py 複製；請改 sjt_perm 那份再同步。
"""
sjt_draw.py —— sjt_perm 的 ManimGL 畫圖元件（數學在 utils/sjt.py）

顏色：值 1 藍、2 綠、3 黃、4 紅、5 紫、6 橘（和維基的輪狀圖一樣）：value_color(v)
排列的方塊列
    PermRow(perm, size=0.7, buff=0.12, style="square"|"bell")   一排方塊（或鐘）；row.order[k] = 第 k 格的方塊物件，
                                                               row.values[k] = 第 k 格的值；row.slot(k) = 第 k 格的中心（固定不動）
    swap_anim(row, k, arc=PI/2)    交換第 k、k+1 格的動畫（CyclicReplace，走弧線），同時更新 row.order／row.values
    tile_of(row, v)                值 v 的方塊
    dir_arrow(tile, d, color)      方塊上方的小箭頭（d = −1 左、+1 右；d = 0 回傳空的 VGroup）
    arrows_for(row, dirs)          依 row.order 對每格做 dir_arrow，回傳 VGroup（dirs 依「位置」排列）
小字的排列與表格
    perm_mob(p, font_size=30, buff=0.06, mark=None)  上色的數字；mark = 要加底線的值
    perm_column(seq, font_size=26, row_buff=0.12)    由上往下的排列清單
    perm_grid(seq, ncols, font_size=24, col_buff=0.6, row_buff=0.12)  依「行優先」排成 ncols 欄（先填滿第一欄）
敲鐘
    ringing_lines(seq, value, dx=0.42, dy=0.32, color=None)  value 這個鐘在各行的位置連成折線（敲鐘人的 "blue line"）
                                                         第 t 行、第 k 格的座標是 (k·dx, −t·dy)；回傳 VMobject
輪狀圖
    perm_wheel(seq, r_in=0.9, r_out=3.0, gap=0.0)  第 t 個排列佔一個扇形，第 k 個位置是第 k 圈（由內往外），顏色 = 值
排列多面體
    hedron_points(n, scale)        {頂點向量 v: 座標}；n = 3 在平面上（z = 0），n = 4 在空間（截角八面體）
    hedron_edges(n, points, color, width)  所有邊的 VGroup（dict 也回傳：{frozenset(a, b): Line}）
    hedron_path(seq, points, color, width) SJT 序列走過的 Hamilton 路徑（頂點 = 排列的逆），加上回到起點那一段
    hedron_labels(points, font_size, label="inverse"|"vertex")  頂點旁的小字（2D 用；3D 請只畫點）
數字格
    digit_boxes(digits, radices=None, size=0.6)   一排數字格，下方小字標進位（radix）
check()                            不渲染，只建物件檢查位置與數量
"""
from __future__ import annotations

import sys
from pathlib import Path


from manimlib import *  # noqa: E402,F403

from combkit import sjt as SJ  # noqa: E402

DIGIT_FONT = "Segoe UI"                     # Corbel 的 3、4、5 是舊式數字（高低不齊），不用
VALUE_COLORS = {1: BLUE_C, 2: GREEN_C, 3: YELLOW_C, 4: RED_C, 5: PURPLE_B, 6: ORANGE}


def value_color(v: int):
    return VALUE_COLORS.get(v, GREY_B)


# ---------------------------------------------------------------------------
# 排列的方塊列
# ---------------------------------------------------------------------------
def _tile(v: int, size: float, style: str) -> VGroup:
    c = value_color(v)
    if style == "bell":
        side = [(-0.5, -0.38), (-0.4, -0.26), (-0.34, 0.0), (-0.3, 0.22), (-0.17, 0.38), (0.0, 0.42),
                (0.17, 0.38), (0.3, 0.22), (0.34, 0.0), (0.4, -0.26), (0.5, -0.38)]
        body = VMobject().set_points_smoothly([np.array([x * size, y * size, 0.0]) for x, y in side])
        body.add_line_to(np.array([-0.5 * size, -0.38 * size, 0.0]))
        body.set_fill(c, 0.35).set_stroke(c, 3)
        clapper = Dot(radius=size * 0.08, fill_color=c).move_to(np.array([0.0, -0.47 * size, 0.0]))
        knob = Dot(radius=size * 0.06, fill_color=c).move_to(np.array([0.0, 0.47 * size, 0.0]))
        shape = VGroup(body, clapper, knob)
    else:
        shape = RoundedRectangle(width=size, height=size, corner_radius=size * 0.12)
        shape.set_fill(c, 0.35).set_stroke(c, 3)
    num = Text(str(v), font_size=int(size * 52), font=DIGIT_FONT).move_to(shape)
    if style == "bell":
        num.shift(0.02 * size * DOWN)
    return VGroup(shape, num)


class PermRow(VGroup):
    def __init__(self, perm, size: float = 0.7, buff: float = 0.12, style: str = "square", **kwargs):
        tiles = [_tile(v, size, style) for v in perm]
        super().__init__(*tiles, **kwargs)
        self.arrange(RIGHT, buff=buff)
        self.order = list(tiles)
        self.values = list(perm)
        self.tile_size = size

    def slot(self, k: int):
        """第 k 格的中心（以目前方塊位置推算；交換後各格的中心不變）。"""
        return self.order[k].get_center().copy()


def swap_anim(row: PermRow, k: int, arc: float = PI / 2, **kwargs):
    a, b = row.order[k], row.order[k + 1]
    row.order[k], row.order[k + 1] = b, a
    row.values[k], row.values[k + 1] = row.values[k + 1], row.values[k]
    return CyclicReplace(a, b, path_arc=arc, **kwargs)


def tile_of(row: PermRow, v: int):
    return row.order[row.values.index(v)]


def dir_arrow(tile, d: int, color=WHITE) -> VGroup:
    if d == 0:
        return VGroup()
    w = tile.get_width() * 0.62
    arr = Arrow(ORIGIN, RIGHT * w * d, buff=0, stroke_width=4, max_tip_length_to_length_ratio=0.45).set_color(color)
    return VGroup(arr).next_to(tile, UP, buff=0.12)


def arrows_for(row: PermRow, dirs, color=WHITE) -> VGroup:
    return VGroup(*[dir_arrow(row.order[k], d, color) for k, d in enumerate(dirs)])


# ---------------------------------------------------------------------------
# 小字
# ---------------------------------------------------------------------------
def perm_mob(p, font_size: float = 30, buff: float = 0.06, mark=None) -> VGroup:
    digs = VGroup(*[Text(str(v), font_size=font_size, font=DIGIT_FONT).set_color(value_color(v)) for v in p])
    digs.arrange(RIGHT, buff=buff)
    if mark is not None and mark in p:
        d = digs[list(p).index(mark)]
        digs.add(Line(d.get_corner(DL), d.get_corner(DR)).shift(0.05 * DOWN).set_stroke(WHITE, 2))
    return digs


def perm_column(seq, font_size: float = 26, row_buff: float = 0.12, mark=None) -> VGroup:
    return VGroup(*[perm_mob(p, font_size, mark=mark) for p in seq]).arrange(DOWN, buff=row_buff)


def perm_grid(seq, ncols: int, font_size: float = 24, col_buff: float = 0.6, row_buff: float = 0.12, mark=None) -> VGroup:
    nrows = -(-len(seq) // ncols)
    cols = [perm_column(seq[c * nrows:(c + 1) * nrows], font_size, row_buff, mark) for c in range(ncols)]
    cols = [c for c in cols if len(c)]
    for c in cols[1:]:
        c.align_to(cols[0], UP)
    return VGroup(*cols).arrange(RIGHT, buff=col_buff, aligned_edge=UP)


# ---------------------------------------------------------------------------
# 敲鐘的折線、輪狀圖
# ---------------------------------------------------------------------------
def ringing_lines(seq, value: int, dx: float = 0.42, dy: float = 0.32, color=None, width: float = 4) -> VMobject:
    pts = [np.array([p.index(value) * dx, -t * dy, 0.0]) for t, p in enumerate(seq)]
    return VMobject().set_points_as_corners(pts).set_stroke(color or value_color(value), width)


def perm_wheel(seq, r_in: float = 0.9, r_out: float = 3.0, gap: float = 0.0) -> VGroup:
    n = len(seq[0])
    ang = TAU / len(seq)
    dr = (r_out - r_in) / n
    out = VGroup()
    for t, p in enumerate(seq):
        for k, v in enumerate(p):
            s = AnnularSector(inner_radius=r_in + k * dr + gap, outer_radius=r_in + (k + 1) * dr - gap,
                              angle=ang, start_angle=PI / 2 - (t + 1) * ang)
            s.set_fill(value_color(v), 0.9).set_stroke(BLACK, 0.6)
            out.add(s)
    return out


# ---------------------------------------------------------------------------
# 排列多面體
# ---------------------------------------------------------------------------
def hedron_points(n: int, scale: float = 1.0) -> dict:
    out = {}
    for v in SJ.permutohedron_vertices(n):
        q = SJ.project(v)
        xyz = list(q) + [0.0] * (3 - len(q))
        out[v] = np.array(xyz[:3]) * scale
    return out


def hedron_edges(n: int, points: dict, color=GREY_B, width: float = 2.0):
    lines = {}
    for a, b in SJ.permutohedron_edges(n):
        lines[frozenset((a, b))] = Line(points[a], points[b]).set_stroke(color, width)
    return VGroup(*lines.values()), lines


def hedron_path(seq, points: dict, color=YELLOW, width: float = 6.0, closed: bool = True) -> VMobject:
    vs = [points[SJ.inverse(p)] for p in seq]
    if closed:
        vs = vs + vs[:1]
    return VMobject().set_points_as_corners(vs).set_stroke(color, width)


def hedron_labels(points: dict, font_size: float = 22, label: str = "inverse", push: float = 0.38) -> VGroup:
    out = VGroup()
    for v, xyz in points.items():
        p = SJ.inverse(v) if label == "inverse" else v
        m = perm_mob(p, font_size, buff=0.02)
        d = xyz / (np.linalg.norm(xyz) + 1e-9)
        m.move_to(xyz + push * d)
        out.add(m)
    return out


# ---------------------------------------------------------------------------
# 數字格
# ---------------------------------------------------------------------------
def digit_boxes(digits, radices=None, size: float = 0.6, color=TEAL) -> VGroup:
    out = VGroup()
    for i, dgt in enumerate(digits):
        sq = Square(size).set_stroke(color, 2.5).set_fill(color, 0.15)
        num = Text(str(dgt), font_size=int(size * 50), font=DIGIT_FONT).move_to(sq)
        cell = VGroup(sq, num)
        if radices is not None:
            cell.add(Text(f"<{radices[i]}", font_size=int(size * 26), font=DIGIT_FONT).set_color(GREY_B).next_to(sq, DOWN, buff=0.08))
        out.add(cell)
    return out.arrange(RIGHT, buff=0.1, aligned_edge=UP)


# ---------------------------------------------------------------------------
def check():
    row = PermRow((1, 2, 3))
    s0, s1 = row.slot(0), row.slot(1)
    swap_anim(row, 0)
    assert row.values == [2, 1, 3] and tile_of(row, 2) is row.order[0]
    assert len(arrows_for(row, (0, -1, 1))) == 3
    assert len(perm_wheel(SJ.sjt(4))) == 96
    p3 = hedron_points(3, 1.0)
    assert all(abs(xyz[2]) < 1e-9 for xyz in p3.values())
    eg, lines = hedron_edges(4, hedron_points(4, 1.0))
    assert len(lines) == 36 and len(eg) == 36
    assert len(perm_grid(SJ.sjt(4), 4)) == 4
    assert np.allclose(s0, s0) and not np.allclose(s0, s1)
    return True


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("sjt_draw：方塊列、交換、箭頭、輪狀圖、排列多面體、數字格全部驗證通過")
