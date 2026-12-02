# 由 combkit/tools/sync_from_hopf_alg.py 從 hopf_alg 專案的 codes/utils/hopf_draw.py 複製；請改 hopf_alg 那份再同步。
"""
hopf_draw.py —— hopf_alg 的 ManimGL 畫圖元件（數學在 utils/hopf.py）。

（相對路徑以 manim\\projects\\hopf_alg\\codes\\ 為基準。）`python utils/hopf_draw.py` 只建物件做檢查，不渲染。

顏色（全系列一致）：乘法 ∇ 藍 ALG、餘乘法 Δ 橘 COALG、對極 S 粉紅 ANTI、單位 η／餘單位 ε 綠 UNITC、張量積的「左腳」青 LEFT、「右腳」紫 RIGHT
弦圖（string diagram，由下往上讀：下面是輸入、上面是輸出；每條線是一個 H）
    wire(p, q, color)                    兩點之間的線（垂直切線的三次曲線；p、q 同一條鉛直線時是直線）
    merge(c, w=1.0, h=1.0, color=ALG)    ∇：兩條腿從 (c ∓ w/2, c.y − h/2) 匯到節點 c，再從 c 往上到 c.y + h/2
                                         回傳 VGroup，屬性 .inputs = [左下, 右下]、.output = 上端、.node = 節點的點
    split(c, w=1.0, h=1.0, color=COALG)  Δ：上下顛倒；.input = 下端、.outputs = [左上, 右上]
    unit_node(c, h=0.6)、counit_node(c, h=0.6)   η：空心圓往上長出一條線（.output）；ε：一條線往上走到空心圓結束（.input）
    sbox(c, label="S", color=ANTI)       線上的方框（S、id、f、g…）；.input、.output
    crossing(c, w=1.0, h=1.0)            兩條線交叉（扭轉 τ：x⊗y ↦ y⊗x）；.inputs、.outputs
    straight(c, h)                       一段直線（佔位用）；.input、.output
現成的弦圖（回傳 VGroup，第一層的子物件順序寫在各函式的 docstring）
    diagram_assoc(), diagram_coassoc(), diagram_unit(), diagram_bialgebra(), diagram_antipode(), diagram_convolution(f, g)
代數式與表格
    el_tex(H, v, font_size=36)           向量 v 寫成 Tex（例：-cx、c\\otimes x + x\\otimes 1 用 tensor_tex）
    tensor_tex(H, T, font_size=36)       H⊗H 的矩陣寫成 Tex
    mult_table(H, font_size=28, cell=0.8, names=None)   乘法表（列 × 行）；.cells[(i, j)] 取格子
    coeff_grid(T, labels, cell=0.5)      d×d 係數格（Δ 的係數矩陣；非零格塗色），.cells[(j, k)]
    pascal(n, font_size=28, dx=0.55, dy=0.5)   Pascal 三角形 0…n 列；.rows[k]、.entries[(k, i)]
    poincare_bars(coeffs, w=0.35, unit=0.45)   Poincaré 多項式的長條圖（第 k 根高 = dim H^k）
check()                                不渲染，只建物件檢查位置與數量
"""
from __future__ import annotations

import sys
from pathlib import Path


from manimlib import *  # noqa: E402,F403

from combkit import hopf as HP  # noqa: E402

ALG = "#7DD3FC"
COALG = "#FBBF24"
ANTI = "#F9A8D4"
UNITC = "#86EFAC"
LEFT_C = "#5EEAD4"
RIGHT_C = "#C4B5FD"
WIRE_W = 5.0


def P(x, y):
    return np.array([float(x), float(y), 0.0])


def wire(p, q, color=WHITE, width=WIRE_W):
    p, q = np.asarray(p, float), np.asarray(q, float)
    m = VMobject()
    if abs(p[0] - q[0]) < 1e-6:
        m.set_points_as_corners([p, q])
    else:
        dy = (q[1] - p[1]) * 0.5
        m.start_new_path(p)
        m.add_cubic_bezier_curve_to(p + UP * dy, q - UP * dy, q)
    return m.set_stroke(color, width)


def _node(c, color):
    return Dot(c, radius=0.09).set_fill(color, 1).set_stroke(BLACK, 1)


def merge(c, w=1.0, h=1.0, color=ALG):
    c = np.asarray(c, float)
    a, b, top = c + P(-w / 2, -h / 2), c + P(w / 2, -h / 2), c + P(0, h / 2)
    g = VGroup(wire(a, c, color), wire(b, c, color), wire(c, top, color), _node(c, color))
    g.inputs, g.output, g.node = [a, b], top, g[3]
    return g


def split(c, w=1.0, h=1.0, color=COALG):
    c = np.asarray(c, float)
    bot, a, b = c + P(0, -h / 2), c + P(-w / 2, h / 2), c + P(w / 2, h / 2)
    g = VGroup(wire(bot, c, color), wire(c, a, color), wire(c, b, color), _node(c, color))
    g.input, g.outputs, g.node = bot, [a, b], g[3]
    return g


def unit_node(c, h=0.6, color=UNITC):
    c = np.asarray(c, float)
    top = c + P(0, h)
    g = VGroup(wire(c, top, color), Circle(radius=0.11).move_to(c).set_stroke(color, 3).set_fill(BLACK, 1))
    g.output = top
    return g


def counit_node(c, h=0.6, color=UNITC):
    c = np.asarray(c, float)
    bot = c - P(0, h)
    g = VGroup(wire(bot, c, color), Circle(radius=0.11).move_to(c).set_stroke(color, 3).set_fill(BLACK, 1))
    g.input = bot
    return g


def sbox(c, label="S", color=ANTI, h=0.9, size=0.5):
    c = np.asarray(c, float)
    bot, top = c + P(0, -h / 2), c + P(0, h / 2)
    box = RoundedRectangle(width=size, height=size, corner_radius=0.08).move_to(c).set_stroke(color, 3).set_fill(BLACK, 1)
    t = Tex(label, font_size=30).set_color(color).move_to(c)
    g = VGroup(wire(bot, c + P(0, -size / 2), WHITE), wire(c + P(0, size / 2), top, WHITE), box, t)
    g.input, g.output = bot, top
    return g


def straight(c, h=1.0, color=WHITE):
    c = np.asarray(c, float)
    g = VGroup(wire(c + P(0, -h / 2), c + P(0, h / 2), color))
    g.input, g.output = c + P(0, -h / 2), c + P(0, h / 2)
    return g


def crossing(c, w=1.0, h=1.0, color=WHITE):
    c = np.asarray(c, float)
    a, b = c + P(-w / 2, -h / 2), c + P(w / 2, -h / 2)
    A, B = c + P(-w / 2, h / 2), c + P(w / 2, h / 2)
    g = VGroup(wire(a, B, color), wire(b, A, color))
    g.inputs, g.outputs = [a, b], [A, B]
    return g


def eq_sign(c, s="=", font_size=48):
    return Tex(s, font_size=font_size).move_to(c)


# ------------------------------------------------------------------------------- 現成的弦圖
def diagram_assoc(w=0.9, h=0.9):
    """(ab)c = a(bc)：[左圖, 等號, 右圖]。左圖 = 先合左邊兩條、再合第三條。"""
    left = VGroup(merge(P(-w / 2, 0), w, h), wire(P(w / 2, -h / 2), P(w / 2, h / 2)), merge(P(0, h), w, h))
    right = VGroup(merge(P(w / 2, 0), w, h), wire(P(-w / 2, -h / 2), P(-w / 2, h / 2)), merge(P(0, h), w, h))
    for d in (left, right):
        d.set_stroke(ALG)
    g = VGroup(left, eq_sign(ORIGIN), right).arrange(RIGHT, buff=0.7)
    return g


def diagram_coassoc(w=0.9, h=0.9):
    """(Δ⊗id)Δ = (id⊗Δ)Δ：[左圖, 等號, 右圖]（diagram_assoc 上下顛倒、換顏色）。"""
    left = VGroup(split(P(0, 0), w, h), split(P(-w / 2, h), w, h), wire(P(w / 2, h / 2), P(w / 2, 1.5 * h)))
    right = VGroup(split(P(0, 0), w, h), split(P(w / 2, h), w, h), wire(P(-w / 2, h / 2), P(-w / 2, 1.5 * h)))
    for d in (left, right):
        d.set_stroke(COALG)
    return VGroup(left, eq_sign(ORIGIN), right).arrange(RIGHT, buff=0.7)


def diagram_unit(w=0.9, h=0.9):
    """η 從旁邊併入 = 什麼都沒做：[η 在左, 等號, 直線, 等號, η 在右]。"""
    a = VGroup(merge(P(0, 0), w, h), unit_node(P(-w / 2, -h / 2 - 0.6), 0.6), wire(P(w / 2, -h / 2 - 0.6), P(w / 2, -h / 2)))
    b = straight(P(0, 0), 2.1 * h)
    c = VGroup(merge(P(0, 0), w, h), unit_node(P(w / 2, -h / 2 - 0.6), 0.6), wire(P(-w / 2, -h / 2 - 0.6), P(-w / 2, -h / 2)))
    return VGroup(a, eq_sign(ORIGIN), b, eq_sign(ORIGIN), c).arrange(RIGHT, buff=0.55)


def diagram_bialgebra(w=0.9, h=0.9):
    """Δ∘∇ = (∇⊗∇)∘(id⊗τ⊗id)∘(Δ⊗Δ)：[左圖（先乘再拆）, 等號, 右圖（先拆、交叉、再乘）]。
    右圖的子物件：[Δ 左, Δ 右, 左邊直線, 交叉, 右邊直線, ∇ 左, ∇ 右]。"""
    left = VGroup(merge(P(0, 0), w, h), split(P(0, h), w, h))
    s1, s2 = split(P(-w, 0), w, h), split(P(w, 0), w, h)
    st1 = straight(P(-1.5 * w, h), h)
    cr = crossing(P(0, h), w, h)
    st2 = straight(P(1.5 * w, h), h)
    m1, m2 = merge(P(-w, 2 * h), w, h), merge(P(w, 2 * h), w, h)
    right = VGroup(s1, s2, st1, cr, st2, m1, m2)
    return VGroup(left, eq_sign(ORIGIN), right).arrange(RIGHT, buff=0.7)


def diagram_antipode(w=0.9, h=0.9):
    """∇∘(S⊗id)∘Δ = η∘ε = ∇∘(id⊗S)∘Δ：[左圖, 等號, 中圖（ε 接 η：斷開）, 等號, 右圖]。
    左圖子物件 [Δ, S 方框, 直線, ∇]。"""
    def side(left_s):
        sp = split(P(0, 0), w, h)
        bx = sbox(P(-w / 2 if left_s else w / 2, h), "S", h=h)
        st = straight(P(w / 2 if left_s else -w / 2, h), h)
        mg = merge(P(0, 2 * h), w, h)
        return VGroup(sp, bx, st, mg)
    mid = VGroup(counit_node(P(0, 0.2), 0.8), unit_node(P(0, 1.0), 0.8))
    return VGroup(side(True), eq_sign(ORIGIN), mid, eq_sign(ORIGIN), side(False)).arrange(RIGHT, buff=0.6)


def diagram_convolution(f="f", g="g", w=0.9, h=0.9, color=WHITE):
    """f⋆g = ∇∘(f⊗g)∘Δ：[Δ, f 方框, g 方框, ∇]。"""
    return VGroup(split(P(0, 0), w, h), sbox(P(-w / 2, h), f, color=color, h=h), sbox(P(w / 2, h), g, color=color, h=h),
                  merge(P(0, 2 * h), w, h))


# ------------------------------------------------------------------------------- 代數式與表格
def _coef_str(c, first):
    if isinstance(c, complex):
        s = f"({c.real:g}{c.imag:+g}i)"
        return s if first else "+" + s
    if c == 1:
        return "" if first else "+"
    if c == -1:
        return "-"
    return (f"{c}" if first or c < 0 else f"+{c}")


def _name(s):
    return s if s != "" else "1"


def el_tex_str(H, v):
    terms = H.name_of(v)
    if not terms:
        return "0"
    out = ""
    for k, (c, b) in enumerate(terms):
        cs = _coef_str(c, k == 0)
        out += cs + (b if b != "1" else ("1" if cs in ("", "+", "-") else ""))
    return out


def tensor_tex_str(H, T):
    terms = H.terms(T)
    if not terms:
        return "0"
    out = ""
    for k, (c, a, b) in enumerate(terms):
        out += _coef_str(c, k == 0) + f"{a}\\otimes {b}"
    return out


def el_tex(H, v, font_size=36):
    return Tex(el_tex_str(H, v), font_size=font_size)


def tensor_tex(H, T, font_size=36):
    return Tex(tensor_tex_str(H, T), font_size=font_size)


def mult_table(H, font_size=28, cell=0.8, names=None):
    """乘法表：第 i 列第 j 行 = e_i e_j。左上角空白；第一列、第一行是基底（藍）。"""
    names = names or H.basis
    d = H.d
    g = VGroup()
    cells = {}
    for i in range(d + 1):
        for j in range(d + 1):
            sq = Square(cell).set_stroke(GREY_C, 1).move_to(P(j * cell, -i * cell))
            if i == 0 and j == 0:
                t = VGroup()
            elif i == 0 or j == 0:
                t = Tex(names[(j or i) - 1], font_size=font_size).set_color(ALG)
            else:
                t = el_tex(H, H.mul(H.vec(i - 1), H.vec(j - 1)), font_size)
            t.move_to(sq)
            if t.get_width() > 0.9 * cell:
                t.set_width(0.9 * cell)
            g.add(VGroup(sq, t))
            if i and j:
                cells[(i - 1, j - 1)] = g[-1]
    g.cells = cells
    return g.center()


def coeff_grid(T, labels, cell=0.5, font_size=22, color=COALG):
    """T[j,k] 的係數格：列 = 左腳 e_j、行 = 右腳 e_k；非零格塗色並寫係數。"""
    d = len(labels)
    g = VGroup()
    cells = {}
    for j in range(d + 1):
        for k in range(d + 1):
            sq = Square(cell).set_stroke(GREY_C, 1).move_to(P(k * cell, -j * cell))
            if j == 0 and k == 0:
                t = VGroup()
            elif j == 0:
                t = Tex(labels[k - 1], font_size=font_size).set_color(RIGHT_C)
            elif k == 0:
                t = Tex(labels[j - 1], font_size=font_size).set_color(LEFT_C)
            else:
                c = HP.nice(T[j - 1, k - 1])
                t = Tex(str(c), font_size=font_size) if c != 0 else VGroup()
                if c != 0:
                    sq.set_fill(color, 0.35)
            t.move_to(sq)
            g.add(VGroup(sq, t))
            if j and k:
                cells[(j - 1, k - 1)] = g[-1]
    g.cells = cells
    return g.center()


def pascal(n, font_size=28, dx=0.55, dy=0.5):
    import math
    rows = VGroup()
    entries = {}
    for k in range(n + 1):
        r = VGroup()
        for i in range(k + 1):
            t = Tex(str(math.comb(k, i)), font_size=font_size).move_to(P((2 * i - k) * dx, -k * dy))
            r.add(t)
            entries[(k, i)] = t
        rows.add(r)
    rows.rows, rows.entries = rows, entries
    return rows.center()


def poincare_bars(coeffs, w=0.35, unit=0.45, color=ALG):
    g = VGroup()
    for k, c in enumerate(coeffs):
        x = k * (w + 0.12)
        base = Line(P(x - w / 2, 0), P(x + w / 2, 0)).set_stroke(GREY_C, 2)
        bar = Rectangle(width=w, height=max(c * unit, 1e-3)).move_to(P(x, c * unit / 2)).set_fill(color, 0.8 if c else 0).set_stroke(width=0)
        lab = Tex(str(k), font_size=20).set_color(GREY_B).next_to(base, DOWN, buff=0.08)
        g.add(VGroup(bar, base, lab))
    return g


def check():
    H = HP.sweedler()
    assert el_tex_str(H, H.antipode(H.el("x"))) == "-cx"
    assert tensor_tex_str(H, H.comul(H.el("x"))) == "c\\otimes x+x\\otimes 1"
    assert el_tex_str(H, H.el("1")) == "1" and el_tex_str(H, 2 * H.el("c") - H.el("x")) == "2c-x"
    objs = [diagram_assoc(), diagram_coassoc(), diagram_unit(), diagram_bialgebra(), diagram_antipode(), diagram_convolution(),
            mult_table(H), coeff_grid(H.comul(H.el("cx")), H.basis), pascal(5), poincare_bars(HP.poincare("SU(3)"))]
    for o in objs:
        assert o.get_width() < FRAME_WIDTH and o.get_height() < FRAME_HEIGHT, o
    assert len(diagram_bialgebra()[2]) == 7 and len(diagram_antipode()) == 5
    assert len(mult_table(H).cells) == 16 and len(pascal(5).entries) == 21
    return True


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("hopf_draw.py 全部驗證通過")
