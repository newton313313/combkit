"""
derivatives.py（由 apostol_ma 的 codes\\utils\\ma_deriv.py 同步）—— Apostol《Mathematical Analysis》第 5 章 Derivatives 的數學（場景記作 DV：from combkit import derivatives as DV）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。純 Python：fractions、math、mpmath、numpy；
check() 的第二法用 sympy 或另一種算法；每個數字兩種獨立算法；最後讀 sage_check\\ma_deriv_sage.json 和 SageMath 10.9 的結果比對。）

一、導數的定義（§5.1–5.3，A501）
    sec_slope(f, c, x) = (f(x) − f(c))/(x − c)（Fraction）
    R501：x² 在 c = 1：x = 2, 3/2, 11/10, 101/100 → 割線斜率 3, 5/2, 21/10, 201/100 → f'(1) = 2；f*(x) = x + 1
          圖 5.1：x = 3/2：f(x) − f(c) = 5/4、f'(c)(x − c) = 1、差 (x − c)² = 1/4
          |x| 在 0：h = ±1/10, ±1/100 → 割線斜率 ±1（左右不等，導數不存在）；高階導數 x³ → 3x² → 6x → 6 → 0
二、四則與連鎖律（§5.4–5.5，A502）
    R502：f = x²、g = x³、c = 1：f* = x + 1、g* = x² + x + 1；定理 5.4 證明的恆等式在 x = 2：31 = 1·(1·7 + 3·1) + 1²·3·7
          (fg)'(1) = 5、(f/g)'(1) = −1；連鎖律 g(y) = y³、f(x) = x² + 1：(g∘f)'(1) = g'(2)·f'(1) = 12·2 = 24
          習題 5.6 Leibniz：(x²·x³)'' = 2x³ + 2·(2x)(3x²) + x²·6x = 20x³（係數 1, 2, 1）
三、單側導數與無窮導數（§5.6–5.7，A503）
    R503：x^{1/3} 在 0：割線斜率 h^{−2/3}：h = 1/8, 1/64, 1/1000 → 4, 16, 100 → +∞；√x 在 0⁺：h = 1/4, 1/100 → 2, 10
          FIG52：書上圖 5.2 的單側導數表（x₁ … x₇）
          定理 5.7 的「只在 c 一點」：w(x) = x + 2x² sin(1/x)、w(0) = 0（非書上）：w'(0) = 1 > 0，但 w'(1/(2kπ)) = −1（k = 1, 2, 3）：任何 B(0) 裡都不單調
四、零導數、局部極值、Rolle（§5.8–5.9，A504）
    R504：p(x) = x³ − 3x 在 (−3, 3)：局部極大 p(−1) = 2、局部極小 p(1) = −2，p'(±1) = 0；上確界 18 取不到（沒有絕對極大）
          x³ 在 0：f'(0) = 0 不是極值；|x| 在 0：極小但沒有導數；x 在 [a, b]：極值在端點
          Rolle：x³ − x 在 [−1, 1]：c = ±1/√3 ≈ ±0.5774（接第 4 章 A404 的極值 ±0.3849）；反例 |x| − 1 在 [−1, 1]（0 沒有導數）
五、均值定理（§5.10，A505）
    R505：x³ 在 [0, 2]：弦斜率 4，c = 2/√3 ≈ 1.1547；廣義均值（參數曲線 (cos t, sin t)，t ∈ [0, π/2]）：弦斜率 −1 = 切線斜率在 t = π/4（習題 5.13(a)）
          習題 5.11：θ(x, h)：x² → 1/2；e^x → (1/h)·log((eʰ − 1)/h)：h = 1, 1/10, 1/100 → 0.5413, 0.5042, 0.5004 → 1/2
          習題 5.12：f = 3x⁴ − 2x³ − x² + 1、g = 4x³ − 3x² − 2x 在 [0, 1]：[f(1) − f(0)]/[g(1) − g(0)] = 0，f'/g' = x 從不為 0；
                     定理 5.12 的 c 是 6x² − 3x − 1 = 0 的根 (3 + √33)/12 ≈ 0.7287，那裡 f'、g' 同時為 0
六、導數的介值定理（§5.11，A506）
    h2(x) = x² sin(1/x)（習題 5.5(c)）：h2'(0) = 0；h2'(x) = 2x sin(1/x) − cos(1/x)：在 x = 1/(kπ) 是 (−1)^{k+1}（k = 1..6）→ h2' 在 0 不連續
    R506：定理 5.16 的證明：x² 在 [0, 2]：f'(0) = 0、f'(2) = 4、弦斜率 2；c = 1 → x = 1/2（f'(x) = c）
          DIFF_ROWS、DIFF_COLS、DIFF_BOARD[(row, col)] = (state, 理由 TeX)、DIFF_STAGES：「在 0 可微嗎」記分板（主線，非書上）
七、Taylor（§5.12，A507）
    TAYLOR_E：e 在 x = 1 的 Taylor 多項式 P_n(1) = Σ_{k<n} 1/k!（n = 1..6）：1, 2, 5/2, 8/3, 65/24, 163/60
              餘項 e^{x₁}/n! 反解 x₁ = log(n!(e − P_n(1)))：0.5413, 0.3623, 0.2698, 0.2141, 0.1772, 0.1509（都在 (0, 1) 裡）
    sin_taylor(x, deg)：sin 的 Taylor 多項式（次數 1, 3, 5, 7, 9）；R507["sin_err"]：在 x = π 的誤差
    flat(x) = e^{−1/x²}（習題 5.4）：f(1) = 0.3679、f(1/2) = 0.0183、f(1/5) ≈ 1.39e−11；f^{(n)}(0) = 0 ⇒ Taylor 多項式全是 0
八、向量值、偏導數、複變數（§5.13–5.16，A508）
    R508：(cos t, sin t)：f(2π) − f(0) = 0，‖f'(t)‖ = 1（向量值沒有均值定理）
          §5.14：x + y（在軸上）、1（其他）：D₁f(0,0) = D₂f(0,0) = 1，沿 y = x 的極限 1 ≠ f(0,0) = 0；習題 5.33 xy/(x² + y²)
          z²：u = x² − y²、v = 2xy；在 c = 1 + i：D₁u = D₂v = 2、D₁v = −D₂u = 2，f'(c) = 2 + 2i
          書上的例子 u = (x³ − y³)/(x² + y²)、v = (x³ + y³)/(x² + y²)：在 0 的偏導 D₁u = D₁v = 1、D₂u = −1、D₂v = 1（CR 成立）；
          差商沿 x = 0 為 1 + i、沿 y = x 為 (1 + i)/2 ⇒ f'(0) 不存在；e^z：f' = f
九、card_values(code)（A501–A508）、check()
"""
import cmath
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import mpmath
import numpy as np

mpmath.mp.dps = 50
SAGE_DIR = Path(__file__).resolve().parent / "data"


def sec_slope(f, c, x):
    return (f(x) - f(c)) / (x - c)


def _sq(x):
    return x * x


# 一、定義（A501）
R501 = dict(c=Fr(1), xs=[Fr(2), Fr(3, 2), Fr(11, 10), Fr(101, 100)])
R501["slopes"] = [sec_slope(_sq, R501["c"], x) for x in R501["xs"]]
R501.update(deriv=Fr(2), fstar=lambda x: x + 1, fig51=dict(x=Fr(3, 2), df=Fr(5, 4), lin=Fr(1), gap=Fr(1, 4)),
            abs_h=[Fr(1, 10), Fr(1, 100)], abs_slopes={Fr(1, 10): 1, Fr(-1, 10): -1, Fr(1, 100): 1, Fr(-1, 100): -1},
            higher=["x^3", "3x^2", "6x", "6", "0"])

# 二、四則與連鎖律（A502）
R502 = dict(c=Fr(1), x=Fr(2), lhs=Fr(31), fstar=Fr(3), gstar=Fr(7), prod=Fr(5), quot=Fr(-1),
            chain=dict(fc=Fr(2), fp=Fr(2), gp=Fr(12), val=Fr(24)), leibniz=[1, 2, 1], leibniz_coef=20)


def _prod_identity(x, c=Fr(1)):
    f, g = (lambda t: t * t), (lambda t: t ** 3)
    fs, gs = (lambda t: t + 1), (lambda t: t * t + t + 1)
    lhs = f(x) * g(x) - f(c) * g(c)
    rhs = (x - c) * (f(c) * gs(x) + fs(x) * g(c)) + (x - c) ** 2 * fs(x) * gs(x)
    return lhs, rhs


# 三、單側與無窮導數（A503）
R503 = dict(cbrt_h=[Fr(1, 8), Fr(1, 64), Fr(1, 1000)], cbrt_q=[4, 16, 100], sqrt_h=[Fr(1, 4), Fr(1, 100)], sqrt_q=[2, 10])
FIG52 = [  # (點, 左導數, 右導數, 說明)；書上圖 5.2 的文字（None = 書上沒說或不適用）
    ("x_1", None, r"-\infty", "左端點"),
    ("x_2", "0", "-1", "尖頂"),
    ("x_3", r"-\infty", r"-\infty", "鉛直切線"),
    ("x_4", "-1", "+1", "角點"),
    ("x_5", None, None, "不連續：沒有導數"),
    ("x_6", r"+\infty", r"+\infty", "鉛直切線"),
    ("x_7", r"+\infty", None, "右端點"),
]


def wiggle(x):
    """w(x) = x + 2x² sin(1/x)、w(0) = 0：w'(0) = 1，但 0 的任何鄰域裡 w' 都取到 −1（非書上）。"""
    return 0.0 if x == 0 else x + 2 * x * x * math.sin(1 / x)


def wiggle_d(x):
    return 1 + 4 * x * math.sin(1 / x) - 2 * math.cos(1 / x)


R503["wiggle_x"] = [1 / (2 * k * math.pi) for k in (1, 2, 3)]
R503["wiggle_d"] = [-1, -1, -1]

# 四、極值與 Rolle（A504）
R504 = dict(p_max=(-1, 2), p_min=(1, -2), sup=18, rolle_c=1 / math.sqrt(3), rolle_M=2 / (3 * math.sqrt(3)))

# 五、均值定理（A505）
MVT_C = 2 / math.sqrt(3)


def theta_exp(h):
    return math.log((math.exp(h) - 1) / h) / h


R505 = dict(chord=Fr(4), c=MVT_C, theta_sq=Fr(1, 2), theta_exp={1: theta_exp(1.0), Fr(1, 10): theta_exp(0.1), Fr(1, 100): theta_exp(0.01)},
            ex512_ratio=Fr(0), ex512_c=(3 + math.sqrt(33)) / 12, circ_t=math.pi / 4)


def ex512_f(x):
    return 3 * x ** 4 - 2 * x ** 3 - x ** 2 + 1


def ex512_g(x):
    return 4 * x ** 3 - 3 * x ** 2 - 2 * x


# 六、導數的介值定理（A506）
def h2(x):
    return 0.0 if x == 0 else x * x * math.sin(1 / x)


def h2_d(x):
    return 0.0 if x == 0 else 2 * x * math.sin(1 / x) - math.cos(1 / x)


R506 = dict(h2_x=[1 / (k * math.pi) for k in range(1, 7)], h2_d=[(-1) ** (k + 1) for k in range(1, 7)],
            darboux=dict(a=0, b=2, fa=0, fb=4, chord=2, c=1, x=Fr(1, 2)))

DIFF_ROWS = [("sq", r"x^2"), ("abs", r"\lvert x\rvert"), ("cbrt", r"x^{1/3}"), ("sin_inv", r"\sin\tfrac1x"),
             ("xsin", r"x\sin\tfrac1x"), ("x2sin", r"x^2\sin\tfrac1x"), ("flat", r"e^{-1/x^2}")]
DIFF_COLS = [("cont", "在 0 連續"), ("deriv", r"f'(0)"), ("dcont", "f' 在 0 連續")]
DIFF_BOARD = {   # (state, 理由 TeX)；state：yes／no／inf（f'(0) = +∞）／na（不適用）。x ≠ 0 的式子在 0 補 0（e^{−1/x²} 也補 0）
    ("sq", "cont"): ("yes", r"x^2\to0"), ("sq", "deriv"): ("yes", r"f'(0)=0"), ("sq", "dcont"): ("yes", r"f'(x)=2x"),
    ("abs", "cont"): ("yes", r"\lvert x\rvert\to0"), ("abs", "deriv"): ("no", r"f'_-(0)=-1,\ f'_+(0)=1"), ("abs", "dcont"): ("na", r"f'(0)\ \text{does not exist}"),
    ("cbrt", "cont"): ("yes", r"x^{1/3}\to0"), ("cbrt", "deriv"): ("inf", r"\frac{h^{1/3}}{h}=h^{-2/3}\to+\infty"), ("cbrt", "dcont"): ("na", r"f'(0)=+\infty"),
    ("sin_inv", "cont"): ("no", r"\sin\tfrac1x=1\ \text{at}\ x=\tfrac{1}{\pi/2+2k\pi}"), ("sin_inv", "deriv"): ("no", r"\text{Thm 5.3}"),
    ("sin_inv", "dcont"): ("na", r"f'(0)\ \text{does not exist}"),
    ("xsin", "cont"): ("yes", r"\lvert x\sin\tfrac1x\rvert\le\lvert x\rvert"), ("xsin", "deriv"): ("no", r"\frac{f(h)}{h}=\sin\tfrac1h"),
    ("xsin", "dcont"): ("na", r"f'(0)\ \text{does not exist}"),
    ("x2sin", "cont"): ("yes", r"\lvert x^2\sin\tfrac1x\rvert\le x^2"), ("x2sin", "deriv"): ("yes", r"\lvert h\sin\tfrac1h\rvert\le\lvert h\rvert\to0"),
    ("x2sin", "dcont"): ("no", r"f'(x)=2x\sin\tfrac1x-\cos\tfrac1x"),
    ("flat", "cont"): ("yes", r"e^{-1/x^2}\to0"), ("flat", "deriv"): ("yes", r"f^{(n)}(0)=0"), ("flat", "dcont"): ("yes", r"f'(x)=\tfrac{2}{x^3}e^{-1/x^2}\to0"),
}
DIFF_STAGES = {"A501": [(r, c) for r in ("sq", "abs") for c, _ in DIFF_COLS],
               "A503": [("cbrt", c) for c, _ in DIFF_COLS],
               "A506": [(r, c) for r in ("sin_inv", "xsin", "x2sin") for c, _ in DIFF_COLS],
               "A507": [("flat", c) for c, _ in DIFF_COLS]}

# 七、Taylor（A507）
E = math.e
TAYLOR_E = [sum(Fr(1, math.factorial(k)) for k in range(n)) for n in range(1, 7)]
TAYLOR_X1 = [math.log(math.factorial(n) * (E - float(P))) for n, P in enumerate(TAYLOR_E, 1)]


def sin_taylor(x, deg):
    return sum((-1) ** j * x ** (2 * j + 1) / math.factorial(2 * j + 1) for j in range(deg // 2 + 1))


SIN_DEGS = [1, 3, 5, 7, 9]


def flat(x):
    return 0.0 if x == 0 else math.exp(-1 / (x * x))


R507 = dict(P=TAYLOR_E, x1=TAYLOR_X1, err=[E - float(P) for P in TAYLOR_E], bound=[E / math.factorial(n) for n in range(1, 7)],
            sin_err={d: abs(sin_taylor(math.pi, d) - 0.0) for d in SIN_DEGS},
            flat={Fr(1): math.exp(-1), Fr(1, 2): math.exp(-4), Fr(1, 5): math.exp(-25)})

# 八、向量值、偏導數、複變數（A508）


def f514(x, y):
    return x + y if (x == 0 or y == 0) else 1


def u_ex(x, y):
    return 0.0 if x == y == 0 else (x ** 3 - y ** 3) / (x * x + y * y)


def v_ex(x, y):
    return 0.0 if x == y == 0 else (x ** 3 + y ** 3) / (x * x + y * y)


def ex_quot(z):
    """書上例子 f = u + iv 在 0 的差商 f(z)/z。"""
    return complex(u_ex(z.real, z.imag), v_ex(z.real, z.imag)) / z


R508 = dict(circle_gap=0, speed=1, D514=(1, 1), diag_lim=1, sq_c=complex(1, 1), sq_partials=dict(D1u=2, D2u=-2, D1v=2, D2v=2), sq_deriv=complex(2, 2),
            ex_partials=dict(D1u=1, D2u=-1, D1v=1, D2v=1), ex_axis=complex(1, 1), ex_diag=complex(0.5, 0.5))


def card_values(code):
    table = {"A501": dict(R501, board=DIFF_STAGES["A501"]), "A502": dict(R502), "A503": dict(R503, fig52=FIG52, board=DIFF_STAGES["A503"]),
             "A504": dict(R504), "A505": dict(R505), "A506": dict(R506, board=DIFF_STAGES["A506"]),
             "A507": dict(R507, board=DIFF_STAGES["A507"]), "A508": dict(R508)}
    return table[code]


def _num_deriv(f, x, h=1e-6):
    return (f(x + h) - f(x - h)) / (2 * h)


def check():
    import sympy as sp

    X, Y, H = sp.symbols("x y h", real=True)
    # 一、定義（第二法：sympy 的極限與化簡）
    assert R501["slopes"] == [Fr(3), Fr(5, 2), Fr(21, 10), Fr(201, 100)]
    assert all(s == R501["fstar"](x) for s, x in zip(R501["slopes"], R501["xs"]))
    assert sp.limit((X ** 2 - 1) / (X - 1), X, 1) == 2 and sp.cancel((X ** 2 - 1) / (X - 1)) == X + 1
    d = R501["fig51"]
    assert d["x"] ** 2 - 1 == d["df"] and 2 * (d["x"] - 1) == d["lin"] and d["df"] - d["lin"] == d["gap"] == (d["x"] - 1) ** 2
    for h, s in R501["abs_slopes"].items():
        assert sec_slope(abs, Fr(0), h) == s
    assert [str(sp.diff(X ** 3, X, k)).replace("**", "^").replace("*", "") for k in range(5)] == R501["higher"]

    # 二、四則與連鎖律
    lhs, rhs = _prod_identity(R502["x"])
    assert lhs == rhs == R502["lhs"] == 31
    assert sp.diff(X ** 2 * X ** 3, X).subs(X, 1) == R502["prod"] and sp.diff(X ** 2 / X ** 3, X).subs(X, 1) == R502["quot"]
    assert 1 * 3 + 2 * 1 == R502["prod"] and Fr(1 * 2 - 1 * 3, 1) == R502["quot"]
    assert sp.diff((X ** 2 + 1) ** 3, X).subs(X, 1) == R502["chain"]["val"] == R502["chain"]["gp"] * R502["chain"]["fp"]
    lb = sum(sp.binomial(2, k) * sp.diff(X ** 2, X, k) * sp.diff(X ** 3, X, 2 - k) for k in range(3))
    assert sp.expand(lb) == sp.diff(X ** 5, X, 2) == 20 * X ** 3 and [sp.binomial(2, k) for k in range(3)] == R502["leibniz"]

    # 三、單側與無窮導數
    for h, q in zip(R503["cbrt_h"], R503["cbrt_q"]):
        assert abs(float(h) ** (1 / 3) / float(h) - q) < 1e-9 and Fr(1) / h == Fr(q) ** 3 / Fr(q) ** 3 * (Fr(1) / h) and Fr(q) ** 3 == (Fr(1) / h) ** 2
    for h, q in zip(R503["sqrt_h"], R503["sqrt_q"]):
        assert Fr(q) ** 2 == 1 / h
    assert sp.limit(sp.cbrt(X) / X, X, 0, "+") == sp.oo
    for x in R503["wiggle_x"]:
        assert abs(wiggle_d(x) + 1) < 1e-9 and abs(_num_deriv(wiggle, x, 1e-8) + 1) < 1e-4
    assert abs(sec_slope(wiggle, 0.0, 1e-7) - 1) < 1e-6

    # 四、極值與 Rolle
    p = X ** 3 - 3 * X
    assert sorted(sp.solve(sp.diff(p, X), X)) == [-1, 1] and p.subs(X, -1) == 2 and p.subs(X, 1) == -2 and p.subs(X, 3) == 18
    g = np.linspace(-3 + 1e-9, 3 - 1e-9, 600001)
    assert np.max(g ** 3 - 3 * g) < 18
    assert sorted(sp.solve(sp.diff(X ** 3 - X, X), X)) == [-1 / sp.sqrt(3), 1 / sp.sqrt(3)]
    assert abs(R504["rolle_c"] - 0.5773502692) < 1e-9 and abs(R504["rolle_M"] - 0.3849001795) < 1e-9

    # 五、均值定理
    assert sp.solve(sp.Eq(3 * X ** 2, 4), X) == [-2 / sp.sqrt(3), 2 / sp.sqrt(3)] and abs(MVT_C - 1.1547005384) < 1e-9
    for h, th in R505["theta_exp"].items():
        hh = float(h)
        assert abs(math.exp(hh * th) - (math.exp(hh) - 1) / hh) < 1e-12 and 0 < th < 1      # 第二法：代回均值公式
    assert abs(R505["theta_exp"][1] - 0.5413248546) < 1e-9 and abs(R505["theta_exp"][Fr(1, 10)] - 0.5041663) < 1e-6
    assert sp.limit(sp.log((sp.exp(H) - 1) / H) / H, H, 0) == sp.Rational(1, 2)
    xx = sp.symbols("xx", positive=True)
    th_cube = sp.solve(sp.Eq(((xx + H) ** 3 - xx ** 3) / H, 3 * (xx + sp.Symbol("t") * H) ** 2), sp.Symbol("t"))
    assert any(sp.limit(t, H, 0) == sp.Rational(1, 2) for t in th_cube)
    F, G = 3 * X ** 4 - 2 * X ** 3 - X ** 2 + 1, 4 * X ** 3 - 3 * X ** 2 - 2 * X
    assert F.subs(X, 1) - F.subs(X, 0) == 0 and G.subs(X, 1) - G.subs(X, 0) == -1
    assert sp.cancel(sp.diff(F, X) / sp.diff(G, X)) == X
    roots = [r for r in sp.solve(sp.diff(F, X), X) if 0 < r < 1]
    assert len(roots) == 1 and abs(float(roots[0]) - R505["ex512_c"]) < 1e-12 and sp.diff(G, X).subs(X, roots[0]).simplify() == 0
    assert abs(math.sin(R505["circ_t"]) / (-math.cos(R505["circ_t"])) * -1 - 1) < 1e-12   # 切線斜率 dy/dx = cos t/(−sin t) = −1

    # 六、導數的介值定理
    for x, s in zip(R506["h2_x"], R506["h2_d"]):
        assert abs(h2_d(x) - s) < 1e-9 and abs(_num_deriv(h2, x, 1e-9) - s) < 1e-4
    assert abs(sec_slope(h2, 0.0, 1e-6)) < 1e-5
    assert sp.diff(X ** 2 * sp.sin(1 / X), X) == 2 * X * sp.sin(1 / X) - sp.cos(1 / X)
    dz = R506["darboux"]
    assert dz["fb"] == dz["b"] ** 2 and Fr(dz["fb"] - dz["fa"], dz["b"] - dz["a"]) == dz["chord"] and 2 * dz["x"] == dz["c"]
    assert set(DIFF_BOARD) == {(r, c) for r, _ in DIFF_ROWS for c, _ in DIFF_COLS}
    assert sorted(sum(DIFF_STAGES.values(), [])) == sorted(DIFF_BOARD)
    for (r, c), (s, _) in DIFF_BOARD.items():
        assert s in ("yes", "no", "inf", "na")

    # 七、Taylor
    assert TAYLOR_E == [Fr(1), Fr(2), Fr(5, 2), Fr(8, 3), Fr(65, 24), Fr(163, 60)]
    for n, P in enumerate(TAYLOR_E, 1):
        assert sp.series(sp.exp(X), X, 0, n).removeO().subs(X, 1) == sp.Rational(P.numerator, P.denominator)
        x1 = TAYLOR_X1[n - 1]
        assert 0 < x1 < 1 and abs(float(P) + math.exp(x1) / math.factorial(n) - E) < 1e-12
        assert R507["err"][n - 1] < R507["bound"][n - 1]
    assert [round(v, 4) for v in TAYLOR_X1] == [0.5413, 0.3623, 0.2698, 0.2141, 0.1772, 0.1509]
    for d in SIN_DEGS:
        s = sp.series(sp.sin(X), X, 0, d + 1).removeO()
        assert abs(float(s.subs(X, sp.pi)) - sin_taylor(math.pi, d)) < 1e-12
    assert abs(R507["sin_err"][9] - 0.0069) < 1e-4 and R507["sin_err"][1] > 3
    assert abs(R507["flat"][Fr(1, 5)] - 1.3887943864964e-11) < 1e-22
    fl = sp.exp(-1 / X ** 2)
    for n in range(1, 4):
        assert sp.limit(sp.diff(fl, X, n), X, 0) == 0

    # 八、向量值、偏導、複變數
    assert R508["circle_gap"] == 0 and abs(math.hypot(-math.sin(0.7), math.cos(0.7)) - 1) < 1e-15
    assert sec_slope(lambda x: f514(x, 0), 0, 1e-3) == 1 and sec_slope(lambda y: f514(0, y), 0, Fr(1, 1000)) == 1 and f514(0.1, 0.1) == 1
    U, V = X ** 2 - Y ** 2, 2 * X * Y
    at = {X: 1, Y: 1}
    assert (sp.diff(U, X).subs(at), sp.diff(U, Y).subs(at), sp.diff(V, X).subs(at), sp.diff(V, Y).subs(at)) == (2, -2, 2, 2)
    assert abs(_num_deriv(lambda t: (complex(1, 1) + t) ** 2, 0).real - 2) < 1e-6
    hq = 1e-7
    part = dict(D1u=u_ex(hq, 0) / hq, D2u=u_ex(0, hq) / hq, D1v=v_ex(hq, 0) / hq, D2v=v_ex(0, hq) / hq)
    assert all(abs(part[k] - R508["ex_partials"][k]) < 1e-9 for k in part)
    assert R508["ex_partials"]["D1u"] == R508["ex_partials"]["D2v"] and R508["ex_partials"]["D1v"] == -R508["ex_partials"]["D2u"]
    for t in (0.1, 0.01, -0.3):
        assert abs(ex_quot(complex(0, t)) - R508["ex_axis"]) < 1e-12 and abs(ex_quot(complex(t, t)) - R508["ex_diag"]) < 1e-12
    uu = (X ** 3 - Y ** 3) / (X ** 2 + Y ** 2)
    assert sp.simplify(uu.subs(Y, X) / X) == 0 and sp.simplify(((X ** 3 + Y ** 3) / (X ** 2 + Y ** 2)).subs(Y, X)) == X
    z = complex(0.3, -0.8)
    assert abs((cmath.exp(z + 1e-7) - cmath.exp(z - 1e-7)) / 2e-7 - cmath.exp(z)) < 1e-7
    for code in ("A501", "A502", "A503", "A504", "A505", "A506", "A507", "A508"):
        card_values(code)
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "derivatives_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    assert S["slopes"] == [str(s) for s in R501["slopes"]] and S["lim_sq"] == "2"
    assert S["higher"] == ["x^3", "3*x^2", "6*x", "6", "0"]
    assert S["prod"] == "5" and S["quot"] == "-1" and S["chain"] == "24" and S["leibniz"] == "20*x^3"
    assert S["cbrt_right"] == "+Infinity" and S["abs_sides"] == ["-1", "1"]
    assert S["wiggle_d"] == ["-1", "-1", "-1"]
    assert S["p_crit"] == ["-1", "1"] and S["p_vals"] == ["2", "-2"]
    assert abs(S["rolle_c"] - R504["rolle_c"]) < 1e-12 and abs(S["mvt_c"] - MVT_C) < 1e-12
    assert all(abs(S["theta_exp"][i] - v) < 1e-10 for i, v in enumerate(R505["theta_exp"].values()))
    assert S["theta_exp_lim"] == "1/2" and S["theta_cube_lim"] == "1/2"
    assert S["ex512_ratio"] == "0" and S["ex512_quot"] == "x" and abs(S["ex512_c"] - R505["ex512_c"]) < 1e-12
    assert S["h2_d"] == [str(s) for s in R506["h2_d"]]
    assert S["taylor_e"] == [str(P) for P in TAYLOR_E] and all(abs(a - b) < 1e-12 for a, b in zip(S["taylor_x1"], TAYLOR_X1))
    assert S["sin_taylor9"] == "1/362880*x^9 - 1/5040*x^7 + 1/120*x^5 - 1/6*x^3 + x"
    assert S["flat_dlim"] == ["0", "0", "0"]
    assert S["sq_partials"] == ["2", "-2", "2", "2"] and S["sq_deriv"] == "2*I + 2"
    assert S["ex_partials"] == ["1", "-1", "1", "1"] and S["ex_axis"] == "I + 1" and S["ex_diag"] == "1/2*I + 1/2"
    assert S["exp_cr"] is True
    return True


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_deriv：定義、四則與連鎖律、單側導數、極值與 Rolle、均值定理、導數的介值定理、Taylor、向量值與複變數全部驗證通過"
          + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_deriv_sage.json）"))
