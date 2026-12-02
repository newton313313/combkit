"""
lebesgue_integral.py（由 apostol_ma 的 codes\\utils\\ma_lebesgue.py 同步）—— Apostol《Mathematical Analysis》第 10 章 The Lebesgue Integral 的數學（場景記作 LB：from combkit import lebesgue_integral as LB）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。純 Python：fractions、math、mpmath、scipy；
check() 的第二法用 sympy、mpmath 的另一種算法或封閉式；最後讀 sage_check\\ma_lebesgue_sage.json 和 SageMath 10.9 的結果比對。）

共用工具
    quad(f, a, b, points=None)：scipy 數值積分；step_lower(f, a, b, N, decreasing=False)：[a, b] 的 N 等分上「下方」階梯函數的值與積分

一、階梯函數與上函數（§10.1–10.4，A1001）
    R1001：x² 在 [0, 1] 的 N 等分下方階梯 ∫ = (N − 1)(2N − 1)/(6N²)（N = 2, 4, 8, 16, 1024）→ 1/3；
           1/√x 在 (0, 1]：右端點值的階梯 ∫ = N^{−1/2} Σ_{j≤N} j^{−1/2}（N = 2, 4, 16, 256, 4096）→ 2（上函數，函數本身無界）；定理 10.2：χ_[0,1/n] ↘ 0 a.e.，∫ = 1/n
二、Lebesgue 可積、幾乎處處（§10.5–10.8，A1002）
    R1002：sin 在 [0, 2π]：∫f⁺ = 2、∫f⁻ = 2、∫f = 0、∫|f| = 4；Dirichlet 函數 = 0 a.e. ⇒ ∫ = 0；有理數的覆蓋總長 ε（第 7 章回收）
三、Levi 單調收斂定理（§10.9，A1003）
    R1003：例 1 x^s（s = −1/2）在 [1/n, 1] 截斷：∫ = (1 − n^{−(s+1)})/(s + 1) → 2；s = −0.9 → 10；Levi 級數（非書上）∫_0^1 (−log x)/(1 − x) = Σ1/n² = π²/6
四、控制收斂定理（§10.10–10.11，A1004）
    R1004：(1 − x/n)^n 在 [0, n]：∫ = n/(n + 1) → 1 = ∫e^{−x}（被 e^{−x} 控制）；反例：尖峰 nχ_(1/n,2/n) 與滑動方塊 χ_[n,n+1] 的 ∫ 恆 1、極限 0（沒有可積的控制函數）；
           有界收斂（定理 10.29）：x^n 在 [0, 1]
五、無界區間與瑕積分（§10.12–10.13、習題 10.9，A1005）
    R1005：∫ 1/(1 + x²) = π；例 2：(−1)^n/n 階梯的 ∫_0^b → −log 2、∫_0^n |f| = H_n → ∞；Cauchy 主值 ∫_{−b}^b x = 0；
           sin x / x：∫_0^b（b = 10, 100, 1000）→ π/2，∫_0^{nπ} |sin x / x| ≈ (2/π) log n → ∞
六、Gamma 與 zeta（§10.13 例 1–4，A1006）
    R1006：Γ(1/2) = √π、Γ(1) = Γ(2) = 1、Γ(5) = 24、Γ(5/2) = 3√π/4；Γ(y + 1) = yΓ(y)；ζ(s)Γ(s) = ∫ x^{s−1}/(e^x − 1)：s = 2 → π²/6、s = 4 → π⁴/15
七、可測函數、積分定義的函數的連續性（§10.14–10.15，A1007）
    R1007：F(y) = ∫_0^∞ e^{−xy} sin x / x = π/2 − arctan y（y = 0.5, 1, 2, 10）→ 0；Γ 在 y = 1 附近連續
八、積分號下微分（§10.16，A1008）
    R1008：Γ'(1) = −γ、Γ'(2) = 1 − γ；∫_0^∞ e^{−xy} sin x = 1/(1 + y²)；F'(y) = −1/(1 + y²)；例 3：g_n(0) = Si(n) → π/2
九、交換積分次序、可測集（§10.17–10.19，A1009）
    R1009：定理 10.40 的例子（非書上）：k = e^{−xy}、f = e^{−x} 在 [0, ∞)、g = 1 在 [0, 1]：兩種次序都 = log 2；
           [0, 1) = ⊔ [1 − 2^{1−k}, 1 − 2^{−k})：測度 2^{−k} 加起來 1；Cantor 集測度 0；胖 Cantor 集（每層挖中間 1/4^n）測度 1/2（非書上）
十、L² 與 Riesz–Fischer（§10.20–10.25，A1010）
    R1010：x^{−1/2} ∈ L、∉ L²；1/x 在 [1, ∞) ∈ L²、∉ L；Cauchy–Schwarz：f = x、g = x² 在 [0, 1]：1/4 ≤ 1/√15；
           f_n = Σ_{k≤n} sin(kx)/k 在 [0, 2π]：‖f_m − f_n‖² = π Σ_{n<k≤m} 1/k²（Cauchy）→ (π − x)/2，‖·‖² = π³/6

主線：「可積嗎」記分板 LB_ROWS／LB_COLS／LB_BOARD／LB_STAGES（8 個函數 × 瑕積分 ∫f、瑕積分 ∫|f|、Lebesgue、L²）
card_values(code) 回傳該幕要用的數字；check() 用第二法逐項核對，再和 Sage 的 json 比對。
"""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import mpmath
import numpy as np
from scipy.integrate import quad as _quad

mpmath.mp.dps = 30
SAGE_DIR = Path(__file__).resolve().parent / "data"
PI = math.pi
GAMMA_E = float(mpmath.euler)
LOG2 = math.log(2)


def quad(f, a, b, points=None):
    return _quad(f, a, b, limit=500, points=points)[0]


def step_lower(f, a, b, N, decreasing=False):
    """[a, b] 的 N 等分；每段取下方的值（遞增函數取左端、遞減函數取右端）。回傳 (每段的值, 積分)。"""
    h = (b - a) / N
    vals = [f(a + (k + (1 if decreasing else 0)) * h) for k in range(N)]
    return vals, sum(vals) * h


# =============================================================================
# 一、階梯函數與上函數（A1001）
# =============================================================================
def _r1001():
    sq = {N: Fr((N - 1) * (2 * N - 1), 6 * N * N) for N in (2, 4, 8, 16, 1024)}
    rs = {N: math.fsum(1 / math.sqrt(j) for j in range(1, N + 1)) / math.sqrt(N) for N in (2, 4, 16, 256, 4096)}
    return dict(sq=sq, sq_lim=Fr(1, 3), rsqrt=rs, rsqrt_lim=2.0, decr={n: Fr(1, n) for n in (1, 2, 5, 10, 100)})


R1001 = _r1001()


# =============================================================================
# 二、Lebesgue 可積、幾乎處處（A1002）
# =============================================================================
def _r1002():
    return dict(sin_pos=2.0, sin_neg=2.0, sin_int=0.0, sin_abs=4.0, dirichlet=0, cover={k: Fr(1, 2 ** k) for k in range(1, 6)})


R1002 = _r1002()


# =============================================================================
# 三、Levi（A1003）
# =============================================================================
def trunc_int(s, n):
    return (1 - n ** (-(s + 1))) / (s + 1)


def _r1003():
    t_half = {n: trunc_int(-0.5, n) for n in (2, 10, 100, 10 ** 4)}
    t_09 = {n: trunc_int(-0.9, n) for n in (10, 10 ** 4, 10 ** 10)}
    levi = {N: math.fsum(1 / k ** 2 for k in range(1, N + 1)) for N in (1, 2, 5, 10, 100)}     # ∫_0^1 x^{k-1}(−log x) = 1/k²
    return dict(t_half=t_half, t_half_lim=2.0, t_09=t_09, t_09_lim=10.0, levi=levi, levi_lim=PI ** 2 / 6)


R1003 = _r1003()


# =============================================================================
# 四、控制收斂（A1004）
# =============================================================================
def dct_seq(n):
    return lambda x: (1 - x / n) ** n if 0 <= x <= n else 0.0


def _r1004():
    ints = {n: Fr(n, n + 1) for n in (1, 2, 5, 10, 100)}
    return dict(dct_int=ints, dct_lim=1, spike_int=1, slide_int=1, xn_int={n: Fr(1, n + 1) for n in (1, 5, 20)})


R1004 = _r1004()


# =============================================================================
# 五、無界區間與瑕積分（A1005）
# =============================================================================
def altstep(x):
    n = math.floor(x) + 1
    return (-1) ** n / n


def altstep_int(b):
    m = math.floor(b)
    return math.fsum((-1) ** n / n for n in range(1, m + 1)) + (b - m) * (-1) ** (m + 1) / (m + 1)


def si(x):
    return float(mpmath.si(x))


def abs_sinc_int(n):
    """∫_0^{nπ} |sin x / x| dx（一段一段 [kπ, (k + 1)π] 積）。"""
    return math.fsum(quad(lambda t: abs(math.sin(t) / t) if t else 1.0, k * PI, (k + 1) * PI) for k in range(n))


def _r1005():
    arct = {b: 2 * math.atan(b) for b in (1, 10, 100)}
    alt = {b: altstep_int(b) for b in (10, 100, 1000, 10.5)}
    alt_abs = {n: math.fsum(1 / k for k in range(1, n + 1)) for n in (10, 100, 1000)}
    sinc = {b: si(b) for b in (10, 100, 1000)}
    sinc_abs = {n: abs_sinc_int(n) for n in (10, 100)}
    return dict(arctan=arct, arctan_lim=PI, alt=alt, alt_lim=-LOG2, alt_abs=alt_abs, pv=0, sinc=sinc, sinc_lim=PI / 2,
                sinc_abs=sinc_abs, sinc_abs_rate=2 / PI * math.log(10))


R1005 = _r1005()


# =============================================================================
# 六、Gamma 與 zeta（A1006）
# =============================================================================
def _r1006():
    g = {"1/2": math.sqrt(PI), "1": 1.0, "2": 1.0, "5": 24.0, "5/2": 0.75 * math.sqrt(PI)}
    zg = {2: PI ** 2 / 6, 4: PI ** 4 / 15}
    zg_num = {s: quad(lambda x: x ** (s - 1) / math.expm1(x) if x > 0 else (1.0 if s == 1 else 0.0), 0, 60) for s in (2, 4)}
    zg_sum = {s: {N: math.gamma(s) * math.fsum(n ** -s for n in range(1, N + 1)) for N in (1, 2, 5, 50)} for s in (2, 4)}
    return dict(gamma=g, zg=zg, zg_num=zg_num, zg_sum=zg_sum)


R1006 = _r1006()


# =============================================================================
# 七、可測函數、連續性（A1007）
# =============================================================================
def F_sinc(y):
    return PI / 2 - math.atan(y)


def _r1007():
    F = {y: F_sinc(y) for y in (0.5, 1, 2, 10)}
    F_num = {y: quad(lambda x: math.exp(-x * y) * (math.sin(x) / x if x else 1.0), 0, 60 / y + 60) for y in (0.5, 1, 2, 10)}
    gam = {y: math.gamma(y) for y in (0.9, 0.99, 1.0, 1.01, 1.1)}
    return dict(F=F, F_num=F_num, gamma_near1=gam)


R1007 = _r1007()


# =============================================================================
# 八、積分號下微分（A1008）
# =============================================================================
def _r1008():
    d1 = quad(lambda x: math.exp(-x) * math.log(x), 0, 60, points=[1])
    d2 = quad(lambda x: math.exp(-x) * x * math.log(x), 0, 60, points=[1])
    lap = {y: 1 / (1 + y * y) for y in (0.5, 1, 2)}
    lap_num = {y: quad(lambda x: math.exp(-x * y) * math.sin(x), 0, 80 / y) for y in (0.5, 1, 2)}
    gn0 = {n: si(n) for n in (1, 10, 100, 1000)}
    return dict(dgamma1=d1, dgamma1_exact=-GAMMA_E, dgamma2=d2, dgamma2_exact=1 - GAMMA_E, lap=lap, lap_num=lap_num, gn0=gn0, sinc_lim=PI / 2)


R1008 = _r1008()


# =============================================================================
# 九、交換積分次序、可測集（A1009）
# =============================================================================
def _r1009():
    inner_x = lambda y: 1 / (1 + y)                                    # noqa: E731  ∫_0^∞ e^{−x}e^{−xy} dx
    order1 = quad(inner_x, 0, 1)
    order2 = quad(lambda x: math.exp(-x) * (-math.expm1(-x)) / x if x else 1.0, 0, 60)
    pieces = [Fr(1, 2 ** k) for k in range(1, 11)]
    cantor_removed = [Fr(2 ** (n - 1), 3 ** n) for n in range(1, 11)]
    fat_removed = [Fr(2 ** (n - 1), 4 ** n) for n in range(1, 11)]
    return dict(order1=order1, order2=order2, order_exact=LOG2, pieces=pieces, pieces_sum=sum(pieces, Fr(0)),
                cantor_removed=cantor_removed, cantor_left={n: 1 - sum(cantor_removed[:n], Fr(0)) for n in (1, 2, 3, 5, 10)},
                fat_removed=fat_removed, fat_left={n: 1 - sum(fat_removed[:n], Fr(0)) for n in (1, 2, 3, 5, 10)}, fat_lim=Fr(1, 2))


R1009 = _r1009()


# =============================================================================
# 十、L² 與 Riesz–Fischer（A1010）
# =============================================================================
def saw_partial(n):
    return lambda x: math.fsum(math.sin(k * x) / k for k in range(1, n + 1))


def _r1010():
    log_div = {eps: math.log(1 / eps) for eps in (1e-2, 1e-4, 1e-8)}       # ∫_ε^1 (x^{−1/2})² = log(1/ε)
    inv_L = {b: math.log(b) for b in (10, 100, 10 ** 4)}                    # ∫_1^b 1/x
    inv_L2 = {b: 1 - 1 / b for b in (10, 100, 10 ** 4)}                     # ∫_1^b 1/x²
    cs = (Fr(1, 4), 1 / math.sqrt(15))
    cauchy = {(n, m): PI * math.fsum(1 / k ** 2 for k in range(n + 1, m + 1)) for n, m in ((1, 2), (5, 10), (10, 20), (50, 100))}
    tail = {n: PI * (PI ** 2 / 6 - math.fsum(1 / k ** 2 for k in range(1, n + 1))) for n in (1, 5, 10, 50)}
    return dict(x_half_L=2.0, log_div=log_div, inv_L=inv_L, inv_L2=inv_L2, cs=cs, cauchy=cauchy, tail=tail, lim_norm2=PI ** 3 / 6)


R1010 = _r1010()


# =============================================================================
# 主線：「可積嗎」記分板
# =============================================================================
LB_ROWS = [("dirichlet", r"\chi_{\mathbf Q}\ \text{on }[0,1]"), ("xs", r"x^{-1/2}\ \text{on }(0,1]"), ("arctan", r"1/(1+x^2)\ \text{on }\mathbf R"),
           ("altstep", r"(-1)^n/n\ \text{steps}"), ("sinc", r"\sin x/x\ \text{on }[0,\infty)"), ("invx", r"1/x\ \text{on }[1,\infty)"),
           ("gamma", r"e^{-x}x^{-1/2}\ \text{on }(0,\infty)"), ("zeta", r"x/(e^x-1)\ \text{on }(0,\infty)")]
LB_COLS = [("imp", (("瑕積分 ", "$\\int f$"),)), ("impabs", (("瑕積分 ", "$\\int\\lvert f\\rvert$"),)), ("leb", (("Lebesgue",),)),
           ("l2", (("$L^2$",),))]
Y, N_, NA = "yes", "no", "na"
LB_BOARD = {
    ("dirichlet", "imp"): (N_, r"\text{not Riemann on }[0,1]"), ("dirichlet", "impabs"): (N_, r"\text{not Riemann}"),
    ("dirichlet", "leb"): (Y, r"=0\text{ a.e.}\Rightarrow\int=0"), ("dirichlet", "l2"): (Y, r"f^2=f"),
    ("xs", "imp"): (Y, r"=2"), ("xs", "impabs"): (Y, r"=2"), ("xs", "leb"): (Y, r"\text{Levi: }=2"), ("xs", "l2"): (N_, r"\int_0^1\tfrac{dx}x=\infty"),
    ("arctan", "imp"): (Y, r"=\pi"), ("arctan", "impabs"): (Y, r"=\pi"), ("arctan", "leb"): (Y, r"=\pi"), ("arctan", "l2"): (Y, r"\int\tfrac{dx}{(1+x^2)^2}=\tfrac\pi2"),
    ("altstep", "imp"): (Y, r"\to-\log2"), ("altstep", "impabs"): (N_, r"\int_0^n\lvert f\rvert=H_n"), ("altstep", "leb"): (N_, r"\lvert f\rvert\notin L"),
    ("altstep", "l2"): (Y, r"\sum\tfrac1{n^2}<\infty"),
    ("sinc", "imp"): (Y, r"=\tfrac\pi2"), ("sinc", "impabs"): (N_, r"\approx\tfrac2\pi\log n"), ("sinc", "leb"): (N_, r"\text{Exercise 10.9}"),
    ("sinc", "l2"): (Y, r"\int\tfrac{\sin^2x}{x^2}=\tfrac\pi2"),
    ("invx", "imp"): (N_, r"\log b\to\infty"), ("invx", "impabs"): (N_, r"\log b\to\infty"), ("invx", "leb"): (N_, r"\text{not integrable}"), ("invx", "l2"): (Y, r"\int_1^\infty\tfrac{dx}{x^2}=1"),
    ("gamma", "imp"): (Y, r"=\sqrt\pi"), ("gamma", "impabs"): (Y, r"=\sqrt\pi"), ("gamma", "leb"): (Y, r"=\Gamma(\tfrac12)"), ("gamma", "l2"): (N_, r"\tfrac{e^{-2x}}x\text{ near }0"),
    ("zeta", "imp"): (Y, r"=\tfrac{\pi^2}6"), ("zeta", "impabs"): (Y, r"=\tfrac{\pi^2}6"), ("zeta", "leb"): (Y, r"=\zeta(2)\Gamma(2)"),
    ("zeta", "l2"): (Y, r"\int\tfrac{x^2}{(e^x-1)^2}<\infty"),
}
LB_STAGES = {"A1002": [("dirichlet", c) for c in ("imp", "impabs", "leb")],
             "A1003": [("xs", c) for c in ("imp", "impabs", "leb")],
             "A1005": [(r, c) for r in ("arctan", "altstep", "sinc", "invx") for c in ("imp", "impabs", "leb")],
             "A1006": [(r, c) for r in ("gamma", "zeta") for c in ("imp", "impabs", "leb")],
             "A1010": [(r, "l2") for r, _ in LB_ROWS]}
"""A1005 起看得出：瑕積分 ∫|f| 那欄和 Lebesgue 那欄一模一樣（除了 Dirichlet：Lebesgue 比 Riemann 寬）；A1010 填 L² 欄：L² 和 L 互不包含。"""


def card_values(code):
    return {"A1001": R1001, "A1002": R1002, "A1003": R1003, "A1004": R1004, "A1005": R1005, "A1006": R1006, "A1007": R1007,
            "A1008": R1008, "A1009": R1009, "A1010": R1010}[code]


# =============================================================================
# 核對
# =============================================================================
def check():
    import sympy as sp

    x, y = sp.symbols("x y", positive=True)
    N = sp.symbols("N", positive=True, integer=True)
    # A1001
    r = R1001
    for n_, v in r["sq"].items():
        _, s = step_lower(lambda t: Fr(t) ** 2, Fr(0), Fr(1), n_)
        assert s == v
    assert sp.simplify(sp.summation((sp.Symbol("k") / N) ** 2 / N, (sp.Symbol("k"), 0, N - 1)) - (N - 1) * (2 * N - 1) / (6 * N ** 2)) == 0
    for n_, v in r["rsqrt"].items():
        _, s = step_lower(lambda t: 1 / math.sqrt(t), 0.0, 1.0, n_, decreasing=True)
        assert abs(s - v) < 1e-12 and v < 2
    assert abs(r["rsqrt"][4096] - 2) < 0.03 and r["rsqrt"][2] < r["rsqrt"][4] < r["rsqrt"][16]
    # A1002
    assert abs(quad(lambda t: max(math.sin(t), 0), 0, 2 * PI, points=[PI]) - 2) < 1e-12
    assert abs(quad(lambda t: abs(math.sin(t)), 0, 2 * PI, points=[PI]) - 4) < 1e-12
    # A1003
    r = R1003
    for n_, v in r["t_half"].items():
        assert abs(quad(lambda t: t ** -0.5, 1 / n_, 1) - v) < 1e-9
    assert sp.integrate(x ** sp.Rational(-1, 2), (x, 0, 1)) == 2 and sp.integrate(-sp.log(x) / (1 - x), (x, 0, 1)) == sp.pi ** 2 / 6
    assert abs(quad(lambda t: -math.log(t) / (1 - t) if 0 < t < 1 else 1.0, 0, 1) - r["levi_lim"]) < 1e-9
    # A1004
    for n_, v in R1004["dct_int"].items():
        assert abs(quad(dct_seq(n_), 0, n_) - float(v)) < 1e-10
    assert all(abs(dct_seq(200)(t) - math.exp(-t)) < 0.03 for t in np.linspace(0, 10, 50))
    # A1005
    r = R1005
    assert abs(r["arctan"][100] - PI) < 0.03 and abs(r["alt"][1000] + LOG2) < 1e-3
    assert abs(quad(altstep, 0, 10.5, points=list(range(1, 11))) - r["alt"][10.5]) < 1e-10
    assert all(abs(r["alt_abs"][n_] - float(mpmath.harmonic(n_))) < 1e-10 for n_ in r["alt_abs"])
    assert abs(r["sinc"][1000] - PI / 2) < 2e-3 and abs(quad(lambda t: math.sin(t) / t if t else 1.0, 0, 10, points=[PI, 2 * PI, 3 * PI]) - r["sinc"][10]) < 1e-10
    assert abs((r["sinc_abs"][100] - r["sinc_abs"][10]) - 2 / PI * math.log(10)) < 0.01      # 增長率 (2/π) log n（再加常數約 1.84）
    # A1006
    r = R1006
    assert abs(math.gamma(0.5) - r["gamma"]["1/2"]) < 1e-14 and math.gamma(5) == 24 and abs(math.gamma(2.5) - r["gamma"]["5/2"]) < 1e-14
    assert sp.gamma(sp.Rational(1, 2)) == sp.sqrt(sp.pi) and sp.simplify(sp.gamma(y + 1) - y * sp.gamma(y)) == 0
    assert all(abs(r["zg_num"][s] - r["zg"][s]) < 1e-9 for s in (2, 4))
    assert all(abs(r["zg_sum"][s][50] - r["zg"][s]) < 0.03 for s in (2, 4))
    # A1007
    r = R1007
    assert all(abs(r["F"][y_] - r["F_num"][y_]) < 1e-6 for y_ in r["F"])
    assert r["F"][10] < r["F"][2] < r["F"][1] < r["F"][0.5]
    # A1008
    r = R1008
    assert abs(r["dgamma1"] - r["dgamma1_exact"]) < 1e-8 and abs(r["dgamma2"] - r["dgamma2_exact"]) < 1e-8
    assert all(abs(r["lap"][y_] - r["lap_num"][y_]) < 1e-8 for y_ in r["lap"])
    assert abs(float(mpmath.diff(mpmath.gamma, 1)) + GAMMA_E) < 1e-12
    assert abs(r["gn0"][1000] - PI / 2) < 2e-3
    # A1009
    r = R1009
    assert abs(r["order1"] - LOG2) < 1e-12 and abs(r["order2"] - LOG2) < 1e-9
    assert r["pieces_sum"] == 1 - Fr(1, 2 ** 10) and r["cantor_left"][3] == Fr(8, 27) and r["cantor_left"][10] == Fr(2, 3) ** 10
    assert r["fat_left"][1] == Fr(3, 4) and abs(float(r["fat_left"][10]) - 0.5) < 1e-3
    assert sp.summation(2 ** (N - 1) / sp.Integer(4) ** N, (N, 1, sp.oo)) == sp.Rational(1, 2)
    # A1010
    r = R1010
    assert sp.integrate(x * x ** 2, (x, 0, 1)) == sp.Rational(1, 4) and float(r["cs"][0]) <= r["cs"][1]
    assert abs(sp.sqrt(sp.Rational(1, 3) * sp.Rational(1, 5)) - r["cs"][1]) < 1e-15
    for (n_, m_), v in r["cauchy"].items():
        d = lambda t: saw_partial(m_)(t) - saw_partial(n_)(t)                                    # noqa: E731
        assert abs(quad(lambda t: d(t) ** 2, 0, 2 * PI, points=[PI]) - v) < 1e-8
    assert abs(quad(lambda t: ((PI - t) / 2) ** 2, 0, 2 * PI) - r["lim_norm2"]) < 1e-10
    assert abs(quad(lambda t: (saw_partial(10)(t) - (PI - t) / 2) ** 2, 0, 2 * PI, points=[PI]) - r["tail"][10]) < 1e-7
    # 記分板
    assert len(LB_BOARD) == len(LB_ROWS) * len(LB_COLS)
    for row, _ in LB_ROWS:
        if row != "dirichlet":                         # 在緊緻子區間上 Riemann 可積的函數：Lebesgue ⇔ ∫|f| 瑕積分收斂（定理 10.33）
            assert LB_BOARD[(row, "leb")][0] == LB_BOARD[(row, "impabs")][0]
    assert {LB_BOARD[(r_, "leb")][0] for r_, _ in LB_ROWS if LB_BOARD[(r_, "l2")][0] == Y} == {Y, N_}
    assert {LB_BOARD[(r_, "l2")][0] for r_, _ in LB_ROWS if LB_BOARD[(r_, "leb")][0] == Y} == {Y, N_}
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "lebesgue_integral_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    tol = lambda a, b, e=1e-12: abs(a - b) < e      # noqa: E731
    assert S["a1001"]["sq"] == [str(R1001["sq"][n]) for n in (2, 4, 8, 16, 1024)] and S["a1001"]["rsqrt"] == "2"
    assert S["a1003"]["levi"] == "1/6*pi^2" and S["a1003"]["xs"] == "2"
    assert S["a1004"]["dct"] == [str(R1004["dct_int"][n]) for n in (1, 2, 5, 10, 100)]
    assert S["a1005"]["arctan"] == "pi" and S["a1005"]["alt"] == "-log(2)" and S["a1005"]["sinc"] == "1/2*pi"
    assert S["a1006"]["gamma_half"] == "sqrt(pi)" and S["a1006"]["zg2"] == "1/6*pi^2" and S["a1006"]["zg4"] == "1/15*pi^4"
    assert all(tol(S["a1007"]["F"][k], R1007["F"][v], 1e-9) for k, v in (("1/2", 0.5), ("1", 1), ("2", 2), ("10", 10)))
    assert S["a1007"]["F_sym"] == "-1/2*I*log(y + I) + 1/2*I*log(y - I)"           # = arctan(1/y) = π/2 − arctan y（y > 0）
    assert tol(S["a1008"]["dgamma1"], R1008["dgamma1_exact"]) and S["a1008"]["lap"] == "1/(y^2 + 1)"
    assert S["a1009"]["order1"] == "log(2)" and tol(S["a1009"]["order2"], LOG2, 1e-12) and S["a1009"]["fat"] == "1/2"
    assert S["a1010"]["cs"] == ["1/4", "sqrt(1/15)"] and S["a1010"]["saw_norm2"] == "1/6*pi^3" and S["a1010"]["basel"] == "1/6*pi^2"
    assert tol(S["a1010"]["zeta_l2"], R1010_ZL2, 1e-10)
    return True


R1010_ZL2 = quad(lambda t: (t / math.expm1(t)) ** 2 if t > 0 else 1.0, 0, 60)      # ∫ x²/(e^x − 1)² = π²/3 − 2ζ(3)：記分板 zeta 列 L² 欄的理由


if __name__ == "__main__":
    import sys

    if __package__ in (None, ""):
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_lebesgue：階梯函數與上函數、Lebesgue 可積與幾乎處處、Levi、控制收斂、瑕積分、Gamma 與 zeta、可測函數與連續性、積分號下微分、"
          "交換積分次序與可測集、L² 與 Riesz–Fischer 全部驗證通過" + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_lebesgue_sage.json）"))
