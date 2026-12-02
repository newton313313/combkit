"""
fourier_series.py（由 apostol_ma 的 codes\\utils\\ma_fourier.py 同步）—— Apostol《Mathematical Analysis》第 11 章 Fourier Series and Fourier Integrals 的數學（場景記作 FO：from combkit import fourier_series as FO）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。純 Python：math、numpy、mpmath、scipy；
check() 的第二法用 sympy、數值積分或封閉式；最後讀 sage_check\\ma_fourier_sage.json 和 SageMath 10.9 的結果比對。）

共用工具
    quad(f, a, b, points=None, weight=None, wvar=None)：scipy 數值積分；saw(x)、square(x)：鋸齒波 x、方波 sign(x)（在 (−π, π) 上，週期 2π）
    saw_b(n) = 2(−1)^{n+1}/n；square_b(n) = 4/(πn)（n 奇）、0（n 偶）；partial(bfun, n)(x) = Σ_{k≤n} b_k sin kx；fejer(bfun, n)(x) = Σ_{k<n}(1 − k/n) b_k sin kx
    dirichlet_kernel(n)(t)、fejer_kernel(n)(t) = (1/n) sin²(nt/2)/sin²(t/2)

一、正交系與最佳逼近（§11.1–11.4，A1101）
    R1101：鋸齒波 f = x 在 (−π, π)：b_n = 2, −1, 2/3, −1/2, 2/5；‖f‖² = 2π³/3；正規正交係數 c_n = b_n√π；
           誤差 ‖f − s_n‖² = 2π³/3 − 4π Σ_{k≤n} 1/k²（n = 1, 2, 5, 10, 50）；最佳逼近：把 b_1 改成 1.5 的 t_1 誤差多 π(0.5)²
二、Bessel、Parseval、Riesz–Fischer（§11.5–11.6，A1102）
    R1102：Parseval（鋸齒）：(1/π)∫x² = 2π²/3 = Σ b_n² = 4ζ(2) ⇒ ζ(2) = π²/6；方波：(1/π)∫1 = 2 = (16/π²) Σ_{n 奇} 1/n² ⇒ Σ_{n 奇} 1/n² = π²/8；Bessel 部分和
三、Riemann–Lebesgue 引理（§11.7–11.8，A1103）
    R1103：∫_0^1 sin αt = (1 − cos α)/α（α = 10, 100, 1000）→ 0；∫_0^1 sin(αt)/√t ≈ √(π/(2α)) → 0（比較慢）
四、Dirichlet 積分與 Dirichlet 核（§11.9–11.10，A1104）
    R1104：D_n(0) = n + 1/2；∫_0^π D_n = π/2（每個 n）；(2/π)∫_0^δ sin(αt)/t = (2/π)Si(αδ) → 1（δ = 1，α = 1, 10, 100）
五、局部化與收斂判別法（§11.11–11.12，A1105）
    R1105：方波 s_n(π/2) = (4/π) Σ_{k 奇 ≤ n} (−1)^{(k−1)/2}/k → 1；s_n(0) = 0（跳躍點收斂到中點）；鋸齒 s_n(π) = 0；
           Gibbs：方波部分和在 0 附近的最大值 → (2/π)Si(π) = 1.1790（書外）
六、Fejér 定理（§11.13–11.14，A1106）
    R1106：Fejér 核 ≥ 0、(1/(nπ))∫_0^π sin²(nt/2)/sin²(t/2) = 1（(25)）；方波 max σ_n < 1（沒有 Gibbs）對照 max s_n ≈ 1.18；
           逐項積分：∫_0^x sign = |x| = (4/π) Σ_{n 奇} (1 − cos nx)/n²（x = π 時 = π）
七、Weierstrass 逼近、其他形式（§11.15–11.16，A1107）
    R1107：|x| 在 [−1, 1]：照書上的證明做 g(t)，Fejér σ_N 的最大誤差（N = 4, 16, 64）；複數形式 α_n = (a_n − ib_n)/2（鋸齒：i(−1)^n/n）
八、Fourier 積分定理（§11.17–11.18，A1108）
    R1108：e^{−|x|} 的變換 2/(1 + v²)；x = 0 重建 (2/π) arctan α → 1；方波脈衝 χ_[−1,1] 的變換 2 sin v / v；x = 1（跳躍點）重建 (1/π)Si(2α) → 1/2
九、積分變換與摺積（§11.19–11.21，A1109）
    R1109：χ*χ = 三角形 (2 − |x|)₊，∫ = 4 = 2·2；變換 (2 sin v / v)²；e^{−x²}*e^{−x²} = √(π/2) e^{−x²/2}；Beta：B(2, 3) = 1/12、B(1/2, 1/2) = π、B(3, 4) = 1/60
十、Poisson 求和公式（§11.22，A1110）
    R1110：θ(x) = Σ e^{−πn²x}：θ(1/2)、θ(2) 與 θ(x) = θ(1/x)/√x；θ(1) = π^{1/4}/Γ(3/4)；coth 1 = 1 + 2Σ 1/(1 + π²n²)（N = 1, 10, 100 的部分和）

主線：「收斂嗎」記分板 FO_ROWS／FO_COLS／FO_BOARD／FO_STAGES（5 個情境 × Jordan 條件、Dini 條件、s_n 收斂、σ_n 收斂）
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


def quad(f, a, b, points=None, weight=None, wvar=None):
    if weight:
        return _quad(f, a, b, weight=weight, wvar=wvar, limit=400)[0]
    return _quad(f, a, b, limit=500, points=points)[0]


def si(x):
    return float(mpmath.si(x))


def saw(x):
    y = (x + PI) % (2 * PI) - PI
    return 0.0 if abs(abs(y) - PI) < 1e-12 else y


def square(x):
    y = (x + PI) % (2 * PI) - PI
    return 0.0 if abs(y) < 1e-12 or abs(abs(y) - PI) < 1e-12 else (1.0 if y > 0 else -1.0)


def saw_b(n):
    return 2 * (-1) ** (n + 1) / n


def square_b(n):
    return 4 / (PI * n) if n % 2 else 0.0


def partial(bfun, n):
    ks = np.arange(1, n + 1)
    bs = np.array([bfun(k) for k in ks])
    return lambda x: float(np.sum(bs * np.sin(ks * x)))


def fejer(bfun, n):
    ks = np.arange(1, n)
    bs = np.array([bfun(k) * (1 - k / n) for k in ks])
    return lambda x: float(np.sum(bs * np.sin(ks * x))) if n > 1 else 0.0


def dirichlet_kernel(n):
    return lambda t: n + 0.5 if abs(math.sin(t / 2)) < 1e-14 else math.sin((n + 0.5) * t) / (2 * math.sin(t / 2))


def fejer_kernel(n):
    return lambda t: float(n) if abs(math.sin(t / 2)) < 1e-14 else math.sin(n * t / 2) ** 2 / (n * math.sin(t / 2) ** 2)


# =============================================================================
# 一、正交系與最佳逼近（A1101）
# =============================================================================
def _r1101():
    norm2 = 2 * PI ** 3 / 3
    err = {n: norm2 - 4 * PI * math.fsum(1 / k ** 2 for k in range(1, n + 1)) for n in (1, 2, 5, 10, 50)}
    return dict(b=[saw_b(n) for n in range(1, 6)], b_frac=[Fr(2 * (-1) ** (n + 1), n) for n in range(1, 6)], norm2=norm2,
                c=[saw_b(n) * math.sqrt(PI) for n in range(1, 6)], err=err, perturb=(1.5, err[1] + PI * 0.25))


R1101 = _r1101()


# =============================================================================
# 二、Bessel、Parseval（A1102）
# =============================================================================
def _r1102():
    bessel_saw = {n: math.fsum(saw_b(k) ** 2 for k in range(1, n + 1)) for n in (1, 2, 5, 10, 100)}
    bessel_sq = {n: math.fsum(square_b(k) ** 2 for k in range(1, n + 1)) for n in (1, 3, 5, 11, 101)}
    return dict(saw_lhs=2 * PI ** 2 / 3, bessel_saw=bessel_saw, zeta2=PI ** 2 / 6, sq_lhs=2.0, bessel_sq=bessel_sq, odd_sq=PI ** 2 / 8)


R1102 = _r1102()


# =============================================================================
# 三、Riemann–Lebesgue（A1103）
# =============================================================================
def _r1103():
    box = {a: (1 - math.cos(a)) / a for a in (10, 100, 1000)}
    rs = {a: quad(lambda t: 1 / math.sqrt(t) if t > 0 else 0.0, 0, 1, weight="sin", wvar=a) for a in (10, 100, 1000)}
    return dict(box=box, rsqrt=rs, rsqrt_approx={a: math.sqrt(PI / (2 * a)) for a in (10, 100, 1000)})


R1103 = _r1103()


# =============================================================================
# 四、Dirichlet 積分與核（A1104）
# =============================================================================
def _r1104():
    int_D = {n: quad(dirichlet_kernel(n), 0, PI) for n in (1, 2, 5, 10)}
    dint = {a: 2 / PI * si(a) for a in (1, 10, 100)}
    return dict(D0={n: n + 0.5 for n in (1, 2, 5, 10)}, int_D=int_D, int_D_exact=PI / 2, dint=dint)


R1104 = _r1104()


# =============================================================================
# 五、局部化與判別法（A1105）
# =============================================================================
def gibbs_max(n, x1=1.0, m=4001):
    s = partial(square_b, n)
    return max(s(x) for x in np.linspace(1e-6, x1, m))


def _r1105():
    sq_half = {n: partial(square_b, n)(PI / 2) for n in (1, 3, 5, 11, 51, 201)}
    sq_zero = {n: partial(square_b, n)(0.0) for n in (5, 51)}
    saw_pi = {n: partial(saw_b, n)(PI) for n in (5, 51)}
    gm = {n: gibbs_max(n, x1=3 * PI / n if n > 3 else 1.5) for n in (11, 51, 201)}
    return dict(sq_half=sq_half, sq_zero=sq_zero, saw_pi=saw_pi, gibbs=gm, gibbs_lim=2 / PI * si(PI))


R1105 = _r1105()


# =============================================================================
# 六、Fejér（A1106）
# =============================================================================
def _r1106():
    norm = {n: quad(lambda t: math.sin(n * t / 2) ** 2 / math.sin(t / 2) ** 2 if t > 0 else n * n, 0, PI) / (n * PI) for n in (1, 2, 5, 10)}
    xs = np.linspace(1e-4, PI - 1e-4, 4001)
    fmax = {n: max(fejer(square_b, n)(x) for x in xs) for n in (11, 51)}
    smax = {n: gibbs_max(n, x1=3 * PI / n) for n in (11, 51)}
    integ = {x: 4 / PI * math.fsum((1 - math.cos(n * x)) / n ** 2 for n in range(1, 4001, 2)) for x in (1.0, PI / 2, PI)}
    return dict(norm=norm, fejer_max=fmax, partial_max=smax, integ=integ)


R1106 = _r1106()


# =============================================================================
# 七、Weierstrass、其他形式（A1107）
# =============================================================================
def weier_g(f, a, b):
    def g(t):
        t = t % (2 * PI)
        if t < PI:
            return f(a + t * (b - a) / PI)
        return f(a + (2 * PI - t) * (b - a) / PI)
    return g


def cos_coeffs(g, N):
    """g 在 [0, 2π] 對 t = π 對稱（偶函數 g(2π − t) = g(t)）：只有 cos 項。a_k = (1/π)∫_0^{2π} g cos kt。"""
    return [quad(lambda t: g(t) * math.cos(k * t), 0, 2 * PI, points=[PI]) / PI for k in range(N)]


def _r1107():
    g = weier_g(abs, -1.0, 1.0)
    ts = np.linspace(0, 2 * PI, 801)
    errs = {}
    for N in (4, 16, 64):
        a = cos_coeffs(g, N)
        sig = lambda t: a[0] / 2 + sum((1 - k / N) * a[k] * math.cos(k * t) for k in range(1, N))   # noqa: E731
        errs[N] = max(abs(g(t) - sig(t)) for t in ts)
    alpha = [complex(0, (-1) ** n / n) for n in range(1, 4)]          # 鋸齒：a_n = 0、b_n = 2(−1)^{n+1}/n ⇒ α_n = −i b_n/2 = i(−1)^n/n
    return dict(weier_err=errs, alpha=alpha)


R1107 = _r1107()


# =============================================================================
# 八、Fourier 積分定理（A1108）
# =============================================================================
def _r1108():
    exp_rec = {a: 2 / PI * math.atan(a) for a in (1, 10, 100)}
    box_rec = {a: si(2 * a) / PI for a in (1, 10, 100)}
    exp_tr = {v: 2 / (1 + v * v) for v in (0, 1, 2)}
    exp_tr_num = {v: quad(lambda u: math.exp(-abs(u)) * math.cos(v * u), -40, 40, points=[0]) for v in (0, 1, 2)}
    return dict(exp_rec=exp_rec, box_rec=box_rec, exp_tr=exp_tr, exp_tr_num=exp_tr_num, box_tr={v: 2 * math.sin(v) / v for v in (0.5, 1, 2)})


R1108 = _r1108()


# =============================================================================
# 九、摺積（A1109）
# =============================================================================
def tri(x):
    return max(0.0, 2 - abs(x))


def _r1109():
    conv = {x: quad(lambda t: (1 if abs(t) <= 1 else 0) * (1 if abs(x - t) <= 1 else 0), -1, 1, points=[x - 1, x + 1] if abs(x) < 2 else None) for x in (0, 0.5, 1, 1.5)}
    beta = {"2,3": Fr(1, 12), "3,4": Fr(1, 60), "1/2,1/2": PI}
    gauss = {x: math.sqrt(PI / 2) * math.exp(-x * x / 2) for x in (0, 1)}
    gauss_num = {x: quad(lambda t: math.exp(-t * t) * math.exp(-(x - t) ** 2), -20, 20) for x in (0, 1)}
    return dict(conv=conv, tri_int=4.0, tr_at1=(2 * math.sin(1)) ** 2, beta=beta, gauss=gauss, gauss_num=gauss_num)


R1109 = _r1109()


# =============================================================================
# 十、Poisson 求和（A1110）
# =============================================================================
def theta(x, N=60):
    return 1 + 2 * math.fsum(math.exp(-PI * n * n * x) for n in range(1, N))


def _r1110():
    th = {x: theta(x) for x in (0.25, 0.5, 1, 2, 4)}
    th1 = float(mpmath.pi ** 0.25 / mpmath.gamma(0.75))
    coth = {N: 1 + 2 * math.fsum(1 / (1 + PI ** 2 * n * n) for n in range(1, N + 1)) for N in (1, 10, 100, 10 ** 4)}
    return dict(theta=th, theta1=th1, coth1=1 / math.tanh(1), coth_ps=coth)


R1110 = _r1110()


# =============================================================================
# 主線：「收斂嗎」記分板
# =============================================================================
FO_ROWS = [("sqjump", r"\operatorname{sign}x\ \text{at }0"), ("sawend", r"x\ \text{at }\pi"), ("abs", r"\lvert x\rvert\ \text{at }0"),
           ("xsin", r"x\sin\tfrac1x\ \text{at }0"), ("dbr", r"\text{Du Bois-Reymond}")]
FO_COLS = [("bv", (("Jordan",), ("(有界變差)",))), ("dini", (("Dini",), ("條件",))), ("sn", (("$s_n$",), ("收斂",))), ("fejer", (("$\\sigma_n$",), ("收斂",)))]
Y, N_, NA = "yes", "no", "na"
FO_BOARD = {
    ("sqjump", "bv"): (Y, r"\text{monotone pieces}"), ("sqjump", "dini"): (Y, r"f(t)-f(0+)=0\text{ near }0"),
    ("sqjump", "sn"): (Y, r"s_n(0)=0=\tfrac{1+(-1)}2"), ("sqjump", "fejer"): (Y, r"\sigma_n(0)=0"),
    ("sawend", "bv"): (Y, r"x\text{ is monotone}"), ("sawend", "dini"): (Y, r"\text{one-sided derivatives}"),
    ("sawend", "sn"): (Y, r"s_n(\pi)=0=\tfrac{\pi+(-\pi)}2"), ("sawend", "fejer"): (Y, r"\text{Fej\'er}"),
    ("abs", "bv"): (Y, r"\lvert x\rvert\text{ is BV}"), ("abs", "dini"): (Y, r"\tfrac{\lvert t\rvert}{t}\text{ bounded}"),
    ("abs", "sn"): (Y, r"\to0"), ("abs", "fejer"): (Y, r"\text{continuous}"),
    ("xsin", "bv"): (N_, r"\text{infinite variation near }0"), ("xsin", "dini"): (Y, r"\int_0^\delta\lvert\sin\tfrac1t\rvert\,dt<\infty"),
    ("xsin", "sn"): (Y, r"\text{Dini's test}"), ("xsin", "fejer"): (Y, r"\text{continuous}"),
    ("dbr", "bv"): (N_, r"\text{not BV}"), ("dbr", "dini"): (N_, r"\text{fails}"),
    ("dbr", "sn"): (N_, r"s_n(0)\text{ diverges}"), ("dbr", "fejer"): (Y, r"\text{Fej\'er: continuous}"),
}
FO_STAGES = {"A1105": [(r, c) for r in ("sqjump", "sawend", "abs", "xsin") for c in ("bv", "dini", "sn")],
             "A1106": [(r, "fejer") for r in ("sqjump", "sawend", "abs", "xsin")] + [("dbr", c) for c in ("bv", "dini", "sn", "fejer")]}
"""A1106 收尾：σ_n 一欄全打勾（Fejér），s_n 一欄有叉（Du Bois-Reymond 的連續函數）；Jordan、Dini 都只是充分條件（x sin(1/x) 不是有界變差，靠 Dini 收斂）。"""


def card_values(code):
    return {"A1101": R1101, "A1102": R1102, "A1103": R1103, "A1104": R1104, "A1105": R1105, "A1106": R1106, "A1107": R1107,
            "A1108": R1108, "A1109": R1109, "A1110": R1110}[code]


# =============================================================================
# 核對
# =============================================================================
def check():
    import sympy as sp

    x, t = sp.symbols("x t", real=True)
    n = sp.symbols("n", positive=True, integer=True)
    # A1101
    r = R1101
    for k in range(1, 6):
        bk = quad(lambda u: u * math.sin(k * u), -PI, PI) / PI
        assert abs(bk - r["b"][k - 1]) < 1e-12 and abs(float(r["b_frac"][k - 1]) - r["b"][k - 1]) < 1e-15
    assert sp.simplify(sp.integrate(x * sp.sin(n * x), (x, -sp.pi, sp.pi)) / sp.pi - 2 * (-1) ** (n + 1) / n) == 0
    for m in (1, 5, 10):
        s = partial(saw_b, m)
        assert abs(quad(lambda u: (u - s(u)) ** 2, -PI, PI, points=[0]) - r["err"][m]) < 1e-7
    s1 = lambda u: 1.5 * math.sin(u)                                                           # noqa: E731
    assert abs(quad(lambda u: (u - s1(u)) ** 2, -PI, PI) - r["perturb"][1]) < 1e-9 and r["perturb"][1] > r["err"][1]
    # A1102
    r = R1102
    assert abs(r["bessel_saw"][100] - r["saw_lhs"]) < 0.05 and all(v < r["saw_lhs"] for v in r["bessel_saw"].values())
    assert sp.summation(1 / n ** 2, (n, 1, sp.oo)) == sp.pi ** 2 / 6 and abs(r["bessel_sq"][101] - 2) < 0.01
    # A1103
    r = R1103
    assert all(abs(quad(lambda u: math.sin(a * u), 0, 1, points=None) - v) < 1e-10 for a, v in r["box"].items() if a <= 100)
    assert abs(r["rsqrt"][1000] - r["rsqrt_approx"][1000]) < 0.02 and abs(r["rsqrt"][10]) > abs(r["rsqrt"][1000])
    # A1104
    r = R1104
    assert all(abs(v - PI / 2) < 1e-10 for v in r["int_D"].values())
    assert all(abs(dirichlet_kernel(m)(1e-9) - (m + 0.5)) < 1e-6 for m in (1, 5))
    for m in (2, 5):
        assert abs(sum(math.cos(k * 0.7) for k in range(1, m + 1)) + 0.5 - dirichlet_kernel(m)(0.7)) < 1e-12
    assert abs(r["dint"][100] - 1) < 0.01
    # A1105
    r = R1105
    assert abs(r["sq_half"][201] - 1) < 0.01 and abs(r["sq_half"][1] - 4 / PI) < 1e-12 and all(abs(v) < 1e-12 for v in r["sq_zero"].values())
    assert all(abs(v) < 1e-10 for v in r["saw_pi"].values())
    assert abs(r["gibbs"][201] - r["gibbs_lim"]) < 0.002 and abs(r["gibbs_lim"] - 1.1789797444721672) < 1e-12
    # A1106
    r = R1106
    assert all(abs(v - 1) < 1e-8 for v in r["norm"].values())
    assert all(r["fejer_max"][m] < 1 < r["partial_max"][m] for m in (11, 51))
    for m in (2, 5):
        tt = 0.9
        assert abs(sum(dirichlet_kernel(k)(tt) for k in range(m)) / m - (fejer_kernel(m)(tt) / 2)) < 1e-12   # (1/n)Σ_{k<n} D_k = K_n/2
    assert abs(r["integ"][PI] - PI) < 1e-3 and abs(r["integ"][1.0] - 1.0) < 1e-3
    # A1107
    r = R1107
    assert r["weier_err"][64] < r["weier_err"][16] < r["weier_err"][4] and r["weier_err"][64] < 0.04
    assert all(abs(r["alpha"][k - 1] - complex(0, -saw_b(k) / 2)) < 1e-15 for k in range(1, 4))
    # A1108
    r = R1108
    assert all(abs(r["exp_tr"][v] - r["exp_tr_num"][v]) < 1e-9 for v in r["exp_tr"])
    assert abs(r["exp_rec"][100] - 1) < 0.01 and abs(r["box_rec"][100] - 0.5) < 0.01
    assert abs(quad(lambda v: 2 * math.sin(v) / v * math.cos(v) if v else 2.0, -10, 10) / (2 * PI) - r["box_rec"][10]) < 1e-9
    # A1109
    r = R1109
    assert all(abs(r["conv"][xx] - tri(xx)) < 1e-9 for xx in r["conv"])
    assert all(abs(r["gauss"][xx] - r["gauss_num"][xx]) < 1e-9 for xx in r["gauss"])
    assert sp.integrate(x * (1 - x) ** 2, (x, 0, 1)) == sp.Rational(1, 12) and sp.integrate(x ** 2 * (1 - x) ** 3, (x, 0, 1)) == sp.Rational(1, 60)
    assert abs(quad(lambda u: 1 / math.sqrt(u * (1 - u)) if 0 < u < 1 else 0.0, 0, 1) - PI) < 1e-6
    assert abs(math.gamma(2) * math.gamma(3) / math.gamma(5) - 1 / 12) < 1e-15
    # A1110
    r = R1110
    for xx in (0.25, 0.5, 2, 4):
        assert abs(r["theta"][xx] - r["theta"][1 / xx] / math.sqrt(xx)) < 1e-12
    assert abs(r["theta"][1] - r["theta1"]) < 1e-12 and abs(r["coth_ps"][10 ** 4] - r["coth1"]) < 1e-4
    # 記分板
    assert len(FO_BOARD) == len(FO_ROWS) * len(FO_COLS)
    for row, _ in FO_ROWS:
        st = {c: FO_BOARD[(row, c)][0] for c, _ in FO_COLS}
        if st["bv"] == Y or st["dini"] == Y:            # Jordan 或 Dini ⇒ s_n 收斂
            assert st["sn"] == Y
        assert st["fejer"] == Y
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "fourier_series_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    tol = lambda a, b, e=1e-12: abs(a - b) < e      # noqa: E731
    assert S["a1101"]["b"] == [str(v) for v in R1101["b_frac"]] and S["a1101"]["norm2"] == "2/3*pi^3"
    assert S["a1102"]["zeta2"] == "1/6*pi^2" and S["a1102"]["odd"] == "1/8*pi^2"
    assert all(tol(S["a1103"]["box"][str(a)], R1103["box"][a]) for a in (10, 100, 1000))
    assert S["a1104"]["intD"] == ["1/2*pi"] * 4 and tol(S["a1104"]["si100"], R1104["dint"][100] * PI / 2)
    assert tol(S["a1105"]["gibbs"], R1105["gibbs_lim"])
    assert S["a1106"]["integ_pi"] == "pi"
    assert S["a1108"]["exp_tr"] == "2/(v^2 + 1)" and tol(S["a1108"]["box_rec10"], R1108["box_rec"][10])
    assert S["a1109"]["beta"] == ["1/12", "1/60", "pi"] and all(tol(S["a1109"]["gauss"][str(xx)], R1109["gauss"][xx], 1e-10) for xx in (0, 1))
    assert tol(S["a1110"]["theta1"], R1110["theta1"]) and tol(S["a1110"]["coth1"], R1110["coth1"])
    return True


if __name__ == "__main__":
    import sys

    if __package__ in (None, ""):
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_fourier：正交系與最佳逼近、Bessel 與 Parseval、Riemann–Lebesgue、Dirichlet 核、局部化與判別法、Fejér、Weierstrass、"
          "Fourier 積分、摺積、Poisson 求和全部驗證通過" + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_fourier_sage.json）"))
