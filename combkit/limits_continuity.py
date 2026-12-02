"""
limits_continuity.py（由 apostol_ma 的 codes\\utils\\ma_limits.py 同步）—— Apostol《Mathematical Analysis》第 4 章 Limits and Continuity 的數學（場景記作 ML：from combkit import limits_continuity as ML）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。純 Python：fractions、math、mpmath、numpy；
check() 的第二法另用 sympy 或暴力；每個數字兩種獨立算法；最後讀 sage_check\\ma_limits_sage.json 和 SageMath 10.9 的結果比對。
區間的有限聯集沿用第 3 章的 MT.IntervalSet（utils\\ma_topo.py）。）

一、數列收斂（§4.1–4.2，A401）
    seq401(n) = 1 + (−1)ⁿ/n（Fraction）；n_for_eps(eps)：最小的 N 使 n ≥ N ⇒ |x_n − 1| < eps（= ⌊1/eps⌋ + 1）
    R401：first6 = x₁..x₆ = 0, 3/2, 2/3, 5/4, 4/5, 7/6；N = {1/10: 11, 1/20: 21, 1/100: 101}；值域在 [0, 3/2]
    SQRT2_Q：定理 4.4，√2 是 ℚ 的附著點：x_n = B(√2; 1/n) 裡分母最小的有理數（n = 1, 2, 5, 10, 20, 100）→ 1, 1, 3/2, 3/2, 7/5, 17/12
二、Cauchy 數列與完備（§4.3–4.4，A402）
    pell(n)：(aₙ, bₙ) 使 aₙ + bₙ√2 = (1 + √2)ⁿ（非書上；書上習題 4.4 是平方遞推 aₙ + bₙ√2 = (aₙ₋₁ + bₙ₋₁√2)²，得到的是這裡的第 1、2、4、8 項）；PELL = n = 1..8：(1,1), (3,2), (7,5), (17,12), (41,29), (99,70), (239,169), (577,408)
    R402：ratios aₙ/bₙ、aₙ² − 2bₙ² = (−1)ⁿ、相鄰差 1/(bₙbₙ₊₁) = 1/2, 1/10, 1/60, 1/348, 1/2030, …；
          cauchy_N(eps)：最小的 N 使 m > n ≥ N ⇒ |rₘ − rₙ| < eps；eps = 1/1000 → N = 5
三、函數極限與連續（§4.5–4.11，A403）
    R403：x² 在 p = 2：δ = min(1, ε/5)；ε = 1/2 → δ = 1/10；真正最大的 δ = √(4 + ε) − 2 ≈ 0.1213（best_delta_sq）
          xy/(x² + y²) 沿 y = mx：m/(1 + m²)：m = 0, 1, −1, 2 → 0, 1/2, −1/2, 2/5
          習題 4.17：f(x) = x（x 有理）、1 − x（x 無理）；在 x 的「跳動」|2x − 1|：x = 1/3 → 1/3、x = 1/2 → 0（只在 1/2 連續）
          定理 4.16：xₙ = 2 + 1/n → f(xₙ) = 4 + 4/n + 1/n²
四、逆像與緊集上的連續函數（§4.12–4.14，A404）
    R404：x² 的逆像 f⁻¹((1,4)) = (−2,−1) ∪ (1,2)、f⁻¹([1,4]) = [−2,−1] ∪ [1,2]、正像 f((−1,1)) = [0,1)（preimage_sq、image_sq）
          arctan([1, ∞)) = [π/4, π/2)；x³ − x 在 [−1, 1]：最大 2/(3√3) ≈ 0.3849 在 −1/√3、最小在 1/√3；
          e^{2πix} 在 [0,1)：xₙ = 1 − 1/n，|f(xₙ) − f(0)| = 2 sin(π/n)：n = 10 → 0.618、n = 100 → 0.0628
    KEEP_ROWS、KEEP_COLS、KEEP_BOARD[(row, col)] = (state, 理由 TeX)、KEEP_STAGES["A404"/"A406"]：「連續函數保持什麼」記分板
五、Bolzano 定理（§4.15，A405）
    cubic(x) = x³ − x − 1；bisect_root(f, a, b, depth)：list of (lo, hi)（Fraction）；ROOT_TRACK = [1,2] 二分 10 層；CUBIC_ROOT ≈ 1.3247179572
    R405：保號：c = 3/2，f(c) = 7/8 > 0，同號的最大半徑 c − root ≈ 0.1753
六、連通（§4.16–4.18，A406）
    R406：S = [0,1] ∪ [2,3] 的兩值函數；x² 把 [−1,2] 映成 [0,4]；拓撲學家的正弦曲線上 xₖ = 1/(kπ)（k = 1..6）→ (0,0)
七、均勻連續與收縮（§4.19–4.21，A407）
    local_delta(p, eps)：1/x 在 p 的最大 δ = εp²/(1 + εp)；eps = 1：p = 1, 1/2, 1/10, 1/100 → 1/2, 1/6, 1/110, 1/10100
    R407：x² 在 (0,1] 用 δ = ε/2；1/x：ε = 10、δ = 1/5：x = 1/5、p = 1/55，差 50 = 10/δ；Heine：[1/10, 1] 上 δ = 1/110
    newton_iter(n)：習題 4.68(b) f(x) = (x + 2/x)/2，p₀ = 1：1, 3/2, 17/12, 577/408, 665857/470832（Fraction）；誤差 ≤ 2⁻ⁿ
    COS_ITER：cos 從 1 迭代 12 步；DOTTIE ≈ 0.7390851332；ALPHA_COS = sin 1；誤差界 c·αⁿ/(1 − α)
    反例：x/2 在 (0,1]（→ 0 ∉ S）、x + 1/x 在 [1, ∞)（1, 2, 5/2, 29/10, … → ∞）
八、不連續與單調函數（§4.22–4.23，A408）
    FIVE：書上五個例子的 (名稱, f(0−), f(0+), f(0), 種類)；one_sided(f, c, side)：數值單側極限（不存在回傳 None）
    JUMP_Q = 1/2, 1/3, 2/3, 1/4, 3/4, 1/5（第 k 個跳 2⁻ᵏ）；jump_F(x) = Σ_{q_k < x} 2⁻ᵏ（左連續的遞增函數）
    R408：jump_F 在 c = 1/2：f(c−) = f(c) = 21/64、f(c+) = 53/64（跳 1/2）；跳躍 ≥ ε 的點最多 (f(b) − f(a))/ε 個（習題 4.63；ε = 1/8 → 8 個）
九、card_values(code)（A401–A408）、check()
"""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import mpmath
import numpy as np

try:
    from combkit import point_topology as MT
except ImportError:                                  # 直接執行本檔時
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from combkit import point_topology as MT

mpmath.mp.dps = 50
SAGE_DIR = Path(__file__).resolve().parent / "data"
SQRT2 = mpmath.sqrt(2)


def _mp(r):
    return mpmath.mpf(r.numerator) / r.denominator


def _fr(v):
    return MT._mp_fr(v)


# =============================================================================
# 一、數列收斂（A401）
# =============================================================================
def seq401(n):
    return 1 + Fr((-1) ** n, n)


def n_for_eps(eps):
    eps = Fr(eps)
    return eps.denominator // eps.numerator + 1 if (1 / eps).denominator == 1 else math.floor(1 / eps) + 1


def _n_for_eps_brute(eps, nmax=5000):
    last = 0
    for n in range(1, nmax):
        if abs(seq401(n) - 1) >= eps:
            last = n
    return last + 1


R401 = dict(first6=[seq401(n) for n in range(1, 7)], N={Fr(1, 10): 11, Fr(1, 20): 21, Fr(1, 100): 101}, lo=Fr(0), hi=Fr(3, 2),
            odd3=[seq401(n) for n in (1, 3, 5)], even3=[seq401(n) for n in (2, 4, 6)])

SQRT2_NS = (1, 2, 5, 10, 20, 100)


def sqrt2_q(n):
    """B(√2; 1/n) 裡分母最小的有理數（定理 4.4 的 xₙ）。"""
    return MT.simplest_between(_fr(SQRT2) - Fr(1, n), _fr(SQRT2) + Fr(1, n))


SQRT2_Q = [(n, sqrt2_q(n)) for n in SQRT2_NS]


# =============================================================================
# 二、Cauchy 數列與完備（A402）
# =============================================================================
def pell(n):
    a, b = 1, 0
    for _ in range(n):
        a, b = a + 2 * b, a + b
    return a, b


PELL = [pell(n) for n in range(1, 9)]
RATIOS = [Fr(a, b) for a, b in PELL]


def cauchy_N(eps, terms=RATIOS):
    eps = Fr(eps)
    for N in range(len(terms) - 1):
        if all(abs(terms[m] - terms[n]) < eps for n in range(N, len(terms)) for m in range(n + 1, len(terms))):
            return N + 1                               # 1 起算
    raise ValueError


R402 = dict(pell=PELL, ratios=RATIOS, norm=[a * a - 2 * b * b for a, b in PELL],
            diffs=[RATIOS[k + 1] - RATIOS[k] for k in range(7)], N_eps=(Fr(1, 1000), 5),
            err=[float(abs(_mp(r) - SQRT2)) for r in RATIOS])


# =============================================================================
# 三、函數極限與連續（A403）
# =============================================================================
def delta_rule_sq(eps):
    return min(Fr(1), Fr(eps) / 5)


def best_delta_sq(eps, p=2):
    eps = _mp(Fr(eps))
    return float(min(mpmath.sqrt(p * p + eps) - p, p - mpmath.sqrt(p * p - eps)))


def along_line(m):
    return Fr(m, 1 + m * m)


def ex417_gap(x):
    return abs(2 * Fr(x) - 1)


R403 = dict(eps=Fr(1, 2), delta=Fr(1, 10), best=best_delta_sq(Fr(1, 2)), lines={m: along_line(m) for m in (0, 1, -1, 2)},
            gap13=ex417_gap(Fr(1, 3)), gap12=ex417_gap(Fr(1, 2)), seq=[(2 + Fr(1, n), (2 + Fr(1, n)) ** 2) for n in (1, 2, 10, 100)])


# =============================================================================
# 四、逆像與緊集上的連續函數（A404）
# =============================================================================
def preimage_sq(lo, hi, lc=False, rc=False):
    """f(x) = x² 對區間 (lo, hi)（0 ≤ lo < hi，Fraction 的平方數）的逆像。"""
    a, b = Fr(math.isqrt(lo.numerator) , math.isqrt(lo.denominator)), Fr(math.isqrt(hi.numerator), math.isqrt(hi.denominator))
    assert a * a == lo and b * b == hi
    return MT.IntervalSet(MT.Interval(-b, -a, rc, lc), MT.Interval(a, b, lc, rc))


def image_sq_sym(r):
    """f(x) = x² 對 (−r, r) 的正像 [0, r²)。"""
    return MT.IntervalSet(MT.Interval(Fr(0), Fr(r) ** 2, True, False))


CUBE_MAX_X = -1 / math.sqrt(3)
CUBE_MAX = 2 / (3 * math.sqrt(3))
R404 = dict(pre_open=preimage_sq(Fr(1), Fr(4)), pre_closed=preimage_sq(Fr(1), Fr(4), True, True), img=image_sq_sym(1),
            atan=(math.pi / 4, math.pi / 2), cube_max=(CUBE_MAX_X, CUBE_MAX), cube_min=(-CUBE_MAX_X, -CUBE_MAX),
            circ={n: 2 * math.sin(math.pi / n) for n in (2, 4, 10, 100)}, inv_unb=[(Fr(1, n), n) for n in (1, 2, 10, 100)])

KEEP_ROWS = [("open", "開集"), ("closed", "閉集"), ("bounded", "有界"), ("compact", "緊"), ("complete", "完備"), ("connected", "連通")]
KEEP_COLS = [("pre", r"f^{-1}(Y)"), ("img", r"f(X)"), ("homeo", "同胚")]
_Y, _N = "yes", "no"
KEEP_BOARD = {
    ("open", "pre"): (_Y, r"\text{定理 4.23}"), ("open", "img"): (_N, r"x^2:(-1,1)\to[0,1)"), ("open", "homeo"): (_Y, r"f^{-1}\text{ 也連續}"),
    ("closed", "pre"): (_Y, r"\text{定理 4.24}"), ("closed", "img"): (_N, r"\arctan:[1,\infty)\to[\tfrac\pi4,\tfrac\pi2)"),
    ("closed", "homeo"): (_Y, r"f^{-1}\text{ 也連續}"),
    ("bounded", "pre"): (_N, r"\sin^{-1}([-1,1])=\mathbf R"), ("bounded", "img"): (_N, r"\tfrac1x:(0,1]\to[1,\infty)"),
    ("bounded", "homeo"): (_N, r"\tan\tfrac{\pi x}{2}:(-1,1)\to\mathbf R"),
    ("compact", "pre"): (_N, r"f\equiv0:\ f^{-1}(\{0\})=\mathbf R"), ("compact", "img"): (_Y, r"\text{定理 4.25}"),
    ("compact", "homeo"): (_Y, r"\text{定理 4.25}"),
    ("complete", "pre"): (_N, r"\tfrac1x:(0,1]\to[1,\infty)"), ("complete", "img"): (_N, r"\arctan:\mathbf R\to(-\tfrac\pi2,\tfrac\pi2)"),
    ("complete", "homeo"): (_N, r"(0,1]\cong[1,\infty)"),
    ("connected", "pre"): (_N, r"x^2:\ f^{-1}((1,4))\text{ 兩塊}"), ("connected", "img"): (_Y, r"\text{定理 4.37}"),
    ("connected", "homeo"): (_Y, r"\text{定理 4.37}"),
}
KEEP_STAGES = {"A404": [(r, c) for r, _ in KEEP_ROWS[:5] for c, _ in KEEP_COLS], "A406": [("connected", c) for c, _ in KEEP_COLS]}


# =============================================================================
# 五、Bolzano 定理（A405）
# =============================================================================
def cubic(x):
    return x ** 3 - x - 1


def bisect_root(f, a, b, depth):
    a, b = Fr(a), Fr(b)
    assert f(a) * f(b) < 0
    out = [(a, b)]
    for _ in range(depth):
        m = (a + b) / 2
        if f(m) == 0:
            a = b = m
        elif f(a) * f(m) < 0:
            b = m
        else:
            a = m
        out.append((a, b))
    return out


ROOT_TRACK = bisect_root(cubic, 1, 2, 10)
CUBIC_ROOT = float(mpmath.findroot(lambda t: t ** 3 - t - 1, 1.3))
R405 = dict(f12=(cubic(Fr(1)), cubic(Fr(2))), c=Fr(3, 2), fc=cubic(Fr(3, 2)), sign_r=1.5 - CUBIC_ROOT, root=CUBIC_ROOT,
            width=ROOT_TRACK[-1][1] - ROOT_TRACK[-1][0])


# =============================================================================
# 六、連通（A406）
# =============================================================================
R406 = dict(two=MT.ivset("[0,1]", "[2,3]"), img_sq=(Fr(0), Fr(4)), sine_xk=[1 / (k * math.pi) for k in range(1, 7)])


def topo_sine(n=2000, x0=0.004):
    """拓撲學家的正弦曲線（圖 4.5）：線段 [−1, 0]×{0} 與 (x, sin(1/x))，x ∈ [x0, 1]（x 用 1/x 等距取點，免得振盪處太稀）。"""
    u = np.linspace(1.0, 1.0 / x0, n)
    xs = 1.0 / u
    return xs, np.sin(u)


# =============================================================================
# 七、均勻連續與收縮（A407）
# =============================================================================
def local_delta(p, eps):
    p, eps = Fr(p), Fr(eps)
    return eps * p * p / (1 + eps * p)


def _local_delta_num(p, eps):
    """第二法：二分找最大的 δ 使 |1/x − 1/p| < eps 對 |x − p| < δ（x > 0）都成立。"""
    p, eps = float(p), float(eps)
    lo, hi = 0.0, p
    for _ in range(80):
        d = (lo + hi) / 2
        ok = (1 / (p - d) - 1 / p) <= eps and (1 / p - 1 / (p + d)) <= eps
        lo, hi = (d, hi) if ok else (lo, d)
    return lo


def newton_iter(n, x0=Fr(1)):
    out = [Fr(x0)]
    for _ in range(n):
        x = out[-1]
        out.append((x + 2 / x) / 2)
    return out


NEWTON = newton_iter(4)
COS_ITER = [1.0]
for _ in range(12):
    COS_ITER.append(math.cos(COS_ITER[-1]))
DOTTIE = float(mpmath.findroot(lambda t: mpmath.cos(t) - t, 0.7))
ALPHA_COS = math.sin(1.0)


def cos_bound(n):
    c = abs(math.cos(1.0) - 1.0)
    return c * ALPHA_COS ** n / (1 - ALPHA_COS)


R407 = dict(eps10=10, delta=Fr(1, 5), x=Fr(1, 5), p=Fr(1, 55), gap=Fr(50), local={p: local_delta(p, 1) for p in (Fr(1), Fr(1, 2), Fr(1, 10), Fr(1, 100))},
            heine=(Fr(1, 10), local_delta(Fr(1, 10), 1)), newton=NEWTON, newton_err=[float(abs(_mp(x) - SQRT2)) for x in NEWTON],
            newton_bound=[Fr(1, 2 ** n) for n in range(5)], cos=COS_ITER, dottie=DOTTIE, alpha=ALPHA_COS,
            half=[Fr(1, 2 ** k) for k in range(6)], xinv=[Fr(1), Fr(2), Fr(5, 2), Fr(29, 10)])


# =============================================================================
# 八、不連續與單調函數（A408）
# =============================================================================
def _sgn(x):
    return x / abs(x)


FIVE = [
    ("sign", r"\dfrac{x}{|x|}", -1, 1, "A", "jump"),
    ("removable", r"1\ (x\ne0)", 1, 1, "0", "removable"),
    ("inv", r"\dfrac1x", None, None, "A", "infinite"),
    ("sin_inv", r"\sin\dfrac1x", None, None, "A", "oscillating"),
    ("xsin", r"x\sin\dfrac1x", 0, 0, "1", "removable"),
]
FIVE_F = {"sign": _sgn, "removable": lambda x: 1.0, "inv": lambda x: 1 / x, "sin_inv": lambda x: math.sin(1 / x),
          "xsin": lambda x: x * math.sin(1 / x)}


def one_sided(f, c=0.0, side=1, tol=1e-3):
    """數值單側極限：在 c + side·h（h = 10⁻³..10⁻⁹ 的幾何序列，每個尺度取 40 點）看值是否收斂；不存在回傳 None。"""
    vals = []
    for k in range(3, 10):
        hs = np.geomspace(10.0 ** -k, 10.0 ** -(k + 1), 40)
        v = np.array([f(c + side * h) for h in hs])
        vals.append((v.min(), v.max()))
    lo, hi = vals[-1]
    if not (np.isfinite(lo) and np.isfinite(hi)) or hi - lo > tol or abs(hi) > 1e6:
        return None
    return round((lo + hi) / 2, 6)


JUMP_Q = [Fr(1, 2), Fr(1, 3), Fr(2, 3), Fr(1, 4), Fr(3, 4), Fr(1, 5)]


def jump_F(x, strict=True):
    x = Fr(x)
    return sum((Fr(1, 2 ** (k + 1)) for k, q in enumerate(JUMP_Q) if (q < x if strict else q <= x)), Fr(0))


R408 = dict(c=Fr(1, 2), left=jump_F(Fr(1, 2)), val=jump_F(Fr(1, 2)), right=jump_F(Fr(1, 2), strict=False),
            jumps=[Fr(1, 2 ** (k + 1)) for k in range(len(JUMP_Q))], total=jump_F(Fr(1), strict=False),
            ex463=(Fr(1, 8), 8), cbrt=(Fr(8), Fr(2)))


# =============================================================================
# 九、每幕的數字與檢查
# =============================================================================
def card_values(code):
    if code == "A401":
        return dict(R401, sqrt2_q=SQRT2_Q)
    if code == "A402":
        return dict(R402)
    if code == "A403":
        return dict(R403)
    if code == "A404":
        return dict(R404, keep=KEEP_STAGES["A404"])
    if code == "A405":
        return dict(R405, track=ROOT_TRACK)
    if code == "A406":
        return dict(R406, keep=KEEP_STAGES["A406"])
    if code == "A407":
        return dict(R407)
    if code == "A408":
        return dict(R408, five=FIVE)
    raise KeyError(code)


def check():
    import sympy as sp

    # 一、數列
    assert R401["first6"] == [Fr(0), Fr(3, 2), Fr(2, 3), Fr(5, 4), Fr(4, 5), Fr(7, 6)]
    for e, N in R401["N"].items():
        assert n_for_eps(e) == N == _n_for_eps_brute(e)
    assert all(R401["lo"] <= seq401(n) <= R401["hi"] for n in range(1, 3000))
    assert [q for _, q in SQRT2_Q] == [Fr(1), Fr(1), Fr(3, 2), Fr(3, 2), Fr(7, 5), Fr(17, 12)]
    for n, q in SQRT2_Q:
        assert abs(_mp(q) - SQRT2) < mpmath.mpf(1) / n and q == MT._simplest_brute(_fr(SQRT2) - Fr(1, n), _fr(SQRT2) + Fr(1, n))

    # 二、Pell（第二法：sympy 展開）
    r2 = sp.sqrt(2)
    for n, (a, b) in enumerate(PELL, 1):
        e = sp.expand((1 + r2) ** n)
        assert e == a + b * r2 and a * a - 2 * b * b == (-1) ** n
    assert PELL == [(1, 1), (3, 2), (7, 5), (17, 12), (41, 29), (99, 70), (239, 169), (577, 408)]
    assert [abs(d) for d in R402["diffs"]] == [Fr(1, PELL[k][1] * PELL[k + 1][1]) for k in range(7)]
    assert [abs(d) for d in R402["diffs"][:5]] == [Fr(1, 2), Fr(1, 10), Fr(1, 60), Fr(1, 348), Fr(1, 2030)]
    assert cauchy_N(Fr(1, 1000)) == 5 and abs(RATIOS[5] - RATIOS[4]) < Fr(1, 1000) <= abs(RATIOS[4] - RATIOS[3])

    # 三、函數極限
    assert delta_rule_sq(Fr(1, 2)) == Fr(1, 10) and abs(R403["best"] - 0.12132034355964) < 1e-12
    xs = np.linspace(2 - 0.1 + 1e-12, 2.1 - 1e-12, 20001)
    assert np.all(np.abs(xs ** 2 - 4) < 0.5)
    xs = np.linspace(2 - R403["best"] + 1e-9, 2 + R403["best"] - 1e-9, 20001)
    assert np.all(np.abs(xs ** 2 - 4) < 0.5) and abs((2 + R403["best"] + 1e-6) ** 2 - 4) > 0.5
    X, Y, M = sp.symbols("x y m")
    for m, v in R403["lines"].items():
        assert sp.limit((X * Y / (X ** 2 + Y ** 2)).subs(Y, m * X), X, 0) == sp.Rational(v.numerator, v.denominator)
    assert R403["lines"] == {0: 0, 1: Fr(1, 2), -1: Fr(-1, 2), 2: Fr(2, 5)}
    assert R403["gap13"] == Fr(1, 3) and R403["gap12"] == 0
    assert all(y == 4 + Fr(4, n) + Fr(1, n * n) for (x, y), n in zip(R403["seq"], (1, 2, 10, 100)))

    # 四、逆像與緊
    assert R404["pre_open"].tex() == MT.ivset("(-2,-1)", "(1,2)").tex() and R404["pre_open"].is_open()
    assert R404["pre_closed"].tex() == MT.ivset("[-2,-1]", "[1,2]").tex() and R404["pre_closed"].is_closed()
    assert R404["img"].tex() == MT.ivset("[0,1)").tex() and not R404["img"].is_open()
    grid = np.linspace(-3, 3, 600001)
    inside = grid[(grid ** 2 > 1) & (grid ** 2 < 4)]
    assert abs(inside.min() + 2) < 1e-4 and abs(inside.max() - 2) < 1e-4 and np.all(np.abs(inside) > 1)
    g = np.linspace(-1, 1, 2000001)
    v = g ** 3 - g
    assert abs(v.max() - CUBE_MAX) < 1e-10 and abs(g[v.argmax()] - CUBE_MAX_X) < 1e-5 and abs(CUBE_MAX - 0.3849001795) < 1e-9
    assert abs(R404["circ"][10] - abs(complex(math.cos(2 * math.pi * 0.9), math.sin(2 * math.pi * 0.9)) - 1)) < 1e-12
    assert abs(R404["circ"][10] - (math.sqrt(5) - 1) / 2) < 1e-12
    for r, c in KEEP_BOARD:
        assert r in dict(KEEP_ROWS) and c in dict(KEEP_COLS)
    assert len(KEEP_BOARD) == 18 and len(KEEP_STAGES["A404"]) + len(KEEP_STAGES["A406"]) == 18

    # 五、Bolzano（第二法：mpmath 的根落在每一層裡）
    assert R405["f12"] == (-1, 5) and R405["fc"] == Fr(7, 8)
    for lo, hi in ROOT_TRACK:
        assert lo < CUBIC_ROOT < hi and cubic(lo) < 0 < cubic(hi)
    assert R405["width"] == Fr(1, 1024) and abs(CUBIC_ROOT - 1.3247179572447) < 1e-12
    assert ROOT_TRACK[1] == (Fr(1), Fr(3, 2)) and ROOT_TRACK[2] == (Fr(5, 4), Fr(3, 2))
    t = np.linspace(CUBIC_ROOT + 1e-9, 2, 100001)
    assert np.all(t ** 3 - t - 1 > 0) and abs(R405["sign_r"] - 0.1752820427553) < 1e-12

    # 七、均勻連續與收縮
    assert R407["local"] == {Fr(1): Fr(1, 2), Fr(1, 2): Fr(1, 6), Fr(1, 10): Fr(1, 110), Fr(1, 100): Fr(1, 10100)}
    for p, d in R407["local"].items():
        assert abs(_local_delta_num(p, 1) - float(d)) < 1e-12
    assert 1 / R407["p"] - 1 / R407["x"] == R407["gap"] == 10 / R407["delta"] and R407["x"] - R407["p"] < R407["delta"]
    xs = np.linspace(1e-6, 1, 200001)
    for eps in (0.1, 0.01):
        d = eps / 2
        assert np.max(np.abs((xs + d * 0.999) ** 2 - xs ** 2)[xs + d < 1]) < eps
    assert NEWTON == [Fr(1), Fr(3, 2), Fr(17, 12), Fr(577, 408), Fr(665857, 470832)]
    for n, x in enumerate(NEWTON):
        assert abs(_mp(x) - SQRT2) <= mpmath.mpf(2) ** -n
    assert abs(DOTTIE - 0.7390851332151607) < 1e-13 and abs(COS_ITER[-1] - DOTTIE) <= cos_bound(12)
    for n in range(13):
        assert abs(COS_ITER[n] - DOTTIE) <= cos_bound(n) + 1e-15
    x = Fr(1)
    for want in R407["xinv"]:
        assert x == want
        x = x + 1 / x

    # 八、不連續
    for key, tx, l, r, v, kind in FIVE:
        f = FIVE_F[key]
        assert one_sided(f, 0.0, -1) == l and one_sided(f, 0.0, 1) == r, key
    assert R408["left"] == R408["val"] == Fr(1, 4) + Fr(1, 16) + Fr(1, 64) == Fr(21, 64) and R408["right"] == R408["left"] + Fr(1, 2)
    assert R408["total"] == 1 - Fr(1, 64) and sum(R408["jumps"]) == R408["total"]
    for code in ("A401", "A402", "A403", "A404", "A405", "A406", "A407", "A408"):
        card_values(code)
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "limits_continuity_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    assert S["convergents"] == [str(r) for r in RATIOS]
    assert S["pell"] == [[str(a), str(b)] for a, b in PELL]
    assert S["sqrt2_q"] == [str(q) for _, q in SQRT2_Q]
    assert S["lim_sq"] == "4" and abs(S["best_delta"] - R403["best"]) < 1e-12
    assert S["lines"] == [str(R403["lines"][m]) for m in (0, 1, -1, 2)]
    assert S["pre_open"] == "(-2, -1) ∪ (1, 2)" and S["pre_closed"] == "[-2, -1] ∪ [1, 2]"
    assert S["atan"] == ["1/4*pi", "1/2*pi"]
    assert abs(S["cube_max"][0] - CUBE_MAX) < 1e-9 and abs(S["cube_max"][1] - CUBE_MAX_X) < 1e-6
    assert abs(S["circ10"] - R404["circ"][10]) < 1e-12 and S["circ10_exact"] in ("1/2*sqrt(5) - 1/2", "-1/2 + 1/2*sqrt(5)")
    assert abs(S["cubic_root"] - CUBIC_ROOT) < 1e-10 and S["root_track"] == [[str(a), str(b)] for a, b in ROOT_TRACK]
    assert S["local_delta"] == "eps*p^2/(eps*p + 1)" or S["local_delta"] == "p^2*eps/(p*eps + 1)"
    assert S["newton"] == [str(x) for x in NEWTON]
    assert abs(S["dottie"] - DOTTIE) < 1e-10
    assert S["one_sided"] == dict(sign=["-1", "1"], inv=["-Infinity", "+Infinity"], xsin=["0", "0"])
    assert S["sin_inv"] == "ind"
    return True


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_limits：數列、Cauchy、函數極限、逆像與緊、Bolzano、連通、均勻連續與收縮、不連續全部驗證通過"
          + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_limits_sage.json）"))
