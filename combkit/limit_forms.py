"""
limit_forms.py —— apostolart 第三批（Apostol《Mathematical Analysis》2e 第 4 章「極限與連續」）10 張平面作品（21–30）的數學。
純 Python＋numpy、scipy、mpmath，附 check()；每個圖上的數字都用第二種獨立算法核對。

    pell(n)、PELL、ratios()、cauchy_N(eps)、sqrt2_err(n)、sqrt2_ticks(h, Q)   21  √2 的有理逼近：ℚ 裡的 Cauchy 數列與「洞」（§4.3–4.4）
    best_delta(eps)、rule_delta(eps)、EPS22                                   22  x² 在 p = 2 的 ε–δ 窗：最大 δ = √(4 + ε) − 2（§4.8）
    f_xy(x, y)、line_limit(m)、f_411b(x, y)                                    23  沿直線的極限：xy/(x² + y²) → m/(1 + m²)；習題 4.11(b)（§4.5–4.7）
    thomae_points(N)、count_above(eps)、qmin_near(x, delta)                    24  習題 4.16 的 h（Thomae 函數）：只在無理點連續
    cassini(X, Y)、CASS_LEVELS、band_components(a, b)、cassini_oval(c)         25  開集的逆像是開集：|z² − 1| 的分層（§4.12）
    wrap_arc(t, s)、circ_gap(n)                                                26  e^{2πix} 把 [0,1) 捲成圓，反函數在 1 不連續（定理 4.29 的反例）
    p27(x)、K27、crossings(k)、last_crossing(k)                                27  Bolzano／介值：每條水平線都碰到圖形（§4.15）
    sine_zeros(k)、sine_length(n)                                              28  拓撲學家的正弦曲線（§4.18，圖 4.5）
    newton_iter(x0, n)、cos_iter(x0, n)、DOTTIE、cos_steps(tol)                29  收縮與不動點（§4.21，習題 4.68(b)；cos x 是書外）
    JUMP_Q、jump_F(x, K)、jumps_at_least(eps)                                  30  單調函數的跳躍可數（§4.23、習題 4.63；Σ 2⁻ᵏ 是書外的例子）

和 SageMath 10.9 對照的數字在 sage_check/limit_forms_sage.json（check() 讀它比對，平常不需要 Sage）。
"""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import mpmath
import numpy as np

SAGE_JSON = Path(__file__).resolve().parent / "sage_check" / "limit_forms_sage.json"
mpmath.mp.dps = 50
SQRT2 = math.sqrt(2)


# ============================================================== 21 √2 的有理逼近（§4.3–4.4）
def pell(n):
    """(aₙ, bₙ)：aₙ + bₙ√2 = (1 + √2)ⁿ（整數乘法）。"""
    a, b = 1, 0
    for _ in range(n):
        a, b = a + 2 * b, a + b
    return a, b


PELL = [pell(n) for n in range(1, 9)]          # (1,1), (3,2), (7,5), …, (577,408)


def _convergents(n):
    """第二法：√2 = [1; 2, 2, 2, …] 的連分數漸近分數 h/k（遞推 hₙ = 2hₙ₋₁ + hₙ₋₂）。"""
    h0, h1, k0, k1 = 1, 1, 0, 1
    out = [(h1, k1)]
    for _ in range(n - 1):
        h0, h1 = h1, 2 * h1 + h0
        k0, k1 = k1, 2 * k1 + k0
        out.append((h1, k1))
    return out


def ratios(n=8):
    return [Fr(a, b) for a, b in (pell(k) for k in range(1, n + 1))]


def cauchy_N(eps, n=30):
    """最小的 N 使 m > k ≥ N ⇒ |r_m − r_k| < eps（暴力比 m, k ≤ n）。"""
    r = ratios(n)
    for N in range(1, n):
        if all(abs(r[m - 1] - r[k - 1]) < eps for k in range(N, n) for m in range(k + 1, n + 1)):
            return N
    raise ValueError


def sqrt2_err(n):
    """|aₙ/bₙ − √2| = 1/(bₙ(aₙ + bₙ√2))（因為 aₙ² − 2bₙ² = ±1）。"""
    a, b = pell(n)
    return 1 / (b * (a + b * SQRT2))


def _sqrt2_err_mp(n):
    a, b = pell(n)
    return float(abs(mpmath.mpf(a) / b - mpmath.sqrt(2)))


SQ_RHO = 3 + 2 * SQRT2                          # (1 + √2)²：每一列放大的倍數
SQ_ROWS = [(0.6 / SQ_RHO ** k, int(round(20 * (1 + SQRT2) ** k))) for k in range(6)]   # (半寬 h, 分母上限 Q)


def sqrt2_ticks(h, Q):
    """(√2 − h, √2 + h) 裡分母 ≤ Q 的最簡分數 [(p, q)]（整數比較，不經過浮點）。"""
    out = []
    for q in range(1, Q + 1):
        lo = math.ceil((SQRT2 - h) * q)
        hi = math.floor((SQRT2 + h) * q)
        for p in range(lo, hi + 1):
            if math.gcd(p, q) == 1 and abs(p / q - SQRT2) < h:
                out.append((p, q))
    return out


# ============================================================== 22 x² 在 p = 2 的 ε–δ 窗（§4.8）
EPS22 = [Fr(2), Fr(1), Fr(1, 2), Fr(1, 4), Fr(1, 8), Fr(1, 16), Fr(1, 32)]


def best_delta(eps):
    """|x − 2| < δ ⇒ |x² − 4| < ε 的最大 δ：右邊 (2 + δ)² = 4 + ε 比左邊 (2 − δ)² = 4 − ε 緊。"""
    eps = float(eps)
    return math.sqrt(4 + eps) - 2


def _best_delta_bisect(eps):
    """第二法：二分 δ，每次在 |x − 2| < δ 上取樣看 sup |x² − 4| 有沒有超過 ε。"""
    eps = float(eps)
    lo, hi = 0.0, 2.0
    for _ in range(60):
        d = (lo + hi) / 2
        x = 2 + d * np.linspace(-1, 1, 4001)
        if np.abs(x * x - 4).max() <= eps:
            lo = d
        else:
            hi = d
    return lo


def rule_delta(eps):
    """課本式的推導 |x² − 4| = |x − 2||x + 2| < 5|x − 2|（當 |x − 2| < 1）⇒ δ = min(1, ε/5)。"""
    return min(Fr(1), Fr(eps) / 5)


# ============================================================== 23 沿直線的極限（§4.5–4.7，習題 4.11）
def f_xy(x, y):
    with np.errstate(invalid="ignore", divide="ignore"):
        return x * y / (x * x + y * y)


def line_limit(m):
    """xy/(x² + y²) 沿 y = mx（x ≠ 0）是常數 m/(1 + m²)。"""
    m = Fr(m)
    return m / (1 + m * m)


LINE_M = [Fr(0), Fr(1), Fr(-1), Fr(2), Fr(1, 2), Fr(-2), Fr(-1, 2)]


def f_411b(x, y):
    """習題 4.11(b)：(xy)² / ((xy)² + (x − y)²)。"""
    with np.errstate(invalid="ignore", divide="ignore"):
        u = (x * y) ** 2
        return u / (u + (x - y) ** 2)


def line_limit_411b(m, xs=(1e-3, 1e-5, 1e-7)):
    """沿 y = mx 走向原點的值（數值）：m ≠ 1 → 0，m = 1 → 1。"""
    return [float(f_411b(x, m * x)) for x in xs]


# ============================================================== 24 Thomae 函數（習題 4.16 的 h）
THOMAE_N = 90


def thomae_points(N=THOMAE_N):
    """[0,1] 裡分母 ≤ N 的最簡分數 m/n 與 h = 1/n：[(x, h, n)]（0 = 0/1、1 = 1/1 的 h 都是 1）。"""
    out = []
    for n in range(1, N + 1):
        for m in range(0, n + 1):
            if math.gcd(m, n) == 1:
                out.append((m / n, 1 / n, n))
    return out


def count_above(eps):
    """{x ∈ [0,1] : h(x) ≥ eps} 的個數 = 分母 ≤ 1/eps 的最簡分數（Farey 數列 F_N 的長度）——有限個。"""
    N = math.floor(1 / Fr(eps))
    return sum(1 for n in range(1, N + 1) for m in range(n + 1) if math.gcd(m, n) == 1)


def _count_above_phi(eps):
    """第二法：1 + Σ_{n ≤ N} φ(n)（φ 用質因數分解算）。"""
    N = math.floor(1 / Fr(eps))

    def phi(n):
        r, k, p = n, n, 2
        while p * p <= k:
            if k % p == 0:
                while k % p == 0:
                    k //= p
                r -= r // p
            p += 1
        if k > 1:
            r -= r // k
        return r
    return 1 + sum(phi(n) for n in range(1, N + 1))


THOMAE_X0 = 1 / SQRT2                            # 示範的無理點
THOMAE_DELTAS = [Fr(1, 10), Fr(1, 100), Fr(1, 1000)]


def _mpfrac(x):
    return Fr(mpmath.nstr(x, 45, strip_zeros=False))


def simplest_open(lo, hi):
    """開區間 (lo, hi)（0 ≤ lo < hi，Fraction）裡分母最小的有理數：Stern–Brocot 遞迴（同 topo_forms.simplest_between）。"""
    n = lo.numerator // lo.denominator
    if n + 1 < hi:
        return Fr(n + 1)
    lo2, hi2 = lo - n, hi - n
    if lo2 == 0:
        inv = Fr(math.floor(1 / hi2) + 1)
    else:
        inv = simplest_open(1 / hi2, 1 / lo2)
    return n + 1 / inv


def qmin_near(delta):
    """(x₀ − δ, x₀ + δ)，x₀ = 1/√2，裡分母最小的有理數 m/n；這個窗裡 h ≤ 1/n。"""
    x0 = 1 / mpmath.sqrt(2)
    return simplest_open(_mpfrac(x0 - mpmath.mpf(delta.numerator) / delta.denominator),
                         _mpfrac(x0 + mpmath.mpf(delta.numerator) / delta.denominator))


def _qmin_brute(delta):
    """第二法：q = 1, 2, … 逐一看 (x₀ − δ, x₀ + δ) 裡有沒有 p/q（mpmath 比較）。"""
    x0 = 1 / mpmath.sqrt(2)
    d = mpmath.mpf(delta.numerator) / delta.denominator
    for q in range(1, 100000):
        p = int(mpmath.floor((x0 - d) * q)) + 1
        if mpmath.mpf(p) / q < x0 + d:
            return Fr(p, q)
    raise ValueError


# ============================================================== 25 開集的逆像（§4.12）：f(z) = |z² − 1|
CASS_LEVELS = [Fr(k, 4) for k in range(13)]     # 0, 1/4, …, 3：逆像 f⁻¹((k/4, (k+1)/4))，k = 0..11
CASS_BOX = (-2.1, 2.1, -1.5, 1.5)               # f ≤ 3 ⇒ |x| ≤ 2、|y| ≤ √2：所有色帶都在框裡


def cassini(X, Y):
    """|z² − 1| = |z − 1|·|z + 1|（Cassini 卵形線的「高度」）。"""
    return np.hypot(X * X - Y * Y - 1, 2 * X * Y)


def band_components(a, b):
    """理論：f⁻¹((a, b)) 的連通成分數。b ≤ 1：兩塊（各圍住 ±1）；否則一塊（含 a < 1 < b：經過原點附近接起來）。"""
    return 2 if b <= 1 else 1


def _band_components_grid(a, b, n):
    """第二法：n×n 格點上 a < f < b 的像素做 8 連通標記（scipy.ndimage.label）。n 用奇數，格點才含 x = 0 那一行。"""
    from scipy import ndimage
    x0, x1, y0, y1 = CASS_BOX
    xs = np.linspace(x0, x1, n)
    ys = np.linspace(y0, y1, int(n * (y1 - y0) / (x1 - x0)) | 1)
    X, Y = np.meshgrid(xs, ys)
    F = cassini(X, Y)
    M = (F > float(a)) & (F < float(b))
    _, k = ndimage.label(M, structure=np.ones((3, 3)))
    return k


def cassini_oval(c, m=1200):
    """等高線 |z² − 1| = c 的折線（極座標 r² = cos 2θ ± √(c² − sin² 2θ)）：c < 1 兩個卵形、c = 1 雙紐線、c > 1 一圈。"""
    c = float(c)
    if c > 1:
        t = np.linspace(0, 2 * np.pi, m)
        r = np.sqrt(np.cos(2 * t) + np.sqrt(c * c - np.sin(2 * t) ** 2))
        return [np.c_[r * np.cos(t), r * np.sin(t)]]
    if c == 1:
        out = []
        for s in (1, -1):
            t = np.linspace(-np.pi / 4, np.pi / 4, m)
            r = np.sqrt(np.maximum(2 * np.cos(2 * t), 0))
            out.append(s * np.c_[r * np.cos(t), r * np.sin(t)])
        return out
    tm = 0.5 * math.asin(c)
    t = tm * np.sin(np.linspace(-np.pi / 2, np.pi / 2, m // 2))          # 端點附近加密
    q = np.sqrt(np.maximum(c * c - np.sin(2 * t) ** 2, 0))
    up = np.sqrt(np.cos(2 * t) + q)
    dn = np.sqrt(np.maximum(np.cos(2 * t) - q, 0))
    P = np.r_[np.c_[up * np.cos(t), up * np.sin(t)], np.c_[dn * np.cos(t), dn * np.sin(t)][::-1]]
    P = np.r_[P, P[:1]]
    return [P, -P]


CASS_BALL = Fr(6, 5)                              # f(B(0; 6/5)) = [0, 61/25)：開集的像不開


def cassini_ball_image():
    """f 在開圓盤 |z| < 6/5 上的值域：最小 0（在 ±1 取到）、上確界 (6/5)² + 1 = 61/25（在 ±(6/5)i，不在開圓盤裡，取不到）。"""
    return Fr(0), CASS_BALL ** 2 + 1


# ============================================================== 26 e^{2πix} 捲成圓（定理 4.29 的反例）
WRAP_T = [Fr(j, 8) for j in range(9)]            # 彎曲程度 t：曲率 t 的圓弧，長度 2π；t = 1 是單位圓


def wrap_arc(t, s):
    """長 2π 的線段 [0, 2π)（弧長 s = 2πx）彎成曲率 t 的圓弧：起點 (0,0)、起點切線朝右。"""
    t = float(t)
    s = np.asarray(s, float)
    if t == 0:
        return np.c_[s, np.zeros_like(s)]
    return np.c_[np.sin(t * s) / t, (1 - np.cos(t * s)) / t]


def circ_gap(n):
    """xₙ = 1 − 1/n：|e^{2πixₙ} − e^{0}| = 2 sin(π/n)。"""
    return 2 * math.sin(math.pi / n)


def _circ_gap_direct(n):
    z = complex(math.cos(2 * math.pi * (1 - 1 / n)), math.sin(2 * math.pi * (1 - 1 / n)))
    return abs(z - 1)


# ============================================================== 27 Bolzano／介值（§4.15）
def p27(x):
    """(T₅(x) + x)/2 = 8x⁵ − 10x³ + 3x：p(−1) = −1、p(1) = 1，中間有 4 個極值。"""
    x = np.asarray(x, float)
    return 8 * x ** 5 - 10 * x ** 3 + 3 * x


P27_COEF = [8, 0, -10, 0, 3, 0]                   # numpy.roots 的係數（高次在前）
K27 = [Fr(-19, 20) + Fr(j, 10) for j in range(20)]   # −0.95, −0.85, …, 0.95


def crossings(k):
    """p(x) = k 在 [−1, 1] 的根（numpy.roots，取實根）。"""
    c = list(P27_COEF)
    c[-1] -= float(k)
    r = np.roots(c)
    r = np.sort(r[np.abs(r.imag) < 1e-9].real)
    return r[(r >= -1) & (r <= 1)]


def _crossings_grid(k, n=200001):
    """第二法：細格點上 p − k 變號的次數。"""
    x = np.linspace(-1, 1, n)
    s = np.sign(p27(x) - float(k))
    return int(np.count_nonzero(s[1:] * s[:-1] < 0))


def last_crossing(k):
    """Apostol 證明裡的 c = sup{x ∈ [−1,1] : p(x) ≤ k}：就是最大的根。"""
    return float(crossings(k)[-1])


def _sup_A(k, n=200001):
    x = np.linspace(-1, 1, n)
    return float(x[p27(x) <= float(k)].max())


def p27_extrema():
    """p′(x) = 40x⁴ − 30x² + 3 = 0 ⇒ x² = (15 ± √105)/40；回傳 [(x, p(x))]（由左到右）。"""
    xs = sorted(s * math.sqrt((15 + e * math.sqrt(105)) / 40) for s in (1, -1) for e in (1, -1))
    return [(x, float(p27(x))) for x in xs]


# ============================================================== 28 拓撲學家的正弦曲線（§4.18，圖 4.5）
def sine_zeros(k):
    """y = sin(1/x) 的零點 x = 1/(kπ) → 0：(0, 0) 是曲線的聚點，又在線段上，所以集合連通。"""
    return 1 / (k * math.pi)


SINE_N = [2, 5, 10, 20, 50]


def sine_length(n):
    """曲線在 [1/(nπ), 1/π] 上的弧長：u = 1/x 代換後 ∫_π^{nπ} √(1 + u⁴cos²u)/u² du（mpmath 分段積分）。"""
    f = lambda u: mpmath.sqrt(1 + u ** 4 * mpmath.cos(u) ** 2) / u ** 2   # noqa: E731
    pts = [mpmath.pi * (k + mpmath.mpf(1) / 2 * j) for k in range(1, n) for j in (0, 1)] + [n * mpmath.pi]
    return float(mpmath.quad(f, pts))


def _sine_length_poly(n, m=4000):
    """第二法：每個半週期取 m 點的折線長度。"""
    L = 0.0
    for k in range(1, n):
        u = np.linspace(k * math.pi, (k + 1) * math.pi, m)
        x = 1 / u
        y = np.sin(u)
        L += np.hypot(np.diff(x), np.diff(y)).sum()
    return L


# ============================================================== 29 收縮與不動點（§4.21）
def newton_iter(x0, n):
    """習題 4.68(b)：f(x) = (x + 2/x)/2（Fraction 精確）。"""
    x = Fr(x0)
    out = [x]
    for _ in range(n):
        x = (x + 2 / x) / 2
        out.append(x)
    return out


def _newton_from_pell(n):
    """第二法：從 1 出發的第 k 個迭代 = Pell 的第 2ᵏ 項 a/b（平方遞推，習題 4.4）。"""
    return [Fr(*pell(2 ** k)) for k in range(n + 1)]


def cos_iter(x0, n):
    out = [float(x0)]
    for _ in range(n):
        out.append(math.cos(out[-1]))
    return out


DOTTIE = float(mpmath.findroot(lambda x: mpmath.cos(x) - x, 0.74))
COS_ALPHA = math.sin(1.0)                         # [0,1] 上 |cos x − cos y| ≤ sin 1·|x − y|


def _dottie_bisect():
    lo, hi = 0.0, 1.0
    for _ in range(80):
        m = (lo + hi) / 2
        if math.cos(m) - m > 0:
            lo = m
        else:
            hi = m
    return lo


def cos_steps(tol=1e-6, x0=1.0):
    """實際要幾步 |xₙ − p| < tol；以及定理 4.48 證明的界 c αⁿ/(1 − α) < tol 保證的步數（c = |x₁ − x₀|）。"""
    x, n = x0, 0
    while abs(x - DOTTIE) >= tol:
        x = math.cos(x)
        n += 1
    c = abs(math.cos(x0) - x0)
    m = 0
    while c * COS_ALPHA ** m / (1 - COS_ALPHA) >= tol:
        m += 1
    return n, m


def _cos_steps_mp(tol=1e-6):
    p = mpmath.findroot(lambda x: mpmath.cos(x) - x, 0.74)
    x, n = mpmath.mpf(1), 0
    while abs(x - p) >= tol:
        x = mpmath.cos(x)
        n += 1
    return n


NEWTON_SEEDS = [Fr(1), Fr(4)]
COS_SEEDS = [0.0, 1.0, 1.5]


# ============================================================== 30 單調函數的跳躍（§4.23、習題 4.63）
def jump_rationals(N=10):
    """(0,1) 的有理數依分母、再依分子排：1/2, 1/3, 2/3, 1/4, 3/4, 1/5, …（分母 ≤ N）。第 k 個跳 2⁻ᵏ。"""
    return [Fr(m, n) for n in range(2, N + 1) for m in range(1, n) if math.gcd(m, n) == 1]


JUMP_Q = jump_rationals()                         # 31 個


def jump_F(x, K=None):
    """F(x) = Σ_{q_k < x} 2⁻ᵏ（嚴格小於：左連續，F(c) = F(c−)）。"""
    Q = JUMP_Q if K is None else JUMP_Q[:K]
    x = Fr(x)
    return sum((Fr(1, 2 ** (k + 1)) for k, q in enumerate(Q) if q < x), Fr(0))


def jump_F_right(x, K=None):
    """F(x+) = Σ_{q_k ≤ x} 2⁻ᵏ。"""
    Q = JUMP_Q if K is None else JUMP_Q[:K]
    x = Fr(x)
    return sum((Fr(1, 2 ** (k + 1)) for k, q in enumerate(Q) if q <= x), Fr(0))


def jumps_at_least(eps, K=None):
    """跳 ≥ eps 的點數（實際）；習題 4.63 的上界是 (F(1) − F(0))/eps。"""
    Q = JUMP_Q if K is None else JUMP_Q[:K]
    return sum(1 for k in range(len(Q)) if Fr(1, 2 ** (k + 1)) >= eps)


def _jump_F_numeric(x, K=None):
    """第二法：在 x 左右兩側用浮點直接求和取極限（x ± 1e−9）。"""
    Q = JUMP_Q if K is None else JUMP_Q[:K]
    q = np.array([float(v) for v in Q])
    w = 0.5 ** np.arange(1, len(Q) + 1)
    x = float(x)
    return w[q < x - 1e-9].sum(), w[q < x + 1e-9].sum()


# ============================================================== Sage 對照
def sage_values():
    """和 sage_check/limit_forms_sage.py 同樣的數字，由本模組算。"""
    return {
        "pell": [list(p) for p in PELL],
        "pell_norm": [a * a - 2 * b * b for a, b in PELL],
        "sqrt2_err": [round(sqrt2_err(n), 15) for n in range(1, 9)],
        "cauchy_N_1000": cauchy_N(Fr(1, 1000)),
        "best_delta": [round(best_delta(e), 14) for e in EPS22],
        "line_limit": [str(line_limit(m)) for m in LINE_M],
        "limit_411b": [round(line_limit_411b(m)[-1], 6) for m in (0, 2, 1, -1)],
        "farey_len": [count_above(Fr(1, n)) for n in (5, 10, 20)],
        "qmin_near": [str(qmin_near(d)) for d in THOMAE_DELTAS],
        "circ_gap": [round(circ_gap(n), 14) for n in (2, 4, 10, 100)],
        "cross_count": [len(crossings(k)) for k in K27],
        "last_cross": [round(last_crossing(k), 10) for k in K27],
        "p27_ext": [round(v, 12) for _, v in p27_extrema()],
        "sine_len": [round(sine_length(n), 9) for n in SINE_N],
        "newton": [str(v) for v in newton_iter(1, 4)],
        "dottie": round(DOTTIE, 14),
        "cos_steps": list(cos_steps()),
        "jump_half": [str(jump_F(Fr(1, 2))), str(jump_F_right(Fr(1, 2)))],
        "jump_total": str(jump_F(2)),
    }


def check_sage():
    if not SAGE_JSON.exists():
        print("（找不到", SAGE_JSON.name, "，Sage 未對照）")
        return False
    S = json.loads(SAGE_JSON.read_text(encoding="utf-8"))["values"]
    M = sage_values()
    for k, v in S.items():
        m = M[k]
        if isinstance(v, list) and v and isinstance(v[0], float):
            assert np.allclose(v, m, rtol=1e-9, atol=1e-12), (k, v, m)
        elif isinstance(v, float):
            assert abs(v - m) < 1e-10, (k, v, m)
        else:
            assert v == m, (k, v, m)
    assert set(S) == set(M), set(S) ^ set(M)
    return True


def check():
    # 21：Pell = 連分數漸近分數；範數 ±1；誤差兩法；Cauchy 的 N；每一列的刻度
    assert PELL == _convergents(8) == [(1, 1), (3, 2), (7, 5), (17, 12), (41, 29), (99, 70), (239, 169), (577, 408)]
    assert [a * a - 2 * b * b for a, b in PELL] == [(-1) ** n for n in range(1, 9)]
    for n in range(1, 9):
        assert abs(sqrt2_err(n) - _sqrt2_err_mp(n)) < 1e-15 * max(1, sqrt2_err(n) * 1e3), n
    r = ratios(8)
    assert [abs(r[i + 1] - r[i]) for i in range(5)] == [Fr(1, 2), Fr(1, 10), Fr(1, 60), Fr(1, 348), Fr(1, 2030)]
    assert cauchy_N(Fr(1, 1000)) == 5
    for h, Q in SQ_ROWS:
        T = sqrt2_ticks(h, Q)
        brute = {(p, q) for q in range(1, Q + 1) for p in range(math.floor(q * (SQRT2 - h)) - 1, math.ceil(q * (SQRT2 + h)) + 2)
                 if math.gcd(p, q) == 1 and abs(Fr(p, q) - Fr(SQRT2)) < Fr(h)}
        assert set(T) == brute, (h, Q)
        assert 40 <= len(T) <= 400, (h, Q, len(T))
    # 22：最大 δ：公式 vs 二分取樣；課本 δ = min(1, ε/5) 都 ≤ 最大 δ
    for e in EPS22:
        assert abs(best_delta(e) - _best_delta_bisect(e)) < 1e-9, e
        assert float(rule_delta(e)) <= best_delta(e)
        assert (2 - best_delta(e)) ** 2 > 4 - float(e)        # 左邊不是瓶頸
    assert f"{best_delta(Fr(1, 2)):.4f}" == "0.1213" and rule_delta(Fr(1, 2)) == Fr(1, 10)
    # 23：沿直線是常數（數值）；習題 4.11(b) 沿直線 → 0、沿 y = x 是 1；兩個累次極限都是 0
    for m in LINE_M:
        xs = np.array([0.3, 1e-2, 1e-5, -1e-7])
        assert np.allclose(f_xy(xs, float(m) * xs), float(line_limit(m)), atol=1e-12), m
    assert [line_limit(m) for m in (0, 1, -1, 2)] == [0, Fr(1, 2), Fr(-1, 2), Fr(2, 5)]
    for m in (0, 2, -1):
        assert max(line_limit_411b(m)[1:]) < 1e-8, m
    assert line_limit_411b(1) == [1.0, 1.0, 1.0]
    assert abs(f_411b(1e-8, 0.3)) < 1e-14 and abs(f_411b(0.3, 1e-8)) < 1e-14
    # 24：h ≥ ε 的點有限：Farey 長度兩法；x₀ = 1/√2 附近的最小分母兩法
    for n in (5, 10, 20, 37):
        assert count_above(Fr(1, n)) == _count_above_phi(Fr(1, n))
    assert count_above(Fr(1, 10)) == 33
    for d in THOMAE_DELTAS:
        assert qmin_near(d) == _qmin_brute(d), d
    # 25：成分數：理論 vs 格點標記（兩種解析度）；卵形線上 f = c；開圓盤的像
    for k in range(12):
        a, b = CASS_LEVELS[k], CASS_LEVELS[k + 1]
        for n in (901, 1501):           # 奇數：格點含 x = 0 這一行（上面 f ≥ 1），兩塊之間只隔原點
            assert _band_components_grid(a, b, n) == band_components(a, b), (k, n)
    for c in (0.5, 1.0, 2.0):
        for P in cassini_oval(c):
            assert np.allclose(cassini(P[:, 0], P[:, 1]), c, atol=1e-6), c
    th = np.linspace(0, 2 * np.pi, 20001)
    rr = np.linspace(0, 1.2, 1201)[:-1]
    R, T = np.meshgrid(rr, th)
    V = cassini(R * np.cos(T), R * np.sin(T))
    lo, hi = cassini_ball_image()
    assert V.min() < 1e-3 and V.max() < float(hi) and float(hi) - V.max() < 1e-2
    # 26：兩法；n = 10 是 (√5 − 1)/2
    for n in (2, 3, 4, 10, 100):
        assert abs(circ_gap(n) - _circ_gap_direct(n)) < 1e-12
    assert abs(circ_gap(10) - (math.sqrt(5) - 1) / 2) < 1e-14
    assert np.allclose(wrap_arc(1, np.array([0, 2 * np.pi])), [[0, 0], [0, 0]], atol=1e-12)
    # 27：根的個數兩法；sup A = 最大根；極值
    for k in K27:
        assert len(crossings(k)) == _crossings_grid(k), k
        assert abs(last_crossing(k) - _sup_A(k)) < 2e-5, k
    assert [len(crossings(k)) for k in K27] == [1, 1, 1, 3, 3, 3, 3, 3, 3, 5, 5, 3, 3, 3, 3, 3, 3, 1, 1, 1]
    ex = p27_extrema()
    xs = np.linspace(-1, 1, 400001)
    assert abs(max(v for _, v in ex) - p27(xs[(xs > 0) & (xs < 0.6)]).max()) < 1e-9
    # 28：零點；弧長兩法；弧長 ≥ 2(n − 1)
    for n in SINE_N:
        L = sine_length(n)
        assert abs(L - _sine_length_poly(n)) < 1e-4 * L, n
        assert L >= 2 * (n - 1)
    # 29：Newton 兩法；Dottie 兩法；步數兩法
    assert newton_iter(1, 4) == _newton_from_pell(4) == [1, Fr(3, 2), Fr(17, 12), Fr(577, 408), Fr(665857, 470832)]
    for k, v in enumerate(newton_iter(1, 4)):
        assert abs(float(v) - SQRT2) <= 2.0 ** -k
    assert abs(DOTTIE - _dottie_bisect()) < 1e-15 and f"{DOTTIE:.10f}" == "0.7390851332"
    n, m = cos_steps()
    assert n == _cos_steps_mp() and n < m
    # 30：F(1/2−) = F(1/2)、F(1/2+)：Fraction vs 浮點；總和；跳 ≥ 2⁻ʲ 恰 j 個 ≤ 2ʲ（習題 4.63 的界）
    a, b = _jump_F_numeric(Fr(1, 2))
    assert abs(float(jump_F(Fr(1, 2))) - a) < 1e-15 and abs(float(jump_F_right(Fr(1, 2))) - b) < 1e-15
    assert jump_F_right(Fr(1, 2)) - jump_F(Fr(1, 2)) == Fr(1, 2)
    assert jump_F(Fr(1, 2), 6) == Fr(21, 64) and jump_F_right(Fr(1, 2), 6) == Fr(53, 64)     # 和 apostol_ma 的 ML.R408 一致
    assert len(JUMP_Q) == 31 and jump_F(2) == 1 - Fr(1, 2 ** 31)
    for j in range(1, 8):
        assert jumps_at_least(Fr(1, 2 ** j)) == j <= 2 ** j
    sg = check_sage()
    if sg:
        S = json.loads(SAGE_JSON.read_text(encoding="utf-8"))
        print("limit_forms：Sage 對照", len(S["values"]), "項一致（" + S["sage"] + "）")
    else:
        print("limit_forms：找不到 Sage 結果，只做了本機的兩法核對（Sage 未對照）")
    print("limit_forms：全部驗證通過")


if __name__ == "__main__":
    check()
