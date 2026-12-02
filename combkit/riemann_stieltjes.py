"""
riemann_stieltjes.py（由 apostol_ma 的 codes\\utils\\ma_rs.py 同步）—— Apostol《Mathematical Analysis》第 7 章 The Riemann–Stieltjes Integral 的數學（場景記作 RS：from combkit import riemann_stieltjes as RS）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。純 Python：fractions、math、numpy、scipy；
check() 的第二法用 sympy、細分割的和或另一種算法；每個數字兩種獨立算法；最後讀 sage_check\\ma_rs_sage.json 和 SageMath 10.9 的結果比對。）

共用工具
    uniform(a, b, n)：等分分割（Fraction）；tags(P, mode)：每段取左端 "left"、右端 "right"、中點 "mid"
    rs_sum(f, alpha, P, ts)：Riemann–Stieltjes 和 S(P, f, α) = Σ f(t_k)Δα_k（P、ts 是 Fraction 且 f、α 回傳 Fraction 時是精確值）
    darboux(bounds, alpha, P)：上和、下和 (U, L) = (Σ M_k Δα_k, Σ m_k Δα_k)；bounds(a, b) 回傳 f 在 [a, b] 上的 (inf, sup)
    bounds_mono(f)：單調函數的 (inf, sup)；bounds_crit(f, crit)：端點與 [a, b] 內臨界點的 min、max
    floor_(x)：最大整數 [x]；saw(x) = ((x)) = x − [x]

一、Riemann–Stieltjes 和（§7.1–7.4，A701）
    R701：f = x、α = x² 在 [0, 1]：n = 4 的 Δα_k = 1/16, 3/16, 5/16, 7/16；左端 17/32、右端 25/32、中點 21/32；∫ = 2/3
          n = 4, 8, 16, 64 的左端和、右端和；線性：∫x d(x² + 3x) = 2/3 + 3/2 = 13/6、∫(2x + 1) d(x²) = 4/3 + 1 = 7/3
          可加：∫_0^{1/2} + ∫_{1/2}^1 = 1/12 + 7/12；習題 7.1：∫dα = α(b) − α(a)
二、分部積分與換變數（§7.5–7.6、§7.21，A702）
    R702：f = x²、α = x³ 在 [0, 1]：∫f dα = 3/5、∫α df = 2/5，和 = f(1)α(1) − f(0)α(0) = 1
          證明的「合併分割」：P = {0, 1/3, 2/3, 1}、t = {1/6, 1/2, 5/6}：A − S(P, α, f) = S(P′, f, α)（P′ = P ∪ {t_k}，精確相等）
          定理 7.7：x = g(y) = y²：∫_0^1 y² d(y⁴) = 2/3；遞減的 g(y) = 1 − y：∫_1^0 (1 − y) d((1 − y)²) = 2/3
          定理 7.36（g 不單調）：f = x²、g = sin 在 [0, 5π/2]：三段 1/3、−2/3、2/3，合計 1/3 = ∫_0^1 x² dx
三、化成 Riemann 積分、階梯積分子、有限和（§7.7–7.9，A703）
    R703：定理 7.8：∫_0^2 x d(x²) = ∫2x² dx = 16/3；α = x² 的均值定理點剛好是中點：n = 4 的和 21/4
          定理 7.9：step3(x) = 0（x < 1）、1（x = 1）、3（x > 1）在 [0, 2]，f = x² + 1：∫ = f(1)·3 = 6；中點和 n = 4, 8, 64 → 6
          書上的例子：α_0(x) = 0（x ≠ 0）、α_0(0) = −1 在 [−1, 1]；f = 1 → 0；f(0) 改成 2 → 和可以是 −1、0、1 ⇒ 不存在
          定理 7.12：∫_0^4 x² d[x] = 1 + 4 + 9 + 16 = 30；混合積分子 ∫_0^3 x² d(x + [x]) = 9 + 14 = 23（非書上）
四、Euler 求和公式（§7.10、習題 7.6–7.10，A704）
    R704：Σ_{k=1}^{10} k = 50 + 5 + 0 = 55；Σ_{k=1}^{4} k² = 64/3 + 26/3 = 30
          習題 7.6(b)：H_N = log N + 1 − I_N，I_N = ∫_1^N ((x))/x² dx：N = 1, 2, 5, 10, 100, 1000；I_∞ = 1 − γ
          習題 7.9：log n! − [(n + 1/2) log n − n + 1] → log√(2π) − 1 ≈ −0.0811：n = 1, 2, 5, 10, 100
          習題 7.10：π(x)、θ(x) = Σ_{p ≤ x} log p = π(x) log x − ∫_2^x π(t)/t dt：x = 10, 30, 100
五、上和、下和、上下積分（§7.11–7.12，A705）
    R705：x² 在 [0, 1] 的 n 等分：U = (n + 1)(2n + 1)/(6n²)、L = (n − 1)(2n − 1)/(6n²)、U − L = 1/n（n = 4, 8, 16, 64）
          sin πx：{0, 1/2, 1} → U = 1、L = 0；加 1/4、3/4 → U = (2 + √2)/4、L = √2/4；∫ = 2/π
          定理 7.15(ii)：P1 = {0, 1/3, 2/3, 1}、P2 = {0, 1/2, 1}：L(P1) = √3/6 ≤ L(P) ≤ U(P) = (1 + √3)/3 ≤ U(P2) = 1
          f = x、α = x²：U − L = 1/n；Dirichlet χ_Q：U = 1、L = 0；習題 7.11(b)(c)：f = χ_Q、g = 1 − χ_Q：上積分 1 < 2、下積分 1 > 0
六、Riemann 條件、比較、有界變差積分子（§7.13–7.15，A706）
    R706：單調 f、α = x 的 n 等分：U − L = [f(b) − f(a)](b − a)/n（差的長條疊成一根）；第 6 章的跳躍函數 jumpy：U − L = 2/n，∫ = 5/6
          習題 7.12：f = 2χ_Q − 1：U = 1、L = −1，|f| = 1 可積；2fg = (f + g)² − f² − g²
          α = sin = V − D 在 [0, 2π]：∫cos d(sin) = π = ∫cos dV − ∫cos dD = 0 − (−π)
          分解不唯一的陷阱：α_1 = α_2 = H（在 c 右不連續），f = H：∫f dα_1 不存在，但 α = α_1 − α_2 = 0
          定理 7.26：f = x、g = 2x、G = x²：∫x·2x dx = ∫x d(x²) = 2/3
七、存在的充分與必要條件（§7.16–7.17，A707）
    R707：定理 7.27：∫_0^1 x d(jumpy) = 1/2 + Σ(1 − 2^{−k})2^{−k} = 1/2 + 2/3 = 7/6；U − L ≤ (1/n)·2
          習題 7.26：stair26(x) = 2^{−n}（2^{−n−1} < x ≤ 2^{−n}）：∫ = 2/3；F(x) = xA(x) − A(x)²/3
          定理 7.29：f = α = H（H(c) = 0）：和是 0 或 1 ⇒ 不存在；習題 7.3(b)：定義 7.1 下 = 0，範數定義下和是 0 或 1
八、均值定理與基本定理（§7.18–7.20、§7.22，A708）
    R708：∫_0^π sin = 2 = cπ，c = 2/π = sin x_0，x_0 = 0.6901；∫_0^1 x d(x²) = 2/3 = f(2/3)·1
          定理 7.31：f = x²、α = x：1/3 = f(0)x_0 + f(1)(1 − x_0) ⇒ x_0 = 2/3；Bonnet：∫_0^1 x cos πx dx = −2/π² = ∫_{x_0}^1 cos πx dx ⇒ x_0 = 0.2197 或 0.7803
          定理 7.32：f = x、α = x + [x] 在 [0, 2]：F(1−) = 1/2、F(1) = 3/2、F(2) = 5；f = [2x]：F 在 1/2 有尖角
          定理 7.34：g = x² sin(1/x)：g′ 有界、只在 0 不連續 ⇒ ∫_0^1 g′ = g(1) − g(0) = sin 1
九、帶參數的積分（§7.23–7.25、習題 7.19、7.25，A709）
    R709：∫_0^1 x^y dx = 1/(y + 1)、對 y 微分 ∫x^y log x dx = −1/(y + 1)²；∫_0^3 cos(xy) d[x] = cos y + cos 2y + cos 3y
          習題 7.19：f(x) + g(x) = π/4（x = 0, 0.5, 1, 2, 3）⇒ ∫_0^∞ e^{−t²} dt = √π/2
          定理 7.41：f = x + y、α = x²（[0, 1]）、β = [y]（[0, 2]）：兩種次序都是 13/3
          習題 7.25：f = 1（x 有理）、2y（x 無理）：∫_0^1 f dy = 1；∫_0^1 f dx 的上下積分 max(1, 2y)、min(1, 2y)
十、Lebesgue 準則與複數值積分（§7.26–7.27、習題 7.28–7.32，A710）
    R710：有理數的覆蓋 ε/2^k；Cantor 集 A_n 的長度 (2/3)^n；Thomae 函數（習題 7.28，G(n) = 1/n）：ω = f（有理）、0（無理）
          J_{1/q} 的點數 = Farey 數列 F_q 的長度 3, 5, 7, 11, 13（q = 2..6）；上和 n = 10, 100, 1000 → 0
          習題 7.29：g∘f = χ_Q 不可積；定理 7.50：∫_0^{2π} e^{−it} d(e^{it}) = 0 − 0 + i(π + π) = 2πi
    RS_ROWS、RS_COLS、RS_BOARD[(row, col)] = (state, 理由 TeX)、RS_STAGES：「積分存在嗎」記分板（主線，非書上）
十一、card_values(code)（A701–A710）、check()
"""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import erf

if __name__ == "__main__":                                   # 直接執行本檔時讓 codes\ 可以 import
    import sys as _sys
    _sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from combkit import bounded_variation as BV  # noqa: E402

SAGE_DIR = Path(__file__).resolve().parent / "data"
PI = math.pi
GAMMA = 0.57721566490153286061


# =============================================================================
# 共用工具
# =============================================================================
def uniform(a, b, n):
    a, b = Fr(a), Fr(b)
    return [a + (b - a) * k / n for k in range(n + 1)]


def tags(P, mode="mid"):
    if mode == "left":
        return list(P[:-1])
    if mode == "right":
        return list(P[1:])
    return [(a + b) / 2 for a, b in zip(P, P[1:])]


def rs_sum(f, alpha, P, ts):
    return sum(f(t) * (alpha(b) - alpha(a)) for a, b, t in zip(P, P[1:], ts))


def darboux(bounds, alpha, P):
    U = L = 0
    for a, b in zip(P, P[1:]):
        m, M = bounds(a, b)
        d = alpha(b) - alpha(a)
        U += M * d
        L += m * d
    return U, L


def bounds_mono(f):
    return lambda a, b: tuple(sorted((f(a), f(b))))


def bounds_crit(f, crit=()):
    def bd(a, b):
        vs = [f(a), f(b)] + [f(c) for c in crit if a < c < b]
        return min(vs), max(vs)
    return bd


def floor_(x):
    return math.floor(x)


def saw(x):
    return x - math.floor(x)


def sq(x):
    return x * x


def cube(x):
    return x * x * x


def ident(x):
    return x


# =============================================================================
# 一、Riemann–Stieltjes 和（A701）
# =============================================================================
R701_N = [4, 8, 16, 64]


def _r701():
    P4 = uniform(0, 1, 4)
    left = {n: rs_sum(ident, sq, uniform(0, 1, n), tags(uniform(0, 1, n), "left")) for n in R701_N}
    right = {n: rs_sum(ident, sq, uniform(0, 1, n), tags(uniform(0, 1, n), "right")) for n in R701_N}
    return dict(P=P4, dalpha=[sq(b) - sq(a) for a, b in zip(P4, P4[1:])],
                left4=left[4], right4=right[4], mid4=rs_sum(ident, sq, P4, tags(P4, "mid")), I=Fr(2, 3),
                n=R701_N, left=left, right=right,
                lin_alpha=(Fr(2, 3), Fr(3, 2), Fr(13, 6)),     # ∫x d(x²) + 3∫x dx
                lin_f=(Fr(4, 3), Fr(1), Fr(7, 3)),              # 2∫x d(x²) + ∫1 d(x²)
                split=(Fr(1, 12), Fr(7, 12)), ex71=1)


R701 = _r701()


# =============================================================================
# 二、分部積分與換變數（A702）
# =============================================================================
def _r702():
    P = [Fr(0), Fr(1, 3), Fr(2, 3), Fr(1)]
    ts = [Fr(1, 6), Fr(1, 2), Fr(5, 6)]
    S_af = rs_sum(cube, sq, P, ts)                       # S(P, α, f) = Σ α(t_k) Δf_k，α = x³、f = x²
    Pm = sorted(set(P) | set(ts))
    tm = []                                              # [x_{k−1}, t_k] 取 x_{k−1}；[t_k, x_k] 取 x_k
    for a, t, b in zip(P, ts, P[1:]):
        tm += [a, b]
    S_merged = rs_sum(sq, cube, Pm, tm)                  # S(P′, f, α)
    return dict(I_fa=Fr(3, 5), I_af=Fr(2, 5), A=Fr(1), P=P, ts=ts, S_af=S_af, P_merged=Pm, t_merged=tm, S_merged=S_merged,
                sub_inc=Fr(2, 3), sub_dec=Fr(2, 3),
                sin_pieces=[(0, PI / 2), (PI / 2, 3 * PI / 2), (3 * PI / 2, 5 * PI / 2)],
                sin_vals=[Fr(1, 3), Fr(-2, 3), Fr(2, 3)], sin_total=Fr(1, 3))


R702 = _r702()


# =============================================================================
# 三、化成 Riemann 積分、階梯積分子、有限和（A703）
# =============================================================================
def step3(x):
    """α：0（x < 1）、1（x = 1）、3（x > 1）在 [0, 2]（非書上）。"""
    return 0 if x < 1 else (1 if x == 1 else 3)


def f703(x):
    return x * x + 1


def alpha0(x):
    """書上 §7.8 的例子：α_0(x) = 0（x ≠ 0）、α_0(0) = −1。"""
    return -1 if x == 0 else 0


def f_book2(x):
    """f(0) = 2、其餘 1。"""
    return 2 if x == 0 else 1


def floor_plus(x):
    return x + math.floor(x)


R703_N = [4, 8, 64]


def _book_sums():
    """P 以 0 為分點時 S = f(t_k) − f(t_{k−1})：t 取 0 或不取 0 的四種組合。"""
    out = {}
    for tl in (Fr(-1, 4), Fr(0)):
        for tr in (Fr(0), Fr(1, 4)):
            out[(tl, tr)] = rs_sum(f_book2, alpha0, [Fr(-1), Fr(-1, 2), Fr(0), Fr(1, 2), Fr(1)], [Fr(-3, 4), tl, tr, Fr(3, 4)])
    return out


def _r703():
    P4 = uniform(0, 2, 4)
    return dict(reduce_I=Fr(16, 3), reduce_mid4=rs_sum(ident, sq, P4, tags(P4, "mid")),
                riemann_mid4=sum(m * 2 * m * Fr(1, 2) for m in tags(P4, "mid")),
                step_I=6, step_jump=3, step_n=R703_N,
                step_sums={n: rs_sum(f703, step3, uniform(0, 2, n), tags(uniform(0, 2, n), "mid")) for n in R703_N},
                book_f1=0, book_sums=_book_sums(), book_vals=[-1, 0, 1],
                floor_sum=30, mixed=(Fr(9), Fr(14), Fr(23)))


R703 = _r703()


# =============================================================================
# 四、Euler 求和公式（A704）
# =============================================================================
def H(n):
    return sum(Fr(1, k) for k in range(1, n + 1))


def euler_I(N):
    """I_N = ∫_1^N ((x))/x² dx = Σ_{j=1}^{N−1} [log((j+1)/j) − 1/(j+1)]（逐段積分）。"""
    return sum(math.log((j + 1) / j) - 1 / (j + 1) for j in range(1, N))


def primes_upto(n):
    if n < 2:
        return []
    s = [True] * (n + 1)
    s[0] = s[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = [False] * len(s[i * i::i])
    return [i for i, v in enumerate(s) if v]


def prime_pi(x):
    return len(primes_upto(int(math.floor(x))))


def theta(x):
    return sum(math.log(p) for p in primes_upto(int(math.floor(x))))


def pi_over_t(x):
    """∫_2^x π(t)/t dt（π 是階梯函數，逐段 log）。"""
    ps = primes_upto(int(math.floor(x)))
    edges = ps + [x]
    return sum(k * math.log(edges[k] / edges[k - 1]) for k in range(1, len(edges)))


HARM_N = [1, 2, 5, 10, 100, 1000]
STIR_N = [1, 2, 5, 10, 100]
PRIME_X = [10, 30, 100]


def _r704():
    harm = {N: dict(H=H(N), log=math.log(N), I=euler_I(N), gap=float(H(N)) - math.log(N)) for N in HARM_N}
    stir = {}
    for n in STIR_N:
        lf = math.lgamma(n + 1)
        ap = (n + 0.5) * math.log(n) - n + 1
        stir[n] = dict(logfact=lf, approx=ap, diff=lf - ap)
    primes = {x: dict(pi=prime_pi(x), theta=theta(x), pilog=prime_pi(x) * math.log(x), integral=pi_over_t(x)) for x in PRIME_X}
    return dict(sum_n=10, sum_parts=(Fr(50), Fr(5), Fr(0)), sum_val=55,
                sq_n=4, sq_parts=(Fr(64, 3), Fr(26, 3)), sq_val=30,
                harm=harm, gamma=GAMMA, I_inf=1 - GAMMA,
                stir=stir, stir_lim=0.5 * math.log(2 * PI) - 1,
                primes=primes, primes10=[2, 3, 5, 7], theta10_exact="log 210")


R704 = _r704()


# =============================================================================
# 五、上和、下和、上下積分（A705）
# =============================================================================
R705_N = [4, 8, 16, 64]


def sinpi(x):
    return math.sin(PI * x)


def _r705():
    sqUL = {n: darboux(bounds_mono(sq), ident, uniform(0, 1, n)) for n in R705_N}
    bd = bounds_crit(lambda x: math.sin(PI * float(x)), [Fr(1, 2)])
    P1, P2 = [Fr(0), Fr(1, 3), Fr(2, 3), Fr(1)], [Fr(0), Fr(1, 2), Fr(1)]
    Pc = sorted(set(P1) | set(P2))
    return dict(sq=sqUL, n=R705_N, sq_I=Fr(1, 3),
                sin_coarse=darboux(bd, float, [Fr(0), Fr(1, 2), Fr(1)]),
                sin_fine=darboux(bd, float, uniform(0, 1, 4)), sin_I=2 / PI,
                cross=dict(P1=P1, P2=P2, P=Pc, L1=darboux(bd, float, P1)[1], LP=darboux(bd, float, Pc)[1],
                           UP=darboux(bd, float, Pc)[0], U2=darboux(bd, float, P2)[0]),
                x_dx2={n: darboux(bounds_mono(ident), sq, uniform(0, 1, n)) for n in R705_N},
                dirichlet=(1, 0), ex711=dict(upper_sum=1, upper_parts=2, lower_sum=1, lower_parts=0))


R705 = _r705()


# =============================================================================
# 六、Riemann 條件、比較、有界變差積分子（A706）
# =============================================================================
def _r706():
    jumpy_UL = {}
    for n in (4, 8, 16):
        P = [float(p) for p in uniform(0, 1, n)]
        jumpy_UL[n] = darboux(lambda a, b: (BV.jumpy(a), BV.jumpy(b)), ident, P)
    return dict(sq_gap={n: Fr(1, n) for n in R705_N}, jumpy_gap={n: Fr(2, n) for n in (4, 8, 16)}, jumpy_UL=jumpy_UL,
                jumpy_I=Fr(5, 6), jumpy_parts=(Fr(1, 2), Fr(1, 3)),
                ex712=dict(U=1, L=-1, abs_I=1),
                bv=dict(I=PI, I_V=0.0, I_D=-PI),
                nonunique=dict(sums=[0, 1], alpha=0),
                thm726=Fr(2, 3))


R706 = _r706()


# =============================================================================
# 七、存在的充分與必要條件（A707）
# =============================================================================
def stair26(x):
    """習題 7.26：f(0) = 0；2^{−n−1} < x ≤ 2^{−n} 時 f(x) = 2^{−n}。"""
    if x <= 0:
        return 0.0
    n = math.floor(-math.log2(x)) if x < 1 else 0
    if 2.0 ** (-n) < x:                    # 浮點邊界修正
        n -= 1
    while x <= 2.0 ** (-n - 1):
        n += 1
    return 2.0 ** (-n)


def F26(x):
    """F(x) = xA(x) − A(x)²/3，A(x) = 2^{−[−log x/log 2]}（習題 7.26(b)）。"""
    A = 2.0 ** (-math.floor(-math.log(x) / math.log(2) + 1e-15))
    return x * A - A * A / 3


def heav(x, c=0.5, at=0):
    return 1 if x > c else (at if x == c else 0)


def _r707():
    return dict(jumpy_int=Fr(7, 6), jumpy_parts=(Fr(1, 2), Fr(2, 3)), jumpy_gap={n: Fr(2, n) for n in (4, 8, 16)},
                stair_I=Fr(2, 3), stair_F={0.5: 1 / 6, 0.7: 0.7 - 1 / 3, 0.3: None},
                H_sums=[0, 1], ex73b=dict(def71=0, norm_sums=[0, 1]))


R707 = _r707()
R707["stair_F"][0.3] = F26(0.3)


# =============================================================================
# 八、均值定理與基本定理（A708）
# =============================================================================
def F708(x):
    """F(x) = ∫_0^x t d(t + [t]) 在 [0, 2]。"""
    return x * x / 2 + (1 if x >= 1 else 0) + (2 if x >= 2 else 0)


def F_floor2(x):
    """F(x) = ∫_0^x [2t] dt 在 [0, 1]。"""
    return max(0.0, x - 0.5)


def g734(x):
    return 0.0 if x == 0 else x * x * math.sin(1 / x)


def g734_d(x):
    return 0.0 if x == 0 else 2 * x * math.sin(1 / x) - math.cos(1 / x)


def _r708():
    x0 = math.asin(2 / PI)
    return dict(mvt_I=2, mvt_c=2 / PI, mvt_x0=(x0, PI - x0), mvt_rs=(Fr(2, 3), Fr(2, 3)),
                mvt2=dict(I=Fr(1, 3), x0=Fr(2, 3)),
                bonnet=dict(I=-2 / PI ** 2, B=1, x0=(x0 / PI, 1 - x0 / PI)),
                F=dict(left1=0.5, at1=1.5, at2=5.0), ftc1=dict(corner=0.5, slopes=(0, 1)),
                ftc2=dict(I=math.sin(1.0)))


R708 = _r708()


# =============================================================================
# 九、帶參數的積分（A709）
# =============================================================================
def gauss_f(x):
    return (math.sqrt(PI) / 2 * erf(x)) ** 2


def gauss_g(x):
    return quad(lambda t: math.exp(-x * x * (t * t + 1)) / (t * t + 1), 0, 1, epsabs=1e-14, epsrel=1e-14)[0]


GAUSS_X = [0, 0.5, 1, 2, 3]


def _r709():
    return dict(power=dict(y=[1, 2], F=[Fr(1, 2), Fr(1, 3)], dF=[Fr(-1, 4), Fr(-1, 9)]),
                cos_step=dict(y=PI / 2, F=-1, dF=2),
                gauss={x: (gauss_f(x), gauss_g(x)) for x in GAUSS_X}, quarter_pi=PI / 4, gauss_I=math.sqrt(PI) / 2,
                fubini=dict(inner_y="2x+3", inner_x="2/3+y", I=Fr(13, 3)),
                ex725=dict(y=[Fr(1, 4), Fr(1, 2), Fr(3, 4)], upper=[1, 1, Fr(3, 2)], lower=[Fr(1, 2), 1, 1], dy=1, F_int=1))


R709 = _r709()


# =============================================================================
# 十、Lebesgue 準則與複數值積分（A710）
# =============================================================================
def thomae(x):
    """Fraction 或 float；x = p/q（最簡）→ 1/q，f(0) = 1；無理（float 視為不是有理）→ 0。"""
    if isinstance(x, Fr):
        return Fr(1, x.denominator)
    return 0


def thomae_sup(a, b):
    """[a, b]（Fraction）裡分母最小的有理數 p/q 的 1/q。"""
    q = 1
    while True:
        if -((-a * q) // 1) <= (b * q) // 1:
            return Fr(1, q)
        q += 1


def thomae_upper(n):
    P = uniform(0, 1, n)
    return sum(thomae_sup(a, b) * (b - a) for a, b in zip(P, P[1:]))


def farey_len(q):
    return len({Fr(p, d) for d in range(1, q + 1) for p in range(0, d + 1)})


THOMAE_N = [10, 100, 1000]


def _r710():
    eps = Fr(1, 10)
    return dict(eps=eps, cover=[eps / 2 ** k for k in range(1, len(BV.RATS) + 1)], cover_sum=eps * (1 - Fr(1, 2 ** len(BV.RATS))),
                cantor=[Fr(2, 3) ** n for n in range(1, 7)], cantor_pieces=[2 ** n for n in range(1, 7)],
                farey={q: farey_len(q) for q in range(2, 7)}, thomae_U={n: thomae_upper(n) for n in THOMAE_N},
                complex=dict(parts=(0.0, 0.0, PI, PI), I="2*pi*i"))


R710 = _r710()


# =============================================================================
# 「積分存在嗎」記分板（主線，非書上）
# =============================================================================
RS_ROWS = [("xx2", r"x,\ x^2"), ("floor", r"x^2,\ [x]"), ("book1", r"1,\ \alpha_0"), ("book2", r"f_2,\ \alpha_0"),
           ("ex73b", r"f_c,\ \alpha_c"), ("HH", r"H,\ H"), ("dir", r"\chi_{\mathbf Q},\ x"), ("thomae", r"T,\ x")]
RS_COLS = [("fcont", ("$f$", " 連續")), ("abv", ("$\\alpha$", " 有界變差")), ("nocommon", (("沒有共同的",), ("單邊不連續點",))),
           ("exists", ("$\\int f\\,d\\alpha$", " 存在"))]
RS_BOARD = {   # (state, 理由 TeX)；state：yes／no
    ("xx2", "fcont"): ("yes", r"f(x)=x"), ("xx2", "abv"): ("yes", r"x^2\nearrow"), ("xx2", "nocommon"): ("yes", r"\alpha\ \text{continuous}"),
    ("xx2", "exists"): ("yes", r"\int_0^1 x\,d(x^2)=\tfrac23"),
    ("floor", "fcont"): ("yes", r"f(x)=x^2"), ("floor", "abv"): ("yes", r"[x]\nearrow"), ("floor", "nocommon"): ("yes", r"f\ \text{continuous}"),
    ("floor", "exists"): ("yes", r"\int_0^4 x^2\,d[x]=30"),
    ("book1", "fcont"): ("yes", r"f\equiv1"), ("book1", "abv"): ("yes", r"V_{\alpha_0}=2"), ("book1", "nocommon"): ("yes", r"f\ \text{continuous}"),
    ("book1", "exists"): ("yes", r"\int_{-1}^1 1\,d\alpha_0=0"),
    ("book2", "fcont"): ("no", r"f_2(0)=2"), ("book2", "abv"): ("yes", r"V_{\alpha_0}=2"), ("book2", "nocommon"): ("no", r"\text{both jump at }0"),
    ("book2", "exists"): ("no", r"S\in\{-1,0,1\}"),
    ("ex73b", "fcont"): ("no", r"f_c(c)=0,\ f_c(c+)=1"), ("ex73b", "abv"): ("yes", r"\alpha_c\nearrow"),
    ("ex73b", "nocommon"): ("yes", r"f_c(c-)=f_c(c),\ \alpha_c(c)=\alpha_c(c+)"), ("ex73b", "exists"): ("yes", r"=f_c(c)\cdot1=0"),
    ("HH", "fcont"): ("no", r"H(c)=0,\ H(c+)=1"), ("HH", "abv"): ("yes", r"H\nearrow"), ("HH", "nocommon"): ("no", r"\text{both right-discontinuous}"),
    ("HH", "exists"): ("no", r"S\in\{0,1\}"),
    ("dir", "fcont"): ("no", r"\text{nowhere}"), ("dir", "abv"): ("yes", r"\alpha(x)=x"), ("dir", "nocommon"): ("yes", r"\alpha\ \text{continuous}"),
    ("dir", "exists"): ("no", r"U=1,\ L=0"),
    ("thomae", "fcont"): ("no", r"\text{at rationals}"), ("thomae", "abv"): ("yes", r"\alpha(x)=x"), ("thomae", "nocommon"): ("yes", r"\alpha\ \text{continuous}"),
    ("thomae", "exists"): ("yes", r"\int_0^1 T=0"),
}
RS_STAGES = {"A703": [(r, c) for r in ("xx2", "floor", "book1", "book2") for c, _ in RS_COLS],
             "A707": [(r, c) for r in ("ex73b", "HH") for c, _ in RS_COLS],
             "A710": [(r, c) for r in ("dir", "thomae") for c, _ in RS_COLS]}


def card_values(code):
    table = {"A701": dict(R701), "A702": dict(R702), "A703": dict(R703, board=RS_STAGES["A703"]), "A704": dict(R704),
             "A705": dict(R705), "A706": dict(R706), "A707": dict(R707, board=RS_STAGES["A707"]), "A708": dict(R708),
             "A709": dict(R709), "A710": dict(R710, board=RS_STAGES["A710"])}
    return table[code]


# =============================================================================
# check()
# =============================================================================
def _rs_float(f, alpha, a, b, n, mode="mid"):
    xs = np.linspace(a, b, n + 1)
    if mode == "mid":
        ts = (xs[:-1] + xs[1:]) / 2
    elif mode == "left":
        ts = xs[:-1]
    else:
        ts = xs[1:]
    fa = np.array([alpha(x) for x in xs], dtype=float)
    return float(np.sum(np.array([f(t) for t in ts], dtype=float) * np.diff(fa)))


def check():
    import sympy as sp

    X, Y, T = sp.symbols("x y t", real=True)
    # 一、RS 和
    r = R701
    assert r["dalpha"] == [Fr(1, 16), Fr(3, 16), Fr(5, 16), Fr(7, 16)]
    assert (r["left4"], r["right4"], r["mid4"]) == (Fr(17, 32), Fr(25, 32), Fr(21, 32))
    for n in R701_N:
        lf = Fr(2 * n * (n + 1) * (2 * n + 1), 6) - Fr(3 * n * (n + 1), 2) + n         # Σ(k−1)(2k−1) 的封閉式
        assert r["left"][n] == lf / n ** 3 and r["left"][n] < r["I"] < r["right"][n]
        assert r["right"][n] - r["left"][n] == Fr(1, n)                                  # Σ(1/n)Δα_k
    assert sp.integrate(X * sp.diff(X ** 2, X), (X, 0, 1)) == sp.Rational(2, 3)
    assert abs(_rs_float(ident, sq, 0, 1, 20000) - 2 / 3) < 1e-8
    assert sp.integrate(X * sp.diff(X ** 2 + 3 * X, X), (X, 0, 1)) == sp.Rational(13, 6) == sum(r["lin_alpha"][:2])
    assert sp.integrate((2 * X + 1) * 2 * X, (X, 0, 1)) == sp.Rational(7, 3) == sum(r["lin_f"][:2])
    assert sp.integrate(X * 2 * X, (X, 0, sp.Rational(1, 2))) == sp.Rational(1, 12) and sum(r["split"]) == r["I"]

    # 二、分部積分與換變數
    r = R702
    assert sp.integrate(X ** 2 * 3 * X ** 2, (X, 0, 1)) == r["I_fa"] and sp.integrate(X ** 3 * 2 * X, (X, 0, 1)) == r["I_af"]
    assert r["I_fa"] + r["I_af"] == r["A"] and abs(_rs_float(sq, cube, 0, 1, 20000) + _rs_float(cube, sq, 0, 1, 20000) - 1) < 1e-8
    assert r["A"] - r["S_af"] == r["S_merged"] and r["P_merged"] == [Fr(k, 6) for k in range(7)]
    assert sp.integrate(Y ** 2 * sp.diff(Y ** 4, Y), (Y, 0, 1)) == r["sub_inc"]
    assert -sp.integrate((1 - Y) * sp.diff((1 - Y) ** 2, Y), (Y, 0, 1)) == r["sub_dec"]
    assert abs(_rs_float(lambda y: y * y, lambda y: y ** 4, 0, 1, 20000) - 2 / 3) < 1e-8
    for (a, b), v in zip(r["sin_pieces"], r["sin_vals"]):
        assert abs(quad(lambda t: math.sin(t) ** 2 * math.cos(t), a, b)[0] - float(v)) < 1e-12
        assert abs((math.sin(b) ** 3 - math.sin(a) ** 3) / 3 - float(v)) < 1e-12
    assert sum(r["sin_vals"]) == r["sin_total"] == sp.integrate(X ** 2, (X, 0, 1))

    # 三、化成 Riemann、階梯
    r = R703
    assert sp.integrate(2 * X ** 2, (X, 0, 2)) == r["reduce_I"] and r["reduce_mid4"] == r["riemann_mid4"] == Fr(21, 4)
    for n, s in r["step_sums"].items():
        P = uniform(0, 2, n)
        k = n // 2                                         # 1 是第 k 個分點：S = f(t_k)·1 + f(t_{k+1})·2
        ts = tags(P, "mid")
        assert s == f703(ts[k - 1]) * 1 + f703(ts[k]) * 2
    assert abs(float(r["step_sums"][64]) - 6) < 0.1 and r["step_sums"][4] > r["step_sums"][8] > r["step_sums"][64] > 6
    bs = r["book_sums"]
    assert sorted(set(bs.values())) == r["book_vals"] and rs_sum(lambda x: 1, alpha0, [Fr(-1), Fr(0), Fr(1)], [Fr(-1, 2), Fr(1, 2)]) == 0
    assert rs_sum(lambda x: x * x, lambda x: math.floor(x), uniform(0, 4, 8), tags(uniform(0, 4, 8), "right")) == 30 == sum(k * k for k in range(1, 5))
    assert sp.integrate(X ** 2, (X, 0, 3)) == r["mixed"][0] and sum(k * k for k in range(1, 4)) == r["mixed"][1] and sum(r["mixed"][:2]) == r["mixed"][2]
    assert abs(_rs_float(lambda x: x * x, floor_plus, 0, 3, 30000, "right") - 23) < 1e-3

    # 四、Euler
    r = R704
    for n, parts, val in ((10, r["sum_parts"], 55), (4, r["sq_parts"], 30)):
        assert sum(parts) == val
    assert sum(Fr(2 * j + 1, 2) for j in range(10)) == 50 and sum(Fr(1, 2) for j in range(10)) == 5   # ∫_0^10 x dx、∫((x)) 逐段
    assert sum(sp.integrate(2 * (j + T) * T, (T, 0, 1)) for j in range(4)) == sp.Rational(26, 3) and sp.integrate(X ** 2, (X, 0, 4)) == sp.Rational(64, 3)
    for N, h in r["harm"].items():
        assert abs(float(h["H"]) - (h["log"] + 1 - h["I"])) < 1e-12
        if 1 < N <= 100:
            q = sum(quad(lambda x: (x - j) / x ** 2, j, j + 1, epsabs=1e-14)[0] for j in range(1, N))
            assert abs(q - h["I"]) < 1e-10
    assert abs(r["harm"][1000]["gap"] - GAMMA) < 1e-3 and abs(float(sp.EulerGamma.evalf(20)) - GAMMA) < 1e-15
    for n, s in r["stir"].items():
        assert abs(s["logfact"] - math.log(math.factorial(n))) < 1e-9
    assert abs(r["stir"][100]["diff"] - r["stir_lim"]) < 1e-3 and abs(r["stir_lim"] + 0.0810614667953272) < 1e-12
    for x, p in r["primes"].items():
        assert abs(p["theta"] - (p["pilog"] - p["integral"])) < 1e-9
        assert abs(_rs_float(lambda t: math.log(t), prime_pi, 1.5, x, 200000, "right") - p["theta"]) < 2e-3
    assert r["primes"][10]["pi"] == 4 and abs(r["primes"][10]["theta"] - math.log(210)) < 1e-12 and r["primes"][100]["pi"] == 25
    assert abs(r["primes"][10]["integral"] - (math.log(1.5) + 2 * math.log(5 / 3) + 3 * math.log(7 / 5) + 4 * math.log(10 / 7))) < 1e-12

    # 五、上下和
    r = R705
    for n, (U, L) in r["sq"].items():
        assert U == Fr((n + 1) * (2 * n + 1), 6 * n * n) and L == Fr((n - 1) * (2 * n - 1), 6 * n * n) and U - L == Fr(1, n)
        assert L < r["sq_I"] < U
    s2 = math.sqrt(2)
    assert abs(r["sin_coarse"][0] - 1) < 1e-12 and abs(r["sin_coarse"][1]) < 1e-12
    assert abs(r["sin_fine"][0] - (2 + s2) / 4) < 1e-12 and abs(r["sin_fine"][1] - s2 / 4) < 1e-12
    assert r["sin_fine"][1] < r["sin_I"] < r["sin_fine"][0] and abs(quad(sinpi, 0, 1)[0] - 2 / PI) < 1e-12
    c = r["cross"]
    s3 = math.sqrt(3)
    assert abs(c["L1"] - s3 / 6) < 1e-12 and abs(c["LP"] - s3 / 6) < 1e-12 and abs(c["UP"] - (1 + s3) / 3) < 1e-12 and abs(c["U2"] - 1) < 1e-12
    assert c["L1"] <= c["LP"] + 1e-15 <= c["UP"] <= c["U2"]
    for n, (U, L) in r["x_dx2"].items():
        assert U - L == Fr(1, n) and L < Fr(2, 3) < U

    # 六、Riemann 條件、比較、BV 積分子
    r = R706
    for n, (U, L) in r["jumpy_UL"].items():
        assert abs((U - L) - float(r["jumpy_gap"][n])) < 1e-12
    assert sum(Fr(1, 4 ** k) for k in range(1, 60)) == Fr(1, 3) - Fr(1, 3 * 4 ** 59) and sum(r["jumpy_parts"]) == r["jumpy_I"]
    assert abs(_rs_float(BV.jumpy, ident, 0, 1, 400000) - 5 / 6) < 1e-5
    assert sp.expand((X + Y) ** 2 - X ** 2 - Y ** 2 - 2 * X * Y) == 0
    assert abs(quad(lambda x: math.cos(x) ** 2, 0, 2 * PI)[0] - PI) < 1e-12
    assert abs(quad(lambda x: math.cos(x) * abs(math.cos(x)), 0, 2 * PI, points=[PI / 2, 3 * PI / 2])[0]) < 1e-12
    assert abs(quad(lambda x: math.cos(x) * (abs(math.cos(x)) - math.cos(x)), 0, 2 * PI, points=[PI / 2, 3 * PI / 2])[0] + PI) < 1e-12
    assert abs(_rs_float(math.cos, BV.sin_V, 0, 2 * PI, 20000) - 0) < 1e-6 and abs(_rs_float(math.cos, BV.sin_D, 0, 2 * PI, 20000) + PI) < 1e-6
    Hs = {rs_sum(heav, heav, [Fr(0), Fr(1, 2), Fr(1)], [Fr(0), t]) for t in (Fr(1, 2), Fr(3, 4))}
    assert sorted(Hs) == r["nonunique"]["sums"]
    assert sp.integrate(X * 2 * X, (X, 0, 1)) == r["thm726"]

    # 七、存在
    r = R707
    assert sum((1 - Fr(1, 2 ** k)) * Fr(1, 2 ** k) for k in range(1, 60)) == Fr(2, 3) - (Fr(1, 2 ** 59) - Fr(1, 3 * 4 ** 59))
    assert abs(_rs_float(ident, BV.jumpy, 0, 1, 400000) - 7 / 6) < 1e-5 and sum(r["jumpy_parts"]) == r["jumpy_int"]
    assert sum(Fr(1, 2 ** n) * Fr(1, 2 ** (n + 1)) for n in range(60)) == Fr(2, 3) - Fr(2, 3 * 4 ** 60)
    assert abs(_rs_float(stair26, ident, 0, 1, 2 ** 18) - 2 / 3) < 1e-5
    for x, v in r["stair_F"].items():
        assert abs(F26(x) - v) < 1e-12 and abs(_rs_float(stair26, ident, 0, x, 2 ** 17) - v) < 1e-5
    assert stair26(1) == 1 and stair26(0.5) == 0.5 and stair26(0.51) == 1 and stair26(0.25) == 0.25
    hs = {rs_sum(lambda x: heav(x), lambda x: heav(x), [Fr(0), Fr(2, 5), Fr(3, 5), Fr(1)], [Fr(1, 5), t, Fr(4, 5)]) for t in (Fr(1, 2), Fr(11, 20))}
    assert sorted(hs) == r["H_sums"]
    fc = lambda x: 1 if x > Fr(1, 2) else 0                               # f(c) = 0
    ac = lambda x: 1 if x >= Fr(1, 2) else 0                              # α(c) = 1
    assert rs_sum(fc, ac, [Fr(0), Fr(1, 2), Fr(1)], [Fr(1, 4), Fr(3, 4)]) == 0 == rs_sum(fc, ac, [Fr(0), Fr(1, 2), Fr(1)], [Fr(1, 2), Fr(1, 2)])
    assert sorted({rs_sum(fc, ac, [Fr(0), Fr(9, 20), Fr(11, 20), Fr(1)], [Fr(0), t, Fr(1)]) for t in (Fr(1, 2), Fr(21, 40))}) == r["ex73b"]["norm_sums"]

    # 八、均值與基本定理
    r = R708
    assert abs(math.sin(r["mvt_x0"][0]) - r["mvt_c"]) < 1e-15 and abs(math.sin(r["mvt_x0"][1]) - r["mvt_c"]) < 1e-12
    assert r["mvt_rs"][0] == sp.integrate(X * 2 * X, (X, 0, 1))
    m2 = r["mvt2"]
    assert 0 * m2["x0"] + 1 * (1 - m2["x0"]) == m2["I"] == sp.integrate(X ** 2, (X, 0, 1))
    b = r["bonnet"]
    assert abs(float(sp.integrate(X * sp.cos(sp.pi * X), (X, 0, 1))) - b["I"]) < 1e-15
    for x0 in b["x0"]:
        assert abs(quad(lambda x: math.cos(PI * x), x0, 1)[0] - b["I"]) < 1e-12
    assert abs(F708(1 - 1e-12) - 0.5) < 1e-9 and F708(1) == 1.5 and F708(2) == 5.0
    assert abs(_rs_float(ident, floor_plus, 0, 2, 40000, "right") - 5) < 1e-3
    assert abs(quad(lambda x: math.floor(2 * x), 0, 0.8, points=[0.5])[0] - F_floor2(0.8)) < 1e-12
    eps = 0.01
    tail = quad(g734_d, eps, 1, limit=2000, epsabs=1e-12)[0]
    assert abs(tail - (math.sin(1) - eps * eps * math.sin(1 / eps))) < 1e-9 and abs(g734(1) - r["ftc2"]["I"]) < 1e-15
    A = quad(lambda u: 2 / u ** 3, 1, np.inf, weight="sin", wvar=1)[0]          # ∫_0^1 2x sin(1/x) dx，u = 1/x
    B = quad(lambda u: 1 / u ** 2, 1, np.inf, weight="cos", wvar=1)[0]          # ∫_0^1 cos(1/x) dx
    assert abs((A - B) - math.sin(1)) < 1e-10
    assert sp.simplify(sp.diff(X ** 2 * sp.sin(1 / X), X) - (2 * X * sp.sin(1 / X) - sp.cos(1 / X))) == 0

    # 九、帶參數
    r = R709
    for y, F, dF in zip(r["power"]["y"], r["power"]["F"], r["power"]["dF"]):
        assert sp.integrate(X ** y, (X, 0, 1)) == F and abs(quad(lambda x: x ** y * math.log(x), 0, 1)[0] - float(dF)) < 1e-12
        assert sp.diff(1 / (Y + 1), Y).subs(Y, y) == dF
    y = r["cos_step"]["y"]
    assert abs(sum(math.cos(k * y) for k in (1, 2, 3)) - r["cos_step"]["F"]) < 1e-12
    assert abs(-sum(k * math.sin(k * y) for k in (1, 2, 3)) - r["cos_step"]["dF"]) < 1e-12
    for x, (f, g) in r["gauss"].items():
        f2 = quad(lambda t: math.exp(-t * t), 0, x)[0] ** 2
        assert abs(f - f2) < 1e-12 and abs(f + g - PI / 4) < 1e-12
    assert sp.integrate(sp.exp(-T ** 2), (T, 0, sp.oo)) == sp.sqrt(sp.pi) / 2
    inner_y = lambda x: (x + 1) + (x + 2)                                  # ∫_0^2 (x + y) d[y]
    assert sp.integrate((2 * X + 3) * 2 * X, (X, 0, 1)) == r["fubini"]["I"]
    assert (Fr(2, 3) + 1) + (Fr(2, 3) + 2) == r["fubini"]["I"] and inner_y(0) == 3
    assert abs(_rs_float(lambda x: inner_y(x), sq, 0, 1, 20000) - 13 / 3) < 1e-8
    e = r["ex725"]
    assert [max(1, 2 * v) for v in e["y"]] == e["upper"] and [min(1, 2 * v) for v in e["y"]] == e["lower"]
    assert sp.integrate(2 * Y, (Y, 0, 1)) == 1 == e["dy"]

    # 十、Lebesgue
    r = R710
    assert sum(r["cover"]) == r["cover_sum"] < r["eps"]
    assert r["cantor"][-1] == Fr(64, 729) and all(a > b for a, b in zip(r["cantor"], r["cantor"][1:]))
    assert r["farey"] == {2: 3, 3: 5, 4: 7, 5: 11, 6: 13}
    assert all(r["farey"][q] == 1 + sum(sp.totient(d) for d in range(1, q + 1)) for q in r["farey"])
    us = [r["thomae_U"][n] for n in THOMAE_N]
    assert all(a > b for a, b in zip(us, us[1:])) and us[-1] < Fr(1, 25)
    assert thomae_sup(Fr(0), Fr(1, 10)) == 1 and thomae_sup(Fr(1, 10), Fr(2, 10)) == Fr(1, 5) and thomae_sup(Fr(3, 10), Fr(4, 10)) == Fr(1, 3)
    I = complex(sum(quad(fn, 0, 2 * PI)[0] for fn in (lambda t: -math.sin(t) * math.sin(t) * 0,)))
    parts = (quad(lambda t: math.cos(t) * -math.sin(t), 0, 2 * PI)[0], quad(lambda t: -math.sin(t) * math.cos(t), 0, 2 * PI)[0],
             quad(lambda t: -math.sin(t) * -math.sin(t), 0, 2 * PI)[0], quad(lambda t: math.cos(t) * math.cos(t), 0, 2 * PI)[0])
    assert all(abs(a - b) < 1e-12 for a, b in zip(parts, r["complex"]["parts"]))
    z = sp.integrate(sp.exp(-sp.I * T) * sp.diff(sp.exp(sp.I * T), T), (T, 0, 2 * sp.pi))
    assert sp.simplify(z - 2 * sp.pi * sp.I) == 0 and I == 0

    # 記分板
    assert set(RS_BOARD) == {(r_, c) for r_, _ in RS_ROWS for c, _ in RS_COLS}
    assert sorted(sum(RS_STAGES.values(), [])) == sorted(RS_BOARD)
    assert all(s in ("yes", "no") for s, _ in RS_BOARD.values())
    for code in ("A701", "A702", "A703", "A704", "A705", "A706", "A707", "A708", "A709", "A710"):
        card_values(code)
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "riemann_stieltjes_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    assert S["a701"] == {"left4": "17/32", "right4": "25/32", "mid4": "21/32", "I": "2/3", "lin_alpha": "13/6", "lin_f": "7/3",
                         "split": ["1/12", "7/12"]}
    assert S["left_n"] == [str(R701["left"][n]) for n in R701_N]
    assert S["a702"] == {"I_fa": "3/5", "I_af": "2/5", "S_af": str(R702["S_af"]), "S_merged": str(R702["S_merged"]),
                         "sub_inc": "2/3", "sub_dec": "2/3", "sin_vals": ["1/3", "-2/3", "2/3"]}
    assert S["a703"] == {"reduce": "16/3", "step": "6", "floor": "30", "mixed": "23",
                         "step_sums": [str(R703["step_sums"][n]) for n in R703_N]}
    assert S["a704"]["sum_n"] == "55" and S["a704"]["sq"] == "30" and S["a704"]["sq_saw"] == "26/3"
    assert all(abs(S["a704"]["I"][str(N)] - R704["harm"][N]["I"]) < 1e-10 for N in HARM_N)
    assert abs(S["a704"]["gamma"] - GAMMA) < 1e-15 and abs(S["a704"]["stir_lim"] - R704["stir_lim"]) < 1e-14
    assert all(abs(S["a704"]["logfact"][str(n)] - R704["stir"][n]["logfact"]) < 1e-10 for n in STIR_N)
    for x in PRIME_X:
        p = S["a704"]["primes"][str(x)]
        assert p["pi"] == R704["primes"][x]["pi"] and abs(p["theta"] - R704["primes"][x]["theta"]) < 1e-10
    assert S["a705"]["sqU"] == [str(R705["sq"][n][0]) for n in R705_N] and S["a705"]["sqL"] == [str(R705["sq"][n][1]) for n in R705_N]
    assert S["a705"]["sin"] == ["1/4*sqrt(2) + 1/2", "1/4*sqrt(2)", "2/pi"] and S["a705"]["cross"] == ["1/6*sqrt(3)", "1/3*sqrt(3) + 1/3"]
    assert S["a706"] == {"jumpy_parts": ["1/2", "1/3"], "cos_dsin": "pi", "cos_dV": "0", "cos_dD": "-pi", "thm726": "2/3"}
    assert S["a707"] == {"jumpy_int": "7/6", "stair": "2/3", "stair_half": "1/6"}
    assert abs(S["a708"]["x0"] - R708["mvt_x0"][0]) < 1e-14 and S["a708"]["bonnet"] == "-2/pi^2" and S["a708"]["ftc2"] == "sin(1)"
    assert S["a709"]["power"] == ["1/2", "1/3"] and S["a709"]["dpower"] == ["-1/4", "-1/9"] and S["a709"]["gauss_I"] == "1/2*sqrt(pi)"
    assert all(abs(v - PI / 4) < 1e-10 for v in S["a709"]["gauss_sum"]) and S["a709"]["fubini"] == ["13/3", "13/3"]
    assert S["a710"]["farey"] == [R710["farey"][q] for q in range(2, 7)] and S["a710"]["cantor"] == [str(c) for c in R710["cantor"]]
    assert S["a710"]["complex"] == "2*I*pi"
    return True


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_rs：Riemann–Stieltjes 和、分部積分與換變數、階梯積分子、Euler 求和、上下積分、Riemann 條件、存在性、均值與基本定理、"
          "帶參數的積分、Lebesgue 準則全部驗證通過" + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_rs_sage.json）"))
