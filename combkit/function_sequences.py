"""
function_sequences.py（由 apostol_ma 的 codes\\utils\\ma_funcseq.py 同步）—— Apostol《Mathematical Analysis》第 9 章 Sequences of Functions 的數學（場景記作 FS：from combkit import function_sequences as FS）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。純 Python：fractions、math、mpmath、scipy；
check() 的第二法用 sympy、另一種數值算法或封閉式；最後讀 sage_check\\ma_funcseq_sage.json 和 SageMath 10.9 的結果比對。）

共用工具
    sup_gap(fn, f, a, b, n=4001)：在 [a, b] 上取樣算 sup|f_n − f| 與取到的點；quad(f, a, b)：數值積分（scipy）

一、逐點收斂與三個反例（§9.1–9.2，A901）
    R901：Example 1 x^{2n}/(1 + x^{2n})：x = 0.9, 1, 1.1 的 f_n（n = 1, 2, 3, 10）→ 0、1/2、1
          Example 2 n²x(1 − x)^n：∫_0^1 = n²/((n + 1)(n + 2))（n = 1, 2, 5, 10, 100）→ 1；峰在 x = 1/(n + 1)、峰高 → n/e
          Example 3 sin(nx)/√n：f_n'(0) = √n（n = 1, 4, 16, 100）
二、均勻收斂（§9.3–9.5、習題 9.5、9.6，A902）
    R902：sup 距離 ‖f_n − f‖：x^n 在 [0, 1] 上 → 1（不均勻）、在 [0, 0.9] 上 0.9^n；Example 1 在 [0, 2] 上 1/2；Example 3 是 1/√n
          習題 9.5：1/(nx + 1) 在 (0, 1) 上 sup = 1；x/(nx + 1) 的 sup = 1/(n + 1)；習題 9.6：(1 − x)x^n 的 sup = n^n/(n + 1)^{n+1}
三、函數級數、M 判別法、空間填充曲線（§9.6–9.7，A903）
    R903：M 判別法 Σ sin(nx)/n² ≤ ζ(2)；Schoenberg 的 φ（週期 2 的梯形波）；(a, b) = (5/8, 3/8) 的 c（精確分數）與 f_1(c) = 5/8、f_2(c) = 3/8；
          φ(3^k c) = c_{k+1}（k = 0..7）；部分和曲線 curve_points(N, samples)
四、逐項積分（§9.8–9.9、習題 9.10、9.18，A904）
    R904：x^n 的 ∫_0^1 = 1/(n + 1)；習題 9.10 n^c x(1 − x²)^n：∫_0^1 = n^c/(2(n + 1))、sup ≈ n^{c−1/2}/√(2e)（c = 0, 1/2, 1, 3/2）；
          習題 9.18 1/(1 + n²x²)：∫_0^1 = arctan(n)/n → 0；Example 1 在 [0, 2] 的 ∫ → 1
五、逐項微分、Dirichlet 判別法（§9.10–9.12、習題 9.14、9.15，A905）
    R905：習題 9.14 x/(1 + nx²)：sup = 1/(2√n)、f_n'(0) = 1 ⇒ g(0) = 1 ≠ f'(0) = 0；習題 9.15 (1/n)e^{−n²x²}：sup|f_n'| = √2 e^{−1/2}
          Σ e^{inx}/n 在 [δ, 2π − δ]：|F_n| ≤ 1/sin(δ/2)（δ = π/3 → 2）；Σ sin(nx)/n = (π − x)/2（書外，第 11 章）的部分和誤差
六、均方收斂（§9.13、習題 9.26、9.28、9.29，A906）
    R906：打字機數列 I_n（n = 1..15 的區間）、∫f_n² = |I_n|；x = 0.3 時 f_n(x) 的 0/1 串；習題 9.29 尖峰 ∫f_n = 1、∫f_n² = n；
          習題 9.26 ∫f_n² → √(2π)/8；習題 9.28 ∫_0^π cos^{2n} → 0
七、冪級數與收斂半徑（§9.14、習題 9.30、9.31，A907）
    R907：Σz^n、Σz^n/n²、Σz^n/n 的半徑 1 與邊界；Σz^n/n 在 z = i 的和 −log(1 − i)；Σ(2 + (−1)^n)^n z^n：r = 1/3、比值振盪；習題 9.31
八、冪級數的運算（§9.15–9.17、習題 9.32、9.38，A908）
    R908：1/(1 − z) 在 z_1 = 1/2 重新展開：b_k = 2^{k+1}、半徑 1/2；Σnz^{n−1} = 1/(1 − z)²；Bernoulli 數 B_0..B_10（倒數 z/(e^z − 1)）；
          習題 9.32：費氏數的生成函數 x/(1 − x − x²)，x = 1/2 → 2
九、Taylor 級數、Bernstein、二項級數（§9.18–9.21、習題 9.33、9.34，A909）
    R909：e^x 在 x = 1 的 Taylor 誤差 E_n（積分式 (30)）；e^{−1/x²}：f(1/2) = e^{−4}、Taylor 級數恆為 0；Bernstein 的界 (33)（e^x、r = 2、x = 1）；
          二項係數 C(1/2, n)、C(−1/2, n)；x = 1 時的部分和 → √2、1/√2
十、Abel 極限定理與 Tauber 定理（§9.22–9.23、習題 9.36，A910）
    R910：log(1 + x) = Σ(−1)^{n+1}x^n/n：x = 0.9, 0.99, 0.999 → log 2；Grandi 的 1/(1 + x) → 1/2；定理 9.32 的 (log 2)²；
          Tauber：n a_n → 0 的例子 Σ(−1)^n/n²；習題 9.36 −log(1 − x) → ∞

主線：「交換極限嗎」記分板 FS_ROWS／FS_COLS／FS_BOARD／FS_STAGES（7 個例子 × 逐點、均勻、均方、極限連續、積分可交換、導數可交換）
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
E = math.e
LOG2 = math.log(2)


# =============================================================================
# 共用工具
# =============================================================================
def quad(f, a, b, points=None):
    return _quad(f, a, b, limit=400, points=points)[0]


def sup_gap(fn, f, a, b, n=4001):
    xs = np.linspace(a, b, n)
    gaps = [abs(fn(x) - f(x)) for x in xs]
    k = int(np.argmax(gaps))
    return gaps[k], float(xs[k])


# =============================================================================
# 一、三個反例（A901）
# =============================================================================
def ex1(n):
    return lambda x: x ** (2 * n) / (1 + x ** (2 * n))


def ex1_lim(x):
    return 0.0 if abs(x) < 1 else (0.5 if abs(x) == 1 else 1.0)


def ex2(n):
    return lambda x: n * n * x * (1 - x) ** n


def ex3(n):
    return lambda x: math.sin(n * x) / math.sqrt(n)


def _r901():
    tab = {x: {n: ex1(n)(x) for n in (1, 2, 3, 10)} for x in (0.9, 1.0, 1.1)}
    ints = {n: Fr(n * n, (n + 1) * (n + 2)) for n in (1, 2, 5, 10, 100)}
    peaks = {n: (Fr(1, n + 1), ex2(n)(1 / (n + 1))) for n in (1, 2, 5, 10, 100)}
    return dict(ex1_tab=tab, ex1_lim=(0, Fr(1, 2), 1), ex2_int=ints, ex2_peaks=peaks, ex3_d0={n: math.sqrt(n) for n in (1, 4, 16, 100)})


R901 = _r901()


# =============================================================================
# 二、均勻收斂（A902）
# =============================================================================
def _r902():
    xn_01 = {n: 1.0 for n in (1, 5, 20)}                      # sup_{[0,1)} x^n = 1（不取到）；x = 1 時差 0
    xn_09 = {n: 0.9 ** n for n in (1, 5, 20, 50)}
    e95a = {n: 1.0 for n in (1, 5, 20)}                       # 1/(nx + 1) → 1 as x → 0+
    e95b = {n: Fr(1, n + 1) for n in (1, 5, 20)}              # x/(nx + 1) 遞增，sup = 1/(n + 1)
    e96 = {n: Fr(n ** n, (n + 1) ** (n + 1)) for n in (1, 2, 5, 10)}
    ex1_sup = 0.5
    ex3_sup = {n: 1 / math.sqrt(n) for n in (1, 4, 16, 100)}
    return dict(xn_01=xn_01, xn_09=xn_09, e95a=e95a, e95b=e95b, e96=e96, e96_asym=1 / E, ex1_sup=ex1_sup, ex3_sup=ex3_sup)


R902 = _r902()


# =============================================================================
# 三、M 判別法與空間填充曲線（A903）
# =============================================================================
def phi(t):
    """Schoenberg 的 φ：週期 2；Fraction 進、Fraction 出（精確）。"""
    t = t - 2 * math.floor(t / 2) if not isinstance(t, Fr) else t - 2 * (t.numerator // (2 * t.denominator))
    if t <= Fr(1, 3) or t >= Fr(5, 3):
        return Fr(0) if isinstance(t, Fr) else 0.0
    if t <= Fr(2, 3):
        return 3 * t - 1
    if t <= Fr(4, 3):
        return Fr(1) if isinstance(t, Fr) else 1.0
    return -3 * t + 5


def f12(t, N):
    """f_1、f_2 的前 N 項部分和。"""
    f1 = sum(phi(3 ** (2 * n - 2) * t) / 2 ** n for n in range(1, N + 1))
    f2 = sum(phi(3 ** (2 * n - 1) * t) / 2 ** n for n in range(1, N + 1))
    return f1, f2


def curve_points(N, samples=4000):
    ts = np.linspace(0, 1, samples)
    return [tuple(float(v) for v in f12(float(t), N)) for t in ts]


def c_of(a_bits, b_bits):
    c_digits = []
    for x, y in zip(a_bits, b_bits):
        c_digits += [x, y]
    return 2 * sum((Fr(d, 3 ** (k + 1)) for k, d in enumerate(c_digits)), Fr(0)), c_digits


def _r903():
    a_bits, b_bits = [1, 0, 1], [0, 1, 1]                     # a = 5/8、b = 3/8
    c, cd = c_of(a_bits, b_bits)
    phis = [phi(3 ** k * c) for k in range(8)]
    f1, f2 = f12(c, 12)
    return dict(m_bound=PI ** 2 / 6, a=Fr(5, 8), b=Fr(3, 8), a_bits=a_bits, b_bits=b_bits, c=c, c_digits=cd, phis=phis, f1c=f1, f2c=f2,
                phi_vals={t: phi(t) for t in (Fr(0), Fr(1, 3), Fr(1, 2), Fr(2, 3), Fr(1), Fr(3, 2), Fr(5, 3), Fr(2))})


R903 = _r903()


# =============================================================================
# 四、逐項積分（A904）
# =============================================================================
def e910(n, c):
    return lambda x: n ** c * x * (1 - x * x) ** n


def _r904():
    xn_int = {n: Fr(1, n + 1) for n in (1, 2, 5, 10, 100)}
    cs = (0, 0.5, 1, 1.5)
    e910_int = {c: {n: n ** c / (2 * (n + 1)) for n in (1, 10, 100, 1000)} for c in cs}
    e910_sup = {c: {n: e910(n, c)(1 / math.sqrt(2 * n + 1)) for n in (1, 10, 100, 1000)} for c in cs}
    e910_lim = {0: (0.0, 0.0), 0.5: (1 / math.sqrt(2 * E), 0.0), 1: (math.inf, 0.5), 1.5: (math.inf, math.inf)}   # (sup 的極限, ∫ 的極限)
    e918 = {n: math.atan(n) / n for n in (1, 10, 100)}
    ex1_int = {n: quad(ex1(n), 0, 2, points=[1]) for n in (1, 5, 20, 100)}
    return dict(xn_int=xn_int, e910_int=e910_int, e910_sup=e910_sup, e910_lim=e910_lim, e918=e918, ex1_int=ex1_int)


R904 = _r904()


# =============================================================================
# 五、逐項微分、Dirichlet 判別法（A905）
# =============================================================================
def e914(n):
    return lambda x: x / (1 + n * x * x)


def e914_d(n):
    return lambda x: (1 - n * x * x) / (1 + n * x * x) ** 2


def sawtooth_partial(N):
    return lambda x: math.fsum(math.sin(k * x) / k for k in range(1, N + 1))


def _r905():
    sup914 = {n: 1 / (2 * math.sqrt(n)) for n in (1, 4, 16, 100)}
    d914 = {x: {n: e914_d(n)(x) for n in (1, 10, 100)} for x in (0.0, 0.1, 0.5)}
    sup915 = math.sqrt(2) * math.exp(-0.5)
    delta = PI / 3
    errs = {}
    for N in (5, 20, 80):
        s = sawtooth_partial(N)
        xs = np.linspace(delta, 2 * PI - delta, 1201)
        errs[N] = max(abs(s(x) - (PI - x) / 2) for x in xs)
    gibbs = 2 * float(mpmath.si(mpmath.pi)) / 2                      # 0 附近部分和的峰值 → Si(π) ≈ 1.8519（書外）
    return dict(sup914=sup914, d914=d914, sup915=sup915, delta=delta, F_bound=1 / math.sin(delta / 2), saw_err=errs, gibbs=gibbs)


R905 = _r905()


# =============================================================================
# 六、均方收斂（A906）
# =============================================================================
def typewriter(n):
    """I_n：n = 2^m + k（0 ≤ k < 2^m）時 [k/2^m, (k + 1)/2^m]。"""
    m = n.bit_length() - 1
    k = n - 2 ** m
    return Fr(k, 2 ** m), Fr(k + 1, 2 ** m)


def _r906():
    I = {n: typewriter(n) for n in range(1, 16)}
    x = Fr(3, 10)
    hits = [1 if I_[0] <= x <= I_[1] else 0 for I_ in (typewriter(n) for n in range(1, 64))]
    e926 = {n: quad(lambda t: (n ** 1.5 * t * math.exp(-n * n * t * t)) ** 2, -1, 1) for n in (1, 5, 20, 100)}
    e928 = {n: quad(lambda t: math.cos(t) ** (2 * n), 0, PI) for n in (1, 5, 20, 100)}
    return dict(I=I, lengths={n: I[n][1] - I[n][0] for n in I}, x=x, hits=hits,
                spike_int=1, spike_sq={n: n for n in (2, 5, 20)}, e926=e926, e926_lim=math.sqrt(2 * PI) / 8, e928=e928)


R906 = _r906()


# =============================================================================
# 七、冪級數與收斂半徑（A907）
# =============================================================================
def osc_coef(n):
    return (2 + (-1) ** n) ** n


def _r907():
    zi = complex(0, 1)
    s_i = {N: sum(zi ** n / n for n in range(1, N + 1)) for N in (10, 100, 1000)}
    lim_i = -complex(mpmath.log(1 - mpmath.mpc(0, 1)))
    roots = {n: osc_coef(n) ** (1 / n) for n in (10, 11, 50, 51)}
    ratios = {n: osc_coef(n) / osc_coef(n + 1) for n in (10, 11)}
    return dict(r=1, s_i=s_i, lim_i=lim_i, alt_log2=LOG2, osc_r=Fr(1, 3), osc_roots=roots, osc_ratios=ratios,
                e931={"a": "2^k", "b": "2^{1/k}", "c": "1"})


R907 = _r907()


# =============================================================================
# 八、冪級數的運算（A908）
# =============================================================================
def bernoulli_list(N):
    B = [Fr(1)]
    for n in range(2, N + 2):
        B.append(-sum((math.comb(n, k) * B[k] for k in range(n - 1)), Fr(0)) / n)
    return B[:N + 1]


def _r908():
    bk = [sum((math.comb(n, k) * Fr(1, 2) ** (n - k) for n in range(k, k + 200)), Fr(0)) for k in range(5)]
    fib = [0, 1]
    while len(fib) < 60:
        fib.append(fib[-1] + fib[-2])
    gf = {N: sum((Fr(fib[n], 2 ** n) for n in range(N + 1)), Fr(0)) for N in (5, 10, 20, 50)}
    return dict(recenter=[2 ** (k + 1) for k in range(5)], recenter_num=[float(b) for b in bk], recenter_r=Fr(1, 2),
                deriv={x: 1 / (1 - x) ** 2 for x in (0.5,)}, B=bernoulli_list(10), fib_gf=gf, fib_gf_lim=Fr(2))


R908 = _r908()


# =============================================================================
# 九、Taylor、Bernstein、二項級數（A909）
# =============================================================================
def exp_remainder(n, x=1.0):
    return quad(lambda t: (x - t) ** n * math.exp(t), 0, x) / math.factorial(n)


def binom(a, n):
    out = Fr(1)
    for k in range(n):
        out = out * (a - k) / (k + 1)
    return out


def _binom_partials(a, Ns):
    """Σ_{n≤N} C(a, n)（x = 1），係數逐項相乘（浮點），回傳 {N: 部分和}。"""
    out, c, s = {}, 1.0, 0.0
    for n in range(max(Ns) + 1):
        if n:
            c = c * (a - n + 1) / n
        s += c
        if n in Ns:
            out[n] = s
    return out


def _r909():
    En = {n: exp_remainder(n) for n in range(0, 7)}
    En_direct = {n: E - sum(1 / math.factorial(k) for k in range(n + 1)) for n in range(0, 7)}
    bern = {n: (exp_remainder(n), 0.5 ** (n + 1) * math.exp(2)) for n in (0, 2, 4, 6)}
    half = [binom(Fr(1, 2), n) for n in range(7)]
    mhalf = [binom(Fr(-1, 2), n) for n in range(7)]
    ps_half, ps_mhalf = _binom_partials(0.5, (2, 5, 20, 200)), _binom_partials(-0.5, (2, 5, 20, 2000))
    return dict(En=En, En_direct=En_direct, flat=math.exp(-4), bern=bern, half=half, mhalf=mhalf, ps_half=ps_half, ps_mhalf=ps_mhalf,
                sqrt2=math.sqrt(2), inv_sqrt2=1 / math.sqrt(2))


R909 = _r909()


# =============================================================================
# 十、Abel 與 Tauber（A910）
# =============================================================================
def _r910():
    abel = {x: math.log(1 + x) for x in (0.9, 0.99, 0.999)}
    abel_series = {x: math.fsum((-1) ** (n + 1) * x ** n / n for n in range(1, 200000)) for x in (0.9, 0.99)}
    grandi = {x: 1 / (1 + x) for x in (0.9, 0.99, 0.999)}
    tauber = {x: math.fsum((-1) ** n * x ** n / n ** 2 for n in range(1, 100000)) for x in (0.9, 0.99, 1.0)}
    e936 = {x: -math.log(1 - x) for x in (0.9, 0.99, 0.999)}
    return dict(abel=abel, abel_series=abel_series, log2=LOG2, grandi=grandi, grandi_lim=0.5, log2sq=LOG2 ** 2,
                tauber=tauber, tauber_lim=-PI ** 2 / 12, e936=e936)


R910 = _r910()


# =============================================================================
# 主線：「交換極限嗎」記分板
# =============================================================================
FS_ROWS = [("ex1", r"x^{2n}/(1+x^{2n})"), ("ex2", r"n^2x(1-x)^n"), ("ex3", r"\sin(nx)/\sqrt n"), ("xn", r"x^n"),
           ("e914", r"x/(1+nx^2)"), ("typew", r"\chi_{I_n}"), ("spike", r"n\,\chi_{(1/n,\,2/n)}")]
FS_COLS = [("pw", (("逐點",), ("收斂",))), ("unif", (("均勻",), ("收斂",))), ("mean", (("均方",), ("收斂",))),
           ("cont", (("極限",), ("連續",))), ("int", (("積分",), ("可交換",))), ("deriv", (("導數",), ("可交換",)))]
Y, N_, NA = "yes", "no", "na"
FS_BOARD = {
    ("ex1", "pw"): (Y, r"f=0,\ \tfrac12,\ 1"), ("ex1", "unif"): (N_, r"\text{jump at }x=1"), ("ex1", "mean"): (Y, r"\text{bounded, fails only at }x=1"),
    ("ex1", "cont"): (N_, r"\text{jump at }x=1"), ("ex1", "int"): (Y, r"\int_0^2f_n\to1"), ("ex1", "deriv"): (N_, r"f'(1)\text{ does not exist}"),
    ("ex2", "pw"): (Y, r"f=0"), ("ex2", "unif"): (N_, r"\text{peak}\approx n/e"), ("ex2", "mean"): (N_, r"\int f_n^2\to\infty"),
    ("ex2", "cont"): (Y, r"f=0"), ("ex2", "int"): (N_, r"\int f_n\to1\ne0"), ("ex2", "deriv"): (N_, r"f_n'(0)=n^2"),
    ("ex3", "pw"): (Y, r"f=0"), ("ex3", "unif"): (Y, r"\lvert f_n\rvert\le1/\sqrt n"), ("ex3", "mean"): (Y, r"\int_0^\pi f_n^2=\tfrac{\pi}{2n}"),
    ("ex3", "cont"): (Y, r"f=0"), ("ex3", "int"): (Y, r"\text{uniform}"), ("ex3", "deriv"): (N_, r"f_n'(0)=\sqrt n"),
    ("xn", "pw"): (Y, r"f=0\ (x<1),\ 1"), ("xn", "unif"): (N_, r"\sup=1"), ("xn", "mean"): (Y, r"\int x^{2n}=\tfrac1{2n+1}"),
    ("xn", "cont"): (N_, r"\text{jump at }x=1"), ("xn", "int"): (Y, r"\tfrac1{n+1}\to0"), ("xn", "deriv"): (N_, r"f\text{ jumps at }1"),
    ("e914", "pw"): (Y, r"f=0"), ("e914", "unif"): (Y, r"\sup=\tfrac1{2\sqrt n}"), ("e914", "mean"): (Y, r"\text{uniform}"),
    ("e914", "cont"): (Y, r"f=0"), ("e914", "int"): (Y, r"\text{uniform}"), ("e914", "deriv"): (N_, r"g(0)=1\ne f'(0)=0"),
    ("typew", "pw"): (N_, r"\limsup=1,\ \liminf=0"), ("typew", "unif"): (N_, r"\text{no pointwise limit}"),
    ("typew", "mean"): (Y, r"\int f_n^2=\lvert I_n\rvert\to0"), ("typew", "cont"): (NA, r"\text{no limit}"),
    ("typew", "int"): (NA, r"\text{no limit}"), ("typew", "deriv"): (NA, r"\text{no limit}"),
    ("spike", "pw"): (Y, r"f_n(x)=0\text{ once }n>2/x"), ("spike", "unif"): (N_, r"\sup=n"), ("spike", "mean"): (N_, r"\int f_n^2=n"),
    ("spike", "cont"): (Y, r"f=0"), ("spike", "int"): (N_, r"\int f_n=1\ne0"), ("spike", "deriv"): (NA, r"f_n\text{ jumps}"),
}
FS_STAGES = {"A901": [(r, c) for r in ("ex1", "ex2", "ex3") for c in ("pw", "cont", "int", "deriv")],
             "A902": [(r, "unif") for r in ("ex1", "ex2", "ex3")] + [("xn", c) for c in ("pw", "unif", "cont", "int", "deriv")],
             "A905": [("e914", c) for c in ("pw", "unif", "cont", "int", "deriv")],
             "A906": [(r, "mean") for r in ("ex1", "ex2", "ex3", "xn", "e914")] + [(r, c) for r in ("typew", "spike") for c, _ in FS_COLS]}
"""A906 用整張記分板收尾：均勻收斂 ⇒ 均方收斂、積分可交換、極限連續；導數一欄全是叉：均勻收斂管不到導數。"""


def card_values(code):
    return {"A901": R901, "A902": R902, "A903": R903, "A904": R904, "A905": R905, "A906": R906, "A907": R907,
            "A908": R908, "A909": R909, "A910": R910}[code]


# =============================================================================
# 核對
# =============================================================================
def check():
    import sympy as sp

    x, t = sp.symbols("x t", real=True)
    n = sp.symbols("n", positive=True, integer=True)
    # A901
    r = R901
    assert abs(r["ex1_tab"][0.9][10] - 0.9 ** 20 / (1 + 0.9 ** 20)) < 1e-15 and all(v == 0.5 for v in r["ex1_tab"][1.0].values())
    assert r["ex1_tab"][0.9][10] < 0.11 and r["ex1_tab"][1.1][10] > 0.87
    for m, v in r["ex2_int"].items():
        assert abs(quad(ex2(m), 0, 1) - float(v)) < 1e-9
    assert sp.simplify(sp.integrate(n ** 2 * x * (1 - x) ** n, (x, 0, 1)) - n ** 2 / ((n + 1) * (n + 2))) == 0
    assert abs(r["ex2_peaks"][100][1] / 100 - 1 / E) < 0.01
    assert all(abs(math.sqrt(m) * math.cos(m * 0) - v) < 1e-15 for m, v in r["ex3_d0"].items())
    # A902
    r = R902
    for m in (5, 20):
        g, _ = sup_gap(lambda u: u ** m, lambda u: 0.0, 0, 0.9999999)
        assert g > 0.999 and abs(sup_gap(lambda u: u ** m, lambda u: 0.0, 0, 0.9)[0] - r["xn_09"][m]) < 1e-12
        assert abs(sup_gap(lambda u: u / (m * u + 1), lambda u: 0.0, 1e-9, 1)[0] - float(r["e95b"][m])) < 1e-9
    for m in (1, 2, 5, 10):
        g, xm = sup_gap(lambda u: (1 - u) * u ** m, lambda u: 0.0, 0, 1, 20001)
        assert abs(g - float(r["e96"][m])) < 1e-7 and abs(xm - m / (m + 1)) < 1e-4
    g1, _ = sup_gap(ex1(30), ex1_lim, 0, 2, 40001)
    assert 0.49 < g1 <= 0.5 + 1e-12
    for m in (4, 16):
        assert abs(sup_gap(ex3(m), lambda u: 0.0, 0, PI, 40001)[0] - r["ex3_sup"][m]) < 1e-5
    # A903
    r = R903
    assert r["phi_vals"] == {Fr(0): 0, Fr(1, 3): 0, Fr(1, 2): Fr(1, 2), Fr(2, 3): 1, Fr(1): 1, Fr(3, 2): Fr(1, 2), Fr(5, 3): 0, Fr(2): 0}
    assert r["c_digits"] == [1, 0, 0, 1, 1, 1] and r["phis"][:6] == [1, 0, 0, 1, 1, 1] and r["phis"][6:] == [0, 0]
    assert r["f1c"] == r["a"] and r["f2c"] == r["b"]
    assert r["c"] == 2 * (Fr(1, 3) + Fr(1, 81) + Fr(1, 243) + Fr(1, 729))
    pts = curve_points(6, 3000)
    assert all(0 <= p <= 1 and 0 <= q <= 1 for p, q in pts)
    # 6 項的曲線離正方形每個 1/16 格子的中心都不超過 1/16
    for i in range(8):
        for j in range(8):
            cx, cy = (i + 0.5) / 8, (j + 0.5) / 8
            assert min(max(abs(p - cx), abs(q - cy)) for p, q in pts) < 1 / 16 + 1 / 64
    # A904
    r = R904
    assert all(abs(quad(lambda u: u ** m, 0, 1) - float(v)) < 1e-12 for m, v in r["xn_int"].items())
    for c in (0, 0.5, 1, 1.5):
        for m in (1, 10, 100):
            assert abs(quad(e910(m, c), 0, 1) - r["e910_int"][c][m]) < 1e-9
            g, xm = sup_gap(e910(m, c), lambda u: 0.0, 0, 1, 40001)
            assert abs(g - r["e910_sup"][c][m]) < 1e-6 * max(1, m ** c)
    assert abs(r["e910_sup"][0.5][1000] - r["e910_lim"][0.5][0]) < 1e-3 and abs(r["e910_int"][1][1000] - 0.5) < 1e-3
    assert sp.simplify(sp.integrate(x * (1 - x ** 2) ** n, (x, 0, 1)) - 1 / (2 * (n + 1))) == 0
    assert all(abs(quad(lambda u: 1 / (1 + m * m * u * u), 0, 1) - v) < 1e-12 for m, v in r["e918"].items())
    assert abs(r["ex1_int"][100] - 1) < 0.01 and r["ex1_int"][1] < r["ex1_int"][5] < r["ex1_int"][20]
    # A905
    r = R905
    for m in (4, 16, 100):
        assert abs(sup_gap(e914(m), lambda u: 0.0, -1, 1, 40001)[0] - r["sup914"][m]) < 1e-5
    assert all(r["d914"][0.0][m] == 1 for m in (1, 10, 100)) and abs(r["d914"][0.5][100]) < abs(r["d914"][0.5][10]) < 0.2 and abs(r["d914"][0.5][100] + 24 / 676) < 1e-12
    assert abs(sup_gap(lambda u: -2 * 10 * u * math.exp(-100 * u * u), lambda u: 0.0, -1, 1, 40001)[0] - r["sup915"]) < 1e-4
    assert abs(r["F_bound"] - 2) < 1e-12 and all(abs(sum(complex(math.cos(k * u), math.sin(k * u)) for k in range(1, m + 1))) <= 2 + 1e-12
                                                     for m in (5, 50) for u in np.linspace(PI / 3, 5 * PI / 3, 200))
    assert r["saw_err"][80] < r["saw_err"][20] < r["saw_err"][5] and r["saw_err"][80] < 0.05
    assert abs(r["gibbs"] - 1.851937051982466) < 1e-12
    # A906
    r = R906
    assert r["I"][1] == (0, 1) and r["I"][3] == (Fr(1, 2), 1) and r["I"][6] == (Fr(1, 2), Fr(3, 4)) and r["I"][15] == (Fr(7, 8), 1)
    assert sum(r["hits"]) == 6 and r["hits"][:3] == [1, 1, 0]
    for m in (2, 5, 20):
        assert abs(quad(lambda u: m * m * (1 if 1 / m < u < 2 / m else 0), 0, 1, points=[1 / m, 2 / m]) - r["spike_sq"][m]) < 1e-9
    assert abs(r["e926"][100] - r["e926_lim"]) < 1e-6 and abs(r["e928"][100] - PI * math.comb(200, 100) / 4 ** 100) < 1e-9
    # A907
    r = R907
    assert abs(r["s_i"][1000] - r["lim_i"]) < 2e-3 and abs(r["lim_i"] - complex(-0.5 * LOG2, PI / 4)) < 1e-14
    assert abs(r["osc_roots"][50] - 3) < 1e-9 and abs(r["osc_roots"][51] - 1) < 1e-9
    assert r["osc_ratios"][10] > 1000 and r["osc_ratios"][11] < 1e-3
    # A908
    r = R908
    assert all(abs(u - v) < 1e-12 for u, v in zip(r["recenter"], r["recenter_num"]))
    assert r["B"][:7] == [1, Fr(-1, 2), Fr(1, 6), 0, Fr(-1, 30), 0, Fr(1, 42)] and r["B"][8] == Fr(-1, 30) and r["B"][10] == Fr(5, 66)
    zz = sp.symbols("zz")
    ser = sp.series(zz / (sp.exp(zz) - 1), zz, 0, 8).removeO()
    assert all(sp.Rational(ser.coeff(zz, k)) * sp.factorial(k) == sp.Rational(r["B"][k].numerator, r["B"][k].denominator) for k in range(8))
    assert 0 < 2 - float(r["fib_gf"][50]) < 1e-4 and sp.series(x / (1 - x - x ** 2), x, 0, 8).removeO().coeff(x, 7) == 13
    # A909
    r = R909
    assert all(abs(r["En"][m] - r["En_direct"][m]) < 1e-12 for m in r["En"])
    assert all(0 <= a <= b for a, b in r["bern"].values())
    assert r["half"][:4] == [1, Fr(1, 2), Fr(-1, 8), Fr(1, 16)] and r["mhalf"][:3] == [1, Fr(-1, 2), Fr(3, 8)]
    assert sp.series(sp.sqrt(1 + x), x, 0, 5).removeO().coeff(x, 4) == sp.Rational(-5, 128)
    assert abs(r["ps_half"][200] - r["sqrt2"]) < 1e-3 and abs(r["ps_mhalf"][2000] - r["inv_sqrt2"]) < 0.02
    # A910
    r = R910
    assert all(abs(r["abel"][u] - r["abel_series"][u]) < 1e-12 for u in r["abel_series"])
    assert abs(r["abel"][0.999] - LOG2) < 1e-3 and abs(r["grandi"][0.999] - 0.5) < 1e-3
    assert abs(r["tauber"][1.0] - r["tauber_lim"]) < 1e-9 and abs(r["tauber"][0.99] - r["tauber_lim"]) < 0.02
    # 記分板
    assert len(FS_BOARD) == len(FS_ROWS) * len(FS_COLS)
    for row, _ in FS_ROWS:
        st = {c: FS_BOARD[(row, c)][0] for c, _ in FS_COLS}
        if st["unif"] == Y:                              # 均勻 ⇒ 逐點、均方、極限連續、積分可交換
            assert st["pw"] == Y and st["mean"] == Y and st["cont"] == Y and st["int"] == Y
    assert all(FS_BOARD[(r_, "deriv")][0] != Y for r_, _ in FS_ROWS)
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "function_sequences_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    tol = lambda a, b, e=1e-12: abs(a - b) < e      # noqa: E731
    assert S["a901"]["ex2_int"] == [str(R901["ex2_int"][m]) for m in (1, 2, 5, 10, 100)]
    assert S["a901"]["ex2_lim"] == "1" and S["a901"]["peak_lim"] == "e^(-1)"
    assert S["a902"]["e96"] == [str(R902["e96"][m]) for m in (1, 2, 5, 10)]
    assert all(tol(a, R905["sup914"][m], 1e-9) for a, m in zip(S["a902"]["e914_sup"], (4, 16, 100)))
    assert S["a903"]["c"] == str(R903["c"]) and S["a903"]["f"] == [str(R903["a"]), str(R903["b"])]
    assert all(tol(a, R904["e910_int"][1][m]) for a, m in zip(S["a904"]["e910_c1"], (1, 10, 100))) and S["a904"]["e918_lim"] == "0"
    assert tol(S["a905"]["e915_sup"], R905["sup915"], 1e-8) and tol(S["a905"]["gibbs"], R905["gibbs"])
    assert tol(S["a906"]["e926_R"], R906["e926_lim"]) and tol(S["a906"]["e928_100"], R906["e928"][100], 1e-9)
    assert tol(S["a907"]["lim_i_re"], R907["lim_i"].real) and tol(S["a907"]["lim_i_im"], R907["lim_i"].imag)
    assert S["a908"]["B"] == [str(b) for b in R908["B"]] and S["a908"]["recenter"] == [str(v) for v in R908["recenter"]]
    assert S["a908"]["fib_gf"] == "2" and S["a908"]["fib_coef7"] == 13
    assert S["a909"]["half"] == [str(v) for v in R909["half"]] and S["a909"]["mhalf"] == [str(v) for v in R909["mhalf"]]
    assert all(tol(S["a909"]["En"][str(m)], R909["En"][m], 1e-10) for m in R909["En"])
    assert S["a910"]["abel"] == "log(2)" and S["a910"]["tauber"] == "-1/12*pi^2" and S["a910"]["grandi"] == "1/2"
    return True


if __name__ == "__main__":
    import sys

    if __package__ in (None, ""):
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_funcseq：逐點與均勻收斂、M 判別法與空間填充曲線、逐項積分與微分、均方收斂、冪級數與收斂半徑、冪級數的運算、"
          "Taylor 與 Bernstein、二項級數、Abel 與 Tauber 全部驗證通過" + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_funcseq_sage.json）"))
