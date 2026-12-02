"""
real_complex.py（由 apostol_ma 的 codes\\utils\\ma_numbers.py 同步）—— Apostol《Mathematical Analysis》2e 書前＋第 1 章（The Real and Complex Number Systems）的數學（純 Python，不 import manim）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。場景記作 MN：from combkit import real_complex as MN。）
畫面上的每一個數字都由這裡算；場景先 assert（值寫在 notes\\plan_ch01.md §6 的卡片裡）再畫。每幕要用的數字也可以一次取：MN.card_values("A104")。

一、公理記分板（§1.2–1.3、§1.11、§1.25；非書上的整理）
    STRUCTS = ["Z", "Z5", "Q", "R", "C", "Rstar"]；STRUCT_TEX[s]（\\mathbf{Z}、\\mathbf{Z}_5 …）；AXIOM_NAMES[k]（k = 1..10 的中文短名）
    BOARD[(s, k)] = (state, 理由)：state 是 "yes"、"no"、"na"（沒有意義／前提不成立）
    BOARD_STAGES = {"A101": [...], "A104": [...], "A107": [...], "A111": [...]}：每幕要填哪些格子
    zmod_orders(p) → dict(total, ax7, ax8, ax78)：窮舉 Z_p 的全序（p! 種），數滿足公理 7、公理 8、兩者都滿足的個數（p = 5：120, 0, 58, 0）
    z5_chain() → ["0<1", "1<2", "2<3", "3<4", "4<0"]：假設 0 < 1，用公理 7 一直加 1，繞一圈回到 0 < 0（第二法）
    ext_add(a, b)、ext_mul(a, b)、ext_div(a, b)：R* 的運算（float 的 ±inf；沒有定義回 None）
二、整數（§1.6–1.7、習題 1.1–1.5）
    sub_gcd(a, b) → (steps, d, x, y)：定理 1.6 證明的「大減小」；steps = [(a, b), …]（每步大的在前），d = a·x + b·y
    ext_gcd(a, b) → (d, x, y, divisions)：輾轉相除（第二法），divisions = [(a, q, b, r)] 表示 a = q·b + r
    euclid_rect(a, b) → [(x, y, side)]：a×b 長方形依序切下的正方形（左下角座標與邊長），給 MD.EuclidRect
    factor(n) → {p: e}；is_prime(n)；EUCLID_NUMBERS = [3, 7, 31, 211, 2311, 30031]（前 k 個質數的積 + 1；30031 = 59·509）
    fib(n)（x_1 = x_2 = 1）；binet(n)（習題 1.5 的 (a^n − b^n)/(a − b)）
三、無理數（§1.8–1.9、習題 1.13、1.16）
    e_trap(k) → dict(s, s_int, value, bound)：s = s_{2k−1}（Fraction），s_int = (2k−1)!·s（整數），value = (2k−1)!(e^{−1} − s)（mpmath），bound = 1/(2k)
    pell_step(r) = (a + 2b)/(a + b)；pell_seq(n) → [1, 3/2, 7/5, …]（n 項 Fraction）
    q_hole(r, n) → n 個有理上界：r、g(r)、g(g(r)) …，g(r) = (3r + 4)/(2r + 3)；每個平方 > 2、一個比一個小
    v2(n)：n 的質因數 2 的次數（√2 = a/b ⇒ a² = 2b² 的次數論證）
四、上確界（§1.10–1.12、習題 1.19）
    approx_witness(a)：S = {1 − 1/n} 裡第一個 > a 的元素的 n（a = 99/100 → 101）
    ex119a(N) → (max, 取到的 (p, q, r), 範圍內最小值)；EX119A_SUP = 31/30
    ex119b() → (1/3, 3)：3x² − 10x + 3 < 0 的解是開區間 (1/3, 3)
五、阿基米德與小數（§1.13–1.17、習題 1.7、1.8、1.17、1.22）
    archimedes_n(x, y)：最小的正整數 n 使 n·x > y（Fraction 精確）
    digits(x, n, base=10, rule="floor")：定理 1.20 的位數 [a_0, a_1, …, a_n]；x 可以是 int、Fraction 或 ("sqrt", m)；
        rule="ceil" 是第二種定義（r_n < x ≤ r_n + base^{−n}，1/8 → 0.124999…）
    digits_greedy(x, n, base=10)：照定理 1.20 的文字一位一位試（第二法）
    nested(x, n) → [(r_k, r_k + 10^{−k})]，k = 0..n（Fraction；數線放大鏡用）
    repeating_to_fraction(prefix, rep)："33"、"4" → 301/900；terminates(x)：分母只有 2、5（習題 1.8）
    factorial_base(x) → [a_1, …, a_n]（習題 1.17）
六、不等式（§1.18–1.19、習題 1.23、1.25、1.26）
    cs_parts(a, b) → dict(A, B, C, B2, AC, gap, lagrange, xmin, ymin)：Σ(a_k x + b_k)² = A x² + 2B x + C 的係數與最低點
    minkowski(a, b) → (|a + b|, |a| + |b|)；chebyshev(a, b) → (Σa·Σb, n·Σab)
七、複數（§1.21–1.32、習題 1.27–1.47）
    Pair(x1, x2)：定義 1.26 的數對；+、−、*、/（定義 1.31 的倒數）、conj()、abs2()、abs()、to_complex()；I_PAIR = Pair(0, 1)
    arg(z)：主輻角 (−π, π]；arg_tan(z)：習題 1.35 的分段公式（第二法）
    n12(z1, z2)：定理 1.48 的整數；Log(z) = log|z| + i·arg(z)；cexp(z)（定義 1.40）；cpow(z, w) = e^{w Log z}（定義 1.55）
    roots(z, n)：定理 1.51 的 n 個 n 次方根（k = 0..n−1）
    ccos(z)、csin(z)（定義 1.58）；ccos_xy(z)、csin_xy(z)（定理 1.59，第二法）
    acos_two(w)：cos z = w 且 −π < Re z ≤ π 的兩個解（習題 1.47）
    pseudo_order(kind) → {k: (成立?, 反例)}，k = 6..9：kind "modarg"（習題 1.36，先比模再比輻角）、"lex"（習題 1.37，字典序）
    EX127 = {"a": −2+2i, "b": (−6+17i)/25, "c": 1+i, "d": 1+i}；EX128B = [0, 1, −1/2 ± (√3/2) i]
八、無窮遠點（§1.20、§1.33）
    EXT_TABLE：[(LaTeX 式子, 結果的 LaTeX 或 None＝書上沒有定義)]；CSTAR_TABLE 同理（定義 1.60）
    stereo(z) → (X, Y, Z)：直徑 1、南極在原點、北極 (0, 0, 1) 的 Riemann 球；stereo_inv(P)；cap_height(r) = r²/(1 + r²)
九、習題工作坊（習題 1.44(iii)、1.45、1.49、1.50；第 8 章習題 8.46 的預告）
    demoivre(n) → (cos 項, sin 項)：cos nθ、sin nθ 寫成 Σ c·cos^p θ·sin^q θ 的 [(c, p, q)]
    P_coeffs(m)：P_m 的係數（x^m 起，[7, −35, 21, −1] 當 m = 3）；P_roots(m)：cot²(πk/(2m+1))，k = 1..m
    cot_sums(m) → (Σcot², m(2m−1)/3, Σcot⁴, m(2m−1)(4m²+10m−9)/45)
    basel_bounds(m) → (下界, Σ_{k≤m} 1/k², 上界)；sine_product(n) → (∏ sin(kπ/n), n/2^{n−1})
十、書前：CHAPTERS = [(章, 英文名, 中文名, 書頁)]；DEPS（相依圖的邊）；prerequisites(n)；longest_chains()；COURSES
十一、card_values(code) → 該幕畫面上要出現的數字（dict）
十二、Sage 對照：在 codes\\sage_check\\ 執行 ..\\..\\..\\..\\sage_check\\sage_run.bat ma_numbers_sage.py 得到 ma_numbers_sage.json；check() 讀它比對。
    Sage 沒有對應函數的（Z_p 的排序窮舉、偽序、R* 運算表、球極投影）用第二法核對，codes\\README.md 註明「Sage 未對照」。
"""
import cmath
import json
import math
from fractions import Fraction as F
from itertools import permutations
from math import comb, factorial, isqrt
from pathlib import Path

import mpmath

mpmath.mp.dps = 50
SAGE_DIR = Path(__file__).resolve().parent / "data"
PI = math.pi
TOL = 1e-12


# =============================================================================
# 一、公理記分板
# =============================================================================
STRUCTS = ["Z", "Z5", "Q", "R", "C", "Rstar"]
STRUCT_TEX = {"Z": r"\mathbf{Z}", "Z5": r"\mathbf{Z}_5", "Q": r"\mathbf{Q}", "R": r"\mathbf{R}", "C": r"\mathbf{C}",
              "Rstar": r"\mathbf{R}^*"}
AXIOM_NAMES = {1: "交換律", 2: "結合律", 3: "分配律", 4: "能減", 5: "能除", 6: "三一律", 7: "加法保序", 8: "正×正＝正",
               9: "遞移律", 10: "完備性"}
_Y, _N, _NA = "yes", "no", "na"
BOARD = {}
for _k in range(1, 11):
    BOARD[("R", _k)] = (_Y, "實數就是守這十條的東西")
for _k in range(1, 10):
    BOARD[("Q", _k)] = (_Y, "有理數也守前九條")
BOARD[("Q", 10)] = (_N, "{x∈Q : x²<2} 有上界，但在 Q 裡沒有最小上界")
for _k in (1, 2, 3, 4):
    BOARD[("Z", _k)] = (_Y, "整數的加減乘都封閉")
BOARD[("Z", 5)] = (_N, "2z = 1 沒有整數解")
for _k in (6, 7, 8, 9):
    BOARD[("Z", _k)] = (_Y, "整數照實數的大小排")
BOARD[("Z", 10)] = (_Y, "有上界的整數集合一定有最大元素")
for _k in (1, 2, 3, 4, 5):
    BOARD[("Z5", _k)] = (_Y, "模 5 的加法乘法，2·3 = 1，每個非零數都能除")
BOARD[("Z5", 6)] = (_Y, "隨便排一個順序就好")
BOARD[("Z5", 7)] = (_N, "從 0<1 一直加 1：0<1<2<3<4<0，繞回自己")
BOARD[("Z5", 8)] = (_Y, "把 0 排最小：非零乘非零還是非零")
BOARD[("Z5", 9)] = (_Y, "全序都遞移")
BOARD[("Z5", 10)] = (_NA, "沒有順序，談不上上界")
for _k in (1, 2, 3, 4, 5):
    BOARD[("C", _k)] = (_Y, "定理 1.27–1.32")
for _k in (6, 7, 8):
    BOARD[("C", _k)] = (_N, "6、7、8 不能同時成立（§1.25）")
BOARD[("C", 9)] = (_NA, "沒有順序")
BOARD[("C", 10)] = (_NA, "沒有順序")
for _k in (1, 2, 3):
    BOARD[("Rstar", _k)] = (_NA, "(+∞)+(−∞) 沒有定義：運算不是處處有定義")
BOARD[("Rstar", 4)] = (_N, "(+∞) + z = 0 沒有解")
BOARD[("Rstar", 5)] = (_N, "(+∞)·z = 1 沒有解")
BOARD[("Rstar", 6)] = (_Y, "定義 1.24(e)：−∞ < x < +∞")
BOARD[("Rstar", 7)] = (_N, "1 < 2，但 1 + (+∞) = 2 + (+∞)")
BOARD[("Rstar", 8)] = (_Y, "正 × 正：有限、+∞ 都還是正的")
BOARD[("Rstar", 9)] = (_Y, "遞移")
BOARD[("Rstar", 10)] = (_Y, "每個非空集合都有 sup（沒有上界就是 +∞）")
BOARD_STAGES = {
    "A101": [(s, k) for s in ("Z", "Z5", "Q", "R") for k in range(1, 10)],
    "A104": [("Z", 10), ("Q", 10), ("R", 10), ("Z5", 10)],
    "A107": [("C", k) for k in range(1, 11)],
    "A111": [("Rstar", k) for k in range(1, 11)],
}


def zmod_orders(p):
    """窮舉 Z_p 上的全序（p! 種排法；公理 6、9 自動成立），數滿足公理 7、8 的個數。"""
    els = range(p)
    tot = a7 = a8 = a78 = 0
    for perm in permutations(els):
        rank = {v: i for i, v in enumerate(perm)}

        def lt(x, y):
            return rank[x] < rank[y]

        ok7 = all(not lt(x, y) or lt((x + z) % p, (y + z) % p) for x in els for y in els for z in els)
        ok8 = all(not (lt(0, x) and lt(0, y)) or lt(0, (x * y) % p) for x in els for y in els)
        tot += 1
        a7 += ok7
        a8 += ok8
        a78 += ok7 and ok8
    return dict(total=tot, ax7=a7, ax8=a8, ax78=a78)


def z5_chain():
    """假設 0 < 1；公理 7（兩邊加 1）一直用：0<1、1<2、2<3、3<4、4<0（模 5），遞移得 0 < 0。"""
    return [f"{k}<{(k + 1) % 5}" for k in range(5)]


def _ext(v):
    return None if isinstance(v, float) and math.isnan(v) else v


def ext_add(a, b):
    return _ext(float(a) + float(b))


def ext_mul(a, b):
    return _ext(float(a) * float(b))


def ext_div(a, b):
    if float(b) == 0.0:
        return None
    return _ext(float(a) / float(b))


INF = math.inf


# =============================================================================
# 二、整數
# =============================================================================
def sub_gcd(a, b):
    """定理 1.6 的證明：(a, b) → (a − b, b)（大的減小的），追蹤係數；回 (steps, d, x, y)，d = a·x + b·y。"""
    A, B = (a, 1, 0), (b, 0, 1)
    if A[0] < B[0]:
        A, B = B, A
    steps = [(A[0], B[0])]
    while B[0] != 0:
        A = (A[0] - B[0], A[1] - B[1], A[2] - B[2])
        if A[0] < B[0]:
            A, B = B, A
        steps.append((A[0], B[0]))
    return steps, A[0], A[1], A[2]


def ext_gcd(a, b):
    """輾轉相除（第二法）：回 (d, x, y, divisions)。"""
    divisions = []
    r0, r1, s0, s1, t0, t1 = a, b, 1, 0, 0, 1
    while r1:
        q = r0 // r1
        divisions.append((r0, q, r1, r0 - q * r1))
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
        t0, t1 = t1, t0 - q * t1
    return r0, s0, t0, divisions


def euclid_rect(a, b):
    """a×b 長方形（寬 a、高 b）一直切下最大的正方形：回 [(x, y, 邊長)]（左下角座標）。"""
    out, x0, y0, w, h = [], 0, 0, a, b
    while w and h:
        if w >= h:
            out.append((x0, y0, h))
            x0, w = x0 + h, w - h
        else:
            out.append((x0, y0, w))
            y0, h = y0 + w, h - w
    return out


def factor(n):
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def is_prime(n):
    return n > 1 and factor(n) == {n: 1}


PRIMES_6 = [2, 3, 5, 7, 11, 13]
EUCLID_NUMBERS = [math.prod(PRIMES_6[:k]) + 1 for k in range(1, 7)]   # 3, 7, 31, 211, 2311, 30031


def fib(n):
    a, b = 1, 1
    for _ in range(n - 1):
        a, b = b, a + b
    return a


def binet(n):
    s5 = mpmath.sqrt(5)
    a, b = (1 + s5) / 2, (1 - s5) / 2
    return (a ** n - b ** n) / (a - b)


# =============================================================================
# 三、無理數
# =============================================================================
def e_trap(k):
    s = sum(F((-1) ** j, factorial(j)) for j in range(2 * k))
    s_int = factorial(2 * k - 1) * s
    value = factorial(2 * k - 1) * (mpmath.e ** -1 - mpmath.mpf(s.numerator) / s.denominator)
    return dict(s=s, s_int=s_int, value=value, bound=F(1, 2 * k))


def _e_trap_tail(k, terms=40):
    """第二法：(2k−1)! Σ_{j≥2k} (−1)^j / j!（有理數精確，截 40 項）。"""
    f = factorial(2 * k - 1)
    return sum(F((-1) ** j * f, factorial(j)) for j in range(2 * k, 2 * k + terms))


def pell_step(r):
    r = F(r)
    return F(r.numerator + 2 * r.denominator, r.numerator + r.denominator)


def pell_seq(n):
    out = [F(1)]
    while len(out) < n:
        out.append(pell_step(out[-1]))
    return out


def q_hole(r, n):
    out = [F(r)]
    while len(out) < n:
        x = out[-1]
        out.append((3 * x + 4) / (2 * x + 3))
    return out


def v2(n):
    k = 0
    while n % 2 == 0:
        n //= 2
        k += 1
    return k


# =============================================================================
# 四、上確界
# =============================================================================
def approx_witness(a):
    a = F(a)
    n = math.floor(1 / (1 - a)) + 1
    return n


def ex119a(N):
    best, arg, low = F(-1), None, None
    for p in range(1, N + 1):
        for q in range(1, N + 1):
            for r in range(1, N + 1):
                v = F(1, 2 ** p) + F(1, 3 ** q) + F(1, 5 ** r)
                if v > best:
                    best, arg = v, (p, q, r)
                low = v if low is None or v < low else low
    return best, arg, low


EX119A_SUP = F(31, 30)


def ex119b():
    # 3x² − 10x + 3 = (3x − 1)(x − 3)：兩根之間 < 0
    disc = 100 - 36
    r1, r2 = F(10 - isqrt(disc), 6), F(10 + isqrt(disc), 6)
    return r1, r2


# =============================================================================
# 五、阿基米德與小數
# =============================================================================
def archimedes_n(x, y):
    x, y = F(x), F(y)
    if y < 0:
        return 1
    return math.floor(y / x) + 1


def _floor_scaled(x, k, base):
    """floor(base^k · x)，精確。"""
    if isinstance(x, tuple) and x[0] == "sqrt":
        return isqrt(x[1] * base ** (2 * k))
    x = F(x)
    return math.floor(x * base ** k)


def _ceil_minus_scaled(x, k, base):
    """比 base^k·x 小的最大整數（第二種定義用）。"""
    if isinstance(x, tuple) and x[0] == "sqrt":
        m = x[1] * base ** (2 * k)
        s = isqrt(m)
        return s - 1 if s * s == m else s
    x = F(x)
    return math.ceil(x * base ** k) - 1


def digits(x, n, base=10, rule="floor"):
    g = _floor_scaled if rule == "floor" else _ceil_minus_scaled
    t = [g(x, k, base) for k in range(n + 1)]
    return [t[0]] + [t[k] - base * t[k - 1] for k in range(1, n + 1)]


def _le(r, x):
    """r ≤ x，r 是 Fraction；x 是 Fraction 或 ("sqrt", m)。"""
    if isinstance(x, tuple):
        return r < 0 or r * r <= x[1]
    return r <= F(x)


def digits_greedy(x, n, base=10):
    """照定理 1.20 的文字：a_0 是 ≤ x 的最大整數；a_k 是使 r_{k−1} + a_k/base^k ≤ x 的最大整數。"""
    a0 = 0
    while _le(F(a0 + 1), x):
        a0 += 1
    out, r = [a0], F(a0)
    for k in range(1, n + 1):
        d = 0
        while d < base - 1 and _le(r + F(d + 1, base ** k), x):
            d += 1
        out.append(d)
        r += F(d, base ** k)
    return out


def nested(x, n, base=10):
    ds = digits(x, n, base)
    out, r = [], F(0)
    for k, d in enumerate(ds):
        r += F(d, base ** k)
        out.append((r, r + F(1, base ** k)))
    return out


def repeating_to_fraction(prefix, rep):
    p, q = len(prefix), len(rep)
    return F(int(prefix + rep) - int(prefix or "0"), 10 ** p * (10 ** q - 1))


def terminates(x):
    d = F(x).denominator
    for p in (2, 5):
        while d % p == 0:
            d //= p
    return d == 1


def factorial_base(x):
    x = F(x)
    a, k = [math.floor(x)], 2
    while (factorial(k - 1) * x).denominator != 1:
        a.append(math.floor(factorial(k) * x) - k * math.floor(factorial(k - 1) * x))
        k += 1
    return a


# =============================================================================
# 六、不等式
# =============================================================================
def cs_parts(a, b):
    A = sum(t * t for t in a)
    B = sum(s * t for s, t in zip(a, b))
    C = sum(t * t for t in b)
    n = len(a)
    lag = sum((a[k] * b[j] - a[j] * b[k]) ** 2 for k in range(n) for j in range(k + 1, n))
    xmin = F(-B, A)
    return dict(A=A, B=B, C=C, B2=B * B, AC=A * C, gap=A * C - B * B, lagrange=lag, xmin=xmin,
                ymin=F(A * C - B * B, A))


def minkowski(a, b):
    lhs = math.sqrt(sum((s + t) ** 2 for s, t in zip(a, b)))
    return lhs, math.sqrt(sum(t * t for t in a)) + math.sqrt(sum(t * t for t in b))


def chebyshev(a, b):
    return sum(a) * sum(b), len(a) * sum(s * t for s, t in zip(a, b))


# =============================================================================
# 七、複數
# =============================================================================
class Pair:
    """定義 1.26：複數＝實數的有序對。座標用 Fraction 時運算是精確的。"""

    def __init__(self, x1, x2):
        self.x1, self.x2 = x1, x2

    def __add__(self, o):
        return Pair(self.x1 + o.x1, self.x2 + o.x2)

    def __sub__(self, o):
        return Pair(self.x1 - o.x1, self.x2 - o.x2)

    def __neg__(self):
        return Pair(-self.x1, -self.x2)

    def __mul__(self, o):
        return Pair(self.x1 * o.x1 - self.x2 * o.x2, self.x1 * o.x2 + self.x2 * o.x1)

    def inv(self):
        d = self.x1 * self.x1 + self.x2 * self.x2
        return Pair(F(self.x1) / d if isinstance(d, int) else self.x1 / d,
                    F(-self.x2) / d if isinstance(d, int) else -self.x2 / d)

    def __truediv__(self, o):
        return self * o.inv()

    def conj(self):
        return Pair(self.x1, -self.x2)

    def abs2(self):
        return self.x1 * self.x1 + self.x2 * self.x2

    def abs(self):
        return math.sqrt(self.abs2())

    def to_complex(self):
        return complex(self.x1, self.x2)

    def __eq__(self, o):
        return self.x1 == o.x1 and self.x2 == o.x2

    def __repr__(self):
        return f"({self.x1}, {self.x2})"


I_PAIR = Pair(0, 1)


def arg(z):
    z = complex(z)
    if z == 0:
        raise ValueError("arg(0) 沒有定義")
    if z.imag == 0:
        return 0.0 if z.real > 0 else PI
    return math.atan2(z.imag, z.real)


def arg_tan(z):
    """習題 1.35 的分段公式（第二法）。"""
    x, y = complex(z).real, complex(z).imag
    if x > 0:
        return math.atan(y / x)
    if x < 0:
        return math.atan(y / x) + PI if y >= 0 else math.atan(y / x) - PI
    if y > 0:
        return PI / 2
    if y < 0:
        return -PI / 2
    raise ValueError("arg(0) 沒有定義")


def n12(z1, z2):
    s = arg(z1) + arg(z2)
    if -PI < s <= PI:
        return 0
    return 1 if s <= -PI else -1


def cexp(z):
    z = complex(z)
    return math.exp(z.real) * complex(math.cos(z.imag), math.sin(z.imag))


def Log(z):
    return complex(math.log(abs(complex(z))), arg(z))


def cpow(z, w):
    return cexp(complex(w) * Log(z))


def roots(z, n):
    R = abs(complex(z)) ** (1.0 / n)
    return [R * cexp(1j * (arg(z) / n + 2 * PI * k / n)) for k in range(n)]


def ccos(z):
    z = complex(z)
    return (cexp(1j * z) + cexp(-1j * z)) / 2


def csin(z):
    z = complex(z)
    return (cexp(1j * z) - cexp(-1j * z)) / 2j


def ccos_xy(z):
    x, y = complex(z).real, complex(z).imag
    return complex(math.cos(x) * math.cosh(y), -math.sin(x) * math.sinh(y))


def csin_xy(z):
    x, y = complex(z).real, complex(z).imag
    return complex(math.sin(x) * math.cosh(y), math.cos(x) * math.sinh(y))


def acos_two(w):
    z0 = cmath.acos(complex(w))
    z1 = -z0
    sols = []
    for z in (z0, z1):
        x = z.real
        while x <= -PI:
            x += 2 * PI
        while x > PI:
            x -= 2 * PI
        sols.append(complex(x, z.imag))
    return sorted(sols, key=lambda z: (-round(z.real, 12), -z.imag))


def _gauss_grid(r=2):
    return [complex(a, b) for a in range(-r, r + 1) for b in range(-r, r + 1)]


def _lt_modarg(z1, z2):
    m1, m2 = round(abs(z1) ** 2), round(abs(z2) ** 2)          # 格點上 |z|² 是整數
    if m1 != m2:
        return m1 < m2
    if z1 == z2 or m1 == 0:
        return False
    return arg(z1) < arg(z2)


def _lt_lex(z1, z2):
    return z1.real < z2.real or (z1.real == z2.real and z1.imag < z2.imag)


PSEUDO = {"modarg": _lt_modarg, "lex": _lt_lex}


def pseudo_order(kind, r=2):
    """在 |a|,|b| ≤ r 的 Gauss 整數上測公理 6–9；回 {k: (成立?, 第一個反例)}。"""
    lt = PSEUDO[kind]
    G = _gauss_grid(r)
    res = {}
    bad = None
    for x in G:
        for y in G:
            c = (x == y) + lt(x, y) + lt(y, x)
            if c != 1 and bad is None:
                bad = (x, y)
    res[6] = (bad is None, bad)
    bad = None
    for x in G:
        for y in G:
            if lt(x, y):
                for z in G:
                    if not lt(x + z, y + z) and bad is None:
                        bad = (x, y, z)
    res[7] = (bad is None, bad)
    bad = None
    for x in G:
        for y in G:
            if lt(0, x) and lt(0, y) and not lt(0, x * y) and bad is None:
                bad = (x, y)
    res[8] = (bad is None, bad)
    bad = None
    for x in G:
        for y in G:
            if lt(x, y):
                for z in G:
                    if lt(y, z) and not lt(x, z) and bad is None:
                        bad = (x, y, z)
    res[9] = (bad is None, bad)
    return res


EX127 = {"a": complex(-2, 2), "b": complex(F(-6, 25), F(17, 25)), "c": complex(1, 1), "d": complex(1, 1)}
EX128B = [complex(0, 0), complex(1, 0), complex(-0.5, math.sqrt(3) / 2), complex(-0.5, -math.sqrt(3) / 2)]


# =============================================================================
# 八、無窮遠點
# =============================================================================
EXT_TABLE = [
    (r"x+(+\infty)", r"+\infty"), (r"x+(-\infty)", r"-\infty"), (r"x-(+\infty)", r"-\infty"), (r"x-(-\infty)", r"+\infty"),
    (r"x/(\pm\infty)", r"0"), (r"x>0:\ x(+\infty)", r"+\infty"), (r"x<0:\ x(+\infty)", r"-\infty"),
    (r"(+\infty)+(+\infty)", r"+\infty"), (r"(+\infty)(-\infty)", r"-\infty"),
    (r"(+\infty)+(-\infty)", None), (r"0\cdot(+\infty)", None), (r"(+\infty)/(+\infty)", None),
]
CSTAR_TABLE = [
    (r"z+\infty", r"\infty"), (r"z-\infty", r"\infty"), (r"z/\infty", r"0"), (r"z\neq0:\ z\cdot\infty", r"\infty"),
    (r"z\neq0:\ z/0", r"\infty"), (r"\infty+\infty", r"\infty"), (r"\infty\cdot\infty", r"\infty"),
    (r"\infty-\infty", None), (r"0\cdot\infty", None), (r"0/0", None),
]


def stereo(z):
    z = complex(z)
    m = abs(z) ** 2
    return (z.real / (1 + m), z.imag / (1 + m), m / (1 + m))


def stereo_inv(P):
    X, Y, Z = P
    return complex(X, Y) / (1 - Z)


def cap_height(r):
    return F(r) ** 2 / (1 + F(r) ** 2) if isinstance(r, (int, F)) else r * r / (1 + r * r)


def _stereo_by_line(z):
    """第二法：北極 N=(0,0,1) 到 (x, y, 0) 的直線 N + s(P − N) 與球 x² + y² + (z − ½)² = ¼ 的交點（解二次方程）。"""
    z = complex(z)
    dx, dy, dz = z.real, z.imag, -1.0
    a = dx * dx + dy * dy + dz * dz
    b = 2 * dz * 0.5                     # 2·(N − C)·d，N − C = (0, 0, ½)
    s = -b / a                           # 另一根是 s = 0（北極本身）
    return (s * dx, s * dy, 1 + s * dz)


# =============================================================================
# 九、習題工作坊
# =============================================================================
def demoivre(n):
    cos_terms, sin_terms = [], []
    for k in range(n + 1):
        c = comb(n, k) * (1j ** k)
        c = complex(round(c.real), round(c.imag))
        if c.real:
            cos_terms.append((int(c.real), n - k, k))
        if c.imag:
            sin_terms.append((int(c.imag), n - k, k))
    return cos_terms, sin_terms


def P_coeffs(m):
    return [(-1) ** j * comb(2 * m + 1, 2 * j + 1) for j in range(m + 1)]


def P_roots(m):
    return [1 / math.tan(PI * k / (2 * m + 1)) ** 2 for k in range(1, m + 1)]


def cot_sums(m):
    s2 = sum(1 / mpmath.tan(mpmath.pi * k / (2 * m + 1)) ** 2 for k in range(1, m + 1))
    s4 = sum(1 / mpmath.tan(mpmath.pi * k / (2 * m + 1)) ** 4 for k in range(1, m + 1))
    return s2, F(m * (2 * m - 1), 3), s4, F(m * (2 * m - 1) * (4 * m * m + 10 * m - 9), 45)


def basel_bounds(m):
    c = (mpmath.pi / (2 * m + 1)) ** 2
    t = mpmath.mpf(m * (2 * m - 1)) / 3
    return c * t, sum(mpmath.mpf(1) / k ** 2 for k in range(1, m + 1)), c * (t + m)


def sine_product(n):
    return mpmath.fprod(mpmath.sin(k * mpmath.pi / n) for k in range(1, n)), F(n, 2 ** (n - 1))


# =============================================================================
# 十、書前
# =============================================================================
CHAPTERS = [
    (1, "The Real and Complex Number Systems", "實數與複數", 1),
    (2, "Some Basic Notions of Set Theory", "集合論的基本概念", 32),
    (3, "Elements of Point Set Topology", "點集拓樸", 47),
    (4, "Limits and Continuity", "極限與連續", 70),
    (5, "Derivatives", "導數", 104),
    (6, "Functions of Bounded Variation and Rectifiable Curves", "有界變差與可求長曲線", 127),
    (7, "The Riemann–Stieltjes Integral", "Riemann–Stieltjes 積分", 140),
    (8, "Infinite Series and Infinite Products", "無窮級數與無窮乘積", 183),
    (9, "Sequences of Functions", "函數列", 218),
    (10, "The Lebesgue Integral", "Lebesgue 積分", 252),
    (11, "Fourier Series and Fourier Integrals", "Fourier 級數與積分", 306),
    (12, "Multivariable Differential Calculus", "多變數微分", 344),
    (13, "Implicit Functions and Extremum Problems", "隱函數與極值", 367),
    (14, "Multiple Riemann Integrals", "多重 Riemann 積分", 388),
    (15, "Multiple Lebesgue Integrals", "多重 Lebesgue 積分", 405),
    (16, "Cauchy's Theorem and the Residue Calculus", "Cauchy 定理與留數", 434),
]
DEPS = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (4, 8), (8, 9), (7, 9), (7, 14), (5, 12), (12, 13), (12, 14),
        (9, 10), (10, 11), (9, 16), (10, 15), (14, 15)]
COURSES = {"微分學": [1, 2, 3, 4, 5, 12, 13], "積分論": [6, 7, 8, 9, 10, 11, 14, 15]}


def prerequisites(n):
    pre, stack = set(), [n]
    while stack:
        v = stack.pop()
        for a, b in DEPS:
            if b == v and a not in pre:
                pre.add(a)
                stack.append(a)
    return sorted(pre)


def longest_chains():
    best = {}

    def chains_to(v):
        if v in best:
            return best[v]
        ins = [a for a, b in DEPS if b == v]
        if not ins:
            best[v] = [[v]]
        else:
            cand = [c + [v] for a in ins for c in chains_to(a)]
            L = max(len(c) for c in cand)
            best[v] = [c for c in cand if len(c) == L]
        return best[v]

    allc = [c for n in range(1, 17) for c in chains_to(n)]
    L = max(len(c) for c in allc)
    return [c for c in allc if len(c) == L]


# =============================================================================
# 十一、每幕的數字
# =============================================================================
def card_values(code):
    if code == "A001":
        return dict(n_chapters=16, n_edges=len(DEPS), pre5=prerequisites(5), pre15=prerequisites(15),
                    longest=longest_chains(), courses=COURSES)
    if code == "A101":
        z = zmod_orders(5)
        return dict(thm11=(3, 2, F(1, 2), F(5, 2)), z5_inv2=3, z5_five_ones=(1 + 1 + 1 + 1 + 1) % 5, z5_orders=z,
                    z5_chain=z5_chain())
    if code == "A102":
        steps, d, x, y = sub_gcd(84, 30)
        return dict(steps=steps, d=d, x=x, y=y, divisions=ext_gcd(84, 30)[3], rect=euclid_rect(84, 30),
                    f360=factor(360), euclid=EUCLID_NUMBERS, f30031=factor(30031), m11=factor(2 ** 11 - 1),
                    f5=factor(2 ** 32 + 1), fib12=[fib(n) for n in range(1, 13)])
    if code == "A103":
        return dict(e_trap=[(k, float(e_trap(k)["value"]), e_trap(k)["bound"]) for k in range(1, 6)],
                    pell=pell_seq(8), pell_err=[float(r) - math.sqrt(2) for r in pell_seq(8)],
                    dirichlet=(abs(F(7, 5) - math.sqrt(2)), F(1, 25)))
    if code == "A104":
        return dict(witness=approx_witness(F(99, 100)), ex119a=EX119A_SUP, ex119b=ex119b(),
                    q_hole=q_hole(F(3, 2), 4))
    if code == "A105":
        return dict(arch=archimedes_n(F(1, 1000), 7), sqrt2=digits(("sqrt", 2), 8), nested=nested(("sqrt", 2), 4),
                    eighth_floor=digits(F(1, 8), 6), eighth_ceil=digits(F(1, 8), 6, rule="ceil"),
                    ex17=repeating_to_fraction("33", "4"), third_b2=digits(F(1, 3), 8, base=2),
                    third_b3=digits(F(1, 3), 3, base=3), fact53=factorial_base(F(5, 3)))
    if code == "A106":
        return dict(cs=cs_parts((1, 2, 3), (4, 5, 6)), cs_eq=cs_parts((1, 2, 3), (2, 4, 6)),
                    mink=minkowski((1, 2, 3), (4, 5, 6)), cheb=chebyshev((3, 2, 1), (3, 2, 1)))
    if code == "A107":
        return dict(i2=I_PAIR * I_PAIR, p12_34=Pair(1, 2) * Pair(3, 4), ex127=EX127, ex128b=EX128B,
                    ex128c=sum(1j ** k for k in range(101)), modarg=pseudo_order("modarg"), lex=pseudo_order("lex"))
    if code == "A108":
        z1 = complex(-1, 1)
        return dict(arg_z1=arg(z1), n=n12(z1, z1), arg_prod=arg(z1 * z1), arg_m1mi=arg_tan(complex(-1, -1)),
                    ex138=(arg(z1), arg(-1j), arg(z1 / -1j)))
    if code == "A109":
        return dict(cube_m8=roots(-8, 3), six=roots(1, 6), log1i=Log(1 + 1j), log_m2i=Log(-2j),
                    two_log_z1=2 * Log(complex(-1, 1)))
    if code == "A110":
        return dict(ii=cpow(1j, 1j).real, m1i=cpow(-1, 1j).real, fallacy=(cpow(1, 0.5), cpow(-1, 0.5) ** 2,
                    n12(-1, -1)), cos1i=ccos(1 + 1j), cosi=ccos(1j).real,
                    cosh=[math.cosh(y) for y in range(1, 6)], acos2=acos_two(2), acosi=acos_two(1j))
    if code == "A111":
        return dict(caps=[(r, cap_height(F(r))) for r in (1, F(3, 2), 2, 10)], stereo_1=stereo(1), stereo_i=stereo(1j))
    if code == "A112":
        m3 = cot_sums(3)
        return dict(demoivre3=demoivre(3), P3=P_coeffs(3), P3_roots=P_roots(3), sum2=m3[1], sum4=m3[3],
                    basel={m: tuple(float(v) for v in basel_bounds(m)) for m in (3, 10, 100)},
                    pi2_6=math.pi ** 2 / 6, sine6=sine_product(6)[1])
    raise KeyError(code)


# =============================================================================
# 十二、自我測試
# =============================================================================
def _close(a, b, tol=TOL):
    return abs(complex(a) - complex(b)) < tol


def check():
    # ---- 一、記分板
    assert all((s, k) in BOARD for s in STRUCTS for k in range(1, 11))
    staged = [c for v in BOARD_STAGES.values() for c in v]
    assert len(staged) == len(set(staged)) == 60 and set(staged) == {(s, k) for s in STRUCTS for k in range(1, 11)}
    z = zmod_orders(5)
    assert z == dict(total=120, ax7=0, ax8=58, ax78=0), z
    # 第二法：公理 8 只看「比 0 大」的集合 P 是否對乘法封閉；封閉的 P 只有 ∅、{1}、{1,4}、{1,2,3,4}，排法 |P|!·(4−|P|)!
    closed = [P for r in range(5) for P in __import__("itertools").combinations((1, 2, 3, 4), r)
              if all((a * b) % 5 in P for a in P for b in P)]
    assert sorted(closed) == sorted([(), (1,), (1, 4), (1, 2, 3, 4)])
    assert sum(factorial(len(P)) * factorial(4 - len(P)) for P in closed) == 58
    for p in (2, 3):
        assert zmod_orders(p)["ax7"] == 0
    assert (2 * 3) % 5 == 1 and (1 + 1 + 1 + 1 + 1) % 5 == 0
    assert z5_chain()[-1] == "4<0"
    assert ext_add(INF, -INF) is None and ext_mul(0, INF) is None and ext_div(INF, INF) is None
    assert ext_add(5, INF) == INF and ext_add(5, -INF) == -INF and ext_div(5, INF) == 0 and ext_mul(-2, INF) == -INF
    assert ext_mul(INF, -INF) == -INF and ext_mul(-INF, -INF) == INF and ext_add(1, INF) == ext_add(2, INF)
    assert all(ext_add(INF, zz) != 0 for zz in (-1e300, 0, 1e300, INF, -INF))
    assert all(ext_mul(INF, zz) != 1 for zz in (-1e-300, 1e-300, 0, 7, INF, -INF))
    # ---- 二、整數
    steps, d, x, y = sub_gcd(84, 30)
    assert steps == [(84, 30), (54, 30), (30, 24), (24, 6), (18, 6), (12, 6), (6, 6), (6, 0)]
    assert (d, x, y) == (6, -1, 3) and 84 * x + 30 * y == 6
    d2, x2, y2, divs = ext_gcd(84, 30)
    assert d2 == math.gcd(84, 30) == 6 and 84 * x2 + 30 * y2 == 6
    assert divs == [(84, 2, 30, 24), (30, 1, 24, 6), (24, 4, 6, 0)]
    rect = euclid_rect(84, 30)
    assert sum(s * s for _, _, s in rect) == 84 * 30 and rect[-1][2] == 6 and len(rect) == len(steps) - 1
    for a in range(1, 40):
        for b in range(1, 40):
            assert sub_gcd(a, b)[1] == ext_gcd(a, b)[0] == math.gcd(a, b)
            _, dd, xx, yy = sub_gcd(a, b)
            assert a * xx + b * yy == dd
    assert factor(360) == {2: 3, 3: 2, 5: 1} and factor(2047) == {23: 1, 89: 1}
    assert factor(2 ** 32 + 1) == {641: 1, 6700417: 1} and all(is_prime(2 ** (2 ** m) + 1) for m in range(5))
    assert EUCLID_NUMBERS == [3, 7, 31, 211, 2311, 30031] and factor(30031) == {59: 1, 509: 1}
    assert all(is_prime(n) for n in EUCLID_NUMBERS[:5])
    assert all(math.gcd(fib(n), fib(n + 1)) == 1 for n in range(1, 60))
    assert all(abs(binet(n) - fib(n)) < 1e-30 for n in range(1, 60))
    for n in range(2, 40):                                     # 習題 1.3：2^n − 1 是質數 ⇒ n 是質數
        if is_prime(2 ** n - 1):
            assert is_prime(n)
    # ---- 三、無理數
    vals = [0.36787944, 0.20727665, 0.14553294, 0.1123835, 0.091612293]
    for k in range(1, 6):
        t = e_trap(k)
        assert t["s_int"].denominator == 1
        assert 0 < t["value"] < mpmath.mpf(1) / (2 * k) and t["bound"] == F(1, 2 * k) <= F(1, 2)
        assert abs(float(t["value"]) - vals[k - 1]) < 5e-8
        assert abs(t["value"] - mpmath.mpf(_e_trap_tail(k).numerator) / _e_trap_tail(k).denominator) < mpmath.mpf(10) ** -40
    ps = pell_seq(8)
    assert [str(r) for r in ps] == ["1", "3/2", "7/5", "17/12", "41/29", "99/70", "239/169", "577/408"]
    for r in ps:                                               # 習題 1.13：√2 在 r 與 g(r) 之間，g(r) 比較近
        g = pell_step(r)
        assert (r * r - 2) * (g * g - 2) < 0 and abs(g * g - 2) < abs(r * r - 2)
    for r in ps[1:]:                                           # 習題 1.16：|√2 − h/k| < 1/k²
        assert abs(float(r) - math.sqrt(2)) < 1 / r.denominator ** 2
    qh = q_hole(F(3, 2), 4)
    assert [str(r) for r in qh] == ["3/2", "17/12", "99/70", "577/408"]
    assert all(r * r > 2 for r in qh) and all(a > b for a, b in zip(qh, qh[1:]))
    for r in (F(3, 2), F(7, 4), F(10, 7), F(577, 408)):        # g(r)² − 2 = (r² − 2)/(2r+3)²、r − g(r) = 2(r² − 2)/(2r+3)
        g = (3 * r + 4) / (2 * r + 3)
        assert g * g - 2 == (r * r - 2) / (2 * r + 3) ** 2 and r - g == 2 * (r * r - 2) / (2 * r + 3)
    for b in range(1, 300):                                    # a² = 2b²：左邊 2 的次數偶、右邊奇
        assert v2(2 * b * b) % 2 == 1
    # ---- 四、上確界
    assert approx_witness(F(99, 100)) == 101 and 1 - F(1, 101) > F(99, 100) >= 1 - F(1, 100)
    best, argb, low = ex119a(8)
    assert best == EX119A_SUP and argb == (1, 1, 1) and low < F(1, 200)
    r1, r2 = ex119b()
    assert (r1, r2) == (F(1, 3), F(3)) and 3 * r1 ** 2 - 10 * r1 + 3 == 0 and 3 * F(1) - 10 + 3 < 0
    # ---- 五、阿基米德與小數
    assert archimedes_n(F(1, 1000), 7) == 7001 and 7000 * F(1, 1000) == 7
    assert all(archimedes_n(x, y) == next(n for n in range(1, 10 ** 6) if n * F(x) > y)
               for x in (F(1, 7), F(3, 2), F(1, 1000)) for y in (0, 1, 7, F(22, 7)))
    assert digits(("sqrt", 2), 8) == [1, 4, 1, 4, 2, 1, 3, 5, 6] == digits_greedy(("sqrt", 2), 8)
    assert digits(F(1, 8), 6) == [0, 1, 2, 5, 0, 0, 0] == digits_greedy(F(1, 8), 6)
    assert digits(F(1, 8), 6, rule="ceil") == [0, 1, 2, 4, 9, 9, 9]
    assert digits(F(1, 3), 8, base=2) == [0, 0, 1, 0, 1, 0, 1, 0, 1] == digits_greedy(F(1, 3), 8, base=2)
    assert digits(F(1, 3), 3, base=3) == [0, 1, 0, 0]
    for x in (F(22, 7), F(355, 113), F(1, 8), F(301, 900)):
        assert digits(x, 10) == digits_greedy(x, 10)
    nst = nested(("sqrt", 2), 4)
    assert all(lo * lo <= 2 < hi * hi for lo, hi in nst) and nst[4] == (F(14142, 10000), F(14143, 10000))
    assert repeating_to_fraction("33", "4") == F(301, 900) and digits(F(301, 900), 8) == [0, 3, 3, 4, 4, 4, 4, 4, 4]
    assert terminates(F(1, 8)) and terminates(F(7, 250)) and not terminates(F(1, 3)) and not terminates(F(1, 12))
    assert factorial_base(F(5, 3)) == [1, 1, 1] and 1 + F(1, 2) + F(1, 6) == F(5, 3)
    for x in (F(7, 3), F(11, 8), F(19, 6)):
        a = factorial_base(x)
        assert sum(F(c, factorial(k + 1)) for k, c in enumerate(a)) == x and all(c <= k for k, c in enumerate(a) if k)
    # ---- 六、不等式
    c = cs_parts((1, 2, 3), (4, 5, 6))
    assert (c["A"], c["B"], c["C"], c["B2"], c["AC"], c["gap"], c["lagrange"]) == (14, 32, 77, 1024, 1078, 54, 54)
    assert c["xmin"] == F(-16, 7) and c["ymin"] == F(27, 7)
    xm = c["xmin"]
    assert sum((a * xm + b) ** 2 for a, b in zip((1, 2, 3), (4, 5, 6))) == F(27, 7)
    ce = cs_parts((1, 2, 3), (2, 4, 6))
    assert ce["gap"] == 0 and ce["xmin"] == -2 and ce["ymin"] == 0
    mk = minkowski((1, 2, 3), (4, 5, 6))
    assert abs(mk[0] - math.sqrt(155)) < TOL and mk[0] < mk[1] and abs(mk[1] - (math.sqrt(14) + math.sqrt(77))) < TOL
    assert chebyshev((3, 2, 1), (3, 2, 1)) == (36, 42)
    assert abs(3 + (-5)) == 2 <= abs(3) + abs(-5) and abs(abs(3) - abs(-5)) == 2
    # ---- 七、複數
    assert I_PAIR * I_PAIR == Pair(-1, 0) and Pair(1, 2) * Pair(3, 4) == Pair(-5, 10)
    assert Pair(1, 2).abs2() * Pair(3, 4).abs2() == (Pair(1, 2) * Pair(3, 4)).abs2() == 125
    pz = Pair(F(2), F(3)) / Pair(F(3), F(-4))
    assert pz == Pair(F(-6, 25), F(17, 25)) and _close(pz.to_complex(), (2 + 3j) / (3 - 4j))
    assert Pair(F(3), F(4)) * Pair(F(3), F(4)).inv() == Pair(1, 0)
    assert _close((1 + 1j) ** 3, EX127["a"]) and _close((2 + 3j) / (3 - 4j), EX127["b"])
    assert _close(1j ** 5 + 1j ** 16, EX127["c"]) and _close(0.5 * (1 + 1j) * (1 + 1j ** -8), EX127["d"])
    for zz in EX128B:
        assert _close(zz, zz.conjugate() ** 2)
    assert _close(sum(1j ** k for k in range(101)), 1)
    for zz in _gauss_grid(3):
        if zz:
            assert abs(arg(zz) - arg_tan(zz)) < TOL and abs(arg(zz) - cmath.phase(zz)) < TOL and -PI < arg(zz) <= PI
    assert arg(-1) == PI and abs(arg_tan(complex(-1, -1)) + 3 * PI / 4) < TOL
    z1 = complex(-1, 1)
    assert abs(arg(z1) - 3 * PI / 4) < TOL and n12(z1, z1) == -1 and abs(arg(z1 * z1) + PI / 2) < TOL
    for a in _gauss_grid(2):
        for b in _gauss_grid(2):
            if a and b:
                assert abs(arg(a * b) - (arg(a) + arg(b) + 2 * PI * n12(a, b))) < 1e-9
                assert _close(Log(a * b), Log(a) + Log(b) + 2j * PI * n12(a, b), 1e-9)
    assert _close(Log(1j), 1j * PI / 2) and _close(Log(-1j), -1j * PI / 2) and _close(Log(-1), 1j * PI)
    assert _close(Log(1 + 1j), complex(math.log(math.sqrt(2)), PI / 4)) and _close(Log(5), math.log(5))
    assert _close(Log(-2j), complex(math.log(2), -PI / 2)) and _close(2 * Log(z1), complex(math.log(2), 3 * PI / 2))
    for zz in _gauss_grid(2):
        if zz:
            assert _close(Log(zz), cmath.log(zz)) and _close(cexp(Log(zz)), zz, 1e-9)
    assert _close(cexp(1j * PI / 2), 1j) and _close(cexp(1j * PI), -1)
    for n in range(-3, 4):
        assert _close(cexp(2j * PI * n), 1)
    cr = roots(-8, 3)
    assert _close(cr[0], complex(1, math.sqrt(3)), 1e-9) and _close(cr[1], -2, 1e-9) and _close(cr[2], complex(1, -math.sqrt(3)), 1e-9)
    for zz, n in ((-8, 3), (1, 6), (1j, 4), (3 - 4j, 5)):
        rs = roots(zz, n)
        assert all(_close(w ** n, zz, 1e-9) for w in rs)
        assert min(abs(a - b) for i, a in enumerate(rs) for b in rs[i + 1:]) > 1e-6
    assert _close(sum(roots(1, 7)), 0, 1e-9)                   # 習題 1.40
    assert abs(cpow(1j, 1j).real - math.exp(-PI / 2)) < TOL and abs(cpow(1j, 1j).imag) < TOL
    assert abs(cpow(-1, 1j).real - math.exp(-PI)) < TOL
    assert abs(math.exp(-PI / 2) - 0.20787957635076193) < TOL and abs(math.exp(-PI) - 0.043213918263772250) < TOL
    assert _close(cpow(1, 0.5), 1) and _close(cpow(-1, 0.5), 1j) and _close(cpow(-1, 0.5) ** 2, -1) and n12(-1, -1) == -1
    w = 0.5
    assert _close(cpow((-1) * (-1), w), cpow(-1, w) * cpow(-1, w) * cexp(2j * PI * w * n12(-1, -1)))   # 定理 1.57
    # 習題 1.44(ii)：θ = −π 時 cos θ + i sin θ 就是 −1，(−1)^{1/2} = e^{½ Log(−1)} = i，但 cos(−π/2) + i sin(−π/2) = −i
    assert _close(complex(math.cos(-PI), math.sin(-PI)), -1) and _close(cpow(-1, 0.5), 1j)
    assert _close(complex(math.cos(-PI / 2), math.sin(-PI / 2)), -1j)
    for zz in (1 + 1j, 2 - 0.5j, -1 + 3j, 1j, 0.3):
        assert _close(ccos(zz), ccos_xy(zz), 1e-9) and _close(ccos(zz), cmath.cos(zz), 1e-9)
        assert _close(csin(zz), csin_xy(zz), 1e-9) and _close(csin(zz), cmath.sin(zz), 1e-9)
    assert _close(ccos(1 + 1j), complex(0.8337300251311491, -0.9888977057628651), 1e-12)
    assert abs(ccos(1j).real - math.cosh(1)) < TOL and abs(math.cosh(5) - 74.20994852478785) < 1e-9
    a2, ai = acos_two(2), acos_two(1j)
    assert _close(a2[0], 1.3169578969248166j, 1e-9) and _close(a2[1], -1.3169578969248166j, 1e-9)
    assert _close(ai[0], complex(PI / 2, -0.881373587019543), 1e-9) and _close(ai[1], complex(-PI / 2, 0.881373587019543), 1e-9)
    assert all(_close(cmath.cos(s), w, 1e-9) for w, ss in ((2, a2), (1j, ai)) for s in ss)
    assert abs(math.acosh(2) - math.log(2 + math.sqrt(3))) < TOL and abs(math.asinh(1) - math.log(1 + math.sqrt(2))) < TOL
    for zz in _gauss_grid(2):                                  # 習題 1.41(a)：|z^i| = e^{−arg z} < e^π
        if zz:
            assert abs(cpow(zz, 1j)) < math.exp(PI) and abs(abs(cpow(zz, 1j)) - math.exp(-arg(zz))) < 1e-9
    ma, lx = pseudo_order("modarg"), pseudo_order("lex")
    assert [ma[k][0] for k in (6, 7, 8, 9)] == [True, False, True, True]
    assert [lx[k][0] for k in (6, 7, 8, 9)] == [True, True, False, True]
    assert _lt_modarg(1, -1) and _lt_modarg(0, 1 + 1) and not _lt_modarg(0, -1 + 1)      # 1 < −1，但 2 > 0
    assert _lt_lex(0, 1j) and _lt_lex(1j * 1j, 0)                                         # i > 0 但 i·i = −1 < 0
    # ---- 八、無窮遠點
    assert [v for _, v in EXT_TABLE].count(None) == 3 and [v for _, v in CSTAR_TABLE].count(None) == 3
    for zz in (1, 1j, 2, 0.5 - 0.25j, 3 + 4j):
        P = stereo(zz)
        assert abs(P[0] ** 2 + P[1] ** 2 + (P[2] - 0.5) ** 2 - 0.25) < TOL
        assert _close(stereo_inv(P), zz, 1e-9) and max(abs(a - b) for a, b in zip(P, _stereo_by_line(zz))) < TOL
        assert abs(P[2] - cap_height(abs(zz))) < TOL
    assert cap_height(F(1)) == F(1, 2) and cap_height(F(2)) == F(4, 5) and cap_height(F(10)) == F(100, 101)
    assert stereo(0) == (0.0, 0.0, 0.0)
    # ---- 九、工作坊
    cos3, sin3 = demoivre(3)
    assert cos3 == [(1, 3, 0), (-3, 1, 2)] and sin3 == [(3, 2, 1), (-1, 0, 3)]
    for th in (0.3, 1.1, 2.5):
        cc, ss = math.cos(th), math.sin(th)
        assert abs(math.sin(3 * th) - (3 * cc * cc * ss - ss ** 3)) < TOL
        assert abs(math.cos(3 * th) - (cc ** 3 - 3 * cc * ss * ss)) < TOL
        for n in range(1, 8):
            ct, st = demoivre(n)
            assert abs(math.cos(n * th) - sum(c * cc ** p * ss ** q for c, p, q in ct)) < 1e-9
            assert abs(math.sin(n * th) - sum(c * cc ** p * ss ** q for c, p, q in st)) < 1e-9
    for th in (0.4 + 0.7j, -1.2 + 2j, 3j):                  # 習題 1.45 的追問：θ 是複數時也成立
        cc, ss = ccos(th), csin(th)
        assert _close(csin(3 * th), 3 * cc * cc * ss - ss ** 3, 1e-9) and _close(ccos(3 * th), cc ** 3 - 3 * cc * ss * ss, 1e-9)
    assert cap_height(F(3, 2)) == F(9, 13)
    assert P_coeffs(3) == [7, -35, 21, -1]
    for m in (1, 2, 3, 5, 10):
        co = P_coeffs(m)
        for r in P_roots(m):
            assert abs(sum(c * r ** (m - j) for j, c in enumerate(co))) < 1e-6 * max(1, r ** m) * comb(2 * m + 1, m)
        s2, f2, s4, f4 = cot_sums(m)
        assert abs(s2 - mpmath.mpf(f2.numerator) / f2.denominator) < mpmath.mpf(10) ** -30
        assert abs(s4 - mpmath.mpf(f4.numerator) / f4.denominator) < mpmath.mpf(10) ** -25
        assert F(-co[1], co[0]) == f2                          # Vieta：根的和 = 35/7 = 5（m = 3）
    pr = P_roots(3)
    assert abs(pr[0] - 4.3119411) < 1e-6 and abs(pr[1] - 0.63596381) < 1e-7 and abs(pr[2] - 0.052095084) < 1e-8
    assert cot_sums(3)[1] == 5 and cot_sums(3)[3] == 19
    for m, (lo, act, hi) in ((3, (1.007102, 1.361111, 1.611364)), (100, (1.620464, 1.634984, 1.644893))):
        b = basel_bounds(m)
        assert b[0] < b[1] < b[2] < mpmath.pi ** 2 / 6 + 1e-9 and all(abs(float(u) - v) < 2e-6 for u, v in zip(b, (lo, act, hi)))
    for m in (1, 3, 10, 100, 1000):                            # 封閉式：下界 = π²/6·(4m²−2m)/(2m+1)²、上界 = π²/6·(4m²+4m)/(2m+1)²
        lo, act, hi = basel_bounds(m)
        z6 = mpmath.pi ** 2 / 6
        assert lo < act < hi < z6
        assert abs(lo - z6 * (4 * m * m - 2 * m) / (2 * m + 1) ** 2) < mpmath.mpf(10) ** -40
        assert abs(hi - z6 * (4 * m * m + 4 * m) / (2 * m + 1) ** 2) < mpmath.mpf(10) ** -40
    for n in range(2, 12):
        p, f = sine_product(n)
        assert abs(p - mpmath.mpf(f.numerator) / f.denominator) < mpmath.mpf(10) ** -40
    assert sine_product(6)[1] == F(3, 16)
    # ---- 十、書前
    assert len(CHAPTERS) == 16 and len(DEPS) == 18
    assert prerequisites(5) == [1, 2, 3, 4] and prerequisites(1) == []
    assert prerequisites(15) == [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14]
    lc = longest_chains()
    assert sorted(lc) == [[1, 2, 3, 4, 5, 6, 7, 9, 10, 11], [1, 2, 3, 4, 5, 6, 7, 9, 10, 15]]
    assert sorted(COURSES["微分學"] + COURSES["積分論"] + [16]) == list(range(1, 17))
    for code in ["A001"] + [f"A1{k:02d}" for k in range(1, 13)]:
        card_values(code)
    # ---- 十二、Sage
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "real_complex_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    fx = {int(k): {int(p): e for p, e in v} for k, v in S["factor"].items()}
    for n, f in fx.items():
        assert factor(n) == f, n
    d, s, t = S["xgcd_84_30"]
    assert d == 6 and 84 * s + 30 * t == 6
    assert S["fib_gcd_all_one"] and S["fib"] == [fib(n) for n in range(1, len(S["fib"]) + 1)]
    assert S["convergents_sqrt2"] == [str(r) for r in pell_seq(len(S["convergents_sqrt2"]))]
    for k, v in S["e_trap"].items():
        assert abs(e_trap(int(k))["value"] - mpmath.mpf(v)) < mpmath.mpf(10) ** -45
    assert S["sqrt2_digits"] == digits(("sqrt", 2), len(S["sqrt2_digits"]) - 1)
    assert S["third_base2"] == digits(F(1, 3), len(S["third_base2"]) - 1, base=2)
    assert S["gf5_inv2"] == 3
    assert [F(x) for x in S["ex119b"]] == list(ex119b())
    assert S["lagrange_identity_n3"] and S["lagrange_identity_n4"]
    for key, val in (("log_1pi", Log(1 + 1j)), ("log_m2i", Log(-2j)), ("i_pow_i", cpow(1j, 1j)),
                     ("m1_pow_i", cpow(-1, 1j)), ("cos_1pi", ccos(1 + 1j))):
        assert _close(complex(*S[key]), val, 1e-12), key
    assert S["i_pow_i_exact"] and S["m1_pow_i_exact"]
    cr = sorted((complex(*v) for v in S["cube_roots_m8"]), key=lambda z: (-z.imag, z.real))
    mine = sorted(roots(-8, 3), key=lambda z: (-z.imag, z.real))
    assert all(_close(a, b, 1e-12) for a, b in zip(cr, mine))
    assert abs(S["acosh2"] - math.acosh(2)) < TOL and abs(S["asinh1"] - math.asinh(1)) < TOL
    assert S["sin3_identity"] and S["cos3_identity"]
    assert S["P3"] == P_coeffs(3) and S["P3_roots_are_cot2"]
    assert S["cot_sum2_m3"] == 5 and S["cot_sum4_m3"] == 19
    assert S["sine_product_6"] == "3/16"
    sol = [complex(*v) for v in S["ex128b"]]
    assert len(sol) == 4 and all(min(abs(s - e) for e in EX128B) < 1e-12 for s in sol)
    assert S["ex127b"] == ["-6/25", "17/25"]
    assert S["longest_path_len"] == 10
    assert S["prereq_15"] == prerequisites(15) and S["prereq_5"] == prerequisites(5)
    return True


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_numbers：記分板、整數、無理數、上確界、小數、不等式、複數、無窮遠點、工作坊、書前全部驗證通過"
          + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_numbers_sage.json）"))
