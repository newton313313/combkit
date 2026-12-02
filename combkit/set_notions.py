"""
set_notions.py（由 apostol_ma 的 codes\\utils\\ma_sets.py 同步）—— Apostol《Mathematical Analysis》第 2 章 Some Basic Notions of Set Theory 的數學（場景記作 MS：from combkit import set_notions as MS）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。純 Python：fractions、itertools、math、cmath、mpmath、numpy；
check() 的第二法另用 sympy。每個數字兩種獨立算法；最後讀 sage_check\\ma_sets_sage.json 和 SageMath 10.9 的結果比對。）

一、有序對（§2.3，A201）
    EVENS10 = [2, 4, 6, 8]、SUB4 = [4, 8]（§2.2）
    hf_universe(k)：V_k（V_0 = {∅}，V_{k+1} = V_k 的所有子集合；大小 1、2、4、16），元素是 frozenset
    PAIR_DEFS[key]（函數 (a, b) → frozenset）、PAIR_TEX[key]：key = "kur"（{{a},{a,b}}）、"wiener"（{{{a},∅},{{b}}}）、
        "a_b1"（{a,{b}}）、"sing"（{{a},{b}}）、"plain"（{a,b}）
    pair_distinct(key, k)：V_k × V_k 的 N² 對裡有幾個不同的像；PAIR_TABLE[key] = (V_2 的數, V_3 的數) = kur (16, 256)、wiener (16, 256)、
        a_b1 (15, 250)、sing (10, 136)、plain (10, 136)
    kur_parts(a, b)：定義 2.1 的兩包 [[a], [a, b]]（a == b 時只剩 [[a]]），給 SD.set_box 用
    cart(A, B)：笛卡兒積（list of tuples，照 A、B 的順序）
二、關係與函數（§2.5–2.6，A202）
    FIG21：圖 2.1 的四個關係，list of dict(key, tex, is_func, dom_tex, rng_tex, conv_tex)；key = "hyper"、"circle"、"disk"、"half"
    vline_hits(key, x)：直線 x = 常數碰到幾點（float("inf") 表示無窮多）
    SMALL_F = [(1, 2), (2, 4), (3, 2)]；is_function(pairs)、dom(pairs)、rng(pairs)、converse(pairs)
    REL22[key]：習題 2.2 的六個關係的 TeX（key = "a".."f"）；REL22_TABLE[key] = (自反, 對稱, 遞移)；REL22_NOTE[key]：一行理由
    sector_image(alpha) = 2α（圖 2.2）；WRAP = (0.6, -0.8)：z = e^{0.6πi} 的 arg z² = −0.8π（以 π 為單位）
三、反函數與合成（§2.7–2.8，A203）
    cubic_converse(y=0)：x³ − 3x = y 的三個實根（圖 2.3(a) 的逆關係在 x = 0 的值，(−√3, 0, √3)）
    EX23[key]：習題 2.3 a–e；"a" = dict(F, G, GF, FG（係數由低到高）)、"b"、"c"（逐點函數 GF、FG）、"d"、"e"（F 的係數）
    ex23(key, x)：G∘F 在 x 的值（a、b、c）
    ASSOC：F = x+1、G = 2x、H = x²，dict(value_at_1=16, coeffs=(4, 8, 4))
四、集合代數（§2.14，A204）
    SMALL_A = {1, 2, 3}、SMALL_B = {2, 3, 4, 5}
    VENN_REGIONS：8 個 (a, b, c) ∈ {0,1}³；EX25[key] = (左邊 TeX, 右邊 TeX, 左邊函數, 右邊函數)，key = "a1"、"a2"、"b".."f"；"g" 另見 ex25g_ok()
    ex25_regions(key, side=0)：該式（左或右邊）成立的塊（排序過的 list）；"b" 有 3 塊、"d" 有 4 塊
    DEMORGAN_INF：B = [0,1]、A_k = [1/k, 1] 的兩條式子（區間字串）
    img_sq(a, b)、pre_sq(c, d)：x² 的像與逆像（區間 (lo, hi)；pre_sq 回傳區間或 None）
    ex223()：dict(t=2, factor="(t-2)(t-a-b)", example=…)（習題 2.23）
五、數列、有限與無窮（§2.9–2.11，A205）
    subseq(n)：s_n = 1/n、k(n) = 2^n 的子數列前 n 項（Fraction）
    injections(n, m)：{1..n} → {1..m} 的一對一函數個數（窮舉）
    Z_list(n)、Z_index(z)：ℤ 的排法 0, 1, −1, 2, −2, …；powers2(n)、squares(n)、hilbert(n)
六、可數（§2.12，A206）
    thm216_k(n)：定理 2.16 的 k(1..n)（S = ℤ⁺、A = 質數，照書上的規則一步一步找）；is_prime(n)
    f23(m, n) = 2^m 3^n、f23_inv(v)、f23_range(N)（≤ N 的號碼，由小到大）
    snake(m, n) = (m+n−1)(m+n−2)/2 + m、snake_inv(k)
七、可數個可數集（§2.15，A207）
    MULT235：1–30 的 2、3、5 倍數化成互斥（A、B、聯集 22、排容的七項、剩下的 8 個）；disjointify(sets)
    qplus_list(n)：ℚ⁺ 的蛇形清單（跳過沒約分的；Fraction）；qplus_index(p, q)（用 φ 的封閉式）；phi(n)
    EX221：習題 2.21 的兩個區間與它們的「最小號有理數」
    alg_heights(hmax)：list of dict(h, n_polys, new_roots（float，由小到大）)；ALG_NEW_TEX[h]：新根的 TeX（和 new_roots 同順序）
八、不可數（§2.13，A208）
    DIAG_NAMES（TeX）、diag_rows(n=8)：清單的前 n 位小數（字串）；diag_y(rows)：v_n 的規則（u_nn = 1 → 2，否則 1）
    FLIP_NAMES、flip01_rows()：6 列 0-1 數列（ℤ⁺ 的子集合的指示列，長 8）；flip01_diag()：翻轉的對角線
    CANTOR_F、cantor_D()：Cantor 定理的有限例子（D = {1}）
    ex217(a)：h(a) − g_a(a)（g_a(x) = ax、h(x) = 1 + x²；永遠是 1）
九、主線
    DEF_LADDER：list of (key, 名稱, 定義（給 mixed 的 parts tuple）)；LADDER_STAGES[scene]：該幕加的格子
    COUNT_BOARD：list of (key, 名稱 parts, 狀態 "fin"/"cnt"/"unc", 排法 parts)；COUNT_STAGES[scene]：該幕填的列
十、card_values(code)：每幕畫面上的數字；check()：全部驗證（回傳 True 表示也和 Sage 對照過）
"""
import cmath
import json
import math
from fractions import Fraction as Fr
from itertools import combinations, permutations, product
from pathlib import Path

import mpmath
import numpy as np

SAGE_DIR = Path(__file__).resolve().parent / "data"
TOL = 1e-9

# =============================================================================
# 一、有序對
# =============================================================================
EVENS10 = [n for n in range(1, 10) if n % 2 == 0]
SUB4 = [n for n in EVENS10 if n % 4 == 0]
E = frozenset()


def _powerset(xs):
    out = []
    for r in range(len(xs) + 1):
        out.extend(frozenset(c) for c in combinations(xs, r))
    return out


def hf_universe(k):
    U = [E]
    for _ in range(k):
        U = _powerset(U)
    return U


def _fs(*xs):
    return frozenset(xs)


PAIR_DEFS = {
    "kur": lambda a, b: _fs(_fs(a), _fs(a, b)),
    "wiener": lambda a, b: _fs(_fs(_fs(a), E), _fs(_fs(b))),
    "a_b1": lambda a, b: _fs(a, _fs(b)),
    "sing": lambda a, b: _fs(_fs(a), _fs(b)),
    "plain": lambda a, b: _fs(a, b),
}
PAIR_TEX = {
    "kur": r"\{\{a\},\{a,b\}\}",
    "wiener": r"\{\{\{a\},\emptyset\},\{\{b\}\}\}",
    "a_b1": r"\{a,\{b\}\}",
    "sing": r"\{\{a\},\{b\}\}",
    "plain": r"\{a,b\}",
}


def pair_distinct(key, k):
    U = hf_universe(k)
    d = PAIR_DEFS[key]
    return len({d(a, b) for a, b in product(U, U)})


PAIR_TABLE = {key: (pair_distinct(key, 2), pair_distinct(key, 3)) for key in PAIR_DEFS}


def kur_parts(a, b):
    return [[a]] if a == b else [[a], [a, b]]


def cart(A, B):
    return [(a, b) for a in A for b in B]


# =============================================================================
# 二、關係與函數
# =============================================================================
FIG21 = [
    dict(key="hyper", tex=r"xy=1", is_func=True, dom_tex=r"\mathbf{R}-\{0\}", rng_tex=r"\mathbf{R}-\{0\}", conv_tex=r"xy=1"),
    dict(key="circle", tex=r"x^2+y^2=1", is_func=False, dom_tex=r"[-1,1]", rng_tex=r"[-1,1]", conv_tex=r"x^2+y^2=1"),
    dict(key="disk", tex=r"x^2+y^2\le 1", is_func=False, dom_tex=r"[-1,1]", rng_tex=r"[-1,1]", conv_tex=r"x^2+y^2\le 1"),
    dict(key="half", tex=r"x<y", is_func=False, dom_tex=r"\mathbf{R}", rng_tex=r"\mathbf{R}", conv_tex=r"y<x"),
]
INF = float("inf")


def vline_hits(key, x):
    if key == "hyper":
        return 0 if x == 0 else 1
    if key == "circle":
        return 2 if abs(x) < 1 else (1 if abs(x) == 1 else 0)
    if key == "disk":
        return INF if abs(x) < 1 else (1 if abs(x) == 1 else 0)
    if key == "half":
        return INF
    raise KeyError(key)


SMALL_F = [(1, 2), (2, 4), (3, 2)]


def dom(pairs):
    return sorted({x for x, _ in pairs})


def rng(pairs):
    return sorted({y for _, y in pairs})


def is_function(pairs):
    seen = {}
    for x, y in pairs:
        if x in seen and seen[x] != y:
            return False
        seen[x] = y
    return True


def converse(pairs):
    return [(b, a) for a, b in pairs]


REL22 = {"a": r"x\le y", "b": r"x<y", "c": r"x<|y|", "d": r"x^2+y^2=1", "e": r"x^2+y^2<0", "f": r"x^2+x=y^2+y"}
REL22_PRED = {
    "a": lambda x, y: x <= y, "b": lambda x, y: x < y, "c": lambda x, y: x < abs(y),
    "d": lambda x, y: x * x + y * y == 1, "e": lambda x, y: x * x + y * y < 0, "f": lambda x, y: x * x + x == y * y + y,
}
REL22_TABLE = {"a": (True, False, True), "b": (False, False, True), "c": (False, False, False),
               "d": (False, True, False), "e": (True, True, True), "f": (True, True, True)}
REL22_NOTE = {
    "a": "1 ≤ 2 但 2 ≰ 1",
    "b": "a < a 不成立；1 < 2 但 2 ≮ 1",
    "c": "0 < |0| 不成立；(0,1) 在、(1,0) 不在；(1,−2)、(−2,0) 在，(1,0) 不在",
    "d": "(0,0) 不在；(1,0)、(0,1) 在，(1,1) 不在",
    "e": "一個點都沒有，三條都空虛地成立",
    "f": "x²+x−y²−y = (x−y)(x+y+1)，等價類 {x, −1−x}",
}


def _rel_props_grid(key):
    """第二法：在有理格點 {-3, -5/2, …, 3} 上找反例（定義域取格點上出現的第一成員）。"""
    g = [Fr(i, 2) for i in range(-6, 7)]
    R = REL22_PRED[key]
    S = [(x, y) for x in g for y in g if R(x, y)]
    D = {x for x, _ in S}
    refl = all(R(a, a) for a in D)
    sym = all(R(y, x) for x, y in S)
    trans = all(R(a, c) for a, b in S for b2, c in S if b == b2)
    return (refl, sym, trans)


def sector_image(alpha):
    return 2 * alpha


WRAP = (0.6, -0.8)

# =============================================================================
# 三、反函數與合成
# =============================================================================


def cubic_converse(y=0.0):
    r = np.roots([1, 0, -3, -y])
    return tuple(sorted(float(z.real) for z in r if abs(z.imag) < 1e-9))


def _polyval(c, x):
    return sum(ci * x ** i for i, ci in enumerate(c))


def _polycompose(g, f):
    """g(f(x)) 的係數（由低到高）。"""
    out = [0]
    power = [1]
    for gi in g:
        out = [a + gi * b for a, b in _zip_pad(out, power)]
        power = _polymul(power, f)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def _zip_pad(a, b):
    n = max(len(a), len(b))
    return zip(list(a) + [0] * (n - len(a)), list(b) + [0] * (n - len(b)))


def _polymul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _F3c(t):
    return 2 * t if 0 <= t <= 1 else 1


def _G3c(t):
    return t * t if 0 <= t <= 1 else 0


EX23 = {
    "a": dict(F=[1, -1], G=[0, 2, 1], GF=[3, -4, 1], FG=[1, -2, -1]),
    "b": dict(GF=lambda x: 1 if x >= -5 else -1),
    "c": dict(GF=lambda x: 4 * x * x if 0 <= x <= 0.5 else (0 if 0.5 < x <= 1 else 1),
              FG=lambda x: 2 * x * x if 0 <= x <= 1 else 0),
    "d": dict(F=[-1, 1]),
    "e": dict(F=[[-2, 1], [1, -1]]),
}


def ex23(key, x):
    if key == "a":
        return _polyval(EX23["a"]["GF"], x)
    return EX23[key]["GF"](x)


ASSOC = dict(value_at_1=16, coeffs=(4, 8, 4))

# =============================================================================
# 四、集合代數
# =============================================================================
SMALL_A = {1, 2, 3}
SMALL_B = {2, 3, 4, 5}
VENN_REGIONS = list(product((0, 1), repeat=3))
EX25 = {
    "a1": (r"A\cup(B\cup C)", r"(A\cup B)\cup C", lambda a, b, c: a or (b or c), lambda a, b, c: (a or b) or c),
    "a2": (r"A\cap(B\cap C)", r"(A\cap B)\cap C", lambda a, b, c: a and (b and c), lambda a, b, c: (a and b) and c),
    "b": (r"A\cap(B\cup C)", r"(A\cap B)\cup(A\cap C)", lambda a, b, c: a and (b or c), lambda a, b, c: (a and b) or (a and c)),
    "c": (r"(A\cup B)\cap(A\cup C)", r"A\cup(B\cap C)", lambda a, b, c: (a or b) and (a or c), lambda a, b, c: a or (b and c)),
    "d": (r"(A\cup B)\cap(B\cup C)\cap(C\cup A)", r"(A\cap B)\cup(A\cap C)\cup(B\cap C)",
          lambda a, b, c: (a or b) and (b or c) and (c or a), lambda a, b, c: (a and b) or (a and c) or (b and c)),
    "e": (r"A\cap(B-C)", r"(A\cap B)-(A\cap C)", lambda a, b, c: a and (b and not c),
          lambda a, b, c: (a and b) and not (a and c)),
    "f": (r"(A-C)\cap(B-C)", r"(A\cap B)-C", lambda a, b, c: (a and not c) and (b and not c), lambda a, b, c: (a and b) and not c),
}


def ex25_regions(key, side=0):
    fn = EX25[key][2 + side]
    return sorted(r for r in VENN_REGIONS if fn(*map(bool, r)))


def ex25g_ok():
    """習題 2.5(g)：(A−B)∪B = A ⇔ B ⊆ A。在所有 {0,1,2} 的子集合上窮舉。"""
    U = _powerset([0, 1, 2])
    return all((((set(A) - set(B)) | set(B)) == set(A)) == (set(B) <= set(A)) for A in U for B in U)


DEMORGAN_INF = dict(union=r"(0,1]", B_minus_union=r"\{0\}", inter_of_diffs=r"\{0\}",
                    inter=r"\{1\}", B_minus_inter=r"[0,1)", union_of_diffs=r"[0,1)")


def _in_union_Ak(x, K):
    return any(Fr(1, k) <= x <= 1 for k in range(1, K + 1))


def img_sq(a, b):
    if a <= 0 <= b:
        return (0, max(a * a, b * b))
    if a > 0:
        return (a * a, b * b)
    return (b * b, a * a)


def pre_sq(c, d):
    if d < 0:
        return None
    lo = max(c, 0)
    if lo > 0:
        raise ValueError("兩段的逆像不在本章的例子裡")
    r = math.isqrt(d) if isinstance(d, int) and math.isqrt(d) ** 2 == d else math.sqrt(d)
    return (-r, r)


def ex223():
    T = {1, 2, 3, 4}
    f = lambda S: Fr(len(S), 2)  # noqa: E731
    A, B = {1, 2}, {1}
    Ac, Bc = T - A, T - B
    ex = dict(T=sorted(T), A=sorted(A), B=sorted(B), fA=f(A), fB=f(B), fT=f(T), fAuB=f(A | B), fAnB=f(A & B),
              rhs_union=f(Ac) + f(Bc) - f(Ac) * f(Bc))
    return dict(t=2, factor="(t-2)(t-a-b)", example=ex)


# =============================================================================
# 五、數列、有限與無窮
# =============================================================================


def subseq(n):
    s = lambda m: Fr(1, m)  # noqa: E731
    k = lambda m: 2 ** m  # noqa: E731
    return [s(k(m)) for m in range(1, n + 1)]


def injections(n, m):
    return sum(1 for _ in permutations(range(m), n))


def Z_list(n):
    return [k // 2 if k % 2 == 0 else -(k - 1) // 2 for k in range(1, n + 1)]


def Z_index(z):
    return 2 * z if z > 0 else 1 - 2 * z


def powers2(n):
    return [2 ** k for k in range(1, n + 1)]


def squares(n):
    return [k * k for k in range(1, n + 1)]


def hilbert(n):
    return [k + 1 for k in range(1, n + 1)]


# =============================================================================
# 六、可數
# =============================================================================


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, math.isqrt(n) + 1))


def thm216_k(n, in_A=is_prime):
    ks, prev = [], 0
    for _ in range(n):
        m = prev + 1
        while not in_A(m):
            m += 1
        ks.append(m)
        prev = m
    return ks


def f23(m, n):
    return 2 ** m * 3 ** n


def f23_inv(v):
    m = n = 0
    while v % 2 == 0:
        v //= 2
        m += 1
    while v % 3 == 0:
        v //= 3
        n += 1
    if v != 1 or m == 0 or n == 0:
        return None
    return (m, n)


def f23_range(N):
    out = []
    m = 1
    while 2 ** m * 3 <= N:
        n = 1
        while f23(m, n) <= N:
            out.append(f23(m, n))
            n += 1
        m += 1
    return sorted(out)


def snake(m, n):
    return (m + n - 1) * (m + n - 2) // 2 + m


def snake_inv(k):
    d = 2
    while (d - 1) * d // 2 < k:
        d += 1
    m = k - (d - 1) * (d - 2) // 2
    return (m, d - m)


# =============================================================================
# 七、可數個可數集
# =============================================================================


def disjointify(sets):
    out, seen = [], set()
    for s in sets:
        out.append(set(s) - seen)
        seen |= set(s)
    return out


def _mult235():
    A = [set(range(p, 31, p)) for p in (2, 3, 5)]
    B = disjointify(A)
    a2, a3, a5 = A
    ie = (len(a2), len(a3), len(a5), len(a2 & a3), len(a2 & a5), len(a3 & a5), len(a2 & a3 & a5))
    union = set().union(*A)
    return dict(A=[sorted(s) for s in A], B=[sorted(s) for s in B], union=len(union), ie=ie,
                left=sorted(set(range(1, 31)) - union))


MULT235 = _mult235()


def phi(n):
    return sum(1 for k in range(1, n + 1) if math.gcd(k, n) == 1)


def qplus_list(n):
    out, d = [], 2
    while len(out) < n:
        for m in range(1, d):
            if math.gcd(m, d - m) == 1:
                out.append(Fr(m, d - m))
        d += 1
    return out[:n]


def qplus_index(p, q):
    g = math.gcd(p, q)
    p, q = p // g, q // g
    d = p + q
    return sum(phi(j) for j in range(2, d)) + sum(1 for m in range(1, p + 1) if math.gcd(m, d) == 1)


EX221 = dict(intervals=[(Fr(9, 10), Fr(11, 10)), (Fr(0), Fr(5))], first_index=[1, 1], x1=Fr(1))


def _first_index(lo, hi, N=200):
    for i, x in enumerate(qplus_list(N), start=1):
        if lo < x < hi:
            return i
    return None


def _polys_of_height(h):
    out = []
    for n in range(1, h):
        rest = h - n
        for c in product(range(-rest, rest + 1), repeat=n + 1):
            if c[-1] != 0 and sum(abs(x) for x in c) == rest:
                out.append(c)
    return out


def _real_roots_np(c):
    coeffs = list(c[::-1])  # 由高到低
    r = np.roots(coeffs) if len(coeffs) > 1 else []
    out = [float(z.real) for z in r if abs(z.imag) < 1e-7]
    if c[0] == 0:
        out.append(0.0)
    return out


def alg_heights(hmax=5):
    seen, table = [], []
    for h in range(1, hmax + 1):
        P = _polys_of_height(h)
        new = []
        for c in P:
            for r in _real_roots_np(c):
                if not any(abs(r - s) < 1e-6 for s in seen):
                    seen.append(r)
                    new.append(r)
        table.append(dict(h=h, n_polys=len(P), new_roots=sorted(new)))
    return table


_S2, _S5 = math.sqrt(2), math.sqrt(5)
ALG_NEW = {2: [0.0], 3: [-1.0, 1.0], 4: [-2.0, -0.5, 0.5, 2.0],
           5: sorted([-3.0, 3.0, -1 / 3, 1 / 3, -_S2, _S2, -_S2 / 2, _S2 / 2,
                      (1 + _S5) / 2, (1 - _S5) / 2, (-1 + _S5) / 2, (-1 - _S5) / 2])}
_ALG_TEX5 = {-3.0: "-3", 3.0: "3", -1 / 3: r"-\tfrac13", 1 / 3: r"\tfrac13", -_S2: r"-\sqrt2", _S2: r"\sqrt2",
             -_S2 / 2: r"-\tfrac{\sqrt2}2", _S2 / 2: r"\tfrac{\sqrt2}2", (1 + _S5) / 2: r"\tfrac{1+\sqrt5}2",
             (1 - _S5) / 2: r"\tfrac{1-\sqrt5}2", (-1 + _S5) / 2: r"\tfrac{-1+\sqrt5}2", (-1 - _S5) / 2: r"\tfrac{-1-\sqrt5}2"}
ALG_NEW_TEX = {2: ["0"], 3: ["-1", "1"], 4: ["-2", r"-\tfrac12", r"\tfrac12", "2"], 5: [_ALG_TEX5[v] for v in ALG_NEW[5]]}
ALG_NPOLYS = [0, 2, 8, 22, 56]

# =============================================================================
# 八、不可數
# =============================================================================
DIAG_NAMES = [r"\pi-3", r"\sqrt2-1", r"e-2", r"\tfrac12", r"\tfrac13", r"\varphi-1", r"\tfrac18", r"\sqrt3-1"]


def _diag_values():
    mpmath.mp.dps = 40
    return [mpmath.pi - 3, mpmath.sqrt(2) - 1, mpmath.e - 2, mpmath.mpf(1) / 2, mpmath.mpf(1) / 3,
            (mpmath.sqrt(5) - 1) / 2, mpmath.mpf(1) / 8, mpmath.sqrt(3) - 1]


def diag_rows(n=8):
    out = []
    for v in _diag_values():
        k = int(mpmath.floor(v * mpmath.mpf(10) ** n))
        out.append(str(k).rjust(n, "0"))
    return out


def _diag_rows_exact(n=8):
    """第二法：有理數用 Fraction，根號用 isqrt，π、e 用已知的位數。"""
    P = 10 ** n
    rows = ["14159265"[:n], None, "71828182"[:n], None, None, None, None, None]
    rows[1] = str(math.isqrt(2 * P * P) - P).rjust(n, "0")
    rows[3] = str(P // 2).rjust(n, "0")
    rows[4] = str(P // 3).rjust(n, "0")
    rows[5] = str((math.isqrt(5 * P * P) - P) // 2).rjust(n, "0")
    rows[6] = str(P // 8).rjust(n, "0")
    rows[7] = str(math.isqrt(3 * P * P) - P).rjust(n, "0")
    return rows


def diag_y(rows):
    return "".join("2" if r[i] == "1" else "1" for i, r in enumerate(rows))


FLIP_NAMES = ["偶數", "全部", "空集合", "2 的冪", "質數", "平方數"]


def flip01_rows(n=8):
    preds = [lambda k: k % 2 == 0, lambda k: True, lambda k: False, lambda k: k > 1 and (k & (k - 1)) == 0,
             is_prime, lambda k: math.isqrt(k) ** 2 == k]
    return ["".join("1" if p(k) else "0" for k in range(1, n + 1)) for p in preds]


def flip01_diag():
    rows = flip01_rows()
    return "".join("0" if r[i] == "1" else "1" for i, r in enumerate(rows))


CANTOR_F = {1: {2, 3}, 2: {2}, 3: {1, 3}}


def cantor_D():
    return {x for x, fx in CANTOR_F.items() if x not in fx}


def ex217(a):
    g = lambda x: a * x  # noqa: E731
    h = lambda x: 1 + x * x  # noqa: E731
    return h(a) - g(a)


# =============================================================================
# 九、主線
# =============================================================================
DEF_LADDER = [
    ("set", "集合", ("一堆東西看成一個",)),
    ("pair", "有序對", (r"$(a,b)=\{\{a\},\{a,b\}\}$",)),
    ("product", "笛卡兒積", (r"$A\times B=\{(a,b):a\in A,\ b\in B\}$",)),
    ("relation", "關係", ("有序對的任何集合",)),
    ("function", "函數", ("第一個成員不重複的關係",)),
    ("inverse", "反函數", ("逆關係 ", r"$\{(b,a)\}$", " 也是函數")),
    ("compose", "合成", (r"$(G\circ F)(x)=G[F(x)]$",)),
    ("ops", "集合的運算", (r"$A\cup B,\ A\cap B,\ B-A$",)),
    ("sequence", "數列", ("定義域是 ", r"$\{1,\ldots,n\}$", " 或 ", r"$\mathbf{Z}^+$", " 的函數")),
    ("similar", "一一對應", (r"$A\sim B$", "：一對一、映成的函數")),
]
LADDER_STAGES = {"A201": ["set", "pair", "product"], "A202": ["relation", "function"], "A203": ["inverse", "compose"],
                 "A204": ["ops"], "A205": ["sequence", "similar"]}

COUNT_BOARD = [
    ("fin", (r"$\{1,\ldots,n\}$",), "fin", ("有 ", "$n$", " 個",)),
    ("zplus", (r"$\mathbf{Z}^+$",), "cnt", (r"$n\mapsto n$",)),
    ("pow2", ("2 的冪、平方數",), "cnt", (r"$n\mapsto 2^n$", "、", r"$n\mapsto n^2$")),
    ("z", (r"$\mathbf{Z}$",), "cnt", (r"$0,1,-1,2,-2,\ldots$",)),
    ("primes", ("質數",), "cnt", ("定理 2.16 的 ", "$k(n)$")),
    ("pairs", (r"$\mathbf{Z}^+\times\mathbf{Z}^+$",), "cnt", ("蛇形編號、", "$2^m3^n$")),
    ("q", (r"$\mathbf{Q}$",), "cnt", ("蛇形，跳過沒約分的",)),
    ("intervals", ("有理端點的區間",), "cnt", ("一對有理數",)),
    ("alg", ("代數數",), "cnt", ("按高度分批",)),
    ("reals", (r"$\mathbf{R}$", "、", r"$(0,1)$"), "unc", ("對角線論證",)),
    ("bits", ("0-1 數列",), "unc", ("翻轉對角線",)),
    ("trans", ("超越數",), "unc", (r"$\mathbf{R}$", " 減掉可數個",)),
    ("funcs", (r"$\mathbf{R}$", " 上的實函數"), "unc", ("比 ", r"$\mathbf{R}$", " 還多")),
]
COUNT_STAGES = {"A205": ["fin", "zplus", "pow2", "z"], "A206": ["primes", "pairs"], "A207": ["q", "intervals", "alg"],
                "A208": ["reals", "bits", "trans", "funcs"]}


# =============================================================================
# 十、每幕的數字與檢查
# =============================================================================


def card_values(code):
    if code == "A201":
        return dict(evens=EVENS10, sub4=SUB4, pair_table=PAIR_TABLE, kur34=kur_parts(3, 4), kur43=kur_parts(4, 3),
                    kuraa=kur_parts("a", "a"), cart_len=len(cart([1, 2], ["a", "b", "c"])))
    if code == "A202":
        return dict(small_f=SMALL_F, dom=dom(SMALL_F), rng=rng(SMALL_F), with15=is_function(SMALL_F + [(1, 5)]),
                    fig21=FIG21, wrap=WRAP, table=REL22_TABLE)
    if code == "A203":
        return dict(cubic=cubic_converse(), ex23a=EX23["a"], ex23a_at0=(ex23("a", 0), _polyval(EX23["a"]["FG"], 0)),
                    ex23e=EX23["e"]["F"], assoc=ASSOC)
    if code == "A204":
        return dict(union=sorted(SMALL_A | SMALL_B), inter=sorted(SMALL_A & SMALL_B), diff=sorted(SMALL_B - SMALL_A),
                    regions_b=ex25_regions("b"), regions_d=ex25_regions("d"),
                    img=dict(A=img_sq(-2, 1), B=img_sq(-1, 2), AnB=img_sq(-1, 1)), pre=dict(f01=pre_sq(0, 1), m14=pre_sq(-1, 4)),
                    ex223=ex223())
    if code == "A205":
        return dict(subseq=subseq(4), inj43=injections(4, 3), inj34=injections(3, 4), pow2=powers2(5), squares=squares(5),
                    hilbert=hilbert(5), Z=Z_list(7))
    if code == "A206":
        return dict(k=thm216_k(6), f23_72=f23_inv(72), f23_100=f23_range(100), snake_first=[snake_inv(k) for k in range(1, 7)],
                    snake57=snake(5, 7))
    if code == "A207":
        return dict(mult235=MULT235, qplus=qplus_list(9), idx34=qplus_index(3, 4), ex221=EX221,
                    alg=alg_heights(5), alg_tex=ALG_NEW_TEX)
    if code == "A208":
        rows = diag_rows(8)
        return dict(rows=rows, diag=[r[i] for i, r in enumerate(rows)], y=diag_y(rows), flip=flip01_rows(), flip_diag=flip01_diag(),
                    subsets=[2 ** n for n in range(6)], cantor_D=cantor_D(), ex217=[ex217(a) for a in (-1, 0, 2)])
    raise KeyError(code)


def check():
    # 一、有序對：撞號數用「數元素」的公式當第二法
    assert EVENS10 == [2, 4, 6, 8] and SUB4 == [4, 8]
    assert [len(hf_universe(k)) for k in range(4)] == [1, 2, 4, 16]
    for k in (2, 3):
        U = hf_universe(k)
        N = len(U)
        has_single = sum(1 for x in U if frozenset([x]) in U)
        expect = dict(kur=N * N, wiener=N * N, a_b1=N * N - math.comb(has_single, 2), sing=N * (N + 1) // 2, plain=N * (N + 1) // 2)
        for key in PAIR_DEFS:
            assert PAIR_TABLE[key][k - 2] == expect[key], (key, k)
    assert PAIR_TABLE == dict(kur=(16, 256), wiener=(16, 256), a_b1=(15, 250), sing=(10, 136), plain=(10, 136))
    x, y = E, frozenset([E])
    assert PAIR_DEFS["a_b1"](frozenset([x]), y) == PAIR_DEFS["a_b1"](frozenset([y]), x)
    assert kur_parts(3, 4) == [[3], [3, 4]] and kur_parts(4, 3) == [[4], [4, 3]] and kur_parts("a", "a") == [["a"]]
    assert len(cart([1, 2], ["a", "b", "c"])) == 6

    # 二、關係與函數
    assert is_function(SMALL_F) and dom(SMALL_F) == [1, 2, 3] and rng(SMALL_F) == [2, 4] and not is_function(SMALL_F + [(1, 5)])
    assert [d["is_func"] for d in FIG21] == [True, False, False, False]
    for d in FIG21:   # 第二法：在 x = 0 與 x = 0.5 上數交點
        hits = max(vline_hits(d["key"], t) for t in (0.0, 0.5, -0.5))
        assert (hits <= 1) == d["is_func"], d["key"]
    ys = [Fr(i, 4) for i in range(-8, 9)]
    assert sum(1 for t in ys if t * t == 1) == 2                     # 圓在 x = 0 碰到 ±1
    for key in REL22:
        assert _rel_props_grid(key) == REL22_TABLE[key], key
    import sympy as sp
    X, Y = sp.symbols("x y")
    assert sp.expand((X - Y) * (X + Y + 1) - (X ** 2 + X - Y ** 2 - Y)) == 0
    assert all(REL22_PRED["f"](t, -1 - t) for t in (Fr(-3), Fr(1, 2), Fr(5, 3)))
    assert REL22_PRED["c"](1, -2) and REL22_PRED["c"](-2, 0) and not REL22_PRED["c"](1, 0)
    for alpha in (math.pi / 6, math.pi / 3, math.pi / 2):
        for t in np.linspace(0, 1, 11):
            for r in (0.5, 1.0, 1.7):
                w = (r * cmath.exp(1j * alpha * t)) ** 2
                assert -1e-12 <= cmath.phase(w) <= sector_image(alpha) + 1e-12 or abs(abs(cmath.phase(w)) - math.pi) < 1e-9
    assert abs(cmath.phase(cmath.exp(0.6j * math.pi) ** 2) / math.pi - WRAP[1]) < 1e-12

    # 三、反函數與合成
    c = cubic_converse()
    assert len(c) == 3 and abs(c[0] + math.sqrt(3)) < TOL and abs(c[1]) < TOL and abs(c[2] - math.sqrt(3)) < TOL
    a = EX23["a"]
    assert _polycompose(a["G"], a["F"]) == a["GF"] and _polycompose(a["F"], a["G"]) == a["FG"]
    for t in (-2, 0, 0.5, 3):
        F = lambda u: 1 - u  # noqa: E731
        G = lambda u: u * u + 2 * u  # noqa: E731
        assert abs(G(F(t)) - _polyval(a["GF"], t)) < TOL and abs(F(G(t)) - _polyval(a["FG"], t)) < TOL
    assert (ex23("a", 0), _polyval(a["FG"], 0)) == (3, 1)
    Gb = lambda u: abs(u) / u if u != 0 else 1  # noqa: E731
    assert all(Gb(t + 5) == ex23("b", t) for t in (-7, -5.5, -5, -4.9, 0, 3))
    for t in (-1, 0, 0.25, 0.5, 0.75, 1, 1.5):
        assert abs(_G3c(_F3c(t)) - ex23("c", t)) < TOL and abs(_F3c(_G3c(t)) - EX23["c"]["FG"](t)) < TOL
    assert _polycompose([0, 0, 0, 1], EX23["d"]["F"]) == [-1, 3, -3, 1]
    for Fc in EX23["e"]["F"]:
        assert _polycompose([3, 1, 1], Fc) == [5, -3, 1]
    assert _polycompose([0, 0, 1], _polycompose([0, 2], [1, 1])) == [4, 8, 4] == list(ASSOC["coeffs"])
    assert (2 * (1 + 1)) ** 2 == ASSOC["value_at_1"] == 4 * (1 + 1) ** 2

    # 四、集合代數
    assert sorted(SMALL_A | SMALL_B) == [1, 2, 3, 4, 5] and sorted(SMALL_A & SMALL_B) == [2, 3] and sorted(SMALL_B - SMALL_A) == [4, 5]
    for key in EX25:
        assert ex25_regions(key, 0) == ex25_regions(key, 1), key
    assert ex25_regions("b") == [(1, 0, 1), (1, 1, 0), (1, 1, 1)]
    assert ex25_regions("d") == [(0, 1, 1), (1, 0, 1), (1, 1, 0), (1, 1, 1)]
    assert ex25g_ok()
    # De Morgan（兩個集合，所有 {0,1,2,3} 的子集合）
    U4 = _powerset([0, 1, 2, 3])
    for B in U4:
        for A1 in U4:
            for A2 in U4:
                assert set(B) - (set(A1) | set(A2)) == (set(B) - set(A1)) & (set(B) - set(A2))
                assert set(B) - (set(A1) & set(A2)) == (set(B) - set(A1)) | (set(B) - set(A2))
    # 無窮版：取樣
    for xs in (Fr(0), Fr(1, 1000), Fr(1, 3), Fr(1)):
        K = 2000
        in_union = _in_union_Ak(xs, K)
        assert in_union == (0 < xs <= 1)
        assert (not in_union) == all(xs < Fr(1, k) for k in range(1, K + 1)) or xs == 0
    assert img_sq(-2, 1) == (0, 4) and img_sq(-1, 2) == (0, 4) and img_sq(-1, 1) == (0, 1) and img_sq(-2, 2) == (0, 4)
    assert pre_sq(0, 1) == (-1, 1) and pre_sq(-1, 4) == (-2, 2)
    samp = np.linspace(-3, 3, 601)
    pre = [t for t in samp if 0 <= t * t <= 1]
    assert abs(min(pre) + 1) < 1e-9 and abs(max(pre) - 1) < 1e-9
    imgs = [t * t for t in samp if -2 - 1e-12 <= t <= 1 + 1e-12]
    assert abs(min(imgs)) < 1e-9 and abs(max(imgs) - 4) < 1e-9
    ta, tb, tt = sp.symbols("a b t")
    lhs = ta + tb - ta * tb
    rhs = (tt - ta) + (tt - tb) - (tt - ta) * (tt - tb)
    assert sp.expand((lhs - rhs) - (tt - 2) * (tt - ta - tb)) == 0
    e = ex223()["example"]
    assert e["fAnB"] == e["fA"] * e["fB"] and e["fA"] + e["fB"] != e["fT"] and e["fAuB"] == e["rhs_union"] and e["fT"] == 2
    assert e["fAuB"] == e["fA"] + e["fB"] - e["fAnB"]

    # 五、數列、有限與無窮
    assert subseq(4) == [Fr(1, 2), Fr(1, 4), Fr(1, 8), Fr(1, 16)] == [Fr(1, 2 ** k) for k in range(1, 5)]
    for n, m in ((4, 3), (3, 4), (3, 3), (2, 5)):
        assert injections(n, m) == math.perm(m, n)
    assert injections(4, 3) == 0 and injections(3, 4) == 24
    assert Z_list(7) == [0, 1, -1, 2, -2, 3, -3] and all(Z_list(Z_index(z))[-1] == z for z in range(-20, 21))
    assert powers2(5) == [2, 4, 8, 16, 32] and squares(5) == [1, 4, 9, 16, 25] and hilbert(5) == [2, 3, 4, 5, 6]

    # 六、可數
    sieve = [n for n in range(2, 50) if all(n % p for p in range(2, n))]
    assert thm216_k(6) == sieve[:6] == [2, 3, 5, 7, 11, 13]
    assert f23_inv(72) == (3, 2) and f23(3, 2) == 72
    r100 = [v for v in range(1, 101) if f23_inv(v) is not None]
    assert f23_range(100) == r100 == [6, 12, 18, 24, 36, 48, 54, 72, 96]
    assert len(f23_range(1000)) == 24
    vals = [f23(m, n) for m in range(1, 12) for n in range(1, 8)]
    assert len(vals) == len(set(vals))
    order = [(m, d - m) for d in range(2, 40) for m in range(1, d)]
    for k, mn in enumerate(order[:300], start=1):
        assert snake(*mn) == k and snake_inv(k) == mn
    assert snake(5, 7) == 60 and snake_inv(60) == (5, 7)
    assert [snake_inv(k) for k in range(1, 7)] == [(1, 1), (1, 2), (2, 1), (1, 3), (2, 2), (3, 1)]

    # 七、可數個可數集
    M = MULT235
    assert [len(s) for s in M["A"]] == [15, 10, 6] and M["B"][1] == [3, 9, 15, 21, 27] and M["B"][2] == [5, 25]
    assert sum(len(s) for s in M["B"]) == M["union"] == 22 == 30 - phi(30)
    i = M["ie"]
    assert i == (15, 10, 6, 5, 3, 2, 1) and i[0] + i[1] + i[2] - i[3] - i[4] - i[5] + i[6] == 22
    assert M["left"] == [1, 7, 11, 13, 17, 19, 23, 29]
    q = qplus_list(14)
    assert [str(v) for v in q[:9]] == ["1", "1/2", "2", "1/3", "3", "1/4", "2/3", "3/2", "4"]
    assert q.index(Fr(3, 4)) + 1 == qplus_index(3, 4) == 14 and qplus_index(2, 3) == 7
    for v in qplus_list(200)[:120]:
        assert qplus_list(200).index(v) + 1 == qplus_index(v.numerator, v.denominator)
    assert snake(3, 4) == 18
    unreduced_before = sum(1 for d in range(2, 8) for m in range(1, d) if snake(m, d - m) < 18 and math.gcd(m, d - m) > 1)
    assert 18 - unreduced_before == 14
    assert [_first_index(lo, hi) for lo, hi in EX221["intervals"]] == EX221["first_index"] == [1, 1]
    tab = alg_heights(5)
    assert [t["n_polys"] for t in tab] == ALG_NPOLYS and [len(t["new_roots"]) for t in tab] == [0, 1, 2, 4, 12]
    for t in tab[1:]:
        assert all(abs(u - v) < 1e-9 for u, v in zip(t["new_roots"], ALG_NEW[t["h"]]))
        assert len(ALG_NEW_TEX[t["h"]]) == len(t["new_roots"])
    # 第二法：sympy 精確根
    Xs = sp.symbols("X")
    seen = []
    for h in range(1, 6):
        new = 0
        for cc in _polys_of_height(h):
            for r in sp.real_roots(sp.Poly(sum(ci * Xs ** k for k, ci in enumerate(cc)), Xs)):
                if not any(sp.simplify(r - s) == 0 for s in seen):
                    seen.append(r)
                    new += 1
        assert new == [0, 1, 2, 4, 12][h - 1], h

    # 八、不可數
    rows = diag_rows(8)
    assert rows == _diag_rows_exact(8) == ["14159265", "41421356", "71828182", "50000000", "33333333", "61803398", "12500000", "73205080"]
    assert "".join(r[i] for i, r in enumerate(rows)) == "11803300" and diag_y(rows) == "22111111"
    assert all(diag_y(rows)[i] != r[i] for i, r in enumerate(rows))
    fr = flip01_rows()
    assert fr == ["01010101", "11111111", "00000000", "01010001", "01101010", "10010000"]
    fd = flip01_diag()
    assert fd == "101001" and all(fd[i] != r[i] for i, r in enumerate(fr))
    assert [len(_powerset(list(range(n)))) for n in range(6)] == [1, 2, 4, 8, 16, 32]
    D = cantor_D()
    assert D == {1} and all(D != fx for fx in CANTOR_F.values())
    assert all(ex217(a) == 1 for a in (-1, 0, 2, Fr(7, 3)))

    # 九、主線
    assert [k for k, _, _ in DEF_LADDER] == [k for s in ("A201", "A202", "A203", "A204", "A205") for k in LADDER_STAGES[s]]
    assert [k for k, _, _, _ in COUNT_BOARD] == [k for s in ("A205", "A206", "A207", "A208") for k in COUNT_STAGES[s]]
    for code in ("A201", "A202", "A203", "A204", "A205", "A206", "A207", "A208"):
        card_values(code)
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "set_notions_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    assert set(S["factor_22f"]) == {"x - y", "x + y + 1"}
    assert S["ex23a_GF"] == EX23["a"]["GF"] and S["ex23a_FG"] == EX23["a"]["FG"]
    assert "x - 1" in S["ex23d_solutions"]
    assert sorted(S["ex23e_F"]) == sorted(EX23["e"]["F"])
    assert "2" in S["ex223_t"]
    assert all(S["tautologies"].values()) and len(S["tautologies"]) == 10
    assert S["primes_first_6"] == thm216_k(6)
    assert all(f23_inv(v) == (m, n) for v, m, n in S["f23_factor"]) and len(S["f23_factor"]) == 24
    assert S["euler_phi_2_12"] == [phi(d) for d in range(2, 13)] and S["euler_phi_30"] == phi(30)
    assert S["qplus_index_34"] == qplus_index(3, 4) and S["qplus_first_9"] == [str(v) for v in qplus_list(9)]
    assert S["mult235_B"] == [len(b) for b in MULT235["B"]] and S["mult235_union"] == MULT235["union"]
    tab = alg_heights(5)
    assert S["alg_npolys"] == [t["n_polys"] for t in tab]
    for t, sr in zip(tab, S["alg_new_roots"]):
        assert len(sr) == len(t["new_roots"]) and all(abs(float(u) - v) < 1e-12 for u, v in zip(sorted(map(float, sr)), t["new_roots"]))
    assert S["diag_rows"] == diag_rows(8)
    assert S["falling_3_4"] == injections(4, 3) and S["falling_4_3"] == injections(3, 4) and S["arrangements_3_4"] == 0
    assert S["subsets"] == [2 ** n for n in range(6)]
    assert abs(S["wrap_arg_over_pi"] - WRAP[1]) < 1e-12
    return True


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_sets：有序對、關係與函數、反函數與合成、集合代數、有限與無窮、可數、可數個可數集、不可數、主線全部驗證通過"
          + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_sets_sage.json）"))
