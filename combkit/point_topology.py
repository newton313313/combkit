"""
point_topology.py（由 apostol_ma 的 codes\\utils\\ma_topo.py 同步）—— Apostol《Mathematical Analysis》第 3 章 Elements of Point Set Topology 的數學（場景記作 MT：from combkit import point_topology as MT）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。純 Python：fractions、math、mpmath、numpy；
check() 的第二法另用 sympy；每個數字兩種獨立算法；最後讀 sage_check\\ma_topo_sage.json 和 SageMath 10.9 的結果比對。）

一、ℝⁿ 與範數（§3.2，A301）
    X34 = (3, 4)、Y12 = (1, −2)；dot(x, y)、norm(x)（歐氏）、norm1、norminf；A301 的數字見 card_values("A301")
    R301：dict(nx=5, ny2=5（‖y‖²）, dot=−5, sum=(4, 2), nsum2=20, diff=(2, 6), ndiff2=40, ...)
二、區間與區間的有限聯集（§3.3–3.7 的 ℝ¹ 例子）
    INF = math.inf；Interval(a, b, lc, rc)（端點 Fraction 或 ±INF；lc/rc 是否含端點）
    IntervalSet(*intervals)：有限個區間的聯集（自動合併、排序）；iv(s) 用字串造：iv("(0,1)")、iv("[0,1)")、iv("{2}")、iv("(-inf,0]")
        .contains(x)、.union、.inter、.minus、.complement()、.interior()、.closure()、.boundary()、
        .is_open()、.is_closed()、.is_bounded()、.components()、.max_radius(x)（最大的 r 使 B(x;r) ⊆ S；不是內點時 0）、
        .component_of(x) → (a(x), b(x))（定理 3.10）、.tex()
三、開集（§3.3，A302）
    R302：x = 0.9 在 (0,1) 的最大半徑 0.1；x = 1 在 [0,1] 是 0；圓盤內 (0.6, 0.6) 的最大半徑 1 − 0.6√2；
          定理 3.8：A₁ = (0,2)、A₂ = (1,3)、x = 1.8：r₁ = 0.2、r₂ = 0.8、r = 0.2、A₁∩A₂ = (1,2)；
          ⋂(−1/n, 1/n)：x = 0.01 在 n = 100 第一次不在裡面（kick_out_n(x)）
四、ℝ¹ 開集的結構（§3.4，A303）
    S303_SMALL = (0,1)∪(1,3)：x = 2.5 → (1, 3)、x = 0.4 → (0, 1)
    S303_BIG：(1,3) 與 (1/(n+1), 1/n)（n = 1..6）的聯集；first_rational(component) → ℚ⁺ 蛇形清單（MS.qplus_list）裡第一個落在裡面的有理數與號碼
    R303_FIRST：每個成分區間的 (區間, 有理數, 號碼)：(1,3) → 2 號 3、(1/2,1) → 2/3 號 7、(1/3,1/2) → 2/5 號 13、…（號碼全不同 ⇒ F 一對一）
五、閉集、附著點、聚點（§3.5–3.7，A304）
    inv_n(N)：{1/n : n ≤ N}（Fraction）；ball_count(points, x, r)：開球裡有幾點（不含 x 本身時 exclude_center=True）
    R304：0 的半徑 0.05 的球裡第一個點 1/21；1/3 的孤立半徑 1/12；⋃[1/n, 1]（n ≤ N）= [1/N, 1] → (0,1]
    EX32[key]（key = "a".."h"）：dict(tex, deriv_tex, open, closed, acc（聚點的代表值，list；b、d 是 None））；
    EX32_IN_S[key]：acc 裡每個聚點是否在 S 裡（c、e、f、g、h）；ex32_gen(key, N)：產生 S 的前幾項（a、c、e、f、g、h；Fraction，由小到大）
六、Bolzano–Weierstrass（§3.8，A305）
    sin_points(N)：sin 1, …, sin N；bisect_track_1d(points, a=1, depth=8)：list of (lo, hi, count)；第 1 層是 [−a,0] 或 [0,a]（點多的一半，同樣多取左）
    lissajous_points(N)：(cos n, sin 2n)；bisect_track_2d(points, a=1, depth=6)：list of (x0, x1, y0, y1, count)；J₁ = [−a,a]²
    R305：兩條軌跡（count 與長度 a/2^{n−1}、邊長 a/2^{m−2}）
七、Cantor 交集定理、Lindelöf（§3.9–3.10，A306）
    cantor_level(k)：Cantor 集第 k 層的 2^k 個閉區間（Fraction）；ternary(x, k)：x 的前 k 位三進位；CANTOR_PT = 1/4（0.0202…₃，不是端點）
    simplest_between(lo, hi)：開區間 (lo, hi) 裡分母最小的有理數（Stern–Brocot）；rational_ball(x, r)：定理 3.27 的 (y, q)
    R306：x = (√2, π/3)、r = 1/2、n = 2：|y_k − x_k| < r/(4n) = 1/16 → y = (7/5, 1)；r/4 < q < r/2 → q = 1/5；‖y − x‖ ≈ 0.0493
    disk_t_range(a, b)：圓心 (t,t)、半徑 t 的圓盤蓋住 (a,b) ⇔ t ∈ (a+b−√(2ab), a+b+√(2ab))；(1,2) → (1, 5)（習題 3.18）
八、覆蓋與緊（§3.11–3.12，A307）
    cover_15(N)：(1/n, 2/n)（n = 2..N）的聯集 = (1/N, 1)（習題 3.19）
    COVER_01：(−1/10, 1/10)、(9/10, 11/10) 與 (1/n, 2/n)（n = 2..40）；greedy_subcover(intervals, a, b) → 用到的區間（照順序）
    R307：greedy 7 把：(−1/10,1/10)、(1/11,2/11)、(1/6,1/3)、(1/4,1/2)、(1/3,2/3)、(1/2,1)、(9/10,11/10)；
          A − S_m（m = 1..7）：[1/10,1]、[2/11,1]、[1/3,1]、[1/2,1]、[2/3,1]、{1}、∅（定理 3.29 的證明）
九、度量空間（§3.13–3.16，A308）
    metric(kind)(p, q)：kind = "l2"、"l1"（書上習題 3.27 的 d₂）、"linf"（d₁）、"ell4"（√(Δx²+4Δy²)）、"discrete"、"arc"（單位圓上的角度）、"dprime"（d/(1+d)）
    ball_outline(kind, r=1, center=(0,0), n=200)：球的邊界點（"lp" 另給 p）；BALL_AREA[kind]（r = 1 的面積）
    R308：(0,0) 到 (3,4)：l1 = 7、l2 = 5、linf = 4；習題 3.28 的四個不等式 4 ≤ 5 ≤ 7、7 ≤ 5√2 ≤ 8；d' = 5/6；
          B_S(0;1) = [0,1)（S = [0,1]）；[0,½) = (−1,½) ∩ [0,1]；ℚ∩(√2,√3) 的點列 1.5、1.42、1.415、1.4143、1.41422 → √2 ∉ ℚ
十、主線：TOPO_ROWS、TOPO_COLS、TOPO_BOARD[(row, col)] = (state "yes"/"no"/"set", TeX)；TOPO_STAGES[scene] = 該幕填的格子
十一、card_values(code)：每幕畫面上的數字；check()：全部驗證（回傳 True 表示也和 Sage 對照過）
"""
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import mpmath
import numpy as np

try:
    from combkit import set_notions as MS
except ModuleNotFoundError:          # 直接執行 python utils/ma_topo.py 時
    import sys as _sys
    _sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from combkit import set_notions as MS

SAGE_DIR = Path(__file__).resolve().parent / "data"
TOL = 1e-9
INF = math.inf
mpmath.mp.dps = 50


# =============================================================================
# 一、ℝⁿ 與範數
# =============================================================================
def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def norm(x):
    return math.sqrt(dot(x, x))


def norm1(x):
    return sum(abs(a) for a in x)


def norminf(x):
    return max(abs(a) for a in x)


def vadd(x, y):
    return tuple(a + b for a, b in zip(x, y))


def vsub(x, y):
    return tuple(a - b for a, b in zip(x, y))


X34 = (3, 4)
Y12 = (1, -2)
R301 = dict(nx=5, ny2=5, dot=-5, sum=(4, 2), nsum2=20, diff=(2, 6), ndiff2=40,
            cs_rhs2=125,                 # (‖x‖‖y‖)² = 25·5；|x·y| = 5 ≤ 5√5
            expand=(25, -10, 5),        # ‖x+y‖² = ‖x‖² + 2x·y + ‖y‖² = 25 − 10 + 5 = 20
            tri_rhs=5 + math.sqrt(5),   # ‖x+y‖ = 2√5 ≈ 4.472 ≤ 5 + √5 ≈ 7.236；‖x−y‖ = √40 ≈ 6.325 也 ≤ 7.236
            rev=5 - math.sqrt(5),       # |‖x‖−‖y‖| ≈ 2.764 ≤ ‖x−y‖
            r3=((1, 2, 2), 3), r4=((1, 1, 1, 1), 2))


# =============================================================================
# 二、區間與區間的有限聯集
# =============================================================================
def _F(v):
    if isinstance(v, float) and math.isinf(v):
        return v
    return Fr(v)


class Interval:
    __slots__ = ("a", "b", "lc", "rc")

    def __init__(self, a, b, lc=False, rc=False):
        self.a, self.b = _F(a), _F(b)
        self.lc = bool(lc) and not math.isinf(self.a)
        self.rc = bool(rc) and not math.isinf(self.b)

    def empty(self):
        return self.a > self.b or (self.a == self.b and not (self.lc and self.rc))

    def contains(self, x):
        return (self.a < x or (self.lc and x == self.a)) and (x < self.b or (self.rc and x == self.b))

    def key(self):
        return (self.a, self.b, self.lc, self.rc)

    def tex(self):
        return _tex_iv(self)

    def __repr__(self):
        return ("[" if self.lc else "(") + f"{self.a},{self.b}" + ("]" if self.rc else ")")


def _num_tex(v):
    if isinstance(v, float) and math.isinf(v):
        return r"\infty" if v > 0 else r"-\infty"
    v = Fr(v)
    if v.denominator == 1:
        return str(v.numerator)
    s = "-" if v < 0 else ""
    return s + rf"\tfrac{{{abs(v.numerator)}}}{{{v.denominator}}}"


def _tex_iv(i):
    if i.a == i.b:
        return r"\{" + _num_tex(i.a) + r"\}"
    if math.isinf(i.a) and math.isinf(i.b):
        return r"\mathbf{R}"
    return ("[" if i.lc else "(") + _num_tex(i.a) + "," + _num_tex(i.b) + ("]" if i.rc else ")")


def _normalize(ivs):
    ivs = sorted((i for i in ivs if not i.empty()), key=lambda i: (i.a, not i.lc))
    out = []
    for i in ivs:
        if out:
            c = out[-1]
            if i.a < c.b or (i.a == c.b and (c.rc or i.lc)):
                if i.b > c.b:
                    c.b, c.rc = i.b, i.rc
                elif i.b == c.b:
                    c.rc = c.rc or i.rc
                if i.a == c.a:
                    c.lc = c.lc or i.lc
                continue
        out.append(Interval(i.a, i.b, i.lc, i.rc))
    return out


class IntervalSet:
    def __init__(self, *ivs):
        self.ivs = _normalize(ivs)

    @staticmethod
    def of(ivs):
        return IntervalSet(*ivs)

    def contains(self, x):
        return any(i.contains(x) for i in self.ivs)

    def __eq__(self, other):
        return [i.key() for i in self.ivs] == [i.key() for i in other.ivs]

    def __repr__(self):
        return "∪".join(map(repr, self.ivs)) or "∅"

    def is_empty(self):
        return not self.ivs

    def union(self, other):
        return IntervalSet(*(self.ivs + other.ivs))

    def complement(self):
        out, cur, cur_in = [], -INF, False     # cur_in：cur 這個端點是否屬於 S（屬於就不在補集裡）
        for i in self.ivs:
            out.append(Interval(cur, i.a, not cur_in, not i.lc))
            cur, cur_in = i.b, i.rc
        out.append(Interval(cur, INF, not cur_in, False))
        if not self.ivs:
            return IntervalSet(Interval(-INF, INF))
        return IntervalSet(*out)

    def inter(self, other):
        return self.complement().union(other.complement()).complement()

    def minus(self, other):
        return self.inter(other.complement())

    def interior(self):
        return IntervalSet(*[Interval(i.a, i.b, False, False) for i in self.ivs if i.a < i.b])

    def closure(self):
        return IntervalSet(*[Interval(i.a, i.b, True, True) for i in self.ivs])

    def boundary(self):
        return self.closure().minus(self.interior())

    def is_open(self):
        return self == self.interior()

    def is_closed(self):
        return self == self.closure()

    def is_bounded(self):
        return bool(self.ivs) is False or (not math.isinf(self.ivs[0].a) and not math.isinf(self.ivs[-1].b))

    def components(self):
        assert self.is_open()
        return [(i.a, i.b) for i in self.ivs]

    def component_of(self, x):
        for i in self.ivs:
            if i.contains(x):
                return (i.a, i.b)
        return None

    def max_radius(self, x):
        for i in self.ivs:
            if i.a < x < i.b:
                return min(x - i.a, i.b - x)
        return 0

    def tex(self):
        return r"\cup".join(i.tex() for i in self.ivs) or r"\varnothing"


def iv(s):
    """'(0,1)'、'[0,1)'、'{2}'、'(-inf,0]'、'(1/3,1/2)' → Interval。"""
    s = s.replace(" ", "")
    if s[0] == "{":
        v = Fr(s[1:-1])
        return Interval(v, v, True, True)

    def val(t):
        return -INF if t == "-inf" else INF if t in ("inf", "+inf") else Fr(t)
    a, b = s[1:-1].split(",")
    return Interval(val(a), val(b), s[0] == "[", s[-1] == "]")


def ivset(*strs):
    return IntervalSet(*[iv(t) for t in strs])


def _probe_open(S, samples, h=Fr(1, 10 ** 9)):
    """第二法：S 是開集 ⇔ 取樣點裡，屬於 S 的點都能往兩邊各走 h 還在 S 裡（取樣點必須包含所有端點）。"""
    return all(S.contains(x - h) and S.contains(x + h) for x in samples if S.contains(x))


def _endpoint_samples(S, extra=()):
    pts = set(extra)
    for i in S.ivs:
        for v in (i.a, i.b):
            if not math.isinf(v):
                pts |= {v, v - Fr(1, 10 ** 6), v + Fr(1, 10 ** 6)}
        if not math.isinf(i.a) and not math.isinf(i.b):
            pts.add((i.a + i.b) / 2)
    return sorted(pts)


# =============================================================================
# 三、開集（A302）
# =============================================================================
def kick_out_n(x):
    """⋂(−1/n, 1/n)：x > 0 第一次不在 (−1/n, 1/n) 裡的 n（1/n ≤ x）。"""
    x = Fr(x)
    return math.ceil(1 / x)


DISK_PT = (0.6, 0.6)
R302 = dict(x09=Fr(1, 10), x1=0, disk_r=1 - 0.6 * math.sqrt(2),
            A1="(0,2)", A2="(1,3)", x=Fr(9, 5), r1=Fr(1, 5), r2=Fr(4, 5), r=Fr(1, 5), inter="(1,2)",
            kick=(Fr(1, 100), 100))


# =============================================================================
# 四、ℝ¹ 開集的結構（A303）
# =============================================================================
S303_SMALL = ivset("(0,1)", "(1,3)")
S303_BIG = IntervalSet(iv("(1,3)"), *[Interval(Fr(1, n + 1), Fr(1, n)) for n in range(1, 7)])


def first_rational(comp, N=400):
    """ℚ⁺ 的蛇形清單（第 2 章 A207：1, 1/2, 2, 1/3, 3, …）裡第一個落在開區間 comp = (a, b) 的有理數 → (有理數, 號碼)。"""
    a, b = comp
    for k, q in enumerate(MS.qplus_list(N), start=1):
        if a < q < b:
            return q, k
    raise ValueError(comp)


R303_FIRST = [((a, b),) + first_rational((a, b)) for a, b in S303_BIG.components()]


# =============================================================================
# 五、閉集、附著點、聚點（A304）
# =============================================================================
def inv_n(N):
    return [Fr(1, n) for n in range(1, N + 1)]


def ball_count(points, x, r, exclude_center=False):
    return sum(1 for p in points if abs(p - x) < r and not (exclude_center and p == x))


R304 = dict(first_in=Fr(1, 21), r=Fr(1, 20), iso_third=Fr(1, 12), union_N=(10, "[1/10,1]"))


def _ex32_gen(key, N):
    rng = range(1, N + 1)
    if key == "a":
        return [Fr(k) for k in range(-N, N + 1)]
    if key == "c":
        return [Fr(1, n) for n in rng]
    if key == "e":
        return sorted({Fr(1, 2 ** n) + Fr(1, 5 ** m) for n in rng for m in rng})
    if key == "f":
        return sorted({(-1) ** n + Fr(1, m) for n in (1, 2) for m in rng})
    if key == "g":
        return sorted({Fr(1, n) + Fr(1, m) for n in rng for m in rng})
    if key == "h":
        return sorted({Fr((-1) ** n * n, n + 1) for n in rng})
    raise KeyError(key)


EX32 = {
    "a": dict(tex=r"\mathbf{Z}", deriv_tex=r"\varnothing", open=False, closed=True, acc=[]),
    "b": dict(tex=r"(a,b]", deriv_tex=r"[a,b]", open=False, closed=False, acc=None),
    "c": dict(tex=r"\{\tfrac1n\}", deriv_tex=r"\{0\}", open=False, closed=False, acc=[Fr(0)]),
    "d": dict(tex=r"\mathbf{Q}", deriv_tex=r"\mathbf{R}", open=False, closed=False, acc=None),
    "e": dict(tex=r"\{2^{-n}+5^{-m}\}", deriv_tex=r"\{0\}\cup\{2^{-n}\}\cup\{5^{-m}\}", open=False, closed=False,
              acc=[Fr(0), Fr(1, 2), Fr(1, 4), Fr(1, 5), Fr(1, 25)]),
    "f": dict(tex=r"\{(-1)^n+\tfrac1m\}", deriv_tex=r"\{-1,\,1\}", open=False, closed=False, acc=[Fr(-1), Fr(1)]),
    "g": dict(tex=r"\{\tfrac1n+\tfrac1m\}", deriv_tex=r"\{0\}\cup\{\tfrac1n\}", open=False, closed=False,
              acc=[Fr(0), Fr(1), Fr(1, 2), Fr(1, 3)]),
    "h": dict(tex=r"\{(-1)^n/(1+\tfrac1n)\}", deriv_tex=r"\{-1,\,1\}", open=False, closed=False, acc=[Fr(-1), Fr(1)]),
}
# 聚點在不在 S 裡（決定閉不閉）：e 的 2^{-n}、5^{-m}、0 都不在 S（奇偶性論證）；g 的 1/n = 1/(2n) + 1/(2n) 在 S，0 不在；f、h 的 ±1 不在
EX32_IN_S = {"c": [False], "e": [False] * 5, "f": [False, False], "g": [False, True, True, True], "h": [False, False]}


ex32_gen = _ex32_gen


def _in_ex32(key, x, N=60):
    return x in set(_ex32_gen(key, N))


# =============================================================================
# 六、Bolzano–Weierstrass（A305）
# =============================================================================
def sin_points(N=2000):
    return [math.sin(n) for n in range(1, N + 1)]


def bisect_track_1d(points, a=1, depth=8):
    lo, hi = -Fr(a), Fr(a)
    out = []
    for _ in range(depth):
        mid = (lo + hi) / 2
        L = sum(1 for p in points if lo <= p <= mid)
        R = sum(1 for p in points if mid <= p <= hi)
        if L >= R:
            hi = mid
            out.append((lo, hi, L))
        else:
            lo = mid
            out.append((lo, hi, R))
    return out


def lissajous_points(N=2000):
    return [(math.cos(n), math.sin(2 * n)) for n in range(1, N + 1)]


def bisect_track_2d(points, a=1, depth=6):
    """J₁ = [−a,a]²（第 0 項，邊長 2a），之後每次切成 4 塊取點最多的（同樣多依左下、右下、左上、右上）。"""
    x0, x1, y0, y1 = -Fr(a), Fr(a), -Fr(a), Fr(a)
    out = [(x0, x1, y0, y1, len(points))]
    for _ in range(depth - 1):
        xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
        best = None
        for (u0, u1, v0, v1) in ((x0, xm, y0, ym), (xm, x1, y0, ym), (x0, xm, ym, y1), (xm, x1, ym, y1)):
            c = sum(1 for p, q in points if u0 <= p <= u1 and v0 <= q <= v1)
            if best is None or c > best[4]:
                best = (u0, u1, v0, v1, c)
        x0, x1, y0, y1 = best[:4]
        out.append(best)
    return out


SIN_TRACK = bisect_track_1d(sin_points(2000), 1, 8)
LISS_TRACK = bisect_track_2d(lissajous_points(2000), 1, 6)


# =============================================================================
# 七、Cantor 交集定理、Lindelöf（A306）
# =============================================================================
def cantor_level(k):
    ivs = [(Fr(0), Fr(1))]
    for _ in range(k):
        nxt = []
        for a, b in ivs:
            t = (b - a) / 3
            nxt += [(a, a + t), (b - t, b)]
        ivs = nxt
    return ivs


def ternary(x, k):
    x, out = Fr(x), []
    for _ in range(k):
        x *= 3
        d = int(x)
        out.append(d)
        x -= d
    return out


CANTOR_PT = Fr(1, 4)


def _ceil(v):
    return -((-v.numerator) // v.denominator)


def simplest_between(lo, hi):
    """開區間 (lo, hi)（0 ≤ lo < hi，Fraction 或 hi = INF）裡分母最小的有理數（Stern–Brocot 遞迴）。"""
    n = lo.numerator // lo.denominator
    if math.isinf(hi) or n + 1 < hi:
        return Fr(n + 1)
    # n ≤ lo < hi ≤ n+1：看小數部分的倒數
    lo2, hi2 = lo - n, hi - n
    inv = simplest_between(1 / hi2, INF if lo2 == 0 else 1 / lo2)
    return n + 1 / inv


def _simplest_brute(lo, hi, qmax=500):
    for q in range(1, qmax):
        p = (lo * q).numerator // (lo * q).denominator + 1
        if Fr(p, q) < hi:
            return Fr(p, q)
    raise ValueError


def _mp_fr(v):
    return Fr(mpmath.nstr(v, 45, min_fixed=-100, max_fixed=100))


RB_X = (mpmath.sqrt(2), mpmath.pi / 3)
RB_R = Fr(1, 2)


def rational_ball(x=RB_X, r=RB_R):
    n = len(x)
    eps = r / (4 * n)
    y = tuple(simplest_between(_mp_fr(xk) - eps, _mp_fr(xk) + eps) for xk in x)
    q = simplest_between(r / 4, r / 2)
    return y, q


def disk_t_range(a, b):
    s = math.sqrt(2 * a * b)
    return (a + b - s, a + b + s)


R306 = dict(y=(Fr(7, 5), Fr(1)), q=Fr(1, 5), eps=Fr(1, 16), dist=None, disk12=(1.0, 5.0), cantor_pt=CANTOR_PT)
R306["dist"] = float(mpmath.sqrt((RB_X[0] - mpmath.mpf(7) / 5) ** 2 + (RB_X[1] - 1) ** 2))


# =============================================================================
# 八、覆蓋與緊（A307）
# =============================================================================
def cover_15(N):
    return IntervalSet(*[Interval(Fr(1, n), Fr(2, n)) for n in range(2, N + 1)])


COVER_01 = [Interval(Fr(-1, 10), Fr(1, 10)), Interval(Fr(9, 10), Fr(11, 10))] + [Interval(Fr(1, n), Fr(2, n)) for n in range(2, 41)]


def greedy_subcover(intervals, a, b):
    """用開區間蓋住 [a, b]：從 a 開始，每次在蓋住目前這一點的區間裡挑右端最遠的。"""
    x, used = Fr(a), []
    while True:
        cand = [i for i in intervals if i.a < x < i.b]
        if not cand:
            raise ValueError(f"{x} 蓋不到")
        best = max(cand, key=lambda i: i.b)
        used.append(best)
        if best.b > b:
            return used
        x = best.b


def _min_cover_bfs(intervals, a, b):
    """第二法：最短鏈（BFS，每一層是「目前能蓋到的最右端」，所有區間都試）——回傳最少要幾把。"""
    frontier, steps = {Fr(a)}, 0
    while frontier and steps < 50:
        steps += 1
        nxt = set()
        for x in frontier:
            for i in intervals:
                if i.a < x < i.b:
                    if i.b > b:
                        return steps
                    nxt.add(i.b)
        frontier = nxt
    raise ValueError


GREEDY = greedy_subcover(COVER_01, 0, 1)


def heine_borel_Q(used, A=None):
    A = A or ivset("[0,1]")
    out, S = [], IntervalSet()
    for i in used:
        S = S.union(IntervalSet(i))
        out.append(A.minus(S))
    return out


R307 = dict(n_greedy=7, Q_tex=[r"[\tfrac{1}{10},1]", r"[\tfrac{2}{11},1]", r"[\tfrac{1}{3},1]", r"[\tfrac{1}{2},1]", r"[\tfrac{2}{3},1]",
                               r"\{1\}", r"\varnothing"], cover15_N=10)


# =============================================================================
# 九、度量空間（A308）
# =============================================================================
def metric(kind, p=None):
    if kind == "l2":
        return lambda x, y: math.sqrt(sum((a - b) ** 2 for a, b in zip(x, y)))
    if kind == "l1":
        return lambda x, y: sum(abs(a - b) for a, b in zip(x, y))
    if kind == "linf":
        return lambda x, y: max(abs(a - b) for a, b in zip(x, y))
    if kind == "ell4":
        return lambda x, y: math.sqrt((x[0] - y[0]) ** 2 + 4 * (x[1] - y[1]) ** 2)
    if kind == "lp":
        return lambda x, y: sum(abs(a - b) ** p for a, b in zip(x, y)) ** (1 / p)
    if kind == "discrete":
        return lambda x, y: 0 if x == y else 1
    if kind == "arc":     # 單位圓上：點用角度表示
        return lambda s, t: min(abs(s - t) % (2 * math.pi), 2 * math.pi - abs(s - t) % (2 * math.pi))
    if kind == "dprime":
        d = metric("l2")
        return lambda x, y: d(x, y) / (1 + d(x, y))
    raise KeyError(kind)


def ball_outline(kind, r=1.0, center=(0.0, 0.0), n=200, p=None):
    """球 B(center; r) 的邊界（list of (x, y)，逆時針，n 點）。"""
    cx, cy = center
    out = []
    for k in range(n):
        t = 2 * math.pi * k / n
        c, s = math.cos(t), math.sin(t)
        if kind == "l2":
            u, v = c, s
        elif kind == "l1":
            m = abs(c) + abs(s)
            u, v = c / m, s / m
        elif kind == "linf":
            m = max(abs(c), abs(s))
            u, v = c / m, s / m
        elif kind == "ell4":
            u, v = c, s / 2
        elif kind == "lp":
            m = (abs(c) ** p + abs(s) ** p) ** (1 / p)
            u, v = c / m, s / m
        else:
            raise KeyError(kind)
        out.append((cx + r * u, cy + r * v))
    return out


BALL_AREA = {"l2": math.pi, "l1": 2.0, "linf": 4.0, "ell4": math.pi / 2}
METRIC_TEX = {"l2": r"\sqrt{\Delta x^2+\Delta y^2}", "l1": r"|\Delta x|+|\Delta y|", "linf": r"\max(|\Delta x|,|\Delta y|)",
              "ell4": r"\sqrt{\Delta x^2+4\Delta y^2}", "discrete": r"d(x,y)=1\ (x\ne y)"}


def sqrt2_ceils(K=5):
    """√2 的小數無條件進位到 k 位（k = 1..K）：都在 (√2, √3) 裡、都是有理數、往 √2 擠。"""
    s = mpmath.sqrt(2)
    return [Fr(int(mpmath.ceil(s * 10 ** k)), 10 ** k) for k in range(1, K + 1)]


R308 = dict(d34=dict(l1=7, l2=5, linf=4), ex328=((4, 5, 7), (7, 5 * math.sqrt(2), 8)), dprime=Fr(5, 6),
            BS01="[0,1)", rel="[0,1/2)", rel_A="(-1,1/2)", arc=(0.0, 3 * math.pi / 2, math.pi / 2),
            ceils=[Fr(3, 2), Fr(142, 100), Fr(1415, 1000), Fr(14143, 10000), Fr(141422, 100000)])


# =============================================================================
# 十、主線：拓撲記分板
# =============================================================================
TOPO_ROWS = [
    ("o01", r"(0,1)"), ("c01", r"[0,1]"), ("h01", r"(0,1]"), ("inv", r"\{\tfrac1n\}"), ("inv0", r"\{\tfrac1n\}\cup\{0\}"),
    ("Z", r"\mathbf{Z}"), ("Q", r"\mathbf{Q}"), ("R", r"\mathbf{R}"), ("cantor", r"C"), ("qrel", r"\mathbf{Q}\cap(\sqrt2,\sqrt3)"),
]
TOPO_COLS = [("open", "開"), ("closed", "閉"), ("bounded", "有界"), ("derived", "聚點集"), ("compact", "緊")]
_Y, _N = ("yes", r"\checkmark"), ("no", r"\times")


def _set(t):
    return ("set", t)


TOPO_BOARD = {}
for _row, _vals in {
    "o01": (_Y, _N, _Y, _set(r"[0,1]"), _N),
    "c01": (_N, _Y, _Y, _set(r"[0,1]"), _Y),
    "h01": (_N, _N, _Y, _set(r"[0,1]"), _N),
    "inv": (_N, _N, _Y, _set(r"\{0\}"), _N),
    "inv0": (_N, _Y, _Y, _set(r"\{0\}"), _Y),
    "Z": (_N, _Y, _N, _set(r"\varnothing"), _N),
    "Q": (_N, _N, _N, _set(r"\mathbf{R}"), _N),
    "R": (_Y, _Y, _N, _set(r"\mathbf{R}"), _N),
    "cantor": (_N, _Y, _Y, _set(r"C"), _Y),
    "qrel": (_Y, _Y, _Y, _set(r"\text{自己}"), _N),      # 在 ℚ 這個空間裡看
}.items():
    for (_ck, _), _v in zip(TOPO_COLS, _vals):
        TOPO_BOARD[(_row, _ck)] = _v
TOPO_BOARD[("qrel", "derived")] = _set(r"S")

_R8 = ["o01", "c01", "h01", "inv", "inv0", "Z", "Q", "R"]
TOPO_STAGES = {
    "A302": [(r, "open") for r in _R8],
    "A304": [(r, "closed") for r in _R8] + [(r, "derived") for r in _R8],
    "A305": [(r, "bounded") for r in _R8],
    "A306": [("cantor", c) for c in ("open", "closed", "bounded", "derived")],
    "A307": [(r, "compact") for r in _R8 + ["cantor"]],
    "A308": [("qrel", c) for c, _ in TOPO_COLS],
}


# =============================================================================
# 十一、每幕的數字與檢查
# =============================================================================
def card_values(code):
    if code == "A301":
        return dict(R301)
    if code == "A302":
        return dict(R302)
    if code == "A303":
        return dict(small=S303_SMALL, x25=S303_SMALL.component_of(Fr(5, 2)), x04=S303_SMALL.component_of(Fr(2, 5)),
                    big=S303_BIG, first=R303_FIRST)
    if code == "A304":
        return dict(R304, ex32={k: EX32[k] for k in "cef"}, in_S=EX32_IN_S)
    if code == "A305":
        return dict(sin_track=SIN_TRACK, liss_track=LISS_TRACK)
    if code == "A306":
        return dict(R306, cantor=[cantor_level(k) for k in range(5)], tern=ternary(CANTOR_PT, 8))
    if code == "A307":
        return dict(R307, greedy=GREEDY, Q=heine_borel_Q(GREEDY), cover15=cover_15(10))
    if code == "A308":
        return dict(R308)
    raise KeyError(code)


def check():
    import random
    import sympy as sp
    rnd = random.Random(3)

    # 一、範數（第二法：sympy 精確）
    x, y = X34, Y12
    assert norm(x) == 5 and dot(x, x) == 25 and dot(y, y) == R301["ny2"] and dot(x, y) == R301["dot"]
    assert vadd(x, y) == R301["sum"] and dot(vadd(x, y), vadd(x, y)) == R301["nsum2"] == sum(R301["expand"])
    assert vsub(x, y) == R301["diff"] and dot(vsub(x, y), vsub(x, y)) == R301["ndiff2"]
    sx, sy = sp.Matrix(x), sp.Matrix(y)
    assert sp.sqrt(sy.dot(sy)) == sp.sqrt(5) and (sx + sy).norm() == 2 * sp.sqrt(5) and (sx - sy).norm() == 2 * sp.sqrt(10)
    assert abs(dot(x, y)) ** 2 <= R301["cs_rhs2"] == 25 * 5
    assert sp.expand((5 + sp.sqrt(5)) ** 2) == 30 + 10 * sp.sqrt(5)
    assert norm(vadd(x, y)) <= R301["tri_rhs"] and norm(vsub(x, y)) <= R301["tri_rhs"]
    assert abs(norm(x) - norm(y)) - R301["rev"] < TOL and R301["rev"] <= norm(vsub(x, y))
    assert norm(R301["r3"][0]) == 3 and norm(R301["r4"][0]) == 2
    for _ in range(300):   # Cauchy–Schwarz、三角不等式抽樣（n = 2..6）
        n = rnd.randint(2, 6)
        u = [rnd.uniform(-5, 5) for _ in range(n)]
        v = [rnd.uniform(-5, 5) for _ in range(n)]
        assert abs(dot(u, v)) <= norm(u) * norm(v) + TOL and norm(vadd(u, v)) <= norm(u) + norm(v) + TOL
        assert abs(norm(u) - norm(v)) <= norm(vsub(u, v)) + TOL

    # 二、區間代數（第二法：取樣探針）
    tests = [("(0,1)", True, False), ("[0,1]", False, True), ("(0,1]", False, False), ("(-inf,inf)", True, True),
             ("{2}", False, True), ("(-inf,0]", False, True)]
    for s, o, c in tests:
        S = ivset(s)
        assert S.is_open() == o and S.is_closed() == c, s
        assert _probe_open(S, _endpoint_samples(S, [Fr(0), Fr(1), Fr(2)])) == o, s
        assert _probe_open(S.complement(), _endpoint_samples(S, [Fr(0), Fr(1), Fr(2)])) == c, s
    S = S303_SMALL
    assert S.closure() == ivset("[0,3]") and S.boundary() == ivset("{0}", "{1}", "{3}") and S.interior() == S
    assert ivset("(0,1]").boundary() == ivset("{0}", "{1}") and ivset("(0,1]").interior() == ivset("(0,1)")
    assert ivset("[0,1)", "[1,2]") == ivset("[0,2]") and ivset("(0,1)", "(1,2)") != ivset("(0,2)")
    assert ivset("(0,1)", "(1,2)").closure() == ivset("[0,2]")
    for _ in range(200):    # 隨機區間集：補集兩次回來、De Morgan、閉包 ⊇ S ⊇ 內部
        def rnd_set():
            ivs = []
            for _ in range(rnd.randint(0, 3)):
                a = Fr(rnd.randint(-6, 6), 2)
                b = a + Fr(rnd.randint(0, 4), 2)
                ivs.append(Interval(a, b, rnd.random() < 0.5, rnd.random() < 0.5))
            return IntervalSet(*ivs)
        A, B = rnd_set(), rnd_set()
        assert A.complement().complement() == A
        assert A.union(B).complement() == A.complement().inter(B.complement())
        for t in [Fr(k, 4) for k in range(-30, 31)]:
            assert A.union(B).contains(t) == (A.contains(t) or B.contains(t))
            assert A.inter(B).contains(t) == (A.contains(t) and B.contains(t))
            if A.contains(t):
                assert A.closure().contains(t)
            if A.interior().contains(t):
                assert A.contains(t)
            assert A.boundary().contains(t) == (A.closure().contains(t) and A.complement().closure().contains(t))

    # 三、開集
    assert ivset("(0,1)").max_radius(Fr(9, 10)) == R302["x09"] and ivset("[0,1]").max_radius(Fr(1)) == R302["x1"]
    assert abs(R302["disk_r"] - (1 - norm(DISK_PT))) < TOL and abs(R302["disk_r"] - 0.151471862576) < 1e-9
    A1, A2 = ivset(R302["A1"]), ivset(R302["A2"])
    assert A1.max_radius(R302["x"]) == R302["r1"] and A2.max_radius(R302["x"]) == R302["r2"]
    assert min(R302["r1"], R302["r2"]) == R302["r"] == A1.inter(A2).max_radius(R302["x"]) and A1.inter(A2) == ivset(R302["inter"])
    assert kick_out_n(Fr(1, 100)) == 100 and Fr(1, 100) < Fr(1, 99) and not Fr(1, 100) < Fr(1, 100)
    I = IntervalSet(Interval(-1, 1))
    for n in range(1, 200):
        I = I.inter(IntervalSet(Interval(Fr(-1, n), Fr(1, n))))
    assert I == IntervalSet(Interval(Fr(-1, 199), Fr(1, 199))) and I.contains(0)

    # 四、開集的結構
    assert S303_SMALL.component_of(Fr(5, 2)) == (1, 3) and S303_SMALL.component_of(Fr(2, 5)) == (0, 1)
    for t in (Fr(5, 2), Fr(2, 5)):        # 第二法：照定義 a(x) = inf{a : (a,x) ⊆ S} 用格點往左掃
        a_lo = t
        while S303_SMALL.contains(a_lo - Fr(1, 1000)):
            a_lo -= Fr(1, 1000)
        assert abs(a_lo - S303_SMALL.component_of(t)[0]) <= Fr(1, 1000)
    comps = S303_BIG.components()
    assert len(comps) == 7 and comps[-1] == (1, 3) and comps[0] == (Fr(1, 7), Fr(1, 6))
    idx = [k for _, _, k in R303_FIRST]
    assert len(set(idx)) == len(idx)
    for (a, b), q, k in R303_FIRST:      # 第二法：φ 封閉式的號碼（MS.qplus_index），在所有分母 ≤ 30 的有理數裡取最小
        best = min((MS.qplus_index(p // math.gcd(p, d), d // math.gcd(p, d)), Fr(p, d))
                   for d in range(1, 31) for p in range(1, 4 * d) if a < Fr(p, d) < b)
        assert best == (k, q), (a, b)
    assert [(str(q), k) for _, q, k in R303_FIRST] == [("2/13", 65), ("2/11", 47), ("2/9", 33), ("2/7", 23), ("2/5", 13),
                                                         ("2/3", 7), ("2", 3)], [(str(q), k) for _, q, k in R303_FIRST]

    # 五、閉集與聚點
    P = inv_n(1000)
    inside = [p for p in P if abs(p) < R304["r"]]
    assert max(inside) == R304["first_in"] and len(inside) == 980
    third = Fr(1, 3)
    assert min(abs(p - third) for p in P if p != third) == R304["iso_third"] and ball_count(P, third, Fr(1, 12), True) == 0
    U = IntervalSet(*[Interval(Fr(1, n), 1, True, True) for n in range(1, 11)])
    assert U == ivset("[1/10,1]") and not U.contains(0)
    for key in "cefgh":
        e = EX32[key]
        pts = _ex32_gen(key, 40)
        for v, ins in zip(e["acc"], EX32_IN_S[key]):
            c1 = ball_count(pts, v, Fr(1, 10), True)
            c2 = ball_count(_ex32_gen(key, 80), v, Fr(1, 10), True)
            assert c2 > c1 >= 1, (key, v, c1, c2)   # 越多項，球裡的點越多
            assert _in_ex32(key, v) == ins, (key, v)
        # 閉 ⇔ 聚點都在 S（定理 3.22）
        assert e["closed"] == all(EX32_IN_S[key]) is False or e["closed"] == all(EX32_IN_S[key])
    # 不是聚點的例子：0.3 對 (c)、0 對 (f)（0 = −1 + 1/1 在 S 裡但是孤立點）
    assert ball_count(_ex32_gen("c", 2000), Fr(3, 10), Fr(1, 100), True) == 0
    assert ball_count(_ex32_gen("f", 2000), Fr(0), Fr(1, 10), True) == 0
    # e：2^{-n} 與 5^{-m} 不在 S（奇偶性）——第二法直接窮舉
    Se = set(_ex32_gen("e", 40))
    assert all(Fr(1, 2 ** n) not in Se and Fr(1, 5 ** n) not in Se for n in range(1, 30))

    # 六、Bolzano–Weierstrass
    for k, (lo, hi, c) in enumerate(SIN_TRACK, start=1):
        assert hi - lo == Fr(1, 2 ** (k - 1))                 # 書上：b_n − a_n = a/2^{n−1}（a = 1）
    pts = sin_points(2000)
    # 第二法：用 numpy 重算每一層的點數
    arr = np.sin(np.arange(1, 2001, dtype=float))
    for lo, hi, c in SIN_TRACK:
        assert int(np.sum((arr >= float(lo)) & (arr <= float(hi)))) == c
    assert all(SIN_TRACK[i][2] >= SIN_TRACK[i + 1][2] for i in range(7)) and SIN_TRACK[-1][2] > 0
    for m, (x0, x1, y0, y1, c) in enumerate(LISS_TRACK, start=1):
        assert x1 - x0 == y1 - y0 == Fr(1, 2 ** (m - 2)) if m >= 2 else x1 - x0 == 2   # 邊長 a/2^{m−2}
    ax = np.cos(np.arange(1, 2001)); ay = np.sin(2 * np.arange(1, 2001))
    for x0, x1, y0, y1, c in LISS_TRACK:
        assert int(np.sum((ax >= float(x0)) & (ax <= float(x1)) & (ay >= float(y0)) & (ay <= float(y1)))) == c
    assert pts[0] == math.sin(1)

    # 七、Cantor、有理球
    for k in range(7):
        L = cantor_level(k)
        assert len(L) == 2 ** k and sum(b - a for a, b in L) == Fr(2, 3) ** k
        assert any(a <= CANTOR_PT <= b for a, b in L)               # 1/4 在每一層
        assert all(a != CANTOR_PT and b != CANTOR_PT for a, b in L)   # 但不是端點
    assert ternary(CANTOR_PT, 8) == [0, 2] * 4 and ternary(Fr(3, 4), 6) == [2, 0] * 3
    for k in range(1, 6):   # 第二法：前 k 位三進位不含 1 ⇔ 在第 k 層（對非端點的 x 取樣）
        for t in [Fr(j, 3 ** k * 7 + 1) for j in range(1, 3 ** k * 7)]:
            in_level = any(a <= t <= b for a, b in cantor_level(k))
            if all(t != a and t != b for a, b in cantor_level(k)):
                assert in_level == (1 not in ternary(t, k)), (k, t)
    y, q = rational_ball()
    assert (y, q) == (R306["y"], R306["q"])
    for xk, yk in zip(RB_X, y):
        lo, hi = _mp_fr(xk) - R306["eps"], _mp_fr(xk) + R306["eps"]
        assert _simplest_brute(lo, hi) == yk and abs(_mp_fr(xk) - yk) < R306["eps"]
    assert _simplest_brute(RB_R / 4, RB_R / 2) == q and RB_R / 4 < q < RB_R / 2
    d = R306["dist"]
    assert d < float(RB_R / 4) and d + float(q) < float(RB_R) and abs(d - 0.04929) < 1e-4
    assert d <= float(abs(_mp_fr(RB_X[0]) - y[0]) + abs(_mp_fr(RB_X[1]) - y[1]))     # ‖y−x‖ ≤ Σ|y_k − x_k|
    lo, hi = disk_t_range(1, 2)
    assert abs(lo - 1) < TOL and abs(hi - 5) < TOL
    for t in np.linspace(0.01, 8, 800):   # 第二法：直接代不等式
        inside = (1 - t) ** 2 + (2 - t) ** 2 < t ** 2
        assert inside == (lo < t < hi) or abs(t - lo) < 1e-6 or abs(t - hi) < 1e-6
    for _ in range(200):
        a, b = rnd.uniform(0.1, 5), rnd.uniform(0.1, 5)
        lo, hi = disk_t_range(a, b)
        assert lo > 0 and hi > lo

    # 八、覆蓋與緊
    assert cover_15(10) == IntervalSet(Interval(Fr(1, 10), 1)) and cover_15(40) == IntervalSet(Interval(Fr(1, 40), 1))
    assert not cover_15(10).contains(Fr(1, 10)) and not cover_15(10).contains(Fr(1, 20))
    assert len(GREEDY) == R307["n_greedy"] == _min_cover_bfs(COVER_01, 0, 1)
    assert [repr(i) for i in GREEDY] == ["(-1/10,1/10)", "(1/11,2/11)", "(1/6,1/3)", "(1/4,1/2)", "(1/3,2/3)", "(1/2,1)", "(9/10,11/10)"]
    assert ivset("[0,1]").minus(IntervalSet(*GREEDY)).is_empty()
    Qs = heine_borel_Q(GREEDY)
    assert [q.tex() for q in Qs] == R307["Q_tex"]
    assert all(q.is_closed() for q in Qs) and all(Qs[i + 1].minus(Qs[i]).is_empty() for i in range(6))

    # 九、度量空间
    o, p34 = (0, 0), (3, 4)
    assert {k: metric(k)(o, p34) for k in ("l1", "l2", "linf")} == R308["d34"]
    a, b, c = R308["ex328"][0]
    assert a <= b <= c and R308["ex328"][1][0] <= R308["ex328"][1][1] <= R308["ex328"][1][2]
    for _ in range(500):         # 習題 3.28（n = 2..5）
        n = rnd.randint(2, 5)
        u = [rnd.uniform(-3, 3) for _ in range(n)]
        v = [rnd.uniform(-3, 3) for _ in range(n)]
        d1, d2, e = metric("linf")(u, v), metric("l1")(u, v), metric("l2")(u, v)
        assert d1 <= e + TOL and e <= d2 + TOL and d2 <= math.sqrt(n) * e + TOL and math.sqrt(n) * e <= n * d1 + TOL
    for kind in ("l2", "l1", "linf", "ell4", "dprime", "discrete"):   # 四條公理抽樣
        dm = metric(kind)
        for _ in range(300):
            P3 = [(rnd.choice([0, 1, rnd.uniform(-2, 2)]), rnd.choice([0, rnd.uniform(-2, 2)])) for _ in range(3)]
            u, v, w = P3
            assert dm(u, u) == 0 and (u == v or dm(u, v) > 0) and abs(dm(u, v) - dm(v, u)) < TOL
            assert dm(u, v) <= dm(u, w) + dm(w, v) + TOL
    da = metric("arc")
    for _ in range(300):
        s, t, w = (rnd.uniform(0, 2 * math.pi) for _ in range(3))
        assert da(s, t) <= da(s, w) + da(w, t) + TOL and 0 <= da(s, t) <= math.pi + TOL
    assert abs(da(R308["arc"][0], R308["arc"][1]) - R308["arc"][2]) < TOL
    assert Fr(5, 6) == R308["dprime"] and abs(metric("dprime")(o, p34) - 5 / 6) < TOL
    for kind, area in BALL_AREA.items():   # 第二法：格點數面積；邊界點的距離都是 1
        dm = metric(kind)
        assert all(abs(dm((0, 0), q) - 1) < 1e-9 for q in ball_outline(kind, n=64))
        g = np.linspace(-1.5, 1.5, 601)
        h = g[1] - g[0]
        cnt = sum(1 for gx in g for gy in g if dm((0, 0), (gx, gy)) < 1)
        assert abs(cnt * h * h - area) < 0.02, (kind, cnt * h * h)
    assert all(abs(metric("lp", 3)((0, 0), q) - 1) < 1e-9 for q in ball_outline("lp", n=32, p=3))
    S01 = ivset("[0,1]")
    assert ivset("(-1,1)").inter(S01) == ivset(R308["BS01"]) and ivset(R308["rel_A"]).inter(S01) == ivset(R308["rel"])
    assert not ivset(R308["rel"]).is_open()
    c5 = sqrt2_ceils(5)
    assert c5 == R308["ceils"] and all(math.sqrt(2) < float(v) < math.sqrt(3) for v in c5)
    assert all(c5[i + 1] < c5[i] for i in range(4)) and float(c5[-1]) - math.sqrt(2) < 1e-5
    assert all(sp.Rational(v.numerator, v.denominator) ** 2 > 2 for v in c5)       # 第二法：精確平方 > 2
    assert ivset("(0,1]").boundary() == ivset("{0}", "{1}")

    # 十、主線：ℝ 裡「緊 ⇔ 有界閉」（定理 3.31）；閉 ⇔ 聚點集 ⊆ S；區間列用 IntervalSet 再算一次
    for r, _ in TOPO_ROWS:
        o_, c_, b_, _, k_ = (TOPO_BOARD[(r, ck)][0] == "yes" for ck, _ in TOPO_COLS)
        if r != "qrel":
            assert k_ == (c_ and b_), r
        else:
            assert c_ and b_ and not k_          # 在 ℚ 裡有界閉卻不緊（習題 3.42）
    for r, s in (("o01", "(0,1)"), ("c01", "[0,1]"), ("h01", "(0,1]"), ("R", "(-inf,inf)")):
        S = ivset(s)
        assert (TOPO_BOARD[(r, "open")][0] == "yes") == S.is_open() and (TOPO_BOARD[(r, "closed")][0] == "yes") == S.is_closed()
        assert (TOPO_BOARD[(r, "bounded")][0] == "yes") == S.is_bounded()
    cells = [c for s in ("A302", "A304", "A305", "A306", "A307", "A308") for c in TOPO_STAGES[s]]
    assert sorted(cells) == sorted(TOPO_BOARD) and len(cells) == len(set(cells)) == 50
    for code in ("A301", "A302", "A303", "A304", "A305", "A306", "A307", "A308"):
        card_values(code)
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "point_topology_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    assert S["norms"] == dict(nx="5", ny="sqrt(5)", dot="-5", nsum="2*sqrt(5)", ndiff="2*sqrt(10)", l1="7", linf="4")
    assert S["realset"]["o01"] == [True, False] and S["realset"]["c01"] == [False, True] and S["realset"]["h01"] == [False, False]
    assert S["small_closure"] == "[0, 3]" and S["small_boundary"] == "{0} ∪ {1} ∪ {3}" and S["small_ncomp"] == 2
    assert S["thm38_inter"] == "(1, 2)" and S["cover15_10"] == "(1/10, 1)" and S["union_closed_10"] == "[1/10, 1]"
    assert S["greedy_covers"] is True and S["Q_seq"] == ["[1/10, 1]", "[2/11, 1]", "[1/3, 1]", "[1/2, 1]", "[2/3, 1]", "{1}", "{}"]
    assert S["rel_half"] == "[0, 1/2)" and S["BS01"] == "[0, 1)"
    assert S["sin_counts"] == [c for _, _, c in SIN_TRACK] and S["liss_counts"] == [t[4] for t in LISS_TRACK]
    assert S["rational_ball"] == ["7/5", "1", "1/5"] and abs(S["rb_dist"] - R306["dist"]) < 1e-12
    assert S["disk_t"] == ["1", "5"]
    assert S["cantor_len"] == [str(Fr(2, 3) ** k) for k in range(7)] and S["quarter_base3"].startswith("0.02020202")
    assert S["ball_area"] == dict(l2="pi", l1="2", linf="4", ell4="1/2*pi")
    assert S["dprime"] == "5/6" and S["sqrt2_ceils"] == [str(v) for v in R308["ceils"]]
    assert S["boundary_h01"] == "{0} ∪ {1}"
    return True


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_topo：範數、區間代數、開集、開集的結構、閉集與聚點、二分法、Cantor 與有理球、覆蓋與緊、度量空間、主線全部驗證通過"
          + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_topo_sage.json）"))
