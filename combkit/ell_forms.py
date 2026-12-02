"""
ell_forms.py —— 有限域上的橢圓曲線（ellipart）的數學：E: y² = x³ + ax + b 在 F_p 上的點、點數與群結構、
Frobenius 跡 a_p 與 Sato–Tate 分佈、全部 (a, b) 的點數、實數曲線與加法、超奇異 2-同源圖（F_{p²}，模多項式 Φ₂）。

    legendre_table(p)               χ(t) = (t/p)，t = 0…p−1（0、1、−1）
    count(a, b, p)                  #E(F_p) = p + 1 + Σ_x χ(x³ + ax + b)
    count_all(p)                    全部 (a, b) 的 #E（奇異的是 0）：(p, p) 陣列
    points(a, b, p)                 仿射點 [(x, y)]
    add(P, Q, a, p)、mul(k, P, a, p)   群運算（None 是無窮遠點）
    structure(a, b, p)              群結構 (n1, n2)：E ≅ ℤ/n1 × ℤ/n2，n1 | n2（n1 = 1 是循環群）
    generator(a, b, p)              循環群的一個生成元（否則 None）
    ap_list(a, b, P)                p < P（不整除判別式、p ≥ 5）的 a_p = p + 1 − #E(F_p)
    real_curve(a, b, xlim, m)       y² = x³ + ax + b 的實數點（分支的折線）
    hurwitz(N)                      Hurwitz 類數 H(N)（約化二次型 b² − 4ac = −N 的個數，(a,0,a) 權 ½、(a,a,a) 權 ⅓）
    trace_hist(p)                   全部非奇異 (a, b) 的 a_p 次數；= (p − 1)/2 · H(4p − t²)（Deuring–Eichler）
    cyclic_walk(a, b, p)            循環群的 G, 2G, …, (N − 1)G
    multiples_Q(a, b, P, k)         ℚ 上 P 的 1P…kP（Fraction，精確）；add_R 是實數上的加法（float）
    supersingular_graph(p)          p ≡ 3 (mod 4)：F_{p²} 上超奇異 j 不變量的 2-同源圖：(j 的 list, 鄰接矩陣（含重數）)
    check()                         所有核對（含讀 data/ell_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（ellipart 的 12 張）
HERO = (1, 1, 1009)
GALLERY_P = 97
GALLERY = ((1, 1), (2, 3), (0, 1), (1, 0), (5, 7), (3, 4), (-1, 0), (0, 5), (7, 2), (11, 13), (4, 20), (-3, 3))
ALL_P = 101
ST_CURVE, ST_P = (-1, 1), 20000
CM_CURVE = (-1, 0)
STRIPS = (((-1, 1), "x^3-x+1"), ((1, 1), "x^3+x+1"), ((-4, 1), "x^3-4x+1"), ((-7, 10), "x^3-7x+10"),
          ((-1, 0), "x^3-x"), ((0, 1), "x^3+1"), ((0, -2), "x^3-2"), ((0, 17), "x^3+17"))
STRIP_N = 400
ORBIT = (3, 2, 127)                       # #E = 139（質數）
ADD_CURVE, ADD_P, ADD_Q = (-1, 1), (1, 1), (-1, 1)
HURWITZ_P = ALL_P
ISO_P = 431
ISO_PS = (83, 107, 131, 167, 191, 227, 263, 311, 347, 383, 431, 503)
REAL = ((-1, 0), (-1, 1), (0, 1), (-2, 2), (-3, 1), (1, 1), (-4, 0), (0, -2), (-2, 0.5), (-2, 1), (2, -1), (-1, 0.3))


def primes(n):
    s = np.ones(n, bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


@lru_cache(maxsize=None)
def legendre_table(p):
    t = np.full(p, -1, np.int64)
    t[0] = 0
    t[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1
    return t


def count(a, b, p):
    x = np.arange(p, dtype=np.int64)
    return int(p + 1 + legendre_table(p)[(x * x % p * x + a * x + b) % p].sum())


def count_all(p):
    x = np.arange(p, dtype=np.int64)
    chi = legendre_table(p)
    x3 = x * x % p * x % p
    out = np.zeros((p, p), np.int64)
    for a in range(p):
        base = (x3 + a * x) % p
        V = (base[None, :] + np.arange(p)[:, None]) % p          # 列 = b
        out[a] = p + 1 + chi[V].sum(1)
        disc = (4 * a ** 3 + 27 * np.arange(p) ** 2) % p
        out[a][disc == 0] = 0
    return out


def points(a, b, p):
    out = []
    for x in range(p):
        r = (x * x * x + a * x + b) % p
        for y in range(p):
            if y * y % p == r:
                out.append((x, y))
    return out


def add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def mul(k, P, a, p):
    R = None
    while k:
        if k & 1:
            R = add(R, P, a, p)
        P = add(P, P, a, p)
        k >>= 1
    return R


def _factor(n):
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def order(P, N, a, p):
    o = N
    for q in _factor(N):
        while o % q == 0 and mul(o // q, P, a, p) is None:
            o //= q
    return o


def structure(a, b, p):
    N = count(a, b, p)
    exp = 1
    for P in points(a, b, p):
        exp = math.lcm(exp, order(P, N, a, p))
        if exp == N:
            break
    return N // exp, exp


def generator(a, b, p):
    N = count(a, b, p)
    for P in points(a, b, p):
        if order(P, N, a, p) == N:
            return P
    return None


def ap_list(a, b, P):
    disc = -16 * (4 * a ** 3 + 27 * b ** 2)
    out = []
    for p in primes(P):
        p = int(p)
        if p < 5 or disc % p == 0:
            continue
        out.append((p, p + 1 - count(a % p, b % p, p)))
    return out


def hurwitz(N):
    from fractions import Fraction
    if N % 4 in (1, 2):
        return Fraction(0)
    h, a = Fraction(0), 1
    while 3 * a * a <= N:
        for b in range(-a, a + 1):
            if (b * b + N) % (4 * a):
                continue
            c = (b * b + N) // (4 * a)
            if c < a or (b < 0 and (-b == a or a == c)):
                continue
            h += Fraction(1, 2) if (b == 0 and a == c) else Fraction(1, 3) if a == b == c else 1
        a += 1
    return h


def trace_hist(p):
    C = count_all(p)
    T = int(2 * math.sqrt(p))
    return {t: int((C == p + 1 - t).sum()) for t in range(-T, T + 1)}


def cyclic_walk(a, b, p):
    G = generator(a, b, p)
    assert G is not None
    N = count(a, b, p)
    out, P = [], G
    for _ in range(N - 1):
        out.append(P)
        P = add(P, G, a, p)
    assert P is None
    return out


def add_Q(P, Q, a):
    from fractions import Fraction
    if P is None:
        return Q
    if Q is None:
        return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2 and y1 + y2 == 0:
        return None
    lam = (3 * x1 * x1 + a) / (2 * y1) if P == Q else (y2 - y1) / (x2 - x1)
    x3 = lam * lam - x1 - x2
    return (x3, lam * (x1 - x3) - y1)


def multiples_Q(a, b, P, k):
    from fractions import Fraction
    P = (Fraction(P[0]), Fraction(P[1]))
    out, R = [], None
    for _ in range(k):
        R = add_Q(R, P, a)
        out.append(R)
    return out


def add_R(P, Q, a):
    """實數上的加法（float）；同 add_Q。"""
    return add_Q(P, Q, a)


def real_curve(a, b, xlim=(-3.0, 3.0), m=2000):
    """實數點：f(x) = x³ + ax + b ≥ 0 的區間上 y = ±√f。回傳折線的 list（每個分支一條閉合或開放的曲線）。"""
    x = np.linspace(*xlim, m)
    f = x ** 3 + a * x + b
    ok = f >= 0
    out = []
    i = 0
    while i < m:
        if not ok[i]:
            i += 1
            continue
        j = i
        while j < m and ok[j]:
            j += 1
        xs = x[i:j]
        ys = np.sqrt(np.maximum(f[i:j], 0))
        # 把根附近補到 y = 0
        out.append(np.r_[np.c_[xs[::-1], -ys[::-1]], np.c_[xs, ys]])
        i = j
    return out


# ================================================================ F_{p²} 與 2-同源圖
PHI2 = {(3, 0): 1, (0, 3): 1, (2, 2): -1, (2, 1): 1488, (1, 2): 1488, (2, 0): -162000, (0, 2): -162000,
        (1, 1): 40773375, (1, 0): 8748000000, (0, 1): 8748000000, (0, 0): -157464000000000}


class Fp2:
    """F_p[i]/(i² + 1)（p ≡ 3 mod 4）；元素是 (u, v) = u + v i，向量化用 numpy 陣列。"""
    def __init__(self, p):
        assert p % 4 == 3
        self.p = p

    def mul(self, x, y):
        p = self.p
        return ((x[0] * y[0] - x[1] * y[1]) % p, (x[0] * y[1] + x[1] * y[0]) % p)

    def add(self, x, y):
        return ((x[0] + y[0]) % self.p, (x[1] + y[1]) % self.p)

    def const(self, c):
        return (c % self.p, 0)


def _poly_in_Y(F, j):
    """Φ₂(j, Y) 的係數（Y 的 0…3 次）在 F_{p²} 裡。"""
    co = [(0, 0)] * 4
    jp = [(1, 0)]
    for _ in range(3):
        jp.append(F.mul(jp[-1], j))
    for (i, k), c in PHI2.items():
        t = F.mul(jp[i], F.const(c))
        co[k] = F.add(co[k], t)
    return co


def _roots(F, co):
    p = F.p
    U, V = np.meshgrid(np.arange(p, dtype=np.int64), np.arange(p, dtype=np.int64), indexing="ij")
    U, V = U.ravel(), V.ravel()
    Y = (U, V)
    val = (np.full(U.shape, co[3][0]), np.full(U.shape, co[3][1]))
    for k in (2, 1, 0):
        val = F.mul(val, Y)
        val = F.add(val, (np.full(U.shape, co[k][0]), np.full(U.shape, co[k][1])))
    idx = np.nonzero((val[0] == 0) & (val[1] == 0))[0]
    return [(int(U[i]), int(V[i])) for i in idx]


def _deriv(co):
    return [co[1], (2 * co[2][0], 2 * co[2][1]), (3 * co[3][0], 3 * co[3][1]), (0, 0)]


def _eval(F, co, y):
    v = co[3]
    for k in (2, 1, 0):
        v = F.add(F.mul(v, y), co[k])
    return v


def supersingular_graph(p):
    F = Fp2(p)
    start = (1728 % p, 0)
    seen = {start: 0}
    order_ = [start]
    nbrs = {}
    k = 0
    while k < len(order_):
        j = order_[k]
        co = _poly_in_Y(F, j)
        rs = _roots(F, co)
        lst = []
        for r in rs:
            m = 1
            d1 = _deriv(co)
            if _eval(F, d1, r) == (0, 0):
                m = 2
                d2 = _deriv(d1)
                if _eval(F, d2, (r[0] % p, r[1] % p)) == (0, 0):
                    m = 3
            lst += [r] * m
        nbrs[j] = lst
        for r in lst:
            if r not in seen:
                seen[r] = len(order_)
                order_.append(r)
        k += 1
    n = len(order_)
    A = np.zeros((n, n), int)
    for j, lst in nbrs.items():
        for r in lst:
            A[seen[j], seen[r]] += 1
    return order_, A


def supersingular_count(p):
    """Eichler：p ≡ 3 (mod 4) 時超奇異 j 的個數 = ⌊p/12⌋ + {0, 1, 1, 2}[p mod 12 ∈ {1, 5, 7, 11}]。"""
    return p // 12 + {1: 0, 5: 1, 7: 1, 11: 2}[p % 12]


# ================================================================ 核對
def _sage():
    p = DATA / "ell_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/ell_forms_sage.json missing"
    g = 0
    for key, v in S["curves"].items():
        a, b, p = map(int, key.split(","))
        assert count(a % p, b % p, p) == v["order"], key
        n1, n2 = structure(a % p, b % p, p)
        assert sorted([n1, n2]) == sorted(v["inv"] + [1] * (2 - len(v["inv"]))), (key, (n1, n2), v["inv"])
    C = count_all(ALL_P)
    assert np.array_equal(C, np.array(S["all"])), "count_all"
    g += 1
    for key, lst in S["aplist"].items():
        a, b = map(int, key.split(","))
        mine = dict(ap_list(a, b, S["ap_bound"]))
        for p, ap in lst:
            if p in mine:
                assert mine[p] == ap, (key, p, mine[p], ap)
    g += 1
    for p, v in S["iso"].items():
        js, A = supersingular_graph(int(p))
        assert len(js) == v["n"] == supersingular_count(int(p)), p
        assert (A.sum(1) == 3).all()
        assert sorted(np.round(np.linalg.eigvals(A).real, 6).tolist()) == sorted(np.round(v["eig"], 6).tolist()), p
    g += 1
    for N, h in S["hurwitz"].items():
        assert str(hurwitz(int(N))) == h, (N, hurwitz(int(N)), h)
    from fractions import Fraction
    a, b = ADD_CURVE
    xs = [str(R[0]) for R in multiples_Q(a, b, ADD_P, 8)]
    assert xs == S["mult"]["x"], (xs, S["mult"]["x"])
    g += 1
    # Deuring–Eichler：#{(a, b) : a_p = t} = (p − 1)/2 · H(4p − t²)
    p = HURWITZ_P
    for t, n in trace_hist(p).items():
        assert Fraction(n) == Fraction(p - 1, 2) * hurwitz(4 * p - t * t), (t, n)
    assert sum(trace_hist(p).values()) == p * p - p
    W = cyclic_walk(*ORBIT)
    assert len(set(W)) == len(W) == count(*ORBIT) - 1
    # 第二種算法：Hasse 界、群的階 = 點數、加法結合律（隨機三點）
    rng = np.random.default_rng(1)
    for a, b in GALLERY:
        p = GALLERY_P
        N = count(a % p, b % p, p)
        assert abs(N - p - 1) <= 2 * math.sqrt(p)
        pts = points(a % p, b % p, p)
        assert len(pts) + 1 == N
        for _ in range(5):
            P, Q, R = (pts[i] for i in rng.integers(0, len(pts), 3))
            A_ = a % p
            assert add(add(P, Q, A_, p), R, A_, p) == add(P, add(Q, R, A_, p), A_, p)
    g += 1
    print(f"ell_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
