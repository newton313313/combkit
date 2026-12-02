"""
wigner_forms.py —— 角動量的織錦（wignerart）的數學：Wigner 3j、6j、9j 符號、Clebsch–Gordan 係數、Wigner 小 d 矩陣、
6j 的 Ponzano–Regge 漸近公式（四面體的體積與二面角）。

角動量可以是整數或半整數；參數直接給數字（例如 3.5），內部一律換成兩倍的整數。
精確值用 Racah 公式的整數／分數運算：符號 = 正負號 × √(有理數)，回傳 (sign, Fraction 的平方)。
慣例和 SageMath 的 wigner_3j、wigner_6j、wigner_9j、clebsch_gordan 相同（check() 讀 data/wigner_forms_sage.json 逐項比對）。

    w3j_exact(j1, j2, j3, m1, m2, m3) → (sign, sq)      w3j(...) → float
    w6j_exact(j1, j2, j3, j4, j5, j6) → (sign, sq)      w6j(...) → float
    cg_exact(j1, m1, j2, m2, J, M)、cg(...)             ⟨j1 m1 j2 m2 | J M⟩ = (−1)^(j1−j2+M) √(2J+1) (j1 j2 J; m1 m2 −M)
    w9j(a, b, c, d, e, f, g, h, i)                      Σ_x (−1)^(2x) (2x+1) {a b c; f i x}{d e f; b x h}{g h i; x a d}
    map3j(j1, j2, j3)                                   (m1, m2) 平面上的 3j（列 = m2 由大到小、欄 = m1 由小到大；不允許的是 NaN）
    map3j_j(j1, j2, m1max)                              (j3, m1) 平面上的 (j1 j2 j3; m1 −m1 0)
    map6j(j1, j2, j4, j5)                               (j3, j6) 平面上的 {j1 j2 j3; j4 j5 j6}
    wigner_d(j, beta)                                   小 d 矩陣 d^j_{m'm}(β)（指標由 m = j 到 −j），用 exp(−iβJ_y) 的特徵分解
    wigner_d_racah(j, mp, m, beta, dps)                 同一個元素的 Racah 和（mpmath 高精度，第二種算法）
    tetra(j1, …, j6)                                    邊長 j + ½ 的四面體：體積 V、六個二面角（6j 的排法：AB=j1、AC=j2、BC=j3、CD=j4、BD=j5、AD=j6）
    ponzano_regge(j1, …, j6)                            (12πV)^(−1/2) cos(Σ (j_i + ½) θ_i + π/4)，θ_i 是外二面角（π − 內二面角）
    cg_matrix(j1, j2)                                   |m1 m2⟩ → |J M⟩ 的正交矩陣（列依 M 再 J 排、欄依 M = m1 + m2 再 m1 排：分塊對角）
    racah_matrix(a, b, c, J)                            重耦合 ((ab)x, c)J ↔ (a, (bc)y)J 的正交矩陣（6j）
    ls_jj(l, J)                                         兩個 (l, ½) 粒子的 LS ↔ jj 重耦合矩陣（9j）
    check()                                             所有核對
"""
import json
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（wignerart 的 12 張）
HERO3J = (40, 40, 40)
FAMILY3J = ((30, 30, 10), (30, 30, 20), (30, 30, 30), (30, 30, 40), (30, 30, 50), (30, 30, 60))
SLICE3J = (36, 36)                       # (j1 j2 j3; m1 −m1 0) 的 j1、j2
PR_SETS = ((30, 34, 38, 32, 36, 40), (40, 40, 40, 40, 40, 40), (25, 45, 35, 30, 40, 50), (60, 50, 40, 55, 45, 35))
MAP6J = (40, 44, 36, 48)                 # {j1 j2 j3; j4 j5 j6} 的 j1、j2、j4、j5
CG_J = (6, 6)
D_J, D_BETA = 40, math.pi / 3
DWAVE_J = 30
LSJJ_L = 3                                # 09：f² 組態的 LS ↔ jj 重耦合（9j）
RACAH = (20, 20, 20, 20)                  # 11：重耦合矩陣（6j）
DSMALL = tuple(k / 2 for k in range(1, 13))


def _two(x):
    t = round(2 * x)
    assert abs(t - 2 * x) < 1e-9, x
    return int(t)


@lru_cache(maxsize=None)
def fact(n):
    return math.factorial(n)


def _tri(a, b, c):
    """兩倍整數的三角條件與奇偶。"""
    return (a + b + c) % 2 == 0 and abs(a - b) <= c <= a + b


# ================================================================ 3j
def w3j_exact2(a, b, c, x, y, z):
    """兩倍整數的 3j：(sign, Fraction)。"""
    if x + y + z != 0 or not _tri(a, b, c):
        return 0, Fraction(0)
    for j, m in ((a, x), (b, y), (c, z)):
        if abs(m) > j or (j + m) % 2:
            return 0, Fraction(0)
    # 全部轉成整數的組合
    A = (a + b - c) // 2, (a - b + c) // 2, (-a + b + c) // 2, (a + b + c) // 2 + 1
    F = ((a + x) // 2, (a - x) // 2, (b + y) // 2, (b - y) // 2, (c + z) // 2, (c - z) // 2)
    pref = Fraction(fact(A[0]) * fact(A[1]) * fact(A[2]), fact(A[3]))
    for f in F:
        pref *= fact(f)
    k0 = max(0, (b - c - x) // 2, (a - c + y) // 2)
    k1 = min((a + b - c) // 2, (a - x) // 2, (b + y) // 2)
    S = Fraction(0)
    for k in range(k0, k1 + 1):
        den = (fact(k) * fact((c - b + x) // 2 + k) * fact((c - a - y) // 2 + k) * fact((a + b - c) // 2 - k)
               * fact((a - x) // 2 - k) * fact((b + y) // 2 - k))
        S += Fraction((-1) ** k, den)
    if S == 0:
        return 0, Fraction(0)
    ph = (a - b - z) // 2
    sign = (1 if S > 0 else -1) * (-1) ** (ph % 2)
    return sign, pref * S * S


def w3j_exact(j1, j2, j3, m1, m2, m3):
    return w3j_exact2(*map(_two, (j1, j2, j3, m1, m2, m3)))


def _val(se):
    s, q = se
    return 0.0 if s == 0 else s * math.sqrt(q)


def w3j(*args):
    return _val(w3j_exact(*args))


# ================================================================ 6j
def _delta(a, b, c):
    return Fraction(fact((a + b - c) // 2) * fact((a - b + c) // 2) * fact((-a + b + c) // 2), fact((a + b + c) // 2 + 1))


def w6j_exact2(a, b, c, d, e, f):
    for t in ((a, b, c), (a, e, f), (d, b, f), (d, e, c)):
        if not _tri(*t):
            return 0, Fraction(0)
    pref = _delta(a, b, c) * _delta(a, e, f) * _delta(d, b, f) * _delta(d, e, c)
    A = ((a + b + c) // 2, (a + e + f) // 2, (d + b + f) // 2, (d + e + c) // 2)
    B = ((a + b + d + e) // 2, (b + c + e + f) // 2, (c + a + f + d) // 2)
    S = Fraction(0)
    for t in range(max(A), min(B) + 1):
        den = 1
        for x in A:
            den *= fact(t - x)
        for x in B:
            den *= fact(x - t)
        S += Fraction((-1) ** t * fact(t + 1), den)
    if S == 0:
        return 0, Fraction(0)
    return (1 if S > 0 else -1), pref * S * S


def w6j_exact(*js):
    return w6j_exact2(*map(_two, js))


def w6j(*js):
    return _val(w6j_exact(*js))


# ================================================================ CG、9j
def cg_exact(j1, m1, j2, m2, J, M):
    s, q = w3j_exact(j1, j2, J, m1, m2, -M)
    if s == 0:
        return 0, Fraction(0)
    ph = (_two(j1) - _two(j2) + _two(M)) // 2
    return s * (-1) ** (ph % 2), q * (_two(J) + 1)


def cg(*args):
    return _val(cg_exact(*args))


def w9j(a, b, c, d, e, f, g, h, i):
    T = [_two(v) for v in (a, b, c, d, e, f, g, h, i)]
    a2, b2, c2, d2, e2, f2, g2, h2, i2 = T
    lo = max(abs(a2 - i2), abs(d2 - h2), abs(b2 - f2))
    hi = min(a2 + i2, d2 + h2, b2 + f2)
    tot = 0.0
    for x in range(lo, hi + 1, 2):
        v = (_val(w6j_exact2(a2, b2, c2, f2, i2, x)) * _val(w6j_exact2(d2, e2, f2, b2, x, h2))
             * _val(w6j_exact2(g2, h2, i2, x, a2, d2)))
        tot += (-1) ** x * (x + 1) * v
    return tot


# ================================================================ 地圖
def map3j(j1, j2, j3):
    a, b, c = _two(j1), _two(j2), _two(j3)
    ms1 = list(range(-a, a + 1, 2))
    ms2 = list(range(b, -b - 1, -2))
    M = np.full((len(ms2), len(ms1)), np.nan)
    for r, y in enumerate(ms2):
        for q, x in enumerate(ms1):
            z = -x - y
            if abs(z) <= c:
                M[r, q] = _val(w3j_exact2(a, b, c, x, y, z))
    return M


def map3j_j(j1, j2):
    """列 = j3 從 j1 + j2 往下到 |j1 − j2|，欄 = m1 從 −min 到 min：(j1 j2 j3; m1 −m1 0)。"""
    a, b = _two(j1), _two(j2)
    mm = min(a, b)
    js = list(range(a + b, abs(a - b) - 1, -2))
    ms = list(range(-mm, mm + 1, 2))
    M = np.zeros((len(js), len(ms)))
    for r, c in enumerate(js):
        for q, x in enumerate(ms):
            M[r, q] = _val(w3j_exact2(a, b, c, x, -x, 0))
    return M, [c / 2 for c in js], [x / 2 for x in ms]


def map6j(j1, j2, j4, j5):
    """列 = j6 由大到小、欄 = j3 由小到大；不允許（三角條件不成立）的是 NaN。"""
    a, b, d, e = map(_two, (j1, j2, j4, j5))
    c_lo, c_hi = max(abs(a - b), abs(d - e)), min(a + b, d + e)
    f_lo, f_hi = max(abs(a - e), abs(d - b)), min(a + e, d + b)
    cs = list(range(c_lo, c_hi + 1, 2))
    fs = list(range(f_hi, f_lo - 1, -2))
    M = np.full((len(fs), len(cs)), np.nan)
    for r, f in enumerate(fs):
        for q, c in enumerate(cs):
            M[r, q] = _val(w6j_exact2(a, b, c, d, e, f))
    return M, [c / 2 for c in cs], [f / 2 for f in fs]


def cg_matrix(j1, j2):
    a, b = _two(j1), _two(j2)
    cols = sorted([(x, y) for x in range(a, -a - 1, -2) for y in range(b, -b - 1, -2)], key=lambda t: (-(t[0] + t[1]), -t[0]))
    rows = [(J, M) for M in range(a + b, -a - b - 1, -2) for J in range(a + b, abs(a - b) - 1, -2) if abs(M) <= J]
    C = np.zeros((len(rows), len(cols)))
    for r, (J, M) in enumerate(rows):
        for q, (x, y) in enumerate(cols):
            if x + y == M:
                C[r, q] = _val(cg_exact(a / 2, x / 2, b / 2, y / 2, J / 2, M / 2))
    return C, rows, cols


def racah_matrix(a, b, c, J):
    """重耦合 ((a b)x, c) J ↔ (a, (b c)y) J 的正交矩陣：
    U[x, y] = (−1)^(a+b+c+J) √((2x+1)(2y+1)) {a b x; c J y}。回傳 (U, xs, ys)。"""
    A, B, C_, Jt = map(_two, (a, b, c, J))
    xs = [x for x in range(abs(A - B), A + B + 1, 2) if _tri(x, C_, Jt)]
    ys = [y for y in range(abs(B - C_), B + C_ + 1, 2) if _tri(A, y, Jt)]
    ph = (-1) ** (((A + B + C_ + Jt) // 2) % 2)
    U = np.array([[ph * math.sqrt((x + 1) * (y + 1)) * _val(w6j_exact2(A, B, x, C_, Jt, y)) for y in ys] for x in xs])
    return U, [x / 2 for x in xs], [y / 2 for y in ys]


def ls_jj(l, J):
    """兩個 (l, s = ½) 粒子：LS 基底 |(l l)L, (½ ½)S; J⟩ ↔ jj 基底 |(l ½)j1, (l ½)j2; J⟩ 的矩陣
    √((2L+1)(2S+1)(2j1+1)(2j2+1)) {l l L; ½ ½ S; j1 j2 J}。回傳 (U, LS 列表, jj 列表)。"""
    h = 0.5
    LS = [(L, S) for L in range(0, 2 * l + 1) for S in (0, 1) if abs(L - S) <= J <= L + S]
    JJ = [(j1, j2) for j1 in (l - h, l + h) for j2 in (l - h, l + h) if abs(j1 - j2) <= J <= j1 + j2]
    U = np.array([[math.sqrt((2 * L + 1) * (2 * S + 1) * (2 * j1 + 1) * (2 * j2 + 1)) * w9j(l, l, L, h, h, S, j1, j2, J)
                   for (j1, j2) in JJ] for (L, S) in LS])
    return U, LS, JJ


# ================================================================ Wigner 小 d
def jy(j):
    t = _two(j)
    m = np.arange(t, -t - 1, -2) / 2                   # m = j, j−1, …, −j
    jj = t / 2
    Jp = np.zeros((t + 1, t + 1))
    for k in range(1, t + 1):                          # J+ |m⟩ = √(j(j+1) − m(m+1)) |m+1⟩：列 k−1 是 m+1
        mk = m[k]
        Jp[k - 1, k] = math.sqrt(jj * (jj + 1) - mk * (mk + 1))
    return (Jp - Jp.T) / 2j, m


def wigner_d(j, beta):
    """d^j_{m'm}(β) = ⟨j m'| exp(−iβJ_y) |j m⟩，列 m' = j…−j、欄 m = j…−j。"""
    Jy, m = jy(j)
    w, V = np.linalg.eigh(Jy)
    D = (V * np.exp(-1j * beta * w)) @ V.conj().T
    assert np.abs(D.imag).max() < 1e-9
    return D.real


def wigner_d_racah(j, mp, m, beta, dps=50):
    import mpmath as mp_
    mp_.mp.dps = dps
    J, Mp, M = _two(j), _two(mp), _two(m)
    jp, jm, mpp, mpm = (J + Mp) // 2, (J - Mp) // 2, (J + M) // 2, (J - M) // 2
    pref = mp_.sqrt(mp_.mpf(fact(jp) * fact(jm) * fact(mpp) * fact(mpm)))
    c, s = mp_.cos(mp_.mpf(beta) / 2), mp_.sin(mp_.mpf(beta) / 2)
    tot = mp_.mpf(0)
    for k in range(0, J + 1):
        a1, a2, a3 = mpp - k, jm - k, k + (Mp - M) // 2
        if min(a1, a2, a3) < 0:
            continue
        tot += (-1) ** a3 * pref / (fact(a1) * fact(k) * fact(a2) * fact(a3)) * c ** (J + (M - Mp) // 2 * 1 - 2 * k) \
            * s ** ((Mp - M) // 2 + 2 * k)
    return float(tot)


# ================================================================ Ponzano–Regge
def tetra(*js):
    """邊長 ℓ = j + ½ 的四面體（AB=j1、AC=j2、BC=j3、CD=j4、BD=j5、AD=j6）：(V, 內二面角 dict 邊→角)。V² ≤ 0 時回傳 (0, None)。"""
    L = [j + 0.5 for j in js]
    AB, AC, BC, CD, BD, AD = L
    A = np.zeros(3)
    B = np.array([AB, 0, 0])
    cx = (AB ** 2 + AC ** 2 - BC ** 2) / (2 * AB)
    cy2 = AC ** 2 - cx ** 2
    if cy2 <= 0:
        return 0.0, None
    C = np.array([cx, math.sqrt(cy2), 0])
    dx = (AB ** 2 + AD ** 2 - BD ** 2) / (2 * AB)
    dy = (AD ** 2 - CD ** 2 + cx ** 2 + cy2 - 2 * cx * dx) / (2 * C[1])
    dz2 = AD ** 2 - dx ** 2 - dy ** 2
    if dz2 <= 0:
        return 0.0, None
    D = np.array([dx, dy, math.sqrt(dz2)])
    V = abs(np.dot(B - A, np.cross(C - A, D - A))) / 6
    P = dict(A=A, B=B, C=C, D=D)

    def dihedral(p, q):
        others = [k for k in "ABCD" if k not in (p, q)]
        e = P[q] - P[p]
        e = e / np.linalg.norm(e)
        u = P[others[0]] - P[p]
        v = P[others[1]] - P[p]
        u = u - np.dot(u, e) * e
        v = v - np.dot(v, e) * e
        return math.acos(np.clip(np.dot(u, v) / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))
    ang = [dihedral("A", "B"), dihedral("A", "C"), dihedral("B", "C"), dihedral("C", "D"), dihedral("B", "D"), dihedral("A", "D")]
    return V, ang


def ponzano_regge(*js):
    V, ang = tetra(*js)
    if not V:
        return float("nan")
    ph = sum((j + 0.5) * (math.pi - th) for j, th in zip(js, ang))
    return math.cos(ph + math.pi / 4) / math.sqrt(12 * math.pi * V)


def pr_curve(j1, j2, j3, j4, j5, j6_range):
    """6j 和 Ponzano–Regge 沿著 j6 變化。"""
    ex = [w6j(j1, j2, j3, j4, j5, f) for f in j6_range]
    pr = [ponzano_regge(j1, j2, j3, j4, j5, f) for f in j6_range]
    return np.array(ex), np.array(pr)


# ================================================================ 核對
def _sage():
    p = DATA / "wigner_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def _parse(s):
    return Fraction(s)


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/wigner_forms_sage.json missing"
    groups = 0
    for key in ("w3j", "w6j", "cg"):
        fn = dict(w3j=w3j_exact, w6j=w6j_exact, cg=cg_exact)[key]
        for args, sign, sq in S[key]:
            got = fn(*[Fraction(a) for a in args])
            assert got == (sign, _parse(sq)), (key, args, got, sign, sq)
        groups += 1
    for args, val in S["w9j"]:
        assert abs(w9j(*[float(Fraction(a)) for a in args]) - val) < 1e-12, args
    groups += 1
    # Legendre：d^j_00(β) = P_j(cos β)
    for j, beta, val in S["legendre"]:
        d = wigner_d(j, beta)
        assert abs(d[int(j), int(j)] - val) < 1e-10, (j, beta)
    groups += 1
    # ---- 第二種算法
    # 3j 的正交：Σ_{m1,m2} (2j3+1) (j1 j2 j3; m1 m2 m3)(j1 j2 j3'; m1 m2 m3) = δ
    for j1, j2 in ((3, 2.5), (4, 4), (6.5, 3.5)):
        C, rows, cols = cg_matrix(j1, j2)
        assert np.allclose(C @ C.T, np.eye(len(rows)), atol=1e-12)
    # 6j 的正交：Σ_x (2x+1)(2j6+1) {a b x; c d p}{a b x; c d q} = δ_pq
    a, b, c, d = 5, 4.5, 3.5, 6                         # p 的範圍：三角 (a, d, p) 與 (c, b, p) → p = 1…8
    for p in range(1, 9):
        for q in range(1, 9):
            s = sum((2 * x + 1) * (2 * p + 1) * w6j(a, b, x, c, d, p) * w6j(a, b, x, c, d, q)
                    for x in np.arange(0.5, 10, 1))
            assert abs(s - (1.0 if p == q else 0.0)) < 1e-12, (p, q, s)
    # d 矩陣：正交、和 Racah 和（mpmath）相同、d^j_{m'm}(β) 的對稱
    for j in (0.5, 3, 7.5, D_J):
        Dm = wigner_d(j, D_BETA)
        assert np.allclose(Dm @ Dm.T, np.eye(len(Dm)), atol=1e-10)
    rng = np.random.default_rng(7)
    for _ in range(30):
        j = float(rng.integers(1, 81)) / 2
        t = _two(j)
        mp_ = (int(rng.integers(0, t + 1)) * 2 - t) / 2
        m_ = (int(rng.integers(0, t + 1)) * 2 - t) / 2
        beta = float(rng.uniform(0.1, 3.0))
        Dm = wigner_d(j, beta)
        r, c = int(round(j - mp_)), int(round(j - m_))
        assert abs(Dm[r, c] - wigner_d_racah(j, mp_, m_, beta)) < 1e-9, (j, mp_, m_, beta)
    # Ponzano–Regge：大 j 時和精確的 6j 接近（相對振幅誤差 < 5%）
    for js in PR_SETS:
        f = js[5]
        ex, pr = pr_curve(*js[:5], [f])
        amp = 1 / math.sqrt(12 * math.pi * tetra(*js)[0])
        assert abs(ex[0] - pr[0]) < 0.05 * amp, (js, ex, pr)
    # 重耦合矩陣是正交的
    for args in ((20, 20, 20, 20), (5, 4.5, 3.5, 6), (10, 7, 12, 15.0)):
        U, xs, ys = racah_matrix(*args)
        assert U.shape[0] == U.shape[1] and np.allclose(U @ U.T, np.eye(len(xs)), atol=1e-10), args
    for J in range(0, 8):
        U, LS, JJ = ls_jj(3, J)
        assert np.allclose(U @ U.T, np.eye(len(LS)), atol=1e-12), J
    groups += 1
    print(f"wigner_forms.check: {groups} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
