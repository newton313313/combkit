"""
class_forms.py —— 類數與二次型（classart）的數學：正定二元二次型的約化、類數、類群（Gauss 合成）、種、
Conway 的 topograph、不定型的循環（√d 的連分數）、三平方和、Heegner 點的軌道、表示質數的類。

記號：二次型 (a, b, c) = ax² + bxy + cy²，判別式 Δ = b² − 4ac。正定時寫 Δ = −D（D > 0，D ≡ 0, 3 mod 4）。
約化（正定）：|b| ≤ a ≤ c，且 |b| = a 或 a = c 時 b ≥ 0。h(−D) 是原始（gcd(a, b, c) = 1）約化型的個數。

    class_numbers(N)            h(−D)，D = 1…N 一次算完（逐 (a, b) 列出 c，向量化）；不是判別式的位置是 0
    fundamental(N)              −D 是基本判別式的遮罩（D ≡ 3 mod 4 無平方因子，或 D = 4m、m ≡ 1, 2 mod 4 無平方因子）
    omega(N)                    D 的相異質因數個數；基本判別式的種數 = 2^(ω − 1)
    reduced_forms(D)            −D 的原始約化型（依 a、b 排序）
    reduce_form(f)              正定型的約化
    compose(f, g)               Gauss 合成（Cohen 演算法 5.4.7），結果已約化
    class_group(D)              (約化型的串列, 乘法表 T[i][j])；單位元是第 0 個（主型）
    invariants(D)               類群的不變因子 [n1, n2, …]（n1 | n2 | …）：由「被 p^k 消滅的元素個數」算出
    cayley_layout(D)            類群畫成環面格（循環分解的生成元）：每個型的格子座標
    small_class_lists(H)        h = 1…H 的全部基本判別式（D ≤ CLASS_N 內；Watkins 證明這些就是全部）
    idoneal()                   Euler 的 idoneal 數：−4n 的類群是 (ℤ/2)^r（每個種只有一類）；n ≤ CLASS_N/4 全部
    topograph(f, depth)         Conway 的 topograph：Farey 樹每個區域（原始向量 (p, q)）的值 f(p, q)、樹的邊、河
    cf_period(d)                √d 的連分數週期長（= 不定型 x² − dy² 的約化循環長）
    r3(N)                       r₃(n)：n = x² + y² + z² 的整數解個數（FFT 卷積）
    hurwitz12(N)                12·H(n)（Hurwitz 類數乘 12，整數）：Σ_{f² | n} h(−n/f²)·12/(w/2)
    duke_points(D)              −D 的約化型的 CM 點 τ = (−b + i√D)/(2a) 畫在 (x, u = 1/y)：雙曲面積 dx dy/y² = dx du，
                                基本區域 F 變成 |x| ≤ ½、0 < u ≤ 1/√(1 − x²)（面積 π/3）；Duke（1988）：D → ∞ 時均勻分布
    heegner_orbit(D, rmax)      −D 的全部型 (a, b, c) 對應的點 τ = (−b + i√D)/(2a) 落在圓盤 |w| < rmax 內的，連同所屬的類
    prime_classes(D, N)         p < N、(−D/p) = 1 的質數由哪一類（連同反類）表示
    cohen_lenstra(p)            Cohen–Lenstra 預測：p | h 的機率 1 − ∏_{k ≥ 1}(1 − p^(−k))
    sage_input()                寫出 Sage 對照腳本要的輸入
    check()                     所有核對（含讀 data/class_forms_sage.json，SageMath 10.9／PARI 算的）
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（classart 的 12 張）
CLASS_N = 1_000_000             # 類數算到 D ≤ 10⁶
CM_N = 6000                     # 基本區域裡的 CM 點：D ≤ 6000 的全部約化型
SMALL_H = 16                    # h = 1…16 的判別式清單
WATKINS = {1: (9, 163), 2: (18, 427), 3: (16, 907), 4: (54, 1555), 5: (25, 2683), 6: (51, 3763), 7: (31, 5923),
           8: (131, 6307), 9: (34, 10627), 10: (87, 13843), 11: (41, 15667), 12: (206, 17803), 13: (37, 20563),
           14: (95, 30067), 15: (68, 34483), 16: (322, 31243)}      # Watkins (2004) 表一：(個數, 最大的 |D|)
GROUPS = (23, 47, 71, 199, 260, 420, 4027, 2379, 1140, 3299, 12451, 5460)
TOPO = (((1, 0, 1), "x^2+y^2"), ((1, 1, 1), "x^2+xy+y^2"), ((2, 1, 3), "2x^2+xy+3y^2"), ((1, 0, -2), "x^2-2y^2"),
        ((1, 1, -1), "x^2+xy-y^2"), ((3, 0, -7), "3x^2-7y^2"))
PERIOD_N = 100_000              # √d 的連分數週期，d ≤ 10⁵
R3_N = 200_000                  # 三平方和到 2·10⁵
ORBIT_D = (3, 4, 7, 15, 20, 23, 31, 39, 47, 56)
DUKE_D = (1055, 10919, 104711, 960671)          # 各區間裡 h 最大的基本判別式：h = 36、156、555、1868
PRIME_D = (20, 23, 56, 47, 87, 71, 104, 199)
PRIME_N = 30_000
CL_P = (3, 5, 7, 11, 13)


# ================================================================ 類數（全部 D ≤ N）
@lru_cache(maxsize=None)
def class_numbers(N=CLASS_N):
    """h[D]（int32，長度 N + 1）。對每個 a ≤ √(N/3) 一次處理全部 b ∈ [−a, a] 與 c ∈ [a, (N + b²)/(4a)]。"""
    h = np.zeros(N + 1, np.int64)
    amax = int(math.isqrt(N // 3)) + 1
    for a in range(1, amax + 1):
        cmax = (N + a * a) // (4 * a)
        if cmax < a:
            break
        c = np.arange(a, cmax + 1, dtype=np.int64)
        chunk = []
        for b in range(-a + 1, a + 1):
            if b < 0:
                cc = c[1:]                            # a = c 時要 b ≥ 0；|b| = a 時只有 b = a
            else:
                cc = c
            D = 4 * a * cc - b * b
            ok = D <= N
            g = math.gcd(a, abs(b))
            if g > 1:
                ok &= np.gcd(cc, g) == 1
            chunk.append(D[ok])
        h += np.bincount(np.concatenate(chunk), minlength=N + 1)[:N + 1]
    return h.astype(np.int32)


@lru_cache(maxsize=None)
def squarefree(N=CLASS_N):
    sf = np.ones(N + 1, bool)
    sf[0] = False
    for p in range(2, math.isqrt(N) + 1):
        sf[p * p::p * p] = False
    return sf


@lru_cache(maxsize=None)
def fundamental(N=CLASS_N):
    sf = squarefree(N)
    D = np.arange(N + 1)
    f = (D % 4 == 3) & sf
    m = D // 4
    f |= (D % 4 == 0) & np.isin(m % 4, (1, 2)) & sf[m]
    f[:3] = False
    return f


@lru_cache(maxsize=None)
def omega(N=CLASS_N):
    w = np.zeros(N + 1, np.int8)
    isp = np.ones(N + 1, bool)
    isp[:2] = False
    for p in range(2, N + 1):
        if isp[p]:
            isp[p * p::p] = False
            w[p::p] += 1
    return w


def primes(N):
    s = np.ones(N + 1, bool)
    s[:2] = False
    for p in range(2, math.isqrt(N) + 1):
        if s[p]:
            s[p * p::p] = False
    return np.flatnonzero(s)


# ================================================================ 型、約化、合成
def disc(f):
    a, b, c = f
    return b * b - 4 * a * c


def reduce_form(f):
    """正定型 → 約化型（Gauss 的約化：b 移到 (−a, a]，a > c 時交換）。"""
    a, b, c = f
    assert a > 0 and b * b - 4 * a * c < 0
    while True:
        if b > a or b <= -a:                        # b → b − 2ka，使 −a < b ≤ a
            k = (a - b) // (2 * a)
            c = a * k * k + b * k + c
            b = b + 2 * a * k
        if a > c:
            a, b, c = c, -b, a
            continue
        if a == c and b < 0:
            b = -b
        return (a, b, c)


def _xgcd(a, b):
    x0, x1, y0, y1 = 1, 0, 0, 1
    while b:
        q, a, b = a // b, b, a % b
        x0, x1 = x1, x0 - q * x1
        y0, y1 = y1, y0 - q * y1
    return a, x0, y0                                 # a = x0·a_orig + y0·b_orig


def compose(f1, f2):
    """Cohen《A Course in Computational Algebraic Number Theory》演算法 5.4.7（同判別式的原始型）。"""
    if f1[0] > f2[0]:
        f1, f2 = f2, f1
    a1, b1, c1 = f1
    a2, b2, c2 = f2
    D = disc(f1)
    assert disc(f2) == D
    s = (b1 + b2) // 2
    n = b2 - s
    if a1 % a2 == 0:
        y1, d = 0, a2
    else:
        d, u, v = _xgcd(a2, a1)
        y1 = u
    if s % d == 0:
        y2, x2, d1 = -1, 0, d
    else:
        d1, u, v = _xgcd(s, d)
        x2, y2 = u, -v
    v1, v2 = a1 // d1, a2 // d1
    r = (y1 * y2 * n - x2 * c2) % v1
    b3 = b2 + 2 * v2 * r
    a3 = v1 * v2
    c3 = (b3 * b3 - D) // (4 * a3)
    assert (b3 * b3 - D) % (4 * a3) == 0
    return reduce_form((a3, b3, c3))


def inverse(f):
    a, b, c = f
    return reduce_form((a, -b, c))


@lru_cache(maxsize=None)
def reduced_forms(D):
    out = []
    a = 1
    while 3 * a * a <= D:
        for b in range(-a + 1, a + 1):
            if (b * b + D) % (4 * a):
                continue
            c = (b * b + D) // (4 * a)
            if c < a or (c == a and b < 0):
                continue
            if math.gcd(math.gcd(a, abs(b)), c) == 1:
                out.append((a, b, c))
        a += 1
    return tuple(out)


@lru_cache(maxsize=None)
def class_group(D):
    F = list(reduced_forms(D))
    idx = {f: i for i, f in enumerate(F)}
    assert F[0][0] == 1
    T = [[idx[compose(f, g)] for g in F] for f in F]
    return F, T


def _power(T, i, k):
    r = 0
    x = i
    while k:
        if k & 1:
            r = T[r][x]
        x = T[x][x]
        k >>= 1
    return r


@lru_cache(maxsize=None)
def invariants(D):
    """不變因子 n1 | n2 | …（只列 > 1 的）。"""
    F, T = class_group(D)
    h = len(F)
    parts = {}                                      # p → 分割（p 部分的循環因子的指數）
    m, p = h, 2
    while m > 1:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            cnt = [sum(1 for i in range(h) if _power(T, i, p ** k) == 0) for k in range(e + 1)]
            # cnt[k] = |G[p^k]| = p^(Σ_j min(k, λ_j))；λ 的共軛分割是 Δ_k = log_p(cnt[k]/cnt[k−1])
            lg = [round(math.log(c, p)) for c in cnt]
            dk = [lg[k] - lg[k - 1] for k in range(1, e + 1)]
            lam = [sum(1 for x in dk if x > j) for j in range(dk[0])] if dk and dk[0] else []
            parts[p] = sorted(lam)
        p += 1
    r = max((len(v) for v in parts.values()), default=0)
    inv = [1] * r
    for p, lam in parts.items():
        lam = [0] * (r - len(lam)) + lam
        inv = [x * p ** e for x, e in zip(inv, lam)]
    return [x for x in inv if x > 1]


def element_order(T, i):
    k, x = 1, i
    while x != 0:
        x = T[x][i]
        k += 1
    return k


def cayley_layout(D):
    """把類群寫成 ℤ/n1 × ℤ/n2 × …：找到一組生成元 g_j（階 n_j），每個元素的座標 (k1, k2, …)。"""
    F, T = class_group(D)
    inv = invariants(D)
    h = len(F)
    if not inv:
        return F, [()], [], T
    gens = []
    sub = {0: ()}                                     # 已生成的子群：元素 → 座標
    for n in reversed(inv):                           # 先找階最大的
        best = None
        for i in range(h):
            if element_order(T, i) != n:
                continue
            # 新生成元與已有子群的交只有單位元
            x, ok = 0, True
            for k in range(1, n):
                x = T[x][i]
                if x in sub:
                    ok = False
                    break
            if ok:
                best = i
                break
        assert best is not None, (D, inv)
        gens.append((best, n))
        new = {}
        for e, co in sub.items():
            x = e
            for k in range(n):
                new[x] = co + (k,)
                x = T[x][best]
        sub = new
    assert len(sub) == h
    coords = [sub[i] for i in range(h)]
    return F, coords, gens, T


# ================================================================ 小類數的清單、idoneal 數
@lru_cache(maxsize=None)
def small_class_lists(H=SMALL_H, N=CLASS_N):
    h = class_numbers(N)
    f = fundamental(N)
    return {k: [int(D) for D in np.flatnonzero(f & (h == k))] for k in range(1, H + 1)}


@lru_cache(maxsize=None)
def idoneal(N=CLASS_N):
    """n 使 −4n 的（原始型）類群每個元素的平方都是單位元：判準 = 所有約化型都是 ambiguous（b = 0、b = a 或 a = c）。"""
    out = []
    for n in range(1, N // 4 + 1):
        D = 4 * n
        ok = True
        a = 1
        while 3 * a * a <= D and ok:
            for b in range(-a + 1, a + 1):
                if (b * b + D) % (4 * a):
                    continue
                c = (b * b + D) // (4 * a)
                if c < a or (c == a and b < 0) or math.gcd(math.gcd(a, abs(b)), c) > 1:
                    continue
                if not (b == 0 or b == a or a == c):
                    ok = False
                    break
            a += 1
        if ok:
            out.append(n)
    return out


# ================================================================ Conway 的 topograph
def topograph(f, depth=6):
    """Farey 樹：區域 = 原始向量 ±(p, q)，頂點 = 超基 {u, v, u + v}。從 (1, 0)、(0, 1)、(1, 1) 開始。
    回傳 regions {(p, q): (值, 深度)}、tree_edges [(超基1, 超基2, 被跨過的兩個向量)]。超基用三個向量的 tuple。"""
    a, b, c = f

    def val(v):
        return a * v[0] * v[0] + b * v[0] * v[1] + c * v[1] * v[1]

    regions = {}
    edges = []

    def add(v, d):
        if v not in regions:
            regions[v] = (val(v), d)

    e1, e2 = (1, 0), (0, 1)
    root = (e1, e2, (1, 1))
    root2 = (e1, e2, (1, -1))
    for v in root + root2[2:]:
        add(v, 0)
    edges.append((root, root2, (e1, e2)))

    def grow(u, v, w, d):
        """頂點 {u, v, w}（w = u + v 或 u − v 的方向），沿著不含 w 的那條邊（跨過 u、v 以外）往外：
        邊 (u, w) 的另一側是 {u, w, u + w}；邊 (v, w) 的另一側是 {v, w, v + w}。"""
        if d > depth:
            return
        for x, y in ((u, w), (v, w)):
            z = (x[0] + y[0], x[1] + y[1])
            add(z, d)
            edges.append(((u, v, w), (x, y, z), (x, y)))
            grow(x, y, z, d + 1)

    grow(e1, e2, (1, 1), 1)
    grow(e1, (0, -1), (1, -1), 1)                  # 另一側：(1, 0)、(0, −1)、(1, −1)
    return regions, edges


def river_edges(f, depth=6):
    """不定型：跨過的兩個向量值異號的樹邊（河）。"""
    regions, edges = topograph(f, depth)
    a, b, c = f
    out = []
    for e in edges:
        x, y = e[2]
        vx = a * x[0] ** 2 + b * x[0] * x[1] + c * x[1] ** 2
        vy = a * y[0] ** 2 + b * y[0] * y[1] + c * y[1] ** 2
        if vx * vy < 0:
            out.append(e)
    return out


# ================================================================ √d 的連分數
def cf_period(d):
    a0 = math.isqrt(d)
    if a0 * a0 == d:
        return 0
    m, q, a = 0, 1, a0
    k = 0
    while True:
        m = a * q - m
        q = (d - m * m) // q
        a = (a0 + m) // q
        k += 1
        if a == 2 * a0:
            return k


@lru_cache(maxsize=None)
def periods(N=PERIOD_N):
    return np.array([cf_period(d) for d in range(N + 1)], np.int32)


# ================================================================ 三平方和、Hurwitz 類數
@lru_cache(maxsize=None)
def r3(N=R3_N):
    r1 = np.zeros(N + 1)
    k = 0
    while k * k <= N:
        r1[k * k] += 1 if k == 0 else 2
        k += 1
    L = 1 << int(math.ceil(math.log2(3 * N + 3)))
    F = np.fft.rfft(r1, L)
    out = np.fft.irfft(F ** 3, L)[:N + 1]
    return np.rint(out).astype(np.int64)


@lru_cache(maxsize=None)
def hurwitz12(N=4 * R3_N):
    """12·H(n)，n ≤ N：H(n) = Σ_{f² | n, −n/f² ≡ 0,1 mod 4} h(−n/f²)/u，u = 3（D = 3）、2（D = 4）、否則 1。"""
    h = class_numbers(max(N, CLASS_N))
    w = np.full(N + 1, 12, np.int64)
    w[3], w[4] = 4, 6
    out = np.zeros(N + 1, np.int64)
    base = h[:N + 1].astype(np.int64) * w
    f = 1
    while f * f <= N:
        idx = np.arange(0, N // (f * f) + 1)
        out[idx * f * f] += base[idx]
        f += 1
    out[0] = 0
    return out


# ================================================================ Heegner 點的軌道
def heegner_orbit(D, rmax=0.985):
    """−D 的全部（原始）型對應的 τ 落在 |w| < rmax（w = (τ − i)/(τ + i)）裡的，與它的類（約化型的編號）。
    |w| < r ⇔ |τ − i·(1 + r²)/(1 − r²)|² < (2r/(1 − r²))²：a 的上限由 y > (1 − r)/(1 + r) 給出。"""
    F = reduced_forms(D)
    idx = {f: i for i, f in enumerate(F)}
    r2 = rmax * rmax
    yc, rad = (1 + r2) / (1 - r2), 2 * rmax / (1 - r2)
    ymin = yc - rad
    sq = math.sqrt(D)
    amax = int(sq / (2 * ymin)) + 1
    pts, cls = [], []
    for a in range(1, amax + 1):
        y = sq / (2 * a)
        dx2 = rad * rad - (y - yc) ** 2
        if dx2 <= 0:
            continue
        dx = math.sqrt(dx2)
        # x = −b/(2a) ∈ (−dx, dx) → b ∈ (−2a·dx, 2a·dx)，b ≡ D mod 2
        bmax = int(2 * a * dx) + 1
        for b in range(-bmax, bmax + 1):
            if (b * b + D) % (4 * a):
                continue
            c = (b * b + D) // (4 * a)
            if math.gcd(math.gcd(a, abs(b)), c) > 1:
                continue
            tau = complex(-b / (2 * a), y)
            w = (tau - 1j) / (tau + 1j)
            if abs(w) < rmax:
                pts.append(w)
                cls.append(idx[reduce_form((a, b, c))])
    return np.array(pts), np.array(cls)


def duke_points(D):
    F = reduced_forms(D)
    x = np.array([-b / (2 * a) for a, b, c in F])
    u = np.array([2 * a / math.sqrt(D) for a, b, c in F])
    return x, u


def duke_cells(D, k=4):
    """把 F（在 (x, u) 平面）依 x 分成 k 條等面積的帶，數每條裡的點：均勻時每條約 h/k。"""
    x, u = duke_points(D)
    # 帶 [x_i, x_{i+1}] 的面積 = arcsin(x_{i+1}) − arcsin(x_i)；等面積的分點 x_i = sin(−π/6 + iπ/(3k))
    edges = np.sin(-math.pi / 6 + np.arange(k + 1) * math.pi / (3 * k))
    return np.histogram(x, edges)[0]


# ================================================================ 表示質數的類
def kronecker(D, p):
    """(−D/p)，p 是奇質數。"""
    return pow((-D) % p, (p - 1) // 2, p) if (-D) % p else 0


@lru_cache(maxsize=None)
def prime_classes(D, N=PRIME_N):
    """{p: 類的編號}；類與反類算同一個（取兩者中編號小的）。p | D 的質數略過。"""
    F = reduced_forms(D)
    idx = {f: i for i, f in enumerate(F)}
    out = {}
    for p in primes(N):
        p = int(p)
        if D % p == 0 or p == 2:
            continue
        if kronecker(D, p) != 1:
            continue
        # b² ≡ −D (mod 4p)，b ≡ D (mod 2)
        b = next(b for b in range(p) if (b * b + D) % p == 0)
        if (b - D) % 2:
            b += p
        c = (b * b + D) // (4 * p)
        f = reduce_form((p, b, c))
        i, j = idx[f], idx[inverse(f)]
        out[p] = min(i, j)
    return out


def splits_x3_x_1(p):
    """x³ − x − 1 在 F_p 有根（−23 的 Hilbert 類域）。"""
    return any((x * x * x - x - 1) % p == 0 for x in range(p))


# ================================================================ Cohen–Lenstra
def cohen_lenstra(p, K=200):
    prod = 1.0
    for k in range(1, K + 1):
        prod *= 1 - p ** (-k)
    return 1 - prod


def divisibility_curve(p, N=CLASS_N, pts=60):
    """X ↦ 基本判別式 D ≤ X 中 p | h(−D) 的比例（X 取對數等距）。"""
    h = class_numbers(N)
    f = fundamental(N)
    D = np.flatnonzero(f)
    hit = (h[D] % p == 0).astype(float)
    cum = np.cumsum(hit) / np.arange(1, len(D) + 1)
    X = np.unique(np.geomspace(100, N, pts).astype(int))
    k = np.searchsorted(D, X, side="right") - 1
    return X, cum[k]


# ================================================================ Rabinowitsch
def euler_rows(P, n_max):
    """每個質數 p：n²+n+p 在 n = 0…n_max−1 是不是質數；回傳 (P, 布林矩陣)。"""
    top = n_max * n_max + n_max + max(P)
    s = np.zeros(top + 1, bool)
    s[primes(top)] = True
    n = np.arange(n_max)
    return np.array([s[n * n + n + p] for p in P])


def lucky_run(p):
    n = 0
    while True:
        v = n * n + n + p
        if v < 2 or any(v % q == 0 for q in range(2, math.isqrt(v) + 1)):
            return n
        n += 1


# ================================================================ Sage 的輸入與核對
def sage_input(path):
    rng = np.random.default_rng(30)
    f = fundamental()
    D = np.flatnonzero(f)
    sample = sorted(set(int(x) for x in rng.choice(D, 1500, replace=False)) | set(int(x) for x in D[:300]))
    nonfund = [int(x) for x in range(3, 4001) if x % 4 in (0, 3) and not f[x]]
    data = {"sample": sample, "nonfund": nonfund, "groups": list(GROUPS), "orbit": list(ORBIT_D),
            "prime_D": list(PRIME_D), "duke": list(DUKE_D), "topo": [list(t[0]) for t in TOPO], "cl_p": list(CL_P)}
    Path(path).write_text(json.dumps(data), encoding="utf-8")


def _sage():
    p = DATA / "class_forms_sage.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def check(full=False):
    import time
    t0 = time.time()
    h = class_numbers()
    f = fundamental()
    # 小 D 的 h 和直接列舉相同
    for D in range(3, 3001):
        if D % 4 in (0, 3):
            assert h[D] == len(reduced_forms(D)), D
    # 合成：群公理（主型是單位、結合律、反元素）
    for D in GROUPS[:8]:
        F, T = class_group(D)
        n = len(F)
        assert all(T[0][i] == i for i in range(n))
        for i in range(n):
            assert T[i][F.index(inverse(F[i]))] == 0
        for i in range(0, n, max(1, n // 6)):
            for j in range(n):
                for k in range(0, n, max(1, n // 5)):
                    assert T[T[i][j]][k] == T[i][T[j][k]]
    # Watkins 的表
    L = small_class_lists()
    for k, (cnt, top) in WATKINS.items():
        assert len(L[k]) == cnt and max(L[k]) == top, (k, len(L[k]), max(L[k]))
    assert L[1] == [3, 4, 7, 8, 11, 19, 43, 67, 163]
    # 基本判別式的個數 ~ 3N/π²
    nf = int(f.sum())
    assert abs(nf / (3 * CLASS_N / math.pi ** 2) - 1) < 0.002, nf
    # 種論：基本判別式 h 的 2-秩 = ω − 1
    w = omega()
    for D in (420, 660, 4620, 5460, 3896):
        if f[D]:
            r2 = sum(1 for x in invariants(D) if x % 2 == 0)
            assert r2 == w[D] - 1, (D, invariants(D))
    # idoneal 數（Euler 的 65 個）
    I = idoneal()
    assert len(I) == 65 and I[-1] == 1848, (len(I), I[-5:])
    # 三平方和：r₃(n) = 12(H(4n) − 2H(n))
    R = r3()
    H12 = hurwitz12()
    n = np.arange(1, R3_N + 1)
    lhs = R[1:]
    rhs = H12[4 * n] - 2 * np.where(n % 4 % 3 == 0, H12[n], 0)
    assert np.array_equal(lhs, rhs), np.flatnonzero(lhs != rhs)[:5]
    assert (R[n[(n % 8) == 7]] == 0).all()
    # Rabinowitsch：n² + n + p 對 n = 0…p−2 都是質數 ⇔ h(1 − 4p) = 1
    for p in primes(200):
        p = int(p)
        assert (lucky_run(p) >= p - 1) == (h[4 * p - 1] == 1 and f[4 * p - 1]), p
    # −23：p = x² + xy + 6y² ⇔ x³ − x − 1 有三個根（mod p）
    pc = prime_classes(23)
    for p, c in pc.items():
        if p > 23:
            nroots = sum(1 for x in range(p) if (x ** 3 - x - 1) % p == 0)
            assert (c == 0) == (nroots == 3), p
    # Heegner 軌道：每類在每個 F 的複本裡恰好一點 → 各類點數接近
    for D in ORBIT_D[:4]:
        P, C = heegner_orbit(D, 0.95)
        assert len(set(C.tolist())) == len(reduced_forms(D))
    # Duke：等面積的 6 條帶裡的點數，D = 960671 時每條和 h/6 差不到 8%
    for D in DUKE_D:
        x, u = duke_points(D)
        assert (np.abs(x) <= 0.5 + 1e-12).all() and (u <= 1 / np.sqrt(1 - x * x) + 1e-12).all()
    cells = duke_cells(DUKE_D[-1], 6)
    assert np.abs(cells / (cells.sum() / 6) - 1).max() < 0.08, cells
    # topograph：「爬坡引理」——每個頂點的三個值 u, v, u+v 與 u−v 成等差（u+v) + (u−v) = 2(f(u)+f(v))
    for fm, _ in TOPO:
        R_, E_ = topograph(fm, 5)
        a, b, c = fm
        val = lambda v: a * v[0] ** 2 + b * v[0] * v[1] + c * v[1] ** 2   # noqa: E731
        for (u, v, w_), (x, y, z), _ in E_:
            # 兩個頂點共用的邊 (x, y)：另外兩個向量 x + y 與 x − y
            s = (x[0] + y[0], x[1] + y[1])
            d = (x[0] - y[0], x[1] - y[1])
            assert val(s) + val(d) == 2 * (val(x) + val(y))
    S = _sage()
    if S is None:
        print("class_forms: data/class_forms_sage.json 不存在（Sage 未對照）")
    else:
        for D, hs in S["h"].items():
            assert h[int(D)] == hs, (D, h[int(D)], hs)
        hp = np.array(S["h_all"], np.int64)       # PARI qfbclassno：全部基本判別式
        Df = np.flatnonzero(f)
        assert np.array_equal(h[Df], hp), np.flatnonzero(h[Df] != hp)[:5]
        for D, inv in S["inv"].items():
            assert invariants(int(D)) == sorted(inv), (D, invariants(int(D)), inv)   # PARI 的 cyc 由大到小
        for D, forms in S["forms"].items():
            assert [list(x) for x in reduced_forms(int(D))] == forms, D
        for D, prod in S["compose"].items():
            F = reduced_forms(int(D))
            got = [[list(compose(F[i], F[j])) for j in range(len(F))] for i in range(len(F))]
            assert got == prod, D
        assert S["idoneal"] == I
        Rs = S["r3"]
        assert list(R[:len(Rs)]) == Rs
        H12s = S["h12"]
        assert list(H12[:len(H12s)]) == H12s
        P_ = periods()
        assert list(P_[:len(S["period"])]) == S["period"]
        for D, cl in S["prime_classes"].items():
            mine = prime_classes(int(D))
            assert {int(p): c for p, c in cl.items()} == {p: c for p, c in mine.items() if p < 3000}, D
        for k, v in S["cl"].items():
            assert abs(cohen_lenstra(int(k)) - v) < 1e-12
        for k, (vals, river) in S["topo"].items():
            fm = tuple(int(x) for x in k.split(","))
            R_, _ = topograph(fm, 5)
            Rn = {}
            for (p_, q_), (v_, _) in R_.items():
                if q_ < 0 or (q_ == 0 and p_ < 0):
                    p_, q_ = -p_, -q_
                Rn[(p_, q_)] = v_
            hit = 0
            for pq, val_ in vals:
                if tuple(pq) in Rn:
                    assert Rn[tuple(pq)] == val_, (k, pq)
                    hit += 1
            assert hit >= 40, hit
        print("class_forms: Sage", S["sage"], "全部相符")
    print(f"class_forms check ok  {time.time() - t0:.1f}s")


if __name__ == "__main__":
    import sys
    check("--full" in sys.argv)
