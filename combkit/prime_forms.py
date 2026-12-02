"""
prime_forms.py —— 素數的星空（primeart）的數學：Gauss 質數與 Eisenstein 質數、Ulam 與 Sacks 螺旋、
Chebyshev 偏差（mod 4 的質數賽跑）、Goldbach 彗星、質數間隔與紀錄間隔、li(x) − π(x)、ζ 的零點與顯式公式、
相鄰質數末位數的轉移（Lemke Oliver–Soundararajan）。

    sieve(n)                       Eratosthenes 篩法（bool 陣列，0…n）
    primes(n)                      ≤ n 的質數
    gaussian_primes(R)             |a|, |b| ≤ R 的 a + bi：kind = 1 分裂（範數 p ≡ 1 mod 4）、2 惰性（±p、±pi，p ≡ 3 mod 4）、3 分歧（1 ± i）
    eisenstein_primes(R)           a + bω（ω = e^{2πi/3}）：kind = 1 分裂（範數 p ≡ 1 mod 3）、2 惰性（p ≡ 2 mod 3 的伴隨）、3 分歧（範數 3）
    ulam(N)                        N × N 的 Ulam 螺旋：n = 1…N² 的座標
    race(X, q, A, B)               ≤ X 的每個質數 p 處的 #{p' ≤ p : p' mod q ∈ A} − #{… ∈ B}
    goldbach(N)                    偶數 n ≤ N 的 g(n) = #{p ≤ q 質數 : p + q = n}（FFT 卷積）
    singular_series(N)             C(n) = ∏_{p | n, p > 2} (p − 1)/(p − 2)
    gaps()、record_gaps()          < 10⁸ 的質數間隔的次數、紀錄間隔
    last_digits()                  < 10⁸ 的相鄰質數（> 5）末位數 1、3、7、9 的 4 × 4 轉移次數
    li(x)、prime_pi(x)             對數積分、π(x)
    zeta_zeros()                   ζ(s) 在 0 < t ≤ 800 的零點的虛部（mpmath，快取在 data/）
    psi(x)、psi_explicit(x, K)     Chebyshev ψ(x) 與用前 K 對零點的顯式公式
    check()                        所有核對（含讀 data/prime_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（primeart 的 12 張）
GAUSS_R = 160
EIS_R = 60
ULAM_N = 301
SACKS_N = 60000
RACE_X = 10 ** 6
GOLD_N = 100000
BIG_X = 10 ** 8
ZERO_T = 800.0
CHECKS = (10, 100, 1000, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 7, 10 ** 8, 26861, 616841, 633798)
DIGITS = (1, 3, 7, 9)


@lru_cache(maxsize=2)
def sieve(n=BIG_X):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    s[4::2] = False
    for i in range(3, int(n ** 0.5) + 1, 2):
        if s[i]:
            s[i * i::2 * i] = False
    return s


def is_prime_table(n):
    return sieve(BIG_X)[:n + 1] if n <= BIG_X else sieve(n)


@lru_cache(maxsize=4)
def primes(n=BIG_X):
    return np.flatnonzero(is_prime_table(n))


def prime_pi(x):
    return np.searchsorted(primes(BIG_X), np.asarray(x), side="right")


def li(x):
    from scipy.special import expi
    return expi(np.log(np.asarray(x, float)))


# ================================================================ 平面上的質數
def gaussian_primes(R=GAUSS_R):
    a = np.arange(-R, R + 1)
    A, B = np.meshgrid(a, a, indexing="ij")
    N = A * A + B * B
    P = is_prime_table(int(N.max()))
    ax = (A == 0) | (B == 0)
    m = np.abs(A + B)
    kind = np.zeros(A.shape, np.int64)
    kind[~ax & P[N]] = 1
    kind[ax & P[m] & (m % 4 == 3)] = 2
    kind[N == 2] = 3
    return A, B, kind, N


def eisenstein_primes(R=EIS_R):
    a = np.arange(-2 * R, 2 * R + 1)
    A, B = np.meshgrid(a, a, indexing="ij")
    N = A * A - A * B + B * B
    P = is_prime_table(int(N.max()))
    kind = np.zeros(A.shape, np.int64)
    kind[P[N] & (N % 3 == 1)] = 1
    m = np.maximum(np.abs(A), np.abs(B))
    assoc = (A == 0) | (B == 0) | (A == B)
    kind[assoc & P[m] & (m % 3 == 2) & (N == m * m)] = 2
    kind[N == 3] = 3
    X = A - B / 2.0
    Y = B * math.sqrt(3) / 2
    keep = X * X + Y * Y <= R * R
    return X[keep], Y[keep], kind[keep], N[keep], A[keep], B[keep]


def ulam(N=ULAM_N):
    M = N * N
    xs = np.zeros(M + 1, np.int64)
    ys = np.zeros(M + 1, np.int64)
    x = y = 0
    n, step, d = 1, 1, 0
    dirs = ((1, 0), (0, 1), (-1, 0), (0, -1))
    while n < M:
        for _ in range(2):
            dx, dy = dirs[d % 4]
            for _ in range(step):
                if n >= M:
                    break
                x += dx
                y += dy
                n += 1
                xs[n], ys[n] = x, y
            d += 1
        step += 1
    return xs, ys


# ================================================================ 數線上的質數
def race(X=RACE_X, q=4, A=(3,), B=(1,)):
    p = primes(X)
    r = p % q
    d = np.cumsum(np.isin(r, A).astype(np.int64) - np.isin(r, B).astype(np.int64))
    return p, d


def goldbach(N=GOLD_N):
    ind = is_prime_table(N).astype(float)
    L = 1 << int(math.ceil(math.log2(2 * N + 2)))
    c = np.rint(np.fft.irfft(np.fft.rfft(ind, L) ** 2, L)[:N + 1]).astype(np.int64)
    half = np.zeros(N + 1, np.int64)
    half[0::2] = ind[np.arange(0, N + 1, 2) // 2].astype(np.int64)
    return (c + half) // 2


def singular_series(N=GOLD_N):
    C = np.ones(N + 1)
    for p in primes(N):
        if p > 2:
            C[p::p] *= (p - 1) / (p - 2)
    return C


@lru_cache(maxsize=1)
def gaps():
    G = np.diff(primes(BIG_X))
    return np.bincount(G)


@lru_cache(maxsize=1)
def record_gaps():
    P = primes(BIG_X)
    G = np.diff(P)
    run = np.maximum.accumulate(G)
    idx = np.r_[0, np.flatnonzero(run[1:] > run[:-1]) + 1]
    return [(int(G[i]), int(P[i])) for i in idx]


@lru_cache(maxsize=1)
def last_digits():
    P = primes(BIG_X)
    P = P[P > 5]
    m = {1: 0, 3: 1, 7: 2, 9: 3}
    idx = np.zeros(10, np.int64)
    for k, v in m.items():
        idx[k] = v
    d = idx[P % 10]
    return np.bincount(4 * d[:-1] + d[1:], minlength=16).reshape(4, 4)


# ================================================================ ζ 的零點與顯式公式
def zeta_zeros(T=ZERO_T):
    path = DATA / "prime_zeta_zeros.json"
    if path.exists():
        with open(path, encoding="utf-8") as f:
            z = json.load(f)
    else:
        import mpmath
        mpmath.mp.dps = 20
        z, n = [], 1
        while True:
            t = float(mpmath.zetazero(n).imag)
            if t > T:
                break
            z.append(t)
            n += 1
        DATA.mkdir(exist_ok=True)
        with open(path, "w", encoding="utf-8") as f:
            json.dump(z, f)
    return np.array([t for t in z if t <= T])


def psi(x):
    """ψ(x) = Σ_{p^k ≤ x} log p（x 是陣列）。"""
    x = np.asarray(x, float)
    out = np.zeros_like(x)
    for p in primes(int(x.max()) + 1):
        q = p
        while q <= x.max():
            out += (x >= q) * math.log(p)
            q *= p
    return out


def psi_explicit(x, K):
    """ψ₀(x) ≈ x − Σ_{前 K 對 ρ} 2 Re(x^ρ/ρ) − log 2π − ½ log(1 − x⁻²)。"""
    x = np.asarray(x, float)
    g = zeta_zeros()[:K]
    rho = 0.5 + 1j * g
    s = np.zeros_like(x)
    lx = np.log(x)
    for r in rho:
        s += 2 * (np.exp(r * lx) / r).real
    return x - s - math.log(2 * math.pi) - 0.5 * np.log(1 - x ** -2.0)


def unfolded_spacings():
    import mpmath
    g = zeta_zeros()
    N = np.array([float(mpmath.siegeltheta(t)) / math.pi + 1 for t in g])
    return np.diff(N)


# ================================================================ 核對
def _sage():
    p = DATA / "prime_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/prime_forms_sage.json missing"
    g = 0
    # Gauss 與 Eisenstein 質數（小方塊內全部列出比對）
    A, B, kind, N = gaussian_primes(S["gauss_R"])
    mine = sorted((int(a), int(b)) for a, b, k in zip(A.ravel(), B.ravel(), kind.ravel()) if k)
    assert mine == sorted(map(tuple, S["gauss"])), "gauss"
    R = S["eis_R"]
    a = np.arange(-R, R + 1)
    AA, BB = np.meshgrid(a, a, indexing="ij")
    NN = AA * AA - AA * BB + BB * BB
    P = is_prime_table(int(NN.max()))
    m = np.maximum(np.abs(AA), np.abs(BB))
    ok = (P[NN] & (NN % 3 != 2)) | (((AA == 0) | (BB == 0) | (AA == BB)) & P[m] & (m % 3 == 2) & (NN == m * m))
    mine = sorted((int(x), int(y)) for x, y, o in zip(AA.ravel(), BB.ravel(), ok.ravel()) if o)
    assert mine == sorted(map(tuple, S["eis"])), "eisenstein"
    g += 1
    for x, v in S["pi"].items():
        assert int(prime_pi(int(x))) == v, x
    for x, v in S["li"].items():
        assert abs(float(li(float(x))) - v) < 1e-9 * max(1.0, abs(v)), x
    g += 1
    p, d = race()
    assert int(p[np.argmax(d < 0)]) == S["race"]["first"]
    for x, v in S["race"]["at"].items():
        assert int(d[np.searchsorted(p, int(x), side="right") - 1]) == v, x
    gb = goldbach()
    for n, v in S["gold"].items():
        assert gb[int(n)] == v, n
    g += 1
    H = gaps()
    for k, v in S["gaps"].items():
        assert H[int(k)] == v, k
    assert H.sum() == len(primes()) - 1
    assert record_gaps() == [tuple(r) for r in S["records"]]
    assert last_digits().tolist() == S["digits"]
    g += 1
    z = zeta_zeros()
    sz = np.array(S["zeros"])
    assert len(z) == len(sz) and np.abs(z - sz).max() < 1e-8, (len(z), len(sz))
    g += 1
    # 第二種算法：顯式公式在 x = 30.5、40.5 收斂到 ψ；Goldbach 對 n ≤ 1000 直接數；Gauss 質數的範數個數
    for x in (30.5, 40.5):
        assert abs(psi_explicit(np.array([x]), len(z))[0] - psi(np.array([x]))[0]) < 0.5
    Pt = is_prime_table(2000)
    for n in range(4, 1001, 2):
        assert gb[n] == sum(1 for q in range(2, n // 2 + 1) if Pt[q] and Pt[n - q])
    A, B, kind, N = gaussian_primes(40)
    for q in primes(1500):
        cnt = int(((kind > 0) & (N == q)).sum())
        assert cnt == {2: 4, 1: 8, 3: 0}[2 if q == 2 else q % 4], q          # Fermat：p ≡ 1 (mod 4) 是兩平方和
    g += 1
    print(f"prime_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
