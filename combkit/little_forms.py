"""
little_forms.py —— 多項式的根與特徵值（littleart）的數學：大量多項式的根、矩陣特徵值的點雲與隨機矩陣的分布。

    poly_roots(C)                    一批多項式的根：C 是 (B, n + 1) 的係數（最高次在前、首項不為 0）；companion 矩陣的特徵值
    coef_batches(alphabet, n, lead)  全部係數取自 alphabet 的 n 次多項式（首項固定為 lead），每批 2¹⁶ 個
    root_hist(alphabet, degs, box, W, H, lead, const)   這些多項式的根落在 box 的個數（H × W 格；不存根，逐批累加）
    dragon(z, depth)                 Σ_{k<depth} a_k z^k（a_k = ±1）的 2^depth 個點：IFS w ↦ zw ± 1 的吸引子（Littlewood 根在 z 附近的樣子）
    bohemian(kind, n, M, seed)       M 個隨機的 Bohemian 矩陣的特徵值（kind：pm1、zero_one、tri、z3）
    ginibre(N, M, real, seed)        Ginibre 矩陣的特徵值（除以 √N）；real=True 時是實高斯矩陣
    eks_real(N)                      實 Ginibre 的期望實特徵值個數（Edelman–Kostlan–Shub 1994 的有限和）
    gue_density(N, x)                GUE（權 e^{−x²}）的一點密度 Σ_{k<N} φ_k(x)²（Hermite 函數，遞迴，數值穩定）
    mp_density(c, x)、narayana_moment(c, k)   Marchenko–Pastur 律與它的矩（Narayana 多項式）
    wishart(N, c, M, seed)           M 個 X Xᵀ/m（X 是 N × m，c = N/m）的特徵值
    random_poly_roots(kind, n, M, seed)   Kac（a_k ~ N(0,1)）、Kostlan（N(0, C(n,k))）、Weyl（N(0, 1/k!)）多項式的根
    kac_expected_real(n)             Kac 公式：(1/π)∫ √(1/(1−t²)² − (n+1)² t^{2n}/(1−t^{2n+2})²) dt，在 ℝ 上
    surmise(beta, s)、spacings(beta, N, M, seed)   Wigner 猜測式與 GOE/GUE/GSE/Poisson 的最近鄰間距（用半圓律展開）
    szego_roots(n)                   s_n(nz) = Σ_{k≤n} (nz)^k/k! 的根（mpmath 高精度）
    szego_curve(m)                   Szegő 曲線 |z e^{1−z}| = 1、|z| ≤ 1
    erfc_zeros(k)                    erfc 在上半平面的前 k 個零點（Newman–Rivlin：(z − 1)√(n/2) 的根趨近它們）
    algebraic_numbers(dmax, H)       次數 ≤ dmax、高度（係數絕對值的最大）≤ H 的不可約原始整係數多項式的根（數值法判斷可約）
    sage_input(path)、check()        核對（含讀 data/little_forms_sage.json，SageMath 10.9 算的）
"""
import itertools
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（littleart 的 12 張）
LW_DEG = 22                      # Littlewood：全部 ±1 係數、次數 ≤ 22 的多項式（約 840 萬個）
LW_BOX = (-1.92, 1.92, 0.0, 1.92)
DRAGON_Z = (0.5 + 0.5j, 0.6 + 0.35j, 0.45 + 0.62j, 0.68 + 0.2j, 0.3 + 0.7j, 0.55 + 0.55j,
            0.66 + 0.4j, 0.72 + 0.12j)
ZO_DEG = 22                      # 0/1 係數（首項與常數項是 1）
UNITY = ((3, 13), (4, 10), (6, 8))   # 係數取 m 次單位根、次數 n
BOH_N = {"pm1": 6, "zero_one": 6, "tri": 16, "z3": 5}
GIN = (80, 600)                  # Ginibre：N、矩陣個數
GUE_N = tuple(range(1, 25))
MP_C = (0.04, 0.12, 0.25, 0.45, 0.7, 1.0)
KAC_N = 64
SZEGO_N = tuple(range(10, 101, 10))
ALG = (4, 6)                     # 代數數：次數 ≤ 4、高度 ≤ 6


# ================================================================ 多項式的根
def poly_roots(C):
    C = np.asarray(C)
    B, m = C.shape
    n = m - 1
    M = np.zeros((B, n, n), dtype=np.result_type(C.dtype, float))
    M[:, 0, :] = -C[:, 1:] / C[:, :1]
    if n > 1:
        M[:, np.arange(1, n), np.arange(n - 1)] = 1
    return np.linalg.eigvals(M)


def coef_batches(alphabet, n, lead=1, batch=1 << 16, const=None):
    """首項 lead、其餘 n 個係數（a_{n−1} … a_0）取自 alphabet；const 給定時常數項固定。依字典序分批產生。"""
    A = np.asarray(alphabet)
    k = len(A)
    free = n if const is None else n - 1
    total = k ** free
    for s in range(0, total, batch):
        idx = np.arange(s, min(total, s + batch))
        digits = (idx[:, None] // (k ** np.arange(free - 1, -1, -1))[None, :]) % k
        C = A[digits]
        cols = [np.full((len(idx), 1), lead, dtype=C.dtype), C]
        if const is not None:
            cols.append(np.full((len(idx), 1), const, dtype=C.dtype))
        yield np.hstack(cols)


def hist_add(H, Z, box):
    x0, x1, y0, y1 = box
    Hh, W = H.shape
    Z = np.asarray(Z).ravel()
    ix = np.floor((Z.real - x0) / (x1 - x0) * W).astype(np.int64)
    iy = np.floor((y1 - Z.imag) / (y1 - y0) * Hh).astype(np.int64)
    m = (ix >= 0) & (ix < W) & (iy >= 0) & (iy < Hh)
    H += np.bincount(iy[m] * W + ix[m], minlength=W * Hh).reshape(Hh, W)
    return int(m.sum())


def root_hist(alphabet, degs, box, W, H, lead=1, const=None):
    cnt = np.zeros((H, W), np.int64)
    total = 0
    for n in degs:
        for C in coef_batches(alphabet, n, lead, const=const):
            total += hist_add(cnt, poly_roots(C), box)
    return cnt, total


def dragon(z, depth=20):
    """Σ_{k<depth} a_k z^k，a_k = ±1：逐位加倍（2^depth 個點）。"""
    P = np.array([0j])
    zk = 1 + 0j
    for _ in range(depth):
        P = np.concatenate([P + zk, P - zk])
        zk *= z
    return P


# ================================================================ Bohemian 矩陣
def bohemian(kind, n=None, M=400_000, seed=34):
    rng = np.random.default_rng(seed)
    n = n or BOH_N[kind]
    if kind == "pm1":
        A = rng.choice([-1.0, 1.0], (M, n, n))
    elif kind == "zero_one":
        A = rng.choice([0.0, 1.0], (M, n, n))
    elif kind == "z3":
        A = rng.choice([-1.0, 0.0, 1.0], (M, n, n))
    elif kind == "tri":                     # 三對角：對角 0，上下對角取 ±1（像 Hessenberg 的 Bohemian 族）
        A = np.zeros((M, n, n))
        i = np.arange(n - 1)
        A[:, i, i + 1] = rng.choice([-1.0, 1.0], (M, n - 1))
        A[:, i + 1, i] = rng.choice([-1.0, 1.0], (M, n - 1))
    else:
        raise ValueError(kind)
    out = []
    for s in range(0, M, 50_000):
        out.append(np.linalg.eigvals(A[s:s + 50_000]).ravel())
    return np.concatenate(out)


# ================================================================ 隨機矩陣
def ginibre(N, M, real=False, seed=1):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(M):
        if real:
            G = rng.standard_normal((N, N))
        else:
            G = (rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))) / math.sqrt(2)
        out.append(np.linalg.eigvals(G) / math.sqrt(N))
    return np.concatenate(out)


def eks_real(N):
    """Edelman–Kostlan–Shub（1994）系理 5.2：N 偶數 E = √2 Σ_{k=0}^{N/2−1} (4k−1)!!/(4k)!!；
    N 奇數 E = 1 + √2 Σ_{k=1}^{(N−1)/2} (4k−3)!!/(4k−2)!!。比值用 log Γ 算。"""
    def ratio(a, b):                         # a!!/b!!，a 奇、b 偶（(−1)!! = 1）
        la = math.lgamma(a + 2) - ((a + 1) // 2) * math.log(2) - math.lgamma((a + 1) // 2 + 1) if a >= 1 else 0.0
        lb = (b // 2) * math.log(2) + math.lgamma(b // 2 + 1)
        return math.exp(la - lb)
    if N % 2 == 0:
        return math.sqrt(2) * sum(ratio(4 * k - 1, 4 * k) for k in range(N // 2))
    return 1 + math.sqrt(2) * sum(ratio(4 * k - 3, 4 * k - 2) for k in range(1, (N - 1) // 2 + 1))


def hermite_functions(N, x):
    """φ_0 … φ_{N−1}（∫ φ_j φ_k = δ_jk）：φ_{k+1} = √(2/(k+1)) x φ_k − √(k/(k+1)) φ_{k−1}。"""
    x = np.asarray(x, float)
    Phi = np.zeros((N,) + x.shape)
    Phi[0] = np.pi ** -0.25 * np.exp(-x * x / 2)
    if N > 1:
        Phi[1] = math.sqrt(2) * x * Phi[0]
    for k in range(1, N - 1):
        Phi[k + 1] = math.sqrt(2 / (k + 1)) * x * Phi[k] - math.sqrt(k / (k + 1)) * Phi[k - 1]
    return Phi


def gue_density(N, x):
    return (hermite_functions(N, x) ** 2).sum(0)


def semicircle(t):
    t = np.asarray(t, float)
    return np.where(np.abs(t) < 1, 2 / np.pi * np.sqrt(np.clip(1 - t * t, 0, None)), 0.0)


def mp_density(c, x):
    a, b = (1 - math.sqrt(c)) ** 2, (1 + math.sqrt(c)) ** 2
    x = np.asarray(x, float)
    ok = (x > a) & (x < b)
    out = np.zeros_like(x)
    out[ok] = np.sqrt((b - x[ok]) * (x[ok] - a)) / (2 * np.pi * c * x[ok])
    return out


def narayana_moment(c, k):
    return sum(math.comb(k, j) * math.comb(k, j - 1) / k * c ** (j - 1) for j in range(1, k + 1))


def wishart(N, c, M, seed=2):
    rng = np.random.default_rng(seed)
    m = int(round(N / c))
    out = []
    for _ in range(M):
        X = rng.standard_normal((N, m))
        out.append(np.linalg.eigvalsh(X @ X.T / m))
    return np.concatenate(out)


def random_poly_roots(kind, n=KAC_N, M=2000, seed=3):
    rng = np.random.default_rng(seed)
    k = np.arange(n + 1)
    if kind == "kac":
        s = np.ones(n + 1)
    elif kind == "kostlan":
        s = np.sqrt([math.comb(n, j) for j in k])
    elif kind == "weyl":
        s = np.sqrt(1 / np.array([math.factorial(j) for j in k], float))
    else:
        raise ValueError(kind)
    A = rng.standard_normal((M, n + 1)) * s[None, :]          # a_0 … a_n
    return poly_roots(A[:, ::-1]), A


def real_root_count(A):
    """每個多項式（a_0 … a_n）的實根個數：Sturm 序列太慢，用 companion 特徵值的虛部 < 1e−9·|根|。"""
    R = poly_roots(np.asarray(A)[:, ::-1])
    return (np.abs(R.imag) < 1e-7 * np.maximum(1, np.abs(R))).sum(1)


def kac_expected_real(n, m=200_001):
    """Kac 密度在 [−1, 1] 上積分，再乘 2（t ↦ 1/t 對稱）；端點附近用 t = tanh(s) 換變數。"""
    s = np.linspace(-8, 8, m)
    t = np.tanh(s)
    dt = 1 - t * t
    with np.errstate(over="ignore", invalid="ignore"):
        a = 1 / (1 - t * t) ** 2
        b = (n + 1) ** 2 * t ** (2 * n) / (1 - t ** (2 * n + 2)) ** 2
        f = np.sqrt(np.clip(a - b, 0, None)) / np.pi
    g = f * dt
    g[~np.isfinite(g)] = 0
    return 2 * np.trapz(g, s)


# ================================================================ 能階間距
SURMISE = {1: (math.pi / 2, math.pi / 4), 2: (32 / math.pi ** 2, 4 / math.pi),
           4: (2 ** 18 / (3 ** 6 * math.pi ** 3), 64 / (9 * math.pi))}


def surmise(beta, s):
    s = np.asarray(s, float)
    if beta == 0:
        return np.exp(-s)
    a, b = SURMISE[beta]
    return a * s ** beta * np.exp(-b * s * s)


def spacings(beta, N=240, M=300, seed=5, bulk=0.5):
    """GOE（β=1）、GUE（2）、GSE（4）矩陣，或 Poisson（β=0）。用半圓律的累積分布展開，取中間 bulk 的最近鄰間距。"""
    rng = np.random.default_rng(seed + beta)
    out = []
    for _ in range(M):
        if beta == 0:
            x = np.sort(rng.uniform(0, N, N))
            d = np.diff(x)
            out.append(d[int(N * (1 - bulk) / 2):int(N * (1 + bulk) / 2)])
            continue
        if beta == 1:
            A = rng.standard_normal((N, N))
            Hm = (A + A.T) / 2
            ev = np.linalg.eigvalsh(Hm)
            R = math.sqrt(2 * N)
        elif beta == 2:
            A = rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))
            Hm = (A + A.conj().T) / 2
            ev = np.linalg.eigvalsh(Hm)
            R = math.sqrt(4 * N)
        else:                                  # GSE：2N × 2N 自對偶四元數矩陣，Kramers 二重簡併，取每兩個中的一個
            A = rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))
            Bm = rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))
            Q = np.block([[A, Bm], [-Bm.conj(), A.conj()]])
            Hm = (Q + Q.conj().T) / 2
            ev = np.linalg.eigvalsh(Hm)[::2]
            R = math.sqrt(8 * N)
        t = np.clip(ev / R, -1, 1)
        F = N * (0.5 + (t * np.sqrt(1 - t * t) + np.arcsin(t)) / np.pi)   # 半圓律的累積分布 × N
        d = np.diff(F)
        out.append(d[int(N * (1 - bulk) / 2):int(N * (1 + bulk) / 2)])
    s = np.concatenate(out)
    return s / s.mean()


# ================================================================ Szegő
@lru_cache(maxsize=None)
def szego_roots(n, dps=None):
    import mpmath as mp
    mp.mp.dps = dps or max(40, n)
    c = [mp.mpf(n) ** k / mp.factorial(k) for k in range(n, -1, -1)]
    r = mp.polyroots(c, maxsteps=400, extraprec=4 * n)
    return np.array([complex(z) for z in r])


def szego_curve(m=2000):
    """|z e^{1−z}| = 1、|z| ≤ 1：極座標 z = r e^{iθ}：log r + 1 − r cos θ = 0，對每個 θ 解 r ∈ (0, 1]。"""
    th = np.linspace(-math.pi, math.pi, m)
    out = []
    for t in th:
        lo, hi = 1e-12, 1.0
        f = lambda r: math.log(r) + 1 - r * math.cos(t)   # noqa: E731
        if f(hi) < 0:
            continue
        for _ in range(80):
            mid = (lo + hi) / 2
            if f(mid) > 0:
                hi = mid
            else:
                lo = mid
        out.append(hi * complex(math.cos(t), math.sin(t)))
    return np.array(out)


@lru_cache(maxsize=None)
def erfc_zeros(k=4):
    """erfc(w) = 0 的零點在第二、三象限（−1.35 ± 1.99i, …）；起點 √(2πm)·e^{i(135° − 10°/m)}，再用 findroot（Newton）。"""
    import mpmath as mp
    mp.mp.dps = 30
    out = []
    for m in range(1, k + 1):
        g = math.sqrt(2 * math.pi * m) * complex(math.cos(math.radians(135 - 10 / m)), math.sin(math.radians(135 - 10 / m)))
        z = mp.findroot(mp.erfc, mp.mpc(g.real, g.imag))
        out.append(complex(z))
    return np.array(out)


# ================================================================ 代數數
def _divisors(a):
    a = abs(a)
    return [d for d in range(1, a + 1) if a % d == 0]


def has_rational_root(coeffs):
    """有理根 p/q：p | a_0、q | a_n，用整數精確代入 Σ a_i p^(n−i) q^i = 0。"""
    n = len(coeffs) - 1
    a0, an = int(coeffs[-1]), int(coeffs[0])
    if a0 == 0:
        return True
    for p_ in _divisors(a0):
        for q in _divisors(an):
            if math.gcd(p_, q) != 1:
                continue
            for sgn in (1, -1):
                if sum(int(c) * (sgn * p_) ** (n - i) * q ** i for i, c in enumerate(coeffs)) == 0:
                    return True
    return False


def is_irreducible_numeric(coeffs, roots, tol=1e-6):
    """整係數 coeffs（最高次在前、原始）：可約 ⇔ 有有理根，或（n = 4）有大小 2 的根子集 S 與 b | a_n，
    使 b·∏_{r∈S}(x − r) 的係數都是整數（二次因式；數值判斷）。"""
    n = len(coeffs) - 1
    if n <= 1:
        return True
    if has_rational_root(coeffs):                 # 一次因式用精確的有理根檢驗（三重根的數值誤差約 ε^(1/3)）
        return False
    a = int(coeffs[0])
    divs = _divisors(a)
    for k in range(2, n // 2 + 1):
        for S in itertools.combinations(range(n), k):
            P = np.poly(roots[list(S)])
            if np.abs(P.imag).max() > tol:
                continue
            for b in divs:
                q = b * P.real
                if np.abs(q - np.round(q)).max() < tol * max(1, np.abs(q).max()):
                    return False
    return True


@lru_cache(maxsize=None)
def algebraic_numbers(dmax=ALG[0], H=ALG[1]):
    """回傳 (根, 次數, 高度) 的陣列，與每個 (次數, 高度) 的不可約多項式個數（首項 > 0、原始、高度恰為 h）。"""
    roots, degs, hts = [], [], []
    counts = {}
    for d in range(1, dmax + 1):
        rng = range(-H, H + 1)
        for c in itertools.product(range(1, H + 1), *([rng] * d)):
            if c[-1] == 0 and d > 1:
                continue                        # 常數項 0 ⇒ 被 x 整除
            if d == 1 and c[1] == 0 and c[0] != 1:
                continue
            g = 0
            for v in c:
                g = math.gcd(g, v)
            if g != 1:
                continue
            h = max(abs(v) for v in c)
            r = np.roots(c)
            if not is_irreducible_numeric(c, r):
                continue
            counts[(d, h)] = counts.get((d, h), 0) + 1
            roots.append(r)
            degs.append(np.full(d, d))
            hts.append(np.full(d, h))
    return np.concatenate(roots), np.concatenate(degs), np.concatenate(hts), counts


# ================================================================ Sage 的輸入與核對
def sample_polys(alphabet, n, k, seed):
    rng = np.random.default_rng(seed)
    A = np.asarray(alphabet)
    return [[1] + [A[i].item() for i in rng.integers(0, len(A), n)] for _ in range(k)]


def sage_input(path):
    rng = np.random.default_rng(34)
    data = {
        "lw": sample_polys([-1, 1], 22, 200, 1),
        "zo": [[1] + p[1:-1] + [1] for p in sample_polys([0, 1], 22, 200, 2)],
        "boh": [rng.choice([-1, 1], (6, 6)).tolist() for _ in range(100)] +
               [rng.choice([-1, 0, 1], (5, 5)).tolist() for _ in range(100)],
        "kac_int": [[int(v) for v in np.r_[rng.choice([-3, -2, -1, 1, 2, 3]), rng.integers(-9, 10, 31),
                                          rng.choice([-3, -2, -1, 1, 2, 3])]] for _ in range(200)],
        "szego": [10, 20, 30, 40, 60],
        "alg": list(ALG),
        "gue_N": [1, 2, 3, 5, 8],
        "mp_c": ["1/4", "1/2", "1"],
        "eks": list(range(1, 21)),
    }
    Path(path).write_text(json.dumps(data), encoding="utf-8")


def _sage():
    p = DATA / "little_forms_sage.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def match_roots(a, b):
    """兩組根的最大配對距離（貪心：逐一找最近的）。"""
    b = list(b)
    worst = 0.0
    for z in a:
        j = int(np.argmin([abs(z - w) for w in b]))
        worst = max(worst, abs(z - b[j]))
        b.pop(j)
    return worst


def match_mult(mine, exact, tol=1e-7):
    """依精確根的重數比對：重數 m 的根 r 取我的最近 m 個值，它們的平均要在 tol 內（重根的平均是穩定的），
    每一個要在 30·(1e−14·max(1, |r|))^(1/m) 內（重根的數值誤差約 ε^(1/m)）。"""
    mine = list(mine)
    uniq = {}
    for z in exact:
        key = (round(z.real, 9), round(z.imag, 9))
        uniq.setdefault(key, [z, 0])[1] += 1
    for z, m in uniq.values():
        d = np.abs(np.array(mine) - z)
        idx = np.argsort(d)[:m]
        pick = [mine[i] for i in idx]
        assert abs(np.mean(pick) - z) < tol * max(1, abs(z)), (z, m, pick)
        assert max(abs(w - z) for w in pick) < 30 * (1e-14 * max(1, abs(z))) ** (1 / m), (z, m, pick)
        for i in sorted(idx, reverse=True):
            mine.pop(i)
    assert not mine
    return True


def check():
    import time
    t0 = time.time()
    # 根：companion 的特徵值代回多項式
    for C in coef_batches([-1, 1], 12):
        R = poly_roots(C[:200])
        for c, r in zip(C[:200], R):
            assert np.abs(np.polyval(c, r)).max() < 1e-8
        break
    # Littlewood 根落在 1/2 < |z| < 2
    cnt = 0
    for C in coef_batches([-1, 1], 14):
        R = np.abs(poly_roots(C))
        assert R.min() > 0.5 and R.max() < 2.0
        cnt += R.size
    assert cnt == 14 * 2 ** 14
    # dragon：點數、對稱
    P = dragon(0.5 + 0.5j, 12)
    assert len(P) == 4096 and abs(P.sum()) < 1e-9
    # EKS：N = 1、2、3 的精確值 1、√2、1 + √2/2
    assert abs(eks_real(1) - 1) < 1e-12 and abs(eks_real(2) - math.sqrt(2)) < 1e-12
    assert abs(eks_real(3) - (1 + math.sqrt(2) / 2)) < 1e-12
    # 實 Ginibre 的模擬和 EKS 相符
    rng = np.random.default_rng(9)
    nreal = [int((np.abs(np.linalg.eigvals(rng.standard_normal((20, 20))).imag) < 1e-10).sum()) for _ in range(3000)]
    assert abs(np.mean(nreal) - eks_real(20)) < 0.08, (np.mean(nreal), eks_real(20))
    # GUE：∫ρ_N = N、∫x²ρ_N = N²/2
    x = np.linspace(-12, 12, 40001)
    for N in (1, 5, 12, 24):
        r = gue_density(N, x)
        assert abs(np.trapz(r, x) - N) < 1e-8 and abs(np.trapz(x * x * r, x) - N * N / 2) < 1e-6
    # MP：密度的矩 = Narayana
    for c in MP_C:
        a, b = (1 - math.sqrt(c)) ** 2, (1 + math.sqrt(c)) ** 2
        th = (np.arange(200000) + 0.5) * math.pi / 200000          # 中點法（c = 1 時端點 x = 0 有 x^(−1/2)）
        xx = (a + b) / 2 - (b - a) / 2 * np.cos(th)
        w = mp_density(c, xx) * (b - a) / 2 * np.sin(th)
        for k in range(0, 6):
            m = (xx ** k * w).sum() * math.pi / 200000
            want = 1.0 if k == 0 else narayana_moment(c, k)
            assert abs(m - want) < 1e-6, (c, k, m, want)
    # Wishart 的樣本矩接近 Narayana
    ev = wishart(200, 0.25, 30)
    assert abs((ev ** 2).mean() - narayana_moment(0.25, 2)) < 0.02
    # Kostlan：期望實根數 = √n（Edelman–Kostlan）；Kac 公式 vs 模擬
    _, A = random_poly_roots("kostlan", 36, 4000, 11)
    assert abs(real_root_count(A).mean() - 6) < 0.12
    _, A = random_poly_roots("kac", 36, 4000, 12)
    assert abs(real_root_count(A).mean() - kac_expected_real(36)) < 0.08, (real_root_count(A).mean(), kac_expected_real(36))
    # Wigner 猜測式：歸一化、平均 1
    s = np.linspace(0, 40, 800001)
    for beta in (0, 1, 2, 4):
        p = surmise(beta, s)
        assert abs(np.trapz(p, s) - 1) < 1e-6 and abs(np.trapz(s * p, s) - 1) < 1e-6
    # Szegő：根都靠近曲線，n 大時越靠近
    C = szego_curve(4000)
    for n in (20, 60):
        R = szego_roots(n)
        assert len(R) == n
        d = np.array([np.abs(C - z).min() for z in R])
        assert d.max() < (0.2 if n == 20 else 0.1), (n, d.max())
    # Newman–Rivlin：(z − 1)√(n/2) 最靠近 erfc 第一個零點的那個根，n = 100 比 n = 30 更近
    E = erfc_zeros(3)
    assert abs(E[0] - (-1.3548 + 1.9915j)) < 1e-3 and len(set(np.round(E, 6))) == 3, E
    dist = []
    for n in (30, 100):
        W = (szego_roots(n) - 1) * math.sqrt(n / 2)
        dist.append(np.abs(W - E[0]).min())
    assert dist[1] < dist[0] < 0.6, dist
    # 代數數：二次的不可約個數（高度 ≤ 2）用判別式不是平方數直接數
    q = 0
    for c in itertools.product(range(1, 3), range(-2, 3), range(-2, 3)):
        if c[2] == 0 or math.gcd(math.gcd(c[0], c[1]), c[2]) != 1:
            continue
        dsc = c[1] ** 2 - 4 * c[0] * c[2]
        if dsc < 0 or math.isqrt(dsc) ** 2 != dsc:
            q += 1
    _, _, _, cnt = algebraic_numbers(2, 2)
    assert q == cnt[(2, 1)] + cnt[(2, 2)], (q, cnt)
    S = _sage()
    if S is None:
        print("little_forms: data/little_forms_sage.json 不存在（Sage 未對照）")
    else:
        for key, polys in (("lw", "lw"), ("zo", "zo")):
            for c, rs in zip(S[key + "_in"], S[key]):
                mine = poly_roots(np.array([c], float))[0]
                match_mult(mine, [complex(*z) for z in rs])
        for M, rs in zip(S["boh_in"], S["boh"]):
            mine = np.linalg.eigvals(np.array(M, float))
            match_mult(mine, [complex(*z) for z in rs])
        for c, nr in zip(S["kac_int_in"], S["kac_int"]):
            assert real_root_count(np.array([c], float))[0] == nr, c
        for n, rs in S["szego"].items():
            assert match_roots(szego_roots(int(n)), [complex(*z) for z in rs]) < 1e-10, n
        _, _, _, cnt = algebraic_numbers(*ALG)
        for k, v in S["alg"].items():
            d, h = map(int, k.split(","))
            assert cnt.get((d, h), 0) == v, (k, cnt.get((d, h)), v)
        for N, vals in S["gue"].items():
            for xv, rv in vals:
                assert abs(gue_density(int(N), np.array([xv]))[0] - rv) < 1e-12
        for c, mom in S["mp"].items():
            cc = eval(c)
            for k, v in enumerate(mom, start=1):
                assert abs(narayana_moment(cc, k) - v) < 1e-12
        for N, v in S["eks"].items():
            assert abs(eks_real(int(N)) - v) < 1e-10, N
        for b, (a_, bb) in S["surmise"].items():
            assert abs(SURMISE[int(b)][0] - a_) < 1e-12 and abs(SURMISE[int(b)][1] - bb) < 1e-12
        print("little_forms: Sage", S["sage"], "全部相符")
    print(f"little_forms check ok  {time.time() - t0:.1f}s")


if __name__ == "__main__":
    check()
