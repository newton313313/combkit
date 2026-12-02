"""
lattice_forms.py —— 格與球堆積（latticeart）的數學：二維格的約化、Voronoi 胞、θ 級數、根格與 Leech 格、
LLL、Gauss 圓問題、可見格點、三維格的 Voronoi 胞、FCC／HCP 的疊層。

記號：格由基底的列向量 B（n × n）或 Gram 矩陣 G = B Bᵀ 給定；x 的範數 N(x) = xᵀ G x（長度的平方）。

    gauss_reduce(b1, b2)          二維的 Lagrange–Gauss 約化：回傳每一步的基底（最後 |b1| ≤ |b2| ≤ |b1 ± b2|）
    lll(B, delta)                 整數版 LLL（Cohen 演算法 2.6.7，沒有浮點）；回傳 (約化基底, 交換次數, d_i)
    gso_log2(B)、gso_log2_fast(d) Gram–Schmidt 長度的 log₂（分數精確算；或由 LLL 的 d_i 算）
    is_lll_reduced(B, delta)      用分數精確檢查 size 條件與 Lovász 條件
    hnf(B)                        整數列空間的 Hermite 標準形（判斷兩組基底是不是同一個格）
    voronoi_2d(b1, b2)            二維格的 Voronoi 胞（多邊形，原點為中心）
    tau_of(b1, b2)                基底比 τ = b2/b1（化到模群的基本區域）
    cartan(name)                  根格的 Gram 矩陣：A_n、D_n、E6、E7、E8（根的範數 2）；"Z2" 等單位格
    short_vectors(G, bound)       Fincke–Pohst 列舉 xᵀGx ≤ bound 的整數向量（只回傳一半：第一個非零座標 > 0）
    theta(G, N)                   θ 級數的係數 r(0), …, r(N)（範數 = 0 … N 的向量個數）
    leech_min_vectors()           由 Golay 碼構造 Leech 格的 196 560 個最短向量（座標 ×√8 的整數形式）與三種形狀的個數
    leech_pair_table()            196 560 個最短向量和兩個正交最短向量 a、b 的內積的 7 × 7 計數表
    leech_theta(N)                θ_Leech = E12 − (65520/691) Δ 的係數（n = 0 … N 對應範數 2n）
    center_density(G)             中心密度 δ = (μ/4)^{n/2}/√det（μ 是最小範數）
    gauss_circle(R)               x² + y² ≤ r² 的格點數 N(r) 與誤差 N(r) − πr²
    visible(R)                    |x|, |y| ≤ R 中 gcd(x, y) = 1 的點（可見格點）
    voronoi_3d(name)              三維格（sc、bcc、fcc、hex）的 Voronoi 胞的頂點與面
    stacking(seq, n)              ABC… 疊層：每層的球心（FCC = ABC、HCP = AB）
    sage_input(path)、check()     核對（含讀 data/lattice_forms_sage.json，SageMath 10.9 算的）
"""
import itertools
import json
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（latticeart 的 12 張）
REDUCE_BASES = (((65, 27), (105, 45)), ((100, 44), (72, 33)), ((43, 104), (28, 65)), ((17, 72), (12, 56)),
                ((100, 56), (73, 42)), ((27, 70), (14, 40)))      # 六個格的長扁基底（約化後 τ 各不相同）
LLL_DIM = 40
LLL_BITS = (40, 80, 160, 400)                   # LLL 圖的四條線：knapsack 格的位元數
ROOT = ("Z1", "A2", "A3", "D4", "D5", "E6", "E7", "E8")
THETA = (("Z2", 30), ("A2", 30), ("D4", 30), ("E8", 20))
GAUSS_R = 400
VIS_R = 36


# ================================================================ 二維約化
def gauss_reduce(b1, b2):
    b1, b2 = np.array(b1, np.int64), np.array(b2, np.int64)
    steps = [(b1.copy(), b2.copy())]
    if b1 @ b1 > b2 @ b2:
        b1, b2 = b2, b1
        steps.append((b1.copy(), b2.copy()))
    while True:
        m = int(round(Fraction(int(b1 @ b2), int(b1 @ b1))))
        if m:
            b2 = b2 - m * b1
            steps.append((b1.copy(), b2.copy()))
        if b2 @ b2 < b1 @ b1:
            b1, b2 = b2, b1
            steps.append((b1.copy(), b2.copy()))
        else:
            return steps


def tau_of(b1, b2):
    z1, z2 = complex(*b1), complex(*b2)
    t = z2 / z1
    if t.imag < 0:
        t = t.conjugate()
    for _ in range(100):
        t = t - math.floor(t.real + 0.5)
        if abs(t) < 1 - 1e-12:
            t = -1 / t
        else:
            break
    return t


def voronoi_2d(b1, b2):
    """以 ±b1、±b2、±(b1+b2)、±(b1−b2) 為鄰居的半平面交（約化基底時這些已經足夠）。"""
    b1, b2 = np.asarray(b1, float), np.asarray(b2, float)
    vecs = [b1, b2, b1 + b2, b1 - b2]
    vecs += [-v for v in vecs]
    # 多邊形：從大正方形開始逐一切
    R = 10 * max(np.linalg.norm(b1), np.linalg.norm(b2))
    P = [np.array(p) for p in ((-R, -R), (R, -R), (R, R), (-R, R))]
    for v in vecs:
        c = v @ v / 2
        out = []
        n = len(P)
        for i in range(n):
            p, q = P[i], P[(i + 1) % n]
            fp, fq = p @ v - c, q @ v - c
            if fp <= 1e-12:
                out.append(p)
            if fp * fq < 0:
                t = fp / (fp - fq)
                out.append(p + t * (q - p))
        P = out
    return np.array(P)


# ================================================================ LLL
def gso(B):
    B = np.asarray(B, float)
    n = len(B)
    Bs = np.zeros_like(B)
    mu = np.zeros((n, n))
    for i in range(n):
        v = B[i].copy()
        for j in range(i):
            mu[i, j] = B[i] @ Bs[j] / (Bs[j] @ Bs[j])
            v -= mu[i, j] * Bs[j]
        Bs[i] = v
    return Bs, mu


def gso_log2(B):
    """log₂‖b_i*‖，用整數 Gram 行列式 d_i 精確算（log₂ d_i − log₂ d_{i−1}）/2。"""
    n = len(B)
    M = [[Fraction(int(x)) for x in r] for r in B]
    dots = [[sum(a * c for a, c in zip(M[i], M[j])) for j in range(n)] for i in range(n)]
    out = []
    Bs = []
    for i in range(n):
        v = list(M[i])
        for j in range(i):
            mu = sum(a * c for a, c in zip(M[i], Bs[j])) / sum(a * a for a in Bs[j])
            v = [a - mu * c for a, c in zip(v, Bs[j])]
        Bs.append(v)
        nn = sum(a * a for a in v)
        out.append((math.log2(nn.numerator) - math.log2(nn.denominator)) / 2)
    return np.array(out)


def gso_log2_fast(d):
    """由 lll() 回傳的 d 算 log₂‖b_i*‖。"""
    return np.array([(math.log2(d[i]) - math.log2(d[i - 1])) / 2 for i in range(1, len(d))])


def lll(B, delta=Fraction(99, 100)):
    """整數版 LLL（Cohen《A Course in Computational Algebraic Number Theory》演算法 2.6.7，de Weger）：
    全部用整數 d_i = det(Gram 的前 i 階) 與 λ_ij = d_j μ_ij，沒有浮點誤差。回傳 (約化基底, 交換次數, d)；
    ‖b_i*‖² = d_i / d_{i−1}。"""
    p_, q_ = delta.numerator, delta.denominator
    b = [None] + [list(map(int, r)) for r in B]
    n = len(B)
    dot = lambda x, y: sum(u * v for u, v in zip(x, y))   # noqa: E731
    d = [1] + [0] * n
    lam = [[0] * (n + 1) for _ in range(n + 1)]
    d[1] = dot(b[1], b[1])
    k, kmax, swaps = 2, 1, 0

    def redi(k, l):
        if 2 * abs(lam[k][l]) > d[l]:
            q = (2 * lam[k][l] + d[l]) // (2 * d[l])
            b[k] = [x - q * y for x, y in zip(b[k], b[l])]
            lam[k][l] -= q * d[l]
            for i in range(1, l):
                lam[k][i] -= q * lam[l][i]

    def swapi(k):
        b[k], b[k - 1] = b[k - 1], b[k]
        for j in range(1, k - 1):
            lam[k][j], lam[k - 1][j] = lam[k - 1][j], lam[k][j]
        la = lam[k][k - 1]
        Bv = (d[k - 2] * d[k] + la * la) // d[k - 1]
        for i in range(k + 1, kmax + 1):
            t = lam[i][k]
            lam[i][k] = (d[k] * lam[i][k - 1] - la * t) // d[k - 1]
            lam[i][k - 1] = (Bv * t + la * lam[i][k]) // d[k]
        d[k - 1] = Bv

    while k <= n:
        if k > kmax:
            kmax = k
            for j in range(1, k + 1):
                u = dot(b[k], b[j])
                for i in range(1, j):
                    u = (d[i] * u - lam[k][i] * lam[j][i]) // d[i - 1]
                if j < k:
                    lam[k][j] = u
                else:
                    d[k] = u
                    assert u != 0, "dependent vectors"
        while True:
            redi(k, k - 1)
            if q_ * d[k] * d[k - 2] < p_ * d[k - 1] ** 2 - q_ * lam[k][k - 1] ** 2:
                swapi(k)
                swaps += 1
                k = max(2, k - 1)
            else:
                for l in range(k - 2, 0, -1):
                    redi(k, l)
                k += 1
                break
    return [r for r in b[1:]], swaps, d


def is_lll_reduced(B, delta=Fraction(99, 100)):
    B = [[Fraction(int(x)) for x in b] for b in B]
    n = len(B)
    Bs = []
    mu = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        v = list(B[i])
        for j in range(i):
            d = sum(a * a for a in Bs[j])
            mu[i][j] = sum(a * b for a, b in zip(B[i], Bs[j])) / d
            v = [a - mu[i][j] * b for a, b in zip(v, Bs[j])]
        Bs.append(v)
    for i in range(n):
        for j in range(i):
            if abs(mu[i][j]) > Fraction(1, 2):
                return False
    for k in range(1, n):
        lhs = sum(a * a for a in Bs[k])
        rhs = (delta - mu[k][k - 1] ** 2) * sum(a * a for a in Bs[k - 1])
        if lhs < rhs:
            return False
    return True


def hnf(B):
    """列空間的 Hermite 標準形（上三角、主元為正、主元上方的元素在 [0, 主元)）。"""
    A = [list(map(int, b)) for b in B]
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        # 對第 c 行，用 r 以下的列做 gcd 消去
        while True:
            rows = [i for i in range(r, m) if A[i][c] != 0]
            if not rows:
                break
            p = min(rows, key=lambda i: abs(A[i][c]))
            A[r], A[p] = A[p], A[r]
            done = True
            for i in range(r + 1, m):
                if A[i][c]:
                    q = A[i][c] // A[r][c]
                    A[i] = [a - q * b for a, b in zip(A[i], A[r])]
                    if A[i][c]:
                        done = False
            if done:
                break
        if r < m and A[r][c] != 0:
            if A[r][c] < 0:
                A[r] = [-a for a in A[r]]
            for i in range(r):
                q = A[i][c] // A[r][c]
                A[i] = [a - q * b for a, b in zip(A[i], A[r])]
            r += 1
        if r == m:
            break
    return [row for row in A if any(row)]


def knapsack_basis(n=LLL_DIM, seed=29, bits=None):
    """Goldstein–Mayer 型的隨機格：第一列 (q, 0, …, 0)、其他列 (x_i, e_i)，q 是大質數（LLL 的典型測試）。"""
    import random
    rnd = random.Random(seed)
    bits = bits or 10 * n
    q = (1 << bits) + 297                      # 不需要是質數；只要夠大
    B = [[q] + [0] * (n - 1)]
    for i in range(1, n):
        x = rnd.getrandbits(bits) % q
        row = [x] + [0] * (n - 1)
        row[i] = 1
        B.append(row)
    return B


# ================================================================ 根格、θ 級數
def cartan(name):
    t, n = name[0], int(name[1:])
    if t == "Z":
        return np.eye(n, dtype=np.int64)
    G = 2 * np.eye(n, dtype=np.int64)
    if t == "A":
        for i in range(n - 1):
            G[i, i + 1] = G[i + 1, i] = -1
    elif t == "D":
        for i in range(n - 2):
            G[i, i + 1] = G[i + 1, i] = -1
        G[n - 3, n - 1] = G[n - 1, n - 3] = -1
    elif t == "E":
        # Bourbaki：1-3-4-5-6-…，2 接在 4 上
        order = [0, 2, 3, 4, 5, 6, 7][:n - 1]
        for a, b in zip(order[:-1], order[1:]):
            G[a, b] = G[b, a] = -1
        G[1, 3] = G[3, 1] = -1
    return G


def short_vectors(G, bound):
    """Fincke–Pohst：xᵀGx ≤ bound 的全部整數向量（含 0 與 ±），回傳 (向量, 範數)。"""
    G = np.asarray(G, float)
    n = len(G)
    # Q = LDLᵀ 的形式：xᵀGx = Σ q_ii (x_i + Σ_{j>i} q_ij x_j)²
    Q = G.copy()
    q = np.zeros((n, n))
    for i in range(n):
        q[i, i] = Q[i, i]
        for j in range(i + 1, n):
            q[i, j] = Q[i, j] / Q[i, i]
        for j in range(i + 1, n):
            for k in range(j, n):
                Q[j, k] -= q[i, j] * q[i, k] * q[i, i]
                Q[k, j] = Q[j, k]
    out = []
    x = [0] * n

    def rec(i, rem):
        if i < 0:
            out.append(tuple(x))
            return
        c = -sum(q[i, j] * x[j] for j in range(i + 1, n))
        r = math.sqrt(max(rem, 0) / q[i, i])
        for v in range(math.ceil(c - r - 1e-9), math.floor(c + r + 1e-9) + 1):
            x[i] = v
            rr = rem - q[i, i] * (v - c) ** 2
            if rr >= -1e-9:
                rec(i - 1, rr)
        x[i] = 0

    rec(n - 1, bound)
    X = np.array(out, np.int64)
    Gi = np.asarray(G).round().astype(np.int64) if np.allclose(G, np.round(G)) else None
    N = np.einsum("ij,jk,ik->i", X, Gi if Gi is not None else G, X)
    return X, N


@lru_cache(maxsize=None)
def theta(name, N):
    G = cartan(name)
    _, nm = short_vectors(G, N)
    return np.bincount(np.asarray(nm, np.int64), minlength=N + 1)[:N + 1]


def sigma(k, n):
    return sum(d ** k for d in range(1, n + 1) if n % d == 0)


def leech_theta(N=6):
    """θ_Leech(q) = Σ_n a_n q^n（q^n ↔ 範數 2n）= E12 − (65520/691)Δ；E12 = 1 + (65520/691)Σσ11(n)q^n。"""
    tau = [0] * (N + 1)
    # Δ = q ∏(1 − q^n)^24
    P = [1] + [0] * N
    for m in range(1, N + 1):
        for _ in range(24):
            for i in range(N, m - 1, -1):
                P[i] -= P[i - m]
    for i in range(1, N + 1):
        tau[i] = P[i - 1]
    a = [Fraction(1)] + [Fraction(65520, 691) * (sigma(11, n) - tau[n]) for n in range(1, N + 1)]
    assert all(x.denominator == 1 for x in a)
    return [int(x) for x in a]


@lru_cache(maxsize=None)
def leech_min_vectors():
    """Leech 格（座標乘 √8）：形狀 (±2⁸, 0¹⁶)（八元組上偶數個負號）、(∓3, ±1²³)、(±4, ±4, 0²²)。
    (∓3, ±1²³)：從 (−3, 1²³) 在位置 i 的向量出發，在 Golay 碼字 c 的位置上翻號。"""
    try:
        from combkit import graph_forms as gf
    except ModuleNotFoundError:
        import sys
        sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
        from combkit import graph_forms as gf
    gen = gf.golay()
    words = []
    for m in range(1 << 12):
        v = 0
        for i, g in enumerate(gen):
            if m >> i & 1:
                v ^= g
        words.append(v)
    vecs = []
    shape = {"2^8": 0, "3,1^23": 0, "4^2": 0}
    for w in words:
        if bin(w).count("1") == 8:
            pos = [i for i in range(24) if w >> i & 1]
            for signs in itertools.product((1, -1), repeat=8):
                if signs.count(-1) % 2 == 0:
                    v = [0] * 24
                    for p, s in zip(pos, signs):
                        v[p] = 2 * s
                    vecs.append(v)
                    shape["2^8"] += 1
    for w in words:
        for i in range(24):
            v = [1] * 24
            v[i] = -3
            for p in range(24):
                if w >> p & 1:
                    v[p] = -v[p]
            vecs.append(v)
            shape["3,1^23"] += 1
    for i in range(24):
        for j in range(i + 1, 24):
            for si in (4, -4):
                for sj in (4, -4):
                    v = [0] * 24
                    v[i], v[j] = si, sj
                    vecs.append(v)
                    shape["4^2"] += 1
    return np.array(vecs, np.int8), shape


def leech_pair_table():
    """取兩個正交的最短向量 a、b（⟨a, b⟩ = 0），數 196 560 個最短向量 x 的 (⟨x, a⟩, ⟨x, b⟩)（座標 ×√8，內積 ∈ {0, ±8, ±16, ±32}）。
    回傳 7 × 7 的計數表（列 ⟨x,a⟩、行 ⟨x,b⟩ 依 −32, −16, −8, 0, 8, 16, 32）與 a、b。"""
    V, _ = leech_min_vectors()
    V = V.astype(np.int64)
    a = V[0]
    ip = V @ a
    b = V[np.flatnonzero(ip == 0)[0]]
    vals = [-32, -16, -8, 0, 8, 16, 32]
    idx = {v: i for i, v in enumerate(vals)}
    M = np.zeros((7, 7), np.int64)
    for u, w in zip(ip.tolist(), (V @ b).tolist()):
        M[idx[u], idx[w]] += 1
    return M, a, b


def center_density(G, mu=None):
    G = np.asarray(G, float)
    n = len(G)
    if mu is None:
        X, N = short_vectors(G, 2 * G.diagonal().max())
        mu = N[N > 0].min()
    return (mu / 4) ** (n / 2) / math.sqrt(np.linalg.det(G))


def kissing(G):
    X, N = short_vectors(G, 2 * np.asarray(G).diagonal().max())
    mu = N[N > 0].min()
    return int((N == mu).sum()), int(mu)


# ================================================================ Gauss 圓、可見點
def r2_counts(M):
    """r₂(n)，n ≤ M：x² + y² = n 的整數解個數（直接數）。"""
    s = math.isqrt(M)
    x = np.arange(-s, s + 1)
    n = (x[:, None] ** 2 + x[None, :] ** 2).ravel()
    return np.bincount(n[n <= M], minlength=M + 1)


def gauss_circle(R=GAUSS_R, samples=4000):
    r2 = r2_counts(R * R)
    cum = np.cumsum(r2)
    r = np.linspace(1, R, samples)
    Nr = cum[np.floor(r * r).astype(int)]
    return r, Nr, Nr - math.pi * r * r


def visible(R=VIS_R):
    x = np.arange(-R, R + 1)
    X, Y = np.meshgrid(x, x)
    g = np.gcd(X, Y)
    return X, Y, g


# ================================================================ 三維
LAT3 = {
    "sc": np.eye(3),
    "bcc": np.array([[1, 1, -1], [1, -1, 1], [-1, 1, 1]], float) / 2,
    "fcc": np.array([[1, 1, 0], [1, 0, 1], [0, 1, 1]], float) / 2,
    "hex": np.array([[1, 0, 0], [0.5, math.sqrt(3) / 2, 0], [0, 0, math.sqrt(8 / 3)]]),
}


def voronoi_3d(name):
    """Voronoi 胞 = ∩ {x : x·v ≤ |v|²/2}，v 取所有係數在 [−2, 2] 的非零格向量；用 scipy 的半空間交。
    回傳 (頂點, 面（頂點編號，逆時針）, 每個面的鄰居向量)。"""
    from scipy.spatial import HalfspaceIntersection, ConvexHull
    B = LAT3[name]
    V = [np.array(c) @ B for c in itertools.product(range(-2, 3), repeat=3) if any(c)]
    H = np.array([np.r_[v, -(v @ v) / 2] for v in V])
    hs = HalfspaceIntersection(H, np.zeros(3))
    P = hs.intersections
    # 去掉重複點
    U = []
    for p in P:
        if not any(np.linalg.norm(p - q) < 1e-9 for q in U):
            U.append(p)
    U = np.array(U)
    # 面：剛好被某個 v 支撐（v·x = |v|²/2）的頂點
    faces, nbrs = [], []
    for v in V:
        on = [i for i, p in enumerate(U) if abs(p @ v - (v @ v) / 2) < 1e-9]
        if len(on) >= 3:
            c = U[on].mean(0)
            nrm = v / np.linalg.norm(v)
            a = U[on[0]] - c
            a /= np.linalg.norm(a)
            b = np.cross(nrm, a)
            ang = [math.atan2((U[i] - c) @ b, (U[i] - c) @ a) for i in on]
            faces.append([on[i] for i in np.argsort(ang)])
            nbrs.append(v)
    ConvexHull(U)                                  # 確認是三維的凸體
    return U, faces, nbrs


def f_vector3(U, faces):
    E = set()
    for f in faces:
        for a, b in zip(f, f[1:] + f[:1]):
            E.add((min(a, b), max(a, b)))
    return (len(U), len(E), len(faces))


def stacking(seq="ABC", rows=7, cols=9):
    """六角層 A、B、C 的球心（單位：球直徑 1）；B 移 (½, √3/6)，C 移 (1, √3/3)。"""
    off = {"A": (0.0, 0.0), "B": (0.5, math.sqrt(3) / 6), "C": (1.0, math.sqrt(3) / 3)}
    layers = []
    for k, s in enumerate(seq):
        dx, dy = off[s]
        P = [(i + 0.5 * (j % 2) + dx, j * math.sqrt(3) / 2 + dy) for j in range(rows) for i in range(cols)]
        layers.append((s, np.array(P), k * math.sqrt(2 / 3)))
    return layers


# ================================================================ Sage 的輸入與核對
def sage_input(path):
    B = knapsack_basis()
    R, _, _ = lll(B)
    data = {"reduce": [list(map(list, b)) for b in REDUCE_BASES],
            "lll_in": [list(map(int, r)) for r in B], "lll_out": [list(map(int, r)) for r in R],
            "root": list(ROOT), "theta": [list(t) for t in THETA],
            "vor3": list(LAT3), "gauss_R": 60}
    Path(path).write_text(json.dumps(data), encoding="utf-8")


def _sage():
    p = DATA / "lattice_forms_sage.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


KISS = {"Z1": 2, "A2": 6, "A3": 12, "D4": 24, "D5": 40, "E6": 72, "E7": 126, "E8": 240}


def check():
    import time
    t0 = time.time()
    # Gauss 約化：最後一步 |b1| ≤ |b2| ≤ |b1 ± b2|，面積不變
    for b1, b2 in REDUCE_BASES:
        st = gauss_reduce(b1, b2)
        a, b = st[-1]
        assert a @ a <= b @ b <= min((a + b) @ (a + b), (a - b) @ (a - b))
        d0 = abs(b1[0] * b2[1] - b1[1] * b2[0])
        assert abs(int(a[0] * b[1] - a[1] * b[0])) == d0
        t = tau_of(a, b)
        assert abs(t.real) <= 0.5 + 1e-12 and abs(t) >= 1 - 1e-12
    # Voronoi：面積 = 行列式
    for b1, b2 in REDUCE_BASES:
        a, b = gauss_reduce(b1, b2)[-1]
        P = voronoi_2d(a, b)
        x, y = P[:, 0], P[:, 1]
        area = 0.5 * abs((x * np.roll(y, -1) - np.roll(x, -1) * y).sum())
        assert abs(area - abs(a[0] * b[1] - a[1] * b[0])) < 1e-9
    # LLL：精確檢查、同一個格
    B = knapsack_basis(16, 7, 120)
    Rr, _, dd = lll(B)
    assert is_lll_reduced(Rr) and hnf(Rr) == hnf(B)
    assert np.allclose(gso_log2(Rr), gso_log2_fast(dd))
    # 根格：kissing 數、行列式
    for name, k in KISS.items():
        kk, mu = kissing(cartan(name))
        assert kk == k, (name, kk)
    assert round(np.linalg.det(cartan("E8"))) == 1
    # θ：E8 = E4 = 1 + 240 Σ σ3(n) q^n（範數 2n）
    th = theta("E8", 12)
    assert list(th[::2]) == [1] + [240 * sigma(3, n) for n in range(1, 7)], th
    # A2：r(n) = 6 Σ_{d|n} χ₋₃(d)（範數 2n ↔ x² + xy + y² = n）
    th = theta("A2", 30)
    chi = lambda d: 0 if d % 3 == 0 else (1 if d % 3 == 1 else -1)   # noqa: E731
    for n in range(1, 16):
        assert th[2 * n] == 6 * sum(chi(d) for d in range(1, n + 1) if n % d == 0)
    # Leech：196 560 個最短向量、三種形狀、θ
    V, shape = leech_min_vectors()
    assert len(V) == 196560 and shape == {"2^8": 97152, "3,1^23": 98304, "4^2": 1104}, shape
    assert ((V.astype(np.int64) ** 2).sum(1) == 32).all()
    assert len({tuple(v) for v in V.tolist()}) == 196560
    rng = np.random.default_rng(1)
    S = V[rng.choice(len(V), 3000, replace=False)].astype(np.int64)
    ip = S @ S.T
    np.fill_diagonal(ip, 0)
    ip = ip[ip != -32]                                       # 抽樣裡可能有 v 與 −v
    assert np.abs(ip).max() <= 16 and (ip % 8 == 0).all()   # 最短向量兩兩夾角 ≥ 60°；內積 ∈ 8ℤ（格是整的）
    assert leech_theta(4) == [1, 0, 196560, 16773120, 398034000]
    # 和一個最短向量的內積分布 1、4600、47104、93150、47104、4600、1（Leech 格的最短向量是球面 11-設計）
    M, a, b = leech_pair_table()
    assert list(M.sum(1)) == [1, 4600, 47104, 93150, 47104, 4600, 1] and list(M.sum(0)) == list(M.sum(1))
    assert M.sum() == 196560 and (M == M.T).all()
    # Gauss 圓：N(r) 和直接數相同
    r, Nr, err = gauss_circle(50, 200)
    x = np.arange(-50, 51)
    for rv, nv in zip(r[::37], Nr[::37]):
        assert nv == int((x[:, None] ** 2 + x[None, :] ** 2 <= rv * rv).sum())
    # 可見點的比例 → 6/π²
    X, Y, g = visible(300)
    assert abs((g == 1).mean() - 6 / math.pi ** 2) < 0.003
    # 三維 Voronoi 胞：f-向量與體積 = 行列式
    want = {"sc": (8, 12, 6), "bcc": (24, 36, 14), "fcc": (14, 24, 12), "hex": (12, 18, 8)}
    from scipy.spatial import ConvexHull
    for name, f in want.items():
        U, F, _ = voronoi_3d(name)
        assert f_vector3(U, F) == f, (name, f_vector3(U, F))
        assert abs(ConvexHull(U).volume - abs(np.linalg.det(LAT3[name]))) < 1e-9
    S_ = _sage()
    if S_ is None:
        print("lattice_forms: data/lattice_forms_sage.json 不存在（Sage 未對照）")
    else:
        for (b1, b2), red in zip(REDUCE_BASES, S_["reduce"]):
            a, b = gauss_reduce(b1, b2)[-1]
            G = [[int(a @ a), int(a @ b)], [int(a @ b), int(b @ b)]]
            # Sage 的 LLL 結果的 Gram 矩陣：對角線相同，非對角線差一個號
            assert G[0][0] == red[0][0] and G[1][1] == red[1][1] and abs(G[0][1]) == abs(red[0][1]), (G, red)
        assert S_["lll_ok"] and S_["lll_same"]
        for name, (det, mu, kiss) in S_["root"].items():
            G = cartan(name)
            kk, m = kissing(G)
            assert round(np.linalg.det(G)) == det and m == mu and kk == kiss, name
        for name, coeffs in S_["theta"].items():
            n = len(coeffs) - 1
            assert list(theta(name, n)) == coeffs, name
        assert leech_theta(len(S_["leech"]) - 1) == S_["leech"]
        for name, f in S_["vor3"].items():
            U, F, _ = voronoi_3d(name)
            assert list(f_vector3(U, F)) == f, name
        r, Nr, _ = gauss_circle(60, 60)
        r2s = S_["r2"]
        assert list(r2_counts(len(r2s) - 1)) == r2s
        print("lattice_forms: Sage", S_["sage"], "全部相符")
    print(f"lattice_forms check ok  {time.time() - t0:.1f}s")


if __name__ == "__main__":
    check()
