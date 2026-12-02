"""
spin_forms.py —— 自旋玻璃的超度量樹（spinart）的數學：Sherrington–Kirkpatrick 模型
H(σ) = −Σ_{i<j} J_ij σ_i σ_j，J_ij ~ N(0, 1/N)（小 N 全部窮舉）。

耦合由固定的線性同餘亂數 + Box–Muller 產生（sk_couplings(N, seed)），SageMath 腳本用同一個公式重建同一組 J。

    sk_couplings(N, seed)              對稱的 J（對角是 0）
    energies(J)                        全部 2^N 個組態的能量：組態的編號 x 的第 i 個位元是 1 ⇔ σ_i = −1
                                        （先把自旋分成前後兩半，E = E_a + E_b − a·J_ab·b，回傳 (2^N1, 2^N2) 的矩陣）
    gray(n)                            Gray 碼的順序
    local_minima(J, E)                 單一自旋翻轉下的局部極小值（每個自旋 σ_i h_i ≥ 0）
    descent(J, E)                      最陡下降的終點（每個組態落在哪一個極小值）與盆地大小
    barrier_tree(J, E, K, fold)        最低的 K 個極小值之間的能障（超度量）：依能量由低到高加入組態、
                                        用 union-find 合併超立方體上的鄰居；回傳合併事件 [(能障, 極小值 a, 極小值 b)]；
                                        fold：σ 和 −σ 視為同一個（折疊的超立方體）
    overlap_dist(E, beta, N)           兩個獨立複本的重疊 q 的分佈 P_J(q)（Walsh–Hadamard 轉換做 XOR 卷積，精確）
    thermo(E, betas)                   每個 β 的 (自由能, 能量, 熵) / N
    glauber_gap(J, beta)               連續時間熱浴 Glauber 動力學的譜隙（每個自旋以速率 1/N 嘗試翻轉）
    gauss(f, a, b)                     E_z f(a z + b)（在 x = a z + b 上的細格點梯形法）
    rs_q(T, h)、at_line(h)             RS 方程 q = E tanh²(β(√q z + h)) 的解、de Almeida–Thouless 線
    rs_thermo(T)                       RS 的自由能、能量、熵（h = 0）
    rsb1(T)                            1RSB（h = 0，q0 = 0）：q1、m 與自由能
    ground_states(Ns, samples)         窮舉的基態能量 E0/N
    check()                            所有核對（含讀 data/spin_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（spinart 的 12 張）
HERO_N, HERO_SEED = 20, 5                 # 01、03、04 用同一個樣本（局部極小值多）
DOS_N, DOS_SEED = 24, 1
TREE_K = 60
PQ_N, PQ_T, PQ_SEEDS = 20, 0.4, (1, 2, 3, 4, 5, 6)
OVL_N, OVL_SEED = 24, 1                   # 06：全部的局部極小值（σ ≡ −σ）
RMT_N = 2000
GAP_NS, GAP_SAMPLES = (6, 8, 10, 12), 6
GAP_BETAS = tuple(np.round(np.linspace(0.1, 2.0, 20), 3))
GS_NS, GS_SAMPLES = tuple(range(8, 27, 2)), 40
PARISI_E0 = -0.7631667                     # 文獻值（Crisanti–Rizzo 2002），只當參考線


# ================================================================ 耦合
def lcg_uniform(seed, k):
    """x ← (1103515245 x + 12345) mod 2^31，u = (x + ½)/2^31；回傳 k 個。"""
    x = (seed * 2654435761 + 12345) % 2 ** 31
    out = []
    for _ in range(k):
        x = (1103515245 * x + 12345) % 2 ** 31
        out.append((x + 0.5) / 2 ** 31)
    return out


@lru_cache(maxsize=None)
def _couplings(N, seed):
    m = N * (N - 1) // 2
    u = lcg_uniform(seed, 2 * m)
    z = [math.sqrt(-2 * math.log(u[2 * k])) * math.cos(2 * math.pi * u[2 * k + 1]) for k in range(m)]
    J = np.zeros((N, N))
    k = 0
    for i in range(N):
        for j in range(i + 1, N):
            J[i, j] = J[j, i] = z[k] / math.sqrt(N)
            k += 1
    J.setflags(write=False)
    return J


def sk_couplings(N, seed):
    return _couplings(N, seed)


# ================================================================ 窮舉
def spins(n):
    """2^n × n 的 ±1：第 x 列的第 i 個是 1 − 2·(x 的第 i 個位元)。"""
    x = np.arange(2 ** n, dtype=np.int64)
    return (1 - 2 * ((x[:, None] >> np.arange(n)) & 1)).astype(np.float64)


def energies(J):
    """(E_a + E_b − a J_ab b) 的矩陣：列 = 前 N1 個自旋的組態、欄 = 後 N2 個；組態 x = a + 2^N1·b。"""
    N = len(J)
    n1 = N // 2
    A, B = spins(n1), spins(N - n1)
    Ja, Jb, Jab = J[:n1, :n1], J[n1:, n1:], J[:n1, n1:]
    Ea = -0.5 * np.einsum("ki,ij,kj->k", A, Ja, A)
    Eb = -0.5 * np.einsum("ki,ij,kj->k", B, Jb, B)
    return Ea[:, None] + Eb[None, :] - (A @ Jab) @ B.T


def flat(E):
    """矩陣 → 依組態編號 x = a + 2^N1·b 排的一維陣列。"""
    return np.ascontiguousarray(E.T).ravel()


def gray(n):
    r = np.arange(2 ** n, dtype=np.int64)
    return r ^ (r >> 1)


def fields(J):
    """全部組態的局部場 h = J σ（2^N × N）。"""
    S = spins(len(J))
    return S, S @ J


def local_minima(J, Ef=None, chunk=1 << 20):
    """單一自旋翻轉下的局部極小值（σ_i h_i ≥ 0），分塊算（N = 24 也不會吃光記憶體）。"""
    N = len(J)
    out = []
    for x0 in range(0, 2 ** N, chunk):
        x = np.arange(x0, min(x0 + chunk, 2 ** N), dtype=np.int64)
        S = (1 - 2 * ((x[:, None] >> np.arange(N)) & 1)).astype(np.float64)
        ok = ((S * (S @ J)) >= 0).all(1)
        out.append(x[ok])
    return np.concatenate(out)


def descent(J, Ef):
    """最陡下降：每個組態翻轉讓能量下降最多的自旋（ΔE_i = 2σ_i h_i），直到局部極小。回傳 (終點, 盆地大小 dict)。"""
    N = len(J)
    S, Hl = fields(J)
    dE = 2 * S * Hl
    k = dE.argmin(1)
    better = dE[np.arange(len(dE)), k] < 0
    x = np.arange(2 ** N, dtype=np.int64)
    nxt = np.where(better, x ^ (np.int64(1) << k.astype(np.int64)), x)
    while True:
        n2 = nxt[nxt]
        if np.array_equal(n2, nxt):
            break
        nxt = n2
    mins, cnt = np.unique(nxt, return_counts=True)
    return nxt, dict(zip(mins.tolist(), cnt.tolist()))


def barrier_tree(J, Ef, K, fold=False):
    """最低的 K 個局部極小值之間的能障。組態依能量由低到高加入；加入 v 時和已加入的鄰居合併。
    兩個各含極小值的分量合併時，記錄 (E_v, 兩邊最低的極小值)。回傳 (極小值（依能量排序）, 事件)。"""
    N = len(J)
    mins = local_minima(J)
    n_nodes = 2 ** N
    if fold:                                    # σ ≡ −σ：只留最後一個自旋 = +1 的組態；翻最後一個自旋 = 翻其他全部
        n_nodes = 2 ** (N - 1)
        mins = mins[mins < n_nodes]
    mins = mins[np.argsort(Ef[mins])][:K]
    keep = set(mins.tolist())
    order = np.argsort(Ef[:n_nodes], kind="stable")
    par = [-1] * n_nodes
    best = {}                                   # 根 → 這個分量裡最低的「保留的極小值」
    events = []

    def find(a):
        r = a
        while par[r] != r:
            r = par[r]
        while par[a] != r:
            par[a], a = r, par[a]
        return r
    bits = [1 << i for i in range(N - 1)] + ([(1 << (N - 1)) - 1] if fold else [1 << (N - 1)])
    for v in order.tolist():
        par[v] = v
        if v in keep:
            best[v] = v
        for b in bits:
            u = v ^ b
            if par[u] < 0:
                continue
            ru, rv = find(u), find(v)
            if ru == rv:
                continue
            bu, bv = best.get(ru), best.get(rv)
            if bu is not None and bv is not None:
                events.append((float(Ef[v]), bu, bv))
            par[ru] = rv
            lo = [m for m in (bu, bv) if m is not None]
            if lo:
                best[rv] = min(lo, key=lambda m: Ef[m])
            best.pop(ru, None)
        if len(events) == len(mins) - 1:
            break
    return mins, events


def fwht(a):
    a = np.array(a, np.float64)
    n = len(a)
    h = 1
    while h < n:
        a = a.reshape(-1, 2, h)
        a = np.stack([a[:, 0] + a[:, 1], a[:, 0] - a[:, 1]], 1)
        a = a.reshape(n)
        h *= 2
    return a


def popcount(x):
    x = np.asarray(x, np.int64)
    c = np.zeros_like(x)
    while x.any():
        c += x & 1
        x = x >> 1
    return c


def overlap_dist(Ef, beta, N):
    """P_J(q)：q = 1 − 2d/N，d = 兩個獨立 Gibbs 複本的 Hamming 距離。回傳 (q, P)。"""
    w = np.exp(-beta * (Ef - Ef.min()))
    p = w / w.sum()
    conv = fwht(fwht(p) ** 2) / len(p)
    d = popcount(np.arange(len(p)))
    P = np.bincount(d, weights=conv, minlength=N + 1)
    return 1 - 2 * np.arange(N + 1) / N, P


def thermo(Ef, betas, N):
    E0 = Ef.min()
    out = []
    for b in betas:
        w = np.exp(-b * (Ef - E0))
        Z = w.sum()
        f = (E0 - math.log(Z) / b) / N
        u = (w * Ef).sum() / Z / N
        out.append((f, u, b * (u - f)))
    return np.array(out)


# ================================================================ Glauber 的譜隙
def glauber_gap(J, beta):
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import eigsh
    N = len(J)
    S, Hl = fields(J)
    dE = 2 * S * Hl                                   # 翻轉第 i 個自旋的能量變化
    rate = 1.0 / (1.0 + np.exp(beta * dE)) / N        # 熱浴
    x = np.arange(2 ** N, dtype=np.int64)
    Ef = -0.5 * np.einsum("ki,kj,ij->k", S, S, J)
    pi = np.exp(-beta * (Ef - Ef.min()))
    pi /= pi.sum()
    rows, cols, vals = [], [], []
    for i in range(N):
        y = x ^ (np.int64(1) << i)
        rows.append(x)
        cols.append(y)
        vals.append(rate[:, i] * np.sqrt(pi[x] / pi[y]))     # 對稱化 D^½ L D^−½
    diag = -rate.sum(1)
    rows.append(x)
    cols.append(x)
    vals.append(diag)
    M = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(2 ** N, 2 ** N)).tocsr()
    if 2 ** N <= 256:
        ev = np.sort(np.linalg.eigvalsh(M.toarray()))[::-1]
    else:
        ev = np.sort(eigsh(M, k=2, which="LA", tol=1e-12)[0])[::-1]
    return float(-ev[1]), float(ev[0])


# ================================================================ RS、AT、1RSB
def gauss(f, a=1.0, b=0.0):
    """E_z f(a z + b)：在 x = a z + b 上用細格點的梯形法（低溫時 f 在寬約 1 的區間內變化，a 可以很大）。"""
    if a < 1e-12:
        return float(f(np.array([b]))[0])
    L = 10.0 * a
    dx = min(0.01, a / 60)
    n = int(2 * L / dx) | 1
    x = b + np.linspace(-L, L, n)
    w = np.exp(-0.5 * ((x - b) / a) ** 2) / (a * math.sqrt(2 * math.pi))
    with np.errstate(over="ignore"):
        y = f(x) * w
    return float(np.trapz(y, x))


def rs_q(T, h=0.0):
    """RS 方程 q = E tanh²(β(√q z + h)) 的非零解（h = 0、T ≥ 1 時是 0）。brentq。"""
    from scipy.optimize import brentq
    beta = 1 / T

    def F(q):
        return q - gauss(lambda x: np.tanh(x) ** 2, beta * math.sqrt(max(q, 0.0)), beta * h)
    if h == 0 and T >= 1:
        return 0.0
    lo = 1e-9 if h == 0 else 0.0
    if F(lo) >= 0:
        return 0.0
    return brentq(F, lo, 1.0, xtol=1e-15)


def at_line(h):
    """AT 線：給 h，找 T 使 β² E sech⁴(β(√q z + h)) = 1（q 是 RS 的解）。brentq。"""
    from scipy.optimize import brentq

    def g(T):
        b = 1 / T
        q = rs_q(T, h)
        return b * b * gauss(lambda x: 1 / np.cosh(x) ** 4, b * math.sqrt(q), b * h) - 1
    lo, hi = 0.02, 1.0
    if g(lo) < 0 or g(hi) > 0:
        return float("nan")
    return brentq(g, lo, hi, xtol=1e-12)


def rs_thermo(T):
    b = 1 / T
    q = rs_q(T) if T < 1 else 0.0
    lnc = gauss(lambda x: np.log(2 * np.cosh(x)), b * math.sqrt(q), 0.0)
    f = -b / 4 * (1 - q) ** 2 - lnc / b
    u = -b / 2 * (1 - q * q)
    return f, u, b * (u - f), q


def _phi1(q1, m, b):
    """−βf（1RSB，h = 0，q0 = 0）= β²/4 (1 + (1 − m) q1² − 2 q1) + ln 2 + (1/m) ln E cosh^m(β√q1 z)。"""
    a = b * math.sqrt(max(q1, 1e-300))
    I = gauss(lambda x: np.cosh(x) ** m, a, 0.0)
    return b * b / 4 * (1 + (1 - m) * q1 * q1 - 2 * q1) + math.log(2) + math.log(I) / m


def rsb1(T):
    """1RSB（h = 0、q0 = 0）：固定 m 時 q1 = E[cosh^m tanh²]/E[cosh^m]（不動點），再對 m 解 ∂Φ/∂m = 0（brentq）。
    Φ = β²/4 (1 + (1 − m) q1² − 2 q1) + ln 2 + (1/m) ln E cosh^m(β√q1 z)。"""
    from scipy.optimize import brentq
    b = 1 / T

    def q_of(m):
        q = min(rs_q(T) + 0.1, 0.999)
        for _ in range(5000):
            a = b * math.sqrt(q)
            c0 = gauss(lambda x: np.cosh(x) ** m, a)
            q2 = gauss(lambda x: np.cosh(x) ** m * np.tanh(x) ** 2, a) / c0
            if abs(q2 - q) < 1e-14:
                break
            q = q2
        return q

    def dm(m):
        return rsb1_eq(T, q_of(m), m)[1]
    m = brentq(dm, 0.02, 0.999, xtol=1e-13)
    q1 = q_of(m)
    f = -_phi1(q1, m, b) / b
    r1, r2 = rsb1_eq(T, q1, m)
    return dict(q1=float(q1), m=float(m), f=float(f), ok=abs(r1) < 1e-10 and abs(r2) < 1e-10)


def rsb1_eq(T, q1, m):
    """1RSB 的兩條方程的殘差（積分形式）：q1 = E[cosh^m tanh²]/E[cosh^m]；
    ∂Φ/∂m = −β² q1²/4 − (1/m²) ln E cosh^m + (1/m) E[cosh^m ln cosh]/E[cosh^m] = 0。"""
    b = 1 / T
    a = b * math.sqrt(q1)
    c0 = gauss(lambda x: np.cosh(x) ** m, a)
    c2 = gauss(lambda x: np.cosh(x) ** m * np.tanh(x) ** 2, a)
    cl = gauss(lambda x: np.cosh(x) ** m * np.log(np.cosh(x)), a)
    return q1 - c2 / c0, -b * b * q1 * q1 / 4 - math.log(c0) / m ** 2 + cl / c0 / m


# ================================================================ 基態
def ground_energy(J):
    """窮舉的基態能量（分塊算，不存整個矩陣）。"""
    N = len(J)
    n1 = N // 2
    A, B = spins(n1), spins(N - n1)
    Ja, Jb, Jab = J[:n1, :n1], J[n1:, n1:], J[:n1, n1:]
    Ea = -0.5 * np.einsum("ki,ij,kj->k", A, Ja, A)
    Eb = -0.5 * np.einsum("ki,ij,kj->k", B, Jb, B)
    AJ = A @ Jab
    best = np.inf
    for r0 in range(0, len(A), 1024):
        M = Ea[r0:r0 + 1024, None] + Eb[None, :] - AJ[r0:r0 + 1024] @ B.T
        best = min(best, float(M.min()))
    return best


def ground_states(Ns=GS_NS, samples=GS_SAMPLES):
    return {N: [ground_energy(sk_couplings(N, 1000 + s)) / N for s in range(samples)] for N in Ns}


# ================================================================ 核對
def _sage():
    p = DATA / "spin_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def brute(J):
    """直接的雙重迴圈（第二種算法）：全部組態的能量，依編號 x。"""
    N = len(J)
    S = spins(N)
    return -0.5 * np.einsum("ki,ij,kj->k", S, J, S)


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/spin_forms_sage.json missing"
    g = 0
    # ---- 耦合與窮舉：和 Sage 用同一個 LCG 重建的 J、基態能量、Z、局部極小值個數、P(q)
    for key, v in S["enum"].items():
        N, seed = map(int, key.split(":"))
        J = sk_couplings(N, seed)
        assert np.allclose(J[np.triu_indices(N, 1)], v["J"], atol=1e-12), key
        Ef = flat(energies(J))
        assert np.allclose(Ef, brute(J), atol=1e-10)
        assert abs(Ef.min() - v["E0"]) < 1e-10, key
        assert len(local_minima(J)) == v["nmin"], key
        for b, lz in v["logZ"]:
            w = np.exp(-b * (Ef - Ef.min()))
            assert abs(math.log(w.sum()) - b * Ef.min() - lz) < 1e-9, key
        q, P = overlap_dist(Ef, v["pq_beta"], N)
        assert np.allclose(P, v["pq"], atol=1e-12), key
        mins, events = barrier_tree(J, Ef, 1000)
        assert sorted(round(e[0], 9) for e in events) == sorted(round(x, 9) for x in v["barriers"]), key
        fm, fe = barrier_tree(J, Ef, 1000, fold=True)              # 折疊版：每個能障都出現在未折疊的裡面
        assert len(fm) * 2 == len(mins) and len(fe) == len(fm) - 1
        allb = {round(x, 9) for x in v["barriers"]}
        assert all(round(e[0], 9) in allb for e in fe), key
    g += 1
    # ---- Glauber 生成元的譜隙 = Sage 的特徵值
    for key, gap in S["gap"].items():
        N, seed, beta = key.split(":")
        my, top = glauber_gap(sk_couplings(int(N), int(seed)), float(beta))
        assert abs(my - gap) < 1e-9 and abs(top) < 1e-9, key
    g += 1
    # ---- 高斯積分、RS 的 q、AT 線、1RSB 的殘差（Sage 的 numerical_integral）
    for (a, b, kind), val in S["gauss"]:
        f = dict(t2=lambda x: np.tanh(x) ** 2, s4=lambda x: 1 / np.cosh(x) ** 4, lc=lambda x: np.log(2 * np.cosh(x)))[kind]
        assert abs(gauss(f, a, b) - val) < 1e-10, (a, b, kind)
    for T, h, q in S["rs_q"]:
        assert abs(rs_q(T, h) - q) < 1e-8, (T, h)
    for h, T in S["at"]:
        assert abs(at_line(h) - T) < 1e-6, h
    for T, q1, m in S["rsb1"]:
        R = rsb1(T)
        assert R["ok"] and abs(R["q1"] - q1) < 1e-6 and abs(R["m"] - m) < 1e-6, (T, R, q1, m)
        r1, r2 = rsb1_eq(T, R["q1"], R["m"])
        assert abs(r1) < 1e-9 and abs(r2) < 1e-9, T
    g += 1
    # ---- 第二種算法：能量的變異數 = Σ J²（均勻組態），XOR 卷積 = 直接配對（小 N）
    J = sk_couplings(10, 7)
    Ef = flat(energies(J))
    assert abs(Ef.var() - (J[np.triu_indices(10, 1)] ** 2).sum()) < 1e-10
    p = np.exp(-2.0 * (Ef - Ef.min()))
    p /= p.sum()
    x = np.arange(1024)
    D = popcount(x[:, None] ^ x[None, :])
    P2 = np.bincount(D.ravel(), weights=np.outer(p, p).ravel(), minlength=11)
    assert np.allclose(overlap_dist(Ef, 2.0, 10)[1], P2, atol=1e-14)
    # RS 的能量在 T → 0 趨近 −√(2/π)；1RSB 的自由能 ≥ RS
    assert abs(rs_thermo(0.02)[1] + math.sqrt(2 / math.pi)) < 3e-3
    for T in (0.3, 0.5, 0.7):
        assert rsb1(T)["f"] >= rs_thermo(T)[0] - 1e-12
    g += 1
    print(f"spin_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
