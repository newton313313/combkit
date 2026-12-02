"""
ising_forms.py —— 二維 Ising 模型（isingart）的數學：Swendsen–Wang 叢集演算法、棋盤式 Metropolis（淬火）、
L × L 環面的精確態密度 g(E)（逐點的轉移矩陣，L ≤ 8，整數）、Kaufman 的有限環面配分函數（第二種算法）、
Onsager 的自由能、內能、比熱與自發磁化、Fisher 零點與 Lee–Yang 零點、臨界點對角相關的 McCoy–Wu 公式、Binder 累積量。

    TC、KC                       T_c = 2/ln(1 + √2)、K_c = ln(1 + √2)/2
    sw_run(L, T, sweeps, seed)   Swendsen–Wang：回傳最後的自旋與 FK 叢集標號
    quench(L, T, sweeps, seed)   由隨機狀態淬火到溫度 T 的 Metropolis（棋盤式更新）
    dos(L)                       環面的 g(B)，B = Σ_<ij> σ_iσ_j ∈ [−2N, 2N]（Python 整數 list）
    dos_em(L)                    g(B, n↓)（L ≤ 6）
    kaufman_logZ(L, K)           Kaufman (1949) 的 ln Z（mpmath）
    onsager_f、onsager_u、onsager_c、onsager_m    無限晶格的自由能、內能、比熱（數值微分）、自發磁化
    fisher_zeros(L)              Z 在 u = e^{−2K} 平面的零點
    lee_yang_zeros(L, T)         Z 在 z = e^{−2βh} 平面的零點
    mccoy_wu(N)                  T_c 時 ⟨σ_{00}σ_{NN}⟩ = (2/π)^N ∏_{k<N} (1 − 1/(4k²))^{k−N}
    binder(L, Ts, sweeps)        Binder 累積量 1 − ⟨m⁴⟩/(3⟨m²⟩²)
    check()                      所有核對（含讀 data/ising_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"
CACHE = Path(__file__).resolve().parent / "cache"
TC = 2 / math.log(1 + math.sqrt(2))
KC = math.log(1 + math.sqrt(2)) / 2

# ---------------------------------------------------------------- 參數（isingart 的 12 張）
HERO_L, HERO_SWEEPS = 1024, 300
FK_L = 512
TRIO = (1.8, TC, 3.2)
TRIO_L = 360
QUENCH = (768, 1.2, 40)
PEIERLS = (96, 2.2)
DOS_LS = (2, 3, 4, 5, 6, 7, 8)
LY_L = 6
LY_TS = (1.5, 2.0, TC, 2.6, 3.5)
BINDER_LS = (8, 16, 32, 64)
BINDER_TS = tuple(np.round(np.linspace(2.15, 2.40, 11), 4))
CORR_L = 256


# ================================================================ 模擬
def sw_step(S, beta, rng):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    L = S.shape[0]
    n = L * L
    p = 1 - math.exp(-2 * beta)
    idx = np.arange(n).reshape(L, L)
    br = (S == np.roll(S, -1, 1)) & (rng.random(S.shape) < p)
    bd = (S == np.roll(S, -1, 0)) & (rng.random(S.shape) < p)
    a = np.r_[idx[br], idx[bd]]
    b = np.r_[np.roll(idx, -1, 1)[br], np.roll(idx, -1, 0)[bd]]
    G = coo_matrix((np.ones(len(a), np.int8), (a, b)), shape=(n, n))
    nc, lab = connected_components(G, directed=False)
    flip = rng.random(nc) < 0.5
    S = np.where(flip[lab].reshape(L, L), -S, S)
    return S, lab.reshape(L, L)


def sw_run(L, T, sweeps, seed=0, start=None):
    rng = np.random.default_rng(seed)
    if start is None:
        S = np.where(rng.random((L, L)) < 0.5, 1, -1).astype(np.int8) if T >= TC else np.ones((L, L), np.int8)
    else:
        S = start.copy()
    lab = None
    for _ in range(sweeps):
        S, lab = sw_step(S, 1 / T, rng)
    return S, lab


def cached_sw(name, L, T, sweeps, seed):
    CACHE.mkdir(exist_ok=True)
    p = CACHE / f"{name}_{L}_{T:.5f}_{sweeps}_{seed}.npz"
    if p.exists():
        z = np.load(p)
        return z["S"], z["lab"]
    S, lab = sw_run(L, T, sweeps, seed)
    np.savez_compressed(p, S=S, lab=lab)
    return S, lab


def quench(L, T, sweeps, seed=0):
    rng = np.random.default_rng(seed)
    S = np.where(rng.random((L, L)) < 0.5, 1, -1).astype(np.int8)
    beta = 1 / T
    I, J = np.indices((L, L))
    masks = [((I + J) % 2 == 0), ((I + J) % 2 == 1)]
    for _ in range(sweeps):
        for m in masks:
            nb = np.roll(S, 1, 0) + np.roll(S, -1, 0) + np.roll(S, 1, 1) + np.roll(S, -1, 1)
            dE = 2 * S * nb
            acc = (dE <= 0) | (rng.random((L, L)) < np.exp(-beta * np.maximum(dE, 0)))
            S = np.where(m & acc, -S, S).astype(np.int8)
    return S


# ================================================================ 精確的態密度
def _bits(x, L):
    return np.array([(x >> i) & 1 for i in range(L)])


@lru_cache(maxsize=None)
def dos(L, with_m=False):
    """環面 L × L 的 g(B)（with_m 時是 g(B, n↓)）。逐點加入自旋的轉移矩陣：第 0 列 s0 固定，狀態是最後 L 個自旋。"""
    N = L * L
    nB = 4 * N + 1                                              # B ∈ [−2N, 2N]，索引 B + 2N
    nM = N + 1 if with_m else 1
    total = np.zeros((nB, nM), dtype=object)
    half = 1 << (L - 1)
    rest = np.arange(half)
    spin = lambda x: 2 * x - 1
    for s0 in range(1 << L):
        b0 = _bits(s0, L)
        sg0 = spin(b0)
        h0 = int(np.sum(sg0 * np.roll(sg0, -1))) if L > 2 else int(np.sum(sg0 * np.roll(sg0, -1)))
        P = np.zeros((1 << L, nB, nM), np.int64)
        # 狀態 f：最低位是最新放的自旋。第 0 列放完時 f 的位元依序是 (0, L−1) 最新 … (0, 0) 最舊
        f0 = 0
        for c in range(L):
            f0 = (f0 << 1) | int(b0[c])
        P[f0, h0 + 2 * N, (L - int(b0.sum())) if with_m else 0] = 1
        for r in range(1, L):
            for c in range(L):
                Q = np.zeros_like(P)
                for o in (0, 1):
                    src = o * half + rest
                    for b in (0, 1):
                        sb = spin(b)
                        d = sb * spin(o) * np.ones(half, np.int64)       # 和上方 (r − 1, c)
                        if c >= 1:
                            d += sb * spin(rest & 1)                       # 和左方 (r, c − 1)
                        if c == L - 1:
                            d += sb * spin((rest >> (L - 2)) & 1)          # 和 (r, 0)（週期）
                        if r == L - 1:
                            d += sb * int(sg0[c])                          # 和 (0, c)（週期）
                        tgt = rest * 2 + b
                        for dv in np.unique(d):
                            m = d == dv
                            s_, t_ = src[m], tgt[m]
                            dm = (1 - b) if with_m else 0
                            if dv >= 0:
                                Q[t_, dv:, dm:] += P[s_, :nB - dv, :nM - dm] if dm else P[s_, :nB - dv]
                            else:
                                Q[t_, :nB + dv, dm:] += P[s_, -dv:, :nM - dm] if dm else P[s_, -dv:]
                P = Q
        total += P.sum(0).astype(object)
    out = total[:, 0] if not with_m else total
    return out


def dos_list(L):
    g = dos(L)
    N = L * L
    return [int(x) for x in g]


def logZ_from_dos(L, K):
    g = dos(L)
    N = L * L
    B = np.arange(-2 * N, 2 * N + 1)
    nz = np.array([x != 0 for x in g])
    lg = np.array([math.log(int(x)) if x else -np.inf for x in g])
    a = lg[nz] + K * B[nz]
    m = a.max()
    return m + math.log(np.exp(a - m).sum())


def kaufman_logZ(L, K):
    """Kaufman (1949)：m = n = L 的環面。Z = ½(2 sinh 2K)^{N/2} Σ_{i=1}^4 Z_i。"""
    import mpmath as mp
    mp.mp.dps = 50
    K = mp.mpf(K)
    n = m = L
    Ks = -mp.log(mp.tanh(K)) / 2

    def gam(k):
        if k == 0:
            return 2 * (K - Ks)
        c = mp.cosh(2 * K) * mp.cosh(2 * Ks) - mp.sinh(2 * K) * mp.sinh(2 * Ks) * mp.cos(mp.pi * k / n)
        return mp.acosh(c)
    Z1 = mp.fprod([2 * mp.cosh(m * gam(2 * r + 1) / 2) for r in range(n)])
    Z2 = mp.fprod([2 * mp.sinh(m * gam(2 * r + 1) / 2) for r in range(n)])
    Z3 = mp.fprod([2 * mp.cosh(m * gam(2 * r) / 2) for r in range(n)])
    Z4 = mp.fprod([2 * mp.sinh(m * gam(2 * r) / 2) for r in range(n)])
    Z = mp.mpf(0.5) * (2 * mp.sinh(2 * K)) ** (m * n / 2) * (Z1 + Z2 + Z3 + Z4)
    return float(mp.log(Z))


# ================================================================ Onsager
def onsager_f(K):
    """−βf = ½ ln 2 + (1/2π)∫₀^π ln[cosh²2K + (1/k)√(1 + k² − 2k cos 2θ)] dθ，k = 1/sinh²2K。"""
    from scipy.integrate import quad
    k = 1 / math.sinh(2 * K) ** 2
    g = lambda th: math.log(math.cosh(2 * K) ** 2 + math.sqrt(1 + k * k - 2 * k * math.cos(2 * th)) / k)
    return 0.5 * math.log(2) + quad(g, 0, math.pi, limit=200)[0] / (2 * math.pi)


def onsager_u(T):
    from scipy.special import ellipk
    K = 1 / np.asarray(T, float)
    kap = 2 * np.sinh(2 * K) / np.cosh(2 * K) ** 2
    return -1 / np.tanh(2 * K) * (1 + 2 / np.pi * (2 * np.tanh(2 * K) ** 2 - 1) * ellipk(np.minimum(kap ** 2, 1 - 1e-16)))


def onsager_c(T, h=1e-4):
    T = np.asarray(T, float)
    return (onsager_u(T + h) - onsager_u(T - h)) / (2 * h)


def onsager_m(T):
    T = np.asarray(T, float)
    s = np.sinh(2 / T)
    return np.where(T < TC, np.maximum(1 - s ** -4.0, 0) ** 0.125, 0.0)


def exact_c(L, T):
    """由 g(B) 算比熱（每個格點）：c = (⟨E²⟩ − ⟨E⟩²)/(N T²)。"""
    g = dos(L)
    N = L * L
    B = np.arange(-2 * N, 2 * N + 1, dtype=float)
    nz = np.array([x != 0 for x in g])
    lg = np.array([math.log(int(x)) if x else 0.0 for x in g])
    out = []
    for t in np.atleast_1d(T):
        a = lg[nz] + B[nz] / t
        w = np.exp(a - a.max())
        w /= w.sum()
        E = -B[nz]
        out.append(((w * E * E).sum() - (w * E).sum() ** 2) / (N * t * t))
    return np.array(out)


# ================================================================ 零點
def _wpoly(L):
    """Z = e^{2NK} Σ_n a_n w^n，w = e^{−4K}：n = (2N − B)/4（B ≡ 2N mod 4）。回傳 a_0…a_N（整數）。"""
    g = dos(L)
    N = L * L
    a = [0] * (N + 1)
    for i, x in enumerate(g):
        B = i - 2 * N
        if x:
            assert (2 * N - B) % 4 == 0
            a[(2 * N - B) // 4] += int(x)
    return a


@lru_cache(maxsize=None)
def fisher_zeros(L):
    import mpmath as mp
    mp.mp.dps = 80
    a = _wpoly(L)
    while a and a[-1] == 0:
        a.pop()
    r = mp.polyroots([mp.mpf(x) for x in a[::-1]], maxsteps=400, extraprec=600)
    w = np.array([complex(z) for z in r])
    u = np.sqrt(w.astype(complex))
    return np.r_[u, -u]


@lru_cache(maxsize=None)
def lee_yang_zeros(L, T):
    import mpmath as mp
    mp.mp.dps = 60
    g = dos(L, with_m=True)
    N = L * L
    K = mp.mpf(1) / mp.mpf(T)
    coeffs = []
    for nd in range(N + 1):
        s = mp.mpf(0)
        for i in range(4 * N + 1):
            x = g[i, nd]
            if x:
                s += mp.mpf(int(x)) * mp.e ** (K * (i - 2 * N))
        coeffs.append(s)
    r = mp.polyroots(coeffs[::-1], maxsteps=400, extraprec=400)
    return np.array([complex(z) for z in r])


# ================================================================ 相關與 Binder
def mccoy_wu(N):
    v = (2 / math.pi) ** N
    for k in range(1, N):
        v *= (1 - 1 / (4 * k * k)) ** (k - N)
    return v


def diag_corr(S, nmax):
    S = S.astype(float)
    out = []
    for n in range(nmax + 1):
        out.append(float((S * np.roll(np.roll(S, -n, 0), -n, 1)).mean()))
    return np.array(out)


def binder(L, Ts=BINDER_TS, sweeps=3000, burn=300, seed=0):
    CACHE.mkdir(exist_ok=True)
    p = CACHE / f"binder_{L}_{sweeps}_{seed}.json"
    if p.exists():
        return json.loads(p.read_text())
    out = {}
    for T in Ts:
        rng = np.random.default_rng(seed + int(T * 1000))
        S = np.ones((L, L), np.int8)
        m2 = m4 = 0.0
        for k in range(sweeps + burn):
            S, _ = sw_step(S, 1 / T, rng)
            if k >= burn:
                m = S.mean()
                m2 += m * m
                m4 += m ** 4
        m2 /= sweeps
        m4 /= sweeps
        out[f"{T:.4f}"] = 1 - m4 / (3 * m2 * m2)
    p.write_text(json.dumps(out))
    return out


# ================================================================ 核對
def _sage():
    p = DATA / "ising_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/ising_forms_sage.json missing"
    g = 0
    for L in range(2, 7):
        mine = dos_list(L)
        N = L * L
        sage = [int(x) for x in S["dos"][str(L)]]                     # x^{B + 2N} 的係數
        assert mine == sage, L
        assert sum(mine) == 2 ** N
    g += 1
    for L in (4, 6, 8):                                               # 第二種算法：Kaufman 的公式
        for K in (0.2, KC, 0.7):
            assert abs(logZ_from_dos(L, K) - kaufman_logZ(L, K)) < 1e-9 * max(1, abs(logZ_from_dos(L, K))), (L, K)
    assert sum(int(x) for x in dos(8)) == 2 ** 64
    g += 1
    for K, v in S["onsager"].items():
        assert abs(onsager_f(float(K)) - v) < 1e-10, K
    for N, v in S["mccoy_wu"].items():
        assert abs(mccoy_wu(int(N)) - v) < 1e-12 * v, N
    z = np.array([complex(a, b) for a, b in S["fisher4"]])
    w_mine = (fisher_zeros(4) ** 2)[:len(fisher_zeros(4)) // 2]          # 前一半是 +√w，平方回去就是 w
    assert len(w_mine) == len(z) == 16
    assert all(np.abs(w_mine - r).min() < 1e-8 for r in z) and all(np.abs(z - r).min() < 1e-8 for r in w_mine), "fisher zeros"
    g += 1
    for T in LY_TS:
        r = lee_yang_zeros(LY_L, T)
        assert np.allclose(np.abs(r), 1, atol=1e-8), T                  # Lee–Yang：零點都在單位圓上
    gm = dos(4, with_m=True)
    assert [int(sum(gm[i, :])) for i in range(gm.shape[0])] == dos_list(4)
    g += 1
    print(f"ising_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
