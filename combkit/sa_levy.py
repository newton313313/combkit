r"""
combkit.sa_levy —— 一維自避 Lévy flight（長程自避行走）的 Monte Carlo（1.228.0，整理自 math_proj/sa_levy）。

模型：Z 上的走路 ω_0 = 0, ω_1, …, ω_N，每一步 P(ξ = n) = p(n) = 1/(2ζ(1+α)|n|^{1+α})（n ≠ 0，和 combkit.lattice_levy 相同），
權重 ∏ p(ω_i − ω_{i−1})，只留下自避的（每個格點最多踩一次）。
    Z_N = Σ_{自避} ∏ p = 一條自由 Lévy flight 走 N 步都沒踩到舊格點的機率  ~ μ^N N^{γ−1}
    典型大小 |ω_N − ω_0| ~ N^ν（α < 2 時 E|ω_N|² = ∞，所以量 ⟨log|ω_N|⟩）

理論（長程 O(n → 0) 場論、Fisher–Ma–Nickel 1972；嚴格：Heydenreich 2011、Slade 2017、Lohmann–Slade–Wallace 2017）
    d_c = 2α：一維在 α < 1/2 是平均場，ν = 1/α、γ = 1；
    1/2 < α < 1：非平均場；η = 2 − α 不被修正 ⇒ γ = α ν；
    α > 1（Sak 判準 σ* = 1）：短程行為，一維就是 ν = 1、γ = 1。

Markov 鏈（兩種移動，都保持權重 ∏ p，所以只要檢查自避就接受）：
    反射 pivot：選 k，把 k 之後（或之前，取較短的一邊）以 ω_k 為中心反射（p 對稱）；
    重抽一步：選第 i 步，從 p 重抽一個新步長，把 i 之後（或之前）整段平移（提議分布 = p，MH 比值 = 1）。
自避檢查用開放定址的雜湊表（位置 → 指標），從 pivot 附近往外查，撞到就提早拒絕。

量測：logR = log|ω_N − ω_0|；兩端的 atmosphere a = 1 − Σ_{j} p(ω_j − 端點)，E_N[a] = Z_{N+1}/Z_N（精確，不必猜）。

    run(alpha, N, n_meas, thin, burn, seed)   → dict(logR, atm, acc)
    run2(alpha, N, n_meas, thin, burn, seed)  → dict(ms, D, J, acc)：兩條鏈，內部距離 D(m)、接合 J（期望值 Z_2N/Z_N²）
    reject_sample(alpha, N, M, seed)          → 用「自由 Lévy flight 篩掉不自避的」直接抽（N 小時的獨立檢查）
    exact_Z23(alpha)；nu_int(R)；scan(alphas, Ns, …)（= run_scan2.py）；analyze(S)；plot(S, out)（四格圖）；SCAN2（正式結果表）
    check()：python -m combkit.sa_levy（約半分鐘）

注意：反射 pivot 只改步長正負號，步長大小只能靠「重抽一步」一次換一步，所以端點 log R（由最大的一步決定）的
自相關時間約 N/接受率 次嘗試。求 ν 用內部距離 D(m)、求 γ 用 J_N；端點與 atmosphere（run）只適合小 N 的核對。
"""
import math
import sys

import numpy as np
from numba import njit
from scipy.special import zeta

CAP = 1 << 50            # 單步上限（超過就重抽；α ≥ 0.35 時機率 < 1e-5，位置總和不會溢位）
EMPTY = np.iinfo(np.int64).min


def zeta1(alpha):
    return float(zeta(1.0 + alpha))


def pmf(n, alpha):
    n = np.abs(np.asarray(n, float))
    return np.where(n > 0, 1.0 / (2 * zeta1(alpha) * np.maximum(n, 1) ** (1 + alpha)), 0.0)


# ------------------------------------------------------------------ numba 核心
@njit(cache=True)
def _zipf(a):
    """P(X = k) = k^{-a}/ζ(a)，k ≥ 1（Devroye 的拒絕法，與 numpy.random.zipf 相同），超過 CAP 重抽。"""
    am1 = a - 1.0
    b = 2.0 ** am1
    while True:
        U = 1.0 - np.random.random()
        V = np.random.random()
        Xf = math.floor(U ** (-1.0 / am1))
        if Xf >= CAP or Xf < 1.0:
            continue
        T = (1.0 + 1.0 / Xf) ** am1
        if V * Xf * (T - 1.0) / (b - 1.0) <= T / b:
            return np.int64(Xf)


@njit(cache=True)
def _step(alpha):
    k = _zipf(1.0 + alpha)
    return k if np.random.random() < 0.5 else -k


@njit(cache=True)
def _slot(key, mask):
    h = np.uint64(key) * np.uint64(0x9E3779B97F4A7C15)
    return np.int64(h >> np.uint64(20)) & mask


@njit(cache=True)
def _insert(keys, vals, mask, key, val):
    i = _slot(key, mask)
    while keys[i] != EMPTY and keys[i] != key:
        i = (i + 1) & mask
    keys[i] = key
    vals[i] = val


@njit(cache=True)
def _find(keys, vals, mask, key):
    i = _slot(key, mask)
    while keys[i] != EMPTY:
        if keys[i] == key:
            return vals[i]
        i = (i + 1) & mask
    return -1


@njit(cache=True)
def _rebuild(keys, vals, mask, pos):
    keys[:] = EMPTY
    for j in range(pos.size):
        _insert(keys, vals, mask, pos[j], j)


@njit(cache=True)
def _atm(pos, alpha, c):
    """兩端 atmosphere 的平均：1 − Σ p(ω_j − 端點)。"""
    N = pos.size - 1
    s0 = 0.0
    s1 = 0.0
    e = -(1.0 + alpha)
    for j in range(1, N + 1):
        s0 += abs(float(pos[j] - pos[0])) ** e
    for j in range(N):
        s1 += abs(float(pos[j] - pos[N])) ** e
    return 1.0 - 0.5 * c * (s0 + s1)


@njit(cache=True)
def _init(N, alpha, keys, vals, mask):
    """逐步長出一條自避的起點（不是平衡分布，之後要燒掉）。"""
    pos = np.zeros(N + 1, np.int64)
    keys[:] = EMPTY
    _insert(keys, vals, mask, 0, 0)
    for j in range(1, N + 1):
        while True:
            x = pos[j - 1] + _step(alpha)
            if _find(keys, vals, mask, x) < 0:
                break
        pos[j] = x
        _insert(keys, vals, mask, x, j)
    return pos


@njit(cache=True)
def _attempt(pos, alpha, keys, vals, mask, buf):
    """一次移動嘗試；接受回傳 1。"""
    N = pos.size - 1
    if np.random.random() < 0.5:                          # 反射 pivot
        k = 1 + np.random.randint(N - 1) if N > 1 else 1
        c2 = 2 * pos[k]
        if k >= N - k:                                      # 動尾巴 j = k+1 … N
            for j in range(k + 1, N + 1):
                x = c2 - pos[j]
                h = _find(keys, vals, mask, x)
                if h >= 0 and h <= k:
                    return 0
                buf[j] = x
            for j in range(k + 1, N + 1):
                pos[j] = buf[j]
        else:                                               # 動頭 j = k−1 … 0
            for j in range(k - 1, -1, -1):
                x = c2 - pos[j]
                h = _find(keys, vals, mask, x)
                if h >= k:
                    return 0
                buf[j] = x
            for j in range(k):
                pos[j] = buf[j]
    else:                                                   # 重抽第 i 步
        i = 1 + np.random.randint(N)
        d = _step(alpha) - (pos[i] - pos[i - 1])
        if d == 0:
            return 0
        if i - 1 >= N - i:                                  # 動 j = i … N
            for j in range(i, N + 1):
                x = pos[j] + d
                h = _find(keys, vals, mask, x)
                if h >= 0 and h < i:
                    return 0
                buf[j] = x
            for j in range(i, N + 1):
                pos[j] = buf[j]
        else:                                               # 動 j = 0 … i−1
            for j in range(i - 1, -1, -1):
                x = pos[j] - d
                h = _find(keys, vals, mask, x)
                if h >= i:
                    return 0
                buf[j] = x
            for j in range(i):
                pos[j] = buf[j]
    _rebuild(keys, vals, mask, pos)
    return 1


@njit(cache=True)
def _run(alpha, N, n_meas, thin, burn, seed, c):
    np.random.seed(seed)
    M = 1
    while M < 4 * (N + 1):
        M *= 2
    keys = np.empty(M, np.int64)
    vals = np.empty(M, np.int64)
    mask = M - 1
    buf = np.empty(N + 1, np.int64)
    pos = _init(N, alpha, keys, vals, mask)
    for _ in range(burn):
        _attempt(pos, alpha, keys, vals, mask, buf)
    logR = np.empty(n_meas)
    atm = np.empty(n_meas)
    acc = 0
    for m in range(n_meas):
        for _ in range(thin):
            acc += _attempt(pos, alpha, keys, vals, mask, buf)
        logR[m] = math.log(abs(float(pos[N] - pos[0])))
        atm[m] = _atm(pos, alpha, c)
    return logR, atm, acc / (n_meas * thin)


def run(alpha, N, n_meas=20000, thin=None, burn=None, seed=1):
    thin = thin or 20
    burn = burn if burn is not None else 200 * N + 20000
    c = 1.0 / (2 * zeta1(alpha))
    logR, atm, acc = _run(float(alpha), int(N), int(n_meas), int(thin), int(burn), int(seed), c)
    return dict(alpha=alpha, N=N, logR=logR, atm=atm, acc=acc)


# ------------------------------------------------------------------ 獨立檢查：篩選法
@njit(cache=True)
def _reject(alpha, N, M, seed):
    """M 條自由 Lévy flight；回傳每個 n ≤ N 的「前 n 步自避」條數，以及自避到 N 的 log|ω_n|（n = 1…N，各自的條件）。"""
    np.random.seed(seed)
    surv = np.zeros(N + 1, np.int64)
    slog = np.zeros(N + 1)
    pos = np.zeros(N + 1, np.int64)
    for _ in range(M):
        n_ok = 0
        for j in range(1, N + 1):
            x = pos[j - 1] + _step(alpha)
            hit = False
            for i in range(j):
                if pos[i] == x:
                    hit = True
                    break
            if hit:
                break
            pos[j] = x
            n_ok = j
            surv[j] += 1
            slog[j] += math.log(abs(float(x)))
    surv[0] = M
    return surv, slog


def reject_sample(alpha, N, M=2_000_000, seed=5):
    surv, slog = _reject(float(alpha), int(N), int(M), int(seed))
    Z = surv / M
    with np.errstate(invalid="ignore", divide="ignore"):
        mlog = slog / surv
    return Z, mlog, surv


# ------------------------------------------------------------------ 統計
def batch_err(x, nb=50):
    """分批平均的標準誤差（處理自相關）。"""
    n = len(x) // nb * nb
    b = x[:n].reshape(nb, -1).mean(1)
    return b.std(ddof=1) / np.sqrt(nb)


# ------------------------------------------------------------------ v2 量測：內部距離 + 兩條鏈接起來
@njit(cache=True)
def _dlog(pos, ms, out):
    """out[k] = mean_i log|ω_{i+m} − ω_i|，m = ms[k]（所有內部片段平均，變異數小很多）。"""
    N = pos.size - 1
    for k in range(ms.size):
        m = ms[k]
        s = 0.0
        for i in range(N - m + 1):
            s += math.log(abs(float(pos[i + m] - pos[i])))
        out[k] = s / (N - m + 1)


@njit(cache=True)
def _join(A, keys, vals, mask, B):
    """把 B 的一端（可反射）接到 A 的一端，8 種接法中自避的比例；期望值 = Z_{2N}/Z_N²（精確）。"""
    N = A.size - 1
    ok = 0
    for ea in (0, N):
        for eb in (0, N):
            for s in (1, -1):
                hit = False
                for t in range(1, N + 1):
                    j = eb + t if eb == 0 else eb - t
                    x = A[ea] + s * (B[j] - B[eb])
                    if _find(keys, vals, mask, x) >= 0:
                        hit = True
                        break
                if not hit:
                    ok += 1
    return ok / 8.0


@njit(cache=True)
def _run2(alpha, N, n_meas, thin, burn, seed, ms):
    np.random.seed(seed)
    M = 1
    while M < 4 * (N + 1):
        M *= 2
    kA = np.empty(M, np.int64)
    vA = np.empty(M, np.int64)
    kB = np.empty(M, np.int64)
    vB = np.empty(M, np.int64)
    mask = M - 1
    buf = np.empty(N + 1, np.int64)
    A = _init(N, alpha, kA, vA, mask)
    B = _init(N, alpha, kB, vB, mask)
    for _ in range(burn):
        _attempt(A, alpha, kA, vA, mask, buf)
        _attempt(B, alpha, kB, vB, mask, buf)
    D = np.empty((n_meas, ms.size))
    J = np.empty(n_meas)
    tmp = np.empty(ms.size)
    acc = 0
    for m in range(n_meas):
        for _ in range(thin):
            acc += _attempt(A, alpha, kA, vA, mask, buf)
            acc += _attempt(B, alpha, kB, vB, mask, buf)
        _dlog(A, ms, D[m])
        _dlog(B, ms, tmp)
        for k in range(ms.size):
            D[m, k] = 0.5 * (D[m, k] + tmp[k])
        J[m] = _join(A, kA, vA, mask, B)
    return D, J, acc / (2 * n_meas * thin)


def run2(alpha, N, n_meas=20000, thin=20, burn=None, seed=1):
    """兩條獨立鏈：D[:, k] = 內部 ⟨log|ω_{i+m}−ω_i|⟩（m = ms[k] = 1, 2, 4, …, N），J = Z_{2N}/Z_N² 的估計。"""
    burn = burn if burn is not None else 200 * N + 20000
    ms = 2 ** np.arange(int(np.log2(N)) + 1)
    D, J, acc = _run2(float(alpha), int(N), int(n_meas), int(thin), int(burn), int(seed), ms.astype(np.int64))
    return dict(ms=ms, D=D, J=J, acc=acc)


# ------------------------------------------------------------------ 精確值、掃描、分析、畫圖
def exact_Z23(alpha):
    """Z_2 = 1 − u_2，Z_3 = 1 − 2u_2 − u_3 + Σ_n p(n)³（u_t = 自由走路 t 步回原點的機率）。"""
    from .lattice_levy import return_probs
    u = return_probs(alpha, 3)
    p3 = 2 * zeta(3 * (1 + alpha)) / (2 * zeta1(alpha)) ** 3
    return 1 - u[2], 1 - 2 * u[2] - u[3] + p3


def nu_int(R):
    """run2 的輸出 → (m, ν_int(m) = [D(2m) − D(m)]/log 2)，m 取兩者的幾何平均 √2·m。"""
    D = R["D"].mean(0)
    return R["ms"][:-1] * np.sqrt(2), np.diff(D) / np.log(2)


SCAN_ALPHAS = [0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0]
SCAN_NS = [32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384]


def _berr(x, nb):
    n = len(x) // nb * nb
    b = x[:n].reshape(nb, -1, *x.shape[1:]).mean(1)
    return b.std(0, ddof=1) / np.sqrt(nb)


def _scan_job(arg):
    a, N, n_meas, thin, nb, kmax = arg
    R = run2(a, N, n_meas=n_meas, thin=thin, seed=int(1000 * a) * 100000 + N + 7)
    D, J = R["D"], R["J"]
    dD = np.diff(D, axis=1)

    def pad(v):
        return np.concatenate([v, np.full(kmax - len(v), np.nan)])
    return dict(alpha=a, N=N, D=pad(D.mean(0)), eD=pad(_berr(D, nb)), dD=pad(dD.mean(0)), edD=pad(_berr(dD, nb)),
                J=J.mean(), eJ=_berr(J, nb), acc=R["acc"], K=D.shape[1])


def scan(alphas=SCAN_ALPHAS, Ns=SCAN_NS, n_meas=300_000, thin=50, nb=30, processes=18, save=None, verbose=True):
    """α × N 掃描（大 N 先跑）。預設值就是正式掃描：最大一格（N = 16384）單核約 9 小時。回傳 dict（同 scan2.npz）。"""
    import itertools
    from multiprocessing import Pool
    kmax = int(np.log2(max(Ns))) + 1
    jobs = [(a, N, n_meas, thin, nb, kmax) for a, N in sorted(itertools.product(alphas, Ns), key=lambda x: -x[1])]
    out = []
    with Pool(processes) as pool:
        for r in pool.imap_unordered(_scan_job, jobs):
            out.append(r)
            if verbose:
                print(f"α = {r['alpha']:.2f} N = {r['N']:5d}  J = {r['J']:.5f}±{r['eJ']:.5f}  acc {r['acc']:.2f}", flush=True)
    S = {k: np.array([r[k] for r in out]) for k in out[0]}
    if save:
        np.savez(save, **S)
    return S


def theory_nu(a):
    """平均場 1/α（α < 1/2）、短程 1（α > 1）；中間沒有精確值（nan）。"""
    return 1 / a if a < 0.5 else (1.0 if a > 1 else np.nan)


def analyze(S, m_ref=1024, n_fit=512):
    """scan 的結果（或 np.load('scan2.npz')）→ {α: dict(N, ms, nui, enui, nue, enue, ge, ege, g, eg, nu, enu, J, acc)}。
    ν = ν_int(m_ref → 2 m_ref)（最大 N 那條鏈）；γ = 1 − 斜率（log J_N 對 log N，N ≥ n_fit 加權直線）。"""
    L2 = np.log(2)
    res = {}
    for a in np.unique(S["alpha"]):
        idx = np.where(S["alpha"] == a)[0]
        idx = idx[np.argsort(S["N"][idx])]
        N = S["N"][idx].astype(float)
        big = idx[-1]
        K = int(S["K"][big])
        k = min(int(np.log2(m_ref)), K - 2)
        nui, enui = S["dD"][big][:K - 1] / L2, S["edD"][big][:K - 1] / L2
        DN = np.array([S["D"][i][int(S["K"][i]) - 1] for i in idx])
        eDN = np.array([S["eD"][i][int(S["K"][i]) - 1] for i in idx])
        J, eJ = S["J"][idx], S["eJ"][idx]
        lJ, elJ = np.log(J), eJ / J
        sel = N >= n_fit
        if sel.sum() < 2:
            sel = N >= N[-2]
        w = 1 / elJ[sel] ** 2
        X = np.vstack([np.ones(sel.sum()), np.log(N[sel])]).T
        Cov = np.linalg.inv(X.T @ (X * w[:, None]))
        beta = Cov @ (X.T @ (w * lJ[sel]))
        res[float(a)] = dict(N=N, ms=2.0 ** np.arange(K - 1), nui=nui, enui=enui,
                             nue=np.diff(DN) / L2, enue=np.hypot(eDN[1:], eDN[:-1]) / L2,
                             ge=1 - np.diff(lJ) / L2, ege=np.hypot(elJ[1:], elJ[:-1]) / L2,
                             g=1 - beta[1], eg=np.sqrt(Cov[1, 1]), nu=nui[k], enu=enui[k], J=J, acc=S["acc"][idx])
    return res


def plot(S, out="salevy.png", m_ref=1024):
    """四格圖：(a) ν_int(m) 平台 (b) ν(α) 對理論、Flory、ε 展開 (c) γ_eff(N) (d) γ(α) 對 αν。"""
    import matplotlib
    import matplotlib.pyplot as plt
    matplotlib.rcParams["font.family"] = ["Microsoft JhengHei", "DejaVu Sans"]
    matplotlib.rcParams["axes.unicode_minus"] = False
    res = analyze(S, m_ref=m_ref)
    alphas = np.array(sorted(res))
    fig, ax = plt.subplots(2, 2, figsize=(13.5, 10))
    ax = ax.ravel()
    cm = plt.get_cmap("viridis")
    col = {a: cm(i / max(len(alphas) - 1, 1)) for i, a in enumerate(alphas)}
    for a in alphas:
        R = res[a]
        ax[0].errorbar(R["ms"] * np.sqrt(2), R["nui"], R["enui"], color=col[a], marker="o", ms=3, lw=1, label=f"α = {a:g}")
        if not np.isnan(theory_nu(a)):
            ax[0].axhline(theory_nu(a), color=col[a], lw=0.7, ls=":")
        ax[2].errorbar(R["N"][:-1] * np.sqrt(2), R["ge"], R["ege"], color=col[a], marker="o", ms=3, lw=1, label=f"α = {a:g}")
    ax[0].set_xscale("log")
    ax[0].set_ylim(0.6, 3.1)
    ax[0].set_xlabel("片段長度 m（最大 N 的鏈內部）")
    ax[0].set_ylabel("ν_int(m)")
    ax[0].set_title("(a) 內部距離的有效指數 [D(2m) − D(m)]/log 2（虛線：理論）")
    ax[0].legend(ncol=2, fontsize=8, frameon=False)
    aa = np.linspace(0.3, 2.05, 400)
    mid = (aa > 0.5) & (aa < 1)
    ax[1].plot(aa, 1 / aa, color="#aaa", lw=1, label="自由 Lévy flight 1/α")
    ax[1].plot(aa, [theory_nu(x) for x in aa], "k", lw=2.2, label="平均場 1/α（α < 1/2）、短程 1（α > 1）")
    ax[1].plot(aa[mid], 3 / (1 + aa[mid]), "--", color="#d62728", lw=1.2, label="Flory 3/(1+α)")
    ax[1].plot(aa[mid], 4 / (2 * aa[mid] + 1), ":", color="#1f77b4", lw=1.5, label="ε 展開一階 4/(2α+1)")
    ax[1].errorbar(alphas, [res[a]["nu"] for a in alphas], [res[a]["enu"] for a in alphas], fmt="o", color="#ff7f0e",
                   ms=5, label=f"MC ν_int(m = {m_ref})")
    ax[1].set_ylim(0.6, 3.1)
    ax[1].set_xlabel("α")
    ax[1].set_ylabel("ν")
    ax[1].legend(fontsize=8.5, frameon=False)
    ax[1].set_title("(b) ν(α)：d_c = 2α")
    ax[2].axhline(1, color="k", lw=0.8)
    ax[2].set_xscale("log")
    ax[2].set_xlabel("N")
    ax[2].set_ylabel("γ_eff(N)")
    ax[2].set_title("(c) γ_eff = 1 − Δlog J_N / log 2，J_N = Z_2N / Z_N²")
    ax[2].legend(ncol=2, fontsize=8, frameon=False)
    ax[3].errorbar(alphas, [res[a]["g"] for a in alphas], [res[a]["eg"] for a in alphas], fmt="o", color="#9467bd",
                   label="MC γ（擬合 log J_N）")
    lo = alphas[alphas <= 1]
    ax[3].plot(lo, [a * res[a]["nu"] for a in lo], "s", mfc="none", color="#ff7f0e", label="α · ν_int（MC）")
    ax[3].plot(aa, np.where((aa < 0.5) | (aa > 1), 1, np.nan), "k", lw=2, label="γ = 1（平均場、短程）")
    ax[3].plot(aa[mid], 3 * aa[mid] / (1 + aa[mid]), "--", color="#d62728", lw=1.2, label="α · Flory")
    ax[3].set_xlabel("α")
    ax[3].set_ylabel("γ")
    ax[3].legend(fontsize=9, frameon=False)
    ax[3].set_title("(d) γ(α)：預測 1/2 < α < 1 時 γ = αν（η = 2 − α 不修正）")
    for i in (1, 3):
        for x in (0.5, 1.0):
            ax[i].axvline(x, color="#ccc", lw=0.8)
    fig.tight_layout()
    fig.savefig(out, dpi=120)
    plt.close(fig)
    return out


# 正式掃描（math_proj/sa_levy/scan2.npz，N ≤ 16384）：α → (ν_int(m=1024), 誤差, γ（N ≥ 512 擬合）, 誤差)
SCAN2 = {
    0.35: (2.7753, 0.0323, 0.9988, 0.0015), 0.40: (2.4329, 0.0311, 1.0064, 0.0020),
    0.45: (2.2451, 0.0378, 1.0183, 0.0025), 0.50: (2.0032, 0.0365, 1.0484, 0.0035),
    0.55: (1.9478, 0.0410, 1.0826, 0.0043), 0.60: (1.8394, 0.0412, 1.1254, 0.0058),
    0.70: (1.6055, 0.0442, 1.2213, 0.0104), 0.80: (1.5297, 0.0357, 1.3325, 0.0155),
    0.90: (1.4298, 0.0344, 1.3649, 0.0203), 1.00: (1.2855, 0.0227, 1.5434, 0.0244),
    1.10: (1.2133, 0.0127, 1.6093, 0.0223), 1.25: (1.1819, 0.0127, 1.3917, 0.0230),
    1.50: (1.0457, 0.0029, 1.0910, 0.0155), 2.00: (1.0677, 0.0005, 1.0305, 0.0087),
}


# ------------------------------------------------------------------ 自我測試
def check():
    bad = []

    def ok(cond, msg):
        print(("  OK   " if cond else "  FAIL ") + msg, flush=True)
        if not cond:
            bad.append(msg)

    M = 2_000_000
    print("[1] 精確 Z_2、Z_3 vs 篩選法（M = 2e6，4σ）")
    for a in (0.6, 1.5):
        Z2, Z3 = exact_Z23(a)
        Z, _, _ = reject_sample(a, 3, M, seed=11)
        e2, e3 = np.sqrt(Z2 * (1 - Z2) / M), np.sqrt(Z3 * (1 - Z3) / M)
        ok(abs(Z[2] - Z2) < 4 * e2 and abs(Z[3] - Z3) < 4 * e3,
           f"α = {a}: Z_2 = {Z2:.6f}（篩選 {Z[2]:.6f}）、Z_3 = {Z3:.6f}（篩選 {Z[3]:.6f}）")
    print("[2] pivot MC vs 篩選法：⟨log|ω_N|⟩、Z_(N+1)/Z_N = ⟨atmosphere⟩；[3] 兩鏈接合 J_4 vs Z_8/Z_4²")
    for a in (0.6, 1.5):
        Zr, mlog, surv = reject_sample(a, 9, M, seed=3)
        for N in (4, 8):
            R = run(a, N, n_meas=60_000, thin=10, seed=100 + N)
            mL, eL = R["logR"].mean(), batch_err(R["logR"])
            mA, eA = R["atm"].mean(), batch_err(R["atm"])
            rr = Zr[N + 1] / Zr[N]
            sdL = np.sqrt(np.var(R["logR"]) / surv[N])
            sdr = np.sqrt(rr * (1 - rr) / surv[N])
            ok(abs(mL - mlog[N]) < 4 * np.hypot(eL, sdL) and abs(mA - rr) < 4 * np.hypot(eA, sdr),
               f"α = {a}, N = {N}: log R {mL:.4f} / {mlog[N]:.4f}，Z 比 {mA:.5f} / {rr:.5f}")
        ex = Zr[8] / Zr[4] ** 2
        R = run2(a, 4, n_meas=60_000, thin=10, seed=9)
        ok(abs(R["J"].mean() - ex) < 4 * np.hypot(batch_err(R["J"]), ex / np.sqrt(surv[8])),
           f"α = {a}: J_4 = {R['J'].mean():.5f}，篩選 Z_8/Z_4² = {ex:.5f}")
    print("[4] 平均場平台：α = 0.35、N = 1024，ν_int(m ≈ 45…181) 和 1/α 差 < 10%")
    R = run2(0.35, 1024, n_meas=3000, thin=50, seed=1)
    m, nu = nu_int(R)
    sel = (m > 32) & (m < 256)
    ok(np.all(np.abs(nu[sel] * 0.35 - 1) < 0.1),
       "ν_int = " + ", ".join(f"{x:.3f}" for x in nu[sel]) + f"（1/α = {1 / 0.35:.3f}）")
    print("[5] SCAN2 表：α < 1/2 的 ν 和 1/α 差 < 4%、γ 和 1 差 < 0.03")
    ok(all(abs(v[0] * a - 1) < 0.04 and abs(v[2] - 1) < 0.03 for a, v in SCAN2.items() if a < 0.5), "平均場三點")
    if bad:
        raise AssertionError(f"sa_levy：{len(bad)} 項失敗")
    print("sa_levy：精確值、篩選法、pivot、兩鏈接合、平均場平台 全部驗證通過")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
