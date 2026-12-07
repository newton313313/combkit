"""
threshold_sde.py —— 門檻擴散（分段線性 drift、冪次擴散）與近似最大概似估計 AMLE

模型（K 個門檻 r_1 < … < r_K，K+1 段；x ≤ r_k 屬於下面那一段）：

    dX = (β_k0 + β_k1 X) dt + σ_k X^γ dW        r_{k−1} < X ≤ r_k

內容來源：`C:\\MyFortran\\workspall\\r1r2_v2\\feynman_amle`（講義「門檻擴散與 AMLE：從擲硬幣到傳播子」與 amle_lib.py，
Fortran 程式 Three_Threshold_AMLE_*_fast.f90 的 Python 對照）。只用 numpy／scipy，不需要 ManimGL。

真值（講義 §1.2；Fortran 程式的模擬設定）
    TRUE_R、TRUE_B、TRUE_S、GAMMA＝1/2、DT＝0.01、X0＝1.2、N_OBS＝20000
    centres(B)                     每段 drift 的中心 M_k＝−β_k0/β_k1
模擬
    simulate(n, r, B, S, gamma, dt, x0, seed, substeps)            Euler–Maruyama 的一條路徑（長度 n+1）
    simulate_ensemble(npath, nstep, …)                             很多條路徑同時走，回傳最後的位置
    riemann_sums(W)                ΣW_iΔW_i（Itô，左端點）與 Σ½(W_i+W_{i+1})ΔW_i（Stratonovich，中點）
平穩密度（J＝0；Itô 規則下 σ²π 在門檻連續）
    phi(k, x, B, S, gamma)         Φ_k(x)＝∫2μ/σ² dx
    log_kappa(r, B, S, gamma)      κ 遞迴：κ_{k+1}＝κ_k (σ_k²/σ_{k+1}²) exp[Φ_k(r_k)−Φ_{k+1}(r_k)]
    stationary(x, …)               歸一化前的 π(x)＝κ_k x^{−2γ} e^{Φ_k(x)}
    stationary_density(…)          → (x 格點, π, 各段質量)（數值積分）
    jump_ratios(S)                 π(r_k⁺)/π(r_k⁻)＝σ_k²/σ_{k+1}²
    gamma_params(b0, b1, s)        γ＝1/2 時每段是 Gamma 分布的一截：形狀 2β0/σ²、速率 −2β1/σ²
    masses_gamma(r, B, S)          γ＝1/2 的各段質量，用不完全 Gamma 函數（和數值積分互相驗算）
    two_sigma_ou(s1, s2)           μ＝−x、σ＝s1（x≤0）｜s2（x>0）的例子 → (左邊的常數 A, 左質量, 右質量)
AMLE（Euler 核 N(x+μΔ, σ²x^{2γ}Δ) 的概似；固定門檻時 β、σ 有閉式解）
    increments(X, gamma)           → (X_{j−1}, X_{j−1}^{2γ}, ΔX_j)
    fit_fixed(X, r, dt, gamma)     固定門檻：加權最小平方解 β，σ̂²＝rss/n → dict(ok, b0, b1, sig, counts, m2ll)
    candidates(X, grid, trim)      門檻候選：觀測值的分位數網格（預設 30 點、5%–95%）
    search(X, K, …)                窮舉所有門檻組合（C(30,3)＝4060 組），照 Fortran 的順序；surface=True 時回傳每一組的 −2ℓ
    search_fast(X, K, …)           同一件事，用排序＋前綴和，每組 O(1)（和 search 互相驗算）
    n_params(K)＝4K+3、aic／bic／hqic(m2ll, K, n)
傳播子與其他
    euler_kernel(x, dt, b0, b1, s, gamma)   一步的平均與變異數
    cross_prob(a)                  反射原理：起點離門檻 a 個標準差，一步之內碰到門檻的機率 2(1−Φ(a))
    mfpt(x, lo, hi, mu, sig2)      離開 (lo, hi) 的平均首達時間（scale 函數與 speed 測度的積分公式；μ、σ² 可以分段）
    mehler(x, tau)                 簡諧振子的虛時間演化 (cosh τ)^{−1/2} exp(−x² tanh τ/2)

和 SageMath 10.9 對照的數字在 sage_check/threshold_sde_sage.json（check() 讀它比對，平常不需要 Sage）。
Sage 沒有對應函數的部分（AMLE 的估計與門檻搜尋、Euler 模擬）用第二種算法驗算：search 對 search_fast、閉式解對數值最小化。

    python -m combkit.threshold_sde          自我測試
"""
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy import special

TRUE_R = (1.00, 1.23, 1.45)
TRUE_B = ((0.7080, -0.8000), (0.5575, -0.5000), (0.6700, -0.5000), (1.2480, -0.8000))
TRUE_S = (0.30, 0.20, 0.25, 0.30)
GAMMA = 0.5
DT = 0.01
X0 = 1.2
N_OBS = 20000
SAGE_JSON = Path(__file__).resolve().parent / "sage_check" / "threshold_sde_sage.json"
_trapz = getattr(np, "trapezoid", None) or np.trapz


# ---------------------------------------------------------------- 模型
def regime(x, r):
    """第幾段（從 0 算）；門檻本身屬於下面那一段。"""
    return np.searchsorted(np.asarray(r, dtype=float), x, side="left")


def centres(B=TRUE_B):
    return tuple(-b0 / b1 for b0, b1 in B)


def drift(x, r=TRUE_R, B=TRUE_B):
    k = regime(x, r)
    b = np.asarray(B, dtype=float)
    return b[k, 0] + b[k, 1] * x


def diffusion(x, r=TRUE_R, S=TRUE_S, gamma=GAMMA):
    k = regime(x, r)
    return np.asarray(S, dtype=float)[k] * np.maximum(x, 1e-12) ** gamma


def simulate(n=N_OBS, r=TRUE_R, B=TRUE_B, S=TRUE_S, gamma=GAMMA, dt=DT, x0=X0, seed=0, substeps=1, floor=1e-10):
    """Euler–Maruyama。substeps > 1：每個觀測間隔裡走 substeps 小步（資料比較接近真正的 SDE）。回傳長度 n+1 的陣列。"""
    rng = np.random.default_rng(seed)
    rr = [float(v) for v in r]
    b0 = [float(b[0]) for b in B]
    b1 = [float(b[1]) for b in B]
    s = [float(v) for v in S]
    h = dt / substeps
    z = rng.standard_normal((n, substeps)) * math.sqrt(h)
    X = np.empty(n + 1)
    X[0] = x = float(x0)
    K = len(rr)
    for i in range(n):
        zi = z[i]
        for m in range(substeps):
            k = 0
            while k < K and x > rr[k]:
                k += 1
            x = x + (b0[k] + b1[k] * x) * h + s[k] * max(x, 1e-12) ** gamma * zi[m]
            if x <= floor:
                x = floor
        X[i + 1] = x
    return X


def simulate_ensemble(npath, nstep, r=TRUE_R, B=TRUE_B, S=TRUE_S, gamma=GAMMA, dt=DT, x0=X0, seed=0, floor=1e-10):
    rng = np.random.default_rng(seed)
    b = np.asarray(B, dtype=float)
    s = np.asarray(S, dtype=float)
    x = np.full(npath, float(x0))
    for _ in range(nstep):
        k = regime(x, r)
        g = s[k] * (np.maximum(x, 1e-12) ** gamma if gamma else 1.0)
        x = x + (b[k, 0] + b[k, 1] * x) * dt + g * math.sqrt(dt) * rng.standard_normal(npath)
        if floor is not None:
            x = np.maximum(x, floor)
    return x


def riemann_sums(W):
    """同一條路徑的兩種黎曼和：(Itô＝左端點, Stratonovich＝中點)。極限是 ½(W_T²−T) 與 ½W_T²。"""
    W = np.asarray(W, dtype=float)
    dW = np.diff(W)
    return float(np.sum(W[:-1] * dW)), float(np.sum(0.5 * (W[:-1] + W[1:]) * dW))


# ---------------------------------------------------------------- 平穩密度
def _L(p, x):
    return np.log(x) if abs(p) < 1e-14 else x ** p / p


def phi(k, x, B=TRUE_B, S=TRUE_S, gamma=GAMMA):
    """Φ_k(x)＝∫2(β_k0+β_k1 x)/(σ_k² x^{2γ}) dx＝(2/σ_k²)[β_k0 L_{1−2γ}(x)+β_k1 L_{2−2γ}(x)]，L_p＝x^p/p（p＝0 時是 log x）。"""
    return 2.0 / S[k] ** 2 * (B[k][0] * _L(1 - 2 * gamma, x) + B[k][1] * _L(2 - 2 * gamma, x))


def log_kappa(r=TRUE_R, B=TRUE_B, S=TRUE_S, gamma=GAMMA):
    """log κ_k（κ_1＝1）：在每個門檻要求 σ²π 連續。"""
    lk = [0.0]
    for k, c in enumerate(r):
        lk.append(lk[-1] + 2 * math.log(S[k] / S[k + 1]) + float(phi(k, c, B, S, gamma)) - float(phi(k + 1, c, B, S, gamma)))
    return np.array(lk)


def log_stationary(x, r=TRUE_R, B=TRUE_B, S=TRUE_S, gamma=GAMMA):
    x = np.asarray(x, dtype=float)
    k = regime(x, r)
    lk = log_kappa(r, B, S, gamma)
    out = np.empty_like(x)
    for j in range(len(r) + 1):
        m = k == j
        out[m] = lk[j] - 2 * gamma * np.log(x[m]) + phi(j, x[m], B, S, gamma)
    return out


def stationary(x, r=TRUE_R, B=TRUE_B, S=TRUE_S, gamma=GAMMA):
    """歸一化前的 π(x)（κ_1＝1）。指數可能很大，要歸一化的請用 stationary_density。"""
    return np.exp(log_stationary(x, r, B, S, gamma))


def stationary_density(r=TRUE_R, B=TRUE_B, S=TRUE_S, gamma=GAMMA, lo=0.05, hi=4.5, n=89001):
    """→ (x, π, 各段質量)。格點包含每個門檻的兩側（門檻本身算下面那一段，上面那一段從 r+1e-12 開始）。"""
    xg = np.unique(np.concatenate([np.linspace(lo, hi, n), np.asarray(r, dtype=float), np.asarray(r, dtype=float) + 1e-12]))
    lp = log_stationary(xg, r, B, S, gamma)
    p = np.exp(lp - lp.max())
    p /= _trapz(p, xg)
    edges = [lo, *r, hi]
    mass = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (xg > a) & (xg <= b) if a > lo else (xg <= b)
        mass.append(float(_trapz(p[m], xg[m])))
    return xg, p, np.array(mass)


def jump_ratios(S=TRUE_S):
    """π(r_k⁺)/π(r_k⁻)＝σ_k²/σ_{k+1}²（因為 σ²π 連續，而 x^{2γ} 在門檻兩側相同）。"""
    return tuple(S[k] ** 2 / S[k + 1] ** 2 for k in range(len(S) - 1))


def gamma_params(b0, b1, s):
    """γ＝1/2：π ∝ x^{a−1} e^{−λx}，a＝2β0/σ²，λ＝−2β1/σ²。回傳 (a, λ)。"""
    return 2 * b0 / s ** 2, -2 * b1 / s ** 2


def masses_gamma(r=TRUE_R, B=TRUE_B, S=TRUE_S):
    """γ＝1/2 的各段質量（和為 1），用正則化不完全 Gamma 函數 P(a, x)；不做數值積分。"""
    lk = log_kappa(r, B, S, 0.5)
    edges = [0.0, *r, math.inf]
    logm = []
    for k, (b0, b1) in enumerate(B):
        a, lam = gamma_params(b0, b1, S[k])
        lo, hi = edges[k], edges[k + 1]
        if math.isinf(hi):
            pr = special.gammaincc(a, lam * lo)
        else:
            pr = special.gammainc(a, lam * hi) - special.gammainc(a, lam * lo)
        logm.append(lk[k] + special.gammaln(a) - a * math.log(lam) + math.log(pr))
    logm = np.array(logm)
    m = np.exp(logm - logm.max())
    return m / m.sum()


def two_sigma_ou(s1=1.0, s2=2.0):
    """μ＝−x、σ＝s1（x≤0）｜s2（x>0）：π＝A e^{−x²/s1²}（左）、A (s1²/s2²) e^{−x²/s2²}（右）。回傳 (A, 左質量, 右質量)。"""
    left, right = s1 * math.sqrt(math.pi) / 2, (s1 ** 2 / s2 ** 2) * s2 * math.sqrt(math.pi) / 2
    A = 1 / (left + right)
    return A, A * left, A * right


# ---------------------------------------------------------------- AMLE
def increments(X, gamma=GAMMA):
    X = np.asarray(X, dtype=float)
    xold = X[:-1]
    hpow = np.maximum(np.maximum(xold, 1e-12) ** (2.0 * gamma), 1e-12) if abs(gamma) > 1e-14 else np.ones_like(xold)
    return xold, hpow, np.diff(X)


def fit_fixed(X, r, dt=DT, gamma=GAMMA, min_count=50, _pre=None):
    """
    固定門檻的最大概似。每一段是加權最小平方（權重 w＝X^{−2γ}）：
        S0＝ΣwΔ、S1＝ΣwΔx、S2＝ΣwΔx²、T0＝ΣwΔX、T1＝ΣwxΔX；
        β0＝(T0 S2−S1 T1)/det、β1＝(S0 T1−T0 S1)/det、det＝S0 S2−S1²；σ̂²＝(1/n_k)Σ w(ΔX−μΔ)²/Δ。
    回傳 dict(ok, b0, b1, sig, counts, m2ll)；有一段少於 min_count 筆時 ok＝False、m2ll＝inf。
    """
    xold, hpow, dx = _pre or increments(X, gamma)
    K = len(r) + 1
    k = regime(xold, r)
    w = 1.0 / hpow
    counts = np.bincount(k, minlength=K)
    bad = dict(ok=False, b0=None, b1=None, sig=None, counts=counts, m2ll=math.inf)
    if np.any(counts < min_count):
        return bad
    S0 = np.bincount(k, w * dt, K)
    S1 = np.bincount(k, w * dt * xold, K)
    S2 = np.bincount(k, w * dt * xold * xold, K)
    T0 = np.bincount(k, w * dx, K)
    T1 = np.bincount(k, w * dx * xold, K)
    det = S0 * S2 - S1 * S1
    if np.any(np.abs(det) <= 1e-14):
        return bad
    b0 = (T0 * S2 - S1 * T1) / det
    b1 = (S0 * T1 - T0 * S1) / det
    resid = dx - (b0[k] + b1[k] * xold) * dt
    sigma2 = np.bincount(k, resid * resid / (dt * hpow), K) / counts
    if np.any(sigma2 <= 1e-14):
        return bad
    var = dt * sigma2[k] * hpow
    m2ll = float(np.sum(np.log(2.0 * np.pi * var) + resid * resid / var))
    return dict(ok=True, b0=b0, b1=b1, sig=np.sqrt(sigma2), counts=counts, m2ll=m2ll)


def neg2loglik(X, r, B, S, dt=DT, gamma=GAMMA):
    """任意參數的 −2ℓ（Euler 核）。fit_fixed 的解應該讓它最小。"""
    xold, hpow, dx = increments(X, gamma)
    k = regime(xold, r)
    b = np.asarray(B, dtype=float)
    var = dt * np.asarray(S, dtype=float)[k] ** 2 * hpow
    resid = dx - (b[k, 0] + b[k, 1] * xold) * dt
    return float(np.sum(np.log(2.0 * np.pi * var) + resid * resid / var))


def candidates(X, grid=30, trim=(0.05, 0.95)):
    """門檻候選：把 X_0…X_{q−1} 排序，在第 5% 到第 95% 之間等間隔（照名次）取 grid 個。和 Fortran 的 GridIndex 相同。"""
    X = np.asarray(X, dtype=float)
    q = len(X) - 1
    srt = np.sort(X[:-1])
    lo, hi = max(1, int(trim[0] * q)), min(q, int(trim[1] * q))
    idx = [max(lo, min(hi, lo + int(math.floor((g / (grid - 1)) * (hi - lo) + 0.5)))) for g in range(grid)]
    return np.array([srt[i - 1] for i in idx])


def search(X, K=3, dt=DT, gamma=GAMMA, grid=30, min_count=50, trim=(0.05, 0.95), surface=False):
    """窮舉門檻（照 Fortran 的迴圈順序，嚴格變小才換）。回傳 dict(r, b0, b1, sig, m2ll, n_eval[, surface＝[(r, m2ll 或 nan)]])。"""
    pre = increments(X, gamma)
    cand = candidates(X, grid, trim)
    best, arg, surf, n_eval = math.inf, None, [], 0
    for gs in itertools.product(range(grid), repeat=K):
        r = tuple(cand[g] for g in gs)
        if any(r[i + 1] <= r[i] for i in range(K - 1)):
            continue
        n_eval += 1
        f = fit_fixed(X, r, dt, gamma, min_count, _pre=pre)
        if surface:
            surf.append((r, f["m2ll"] if f["ok"] else math.nan))
        if f["ok"] and f["m2ll"] < best:
            best, arg = f["m2ll"], (r, f)
    out = dict(m2ll=best, n_eval=n_eval, r=None)
    if arg:
        out.update(r=arg[0], b0=arg[1]["b0"], b1=arg[1]["b1"], sig=arg[1]["sig"], counts=arg[1]["counts"])
    if surface:
        out["surface"] = surf
    return out


def search_fast(X, K=3, dt=DT, gamma=GAMMA, grid=30, min_count=50, trim=(0.05, 0.95)):
    """
    和 search 同樣的窮舉，但每組門檻只花 O(K)：把增量照 X_{j−1} 排序後做前綴和，
    一段的 S0…T1 與 Q＝Σw ΔX²/Δ 都是兩個前綴和相減；最佳解處 rss＝Q−(β0 T0+β1 T1)，
    −2ℓ＝Σ_j log X_{j−1}^{2γ}＋Σ_k n_k [log(2πΔσ̂_k²)+1]。回傳 dict(r, m2ll, n_eval)。
    """
    xold, hpow, dx = increments(X, gamma)
    order = np.argsort(xold, kind="stable")
    xs, w, d = xold[order], 1.0 / hpow[order], dx[order]
    cols = np.stack([np.ones_like(xs), w * dt, w * dt * xs, w * dt * xs * xs, w * d, w * d * xs, w * d * d / dt], axis=1)
    C = np.vstack([np.zeros(7), np.cumsum(cols, axis=0)])
    const = float(np.sum(np.log(hpow)))
    cand = candidates(X, grid, trim)
    pos = np.searchsorted(xs, cand, side="right")           # 候選 c：x ≤ c 的有 pos 個
    q = len(xs)

    def seg(i0, i1):
        n, S0, S1, S2, T0, T1, Q = C[i1] - C[i0]
        if n < min_count:
            return None
        det = S0 * S2 - S1 * S1
        if abs(det) <= 1e-14:
            return None
        b0, b1 = (T0 * S2 - S1 * T1) / det, (S0 * T1 - T0 * S1) / det
        s2 = (Q - (b0 * T0 + b1 * T1)) / n
        return None if s2 <= 1e-14 else n * (math.log(2 * math.pi * dt * s2) + 1.0)

    best, arg, n_eval = math.inf, None, 0
    for gs in itertools.combinations(range(grid), K):
        if any(cand[gs[i + 1]] <= cand[gs[i]] for i in range(K - 1)):
            continue
        n_eval += 1
        cuts = [0, *[int(pos[g]) for g in gs], q]
        tot = const
        for i0, i1 in zip(cuts[:-1], cuts[1:]):
            v = seg(i0, i1)
            if v is None:
                tot = math.inf
                break
            tot += v
        if tot < best:
            best, arg = tot, tuple(cand[g] for g in gs)
    return dict(r=arg, m2ll=best, n_eval=n_eval)


def n_params(K):
    """K 個門檻：K+1 段各 (β0, β1, σ)，加上 K 個門檻 ＝ 4K+3。"""
    return 4 * K + 3


def aic(m2ll, K):
    return m2ll + 2 * n_params(K)


def bic(m2ll, K, n):
    return m2ll + n_params(K) * math.log(n)


def hqic(m2ll, K, n):
    return m2ll + 2 * n_params(K) * math.log(math.log(n))


# ---------------------------------------------------------------- 傳播子與其他
def euler_kernel(x, dt, b0, b1, s, gamma=GAMMA):
    """一步的 Euler 核 N(平均, 變異數)。"""
    return x + (b0 + b1 * x) * dt, s ** 2 * max(x, 1e-12) ** (2 * gamma) * dt


def cross_prob(a):
    """反射原理：布朗運動在一步之內到過 a 個標準差以外的機率＝2(1−Φ(a))＝erfc(a/√2)。"""
    return float(special.erfc(a / math.sqrt(2)))


def mfpt(x, lo, hi, mu, sig2, n=40001):
    """
    從 x 出發、第一次離開 (lo, hi) 的平均時間（兩端吸收）。mu、sig2 是可以分段的向量化函數。
    公式：s'＝exp(−∫2μ/σ²)，m＝2/(σ² s')，
        T(x)＝[s(x)−s(lo)]/[s(hi)−s(lo)]·∫_x^hi [s(hi)−s(y)] m(y)dy ＋ [s(hi)−s(x)]/[s(hi)−s(lo)]·∫_lo^x [s(y)−s(lo)] m(y)dy。
    這個公式自動讓 T 與 T' 在門檻上連續。
    """
    y = np.linspace(lo, hi, n)
    f = 2 * mu(y) / sig2(y)
    I = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(y))])
    sp = np.exp(-I)
    s = np.concatenate([[0.0], np.cumsum(0.5 * (sp[1:] + sp[:-1]) * np.diff(y))])
    m = 2.0 / (sig2(y) * sp)
    i = int(np.argmin(np.abs(y - x)))
    up = _trapz((s[-1] - s[i:]) * m[i:], y[i:])
    dn = _trapz(s[:i + 1] * m[:i + 1], y[:i + 1])
    return float((s[i] * up + (s[-1] - s[i]) * dn) / s[-1])


def mehler(x, tau):
    """簡諧振子（ħ＝m＝ω＝1）從 ψ0≡1 出發的虛時間演化：(cosh τ)^{−1/2} exp(−x² tanh τ/2)。"""
    return np.cosh(tau) ** -0.5 * np.exp(-np.asarray(x, dtype=float) ** 2 * np.tanh(tau) / 2)


# ---------------------------------------------------------------- 自我測試
def check(verbose=True):
    # 模型：中心、Feller 比
    assert np.allclose(centres(), (0.885, 1.115, 1.34, 1.56))
    assert [int(regime(v, TRUE_R)) for v in (0.9, 1.0, 1.0001, 1.3, 1.45, 2.0)] == [0, 0, 1, 2, 2, 3]
    feller = [2 * b[0] / s ** 2 for b, s in zip(TRUE_B, TRUE_S)]
    assert abs(min(feller) - 15.733) < 1e-3

    # 平穩密度：跳的比、σ²π 連續、兩種算法的質量
    assert np.allclose(jump_ratios(), (2.25, 0.64, 0.25 ** 2 / 0.3 ** 2))
    for k, c in enumerate(TRUE_R):
        lo_, hi_ = stationary(np.array([c, c + 1e-12]))
        assert abs(hi_ / lo_ - jump_ratios()[k]) < 1e-8
        assert abs(TRUE_S[k] ** 2 * lo_ - TRUE_S[k + 1] ** 2 * hi_) < 1e-8 * lo_
    xg, p, mass = stationary_density()
    mg = masses_gamma()
    assert abs(mass.sum() - 1) < 1e-9 and np.allclose(mass, mg, atol=2e-6), (mass, mg)
    assert np.allclose(np.round(mg, 3), (0.318, 0.321, 0.157, 0.203)), mg
    eps = 1e-6                                                             # 每段裡 J＝0：(σ²π)'＝2μπ
    for x in (0.8, 1.1, 1.3, 1.7):
        s2p = lambda v: diffusion(v) ** 2 * stationary(np.array([v]))[0]
        lhs = (s2p(x + eps) - s2p(x - eps)) / (2 * eps)
        rhs = 2 * drift(x) * stationary(np.array([x]))[0]
        assert abs(lhs - rhs) < 1e-5 * abs(rhs) + 1e-9, (x, lhs, rhs)
    A, ml, mr = two_sigma_ou()
    assert abs(A - 4 / (3 * math.sqrt(math.pi))) < 1e-14 and abs(ml - 2 / 3) < 1e-14 and abs(mr - 1 / 3) < 1e-14
    assert gamma_params(0.708, -0.8, 0.3) == (2 * 0.708 / 0.09, 1.6 / 0.09)

    # γ＝0（高斯）與 γ＝1（逆 Gamma）：π 的形狀
    x = np.array([0.7, 1.3])
    g0 = stationary(x, r=(), B=((1.0, -2.0),), S=(0.5,), gamma=0.0)        # ∝ exp(−(x−½)²/(σ²/2))
    assert abs(g0[1] / g0[0] - math.exp((-(1.3 - 0.5) ** 2 + (0.7 - 0.5) ** 2) / 0.125)) < 1e-9
    g1 = stationary(x, r=(), B=((1.0, -2.0),), S=(0.5,), gamma=1.0)        # ∝ x^{−2+2β1/σ²} exp(−2β0/(σ²x))
    ref = lambda v: v ** (-2 - 16) * math.exp(-8 / v)
    assert abs(g1[1] / g1[0] - ref(1.3) / ref(0.7)) < 1e-9

    # Itô／Stratonovich 黎曼和
    rng = np.random.default_rng(3)
    n, T = 200000, 1.0
    W = np.concatenate([[0.0], np.cumsum(rng.standard_normal(n) * math.sqrt(T / n))])
    ito, strat = riemann_sums(W)
    assert abs(strat - 0.5 * W[-1] ** 2) < 1e-12 and abs(ito - 0.5 * (W[-1] ** 2 - T)) < 0.01
    assert abs(np.sum(np.diff(W) ** 2) - T) < 0.01                         # (dW)²＝dt

    # AMLE：閉式解真的是最小值；search 與 search_fast 一致；估得回真值
    X = simulate(6000, seed=11)
    f = fit_fixed(X, TRUE_R)
    assert f["ok"] and f["counts"].sum() == 6000
    base = neg2loglik(X, TRUE_R, np.c_[f["b0"], f["b1"]], f["sig"])
    assert abs(base - f["m2ll"]) < 1e-6
    for _ in range(40):
        Bp = np.c_[f["b0"], f["b1"]] + rng.normal(0, 0.05, (4, 2))
        Sp = f["sig"] * np.exp(rng.normal(0, 0.03, 4))
        assert neg2loglik(X, TRUE_R, Bp, Sp) > base
    assert np.allclose(f["sig"], TRUE_S, atol=0.02), f["sig"]
    cand = candidates(X, 14)
    assert len(cand) == 14 and np.all(np.diff(cand) > 0) and math.comb(30, 3) == 4060
    a = search(X, 3, grid=14)
    b = search_fast(X, 3, grid=14)
    assert a["n_eval"] == b["n_eval"] == math.comb(14, 3)
    assert a["r"] == b["r"] and abs(a["m2ll"] - b["m2ll"]) < 1e-6, (a["r"], b["r"], a["m2ll"], b["m2ll"])
    assert a["m2ll"] <= f["m2ll"] + 60 and max(abs(np.array(a["r"]) - TRUE_R)) < 0.08, a["r"]
    assert n_params(3) == 15 and n_params(2) == 11 and abs(bic(-100.0, 2, 5000) - (-100 + 11 * math.log(5000))) < 1e-12
    m, v = euler_kernel(1.2, 0.01, 0.5575, -0.5, 0.2)
    assert abs(m - (1.2 + (0.5575 - 0.6) * 0.01)) < 1e-15 and abs(v - 0.04 * 1.2 * 0.01) < 1e-15

    # 模擬的平穩分布：四段的比例接近理論（Euler 會把門檻附近抹開，所以只要求 0.03 以內）
    xe = simulate_ensemble(40000, 3000, seed=5)
    emp = np.bincount(regime(xe, TRUE_R), minlength=4) / len(xe)
    assert np.allclose(emp, mg, atol=0.03), (emp, mg)

    # 反射原理、平均首達時間、Mehler
    assert abs(cross_prob(0.5) - 0.6171) < 1e-4
    one = lambda y: np.ones_like(y)
    zero = lambda y: np.zeros_like(y)
    assert abs(mfpt(0.3, 0.0, 1.0, zero, one) - 0.21) < 1e-6
    two = lambda y: np.where(y <= 0.5, 1.0, 4.0)
    assert abs(mfpt(0.5, 0.0, 1.0, zero, two) - 5 / 32) < 2e-5
    ou = mfpt(0.0, -1.0, 1.0, lambda y: -y, lambda y: np.where(y <= 0, 1.0, 4.0))
    assert abs(ou - 0.7731) < 5e-4, ou
    tau, h = 0.7, 1e-4                                                     # ∂τψ＝½ψ''−½x²ψ
    xx = 0.6
    dt_ = (mehler(xx, tau + h) - mehler(xx, tau - h)) / (2 * h)
    dxx = (mehler(xx + h, tau) - 2 * mehler(xx, tau) + mehler(xx - h, tau)) / h ** 2
    assert abs(dt_ - (0.5 * dxx - 0.5 * xx ** 2 * mehler(xx, tau))) < 1e-6

    # Sage 對照
    n_sage = 0
    if SAGE_JSON.exists():
        sg = json.loads(SAGE_JSON.read_text(encoding="utf-8"))
        assert np.allclose(mg, sg["masses"], atol=1e-10), (mg, sg["masses"])
        assert np.allclose(log_kappa()[1:], sg["log_kappa"], atol=1e-9)
        assert abs(A - sg["ou_A"]) < 1e-14 and abs(ml - sg["ou_left"]) < 1e-14
        assert sg["comb_30_3"] == 4060 == search_count(30, 3)
        assert abs(cross_prob(0.5) - sg["cross_half"]) < 1e-12
        assert abs(mfpt(0.5, 0.0, 1.0, zero, two) - sg["mfpt_half"]) < 2e-5 and sg["mfpt_half_exact"] == "5/32"
        assert abs(ou - sg["mfpt_ou"]) < 5e-4
        assert abs(float(mehler(0.6, 0.7)) - sg["mehler_06_07"]) < 1e-13 and sg["mehler_pde_residual"] == "0"
        assert np.allclose([gamma_params(b[0], b[1], s) for b, s in zip(TRUE_B, TRUE_S)], sg["gamma_params"], atol=1e-12)
        A2, out2, mid2 = two_threshold_ou()
        assert abs(A2 - sg["two_A"]) < 1e-10 and abs(out2 - sg["two_out"]) < 1e-10 and abs(mid2 - sg["two_mid"]) < 1e-10
        assert abs(sg["ito_mean_exp_t2"] - math.e) < 1e-12 and sg["ou_mean_limit"] == "1/2" and sg["dw4_over_d2"] == "3" and sg["kl_example"] == "5/4"
        assert sg["masses_quad_agree"] is True
        n_sage = len(sg)
    if verbose:
        print(f"threshold_sde check: 模型、平穩密度（κ 遞迴＝不完全 Gamma，質量 {np.round(mg, 3).tolist()}）、Itô／Stratonovich、"
              f"AMLE（閉式解＝最小值、search＝search_fast）、模擬、首達時間、Mehler{f'、Sage 對照 {n_sage} 項' if n_sage else '（Sage 未對照）'}  OK")
    return True


def search_count(grid=30, K=3):
    """窮舉要試幾組門檻：C(grid, K)。"""
    return math.comb(grid, K)


def two_threshold_ou():
    """習題：μ＝−x，|x|>1 時 σ＝1、|x|≤1 時 σ＝2。外段 A e^{−x²}、中段 B e^{−x²/4}，σ²π 連續。回傳 (A, 外段質量, 中段質量)。"""
    out_ = math.sqrt(math.pi) * special.erfc(1.0)                          # ∫_{|x|>1} e^{−x²}
    mid_ = 0.25 * math.exp(-0.75) * 2 * math.sqrt(math.pi) * special.erf(0.5)   # (B/A)∫_{−1}^{1} e^{−x²/4}
    A = 1 / (out_ + mid_)
    return A, A * out_, A * mid_


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
