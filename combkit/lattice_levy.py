"""
combkit.lattice_levy —— 整數晶格上的長程跳躍（Lévy flight）：常返與暫留、首次回返、更新方程（1.224.0）。
來源：walk017 LecNew「離格通知２」（analog_rw2\\animation\\lattice_levy.py），內容相同，只改了路徑與檢查的規模。

模型（通知２ 第 1 節）：X_0 = 0，X_t = ξ_1 + … + ξ_t，ξ IID，
    P(ξ = n) = 1 / (2 ζ(1+α) |n|^{1+α})，n ≠ 0。
本檔算出影片要用的所有數字，並用三種方法互相核對：
    1. 特徵函數  φ_α(k) = Σ cos(nk)/n^{1+α} / ζ(1+α)。0 < k ≤ π 用級數
           ζ(1+α)(1 − φ) = −Γ(−α)cos(πα/2) k^α − Σ_{j≥1} (−1)^j ζ(1+α−2j) k^{2j}/(2j)!
       （α 非整數；|k| < 2π 收斂，k → 0 時相對精度不掉）。α = 1 用封閉式 1 − 3k/π + 3k²/(2π²)。
       和 mpmath.clcos（直接的 Clausen 級數）核對。
    2. u_t = P(X_t = 0) = (1/π)∫_0^π φ^t dk：幾何分段的 Gauss–Legendre（k 從 1e-18 到 π），t 可到 2^20。
       f_t（首次回返）、Q_t（存活）由更新方程 u_t = Σ f_j u_{t−j} 求得：
       小 T 直接解；大 T 用 FFT 的冪級數求倒數（Newton 疊代），兩者核對。
    3. Monte Carlo：numpy 的 zipf（P(|ξ|=n) = n^{−(1+α)}/ζ(1+α)）＋隨機正負號，種子 2025（上一集是 2024）。
另外：c_α、A_α、α = 1 的精確有理數 u_t、u_2 = ζ(2+2α)/(2ζ(1+α)²)、α < 1 的回家機率 1 − 1/U(1)，
都和 Sage 10.9 對照（combkit/sage_check/lattice_levy_sage.json；平常跑自我測試不需要 Sage）。

    python -m combkit.lattice_levy           自我測試（快速版：Monte Carlo 5000 人、不算 2^20 步的片尾數字）
    python -m combkit.lattice_levy --full    完整版（和影片相同：兩萬人、2^20 步；約一分鐘）
    python -m combkit.lattice_levy --plot    另外在目前的資料夾畫 preview_sim.png（六張圖的總覽）
"""
import json
import math
import sys
from functools import lru_cache
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cache" / "lattice_levy"
SAGE_JSON = HERE / "sage_check" / "lattice_levy_sage.json"

SEED = 2025                  # 上一集（analog_math.py）用 2024
STORY_ALPHA = 1.2            # 第 20000 號漫步者：上一集 R07 的重尾漫步也是 α = 1.2
STORY_T = 1_000_000          # 片尾：重新收容後第一百萬步
ALPHAS = (0.5, 1.0, 1.2, 1.5)


# ----------------------------------------------------------------------------- 跳躍分布
def zeta1(alpha):
    """ζ(1+α)：歸一化常數。"""
    return float(mp.zeta(1 + alpha))


def pmf(n, alpha):
    """P(ξ = n)；n = 0 時為 0。"""
    n = np.abs(np.asarray(n, dtype=float))
    with np.errstate(divide="ignore"):
        p = 1.0 / (2 * zeta1(alpha) * n ** (1 + alpha))
    return np.where(n == 0, 0.0, p)


def rel_prob(n, alpha):
    """P(ξ = n) / P(ξ = 1) = |n|^{−(1+α)}（通知２ 第 1 節的滑桿）。"""
    return float(abs(n)) ** (-(1 + alpha))


def c_alpha(alpha):
    """1 − φ_α(k) ~ c_α |k|^α，0 < α < 2。"""
    return math.pi / (2 * zeta1(alpha) * math.gamma(1 + alpha) * math.sin(math.pi * alpha / 2))


def A_alpha(alpha):
    """u_t ~ A_α t^{−1/α}，0 < α < 2。"""
    return math.gamma(1 / alpha) / (math.pi * alpha * c_alpha(alpha) ** (1 / alpha))


# ----------------------------------------------------------------------------- 特徵函數
@lru_cache(maxsize=None)
def _series(alpha, J=60):
    """ζ(1+α)(1 − φ) = a0 k^α + Σ_j b_j k^{2j} 的係數（α 非整數）。"""
    mp.mp.dps = 30
    a0 = float(-mp.gamma(-alpha) * mp.cos(mp.pi * alpha / 2))
    b = np.array([float(-(-1) ** j * mp.zeta(1 + alpha - 2 * j) / mp.factorial(2 * j)) for j in range(1, J + 1)])
    return a0, b


def one_minus_phi(k, alpha):
    """1 − φ_α(k)，0 ≤ |k| ≤ π（以 2π 為週期折回）。小 k 也保有相對精度。"""
    k = np.abs(np.asarray(k, dtype=float)) % (2 * math.pi)
    k = np.minimum(k, 2 * math.pi - k)
    if alpha == 1.0:
        return (3 / math.pi) * k - (3 / (2 * math.pi ** 2)) * k ** 2
    if float(alpha).is_integer():                                # α = 2, 3, …：直接用 Clausen 級數
        z = zeta1(alpha)
        f = np.frompyfunc(lambda x: 1.0 - float(mp.clcos(1 + alpha, x)) / z, 1, 1)
        return f(k).astype(float)
    a0, b = _series(alpha)
    k2 = k * k
    poly = np.zeros_like(k)
    for bj in b[::-1]:                                           # Horner：Σ b_j (k²)^j
        poly = (poly + bj) * k2
    return (a0 * k ** alpha + poly) / zeta1(alpha)


def phi(k, alpha):
    return 1.0 - one_minus_phi(k, alpha)


# ----------------------------------------------------------------------------- u_t = P(X_t = 0)
@lru_cache(maxsize=None)
def kgrid(kmin=1e-18, per_decade=3, order=24):
    """[kmin, π] 的幾何分段 Gauss–Legendre 節點與權重。"""
    x, w = np.polynomial.legendre.leggauss(order)
    edges = np.geomspace(kmin, math.pi, int(per_decade * math.log10(math.pi / kmin)) + 1)
    ks, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        ks.append((b - a) / 2 * x + (a + b) / 2)
        ws.append((b - a) / 2 * w)
    return np.concatenate(ks), np.concatenate(ws), kmin


def return_probs(alpha, T, chunk=4096):
    """u_0 … u_T。大 T 存快取（cache/u_<α>_<T>.npy）。"""
    path = CACHE / f"u_{alpha:g}_{T}.npy"
    if T >= 50_000 and path.exists():
        return np.load(path)
    k, w, kmin = kgrid()
    ph = phi(k, alpha)
    L, sgn = np.log(np.abs(ph)), np.sign(ph)
    neg = sgn < 0
    u = np.empty(T + 1)
    for t0 in range(0, T + 1, chunk):
        t = np.arange(t0, min(T + 1, t0 + chunk), dtype=float)[:, None]
        mag = np.exp(t * L[None, :])
        mag[:, neg] *= np.where(t % 2 == 0, 1.0, -1.0)            # φ < 0 的節點：(−1)^t
        u[t0:t0 + len(t)] = mag @ w / math.pi
    u += kmin / math.pi                                         # [0, kmin] 上 φ ≈ 1
    u[0] = 1.0
    if T >= 50_000:
        CACHE.mkdir(exist_ok=True)
        np.save(path, u)
    return u


def green_at_one(alpha):
    """U(1) = Σ u_t = E[N_0]（造訪原點的期望次數，含起點）。α < 1 才有限。"""
    if alpha >= 1:
        return math.inf
    k, w, kmin = kgrid()
    head = kmin ** (1 - alpha) / (c_alpha(alpha) * (1 - alpha))  # [0, kmin] 上 1 − φ ≈ c k^α
    return float((w / one_minus_phi(k, alpha)).sum() + head) / math.pi


def return_probability(alpha):
    """最終回到原點的機率 F(1) = 1 − 1/U(1)。α ≥ 1 為 1（常返）。"""
    return 1.0 if alpha >= 1 else 1.0 - 1.0 / green_at_one(alpha)


# ----------------------------------------------------------------------------- 更新方程
def first_return_direct(u):
    """u_t = Σ_{j=1}^t f_j u_{t−j} 逐項解出 f（O(T²)，T 幾千以內）。"""
    T = len(u) - 1
    f = np.zeros(T + 1)
    for t in range(1, T + 1):
        f[t] = u[t] - np.dot(f[1:t], u[t - 1:0:-1])
    return f


def _conv(x, y, n):
    N = 1 << (len(x) + len(y) - 2).bit_length()
    return np.fft.irfft(np.fft.rfft(x, N) * np.fft.rfft(y, N), N)[:n]


def series_inverse(a, n):
    """冪級數 1/a(z) 的前 n 項（FFT＋Newton 疊代）。"""
    b = np.array([1.0 / a[0]])
    m = 1
    while m < n:
        m = min(2 * m, n)
        e = -_conv(a[:m], b, m)
        e[0] += 2.0
        b = _conv(b, e, m)
    return b


def renewal(u):
    """由 u 求 f（首次回返）與 Q（存活）：F = 1 − 1/U，Q = 1/((1−z)U)。"""
    V = series_inverse(u, len(u))            # 1/U = 1 − F
    f = -V
    f[0] = 0.0
    Q = np.cumsum(V)                         # Q_t = 1 − Σ_{j≤t} f_j
    return f, Q


# ----------------------------------------------------------------------------- α = 1 的精確值
def exact_alpha1(tmax):
    """α = 1：φ = 1 − 3x + 3x²/2（x = k/π），u_t = ∫_0^1 φ^t dx 是有理數。回傳 Fraction 的 u、f、Q。"""
    from fractions import Fraction as Fr
    base = [Fr(1), Fr(-3), Fr(3, 2)]
    poly = [Fr(1)]
    u = [Fr(1)]
    for _ in range(tmax):
        new = [Fr(0)] * (len(poly) + 2)
        for i, p in enumerate(poly):
            for j, q in enumerate(base):
                new[i + j] += p * q
        poly = new
        u.append(sum(c / (i + 1) for i, c in enumerate(poly)))
    f = [Fr(0)] * (tmax + 1)
    for t in range(1, tmax + 1):
        f[t] = u[t] - sum(f[j] * u[t - j] for j in range(1, t))
    Q = [Fr(1)]
    for t in range(1, tmax + 1):
        Q.append(Q[-1] - f[t])
    return u, f, Q


# ----------------------------------------------------------------------------- Monte Carlo
def sample_steps(rng, alpha, size):
    """P(ξ = ±n) = 1/(2ζ n^{1+α})：zipf 的 |n| 乘上隨機正負號。"""
    return rng.zipf(1 + alpha, size=size).astype(np.int64) * rng.choice(np.array([-1, 1], np.int64), size=size)


def mc_first_return(alpha, M=20000, T=1000, seed=SEED, chunk=2000):
    """M 名漫步者各走 T 步：回傳首次回返時間（沒回來記 0）與 X_2 = 0 的比例。α ≥ 0.5（再小 int64 會溢位）。"""
    assert alpha >= 0.5
    rng = np.random.default_rng(seed)
    tau = np.zeros(M, np.int64)
    at2 = 0
    for m0 in range(0, M, chunk):
        X = np.cumsum(sample_steps(rng, alpha, (min(chunk, M - m0), T)), axis=1)
        hit = X == 0
        any_ = hit.any(axis=1)
        tau[m0:m0 + len(X)] = np.where(any_, hit.argmax(axis=1) + 1, 0)
        at2 += int(hit[:, 1].sum())
    return tau, at2 / M


# ----------------------------------------------------------------------------- 給畫面用的資料
def spacetime_demo(T=40, alpha=1.0, seed=SEED):
    """「兩種隨機漫步的差別」：同一組種子下，±1 漫步與 Lévy 漫步的 X_0 … X_T。"""
    rng = np.random.default_rng(seed)
    simple = np.concatenate([[0], np.cumsum(rng.choice([-1, 1], T))])
    levy = np.concatenate([[0], np.cumsum(sample_steps(rng, alpha, T))])
    return simple, levy


EXAMPLE_STEPS = (3, -1, 2, -4, 5, -2, -3)          # 位置 3, 2, 4, 0, 5, 3, 0：τ = 4，第 7 步也在原點


def example_path():
    X = np.concatenate([[0], np.cumsum(EXAMPLE_STEPS)])
    tau = int(np.argmax(X[1:] == 0) + 1)
    return X, tau


def propagator(alpha, t, N=1 << 14):
    """p_t(x)，x = −N/2 … N/2−1（在 Z_N 上做 DFT，等於把 X_t 對 N 取模；畫面範圍內誤差可忽略）。"""
    k = 2 * math.pi * np.arange(N) / N
    p = np.fft.ifft(phi(k, alpha) ** t).real
    return np.arange(-N // 2, N // 2), np.fft.fftshift(p)


def stable_density(alpha, x):
    """標準化對稱 α-穩定密度（特徵函數 exp(−|k|^α)）：(1/π)∫_0^∞ cos(kx) e^{−k^α} dk。"""
    from scipy.integrate import quad
    x = np.atleast_1d(np.asarray(x, float))
    out = []
    for xi in x:
        if xi == 0:
            out.append(math.gamma(1 + 1 / alpha) / math.pi)
        else:
            out.append(quad(lambda k: math.exp(-k ** alpha), 0, np.inf, weight="cos", wvar=abs(xi))[0] / math.pi)
    return np.array(out)


def riemann_terms(alpha, h, nmax=40):
    """第 3 節的 Riemann sum：u_n = nh 與 (1 − cos u)/u^{1+α}。"""
    u = h * np.arange(1, nmax + 1)
    return u, (1 - np.cos(u)) / u ** (1 + alpha)


@lru_cache(maxsize=None)
def story():
    """片尾的數字：第 20000 號漫步者（α = 1.2）重新收容後第一百萬步還沒回家的機率等。"""
    T = 1 << 20
    u = return_probs(STORY_ALPHA, T)
    f, Q = renewal(u)
    return dict(alpha=STORY_ALPHA, T=STORY_T, Q_T=float(Q[STORY_T]), Q_1000=float(Q[1000]),
                Q_100=float(Q[100]), u=u, f=f, Q=Q, mean_partial=float(Q[:STORY_T].sum()))


# ----------------------------------------------------------------------------- 自我測試
def check(full=False):
    sys.stdout.reconfigure(encoding="utf-8")
    M_MC = 20000 if full else 5000
    ok = True

    def rep(name, good, detail=""):
        nonlocal ok
        ok &= bool(good)
        print(f"[{'OK' if good else 'FAIL'}] {name} {detail}")

    # 1. 跳躍分布
    for a in ALPHAS:
        n = np.arange(1, 2_000_001)
        tail = 2 * 2_000_000 ** (-a) / (a * 2 * zeta1(a))                # Σ_{|n|>N} ≈ ∫
        s = 2 * pmf(n, a).sum() + tail
        rep(f"α={a:g} 機率總和 = 1", abs(s - 1) < 2e-6 * (1 + 1 / a), f"{s:.8f}")
    rep("相對機率 α=1：10 步 1.00e-2、100 步 1.00e-4",
        f"{rel_prob(10, 1.0):.2e}" == "1.00e-02" and f"{rel_prob(100, 1.0):.2e}" == "1.00e-04")

    # 2. 特徵函數：級數 vs Clausen 級數；小 k 的 c_α
    for a in (0.5, 1.2, 1.5, 1.0):
        ks = np.array([1e-3, 0.1, 0.7, 2.0, math.pi])
        mine = phi(ks, a)
        ref = np.array([float(mp.clcos(1 + a, x)) / zeta1(a) for x in ks])
        rep(f"α={a:g} φ(k) 和 mpmath.clcos 一致", np.abs(mine - ref).max() < 1e-12, f"max diff {np.abs(mine - ref).max():.1e}")
        if a < 2:
            r = one_minus_phi(1e-8, a) / (c_alpha(a) * 1e-8 ** a)
            rep(f"α={a:g} (1 − φ)/(c_α k^α) → 1", abs(r - 1) < 1e-3, f"{r:.6f}")
    rep("φ(π) = −(1 − 2^{−α})", abs(phi(math.pi, 1.2) + (1 - 2 ** -1.2)) < 1e-12)

    # 3. u_t：u_1 = 0、u_2 = ζ(2+2α)/(2ζ²)、α = 1 的有理數、漸近 A_α t^{−1/α}
    ue, fe, Qe = exact_alpha1(12)
    u1 = return_probs(1.0, 4000)
    rep("α=1 u_t 和精確有理數一致（t ≤ 12）", max(abs(u1[t] - float(ue[t])) for t in range(13)) < 1e-13,
        f"u_2 = {ue[2]}，u_3 = {ue[3]}")
    for a in ALPHAS:
        u = return_probs(a, 4000)
        u2 = float(mp.zeta(2 + 2 * a)) / (2 * zeta1(a) ** 2)
        rep(f"α={a:g} u_1 = 0、u_2 = ζ(2+2α)/(2ζ(1+α)²)", abs(u[1]) < 1e-14 and abs(u[2] - u2) < 1e-13,
            f"u_2 = {u[2]:.6f}")
        r = u[4000] / (A_alpha(a) * 4000 ** (-1 / a))
        rep(f"α={a:g} u_t / (A_α t^(−1/α)) 在 t = 4000 接近 1", abs(r - 1) < 0.05, f"{r:.4f}")

    # 4. 更新方程：直接解 vs FFT Newton；α = 1 精確
    for a in ALPHAS:
        u = return_probs(a, 3000)
        fd = first_return_direct(u)
        f, Q = renewal(u)
        rep(f"α={a:g} f_t：直接解 = FFT 求倒數", np.abs(fd - f).max() < 1e-12, f"max diff {np.abs(fd - f).max():.1e}")
        rep(f"α={a:g} Q_t = 1 − Σ f_j，單調遞減", np.all(np.diff(Q) <= 1e-15) and abs(Q[-1] - (1 - fd[1:].sum())) < 1e-12)
    u = return_probs(1.0, 12)
    f, Q = renewal(u)
    rep("α=1 f_t、Q_t 和精確有理數一致", max(abs(f[t] - float(fe[t])) + abs(Q[t] - float(Qe[t])) for t in range(13)) < 1e-12,
        f"f_2 = {fe[2]}，Q_4 = {float(Qe[4]):.6f}")

    # 5. 回家機率（α < 1 暫留）
    for a in (0.5, 0.8):
        R = return_probability(a)
        u = return_probs(a, 1 << 16)
        f, Q = renewal(u)
        tailF = 1 - Q[-1]
        rep(f"α={a:g} 回家機率 1 − 1/U(1) = {R:.6f}；到 2^16 步已回家 {tailF:.6f}", tailF < R and R - tailF < 0.02)

    # 6. Monte Carlo
    for a in ALPHAS:
        u = return_probs(a, 1000)
        f, Q = renewal(u)
        tau, p2 = mc_first_return(a, M=M_MC)
        for t in (10, 100, 1000):
            emp = float(((tau > 0) & (tau <= t)).mean())
            ex = 1 - Q[t]
            z = (emp - ex) / math.sqrt(ex * (1 - ex) / len(tau))
            rep(f"α={a:g} MC：{t} 步內回家 {emp:.4f}，理論 {ex:.4f}", abs(z) < 4, f"z = {z:+.2f}")
        z2 = (p2 - u[2]) / math.sqrt(u[2] * (1 - u[2]) / len(tau))
        rep(f"α={a:g} MC：X_2 = 0 的比例 {p2:.4f}，理論 {u[2]:.4f}", abs(z2) < 4, f"z = {z2:+.2f}")

    # 7. 例子、傳播子、穩定分布
    X, tau = example_path()
    rep("示意路徑 τ = 4、第 7 步也在原點", tau == 4 and X[7] == 0, f"X = {X.tolist()}")
    x, p = propagator(1.0, 2)
    rep("傳播子 p_2(0) = u_2（差的是對 2^14 取模折回的機率，約 1e-8）、總和 1",
        abs(p[x == 0][0] - 0.2) < 1e-7 and abs(p.sum() - 1) < 1e-10)
    xs = np.array([0.0, 0.5, 2.0])
    rep("α=1 穩定密度 = Cauchy", np.abs(stable_density(1.0, xs) - 1 / (math.pi * (1 + xs ** 2))).max() < 1e-7)
    rep("α=2 穩定密度 = Gaussian", np.abs(stable_density(2.0, xs) - np.exp(-xs ** 2 / 4) / (2 * math.sqrt(math.pi))).max() < 1e-7)

    # 8. 片尾數字（--full）
    S = story() if full else None
    if S is None:
        print("[--] 第 20000 號的 2^20 步（加 --full 才算）")
    else:
        rep(f"第 20000 號（α = {S['alpha']}）：Q_100 = {S['Q_100']:.4f}，Q_1000 = {S['Q_1000']:.4f}，"
            f"Q_1000000 = {S['Q_T']:.4f}", 0 < S["Q_T"] < S["Q_1000"] < S["Q_100"] < 1 and f"{S['Q_T']:.3f}" == "0.056")
        tt = np.array([1e4, 1e5, 1e6]).astype(int)
        slope = np.diff(np.log(S["Q"][tt])) / np.diff(np.log(tt))
        rep(f"Q_t ~ t^(1/α − 1) = t^{1 / STORY_ALPHA - 1:.4f}", np.all(np.abs(slope - (1 / STORY_ALPHA - 1)) < 0.03),
            f"局部斜率 {np.round(slope, 4).tolist()}")
        rep(f"E[τ] = Σ Q_t 發散：前一百萬項的和 {S['mean_partial']:.0f}", S["mean_partial"] > 1e4)

    # 9. Sage
    if SAGE_JSON.exists():
        sg = json.loads(SAGE_JSON.read_text(encoding="utf-8"))
        for a_s, v in sg["c_alpha"].items():
            rep(f"Sage c_α（α={a_s}）", abs(c_alpha(float(a_s)) - v) < 1e-10, f"{v:.10f}")
        for a_s, (I, ex) in sg["c_integral_check"].items():
            rep(f"Sage ∫(1−cos u)/u^(1+α) = π/(2Γ(1+α)sin(πα/2))（α={a_s}，mpmath quadosc）", abs(I / ex - 1) < 1e-5)
        for a_s, v in sg["u2"].items():
            rep(f"Sage u_2 = ζ(2+2α)/(2ζ(1+α)²)（α={a_s}）", abs(return_probs(float(a_s), 2)[2] - v) < 1e-13)
        for a_s, v in sg["A_alpha"].items():
            rep(f"Sage A_α（α={a_s}）", abs(A_alpha(float(a_s)) - v) < 1e-10)
        for a_s, d in sg["phi"].items():
            mine = phi(np.array([float(k) for k in d]), float(a_s))
            rep(f"Sage φ（α={a_s}，PARI Hurwitz ζ）", np.abs(mine - np.array(list(d.values()))).max() < 1e-12)
        for a_s, d in sg["u_t"].items():
            u = return_probs(float(a_s), 20)
            rep(f"Sage u_t 數值積分（α={a_s}）", max(abs(u[int(t)] - v) for t, v in d.items()) < 1e-9)
        rep("Sage α=1 精確 u_t、f_t", [str(x) for x in ue] == sg["alpha1_u"] and [str(x) for x in fe] == sg["alpha1_f"],
            f"u_2 = {sg['alpha1_u'][2]}")
        rep("Sage u_2 = ζ(4)/(2ζ(2)²) = 1/5", sg["u2_alpha1"] == "1/5")
        for a_s, v in sg["return_prob"].items():
            rep(f"Sage 回家機率（α={a_s}）", abs(return_probability(float(a_s)) - v) < 1e-7, f"{v:.8f}")
    else:
        print("[--] Sage 未對照（sage_check/lattice_levy_sage.json 不存在）")
    print("lattice_levy：跳躍分布、特徵函數、u_t、更新方程、回家機率、Monte Carlo、Sage 對照", "全部驗證通過" if ok else "有失敗")
    return ok


# ----------------------------------------------------------------------------- 預覽圖
def plot(out="preview_sim.png"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": ["Microsoft YaHei", "DejaVu Sans"], "mathtext.fontset": "custom",
                         "mathtext.rm": "Microsoft YaHei", "mathtext.it": "DejaVu Sans:italic", "mathtext.fallback": "cm"})
    BLUE, RED, WHITE, CYAN = "#1F25C9", "#FF3B3B", "#F2F2F2", "#7FE7FF"
    fig, ax = plt.subplots(2, 3, figsize=(18, 10), facecolor=BLUE)
    for a in ax.flat:
        a.set_facecolor(BLUE)
        a.tick_params(colors=WHITE)
        for s in a.spines.values():
            s.set_color(WHITE)
    cols = {0.5: CYAN, 1.0: WHITE, 1.2: RED, 1.5: "#FFD24A"}

    a = ax[0, 0]                                                   # 1. 相對機率
    n = np.arange(1, 11)
    for al, off in ((0.5, -0.27), (1.0, 0.0), (2.0, 0.27)):
        a.bar(n + off, n ** (-(1 + al)), width=0.26, color={0.5: CYAN, 1.0: WHITE, 2.0: "#FFD24A"}[al], label=f"α = {al:g}")
    a.set_title("單步跳躍的相對機率 $|n|^{-(1+α)}$", color=WHITE)
    a.legend(facecolor=BLUE, labelcolor=WHITE)

    a = ax[0, 1]                                                   # 2. 時空圖
    simple, levy = spacetime_demo()
    t = np.arange(len(simple))
    a.plot(simple, t, "-o", color=CYAN, ms=3, lw=1, label="±1 漫步")
    a.plot(levy, t, "-o", color=RED, ms=3, lw=1, label="Lévy α = 1")
    a.axvline(0, color=WHITE, lw=0.6, ls=":")
    a.set_title("兩種隨機漫步（時間由下往上，種子 2025）", color=WHITE)
    a.legend(facecolor=BLUE, labelcolor=WHITE)

    a = ax[0, 2]                                                   # 3. 穩定分布
    x = np.linspace(-6, 6, 241)
    for al, c in ((2.0, CYAN), (1.5, "#FFD24A"), (1.0, RED)):
        a.plot(x, stable_density(al, x), color=c, label=f"α = {al:g}")
    a.set_title("長時間極限：exp(−|k|^α) 的密度", color=WHITE)
    a.legend(facecolor=BLUE, labelcolor=WHITE)

    a = ax[1, 0]                                                   # 4. u_t
    T = 4000
    tt = np.arange(1, T + 1)
    for al in ALPHAS:
        u = return_probs(al, T)
        a.loglog(tt[1:], u[2:], color=cols[al], label=f"α = {al:g}")
        a.loglog(tt[10:], A_alpha(al) * tt[10:] ** (-1 / al), color=cols[al], ls=":", lw=1)
    a.set_title("$u_t = P(X_t = 0)$ 與 $A_α t^{-1/α}$（虛線）", color=WHITE)
    a.legend(facecolor=BLUE, labelcolor=WHITE)

    a = ax[1, 1]                                                   # 5. Q_t
    S = story()   # 2^20 步，第一次約半分鐘
    for al in (0.5, 1.0, 1.5):
        u = return_probs(al, 1 << 16)
        f, Q = renewal(u)
        a.semilogx(np.arange(1, len(Q)), Q[1:], color=cols[al], label=f"α = {al:g}")
        if al < 1:
            a.axhline(1 - return_probability(al), color=cols[al], ls=":", lw=1)
    a.semilogx(np.arange(1, len(S["Q"])), S["Q"][1:], color=RED, lw=2, label="α = 1.2（第 20000 號）")
    a.plot([STORY_T], [S["Q_T"]], "o", color=RED)
    a.annotate(f"第一百萬步：{S['Q_T']:.3f}", (STORY_T, S["Q_T"]), (3e3, 0.42), color=RED,
               arrowprops=dict(color=RED, arrowstyle="->"))
    a.set_ylim(0, 1)
    a.set_title("存活機率 $Q_t = P(τ > t)$（虛線：永遠不回家的機率）", color=WHITE)
    a.legend(facecolor=BLUE, labelcolor=WHITE, loc="lower left")

    a = ax[1, 2]                                                   # 6. Monte Carlo vs 更新方程
    for al in (0.5, 1.0, 1.5):
        u = return_probs(al, 1000)
        f, Q = renewal(u)
        tau, _ = mc_first_return(al)
        ts = np.unique(np.geomspace(1, 1000, 30).astype(int))
        emp = [((tau > 0) & (tau <= s)).mean() for s in ts]
        a.semilogx(np.arange(1, 1001), 1 - Q[1:], color=cols[al], label=f"α = {al:g} 更新方程")
        a.semilogx(ts, emp, "o", color=cols[al], ms=4, mfc="none")
    a.set_title("t 步內回家的比例：理論（線）vs 兩萬名漫步者（圈）", color=WHITE)
    a.legend(facecolor=BLUE, labelcolor=WHITE)

    fig.suptitle("離格通知２　模擬結果總覽（lattice_levy.py）", color=WHITE, fontsize=20)
    fig.tight_layout()
    fig.savefig(out, dpi=110, facecolor=BLUE)
    print("saved", out)


if __name__ == "__main__":
    good = check(full="--full" in sys.argv)
    if "--plot" in sys.argv:
        plot()
    sys.exit(0 if good else 1)
