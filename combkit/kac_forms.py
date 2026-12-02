# 由 combkit/tools/sync_from_etudiant_art.py 從 art/kacart 的 codes/kac_forms.py 複製；請改那份再同步。
"""
kac_forms.py —— kacart（醉漢與電報，etudiant／kac_telegraph）的數學。純 Python，不 import manim。

（相對路徑以 manim\\projects\\art\\kacart\\codes\\ 為基準。）
基本的模型與數字全部沿用 combkit.kac（= etudiant/topics/kac_telegraph/codes/utils/kac.py，已和 SageMath 對照）；
本檔只補畫面需要的新計算，每個上畫面的數字在 check() 用兩種以上算法核對，Sage 能算的讀 sage_check/kac_forms_sage.json。
預設 a = v = 1。Fourier 慣例照 numpy：φ(x) = Σ φ̂(ξ) e^{+iξx}。

    K                                   combkit.kac
    walks(n_paths, n_steps, p, seed)    離散醉漢（每步以機率 p 掉頭），格點位置 (n_paths, n_steps + 1)，一半往左出發
    runs(path)                          一條路徑切成方向不變的直段 [(i0, i1, ±1)]
    keep_prob(p, n)                     n 步一次都沒掉頭 (1 − p)^{n−1}
    fpm_hat(xi, t, a, v)                (11)(12) 的 Fourier 乘數（F⁺、F⁻ 初值相同）閉式：e^{−at}[cosh ωt + (a ± iξv) sinh(ωt)/ω]
    fpm_solve(phi, x, t, a, v)          F⁺、F⁻（FFT；t 可以是一串時刻）
    lattice_vs_pde(dt)                  遞迴 (8)(9)（格距 vΔt）與連續解在 t = 1 的格點值與最大誤差（04）
    comb_phi(x)、fg_rows(ts, xs)        五個窄高斯的初值；F = (F⁺+F⁻)/2、G = (F⁺−F⁻)/2 的時空場（05）
    right_start(x, t, a, v)             全部往右出發時前向密度 ρ⁺、ρ⁻ 的連續部分（Bessel 閉式；ρ⁺ 另有原子 e^{−at} 在 x = vt）
    backward_F(x, t, a, v)              Kac 的後向期望 F⁺、F⁻（φ = δ）的連續部分：F⁺(x) = p_R(−x)、F⁻(x) = p_R(x)，p_R = ρ⁺ + ρ⁻
    G_point(x, t, a, v)                 點源的 G = (F⁺−F⁻)/2 的連續部分 −(a e^{−at}/2v)(x/vr) I₁(ar)
    hill_phi(x)、strip_rows(a, ts, xs)  小山丘（σ = 0.3）在不同 a 的時空場（07）
    mult_rows(xis, ts, a)               乘數 m(ξ, t)（08；a = RIDGE_A = 0.3）；mult_real(xi, t, a) 是三種情形的實數公式（第二種算法）
    poisson_rows(M, a, t, seed)         Poisson 時鐘條碼：N = k 的列數 round(M·P(N = k))，每列 k 個均勻次序統計量（09）
    dice_exact(x)、dice_mc(xs, n, seed)、swarm(n, seed)   φ = 1[1, 2]、t = 2 的 Kac 公式精確值與蒙地卡羅（10）
    coin_rows(n, seed)、clock_rows(n, seed)   離散法（每步一個亂數）與 Poisson 法（每次碰撞一個亂數）的亂數位置（11）
    heat_out(t)                         熱方程（D = v²/2a）點源在 |x| > vt 的質量 erfc(√(t/2))（13）
    msd_cross(a)                        均方位移兩條漸近線 v²t² 與 2Dt 的交點 t = 1/a（14）
    partial_sums(q, n)                  (44) 的部分和 Σ_{k≤n} (−q)^k（S = 1）；極限 1/(1+q)（只在 q < 1 收斂）（15）
    cobweb(q, n, bound)                 部分和的遞迴 s_{n+1} = 1 − q s_n 的蛛網圖（15）
    disc_profiles()                     二維電報（t = 0.5）與波動（T = 0.5）的徑向剖面（16）；fft2_min(...) 第二種算法
    NUM                                 畫面上的數字（check() 逐一 assert）
    check()
"""
from __future__ import annotations

import functools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy import integrate, special

sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
from combkit import kac as K          # noqa: E402

HERE = Path(__file__).resolve().parent
SAGE_JSON = HERE / "sage_check" / "kac_forms_sage.json"
A, V = 1.0, 1.0

# ---------------------------------------------------------------- 參數（16 張）
P_PERSIST, P_FAIR = 0.1, 0.5                         # 01
GRID_P = (0.02, 0.05, 0.1, 0.2, 0.35, 0.5)           # 02：(1 − p)^9
SKY_P, SKY_N = 0.1, tuple(range(2, 25, 2))           # 03
LAT_A, LAT_T, LAT_DT = 1.5, 1.0, (0.2, 0.1, 0.05, 0.025)   # 04（研究生 demo03 的參數）
COMB_A, COMB_X, COMB_S = 0.3, (-3.0, -1.5, 0.0, 1.5, 3.0), 0.06   # 05
BF_T = (0.5, 1.0, 1.5)                               # 06
STRIP_A = (0.0, 0.25, 0.5, 1.0, 2.0, 10.0, 30.0)     # 07
RIDGE_A = 0.3                                        # 08：ξ = a/v = 0.3 是臨界的那一列
RIDGE_XI = tuple(float(z) for z in np.round(np.arange(0, 3.6001, 0.075), 6))
CLOCK_M, CLOCK_T = 300, 3.0                          # 09
DICE_T, DICE_NS = 2.0, (10, 100, 1000, 200000)       # 10
COST_DT, COST_T = 0.01, 2.0                          # 11
WAKE_T = (0.5, 1.0, 2.0, 3.0)                        # 12、13
MSD_A = (0.1, 0.3, 1.0, 3.0, 10.0)                   # 14
SUM_Q = (0.3, 0.5, 0.65, 0.8, 0.9, 0.95, 0.98, 1.02, 1.06, 1.12, 1.25, 1.5)   # 15


# ---------------------------------------------------------------- 01–03 離散
def walks(n_paths, n_steps, p, seed):
    return K.discrete_walk(n_paths, n_steps, a=p, dt=1.0, v=1.0, rng=seed)


def runs(path):
    d = np.diff(np.asarray(path))
    out, i = [], 0
    for j in range(1, len(d) + 1):
        if j == len(d) or d[j] != d[i]:
            out.append((i, j, int(d[i])))
            i = j
    return out


def keep_prob(p, n):
    return (1 - p) ** (n - 1)


# ---------------------------------------------------------------- 04–06 兩群機率
def _shc(xi, t, a, v):
    xi, t = np.asarray(xi, float), np.asarray(t, float)
    w = np.sqrt((a * a - (xi * v) ** 2) + 0j) + 0 * t
    wt = w * t
    small = np.abs(w) < 1e-12
    sh = np.where(small, t + 0 * w, np.sinh(wt) / np.where(small, 1, w))
    return np.cosh(wt), sh


def fpm_hat(xi, t, a=A, v=V):
    ch, sh = _shc(xi, t, a, v)
    e = np.exp(-a * np.asarray(t, float))
    xi = np.asarray(xi, float)
    return e * (ch + (a + 1j * xi * v) * sh), e * (ch + (a - 1j * xi * v) * sh)


def fpm_solve(phi, x, t, a=A, v=V):
    """F⁺、F⁻（實數）。t 是一串時刻時回傳 (len(t), len(x))。"""
    xi = 2 * np.pi * np.fft.fftfreq(len(x), x[1] - x[0])
    ph = np.fft.fft(phi)
    tt = np.atleast_1d(np.asarray(t, float))[:, None]
    up, um = fpm_hat(xi[None, :], tt, a, v)
    Fp, Fm = np.fft.ifft(ph * up, axis=1).real, np.fft.ifft(ph * um, axis=1).real
    return (Fp[0], Fm[0]) if np.ndim(t) == 0 else (Fp, Fm)


def lat_phi(x):
    return np.exp(-x ** 2 / 0.08) + 0.6 * np.exp(-(x - 1.2) ** 2 / 0.3)


_LX = np.arange(-4096, 4096) * 0.003125            # [−12.8, 12.8)，格距 0.025/8：每個 Δt 的格點都在上面


@functools.lru_cache(maxsize=None)
def _lat_exact():
    return fpm_solve(lat_phi(_LX), _LX, LAT_T, LAT_A, 1.0)


@functools.lru_cache(maxsize=None)
def lattice_vs_pde(dt):
    """回傳 (格點 x, 遞迴 F⁺, 遞迴 F⁻, 精確 F⁺, 精確 F⁻, 最大誤差)。"""
    step = int(round(dt / 0.003125))
    idx = np.arange(0, len(_LX), step)
    idx = idx[np.abs(_LX[idx]) <= 12.0]
    xl = _LX[idx]
    n = int(round(LAT_T / dt))
    Fp, Fm = K.recursion(lat_phi(xl), n, LAT_A * dt)
    ep, em = _lat_exact()
    err = max(np.abs(Fp[n] - ep[idx]).max(), np.abs(Fm[n] - em[idx]).max())
    return xl, Fp[n], Fm[n], ep[idx], em[idx], float(err)


def comb_phi(x):
    return sum(np.exp(-(x - c) ** 2 / (2 * COMB_S ** 2)) for c in COMB_X) / (math.sqrt(2 * math.pi) * COMB_S)


_CX = np.arange(-8192, 8192) * (40.0 / 16384)       # [−20, 20)


def fg_rows(ts, xs, chunk=200):
    """F = (F⁺+F⁻)/2、G = (F⁺−F⁻)/2 在時刻 ts、位置 xs 的值 (len(ts), len(xs))。"""
    ph = comb_phi(_CX)
    F = np.empty((len(ts), len(xs)))
    G = np.empty_like(F)
    for i in range(0, len(ts), chunk):
        Fp, Fm = fpm_solve(ph, _CX, np.asarray(ts[i:i + chunk]), COMB_A, 1.0)
        for j in range(Fp.shape[0]):
            F[i + j] = np.interp(xs, _CX, (Fp[j] + Fm[j]) / 2)
            G[i + j] = np.interp(xs, _CX, (Fp[j] - Fm[j]) / 2)
    return F, G


def right_start(x, t, a=A, v=V):
    """全部往右出發：ρ⁻ = (a e^{−at}/2v) I₀(ar)，ρ⁺ 的連續部分 = (a e^{−at}/2v) (vt + x)/(vr) I₁(ar)，r = √(t² − x²/v²)。"""
    x = np.asarray(x, float)
    s = t * t - (x / v) ** 2
    rp, rm = np.zeros_like(x), np.zeros_like(x)
    m = s > 0
    r = np.sqrt(s[m])
    z = a * r
    pre = a / (2 * v) * np.exp(-a * t + z)
    rm[m] = pre * special.i0e(z)
    with np.errstate(invalid="ignore", divide="ignore"):
        q = np.where(r > 1e-9, special.i1e(z) / np.where(r > 1e-9, r, 1), a / 2)
    rp[m] = pre * (v * t + x[m]) / v * q
    return rp, rm


def backward_F(x, t, a=A, v=V):
    """φ = δ：F⁺(x, t) = p_R(−x)、F⁻(x, t) = p_R(x)（連續部分；F⁺ 的原子在 x = −vt、F⁻ 的在 +vt，各重 e^{−at}）。"""
    x = np.asarray(x, float)
    pp = sum(right_start(-x, t, a, v))
    pm = sum(right_start(x, t, a, v))
    return pp, pm


def G_point(x, t, a=A, v=V):
    x = np.asarray(x, float)
    s = t * t - (x / v) ** 2
    out = np.zeros_like(x)
    m = s > 0
    r = np.sqrt(s[m])
    z = a * r
    with np.errstate(invalid="ignore", divide="ignore"):
        q = np.where(r > 1e-9, special.i1e(z) / np.where(r > 1e-9, r, 1), a / 2)
    out[m] = -a / (2 * v) * np.exp(-a * t + z) * x[m] / v * q
    return out


# ---------------------------------------------------------------- 07、08 琴弦到墨水、乘數
def hill_phi(x):
    return np.exp(-np.asarray(x) ** 2 / 0.18) / math.sqrt(2 * math.pi * 0.09)


_HX = np.linspace(-12, 12, 4096, endpoint=False)      # 和 K.screen_numbers 的 hill_reldiff 同一個格子


def strip_rows(a, ts, xs, chunk=300):
    xi = 2 * np.pi * np.fft.fftfreq(len(_HX), _HX[1] - _HX[0])
    ph = np.fft.fft(hill_phi(_HX))
    out = np.empty((len(ts), len(xs)))
    for i in range(0, len(ts), chunk):
        tt = np.asarray(ts[i:i + chunk], float)[:, None]
        m = np.array([K.telegraph_multiplier(xi, float(t), a, 1.0) for t in tt[:, 0]])
        F = np.fft.ifft(ph[None, :] * m, axis=1).real
        for j in range(F.shape[0]):
            out[i + j] = np.interp(xs, _HX, F[j])
    return out


def mult_rows(xis, ts, a=RIDGE_A):
    return np.array([K.telegraph_multiplier(np.full(len(ts), xi), np.asarray(ts), a, 1.0) for xi in xis])


def mult_real(xi, t, a=A, v=V):
    """第二種算法：過阻尼 cosh/sinh、臨界 (1 + at)、振盪 cos/sin，全用實數。"""
    t = np.asarray(t, float)
    d = a * a - (xi * v) ** 2
    if abs(d) < 1e-14:
        return np.exp(-a * t) * (1 + a * t)
    if d > 0:
        w = math.sqrt(d)
        return np.exp(-a * t) * (np.cosh(w * t) + a / w * np.sinh(w * t))
    W = math.sqrt(-d)
    return np.exp(-a * t) * (np.cos(W * t) + a / W * np.sin(W * t))


# ---------------------------------------------------------------- 09–11 Poisson 時鐘與 Kac 公式
def poisson_rows(M=CLOCK_M, a=A, t=CLOCK_T, seed=9, kmax=9):
    """{k: [每列的碰撞時刻（排序）]}；列數 round(M·P(N(t) = k))。給定 N = k 時碰撞時刻是 k 個均勻次序統計量。"""
    rng = np.random.default_rng(seed)
    return {k: [np.sort(rng.uniform(0, t, k)) for _ in range(int(round(M * K.poisson_pmf(k, a, t))))]
            for k in range(kmax + 1)}


@functools.lru_cache(maxsize=None)
def _dice_cdf():
    y = np.linspace(-DICE_T, DICE_T, 400001)
    g = K.green(y, DICE_T)
    c = np.concatenate([[0], np.cumsum((g[1:] + g[:-1]) / 2 * np.diff(y))])
    return y, c


def dice_exact(x, lo=1.0, hi=2.0):
    """F(x, 2) = P(x + vT ∈ [lo, hi])（T 對稱）：連續部分的累積積分＋落在區間裡的原子（閉區間）。"""
    y, c = _dice_cdf()
    x = np.atleast_1d(np.asarray(x, float))
    a_, b_ = np.clip(lo - x, -DICE_T, DICE_T), np.clip(hi - x, -DICE_T, DICE_T)
    out = np.interp(b_, y, c) - np.interp(a_, y, c)
    w = K.atom_weight(1.0, DICE_T)
    for s in (DICE_T, -DICE_T):
        out += w * ((lo - x <= s) & (s <= hi - x))
    return out


def _ind(y):
    return ((y >= 1.0) & (y <= 2.0)).astype(float)


@functools.lru_cache(maxsize=None)
def dice_mc(n, seed=None):
    """同一批隨機化時間算所有 x（共用亂數）：回傳 (xs, 估計, 標準誤)。"""
    xs = np.round(np.linspace(-2.5, 4.5, 141), 10)
    T = K.randomized_time(1.0, DICE_T, n, rng=1000 + n if seed is None else seed)
    est, se = np.empty(len(xs)), np.empty(len(xs))
    for i, x in enumerate(xs):
        vals = 0.5 * (_ind(x + T) + _ind(x - T))
        est[i], se[i] = vals.mean(), vals.std() / math.sqrt(n)
    return xs, est, se


def swarm(n=2400, seed=77):
    return K.randomized_time(1.0, DICE_T, n, rng=seed)


def coin_rows(n=14, seed=11, a=A, dt=COST_DT, t=COST_T):
    """離散法：每列 t/Δt 個亂數 u_k，u_k < aΔt 就掉頭。回傳 [(方向序列 (steps,), 掉頭的位置)]。"""
    rng = np.random.default_rng(seed)
    steps = int(round(t / dt))
    out = []
    for _ in range(n):
        flip = rng.random(steps) < a * dt
        flip[0] = False
        sgn = np.cumprod(np.where(flip, -1, 1))
        out.append((sgn, np.flatnonzero(flip)))
    return out


def clock_rows(n=14, seed=12, a=A, t=COST_T):
    """Poisson 法：每列一串指數分布的等待時間，加到超過 t 為止。回傳 [(碰撞時刻, 最後一個（超過 t 的）時刻)]。"""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        s, ts = 0.0, []
        while True:
            s += rng.exponential(1 / a)
            if s >= t:
                break
            ts.append(s)
        out.append((np.array(ts), s))
    return out


def draws_per_path(n=40000, seed=5, a=A, t=COST_T):
    """Poisson 法每條路徑用掉的亂數個數（= N(t) + 1）的蒙地卡羅平均與標準誤。"""
    rng = np.random.default_rng(seed)
    N = rng.poisson(a * t, n)                                  # 第一種：直接抽 N(t)
    s = np.zeros(n); cnt = np.zeros(n); alive = np.ones(n, bool)   # 第二種：照 clock_rows 的規則逐步抽
    while alive.any():
        s[alive] += rng.exponential(1 / a, alive.sum())
        cnt[alive] += 1
        alive &= s < t
    return float((N + 1).mean()), float(cnt.mean()), float(cnt.std() / math.sqrt(n))


# ---------------------------------------------------------------- 12–16
def heat_out(t, a=A, v=V):
    return K.heat_mass_outside(v, t, v * v / (2 * a))


def msd_cross(a, v=V):
    return 1.0 / a                       # v²t² = (v²/a) t


def partial_sums(q, n=40, S=1.0):
    return np.cumsum((-q) ** np.arange(n + 1)) / S


def cobweb(q, n=60, bound=3.0):
    """s_{n+1} = 1 − q s_n（S = 1）的蛛網圖：(s₀, s₀) → (s₀, s₁) → (s₁, s₁) → …；|s| > bound 就停。"""
    s = [1.0]
    while len(s) <= n and abs(s[-1]) <= bound:
        s.append(1 - q * s[-1])
    P = [(s[0], s[0])]
    for a_, b_ in zip(s, s[1:]):
        P += [(a_, b_), (b_, b_)]
    return np.array(P), np.array(s)


DISC_R = np.linspace(0, 1.2, 1201)


@functools.lru_cache(maxsize=None)
def disc_profiles():
    return K.tele2d_radial(DISC_R, 0.5), K.wave2d_radial(DISC_R, 0.5)


def fft2_min(kind, t=0.5, s2=0.02, n=1024, L=6.0):
    """第二種算法：二維 FFT（格子 n×n、[−L, L)²）直接解，回傳 (最小值, 最小值所在的半徑)。"""
    x = (np.arange(n) - n // 2) * (2 * L / n)
    X, Y = np.meshgrid(x, x)
    phi = np.exp(-(X ** 2 + Y ** 2) / (2 * s2)) / (2 * np.pi * s2)
    k = 2 * np.pi * np.fft.fftfreq(n, 2 * L / n)
    KX, KY = np.meshgrid(k, k)
    kk = np.hypot(KX, KY)
    m = K.telegraph_multiplier(kk, t) if kind == "tele" else np.cos(kk * t)
    F = np.fft.ifft2(np.fft.fft2(np.fft.ifftshift(phi)) * m).real
    F = np.fft.fftshift(F)
    i = np.unravel_index(np.argmin(F), F.shape)
    return float(F[i]), float(np.hypot(X[i], Y[i]))


# ---------------------------------------------------------------- 畫面上的數字
@functools.lru_cache(maxsize=None)
def NUM():
    N = K.screen_numbers()
    out = {
        "keep9": {p: keep_prob(p, 10) for p in GRID_P},              # 02、03
        "lat_err": {dt: lattice_vs_pde(dt)[5] for dt in LAT_DT},     # 04
        "bf_atom": {t: math.exp(-t) for t in BF_T},                  # 06
        "hill": {2.0: N["hill_reldiff_a2"], 10.0: N["hill_reldiff_a10"], 30.0: N["hill_reldiff_a30"]},   # 07
        "pmf3": [K.poisson_pmf(k, 1.0, 3.0) for k in range(10)],     # 09
        "dice0": N["P_interval_t2"],                                 # 10
        "cost": N["mc_ratio"],                                       # 11
        "atoms": {t: K.atom_weight(1.0, t) for t in WAKE_T},         # 12、13
        "center": {t: float(K.green(np.array([0.0]), t)[0]) for t in WAKE_T},
        "heat_out": {t: heat_out(t) for t in WAKE_T},
        "mu1": N["mu1_t1"], "mu2": N["mu2_t1"],                      # 14
        "tmin": N["tele2d_min_t05"], "targ": N["tele2d_argmin_t05"], "wmin": N["wave2d_min_T05"],   # 16
    }
    xs, est, se = dice_mc(DICE_NS[-1])
    i0 = int(np.argmin(np.abs(xs)))
    out["dice_mc"] = (float(est[i0]), float(se[i0]))
    return out


def fmt3(v):
    """三位有效數字（畫面用）。"""
    return f"{v:#.3g}" if abs(v) >= 1e-3 else f"{v:.2e}"


# ---------------------------------------------------------------- 核對
def _sage():
    return json.loads(SAGE_JSON.read_text(encoding="utf-8")) if SAGE_JSON.exists() else None


def check():
    t0 = time.time()
    K.check()
    Nn = NUM()
    rng = np.random.default_rng(2026)
    # 01：所有路徑在光錐裡；p = 0.5 是公平硬幣（每步方向獨立、各半）
    W = walks(4000, 60, P_PERSIST, 1)
    n = np.arange(61)
    assert (np.abs(W) <= n).all() and (np.abs(np.diff(W)) == 1).all()
    d = np.diff(walks(4000, 60, P_FAIR, 2))
    assert abs((d[:, 1:] == d[:, :-1]).mean() - 0.5) < 0.01
    assert abs((np.diff(W)[:, 1:] == np.diff(W)[:, :-1]).mean() - 0.9) < 0.005
    # 02、03：(1 − p)^9 = 前向機率流的光錐邊 = 模擬
    for p in GRID_P:
        ks, R, L = K.forward_probs(10, p)
        assert abs(R[-1] - Nn["keep9"][p]) < 1e-14 and abs(R.sum() + L.sum() - 1) < 1e-12
        w = walks(100000, 10, p, 3)[: 50000]
        freq = (w[:, -1] == 10).mean()
        assert abs(freq - keep_prob(p, 10)) < 4 * math.sqrt(keep_prob(p, 10) * (1 - keep_prob(p, 10)) / 50000) + 1e-9, p
    assert abs(Nn["keep9"][0.1] - 0.387) < 5e-4
    for nn in SKY_N:
        ks, R, L = K.forward_probs(nn, SKY_P)
        assert abs(R[-1] - keep_prob(SKY_P, nn)) < 1e-14 and L[-1] == 0 and (R[(ks + nn) % 2 == 1] == 0).all()
    # 04：閉式乘數 = 2×2 矩陣指數（K.Fpm_multiplier 用 e^{−iξx} 的模態，所以是 −ξ）；誤差隨 Δt 一階收斂
    xi = np.linspace(-7, 7, 57)
    for t, a in ((1.0, 1.5), (0.7, 0.3), (2.0, 4.0)):
        up, um = fpm_hat(xi, t, a, 1.0)
        kp, km = K.Fpm_multiplier(-xi, t, a, 1.0)
        assert np.allclose(up, kp, atol=1e-11) and np.allclose(um, km, atol=1e-11)
    e = [Nn["lat_err"][dt] for dt in LAT_DT]
    for e1, e2 in zip(e, e[1:]):
        assert 1.6 < e1 / e2 < 2.4, e
    xl, Fp, Fm, ep, em, _ = lattice_vs_pde(0.2)
    assert np.isclose(xl[1] - xl[0], 0.2)
    # 05：F、G 滿足 (14) ∂F/∂t = v ∂G/∂x、(15) ∂G/∂t = v ∂F/∂x − 2aG（有限差分），F(x, 0) = φ、G(x, 0) = 0
    xs = np.linspace(-6, 6, 2401)
    h = 1e-4                                                    # 時間：中心差分；空間：在 FFT 格子上用有限差分（格距 0.0024）
    Fp3, Fm3 = fpm_solve(comb_phi(_CX), _CX, np.array([1.3 - h, 1.3, 1.3 + h]), COMB_A, 1.0)
    F3, G3 = (Fp3 + Fm3) / 2, (Fp3 - Fm3) / 2
    dx = _CX[1] - _CX[0]
    Fx = (np.roll(F3[1], -1) - np.roll(F3[1], 1)) / (2 * dx)
    Gx = (np.roll(G3[1], -1) - np.roll(G3[1], 1)) / (2 * dx)
    r14 = (F3[2] - F3[0]) / (2 * h) - Gx
    r15 = (G3[2] - G3[0]) / (2 * h) - (Fx - 2 * COMB_A * G3[1])
    assert np.abs(r14).max() < 5e-3 * np.abs(Gx).max() and np.abs(r15).max() < 5e-3 * np.abs(Fx).max(), (np.abs(r14).max() / np.abs(Gx).max(), np.abs(r15).max() / np.abs(Fx).max())
    Fp0, Fm0 = fpm_solve(comb_phi(_CX), _CX, 0.0, COMB_A, 1.0)
    assert np.abs((Fp0 + Fm0) / 2 - comb_phi(_CX)).max() < 1e-9 and np.abs(Fp0 - Fm0).max() < 1e-9
    F1, G1 = fg_rows(np.array([1.3]), _CX[::7])                 # fg_rows（分段、內插）= 直接算
    assert np.abs(F1[0] - F3[1][::7]).max() < 1e-9 and np.abs(G1[0] - G3[1][::7]).max() < 1e-9
    # 06：右出發的閉式密度：(i) 總質量 1；(ii) Fourier 變換 = e^{−at}[cosh ωt − iξv sinh(ωt)/ω]、e^{−at} a sinh(ωt)/ω；
    #     (iii) 對稱化 = 點源 K.green；(iv) 蒙地卡羅；(v) G_point = (F⁺−F⁻)/2
    for t, a, v in ((1.0, 1.0, 1.0), (0.8, 0.7, 1.3)):
        f = lambda y, j: float(right_start(np.array([y]), t, a, v)[j][0])
        mass = integrate.quad(lambda y: f(y, 0) + f(y, 1), -v * t, v * t, limit=200)[0] + math.exp(-a * t)
        assert abs(mass - 1) < 1e-9, mass
        for z in (0.4, 1.7, 3.1):
            ch, sh = _shc(np.array([z]), t, a, v)
            hp = np.exp(-a * t) * (ch - 1j * z * v * sh)
            hm = np.exp(-a * t) * a * sh
            cp = integrate.quad(lambda y: f(y, 0) * math.cos(z * y), -v * t, v * t, limit=200)[0] + math.exp(-a * t) * math.cos(z * v * t)
            sp_ = -integrate.quad(lambda y: f(y, 0) * math.sin(z * y), -v * t, v * t, limit=200)[0] - math.exp(-a * t) * math.sin(z * v * t)
            cm = integrate.quad(lambda y: f(y, 1) * math.cos(z * y), -v * t, v * t, limit=200)[0]
            assert abs(cp - hp[0].real) < 1e-8 and abs(sp_ - hp[0].imag) < 1e-8 and abs(cm - hm[0].real) < 1e-8
        yy = np.linspace(-0.99 * v * t, 0.99 * v * t, 41)
        sym = 0.5 * (sum(right_start(yy, t, a, v)) + sum(right_start(-yy, t, a, v)))
        assert np.allclose(sym, K.green(yy, t, a, v), atol=1e-13)
        Fp_, Fm_ = backward_F(yy, t, a, v)
        assert np.allclose(0.5 * (Fp_ - Fm_), G_point(yy, t, a, v), atol=1e-13)
    rs = _right_mc(1.0, 200000, rng)
    for lo_, hi_ in ((-0.6, -0.2), (0.1, 0.5), (0.5, 0.95)):
        yy = np.linspace(lo_, hi_, 2001)
        rp, rm = right_start(yy, 1.0)
        for j, arr in ((0, rp), (1, rm)):
            ex = np.trapz(arr, yy)
            fr = ((rs[0] >= lo_) & (rs[0] <= hi_) & (rs[1] == (1 if j == 0 else -1))).mean()
            assert abs(fr - ex) < 4 * math.sqrt(ex * (1 - ex) / len(rs[0])), (lo_, j, fr, ex)
    assert abs((rs[0] == 1.0).mean() - math.exp(-1)) < 4 * math.sqrt(math.exp(-1) * (1 - math.exp(-1)) / len(rs[0]))
    # 07：小山丘：FFT 解 = 點源卷積（第二種算法）；相對差的數字
    for a in (2.0, 10.0):
        yy = np.linspace(-3, 3, 60001)
        g = K.green(yy, 3.0, a, 1.0)
        for x0 in (0.0, 0.7, 2.9):
            conv = np.trapz(hill_phi(x0 - yy) * g, yy) + K.atom_weight(a, 3.0) * (hill_phi(x0 - 3) + hill_phi(x0 + 3))
            fft = np.interp(x0, _HX, K.solve_fourier(hill_phi(_HX), _HX, 3.0, a, 1.0))
            assert abs(conv - fft) < 1e-5, (a, x0, conv, fft)
    assert abs(Nn["hill"][2.0] - 0.0273) < 5e-5 and abs(Nn["hill"][10.0] - 0.00311) < 5e-6 and abs(Nn["hill"][30.0] - 0.000506) < 5e-7
    s0 = strip_rows(0.0, np.array([3.0]), _HX)[0]                # a = 0：d'Alembert
    assert np.abs(s0 - 0.5 * (hill_phi(_HX + 3) + hill_phi(_HX - 3))).max() < 1e-9
    # 08：乘數的三種實數公式 = K.telegraph_multiplier；只有 ξ > a/v 的列有零點（t ≤ 12）
    ts = np.linspace(0, 12, 2401)
    Mr = mult_rows(RIDGE_XI, ts)
    for i, z in enumerate(RIDGE_XI):
        assert np.allclose(Mr[i], mult_real(z, ts, RIDGE_A), atol=1e-11), z
        zero = (np.sign(Mr[i][1:]) != np.sign(Mr[i][:-1])).any()
        assert zero == (z > RIDGE_A + 1e-9), z
    assert RIDGE_A in RIDGE_XI and np.allclose(Mr[0], 1.0)            # ξ = 0：總質量守恆
    # 09：Poisson：列數加總 ≈ M；機率 = 模擬
    rows = poisson_rows()
    assert abs(sum(len(r) for r in rows.values()) - CLOCK_M) <= 3
    Nk = rng.poisson(3.0, 400000)
    for k in range(8):
        pk = Nn["pmf3"][k]
        assert abs((Nk == k).mean() - pk) < 4 * math.sqrt(pk * (1 - pk) / len(Nk))
    for k, val in zip(range(5), (0.0498, 0.149, 0.224, 0.224, 0.168)):
        assert abs(Nn["pmf3"][k] - val) < 5e-4 if k else abs(Nn["pmf3"][k] - val) < 5e-5
    # 10：精確值兩種算法（累積梯形 vs K 的 quad；跳點在 x = −1、0、3、4）；蒙地卡羅 20 萬條在 4 個標準誤內；n = 10 的估計是 0.05 的倍數
    assert abs(dice_exact(0.0)[0] - Nn["dice0"]) < 2e-6 and abs(Nn["dice0"] - 0.2506) < 5e-5
    for n_ in DICE_NS:
        xs_, est, se = dice_mc(n_)
        if n_ == DICE_NS[-1]:
            ex = dice_exact(xs_)
            jump = np.isin(np.round(xs_, 6), [-1.0, 0.0, 3.0, 4.0])
            assert (np.abs(est - ex)[~jump] < 4.5 * np.maximum(se, 1e-3)[~jump]).all()
            assert abs(est[np.argmin(np.abs(xs_))] - Nn["dice0"]) < 4 * se[np.argmin(np.abs(xs_))]
        if n_ == 10:
            assert np.allclose(est * 20, np.round(est * 20))
    # 11：離散法每條 200 個亂數，Poisson 法平均 at + 1 = 3（兩種抽法）
    m1, m2, se2 = draws_per_path()
    assert abs(m1 - 3) < 0.02 and abs(m2 - 3) < 4 * se2 and round(Nn["cost"]) == 67 and len(coin_rows(1)[0][0]) == 200
    # 12、13：原子、中心值、熱方程跑出光錐的質量
    for t in WAKE_T:
        assert abs(K.green_mass(t) - 1) < 1e-8
        assert abs(Nn["heat_out"][t] - special.erfc(math.sqrt(t / 2))) < 1e-14
        assert abs(Nn["center"][t] - 0.5 * math.exp(-t) * (special.i0(t) + special.i1(t))) < 1e-13
    assert [round(Nn["atoms"][t], 4) for t in WAKE_T] == [0.3033, 0.1839, 0.0677, 0.0249]
    assert [round(Nn["center"][t], 3) for t in (1.0, 2.0, 3.0)] == [0.337, 0.262, 0.220]
    assert round(Nn["heat_out"][1.0], 4) == 0.3173
    # 14：漸近線與交點
    for a in MSD_A:
        tt = 1e-4 / a
        assert abs(K.msd(tt, a) / tt ** 2 - 1) < 1e-3
        tt = 1e4 / a
        assert abs(K.msd(tt, a) / (tt / a) - 1) < 1e-3
        assert abs(msd_cross(a) ** 2 - msd_cross(a) / a) < 1e-12
    assert round(Nn["mu1"], 3) == 0.432 and round(Nn["mu2"], 3) == 0.568
    # 15：q < 1 收斂到 1/(1+q)，q > 1 發散；蛛網圖的頂點就是部分和；(45) = 乘數的數值 Laplace 變換（含 q > 1）
    for q in SUM_Q:
        s = partial_sums(q, 400)
        if q < 1:
            assert abs(s[-1] - 1 / (1 + q)) < 1e-3
        else:
            assert abs(s[-1]) > 100
        P, sw = cobweb(q)
        assert np.allclose(sw, partial_sums(q, len(sw) - 1)) and np.allclose(P[2::2, 0], P[2::2, 1])
        z = math.sqrt(q * 1.0 * (1.0 + 2.0))                 # S = 1、a = 1：q = ξ²/(S(S + 2a))
        num = integrate.quad(lambda tt: math.exp(-tt) * K.telegraph_multiplier(np.array([z]), tt)[0], 0, 80, limit=400)[0]
        assert abs(num - 1 / (1 + q)) < 1e-7 and abs(K.laplace_g(1.0, z) - 1 / (1 + q)) < 1e-14
    # 16：二維最小值：Hankel（K）＝二維 FFT
    tm, tr = fft2_min("tele")
    wm, wr = fft2_min("wave")
    assert abs(tm - Nn["tmin"]) < 3e-3 and abs(tr - Nn["targ"]) < 0.02 and abs(wm - Nn["wmin"]) < 1e-2, (tm, tr, wm)
    assert round(Nn["tmin"], 3) == -0.381 and round(Nn["targ"], 2) == 0.21 and round(Nn["wmin"], 2) == -1.18
    Tp, Wp = disc_profiles()
    assert abs(Tp.min() - Nn["tmin"]) < 2e-3
    # SageMath
    sg = _sage()
    if sg:
        for p in GRID_P:
            assert abs(Nn["keep9"][p] - sg["keep9"][str(p)]) < 1e-14
        assert np.allclose(Nn["pmf3"], sg["pmf3"], atol=1e-15)
        for t in WAKE_T:
            assert abs(Nn["heat_out"][t] - sg["heat_out"][str(t)]) < 1e-13
            assert abs(Nn["center"][t] - sg["center"][str(t)]) < 1e-13
            assert abs(Nn["atoms"][t] - sg["atoms"][str(t)]) < 1e-15
        for key, (rp_, rm_) in sg["right_start"].items():
            x_, t_, a_, v_ = (float(s) for s in key.split(","))
            mp, mm = right_start(np.array([x_]), t_, a_, v_)
            assert abs(mp[0] - rp_) < 1e-12 and abs(mm[0] - rm_) < 1e-12, key
            assert abs(G_point(np.array([x_]), t_, a_, v_)[0] - sg["G"][key]) < 1e-12
        assert max(abs(v) for v in sg["pde_residual"]) < 1e-10
        assert sg["laplace45"] and sg["laplace45_q15"] and sg["msd_cross"] and sg["mean_draws"] and sg["critical"]
        assert abs(sg["dice0"] - Nn["dice0"]) < 1e-9
    print(f"kac_forms：K.check、離散（光錐、(1−p)^9）、乘數閉式＝矩陣指數、格點一階收斂、F/G 滿足 (14)(15)、右出發密度"
          f"（質量、Fourier、對稱化、蒙地卡羅）、小山丘卷積、乘數三公式、Poisson、Kac 公式、亂數個數、點源、均方位移、"
          f"Laplace (45)、二維 FFT{'、SageMath（kac_forms_sage.json）' if sg else '（Sage 未對照：找不到 kac_forms_sage.json）'}"
          f"全部通過（{time.time() - t0:.1f} 秒）")
    return True


def _right_mc(t, n, rng, a=A, v=V):
    """全部往右出發的粒子模擬：回傳 (位置, 最後的方向 ±1)。"""
    pos, s = np.zeros(n), np.zeros(n)
    sgn = np.ones(n)
    alive = np.ones(n, bool)
    while alive.any():
        i = np.flatnonzero(alive)
        end = np.minimum(s[i] + rng.exponential(1 / a, len(i)), t)
        pos[i] += sgn[i] * v * (end - s[i])
        s[i] = end
        done = end >= t
        sgn[i[~done]] *= -1
        alive[i[done]] = False
    return pos, sgn


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
