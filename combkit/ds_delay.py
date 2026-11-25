# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_delay.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_delay.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 12 章 Delay Differential Equations 的數學（別名 D12）
（純 Python＋numpy／scipy，不 import manim；sympy 只在 check() 裡用；numba 用來加速，沒有 numba 時同一份程式用純 Python 跑，慢約 100 倍，長計算靠快取）。
式子、頁碼、書上錯誤的細節見 ref\\md\\ch12_formulas.md（相對於 manim\\projects\\lynch_ds）。
**場景不要在 play 或 updater 裡積分**：開頭算好存成陣列，或取 card_values；標「快取」的函式第一次較慢，之後不到 0.1 秒（.npz 在 codes\\utils\\cache\\，已建好）。
全章的主線：時滯系統的「狀態」不是一個數，而是一整段過去（DD.DelayBelt 的輸送帶）；τ 拉長，平衡點先被 Hopf 推開，再分岔、再混沌（RAxis 當時滯尺）。

取樣：solve、mol、logi_run、mg_run、pp_run、ikeda_run、enso_run、nn_run、ang_run、lk_run、mg2_run、ex2_curve 都是**固定步長**，回傳的 t 等距（thin 抽樣後也等距），可以直接給 flow_dots、grow_curve、DelayWindow、DelayBelt 共用同一個 tracker；
**不等距的只有**：maxima 回傳的 (t_k, x_k)、ramp 與 mg_diagram、mg_tau_diagram、mg2_ramp、pp_diagram 的 (參數, 峰值) 散點（給 ScatterImage）、mg2_section 的截面點（只是點集）。

積分器
    solve(model, p, taus, T, h=None, hist=None, t0=0.0, x0=None, M=100) -> (t, X)   t ∈ [−τmax, T]，RK4＋延遲處三次 Hermite（導數的跳躍落在格點上時全程四階）。
        model：LIN x' = a x + b x_τ（p = a, b）、LOGI 式 (12.6)、LOGI2 習題 12.4（μ < 0 是書上印的符號）、PP 式 (12.8)、MG 式 (12.9)（p = β, n, δ）、MG2 式 (12.10)（p = β, n, δ, κ；κ = β 書上印的分母，κ = 1 更正版）、
        ANG 式 (12.11)、LK 式 (12.13)（x = Re E, Im E, N）、IK 式 (12.14)（p = A, B, τ, φ0）、EN 式 (12.16)＋W（p = r, W）、NN 式 (12.17)、OSC 習題 12.8、PEND 習題 12.9、GROW 習題 12.10。
        taus：一個或兩個時滯（MG2、ANG、NN、LOGI2 兩個）。hist：常數、序列、或 hist(t) -> 序列（歷史函數；t = 0 的左導數會處理）。DIM[model] 是維度。
    lyapunov(model, p, taus, T, h=None, hist=None, skip=200.0, ren=None, eps=1e-7, M=100) -> λ   最大 Lyapunov 指數：兩條軌跡，距離是最近 τmax 的 L²（函數空間），每 ren 步（預設 τmax）重設
    lyap_tangent_mg(de, tau=2.0, beta=2.0, n=10.0, T=4000.0, skip=300.0, M=100, hist=0.5) -> λ   第二法：切線方程（只有 Mackey–Glass）
    mol(model, p, taus, hist, T, N=48, h=0.005, every=4) -> (t, X)   第二法：方法線（Chebyshev 擬譜把函數空間變成 N+1 維 ODE，RK4）；歷史要平滑；穩定要 h·0.18 N²/τ < 2.8
    char_roots(J0, Js, taus, N=64) -> 根（實部遞減）   δ' = J0 δ + Σ J_j δ(t−τ_j) 的特徵根（Chebyshev，無窮小生成元的離散）；只有前幾個可信
    refine_root(J0, Js, taus, lam) -> λ   Newton 精修（第二法）
    ramp(model, p, taus, which, vals, per=300.0, skip=200.0, h=0.02, hist=0.5, comp=0, tau_max=None, kick=1e-6) -> (par, xmax)   慢慢掃參數；which 整數 = p 的第幾個、100 + j = 第 j 個時滯
    maxima(t, x, tmin=None) -> (t_k, x_k)、period(t, x, tmin=None) -> (T, 相對差異)、distinct(v, dec=2)、thin(t, X, dt)、delayed(t, x, tau) -> (N,2) 的 (x(t), x(t−τ))、
    spectrum(t, x, fmax=None) -> (f, S)（f 是每單位時間的週數，ω = 2πf；S 最大值 1）、spectral_peaks(f, S, k=8) -> (f, S)

步進法（例 12.1、12.2、習題 12.1–12.3）
    steps_polys(kmax=10) -> P   P[k] 是 [k−1, k] 上的精確多項式（Fraction，常數項在前）；steps_x(t) 精確解；poly_eval(c, x)；BOOK_POLYS 書上印的 [2,3] … [9,10]
    ex2_curve(name, T=10.0, h=0.01) -> (t, x)   name = "e"、"t2"、"t"、"sin"、"one"；t 從 −1 開始
    exer1_exact(t)、exer2_exact(t)   習題 12.1、12.2 的式子（[−1, 2]）
    linear_run(tau, T=20.0, h=None) -> (t, x)   x' = −x(t−τ)，歷史 1
    lambert_roots(mu, tau=1.0, K=5) -> λ_k = W_k(−μτ)/τ（實部遞減）；root_frames(mus, K=4) -> (len(mus), K) 複數：上半平面的前 K 個根（給 EigenPlane.pair）

例 12.3、習題 12.3、12.4、12.10
    logi_run(mu, T=100.0, h=0.01, hist=0.1) -> (t, x)；hopf_amp(mu)   文獻的振幅 A² ≈ 40(μ−π/2)/(3π−2)（數值核對）
    logi2_mu_c(t1, t2)   習題 12.4 更正符號後的臨界 μ；growth_star(sw, sc, alpha, n) -> (s, k*, τ_Hopf)

例 12.4
    PP_P、PP_EQ、PP_J；pp_hopf() -> (τ_H, ω)；pp_run(tau, T=2000.0, tail=None, dt=0.05) -> (t, X)（兩欄 x, y；歷史 x = y = τ，圖 12.4）；pp_maxima(tau)（快取）；pp_lam(tau)（快取）；pp_diagram() -> dict(tau, y)（y 的峰，快取）

Mackey–Glass
    mg_B(de, beta=2, n=10) -> (x*, B)   B = δ(nδ/β + 1 − n)；mg_hopf_tau(de) -> (τ_H, ω)；mg_hopf_delta(tau=2) -> (低, 高)
    mg_run(de, T=3000.0, tail=None, h=0.01, hist=0.5, tau=2.0, beta=2.0, n=10.0, dt=0.02) -> (t, x)
    mg_diagram() -> dict(up_d, up_x, down_d, down_x)（圖 12.7 的峰值版，快取）；mg_tau_diagram() -> dict(tau, x)（δ = 1，τ 掃描，快取）；mg_lam(de) -> (兩條軌跡, 切線)（快取）；mg_tau_max(tau)（快取）

兩個時滯
    mg2_star(kappa=1.0) -> (x*, B1, B2)；mg2_run(kappa=1.0, T=3000.0, tail=None, h=0.01, hist=0.5, t2=6.2, dt=0.02) -> (t, x)；mg2_ramp() -> dict(up_t, up_x, down_t, down_x)（習題 12.5，快取）；mg2_section() -> (N,2)
    ang_run(t1, t2, T=3000.0, h=0.01, n=2.0, fix=True, hist=(1,1,1), dt=1.0) -> (t, X)   N, P, E；fix=False 是書上印的第三式（發散）；ang_p(n, fix)

光學
    lk_run(T=10000.0, h=0.05, tail=500.0, dt=0.5, nu=0.0, seed=7) -> (t, |E|)；lk_lam()（快取）
    ikeda_f(phi)、ikeda_fixed() -> [(φ*, K), …]、ikeda_hopf(K, tau=0.8, k=0) -> (τ_C, ω)、ikeda_run(tc, T=500.0, h=None, hist=1.0, tau=0.8, dt=0.1) -> (t, φ)、ikeda_map_cycle() -> dict(orbit, lam, closes)、ikeda_lam()
    bistab_y(x, th, de, C)、bistab_folds(th, de, C) -> [(x, y), …]、bistab_roots(x0, th, de, C, t0)、bistab_tau_c(x0, th, de, C)

ENSO、神經網路、習題 12.8、12.9
    enso_hopf(r=0.7) -> (τ_H, ω, T*)；enso_run(tw, T=500.0, hist=0.1, W=0.0, dt=0.02) -> (t, T)；enso_threshold(c)；enso_branch() -> dict(tau, amp, per, fold, cs, th)（快取）；enso_wc() -> dict(Wc)（快取）
    NN_CASES；nn_run(case, hist=(0.5,0.5), T=60.0, tau=1.0, h=0.01, dt=0.02) -> (t, X)；nn_roots(case) -> (A 的特徵值, 特徵根)；nn_equilibria("d") -> (x, y)；nn_hopf_scale(alpha)
    OSC_P；osc_growth(tau, T=3.0, h=1e-5)；pend_root(c1, c2, tau)

card_values(*parts)：場景卡上的數字，part ＝ steps、ex2、logi、exer、pp、mg、mg2、ang、lk、ikeda、bistab、enso、nn（key 全表在 ref\\md\\ch12_formulas.md §8）。
check()：`python utils/ds_delay.py` 印出「ds_delay 全部驗證通過」（快取都在時約 20 秒；第一次要編譯 numba、建快取，約多 3 分鐘）。
"""
import cmath
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, fsolve

if __name__ == "__main__":              # numba 的快取記著模組名（utils.ds_delay、combkit.ds_delay），直接執行時也要找得到
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

try:
    from numba import njit
    HAVE_NUMBA = True
except Exception:  # noqa: BLE001
    HAVE_NUMBA = False

    def njit(*a, **k):
        if a and callable(a[0]):
            return a[0]
        return lambda f: f

CACHE = Path(__file__).resolve().parent / "cache"
_MEMO = {}

# 模型代號
LIN, LOGI, PP, MG, MG2, ANG, LK, IK, EN, NN, OSC, PEND, GROW, LOGI2 = range(14)
DIM = {LIN: 1, LOGI: 1, PP: 2, MG: 1, MG2: 1, ANG: 3, LK: 3, IK: 1, EN: 1, NN: 2, OSC: 2, PEND: 4, GROW: 1, LOGI2: 1}


def _memo(key, build):
    if key not in _MEMO:
        _MEMO[key] = build()
    return _MEMO[key]


def _cached(name, version, build):
    """長計算的 .npz 快取：version 改了就重算。"""
    def load():
        path = CACHE / f"{name}.npz"
        if path.exists():
            d = np.load(path)
            if int(d["version"]) == version:
                return {k: d[k] for k in d.files if k != "version"}
        out = build()
        CACHE.mkdir(exist_ok=True)
        np.savez_compressed(path, version=version, **out)
        return out
    return _memo(name, load)


# ---------------------------------------------------------------- 右邊
@njit(cache=True)
def _rhs(model, t, x, d, p, f):
    """x：現在；d[j, i]：第 j 個時滯的第 i 分量；p：參數；寫進 f。"""
    if model == 0:                  # LIN  x' = a x + b x_τ
        f[0] = p[0] * x[0] + p[1] * d[0, 0]
    elif model == 1:                # LOGI x' = μ x (1 − x_τ)
        f[0] = p[0] * x[0] * (1.0 - d[0, 0])
    elif model == 2:                # PP   式 (12.8)
        f[0] = x[0] * (p[0] - p[2] * d[0, 0] - p[3] * d[0, 1])
        f[1] = x[1] * (-p[1] + p[4] * d[0, 0] - p[5] * d[0, 1])
    elif model == 3:                # MG   式 (12.9)
        f[0] = p[0] * d[0, 0] / (1.0 + d[0, 0] ** p[1]) - p[2] * x[0]
    elif model == 4:                # MG2  式 (12.10)；p[3] = 分母第二項的係數（書上 = β）
        s = d[0, 0] + d[1, 0]
        q = d[0, 0] + p[3] * d[1, 0]
        f[0] = p[0] * s / (1.0 + q ** p[1]) - p[2] * x[0]
    elif model == 5:                # ANG  式 (12.11)；p = α,a2,a3,b1,b3,c1,c2,δ,n,flag,m0,m1,mw
        al, a2, a3, b1, b3, c1, c2, de, n, flag = p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9]
        m = p[10] + p[11] * math.cos(t * p[12])
        N, P, E = x[0], x[1], x[2]
        Ed = d[0, 2]
        Pd = d[1, 1]
        En = Ed ** n
        f1 = b1 * En / (c1 + En)
        f2 = a2 * c2 / (c2 + E)
        f3 = b3 * (Pd * Pd - m * m) / (m * m * b3 / a3 + Pd * Pd)
        f[0] = al * N * (1.0 - N / (1.0 + f1))
        f[1] = f2 * N - de * P
        if flag == 0.0:
            f[2] = f3 - al * (1.0 - N * E / (1.0 + f1))
        else:
            f[2] = f3 - al * E * (1.0 - N / (1.0 + f1))
    elif model == 6:                # LK   式 (12.13)；x = Re E, Im E, N
        al, ka, P, T = p[0], p[1], p[2], p[3]
        f[0] = 0.5 * x[2] * (x[0] - al * x[1]) + ka * d[0, 0]
        f[1] = 0.5 * x[2] * (al * x[0] + x[1]) + ka * d[0, 1]
        f[2] = (P - x[2] - (1.0 + x[2]) * (x[0] * x[0] + x[1] * x[1])) / T
    elif model == 7:                # IK   式 (12.14)
        f[0] = (-x[0] + p[0] * p[0] * (1.0 + 2.0 * p[1] * math.cos(d[0, 0] - p[3]))) / p[2]
    elif model == 8:                # EN   式 (12.16) + W
        f[0] = x[0] - x[0] ** 3 - p[0] * d[0, 0] + p[1]
    elif model == 9:                # NN   式 (12.17)
        tx = math.tanh(d[0, 0])
        ty = math.tanh(d[1, 1])
        f[0] = -x[0] + p[0] * tx + p[1] * ty
        f[1] = -x[1] + p[2] * tx + p[3] * ty
    elif model == 10:               # OSC  習題 12.8
        v = x[1]
        vd = d[0, 1]
        f[0] = v
        f[1] = -p[0] * v ** 3 + p[1] * v - p[2] * x[0] + p[3] * math.cos(p[4] * t) + p[5] * vd + p[6] * vd ** 3
    elif model == 11:               # PEND 習題 12.9；x = θ, θ', δ, δ'
        F = p[0] * d[0, 0] + p[1] * d[0, 1]
        f[0] = x[1]
        f[1] = math.sin(x[0]) - F * math.cos(x[0])
        f[2] = x[3]
        f[3] = 2.0 / 3.0 * p[2] * F
    elif model == 12:               # GROW 習題 12.10
        k = max(d[0, 0], 0.0)
        f[0] = p[0] * k ** p[1] - p[2] * k
    elif model == 13:               # LOGI2 習題 12.4  x' = μ x (1 − x_{τ1} − x_{τ2})（μ < 0 是書上印的符號）
        f[0] = p[0] * x[0] * (1.0 - d[0, 0] - d[1, 0])


@njit(cache=True)
def _delayed(X, F, nh, F0L, pos, h, dim, j, d):
    """第 pos 格（可為小數）的值，三次 Hermite；F0L 是 t = 0 的左導數（歷史函數的斜率）。"""
    i = int(math.floor(pos))
    s = pos - i
    if s < 1e-12:
        for k in range(dim):
            d[j, k] = X[i, k]
        return
    s2 = s * s
    s3 = s2 * s
    h00 = 2 * s3 - 3 * s2 + 1
    h10 = s3 - 2 * s2 + s
    h01 = -2 * s3 + 3 * s2
    h11 = s3 - s2
    for k in range(dim):
        fr = F0L[k] if i + 1 == nh else F[i + 1, k]
        d[j, k] = h00 * X[i, k] + h10 * h * F[i, k] + h01 * X[i + 1, k] + h11 * h * fr


@njit(cache=True)
def _step(model, p, m, X, F, nh, F0L, h, n, dim, t0):
    """從格 n 走到 n+1（RK4）。t = t0 + (n − nh) h。"""
    nd = m.shape[0]
    d = np.empty((nd, dim))
    x = X[n].copy()
    k1 = np.empty(dim)
    k2 = np.empty(dim)
    k3 = np.empty(dim)
    k4 = np.empty(dim)
    t = t0 + (n - nh) * h
    for j in range(nd):
        _delayed(X, F, nh, F0L, n - m[j], h, dim, j, d)
    _rhs(model, t, x, d, p, k1)
    F[n] = k1
    for j in range(nd):
        _delayed(X, F, nh, F0L, n + 0.5 - m[j], h, dim, j, d)
    y = x + 0.5 * h * k1
    _rhs(model, t + 0.5 * h, y, d, p, k2)
    y = x + 0.5 * h * k2
    _rhs(model, t + 0.5 * h, y, d, p, k3)
    for j in range(nd):
        _delayed(X, F, nh, F0L, n + 1.0 - m[j], h, dim, j, d)
    y = x + h * k3
    _rhs(model, t + h, y, d, p, k4)
    X[n + 1] = x + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


@njit(cache=True)
def _run(model, p, m, X, F, nh, F0L, h, n0, n1, t0):
    dim = X.shape[1]
    for n in range(n0, n1):
        _step(model, p, m, X, F, nh, F0L, h, n, dim, t0)
    # 最後一格的導數
    nd = m.shape[0]
    d = np.empty((nd, dim))
    k = np.empty(dim)
    for j in range(nd):
        _delayed(X, F, nh, F0L, n1 - m[j], h, dim, j, d)
    _rhs(model, t0 + (n1 - nh) * h, X[n1].copy(), d, p, k)
    F[n1] = k


@njit(cache=True)
def _run_noise(model, p, m, X, F, nh, F0L, h, n0, n1, nu, n00, seed):
    """Lang–Kobayashi 專用：Euler–Maruyama 加在 E 上（Program 12d 的噪音）。"""
    np.random.seed(seed)
    dim = X.shape[1]
    sq = math.sqrt(h)
    for n in range(n0, n1):
        _step(model, p, m, X, F, nh, F0L, h, n, dim, 0.0)
        s = math.sqrt(max(0.5 * nu * (X[n, 2] + n00), 0.0)) * sq
        X[n + 1, 0] += s * np.random.normal()
        X[n + 1, 1] += s * np.random.normal()
    F[n1] = F[n1 - 1]


@njit(cache=True)
def _lyap(model, p, m, X, Y, FX, FY, nh, F0L, h, n0, n1, nren, eps, nskip):
    """兩條軌跡法：函數空間的距離（最近 nh 格的 L2），每 nren 步重設。回傳 λ。"""
    dim = X.shape[1]
    s = 0.0
    cnt = 0.0
    for n in range(n0, n1):
        _step(model, p, m, X, FX, nh, F0L, h, n, dim, 0.0)
        _step(model, p, m, Y, FY, nh, F0L, h, n, dim, 0.0)
        if (n + 1 - n0) % nren == 0:
            a = n + 2 - nh
            dd = 0.0
            for i in range(a, n + 2):
                for k in range(dim):
                    dd += (Y[i, k] - X[i, k]) ** 2
            dd = math.sqrt(dd / nh)
            if dd == 0.0:
                continue
            fac = eps / dd
            if n + 1 - n0 > nskip:
                s += math.log(dd / eps)
                cnt += nren * h
            for i in range(a, n + 2):
                for k in range(dim):
                    Y[i, k] = X[i, k] + fac * (Y[i, k] - X[i, k])
                    FY[i, k] = FX[i, k] + fac * (FY[i, k] - FX[i, k])
    return s / cnt


def solve(model, p, taus, T, h=None, hist=None, t0=0.0, x0=None, M=100):
    """解 DDE，t ∈ [−τmax, T]。hist：常數（數或序列）或函數 hist(t) -> 序列。回傳 (t, X)，t 等距。

    h 預設 τmin/M；τ/h 是整數時導數的跳躍點落在格點上，全程四階。"""
    return _solve(model, p, taus, T, h, hist, t0, x0, M)[:2]


def _hist_arrays(model, taus, h, hist):
    dim = DIM[model]
    taus = np.atleast_1d(np.asarray(taus, float))
    nh = int(math.ceil(taus.max() / h - 1e-9))
    if nh < 1:
        nh = 1
    tt = -h * np.arange(nh, -1, -1)
    if hist is None:
        hist = 0.5
    if callable(hist):
        val = np.array([np.atleast_1d(hist(float(s))) for s in tt], float).reshape(nh + 1, -1)
        e = 1e-5 * h
        der = np.array([(np.atleast_1d(hist(float(s) + e)) - np.atleast_1d(hist(float(s) - e))) / (2 * e) for s in tt[:-1]]).reshape(nh, -1)
        s = float(tt[-1])
        F0L = (np.atleast_1d(hist(s)) - np.atleast_1d(hist(s - 2 * e))) / (2 * e)
    else:
        v = np.atleast_1d(np.asarray(hist, float))
        if v.size == 1:
            v = np.full(dim, float(v[0]))
        val = np.tile(v, (nh + 1, 1))
        der = np.zeros((nh, dim))
        F0L = np.zeros(dim)
    return nh, val, der, np.asarray(F0L, float).ravel()


def _solve(model, p, taus, T, h, hist, t0, x0, M):
    taus = np.atleast_1d(np.asarray(taus, float))
    p = np.asarray(p, float)
    if h is None:
        h = float(taus.min()) / M
    nh, val, der, F0L = _hist_arrays(model, taus, h, hist)
    ns = int(round(T / h))
    dim = DIM[model]
    X = np.zeros((nh + ns + 1, dim))
    F = np.zeros((nh + ns + 1, dim))
    X[: nh + 1] = val
    if x0 is not None:
        X[nh] = np.atleast_1d(np.asarray(x0, float))
    F[: nh] = der
    m = taus / h
    _run(model, p, m, X, F, nh, F0L, h, nh, nh + ns, t0)
    t = t0 + h * (np.arange(nh + ns + 1) - nh)
    return t, X, F


def lyapunov(model, p, taus, T, h=None, hist=None, skip=200.0, ren=None, eps=1e-7, M=100, seed=1):
    """最大 Lyapunov 指數（兩條軌跡，函數空間）。先跑 skip 當暖身。"""
    taus = np.atleast_1d(np.asarray(taus, float))
    p = np.asarray(p, float)
    if h is None:
        h = float(taus.min()) / M
    t, X0, F0 = _solve(model, p, taus, skip, h, hist, 0.0, None, M)
    nh = int(math.ceil(taus.max() / h - 1e-9))
    ns = int(round(T / h))
    dim = DIM[model]
    X = np.zeros((nh + ns + 1, dim))
    F = np.zeros_like(X)
    X[: nh + 1] = X0[-nh - 1:]
    F[: nh + 1] = F0[-nh - 1:]
    Y = X.copy()
    FY = F.copy()
    rng = np.random.default_rng(seed)
    dv = rng.normal(size=(nh + 1, dim))
    # 平滑的擾動（幾個 Fourier 模）
    s = np.linspace(0, 1, nh + 1)[:, None]
    dv = np.sin(2 * np.pi * s) + 0.5 * np.cos(4 * np.pi * s + 1.0)
    dv = dv * (1 + 0.1 * rng.normal(size=(1, dim)))
    dn = math.sqrt(float((dv * dv).sum()) / nh)
    Y[: nh + 1] = X[: nh + 1] + eps * dv / dn
    if ren is None:
        ren = max(1, int(round(float(taus.max()) / h)))
    m = taus / h
    return float(_lyap(model, p, m, X, Y, F, FY, nh, np.asarray(F[nh]), h, nh, nh + ns, ren, eps, 10 * ren))


def maxima(t, x, tmin=None):
    """局部極大值 (t_k, x_k)：拋物線內插。t 等距。"""
    x = np.asarray(x, float)
    i = np.where((x[1:-1] > x[:-2]) & (x[1:-1] >= x[2:]))[0] + 1
    if tmin is not None:
        i = i[t[i] >= tmin]
    a = x[i - 1]
    b = x[i]
    c = x[i + 1]
    den = a - 2 * b + c
    de = np.where(np.abs(den) > 1e-14, 0.5 * (a - c) / np.where(den == 0, 1, den), 0.0)
    h = t[1] - t[0]
    return t[i] + de * h, b - 0.25 * (a - c) * de


def period(t, x, tmin=None):
    """週期：上穿平均值（線性內插）之間隔的中位數；回傳 (T, 相對差異)。"""
    t = np.asarray(t)
    x = np.asarray(x)
    if tmin is not None:
        k = t >= tmin
        t, x = t[k], x[k]
    c = 0.5 * (x.max() + x.min())
    i = np.where((x[:-1] < c) & (x[1:] >= c))[0]
    if len(i) < 3:
        return float("nan"), float("nan")
    tc = t[i] + (c - x[i]) / (x[i + 1] - x[i]) * (t[1] - t[0])
    dt = np.diff(tc)
    T = float(np.median(dt))
    return T, float((dt.max() - dt.min()) / T)


def char_roots(J0, Js, taus, N=64):
    """線性 DDE δ' = J0 δ + Σ J_j δ(t − τ_j) 的特徵根：Chebyshev 擬譜（無窮小生成元）。回傳依實部遞減的根。

    Chebyshev 節點在 [−τmax, 0]；第一列（θ = 0）放方程，其他列是微分矩陣。只有實部大的前幾個根可信。"""
    J0 = np.atleast_2d(np.asarray(J0, float))
    Js = [np.atleast_2d(np.asarray(j, float)) for j in Js]
    taus = np.atleast_1d(np.asarray(taus, float))
    dim = J0.shape[0]
    tm = float(taus.max())
    k = np.arange(N + 1)
    xc = np.cos(np.pi * k / N)        # 1 … −1
    th = (xc - 1.0) * tm / 2.0        # 0 … −τ
    c = np.ones(N + 1)
    c[0] = c[-1] = 2.0
    c = c * (-1.0) ** k
    Xd = np.tile(xc, (N + 1, 1)).T
    dX = Xd - Xd.T + np.eye(N + 1)
    D = np.outer(c, 1.0 / c) / dX
    D = D - np.diag(D.sum(axis=1))
    D = D * 2.0 / tm
    w = (-1.0) ** k * 0.5
    w = np.ones(N + 1) * (-1.0) ** k
    w[0] *= 0.5
    w[-1] *= 0.5

    def lag(s):                       # 重心公式
        dx = s - th
        j = np.argmin(np.abs(dx))
        if abs(dx[j]) < 1e-13:
            e = np.zeros(N + 1)
            e[j] = 1.0
            return e
        q = w / dx
        return q / q.sum()

    n = dim * (N + 1)
    A = np.kron(D, np.eye(dim))
    row = np.zeros((dim, n))
    row[:, :dim] = J0
    for J, tt in zip(Js, taus):
        row += np.kron(lag(-float(tt))[None, :], J)
    A[:dim, :] = row
    r = np.linalg.eigvals(A)
    return r[np.argsort(-r.real)]


def refine_root(J0, Js, taus, lam, it=30):
    """Newton：det(λI − J0 − Σ J_j e^{−λτ_j}) = 0（第二法，數值微分）。"""
    J0 = np.atleast_2d(np.asarray(J0, float))
    Js = [np.atleast_2d(np.asarray(j, float)) for j in Js]
    taus = np.atleast_1d(np.asarray(taus, float))
    dim = J0.shape[0]

    def g(z):
        M = z * np.eye(dim, dtype=complex) - J0
        for J, tt in zip(Js, taus):
            M = M - J * np.exp(-z * tt)
        return np.linalg.det(M)
    z = complex(lam)
    for _ in range(it):
        e = 1e-7
        dz = (g(z + e) - g(z - e)) / (2 * e)
        if dz == 0:
            break
        st = g(z) / dz
        z -= st
        if abs(st) < 1e-13:
            break
    return z


# ---------------------------------------------------------------- 第二法：方法線（Chebyshev 擬譜 + RK4）
def _cheb(N, tm):
    k = np.arange(N + 1)
    xc = np.cos(np.pi * k / N)
    th = (xc - 1.0) * tm / 2.0
    c = np.ones(N + 1)
    c[0] = c[-1] = 2.0
    c = c * (-1.0) ** k
    Xd = np.tile(xc, (N + 1, 1)).T
    dX = Xd - Xd.T + np.eye(N + 1)
    D = np.outer(c, 1.0 / c) / dX
    D = D - np.diag(D.sum(axis=1))
    w = np.ones(N + 1) * (-1.0) ** k
    w[0] *= 0.5
    w[-1] *= 0.5
    return th, D * 2.0 / tm, w


def _lag_row(th, w, s):
    dx = s - th
    j = int(np.argmin(np.abs(dx)))
    if abs(dx[j]) < 1e-13:
        e = np.zeros(len(th))
        e[j] = 1.0
        return e
    q = w / dx
    return q / q.sum()


@njit(cache=True)
def _mol_rhs(model, p, D, L, U, t, out):
    n, dim = U.shape
    nd = L.shape[0]
    d = np.zeros((nd, dim))
    for j in range(nd):
        for i in range(n):
            for k in range(dim):
                d[j, k] += L[j, i] * U[i, k]
    f = np.empty(dim)
    _rhs(model, t, U[0].copy(), d, p, f)
    out[0] = f
    for i in range(1, n):
        for k in range(dim):
            s = 0.0
            for q in range(n):
                s += D[i, q] * U[q, k]
            out[i, k] = s


@njit(cache=True)
def _mol(model, p, D, L, U, h, ns, every):
    n, dim = U.shape
    out = np.empty((ns // every + 1, dim))
    k1 = np.empty_like(U)
    k2 = np.empty_like(U)
    k3 = np.empty_like(U)
    k4 = np.empty_like(U)
    out[0] = U[0]
    for s in range(ns):
        t = s * h
        _mol_rhs(model, p, D, L, U, t, k1)
        _mol_rhs(model, p, D, L, U + 0.5 * h * k1, t + 0.5 * h, k2)
        _mol_rhs(model, p, D, L, U + 0.5 * h * k2, t + 0.5 * h, k3)
        _mol_rhs(model, p, D, L, U + h * k3, t + h, k4)
        U = U + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if (s + 1) % every == 0:
            out[(s + 1) // every] = U[0]
    return out


def mol(model, p, taus, hist, T, N=48, h=0.005, every=4):
    """第二法：方法線。把 [−τmax, 0] 上的函數放在 Chebyshev 節點上（無窮維 → N+1 維 ODE），RK4。

    hist(θ) 或序列的陣列在節點上的值；回傳 (t, X)（x(t)，等距，步長 h·every）。歷史函數最好平滑（Chebyshev 接不住折角）。"""
    taus = np.atleast_1d(np.asarray(taus, float))
    th, Dm, w = _cheb(N, float(taus.max()))
    L = np.array([_lag_row(th, w, -float(s)) for s in taus])
    U = np.array([np.atleast_1d(hist(float(s))) for s in th], float).reshape(N + 1, -1)
    ns = int(round(T / h))
    out = _mol(model, np.asarray(p, float), Dm, L, U, h, ns, every)
    return h * every * np.arange(out.shape[0]), out


# ---------------------------------------------------------------- 第二種 Lyapunov：切線方程（Mackey–Glass）
@njit(cache=True)
def _tangent_loop(g, de, tau, M, i0, ns):
    """g：參考解上的 g(x)，步長 h/2；v 的步長 h = τ/M；每 M 步重設。"""
    h = tau / M
    v = np.zeros(M + ns + 1)
    w = np.zeros(M + ns + 1)
    for i in range(M + 1):
        s = i / M
        v[i] = math.sin(2.0 * math.pi * s) + 0.5 * math.cos(4.0 * math.pi * s + 1.0)
    log_sum = 0.0
    cnt = 0.0
    for i in range(M, M + ns):
        j = i0 + 2 * (i - M)
        vd0 = v[i - M]
        vd1 = v[i - M + 1]
        vdm = 0.5 * (vd0 + vd1) + h / 8.0 * (w[i - M] - w[i - M + 1])
        k1 = -de * v[i] + g[j] * vd0
        w[i] = k1
        k2 = -de * (v[i] + 0.5 * h * k1) + g[j + 1] * vdm
        k3 = -de * (v[i] + 0.5 * h * k2) + g[j + 1] * vdm
        k4 = -de * (v[i] + h * k3) + g[j + 2] * vd1
        v[i + 1] = v[i] + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if (i + 1 - M) % M == 0:
            a = i + 2 - M
            nn = 0.0
            for q in range(a, i + 2):
                nn += v[q] * v[q]
            nn = math.sqrt(nn / M)
            if i > 10 * M:
                log_sum += math.log(nn)
                cnt += tau
            for q in range(a, i + 2):
                v[q] /= nn
                w[q] /= nn
    return log_sum / cnt


def lyap_tangent_mg(de, tau=2.0, beta=2.0, n=10.0, T=4000.0, skip=300.0, M=100, hist=0.5):
    """Mackey–Glass 的最大 Lyapunov 指數：沿參考解積分切線方程 v' = −δ v + g(x_τ) v_τ（第二法，和 lyapunov 的兩條軌跡比）。"""
    hh = tau / (2 * M)
    t, X = solve(MG, [beta, n, de], [tau], skip + T + 2 * tau, h=hh, hist=hist)
    x = X[:, 0]
    g = beta * (1.0 + (1.0 - n) * x ** n) / (1.0 + x ** n) ** 2
    return float(_tangent_loop(g, de, tau, M, int(round(skip / hh)), int(round(T / (2 * hh)))))


# ---------------------------------------------------------------- 慢慢掃參數（分岔圖）
@njit(cache=True)
def _ramp(model, p, m, X, F, nh, F0L, h, n_per, n_skip, which, vals, comp, outp, outv, kick):
    dim = X.shape[1]
    n = nh
    c = 0
    cap = outp.shape[0]
    for v in vals:
        if which >= 100:
            m[which - 100] = v / h
        else:
            p[which] = v
        X[n, comp] += kick                 # 剛好落在平衡點上（x = 1 精確）時捨入誤差長不出來
        for s in range(n_per):
            _step(model, p, m, X, F, nh, F0L, h, n, dim, 0.0)
            n += 1
            if s >= n_skip and n >= nh + 2:
                a, b, d = X[n - 2, comp], X[n - 1, comp], X[n, comp]
                if b > a and b >= d and c < cap:
                    den = a - 2.0 * b + d
                    de = 0.5 * (a - d) / den if den != 0.0 else 0.0
                    outp[c] = v
                    outv[c] = b - 0.25 * (a - d) * de
                    c += 1
    return c


def ramp(model, p, taus, which, vals, per=300.0, skip=200.0, h=0.02, hist=0.5, comp=0, tau_max=None, cap=2000000, kick=1e-6):
    """慢慢掃參數：vals 依序、每個值跑 per 時間（接著上一段），略過前 skip，記錄 x_comp 的局部極大值。

    which：整數 = p 的第幾個；100 + j = 第 j 個時滯。回傳 (par, xmax)：這是不等距的散點，不是時間序列。"""
    p = np.array(p, float)
    taus = np.atleast_1d(np.asarray(taus, float)).copy()
    tm = float(tau_max if tau_max is not None else taus.max())
    nh, val, der, F0L = _hist_arrays(model, [tm], h, hist)
    n_per = int(round(per / h))
    N = nh + n_per * len(vals) + 2
    dim = DIM[model]
    X = np.zeros((N, dim))
    F = np.zeros((N, dim))
    X[: nh + 1] = val
    F[: nh] = der
    outp = np.empty(cap)
    outv = np.empty(cap)
    c = _ramp(model, p, taus / h, X, F, nh, F0L, h, n_per, int(round(skip / h)), which, np.asarray(vals, float), comp, outp, outv, kick)
    return outp[:c].copy(), outv[:c].copy()


# ---------------------------------------------------------------- 工具
def thin(t, X, dt):
    """固定步長抽樣（結果仍然等距）。"""
    k = max(1, int(round(dt / (t[1] - t[0]))))
    return t[::k], X[::k]


def delayed(t, x, tau):
    """(x(t), x(t − τ)) 點列（畫延遲座標相圖；t 等距、起點 t[0] 之後 τ 才有值）。"""
    k = int(round(tau / (t[1] - t[0])))
    return np.column_stack([x[k:], x[:-k]])


def spectrum(t, x, fmax=None):
    """功率譜：(f, S)，f 是每單位時間的週數（ω = 2πf），Hann 窗，S 的最大值正規化成 1。t 要等距。"""
    y = np.asarray(x, float) - np.mean(x)
    S = np.abs(np.fft.rfft(y * np.hanning(len(y)))) ** 2
    f = np.fft.rfftfreq(len(y), t[1] - t[0])
    S = S / S.max()
    if fmax is not None:
        k = f <= fmax
        f, S = f[k], S[k]
    return f, S


def spectral_peaks(f, S, k=8):
    i = np.where((S[1:-1] > S[:-2]) & (S[1:-1] > S[2:]))[0] + 1
    o = i[np.argsort(S[i])[-k:]][::-1]
    return f[o], S[o]


def distinct(v, dec=2):
    return np.unique(np.round(v, dec))


# ---------------------------------------------------------------- 例 12.1、12.2、習題 12.1–12.3：步進法
def _poly_shift(c):
    out = [Fraction(0)] * len(c)
    for i, a in enumerate(c):
        for k in range(i + 1):
            out[k] += a * math.comb(i, k) * (-1) ** (i - k)
    return out


def _poly_int(c):
    return [Fraction(0)] + [a / Fraction(i + 1) for i, a in enumerate(c)]


def poly_eval(c, x):
    s = Fraction(0) if isinstance(x, Fraction) else 0.0
    for a in reversed(c):
        s = s * x + (a if isinstance(x, Fraction) else float(a))
    return s


def steps_polys(kmax=10):
    """例 12.1 的 x(t)（x(t) = 1 on [−1,0]）的精確多項式：P[k] 是 [k−1, k] 上的係數（Fraction，常數項在前）；P[0] = [1]。"""
    def build():
        P = [[Fraction(1)]]
        for i in range(1, kmax + 1):
            p = P[-1]
            q = _poly_int([-a for a in _poly_shift(p)])
            a = Fraction(i - 1)
            q[0] = poly_eval(p, a) - poly_eval(q, a)
            P.append(q)
        return P
    return _memo(("steps", kmax), build)


def steps_x(t):
    """例 12.1 的精確解（可向量化）。"""
    P = steps_polys(12)

    def one(s):
        k = int(min(max(math.ceil(s), 0), 12))
        return float(poly_eval(P[k], float(s)))
    return np.vectorize(one)(t)


BOOK_POLYS = {            # p. 299–300 印的（[k, k+1] 上）：常數項在前
    2: "17/6 -4 3/2 -1/6", 3: "149/24 -17/2 15/4 -2/3 1/24", 4: "1769/120 -115/6 109/12 -2 5/24 -1/120",
    5: "26239/720 -1085/24 1061/48 -197/36 35/48 -1/20 1/720",
    6: "463609/5040 -13201/120 13081/240 -521/36 107/48 -1/5 7/720 -1/5040",
    7: "3157891/13440 -39371/144 39227/288 -27227/720 3685/576 -487/720 7/160 -1/630 1/40320",
    8: "43896157/72576 -1158379/1680 1156699/3360 -212753/2160 51193/2880 -1511/720 701/4320 -1/126 1/4480 -1/362880",
    9: "5681592251/3628800 -23615939/13440 23602499/26880 -7761511/30240 279533/5760 -89269/14400 1873/3456 -323/10080 11/8960 -1/36288 1/3628800",
}
HISTS = {"e": lambda s: math.exp(s), "t2": lambda s: s * s, "t": lambda s: s, "sin": lambda s: math.sin(s), "one": lambda s: 1.0}


def ex2_curve(name, T=10.0, h=0.01):
    """例 12.2：x' = −x(t−1) 的解，name = "e"、"t2"、"t"、"sin"、"one"。回傳 (t, x)，t 等距。"""
    t, X = solve(LIN, [0.0, -1.0], [1.0], T, h=h, hist=HISTS[name])
    return t, X[:, 0]


def linear_run(tau, T=20.0, h=None):
    """x' = −x(t − τ)，歷史 x = 1。回傳 (t, x)，t 等距。"""
    h = tau / 100.0 if h is None else h
    t, X = solve(LIN, [0.0, -1.0], [tau], T, h=h, hist=1.0)
    return t, X[:, 0]


def exer1_exact(t):
    """習題 12.1：[−1, 2] 上的解。"""
    e = math.e
    t = np.asarray(t, float)
    return np.where(t <= 0, np.exp(t), np.where(t <= 1, 1 - (np.exp(t) - 1) / e, 2 - (e - 1) / e + np.exp(t - 2) - t - t / e))


def exer2_exact(t):
    """習題 12.2：[−1, 2] 上的解。"""
    t = np.asarray(t, float)
    return np.where(t <= 0, t ** 2, np.where(t <= 1, -t + t ** 2 - t ** 3 / 3, 7 / 12 - 7 * t / 3 + 2 * t ** 2 - 2 * t ** 3 / 3 + t ** 4 / 12))


def lambert_roots(mu, tau=1.0, K=5):
    """x' = −μ x(t−τ) 的特徵根 λ_k = W_k(−μτ)/τ，k = −K … K−1（第 0、−1 支最右）。"""
    from scipy.special import lambertw
    r = np.array([lambertw(-mu * tau, k=k) / tau for k in range(-K, K)])
    return r[np.argsort(-r.real)]


def root_frames(mus, K=4):
    """每個 μ 的上半平面前 K 個根：(len(mus), K) 複數陣列（給 EigenPlane.pair；μ 掃描時根連續）。"""
    from scipy.special import lambertw
    out = np.empty((len(mus), K), complex)
    for i, m in enumerate(mus):
        for k in range(K):
            z = lambertw(-m, k=k) if m > 0 else complex(-30.0, 2 * k * math.pi)
            if z.imag < 0:
                z = z.conjugate()
            out[i, k] = z
    return out


# ---------------------------------------------------------------- 例 12.3、習題 12.3、12.4、12.10
def logi_run(mu, T=100.0, h=0.01, hist=0.1):
    """式 (12.6)，τ = 1。回傳 (t, x)，t 等距。"""
    t, X = solve(LOGI, [mu], [1.0], T, h=h, hist=hist)
    return t, X[:, 0]


def hopf_amp(mu):
    """Hutchinson 方程 Hopf 附近的振幅（文獻公式，本檔用數值核對）：A² ≈ 40(μ − π/2)/(3π − 2)。"""
    return math.sqrt(40.0 * (mu - math.pi / 2) / (3.0 * math.pi - 2.0))


def logi2_mu_c(t1, t2):
    """習題 12.4（更正符號）：x' = +μ x (1 − x_{τ1} − x_{τ2}) 在 x* = 1/2 的臨界 μ。"""
    S = t1 + t2
    return math.pi / (S * math.cos(math.pi * (t1 - t2) / (2.0 * S)))


def growth_star(sw, sc, alpha, n):
    """習題 12.10：(s, k*, τ_Hopf)。"""
    s = sw + alpha * (sc - sw)
    return s, (s / n) ** (1.0 / (1.0 - alpha)), math.pi / (2.0 * n * (1.0 - alpha))


# ---------------------------------------------------------------- 例 12.4
PP_P = (1.0, 1.0, 1.0, 1.0, 2.0, 1.0)
PP_EQ = (2.0 / 3.0, 1.0 / 3.0)
PP_J = np.array([[-2.0 / 3.0, -2.0 / 3.0], [2.0 / 3.0, -1.0 / 3.0]])


def pp_run(tau, T=2000.0, tail=None, dt=0.05):
    """式 (12.8)，歷史 x = y = τ（圖 12.4）。回傳 (t, X)；tail 給了就只留最後 tail 時間；步長 τ/200，dt 抽樣後等距。"""
    h = tau / 200.0
    t, X = solve(PP, PP_P, [tau], T, h=h, hist=tau)
    if tail is not None:
        k = t >= T - tail
        t, X = t[k], X[k]
    return thin(t, X, dt)


def pp_hopf():
    """Hopf：J 的特徵值 μ = −1/2 ± i√(5/12)，λ = μ e^{−λτ}；λ = iω：ω = |μ|、ωτ = arg μ − π/2。回傳 (τ_H, ω)。"""
    mu = complex(-0.5, math.sqrt(5.0 / 12.0))
    om = abs(mu)
    return (cmath.phase(mu) - math.pi / 2) / om, om


def pp_maxima(tau, T=6000.0, tail=1000.0):
    def build():
        t, X = solve(PP, PP_P, [tau], T, h=tau / 200.0, hist=tau)
        return dict(v=maxima(t, X[:, 1], T - tail)[1])
    return _cached(f"d12_ppmax_{int(round(tau * 1000))}", 1, build)["v"]


def pp_diagram():
    """τ 由 0.8 掃到 1.6 的峰值圖（y 的極大值；非書上）。dict(tau, y)：散點。快取。"""
    def build():
        vals = np.arange(0.8, 1.6001, 0.002)
        a, b = ramp(PP, PP_P, [0.8], 100, vals, per=300.0, skip=200.0, h=0.01, hist=0.8, comp=1, tau_max=1.7)
        return dict(tau=a, y=b)
    return _cached("d12_pp_diag", 1, build)


# ---------------------------------------------------------------- Mackey–Glass（式 (12.9)）
def mg_B(de, beta=2.0, n=10.0):
    """x* 與線性化係數：x*ⁿ = β/δ − 1，B = δ(nδ/β + 1 − n)（β = 2、n = 10：δ(5δ − 9)）。回傳 (x*, B)。"""
    xs = (beta / de - 1.0) ** (1.0 / n)
    return xs, de * (n * de / beta + 1.0 - n)


def mg_hopf_tau(de, beta=2.0, n=10.0):
    """固定 δ 的 Hopf 時滯：ω = √(B²−δ²)，τ = arccos(δ/B)/ω（要 |B| > δ）。回傳 (τ_H, ω)。"""
    _, B = mg_B(de, beta, n)
    om = math.sqrt(B * B - de * de)
    return math.acos(de / B) / om, om


def mg_hopf_delta(tau=2.0, beta=2.0, n=10.0):
    """固定 τ = 2：兩個 Hopf 的 δ（低、高）。"""
    g = lambda d: tau - mg_hopf_tau(d, beta, n)[0]
    return brentq(g, 0.01, 0.3), brentq(g, 1.3, 1.599)


def mg_run(de, T=3000.0, tail=None, h=0.01, hist=0.5, tau=2.0, beta=2.0, n=10.0, dt=0.02):
    t, X = solve(MG, [beta, n, de], [tau], T, h=h, hist=hist)
    if tail is not None:
        k = t >= T - tail
        t, X = t[k], X[k]
    t, X = thin(t, X, dt)
    return t, X[:, 0]


def mg_diagram():
    """δ 由 0.02 掃到 1.8 再掃回來的峰值圖（圖 12.7；τ = 2）。dict(up=(δ, xmax), down=(δ, xmax))：散點，不等距。快取。"""
    def build():
        vals = np.arange(0.02, 1.8001, 0.005)
        a, b = ramp(MG, [2.0, 10.0, 0.02], [2.0], 2, vals, per=240.0, skip=160.0, h=0.02, hist=0.5)
        c, d = ramp(MG, [2.0, 10.0, 1.8], [2.0], 2, vals[::-1], per=240.0, skip=160.0, h=0.02, hist=0.9)
        return dict(up_d=a, up_x=b, down_d=c, down_x=d)
    return _cached("d12_mg_diag", 2, build)


def mg_tau_diagram():
    """δ = 1，τ 由 0.3 掃到 2.6 的峰值圖（非書上；τ 尺）。dict(tau, x)：散點。快取。"""
    def build():
        vals = np.arange(0.3, 2.6001, 0.005)
        a, b = ramp(MG, [2.0, 10.0, 1.0], [0.3], 100, vals, per=200.0, skip=120.0, h=0.01, hist=0.5, tau_max=2.7)
        return dict(tau=a, x=b)
    return _cached("d12_mg_tau", 2, build)


# ---------------------------------------------------------------- 兩個時滯（式 (12.10)、習題 12.5）
MG2_P = (2.4, 10.0, 2.0)
MG2_T = (2.4, 6.2)


def mg2_star(kappa=1.0, beta=2.4, n=10.0, de=2.0):
    """平衡點與對兩個時滯的線性係數：(x*, B1, B2)。kappa = 1 是更正版；kappa = β 是書上印的分母。"""
    xs = (2.0 * beta / de - 1.0) ** (1.0 / n) / (1.0 + kappa)
    q = (1.0 + kappa) * xs
    c = 2.0 * beta * xs * n * q ** (n - 1.0) / (1.0 + q ** n) ** 2
    u = beta / (1.0 + q ** n)
    return xs, u - c, u - c * kappa


def mg2_run(kappa=1.0, T=3000.0, tail=None, h=0.01, hist=0.5, t2=6.2, dt=0.02):
    t, X = solve(MG2, list(MG2_P) + [kappa], [2.4, t2], T, h=h, hist=hist)
    if tail is not None:
        k = t >= T - tail
        t, X = t[k], X[k]
    t, X = thin(t, X, dt)
    return t, X[:, 0]


def mg2_ramp():
    """習題 12.5（更正版分母）：τ2 由 0.1 掃到 10 再掃回來的峰值圖。散點。快取。"""
    def build():
        vals = np.arange(0.1, 10.0001, 0.02)
        p = list(MG2_P) + [1.0]
        a, b = ramp(MG2, p, [2.4, 0.1], 101, vals, per=120.0, skip=80.0, h=0.02, hist=0.5, tau_max=10.1)
        c, d = ramp(MG2, p, [2.4, 10.0], 101, vals[::-1], per=120.0, skip=80.0, h=0.02, hist=0.5, tau_max=10.1)
        return dict(up_t=a, up_x=b, down_t=c, down_x=d)
    return _cached("d12_mg2_ramp", 2, build)


def mg2_section(n=1500):
    """圖 12.8 的環面：x 的極大值對應下一個極大值的散點（等 T；閉曲線＝擬週期）。(N,2)。"""
    t, X = solve(MG2, list(MG2_P) + [1.0], [2.4, 6.2], 8000.0, h=0.01, hist=0.5)
    tm, xm = maxima(t, X[:, 0], 2000.0)
    return np.column_stack([xm[:-2], xm[2:]])[:n]


# ---------------------------------------------------------------- 血管新生（式 (12.11)、(12.12)）
ANG_P = (1.0, 0.4, 1.0, 2.3, 1.0, 1.5, 1.0, 0.34)      # α, a2, a3, b1, b3, c1, c2, δ


def ang_p(n=2.0, fix=True, m=(1.05, 0.1, 1.0 / 120.0)):
    return list(ANG_P) + [float(n), 1.0 if fix else 0.0] + list(m)


def ang_run(t1, t2, T=3000.0, h=0.01, n=2.0, fix=True, hist=(1.0, 1.0, 1.0), dt=1.0):
    """回傳 (t, X)，X 三欄 N, P, E；t 等距。fix=False 是書上印的第三式（會發散）。"""
    t, X = solve(ANG, ang_p(n, fix), [t1, t2], T, h=h, hist=list(hist))
    return thin(t, X, dt)


# ---------------------------------------------------------------- 光學
LK_P = (4.0, 0.1, 1.0, 200.0)                          # α, κ, P, T


def lk_run(T=10000.0, h=0.05, tail=500.0, dt=0.5, nu=0.0, seed=7):
    """式 (12.13)；歷史 E = 1、N = −0.2（Program 12d）。回傳 (t, |E|)，t 等距。nu > 0 時加 Program 12d 的噪音（式 (12.13) 沒寫）。"""
    p = np.asarray(LK_P, float)
    nh, val, der, F0L = _hist_arrays(LK, [1000.0], h, [1.0, 0.0, -0.2])
    ns = int(round(T / h))
    X = np.zeros((nh + ns + 1, 3))
    F = np.zeros_like(X)
    X[: nh + 1] = val
    m = np.array([1000.0 / h])
    if nu > 0:
        _run_noise(LK, p, m, X, F, nh, F0L, h, nh, nh + ns, nu, 10.0, seed)
    else:
        _run(LK, p, m, X, F, nh, F0L, h, nh, nh + ns, 0.0)
    t = h * (np.arange(nh + ns + 1) - nh)
    E = np.hypot(X[:, 0], X[:, 1])
    k = t >= T - tail
    t, E = thin(t[k], E[k], dt)
    return t, E


def ikeda_f(phi, A=2.0, B=0.4, phi0=0.0):
    return A * A * (1.0 + 2.0 * B * np.cos(phi - phi0))


def ikeda_fixed(A=2.0, B=0.4, phi0=0.0):
    """平衡點（φ = f(φ) 的根）與 K = f'(φ*)。回傳 [(φ*, K), …]。"""
    g = lambda p: p - float(ikeda_f(p, A, B, phi0))
    xs = np.linspace(-1.0, A * A * (1 + 2 * B) + 1.0, 2001)
    v = [g(float(x)) for x in xs]
    out = []
    for a, b, u, w in zip(xs[:-1], xs[1:], v[:-1], v[1:]):
        if u * w < 0:
            p = brentq(g, float(a), float(b))
            out.append((p, -2.0 * A * A * B * math.sin(p - phi0)))
    return out


def ikeda_hopf(K, tau=0.8, k=0):
    """K < −1 時第 k 個 Hopf 時滯：ω = √(K²−1)/τ，τ_C = ((2k+1)π − arctan(ωτ))/ω。回傳 (τ_C, ω)。"""
    om = math.sqrt(K * K - 1.0) / tau
    return ((2 * k + 1) * math.pi - math.atan(om * tau)) / om, om


def ikeda_run(tc, T=500.0, h=None, hist=1.0, tau=0.8, dt=0.1):
    """式 (12.14)，A = 2、B = 0.4、φ0 = 0。回傳 (t, φ)，t 等距。歷史書上沒給；hist = 1 重現圖 12.11(b) 的平台高度。"""
    if h is None:
        h = min(tc / 100.0, 0.02)
    t, X = solve(IK, [2.0, 0.4, tau, 0.0], [tc], T, h=h, hist=hist)
    t, X = thin(t, X, dt)
    return t, X[:, 0]


def ikeda_map_cycle(n=800000):
    """映射 φ_{k+1} = f(φ_k)（τ_C 很大時平台的高度）的吸引週期軌道（週期 8，收斂很慢）與 Lyapunov 指數。回傳 dict(orbit, lam, closes)。"""
    def build():
        f = lambda q: 4.0 * (1.0 + 0.8 * math.cos(q))
        p = 2.0
        for _ in range(n * 4):
            p = f(p)
        q = p
        s_ = 0.0
        for _ in range(n):
            s_ += math.log(abs(3.2 * math.sin(q)))
            q = f(q)
        orb = [p]
        for _ in range(7):
            orb.append(f(orb[-1]))
        return dict(orbit=np.array(orb), lam=np.array(s_ / n), closes=np.array(abs(f(orb[-1]) - p)))
    return _cached("d12_ikmap", 1, build)


def bistab_y(x, th, de, C):
    """式 (12.15) 第一式的穩態（τ0 任意）：|y| = x |1 + iθ + 2C(1 − iδ)/(1 + δ² + x²)|，x = |x0|。"""
    return x * np.abs(1 + 1j * th + 2 * C * (1 - 1j * de) / (1 + de * de + x * x))


def bistab_folds(th, de, C, xmax=40.0):
    """S 形曲線的兩個折點：[(x, y), …]（|y| 的局部極大、極小）。"""
    x = np.linspace(0.01, xmax, 400001)
    y = bistab_y(x, th, de, C)
    i = np.where(np.diff(np.sign(np.diff(y))))[0] + 1
    return [(float(x[j]), float(y[j])) for j in i]


def bistab_roots(x0, th, de, C, t0, N=48):
    """穩態 |x0| = x0 的線性化：x' = −(1+iθ) x_τ0 − N(x) + 常數，N(x) = 2C x(1−iδ)/(1+δ²+|x|²)。x 取實數不失一般性（方程對相位協變）。回傳特徵根（實部遞減）。"""
    def Nf(v):
        w = complex(v[0], v[1])
        r = 2 * C * w * (1 - 1j * de) / (1 + de * de + abs(w) ** 2)
        return np.array([r.real, r.imag])
    e = 1e-6
    v0 = np.array([x0, 0.0])
    J0 = -np.column_stack([(Nf(v0 + e * np.eye(2)[i]) - Nf(v0 - e * np.eye(2)[i])) / (2 * e) for i in range(2)])
    Jt = -np.array([[1.0, -th], [th, 1.0]])
    if t0 == 0:
        r = np.linalg.eigvals(J0 + Jt)
        return r[np.argsort(-r.real)]
    return char_roots(J0, [Jt], [t0], N=N)


def bistab_tau_c(x0, th, de, C, lo=0.02, hi=0.6):
    """穩態失去穩定的最小時滯 τ0（二分法，±0.001）。"""
    for _ in range(9):
        m = 0.5 * (lo + hi)
        if bistab_roots(x0, th, de, C, m)[0].real > 0:
            hi = m
        else:
            lo = m
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------- ENSO（式 (12.16)、習題 12.7）
EN_R = 0.7


def enso_hopf(r=EN_R):
    """T* = √(1−r) 的 Hopf：a = 3r − 2，ω = √(r²−a²)，τ = arccos(a/r)/ω。回傳 (τ_H, ω, T*)。"""
    a = 3.0 * r - 2.0
    om = math.sqrt(r * r - a * a)
    return math.acos(a / r) / om, om, math.sqrt(1.0 - r)


def enso_run(tw, T=500.0, hist=0.1, W=0.0, r=EN_R, dt=0.02, h=None):
    """回傳 (t, T(t))，t 等距；h 預設 τ_w/200。"""
    if h is None:
        h = tw / 200.0
    t, X = solve(EN, [r, W], [tw], T, h=h, hist=hist)
    t, X = thin(t, X, dt)
    return t, X[:, 0]


def _enso_osc(tw, hist, T=3000.0, W=0.0):
    t, X = solve(EN, [EN_R, W], [tw], T, h=tw / 200.0, hist=hist)
    k = t > T - 500.0
    return float(X[k, 0].max() - X[k, 0].min()) > 0.05


def enso_threshold(c):
    """常數歷史 T = c 開始，會振盪的最小 τ_w（二分法，±0.001）。"""
    lo, hi = 1.5, 2.1
    for _ in range(10):
        m = 0.5 * (lo + hi)
        if _enso_osc(m, c):
            hi = m
        else:
            lo = m
    return 0.5 * (lo + hi)


def enso_branch():
    """環的分支：由 τ_w = 3 往下延拓（每一步拿上一個解的最後一段當歷史）。dict(tau, amp, per, fold, th)：fold ＝環消失的 τ；th ＝常數歷史的門檻表。快取。"""
    def build():
        grid = list(np.arange(3.0, 1.85, -0.05)) + list(np.arange(1.85, 1.775, -0.01)) + list(np.arange(1.775, 1.75, -0.001))
        tw = float(grid[0])
        tt, X = solve(EN, [EN_R, 0.0], [tw], 2000.0, h=tw / 200.0, hist=1.0)
        taus, amps, pers = [], [], []
        last = None
        for tw in grid:
            tw = float(tw)
            T0, x0 = float(tt[-1]), X[:, 0].copy()
            tcopy = tt.copy()
            f = lambda s: float(np.interp(T0 + s, tcopy, x0))
            tt2, X2 = solve(EN, [EN_R, 0.0], [tw], 3000.0, h=tw / 200.0, hist=f)
            k = tt2 > tt2[-1] - 300.0
            a = 0.5 * float(X2[k, 0].max() - X2[k, 0].min())
            if a < 0.05:
                last = tw
                break
            tt, X = tt2, X2
            taus.append(tw)
            amps.append(a)
            pers.append(period(tt2, X2[:, 0], tt2[-1] - 300.0)[0])
        cs = np.array([0.01, 0.05, 0.1, 0.2, 0.3, 0.5])
        th = np.array([enso_threshold(float(c)) for c in cs])
        return dict(tau=np.array(taus), amp=np.array(amps), per=np.array(pers), fold=np.array(0.5 * (taus[-1] + last)), cs=cs, th=th)
    return _cached("d12_enso", 2, build)


def enso_wc(tw=5.0):
    """習題 12.7：歷史 T = 0.1、τ_w = 5 時振盪消失的 W（二分法）。"""
    def build():
        lo, hi = 0.2, 0.35
        for _ in range(10):
            m = 0.5 * (lo + hi)
            if _enso_osc(tw, 0.1, W=m):
                lo = m
            else:
                hi = m
        return dict(Wc=np.array(0.5 * (lo + hi)))
    return _cached("d12_enso_w", 1, build)


# ---------------------------------------------------------------- 兩個神經元（式 (12.17)）
NN_CASES = {"a": (-1.0, -1.0, 2.0, 1.0), "b": (-1.0, -2.0, -2.0, -3.0), "c": (0.33, -1.0, 2.0, 0.34), "d": (-1.0, 2.0, 3.0, -1.0)}


def nn_run(case, hist=(0.5, 0.5), T=60.0, tau=1.0, h=0.01, dt=0.02):
    """回傳 (t, X)，X 兩欄 x, y；t 等距。"""
    t, X = solve(NN, NN_CASES[case], [tau, tau], T, h=h, hist=list(hist))
    return thin(t, X, dt)


def nn_roots(case, tau=1.0):
    A = np.array(NN_CASES[case]).reshape(2, 2)
    return np.linalg.eigvals(A), char_roots(-np.eye(2), [A], [tau, ][:1], N=48)


def nn_equilibria(case="d"):
    """x = a11 tanh x + a12 tanh y、y = a21 tanh x + a22 tanh y 的非零平衡點。"""
    a, b, c, d = NN_CASES[case]
    g = lambda v: [-v[0] + a * math.tanh(v[0]) + b * math.tanh(v[1]), -v[1] + c * math.tanh(v[0]) + d * math.tanh(v[1])]
    s = fsolve(g, [1.0, 1.4], xtol=1e-12)
    return float(s[0]), float(s[1])


def nn_hopf_scale(alpha):
    """x' = −x + α tanh x_τ（α < −1）的 Hopf 時滯：τ = arccos(1/α)/√(α²−1)。"""
    return math.acos(1.0 / alpha) / math.sqrt(alpha * alpha - 1.0)


# ---------------------------------------------------------------- 習題 12.8、12.9
OSC_P = (0.3, 2.0, 2.0, 9.0, 2.0, 6.0, 2.0)            # a, b, c, Γ, ω, A, B


def osc_growth(tau, T=3.0, h=1e-5, hist=(0.0, 0.0)):
    """習題 12.8 照印的參數：回傳 |ẋ| 到 t ≤ T 的最大值（會無界成長）。步長要小（三次項很硬）。"""
    t, X = solve(OSC, OSC_P, [tau], T, h=h, hist=list(hist))
    v = X[:, 1]
    return float(np.abs(v[np.isfinite(v)]).max())


def pend_root(c1, c2, tau):
    """習題 12.9 的線性化：θ'' = θ − c1 θ_τ − c2 θ'_τ 最右根的實部。"""
    return float(char_roots([[0.0, 1.0], [1.0, 0.0]], [[[0.0, 0.0], [-c1, -c2]]], [tau], N=40)[0].real)


# ---------------------------------------------------------------- 場景卡上的數字
_CARD = {}


def _card_steps():
    P = steps_polys(10)
    V = dict(x1=P[1], x2=P[2], x3=P[3], x_at={k: float(poly_eval(P[k], Fraction(k))) for k in (1, 2, 3, 4, 10)})
    r = lambert_roots(1.0)
    V["root"] = complex(r[0].real, abs(r[0].imag))
    V["T_osc"] = 2 * math.pi / abs(r[0].imag)
    V["e1"] = 1.0 / math.e
    V["hopf"] = math.pi / 2
    V["x10"] = float(poly_eval(P[10], Fraction(10)))
    V["deg10"] = len(P[10]) - 1
    return V


def _card_ex2():
    out = {}
    for k in ("e", "t2", "t", "sin"):
        t, x = ex2_curve(k)
        out[k] = dict(x5=float(x[np.searchsorted(t, 5.0)]), x10=float(x[-1]))
    return out


def _card_logi():
    V = {}
    for mu in (1.2, 1.6):
        t, x = logi_run(mu, T=1500.0, hist=0.1)
        k = t > 1000
        V[mu] = dict(lo=float(x[k].min()), hi=float(x[k].max()), per=period(t, x, 1000)[0], root=complex(lambert_roots(mu)[0].real, abs(lambert_roots(mu)[0].imag)))
    V["mu_c"] = math.pi / 2
    V["y_c"] = math.pi / 2
    V["per_c"] = 4.0
    V["amp16"] = 0.5 * (V[1.6]["hi"] - V[1.6]["lo"])
    V["amp_formula"] = hopf_amp(1.6)
    return V


def _card_exer():
    V = {}
    t1, t2 = 1.0, 2.0
    mc = logi2_mu_c(t1, t2)
    V["mu_c"] = mc
    V["om_c"] = math.pi / (t1 + t2)
    V["printed_root"] = float(char_roots([[0.0]], [[[mc / 2]], [[mc / 2]]], [t1, t2], N=64)[0].real)
    s, ks, tH = growth_star(0.1, 0.4, 0.5, 0.1)
    V["growth"] = dict(s=s, k=ks, tau=tH)
    return V


def _card_pp():
    tH, om = pp_hopf()
    V = dict(eq=PP_EQ, tau_H=tH, om=om, eig=(-0.5, math.sqrt(5.0 / 12.0)), cases={})
    for tau in (1.0, 1.2, 1.25, 1.35, 1.5):
        v = pp_maxima(tau)
        V["cases"][tau] = dict(nmax=len(distinct(v, 2)), vals=distinct(v, 2)[:6])
    V["per1"] = 2 * math.pi / om
    t, X = pp_run(1.0, T=1500.0)
    V["T1"] = period(t, X[:, 1], 1000.0)[0]
    V["lam15"] = pp_lam(1.5)
    V["lam13"] = pp_lam(1.3)
    return V


def pp_lam(tau):
    def build():
        return dict(lam=np.array(lyapunov(PP, PP_P, [tau], 6000.0, h=tau / 100.0, hist=tau, skip=1000.0)))
    return float(_cached(f"d12_pplam_{int(round(tau * 1000))}", 1, build)["lam"])


def mg_lam(de):
    def build():
        return dict(a=np.array(lyapunov(MG, [2.0, 10.0, de], [2.0], 8000.0, h=0.02, hist=0.5, skip=500.0)), b=np.array(lyap_tangent_mg(de)))
    d = _cached(f"d12_mglam_{int(round(de * 1000))}", 1, build)
    return float(d["a"]), float(d["b"])


def mg_tau_max(tau, T=3000.0, tail=800.0):
    """δ = 1、給定 τ 的 x 極大值（穩態部分）。"""
    def build():
        t, X = solve(MG, [2.0, 10.0, 1.0], [tau], T, h=0.01, hist=0.5)
        return dict(v=maxima(t, X[:, 0], T - tail)[1])
    return _cached(f"d12_mgtau_{int(round(tau * 1000))}", 1, build)["v"]


def _card_mg():
    a, b = mg_hopf_delta()
    V = dict(hopf_lo=a, hopf_hi=b, tauH1=mg_hopf_tau(1.0)[0], omH1=mg_hopf_tau(1.0)[1], xs1=1.0, B1=-4.0, B18=0.0, lam1=mg_lam(1.0), lam08=mg_lam(0.8))
    V["delta_inf"] = 1.6
    V["tau_cases"] = {tau: len(distinct(mg_tau_max(tau), 3)) for tau in (1.2, 1.4, 1.5, 1.6)}
    V["lam_12"] = mg_lam(1.2)
    for de in (0.8, 1.0):
        t, x = mg_run(de, T=3000.0, tail=1000.0)
        V[de] = dict(lo=float(x.min()), hi=float(x.max()), xs=mg_B(de)[0], B=mg_B(de)[1])
    t, x = mg_run(0.8, T=4000.0, tail=2000.0)
    f, S = spectrum(t, x, 1.0)
    pk = spectral_peaks(f, S, 3)[0]
    V["f08"] = float(min(pk))
    V["T08"] = 1.0 / V["f08"]
    return V


def mg2_lam():
    def build():
        return dict(fix=np.array(lyapunov(MG2, list(MG2_P) + [1.0], [2.4, 6.2], 12000.0, h=0.02, hist=0.5, skip=1000.0)),
                    book=np.array(lyapunov(MG2, list(MG2_P) + [2.4], [2.4, 6.2], 6000.0, h=0.02, hist=0.5, skip=500.0)))
    return _cached("d12_mg2lam", 1, build)


def _card_mg2():
    V = {}
    for name, ka in (("fix", 1.0), ("book", 2.4)):
        t, x = mg2_run(ka, T=3000.0, tail=1000.0)
        V[name] = dict(lo=float(x.min()), hi=float(x.max()), xs=mg2_star(ka)[0])
    L = mg2_lam()
    V["lam_fix"], V["lam_book"] = float(L["fix"]), float(L["book"])
    t, x = mg2_run(1.0, T=6000.0, tail=3000.0)
    f, S = spectrum(t, x, 1.0)
    p, _ = spectral_peaks(f, S, 4)
    V["f1"] = float(p[0])
    V["f2"] = float(sorted(q for q in p if q < 0.1)[0])
    xs, B1, B2 = mg2_star(1.0)
    r = char_roots([[-2.0]], [[[B1]], [[B2]]], [2.4, 6.2], N=96)
    V["B"] = B1
    V["n_unstable"] = int(np.sum((r.real > 1e-6) & (r.imag > 0)))
    return V


def _card_ang():
    V = {}
    t, X = ang_run(1.0, 1.0)
    k = t > 500
    V["a"] = dict(N=(float(X[k, 0].min()), float(X[k, 0].max())), P=(float(X[k, 1].min()), float(X[k, 1].max())), E=(float(X[k, 2].min()), float(X[k, 2].max())))
    V["per"] = 2 * math.pi * 120
    t, X = ang_run(1.0, 1.0, fix=False, T=100.0, dt=0.1)
    V["book_diverges"] = not np.isfinite(X).all() or float(np.nanmax(np.abs(X))) > 1e6
    return V


def lk_lam():
    def build():
        return dict(lam=np.array(lyapunov(LK, LK_P, [1000.0], 40000.0, h=0.1, hist=[1.0, 0.0, -0.2], skip=3000.0, ren=2000, eps=1e-6)))
    return float(_cached("d12_lklam", 1, build)["lam"])


def _card_lk():
    t, E = lk_run()
    # 弛豫週期：照 (12.13)（N 前有 ½）在 |E|²=P、N=0 線性化、κ=0：δİ = P δN、T δṄ = −(1+P) δN − δI，
    # λ² + (1+P)/T λ + P/T = 0，ω = √(P/T − ((1+P)/2T)²)；P=1、T=200 是 2πT/√(T−1) = 89.08。
    # （2026-11-06 更正：原本的 2π/√(2P/T) = 62.8 是沒有 ½ 的寫法 Ė=(1+iα)NE 的公式。）
    # peak：有回授（κ=0.1）時 |E| 功率譜的最高峰週期（數值，56.2；頻譜很寬，100、72.5 也很高）。
    P, T = LK_P[2], LK_P[3]
    ro = 2 * math.pi / math.sqrt(P / T - ((1 + P) / (2 * T)) ** 2)
    t2, E2 = lk_run(tail=5000.0, dt=0.5)
    f, S = spectrum(t2, E2, 0.1)
    peak = 1.0 / spectral_peaks(f[f > 0.005], S[f > 0.005], 1)[0][0]
    return dict(lo=float(E.min()), hi=float(E.max()), ro=ro, peak=float(peak), steady=1.0, lam=lk_lam())


def _card_ikeda():
    fx = ikeda_fixed()
    V = dict(fixed=[p for p, _ in fx], K=[k for _, k in fx])
    V["hopf1"] = ikeda_hopf(fx[0][1])[0]
    V["om1"] = ikeda_hopf(fx[0][1])[1]
    V["hopf3"] = ikeda_hopf(fx[2][1])[0]
    V["hopf1b"] = ikeda_hopf(fx[0][1], k=1)[0]
    V["hopf3b"] = ikeda_hopf(fx[2][1], k=1)[0]
    t, x = ikeda_run(0.7, T=1500.0, hist=2.0, dt=0.02)
    V["sine"] = dict(lo=float(x[t > 1000].min()), hi=float(x[t > 1000].max()), per=period(t, x, 1000.0)[0])
    t, x = ikeda_run(40.0, T=500.0, h=0.02)
    V["plateaus"] = [float(x[np.searchsorted(t, 20 + 40 * k)]) for k in range(8)]
    M = ikeda_map_cycle()
    V["map_lo"], V["map_hi"], V["map_lam"] = float(M["orbit"].min()), float(M["orbit"].max()), float(M["lam"])
    V["lam7"] = ikeda_lam()["lam7"]
    V["lam40"] = ikeda_lam()["lam40"]
    V["lam40h"] = ikeda_lam()["lam40h"]
    return V


def ikeda_lam():
    def build():
        p = [2.0, 0.4, 0.8, 0.0]
        return dict(lam7=np.array(lyapunov(IK, p, [7.0], 20000.0, h=0.01, hist=2.0, skip=1000.0)),
                    lam40=np.array(lyapunov(IK, p, [40.0], 30000.0, h=0.02, hist=1.0, skip=500.0, ren=2000)),
                    lam40h=np.array(lyapunov(IK, p, [40.0], 30000.0, h=0.02, hist=6.0, skip=3000.0, ren=2000)))
    d = _cached("d12_iklam", 1, build)
    return {k: float(d[k]) for k in d}


def _card_bistab():
    a = bistab_folds(2.0, 8.0, 50.0)
    b = bistab_folds(0.0, 0.0, 24.0)
    up, lo = 25.0, 3.0
    return dict(a=a, b=b, y_up=float(bistab_y(up, 2.0, 8.0, 50.0)), y_lo=float(bistab_y(lo, 2.0, 8.0, 50.0)), tc_up=bistab_tau_c(up, 2.0, 8.0, 50.0), tc_lo=bistab_tau_c(lo, 2.0, 8.0, 50.0))


def _card_enso():
    tH, om, Ts = enso_hopf()
    B = enso_branch()
    V = dict(tau_H=tH, om=om, T_star=Ts, T_H=2 * math.pi / om, fold=float(B["fold"]), th01=float(B["th"][2]), cs=list(map(float, B["cs"])), th=list(map(float, B["th"])))
    for tw in (5.0,):
        t, x = enso_run(tw, T=1500.0)
        k = t > 1000
        V["amp5"] = 0.5 * float(x[k].max() - x[k].min())
        V["per5"] = period(t, x, 1000.0)[0]
    t, x = enso_run(1.8, T=2000.0, hist=1.0)
    V["amp18"] = 0.5 * float(x[t > 1500].max() - x[t > 1500].min())
    V["fold_amp"] = float(B["amp"][-1])
    V["Wc"] = float(enso_wc()["Wc"])
    V["W_sn"] = 2.0 * 0.1 ** 1.5
    return V


def _card_nn():
    V = {}
    for c in "abcd":
        al, r = nn_roots(c)
        V[c] = dict(alpha=al, root=r[0], root2=r[2])
    x, y = nn_equilibria("d")
    V["eq_d"] = (x, y)
    for key, hist in (("i", (2.0, 1.0)), ("ii", (-1.0, 1.0)), ("iii", (-1.0, -1.0))):
        t, X = nn_run("d", hist, T=300.0)
        k = t > 200
        V[key] = dict(lo=float(X[k, 0].min()), hi=float(X[k, 0].max()), per=period(t, X[:, 0], 200.0)[0])
    t, X = nn_run("b", T=300.0)
    V["b_amp"] = (float(X[t > 200, 0].max()), float(X[t > 200, 1].max()))
    t, X = nn_run("c", T=300.0)
    V["c_amp"] = (float(X[t > 200, 0].max()), float(X[t > 200, 1].max()))
    V["c_per"] = period(t, X[:, 0], 200.0)[0]
    V["hopf_d"] = nn_hopf_scale(-1 - math.sqrt(6.0))
    return V


_PARTS = {"steps": _card_steps, "ex2": _card_ex2, "logi": _card_logi, "exer": _card_exer, "pp": _card_pp, "mg": _card_mg, "mg2": _card_mg2,
          "ang": _card_ang, "lk": _card_lk, "ikeda": _card_ikeda, "bistab": _card_bistab, "enso": _card_enso, "nn": _card_nn}


def card_values(*parts):
    names = parts or tuple(_PARTS)
    for p in names:
        if p not in _CARD:
            _CARD[p] = _PARTS[p]()
    return {p: _CARD[p] for p in names}


# ---------------------------------------------------------------- 自我測試
def _near(a, b, tol):
    assert abs(a - b) <= tol, (a, b, tol)


def _traj_err(model, p, taus, t_hist, x_hist, T, N=64):
    """第二法核對：同一段（平滑的）歷史，RK4＋Hermite 與 Chebyshev 方法線各走 T，回傳 x 的最大差。"""
    tm = float(np.max(taus))
    dim = x_hist.shape[1]
    T0 = float(t_hist[-1])

    def f(s):
        return [float(np.interp(T0 + s, t_hist, x_hist[:, k])) for k in range(dim)]
    t1, X1 = solve(model, p, taus, T, h=tm / 400.0, hist=f)
    t2, X2 = mol(model, p, taus, f, T, N=N, h=0.0012 * min(tm, 2.0), every=1)
    q = t2 <= T - 0.01
    a = np.array([np.interp(t2[q], t1, X1[:, k]) for k in range(dim)]).T
    return float(np.abs(a - X2[q]).max())


def _check_steps():
    import sympy as sp
    P = steps_polys(10)
    for k, txt in BOOK_POLYS.items():                     # 書上 [k, k+1] ＝ P[k+1]
        assert P[k + 1] == [Fraction(q) for q in txt.split()], k
    assert P[1] == [1, -1] and P[2] == [Fraction(3, 2), -2, Fraction(1, 2)]
    assert poly_eval(P[1], Fraction(1)) == 0 and poly_eval(P[2], Fraction(2)) == Fraction(-1, 2)
    t, X = solve(LIN, [0.0, -1.0], [1.0], 10.0, h=0.01, hist=1.0)
    err = float(np.abs(X[::50, 0] - steps_x(t[::50])).max())
    assert err < 1e-9, err
    t2, X2 = solve(LIN, [0.0, -1.0], [1.0], 10.0, h=0.02, hist=1.0)
    ex10 = float(poly_eval(P[10], Fraction(10)))
    assert 12.0 < (float(X2[-1, 0]) - ex10) / (float(X[-1, 0]) - ex10) < 30.0      # 四階：步長減半，誤差約 1/16
    # Program 12a 的遞迴（sympy）
    xi, ts = sp.symbols("xi t")

    def phi(i, s):
        return sp.Integer(1) if i == 0 else phi(i - 1, i - 1) - sp.integrate(phi(i - 1, xi - 1), (xi, i - 1, s))
    for k in (1, 2, 3, 4):
        c = sp.Poly(sp.expand(phi(k, ts)), ts).all_coeffs()[::-1]
        assert [Fraction(int(q.p), int(q.q)) for q in c] == P[k], k
    # 習題 12.1、12.2：sympy 步進法 vs 書上的式子 vs RK4
    for name, ex, h0 in (("e", exer1_exact, sp.exp(ts)), ("t2", exer2_exact, ts ** 2)):
        y1 = h0.subs(ts, 0) - sp.integrate(h0.subs(ts, xi - 1), (xi, 0, ts))
        y2 = y1.subs(ts, 1) - sp.integrate(y1.subs(ts, xi - 1), (xi, 1, ts))
        for s, y in ((0.5, y1), (1.5, y2), (1.9, y2)):
            _near(float(y.subs(ts, s)), float(ex(s)), 1e-12)
        t, x = ex2_curve(name, T=2.0, h=0.005)
        assert float(np.abs(x[::20] - ex(t[::20])).max()) < 1e-8
    # 例 12.2：四條都趨近 0、同一個衰減率
    V = card_values("ex2", "steps")
    for k in V["ex2"]:
        assert abs(V["ex2"][k]["x10"]) < 0.05
    _near(V["steps"]["T_osc"], 4.6986, 1e-3)


def _check_roots():
    r = lambert_roots(1.0)
    _near(r[0].real, -0.318132, 1e-5)
    _near(abs(r[0].imag), 1.337236, 1e-5)
    c = char_roots([[0.0]], [[[-1.0]]], [1.0], N=40)
    _near(c[0].real, r[0].real, 1e-9)
    _near(abs(c[0].imag), abs(r[0].imag), 1e-9)
    _near(abs(refine_root([[0.0]], [[[-1.0]]], [1.0], complex(-0.3, 1.3))), abs(r[0]), 1e-9)
    # 習題 12.3：全部根都在左半平面（x* = 0 穩定）；非書上：μτ ≤ 1/e 單調、之後振盪
    assert lambert_roots(1.0, K=30)[0].real < 0
    assert abs(lambert_roots(0.36)[0].imag) < 1e-9 and abs(lambert_roots(0.37)[0].imag) > 1e-3
    _near(lambert_roots(math.pi / 2)[0].real, 0.0, 1e-12)
    _near(abs(lambert_roots(math.pi / 2)[0].imag), math.pi / 2, 1e-12)
    assert lambert_roots(1.6)[0].real > 0
    F = root_frames(np.linspace(0.5, 2.5, 21))
    assert np.all(F[:, 0].real >= F[:, 1].real) and np.all(np.diff(F[:, 0].real) > 0)


def _check_logi():
    V = card_values("logi")["logi"]
    assert V[1.2]["hi"] - V[1.2]["lo"] < 1e-9
    _near(V[1.2]["root"].real, -0.19046, 1e-4)
    _near(V[1.6]["lo"], 0.6384, 2e-3)
    _near(V[1.6]["hi"], 1.4244, 2e-3)
    _near(V[1.6]["per"], 4.0204, 1e-3)
    _near(V["amp16"] / V["amp_formula"], 1.0, 0.02)       # 文獻的振幅公式
    t, x = logi_run(1.58, T=4000.0)
    _near(0.5 * (x[t > 3500].max() - x[t > 3500].min()) / hopf_amp(1.58), 1.0, 0.02)
    t, x = logi_run(1.55, T=4000.0)
    assert x[t > 3500].max() - x[t > 3500].min() < 1e-3
    # x* = 0 不穩定：λ = μ
    assert abs(float(char_roots([[1.2]], [[[0.0]]], [1.0], N=12)[0].real) - 1.2) < 1e-9
    # 第二法：方法線走同一段極限環
    t, X = solve(LOGI, [1.6], [1.0], 1500.0, h=0.0025, hist=0.1)
    k = t > 1490
    assert _traj_err(LOGI, [1.6], [1.0], t[k], X[k], 8.0) < 2e-5


def _check_exer():
    V = card_values("exer")["exer"]
    mc = V["mu_c"]
    _near(mc, 1.2092, 1e-3)
    # 習題 12.4 更正版：+μ 時 Hopf 恰在書上的不等式；三個 (τ1, τ2)；Chebyshev 根的實部 = 0
    for t1, t2 in ((1.0, 2.0), (1.0, 1.0), (0.5, 3.0)):
        m = logi2_mu_c(t1, t2)
        r = char_roots([[0.0]], [[[-m / 2]], [[-m / 2]]], [t1, t2], N=64)[0]
        _near(r.real, 0.0, 1e-8)
        _near(abs(r.imag), math.pi / (t1 + t2), 1e-8)
        assert char_roots([[0.0]], [[[-(m - 0.02) / 2]], [[-(m - 0.02) / 2]]], [t1, t2], N=64)[0].real < 0
    # 書上印的 −μ：λ − (μ/2)(e^{−λτ1} + e^{−λτ2}) 在 0 為 −μ < 0、∞ 為 +∞：一定有正實根
    assert V["printed_root"] > 0.5
    g = lambda z: z - mc / 2 * (math.exp(-z) + math.exp(-2 * z))
    _near(brentq(g, 0.01, 3.0), V["printed_root"], 1e-8)
    # 時間積分：更正版 μ < μ_c 回到 1/2；μ > μ_c 有環；印的版本離開 1/2
    t, X = solve(LOGI2, [mc - 0.05], [1.0, 2.0], 1500.0, h=0.01, hist=0.45)
    assert abs(float(X[-1, 0]) - 0.5) < 1e-3
    t, X = solve(LOGI2, [mc + 0.05], [1.0, 2.0], 1500.0, h=0.01, hist=0.45)
    k = t > 1300
    assert X[k, 0].max() - X[k, 0].min() > 0.1
    t, X = solve(LOGI2, [-mc], [1.0, 2.0], 8.0, h=0.01, hist=0.45)
    assert float(X[-1, 0]) < 0.05
    # 習題 12.10
    s, ks, tH = growth_star(0.1, 0.4, 0.5, 0.1)
    _near(s * ks ** 0.5 - 0.1 * ks, 0.0, 1e-12)
    B = 0.25 * 0.5 * ks ** -0.5 - 0.1
    _near(B, -0.1 * 0.5, 1e-12)
    r = char_roots([[0.0]], [[[B]]], [tH], N=32)[0]
    _near(r.real, 0.0, 1e-9)
    t, X = solve(GROW, [s, 0.5, 0.1], [tH * 0.9], 4000.0, h=0.1, hist=5.0)
    _near(float(X[-1, 0]), ks, 1e-3)
    t, X = solve(GROW, [s, 0.5, 0.1], [tH * 1.1], 4000.0, h=0.1, hist=5.0)
    assert X[t > 3000, 0].max() - X[t > 3000, 0].min() > 0.5


def _check_pp():
    V = card_values("pp")["pp"]
    tH, om = pp_hopf()
    _near(tH, 0.80718, 1e-4)
    _near(om, 0.81650, 1e-4)
    r = char_roots(np.zeros((2, 2)), [PP_J], [tH], N=40)[0]
    _near(r.real, 0.0, 1e-8)
    _near(abs(r.imag), om, 1e-8)
    # τ = 0：穩定焦點，不是 Lotka–Volterra 的中心
    e = np.linalg.eigvals(PP_J)
    _near(e[0].real, -0.5, 1e-12)
    _near(abs(e[0].imag), math.sqrt(5.0 / 12.0), 1e-12)
    # 圖 12.4：週期 1、2、4、混沌
    C = V["cases"]
    assert C[1.0]["nmax"] == 1 and C[1.2]["nmax"] == 2 and C[1.25]["nmax"] == 4 and C[1.5]["nmax"] > 30
    assert len(distinct(pp_maxima(1.15), 2)) == 1 and len(distinct(pp_maxima(1.23), 2)) == 2 and len(distinct(pp_maxima(1.24), 2)) == 4
    assert V["lam15"] > 0.05 and V["lam13"] > 0.02
    # 週期窗
    assert len(distinct(pp_maxima(1.35), 1)) <= 6
    # 第二法：τ = 1 的環（方法線）
    t, X = solve(PP, PP_P, [1.0], 1000.0, h=0.0025, hist=1.0)
    k = t > 990
    assert _traj_err(PP, PP_P, [1.0], t[k], X[k], 6.0) < 1e-4


def _check_mg():
    V = card_values("mg")["mg"]
    # 閉式 B 對數值微分
    for de in (0.5, 0.8, 1.0, 1.5):
        xs, B = mg_B(de)
        e = 1e-6
        f = lambda x: 2.0 * x / (1 + x ** 10)
        _near((f(xs + e) - f(xs - e)) / (2 * e), B, 1e-6)
        _near(f(xs), de * xs, 1e-12)
    assert V["B18"] == 0.0 and mg_B(1.8)[1] == 0.0 and abs(mg_B(1.6)[1] + 1.6) < 1e-12
    _near(V["hopf_lo"], 0.10003, 1e-4)
    _near(V["hopf_hi"], 1.54399, 1e-4)
    for de in (V["hopf_lo"], V["hopf_hi"]):
        r = char_roots([[-de]], [[[mg_B(de)[1]]]], [2.0], N=48)[0]
        _near(r.real, 0.0, 1e-8)
    _near(V["tauH1"], 0.47082, 1e-4)
    _near(V["omH1"], math.sqrt(15.0), 1e-9)
    # δ > 1.6：|B| < δ，對所有時滯穩定（時間積分：τ = 50）
    t, X = solve(MG, [2.0, 10.0, 1.7], [50.0], 3000.0, h=0.1, hist=0.5)
    _near(float(X[-1, 0]), mg_B(1.7)[0], 1e-6)
    # 圖 12.5、12.6 的範圍與 Lyapunov（兩種算法）
    _near(V[0.8]["lo"], 0.3369, 1e-3)
    _near(V[0.8]["hi"], 1.5668, 1e-3)
    _near(V[1.0]["hi"], 1.36, 5e-3)
    a, b = V["lam1"]
    assert 0.07 < a < 0.09 and 0.07 < b < 0.09 and abs(a - b) < 0.008
    a, b = V["lam08"]
    assert abs(a) < 2e-3 and abs(b) < 2e-3
    _near(V["T08"], 11.905, 0.02)
    # Program 12c：δ = 1（程式右邊的 "- x"），所以畫的是圖 12.6 的混沌，不是圖 12.5；而且軸是 x(t−15)，不是 x(t−τ)
    pa = np.array([2.0, 10.0, 1.0])
    f = np.empty(1)
    _rhs(MG, 0.0, np.array([0.7]), np.array([[1.1]]), pa, f)
    _near(f[0], 2 * 1.1 / (1 + 1.1 ** 10) - 0.7, 1e-12)
    # 圖 12.7：δ = 0.3 雖是散點帶，其實是一個峰的週期解
    t, x = mg_run(0.3, T=1500.0, tail=500.0)
    assert len(distinct(maxima(t, x)[1], 2)) == 1
    # 第二法：方法線
    t, X = solve(MG, [2.0, 10.0, 0.8], [2.0], 1000.0, h=0.0025, hist=0.5)
    k = t > 990
    assert _traj_err(MG, [2.0, 10.0, 0.8], [2.0], t[k], X[k], 6.0, N=96) < 2e-3
    # 歷史函數不影響（圖 12.5）
    t2, x2 = mg_run(0.8, T=3000.0, tail=1000.0, hist=1.2)
    _near(float(x2.max()), V[0.8]["hi"], 1e-3)
    C = V["tau_cases"]
    assert C[1.2] == 1 and C[1.4] == 2


def _check_mg2():
    V = card_values("mg2")["mg2"]
    # 書上印的分母：範圍 0.015–0.62，λ > 0；圖 12.8 是 0.08–0.84，λ ≈ 0
    _near(V["book"]["lo"], 0.0153, 1e-3)
    _near(V["book"]["hi"], 0.6186, 2e-3)
    assert V["lam_book"] > 0.01
    _near(V["fix"]["lo"], 0.0777, 1e-3)
    _near(V["fix"]["hi"], 0.8391, 2e-3)
    assert abs(V["lam_fix"]) < 2e-4
    _near(V["f1"], 0.2080, 1e-3)
    _near(V["f2"], 0.0563, 1e-3)
    _near(V["fix"]["xs"], 1.4 ** 0.1 / 2, 1e-12)
    _near(V["B"], 2.4 * (1 - 9 * 1.4) / 2.4 ** 2, 1e-12)
    assert V["n_unstable"] >= 2
    # f1 − f2 也是譜線：兩個基頻的組合（擬週期的指紋）
    t, x = mg2_run(1.0, T=6000.0, tail=3000.0)
    f, S = spectrum(t, x, 1.0)
    p = spectral_peaks(f, S, 8)[0]
    assert np.min(np.abs(p - (V["f1"] - V["f2"]))) < 1e-3
    # 截面：一條閉曲線（連續），不是有限個點，也不是雲
    P = mg2_section()
    assert len(distinct(P[:, 0], 3)) > 100


def _check_ang():
    import sympy as sp
    V = card_values("ang")["ang"]
    # E = V/N 的鏈鎖律（V' = f3 N）：E' = f3 − αE(1 − N/(1+f1))
    N, E_, a, f1, f3 = sp.symbols("N E alpha f1 f3")
    Vv = E_ * N
    dN = a * N * (1 - N / (1 + f1))
    dE = sp.simplify((f3 * N) / N - Vv * dN / N ** 2)
    assert sp.simplify(dE - (f3 - a * E_ * (1 - N / (1 + f1)))) == 0
    assert V["book_diverges"]
    _near(V["a"]["N"][1], 2.87, 0.01)
    _near(V["a"]["E"][1], 2.554, 0.01)
    _near(V["a"]["P"][1], 1.142, 0.01)
    _near(V["per"], 753.98, 0.01)
    # 四個歷史函數一樣
    t, X = ang_run(1.0, 1.0, hist=(2.5, 1.0, 2.8))
    _near(float(X[t > 500, 2].max()), V["a"]["E"][1], 1e-2)
    # 第二法：步長減半
    t, X = ang_run(1.0, 1.0, h=0.005)
    _near(float(X[t > 500, 0].max()), V["a"]["N"][1], 1e-3)


def _check_lk():
    V = card_values("lk")["lk"]
    _near(V["ro"], 89.08, 0.01)
    _near(V["peak"], 56.19, 0.05)
    assert 0.0 < V["lo"] < 0.3 and 1.9 < V["hi"] < 2.6
    assert 0.0005 < V["lam"] < 0.01
    # 有噪音（Program 12d）範圍一樣
    t, E = lk_run(nu=1e-5)
    assert 1.8 < float(E.max()) < 2.9
    # 第二法：孤立雷射 κ = 0（沒有時滯）從 N = −0.05 出發，solve_ivp 量 N 的峰距＝弛豫週期（非線性，差 < 0.5%）
    from scipy.integrate import solve_ivp
    al, P, T = LK_P[0], LK_P[2], LK_P[3]
    g = lambda t, u: [0.5 * u[2] * (u[0] - al * u[1]), 0.5 * u[2] * (al * u[0] + u[1]), (P - u[2] - (1 + u[2]) * (u[0] ** 2 + u[1] ** 2)) / T]
    r = solve_ivp(g, (0.0, 3000.0), [1.0, 0.0, -0.05], rtol=1e-10, atol=1e-12, dense_output=True, max_step=0.5)
    tt = np.linspace(0.0, 3000.0, 300001)
    N = r.sol(tt)[2]
    pk = np.where((N[1:-1] > N[:-2]) & (N[1:-1] >= N[2:]))[0] + 1
    _near(float(np.diff(tt[pk])[:5].mean()) / V["ro"], 1.0, 0.005)


def _check_ikeda():
    V = card_values("ikeda")["ikeda"]
    _near(V["fixed"][0], 2.17694, 1e-4)
    _near(V["fixed"][1], 5.04508, 1e-4)
    _near(V["fixed"][2], 6.79303, 1e-4)
    _near(V["hopf1"], 0.64492, 1e-4)
    _near(V["hopf3"], 1.51100, 1e-4)
    _near(V["hopf1b"], 2.71143, 1e-4)
    for K, tc in ((V["K"][0], V["hopf1"]), (V["K"][2], V["hopf3"])):
        r = char_roots([[-1 / 0.8]], [[[K / 0.8]]], [tc], N=48)[0]
        _near(r.real, 0.0, 1e-8)
        assert char_roots([[-1 / 0.8]], [[[K / 0.8]]], [tc - 0.02], N=48)[0].real < 0
    # 中間的平衡點 K > 1：正實根，對所有 τ_C 都不穩定
    assert V["K"][1] > 1
    r = char_roots([[-1 / 0.8]], [[[V["K"][1] / 0.8]]], [5.0], N=48)[0]
    assert r.real > 0 and abs(r.imag) < 1e-9
    # 第一個 Hopf 超臨界：τ_C 稍大有小環、稍小回到平衡點（兩個方向的擾動一樣）
    for tc, ph, lo in ((0.66, 2.1769, 0.2), (1.53, 6.793, 0.05)):
        for dv in (0.02, -0.5):
            t, X = solve(IK, [2.0, 0.4, 0.8, 0.0], [tc], 3000.0, h=tc / 100.0, hist=ph + dv)
            k = t > 2500
            a = float(X[k, 0].max() - X[k, 0].min())
            assert lo < a < 0.7, (tc, a)
    t, X = solve(IK, [2.0, 0.4, 0.8, 0.0], [0.6], 800.0, h=0.006, hist=2.0)
    _near(float(X[-1, 0]), V["fixed"][0], 1e-6)
    # 圖 12.11
    assert V["lam7"] > 0.04
    assert V["lam40"] > 0.005 and abs(V["lam40h"]) < 1e-3
    assert V["map_lam"] < 0
    M = ikeda_map_cycle()
    assert float(M["closes"]) < 1e-6
    _near(V["map_lo"], 5.9539, 1e-3)
    _near(V["map_hi"], 7.1972, 1e-3)
    # 圖 12.11(b) 的平台：hist = 1 時 t ≤ 500 的前幾個平台
    t, x = ikeda_run(40.0, T=500.0, h=0.02)
    pl = [float(x[np.searchsorted(t, 20 + 40 * k)]) for k in range(6)]
    for a, b in zip(pl, (5.73, 6.72, 6.90, 6.61, 7.03, 6.36)):
        _near(a, b, 0.02)
    _near(4.0 * (1 + 0.8 * math.cos(1.0)), 5.7291, 1e-3)    # 第一個平台 = f(1)


def _check_bistab():
    V = card_values("bistab")["bistab"]
    _near(V["a"][0][1], 37.64, 0.01)
    _near(V["a"][1][1], 22.23, 0.01)
    _near(V["b"][0][1], 25.02, 0.01)
    _near(V["b"][1][1], 13.71, 0.01)
    # τ0 = 0 上下兩支穩定、中間不穩定（跟 |y| 的斜率一致）
    assert bistab_roots(25.0, 2.0, 8.0, 50.0, 0)[0].real < 0
    assert bistab_roots(3.0, 2.0, 8.0, 50.0, 0)[0].real < 0
    assert bistab_roots(10.0, 2.0, 8.0, 50.0, 0)[0].real > 0
    # 第二法：τ0 > τ_c 特徵根為正（Chebyshev），Newton 精修後還在
    tc = V["tc_up"]
    _near(tc, 0.219, 0.003)
    r = bistab_roots(25.0, 2.0, 8.0, 50.0, tc + 0.05)
    assert r[0].real > 0
    assert bistab_roots(25.0, 2.0, 8.0, 50.0, tc - 0.05)[0].real < 0


def _check_enso():
    V = card_values("enso")["enso"]
    _near(V["tau_H"], 2.06034, 1e-4)
    a = 3 * 0.7 - 2
    r = char_roots([[a]], [[[-0.7]]], [V["tau_H"]], N=48)[0]
    _near(r.real, 0.0, 1e-8)
    _near(abs(r.imag), V["om"], 1e-8)
    # 門檻依歷史函數而變：T = 0.1 是書上的 1.84；0.5 是 2.05
    _near(V["th01"], 1.84, 0.005)
    _near(V["th"][-1], 2.053, 0.005)
    assert all(np.diff(V["th"]) > 0)
    # 1.8 < 1.84：歷史 T = 1 也振盪（書上說這裡沒有振盪）
    _near(V["amp18"], 0.8628, 5e-3)
    t, x = enso_run(1.8, T=1500.0, hist=0.1)
    _near(float(x[-1]), V["T_star"], 1e-6)
    # 同一個 τ = 1.9 兩個吸引子；次臨界
    t, x = enso_run(1.9, T=1500.0, hist=0.5)
    _near(float(x[-1]), V["T_star"], 1e-6)
    t, x = enso_run(1.9, T=1500.0, hist=0.1)
    assert x[t > 1000].max() > 0.9 and x[t > 1000].min() < -0.9
    assert 1.74 < V["fold"] < 1.78
    # τ = 1.7 < fold：沒有環
    t, x = enso_run(1.7, T=1500.0, hist=1.0)
    assert abs(abs(float(x[-1])) - V["T_star"]) < 1e-6
    _near(V["amp5"], 1.2793, 2e-3)
    _near(V["per5"], 14.646, 0.02)
    # 第二法
    t, X = solve(EN, [0.7, 0.0], [5.0], 1000.0, h=0.0125, hist=0.1)
    k = t > 990
    assert _traj_err(EN, [0.7, 0.0], [5.0], t[k], X[k], 6.0, N=96) < 2e-4
    # 習題 12.7
    _near(V["Wc"], 0.2746, 0.003)
    t, x = enso_run(5.0, T=1500.0, W=0.2)
    assert x[t > 1000].max() - x[t > 1000].min() > 2
    t, x = enso_run(5.0, T=1500.0, W=0.3)
    assert x[t > 1000].max() - x[t > 1000].min() < 1e-3


def _check_nn():
    V = card_values("nn")["nn"]
    assert V["a"]["root"].real < -0.1
    _near(abs(V["a"]["alpha"][0]), 1.0, 1e-12)
    assert V["b"]["root"].real > 0.4 and V["c"]["root"].real > 0.05
    _near(V["b_amp"][0], 1.507, 2e-3)
    _near(V["b_amp"][1], 2.483, 2e-3)
    _near(V["c_amp"][0], 0.696, 2e-3)
    _near(V["c_amp"][1], 1.049, 2e-3)
    _near(V["c_per"], 8.748, 0.01)
    x, y = V["eq_d"]
    _near(x, 1.00913, 1e-4)
    _near(y, 1.40894, 1e-4)
    _near(V["i"]["hi"], x, 1e-6)
    _near(V["iii"]["lo"], -x, 1e-6)
    _near(V["ii"]["hi"], 1.4006, 1e-3)
    _near(V["ii"]["per"], 3.0807, 1e-3)
    # (d) 非零平衡點穩定（線性化：tanh'(x*)）
    A = np.array(NN_CASES["d"]).reshape(2, 2)
    Js = [A[:, [0]] @ np.array([[1 / math.cosh(x) ** 2, 0.0]]), A[:, [1]] @ np.array([[0.0, 1 / math.cosh(y) ** 2]])]
    assert char_roots(-np.eye(2), [Js[0] + Js[1]], [1.0], N=48)[0].real < 0
    # 原點：一個正實根（叉形）＋一對複根（Hopf）
    assert abs(V["d"]["root2"].imag) < 1e-9 and V["d"]["root2"].real > 0 and V["d"]["root"].real > 0
    _near(V["hopf_d"], 0.5650, 1e-3)
    r = char_roots([[-1.0]], [[[-1 - math.sqrt(6.0)]]], [V["hopf_d"]], N=48)[0]
    _near(r.real, 0.0, 1e-8)


def _check_osc_pend():
    # 習題 12.8 照印的參數無界：兩個步長一致、|ẋ| 一直長
    a = osc_growth(0.4, T=2.0)
    b = osc_growth(0.4, T=2.0, h=2e-5)
    _near(a, b, 1e-3 * a)
    assert osc_growth(0.4, T=3.5) > 400 and osc_growth(0.8, T=7.0) > 400
    # 習題 12.9：λ² − 1 + (c1 + c2 λ) e^{−λτ}：τ = 1/2 可穩定、c1 < 1 不行；τ² < 2 的窗（文獻：τ < √2）
    assert pend_root(1.45, 1.4, 0.5) < -0.5
    assert pend_root(0.9, 1.4, 0.5) > 0
    t, X = solve(PEND, [1.45, 1.4, 1.0], [0.5], 200.0, h=0.005, hist=[0.2, 0.0, 0.0, 0.0])
    assert abs(float(X[-1, 0])) < 1e-6
    t, X = solve(PEND, [0.8, 1.4, 1.0], [0.5], 200.0, h=0.005, hist=[0.2, 0.0, 0.0, 0.0])
    assert abs(float(X[-1, 2])) > 100


def verify_book_text():
    """對 ref\md 的文字核對 §5 裡「看字面」的幾條（書的 md 不在時回傳 None，例如 combkit 裡）。"""
    root = Path(__file__).resolve().parents[2] / "ref" / "md"
    if not (root / "12.5.md").exists():
        return None
    tx = "".join((root / f"12.{k}.md").read_text(encoding="utf-8") for k in (1, 2, 3, 4, 5, 6)).replace(" ", "").replace(chr(10), "")
    return dict(prog12c_fig="SeeFigure12.5(a)" in tx, prog12c_delta="/(1.0+pow(x(t-tau),p))-x'" in tx, prog12c_tau="'tau':2" in tx, prog12c_axis="x(t-15)" in tx,
                fig3="SolutionstotheDDE(12.4)" in tx, fig8="modelforequation(12.9)whenβ=2.4" in tx, fig9="angiogenesismodel(12.10)" in tx,
                exer4="=−μx(t)(1−x(t−τ1)−x(t−τ2))" in tx, mg2_den="(t−τ1)+βx(t−τ2))n" in tx,
                prog12d_noise="noise=" in tx, ref39="[39]" in tx, enso184="τw≈1.84" in tx)


def _check_numbers():
    """notes\plan_ch12.md §0 數字表裡，前面還沒 assert 的。"""
    V = card_values("steps", "ex2", "pp", "mg", "mg2", "ang", "lk", "ikeda", "bistab", "enso", "nn")
    S = V["steps"]
    assert S["x_at"][1] == 0.0
    _near(S["x_at"][2], -0.5, 1e-12)
    _near(S["x_at"][3], -1.0 / 6.0, 1e-12)
    _near(S["x_at"][4], 5.0 / 24.0, 1e-12)
    _near(S["x10"], 0.020241, 1e-5)
    assert S["deg10"] == 10
    E = V["ex2"]
    for k, v in (("e", 0.1969), ("t2", -0.0476), ("t", 0.0569), ("sin", 0.0506)):
        _near(E[k]["x5"], v, 1e-3)
    t, x = linear_run(0.3, T=30.0)
    assert x.min() > 0.0                      # τ < 1/e：單調
    t, x = linear_run(1.0, T=30.0)
    assert x.min() < -0.4 and abs(x[-1]) < 1e-3     # 振盪衰減
    t, x = linear_run(1.7, T=30.0)
    assert abs(x[t > 20]).max() > 2.0         # τ > π/2：發散
    P = V["pp"]
    _near(P["per1"], 7.695, 1e-3)
    _near(P["T1"], 8.915, 1e-3)
    assert 0.03 < P["lam13"] < 0.045 and 0.055 < P["lam15"] < 0.075
    D_ = pp_diagram()
    assert D_["tau"].size > 1000
    M = V["mg"]
    _near(M[0.8]["xs"], 1.04138, 1e-4)
    _near(M[0.8]["B"], -4.0, 1e-12)
    _near(M[1.0]["lo"], 0.329, 5e-3)
    assert M["tau_cases"][1.6] >= 5
    M2 = V["mg2"]
    assert M2["n_unstable"] == 5
    _near(V["ang"]["a"]["N"][0], 1.00, 0.01)
    _near(V["ang"]["a"]["P"][0], 0.950, 0.005)
    _near(V["ang"]["a"]["E"][0], 0.033, 0.005)
    I = V["ikeda"]
    _near(I["hopf3b"], 5.70125, 1e-4)
    _near(I["sine"]["lo"], 1.724, 2e-3)
    _near(I["sine"]["hi"], 2.724, 2e-3)
    _near(I["sine"]["per"], 2.2186, 1e-3)
    _near(I["K"][0], -2.6299, 1e-3)
    _near(I["K"][1], 3.0245, 1e-3)
    _near(I["K"][2], -1.5617, 1e-3)
    B = V["bistab"]
    _near(B["y_up"], 35.51, 0.01)
    _near(B["y_lo"], 27.36, 0.01)
    _near(B["tc_lo"], 0.286, 0.003)
    N = V["enso"]
    _near(N["T_star"], math.sqrt(0.3), 1e-12)
    _near(N["T_H"], 9.069, 1e-3)
    _near(N["W_sn"], 0.06325, 1e-4)
    assert 0.8 < N["fold_amp"] < 0.83
    _near(N["fold"], 1.76, 0.003)
    for c, v in zip(N["th"], (1.810, 1.820, 1.838, 1.890, 1.950, 2.053)):
        _near(c, v, 0.003)
    assert all(abs(a - b) < 1e-9 for a, b in zip(N["cs"], (0.01, 0.05, 0.1, 0.2, 0.3, 0.5)))
    # §5、§6 的補充
    for de, lo, hi in ((0.3, -0.005, 0.005), (0.9, 0.03, 0.09), (1.2, -0.005, 0.005)):
        assert lo < mg_lam(de)[0] < hi, de                  # 圖 12.7：點雲不是混沌；混沌約在 0.85–1.1
    for nn_ in (1.0, 3.0, 4.0):
        t, X = ang_run(1.0, 1.0, n=nn_)
        assert abs(float(X[t > 500, 0].max()) - 2.87) > 0.5    # 只有 n = 2 重現圖 12.9(a)
    t, x = ikeda_run(40.0, T=3000.0, h=0.02, hist=6.0)
    assert float(x[t > 2000].min()) > 5.5 and float(x[t > 2000].max()) < 7.3    # 留在上面的平台
    assert osc_growth(1.2, T=10.2) > 300
    assert pend_root(1.002, 1.33, 1.3) < 0                   # τ < √2：窗 τ < c2 < (1 + τ²/2)/τ
    assert min(pend_root(c1, c2, 1.45) for c1 in (1.001, 1.01, 1.05) for c2 in (1.40, 1.42, 1.44, 1.46, 1.48)) > 0
    tx = verify_book_text()
    if tx is not None:
        assert all(tx.values()), [k for k, v in tx.items() if not v]


def check():
    t0 = time.time()
    for f in (_check_steps, _check_roots, _check_logi, _check_exer, _check_pp, _check_mg, _check_mg2, _check_ang, _check_lk, _check_ikeda, _check_bistab, _check_enso, _check_nn, _check_osc_pend, _check_numbers):
        t1 = time.time()
        f()
        print(f"  {f.__name__[7:]} 通過（{time.time() - t1:.1f} 秒）")
    print(f"ds_delay 全部驗證通過（{time.time() - t0:.1f} 秒，numba={HAVE_NUMBA}）")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
