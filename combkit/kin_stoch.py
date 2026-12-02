# 由 combkit/tools/sync_from_tong_kinetic.py 從 tong_kinetic 專案的 codes/utils/kin_stoch.py 複製；請改 tong_kinetic 那份再同步。
"""
kin_stoch.py —— Tong《Kinetic Theory》第 3 章（Stochastic Processes）的數學（純 Python，不 import manim）。
第一輪 §3.1（Langevin 方程、白雜訊、OU 速度、Einstein 關係、雜訊的機率分佈、場）；第二輪 §3.2（Fokker–Planck、逃逸、Kramers 方程、路徑積分、Itô／Stratonovich）在本檔後半。

符號照 Tong：m x'' = -γ x' - ∇V + f，γ 是「力的係數」（kg/s），速度記憶時間 tau_v = m/γ；
<f_i(t1) f_j(t2)> = 2 D γ^2 δ_ij δ(t1 - t2)；Einstein D = k_B T/γ。全章三維：<x^2> = 6 D t（每個分量 2 D t）。

主例（書外數字；Tong 第 3 章沒有數字例子）
    BEAD_WATER                        20 °C 水中直徑 1 μm 聚苯乙烯小球（a = 0.5 μm、ρ = 1050；η = 1.002e-3、ρ_水 = 998.2）
    BEAD_AR                           第 2 章 300 K 氬氣中直徑 3 μm 二氧化矽小球（η 用第 2 章實測 2.27e-5；Kn = l/a = 0.075，Stokes 只當估計）
    PERRIN                            Perrin 的藤黃小球（a ≈ 0.212 μm、ρ ≈ 1194，常見文獻約值）
    bead(p)                           dict：gam = 6πηa、m、D、tau_v、vth（每分量 sqrt(kT/m)）、rms_1s、rms_1min（三維 sqrt(6Dt)）、
                                      mobility = 1/γ、v_sed（Δm g/γ）、l_sed（k_B T/(Δm g)）、kick = Dγ^2、Dgam = Dγ（= k_B T）、
                                      NA_from_D（由 D 反推 k_B = Dγ/T、N_A = R/k_B）、hits_per_s（水分子撞擊次數的理想氣體通量估計 n<v>πa^2，只當數量級）
    summary_a()                       三顆小球的 bead() ＋ 交接比值表、光鑷數字（κ = 1 pN/μm：sqrt(kT/κ)、γ/κ）
Langevin（§3.1.1–3.1.2）
    msd_ou(t, D, tau, v0=None)        每分量 <(x - x0)^2>：v0=None 為平衡初速 2D[t - τ(1 - e^{-t/τ})]；
                                      給定 v0 為 v0^2 τ^2 (1-e^{-t/τ})^2 + 2D[t - 2τ(1-e^{-t/τ}) + τ/2 (1-e^{-2t/τ})]
    msd_ou_quad(t, D, tau)            第二法：2∫_0^t (t-s) C(s) ds，C(s) = (D/τ) e^{-s/τ}（速度相關函數）
    vel_corr(t1, t2, D, tau, v0)      <v(t1) v(t2)>（t2 ≥ t1，每分量，書 57）
    ou_paths(n, nsteps, dt, D, tau, seed, v0=None)
                                      精確 OU 一步更新（位置、速度聯合高斯）；回傳 (t, x, v)，形狀 (nsteps+1, n)
    brownian_paths(n, nsteps, dt, D, seed)
                                      過阻尼（m = 0）：x 的增量 N(0, 2D dt)
    msd_sim(x)                        樣本 <(x - x0)^2>
白雜訊與泛函（§3.1.4）
    white_noise(n, dt, D=1, gam=1, seed=0)
                                      每格 N(0, 2Dγ^2/dt)：Δt 越小越尖
    gauss_moment(k)                   標準高斯的 <z^k> = (k-1)!!（偶數）、0（奇數）＝Wick 配對數
    wick_pairings(k)                  k 個點的配對清單（k = 4 時 3 種）
    noise_moments(N=10**6, seed=0)    樣本 <f^3>/σ^3、<f^4>/σ^4、四點 <f1 f2 f3 f4>（兩兩相等時）
    Z_discrete(J, dt, D=1, gam=1)     exp(Dγ^2 Σ J^2 dt)（書 61 的 Z[J]，離散化）；第二法 Z_mc（樣本平均 e^{Σ J f dt}）
場的雜訊（§3.1.5，書外模擬）
    ew_sim(L=128, nsteps=4000, dt=0.05, seed=0, n_rep=200)
                                      一維 Edwards–Wilkinson ∂_t h = ∇^2 h + sqrt(2) η（週期 L 格，200 個複本平均），回傳 (t, w^2, 第 0 個複本每 40 步的 h)
    ew_width2(L, t, dt=None)          第二法：Fourier 模加總 (1/L)Σ_{q≠0}(1 - e^{-2λ_q t})/λ_q，λ_q = 2 - 2cos q；給 dt 時用 Euler 的精確離散版
二維硬球中的重粒子（K301；書外；Sage 未對照，第二法：等分配 2k_BT/M，扣掉總動量 = 0 的束縛）
    tracer_sim(seed=1, N=40, M=25.0, tmax=60.0, ...)
                                      一顆質量 M、直徑 0.16 的大圓盤＋N 顆質量 1、直徑 0.03 的小圓盤，週期 L = 1；大圓盤從靜止出發。
                                      dict：t、X（大圓盤未折疊位置）、V2（大圓盤 |V|^2）、snaps（動畫用位置）、kT（小圓盤 m<v^2>/2）、events
    tracer_equipartition(n_seeds=10)  t ∈ [10, 60] 的 M<V^2>/(2kT) 平均 ± 標準誤（10 個種子）
    tracer_predicted(N=40, M=25)      總動量固定為 0 的小盒子：(1 - M/M_tot)/(1 - 1/M_tot) = 0.625（M_tot = 65；無窮大的池子才是 1）

第二輪 §3.2（Fokker–Planck；無因次單位 γ = κ = 1，D = k_BT/γ）
    heat_kernel(x, t, D, dim)         (3.18)（= kin_bump.diffusion_kernel）；heat_moments(t)：每分量 <x^4>/<x^2>^2 = 3、三維 5/3（quad）
    km_moments(V', dt) / km_sample    Kramers–Moyal 一步：<δx>/dt = -V'/γ、<δx^2>/(2D dt) → 1、<δx^4>/dt = 1.321、0.1212、0.01201（dt = 0.1、0.01、0.001）→ 0；第二法抽樣
    fp_operator / fp_evolve(V', x_edges, P0, t)
                                      (3.28) 一維有限體積（Scharfetter–Gummel、零流量邊界、expm_multiply）；第二法
    fp_spectrum_fd() / schrod_spectrum_fd()
                                      FP 算子與 -D∂^2 + U 的前 4 個特徵值 → 0、1、2、3（= nλ）
    mehler_trap(x, t, x0)             光鑷的 FP 解（平均 x0 e^{-λt}、變異數 (D/λ)(1 - e^{-2λt})）
    trap_numbers()                    主例 κ = 1 pN/μm：單位 63.6 nm、9.44 ms；x0 = 200 nm：t = γ/κ 時平均 73.6、寬 59.2 nm；t = 3γ/κ 時 9.96、63.5 nm
    sediment(p)                       沉降大氣 e^{-z/l}：水中小球 l = 15.2 μm、l^2/D = 540 s；Perrin 52.7 μm、45.8 分鐘
    V_cubic、kramers_rate(kT)、mfpt_exact(kT)（scipy）、mfpt_mp（mpmath）、escape_sim（2000 條 Langevin）、escape_table()、escape_paths（畫圖用 12 條軌跡，跳出後 NaN）
                                      V = x^2/2 - x^3/3：kT = 0.1、0.05、0.025 的率 0.02653、0.0051、1.924e-4 對 Kramers 0.03006、0.005678、2.025e-4（比 1.133、1.113、1.052）；
                                      kT = 0.1：MFPT 37.69，模擬平均 37.31
    velocity_kernel(v, t, v0)         (3.35) 的解：v0 = 3、t = τ_v ⇒ 中心 1.104、寬 0.930
    underdamped_cloud(γ)              Kramers 方程 (3.36) 的粒子法（BAOAB，m = k_BT = κ = 1，x0 = 2，t ≤ 20，每 0.2 一格）；mean_x_exact 對 mean_x_smol（γ = 5 時 t = 5：0.7365 對 0.7358）
    U_harm、osc_kernel、path_prefactor_check(x, x0, t, sign)
                                      (3.43) 的 U；虛時間諧振子傳播子；e^{-ΔV/2γD}×傳播子 = Mehler（書 77 的 + 號不等）
    jacobian_slices(N, θ0)            離散 det(1 + A^{-1}B)：θ0 = 0、½、1 ⇒ 1、1.6289→1.6485、2.5937→2.7169（N = 10→1000；κT/γ = 1）
    b_mult、stationary_is(kind)、stationary_stats(kind)、ito_strat_sim()
                                      γx' = -κx + sqrt(1+x^2) f，D = ¼：Itô ⟨x^2⟩ = 1/3、P(|x|<1) = 0.924；Stratonovich 1/2、0.884；書 78 照印（γ = κ = 2）1、0.818；
                                      同一組亂數的 Euler–Maruyama／Heun：0.927、0.886
    summary_b()                       上述數字的 dict（trap、sed_W、sed_P、escape、jac、ito、strat、book2、vk）

check()：每個數字至少兩種算法（第二輪在 check_b）；讀 codes/sage_check/kin_stoch_sage.json 與 SageMath 對照。
"""
import math
from functools import lru_cache
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy import integrate

try:
    from . import kin_bump as KB_                                  # combkit 套件
except ImportError:
    try:
        from utils import kin_bump as KB_
    except ImportError:
        import kin_bump as KB_

KB = KB_.KB
R_GAS = 8.314462618                                                # J/(mol K)
G = 9.80665
NA_TRUE = 6.02214076e23

BEAD_WATER = {"a": 0.5e-6, "rho": 1050.0, "eta": 1.002e-3, "T": 293.15, "rho_f": 998.2, "medium": "water"}
BEAD_AR = {"a": 1.5e-6, "rho": 2000.0, "eta": KB_.REAL["Ar"]["eta"], "T": 300.0, "rho_f": 1.623, "medium": "argon"}
PERRIN = {"a": 0.212e-6, "rho": 1194.0, "eta": 1.0e-3, "T": 293.0, "rho_f": 998.0, "medium": "water"}
TRAP_KAPPA = 1e-6                                                  # 1 pN/μm


def bead(p):
    a, rho, eta, T, rf = p["a"], p["rho"], p["eta"], p["T"], p["rho_f"]
    gam = 6 * math.pi * eta * a
    vol = 4 / 3 * math.pi * a ** 3
    m = vol * rho
    D = KB * T / gam
    dm = vol * (rho - rf)
    out = {"gam": gam, "m": m, "D": D, "tau_v": m / gam, "vth": math.sqrt(KB * T / m),
           "rms_1s": math.sqrt(6 * D * 1.0), "rms_1min": math.sqrt(6 * D * 60.0),
           "mobility": 1 / gam, "v_sed": dm * G / gam, "l_sed": KB * T / (dm * G),
           "kick": D * gam ** 2, "Dgam": D * gam}
    kB_back = D * gam / T
    out["NA_from_D"] = R_GAS / kB_back
    if p["medium"] == "water":                                     # 理想氣體通量的數量級估計
        nw = 998.2 / (18.015e-3) * NA_TRUE
        vbar = math.sqrt(8 * KB * T / (math.pi * 18.015 * KB_.AMU))
        out["hits_per_s"] = nw * vbar * math.pi * a ** 2
    return out


@lru_cache(maxsize=None)
def _summary_a():
    W, A, P = bead(BEAD_WATER), bead(BEAD_AR), bead(PERRIN)
    S = {"W": W, "A": A, "P": P}
    S["Kn_Ar"] = 1.126e-7 / BEAD_AR["a"]
    S["trap_sd"] = math.sqrt(KB * BEAD_WATER["T"] / TRAP_KAPPA)
    S["trap_relax"] = W["gam"] / TRAP_KAPPA
    S["kT_W"] = KB * BEAD_WATER["T"]
    S["ratios"] = {s: msd_ou(s, 1.0, 1.0) / (2 * s) for s in (0.1, 1.0, 10.0, 100.0)}
    S["tau_ratio_Ar_W"] = A["tau_v"] / W["tau_v"]
    return S


def summary_a():
    return _summary_a()


# ---------------------------------------------------------------- Langevin
def msd_ou(t, D, tau, v0=None):
    t = np.asarray(t, dtype=float)
    e1 = -np.expm1(-t / tau)
    if v0 is None:
        return 2 * D * (t - tau * e1)
    e2 = -np.expm1(-2 * t / tau)
    return v0 ** 2 * tau ** 2 * e1 ** 2 + 2 * D * (t - 2 * tau * e1 + tau / 2 * e2)


def msd_ou_quad(t, D, tau):
    return 2 * integrate.quad(lambda s: (t - s) * (D / tau) * math.exp(-s / tau), 0, t, limit=200)[0]


def vel_corr(t1, t2, D, tau, v0=0.0):
    return v0 ** 2 * math.exp(-(t1 + t2) / tau) + D / tau * (math.exp(-(t2 - t1) / tau) - math.exp(-(t1 + t2) / tau))


def ou_paths(n, nsteps, dt, D, tau, seed=0, v0=None):
    rng = np.random.default_rng(seed)
    s2 = D / tau                                                   # 平衡速度變異數（每分量）kT/m
    a = math.exp(-dt / tau)
    var_v = s2 * (1 - a * a)
    var_x = 2 * D * (dt - 2 * tau * (1 - a) + tau / 2 * (1 - a * a))
    cov = D * (1 - a) ** 2
    C = np.linalg.cholesky(np.array([[var_x, cov], [cov, var_v]]))
    x = np.zeros((nsteps + 1, n))
    v = np.zeros((nsteps + 1, n))
    v[0] = rng.normal(0, math.sqrt(s2), n) if v0 is None else v0
    for k in range(nsteps):
        z = C @ rng.normal(size=(2, n))
        x[k + 1] = x[k] + tau * (1 - a) * v[k] + z[0]
        v[k + 1] = a * v[k] + z[1]
    return np.arange(nsteps + 1) * dt, x, v


def brownian_paths(n, nsteps, dt, D, seed=0):
    rng = np.random.default_rng(seed)
    x = np.zeros((nsteps + 1, n))
    x[1:] = np.cumsum(rng.normal(0, math.sqrt(2 * D * dt), (nsteps, n)), axis=0)
    return np.arange(nsteps + 1) * dt, x


def msd_sim(x):
    return np.mean((x - x[0]) ** 2, axis=1)


# ---------------------------------------------------------------- 白雜訊
def white_noise(n, dt, D=1.0, gam=1.0, seed=0):
    return np.random.default_rng(seed).normal(0, math.sqrt(2 * D * gam ** 2 / dt), n)


def gauss_moment(k):
    return 0 if k % 2 else math.prod(range(k - 1, 0, -2))


def wick_pairings(k):
    pts = list(range(k))

    def rec(rest):
        if not rest:
            return [[]]
        a, out = rest[0], []
        for b in rest[1:]:
            r2 = [c for c in rest[1:] if c != b]
            out += [[(a, b)] + p for p in rec(r2)]
        return out
    return rec(pts)


@lru_cache(maxsize=None)
def noise_moments(N=1000000, seed=0):
    f = np.random.default_rng(seed).normal(size=N)
    s = f.std()
    return {"m3": float(np.mean(f ** 3) / s ** 3), "m4": float(np.mean(f ** 4) / s ** 4), "m2": float(np.mean(f ** 2))}


def Z_discrete(J, dt, D=1.0, gam=1.0):
    J = np.asarray(J, dtype=float)
    return math.exp(D * gam ** 2 * float(np.sum(J * J)) * dt)


def Z_mc(J, dt, D=1.0, gam=1.0, N=200000, seed=0):
    J = np.asarray(J, dtype=float)
    f = np.random.default_rng(seed).normal(0, math.sqrt(2 * D * gam ** 2 / dt), (N, len(J)))
    return float(np.mean(np.exp(f @ J * dt)))


# ---------------------------------------------------------------- Edwards–Wilkinson
@lru_cache(maxsize=None)
def ew_sim(L=128, nsteps=4000, dt=0.05, seed=0, n_rep=200, keep=0):
    rng = np.random.default_rng(seed)
    h = np.zeros((n_rep, L))
    w2 = np.zeros(nsteps + 1)
    snaps = [h[keep].copy()]
    for k in range(nsteps):
        lap = np.roll(h, 1, axis=1) - 2 * h + np.roll(h, -1, axis=1)
        h = h + dt * lap + math.sqrt(2 * dt) * rng.normal(size=h.shape)
        w2[k + 1] = np.mean((h - h.mean(axis=1, keepdims=True)) ** 2)
        if (k + 1) % 40 == 0:
            snaps.append(h[keep].copy())
    return np.arange(nsteps + 1) * dt, w2, tuple(snaps)


def ew_width2(L, t, dt=None):
    q = 2 * math.pi * np.arange(1, L) / L
    lam = 2 - 2 * np.cos(q)
    if dt is None:
        return float(np.sum(-np.expm1(-2 * lam * t) / lam) / L)
    n = round(t / dt)
    r = (1 - lam * dt) ** 2
    return float(np.sum(2 * dt * (1 - r ** n) / (1 - r)) / L)


# ---------------------------------------------------------------- 二維硬球中的重粒子
@lru_cache(maxsize=None)
def tracer_sim(seed=1, N=40, M=25.0, tmax=60.0, L=1.0, d=0.03, Dbig=0.16, dt_grid=0.1, snap_until=20.0):
    rng = np.random.default_rng(seed)
    n = N + 1
    diam = np.r_[Dbig, np.full(N, d)]
    mass = np.r_[M, np.ones(N)]
    mi = lambda r: r - L * np.round(r / L)
    pos = [np.array([0.5, 0.5])]
    while len(pos) < n:
        p = rng.uniform(0, L, 2)
        k = len(pos)
        if all(np.linalg.norm(mi(p - q)) > 1.05 * (diam[k] + diam[j]) / 2 for j, q in enumerate(pos)):
            pos.append(p)
    x = np.array(pos)
    th = rng.uniform(0, 2 * math.pi, N)
    v = np.zeros((n, 2))
    v[1:] = np.c_[np.cos(th), np.sin(th)]
    v[1:] -= v[1:].mean(axis=0)
    v[1:] *= math.sqrt(1.0 / np.mean(np.sum(v[1:] ** 2, axis=1)))
    xu = x.copy()
    iu, ju = np.triu_indices(n, 1)
    sig = (diam[iu] + diam[ju]) / 2
    t, events = 0.0, 0
    grid = np.arange(0, tmax + 1e-12, dt_grid)
    gX, gV2, snaps, gk = [], [], [], 0
    E0 = 0.5 * float(np.sum(mass[:, None] * v * v))
    while gk < len(grid):
        dr = mi(x[ju] - x[iu])
        dv = v[ju] - v[iu]
        b = np.sum(dr * dv, axis=1)
        vv = np.sum(dv * dv, axis=1)
        rr = np.sum(dr * dr, axis=1)
        disc = b * b - vv * (rr - sig ** 2)
        ok = (b < 0) & (disc > 0) & (vv > 0)
        tc = np.full(len(b), np.inf)
        tc[ok] = (-b[ok] - np.sqrt(disc[ok])) / vv[ok]
        k = int(np.argmin(tc))
        vmax = 2 * float(np.max(np.linalg.norm(v, axis=1)))
        horizon = (L / 2 - Dbig) / vmax
        step = min(max(tc[k], 0.0), horizon)
        while gk < len(grid) and grid[gk] <= t + step:
            h = grid[gk] - t
            gX.append(xu[0] + v[0] * h)
            gV2.append(float(v[0] @ v[0]))
            if grid[gk] <= snap_until + 1e-9:
                snaps.append((x + v * h) % L)
            gk += 1
        x = (x + v * step) % L
        xu = xu + v * step
        t += step
        if tc[k] <= horizon:
            i, j = iu[k], ju[k]
            nvec = mi(x[j] - x[i])
            nvec /= np.linalg.norm(nvec)
            dvn = float((v[j] - v[i]) @ nvec)
            Jimp = 2 * mass[i] * mass[j] / (mass[i] + mass[j]) * dvn
            v[i] += Jimp / mass[i] * nvec
            v[j] -= Jimp / mass[j] * nvec
            events += 1
    kT = float(np.mean(np.sum(v[1:] ** 2, axis=1))) / 2            # 小圓盤：m<v^2>/2 = kT（二維）
    E1 = 0.5 * float(np.sum(mass[:, None] * v * v))
    return {"t": grid, "X": np.array(gX), "V2": np.array(gV2), "snaps": snaps, "kT": kT, "events": events,
            "E_err": abs(E1 / E0 - 1), "diam": diam, "M": M, "L": L}


def tracer_predicted(N=40, M=25.0):
    Mt = M + N
    return (1 - M / Mt) / (1 - 1 / Mt)


@lru_cache(maxsize=None)
def tracer_equipartition(n_seeds=10):
    vals = []
    for s in range(1, n_seeds + 1):
        r = tracer_sim(seed=s)
        sel = r["t"] >= 10.0
        vals.append(r["M"] * float(np.mean(r["V2"][sel])) / (2 * r["kT"]))
    return float(np.mean(vals)), float(np.std(vals) / math.sqrt(len(vals)))


# ================================================================ 第二輪 §3.2（Fokker–Planck）
# 無因次單位：γ = 1、κ = 1（位能 V = κx^2/2 時長度單位 sqrt(k_BT/κ)、時間單位 γ/κ）；D = k_BT/γ。

# ---------------------------------------------------------------- 擴散方程與 Kramers–Moyal（§3.2.1–3.2.2）
def heat_kernel(x, t, D=1.0, dim=1):
    return KB_.diffusion_kernel(x, t, D, dim)


def heat_moments(t, D=1.0):
    """熱核 (3.18) 的動差：每分量 <x^2> = 2Dt、<x^4> = 12 D^2 t^2（= 3<x^2>^2）；三維 <|x|^4>/<|x|^2>^2 = 5/3。第二法 quad。"""
    x2 = integrate.quad(lambda x: x * x * heat_kernel(x, t, D), -np.inf, np.inf)[0]
    x4 = integrate.quad(lambda x: x ** 4 * heat_kernel(x, t, D), -np.inf, np.inf)[0]
    r2 = integrate.quad(lambda r: 4 * math.pi * r ** 4 * heat_kernel(r, t, D, 3), 0, np.inf)[0]
    r4 = integrate.quad(lambda r: 4 * math.pi * r ** 6 * heat_kernel(r, t, D, 3), 0, np.inf)[0]
    return {"x2": x2, "x4": x4, "ratio1": x4 / x2 ** 2, "ratio3": r4 / r2 ** 2}


def km_moments(Vp, dt, gamma=1.0, D=1.0):
    """一步 δx ~ N(-V' dt/γ, 2D dt) 的前四個原點動差（解析）：<δx>/dt、<δx^2>/(2D dt)、<δx^4>/dt（→ 0）。"""
    mu, s2 = -Vp * dt / gamma, 2 * D * dt
    m2 = mu * mu + s2
    m4 = mu ** 4 + 6 * mu * mu * s2 + 3 * s2 * s2
    return {"m1_dt": mu / dt, "m2_2Ddt": m2 / (2 * D * dt), "m4_dt": m4 / dt}


def km_sample(Vp, dt, gamma=1.0, D=1.0, n=10 ** 6, seed=0):
    """第二法：抽 n 個一步位移（Langevin 的 Euler 一步）。"""
    dx = -Vp * dt / gamma + math.sqrt(2 * D * dt) * np.random.default_rng(seed).normal(size=n)
    return {"m1_dt": float(np.mean(dx)) / dt, "m2_2Ddt": float(np.mean(dx * dx)) / (2 * D * dt), "m4_dt": float(np.mean(dx ** 4)) / dt}


# ---------------------------------------------------------------- 有限體積 FP 解（第二法）
def fp_operator(Vp, x_edges, gamma=1.0, D=1.0):
    """(3.28) 一維的有限體積離散（Scharfetter–Gummel 通量，零流量邊界）：dP/dt = A P（P 是格點機率，Σ P = 1）。"""
    from scipy import sparse
    xe = np.asarray(x_edges, float)
    h = xe[1] - xe[0]
    n = len(xe) - 1
    xm = xe[1:-1]                                                   # 內部界面
    pe = -np.asarray([Vp(z) for z in xm]) * h / (gamma * D)        # Péclet 數（漂移 = -V'/γ）
    B = lambda z: np.where(np.abs(z) < 1e-12, 1.0, z / np.expm1(np.where(np.abs(z) < 1e-12, 1.0, z)))
    # 從 i 流到 i+1 的通量 = (D/h^2)[B(-pe) P_i - B(pe) P_{i+1}]（P 是格點機率）
    a_fwd = D / h ** 2 * B(-pe)
    a_bwd = D / h ** 2 * B(pe)
    main = np.zeros(n)
    main[:-1] -= a_fwd
    main[1:] -= a_bwd
    A = sparse.diags([main, a_bwd, a_fwd], [0, 1, -1], format="csc")
    return A


def fp_evolve(Vp, x_edges, P0, t, gamma=1.0, D=1.0):
    from scipy.sparse.linalg import expm_multiply
    return expm_multiply(fp_operator(Vp, x_edges, gamma, D) * t, np.asarray(P0, float))


def fp_spectrum_fd(kappa=1.0, gamma=1.0, D=1.0, L=8.0, n=800, k=4):
    """第二法：FP 算子（諧振位能）的前 k 個特徵值 → 0、λ、2λ…（λ = κ/γ）。"""
    xe = np.linspace(-L, L, n + 1)
    A = fp_operator(lambda z: kappa * z, xe, gamma, D).toarray()
    ev = np.sort(np.linalg.eigvals(-A).real)
    return ev[:k]


# ---------------------------------------------------------------- 光鑷（Mehler 核）與沉降
def mehler_trap(x, t, x0, kappa=1.0, gamma=1.0, D=1.0):
    """(3.28) 在 V = κx^2/2 的解：平均 x0 e^{-λt}、變異數 (D/λ)(1 - e^{-2λt})，λ = κ/γ。"""
    lam = kappa / gamma
    m = x0 * math.exp(-lam * t)
    v = D / lam * (-math.expm1(-2 * lam * t))
    x = np.asarray(x, float)
    return np.exp(-(x - m) ** 2 / (2 * v)) / math.sqrt(2 * math.pi * v)


def trap_numbers(x0_nm=200.0):
    """主例光鑷 κ = 1 pN/μm：長度單位 63.6 nm、時間單位 9.44 ms；x0 = 200 nm 在 t = γ/κ 時的平均與標準差（nm）。"""
    S = summary_a()
    u, tu = S["trap_sd"] * 1e9, S["trap_relax"]
    return {"unit_nm": u, "unit_ms": tu * 1e3, "x0_u": x0_nm / u,
            "mean_1": x0_nm * math.exp(-1), "sd_1": u * math.sqrt(-math.expm1(-2)),
            "mean_3": x0_nm * math.exp(-3), "sd_3": u * math.sqrt(-math.expm1(-6))}


def sediment(p=None):
    """沉降大氣：穩態 e^{-z/l}，l = k_BT/(Δm g)；平衡時間尺度 l^2/D（秒）。"""
    b = bead(p or BEAD_WATER)
    return {"l": b["l_sed"], "t_eq": b["l_sed"] ** 2 / b["D"], "half_height": b["l_sed"] * math.log(2)}


# ---------------------------------------------------------------- 逃逸（Kramers，§3.2.2 後半）
def V_cubic(x):
    return x * x / 2 - x ** 3 / 3


def kramers_rate(kT, gamma=1.0):
    """V = x^2/2 - x^3/3：谷 0、峰 1、障高 1/6、V''(0) = 1、|V''(1)| = 1 ⇒ r = ω_min ω_max/(2πγ) e^{-ΔV/kT}。"""
    return 1 / (2 * math.pi * gamma) * math.exp(-(1 / 6) / kT)


@lru_cache(maxsize=None)
def mfpt_exact(kT, x_star=2.0, x0=0.0, gamma=1.0):
    """平均首達時間（從 x0 到吸收點 x_star，左邊反射）：(γ/kT) ∫_{x0}^{x*} dy e^{V(y)/kT} ∫_{-∞}^{y} e^{-V(z)/kT} dz。"""
    inner = lambda y: integrate.quad(lambda z: math.exp(-V_cubic(z) / kT), -6, y, limit=200)[0]
    return gamma / kT * integrate.quad(lambda y: math.exp(V_cubic(y) / kT) * inner(y), x0, x_star, limit=200)[0]


def mfpt_mp(kT, x_star=2.0, x0=0.0):
    """第二法：mpmath 的二重積分。"""
    import mpmath as mp
    mp.mp.dps = 20
    inner = lambda y: mp.quad(lambda z: mp.e ** (-V_cubic(z) / kT), [-6, 0, y])
    return float(mp.quad(lambda y: mp.e ** (V_cubic(y) / kT) * inner(y), [x0, 1, x_star]) / kT)


@lru_cache(maxsize=None)
def escape_sim(kT=0.1, n=2000, dt=0.01, seed=0, x_star=2.0, tmax=600.0):
    """第三法：n 條過阻尼 Langevin（γ = 1）從谷底出發，首次到 x_star 的時間（秒數無因次）。"""
    rng = np.random.default_rng(seed)
    x = np.zeros(n)
    t_hit = np.full(n, np.nan)
    alive = np.ones(n, bool)
    s = math.sqrt(2 * kT * dt)
    k = 0
    while alive.any() and k * dt < tmax:
        xa = x[alive]
        xa = xa - (xa - xa * xa) * dt + s * rng.normal(size=xa.size)
        x[alive] = xa
        k += 1
        hit = alive & (x >= x_star)
        t_hit[hit] = k * dt
        alive &= ~hit
    return t_hit


@lru_cache(maxsize=None)
def escape_paths(kT=0.1, n=12, dt=0.02, seed=3, x_star=2.0, tmax=150.0, every=5):
    """畫圖用：n 條過阻尼 Langevin 軌跡（每 every 步存一點），到 x_star 之後為 NaN。回傳 (t, X)，X 形狀 (格數, n)。"""
    rng = np.random.default_rng(seed)
    x = np.zeros(n)
    done = np.zeros(n, bool)
    s = math.sqrt(2 * kT * dt)
    ts, Xs = [0.0], [x.copy()]
    for k in range(1, int(round(tmax / dt)) + 1):
        x = np.where(done, np.nan, x - (x - x * x) * dt + s * rng.normal(size=n))
        done |= np.nan_to_num(x, nan=x_star) >= x_star
        if k % every == 0:
            ts.append(k * dt)
            Xs.append(np.where(done, np.nan, x))
    return np.array(ts), np.array(Xs)


def escape_table():
    rows = []
    for kT in (0.1, 0.05, 0.025):
        T = mfpt_exact(kT)
        rows.append({"kT": kT, "rate": 1 / T, "kramers": kramers_rate(kT), "ratio": kramers_rate(kT) * T})
    return rows


# ---------------------------------------------------------------- 速度擴散與 Kramers 方程（§3.2.3）
def velocity_kernel(v, t, v0):
    """(3.35) 的解（一維，單位 sqrt(k_BT/m)、τ_v）：平均 v0 e^{-t}、變異數 1 - e^{-2t}。"""
    m, s2 = v0 * math.exp(-t), -math.expm1(-2 * t)
    v = np.asarray(v, float)
    return np.exp(-(v - m) ** 2 / (2 * s2)) / math.sqrt(2 * math.pi * s2)


@lru_cache(maxsize=None)
def underdamped_cloud(gamma, n=2000, dt=0.005, tmax=20.0, x0=2.0, v0=0.0, seed=0, every=40):
    """Kramers 方程 (3.36) 的粒子法（m = k_BT = κ = 1）：x'' = -γx' - x + sqrt(2γ) ξ。
    回傳 (t, X, V)：每 every 步存一格（形狀 (格數, n)）。BAOAB 分裂。"""
    rng = np.random.default_rng(seed)
    x = np.full(n, x0)
    v = np.full(n, v0)
    c1 = math.exp(-gamma * dt)
    c2 = math.sqrt(1 - c1 * c1)
    ts, Xs, Vs = [0.0], [x.copy()], [v.copy()]
    nsteps = int(round(tmax / dt))
    for k in range(1, nsteps + 1):
        v = v - 0.5 * dt * x
        x = x + 0.5 * dt * v
        v = c1 * v + c2 * rng.normal(size=n)
        x = x + 0.5 * dt * v
        v = v - 0.5 * dt * x
        if k % every == 0:
            ts.append(k * dt)
            Xs.append(x.copy())
            Vs.append(v.copy())
    return np.array(ts), np.array(Xs), np.array(Vs)


def mean_x_exact(t, gamma, x0=2.0, kappa=1.0):
    """<x(t)>：x'' + γx' + κx = 0、x(0) = x0、x'(0) = 0 的解（欠阻尼或過阻尼）。"""
    t = np.asarray(t, float)
    disc = gamma * gamma - 4 * kappa
    if disc < 0:
        w = math.sqrt(-disc) / 2
        return x0 * np.exp(-gamma * t / 2) * (np.cos(w * t) + gamma / (2 * w) * np.sin(w * t))
    r = math.sqrt(disc) / 2
    s1, s2 = -gamma / 2 + r, -gamma / 2 - r
    return x0 * (s2 * np.exp(s1 * t) - s1 * np.exp(s2 * t)) / (s2 - s1)


def mean_x_smol(t, gamma, x0=2.0, kappa=1.0):
    """Smoluchowski（γ 大、積掉速度）：x0 e^{-κt/γ}。"""
    return x0 * np.exp(-kappa * np.asarray(t, float) / gamma)


# ---------------------------------------------------------------- 路徑積分（§3.2.4）
def U_harm(x, kappa=1.0, gamma=1.0, D=1.0):
    """(3.43)：U = -(1/2γ)V'' + (1/4Dγ^2)(V')^2，V = κx^2/2 ⇒ κ^2x^2/(4Dγ^2) - κ/(2γ)。"""
    return kappa ** 2 * np.asarray(x, float) ** 2 / (4 * D * gamma ** 2) - kappa / (2 * gamma)


def schrod_spectrum_fd(kappa=1.0, gamma=1.0, D=1.0, L=10.0, n=1000, k=4):
    """第二法：-D ∂^2 + U 的前 k 個能階（有限差分）→ 0、λ、2λ…（零點能被 -κ/2γ 抵消）。"""
    x = np.linspace(-L, L, n)
    h = x[1] - x[0]
    main = 2 * D / h ** 2 + U_harm(x, kappa, gamma, D)
    off = -D / h ** 2 * np.ones(n - 1)
    from scipy.linalg import eigh_tridiagonal
    return eigh_tridiagonal(main, off, select="i", select_range=(0, k - 1))[0]


def osc_kernel(x, x0, t, kappa=1.0, gamma=1.0, D=1.0):
    """虛時間傳播子 <x|e^{-tH}|x0>，H = -D∂^2 + U（質量 1/2D 的諧振子，Ω = λ = κ/γ，含常數 -λ/2）。"""
    lam = kappa / gamma
    mO = lam / (2 * D)                                              # m Ω（m = 1/2D）
    sh, ch = math.sinh(lam * t), math.cosh(lam * t)
    x = np.asarray(x, float)
    return math.sqrt(mO / (2 * math.pi * sh)) * np.exp(-mO * ((x * x + x0 * x0) * ch - 2 * x * x0) / (2 * sh)) * math.exp(lam * t / 2)


def path_prefactor_check(x, x0, t, sign=-1, kappa=1.0, gamma=1.0, D=1.0):
    """P = e^{sign·[V(x) - V(x0)]/2γD} × osc_kernel；sign = -1（正確）應等於 mehler_trap，sign = +1（書 77 印的）不等。回傳比值。"""
    V = lambda z: kappa * np.asarray(z, float) ** 2 / 2
    P = np.exp(sign * (V(x) - V(x0)) / (2 * gamma * D)) * osc_kernel(x, x0, t, kappa, gamma, D)
    return P / mehler_trap(x, t, x0, kappa, gamma, D)


def jacobian_slices(N, theta0, a=1.0):
    """離散化的 det(1 + A^{-1}B)：N 格、下三角（對角 θ0、下方 1）乘 a/N（a = κT/γ）。第一法 numpy det；解析 (1 + θ0 a/N)^N → e^{θ0 a}。"""
    M = np.eye(N) + a / N * (np.tril(np.ones((N, N)), -1) + theta0 * np.eye(N))
    return float(np.linalg.det(M))


# ---------------------------------------------------------------- Itô 與 Stratonovich（§3.2.5）
def b_mult(x):
    return np.sqrt(1 + np.asarray(x, float) ** 2)


def stationary_is(kind, x, gamma=1.0, kappa=1.0, D=0.25):
    """γx' = -κx + b(x) f，b = sqrt(1+x^2)：穩態（未歸一）。
    'ito'：b^{-2} e^{-∫V'/(γDb^2)}；'strat'：b^{-1} e^{…}；'book'：照書 78 印的 Dγ^2 版（γ = 1 時與 strat 相同）。"""
    x = np.asarray(x, float)
    E = (1 + x * x) ** (-kappa / (2 * gamma * D))                  # e^{-∫ κx/(γD(1+x^2))}
    if kind == "ito":
        return E / (1 + x * x)
    if kind == "strat":
        return E / np.sqrt(1 + x * x)
    if kind == "book":                                              # 書 78 的漂移多一個 γ ⇒ b^{γ-2} E
        return E * (1 + x * x) ** ((gamma - 2) / 2)
    raise ValueError(kind)


def stationary_stats(kind, gamma=1.0, kappa=1.0, D=0.25):
    """<x^2> 與 P(|x|<1)（數值積分）。"""
    f = lambda z: float(stationary_is(kind, z, gamma, kappa, D))
    Z = integrate.quad(f, -np.inf, np.inf)[0]
    return {"x2": integrate.quad(lambda z: z * z * f(z), -np.inf, np.inf)[0] / Z,
            "p1": integrate.quad(f, -1, 1)[0] / Z}


@lru_cache(maxsize=None)
def ito_strat_sim(n=20000, dt=0.004, tmax=12.0, seed=0, D=0.25):
    """同一組亂數：Euler–Maruyama（Itô）對 Heun（Stratonovich），dx = -x dt + b(x) sqrt(2D) dW，從 0 出發跑到 tmax。回傳 (x_ito, x_strat)。"""
    rng = np.random.default_rng(seed)
    xi = np.zeros(n)
    xs = np.zeros(n)
    s = math.sqrt(2 * D * dt)
    for _ in range(int(round(tmax / dt))):
        dW = s * rng.normal(size=n)
        xi = xi - xi * dt + b_mult(xi) * dW
        xp = xs - xs * dt + b_mult(xs) * dW                         # 預測
        xs = xs - 0.5 * (xs + xp) * dt + 0.5 * (b_mult(xs) + b_mult(xp)) * dW
    return xi, xs


def summary_b():
    return _summary_b()


@lru_cache(maxsize=None)
def _summary_b():
    S = {"trap": trap_numbers(), "sed_W": sediment(), "sed_P": sediment(PERRIN), "escape": escape_table(),
         "jac": {(N, th): jacobian_slices(N, th) for N in (10, 100, 1000) for th in (0.0, 0.5, 1.0)},
         "ito": stationary_stats("ito"), "strat": stationary_stats("strat"), "book2": stationary_stats("book", gamma=2.0, kappa=2.0),
         "vk": {"mean": 3 * math.exp(-1), "sd": math.sqrt(-math.expm1(-2))}}
    return S


# ---------------------------------------------------------------- 檢查
def _sage_json():
    import json
    here = Path(__file__).resolve().parent
    for sj in (here.parent / "sage_check" / "kin_stoch_sage.json", here / "sage_check" / "kin_stoch_sage.json"):
        if sj.exists():
            return json.loads(sj.read_text(encoding="utf-8"))
    return None


def check_b(fast=False):
    """第二輪（§3.2）的檢查：每個數字至少兩種算法。"""
    B = summary_b()
    # 熱核動差：解析 2Dt、12D^2t^2 對 quad；三維 5/3
    hm = heat_moments(0.7)
    assert abs(hm["x2"] - 1.4) < 1e-9 and abs(hm["ratio1"] - 3) < 1e-9 and abs(hm["ratio3"] - 5 / 3) < 1e-9
    # Kramers–Moyal：解析對抽樣；<δx^4>/δt → 0
    for dt, txt in ((0.1, "1.321"), (0.01, "0.1212"), (0.001, "0.01201")):
        a, smp = km_moments(1.0, dt), km_sample(1.0, dt)
        assert f"{a['m4_dt']:.{len(txt) - 2}f}" == txt, (dt, a)
        assert abs(smp["m2_2Ddt"] / a["m2_2Ddt"] - 1) < 0.01 and abs(smp["m4_dt"] / a["m4_dt"] - 1) < 0.02
    # FP 的有限體積解對 Mehler（平均、變異數）；機率守恆
    xe = np.linspace(-8, 8, 801)
    xc = (xe[1:] + xe[:-1]) / 2
    P0 = np.zeros(800)
    k0 = int(np.argmin(np.abs(xc - 3.144)))
    P0[k0] = 1
    for t in (0.3, 1.0, 3.0):
        P = fp_evolve(lambda z: z, xe, P0, t)
        m = float(P @ xc)
        v = float(P @ (xc * xc)) - m * m
        assert abs(P.sum() - 1) < 1e-9 and abs(m - xc[k0] * math.exp(-t)) < 0.01 and abs(v - (-math.expm1(-2 * t))) < 0.002, (t, m, v)
    # 光鑷主例
    tr = B["trap"]
    assert f"{tr['mean_1']:.1f}" == "73.6" and f"{tr['sd_1']:.1f}" == "59.2" and f"{tr['mean_3']:.2f}" == "9.96" and f"{tr['sd_3']:.1f}" == "63.5"
    # 沉降
    assert f"{B['sed_W']['l'] * 1e6:.1f}" == "15.2" and f"{B['sed_W']['t_eq']:.0f}" == "540" and f"{B['sed_P']['t_eq'] / 60:.1f}" == "45.8"
    # 頻譜：FP 有限體積 對 Schrödinger 有限差分 對 nλ
    f1, f2 = fp_spectrum_fd(), schrod_spectrum_fd()
    assert np.allclose(f1, [0, 1, 2, 3], atol=2e-3) and np.allclose(f2, [0, 1, 2, 3], atol=2e-3)
    # 逃逸：scipy 對 mpmath 對 Langevin；Kramers 比值 → 1
    E = B["escape"]
    assert [f"{r['rate']:.4g}" for r in E] == ["0.02653", "0.0051", "0.0001924"]
    assert [f"{r['kramers']:.4g}" for r in E] == ["0.03006", "0.005678", "0.0002025"]
    assert [f"{r['ratio']:.3f}" for r in E] == ["1.133", "1.113", "1.052"]
    if not fast:
        assert abs(mfpt_mp(0.1) / mfpt_exact(0.1) - 1) < 1e-8
    th = escape_sim()
    assert not np.isnan(th).any() and abs(np.mean(th) / mfpt_exact(0.1) - 1) < 0.05
    assert f"{mfpt_exact(0.1):.2f}" == "37.69" and f"{np.mean(th):.2f}" == "37.31"
    # 速度 OU 核：解析對模擬
    assert f"{B['vk']['mean']:.3f}" == "1.104" and f"{B['vk']['sd']:.3f}" == "0.930"
    _, _, vv = ou_paths(20000, 20, 0.05, 1.0, 1.0, seed=5, v0=3.0)
    assert abs(vv[-1].mean() - B["vk"]["mean"]) < 0.02 and abs(vv[-1].std() - B["vk"]["sd"]) < 0.02
    # Kramers 方程的粒子法：平均對精確 ODE；γ 大時對 Smoluchowski；平衡 <x^2> = <v^2> = 1
    for g in (0.5, 5.0):
        t, X, V = underdamped_cloud(g)
        for k in (5, 10, 25, 50):
            assert abs(X[k].mean() - float(mean_x_exact(t[k], g))) < 0.08, (g, k)
        assert abs(np.var(X[-1]) - 1) < 0.1 and abs(np.mean(V[-1] ** 2) - 1) < 0.1
    assert abs(float(mean_x_exact(5.0, 5.0)) - float(mean_x_smol(5.0, 5.0))) < 0.002
    assert f"{float(mean_x_exact(2.0, 0.5)):.3f}" == "-0.141"
    # 路徑積分：前因子 e^{-ΔV/2γD} 才等於 Mehler；書 77 的 + 號不等
    xs = np.array([-1.0, 0.0, 0.5, 2.0])
    assert np.allclose(path_prefactor_check(xs, 1.5, 0.7), 1, atol=1e-12)
    assert np.max(np.abs(path_prefactor_check(xs, 1.5, 0.7, sign=1) - 1)) > 0.5
    J = B["jac"]
    assert [f"{J[(N, 0.5)]:.4f}" for N in (10, 100, 1000)] == ["1.6289", "1.6467", "1.6485"]
    assert [f"{J[(N, 1.0)]:.4f}" for N in (10, 100, 1000)] == ["2.5937", "2.7048", "2.7169"]
    assert all(abs(J[(N, 0.0)] - 1) < 1e-12 for N in (10, 100, 1000))
    for N in (10, 100):
        assert abs(J[(N, 0.5)] - (1 + 0.5 / N) ** N) < 1e-9
    # Itô／Stratonovich：穩態公式（數值積分）對同一組亂數的模擬
    assert f"{B['ito']['x2']:.4f}" == "0.3333" and f"{B['strat']['x2']:.4f}" == "0.5000" and f"{B['book2']['x2']:.4f}" == "1.0000"
    assert f"{B['ito']['p1']:.3f}" == "0.924" and f"{B['strat']['p1']:.3f}" == "0.884" and f"{B['book2']['p1']:.3f}" == "0.818"
    assert abs(stationary_stats("book")["x2"] - 0.5) < 1e-9                  # γ = 1 時書上的式子剛好對
    xi, xs_ = ito_strat_sim()
    assert f"{np.mean(np.abs(xi) < 1):.3f}" == "0.927" and f"{np.mean(np.abs(xs_) < 1):.3f}" == "0.886"
    assert abs(np.mean(xi ** 2) - 1 / 3) < 0.02
    return True


def _check_sage_b(sj):
    assert sj["heat_ok"] and sj["x4_ratio"] == "3" and sj["x4_ratio_3d"] == "5/3"
    assert sj["fp_current_ok"] and not sj["fp_current_printed_ok"] and sj["boltzmann_ok"] and sj["mehler_ok"]
    assert sj["similarity_ok"] and sj["velocity_kernel_ok"] and sj["kramers_eq_stationary_ok"]
    assert sj["P1_ok"] and sj["phi1_sign"] == "+" and sj["kramers_rate_ok"] and sj["hermite_ok"]
    assert sj["prefactor_minus_ok"] and not sj["prefactor_plus_ok"] and sj["log_series"] == "1/3*x^3 - 1/2*x^2 + x"
    assert sj["strat_ok"] and sj["ito_ok"] and not sj["book_strat_ok"]
    assert abs(sj["mfpt_01"] / mfpt_exact(0.1) - 1) < 1e-8


def check(fast=False):
    S = summary_a()
    W, A, P = S["W"], S["A"], S["P"]
    # 主例數字（兩法：Einstein 公式、Dγ 回到 k_B T）
    assert f"{W['gam']:.3e}" == "9.444e-09" and f"{W['D']:.3e}" == "4.286e-13"
    assert f"{W['tau_v']:.2e}" == "5.82e-08" and f"{A['tau_v']:.2e}" == "4.41e-05"
    assert f"{W['rms_1s'] * 1e6:.2f}" == "1.60" and f"{W['rms_1min'] * 1e6:.1f}" == "12.4"
    assert f"{W['vth'] * 1e3:.2f}" == "2.71" and f"{A['vth'] * 1e3:.3f}" == "0.383"
    assert abs(W["Dgam"] / S["kT_W"] - 1) < 1e-14 and f"{W['Dgam']:.3e}" == "4.047e-21"
    assert f"{W['v_sed'] * 1e9:.1f}" == "28.2" and f"{W['l_sed'] * 1e6:.1f}" == "15.2"
    assert f"{S['trap_sd'] * 1e9:.1f}" == "63.6" and f"{S['trap_relax'] * 1e3:.2f}" == "9.44"
    assert f"{P['D']:.2e}" == "1.01e-12" and f"{P['tau_v'] * 1e9:.1f}" == "11.9" and f"{P['l_sed'] * 1e6:.1f}" == "52.7"
    assert abs(W["NA_from_D"] / NA_TRUE - 1) < 1e-9
    assert f"{W['kick']:.2e}" == "3.82e-29" and f"{W['mobility']:.3e}" == "1.059e+08"
    # 黏度加倍：D 減半、kick 加倍（兩法：重算 bead 與比例）
    W2 = bead(dict(BEAD_WATER, eta=2 * BEAD_WATER["eta"]))
    assert abs(W2["D"] / W["D"] - 0.5) < 1e-12 and abs(W2["kick"] / W["kick"] - 2) < 1e-12
    # MSD 交接：解析對 quad 對模擬
    for s, txt in ((0.1, "0.0484"), (1.0, "0.368"), (10.0, "0.900"), (100.0, "0.990")):
        r = float(msd_ou(s, 1.0, 1.0)) / (2 * s)
        assert abs(msd_ou_quad(s, 1.0, 1.0) / (2 * s) - r) < 1e-10
        assert f"{r:.{len(txt) - 2}f}" == txt, (s, r)
    assert abs(S["ratios"][1.0] - math.exp(-1)) < 1e-15
    # 給定 v0 的晚期：6D(t - 3τ/2) + v0^2 τ^2（三維 = 3 個分量）
    tl, v0 = 200.0, 0.7
    assert abs(3 * float(msd_ou(tl, 1.0, 1.0, v0 / math.sqrt(3))) - (6 * (tl - 1.5) + v0 ** 2)) < 1e-9
    # 速度相關：t1 = t2 → ∞ 得 D/τ = kT/m（(3.10) 的每分量版）
    assert abs(vel_corr(50, 50, 1.0, 1.0, 3.0) - 1.0) < 1e-12
    n_p = 4000 if fast else 10000
    tt, x, v = ou_paths(n_p, 400, 0.05, 1.0, 1.0, seed=3)
    ms = msd_sim(x)
    for k in (20, 100, 400):
        assert abs(ms[k] / float(msd_ou(tt[k], 1.0, 1.0)) - 1) < 0.06, (k, ms[k])
    assert abs(np.mean(v[-1] ** 2) - 1.0) < 0.06
    tb, xb = brownian_paths(n_p, 1000, 0.01, 1.0, seed=4)
    rb = msd_sim(xb)[-1] / (2 * tb[-1])
    assert abs(rb - 1) < 0.05
    # 白雜訊：Wick 配對數、樣本動差
    assert [gauss_moment(k) for k in (2, 4, 6, 8)] == [1, 3, 15, 105] and gauss_moment(3) == 0
    assert len(wick_pairings(4)) == 3 and len(wick_pairings(6)) == 15
    nm = noise_moments()
    assert f"{nm['m4']:.3f}" == "3.002" and f"{nm['m3']:.3f}" == "0.002", nm
    J = np.array([0.3, -0.2, 0.5, 0.1])
    assert abs(Z_mc(J, 0.5) / Z_discrete(J, 0.5) - 1) < 0.01
    # Z 的二階導數 = 2Dγ^2/dt（差分）
    h = 1e-4
    e = np.zeros(4)
    e[1] = h
    d2 = (Z_discrete(e, 0.5) - 2 + Z_discrete(-e, 0.5)) / h ** 2 / 0.5 ** 2
    assert abs(d2 - 2 / 0.5) < 1e-4
    # EW：模擬對 Fourier（離散版）；早期 w ∝ t^{1/4}
    te, w2, _ = ew_sim()
    for k in (100, 1000, 4000):
        assert abs(w2[k] / ew_width2(128, te[k], dt=0.05) - 1) < 0.08, (k, w2[k])
        assert abs(ew_width2(128, te[k], dt=0.05) / ew_width2(128, te[k]) - 1) < 0.03
    sl = math.log(ew_width2(128, 40.0) / ew_width2(128, 4.0)) / math.log(10) / 2
    assert abs(sl - 0.25) < 0.03, sl
    # 重粒子：能量守恆、等分配
    r = tracer_sim(seed=1)
    assert r["E_err"] < 1e-9 and r["events"] > 1500
    if not fast:
        eq, err = tracer_equipartition()
        assert abs(eq - tracer_predicted()) < 3 * err + 0.03, (eq, err)
    sj = _sage_json()
    if sj:
        assert sj["msd_eq_ok"] and sj["msd_v0_ok"] and sj["velcorr_ok"] and sj["x2_6Dt_ok"]
        assert sj["einstein"] == "D == T*kB/gam" and sj["gauss_moments"] == [1, 3, 15, 105]
        assert sj["Z_second_ok"] and sj["ew_mode_ok"] and sj["late_v0_ok"]
        assert abs(sj["D_water"] / W["D"] - 1) < 1e-12 and abs(sj["tau_water"] / W["tau_v"] - 1) < 1e-12
    check_b(fast)
    if sj and "fp_current_ok" in sj:
        _check_sage_b(sj)
    return True, bool(sj)


if __name__ == "__main__":
    ok, sage = check()
    S = summary_a()
    W = S["W"]
    print(f"水中小球 γ={W['gam']:.3e} D={W['D']:.3e} τ_v={W['tau_v']:.2e} 撞擊 ~{W['hits_per_s']:.1e}/s；"
          f"氬 τ_v={S['A']['tau_v']:.2e}；等分配 {tracer_equipartition()[0]:.3f}±{tracer_equipartition()[1]:.3f}")
    print("kin_stoch：第 3 章數學全部驗證通過（兩輪）" + ("（含 SageMath 對照）" if sage else "（尚無 SageMath 對照）"))
