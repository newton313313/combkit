# 由 combkit/tools/sync_from_milling_dde.py 從 milling_dde 專案的 codes/utils/milling_core.py 複製；請改 milling_dde 那份再同步。
r"""
milling_core.py —— milling_dde 第 M 章（銑削顫振）的數學模組（純 Python＋numpy／scipy；檔尾 check() 是自我測試）

（相對路徑以 C:\mypython\manim\projects\milling_dde\codes\ 為基準。）場景裡記作 MC。
來源（使用者提供的 milling_and_DDE.zip，解開在 ..\ref\milling_and_DDE\milling_report\；2026-10-29 改寫）：
    milling_sd.py         半離散化（Insperger & Stépán 2002）的核心：expm_batch、step_maps、monodromy、step_average、multipliers、
                          時滯 Mathieu 的 trace 與過渡曲線、PAR、specific_force、mean_specific_force、max_mu_milling、
                          車削解析穩定瓣、sd_wcrit、stability_map（原樣保留；去掉畫圖與 import 時建資料夾的部分）
    milling_gifs_sim.py   非線性時域模擬 simulate（RK4，切屑厚度取 max(0, ·)）
    check_pd.py           倍週期邊界的 Hill 方程化簡 ode_monodromy、pd_depth_hill
新增：tooth_period、chatter_frequencies、turning_wmin_formula、screen_numbers、check。

方程（報告式 (10)，h(t) 是式 (9)）：  x''(t) + 2ζω_n x'(t) + ω_n² x(t) = −(w h(t)/m) (x(t) − x(t − τ))＋週期外力,   τ = T = 60/(N Ω)
注意：analytic_turning_lobes 的 r 從 1.0005 起算，每一瓣左支在約 3.25 mm 截斷，所以 analytic_wcrit 在 13936、28079 rpm 附近
會出現假的包絡尖峰（約 4.06、9.0 mm）；畫圖時 w 軸上限取 3 mm 以內就不受影響（與報告 checks.json 的算法一致，未改）。
參數 PAR（報告 §6.1）：m = 0.03993 kg、f_n = 922 Hz、ζ = 0.011、K_t = 6e8、K_n = 2e8 N/m²、N = 2 齒。
單位：Ω rpm、w（軸向切深）m、時間 s、h N/m²。

    python utils/milling_core.py      （在 codes\ 裡）自我測試（約 30 秒），最後一行印出「milling_core：全部驗證通過」
"""
import math
from functools import lru_cache

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


# ---------------------------------------------------------------- core SD（milling_sd.py）
def expm_batch(M, order=18):
    """Matrix exponential of a stack of small matrices (scaling & squaring)."""
    nrm = np.abs(M).sum(axis=-1).max()
    s = max(0, int(np.ceil(np.log2(nrm))) + 1) if nrm > 0 else 0
    A = M / 2.0**s
    E = np.broadcast_to(np.eye(M.shape[-1]), M.shape).copy()
    term = E.copy()
    for n in range(1, order + 1):
        term = term @ A / n
        E = E + term
    for _ in range(s):
        E = E @ E
    return E


def step_maps(a0bar, bbar, a1, dt):
    """Exact solution over one step of y' = A_i y + c_i xhat with xhat const.
    Returns P_i = exp(A_i dt) and R_i = int_0^dt exp(A_i s) ds c_i."""
    k = len(a0bar)
    M = np.zeros((k, 3, 3))
    M[:, 0, 1] = 1.0
    M[:, 1, 0] = -a0bar
    M[:, 1, 1] = -a1
    M[:, 1, 2] = bbar
    E = expm_batch(M * dt)
    return E[:, :2, :2], E[:, :2, 2]


def monodromy(P, R):
    """Approximate monodromy matrix Phi = G_{k-1} ... G_0 acting on
    z_i = (x_i, x'_i, x_{i-1}, ..., x_{i-k}); x(t-tau) ~ (x_{i-k+1}+x_{i-k})/2."""
    k = len(P)
    n = k + 2
    Phi = np.eye(n)
    for i in range(k):
        new = np.empty_like(Phi)
        delayed = 0.5 * (Phi[k] + Phi[k + 1])
        new[:2] = P[i] @ Phi[:2] + np.outer(R[i], delayed)
        new[2] = Phi[0]
        new[3:] = Phi[2:n - 1]
        Phi = new
    return Phi


def step_average(f, T, k, sub=24):
    """Average of f(t) over each of the k steps of [0, T] (midpoint rule)."""
    dt = T / k
    s = (np.arange(sub) + 0.5) / sub
    t = (np.arange(k)[:, None] + s[None, :]) * dt
    return f(t).mean(axis=1)


def multipliers(a0bar, bbar, a1, T):
    P, R = step_maps(a0bar, bbar, a1, T / len(a0bar))
    return np.linalg.eigvals(monodromy(P, R))


# ------------------------------------------------------- delayed Mathieu（milling_sd.py）
def mathieu_trace(a, eps):
    """Trace of the 2pi-monodromy matrix of x'' + (a + eps cos t) x = 0."""
    f = lambda t, y: [y[1], -(a + eps * np.cos(t)) * y[0]]
    cols = [solve_ivp(f, (0, 2 * np.pi), y0, rtol=1e-11, atol=1e-12).y[:, -1]
            for y0 in ([1, 0], [0, 1])]
    return cols[0][0] + cols[1][1]


def mathieu_transitions(eps, a_lo=-2.0, a_hi=6.5, n=900):
    """Values a where x''+(a+eps cos t)x=0 has a 2pi-periodic (tr=2) or
    4pi-periodic (tr=-2) solution."""
    grid = np.linspace(a_lo, a_hi, n)
    tr = np.array([mathieu_trace(a, eps) for a in grid])
    roots = {}
    for target, name in [(2.0, 'periodic_2pi'), (-2.0, 'periodic_4pi')]:
        g = tr - target
        idx = np.where(np.sign(g[:-1]) * np.sign(g[1:]) < 0)[0]
        roots[name] = [brentq(lambda a: mathieu_trace(a, eps) - target,
                              grid[i], grid[i + 1], xtol=1e-12) for i in idx]
    return roots


def delayed_mathieu_count(delta, b, eps, k=40):
    """x'' + (δ + ε cos t) x = b x(t − 2π)：半離散化的不穩定乘子個數（0 = 穩定）。"""
    T = 2 * np.pi
    a0 = delta + eps * step_average(np.cos, T, k)
    mu = multipliers(a0, np.full(k, b), 0.0, T)
    return int(np.sum(np.abs(mu) > 1 + 1e-9))


# ------------------------------------------------------------- machining（milling_sd.py）
PAR = dict(m=0.03993, wn=2 * np.pi * 922.0, zeta=0.011, Kt=6e8, Kn=2e8, N=2)


def specific_force(t, Omega, aD, mode, p=PAR):
    """h(t) = sum_j g_j sin(phi_j) (Kt cos(phi_j) + Kn sin(phi_j))  [N/m^2]."""
    if mode == 'down':
        phi_en, phi_ex = np.arccos(2 * aD - 1), np.pi
    else:
        phi_en, phi_ex = 0.0, np.arccos(1 - 2 * aD)
    h = np.zeros_like(t, dtype=float)
    for j in range(p['N']):
        phi = np.mod(2 * np.pi * Omega / 60 * t + j * 2 * np.pi / p['N'], 2 * np.pi)
        g = (phi >= phi_en) & (phi <= phi_ex)
        h += g * np.sin(phi) * (p['Kt'] * np.cos(phi) + p['Kn'] * np.sin(phi))
    return h


def mean_specific_force(aD, mode, p=PAR):
    if mode == 'down':
        pe, px = np.arccos(2 * aD - 1), np.pi
    else:
        pe, px = 0.0, np.arccos(1 - 2 * aD)
    F = lambda f: (p['Kt'] * (-np.cos(2 * f) / 4)
                   + p['Kn'] * (f / 2 - np.sin(2 * f) / 4))
    return p['N'] / (2 * np.pi) * (F(px) - F(pe))


def max_mu_milling(Omega, w, hbar_steps, p=PAR):
    T = 60.0 / (p['N'] * Omega)
    H = w * hbar_steps / p['m']
    return multipliers(p['wn']**2 + H, H, 2 * p['zeta'] * p['wn'], T)


def analytic_turning_lobes(k1, p=PAR, lobes=12, n=4000):
    """Stability lobes of x''+2 zeta wn x'+wn^2 x = -(w k1/m)(x - x(t-tau))."""
    m, wn, z = p['m'], p['wn'], p['zeta']
    out = []
    r = np.linspace(1.0005, 1.6, n)
    om = r * wn
    A = wn**2 - om**2
    B = 2 * z * wn * om
    w = -m * (A**2 + B**2) / (2 * A * k1)
    psi = np.arctan(2 * z * r / (r**2 - 1))
    for j in range(lobes):
        tau = (np.pi + 2 * psi + 2 * j * np.pi) / om
        out.append((60.0 / (p['N'] * tau), w))
    return out


def analytic_wcrit(Omega, k1, p=PAR):
    """Lower envelope of the analytic lobes at given spindle speeds."""
    res = np.full_like(Omega, np.inf, dtype=float)
    for Om, w in analytic_turning_lobes(k1, p, lobes=40, n=20000):
        order = np.argsort(Om)
        res = np.minimum(res, np.interp(Omega, Om[order], w[order],
                                        left=np.inf, right=np.inf))
    return res


def sd_wcrit(Omega, hfun, k, w_hi, p=PAR, tol=1e-4):
    """Critical depth by bisection on max|mu| = 1 (lowest unstable w)."""
    T = 60.0 / (p['N'] * Omega)
    hb = step_average(hfun, T, k)
    ws = np.linspace(0, w_hi, 120)[1:]
    mus = [np.abs(max_mu_milling(Omega, w, hb, p)).max() for w in ws]
    idx = np.argmax(np.array(mus) > 1)
    if mus[idx] <= 1:
        return np.nan
    lo, hi = (ws[idx - 1] if idx > 0 else 0.0), ws[idx]
    while hi - lo > tol * w_hi:
        mid = 0.5 * (lo + hi)
        if np.abs(max_mu_milling(Omega, mid, hb, p)).max() > 1:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def stability_map(aD, mode, Om, ws, k=40):
    maxmu = np.zeros((len(ws), len(Om)))
    kind = np.zeros((len(ws), len(Om)), dtype=int)  # 0 stable 1 Hopf 2 flip 3 fold
    for j, O in enumerate(Om):
        T = 60.0 / (PAR['N'] * O)
        hb = step_average(lambda t: specific_force(t, O, aD, mode), T, k)
        for i, w in enumerate(ws):
            mu = max_mu_milling(O, w, hb)
            d = mu[np.argmax(np.abs(mu))]
            maxmu[i, j] = abs(d)
            if abs(d) > 1:
                if abs(d.imag) > 1e-6 * abs(d):
                    kind[i, j] = 1
                else:
                    kind[i, j] = 2 if d.real < 0 else 3
    return maxmu, kind


# ------------------------------------------------- 非線性時域模擬（milling_gifs_sim.py）
def cut_angles(aD, mode):
    if mode == 'down':
        return np.arccos(2 * aD - 1), np.pi
    return 0.0, np.arccos(1 - 2 * aD)


def simulate(Omega, w, aD=0.05, mode='down', fz=1e-4, n_teeth=400, M=200, p=PAR):
    """m x'' + c x' + k x = Σ_j g_j F_x,j，h_j = max(0, (f_z + x(t) − x(t − τ)) sin φ_j)；RK4，步長 τ/M，零歷史。
    唯一的非線性是 max(0, ·)（刀齒跳離切削），讓顫振振幅有界；沒有處理多重再生，飽和振幅只是示意。
    回傳 dict：t、x、v、xdel（x(t−τ)）、xp／vp（每齒取樣的 Poincaré 點）、contact（切削中的時間比例）等。"""
    N = p['N']
    tau = 60.0 / (N * Omega)
    dt = tau / M
    m, wn, z, Kt, Kn = p['m'], p['wn'], p['zeta'], p['Kt'], p['Kn']
    k, c = m * wn**2, 2 * z * m * wn
    pen, pex = cut_angles(aD, mode)
    rate = 2 * np.pi * Omega / 60
    offs = 2 * np.pi * np.arange(N) / N

    def force(t, x, xt):
        F = 0.0
        cut = False
        phis = np.mod(rate * t + offs, 2 * np.pi)
        for phi in phis:
            if pen <= phi <= pex:
                s = np.sin(phi)
                h = (fz + x - xt) * s
                if h > 0:
                    cut = True
                    F -= w * h * (Kt * np.cos(phi) + Kn * s)
        return F, cut

    def acc(t, x, v, xt):
        return (force(t, x, xt)[0] - c * v - k * x) / m

    n = n_teeth * M
    X = np.zeros(n + M + 1)          # X[i + M] = x(t_i); zero history for t < 0
    V = np.zeros(n + 1)
    contact = 0
    in_window = 0
    x = v = 0.0
    for i in range(n):
        t = i * dt
        d0, d1 = X[i], X[i + 1]
        dm = 0.5 * (d0 + d1)
        k1x, k1v = v, acc(t, x, v, d0)
        k2x, k2v = v + .5 * dt * k1v, acc(t + .5 * dt, x + .5 * dt * k1x, v + .5 * dt * k1v, dm)
        k3x, k3v = v + .5 * dt * k2v, acc(t + .5 * dt, x + .5 * dt * k2x, v + .5 * dt * k2v, dm)
        k4x, k4v = v + dt * k3v, acc(t + dt, x + dt * k3x, v + dt * k3v, d1)
        x += dt / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
        v += dt / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        X[i + 1 + M] = x
        V[i + 1] = v
        phis = np.mod(rate * t + offs, 2 * np.pi)
        if np.any((phis >= pen) & (phis <= pex)):
            in_window += 1
            contact += force(t, x, d0)[1]
    t = np.arange(n + 1) * dt
    xs = X[M:]
    return dict(t=t, x=xs, v=V, xdel=X[:n + 1], tau=tau, M=M, dt=dt,
                xp=xs[::M], vp=V[::M], contact=contact / max(in_window, 1),
                Omega=Omega, w=w, aD=aD, mode=mode, fz=fz, pen=pen, pex=pex)


# ------------------------------------------------- 倍週期邊界的 Hill 方程（check_pd.py）
def ode_monodromy(w, Omega, aD, mode, mu, p=PAR):
    """Monodromy over tau of xi'' + 2 zeta wn xi' + (wn^2 + (1-1/mu) w h/m) xi = 0."""
    tau = 60.0 / (p['N'] * Omega)
    c = (1 - 1 / mu) * w / p['m']

    def f(t, y):
        h = specific_force(np.array([t]), Omega, aD, mode, p)[0]
        return [y[1], -2 * p['zeta'] * p['wn'] * y[1] - (p['wn']**2 + c * h) * y[0]]

    cols = [solve_ivp(f, (0, tau), y0, rtol=1e-10, atol=1e-14, max_step=tau / 4000).y[:, -1]
            for y0 in ([1.0, 0.0], [0.0, 1.0])]
    return np.column_stack(cols)


def pd_depth_hill(Omega, aD=0.05, mode='down', w_lo=0.2e-3, w_hi=6e-3, n=117):
    """μ = −1 邊界：det(Φ_ode(τ) + I) = 0 的最小切深 w [m]（找不到回傳 nan）。"""
    g = lambda w: np.linalg.det(ode_monodromy(w, Omega, aD, mode, -1.0) + np.eye(2))
    ws = np.linspace(w_lo, w_hi, n)
    vals = [g(w) for w in ws]
    i = next((i for i in range(len(ws) - 1) if np.sign(vals[i]) != np.sign(vals[i + 1])), None)
    return np.nan if i is None else brentq(g, ws[i], ws[i + 1], xtol=1e-9)


# ============================================================================= milling_dde 新增
def tooth_period(Omega, p=PAR):
    """τ = T = 60/(N Ω) [s]（報告式 (1)）。"""
    return 60.0 / (p['N'] * Omega)


def turning_wmin_formula(k1, p=PAR):
    """車削解析穩定瓣的最小值 w_min = 2ζ(1+ζ) k / k1，k = m ω_n²（報告 §4）[m]。"""
    return 2 * p['zeta'] * (1 + p['zeta']) * p['m'] * p['wn'] ** 2 / k1


def chatter_frequencies(mu, Omega, p=PAR, ells=range(-3, 4)):
    """乘子 μ = |μ| e^{iθ} 對應的顫振頻率 (±θ/2π + ℓ) f_T [Hz]，f_T = 1/τ（報告命題 3.4）。"""
    fT = 1.0 / tooth_period(Omega, p)
    th = abs(np.angle(mu))
    return sorted({round(s * th / (2 * np.pi) * fT + l * fT, 6) for s in (1, -1) for l in ells if s * th / (2 * np.pi) * fT + l * fT > 0})


def hbar_of(Omega, aD, mode, k=40, p=PAR):
    return step_average(lambda t: specific_force(t, Omega, aD, mode, p), tooth_period(Omega, p), k)


def dominant_multiplier(Omega, w, aD=0.05, mode='down', k=40, p=PAR):
    mu = max_mu_milling(Omega, w, hbar_of(Omega, aD, mode, k, p), p)
    return mu[np.argmax(np.abs(mu))]


@lru_cache(maxsize=1)
def screen_numbers():
    """場景字幕與導讀要用的數字（全部由本模組算出；check() 逐一核對）。"""
    hfun = lambda O: (lambda t: specific_force(t, O, 0.05, 'down'))
    k1 = mean_specific_force(1.0, 'down')
    return {
        "fn_hz": PAR['wn'] / (2 * np.pi), "k_stiff": PAR['m'] * PAR['wn'] ** 2,
        "tau_12100": tooth_period(12100.0), "tau_18200": tooth_period(18200.0),
        "k1_full": k1,                                                   # 全浸入順銑 = 車削的 k1 = 1e8
        "hbar_down_005": mean_specific_force(0.05, 'down'),              # 順銑 a/D = 0.05：平均是負的
        "hbar_up_005": mean_specific_force(0.05, 'up'),
        "wmin_formula_mm": turning_wmin_formula(k1) * 1e3,               # 0.298 mm
        "wcrit_hopf_12100_mm": sd_wcrit(12100.0, hfun(12100.0), 40, 6e-3) * 1e3,   # 1.688 mm（二次 Hopf）
        "wcrit_pd_18200_mm": sd_wcrit(18200.0, hfun(18200.0), 40, 6e-3) * 1e3,     # 1.096 mm（倍週期）
        "wpd_hill_18200_mm": 1.0788922684760458,                         # Hill 方程化簡（報告 pd_check.json；算一次要 25 秒，check() 驗證）
        "mathieu_eps1_a2pi_first": -0.37848922126407714,                 # 報告 checks.json；check() 用 trace = 2 驗證
    }


def check():
    S = screen_numbers()
    assert abs(S["fn_hz"] - 922.0) < 1e-9
    assert abs(S["k1_full"] - 1e8) < 1e-3
    assert abs(S["hbar_down_005"] + 16274359.839) < 1 and abs(S["hbar_up_005"] - 20012967.186) < 1
    assert abs(S["wmin_formula_mm"] - 0.2980538) < 1e-6
    assert abs(S["wcrit_hopf_12100_mm"] - 1.68809) < 1e-3 and abs(S["wcrit_pd_18200_mm"] - 1.09605) < 1e-3
    assert abs(pd_depth_hill(18200.0, w_lo=1.0e-3, w_hi=1.2e-3, n=3) * 1e3 - S["wpd_hill_18200_mm"]) < 1e-6
    assert abs(S["wpd_hill_18200_mm"] - S["wcrit_pd_18200_mm"]) / S["wpd_hill_18200_mm"] < 0.02   # 半離散化 k = 40 差 1.6 %
    # 二次 Hopf：超過臨界時主導乘子是複數；倍週期：是 < −1 的實數
    d1 = dominant_multiplier(12100.0, 1.1 * S["wcrit_hopf_12100_mm"] * 1e-3)
    d2 = dominant_multiplier(18200.0, 1.1 * S["wcrit_pd_18200_mm"] * 1e-3)
    assert abs(d1) > 1 and abs(d1.imag) > 1e-3 and abs(d2) > 1 and abs(d2.imag) < 1e-9 and d2.real < -1
    # 車削：半離散化 k = 80 與解析穩定瓣相差 < 3.1 %（Ω ≥ 10000 rpm）
    Om = np.array([12000.0, 15000.0, 18000.0])
    ana = analytic_wcrit(Om, S["k1_full"])
    sd = np.array([sd_wcrit(O, lambda t: np.full_like(t, S["k1_full"]), 80, 6e-3) for O in Om])
    assert np.max(np.abs(sd - ana) / ana) < 0.031
    # 時滯 Mathieu（ε = 1）：過渡曲線上 tr Φ = 2；ε = 0 時 a_n(0) = n²
    assert abs(mathieu_trace(S["mathieu_eps1_a2pi_first"], 1.0) - 2.0) < 1e-7
    assert abs(mathieu_trace(1.0, 0.0) - 2.0) < 1e-7 and abs(mathieu_trace(0.25, 0.0) + 2.0) < 1e-7
    # 半離散化：b = 0 時退化成 Mathieu（δ = 0.5、ε = 0 是穩定的中立振盪，count = 0）
    assert delayed_mathieu_count(1.5, 0.0, 0.0) == 0
    # 時域模擬（短）：穩定點（12100 rpm、1.2 mm）的振動在 60 齒內衰減
    sim = simulate(12100.0, 1.2e-3, n_teeth=60, M=100)
    xp = sim["xp"]
    assert np.abs(np.diff(xp[-10:])).max() < 0.2 * np.abs(np.diff(xp[1:11])).max()
    return S


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    S = check()
    for k_, v_ in S.items():
        print(f"{k_:24s} {v_}")
    print("milling_core：全部驗證通過")
