# 由 combkit/tools/sync_from_etudiant.py 從 etudiant/topics/landau_qhe 的 codes/utils/landau.py 複製；請改那份再同步。
"""
landau.py —— Tong《Solid State Physics》第 1 章「磁場裡的量子粒子」的數學（純 Python，不 import manim）

（相對路徑以 manim\\projects\\etudiant\\topics\\landau_qhe\\codes\\ 為基準。）
來源：研究生的導讀網頁 ..\\html\\index.html（20 支 GIF，沒有附程式）；本檔全部重寫。每個數字至少兩種獨立算法，
另與 SageMath 對照（sage_check\\landau_sage.py → landau_sage.json；check() 讀 json，平常不需要 Sage）。
式號、頁碼照研究生的導讀（講義印刷頁）。

單位：除非函式名或參數寫 SI，一律 ħ = m = q = 1，所以 ω_B = B、l_B = 1/√B、Φ₀ = 2π。
規範：Landau 規範 A = (0, Bx)；對稱規範 A = (B/2)(−y, x)；兩者差 ∇α，α = −Bxy/2。複數座標 w = x + iy。
q、B > 0 時古典粒子「順時針」繞圈（Tong (1.4)：x = X + R sin ω(t−t₀)、y = Y + R cos ω(t−t₀)）。

API（場景代理人只讀這一段）
  常數（SI，CODATA 2018，自己打的值）：E_CH, H_PL, HBAR, M_E, ALPHA, MU_B_EV（eV/T）, RYD_EV, G_P, G_N, AE_EXP, AE_SIG
    si_numbers()：l_B(1 T)、eBA/h（0.1 T·1 cm² 與 1 T）、h/e²、Φ₀ = h/e、μ_B、GaAs 的 ħω_c 等（dict）
  §1 古典（L01）
    cyclotron(t, v, B=1, start=(0,0), heading=0)        解析圓周：回傳 (x, y, vx, vy)；起點 start、初速方向 heading（弧度）
    cyclotron_center(v, B, start, heading)               圓心 (X, Y)；半徑 v/B
    tong_orbit(t, X=0.8, Y=0.3, R=1, B=1, t0=0)          Tong (1.4) 的寫法 x = X + R sin ω(t−t₀)、y = Y + R cos ω(t−t₀)
    lorentz_ode(t, v, B, start, heading)                 數值積分 ẍ = B ẏ、ÿ = −B ẋ（第二種算法）
    canonical_p(x, y, vx, vy, B, gauge)                  正則動量 p = mẋ + qA；gauge ∈ {"landau", "sym"}
    gauge_alpha(x, y, B)                                 α = −Bxy/2（A_sym = A_landau + ∇α）
    euler_lagrange_sympy()                               sympy 從 (1.2) 推 (1.3)：回傳兩條運動方程（應為 0 的式子）
  §2 格點規範與波包（L02）
    lattice_H(n, h, B, gauge)                            n×n 格點（間距 h、中心在原點）的 Peierls 哈密頓量（sparse）；回傳 (H, X, Y)
    packet0(X, Y, B, r0, k, gauge)                       迴旋相干態（速度 k、中心 r0）；sym 與 landau 差 e^{iα}
    packet_run(n_frames=25, n=111, h=0.1, B=1, R=1.5)   兩種規範演化一個週期 T = 2π/B：dict(t, X, Y, dens_L, dens_S, phase_L, phase_S,
                                                         cx, cy, diff_max, return_err)；有 data\\packet.npz 就直接讀（--build 產生）
  §3 Landau 規範的能階（L02、L03）
    landau_energy(n, B=1) = B(n+½)；potential_k(x, k, B) = ½B²(x − k/B)²；center(k, B) = k l_B²
    landau_psi(n, k, x, B=1)                             歸一的 φ_n(x − k l_B²)（Hermite 函數，(1.16)）
    fd_levels(k, B=1, n_levels=4, L=10, N=1200)          有限差分對角化 H_k：回傳 (E, x, vecs)
    strip_sum(x, y, ks, w, B=1)                          Σ w_k e^{iky} φ₀(x − k l_B²)（長條疊加，(1.15) 的簡併）
    strip_gauss_closed(x, y, s, B=1)                     權重 e^{−k²/2s²} 的連續積分閉式（第二種算法）；s = 1/l_B 時 |ψ|² ∝ e^{−r²/2l²}（圓斑）
    strip_demo(m)                                        L03 用的 (ks, w)：m = 1, 3, 9, 41 個長條
  §4 簡併度（L03）
    degeneracy_SI(B, area) = eBA/h；ky_count(Lx, Ly, B) = Lx Ly B/2π（(1.17)）
    torus_H(L, n_phi)                                    L×L 環面 Hofstadter 矩陣（總通量 n_phi 個 Φ₀，dense）
    torus_levels(n_phi, L=48, n_levels=3)                依能隙分群數每個 Landau 能階的態數：dict(counts, E_over_wc, width, gap)
    torus_scan(n_list=range(2,15), L=48)                 NΦ = 2..14 的 counts 與 E/ħω_c（data\\torus.npz 快取）
  §5 對稱規範（L04）
    lll_state(M, x, y, B=1)                              歸一的 w^M e^{−|w|²/4l²}（複數陣列）；sym_state(n, M, x, y, B)：第 n 階（廣義 Laguerre）
    ring_radius(M, B=1) = √(2M) l_B（密度最大）；radial_peak(M, B) = √(2M+1) l_B（徑向機率 2πr|ψ|² 最大）
    radial_prob(M, r, B=1)                               2πr|ψ_M|²（對 r 積分 = 1）
    density_partial(M_max, r, B=1)                       2πl² Σ_{M≤M_max} |ψ_M|²（→ 1，邊緣在 √(2M_max) l）
    states_in_disc(R, B=1) = R²/2l²
    lll_poly(roots, x, y, B=1)                           f(w) = Π(w − a_j) 乘高斯（未歸一）；roots_path(s)：三個根的預設軌道
    lattice_energy(psi, X, Y, h, B, gauge="sym")         格點上的 ⟨H⟩ 與相對殘差 ‖Hψ − ⟨H⟩ψ‖/‖ψ‖（第二種算法）
  §6 量子霍爾（L05；SI，GaAs：n = 3×10¹¹ cm⁻²、m* = 0.067 m_e，不計自旋）
    GAAS = dict(n, m_eff)；hbar_wc_meV(B)；filling(B, n)；landau_fan_meV(B, n_levels)
    fermi_meV(B, n, m_eff)（解析鋸齒）；fermi_meV_numeric(B, ...)（展寬 DOS + 二分法；第二種算法）；EF0_meV()＝2πħ²n/m*
    qhe_toy(B, gamma=0.15, ext=0.08)                     示意模型（不是講義內容）：dict(rho_xy Ω, rho_xx（相對）, nu, sigma_xy 單位 e²/h,
                                                         classical = B/ne Ω)；qhe_plateaus()：{ν: (B_min, B_max)}
    B_at_nu(nu) = n h/(ν e)；R_K = h/e²
  §7 Aharonov–Bohm（L06）
    ab_energy(n, Phi, r=1) = (n − Φ/2π)²/2r²（(1.21)）；ab_ground(Phi)；ab_lattice(N, Phi, r=1)（N 點環的特徵值）
    flux_tube_A(x, y, Phi, R0)                           通量管（半徑 R0，裡面均勻 B）的 A
    loop_integral(xs, ys, Phi, R0)                       封閉折線的 ∮A·dx（中點法）；winding(xs, ys) 繞原點圈數；enclosed_flux(xs, ys, Phi, R0)（Green：B×面積）
    loop_path(s, kind)                                   場景用的幾條封閉曲線（kind ∈ "around", "outside", "double", "cut"）
    slit_geometry()；two_path_phase(Phi, y_screen)       兩條折線路徑的 ∫A 相位差（= Φ）；slit_intensity(y, Phi)；fringe_shift(Phi) = Φ/Φ₀
  §8 磁單極（L07）
    cap_flux(theta_c, g=1) = g(1 − cos θ_c)/2 = Ωg/4π；cap_flux_numeric（數值積分）
    dirac_phases(theta_c, qg)                            (相位_S, 相位_S′)（弧度；差 = qg/ħ）
    A_north(theta, r=1, g=1) = (g/4πr) tan(θ/2)；A_south = −(g/4πr) cot(θ/2)；alpha_NS(phi, g) = gφ/2π
    curl_r(Aphi_func, theta, r)                          數值旋度的徑向分量
    monopole_traj(kappa=-2√2, b=1, v=1, T=40, n=2001)    電荷繞單極（κ = qg/4π，m = 1）：dict(t, X, V, J, chi, sweep)；已轉到 Ĵ = +z
    cone_sweep(T, b, v, chi)                             [−T, T] 繞軸轉過的角度（解析：2 arctan(vT/b)/sin χ）
  §9 自旋（L08）
    bloch(theta, phi)；precess(theta, phi, omega, t)（解析 Bloch 向量）；precess_expm（矩陣指數，第二種算法）
    C2_exact()、C3_exact()（mpmath 解析式）；G_COEF（文獻值）；g_partial(k)（到 k 階的 g）；g_gaps()（|g_k − g_exp|）
    zeeman_n2(B)                                         氫 n = 2 的 8 個態：list of (l, ml, ms, ΔE eV)；zeeman_mult() = {−2:1, −1:2, 0:2, 1:2, 2:1}
  數字：screen_numbers()（場景與導讀用的每一個數字）；check()
執行：在 codes\\ 裡 python utils/landau.py（check）；python utils/landau.py --build（重做 data\\*.npz）
"""
from __future__ import annotations

import json
import math
import pathlib
import sys
import time

import numpy as np
from scipy import integrate, linalg, sparse, special
from scipy.sparse.linalg import expm_multiply

DATA = pathlib.Path(__file__).resolve().parent / "data"
TWO_PI = 2 * math.pi

# --------------------------------------------------------------------- SI 常數（CODATA 2018）
E_CH = 1.602176634e-19            # C（定義值）
H_PL = 6.62607015e-34             # J s（定義值）
HBAR = H_PL / TWO_PI
M_E = 9.1093837015e-31            # kg
ALPHA = 1 / 137.035999084
RYD_EV = 13.605693122994          # eV
G_P = 5.5856946893                # 質子 g 因子
G_N = -3.82608545                 # 中子 g 因子
AE_EXP = 1.15965218128e-3         # 電子 a_e = (g−2)/2（CODATA 2018）
AE_SIG = 0.00000000000018         # 標準不確定度
MU_B = E_CH * HBAR / (2 * M_E)    # J/T
MU_B_EV = MU_B / E_CH             # eV/T


def si_numbers():
    d = {}
    d["lB_1T"] = math.sqrt(HBAR / (E_CH * 1.0))                    # m
    d["deg_01T_1cm2"] = E_CH * 0.1 * 1e-4 / H_PL                    # eBA/h
    d["deg_1T_1cm2"] = E_CH * 1.0 * 1e-4 / H_PL
    d["tong_ratio"] = 1e10 / d["deg_01T_1cm2"]                      # 講義的「10^10」偏多幾倍
    d["h_over_e2"] = H_PL / E_CH ** 2                               # Ω
    d["Phi0"] = H_PL / E_CH                                         # Wb（= Dirac 最小磁荷 h/e）
    d["muB_eV"] = MU_B_EV
    d["muB_J"] = MU_B
    d["E21_eV"] = RYD_EV * (1 - 1 / 4)
    return d


# =================================================================== §1 古典
def cyclotron(t, v, B=1.0, start=(0.0, 0.0), heading=0.0):
    """解析圓周（q = m = 1、B 沿 +z、順時針）。回傳 (x, y, vx, vy)。"""
    t = np.asarray(t, float)
    w = B
    c, s = math.cos(heading), math.sin(heading)
    # 速度向量以 −ω 旋轉：v(t) = v R(−ωt) ê
    vx = v * (c * np.cos(w * t) + s * np.sin(w * t))
    vy = v * (s * np.cos(w * t) - c * np.sin(w * t))
    x = start[0] + v / w * (c * np.sin(w * t) - s * (np.cos(w * t) - 1))
    y = start[1] + v / w * (s * np.sin(w * t) + c * (np.cos(w * t) - 1))
    return x, y, vx, vy


def tong_orbit(t, X=0.8, Y=0.3, R=1.0, B=1.0, t0=0.0):
    """Tong (1.4)：x = X + R sin ω(t−t₀)、y = Y + R cos ω(t−t₀)（順時針）。回傳 (x, y, vx, vy)。"""
    s = B * (np.asarray(t, float) - t0)
    return X + R * np.sin(s), Y + R * np.cos(s), R * B * np.cos(s), -R * B * np.sin(s)


def strip_demo(m, B=1.0):
    """L03 的長條疊加：m 個 ks = linspace(−4, 4, m)（m = 1 時只有 k = 0），權重 e^{−k²/2}Δk。回傳 (ks, w)。"""
    if m == 1:
        return np.array([0.0]), np.array([1.0])
    ks = np.linspace(-4, 4, m)
    return ks, np.exp(-ks ** 2 / 2) * (ks[1] - ks[0])


def cyclotron_center(v, B=1.0, start=(0.0, 0.0), heading=0.0):
    c, s = math.cos(heading), math.sin(heading)
    R = v / B
    return start[0] + R * s, start[1] - R * c


def lorentz_ode(t, v, B=1.0, start=(0.0, 0.0), heading=0.0):
    """數值積分 ẍ = B ẏ、ÿ = −B ẋ（DOP853）。回傳 (x, y, vx, vy)。"""
    t = np.asarray(t, float)
    y0 = [start[0], start[1], v * math.cos(heading), v * math.sin(heading)]
    sol = integrate.solve_ivp(lambda _, u: [u[2], u[3], B * u[3], -B * u[2]], (t[0], t[-1]), y0, t_eval=t,
                              method="DOP853", rtol=1e-12, atol=1e-13)
    return sol.y


def canonical_p(x, y, vx, vy, B=1.0, gauge="landau"):
    if gauge == "landau":
        return vx + 0 * x, vy + B * x
    return vx - B * y / 2, vy + B * x / 2


def gauge_alpha(x, y, B=1.0):
    return -B * np.asarray(x) * np.asarray(y) / 2


def euler_lagrange_sympy():
    """L = ½(ẋ²+ẏ²) + q(ẋA_x + ẏA_y)，A = (0, Bx)：回傳 (EL_x, EL_y) 減去 (1.3) 後的式子（應化簡為 0）。"""
    import sympy as sp
    t, q, B, m = sp.symbols("t q B m", positive=True)
    x, y = sp.Function("x")(t), sp.Function("y")(t)
    Ax, Ay = 0, B * x
    L = m * (x.diff(t) ** 2 + y.diff(t) ** 2) / 2 + q * (x.diff(t) * Ax + y.diff(t) * Ay)
    el = [sp.diff(L.diff(c.diff(t)), t) - L.diff(c) for c in (x, y)]
    lorentz = [m * x.diff(t, 2) - q * B * y.diff(t), m * y.diff(t, 2) + q * B * x.diff(t)]
    return [sp.simplify(e - f) for e, f in zip(el, lorentz)]


# =================================================================== §2 格點規範
def _grid(n, h):
    c = (np.arange(n) - (n - 1) / 2) * h
    X, Y = np.meshgrid(c, c, indexing="ij")              # X[i, j] = x_i、Y[i, j] = y_j
    return X, Y


def lattice_H(n=111, h=0.1, B=1.0, gauge="sym"):
    """
    Peierls 哈密頓量 (Hψ)(r) = Σ_e −t[e^{−iθ_{r→r+e}} ψ(r+e) − ψ(r)]，t = 1/2h²，θ = ∫A·dl（直線段，精確積分）。
    兩種規範的 θ 差 α(r') − α(r)，所以 H_sym = U H_landau U†（U = e^{iα}）在格點上精確成立。邊界：硬牆。
    """
    X, Y = _grid(n, h)
    t = 1 / (2 * h * h)
    idx = np.arange(n * n).reshape(n, n)
    rows, cols, vals = [], [], []
    # x 方向的鍵 (i, j) → (i+1, j)
    xm, ym = X[:-1, :] + h / 2, Y[:-1, :]
    th_x = np.zeros_like(xm) if gauge == "landau" else -B * ym * h / 2
    # y 方向的鍵 (i, j) → (i, j+1)
    xg = X[:, :-1]
    th_y = B * xg * h if gauge == "landau" else B * xg * h / 2
    for a, b, th in ((idx[:-1, :], idx[1:, :], th_x), (idx[:, :-1], idx[:, 1:], th_y)):
        a, b, th = a.ravel(), b.ravel(), th.ravel()
        rows += [a, b]
        cols += [b, a]
        vals += [-t * np.exp(-1j * th), -t * np.exp(1j * th)]
    rows = np.concatenate(rows + [idx.ravel()])
    cols = np.concatenate(cols + [idx.ravel()])
    vals = np.concatenate(vals + [np.full(n * n, 4 * t, complex)])
    H = sparse.csr_matrix((vals, (rows, cols)), shape=(n * n, n * n))
    return H, X, Y


def A_field(x, y, B=1.0, gauge="sym"):
    if gauge == "landau":
        return 0 * x, B * x
    return -B * y / 2, B * x / 2


def packet0(X, Y, B=1.0, r0=(0.0, 1.5), k=(1.5, 0.0), gauge="sym"):
    """迴旋相干態：對稱規範下 e^{−|r−r0|²/4l²} e^{iA_sym(r0)·r} e^{ik·r}（機械速度 k）；landau 規範再乘 e^{−iα}。"""
    l2 = 1 / B
    ax, ay = A_field(r0[0], r0[1], B, "sym")
    psi = np.exp(-((X - r0[0]) ** 2 + (Y - r0[1]) ** 2) / (4 * l2) + 1j * ((ax + k[0]) * X + (ay + k[1]) * Y))
    if gauge == "landau":
        psi = psi * np.exp(-1j * gauge_alpha(X, Y, B))
    return psi / np.sqrt((np.abs(psi) ** 2).sum())


def _packet_compute(n_frames=25, n=111, h=0.1, B=1.0, R=1.5):
    T = TWO_PI / B
    out = {}
    for g in ("landau", "sym"):
        H, X, Y = lattice_H(n, h, B, g)
        psi0 = packet0(X, Y, B, (0.0, R), (R * B, 0.0), g).ravel()
        frames = expm_multiply(-1j * H, psi0, start=0.0, stop=T, num=n_frames, endpoint=True)
        out[g] = frames.reshape(n_frames, n, n)
    X, Y = _grid(n, h)
    dL, dS = np.abs(out["landau"]) ** 2, np.abs(out["sym"]) ** 2
    U = np.exp(1j * gauge_alpha(X, Y, B))
    res = dict(t=np.linspace(0, T, n_frames), X=X, Y=Y, dens_L=dL / h ** 2, dens_S=dS / h ** 2,
               phase_L=np.angle(out["landau"]), phase_S=np.angle(out["sym"]),
               cx=(dS * X).sum(axis=(1, 2)), cy=(dS * Y).sum(axis=(1, 2)),
               diff_max=float(np.abs(dL - dS).max()),
               gauge_err=float(np.abs(out["sym"] - U * out["landau"]).max()))
    res["return_err"] = float(math.hypot(res["cx"][-1] - res["cx"][0], res["cy"][-1] - res["cy"][0]))
    res["diameter"] = float(max(res["cy"].max() - res["cy"].min(), res["cx"].max() - res["cx"].min()))
    return res


def packet_run(n_frames=25, n=111, h=0.1, B=1.0, R=1.5, use_cache=True):
    f = DATA / "packet.npz"
    if use_cache and f.exists() and (n_frames, n, h, B, R) == (25, 111, 0.1, 1.0, 1.5):
        z = np.load(f)
        return {k: (z[k] if z[k].ndim else float(z[k])) for k in z.files}
    return _packet_compute(n_frames, n, h, B, R)


# =================================================================== §3 Landau 規範
def landau_energy(n, B=1.0):
    return B * (np.asarray(n) + 0.5)


def center(k, B=1.0):
    return k / B


def potential_k(x, k, B=1.0):
    return 0.5 * B * B * (np.asarray(x) - k / B) ** 2


def landau_psi(n, k, x, B=1.0):
    """歸一的 Hermite 函數 φ_n(x − k l²)（l = 1/√B）。"""
    l = 1 / math.sqrt(B)
    u = (np.asarray(x, float) - k * l * l) / l
    c = 1 / math.sqrt(2.0 ** n * math.factorial(n) * math.sqrt(math.pi) * l)
    return c * special.eval_hermite(n, u) * np.exp(-u * u / 2)


def fd_levels(k=0.0, B=1.0, n_levels=4, L=10.0, N=1200):
    x = np.linspace(-L, L, N)
    h = x[1] - x[0]
    d = 1 / h ** 2 + potential_k(x, k, B)
    e = np.full(N - 1, -0.5 / h ** 2)
    E, V = linalg.eigh_tridiagonal(d, e, select="i", select_range=(0, n_levels - 1))
    return E, x, V / math.sqrt(h)


def strip_sum(x, y, ks, w, B=1.0):
    x, y = np.asarray(x, float), np.asarray(y, float)
    psi = np.zeros(np.broadcast(x, y).shape, complex)
    for kk, ww in zip(ks, w):
        psi = psi + ww * np.exp(1j * kk * y) * landau_psi(0, kk, x, B)
    return psi


def strip_gauss_closed(x, y, s=1.0, B=1.0):
    """∫ dk e^{−k²/2s²} e^{iky} φ₀(x − k/B)（B = 1 時的閉式；一般 B 先換成 l 單位）。"""
    l = 1 / math.sqrt(B)
    X, Yv, S = np.asarray(x) / l, np.asarray(y) / l, s * l      # 無因次
    a = 0.5 * (1 / S ** 2 + 1)
    b = X + 1j * Yv
    pref = math.pi ** -0.25 / math.sqrt(l) * math.sqrt(math.pi / a) / l
    return pref * np.exp(b * b / (4 * a) - X * X / 2)


# =================================================================== §4 簡併度
def degeneracy_SI(B, area):
    return E_CH * B * area / H_PL


def ky_count(Lx, Ly, B=1.0):
    return Lx * Ly * B / TWO_PI


def torus_H(L, n_phi, t=1.0):
    """L×L 環面（格距 1），每個小方格通量 α = n_phi/L²（以 Φ₀ 計）；Landau 規範＋接縫相位，所有方格（含接縫）都是 α。"""
    al = n_phi / (L * L)
    N = L * L
    H = np.zeros((N, N), complex)
    ix = lambda x, y: (x % L) * L + (y % L)
    for x in range(L):
        for y in range(L):
            a = ix(x, y)
            b = ix(x, y + 1)                                   # y 方向：相位 2πα x
            H[b, a] += -t * np.exp(-1j * TWO_PI * al * x)
            b = ix(x + 1, y)                                   # x 方向：只有接縫有相位
            th = -TWO_PI * n_phi * y / L if x == L - 1 else 0.0
            H[b, a] += -t * np.exp(-1j * th)
    H = H + H.conj().T
    return H


def torus_levels(n_phi, L=48, n_levels=3, t=1.0):
    E = linalg.eigvalsh(torus_H(L, n_phi, t))
    wc = 4 * math.pi * n_phi / (L * L) * t                       # ω_c = 4πα t（有效質量 1/2t）
    e = (E - E[0]) / wc
    # 依能隙分群：相鄰差 > 0.3 ω_c 就是新的一群
    gaps = np.where(np.diff(E) > 0.3 * wc)[0]
    edges = np.concatenate([[-1], gaps])[: n_levels + 1]
    counts = [int(edges[i + 1] - edges[i]) for i in range(n_levels)]
    # 第二種數法：能量窗 [n ω_c, (n+1) ω_c)（量 E − (−4t)，不靠能隙位置）
    e2 = (E + 4 * t) / wc
    counts2 = [int(((e2 >= nn) & (e2 < nn + 1)).sum()) for nn in range(n_levels)]
    means, widths = [], []
    for i in range(n_levels):
        blk = e2[edges[i] + 1: edges[i + 1] + 1]
        means.append(float(blk.mean()))
        widths.append(float(blk.max() - blk.min()))
    return dict(counts=counts, counts_window=counts2, E_over_wc=means, width=widths,
                gap=float(np.diff(E)[gaps[:n_levels]].min() / wc))


def torus_scan(n_list=tuple(range(2, 15)), L=48, use_cache=True):
    f = DATA / "torus.npz"
    if use_cache and f.exists() and tuple(n_list) == tuple(range(2, 15)) and L == 48:
        z = np.load(f)
        return dict(n_phi=z["n_phi"], counts=z["counts"], E=z["E"], counts_window=z["counts_window"])
    rs = [torus_levels(nn, L) for nn in n_list]
    return dict(n_phi=np.array(n_list), counts=np.array([r["counts"] for r in rs]),
                E=np.array([r["E_over_wc"] for r in rs]), counts_window=np.array([r["counts_window"] for r in rs]))


# =================================================================== §5 對稱規範
def lll_state(M, x, y, B=1.0):
    l2 = 1 / B
    w = np.asarray(x) + 1j * np.asarray(y)
    norm = math.sqrt(TWO_PI * (2 * l2) ** M * math.factorial(M) * l2)
    return w ** M * np.exp(-np.abs(w) ** 2 / (4 * l2)) / norm


def sym_state(n, M, x, y, B=1.0):
    """第 n 個 Landau 能階、L_z = M ≥ 0 的態：r^M e^{iMθ} L_n^M(r²/2l²) e^{−r²/4l²}（歸一）。"""
    l2 = 1 / B
    w = np.asarray(x) + 1j * np.asarray(y)
    u = np.abs(w) ** 2 / (2 * l2)
    norm = math.sqrt(TWO_PI * l2 * (2 * l2) ** M * math.factorial(n + M) / math.factorial(n))
    return w ** M * special.eval_genlaguerre(n, M, u) * np.exp(-u / 2) / norm


def ring_radius(M, B=1.0):
    return math.sqrt(2 * M / B)


def radial_peak(M, B=1.0):
    return math.sqrt((2 * M + 1) / B)


def radial_prob(M, r, B=1.0):
    l2 = 1 / B
    r = np.asarray(r, float)
    u = r * r / (2 * l2)
    return r / l2 * np.exp(M * np.log(np.maximum(u, 1e-300)) - u - special.gammaln(M + 1)) if M else r / l2 * np.exp(-u)


def density_partial(M_max, r, B=1.0):
    """2πl² Σ_{M=0}^{M_max} |ψ_M(r)|² = Q(M_max+1, r²/2l²)（正規化不完全 Gamma）。"""
    u = np.asarray(r, float) ** 2 * B / 2
    return special.gammaincc(M_max + 1, u)


def density_partial_sum(M_max, r, B=1.0):
    """同上，逐項相加（第二種算法）。"""
    u = np.asarray(r, float) ** 2 * B / 2
    tot = np.zeros_like(u)
    term = np.exp(-u)
    for M in range(M_max + 1):
        tot = tot + term
        term = term * u / (M + 1)
    return tot


def states_in_disc(R, B=1.0):
    return R * R * B / 2


def lll_poly(roots, x, y, B=1.0):
    w = np.asarray(x) + 1j * np.asarray(y)
    f = np.ones_like(w)
    for a in roots:
        f = f * (w - a)
    return f * np.exp(-np.abs(w) ** 2 * B / 4)


def roots_path(s):
    """L04 的三個根：s ∈ [0, 1] 各自沿小圓移動。回傳三個複數。"""
    base = [1.6 + 0.6j, -1.4 + 1.2j, -0.3 - 1.7j]
    rad = [0.9, 0.8, 1.0]
    sp = [1, -1, 2]
    return [b + r * (np.exp(1j * TWO_PI * k * s) - 1) for b, r, k in zip(base, rad, sp)]


def lattice_energy(psi, h, B=1.0, gauge="sym"):
    n = psi.shape[0]
    H, _, _ = lattice_H(n, h, B, gauge)
    v = psi.ravel()
    Hv = H @ v
    E = float(np.vdot(v, Hv).real / np.vdot(v, v).real)
    res = float(np.linalg.norm(Hv - E * v) / np.linalg.norm(v))
    return E, res


def lz_numeric(psi, X, Y, h):
    """⟨L_z⟩ = ⟨−i(x∂_y − y∂_x)⟩（中央差分）。"""
    dx = np.gradient(psi, h, axis=0)
    dy = np.gradient(psi, h, axis=1)
    Lpsi = -1j * (X * dy - Y * dx)
    return float((np.vdot(psi, Lpsi) / np.vdot(psi, psi)).real)


# =================================================================== §6 量子霍爾（SI）
GAAS = dict(n=3e15, m_eff=0.067)          # n：m⁻²（= 3×10¹¹ cm⁻²）；m*：以 m_e 計
R_K = H_PL / E_CH ** 2


def hbar_wc_meV(B, m_eff=GAAS["m_eff"]):
    return HBAR * E_CH * np.asarray(B, float) / (m_eff * M_E) / E_CH * 1e3


def filling(B, n=GAAS["n"]):
    return n * H_PL / (E_CH * np.asarray(B, float))


def B_at_nu(nu, n=GAAS["n"]):
    return n * H_PL / (E_CH * nu)


def landau_fan_meV(B, n_levels=6, m_eff=GAAS["m_eff"]):
    return np.array([hbar_wc_meV(B, m_eff) * (k + 0.5) for k in range(n_levels)])


def EF0_meV(n=GAAS["n"], m_eff=GAAS["m_eff"]):
    """B = 0 的費米能（不計自旋）：2πħ²n/m*。"""
    return TWO_PI * HBAR ** 2 * n / (m_eff * M_E) / E_CH * 1e3


def fermi_meV(B, n=GAAS["n"], m_eff=GAAS["m_eff"]):
    """T = 0、能階沒有寬度：最高的（部分填滿的）能階 = floor(ν)。ν 剛好是整數時取右極限（B 稍大）。"""
    nu = filling(B, n)
    top = np.ceil(nu - 1e-12) - 1
    return hbar_wc_meV(B, m_eff) * (top + 0.5)


def fermi_meV_numeric(B, n=GAAS["n"], m_eff=GAAS["m_eff"], width=0.004):
    """第二種算法：每個能階是寬 width·ħω_c 的高斯，裝 eB/h 個態；二分法找 E_F 使總數 = n。"""
    out = []
    for b in np.atleast_1d(B):
        hw = float(hbar_wc_meV(b, m_eff))
        cap = E_CH * b / H_PL
        levels = hw * (np.arange(400) + 0.5)
        count = lambda E: cap * (0.5 * special.erfc(-(E - levels) / (math.sqrt(2) * width * hw))).sum() - n
        lo, hi = 0.0, levels[-1]
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if count(mid) < 0 else (lo, mid)
        out.append(0.5 * (lo + hi))
    return np.array(out)


def qhe_toy(B, gamma=0.15, ext=0.08, n=GAAS["n"], sxx_scale=0.5):
    """
    示意模型（不是講義內容）：每個 Landau 能階展寬成高斯（寬 γħω_c），只有中心 ±ext·ħω_c 的態「延展」能導電。
    費米能由固定的電子數決定。σ_xy（e²/h）= 已填滿的延展態比例的總和；σ_xx ∝ 費米能處的延展態密度。
    ρ = σ⁻¹：ρ_xy = σ_xy/(σ_xx² + σ_xy²)、ρ_xx = σ_xx/(σ_xx² + σ_xy²)（單位 h/e²，ρ_xy 另給 Ω）。
    平台上 σ_xx = 0，所以 ρ_xx = 0、ρ_xy = h/(νe²) 精確。
    """
    B = np.atleast_1d(np.asarray(B, float))
    nu = filling(B, n)
    sxy = np.zeros_like(B)
    sxx = np.zeros_like(B)
    for i, b in enumerate(B):
        # 以 ħω_c 為單位：能階在 k + ½，填充 ν；把 E_F 解出來（高斯 DOS 的累積 = ν）
        ks = np.arange(60) + 0.5
        cum = lambda E: (0.5 * special.erfc(-(E - ks) / (math.sqrt(2) * gamma))).sum() - nu[i]
        lo, hi = 0.0, 61.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if cum(mid) < 0 else (lo, mid)
        EF = 0.5 * (lo + hi)
        u = (EF - ks) / ext                       # 延展窗內 −1..1
        frac = np.clip((u + 1) / 2, 0, 1)
        frac = frac * frac * (3 - 2 * frac)        # 平滑的 0→1
        sxy[i] = frac.sum()
        inside = np.abs(u) < 1
        sxx[i] = sxx_scale * (np.where(inside, 1 - u * u, 0.0)).sum()
    den = sxx ** 2 + sxy ** 2
    rho_xy = np.where(den > 0, sxy / np.where(den > 0, den, 1), np.inf)
    rho_xx = np.where(den > 0, sxx / np.where(den > 0, den, 1), 0.0)
    return dict(B=B, nu=nu, sigma_xy=sxy, sigma_xx=sxx, rho_xy=rho_xy * R_K, rho_xx=rho_xx,
                classical=B / (n * E_CH))


def qhe_plateaus(B_lo=1.0, B_hi=14.0, n_pts=2601, **kw):
    """示意模型的平台範圍：{ν: (B_min, B_max)}（ρ_xx = 0 且 ρ_xy = h/νe² 的 B 區間，T）。"""
    Bs = np.linspace(B_lo, B_hi, n_pts)
    t = qhe_toy(Bs, **kw)
    out = {}
    for k in range(1, 9):
        m = (np.abs(t["rho_xy"] - R_K / k) < 1e-6) & (t["rho_xx"] == 0)
        if m.any():
            out[k] = (float(Bs[m].min()), float(Bs[m].max()))
    return out


# =================================================================== §7 Aharonov–Bohm
def ab_energy(n, Phi, r=1.0):
    return (np.asarray(n) - np.asarray(Phi) / TWO_PI) ** 2 / (2 * r * r)


def ab_ground(Phi):
    return np.round(np.asarray(Phi) / TWO_PI).astype(int)


def ab_lattice(N, Phi, r=1.0):
    """N 點環（格距 a = 2πr/N，t = 1/2a²），每條鍵 Peierls 相位 Φ/N；回傳排序後的特徵值。"""
    a = TWO_PI * r / N
    t = 1 / (2 * a * a)
    H = np.zeros((N, N), complex)
    for j in range(N):
        H[(j + 1) % N, j] += -t * np.exp(-1j * Phi / N)
    H = H + H.conj().T + 2 * t * np.eye(N)
    return np.sort(linalg.eigvalsh(H))


def ab_lattice_closed(N, Phi, n, r=1.0):
    a = TWO_PI * r / N
    return 2 / (2 * a * a) * (1 - np.cos((TWO_PI * np.asarray(n) - Phi) / N))


def flux_tube_A(x, y, Phi=1.0, R0=0.3):
    x, y = np.asarray(x, float), np.asarray(y, float)
    r2 = x * x + y * y
    g = np.where(r2 < R0 * R0, 1 / (R0 * R0), 1 / np.where(r2 > 0, r2, 1))
    return -y * g * Phi / TWO_PI, x * g * Phi / TWO_PI


def loop_integral(xs, ys, Phi=1.0, R0=0.3):
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    if xs[0] != xs[-1] or ys[0] != ys[-1]:
        xs, ys = np.append(xs, xs[0]), np.append(ys, ys[0])
    xm, ym = (xs[1:] + xs[:-1]) / 2, (ys[1:] + ys[:-1]) / 2
    ax, ay = flux_tube_A(xm, ym, Phi, R0)
    return float((ax * np.diff(xs) + ay * np.diff(ys)).sum())


def winding(xs, ys):
    ang = np.unwrap(np.arctan2(ys, xs))
    if xs[0] != xs[-1] or ys[0] != ys[-1]:
        ang = np.unwrap(np.arctan2(np.append(ys, ys[0]), np.append(xs, xs[0])))
    return float((ang[-1] - ang[0]) / TWO_PI)


def enclosed_flux(xs, ys, Phi=1.0, R0=0.3, n=801):
    """Green 定理的另一種算法：B × (曲線內部 ∩ 通量管) 的面積（格點計數，正向＝逆時針）。"""
    from matplotlib.path import Path
    c = np.linspace(-R0, R0, n)
    X, Y = np.meshgrid(c, c)
    inside_tube = X * X + Y * Y < R0 * R0
    pts = np.column_stack([X.ravel(), Y.ravel()])
    inside = Path(np.column_stack([xs, ys])).contains_points(pts).reshape(X.shape)
    area = (inside & inside_tube).sum() * (c[1] - c[0]) ** 2
    orient = np.sign(0.5 * np.sum(np.asarray(xs) * np.roll(ys, -1) - np.roll(xs, -1) * np.asarray(ys)))
    return float(orient * Phi / (math.pi * R0 * R0) * area)


def loop_path(s, kind="around", n=1200):
    """場景用的封閉曲線（逆時針）：around 圈住原點的歪圓；outside 不圈住；double 繞兩圈；cut 切過通量管（R0 = 0.3）。
    s 讓曲線變形（0..1）。"""
    u = np.linspace(0, TWO_PI, n)
    if kind == "around":
        r = 1.2 + 0.35 * np.sin(3 * u + TWO_PI * s) + 0.15 * np.cos(2 * u)
        return 0.3 * math.sin(TWO_PI * s) + r * np.cos(u), 0.2 + r * np.sin(u)
    if kind == "outside":
        r = 0.8 + 0.2 * np.sin(2 * u + TWO_PI * s)
        return 2.2 + r * np.cos(u), 0.6 * math.sin(TWO_PI * s) + r * np.sin(u)
    if kind == "double":
        u = np.linspace(0, 2 * TWO_PI, 2 * n)
        r = 1.0 + 0.25 * u / (2 * TWO_PI) + 0.1 * np.sin(5 * u)
        return r * np.cos(u), r * np.sin(u)
    if kind == "cut":
        r = 0.7
        return 0.7 + 0.1 * math.sin(TWO_PI * s) + r * np.cos(u), r * np.sin(u)
    raise ValueError(kind)


def slit_geometry():
    """雙狹縫（畫面座標的參考值）：源在 (−4, 0)、狹縫 (0, ±0.6)、螢幕 x = 4、螺線管在 (0.6, 0)（牆後、兩條路徑之間）。"""
    return dict(source=(-4.0, 0.0), slits=((0.0, 0.6), (0.0, -0.6)), screen_x=4.0, solenoid=(0.6, 0.0),
                R0=0.12, spacing=1.0)


def _polyline_integral(pts, Phi, R0, center, n_sub=4000):
    tot = 0.0
    for p, q in zip(pts[:-1], pts[1:]):
        s = (np.arange(n_sub) + 0.5) / n_sub
        xm = p[0] + (q[0] - p[0]) * s - center[0]
        ym = p[1] + (q[1] - p[1]) * s - center[1]
        ax, ay = flux_tube_A(xm, ym, Phi, R0)
        tot += float((ax * (q[0] - p[0]) + ay * (q[1] - p[1])).sum() / n_sub)
    return tot


def two_path_phase(Phi, y_screen=0.0):
    """兩條路徑（源 → 上／下狹縫 → 螢幕點）的 q∫A·dx 之差（上減下；ħ = q = 1）。等於 −Φ（上路徑在螺線管上方往右走＝順時針）。"""
    g = slit_geometry()
    end = (g["screen_x"], y_screen)
    up = [g["source"], g["slits"][0], end]
    dn = [g["source"], g["slits"][1], end]
    return _polyline_integral(up, Phi, g["R0"], g["solenoid"]) - _polyline_integral(dn, Phi, g["R0"], g["solenoid"])


def slit_intensity(y, Phi, spacing=1.0):
    """
    遠場：上路徑減下路徑的相位 = −k d y/L + q∫_上A − q∫_下A = −2πy/Δy − Φ（two_path_phase = −Φ），
    所以 I(y) = cos²(π y/Δy + Φ/2)（Φ₀ = 2π）：Φ 增加時條紋往 −y（下）滑 Φ/Φ₀ 個間距（螺線管在 slit_geometry 的位置、Φ > 0＝B 出紙面）。
    """
    return np.cos(math.pi * np.asarray(y) / spacing + Phi / 2) ** 2


def fringe_shift(Phi):
    """條紋滑動的間距數（大小；方向往 −y）。"""
    return Phi / TWO_PI


# =================================================================== §8 磁單極
def cap_flux(theta_c, g=1.0):
    return g * (1 - np.cos(theta_c)) / 2


def cap_flux_numeric(theta_c, g=1.0):
    return integrate.dblquad(lambda th, ph: g / (4 * math.pi) * math.sin(th), 0, TWO_PI, 0, theta_c)[0]


def dirac_phases(theta_c, qg):
    """路徑 C（緯度 θ_c）用北邊曲面 S 與南邊曲面 S′ 算的相位（ħ = 1）。差 = qg。"""
    ps = qg * (1 - math.cos(theta_c)) / 2
    pS = -qg * (1 + math.cos(theta_c)) / 2
    return ps, pS


def A_north(theta, r=1.0, g=1.0):
    return g / (4 * math.pi * r) * np.tan(np.asarray(theta) / 2)


def A_south(theta, r=1.0, g=1.0):
    return -g / (4 * math.pi * r) / np.tan(np.asarray(theta) / 2)


def alpha_NS(phi, g=1.0):
    return g * np.asarray(phi) / TWO_PI


def curl_r(Aphi, theta, r=1.0, d=1e-5):
    """B_r = (1/r sinθ) ∂_θ(sinθ A_φ)（中央差分）。"""
    f = lambda th: math.sin(th) * float(Aphi(th, r))
    return (f(theta + d) - f(theta - d)) / (2 * d) / (r * math.sin(theta))


def cone_sweep(T, b, v, chi):
    return 2 * math.atan(v * T / b) / math.sin(chi)


def monopole_traj(kappa=-2 * math.sqrt(2), b=1.0, v=1.0, T=40.0, n=2001):
    """
    ẍ = κ ẋ × x / r³（κ = qg/4π，m = 1；F = q ẋ × B、B = g x/4πr³）。t = 0 在最近點 x = (b, 0, 0)、ẋ = (0, v, 0)。
    守恆：J = x × ẋ − κ r̂（Tong §1.4.3）。回傳的 X、V、J 已旋轉到 Ĵ = +z；κ < 0（例如電子 q < 0、g > 0）時
    r̂·Ĵ = −κ/|J| > 0，軌跡在以 +Ĵ 為軸、半頂角 χ（cos χ = |κ|/|J|）的圓錐上。
    """
    def rhs(_, u):
        x, vv = u[:3], u[3:]
        r3 = np.linalg.norm(x) ** 3
        return np.concatenate([vv, kappa * np.cross(vv, x) / r3])
    u0 = np.array([b, 0, 0, 0, v, 0], float)
    ts = np.linspace(0, T, n // 2 + 1)
    fw = integrate.solve_ivp(rhs, (0, T), u0, t_eval=ts, method="DOP853", rtol=1e-12, atol=1e-12).y
    bw = integrate.solve_ivp(rhs, (0, -T), u0, t_eval=-ts, method="DOP853", rtol=1e-12, atol=1e-12).y
    U = np.concatenate([bw[:, ::-1][:, :-1], fw], axis=1)
    t = np.concatenate([-ts[::-1][:-1], ts])
    X, V = U[:3].T, U[3:].T
    r = np.linalg.norm(X, axis=1)
    J = np.cross(X, V) - kappa * X / r[:, None]
    J0 = J[len(t) // 2]
    z = J0 / np.linalg.norm(J0)
    xa = np.cross([0, 1, 0], z) if abs(z[1]) < 0.9 else np.cross([1, 0, 0], z)
    xa /= np.linalg.norm(xa)
    ya = np.cross(z, xa)
    Rm = np.vstack([xa, ya, z])
    Xr, Vr, Jr = X @ Rm.T, V @ Rm.T, J @ Rm.T
    chi = math.acos(abs(kappa) / np.linalg.norm(J0))
    phi = np.unwrap(np.arctan2(Xr[:, 1], Xr[:, 0]))
    return dict(t=t, X=Xr, V=Vr, J=Jr, r=r, chi=chi, Jnorm=float(np.linalg.norm(J0)),
                sweep=float(abs(phi[-1] - phi[0])), J_drift=float(np.abs(J - J0).max()),
                L_mech=np.cross(X, V) @ Rm.T, speed=np.linalg.norm(V, axis=1))


# =================================================================== §9 自旋
SX = np.array([[0, 1], [1, 0]], complex)
SY = np.array([[0, -1j], [1j, 0]], complex)
SZ = np.array([[1, 0], [0, -1]], complex)


def bloch(theta, phi):
    return np.array([math.sin(theta) * math.cos(phi), math.sin(theta) * math.sin(phi), math.cos(theta)])


def precess(theta, phi, omega, t):
    """電子（q = −e、g = 2）在 B ẑ：H = (ω/2)σ_z，Bloch 向量方位角 φ + ωt、傾角不變。回傳 (n, 3)。"""
    t = np.atleast_1d(np.asarray(t, float))
    return np.stack([np.sin(theta) * np.cos(phi + omega * t), np.sin(theta) * np.sin(phi + omega * t),
                     np.full_like(t, math.cos(theta))], axis=1)


def precess_expm(theta, phi, omega, t):
    psi0 = np.array([math.cos(theta / 2), np.exp(1j * phi) * math.sin(theta / 2)])
    out = []
    for tt in np.atleast_1d(t):
        p = linalg.expm(-1j * tt * omega / 2 * SZ) @ psi0
        out.append([np.vdot(p, S @ p).real for S in (SX, SY, SZ)])
    return np.array(out)


G_COEF = {1: 0.5, 2: -0.328478965579193, 3: 1.181241456587, 4: -1.912245764}   # a_e = Σ C_k (α/π)^k（文獻值）


def C2_exact():
    import mpmath as mp
    mp.mp.dps = 30
    return float(mp.mpf(197) / 144 + mp.pi ** 2 / 12 + 3 * mp.zeta(3) / 4 - mp.pi ** 2 / 2 * mp.log(2))


def C3_exact():
    """Laporta–Remiddi (1996) 的解析式。"""
    import mpmath as mp
    mp.mp.dps = 30
    pi, z3, z5, l2 = mp.pi, mp.zeta(3), mp.zeta(5), mp.log(2)
    a4 = mp.polylog(4, mp.mpf(1) / 2)
    v = (mp.mpf(28259) / 5184 + mp.mpf(17101) / 810 * pi ** 2 - mp.mpf(298) / 9 * pi ** 2 * l2 + mp.mpf(139) / 18 * z3
         + mp.mpf(100) / 3 * (a4 + l2 ** 4 / 24 - pi ** 2 * l2 ** 2 / 24) - mp.mpf(239) / 2160 * pi ** 4
         + mp.mpf(83) / 72 * pi ** 2 * z3 - mp.mpf(215) / 24 * z5)
    return float(v)


def g_partial(k, alpha=ALPHA):
    """到第 k 階的 g = 2(1 + Σ_{j≤k} C_j (α/π)^j)；k = 0 是 Dirac 的 2。"""
    a = sum(G_COEF[j] * (alpha / math.pi) ** j for j in range(1, k + 1))
    return 2 * (1 + a)


def g_gaps(kmax=3):
    gexp = 2 * (1 + AE_EXP)
    return [abs(g_partial(k) - gexp) for k in range(kmax + 1)]


def zeeman_n2(B):
    out = []
    for l in (0, 1):
        for ml in range(-l, l + 1):
            for ms in (-0.5, 0.5):
                out.append((l, ml, ms, MU_B_EV * B * (ml + 2 * ms)))
    return out


def zeeman_mult():
    d = {}
    for l, ml, ms, _ in zeeman_n2(1.0):
        k = int(round(ml + 2 * ms))
        d[k] = d.get(k, 0) + 1
    return dict(sorted(d.items()))


# =================================================================== 畫面上的數字
def screen_numbers():
    N = {}
    si = si_numbers()
    N.update({k: si[k] for k in ("lB_1T", "deg_01T_1cm2", "deg_1T_1cm2", "tong_ratio", "h_over_e2", "Phi0", "muB_eV", "E21_eV")})
    # L01：五個速度 0.2..1.0（B = 1），週期 2π；Tong (1.4) 的軌道 X = 0.8、Y = 0.3、R = 1 → Landau 規範 p_y = B X = 0.8
    N["speeds"] = [0.2, 0.4, 0.6, 0.8, 1.0]
    N["radii"] = [v / 1.0 for v in N["speeds"]]
    N["period"] = TWO_PI
    N["radius_ratio"] = 5.0
    N["orbit_XYR"] = (0.8, 0.3, 1.0)
    N["py_landau"] = 0.8
    # L02：波包（111×111 格點、h = 0.1、B = 1、R = 1.5）
    pk = packet_run()
    N["packet_diff"] = pk["diff_max"]               # 兩種規範 |ψ|²（每格機率）的最大差
    N["packet_diameter"] = pk["diameter"]           # 2.999 → 畫面「3.00」
    N["packet_return"] = pk["return_err"]           # 0.047 → 畫面「0.05」
    E, _, _ = fd_levels(0.0)
    N["fd_err"] = float(np.abs(E - landau_energy(np.arange(4))).max())
    N["levels"] = [0.5, 1.5, 2.5, 3.5]
    # L03：簡併
    N["strip_m"] = [1, 3, 9, 41]                    # 長條數（ks = linspace(−4, 4, m)，權重 e^{−k²/2}Δk）
    N["count_example"] = ky_count(6.0, TWO_PI, 1.0)  # Lx = 6、Ly = 2π、B = 1 → 6 個座位
    sc = torus_scan()
    N["torus_n"] = [int(v) for v in sc["n_phi"]]
    N["torus_counts"] = sc["counts"].tolist()
    N["torus_E14"] = [round(float(v), 3) for v in sc["E"][-1]]     # 0.498、1.488、2.469（48×48）
    N["torus_E2"] = [round(float(v), 3) for v in sc["E"][0]]
    # L04：對稱規範
    N["ring_r"] = {M: ring_radius(M) for M in range(6)}
    N["radial_peak"] = {M: radial_peak(M) for M in range(6)}
    N["ring_area"] = TWO_PI
    N["disc_R4"] = states_in_disc(4.0)                               # 8
    n_, h_ = 181, 0.08
    Xg, Yg = _grid(n_, h_)
    N["poly_E"] = lattice_energy(lll_poly(roots_path(0.0), Xg, Yg), h_)[0]    # ≈ 0.500
    N["lll_E"] = {M: lattice_energy(lll_state(M, Xg, Yg), h_)[0] for M in (0, 3)}
    # L05：GaAs（不計自旋）
    N["hwc_1T_meV"] = float(hbar_wc_meV(1.0))                        # 1.73
    N["EF0_meV"] = EF0_meV()                                          # 21.4
    N["B_nu"] = {k: B_at_nu(k) for k in (1, 2, 3, 4, 5, 6)}           # 12.4、6.20、4.14、3.10、2.48、2.07 T
    N["R_K"] = R_K
    N["plateau_ohm"] = {k: R_K / k for k in (1, 2, 3)}                # 25813、12906、8604 Ω
    N["plateaus"] = qhe_plateaus()
    # L06：AB
    N["ab_cross_Phi"] = math.pi                                       # Φ₀/2
    N["ab_cross_E"] = float(ab_energy(0, math.pi))                    # 0.125
    N["ab_slope"] = _ab_conv_slope()                                  # −2.00
    N["fringe_quarter"] = fringe_shift(math.pi / 2)                   # 0.25
    xs, ys = loop_path(0.0, "cut")
    N["cut_loop"] = loop_integral(xs, ys, 1.0)                        # 切過通量管：介於 0 與 Φ
    # L07：單極
    N["kappa"] = -2 * math.sqrt(2)
    N["J_norm"] = 3.0
    N["chi_deg"] = math.degrees(math.asin(1 / 3))                     # 19.47°
    N["sweep_turns"] = 1.5                                            # 全程 π/sin χ = 3π
    mt = monopole_traj()
    N["sweep_T40_turns"] = mt["sweep"] / TWO_PI                       # [−40, 40] 內 1.476 圈
    N["J_drift"] = mt["J_drift"]
    # L08
    N["C2"] = G_COEF[2]
    N["C3"] = G_COEF[3]
    N["g_gaps"] = g_gaps()                                            # 2.3e-3、3.5e-6、2.95e-8、1.0e-10
    N["g_sigma"] = 2 * AE_SIG                                         # 3.6e-13
    N["zeeman_mult"] = zeeman_mult()
    N["zeeman_max_5T_meV"] = 2 * MU_B_EV * 5 * 1e3                    # 0.579
    N["gp"], N["gn"] = G_P, G_N
    N["spin_theta_deg"] = 60.0
    return N


def _ab_conv_slope():
    errs = []
    Ns = (16, 32, 64, 128)
    for Nn in Ns:
        e = ab_lattice(Nn, 1.0)[:3]
        ex = np.sort(ab_energy(np.arange(-3, 4), 1.0))[:3]
        errs.append(np.abs(e - ex).max())
    return float(np.polyfit(np.log(Ns), np.log(errs), 1)[0])


# =================================================================== 自我測試
def _sage():
    here = pathlib.Path(__file__).resolve().parent
    for sj in (here.parent / "sage_check" / "landau_sage.json", here / "data" / "landau_sage.json"):
        if sj.exists():
            return json.loads(sj.read_text(encoding="utf-8"))
    return None


def build():
    DATA.mkdir(exist_ok=True)
    t0 = time.time()
    pk = _packet_compute()
    np.savez_compressed(DATA / "packet.npz", **{k: (v.astype(np.float32) if isinstance(v, np.ndarray) and v.ndim == 3 else v)
                                               for k, v in pk.items()})
    sc = torus_scan(use_cache=False)
    np.savez_compressed(DATA / "torus.npz", **sc)
    print(f"landau --build：packet.npz、torus.npz（{time.time() - t0:.1f} 秒）")


def check():
    t0 = time.time()
    si = si_numbers()
    # ---------------- §1 古典：解析 = 數值積分；週期與速度無關；p_y^Landau = B X；EL 推導
    t = np.linspace(0, 3 * TWO_PI, 301)
    for v in (0.2, 0.6, 1.0):
        for hd in (0.0, 0.7):
            xa = np.array(cyclotron(t, v, 1.3, (0.2, -0.1), hd))
            xn = lorentz_ode(t, v, 1.3, (0.2, -0.1), hd)
            assert np.abs(xa - xn).max() < 1e-9
            X0, Y0 = cyclotron_center(v, 1.3, (0.2, -0.1), hd)
            assert np.allclose(np.hypot(xa[0] - X0, xa[1] - Y0), v / 1.3, atol=1e-12)
    for v in (0.2, 0.4, 0.6, 0.8, 1.0):
        x, y, _, _ = cyclotron(np.array([TWO_PI]), v)
        assert abs(x[0]) < 1e-12 and abs(y[0]) < 1e-12               # 同時回到原點
    x, y, vx, vy = cyclotron(np.array([0.0, math.pi / 2]), 1.0, 1.0, (0.0, 1.0), 0.0)   # (0, R) → (R, 0)：順時針
    assert abs(x[1] - 1) < 1e-12 and abs(y[1]) < 1e-12
    x, y, vx, vy = cyclotron(t, 0.8, 1.0, (0.3, 0.2), 0.4)
    X0, _ = cyclotron_center(0.8, 1.0, (0.3, 0.2), 0.4)
    _, py = canonical_p(x, y, vx, vy, 1.0, "landau")
    assert np.abs(py - 1.0 * X0).max() < 1e-12
    pxs, pys = canonical_p(x, y, vx, vy, 1.0, "sym")
    pxl, pyl = canonical_p(x, y, vx, vy, 1.0, "landau")
    assert np.allclose(pxs - pxl, -y / 2) and np.allclose(pys - pyl, -x / 2)    # 差 = ∇α，α = −xy/2
    assert all(e == 0 for e in euler_lagrange_sympy())
    xo = np.array(tong_orbit(t, 0.8, 0.3, 1.0))
    assert np.abs(xo - np.array(cyclotron(t, 1.0, 1.0, (0.8, 1.3), 0.0))).max() < 1e-12
    assert np.abs(canonical_p(*xo, 1.0, "landau")[1] - 0.8).max() < 1e-12      # 畫面 p_y = 0.8
    # ---------------- §2 格點：U H_L U† = H_S（精確）；波包
    H_L, X, Y = lattice_H(21, 0.3, 0.8, "landau")
    H_S, _, _ = lattice_H(21, 0.3, 0.8, "sym")
    U = sparse.diags(np.exp(1j * gauge_alpha(X, Y, 0.8)).ravel())
    assert abs(U @ H_L @ U.conj().T - H_S).max() < 1e-12
    pk = packet_run()
    assert pk["diff_max"] < 1e-12 and pk["gauge_err"] < 1e-10
    assert abs(pk["diameter"] - 3.0) < 0.03 and pk["return_err"] < 0.08
    # ---------------- §3 Landau 能階：有限差分 = (n+½)B；平移；疊加
    for k in (-2.0, 0.0, 1.5):
        E, x, V = fd_levels(k)
        assert np.abs(E - landau_energy(np.arange(4))).max() < 2e-3
        for nn in range(4):
            ov = abs(np.trapz(V[:, nn] * landau_psi(nn, k, x), x))
            assert abs(ov - 1) < 1e-4
    E2, _, _ = fd_levels(0.7, B=2.0)
    assert np.abs(E2 - landau_energy(np.arange(4), 2.0)).max() < 5e-3
    for nn in range(4):                                                 # 歸一（積分）
        xx = np.linspace(-12, 12, 6001)
        assert abs(np.trapz(landau_psi(nn, 0.3, xx, 1.7) ** 2, xx) - 1) < 1e-10
    xx, yy = np.meshgrid(np.linspace(-4, 4, 41), np.linspace(-4, 4, 41), indexing="ij")
    dk = 0.05
    ks = np.arange(-8, 8 + dk / 2, dk)
    num = strip_sum(xx, yy, ks, np.exp(-ks ** 2 / 2) * dk)
    assert np.abs(num - strip_gauss_closed(xx, yy, 1.0)).max() < 1e-10
    ks, w = strip_demo(41)                                              # 畫面的 41 條：|x|,|y| ≤ 4 內和閉式相對差 < 1e-4（截在 |k| = 4）
    assert np.abs(strip_sum(xx, yy, ks, w) - strip_gauss_closed(xx, yy, 1.0)).max() < 1e-4 * 1.34
    dens = np.abs(strip_gauss_closed(xx, yy, 1.0)) ** 2                  # s = 1/l：圓斑 ∝ e^{−r²/2}
    assert np.allclose(dens / dens.max(), np.exp(-(xx ** 2 + yy ** 2) / 2), atol=1e-12)
    # 疊加仍是本徵態：格點殘差只來自有限差分（h 減半，殘差約 ÷4）
    rs = []
    for n_, h_ in ((141, 0.1), (281, 0.05)):                           # 半寬 7（太小會被硬牆截斷）
        Xg, Yg = _grid(n_, h_)
        rs.append(lattice_energy(strip_gauss_closed(Xg, Yg, 1.0), h_, 1.0, "landau"))
    assert abs(rs[1][0] - 0.5) < abs(rs[0][0] - 0.5) / 3.5 and rs[0][1] < 2e-3 and rs[1][1] < rs[0][1] / 2.5
    # ---------------- §4 簡併度：環面每階 = NΦ（兩種數法）；SI
    sc = torus_scan()
    for nn, c, cw in zip(sc["n_phi"], sc["counts"], sc["counts_window"]):
        assert all(ci == nn for ci in c) and all(ci == nn for ci in cw), (nn, c, cw)
    assert np.abs(sc["E"] - (np.arange(3) + 0.5)).max() < 0.035
    assert [round(float(v), 3) for v in sc["E"][-1]] == [0.498, 1.488, 2.469]          # 研究生 NΦ = 14 的讀數（48×48）
    tl = torus_levels(14)                                               # 快取 = 重算
    assert tl["counts"] == [14, 14, 14] and np.allclose(tl["E_over_wc"], sc["E"][-1], atol=1e-12)
    tl = torus_levels(5, 20)                                            # 第二個尺寸
    assert tl["counts"] == [5, 5, 5] and max(tl["width"]) < 1e-10        # 環面：能階內精確簡併
    assert abs(si["deg_01T_1cm2"] - 2.418e9) < 1e6 and abs(ky_count(3.0, 2.0, 1.4) - 3 * 2 * 1.4 / TWO_PI) < 1e-15
    assert abs(degeneracy_SI(0.1, 1e-4) - 0.1 * 1e-4 / si["Phi0"]) < 1e-3
    # ---------------- §5 對稱規範：格點 ⟨H⟩ = ½B、⟨L_z⟩ = M；環半徑；密度 → 1/2πl²
    n_, h_ = 181, 0.08
    Xg, Yg = _grid(n_, h_)
    for M in (0, 1, 3, 5):
        psi = lll_state(M, Xg, Yg)
        assert abs((np.abs(psi) ** 2).sum() * h_ * h_ - 1) < 1e-6
        E, res = lattice_energy(psi, h_)
        assert abs(E - 0.5) < 0.01 and res < 0.05, (M, E, res)
        assert abs(lz_numeric(psi, Xg, Yg, h_) - M) < 0.02
    for nn, M in ((1, 0), (1, 2), (2, 1)):
        psi = sym_state(nn, M, Xg, Yg)
        assert abs((np.abs(psi) ** 2).sum() * h_ * h_ - 1) < 1e-6
        assert abs(lattice_energy(psi, h_)[0] - (nn + 0.5)) < 0.03
    psi = lll_poly(roots_path(0.3), Xg, Yg)
    assert abs(lattice_energy(psi, h_)[0] - 0.5) < 0.01
    rr = np.linspace(1e-6, 8, 80001)
    for M in range(6):
        d = rr ** (2 * M) * np.exp(-rr ** 2 / 2)
        assert abs(rr[np.argmax(d)] - ring_radius(M)) < 1e-3
        assert abs(rr[np.argmax(radial_prob(M, rr))] - radial_peak(M)) < 1e-3
        assert abs(np.trapz(radial_prob(M, rr), rr) - 1) < 1e-8
    for Mm in (3, 10, 40):
        assert np.abs(density_partial(Mm, rr[::100]) - density_partial_sum(Mm, rr[::100])).max() < 1e-12
    assert abs(density_partial(400, np.array([3.0]))[0] - 1) < 1e-12
    # ---------------- §6 量子霍爾
    Bs = np.linspace(1.0, 14.0, 521)
    Bt = Bs[3::20]
    fr = filling(Bt) % 1.0
    ok = (fr > 0.05) & (fr < 0.95)                                    # 遠離整數 ν（展寬只在那裡有影響）
    assert np.abs((fermi_meV(Bt) - fermi_meV_numeric(Bt)) / hbar_wc_meV(Bt))[ok].max() < 0.02
    assert abs(filling(1.0) * hbar_wc_meV(1.0) - EF0_meV()) < 1e-9          # ν = E_F0/ħω_c
    assert abs(si["lB_1T"] - 2.5656e-8) < 1e-11
    for k in (1, 2, 3):
        assert abs(filling(B_at_nu(k)) - k) < 1e-12
    toy = qhe_toy(np.array([B_at_nu(1), B_at_nu(2), B_at_nu(3)]))
    for k, rxy, rxx in zip((1, 2, 3), toy["rho_xy"], toy["rho_xx"]):
        assert abs(rxy - R_K / k) < 1e-6 and rxx == 0
    toy = qhe_toy(Bs)
    assert np.all(np.diff(toy["rho_xy"]) > -1e-6)                       # 單調不減
    pl = qhe_plateaus()
    for k in (1, 2, 3):                                                 # 平台包住整數 ν 的 B（古典直線穿過平台）
        assert pl[k][0] < B_at_nu(k) <= pl[k][1]
        i = np.argmin(np.abs(Bs - B_at_nu(k)))
        assert abs(toy["classical"][i] - toy["rho_xy"][i]) / toy["rho_xy"][i] < 0.01
    assert abs(R_K - 25812.80745) < 1e-4
    # ---------------- §7 AB
    assert np.all(ab_ground(np.array([0.4, 1.0, 3.5, 6.0, 7.0])) == [0, 0, 1, 1, 1])
    assert abs(ab_energy(0, math.pi) - ab_energy(1, math.pi)) < 1e-15 and abs(ab_energy(0, math.pi) - 0.125) < 1e-15
    for Phi in (0.0, 1.0, math.pi, 5.0):
        el = ab_lattice(24, Phi)
        cl = np.sort(ab_lattice_closed(24, Phi, np.arange(24)))
        assert np.abs(el - cl).max() < 1e-10
    s = _ab_conv_slope()
    assert -2.1 < s < -1.9, s
    for kind, wnd in (("around", 1), ("outside", 0), ("double", 2)):
        for sv in (0.0, 0.37):
            xs, ys = loop_path(sv, kind)
            assert abs(loop_integral(xs, ys, 1.0) - wnd) < 1e-4, (kind, loop_integral(xs, ys, 1.0))
            assert abs(winding(xs, ys) - wnd) < 1e-9
    xs, ys = loop_path(0.0, "cut")
    assert abs(loop_integral(xs, ys, 1.0) - enclosed_flux(xs, ys, 1.0)) < 2e-3
    assert 0.05 < loop_integral(xs, ys, 1.0) < 0.95
    d = 1e-5                                                            # 外面旋度 = 0，裡面 = Φ/πR0²
    for (px, py_), want in (((0.9, 0.4), 0.0), ((0.1, -0.05), 1 / (math.pi * 0.09))):
        cz = ((flux_tube_A(px + d, py_)[1] - flux_tube_A(px - d, py_)[1])
              - (flux_tube_A(px, py_ + d)[0] - flux_tube_A(px, py_ - d)[0])) / (2 * d)
        assert abs(cz - want) < 1e-5
    for ysc in (-2.0, 0.0, 1.3):
        assert abs(two_path_phase(1.0, ysc) + 1.0) < 1e-4
    yy = np.linspace(-0.999, 0.001, 200001)                              # 一個間距內找亮紋
    for Phi in (0.0, math.pi / 2, math.pi, 1.5 * math.pi):
        y0 = yy[np.argmax(slit_intensity(yy, Phi))]
        assert abs(y0 + fringe_shift(Phi)) < 1e-4, (Phi, y0)
    assert np.allclose(slit_intensity(yy, TWO_PI), slit_intensity(yy, 0.0))   # Φ = Φ₀ 回到原樣
    g_ = slit_geometry()                                                 # 精確幾何的相位差 → 小 y 時 = 遠場式
    for ysc in (0.05, 0.2):
        l_up = math.dist(g_["source"], g_["slits"][0]) + math.dist(g_["slits"][0], (g_["screen_x"], ysc))
        l_dn = math.dist(g_["source"], g_["slits"][1]) + math.dist(g_["slits"][1], (g_["screen_x"], ysc))
        assert abs((l_up - l_dn) - (-1.2 * ysc / 4.0)) < 2e-3
    # ---------------- §8 單極
    for th in (0.3, 1.2, 2.5):
        assert abs(cap_flux_numeric(th, 2.0) - cap_flux(th, 2.0)) < 1e-10
        Om = TWO_PI * (1 - math.cos(th))
        assert abs(cap_flux(th, 2.0) - Om * 2.0 / (4 * math.pi)) < 1e-15
        for n_q in (1, 2):
            a, b = dirac_phases(th, TWO_PI * n_q)
            assert abs(np.exp(1j * a) - np.exp(1j * b)) < 1e-12
        a, b = dirac_phases(th, 1.5 * TWO_PI)
        assert abs(np.exp(1j * a) + np.exp(1j * b)) < 1e-12               # 差半圈
        assert abs(curl_r(lambda t_, r_: A_north(t_, r_, 3.0), th, 1.7) - 3.0 / (4 * math.pi * 1.7 ** 2)) < 1e-8
        assert abs(curl_r(lambda t_, r_: A_south(t_, r_, 3.0), th, 1.7) - 3.0 / (4 * math.pi * 1.7 ** 2)) < 1e-8
        # A_N − A_S = ∇α 的 φ 分量 (1/r sinθ)∂_φ α = g/(2π r sinθ)
        assert abs(A_north(th, 1.7, 3.0) - A_south(th, 1.7, 3.0) - 3.0 / (TWO_PI * 1.7 * math.sin(th))) < 1e-12
    assert abs(TWO_PI * A_north(math.pi / 2, 1.0, 3.0) - 1.5) < 1e-12        # 北半球通量 g/2
    assert abs(-TWO_PI * A_south(math.pi / 2, 1.0, 3.0) - 1.5) < 1e-12       # 南半球 g/2
    mt = monopole_traj()
    assert mt["J_drift"] < 1e-8
    assert np.abs(mt["speed"] - 1).max() < 1e-9
    assert np.abs(mt["r"] ** 2 - (1 + mt["t"] ** 2)).max() < 1e-6          # r² = b² + v²t²：不束縛
    rhat = mt["X"] / mt["r"][:, None]
    assert np.abs(rhat[:, 2] - math.cos(mt["chi"])).max() < 1e-8           # 貼在圓錐上
    assert abs(math.sin(mt["chi"]) - 1 / 3) < 1e-10
    assert abs(mt["sweep"] - cone_sweep(40.0, 1.0, 1.0, mt["chi"])) < 1e-6
    Lm = mt["L_mech"] / np.linalg.norm(mt["L_mech"], axis=1)[:, None]
    assert np.ptp(Lm[:, 0]) > 0.5                                          # x × ẋ 的方向在變
    # ---------------- §9 自旋、g、Zeeman
    ts = np.linspace(0, 7, 15)
    assert np.abs(precess(1.1, 0.3, 2.0, ts) - precess_expm(1.1, 0.3, 2.0, ts)).max() < 1e-12
    assert abs(C2_exact() - G_COEF[2]) < 1e-12 and abs(C3_exact() - G_COEF[3]) < 1e-11
    gaps = g_gaps()
    assert gaps[0] > gaps[1] > gaps[2] > gaps[3] and gaps[3] < 2e-10
    assert zeeman_mult() == {-2: 1, -1: 2, 0: 2, 1: 2, 2: 1}
    assert abs(2 * MU_B_EV * 5 * 1e3 - 0.5788) < 1e-3 and abs(si["E21_eV"] - 10.204) < 1e-3
    assert abs(si["muB_eV"] - 5.7883818060e-5) < 1e-14
    # ---------------- 數字（研究生網頁）
    N = screen_numbers()
    assert round(N["deg_01T_1cm2"] / 1e9, 1) == 2.4 and round(N["h_over_e2"], 3) == 25812.807
    assert round(N["lB_1T"] * 1e8, 2) == 2.57 and round(N["muB_eV"] * 1e5, 2) == 5.79
    assert round(N["zeeman_max_5T_meV"], 2) == 0.58
    # ---------------- SageMath
    sg = _sage()
    if sg:
        _check_sage(sg)
    print(f"landau：古典（解析＝ODE、p_y＝BX、EL）、格點規範（UHU†＝H′、波包）、Landau 能階（FD、閉式疊加）、"
          f"環面簡併（NΦ＝2..14，兩種數法）、對稱規範（⟨H⟩、⟨L_z⟩、環半徑、密度）、霍爾（鋸齒兩種算法、平台）、AB、單極、自旋／g／Zeeman"
          f"{'、SageMath 對照（landau_sage.json）' if sg else '（Sage 未對照：找不到 landau_sage.json）'}全部驗證通過（{time.time() - t0:.1f} 秒）")
    return True


def _check_sage(sg):
    assert all(sg["landau_eig"].values()) and all(sg["lll_eig"].values()) and all(sg["lll_lz"].values())
    assert all(sg["sym_laguerre_eig"].values()) and sg["sym_expansion_zero"] and sg["lll_generic_cubic"]
    assert sg["el_lorentz_zero"] and sg["cyclotron_solves"] and sg["lll_generic_f"] and sg["nu_identity"]
    assert sg["spin_U_ok"] and sg["spin_bloch_numeric"] < 1e-12
    for n_, coeffs in sg["hermite"].items():                       # 物理學家的 Hermite 多項式係數（低次到高次）
        mine = np.polynomial.hermite.herm2poly([0] * int(n_) + [1])
        assert np.allclose(mine, [float(c) for c in coeffs])
    for M, r in sg["ring_radius"].items():
        assert abs(ring_radius(int(M)) - float(r)) < 1e-14
    for M, r in sg["radial_peak"].items():
        assert abs(radial_peak(int(M)) - float(r)) < 1e-14
    for M, v in sg["lll_norm"].items():                            # ∫|w^M e^{−|w|²/4}|² = 2π 2^M M!
        assert abs(float(v) - TWO_PI * 2 ** int(M) * math.factorial(int(M))) < 1e-9
    assert abs(sg["ab_cross_Phi"] - math.pi) < 1e-14 and abs(sg["ab_cross_E"] - 0.125) < 1e-15
    assert np.allclose(sorted(sg["ab_ring6_eigs"]), ab_lattice(6, math.pi / 3, 6 / TWO_PI), atol=1e-10)
    assert sg["monopole_curl_N"] and sg["monopole_curl_S"] and sg["monopole_gauge"]
    assert abs(sg["equator_loop_over_g"] - 1) < 1e-15
    assert sg["cap_flux_formula"]
    assert {int(k): v for k, v in sg["zeeman_mult"].items()} == zeeman_mult()
    assert abs(sg["zeeman_max_5T_meV"] - 2 * MU_B_EV * 5e3) < 1e-12
    si = si_numbers()
    for k in ("lB_1T", "deg_01T_1cm2", "h_over_e2", "Phi0", "muB_eV", "E21_eV"):
        assert abs(sg["si"][k] / si[k] - 1) < 1e-12, k
    assert abs(sg["si"]["hwc_1T_meV"] / float(hbar_wc_meV(1.0)) - 1) < 1e-12
    assert abs(sg["si"]["EF0_meV"] / EF0_meV() - 1) < 1e-12
    assert abs(sg["si"]["B_nu1"] / B_at_nu(1) - 1) < 1e-12
    assert abs(sg["C2"] - C2_exact()) < 1e-14 and abs(sg["C3"] - C3_exact()) < 1e-13
    assert sg["spin_bloch"]
    E = linalg.eigvalsh(torus_H(12, 3))
    assert np.allclose(sorted(sg["torus12_3_eigs"]), E, atol=1e-9)
    assert sg["torus12_3_counts"] == torus_levels(3, 12)["counts"][:2]
    s = sg["strip_closed"]
    for key, val in s.items():
        xv, yv = map(float, key.split(","))
        mine = strip_gauss_closed(np.array([xv]), np.array([yv]), 1.0)[0] * math.pi ** 0.25
        assert abs(mine - complex(val[0], val[1])) < 1e-12, key


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    if "--build" in sys.argv:
        build()
    check()
    print("landau：全部驗證通過")
