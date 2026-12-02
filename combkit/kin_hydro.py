# 由 combkit/tools/sync_from_tong_kinetic.py 從 tong_kinetic 專案的 codes/utils/kin_hydro.py 複製；請改 tong_kinetic 那份再同步。
"""
kin_hydro.py —— Tong《Kinetic Theory》第 2 章後半（§2.4–2.6：守恆律、理想流體與聲波、鬆弛時間近似、輸運係數、Navier–Stokes）的數學（純 Python，不 import manim）。

主例：300 K、1 atm 的氬 `AR`（同 kin_boltz）；ρ = mn 是質量密度。κ 一律用 SI（能量流 q = -κ∇T）；Tong 的 κ 多一個 m：κ_Tong = m κ_SI。
實測值 kin_bump.REAL["Ar"]：η = 2.27e-5 Pa·s、κ = 1.77e-2 W/(m·K)（只當對照，不是算出來的）。

Maxwell 動差（§2.4、§2.5.2–2.5.3；單位 (k_B T/m)^{k/2}）
    maxwell_moment(k)                 <v^k>_0 = 2^{k/2} Γ((k+3)/2)/Γ(3/2)：<v^2> 3、<v^4> 15、<v^6> 105；第二法 maxwell_moment_quad、第三法 maxwell_moment_mc
    mixed_moment_quad()               <v_x^2 v_z^2>_0 = 1（= <v^4>_0/15）
    heat_moment()                     <v^4 (v^2/2 - 5/2)>_0 = 105/2 - 75/2 = 15（κ 的那一行）；第二法 quad
    pressure_tensor(nsamp, seed)      蒙地卡羅 <v_i v_j>_0 ≈ δ_ij（P_ij = n k_B T δ_ij）
碰撞不變量（§2.4.1；K208）
    invariant_table()                 同一次碰撞 (1,0)+(0,0) → (1/2,1/2)+(1/2,-1/2)：A = 1、v_x、v^2/2、v_x^2 的碰前／碰後總和
理想流體（§2.4.2；K209）
    euler_matrix()                    (δρ/ρ, δu/c, δT/T) 的 ω/(ck) 矩陣 [[0,1,0],[1,0,1],[0,2/3,0]]，c = sqrt(k_B T/m)；特徵值 0、±sqrt(5/3)
    sound_speed(T, m, gamma=5/3)      sqrt(gamma k_B T/m)；newton_sound(T, m) = sqrt(k_B T/m)（等溫）
    adiabatic_T(rho_ratio, T0)        ρ T^{-3/2} 不變：T = T0 (ρ/ρ0)^{2/3}
鬆弛時間近似（§2.5；K210–K211）
    bgk_decay(t, tau)                 均勻 δf ∝ e^{-t/τ}
    rta_eta(n, T, tau)                η = n k_B T τ
    rta_kappa(n, T, tau, m)           κ_SI = (5/2) n k_B^2 T τ / m（Tong 的單位再乘 m）
    ce_hard_sphere(T, m, d)           Chapman–Enskog 一階硬球：η = (5/16) sqrt(m k_B T/π)/d^2、κ = (15/4)(k_B/m) η
    prandtl(eta, kappa, m)            Pr = c_p η / κ，c_p = (5/2) k_B/m（每公斤）
    compare_ch1()                     氬四欄表：第 1 章（η = ρ l <v>/3、κ = c_V l <v>/3）／鬆弛時間／C–E／實測，各有 eta、kappa、Pr
Navier–Stokes（§2.6；K212；SI，ρ̄ = m n）
    ns_matrix(k, eta, kappa)          (δρ, δu, δT) 的 ω 矩陣（線性化 (2.74)–(2.75) 與熱方程；det M、Tr M 同書 51）
    ns_modes(k, eta, kappa)           numpy 特徵值：dict sound（實部 > 0 的那個）、heat（純虛）
    ns_modes_pert(k, eta, kappa)      (2.76)(2.77)：ω = ±v_s k - iγ，γ = ((2/3)η/ρ + (2/15)κ/(n k_B)) k^2；熱模 -i κ k^2/(n c_p)；剪切模 -i η k^2/ρ
    attenuation_length(f, eta, kappa) 聲波振幅 1/e 的距離 v_s/γ（∝ f^{-2}）
    shear_decay(t, k, nu)             e^{-ν k^2 t}；第二法 shear_fd（週期格點顯式差分）
主例
    summary_b()                       dict（見 check 的目標值）

check()：每個數字至少兩種算法；讀 codes/sage_check/kin_hydro_sage.json 與 SageMath 對照。
"""
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import integrate

try:
    from . import kin_bump as KB_                                  # combkit 套件
    from . import kin_boltz as BZ_
except ImportError:                                                # tong_kinetic：utils 套件或直接執行
    try:
        from utils import kin_bump as KB_
        from utils import kin_boltz as BZ_
    except ImportError:
        import kin_bump as KB_
        import kin_boltz as BZ_

KB = KB_.KB
AR = BZ_.AR
REAL_AR = KB_.REAL["Ar"]


# ---------------------------------------------------------------- Maxwell 動差（單位 k_B T/m = 1）
def _f0_radial(u):
    return 4 * math.pi * u * u * (2 * math.pi) ** -1.5 * math.exp(-u * u / 2)


def maxwell_moment(k):
    return 2 ** (k / 2) * math.gamma((k + 3) / 2) / math.gamma(1.5)


def maxwell_moment_quad(k):
    return integrate.quad(lambda u: u ** k * _f0_radial(u), 0, 40, epsabs=1e-12, epsrel=1e-12)[0]


def maxwell_moment_mc(k, nsamp=400000, seed=0):
    v = np.random.default_rng(seed).standard_normal((nsamp, 3))
    return float(np.mean(np.sum(v * v, axis=1) ** (k / 2)))


def mixed_moment_quad():
    g = lambda x: (2 * math.pi) ** -0.5 * math.exp(-x * x / 2)
    one = integrate.quad(lambda x: x * x * g(x), -40, 40, epsabs=1e-13)[0]
    return one * one                                               # <v_x^2><v_z^2>（獨立）


def heat_moment(quad=False):
    if quad:
        return integrate.quad(lambda u: u ** 4 * (u * u / 2 - 2.5) * _f0_radial(u), 0, 40, epsabs=1e-11)[0]
    return maxwell_moment(6) / 2 - 2.5 * maxwell_moment(4)


def pressure_tensor(nsamp=200000, seed=0):
    v = np.random.default_rng(seed).standard_normal((nsamp, 3))
    return v.T @ v / nsamp


# ---------------------------------------------------------------- 碰撞不變量
def invariant_table():
    v1, v2, w1, w2 = BZ_.DB_EXAMPLE
    rows = {"1": lambda v: 1.0, "v_x": lambda v: v[0], "v^2/2": lambda v: 0.5 * v @ v, "v_x^2": lambda v: v[0] ** 2}
    return {name: (A(v1) + A(v2), A(w1) + A(w2)) for name, A in rows.items()}


# ---------------------------------------------------------------- 理想流體
def euler_matrix():
    return np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 1.0], [0.0, 2.0 / 3.0, 0.0]])


def sound_speed(T, m, gamma=5.0 / 3.0):
    return math.sqrt(gamma * KB * T / m)


def newton_sound(T, m):
    return math.sqrt(KB * T / m)


def adiabatic_T(rho_ratio, T0):
    return T0 * rho_ratio ** (2.0 / 3.0)


# ---------------------------------------------------------------- 鬆弛時間近似與輸運係數
def bgk_decay(t, tau):
    return np.exp(-np.asarray(t, float) / tau)


def rta_eta(n, T, tau):
    return n * KB * T * tau


def rta_kappa(n, T, tau, m):
    return 2.5 * n * KB * KB * T * tau / m


def rta_eta_quad(n, T, tau):
    """第二法：Π_xz = -m n τ (∂_z u_x)(m/k_BT)<v_x^2 v_z^2>_0 ⇒ η = n k_B T τ · <u_x^2 u_z^2>（數值積分）。"""
    return n * KB * T * tau * mixed_moment_quad()


def rta_kappa_quad(n, T, tau, m):
    """第二法：q_z = -(1/2) m n τ (∂_zT/T)(1/3)<v^4 (m v^2/2k_BT - 5/2)>_0 ⇒ κ = (1/6) n τ k_B^2 T/m · heat_moment（數值積分）。"""
    return n * tau * KB * KB * T / m * heat_moment(quad=True) / 6


def ce_hard_sphere(T, m, d):
    eta = 5.0 / 16.0 * math.sqrt(m * KB * T / math.pi) / (d * d)
    return eta, 15.0 / 4.0 * KB / m * eta


def prandtl(eta, kappa, m):
    return 2.5 * KB / m * eta / kappa


def _gas():
    T, P, m, d = AR["T"], AR["P"], AR["m"], AR["d"]
    n = KB_.number_density(P, T)
    l = KB_.mean_free_path(n, d)
    tau = l / KB_.rel_speed_rms(T, m)
    return T, P, m, d, n, l, tau


def compare_ch1():
    T, P, m, d, n, l, tau = _gas()
    vbar = KB_.mean_speed(T, m)
    out = {}
    e1, k1 = KB_.eta_kinetic(m, n, l, vbar), KB_.kappa_kinetic(1.5 * n * KB, l, vbar)
    e2, k2 = rta_eta(n, T, tau), rta_kappa(n, T, tau, m)
    e3, k3 = ce_hard_sphere(T, m, d)
    e4, k4 = REAL_AR["eta"], REAL_AR["kappa"]
    for key, (e, k) in {"ch1": (e1, k1), "rta": (e2, k2), "ce": (e3, k3), "real": (e4, k4)}.items():
        out[key] = {"eta": e, "kappa": k, "Pr": prandtl(e, k, m)}
    return out


# ---------------------------------------------------------------- Navier–Stokes
def ns_matrix(k, eta=REAL_AR["eta"], kappa=REAL_AR["kappa"]):
    T, P, m, d, n, l, tau = _gas()
    rho = m * n
    return np.array([[0, rho * k, 0],
                     [KB * T / (m * rho) * k, -1j * 4 * eta * k * k / (3 * rho), KB / m * k],
                     [0, 2.0 / 3.0 * T * k, -1j * 2 * kappa * k * k / (3 * n * KB)]], complex)


def ns_modes(k, eta=REAL_AR["eta"], kappa=REAL_AR["kappa"]):
    w = np.linalg.eigvals(ns_matrix(k, eta, kappa))
    sound = w[np.argmax(w.real)]
    heat = w[np.argmin(np.abs(w.real))]
    return {"sound": sound, "heat": heat, "all": w}


def ns_modes_pert(k, eta=REAL_AR["eta"], kappa=REAL_AR["kappa"]):
    T, P, m, d, n, l, tau = _gas()
    rho = m * n
    vs = sound_speed(T, m)
    gam = (2.0 / 3.0 * eta / rho + 2.0 / 15.0 * kappa / (n * KB)) * k * k
    heat = kappa * k * k / (n * 2.5 * KB)
    return {"vs": vs, "gamma": gam, "heat": heat, "shear": eta * k * k / rho}


def k_of_f(f):
    T, m = AR["T"], AR["m"]
    return 2 * math.pi * f / sound_speed(T, m)


def attenuation_length(f, eta=REAL_AR["eta"], kappa=REAL_AR["kappa"]):
    p = ns_modes_pert(k_of_f(f), eta, kappa)
    return p["vs"] / p["gamma"]


def shear_decay(t, k, nu):
    return np.exp(-nu * k * k * np.asarray(t, float))


def shear_fd(k_index=1, nz=64, nu=1.0, tmax=0.05):
    """第二法：∂_t u = ν ∂_z^2 u 在 [0, 2π) 週期格點上顯式差分（初值 sin(k z)）；回傳 t = tmax 的振幅比（對 e^{-ν k^2 tmax}）。"""
    z = np.arange(nz) * 2 * math.pi / nz
    dz = z[1]
    dt = 0.2 * dz * dz / nu
    steps = int(round(tmax / dt))
    dt = tmax / steps
    u = np.sin(k_index * z)
    for _ in range(steps):
        u = u + nu * dt / dz ** 2 * (np.roll(u, 1) - 2 * u + np.roll(u, -1))
    amp = 2 * abs(np.fft.rfft(u)[k_index]) / nz
    kd = 2 * math.sin(k_index * dz / 2) / dz                       # 差分的有效波數（第二階）
    return amp, math.exp(-nu * kd * kd * tmax), math.exp(-nu * k_index ** 2 * tmax)


# ---------------------------------------------------------------- 主例
@lru_cache(maxsize=None)
def _summary_b():
    T, P, m, d, n, l, tau = _gas()
    rho = m * n
    vs, vN = sound_speed(T, m), newton_sound(T, m)
    mN2 = KB_.N2["m"]
    lam = 1e-3
    kw = 2 * math.pi / lam
    eta, kap = REAL_AR["eta"], REAL_AR["kappa"]
    chi = kap / (n * 2.5 * KB)
    nu = eta / rho
    t_sound, t_heat, t_shear = lam / vs, 1 / (chi * kw * kw), 1 / (nu * kw * kw)
    k1 = k_of_f(1e6)
    pert = ns_modes_pert(k1)
    num = ns_modes(k1)
    C = compare_ch1()
    return {"rho": rho, "n": n, "l": l, "tau": tau, "vbar": KB_.mean_speed(T, m), "vs": vs, "vN": vN,
            "vs_N2_53": sound_speed(T, mN2), "vs_N2_75": sound_speed(T, mN2, 1.4), "T_compress": adiabatic_T(1.01, T),
            "t_sound": t_sound, "t_heat": t_heat, "t_shear": t_shear,
            "r_sound": t_sound / tau, "r_heat": t_heat / tau, "r_shear": t_shear / tau, "chi": chi, "nu": nu,
            "t_1ns_over_tau": 1e-9 / tau, "bgk_1ns": float(bgk_decay(1e-9, tau)), "grad_ratio": l * 1000.0 / T,
            "tau_eta": eta / P, "tau_eta_over_tau": eta / P / tau, "table": C,
            "k_1MHz": k1, "kl_1MHz": k1 * l, "gamma_1MHz": pert["gamma"], "gamma_1MHz_num": -num["sound"].imag,
            "heat_1MHz": pert["heat"], "heat_1MHz_num": -num["heat"].imag, "shear_1MHz": pert["shear"],
            "Latt": {f: attenuation_length(f) for f in (1e3, 1e4, 1e5, 1e6)}}


def summary_b():
    return dict(_summary_b())


# ---------------------------------------------------------------- 自我測試
def _sage_json():
    import json
    here = Path(__file__).resolve().parent
    for sj in (here.parent / "sage_check" / "kin_hydro_sage.json", here / "sage_check" / "kin_hydro_sage.json"):
        if sj.exists():
            return json.loads(sj.read_text(encoding="utf-8"))
    return None


def check(fast=False):
    # 動差：解析、quad、蒙地卡羅
    for k, val in ((2, 3), (4, 15), (6, 105)):
        assert abs(maxwell_moment(k) - val) < 1e-9 and abs(maxwell_moment_quad(k) - val) < 1e-7
        assert abs(maxwell_moment_mc(k) / val - 1) < 0.02, (k, maxwell_moment_mc(k))
    assert abs(mixed_moment_quad() - 1) < 1e-9 and abs(heat_moment() - 15) < 1e-9 and abs(heat_moment(True) - 15) < 1e-7
    Pt = pressure_tensor()
    assert np.max(np.abs(Pt - np.eye(3))) < 0.01
    tab = invariant_table()
    assert tab["1"] == (2.0, 2.0) and tab["v_x"] == (1.0, 1.0) and tab["v^2/2"] == (0.5, 0.5) and tab["v_x^2"] == (1.0, 0.5)
    # Euler 矩陣
    ev = np.sort(np.linalg.eigvals(euler_matrix()).real)
    assert np.allclose(ev, [-math.sqrt(5 / 3), 0, math.sqrt(5 / 3)]) and f"{math.sqrt(5 / 3):.3f}" == "1.291"
    w, V = np.linalg.eig(euler_matrix())
    z = V[:, np.argmin(np.abs(w))]
    assert abs(z[1]) < 1e-12 and abs(z[0] + z[2]) < 1e-12                 # 零頻模：δu = 0、δρ/ρ = -δT/T
    S = summary_b()
    for key, target, fmt in [("vs", "322.6", ".1f"), ("vN", "249.9", ".1f"), ("vbar", "398.7", ".1f"),
                             ("vs_N2_53", "385.2", ".1f"), ("vs_N2_75", "353.1", ".1f"), ("T_compress", "302.0", ".1f"),
                             ("t_sound", "3.10e-06", ".2e"), ("t_heat", "1.21e-03", ".2e"), ("t_shear", "1.81e-03", ".2e"),
                             ("r_heat", "6.57e+06", ".2e"), ("r_sound", "1.69e+04", ".2e"), ("r_shear", "9.85e+06", ".2e"),
                             ("t_1ns_over_tau", "5.44", ".2f"), ("bgk_1ns", "0.00435", ".5f"), ("grad_ratio", "3.75e-07", ".2e"),
                             ("tau_eta", "2.24e-10", ".2e"), ("tau_eta_over_tau", "1.22", ".2f"), ("kl_1MHz", "2.19e-03", ".2e"),
                             ("gamma_1MHz", "6188.5", ".1f"), ("heat_1MHz", "7952", ".0f"), ("shear_1MHz", "5307", ".0f"),
                             ("rho", "1.623", ".3f")]:
        assert format(S[key], fmt) == target, (key, format(S[key], fmt))
    assert f"{S['gamma_1MHz_num']:.5g}" == f"{S['gamma_1MHz']:.5g}" and f"{S['heat_1MHz_num']:.4g}" == f"{S['heat_1MHz']:.4g}"     # 兩法到 5 位
    L = S["Latt"]
    assert [f"{L[f]:.3g}" for f in (1e3, 1e4, 1e5, 1e6)] == ["5.21e+04", "521", "5.21", "0.0521"], L
    # 四欄表
    C = S["table"]
    want = {"ch1": ("2.43e-05", "7.58e-03", "1.667"), "rta": ("1.86e-05", "9.70e-03", "1.000"),
            "ce": ("2.53e-05", "1.97e-02", "0.667"), "real": ("2.27e-05", "1.77e-02", "0.667")}
    for key, (e, k, p) in want.items():
        assert (f"{C[key]['eta']:.2e}", f"{C[key]['kappa']:.2e}", f"{C[key]['Pr']:.3f}") == (e, k, p), (key, C[key])
    T, P, m, d, n, l, tau = _gas()
    assert abs(rta_eta_quad(n, T, tau) / C["rta"]["eta"] - 1) < 1e-8 and abs(rta_kappa_quad(n, T, tau, m) / C["rta"]["kappa"] - 1) < 1e-7
    # 剪切：解析對差分
    amp, pred_d, pred = shear_fd()
    assert abs(amp / pred_d - 1) < 1e-3 and abs(amp / pred - 1) < 1e-2
    # Sage
    sj = _sage_json()
    if sj:
        assert sj["moments"] == [3, 15, 105] and sj["mixed"] == 1 and sj["heat_moment"] == 15
        assert sj["euler_charpoly"] == "x^3 - 5/3*x"
        assert sj["ns_det_ok"] and sj["ns_trace_ok"] and sj["gamma_ok"] and sj["heat_ok"] and sj["shear_ok"]
        assert sj["adiabatic_ok"] and sj["streaming_ok"]
        assert abs(sj["kappa_rta_coeff"] - 2.5) < 1e-15 and sj["euler_kernel"] == "(1, 0, -1)"
        assert sj["Pr_rta"] == "1" and sj["Pr_ce"] == "2/3" and f"{sj['vs_Ar']:.1f}" == "322.6"
        assert abs(sj["gamma_1MHz"] / S["gamma_1MHz"] - 1) < 1e-12
    return True, bool(sj)


if __name__ == "__main__":
    import sys
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    ok, sage = check()
    S = summary_b()
    print(f"v_s = {S['vs']:.1f} m/s、Newton {S['vN']:.1f}；γ(1 MHz) = {S['gamma_1MHz']:.1f} 對 numpy {S['gamma_1MHz_num']:.1f} s^-1")
    for key, row in S["table"].items():
        print(f"  {key:5s} η = {row['eta']:.3e}  κ = {row['kappa']:.3e}  Pr = {row['Pr']:.3f}")
    print("kin_hydro：第 2 章後半數學全部驗證通過" + ("（含 SageMath 對照）" if sage else "（沒有 Sage json，未做 SageMath 對照）"))
