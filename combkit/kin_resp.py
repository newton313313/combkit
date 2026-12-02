# 由 combkit/tools/sync_from_tong_kinetic.py 從 tong_kinetic 專案的 codes/utils/kin_resp.py 複製；請改 tong_kinetic 那份再同步。
"""
kin_resp.py —— Tong《Kinetic Theory》第 4 章（Linear Response）的數學（純 Python，不 import manim）。

約定（全章照用；量子部分的正負號採標準約定，和 Tong 不同，見 ref/md/ch04_formulas.md 的判決）：
    傅立葉 f(ω) = ∫dt e^{+iωt} f(t)、f(t) = ∫dω/2π e^{-iωt} f(ω) ⇒ 因果的 χ(ω) 在上半平面解析、極點在下半平面。
    振子（Tong 的 m = 1，γ 是速率）：x'' + γx' + ω0^2 x = F ⇒ χ(ω) = 1/(ω0^2 - ω^2 - iγω)；Tong 的圖 ω0 = 1、γ = 0.5（`TONG`）。
    光鑷小球（第 3 章的 γ 是力係數）：χ(ω) = 1/(κ - mω^2 - iγω)。
    量子：H_source = -φO（Tong 寫 +φO）⇒ χ(t) = +iθ(t)<[O(t), O(0)]>（ħ = 1）⇒ χ''(ω) ≥ 0（ω > 0）、<dW/dt> = ½Ωχ''|φ0|^2、S = 2(n_B + 1)χ''、古典 S = (2k_BT/ω)χ''。

振子與因果（§4.1–4.2.1）
    chi_osc(w, w0=1, gamma=0.5)         χ(ω)（可給複數 ω）
    chi_t(t, w0, gamma)                 θ(t)·（欠阻尼 e^{-γt/2} sin Ω1t/Ω1；臨界 t e^{-γt/2}；過阻尼 e^{-γt/2} sinh/Ω）
    chi_t_fourier(t, …)                 第二法：(1/π)∫_0^∞ [Re χ cos ωt + Im χ sin ωt] dω（scipy QAWF）；t < 0 得 0
    chi_t_residue(t, …)                 第三法：往下半平面合圍道的留數和（t < 0 往上合，沒有極點 ⇒ 0）
    poles(w0, gamma)                    ω² + iγω - ω0² = 0 的兩根（都在下半平面）
    pole_track(w0=1, gammas)            γ 掃描下的極點（臨界 γ = 2ω0）
    osc_extrema(w0, gamma)              Re χ 的最大（ω² = ω0² - ω0γ… 數值）、最小、Im χ 的峰（Fig. 11、12）
Kramers–Kronig 與和則（§4.1.3）
    lorentz_parts(x, eps)               Fig. 9、10：x/(x²+ε²)、ε/(x²+ε²)（ε → 0：主值 1/x 與 πδ）
    kk_re_from_im(w, …, cut=None)       (1/π) P∫ Im χ(ω')/(ω' - ω) dω'（scipy 的 Cauchy 權重；cut 給定時只用 |ω'| < cut）
    kk_im_from_re(w, …)                 -(1/π) P∫ Re χ(ω')/(ω' - ω) dω'
    kk_fft(…)                           第二法：細格點上的離散 Hilbert 變換（FFT）
    sum_rule(w0, gamma) / f_sum(…)      (1/π)∫ Im χ/ω = 1/ω0²（(4.19)）；(1/π)∫ ω Im χ = 1（= 1/m，書外）
    chi_debye(w, chi0=1, tau=1)         χ0/(1 - iωτ)（過阻尼極限）
光鑷小球（主例；書外）
    trap_response()                     dict：ω0、γ/m、Q、f_c = κ/2πγ、兩個極點 -iκ/γ 與 -iγ/m（精確根）、χ(0) = 1/κ
吸收（§4.2.2）
    power_formula(W, F0, w0, gamma)     <F x'> = ½F0² Ω Im χ(Ω)（Tong 的 (4.27) 多 4 倍）
    power_ode(W, F0, w0, gamma)         第二法：solve_ivp 到穩態，平均 F x' 最後 10 個週期；第三法 γ<x'²>（回傳兩者）
    power_trap(f_hz, F0)                光鑷小球以 f、F0 搖動的吸收功率（W）
流體（§4.2.3）
    chi_JJ(w, k, D)、chi_rhoJ(w, k, D)  -iω/(-iω + Dk²)、-ik/(-iω + Dk²)（照本書 e^{i(ωt - kx)}；書 92 寫 +ik）
量子：Kubo 與譜表示（§4.3）
    kubo_spectral(E, O, beta, w, eps)   χ(ω) = -Σ p_m|O_mn|²[1/(ω + E_m - E_n + iε) - 1/(ω - E_m + E_n + iε)]（p = e^{-βE}/Z）
    kubo_time(E, O, beta, w, eps)       第二法：直接算 i<[O(t), O(0)]> 再做 ∫_0^∞ e^{iωt - εt}（數值）
    kubo_osc(w, w0, beta, eps, N=40)    量子振子 x = (a + a†)/sqrt(2ω0) 的 Kubo χ ⇒ 1/(ω0² - (ω + iε)²)（與溫度無關＝古典）
    random_system(n=6, seed=2)          固定種子的 6 能階 H 與 O（K407 的尖峰）
    spectral_lines(E, O, beta)          (ω_mn, χ'' 權重, S 權重)：檢查 FDT 與細節平衡逐條成立
    nB(w, beta)                         1/(e^{βω} - 1)
FDT（§4.3.2）
    psd_trap(f, …)                      光鑷單邊功率譜 k_BT/(π²γ(f_c² + f²))；psd_exact(w) = (2k_BT/ω) Im χ（含質量）
    psd_sim(seed=0)                     精確 OU（過阻尼，dt = 0.1 ms，128 段 × 4096 點 = 52 秒）的週期圖平均；回傳 (f, S_sim, S_alias)；S_alias 是離散取樣的精確譜（第二法）
    fit_corner(f, S)                    Lorentz 擬合 ⇒ f_c、平台 ⇒ κ = 2πγf_c、D
    quantum_table(T=300)                1 GHz、1 THz、500 nm：ħω/k_BT、n_B、S(-ω)/S(ω) = e^{-βħω}、量子對古典 (n_B+1)βħω
Kubo 輸運（§4.4；書外例子）
    green_kubo_D()                      第 1 章二維硬球：D 的 Green–Kubo（∫<v(0)v(t)>）對 MSD（kin_bump.disk_stats）
    drude(w, sigma0, tau)               σ0/(1 - iωτ)；drude_numbers()：銅 τ = σm/(ne²)、1/(2πτ)；drude_fsum：∫_0^∞ Re σ dω = πσ0/(2τ) = πne²/2m
summary()、check()：每個數字至少兩種算法；讀 codes/sage_check/kin_resp_sage.json 與 SageMath 對照。
"""
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import integrate

try:
    from . import kin_bump as KB_
    from . import kin_stoch as KS_
except ImportError:
    try:
        from utils import kin_bump as KB_
        from utils import kin_stoch as KS_
    except ImportError:
        import kin_bump as KB_
        import kin_stoch as KS_

KB = KB_.KB
HBAR = 1.054571817e-34
E_CH = 1.602176634e-19
M_E = 9.1093837015e-31
TONG = {"w0": 1.0, "gamma": 0.5}
CU = {"n": 8.47e28, "sigma": 5.96e7}


# ---------------------------------------------------------------- 振子
def chi_osc(w, w0=1.0, gamma=0.5):
    w = np.asarray(w, dtype=complex)
    return 1.0 / (w0 * w0 - w * w - 1j * gamma * w)


def poles(w0=1.0, gamma=0.5):
    r = np.sqrt(complex(w0 * w0 - gamma * gamma / 4))
    return (-0.5j * gamma + r, -0.5j * gamma - r)


def pole_track(w0=1.0, gammas=None):
    gammas = np.linspace(0.0, 3.0, 61) if gammas is None else np.asarray(gammas, float)
    return gammas, np.array([poles(w0, g) for g in gammas])


def chi_t(t, w0=1.0, gamma=0.5):
    t = np.asarray(t, float)
    d = w0 * w0 - gamma * gamma / 4
    env = np.exp(-gamma * np.maximum(t, 0) / 2)
    if d > 1e-14:
        W1 = math.sqrt(d)
        core = np.sin(W1 * t) / W1
    elif d < -1e-14:
        W1 = math.sqrt(-d)
        core = np.sinh(W1 * t) / W1
    else:
        core = t
    return np.where(t > 0, env * core, 0.0)


def chi_t_fourier(t, w0=1.0, gamma=0.5):
    if t == 0:
        return 0.0
    re = lambda w: float(chi_osc(w, w0, gamma).real)
    im = lambda w: float(chi_osc(w, w0, gamma).imag)
    a = integrate.quad(re, 0, np.inf, weight="cos", wvar=abs(t), limlst=200)[0]
    b = integrate.quad(im, 0, np.inf, weight="sin", wvar=abs(t), limlst=200)[0]
    return (a + math.copysign(1, t) * b) / math.pi


def chi_t_residue(t, w0=1.0, gamma=0.5):
    if t <= 0:
        return 0.0                                                  # 往上半平面合：裡面沒有極點
    p1, p2 = poles(w0, gamma)
    # χ(ω) = -1/((ω - p1)(ω - p2))；∫dω/2π e^{-iωt}χ = (-2πi/2π) Σ Res（順時針）
    res = (-np.exp(-1j * p1 * t) / (p1 - p2)) + (-np.exp(-1j * p2 * t) / (p2 - p1))
    return float((-1j * res).real)


def osc_extrema(w0=1.0, gamma=0.5):
    from scipy.optimize import minimize_scalar
    re = lambda w: float(chi_osc(w, w0, gamma).real)
    im = lambda w: float(chi_osc(w, w0, gamma).imag)
    a = minimize_scalar(lambda w: -re(w), bounds=(0, w0), method="bounded", options={"xatol": 1e-12})
    b = minimize_scalar(re, bounds=(w0, 3 * w0), method="bounded", options={"xatol": 1e-12})
    c = minimize_scalar(lambda w: -im(w), bounds=(0.5 * w0, 1.5 * w0), method="bounded", options={"xatol": 1e-12})
    return {"re_max": -a.fun, "w_re_max": a.x, "re_min": b.fun, "w_re_min": b.x, "im_max": -c.fun, "w_im_max": c.x}


# ---------------------------------------------------------------- Kramers–Kronig
def lorentz_parts(x, eps):
    x = np.asarray(x, float)
    return x / (x * x + eps * eps), eps / (x * x + eps * eps)


def _pv(f, w, lo, hi):
    """(1/π) P∫_lo^hi f(ω')/(ω' - ω) dω'（ω 在區間內）。"""
    return integrate.quad(f, lo, hi, weight="cauchy", wvar=w, limit=400)[0] / math.pi


def kk_re_from_im(w, w0=1.0, gamma=0.5, cut=None, L=400.0):
    im = lambda x: float(chi_osc(x, w0, gamma).imag)
    if cut is not None:
        return _pv(lambda x: im(x) if abs(x) < cut else 0.0, w, -cut - 1, cut + 1) if abs(w) < cut + 1 else \
            integrate.quad(lambda x: im(x) / (x - w), -cut, cut, limit=400)[0] / math.pi
    core = _pv(im, w, -L, L)
    tail = integrate.quad(lambda x: im(x) / (x - w), L, np.inf)[0] + integrate.quad(lambda x: im(x) / (x - w), -np.inf, -L)[0]
    return core + tail / math.pi


def kk_im_from_re(w, w0=1.0, gamma=0.5, L=400.0):
    re = lambda x: float(chi_osc(x, w0, gamma).real)
    core = _pv(re, w, -L, L)
    tail = integrate.quad(lambda x: re(x) / (x - w), L, np.inf)[0] + integrate.quad(lambda x: re(x) / (x - w), -np.inf, -L)[0]
    return -(core + tail / math.pi)


def kk_fft(w0=1.0, gamma=0.5, L=400.0, n=2 ** 20):
    """第二法：Re χ = H[Im χ]（離散 Hilbert，FFT）。回傳 (ω, Re 重建)。"""
    from scipy.signal import hilbert
    w = np.linspace(-L, L, n, endpoint=False)
    im = chi_osc(w, w0, gamma).imag
    re = -np.imag(hilbert(im))                                      # (1/π)P∫ g(ω')/(ω'-ω) = -H_scipy[g]
    return w, re


def sum_rule(w0=1.0, gamma=0.5):
    f = lambda w: float(chi_osc(w, w0, gamma).imag) / w if w != 0 else gamma / w0 ** 4
    return 2 * integrate.quad(f, 0, np.inf, limit=400)[0] / math.pi


def f_sum(w0=1.0, gamma=0.5):
    return 2 * integrate.quad(lambda w: w * float(chi_osc(w, w0, gamma).imag), 0, np.inf, limit=400)[0] / math.pi


def chi_debye(w, chi0=1.0, tau=1.0):
    return chi0 / (1 - 1j * np.asarray(w, dtype=complex) * tau)


# ---------------------------------------------------------------- 光鑷小球
def chi_trap(w, kappa=None, m=None, gam=None):
    W = KS_.bead(KS_.BEAD_WATER)
    kappa = KS_.TRAP_KAPPA if kappa is None else kappa
    m = W["m"] if m is None else m
    gam = W["gam"] if gam is None else gam
    w = np.asarray(w, dtype=complex)
    return 1.0 / (kappa - m * w * w - 1j * gam * w)


@lru_cache(maxsize=None)
def trap_response():
    W = KS_.bead(KS_.BEAD_WATER)
    k, m, g = KS_.TRAP_KAPPA, W["m"], W["gam"]
    disc = math.sqrt(1 - 4 * m * k / g ** 2)
    p_slow = -1j * g / (2 * m) * (1 - disc)                         # ≈ -iκ/γ
    p_fast = -1j * g / (2 * m) * (1 + disc)                         # ≈ -iγ/m
    return {"w0": math.sqrt(k / m), "rate": g / m, "Q": math.sqrt(k * m) / g, "fc": k / (2 * math.pi * g),
            "p_slow": p_slow, "p_fast": p_fast, "t_slow": -1 / p_slow.imag, "t_fast": -1 / p_fast.imag,
            "chi0": 1 / k, "kappa": k, "m": m, "gam": g, "T": KS_.BEAD_WATER["T"]}


# ---------------------------------------------------------------- 吸收
def power_formula(W, F0=1.0, w0=1.0, gamma=0.5):
    return 0.5 * F0 * F0 * W * float(chi_osc(W, w0, gamma).imag)


@lru_cache(maxsize=None)
def power_ode(W, F0=1.0, w0=1.0, gamma=0.5, n_settle=60, n_avg=10):
    from scipy.integrate import solve_ivp
    P = 2 * math.pi / W
    t0 = max(n_settle * P, 40.0 / gamma)
    t0 = math.ceil(t0 / P) * P
    t1 = t0 + n_avg * P
    rhs = lambda t, y: [y[1], F0 * math.cos(W * t) - gamma * y[1] - w0 * w0 * y[0]]
    ts = np.linspace(t0, t1, 4001)
    sol = solve_ivp(rhs, (0, t1), [0.0, 0.0], t_eval=ts, rtol=1e-11, atol=1e-13, method="DOP853")
    v = sol.y[1]
    pin = integrate.trapezoid(F0 * np.cos(W * ts) * v, ts) / (t1 - t0)
    loss = integrate.trapezoid(gamma * v * v, ts) / (t1 - t0)
    return pin, loss


def power_trap(f_hz=10.0, F0=1e-12):
    R = trap_response()
    W = 2 * math.pi * f_hz
    return 0.5 * F0 * F0 * W * float(chi_trap(W).imag)


# ---------------------------------------------------------------- 流體
def chi_JJ(w, k, D=1.0):
    w = np.asarray(w, dtype=complex)
    return -1j * w / (-1j * w + D * k * k)


def chi_rhoJ(w, k, D=1.0):
    w = np.asarray(w, dtype=complex)
    return -1j * k / (-1j * w + D * k * k)


# ---------------------------------------------------------------- 量子
def nB(w, beta=1.0):
    return 1.0 / np.expm1(beta * np.asarray(w, float))


def _probs(E, beta):
    p = np.exp(-beta * (E - E.min()))
    return p / p.sum()


def kubo_spectral(E, O, beta, w, eps):
    E = np.asarray(E, float)
    p = _probs(E, beta)
    w = np.asarray(w, dtype=complex)[..., None, None]
    Em, En = E[:, None], E[None, :]
    A = np.abs(O) ** 2 * p[:, None]
    term = 1 / (w + Em - En + 1j * eps) - 1 / (w - Em + En + 1j * eps)
    return -np.sum(A * term, axis=(-1, -2))


def kubo_time(E, O, beta, w, eps, tmax=None, n=20001):
    """第二法：C(t) = i<[O(t), O(0)]>，再 ∫_0^∞ e^{iωt - εt} C(t) dt（梯形）。"""
    E = np.asarray(E, float)
    p = _probs(E, beta)
    tmax = 40.0 / eps if tmax is None else tmax
    ts = np.linspace(0, tmax, n)
    d = E[:, None] - E[None, :]                                     # E_m - E_n
    A = np.abs(O) ** 2 * p[:, None]
    comm = np.einsum("mn,tmn->t", A, np.exp(1j * d[None] * ts[:, None, None]) - np.exp(-1j * d[None] * ts[:, None, None]))
    C = 1j * comm
    out = []
    for wk in np.atleast_1d(w):
        out.append(integrate.trapezoid(np.exp((1j * wk - eps) * ts) * C, ts))
    return np.array(out)


def kubo_osc(w, w0=1.0, beta=1.0, eps=0.05, N=40):
    E = w0 * (np.arange(N) + 0.5)
    a = np.diag(np.sqrt(np.arange(1, N)), 1)
    X = (a + a.T) / math.sqrt(2 * w0)
    return kubo_spectral(E, X, beta, w, eps)


@lru_cache(maxsize=None)
def random_system(n=6, seed=2):
    rng = np.random.default_rng(seed)
    E = np.sort(rng.uniform(0, 3, n))
    E -= E[0]
    O = rng.normal(size=(n, n))
    O = (O + O.T) / 2
    return E, O


def spectral_lines(E, O, beta):
    """每一對 (m, n)：躍遷頻率 ω = E_n - E_m、χ'' 的權重 π|O_mn|²(p_m - p_n)、S 的權重 2π p_m|O_mn|²。"""
    E = np.asarray(E, float)
    p = _probs(E, beta)
    out = []
    for m_ in range(len(E)):
        for n_ in range(len(E)):
            if m_ != n_:
                out.append((E[n_] - E[m_], math.pi * O[m_, n_] ** 2 * (p[m_] - p[n_]), 2 * math.pi * p[m_] * O[m_, n_] ** 2))
    return out


# ---------------------------------------------------------------- FDT
def psd_trap(f):
    R = trap_response()
    f = np.asarray(f, float)
    return KB * R["T"] / (math.pi ** 2 * R["gam"] * (R["fc"] ** 2 + f * f))


def psd_exact(w):
    """含質量的雙邊譜 (2k_BT/ω) Im χ = 2k_BTγ/|κ - mω² - iγω|²。"""
    R = trap_response()
    w = np.asarray(w, float)
    return 2 * KB * R["T"] * R["gam"] / np.abs(R["kappa"] - R["m"] * w * w - 1j * R["gam"] * w) ** 2


@lru_cache(maxsize=None)
def psd_sim(seed=0, dt=1e-4, nseg=128, nper=4096):
    R = trap_response()
    a = math.exp(-dt * R["kappa"] / R["gam"])
    var = KB * R["T"] / R["kappa"]
    rng = np.random.default_rng(seed)
    N = nseg * nper
    xi = rng.normal(size=N) * math.sqrt(var * (1 - a * a))
    x = np.empty(N)
    x[0] = rng.normal() * math.sqrt(var)
    for i in range(1, N):
        x[i] = a * x[i - 1] + xi[i]
    X = x.reshape(nseg, nper)
    F = np.fft.rfft(X, axis=1)
    S = (2 * dt / nper) * np.mean(np.abs(F) ** 2, axis=0)          # 單邊 m²/Hz
    f = np.fft.rfftfreq(nper, dt)
    S_alias = 2 * var * (1 - a * a) * dt / np.abs(1 - a * np.exp(-2j * math.pi * f * dt)) ** 2
    return f[1:], S[1:], S_alias[1:]


def fit_corner(f, S, fmax=1000.0):
    """對數空間擬合 S = A/(f_c² + f²)（f < fmax）⇒ f_c；平台 A = k_BT/(π²γ) ⇒ γ、κ = 2πγf_c、D = k_BT/γ。"""
    from scipy.optimize import curve_fit
    R = trap_response()
    sel = (f > 0) & (f < fmax)
    mod = lambda ff, lA, lfc: lA - np.log(np.exp(2 * lfc) + ff * ff)
    par, _ = curve_fit(mod, f[sel], np.log(S[sel]), p0=(math.log(S[sel][0] * 300), math.log(20.0)))
    A, fc = math.exp(par[0]), math.exp(par[1])
    gam_fit = KB * R["T"] / (math.pi ** 2 * A)
    return fc, 2 * math.pi * gam_fit * fc, KB * R["T"] / gam_fit


def quantum_table(T=300.0):
    rows = []
    for lab, w in (("1 GHz", 2 * math.pi * 1e9), ("1 THz", 2 * math.pi * 1e12), ("500 nm", 2 * math.pi * 299792458.0 / 500e-9)):
        x = HBAR * w / (KB * T)
        rows.append({"label": lab, "x": x, "nB": 1 / math.expm1(x), "ratio": math.exp(-x), "q_over_c": (1 / math.expm1(x) + 1) * x})
    return rows


# ---------------------------------------------------------------- Kubo 輸運
def green_kubo_D():
    st = KB_.disk_stats()
    return st["D_gk"], st["D_msd"]


def drude(w, sigma0=1.0, tau=1.0):
    return sigma0 / (1 - 1j * np.asarray(w, dtype=complex) * tau)


def drude_numbers():
    tau = CU["sigma"] * M_E / (CU["n"] * E_CH ** 2)
    return {"tau": tau, "f_roll": 1 / (2 * math.pi * tau), "wp2": CU["n"] * E_CH ** 2 / (M_E * 8.8541878128e-12)}


def drude_fsum(sigma0=1.0, tau=1.0):
    return integrate.quad(lambda w: float(drude(w, sigma0, tau).real), 0, np.inf)[0], math.pi * sigma0 / (2 * tau)


# ---------------------------------------------------------------- 摘要與檢查
@lru_cache(maxsize=None)
def summary():
    return {"poles": poles(), "ext": osc_extrema(), "sum": sum_rule(), "fsum": f_sum(), "trap": trap_response(),
            "power_peak": power_formula(1.0), "power_trap": power_trap(), "Dk2": KS_.bead(KS_.BEAD_WATER)["D"] * (2 * math.pi / 1e-6) ** 2,
            "qtab": quantum_table(), "drude": drude_numbers(), "gk": green_kubo_D(), "eta_Ar": KB_.REAL["Ar"]["eta"]}


def _sage_json():
    import json
    here = Path(__file__).resolve().parent
    for sj in (here.parent / "sage_check" / "kin_resp_sage.json", here / "sage_check" / "kin_resp_sage.json"):
        if sj.exists():
            return json.loads(sj.read_text(encoding="utf-8"))
    return None


def check(fast=False):
    S = summary()
    # 極點、極值（Fig. 11、12）
    p1, p2 = S["poles"]
    assert f"{p1.real:.4f}" == "0.9682" and abs(p1.imag + 0.25) < 1e-15 and abs(p2 + p1.conjugate()) < 1e-15
    E = S["ext"]
    assert abs(E["re_max"] - 4 / 3) < 1e-9 and abs(E["w_re_max"] - 1 / math.sqrt(2)) < 1e-6
    assert abs(E["re_min"] + 0.8) < 1e-9 and abs(E["w_re_min"] - math.sqrt(1.5)) < 1e-6
    assert f"{E['im_max']:.3f}" == "2.032" and f"{E['w_im_max']:.3f}" == "0.969"
    # χ(t)：解析、傅立葉積分、留數三法；t < 0 為 0
    for t, txt in ((0.5, "0.4242"), (2.0, "0.5850"), (7.0, "0.0852")):
        a = float(chi_t(t))
        assert f"{a:.4f}" == txt and abs(chi_t_fourier(t) - a) < 1e-8 and abs(chi_t_residue(t) - a) < 1e-12
    assert abs(chi_t_fourier(-1.0)) < 1e-8 and chi_t_residue(-1.0) == 0 and float(chi_t(-1.0)) == 0
    for g in (2.0, 3.0):                                            # 臨界、過阻尼
        assert abs(chi_t_fourier(1.5, 1.0, g) - float(chi_t(1.5, 1.0, g))) < 1e-8
        assert max(q.imag for q in poles(1.0, g)) < 0
    # 偶奇性
    ws = np.linspace(0.1, 3, 30)
    assert np.allclose(chi_osc(ws).real, chi_osc(-ws).real) and np.allclose(chi_osc(ws).imag, -chi_osc(-ws).imag)
    # Fig. 9、10
    a, b = lorentz_parts(np.array([-0.5, 0.5, 0.0]), 0.5)
    assert np.allclose(a, [-1, 1, 0]) and abs(b[2] - 2) < 1e-15
    # Kramers–Kronig：主值積分對解析；FFT 第二法
    for w, re_t, im_t in ((0.3, "1.0698", "0.1763"), (1.0, "0.0000", "2.0000"), (2.0, "-0.3000", "0.1000")):
        r, i = kk_re_from_im(w), kk_im_from_re(w)
        x = chi_osc(w)
        assert abs(r - x.real) < 1e-7 and abs(i - x.imag) < 1e-7 and f"{abs(r) if w == 1.0 else r:.4f}" == re_t and f"{i:.4f}" == im_t
    wg, rg = kk_fft()
    sel = np.abs(wg) < 3
    assert np.max(np.abs(rg[sel] - chi_osc(wg[sel]).real)) < 2e-3
    cut = [kk_re_from_im(w, cut=1.5) for w in (0.3, 1.0, 2.0)]
    assert [f"{c:.3f}" for c in cut] == ["1.015", "-0.078", "-0.251"]
    # 和則
    assert abs(S["sum"] - 1) < 1e-7 and abs(S["fsum"] - 1) < 1e-6 and abs(sum_rule(2.0, 0.3) - 0.25) < 1e-7
    # Debye 的 KK 對
    assert abs(_pv(lambda x: float(chi_debye(x).imag), 0.7, -2000, 2000) - float(chi_debye(0.7).real)) < 1e-3
    # 光鑷小球
    T = S["trap"]
    assert f"{T['w0']:.3e}" == "4.265e+04" and f"{T['rate']:.3e}" == "1.718e+07" and f"{T['Q']:.4f}" == "0.0025"
    assert f"{T['fc']:.2f}" == "16.85" and f"{T['t_slow'] * 1e3:.2f}" == "9.44" and f"{T['t_fast'] * 1e9:.1f}" == "58.2"
    assert abs(T["t_slow"] - T["gam"] / T["kappa"]) / T["t_slow"] < 1e-4 and abs(T["t_fast"] - T["m"] / T["gam"]) / T["t_fast"] < 1e-4
    # 吸收功率：公式對 ODE 對摩擦損耗；書上的 4 倍
    for W, txt in ((0.5, "0.1000"), (1.0, "1.0000"), (2.0, "0.1000")):
        pf = power_formula(W)
        pin, loss = power_ode(W)
        assert f"{pf:.4f}" == txt and abs(pin - pf) < 1e-8 and abs(loss - pf) < 1e-8
    assert f"{S['power_trap']:.2e}" == "1.38e-17"
    # 流體：連續方程 ρ = (k/ω) J；擴散極點
    assert abs(chi_rhoJ(0.7, 1.3) - 1.3 / 0.7 * chi_JJ(0.7, 1.3)) < 1e-14 and f"{S['Dk2']:.1f}" == "16.9"
    # 量子：譜表示對時間積分；量子振子 = 古典；FDT 與細節平衡逐條
    Es, Os = random_system()
    wq = np.array([0.5, 1.0, 2.0])
    a, b = kubo_spectral(Es, Os, 1.0, wq, 0.1), kubo_time(Es, Os, 1.0, wq, 0.1)
    assert np.max(np.abs(a - b)) < 1e-3
    assert np.allclose(kubo_osc(np.array([0.5, 1.5]), eps=0.05), chi_osc(np.array([0.5 + 0.05j, 1.5 + 0.05j]), gamma=0.0), atol=1e-12)
    assert np.allclose(kubo_osc(np.array([0.5, 1.5]), beta=1.0, eps=0.05), kubo_osc(np.array([0.5, 1.5]), beta=5.0, eps=0.05), atol=1e-10)
    for beta in (0.5, 1.0, 3.0):
        L = spectral_lines(Es, Os, beta)
        assert max(abs(c - 0.5 * (1 - math.exp(-beta * w)) * s_) for w, c, s_ in L) < 1e-12
        assert all(c >= -1e-15 for w, c, s_ in L if w > 0)
    # FDT 古典：模擬週期圖對 Lorentz 對離散取樣精確譜；擬合 f_c、κ
    f, Ss, Sa = psd_sim()
    sel = f < 200
    assert abs(np.mean(Ss[sel] / Sa[sel]) - 1) < 0.05 and np.max(np.abs(Sa[f < 100] / psd_trap(f[f < 100]) - 1)) < 0.01
    fc, kap, D = fit_corner(f, Ss)
    assert f"{fc:.1f}" == "17.4" and f"{kap * 1e6:.2f}" == "1.00" and abs(D / KS_.bead(KS_.BEAD_WATER)["D"] - 1) < 0.05
    var = integrate.quad(psd_trap, 0, np.inf)[0]
    assert abs(var / (KB * T["T"] / T["kappa"]) - 1) < 1e-5
    wg2 = np.array([10.0, 1e3, 1e5])
    assert np.allclose(psd_exact(wg2), 2 * KB * T["T"] / wg2 * chi_trap(wg2).imag, rtol=1e-12)
    Q = S["qtab"]
    assert [f"{r['x']:.3g}" for r in Q] == ["0.00016", "0.16", "95.9"] and f"{Q[1]['nB']:.2f}" == "5.76" and f"{Q[1]['ratio']:.3f}" == "0.852"
    assert f"{Q[0]['ratio']:.5f}" == "0.99984" and f"{Q[1]['q_over_c']:.3f}" == "1.082"
    # Kubo 輸運
    Dg, Dm = S["gk"]
    assert f"{Dg:.4f}" == "0.1182" and f"{Dm:.4f}" == "0.1181"
    dn = S["drude"]
    assert f"{dn['tau']:.2e}" == "2.50e-14" and f"{dn['f_roll'] / 1e12:.2f}" == "6.37"
    a, b = drude_fsum()
    assert abs(a - b) < 1e-8
    assert abs(_pv(lambda x: float(drude(x).imag), 0.4, -4000, 4000) - float(drude(0.4).real)) < 1e-3
    sj = _sage_json()
    if sj:
        assert sj["chi_t_ok"] and sj["re_im_ok"] and sj["poles_lhp_ok"] and sj["sum_rule"] == "1" and sj["f_sum"] == "1"
        assert sj["power_ok"] and sj["power_tong_factor"] == "4" and sj["rhoJ_minus_ok"] and not sj["rhoJ_plus_ok"]
        assert sj["kubo_osc_ok"] and sj["fdt_ok"] and sj["classical_limit"] == "2/(beta*w) + 1" and sj["ou_fdt_ok"] and sj["equipartition_ok"]
        assert sj["drude_fsum_ok"] and sj["debye_kk_ok"]
    return True, bool(sj)


if __name__ == "__main__":
    ok, sage = check()
    print("kin_resp：第 4 章數學全部驗證通過" + ("（含 SageMath 對照）" if sage else "（尚無 SageMath 對照）"))
