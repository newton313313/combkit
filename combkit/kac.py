# 由 combkit/tools/sync_from_kac_telegraph.py 從 etudiant/topics/kac_telegraph 的 codes/utils/kac.py 複製；請改那份再同步。
"""
kac.py —— Kac (1974)「A stochastic model related to the telegrapher's equation」的數學（純 Python，不 import manim）

（相對路徑以 manim\\projects\\etudiant\\topics\\kac_telegraph\\codes\\ 為基準。）
來源：研究生的 original\\kaccore.py 與 13 支演示；本檔重新整理，每個數字至少兩種獨立算法，另與 SageMath 對照
（sage_check\\kac_sage.py → kac_sage.json；check() 讀 json，平常不需要 Sage）。論文式號照研究生的 README。

模型：粒子以速率 v 在直線上跑，每單位時間平均掉頭 a 次（Poisson 時鐘）。
  離散版 (1)–(9)：每步 Δt 走 vΔt，以機率 p = aΔt 掉頭。S_n = vΔt Σ_k ε_1⋯ε_k。
  連續版 (11)(12)：∂F±/∂t = ±v ∂F±/∂x + a(F∓ − F±)；F = (F⁺+F⁻)/2 滿足電報方程 (16)
      (1/v²)F_tt + (2a/v²)F_t = F_xx，F(x,0) = φ，F_t(x,0) = 0（(17)(18)）。
  Kac 公式 (26)：F(x,t) = ½⟨φ(x + vT(t))⟩ + ½⟨φ(x − vT(t))⟩，T(t) = ∫₀ᵗ (−1)^{N(τ)} dτ（隨機化時間）。

API（a、v 預設 1）：
  離散：discrete_walk(n_paths, n_steps, a, dt, v, rng)；recursion(phi, n, p)（後向 (8)(9)）；forward_probs(n, p)（前向機率流）
        mean_disp(n, p)（E[S_n]/vΔt = Σ(1−2p)^k）
  連續：telegraph_multiplier(xi, t, a, v)＝e^{−at}[cosh ωt + (a/ω) sinh ωt]，ω=√(a²−ξ²v²)；Fpm_multiplier(xi, t, a, v)（2×2 矩陣指數）
        solve_fourier(phi, x, t, a, v)；heat_kernel(x, t, D)；heat_mass_outside(v, t, D)＝erfc(vt/√(4Dt))
  點源：green(x, t, a, v)（連續部分，Goldstein 1951）；atom_weight(a, t)＝e^{−at}/2；green_mass(t, a, v)
  Poisson：poisson_pmf(k, a, t)；parity_mean(a, t)＝⟨(−1)^N⟩＝e^{−2at}；randomized_time(a, t, n, rng)
        kac_mc(phi, x, t, a, v, n, rng)（Kac 公式的蒙地卡羅）
  動差：mu1, mu2（閉式）；mu_n_exact(n)（sympy 部分分式反 Laplace，回傳 t、a 的式子）；mu_n(n, t, a)（數值）
        msd(t, a, v)＝v²μ₂；laplace_g(S, xi, a, v)＝(S+2a)/(S(S+2a)+ξ²v²)（(45)）
  高維：tele2d_radial(r, t, s2, a, v)、wave2d_radial(r, T, s2, v)（高斯初值的 Hankel 變換）
  數字：screen_numbers()（場景與導讀用的每一個數字）；check()
"""
from __future__ import annotations

import functools
import json
import math
import pathlib
import time

import numpy as np
from scipy import integrate, special

A0, V0 = 1.0, 1.0


# --------------------------------------------------------------------- 離散模型
def discrete_walk(n_paths, n_steps, a=A0, dt=0.1, v=V0, rng=None, both=True):
    """位置（以格點數為單位）陣列 (n_paths, n_steps+1)。第一步往初始方向；both=True 時一半往左出發。"""
    rng = np.random.default_rng(rng)
    eps = np.where(rng.random((n_paths, n_steps - 1)) < a * dt, -1, 1)
    sgn = np.concatenate([np.ones((n_paths, 1), int), np.cumprod(eps, axis=1)], axis=1)
    if both:
        sgn[n_paths // 2:] *= -1
    return np.concatenate([np.zeros((n_paths, 1), int), np.cumsum(sgn, axis=1)], axis=1)


def recursion(phi_vals, n_steps, p):
    """(8)(9)：F_n^+(x) = (1−p)F_{n−1}^+(x+vΔt) + p F_{n−1}^−(x+vΔt)，F^- 對稱。回傳 (Fp, Fm)，形狀 (n+1, len)。"""
    Fp, Fm = [np.asarray(phi_vals, float)], [np.asarray(phi_vals, float)]
    for _ in range(n_steps):
        fp, fm = Fp[-1], Fm[-1]
        Fp.append(p * np.roll(fm, -1) + (1 - p) * np.roll(fp, -1))
        Fm.append(p * np.roll(fp, 1) + (1 - p) * np.roll(fm, 1))
    return np.array(Fp), np.array(Fm)


def forward_probs(n, p):
    """從原點往右出發、走 n 步後（位置 k, 目前方向 ±）的機率：前向機率流（和後向遞迴獨立的算法）。
    回傳 (ks, P_right, P_left)，ks = −n..n。"""
    size = 2 * n + 1
    R, L = np.zeros(size), np.zeros(size)
    R[n + 1] = 1.0                                  # 第一步一定往右：在 k = 1、方向 +
    for _ in range(n - 1):
        R2, L2 = np.zeros(size), np.zeros(size)
        R2[1:] += (1 - p) * R[:-1]; L2[:-1] += p * R[1:]
        L2[:-1] += (1 - p) * L[1:]; R2[1:] += p * L[:-1]
        R, L = R2, L2
    return np.arange(-n, n + 1), R, L


def mean_disp(n, p):
    """E[S_n]/(vΔt) = Σ_{k=0}^{n−1} (1−2p)^k（從右出發）。"""
    return sum((1 - 2 * p) ** k for k in range(n))


# --------------------------------------------------------------------- 連續：Fourier
def telegraph_multiplier(xi, t, a=A0, v=V0):
    xi = np.asarray(xi, float)
    w = np.sqrt((a * a - (xi * v) ** 2).astype(complex))
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.exp(-a * t) * (np.cosh(w * t) + np.where(np.abs(w) > 1e-12, a * np.sinh(w * t) / np.where(np.abs(w) > 1e-12, w, 1), a * t))
    return r.real


def Fpm_multiplier(xi, t, a=A0, v=V0):
    """(11)(12) 的模態 e^{−iξx}：d/dt (u⁺,u⁻) = M (u⁺,u⁻)，M = [[−iξv−a, a],[a, iξv−a]]，初值 (1,1)。"""
    from scipy.linalg import expm
    out = np.empty((len(np.atleast_1d(xi)), 2), complex)
    for k, z in enumerate(np.atleast_1d(xi)):
        M = np.array([[-1j * z * v - a, a], [a, 1j * z * v - a]])
        out[k] = expm(M * t) @ np.array([1.0, 1.0])
    return out[:, 0], out[:, 1]


def solve_fourier(phi, x, t, a=A0, v=V0):
    xi = 2 * np.pi * np.fft.fftfreq(len(x), x[1] - x[0])
    return np.fft.ifft(np.fft.fft(phi) * telegraph_multiplier(xi, t, a, v)).real


def heat_kernel(x, t, D):
    return np.exp(-np.asarray(x) ** 2 / (4 * D * t)) / math.sqrt(4 * math.pi * D * t)


def heat_mass_outside(v, t, D):
    """熱方程（點源）跑到光錐 |x| > vt 外的質量。"""
    return float(special.erfc(v * t / math.sqrt(4 * D * t)))


# --------------------------------------------------------------------- 點源解
def green(x, t, a=A0, v=V0):
    """連續部分 p(x,t) = (a e^{−at}/2v)[I₀(aρ) + (t/ρ) I₁(aρ)]，ρ = √(t² − x²/v²)，|x| < vt。"""
    x = np.asarray(x, float)
    s = t * t - (x / v) ** 2
    out = np.zeros_like(x)
    m = s > 0
    r = np.sqrt(s[m]); z = a * r
    out[m] = a / (2 * v) * np.exp(-a * t + z) * (special.i0e(z) + t * special.i1e(z) / r)
    return out


def atom_weight(a, t):
    return 0.5 * math.exp(-a * t)


def green_mass(t, a=A0, v=V0):
    """連續部分的總質量（數值積分）＋兩個原子：應為 1。"""
    cont = integrate.quad(lambda x: float(green(np.array([x]), t, a, v)[0]), -v * t, v * t, limit=200)[0]
    return cont + 2 * atom_weight(a, t)


# --------------------------------------------------------------------- Poisson 與 Kac 公式
def poisson_pmf(k, a, t):
    return math.exp(-a * t) * (a * t) ** k / math.factorial(k)


def parity_mean(a, t):
    return math.exp(-2 * a * t)


def randomized_time(a=A0, t=1.0, n=10000, rng=None):
    rng = np.random.default_rng(rng)
    T, s, sign = np.zeros(n), np.zeros(n), np.ones(n)
    alive = np.ones(n, bool)
    while alive.any():
        idx = np.flatnonzero(alive)
        end = np.minimum(s[idx] + rng.exponential(1 / a, len(idx)), t)
        T[idx] += sign[idx] * (end - s[idx])
        s[idx] = end
        sign[idx] *= -1
        alive[idx] = end < t
    return T


def kac_mc(phi, x, t, a=A0, v=V0, n=200000, rng=None):
    """Kac 公式 (26) 的蒙地卡羅：½⟨φ(x+vT)⟩ + ½⟨φ(x−vT)⟩。回傳 (估計, 標準誤)。"""
    T = randomized_time(a, t, n, rng)
    vals = 0.5 * (phi(x + v * T) + phi(x - v * T))
    return float(vals.mean()), float(vals.std() / math.sqrt(n))


# --------------------------------------------------------------------- 動差與 Laplace
def mu1(t, a=A0):
    return (1 - math.exp(-2 * a * t)) / (2 * a)


def mu2(t, a=A0):
    return (t - (1 - math.exp(-2 * a * t)) / (2 * a)) / a


def msd(t, a=A0, v=V0):
    return v * v * mu2(t, a)


def _pq(n):
    return ((n + 1) // 2, (n + 1) // 2) if n % 2 else (n // 2 + 1, n // 2)


@functools.lru_cache(maxsize=None)
def mu_n_exact(n):
    """μ_n(t) = n!·L⁻¹[S^{−p}(S+2a)^{−q}]（(43)）：sympy 部分分式後逐項反變換。回傳 sympy 式子（符號 t、a）。"""
    import sympy as sp
    S, t, a = sp.symbols("S t a", positive=True)
    p, q = _pq(n)
    expr = 0
    for term in sp.Add.make_args(sp.apart(1 / (S ** p * (S + 2 * a) ** q), S)):
        c, rest = term.as_independent(S)
        base, k = (rest.as_base_exp() if rest != 1 else (S, 0))
        k = -k
        if base == S:
            expr += c * t ** (k - 1) / sp.factorial(k - 1)
        else:
            expr += c * t ** (k - 1) * sp.exp(-2 * a * t) / sp.factorial(k - 1)
    return sp.simplify(sp.factorial(n) * expr)


def mu_n(n, t, a=A0):
    import sympy as sp
    return float(mu_n_exact(n).subs({sp.Symbol("t", positive=True): t, sp.Symbol("a", positive=True): a}))


def laplace_g(S, xi, a=A0, v=V0):
    return (S + 2 * a) / (S * (S + 2 * a) + (xi * v) ** 2)


# --------------------------------------------------------------------- 二維
_K = np.linspace(0, 60, 6001)


def tele2d_radial(r, t, s2=0.02, a=A0, v=V0):
    """二維電報方程、高斯初值（每方向變異數 s2）、零初速：F(r) = ∫ k J₀(kr) Φ(k) m(k,t) dk / 2π。"""
    Phi = np.exp(-s2 * _K ** 2 / 2)
    m = telegraph_multiplier(_K, t, a, v)
    return np.array([np.trapz(_K * special.j0(_K * rr) * Phi * m, _K) / (2 * np.pi) for rr in np.atleast_1d(r)])


def wave2d_radial(r, T, s2=0.02, v=V0):
    Phi = np.exp(-s2 * _K ** 2 / 2)
    return np.array([np.trapz(_K * special.j0(_K * rr) * Phi * np.cos(_K * v * T), _K) / (2 * np.pi) for rr in np.atleast_1d(r)])


# --------------------------------------------------------------------- 場景與導讀用的數字
@functools.lru_cache(maxsize=None)
def screen_numbers():
    """每一個上畫面或進導讀的數字（a = v = 1 除非另註）。"""
    N = {}
    p = 0.1
    N["p"] = p
    N["mean_two_steps"] = 1 + (1 - 2 * p)                      # 兩步後平均位置 / vΔt
    N["keep_prob_10"] = (1 - p) ** 9                            # 10 步一次都沒掉頭
    t = 3.0
    N["atom_t3"] = atom_weight(1.0, t)                           # 每個原子 e^{−3}/2
    N["parity_t1"] = parity_mean(1.0, 1.0)                       # e^{−2}
    N["mu1_t1"] = mu1(1.0)
    N["mu2_t1"] = mu2(1.0)
    N["msd_t10"] = msd(10.0)                                     # 長時間 ≈ 2Dt − ...
    N["D"] = V0 ** 2 / (2 * A0)
    N["heat_out_k1"] = heat_mass_outside(1.0, 1.0, 0.5)          # 32%
    N["mc_ratio"] = (2.0 / 0.01) / (1.0 * 2.0 + 1)               # 200/3 ≈ 67
    N["green_mass_t2"] = green_mass(2.0)
    N["crossover_t"] = 1 / (2 * A0)
    rr = np.linspace(0, 1.5, 151)
    F = tele2d_radial(rr, 0.5)
    N["tele2d_min_t05"] = float(F.min())
    N["tele2d_argmin_t05"] = float(rr[np.argmin(F)])
    W = wave2d_radial(rr, 0.5)
    N["wave2d_min_T05"] = float(W.min())
    N["mu4_t1"] = mu_n(4, 1.0)
    N["mu3_t1"] = mu_n(3, 1.0)
    # K04：小山丘（高斯，σ = 0.3）在 t = 3，電報解與熱方程（D = v²/2a）的相對最大差
    x = np.linspace(-12, 12, 4096, endpoint=False)
    phi = np.exp(-x ** 2 / 0.18) / math.sqrt(2 * math.pi * 0.09)
    xi = 2 * np.pi * np.fft.fftfreq(len(x), x[1] - x[0])
    for a in (2, 10, 30):
        F = solve_fourier(phi, x, 3.0, a, 1.0)
        H = np.fft.ifft(np.fft.fft(phi) * np.exp(-xi ** 2 * 3.0 / (2 * a))).real
        N[f"hill_reldiff_a{a}"] = float(np.abs(F - H).max() / H.max())
    # K05：從 0 出發、t = 2 落在 [1, 2] 的機率（精確）；Poisson(at = 3) 的機率
    N["P_interval_t2"] = integrate.quad(lambda y: float(green(np.array([y]), 2.0)[0]), 1, 2)[0] + atom_weight(1, 2.0)
    N["poisson_at3"] = [poisson_pmf(k, 1.0, 3.0) for k in range(8)]
    # K06：原子與中心密度
    N["atoms"] = {t: atom_weight(1.0, t) for t in (0.5, 1.0, 2.0, 3.0)}
    N["green0"] = {t: float(green(np.array([0.0]), t)[0]) for t in (1.0, 2.0, 3.0)}
    return N


# --------------------------------------------------------------------- 自我測試
def _sage():
    here = pathlib.Path(__file__).resolve().parent
    for sj in (here.parent / "sage_check" / "kac_sage.json",            # etudiant：codes/sage_check/
               here / "data" / "kac_sage.json"):                        # combkit：combkit/data/
        if sj.exists():
            return json.loads(sj.read_text(encoding="utf-8"))
    return None


def check():
    t0 = time.time()
    rng = np.random.default_rng(2026)
    # 1. 離散：前向機率流 = 後向遞迴 = 模擬
    n, p = 12, 0.15
    ks, R, L = forward_probs(n, p)
    assert abs(R.sum() + L.sum() - 1) < 1e-12
    K = 3 * n
    for k0 in range(-n, n + 1):                                  # 後向遞迴：φ = 1{x = k0}，F_n^+(0) = P(S_n = k0 | 往右出發)
        phi = np.zeros(2 * K + 1); phi[K + k0] = 1
        Fp, _ = recursion(phi, n, p)
        assert abs(Fp[n][K] - (R + L)[k0 + n]) < 1e-12
    pos = discrete_walk(200000, n, a=p, dt=1.0, rng=rng, both=False)[:, -1]
    assert abs(pos.mean() - mean_disp(n, p)) < 4 * pos.std() / math.sqrt(len(pos))
    assert abs((R * ks).sum() + (L * ks).sum() - mean_disp(n, p)) < 1e-12
    # 2. 連續：F = (F⁺+F⁻)/2 的乘數 = 電報方程乘數；a = 0 是 cos(ξvt)
    xi = np.linspace(-6, 6, 41)
    up, um = Fpm_multiplier(xi, 1.3, 0.7, 1.2)
    assert np.allclose(0.5 * (up + um).real, telegraph_multiplier(xi, 1.3, 0.7, 1.2), atol=1e-12)
    assert np.allclose(telegraph_multiplier(xi, 2.0, 0.0, 1.0), np.cos(xi * 2.0), atol=1e-12)
    # 3. 點源：總質量 1；Fourier 變換 = 乘數
    for tt in (0.5, 2.0, 5.0):
        assert abs(green_mass(tt) - 1) < 1e-8
    ft = integrate.quad(lambda y: float(green(np.array([y]), 2.0)[0]) * math.cos(1.7 * y), -2, 2, limit=200)[0] \
        + 2 * atom_weight(1, 2.0) * math.cos(1.7 * 2.0)                 # 光錐邊上導數發散，梯形法收斂慢，用 quad
    assert abs(ft - telegraph_multiplier(np.array([1.7]), 2.0)[0]) < 1e-6
    # 4. Kac 公式：蒙地卡羅 = 精確
    ind = lambda y: ((y >= 1) & (y <= 2)).astype(float)
    est, se = kac_mc(ind, 0.0, 2.0, n=200000, rng=rng)
    xx = np.linspace(1, 2, 4001)
    exact = np.trapz(green(xx, 2.0), xx) + atom_weight(1, 2.0)    # x = 0 出發，原子在 +2（邊界算在區間內）
    assert abs(est - exact) < 4 * se, (est, exact, se)
    # 5. Poisson：⟨(−1)^N⟩、μ₁、μ₂ 閉式 = 級數 = 模擬
    assert abs(sum((-1) ** k * poisson_pmf(k, 1.0, 1.3) for k in range(60)) - parity_mean(1.0, 1.3)) < 1e-14
    T = randomized_time(1.0, 1.0, 400000, rng)
    assert abs(T.mean() - mu1(1.0)) < 4 * T.std() / math.sqrt(len(T))
    assert abs((T ** 2).mean() - mu2(1.0)) < 4 * (T ** 2).std() / math.sqrt(len(T))
    assert abs(mu_n(1, 1.0) - mu1(1.0)) < 1e-14 and abs(mu_n(2, 1.0) - mu2(1.0)) < 1e-14
    from mpmath import invertlaplace, mpf
    for nn in (3, 4, 5):
        pp, qq = _pq(nn)
        num = float(math.factorial(nn) * invertlaplace(lambda s: 1 / (s ** pp * (s + 2) ** qq), mpf(1.0), method="talbot"))
        assert abs(num - mu_n(nn, 1.0)) < 1e-10
        assert abs((T ** nn).mean() - mu_n(nn, 1.0)) < 4 * (T ** nn).std() / math.sqrt(len(T))
    # 6. Laplace (45)：對 t 數值積分 = 閉式（含高頻，級數不收斂的區域）
    for S, z in ((0.7, 0.3), (1.5, 4.0), (0.4, 9.0)):
        num = integrate.quad(lambda tt: math.exp(-S * tt) * telegraph_multiplier(np.array([z]), tt)[0], 0, 80, limit=400)[0]
        assert abs(num - laplace_g(S, z)) < 1e-7
    # 7. 擴散極限與光錐
    assert abs(heat_mass_outside(1, 1, 0.5) - special.erfc(1 / math.sqrt(2))) < 1e-15
    xx = np.linspace(-6, 6, 6001)
    errs = [np.abs(green(xx, 1.0, k, math.sqrt(k)) - heat_kernel(xx, 1.0, 0.5)).max() for k in (25, 50, 100, 200)]
    slope = np.polyfit(np.log([25, 50, 100, 200]), np.log(errs), 1)[0]
    assert -1.15 < slope < -0.85, slope
    # 8. 二維：⟨波動解(T)⟩ = 電報乘數（逐頻率），且解會變負；波動方程本身也會變負
    N = screen_numbers()
    assert N["tele2d_min_t05"] < -0.1 and N["wave2d_min_T05"] < -0.1
    kk = np.array([0.5, 2.0, 7.0])
    Tm = randomized_time(1.0, 1.5, 300000, rng)
    mc = np.array([np.cos(k * Tm).mean() for k in kk])
    assert np.allclose(mc, telegraph_multiplier(kk, 1.5), atol=4 / math.sqrt(len(Tm)))
    # 9. 數字
    assert abs(N["heat_out_k1"] - 0.3173) < 1e-4 and round(N["mc_ratio"]) == 67
    assert abs(N["mean_two_steps"] - 1.8) < 1e-12
    # 10. SageMath
    sg = _sage()
    if sg:
        import sympy as sp
        for nn in range(1, 7):
            mine = mu_n_exact(nn)
            assert sp.simplify(mine - sp.sympify(sg["mu"][str(nn)], locals={"t": sp.Symbol("t", positive=True),
                                                                             "a": sp.Symbol("a", positive=True)})) == 0, nn
        assert abs(N["heat_out_k1"] - sg["heat_out_k1"]) < 1e-12
        for key, val in sg["green_t2"].items():
            assert abs(green(np.array([float(key)]), 2.0)[0] - val) < 1e-12, key
        assert abs(telegraph_multiplier(np.array([0.5]), 2.0)[0] - sg["mult_xi05_t2"]) < 1e-12
        assert abs(telegraph_multiplier(np.array([3.0]), 2.0)[0] - sg["mult_xi3_t2"]) < 1e-12
    print(f"kac：離散（前向＝後向＝模擬）、連續（2×2 指數＝電報乘數）、點源（質量 1、Fourier）、Kac 公式蒙地卡羅、動差（閉式＝反 Laplace＝模擬）、"
          f"Laplace (45)、擴散極限、二維變負{'、SageMath 對照（kac_sage.json）' if sg else '（Sage 未對照：找不到 kac_sage.json）'}全部驗證通過（{time.time() - t0:.1f} 秒）")
    return True


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
