# 由 combkit/tools/sync_from_milling_dde.py 從 milling_dde 專案的 codes/utils/dde_core.py 複製；請改 milling_dde 那份再同步。
r"""dde_core.py —— milling_dde 第 D 章（時滯微分方程）的數學模組（純 Python＋numpy／scipy；檔尾 check() 是自我測試）

（相對路徑以 manim\projects\milling_dde\codes\ 為基準。）場景裡記作 DC。
來源：使用者提供的 milling_and_DDE.zip 裡的 dde_gifs\dde_core.py（2026-10-29 原樣複製，解開在 ..\ref\milling_and_DDE\），
加上場景與導讀要用的：Hutchinson、SIRS 暫時免疫的特徵根與臨界時滯、帶存活因子的時滯 SI、模型 2 的成長率、screen_numbers、check。
原檔的說明：

DDE 數值核心：單一離散時滯的 RK4、時滯 Malthus 的步進法精確解、
Lambert W 特徵根、Freedman–Kuang 臨界時滯、中立型方程的積分器。

對應 R. Ouifki, "A Brief Introduction to Delay Differential Equations and
Applications" (2021) 的講義。

    python utils/dde_core.py      （在 codes\ 裡）自我測試，最後一行印出「dde_core：全部驗證通過」
"""
import math

import numpy as np
from scipy.special import lambertw


# ----------------------------------------------------------- 通用 RK4 積分器
LEFT_HISTORY = True     # dde_rk4 的預設（2026-11-15 修正）；legacy_interpolation() 切回舊版


def legacy_interpolation(on=True):
    """切回 2026-11-15 以前的插值（[-h, 0] 用 x0 與右導數）。只給 milling_dde 第 D 章的場景與導讀用：
    它們的影片與 PDF（2026-10-30）是用舊版算的，畫面上的數字（例如 D02 的 2.2×10⁻⁵、D03 的表、D07 的曲線）要和影片一致。
    新的計算不要呼叫。影響 dde_rk4 與經由它的 hutchinson、hutchinson_cycle。"""
    global LEFT_HISTORY
    LEFT_HISTORY = not on


def dde_rk4(f, tau, T, phi, x0=None, M=200, left_history=None):
    """解 x'(t) = f(t, x(t), x(t - tau))，t ∈ [0, T]，步長 h = tau / M。

    phi(θ) 給出 θ ∈ [-tau, 0) 的歷史；x0 為 t = 0 的值（預設 phi(0)，
    允許歷史在 0 處不連續）。延遲值落在格點上時直接取值；RK4 中點的
    延遲值用三次 Hermite 插值（用存下的 x 與 x'），整體是四階。
    回傳 (t, x)，t 從 -tau 開始，x 形狀為 (len(t), n)。

    left_history（2026-11-15 修正；None＝用模組的 LEFT_HISTORY，預設 True）：區間 [-h, 0] 屬於歷史，那一格的 Hermite 插值
    （以及 t = tau 那一步的 k4）用歷史在 0 的左極限 phi(0⁻) 與左導數 phi'(0⁻)；歷史在 0 不連續（x0 ≠ phi(0⁻)）時
    x' 在 t = tau 也跳躍，區間 [tau-h, tau] 的 Hermite 再用 tau 的左導數 f(tau, x(tau), phi(0⁻))（2026-11-16 補上）。
    舊版（left_history=False）用的是 t = 0 的值 x0 與方程給的右導數 f(0, x0, phi(-tau))；
    歷史的導數在 0 跳躍時（常見情形）整體只剩二階：N' = rN(t-tau)、N ≡ 1 時誤差恰好
    r²h²/12（r = -1、M = 100：8.3e-6；r = -π/2：2.2e-5）。修正後 < 1e-9。
    D02 的影片（2026-10-30）顯示的 2.2×10⁻⁵ 就是舊版的誤差；要重現舊數字時傳 left_history=False
    或先呼叫 legacy_interpolation()。
    """
    if left_history is None:
        left_history = LEFT_HISTORY
    h = tau / M
    n_steps = int(round(T / h))
    x0 = np.atleast_1d(np.asarray(phi(0.0) if x0 is None else x0, float))
    dim = x0.size
    t = h * np.arange(-M, n_steps + 1)
    X = np.empty((M + n_steps + 1, dim))
    F = np.empty_like(X)
    for i in range(M):
        X[i] = np.atleast_1d(phi(t[i]))
        F[i] = (np.atleast_1d(phi(t[i] + 1e-6 * h)) - np.atleast_1d(phi(t[i] - 1e-6 * h))) / (2e-6 * h)
    X[M] = x0
    if left_history:                              # 歷史在 0 的左極限與左導數（[-h, 0] 那一格用）
        dl = 1e-6 * h
        XL = np.atleast_1d(np.asarray(phi(0.0), float))
        FL = (XL - np.atleast_1d(phi(-2 * dl))) / (2 * dl)

    left_tau = {}                                 # t = tau 的左導數 f(tau, x(tau), φ(0⁻))（x0 ≠ φ(0⁻) 時 x' 在 tau 跳躍）

    def right_end(j):                             # 區間 [t_j, t_{j+1}] 右端的 (x, x')
        if left_history and j + 1 == M:
            return XL, FL
        if left_history and j + 1 == 2 * M and "F" in left_tau:
            return X[j + 1], left_tau["F"]
        return X[j + 1], F[j + 1]

    def mid(j):                                   # Hermite 中點值，區間 [t_j, t_{j+1}]
        xr, fr = right_end(j)
        return 0.5 * (X[j] + xr) + h / 8 * (F[j] - fr)

    for n in range(M, M + n_steps):
        j = n - M
        xd0, xd1, xdm = X[j], right_end(j)[0], mid(j)
        tn = t[n]
        k1 = f(tn, X[n], xd0)
        F[n] = k1
        k2 = f(tn + h / 2, X[n] + h / 2 * k1, xdm)
        k3 = f(tn + h / 2, X[n] + h / 2 * k2, xdm)
        k4 = f(tn + h, X[n] + h * k3, xd1)
        X[n + 1] = X[n] + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if left_history and n + 1 == 2 * M:
            left_tau["F"] = f(t[n + 1], X[n + 1], XL)
    F[-1] = f(t[-1], X[-1], X[-1 - M])
    return t, X


# ------------------------------------------- 變動時滯（隨時間或隨狀態）
def dde_rk4_varlag(f, lag, T, phi, h=0.01, t_hist=5.0):
    """解 x'(t) = f(t, x(t), x(t - lag(t, x(t))))，純量。

    lag 可以隨時間或隨狀態改變，但要 ≥ h（延遲點必須落在已算出的過去）。
    過去的值用三次 Hermite 插值（存 x 與 x'），t < 0 時直接用 phi。
    回傳 (t, x, d)：d 為每個格點上實際使用的時滯 lag(t, x(t))。
    """
    n = int(round(T / h))
    t = h * np.arange(n + 1)
    x = np.empty(n + 1)
    F = np.empty(n + 1)
    d = np.empty(n + 1)
    x[0] = phi(0.0)

    def past(s):
        if s <= 0:
            return phi(max(s, -t_hist))
        j = min(int(s / h), n - 1)
        u = (s - t[j]) / h
        h00, h10 = (1 + 2 * u) * (1 - u) ** 2, u * (1 - u) ** 2
        h01, h11 = u * u * (3 - 2 * u), u * u * (u - 1)
        return h00 * x[j] + h10 * h * F[j] + h01 * x[j + 1] + h11 * h * F[j + 1]

    def rhs(s, xv):
        return f(s, xv, past(s - lag(s, xv)))

    for i in range(n):
        d[i] = lag(t[i], x[i])
        k1 = rhs(t[i], x[i])
        F[i] = k1
        F[i + 1] = k1                     # 暫存：步內插值用不到第 i+1 點（lag ≥ h）
        k2 = rhs(t[i] + h / 2, x[i] + h / 2 * k1)
        k3 = rhs(t[i] + h / 2, x[i] + h / 2 * k2)
        k4 = rhs(t[i] + h, x[i] + h * k3)
        x[i + 1] = x[i] + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    d[n] = lag(t[n], x[n])
    F[n] = f(t[n], x[n], past(t[n] - d[n]))
    return t, x, d


# ----------------------------------------------- 時滯 Malthus：步進法精確解
def malthus_steps_exact(t, r, tau):
    """N'(t) = r N(t - tau)，歷史 N ≡ 1 的精確解（講義式 (5)）。

    在 [(n-1)τ, nτ] 上 N_n(t) = Σ_{k=0}^{n} r^k (t - (k-1)τ)^k / k!，
    每過一個時滯多一項多項式。回傳 (N, n)：n 為所在的步數（歷史為 0）。
    """
    t = np.asarray(t, float)
    n = np.where(t <= 0, 0, np.ceil(t / tau - 1e-12)).astype(int)
    N = np.ones_like(t)
    for k in range(1, int(n.max()) + 1 if n.size else 1):
        term = r ** k * np.clip(t - (k - 1) * tau, 0, None) ** k / math.factorial(k)
        N = N + np.where(n >= k, term, 0.0)
    return N, n


# ------------------------------------------ λ = r e^{-λτ} 的根：Lambert W
def malthus_roots(r, tau, branches=range(-6, 6)):
    """λ - r e^{-λτ} = 0 ⇔ (λτ) e^{λτ} = rτ ⇒ λ = W_k(rτ) / τ。"""
    return np.array([lambertw(r * tau, k) / tau for k in branches])


def rightmost_root_retarded(b, c, tau):
    """λ + b + c e^{-λτ} = 0（a = 0）的最右根：μ = λ + b 滿足 μτe^{μτ} = -cτe^{bτ}。
    實參數時主分支 W_0 給出實部最大的根。"""
    if tau == 0:
        return -(b + c)
    return lambertw(-c * tau * np.exp(b * tau), 0) / tau - b


# ------------------------------------------------- Freedman–Kuang 定理
def freedman_kuang_tau0(a, b, c):
    """x' + a x'(t-τ) + b x + c x(t-τ) = 0，|a| < 1、c² > b²、b + c > 0 時的臨界時滯。

    ω = sqrt((c² - b²)/(1 - a²))，θ = arccot(-(aω² + bc) / (ω(c - ab)))，τ0 = θ/ω。
    arccot 取值在 (0, π)。其他情況回傳 nan（穩定性與 τ 無關）。
    """
    if abs(a) >= 1 or c * c <= b * b or b + c <= 0:
        return np.nan, np.nan
    w = math.sqrt((c * c - b * b) / (1 - a * a))
    cot = -(a * w * w + b * c) / (w * (c - a * b))
    theta = math.atan2(1.0, cot)                  # arccot ∈ (0, π)
    return theta / w, w


def neutral_char(lam, a, b, c, tau):
    return lam + a * lam * np.exp(-lam * tau) + b + c * np.exp(-lam * tau)


# ------------------------------------------------------- 中立型方程積分器
def neutral_solve(a, b, c, tau, T, phi, dphi, M=400):
    """x'(t) + a x'(t-τ) + b x(t) + c x(t-τ) = 0，歷史 φ 在 [-τ, 0]。

    令 y = x + a x(t-τ)，則 y' = -b y + (ab - c) x(t-τ)（遲滯型），
    x(t) = y(t) - a x(t-τ)（差分方程）。y 用 RK4（延遲值線性插值），
    x' 再由方程本身遞推：x'(t) = -a x'(t-τ) - b x(t) - c x(t-τ)。
    回傳 (t, x, dx)，dx 取右極限。
    """
    h = tau / M
    n_steps = int(round(T / h))
    t = h * np.arange(-M, n_steps + 1)
    x = np.empty(t.size)
    dx = np.empty(t.size)
    x[:M + 1] = [phi(s) for s in t[:M + 1]]
    dx[:M] = [dphi(s) for s in t[:M]]
    y = x[M] + a * x[0]

    def rhs(yv, xd):
        return -b * yv + (a * b - c) * xd

    for n in range(M, M + n_steps):
        j = n - M
        xd0, xd1 = x[j], x[j + 1]
        xdm = 0.5 * (xd0 + xd1)
        k1 = rhs(y, xd0)
        k2 = rhs(y + h / 2 * k1, xdm)
        k3 = rhs(y + h / 2 * k2, xdm)
        k4 = rhs(y + h * k3, xd1)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        x[n + 1] = y - a * x[j + 1]
    for n in range(M, M + n_steps + 1):
        dx[n] = -a * dx[n - M] - b * x[n] - c * x[n - M]
    return t, x, dx


# ------------------------------------------------------------------ 小工具
def last_period(t, x, level):
    """用最後幾次往上穿越 level 的時間估計週期。"""
    s = np.sign(x - level)
    idx = np.where((s[:-1] < 0) & (s[1:] >= 0))[0]
    if idx.size < 3:
        return np.nan
    tc = t[idx] + (level - x[idx]) / (x[idx + 1] - x[idx]) * (t[idx + 1] - t[idx])
    return float(np.mean(np.diff(tc[-4:])))


# ============================================================================= 以下為 milling_dde 新增（2026-10-29）
from functools import lru_cache  # noqa: E402

from scipy.optimize import brentq  # noqa: E402


def hutchinson(tau, T, phi=lambda s: 0.5, r=1.0, K=1.0, M=100):
    """N' = r N (1 - N(t - tau)/K)，歷史 phi；回傳 (t, N)（N 是一維陣列）。與 dde_gifs.py 的 hutchinson 相同。"""
    t, X = dde_rk4(lambda t, x, xd: r * x * (1 - xd / K), tau, T, phi, M=M)
    return t, X[:, 0]


def hutchinson_cycle(rtau, T=400.0, tail=300.0, M=200):
    """r = K = 1、歷史 0.5：長時間後的振幅（max − min）與週期／τ。"""
    t, N = hutchinson(rtau, T, M=M)
    sel = t > tail
    per = last_period(t, N, 1.0)
    return float(N[sel].max() - N[sel].min()), per / rtau if np.isfinite(per) else np.nan


def malthus_model2_rate(b, p, mu, tau):
    """模型 2：N' = b p N(t - tau) - mu N 的成長率 λ = W0(b p τ e^{μτ})/τ − μ（實數主根）。"""
    if tau == 0:
        return b * p - mu
    return float((lambertw(b * p * tau * np.exp(mu * tau), 0) / tau).real - mu)


def sirs_char_rightmost(R0, gam, tau):
    """暫時免疫 SIRS（Brauer–Castillo-Chavez）在地方病平衡的特徵方程
    λ² + Aλ + Aγ(1 − e^{−λτ}) = 0（除掉守恆量帶來的 λ = 0）的最右根實部；與 dde_gifs.py 相同。"""
    A = R0 * gam * (1 - 1 / R0) / (1 + gam * tau)
    g = lambda z: z + A + A * gam * (1 - np.exp(-z * tau)) / z
    best = -np.inf
    for z0 in [complex(x, y) for x in (-0.5, 0.0, 0.3) for y in np.linspace(0.05, 3.0, 25)]:
        z = z0
        for _ in range(60):
            dz = 1e-7
            d = (g(z + dz) - g(z)) / dz
            step = g(z) / d
            z -= step
            if abs(step) < 1e-12:
                break
        if abs(g(z)) < 1e-9 and abs(z) > 1e-4:
            best = max(best, z.real)
    return best


def sirs_tau_c(R0=5.0, gam=1.0, lo=3.0, hi=6.0):
    """最右根實部由負轉正的免疫期 τ_c（GIF 10：R0 = 5 時 ≈ 4.62）。"""
    return brentq(lambda s: sirs_char_rightmost(R0, gam, s), lo, hi, xtol=1e-6)


def si_tau_star(Lam=0.1, d=0.1, beta=0.5):
    """帶生命動態的時滯 SI：R0 = Λβ/d²；乘上存活因子 e^{−dτ} 後 τ > ln R0 / d 疾病消失（GIF 18：≈ 16.1）。"""
    R0 = Lam * beta / d ** 2
    return R0, math.log(R0) / d


@lru_cache(maxsize=1)
def screen_numbers():
    """場景字幕與導讀要用的數字（全部由本模組算出；check() 逐一核對）。"""
    lam_c = malthus_roots(-1.0, math.pi / 2)
    k = int(np.argmax(lam_c.real))
    fk = freedman_kuang_tau0(0.0, 0.5, 1.5)
    amp16, p16 = hutchinson_cycle(1.6)
    amp20, p20 = hutchinson_cycle(2.0)
    amp14, _ = hutchinson_cycle(1.4)
    R0_si, tau_si = si_tau_star()
    return {
        "one_over_e": 1 / math.e,                       # N' = −N(t−τ)：τ < 1/e 單調衰減
        "tau_crit_malthus": math.pi / 2,                # r = −1：τ = π/2 時 λ = ±i，週期 2π
        "re_at_crit": float(lam_c[k].real), "im_at_crit": float(abs(lam_c[k].imag)),
        "hutch_rtau_crit": math.pi / 2,
        "hutch_amp_14": amp14, "hutch_amp_16": amp16, "hutch_amp_20": amp20,
        "hutch_per_16": p16, "hutch_per_20": p20,
        "fk_tau0": fk[0], "fk_omega": fk[1],            # (a, b, c) = (0, 0.5, 1.5)
        "sirs_tau_c": sirs_tau_c(),
        "si_R0": R0_si, "si_tau_star": tau_si,
        "nonunique_x0": math.sqrt(2) / 2,
    }


def check():
    S = screen_numbers()
    # 1. RK4 對步進法精確解（講義式 (5)）。2026-11-15 修正後四階：M = 100 的誤差 < 1e-9、M 加倍誤差變 1/16；
    #    舊版（left_history=False）在 [-h, 0] 用了右導數，誤差恰好 r²h²/12（r = −π/2 時傳播後 2.2e-5，D02 影片的數字）
    for r in (-math.pi / 2, -1.0, -0.5):
        t, X = dde_rk4(lambda t, x, xd: r * xd, 1.0, 10.0, lambda s: 1.0, M=100)
        ex, _ = malthus_steps_exact(t, r, 1.0)
        assert np.max(np.abs(X[:, 0] - ex)) < 1e-9
        t5, X5 = dde_rk4(lambda t, x, xd: r * xd, 1.0, 10.0, lambda s: 1.0, M=50)
        e5 = np.max(np.abs(X5[:, 0] - malthus_steps_exact(t5, r, 1.0)[0]))
        assert e5 / np.max(np.abs(X[:, 0] - ex)) > 12                        # 四階：比值約 16
        to, Xo = dde_rk4(lambda t, x, xd: r * xd, 1.0, 10.0, lambda s: 1.0, M=100, left_history=False)
        eo = np.max(np.abs(Xo[:, 0] - ex))
        assert 0.9 * r * r * 1e-4 / 12 < eo < 3e-5                          # 舊版：二階，至少 r²h²/12
    to, Xo = dde_rk4(lambda t, x, xd: -xd, 1.0, 10.0, lambda s: 1.0, M=100, left_history=False)
    assert abs(np.max(np.abs(Xo[:, 0] - malthus_steps_exact(to, -1.0, 1.0)[0])) - 1e-4 / 12) < 1e-12   # 恰好 h²/12
    # 歷史在 0 不連續（x0 ≠ φ(0⁻)）：x' = −x(t−1)、φ ≡ 1、x(0) = 0.5 的精確解（逐段多項式，s = t − k）：
    #   [0,1] 0.5 − s；[1,2] −0.5 − s/2 + s²/2；[2,3] −0.5 + s/2 + s²/4 − s³/6。x' 在 t = 1 從 −1 跳到 −0.5
    def exact_jump(tt):
        s = tt - np.floor(np.minimum(tt, 2.999999))
        return np.where(tt < 1, 0.5 - s, np.where(tt < 2, -0.5 - s / 2 + s * s / 2, -0.5 + s / 2 + s * s / 4 - s ** 3 / 6))
    ej = []
    for Mj in (50, 100):
        t, X = dde_rk4(lambda t, x, xd: -xd, 1.0, 3.0, lambda s: 1.0, x0=0.5, M=Mj)
        ej.append(np.max(np.abs(X[Mj:, 0] - exact_jump(t[Mj:]))))
    assert max(ej) < 1e-12, ej              # 分段三次以下：RK4 精確（2026-11-16 以前只有二階：M = 50、100 為 1.7e-5、4.2e-6）
    # 2. sin、cos(π/2 (t+1/2)) 都滿足 x' = −π/2 x(t−1)、x(0) = √2/2（講義 p.36）
    for g in (np.sin, np.cos):
        phi = lambda s, g=g: g(math.pi / 2 * (s + 0.5))
        t, X = dde_rk4(lambda t, x, xd: -math.pi / 2 * xd, 1.0, 6.0, phi, M=100)
        assert np.max(np.abs(X[:, 0] - phi(t))) < 1e-8
        assert abs(phi(0.0) - S["nonunique_x0"]) < 1e-12
    # 3. Lambert W 根代回特徵方程；τ = π/2 時最右根 = ±i
    for tau in (0.3, 1.0, math.pi / 2, 2.0):
        lam = malthus_roots(-1.0, tau)
        assert np.max(np.abs(lam + np.exp(-lam * tau))) < 1e-12
    assert abs(S["re_at_crit"]) < 1e-12 and abs(S["im_at_crit"] - 1) < 1e-12
    # τ < 1/e：最右根是實數（不振盪）；τ > 1/e：複數
    assert abs(malthus_roots(-1.0, 0.3)[6].imag) < 1e-12 and abs(malthus_roots(-1.0, 0.5)[6].imag) > 0.1
    # 4. Hutchinson：rτ = 1.4 收斂、1.6 與 2.0 有極限環，週期／τ ≈ 4.02、4.40
    assert S["hutch_amp_14"] < 1e-6
    assert abs(S["hutch_amp_16"] - 0.79) < 0.01 and abs(S["hutch_amp_20"] - 2.83) < 0.01
    assert abs(S["hutch_per_16"] - 4.02) < 0.01 and abs(S["hutch_per_20"] - 4.40) < 0.01
    # 5. Freedman–Kuang：τ0 處 iω 是根；a = 0 時 Lambert W 最右根在 τ0 換號
    for a, b, c in ((0.0, 0.5, 1.5), (0.4, 0.5, 1.5), (-0.6, -0.3, 1.0)):
        tau0, w = freedman_kuang_tau0(a, b, c)
        assert abs(neutral_char(1j * w, a, b, c, tau0)) < 1e-12
    tau0 = S["fk_tau0"]
    assert rightmost_root_retarded(0.5, 1.5, tau0 - 0.05).real < 0 < rightmost_root_retarded(0.5, 1.5, tau0 + 0.05).real
    # 6. 中立型積分器取 a = 0 = RK4；7. 變動時滯取常數 = RK4
    t1, x1, _ = neutral_solve(0.0, 0.0, 1.0, 1.0, 8.0, lambda s: 1.0, lambda s: 0.0, M=400)
    t2, X2 = dde_rk4(lambda t, x, xd: -xd, 1.0, 8.0, lambda s: 1.0, M=400)
    assert np.max(np.abs(x1 - X2[:, 0])) < 1e-5
    t1, x1, _ = dde_rk4_varlag(lambda t, x, xd: -xd, lambda t, x: 1.2, 20.0, lambda s: 1.0, h=0.01)
    t2, X2 = dde_rk4(lambda t, x, xd: -xd, 1.2, 20.0, lambda s: 1.0, M=120)
    assert np.max(np.abs(x1 - X2[120:, 0])) < 1e-4
    # 8. 建模：SIRS 臨界免疫期 ≈ 4.62（R0 = 5）；時滯 SI 的 τ* = ln R0 / d ≈ 16.1
    assert abs(S["sirs_tau_c"] - 4.62) < 0.01
    assert abs(S["si_R0"] - 5.0) < 1e-12 and abs(S["si_tau_star"] - 16.09) < 0.01
    # 9. 模型 2：成長率的正負只看 R = bp/μ
    assert malthus_model2_rate(2.0, 0.5, 0.5, 3.0) > 0 > malthus_model2_rate(2.0, 0.2, 0.5, 3.0)
    return S


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    S = check()
    for k_, v_ in S.items():
        print(f"{k_:18s} {v_}")
    print("dde_core：全部驗證通過")
