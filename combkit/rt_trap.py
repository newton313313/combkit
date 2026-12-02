# 由 combkit/tools/sync_from_walk017.py 從 walk017 專案的 codes/utils/rt_trap.py 複製；請改 walk017 那份再同步。
"""
rt_trap.py —— 延伸篇三：陷阱環境中的跑-轉運動（L. Angelani, arXiv:2303.03078v2）的數學（純 Python，不 import manim）。

模型（原文 (1)–(3)）：一維跑-轉粒子，速度 v，「翻滾率」alpha（每次翻滾隨機選方向，所以真正掉頭的速率是 alpha/2），
在陷阱區以速率 gamma(x) 永久卡住。起點 x = 0，左右各半。P = P_R + P_L（還在動的）、J = v(P_R − P_L)、P_B（卡住的）。
預設參數照原文 Fig. 2、Fig. 4：alpha = v = gamma = 1，a = lambda，b = 4 lambda（lambda = 1/sqrt 2）。

長度與時間
    lam(alpha, v, gamma)                    特徵長度 lambda = v / sqrt(gamma(alpha+gamma))               (21)
    lam_diff(D, gamma)                      擴散極限 sqrt(D/gamma)                                         (22)
無限陷阱區（第 III 節）
    p_active(x, t, alpha, v, gamma)         P(x,t) 的連續部分（Bessel）＝ e^{-gamma t} × 自由跑-轉           (17)
    ballistic_weight(t, alpha, gamma)       兩根 delta 各自的重量 e^{-(gamma+alpha/2)t}/2                    (17)
    p_blocked(x, t, ...)                    原文 (19) 的封閉式；p_blocked_quad 用 (18) 直接對時間積分（第二法）
    pb_st_inf(x, alpha, v, gamma)           穩態 (20)：e^{-|x|/lambda}/(2 lambda)
    survival_inf(t, gamma), tau_inf(gamma)  e^{-gamma t}、1/gamma                                          (26)(29)
    msd_inf(t, alpha, v, gamma)             MSD (32)；msd_free (33)、msd_inf_limit (34)、msd_diff (35)
    msd_inf_laplace(s, ...)                 (31)
Laplace 域的一般解（第 IV、V 節的第二法：自己列方程）
    laplace_solve(s, alpha, v, gamma, a, b=None)
                                            x > 0 分段常數 gamma：[0,a) 自由、[a,b) 陷阱、[b,∞) 自由（b=None 為半無限，a=0 為無限）；
                                            解 P、J 連續＋J(0+)=1/2，回傳 dict：每段 (左端, 右端, c_r, A_r, B_r) 及 phi（捕獲時間 LT）、
                                            surv（存活 LT）、mass（總和檢查 s·surv + phi = 1）
    coeff_semi_paper(s, ...)                原文 (47)(48)；coeff_finite_paper (65)–(69)
    phi_semi(s, ...)                        原文 (52)（mpmath，可吃複數 s）；phi_finite (72)；phi_diff_semi (55)
    phi_fp(s, alpha, v, a)                  首達 (57)；phi_fp_diff (59)
    tau_semi(alpha, v, gamma, a)            (53)；tau_wave (54)、tau_diff (56)、tau_fp (58)、tau_fp_diff (60)
    pb_st_semi(x, ...)                      (50)；pb_st_finite (70)
    small_s_AB(alpha, v, gamma, a, b)       (74)(75) 的 A、B
    phi_curve(kind, T=10, dt=0.002, ...)    畫圖用的 φ(t)（格點；跳躍乾淨）→ (t_mid, phi)
    survival_time(t, kind='finite', ...)    存活 S(t)（反 Laplace (1−φ~)/s）；有限區 ≈ A/√(πt)
    mean_capped(tm, kind='finite', ...)     E[min(T, tm)]（反 Laplace (1−φ~)/s²）：有限區時 ≈ 2A√(tm/π)＋常數 → 平均發散
    trajectory_at(traj, t), swarm(n, tmax, ..., seed)  粒子群動畫用：某時刻的 (x, sigma, stuck)、n 條可重現的軌跡
    phi_time(t, kind, ...)                  捕獲時間分佈 phi(t)：數值反 Laplace（de Hoog，mpmath；Talbot 在跳躍後會偏）；kind = 'semi' | 'finite' | 'fp'
時間域的第二法
    lattice_solve(alpha, v, gamma_fn, T, dt, X=None, record=...)
                                            精確輸運格點（dx = v dt，每步平移一格，再做翻滾與捕獲的精確指數更新）；
                                            回傳時間、存活、捕獲率 phi、MSD、最後的 P_B 等
    simulate(n, alpha, v, gamma, a=0, b=None, tmax=50, rng)
                                            事件驅動蒙地卡羅（翻滾、碰邊界、被捕各自的指數鐘）→ (捕獲時間, 捕獲位置)；沒被捕的時間為 inf
    trajectory(alpha, v, gamma, a, b, tmax, rng)
                                            單一粒子軌跡（畫時空圖用）：段端點 (t, x, sigma) 與結局
分數階次擴散（第 VI 節）
    msd_frac(t, alpha, v, gamma, D, nu)     (88)–(90)（scipy hyp1f1）；msd_frac_B_quad (95) 第二法；msd_frac_laplace (87)
    msd_frac_long(t, ...) / msd_frac_short  (94)、(97)
    stable_S(nu, size, rng)                 單邊穩定分佈（Laplace e^{-k^nu}，Chambers–Mallows–Stuck／Kanter）
    simulate_frac_msd(ts, n, alpha, v, gamma, D, nu, rng)
                                            蒙地卡羅：先跑-轉到被捕，之後做從被捕時刻起算的次擴散（逆穩定從屬子）
原文筆誤與摘要
    ERRATA                                  數值判定的原文筆誤（見 check 的 errata 段）
    summary()                               場景與講義用到的數字（全部由本檔算出、check() 核對）
"""
from __future__ import annotations

import math

import mpmath as mp
import numpy as np
from scipy import integrate, special

# ----------------------------------------------------------------------------------------------- 基本長度


def lam(alpha=1.0, v=1.0, gamma=1.0):
    return v / math.sqrt(gamma * (alpha + gamma))


def lam_diff(D, gamma):
    return math.sqrt(D / gamma)


# ----------------------------------------------------------------------------------------------- 無限陷阱區


def ballistic_weight(t, alpha=1.0, gamma=1.0):
    """(17) 兩根 delta（從沒翻滾、也沒被捕）各自的重量。"""
    return 0.5 * np.exp(-(gamma + alpha / 2) * np.asarray(t, float))


def p_active(x, t, alpha=1.0, v=1.0, gamma=1.0):
    """(17) 的連續部分：|x| < vt 時 e^{-(γ+α/2)t}/2 · [α/(2v) I0(αΔ/2v) + αt/(2Δ) I1(αΔ/2v)]。"""
    x = np.asarray(x, float)
    t = float(t)
    out = np.zeros_like(x)
    m = np.abs(x) < v * t
    dl = np.sqrt(v * v * t * t - x[m] ** 2)
    z = alpha * dl / (2 * v)
    # I1(z)/Δ 在 Δ→0 的極限 α/(4v)；用 i1e 避免溢位
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.where(dl > 1e-12, special.i1e(z) / np.where(dl > 1e-12, dl, 1.0), alpha / (4 * v))
    pre = 0.5 * np.exp(-(gamma + alpha / 2) * t + z)
    out[m] = pre * (alpha / (2 * v) * special.i0e(z) + alpha * t / 2 * r)
    return out


def p_blocked(x, t, alpha=1.0, v=1.0, gamma=1.0):
    """原文 (19)。"""
    x = np.atleast_1d(np.asarray(x, float))
    out = np.zeros_like(x)
    for i, xi in enumerate(x):
        if abs(xi) >= v * t:
            continue

        def f(tp):
            dl = math.sqrt(max(v * v * tp * tp - xi * xi, 0.0))
            return math.exp(-(gamma + alpha / 2) * tp) * special.i0(alpha * dl / (2 * v))

        dl = math.sqrt(v * v * t * t - xi * xi)
        first = math.exp(-(gamma + alpha / 2) * t) * special.i0(alpha * dl / (2 * v))
        integ = integrate.quad(f, abs(xi) / v, t, limit=200)[0]
        out[i] = gamma / (2 * v) * (first + (gamma + alpha) * integ)
    return out


def p_blocked_quad(x, t, alpha=1.0, v=1.0, gamma=1.0):
    """第二法：(18) P_B = γ ∫_0^t P(x,t') dt'（含 delta 的貢獻 γ/(2v) e^{-(γ+α/2)|x|/v}）。"""
    x = np.atleast_1d(np.asarray(x, float))
    out = np.zeros_like(x)
    for i, xi in enumerate(x):
        if abs(xi) >= v * t:
            continue
        cont = integrate.quad(lambda tp: p_active(np.array([xi]), tp, alpha, v, gamma)[0], abs(xi) / v, t, limit=200)[0]
        delta = math.exp(-(gamma + alpha / 2) * abs(xi) / v) / (2 * v)
        out[i] = gamma * (cont + delta)
    return out


def pb_st_inf(x, alpha=1.0, v=1.0, gamma=1.0):
    L = lam(alpha, v, gamma)
    return np.exp(-np.abs(np.asarray(x, float)) / L) / (2 * L)


def survival_inf(t, gamma=1.0):
    return np.exp(-gamma * np.asarray(t, float))


def tau_inf(gamma=1.0):
    return 1.0 / gamma


def msd_inf_laplace(s, alpha=1.0, v=1.0, gamma=1.0):
    return 2 * v * v / (s * (s + gamma) * (s + gamma + alpha))


def msd_inf(t, alpha=1.0, v=1.0, gamma=1.0):
    """(32)。gamma = 0 時改用 (33)。"""
    t = np.asarray(t, float)
    if gamma == 0:
        return msd_free(t, alpha, v)
    return 2 * v * v / (alpha * gamma * (alpha + gamma)) * (
        alpha * (1 - np.exp(-gamma * t)) - gamma * np.exp(-gamma * t) * (1 - np.exp(-alpha * t)))


def msd_free(t, alpha=1.0, v=1.0):
    t = np.asarray(t, float)
    return 2 * v * v / alpha ** 2 * (alpha * t - 1 + np.exp(-alpha * t))


def msd_inf_limit(alpha=1.0, v=1.0, gamma=1.0):
    return 2 * v * v / (gamma * (alpha + gamma))


def msd_diff(t, D, gamma):
    return 2 * D / gamma * (1 - np.exp(-gamma * np.asarray(t, float)))


# ----------------------------------------------------------------------------------------------- Laplace 域：自己解


def _c(s, alpha, v, g):
    return np.sqrt((s + g) * (s + alpha + g) + 0j) / v


def laplace_solve(s, alpha=1.0, v=1.0, gamma=1.0, a=0.0, b=None):
    """x > 0 的分段解（對稱，J(0+) = 1/2）。區段：[0,a) γ=0、[a,b) γ、[b,∞) γ=0；a=0 略去第一段；b=None 陷阱到無窮。

    每段 P = A e^{c x} + B e^{-c x}，J = -(v²/(s+α+γ)) P' = -g (A e^{cx} − B e^{-cx})，g = (s+γ)/c。
    """
    segs = []
    if a > 0:
        segs.append((0.0, a, 0.0))
    if b is None:
        segs.append((a, np.inf, gamma))
    else:
        segs.append((a, b, gamma))
        segs.append((b, np.inf, 0.0))
    n = len(segs)
    cs = [_c(s, alpha, v, g) for (_, _, g) in segs]
    gs = [(s + g) / c for (_, _, g), c in zip(segs, cs)]
    M = np.zeros((2 * n, 2 * n), complex)
    rhs = np.zeros(2 * n, complex)
    row = 0
    # J(0+) = 1/2：-g0 (A0 − B0) = 1/2
    M[row, 0] = -gs[0]
    M[row, 1] = gs[0]
    rhs[row] = 0.5
    row += 1
    for k in range(n - 1):
        xk = segs[k][1]
        c1, c2 = cs[k], cs[k + 1]
        # 為了數值穩定，第 k 段用 e^{c(x - x_left)}、e^{-c(x - x_left)} 的基底
        l1, l2 = segs[k][0], segs[k + 1][0]
        e1p, e1m = np.exp(c1 * (xk - l1)), np.exp(-c1 * (xk - l1))
        # 連續 P
        M[row, 2 * k], M[row, 2 * k + 1] = e1p, e1m
        M[row, 2 * k + 2], M[row, 2 * k + 3] = -1.0, -1.0
        row += 1
        # 連續 J
        M[row, 2 * k], M[row, 2 * k + 1] = -gs[k] * e1p, gs[k] * e1m
        M[row, 2 * k + 2], M[row, 2 * k + 3] = gs[k + 1], -gs[k + 1]
        row += 1
    # 最後一段只能衰減：A_last = 0
    M[row, 2 * n - 2] = 1.0
    sol = np.linalg.solve(M, rhs)
    out = {"segs": []}
    surv = 0.0
    phi = 0.0
    for k, ((l, r, g), c) in enumerate(zip(segs, cs)):
        A, B = sol[2 * k], sol[2 * k + 1]
        # 換回原文的基底 e^{c x}、e^{-c x}
        Ao, Bo = A * np.exp(-c * l), B * np.exp(c * l)
        out["segs"].append((l, r, c, Ao, Bo, g))
        if np.isinf(r):
            integ = B / c
        else:
            L = r - l
            integ = A * (np.exp(c * L) - 1) / c + B * (1 - np.exp(-c * L)) / c
        surv += 2 * integ
        phi += 2 * g * integ
    out["surv"] = surv
    out["phi"] = phi
    out["mass"] = s * surv + phi
    return out


def profile(x, sol):
    """laplace_solve 的解在 x（可為陣列，用 |x|）的 P~ 值。"""
    x = np.abs(np.asarray(x, float))
    out = np.zeros_like(x, dtype=complex)
    for (l, r, c, A, B, g) in sol["segs"]:
        m = (x >= l) & (x < r)
        out[m] = A * np.exp(c * x[m]) + B * np.exp(-c * x[m])
    return out


# ----------------------------------------------------------------------------------------------- 原文的封閉式


def _paper_basics(s, alpha, v, gamma):
    c = mp.sqrt((s + gamma) * (s + alpha + gamma)) / v
    c0 = mp.sqrt(s * (s + alpha)) / v
    q = (s + alpha + gamma) / (s + alpha)
    return c, c0, q


def coeff_semi_paper(s, alpha=1.0, v=1.0, gamma=1.0, a=1.0):
    """原文 (47)(48)：(A+^(I), A-^(I), A-^(II))。"""
    s = mp.mpf(s)
    c, c0, q = _paper_basics(s, alpha, v, gamma)
    den = c * mp.cosh(c0 * a) + c0 * q * mp.sinh(c0 * a)
    Ap = -c0 / (4 * s) * (c - c0 * q) / den * mp.exp(-c0 * a)
    Am = +c0 / (4 * s) * (c + c0 * q) / den * mp.exp(c0 * a)
    A2 = c0 ** 2 * q / (2 * s) / den * mp.exp(c * a)
    return Ap, Am, A2


def coeff_finite_paper(s, alpha=1.0, v=1.0, gamma=1.0, a=1.0, b=4.0):
    """原文 (65)–(69)：(A+^(I), A-^(I), A+^(II), A-^(II), A-^(III))。"""
    s = mp.mpf(s)
    c, c0, q = _paper_basics(s, alpha, v, gamma)
    r = (c + c0 * q) / (c - c0 * q) * mp.exp(2 * c * (b - a))
    kp, km = 1 + r, 1 - r
    den = c * km * mp.cosh(c0 * a) - c0 * q * kp * mp.sinh(c0 * a)
    Ap = -c0 / (4 * s) * (c * km + c0 * q * kp) / den * mp.exp(-c0 * a)
    Am = +c0 / (4 * s) * (c * km - c0 * q * kp) / den * mp.exp(c0 * a)
    A2p = -c0 ** 2 * q / (2 * s) / den * mp.exp(-c * a)
    A2m = c0 ** 2 * q / (2 * s) * (1 - kp) / den * mp.exp(c * a)
    A3 = -c0 ** 2 * c * q / (s * (c - c0 * q)) / den * mp.exp(c0 * b + c * (b - a))
    return Ap, Am, A2p, A2m, A3


def phi_semi(s, alpha=1.0, v=1.0, gamma=1.0, a=1.0):
    """原文 (52)；s 可為 mpmath 複數。"""
    c, c0, q = _paper_basics(s, alpha, v, gamma)
    return gamma / (s + gamma) * c / (c * mp.cosh(c0 * a) + c0 * q * mp.sinh(c0 * a))


def phi_finite(s, alpha=1.0, v=1.0, gamma=1.0, a=1.0, b=4.0):
    """原文 (72)；為避免 e^{2cL} 溢位，分子分母同除 e^{2cL}（代數相同）。"""
    c, c0, q = _paper_basics(s, alpha, v, gamma)
    L = b - a
    rho = (c + c0 * q) / (c - c0 * q)
    E = mp.exp(-2 * c * L)                    # k± = 1 ± rho/E，除以 1/E：k±·E = E ± rho
    kpE, kmE = E + rho, E - rho
    num = c * (1 - mp.exp(-c * L)) * ((1 - mp.exp(c * L)) * E - kpE)
    den = c * kmE * mp.cosh(c0 * a) - c0 * q * kpE * mp.sinh(c0 * a)
    return gamma / (s + gamma) * num / den


def phi_diff_semi(s, D=1.0, gamma=1.0, a=1.0):
    """(55)。"""
    r = mp.sqrt(s / D) * a
    return gamma / mp.sqrt(s + gamma) / (mp.sqrt(s + gamma) * mp.cosh(r) + mp.sqrt(s) * mp.sinh(r))


def phi_fp(s, alpha=1.0, v=1.0, a=1.0):
    """(57)：[-a, a] 兩端完全吸收的首達時間 LT。"""
    c0 = mp.sqrt(s * (s + alpha)) / v
    return 1 / (mp.cosh(c0 * a) + mp.sqrt(s / (s + alpha)) * mp.sinh(c0 * a))


def phi_fp_diff(s, D=1.0, a=1.0):
    return 1 / mp.cosh(a * mp.sqrt(s / D))


def tau_semi(alpha=1.0, v=1.0, gamma=1.0, a=1.0):
    """(53)。"""
    return 1 / gamma + alpha * a * a / (2 * v * v) + a / v * math.sqrt((alpha + gamma) / gamma)


def tau_wave(v=1.0, gamma=1.0, a=1.0):
    return 1 / gamma + a / v


def tau_diff(D=1.0, gamma=1.0, a=1.0):
    return 1 / gamma + a * a / (2 * D) + a / math.sqrt(gamma * D)


def tau_fp(alpha=1.0, v=1.0, a=1.0):
    return alpha * a * a / (2 * v * v) + a / v


def tau_fp_diff(D=1.0, a=1.0):
    return a * a / (2 * D)


def pb_st_semi(x, alpha=1.0, v=1.0, gamma=1.0, a=1.0):
    x = np.abs(np.asarray(x, float))
    L = lam(alpha, v, gamma)
    return np.where(x > a, np.exp(-(x - a) / L) / (2 * L), 0.0)


def pb_st_finite(x, alpha=1.0, v=1.0, gamma=1.0, a=1.0, b=4.0):
    x = np.abs(np.asarray(x, float))
    L = lam(alpha, v, gamma)
    m = (x > a) & (x < b)
    out = np.zeros_like(x)
    out[m] = np.cosh((b - x[m]) / L) / (2 * L * math.sinh((b - a) / L))
    return out


def small_s_AB(alpha=1.0, v=1.0, gamma=1.0, a=1.0, b=4.0):
    """原文 (74)(75)。"""
    L = lam(alpha, v, gamma)
    sh, ch = math.sinh((b - a) / L), math.cosh((b - a) / L)
    A = math.sqrt((alpha + gamma) / (alpha * gamma)) / sh
    B = 1 / gamma + alpha * a * a / (2 * v * v) + ch / sh * (
        a / v * math.sqrt((alpha + gamma) / gamma) - (alpha + gamma) / (alpha * gamma) / sh)
    return A, B


def phi_time(t, kind="semi", alpha=1.0, v=1.0, gamma=1.0, a=None, b=None, dps=30, method="dehoog"):
    """捕獲時間分佈 φ(t)，數值反 Laplace（mpmath de Hoog）。t 必須避開 a/v、b/v 的跳躍點附近。
    注意：Talbot 法在有限區跳躍點之後會偏（t = 3.5：Talbot 0.074、de Hoog 0.0901、蒙地卡羅 0.0905），所以預設 de Hoog。"""
    if a is None:
        a = lam(alpha, v, gamma)
    if b is None:
        b = 4 * lam(alpha, v, gamma)
    with mp.workdps(dps):
        if kind == "semi":
            F = lambda s: phi_semi(s, alpha, v, gamma, a)
        elif kind == "finite":
            F = lambda s: phi_finite(s, alpha, v, gamma, a, b)
        elif kind == "fp":
            F = lambda s: phi_fp(s, alpha, v, a)
        else:
            raise ValueError(kind)
        return float(mp.invertlaplace(F, t, method=method))


def survival_time(t, kind="finite", alpha=1.0, v=1.0, gamma=1.0, a=None, b=None, dps=30):
    """存活機率 S(t)（還沒被捕）：反 Laplace (1 − φ~(s))/s（de Hoog）。有限區時 ≈ A/√(πt)。"""
    if a is None:
        a = lam(alpha, v, gamma)
    if b is None:
        b = 4 * lam(alpha, v, gamma)
    with mp.workdps(dps):
        if kind == "finite":
            F = lambda s: (1 - phi_finite(s, alpha, v, gamma, a, b)) / s
        else:
            F = lambda s: (1 - phi_semi(s, alpha, v, gamma, a)) / s
        return float(mp.invertlaplace(F, t, method="dehoog"))


def mean_capped(tm, kind="finite", alpha=1.0, v=1.0, gamma=1.0, a=None, b=None, dps=30):
    """E[min(T, tm)] = ∫_0^tm 存活 dt：反 Laplace (1 − φ~(s))/s²。有限陷阱區時隨 √tm 長大（平均發散）。"""
    if a is None:
        a = lam(alpha, v, gamma)
    if b is None:
        b = 4 * lam(alpha, v, gamma)
    with mp.workdps(dps):
        if kind == "finite":
            F = lambda s: (1 - phi_finite(s, alpha, v, gamma, a, b)) / s ** 2
        else:
            F = lambda s: (1 - phi_semi(s, alpha, v, gamma, a)) / s ** 2
        return float(mp.invertlaplace(F, tm, method="talbot"))


def phi_curve(kind="finite", T=10.0, dt=0.002, alpha=1.0, v=1.0, gamma=1.0, a=None, b=None):
    """畫圖用的 φ(t)：精確輸運格點（跳躍乾淨，不像 Talbot 在跳躍後有波紋）。回傳 (t_mid, phi)。
    kind = 'inf' | 'semi' | 'finite'。和 phi_time 在跳躍點外差 < 3e-3（check 核對）。"""
    if a is None:
        a = lam(alpha, v, gamma)
    if b is None:
        b = 4 * lam(alpha, v, gamma)
    if kind == "inf":
        gf = lambda x: np.full_like(x, gamma)
    elif kind == "semi":
        gf = lambda x: np.where(np.abs(x) >= a, gamma, 0.0)
    else:
        gf = lambda x: np.where((np.abs(x) >= a) & (np.abs(x) < b), gamma, 0.0)
    lat = lattice_solve(alpha, v, gf, T=T, dt=dt)
    return lat["t_mid"], lat["phi"]


def trajectory_at(traj, t):
    """trajectory() 的結果在時間 t 的 (x, sigma, stuck)；stuck = 已被捕（t ≥ 最後一點且 trapped）。"""
    ts, xs, ss, trapped = traj
    if t >= ts[-1]:
        return float(xs[-1]), float(ss[-1]), bool(trapped)
    k = int(np.searchsorted(ts, t, side="right") - 1)
    f = (t - ts[k]) / max(ts[k + 1] - ts[k], 1e-300)
    return float(xs[k] + f * (xs[k + 1] - xs[k])), float(ss[k]), False


def swarm(n, tmax, alpha=1.0, v=1.0, gamma=1.0, a=0.0, b=None, seed=0):
    """n 條 trajectory（畫粒子群用；第 i 條用種子 seed+i，可重現）。"""
    return [trajectory(alpha, v, gamma, a, b, tmax, np.random.default_rng(seed + i)) for i in range(n)]


# ----------------------------------------------------------------------------------------------- 時間域第二法：精確輸運格點


def lattice_solve(alpha=1.0, v=1.0, gamma_fn=None, T=10.0, dt=0.005, X=None, snap_times=()):
    """dx = v dt 的格點：每步 P_R 右移一格、P_L 左移一格（精確輸運），再做 dt 內的翻滾混合與捕獲（精確指數）。

    gamma_fn(x) → 每格的 γ。回傳 dict：t、surv（還在動的總量）、phi（−dS/dt 的中心差分，與 t_mid 對齊）、
    msd（含卡住的）、x、PB（最後）、snaps（{t: (P, PB)}，密度＝質量/dx）。
    """
    dx = v * dt
    if X is None:
        X = v * T + 5 * dx
    nx = int(round(X / dx))
    x = np.arange(-nx, nx + 1) * dx
    g = np.zeros_like(x) if gamma_fn is None else np.asarray(gamma_fn(x), float)
    keep = np.exp(-g * dt)
    mix_same, mix_flip = (1 + math.exp(-alpha * dt)) / 2, (1 - math.exp(-alpha * dt)) / 2
    R = np.zeros_like(x)
    Lp = np.zeros_like(x)
    B = np.zeros_like(x)
    R[nx] = Lp[nx] = 0.5
    nT = int(round(T / dt))
    surv = np.empty(nT + 1)
    msd = np.empty(nT + 1)
    surv[0], msd[0] = 1.0, 0.0
    snaps = {}
    want = {int(round(ts / dt)): ts for ts in snap_times}
    x2 = x * x
    for k in range(1, nT + 1):
        R[1:] = R[:-1].copy()
        R[0] = 0.0
        Lp[:-1] = Lp[1:].copy()
        Lp[-1] = 0.0
        R, Lp = mix_same * R + mix_flip * Lp, mix_flip * R + mix_same * Lp
        B += (1 - keep) * (R + Lp)
        R *= keep
        Lp *= keep
        S = R.sum() + Lp.sum()
        surv[k] = S
        msd[k] = (x2 * (R + Lp + B)).sum()
        if k in want:
            snaps[want[k]] = ((R + Lp) / dx, B / dx)
    t = np.arange(nT + 1) * dt
    phi = -(surv[1:] - surv[:-1]) / dt
    return {"t": t, "surv": surv, "t_mid": t[:-1] + dt / 2, "phi": phi, "msd": msd, "x": x, "PB": B / dx,
            "P": (R + Lp) / dx, "snaps": snaps, "dx": dx}


# ----------------------------------------------------------------------------------------------- 時間域第二法：事件驅動蒙地卡羅


def _gamma_at(x, sig, gamma, a, b):
    """x 在邊界上時看行進方向決定所在區域。"""
    y = np.abs(x + sig * 1e-12)
    inside = y >= a
    if b is not None:
        inside &= y < b
    return np.where(inside, gamma, 0.0)


def simulate(n, alpha=1.0, v=1.0, gamma=1.0, a=0.0, b=None, tmax=50.0, rng=None):
    """n 個粒子同時跑，回傳 (捕獲時間, 捕獲位置)；到 tmax 還沒被捕的時間記 inf、位置記當時位置。"""
    rng = np.random.default_rng(rng)
    x = np.zeros(n)
    t = np.zeros(n)
    sig = rng.choice([-1.0, 1.0], n)
    tt = np.full(n, np.inf)
    xt = np.zeros(n)
    act = np.ones(n, bool)
    bounds = [a, -a] + ([b, -b] if b is not None else [])
    bounds = np.array(sorted(set([bb for bb in bounds if bb != 0] + ([0.0] if False else []))))
    while act.any():
        idx = np.flatnonzero(act)
        xi, si, ti = x[idx], sig[idx], t[idx]
        g = _gamma_at(xi, si, gamma, a, b)
        tf = rng.exponential(2.0 / alpha, idx.size) if alpha > 0 else np.full(idx.size, np.inf)
        tg = np.where(g > 0, rng.exponential(1.0, idx.size) / np.where(g > 0, g, 1.0), np.inf)
        tb = np.full(idx.size, np.inf)
        for bb in bounds:
            d = (bb - xi) * si
            ok = d > 1e-12
            tb = np.where(ok, np.minimum(tb, d / v), tb)
        tl = tmax - ti
        dtm = np.minimum(np.minimum(tf, tg), np.minimum(tb, tl))
        xi = xi + si * v * dtm
        ti = ti + dtm
        trapped = (tg <= dtm) & (tg < np.inf) & (tg <= tl)
        flip = (tf == dtm) & ~trapped
        si = np.where(flip, -si, si)
        done = trapped | (ti >= tmax - 1e-15)
        x[idx], sig[idx], t[idx] = xi, si, ti
        tt[idx[trapped]] = ti[trapped]
        xt[idx[done]] = xi[done]
        act[idx[done]] = False
    return tt, xt


def trajectory(alpha=1.0, v=1.0, gamma=1.0, a=0.0, b=None, tmax=20.0, rng=None):
    """單一粒子：回傳 (ts, xs, sigs, trapped) —— 段端點（每次翻滾、碰邊界都記一點）。"""
    rng = np.random.default_rng(rng)
    x, t = 0.0, 0.0
    s = float(rng.choice([-1.0, 1.0]))
    ts, xs, ss = [0.0], [0.0], [s]
    bounds = sorted(set([bb for bb in ([a, -a] + ([b, -b] if b is not None else [])) if bb != 0]))
    while True:
        g = float(_gamma_at(np.array([x]), np.array([s]), gamma, a, b)[0])
        tf = rng.exponential(2.0 / alpha)
        tg = rng.exponential(1.0 / g) if g > 0 else np.inf
        tb = np.inf
        for bb in bounds:
            d = (bb - x) * s
            if d > 1e-12:
                tb = min(tb, d / v)
        dtm = min(tf, tg, tb, tmax - t)
        x += s * v * dtm
        t += dtm
        if dtm == tg:
            ts.append(t); xs.append(x); ss.append(s)
            return np.array(ts), np.array(xs), np.array(ss), True
        if t >= tmax - 1e-12:
            ts.append(t); xs.append(x); ss.append(s)
            return np.array(ts), np.array(xs), np.array(ss), False
        if dtm == tf:
            s = -s
        ts.append(t); xs.append(x); ss.append(s)


# ----------------------------------------------------------------------------------------------- 分數階次擴散


def msd_frac_laplace(s, alpha=1.0, v=1.0, gamma=1.0, D=1.0, nu=0.2):
    """(87)。"""
    return msd_inf_laplace(s, alpha, v, gamma) + 2 * gamma * D / (s ** (nu + 1) * (s + gamma))


def msd_frac_B(t, gamma=1.0, D=1.0, nu=0.2):
    """(90) 第二式：2γD t^{1+ν}/Γ(2+ν) · 1F1(1; ν+2; −γt)。"""
    t = np.asarray(t, float)
    return 2 * gamma * D / special.gamma(2 + nu) * t ** (1 + nu) * special.hyp1f1(1.0, nu + 2, -gamma * t)


def msd_frac_B_first(t, gamma=1.0, D=1.0, nu=0.2):
    """(90) 第一式：2γD t^{1+ν} e^{-γt}/Γ(2+ν) · 1F1(ν+1; ν+2; γt)（Kummer 轉換的另一邊）。"""
    t = np.asarray(t, float)
    return 2 * gamma * D / special.gamma(2 + nu) * t ** (1 + nu) * np.exp(-gamma * t) * special.hyp1f1(nu + 1, nu + 2, gamma * t)


def msd_frac_B_quad(t, gamma=1.0, D=1.0, nu=0.2):
    """(95)：2γD t^ν/Γ(ν+1) ∫_0^t e^{-γτ}(1−τ/t)^ν dτ（第二法）。"""
    return 2 * gamma * D / special.gamma(nu + 1) * t ** nu * integrate.quad(
        lambda u: math.exp(-gamma * u) * (1 - u / t) ** nu, 0, t, limit=200)[0]


def msd_frac(t, alpha=1.0, v=1.0, gamma=1.0, D=1.0, nu=0.2):
    return msd_inf(t, alpha, v, gamma) + msd_frac_B(t, gamma, D, nu)


def msd_frac_long(t, alpha=1.0, v=1.0, gamma=1.0, D=1.0, nu=0.2):
    """(94) 的前兩項。"""
    return 2 * D / special.gamma(nu + 1) * np.asarray(t, float) ** nu + msd_inf_limit(alpha, v, gamma)


def msd_frac_short(t, gamma=1.0, D=1.0, nu=0.2, v=1.0):
    """(97) 的兩項。"""
    t = np.asarray(t, float)
    return 2 * gamma * D / special.gamma(nu + 2) * t ** (nu + 1) + v * v * t * t


def stable_S(nu, size, rng=None):
    """單邊 ν-穩定變數，E[e^{-kS}] = e^{-k^ν}（Kanter 表示）。"""
    rng = np.random.default_rng(rng)
    U = rng.uniform(0, math.pi, size)
    W = rng.exponential(1.0, size)
    return (np.sin(nu * U) / np.sin(U) ** (1 / nu)) * (np.sin((1 - nu) * U) / W) ** ((1 - nu) / nu)


def simulate_frac_msd(ts, n=200000, alpha=1.0, v=1.0, gamma=1.0, D=1.0, nu=0.2, rng=None):
    """蒙地卡羅 MSD：跑-轉到被捕（無限陷阱區，捕獲時間 Exp(γ)），之後從被捕時刻起做次擴散：
    位移 = sqrt(2D·E(u)) N(0,1)，E(u) = (u/S)^ν（逆穩定從屬子）。回傳各 ts 的 MSD 與標準誤。"""
    rng = np.random.default_rng(rng)
    ts = np.asarray(ts, float)
    T = rng.exponential(1 / gamma, n)
    out, err = [], []
    S = stable_S(nu, n, rng)
    Z = rng.standard_normal(n)
    # 被捕前的跑-轉位移：用無限陷阱區 MSD 的條件結構太繁，直接模擬每個粒子到 min(t, T) 的位置
    for t in ts:
        tau = np.minimum(t, T)
        xa = _rt_position(tau, alpha, v, rng)
        u = np.clip(t - T, 0, None)
        xb = np.sqrt(2 * D * (u / S) ** nu) * Z
        r2 = (xa + xb) ** 2
        out.append(r2.mean())
        err.append(r2.std() / math.sqrt(n))
    return np.array(out), np.array(err)


def _rt_position(tau, alpha, v, rng):
    """自由跑-轉粒子在時間 tau（陣列）的位置（掉頭率 α/2）。"""
    tau = np.asarray(tau, float)
    n = tau.size
    x = np.zeros(n)
    t = np.zeros(n)
    s = rng.choice([-1.0, 1.0], n)
    act = tau > 0
    while act.any():
        idx = np.flatnonzero(act)
        d = rng.exponential(2.0 / alpha, idx.size)
        step = np.minimum(d, tau[idx] - t[idx])
        x[idx] += s[idx] * v * step
        t[idx] += step
        s[idx] = -s[idx]
        act[idx] = t[idx] < tau[idx] - 1e-15
    return x


# ----------------------------------------------------------------------------------------------- 筆誤與摘要

ERRATA = [
    ("(93)", r"\frac{2v^2}{\gamma(\gamma+s)}\frac1s", r"\frac{2v^2}{\gamma(\gamma+\alpha)}\frac1s",
     "小 s 展開的常數項：分母應是 γ+α（(94) 用的就是 γ+α）"),
]


def summary():
    """場景與講義用到的數字（預設參數 α=v=γ=1，a=λ，b=4λ）。"""
    al, v, g = 1.0, 1.0, 1.0
    L = lam(al, v, g)
    a, b = L, 4 * L
    A, B = small_s_AB(al, v, g, a, b)
    return {
        "lam": L, "a": a, "b": b,
        "tau_inf": tau_inf(g),
        "tau_semi": tau_semi(al, v, g, a),
        "tau_semi_terms": (1 / g, al * a * a / (2 * v * v), a / v * math.sqrt((al + g) / g)),
        "tau_wave": tau_wave(v, g, a),
        "tau_fp": tau_fp(al, v, a),
        "msd_inf_limit": msd_inf_limit(al, v, g),
        "pb_peak_inf": 1 / (2 * L),
        "A": A, "B": B,
        "tail_coef": A / (2 * math.sqrt(math.pi)),
        "jump_ta": g * math.exp(-al / 2 * a / v),       # φ(t_a+)：沒翻滾的兩根 delta 一起到 ±a（各 1/2）
        "jump_tb": g * math.exp(-al / 2 * b / v - g * (b - a) / v),   # 有限區 φ 在 t_b 的落差（一路沒翻滾、沒被捕的穿出去）
    }


# ----------------------------------------------------------------------------------------------- 自我測試


def _num_tau_from_phi(F, h=1e-4):
    """τ = −φ~'(0)：用 s = h, 2h 的外推（φ~ 在 0 解析時）。"""
    f1, f2 = float(F(h)), float(F(2 * h))
    d1 = (1 - f1) / h
    d2 = (1 - f2) / (2 * h)
    return 2 * d1 - d2


def check(verbose=False, mc=True):
    rng = np.random.default_rng(20261108)
    al, v, g = 1.0, 1.0, 1.0
    L = lam(al, v, g)
    a, b = L, 4 * L
    assert abs(L - 1 / math.sqrt(2)) < 1e-15

    # --- (17)：連續部分＋兩根 delta 的總量 = e^{-γt}（存活 (26)）
    for t in (0.5, 2.0, 5.0):
        cont = integrate.quad(lambda y: p_active(np.array([y]), t, al, v, g)[0], -v * t, v * t, limit=200)[0]
        tot = cont + 2 * ballistic_weight(t, al, g)
        assert abs(tot - math.exp(-g * t)) < 2e-6, (t, tot)

    # --- (19) 對 (18)
    for t in (1.0, 3.0):
        xs = np.array([0.0, 0.3, -0.8, 0.95 * t])
        p1, p2 = p_blocked(xs, t, al, v, g), p_blocked_quad(xs, t, al, v, g)
        assert np.allclose(p1, p2, rtol=1e-6, atol=1e-9), (p1, p2)

    # --- (20)：長時間 P_B → 穩態；用 (19) 在 t = 30
    xs = np.array([0.0, 0.5, 1.5])
    assert np.allclose(p_blocked(xs, 30.0, al, v, g), pb_st_inf(xs, al, v, g), rtol=1e-6)

    # --- Laplace 一般解：質量守恆、無限區 (15)(25)、和原文 (47)(48)(65)-(68) 比較
    for s in (0.05, 0.7, 3.0):
        so = laplace_solve(s, al, v, g, a=0.0)
        assert abs(so["mass"] - 1) < 1e-12
        x0 = np.array([0.0, 0.4, 2.0])
        P15 = 1 / (2 * v) * math.sqrt((s + al + g) / (s + g)) * np.exp(-_c(s, al, v, g).real * x0)
        assert np.allclose(profile(x0, so).real, P15, rtol=1e-12)
        assert abs(so["surv"] - 1 / (s + g)) < 1e-12
        ss = laplace_solve(s, al, v, g, a=a)
        assert abs(ss["mass"] - 1) < 1e-12
        Ap, Am, A2 = coeff_semi_paper(s, al, v, g, a)
        (_, _, c0, mA, mB, _), (_, _, c, nA, nB, _) = ss["segs"]
        assert abs(complex(Ap) - mA) < 1e-12 and abs(complex(Am) - mB) < 1e-12 and abs(complex(A2) - nB) < 1e-10, (Ap, mA, Am, mB, A2, nB)
        assert abs(float(phi_semi(mp.mpf(s), al, v, g, a)) - ss["phi"].real) < 1e-12
        sf = laplace_solve(s, al, v, g, a=a, b=b)
        assert abs(sf["mass"] - 1) < 1e-12
        co = coeff_finite_paper(s, al, v, g, a, b)
        mine = [sf["segs"][0][3], sf["segs"][0][4], sf["segs"][1][3], sf["segs"][1][4], sf["segs"][2][4]]
        for p, m in zip(co, mine):
            assert abs(complex(p) - m) < 1e-9 * max(1, abs(m)), (p, m)
        assert abs(float(phi_finite(mp.mpf(s), al, v, g, a, b)) - sf["phi"].real) < 1e-12

    # --- 穩態 (50)(70)：lim s→0 γ P~ ；用很小的 s
    s = 1e-9
    xs = np.array([1.0, 1.5, 2.5])
    assert np.allclose(g * profile(xs, laplace_solve(s, al, v, g, a=a)).real, pb_st_semi(xs, al, v, g, a), rtol=1e-4)
    assert np.allclose(g * profile(xs, laplace_solve(s, al, v, g, a=a, b=b)).real, pb_st_finite(xs, al, v, g, a, b), rtol=1e-4)
    # 歸一：兩側合起來 1
    for f, hi in ((lambda x: pb_st_semi(x, al, v, g, a), np.inf), (lambda x: pb_st_finite(x, al, v, g, a, b), b)):
        tot = 2 * integrate.quad(lambda y: float(f(np.array([y]))[0]), a, hi, limit=200)[0]
        assert abs(tot - 1) < 1e-8, tot

    # --- (53) 與極限 (54)(56)(58)(60)
    for (aa, gg, alp) in ((a, 1.0, 1.0), (0.3, 2.0, 0.5), (2.0, 0.4, 3.0)):
        tn = _num_tau_from_phi(lambda s: phi_semi(mp.mpf(s), alp, v, gg, aa), h=1e-5)
        assert abs(tn - tau_semi(alp, v, gg, aa)) < 1e-4, (tn, tau_semi(alp, v, gg, aa))
    assert abs(tau_semi(1e-12, v, g, a) - tau_wave(v, g, a)) < 1e-9
    big = 1e8
    assert abs(tau_semi(big, math.sqrt(big * 1.0), g, 1.3) - tau_diff(1.0, g, 1.3)) < 1e-6
    assert abs(tau_semi(al, v, 1e10, a) - tau_fp(al, v, a)) < 1e-4
    tn = _num_tau_from_phi(lambda s: phi_fp(mp.mpf(s), al, v, 1.3), h=1e-5)
    assert abs(tn - tau_fp(al, v, 1.3)) < 1e-4
    tn = _num_tau_from_phi(lambda s: phi_fp_diff(mp.mpf(s), 1.0, 1.3), h=1e-5)
    assert abs(tn - tau_fp_diff(1.0, 1.3)) < 1e-4
    # (55) 是 (52) 的擴散極限；(57) 是 γ→∞
    for s in (0.1, 1.0):
        al_big = 1e8
        assert abs(float(phi_semi(mp.mpf(s), al_big, math.sqrt(al_big), g, 1.0)) - float(phi_diff_semi(mp.mpf(s), 1.0, g, 1.0))) < 1e-6
        assert abs(float(phi_semi(mp.mpf(s), al, v, 1e12, 1.0)) - float(phi_fp(mp.mpf(s), al, v, 1.0))) < 1e-9

    # --- (73)-(75)：φ~(s) ≈ 1 − A√s − B s
    A, B = small_s_AB(al, v, g, a, b)
    with mp.workdps(40):
        F = lambda s: 1 - phi_finite(mp.mpf(s), al, v, g, a, b)
        hs = [mp.mpf(10) ** (-k) for k in (10, 11, 12)]
        As = [F(h) / mp.sqrt(h) for h in hs]
        Bn = (F(hs[0]) - A * mp.sqrt(hs[0])) / hs[0]
    assert abs(float(As[-1]) - A) < 1e-4, (As, A)
    assert abs(float(Bn) - B) < 1e-3, (Bn, B)

    # --- 時間域第二法：格點解
    T = 12.0
    lat = lattice_solve(al, v, lambda x: np.where(np.abs(x) >= a, g, 0.0), T=T, dt=0.002)
    # 存活的拉氏變換對得上 (52)：∫ e^{-st} φ(t) dt（截到 T，s=1 的尾巴 e^{-12} 可忽略）
    s = 1.0
    lt = np.sum(np.exp(-s * lat["t_mid"]) * lat["phi"]) * 0.002
    assert abs(lt - float(phi_semi(mp.mpf(s), al, v, g, a))) < 3e-3, lt
    # φ(t) 對 Talbot
    for tq in (2.0, 4.0, 8.0):
        k = int(round(tq / 0.002))
        assert abs(lat["phi"][k] - phi_time(tq, "semi")) < 3e-3, (tq, lat["phi"][k], phi_time(tq, "semi"))
    # 無限陷阱區 MSD (32)
    lat0 = lattice_solve(al, v, lambda x: np.full_like(x, g), T=6.0, dt=0.002)
    for tq in (0.5, 2.0, 6.0):
        k = int(round(tq / 0.002))
        assert abs(lat0["msd"][k] - msd_inf(tq, al, v, g)) < 3e-3, (tq, lat0["msd"][k], msd_inf(tq, al, v, g))

    tm_, ph_ = phi_curve("finite", T=6.0)
    for tq in (1.5, 2.5, 3.5, 5.0):
        k = int(np.searchsorted(tm_, tq))
        assert abs(ph_[k] - phi_time(tq, "finite")) < 3e-3, (tq, ph_[k], phi_time(tq, "finite"))
    tm_, ph_ = phi_curve("inf", T=3.0)
    assert np.max(np.abs(ph_ - g * np.exp(-g * tm_))) < 2e-3

    # --- (76) 尾巴：t^{-3/2} 係數 A/(2√π)
    for tq in (200.0, 800.0):
        ph = phi_time(tq, "finite")
        assert abs(ph * tq ** 1.5 / (A / (2 * math.sqrt(math.pi))) - 1) < 0.08, (tq, ph * tq ** 1.5)

    # --- 分數階 (87)-(90)(95)
    nu, D = 0.2, 1.0
    for t in (0.01, 1.0, 50.0):
        r1 = msd_frac_B(t, g, D, nu)
        assert abs(r1 - msd_frac_B_first(t, g, D, nu)) < 1e-10 * max(1, r1)
        assert abs(r1 - msd_frac_B_quad(t, g, D, nu)) < 1e-8 * max(1, r1)
    # 反 Laplace (87) 第二項
    with mp.workdps(30):
        for t in (0.5, 5.0):
            inv = float(mp.invertlaplace(lambda s: 2 * g * D / (s ** (nu + 1) * (s + g)), t, method="talbot"))
            assert abs(inv - msd_frac_B(t, g, D, nu)) < 1e-8, (inv, msd_frac_B(t, g, D, nu))
    # 漸近 (94)(97)
    assert abs(msd_frac(1e8, al, v, g, D, nu) / msd_frac_long(1e8, al, v, g, D, nu) - 1) < 1e-6
    assert abs(msd_frac_B(1e-6, g, D, nu) / (2 * g * D / special.gamma(nu + 2) * 1e-6 ** (nu + 1)) - 1) < 1e-5

    assert abs(survival_time(4e4) / (A / math.sqrt(math.pi * 4e4)) - 1) < 0.02
    lat2 = lattice_solve(al, v, lambda x: np.where((np.abs(x) >= a) & (np.abs(x) < b), g, 0.0), T=8.0, dt=0.002)
    assert abs(lat2["surv"][-1] - survival_time(8.0)) < 2e-3

    # --- trajectory_at：段中點＝兩端平均；最後卡住
    tr = trajectory(al, v, g, a, None, 30.0, np.random.default_rng(3))
    ts_, xs_ = tr[0], tr[1]
    xm, _, st = trajectory_at(tr, 0.5 * (ts_[0] + ts_[1]))
    assert abs(xm - 0.5 * (xs_[0] + xs_[1])) < 1e-12 and not st
    assert trajectory_at(tr, 1e9)[2] == tr[3]
    # 有限區的截斷平均：E[min(T, tm)] ≈ 2A√(tm/π)＋常數
    m1, m2 = mean_capped(1e4), mean_capped(4e4)
    assert abs((m2 - m1) / (2 * small_s_AB(al, v, g, a, b)[0] / math.sqrt(math.pi) * (200 - 100)) - 1) < 0.01

    # --- 筆誤 (93)：小 s 時常數項應為 2v²/(γ(γ+α)s)
    s = 1e-7
    exact = float(msd_inf_laplace(s, al, v, 0.5))
    right = 2 * v * v / (0.5 * (0.5 + al) * s)
    wrong = 2 * v * v / (0.5 * (0.5 + s) * s)
    assert abs(exact / right - 1) < 1e-5 and abs(exact / wrong - 1) > 0.5

    if mc:
        # --- 蒙地卡羅：τ、穩態分佈、存活
        tt, xt = simulate(200000, al, v, g, a=0.0, tmax=60, rng=rng)
        assert abs(tt.mean() - 1.0) < 0.01
        assert abs(np.mean(np.abs(xt)) - L) < 0.01             # 雙指數的 E|x| = λ
        tt, xt = simulate(200000, al, v, g, a=a, tmax=200, rng=rng)
        assert np.isfinite(tt).mean() > 0.9999
        tm = tt[np.isfinite(tt)].mean()
        assert abs(tm - tau_semi(al, v, g, a)) < 0.03, tm
        assert abs(np.mean(np.abs(xt) - a) - L) < 0.01
        tt, xt = simulate(100000, al, v, g, a=a, b=b, tmax=200, rng=rng)
        fin = np.isfinite(tt)
        # 被捕位置的分佈對 (70)：E[|x|−a]
        xx = np.linspace(a, b, 20001)
        m_th = 2 * integrate.simpson((xx - a) * pb_st_finite(xx, al, v, g, a, b), x=xx)
        assert abs(np.mean(np.abs(xt[fin]) - a) - m_th) < 0.02, (np.mean(np.abs(xt[fin]) - a), m_th)
        # 存活 S(200) ≈ A/√(π t)（加上 1/t 修正的量級）
        s200 = 1 - fin.mean()
        assert abs(s200 - survival_time(200.0)) < 0.0012, (s200, survival_time(200.0))   # 3σ ≈ 0.0007（n = 1e5）
        # 分數階 MSD
        m, e = simulate_frac_msd([0.5, 5.0], 100000, al, v, g, D, nu, rng)
        for t, mm, ee in zip([0.5, 5.0], m, e):
            assert abs(mm - msd_frac(t, al, v, g, D, nu)) < 4 * ee + 1e-3, (t, mm, ee, msd_frac(t, al, v, g, D, nu))
        tt, _ = simulate(200000, al, v, g, a=a, b=b, tmax=1000.0, rng=rng)
        for tm in (10.0, 1000.0):
            mc_m = np.minimum(tt, tm).mean()
            assert abs(mc_m - mean_capped(tm)) < 0.03 * mean_capped(tm), (tm, mc_m, mean_capped(tm))
        Ssmp = stable_S(0.2, 400000, rng)
        assert abs(np.mean(Ssmp ** -0.2) - 1 / special.gamma(1.2)) < 0.01
    # --- SageMath 對照（codes/sage_check/rt_trap_sage.py → rt_trap_sage.json）
    sj = _sage_json()
    if sj is not None:
        bad = [k for k, val in sj.items() if k.endswith("_ok") and val is not True]
        assert not bad, bad
        assert sj["tau_semi_default"] == "9/4" and abs(tau_semi(al, v, g, a) - 2.25) < 1e-14
        A, B = small_s_AB(al, v, g, a, b)
        assert abs(sj["A_sage"] - A) < 1e-14 and abs(sj["B_sage"] - B) < 1e-13
        assert abs(sj["PB_18"] - p_blocked_quad(np.array([0.6]), 2.0, al, v, g)[0]) < 1e-9
        assert abs(sj["PB_19"] - p_blocked(np.array([0.6]), 2.0, al, v, g)[0]) < 1e-9
        for T, (r90, _, _) in sj["90_vals"].items():
            num, den = (T.split("/") + ["1"])[:2]
            assert abs(r90 - msd_frac_B(float(num) / float(den), g, 1.0, 0.2)) < 1e-11 * max(1, r90)
    if verbose:
        print(summary())
    return sj is not None


def _sage_json():
    import json
    import pathlib
    here = pathlib.Path(__file__).resolve().parent
    for sj in (here.parent / "sage_check" / "rt_trap_sage.json",      # walk017：codes/sage_check/
               here / "data" / "rt_trap_sage.json"):                  # combkit：combkit/data/
        if sj.exists():
            return json.loads(sj.read_text(encoding="utf-8"))
    return None


if __name__ == "__main__":
    import sys
    import time
    t0 = time.time()
    sage = check(verbose=True, mc="--no-mc" not in sys.argv)
    print(f"rt_trap：陷阱環境中的跑-轉運動（Angelani 2023）{'、SageMath 對照（rt_trap_sage.json）' if sage else '（Sage 未對照：找不到 rt_trap_sage.json）'}"
          f"全部驗證通過（{time.time() - t0:.1f} s）")
