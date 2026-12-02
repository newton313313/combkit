# 由 combkit/tools/sync_from_etudiant_art.py 從 art/delayart 的 codes/delay_forms.py 複製；請改那份再同步。
r"""
delay_forms.py —— delayart（記憶的方程；etudiant／dde_delay 的 16 張 4K 桌布）的數學。

（相對路徑以 manim\projects\art\delayart\codes\ 為基準。）
來源：etudiant 主題 dde_delay（R. Ouifki 2021 的 DDE 投影片、研究生的 18 支 GIF、導讀 notes\guide\dde_導讀.tex）。
時滯方程的核心一律用 combkit.dde_core（記作 DC；2026-11-15 修正後的四階 dde_rk4，用預設、不呼叫 legacy_interpolation）。
本檔只寫桌布要用的新計算，以及第二種獨立算法 steps_ivp。

    DC                              combkit.dde_core
    steps_ivp(f, lag, T, phi, x0)   第二種積分器：每一小段用 solve_ivp（DOP853），x(t − lag) 取前面各段的 dense output
                                    （常數時滯時就是步進法；lag 可以隨 t、x 變，只要 ≥ chunk）
    cached(name, build)             重的計算存成 data\<name>.npz
    ---- 01、02 記憶
    NONUNIQ、nonunique_exact(t, s)、nonunique_family()   x' = −(π/2)x(t − 1)，歷史 (1 − s)sin θ + s cos θ，θ = π(t + ½)/2
    WINDOW、window_solution()       Hutchinson r = 1、τ = 1.8、歷史 0.6 + 0.35 sin(2πs/τ) + 0.15 s（研究生 GIF 02）
    ---- 03、04 步進法與光滑化
    step_piece(t, n, r, tau)        P_n(t) = Σ_{k≤n} r^k (t − (k−1)τ)^k / k!（[(n−1)τ, nτ] 上的解）
    steps_fraction(t, r)            同一個解用分數算（τ = 1）
    step_derivative(t, j, r, tau)   N^{(j)}(t)；在 (j − 1)τ 跳 r^j
    neutral_jumps(a, K)             x' + a x'(t − 1) = −x(t − 1)、歷史 1：DC.neutral_solve 量到的 x' 跳躍；公式 (−a)^k J₀，J₀ = −1
    ---- 05、06 時滯的種類、水槽鏈
    four_kinds()                    x' = −x(t − τ) 的四種時滯（研究生 GIF 13）：常數 1.2、1.2 + 0.6 sin(2πt/6)、1.2 + 0.8x(t)、Erlang(4) 平均 1.2
    distributed_quadrature(n, mean, T, h)   (d) 的第二種算法：對卷積積分直接用梯形法
    erlang_pdf(s, n, tau)           平均 τ 的 Erlang(n) 核 a^n s^{n−1} e^{−as}/(n−1)!，a = n/τ
    SEI、delayed_si()、sei_chain(n)  研究生 GIF 09：時滯 SI（潛伏期恰好 τ）與 SEⁿI（潛伏期 Erlang(n)）
    ---- 07、08 特徵根
    branch_index(x, y)              w = x + iy 落在 Lambert W 的第幾個分支（解析式：分界是 x = −y cot y，y ∈ (2kπ, (2k+1)π)）
    root_loci(ks, taus)             r = −1：λ_k(τ) = W_k(−τ)/τ
    crossing(k)                     τ_k = π/2 + 2kπ、λ = i、d Re λ/dτ = 1/(τ_k² + 1)
    ---- 09、10 Hutchinson
    HUTCH_RT、hutch_cycles()        rτ = 1.6 … 2.7（r = K = 1、歷史 0.5、T = 400）的最後 100 個時間單位
    ---- 11–13 流行病模型
    sir_placements()                講義 p.25–28 的式 (12)(13)(14)（研究生 GIF 16 的參數）
    SIRS、sirs_run(tau)、sirs_field()、sirs_re()    暫時免疫 SIRS（R0 = 5、γ = 1），I(t; τ) 的場與最右根實部
    SURV、survival_run(tau)、survival_equilibrium(tau)、survival_runs()   帶存活因子 e^{−dτ} 的時滯 SI（Λ = d = 0.1、β = 0.5）
    ---- 14–16 一般理論
    eps_delta()                     穩定性的 ε–δ（研究生 GIF 17：14 段隨機歷史，rτ = 1 與 1.8）
    NEUTRAL、neutral_roots(a, b, c, tau, K)   中立型 λ + aλe^{−λτ} + b + ce^{−λτ} = 0 的根（Newton，從 Re λ = ln|a|/τ 的漸近位置出發）
    fk_tau0(a, b, c)                Freedman–Kuang 的 τ₀（向量化；c² ≤ b² 或 b + c ≤ 0 時 nan）
    SAGE_JSON、check()              核對（含讀 sage_check\delay_forms_sage.json 與主題 dde_delay 的 dde_sage.json）
"""
import importlib.util
import math
import sys
import time
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import lambertw

sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
import combkit.dde_core as DC  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE / "cache"
SAGE_JSON = HERE / "sage_check" / "delay_forms_sage.json"
TOPIC = next((p for p in Path(__file__).resolve().parents if (p / "etudiant" / "topics").is_dir()), Path(".")) / "etudiant" / "topics" / "dde_delay" / "codes"
PI = math.pi


# ============================================================ 通用
def cached(name, build):
    """data/<name>.npz 存在就讀，否則 build() → dict of arrays，存檔後回傳。"""
    DATA.mkdir(exist_ok=True)
    p = DATA / f"{name}.npz"
    if p.exists():
        with np.load(p) as z:
            return {k: z[k] for k in z.files}
    out = {k: np.asarray(v) for k, v in build().items()}
    np.savez_compressed(p, **out)
    return out


def steps_ivp(f, lag, T, phi, x0=None, chunk=None, rtol=1e-11, atol=1e-13):
    """x'(t) = f(t, x, x(t − lag(t, x)))，t ∈ [0, T]；lag 是數或函數（≥ chunk）。回傳 ev(t) → (len(t), dim)。
    一段一段用 solve_ivp（DOP853）積分；過去的值取已完成各段的 dense output，t < 0 用 phi（歷史在 0 的左極限）。"""
    lagf = (lambda t, x: lag) if np.isscalar(lag) else lag
    chunk = float(lag) if chunk is None else chunk
    x = np.atleast_1d(np.asarray(phi(0.0) if x0 is None else x0, float))
    dim = x.size
    segs, starts = [], []

    def past(s):
        if s < 0 or not segs:
            return np.atleast_1d(phi(min(s, 0.0)))
        j = min(int(np.searchsorted(starts, s, side="right")) - 1, len(segs) - 1)
        return segs[j].sol(s)

    n = int(math.ceil(T / chunk - 1e-12))
    for k in range(n):
        a, b = k * chunk, min((k + 1) * chunk, T)
        sol = solve_ivp(lambda t, y: np.atleast_1d(f(t, y, past(t - lagf(t, y)))), (a, b), x,
                        method="DOP853", rtol=rtol, atol=atol, dense_output=True)
        segs.append(sol)
        starts.append(a)
        x = sol.y[:, -1]

    def ev(t):
        t = np.atleast_1d(np.asarray(t, float))
        out = np.empty((t.size, dim))
        neg = t < 0
        for i in np.flatnonzero(neg):
            out[i] = phi(t[i])
        idx = np.clip(np.searchsorted(starts, t, side="right") - 1, 0, len(segs) - 1)
        for j in np.unique(idx[~neg]):
            m = (~neg) & (idx == j)
            out[m] = segs[j].sol(t[m]).T
        return out
    return ev


# ============================================================ 01 一整族解通過同一點
NONUNIQ = {"c": PI / 2, "tau": 1.0, "T": 8.0, "S": tuple(np.round(np.linspace(-1.5, 2.5, 33), 6))}


def nonunique_exact(t, s):
    th = PI / 2 * (np.asarray(t, float) + 0.5)
    return (1 - s) * np.sin(th) + s * np.cos(th)


@lru_cache(maxsize=None)
def nonunique_family(M=100):
    """每個 s：從歷史 x_s|[−1, 0] 用 DC.dde_rk4 積分到 T。回傳 (t, X)，X 形狀 (len(S), len(t))。"""
    c, tau, T = NONUNIQ["c"], NONUNIQ["tau"], NONUNIQ["T"]
    rows = []
    for s in NONUNIQ["S"]:
        t, X = DC.dde_rk4(lambda t, x, xd: -c * xd, tau, T, lambda u, s=s: nonunique_exact(u, s), M=M)
        rows.append(X[:, 0])
    return t, np.array(rows)


# ============================================================ 02 狀態是一段函數
WINDOW = {"r": 1.0, "tau": 1.8, "T": 40.0, "M": 120, "dt": 0.45, "n": 56}


def window_phi(s):
    tau = WINDOW["tau"]
    return 0.6 + 0.35 * math.sin(2 * PI * s / tau) + 0.15 * s


@lru_cache(maxsize=None)
def window_solution():
    return DC.hutchinson(WINDOW["tau"], WINDOW["T"], phi=window_phi, r=WINDOW["r"], M=WINDOW["M"])


# ============================================================ 03、04 步進法、光滑化、中立型的跳躍
def step_piece(t, n, r, tau=1.0):
    """P_n(t) = Σ_{k=0}^{n} r^k (t − (k−1)τ)^k / k!（不截斷，給「延伸」用）。"""
    t = np.asarray(t, float)
    return sum(r ** k * (t - (k - 1) * tau) ** k / math.factorial(k) for k in range(n + 1))


def steps_fraction(t, r):
    """N' = rN(t − 1)、N ≡ 1 的精確解，用分數算（t、r 是 Fraction 或整數）。"""
    t, r = Fraction(t), Fraction(r)
    n = 0 if t <= 0 else math.ceil(t)
    return sum((r ** k * (t - (k - 1)) ** k / math.factorial(k) for k in range(1, n + 1)), Fraction(1))


def step_derivative(t, j, r, tau=1.0):
    """N^{(j)}(t)（右極限）：Σ_{k ≥ j, t > (k−1)τ} r^k (t − (k−1)τ)^{k−j} / (k−j)!；j = 0 再加 1。"""
    t = np.asarray(t, float)
    out = np.ones_like(t) if j == 0 else np.zeros_like(t)
    kmax = int(np.ceil(t.max() / tau)) + 1
    for k in range(max(j, 1), kmax + 1):
        u = t - (k - 1) * tau
        out = out + np.where(u >= 0, r ** k * np.clip(u, 0, None) ** (k - j) / math.factorial(k - j), 0.0)
    return out


@lru_cache(maxsize=None)
def neutral_solution(a, T=6.0, M=400):
    """x' + a x'(t − 1) + x(t − 1) = 0（b = 0、c = 1、τ = 1），歷史 x ≡ 1。"""
    return DC.neutral_solve(a, 0.0, 1.0, 1.0, T, lambda s: 1.0, lambda s: 0.0, M=M)


def neutral_jumps(a, K=6, M=400):
    """x' 在 t = 0, 1, …, K−1 的跳躍（右極限 − 左極限；左極限用前兩格線性外插）。"""
    t, x, dx = neutral_solution(a, float(K), M)
    out = []
    for k in range(K):
        n = M + k * M
        left = 0.0 if k == 0 else 2 * dx[n - 1] - dx[n - 2]
        out.append(dx[n] - left)
    return np.array(out)


# ============================================================ 05 四種時滯
KINDS = {"T": 25.0, "h": 0.01, "n": 4, "mean": 1.2}


def lag_t(t, x):
    return 1.2 + 0.6 * math.sin(2 * PI * t / 6)


def lag_x(t, x):
    return 1.2 + 0.8 * float(np.atleast_1d(x)[0])


def chain_solve(n, mean, T, ts, rtol=1e-10):
    """x' = −∫ k_n(s) x(t − s) ds（Erlang(n) 平均 mean）、歷史 1：線性鏈 y₁' = a(x − y₁)、y_j' = a(y_{j−1} − y_j)、x' = −y_n。"""
    a = n / mean

    def f(t, z):
        dz = np.empty(n + 1)
        dz[0] = -z[n]
        dz[1] = a * (z[0] - z[1])
        dz[2:] = a * (z[1:n] - z[2:])
        return dz
    sol = solve_ivp(f, (0, T), np.ones(n + 1), t_eval=ts, rtol=rtol, atol=1e-12, method="LSODA")
    return sol.y[0]


@lru_cache(maxsize=None)
def four_kinds():
    """回傳 {鍵: (t, x, 實際用的時滯 d 或 None)}，鍵 = "const"、"time"、"state"、"dist"。"""
    T, h = KINDS["T"], KINDS["h"]
    f = lambda t, x, xd: -xd
    phi = lambda s: 1.0
    out = {}
    for key, lag in (("const", lambda t, x: 1.2), ("time", lag_t), ("state", lag_x)):
        out[key] = DC.dde_rk4_varlag(f, lag, T, phi, h=h)
    t = out["const"][0]
    out["dist"] = (t, chain_solve(KINDS["n"], KINDS["mean"], T, t), None)
    return out


def erlang_pdf(s, n, tau=1.0):
    a = n / tau
    s = np.asarray(s, float)
    return np.exp(n * math.log(a) + (n - 1) * np.log(np.maximum(s, 1e-300)) - a * s - math.lgamma(n))


def erlang_cdf(s, n, tau=1.0):
    a = n / tau
    s = np.asarray(s, float)
    return 1 - np.exp(-a * s) * sum((a * s) ** j / math.factorial(j) for j in range(n))


def distributed_quadrature(n, mean, T, h=0.002):
    """x'(t) = −[∫₀ᵗ k(s)x(t − s)ds + (1 − F(t))]（歷史 1 那一段積出來是 1 − F），梯形法＋顯式 Euler 的預測校正。"""
    N = int(round(T / h))
    t = h * np.arange(N + 1)
    k = erlang_pdf(t, n, mean)
    tail = 1 - erlang_cdf(t, n, mean)
    x = np.empty(N + 1)
    x[0] = 1.0

    def rhs(i, xi):
        if i == 0:
            return -tail[0]
        conv = h * (np.dot(k[1:i][::-1], x[1:i]) + 0.5 * (k[i] * x[0] + k[0] * xi))
        return -(conv + tail[i])
    g = rhs(0, x[0])
    for i in range(N):
        xp = x[i] + h * g
        x[i + 1] = x[i] + 0.5 * h * (g + rhs(i + 1, xp))
        g = rhs(i + 1, x[i + 1])
    return t, x


# ============================================================ 06 SEⁿI 鏈 → 時滯 SI
SEI = {"beta": 2.0, "gam": 0.5, "tau": 3.0, "eps": 1e-3, "T": 45.0, "M": 300,
       "ns": (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96)}


def _si_rhs(t, x, xd):
    b, g = SEI["beta"], SEI["gam"]
    return np.array([-b * x[0] * x[1], b * xd[0] * xd[1] - g * x[1]])


@lru_cache(maxsize=None)
def delayed_si():
    """S' = −βSI、I' = βS(t − τ)I(t − τ) − γI；t < 0 沒有感染者，I(0) = ε。回傳 (t ≥ 0, S, I)。"""
    t, X = DC.dde_rk4(_si_rhs, SEI["tau"], SEI["T"], lambda s: np.array([1.0, 0.0]),
                      x0=[1 - SEI["eps"], SEI["eps"]], M=SEI["M"])
    sel = t >= 0
    return t[sel], X[sel, 0], X[sel, 1]


@lru_cache(maxsize=None)
def sei_chain(n, npts=1801):
    """E 拆成 n 段（每段速率 n/τ）：潛伏期 Erlang(n)、平均 τ。回傳 (t, I)。"""
    b, g, tau, eps, T = SEI["beta"], SEI["gam"], SEI["tau"], SEI["eps"], SEI["T"]
    k = n / tau

    def rhs(t, y):
        S, I, E = y[0], y[-1], y[1:-1]
        dE = np.empty(n)
        dE[0] = b * S * I - k * E[0]
        dE[1:] = k * (E[:-1] - E[1:])
        return np.concatenate([[-b * S * I], dE, [k * E[-1] - g * I]])
    y0 = np.zeros(n + 2)
    y0[0], y0[-1] = 1 - eps, eps
    tt = np.linspace(0, T, npts)
    sol = solve_ivp(rhs, (0, T), y0, t_eval=tt, rtol=1e-9, atol=1e-12, method="LSODA")
    return tt, sol.y[-1]


# ============================================================ 07 Lambert W 的分支
def branch_index(x, y):
    """w = x + iy（可為陣列）是 W_k(w e^w) 的第幾個分支 k。y > 0：分界曲線 B_k = {x = −y cot y, y ∈ (2kπ, (2k+1)π)}；
    y ∈ (2kπ, (2k+1)π) 時在 B_k 右下方是 k、左上方是 k + 1；y ∈ [(2k+1)π, (2k+2)π] 是 k + 1。y < 0 取共軛（−k）；
    y = 0 時 x ≥ −1 是 0、x < −1 是 −1（scipy 與 Sage 在割線上的慣例）。"""
    x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
    ya = np.abs(y)
    m = np.floor(ya / PI).astype(int)
    k = m // 2
    with np.errstate(divide="ignore", invalid="ignore"):
        bx = -ya / np.tan(ya)
    even = (m % 2 == 0)
    br = np.where(even, np.where(x > bx, k, k + 1), k + 1)
    br = np.where(y < 0, -br, br)
    br = np.where(y == 0, np.where(x >= -1, 0, -1), br)
    return br


def cut_curve(k, n=2000, ymax=None):
    """分界 B_k（y > 0 的那一支）：y ∈ (2kπ, (2k+1)π)，x = −y cot y。"""
    e = 1e-4
    y = np.linspace(2 * k * PI + e, (2 * k + 1) * PI - e, n)
    return np.c_[-y / np.tan(y), y]


# ============================================================ 08 根只往右穿
def root_loci(ks, taus):
    """λ_k(τ) = W_k(−τ)/τ（r = −1）。回傳 (len(ks), len(taus)) 的複數陣列。"""
    taus = np.asarray(taus, float)
    return np.array([lambertw(-taus, k) / taus for k in ks])


def crossing(k):
    """第 k 對根（W_k，k ≥ 0）在 τ_k = π/2 + 2kπ 穿過虛軸於 λ = i，Re 的穿越速度 1/(τ_k² + 1)。"""
    tk = PI / 2 + 2 * k * PI
    return tk, 1 / (tk ** 2 + 1)


# ============================================================ 09、10 Hutchinson 極限環
HUTCH_RT = tuple(np.round(np.arange(1.6, 2.71, 0.1), 2))


def _hutch_build():
    out = {}
    for rt in HUTCH_RT:
        M = 200
        t, N = DC.hutchinson(rt, 400.0, M=M)
        sel = t >= 300.0
        out[f"t_{rt:.1f}"] = t[sel]
        out[f"N_{rt:.1f}"] = N[sel]
        out[f"Nd_{rt:.1f}"] = N[np.flatnonzero(sel) - M]
        out[f"per_{rt:.1f}"] = DC.last_period(t, N, 1.0) / rt
    return out


@lru_cache(maxsize=None)
def hutch_cycles():
    return cached("hutch_cycles_v1", _hutch_build)


# ============================================================ 11 SIR 的時滯放哪裡
SIR = {"beta": 1.5, "gam": 0.3, "tau": 4.0, "eps": 0.01, "T": 40.0, "M": 200}
SIR_MODELS = {
    12: lambda t, x, xd: np.array([-SIR["beta"] * xd[0] * xd[1], SIR["beta"] * xd[0] * xd[1] - SIR["gam"] * x[1]]),
    13: lambda t, x, xd: np.array([-SIR["beta"] * xd[0] * xd[1], SIR["beta"] * x[0] * x[1] - SIR["gam"] * x[1]]),
    14: lambda t, x, xd: np.array([-SIR["beta"] * x[0] * x[1], SIR["beta"] * xd[0] * xd[1] - SIR["gam"] * x[1]]),
}


@lru_cache(maxsize=None)
def sir_placements(M=None):
    """{式號: (t, S, I, 總人口)}；R 由 γI 的梯形積分算；(14) 的總人口再加上看不見的 E = ∫_{t−τ}^t βSI。"""
    beta, gam, tau, eps, T = SIR["beta"], SIR["gam"], SIR["tau"], SIR["eps"], SIR["T"]
    M = M or SIR["M"]
    out = {}
    for k, f in SIR_MODELS.items():
        t, X = DC.dde_rk4(f, tau, T, lambda s: np.array([1.0, 0.0]), x0=[1 - eps, eps], M=M)
        S, I = X[:, 0], X[:, 1]
        h = t[1] - t[0]
        R = np.concatenate([[0], np.cumsum(0.5 * gam * (I[1:] + I[:-1]) * h)])
        R -= R[M]
        tot = S + I + R
        if k == 14:
            fl = beta * S * I
            cum = np.concatenate([[0], np.cumsum(0.5 * (fl[1:] + fl[:-1]) * h)])
            E = np.zeros_like(cum)
            E[M:] = cum[M:] - cum[:-M]
            tot = tot + E
        sel = t >= 0
        out[k] = (t[sel], S[sel], I[sel], tot[sel])
    return out


# ============================================================ 12 暫時免疫
SIRS = {"R0": 5.0, "gam": 1.0, "T": 160.0, "taus": (1.0, 12.0, 221), "x0": (0.999, 0.001)}


def sirs_run(tau, T=None, h=0.05):
    beta, gam = SIRS["R0"] * SIRS["gam"], SIRS["gam"]
    M = max(40, int(round(tau / h)))
    f = lambda t, x, xd: np.array([-beta * x[0] * x[1] + gam * xd[1], beta * x[0] * x[1] - gam * x[1]])
    t, X = DC.dde_rk4(f, tau, T or SIRS["T"], lambda s: np.array([1.0, 0.0]), x0=list(SIRS["x0"]), M=M)
    sel = t >= 0
    return t[sel], X[sel, 0], X[sel, 1]


def _sirs_build():
    taus = np.linspace(*SIRS["taus"][:2], SIRS["taus"][2])
    tg = np.linspace(0, SIRS["T"], 1601)
    I = np.empty((taus.size, tg.size))
    for i, tau in enumerate(taus):
        t, S, Ii = sirs_run(tau)
        I[i] = np.interp(tg, t, Ii)
    return {"taus": taus, "t": tg, "I": I}


@lru_cache(maxsize=None)
def sirs_field():
    return cached("sirs_field_v1", _sirs_build)


@lru_cache(maxsize=None)
def sirs_re():
    def build():
        taus = np.linspace(1.0, 12.0, 111)
        return {"taus": taus, "re": np.array([DC.sirs_char_rightmost(SIRS["R0"], SIRS["gam"], s) for s in taus])}
    return cached("sirs_re_v1", build)


@lru_cache(maxsize=None)
def sirs_tau_c():
    return DC.sirs_tau_c(SIRS["R0"], SIRS["gam"])


# ============================================================ 13 存活因子
SURV = {"Lam": 0.1, "d": 0.1, "beta": 0.5, "I_hist": 0.01, "T": 400.0, "taus": (0.5, 25.0, 50)}


def survival_R0(tau, factor=True):
    Lam, d, beta = SURV["Lam"], SURV["d"], SURV["beta"]
    return Lam * beta / d ** 2 * (math.exp(-d * tau) if factor else 1.0)


def survival_equilibrium(tau):
    """地方病平衡：e^{−dτ}βS* = d、Λ = βS*I* + dS*。R0(τ) ≤ 1 時回傳無病平衡 (Λ/d, 0)。"""
    Lam, d, beta = SURV["Lam"], SURV["d"], SURV["beta"]
    if survival_R0(tau) <= 1:
        return Lam / d, 0.0
    S = d * math.exp(d * tau) / beta
    return S, (Lam - d * S) / (beta * S)


def _surv_rhs(tau):
    Lam, d, beta = SURV["Lam"], SURV["d"], SURV["beta"]
    fac = math.exp(-d * tau)
    return lambda t, x, xd: np.array([Lam - beta * x[0] * x[1] - d * x[0], fac * beta * xd[0] * xd[1] - d * x[1]])


def survival_run(tau, T=None, h=0.1):
    M = max(10, int(round(tau / h)))
    t, X = DC.dde_rk4(_surv_rhs(tau), tau, T or SURV["T"], lambda s: np.array([1.0, SURV["I_hist"]]), M=M)
    sel = t >= 0
    return t[sel], X[sel, 0], X[sel, 1]


@lru_cache(maxsize=None)
def survival_runs():
    def build():
        taus = np.linspace(*SURV["taus"][:2], SURV["taus"][2])
        tg = np.linspace(0, SURV["T"], 2001)
        I = np.empty((taus.size, tg.size))
        for i, tau in enumerate(taus):
            t, S, Ii = survival_run(tau)
            I[i] = np.interp(tg, t, Ii)
        return {"taus": taus, "t": tg, "I": I}
    return cached("survival_runs_v1", build)


def survival_tau_star():
    Lam, d, beta = SURV["Lam"], SURV["d"], SURV["beta"]
    return math.log(Lam * beta / d ** 2) / d


# ============================================================ 14 ε–δ
EPSD = {"seed": 3, "n_h": 14, "T": {1.0: 40.0, 1.8: 110.0}, "M": 50, "taus": (1.0, 1.8), "eps": (0.6, 0.3, 0.15, 0.075)}


def _shapes():
    rng = np.random.default_rng(EPSD["seed"])
    out = []
    for _ in range(EPSD["n_h"]):
        j = np.arange(1, 4)
        a, p = rng.normal(size=3) / j, rng.uniform(0, 2 * PI, 3)
        out.append((a, p, rng.uniform(0.35, 1.0)))
    return out


def eps_hist(u, tau, delta):
    """研究生 GIF 17 的歷史：三個正弦的和，sup|φ − 1| = δ·amp。"""
    a, p, amp = u
    th = np.linspace(-tau, 0, 400)
    raw = (a[:, None] * np.sin(np.outer(np.arange(1, 4), PI * th / tau) + p[:, None])).sum(0)
    scale = delta * amp / np.abs(raw).max()
    return lambda s: 1 + scale * np.interp(s, th, raw)


def _epsd_build():
    M = EPSD["M"]
    shapes = _shapes()
    C = max(np.abs(DC.hutchinson(1.0, EPSD["T"][1.0], phi=eps_hist(u, 1.0, 1e-3), M=M)[1] - 1).max() / 1e-3 for u in shapes)
    out = {"C": C}
    for tau in EPSD["taus"]:
        for ie, eps in enumerate(EPSD["eps"]):
            delta = eps / (1.3 * C)
            rows = []
            for u in shapes:
                t, x = DC.hutchinson(tau, EPSD["T"][tau], phi=eps_hist(u, tau, delta), M=M)
                rows.append(x)
            out[f"t_{tau:g}"] = t
            out[f"x_{tau:g}_{ie}"] = np.array(rows)
    return out


@lru_cache(maxsize=None)
def eps_delta():
    return cached("eps_delta_v2", _epsd_build)


def window_sup(t, x, tau, K=1.0):
    """狀態的範數 ‖x_t − K‖ = max_{θ∈[−τ,0]} |x(t + θ) − K|（格點上的滑動最大值）。回傳 (t ≥ 0 的格點, 範數)；x 從 t = −τ 開始。"""
    from numpy.lib.stride_tricks import sliding_window_view
    M = int(round(tau / (t[1] - t[0])))
    return t[M:], sliding_window_view(np.abs(np.asarray(x) - K), M + 1).max(axis=-1)


# ============================================================ 15 中立型的根
NEUTRAL = ((1.2, 0.0, 1.0, 1.0), (0.5, 0.0, 1.0, 2.0), (-1.5, 0.3, 1.0, 1.0), (0.3, 0.0, 1.0, 1.0), (-0.12, 0.5, 1.0, 1.0))   # (a, b, c, τ)：前三組是主題 dde_sage.json 的


def newton_neutral(z, a, b, c, tau, it=100):
    for _ in range(it):
        E = np.exp(-z * tau)
        dz = DC.neutral_char(z, a, b, c, tau) / (1 + a * E - a * z * tau * E - c * tau * E)
        z = z - dz
        if abs(dz) < 1e-15 * max(1.0, abs(z)):
            break
    return z


def neutral_guess(a, tau, k):
    """e^{−λτ} = −1/a 的第 k 個解（Im ≥ 0）：a > 0 時 λ = (ln a + i(2k+1)π)/τ，a < 0 時 (ln|a| + 2kπi)/τ。"""
    return complex(math.log(abs(a)), (2 * k + 1) * PI if a > 0 else 2 * k * PI) / tau


@lru_cache(maxsize=None)
def neutral_roots(a, b, c, tau, K):
    """從 k = 0 … K 的漸近位置出發的 Newton 根（Im > 0），去掉重複後依虛部排序。"""
    roots = []
    for k in range(0, K + 1):
        z = newton_neutral(neutral_guess(a, tau, k), a, b, c, tau)
        if abs(DC.neutral_char(z, a, b, c, tau)) < 1e-10 and z.imag > 0 and all(abs(z - w) > 1e-6 for w in roots):
            roots.append(z)
    return tuple(sorted(roots, key=lambda z: z.imag))


# ============================================================ 16 Freedman–Kuang
def fk_tau0(a, b, c):
    """向量化的 DC.freedman_kuang_tau0：回傳 (τ₀, ω)；|a| ≥ 1、c² ≤ b² 或 b + c ≤ 0 時 nan。"""
    a, b, c = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float), np.asarray(c, float))
    ok = (np.abs(a) < 1) & (c * c > b * b) & (b + c > 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        w = np.sqrt(np.where(ok, (c * c - b * b) / (1 - a * a), np.nan))
        cot = -(a * w * w + b * c) / (w * (c - a * b))
        theta = np.arctan2(1.0, cot)
    return np.where(ok, theta / w, np.nan), w


# ============================================================ 核對
def _topic_check_sage():
    """主題 dde_delay 的 utils\\dde_core.check_sage()（讀它的 dde_sage.json）；本系列沿用那裡對照過的函數。"""
    p = TOPIC / "utils" / "dde_core.py"
    if not p.exists():
        return None
    spec = importlib.util.spec_from_file_location("dde_topic_core", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.check_sage()


def check_sage(path=SAGE_JSON):
    """讀 sage_check\\delay_forms_sage.json（WSL 的 SageMath 10.9 算的）逐項比對；回傳 {項目: 最大差}。"""
    import json
    if not Path(path).exists():
        print("delay_forms：Sage 未對照（找不到", path, "）")
        return None
    sg = json.loads(Path(path).read_text(encoding="utf-8"))
    out = {}

    def rec(name, diff, tol):
        diff = float(diff)
        assert diff <= tol, f"Sage 對照 {name}：差 {diff:.3e} > {tol:.0e}"
        out[name] = max(diff, out.get(name, 0.0))

    # 01 一整族解：符號驗證
    nu = sg["nonunique"]
    assert nu["satisfies_dde"] and nu["x0_is_sqrt2_over_2"] and nu["meet_points"] == [-1, 1, -1, 1]
    # 03 步進法的精確值（分數）
    for row in sg["steps"]:
        for n, val in enumerate(row["N"], start=1):
            assert steps_fraction(n, Fraction(row["r"])) == Fraction(val), (row["r"], n)
    rec("steps_root_r_half", abs(brentq(lambda s: step_piece(s, 3, -0.5), 2, 3, xtol=1e-15) - sg["steps_root_r_half"]), 1e-12)
    # 04 跳躍：第 j 階導數在 (j − 1)τ 跳 r^j（Sage 符號）
    assert sg["jumps"]["all_equal_r_pow_j"] and sg["jumps"]["j"] == [1, 2, 3, 4, 5, 6]
    # 05 τ(t) 的最大斜率、Erlang 核
    rec("lag_t_max_slope", abs(0.2 * PI - sg["lag_t_max_slope"]), 1e-15)
    assert all(sg["erlang"]["laplace_ok"]) and all(sg["erlang"]["mean_ok"]) and all(sg["erlang"]["var_ok"])
    for row in sg["erlang"]["pdf"]:
        rec("erlang_pdf", abs(erlang_pdf(row["s"], row["n"], row["tau"]) - row["k"]) / max(1.0, row["k"]), 1e-12)
    # 07 分支：Sage 用 lambert_w(k, w e^w) == w 找出來的 k
    for x, y, k in sg["branches"]:
        assert int(branch_index(x, y)) == k, (x, y, k)
    # 08 根的軌跡與穿越
    for row in sg["loci"]:
        lam = root_loci([row["k"]], [row["tau"]])[0, 0]
        rec("root_loci", abs(lam - complex(*row["lam"])) / max(1.0, abs(lam)), 1e-12)
    for row in sg["crossing"]:
        tk, sl = crossing(row["k"])
        rec("crossing_tau", abs(tk - row["tau_k"]), 1e-12)
        rec("crossing_slope", abs(sl - row["slope"]), 1e-12)
        rec("crossing_root", abs(root_loci([row["k"]], [tk])[0, 0] - 1j), 1e-12)
    # 13 存活因子的平衡
    for row in sg["survival"]:
        S, I = survival_equilibrium(row["tau"])
        rec("survival_eq", max(abs(S - row["S"]), abs(I - row["I"]), abs(survival_R0(row["tau"]) - row["R0"])), 1e-12)
    # 15 中立型的根（Sage 內附 mpmath 的 findroot，同一個起點）
    for row in sg["neutral"]:
        roots = neutral_roots(row["a"], row["b"], row["c"], row["tau"], row["K"])
        ref = [complex(*z) for z in row["roots"]]
        assert len(roots) == len(ref), (row["a"], len(roots), len(ref))
        rec("neutral_roots", max(abs(z - w) / max(1.0, abs(w)) for z, w in zip(roots, ref)), 1e-12)
    # 16 Freedman–Kuang：有理數格點的 ω²、τ₀
    for row in sg["fk"]:
        t0, w = fk_tau0(row["a"], row["b"], row["c"])
        rec("fk_tau0", abs(float(t0) - row["tau0"]) + abs(float(w) ** 2 - row["w2"]), 1e-12)
    return out


def check():
    t0 = time.time()
    S = DC.screen_numbers()
    # ---- 第二種積分器先驗自己：常數時滯對步進法的精確解
    ev = steps_ivp(lambda t, x, xd: -xd, 1.0, 10.0, lambda s: 1.0)
    tt = np.linspace(0, 10, 401)
    assert np.abs(ev(tt)[:, 0] - DC.malthus_steps_exact(tt, -1.0, 1.0)[0]).max() < 1e-9
    # ---- 01 一整族解：dde_rk4 對公式、對 steps_ivp；t = 0, 2, 4, 6, 8 全部交於 ±√2/2
    t, X = nonunique_family()
    for i, s in enumerate(NONUNIQ["S"]):
        assert np.abs(X[i] - nonunique_exact(t, s)).max() < 1e-8, s
    for s in (NONUNIQ["S"][0], 0.5, NONUNIQ["S"][-1]):
        e2 = steps_ivp(lambda t, x, xd: -PI / 2 * xd, 1.0, 8.0, lambda u, s=s: nonunique_exact(u, s))
        i = NONUNIQ["S"].index(s) if s in NONUNIQ["S"] else None
        ref = X[i] if i is not None else nonunique_exact(t, s)
        assert np.abs(e2(t[t >= 0])[:, 0] - ref[t >= 0]).max() < 1e-8
    for m, tm in enumerate((0, 2, 4, 6, 8)):
        j = int(np.argmin(np.abs(t - tm)))
        assert np.abs(X[:, j] - (-1) ** m * math.sqrt(2) / 2).max() < 1e-8
    assert abs(math.sqrt(2) / 2 - 0.7071) < 5e-5 and abs(S["nonunique_x0"] - math.sqrt(2) / 2) < 1e-15
    # ---- 02 歷史窗：dde_rk4 對 steps_ivp
    t, N = window_solution()
    e2 = steps_ivp(lambda t, x, xd: WINDOW["r"] * x * (1 - xd), WINDOW["tau"], WINDOW["T"], window_phi)
    assert np.abs(e2(t[t >= 0])[:, 0] - N[t >= 0]).max() < 1e-6
    # ---- 03 步進法：分數值 N(2) = −1/2、N(3) = −1/6、N(4) = 5/24（r = −1）；r = −1/2 在 2.74 穿過 0；P_n 和 closed form 一致
    assert (steps_fraction(2, -1), steps_fraction(3, -1), steps_fraction(4, -1)) == (Fraction(-1, 2), Fraction(-1, 6), Fraction(5, 24))
    assert steps_fraction(2, Fraction(-1, 2)) == Fraction(1, 8) and steps_fraction(3, Fraction(-1, 2)) == Fraction(-1, 48)
    z = brentq(lambda s: step_piece(s, 3, -0.5), 2, 3)
    assert abs(z - 2.74) < 0.005
    for r in (-PI / 2, -1.0, -0.5):
        for n in range(1, 11):
            ts = np.linspace(n - 1 + 1e-9, n, 50)
            assert np.abs(step_piece(ts, n, r) - DC.malthus_steps_exact(ts, r, 1.0)[0]).max() < 1e-9
    # ---- 04 光滑化：N^{(j)} 在 (j−1)τ 跳 r^j（公式對有限差分）；中立型 x' 的跳躍 = (−a)^k J₀
    r = -1.0
    for j in range(1, 5):
        tj = (j - 1) * 1.0
        jump = step_derivative(np.array([tj + 1e-12]), j, r)[0] - step_derivative(np.array([tj - 1e-12]), j, r)[0]
        assert abs(jump - r ** j) < 1e-9
        tm = np.linspace(tj + 0.2, tj + 0.8, 7)
        h = 1e-4
        fd = (step_derivative(tm + h, j - 1, r) - step_derivative(tm - h, j - 1, r)) / (2 * h)
        assert np.abs(fd - step_derivative(tm, j, r)).max() < 1e-6
    tm = np.linspace(0.2, 5.8, 29)
    assert np.abs(step_derivative(tm, 0, r) - DC.malthus_steps_exact(tm, r, 1.0)[0]).max() < 1e-12
    for a in (0.5, 1.2, -0.6, 0.9):
        J = neutral_jumps(a)
        ref = np.array([(-a) ** k * -1.0 for k in range(len(J))])
        assert np.abs(J - ref).max() < 2e-4 * max(1.0, np.abs(ref).max()), (a, J)
    assert [round((-1.2) ** k * -1.0, 4) for k in range(6)] == [-1.0, 1.2, -1.44, 1.728, -2.0736, 2.4883]
    # ---- 05 四種時滯：(a) varlag 對 dde_rk4；(b)(c) 對 steps_ivp；(d) 線性鏈對卷積的直接積分；(c) 最低 −0.44、τ ≥ 0.85
    K = four_kinds()
    ta, xa, da = K["const"]
    t2, X2 = DC.dde_rk4(lambda t, x, xd: -xd, 1.2, KINDS["T"], lambda s: 1.0, M=120)
    assert np.abs(xa - X2[120:, 0]).max() < 1e-4
    for key, lag in (("time", lag_t), ("state", lag_x)):
        tk, xk, dk = K[key]
        e2 = steps_ivp(lambda t, x, xd: -xd, lag, KINDS["T"], lambda s: 1.0, chunk=0.5, rtol=1e-10)
        assert np.abs(e2(tk)[:, 0] - xk).max() < 2e-4, key
    tc, xc, dc = K["state"]
    assert abs(xc.min() - (-0.44)) < 0.005 and abs(dc.min() - 0.85) < 0.005 and dc.min() > 0
    tb, xb, db = K["time"]
    assert abs(np.max(np.abs(np.gradient(db, tb))) - 0.2 * PI) < 1e-3 and abs(0.2 * PI - 0.6283) < 5e-5
    td, xd, _ = K["dist"]
    tq, xq = distributed_quadrature(KINDS["n"], KINDS["mean"], KINDS["T"])
    assert np.abs(np.interp(td, tq, xq) - xd).max() < 2e-3
    # ---- 06 SEⁿI：鏈越長越接近時滯 SI（最大差單調變小，n = 96 < 0.02）；時滯 SI 對 steps_ivp
    t, Sd, Id = delayed_si()
    e2 = steps_ivp(_si_rhs, SEI["tau"], SEI["T"], lambda s: np.array([1.0, 0.0]), x0=[1 - SEI["eps"], SEI["eps"]])
    assert np.abs(e2(t)[:, 1] - Id).max() < 1e-6
    diffs = []
    for n in SEI["ns"]:
        tt, I = sei_chain(n)
        diffs.append(np.abs(I - np.interp(tt, t, Id)).max())
    assert all(a > b for a, b in zip(diffs, diffs[1:])) and diffs[-1] < 0.02, diffs
    pk = sei_peaks()
    assert abs(pk["delay"][0] - round(pk["delay"][0], 3)) < 5e-4
    for n in (1, 2, 5, 20):
        s = np.linspace(0, 80, 400001)
        kk = erlang_pdf(s, n, 3.0)
        assert abs(np.trapz(kk, s) - 1) < 1e-6 and abs(np.trapz(s * kk, s) - 3) < 1e-6
    # ---- 07 分支：解析的分支編號對 scipy 的 lambertw（隨機點，避開分界附近）
    rng = np.random.default_rng(7)
    W = rng.uniform(-8, 6, 4000) + 1j * rng.uniform(-16, 16, 4000)
    k = branch_index(W.real, W.imag)
    good = 0
    for w, kk in zip(W, k):
        z = w * np.exp(w)
        if abs(lambertw(z, int(kk)) - w) < 1e-8 * max(1, abs(w)):
            good += 1
    assert good >= 3990, good
    assert int(branch_index(0.3, 0.0)) == 0 and int(branch_index(-2.0, 0.1)) == 1 and int(branch_index(-2.0, -0.1)) == -1
    for kk in range(-5, 5):
        w = lambertw(-PI / 2, kk)
        assert abs(w * np.exp(w) + PI / 2) < 1e-12 and abs(abs(w * np.exp(w)) - PI / 2) < 1e-12
    assert abs(lambertw(-PI / 2, 0) - 1j * PI / 2) < 1e-12
    # ---- 08 根的軌跡：λ_k 代回特徵方程；穿越 τ_k、斜率 1.5708, 7.8540, 14.1372 與 0.2884, 0.0160, 0.0050；只往右
    taus = np.geomspace(0.05, 60, 400)
    L = root_loci(range(-6, 6), taus)
    assert np.nanmax(np.abs(L + np.exp(-L * taus))) < 1e-10
    for kk, (tk_, sl_) in enumerate(((1.5708, 0.2884), (7.8540, 0.0160), (14.1372, 0.0050))):
        tk, sl = crossing(kk)
        assert abs(tk - tk_) < 5e-5 and abs(sl - sl_) < 5e-5
        lam = root_loci([kk], [tk - 1e-4, tk, tk + 1e-4])[0]
        assert abs(lam[1] - 1j) < 1e-12 and lam[0].real < 0 < lam[2].real
        assert abs((lam[2].real - lam[0].real) / 2e-4 - sl) < 1e-6
    for kk in range(0, 6):                                   # 每條軌跡的實部只穿過 0 一次（由負到正）
        re = root_loci([kk], taus)[0].real
        s = np.sign(re)
        assert np.count_nonzero(np.diff(s) != 0) == 1 and re[0] < 0 < re[-1]
    # ---- 09、10 Hutchinson：振幅 0.79、2.83，週期 4.02τ、4.40τ、5.11τ；steps_ivp 對 dde_rk4
    H = hutch_cycles()
    assert abs(S["hutch_amp_16"] - 0.79) < 0.005 and abs(S["hutch_amp_20"] - 2.83) < 0.005
    for rt, p in ((1.6, 4.02), (2.0, 4.40), (2.4, 5.11)):
        assert abs(float(H[f"per_{rt:.1f}"]) - p) < 0.005, rt
    for rt in (1.6, 2.0):
        ev = steps_ivp(lambda t, x, xd: x * (1 - xd), rt, 400.0, lambda s: 0.5, rtol=1e-10, atol=1e-12)
        tt = H[f"t_{rt:.1f}"]
        N2 = ev(tt)[:, 0]
        amp2 = N2.max() - N2.min()
        assert abs(amp2 - (H[f"N_{rt:.1f}"].max() - H[f"N_{rt:.1f}"].min())) < 1e-4
        tg = np.linspace(0, 400, 160001)
        assert abs(DC.last_period(tg, ev(tg)[:, 0], 1.0) / rt - float(H[f"per_{rt:.1f}"])) < 1e-3
    pers = [float(H[f"per_{rt:.1f}"]) for rt in HUTCH_RT]
    assert all(a < b for a, b in zip(pers, pers[1:])) and pers[0] > 4
    # ---- 11 SIR：(12) S 最低 −0.46、(13) 總人口在 −21.4 到 42.0、(14) S 最低 0.0071；(12)(14) 對 steps_ivp
    P = sir_placements()
    assert abs(P[12][1].min() - (-0.46)) < 0.005 and abs(P[14][1].min() - 0.0071) < 5e-5
    assert abs(P[13][3].min() - (-21.4)) < 0.05 and abs(P[13][3].max() - 42.0) < 0.05
    assert np.abs(P[12][3] - 1).max() < 1e-4
    P2 = sir_placements(400)
    for k in (12, 14):            # I 在 t = 0 從 0 跳到 ε，x' 在 τ 跳一下：2026-11-16 起 dde_rk4 在 [τ − h, τ] 也用左導數（四階；之前只剩二階）
        ev = steps_ivp(SIR_MODELS[k], SIR["tau"], SIR["T"], lambda s: np.array([1.0, 0.0]), x0=[1 - SIR["eps"], SIR["eps"]])
        e1 = np.abs(ev(P[k][0])[:, 0] - P[k][1]).max()
        e2 = np.abs(ev(P2[k][0])[:, 0] - P2[k][1]).max()
        assert e1 < 1e-8 and e2 < 1e-8, (k, e1, e2)
    assert abs(P2[13][3].min() - P[13][3].min()) < 0.05 and abs(P2[13][3].max() - P[13][3].max()) < 0.05
    # ---- 12 暫時免疫：τ_c = 4.6157（主題已和 Sage 對照）；場在 τ_c 兩側一邊衰減、一邊持續振盪；最右根實部在 τ_c 換號
    tc = sirs_tau_c()
    assert abs(tc - 4.6157) < 5e-5
    F = sirs_field()
    tail = F["t"] > 120
    amp = F["I"][:, tail].max(1) - F["I"][:, tail].min(1)
    assert amp[F["taus"] < tc - 0.6].max() < 0.02 and amp[F["taus"] > tc + 0.6].min() > 0.05
    R = sirs_re()
    s = np.sign(R["re"])
    j = np.flatnonzero(np.diff(s) != 0)
    assert len(j) == 1 and R["taus"][j[0]] < tc < R["taus"][j[0] + 1]
    t1, S1, I1 = sirs_run(7.0, 60.0)
    beta, gam = SIRS["R0"] * SIRS["gam"], SIRS["gam"]
    ev = steps_ivp(lambda t, x, xd: np.array([-beta * x[0] * x[1] + gam * xd[1], beta * x[0] * x[1] - gam * x[1]]),
                   7.0, 60.0, lambda s: np.array([1.0, 0.0]), x0=list(SIRS["x0"]))
    assert np.abs(ev(t1)[:, 1] - I1).max() < 1e-5
    # ---- 13 存活因子：R0 = 5、τ* = 16.09；τ = 10：R0 = 1.84、S* = 0.5437、I* = 0.1679；積分到 t = 400 收斂到平衡
    assert abs(survival_R0(0, False) - 5) < 1e-12 and abs(survival_tau_star() - 16.09) < 5e-3
    assert abs(survival_tau_star() - S["si_tau_star"]) < 1e-12
    Sx, Ix = survival_equilibrium(10.0)
    assert abs(survival_R0(10.0) - 1.84) < 5e-3 and abs(Sx - 0.5437) < 5e-5 and abs(Ix - 0.1679) < 5e-5
    U = survival_runs()
    for i, tau in enumerate(U["taus"]):
        Se, Ie = survival_equilibrium(tau)
        if abs(tau - survival_tau_star()) > 3:
            assert abs(U["I"][i, -1] - Ie) < 2e-3, (tau, U["I"][i, -1], Ie)
    t1, S1, I1 = survival_run(10.0, 800.0)
    assert abs(S1[-1] - Sx) < 1e-6 and abs(I1[-1] - Ix) < 1e-6
    ev = steps_ivp(_surv_rhs(10.0), 10.0, 100.0, lambda s: np.array([1.0, SURV["I_hist"]]))
    t1, S1, I1 = survival_run(10.0, 100.0)
    assert np.abs(ev(t1)[:, 1] - I1).max() < 1e-6
    # ---- 14 ε–δ：rτ = 1 時每條解都留在自己的 ε 帶內；rτ = 1.8 時都衝出去，最後的振幅 2.10
    E = eps_delta()
    tt = E["t_1.8"]
    for ie, eps in enumerate(EPSD["eps"]):
        assert np.abs(E[f"x_1_{ie}"] - 1).max() < eps
        x18 = E[f"x_1.8_{ie}"]
        assert (np.abs(x18 - 1).max(1) > EPSD["eps"][0]).all()          # 每一條都衝出最寬的帶
        late = x18[:, tt > 100]
        amp = late.max(1) - late.min(1)                                   # 都在長成振幅 2.10 的極限環（最小的 δ 還差一點）
        assert abs(np.median(amp) - 2.10) < 0.01 and np.abs(amp - 2.10).max() < 0.35
    assert abs(DC.hutchinson_cycle(1.8)[0] - 2.10) < 0.005
    for tau in EPSD["taus"]:                                  # 範數的滑動最大值對逐點的直接計算
        t = E[f"t_{tau:g}"]
        x = E[f"x_{tau:g}_0"][3]
        ts, nm = window_sup(t, x, tau)
        M = int(round(tau / (t[1] - t[0])))
        for i in (0, 7, len(ts) // 3, len(ts) - 1):
            assert abs(nm[i] - max(abs(v - 1) for v in x[i:i + M + 1])) < 1e-15 and abs(ts[i] - t[i + M]) < 1e-12
        assert abs(ts[0]) < 1e-12
    # ---- 15 中立型：Re λ → ln|a|/τ = 0.1823、−0.3466、0.4055；遲滯型的根往左 −0.3181、−2.0623、−2.6532、−3.0202
    for (a, b, c, tau), lim in zip(NEUTRAL, (0.1823, -0.3466, 0.4055, -1.2040, -2.1203)):
        assert abs(math.log(abs(a)) / tau - lim) < 5e-5
        rts = neutral_roots(a, b, c, tau, 60)
        assert len(rts) >= 55
        d = np.abs(np.array([z.real for z in rts]) - math.log(abs(a)) / tau)
        assert d[-1] < 5e-4 and d[-1] < d[0]
        for z in rts[::7]:                                  # 第二種：mpmath 的 findroot（割線法、30 位數）
            import mpmath
            mpmath.mp.dps = 30
            zz = mpmath.findroot(lambda q: q + a * q * mpmath.e ** (-q * tau) + b + c * mpmath.e ** (-q * tau), mpmath.mpc(z.real + 1e-3, z.imag - 1e-3))
            assert abs(complex(zz) - z) < 1e-10
    ret = [lambertw(-1.0, k) for k in (0, 1, 2, 3)]
    assert [round(z.real, 4) for z in ret] == [-0.3181, -2.0623, -2.6532, -3.0202]
    # ---- 16 Freedman–Kuang：向量化 τ₀ 對 DC.freedman_kuang_tau0；(0, 0.5, 1.5)：τ₀ = 1.3510、ω = 1.4142；a = 0 時 Lambert W 最右根在 τ₀ 換號
    rng = np.random.default_rng(11)
    for _ in range(300):
        a, b, c = rng.uniform(-0.9, 0.9), rng.uniform(-2, 2), rng.uniform(-2, 2)
        t0v, wv = fk_tau0(a, b, c)
        t1v, w1 = DC.freedman_kuang_tau0(a, b, c)
        if np.isnan(t1v):
            assert np.isnan(t0v)
        else:
            assert abs(float(t0v) - t1v) < 1e-12 and abs(float(wv) - w1) < 1e-12
            assert abs(DC.neutral_char(1j * w1, a, b, c, t1v)) < 1e-10
    t0v, wv = fk_tau0(0.0, 0.5, 1.5)
    assert abs(float(t0v) - 1.3510) < 5e-5 and abs(float(wv) - 1.4142) < 5e-5
    for b, c in ((0.5, 1.5), (-0.4, 1.0), (0.2, 0.7), (1.0, 1.6)):
        t0v = float(fk_tau0(0.0, b, c)[0])
        assert DC.rightmost_root_retarded(b, c, t0v - 0.02).real < 0 < DC.rightmost_root_retarded(b, c, t0v + 0.02).real
    # ---- combkit.dde_core 自己的測試，主題 dde_delay 的 Sage 對照（沿用），本系列新的 Sage 對照
    DC.check()
    topic = _topic_check_sage()
    mine = check_sage()
    print(f"delay_forms.check：全部通過（{time.time() - t0:.1f} 秒）；主題 dde_delay 的 Sage 對照 {len(topic or {})} 項"
          f"、本系列的 Sage 對照 {len(mine or {})} 項")
    return topic, mine


@lru_cache(maxsize=None)
def sei_peaks():
    """時滯 SI 與各 n 的 I 高峰（值、時間）。"""
    t, S, I = delayed_si()
    out = {"delay": (float(I.max()), float(t[np.argmax(I)]))}
    for n in SEI["ns"]:
        tt, Ii = sei_chain(n)
        out[n] = (float(Ii.max()), float(tt[np.argmax(Ii)]))
    return out


if __name__ == "__main__":
    check()
