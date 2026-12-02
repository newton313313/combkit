# 由 combkit/tools/sync_from_etudiant.py 從 etudiant/topics/rps_delay 的 codes/utils/rps.py 複製；請改那份再同步。
"""
rps.py —— n 種猜拳＋環境回饋（arXiv:1710.11249）與研究生的延遲延伸（純 Python，不 import manim）

（相對路徑以 manim\\projects\\etudiant\\topics\\rps_delay\\codes\\ 為基準。）
來源：研究生的網頁 ..\\html\\index.html（17 支 GIF，沒有附程式）；本檔全部新寫。每個關鍵數字至少兩種獨立算法，
另與 SageMath 對照（sage_check\\rps_sage.py → rps_sage.json；check() 讀 json，平常不需要 Sage）。
重的長時間模擬由 `python utils/rps.py --build` 存成 utils\\data\\rps_*.npz；check() 只重算小樣本。

模型（論文式 (1)，p.5）：x, w ∈ Δ_n（物種比例、環境權重），P 是 n 元猜拳（P_{i,i−1} = +1、P_{i,i+1} = −1，指標循環），
  P^w_ij = P_ij + μ(w_i − w_j)，x_i' = x_i Σ_j P^w_ij x_j，w_i' = w_i Σ_j w_j (x_j − x_i)。
  H = D(x) + μD(w)，D(x) = Σ log(1/x_i)（Lemma 3.2：H 守恆，μ > 0）。
  Π：y_i = log(x_i/x_n)、z_i = log(w_i/w_n)（Def. 3.1）；g(y,z) = (y', z')（式 (3)），∇·g = 0（式 (4)）。
  異質 μ_i（論文 §4）：P^w_ij = P_ij + μ_i w_i − μ_j w_j（保持反對稱）。mu 參數可給純量、(n,) 或 (B, n)。
延遲（研究生的延伸；x^τ = x(t−τ)，t ≤ 0 的歷史取常數）：
  V1 w_i' = w_i(x^τ·w − x_i^τ)          V2 s = P^{w^τ} x            V3 s = P^w x^τ，x_i' = x_i(s_i − x·s)
  V4 x_i' = x_i^τ(β + s_i^τ) − βx_i（β = 3）  V5 m' = (x − m)/τ，w_i' = w_i(m·w − m_i)（分散延遲，仍是 ODE）
  命題一：V1 H' = μn w·(x − x^τ)；V2 H' = μn x·(w^τ − w)；V3 H' = n x·Px^τ；V5 H' = μn w·(x − m)。
  命題二（小延遲）：V2 H' = μnτ Var_w(x) + O(τ²)；V1 (H − μnτ w·x)' = μnτ Var_w(x) + O(τ²)。
  命題三：中心線性化，第 k 模態 s = sin(2πk/n)、p = −2is、Λ = nλ：V1/V2 Λ² − pΛ + μe^{−Λτ/n} = 0；
    τ = 0 時 Λ± = i(−s ± R)、R = √(s² + μ)；第一次向左穿越 τc = πn/(s + r)，r = √(s² − μ)。

API（預設 n = 3、μ = 0.1；狀態一律用對數座標，log x 到 −800 也不會下溢）：
  基本：payoff(n, a)；payoff_w(P, w, mu)；rhs_xw(x, w, mu)（式 (1)，原座標）；D(x)；H(x, w, mu)；H_log(lx, lw, mu)
        Pi(x)、Pi_inv(y)、log_simplex(y)（Π 與反變換）；g_field(Y, n, mu)（式 (3)）；g_jacobian(Y, n, mu)（解析）
        divergence_numeric(Y, n, mu)；divergence_sympy(n)（精確化簡，回傳 0）；yprime_sympy(n)（式 (3) 的 y'、z' 核對）
  積分：simulate(variant, n, mu, tau, x0, w0, T, dt, beta=3, every=None, tail_from=None, hook=None)
          批次固定步長 RK4；延遲項用三次 Hermite 歷史插值（tau ≥ dt 或 tau = 0）；variant ∈ V0..V5
          回傳 dict：t、Y（取樣狀態）、lx、lw（取樣的 log x、log w）、H、tail_minlx、tail_minlw、Yend
        solve(x0, w0, mu, T, t_eval)（scipy DOP853 高精度，原模型）；solve_dde_steps(...)（逐段法＋稠密輸出，獨立核對）
        x_traj(x0, w0, mu, T, num, variant, tau, dt)（給場景：原座標軌道 (t, x, w)）；static_rps(x0, T)（μ = 0、只有 x）
  守恆與體積：Hdot_formula(variant, x, w, xd, wd, m, mu)（命題一）；var_w(x, w)；volume_ratio(x0, w0, mu, ts)
        （變分方程 det = 1 與 (x,w) 座標的比例 ∏x∏w/∏x₀∏w₀）；ensemble_volume(...)（4 維小單體，獨立方法）
        prop1_check(variant, tau, T, dt)（ΔH 與 ∫H' 公式）；small_delay(taus, T, dt, variant)（命題二的比值與曲線）
  回返：recurrence_records(x0, w0, mu, T, dt, t_min, variant, tau)；diversity_bound(Hval, n, mu)
  反例：n4_counterexample(T)（n = 4、μ = 0）；n4_drift_rate()（週期平均的漂移率，獨立方法）；v3_raw_drift(tau, T, method)
  線性：mode_s(n, k)；mode_freqs(n, mu)（nλ = i(−s ± √(s²+μ))）；periods(n, mu)；center_jacobian(n, mu)（數值）
        char_F(L, n, k, mu, tau, variant, beta)（V0..V5 的特徵函數與導數）；char_roots(n, k, mu, tau, variant, re, im)（格點 Newton）
        rightmost(n, mu, tau, variant) → (Re λ = Re Λ/n, Λ, k)；track_root(n, k, mu, taus, branch)（τ → 0 延拓）
        rhp_count_winding(n, k, mu, tau, variant)（輻角原理）；rhp_count_formula(n, mu, tau)（穿越計數公式）；tau_c(n, mu, k)
        crossings(n, k, mu, tau_max)（穿越 τ、ν、方向）；dLdtau_small(n, k, mu)（τ → 0 的 Re dΛ/dτ）
        growth_fit(tau, variant)（中心附近非線性模擬的成長率）；count_param_sets()、count_check()（270 組）
  命運：fate_B_equilibrium(n, mu, k)（環境停在頂點 k 時的內部平衡；n 偶數時不存在）；fate(minlx_tail)（'A'／'B'）
  資料：build(names)（--build [phase ode mui delay horizon spectrum]，存 data\\rps_*.npz，全部約 7 分鐘）；load(name)
        phase：V1 相圖 tail_minlx/tail_minlw (3, 32)（列：X_MID μ=0.1、X_MID μ=0.5、X_EDGE μ=0.1），t、lx/lw/H_tau1、_tau8（每 10 取樣）
        ode：n4_t、n4_minlogw；rec_near、rec_mid（(t, d) 紀錄）；div5_H、div5_minlx、div5_lx0、div5_t
        mui：mus、x0、t、minlx、minlw、H（4 條：X_MUI 同 μ／異質、X_MID 同 μ／異質）
        delay：sd_t、sd_H、sd_law、sd_ratio、sd_taus；v11_t、v11_<V>_lx/_lw/_H；v17_taus、v17_<V>；n5_*
        horizon：taus、tdev、tH1、tsmall、rec0、rec05；spectrum：taus、g_V1/V3/V4/V5、roots_tau1/5/6.5/12/36（Λ，k = 1）
  數字：screen_numbers()（場景與導讀的每一個數字，約 3 秒，有快取）；check()（約 20 秒）
起點：X_MID = (0.5, 0.3, 0.2)（中等，H₀ = 3.836，和研究生圖 13 的 3.84 相同）；X_NEAR（靠近中心）；X_EDGE = (0.95, 0.04, 0.01)
  （貼邊，重現研究生相圖紅線在 12.7–15 的跳躍）；X_MUI = (0.6, 0.25, 0.15)（圖 10）；X4（n = 4 反例）；W_UNI；W_EX（P^w 的例子）。
"""
from __future__ import annotations

import functools
import json
import math
import pathlib
import time

import numpy as np
from scipy import integrate

N3, MU0, BETA0 = 3, 0.1, 3.0
X_MID = np.array([0.5, 0.3, 0.2])
X_NEAR = np.array([0.38, 0.33, 0.29])
X_EDGE = np.array([0.95, 0.04, 0.01])
W_UNI = np.full(3, 1 / 3)
TAU_GRID = np.geomspace(0.25, 40, 32)          # 研究生相圖的 τ 格點（反推：0.25·r^k，r = 160^{1/31}）
DATA = pathlib.Path(__file__).resolve().parent / "data"
VARIANTS = ("V0", "V1", "V2", "V3", "V4", "V5")


# --------------------------------------------------------------------- 收益矩陣與式 (1)
def payoff(n=N3, a=1.0):
    """n 元猜拳：每個物種克制前一個（P_{i,i−1} = +a）、被下一個克制（P_{i,i+1} = −a）。0 起算、指標循環。"""
    P = np.zeros((n, n))
    for i in range(n):
        P[i, (i - 1) % n] += a
        P[i, (i + 1) % n] -= a
    return P


def _mu_vec(mu, n):
    return np.broadcast_to(np.asarray(mu, float), (n,)) if np.ndim(mu) <= 1 else np.asarray(mu, float)


def payoff_w(P, w, mu):
    """P^w_ij = P_ij + μ_i w_i − μ_j w_j（μ 純量時就是論文的 P_ij + μ(w_i − w_j)）。"""
    mw = _mu_vec(mu, len(w)) * np.asarray(w, float)
    return P + mw[:, None] - mw[None, :]


def rhs_xw(x, w, mu=MU0, a=1.0):
    """式 (1)：回傳 (x', w')（原座標，單一狀態）。"""
    x, w = np.asarray(x, float), np.asarray(w, float)
    Pw = payoff_w(payoff(len(x), a), w, mu)
    return x * (Pw @ x), w * (w @ x - x * w.sum())


def D(x):
    return float(-np.sum(np.log(x)))


def H(x, w, mu=MU0):
    return D(x) + mu * D(w)


def H_log(lx, lw, mu=MU0):
    """用 log x、log w 算 H（陣列，最後一軸是物種）。"""
    return -np.sum(lx, axis=-1) - np.mean(mu) * np.sum(lw, axis=-1)


# --------------------------------------------------------------------- Π 與式 (3)(4)
def Pi(x):
    x = np.asarray(x, float)
    return np.log(x[..., :-1] / x[..., -1:])


def _ext(y):
    return np.concatenate([y, np.zeros(y.shape[:-1] + (1,))], axis=-1)


def log_simplex(y):
    """Π⁻¹ 的對數：log x，x = (e^{y_1}, …, e^{y_{n−1}}, 1)/(1 + S)。"""
    u = _ext(np.asarray(y, float))
    m = u.max(axis=-1, keepdims=True)
    return u - (m + np.log(np.exp(u - m).sum(axis=-1, keepdims=True)))


def Pi_inv(y):
    return np.exp(log_simplex(y))


def g_field(Y, n=N3, mu=MU0, a=1.0):
    """式 (3)：y_i' = (Px)_i − (Px)_n + μ_i w_i − μ_n w_n、z_i' = x_n − x_i。Y = (y, z)，形狀 (..., 2(n−1))。"""
    Y = np.asarray(Y, float)
    k = n - 1
    x, w = Pi_inv(Y[..., :k]), Pi_inv(Y[..., k:2 * k])
    sx = a * (np.roll(x, 1, -1) - np.roll(x, -1, -1)) + _mu_vec(mu, n) * w
    return np.concatenate([sx[..., :k] - sx[..., k:], x[..., k:] - x[..., :k]], axis=-1)


def g_jacobian(Y, n=N3, mu=MU0, a=1.0):
    """g 的解析 Jacobian（單一狀態）。∂x_j/∂y_l = x_j(δ_jl − x_l)。"""
    k = n - 1
    x, w = Pi_inv(Y[:k]), Pi_inv(Y[k:2 * k])
    P = payoff(n, a)
    C = P[:k] - P[k]                                    # y' 的 x 係數
    dx = (np.diag(x) - np.outer(x, x))[:, :k]           # ∂x/∂y
    dw = (np.diag(w) - np.outer(w, w))[:, :k]
    muv = _mu_vec(mu, n)
    J = np.zeros((2 * k, 2 * k))
    J[:k, :k] = C @ dx
    J[:k, k:] = (muv[:k, None] * dw[:k]) - muv[k] * dw[k][None, :]
    J[k:, :k] = dx[k][None, :] - dx[:k]
    return J


def divergence_numeric(Y, n=N3, mu=MU0, h=1e-6):
    """中心差分的 ∇·g（和解析 Jacobian 的跡獨立）。"""
    Y = np.asarray(Y, float)
    tot = 0.0
    for j in range(len(Y)):
        e = np.zeros_like(Y); e[j] = h
        tot += (g_field(Y + e, n, mu)[j] - g_field(Y - e, n, mu)[j]) / (2 * h)
    return tot


@functools.lru_cache(maxsize=None)
def divergence_sympy(n):
    """∇·g 的精確化簡（sympy；X_j = e^{y_j}，∂/∂y_j = X_j ∂/∂X_j）。回傳化簡後的式子（應為 0）。"""
    import sympy as sp
    X = sp.symbols(f"X1:{n}", positive=True)
    S = sum(X)
    xs = [Xi / (1 + S) for Xi in X] + [1 / (1 + S)]          # x_1..x_n
    xx = lambda j: xs[(j - 1) % n]                            # 1 起算、循環
    div = 0
    for i in range(1, n):
        yi = xx(1) + xx(i - 1) - xx(n - 1) - xx(i + 1)        # 式 (3) 的 x 部分（μ 項不含 y）
        div += X[i - 1] * sp.diff(yi, X[i - 1])
    return sp.simplify(sp.together(div))


@functools.lru_cache(maxsize=None)
def yprime_sympy(n):
    """核對式 (3)：s_i − s_n（由 P^w 直接算）＝ x_1 + x_{i−1} − x_{n−1} − x_{i+1} + μ(w_i − w_n)，z_i' = x_n − x_i。回傳是否全部成立。"""
    import sympy as sp
    x = sp.symbols(f"x1:{n + 1}", positive=True)
    w = sp.symbols(f"w1:{n + 1}", positive=True)
    mu = sp.Symbol("mu", positive=True)
    P = sp.Matrix(payoff(n).astype(int))
    sub = {x[-1]: 1 - sum(x[:-1]), w[-1]: 1 - sum(w[:-1])}
    s = [sum((P[i, j] + mu * (w[i] - w[j])) * x[j] for j in range(n)) for i in range(n)]
    xc = lambda j: x[(j - 1) % n]
    ok = True
    for i in range(1, n):
        lhs = s[i - 1] - s[n - 1]
        rhs = xc(1) + xc(i - 1) - xc(n - 1) - xc(i + 1) + mu * (w[i - 1] - w[n - 1])
        ok &= sp.expand((lhs - rhs).subs(sub)) == 0
        xw = sum(w[j] * x[j] for j in range(n))
        lw_i = sum(w[j] * (x[j] - x[i - 1]) for j in range(n))       # w_i'/w_i
        lw_n = sum(w[j] * (x[j] - x[n - 1]) for j in range(n))
        ok &= sp.expand((lw_i - lw_n - (x[n - 1] - x[i - 1])).subs(sub)) == 0
    return bool(ok)


# --------------------------------------------------------------------- 批次 RK4（含延遲）
def make_field(variant, n, muv, tau, beta=BETA0, a=1.0):
    """
    對數座標的向量場 f(Y, Yd)（批次，Y 形狀 (B, d)；Yd 是延遲狀態）。共同項在 y_i' = (…)_i − (…)_n 裡抵消，所以省略。
    muv 形狀 (B, n)，tau 形狀 (B, 1)。為了速度用索引代替 np.roll。
    """
    if variant not in VARIANTS:
        raise ValueError(variant)
    k = n - 1
    im, ip = (np.arange(n) - 1) % n, (np.arange(n) + 1) % n
    delayed = variant in ("V1", "V2", "V3", "V4")

    def sm(y):                                              # Π⁻¹（softmax，最後一個分量的 y 是 0）
        u = np.concatenate((y, np.zeros((y.shape[0], 1))), 1)
        u -= u.max(1, keepdims=True)
        e = np.exp(u)
        return e / e.sum(1, keepdims=True), u, e

    def f(Y, Yd):
        x, ux, ex = sm(Y[:, :k])
        w = sm(Y[:, k:2 * k])[0]
        if delayed:
            xd, uxd, exd = sm(Yd[:, :k])
            wd = sm(Yd[:, k:2 * k])[0]
        if variant == "V2":
            rx = a * (x[:, im] - x[:, ip]) + muv * wd
        elif variant == "V3":
            rx = a * (xd[:, im] - xd[:, ip]) + muv * w
        elif variant == "V4":
            mwd = muv * wd
            sd = a * (xd[:, im] - xd[:, ip]) + mwd - np.sum(mwd * xd, 1, keepdims=True)
            rx = (xd / x) * (beta + sd)
        else:
            rx = a * (x[:, im] - x[:, ip]) + muv * w
        if variant == "V1":
            rw = -xd
        elif variant == "V5":
            m = sm(Y[:, 2 * k:])[0]
            rw = -m
            rm = x / m / tau
        else:
            rw = -x
        if variant == "V5":
            return np.concatenate((rx[:, :k] - rx[:, k:], rw[:, :k] - rw[:, k:], rm[:, :k] - rm[:, k:]), 1)
        return np.concatenate((rx[:, :k] - rx[:, k:], rw[:, :k] - rw[:, k:]), 1)
    return f


def _field(variant, Y, Yd, n, muv, tau, beta, a):
    """單次呼叫版（給逐段法用）。"""
    return make_field(variant, n, np.broadcast_to(muv, (Y.shape[0], n)), tau, beta, a)(Y, Yd)


def _bcast(v, B, n):
    v = np.asarray(v, float)
    return np.broadcast_to(v, (B, n)).copy() if v.ndim <= 1 else v


def simulate(variant="V0", n=N3, mu=MU0, tau=0.0, x0=None, w0=None, T=100.0, dt=0.05, beta=BETA0, a=1.0,
             every=None, tail_from=None, hook=None, m0=None):
    """
    批次固定步長 RK4。tau、x0、w0、mu 可以是批次陣列（B 由它們的形狀決定）。延遲項 Y(t−τ) 用三次 Hermite
    （存每一步的狀態與導數），t − τ ≤ 0 用常數歷史。需要 tau ≥ dt（或 tau = 0：那一條就是原模型）。
    every：每隔多少時間取樣一次；tail_from：從這個時間起每步追蹤 min_i log x_i、min_i log w_i 的最小值；
    hook(t, Y, Yd)：每步呼叫（Y、Yd 是目前與延遲的對數座標狀態）。
    """
    x0 = X_MID if x0 is None else x0
    w0 = np.full(n, 1 / n) if w0 is None else w0
    tau = np.atleast_1d(np.asarray(tau, float))
    shapes = [np.asarray(x0).shape[0] if np.ndim(x0) == 2 else 1, np.asarray(w0).shape[0] if np.ndim(w0) == 2 else 1,
              len(tau), np.asarray(mu).shape[0] if np.ndim(mu) == 2 else 1]
    B = max(shapes)
    tau = np.broadcast_to(tau, (B,)).copy()
    X0, W0 = _bcast(x0, B, n), _bcast(w0, B, n)
    muv = _bcast(mu, B, n)
    k = n - 1
    blocks = [Pi(X0), Pi(W0)]
    if variant == "V5":
        blocks.append(Pi(_bcast(X0 if m0 is None else m0, B, n)))
        assert np.all(tau > 0)
    Y = np.concatenate(blocks, axis=1)
    Y0 = Y.copy()
    delayed = variant in ("V1", "V2", "V3", "V4")
    nsteps = int(round(T / dt))
    lag = tau / dt
    if delayed:
        assert np.all((lag >= 1 - 1e-9) | (lag == 0)), "需要 tau ≥ dt 或 tau = 0"
        zero = (lag == 0)[:, None]
        Lb = int(np.ceil(lag.max())) + 3
        bufY = np.zeros((Lb,) + Y.shape); bufF = np.zeros((Lb,) + Y.shape)
        bidx = np.arange(B)
        prep = {}
        for c in (0.0, 0.5, 1.0):                          # q = step + c − lag：θ 與 floor 的位移對每步相同
            off = np.floor(c - lag + 1e-12).astype(int)
            th = (c - lag - off)[:, None]
            prep[c] = (off, (2 * th ** 3 - 3 * th ** 2 + 1, (th ** 3 - 2 * th ** 2 + th) * dt,
                             -2 * th ** 3 + 3 * th ** 2, (th ** 3 - th ** 2) * dt), c - lag)

        def look(step, c, Ystage):
            off, (h00, h10, h01, h11), qoff = prep[c]
            i0 = step + off
            a0, a1 = bufY[i0 % Lb, bidx], bufY[(i0 + 1) % Lb, bidx]
            f0, f1 = bufF[i0 % Lb, bidx], bufF[(i0 + 1) % Lb, bidx]
            Yd = h00 * a0 + h10 * f0 + h01 * a1 + h11 * f1
            Yd = np.where(((step + qoff) <= 1e-12)[:, None], Y0, Yd)
            return np.where(zero, Ystage, Yd)
    else:
        look = None
    f = make_field(variant, n, muv, tau[:, None], beta, a)
    stride = None if every is None else max(1, int(round(every / dt)))
    ts, Ys = [0.0], [Y.copy()]
    tl_x = np.full(B, np.inf); tl_w = np.full(B, np.inf)
    tail_step = None if tail_from is None else int(round(tail_from / dt))
    Yd_next = Y0 if delayed else None
    for step in range(nsteps):
        if delayed:
            Yd0 = Yd_next if not np.any(zero) else np.where(zero, Y, Yd_next)
            k1 = f(Y, Yd0)
            bufY[step % Lb] = Y; bufF[step % Lb] = k1
            Y2 = Y + 0.5 * dt * k1
            Ydh = look(step, 0.5, Y2)
            k2 = f(Y2, Ydh)
            Y3 = Y + 0.5 * dt * k2
            k3 = f(Y3, np.where(zero, Y3, Ydh))
            Y4 = Y + dt * k3
            Yd_next = look(step, 1.0, Y4)
            k4 = f(Y4, Yd_next)
        else:
            k1 = f(Y, None); k2 = f(Y + 0.5 * dt * k1, None); k3 = f(Y + 0.5 * dt * k2, None); k4 = f(Y + dt * k3, None)
            Yd0 = None
        if hook is not None:
            hook(step * dt, Y, Yd0)
        Y = Y + (dt / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
        if tail_step is not None and step + 1 >= tail_step:
            tl_x = np.minimum(tl_x, log_simplex(Y[:, :k]).min(-1))
            tl_w = np.minimum(tl_w, log_simplex(Y[:, k:2 * k]).min(-1))
        if stride is not None and (step + 1) % stride == 0:
            ts.append((step + 1) * dt); Ys.append(Y.copy())
    if hook is not None:
        hook(nsteps * dt, Y, Yd_next if delayed else None)
    if stride is None or nsteps % stride != 0:                # 終點一定在取樣裡
        ts.append(nsteps * dt); Ys.append(Y.copy())
    Ys = np.array(Ys).transpose(1, 0, 2)                    # (B, S, d)
    lx, lw = log_simplex(Ys[..., :k]), log_simplex(Ys[..., k:2 * k])
    Hs = -lx.sum(-1) - muv.mean(-1)[:, None] * lw.sum(-1)
    return dict(t=np.array(ts), Y=Ys, lx=lx, lw=lw, H=Hs,
                tail_minlx=tl_x, tail_minlw=tl_w, Yend=Y, tau=tau)


def solve(x0=X_MID, w0=None, mu=MU0, T=100.0, t_eval=None, rtol=1e-12, atol=1e-12, n=None):
    """原模型 (y, z) 座標的高精度解（scipy DOP853，和 simulate 的 RK4 獨立）。回傳 (t, lx, lw)。"""
    n = len(x0) if n is None else n
    w0 = np.full(n, 1 / n) if w0 is None else w0
    Y0 = np.concatenate([Pi(np.asarray(x0, float)), Pi(np.asarray(w0, float))])
    sol = integrate.solve_ivp(lambda t, Y: g_field(Y, n, mu), (0, T), Y0, method="DOP853", t_eval=t_eval,
                              rtol=rtol, atol=atol)
    k = n - 1
    return sol.t, log_simplex(sol.y[:k].T), log_simplex(sol.y[k:].T)


def solve_dde_steps(variant, x0=X_MID, w0=None, mu=MU0, tau=1.0, T=10.0, beta=BETA0, rtol=1e-11):
    """逐段法（method of steps）：每段長 τ，延遲項取上一段的 DOP853 稠密輸出。和 simulate 的 Hermite-RK4 獨立。回傳 (lx, lw) 在 T。"""
    n = len(x0)
    w0 = np.full(n, 1 / n) if w0 is None else w0
    Y0 = np.concatenate([Pi(np.asarray(x0, float)), Pi(np.asarray(w0, float))])
    muv = _bcast(mu, 1, n)
    pieces = []

    def hist(t):
        if t <= 0:
            return Y0
        for (t0, t1, s) in pieces:
            if t0 - 1e-12 <= t <= t1 + 1e-12:
                return s(t)
        raise RuntimeError(t)

    t0, Y = 0.0, Y0
    while t0 < T - 1e-12:
        t1 = min(t0 + tau, T)
        rhs = lambda t, Yc: _field(variant, Yc[None], hist(t - tau)[None], n, muv, np.array([[tau]]), beta, 1.0)[0]
        sol = integrate.solve_ivp(rhs, (t0, t1), Y, method="DOP853", dense_output=True, rtol=rtol, atol=1e-13)
        pieces.append((t0, t1, sol.sol))
        t0, Y = t1, sol.y[:, -1]
    k = n - 1
    return log_simplex(Y[:k]), log_simplex(Y[k:])


def x_traj(x0=X_MID, w0=None, mu=MU0, T=60.0, num=600, variant="V0", tau=0.0, dt=0.02):
    """給場景：原座標的軌道 (t, x, w)，形狀 (num, n)。"""
    if variant == "V0":
        t, lx, lw = solve(x0, w0, mu, T, np.linspace(0, T, num), rtol=1e-10, atol=1e-10)
        return t, np.exp(lx), np.exp(lw)
    r = simulate(variant, len(x0), mu, tau, x0, w0, T, dt, every=T / (num - 1))
    return r["t"], np.exp(r["lx"][0]), np.exp(r["lw"][0])


def static_rps(x0, T=40.0, num=400, n=None):
    """μ = 0、只有 x 的猜拳（圖 01）：x_i' = x_i (Px)_i。回傳 (t, x)。"""
    n = len(x0) if n is None else n
    t, lx, _ = solve(x0, np.full(n, 1 / n), 0.0, T, np.linspace(0, T, num), rtol=1e-10, atol=1e-10)
    return t, np.exp(lx)


# --------------------------------------------------------------------- 守恆量、命題一、體積
def var_w(x, w):
    """Var_w(x) = Σ w_i x_i² − (Σ w_i x_i)²（w 加權的變異數，≥ 0）。"""
    return np.sum(w * x * x, -1) - np.sum(w * x, -1) ** 2


def Hdot_formula(variant, x, w, xd=None, wd=None, m=None, mu=MU0):
    """命題一：H' 的精確式（V1、V2、V3、V5；V0 是 0）。"""
    n = x.shape[-1]
    if variant == "V0":
        return np.zeros(x.shape[:-1])
    if variant == "V1":
        return mu * n * np.sum(w * (x - xd), -1)
    if variant == "V2":
        return mu * n * np.sum(x * (wd - w), -1)
    if variant == "V3":
        im, ip = (np.arange(n) - 1) % n, (np.arange(n) + 1) % n
        return n * np.sum(x * (xd[..., im] - xd[..., ip]), -1)
    if variant == "V5":
        return mu * n * np.sum(w * (x - m), -1)
    raise ValueError(variant)


def volume_ratio(x0=X_MID, w0=None, mu=MU0, ts=(0, 5, 10, 20, 40), rtol=1e-12):
    """
    Liouville（圖 06）：變分方程 M' = Dg·M 的 det M（(y,z) 座標，應恆為 1），以及 (x,w) 座標的體積比
    ∏x(t)∏w(t)/(∏x₀∏w₀)（det DΠ = 1/∏x_i）。回傳 (ts, detM, ratio_xw)。
    """
    n = len(x0)
    w0 = np.full(n, 1 / n) if w0 is None else w0
    d = 2 * (n - 1)
    Y0 = np.concatenate([Pi(np.asarray(x0, float)), Pi(np.asarray(w0, float))])

    def rhs(t, Z):
        Y, M = Z[:d], Z[d:].reshape(d, d)
        return np.concatenate([g_field(Y, n, mu), (g_jacobian(Y, n, mu) @ M).ravel()])
    sol = integrate.solve_ivp(rhs, (0, max(ts)), np.concatenate([Y0, np.eye(d).ravel()]), method="DOP853",
                              t_eval=np.asarray(ts, float), rtol=rtol, atol=1e-13)
    detM = np.array([np.linalg.det(sol.y[d:, j].reshape(d, d)) for j in range(len(sol.t))])
    lx, lw = log_simplex(sol.y[:n - 1].T), log_simplex(sol.y[n - 1:d].T)
    ratio = np.exp(lx.sum(-1) + lw.sum(-1) - lx[0].sum() - lw[0].sum())
    return sol.t, detM, ratio


def ensemble_volume(x0=X_MID, w0=None, mu=MU0, T=10.0, eps=1e-4, coords="yz"):
    """
    獨立方法：起點周圍 2(n−1) 維小單體（d+1 個頂點）跟著流走，體積比 = |det(邊向量)|_T / |det|_0。
    coords = "yz"（Π 座標，應 ≈ 1）或 "xw"（原座標 x_1..x_{n−1}, w_1..w_{n−1}）。
    """
    n = len(x0)
    w0 = np.full(n, 1 / n) if w0 is None else w0
    d = 2 * (n - 1)
    k = n - 1
    x0, w0 = np.asarray(x0, float), np.asarray(w0, float)
    if coords == "yz":
        base = np.concatenate([Pi(x0), Pi(w0)])
        to_state = from_state = lambda p: p
    else:
        base = np.concatenate([x0[:-1], w0[:-1]])

        def to_state(p):
            xx = np.append(p[:k], 1 - p[:k].sum()); ww = np.append(p[k:], 1 - p[k:].sum())
            return np.concatenate([Pi(xx), Pi(ww)])

        def from_state(Y):
            return np.concatenate([Pi_inv(Y[:k])[:k], Pi_inv(Y[k:])[:k]])
    pts = np.array([base] + [base + eps * e for e in np.eye(d)])
    out = []
    for p in pts:
        sol = integrate.solve_ivp(lambda t, Y: g_field(Y, n, mu), (0, T), to_state(p), method="DOP853",
                                  rtol=1e-12, atol=1e-14)
        out.append(from_state(sol.y[:, -1]))
    out = np.array(out)
    return abs(np.linalg.det(out[1:] - out[0])) / abs(np.linalg.det(pts[1:] - pts[0]))


# --------------------------------------------------------------------- 回返與多樣性下限
def recurrence_records(x0=X_MID, w0=None, mu=MU0, T=2000.0, dt=0.05, t_min=5.0, variant="V0", tau=0.0):
    """
    圖 07／16：在 (x, w) ∈ R^{2n} 裡和起點的距離，每次刷新最小值就記一筆（取相鄰兩步線段上的最近點，避免取樣漏掉）。
    x0 可為 (B, n)（批次）；tau 可為批次。回傳 list（每條一個形狀 (K, 2) 的 (t_k, d_k) 陣列）。
    """
    n = np.asarray(x0).shape[-1]
    w0 = np.full(n, 1 / n) if w0 is None else w0
    X0 = np.atleast_2d(np.asarray(x0, float)); W0 = np.atleast_2d(np.asarray(w0, float))
    B = max(len(X0), len(W0), len(np.atleast_1d(tau)))
    X0, W0 = _bcast(X0 if len(X0) > 1 else X0[0], B, n), _bcast(W0 if len(W0) > 1 else W0[0], B, n)
    a = np.concatenate([X0, W0], 1)
    k = n - 1
    best = np.full(B, np.inf)
    recs = [[] for _ in range(B)]
    prev = [None]

    def hook(t, Y, Yd):
        p = np.concatenate([Pi_inv(Y[:, :k]), Pi_inv(Y[:, k:2 * k])], 1)
        if prev[0] is not None and t > t_min:
            q = prev[0]
            v = p - q
            s = np.clip(np.sum((a - q) * v, 1) / np.maximum(np.sum(v * v, 1), 1e-300), 0, 1)
            dist = np.linalg.norm(q + s[:, None] * v - a, axis=1)
            for b in np.nonzero(dist < best)[0]:
                best[b] = dist[b]; recs[b].append((t, dist[b]))
        prev[0] = p
    simulate(variant, n, mu, tau, X0, W0, T, dt, hook=hook)
    return [np.array(r) for r in recs]


def diversity_bound(Hval, n=N3, mu=MU0):
    """由 H 推出的保證下限：log(1/x_i) ≤ H − (n−1)log(n−1) − μ n log n。回傳 x_i 的下限。"""
    return np.exp(-(np.asarray(Hval) - (n - 1) * math.log(n - 1) - mu * n * math.log(n)))


# --------------------------------------------------------------------- 線性化與特徵根
def mode_s(n, k):
    return math.sin(2 * math.pi * k / n)


def mode_freqs(n=N3, mu=MU0):
    """原模型在中心的特徵值 λ（每個模態 k = 1..n−1 兩個）：nλ = i(−s ± √(s² + μ))。"""
    out = []
    for k in range(1, n):
        s = mode_s(n, k)
        R = math.sqrt(s * s + mu)
        out += [1j * (-s + R) / n, 1j * (-s - R) / n]
    return np.array(out)


def periods(n=N3, mu=MU0):
    """兩個週期（快、慢）：2π/|λ|，k = 1 模態。n = 3、μ = 0.1：10.54、337.0。"""
    s = mode_s(n, 1); R = math.sqrt(s * s + mu)
    return 2 * math.pi * n / (s + R), 2 * math.pi * n / (R - s)


def center_jacobian(n=N3, mu=MU0, h=1e-7):
    """式 (1) 在中心的 Jacobian（座標 x_1..x_{n−1}, w_1..w_{n−1}；中心差分，和閉式獨立）。"""
    k = n - 1
    c = np.full(n, 1 / n)

    def F(v):
        x = np.append(v[:k], 1 - v[:k].sum()); w = np.append(v[k:], 1 - v[k:].sum())
        xp, wp = rhs_xw(x, w, mu)
        return np.concatenate([xp[:k], wp[:k]])
    v0 = np.concatenate([c[:k], c[:k]])
    return np.array([(F(v0 + h * e) - F(v0 - h * e)) / (2 * h) for e in np.eye(2 * k)]).T


def char_F(L, n=N3, k=1, mu=MU0, tau=1.0, variant="V1", beta=BETA0):
    """
    第 k 模態的特徵函數 F(Λ) 與 F'(Λ)（Λ = nλ，e = e^{−Λτ/n}，p = −2i sin(2πk/n)）：
    V0 Λ² − pΛ + μ；V1/V2 Λ² − pΛ + μe；V3 Λ² − peΛ + μ；V4 Λ² − (nβ(e−1) + pe)Λ + μe；V5 (Λ² − pΛ)(1 + Λτ/n) + μ。
    """
    L = np.asarray(L, complex)
    p = -2j * mode_s(n, k)
    e = np.exp(-L * tau / n); de = -tau / n * e
    if variant == "V0":
        return L * L - p * L + mu, 2 * L - p
    if variant in ("V1", "V2"):
        return L * L - p * L + mu * e, 2 * L - p + mu * de
    if variant == "V3":
        return L * L - p * e * L + mu, 2 * L - p * (de * L + e)
    if variant == "V4":
        c = n * beta * (e - 1) + p * e
        return L * L - c * L + mu * e, 2 * L - (n * beta + p) * de * L - c + mu * de
    if variant == "V5":
        q = 1 + L * tau / n
        return (L * L - p * L) * q + mu, (2 * L - p) * q + (L * L - p * L) * tau / n
    raise ValueError(variant)


def char_roots(n=N3, k=1, mu=MU0, tau=1.0, variant="V1", beta=BETA0, re=(-1.0, 2.0), im=(-4.0, 4.0), grid=(31, 61)):
    """盒子裡的特徵根 Λ（依實部由大到小）。V1–V4：格點起點的向量化 Newton；V0、V5 是多項式（np.roots）。"""
    if variant in ("V0", "V5"):
        p = -2j * mode_s(n, k)
        coef = [tau / n, 1 - p * tau / n, -p, mu] if variant == "V5" else [1, -p, mu]
        r = np.roots(coef)
        return r[np.argsort(-r.real)]
    Z = (np.linspace(*re, grid[0])[:, None] + 1j * np.linspace(*im, grid[1])[None, :]).ravel()
    with np.errstate(all="ignore"):
        for _ in range(60):
            F, dF = char_F(Z, n, k, mu, tau, variant, beta)
            Z = Z - F / dF
            Z = np.where(np.isfinite(Z) & (np.abs(Z) < 1e3), Z, 0)
        F, _ = char_F(Z, n, k, mu, tau, variant, beta)
    good = (np.abs(F) < 1e-10) & (Z.real >= re[0] - 0.5) & (Z.real <= re[1] + 0.5) & (np.abs(Z.imag) <= max(map(abs, im)) + 0.5)
    roots = []
    for z in Z[good]:
        if all(abs(z - r) > 1e-7 for r in roots):
            roots.append(z)
    roots = np.array(roots)
    return roots[np.argsort(-roots.real)] if len(roots) else roots


def rightmost(n=N3, mu=MU0, tau=1.0, variant="V1", beta=BETA0):
    """所有模態 k = 1..n−1 的最右根：回傳 (Re λ = Re Λ/n（成長率）, Λ, k)。"""
    best, kb = None, None
    for k in range(1, n):
        box = dict(re=(-0.5, 3.0), im=(-25.0, 25.0), grid=(36, 251)) if variant == "V4" else {}
        r = char_roots(n, k, mu, tau, variant, beta, **box)
        if len(r) and (best is None or r[0].real > best.real):
            best, kb = r[0], k
    return best.real / n, best, kb


def track_root(n=N3, k=1, mu=MU0, taus=(1.0,), branch=-1, variant="V1", beta=BETA0):
    """τ → 0 延拓：從 Λ(0) = i(−s + branch·R) 出發，沿 taus（遞增）用 Newton 追蹤同一個根。回傳 Λ 陣列。"""
    s = mode_s(n, k); R = math.sqrt(s * s + mu)
    L = 1j * (-s + branch * R)
    out = []
    t_prev = 0.0
    for t in taus:
        for sub in np.linspace(t_prev, t, max(2, int(abs(t - t_prev) / 0.01) + 1))[1:]:
            for _ in range(30):
                F, dF = char_F(L, n, k, mu, sub, variant, beta)
                L = L - F / dF
                if abs(F) < 1e-14:
                    break
        out.append(complex(L)); t_prev = t
    return np.array(out)


def rhp_bound(n, k, mu, variant="V1", beta=BETA0, tau=1.0):
    """右半平面根的模上界（|e^{−Λτ/n}| ≤ 1）再加一點餘裕。"""
    s = abs(mode_s(n, k))
    if variant == "V4":
        return 2 * n * beta + 2 * s + math.sqrt(mu) + 1
    if variant == "V5":
        return 2 * s + math.sqrt(mu) + n / max(tau, 1e-9) + 2
    return s + math.sqrt(s * s + mu) + 0.5


def rhp_count_winding(n=N3, k=1, mu=MU0, tau=1.0, variant="V1", beta=BETA0):
    """輻角原理：右半圓盤 {Re Λ ≥ 0, |Λ| ≤ ρ} 邊界上 F 的繞數 = 右半平面的根數（和穿越公式、Newton 獨立）。"""
    rho = rhp_bound(n, k, mu, variant, beta, tau)
    M = int(max(4000, 400 * rho * (1 + tau / n)))
    while True:
        arc = rho * np.exp(1j * np.linspace(-np.pi / 2, np.pi / 2, M))
        axis = 1j * np.linspace(rho, -rho, M)
        F, _ = char_F(np.concatenate([arc, axis[1:]]), n, k, mu, tau, variant, beta)
        ang = np.diff(np.unwrap(np.angle(F)))
        if np.abs(ang).max() < 0.5 or M > 2_000_000:
            break
        M *= 4
    return int(round(ang.sum() / (2 * np.pi)))


def rhp_count_formula(n=N3, mu=MU0, tau=1.0):
    """
    穿越計數公式（V1/V2，模態 k = 1..n−1 加總）。每個 s ≠ 0 的模態（R = √(s²+μ)，r = √(s²−μ)）：
    N_k = 2 + ⌊τ(R+s)/2πn⌋ + ⌊τ(R−s)/2πn⌋ + [μ < s²](⌊τ(s−r)/2πn + ½⌋ − ⌊τ(s+r)/2πn + ½⌋)；s = 0：2 + 2⌊τ√μ/2πn⌋。
    """
    tot = 0
    for k in range(1, n):
        s = abs(mode_s(n, k))
        if s < 1e-12:
            tot += 2 + 2 * math.floor(tau * math.sqrt(mu) / (2 * math.pi * n))
            continue
        R = math.sqrt(s * s + mu)
        Nk = 2 + math.floor(tau * (R + s) / (2 * math.pi * n)) + math.floor(tau * (R - s) / (2 * math.pi * n))
        if mu < s * s:
            r = math.sqrt(s * s - mu)
            Nk += math.floor(tau * (s - r) / (2 * math.pi * n) + 0.5) - math.floor(tau * (s + r) / (2 * math.pi * n) + 0.5)
        tot += Nk
    return tot


def tau_c(n=N3, mu=MU0, k=1):
    """第一次向左穿越 τc = πn/(s + r)，r = √(s² − μ)（μ ≥ s² 時沒有向左穿越，回傳 None）。"""
    s = abs(mode_s(n, k))
    if mu >= s * s:
        return None
    return math.pi * n / (s + math.sqrt(s * s - mu))


def crossings(n=N3, k=1, mu=MU0, tau_max=40.0):
    """
    k 模態（V1/V2）的根穿過虛軸的所有 τ ≤ tau_max：Λ = iν、sin(ντ/n) = 0。
    回傳 list of dict(tau, nu, kind='even'|'odd', direction=±1, dLdtau)；方向由隱函數微分 Re(−F_τ/F_Λ) 數值算出。
    """
    s = mode_s(n, k); R = math.sqrt(s * s + mu)
    cand = [("even", -s + R), ("even", -s - R)]
    if mu < s * s:
        r = math.sqrt(s * s - mu)
        cand += [("odd", -s + r), ("odd", -s - r)]
    out = []
    for kind, nu in cand:
        if abs(nu) < 1e-14:
            continue
        j = 1 if kind == "even" else 0
        while True:
            m = (2 * j if kind == "even" else 2 * j + 1) * (1 if nu > 0 else -1)
            t = m * math.pi * n / nu
            if t > tau_max:
                break
            L = 1j * nu
            e = np.exp(-L * t / n)
            d = -(-mu * L / n * e) / (2 * L + 2j * s - mu * t / n * e)
            out.append(dict(tau=t, nu=nu, kind=kind, direction=int(np.sign(d.real)), dLdtau=complex(d)))
            j += 1
    return sorted(out, key=lambda c: c["tau"])


def dLdtau_small(n=N3, k=1, mu=MU0):
    """τ → 0⁺ 時 Λ± = i(−s ± R) 的 Re dΛ±/dτ = μ(R ∓ s)/(2nR)（兩個都 > 0）。回傳 (Λ₊ 的, Λ₋ 的)。"""
    s = mode_s(n, k); R = math.sqrt(s * s + mu)
    return mu * (R - s) / (2 * n * R), mu * (R + s) / (2 * n * R)


# --------------------------------------------------------------------- 兩種命運
def fate_B_equilibrium(n=N3, mu=MU0, k=0):
    """環境停在頂點 k（w = e_k）時，P^{e_k} x = 0、Σx = 1 的內部平衡（n = 3、k = 0：(1, 1+μ, 1−μ)/3）。"""
    w = np.zeros(n); w[k] = 1
    M = np.vstack([payoff_w(payoff(n), w, mu), np.ones(n)])
    return np.linalg.lstsq(M, np.append(np.zeros(n), 1.0), rcond=None)[0]


def fate(minlx_tail, thresh=-5.0):
    """命運分類：後段 min log x > thresh 為 B（物種留在中間），否則 A（衝向邊界）。"""
    return np.where(np.asarray(minlx_tail) > thresh, "B", "A")


# --------------------------------------------------------------------- 小樣本分析（check 與 build 共用）
X4 = np.array([0.4, 0.15, 0.3, 0.15])           # 研究生的 n = 4、μ = 0 反例起點（w₀ 均勻）
W_EX = np.array([0.5, 0.3, 0.2])                # 畫面上的 P^w 例子


def prop1_check(variant, tau=1.0, T=30.0, dt=0.01, x0=X_MID, mu=MU0):
    """命題一：沿數值解用 Simpson 積分 H' 公式，和 H(T) − H(0) 比。回傳 (ΔH, ∫公式 dt)。"""
    from scipy.integrate import simpson
    n = len(x0); k = n - 1
    vals = []

    def hook(t, Y, Yd):
        x, w = Pi_inv(Y[:, :k]), Pi_inv(Y[:, k:2 * k])
        xd = wd = m = None
        if Yd is not None:
            xd, wd = Pi_inv(Yd[:, :k]), Pi_inv(Yd[:, k:2 * k])
        if variant == "V5":
            m = Pi_inv(Y[:, 2 * k:])
        vals.append(Hdot_formula(variant, x, w, xd, wd, m, mu)[0])
    r = simulate(variant, n, mu, tau, x0, None, T, dt, hook=hook)
    return float(r["H"][0, -1] - r["H"][0, 0]), float(simpson(np.array(vals), dx=dt))


def small_delay(taus=(0.05, 0.1, 0.2, 0.4), T=1000.0, dt=0.01, variant="V2", x0=X_MID, mu=MU0, every=1.0):
    """
    命題二：沿延遲解比較實際 ΔH 與定律 ∫ μnτ Var_w(x) dt（V1 用 G = H − μnτ w·x）。
    回傳 dict(t, H, law（H₀ + 累積定律）, ratio（T 時的 ΔH/Δ定律）)。
    """
    from scipy.integrate import cumulative_trapezoid, simpson
    taus = np.atleast_1d(np.asarray(taus, float))
    n = len(x0)
    r = simulate(variant, n, mu, taus, x0, None, T, dt, every=dt)
    x, w = np.exp(r["lx"]), np.exp(r["lw"])
    v = var_w(x, w)
    law_c = mu * n * taus[:, None] * cumulative_trapezoid(v, dx=dt, initial=0)
    law_T = mu * n * taus * simpson(v, dx=dt, axis=1)
    G = r["H"] - (mu * n * taus[:, None] * np.sum(w * x, -1) if variant == "V1" else 0)
    ratio = (G[:, -1] - G[:, 0]) / law_T
    s = max(1, int(round(every / dt)))
    return dict(t=r["t"][::s], H=r["H"][:, ::s], law=(G[:, :1] + law_c)[:, ::s], ratio=ratio, taus=taus)


def growth_fit(tau=3.0, variant="V1", eps=1e-9, T=700.0, window=(200.0, 700.0), mu=MU0, n=N3, dt=0.05):
    """中心附近的非線性延遲解：log‖(x,w) − 中心‖ 在 window 內的最小平方斜率（和最右根 Re λ 比）。"""
    c = np.full(n, 1 / n)
    x0 = c + eps * np.cos(2 * np.pi * np.arange(n) / n)
    r = simulate(variant, n, mu, tau, x0, c, T, dt, every=1.0)
    dev = np.sqrt(((np.exp(r["lx"][0]) - c) ** 2).sum(-1) + ((np.exp(r["lw"][0]) - c) ** 2).sum(-1))
    sel = (r["t"] >= window[0]) & (r["t"] <= window[1])
    return float(np.polyfit(r["t"][sel], np.log(dev[sel]), 1)[0])


def n4_counterexample(T=4000.0, dt=0.05):
    """n = 4、μ = 0、x₀ = (.4,.15,.3,.15)、w₀ 均勻：D(x) 守恆，但 w 衝向邊界。回傳 (t, 累積 min log w, D(x) 的變動幅度)。"""
    r = simulate("V0", 4, 0.0, 0.0, X4, None, T, dt, every=1.0)
    return r["t"], np.minimum.accumulate(r["lw"][0].min(-1)), float(np.ptp(-r["lx"][0].sum(-1)))


def n4_drift_rate():
    """獨立方法：x 的軌道是週期的（x₁x₃、x₂x₄ 守恆），log(w₁/w₂) 每週期漂移 ⟨x₂⟩ − ⟨x₁⟩。回傳 (週期, ⟨x₁⟩ − ⟨x₂⟩)。"""
    n = 4
    P = payoff(n)

    def rhs(t, Z):
        x = Pi_inv(Z[:3])
        lxdot = P @ x
        return np.concatenate([lxdot[:3] - lxdot[3], x])            # Π 座標＋∫x dt
    y0 = Pi(X4)
    ev = lambda t, Z: Z[0] - y0[0]
    ev.direction = 1.0 if (P @ X4)[0] - (P @ X4)[3] > 0 else -1.0
    sol = integrate.solve_ivp(rhs, (0, 200), np.concatenate([y0, np.zeros(4)]), method="DOP853", rtol=1e-12,
                              atol=1e-14, events=ev)
    te = [t for t in sol.t_events[0] if t > 1e-6]
    Tp = te[0]
    Zp = sol.y_events[0][list(sol.t_events[0]).index(Tp)]
    avg = Zp[3:] / Tp
    return float(Tp), float(avg[0] - avg[1])


def v3_raw_drift(tau=1.0, T=6.0, x0=X_MID, mu=MU0, method="steps"):
    """
    V3 若不扣平均（x_i' = x_i s_i，s = P^w x^τ）：Σx 會離開 1。原座標積分，回傳 max_{t≤T} |Σx − 1|。
    method = "steps"（逐段法＋DOP853 稠密輸出）或 "rk4"（固定步長、歷史線性插值，dt = 1e−3）。
    """
    n = len(x0)
    P = payoff(n)
    w0 = np.full(n, 1 / n)

    def F(z, xd):
        x, w = z[:n], z[n:]
        Pw = payoff_w(P, w, mu)
        return np.concatenate([x * (Pw @ xd), w * (w @ x - x * w.sum())])
    z0 = np.concatenate([x0, w0])
    if method == "steps":
        pieces, t0, z, worst = [], 0.0, z0, 0.0
        hist = lambda t: x0 if t <= 0 else next(s(t)[:n] for (a, b, s) in pieces if a - 1e-12 <= t <= b + 1e-12)
        while t0 < T - 1e-12:
            t1 = min(t0 + tau, T)
            sol = integrate.solve_ivp(lambda t, zz: F(zz, hist(t - tau)), (t0, t1), z, method="DOP853",
                                      dense_output=True, rtol=1e-11, atol=1e-13)
            tt = np.linspace(t0, t1, 200)
            worst = max(worst, np.abs(sol.sol(tt)[:n].sum(0) - 1).max())
            pieces.append((t0, t1, sol.sol)); t0, z = t1, sol.y[:, -1]
        return float(worst)
    dt = 1e-3
    N = int(round(T / dt)); L = int(round(tau / dt))
    Z = np.zeros((N + 1, 2 * n)); Z[0] = z0
    xh = lambda i: x0 if i <= 0 else Z[i, :n]
    for i in range(N):
        xa, xb = xh(i - L), xh(i + 1 - L)
        xm = 0.5 * (xa + xb)
        k1 = F(Z[i], xa); k2 = F(Z[i] + dt / 2 * k1, xm); k3 = F(Z[i] + dt / 2 * k2, xm); k4 = F(Z[i] + dt * k3, xb)
        Z[i + 1] = Z[i] + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return float(np.abs(Z[:, :n].sum(1) - 1).max())


def count_param_sets():
    """穿越計數公式的 270 組參數：n ∈ {3,4,5} × μ ∈ 9 個 × τ ∈ 10 個（避開剛好在穿越點的 τ）。"""
    mus = (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0)
    taus = (0.5, 2.0, 4.0, 6.0, 9.0, 13.0, 18.0, 24.0, 31.0, 39.0)
    return [(n, m, t) for n in (3, 4, 5) for m in mus for t in taus]


def count_check(sets=None):
    """穿越計數公式 vs 輻角原理（全部模態加總）。回傳 (組數, 不相等的組數, 與穿越點的最小距離)。"""
    sets = count_param_sets() if sets is None else sets
    bad, gap = 0, np.inf
    for n, mu, tau in sets:
        w = sum(rhp_count_winding(n, k, mu, tau) for k in range(1, n))
        bad += (w != rhp_count_formula(n, mu, tau))
        for k in range(1, n):
            for c in crossings(n, k, mu, 50.0):
                gap = min(gap, abs(c["tau"] - tau))
    return len(sets), bad, gap


# --------------------------------------------------------------------- 重的模擬（--build → data\rps_*.npz）
def _build_phase():
    """圖 14、15：V1 相圖（3 條 × 32 個 τ，T = 20000），外加 τ = 1、8 的取樣紀錄（圖 13 右、圖 14）。"""
    T, dt = 20000.0, 0.05
    starts = [(X_MID, 0.1), (X_MID, 0.5), (X_EDGE, 0.1)]
    X0 = np.array([s for s, _ in starts for _ in TAU_GRID] + [X_MID, X_MID])
    mu = np.array([m for _, m in starts for _ in TAU_GRID] + [0.1, 0.1])[:, None] * np.ones(3)
    tt = np.concatenate([TAU_GRID] * 3 + [[1.0, 8.0]])
    r = simulate("V1", 3, mu, tt, X0, None, T, dt, every=10.0, tail_from=0.75 * T)
    np.savez_compressed(DATA / "rps_phase.npz", taus=TAU_GRID, T=T, dt=dt,
                        tail_minlx=r["tail_minlx"][:96].reshape(3, 32), tail_minlw=r["tail_minlw"][:96].reshape(3, 32),
                        t=r["t"], lx_tau1=r["lx"][96], lw_tau1=r["lw"][96], H_tau1=r["H"][96],
                        lx_tau8=r["lx"][97], lw_tau8=r["lw"][97], H_tau8=r["H"][97])


def _build_ode():
    """圖 04 反例、圖 07 回返紀錄（T = 20000，研究生 40000）、圖 08 多樣性下限。"""
    t4, mlw4, dD4 = n4_counterexample()
    recs = recurrence_records(np.array([X_NEAR, X_MID]), W_UNI, MU0, T=20000.0, dt=0.05)
    # 圖 08：n = 5、μ = 0.1，起點 x₀ = (1−a)·均勻 + a·(1,0,0,0,0)，a 從 0.1 到 0.97
    n5 = 5
    aa = np.linspace(0.1, 0.97, 14)
    perm = np.array([0.5, 0.2, 0.15, 0.1, 0.05])
    X5 = np.array([(1 - a) * perm + a * np.eye(5)[0] for a in aa])
    X5 = 0.5 * X5 + 0.5 * np.array([(1 - a) * np.full(5, 0.2) + a * np.eye(5)[1] for a in aa])
    r5 = simulate("V0", n5, MU0, 0.0, X5, None, 2000.0, 0.05, every=0.5)
    np.savez_compressed(DATA / "rps_ode.npz", n4_t=t4, n4_minlogw=mlw4, n4_dD=dD4,
                        rec_near=recs[0], rec_mid=recs[1], rec_T=20000.0,
                        div5_H=r5["H"][:, 0], div5_minlx=r5["lx"].min(axis=(1, 2)), div5_t=r5["t"],
                        div5_lx0=r5["lx"][-3], div5_x0=X5)


def _build_delay():
    """圖 11、13、17：延遲版本的中等長度模擬。"""
    out = {}
    sd = small_delay()                                                     # 圖 13 左（V2）
    out.update(sd_t=sd["t"], sd_H=sd["H"], sd_law=sd["law"], sd_ratio=sd["ratio"], sd_taus=sd["taus"])
    sd1 = small_delay(variant="V1", T=200.0)
    out.update(sd1_ratio=sd1["ratio"])
    # 圖 11：五個版本（V0..V5，τ = 1）同一起點，T = 300
    for V in VARIANTS:
        r = simulate(V, 3, MU0, 1.0 if V != "V0" else 0.0, X_MID, None, 300.0, 0.02, every=0.5)
        out[f"v11_{V}_lx"] = r["lx"][0]; out[f"v11_{V}_lw"] = r["lw"][0]; out[f"v11_{V}_H"] = r["H"][0]
    out["v11_t"] = r["t"]
    # 圖 17 左：五種延遲的後段 min log x 對 τ（T = 3000）
    taus17 = np.geomspace(0.5, 14.0, 9)
    for V in ("V1", "V2", "V3", "V4", "V5"):
        r = simulate(V, 3, MU0, taus17, X_MID, None, 3000.0, 0.05, tail_from=2250.0)
        out[f"v17_{V}"] = r["tail_minlx"]
    out["v17_taus"] = taus17
    # 圖 17 右：n = 5、V1，τ 掃描（T = 4000）
    taus5 = np.array([1.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0])
    x5 = np.array([0.3, 0.25, 0.2, 0.15, 0.1])
    r = simulate("V1", 5, MU0, taus5, x5, None, 4000.0, 0.05, every=2.0, tail_from=3000.0)
    out.update(n5_taus=taus5, n5_tail=r["tail_minlx"], n5_t=r["t"], n5_lx_tau1=r["lx"][0], n5_lx_tau30=r["lx"][6], n5_x0=x5)
    np.savez_compressed(DATA / "rps_delay.npz", **out)


X_MUI = np.array([0.6, 0.25, 0.15])            # 圖 10 的起點（X_MID 在 T = 60000 內不下探；這個起點在 t ≈ 4 萬後下探）


def _build_mui():
    """
    圖 10：異質 μ_i（論文 §4）。起點 X_MUI 與 X_MID，各配 μ = (0.5,0.5,0.5) 與 (0.5,0.5,1.5)，T = 60000，dt = 0.2。
    軌道對誤差敏感（混沌），數字只代表這一次積分；看的是「紀錄會不會一直往下」。
    """
    mus = np.array([[0.5, 0.5, 0.5], [0.5, 0.5, 1.5], [0.5, 0.5, 0.5], [0.5, 0.5, 1.5]])
    X0 = np.array([X_MUI, X_MUI, X_MID, X_MID])
    r = simulate("V0", 3, mus, 0.0, X0, None, 60000.0, 0.2, every=20.0)
    mlx = np.minimum.accumulate(r["lx"].min(-1), axis=1); mlw = np.minimum.accumulate(r["lw"].min(-1), axis=1)
    np.savez_compressed(DATA / "rps_mui.npz", mus=mus, x0=X0, t=r["t"], minlx=mlx, minlw=mlw, H=r["H"])


def _build_horizon():
    """
    圖 16：τ = 0 參考＋V1 八個 τ，T = 5000（起點 X_MID）：三個時間尺度——物種路徑 x 和原模型差 0.1、H 增加 1、
    min x < 10⁻⁶——以及 (x, w) 離起點的回返紀錄（t > 200 才開始記，和研究生的圖一樣；τ = 0.5 卡在 0.42）。
    """
    taus16 = np.array([0.0, 0.05, 0.1, 0.2, 0.4, 0.5, 0.8, 1.6, 3.2])
    B = len(taus16)
    t_dev, t_H1, t_small = np.full(B, np.nan), np.full(B, np.nan), np.full(B, np.nan)
    a = np.concatenate([X_MID, W_UNI])
    best = np.full(B, np.inf); recs = [[] for _ in range(B)]
    st = dict(prev=None, H0=None)

    def hook(t, Y, Yd):
        lx, lw = log_simplex(Y[:, :2]), log_simplex(Y[:, 2:4])
        x = np.exp(lx)
        p = np.concatenate([x, np.exp(lw)], 1)
        Hn = -lx.sum(1) - MU0 * lw.sum(1)
        if st["H0"] is None:
            st["H0"] = Hn.copy()
        dev = np.linalg.norm(x - x[0], axis=1)
        for arr, cond in ((t_dev, dev > 0.1), (t_H1, Hn - st["H0"] >= 1), (t_small, lx.min(1) < math.log(1e-6))):
            sel = cond & np.isnan(arr)
            arr[sel] = t
        if st["prev"] is not None and t > 200.0:
            q = st["prev"]; v = p - q
            s_ = np.clip(np.sum((a - q) * v, 1) / np.maximum(np.sum(v * v, 1), 1e-300), 0, 1)
            dist = np.linalg.norm(q + s_[:, None] * v - a, axis=1)
            for b in np.nonzero(dist < best)[0]:
                best[b] = dist[b]; recs[b].append((t, dist[b]))
        st["prev"] = p
    simulate("V1", 3, MU0, taus16, X_MID, None, 5000.0, 0.05, hook=hook)
    np.savez_compressed(DATA / "rps_horizon.npz", taus=taus16, tdev=t_dev, tH1=t_H1, tsmall=t_small,
                        rec0=np.array(recs[0]), rec05=np.array(recs[5]))


def _build_spectrum():
    """圖 12：最右根對 τ（V1..V5），以及幾個 τ 的根（複數平面圖）。"""
    taus = np.geomspace(0.2, 36.0, 70)
    out = dict(taus=taus)
    for V in ("V1", "V3", "V4", "V5"):
        out[f"g_{V}"] = np.array([rightmost(3, MU0, t, V)[0] for t in taus])
    for t in (1.0, 5.0, 6.5, 12.0, 36.0):
        r = char_roots(3, 1, MU0, t, "V1", re=(-0.6, 0.6), im=(-3.5, 3.5), grid=(41, 141))
        out[f"roots_tau{t:g}"] = r
    np.savez_compressed(DATA / "rps_spectrum.npz", **out)


BUILDERS = dict(phase=_build_phase, ode=_build_ode, mui=_build_mui, delay=_build_delay, horizon=_build_horizon,
                spectrum=_build_spectrum)


def build(names=None):
    DATA.mkdir(exist_ok=True)
    for name in (names or BUILDERS):
        t0 = time.time()
        BUILDERS[name]()
        print(f"rps --build {name}：{time.time() - t0:.0f} 秒", flush=True)


@functools.lru_cache(maxsize=None)
def load(name):
    """讀 data\\rps_<name>.npz（phase、ode、mui、delay、horizon、spectrum）；不存在時請先 python utils/rps.py --build。"""
    f = DATA / f"rps_{name}.npz"
    if not f.exists():
        raise FileNotFoundError(f"{f} 不存在：先在 codes\\ 執行 python utils/rps.py --build {name}")
    return dict(np.load(f, allow_pickle=False))


def _jump(taus, tail, thresh=-5.0):
    """相圖曲線第一次從命運 A 跳到命運 B 的 τ 區間（左、右格點）。"""
    fb = np.asarray(tail) > thresh
    j = int(np.argmax(fb))
    return [float(taus[j - 1]), float(taus[j])]


# --------------------------------------------------------------------- 畫面上的數字
@functools.lru_cache(maxsize=None)
def screen_numbers():
    """每一個上畫面或進導讀的數字（n = 3、μ = 0.1、起點 X_MID、w₀ 均勻，除非 key 另註）。需要 data\\rps_*.npz。"""
    N = {}
    n, mu = N3, MU0
    N["n"], N["mu"], N["beta"] = n, mu, BETA0
    N["x_mid"], N["x_near"], N["x_edge"], N["x4"] = X_MID.tolist(), X_NEAR.tolist(), X_EDGE.tolist(), X4.tolist()
    # G01：收益矩陣與狀態維度
    N["P3"] = payoff(3).astype(int).tolist()
    N["w_ex"] = W_EX.tolist()
    N["Pw_ex"] = np.round(payoff_w(payoff(3), W_EX, mu), 2).tolist()      # [[0,−0.98,1.03],[0.98,0,−0.99],[−1.03,0.99,0]]
    N["dim_state"], N["dim_paper"] = 2 * (n - 1), 6                         # 論文 Fig. 1、2 寫 6 維，實際 4 維
    N["center"] = 1 / n
    # G02：Lemma 3.2 與 μ = 0 反例
    N["H0_mid"] = H(X_MID, W_UNI, mu)                                        # 3.836
    N["H_center"] = (1 + mu) * n * math.log(n)                               # 3.625
    N["D_min"] = n * math.log(n)                                             # 3.296
    N["Dx_cap_mid"] = N["H0_mid"] - mu * N["D_min"]                          # 3.507：D(x) ≤ H − μ n log n
    t, lx, lw = solve(X_MID, None, mu, 1000.0, np.linspace(0, 1000, 201))
    Hs = H_log(lx, lw, mu)
    N["H_reldrift_T1000"] = float(np.abs(Hs - Hs[0]).max() / Hs[0])          # < 1e−10
    o = load("ode")
    N["n4_minlogw_T4000"] = float(o["n4_minlogw"][-1])                       # −786.4
    N["n4_dD"] = float(o["n4_dD"])
    N["n4_x1x3"], N["n4_x2x4"] = X4[0] * X4[2], X4[1] * X4[3]                # 0.12、0.0225（守恆）
    N["n4_period"], N["n4_rate"] = n4_drift_rate()                           # 13.72、0.1964
    # G03：Π、∇·g、體積
    ts, detM, ratio = volume_ratio(X_MID, None, mu, (0, 5, 10, 20, 40))
    N["vol_t"] = ts.tolist()
    N["vol_detM_dev"] = float(np.abs(detM - 1).max())
    N["vol_ratio_xw"] = ratio.tolist()                                       # 1、0.810、0.988、0.958、0.905
    # G04：回返與多樣性下限
    N["rec_T"] = float(o["rec_T"])
    N["rec_near_final"] = float(o["rec_near"][-1, 1]); N["rec_mid_final"] = float(o["rec_mid"][-1, 1])
    for key in ("near", "mid"):
        r = o[f"rec_{key}"]
        N[f"rec_{key}_T2000"] = float(r[r[:, 0] <= 2000, 1][-1])
    N["div5_H"] = o["div5_H"].tolist(); N["div5_minlx"] = o["div5_minlx"].tolist()
    N["div5_bound"] = np.log(diversity_bound(o["div5_H"], 5, mu)).tolist()
    N["div5_H_at_1e-6"] = math.log(1e6) + 4 * math.log(4) + mu * 5 * math.log(5)   # 20.17：下限掉到 10⁻⁶ 的 H
    # G05：兩個頻率、異質 μ_i
    pf, ps = periods(n, mu)
    N["period_fast"], N["period_slow"] = pf, ps                              # 10.54、337.0
    N["periods_by_mu"] = {m: list(periods(n, m)) for m in (0.02, 0.1, 0.3, 1.0)}
    N["lam_fast"], N["lam_slow"] = abs(mode_freqs(n, mu)[1].imag), abs(mode_freqs(n, mu)[0].imag)
    mi = load("mui")                                                          # 列：X_MUI 同 μ、X_MUI 異質、X_MID 同 μ、X_MID 異質
    N["mui"] = mi["mus"].tolist(); N["mui_x0"] = mi["x0"].tolist(); N["mui_T"] = float(mi["t"][-1])
    N["mui_minlx_final"] = mi["minlx"][:, -1].tolist(); N["mui_minlw_final"] = mi["minlw"][:, -1].tolist()
    N["mui_minlx_T40000"] = mi["minlx"][:, mi["t"] <= 40000][:, -1].tolist()
    # G06：延遲、命題一、小延遲定律
    d = load("delay")
    N["sd_taus"] = d["sd_taus"].tolist(); N["sd_ratio"] = d["sd_ratio"].tolist()   # 1.00028、1.0010、1.0041、1.0088
    N["sd_H_tau02_T1000"] = float(d["sd_H"][2, -1])                           # 7.28
    N["sd1_ratio"] = d["sd1_ratio"].tolist()
    N["v11_H_T300"] = {V: float(d[f"v11_{V}_H"][-1]) for V in VARIANTS}
    N["v3_raw_drift"] = v3_raw_drift()                                        # 0.644
    N["v5_div"] = -(n - 1)                                                    # 乘以 1/τ（單體座標）
    N["prop1_T20"] = {V: prop1_check(V, 1.0, 20.0, 0.01) for V in ("V1", "V2", "V3", "V5")}   # (ΔH, ∫公式)，τ = 1
    ph = load("phase")
    tt, Hh = ph["t"], ph["H_tau1"]
    c = np.polyfit(tt, Hh ** 2, 1)
    pred = np.polyval(c, tt)
    N["H2_slope_tau1"] = float(c[0])                                          # 0.680
    N["H2_R2_tau1"] = float(1 - ((Hh ** 2 - pred) ** 2).sum() / ((Hh ** 2 - (Hh ** 2).mean()) ** 2).sum())
    N["H_tau1_T20000"] = float(Hh[-1])
    # G07：特徵根
    N["tau_c"] = {0.1: tau_c(3, 0.1), 0.5: tau_c(3, 0.5)}                     # 5.636、6.899
    N["crossings"] = [(c_["tau"], c_["kind"], c_["direction"]) for c_ in crossings(3, 1, mu, 40.0)]
    N["quiet_windows"] = [(tau_c(3, mu), 2 * math.pi * 3 / (math.sqrt(0.75 + mu) + math.sqrt(0.75))),
                          (3 * tau_c(3, mu), 4 * math.pi * 3 / (math.sqrt(0.75 + mu) + math.sqrt(0.75)))]
    N["dLdtau0"] = dLdtau_small(3, 1, mu)                                     # 0.00101、0.0323
    sp_ = load("spectrum")
    N["spec_taus"] = sp_["taus"].tolist()
    for tv in (1.0, 3.0, 6.0, 8.0, 36.0):
        N[f"g_V1_tau{tv:g}"] = rightmost(3, mu, tv, "V1")[0]
    N["g_V3_tau2"] = rightmost(3, mu, 2.0, "V3")[0]
    N["g_V4_tau0.5"] = rightmost(3, mu, 0.5, "V4")[0]
    N["g_V5_tau2"] = rightmost(3, mu, 2.0, "V5")[0]
    N["rhp_k1_tau36"] = rhp_count_winding(3, 1, mu, 36.0)                     # 2
    N["count_sets"] = len(count_param_sets())                                 # 270
    # G08：兩種命運、相圖、時間尺度、穩健性
    N["fateB_eq"] = fate_B_equilibrium(3, mu, 0).tolist()                     # (1, 1.1, 0.9)/3
    N["fateB_minx"] = (1 - mu) / 3; N["log_fateB_minx"] = math.log((1 - mu) / 3)
    N["phase_taus"] = TAU_GRID.tolist(); N["phase_T"] = float(ph["T"])
    N["phase_tail_minlx"] = ph["tail_minlx"].tolist(); N["phase_tail_minlw"] = ph["tail_minlw"].tolist()
    N["jump_mu01"] = _jump(TAU_GRID, ph["tail_minlx"][0]); N["jump_mu05"] = _jump(TAU_GRID, ph["tail_minlx"][1])
    N["jump_edge"] = _jump(TAU_GRID, ph["tail_minlx"][2])
    N["tau1_minlx_T20000"] = float(ph["lx_tau1"].min()); N["tau1_minlw_T20000"] = float(ph["lw_tau1"].min())
    N["tau8_minlx_T20000"] = float(ph["lx_tau8"].min()); N["tau8_minlw_T20000"] = float(ph["lw_tau8"].min())
    N["tau8_minlx_after1000"] = float(ph["lx_tau8"][ph["t"] > 1000].min())
    hz = load("horizon")
    N["h_taus"] = hz["taus"].tolist()
    N["h_tH1"] = hz["tH1"].tolist(); N["h_tdev"] = hz["tdev"].tolist(); N["h_tsmall"] = hz["tsmall"].tolist()
    N["h_tauxtH1"] = (hz["taus"][1:5] * hz["tH1"][1:5]).tolist()             # τ·t_{H+1} ≈ 100（τ = 0.05..0.4）
    N["h_rec0_final"] = float(hz["rec0"][-1, 1]); N["h_rec05_final"] = float(hz["rec05"][-1, 1])
    N["v17_taus"] = d["v17_taus"].tolist()
    N["v17_fates"] = {V: fate(d[f"v17_{V}"]).tolist() for V in ("V1", "V2", "V3", "V4", "V5")}
    N["n5_taus"] = d["n5_taus"].tolist(); N["n5_fates"] = fate(d["n5_tail"]).tolist()
    N["n5_tail"] = d["n5_tail"].tolist()
    return N


# --------------------------------------------------------------------- 自我測試
def _sage():
    sj = pathlib.Path(__file__).resolve().parent / "sage_check" / "rps_sage.json"
    return json.loads(sj.read_text(encoding="utf-8")) if sj.exists() else None


def check():
    t0 = time.time()
    rng = np.random.default_rng(2026)
    # 1. 式 (1) ＝ 式 (3)；解析 Jacobian ＝ 差分；∇·g = 0（數值、sympy 精確）
    for n in (3, 4, 5, 6):
        x, w = rng.dirichlet(np.ones(n)), rng.dirichlet(np.ones(n))
        xp, wp = rhs_xw(x, w, 0.3)
        Y = np.concatenate([Pi(x), Pi(w)])
        g = g_field(Y, n, 0.3)
        assert np.allclose(g[:n - 1], xp[:-1] / x[:-1] - xp[-1] / x[-1], atol=1e-13)
        assert np.allclose(g[n - 1:], wp[:-1] / w[:-1] - wp[-1] / w[-1], atol=1e-13)
        assert abs(xp.sum()) < 1e-14 and abs(wp.sum()) < 1e-14
        J = g_jacobian(Y, n, 0.3)
        Jn = np.array([(g_field(Y + 1e-6 * e, n, 0.3) - g_field(Y - 1e-6 * e, n, 0.3)) / 2e-6 for e in np.eye(len(Y))]).T
        assert np.abs(J - Jn).max() < 1e-8 and abs(np.trace(J)) < 1e-14 and abs(divergence_numeric(Y, n, 0.3)) < 1e-8
        assert divergence_sympy(n) == 0 and yprime_sympy(n)
        mi = rng.uniform(0.2, 2, n)                                         # 異質 μ_i：散度仍為 0
        assert abs(np.trace(g_jacobian(Y, n, mi))) < 1e-14
    # 2. Lemma 3.2：H 守恆（sympy 符號＋數值），兩種積分器一致
    import sympy as sp
    for n in (3, 4, 5):
        xs = list(sp.symbols(f"x1:{n}")); xs.append(1 - sum(xs))
        ws = list(sp.symbols(f"w1:{n}")); ws.append(1 - sum(ws))
        m = sp.Symbol("mu"); P = payoff(n)
        s = [sum((int(P[i, j]) + m * (ws[i] - ws[j])) * xs[j] for j in range(n)) for i in range(n)]
        lw = [sum(ws[j] * (xs[j] - xs[i]) for j in range(n)) for i in range(n)]
        assert sp.expand(-sum(s) - m * sum(lw)) == 0
    N = screen_numbers()
    assert N["H_reldrift_T1000"] < 1e-10 and abs(N["H0_mid"] - 3.836) < 1e-3
    r = simulate("V0", 3, MU0, 0.0, X_MID, None, 100.0, 0.05)
    _, lx, lw = solve(X_MID, None, MU0, 100.0, [100.0])
    assert np.abs(r["lx"][0, -1] - lx[-1]).max() < 1e-6 and np.ptp(r["H"]) < 1e-8
    # 3. μ = 0、n = 4 反例：模擬 −786.4 ＝ 週期平均的漂移率 × T
    assert abs(N["n4_minlogw_T4000"] + 786.4) < 0.05 and N["n4_dD"] < 1e-7
    assert abs(-N["n4_rate"] * 4000 + math.log(0.25) - N["n4_minlogw_T4000"]) < 3.0
    # 4. 體積：變分 det = 1；(x,w) 比例公式 ＝ 小單體（獨立方法）
    assert N["vol_detM_dev"] < 1e-9
    assert abs(ensemble_volume(X_MID, None, MU0, 10.0) - 1) < 2e-3
    assert abs(ensemble_volume(X_MID, None, MU0, 10.0, coords="xw") / N["vol_ratio_xw"][2] - 1) < 2e-3
    # 5. 回返與多樣性下限
    assert N["rec_near_final"] < N["rec_near_T2000"] and N["rec_mid_final"] < N["rec_mid_T2000"]
    assert all(a >= b - 1e-9 for a, b in zip(N["div5_minlx"], N["div5_bound"]))
    assert abs(math.log(diversity_bound(N["div5_H_at_1e-6"], 5, MU0)) - math.log(1e-6)) < 1e-12
    # 6. 線性化：閉式 ＝ 中心 Jacobian 的數值特徵值；週期 10.54、337
    ev = np.sort(np.abs(np.linalg.eigvals(center_jacobian(3, MU0)).imag))
    assert np.allclose(ev, np.sort(np.abs(mode_freqs(3, MU0).imag)), atol=1e-8)
    assert abs(N["period_fast"] - 10.54) < 0.01 and abs(N["period_slow"] - 337.0) < 0.1
    # 7. 延遲積分器：Hermite-RK4 ＝ 逐段法（DOP853）
    for V in ("V1", "V2", "V3", "V4"):
        r = simulate(V, 3, MU0, 1.0, X_MID, None, 10.0, 0.01)
        lx, lw = solve_dde_steps(V, X_MID, None, MU0, 1.0, 10.0)
        assert np.abs(r["lx"][0, -1] - lx).max() < 1e-8 and np.abs(r["lw"][0, -1] - lw).max() < 1e-8, V
    # 8. 命題一：H' 公式積分 ＝ ΔH（四種版本）
    for V in ("V1", "V2", "V3", "V5"):
        dH, integ = prop1_check(V, 1.0, 20.0, 0.01)
        assert abs(dH - integ) < 1e-7 * max(1, abs(dH)), (V, dH, integ)
    # 9. 小延遲定律：比值 → 1，誤差約與 τ 成正比；V3 不扣平均時 Σx 偏離 0.644（兩種算法）
    sd = small_delay((0.1, 0.2), T=100.0, dt=0.01)
    e1, e2 = sd["ratio"] - 1
    assert abs(e1) < abs(e2) < 0.005, sd["ratio"]                       # 誤差隨 τ 變大（長時間約 τ²）
    assert abs(N["sd_ratio"][0] - 1.00028) < 5e-5 and abs(N["sd_ratio"][3] - 1.0088) < 5e-4
    assert abs(v3_raw_drift(method="rk4") - N["v3_raw_drift"]) < 1e-6 and abs(N["v3_raw_drift"] - 0.644) < 1e-3
    assert abs(N["H2_slope_tau1"] - 0.68) < 0.005 and N["H2_R2_tau1"] > 0.9999
    # 10. 特徵根：τc 閉式 ＝ 延拓的根過零；計數公式 ＝ 輻角原理（270 組）；穿越方向；τ → 0 斜率；成長率 ＝ 模擬
    taus = np.linspace(5.5, 5.8, 31)
    Lm = track_root(3, 1, MU0, taus, branch=-1)
    i = int(np.nonzero(Lm.real < 0)[0][0])
    assert taus[i - 1] <= N["tau_c"][0.1] <= taus[i]
    lo, hi = taus[i - 1], taus[i]
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if track_root(3, 1, MU0, [mid], branch=-1)[0].real > 0:
            lo = mid
        else:
            hi = mid
    assert abs(lo - N["tau_c"][0.1]) < 1e-6
    nsets, bad, gap = count_check()
    assert nsets == 270 and bad == 0 and gap > 1e-3
    for nn in (3, 4, 5, 6):
        for k in range(1, nn):
            for mm in (0.05, 0.3, 1.5):
                for c_ in crossings(nn, k, mm, 60.0):
                    s = abs(mode_s(nn, k))
                    want = 1 if c_["kind"] == "even" else (-1 if abs(c_["nu"]) > s else 1)
                    assert c_["direction"] == want
    h = 1e-4
    Lp, Lm2 = track_root(3, 1, MU0, [h], branch=+1)[0], track_root(3, 1, MU0, [h], branch=-1)[0]
    assert abs(Lp.real / h - N["dLdtau0"][0]) < 1e-5 and abs(Lm2.real / h - N["dLdtau0"][1]) < 1e-5
    assert abs(growth_fit(3.0) - N["g_V1_tau3"]) < 2e-5
    assert N["rhp_k1_tau36"] == 2
    for tv in (1.0, 6.5, 12.0):                                   # Newton 找到的右半平面根數 ＝ 輻角原理
        assert np.sum(char_roots(3, 1, MU0, tv, "V1").real > 0) == rhp_count_winding(3, 1, MU0, tv)
    # 11. 兩種命運：命運 B 的 x 貼著 P^{e_k} 的平衡；相圖跳躍在 τc 兩側
    for k in range(3):
        eq = fate_B_equilibrium(3, MU0, k)
        w = np.zeros(3); w[k] = 1
        assert np.allclose(payoff_w(payoff(3), w, MU0) @ eq, 0, atol=1e-14) and abs(eq.min() - 0.3) < 1e-14
    ph = load("phase")
    fb = ph["tail_minlx"][0][TAU_GRID > 6] > -5
    assert abs(ph["tail_minlx"][0][(TAU_GRID > 6) & (TAU_GRID < 10)] - N["log_fateB_minx"]).max() < 0.01
    assert N["jump_mu01"][0] < N["tau_c"][0.1] < N["jump_mu01"][1]
    assert N["jump_mu05"][0] < N["tau_c"][0.5] < N["jump_mu05"][1]
    r = simulate("V1", 3, MU0, [4.04, 7.78], X_MID, None, 1500.0, 0.05, tail_from=1125.0)   # 短的獨立重算
    assert list(fate(r["tail_minlx"])) == ["A", "B"] and fb.any()
    # 11b. 「±1 換成 ±a」（論文 §4）：H 仍守恆
    Y0 = np.concatenate([Pi(X_MID), Pi(W_UNI)])
    sol = integrate.solve_ivp(lambda t, Y: g_field(Y, 3, MU0, a=2.5), (0, 50), Y0, method="DOP853", rtol=1e-12, atol=1e-12)
    Ha = H_log(log_simplex(sol.y[:2].T), log_simplex(sol.y[2:].T), MU0)
    assert np.ptp(Ha) < 1e-9
    # 12. SageMath
    sg = _sage()
    if sg:
        assert all(sg["lemma32"].values()) and all(sg["div_g"].values()) and all(sg["eq3"].values())
        assert all(sg["detPi"].values()) and all(sg["charpoly"].values())
        assert all(all(v.values()) for v in sg["prop1"].values()) and all(sg["varw"].values())
        assert all(all(v.values()) for v in sg["lin_char"].values())
        assert all(sg["dLdtau0"].values()) and sg["tauc"]["F_zero"]
        assert sg["cross_sign"]["all_match"] and sg["cross_sign"]["student_rule"]
        assert abs(sg["eig_mu01"]["period_fast"] - N["period_fast"]) < 1e-10
        assert abs(sg["eig_mu01"]["period_slow"] - N["period_slow"]) < 1e-8
        assert abs(sg["tauc"]["0.1"] - N["tau_c"][0.1]) < 1e-12 and abs(sg["tauc"]["0.5"] - N["tau_c"][0.5]) < 1e-12
        for key, v in sg["roots"].items():
            V, m_, t_ = key.split("_")
            assert abs(rightmost(3, float(m_[2:]), float(t_[3:]), V)[0] - v["max_re_lambda"]) < 1e-10, key
        eq = [float(sp.sympify(c).subs("mu", MU0)) for c in sg["fateB"]["3"]]
        assert np.allclose(eq, N["fateB_eq"], atol=1e-14)
        assert sg["v5div"]["3"] == "-2/tau"
    print(f"rps：式 (1)＝式 (3)、∇·g = 0（數值＋sympy n=3..6）、Lemma 3.2（符號＋數值）、n=4 反例（模擬＝漂移率）、體積（變分＝小單體）、"
          f"週期、延遲積分器（Hermite-RK4＝逐段法）、命題一、小延遲定律、τc（閉式＝延拓）、計數公式（270 組＝輻角原理）、"
          f"穿越方向、成長率、兩種命運"
          f"{'、SageMath 對照（rps_sage.json）' if sg else '（Sage 未對照：找不到 rps_sage.json）'}全部驗證通過（{time.time() - t0:.1f} 秒）")
    return True


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    if "--build" in sys.argv:
        build([a for a in sys.argv[1:] if not a.startswith("-")] or None)
    check()
