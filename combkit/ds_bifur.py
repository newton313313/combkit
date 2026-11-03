# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_bifur.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_bifur.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 7 章 Bifurcation Theory 的數學
（純 Python＋numpy／scipy，不 import manim；sympy 只在 check() 裡用）。
式子、頁碼、參數來源與書上的錯誤見 ref\md\ch07_formulas.md（相對於 C:\mypython\manim\projects\lynch_ds）。

模型物件（ds_species.Model：m.f、m.fs、m.jac、m.eqs、m.box、m.tex（兩行 LaTeX）、m.labels、m.kind(name)；積分一律 DH.safe_orbit(m, z0, t_end, n=…)）
    saddle_node(mu)        式 (7.2)  ẋ = μ − x²、ẏ = −y；eqs：μ > 0 有 A(√μ, 0)、B(−√μ, 0)；μ = 0 有 O；μ < 0 空
    transcritical(mu)      式 (7.3)  ẋ = μx − x²、ẏ = −y；eqs O、P（(μ, 0)）
    pitchfork(mu)          式 (7.4)  ẋ = μx − x³、ẏ = −y；eqs O，μ > 0 再加 A(√μ, 0)、B(−√μ, 0)
    imperfect(mu, h)       ẋ = h + μx − x³、ẏ = −y（非書上）；eqs P0、P1、…（x 由小到大）
    polar_model(G, key, zh, page, tex, box, thdot=-1, params=None, eqs=None)
                           ṙ = r G(r)、θ̇ = thdot 寫成直角座標的 Model（Jacobian 用中心差分）
    hopf(mu)               式 (7.5)  ṙ = r(μ − r²)、θ̇ = −1（順時針）；sub(mu)  ṙ = r(μ + r²)、θ̇ = −1（非書上：截斷的次臨界）
    model15(mu)            式 (7.15)  ṙ = r(μ + r² − r⁴)、θ̇ = −1；model16(mu, c=0.28)  式 (7.16)  ṙ = r(μ − cr⁶ + r⁴ − r²)、θ̇ = −1
    exer8a(mu)、exer8b(mu)  習題 7.8：式 (7.16) 的 c = 0.2；ṙ = r((r − 1)² − μr)、θ̇ = 1
    exer5a(mu)             習題 7.5(a)  ṙ = μr(r + μ)²、θ̇ = 1
    exer9(mu)              習題 7.9（Program 07b）ẋ = y + μx − xy²、ẏ = μy − x − y³（解析 Jacobian）
    snic(gamma)            例 7.4（Program 07c）ẋ = x(1 − r²) − y(1 + γ + x)、ẏ = y(1 − r²) + x(1 + γ + x)；eqs O，−2 ≤ γ ≤ 0 再加 A、B

標準型的枝（BifurcationDiagram 用；都收純量或陣列）
    sn_eqs(mu)、pf_eqs(mu)、tc_eqs(mu) -> list[(x, "stable"|"unstable"|"semistable")]（x 由小到大）
    imperfect_roots(mu, h) -> 同上；imperfect_fold(h) -> (μ_f, x_f)：27h² = 4μ³，x_f = −sgn(h)√(μ_f/3)（**只有這一邊**有折點，另一邊是連續的枝）
    imperfect_branches(h, mu_range=(-1,1), n=400) -> dict(upper=(N,2), stable=(M,2), unstable=(M,2))：(μ, x) 點列；h > 0 時 upper 是連續的枝（整條穩定），
        stable、unstable 是折點後才有的下半支（鞍結對）；h < 0 上下對調
    exer1_rhs(which, x, mu)、exer1_value(which) -> μ_c（1、−1、1）、exer1_branches(which, mu_range=(-4,4), n=400) -> list[(pts, stable)]：習題 7.1 (a)(b)(c)，已更正分岔值

鬼影
    passage_time(mu, L=50)  μ < 0：ẋ = μ − x² 從 L 到 −L 的時間 (2/√|μ|) atan(L/√|μ|)；passage_quad(mu, L) 數值積分（第二種算法）；μ → 0⁻ 趨近 π/√|μ|
    ghost_x(t, mu, x0)      解析解 x(t) = √|μ| tan(atan(x0/√|μ|) − √|μ| t)（μ < 0；到 −∞ 之後回傳 nan）

Hopf
    hopf_eig(mu) -> (μ+i, μ−i)（式 (7.5) 與習題 7.9 相同）；hopf_radius(mu) -> √μ（μ ≤ 0 回傳 0）
    sub_blowup(mu, r0)      ṙ = r(μ + r²) 的爆炸時刻（μ ≠ 0 或 μ = 0 都有公式），r² 用 s：T = ln(1 + μ/s₀)/(2μ)；sub_r(t, mu, r0) 解析解
    sup_r(t, mu, r0)        ṙ = r(μ − r²) 的解析解（第二種算法：和數值積分比）
    exer9_w(theta, mu)      精確環的 w = r⁻²：w(θ) = 1/(2μ) + (sin 2θ − μ cos 2θ)/(2(1 + μ²))（θ 是一般的極角，逆時針為正；μ > 0）
    exer9_r(theta, mu)、exer9_cycle(mu, n=400) -> (n,2)（閉曲線、順時針走，第 0 點在 θ = 0）；exer9_range(mu) -> (rmin, rmax)：1/√(1/(2μ) ± 1/(2√(1 + μ²)))
    exer9_angles(mu) -> dict(rmax=θ, rmin=θ)：r 最大在 θ = ½atan μ − π/4（mod π）、最小在 θ = ½atan μ + π/4（mod π）

正規形
    ex2_series(order=5) -> list[係數]（u̇ 對 u 的展開係數：[0, 5, 0, 10, −15, …]，第 k 個是 uᵏ）；ex2_forward(u) = u + u²、ex2_w_map(w) = w/(1 − w)
    ex2_exact(t, x0)        ẋ = 5x + 5x² 的解析解（令 x = w/(1 − w)，ẇ = 5w）；ex2_rhs_u(u) 精確的 u̇ = (5x + 5x²)/(1 + 2u)
    M_diag(l1, l2)、M_diag3(l1, l2) -> list   式 (7.10) 的對角元素（二次 6 個、三次 8 個）；M_LABELS、M3_LABELS
    resonant(l1, l2, order=2) -> list[int]    對角線為 0 的位置（空＝不共振）
    resonance_solution(t, x0, y0) -> (x, y)   ẋ = x、ẏ = 2y + x² 的解 x = x₀eᵗ、y = (y₀ + x₀²t)e²ᵗ；resonance_model() -> Model
    ex3_form(b, v0, t)                        例 7.3 正規形的中心方向 v̇ = bv²：v(t) = v0/(1 − b v0 t)

遲滯
    rdot15(r, mu)、rdot16(r, mu, c=0.28)      ṙ；mu_of_s15(s) = s² − s、mu_of_s16(s, c) = cs³ − s² + s（s = r²，環在 μ = μ(s) 上）
    branches15(mu) -> dict(stable=r 或 None, unstable=r 或 None)   μ ≥ −¼ 才有大環；−¼ ≤ μ < 0 才有小的不穩定環
    cycles16(mu, c=0.28) -> list[(r, stable)]  r 由小到大（r > 0 的環）；folds(c) -> dict(mu_low, r_low, mu_high, r_high)（c < ⅓：μ_high 是小環消失、μ_low 是大環消失）
    fold15() -> (μ_S, r)  (−¼, 0.7071)；curve16(c, s_max=4, n=600) -> dict(stable=[(N,2)…], unstable=[…])  (μ, r) 點列（由 μ(s) 參數化，給 BifurcationDiagram）
    curve15(mu_max=0.5, n=400) -> dict(stable, unstable)   同上
    fish(x, h)              習題 7.3  ẋ = x(1 − x/5) − hx/(0.2 + x)
    fish_roots(h) -> dict(A, B, O_slope)  A, B = 2.4 ± √(6.76 − 5h)（無實根時 None）；fish_time(h, x0=2.4, x1=0.01)  x0 掉到 x1 的時間（積分）
    fish_eqs(h) -> list[(x, kind)]  x ≥ 0 的平衡點與穩定性（已更正書上的解答）
    sweep(g, values, x0, floor=1e-3, hold=400.0, jump=None) -> dict(values, x, jumps, path)
        **準靜態掃描**：g(x, p) 是右邊，參數一格一格走，每格積分 hold 時間（起點與終點都不低於 floor）。jumps = [(p, x前, x後)]（|Δx| > jump，預設 x 全距的 ¼）。
        path (N,2)：逐格的 (p, x)，跳點多一個轉折 (p, x前)，HysteresisPath 用。**遲滯環一律用這個，不要連續掃**（plan_ch07 §0）
    hyst15() -> dict(up=…, down=…)  式 (7.15)，Δμ = 0.01、floor 1e-3、hold 400；hyst16(c) 同上（c = 0.28 或 0.2）；hyst_fish() -> dict(up, down)  Δh = 0.01、hold 1500；都有快取

SNIC（例 7.4）
    theta_dot(th, gamma, r=1)  θ̇ = 1 + γ + r cos θ；snic_points(gamma) -> dict("O", 另有 "A"、"B")；snic_thetas(gamma) -> (θ_A, θ_B) 或 None，θ_A = +acos(−1 − γ)（穩定）、θ_B = −θ_A（鞍點）
    snic_J(gamma, which) -> 2×2   (r, θ) 座標的 J（"A"、"B"）；snic_J_xy(gamma, which)  直角座標 Jacobian（"O"、"A"、"B"）；snic_trace_det(gamma, which) -> (T, D)
    snic_period(gamma)  2π/√(γ(γ + 2))；snic_period_ode(gamma)  數值（第二種算法）；snic_fraction(gamma, w=0.5)  θ 落在 π ± w 的時間比例（γ > 0）
    snic_theta(t, gamma, th0=0.0)  圓上的角度 θ(t)（數值，連續累加）；snic_branches(n=300) -> dict(A=(N,2), B=(N,2))  (γ, θ) 點列（圖 7.12 的 S 形）

給場景的數字
    card_values(*parts) -> dict    不給 parts 就全算（約 20 秒）；parts：sn、lv、tc、pf、imperfect、exer1、hopf、exer9、sub、normal、b15、b16、exer8、fish、snic、table；
                 場景的 check_math() 只取自己要的 part（例 V = DB.card_values("sn")["sn"]）；process 內有快取
    verify_book_text(md_dir=None)  書上錯誤的原文核對（讀 ref\md；找不到資料夾回傳 None）

check()：plan_ch07 §0 表的每個數字、書上錯誤 1–6、8、9（另加 7、10，11、12 核對原文）、Jacobian（sympy 與差分）、週期（公式與積分）、四個跳點（Δ = 0.01、floor 1e-3、容許 2 格）、
習題 7.9 精確環的相位與不完美乾草叉的枝（積分驗證）；`python utils/ds_bifur.py` 印出「ds_bifur 全部驗證通過」。
"""
import math
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

try:                                    # lynch_ds：codes/utils/ds_bifur.py；combkit：combkit/ds_bifur.py
    from . import ds_core as C
    from . import ds_hamilton as DH
    from . import ds_species as SP
except ImportError:
    try:
        from .. import ds_core as C  # type: ignore
        from .. import ds_hamilton as DH  # type: ignore
        from .. import ds_species as SP  # type: ignore
    except (ImportError, ValueError):   # 直接執行 python utils/ds_bifur.py
        import ds_core as C  # type: ignore
        import ds_hamilton as DH  # type: ignore
        import ds_species as SP  # type: ignore

Model = SP.Model
PI = math.pi
SQ2 = math.sqrt(2.0)


def _x_model(key, zh, page, tex, fx, dfx, mu, eqs, box=((-2.0, 2.0), (-2.0, 2.0))):
    """ẋ = fx(x)、ẏ = −y 的不耦合系統。"""
    def fs(x, y):
        return fx(x), -y

    def jac(x, y):
        return [[dfx(x), 0.0], [0.0, -1.0]]

    return Model(key, zh, page, tex, fs, jac, eqs, box, dict(mu=mu))


def saddle_node(mu):
    eq = {}
    if mu > 0:
        s = math.sqrt(mu)
        eq = {"A": (s, 0.0), "B": (-s, 0.0)}
    elif mu == 0:
        eq = {"O": (0.0, 0.0)}
    return _x_model("7.2", "鞍結分岔", 165, r"\dot x=\mu-x^2,\quad \dot y=-y", lambda x: mu - x * x, lambda x: -2.0 * x, mu, eq)


def transcritical(mu):
    eq = {"O": (0.0, 0.0)}
    if mu != 0:
        eq["P"] = (float(mu), 0.0)
    return _x_model("7.3", "跨臨界分岔", 167, r"\dot x=\mu x-x^2,\quad \dot y=-y", lambda x: mu * x - x * x, lambda x: mu - 2.0 * x, mu, eq)


def pitchfork(mu):
    eq = {"O": (0.0, 0.0)}
    if mu > 0:
        s = math.sqrt(mu)
        eq.update(A=(s, 0.0), B=(-s, 0.0))
    return _x_model("7.4", "乾草叉分岔", 168, r"\dot x=\mu x-x^3,\quad \dot y=-y", lambda x: mu * x - x ** 3, lambda x: mu - 3.0 * x * x, mu, eq)


def imperfect(mu, h):
    eq = {f"P{k}": (x, 0.0) for k, (x, _) in enumerate(imperfect_roots(mu, h))}
    m = _x_model("imperfect", "不完美的乾草叉", None, r"\dot x=h+\mu x-x^3,\quad \dot y=-y", lambda x: h + mu * x - x ** 3, lambda x: mu - 3.0 * x * x, mu, eq)
    m.params["h"] = h
    return m


def polar_model(G, key, zh, page, tex, box=((-2.0, 2.0), (-2.0, 2.0)), thdot=-1.0, params=None, eqs=None):
    """ṙ = r G(r)、θ̇ = thdot（常數）。G 要能吃陣列；原點的 Jacobian 是 [[G(0), −thdot], [thdot, G(0)]]。"""
    def fs(x, y):
        g = G(np.hypot(x, y))
        return x * g - thdot * y, y * g + thdot * x

    def jac(x, y):
        h = 1e-6
        a = np.array(fs(x + h, y)) - np.array(fs(x - h, y))
        b = np.array(fs(x, y + h)) - np.array(fs(x, y - h))
        return [[a[0] / (2 * h), b[0] / (2 * h)], [a[1] / (2 * h), b[1] / (2 * h)]]

    return Model(key, zh, page, tex, fs, jac, eqs or {"O": (0.0, 0.0)}, box, params or {})


def hopf(mu):
    return polar_model(lambda r: mu - r * r, "7.5", "Hopf 分岔", 170, r"\dot r=r(\mu-r^2),\quad \dot\theta=-1", params=dict(mu=mu))


def sub(mu):
    return polar_model(lambda r: mu + r * r, "sub", "截斷的次臨界 Hopf", None, r"\dot r=r(\mu+r^2),\quad \dot\theta=-1", params=dict(mu=mu))


def model15(mu):
    return polar_model(lambda r: mu + r * r - r ** 4, "7.15", "大振幅環", 175, r"\dot r=r(\mu+r^2-r^4),\quad \dot\theta=-1", params=dict(mu=mu))


def model16(mu, c=0.28):
    return polar_model(lambda r: mu - c * r ** 6 + r ** 4 - r * r, "7.16", "兩個折點", 176, rf"\dot r=r(\mu-{c}r^6+r^4-r^2),\quad \dot\theta=-1", params=dict(mu=mu, c=c))


def exer8a(mu):
    return model16(mu, 0.2)


def exer8b(mu):
    return polar_model(lambda r: (r - 1.0) ** 2 - mu * r, "7.8b", "摺疊分岔", 182, r"\dot r=r\big((r-1)^2-\mu r\big),\quad \dot\theta=1", thdot=1.0, params=dict(mu=mu))


def exer5a(mu):
    return polar_model(lambda r: mu * (r + mu) ** 2, "7.5a", "習題 7.5(a)", 181, r"\dot r=\mu r(r+\mu)^2,\quad \dot\theta=1", thdot=1.0, params=dict(mu=mu))


def exer9(mu):
    def fs(x, y):
        return y + mu * x - x * y * y, mu * y - x - y ** 3

    def jac(x, y):
        return [[mu - y * y, 1.0 - 2.0 * x * y], [-1.0, mu - 3.0 * y * y]]

    return Model("7.9", "習題 7.9", 182, r"\dot x=y+\mu x-xy^2,\quad \dot y=\mu y-x-y^3", fs, jac, {"O": (0.0, 0.0)}, ((-3.0, 3.0), (-3.0, 3.0)), dict(mu=mu))


def snic(gamma):
    def fs(x, y):
        q = 1.0 - x * x - y * y
        w = 1.0 + gamma + x
        return x * q - y * w, y * q + x * w

    def jac(x, y):
        q = 1.0 - x * x - y * y
        w = 1.0 + gamma + x
        return [[q - 2 * x * x - y, -2 * x * y - w], [-2 * x * y + w + x, q - 2 * y * y]]

    return Model("7.ex4", "例 7.4（SNIC）", 177, r"\dot r=r(1-r^2),\quad \dot\theta=1+\gamma+r\cos\theta", fs, jac, snic_points(gamma), ((-1.6, 1.6), (-1.6, 1.6)), dict(gamma=gamma))


# ============================================================ 標準型的枝
def _kind1(slope, tol=1e-12):
    if slope < -tol:
        return "stable"
    if slope > tol:
        return "unstable"
    return "semistable"


def sn_eqs(mu):
    if mu < 0:
        return []
    if mu == 0:
        return [(0.0, "semistable")]
    s = math.sqrt(mu)
    return [(-s, "unstable"), (s, "stable")]


def tc_eqs(mu):
    if mu == 0:
        return [(0.0, "semistable")]
    a = [(0.0, _kind1(mu)), (float(mu), _kind1(-mu))]
    return sorted(a)


def pf_eqs(mu):
    if mu <= 0:
        return [(0.0, "stable")]
    s = math.sqrt(mu)
    return [(-s, "stable"), (0.0, "unstable"), (s, "stable")]


def imperfect_roots(mu, h):
    r = np.roots([1.0, 0.0, -float(mu), -float(h)])
    xs = sorted(float(z.real) for z in r if abs(z.imag) < 1e-9)
    return [(x, _kind1(mu - 3.0 * x * x, 1e-9)) for x in xs]


def imperfect_fold(h):
    """27h² = 4μ³；折點只在一邊（h > 0 時 x_f < 0）。"""
    mu = (27.0 * h * h / 4.0) ** (1.0 / 3.0)
    return mu, -math.copysign(math.sqrt(mu / 3.0), h)


def imperfect_branches(h, mu_range=(-1.0, 1.0), n=400):
    """(μ, x) 點列：upper 連續的枝；stable、unstable 是鞍結對。用 x 參數化：μ = x² − h/x。"""
    sgn = math.copysign(1.0, h)
    muf, xf = imperfect_fold(h)
    lo, hi = mu_range
    xs = sgn * np.linspace(1e-4, 1.0, 4001) ** 2 * (math.sqrt(max(hi, 0.0) + 2.0) + 1.5)
    up = np.column_stack([xs * xs - h / xs, xs])
    up = up[(up[:, 0] >= lo) & (up[:, 0] <= hi)]
    up = up[np.argsort(up[:, 0])]
    k = np.linspace(0, len(up) - 1, min(n, len(up))).astype(int)
    # 鞍結對：從折點往外，x 由 xf 往 −∞（穩定）、往 0（不穩定）
    a = xf * (1.0 + np.linspace(0, 1, n) ** 2 * (math.sqrt(hi + 2.0) / abs(xf)))
    b = xf * (1.0 - np.linspace(0, 1, n) ** 2 * (1.0 - 1e-3))
    st = np.column_stack([a * a - h / a, a])
    un = np.column_stack([b * b - h / b, b])
    st = st[st[:, 0] <= hi]
    un = un[un[:, 0] <= hi]
    return dict(upper=up[k], stable=st, unstable=un, fold=(muf, xf))


def exer1_rhs(which, x, mu):
    if which == "a":
        return mu - x - np.exp(-x)
    if which == "b":
        return x * (mu + np.exp(x))
    if which == "c":
        return x - mu * x / (1.0 + x * x)
    raise KeyError(which)


EXER1_TEX = {"a": r"\dot x=\mu-x-e^{-x}", "b": r"\dot x=x(\mu+e^x)", "c": r"\dot x=x-\frac{\mu x}{1+x^2}"}
EXER1_TYPE = {"a": "鞍結", "b": "跨臨界", "c": "次臨界乾草叉"}


def exer1_value(which):
    return {"a": 1.0, "b": -1.0, "c": 1.0}[which]


def exer1_branches(which, mu_range=(-4.0, 4.0), n=400):
    """list[(pts (N,2)：(μ, x), stable)]。"""
    lo, hi = mu_range
    out = []

    def keep(mu, x):
        k = (mu >= lo) & (mu <= hi)
        return np.column_stack([mu[k], x[k]])

    if which == "a":
        for xs, st in ((np.linspace(0, 6, n), True), (np.linspace(0, -3, n), False)):
            out.append((keep(xs + np.exp(-xs), xs), st))
    elif which == "b":
        mu0 = np.linspace(lo, min(-1.0, hi), n)
        mu1 = np.linspace(-1.0, hi, n)
        out.append((np.column_stack([mu0, 0 * mu0]), True))
        out.append((np.column_stack([mu1, 0 * mu1]), False))
        xa = np.linspace(0, 3.0, n)                     # x > 0：μ < −1，不穩定
        xb = np.linspace(0, -6.0, n)                    # x < 0：−1 < μ < 0，穩定
        out.append((keep(-np.exp(xa), xa), False))
        out.append((keep(-np.exp(xb), xb), True))
    elif which == "c":
        mu0 = np.linspace(lo, min(1.0, hi), n)
        mu1 = np.linspace(1.0, hi, n)
        out.append((np.column_stack([mu0, 0 * mu0]), False))
        out.append((np.column_stack([mu1, 0 * mu1]), True))
        xs = np.linspace(0, 4, n)
        for sg in (1.0, -1.0):
            out.append((keep(1.0 + xs * xs, sg * xs), False))
    else:
        raise KeyError(which)
    return out


# ============================================================ 鬼影
def passage_time(mu, L=50.0):
    q = math.sqrt(-mu)
    return 2.0 / q * math.atan(L / q)


def passage_quad(mu, L=50.0):
    v, _ = quad(lambda x: 1.0 / (x * x - mu), -L, L, points=(0.0,), limit=400)
    return v


def ghost_x(t, mu, x0):
    q = math.sqrt(-mu)
    a = np.arctan(x0 / q) - q * np.asarray(t, float)
    out = q * np.tan(a)
    return np.where(a > -PI / 2, out, np.nan)


# ============================================================ Hopf
def hopf_eig(mu):
    return complex(mu, 1.0), complex(mu, -1.0)


def hopf_radius(mu):
    return math.sqrt(mu) if mu > 0 else 0.0


def sub_blowup(mu, r0):
    s0 = r0 * r0
    if mu == 0:
        return 1.0 / (2.0 * s0)
    return math.log(1.0 + mu / s0) / (2.0 * mu)


def sub_r(t, mu, r0):
    """ṡ = 2s(μ + s)：s/(s + μ) = s₀/(s₀ + μ) e^{2μt}；μ ≠ 0。"""
    s0 = r0 * r0
    q = s0 / (s0 + mu) * np.exp(2.0 * mu * np.asarray(t, float))
    return np.sqrt(mu * q / (1.0 - q))


def sup_r(t, mu, r0):
    """ṡ = 2s(μ − s)：s = μ/(1 + (μ/s₀ − 1) e^{−2μt})；μ ≠ 0。"""
    s0 = r0 * r0
    return np.sqrt(mu / (1.0 + (mu / s0 - 1.0) * np.exp(-2.0 * mu * np.asarray(t, float))))


def exer9_w(theta, mu):
    """r⁻² 在環上的精確值。推導：ṙ = r(μ − r² sin²θ)、θ̇ = −1 ⇒ dw/dθ = 2μw − 1 + cos 2θ；代 w = a + b cos 2θ + c sin 2θ：
    a = 1/(2μ)、2c = 2μb + 1、−2b = 2μc ⇒ b = −μ/(2(1 + μ²))、c = 1/(2(1 + μ²))。"""
    d = 2.0 * (1.0 + mu * mu)
    return 1.0 / (2.0 * mu) + (np.sin(2.0 * theta) - mu * np.cos(2.0 * theta)) / d


def exer9_r(theta, mu):
    return 1.0 / np.sqrt(exer9_w(theta, mu))


def exer9_cycle(mu, n=400):
    th = np.linspace(0.0, -2.0 * PI, n)
    r = exer9_r(th, mu)
    return np.column_stack([r * np.cos(th), r * np.sin(th)])


def exer9_range(mu):
    a, b = 1.0 / (2.0 * mu), 1.0 / (2.0 * math.sqrt(1.0 + mu * mu))
    return 1.0 / math.sqrt(a + b), 1.0 / math.sqrt(a - b)


def exer9_angles(mu):
    p = 0.5 * math.atan(mu)
    return dict(rmax=p - PI / 4, rmin=p + PI / 4)


# ============================================================ 正規形
def ex2_forward(u):
    return u + u * u


def ex2_w_map(w):
    return w / (1.0 - w)


def ex2_rhs_u(u):
    x = u + u * u
    return (5.0 * x + 5.0 * x * x) / (1.0 + 2.0 * u)


def ex2_series(order=5):
    import sympy as sp
    u = sp.symbols("u")
    x = u + u ** 2
    e = sp.series((5 * x + 5 * x ** 2) / (1 + 2 * u), u, 0, order + 1).removeO()
    p = sp.Poly(e, u)
    return [int(p.coeff_monomial(u ** k)) for k in range(order + 1)]


def ex2_exact(t, x0):
    w0 = x0 / (1.0 + x0)
    w = w0 * np.exp(5.0 * np.asarray(t, float))
    return w / (1.0 - w)


M_LABELS = ("f_{20}", "f_{11}", "f_{02}", "g_{20}", "g_{11}", "g_{02}")
M3_LABELS = ("f_{30}", "f_{21}", "f_{12}", "f_{03}", "g_{30}", "g_{21}", "g_{12}", "g_{03}")


def M_diag(l1, l2):
    return [l1, l2, 2 * l2 - l1, 2 * l1 - l2, l1, l2]


def M_diag3(l1, l2):
    return [2 * l1, l1 + l2, 2 * l2, 3 * l2 - l1, 3 * l1 - l2, 2 * l1, l1 + l2, 2 * l2]


def resonant(l1, l2, order=2):
    d = M_diag(l1, l2) if order == 2 else M_diag3(l1, l2)
    return [k for k, v in enumerate(d) if abs(v) < 1e-12]


def resonance_solution(t, x0, y0):
    t = np.asarray(t, float)
    return x0 * np.exp(t), (y0 + x0 * x0 * t) * np.exp(2.0 * t)


def resonance_model():
    return Model("res", "共振", None, r"\dot x=x,\quad \dot y=2y+x^2", lambda x, y: (x, 2.0 * y + x * x), lambda x, y: [[1.0, 0.0], [2.0 * x, 2.0]], {"O": (0.0, 0.0)}, ((-2.0, 2.0), (-2.0, 2.0)), {})


def ex3_form(b, v0, t):
    """例 7.3 正規形中心方向的解：v̇ = bv²（有限時間爆炸在 t = 1/(b v0)）。"""
    return v0 / (1.0 - b * v0 * np.asarray(t, float))


# ============================================================ 遲滯
def rdot15(r, mu):
    return r * (mu + r * r - r ** 4)


def rdot16(r, mu, c=0.28):
    return r * (mu - c * r ** 6 + r ** 4 - r * r)


def mu_of_s15(s):
    return s * s - s


def mu_of_s16(s, c=0.28):
    return c * s ** 3 - s * s + s


def branches15(mu):
    if mu < -0.25:
        return dict(stable=None, unstable=None)
    q = math.sqrt(1.0 + 4.0 * mu)
    big = math.sqrt((1.0 + q) / 2.0)
    small = math.sqrt((1.0 - q) / 2.0) if -0.25 <= mu < 0 else None
    return dict(stable=big, unstable=small)


def fold15():
    return -0.25, math.sqrt(0.5)


def cycles16(mu, c=0.28):
    r = np.roots([c, -1.0, 1.0, -float(mu)])
    out = []
    for z in sorted(r, key=lambda z: z.real):
        if abs(z.imag) < 1e-9 and z.real > 0:
            s = float(z.real)
            out.append((math.sqrt(s), 3.0 * c * s * s - 2.0 * s + 1.0 > 0))
    return out


def folds(c):
    """c < ⅓ 時 μ(s) = cs³ − s² + s 的兩個折點：小 s 的是 μ_high（小環消失）、大 s 的是 μ_low（大環消失）。"""
    q = math.sqrt(1.0 - 3.0 * c)
    s1, s2 = (1.0 - q) / (3.0 * c), (1.0 + q) / (3.0 * c)
    return dict(mu_high=mu_of_s16(s1, c), r_high=math.sqrt(s1), mu_low=mu_of_s16(s2, c), r_low=math.sqrt(s2))


def curve16(c, s_max=4.0, n=600):
    q = math.sqrt(1.0 - 3.0 * c)
    s1, s2 = (1.0 - q) / (3.0 * c), (1.0 + q) / (3.0 * c)

    def piece(a, b):
        s = np.linspace(a, b, n)
        return np.column_stack([mu_of_s16(s, c), np.sqrt(s)])

    return dict(stable=[piece(0.0, s1), piece(s2, s_max)], unstable=[piece(s1, s2)])


def curve15(mu_max=0.5, n=400):
    smax = (1.0 + math.sqrt(1.0 + 4.0 * mu_max)) / 2.0
    a = np.linspace(0.5, smax, n)
    b = np.linspace(0.5, 0.0, n)
    return dict(stable=np.column_stack([mu_of_s15(a), np.sqrt(a)]), unstable=np.column_stack([mu_of_s15(b), np.sqrt(b)]))


def fish(x, h):
    return x * (1.0 - x / 5.0) - h * x / (0.2 + x)


def fish_roots(h):
    d = 6.76 - 5.0 * h
    s = 1.0 - 5.0 * h
    if d < -1e-12:
        return dict(A=None, B=None, O_slope=s)
    q = math.sqrt(max(d, 0.0))
    return dict(A=2.4 + q, B=2.4 - q, O_slope=s)


def _fish_slope(x, h):
    return 1.0 - 2.0 * x / 5.0 - 0.2 * h / (0.2 + x) ** 2


def fish_eqs(h):
    """x ≥ 0 的平衡點 [(x, kind)]。h < 0.2：O 不穩定、只有 A；0.2 < h < 1.352：O 穩定、B 不穩定、A 穩定；h > 1.352：只有 O 穩定。"""
    out = [(0.0, _kind1(_fish_slope(0.0, h)))]
    v = fish_roots(h)
    for k in ("B", "A"):
        if v[k] is not None and v[k] > 1e-12:
            out.append((v[k], _kind1(_fish_slope(v[k], h), 1e-9)))
    return out


def fish_time(h, x0=2.4, x1=0.01):
    v, _ = quad(lambda x: 1.0 / fish(x, h), x0, x1, limit=800, points=(2.4,) if x1 < 2.4 < x0 else None)
    return v


def sweep(g, values, x0, floor=1e-3, hold=400.0, jump=None):
    """準靜態：每格積分 hold，起點與終點都不低於 floor；回傳 dict(values, x, jumps, path)。"""
    vals = np.asarray(values, float)
    out = np.zeros(len(vals))
    x = max(float(x0), floor)

    def rhs(t, z, p):
        return [g(z[0], p)]

    for k, p in enumerate(vals):
        s = solve_ivp(rhs, (0.0, float(hold)), [x], args=(float(p),), method="LSODA", rtol=1e-8, atol=1e-10)
        x = max(float(s.y[0, -1]), floor)
        out[k] = x
    span = float(out.max() - out.min())
    tol = jump if jump is not None else 0.25 * span
    jumps, path = [], [(vals[0], out[0])]
    for k in range(1, len(vals)):
        if abs(out[k] - out[k - 1]) > tol:
            jumps.append((float(vals[k]), float(out[k - 1]), float(out[k])))
            path.append((vals[k], out[k - 1]))
        path.append((vals[k], out[k]))
    return dict(values=vals, x=out, jumps=jumps, path=np.array(path, float))


_HYST = {}


def _grid(a, b, d=0.01):
    n = int(round(abs(b - a) / d))
    return a + np.arange(n + 1) * math.copysign(d, b - a)


def hyst15():
    if "15" not in _HYST:
        up = sweep(lambda r, m: rdot15(r, m), _grid(-0.5, 0.5), 1e-3, 1e-3, 400.0)
        down = sweep(lambda r, m: rdot15(r, m), _grid(0.5, -0.5), float(up["x"][-1]), 1e-3, 400.0)
        _HYST["15"] = dict(up=up, down=down)
    return _HYST["15"]


def hyst16(c=0.28, mu_range=(-0.8, 0.5)):
    k = ("16", c)
    if k not in _HYST:
        a, b = mu_range
        up = sweep(lambda r, m: rdot16(r, m, c), _grid(a, b), 1e-3, 1e-3, 400.0)
        down = sweep(lambda r, m: rdot16(r, m, c), _grid(b, a), float(up["x"][-1]), 1e-3, 400.0)
        _HYST[k] = dict(up=up, down=down)
    return _HYST[k]


def hyst_fish(h_max=1.6):
    if "fish" not in _HYST:
        up = sweep(fish, _grid(0.0, h_max), 5.0, 1e-3, 1500.0)
        down = sweep(fish, _grid(h_max, 0.0), float(up["x"][-1]), 1e-3, 1500.0)
        _HYST["fish"] = dict(up=up, down=down)
    return _HYST["fish"]


# ============================================================ SNIC
def theta_dot(th, gamma, r=1.0):
    return 1.0 + gamma + r * np.cos(th)


def snic_thetas(gamma):
    a = -1.0 - gamma
    if abs(a) > 1.0:
        return None
    t = math.acos(a)
    return t, -t


def snic_points(gamma):
    out = {"O": (0.0, 0.0)}
    t = snic_thetas(gamma)
    if t is not None:
        out["A"] = (math.cos(t[0]), math.sin(t[0]))
        out["B"] = (math.cos(t[1]), math.sin(t[1]))
    return out


def snic_J(gamma, which):
    th = snic_thetas(gamma)[0 if which == "A" else 1]
    return np.array([[-2.0, 0.0], [math.cos(th), -math.sin(th)]])


def snic_J_xy(gamma, which):
    return snic(gamma).jac(snic_points(gamma)[which])


def snic_trace_det(gamma, which):
    J = snic_J(gamma, which)
    return float(np.trace(J)), float(np.linalg.det(J))


def snic_period(gamma):
    return 2.0 * PI / math.sqrt(gamma * (gamma + 2.0))


def snic_period_ode(gamma):
    """圓上 θ̇ = 1 + γ + cos θ：積分到 |θ| 增加 2π。"""
    sg = 1.0 if gamma > 0 else -1.0

    def ev(t, z):
        return sg * z[0] - 2.0 * PI

    ev.terminal = True
    s = solve_ivp(lambda t, z: [theta_dot(z[0], gamma)], (0.0, 1e6), [0.0], method="DOP853", rtol=1e-11, atol=1e-12, events=ev)
    return float(s.t_events[0][0])


def snic_fraction(gamma, w=0.5):
    """θ 落在 π ± w 的時間比例（γ > 0）：1 − ∫_{−π+w}^{π−w} dθ/θ̇ ÷ T。"""
    v, _ = quad(lambda t: 1.0 / theta_dot(t, gamma), -PI + w, PI - w, limit=400)
    return 1.0 - v / snic_period(gamma)


def snic_theta(t, gamma, th0=0.0):
    t = np.asarray(t, float)
    s = solve_ivp(lambda _t, z: [theta_dot(z[0], gamma)], (float(t[0]), float(t[-1])), [th0], method="DOP853", t_eval=t, rtol=1e-10, atol=1e-11)
    return s.y[0]


def snic_branches(n=300):
    g = -1.0 - np.cos(np.linspace(0.0, PI, n))      # 點在折點附近加密
    th = np.arccos(np.clip(-1.0 - g, -1.0, 1.0))
    return dict(A=np.column_stack([g, th]), B=np.column_stack([g, -th]))


# ============================================================ 給場景的數字
_CARD = {}


def _eig_pair(c):
    e = np.asarray(c["eig"])
    return [complex(z) for z in e]


def _part_sn():
    A, B = saddle_node(1.0).kind("A"), saddle_node(1.0).kind("B")
    T = {m: passage_time(m) for m in (-1.0, -0.1, -0.01)}
    T4 = {m: passage_time(m, 3.0) for m in (-1.0, -0.1, -0.01)}
    lim = {m: PI / math.sqrt(-m) for m in T}
    return dict(eig_A=_eig_pair(A), eig_B=_eig_pair(B), kind_A=A["kind"], kind_B=B["kind"], T=T, T_L3=T4, T_lim=lim)


def _part_lv():
    m = SP.lv_perturbed(0.05)
    P = (3.0, 0.85)
    k = C.classify(m.jac(P))
    c = SP.ht_limit_cycle(0.5)
    c2 = SP.ht_limit_cycle(0.55)
    Nc = SP.ht_hopf_N()
    return dict(P=P, eig=_eig_pair(k), kind=k["kind"], T_ht=c["T"], T_ht2=c2["T"], x_ht=(c["xmin"], c["xmax"]), x_ht2=(c2["xmin"], c2["xmax"]), y_ht=(c["ymin"], c["ymax"]), y_ht2=(c2["ymin"], c2["ymax"]), N_c=Nc, cycle=c["cycle"], cycle2=c2["cycle"], lv_box=SP.lv_extent((1.0, 2.0)))


def _part_tc():
    a, b = transcritical(-0.5), transcritical(0.5)
    return dict(neg={n: a.kind(n)["kind"] for n in "OP"}, pos={n: b.kind(n)["kind"] for n in "OP"},
                eig_neg_O=_eig_pair(a.kind("O")), eig_neg_P=_eig_pair(a.kind("P")), eig_pos_O=_eig_pair(b.kind("O")), eig_pos_P=_eig_pair(b.kind("P")))


def _part_pf():
    m = pitchfork(4.0)
    return dict(pos={n: m.kind(n)["kind"] for n in "OAB"}, roots=[x for x, _ in pf_eqs(4.0)], eig_O=_eig_pair(m.kind("O")), eig_A=_eig_pair(m.kind("A")))


def _part_imperfect():
    mu, x = imperfect_fold(0.1)
    return dict(mu_f=mu, x_f=x, folds={h: imperfect_fold(h) for h in (0.02, 0.05, 0.1)}, roots_02=imperfect_roots(0.2, 0.1), roots_06=imperfect_roots(0.6, 0.1), roots_m=imperfect_roots(-0.5, 0.1), other_at_fold=imperfect_roots(mu + 1e-9, 0.1)[-1][0])


def _part_exer1():
    return dict(values={k: exer1_value(k) for k in "abc"}, a_min=1.0, b_other=lambda mu: math.log(-mu), c_outer=lambda mu: math.sqrt(mu - 1.0),
                a_eq2=[brentq(lambda x: exer1_rhs("a", x, 2.0), 0.1, 5.0), brentq(lambda x: exer1_rhs("a", x, 2.0), -3.0, -0.1)], c_eq2=(-1.0, 0.0, 1.0))


def _part_hopf():
    return dict(r_quarter=hopf_radius(0.25), eig=hopf_eig, T=2.0 * PI, ex=(0.25, 0.5), rdot_in=float(0.25 * (0.25 - 0.0625)), rdot_out=float(1.0 * (0.25 - 1.0)))


def _part_exer9():
    rng = {m: exer9_range(m) for m in (0.1, 0.5, 1.0)}
    return dict(range=rng, sqrt2mu={m: math.sqrt(2 * m) for m in rng}, angles={m: exer9_angles(m) for m in rng}, ratio={m: rng[m][1] / rng[m][0] for m in rng}, ratio_formula={m: m + math.sqrt(1 + m * m) for m in rng}, T=2.0 * PI)


def _part_sub():
    return dict(T_blow=sub_blowup(0.05, 0.1), r_sup=hopf_radius(0.05), r0=0.1, mu=0.05, r_15=branches15(0.05)["stable"], cyc_m=math.sqrt(0.05))


def _part_normal():
    return dict(series=ex2_series(5), M_ex1=M_diag(5, 3), M_res=M_diag(1, 2), res=resonant(1, 2), M_ex3=M_diag(1, 0), res_ex3=resonant(1, 0), f20=5 / 5, x_e=float(ex2_exact(0.1, 0.1)), w0=1.0 / 11.0, t_blow=math.log(11.0) / 5.0, y1=float(resonance_solution(1.0, 1.0, 0.0)[1]))


def _part_b15():
    h = hyst15()
    return dict(mu_S=-0.25, r_S=math.sqrt(0.5), b01=branches15(-0.1), b0=branches15(0.0), up=h["up"]["jumps"], down=h["down"]["jumps"])


def _part_b16():
    f28, f20, f25 = folds(0.28), folds(0.2), folds(0.25)
    return dict(c28=f28, c20=f20, c25=f25, hyst28=(hyst16(0.28)["up"]["jumps"], hyst16(0.28)["down"]["jumps"]), hyst20=(hyst16(0.2)["up"]["jumps"], hyst16(0.2)["down"]["jumps"]))


def _part_exer8():
    return dict(r_b=lambda mu: ((2 + mu - math.sqrt(mu * mu + 4 * mu)) / 2, (2 + mu + math.sqrt(mu * mu + 4 * mu)) / 2), semi_r=1.0)


def _part_fish():
    h = hyst_fish()
    return dict(roots={k: fish_roots(k) for k in (0.2, 1.0, 1.3, 1.352)}, h_c=1.352, h_0=0.2, T={k: fish_time(k) for k in (1.36, 1.4, 1.5)}, up=h["up"]["jumps"], down=h["down"]["jumps"], end=float(h["down"]["x"][-1]))


def _part_snic():
    pts = {g: snic_thetas(g) for g in (-0.5, -0.1, -1.0)}
    per = {g: snic_period(g) for g in (1.0, 0.5, 0.1, 0.01, -2.1, -2.01)}
    ei = {g: {w: sorted(np.linalg.eigvals(snic_J(g, w)).real.tolist()) for w in "AB"} for g in (-0.5, -0.1, -1.0)}
    return dict(thetas=pts, period=per, eig=ei, frac=snic_fraction(0.01), A_xy={g: snic_points(g)["A"] for g in (-0.5, -0.1, -1.0)}, eig_O=lambda g: (complex(1, 1 + g), complex(1, -1 - g)))


def _part_table():
    return dict(rows=(("鞍結", "兩點相撞消失", r"\dot x=\mu-x^2"), ("跨臨界", "兩點交換穩定性", r"\dot x=\mu x-x^2"), ("乾草叉", "一點分成三點", r"\dot x=\mu x-x^3"),
                      ("Hopf", "平衡點吐出環", r"\dot r=r(\mu-r^2)"), ("SNIC", "環上兩點相撞", r"\dot\theta=1+\gamma+\cos\theta")))


_PARTS = {"sn": _part_sn, "lv": _part_lv, "tc": _part_tc, "pf": _part_pf, "imperfect": _part_imperfect, "exer1": _part_exer1, "hopf": _part_hopf, "exer9": _part_exer9, "sub": _part_sub,
          "normal": _part_normal, "b15": _part_b15, "b16": _part_b16, "exer8": _part_exer8, "fish": _part_fish, "snic": _part_snic, "table": _part_table}


def card_values(*parts):
    names = parts or tuple(_PARTS)
    for p in names:
        if p not in _CARD:
            _CARD[p] = _PARTS[p]()
    return {p: _CARD[p] for p in names}


def verify_book_text(md_dir=None):
    """書上錯誤的原文核對（找不到 md 就回傳 None）。"""
    from pathlib import Path
    md = Path(md_dir) if md_dir else Path(__file__).resolve().parents[2] / "ref" / "md"
    if not (md / "7.3.md").exists():
        return None
    t1, t2, t3, t4, ts = [(md / f"{k}.md").read_text(encoding="utf-8") for k in ("7.1", "7.2", "7.3", "7.4", "23.7")]
    return {
        "e1_A_saddle": "the critical point at A is a saddle\npoint" in t3,
        "e1_B_stable": "the critical point at B is stable" in t3,
        "e2_trace": "trace (JB) = −2 −2" in t3,
        "e3_07b": "Program 07b: Animation of a subcritical Hopf bifurcation" in t4,
        "e4_a": "There is one critical point when μ ≤0, and there are two critical points\nwhen μ > 0" in ts,
        "e5_b": "When\nμ > 0, there is one critical point at the origin which is unstable" in ts,
        "e6_c": "There is one critical point at the origin when μ ≤0" in ts,
        "e8_fish": "critical points if 0 < h < 1.352, the origin and A are stable" in ts,
        "e9_5a": "an unstable\nlimit cycle of radius r = −μ" in ts,
        "e7_2a": "(a) ẋ = μx(μ2 −x2)" in ts,
        "e10_codim": "There is a codimension-2 bifurcation along the line α = −β" in ts,
        "e11_jacobian": "is a Jacobian matrix" in t2,
        "e11_jordan": "The Jordan matrix for the critical point at B is" in t1,
        "e12_import": "from matplotlib.animation import FuncAnimation" in t4 and "animation.FuncAnimation(fig" in t4 and "import animation" not in t4,
        "e12_fig": "as in Figure 7.9" in t3,
    }


# ============================================================ 自我測試
def _near(a, b, tol, name=""):
    assert abs(a - b) <= tol, (name, a, b, tol)


def _reals(c):
    return sorted(np.real(np.asarray(c)).tolist())


def _check_jac(m, h=1e-6, tol=2e-6):
    for name, p in m.eqs.items():
        assert np.allclose(m.jac(p), C.jacobian(m.f, np.array(p, float), h=h), atol=tol), (m.key, name)


def _ang_diff(a, b, per=PI):
    d = (a - b + per / 2) % per - per / 2
    return abs(d)


def check():
    import time

    import sympy as sp
    t_start = time.time()

    def lap(name):
        print(f"  {name} ok（{time.time() - t_start:.1f}s）", flush=True)

    # ---------------------------------------- (7.2)–(7.5)
    for mu, s in ((1.0, 1.0), (0.16, 0.4), (4.0, 2.0)):
        m = saddle_node(mu)
        assert m.kind("A")["kind"] == "stable node" and m.kind("B")["kind"] == "saddle"
        assert np.allclose(_reals(m.kind("A")["eig"]), sorted((-2 * s, -1.0)))
        assert np.allclose(_reals(m.kind("B")["eig"]), sorted((2 * s, -1.0)))
        _check_jac(m)
    # μ = 0 的流形 |y| = K e^{−1/x}、乾草叉 |y| = K e^{−1/(2x²)}：沿軌跡不變
    for m, Q in ((saddle_node(0.0), lambda x, y: y * math.exp(1.0 / x)), (pitchfork(0.0), lambda x, y: y * math.exp(1.0 / (2 * x * x)))):
        t, X, _ = DH.safe_orbit(m, (1.0, 0.5), 5.0, n=201)
        q = [Q(a, b) for a, b in X]
        assert max(q) - min(q) < 1e-5 * max(q), (m.key, q[0], q[-1])
    mc = transcritical(-0.5)
    assert mc.kind("O")["kind"] == "stable node" and mc.kind("P")["kind"] == "saddle"
    mc = transcritical(0.5)
    assert mc.kind("O")["kind"] == "saddle" and mc.kind("P")["kind"] == "stable node"
    _check_jac(mc)
    assert np.allclose(mc.eqs["P"], (0.5, 0.0))
    assert [k for _, k in tc_eqs(-0.5)] == ["unstable", "stable"] and [k for _, k in tc_eqs(0.5)] == ["unstable", "stable"]
    mp = pitchfork(4.0)
    assert mp.kind("O")["kind"] == "saddle" and mp.kind("A")["kind"] == "stable node" and mp.kind("B")["kind"] == "stable node"
    assert [x for x, _ in pf_eqs(4.0)] == [-2.0, 0.0, 2.0]
    assert np.allclose(_reals(mp.kind("A")["eig"]), (-8.0, -1.0))
    _check_jac(mp)
    assert pitchfork(-0.5).kind("O")["kind"] == "stable node"
    for mu, mx in ((-0.5, "stable focus"), (0.5, "unstable focus")):
        m = hopf(mu)
        k = m.kind("O")
        assert k["kind"] == mx and np.allclose(k["eig"], (complex(mu, -1), complex(mu, 1)), atol=1e-6)
    # 環 r = √μ：順時針、吸引
    m = hopf(0.25)
    _, X, _ = DH.safe_orbit(m, (0.1, 0.0), 40.0, n=801)
    _near(float(np.hypot(*X[-1])), 0.5, 1e-6, "hopf r")
    a = np.unwrap(np.arctan2(X[:, 1], X[:, 0]))
    assert a[-1] < a[0] - 30, "應順時針"
    _near(a[0] - a[-1], 40.0, 1e-5, "θ̇=−1")
    # r 的解析解 vs 積分
    t, X, _ = DH.safe_orbit(hopf(0.05), (0.1, 0.0), 30.0, n=31)
    assert np.allclose(np.hypot(X[:, 0], X[:, 1]), sup_r(t, 0.05, 0.1), atol=1e-7)
    t, X, st = DH.safe_orbit(sub(0.05), (0.1, 0.0), 17.0, lim=1e4, n=18)
    assert np.allclose(np.hypot(X[:, 0], X[:, 1]), sub_r(t, 0.05, 0.1), atol=1e-5)
    _near(sub_blowup(0.05, 0.1), 10 * math.log(6.0), 1e-12, "blowup")
    t, X, st = DH.safe_orbit(sub(0.05), (0.1, 0.0), 20.0, lim=1e3, n=50)
    assert st == "escape" and abs(t[-1] - sub_blowup(0.05, 0.1)) < 1e-3
    lap("(7.2)–(7.5)")

    # ---------------------------------------- 鬼影
    for mu, v in ((-1.0, 3.102), (-0.1, 9.895), (-0.01, 31.376)):
        _near(passage_time(mu), v, 6e-4, "passage")
        _near(passage_quad(mu), passage_time(mu), 1e-6, "passage quad")
    t = np.linspace(0, 5.0, 11)
    m = saddle_node(-0.1)
    _, X, _ = DH.safe_orbit(m, (2.0, 0.0), 5.0, n=11)
    assert np.allclose(X[:, 0], ghost_x(t, -0.1, 2.0), atol=1e-6)
    _near(passage_time(-1e-6, 1e6), PI / 1e-3, 1e-2, "limit")
    lap("鬼影")

    # ---------------------------------------- 不完美乾草叉
    mu, x = imperfect_fold(0.1)
    _near(mu, 0.407, 6e-4, "μ_f")
    _near(x, -0.368, 6e-4, "x_f")
    _near(27 * 0.01, 4 * mu ** 3, 1e-12, "27h²=4μ³")
    _near(imperfect_fold(-0.1)[1], 0.368, 6e-4, "x_f 另一邊")
    assert len(imperfect_roots(mu - 1e-3, 0.1)) == 1 and len(imperfect_roots(mu + 1e-3, 0.1)) == 3
    assert [k for _, k in imperfect_roots(0.8, 0.1)] == ["stable", "unstable", "stable"]
    assert [k for _, k in imperfect_roots(-0.8, 0.1)] == ["stable"]
    # 枝上的點代回去＝0；積分：上方起點到 upper、下方小起點到 stable
    br = imperfect_branches(0.1)
    for key in ("upper", "stable", "unstable"):
        P = br[key]
        assert len(P) > 50 and np.abs(0.1 + P[:, 0] * P[:, 1] - P[:, 1] ** 3).max() < 1e-9, key
    assert np.all(np.diff(br["upper"][:, 1]) > 0), "upper 應隨 μ 遞增"
    assert np.all(br["upper"][:, 1] > 0) and np.all(br["stable"][:, 1] < 0) and np.all(br["unstable"][:, 1] < 0)
    assert abs(br["upper"][0, 0] + 1.0) < 0.02 and abs(br["upper"][-1, 0] - 1.0) < 0.02
    _near(br["stable"][0, 0], mu, 1e-6, "折點")
    _near(br["unstable"][0, 1], x, 1e-6, "折點 x")
    for mu_, z0, want in ((0.8, 1.5, "upper"), (0.8, 0.0, "upper"), (0.8, -1.5, "lower"), (-0.8, -1.5, "upper")):
        m = imperfect(mu_, 0.1)
        _, X, _ = DH.safe_orbit(m, (z0, 0.1), 200.0, n=5)
        rts = [q for q, _ in imperfect_roots(mu_, 0.1)]
        _near(float(X[-1, 0]), rts[-1] if want == "upper" else rts[0], 1e-6, "imperfect orbit")
    # μ 由 −1 慢慢掃（sweep），一定沿連續的枝走、不會跳；對稱的 h = 0 才看得到分叉
    g = lambda x_, p: 0.1 + p * x_ - x_ ** 3
    sw = sweep(g, _grid(-1.0, 1.0), 0.05, floor=-9.0, hold=300.0)
    assert not sw["jumps"] and abs(sw["x"][-1] - imperfect_roots(1.0, 0.1)[-1][0]) < 1e-5
    lap("不完美乾草叉")

    # ---------------------------------------- 習題 7.1（錯誤 4、5、6）
    xs = np.linspace(-3.0, 3.0, 60001)
    _near(float((xs + np.exp(-xs)).min()), 1.0, 1e-7, "錯誤 4")
    for mu, n_ in ((0.9, 0), (1.5, 2)):
        v = exer1_rhs("a", xs, mu)
        assert int(np.sum(v[:-1] * v[1:] < 0)) == n_
    # (b) f'(0) = μ + 1；另一個平衡點 ln(−μ)
    h = 1e-6
    for mu in (-3.0, -1.5, -0.5, 0.5):
        _near((exer1_rhs("b", h, mu) - exer1_rhs("b", -h, mu)) / (2 * h), mu + 1.0, 1e-5, "錯誤 5 f'(0)")
    _near(float(exer1_rhs("b", math.log(0.5), -0.5)), 0.0, 1e-12, "b 零點")
    assert (lambda f: f < 0)((exer1_rhs("b", math.log(0.5) + h, -0.5) - exer1_rhs("b", math.log(0.5) - h, -0.5)) / (2 * h)), "−1<μ<0：x=ln(−μ) 穩定"
    assert (exer1_rhs("b", h, -0.5) - exer1_rhs("b", -h, -0.5)) > 0, "−1<μ<0：原點不穩定（書上說穩定）"
    # (c) f'(0) = 1 − μ；x² = μ − 1
    for mu in (0.5, 2.0):
        _near((exer1_rhs("c", h, mu) - exer1_rhs("c", -h, mu)) / (2 * h), 1.0 - mu, 1e-5, "錯誤 6 f'(0)")
    _near(float(exer1_rhs("c", 1.0, 2.0)), 0.0, 1e-12, "c 外點")
    assert (exer1_rhs("c", 1.0 + h, 2.0) - exer1_rhs("c", 1.0 - h, 2.0)) > 0, "外點不穩定（次臨界）"
    assert np.all(exer1_rhs("c", np.array([0.5, 2.0]), 0.5) > 0)    # μ = 0.5：只有原點（不是三個）
    for w in "abc":
        for P, st in exer1_branches(w):
            if len(P):
                assert np.abs(exer1_rhs(w, P[:, 1], P[:, 0])).max() < 1e-9, w
    lap("習題 7.1")

    # ---------------------------------------- 習題 7.9：sympy 極座標、精確環的相位
    x_, y_, m_ = sp.symbols("x y mu", real=True)
    fx = y_ + m_ * x_ - x_ * y_ ** 2
    fy = m_ * y_ - x_ - y_ ** 3
    assert sp.expand(x_ * fx + y_ * fy - (x_ ** 2 + y_ ** 2) * (m_ - y_ ** 2)) == 0
    assert sp.expand(x_ * fy - y_ * fx + (x_ ** 2 + y_ ** 2)) == 0
    J = sp.Matrix([fx, fy]).jacobian([x_, y_])
    Jf = sp.lambdify((x_, y_, m_), J)
    for p in ((0.0, 0.0, 0.3), (0.7, -0.4, 0.5)):
        assert np.allclose(np.array(Jf(*p), float), exer9(p[2]).jac(p[:2]))
        assert np.allclose(np.array(Jf(*p), float), C.jacobian(exer9(p[2]).f, np.array(p[:2]), h=1e-6), atol=1e-7)
    # w(θ) 滿足 dw/dθ = 2μw − 2 sin²θ（sympy）
    th_ = sp.symbols("theta", real=True)
    mp_ = sp.symbols("mu", positive=True)
    w_ = 1 / (2 * mp_) + (sp.sin(2 * th_) - mp_ * sp.cos(2 * th_)) / (2 * (1 + mp_ ** 2))
    assert sp.simplify(sp.diff(w_, th_) - (2 * mp_ * w_ - 2 * sp.sin(th_) ** 2)) == 0
    for mu, (lo, hi) in ((0.1, (0.4265, 0.4713)), (0.5, (0.8313, 1.3450)), (1.0, (1.0824, 2.6131))):
        a, b = exer9_range(mu)
        _near(a, lo, 6e-5, "range lo")
        _near(b, hi, 6e-5, "range hi")
        # 精確環上的點積分一圈：不離開公式（包含相位，反號的公式會差很多）
        z0 = (exer9_r(0.0, mu), 0.0)
        t, X, _ = DH.safe_orbit(exer9(mu), z0, 2 * PI, n=2001)
        th = np.arctan2(X[:, 1], X[:, 0])
        r = np.hypot(X[:, 0], X[:, 1])
        assert np.abs(r - exer9_r(th, mu)).max() < 1e-7, ("exact", mu)
        _near(float(np.unwrap(th)[0] - np.unwrap(th)[-1]), 2 * PI, 1e-7, "順時針一圈")
        # 反號（sin 2θ 改號）不是解：差距要明顯
        wrong = 1.0 / np.sqrt(1.0 / (2 * mu) + (-np.sin(2 * th) - mu * np.cos(2 * th)) / (2 * (1 + mu * mu)))
        assert np.abs(r - wrong).max() > 0.01, ("反號也對？", mu)
        # 從外面出發收斂到同一條環：r 的最大最小、相位
        z1 = DH.safe_orbit(exer9(mu), (z0[0] * 1.3, 0.1), 300.0 / mu if mu < 1 else 200.0, n=3)[1][-1]
        t, X, _ = DH.safe_orbit(exer9(mu), z1, 2 * PI, n=20001)
        rr = np.hypot(X[:, 0], X[:, 1])
        _near(float(rr.min()), a, 1e-5, "min")
        _near(float(rr.max()), b, 1e-5, "max")
        an = exer9_angles(mu)
        th_max = float(np.arctan2(X[rr.argmax(), 1], X[rr.argmax(), 0]))
        th_min = float(np.arctan2(X[rr.argmin(), 1], X[rr.argmin(), 0]))
        assert _ang_diff(th_max, an["rmax"]) < 2e-3 and _ang_diff(th_min, an["rmin"]) < 2e-3, (mu, th_max, an)
        _near(float(exer9_r(an["rmax"], mu)), b, 1e-9, "θ_max")
        _near(float(exer9_r(an["rmin"], mu)), a, 1e-9, "θ_min")
    # 小 μ：r ≈ √(2μ)（環上平均 sin²θ = ½）
    assert abs(exer9_range(1e-4)[0] / math.sqrt(2e-4) - 1.0) < 1e-3
    for mu in (0.1, 0.5, 1.0):                                       # r_max/r_min = μ + √(1 + μ²)；μ = ½ 是黃金比
        _near(exer9_range(mu)[1] / exer9_range(mu)[0], mu + math.sqrt(1 + mu * mu), 1e-12, "比值")
    _near(exer9_range(0.5)[1] / exer9_range(0.5)[0], (1 + math.sqrt(5)) / 2, 1e-12, "黃金比")
    # 錯誤 3：Program 07b 的系統 μ > 0 長出穩定的環＝超臨界
    assert exer9(-0.1).kind("O")["kind"] == "stable focus" and exer9(0.1).kind("O")["kind"] == "unstable focus"
    assert np.allclose(exer9(0.3).kind("O")["eig"], (complex(0.3, -1), complex(0.3, 1)))
    # μ < 0、μ = 0：所有軌跡到原點（沒有環）
    _near(float(np.hypot(*DH.safe_orbit(exer9(-0.1), (1.0, 0.0), 120.0, n=3)[1][-1])), 0.0, 1e-3, "μ<0")
    lap("習題 7.9")

    # ---------------------------------------- 例 7.2、式 (7.10)、共振
    assert ex2_series(5) == [0, 5, 0, 10, -15, 30] or ex2_series(4)[:5] == [0, 5, 0, 10, -15], ex2_series(5)
    # u̇ 的展開 vs 精確的 ex2_rhs_u
    co = ex2_series(4)
    u0 = 1e-2
    _near(sum(c * u0 ** k for k, c in enumerate(co)), ex2_rhs_u(u0), 1e-8, "級數")
    t = np.linspace(0.0, 0.2, 21)
    s = solve_ivp(lambda _t, z: [5 * z[0] + 5 * z[0] ** 2], (0.0, 0.2), [0.1], t_eval=t, rtol=1e-10, atol=1e-12)
    assert np.allclose(s.y[0], ex2_exact(t, 0.1), atol=1e-8)
    _near(float(ex2_exact(0.1, 0.1)), 0.17631, 6e-6, "x(0.1)")
    assert float(ex2_exact(math.log(11) / 5 - 1e-4, 0.1)) > 1000                # w = 1 ⇔ x = ∞：爆炸的時刻
    w_ = sp.symbols("w")
    x_w = w_ / (1 - w_)
    assert sp.simplify((5 * x_w + 5 * x_w ** 2) / sp.diff(x_w, w_) - 5 * w_) == 0
    assert list(sp.Poly(sp.series(x_w, w_, 0, 4).removeO(), w_).all_coeffs())[::-1][:4] == [0, 1, 1, 1]
    # 式 (7.10)：Df J u − J f 的係數 = M × (f20, …)
    u, v, l1, l2 = sp.symbols("u v l1 l2")
    fs_ = sp.symbols("f20 f11 f02 g20 g11 g02")
    F = sp.Matrix([fs_[0] * u ** 2 + fs_[1] * u * v + fs_[2] * v ** 2, fs_[3] * u ** 2 + fs_[4] * u * v + fs_[5] * v ** 2])
    Jm = sp.diag(l1, l2)
    res = F.jacobian([u, v]) * Jm * sp.Matrix([u, v]) - Jm * F
    mons = [(u ** 2, 0), (u * v, 0), (v ** 2, 0), (u ** 2, 1), (u * v, 1), (v ** 2, 1)]
    for k, (mon, row) in enumerate(mons):
        c = sp.Poly(sp.expand(res[row]), u, v).coeff_monomial(mon)
        assert sp.expand(c - M_diag(l1, l2)[k] * fs_[k]) == 0, (k, c)
    # 三次（習題 7.6）
    gs_ = sp.symbols("f30 f21 f12 f03 g30 g21 g12 g03")
    mon3 = (u ** 3, u ** 2 * v, u * v ** 2, v ** 3)
    F = sp.Matrix([sum(gs_[k] * mon3[k] for k in range(4)), sum(gs_[k + 4] * mon3[k] for k in range(4))])
    res = F.jacobian([u, v]) * Jm * sp.Matrix([u, v]) - Jm * F
    for k in range(8):
        c = sp.Poly(sp.expand(res[k // 4]), u, v).coeff_monomial(mon3[k % 4])
        assert sp.expand(c - M_diag3(l1, l2)[k] * gs_[k]) == 0, (k, c)
    # 書上的解答 f30 = a30/2λ1 …：除數就是 M3 的對角線
    assert M_diag3(2, 7) == [4, 9, 14, 19, -1, 4, 9, 14]
    assert M_diag(5, 3) == [5, 3, 1, 7, 5, 3]
    _near(5 / M_diag(5, 3)[0], 1.0, 0, "f20")
    assert resonant(5, 3) == []
    assert resonant(1, 2) == [3], resonant(1, 2)
    assert M_diag(1, 0)[1] == 0 and M_diag(1, 0)[5] == 0 and resonant(1, 0) == [1, 5]
    assert resonant(2, 1) == [2]
    # ẏ = 2y + x² 的解：數值
    t = np.linspace(0, 1.0, 11)
    _, X, _ = DH.safe_orbit(resonance_model(), (1.0, 0.5), 1.0, n=11)
    a, b = resonance_solution(t, 1.0, 0.5)
    assert np.allclose(X[:, 0], a, atol=1e-7) and np.allclose(X[:, 1], b, atol=1e-6)
    # 例 7.3 正規形的 v̇ = bv²：解
    s = solve_ivp(lambda _t, z: [2.0 * z[0] ** 2], (0.0, 1.0), [0.2], t_eval=[1.0], rtol=1e-10, atol=1e-12)
    _near(float(s.y[0, 0]), float(ex3_form(2.0, 0.2, 1.0)), 1e-8, "v̇=bv²")
    lap("正規形")

    # ---------------------------------------- (7.15)、(7.16)、習題 7.8
    assert branches15(-0.3)["stable"] is None
    _near(fold15()[1], 0.7071, 6e-5, "fold15")
    b = branches15(-0.1)
    _near(b["unstable"], 0.336, 6e-4, "r_u")
    _near(b["stable"], 0.942, 6e-4, "r_s")
    _near(branches15(0.0)["stable"], 1.0, 1e-12, "μ=0")
    for mu in (-0.2, -0.1, 0.1):
        c15 = branches15(mu)
        for r in (c15["stable"], c15["unstable"]):
            if r is not None:
                _near(float(rdot15(r, mu)), 0.0, 1e-12, "15 零點")
    # 穩定性：小環兩側往外推、大環往內吸（積分）
    m = model15(-0.1)
    for z, tgt in ((0.3, 0.0), (0.4, 0.94197), (1.5, 0.94197)):
        _near(float(np.hypot(*DH.safe_orbit(m, (z, 0.0), 300.0, n=3)[1][-1])), tgt, 2e-4, "15 吸引")
    assert model15(-0.1).kind("O")["kind"] == "stable focus" and model15(0.1).kind("O")["kind"] == "unstable focus"
    f = folds(0.28)
    _near(f["mu_low"], 5 / 27, 1e-12, "μ_A")
    _near(f["mu_high"], 15 / 49, 1e-12, "μ_B")
    _near(f["r_low"], 1.291, 6e-4, "r_A")
    _near(f["r_high"], 0.845, 6e-4, "r_B")
    assert f["mu_low"] < f["mu_high"]
    f = folds(0.2)
    _near(f["mu_high"], 0.2833, 6e-5, "c=.2 hi")
    _near(f["r_high"], 0.783, 6e-4, "c=.2 r")
    _near(f["mu_low"], -0.6537, 6e-5, "c=.2 lo")
    _near(f["r_low"], 1.649, 6e-4, "c=.2 r2")
    f = folds(0.25)
    _near(f["mu_low"], 0.0, 1e-12, "c=.25")
    _near(f["r_low"], SQ2, 1e-12, "c=.25 r")
    # cycles16 的環代回 ṙ；穩定性和積分一致
    for c, mu, n_ in ((0.28, 0.25, 3), (0.28, 0.1, 1), (0.28, 0.4, 1), (0.2, -0.3, 2), (0.2, 0.2, 3)):
        cy = cycles16(mu, c)
        assert len(cy) == n_, (c, mu, cy)
        for r, st in cy:
            _near(float(rdot16(r, mu, c)), 0.0, 1e-10, "16 零點")
            d = 1e-3
            assert (rdot16(r + d, mu, c) < 0 < rdot16(r - d, mu, c)) == st
    # curve16／curve15 的點代回去
    for c in (0.28, 0.2):
        cu = curve16(c)
        for P in cu["stable"] + cu["unstable"]:
            assert np.abs(rdot16(P[:, 1], P[:, 0], c)).max() < 1e-9
    cu = curve15()
    for P in (cu["stable"], cu["unstable"]):
        assert np.abs(rdot15(P[:, 1], P[:, 0])).max() < 1e-9
    # 習題 7.8(b)
    m = exer8b(0.0)
    assert float(rdot15(1.0, 0.0)) == 0.0
    for mu in (0.1, 0.5):
        q = math.sqrt(mu * mu + 4 * mu)
        lo, hi = (2 + mu - q) / 2, (2 + mu + q) / 2
        for r in (lo, hi):
            _near(r * ((r - 1) ** 2 - mu * r), 0.0, 1e-12, "8b")
        _near(float(np.hypot(*DH.safe_orbit(exer8b(mu), (lo + 0.05, 0.0), 300.0, n=3)[1][-1])), lo, 1e-5, "8b 小環穩定")
    # μ = 0：r = 1 半穩定（兩側 ṙ 同號）
    assert exer8b(0.0).fs(0.9, 0.0)[0] * 1 > 0 and exer8b(0.0).fs(1.1, 0.0)[0] > 0
    # 錯誤 9：習題 7.5(a) μ < 0，r = −μ 半穩定
    r_ = lambda r, mu: mu * r * (r + mu) ** 2
    assert r_(0.4, -0.5) < 0 and r_(0.6, -0.5) < 0
    _near(float(np.hypot(*DH.safe_orbit(exer5a(-0.5), (0.6, 0.0), 50.0, n=3)[1][-1])), 0.5, 1e-1, "外側往 r=0.5 貼近")
    assert float(np.hypot(*DH.safe_orbit(exer5a(-0.5), (0.45, 0.0), 300.0, n=3)[1][-1])) < 1e-2
    lap("(7.15)、(7.16)")

    # ---------------------------------------- 魚（錯誤 8）
    h_ = sp.symbols("h")
    X_ = sp.symbols("X")
    q = sp.factor(sp.together(X_ * (1 - X_ / 5) - h_ * X_ / (sp.Rational(1, 5) + X_)))
    n_, _ = sp.fraction(q)
    pp = sp.Poly(sp.expand(n_ / X_), X_)
    lead = pp.all_coeffs()[0]
    pp = [sp.nsimplify(c / lead) for c in pp.all_coeffs()]
    assert pp[0] == 1 and pp[1] == sp.Rational(-24, 5) and sp.expand(pp[2] - (5 * h_ - 1)) == 0, pp
    for h, a, b_ in ((0.2, 4.8, 0.0), (1.0, 3.727, 1.073)):
        v = fish_roots(h)
        _near(v["A"], a, 6e-4, "A")
        _near(v["B"], b_, 6e-4, "B")
    v = fish_roots(1.352)
    _near(v["A"], 2.4, 1e-6, "重根")
    _near(v["B"], 2.4, 1e-6, "重根")
    assert fish_roots(1.36)["A"] is None
    for h in (0.0, 0.1, 0.5, 2.0):
        d_ = 1e-7
        _near((fish(d_, h) - fish(-d_, h)) / (2 * d_), 1 - 5 * h, 1e-5, "f'(0)")
    # 錯誤 8：h < 0.2 原點不穩定、B < 0；0.2 < h < 1.352 三個、中間不穩定
    assert [k for _, k in fish_eqs(0.1)] == ["unstable", "stable"] and fish_roots(0.1)["B"] < 0
    assert [k for _, k in fish_eqs(1.0)] == ["stable", "unstable", "stable"]
    assert [k for _, k in fish_eqs(1.4)] == ["stable"]
    # B 是門檻：h = 1，x = 1.0 滅絕、x = 1.2 活
    def fish_end(x0, h, T=400.0):
        return float(solve_ivp(lambda _t, z: [fish(z[0], h)], (0, T), [x0], method="LSODA", rtol=1e-9, atol=1e-11).y[0, -1])

    assert fish_end(1.0, 1.0) < 1e-3 and abs(fish_end(1.2, 1.0) - fish_roots(1.0)["A"]) < 1e-5
    assert abs(fish_end(0.01, 0.1) - fish_roots(0.1)["A"]) < 1e-5     # h < 0.2：再少都回得來（書上說原點穩定）
    for h, T_, tol in ((1.36, 41.6, 0.05), (1.4, 16.3, 0.05), (1.5, 8.66, 0.005)):
        v = fish_time(h)
        _near(v, T_, tol, "fish time")
        ev = lambda t, z: z[0] - 0.01
        ev.terminal = True
        s = solve_ivp(lambda _t, z: [fish(z[0], h)], (0, 200), [2.4], method="LSODA", rtol=1e-10, atol=1e-12, events=ev)
        _near(float(s.t_events[0][0]), v, 1e-4, "fish time ode")
    lap("魚")

    # ---------------------------------------- sweep 的四個跳點（Δ = 0.01、floor 1e-3、容許 2 格）
    H = hyst15()
    assert len(H["up"]["jumps"]) == 1 and len(H["down"]["jumps"]) == 1, (H["up"]["jumps"], H["down"]["jumps"])
    _near(H["up"]["jumps"][0][0], 0.02, 0.021, "(7.15) 上掃")
    _near(H["down"]["jumps"][0][0], -0.26, 0.021, "(7.15) 下掃")
    F = hyst_fish()
    assert len(F["up"]["jumps"]) == 1 and len(F["down"]["jumps"]) == 1, (F["up"]["jumps"], F["down"]["jumps"])
    _near(F["up"]["jumps"][0][0], 1.36, 0.021, "魚 上掃")
    _near(F["down"]["jumps"][0][0], 0.20, 0.021, "魚 下掃")
    _near(float(F["down"]["x"][-1]), 5.0, 1e-3, "魚 終點")
    for key, v, fl in ((H, 0.9, 1e-3), (F, 1.0, 1e-3)):            # path 走得到地板、有轉折
        assert key["up"]["path"].shape[0] == len(key["up"]["values"]) + 1
    # 準靜態的第二種算法：μ 固定，從舊分支的狀態出發，真的掉下去
    assert abs(float(np.hypot(*DH.safe_orbit(model15(-0.26), (0.7, 0.0), 2000.0, n=3)[1][-1]))) < 1e-3
    H2 = hyst16(0.28)
    _near(H2["up"]["jumps"][0][0], 15 / 49, 0.021, "c=.28 上")
    _near(H2["down"]["jumps"][0][0], 5 / 27, 0.021, "c=.28 下")
    H3 = hyst16(0.2)
    _near(H3["up"]["jumps"][0][0], folds(0.2)["mu_high"], 0.021, "c=.2 上")
    _near(H3["down"]["jumps"][0][0], folds(0.2)["mu_low"], 0.021, "c=.2 下")
    assert H3["down"]["jumps"][0][2] < 2e-3, "c=.2 跌回原點"
    assert H2["down"]["jumps"][0][2] > 0.3, "c=.28 只跌回小環"
    lap("sweep")

    # ---------------------------------------- 例 7.4（錯誤 1、2）
    gam, r_s, t_s = sp.symbols("gamma r theta", real=True)
    x_s, y_s = sp.symbols("x y", real=True)
    fx = x_s * (1 - x_s ** 2 - y_s ** 2) - y_s * (1 + gam + x_s)
    fy = y_s * (1 - x_s ** 2 - y_s ** 2) + x_s * (1 + gam + x_s)
    assert sp.expand(x_s * fx + y_s * fy - (x_s ** 2 + y_s ** 2) * (1 - x_s ** 2 - y_s ** 2)) == 0
    assert sp.expand(x_s * fy - y_s * fx - (x_s ** 2 + y_s ** 2) * (1 + gam + x_s)) == 0
    J = sp.Matrix([fx, fy]).jacobian([x_s, y_s])
    Jf = sp.lambdify((x_s, y_s, gam), J)
    for g in (-0.5, -0.1, -1.0, -1.7):
        m = snic(g)
        _check_jac(m)
        for w in "AB":
            p = snic_points(g)[w]
            assert np.allclose(np.array(Jf(p[0], p[1], g), float), m.jac(p)), (g, w)
            s_ = math.sin(snic_thetas(g)[0 if w == "A" else 1])
            # 極座標 J 的特徵值 = 直角座標 J 的特徵值
            assert np.allclose(sorted(np.linalg.eigvals(snic_J(g, w)).real), sorted(np.linalg.eigvals(m.jac(p)).real), atol=1e-9)
            T_, D_ = snic_trace_det(g, w)
            _near(T_, -2.0 - s_, 1e-12, "trace")
            _near(D_, 2.0 * s_, 1e-12, "det")
        S = math.sqrt(1 - (g + 1) ** 2)
        # 錯誤 1：A 穩定節點、B 鞍點；錯誤 2：trace = −2 − √…（沒有 2 倍）
        assert m.kind("A")["kind"] == "stable node" and m.kind("B")["kind"] == "saddle", g
        _near(snic_trace_det(g, "A")[0], -2.0 - S, 1e-12, "錯誤 2")
        _near(snic_trace_det(g, "A")[1], 2.0 * S, 1e-12, "錯誤 1 det A")
        _near(snic_trace_det(g, "B")[1], -2.0 * S, 1e-12, "錯誤 1 det B")
    # 真的放一個點下去：走到 A
    for g in (-0.5, -0.1):
        _, X, _ = DH.safe_orbit(snic(g), (0.5, 0.0), 200.0, n=3)
        assert np.allclose(X[-1], snic_points(g)["A"], atol=1e-5), (g, X[-1])
        _, X, _ = DH.safe_orbit(snic(g), (0.3, -0.5), 200.0, n=3)
        assert np.allclose(X[-1], snic_points(g)["A"], atol=1e-5), (g, X[-1])
    assert np.allclose(snic_points(-0.5)["A"], (-0.5, 0.8660254), atol=1e-6)
    assert np.allclose(snic_points(-0.1)["A"], (-0.9, 0.4358899), atol=1e-6)
    assert np.allclose(snic_points(-1.0)["A"], (0.0, 1.0), atol=1e-12)
    for g, l_ in ((-0.5, 0.866), (-0.1, 0.436)):
        assert np.allclose(sorted(np.linalg.eigvals(snic_J(g, "A")).real), (-2.0, -l_), atol=6e-4)
        assert np.allclose(sorted(np.linalg.eigvals(snic_J(g, "B")).real), (-2.0, l_), atol=6e-4)
    assert np.allclose(sorted(np.linalg.eigvals(snic_J(-1.0, "A")).real), (-2.0, -1.0))
    assert np.allclose(sorted(np.linalg.eigvals(snic_J(-1.0, "B")).real), (-2.0, 1.0))
    for g in (0.5, -0.5, -2.5):
        k = snic(g).kind("O")
        assert np.allclose(k["eig"], (complex(1, -abs(1 + g)), complex(1, abs(1 + g))), atol=1e-9) and k["kind"] == "unstable focus"
    # 週期：公式、積分、(x, y) 平面上的回返
    for g, T_ in ((1.0, 3.628), (0.5, 5.620), (0.1, 13.711), (0.01, 44.318), (-2.1, 13.711), (-2.01, 44.318)):
        _near(snic_period(g), T_, 6e-4, "T")
        _near(snic_period_ode(g), snic_period(g), 1e-6, "T ode")
    q = quad(lambda t: 1.0 / theta_dot(t, 0.1), 0.0, 2 * PI, limit=400)[0]
    _near(q, snic_period(0.1), 1e-7, "T quad")
    fr = snic_fraction(0.01)
    assert 0.82 < fr < 0.84, fr
    th = snic_theta(np.linspace(0.0, snic_period(0.01), 200001), 0.01)
    ins = np.abs(th - PI) < 0.5
    _near(float(ins.mean()), fr, 2e-3, "83%")
    # r = 1 不變：起點 r ≠ 1 收斂到 1（環）
    _, X, _ = DH.safe_orbit(snic(0.5), (0.3, 0.0), 40.0, n=3)
    _near(float(np.hypot(*X[-1])), 1.0, 1e-6, "環 r=1")
    assert snic_thetas(0.01) is None and snic_thetas(-2.01) is None
    br = snic_branches()
    assert np.abs(theta_dot(br["A"][:, 1], br["A"][:, 0])).max() < 1e-9
    lap("SNIC")

    # ---------------------------------------- 結構穩定
    m = SP.lv_perturbed(0.05)
    k = C.classify(m.jac((3.0, 0.85)))
    assert np.allclose(np.abs(np.real(k["eig"])), 0.075) and abs(abs(np.imag(k["eig"][0])) - 1.595) < 6e-4 and k["kind"] == "stable focus"
    assert np.allclose(m.f((3.0, 0.85)), (0, 0), atol=1e-12)
    # 原系統 ln K 守恆、加項後不守恆
    t, X, _ = DH.safe_orbit(SP.LV, (1.0, 2.0), 20.0, n=201)
    q = SP.lv_logK(X[:, 0], X[:, 1])
    assert q.max() - q.min() < 1e-6
    t, X, _ = DH.safe_orbit(m, (1.0, 2.0), 200.0, n=201)
    assert np.allclose(X[-1], (3.0, 0.85), atol=2e-3), X[-1]
    Nc = SP.ht_hopf_N()
    assert 0.5 < 0.55 < Nc, Nc
    lap("結構穩定")

    # ---------------------------------------- 錯誤 7、10（不進字幕，公式檔要記）
    x7, m7 = sp.symbols("x mu")
    assert (m7 * x7 * (m7 ** 2 - x7 ** 2)).subs(m7, 0) == 0                 # 習題 7.2(a)：μ = 0 時整條線都是平衡點
    al, be, xl, yl = sp.symbols("alpha beta x y")
    Fl = sp.Matrix([xl * (yl - 1), al + be * yl - xl * yl])
    assert sp.simplify(Fl.subs({xl: 0, yl: -al / be})) == sp.Matrix([0, 0])
    assert sp.simplify(Fl.subs({xl: al + be, yl: 1})) == sp.Matrix([0, 0])
    JA = Fl.jacobian([xl, yl]).subs({xl: 0, yl: -al / be})
    assert set(sp.simplify(e) for e in JA.eigenvals()) == {be, sp.simplify(-(al + be) / be)}
    JB = Fl.jacobian([xl, yl]).subs({xl: al + be, yl: 1})
    assert sp.simplify(JB.trace() + al) == 0 and sp.simplify(JB.det() - (al + be)) == 0     # λ = (−α ± √(α² − 4(α + β)))/2，書上對
    assert JB.subs(al, 0).trace() == 0                                                      # α = 0：跡 = 0，中心（Lotka–Volterra），書上漏了
    # 數值：α = 0、β = 1 的 x − β ln x + y − ln y 守恆（閉軌）
    mL = Model("laser", "雷射", 182, "", lambda x, y: (x * (y - 1.0), y - x * y), lambda x, y: [[y - 1.0, x], [-y, 1.0 - x]], {"B": (1.0, 1.0)}, ((0.0, 3.0), (0.0, 3.0)), {})
    _, X, _ = DH.safe_orbit(mL, (1.5, 1.0), 20.0, n=201)
    q = X[:, 0] - np.log(X[:, 0]) + X[:, 1] - np.log(X[:, 1])
    assert q.max() - q.min() < 1e-6
    lap("錯誤 7、10")

    vb = verify_book_text()
    if vb is not None:
        assert all(vb.values()), vb
    card_values()
    print(f"ds_bifur 全部驗證通過（{time.time() - t_start:.1f}s）")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    check()
