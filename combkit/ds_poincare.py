# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_poincare.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_poincare.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 9 章 Poincaré Maps and Nonautonomous Systems in the Plane 的數學
（純 Python＋numpy／scipy，不 import manim；sympy 只在 check() 裡用；numba 用來加速，沒有 numba 時同一份程式用純 Python 跑，慢約 100 倍，長計算請靠快取）。
式子、頁碼、參數來源與書上的錯誤見 ref\md\ch09_formulas.md（相對於 manim\projects\lynch_ds）。
**場景不要在 play 或 updater 裡積分**：開頭呼叫 orbit／strobe 算好存成陣列（都不到 1 秒），或取 card_values。

一維返回映射（例 9.1–9.3、習題 9.1–9.5）
    ex1_P(r) = r/(1+2πr)（ṙ = −r²，θ̇ = 1）；ex2_P(r) = r/(r+(1−r)e^{−2π})（ṙ = r(1−r)）；mu_P(r, mu) 習題 9.3；ex4_P(r) 習題 9.5（ṙ = r(1−r²)）；ex1_rn(n, r0=1)
    rdot_P(rdot, r, T=2π) -> float  數值的返回映射（RK4 積 ṙ = rdot(r) 一圈；第二種算法，rdot 是 Python 函式）
    returns(P, r0, n) -> ndarray r_0 … r_n；cobweb(P, r0, n) -> (2n+1, 2) 蛛網折線（由對角線上的 (r0, r0) 起）
    spiral(rdot_kind, r0, turns, n=1200) -> (N,2)  平面上的軌跡（解析解）；rdot_kind "ex1"、"ex2"
    semistable() -> dict(M, Ppp, P_inside, P_outside)  非書上：ṙ = r(1−r)²：M = 1、P''(1) = 4π；semi_P(r) 數值返回映射；semi_P_fast(r) 查表版（r ∈ [0.3, 1.11]，蛛網用）
    mult_div(div, r=1.0, T=2π) -> exp(∮div dt)  沿圓環（div(r) 常數）；polar_div(rdot, r) = (1/r) d(r ṙ)/dr（數值，θ̇ 是常數時）

圓映射、環面（例 9.4、9.5）
    circle_map(q, n) -> (n,2)  單位圓上的 r_0 … r_{n−1}（r_{n+1} = e^{2πiq} r_n，r_0 = 1）；circle_phase(q, n) -> (n,) 圈數 ∈ [0,1)
    gaps(alpha, n) -> dict(max, min, n_lengths, lengths)  三間隙（n 個點把圓切開的長度，單位：圈）
    rational_approx() -> [(p, q, err), …]  1/√2 的最佳有理近似 2/3、5/7、12/17、29/41、70/99
    ex5_H(w1, w2, q10) = H（起點 p1 = .5、p2 = 1.5、q2 = 0）；ex5_flow(w1, w2, q10, t) -> (N,4) (p1,p2,q1,q2) 解析解
    ex5_section(w1, w2, q10, n) -> (n,2) 截面 q2 = 0、p2 > 0 上的 (q1, p1)；ex5_count(w1, w2, q10) -> 相異點數（2000 次內；擬週期回傳 2000）
    torus_curve(w1, w2, turns, n=2400, R=2.0, a=0.8, phase=0.0) -> (n,3)  環面上的線（θ1 繞大圓、θ2 繞小圓，比例 w1 : w2）；torus_wire(R, a, nu=24, nv=12, n=60) -> 折線串列

Hénon–Heiles、Toda（例 9.6、習題 9.7）
    hh_V(q1, q2)、toda_V(q1, q2)；ham_H(u, kind="hh")（u = (p1, p2, q1, q2)）；henon_heiles()、toda() -> dict(V, kind, saddles, tex)
    hh_section(E, n_orbits=24, n_pts=300, kind="hh") -> dict(q2, p2, idx, lam)  截面 q1 = 0、p1 > 0；idx 第幾條，lam 每條的有限時間 Lyapunov 指數（T = 3000）。快取；section_split(E, kind="hh") -> (p2, q2, p2, q2)  規則、混沌兩組點
    section_start(E, q2, p2, kind) -> u 或 None；section_q2_range(E, kind) -> (q_min, q_max)（內部那一塊）；section_area(E, kind)
    chaos_fraction(E, kind="hh", n=400) -> dict(frac, se, n, lam, sep, frac_sep, q2, p2)  混沌佔截面面積的比例：截面上均勻 n 個起點（辛面積是不變測度），
        T = 20000 的 Lyapunov（二軌跡重整化）> CHAOS_LAM 算混沌；sep、frac_sep 是第二種判準（d0 = 1e−10、不重整化、T = 3000 的分離 > 1e−4）。快取
    chaos_table() -> dict(E, frac, frac_sep, se；toda_E, toda_frac)

Duffing（k = 0.3、ω = 1.25；ẍ + kẋ − x + x³ = Γ cos ωt，式 (9.10)，α = 1、β = −1）
    duffing(k=.3, omega=1.25) -> dict(k, omega, T, M, N, O, eig_N, eig_O, focus_k, area)；duffing_f(z, t, G, k, om)；K0、OM0、T0、AREA
    orbit(z0, G, t_end, n=2000, t0=0.0, k=K0, om=OM0) -> (t, X)  X (n,2)；RK4 步長 ≤ T/400。**場景與數字用同一支**
    strobe(z0, G, n, skip=1000, phase=0.0, k, om, nsub=NSUB) -> (n,2)  相位 θ = phase 的截面上第 skip+1 … skip+n 次返回（嚴格的 t = t0 + jT，每週重設 t，不像 Program 09d）
    P(z, G, m=1, phase=0.0, k, om, nsub) -> z'；P_many(U, G, sign=1, phase=0.0, k, om, nsub) -> U'（sign = −1 反向一週）
    fixed_point(z0, G, m=1, phase=0.0, k, om) -> z  Newton（DP^m 用變分方程）；jac_P(z, G, m=1, phase=0.0, k, om) -> 2×2；multipliers(z, G, m=1, …) -> 2 個複數（實部小的在前）
    period(P, tol=1e-5, nmax=64) -> 最小週期或 None；cycle_x(G, z0=(1,0), skip=8000, m=256) -> dict(period, x, y, xmin, xmax)；cycle_orbit(G, z0=(1,0)) -> dict(period, z, t, X)  穩定環的閉軌（畫廊用）
    mu_path() -> dict(G, z, mu, G_flip)  N 側週期 1 環的兩個乘數隨 Γ（0.02…0.296，間隔 0.002）；pd_points() -> dict(G12, G24, table)；pd_more() -> dict(G48, m318, G5_10, m34, z318, z34)；ladder()  Γ 0.27–0.34 延拓的週期表
    first_method(Gs=None, z0=(1,0), skip=300, n=64) -> dict(G, r)  第一法（不回授，每個 Γ 從同一起點重來，r (len, n)）；快取
    sweep(top=.4, N=4000, nsub=200, z0=(1,0), k, om) -> dict(G, r_up, x_up, y_up, G_down, r_down, x_down, y_down)  第二法（回授）：Γ_j = top·j/N 上掃，再由 top 掃回；
        ramp_end(top, N, nsub)、coin_flips() -> dict(tops, x_end, sign, n, frac_N, runs, runs_expect, runs_sd, top_first_M)  上限 0.34–0.42、差 0.0002 的 401 次掃描（和 sweep 同一支積分器）；快取
    twin(G=.1) -> dict(N, M, half, r_N, r_M)  對稱雙胞胎 (x,y,t) → (−x,−y,t+T/2)；exer10() -> dict(G_down_jump, G_up_jump, cycles)  習題 9.10（k = 0.1）的真遲滯
    crossing_demo(G=.3) -> dict(z, t, theta, v, gap3)  (x,y) 投影的一個交點：同一點、不同相位、不同速度；(x,y,θ) 裡差 gap3
    lyapunov_map(G, n=40000, skip=500, nsub=300, z0=(1,0)) -> dict(per_return, per_time)  二軌跡法；lyapunov_qr(G, n=20000) -> (λ1, λ2)（每單位時間，變分方程＋QR）；快取
    attractor(G=.5, n=4000, phases=8) -> (n, phases, 2)  同一批點在各相位的樣子（第 j 欄的相位 2πj/phases）；快取
    attractor_loop(G=.5, n=4000, phases=60) -> (n−1, phases+1, 2)  同一批點連續走完一週（給 DD.PointCloud2D.from_points）；attractor_box(G=.5, n=4000, phases=8) -> dict(x, y, xpos)
    saddle(G, k, om, phase=0.0) -> dict(z, mu_u, mu_s, v_u, v_s)  Newton 由線性響應 A = Γ/(−ω²−1+ikω) 出發（從 (0,0) 起會發散）
    manifold(z, v, G, sign, L=9.0, lam=None, dmax=.02, nsub=200, k, om, phase=0.0) -> (N,2)  基本段迭代＋自動細分；sign = 1 W^U、−1 W^S（用反向週期映射），lam 是該方向每次映射的放大倍率
    manifolds(G, L=9.0) -> dict(Wu_r, Wu_l, Ws_r, Ws_l, z)  四支（r：往 N 那一側）；快取
    crossings(A, B) -> (n, 點 (n,2))  兩條折線的交點
    gap(G, …) -> dict(s, d, min)  W^U 到 W^S 的帶號距離（基本段上）；first_tangency() -> dict(G, lo, hi, G_fine, melnikov, ratio, …)  首次相切（二分）；快取
    melnikov(k=.3, omega=1.25) -> Γ_c = 4k cosh(πω/2)/(3√2 πω)
    pendulum_section() -> dict(n, distinct, wmin, wmax)  習題 9.9

馬蹄（非書上的參數；形狀照教科書）
    horseshoe_shape(s, n=160, urange=(0,1)) -> (2n+12,2)  單位正方形的邊界（u 只取 urange 那一段）在形變中的樣子：s ∈ [0,1] 拉長壓扁，s ∈ [1,2] 摺成 U
    horseshoe_map(p) -> p'（完成形變的映射；只對落在兩條直腿的點有意義）；horseshoe_stage(n) -> dict(V, H, cells, ratio_x, ratio_y, dim_x)  第 n 代：V 直條、H 橫條、cells 交集的矩形 (x0,x1,y0,y1)
    HS_L、HS_B：長度、厚度倍率

card_values(*parts)：V = D9.card_values("ex1")["ex1"]；part 名 ex1、ex2、exer、semi、circle、ex5、hh、chaos、toda、duffing、gallery、pd、mu、g05、lyap、sweep、coin、twin、exer10、saddle、tangency、crossing、horseshoe、pend、prog
check()：`python utils/ds_poincare.py` 印出「ds_poincare 全部驗證通過」（快取都在的時候少於 40 秒；第一次要編譯 numba、建快取，約多 15 分鐘）。
"""
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

if __name__ == "__main__":              # numba 的快取記著模組名（utils.ds_poincare、combkit.ds_poincare），直接執行時也要找得到
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

try:
    from numba import njit
    HAVE_NUMBA = True
except Exception:  # noqa: BLE001
    HAVE_NUMBA = False

    def njit(*a, **k):
        if a and callable(a[0]):
            return a[0]
        return lambda f: f

CACHE = Path(__file__).resolve().parent / "cache"
TAU = 2.0 * math.pi
K0, OM0 = 0.3, 1.25
T0 = TAU / OM0
AREA = math.exp(-K0 * T0)          # 每次返回面積的倍率
NSUB = 400                         # 每週 RK4 步數
CHAOS_LAM = 0.0035                 # chaos_fraction 的 Lyapunov 門檻（T = 20000；分布的谷，見 check）
SECTION_LAM = 0.008                # hh_section 的 lam（T = 3000）分規則、混沌的門檻
_MEMO = {}


def _memo(key, build):
    if key not in _MEMO:
        _MEMO[key] = build()
    return _MEMO[key]


def _cached(name, version, build):
    """長計算的 .npz 快取：version 改了就重算。"""
    def load():
        path = CACHE / f"{name}.npz"
        if path.exists():
            d = np.load(path)
            if int(d["version"]) == version:
                return {k: d[k] for k in d.files if k != "version"}
        out = build()
        CACHE.mkdir(exist_ok=True)
        np.savez_compressed(path, version=version, **out)
        return out
    return _memo(name, load)


# ---------------------------------------------------------------- 一維返回映射
def ex1_P(r):
    return r / (1.0 + TAU * r)


def ex1_rn(n, r0=1.0):
    return r0 / (1.0 + TAU * n * r0)


def ex2_P(r):
    return r / (r + (1.0 - r) * math.exp(-TAU))


def mu_P(r, mu):
    return mu * r / (r + math.exp(-TAU * mu) * (mu - r))


def ex4_P(r):
    return np.sqrt(r * r / (r * r + math.exp(-2 * TAU) * (1.0 - r * r)))


def rdot_P(rdot, r, T=TAU, n=2000):
    """RK4 積 ṙ = rdot(r)，時間 T。第二種算法。"""
    h = T / n
    for _ in range(n):
        k1 = rdot(r)
        k2 = rdot(r + h / 2 * k1)
        k3 = rdot(r + h / 2 * k2)
        k4 = rdot(r + h * k3)
        r += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return r


def returns(P, r0, n):
    out = [float(r0)]
    for _ in range(n):
        out.append(float(P(out[-1])))
    return np.array(out)


def cobweb(P, r0, n):
    """(r0, r0) → (r0, P(r0)) → (P(r0), P(r0)) → …，共 2n+1 點。"""
    pts = [(float(r0), float(r0))]
    r = float(r0)
    for _ in range(n):
        q = float(P(r))
        pts += [(r, q), (q, q)]
        r = q
    return np.array(pts)


def spiral(kind, r0, turns, n=1200):
    """kind "ex1"：ṙ = −r²；"ex2"：ṙ = r(1−r)；θ̇ = 1。解析解。"""
    t = np.linspace(0.0, TAU * turns, n)
    if kind == "ex1":
        r = r0 / (1.0 + r0 * t)
    elif kind == "ex2":
        r = r0 / (r0 + (1.0 - r0) * np.exp(-t))
    else:
        raise ValueError(kind)
    return np.column_stack([r * np.cos(t), r * np.sin(t)])


def semi_rdot(r):
    return r * (1.0 - r) ** 2


def semi_P(r):
    return rdot_P(semi_rdot, float(r))


def semistable():
    """ṙ = r(1−r)²、θ̇ = 1：P(1) = 1、M = P'(1) = 1、P''(1) = 4π：裡面吸、外面推。"""
    def build():
        e = 1e-3
        P1 = semi_P(1.0)
        M = (semi_P(1 + e) - semi_P(1 - e)) / (2 * e)
        Ppp = (semi_P(1 + e) - 2 * P1 + semi_P(1 - e)) / (e * e)
        return dict(M=M, Ppp=Ppp, P1=P1, P_inside=semi_P(0.9), P_outside=semi_P(1.05))
    return _memo("semi", build)


def semi_P_fast(r):
    """semi_P 的查表版（r ∈ [0.3, 1.11]，給蛛網每格重算用；r 大於約 1.115 時一圈內會爆掉）。"""
    R, Y = _memo("semi_table", lambda: (lambda q: (q, np.array([rdot_P(semi_rdot, float(v), n=400) for v in q])))(np.linspace(0.3, 1.11, 2101)))
    return np.interp(r, R, Y)


def polar_div(rdot, r, e=1e-5):
    """θ̇ 是常數時 div = (1/r) d(r ṙ)/dr（中央差分）。"""
    return ((r + e) * rdot(r + e) - (r - e) * rdot(r - e)) / (2 * e * r)


def mult_div(div, r=1.0, T=TAU):
    """圓環上 div 是常數：M = exp(div·T)。"""
    return math.exp(float(div(r)) * T)


# ---------------------------------------------------------------- 圓映射、環面
def circle_phase(q, n):
    return np.mod(np.arange(n) * float(q), 1.0)


def circle_map(q, n):
    a = TAU * circle_phase(q, n)
    return np.column_stack([np.cos(a), np.sin(a)])


def gaps(alpha, n):
    a = np.sort(circle_phase(alpha, n))
    g = np.diff(np.r_[a, a[0] + 1.0])
    u = np.unique(np.round(g, 9))
    return dict(max=float(g.max()), min=float(g.min()), n_lengths=int(len(u)), lengths=u)


def rational_approx():
    a = 1.0 / 2 ** 0.5
    return [(p, q, abs(p / q - a)) for p, q in ((2, 3), (5, 7), (12, 17), (29, 41), (70, 99))]


def ex5_H(w1, w2, q10):
    return w1 / 2 * (0.25 + q10 ** 2) + w2 / 2 * 2.25


def ex5_flow(w1, w2, q10, t):
    t = np.asarray(t, float)
    z1 = (q10 + 0.5j) * np.exp(-1j * w1 * t)
    z2 = 1.5j * np.exp(-1j * w2 * t)
    return np.column_stack([z1.imag, z2.imag, z1.real, z2.real])


def ex5_section(w1, w2, q10, n):
    T = TAU / w2
    z = (q10 + 0.5j) * np.exp(-1j * w1 * T * np.arange(n))
    return np.column_stack([z.real, z.imag])


def ex5_count(w1, w2, q10, n=2000):
    return int(len(np.unique(np.round(ex5_section(w1, w2, q10, n), 6), axis=0)))


def torus_curve(w1, w2, turns, n=2400, R=2.0, a=0.8, phase=0.0):
    t = np.linspace(0.0, TAU * turns, n)
    th, ph = w1 * t + phase, w2 * t
    return np.column_stack([(R + a * np.cos(ph)) * np.cos(th), (R + a * np.cos(ph)) * np.sin(th), a * np.sin(ph)])


def torus_wire(R=2.0, a=0.8, nu=24, nv=12, n=60):
    runs = []
    s = np.linspace(0, TAU, n)
    for th in np.linspace(0, TAU, nu, endpoint=False):
        runs.append(np.column_stack([(R + a * np.cos(s)) * np.cos(th), (R + a * np.cos(s)) * np.sin(th), a * np.sin(s)]))
    s = np.linspace(0, TAU, 2 * n)
    for ph in np.linspace(0, TAU, nv, endpoint=False):
        runs.append(np.column_stack([(R + a * np.cos(ph)) * np.cos(s), (R + a * np.cos(ph)) * np.sin(s), a * np.sin(ph) + 0 * s]))
    return runs


# ---------------------------------------------------------------- Hénon–Heiles、Toda
_S3 = 3.0 ** 0.5


def hh_V(q1, q2):
    return 0.5 * (q1 * q1 + q2 * q2) + q1 * q1 * q2 - q2 ** 3 / 3.0


def toda_V(q1, q2):
    return (np.exp(2 * q2 + 2 * _S3 * q1) + np.exp(2 * q2 - 2 * _S3 * q1) + np.exp(-4 * q2)) / 24.0 - 0.125


def ham_H(u, kind="hh"):
    p1, p2, q1, q2 = u
    return 0.5 * (p1 * p1 + p2 * p2) + (hh_V(q1, q2) if kind == "hh" else toda_V(q1, q2))


def henon_heiles():
    return dict(V=hh_V, kind="hh", saddles=((0.0, 1.0), (_S3 / 2, -0.5), (-_S3 / 2, -0.5)), E_escape=1 / 6)


def toda():
    return dict(V=toda_V, kind="toda", saddles=(), E_escape=math.inf)


@njit(cache=True)
def _force(x, y, kind):
    if kind == 0:
        return -x - 2.0 * x * y, -y - x * x + y * y
    s = 2.0 * 1.7320508075688772
    a = np.exp(2.0 * y + s * x) / 24.0
    b = np.exp(2.0 * y - s * x) / 24.0
    c = np.exp(-4.0 * y) / 24.0
    return -s * (a - b), -(2.0 * a + 2.0 * b - 4.0 * c)


@njit(cache=True)
def _rk_ham(p1, p2, x, y, h, kind):
    """(p1, p2, q1, q2) 一步 RK4。"""
    ax1, ay1 = _force(x, y, kind)
    p1a = p1 + h / 2 * ax1
    p2a = p2 + h / 2 * ay1
    xa = x + h / 2 * p1
    ya = y + h / 2 * p2
    ax2, ay2 = _force(xa, ya, kind)
    p1b = p1 + h / 2 * ax2
    p2b = p2 + h / 2 * ay2
    xb = x + h / 2 * p1a
    yb = y + h / 2 * p2a
    ax3, ay3 = _force(xb, yb, kind)
    p1c = p1 + h * ax3
    p2c = p2 + h * ay3
    xc = x + h * p1b
    yc = y + h * p2b
    ax4, ay4 = _force(xc, yc, kind)
    return (p1 + h / 6 * (ax1 + 2 * ax2 + 2 * ax3 + ax4), p2 + h / 6 * (ay1 + 2 * ay2 + 2 * ay3 + ay4),
            x + h / 6 * (p1 + 2 * p1a + 2 * p1b + p1c), y + h / 6 * (p2 + 2 * p2a + 2 * p2b + p2c))


@njit(cache=True)
def _ham_section(p1, p2, x, y, h, nmax, kind, maxp):
    """截面 q1 = 0、p1 > 0 的點 (q2, p2)，線性內插的再一步牛頓修正（Hénon 的辦法：對 q1 積分會更準，h 小就夠了）。"""
    out = np.zeros((maxp, 2))
    m = 0
    for _ in range(nmax):
        p1n, p2n, xn, yn = _rk_ham(p1, p2, x, y, h, kind)
        if x < 0.0 <= xn and p1n > 0.0:
            s = -x / (xn - x)                       # 線性
            a, b, c, d = _rk_ham(p1, p2, x, y, s * h, kind)     # 一次修正
            s2 = s - c / (a * h)
            a, b, c, d = _rk_ham(p1, p2, x, y, s2 * h, kind)
            out[m, 0] = d
            out[m, 1] = b
            m += 1
            if m >= maxp:
                break
        p1, p2, x, y = p1n, p2n, xn, yn
        if abs(x) + abs(y) > 50.0:
            break
    return out[:m]


@njit(cache=True)
def _ham_lyap(p1, p2, x, y, h, nsteps, every, d0, kind):
    """二軌跡（每 every 步拉回距離 d0）的有限時間 Lyapunov 指數；逃走回傳 −1。"""
    a, b, c, d = p1 + d0, p2, x, y
    s = 0.0
    for i in range(1, nsteps + 1):
        p1, p2, x, y = _rk_ham(p1, p2, x, y, h, kind)
        a, b, c, d = _rk_ham(a, b, c, d, h, kind)
        if i % every == 0:
            e1, e2, e3, e4 = a - p1, b - p2, c - x, d - y
            r = np.sqrt(e1 * e1 + e2 * e2 + e3 * e3 + e4 * e4)
            s += np.log(r / d0)
            f = d0 / r
            a, b, c, d = p1 + e1 * f, p2 + e2 * f, x + e3 * f, y + e4 * f
            if abs(x) + abs(y) > 50.0:
                return -1.0
    return s / (nsteps * h)


@njit(cache=True)
def _ham_sep(p1, p2, x, y, h, nsteps, d0, kind):
    """不重整化：差 d0 的兩條，nsteps 之後的距離。"""
    a, b, c, d = p1 + d0, p2, x, y
    for _ in range(nsteps):
        p1, p2, x, y = _rk_ham(p1, p2, x, y, h, kind)
        a, b, c, d = _rk_ham(a, b, c, d, h, kind)
    e1, e2, e3, e4 = a - p1, b - p2, c - x, d - y
    return np.sqrt(e1 * e1 + e2 * e2 + e3 * e3 + e4 * e4)


def section_q2_range(E, kind="hh"):
    """截面 q1 = 0 上 V(0, q2) ≤ E 的內部區間（含 q2 = 0 的那一塊）。"""
    V = (lambda q: hh_V(0.0, q)) if kind == "hh" else (lambda q: toda_V(0.0, q))
    if kind == "hh":
        hi = 1.0 if E >= 1 / 6 else brentq(lambda q: V(q) - E, 0.0, 1.0)
    else:
        hi = brentq(lambda q: V(q) - E, 0.0, 8.0)
    lo = brentq(lambda q: V(q) - E, -8.0, 0.0)
    return lo, hi


def section_start(E, q2, p2, kind="hh"):
    V = hh_V(0.0, q2) if kind == "hh" else toda_V(0.0, q2)
    a = 2 * (E - V) - p2 * p2
    if a <= 0:
        return None
    return np.array([a ** 0.5, p2, 0.0, q2])


def section_area(E, kind="hh"):
    V = (lambda q: hh_V(0.0, q)) if kind == "hh" else (lambda q: toda_V(0.0, q))
    lo, hi = section_q2_range(E, kind)
    q = np.linspace(lo, hi, 4001)
    y = 2 * np.sqrt(np.maximum(2 * (E - V(q)), 0.0))
    return float(np.trapezoid(y, q)) if hasattr(np, "trapezoid") else float(np.trapz(y, q))   # numpy 1.23.5 沒有 trapezoid


def _uniform_starts(E, n, kind, seed):
    rng = np.random.default_rng(seed)
    lo, hi = section_q2_range(E, kind)
    pm = (2 * E) ** 0.5
    out = []
    while len(out) < n:
        q, p = rng.uniform(lo, hi), rng.uniform(-pm, pm)
        u = section_start(E, q, p, kind)
        if u is not None:
            out.append(u)
    return np.array(out)


def _kind(kind):
    return 0 if kind == "hh" else 1


def hh_section(E, n_orbits=24, n_pts=300, kind="hh"):
    """截面的點：n_orbits 條，起點一半在 p2 = 0 的線上、一半在 q2 = 0 的線上。"""
    def build():
        lo, hi = section_q2_range(E, kind)
        pm = (2 * E) ** 0.5
        n1 = n_orbits - n_orbits // 3
        starts = [(q, 0.0) for q in lo + (hi - lo) * (np.arange(n1) + 0.5) / n1] + [(0.0, p) for p in pm * (np.arange(n_orbits // 3) + 0.5) / (n_orbits // 3)]
        Q, Pp, I, L = [], [], [], []
        k = _kind(kind)
        for i, (q, p) in enumerate(starts):
            u = section_start(E, q, p, kind)
            if u is None:
                continue
            S = _ham_section(*u, 0.01, 4000000, k, n_pts)
            Q.append(S[:, 0])
            Pp.append(S[:, 1])
            I.append(np.full(len(S), i))
            L.append(_ham_lyap(*u, 0.02, 150000, 50, 1e-9, k))
        return dict(q2=np.concatenate(Q).astype(np.float32), p2=np.concatenate(Pp).astype(np.float32), idx=np.concatenate(I).astype(np.int16), lam=np.array(L))
    return _cached(f"sec_{kind}_{int(round(E * 1e6))}_{n_orbits}_{n_pts}", 1, build)


def section_split(E, kind="hh", lam=SECTION_LAM):
    """hh_section 的點依每條的指數分成規則、混沌兩組 -> (p2, q2, p2, q2)。"""
    c = hh_section(E, kind=kind)
    ch = c["lam"][c["idx"]] > lam
    return c["p2"][~ch], c["q2"][~ch], c["p2"][ch], c["q2"][ch]


def chaos_fraction(E, kind="hh", n=400):
    def build():
        U = _uniform_starts(E, n, kind, 17)
        k = _kind(kind)
        lam = np.array([_ham_lyap(*u, 0.02, 1000000, 50, 1e-9, k) for u in U])
        sep = np.array([_ham_sep(*u, 0.02, 150000, 1e-10, k) for u in U])
        return dict(lam=lam, sep=sep, q2=U[:, 3], p2=U[:, 1])
    d = dict(_cached(f"chaos_{kind}_{int(round(E * 1e6))}_{n}", 1, build))
    d["frac"] = float(np.mean(d["lam"] > CHAOS_LAM))
    d["frac_sep"] = float(np.mean(d["sep"] > 1e-4))
    d["n"] = n
    d["se"] = float((d["frac"] * (1 - d["frac"]) / n) ** 0.5)
    return d


HH_ES = (1 / 12, 1 / 10, 1 / 8, 1 / 7, 1 / 6)
TODA_ES = (1 / 24, 1 / 8, 1 / 6, 1.0)


def chaos_table():
    A = [chaos_fraction(E) for E in HH_ES]
    B = [chaos_fraction(E, "toda") for E in TODA_ES]
    return dict(E=np.array(HH_ES), frac=np.array([a["frac"] for a in A]), frac_sep=np.array([a["frac_sep"] for a in A]), se=np.array([a["se"] for a in A]),
                toda_E=np.array(TODA_ES), toda_frac=np.array([b["frac"] for b in B]), toda_sep=np.array([b["frac_sep"] for b in B]))


# ---------------------------------------------------------------- Duffing
@njit(cache=True)
def _adv(x, y, t, G, k, om, h, n):
    for _ in range(n):
        k1x = y
        k1y = x - k * y - x ** 3 + G * np.cos(om * t)
        x2 = x + h / 2 * k1x
        y2 = y + h / 2 * k1y
        t2 = t + h / 2
        k2x = y2
        k2y = x2 - k * y2 - x2 ** 3 + G * np.cos(om * t2)
        x3 = x + h / 2 * k2x
        y3 = y + h / 2 * k2y
        k3x = y3
        k3y = x3 - k * y3 - x3 ** 3 + G * np.cos(om * t2)
        x4 = x + h * k3x
        y4 = y + h * k3y
        t4 = t + h
        k4x = y4
        k4y = x4 - k * y4 - x4 ** 3 + G * np.cos(om * t4)
        x += h / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
        y += h / 6 * (k1y + 2 * k2y + 2 * k3y + k4y)
        t += h
    return x, y


@njit(cache=True)
def _strobe(x, y, t0, G, k, om, nsub, skip, n):
    h = 2 * np.pi / om / nsub
    for _ in range(skip):
        x, y = _adv(x, y, t0, G, k, om, h, nsub)
    out = np.zeros((n, 2))
    for i in range(n):
        x, y = _adv(x, y, t0, G, k, om, h, nsub)
        out[i, 0] = x
        out[i, 1] = y
    return out


@njit(cache=True)
def _samples(x, y, t0, dt, G, k, om, m, n):
    out = np.zeros((n, 2))
    out[0, 0] = x
    out[0, 1] = y
    h = dt / m
    for i in range(1, n):
        x, y = _adv(x, y, t0 + (i - 1) * dt, G, k, om, h, m)
        out[i, 0] = x
        out[i, 1] = y
    return out


@njit(cache=True)
def _map_many(U, G, k, om, nsub, sign, t0, n):
    h = sign * 2 * np.pi / om / nsub
    V = U.copy()
    for i in range(U.shape[0]):
        x, y = U[i, 0], U[i, 1]
        for _ in range(n):
            x, y = _adv(x, y, t0, G, k, om, h, nsub)
        V[i, 0] = x
        V[i, 1] = y
    return V


@njit(cache=True)
def _var(x, y, t0, G, k, om, nsub, n):
    """走 n 週，同時積變分方程；回傳 x, y, J（2×2）。"""
    h = 2 * np.pi / om / nsub
    a, b, c, d = 1.0, 0.0, 0.0, 1.0            # J = [[a, b], [c, d]]：a、b 是 δx，c、d 是 δy
    for _per in range(n):
        t = t0
        for _ in range(nsub):
            # (x, y, a, c) 與 (b, d) 一起走 RK4
            q = 1.0 - 3.0 * x * x
            k1x, k1y = y, x - k * y - x ** 3 + G * np.cos(om * t)
            k1a, k1c, k1b, k1d = c, q * a - k * c, d, q * b - k * d
            x2, y2 = x + h / 2 * k1x, y + h / 2 * k1y
            a2, c2, b2, d2 = a + h / 2 * k1a, c + h / 2 * k1c, b + h / 2 * k1b, d + h / 2 * k1d
            t2 = t + h / 2
            q = 1.0 - 3.0 * x2 * x2
            k2x, k2y = y2, x2 - k * y2 - x2 ** 3 + G * np.cos(om * t2)
            k2a, k2c, k2b, k2d = c2, q * a2 - k * c2, d2, q * b2 - k * d2
            x3, y3 = x + h / 2 * k2x, y + h / 2 * k2y
            a3, c3, b3, d3 = a + h / 2 * k2a, c + h / 2 * k2c, b + h / 2 * k2b, d + h / 2 * k2d
            q = 1.0 - 3.0 * x3 * x3
            k3x, k3y = y3, x3 - k * y3 - x3 ** 3 + G * np.cos(om * t2)
            k3a, k3c, k3b, k3d = c3, q * a3 - k * c3, d3, q * b3 - k * d3
            x4, y4 = x + h * k3x, y + h * k3y
            a4, c4, b4, d4 = a + h * k3a, c + h * k3c, b + h * k3b, d + h * k3d
            t4 = t + h
            q = 1.0 - 3.0 * x4 * x4
            k4x, k4y = y4, x4 - k * y4 - x4 ** 3 + G * np.cos(om * t4)
            k4a, k4c, k4b, k4d = c4, q * a4 - k * c4, d4, q * b4 - k * d4
            x += h / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
            y += h / 6 * (k1y + 2 * k2y + 2 * k3y + k4y)
            a += h / 6 * (k1a + 2 * k2a + 2 * k3a + k4a)
            c += h / 6 * (k1c + 2 * k2c + 2 * k3c + k4c)
            b += h / 6 * (k1b + 2 * k2b + 2 * k3b + k4b)
            d += h / 6 * (k1d + 2 * k2d + 2 * k3d + k4d)
            t += h
    return x, y, np.array([[a, b], [c, d]])


def duffing(k=K0, omega=OM0):
    T = TAU / omega
    disc = complex(k * k - 8.0) ** 0.5
    return dict(k=k, omega=omega, T=T, M=(-1.0, 0.0), N=(1.0, 0.0), O=(0.0, 0.0), eig_N=((-k + disc) / 2, (-k - disc) / 2),
                eig_O=((-k + (k * k + 4) ** 0.5) / 2, (-k - (k * k + 4) ** 0.5) / 2), focus_k=2 * 2 ** 0.5, area=math.exp(-k * T))


def duffing_f(z, t, G, k=K0, om=OM0):
    x, y = z
    return np.array([y, x - k * y - x ** 3 + G * math.cos(om * t)])


def orbit(z0, G, t_end, n=2000, t0=0.0, k=K0, om=OM0):
    dt = t_end / (n - 1)
    m = max(1, int(math.ceil(dt / (TAU / om / NSUB))))
    return t0 + np.arange(n) * dt, _samples(float(z0[0]), float(z0[1]), float(t0), float(dt), float(G), float(k), float(om), m, n)


def strobe(z0, G, n, skip=1000, phase=0.0, k=K0, om=OM0, nsub=NSUB):
    return _strobe(float(z0[0]), float(z0[1]), float(phase) / om, float(G), float(k), float(om), int(nsub), int(skip), int(n))


def P(z, G, m=1, phase=0.0, k=K0, om=OM0, nsub=NSUB):
    return _strobe(float(z[0]), float(z[1]), float(phase) / om, float(G), float(k), float(om), int(nsub), int(m) - 1, 1)[0]


def P_many(U, G, sign=1, phase=0.0, k=K0, om=OM0, nsub=NSUB):
    return _map_many(np.asarray(U, float), float(G), float(k), float(om), int(nsub), float(sign), float(phase) / om, 1)


def jac_P(z, G, m=1, phase=0.0, k=K0, om=OM0, nsub=NSUB):
    return _var(float(z[0]), float(z[1]), float(phase) / om, float(G), float(k), float(om), int(nsub), int(m))[2]


def fixed_point(z0, G, m=1, phase=0.0, k=K0, om=OM0, nsub=NSUB, iters=40):
    z = np.array(z0, float)
    for _ in range(iters):
        x, y, J = _var(float(z[0]), float(z[1]), float(phase) / om, float(G), float(k), float(om), int(nsub), int(m))
        dz = np.linalg.solve(J - np.eye(2), np.array([x, y]) - z)
        z = z - dz
        if math.hypot(*dz) < 1e-12:
            return z
    raise ValueError(f"Newton 沒有收斂 G={G} m={m}")


def multipliers(z, G, m=1, phase=0.0, k=K0, om=OM0, nsub=NSUB):
    w = np.linalg.eigvals(jac_P(z, G, m, phase, k, om, nsub))
    return w[np.argsort(w.real)]


def period(P_, tol=1e-5, nmax=64):
    for p in range(1, nmax + 1):
        if np.max(np.abs(P_[p:] - P_[:-p])) < tol:
            return p
    return None


def cycle_x(G, z0=(1.0, 0.0), skip=8000, m=256, k=K0, om=OM0, nsub=NSUB):
    Q = strobe(z0, G, m, skip, 0.0, k, om, nsub)
    p = period(Q, 1e-6)
    return dict(period=p, x=np.sort(Q[:p, 0]) if p else Q[:, 0], y=Q[:p, 1] if p else Q[:, 1], xmin=float(Q[:, 0].min()), xmax=float(Q[:, 0].max()))


def cycle_orbit(G, z0=(1.0, 0.0), skip=8000, n_per=240, k=K0, om=OM0):
    """穩定週期環：回傳 dict(period, z (p,2) 截面點, t, X (n_per·p+1, 2) 閉軌)。"""
    Q = strobe(z0, G, 256, skip, 0.0, k, om)
    p = period(Q, 1e-6)
    t, X = orbit(Q[-1], G, p * TAU / om, n_per * p + 1, 0.0, k, om)
    return dict(period=p, z=Q[-p:], t=t, X=X)


def mu_path():
    """N 側週期 1 環：Γ 由 0.02 走到 0.296，兩個乘數。G_real：判別式變號；G_flip：μ₁ = −1。"""
    def build():
        Gs = np.round(np.arange(0.02, 0.2961, 0.002), 6)
        z = np.array([1.0, 0.0])
        Z, Mu = [], []
        for G in Gs:
            z = fixed_point(z, G)
            Z.append(z.copy())
            Mu.append(multipliers(z, G))
        Z, Mu = np.array(Z), np.array(Mu)

        def z_at(G):
            i = int(np.argmin(np.abs(Gs - G)))
            return fixed_point(Z[i], G)

        def disc(G):
            J = jac_P(z_at(G), G)
            return np.trace(J) ** 2 - 4 * np.linalg.det(J)
        i = int(np.argmax(np.abs(Mu[:, 0].imag) < 1e-9))
        G_real = brentq(disc, Gs[i - 1], Gs[i], xtol=1e-6)
        G_flip = brentq(lambda G: multipliers(z_at(G), G)[0].real + 1.0, 0.285, 0.29, xtol=1e-6)
        return dict(G=Gs, z=Z, mu=Mu, G_real=G_real, G_flip=G_flip)
    return _memo("mu_path", build)


def pd_points():
    """週期 2 環（從 Γ = 0.30 延拓）的 P² 乘數；過 −1 的 Γ。"""
    def build():
        z = strobe((1.0, 0.0), 0.30, 1, 5000)[0]
        table = {}
        for G in (0.30, 0.305, 0.308, 0.31, 0.311, 0.312, 0.3125, 0.313, 0.3135):
            z = fixed_point(z, G, 2)
            table[G] = (z.copy(), multipliers(z, G, 2))
        z12 = table[0.3125][0]

        def f(G):
            return multipliers(fixed_point(z12, G, 2), G, 2)[0].real + 1.0
        G24 = brentq(f, 0.3125, 0.313, xtol=1e-6)
        return dict(table=table, G24=G24, G12=mu_path()["G_flip"])
    return _memo("pd", build)


def first_method(Gs=None, z0=(1.0, 0.0), skip=300, n=64, nsub=200):
    def build(G_):
        R = np.zeros((len(G_), n), np.float32)
        for i, G in enumerate(G_):
            Q = strobe(z0, float(G), n, skip, 0.0, K0, OM0, nsub)
            R[i] = np.hypot(Q[:, 0], Q[:, 1])
        return dict(G=np.asarray(G_, float), r=R)
    if Gs is not None:
        return build(np.asarray(Gs, float))
    return _cached("first_method", 1, lambda: build(np.round(np.arange(0.0, 1.0001, 0.0025), 6)))


@njit(cache=True)
def _ramp(a, b, Gs, k, om, nsub):
    """Γ 走過 Gs：每個值走一週；回傳每週末的 (x, y)。"""
    h = 2 * np.pi / om / nsub
    out = np.zeros((len(Gs), 2))
    for j in range(len(Gs)):
        a, b = _adv(a, b, 0.0, Gs[j], k, om, h, nsub)
        out[j, 0] = a
        out[j, 1] = b
    return out


@njit(cache=True)
def _ramp_end(a, b, top, N, k, om, nsub):
    h = 2 * np.pi / om / nsub
    for j in range(N):
        a, b = _adv(a, b, 0.0, top * j / N, k, om, h, nsub)
    for j in range(N):
        a, b = _adv(a, b, 0.0, top * (N - j) / N, k, om, h, nsub)
    return a, b


def sweep(top=0.4, N=4000, nsub=200, z0=(1.0, 0.0), k=K0, om=OM0):
    """第二法：Γ_j = top·j/N（j = 0…N−1）上掃，再 Γ = top·(N−j)/N 掃回；和 coin_flips 同一支積分器。top 落在 COIN_TOPS 的格點上就用那個浮點數（結果和 coin_flips 一致）。"""
    i = int(np.argmin(np.abs(COIN_TOPS - top)))
    if abs(COIN_TOPS[i] - top) < 1e-9:
        top = float(COIN_TOPS[i])
    Gu = top * np.arange(N) / N
    Gd = top * (N - np.arange(N)) / N
    U = _ramp(float(z0[0]), float(z0[1]), Gu, float(k), float(om), int(nsub))
    D = _ramp(float(U[-1, 0]), float(U[-1, 1]), Gd, float(k), float(om), int(nsub))
    return dict(G=Gu, r_up=np.hypot(U[:, 0], U[:, 1]), x_up=U[:, 0], y_up=U[:, 1], G_down=Gd, r_down=np.hypot(D[:, 0], D[:, 1]), x_down=D[:, 0], y_down=D[:, 1])


COIN_TOPS = np.arange(0.34, 0.4201, 0.0002)        # 不要 round：混沌對最後一位都敏感，0.4 就是 COIN_TOPS[300] = 0.3999999999999934


def coin_flips():
    def build():
        tops = COIN_TOPS
        res = np.array([_ramp_end(1.0, 0.0, float(t), 4000, K0, OM0, 200)[0] for t in tops])
        return dict(tops=tops, x_end=res)
    d = dict(_cached("coin", 2, build))
    s = np.sign(d["x_end"]).astype(int)
    n = len(s)
    p = float(np.mean(s > 0))
    runs = 1 + int(np.sum(s[1:] != s[:-1]))
    d.update(sign=s, n=n, frac_N=p, runs=runs, runs_expect=1 + 2 * (n - 1) * p * (1 - p), runs_sd=(4 * n * p * (1 - p) * (1 - 3 * p * (1 - p))) ** 0.5, top_first_M=float(d["tops"][int(np.argmax(s < 0))]))
    return d


def twin(G=0.1):
    def build():
        zN = fixed_point(strobe((1.0, 0.0), G, 1, 1000)[0], G)
        zM = fixed_point(strobe((-1.0, 0.0), G, 1, 1000)[0], G)
        hx = _adv(float(zN[0]), float(zN[1]), 0.0, float(G), K0, OM0, T0 / 800, 400)
        return dict(N=zN, M=zM, half=-np.array(hx), r_N=float(np.hypot(*zN)), r_M=float(np.hypot(*zM)))
    return _memo(f"twin{G}", build)


def exer10():
    """習題 9.10：k = 0.1：上掃 Γ 由 0 到 0.1、下掃回來的跳點；Γ = 0.07 的兩個環。"""
    def build():
        Gs = np.linspace(0.0, 0.1, 2000)
        U = _ramp(1.0, 0.0, Gs, 0.1, OM0, 400)
        D = _ramp(float(U[-1, 0]), float(U[-1, 1]), Gs[::-1], 0.1, OM0, 400)[::-1]
        ru, rd = np.hypot(U[:, 0], U[:, 1]), np.hypot(D[:, 0], D[:, 1])
        iu = int(np.argmax(np.abs(np.diff(ru))))
        id_ = int(np.argmax(np.abs(np.diff(rd))))
        hi, lo = strobe((1.16, 0.112), 0.07, 64, 2000, 0.0, 0.1), strobe((0.585, 0.29), 0.07, 64, 2000, 0.0, 0.1)
        return dict(G=Gs, r_up=ru, r_down=rd, G_down_jump=float(Gs[iu]), G_up_jump=float(Gs[id_]), big=hi[0], small=lo[0], p_big=period(hi), p_small=period(lo), r_big=float(np.hypot(*hi[0])), r_small=float(np.hypot(*lo[0])))
    return _memo("exer10", build)


def _seg_cross(A, B):
    """兩條折線（(n,2)、(m,2)）的交點；A 的線段對 B 的線段，先用外框分塊。"""
    from scipy.spatial import cKDTree
    a0, a1 = A[:-1], A[1:]
    b0, b1 = B[:-1], B[1:]
    ra = 0.5 * np.hypot(*(a1 - a0).T)
    rb = 0.5 * np.hypot(*(b1 - b0).T)
    r = float(ra.max() + rb.max()) * 1.01
    tb = cKDTree(0.5 * (b0 + b1))
    lst = cKDTree(0.5 * (a0 + a1)).query_ball_tree(tb, r)
    I = np.repeat(np.arange(len(lst)), [len(q) for q in lst])
    if len(I) == 0:
        return np.zeros((0, 2))
    J = np.concatenate([np.array(q, int) for q in lst if q])
    p, s = a0[I], a1[I] - a0[I]
    q, u = b0[J], b1[J] - b0[J]
    den = s[:, 0] * u[:, 1] - s[:, 1] * u[:, 0]
    with np.errstate(divide="ignore", invalid="ignore"):
        t = ((q[:, 0] - p[:, 0]) * u[:, 1] - (q[:, 1] - p[:, 1]) * u[:, 0]) / den
        w = ((q[:, 0] - p[:, 0]) * s[:, 1] - (q[:, 1] - p[:, 1]) * s[:, 0]) / den
    ok = (den != 0) & (t >= 0) & (t <= 1) & (w >= 0) & (w <= 1)
    return p[ok] + t[ok, None] * s[ok]


def crossings(A, B):
    pts = _seg_cross(np.asarray(A, float), np.asarray(B, float))
    return len(pts), pts


def crossing_demo(G=0.3):
    """週期 2 環的 (x, y) 投影的一個自交點：兩個時刻相位不同、ẏ 不同。"""
    def build():
        z = fixed_point(strobe((1.0, 0.0), G, 1, 3000)[0], G, 2)
        t, X = orbit(z, G, 2 * T0, 1601)
        best = None
        for i in range(0, 1590):
            for j in range(i + 8, 1590):
                a, b, c, d = X[i], X[i + 1], X[j], X[j + 1]
                s, u = b - a, d - c
                den = s[0] * u[1] - s[1] * u[0]
                if den == 0:
                    continue
                p = ((c[0] - a[0]) * u[1] - (c[1] - a[1]) * u[0]) / den
                q = ((c[0] - a[0]) * s[1] - (c[1] - a[1]) * s[0]) / den
                if 0 <= p < 1 and 0 <= q < 1:
                    t1, t2 = t[i] + p * (t[1] - t[0]), t[j] + q * (t[1] - t[0])
                    ang = abs(den) / (np.hypot(*s) * np.hypot(*u))
                    if best is None or ang > best[0]:
                        best = (ang, a + p * s, t1, t2)
        _, pt, t1, t2 = best
        th = np.mod(OM0 * np.array([t1, t2]), TAU)
        v1, v2 = duffing_f(pt, t1, G), duffing_f(pt, t2, G)
        dth = abs(th[0] - th[1])
        return dict(z=pt, t=np.array([t1, t2]), theta=th, v=np.array([v1, v2]), gap3=min(dth, TAU - dth), angle=best[0], orbit=X, cycle0=z)
    return _memo(f"cross{G}", build)


@njit(cache=True)
def _lyap_map(x, y, G, k, om, nsub, n, skip):
    h = 2 * np.pi / om / nsub
    for _ in range(skip):
        x, y = _adv(x, y, 0.0, G, k, om, h, nsub)
    d = 1e-8
    xb, yb = x + d, y
    s = 0.0
    for _ in range(n):
        x, y = _adv(x, y, 0.0, G, k, om, h, nsub)
        xb, yb = _adv(xb, yb, 0.0, G, k, om, h, nsub)
        dx, dy = xb - x, yb - y
        r = np.sqrt(dx * dx + dy * dy)
        s += np.log(r / d)
        xb, yb = x + dx * d / r, y + dy * d / r
    return s / n


@njit(cache=True)
def _lyap_qr(x, y, G, k, om, nsub, n, skip):
    h = 2 * np.pi / om / nsub
    for _ in range(skip):
        x, y = _adv(x, y, 0.0, G, k, om, h, nsub)
    q11, q21, q12, q22 = 1.0, 0.0, 0.0, 1.0
    s1 = s2 = 0.0
    for _ in range(n):
        x, y, J = _var(x, y, 0.0, G, k, om, nsub, 1)
        a = J[0, 0] * q11 + J[0, 1] * q21
        c = J[1, 0] * q11 + J[1, 1] * q21
        b = J[0, 0] * q12 + J[0, 1] * q22
        d = J[1, 0] * q12 + J[1, 1] * q22
        r1 = np.sqrt(a * a + c * c)
        q11, q21 = a / r1, c / r1
        e = q11 * b + q21 * d
        b, d = b - e * q11, d - e * q21
        r2 = np.sqrt(b * b + d * d)
        q12, q22 = b / r2, d / r2
        s1 += np.log(r1)
        s2 += np.log(r2)
    T = 2 * np.pi / om
    return s1 / n / T, s2 / n / T


def lyapunov_map(G, n=40000, skip=500, nsub=300, z0=(1.0, 0.0)):
    def build():
        return dict(per_return=_lyap_map(float(z0[0]), float(z0[1]), float(G), K0, OM0, nsub, n, skip))
    d = dict(_cached(f"lyap_{int(round(G * 1e4))}_{n}", 1, build))
    d = {k: float(v) for k, v in d.items()}
    d["per_time"] = d["per_return"] / T0
    return d


def lyapunov_qr(G, n=20000, nsub=300):
    return tuple(_cached(f"lyapqr_{int(round(G * 1e4))}_{n}", 1, lambda: dict(l=np.array(_lyap_qr(1.0, 0.0, float(G), K0, OM0, nsub, n, 500))))["l"])


@njit(cache=True)
def _attractor(n, nph, G, k, om, nsub):
    T = 2 * np.pi / om
    h = T / nsub
    x, y = 1.0, 0.0
    for _ in range(300):
        x, y = _adv(x, y, 0.0, G, k, om, h, nsub)
    out = np.zeros((n, nph, 2), np.float32)
    step = nsub // nph
    for i in range(n):
        t = 0.0
        for j in range(nph):
            out[i, j, 0] = x
            out[i, j, 1] = y
            x, y = _adv(x, y, t, G, k, om, h, step)
            t += h * step
    return out


def attractor(G=0.5, n=4000, phases=8):
    nsub = phases * int(math.ceil(800 / phases))
    return _cached(f"attr_{int(round(G * 1e4))}_{n}_{phases}", 1, lambda: dict(P=_attractor(n, phases, float(G), K0, OM0, nsub)))["P"]


def attractor_loop(G=0.5, n=4000, phases=60):
    """(n−1, phases+1, 2)：第 phases 欄是下一次返回，所以第 0 欄到最後一欄是同一批點連續走完一整週（θ 由 0 到 2π）。"""
    A = attractor(G, n, phases)
    return np.concatenate([A[:-1], A[1:, :1]], axis=1)


def attractor_box(G=0.5, n=4000, phases=8):
    A = attractor(G, n, phases)
    return dict(x=np.column_stack([A[..., 0].min(axis=0), A[..., 0].max(axis=0)]), y=np.column_stack([A[..., 1].min(axis=0), A[..., 1].max(axis=0)]), xpos=float(np.mean(A[:, 0, 0] > 0)))


def saddle(G, k=K0, om=OM0, phase=0.0):
    A = G / (-om ** 2 - 1 + 1j * k * om) * np.exp(1j * phase)
    z = fixed_point([A.real, -om * A.imag], G, 1, phase, k, om)
    w, V = np.linalg.eig(jac_P(z, G, 1, phase, k, om))
    i = int(np.argmax(np.abs(w)))
    vu, vs = V[:, i].real, V[:, 1 - i].real
    return dict(z=z, mu_u=float(w[i].real), mu_s=float(w[1 - i].real), v_u=vu * np.sign(vu[0]), v_s=vs * np.sign(vs[0]))


def manifold(z, v, G, sign, L=9.0, lam=None, dmax=0.02, nsub=200, k=K0, om=OM0, phase=0.0, r0=1e-4, nmaxpts=60000):
    """基本段 [z+r0 v, z+r0 lam v] 細分後迭代（sign = −1 用反向週期映射）。lam > 1 是 P^{sign} 沿 v 的放大倍率。"""
    z, v = np.asarray(z, float), np.asarray(v, float)
    p, q = z + r0 * v, z + r0 * lam * v
    seg = p + np.outer(np.linspace(0, 1, 40), q - p)
    out, total = [seg], 0.0
    for _ in range(40):
        new = _map_many(seg, float(G), float(k), float(om), int(nsub), float(sign), float(phase) / om, 1)
        d = np.hypot(*np.diff(new, axis=0).T)
        while d.max() > dmax and len(seg) < nmaxpts:
            i = np.nonzero(d > dmax)[0]
            seg = np.insert(seg, i + 1, 0.5 * (seg[i] + seg[i + 1]), axis=0)
            new = _map_many(seg, float(G), float(k), float(om), int(nsub), float(sign), float(phase) / om, 1)
            d = np.hypot(*np.diff(new, axis=0).T)
        # 長度到了就截斷：只留累積長度 ≤ L 的部分，下一輪不再加長
        c = np.cumsum(np.r_[0.0, d])
        if total + c[-1] > L:
            j = int(np.searchsorted(c, L - total)) + 1
            out.append(new[:j])
            break
        total += c[-1]
        out.append(new)
        seg = new
        if len(seg) >= nmaxpts:
            break
    return np.vstack(out)


def manifolds(G, L=9.0, dmax=0.02, nsub=200):
    """四支流形。r：沿 +v（x > 0，往 N 那一側），l：沿 −v。"""
    S = saddle(G)
    Wu = [manifold(S["z"], s * S["v_u"], G, 1, L, S["mu_u"], dmax, nsub) for s in (1, -1)]
    Ws = [manifold(S["z"], s * S["v_s"], G, -1, L, 1 / S["mu_s"], dmax, nsub) for s in (1, -1)]
    return dict(z=S["z"], Wu_r=Wu[0], Wu_l=Wu[1], Ws_r=Ws[0], Ws_l=Ws[1])


def melnikov(k=K0, omega=OM0):
    return 4 * k * math.cosh(math.pi * omega / 2) / (3 * 2 ** 0.5 * math.pi * omega)


# ---------------------------------------------------------------- 首次相切
def _signed_dist(Wu, Ws):
    """Wu 每一點到折線 Ws 的帶號距離（投影到最近的線段；Ws 的左邊為正）。"""
    from scipy.spatial import cKDTree
    _, j = cKDTree(Ws).query(Wu)
    j = np.clip(j, 1, len(Ws) - 2)
    best, sgn = None, None
    for off in (-1, 0):
        a, b = Ws[j + off], Ws[j + off + 1]
        s = b - a
        L2 = np.sum(s * s, axis=1)
        t = np.clip(np.sum((Wu - a) * s, axis=1) / L2, 0.0, 1.0)
        e = Wu - (a + t[:, None] * s)
        d = np.hypot(e[:, 0], e[:, 1])
        c = np.sign(s[:, 0] * e[:, 1] - s[:, 1] * e[:, 0])
        if best is None:
            best, sgn = d, c
        else:
            pick = d < best
            best = np.where(pick, d, best)
            sgn = np.where(pick, c, sgn)
    return sgn * best


def gap(G, phase=0.0, branch=1, dmax=0.002, nsub=200, s_win=(0.3, 2.2), L_s=7.0):
    """W^U 第一個弧（弧長 s ∈ s_win）到 W^S 同一支的帶號距離。min < 0 表示已經穿過去。branch ±1：沿 ±v（+1 往 N）。"""
    S = saddle(G, phase=phase)
    Wu = manifold(S["z"], branch * S["v_u"], G, 1, s_win[1] + 0.5, S["mu_u"], dmax, nsub, phase=phase)
    Ws = manifold(S["z"], branch * S["v_s"], G, -1, L_s, 1 / S["mu_s"], dmax, nsub, phase=phase)
    s = np.r_[0.0, np.cumsum(np.hypot(*np.diff(Wu, axis=0).T))]
    ok = (s >= s_win[0]) & (s <= s_win[1])
    d = _signed_dist(Wu[ok], Ws)
    i = int(np.argmin(d))
    return dict(s=s[ok], d=d, min=float(d[i]), s_min=float(s[ok][i]), at=Wu[ok][i], z=S["z"])


def _tangency(phase=0.0, branch=1, nsub=200, dmax=0.002, lo=0.25, hi=0.28, xtol=2e-6):
    return brentq(lambda G: gap(G, phase, branch, dmax, nsub)["min"], lo, hi, xtol=xtol)


def melnikov_quad(k=K0, omega=OM0):
    """第二法：直接數值積分 Melnikov 函數的兩個積分（x₀ = √2 sech t）。"""
    from scipy.integrate import quad
    y0 = lambda t: -(2 ** 0.5) / math.cosh(t) * math.tanh(t)     # noqa: E731
    I1 = quad(lambda t: y0(t) ** 2, -30, 30)[0]
    I2 = quad(lambda t: y0(t) * math.sin(omega * t), -30, 30, limit=400)[0]
    return k * I1 / abs(I2)


def first_tangency():
    """Γ_c：W^U、W^S 第一次相切。brentq 求 gap(Γ).min = 0。第二種算法：相切是流的性質，和截面相位無關，所以另外三個相位各求一次
    （把 θ = 0 的切點順流帶到那個相位，弧長窗 ±0.25 圍住它）；第三種：相位 π 的左支是相位 0 的右支的鏡像。slope＝d(min)/dΓ。"""
    def window(p0, G0, phase, dt):
        x, y = _adv(float(p0[0]), float(p0[1]), 0.0, float(G0), K0, OM0, dt / 800, 800)
        S = saddle(G0, phase=phase)
        Wu = manifold(S["z"], S["v_u"], G0, 1, 6.0, S["mu_u"], 0.002, 400, phase=phase)
        s = np.r_[0.0, np.cumsum(np.hypot(*np.diff(Wu, axis=0).T))]
        return float(s[int(np.argmin(np.hypot(Wu[:, 0] - x, Wu[:, 1] - y)))])

    def build():
        G0 = _tangency()
        G1 = _tangency(nsub=400, dmax=0.001, lo=G0 - 0.001, hi=G0 + 0.001)
        g0 = gap(G1, nsub=400, dmax=0.001)
        G_ph = []
        for phase, dt in ((math.pi / 2, T0 / 4), (math.pi, T0 / 2), (3 * math.pi / 2, -T0 / 4)):
            s0 = window(g0["at"], G1, phase, dt)
            win = (max(s0 - 0.25, 0.05), s0 + 0.25)
            G_ph.append(brentq(lambda G: gap(G, phase, 1, 0.001, 400, win)["min"], G1 - 0.002, G1 + 0.002, xtol=2e-6))
        G_l = _tangency(branch=-1, phase=math.pi, nsub=400, dmax=0.001, lo=G1 - 0.001, hi=G1 + 0.001)
        slope = (gap(G1 + 5e-4, nsub=400, dmax=0.001)["min"] - gap(G1 - 5e-4, nsub=400, dmax=0.001)["min"]) / 1e-3
        return dict(G=G0, G_fine=G1, G_ph=np.array(G_ph), G_left=G_l, at=g0["at"], slope=slope)
    d = dict(_cached("tangency", 1, build))
    d = {k: (float(v) if np.ndim(v) == 0 else v) for k, v in d.items()}
    all_ = np.r_[d["G_fine"], d["G_ph"], d["G_left"]]
    d.update(melnikov=melnikov(), ratio=d["G_fine"] / melnikov(), spread=float(all_.max() - all_.min()))
    return d


# ---------------------------------------------------------------- 第 9 章的細表
def ladder():
    """Γ 由 0.270 每次加 0.002 到 0.340，上一個的終點當下一個的起點（延拓）：回傳週期表。"""
    def build():
        x, y = 1.0, 0.0
        out = {}
        for G in np.arange(0.270, 0.3401, 0.002):
            Q = _strobe(x, y, 0.0, float(G), K0, OM0, NSUB, 4000, 256)
            x, y = float(Q[-1, 0]), float(Q[-1, 1])
            out[round(float(G), 3)] = (period(Q, 1e-6), float(Q[:, 0].min()), float(Q[:, 0].max()), Q[-1].copy())
        return out
    return _memo("ladder", build)


def pd_more():
    """P⁴ 過 −1（週期 4 → 8）、P⁵ 過 −1（週期 5 → 10）。"""
    def build():
        z = strobe((1.0, 0.0), 0.315, 1, 8000)[0]
        for G in (0.315, 0.316, 0.317, 0.3175, 0.318):
            z = fixed_point(z, G, 4)
        z318 = z.copy()
        m318 = multipliers(z318, 0.318, 4)
        G48 = brentq(lambda G: multipliers(fixed_point(z318, G, 4), G, 4)[0].real + 1.0, 0.318, 0.3184, xtol=1e-6)
        z5 = fixed_point(ladder()[0.34][3], 0.34, 5)
        m5 = multipliers(z5, 0.34, 5)
        G5 = brentq(lambda G: multipliers(fixed_point(z5, G, 5), G, 5)[0].real + 1.0, 0.34, 0.341, xtol=1e-6)
        return dict(z318=z318, m318=m318, G48=G48, z34=z5, m34=m5, G5_10=G5)
    return _memo("pd_more", build)


@njit(cache=True)
def _pend(th, w, k, G, om, g, nsub, skip, n):
    h = 2 * np.pi / om / nsub
    out = np.zeros((n, 2))
    for per in range(skip + n):
        t = 0.0
        for _ in range(nsub):
            a1, b1 = w, -k * w - g * np.sin(th) + G * np.cos(om * t)
            th2, w2 = th + h / 2 * a1, w + h / 2 * b1
            a2, b2 = w2, -k * w2 - g * np.sin(th2) + G * np.cos(om * (t + h / 2))
            th3, w3 = th + h / 2 * a2, w + h / 2 * b2
            a3, b3 = w3, -k * w3 - g * np.sin(th3) + G * np.cos(om * (t + h / 2))
            th4, w4 = th + h * a3, w + h * b3
            a4, b4 = w4, -k * w4 - g * np.sin(th4) + G * np.cos(om * (t + h))
            th += h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
            w += h / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
            t += h
        if per >= skip:
            out[per - skip, 0] = th
            out[per - skip, 1] = w
    return out


def pendulum_section():
    def build():
        Q = _pend(0.1, 0.0, 0.3, 4.5, 0.6, 4.0, 300, 200, 2800)
        th = np.mod(Q[:, 0] + math.pi, TAU) - math.pi
        return dict(n=len(Q), distinct=int(len(np.unique(np.round(np.column_stack([th, Q[:, 1]]), 3), axis=0))), wmin=float(Q[:, 1].min()), wmax=float(Q[:, 1].max()))
    return _memo("pend", build)


@njit(cache=True)
def _ramp_literal(a, b, Gs, k, om, nsub, tt):
    """Program 09d 的字面版：每個 Γ 從 t = 0 積到 tt。"""
    out = np.zeros(len(Gs))
    h = tt / nsub
    for j in range(len(Gs)):
        a, b = _adv(a, b, 0.0, Gs[j], k, om, h, nsub)
        out[j] = np.sqrt(a * a + b * b)
    return out


def program09d():
    """書上錯誤 6：取 xs[100]：t = 100/199 · 4π/ω = 1.00503 T；r(Γ = 0.1)：字面版 vs. 嚴格 t = nT。"""
    Gs = np.arange(0, 1200) * 1e-4
    lit = _ramp_literal(1.0, 0.0, Gs, K0, OM0, 400, 2 * T0 * 100 / 199)
    ok = _ramp_literal(1.0, 0.0, Gs, K0, OM0, 400, T0)
    return dict(ratio=2 * 100 / 199, r_literal=float(lit[1000]), r_true=float(ok[1000]))


# ---------------------------------------------------------------- 馬蹄
_HS_RHO = 0.3
_HS_LEG = 1.2
HS_L = 2 * _HS_LEG + math.pi * _HS_RHO        # 長度倍率
HS_B = 0.2                                     # 厚度倍率


def _hs_point(u, v, s):
    """(u, v) ∈ [0,1]²（陣列）在形變 s ∈ [0,2] 的位置。"""
    u, v = np.asarray(u, float), np.asarray(v, float)
    if s <= 1.0:
        return np.column_stack([0.5 + (u - 0.5) * (1 + (HS_L - 1) * s), 0.5 + (v - 0.5) * (1 + (HS_B - 1) * s)])
    c = min(s - 1.0, 1.0)
    a = _HS_LEG
    ang = c * math.pi
    t = u * HS_L
    P0 = np.array([0.5 - HS_L / 2, 0.5]) * (1 - c) + np.array([-0.1, 0.2]) * c
    arc = HS_L - 2 * a                       # 弧長固定
    x = np.empty_like(t)
    y = np.empty_like(t)
    th = np.empty_like(t)
    m1 = t <= a
    m3 = t >= a + arc
    m2 = ~(m1 | m3)
    x[m1], y[m1], th[m1] = P0[0] + t[m1], P0[1], 0.0
    if ang < 1e-6:
        x[m2], y[m2], th[m2] = P0[0] + t[m2], P0[1], 0.0
        x[m3], y[m3], th[m3] = P0[0] + t[m3], P0[1], 0.0
    else:
        R = arc / ang
        q = (t[m2] - a) / R
        x[m2] = P0[0] + a + R * np.sin(q)
        y[m2] = P0[1] + R * (1 - np.cos(q))
        th[m2] = q
        ex, ey = P0[0] + a + R * math.sin(ang), P0[1] + R * (1 - math.cos(ang))
        x[m3] = ex + (t[m3] - a - arc) * math.cos(ang)
        y[m3] = ey + (t[m3] - a - arc) * math.sin(ang)
        th[m3] = ang
    w = (v - 0.5) * HS_B
    return np.column_stack([x - w * np.sin(th), y + w * np.cos(th)])


def horseshoe_shape(s, n=160, urange=(0.0, 1.0)):
    """單位正方形（u 只取 urange 那一段）的邊界，長邊 n 點，在形變 s 的樣子 -> (2n+12, 2)。"""
    a = np.linspace(urange[0], urange[1], n)
    b = np.linspace(0, 1, 6)
    u = np.r_[a, 0 * b + urange[1], a[::-1], 0 * b + urange[0]]
    v = np.r_[0 * a, b, 0 * a + 1, b[::-1]]
    return _hs_point(u, v, s)


def horseshoe_map(p):
    p = np.atleast_2d(np.asarray(p, float))
    return _hs_point(p[:, 0], p[:, 1], 2.0)


def horseshoe_stage(n):
    """第 n 代：V 直條（前 n 次映射都留在方塊裡的 x 區間）、H 橫條（前 n 次反映射都留在方塊裡的 y 區間）；cells 交集的矩形。"""
    f0_inv = lambda x: (x + 0.1) / HS_L                                    # noqa: E731
    c1 = 2 * _HS_LEG + math.pi * _HS_RHO - 0.1                             # 上腿：x = c1 − L u
    f1_inv = lambda x: (c1 - x) / HS_L                                     # noqa: E731
    V, H = [(0.0, 1.0)], [(0.0, 1.0)]
    for _ in range(n):
        V = sorted([(f0_inv(a), f0_inv(b)) for a, b in V] + [(f1_inv(b), f1_inv(a)) for a, b in V])
        H = sorted([(0.1 + HS_B * a, 0.1 + HS_B * b) for a, b in H] + [(0.9 - HS_B * b, 0.9 - HS_B * a) for a, b in H])
    return dict(V=np.array(V), H=np.array(H), cells=[(a, b, c, d) for a, b in V for c, d in H], ratio_x=1 / HS_L, ratio_y=HS_B, dim_x=math.log(2) / math.log(HS_L))


# ---------------------------------------------------------------- 卡片數字
def _c_ex1():
    return dict(r=returns(ex1_P, 1.0, 8))


def _c_ex2():
    return dict(from2=returns(ex2_P, 2.0, 3), from_half=returns(ex2_P, 0.5, 3), M=math.exp(-TAU), M0=math.exp(TAU), div=-1.0, M_div=mult_div(lambda r: 2 - 3 * r))


def _c_exer():
    P1 = lambda r: r / (1 + 0.1 * TAU * r)                              # noqa: E731
    return dict(e1=returns(P1, 4.0, 10), M_mu={m: math.exp(-TAU * m) for m in (0.2, 0.5, 1.0, 2.0)}, M4=math.exp(-2 * TAU), M4_div=mult_div(lambda r: 2 - 4 * r * r))


def _c_circle():
    return dict(gaps={n: gaps(1 / 2 ** 0.5, n) for n in (10, 100, 1000)}, approx=rational_approx())


def _c_ex5():
    return dict(H=(ex5_H(2, 2, 0.5), ex5_H(8, 3, 0.3), ex5_H(2 ** 0.5, 1, 0.3)), H_09b_literal=ex5_H(2 ** 0.5, 1, 0.5), count=(ex5_count(2, 2, 0.5), ex5_count(8, 3, 0.3), ex5_count(2 ** 0.5, 1, 0.3)))


def _c_hh():
    u = (0.06, 0.1, -0.2, -0.2)
    return dict(E0=ham_H(u), Es=(1 / 24, 1 / 18, 1 / 12, 1 / 8, 1 / 7, 1 / 6), saddles=henon_heiles()["saddles"], V_saddle=hh_V(0.0, 1.0))


def _c_duffing():
    d = duffing()
    d["half_area"] = math.sqrt(d["area"])
    return d


def _c_gallery():
    out = {}
    for G in (0.2, 0.3, 0.31, 0.315, 0.319, 0.37, 0.8):
        c = cycle_x(G, skip=12000 if G == 0.319 else 8000)
        out[G] = dict(period=c["period"], x=c["x"], xmin=c["xmin"], xmax=c["xmax"])
    out["z02_N"] = fixed_point(strobe((1.0, 0.0), 0.2, 1, 2000)[0], 0.2)
    out["z02_M"] = fixed_point(strobe((-1.0, 0.0), 0.2, 1, 2000)[0], 0.2)
    return out


def _c_pd():
    p, q = pd_points(), pd_more()
    return dict(G12=p["G12"], G24=p["G24"], G48=q["G48"], G5_10=q["G5_10"], mu_031=multipliers(p["table"][0.31][0], 0.31, 2), mu_03125=multipliers(p["table"][0.3125][0], 0.3125, 2), mu_0313=multipliers(p["table"][0.313][0], 0.313, 2),
                m318=q["m318"], m34=q["m34"], delta=(p["G24"] - p["G12"]) / (q["G48"] - p["G24"]))


def _c_mu():
    m = mu_path()
    Mu, Gs = m["mu"], m["G"]
    real = np.abs(Mu[:, 0].imag) < 1e-9
    i1 = int(np.argmax(real))
    i2 = i1 + int(np.argmin(real[i1:]))
    i3 = i2 + int(np.argmax(real[i2:]))

    def z_at(G):
        return fixed_point(m["z"][int(np.argmin(np.abs(Gs - G)))], G)

    def disc(G):
        J = jac_P(z_at(G), G)
        return float(np.trace(J) ** 2 - 4 * np.linalg.det(J))
    G1 = brentq(disc, Gs[i1 - 1], Gs[i1], xtol=1e-6)
    G2 = brentq(disc, Gs[i2 - 1], Gs[i2], xtol=1e-6)
    G3 = brentq(disc, Gs[i3 - 1], Gs[i3], xtol=1e-6)
    return dict(G_split1=G1, G_join=G2, G_split2=G3, G_flip=m["G_flip"], radius=math.sqrt(AREA), product=AREA, mu_max_pos=float(Mu[i1:i2, 1].real.max()), mu_285=multipliers(z_at(0.285), 0.285), mu_29=multipliers(z_at(0.29), 0.29))


def _c_g05():
    L = lyapunov_map(0.5)
    b = attractor_box()
    return dict(lam=L["per_time"], lam_return=L["per_return"], lam2=-K0 - L["per_time"], area=AREA, xpos=b["xpos"], box0=(b["x"][0], b["y"][0]), box4=(b["x"][4], b["y"][4]))


def _c_lyap():
    return {G: lyapunov_map(G)["per_time"] for G in (0.33, 0.35, 0.37, 0.5, 0.6)}


def _c_sweep():
    s = sweep()
    d = np.abs(np.diff(s["r_up"]))
    j = int(np.argmax(d[2000:] > 0.01)) + 2000
    i = int(np.argmax(s["r_up"][:2000]))
    return dict(G_peak=float(s["G"][i]), r_peak=float(s["r_up"][i]), G_split=float(s["G"][j]), x_end=(float(s["x_down"][-1]), float(sweep(COIN_TOPS[301])["x_down"][-1])))


def _c_coin():
    c = coin_flips()
    return {k: c[k] for k in ("n", "frac_N", "runs", "runs_expect", "runs_sd", "sign", "tops")}


def _c_saddle():
    out = {}
    for G in (0.1, 0.27, 0.4):
        S = saddle(G)
        out[G] = dict(z=S["z"], mu_u=S["mu_u"], mu_s=S["mu_s"], prod=S["mu_u"] * S["mu_s"])
    return out


def _c_horseshoe():
    s = horseshoe_stage(1)
    return dict(L=HS_L, B=HS_B, ratio_x=s["ratio_x"], dim_x=s["dim_x"], counts=tuple(2 ** n for n in range(1, 5)))


_CARD = {}
_PARTS = dict(ex1=_c_ex1, ex2=_c_ex2, exer=_c_exer, semi=semistable, circle=_c_circle, ex5=_c_ex5, hh=_c_hh, chaos=chaos_table, duffing=_c_duffing, gallery=_c_gallery, pd=_c_pd, mu=_c_mu, g05=_c_g05, lyap=_c_lyap,
              sweep=_c_sweep, coin=_c_coin, twin=twin, exer10=exer10, saddle=_c_saddle, tangency=first_tangency, crossing=crossing_demo, horseshoe=_c_horseshoe, pend=pendulum_section, prog=program09d)


def card_values(*parts):
    names = parts or tuple(_PARTS)
    for p in names:
        if p not in _CARD:
            _CARD[p] = _PARTS[p]()
    return {p: _CARD[p] for p in names}


# ---------------------------------------------------------------- 自我測試
def _near(a, b, tol):
    return np.all(np.abs(np.asarray(a, complex) - np.asarray(b, complex)) <= tol)


def verify_book_text(md_dir=None):
    md = Path(md_dir) if md_dir else Path(__file__).resolve().parents[2] / "ref" / "md"
    if not (md / "9.3.md").exists():
        return None
    t2, t3, t4, t5, ts = [" ".join((md / f"{k}.md").read_text(encoding="utf-8").split()) for k in ("9.2", "9.3", "9.4", "9.5", "23.9")]
    return {
        "e1_unique": "There is no longer uniqueness of the solutions, and trajectories can cross" in t3,
        "e2_031": "ω is present when Γ = 0.31" in t3 and "(c) Γ = 0.31 (a period-four subharmonic)" in t3,
        "e3_bistable": "a different steady state is produced and a large bistable region is present" in t3,
        "e4_kam": "which exist for ϵ = 0, will also exist for 0 < ϵ ≪1" in t3,
        "e6_prog": "a=xs[100, 0]" in t4 and "for i in range(2):" in t4,
        "e7_title": "f = odeint(hamiltonian_4d, (0.5, 1.5, 0.5, 0), t)" in t4 and "ax.set_title('H=1.365416, fontsize=15)" in t4,
        "e8_ex": "cycle in Example 2." in t5 and "cycle in Example 4." in t5,
        "e8_ans": "hyperbolic unstable if μ < 0" in ts,
        "e9_r10": "0.15307" in ts,
    }


def check():
    from scipy.integrate import quad
    import sympy as sp

    t0 = time.perf_counter()

    def stamp(s):
        print(f"  [{time.perf_counter() - t0:5.1f} s] {s}", flush=True)

    # 1. 例 9.1
    r = returns(ex1_P, 1.0, 8)
    assert _near(r, [1, 0.13730, 0.07371, 0.05038, 0.03827, 0.03085, 0.02584, 0.02223, 0.01951], 6e-6), r
    assert _near(r, [ex1_rn(n) for n in range(9)], 1e-12)
    f = lambda t, u: [-u[1] - u[0] * math.hypot(*u), u[0] - u[1] * math.hypot(*u)]      # noqa: E731
    s = solve_ivp(f, (0, TAU * 8), [1, 0], rtol=1e-10, atol=1e-12, t_eval=[TAU * k for k in range(1, 9)], method="DOP853")
    assert _near(s.y[0], r[1:], 1e-7)
    assert _near(cobweb(ex1_P, 1.0, 2)[:3], [(1, 1), (1, r[1]), (r[1], r[1])], 1e-12)
    assert abs(spiral("ex1", 1.0, 1, 1201)[-1, 0] - r[1]) < 1e-9
    # 2. 例 9.2–9.3
    assert _near(returns(ex2_P, 2.0, 2)[1:], [1.000935, 1.000002], 6e-7)
    assert _near(returns(ex2_P, 0.5, 2)[1:], [0.998136, 0.999997], 6e-7)
    g = lambda t, u: [-u[1] + u[0] * (1 - math.hypot(*u)), u[0] + u[1] * (1 - math.hypot(*u))]      # noqa: E731
    for r0 in (2.0, 0.5):
        s = solve_ivp(g, (0, 2 * TAU), [r0, 0], rtol=1e-11, atol=1e-13, t_eval=[TAU, 2 * TAU], method="DOP853")
        assert _near(s.y[0], returns(ex2_P, r0, 2)[1:], 1e-8)
    rr = sp.symbols("r", positive=True)
    E = sp.exp(-2 * sp.pi)
    Pm = rr / (rr + (1 - rr) * E)
    assert sp.simplify(sp.diff(Pm, rr).subs(rr, 1) - E) == 0 and sp.simplify(sp.diff(Pm, rr).subs(rr, 0) - 1 / E) == 0
    assert abs(math.exp(-TAU) - 0.00187) < 1e-5 and abs(math.exp(TAU) - 535.5) < 0.1
    assert abs(rdot_P(lambda q: q * (1 - q), 2.0) - ex2_P(2.0)) < 1e-10
    # M = exp∮div：例 9.2、習題 9.4；第二法：P 的中央差分
    assert abs(polar_div(lambda q: q * (1 - q), 1.0) + 1.0) < 1e-8 and abs(mult_div(lambda q: 2 - 3 * q) - math.exp(-TAU)) < 1e-12
    assert abs((ex2_P(1 + 1e-5) - ex2_P(1 - 1e-5)) / 2e-5 - math.exp(-TAU)) < 1e-8
    assert abs(polar_div(lambda q: q * (1 - q * q), 1.0) + 2.0) < 1e-8 and abs(mult_div(lambda q: 2 - 4 * q * q) - math.exp(-2 * TAU)) < 1e-14
    # 3. 習題
    e1 = returns(lambda q: q / (1 + 0.1 * TAU * q), 4.0, 10)
    assert _near(e1[[1, 2, 10]], [1.13854, 0.66373, 0.15306], 5.1e-6) and round(float(e1[10]), 5) == 0.15306 and round(float(e1[10]), 5) != 0.15307     # 書上錯誤 9
    assert abs(rdot_P(lambda q: q * (0.7 - q), 2.0) - mu_P(2.0, 0.7)) < 1e-9
    assert abs(rdot_P(lambda q: q * (1 - q * q), 0.5) - ex4_P(0.5)) < 1e-9
    mu = sp.symbols("mu", positive=True)
    Pmu = mu * rr / (rr + sp.exp(-2 * mu * sp.pi) * (mu - rr))
    assert sp.simplify(sp.diff(Pmu, rr).subs(rr, mu) - sp.exp(-2 * mu * sp.pi)) == 0
    P4 = sp.sqrt(rr ** 2 / (rr ** 2 + sp.exp(-4 * sp.pi) * (1 - rr ** 2)))
    assert sp.simplify(sp.diff(P4, rr).subs(rr, 1) - sp.exp(-4 * sp.pi)) == 0
    # 書上錯誤 8：μ < 0：r = μ 不在 Σ 上；Σ 上唯一的不動點是 r = 0（P'(0) = e^{2μπ} < 1），環不存在
    m = -0.5
    rs = np.linspace(0.01, 3, 300)
    assert np.all(np.array([mu_P(q, m) for q in rs]) < rs) and abs((mu_P(1e-6, m) - mu_P(0.0, m)) / 1e-6 - math.exp(TAU * m)) < 1e-4
    assert abs(rdot_P(lambda q: q * (m - q), 1.0) - mu_P(1.0, m)) < 1e-9
    stamp("例 9.1–9.3、習題 1–5、書上錯誤 8")
    # 4. 半穩定
    S = semistable()
    assert abs(S["P1"] - 1) < 1e-12 and abs(S["M"] - 1) < 1e-4 and abs(S["Ppp"] - 2 * TAU) < 0.02 and S["P_inside"] > 0.9 and S["P_outside"] > 1.05
    Gi = lambda q: math.log(q / (1 - q)) + 1 / (1 - q)                  # noqa: E731
    assert abs(Gi(S["P_inside"]) - Gi(0.9) - TAU) < 1e-6                # 第二法：∫dr/(r(1−r)²) 的閉式
    # 5. 圓映射
    for q, p in ((0.0, 1), (0.5, 2), (2 / 3, 3)):
        U = circle_map(q, 30)
        assert np.abs(U[p:] - U[:-p]).max() < 1e-9 and (p == 1 or np.abs(U[1:p] - U[0]).max() > 0.1)
    A = np.round(circle_map(1 / 2 ** 0.5, 1000), 6)
    assert len(np.unique(A, axis=0)) == 1000
    tg = {n: gaps(1 / 2 ** 0.5, n) for n in (10, 100, 1000)}
    assert [tg[n]["n_lengths"] for n in (10, 100, 1000)] == [2, 3, 3], [tg[n]["n_lengths"] for n in tg]
    assert _near([tg[n]["max"] for n in (10, 100, 1000)], [0.1213, 0.0122, 0.00148], 6e-5)
    assert _near([e for _, _, e in rational_approx()], [0.040, 0.0072, 0.0012, 0.00021, 0.000036], [6e-4, 6e-5, 6e-5, 6e-6, 6e-7]) and all(abs(p / q - 1 / 2 ** 0.5) == e for p, q, e in rational_approx())
    # 6. 例 9.5
    assert _near([ex5_H(2, 2, 0.5), ex5_H(8, 3, 0.3), ex5_H(2 ** 0.5, 1, 0.3)], [2.75, 4.735, 1.365416], 6e-7)
    assert abs(ex5_H(2 ** 0.5, 1, 0.5) - 1.4786) < 5e-5                 # 書上錯誤 7
    assert ex5_count(2, 2, 0.5) == 1 and ex5_count(8, 3, 0.3) == 3 and ex5_count(2 ** 0.5, 1, 0.3) == 2000
    assert ex5_count(3, 7, 0.5) == 7                                     # 習題 9.6(a)：p2 > 0 7 個點
    assert len(np.unique(np.round((0.5 + 0.5j) * np.exp(-3j * math.pi / 7 * np.arange(200)), 6))) == 14   # 兩個方向都算：解答的 14 次
    S5 = ex5_section(2 ** 0.5, 1, 0.3, 2000)
    assert abs(np.hypot(*S5.T) - math.hypot(0.3, 0.5)).max() < 1e-12
    w1, w2 = 8.0, 3.0
    s = solve_ivp(lambda t, u: [-w1 * u[2], -w2 * u[3], w1 * u[0], w2 * u[1]], (0, 6.5), [0.5, 1.5, 0.3, 0.0], rtol=1e-10, atol=1e-12, method="DOP853", events=lambda t, u: u[3], dense_output=True)
    tev = s.t_events[0]
    assert _near(s.sol(tev[tev > 1e-6][1])[[2, 0]], ex5_section(8, 3, 0.3, 2)[1], 1e-7)
    assert _near(ex5_flow(8, 3, 0.3, [1.7])[0], s.sol(1.7), 1e-8)
    tc = torus_curve(2 ** 0.5, 1, 3, 300)
    assert abs(np.hypot(np.hypot(tc[:, 0], tc[:, 1]) - 2.0, tc[:, 2]) - 0.8).max() < 1e-12
    stamp("半穩定、圓映射、三間隙、例 9.5")
    # 7. Hénon–Heiles、Toda
    assert abs(ham_H((0.06, 0.1, -0.2, -0.2)) - 0.0414667) < 5e-8
    q1, q2 = sp.symbols("q1 q2", real=True)
    V = (q1 ** 2 + q2 ** 2) / 2 + q1 ** 2 * q2 - q2 ** 3 / 3
    for a, b in ((0, 1), (sp.sqrt(3) / 2, -sp.Rational(1, 2)), (-sp.sqrt(3) / 2, -sp.Rational(1, 2))):
        sub = {q1: a, q2: b}
        assert sp.simplify(sp.diff(V, q1).subs(sub)) == 0 and sp.simplify(sp.diff(V, q2).subs(sub)) == 0 and sp.simplify(V.subs(sub) - sp.Rational(1, 6)) == 0
        H = sp.hessian(V, (q1, q2)).subs(sub)
        assert H.det() < 0                                               # 鞍點
    e = sp.symbols("e")
    r3 = sp.sqrt(3)
    Vt = (sp.exp(2 * q2 + 2 * r3 * q1) + sp.exp(2 * q2 - 2 * r3 * q1) + sp.exp(-4 * q2)) / 24 - sp.Rational(1, 8)
    Ve = sp.series(Vt.subs({q1: e * q1, q2: e * q2}), e, 0, 5).removeO()
    assert sp.expand(Ve.coeff(e, 0)) == 0 and sp.expand(Ve.coeff(e, 1)) == 0
    assert sp.expand(Ve.coeff(e, 2) + Ve.coeff(e, 3) - V) == 0
    assert sp.expand(Ve.coeff(e, 4) - (q1 ** 4 / 2 + q1 ** 2 * q2 ** 2 + q2 ** 4 / 2)) == 0
    assert section_q2_range(1 / 6)[1] == 1.0 and abs(section_q2_range(1 / 6)[0] + 0.5) < 1e-9
    # 截面對 DOP853；能量不變
    u = section_start(1 / 12, 0.1, 0.05)
    SS = _ham_section(*u, 0.01, 400000, 0, 12)

    def fh(t, w):
        return [-w[2] - 2 * w[2] * w[3], -w[3] - w[2] ** 2 + w[3] ** 2, w[0], w[1]]
    ev = lambda t, w: w[2]                       # noqa: E731
    ev.direction = 1
    s = solve_ivp(fh, (0, 100), u + np.array([0, 0, -1e-12, 0]), events=ev, rtol=1e-11, atol=1e-12, method="DOP853")
    Y = s.y_events[0][1:13]
    assert _near(Y[:, 3], SS[:, 0], 2e-6) and _near(Y[:, 1], SS[:, 1], 2e-6), (Y[:, 3] - SS[:, 0])
    for E_ in (1 / 24, 1 / 8, 1 / 6):
        c = hh_section(E_)
        q, p = c["q2"].astype(float), c["p2"].astype(float)
        assert np.all(0.5 * p * p + hh_V(0.0, q) <= E_ + 1e-4), E_
    stamp("Hénon–Heiles、Toda 展開（sympy）、截面（DOP853）")
    T = chaos_table()
    for i, E_ in enumerate(T["E"]):
        print(f"      HH E = {E_:.4f}：混沌比例 {T['frac'][i]:.3f} ± {T['se'][i]:.3f}（第二判準 {T['frac_sep'][i]:.3f}）")
    assert np.all(np.diff(T["frac"]) >= -0.03) and T["frac"][0] < 0.08 and T["frac"][-1] > 0.85
    assert np.abs(T["frac"] - T["frac_sep"]).max() < 0.06, T
    assert np.all(T["toda_frac"] == 0.0) and np.all(T["toda_sep"] == 0.0), T["toda_frac"]
    a = chaos_fraction(1 / 8)
    bad = np.mean((a["lam"] > 0.0015) & (a["lam"] < 0.012))
    assert bad < 0.03, bad                       # 分布是兩座山，門檻落在谷裡
    # 第二法：DOP853 重算一條規則、一條混沌（不重整化的分離）
    I = np.argsort(a["lam"])
    for j, want in ((I[len(I) // 20], False), (I[-len(I) // 10], True)):
        u0 = section_start(1 / 8, a["q2"][j], a["p2"][j])
        k1 = solve_ivp(fh, (0, 1200), u0, rtol=1e-11, atol=1e-13, method="DOP853").y[:, -1]
        k2 = solve_ivp(fh, (0, 1200), u0 + np.array([1e-9, 0, 0, 0]), rtol=1e-11, atol=1e-13, method="DOP853").y[:, -1]
        assert (np.linalg.norm(k1 - k2) > 1e-4) == want, (j, np.linalg.norm(k1 - k2))
    stamp("混沌比例（≥ 400 起點；兩種判準）")
    # 8. Duffing 基本
    D = duffing()
    assert abs(D["T"] - 5.0265) < 5e-5 and abs(D["focus_k"] - 2 * 2 ** 0.5) < 1e-12 and abs(D["area"] - 0.22136) < 5e-6
    for z in (D["M"], D["N"]):
        J = np.array([[0, 1], [1 - 3 * z[0] ** 2, -K0]])
        assert _near(sorted(np.linalg.eigvals(J), key=lambda c: c.imag), sorted(D["eig_N"], key=lambda c: c.imag), 1e-12)
    assert np.all(np.linalg.eigvals(np.array([[0, 1], [1, -K0]])).real * [1, -1] * np.sign(np.linalg.eigvals(np.array([[0, 1], [1, -K0]])).real[0]) > 0)
    # RK4 vs DOP853
    z = orbit((1.0, 0.0), 0.3, 50.0, 2)[1][-1]
    s = solve_ivp(lambda t, u: duffing_f(u, t, 0.3), (0, 50), [1, 0], rtol=1e-11, atol=1e-13, method="DOP853")
    assert _near(s.y[:, -1], z, 2e-7), (s.y[:, -1], z)
    # DP 的兩種算法：變分 vs 中央差分；Liouville
    z = fixed_point(strobe((1.0, 0.0), 0.2, 1, 2000)[0], 0.2)
    J = jac_P(z, 0.2)
    J2 = np.column_stack([(P(z + d, 0.2) - P(z - d, 0.2)) / 2e-5 for d in (np.array([1e-5, 0]), np.array([0, 1e-5]))])
    assert np.abs(J - J2).max() < 1e-6 and abs(np.linalg.det(J) - AREA) < 1e-7
    w = multipliers(z, 0.2)
    assert _near(z, [0.5906, 0.3926], 6e-5) and _near(abs(w), [0.4705, 0.4705], 6e-5) and abs(math.sqrt(AREA) - 0.4705) < 5e-5
    stamp("Duffing 基本、變分方程、Liouville")
    # 9. 畫廊
    Gal = card_values("gallery")["gallery"]
    assert Gal[0.2]["period"] == 1 and Gal[0.3]["period"] == 2 and Gal[0.31]["period"] == 2 and Gal[0.315]["period"] == 4 and Gal[0.37]["period"] == 5 and Gal[0.8]["period"] == 1
    assert _near(Gal[0.3]["x"], [0.2696, 0.5726], 6e-5) and _near(Gal[0.31]["x"], [0.2243, 0.6291], 6e-5) and _near(Gal[0.315]["x"], [0.1929, 0.2298, 0.5996, 0.6871], 6e-5)
    assert abs(Gal[0.37]["xmin"] + 0.768) < 6e-4 and abs(Gal[0.37]["xmax"] - 1.196) < 6e-4 and abs(Gal[0.8]["x"][0] - 0.612) < 6e-4
    c37 = [cycle_x(0.37, z_) for z_ in ((1, 0), (-1, 0), (0, 0), (1, 1), (0.5, -0.5))]
    assert all(c["period"] == 5 and abs(c["xmin"] + 0.768) < 1e-3 for c in c37)
    assert abs(Gal["z02_M"][0] + 0.99953) < 1e-4
    # 倍週期（書上錯誤 2；§0 的兩個小更正：0.318 是週期 4、0.34 是週期 5）
    Pd = card_values("pd")["pd"]
    assert _near(Pd["mu_031"].real, [-0.733, -0.067], 6e-4) and abs(Pd["mu_031"]).max() < 1
    assert abs(Pd["mu_03125"][0].real + 0.9615) < 6e-5 and abs(Pd["mu_0313"][0].real + 1.0064) < 6e-5
    assert abs(Pd["G12"] - 0.2877) < 1e-4 and abs(Pd["G24"] - 0.3129) < 1e-4
    assert Gal[0.319]["period"] == 8 and cycle_x(0.318)["period"] == 4 and abs(Pd["m318"][0].real + 0.953) < 1e-3 and 0.318 < Pd["G48"] < 0.3182
    assert cycle_x(0.33)["period"] is None and abs(cycle_x(0.33)["xmin"] + 1.27) < 0.02 and abs(cycle_x(0.33)["xmax"] - 1.29) < 0.02
    La = ladder()
    assert all(La[g][0] == 5 for g in (0.334, 0.336, 0.338, 0.34)) and abs(Pd["m34"][0].real + 0.69) < 0.01 and 0.34 < Pd["G5_10"] < 0.341
    assert period(strobe(pd_more()["z34"], 0.341, 256, 4000), 1e-6) == 10
    assert cycle_x(0.34)["period"] == 4 and cycle_x(0.34, (1, 1))["period"] == 5       # 共存
    Mu = card_values("mu")["mu"]
    assert abs(Mu["G_split2"] - 0.271) < 1e-3 and abs(Mu["G_flip"] - 0.2877) < 1e-4 and 0.1 < Mu["G_split1"] < 0.11 and 0.13 < Mu["G_join"] < 0.15 and Mu["mu_max_pos"] < 0.8
    assert abs(Mu["mu_285"][0].real + 0.9418) < 6e-4 and abs(Mu["mu_29"][0].real + 1.0483) < 6e-4
    for mu_ in mu_path()["mu"]:
        assert abs(np.prod(mu_) - AREA) < 2e-6
    stamp("畫廊、倍週期、乘數路徑（書上錯誤 2）")
    # 10. 掃描、擲硬幣、雙胞胎（書上錯誤 3）
    Sw = card_values("sweep")["sweep"]
    assert abs(Sw["G_peak"] - 0.113) < 1e-3 and abs(Sw["r_peak"] - 1.128) < 1e-3 and 0.30 < Sw["G_split"] < 0.306
    Co = coin_flips()
    assert Co["n"] == 401 and abs(Co["frac_N"] - 0.489) < 5e-4 and abs(Co["runs"] - Co["runs_expect"]) < 3 * Co["runs_sd"]
    assert Co["sign"][300] > 0 and Co["sign"][301] < 0 and abs(COIN_TOPS[300] - 0.4) < 1e-9 and abs(COIN_TOPS[301] - 0.4002) < 1e-9
    assert Sw["x_end"][0] > 0.99 and Sw["x_end"][1] < -0.99              # 和 sweep(0.4)、sweep(0.4002) 同一支積分器
    Tw = twin()
    assert _near(Tw["N"], [1.0981, 0.2252], 6e-5) and _near(Tw["M"], [-0.8406, 0.1594], 6e-5) and _near(Tw["half"], Tw["M"], 1e-6)
    Ex = exer10()
    assert abs(Ex["G_down_jump"] - 0.074) < 5e-4 and abs(Ex["G_up_jump"] - 0.0467) < 5e-4 and Ex["p_big"] == 1 and Ex["p_small"] == 1
    assert _near(Ex["big"], [1.1672, 0.1172], 6e-5) and _near(Ex["small"], [0.5887, 0.2969], 1e-4) and abs(Ex["r_big"] - 1.1731) < 6e-5 and abs(Ex["r_small"] - 0.6593) < 6e-5
    # 書上錯誤 1：同一點不同相位速度不同；(x, y, θ) 不交；唯一性（往前積再往回積回到原點）
    Cr = crossing_demo()
    assert abs(Cr["v"][0, 0] - Cr["v"][1, 0]) < 1e-3 and abs(Cr["v"][0, 1] - Cr["v"][1, 1]) > 0.1 and Cr["gap3"] > 0.3
    assert abs((Cr["v"][0, 1] - Cr["v"][1, 1]) - 0.3 * (math.cos(Cr["theta"][0]) - math.cos(Cr["theta"][1]))) < 1e-3
    a_, b_ = _adv(1.0, 0.0, 0.0, 0.3, K0, OM0, 0.002, 5000)
    a_, b_ = _adv(a_, b_, 10.0, 0.3, K0, OM0, -0.002, 5000)
    assert abs(a_ - 1) < 1e-8 and abs(b_) < 1e-8
    stamp("掃描、擲硬幣、對稱雙胞胎、書上錯誤 1、3、習題 9.10")
    # 11. Γ = 0.5
    G5 = card_values("g05")["g05"]
    assert abs(G5["lam"] - 0.165) < 2e-3 and abs(G5["lam_return"] - 0.83) < 0.01 and abs(G5["xpos"] - 0.33) < 5e-3     # 統計誤差約 0.001（不同起點 0.1641–0.1664）
    l1, l2 = lyapunov_qr(0.5)
    assert abs(l1 - G5["lam"]) < 3e-3 and abs(l1 + l2 + K0) < 1e-6, (l1, l2)
    b = attractor_box()
    assert _near(b["x"][0], [-1.368, 1.288], 2e-3) and _near(b["y"][0], [-0.468, 0.981], 2e-3)
    assert _near(b["x"][4], -b["x"][0][::-1], 0.03) and _near(b["y"][4], -b["y"][0][::-1], 0.03)      # θ + π：鏡像
    L_ = card_values("lyap")["lyap"]
    assert _near([L_[0.33], L_[0.35], L_[0.37]], [0.1069, 0.0185, -0.0631], [2e-3, 6e-4, 6e-4]), L_
    assert abs(L_[0.6]) < 0.03, L_                                       # 0.6 有的起點落在週期 5，不上字幕
    # 12. 鞍點與流形
    Sa = card_values("saddle")["saddle"]
    assert _near(Sa[0.1]["z"], [-0.0382, 0.0070], 6e-5) and abs(Sa[0.1]["mu_u"] - 75.43) < 0.02 and abs(Sa[0.1]["mu_s"] - 0.00293) < 6e-6
    assert _near(Sa[0.27]["z"], [-0.1035, 0.0190], 6e-5) and abs(Sa[0.27]["mu_u"] - 72.81) < 0.02 and abs(Sa[0.27]["mu_s"] - 0.00304) < 6e-6
    assert _near(Sa[0.4]["z"], [-0.1539, 0.0285], 6e-5) and abs(Sa[0.4]["mu_u"] - 69.24) < 0.02 and abs(Sa[0.4]["mu_s"] - 0.0032) < 6e-6
    assert all(abs(v["prod"] - AREA) < 1e-5 for v in Sa.values())
    Mn = melnikov()
    assert abs(Mn - 0.2616) < 5e-5 and abs(Mn - melnikov_quad()) < 1e-9
    y0 = lambda t: -(2 ** 0.5) / math.cosh(t) * math.tanh(t)            # noqa: E731
    assert abs(quad(lambda t: y0(t) ** 2, -30, 30)[0] - 4 / 3) < 1e-9
    Ta = first_tangency()
    print(f"      首次相切 Γ_c = {Ta['G_fine']:.5f}（粗 {Ta['G']:.5f}；四個相位＋鏡像的全距 {Ta['spread']:.1e}）；Melnikov {Ta['melnikov']:.5f}，比值 {Ta['ratio']:.4f}")
    assert abs(Ta["G"] - Ta["G_fine"]) < 2e-5 and Ta["spread"] < 1e-4 and abs(Ta["ratio"] - 1) < 0.02
    c_lo, c_hi = [manifolds(Ta["G_fine"] + d, L=9.0) for d in (-0.002, 0.002)]
    no = sum(crossings(c_lo[a_][:], c_lo[b_][:])[0] for a_ in ("Wu_r", "Wu_l") for b_ in ("Ws_r", "Ws_l"))
    yes = sum(crossings(c_hi[a_][:], c_hi[b_][:])[0] for a_ in ("Wu_r", "Wu_l") for b_ in ("Ws_r", "Ws_l"))
    assert no == 0 and yes >= 4, (no, yes)
    assert sum(crossings(manifolds(0.26)[a_], manifolds(0.26)[b_])[0] for a_ in ("Wu_r",) for b_ in ("Ws_r",)) == 0 and crossings(manifolds(0.27)["Wu_r"], manifolds(0.27)["Ws_r"])[0] > 0
    stamp("Γ = 0.5、鞍點、流形、首次相切、Melnikov")
    # 13. 馬蹄
    for n in (1, 2, 3):
        St = horseshoe_stage(n)
        assert len(St["V"]) == 2 ** n and len(St["H"]) == 2 ** n and abs(sum(b - a for a, b in St["V"]) - (2 / HS_L) ** n) < 1e-12
    St = horseshoe_stage(1)
    us = np.linspace(St["V"][0][0], St["V"][0][1], 5)
    im = horseshoe_map(np.column_stack([us, 0 * us + 0.5]))
    assert _near(im[:, 0], np.linspace(0, 1, 5), 1e-12) and _near(im[:, 1], 0.2, 1e-12)
    us = np.linspace(St["V"][1][0], St["V"][1][1], 5)
    im = horseshoe_map(np.column_stack([us, 0 * us + 1.0]))
    assert _near(np.sort(im[:, 0]), np.linspace(0, 1, 5), 1e-12) and _near(im[:, 1], 0.7, 1e-12)
    assert _near(horseshoe_shape(0.0, 8)[0], (0, 0), 1e-12) and abs(np.ptp(horseshoe_shape(1.0)[:, 0]) - HS_L) < 1e-12 and abs(np.ptp(horseshoe_shape(1.0)[:, 1]) - HS_B) < 1e-12
    # 14. 習題 9.9、書上錯誤 6
    Pe = pendulum_section()
    assert Pe["distinct"] > 0.95 * Pe["n"], Pe
    Pr = program09d()
    assert abs(Pr["ratio"] - 1.00503) < 1e-5 and abs(Pr["r_literal"] - 1.125) < 1e-3 and abs(Pr["r_true"] - 1.121) < 1e-3, Pr
    assert abs(first_method(np.array([0.2]))["r"].std()) < 1e-4
    F = first_method()
    assert F["r"].shape == (401, 64)
    assert len(card_values()) == len(_PARTS)
    stamp("馬蹄、習題 9.9、Program 09d、card_values")
    # 15. 書上文字
    t = verify_book_text()
    if t is not None:
        assert all(t.values()), [k for k, v_ in t.items() if not v_]
    print(f"ds_poincare 全部驗證通過（{time.perf_counter() - t0:.1f} 秒）")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
