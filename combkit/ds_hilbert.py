# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_hilbert.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_hilbert.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 11 章 The Second Part of Hilbert's Sixteenth Problem 的數學（別名 D11）
（純 Python＋numpy／scipy，不 import manim；sympy 只在 check() 與 focal 用；numba 用來加速，沒有 numba 時同一份程式用純 Python 跑，慢約 100 倍）。
依賴同目錄的 ds_lcbif（D10：多項式積分器 Sys、ret、cycle、zeros、focal）與 ds_core（classify）。
式子、頁碼、書上錯誤的細節見 ref\\md\\ch11_formulas.md（相對於 C:\\mypython\\manim\\projects\\lynch_ds）。
**場景不要在 play 或 updater 裡積分**：開頭算好存成陣列，或取 card_values；下面的函式都不到 1 秒（第一次建快取、編 numba 例外）。
全章的主線是一根尺：環的個數「下界（造得出來）≤ 真值 ≤ 上界（證得出來）」。

系統（都是 D10.Sys；.px、.py 是 dict {(i, j): 係數}）
    EX1A、EX1B、EX2          例 11.1(a)、(b)、例 11.2（函式，回傳 Sys）；EXER[k]()：習題 k，k = 1…5（4、5 是更正版 ẏ = −x）；EXER_PRINTED[4/5]()：書上印的 ẏ = −y
    degree(S)               總次數 n
    thm4_sys(a1, a2, a3)    式 (11.6)  ẋ = y − (a1 x + a2 x² + a3 x³)、ẏ = −x
    rel_sys(mu)             式 (11.7)  ẋ = μ(y − F(x))、ẏ = −x/μ，F = x³ − x
    F_cubic(x)、dF_cubic(x)
    lien5(a1, a3, a5, eps=1)  式 (11.10)（習題 11.8、11.10）ẋ = y − ε(a1 x + a3 x³ + a5 x⁵)、ẏ = −x
    quad3_sys()             非書上：有三個看得見的小環的二次系統（Kapteyn–Bautin 形式；見 quad3）

緊化（Poincaré，§11.2）
    sphere(x, y) -> (X, Y, Z)   中心投影到上半球；disk(x, y) -> (X, Y)  俯視（圓盤座標，r → ∞ 時落在單位圓上）；undisk(u, v) -> (x, y)
    PQ_hat(S, u, v, w)      w^n P(u/w, v/w)、w^n Q(u/w, v/w)：球面上的向量場（w = 0 也有定義）
    sphere_traj(S, z0, t_end, h=0.01, nmax=1500, on_sphere=False) -> (N,3)
                            球面上的軌跡（時間已乘 w^{1−n}，所以有限時間不爆；t_end < 0 反向）。z0 是平面點 (x, y)，on_sphere=True 時是球面點 (u, v, w)
    g_theta(S, th)、f_theta(S, th)   定理 11.1 的 g_{n+1}(θ) = cos θ Q_n − sin θ P_n、f_{n+1}(θ) = cos θ P_n + sin θ Q_n（向量化）
    inf_roots(S) -> [θ…]     g_{n+1} 在 [0, 2π) 的根（g ≡ 0 回傳 None）
    chart_X(S, y, z)、chart_Y(S, x, z) -> (ẏ, ż) 或 (ẋ, ż)   定理 11.2 取「−」號：X > 0（Y > 0）半球上的真實方向
    inf_points(S) -> [dict(theta, chart "X"|"Y", p, eig, kind, along, trans), …]   無窮遠的平衡點（只列 cos θ > 0 或 θ = π/2 那一半）；
                            along：沿赤道的特徵值（符號）＝ g'(θ)；trans：離開赤道方向的 −f_{n+1}(θ)；kind 用 ds_core.classify，線性部分為零時是 "nonhyperbolic"
    chart_sys(S, which="X") -> Sys   定理 11.2 的右邊當成 (y, z)（"Y"：(x, z)）平面上的多項式系統（畫圖用）
    great_line(p, v, n=400) -> (n,2)   平面上的直線在圓盤上的樣子（半圓弧）
    ex1_orbits() -> dict(lines, arcs, spiral)   例 11.1 的圓盤軌跡；spiral 是 (b) 的 (N,3) 球面點
    line_L1()               例 11.2 的 L1：1 + x − 3y = 0 的圓盤曲線
    hemi_runs(nlat=4, nlon=12, n=61) -> list[(n,3)]   上半球的經緯線（給 DD.Wire3D）

例 11.2
    ex2_cycles() -> dict(A=…, O=…)   A：繞 (0,1) 的穩定環；O：繞原點的不穩定環；各 dict(c, T, kind, pts (n,2) 圓盤前的平面座標, box, I（∮div）)
    ex2_arcs() -> dict(saddle_out, saddle_in, spirals)   例 11.2 的圓盤軌跡（數學座標，(N,2)）：右鞍點流出的分界線、流進左鞍點的分界線、幾條螺線

非書上：三個環的二次系統
    quad3(cs=(0.1, 0.2, 0.3)) -> dict(l1, l2, l3, l4, l5, l6, cs, kinds, eq2, dmax)   Newton 解 (λ1, λ5, λ4) 讓三個環恰好在 cs；快取
    quad3_d(cs) -> d(c)      RAY_X_CCW 上的位移函數；quad3_cycles() -> [dict(pts, kind, c, T), …]
    bautin_etas() -> dict(v3, v5, v7, ok)   用 D10.focal 重算 Bautin 的三個焦點量（因式分解，字串）

定理 11.3、11.4（式 (11.6)）
    div_loop(S, c, ray=RAY_Y, n=4000) -> dict(T, I（∮div dt）, I_x（∮x dt）)
    hprime(S, c, ray=RAY_Y, dc=1e-5) -> h'(c)（第二法：等於 exp(∮div)）
    lyap_V(x, y, a2)、lyap_dV(x, y, a1, a2, a3)   p. 284 的 Lyapunov 函數與它的導數（向量化）
    thm4_tangent(a1, a2, a3) -> dict(C, y0, x1)   與 x = ±x1 相切的等高線 V = C
    thm4_cycle(a1, a2, a3) -> dict(c, T, pts, box, I, kind)
    x_book(a1, a3) = √(−a1/a3)；x_fix(a1, a3) = √(−a1/(3a3))（更正版的線）
    arcs4(S, c, x0, a1, a3) -> dict(top, right, bottom, left, total)   一圈分成四段的 ∫−(a1 + 3a3 x²) dt（直線 |x| = x0；非閉軌也能算）
    div_runs(a1, a2, a3) -> dict(pos, neg)   環上 div > 0、< 0 的段（list of (N,2)）
    div_accum(a1, a2, a3) -> dict(pts, I, t)   環上累加的 ∫div dt（給 Readout）

大參數（定理 11.5、式 (11.7)、(11.8)）
    rel_cycle(mu, n=400) -> dict(mu, c, T, pts (n,2)（弧長等分，起點在 c）, amp（x 最大值）, ymax, ts, xs（一週期 x(t)）, Xs（同步的 (x, y)；≤ 1200 點）)
    jordan(n=400) -> (n,2)   極限曲線 J（x 由 1/√3 沿 F 到 2/√3…的閉曲線）
    haus(P, Q) -> Hausdorff 距離
    T_lead(mu) = (3 − 2 ln 2) μ
    relax_family(mus=None, n=400) -> dict(mu, curves (m,n,2), T, amp)  給 DD.FrameCurve（快取）
    annulus(mu=20, h=0.12, d1=0.08) -> dict(outer (N,2), inner (N,2), pts{1…10}, ok, margin)  圖 11.14 的環形區域（數值核對：每一段都向內）

局部（§11.4）
    TABLE                   表 11.1 數位化的 dict {(m, n): 值}
    Hhat_formula(m, n)      p. 290 的公式（沒有公式回傳 None）；hat_cells(mmax=9, nmax=9) -> dict {(m, n): 值}（畫表用）
    u_of(m) = m + 1         第 10 章的 Ĥ(u, v) 用 F 的次數，第 11 章用 f 的次數

Liénard 的邊界案例
    lien_counter_sys()      F = x(x² − 1)²：符合書上寫的 Liénard 定理條件卻沒有環
    mel_lien(r, a)          ẋ = y − εF(x) 的 Melnikov 函數／π r²（a = {k: 係數}）；mel_roots(a) -> 正根
    ex10_cycles(a1, a3, a5, eps=1, cmax=4) -> [dict(pts, kind, c), …]
    ex10_gap(a3, eps=1) -> max_c d(c)（a1 = a5 = 1）；ex10_thresh(eps=1) -> a3*：a3 < a3* 才有兩個環
BOUNDS                      書上列的歷史結果（**沒有程式驗證**：dict(tex, who, year, note)）
config_fig(kind) -> list[(N,2)]   圖 11.1（"fig1"）、圖 11.2（"fig2"）配置的示意（圓盤座標；自己畫的，不是書上的圖）

card_values(*parts)：V = D11.card_values("ex2")["ex2"]；part 名 compact、ex1、charts、exers、ex2、quad3、thm3、thm4、relax、annulus、hat、ex10、lienard、bounds
    key 的清單見 ref\\md\\ch11_formulas.md 最後一節。
check()：`python utils/ds_hilbert.py` 印出「ds_hilbert 全部驗證通過」（快取都在的時候少於 40 秒）。
"""
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

if __name__ == "__main__":              # numba 的快取記著模組名，直接執行時也要找得到（同 ds_lcbif）
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

try:
    from . import ds_core as DC
    from . import ds_lcbif as D10
except ImportError:
    from utils import ds_core as DC
    from utils import ds_lcbif as D10

njit = D10.njit
Sys, Ray, RAY_Y, RAY_X_CCW = D10.Sys, D10.Ray, D10.RAY_Y, D10.RAY_X_CCW
CACHE = D10.CACHE
_memo, _cached = D10._memo, D10._cached
TAU = 2.0 * math.pi
SQ3 = math.sqrt(3.0)
XM, XJ = 1.0 / SQ3, 2.0 / SQ3             # F 的極小點、跳躍的落點
FM = XM ** 3 - XM                         # F(1/√3) = −2/(3√3)


# ---------------------------------------------------------------- 系統
def degree(S):
    return int(max(i + j for (i, j) in list(S.px) + list(S.py)))


def EX1A():
    return Sys({(1, 0): -1.0, (0, 1): 2.0}, {(1, 0): 2.0, (0, 1): 2.0}, "ex1a")


def EX1B():
    return Sys({(1, 0): 1.0, (0, 1): 1.0}, {(1, 0): -1.0, (0, 1): 1.0}, "ex1b")


def EX2():
    return Sys({(1, 0): -0.5, (0, 1): -1.0, (2, 0): -1.0, (1, 1): 1.0, (0, 2): 1.0}, {(1, 0): 1.0, (2, 0): 1.0, (1, 1): -3.0}, "ex2")


EXER = {
    1: lambda: Sys({(0, 1): 1.0}, {(1, 0): -4.0, (0, 1): -5.0}, "exer1"),
    2: lambda: Sys({(1, 0): -3.0, (0, 1): 4.0}, {(1, 0): -2.0, (0, 1): 3.0}, "exer2"),
    3: lambda: Sys({(2, 0): 1.0, (0, 2): 1.0, (0, 0): -1.0}, {(1, 1): 5.0, (0, 0): -5.0}, "exer3"),
    4: lambda: Sys({(0, 1): 1.0, (3, 0): -1.0, (1, 0): -1.0}, {(1, 0): -1.0}, "exer4"),
    5: lambda: Sys({(0, 1): 1.0, (3, 0): -1.0, (1, 0): 1.0}, {(1, 0): -1.0}, "exer5"),
}
EXER_PRINTED = {
    4: lambda: Sys({(0, 1): 1.0, (3, 0): -1.0, (1, 0): -1.0}, {(0, 1): -1.0}, "exer4p"),
    5: lambda: Sys({(0, 1): 1.0, (3, 0): -1.0, (1, 0): 1.0}, {(0, 1): -1.0}, "exer5p"),
}


def thm4_sys(a1, a2, a3):
    return D10.lienard({1: a1, 2: a2, 3: a3})


def rel_sys(mu):
    mu = float(mu)
    return Sys({(0, 1): mu, (1, 0): mu, (3, 0): -mu}, {(1, 0): -1.0 / mu}, "11.7")


def F_cubic(x):
    return x ** 3 - x


def dF_cubic(x):
    return 3 * x ** 2 - 1


def lien5(a1, a3, a5, eps=1.0):
    return D10.lienard({1: eps * a1, 3: eps * a3, 5: eps * a5})


def lien_counter_sys():
    return D10.lienard({1: 1.0, 3: -2.0, 5: 1.0})


# ---------------------------------------------------------------- 緊化
def sphere(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    w = 1.0 / np.sqrt(1.0 + x * x + y * y)
    return x * w, y * w, w


def disk(x, y):
    X, Y, _ = sphere(x, y)
    return X, Y


def undisk(u, v):
    u, v = np.asarray(u, float), np.asarray(v, float)
    w = np.sqrt(np.maximum(1.0 - u * u - v * v, 1e-300))
    return u / w, v / w


def PQ_hat(S, u, v, w):
    n = degree(S)
    P = sum(c * u ** i * v ** j * w ** (n - i - j) for (i, j), c in S.px.items())
    Q = sum(c * u ** i * v ** j * w ** (n - i - j) for (i, j), c in S.py.items())
    return P, Q


@njit(cache=True)
def _sph(tx, ty, n, u, v, w, pu, pv, pw):
    pu[0] = pv[0] = pw[0] = 1.0
    for i in range(1, n + 1):
        pu[i] = pu[i - 1] * u
        pv[i] = pv[i - 1] * v
        pw[i] = pw[i - 1] * w
    P = 0.0
    for k in range(tx.shape[0]):
        i, j = int(tx[k, 0]), int(tx[k, 1])
        P += tx[k, 2] * pu[i] * pv[j] * pw[n - i - j]
    Q = 0.0
    for k in range(ty.shape[0]):
        i, j = int(ty[k, 0]), int(ty[k, 1])
        Q += ty[k, 2] * pu[i] * pv[j] * pw[n - i - j]
    s = u * P + v * Q
    return P - u * s, Q - v * s, -w * s


@njit(cache=True)
def _sph_traj(tx, ty, n, u, v, w, h, steps, every):
    pu, pv, pw = np.empty(n + 1), np.empty(n + 1), np.empty(n + 1)
    m = steps // every + 1
    out = np.empty((m, 3))
    out[0, 0], out[0, 1], out[0, 2] = u, v, w
    k = 1
    for i in range(1, steps + 1):
        a1, b1, c1 = _sph(tx, ty, n, u, v, w, pu, pv, pw)
        a2, b2, c2 = _sph(tx, ty, n, u + .5 * h * a1, v + .5 * h * b1, w + .5 * h * c1, pu, pv, pw)
        a3, b3, c3 = _sph(tx, ty, n, u + .5 * h * a2, v + .5 * h * b2, w + .5 * h * c2, pu, pv, pw)
        a4, b4, c4 = _sph(tx, ty, n, u + h * a3, v + h * b3, w + h * c3, pu, pv, pw)
        u += h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        v += h / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
        w += h / 6 * (c1 + 2 * c2 + 2 * c3 + c4)
        r = np.sqrt(u * u + v * v + w * w)
        u, v, w = u / r, v / r, w / r
        if i % every == 0:
            out[k, 0], out[k, 1], out[k, 2] = u, v, w
            k += 1
    return out[:k]


def sphere_traj(S, z0, t_end, h=0.01, nmax=1500, on_sphere=False):
    p = np.asarray(z0, float) if on_sphere else np.array(sphere(z0[0], z0[1]), float)
    steps = max(int(abs(t_end) / h), 1)
    every = max(1, steps // (nmax - 1))
    return _sph_traj(S.tx, S.ty, degree(S), float(p[0]), float(p[1]), float(p[2]), float(math.copysign(h, t_end)), steps, every)


def _hom(S, n):
    Pn = {k: c for k, c in S.px.items() if k[0] + k[1] == n}
    Qn = {k: c for k, c in S.py.items() if k[0] + k[1] == n}
    return Pn, Qn


def _ev(d, c, s):
    return sum(v * c ** i * s ** j for (i, j), v in d.items()) if d else 0.0 * c


def g_theta(S, th):
    th = np.asarray(th, float)
    c, s = np.cos(th), np.sin(th)
    Pn, Qn = _hom(S, degree(S))
    return c * _ev(Qn, c, s) - s * _ev(Pn, c, s)


def f_theta(S, th):
    th = np.asarray(th, float)
    c, s = np.cos(th), np.sin(th)
    Pn, Qn = _hom(S, degree(S))
    return c * _ev(Pn, c, s) + s * _ev(Qn, c, s)


def _g_coeffs(S):
    """g_{n+1}(cos, sin) = Σ_k A_k cos^{n+1−k} sin^k -> A（長 n+2）。"""
    n = degree(S)
    A = np.zeros(n + 2)
    Pn, Qn = _hom(S, n)
    for (i, j), v in Qn.items():          # cos · Q
        A[j] += v
    for (i, j), v in Pn.items():          # −sin · P
        A[j + 1] -= v
    return A


def inf_roots(S, tol=1e-9):
    A = _g_coeffs(S)
    if np.max(np.abs(A)) < tol:
        return None
    n1 = len(A) - 1
    deg = max(k for k in range(n1 + 1) if abs(A[k]) > tol)
    th = []
    for t in np.roots(A[deg::-1][::1]) if deg > 0 else []:
        if abs(t.imag) < 1e-7:
            th.append(math.atan(t.real))
    if deg < n1:                          # cos θ 是因子
        th.append(math.pi / 2)
    out = []
    for a in th:
        for b in (a, a + math.pi):
            b = b % TAU
            if all(min(abs(b - q), TAU - abs(b - q)) > 1e-6 for q in out):
                out.append(b)
    return sorted(out)


def chart_X(S, y, z):
    n = degree(S)
    P = sum(c * y ** j * z ** (n - i - j) for (i, j), c in S.px.items())
    Q = sum(c * y ** j * z ** (n - i - j) for (i, j), c in S.py.items())
    return Q - y * P, -z * P


def chart_Y(S, x, z):
    n = degree(S)
    P = sum(c * x ** i * z ** (n - i - j) for (i, j), c in S.px.items())
    Q = sum(c * x ** i * z ** (n - i - j) for (i, j), c in S.py.items())
    return P - x * Q, -z * Q


def chart_sys(S, which="X"):
    """定理 11.2 的右邊（取 − 號）當成多項式系統 (y, z) 或 (x, z) -> Sys（畫圖用）。"""
    n = degree(S)
    tx, ty = {}, {}

    def add(d, k, v):
        d[k] = d.get(k, 0.0) + v
    first, second = (S.px, S.py) if which == "X" else (S.py, S.px)      # first 是分母那一個（X：P；Y：Q）
    for (i, j), c in first.items():
        a, b = (j, n - i - j) if which == "X" else (i, n - i - j)
        add(tx, (a + 1, b), -c)
        add(ty, (a, b + 1), -c)
    for (i, j), c in second.items():
        a, b = (j, n - i - j) if which == "X" else (i, n - i - j)
        add(tx, (a, b), c)
    return Sys({k: v for k, v in tx.items() if v != 0}, {k: v for k, v in ty.items() if v != 0}, "chart" + which)


def _jac2(f, a, b, h=1e-6):
    fa = np.array([f(a + h, b), f(a - h, b)], float)
    fb = np.array([f(a, b + h), f(a, b - h)], float)
    return np.array([[(fa[0, 0] - fa[1, 0]) / (2 * h), (fb[0, 0] - fb[1, 0]) / (2 * h)],
                     [(fa[0, 1] - fa[1, 1]) / (2 * h), (fb[0, 1] - fb[1, 1]) / (2 * h)]])


def inf_points(S):
    out = []
    R = inf_roots(S) or []
    for th in R:
        c = math.cos(th)
        if c > 1e-9:
            chart, p = "X", (math.tan(th), 0.0)
            J = _jac2(lambda y, z: chart_X(S, y, z), *p)
        elif abs(c) <= 1e-9 and math.sin(th) > 0:
            chart, p = "Y", (0.0, 0.0)
            J = _jac2(lambda x, z: chart_Y(S, x, z), *p)
        else:
            continue
        if np.max(np.abs(J)) < 1e-7:
            kind, eig = "nonhyperbolic", np.zeros(2)
        else:
            d = DC.classify(J)
            kind, eig = d["kind"], d["eig"]
        dg = float((g_theta(S, th + 1e-6) - g_theta(S, th - 1e-6)) / 2e-6)
        out.append(dict(theta=th, chart=chart, p=p, eig=eig, kind=kind, along=dg, trans=-float(f_theta(S, th))))
    return out


def great_line(p, v, n=400):
    """過 p、方向 v 的直線 → 圓盤上的弧（t 用 tan 均勻取，端點落在單位圓）。"""
    a = np.tan(np.linspace(-math.pi / 2 + 1e-3, math.pi / 2 - 1e-3, n))
    x, y = p[0] + a * v[0], p[1] + a * v[1]
    return np.column_stack(disk(x, y))


def line_L1(n=400):
    return great_line((-1.0, 0.0), (3.0, 1.0), n)


def hemi_runs(nlat=4, nlon=12, n=61):
    runs = []
    t = np.linspace(0, TAU, 2 * n)
    for k in range(nlat):                 # 緯線（含赤道）
        z = k / nlat
        r = math.sqrt(1 - z * z)
        runs.append(np.column_stack([r * np.cos(t), r * np.sin(t), z + 0 * t]))
    p = np.linspace(0, math.pi / 2, n)
    for k in range(nlon):                 # 經線
        a = TAU * k / nlon
        runs.append(np.column_stack([np.cos(p) * math.cos(a), np.cos(p) * math.sin(a), np.sin(p)]))
    return runs


def ex1_orbits():
    """例 11.1 的圓盤軌跡：a = dict(lines=[y=2x, y=−x/2], arcs=[…])、b = 一條由原點旋出去的螺線（(N,3) 球面點，給 Curve3D；圓盤取前兩欄）。"""
    def build():
        A = EX1A()
        v1, v2 = (1.0, 2.0), (2.0, -1.0)
        arcs = []
        for a, b in ((1, 1), (1, -1), (-1, 1), (-1, -1)):       # 四個象限，各兩條
            for s in (0.15, 0.7):
                p = np.array(v1) * a * s * 0.2 + np.array(v2) * b * 0.8
                X = D10.traj(A, p, 12.0, h=0.002, big=1e7)
                Y = D10.traj(A, p, -12.0, h=0.002, big=1e7)
                arcs.append(np.vstack([np.column_stack(disk(Y[::-1, 0], Y[::-1, 1])), np.column_stack(disk(X[:, 0], X[:, 1]))]))
        B = sphere_traj(EX1B(), (0.02, 0.0), 14.0, h=0.01)
        return dict(lines=[great_line((0, 0), v1), great_line((0, 0), v2)], arcs=arcs, spiral=B)
    return _memo("d11_ex1o", build)


# ---------------------------------------------------------------- 定理 11.3：∮div
def _loop(S, c, ray=RAY_Y, h=0.001, n=4000, tmax=300.0):
    c1, T = D10.ret(S, c, ray, h, tmax, 1e4)
    z0 = ray.point(c)
    m = max(int(round(T / h)), 2)
    every = max(1, m // (n - 1))
    # 走到 T 的整數步：最後一點是 h(c)
    while m % every:
        m += 1
    X = D10._traj(S.tx, S.ty, float(z0[0]), float(z0[1]), float(T / m), m, every, 1e6, S.deg)
    return X, T, c1


def _simpson_periodic(v, dt):
    w = np.ones(len(v))
    w[0] = w[-1] = 0.5
    return float(np.sum(v * w) * dt)


def _div(S, X):
    x, y = X[:, 0], X[:, 1]
    v = sum(c * i * x ** (i - 1) * y ** j for (i, j), c in S.px.items() if i > 0)
    v = v + sum(c * j * x ** i * y ** (j - 1) for (i, j), c in S.py.items() if j > 0)
    return v


def div_loop(S, c, ray=RAY_Y, n=4000):
    X, T, _ = _loop(S, c, ray, n=n)
    dt = T / (len(X) - 1)
    return dict(T=T, I=_simpson_periodic(_div(S, X), dt), I_x=_simpson_periodic(X[:, 0], dt))


def hprime(S, c, ray=RAY_Y, dc=1e-5):
    return (D10.ret(S, c + dc, ray, 0.0005)[0] - D10.ret(S, c - dc, ray, 0.0005)[0]) / (2 * dc)


# ---------------------------------------------------------------- 例 11.2
RAY_A = Ray((0.0, 1.0), (0.0, 1.0), (1.0, 0.0))      # 過 A 向上，順時針
RAY_O = Ray((0.0, 0.0), (0.0, 1.0), (-1.0, 0.0))     # 過 O 向上，逆時針


def _ex2_build():
    S = EX2()
    ca = D10.stable_cycle(S, RAY_A, c0=0.2, h=0.001, nmax=400)
    zs = D10.zeros(S, np.linspace(0.02, 0.5, 49), RAY_O, 0.001, 200.0, 50.0)
    co = zs[0][0]
    out = {}
    for name, c, ray, kind in (("A", ca, RAY_A, "stable"), ("O", co, RAY_O, "unstable")):
        C = D10.cycle(S, c, ray, h=0.0005, n=900)
        d = div_loop(S, c, ray)
        out[name] = dict(c=float(c), T=C["T"], kind=kind, pts=C["pts"], box=C["box"], I=d["I"])
    out["nzeros_O"] = len(zs)
    return out


def ex2_cycles():
    return _memo("d11_ex2", _ex2_build)


def _ex2_arcs_build():
    S = EX2()
    th = inf_roots(S)
    t1, t2 = th[0], th[1]                 # 0.37415、3.51574
    eps = 2e-3
    # 右鞍點流出的分界線：從靠近赤道的內側出發，順著流
    P0 = np.array([math.cos(t1) * math.sqrt(1 - eps ** 2), math.sin(t1) * math.sqrt(1 - eps ** 2), eps])
    out_s = sphere_traj(S, P0, 60.0, on_sphere=True)
    Q0 = np.array([math.cos(t2) * math.sqrt(1 - eps ** 2), math.sin(t2) * math.sqrt(1 - eps ** 2), eps])
    in_s = sphere_traj(S, Q0, -60.0, on_sphere=True)
    sp = []
    for z0, T in (((0.05, 1.0), 200.0), ((0.05, 0.0), -200.0)):
        sp.append(sphere_traj(S, z0, T)[:, :2])
    return dict(t1=t1, t2=t2, saddle_out=out_s[:, :2], saddle_in=in_s[:, :2], spirals=sp)


def ex2_arcs():
    return _memo("d11_ex2arcs", _ex2_arcs_build)


# ---------------------------------------------------------------- 非書上：三個環的二次系統（Kapteyn–Bautin 形式）
def kap_sys(l1, l2, l3, l4, l5, l6):
    return Sys({(1, 0): l1, (0, 1): -1.0, (2, 0): -l3, (1, 1): 2 * l2 + l5, (0, 2): l6},
               {(1, 0): 1.0, (0, 1): l1, (2, 0): l2, (1, 1): 2 * l3 + l4, (0, 2): -l2}, "kapteyn")


def _quad3_build(cs):
    cs = np.array(cs, float)
    l2, l3, l6 = 1.0, 1.0, 0.0

    def dv(p):
        S = kap_sys(p[0], l2, l3, -5.0 + p[2], p[1], l6)
        return np.array([D10.ret(S, c, RAY_X_CCW, 0.001, 60.0)[0] - c for c in cs])
    p = np.zeros(3)
    for _ in range(12):
        f = dv(p)
        J = np.zeros((3, 3))
        for k in range(3):
            q = p.copy()
            q[k] += 1e-5
            J[:, k] = (dv(q) - f) / 1e-5
        p = p + np.linalg.solve(J, -f)
        if np.max(np.abs(f)) < 1e-13:
            break
    S = kap_sys(p[0], l2, l3, -5.0 + p[2], p[1], l6)
    eq = [e for e in DC.equilibria(S.f, ((-5, 5), (-5, 5))) if np.hypot(*e) > 1e-6]
    dd = D10.disp(S, np.linspace(0.02, 0.36, 171), RAY_X_CCW, 0.001, 60.0)
    return dict(l1=float(p[0]), l2=l2, l3=l3, l4=float(-5.0 + p[2]), l5=float(p[1]), l6=l6, cs=tuple(map(float, cs)),
                kinds=("stable", "unstable", "stable"), eq2=tuple(map(float, eq[0])), dmax=float(np.nanmax(np.abs(dd[:150]))))


def quad3(cs=(0.1, 0.2, 0.3)):
    return _memo(("d11_q3", tuple(cs)), lambda: _quad3_build(cs))


def quad3_sys():
    q = quad3()
    return kap_sys(q["l1"], q["l2"], q["l3"], q["l4"], q["l5"], q["l6"])


def quad3_d(cs):
    return D10.disp(quad3_sys(), cs, RAY_X_CCW, 0.001, 60.0)


def quad3_cycles():
    S = quad3_sys()
    q = quad3()
    return [dict(D10.cycle(S, c, RAY_X_CCW, 0.0005, 360), kind=k) for c, k in zip(q["cs"], q["kinds"])]


def bautin_etas():
    """用 D10.focal 算二次系統的前三個焦點量；ẋ = y + P、ẏ = −x + Q 是 Kapteyn 形式做 y → −y。"""
    from sympy import QQ, factor, ring, symbols
    R, l2, l3, l4, l5, l6 = ring("l2,l3,l4,l5,l6", QQ)
    P = {2: {(2, 0): -l3, (1, 1): -(2 * l2 + l5), (0, 2): l6}}
    Q = {2: {(2, 0): -l2, (1, 1): 2 * l3 + l4, (0, 2): l2}}
    e, _ = D10.focal(P, Q, R, 2)
    v3 = e[0]
    # 令 λ5 = 0 才有下一個；再令 λ4 = −5(λ3 − λ6)
    R2, l2, l3, l4, l6 = ring("l2,l3,l4,l6", QQ)
    P = {2: {(2, 0): -l3, (1, 1): -(2 * l2), (0, 2): l6}}
    Q = {2: {(2, 0): -l2, (1, 1): 2 * l3 + l4, (0, 2): l2}}
    e, _ = D10.focal(P, Q, R2, 3)
    v5 = e[1]
    R3, l2, l3, l6 = ring("l2,l3,l6", QQ)
    l4 = -5 * (l3 - l6)
    P = {2: {(2, 0): -l3, (1, 1): -(2 * l2), (0, 2): l6}}
    Q = {2: {(2, 0): -l2, (1, 1): 2 * l3 + l4, (0, 2): l2}}
    e, _ = D10.focal(P, Q, R3, 4)
    v7 = e[2]
    s = symbols("l2 l3 l4 l5 l6")     # noqa: F841
    return dict(v3=str(factor(v3.as_expr())), v5=str(factor(v5.as_expr())), v7=str(factor(v7.as_expr())),
                vanish=(str(e[0]), str(e[1])))


# ---------------------------------------------------------------- 定理 11.4
def lyap_V(x, y, a2):
    return np.exp(-2 * a2 * y) * (y - a2 * x * x + 1 / (2 * a2))


def lyap_dV(x, y, a1, a2, a3):
    return 2 * a2 * np.exp(-2 * a2 * y) * x * x * (a1 + a3 * x * x)


def x_book(a1, a3):
    return math.sqrt(-a1 / a3)


def x_fix(a1, a3):
    return math.sqrt(-a1 / (3 * a3))


def thm4_tangent(a1, a2, a3):
    """與 x = ±x1 相切的等高線：最大寬度發生在 y0 = a2 x1²。"""
    x1 = x_book(a1, a3)
    y0 = a2 * x1 * x1
    return dict(C=float(lyap_V(x1, y0, a2)), y0=y0, x1=x1)


def thm4_cycle(a1, a2, a3):
    def build():
        S = thm4_sys(a1, a2, a3)
        c = D10.stable_cycle(S, RAY_Y, c0=0.1, h=0.001, nmax=2000)
        C = D10.cycle(S, c, RAY_Y, h=0.0005, n=720)
        return dict(c=float(c), T=C["T"], pts=C["pts"], box=C["box"], I=div_loop(S, c)["I"], kind="stable")
    return _memo(("d11_t4", a1, a2, a3), build)


def arcs4(S, c, x0, a1, a3, n=20000):
    X, T, c1 = _loop(S, c, RAY_Y, h=0.0005, n=n)
    dt = T / (len(X) - 1)
    v = -(a1 + 3 * a3 * X[:, 0] ** 2)
    x, y = X[:, 0], X[:, 1]
    out = dict(top=0.0, right=0.0, bottom=0.0, left=0.0)
    w = np.full(len(v), dt)
    w[0] = w[-1] = dt / 2
    mid = np.abs(x) < x0
    # 上半的中段：起點 c 在正 y 軸，順時針先往右；下半是回程
    k_r = int(np.argmax(x))
    top = mid & (np.arange(len(x)) < k_r)
    top_l = mid & (np.arange(len(x)) > int(np.argmin(x)))
    bottom = mid & ~top & ~top_l
    out["top"] = float(np.sum((v * w)[top | top_l]))
    out["bottom"] = float(np.sum((v * w)[bottom]))
    out["right"] = float(np.sum((v * w)[x >= x0]))
    out["left"] = float(np.sum((v * w)[x <= -x0]))
    out["total"] = float(np.sum(v * w))
    out["c1"] = float(c1)
    del y
    return out


def div_accum(a1, a2, a3):
    """環上累加的 ∫div dt：dict(pts (720,2)（等時間）, I (720,) 由 0 累加到 ∮div, t)。給 Readout／flow_dots（同一條 k 公式）。"""
    C = thm4_cycle(a1, a2, a3)
    t, P = DC.solve(thm4_sys(a1, a2, a3).f, np.array([0.0, C["c"]]), (0.0, C["T"]), n=720)
    v = -(a1 + 2 * a2 * P[:, 0] + 3 * a3 * P[:, 0] ** 2)
    I = np.r_[0.0, np.cumsum(0.5 * (v[:-1] + v[1:]) * np.diff(t))]
    return dict(pts=P, I=I, t=t)


def div_runs(a1, a2, a3):
    C = thm4_cycle(a1, a2, a3)
    P = C["pts"]
    v = -(a1 + 2 * a2 * P[:, 0] + 3 * a3 * P[:, 0] ** 2)
    runs = dict(pos=[], neg=[])
    s = v > 0
    i = 0
    n = len(P)
    while i < n:
        j = i
        while j + 1 < n and s[j + 1] == s[i]:
            j += 1
        runs["pos" if s[i] else "neg"].append(P[i:min(j + 2, n)])
        i = j + 1
    return runs


# ---------------------------------------------------------------- 定理 11.5：大參數
def rel_cycle(mu, n=400):
    def build():
        S = rel_sys(mu)
        h = min(0.002, 0.02 / mu)
        tmax = 3.0 * mu + 40.0
        big = 40.0 / min(mu, 1.0) + 40.0
        guess = max(0.385, XJ / mu)

        def d(c):
            return D10.ret(S, c, RAY_Y, h, tmax, big)[0] - c
        lo, hi = 0.6 * guess, 1.8 * guess
        if mu >= 5:                       # 收縮極強：直接迭代
            c = 0.5
            for _ in range(30):
                c1 = D10.ret(S, c, RAY_Y, h, tmax, big)[0]
                if abs(c1 - c) < 1e-11:
                    c = c1
                    break
                c = c1
        else:
            c = brentq(d, lo, hi, xtol=1e-10)
        _, T = D10.ret(S, c, RAY_Y, h, tmax, big)
        m = int(round(T / h))
        every = max(1, m // 39999)
        while m % every:
            m += 1
        X = D10._traj(S.tx, S.ty, 0.0, float(c), float(T / m), m, every, 1e6, S.deg)
        amp = float(np.max(np.abs(X[:, 0])))
        P = D10.resample(X, n)
        k = max(1, len(X) // 1200)
        return dict(mu=float(mu), c=float(c), T=float(T), pts=P, amp=amp, ymax=float(np.max(X[:, 1])),
                    ts=np.linspace(0, T, len(X))[::k], xs=X[::k, 0], Xs=X[::k])
    return _memo(("d11_rel", float(mu), n), build)


def jordan(n=400):
    """閉曲線 J：右支（x 由 2/√3 到 1/√3，y = F）、下面的水平線到 x = −2/√3、左支、上面的水平線。起點在 (2/√3, F(2/√3))。"""
    m = n // 4
    x = np.linspace(XJ, XM, m)
    r = np.column_stack([x, F_cubic(x)])
    b = np.column_stack([np.linspace(XM, -XJ, m), np.full(m, FM)])
    x = np.linspace(-XJ, -XM, m)
    l = np.column_stack([x, F_cubic(x)])
    t = np.column_stack([np.linspace(-XM, XJ, m), np.full(m, -FM)])
    return np.vstack([r, b, l, t])


def haus(P, Q):
    P, Q = np.asarray(P, float), np.asarray(Q, float)
    D = np.hypot(P[:, None, 0] - Q[None, :, 0], P[:, None, 1] - Q[None, :, 1])
    return float(max(D.min(axis=1).max(), D.min(axis=0).max()))


def T_lead(mu):
    return (3.0 - 2.0 * math.log(2.0)) * mu


REL_MU = tuple(float(v) for v in np.round(np.geomspace(1.0, 100.0, 25), 3))


def relax_family(mus=REL_MU, n=400):
    def build():
        C = [rel_cycle(m, n) for m in mus]
        cur = []
        for q in C:                       # 起點都放在 x 最大的點，變形才不會打轉
            P = q["pts"]
            k = int(np.argmax(P[:, 0]))
            cur.append(np.roll(P, -k, axis=0))
        return dict(mu=np.array(mus), curves=np.array(cur), T=np.array([q["T"] for q in C]), amp=np.array([q["amp"] for q in C]))
    return _cached("d11_relax", 1, build)


def _inward(S, poly):
    """折線 poly 每段中點的 n·f/|f|，n 是走向的右手邊 -> (值, 中點)。"""
    a, b = poly[:-1], poly[1:]
    m = 0.5 * (a + b)
    t = b - a
    L = np.hypot(t[:, 0], t[:, 1])
    ok = L > 1e-12
    nrm = np.column_stack([t[:, 1], -t[:, 0]]) / np.where(ok, L, 1.0)[:, None]
    fx, fy = S.fs(m[:, 0], m[:, 1])
    fn = np.hypot(fx, fy)
    v = (nrm[:, 0] * fx + nrm[:, 1] * fy) / np.where(fn > 0, fn, 1.0)
    return v[ok], m[ok]


def annulus(mu=20.0, h=0.12, d1=0.08, n=240):
    """圖 11.14：右半平面的外、內邊界（1→5、6→10），再用 (x, y) → (−x, −y) 補左半。回傳閉折線 outer、inner（都順時針）。"""
    eps = 1.0 / mu
    # 外邊界
    x4 = XM + 0.09
    s4 = dF_cubic(x4)
    y4 = F_cubic(x4) - h
    y5 = y4 - s4 * x4
    y1 = -y5
    x2 = brentq(lambda x: F_cubic(x) - y1, XM, 3.0)
    x34 = np.linspace(x2, x4, n)
    p1, p2, p3, p4, p5 = (0.0, y1), (x2, y1), (x2, y1 - h), (x4, y4), (0.0, y5)
    o_right = np.vstack([np.linspace(p1, p2, n), np.linspace(p2, p3, n // 4), np.column_stack([x34, F_cubic(x34) - h]), np.linspace(p4, p5, n // 2)])
    # 內邊界
    y6 = -FM
    kappa = 2.2 * eps * eps * XJ / d1
    x7 = brentq(lambda x: F_cubic(x) + d1 - (y6 - kappa * x), XM, 3.0)
    y7 = y6 - kappa * x7
    y8 = F_cubic(x7)
    x89 = np.linspace(x7, XM, n)
    p6, p7, p8, p9, p10 = (0.0, y6), (x7, y7), (x7, y8), (XM, FM), (0.0, FM)
    i_right = np.vstack([np.linspace(p6, p7, n), np.linspace(p7, p8, n // 4), np.column_stack([x89, F_cubic(x89)]), np.linspace(p9, p10, n // 2)])
    outer = np.vstack([o_right, -o_right])
    inner = np.vstack([i_right, -i_right])
    S = rel_sys(mu)
    v_o, _ = _inward(S, np.vstack([outer, outer[:1]]))     # 順時針走，右手邊是裡面：外邊界要 n·f ≥ 0（流進環形區域）
    v_i, _ = _inward(S, np.vstack([inner, inner[:1]]))     # 內邊界要 n·f ≤ 0（流出中間的洞）
    pts = {1: p1, 2: p2, 3: p3, 4: p4, 5: p5, 6: p6, 7: p7, 8: p8, 9: p9, 10: p10}
    return dict(outer=outer, inner=inner, pts=pts, v_o=v_o, v_i=v_i, y1=y1, x2=x2, x7=x7, kappa=kappa, mu=mu, h=h, d1=d1)


def _in_poly(P, poly):
    """射線法：P (m,2)、poly (n,2) 閉折線 -> bool 陣列。"""
    x, y = P[:, 0][:, None], P[:, 1][:, None]
    a, b = poly, np.roll(poly, -1, axis=0)
    c = ((a[:, 1] > y) != (b[:, 1] > y))
    with np.errstate(divide="ignore", invalid="ignore"):
        xc = a[:, 0] + (y - a[:, 1]) * (b[:, 0] - a[:, 0]) / (b[:, 1] - a[:, 1])
    return np.sum(c & (x < xc), axis=1) % 2 == 1


# ---------------------------------------------------------------- 表 11.1 與 p. 290 的公式
_T1 = {
    1: [0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6],
    2: [1, 1, 2, 3, 3, 4, 5, 5, 6, 7, 7, 8, 9],
    3: [1, 2, 2, 4, 4, 6, 6, 6, 8, 8, 8, 10, 10],
    4: [2, 3, 4, 4, 6, 7, 8, 9, 9],
    5: [2, 3, 4, 6, 6],
    6: [3, 4, 6, 7],
    7: [3, 5, 6, 8],
    8: [4, 5, 6, 9],
    9: [4, 6, 8, 9],
    10: [5, 7, 8],
    11: [5, 7, 8],
    12: [6, 8, 10],
    13: [6, 9, 10],
}
TABLE = {(m, n + 1): v for m, row in _T1.items() for n, v in enumerate(row)}
TABLE.update({(1, 48): 24, (1, 49): 24, (2, 48): 32, (2, 49): 33, (3, 48): 36, (3, 49): 38, (3, 50): 38,
              (48, 1): 24, (48, 2): 32, (48, 3): 36, (49, 1): 24, (49, 2): 33, (49, 3): 38, (50, 3): 38})


def Hhat_formula(m, n):
    if n == 1:
        return m // 2
    if m == 1:
        return n // 2
    if m == 2:
        return (2 * n + 1) // 3
    if n == 2:
        return (2 * m + 1) // 3
    if m == 3 and 1 < n <= 50:
        return 2 * ((3 * n + 6) // 8)
    if n == 3 and 1 < m <= 50:
        return 2 * ((3 * m + 6) // 8)
    return None


def hat_cells(mmax=9, nmax=9):
    return {(m, n): v for (m, n), v in TABLE.items() if m <= mmax and n <= nmax}


def u_of(m):
    return m + 1


# ---------------------------------------------------------------- 式 (11.10)
def mel_lien(r, a):
    """ẋ = y − εF(x)，ẏ = −x，x = r cos t：∮xF dt / (π r²) = Σ_{k 奇} a_k c_k r^{k−1}，c_k = 2·(k!!/(k+1)!!)。"""
    s = 0.0
    for k, v in a.items():
        if k % 2 == 1:
            s = s + v * 2 * D10._dfact(k) / D10._dfact(k + 1) * r ** (k - 1)
    return s


def mel_roots(a):
    ks = sorted(k for k in a if k % 2 == 1)
    top = max(ks)
    co = [0.0] * ((top + 1) // 2)
    for k in ks:
        co[(k - 1) // 2] = a[k] * 2 * D10._dfact(k) / D10._dfact(k + 1)
    rs = np.roots(co[::-1])
    return sorted(math.sqrt(t.real) for t in rs if abs(t.imag) < 1e-9 and t.real > 0)


def ex10_cycles(a1, a3, a5, eps=1.0, cmax=4.0):
    S = lien5(a1, a3, a5, eps)
    cs = np.geomspace(0.05, cmax, 120)
    out = []
    for c, kind in D10.zeros(S, cs, RAY_Y, 0.002, 200.0, 200.0):
        C = D10.cycle(S, c, RAY_Y, 0.001, 720)
        out.append(dict(pts=C["pts"], kind=kind, c=c, T=C["T"], box=C["box"]))
    return out


def ex10_gap(a3, eps=1.0):
    S = lien5(1.0, a3, 1.0, eps)
    cs = np.linspace(0.6, 1.8, 121)
    v = D10.disp(S, cs, RAY_Y, 0.002 if eps >= 0.2 else 0.004, 200.0 / max(eps, 0.2), 200.0)
    return float(np.nanmax(v))


def ex10_thresh(eps=1.0):
    return _memo(("d11_th", eps), lambda: brentq(lambda a: ex10_gap(a, eps), -2.3, -2.05, xtol=1e-5))


# ---------------------------------------------------------------- 書上列的歷史結果（沒有程式驗證）
BOUNDS = [
    dict(tex=r"H_2\geq4", who="Shi Songling", year=1980, note="二次系統 3＋1 的配置（書 p. 273、圖 11.1）"),
    dict(tex=r"H_3\geq13", who="Chengzhi Li 等", year=2009, note="書 p. 274"),
    dict(tex="11", who="Li Jibin、Li Chunfu", year=1985, note="三次系統，由同宿、異宿軌道分岔（書 p. 274、圖 11.2）"),
    dict(tex="12", who="Yu Pei、Han Maoan", year=None, note="兩窩各六個小環（書 p. 274）"),
    dict(tex="3", who="Bautin", year=None, note="二次系統從一點至多三個小環（書 p. 273；本模組重算了三個焦點量）"),
    dict(tex="5", who="Sibirskii", year=None, note="齊次三次系統從一點至多五個（書 p. 273）"),
    dict(tex=r"n^2\log n", who="Christopher、Lloyd", year=1995, note="H_n 增長至少這麼快（書 p. 275）"),
]


def config_fig(kind):
    t = np.linspace(0, TAU, 121)

    def cir(cx, cy, a, b=None):
        b = a if b is None else b
        return np.column_stack([cx + a * np.cos(t), cy + b * np.sin(t)])
    if kind == "fig1":
        return [cir(0.0, 0.5, 0.27)] + [cir(0.0, -0.55, r) for r in (0.06, 0.12, 0.18)]
    if kind == "fig2":
        out = [cir(0.0, 0.0, 0.66, 0.84)]
        for cy in (0.42, -0.42):
            out.append(cir(0.0, cy, 0.42, 0.22))
            for cx in (-0.2, 0.2):
                out += [cir(cx, cy, 0.075), cir(cx, cy, 0.13)]
        return out
    raise KeyError(kind)


# ---------------------------------------------------------------- card_values
def _card_compact():
    pts = [(1.0, 0.0), (1.0, 2.0), (3.0, 4.0), (30.0, 40.0), (300.0, 400.0)]
    return dict(samples=[(p, tuple(float(v) for v in sphere(*p)), float(np.hypot(*disk(*p)))) for p in pts])


def _card_ex1():
    A, B = EX1A(), EX1B()
    th = inf_roots(A)
    return dict(th=th, th0=math.atan(2.0), th1=math.atan(-0.5) % TAU, eig=(3.0, -2.0), ev=((1, 2), (2, -1)), g_b=-1.0,
                pts_a=inf_points(A), eig_b=(1 + 1j, 1 - 1j), kinds=("stable node", "unstable node"), A=(2.0, 0.0), B=(-0.5, 0.0), jacA=(-5.0, -3.0), jacB=(5.0, 2.0))


def _card_charts():
    S = EX2()
    y0 = brentq(lambda y: y ** 3 + y ** 2 + 2 * y - 1, 0.0, 1.0)
    J = _jac2(lambda y, z: chart_X(S, y, z), y0, 0.0)
    return dict(y0=y0, J=J, eig=np.sort(np.linalg.eigvals(J).real), th=inf_roots(S))


def _card_exers():
    out = {}
    for k in (1, 2, 3, 4, 5):
        S = EXER[k]()
        ip = inf_points(S)
        out[k] = dict(n=degree(S), roots=inf_roots(S), pts=[(p["theta"], p["chart"], p["p"], p["kind"]) for p in ip], J0=S.jac((0, 0)) if k != 3 else None)
    return out


def _card_ex2():
    S = EX2()
    C = ex2_cycles()
    return dict(O=(0.0, 0.0), A=(0.0, 1.0), JO=S.jac((0, 0)), JA=S.jac((0, 1)), th=inf_roots(S), y0=_card_charts()["y0"], cA=C["A"]["c"], cO=C["O"]["c"],
                TA=C["A"]["T"], TO=C["O"]["T"], IA=C["A"]["I"], IO=C["O"]["I"], boxA=C["A"]["box"], boxO=C["O"]["box"], L1_max=-3.0 / 16.0)


def _card_quad3():
    q = quad3()
    grid = np.linspace(0.02, 0.36, 171)
    return dict(q, bautin=_memo("d11_bautin", bautin_etas), grid=grid, d=quad3_d(grid), cycles=quad3_cycles())


def _card_thm3():
    S = rel_sys(1.0)
    q = rel_cycle(1.0)
    d = div_loop(S, q["c"])
    return dict(I=d["I"], mult=math.exp(d["I"]), T=d["T"], hp=hprime(S, q["c"]))


THM4_A = (-1.0, 0.5, 1.0)


def _card_thm4():
    a1, a2, a3 = THM4_A
    C = thm4_cycle(*THM4_A)
    S = thm4_sys(*THM4_A)
    t = thm4_tangent(*THM4_A)
    c0 = C["c"]
    A = {name: [arcs4(S, c, x, a1, a3) for c in (c0 - 0.3, c0)] for name, x in (("book", x_book(a1, a3)), ("fix", x_fix(a1, a3)))}
    return dict(a=THM4_A, c=c0, T=C["T"], I=C["I"], mult=math.exp(C["I"]), hp=hprime(S, c0), box=C["box"], x_book=x_book(a1, a3), x_fix=x_fix(a1, a3), tan=t,
                bad_x=0.8, bad_val=-(a1 + 3 * a3 * 0.64), arcs=A)


def _card_relax():
    mus = (1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0)
    J = jordan(1600)
    rows = []
    for m in mus:
        q = rel_cycle(m, 1200)
        rows.append(dict(mu=m, T=q["T"], amp=q["amp"], ymax=q["ymax"], ratio=q["T"] / T_lead(m), dist=haus(q["pts"], J)))
    small = [rel_cycle(m)["amp"] for m in (0.1, 0.5, 2.0, 3.3, 5.0)]
    return dict(rows=rows, XM=XM, XJ=XJ, FM=FM, lead=3.0 - 2.0 * math.log(2.0), small=small, small_mu=(0.1, 0.5, 2.0, 3.3, 5.0))


def _card_annulus():
    A = annulus()
    q = rel_cycle(20.0, 1200)
    return dict(pts=A["pts"], min_o=float(np.min(A["v_o"])), max_i=float(np.max(A["v_i"])), inside=bool(np.all(_in_poly(q["pts"], A["outer"]) & ~_in_poly(q["pts"], A["inner"]))), h=A["h"], d1=A["d1"], mu=A["mu"])


EX10_A = (1.0, -2.5, 1.0)
EX10_B = (1.0, -2.05, 1.0)


def _card_ex10():
    C = ex10_cycles(*EX10_A)
    return dict(a=EX10_A, c=[q["c"] for q in C], kinds=[q["kind"] for q in C], none=EX10_B, roots_F=_F_roots(EX10_B), n_none=len(ex10_cycles(*EX10_B)),
                th_mel=-math.sqrt(40.0 / 9.0), th1=ex10_thresh(1.0), th02=ex10_thresh(0.2), mel=mel_roots({1: EX10_A[0], 3: EX10_A[1], 5: EX10_A[2]}))


def _F_roots(a):
    r = np.roots([a[2], 0.0, a[1], 0.0, a[0], 0.0])
    return sorted(float(t.real) for t in r if abs(t.imag) < 1e-9)


def _card_hat():
    return dict(cells=hat_cells(), pairs=[(1, 1), (1, 2), (2, 1), (2, 2), (2, 3), (3, 2), (3, 3)], Hhat47=TABLE[(4, 7)])


def _card_lienard():
    S = lien_counter_sys()
    cs = np.linspace(0.05, 4.0, 80)
    v = D10.disp(S, cs)
    return dict(dmax=float(np.nanmax(v)), n_zero=len(D10.zeros(S, cs)))


def _card_bounds():
    return dict(rows=BOUNDS)


_PARTS = dict(compact=_card_compact, ex1=_card_ex1, charts=_card_charts, exers=_card_exers, ex2=_card_ex2, quad3=_card_quad3, thm3=_card_thm3, thm4=_card_thm4,
              relax=_card_relax, annulus=_card_annulus, hat=_card_hat, ex10=_card_ex10, lienard=_card_lienard, bounds=_card_bounds)
_CARD = {}


def card_values(*parts):
    names = parts or tuple(_PARTS)
    for p in names:
        if p not in _CARD:
            _CARD[p] = _PARTS[p]()
    return {p: _CARD[p] for p in names}




# ---------------------------------------------------------------- 自我測試
def _near(a, b, tol):
    assert abs(a - b) <= tol, (a, b, tol)


def _orbit_dist(A, B):
    """每個 A 的點到折線 B 頂點的最小距離的最大值。"""
    A, B = np.asarray(A, float), np.asarray(B, float)
    D = np.hypot(A[:, None, 0] - B[None, :, 0], A[:, None, 1] - B[None, :, 1])
    return float(D.min(axis=1).max())


def _check_compact():
    import sympy as sp
    # 球面
    X, Y, Z = sphere(3.0, 4.0)
    _near(X * X + Y * Y + Z * Z, 1.0, 1e-14)
    _near(Z, 1 / math.sqrt(26.0), 1e-14)
    _near(float(np.hypot(*disk(3e6, 4e6))), 1.0, 1e-12)
    u, v = disk(1.3, -0.4)
    x, y = undisk(u, v)
    _near(float(x), 1.3, 1e-12)
    _near(float(y), -0.4, 1e-12)
    # 式 (11.2)：下標（書上錯誤 1）
    r, t = sp.symbols("r t", positive=True)
    a = sp.symbols("a0:6")
    b = sp.symbols("b0:6")
    x, y = r * sp.cos(t), r * sp.sin(t)
    P = a[0] + a[1] * x + a[2] * y + a[3] * x ** 2 + a[4] * x * y + a[5] * y ** 2
    Q = b[0] + b[1] * x + b[2] * y + b[3] * x ** 2 + b[4] * x * y + b[5] * y ** 2
    rdot = sp.expand((x * P + y * Q) / r)
    thdot = sp.expand((x * Q - y * P) / r ** 2)
    assert sp.degree(rdot, r) == 2 and sp.degree(sp.expand(thdot * r), r) == 2
    c1 = rdot.coeff(r, 1)               # r^{n−1} 的係數：cos、sin 的二次式，所以是 f_2 = f_n，不是 f_1 = f_{n−1}
    c, s = sp.symbols("c s")
    deg = sp.Poly(sp.expand(c1.subs({sp.cos(t): c, sp.sin(t): s})), c, s).total_degree()
    assert deg == 2
    # ρ = 1/r：不重設時間，ρ̇ 的領頭項是 ρ⁰（n = 2），重設 dτ = r^{n−1} dt 才是 −ρ f_{n+1}
    rho = sp.symbols("rho", positive=True)
    rhodot = sp.expand((-rho ** 2 * rdot).subs(r, 1 / rho))
    f3 = rdot.coeff(r, 2)
    assert sp.simplify(rhodot.coeff(rho, 0) + f3) == 0
    rho_tau = sp.expand(rhodot * rho)     # n = 2：dτ = r dt，dρ/dτ = ρ̇/r = ρ ρ̇
    assert sp.simplify(rho_tau.coeff(rho, 1) + f3) == 0 and rho_tau.coeff(rho, 0) == 0
    # 定理 11.1：赤道上 θ' = g
    for S in (EX1A(), EX2(), EXER[3]()):
        for th in (0.3, 2.0, 4.0):
            cc, ss = math.cos(th), math.sin(th)
            P_, Q_ = PQ_hat(S, cc, ss, 0.0)
            sv = cc * P_ + ss * Q_
            du, dv = P_ - cc * sv, Q_ - ss * sv
            _near(-ss * du + cc * dv, float(g_theta(S, th)), 1e-12)
            _near(cc * du + ss * dv, 0.0, 1e-12)
        # 離原點很遠時 θ̇ 的符號 = g 的符號（順、逆時針）
        n = degree(S)
        for th in (0.1, 1.0, 2.5, 3.6, 5.0):
            R = 1e7
            f = S.f(np.array([R * math.cos(th), R * math.sin(th)]))
            td = (math.cos(th) * f[1] - math.sin(th) * f[0]) / R
            _near(td / R ** (n - 1) if n > 1 else td, float(g_theta(S, th)), 1e-4)
    # 書上錯誤 2：至多 n+1 對
    assert len(inf_roots(EX1A())) == 4 and inf_roots(EX1B()) == [] and len(inf_roots(EX2())) == 2 and len(inf_roots(EXER[3]())) == 6
    assert inf_roots(Sys({(1, 0): 1.0}, {(0, 1): 1.0})) is None         # ẋ = x、ẏ = y：g ≡ 0，整條赤道都是平衡點
    for S, n in ((EX1A(), 1), (EX2(), 2), (EXER[3](), 2)):
        A = _g_coeffs(S)
        assert len(A) == n + 2
        for th in (0.2, 1.1):
            sgn = (-1) ** (n + 1)
            _near(float(g_theta(S, th + math.pi)), sgn * float(g_theta(S, th)), 1e-12)   # n 奇：g 一樣；n 偶：反號（對蹠點方向相反）
    # 球面軌跡 vs 平面軌跡（第二法）：同一條曲線
    S = EX2()
    Z3 = sphere_traj(S, (0.3, 0.4), 6.0, h=0.002, nmax=2000)
    Pl = D10.traj(S, (0.3, 0.4), 1.0, h=0.0002, nmax=5000)
    D = np.column_stack(disk(Pl[:, 0], Pl[:, 1]))
    assert _orbit_dist(Z3[:400, :2], D) < 2e-3
    # 例 11.1(a)：線性流的精確解
    from scipy.linalg import expm
    A = np.array([[-1.0, 2.0], [2.0, 2.0]])
    Z3 = sphere_traj(EX1A(), (0.4, -0.1), 2.0, h=0.001, nmax=400)
    Ex = np.array([expm(A * t) @ np.array([0.4, -0.1]) for t in np.linspace(0, 2.2, 3000)])
    assert _orbit_dist(Z3[:, :2], np.column_stack(disk(Ex[:, 0], Ex[:, 1]))) < 1e-3


def _check_charts():
    import sympy as sp
    rng = np.random.default_rng(3)
    # 定理 11.2 的 − 號：X > 0、Y > 0 半球的真實方向（dτ = z^{1−n} dt）；隨機多項式
    for n in (1, 2, 3):
        tx = {(i, j): float(rng.normal()) for i in range(n + 1) for j in range(n + 1 - i)}
        ty = {(i, j): float(rng.normal()) for i in range(n + 1) for j in range(n + 1 - i)}
        S = Sys(tx, ty)
        y, z = 0.37, 0.21
        x_, y_ = 1 / z, y / z
        f = S.f(np.array([x_, y_]))
        yd = (f[1] * x_ - y_ * f[0]) / x_ ** 2
        zd = -f[0] / x_ ** 2
        a, b = chart_X(S, y, z)
        _near(a, yd * z ** (n - 1), 1e-9)
        _near(b, zd * z ** (n - 1), 1e-9)
        C = chart_sys(S, "X")
        c = C.f(np.array([y, z]))
        _near(c[0], a, 1e-9)
        _near(c[1], b, 1e-9)
        x_, y_ = y / z, 1 / z
        f = S.f(np.array([x_, y_]))
        xd = (f[0] * y_ - x_ * f[1]) / y_ ** 2
        zd = -f[1] / y_ ** 2
        a, b = chart_Y(S, y, z)
        _near(a, xd * z ** (n - 1), 1e-9)
        _near(b, zd * z ** (n - 1), 1e-9)
        C = chart_sys(S, "Y")
        c = C.f(np.array([y, z]))
        _near(c[0], a, 1e-9)
        _near(c[1], b, 1e-9)
    # 例 11.1(a)：書上錯誤 3（p. 277 的代入式）
    y, z = sp.symbols("y z")
    good = sp.expand(y * z * (-1 / z + 2 * y / z) - z * (2 / z + 2 * y / z))
    assert sp.expand(good - (-3 * y + 2 * y ** 2 - 2)) == 0
    bad1 = sp.expand(y * z * (-sp.Rational(1, 2) + 2 * y / z) - z * (2 / z - 2 * y / z))
    assert sp.expand(bad1 - (-3 * y + 2 * y ** 2 - 2)) != 0
    assert sp.expand(z ** 2 * (-1 / z + 2 * y / z) - (-z + 2 * y * z)) == 0
    # A、B 的性質
    S = EX1A()
    ip = inf_points(S)
    assert [p["kind"] for p in ip] == ["stable node", "unstable node"]
    _near(ip[0]["p"][0], 2.0, 1e-9)
    _near(ip[1]["p"][0], -0.5, 1e-9)
    _near(float(np.max(ip[0]["eig"].real)), -3.0, 1e-6)
    _near(float(np.min(ip[0]["eig"].real)), -5.0, 1e-6)
    _near(float(np.min(ip[1]["eig"].real)), 2.0, 1e-6)
    _near(float(np.max(ip[1]["eig"].real)), 5.0, 1e-6)
    # 第二法：沿赤道 g'、離開赤道 −f 的符號 = 兩個特徵值的符號
    for S in (EX1A(), EX2(), EXER[1](), EXER[2](), EXER[3]()):
        for p in inf_points(S):
            e = sorted(float(v.real) for v in p["eig"])
            s = sorted((p["along"], p["trans"]))
            assert np.sign(e[0]) == np.sign(s[0]) and np.sign(e[1]) == np.sign(s[1])
    # 例 11.1(b)
    d = DC.classify(np.array([[1.0, 1.0], [-1.0, 1.0]]))
    assert d["kind"] == "unstable focus"
    _near(float(g_theta(EX1B(), 1.0)), -1.0, 1e-12)
    # 例 11.2：式子
    y, z = sp.symbols("y z")
    Pt = sp.expand(z ** 2 * (-(1 / z) / 2 - y / z - (1 / z) ** 2 + (1 / z) * (y / z) + (y / z) ** 2))
    Qt = sp.expand(z ** 2 * (1 / z) * (1 + 1 / z - 3 * y / z))
    assert sp.expand(y * Pt - Qt - (-y * z / 2 - y ** 2 * z + 2 * y + y ** 2 + y ** 3 - z - 1)) == 0
    assert sp.expand(z * Pt - (-z ** 2 / 2 - y * z ** 2 - z + y * z + y ** 2 * z)) == 0
    V = card_values("charts")["charts"]
    _near(V["y0"], 0.39265, 5e-6)
    _near(V["th"][0], 0.37415, 5e-6)
    _near(V["th"][1], 3.51574, 5e-6)
    assert V["eig"][0] < 0 < V["eig"][1]
    # 書上錯誤 4（圖 11.10 的箭頭反了）：右鞍點沿赤道吸引、左鞍點排斥
    S = EX2()
    t1, t2 = V["th"]
    assert g_theta(S, t1 - 0.2) > 0 > g_theta(S, t1 + 0.2)          # θ1 兩側都朝 θ1
    assert g_theta(S, t2 - 0.2) < 0 < g_theta(S, t2 + 0.2)          # θ2 兩側都離開 θ2
    f = S.f(np.array([1e4, 0.0]))
    assert f[1] > 0                                                 # 東邊很遠的點往上走（逆時針）
    p = inf_points(S)[0]
    assert p["along"] < 0 < p["trans"]


def _check_exers():
    V = card_values("exers")["exers"]
    # 習題 1
    d = DC.classify(EXER[1]().jac((0, 0)))
    assert d["kind"] == "stable node" and sorted(np.round(d["eig"].real, 6)) == [-4.0, -1.0]
    assert [q[3] for q in V[1]["pts"]] == ["unstable node", "saddle"]
    _near(V[1]["pts"][0][2][0], -4.0, 1e-9)
    _near(V[1]["pts"][1][2][0], -1.0, 1e-9)
    _near(float(chart_X(EXER[1](), 2.0, 1.0)[0]), -(4 + 10 + 4), 1e-12)   # ẏ = −y² − 5y − 4
    _near(float(chart_X(EXER[1](), 2.0, 3.0)[1]), -6.0, 1e-12)            # ż = −yz
    # 習題 2
    d = DC.classify(EXER[2]().jac((0, 0)))
    assert d["kind"] == "saddle" and sorted(np.round(d["eig"].real, 6)) == [-1.0, 1.0]
    assert [q[3] for q in V[2]["pts"]] == ["unstable node", "stable node"]
    _near(float(chart_X(EXER[2](), 2.0, 1.0)[0]), -16 + 12 - 2, 1e-12)
    _near(float(chart_X(EXER[2](), 2.0, 1.0)[1]), 3 - 8, 1e-12)
    # 習題 3
    roots = V[3]["roots"]
    for a, b in zip(roots, (0.0, 1.10715, 2.03444, math.pi, 4.24874, 5.17604)):           # 解答印 5.1764，應為 5.1760
        _near(a, b, 1e-4)
    assert [q[3] for q in V[3]["pts"]] == ["saddle", "stable node", "stable node"]
    y, z = 0.7, 0.3
    a, b = chart_X(EXER[3](), y, z)
    _near(a, 4 * y - 5 * z * z - y ** 3 + y * z * z, 1e-12)
    _near(b, -z - z * y * y + z ** 3, 1e-12)
    assert DC.equilibria(EXER[3]().f, ((-4, 4), (-4, 4))) == [] or len(DC.equilibria(EXER[3]().f, ((-4, 4), (-4, 4)))) == 0
    # 習題 4、5：書上錯誤 7（印的是 ẏ = −y）
    d = DC.classify(EXER_PRINTED[4]().jac((0, 0)))
    assert d["kind"] == "stable degenerate node"                      # 印的系統：不是解答說的穩定焦點
    assert len(DC.equilibria(EXER_PRINTED[5]().f, ((-3, 3), (-3, 3)))) == 3    # 印的系統：三個平衡點，解答說唯一
    assert DC.classify(EXER_PRINTED[5]().jac((0, 0)))["kind"] == "saddle"
    assert DC.classify(EXER[4]().jac((0, 0)))["kind"] == "stable focus"
    assert DC.classify(EXER[5]().jac((0, 0)))["kind"] == "unstable focus"      # 解答 5 寫 unstable node
    assert len(DC.equilibria(EXER[5]().f, ((-3, 3), (-3, 3)))) == 1
    for k in (4, 5):
        S = EXER[k]()
        assert V[k]["roots"] == [0.0, math.pi / 2, math.pi, 3 * math.pi / 2]
        assert "unstable" in V[k]["pts"][0][3] and V[k]["pts"][1][3] == "nonhyperbolic"
        # θ = π/2：沿赤道吸引（g 由正到負），線性部分為零；col 的判定見下
        assert g_theta(S, math.pi / 2 - 0.1) > 0 > g_theta(S, math.pi / 2 + 0.1)
        sgn = -1.0 if k == 4 else 1.0                                 # F(x) = x³ ± x
        x0 = 1.5
        y0 = x0 ** 3 - sgn * x0
        ends = []
        for dy in (-6.0, 6.0):                                        # 分界線兩側反向積分：一邊回到 θ = π 的節點、一邊回到 θ = 0 的節點，所以中間有一條來自 θ = π/2 的分界線
            Y = sphere_traj(S, (x0, y0 + dy), -80.0, h=0.002, nmax=800)
            ends.append(abs(math.atan2(Y[-1, 1], Y[-1, 0])))
        assert sorted(np.round(ends, 2)) == [0.0, 3.14], ends
    # 習題 5 就是 μ = 1 的式 (11.7)：有環
    _near(rel_cycle(1.0)["T"], D10.ret(EXER[5](), rel_cycle(1.0)["c"])[1], 1e-5)


def _check_ex2():
    import sympy as sp
    S = EX2()
    V = card_values("ex2")["ex2"]
    # 平衡點：L1 上解不出來（判別式 25 − 40 < 0）
    y = sp.symbols("y")
    e = sp.expand((-(3 * y - 1) / 2 - y - (3 * y - 1) ** 2 + (3 * y - 1) * y + y ** 2) * -2)
    assert sp.expand(e - (10 * y ** 2 - 5 * y + 1)) == 0 and sp.discriminant(e, y) == -15
    eqs = DC.equilibria(S.f, ((-6, 6), (-6, 6)))
    assert len(eqs) == 2
    assert DC.classify(V["JO"])["kind"] == "stable focus" and DC.classify(V["JA"])["kind"] == "unstable focus"
    np.testing.assert_allclose(V["JO"], [[-0.5, -1], [1, 0]], atol=1e-8)
    np.testing.assert_allclose(V["JA"], [[0.5, 1], [-2, 0]], atol=1e-8)
    # L1 上 ẋ ≤ −3/16，ẏ = 0
    ys = np.linspace(-5, 5, 2001)
    xs = 3 * ys - 1
    fx, fy = S.fs(xs, ys)
    assert np.max(fx) < -0.1874 and np.max(np.abs(fy)) < 1e-9
    _near(float(np.max(fx)), V["L1_max"], 1e-4)
    # g₃ 只有一對根
    assert len(V["th"]) == 2
    t = np.linspace(0, TAU, 2001)
    gg = g_theta(S, t)
    _near(float(g_theta(S, 0.0)), 1.0, 1e-12)
    assert int(np.sum(gg[:-1] * gg[1:] < 0)) == 2
    # 兩個環：第二法 solve_ivp
    C = ex2_cycles()
    assert C["nzeros_O"] == 2                                         # 正 y 軸上第二個零點是 A 環的下緣（y = 0.4859，向左穿過）
    _near(D10.zeros(S, np.linspace(0.3, 0.6, 7), RAY_O, 0.001, 200.0, 50.0)[0][0], V["boxA"][2], 1e-5)
    assert len(D10.zeros(S, np.linspace(0.05, 4.0, 40), RAY_A, 0.001, 200.0, 50.0)) == 1      # 繞 A 只有一個

    def f(t_, z):
        return [-z[0] / 2 - z[1] - z[0] ** 2 + z[0] * z[1] + z[1] ** 2, z[0] * (1 + z[0] - 3 * z[1])]
    for name, ray in (("A", RAY_A), ("O", RAY_O)):
        q = C[name]
        z0 = ray.point(q["c"])
        ev = lambda t_, z: z[0]                                       # noqa: E731
        ev.direction = 1 if name == "A" else -1
        ev.terminal = False
        s = solve_ivp(f, (0, 1.5 * q["T"]), z0, method="DOP853", rtol=1e-10, atol=1e-12, events=ev)
        tt = s.t_events[0]
        zz = s.y_events[0]
        tt, zz = tt[tt > 0.1 * q["T"]], zz[tt > 0.1 * q["T"]]
        _near(tt[0], q["T"], 2e-5)
        _near(zz[0, 1] - ray.p[1], q["c"], 2e-5)
        _near(math.exp(q["I"]), hprime(S, q["c"], ray, 1e-8), abs(math.exp(q["I"])) * 2e-3)
    assert C["A"]["I"] < 0 < C["O"]["I"]
    assert np.all(1 + C["A"]["pts"][:, 0] - 3 * C["A"]["pts"][:, 1] < 0)   # 環都在 L1 的同一側
    assert np.all(1 + C["O"]["pts"][:, 0] - 3 * C["O"]["pts"][:, 1] > 0)
    _near(V["boxA"][1], 1.278, 1e-3)
    _near(V["boxA"][3], 2.785, 1e-3)
    _near(V["boxO"][0], -1.130, 1e-3)
    _near(V["boxO"][2], -1.326, 1e-3)
    # 右鞍點流出的軌道落到 A 環、流進左鞍點的軌道反向落到 O 環（圓盤上）
    R = ex2_arcs()
    A_d = np.column_stack(disk(C["A"]["pts"][:, 0], C["A"]["pts"][:, 1]))
    O_d = np.column_stack(disk(C["O"]["pts"][:, 0], C["O"]["pts"][:, 1]))
    assert _orbit_dist(R["saddle_out"][-5:], A_d) < 0.01
    assert _orbit_dist(R["saddle_in"][-5:], O_d) < 0.01


def _check_quad3():
    import sympy as sp
    q = card_values("quad3")["quad3"]
    S = quad3_sys()
    assert all(abs(D10.ret(S, c, RAY_X_CCW, 0.001, 60.0)[0] - c) < 1e-12 for c in q["cs"])
    zs = D10.zeros(S, np.linspace(0.02, 0.36, 171), RAY_X_CCW, 0.001, 60.0)
    assert [round(z[0], 8) for z in zs] == [0.1, 0.2, 0.3] and [z[1] for z in zs] == list(q["kinds"])
    # 第二法：DOP853

    def f(t_, z):
        return S.f(z)

    def h2(c):
        ev = lambda t_, z: z[1]                                       # noqa: E731
        ev.direction = 1
        s = solve_ivp(f, (0, 8.0), (c, 0.0), method="DOP853", rtol=1e-12, atol=1e-13, events=ev)
        k = s.t_events[0] > 1.0
        return s.y_events[0][k][0, 0]
    for c, sgn in ((0.05, 1), (0.15, -1), (0.25, 1), (0.34, -1)):
        assert np.sign(h2(c) - c) == sgn
    for c in q["cs"]:
        _near(h2(c), c, 2e-9)
    _near(q["l1"], 4.7677e-5, 1e-8)
    _near(q["l4"], -5.95031, 1e-4)
    _near(q["l5"], 0.045524, 1e-5)
    assert np.hypot(*q["eq2"]) > 1.5                                  # 第二個平衡點在環外
    # 焦點量（式與 Bautin 的因式）
    l2, l3, l4, l5, l6 = sp.symbols("l2 l3 l4 l5 l6")
    B = q["bautin"]
    assert sp.simplify(sp.sympify(B["v3"]) + l5 * (l3 - l6) / 8) == 0
    assert sp.simplify(sp.sympify(B["v5"]) - l2 * l4 * (l3 - l6) * (l4 + 5 * l3 - 5 * l6) / 48) == 0
    assert sp.simplify(sp.sympify(B["v7"]) - sp.Rational(25, 64) * l2 * (l3 - l6) ** 3 * (l3 * l6 - 2 * l6 ** 2 - l2 ** 2)) == 0
    assert B["vanish"] == ("0", "0")


def _check_thm34():
    import sympy as sp
    x, y, a1, a2, a3 = sp.symbols("x y a1 a2 a3")
    V = sp.exp(-2 * a2 * y) * (y - a2 * x ** 2 + 1 / (2 * a2))
    dV = sp.diff(V, x) * (y - (a1 * x + a2 * x ** 2 + a3 * x ** 3)) + sp.diff(V, y) * (-x)
    assert sp.simplify(dV - 2 * a2 * sp.exp(-2 * a2 * y) * x ** 2 * (a1 + a3 * x ** 2)) == 0
    # 定理 11.3：∮div = ln h'(c)（兩個系統）
    W = card_values("thm3", "thm4")
    V3, V4 = W["thm3"], W["thm4"]
    _near(V3["mult"], V3["hp"], 1e-7)
    _near(V4["mult"], V4["hp"], 1e-7)
    _near(V3["T"], 6.6632868, 1e-5)
    A = V4["a"]
    S = thm4_sys(*A)
    assert abs(div_loop(S, V4["c"])["I_x"]) < 1e-6                      # ∮x dt = 0
    # Stage I：與 x = ±1 相切的等高線，環在外面
    t = V4["tan"]
    _near(t["C"], math.exp(-0.5), 1e-12)
    ss = np.linspace(0.0, 3.0, 3001)                                    # V = C 的最大寬度
    xw2 = (ss + 1 / (2 * A[1]) - t["C"] * np.exp(2 * A[1] * ss)) / A[1]
    _near(float(np.max(xw2)), 1.0, 1e-6)
    P = thm4_cycle(*A)["pts"]
    assert np.max(lyap_V(P[:, 0], P[:, 1], A[1])) < t["C"]              # V 在原點最大，環在等高線外（V 較小）
    assert P[:, 0].max() > 1 and P[:, 0].min() < -1
    # 書上錯誤 5：−(a1 + 3a3 x²) 在 0.577 < |x| < 1 是負的
    _near(V4["bad_val"], -0.92, 1e-12)
    B, Fx = V4["arcs"]["book"], V4["arcs"]["fix"]
    assert B[1]["top"] > B[0]["top"] and B[1]["bottom"] > B[0]["bottom"]        # 外圈反而比較大：書上的不等式不成立
    for k in ("top", "right", "bottom", "left", "total"):
        assert Fx[1][k] < Fx[0][k]                                      # 更正的直線：四段都是外圈小
    _near(Fx[1]["total"], V4["I"], 1e-3)                                # 閉軌上 ∫−G dt = ∮div
    # G/x 遞增
    xs = np.linspace(0.3, 3, 200)
    assert np.all(np.diff(A[0] / xs + 3 * A[2] * xs) > 0)
    # 書上錯誤 6（p. 285 Q1Q2 的正負號）：右段 ∫−G dt = +∫G/x dy（y 由進入到離開）
    X, T, _ = _loop(S, V4["c"], RAY_Y, h=0.0005, n=20000)
    k = X[:, 0] > V4["x_fix"]
    idx = np.where(k)[0]
    seg = X[idx[0]:idx[-1] + 1]
    dt = T / (len(X) - 1)
    G = A[0] + 3 * A[2] * seg[:, 0] ** 2
    lhs = float(np.sum(0.5 * (-G[:-1] - G[1:])) * dt)
    gx = G / seg[:, 0]
    rhs = float(np.sum(0.5 * (gx[:-1] + gx[1:]) * np.diff(seg[:, 1])))
    _near(lhs, rhs, 2e-3)
    assert lhs < 0
    # 環的唯一性與習題 11.7：掃參數
    grid = np.geomspace(0.02, 12.0, 90)
    for a in ((-1, 0, 1), (-1, 0.5, 1), (-1, 2, 1), (-2, 1, 0.5), (-0.3, -1, 2), (-0.1, 0.3, 3)):
        S2 = thm4_sys(*map(float, a))
        z = D10.zeros(S2, grid, RAY_Y, 0.002, 100.0, 1e4)
        assert len(z) == 1 and z[0][1] == "stable", (a, z)
    for a in ((1, 0, 1), (1, 1, 1), (0, 1, 1), (2, 1, 0), (-1, 1, -1)):      # a1a3 > 0、a1 = 0、a3 = 0：沒有環
        S2 = thm4_sys(*map(float, a))
        z = [q for q in D10.zeros(S2, grid, RAY_Y, 0.002, 100.0, 1e4)]
        assert z == [], (a, z)
    # a1 > 0 > a3：時間反向＋ y → −y 把 a 變成 −a，環不穩定；向外的軌跡在有限時間逃走（p. 284 的敘述只對 a3 > 0）
    S2 = thm4_sys(1.0, -0.5, -1.0)
    assert np.isnan(D10.ret(S2, 5.0, RAY_Y, 0.002, 100.0, 1e4)[0])
    C3 = D10.traj(S2, (0.0, -V4["c"]), -V4["T"], h=0.001)               # S2 反向走一圈回到起點
    _near(float(C3[-1, 0]), 0.0, 2e-3)
    _near(float(C3[-1, 1]), -V4["c"], 2e-3)
    # a1 = a3 = 0：對稱，中心
    S2 = D10.lienard({2: 1.0})
    assert abs(D10.ret(S2, 0.2)[0] - 0.2) < 1e-9
    # p. 284：a2 = 0 時 V 沒有定義，(x² + y²)/2 接手（極限）
    _near(float((1 - 2 * 1e-3 * lyap_V(0.3, 0.4, 1e-3)) / (2 * 1e-6)), 0.25, 1e-3)
    # (11.5) 的註：g'(0) > 0 不夠，f(0)² < 4g'(0) 才是焦點
    assert DC.classify(np.array([[0.0, 1.0], [-1.0, -3.0]]))["kind"] == "stable node"


def _check_relax():
    import warnings

    from scipy.integrate import odeint
    from scipy.integrate import quad as _quad
    # (11.7) ↔ (11.8) ↔ 原方程
    mu = 7.0
    eps = 1 / mu
    x, y = 0.6, -0.2
    F = F_cubic(x)
    S = rel_sys(mu)
    f = S.f(np.array([x, y]))
    _near(f[0], (y - F) / eps, 1e-12)
    _near(f[1], -eps * x, 1e-12)
    # 回到二階方程：ẍ = μ(ẏ − F'ẋ) = −x − μ f(x) ẋ
    xd = f[0]
    xdd = mu * (f[1] - dF_cubic(x) * xd)
    _near(xdd, -x - mu * (-1 + 3 * x * x) * xd, 1e-10)
    # 斜率（p. 289）
    _near(f[1] / f[0], -eps ** 2 * x / (y - F), 1e-12)
    V = card_values("relax")["relax"]
    rows = {r["mu"]: r for r in V["rows"]}
    # 第二法：Radau
    for m in (1.0, 20.0):
        S = rel_sys(m)
        q = rel_cycle(m)
        ev = lambda t_, z: z[0]                                         # noqa: E731
        ev.direction = 1
        s = solve_ivp(lambda t_, z: S.f(z), (0, 1.2 * q["T"]), (0.0, q["c"]), method="Radau", rtol=1e-9, atol=1e-10, events=ev)
        t = s.t_events[0]
        _near(t[t > 1.0][0], q["T"], 3e-3)
    _near(rows[1.0]["T"], 6.66329, 1e-4)
    # 週期的領頭項：手算的積分
    I, _ = _quad(lambda u: (3 * u * u - 1) / u, XM, XJ)
    _near(2 * I, V["lead"], 1e-10)
    _near(V["lead"], 3 - 2 * math.log(2), 1e-14)
    assert all(rows[a]["ratio"] > rows[b]["ratio"] for a, b in ((5.0, 10.0), (10.0, 20.0), (20.0, 50.0), (50.0, 100.0)))
    _near(rows[100.0]["ratio"], 1.0091, 1e-3)
    # J：折點與跳躍落點
    _near(F_cubic(XM), FM, 1e-15)
    _near(F_cubic(XJ), -FM, 1e-12)
    J = jordan(800)
    _near(float(J[:, 0].max()), XJ, 1e-12)
    _near(float(J[:, 1].max()), -FM, 1e-12)
    d = [r["dist"] for r in V["rows"]]
    assert all(a > b for a, b in zip(d[:-1], d[1:]))
    _near(rows[20.0]["dist"], 0.0216, 2e-4)
    assert d[-1] < 0.004
    # 振幅：μ → 0 是 Melnikov 的 2/√3，μ → ∞ 也是 2/√3，中間最大 1.168
    _near(mel_roots({1: -1.0, 3: 1.0})[0], XJ, 1e-12)
    _near(V["small"][0], XJ, 1e-3)
    _near(rows[100.0]["amp"], XJ, 1e-3)
    _near(max(V["small"]), 1.1682, 1e-3)
    # 環形區域：每一段都向內，環在裡面
    A = card_values("annulus")["annulus"]
    assert A["inside"]
    assert A["min_o"] > -1e-9 and A["max_i"] < 1e-9
    # μ 更大時 h、d1 可以取更小：環形區域貼近 J（定理的最後一句）
    B = annulus(100.0, 0.03, 0.03)
    q = rel_cycle(100.0, 1200)
    assert np.min(B["v_o"]) > -1e-9 and np.max(B["v_i"]) < 1e-9
    assert np.all(_in_poly(q["pts"], B["outer"]) & ~_in_poly(q["pts"], B["inner"]))
    # 書上錯誤 12：對原點對稱，不是對 y 軸
    S = rel_sys(3.0)
    p, q = np.array([0.7, 0.2]), S.f(np.array([0.7, 0.2]))
    np.testing.assert_allclose(S.f(-p), -q, atol=1e-12)
    m_ = S.f(np.array([-0.7, 0.2]))
    assert abs(m_[0] + q[0]) > 0.1                                      # (−x, y)：−ẋ 不等於原來的 ẋ
    P = rel_cycle(20.0, 1200)["pts"]
    assert haus(P, -P) < 0.01 and haus(P, P * np.array([-1.0, 1.0])) > 0.15
    # 書上錯誤 11：Program 11a 的 mu = 0

    def Lienard(z, t):
        return [m * z[1] - m * (-z[0] + z[0] ** 3), -z[0] / m]
    tm = np.arange(0, 20, 0.1)
    m = np.arange(0, 5, 0.1)[0]
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        bad = odeint(Lienard, [1, 0], tm)
    assert not np.isfinite(bad).all()
    m = 0.1
    good = odeint(Lienard, [1, 0], tm)
    assert np.isfinite(good).all()
    assert np.arange(0, 5, 0.1).max() < 5 < 20


def _check_table():
    # 公式 vs 數位化的表
    n_cells = 0
    for (m, n), v in TABLE.items():
        w = Hhat_formula(m, n)
        if w is not None:
            assert w == v, (m, n, v, w)
            n_cells += 1
    assert n_cells >= 60
    # 對稱（表上兩邊都有的格子）
    for (m, n), v in TABLE.items():
        if (n, m) in TABLE:
            assert TABLE[(n, m)] == v, (m, n)
    # Blows–Lloyd、Ĥ(1, n)
    for i in range(0, 7):
        for m in (2 * i, 2 * i + 1):
            if m >= 1 and (m, 1) in TABLE:
                assert TABLE[(m, 1)] == i
    for j in range(0, 7):
        for n in (2 * j, 2 * j + 1):
            if n >= 1 and (1, n) in TABLE:
                assert TABLE[(1, n)] == j
    # 第 10 章的 Ĥ(u, v) 用 F 的次數：u = m + 1；L(0)、L(1)、L(2) 的鏈（D10 已驗）
    assert D10.lemma1()["ok"]
    assert TABLE[(2, 2)] == 1 and TABLE[(2, 3)] == 2 and TABLE[(3, 3)] == 2       # 第 10 章的 Ĥ(3,2)=1、Ĥ(3,3)=2、Ĥ(4,3)=2
    assert u_of(2) == 3
    assert TABLE[(2, 1)] == 1                                            # = H(2,1)：定理 11.4
    # 式 (11.10)：Melnikov 的公式
    from scipy.integrate import quad as _quad
    for r in (0.7, 1.3):
        a = {1: 1.0, 2: 0.4, 3: -2.5, 4: 0.7, 5: 1.0}
        v, _ = _quad(lambda t: r * math.cos(t) * sum(c * (r * math.cos(t)) ** k for k, c in a.items()), 0, TAU)
        _near(v / (math.pi * r * r), float(mel_lien(r, a)), 1e-8)
    # 習題 11.8：次數 2m+1 或 2m+2 → 至多 m 個（Melnikov），偶次項不算數
    assert len(mel_roots({1: 1.0, 3: -2.5, 5: 1.0})) == 2
    assert len(mel_roots({1: -1.0, 3: 1.0})) == 1
    # 書上錯誤 9：解答 10 的條件
    V = card_values("ex10")["ex10"]
    assert len(V["roots_F"]) == 5 and V["n_none"] == 0                   # 五個根，沒有環
    assert len(_F_roots((1.0, -2.1, 2.0))) == 1                          # a3² > 4a1 但 a5 = 2：只有一個根，條件要有 a5
    assert len(V["c"]) == 2 and V["kinds"] == ["unstable", "stable"]
    _near(V["c"][0], 0.88264, 1e-4)
    _near(V["c"][1], 1.77932, 1e-4)
    # 第二法：solve_ivp
    S = lien5(*EX10_A)
    ev = lambda t_, z: z[0]                                              # noqa: E731
    ev.direction = 1
    for c in V["c"]:
        s = solve_ivp(lambda t_, z: S.f(z), (0, 60.0), (0.0, c), method="DOP853", rtol=1e-10, atol=1e-12, events=ev)
        t = s.t_events[0]
        y = s.y_events[0][t > 0.5]
        _near(y[0, 1], c, 2e-5)
    _near(V["th_mel"], -math.sqrt(40 / 9), 1e-12)
    _near(V["th02"], V["th_mel"], 1e-3)
    assert -2.13 < V["th1"] < V["th_mel"] + 1e-3
    assert ex10_gap(-2.05) < 0 < ex10_gap(-2.2)
    # 書上錯誤 8：Liénard 定理的條件
    x = np.linspace(1.0, 3.0, 400)
    Fc = lambda s: s * (s * s - 1) ** 2                                   # noqa: E731
    assert np.all(np.diff(Fc(x)) >= -1e-12)                              # x ≥ 1 單調增
    assert np.all(Fc(np.linspace(0.001, 0.999, 300)) > 0)                 # (0, 1) 上沒有根，而且 > 0（要的條件是 < 0）
    L = card_values("lienard")["lienard"]
    assert L["n_zero"] == 0 and L["dmax"] < 0


def check():
    t0 = time.time()
    for fn in (_check_compact, _check_charts, _check_exers, _check_ex2, _check_quad3, _check_thm34, _check_relax, _check_table):
        t1 = time.time()
        fn()
        print(f"  {fn.__name__[7:]}：{time.time() - t1:.1f} 秒")
    relax_family()
    ex1_orbits()
    assert all(isinstance(b["tex"], str) for b in BOUNDS)
    assert len(config_fig("fig1")) == 4 and len(config_fig("fig2")) == 11
    card_values()
    print(f"ds_hilbert 全部驗證通過（{time.time() - t0:.1f} 秒）")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
