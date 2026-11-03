# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_ode.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_ode.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 2 章 Differential Equations 的數學
（純 Python＋numpy／scipy，不 import manim；sympy 只在 check() 裡用）。
式子、頁碼、參數來源與書上的錯誤見 ref\md\ch02_formulas.md（相對於 C:\mypython\manim\projects\lynch_ds）。
**場景不要在 play 或 updater 裡積分**：開頭算好存成陣列，或取 card_values。全部函式都不到 0.1 秒（memristor、ex8_true 不到 0.5 秒）。

工具
    slopes(f, tlim, xlim, nt=21, nx=13) -> (T, X, S)  格點（一維陣列）與斜率 S = f(T, X)；奇點（除以 0、非有限）是 nan
    integrate(f, t, x0) -> x  固定步長 RK4，走過陣列 t（ẋ = f(t, x)，x 可為純量或向量）；integrate2(g, t, x0, v0) -> (x, v)  ẍ = g(t, x, v)
    euler(f, x0, t_end, h) -> (t, x)；rk4(f, x0, t_end, h) -> (t, x)  從 t = 0 起，步數 round(t_end/h)
    euler_table() -> dict(h, x1, err, ratio, rk4_h, rk4_x1, rk4_err)  ẋ = x，x(0) = 1 走到 t = 1
    near_one(f, t0, x0, t1) -> float  solve_ivp（DOP853）積一次（交叉驗證用）
    cumint(t, y) -> ∫ y dt（累積梯形，第 0 點是 0；例：電流 → 電荷，給 DD.CircuitRLC.current_dots）

例子的閉式
    ex1_sigma(t, m, v, V)；EX1 = dict(m, v, V) 本系列選的數字（非書上）
    ex2_f(t, x) = −t/x；ex2_arcs(r, n=401) -> dict(upper, lower)  (n,2) 兩支半圓，端點 t = ±r（x = 0）
    ex3_f(t, x) = t/x²；ex3_x(t, C)（實數立方根）；ex3_curves(C, tlim=(−3,3), n=401) -> list[(N,2)]  在 x = 0 斷開（斜率鉛直）
    ex4_P(t, N=800, beta=1, delta=1e-3)；ex4_inflection(N, beta, delta) -> t（N ≥ K/2 時 None）；KF = 1000 容納量
    ex5_f(t, x)；ex5_F(t, x)；ex5_curves(C, tlim=(−2,6), xlim=(−10,8), n=801) -> list[(N,2)]  F = C 的兩支
    ex6_f(t, x)；ex6_F(t, x) = x²+2tx−t²；ex6_curves(C, tlim=(−4,4), xlim=(−4,4), n=801) -> list[(N,2)]
    ex7_exact(t)；ex7_coeff(k) = a_k；ex7_partial(t, n)  截到 tⁿ
    ex8_coeffs(n, a0=1, a1=0) -> Fractions a_0…a_n（(2.9) 的遞迴）；ex8_series(t, order, kind="true")  kind："true"、"book"（書上的 1−t²/2−t⁴/24）、"prog"（Program 02e 的 1+t²/2+t⁴/24）
    ex8_true(t_end=30, n=3001) -> dict(t, x, v)  (2.9)；ex8_prog(t_end=4, n=801) -> dict(t, x, v)  Program 02e 其實解的 ẍ+t²ẋ−x = 0
    ex8_limit() -> dict(K, K2, K3)  t 大時 x ≈ K(1+1/(2t)+1/(8t²)+…)（三種做法）
    ex9_c(t, kf, kr, a0, b, c0, c_init=0)；ex9_book(t, kf, kr, a0, b, c0, A)  書上印的（錯的）；ex9_rate(kf, kr, b) = kf·b+kr
    ex10_c(t) -> c(t)（t 陣列，遞增，含或不含 0）；ex10_f(c)；ex10_implicit(c) -> k·t（書上的隱式解）；EX10 = dict(k, a0, b0)
    ex11_I(t)、ex11_steady(t)、ex11_transient(t)、ex11_book(t)；ex12_I(t)、ex12_steady(t)、ex12_transient(t)
    abc_c(t, k=1, a0=1, b0=1)  A+B→C 的閉式（a0 = b0 時 a0²kt/(1+a0kt)）
    gillespie(n0, k=1, seed=1, t_end=None) -> (t, c)  隨機版的 A+B→C；n0 = n 或 (na, nb)，體積取 na（所以 a0 = 1），c 是濃度（階梯函數的跳躍點）
    molecule_box(na=30, nb=30, frames=600, seed=2, radius=.01, speed=.3, dt=1/30) -> dict(P, S, c)  分子在單位方塊裡飛：P (F,N,2)、S (F,N)（0 A、1 B、2 C、3 被吸收）、c (F,) C 的個數。給 DD.ReactionBox
    stiff_euler(h, T=2) -> (t, x)  ẋ = −50(x−cos t)，x(0) = 0 的 Euler；stiff_exact(t)；stiff_table() -> dict(h, factor, max, end)  factor = 1−50h；max = max|x|；end = t = 2 的誤差

憶阻器（Program 21e；第 21 章才詳談）
    memristor(T=20, eta=1, Roff=70, Ron=1, p=10, w0=.5, n=4001) -> dict(t, w, v, i, R)  一個週期（w 嚴格週期，見 mem_flux）
    mem_flux(w, eta, Roff, Ron, p, w0) = ∫ R(u)/(η(1−(2u−1)^{2p})) du，等於 (T/2π)(1−cos 2πt/T)
    loop_area(m) -> dict(lobe, total, signed)  m 是 memristor() 的回傳：單瓣面積、兩瓣合計、帶號的和（≈ 0：兩瓣方向相反）

存在、唯一、穩定
    blowup(x0, xmax=20, n=801) -> dict(t_star, t, x)  ẋ = x²；ex13_x2(t, x0)
    cbrt_family(C, t) -> x  (2(t−C)/3)^{3/2}（t ≥ C）、0（t < C）；lipschitz_table() -> dict(x, ratio)
    exer10() -> dict  習題 2.10；exer_table() -> dict  習題 2.2、2.4、2.5、2.6–2.9
    phase_line(f, roots) -> [dict(x, fp, kind)]  kind "stable"、"unstable"、"semistable"；potential(f, x) -> V（−∫f，V 在最靠近 0 的格點為 0）
    ex14c_tanh(t, x0) -> x  ẋ = x²−1；EX14 = dict(a=…, b=…, c=…)、EX15 = dict(a=…, b=…, c=…) 的 f

card_values(*parts)：V = D2.card_values("ex4")["ex4"]（from utils import ds_ode as D2）；part 名 ex1、ex2、ex3、ex4、ex5、ex6、ex7、ex8、euler、ex9、ex10、gill、box、stiff、ex11、ex12、mem、ex13、lips、exer10、ex14、ex15、pot、exer（內容見 ref\md\ch02_formulas.md §8）
check()：`python utils/ds_ode.py` 印出「ds_ode 全部驗證通過」（約 10 秒）。
"""
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp

_MEMO = {}
_CARD = {}


def _memo(key, build):
    if key not in _MEMO:
        _MEMO[key] = build()
    return _MEMO[key]


# ---------------------------------------------------------------- 工具
def slopes(f, tlim, xlim, nt=21, nx=13):
    T = np.linspace(tlim[0], tlim[1], nt)
    X = np.linspace(xlim[0], xlim[1], nx)
    A, B = np.meshgrid(T, X)
    with np.errstate(all="ignore"):
        S = np.asarray(f(A, B), float) * np.ones_like(A)
    S[~np.isfinite(S)] = np.nan
    return T, X, S


def integrate(f, t, x0):
    t = np.asarray(t, float)
    x = np.empty((len(t),) + np.shape(x0))
    x[0] = x0
    for i in range(len(t) - 1):
        h = t[i + 1] - t[i]
        u, s = x[i], t[i]
        k1 = np.asarray(f(s, u))
        k2 = np.asarray(f(s + h / 2, u + h / 2 * k1))
        k3 = np.asarray(f(s + h / 2, u + h / 2 * k2))
        k4 = np.asarray(f(s + h, u + h * k3))
        x[i + 1] = u + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return x


def integrate2(g, t, x0, v0):
    Y = integrate(lambda s, u: np.array([u[1], g(s, u[0], u[1])]), t, np.array([x0, v0], float))
    return Y[:, 0], Y[:, 1]


def euler(f, x0, t_end, h):
    n = int(round(t_end / h))
    t = h * np.arange(n + 1)
    x = np.empty(n + 1)
    x[0] = x0
    for i in range(n):
        x[i + 1] = x[i] + h * f(t[i], x[i])
    return t, x


def rk4(f, x0, t_end, h):
    n = int(round(t_end / h))
    t = h * np.arange(n + 1)
    return t, integrate(f, t, float(x0))


def euler_table():
    H = (0.5, 0.1, 0.01, 0.001)
    x1 = [euler(lambda t, x: x, 1.0, 1.0, h)[1][-1] for h in H]
    err = [math.e - v for v in x1]
    r = rk4(lambda t, x: x, 1.0, 1.0, 0.1)[1][-1]
    return dict(h=H, x1=x1, err=err, ratio=[err[i] / err[i + 1] for i in range(3)], rk4_h=0.1, rk4_x1=float(r), rk4_err=float(abs(r - math.e)))


def cumint(t, y):
    t, y = np.asarray(t, float), np.asarray(y, float)
    return np.concatenate(([0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(t))))


def near_one(f, t0, x0, t1):
    s = solve_ivp(lambda t, u: [f(t, u[0])], (t0, t1), [x0], method="DOP853", rtol=1e-11, atol=1e-13)
    return float(s.y[0, -1])


# ---------------------------------------------------------------- 例 2.1–2.6
EX1 = dict(m=2.0, v=1.0, V=5.0)      # 本系列選的數字：每天 1 公升、含 2 克；湖 5 公升（書上全是符號）


def ex1_sigma(t, m=EX1["m"], v=EX1["v"], V=EX1["V"]):
    return m / v * (1.0 - np.exp(-v * np.asarray(t, float) / V))


def ex2_f(t, x):
    return -t / x


def ex2_arcs(r, n=401):
    th = np.linspace(np.pi, 0.0, n)
    u = np.column_stack([r * np.cos(th), r * np.sin(th)])
    u[0, 1] = u[-1, 1] = 0.0
    return dict(upper=u, lower=u * np.array([1.0, -1.0]))


def ex3_f(t, x):
    return t / x ** 2


def ex3_x(t, C):
    return np.cbrt(3.0 * (np.asarray(t, float) ** 2 / 2.0 + C))


def ex3_curves(C, tlim=(-3.0, 3.0), n=401):
    t = np.linspace(tlim[0], tlim[1], n)
    if C >= 0:
        return [np.column_stack([t, ex3_x(t, C)])]
    t1 = math.sqrt(-2.0 * C)
    out = []
    for a, b in ((tlim[0], -t1), (-t1, t1), (t1, tlim[1])):
        if b - a > 1e-9:
            q = 0.5 * (a + b) + 0.5 * (b - a) * np.sin(np.linspace(-np.pi / 2, np.pi / 2, n // 2))
            q = q if a > tlim[0] and b < tlim[1] else np.linspace(a, b, n // 2)
            out.append(np.column_stack([q, ex3_x(q, C)]))
    return out


KF = 1000.0


def ex4_P(t, N=800.0, beta=1.0, delta=1e-3):
    K = beta / delta
    return K / (1.0 + (K / N - 1.0) * np.exp(-beta * np.asarray(t, float)))


def ex4_inflection(N, beta=1.0, delta=1e-3):
    K = beta / delta
    return None if N >= K / 2 else math.log((K - N) / N) / beta


def ex5_f(t, x):
    return (9.0 - 12.0 * t - 5.0 * x) / (5.0 * t + 2.0 * x - 4.0)


def ex5_F(t, x):
    return x ** 2 + 6.0 * t ** 2 + 5.0 * t * x - 9.0 * t - 4.0 * x


def _branches(t, x, xlim):
    out = []
    ok = np.isfinite(x) & (x >= xlim[0]) & (x <= xlim[1])
    idx = np.flatnonzero(np.diff(np.concatenate(([0], ok.astype(np.int8), [0]))))
    for a, b in zip(idx[0::2], idx[1::2]):
        if b - a >= 2:
            out.append(np.column_stack([t[a:b], x[a:b]]))
    return out


def ex5_curves(C, tlim=(-2.0, 6.0), xlim=(-10.0, 8.0), n=801):
    t = np.linspace(tlim[0], tlim[1], n)
    d = (t - 2.0) ** 2 + 12.0 + 4.0 * C
    with np.errstate(invalid="ignore"):
        r = t - 2.0 if abs(12.0 + 4.0 * C) < 1e-12 else np.sqrt(d)      # C = −3：兩條直線，不要在鞍點折回
    return _branches(t, (4.0 - 5.0 * t + r) / 2.0, xlim) + _branches(t, (4.0 - 5.0 * t - r) / 2.0, xlim)


def ex6_f(t, x):
    return (t - x) / (t + x)


def ex6_F(t, x):
    return x ** 2 + 2.0 * t * x - t ** 2


def ex6_curves(C, tlim=(-4.0, 4.0), xlim=(-4.0, 4.0), n=801):
    t = np.linspace(tlim[0], tlim[1], n)
    with np.errstate(invalid="ignore"):
        r = math.sqrt(2.0) * t if abs(C) < 1e-12 else np.sqrt(2.0 * t ** 2 + C)     # C = 0：兩條直線，不要在原點折回
    return _branches(t, -t + r, xlim) + _branches(t, -t - r, xlim)


# ---------------------------------------------------------------- 例 2.7、2.8
def ex7_exact(t):
    t = np.asarray(t, float)
    return -2.0 + t ** 2 + 3.0 * np.exp(-t ** 2 / 2.0)


def ex7_coeff(k):
    """x = Σ a_k t^k；ȧ 的遞迴：(n+1)a_{n+1} + a_{n−1} = [n = 3]。"""
    a = [Fraction(1), Fraction(0)]
    for n in range(1, k + 1):
        a.append((Fraction(1 if n == 3 else 0) - a[n - 1]) / (n + 1))
    return a[k]


def ex7_partial(t, n):
    t = np.asarray(t, float)
    return sum(float(ex7_coeff(k)) * t ** k for k in range(n + 1))


def ex8_coeffs(n, a0=1, a1=0):
    a = [Fraction(a0), Fraction(a1)]
    for k in range(n + 1):
        prev = 2 * (k - 1) * a[k - 1] if k >= 1 else Fraction(0)
        a.append(-(prev + a[k]) / ((k + 2) * (k + 1)))
    return a[:n + 1]


def ex8_series(t, order, kind="true"):
    t = np.asarray(t, float)
    if kind == "book":
        return 1.0 - t ** 2 / 2.0 - t ** 4 / 24.0
    if kind == "prog":
        return 1.0 + t ** 2 / 2.0 + t ** 4 / 24.0
    return sum(float(c) * t ** k for k, c in enumerate(ex8_coeffs(order)))


def _second_order(g, t_end, n, method="Radau"):
    t = np.linspace(0.0, t_end, n)
    s = solve_ivp(lambda u, y: [y[1], g(u, y[0], y[1])], (0.0, t_end), [1.0, 0.0], method=method, t_eval=t, rtol=1e-10, atol=1e-12)
    return dict(t=t, x=s.y[0], v=s.y[1])


def _g_true(t, x, v):
    return -x - 2.0 * t ** 2 * v


def _g_prog(t, x, v):
    return x - t ** 2 * v


def ex8_true(t_end=30.0, n=3001):
    return _memo(("ex8t", t_end, n), lambda: _second_order(_g_true, t_end, n))


def ex8_prog(t_end=4.0, n=801):
    return _memo(("ex8p", t_end, n), lambda: _second_order(_g_prog, t_end, n))


def _asym(t):
    """(2.9) 的大 t 展開：x/K = 1 + 1/(2t) + 1/(8t²) + 1/(48t³) + (1/48+1)/(8t⁴) + …（代入逐項比較）。"""
    return 1.0 + 1.0 / (2 * t) + 1.0 / (8 * t ** 2) + 1.0 / (48 * t ** 3) + (1.0 / 48.0 + 1.0) / (8 * t ** 4)


def ex8_limit():
    def build():
        a = ex8_true(300.0, 3)
        b = _second_order(_g_true, 2000.0, 3, "BDF")
        c = ex8_true(30.0, 3001)
        return dict(K=float(a["x"][-1] / _asym(300.0)), K2=float(b["x"][-1] / _asym(2000.0)), K3=float(c["x"][-1] / _asym(30.0)))
    return _memo("ex8K", build)


# ---------------------------------------------------------------- 化學
def ex9_rate(kf, kr, b):
    return kf * b + kr


def ex9_c(t, kf, kr, a0, b, c0, c_init=0.0):
    r = kf * b + kr
    s = (kf * a0 * b - kr * c0) / r
    return s + (c_init - s) * np.exp(-r * np.asarray(t, float))


def ex9_book(t, kf, kr, a0, b, c0, A):
    r = kf * b + kr
    return (kf * a0 * b - kr * c0) / r - kr * c0 / r + A * np.exp((-kf * a0 - kr) * np.asarray(t, float))


EX10 = dict(k=0.00713, a0=4.0, b0=1.0)


def ex10_f(c):
    return EX10["k"] * (EX10["a0"] - c) ** 2 * (EX10["b0"] - c / 2.0)


def ex10_c(t):
    t = np.asarray(t, float)
    s = solve_ivp(lambda u, y: [ex10_f(y[0])], (0.0, float(t[-1])), [0.0], method="LSODA", t_eval=t, rtol=1e-11, atol=1e-13)
    return s.y[0]


def ex10_implicit(c):
    c = np.asarray(c, float)
    return 1.0 / (c - 4.0) + 0.5 * np.log(np.abs(c - 4.0)) - 0.5 * np.log(np.abs(c - 2.0)) + 0.25 - 0.5 * math.log(2.0)


def abc_c(t, k=1.0, a0=1.0, b0=1.0):
    t = np.asarray(t, float)
    if abs(a0 - b0) < 1e-12:
        return a0 ** 2 * k * t / (1.0 + a0 * k * t)
    e = np.exp((a0 - b0) * k * t)
    return a0 * b0 * (e - 1.0) / (a0 * e - b0)


def gillespie(n0, k=1.0, seed=1, t_end=None):
    na, nb = (n0, n0) if np.isscalar(n0) else n0
    om = float(na)
    rng = np.random.default_rng(seed)
    t, c, T, C = 0.0, 0, [0.0], [0]
    while na > 0 and nb > 0:
        t += rng.exponential(om / (k * na * nb))
        if t_end is not None and t > t_end:
            break
        na, nb, c = na - 1, nb - 1, c + 1
        T.append(t)
        C.append(c)
    return np.array(T), np.array(C, float) / om


def _gill_grid(T, C, grid):
    return C[np.searchsorted(T, grid, side="right") - 1]


def molecule_box(na=30, nb=30, frames=600, seed=2, radius=0.01, speed=0.3, dt=1.0 / 30.0):
    N = na + nb
    rng = np.random.default_rng(seed)
    p = radius + (1.0 - 2.0 * radius) * rng.random((N, 2))
    th = 2.0 * np.pi * rng.random(N)
    v = speed * np.column_stack([np.cos(th), np.sin(th)])
    s = np.zeros(N, np.int8)
    s[na:] = 1
    P, S = np.zeros((frames, N, 2), np.float32), np.zeros((frames, N), np.int8)
    for f in range(frames):
        P[f], S[f] = p, s
        p = p + v * dt
        lo, hi = p < radius, p > 1.0 - radius
        p = np.where(lo, 2.0 * radius - p, np.where(hi, 2.0 * (1.0 - radius) - p, p))
        v = np.where(lo | hi, -v, v)
        a, b = np.flatnonzero(s == 0), np.flatnonzero(s == 1)
        if len(a) and len(b):
            d = np.linalg.norm(p[a, None] - p[None, b], axis=2)
            used = set()
            for i, j in zip(*np.nonzero(d < 2.0 * radius)):
                if i in used or -1 - j in used:
                    continue
                used.update((i, -1 - j))
                s[a[i]], s[b[j]] = 2, 3
                v[a[i]] = 0.5 * (v[a[i]] + v[b[j]])
    return dict(P=P, S=S, c=(S == 2).sum(axis=1))


def stiff_euler(h, T=2.0):
    return euler(lambda t, x: -50.0 * (x - math.cos(t)), 0.0, T, h)


def stiff_exact(t):
    t = np.asarray(t, float)
    a, b = 2500.0 / 2501.0, 50.0 / 2501.0
    return a * np.cos(t) + b * np.sin(t) - a * np.exp(-50.0 * t)


def stiff_table():
    H = (0.01, 0.03, 0.039, 0.04, 0.041, 0.05)
    out = dict(h=H, factor=[1.0 - 50.0 * h for h in H], max=[], end=[])
    for h in H:
        t, x = stiff_euler(h)
        out["max"].append(float(np.abs(x).max()))
        out["end"].append(float(abs(x[-1] - stiff_exact(t[-1]))))
    return out


# ---------------------------------------------------------------- 電路
def ex11_steady(t):
    t = np.asarray(t, float)
    return 25.0 / 26.0 * np.sin(t) - 125.0 / 26.0 * np.cos(t)


def ex11_transient(t):
    return 125.0 / 26.0 * np.exp(-np.asarray(t, float) / 5.0)


def ex11_I(t):
    return ex11_steady(t) + ex11_transient(t)


def ex11_book(t):
    return ex11_steady(t) - 125.0 / 126.0 * np.exp(-np.asarray(t, float) / 5.0)


def ex12_steady(t):
    t = np.asarray(t, float)
    return np.sin(t) - np.cos(t)


def ex12_transient(t):
    t = np.asarray(t, float)
    return 2.0 * np.exp(-2.0 * t) - np.exp(-3.0 * t)


def ex12_I(t):
    return ex12_steady(t) + ex12_transient(t)


def memristor(T=20.0, eta=1.0, Roff=70.0, Ron=1.0, p=10, w0=0.5, n=4001):
    def build():
        t = np.linspace(0.0, T, n)
        om = 2.0 * np.pi / T

        def f(s, w):
            return eta * (1.0 - (2.0 * w - 1.0) ** (2 * p)) * math.sin(om * s) / (Roff - (Roff - Ron) * w)
        w = integrate(f, t, float(w0))
        v = np.sin(om * t)
        R = Roff - (Roff - Ron) * w
        return dict(t=t, w=w, v=v, i=v / R, R=R)
    return _memo(("mem", T, eta, Roff, Ron, p, w0, n), build)


def mem_flux(w, eta=1.0, Roff=70.0, Ron=1.0, p=10, w0=0.5):
    return quad(lambda u: (Roff - (Roff - Ron) * u) / (eta * (1.0 - (2.0 * u - 1.0) ** (2 * p))), w0, w, epsabs=1e-12, epsrel=1e-12)[0]


def loop_area(m):
    v, i = m["v"], m["i"]
    h = (len(v) - 1) // 2
    a = np.trapz(i[:h + 1], v[:h + 1])
    b = np.trapz(i[h:], v[h:])
    return dict(lobe=float(abs(a)), total=float(abs(a) + abs(b)), signed=float(a + b))


# ---------------------------------------------------------------- 存在、唯一、穩定
def ex13_x2(t, x0=1.0):
    return x0 / (1.0 - x0 * np.asarray(t, float))


def blowup(x0, xmax=20.0, n=801):
    ts = 1.0 / x0
    t = np.linspace(-1.0, ts - 1.0 / xmax, n)
    return dict(t_star=ts, t=t, x=ex13_x2(t, x0))


def cbrt_family(C, t):
    t = np.asarray(t, float)
    return np.where(t >= C, (2.0 * np.maximum(t - C, 0.0) / 3.0) ** 1.5, 0.0)


def lipschitz_table():
    x = (1e-3, 1e-6, 1e-9)
    return dict(x=x, ratio=[u ** (1.0 / 3.0) / u for u in x])


def exer10():
    return dict(i=dict(t_star=1.0 / 3.0, x=lambda t: (1.0 / (1.0 - 3.0 * t)) ** (1.0 / 3.0)),
                ii=dict(t_star=math.log(3.0), x=lambda t: (math.exp(t) + 3.0) / (3.0 - math.exp(t))),
                iii=dict(t_star=math.log(math.sqrt(3.0)), x=lambda t: 6.0 / (3.0 - math.exp(2.0 * t))),
                b=lambda t, t0, x0: (t + math.sqrt(x0) - t0) ** 2)


def exer_table():
    def epidemic(t, a, b, c, N=1.0):
        r = np.roots([1.0, a + b + c, a * c])
        p, q = float(r[0]), float(r[1])
        return a * c * N * (p - q + q * math.exp(p * t) - p * math.exp(q * t)) / (p * q * (p - q))
    return dict(e2=math.log(1.0 / 0.3) / 1.5e-7,
                e4a=50.0 / 26.0 * (5.0 * math.sin(0.2) - math.cos(0.2) + math.exp(-1.0)),
                e4b=lambda t: 50.0 * (1.0 - math.exp(-10.0 * t - t ** 2)),
                e5a=math.log((98.6 - 68.0) / 7.0) / math.log(3.5),
                e7=lambda t, al, be, M=1.0: M + M * (be * math.exp(-al * t) - al * math.exp(-be * t)) / (al - be),
                e8=lambda t, m, v, V: m * V / v * (1.0 - math.exp(-v * t / V)) - m * t * math.exp(-v * t / V),
                e9=epidemic)


def _fp(f, x, h=1e-6):
    return (float(f(x + h)) - float(f(x - h))) / (2.0 * h)


def phase_line(f, roots):
    out = []
    for r in roots:
        L, R = float(f(r - 1e-3)), float(f(r + 1e-3))
        kind = "stable" if L > 0 > R else "unstable" if L < 0 < R else "semistable"
        out.append(dict(x=float(r), fp=_fp(f, r), kind=kind))
    return out


def potential(f, x):
    x = np.asarray(x, float)
    y = np.asarray(f(x), float)
    V = -np.concatenate(([0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))))
    return V - V[np.argmin(np.abs(x))]


def ex14c_tanh(t, x0):
    t = np.asarray(t, float)
    if abs(x0) == 1.0:
        return x0 * np.ones_like(t)
    if abs(x0) < 1.0:
        return -np.tanh(t - math.atanh(x0))
    return -1.0 / np.tanh(t - math.atanh(1.0 / x0))


EX14 = dict(a=lambda x: x, b=lambda x: -x, c=lambda x: x ** 2 - 1.0)
EX15 = dict(a=np.sin, b=lambda x: x ** 2, c=lambda x: np.exp(-x) - 1.0)


# ---------------------------------------------------------------- 給場景卡的數字
def _c_ex1():
    d = dict(EX1)
    d.update(tau=EX1["V"] / EX1["v"], sigma_inf=EX1["m"] / EX1["v"], f1=1.0 - math.exp(-1.0), f3=1.0 - math.exp(-3.0),
             s1=float(ex1_sigma(5.0)), s3=float(ex1_sigma(15.0)))
    return d


def _c_ex2():
    return dict(rs=(1.0, 2.0, 3.0), r=2.0, x1=math.sqrt(3.0))


def _c_ex3():
    return dict(Cs=(-2.0, -1.0, -0.25, 0.25, 1.0, 2.0), C_ic=1.0 / 3.0, x_at_1=float(ex3_x(1.0, 1.0 / 3.0)))


def _c_ex4():
    T = (0, 1, 2, 5, 10)
    return dict(t=T, K=KF, half=KF / 2.0, N800=[float(ex4_P(u)) for u in T], N100=[float(ex4_P(u, 100.0)) for u in T], N1500=[float(ex4_P(u, 1500.0)) for u in T],
                infl100=ex4_inflection(100.0))


def _c_ex5():
    return dict(saddle=(2.0, -3.0), F=-3.0, lines=((-2.0, 1.0), (-3.0, 3.0)), Cs=(-6.0, -5.0, -4.0, -3.0, -2.0, 0.0, 2.0, 6.0))


def _c_ex6():
    s = math.sqrt(2.0)
    return dict(v=(s - 1.0, -s - 1.0), Cs=(-4.0, -2.0, 0.0, 2.0, 4.0))


def _c_ex7():
    N = (2, 4, 6, 8, 10)
    return dict(n=N, at1=[float(ex7_partial(1.0, k)) for k in N], at2=[float(ex7_partial(2.0, k)) for k in N], exact1=float(ex7_exact(1.0)), exact2=float(ex7_exact(2.0)),
                a=[float(ex7_coeff(k)) for k in (0, 2, 4, 6, 8, 10)])


def _c_ex8():
    T = (1.0, 2.0, 3.0, 4.0)
    tr = ex8_true(30.0, 3001)
    pr = ex8_prog(4.0, 801)
    a = ex8_coeffs(7)
    L = ex8_limit()
    return dict(t=T, true=[float(np.interp(u, tr["t"], tr["x"])) for u in T], x30=float(tr["x"][-1]), prog=[float(np.interp(u, pr["t"], pr["x"])) for u in T],
                K=L["K"], a=[float(c) for c in a],
                s4=[float(ex8_series(u, 4)) for u in (1.0, 2.0)], s5=[float(ex8_series(u, 5)) for u in (1.0, 2.0)], s7=[float(ex8_series(u, 7)) for u in (1.0, 2.0)],
                book=[float(ex8_series(u, 4, "book")) for u in (1.0, 2.0)], progs=[float(ex8_series(u, 4, "prog")) for u in (1.0, 2.0, 4.0)])


def _c_ex9():
    p = dict(kf=1.0, kr=0.5, a0=1.0, c0=0.0)
    return dict(p=p, b=(1.0, 4.0), rate=[ex9_rate(1.0, 0.5, 1.0), ex9_rate(1.0, 0.5, 4.0)], book_rate=p["kf"] * p["a0"] + p["kr"],
                c_inf=[float(ex9_c(1e3, b=u, **p)) for u in (1.0, 4.0)])


def _c_ex10():
    T = (10, 50, 100, 200, 300, 400)
    return dict(p=dict(EX10), t=T, c=[float(v) for v in ex10_c(np.array(T, float))], c_inf=2.0, tail=2.0 * EX10["k"])


def _c_gill():
    grid = np.linspace(0.0, 8.0, 161)
    ex = abc_c(grid)
    out = dict(k=1.0, grid=grid, ode=ex)
    for n in (20, 2000):
        T, C = gillespie(n, seed=7, t_end=8.0)
        out[n] = dict(t=T, c=C, sup=float(np.abs(_gill_grid(T, C, grid) - ex).max()))
    return out


def _c_box():
    m = molecule_box()
    c = m["c"] / 30.0
    t = np.arange(len(c)) / 30.0
    y = 1.0 / (1.0 - np.minimum(c, 0.97)) - 1.0
    k = float((t @ y) / (t @ t))
    return dict(n=30, end=int(m["c"][-1]), k_fit=k, half_frame=int(np.searchsorted(m["c"], 15)))


def _c_stiff():
    d = stiff_table()
    d["limit"] = 2.0 / 50.0
    return d


def _c_ex11():
    return dict(amp=50.0 / math.hypot(2.0, 10.0), lag=math.degrees(math.atan2(10.0, 2.0)), trans=125.0 / 26.0, I0_book=float(ex11_book(0.0)), I0=float(ex11_I(0.0)), tau=5.0,
                coef=(25.0 / 26.0, -125.0 / 26.0, 125.0 / 26.0))


def _c_ex12():
    return dict(amp=math.sqrt(2.0), roots=(-2.0, -3.0), I0=float(ex12_I(0.0)))


def _c_mem():
    Ts = (20.0, 10.0, 5.0)
    out = dict(Ts=Ts)
    for T in Ts:
        m = memristor(T)
        a = loop_area(m)
        out[T] = dict(lobe=a["lobe"], total=a["total"], signed=a["signed"], wmax=float(m["w"].max()), wmin=float(m["w"].min()), Rmin=float(m["R"].min()), Rmax=float(m["R"].max()), imax=float(m["i"].max()))
    return out


def _c_ex13():
    return dict(a=(-math.inf, math.inf), b=(-math.inf, 1.0), C_x1=-0.5, verify=dict(t=1.5, x=float(cbrt_family(0.0, 1.5)), xdot=(2.0 * 1.5 / 3.0) ** 0.5))


def _c_lips():
    d = lipschitz_table()
    d["Ls"] = (1.0, 3.0, 10.0)
    return d


def _c_exer10():
    return dict(t_star=(1.0 / 3.0, math.log(3.0), math.log(3.0) / 2.0))


def _c_ex14():
    return dict(c=phase_line(EX14["c"], (-1.0, 1.0)), a=phase_line(EX14["a"], (0.0,)), b=phase_line(EX14["b"], (0.0,)), xi_rate=-2.0)


def _c_ex15():
    return dict(a=phase_line(EX15["a"], (0.0, math.pi)), b=phase_line(EX15["b"], (0.0,)), c=phase_line(EX15["c"], (0.0,)), fpp_b=2.0)


def _c_pot():
    return dict(c=dict(V_min=-2.0 / 3.0, V_max=2.0 / 3.0, x_min=-1.0, x_max=1.0))


def _c_exer():
    d = exer_table()
    return dict(e2=d["e2"], e4a=d["e4a"], e5a=d["e5a"])


_PARTS = dict(ex1=_c_ex1, ex2=_c_ex2, ex3=_c_ex3, ex4=_c_ex4, ex5=_c_ex5, ex6=_c_ex6, ex7=_c_ex7, ex8=_c_ex8, euler=euler_table, ex9=_c_ex9, ex10=_c_ex10, gill=_c_gill, box=_c_box, stiff=_c_stiff,
              ex11=_c_ex11, ex12=_c_ex12, mem=_c_mem, ex13=_c_ex13, lips=_c_lips, exer10=_c_exer10, ex14=_c_ex14, ex15=_c_ex15, pot=_c_pot, exer=_c_exer)


def card_values(*parts):
    names = parts or tuple(_PARTS)
    for p in names:
        if p not in _CARD:
            _CARD[p] = _PARTS[p]()
    return {p: _CARD[p] for p in names}


# ---------------------------------------------------------------- 自我測試
def _ok(a, b, tol):
    assert np.all(np.abs(np.asarray(a, float) - np.asarray(b, float)) <= tol), (a, b, tol)


def verify_book_text():
    """書上錯誤 1(c)、7 的文字（ref\\md 有的時候才查；ref 不進 git）。"""
    md = Path(__file__).resolve().parents[2] / "ref" / "md"
    if not (md / "2.5.md").exists():
        return None
    t25 = (md / "2.5.md").read_text(encoding="utf-8")
    assert "dydt = x-t**2*y" in t25                                # Program 02e 的方程，不是 (2.9)
    assert "Program 02a: A simple separable ODE. See Example 1." in t25   # 應為例 2.2
    assert "Program 02b: The logistic equation. See Example 3." in t25    # 應為例 2.4
    t21 = (md / "21.3.md").read_text(encoding="utf-8")
    assert "briefly discussed in Chapter 8" in t21                 # 應為第 2 章
    t23 = " ".join((md / "23.2.md").read_text(encoding="utf-8").split())
    t26 = (md / "2.6.md").read_text(encoding="utf-8")
    assert "\n9. In an epidemic" in t26 and "\n10. (a) Determine the maximal" in t26    # 傳染病是習題 9、最大區間是習題 10
    assert "8. The differential equations are Ḣ" in t23            # 解答卻編 8
    assert "9. (a) (i) Solution is x3" in t23                      # 解答編 9
    return True


def check():
    import sympy as sp
    t_, x_ = sp.symbols("t x")
    s_ = sp.symbols("s")
    fx = sp.Function("x")
    fI = sp.Function("I")

    # ---- 工具：Euler、RK4
    E = euler_table()
    _ok(E["x1"], (2.25, 2.59374, 2.70481, 2.71692), 5e-6)
    assert 9.0 < E["ratio"][1] < 10.0 and 9.8 < E["ratio"][2] < 10.0 and 3.5 < E["ratio"][0] < 4.0, E["ratio"]      # h ÷10 時誤差 ÷10（一階）；第一次 h 只 ÷5，誤差 ÷3.76
    assert 2.0e-6 < E["rk4_err"] < 2.2e-6
    _ok(E["err"][3] / E["err"][2], 0.1, 0.002)
    T, X, S = slopes(ex2_f, (-2, 2), (-2, 2), 5, 5)
    assert np.isnan(S[2]).all() and abs(S[0, 0] + 1.0) < 1e-12                  # x = 0 那一列是奇點；(−2,−2)：−(−2)/(−2) = −1
    x, v = integrate2(_g_true, np.linspace(0, 1, 2001), 1.0, 0.0)
    _ok(x[-1], np.interp(1.0, ex8_true()["t"], ex8_true()["x"]), 2e-5)

    # ---- 例 2.1：閉式 vs solve_ivp vs sympy
    _ok(near_one(lambda t, s: (EX1["m"] - EX1["v"] * s) / EX1["V"], 0.0, 0.0, 7.0), ex1_sigma(7.0), 1e-9)
    m_, v_, V_ = sp.symbols("m v V", positive=True)
    sg = sp.Function("sigma")
    d = sp.dsolve(sp.Eq(sg(t_).diff(t_) + v_ / V_ * sg(t_), m_ / V_), sg(t_), ics={sg(0): 0}).rhs
    assert sp.simplify(d - m_ / v_ * (1 - sp.exp(-v_ * t_ / V_))) == 0
    _ok(sp.limit(m_ / v_ * (1 - sp.exp(-v_ * t_ / V_)), t_, sp.oo) - m_ / v_, 0, 0)
    V = card_values("ex1")["ex1"]
    _ok((V["tau"], V["f1"], V["f3"]), (5.0, 0.63212, 0.95021), 1e-5)
    _ok(V["s3"] / V["sigma_inf"], V["f3"], 1e-12)

    # ---- 例 2.2、2.3
    A = ex2_arcs(2.0)
    _ok(np.hypot(A["upper"][:, 0], A["upper"][:, 1]), 2.0, 1e-12)
    _ok(near_one(ex2_f, 0.0, 2.0, 1.5), math.sqrt(4 - 1.5 ** 2), 1e-8)
    _ok(near_one(ex2_f, 0.0, -2.0, 1.5), -math.sqrt(4 - 1.5 ** 2), 1e-8)
    _ok(near_one(ex3_f, 0.0, 1.0, 2.0), ex3_x(2.0, 1.0 / 3.0), 1e-8)
    _ok(ex3_x(0.0, 1.0 / 3.0), 1.0, 1e-12)
    assert len(ex3_curves(-1.0)) == 3 and len(ex3_curves(1.0)) == 1
    for r in ex3_curves(-1.0):                                                  # 每一段都不跨過 x = 0
        assert (r[1:-1, 1] >= 0).all() or (r[1:-1, 1] <= 0).all()

    # ---- 例 2.4
    V = card_values("ex4")["ex4"]
    _ok(V["N800"], (800, 915.78, 967.27, 998.32, 999.99), 0.006)
    _ok(ex4_P(np.array([0.0, 3.0]), 800.0), 800.0 / (0.8 + 0.2 * np.exp(-np.array([0.0, 3.0]))), 1e-9)
    for N in (100.0, 800.0, 1500.0):
        _ok(near_one(lambda t, p: p * (1.0 - 1e-3 * p), 0.0, N, 4.0), ex4_P(4.0, N), 1e-6)
    _ok(ex4_P(10.0, 100.0), 999.5, 1.0)
    _ok(ex4_P(V["infl100"], 100.0), 500.0, 1e-9)
    assert ex4_inflection(800.0) is None and ex4_inflection(1500.0) is None
    assert V["N1500"][1] < 1500 and V["N1500"][-1] > 1000

    # ---- 例 2.5
    F = x_ ** 2 + 6 * t_ ** 2 + 5 * t_ * x_ - 9 * t_ - 4 * x_
    M, N = -9 + 12 * t_ + 5 * x_, 5 * t_ + 2 * x_ - 4
    assert sp.diff(F, t_) == M and sp.expand(sp.diff(F, x_) - N) == 0 and sp.diff(M, x_) == sp.diff(N, t_) == 5
    assert sp.solve([M, N], [t_, x_]) == {t_: 2, x_: -3} and F.subs({t_: 2, x_: -3}) == -3
    assert sp.expand(F + 3 - (x_ + 2 * t_ - 1) * (x_ + 3 * t_ - 3)) == 0
    H = sp.hessian(F, (t_, x_))
    assert H.det() < 0                                                          # 鞍點
    _ok(ex5_F(1.0, near_one(ex5_f, 0.0, 4.0, 1.0)), 0.0, 1e-7)                 # x(0) = 4：C = 0
    assert len(ex5_curves(-3.0)) == 2
    for r in ex5_curves(-3.0):
        p = np.polyfit(r[:, 0], r[:, 1], 1)
        assert any(abs(p[0] - a) < 1e-6 and abs(p[1] - b) < 1e-6 for a, b in ((-2, 1), (-3, 3))), p
    for r in ex5_curves(-1.0) + ex5_curves(5.0):
        _ok(ex5_F(r[:, 0], r[:, 1]) - ex5_F(r[0, 0], r[0, 1]), 0.0, 1e-8)

    # ---- 例 2.6
    v = sp.Function("v")
    lhs = sp.simplify((1 - v(t_)) / (1 + v(t_)) - v(t_))                        # t v̇ = 這個
    assert sp.simplify(lhs - (1 - 2 * v(t_) - v(t_) ** 2) / (1 + v(t_))) == 0
    assert sorted(sp.solve(1 - 2 * x_ - x_ ** 2, x_), key=float) == sorted([-1 - sp.sqrt(2), -1 + sp.sqrt(2)], key=float)
    _ok(ex6_F(2.0, near_one(ex6_f, 1.0, 1.0, 2.0)), ex6_F(1.0, 1.0), 1e-8)
    for r in ex6_curves(0.0):                                                   # C = 0：兩條過原點的直線 x = (−1±√2)t
        k = r[:, 0] != 0
        assert np.ptp(r[k, 1] / r[k, 0]) < 1e-9
    lam = 1.7                                                                   # 縮放對稱
    _ok(ex6_f(lam * 0.6, lam * 1.3), ex6_f(0.6, 1.3), 1e-12)
    _ok(ex6_F(lam * 0.6, lam * 1.3), lam ** 2 * ex6_F(0.6, 1.3), 1e-12)

    # ---- 例 2.7
    V = card_values("ex7")["ex7"]
    _ok(V["exact1"], 0.8196, 5e-5)
    _ok(V["exact2"], 2.406, 5e-4)
    _ok(V["at1"], (0.5, 0.875, 0.8125, 0.8203, 0.8195), 5e-5)
    _ok(V["at2"], (-1, 5, 1, 3, 2.2), 1e-9)
    _ok(near_one(lambda t, x: t ** 3 - t * x, 0.0, 1.0, 2.0), ex7_exact(2.0), 1e-8)
    ser = sp.series(-2 + t_ ** 2 + 3 * sp.exp(-t_ ** 2 / 2), t_, 0, 11).removeO()
    for k in range(11):
        assert sp.Rational(ex7_coeff(k).numerator, ex7_coeff(k).denominator) == ser.coeff(t_, k), k

    # ---- 例 2.8（書上錯誤 1）
    a = ex8_coeffs(7)
    assert a[:6] == [1, 0, Fraction(-1, 2), 0, Fraction(1, 24), Fraction(1, 10)]                  # 1(a) +t⁴/24、1(b) t⁵/10
    assert ex8_coeffs(5, 0, 1) == [0, 1, 0, Fraction(-1, 6), Fraction(-1, 6), Fraction(1, 120)]   # C₁ 的 t⁵/120
    ode = fx(t_).diff(t_, 2) + 2 * t_ ** 2 * fx(t_).diff(t_) + fx(t_)
    sol = sp.dsolve(ode, hint="2nd_power_series_ordinary", n=7).rhs.removeO()
    C1, C2 = sp.symbols("C1 C2")
    assert sp.expand(sol).coeff(C2).coeff(t_, 5) != 0 or sp.expand(sol).coeff(C1).coeff(t_, 5) != 0    # sympy 也有 t⁵
    q = sum(sp.Rational(c.numerator, c.denominator) * t_ ** k for k, c in enumerate(ex8_coeffs(12)))
    res = sp.expand(q.diff(t_, 2) + 2 * t_ ** 2 * q.diff(t_) + q)
    assert all(res.coeff(t_, k) == 0 for k in range(11))                        # 截斷的級數滿足方程到 t¹⁰
    V = card_values("ex8")["ex8"]
    _ok(V["true"], (0.6163, 0.3708, 0.3373, 0.3232), 5e-5)
    _ok(V["x30"], 0.2898, 5e-5)
    _ok(V["s4"], (0.5417, -0.3333), 5e-5)
    _ok(V["s5"], (0.6417, 2.8667), 5e-5)
    _ok(V["book"], (1 - 0.5 - 1 / 24, 1 - 2 - 2 / 3), 1e-9)
    _ok(V["prog"][3], 3.23, 0.005)                                              # 圖 2.6 右端 3.23
    _ok(V["progs"][2], 1 + 8 + 256 / 24, 1e-9)
    assert V["true"][3] < 0.33 < 3.0 < V["prog"][3]                             # 1(c) 兩條不同的解
    # Program 02e 的方程與它的級數相符，與 (2.9) 不相符
    q = 1 + t_ ** 2 / 2 + t_ ** 4 / 24
    r1 = sp.expand(q.diff(t_, 2) + t_ ** 2 * q.diff(t_) - q)
    r2 = sp.expand(q.diff(t_, 2) + 2 * t_ ** 2 * q.diff(t_) + q)
    assert r1.coeff(t_, 0) == 0 and r1.coeff(t_, 2) == 0 and (r2.coeff(t_, 0) != 0)
    q2 = 1 - t_ ** 2 / 2 + t_ ** 4 / 24
    r3 = sp.expand(q2.diff(t_, 2) + 2 * t_ ** 2 * q2.diff(t_) + q2)
    assert r3.coeff(t_, 0) == 0 and r3.coeff(t_, 2) == 0
    q3 = 1 - t_ ** 2 / 2 - t_ ** 4 / 24                                         # 書上印的 C₂ 項
    r4 = sp.expand(q3.diff(t_, 2) + 2 * t_ ** 2 * q3.diff(t_) + q3)
    assert r4.coeff(t_, 2) != 0
    L = ex8_limit()
    _ok((L["K"], L["K2"], L["K3"]), L["K"], 1e-5)
    _ok(L["K"], 0.285, 0.0006)
    tr = ex8_true()
    assert np.all(np.diff(tr["x"]) < 0)                                         # 一路往下、沒有過零

    # ---- 書上錯誤 5：A 的係數是 1，所以 d[A]/dt 第一項沒有 β
    k1, A_, B_, be = 0.7, 1.3, 0.8, 2.0
    r = k1 * A_ * B_ ** be
    assert abs(-r - (-k1 * be * A_ * B_ ** be)) > 0.1                            # 書上的式子和同頁的定義差一個因子 β

    # ---- 例 2.9（書上錯誤 2）
    kf, kr, a0, bb, c0, Aa = sp.symbols("k_f k_r a_0 b c_0 A", positive=True)
    cc = sp.Function("c")
    s = sp.dsolve(sp.Eq(cc(t_).diff(t_), kf * (a0 - cc(t_)) * bb - kr * (c0 + cc(t_))), cc(t_)).rhs
    right = (kf * a0 * bb - kr * c0) / (kf * bb + kr) + Aa * sp.exp(-(kf * bb + kr) * t_)
    rhs = lambda c: kf * (a0 - c) * bb - kr * (c0 + c)  # noqa: E731
    assert sp.simplify(right.diff(t_) - rhs(right)) == 0
    assert sp.simplify(s.diff(t_) - rhs(s)) == 0
    assert sp.simplify(sp.diff(s, t_, 2) / s.diff(t_) + (kf * bb + kr)) == 0     # sympy 的指數也是 −(k_f b+k_r)
    wrong = (kf * a0 * bb - kr * c0) / (kf * bb + kr) - kr * c0 / (kf * bb + kr) + Aa * sp.exp((-kf * a0 - kr) * t_)
    w = (wrong.diff(t_) - rhs(wrong)).subs({kf: 1, kr: sp.Rational(1, 2), a0: 1, bb: 4, c0: 1, Aa: 1, t_: 0})
    assert w != 0
    P = dict(kf=1.0, kr=0.5, a0=1.0, b=4.0, c0=0.3)
    _ok(near_one(lambda t, c: P["kf"] * (P["a0"] - c) * P["b"] - P["kr"] * (P["c0"] + c), 0.0, 0.2, 0.7), ex9_c(0.7, c_init=0.2, **P), 1e-9)
    V = card_values("ex9")["ex9"]
    assert V["rate"] == [1.5, 4.5] and V["book_rate"] == 1.5                     # 書上的指數和 b 無關

    # ---- 例 2.10
    V = card_values("ex10")["ex10"]
    _ok(V["c"], (0.7354, 1.5683, 1.8288, 1.9637, 1.9915, 1.9980), 6e-5)
    for u, c in zip(V["t"], V["c"]):
        _ok(ex10_implicit(c) / EX10["k"], u, 1e-3)
    cc2 = ex10_c(np.array([1.0, 300.0, 400.0]))
    _ok(np.log((2 - cc2[1]) / (2 - cc2[2])) / 100.0, 2 * EX10["k"], 1.5e-4)      # 尾巴 e^{−2kt}
    assert V["c"][-1] < 2.0 < 4.0

    # ---- 分子：Gillespie、盒子
    G = card_values("gill")["gill"]
    assert G[2000]["sup"] < 0.05 < G[20]["sup"]
    grid = G["grid"]
    mean = np.mean([_gill_grid(*gillespie(200, seed=s, t_end=8.0), grid) for s in range(60)], axis=0)
    assert np.abs(mean - G["ode"]).max() < 0.012, np.abs(mean - G["ode"]).max()
    _ok(near_one(lambda t, c: (1 - c) * (0.6 - c), 0.0, 0.0, 3.0), abc_c(3.0, 1.0, 1.0, 0.6), 1e-9)
    b = molecule_box()
    assert (b["S"] == 2).sum(axis=1).tolist() == (b["S"] == 3).sum(axis=1).tolist()   # C 的數目 = 被吸收的 B 的數目
    assert np.all(np.diff(b["c"]) >= 0) and b["P"].min() >= 0 and b["P"].max() <= 1
    assert ((b["S"] == 0).sum(axis=1) + b["c"] == 30).all()
    V = card_values("box")["box"]
    assert V["end"] >= 25 and 0.4 < V["k_fit"] < 0.6, V
    tb = np.arange(len(b["c"])) / 30.0
    assert np.abs(b["c"] / 30.0 - abc_c(tb, V["k_fit"])).max() < 0.15             # 盒子的 c(t) 貼著質量作用的閉式

    # ---- 剛性
    D = stiff_table()
    _ok(D["factor"], (0.5, -0.5, -0.95, -1.0, -1.05, -1.5), 1e-12)
    _ok(near_one(lambda t, x: -50.0 * (x - math.cos(t)), 0.0, 0.0, 1.3), stiff_exact(1.3), 1e-8)
    assert D["end"][0] < 1e-3 and D["end"][1] < 1e-3 and D["end"][2] < 0.1      # 穩定：暫態的誤差消失
    assert D["end"][3] > 0.5 and D["end"][4] > 5.0 and D["max"][5] > 1e6       # h = 0.04 不衰減；0.041 開始放大；0.05 爆掉
    t1, x1 = stiff_euler(0.05)
    assert np.abs(x1).max() > 1e7
    t3, x3 = stiff_euler(0.04)                                                   # 正好在邊界：抖動不衰減也不放大
    e3 = np.abs(x3 - stiff_exact(t3))
    assert e3[-1] > 0.5 and e3[10] > 0.5
    t4, x4 = stiff_euler(0.039)
    assert np.abs(x4 - stiff_exact(t4))[-1] < 0.1

    # ---- 例 2.11（書上錯誤 3）
    I = sp.dsolve(10 * fI(t_).diff(t_) + 2 * fI(t_) - 50 * sp.sin(t_), fI(t_), ics={fI(0): 0}).rhs
    want = sp.Rational(25, 26) * sp.sin(t_) - sp.Rational(125, 26) * sp.cos(t_) + sp.Rational(125, 26) * sp.exp(-t_ / 5)
    assert sp.simplify(I - want) == 0
    pf = sp.apart(25 / ((5 * s_ + 1) * (s_ ** 2 + 1)), s_)
    assert sp.simplify(pf - (sp.Rational(25, 26) / (s_ ** 2 + 1) - sp.Rational(125, 26) * s_ / (s_ ** 2 + 1) + sp.Rational(125, 26) / (s_ + sp.Rational(1, 5)))) == 0
    Ib = sp.laplace_transform(want, t_, s_, noconds=True)
    assert sp.simplify(Ib - 25 / ((5 * s_ + 1) * (s_ ** 2 + 1))) == 0
    _ok(near_one(lambda t, i: (50.0 * math.sin(t) - 2.0 * i) / 10.0, 0.0, 0.0, 9.0), ex11_I(9.0), 1e-8)
    V = card_values("ex11")["ex11"]
    _ok((V["amp"], V["lag"], V["trans"], V["I0_book"], V["I0"]), (4.903, 78.69, 4.808, -5.80, 0.0), 5e-3)
    tt = np.linspace(0, 40, 4001)
    _ok(np.abs(ex11_steady(tt)).max(), V["amp"], 1e-3)
    _ok(cumint(tt, np.cos(tt))[-1], math.sin(40.0), 1e-5)

    # ---- 例 2.12
    I = sp.dsolve(fI(t_).diff(t_, 2) + 5 * fI(t_).diff(t_) + 6 * fI(t_) - 10 * sp.sin(t_), fI(t_), ics={fI(0): 0, fI(t_).diff(t_).subs(t_, 0): 0}).rhs
    want = 2 * sp.exp(-2 * t_) - sp.exp(-3 * t_) + sp.sin(t_) - sp.cos(t_)
    assert sp.simplify(I - want) == 0
    assert sorted(sp.roots(s_ ** 2 + 5 * s_ + 6, s_)) == [-3, -2]
    i2, v2 = integrate2(lambda t, i, v: 10.0 * math.sin(t) - 5.0 * v - 6.0 * i, np.linspace(0, 6, 3001), 0.0, 0.0)
    _ok(i2[-1], ex12_I(6.0), 1e-7)
    _ok(card_values("ex12")["ex12"]["amp"], np.abs(ex12_steady(tt)).max(), 1e-3)

    # ---- 憶阻器
    C = card_values("mem")["mem"]
    for T_ in C["Ts"]:
        m = memristor(T_)
        _ok(m["w"][-1], m["w"][0], 1e-9)                                         # 嚴格週期
        _ok(m["i"][[0, 1000, 2000, 3000, 4000]][[0, 2, 4]], 0.0, 1e-13)           # v = 0 ⇒ i = 0
        k = 1000
        _ok(mem_flux(m["w"][k]), T_ / (2 * math.pi) * (1 - math.cos(2 * math.pi * m["t"][k] / T_)), 1e-7)    # 分離變數的閉式 vs RK4
        s = solve_ivp(lambda u, y: [(1 - (2 * y[0] - 1) ** 20) * math.sin(2 * math.pi * u / T_) / (70 - 69 * y[0])], (0, T_ / 2), [0.5], method="DOP853", rtol=1e-11, atol=1e-13)
        _ok(s.y[0, -1], m["w"].max(), 1e-8)
        v_, i_ = m["v"], m["i"]
        h = 2000
        poly = 0.5 * np.abs(np.sum(v_[:h] * i_[1:h + 1] - v_[1:h + 1] * i_[:h]))   # 鞋帶公式（第二種面積）
        _ok(poly, C[T_]["lobe"], 1e-6)
        _ok(C[T_]["signed"], 0.0, 1e-9)                                           # 兩瓣方向相反
        _ok(C[T_]["total"], 2 * C[T_]["lobe"], 1e-9)
    assert C[20.0]["total"] > C[10.0]["total"] > C[5.0]["total"] > 0

    # ---- 例 2.13（書上錯誤 4）
    assert not sp.Poly(x_ ** 2, x_).is_linear and sp.diff(x_ ** 2, x_, 2) != 0
    _ok(near_one(lambda t, x: x, 0.0, 1.0, 1.0), math.e, 1e-9)
    _ok(near_one(lambda t, x: x * x, 0.0, 1.0, 0.9), 10.0, 1e-7)
    _ok(blowup(1.0)["t_star"], 1.0, 0)
    u = sp.symbols("u", positive=True)                                           # d/dt (2t/3)^{3/2} = x^{1/3}，C 平移
    assert sp.simplify(sp.diff((2 * u / 3) ** sp.Rational(3, 2), u) - ((2 * u / 3) ** sp.Rational(3, 2)) ** sp.Rational(1, 3)) == 0
    for c in (0.0, 0.7, 2.0):
        _ok(cbrt_family(c, c - 0.5), 0.0, 0)
        _ok(near_one(lambda t, x: x ** (1 / 3), c + 0.5, float(cbrt_family(c, c + 0.5)), c + 2.0), cbrt_family(c, c + 2.0), 1e-8)
    assert cbrt_family(0.0, 1.0) != cbrt_family(0.7, 1.0)                         # 同一個 x(0) = 0、不同的解
    C_x1 = 1.0 - 1.5                                                              # x(1) = 1 ⇒ (2(1−C)/3)^{3/2} = 1
    _ok(C_x1, -0.5, 0)
    _ok(cbrt_family(C_x1, 1.0), 1.0, 1e-12)
    _ok(cbrt_family(C_x1, 0.0), (1.0 / 3.0) ** 1.5, 1e-12)                       # t = 0 還是正的
    _ok(cbrt_family(C_x1, -0.5), 0.0, 0)                                         # t = −½ 才碰到 x = 0：定理保證 (−½, ∞)，再往左只能接 x ≡ 0，其實處處唯一
    _ok(near_one(lambda t, x: x ** (1 / 3), 1.0, 1.0, 0.0), (1.0 / 3.0) ** 1.5, 1e-8)
    V = lipschitz_table()
    _ok(np.array(V["ratio"]) / np.array((1e2, 1e4, 1e6)), 1.0, 1e-9)

    # ---- 例 2.14、2.15、線性穩定性
    P = card_values("ex14", "ex15")
    assert [(d["kind"]) for d in P["ex14"]["c"]] == ["stable", "unstable"]
    _ok([d["fp"] for d in P["ex14"]["c"]], (-2, 2), 1e-8)
    assert P["ex14"]["a"][0]["kind"] == "unstable" and P["ex14"]["b"][0]["kind"] == "stable"
    assert P["ex15"]["a"][0]["kind"] == "unstable" and P["ex15"]["a"][1]["kind"] == "stable"
    for n in range(-3, 4):
        _ok(_fp(EX15["a"], n * math.pi), (-1) ** n, 1e-8)
    assert P["ex15"]["b"][0]["kind"] == "semistable" and abs(P["ex15"]["b"][0]["fp"]) < 1e-9
    assert sp.diff(x_ ** 2, x_, 2) == 2
    assert P["ex15"]["c"][0]["kind"] == "stable"
    _ok(P["ex15"]["c"][0]["fp"], -1.0, 1e-8)
    for x0 in (0.3, -0.7, -1.5, 1.2):
        t1 = 0.5 if x0 > 1 else 1.2
        _ok(near_one(lambda t, x: x * x - 1.0, 0.0, x0, t1), ex14c_tanh(t1, x0), 1e-8)
    tt = np.array([3.0, 5.0])
    xi = ex14c_tanh(tt, 0.3) + 1.0
    _ok(np.log(xi[0] / xi[1]) / 2.0, 2.0, 3e-3)                                  # ξ ~ e^{−2t}
    x = np.linspace(-2, 2, 4001)
    _ok(potential(EX14["c"], x), x - x ** 3 / 3, 1e-6)
    _ok(potential(EX15["a"], x), np.cos(x) - 1.0, 1e-6)
    _ok(potential(EX15["c"], x), np.exp(-x) + x - 1.0, 1e-6)
    W = potential(EX14["c"], x)
    _ok(W[np.argmin(np.abs(x + 1))], -2.0 / 3.0, 1e-6)                           # 山谷（穩定）
    _ok(W[np.argmin(np.abs(x - 1))], 2.0 / 3.0, 1e-6)                            # 山頂（不穩定）

    # ---- 習題
    e = exer10()
    x0_i = near_one(lambda t, x: x ** 4, 0.0, 1.0, 0.3)
    _ok(x0_i, e["i"]["x"](0.3), 1e-7)
    _ok(near_one(lambda t, x: (x * x - 1) / 2, 0.0, 2.0, 1.0), e["ii"]["x"](1.0), 1e-8)
    _ok(near_one(lambda t, x: x * (x - 2), 0.0, 3.0, 0.5), e["iii"]["x"](0.5), 1e-8)
    _ok(near_one(lambda t, x: 2 * x ** 0.5, 1.0, 4.0, 3.0), e["b"](3.0, 1.0, 4.0), 1e-8)
    _ok((e["i"]["t_star"], e["ii"]["t_star"], e["iii"]["t_star"]), (1 / 3, 1.09861, 0.54931), 1e-5)
    Q = exer_table()
    _ok(Q["e2"] / 1e6, 8.03, 0.005)
    _ok(near_one(lambda t, a: -1.5e-7 * a, 0.0, 1.0, Q["e2"]), 0.3, 1e-8)
    _ok(Q["e4a"], 0.733, 5e-4)
    _ok(near_one(lambda t, i: 50.0 * math.sin(t) - 5.0 * i, 0.0, 0.0, 0.2), Q["e4a"], 1e-9)
    _ok(near_one(lambda t, q: 100.0 * (5 + t) - 2.0 * (5 + t) * q, 0.0, 0.0, 0.6), Q["e4b"](0.6), 1e-8)
    _ok(Q["e5a"], 1.18, 0.005)
    b_ = math.log(2.0 / 7.0)                                                     # T − 68：7 → 2 用一小時
    _ok(near_one(lambda t, T: b_ * (T - 68.0), 0.0, 98.6, Q["e5a"]), 75.0, 1e-7)
    aa = {0: sp.Integer(1), 1: sp.Integer(0), 2: sp.Integer(0)}                  # 習題 2.6 Airy：a_{k+2} = a_{k−1}/((k+2)(k+1))
    for k in range(1, 8):
        aa[k + 2] = aa[k - 1] / ((k + 2) * (k + 1))
    assert aa[3] == sp.Rational(1, 6) and aa[6] == sp.Rational(1, 180) and aa[9] == sp.Rational(1, 12960)   # (2·3)、(2·3)(5·6)、(2·3)(5·6)(8·9)
    al, be = 0.7, 0.4
    sA = solve_ivp(lambda t, y: [-al * y[0], al * y[0] - be * y[1], be * y[1]], (0, 5), [1, 0, 0], method="DOP853", rtol=1e-11, atol=1e-13)
    _ok(sA.y[2, -1], Q["e7"](5.0, al, be), 1e-9)
    m1, v1, V1 = 2.0, 1.0, 5.0
    sB = solve_ivp(lambda t, y: [m1 / V1 - v1 / V1 * y[0], v1 / V1 * (y[0] - y[1])], (0, 7), [0, 0], method="DOP853", rtol=1e-11, atol=1e-13)
    _ok(V1 * sB.y[1, -1], Q["e8"](7.0, m1, v1, V1), 1e-8)
    a1, b1, c1 = 0.5, 0.3, 0.2
    sC = solve_ivp(lambda t, y: [-a1 * y[0] + b1 * y[1], a1 * y[0] - (b1 + c1) * y[1], c1 * y[1]], (0, 9), [1, 0, 0], method="DOP853", rtol=1e-11, atol=1e-13)
    _ok(sC.y[2, -1], Q["e9"](9.0, a1, b1, c1), 1e-8)
    _ok(Q["e9"](400.0, a1, b1, c1), 1.0, 1e-6)                                   # 全部死光：解答的「不實際」
    # 習題 2.1 的解答
    _ok(near_one(lambda t, y: -y * t / (t * t + y * y), 1.0, 1.0, 2.0) ** 4 / 4 + 4 * near_one(lambda t, y: -y * t / (t * t + y * y), 1.0, 1.0, 2.0) ** 2 / 2, 0.75, 1e-7)
    _ok(near_one(lambda t, y: y * y / t, 1.0, 0.5, 2.0), 1.0 / (2.0 - math.log(2.0)), 1e-8)

    txt = verify_book_text()
    print("ds_ode 全部驗證通過" + ("" if txt else "（ref\\md 不在，略過書上文字的檢查）"))


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    check()
