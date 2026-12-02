"""
orbit_forms.py —— 多體舞蹈（orbitart）的數學：平面 n 體問題（G = 1）、8 字形編舞與 Šuvakov–Dmitrašinović 的週期三體軌道
（Newton 打靶法修正）、Lagrange 等邊解與 Euler 共線解（中心構形）、圓形限制三體問題（Lagrange 點、Jacobi 常數、
零速度曲線、馬蹄形與蝌蚪形軌道、Lyapunov 週期軌道族）、Kepler 軌道與速度圖（hodograph）、冪次力的玫瑰線、Pythagorean 三體問題。

    nbody(m, X0, V0, T, n_out, rtol)      積分（DOP853），回傳 t、X (n_out, n, 2)、V
    energy(m, X, V)、angmom(m, X, V)       守恆量
    FIG8                                   Chenciner–Montgomery 8 字形的初值（Simó 的數字）與週期
    suvakov_state(p1, p2)                  x₁ = (−1, 0)、x₂ = (1, 0)、x₃ = 0，v₁ = v₂ = (p₁, p₂)，v₃ = −2(p₁, p₂)
    refine_periodic(p1, p2, T)             Newton 打靶：調 (p₁, p₂, T) 使 T 之後回到初值（殘差最小平方）
    ZOO                                    Šuvakov–Dmitrašinović（2013）表上的名字與初值
    zoo_refined()                          修正後收斂的軌道（存在 data/orbit_zoo.json）
    lagrange_state(m, s, alpha)            等邊三角形的中心構形，速度 = alpha × 圓周運動的速度（alpha < 1：橢圓的同形解）
    euler_ratio(m)、euler_state(m, alpha)  共線中心構形：x₂ − x₁ = 1、x₃ − x₂ = λ 的 λ（五次方程的根）
    cr3bp_rhs(mu)、jacobi(mu, x, y, vx, vy)   圓形限制三體問題（旋轉座標，主星在 (−μ, 0)、(1 − μ, 0)）
    lagrange_points(mu)                    L1–L5（共線的三個用 brentq 求根）
    lyapunov_orbit(mu, x0, guess)          對 x 軸對稱的平面 Lyapunov 軌道：調 ẏ₀ 使第一次穿過 x 軸時 ẋ = 0
    lyapunov_family(mu, L, n, step)        沿著振幅延拓的軌道族
    kepler(e, a, n)、hodograph(e, a, n)    Kepler 橢圓（焦點在原點，GM = 1）與它的速度圖（圓）
    power_orbit(k, r0, vt, T)              中心力 F = −r^{k−1} r̂（位能 r^k / k；k = 0 是 log r）的軌道；apsidal(k) = π / √(k + 2)
    PYTHAG                                 Burrau 的 Pythagorean 問題：質量 3、4、5 在 3–4–5 直角三角形的頂點，靜止出發
    sage_input(path)、check()              核對（含讀 data/orbit_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（orbitart 的 12 張）
FIG8 = {"x1": (-0.97000436, 0.24308753), "v3": (-0.93240737, -0.86473146), "T": 6.32591398}
ZOO = (   # 名字、p1、p2、T（Šuvakov & Dmitrašinović, PRL 110, 114301 (2013) 的表）
    ("Figure-eight", 0.347111, 0.532728, 6.324449),
    ("Butterfly I", 0.306893, 0.125507, 6.235641),
    ("Butterfly II", 0.392955, 0.097579, 7.003707),
    ("Bumblebee", 0.184279, 0.587188, 63.534541),
    ("Moth I", 0.464445, 0.396060, 14.893911),
    ("Moth II", 0.439166, 0.452968, 28.670289),
    ("Butterfly III", 0.405916, 0.230163, 13.865763),
    ("Moth III", 0.383444, 0.377081, 25.840618),
    ("Goggles", 0.083300, 0.127889, 10.466818),
    ("Butterfly IV", 0.350112, 0.079339, 79.476020),
    ("Dragonfly", 0.080584, 0.588836, 21.270975),
    ("Yarn", 0.559064, 0.349192, 55.501762),
    ("Yin-yang I", 0.513938, 0.304736, 17.328370),
)
MASSES = (1.0, 2.0, 3.0)
ALPHAS = (1.0, 0.85, 0.7)
MU = 0.1                     # 零速度曲線、Hill 區域
MU_EM = 0.01215              # 地月：Lyapunov 軌道族
MU_J = 0.001                 # 馬蹄形與蝌蚪形
KEPLER_E = (0.0, 0.2, 0.4, 0.6, 0.75, 0.85, 0.92)
POWERS = (-1.0, 2.0, -0.5, 0.5, 1.0, 3.0)
PYTHAG = {"m": (3.0, 4.0, 5.0), "X": ((1.0, 3.0), (-2.0, -1.0), (1.0, -1.0)), "T": 70.0}


# ---------------------------------------------------------------- n 體
def nbody_rhs(m):
    m = np.asarray(m, float)
    n = len(m)

    def f(t, y):
        X = y[:2 * n].reshape(n, 2)
        D = X[None, :, :] - X[:, None, :]               # D[i, j] = x_j − x_i
        r3 = (np.sum(D * D, axis=2) + np.eye(n)) ** 1.5
        A = np.sum(m[None, :, None] * D / r3[:, :, None], axis=1)
        return np.r_[y[2 * n:], A.ravel()]
    return f


def nbody(m, X0, V0, T, n_out=2000, rtol=1e-12, atol=1e-12):
    n = len(m)
    y0 = np.r_[np.asarray(X0, float).ravel(), np.asarray(V0, float).ravel()]
    ts = np.linspace(0, T, n_out)
    sol = solve_ivp(nbody_rhs(m), (0, T), y0, method="DOP853", rtol=rtol, atol=atol, t_eval=ts)
    Y = sol.y.T
    return sol.t, Y[:, :2 * n].reshape(-1, n, 2), Y[:, 2 * n:].reshape(-1, n, 2)


def flow_end(m, y0, T, rtol=1e-12):
    sol = solve_ivp(nbody_rhs(m), (0, T), y0, method="DOP853", rtol=rtol, atol=rtol)
    return sol.y[:, -1]


def energy(m, X, V):
    m = np.asarray(m, float)
    K = 0.5 * np.sum(m[:, None] * V * V)
    U = 0.0
    for i in range(len(m)):
        for j in range(i + 1, len(m)):
            U -= m[i] * m[j] / np.linalg.norm(X[i] - X[j])
    return K + U


def angmom(m, X, V):
    return float(np.sum(np.asarray(m) * (X[:, 0] * V[:, 1] - X[:, 1] * V[:, 0])))


def fig8_state():
    x1 = np.array(FIG8["x1"])
    v3 = np.array(FIG8["v3"])
    X = np.array([x1, -x1, [0.0, 0.0]])
    V = np.array([-v3 / 2, -v3 / 2, v3])
    return X, V


def suvakov_state(p1, p2):
    X = np.array([[-1.0, 0.0], [1.0, 0.0], [0.0, 0.0]])
    V = np.array([[p1, p2], [p1, p2], [-2 * p1, -2 * p2]])
    return X, V


def _resid(p, rtol):
    p1, p2, T = p
    X, V = suvakov_state(p1, p2)
    y0 = np.r_[X.ravel(), V.ravel()]
    return flow_end((1, 1, 1), y0, T, rtol) - y0


def refine_periodic(p1, p2, T, it=12, tol=1e-10, rtol=1e-12):
    """Gauss–Newton（有限差分的 Jacobian，12 × 3）。回傳 (p1, p2, T, 最後的殘差範數)。"""
    p = np.array([p1, p2, T], float)
    r = _resid(p, rtol)
    for _ in range(it):
        if np.linalg.norm(r) < tol:
            break
        J = np.empty((12, 3))
        for k in range(3):
            h = 1e-7 * max(1.0, abs(p[k]))
            dp = p.copy()
            dp[k] += h
            J[:, k] = (_resid(dp, rtol) - r) / h
        step = np.linalg.lstsq(J, -r, rcond=None)[0]
        lam = 1.0
        while lam > 1e-3:
            pn = p + lam * step
            rn = _resid(pn, rtol)
            if np.linalg.norm(rn) < np.linalg.norm(r):
                p, r = pn, rn
                break
            lam /= 2
        else:
            break
    return float(p[0]), float(p[1]), float(p[2]), float(np.linalg.norm(r))


ZOO_FILE = DATA / "orbit_zoo.json"


def zoo_refined(compute=False):
    """{名字: (p1, p2, T, 殘差)}：ZOO 的初值經 refine_periodic 修正後收斂（殘差 < 1e-8）的。存在 data/orbit_zoo.json（算一次約半小時）。"""
    if ZOO_FILE.exists() and not compute:
        return {k: tuple(v) for k, v in json.loads(ZOO_FILE.read_text(encoding="utf-8")).items()}
    out = {}
    for name, p1, p2, T in ZOO:
        r = refine_periodic(p1, p2, T, it=15)
        if r[3] < 1e-8:
            out[name] = r
    ZOO_FILE.write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


# ---------------------------------------------------------------- 中心構形
def _com(m, X):
    m = np.asarray(m, float)
    return (m[:, None] * X).sum(0) / m.sum()


def circular_velocities(m, X):
    """中心構形 X 的剛體旋轉速度：加速度 a_i = −ω² (x_i − c)，速度 ω J (x_i − c)。"""
    f = nbody_rhs(m)
    n = len(m)
    A = f(0, np.r_[X.ravel(), np.zeros(2 * n)])[2 * n:].reshape(n, 2)
    c = _com(m, X)
    R = X - c
    w2 = -np.sum(A * R) / np.sum(R * R)
    w = math.sqrt(w2)
    return w * np.c_[-R[:, 1], R[:, 0]], w


def lagrange_state(m=MASSES, s=1.0, alpha=1.0):
    X = s * np.array([[0.0, 0.0], [1.0, 0.0], [0.5, math.sqrt(3) / 2]])
    X -= _com(m, X)
    V, w = circular_velocities(m, X)
    return X, alpha * V, w


def euler_ratio(m=MASSES):
    """x₁ = 0、x₂ = 1、x₃ = 1 + λ：(a₃ − a₁)/(x₃ − x₁) = (a₂ − a₁)/(x₂ − x₁)（加速度和到質心的距離成正比）。"""
    m1, m2, m3 = m

    def g(lam):
        x = np.array([0.0, 1.0, 1.0 + lam])
        a = np.array([m2 / 1 + m3 / (1 + lam) ** 2, -m1 / 1 + m3 / lam ** 2, -m1 / (1 + lam) ** 2 - m2 / lam ** 2])
        return (a[2] - a[0]) / (x[2] - x[0]) - (a[1] - a[0]) / (x[1] - x[0])
    return brentq(g, 1e-6, 1e6, xtol=1e-15, rtol=1e-15)


def euler_quintic(m=MASSES):
    """Moulton 的五次方程（第二種算法）：(m₁+m₂)λ⁵ + (3m₁+2m₂)λ⁴ + (3m₁+m₂)λ³ − (m₂+3m₃)λ² − (2m₂+3m₃)λ − (m₂+m₃) = 0。"""
    m1, m2, m3 = m
    c = [m1 + m2, 3 * m1 + 2 * m2, 3 * m1 + m2, -(m2 + 3 * m3), -(2 * m2 + 3 * m3), -(m2 + m3)]
    r = np.roots(c)
    r = r[np.abs(r.imag) < 1e-12].real
    return float(r[r > 0][0])


def euler_state(m=MASSES, alpha=1.0, s=1.0):
    lam = euler_ratio(m)
    X = s * np.array([[0.0, 0.0], [1.0, 0.0], [1.0 + lam, 0.0]])
    X -= _com(m, X)
    V, w = circular_velocities(m, X)
    return X, alpha * V, w


# ---------------------------------------------------------------- 圓形限制三體問題
def cr3bp_rhs(mu):
    def f(t, s):
        x, y, vx, vy = s
        r1 = math.hypot(x + mu, y)
        r2 = math.hypot(x - 1 + mu, y)
        ax = 2 * vy + x - (1 - mu) * (x + mu) / r1 ** 3 - mu * (x - 1 + mu) / r2 ** 3
        ay = -2 * vx + y - (1 - mu) * y / r1 ** 3 - mu * y / r2 ** 3
        return [vx, vy, ax, ay]
    return f


def omega(mu, x, y):
    r1 = np.hypot(x + mu, y)
    r2 = np.hypot(x - 1 + mu, y)
    return 0.5 * (x * x + y * y) + (1 - mu) / r1 + mu / r2


def jacobi(mu, x, y, vx=0.0, vy=0.0):
    return 2 * omega(mu, x, y) - (vx * vx + vy * vy)


def lagrange_points(mu):
    def ox(x):
        return x - (1 - mu) * (x + mu) / abs(x + mu) ** 3 - mu * (x - 1 + mu) / abs(x - 1 + mu) ** 3
    e = 1e-9
    L1 = brentq(ox, -mu + e, 1 - mu - e, xtol=1e-15)
    L2 = brentq(ox, 1 - mu + e, 3.0, xtol=1e-15)
    L3 = brentq(ox, -3.0, -mu - e, xtol=1e-15)
    return {"L1": (L1, 0.0), "L2": (L2, 0.0), "L3": (L3, 0.0),
            "L4": (0.5 - mu, math.sqrt(3) / 2), "L5": (0.5 - mu, -math.sqrt(3) / 2)}


def cr3bp(mu, s0, T, n_out=4000, rtol=1e-11, events=None):
    ts = np.linspace(0, T, n_out)
    return solve_ivp(cr3bp_rhs(mu), (0, T), s0, method="DOP853", rtol=rtol, atol=rtol, t_eval=ts, events=events)


def _half(mu, x0, vy0, rtol=1e-12):
    def cross(t, s):
        return s[1]
    cross.terminal, cross.direction = True, (-1 if vy0 > 0 else 1)
    sol = solve_ivp(cr3bp_rhs(mu), (0, 20), [x0, 0, 0, vy0], method="DOP853", rtol=rtol, atol=rtol, events=cross)
    tt = sol.t_events[0]
    tt = tt[tt > 1e-6]
    if not len(tt):
        return None
    # 第一次（t > 0）穿過 x 軸的狀態
    s = sol.y_events[0][np.argmax(sol.t_events[0] > 1e-6)]
    return float(tt[0]), s


def lyapunov_orbit(mu, x0, guess):
    """對 x 軸對稱：從 (x₀, 0) 以 (0, ẏ₀) 出發，第一次再穿過 x 軸時 ẋ = 0 → 週期 2t。回傳 (ẏ₀, 週期)。"""
    vy = guess
    for _ in range(40):
        h = _half(mu, x0, vy)
        if h is None:
            return None
        t, s = h
        if abs(s[2]) < 1e-11:
            return vy, 2 * t
        d = 1e-7
        h2 = _half(mu, x0, vy + d)
        if h2 is None:
            return None
        dv = (h2[1][2] - s[2]) / d
        vy -= s[2] / dv
    return None


def lyapunov_family(mu, L="L1", n=10, step=0.004, first=0.003):
    xL = lagrange_points(mu)[L][0]
    sgn = -1 if L == "L1" else 1                 # 從 L 點往月球那一邊起跳
    out = []
    guess = None
    for k in range(n):
        x0 = xL + sgn * (first + step * k)
        if guess is None:
            # 線性化的初值：|ẏ₀| ≈ 振幅的幾倍；兩個方向都試
            for g0 in (2.5 * (first) * 1, -2.5 * first, 8 * first, -8 * first):
                r = lyapunov_orbit(mu, x0, g0)
                if r is not None:
                    break
        else:
            r = lyapunov_orbit(mu, x0, guess)
        if r is None:
            break
        guess = r[0] * (1 + step / max(abs(x0 - xL), 1e-9))
        out.append((x0, r[0], r[1]))
    return out


# ---------------------------------------------------------------- Kepler 與冪次力
def kepler(e, a=1.0, n=600):
    E = np.linspace(0, 2 * math.pi, n)
    b = a * math.sqrt(1 - e * e)
    return np.c_[a * (np.cos(E) - e), b * np.sin(E)]


def hodograph(e, a=1.0, n=600):
    """GM = 1：速度向量的端點。圓心 (0, e/√p)、半徑 1/√p（p = a(1 − e²)）。"""
    nu = np.linspace(0, 2 * math.pi, n)
    p = a * (1 - e * e)
    return np.c_[-np.sin(nu), e + np.cos(nu)] / math.sqrt(p)


def kepler_numeric(e, a=1.0, n=2000):
    """數值積分一圈（第二種算法），從近日點出發。"""
    r0 = a * (1 - e)
    v0 = math.sqrt((1 + e) / (a * (1 - e)))
    T = 2 * math.pi * a ** 1.5

    def f(t, s):
        x, y, vx, vy = s
        r3 = (x * x + y * y) ** 1.5
        return [vx, vy, -x / r3, -y / r3]
    sol = solve_ivp(f, (0, T), [r0, 0, 0, v0], method="DOP853", rtol=1e-12, atol=1e-12, t_eval=np.linspace(0, T, n))
    return sol.y.T


def power_rhs(k):
    def f(t, s):
        x, y, vx, vy = s
        r = math.hypot(x, y)
        g = r ** (k - 2)                            # F = −r^{k−1} r̂ = −r^{k−2} (x, y)
        return [vx, vy, -g * x, -g * y]
    return f


def power_orbit(k, r0=1.0, vt=None, T=60.0, n_out=6000):
    """vt：初始切向速度（預設是圓軌道速度的 0.8 倍：r0^{k/2}）。"""
    vc = r0 ** (k / 2)
    vt = 0.8 * vc if vt is None else vt
    ts = np.linspace(0, T, n_out)
    sol = solve_ivp(power_rhs(k), (0, T), [r0, 0, 0, vt], method="DOP853", rtol=1e-11, atol=1e-11, t_eval=ts)
    return sol.y.T


def apsidal(k):
    return math.pi / math.sqrt(k + 2)


def apsidal_numeric(k, eps=1e-3):
    """近圓軌道（速度 = 圓軌道速度 × (1 + eps)）：從近心點到遠心點的轉角。"""
    vc = 1.0
    f = power_rhs(k)

    def rdot(t, s):
        return s[0] * s[2] + s[1] * s[3]
    rdot.terminal, rdot.direction = True, -1
    sol = solve_ivp(f, (0, 200), [1.0, 0, 0, vc * (1 + eps)], method="DOP853", rtol=1e-12, atol=1e-12, events=rdot)
    s = sol.y_events[0][0]
    return math.atan2(s[1], s[0]) % (2 * math.pi)


# ---------------------------------------------------------------- Pythagorean
def pythag(T=PYTHAG["T"], n_out=14000, rtol=1e-13):
    m = PYTHAG["m"]
    return nbody(m, PYTHAG["X"], np.zeros((3, 2)), T, n_out, rtol, rtol)


def binary_energy(m, X, V, i, j):
    mu = m[i] * m[j] / (m[i] + m[j])
    dv = V[i] - V[j]
    return 0.5 * mu * float(dv @ dv) - m[i] * m[j] / float(np.linalg.norm(X[i] - X[j]))


# ---------------------------------------------------------------- 核對
def sage_input(path):
    data = {"masses": [[1, 2, 3], [1, 1, 1], [3, 4, 5]], "mu": [[1, 10], [243, 20000], [1, 1000]]}
    Path(path).write_text(json.dumps(data), encoding="utf-8")


def _sage():
    p = DATA / "orbit_forms_sage.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def check():
    import time
    t0 = time.time()
    # 8 字形：一個週期後回到初值；能量、角動量守恆；三體在同一條曲線上（編舞：x₂(t) = x₁(t + T/3)）
    X, V = fig8_state()
    m3 = (1.0, 1.0, 1.0)
    t, Xs, Vs = nbody(m3, X, V, FIG8["T"], 3001)
    assert np.abs(Xs[-1] - X).max() < 1e-6 and np.abs(Vs[-1] - V).max() < 1e-6
    E0 = energy(m3, X, V)
    assert abs(energy(m3, Xs[1500], Vs[1500]) - E0) < 1e-10 and abs(angmom(m3, Xs[1500], Vs[1500])) < 1e-10
    assert np.abs(Xs[1000:2001, 1] - Xs[0:1001, 0]).max() < 1e-6 or np.abs(Xs[1000:2001, 0] - Xs[0:1001, 1]).max() < 1e-6 \
        or np.abs(Xs[1000:2001, 2] - Xs[0:1001, 0]).max() < 1e-6
    # Šuvakov 的 8 字形（另一種座標）修正後回到初值
    p1, p2, T, res = refine_periodic(*ZOO[0][1:])
    assert res < 1e-9 and abs(T - ZOO[0][3]) < 2e-3 and abs(p1 - ZOO[0][1]) < 1e-4, (p1, p2, T, res)
    # 存檔的週期軌道：每一條一個週期後都回到初值；和表上的初值差不到 0.001，週期差不到 0.005
    Z = zoo_refined()
    for name, p1_, p2_, T_ in ZOO:
        if name not in Z:
            continue
        q1, q2, TT, res_ = Z[name]
        assert res_ < 1e-8 and abs(q1 - p1_) < 1e-3 and abs(q2 - p2_) < 1e-3 and abs(TT - T_) < 5e-3, name
        X, V = suvakov_state(q1, q2)
        y0 = np.r_[X.ravel(), V.ravel()]
        assert np.abs(flow_end((1, 1, 1), y0, TT, 1e-12) - y0).max() < 1e-7, name
    # Lagrange 與 Euler：剛體旋轉時形狀不變
    for alpha in (1.0, 0.7):
        X, V, w = lagrange_state(MASSES, 1.0, alpha)
        t, Xs, Vs = nbody(MASSES, X, V, 2 * math.pi / w, 400)
        sides = np.array([[np.linalg.norm(x[i] - x[j]) for i, j in ((0, 1), (1, 2), (0, 2))] for x in Xs])
        assert np.abs(sides / sides[:, :1] - 1).max() < 1e-7
    lam = euler_ratio(MASSES)
    assert abs(lam - euler_quintic(MASSES)) < 1e-10
    X, V, w = euler_state(MASSES, 1.0)
    t, Xs, Vs = nbody(MASSES, X, V, 2 * math.pi / w, 400)
    assert np.abs(Xs[-1] - X).max() < 1e-7
    # 限制三體：Lagrange 點的梯度為 0；L4 的 Jacobi 常數 3 − μ(1 − μ)
    for mu in (MU, MU_EM, MU_J):
        Ls = lagrange_points(mu)
        for name, (x, y) in Ls.items():
            h = 1e-6
            gx = (omega(mu, x + h, y) - omega(mu, x - h, y)) / (2 * h)
            gy = (omega(mu, x, y + h) - omega(mu, x, y - h)) / (2 * h)
            assert abs(gx) < 1e-7 and abs(gy) < 1e-7, (mu, name)
        assert abs(jacobi(mu, *Ls["L4"]) - (3 - mu * (1 - mu))) < 1e-12
        C = [jacobi(mu, *Ls[k]) for k in ("L1", "L2", "L3", "L4")]
        assert C[0] > C[1] > C[2] > C[3]
    # Jacobi 常數沿軌道守恆
    sol = cr3bp(MU_J, [math.cos(1.2) - MU_J, math.sin(1.2), 0, 0], 300, 300)
    Cs = jacobi(MU_J, sol.y[0], sol.y[1], sol.y[2], sol.y[3])
    assert np.ptp(Cs) < 1e-8
    # Lyapunov 軌道：一個週期後回到初值
    fam = lyapunov_family(MU_EM, "L1", 3)
    assert len(fam) == 3
    for x0, vy0, T in fam:
        sol = solve_ivp(cr3bp_rhs(MU_EM), (0, T), [x0, 0, 0, vy0], method="DOP853", rtol=1e-12, atol=1e-12)
        assert np.abs(sol.y[:, -1] - [x0, 0, 0, vy0]).max() < 1e-6, (x0, sol.y[:, -1])
    # Kepler：速度圖是圓（Hamilton），數值積分的結果也在圓上
    for e in KEPLER_E:
        H = hodograph(e)
        p = 1 - e * e
        assert np.allclose(np.hypot(H[:, 0], H[:, 1] - e / math.sqrt(p)), 1 / math.sqrt(p))
        S = kepler_numeric(e)
        assert np.allclose(np.hypot(S[:, 2], S[:, 3] - e / math.sqrt(p)), 1 / math.sqrt(p), atol=1e-8)
        assert np.abs(S[-1] - S[0]).max() < 1e-6, (e, np.abs(S[-1] - S[0]).max())
    # 冪次力：近圓軌道的近心點—遠心點轉角 = π/√(k + 2)
    for k in POWERS:
        assert abs(apsidal_numeric(k, 1e-4) - apsidal(k)) < 2e-3, (k, apsidal_numeric(k, 1e-4), apsidal(k))
    S_ = _sage()
    if S_ is not None:
        for m, lam_s in zip(S_["masses"], S_["euler_lambda"]):
            assert abs(euler_ratio(m) - lam_s) < 1e-12, (m, lam_s)
        for (a, b), rec in zip(S_["mu"], S_["lagrange"]):
            mu = a / b
            Ls = lagrange_points(mu)
            for k in ("L1", "L2", "L3"):
                assert abs(Ls[k][0] - rec[k]) < 1e-12, (mu, k)
                assert abs(jacobi(mu, *Ls[k]) - rec["C" + k]) < 1e-11, (mu, k)
        assert abs(S_["routh"] - (1 - math.sqrt(23 / 27)) / 2) < 1e-15
    print(f"orbit_forms check: ok ({'Sage json ' + S_['sage'] if S_ else 'no Sage json'})  {time.time() - t0:.1f}s")


if __name__ == "__main__":
    check()
