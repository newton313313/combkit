# 由 combkit/tools/sync_from_tong_kinetic.py 從 tong_kinetic 專案的 codes/utils/kin_boltz.py 複製；請改 tong_kinetic 那份再同步。
"""
kin_boltz.py —— Tong《Kinetic Theory》第 2 章前半（§2.1–2.3：Liouville、BBGKY、Boltzmann 方程、H 定理）的數學（純 Python，不 import manim）。

主例：300 K、1 atm 的氬（單原子）`AR`；第 1 章的氮氣當對照（`kin_bump.N2`）。τ 沿用第 1 章 τ = l/sqrt(<v_rel^2>)。

尺度（§2.1.1、§2.2.3）
    AR                                dict：T, P, m, d
    summary_a()                       dict：n、l、l/d、<v>、v_rms、v_rel、tau、每秒碰撞數、tau_coll = d/v_rel、tau/tau_coll、nd^3、
                                      1 cm^3 的 N 與相空間維數 6N、每 cm^3 每秒碰撞數、10 m/s 的風 u/v_rms、截面 pi d^2；以及氮氣的 nd^3、tau_coll
    fn_norm(N, n)                     f_n 的歸一 N!/(N-n)!
Liouville（§2.1）
    square(center, side, n)           正方形邊界的 n 個點（逆時針）
    blob_frames(system, center, side, npts, ts, gamma=0.5)
                                      一團點在各時刻的位置（lru_cache；ts 給 tuple）；PENDULUM_DEMO = 中心 (0, 1.75)、邊長 0.5、4000 點、t = 6
    flow(system, pts, t, gamma=0.5)   把點群沿相流推 t：'harmonic'（q'=p, p'=-q，解析旋轉）、'pendulum'（p'=-sin q）、'damped'（p'=-q-gamma p）
    shoelace_area(pts)                多邊形面積
    jacobian_det(system, x0, t, gamma=0.5)
                                      變分方程積出的 det(∂x(t)/∂x0)（第二法：守恆系統 = 1，阻尼 = e^{-gamma t}）
    divergence(system, gamma=0.5)     相空間速度場的散度（0 或 -gamma）
碰撞運動學與細節平衡（§2.2）
    elastic_collision(v1, v2, nhat)   等質量彈性碰撞（沿 nhat 交換法向分量）
    invariants(v1, v2, w1, w2)        (粒子數, 動量, 能量) 碰撞前後的差（應全為 0）
    db_ratio(logf, v1, v2, w1, w2)    f(w1)f(w2) / f(v1)f(v2)；logf 是 log f 的函數。細節平衡 ⇔ 對所有碰撞 = 1
    DB_EXAMPLE                        二維碰撞 (1,0)+(0,0) → (1/2,1/2)+(1/2,-1/2)
硬球散射（§2.2.3）
    b_of_theta(theta, R)              點粒子打半徑 R 的硬球：b = R cos(theta/2)（R = d/2）
    dsigma_domega(R)                  R^2/4（與角度無關）；第二法 dsigma_numeric（|d(b^2)/d cos theta|/2 的數值微分）
    scatter_mc(n, R=1, seed=0)        均勻撞擊參數 → cos(theta) 樣本（應均勻分佈在 [-1,1]）
Broadwell 四速度模型（K203、K206；速度 ±x、±y，碰撞 (+x,-x) ↔ (+y,-y)）
    broadwell_rate(n, k=1)            (dn_{+x}, dn_{-x}, dn_{+y}, dn_{-y})/dt
    broadwell_exact(a0, t, k=1)       均勻、對稱初值 n_{±x}=a0、n_{±y}=1-a0：a - b = (2a0-1) e^{-2kt} → (a, b)
    broadwell_ode(a0, ts, k=1)        第二法：solve_ivp
    H_broadwell(a, b)                 H = 2a ln a + 2b ln b（平衡 -2 ln 2）
H 定理：二維硬球（kin_bump.HardDisks，初速全部 = 1；Sage 未對照）
    md_relax(n_seeds=20, tmax=3.0, dt=0.05)
                                      dict：t、kurt（<v^4>/<v^2>^2：1.033 → 2N/(N+1) = 1.961；N 無窮大時 2）、H（粗粒化 H，速率分格 0.1）、H_eq、H_eq_cg
    H_coarse(speeds, dv=0.1, vmax=4)  二維、各向同性：H = Σ p_k ln(p_k / (2 pi v_k dv))
Loschmidt 反演（K207）
    md_reverse(tstar, seed=1, dt=0.05, record=True)
                                      跑到 tstar、把速度全部反過來、再跑 tstar（t* = 1 回得去，誤差 1e-7；t* = 2 回不去：混沌放大捨入誤差）。dict：t（0…2t*）、kurt、H、err（回到起點的最大位置誤差，最小映像）、
                                      fwd / bwd（HardDisks 物件；record 時可 positions_at，前半 t、後半 t - tstar）
Kac 環（K207；Sage 未對照，第二法：分子混沌 (1-2 mu)^t 與週期 N）
    kac_ring(N=500, m=50, steps=1000, seed=0, reverse_at=None)
                                      回傳 Delta(t) = (白 - 黑)/N（起始全白）、記號位置；reverse_at 給定時那一步之後倒著轉
    kac_stosszahl(mu, t)              (1 - 2 mu)^t

check()：每個數字至少兩種算法；讀 codes/sage_check/kin_boltz_sage.json 與 SageMath 對照。
"""
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

try:
    from . import kin_bump as KB_                                  # combkit 套件
except ImportError:                                                # tong_kinetic：utils 套件或直接執行
    try:
        from utils import kin_bump as KB_
    except ImportError:
        import kin_bump as KB_

KB = KB_.KB
AR = {"T": 300.0, "P": KB_.ATM, "m": 39.948 * KB_.AMU, "d": 3.40e-10}
DB_EXAMPLE = (np.array([1.0, 0.0]), np.array([0.0, 0.0]), np.array([0.5, 0.5]), np.array([0.5, -0.5]))


# ---------------------------------------------------------------- 尺度
def _gas_numbers(g):
    T, P, m, d = g["T"], g["P"], g["m"], g["d"]
    n = KB_.number_density(P, T)
    l = KB_.mean_free_path(n, d)
    vrel = KB_.rel_speed_rms(T, m)
    tau = l / vrel
    return n, l, vrel, tau, d / vrel


def summary_a():
    T, m, d = AR["T"], AR["m"], AR["d"]
    n, l, vrel, tau, tcoll = _gas_numbers(AR)
    N2 = dict(KB_.N2)
    n2, l2, vrel2, tau2, tcoll2 = _gas_numbers(N2)
    Ncm3 = n * 1e-6
    return {"n": n, "l": l, "l_over_d": l / d, "vbar": KB_.mean_speed(T, m), "vrms": KB_.rms_speed(T, m), "vrel": vrel,
            "tau": tau, "coll_per_s": 1 / tau, "tau_coll": tcoll, "tau_ratio": tau / tcoll, "nd3": n * d ** 3,
            "N_cm3": Ncm3, "dims_cm3": 6 * Ncm3, "coll_cm3_s": n / (2 * tau) * 1e-6, "wind_ratio": 10.0 / KB_.rms_speed(T, m),
            "sigma_T": math.pi * d * d, "nd3_N2": n2 * N2["d"] ** 3, "tau_coll_N2": tcoll2}


def fn_norm(N, n):
    return math.factorial(N) // math.factorial(N - n)


# ---------------------------------------------------------------- Liouville
def square(center=(0.0, 0.0), side=0.5, n=400):
    c = np.asarray(center, float)
    s = side / 2
    corners = np.array([[-s, -s], [s, -s], [s, s], [-s, s], [-s, -s]]) + c
    k = n // 4
    pts = [corners[i] + (corners[i + 1] - corners[i]) * u for i in range(4) for u in np.linspace(0, 1, k, endpoint=False)]
    return np.array(pts)


def _rhs(system, gamma):
    if system == "harmonic":
        return lambda t, y: np.concatenate([y[1::2], -y[0::2]]).reshape(2, -1).T.ravel()
    if system == "pendulum":
        return lambda t, y: np.column_stack([y[1::2], -np.sin(y[0::2])]).ravel()
    if system == "damped":
        return lambda t, y: np.column_stack([y[1::2], -y[0::2] - gamma * y[1::2]]).ravel()
    raise ValueError(system)


def flow(system, pts, t, gamma=0.5):
    pts = np.asarray(pts, float)
    if t == 0:
        return pts.copy()
    if system == "harmonic":
        c, s = math.cos(t), math.sin(t)
        return np.column_stack([c * pts[:, 0] + s * pts[:, 1], -s * pts[:, 0] + c * pts[:, 1]])
    sol = solve_ivp(_rhs(system, gamma), (0, t), pts.ravel(), rtol=1e-10, atol=1e-12, method="DOP853")
    return sol.y[:, -1].reshape(-1, 2)


@lru_cache(maxsize=None)
def blob_frames(system, center, side, npts, ts, gamma=0.5):
    """一團點（正方形邊界 npts 點）在各時刻 ts（tuple）的位置：list of (npts, 2)。畫動畫用，一次積分。"""
    pts = square(center, side, npts)
    if system == "harmonic":
        return [flow("harmonic", pts, t) for t in ts]
    sol = solve_ivp(_rhs(system, gamma), (0, max(ts)), pts.ravel(), t_eval=list(ts), rtol=1e-10, atol=1e-12, method="DOP853")
    return [sol.y[:, k].reshape(-1, 2) for k in range(len(ts))]


def shoelace_area(pts):
    x, y = pts[:, 0], pts[:, 1]
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def divergence(system, gamma=0.5):
    return -gamma if system == "damped" else 0.0


def jacobian_det(system, x0, t, gamma=0.5):
    def rhs(_, y):
        q, p, a, b, c, d = y
        if system == "harmonic":
            dq, dp, J = p, -q, np.array([[0, 1], [-1, 0]])
        elif system == "pendulum":
            dq, dp, J = p, -math.sin(q), np.array([[0, 1], [-math.cos(q), 0]])
        else:
            dq, dp, J = p, -q - gamma * p, np.array([[0, 1], [-1, -gamma]])
        M = np.array([[a, b], [c, d]])
        dM = J @ M
        return [dq, dp, *dM.ravel()]
    sol = solve_ivp(rhs, (0, t), [x0[0], x0[1], 1, 0, 0, 1], rtol=1e-11, atol=1e-12, method="DOP853")
    a, b, c, d = sol.y[2:, -1]
    return a * d - b * c


# ---------------------------------------------------------------- 碰撞與細節平衡
def elastic_collision(v1, v2, nhat):
    nhat = np.asarray(nhat, float) / np.linalg.norm(nhat)
    dv = np.dot(np.asarray(v2) - np.asarray(v1), nhat)
    return np.asarray(v1) + dv * nhat, np.asarray(v2) - dv * nhat


def invariants(v1, v2, w1, w2):
    v1, v2, w1, w2 = map(lambda a: np.asarray(a, float), (v1, v2, w1, w2))
    return (0.0, float(np.max(np.abs(w1 + w2 - v1 - v2))),
            float(0.5 * (w1 @ w1 + w2 @ w2) - 0.5 * (v1 @ v1 + v2 @ v2)))


def db_ratio(logf, v1, v2, w1, w2):
    return math.exp(logf(np.asarray(w1)) + logf(np.asarray(w2)) - logf(np.asarray(v1)) - logf(np.asarray(v2)))


# ---------------------------------------------------------------- 散射
def b_of_theta(theta, R=1.0):
    return R * np.cos(np.asarray(theta) / 2)


def dsigma_domega(R=1.0):
    return R * R / 4


def dsigma_numeric(theta, R=1.0, h=1e-6):
    """|d(b^2)/d cos(theta)| / 2，數值微分。"""
    c = math.cos(theta)
    b2 = lambda cc: (R * math.cos(math.acos(cc) / 2)) ** 2
    return abs(b2(c + h) - b2(c - h)) / (2 * h) / 2


def scatter_mc(n, R=1.0, seed=0):
    rng = np.random.default_rng(seed)
    b = R * np.sqrt(rng.uniform(0, 1, n))                          # 撞擊參數在半徑 R 的圓盤上均勻
    theta = 2 * np.arccos(b / R)
    return np.cos(theta)


# ---------------------------------------------------------------- Broadwell
def broadwell_rate(n, k=1.0):
    n1, n2, n3, n4 = n
    g = k * (n3 * n4 - n1 * n2)
    return np.array([g, g, -g, -g])


def broadwell_exact(a0, t, k=1.0):
    t = np.asarray(t, float)
    diff = (2 * a0 - 1) * np.exp(-2 * k * t)
    return (1 + diff) / 2, (1 - diff) / 2


def broadwell_ode(a0, ts, k=1.0):
    sol = solve_ivp(lambda t, y: broadwell_rate(y, k), (0, max(ts)), [a0, a0, 1 - a0, 1 - a0], t_eval=ts,
                    rtol=1e-12, atol=1e-14)
    return sol.y[0], sol.y[2]


def H_broadwell(a, b):
    return 2 * a * np.log(a) + 2 * b * np.log(b)


# ---------------------------------------------------------------- H 定理：二維硬球
def H_coarse(speeds, dv=0.1, vmax=4.0):
    edges = np.arange(0, vmax + 1e-12, dv)
    cnt, _ = np.histogram(speeds, bins=edges)
    p = cnt / cnt.sum()
    vc = (edges[1:] + edges[:-1]) / 2
    m = p > 0
    return float(np.sum(p[m] * np.log(p[m] / (2 * math.pi * vc[m] * dv))))


def _H_eq_cg(dv=0.1, vmax=4.0):
    edges = np.arange(0, vmax + 1e-12, dv)
    P = np.exp(-edges[:-1] ** 2) - np.exp(-edges[1:] ** 2)          # 二維 Maxwell（<v^2>=1）每格的機率
    vc = (edges[1:] + edges[:-1]) / 2
    return float(np.sum(P * np.log(P / (2 * math.pi * vc * dv))))


@lru_cache(maxsize=None)
def md_relax(n_seeds=20, tmax=3.0, dt=0.05):
    V = []
    for s in range(n_seeds):
        S = KB_.HardDisks(N=50, L=1.0, d=0.03, seed=100 + s).run(tmax, dt_grid=dt)
        V.append(S.grid_v)
    V = np.concatenate(V, axis=1)                                   # (時間, 粒子, 2)
    sp = np.linalg.norm(V, axis=2)
    v2 = np.mean(sp ** 2, axis=1)
    kurt = np.mean(sp ** 4, axis=1) / v2 ** 2
    H = np.array([H_coarse(row) for row in sp])
    t = np.arange(len(kurt)) * dt
    return {"t": t, "kurt": kurt, "H": H, "H_eq": -math.log(math.pi) - 1.0, "H_eq_cg": _H_eq_cg(), "n": sp.shape[1]}


# ---------------------------------------------------------------- Loschmidt 反演
@lru_cache(maxsize=None)
def md_reverse(tstar, seed=1, dt=0.05, record=True):
    fwd = KB_.HardDisks(N=50, L=1.0, d=0.03, seed=seed)
    x0 = fwd.x.copy()
    fwd.run(tstar, dt_grid=dt, record_events_until=tstar if record else None)
    bwd = KB_.HardDisks.__new__(KB_.HardDisks)
    bwd.__dict__.update({k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in fwd.__dict__.items()
                         if k in ("N", "L", "d", "x", "v", "iu", "ju")})
    bwd.v = -bwd.v
    bwd.t = 0.0
    bwd.xu = bwd.x.copy()
    bwd.run(tstar, dt_grid=dt, record_events_until=tstar if record else None)
    V = np.concatenate([fwd.grid_v, bwd.grid_v[1:]], axis=0)
    sp = np.linalg.norm(V, axis=2)
    kurt = np.mean(sp ** 4, axis=1) / np.mean(sp ** 2, axis=1) ** 2
    H = np.array([H_coarse(r) for r in sp])
    dx = bwd.x - x0
    dx -= np.round(dx)
    err = float(np.max(np.linalg.norm(dx, axis=1)))
    t = np.arange(len(kurt)) * dt
    return {"t": t, "kurt": kurt, "H": H, "err": err, "fwd": fwd, "bwd": bwd, "tstar": tstar}


# ---------------------------------------------------------------- Kac 環
def kac_ring(N=500, m=50, steps=1000, seed=0, reverse_at=None):
    rng = np.random.default_rng(seed)
    marks = np.zeros(N, bool)
    marks[rng.choice(N, m, replace=False)] = True                  # marks[i]：第 i 格與第 i+1 格之間的邊有記號
    color = np.ones(N, int)                                         # +1 白、-1 黑；color[j] 是第 j 格上的球
    out = [color.mean()]
    for t in range(steps):
        forward = reverse_at is None or t < reverse_at
        if forward:
            color = np.roll(np.where(marks, -color, color), 1)      # 球從 i 走到 i+1，跨過記號就變色
        else:
            back = np.roll(color, -1)                               # 球從 i+1 退回 i
            color = np.where(marks, -back, back)
        out.append(color.mean())
    return np.array(out), np.flatnonzero(marks)


def kac_stosszahl(mu, t):
    return (1 - 2 * mu) ** np.asarray(t, float)


# ---------------------------------------------------------------- 自我測試
def _sage_json():
    import json
    here = Path(__file__).resolve().parent
    for sj in (here.parent / "sage_check" / "kin_boltz_sage.json", here / "sage_check" / "kin_boltz_sage.json"):
        if sj.exists():
            return json.loads(sj.read_text(encoding="utf-8"))
    return None


def check(fast=False):
    S = summary_a()
    for key, target, fmt in [("n", "2.446e+25", ".3e"), ("l", "1.126e-07", ".3e"), ("vbar", "398.7", ".1f"),
                             ("tau", "1.84e-10", ".2e"), ("coll_per_s", "5.44e+09", ".2e"), ("tau_coll", "5.55e-13", ".2e"),
                             ("nd3", "9.61e-04", ".2e"), ("N_cm3", "2.446e+19", ".3e"), ("dims_cm3", "1.468e+20", ".3e"),
                             ("coll_cm3_s", "6.65e+28", ".2e"), ("wind_ratio", "0.0231", ".4f"), ("sigma_T", "3.63e-19", ".2e"),
                             ("nd3_N2", "1.24e-03", ".2e"), ("tau_coll_N2", "5.06e-13", ".2e")]:
        assert format(S[key], fmt) == target, (key, format(S[key], fmt))
    assert round(S["tau_ratio"]) == 331 and abs(S["tau_ratio"] - S["l_over_d"]) < 1e-9     # tau/tau_coll = l/d
    assert [fn_norm(3, k) for k in (1, 2, 3)] == [3, 6, 6]
    # Liouville：諧振子正方形面積不變；阻尼 e^{-gamma t}；單擺兩法
    sq = square((1.0, 0.0), 0.5, 400)
    assert abs(shoelace_area(sq) - 0.25) < 1e-12
    for t in (0.7, 2.0, 5.0):
        assert abs(shoelace_area(flow("harmonic", sq, t)) - 0.25) < 1e-12
    dam = shoelace_area(flow("damped", square((1.0, 0.0), 0.5, 400), 2.0))
    assert f"{0.25 * math.exp(-1.0):.5f}" == "0.09197" and abs(dam / (0.25 * math.exp(-1.0)) - 1) < 1e-6
    assert abs(jacobian_det("damped", (1.0, 0.0), 2.0) - math.exp(-1.0)) < 1e-8
    pend = PENDULUM_DEMO
    big = flow("pendulum", square(pend["center"], 0.5, pend["npts"]), pend["t"])
    assert abs(shoelace_area(big) - 0.25) < 2e-3, shoelace_area(big)
    for x0 in [(pend["center"][0] + 0.2, pend["center"][1] - 0.1), (pend["center"][0] - 0.25, pend["center"][1] + 0.25)]:
        assert abs(jacobian_det("pendulum", x0, pend["t"]) - 1) < 1e-7
    # 細節平衡：Maxwell = 1；e^{-v^4} 的反例 1.649；守恆
    v1, v2, w1, w2 = DB_EXAMPLE
    assert invariants(v1, v2, w1, w2) == (0.0, 0.0, 0.0)
    w1b, w2b = elastic_collision(v1, v2, [1, -1])
    assert np.allclose(w1b, w1) and np.allclose(w2b, w2)
    assert abs(db_ratio(lambda v: -v @ v, v1, v2, w1, w2) - 1) < 1e-15
    r4 = db_ratio(lambda v: -(v @ v) ** 2, v1, v2, w1, w2)
    assert f"{math.exp(-1):.4f}" == "0.3679" and f"{math.exp(-0.5):.4f}" == "0.6065" and f"{r4:.3f}" == "1.649"
    rng = np.random.default_rng(3)                                  # 隨機碰撞：log f = a + b·v + c v^2 永遠 = 1
    for _ in range(200):
        a, b = rng.normal(size=2), rng.normal(size=2)
        x, y = elastic_collision(a, b, rng.normal(size=2))
        assert abs(db_ratio(lambda v: 0.3 + v @ np.array([0.2, -0.7]) - 1.3 * (v @ v), a, b, x, y) - 1) < 1e-12
    # 散射：b = R cos(theta/2)；b = R/2 ⇒ 120°；d sigma/d Omega = R^2/4 兩法；蒙地卡羅 cos(theta) 均勻
    assert abs(math.degrees(2 * math.acos(0.5)) - 120) < 1e-12
    for th in (0.3, 1.2, 2.5):
        assert abs(dsigma_numeric(th) - dsigma_domega()) < 1e-6
    c = scatter_mc(10000, seed=0)
    h, _ = np.histogram(c, bins=10, range=(-1, 1))
    assert abs(c.mean()) < 0.02 and h.min() > 900 and h.max() < 1100
    assert abs(4 * math.pi * dsigma_domega(0.5) - math.pi * 0.25) < 1e-15    # sigma_T = pi R^2，R = d/2
    # Broadwell：精確解 vs ODE；H 的數字
    ts = np.array([0.0, 0.25, 0.5, 1.0])
    a, b = broadwell_exact(0.9, ts)
    ao, bo = broadwell_ode(0.9, ts)
    assert np.allclose(a, ao, atol=1e-10) and np.allclose(b, bo, atol=1e-10)
    Hs = [f"{x:.4f}" for x in H_broadwell(a, b)]
    assert Hs == ["-0.6502", "-1.1406", "-1.2984", "-1.3745"], Hs
    assert f"{-2 * math.log(2):.4f}" == "-1.3863" and f"{broadwell_rate([0.9, 0.9, 0.1, 0.1])[0]:.2f}" == "-0.80"
    assert f"{(math.log(2) - math.log(1)) * (2 - 1):.4f}" == "0.6931"
    # Kac 環
    D, _ = kac_ring(500, 50, 1000, seed=0)
    assert abs(D[500] - 1) < 1e-15 and abs(D[1000] - 1) < 1e-15                  # 週期 N（記號數偶數）
    assert f"{kac_stosszahl(0.1, 10):.4f}" == "0.1074"
    assert abs(D[10] - kac_stosszahl(0.1, 10)) < 0.15
    Dr, _ = kac_ring(500, 50, 60, seed=0, reverse_at=30)
    assert abs(Dr[60] - 1) < 1e-15 and abs(Dr[30] - D[30]) < 1e-15                 # 倒轉 30 步回到全白
    # Sage
    sj = _sage_json()
    if sj:
        assert sj["div_hamilton"] == "0" and sj["div_damped"] == "-gamma" and sj["jac_harmonic"] == "1"
        assert sj["dsigma_point"] == "1/16*d^2" and sj["sigma_point"] == "1/4*pi*d^2"
        assert sj["logf_invariant"] and sj["v4_ratio"] == "e^(1/2)"
        assert sj["broadwell_ok"] and abs(sj["H_eq"] + 2 * math.log(2)) < 1e-14
        assert [round(x, 10) for x in sj["H_vals"]] == [round(float(x), 10) for x in H_broadwell(a, b)]
        assert sj["fn_norm"] == [3, 6, 6]
        assert abs(sj["nd3_Ar"] / S["nd3"] - 1) < 1e-12 and abs(sj["tau_Ar"] / S["tau"] - 1) < 1e-12
    if fast:
        return True, bool(sj)
    # 二維硬球：H 下降、峰度 1 → 2（Sage 未對照；第二法：平衡值）
    R = md_relax()
    assert abs(R["kurt"][0] - 1) < 0.05 and abs(R["kurt"][-20:].mean() - 2 * 50 / 51) < 0.03    # 50 顆、能量固定：2N/(N+1)
    assert R["H"][0] > R["H"][10] > R["H"][-1] and abs(R["H"][-20:].mean() - R["H_eq_cg"]) < 0.06
    # 反演：t* = 1 成功、t* = 8 失敗
    ok, bad = md_reverse(1.0), md_reverse(2.0)
    assert ok["err"] < 1e-5 and bad["err"] > 0.1, (ok["err"], bad["err"])
    assert abs(ok["kurt"][-1] - ok["kurt"][0]) < 1e-5 and abs(bad["kurt"][-1] - bad["kurt"][0]) > 0.1
    return True, bool(sj)


PENDULUM_DEMO = {"center": (0.0, 1.75), "npts": 4000, "t": 6.0}     # 跨過分界線（p = 2cos(q/2)），拉成長 23 的細絲


if __name__ == "__main__":
    import sys
    import time
    sys.stdout.reconfigure(encoding="utf-8")
    t0 = time.time()
    ok, sage = check()
    R = md_relax()
    o1, o8 = md_reverse(1.0), md_reverse(2.0)
    print(f"硬球：kurt {R['kurt'][0]:.3f}→{R['kurt'][-20:].mean():.3f}，H {R['H'][0]:.3f}→{R['H'][-20:].mean():.3f}"
          f"（平衡 {R['H_eq_cg']:.3f}）；反演誤差 t*=1：{o1['err']:.1e}，t*=2：{o8['err']:.2f}（{time.time()-t0:.1f}s）")
    print("kin_boltz：第 2 章前半數學全部驗證通過" + ("（含 SageMath 對照）" if sage else "（Sage 未對照：找不到 kin_boltz_sage.json）"))
