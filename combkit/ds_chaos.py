# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_chaos.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_chaos.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 8 章 Three-Dimensional Autonomous Systems and Chaos 的數學
（純 Python＋numpy／scipy，不 import manim；sympy 只在 check() 裡用；numba 用來加速，沒有 numba 時同一份程式用純 Python 跑，慢約 100 倍，長計算請靠快取）。
式子、頁碼、參數來源與書上的錯誤見 ref\md\ch08_formulas.md（相對於 C:\mypython\manim\projects\lynch_ds）。
**場景不要在 play 或 updater 裡積分**：開頭呼叫 trajectory／blob 算好存成陣列（都不到 1 秒），或取 card_values。

三維模型 Model3
    m.key、m.zh、m.page、m.tex（三行 LaTeX，已避開 \! \; \:）、m.labels、m.box（畫 Space3D 用的 (xlim, ylim, zlim)）、m.params、m.eqs（dict 名稱 -> 平衡點）、m.h（RK4 步長）、m.kind（numba 的系統編號；None＝用 LSODA）
    m.fs(x, y, z) -> (ẋ, ẏ, ż)  純算術（可向量化，也可代 sympy 符號）；m.f(u) -> ndarray；m.jac(u) -> 3×3；m.eig(name) -> 平衡點的特徵值（實部由小到大）
    ex1()      例 8.1 式 (8.2)  ẋ = x、ẏ = y、ż = −z；ex1_flow(C, t)
    ex2()      例 8.2 式 (8.3)  標準形；ex2_flow(C, t)；EX2_M0（原矩陣）、EX2_P（變換 (x, y, z)ᵀ = P (x₁, y₁, z₁)ᵀ）
    ex3()      例 8.3 式 (8.4)；ex3_solution(t) -> (N,3)（x(0) = y(0) = z(0) = 0.8）；ex3_ellipse(n=240) -> (n,3)  極限橢圓（y = 0）
    ex4()      例 8.4；ex4_solution(t, C)；ex4_center(x, K) -> y：x < 0 時 Ke^{1/x}、x ≥ 0 時 0（書上錯誤 2 的中心流形族，K 任意）
    ex5()      例 8.5；ex5_solution(t, C) -> (N,3)；ex5_ws(x) = −x²/3、ex5_ws_xy(x, y)（W^S 是拋物柱面 z = −x²/3，y 任意；C₃ = −C₁²/3 的軌跡都在上面）
    ex6()      例 8.6 式 (8.5)；ex6_solution(t, r0, th0, z0) -> (N,3)
    ex7()      例 8.7；ex7_V(u, a=1, b=2, c=1)；ex8()  例 8.8；ex8_V(u)
    rossler(c, a=.2, b=.2)   式 (8.6)；lorenz(r, sigma=10, b=8/3)  式 (8.7)；chen(sigma=35, r=28, b=3)  式 (8.8)；chua(a=15, b=25.58, c=-5/7, d=-8/7)  式 (8.9)；bz3(e1, e2, q, C)  式 (8.11)（stiff，LSODA）
    chua_g(x, c=-5/7, d=-8/7)、chua_slope(x, c, d)    g(x) 與斜率；CHUA_08D = (b, c, d, 起點)：Program 08d 的 b = 15、c = −5/7、d = −8/7（程式沒有 −x 項：m₁ − 1 = c、m₀ − 1 = d）
    bz2(e1=.05, q=.01, C=1)  式 (8.12)：平面系統，回傳 ds_species.Model（m.fs(X, Z)、.eqs O、A、.kind；可給 DH.safe_orbit、PhasePlane）；bz2_A(q) 解 X² + qX − 2q = 0
    lorenz_C(r) -> (C₁, C₂)；lorenz_eig(r) -> dict(O=…, C=…)；lorenz_rO(sigma, b) = σ(σ+b+3)/(σ−b−1)；lorenz_node_focus() -> r（C 由節點變焦點）；lorenz_rH() -> r（同宿分岔：不穩定流形換邊）

積分
    trajectory(m, z0, t_end, n=4000, skip=0, h=None) -> (t, X)   X (n,3)，先積 skip 單位丟掉；RK4 固定步長（numba），取樣間隔是 h 的整數倍；m.kind 是 None 時用 LSODA。**場景與數字用同一支**
    pair(m, z0, dz, t_end, n=4000, h=None) -> (t, A, B)   差 dz 的兩條
    peaks(x, t=None)  局部最大值（拋物線內插）-> 高度；給 t 時回傳 (高度, 時刻)
    seq_period(pk, tol=1e-3, nmax=64) -> n 或 None   峰值序列的最小週期（None：nmax 以內不週期）
    clusters(pk, tol=5e-3) -> 排序後的群中心   峰值有幾種高度
    rossler_stats(c) -> dict(period, heights, T, exps, sum, div_mean, xmin, xmax, zmax, closure)  有快取（行程內）
    projection_crossings(X, step=4) -> list[(x, y, z₁, z₂)]   (x, y) 投影上自我交叉的點與兩層的 z（X 是一圈閉軌，例如 cycle_orbit(rossler(5.3))）
    cycle_orbit(m, T, skip=4000.0, n=1746, z0=(1,1,1)) -> (N,3)   穩定閉軌走一圈

Lyapunov
    lyapunov(m, z0=(1,1,1), T=None, h=None, trans=None, renorm=10) -> dict(exps, sum, div_mean, X0)   QR 法（連續的 Gram–Schmidt）；div_mean＝散度沿軌跡的平均（第二種驗證）
    benettin(m, z0, T, h=None, trans=500.0, d0=1e-8, renorm=20) -> λ₁    兩條軌跡反覆拉回（第三種）

一團點與地圖
    on_attractor(m, skip=2000.0, z0=(1,1,1)) -> (3,)   吸引子（或環）上的一點；**blob 的 center 要用這個**，否則前面的暫態會把週期系統的團也拉開
    blob(m, center, n=300, ts=None, radius=0.1, seed=3, h=None) -> (ts, P)   P (len(ts), n, 3)；center 附近一小球的點一起走（ts 是 h 的整數倍）；blob_size(P) -> (len(ts),)  每個時刻的外框最大邊長
    orbit_diagram(cs=None) -> dict(c, peak)  Rössler 峰值圖（x 的峰，共用 a = b = 0.2）：預設 c = 2.0…6.5 間隔 0.005，每欄 150 個峰，快取 orbit_diagram.npz；給 cs 時現算
    rossler_route() -> dict  §0 倍週期表：c、週期、λ₁
    lorenz_map(T=4000.0) -> dict(z0, z1, zmin, zmax, cusp=(z, z'), slope_left, slope_right, min_abs_left, min_abs_right)
    predict_table() -> dict(eps, mean, median, q25, q75, slope_per_efold, step_100, theory_100, n)   **吸引子上 500 個起點平均**（Lorenz r = 28，分開 > 5 的時間）；快取
    transient_life(r) -> dict(median, mean, censored, n)   r = 15…24：隨機 200 個起點，到平衡點 2 以內（之後不再離開）的時間；快取
    intermittent(r) -> dict(period, lam, bursts, gap)   習題 8.9：k = 2 比較（峰值左右交替），r = 166 週期；gap＝平均每幾個峰一次爆發
    chua_sweep(a) -> dict(xmin, xmax, zmax, heights, both, lam1, period)   Program 08d（b = 15）的一個 a；chua_route() 全表，快取
    bz_fractions() -> dict(period, period_fft, xmin, xmax, zmin, zmax, left, t_right, t_left, cycle, t)   例 8.9 一圈：left 是 X < 0.05 的時間比例，t_right、t_left 是快跳時間
    bz_spikes() -> dict(t, X, Y, Z, t_spike, T, Xmax, Ymax, Zmax)     式 (8.11) 圖 8.16

card_values(*parts)：V = D8.card_values("rossler")["rossler"]；part 名 ex1 … ex8、cross、rossler、route、sens、exps、blob、two、lorenz、rpath、map、predict、transient、intermittent、chen、chua、chua_route、bz、bz3
check()：`python utils/ds_chaos.py` 印出「ds_chaos 全部驗證通過」（少於 40 秒；第一次要編譯 numba，約多 20 秒，編譯結果存在 __pycache__）。
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

try:                                    # lynch_ds、combkit 都是套件
    from . import ds_species as SP
except ImportError:                     # 直接執行：python utils/ds_chaos.py
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import ds_species as SP  # type: ignore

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
ROSSLER, LORENZ, CHEN, CHUA = 0, 1, 2, 3


# ---------------------------------------------------------------- numba 核心（p 永遠是長度 4 的 float64 陣列）
@njit(cache=True)
def _f(k, x, y, z, p):
    if k == 0:
        return -y - z, x + p[0] * y, p[1] + x * z - p[2] * z
    if k == 1:
        return p[0] * (y - x), p[1] * x - y - x * z, x * y - p[2] * z
    if k == 2:
        return p[0] * (y - x), (p[1] - p[0]) * x + p[1] * y - x * z, x * y - p[2] * z
    g = p[2] * x + 0.5 * (p[3] - p[2]) * (abs(x + 1.0) - abs(x - 1.0))
    return p[0] * (y - x - g), x - y + z, -p[1] * y


@njit(cache=True)
def _jac(k, x, y, z, p, J):
    J[:] = 0.0
    if k == 0:
        J[0, 1] = -1.0
        J[0, 2] = -1.0
        J[1, 0] = 1.0
        J[1, 1] = p[0]
        J[2, 0] = z
        J[2, 2] = x - p[2]
    elif k == 1:
        J[0, 0] = -p[0]
        J[0, 1] = p[0]
        J[1, 0] = p[1] - z
        J[1, 1] = -1.0
        J[1, 2] = -x
        J[2, 0] = y
        J[2, 1] = x
        J[2, 2] = -p[2]
    elif k == 2:
        J[0, 0] = -p[0]
        J[0, 1] = p[0]
        J[1, 0] = p[1] - p[0] - z
        J[1, 1] = p[1]
        J[1, 2] = -x
        J[2, 0] = y
        J[2, 1] = x
        J[2, 2] = -p[2]
    else:
        m = p[3] if abs(x) < 1.0 else p[2]
        J[0, 0] = -p[0] * (1.0 + m)
        J[0, 1] = p[0]
        J[1, 0] = 1.0
        J[1, 1] = -1.0
        J[1, 2] = 1.0
        J[2, 1] = -p[1]


@njit(cache=True)
def _rk4(k, x, y, z, p, h):
    a1, b1, c1 = _f(k, x, y, z, p)
    a2, b2, c2 = _f(k, x + 0.5 * h * a1, y + 0.5 * h * b1, z + 0.5 * h * c1, p)
    a3, b3, c3 = _f(k, x + 0.5 * h * a2, y + 0.5 * h * b2, z + 0.5 * h * c2, p)
    a4, b4, c4 = _f(k, x + h * a3, y + h * b3, z + h * c3, p)
    s = h / 6.0
    return x + s * (a1 + 2.0 * a2 + 2.0 * a3 + a4), y + s * (b1 + 2.0 * b2 + 2.0 * b3 + b4), z + s * (c1 + 2.0 * c2 + 2.0 * c3 + c4)


@njit(cache=True)
def _traj(k, u0, p, h, n, every, nskip):
    x, y, z = float(u0[0]), float(u0[1]), float(u0[2])
    for _ in range(nskip):
        x, y, z = _rk4(k, x, y, z, p, h)
    out = np.empty((n, 3))
    for i in range(n):
        out[i, 0] = x
        out[i, 1] = y
        out[i, 2] = z
        for _ in range(every):
            x, y, z = _rk4(k, x, y, z, p, h)
    return out


@njit(cache=True)
def _peaks_stream(k, u0, p, h, nskip, n, col, maxpk):
    """積分 n 步，邊走邊抓第 col 個變數的峰（拋物線內插），不存軌跡。回傳 (高度, 時刻)。"""
    x, y, z = float(u0[0]), float(u0[1]), float(u0[2])
    for _ in range(nskip):
        x, y, z = _rk4(k, x, y, z, p, h)
    hts = np.empty(maxpk)
    tms = np.empty(maxpk)
    m = 0
    v0 = v1 = 0.0
    for i in range(n):
        x, y, z = _rk4(k, x, y, z, p, h)
        v2 = x if col == 0 else (y if col == 1 else z)
        if i >= 2 and v1 > v0 and v1 >= v2:
            d = v0 - 2.0 * v1 + v2
            if d != 0.0 and m < maxpk:
                hts[m] = v1 - (v0 - v2) ** 2 / (8.0 * d)
                tms[m] = (i - 1 + 0.5 * (v0 - v2) / d) * h
                m += 1
        v0, v1 = v1, v2
    return hts[:m], tms[:m]


@njit(cache=True)
def _mul(A, B, C):
    for i in range(3):
        for j in range(3):
            C[i, j] = A[i, 0] * B[0, j] + A[i, 1] * B[1, j] + A[i, 2] * B[2, j]


@njit(cache=True)
def _gs(Q, S):
    """Gram–Schmidt：Q 的三行正交化、S 累加 log 長度。"""
    for j in range(3):
        for i in range(j):
            d = Q[0, i] * Q[0, j] + Q[1, i] * Q[1, j] + Q[2, i] * Q[2, j]
            Q[0, j] -= d * Q[0, i]
            Q[1, j] -= d * Q[1, i]
            Q[2, j] -= d * Q[2, i]
        n = (Q[0, j] ** 2 + Q[1, j] ** 2 + Q[2, j] ** 2) ** 0.5
        S[j] += np.log(n)
        Q[0, j] /= n
        Q[1, j] /= n
        Q[2, j] /= n


@njit(cache=True)
def _lyap(k, u0, p, h, nskip, n, renorm):
    x, y, z = float(u0[0]), float(u0[1]), float(u0[2])
    for _ in range(nskip):
        x, y, z = _rk4(k, x, y, z, p, h)
    Q = np.eye(3)
    S = np.zeros(3)
    J = np.zeros((3, 3))
    K1, K2, K3, K4, W = [np.zeros((3, 3)) for _ in range(5)]
    tr = 0.0
    cnt = 0
    for i in range(n):
        a1, b1, c1 = _f(k, x, y, z, p)
        _jac(k, x, y, z, p, J)
        tr += J[0, 0] + J[1, 1] + J[2, 2]
        _mul(J, Q, K1)
        x2, y2, z2 = x + 0.5 * h * a1, y + 0.5 * h * b1, z + 0.5 * h * c1
        a2, b2, c2 = _f(k, x2, y2, z2, p)
        _jac(k, x2, y2, z2, p, J)
        W[:, :] = Q + 0.5 * h * K1
        _mul(J, W, K2)
        x3, y3, z3 = x + 0.5 * h * a2, y + 0.5 * h * b2, z + 0.5 * h * c2
        a3, b3, c3 = _f(k, x3, y3, z3, p)
        _jac(k, x3, y3, z3, p, J)
        W[:, :] = Q + 0.5 * h * K2
        _mul(J, W, K3)
        x4, y4, z4 = x + h * a3, y + h * b3, z + h * c3
        a4, b4, c4 = _f(k, x4, y4, z4, p)
        _jac(k, x4, y4, z4, p, J)
        W[:, :] = Q + h * K3
        _mul(J, W, K4)
        s = h / 6.0
        x += s * (a1 + 2.0 * a2 + 2.0 * a3 + a4)
        y += s * (b1 + 2.0 * b2 + 2.0 * b3 + b4)
        z += s * (c1 + 2.0 * c2 + 2.0 * c3 + c4)
        Q += s * (K1 + 2.0 * K2 + 2.0 * K3 + K4)
        if (i + 1) % renorm == 0:
            _gs(Q, S)
            cnt += 1
    return S / (cnt * renorm * h), tr / n


@njit(cache=True)
def _benettin(k, u0, p, h, nskip, n, d0, renorm):
    x, y, z = float(u0[0]), float(u0[1]), float(u0[2])
    for _ in range(nskip):
        x, y, z = _rk4(k, x, y, z, p, h)
    X, Y, Z = x + d0, y, z
    S = 0.0
    cnt = 0
    for i in range(n):
        x, y, z = _rk4(k, x, y, z, p, h)
        X, Y, Z = _rk4(k, X, Y, Z, p, h)
        if (i + 1) % renorm == 0:
            dx, dy, dz = X - x, Y - y, Z - z
            d = (dx * dx + dy * dy + dz * dz) ** 0.5
            S += np.log(d / d0)
            cnt += 1
            r = d0 / d
            X, Y, Z = x + r * dx, y + r * dy, z + r * dz
    return S / (cnt * renorm * h)


@njit(cache=True)
def _sep_times(k, U, du, p, h, nmax, thresh):
    m = U.shape[0]
    T = np.full(m, -1.0)
    th2 = thresh * thresh
    for i in range(m):
        x, y, z = U[i, 0], U[i, 1], U[i, 2]
        X, Y, Z = x + du[0], y + du[1], z + du[2]
        for s in range(nmax):
            x, y, z = _rk4(k, x, y, z, p, h)
            X, Y, Z = _rk4(k, X, Y, Z, p, h)
            if (X - x) ** 2 + (Y - y) ** 2 + (Z - z) ** 2 > th2:
                T[i] = (s + 1) * h
                break
    return T


@njit(cache=True)
def _settle(k, U, p, h, nmax, cx, cz, far, near):
    """Lorenz：走到平衡點 near 以內就停；回傳最後一次距離 > far 的時刻（走完 nmax 還沒到：負值）。"""
    m = U.shape[0]
    T = np.empty(m)
    for i in range(m):
        x, y, z = U[i, 0], U[i, 1], U[i, 2]
        last = 0.0
        done = False
        for s in range(nmax):
            x, y, z = _rk4(k, x, y, z, p, h)
            sg = cx if x > 0.0 else -cx
            d2 = (x - sg) ** 2 + (y - sg) ** 2 + (z - cz) ** 2
            if d2 > far * far:
                last = (s + 1) * h
            elif d2 < near * near:
                done = True
                break
        T[i] = last if done else -last
    return T


@njit(cache=True)
def _blob(k, U, p, h, every, m):
    n = U.shape[0]
    P = np.empty((m, n, 3))
    for j in range(n):
        x, y, z = U[j, 0], U[j, 1], U[j, 2]
        for i in range(m):
            P[i, j, 0] = x
            P[i, j, 1] = y
            P[i, j, 2] = z
            for _ in range(every):
                x, y, z = _rk4(k, x, y, z, p, h)
    return P


# ---------------------------------------------------------------- 模型
class Model3:
    def __init__(self, key, zh, page, tex, fs, jac, eqs, box, params, labels=("x", "y", "z"), kind=None, p=None, h=0.01, stiff=False):
        self.key, self.zh, self.page, self.tex, self.fs, self._jac = key, zh, page, tex, fs, jac
        self.eqs, self.box, self.params, self.labels, self.kind, self.h, self.stiff = eqs, box, params, labels, kind, h, stiff
        self.p = None if p is None else np.array(list(p) + [0.0] * (4 - len(p)), float)

    def f(self, u):
        u = np.asarray(u, float)
        return np.array(self.fs(u[0], u[1], u[2]), dtype=float)

    def jac(self, u):
        return np.array(self._jac(float(u[0]), float(u[1]), float(u[2])), float)

    def eig(self, name):
        v = np.linalg.eigvals(self.jac(self.eqs[name]))
        return v[np.lexsort((v.imag, v.real))]

    def __repr__(self):
        return f"Model3({self.key}, {self.params})"


def _lin(key, zh, page, tex, A, box, eqs=None, c=(0.0, 0.0, 0.0)):
    A = np.array(A, float)
    c = np.array(c, float)
    return Model3(key, zh, page, tex, lambda x, y, z: tuple(A[i, 0] * x + A[i, 1] * y + A[i, 2] * z + c[i] for i in range(3)), lambda x, y, z: A,
                  eqs or {"O": (0.0, 0.0, 0.0)}, box, {})


def ex1():
    return _lin("8.1", "例 8.1", 186, (r"\dot x=x", r"\dot y=y", r"\dot z=-z"), np.diag([1.0, 1.0, -1.0]), ((-2, 2), (-2, 2), (-2, 2)))


def ex1_flow(C, t):
    t = np.asarray(t, float)
    return np.column_stack([C[0] * np.exp(t), C[1] * np.exp(t), C[2] * np.exp(-t)])


EX2_M0 = np.array([[-3.0, 10.0, 0.0], [-2.0, 5.0, 0.0], [-2.0, 2.0, 3.0]])
EX2_P = np.array([[1.0, -2.0, 0.0], [0.0, -1.0, 0.0], [0.0, -1.0, 1.0]])
EX2_J = np.array([[1.0, -2.0, 0.0], [2.0, 1.0, 0.0], [0.0, 0.0, 3.0]])


def ex2():
    return _lin("8.2", "例 8.2", 187, (r"\dot x=x-2y", r"\dot y=2x+y", r"\dot z=3z"), EX2_J, ((-4, 4), (-4, 4), (-4, 4)))


def ex2_flow(C, t):
    t = np.asarray(t, float)
    w = (C[0] + 1j * C[1]) * np.exp((1 + 2j) * t)
    return np.column_stack([w.real, w.imag, C[2] * np.exp(3 * t)])


def ex3():
    A = [[-1.0, 0.0, 1.0], [0.0, -1.0, 0.0], [-17.0, 0.0, 1.0]]
    return _lin("8.3", "例 8.3", 188, (r"\dot x=z-x", r"\dot y=-y", r"\dot z=z-17x+16"), A, ((0.5, 1.5), (0, 1), (0, 2)), {"E": (1.0, 0.0, 1.0)}, (0.0, 0.0, 16.0))


def ex3_solution(t):
    t = np.asarray(t, float)
    return np.column_stack([1 - 0.2 * np.cos(4 * t), 0.8 * np.exp(-t), 1 + 0.8 * np.sin(4 * t) - 0.2 * np.cos(4 * t)])


def ex3_ellipse(n=240):
    t = np.linspace(0, np.pi / 2, n)
    return np.column_stack([1 - 0.2 * np.cos(4 * t), 0 * t, 1 + 0.8 * np.sin(4 * t) - 0.2 * np.cos(4 * t)])


def ex4():
    return Model3("8.4", "例 8.4", 191, (r"\dot x=x^2", r"\dot y=-y", r"\dot z=-2z"), lambda x, y, z: (x * x, -y, -2 * z),
                  lambda x, y, z: [[2 * x, 0, 0], [0, -1, 0], [0, 0, -2]], {"O": (0.0, 0.0, 0.0)}, ((-2, 2), (-2, 2), (-2, 2)), {})


def ex4_solution(t, C):
    t = np.asarray(t, float)
    return np.column_stack([1 / (C[0] - t), C[1] * np.exp(-t), C[2] * np.exp(-2 * t)])


def ex4_center(x, K):
    """例 8.4 的中心流形族（書上錯誤 2）：x < 0 接 y = Ke^{1/x}，x ≥ 0 接 y = 0。"""
    x = np.asarray(x, float)
    out = np.zeros_like(x)
    m = x < 0
    out[m] = K * np.exp(1 / x[m])
    return out


def ex5():
    return Model3("8.5", "例 8.5", 192, (r"\dot x=-x", r"\dot y=-y+x^2", r"\dot z=z+x^2"), lambda x, y, z: (-x, -y + x * x, z + x * x),
                  lambda x, y, z: [[-1, 0, 0], [2 * x, -1, 0], [2 * x, 0, 1]], {"O": (0.0, 0.0, 0.0)}, ((-2, 2), (-2, 2), (-2, 2)), {})


def ex5_solution(t, C):
    t = np.asarray(t, float)
    C1, C2, C3 = C
    return np.column_stack([C1 * np.exp(-t), C2 * np.exp(-t) + C1 ** 2 * (np.exp(-t) - np.exp(-2 * t)), C3 * np.exp(t) + C1 ** 2 / 3 * (np.exp(t) - np.exp(-2 * t))])


def ex5_ws(x):
    return -np.asarray(x, float) ** 2 / 3


def ex5_ws_xy(x, y):
    """給 Surface3D：z = −x²/3（與 y 無關）。"""
    return -np.asarray(x, float) ** 2 / 3 + 0 * np.asarray(y, float)


def ex6():
    return Model3("8.6", "例 8.6", 193, (r"\dot x=x+y-x(x^2+y^2)", r"\dot y=-x+y-y(x^2+y^2)", r"\dot z=-z"),
                  lambda x, y, z: (x + y - x * (x * x + y * y), -x + y - y * (x * x + y * y), -z),
                  lambda x, y, z: [[1 - 3 * x * x - y * y, 1 - 2 * x * y, 0], [-1 - 2 * x * y, 1 - x * x - 3 * y * y, 0], [0, 0, -1]],
                  {"O": (0.0, 0.0, 0.0)}, ((-2, 2), (-2, 2), (-2, 2)), {})


def ex6_solution(t, r0, th0, z0):
    t = np.asarray(t, float)
    r = r0 * np.exp(t) / np.sqrt(1 + r0 * r0 * (np.exp(2 * t) - 1))
    th = th0 - t
    return np.column_stack([r * np.cos(th), r * np.sin(th), z0 * np.exp(-t)])


def ex7():
    return Model3("8.7", "例 8.7", 194, (r"\dot x=-2y+yz", r"\dot y=x(1-z)", r"\dot z=xy"), lambda x, y, z: (-2 * y + y * z, x * (1 - z), x * y),
                  lambda x, y, z: [[0, -2 + z, y], [1 - z, 0, -x], [y, x, 0]], {"O": (0.0, 0.0, 0.0)}, ((-2, 2), (-2, 2), (-2, 2)), {})


def ex7_V(u, a=1.0, b=2.0, c=1.0):
    u = np.asarray(u, float)
    return a * u[..., 0] ** 2 + b * u[..., 1] ** 2 + c * u[..., 2] ** 2


def ex8():
    return Model3("8.8", "例 8.8", 194, (r"\dot x=-y-xy^2+z^2-x^3", r"\dot y=x+z^3-y^3", r"\dot z=-xz-x^2z-yz^2-z^5"),
                  lambda x, y, z: (-y - x * y * y + z * z - x ** 3, x + z ** 3 - y ** 3, -x * z - x * x * z - y * z * z - z ** 5),
                  lambda x, y, z: [[-y * y - 3 * x * x, -1 - 2 * x * y, 2 * z], [1, -3 * y * y, 3 * z * z], [-z - 2 * x * z, -z * z, -x - x * x - 2 * y * z - 5 * z ** 4]],
                  {"O": (0.0, 0.0, 0.0)}, ((-2, 2), (-2, 2), (-2, 2)), {})


def ex8_V(u):
    u = np.asarray(u, float)
    return (u ** 2).sum(axis=-1)


def rossler_eqs(c, a=0.2, b=0.2):
    d = np.sqrt(c * c - 4 * a * b)
    z1, z2 = (c - d) / (2 * a), (c + d) / (2 * a)
    return {"E1": (a * z1, -z1, z1), "E2": (a * z2, -z2, z2)}


def rossler(c, a=0.2, b=0.2):
    a, b, c = float(a), float(b), float(c)
    return Model3("8.6", f"Rössler c={c}", 194, (r"\dot x=-(y+z)", r"\dot y=x+ay", r"\dot z=b+xz-cz"), lambda x, y, z: (-(y + z), x + a * y, b + x * z - c * z),
                  lambda x, y, z: [[0, -1, -1], [1, a, 0], [z, 0, x - c]], rossler_eqs(c, a, b), ((-12, 14), (-14, 10), (0, 28)), dict(a=a, b=b, c=c), kind=ROSSLER, p=(a, b, c), h=0.01)


def lorenz_C(r, b=8 / 3):
    s = np.sqrt(b * (r - 1))
    return (s, s, r - 1.0), (-s, -s, r - 1.0)


def lorenz(r=28.0, sigma=10.0, b=8 / 3):
    r, sigma, b = float(r), float(sigma), float(b)
    eqs = {"O": (0.0, 0.0, 0.0)}
    if r > 1:
        eqs["C1"], eqs["C2"] = lorenz_C(r, b)
    return Model3("8.7", f"Lorenz r={r}", 199, (r"\dot x=\sigma(y-x)", r"\dot y=rx-y-xz", r"\dot z=xy-bz"), lambda x, y, z: (sigma * (y - x), r * x - y - x * z, x * y - b * z),
                  lambda x, y, z: [[-sigma, sigma, 0], [r - z, -1, -x], [y, x, -b]], eqs, ((-22, 22), (-30, 30), (0, 54)), dict(sigma=sigma, r=r, b=b), kind=LORENZ, p=(sigma, r, b), h=0.002)


def lorenz_eig(r, sigma=10.0, b=8 / 3):
    m = lorenz(r, sigma, b)
    return {k: m.eig(k) for k in m.eqs}


def lorenz_rO(sigma=10.0, b=8 / 3):
    return sigma * (sigma + b + 3) / (sigma - b - 1)


def chen(sigma=35.0, r=28.0, b=3.0):
    s = np.sqrt(b * (2 * r - sigma))
    z = 2 * r - sigma
    return Model3("8.8", "Chen", 201, (r"\dot x=\sigma(y-x)", r"\dot y=(r-\sigma)x+ry-xz", r"\dot z=xy-bz"), lambda x, y, z: (sigma * (y - x), (r - sigma) * x + r * y - x * z, x * y - b * z),
                  lambda x, y, z: [[-sigma, sigma, 0], [r - sigma - z, r, -x], [y, x, -b]], {"O": (0.0, 0.0, 0.0), "C1": (s, s, z), "C2": (-s, -s, z)},
                  ((-30, 30), (-30, 30), (0, 45)), dict(sigma=sigma, r=r, b=b), kind=CHEN, p=(sigma, r, b), h=0.001)


def chua_g(x, c=-5 / 7, d=-8 / 7):
    x = np.asarray(x, float)
    return c * x + 0.5 * (d - c) * (np.abs(x + 1) - np.abs(x - 1))


def chua_slope(x, c=-5 / 7, d=-8 / 7):
    return d if abs(x) < 1 else c


def chua(a=15.0, b=25.58, c=-5 / 7, d=-8 / 7):
    a, b, c, d = float(a), float(b), float(c), float(d)
    xs = (c - d) / (1 + c)
    return Model3("8.9", f"Chua a={a}", 203, (r"\dot x=a(y-x-g(x))", r"\dot y=x-y+z", r"\dot z=-by"),
                  lambda x, y, z: (a * (y - x - chua_g(x, c, d)), x - y + z, -b * y),
                  lambda x, y, z: [[-a * (1 + chua_slope(x, c, d)), a, 0], [1, -1, 1], [0, -b, 0]],
                  {"O": (0.0, 0.0, 0.0), "P1": (xs, 0.0, -xs), "P2": (-xs, 0.0, xs)}, ((-3, 3), (-0.6, 0.6), (-5, 5)), dict(a=a, b=b, c=c, d=d), kind=CHUA, p=(a, b, c, d), h=0.002)


CHUA_FIG = dict(a=15.0, b=25.58, c=-5 / 7, d=-8 / 7, z0=(-1.6, 0.0, 1.6))
CHUA_08D = dict(b=15.0, c=-5 / 7, d=-8 / 7, z0=(1.96, -0.0519, -3.077))


def bz2_A(q=0.01):
    return (-q + np.sqrt(q * q + 8 * q)) / 2


def bz2(e1=0.05, q=0.01, C=1.0):
    def fs(X, Z):
        return (X * (1 - X) - (X - q) / (X + q) * C * Z) / e1, X - Z

    def jac(X, Z):
        return [[(1 - 2 * X - C * Z / (X + q) + C * (X - q) * Z / (X + q) ** 2) / e1, C * (q - X) / (X + q) / e1], [1.0, -1.0]]
    A = bz2_A(q)
    return SP.Model("8.12", "BZ", 205, (r"\epsilon_1\dot X=X(1-X)-\frac{X-q}{X+q}CZ", r"\dot Z=X-Z"), fs, jac, {"O": (0.0, 0.0), "A": (A, A)}, ((0, 1), (0, 0.4)), dict(e1=e1, q=q, C=C), labels=("X", "Z"))


def bz3(e1=0.0099, e2=2.4802e-5, q=3.1746e-5, C=1.0):
    return Model3("8.11", "BZ 三維", 205, (r"\frac{dX}{d\tau}=\frac{qY-XY+X(1-X)}{\epsilon_1}", r"\frac{dY}{d\tau}=\frac{-qY-XY+CZ}{\epsilon_2}", r"\frac{dZ}{d\tau}=X-Z"),
                  lambda X, Y, Z: ((q * Y - X * Y + X * (1 - X)) / e1, (-q * Y - X * Y + C * Z) / e2, X - Z),
                  lambda X, Y, Z: [[(-Y + 1 - 2 * X) / e1, (q - X) / e1, 0], [-Y / e2, (-q - X) / e2, C / e2], [1, 0, -1]],
                  {"O": (0.0, 0.0, 0.0)}, ((0, 1), (0, 2500), (0, 0.3)), dict(e1=e1, e2=e2, q=q, C=C), labels=("X", "Y", "Z"), h=0.01, stiff=True)


# ---------------------------------------------------------------- 積分與峰
def _scipy_traj(m, z0, t_end, n, skip=0.0, rtol=1e-9, atol=1e-11):
    ts = np.linspace(skip, skip + t_end, n)
    fun = lambda t, u: m.fs(u[0], u[1], u[2])  # noqa: E731
    s = solve_ivp(fun, (0.0, skip + t_end), np.array(z0, float), method="LSODA", t_eval=ts, rtol=rtol, atol=atol)
    return s.t, s.y.T


def trajectory(m, z0, t_end, n=4000, skip=0, h=None):
    """長軌跡。(t, X)：t 從 skip 算起；RK4 取樣間隔是 h 的整數倍，所以最後一點不一定剛好在 skip + t_end。"""
    if m.kind is None:
        return _scipy_traj(m, z0, t_end, n, skip)
    h = m.h if h is None else h
    every = max(1, int(round(t_end / ((n - 1) * h))))
    X = _traj(m.kind, np.array(z0, float), m.p, h, n, every, int(round(skip / h)))
    return skip + np.arange(n) * every * h, X


def pair(m, z0, dz, t_end, n=4000, h=None):
    z0 = np.array(z0, float)
    t, A = trajectory(m, z0, t_end, n, 0, h)
    _, B = trajectory(m, z0 + np.array(dz, float), t_end, n, 0, h)
    return t, A, B


def peaks(x, t=None):
    x = np.asarray(x, float)
    i = np.where((x[1:-1] > x[:-2]) & (x[1:-1] >= x[2:]))[0] + 1
    a, b, c = x[i - 1], x[i], x[i + 1]
    d = a - 2 * b + c
    h = b - (a - c) ** 2 / (8 * d)
    if t is None:
        return h
    t = np.asarray(t, float)
    return h, t[i] + 0.5 * (a - c) / d * (t[1] - t[0])


def seq_period(pk, tol=1e-3, nmax=64):
    pk = np.asarray(pk, float)
    for n in range(1, min(nmax, len(pk) // 3) + 1):
        if np.abs(pk[n:] - pk[:-n]).max() < tol:
            return n
    return None


def clusters(pk, tol=5e-3):
    s = np.sort(np.asarray(pk, float))
    idx = np.flatnonzero(np.diff(s) > tol)
    return np.array([g.mean() for g in np.split(s, idx + 1)])


def cycle_orbit(m, T, skip=4000.0, n=1746, z0=(1.0, 1.0, 1.0)):
    return trajectory(m, z0, T, n, skip)[1]


def projection_crossings(X, step=4):
    """閉軌的 (x, y) 投影哪裡自我交叉、兩層的 z 差多少（向量化；相鄰段略過）。"""
    Y = np.asarray(X, float)[::step]
    a, b = Y[:-1], Y[1:]
    d = b - a
    n = len(a)
    i, j = np.triu_indices(n, 3)
    den = d[i, 0] * d[j, 1] - d[i, 1] * d[j, 0]
    ca = a[j] - a[i]
    with np.errstate(divide="ignore", invalid="ignore"):
        s = (ca[:, 0] * d[j, 1] - ca[:, 1] * d[j, 0]) / den
        u = (ca[:, 0] * d[i, 1] - ca[:, 1] * d[i, 0]) / den
    ok = (s >= 0) & (s <= 1) & (u >= 0) & (u <= 1)
    out = []
    for k in np.flatnonzero(ok):
        p, q = i[k], j[k]
        z1, z2 = a[p, 2] + s[k] * d[p, 2], a[q, 2] + u[k] * d[q, 2]
        if abs(z1 - z2) > 1e-3:
            out.append((float(a[p, 0] + s[k] * d[p, 0]), float(a[p, 1] + s[k] * d[p, 1]), float(max(z1, z2)), float(min(z1, z2))))
    return out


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


def _rossler_peaks(c, T_skip=3000.0, n_pk=150, h=0.01, z0=(1.0, 1.0, 1.0)):
    m = rossler(c)
    pk, tm = _peaks_stream(ROSSLER, np.array(z0, float), m.p, h, int(T_skip / h), int((n_pk + 2) * 10.0 / h), 0, n_pk)
    return pk, tm


def rossler_stats(c):
    def build():
        m = rossler(c)
        h = 0.005
        pk, tm = _peaks_stream(ROSSLER, np.array((1.0, 1.0, 1.0)), m.p, h, int(4000 / h), int(1200 / h), 0, 400)
        n = seq_period(pk, 2e-3)
        T = None if n is None else float((tm[n:] - tm[:-n]).mean())
        ly = lyapunov(m)
        _, X = trajectory(m, (1.0, 1.0, 1.0), 1000.0, 200000, 2000.0, h=0.005)
        out = dict(period=n, heights=clusters(pk), T=T, exps=ly["exps"], sum=ly["sum"], div_mean=ly["div_mean"], xmin=float(X[:, 0].min()), xmax=float(X[:, 0].max()), zmax=float(X[:, 2].max()))
        if n is not None:                                  # 閉合檢驗（第二種算法）：DOP853 走一圈回到原點
            _, Y = trajectory(m, (1.0, 1.0, 1.0), 10.0, 2, 4000.0, h=0.005)
            s = solve_ivp(lambda t, u: m.fs(u[0], u[1], u[2]), (0, T), Y[0], method="DOP853", rtol=1e-11, atol=1e-12)
            out["closure"] = float(np.linalg.norm(s.y[:, -1] - Y[0]))
        return out
    return _memo(("rossler", c), build)


# ---------------------------------------------------------------- Lyapunov
_LY_DEFAULT = {ROSSLER: (6000.0, 0.01, 500.0), LORENZ: (3000.0, 0.002, 100.0), CHEN: (800.0, 0.001, 100.0), CHUA: (1500.0, 0.002, 200.0)}


def lyapunov(m, z0=(1.0, 1.0, 1.0), T=None, h=None, trans=None, renorm=10):
    T0, h0, tr0 = _LY_DEFAULT[m.kind]
    T, h, trans = T or T0, h or h0, trans if trans is not None else tr0
    ex, dv = _lyap(m.kind, np.array(z0, float), m.p, h, int(trans / h), int(T / h), renorm)
    return dict(exps=np.array(ex), sum=float(ex.sum()), div_mean=float(dv))


def benettin(m, z0, T, h=None, trans=500.0, d0=1e-8, renorm=20):
    h = h or m.h
    return float(_benettin(m.kind, np.array(z0, float), m.p, h, int(trans / h), int(T / h), d0, renorm))


# ---------------------------------------------------------------- 一團點
def blob(m, center, n=300, ts=None, radius=0.1, seed=3, h=None):
    """center 附近半徑 radius 的小球內 n 個點一起積分。ts 等距（預設 0–60，241 個）。"""
    h = h or m.h
    ts = np.linspace(0, 60, 241) if ts is None else np.asarray(ts, float)
    every = max(1, int(round((ts[1] - ts[0]) / h)))
    rng = np.random.default_rng(seed)
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    U = np.array(center, float) + radius * v * rng.uniform(0, 1, (n, 1)) ** (1 / 3)
    P = _blob(m.kind, U, m.p, h, every, len(ts))
    return ts[0] + np.arange(len(ts)) * every * h, P


def on_attractor(m, skip=2000.0, z0=(1.0, 1.0, 1.0)):
    return trajectory(m, z0, 1.0, 2, skip)[1][0]


def blob_size(P):
    return (P.max(axis=1) - P.min(axis=1)).max(axis=1)


# ---------------------------------------------------------------- 峰值圖、地圖
OD_GRID = np.round(np.arange(2.0, 6.5001, 0.005), 3)


def orbit_diagram(cs=None, n_pk=150):
    def build(cc):
        C, P = [], []
        for c in cc:
            pk, _ = _rossler_peaks(float(c), n_pk=n_pk)
            C.append(np.full(len(pk), c))
            P.append(pk)
        return dict(c=np.concatenate(C).astype(np.float32), peak=np.concatenate(P).astype(np.float32))
    if cs is None:
        return _cached("orbit_diagram", 1, lambda: build(OD_GRID))
    return build(cs)


def rossler_route():
    def build():
        cs = [2.8, 2.83, 3.8, 3.9, 4.1, 4.15, 4.2, 4.25, 4.3, 5.2, 5.3, 5.4, 6.0, 6.3]
        per, lam, nh = [], [], []
        for c in cs:
            m = rossler(c)
            pk, _ = _peaks_stream(ROSSLER, np.array((1.0, 1.0, 1.0)), m.p, 0.005, int(8000 / 0.005), int(2000 / 0.005), 0, 400)
            per.append(seq_period(pk, 2e-3) or 0)
            nh.append(len(clusters(pk, 0.02)))
            lam.append(float(lyapunov(m, T=6000.0)["exps"][0]))
        return dict(c=np.array(cs), period=np.array(per), lam1=np.array(lam), n_heights=np.array(nh))
    return _memo("route", build)


def lorenz_map(T=4000.0):
    def build():
        m = lorenz(28.0)
        h = 0.002
        z, _ = _peaks_stream(LORENZ, np.array((1.0, 1.0, 1.0)), m.p, h, 50000, int(T / h), 2, 20000)
        a, b = z[:-1], z[1:]
        top = a[np.argmax(b)]
        L, R = a < top - 0.5, a > top + 0.5
        sl, sr = float(np.polyfit(a[L], b[L], 1)[0]), float(np.polyfit(a[R], b[R], 1)[0])

        def binned(mask):
            e = np.linspace(a[mask].min(), a[mask].max(), 9)
            idx = np.digitize(a[mask], e[1:-1])
            xs = np.array([a[mask][idx == i].mean() for i in range(8)])
            ys = np.array([b[mask][idx == i].mean() for i in range(8)])
            return np.abs(np.diff(ys) / np.diff(xs)).min()
        return dict(z0=a, z1=b, zmin=float(z.min()), zmax=float(z.max()), cusp=(float(top), float(b.max())), slope_left=sl, slope_right=sr, min_abs_left=float(binned(L)), min_abs_right=float(binned(R)))
    return _memo(("map", T), build)


def attractor_points(m, n, skip=200.0, gap=2.0, z0=(1.0, 1.0, 1.0)):
    """吸引子上 n 個互相隔 gap 時間單位的點。"""
    h = m.h
    every = int(round(gap / h))
    return _traj(m.kind, np.array(z0, float), m.p, h, n, every, int(skip / h))


PREDICT_EPS = (1e-2, 1e-4, 1e-6, 1e-8, 1e-10)


def predict_table(n=500, thresh=5.0):
    def build():
        m = lorenz(28.0)
        U = attractor_points(m, n)
        T = np.array([_sep_times(LORENZ, U, np.array([0.0, e, 0.0]), m.p, m.h, int(80 / m.h), thresh) for e in PREDICT_EPS])
        return dict(eps=np.array(PREDICT_EPS), T=T.astype(np.float32))
    d = _cached("predict", 1, build)
    T = d["T"]
    assert (T > 0).all()
    e = d["eps"]
    mean, med = T.mean(axis=1), np.median(T, axis=1)
    x = np.log(1 / e)
    slope = float(np.polyfit(x, mean, 1)[0])
    return dict(eps=e, mean=mean, median=med, q25=np.quantile(T, 0.25, axis=1), q75=np.quantile(T, 0.75, axis=1), sd=T.std(axis=1), slope_per_efold=slope, step_100=slope * np.log(100.0), theory_100=float(np.log(100.0) / 0.906), n=T.shape[1])


LIFE_RS = (15.0, 20.0, 22.0, 23.0, 23.5)


def _life(r, n, seed, t_max=20000.0):
    m = lorenz(r)
    rng = np.random.default_rng(seed)
    U = rng.uniform(-15, 15, (n, 3))
    U[:, 2] = np.abs(U[:, 2]) + 5
    cx = lorenz_C(r)[0][0]
    return _settle(LORENZ, U, m.p, 0.005, int(t_max / 0.005), cx, r - 1.0, 2.0, 0.5)


def transient_life(r):
    d = _cached("transient", 1, lambda: {f"r{i}": _life(q, 200, 1 + i).astype(np.float32) for i, q in enumerate(LIFE_RS)})
    T = d[f"r{LIFE_RS.index(float(r))}"]
    a = np.abs(T)
    return dict(median=float(np.median(a)), mean=float(a.mean()), censored=int((T < 0).sum()), n=len(T), q25=float(np.quantile(a, 0.25)), q75=float(np.quantile(a, 0.75)))


def intermittent(r):
    def build():
        m = lorenz(r)
        pk, _ = _peaks_stream(LORENZ, np.array((1.0, 1.0, 1.0)), m.p, 0.001, 500000, 2400000, 2, 30000)
        d = np.abs(pk[2:] - pk[:-2]) < 1.0
        br = np.flatnonzero(np.diff(d.astype(int)) == -1)
        return dict(n=len(pk), lam=float(d.mean()), bursts=len(br), gap=float(np.diff(br).mean()) if len(br) > 1 else None, period=seq_period(pk, 1e-2))
    return _memo(("int", r), build)


def chua_sweep(a):
    def build():
        m = chua(a, CHUA_08D["b"], CHUA_08D["c"], CHUA_08D["d"])
        u0 = np.array(CHUA_08D["z0"], float)
        X = _traj(CHUA, u0, m.p, 0.002, 200000, 1, 400000)
        pk = peaks(X[:, 0])
        side = pk[pk > 0] if X[:, 0].max() > 0 else pk
        return dict(xmin=float(X[:, 0].min()), xmax=float(X[:, 0].max()), zmax=float(np.abs(X[:, 2]).max()), heights=clusters(side, 2e-3), both=bool(X[:, 0].min() < -1.0 and X[:, 0].max() > 1.0),
                    lam1=float(lyapunov(m, u0, T=800.0, h=0.005, trans=300.0)["exps"][0]), period=seq_period(side, 1e-2))
    return _memo(("chua", a), build)


CHUA_AS = tuple(np.arange(7.5, 11.01, 0.25))


def chua_route():
    def build():
        R = [chua_sweep(float(a)) for a in CHUA_AS]
        return dict(a=np.array(CHUA_AS), xmin=np.array([q["xmin"] for q in R]), xmax=np.array([q["xmax"] for q in R]), lam1=np.array([q["lam1"] for q in R]),
                    n=np.array([len(q["heights"]) for q in R]), both=np.array([q["both"] for q in R]), period=np.array([q["period"] or 0 for q in R]))
    return _cached("chua_route", 1, build)


def chua_jump():
    """Program 08d：單渦卷跳成雙渦卷的 a（間隔 0.02 掃 9.00–9.24，積 1000 單位內有沒有 x < −1）。回傳 (最後一個單渦卷的 a, 第一個雙渦卷的 a)。"""
    def build():
        last = None
        for a in np.arange(9.0, 9.2401, 0.02):
            m = chua(a, CHUA_08D["b"], CHUA_08D["c"], CHUA_08D["d"])
            X = _traj(CHUA, np.array(CHUA_08D["z0"], float), m.p, 0.002, 500, 1000, 0)
            if X[:, 0].min() < -1.0:
                return float(round(last, 2)), float(round(a, 2))
            last = a
        return None
    return _memo("jump", build)


# ---------------------------------------------------------------- BZ
def bz_fractions():
    def build():
        e, q = 0.05, 0.01
        m = bz2(e, q, 1.0)
        rhs = lambda t, u: m.fs(u[0], u[1])  # noqa: E731
        s = solve_ivp(rhs, (0, 60), [0.5, 0.2], method="LSODA", rtol=1e-10, atol=1e-12, dense_output=True)
        t = np.linspace(30, 60, 120001)
        X, Z = s.sol(t)
        up = np.where((X[:-1] < 0.3) & (X[1:] >= 0.3))[0]
        tc = t[up] + (0.3 - X[up]) / (X[up + 1] - X[up]) * (t[1] - t[0])
        T = float(np.diff(tc).mean())
        tt = np.linspace(tc[0], tc[0] + T, 40001)[:-1]
        U = s.sol(tt)
        dX = np.array(m.fs(U[0], U[1])[0])
        ok = (U[0] > 0.05) & (U[0] < 0.6)
        tf, Xf = t, X - X.mean()
        spec = np.abs(np.fft.rfft(Xf * np.hanning(len(Xf)), 8 * len(Xf)))
        fr = np.fft.rfftfreq(8 * len(Xf), t[1] - t[0])
        k = 1 + int(np.argmax(spec[1:]))
        a, b, c = spec[k - 1], spec[k], spec[k + 1]
        fp = fr[k] + 0.5 * (a - c) / (a - 2 * b + c) * (fr[1] - fr[0])
        return dict(period=T, period_fft=float(1 / fp), xmin=float(X.min()), xmax=float(X.max()), zmin=float(Z.min()), zmax=float(Z.max()), left=float((U[0] < 0.05).mean()),
                    t_right=float(((dX > 0) & ok).mean() * T), t_left=float(((dX < 0) & ok).mean() * T), cycle=np.column_stack(U), t=tt - tt[0],
                    speedX=float(np.abs(dX).max()), speedZ=float(np.abs(U[0] - U[1]).max()))
    return _memo("bzf", build)


def bz_spikes():
    def build():
        m = bz3()
        t, X = trajectory(m, (0.0, 0.0, 0.1), 50.0, 50001)
        i = np.where((X[:-1, 0] < 0.5) & (X[1:, 0] >= 0.5))[0]
        return dict(t=t, X=X[:, 0], Y=X[:, 1], Z=X[:, 2], t_spike=t[i], T=float(np.diff(t[i]).mean()), Xmax=float(X[:, 0].max()), Ymax=float(X[:, 1].max()), Zmax=float(X[:, 2].max()))
    return _memo("bzs", build)


# ---------------------------------------------------------------- 分岔的小計算
def lorenz_node_focus():
    """C 的特徵值由三實根變一實兩複的 r（判別式二分）。"""
    def cplx(r):
        return np.abs(lorenz_eig(r)["C1"].imag).max() > 1e-9
    lo, hi = 1.2, 1.5
    assert not cplx(lo) and cplx(hi)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if cplx(mid) else (mid, hi)
    return hi


def lorenz_rH():
    """第一次同宿分岔：O 的不穩定流形（x > 0 那支）第一次回到 z 軸附近時，由 r 小時留在 x > 0、r 大時穿到 x < 0。"""
    def side(r):
        m = lorenz(r)
        J = m.jac((0, 0, 0))
        w, v = np.linalg.eig(J)
        u = v[:, np.argmax(w.real)].real
        u = u if u[0] > 0 else -u
        _, X = trajectory(m, 1e-5 * u, 12.0, 6001, h=0.002)
        return X[:, 0].min() < -1.0
    lo, hi = 12.0, 16.0
    assert not side(lo) and side(hi)
    for _ in range(22):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if side(mid) else (mid, hi)
    return hi


# ---------------------------------------------------------------- 字幕數字
def _c_ex1():
    return dict(eig=sorted(np.linalg.eigvals(ex1().jac((0, 0, 0))).real.tolist()), lampshade=ex1_flow((1.0, 0.5, 2.0), np.linspace(-1, 1, 5)).tolist())


def _c_ex2():
    return dict(M0=EX2_M0, P=EX2_P, J=EX2_J, eig=np.linalg.eigvals(EX2_J), eig_M0=np.linalg.eigvals(EX2_M0), conj=EX2_P @ EX2_M0 @ np.linalg.inv(EX2_P))


def _c_ex3():
    m = ex3()
    return dict(E=m.eqs["E"], eig=m.eig("E"), period=np.pi / 2, x=(0.8, 1.2), z_range=(1 - np.sqrt(0.68), 1 + np.sqrt(0.68)), z_at0=0.8)


def _c_ex4():
    return dict(eig=np.sort(np.linalg.eigvals(ex4().jac((0, 0, 0))).real), y_m05={K: float(ex4_center(np.array([-0.5]), K)[0]) for K in (0.5, 1.0, 2.0)}, y_m02={K: float(ex4_center(np.array([-0.2]), K)[0]) for K in (0.5, 1.0, 2.0)})


def _c_ex5():
    return dict(eig=np.sort(np.linalg.eigvals(ex5().jac((0, 0, 0))).real), W0=(1.0, 0.0, 1.0), z_ws_at1=-1 / 3)


def _c_ex6():
    return dict(eig=np.linalg.eigvals(ex6().jac((0, 0, 0))), r_fix=1.0, period=2 * np.pi)


def _c_ex7():
    t, X = solve_V_orbit(ex7(), (1.0, 0.5, 0.2), 40.0)
    v = ex7_V(X)
    t2, Y = solve_V_orbit(ex7(), (1.0, 0.5, 0.2), 16.0, 16001)
    d = np.linalg.norm(Y - Y[0], axis=1)
    k = 4000 + int(d[4000:].argmin())
    return dict(V0=float(v[0]), Vspread=float(v.max() - v.min()), radius=float(np.sqrt(v[0])), T=float(t2[k]), closure=float(d[k]), eig=np.linalg.eigvals(ex7().jac((0, 0, 0))))


def _c_ex8():
    t, X = solve_V_orbit(ex8(), (1.0, 0.5, 0.5), 40.0)
    v = ex8_V(X)
    return dict(V0=float(v[0]), V10=float(np.interp(10.0, t, v)), Vend=float(v[-1]), monotone=bool((np.diff(v) < 1e-9).all()), eig=np.linalg.eigvals(ex8().jac((0, 0, 0))))


def solve_V_orbit(m, z0, t_end, n=2000):
    s = solve_ivp(lambda t, u: m.fs(u[0], u[1], u[2]), (0, t_end), np.array(z0, float), method="DOP853", t_eval=np.linspace(0, t_end, n), rtol=1e-11, atol=1e-13)
    return s.t, s.y.T


def _c_rossler():
    return {c: rossler_stats(c) for c in (2.3, 3.3, 5.3, 6.3)}


def _c_cross():
    X = cycle_orbit(rossler(5.3), 17.45)
    return dict(points=projection_crossings(X), T=17.45, closure=float(np.linalg.norm(X[-1] - X[0])))


def _c_route():
    return rossler_route()


def _c_sens():
    m = rossler(6.3)
    t, A, B = pair(m, (1.0, 1.0, 1.0), (0.01, 0.0, 0.0), 200.0, 20001, h=0.01)
    d = np.abs(A[:, 0] - B[:, 0])
    return dict(t01=float(t[np.argmax(d > 0.1)]), t1=float(t[np.argmax(d > 1)]), t5=float(t[np.argmax(d > 5)]), growth=float(np.log(100) / 0.087))


def _c_exps():
    r10 = lorenz(10.0)
    _, Xr = trajectory(rossler(6.3), (1.0, 1.0, 1.0), 20000.0, 200000, 500.0)
    return dict(mean_x=float(Xr[:, 0].mean()), rossler=_c_rossler(), r10=lyapunov(r10, trans=200.0, T=600.0)["exps"], r10_eig=r10.eig("C1"), lorenz=lyapunov(lorenz(28.0))["exps"], chen=lyapunov(chen())["exps"], chua=lyapunov(chua(), CHUA_FIG["z0"])["exps"])


def _c_blob():
    out = {}
    for c in (5.3, 6.3):
        m = rossler(c)
        ts, P = blob(m, on_attractor(m), n=300, ts=np.linspace(0, 200, 201))
        s = blob_size(P)
        out[c] = dict(start=float(s[0]), at50=float(s[50]), at100=float(s[100]), at200=float(s[200]), max=float(s.max()), extent=float(np.ptp(trajectory(m, (1.0, 1.0, 1.0), 400.0, 4001, 2000.0)[1][:, 0])))
    return out


def _c_lorenz():
    e = lorenz_eig(28.0)
    ly = lyapunov(lorenz(28.0))
    return dict(C=lorenz_C(28.0)[0], eig_C=e["C1"], eig_O=e["O"], exps=ly["exps"], sum=ly["sum"], div=-(10 + 1 + 8 / 3), rO=lorenz_rO())


def _c_two():
    """L0805 的兩條軌跡：吸引子上分開時間最接近平均值的起點，差 1e−8。"""
    m = lorenz(28.0)
    U = attractor_points(m, 500)
    predict_table()
    T = np.load(CACHE / "predict.npz")["T"][3]
    k = int(np.argmin(np.abs(T - T.mean())))
    t, A, B = pair(m, U[k], (0.0, 1e-8, 0.0), 40.0, 20001)
    d = np.linalg.norm(A - B, axis=1)
    return dict(z0=U[k], k=k, t_sep={th: float(t[np.argmax(d > th)]) for th in (1e-6, 1e-4, 1e-2, 1.0, 5.0)}, t_wing=float(t[np.argmax(np.sign(A[:, 0]) != np.sign(B[:, 0]))]))


def _c_rpath():
    eig = {r: lorenz_eig(r)["C1"].real.max() for r in (24.0, 24.74, 25.0)}
    m = lorenz(24.4)
    h = 0.002

    def final(z0):
        X = _traj(LORENZ, np.array(z0, float), m.p, h, 1500000, 1, 0)
        C1, C2 = lorenz_C(24.4)
        d = np.minimum(np.linalg.norm(X - np.array(C1), axis=1), np.linalg.norm(X - np.array(C2), axis=1))
        s = np.sign(X[:, 0])
        return dict(flips=int((s[1:] != s[:-1]).sum()), flips_last=int((s[750001:] != s[750000:-1]).sum()), dfinal=float(d[-1]))
    m22 = lorenz(22.0)
    X22 = _traj(LORENZ, np.array((-3.0, 4.0, 20.0)), m22.p, h, 500000, 1, 0)
    C1, C2 = lorenz_C(22.0)
    d22 = np.minimum(np.linalg.norm(X22 - np.array(C1), axis=1), np.linalg.norm(X22 - np.array(C2), axis=1))
    s22 = np.sign(X22[:, 0])
    return dict(eig=eig, rO=lorenz_rO(), node_focus=lorenz_node_focus(), rH=lorenz_rH(), chaos=final((1.0, 1.0, 1.0)), rest=final((8.0, 8.0, 23.5)), t22=float(np.flatnonzero(d22 > 2.0)[-1] * h), flips22=int((s22[1:] != s22[:-1]).sum()))


def _c_map():
    d = lorenz_map()
    return {k: d[k] for k in ("zmin", "zmax", "cusp", "slope_left", "slope_right", "min_abs_left", "min_abs_right")}


def _c_predict():
    return predict_table()


def _c_transient():
    return {r: transient_life(r) for r in LIFE_RS}


def _c_intermittent():
    return {r: intermittent(r) for r in (166.0, 166.1, 166.2, 166.5, 167.0)}


def _c_chen():
    m = chen()
    ly = lyapunov(m)
    return dict(C=m.eqs["C1"], exps=ly["exps"], sum=ly["sum"], div=28 - 35 - 3.0, s63=float(np.sqrt(63)))


def _c_chua():
    m = chua()
    ly = lyapunov(m, CHUA_FIG["z0"])
    X = _traj(CHUA, np.array(CHUA_FIG["z0"]), m.p, 0.002, 500000, 1, 100000)
    s = np.sign(X[:, 0])
    return dict(P=m.eqs["P1"], eig_P=m.eig("P1"), eig_O=m.eig("O"), xmax=float(np.abs(X[:, 0]).max()), ymax=float(np.abs(X[:, 1]).max()), zmax=float(np.abs(X[:, 2]).max()), exps=ly["exps"], sum=ly["sum"], div_mean=ly["div_mean"],
                crossings=int((s[1:] != s[:-1]).sum()), frac_right=float((X[:, 0] > 0).mean()))


def _c_chua_route():
    d = dict(chua_route())
    d["jump"] = chua_jump()
    d["a875"] = chua_sweep(8.75)["period"]
    d["a914"] = chua_sweep(9.14)["lam1"]
    return d


def _c_bz():
    m = bz2()
    d = bz_fractions()
    return dict(A=m.eqs["A"], eig_O=m.kind("O")["eig"], eig_A=m.kind("A")["eig"], kind_O=m.kind("O")["kind"], kind_A=m.kind("A")["kind"], **{k: d[k] for k in ("period", "period_fft", "xmin", "xmax", "zmin", "zmax", "left", "t_right", "t_left", "speedX", "speedZ")})


def _c_bz3():
    d = bz_spikes()
    return {k: d[k] for k in ("t_spike", "T", "Xmax", "Ymax", "Zmax")}


_PARTS = {"ex1": _c_ex1, "ex2": _c_ex2, "ex3": _c_ex3, "ex4": _c_ex4, "ex5": _c_ex5, "ex6": _c_ex6, "ex7": _c_ex7, "ex8": _c_ex8, "rossler": _c_rossler, "route": _c_route, "sens": _c_sens, "exps": _c_exps, "blob": _c_blob, "cross": _c_cross, "two": _c_two,
          "lorenz": _c_lorenz, "rpath": _c_rpath, "map": _c_map, "predict": _c_predict, "transient": _c_transient, "intermittent": _c_intermittent, "chen": _c_chen, "chua": _c_chua, "chua_route": _c_chua_route, "bz": _c_bz, "bz3": _c_bz3}
_CARD = {}


def card_values(*parts):
    names = parts or tuple(_PARTS)
    for p in names:
        if p not in _CARD:
            _CARD[p] = _PARTS[p]()
    return {p: _CARD[p] for p in names}


# ---------------------------------------------------------------- 自我測試
def _close(a, b, tol=1e-6):
    return np.allclose(np.asarray(a, complex if np.iscomplexobj(a) else float), b, atol=tol, rtol=0)


def _sorted_c(v):
    v = np.asarray(v, complex)
    return v[np.lexsort((np.round(v.imag, 9), np.round(v.real, 9)))]


def verify_book_text(md_dir=None):
    md = Path(md_dir) if md_dir else Path(__file__).resolve().parents[2] / "ref" / "md"
    if not (md / "8.4.md").exists():
        return None
    t1, t2, t3, t4, ts = [(md / f"{k}.md").read_text(encoding="utf-8") for k in ("8.1", "8.2", "8.3", "8.4", "23.8")]
    return {
        "e1_eig": "λ1,2 =\n1 ± i and λ3 = 3" in t1,
        "e2_unique": "the center manifold is unique in this\ncase" in t2,
        "e3_x_ne_0": "if x̸ = 0 and Γ1" in t2,
        "e4_k5a": "2k4x\nk5a" in t4,
        "e5_fast": "moves quickly along the right and left branches" in t4,
        "e6_phase": "populations oscillate in phase" in ts,
        "e7_y": "(2−λ)±√\n(2−λ)2+32" in ts,
        "e8_V": "V̇ = −\n▯\nx2 + y4 + (y −z2)2 + (z −x2)2" in ts,
        "e9_subspace": "invariant subspace which is tangent" in t2,
        "e9_tangent": "tangent to the center manifold EC" in t2,
        "e9_ch7": "homoclinic bifurcation (see Chapter 7)" in t4,
        "e9_positive": "A system\nis chaotic if at least one of the Lyapunov exponents is positive" in t3 or "A system is chaotic if at least one" in t3.replace("\n", " "),
        "e9_6": "See the Python program listed in Chapter 8" in ts,
    }


def check():
    import sympy as sp

    t0 = time.perf_counter()

    def stamp(name):
        print(f"  {name}: {time.perf_counter() - t0:.1f}s", flush=True)

    # 1. Jacobian：sympy、差分、解析三種一致；numba 的 _f、_jac 和 Python 的 fs、jac 一致
    x, y, z = sp.symbols("x y z", real=True)
    u0 = np.array([0.7, -0.4, 1.3])
    for m in (ex1(), ex2(), ex3(), ex4(), ex5(), ex6(), ex7(), ex8(), rossler(6.3), lorenz(28.0), chen(), bz3()):
        F = sp.Matrix(m.fs(x, y, z))
        Js = np.array(F.jacobian([x, y, z]).subs({x: u0[0], y: u0[1], z: u0[2]}).evalf(), float)
        fd = np.array([(m.f(u0 + 1e-6 * e) - m.f(u0 - 1e-6 * e)) / 2e-6 for e in np.eye(3)]).T
        assert _close(Js, m.jac(u0), 1e-9), m.key
        assert np.allclose(fd, Js, rtol=1e-6, atol=1e-3), m.key
    for u in (u0, np.array([1.7, 0.2, -0.3]), np.array([-2.4, 0.1, 3.0])):
        m = chua()
        fd = np.array([(m.f(u + 1e-6 * e) - m.f(u - 1e-6 * e)) / 2e-6 for e in np.eye(3)]).T
        assert _close(fd, m.jac(u), 1e-5)
    Jn = np.zeros((3, 3))
    for m in (rossler(6.3), lorenz(28.0), chen(), chua()):
        assert _close(_f(m.kind, u0[0], u0[1], u0[2], m.p), m.f(u0), 1e-12)
        _jac(m.kind, u0[0], u0[1], u0[2], m.p, Jn)
        assert _close(Jn, m.jac(u0), 1e-12)
    # RK4 對 DOP853（軌跡的第二種算法）
    for m, z0, T in ((rossler(6.3), (1.0, 1.0, 1.0), 20.0), (lorenz(28.0), (1.0, 1.0, 1.0), 5.0), (chua(), (-1.6, 0.0, 1.6), 3.0)):
        t, X = trajectory(m, z0, T, 11)
        s = solve_ivp(lambda _, u: m.fs(u[0], u[1], u[2]), (0, t[-1]), np.array(z0, float), method="DOP853", t_eval=t, rtol=1e-11, atol=1e-12)
        assert _close(X, s.y.T, 2e-4), m.key
    stamp("Jacobian 與 RK4")

    # 2. 例 8.1–8.8
    assert _close(_sorted_c(ex1().eig("O")), [-1, 1, 1])
    assert _close(_sorted_c(np.linalg.eigvals(EX2_J)), [1 - 2j, 1 + 2j, 3], 1e-9)            # 書上錯誤 1
    assert _close(_sorted_c(np.linalg.eigvals(EX2_M0)), [1 - 2j, 1 + 2j, 3], 1e-9)
    assert _close(EX2_P @ EX2_M0 @ np.linalg.inv(EX2_P), EX2_J, 1e-12)
    X2 = ex2_flow((1.0, 2.0, 0.5), np.array([0.3]))
    assert _close(X2[0], __import__("scipy.linalg").linalg.expm(0.3 * EX2_J) @ np.array([1.0, 2.0, 0.5]), 1e-10)
    m = ex3()
    assert _close(m.eig("E"), [-1, -4j, 4j], 1e-9)
    ts = np.linspace(0, 6, 7)
    s = solve_ivp(lambda _, u: m.fs(*u), (0, 6), [0.8, 0.8, 0.8], t_eval=ts, method="DOP853", rtol=1e-11, atol=1e-12)
    assert _close(s.y.T, ex3_solution(ts), 1e-8)
    assert _close(ex3_ellipse(5)[-1], ex3_ellipse(5)[0], 1e-12)
    C_, x_ = sp.symbols("C x")
    ys = C_ * sp.exp(1 / x_)
    assert sp.simplify(sp.diff(ys, x_) * x_ ** 2 + ys) == 0                                    # 書上錯誤 2：y = Ce^{1/x} 滿足 x² dy/dx = −y
    neg = sp.Symbol("h", positive=True)                                                       # x = −h，h → 0⁺
    for k in (0, 1, 2, 3):
        assert sp.limit(sp.diff(sp.exp(1 / x_), x_, k).subs(x_, -neg), neg, 0) == 0            # 每一階導數在 0⁻ 都是 0，所以 C^∞ 接得上
    z2 = C_ * sp.exp(2 / x_)
    assert sp.simplify(sp.diff(z2, x_) * x_ ** 2 + 2 * z2) == 0                                # 第三個方向 z = Ce^{2/x} 同理
    m = ex4()
    s = solve_ivp(lambda _, u: m.fs(*u), (0, 3), [-1.0, 0.7 * np.exp(-1.0), 0.0], t_eval=[3.0], method="DOP853", rtol=1e-11, atol=1e-13)
    assert abs(s.y[1, -1] - 0.7 * np.exp(1 / s.y[0, -1])) < 1e-8                               # 軌跡留在 y = 0.7e^{1/x} 上
    s = solve_ivp(lambda _, u: m.fs(*u), (0, 2), [-1.0, 0.5, 0.3], t_eval=[2.0], method="DOP853", rtol=1e-11, atol=1e-13)
    assert _close(s.y[:, -1], ex4_solution(np.array([2.0]), (-1.0, 0.5, 0.3))[0], 1e-8)        # x = 1/(C₁ − t)、y = C₂e^{−t}、z = C₃e^{−2t}
    t_, C1, C2, C3 = sp.symbols("t C1 C2 C3")
    yy = C2 * sp.exp(-t_) + C1 ** 2 * (sp.exp(-t_) - sp.exp(-2 * t_))
    zz = C3 * sp.exp(t_) + C1 ** 2 / 3 * (sp.exp(t_) - sp.exp(-2 * t_))
    xx = C1 * sp.exp(-t_)
    assert sp.simplify(sp.diff(yy, t_) + yy - xx ** 2) == 0 and sp.simplify(sp.diff(zz, t_) - zz - xx ** 2) == 0
    assert _close(_sorted_c(ex5().eig("O")), [-1, -1, 1])
    assert ex5_solution(np.array([20.0]), (1.5, 0.3, -0.75))[0] @ np.ones(3) < 1e-6            # z = −x²/3 上走回原點
    assert abs(ex5_solution(np.array([20.0]), (1.5, 0.3, -0.74))[0, 2]) > 1e3                   # 差一點就飛走
    assert _close(_sorted_c(ex4().eig("O")), [-2, -1, 0])
    m = ex6()
    Xa = ex6_solution(np.array([3.0]), 0.5, 0.2, 1.0)[0]
    s = solve_ivp(lambda _, u: m.fs(*u), (0, 3), [0.5 * np.cos(0.2), 0.5 * np.sin(0.2), 1.0], method="DOP853", rtol=1e-11, atol=1e-12)
    assert _close(s.y[:, -1], Xa, 1e-8)
    s = solve_ivp(lambda _, u: m.fs(*u), (0, 30), [0.0, 0.0, 1.0], method="DOP853", rtol=1e-11, atol=1e-13)   # 書上錯誤 3：z 軸上走向原點
    assert np.linalg.norm(s.y[:, -1]) < 1e-9
    s = solve_ivp(lambda _, u: m.fs(*u), (0, 30), [1e-3, 0.0, 1.0], method="DOP853", rtol=1e-11, atol=1e-13)
    assert abs(np.hypot(s.y[0, -1], s.y[1, -1]) - 1) < 1e-6
    a, b, c = sp.symbols("a b c")
    F7 = ex7().fs(x, y, z)
    V7 = a * x ** 2 + b * y ** 2 + c * z ** 2
    assert sp.expand(sum(sp.diff(V7, v) * f for v, f in zip((x, y, z), F7)) - (2 * (a - b + c) * x * y * z + 2 * (b - 2 * a) * x * y)) == 0
    F8 = ex8().fs(x, y, z)
    V8 = x ** 2 + y ** 2 + z ** 2
    assert sp.expand(sum(sp.diff(V8, v) * f for v, f in zip((x, y, z), F8)) + 2 * (x ** 4 + y ** 4 + x ** 2 * z ** 2 + x ** 2 * y ** 2 + z ** 6)) == 0
    q7 = card_values("ex7")["ex7"]
    assert q7["Vspread"] < 1e-8
    assert abs(q7["T"] - 10.925) < 0.01 and q7["closure"] < 1e-3, q7
    q8 = card_values("ex8")["ex8"]
    assert q8["monotone"] and q8["Vend"] < q8["V0"] / 10
    assert _close(_sorted_c(q8["eig"]), [-1j, 0, 1j], 1e-9)                                   # 原點不是雙曲的：線性化判斷不了
    q = card_values("cross")["cross"]
    assert len(q["points"]) == 2 and min(a_[2] - a_[3] for a_ in q["points"]) > 15, q          # 投影交叉、三維差很遠
    stamp("例 8.1–8.8")

    # 3. Rössler
    R = card_values("rossler")["rossler"]
    r = R[2.3]
    assert r["period"] == 1 and _close(r["heights"], [4.41], 0.01) and abs(r["T"] - 5.73) < 0.01 and _close(r["exps"], [0, -0.083, -1.885], 0.01), r
    r = R[3.3]
    assert r["period"] == 2 and _close(r["heights"], [4.91, 6.68], 0.01) and abs(r["T"] - 11.53) < 0.01 and _close(r["exps"], [0, -0.269, -2.677], 0.012), r
    r = R[5.3]
    assert r["period"] == 3 and _close(r["heights"], [4.00, 7.16, 10.66], 0.015) and abs(r["T"] - 17.4) < 0.05 and _close(r["exps"], [0, -0.035, -4.901], 0.012), r
    r = R[6.3]
    assert r["period"] is None and _close(r["exps"], [0.087, 0, -6.007], 0.012) and abs(r["xmin"] + 10.05) < 0.2 and abs(r["xmax"] - 12.57) < 0.2 and abs(r["zmax"] - 27.7) < 1.0, r
    for c in (2.3, 3.3, 5.3):
        assert R[c]["closure"] < 1e-3, (c, R[c]["closure"])
    for c in (2.3, 3.3, 5.3, 6.3):
        assert abs(R[c]["sum"] - R[c]["div_mean"]) < 0.01, c                                  # 和＝散度的平均
    lam3 = benettin(rossler(6.3), (1.0, 1.0, 1.0), 6000.0)
    assert abs(lam3 - 0.087) < 0.02, lam3
    Q = rossler_route()
    want = {2.8: 1, 2.83: 2, 3.8: 2, 3.9: 4, 4.1: 4, 4.15: 8, 4.2: 16, 5.2: 3, 5.3: 3, 5.4: 6}
    for c, n in want.items():
        assert Q["period"][list(Q["c"]).index(c)] == n, (c, Q["period"])
    for c in (4.25, 4.3, 6.3):
        assert Q["lam1"][list(Q["c"]).index(c)] > 0.01, c
    assert Q["n_heights"][list(Q["c"]).index(6.0)] <= 12 and Q["lam1"][list(Q["c"]).index(6.0)] < 0.01   # c = 6.0 是窗：峰值只剩 9 群（前後的 c 有上百種）
    V = card_values("exps")["exps"]
    assert abs(V["mean_x"] + 0.2 - 6.3 - R[6.3]["sum"]) < 0.01 and _close(V["r10"], [-0.596, -0.596, -12.47], 0.01), V["mean_x"]   # 和＝⟨x⟩ + a − c；穩定平衡點的指數＝特徵值的實部
    V = card_values("sens")["sens"]
    assert abs(V["t01"] - 36.0) < 0.15 and abs(V["t1"] - 56.2) < 0.15 and abs(V["t5"] - 73.3) < 0.15, V
    V = card_values("blob")["blob"]
    assert V[5.3]["max"] < 4.0 and V[6.3]["at100"] > 20.0 and V[5.3]["at200"] < 1.0, V              # 週期的團不散，混沌的團鋪滿
    od = orbit_diagram()
    for c in (2.5, 3.3, 5.3):                                                                  # 快取對短版重算
        pk, _ = _rossler_peaks(c)
        assert _close(np.sort(od["peak"][np.abs(od["c"] - c) < 1e-3]), np.sort(pk), 1e-3), c
    stamp("Rössler")

    # 4. Lorenz
    assert abs(lorenz_rO() - 470 / 19) < 1e-12 and abs(470 / 19 - 24.74) < 0.01
    V = card_values("lorenz")["lorenz"]
    assert _close(V["C"], (8.485, 8.485, 27), 1e-3) and _close(V["eig_C"], [-13.85, 0.094 - 10.19j, 0.094 + 10.19j], 0.006), V["eig_C"]
    assert _close(V["eig_O"], [-22.83, -2.667, 11.83], 0.005), V["eig_O"]
    assert _close(V["exps"], [0.906, 0, -14.57], 0.02) and abs(V["sum"] + 13.667) < 0.01, V["exps"]
    lamB = benettin(lorenz(28.0), (1.0, 1.0, 1.0), 3000.0, trans=100.0)
    assert abs(lamB - 0.906) < 0.02, lamB
    V = card_values("two")["two"]
    assert abs(V["t_sep"][5.0] - predict_table()["mean"][3]) < 0.2, V
    V = card_values("rpath")["rpath"]
    assert abs(V["t22"] - 347.2) < 1 and V["flips22"] == 122, (V["t22"], V["flips22"])
    assert abs(V["eig"][24.0] + 0.0225) < 2e-3 and abs(V["eig"][25.0] - 0.0079) < 2e-3 and abs(V["eig"][24.74]) < 3e-3, V["eig"]
    assert abs(V["node_focus"] - 1.35) < 0.01 and abs(V["rH"] - 13.93) < 0.02, (V["node_focus"], V["rH"])
    assert V["chaos"]["flips_last"] > 50 and V["rest"]["dfinal"] < 0.5 and V["rest"]["flips"] == 0, V
    V = card_values("map")["map"]
    assert abs(V["zmin"] - 30.4) < 0.3 and abs(V["zmax"] - 46.87) < 0.1 and abs(V["cusp"][0] - 38.55) < 0.1 and abs(V["slope_left"] - 1.50) < 0.03 and abs(V["slope_right"] + 1.52) < 0.03, V
    assert V["min_abs_left"] > 1.0 and V["min_abs_right"] > 1.0, V
    V = predict_table()
    assert (np.diff(V["mean"]) > 0).all() and abs(V["step_100"] - V["theory_100"]) < 0.5, V
    for e, want_t in zip(PREDICT_EPS, (15.6, 19.4, 27.9, 33.2, 35.0)):                          # §0 的單條值：起點 (0, 1, 1.05)（雜訊大，不上表）
        t_, A_, B_ = pair(lorenz(28.0), (0.0, 1.0, 1.05), (0.0, e, 0.0), 50.0, 25001)
        assert abs(t_[np.argmax(np.linalg.norm(A_ - B_, axis=1) > 5)] - want_t) < 0.2, (e, want_t)
    T_short = _sep_times(LORENZ, attractor_points(lorenz(28.0), 20), np.array([0.0, 1e-6, 0.0]), lorenz(28.0).p, 0.002, 40000, 5.0)
    assert np.allclose(T_short, np.load(CACHE / "predict.npz")["T"][2][:20], atol=1e-3)         # 快取對短版重算
    for r_, lo, hi in ((22.0, 30, 150), (23.0, 100, 400), (23.5, 800, 4000)):
        q = transient_life(r_)
        assert lo < q["median"] < hi, (r_, q)
    T_short = np.abs(_life(22.0, 6, 3))
    assert np.allclose(T_short, np.abs(np.load(CACHE / "transient.npz")["r2"])[:6], atol=0.02)
    q = {r_: intermittent(r_) for r_ in (166.0, 166.1, 166.2, 166.5, 167.0)}
    assert q[166.0]["lam"] > 0.999 and q[166.0]["bursts"] == 0, q[166.0]
    assert 25 < q[166.1]["gap"] < 45 and 12 < q[166.2]["gap"] < 21 and 8 < q[166.5]["gap"] < 14 and 6 < q[167.0]["gap"] < 12, q
    V = card_values("chen")["chen"]
    assert _close(V["C"], (np.sqrt(63), np.sqrt(63), 21), 1e-9) and _close(V["exps"], [2.02, 0, -12.02], 0.06) and abs(V["sum"] + 10) < 0.02, V
    stamp("Lorenz、Chen")

    # 5. Chua
    V = card_values("chua")["chua"]
    assert _close(V["P"], (1.5, 0, -1.5), 1e-12)
    assert _close(V["eig_P"], [-5.91, 0.312 - 4.30j, 0.312 + 4.30j], 0.01) and _close(V["eig_O"], [-1.13 - 3.85j, -1.13 + 3.85j, 3.40], 0.01), (V["eig_P"], V["eig_O"])
    assert abs(V["xmax"] - 2.278) < 0.02 and abs(V["ymax"] - 0.399) < 0.01 and abs(V["zmax"] - 3.59) < 0.03 and _close(V["exps"], [0.382, 0, -4.137], 0.03) and 230 < V["crossings"] < 290, V
    assert abs(V["sum"] - V["div_mean"]) < 0.02, V
    x_ = 1.5
    assert abs(x_ + chua_g(x_)) < 1e-12                                                       # x + g(x) = 0
    q = {float(a): chua_sweep(float(a)) for a in (7.5, 8.25, 8.5, 8.75, 9.0, 9.25, 11.0)}
    assert q[7.5]["period"] == 1 and q[8.25]["period"] == 1 and q[8.5]["period"] == 2 and q[7.5]["xmin"] > 0, q[8.5]
    assert not q[9.0]["both"] and abs(q[9.0]["xmin"] + 0.27) < 0.03 and abs(q[9.0]["xmax"] - 2.22) < 0.03 and abs(q[9.0]["lam1"] - 0.21) < 0.05, q[9.0]
    assert q[9.25]["both"] and abs(q[9.25]["xmax"] - 2.24) < 0.05 and abs(q[9.25]["lam1"] - 0.32) < 0.05 and abs(q[11.0]["lam1"] - 0.50) < 0.06, q[11.0]
    qq = chua_route()
    assert _close(qq["lam1"][list(qq["a"]).index(9.0)], q[9.0]["lam1"], 1e-6)                  # 快取對重算
    assert chua_jump() == (9.12, 9.14), chua_jump()
    assert chua_sweep(8.75)["period"] == 8 and 0.1 < chua_sweep(9.14)["lam1"] < 0.45, chua_sweep(9.14)["lam1"]
    stamp("Chua")

    # 6. BZ
    k1, k2, k3, k4, k5, a_, b_, Cc = sp.symbols("k1 k2 k3 k4 k5 a b C", positive=True)
    X_, Y_, Z_ = sp.symbols("X Y Z", positive=True)
    e1 = k5 * b_ / (k3 * a_)
    e2 = 2 * k5 * k4 * b_ / (k2 * k3 * a_)
    q_ = 2 * k1 * k4 / (k2 * k3)
    diffs = {}
    for name, sx in (("k5", k5 * a_ / (2 * k4)), ("k3", k3 * a_ / (2 * k4))):                  # 書上錯誤 4
        xx = sx * X_
        yy = k3 * a_ * Y_ / k2
        zz = (k3 * a_) ** 2 * Z_ / (k5 * k4 * b_)
        dx = k1 * a_ * yy - k2 * xx * yy + k3 * a_ * xx - 2 * k4 * xx ** 2
        dy = -k1 * a_ * yy - k2 * xx * yy + Cc * k5 * b_ * zz / 2
        dz = 2 * k3 * a_ * xx - k5 * b_ * zz
        diffs[name] = [sp.simplify(dx / sx / (k5 * b_) - (q_ * Y_ - X_ * Y_ + X_ * (1 - X_)) / e1), sp.simplify(dy / (k3 * a_ / k2) / (k5 * b_) - (-q_ * Y_ - X_ * Y_ + Cc * Z_) / e2), sp.simplify(dz / ((k3 * a_) ** 2 / (k5 * k4 * b_)) / (k5 * b_) - (X_ - Z_))]
    assert diffs["k3"] == [0, 0, 0] and diffs["k5"][0] != 0 and diffs["k5"][2] != 0, diffs
    V = card_values("bz")["bz"]
    assert abs(V["A"][0] - 0.1365) < 5e-5 and V["kind_O"] == "saddle" and V["kind_A"] == "unstable node", V
    assert _close(np.sort(V["eig_O"].real), [-1.91, 20.91], 0.006) and _close(np.sort(V["eig_A"].real), [0.503, 10.49], 0.006), (V["eig_O"], V["eig_A"])
    assert abs(V["period"] - 3.338) < 0.002 and abs(V["period_fft"] - V["period"]) < 0.02 and abs(V["xmin"] - 0.0107) < 3e-4 and abs(V["xmax"] - 0.778) < 2e-3 and abs(V["zmin"] - 0.048) < 1e-3 and abs(V["zmax"] - 0.332) < 1e-3, V
    assert abs(V["left"] - 0.70) < 0.02 and abs(V["t_right"] - 0.28) < 0.03 and abs(V["t_left"] - 0.32) < 0.03 and V["speedX"] > 5 * V["speedZ"], V     # 書上錯誤 5
    V = card_values("bz3")["bz3"]
    assert _close(V["t_spike"], [7.56, 16.66, 25.76, 34.86, 43.96], 0.02) and abs(V["T"] - 9.10) < 0.01 and abs(V["Xmax"] - 0.953) < 0.002 and abs(V["Ymax"] - 2389) < 3 and abs(V["Zmax"] - 0.279) < 0.002, V
    stamp("BZ")

    # 7. 習題 8.1–8.3、8.5–8.8（書上錯誤 6–8）
    w, v = np.linalg.eigh(np.array([[1.0, 0, -4], [0, 5, 4], [-4, 4, 3]]))
    assert _close(w, [-3, 3, 9], 1e-9)
    assert _close(_sorted_c(np.linalg.eigvals(np.array([[1.0, 0, 2], [0, 1, -3], [0, 2, 1]]))), [1 - 1j * np.sqrt(6), 1, 1 + 1j * np.sqrt(6)], 1e-9)
    lam, kk, Y = sp.symbols("lambda k y", positive=True)                                       # 習題 8.4：一般的 y 方程式（書上錯誤 7）
    assert sp.expand((lam * Y + 2 * Y * (1 + Y) - kk * (1 + Y)) - (2 * Y ** 2 + (2 + lam - kk) * Y - kk)) == 0
    sol = sp.solve(2 * Y ** 2 + (2 + lam - 4) * Y - 4, Y)
    assert any(sp.simplify(s - ((2 - lam) + sp.sqrt((2 - lam) ** 2 + 32)) / 4) == 0 for s in sol)
    F5 = (-x - y ** 2 + x * z - x ** 3, -y + z ** 2 + x * y - y ** 3, -z + x ** 2 + y * z - z ** 3)
    Vd = sum(2 * v_ * f for v_, f in zip((x, y, z), F5))
    assert sp.expand(Vd + 2 * (x ** 2 + y ** 4 + (y - z ** 2) ** 2 + (z - x ** 2) ** 2)) == 0     # 書上錯誤 8：少了因子 2
    M_, k1o, k2o, k3o, k4o = 9e17, 3e-12, 1.22e-33, 5.5e-4, 6.86e-16

    def ozone(_, w_):
        a1, a2, a3 = w_
        return [2 * k1o * a2 + k3o * a3 - k2o * a1 * a2 * M_ - k4o * a1 * a3, k3o * a3 + 2 * k4o * a1 * a3 - k1o * a2 - k2o * a1 * a2 * M_, k2o * a1 * a2 * M_ - k3o * a3 - k4o * a1 * a3]
    s = solve_ivp(ozone, (0, 1e8), [4e16, 2e16, 2e16], method="Radau", rtol=1e-8, atol=1e-2)
    assert np.allclose(s.y[:, -1], [4.6805e7, 6.999e16, 6.5395e12], rtol=2e-4), s.y[:, -1]
    P = np.array([1, 3, 3]) / 14
    Rm = np.array([[-2.0, 1, -5], [-5, -2, -1], [1, -3, -2]])
    assert _close(_sorted_c(np.linalg.eigvals(np.diag(P) @ Rm)), [-1, -0.567j, 0.567j], 1e-3)
    f3 = lambda _, w_: [w_[0] * (1 - 2 * w_[0] + w_[1] - 5 * w_[2]), w_[1] * (1 - 5 * w_[0] - 2 * w_[1] - w_[2]), w_[2] * (1 + w_[0] - 3 * w_[1] - 2 * w_[2])]  # noqa: E731
    s = solve_ivp(f3, (0, 400), [0.1, 0.2, 0.2], t_eval=np.linspace(300, 400, 4001), method="LSODA", rtol=1e-9, atol=1e-11)
    cc = np.corrcoef(s.y)
    assert abs(s.y.sum(axis=0) - 0.5).max() < 1e-3 and abs(cc[0, 1] + 0.36) < 0.03 and abs(cc[1, 2] + 0.75) < 0.03, cc          # 書上錯誤 6：不是同相
    A_, al, ga, mu_, Bb = 0.18, 35.84, 100.0, 0.02, 1800.0

    def seir(t, w_):
        S, E, I = w_
        be = Bb * (1 + A_ * np.cos(2 * np.pi * t))
        return [mu_ * (1 - S) - be * S * I, be * S * I - (mu_ + al) * E, al * E - (mu_ + ga) * I]
    for w0, want_s in (((0.065, 0.00075, 0.00025), {0.0534, 0.0652}), ((0.038, 3.27e-8, 1.35e-8), {0.0647, 0.038, 0.057, 0.0757})):
        s = solve_ivp(seir, (0, 300), w0, method="LSODA", rtol=1e-9, atol=1e-13, t_eval=np.arange(280, 300.001, 1.0))
        got = np.round(s.y[0], 3)
        assert all(np.abs(got - v_).min() < 0.002 for v_ in want_s) and len(np.unique(got)) <= len(want_s) + 1, (got, want_s)
    stamp("習題")

    # 8. 書上文字的核對（找不到 md 就略過）
    t = verify_book_text()
    if t is not None:
        assert all(t.values()), [k for k, v_ in t.items() if not v_]
    print(f"ds_chaos 全部驗證通過（{time.perf_counter() - t0:.1f} 秒）")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
