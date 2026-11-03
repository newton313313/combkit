# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_hamilton.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_hamilton.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 6 章 Hamiltonian Systems, Lyapunov Functions, and Stability 的數學
（純 Python＋numpy／scipy，不 import manim；sympy 只在 check() 裡用。第 8、9、20 章再擴充）。
式子、頁碼、參數來源與書上的錯誤見 ref\md\ch06_formulas.md（相對於 C:\mypython\manim\projects\lynch_ds）。

模型物件（Model 的子類別，和 ds_limit 相同的介面：m.f、m.fs、m.jac、m.eqs、m.box、m.tex、m.labels、m.kind(name)）
    EnergyModel：由一個函數 E(x, y) 產生流。mode="hamilton"：ẋ = E_y、ẏ = −E_x；mode="gradient"：ẋ = −E_x、ẏ = −E_y
        m.E(x, y)（別名 m.H、m.V，向量化）、m.dE(x, y) -> (E_x, E_y)、m.d2E(x, y) -> (E_xx, E_xy, E_yy)、m.etex（E 的 LaTeX）
        m.hess(p) -> 2×2、m.morse(p 或名字) -> "min"｜"max"｜"saddle"｜"degenerate"、m.table() -> dict 名字 -> dict(p, E, morse, kind, zh, eig)
    hamiltonian(key, zh, page, tex, E, dE, d2E, eqs, box, ...)、gradient(...)    兩個建構函式
    pendulum(g_l=5)   式 (6.3)  θ̇ = φ、φ̇ = −(g/l) sin θ；Program 06a 的 g/l = 5；軸 (θ, φ)；eqs O、S（(π,0)）、"S-"、"O+"、"O-"
    ex1a()   例 6.1(a) ẋ = y、ẏ = x + x²              ex1b()   例 6.1(b) ẋ = y + x² − y²、ẏ = −x − 2xy（eqs O、A、B、C）
    exer1()  習題 6.1 ẋ = y、ẏ = x − x³               ex2()    例 6.2 ẋ = x − x³、ẏ = −y（和 exer1 同一個函數 DW_E，一個沿等高線走，一個往下走）
    exer4()  習題 6.4 ẋ = y(y² − 1)、ẏ = x(1 − x²)；eqs O、"E"…；另有 exer4_E2(x, y) = ¼[(x²−1)²+(y²−1)²] − ½（同一個 H 的平方和寫法）
    Lyapunov 例子（Model，多了 m.V(x, y)、m.dV(x, y) -> (V_x, V_y)、m.Vdot(x, y)、m.vtex）
    ex3()    例 6.3 ẋ = −y³、ẏ = x³、V = x⁴ + y⁴        ex4()    例 6.4 ẋ = y、ẏ = −x − y(1 − x²)、V = x² + y²
    ex5()    例 6.5、V = 2x² + 3y²                     ex6()    例 6.6、V = x² + y²
    exer6()  習題 6.6、V = (1 − W)²，W = 4x² + y²       exer8()  習題 6.8、V = x² + y²
    damped_pendulum(c=0.15, g_l=1)  習題 6.3 θ̈ + cθ̇ + (g/l) sin θ = 0；m.H(θ, φ)、m.V(θ, φ) = H + g/l（在原點為 0）、m.Vdot = −cφ²

單擺
    pendulum_period(A, g_l=5)        4K(sin²(A/2))/ω（完全橢圓積分）；pendulum_period_ode(A, g_l=5)  數值（1/4 週期的事件法，第二種算法）
    pendulum_rotation_period(phi0, g_l=5)   轉圈：θ 走 2π 的時間（積分 ∫dθ/φ）；pendulum_rotation_ode 數值
    pendulum_separatrix(g_l=5, n=400) -> (N,2)    上半支 φ = 2ω cos(θ/2)，θ∈[−π, π]
    pendulum_sep_motion(t, g_l=5) -> (θ, φ)       解析解 θ = 2 arctan(sinh ωt)、φ = 2ω sech ωt（畫面上走分界線）
    damped_final(phi0, theta0=0, c=0.15) -> k     最後停在 θ = 2kπ；damped_thresholds(c=0.15, k_max=5) -> [φ_1, φ_2, …]：θ = 0 起跳、停在 2kπ 的最小 φ₀（二分法）
    damped_ws(k, c=0.15, lim=40) -> (N,2)         鞍點 ((2k−1)π, 0) 從左上方進來的穩定流形（第 k 條條紋的下緣）
    damped_stripes(box, n=(240,120), c=0.15) -> (xs, ys, L)   L[j, i]＝(xs[i], ys[j]) 最後停的 k（有快取；約 1–3 秒）

積分與流形（一律 LSODA＋終止事件，不會當掉）
    safe_orbit(m, z0, t_end, lim=50, n=1500, box=None, budget=400000) -> (t, X, status)
        status："end"、"escape"（出了 |x|,|y| ≤ lim 或 box）、"budget"（右邊函式呼叫次數用完）。t 等距，可直接給 plane.flow_dots。t_end < 0 往回積
    stable_manifold(m, saddle, eps=1e-6, t_max=60, lim=30, n=1200) -> [X₊, X₋]   反向積分的兩支，第 0 點是鞍點，依弧長等距
    unstable_manifold(...)           同上（正向）
    basin_grid(m, box, n, targets, t_end=60, dt=0.01, lim=50, tol=0.3, settle=None) -> (xs, ys, L)
        向量化 RK4。L[j, i]＝targets 的索引；NO_CONV（−1000）未收斂、ESCAPED（−1001）逃逸（標籤可以是負的，例如阻尼單擺的井 k < 0）。settle(x, y) -> 布林陣列（提早結束），label(x, y) 取 settle 時的標籤
    flow_patch(m, center, r, t_end, n_ring=72, n_t=241, dt=0.005) -> (ts, P)   P (n_t, n_ring, 2)：一個小圓隨流變形；patch_area(P) -> (n_t,) 鞋帶公式
    in_polygon(px, py, poly) -> 布林陣列    lie(dV, m, x, y)  ∇V·f；lie_num(V, m, x, y, h=1e-5)  數值差分

第 6.1 節的幾何
    ex1a_homoclinic(n=400) -> (N,2)  同宿軌道閉曲線（H = 0，左端 x = −3/2）；EX1A_TIP = −1.5
    ex1b_factor(x, y)                −⅓(y+½)(y−√3x−1)(y+√3x−1) + ⅙（和 H 相等）；ex1b_triangle() -> A, B, C
第 6.2 節的 Lyapunov
    ex3_period(r)                    Beta(¼, ¼)/r²（公式）；ex3_period_ode(r) 數值；ex3_curve(r, n=400) -> (N,2)  x⁴ + y⁴ = r⁴（|x|=r cos^{1/2}θ…）
    ex4_cycle() -> (N,2)             推的環（van der Pol ε=1 的環對 x 軸鏡射，來自 ds_limit）；ex4_boundary()  x 軸上吸引的邊界（二分法，2.0086）
    ex5_ellipse(n=240)               2x² + 3y² = 12；ex5_basin(xmax=8, n=800) -> (N,2)  真正的吸引域（閉多邊形）；ex5_upper(xmax=8, n=800)  上緣，由左到右
    center_manifold_ex5(t, y0=1)     y ≈ (y0⁻⁴ + 3t)^(−1/4)（x = 0 出發，中心流形上的慢）；ex5_cm(y) = −3y³/8
    ex6_circle(n=240)                圓 r = ½；ex6_basin(box=((-4,1.5),(-4,1.5)), n=800) -> (N,2)  框內真正的吸引域；ex6_ws() -> [上支, 下支]
    exer6_W(x, y)、exer6_cycle(n=400)  橢圓 W = 1；EXER6_T = 4π/√3
Hopfield（例 6.7）
    hopfield(gamma=0.7)   Model（x, y）；hopfield_g(x, gamma)  a = (2/π) arctan(γπx/2)；hopfield_one(x, gamma)  −x + 2g(x)
    hopfield_xstar(gamma) x* > 0（γ ≤ ½ 時 0）；hopfield_V(a1, a2, gamma)；hopfield_fixed(gamma) -> list[dict(name, p, a, V, kind, zh, stable, eig)]
    hopfield_recall(z0, gamma=0.7, t_end=20, n=600) -> (t, X, A, V)   X 神經元狀態、A 輸出 (a1, a2)、V 沿軌跡

給場景的數字
    card_values(*parts) -> dict    不給 parts 就全算（約 15 秒）；parts：pendulum、ex1a、ex1b、exer1、exer4、area、ex2、ex3、ex4、damped、ex5、ex6、exer6、exer8、hopfield；
                                   除 damped（約 3 秒）都在 1 秒內；場景的 check_math() 只取自己要的 part（例 V = DH.card_values("ex5")["ex5"]）；process 內有快取
    verify_book_text(md_dir=None)  書上錯誤的原文核對（讀 ref\md；找不到資料夾回傳 None）

check()：plan_ch06 §0 的每個數字、書上錯誤 1、2、3、6，兩種獨立算法（橢圓積分 vs 事件法、Beta 函數 vs 事件法、sympy vs 差分、LSODA vs RK4、穩定流形 vs 二分法、公式 vs 面積）；
`python utils/ds_hamilton.py` 印出「ds_hamilton 全部驗證通過」（約 40 秒）。
"""
import math
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import beta as beta_fn
from scipy.special import ellipk

try:                                    # lynch_ds：codes/utils/ds_hamilton.py；combkit：combkit/ds_hamilton.py
    from . import ds_core as C
    from . import ds_limit as DL
    from . import ds_species as SP
except ImportError:
    try:
        from .. import ds_core as C  # type: ignore
        from .. import ds_limit as DL  # type: ignore
        from .. import ds_species as SP  # type: ignore
    except (ImportError, ValueError):   # 直接執行 python utils/ds_hamilton.py
        import ds_core as C  # type: ignore
        import ds_limit as DL  # type: ignore
        import ds_species as SP  # type: ignore

Model = SP.Model
SQ3 = math.sqrt(3.0)
PI = math.pi


# ============================================================ 模型
class EnergyModel(Model):
    """由一個函數 E 產生的流：hamilton 沿等高線走、gradient 沿 −∇E 往下走。"""

    def __init__(self, key, zh, page, tex, E, dE, d2E, eqs, box, mode, params=None, labels=("x", "y"), etex=""):
        self.E, self.dE, self.d2E, self.mode, self.etex = E, dE, d2E, mode, etex
        if mode == "hamilton":
            def fs(x, y):
                a, b = dE(x, y)
                return b, -a

            def jac(x, y):
                a, b, c = d2E(x, y)
                return [[b, c], [-a, -b]]
        else:
            def fs(x, y):
                a, b = dE(x, y)
                return -a, -b

            def jac(x, y):
                a, b, c = d2E(x, y)
                return [[-a, -b], [-b, -c]]
        super().__init__(key, zh, page, tex, fs, jac, eqs, box, params or {}, labels)

    def H(self, x, y):
        return self.E(x, y)

    def V(self, x, y):
        return self.E(x, y)

    def hess(self, p):
        a, b, c = self.d2E(float(p[0]), float(p[1]))
        return np.array([[a, b], [b, c]], dtype=float)

    def morse(self, p):
        q = self.eqs[p] if isinstance(p, str) else p
        w = np.linalg.eigvalsh(self.hess(q))
        if min(abs(w)) < 1e-9:
            return "degenerate"
        return "min" if w.min() > 0 else ("max" if w.max() < 0 else "saddle")

    def table(self):
        out = {}
        for name, p in self.eqs.items():
            k = self.kind(name)
            out[name] = dict(p=p, E=float(self.E(*p)), morse=self.morse(name), kind=k["kind"], zh=k["zh"], eig=k["eig"])
        return out


def hamiltonian(key, zh, page, tex, E, dE, d2E, eqs, box, **kw):
    return EnergyModel(key, zh, page, tex, E, dE, d2E, eqs, box, "hamilton", **kw)


def gradient(key, zh, page, tex, E, dE, d2E, eqs, box, **kw):
    return EnergyModel(key, zh, page, tex, E, dE, d2E, eqs, box, "gradient", **kw)


def _lyap(m, V, dV, Vdot, vtex):
    m.V, m.dV, m.Vdot, m.vtex = V, dV, Vdot, vtex
    return m


# ------------------------------------------------------------ 單擺
PEND_GL = 5.0


def pendulum(g_l=PEND_GL):
    def E(th, ph):
        return ph * ph / 2 - g_l * np.cos(th)

    def dE(th, ph):
        return g_l * np.sin(th), ph

    def d2E(th, ph):
        return g_l * np.cos(th), 0.0, 1.0
    tex = (r"\dot\theta=\phi", r"\dot\phi=-\frac{g}{l}\sin\theta")
    eqs = {"O": (0.0, 0.0), "S": (PI, 0.0), "S-": (-PI, 0.0), "O+": (2 * PI, 0.0), "O-": (-2 * PI, 0.0)}
    return hamiltonian("6.3", "單擺", 147, tex, E, dE, d2E, eqs, ((-10.0, 10.0), (-4.0, 4.0)), params={"g_l": g_l},
                       labels=(r"\theta", r"\phi"), etex=r"H=\frac{\phi^2}{2}-\frac{g}{l}\cos\theta")


def pendulum_period(A, g_l=PEND_GL):
    return 4.0 * float(ellipk(math.sin(A / 2) ** 2)) / math.sqrt(g_l)


def pendulum_period_ode(A, g_l=PEND_GL):
    def ev(t, z):
        return z[0]
    ev.terminal, ev.direction = True, -1
    s = solve_ivp(lambda t, z: [z[1], -g_l * math.sin(z[0])], (0.0, 1e4), [A, 0.0], method="LSODA", events=ev, rtol=1e-10, atol=1e-12)
    return 4.0 * float(s.t_events[0][0])


def pendulum_rotation_period(phi0, g_l=PEND_GL):
    E0 = phi0 * phi0 / 2 - g_l
    assert E0 > g_l
    return float(quad(lambda th: 1.0 / math.sqrt(2 * (E0 + g_l * math.cos(th))), 0.0, 2 * PI, epsabs=1e-11, epsrel=1e-11)[0])


def pendulum_rotation_ode(phi0, g_l=PEND_GL):
    def ev(t, z):
        return z[0] - 2 * PI
    ev.terminal = True
    s = solve_ivp(lambda t, z: [z[1], -g_l * math.sin(z[0])], (0.0, 1e3), [0.0, phi0], method="LSODA", events=ev, rtol=1e-10, atol=1e-12)
    return float(s.t_events[0][0])


def pendulum_separatrix(g_l=PEND_GL, n=400):
    th = np.linspace(-PI, PI, n)
    return np.column_stack([th, 2 * math.sqrt(g_l) * np.cos(th / 2)])


def pendulum_sep_motion(t, g_l=PEND_GL):
    w = math.sqrt(g_l)
    t = np.asarray(t, float)
    return 2 * np.arctan(np.sinh(w * t)), 2 * w / np.cosh(w * t)


def damped_pendulum(c=0.15, g_l=1.0):
    def fs(th, ph):
        return ph, -c * ph - g_l * np.sin(th)

    def jac(th, ph):
        return [[0.0, 1.0], [-g_l * math.cos(th), -c]]
    tex = (r"\dot\theta=\phi", r"\dot\phi=-0.15\phi-\sin\theta")
    m = Model("6.ex3", "阻尼單擺", 159, tex, fs, jac, {"O": (0.0, 0.0), "S": (PI, 0.0), "O+": (2 * PI, 0.0)},
              ((-5.0, 30.0), (-6.0, 6.0)), {"c": c, "g_l": g_l}, (r"\theta", r"\phi"))
    m.H = lambda th, ph: ph * ph / 2 - g_l * np.cos(th)
    m.dV = lambda th, ph: (g_l * np.sin(th), ph)
    m.V = lambda th, ph: ph * ph / 2 + g_l * (1 - np.cos(th))
    m.Vdot = lambda th, ph: -c * ph * ph
    m.vtex = r"V=\frac{\phi^2}{2}+1-\cos\theta"
    return m


def damped_final(phi0, theta0=0.0, c=0.15, g_l=1.0, t_max=4000.0):
    """從 (θ0, φ0) 出發，能量掉到 0.9 g/l 以下就困在井裡（H < g/l 的等高線是閉的）：回傳 k（停在 θ = 2kπ）。"""
    def ev(t, z):
        return z[1] * z[1] / 2 - g_l * math.cos(z[0]) - 0.9 * g_l
    ev.terminal, ev.direction = True, -1
    if ev(0.0, (theta0, phi0)) <= 0:
        return int(round(theta0 / (2 * PI)))
    s = solve_ivp(lambda t, z: [z[1], -c * z[1] - g_l * math.sin(z[0])], (0.0, t_max), [theta0, phi0], method="LSODA", events=ev, rtol=1e-9, atol=1e-11)
    assert len(s.t_events[0]), "沒有在 t_max 內進井"
    return int(round(float(s.y[0, -1]) / (2 * PI)))


_DAMP = {}


def damped_thresholds(c=0.15, k_max=5, g_l=1.0, tol=1e-6):
    """θ = 0 起跳、φ₀ 增大時最後的井 k 一格格增加；回傳 [φ_1, …, φ_kmax]：停在 2kπ 的最小 φ₀（二分法）。"""
    key = ("th", c, k_max, g_l)
    if key in _DAMP:
        return _DAMP[key]
    out, lo = [], 0.0
    for k in range(1, k_max + 1):
        hi = lo + 0.2
        while damped_final(hi, c=c, g_l=g_l) < k:
            hi += 0.2
        a = hi - 0.2
        while hi - a > tol:
            mid = (a + hi) / 2
            if damped_final(mid, c=c, g_l=g_l) < k:
                a = mid
            else:
                hi = mid
        out.append((a + hi) / 2)
        lo = out[-1]
    _DAMP[key] = out
    return out


def damped_ws(k, c=0.15, lim=45.0, n=1600, g_l=1.0):
    m = damped_pendulum(c, g_l)
    s = (2 * k - 1) * PI
    m.eqs = dict(m.eqs)
    a, b = stable_manifold(m, (s, 0.0), t_max=80.0, lim=lim, n=n, eps=1e-5)
    return a if a[len(a) // 8, 0] < s and a[len(a) // 8, 1] > 0 else b


def damped_stripes(box=None, n=(240, 120), c=0.15, g_l=1.0):
    key = ("st", box, n, c, g_l)
    if key in _DAMP:
        return _DAMP[key]
    m = damped_pendulum(c, g_l)
    box = box or m.box

    def settle(x, y):
        return y * y / 2 - g_l * np.cos(x) < 0.9 * g_l

    def label(x, y):
        return np.round(x / (2 * PI)).astype(int)
    r = basin_grid(m, box, n, None, t_end=400.0, dt=0.03, lim=1e4, settle=settle, label=label)
    _DAMP[key] = r
    return r


# ------------------------------------------------------------ 例 6.1
EX1A_TIP = -1.5


def ex1a():
    def E(x, y):
        return y * y / 2 - x * x / 2 - x ** 3 / 3

    def dE(x, y):
        return -x - x * x, y

    def d2E(x, y):
        return -1 - 2 * x, 0.0, 1.0
    tex = (r"\dot x=y", r"\dot y=x+x^2")
    return hamiltonian("6.1a", "例 6.1(a)", 149, tex, E, dE, d2E, {"O": (0.0, 0.0), "P": (-1.0, 0.0)}, ((-2.0, 2.0), (-2.0, 2.0)),
                       etex=r"H=\frac{y^2}{2}-\frac{x^2}{2}-\frac{x^3}{3}")


def ex1a_homoclinic(n=400):
    x = np.linspace(EX1A_TIP, 0.0, n)
    y = np.abs(x) * np.sqrt(np.maximum(1 + 2 * x / 3, 0.0))
    return np.vstack([np.column_stack([x, y]), np.column_stack([x[::-1], -y[::-1]])[1:]])


def ex1b():
    def E(x, y):
        return x * x / 2 + y * y / 2 + x * x * y - y ** 3 / 3

    def dE(x, y):
        return x + 2 * x * y, y + x * x - y * y

    def d2E(x, y):
        return 1 + 2 * y, 2 * x, 1 - 2 * y
    tex = (r"\dot x=y+x^2-y^2", r"\dot y=-x-2xy")
    eqs = {"O": (0.0, 0.0), "A": (0.0, 1.0), "B": (SQ3 / 2, -0.5), "C": (-SQ3 / 2, -0.5)}
    return hamiltonian("6.1b", "例 6.1(b)", 150, tex, E, dE, d2E, eqs, ((-2.0, 2.0), (-2.0, 2.0)),
                       etex=r"H=\frac{x^2}{2}+\frac{y^2}{2}+x^2y-\frac{y^3}{3}")


def ex1b_factor(x, y):
    return -(y + 0.5) * (y - SQ3 * x - 1) * (y + SQ3 * x - 1) / 3 + 1.0 / 6


def ex1b_triangle():
    q = ex1b().eqs
    return np.array(q["A"]), np.array(q["B"]), np.array(q["C"])


# ------------------------------------------------------------ 同一個函數的兩種流
def DW_E(x, y):
    return y * y / 2 - x * x / 2 + x ** 4 / 4


def _dw_d(x, y):
    return -x + x ** 3, y


def _dw_d2(x, y):
    return -1 + 3 * x * x, 0.0, 1.0


DW_EQS = {"O": (0.0, 0.0), "A": (-1.0, 0.0), "B": (1.0, 0.0)}
DW_TEX = r"E=\frac{y^2}{2}-\frac{x^2}{2}+\frac{x^4}{4}"


def exer1():
    return hamiltonian("6.ex1", "習題 6.1", 158, (r"\dot x=y", r"\dot y=x-x^3"), DW_E, _dw_d, _dw_d2, DW_EQS, ((-2.0, 2.0), (-2.0, 2.0)), etex=DW_TEX)


def ex2():
    return gradient("6.2", "例 6.2", 151, (r"\dot x=x-x^3", r"\dot y=-y"), DW_E, _dw_d, _dw_d2, DW_EQS, ((-2.0, 2.0), (-2.0, 2.0)), etex=DW_TEX)


def exer4():
    def E(x, y):
        return y ** 4 / 4 - y * y / 2 - x * x / 2 + x ** 4 / 4

    def dE(x, y):
        return -x + x ** 3, -y + y ** 3

    def d2E(x, y):
        return -1 + 3 * x * x, 0.0, -1 + 3 * y * y
    tex = (r"\dot x=y(y^2-1)", r"\dot y=x(1-x^2)")
    eqs = {"O": (0.0, 0.0)}
    for a in (-1, 1):
        for b in (-1, 1):
            eqs[f"M{'+' if a > 0 else '-'}{'+' if b > 0 else '-'}"] = (float(a), float(b))
    eqs.update({"S+0": (1.0, 0.0), "S-0": (-1.0, 0.0), "S0+": (0.0, 1.0), "S0-": (0.0, -1.0)})
    return hamiltonian("6.ex4", "習題 6.4", 159, tex, E, dE, d2E, eqs, ((-2.0, 2.0), (-2.0, 2.0)),
                       etex=r"H=\frac{y^4}{4}-\frac{y^2}{2}-\frac{x^2}{2}+\frac{x^4}{4}")


def exer4_E2(x, y):
    return ((x * x - 1) ** 2 + (y * y - 1) ** 2) / 4 - 0.5


# ------------------------------------------------------------ Lyapunov 的例子
def ex3():
    def fs(x, y):
        return -y ** 3, x ** 3

    def jac(x, y):
        return [[0.0, -3 * y * y], [3 * x * x, 0.0]]
    m = Model("6.3e", "例 6.3", 154, (r"\dot x=-y^3", r"\dot y=x^3"), fs, jac, {"O": (0.0, 0.0)}, ((-4.0, 4.0), (-4.0, 4.0)), {})
    return _lyap(m, lambda x, y: x ** 4 + y ** 4, lambda x, y: (4 * x ** 3, 4 * y ** 3), lambda x, y: 0.0 * x * y, r"V=x^4+y^4")


EX3_BETA = float(beta_fn(0.25, 0.25))


def ex3_period(r):
    return EX3_BETA / (r * r)


def ex3_period_ode(r):
    m = ex3()

    def ev(t, z):
        return z[1]
    ev.direction = -1
    ev.terminal = True
    s = solve_ivp(lambda t, z: m.fs(z[0], z[1]), (1e-6, 1e4), [r, 0.0], method="LSODA", events=ev, rtol=1e-10, atol=1e-12, first_step=1e-4)
    # 由 (r, 0) 逆時針走，y 第一次由正變負是在 (−r, 0)：半週期
    return 2.0 * float(s.t_events[0][0])


def ex3_curve(r, n=400):
    th = np.linspace(0, 2 * PI, n)
    c, s = np.cos(th), np.sin(th)
    return np.column_stack([r * np.sign(c) * np.sqrt(np.abs(c)), r * np.sign(s) * np.sqrt(np.abs(s))])


def ex4():
    def fs(x, y):
        return y, -x - y * (1 - x * x)

    def jac(x, y):
        return [[0.0, 1.0], [-1 + 2 * x * y, -(1 - x * x)]]
    m = Model("6.4e", "例 6.4", 154, (r"\dot x=y", r"\dot y=-x-y\Big(1-x^2\Big)"), fs, jac, {"O": (0.0, 0.0)}, ((-3.0, 3.0), (-3.0, 3.0)), {})
    return _lyap(m, lambda x, y: x * x + y * y, lambda x, y: (2 * x, 2 * y), lambda x, y: 2 * y * y * (x * x - 1), r"V=x^2+y^2")


def ex4_cycle():
    """例 6.4＝時間反向的 van der Pol（ε = 1）：環是 ds_limit 的環對 x 軸鏡射（(x, y) → (x, −y)）。"""
    c = DL.cycle_stats(DL.vdp(1.0), (0.1, 0.0), 300.0)["cycle"]
    return np.column_stack([c[:, 0], -c[:, 1]])


def _ex4_inside(a):
    t, X, st = safe_orbit(ex4(), (a, 0.0), 80.0, lim=30.0, n=4)
    return st == "end"


def ex4_boundary(lo=1.9, hi=2.2, tol=1e-5):
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if _ex4_inside(mid):
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def ex5():
    def fs(x, y):
        return -8 * x - x * y * y - 3 * y ** 3, 2 * x * x * y + 2 * x * y * y

    def jac(x, y):
        return [[-8 - y * y, -2 * x * y - 9 * y * y], [4 * x * y + 2 * y * y, 2 * x * x + 4 * x * y]]
    tex = (r"\dot x=-8x-xy^2-3y^3", r"\dot y=2x^2y+2xy^2")
    m = Model("6.5", "例 6.5", 155, tex, fs, jac, {"O": (0.0, 0.0), "P": (2.0, -2.0), "Q": (-2.0, 2.0)}, ((-8.0, 8.0), (-4.0, 4.0)), {})
    return _lyap(m, lambda x, y: 2 * x * x + 3 * y * y, lambda x, y: (4 * x, 6 * y), lambda x, y: 8 * x * x * (y * y - 4), r"V=2x^2+3y^2")


def ex5_ellipse(n=240):
    th = np.linspace(0, 2 * PI, n)
    return np.column_stack([math.sqrt(6) * np.cos(th), 2 * np.sin(th)])


_EX5 = {}


def ex5_upper(xmax=8.0, n=800):
    """吸引域的上緣：鞍點 Q = (−2, 2) 的兩支穩定流形，由左到右（x ∈ [−xmax, xmax]，x 很大時 y → 0⁺）。"""
    key = (xmax, n)
    if key not in _EX5:
        m = ex5()
        a, b = stable_manifold(m, m.eqs["Q"], t_max=30.0, lim=30.0, n=4000)
        left, right = (a, b) if a[-1, 0] < 0 else (b, a)
        U = np.vstack([left[::-1], right[1:]])
        U = U[(U[:, 0] >= -xmax) & (U[:, 0] <= xmax)]
        idx = np.linspace(0, len(U) - 1, n).astype(int)
        _EX5[key] = U[idx]
    return _EX5[key]


def ex5_basin(xmax=8.0, n=800):
    """閉多邊形（上緣由左到右，再接對原點對稱的下緣）。"""
    U = ex5_upper(xmax, n)
    return np.vstack([U, -U])


def center_manifold_ex5(t, y0=1.0):
    return (y0 ** -4.0 + 3.0 * np.asarray(t, float)) ** -0.25


def ex5_cm(y):
    return -3.0 * np.asarray(y, float) ** 3 / 8.0


def ex6():
    def fs(x, y):
        return -x + y * y + 2 * x * x, -y + y * y

    def jac(x, y):
        return [[-1 + 4 * x, 2 * y], [0.0, -1 + 2 * y]]
    tex = (r"\dot x=-x+y^2+2x^2", r"\dot y=-y+y^2")
    m = Model("6.6", "例 6.6", 156, tex, fs, jac, {"O": (0.0, 0.0), "S": (0.5, 0.0)}, ((-4.0, 1.5), (-4.0, 1.5)), {})

    def Vdot(x, y):
        return 2 * (x * x * (2 * x - 1) + y * y * (x + y - 1))
    return _lyap(m, lambda x, y: x * x + y * y, lambda x, y: (2 * x, 2 * y), Vdot, r"V=x^2+y^2")


def ex6_circle(n=240):
    th = np.linspace(0, 2 * PI, n)
    return 0.5 * np.column_stack([np.cos(th), np.sin(th)])


_EX6 = {}


def ex6_ws():
    """鞍點 (½, 0) 的穩定流形：[上支, 下支]；上支往左貼近 y = 1⁻，下支往左下無界。"""
    if "ws" not in _EX6:
        m = ex6()
        a, b = stable_manifold(m, m.eqs["S"], t_max=40.0, lim=40.0, n=3000, eps=1e-7)
        _EX6["ws"] = (a, b) if a[len(a) // 2, 1] > 0 else (b, a)
    return _EX6["ws"]


def ex6_basin(box=((-4.0, 1.5), (-4.0, 1.5)), n=800):
    """框內真正的吸引域（閉多邊形）：上支由左走到鞍點、下支走到框邊，再沿框的左下角回去。"""
    (x0, x1), (y0, y1) = box
    up, lo = ex6_ws()
    up = up[(up[:, 0] >= x0) & (up[:, 0] <= x1) & (up[:, 1] >= y0) & (up[:, 1] <= y1)]
    k = int(np.argmax((lo[:, 0] < x0) | (lo[:, 1] < y0) | (lo[:, 1] > y1)))
    lo = lo[:k] if k > 0 else lo
    corners = []
    end = lo[-1]
    if end[1] <= y0 + 0.05:                 # 下支由下邊出框：走左下角
        corners = [(x0, y0)]
    poly = np.vstack([up[::-1], lo[1:], np.array(corners).reshape(-1, 2), up[-1:]])
    idx = np.linspace(0, len(poly) - 1, n).astype(int)
    return poly[idx]


def exer6_W(x, y):
    return 4 * x * x + y * y


EXER6_T = 4 * PI / SQ3


def exer6():
    def fs(x, y):
        w = 1 - 4 * x * x - y * y
        return -0.5 * y * (1 + x) + x * w, 2 * x * (1 + x) + y * w

    def jac(x, y):
        w = 1 - 4 * x * x - y * y
        return [[-0.5 * y + w - 8 * x * x, -0.5 * (1 + x) - 2 * x * y], [2 + 4 * x - 8 * x * y, w - 2 * y * y]]
    tex = (r"\dot x=-\frac{1}{2}y(1+x)+x\Big(1-4x^2-y^2\Big)", r"\dot y=2x(1+x)+y\Big(1-4x^2-y^2\Big)")
    m = Model("6.ex6", "習題 6.6", 159, tex, fs, jac, {"O": (0.0, 0.0)}, ((-1.5, 1.5), (-1.5, 1.5)), {})

    def V(x, y):
        return (1 - exer6_W(x, y)) ** 2

    def dV(x, y):
        w = 1 - exer6_W(x, y)
        return -16 * x * w, -4 * y * w

    def Vdot(x, y):
        W = exer6_W(x, y)
        return -4 * W * (1 - W) ** 2
    return _lyap(m, V, dV, Vdot, r"V=\Big(1-4x^2-y^2\Big)^2")


def exer6_cycle(n=400):
    t = np.linspace(0, 2 * PI, n)
    return np.column_stack([0.5 * np.cos(t), np.sin(t)])


def exer8():
    def fs(x, y):
        w = x * x + y * y - 4
        return x * w - y, x + y * w

    def jac(x, y):
        w = x * x + y * y - 4
        return [[w + 2 * x * x, 2 * x * y - 1], [1 + 2 * x * y, w + 2 * y * y]]
    tex = (r"\dot x=x\Big(x^2+y^2-4\Big)-y", r"\dot y=x+y\Big(x^2+y^2-4\Big)")
    m = Model("6.ex8", "習題 6.8", 159, tex, fs, jac, {"O": (0.0, 0.0)}, ((-3.0, 3.0), (-3.0, 3.0)), {})

    def Vdot(x, y):
        r2 = x * x + y * y
        return 2 * r2 * (r2 - 4)
    return _lyap(m, lambda x, y: x * x + y * y, lambda x, y: (2 * x, 2 * y), Vdot, r"V=x^2+y^2")


# ============================================================ 積分（不會當掉）
class _Budget(Exception):
    pass


def _resample_arc(X, n):
    d = np.r_[0.0, np.cumsum(np.hypot(*np.diff(X, axis=0).T))]
    if d[-1] == 0:
        return X[:1].repeat(n, axis=0)
    s = np.linspace(0, d[-1], n)
    return np.column_stack([np.interp(s, d, X[:, 0]), np.interp(s, d, X[:, 1])])


def safe_orbit(m, z0, t_end, lim=50.0, n=1500, box=None, budget=400000, rtol=1e-9, atol=1e-11):
    """LSODA＋終止事件：離開 |x|,|y| ≤ lim（或 box）就停；右邊呼叫超過 budget 次也停。回傳 (t, X, status)；t 等距。"""
    z0 = np.array(z0, float)
    cnt = [0]
    last = [(0.0, z0.copy())]

    def rhs(t, z):
        cnt[0] += 1
        if cnt[0] > budget:
            raise _Budget()
        v = np.array(m.fs(z[0], z[1]), dtype=float)
        if not np.all(np.isfinite(v)):
            raise _Budget()
        if cnt[0] % 256 == 0:
            last.append((t, z.copy()))
        return v

    if box is None:
        def ev(t, z):
            return lim - max(abs(z[0]), abs(z[1]))
    else:
        (x0, x1), (y0, y1) = box

        def ev(t, z):
            return min(z[0] - x0, x1 - z[0], z[1] - y0, y1 - z[1])
    ev.terminal = True
    try:
        s = solve_ivp(rhs, (0.0, float(t_end)), z0, method="LSODA", jac=lambda t, z: m.jac(z), events=ev, dense_output=True, rtol=rtol, atol=atol)
    except _Budget:
        tt = np.array([a for a, _ in last])
        XX = np.array([b for _, b in last])
        return tt, XX, "budget"
    if not s.success:
        raise RuntimeError(s.message)
    stop = float(s.t[-1])
    t = np.linspace(0.0, stop, n)
    X = s.sol(t).T
    return t, X, ("escape" if len(s.t_events[0]) else "end")


def _manifold(m, saddle, sign_t, eps, t_max, lim, n):
    J = m.jac(saddle)
    w, v = np.linalg.eig(J)
    assert abs(w.imag).max() < 1e-12 and w.real.min() < 0 < w.real.max(), ("不是鞍點", saddle, w)
    k = int(np.argmin(w.real)) if sign_t < 0 else int(np.argmax(w.real))
    out = []
    for sg in (1, -1):
        z0 = np.array(saddle, float) + sg * eps * v[:, k].real
        t, X, _ = safe_orbit(m, z0, sign_t * t_max, lim=lim, n=8000)
        X = np.vstack([np.array(saddle, float), X])
        out.append(_resample_arc(X, n))
    return out


def stable_manifold(m, saddle, eps=1e-6, t_max=60.0, lim=30.0, n=1200):
    return _manifold(m, saddle, -1, eps, t_max, lim, n)


def unstable_manifold(m, saddle, eps=1e-6, t_max=60.0, lim=30.0, n=1200):
    return _manifold(m, saddle, 1, eps, t_max, lim, n)


NO_CONV, ESCAPED = -1000, -1001


def basin_grid(m, box, n, targets, t_end=60.0, dt=0.01, lim=50.0, tol=0.3, settle=None, label=None):
    """向量化 RK4 的吸引域格點。n 或 (nx, ny)；L[j, i] 是 (xs[i], ys[j]) 的結果。
    targets＝平衡點串列（結果是索引）；settle、label 另一種用法：settle(x, y) 為真就結束，標籤＝label(x, y)。NO_CONV 未收斂、ESCAPED 逃逸。"""
    nx, ny = (n, n) if np.isscalar(n) else n
    (x0, x1), (y0, y1) = box
    xs, ys = np.linspace(x0, x1, nx), np.linspace(y0, y1, ny)
    X, Y = np.meshgrid(xs, ys)
    x, y = X.ravel().copy(), Y.ravel().copy()
    L = np.full(x.size, NO_CONV, dtype=int)
    idx = np.arange(x.size)
    tg = None if targets is None else np.array(targets, float)

    def F(a, b):
        u, v = m.fs(a, b)
        return np.asarray(u, float) * np.ones_like(a), np.asarray(v, float) * np.ones_like(a)

    steps = int(round(t_end / dt))
    for s in range(steps):
        if idx.size == 0:
            break
        with np.errstate(over="ignore", invalid="ignore"):
            k1 = F(x, y)
            k2 = F(x + dt / 2 * k1[0], y + dt / 2 * k1[1])
            k3 = F(x + dt / 2 * k2[0], y + dt / 2 * k2[1])
            k4 = F(x + dt * k3[0], y + dt * k3[1])
            x = x + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            y = y + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        gone = ~(np.isfinite(x) & np.isfinite(y)) | (np.maximum(np.abs(x), np.abs(y)) > lim)
        if gone.any():
            L[idx[gone]] = ESCAPED
            keep = ~gone
            x, y, idx = x[keep], y[keep], idx[keep]
        if settle is not None and s % 8 == 0 and idx.size:
            done = settle(x, y)
            if done.any():
                L[idx[done]] = label(x[done], y[done])
                keep = ~done
                x, y, idx = x[keep], y[keep], idx[keep]
    if tg is not None and idx.size:
        d = np.hypot(x[:, None] - tg[:, 0], y[:, None] - tg[:, 1])
        near = d.argmin(axis=1)
        ok = d.min(axis=1) <= tol
        L[idx[ok]] = near[ok]
    return xs, ys, L.reshape(ny, nx)


def flow_patch(m, center, r, t_end, n_ring=72, n_t=241, dt=0.005):
    """一個小圓（半徑 r）的邊界隨流走：(ts, P)，P (n_t, n_ring, 2)。向量化 RK4。"""
    th = np.linspace(0, 2 * PI, n_ring, endpoint=False)
    x = center[0] + r * np.cos(th)
    y = center[1] + r * np.sin(th)
    ts = np.linspace(0.0, t_end, n_t)
    sub = max(1, int(math.ceil(ts[1] / dt)))
    h = ts[1] / sub
    P = np.zeros((n_t, n_ring, 2))
    P[0, :, 0], P[0, :, 1] = x, y

    def F(a, b):
        u, v = m.fs(a, b)
        return np.asarray(u, float) * np.ones_like(a), np.asarray(v, float) * np.ones_like(a)
    for k in range(1, n_t):
        for _ in range(sub):
            k1 = F(x, y)
            k2 = F(x + h / 2 * k1[0], y + h / 2 * k1[1])
            k3 = F(x + h / 2 * k2[0], y + h / 2 * k2[1])
            k4 = F(x + h * k3[0], y + h * k3[1])
            x = x + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            y = y + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        P[k, :, 0], P[k, :, 1] = x, y
    return ts, P


def patch_area(P):
    P = np.asarray(P, float)
    x, y = P[..., 0], P[..., 1]
    return 0.5 * np.abs(np.sum(x * np.roll(y, -1, axis=-1) - np.roll(x, -1, axis=-1) * y, axis=-1))


def in_polygon(px, py, poly):
    px, py = np.asarray(px, float), np.asarray(py, float)
    a = np.asarray(poly, float)
    b = np.roll(a, -1, axis=0)
    inside = np.zeros(np.broadcast(px, py).shape, dtype=bool)
    for (x1, y1), (x2, y2) in zip(a, b):
        if y1 == y2:
            continue
        cross = ((y1 > py) != (y2 > py)) & (px < (x2 - x1) * (py - y1) / (y2 - y1) + x1)
        inside ^= cross
    return inside


def lie(dV, m, x, y):
    a, b = dV(x, y)
    u, v = m.fs(x, y)
    return a * u + b * v


def lie_num(V, m, x, y, h=1e-5):
    u, v = m.fs(x, y)
    return (V(x + h * u, y + h * v) - V(x - h * u, y - h * v)) / (2 * h)


# ============================================================ Hopfield（例 6.7）
def hopfield_g(x, gamma=0.7):
    return 2 / PI * np.arctan(gamma * PI * np.asarray(x, float) / 2)


def hopfield_one(x, gamma=0.7):
    return -np.asarray(x, float) + 2 * hopfield_g(x, gamma)


def hopfield_xstar(gamma=0.7):
    if gamma <= 0.5:
        return 0.0
    return float(brentq(lambda u: hopfield_one(u, gamma), 1e-6, 3.0))


def hopfield_V(a1, a2, gamma=0.7):
    with np.errstate(divide="ignore", invalid="ignore"):
        return -(np.asarray(a1, float) ** 2 + np.asarray(a2, float) ** 2) - 4 / (gamma * PI * PI) * (np.log(np.cos(PI * np.asarray(a1, float) / 2)) + np.log(np.cos(PI * np.asarray(a2, float) / 2)))


def _hop_slope(x, gamma):
    return -1 + 2 * gamma / (1 + (gamma * PI * x / 2) ** 2)


def hopfield(gamma=0.7):
    def fs(x, y):
        return hopfield_one(x, gamma), hopfield_one(y, gamma)

    def jac(x, y):
        return [[_hop_slope(x, gamma), 0.0], [0.0, _hop_slope(y, gamma)]]
    tex = (r"\dot x=-x+\frac{4}{\pi}\tan^{-1}\Big(\frac{\gamma\pi x}{2}\Big)", r"\dot y=-y+\frac{4}{\pi}\tan^{-1}\Big(\frac{\gamma\pi y}{2}\Big)")
    xs = hopfield_xstar(gamma)
    eqs = {"O": (0.0, 0.0)}
    if xs > 0:
        for a in (-1, 1):
            for b in (-1, 1):
                eqs[f"M{'+' if a > 0 else '-'}{'+' if b > 0 else '-'}"] = (a * xs, b * xs)
        eqs.update({"S+0": (xs, 0.0), "S-0": (-xs, 0.0), "S0+": (0.0, xs), "S0-": (0.0, -xs)})
    return Model("6.7", "例 6.7 Hopfield", 156, tex, fs, jac, eqs, ((-2.0, 2.0), (-2.0, 2.0)), {"gamma": gamma})


def hopfield_fixed(gamma=0.7):
    m = hopfield(gamma)
    out = []
    for name, p in m.eqs.items():
        k = m.kind(name)
        a = (float(hopfield_g(p[0], gamma)), float(hopfield_g(p[1], gamma)))
        out.append(dict(name=name, p=p, a=a, V=float(hopfield_V(a[0], a[1], gamma)), kind=k["kind"], zh=k["zh"], stable=k["stable"], eig=k["eig"]))
    return out


def hopfield_recall(z0, gamma=0.7, t_end=20.0, n=600):
    t, X, _ = safe_orbit(hopfield(gamma), z0, t_end, lim=10.0, n=n)
    A = np.column_stack([hopfield_g(X[:, 0], gamma), hopfield_g(X[:, 1], gamma)])
    return t, X, A, hopfield_V(A[:, 0], A[:, 1], gamma)


# ============================================================ 給場景的數字
_CARD = {}


def _part_pendulum():
    m = pendulum()
    w = math.sqrt(PEND_GL)
    T = {A: pendulum_period(A) for A in (0.5, PI / 2, 2.0, 2.5, 3.0, 3.1)}
    return dict(g_l=PEND_GL, omega=w, H_sep=PEND_GL, phi_max=2 * w, T0=2 * PI / w, T=T, Hmin=-PEND_GL, hess_S=m.hess(m.eqs["S"]), hess_O=m.hess(m.eqs["O"]),
                eig_S=m.kind("S")["eig"], eig_O=m.kind("O")["eig"], H_swing=float(m.H(2.0, 0.0)), H_spin=float(m.H(0.0, 5.0)), T_rot5=pendulum_rotation_period(5.0),
                phi_top_spin=math.sqrt(2 * (float(m.H(0.0, 5.0)) + PEND_GL * math.cos(PI))))


def _part_ex1a():
    m = ex1a()
    t = m.table()
    return dict(table=t, tip=EX1A_TIP, H_center=t["P"]["E"], H_saddle=t["O"]["E"], ytop=math.sqrt(1.0 / 3), vecs=[(1, 1), (1, -1)])


def _part_ex1b():
    m = ex1b()
    A, B, C_ = ex1b_triangle()
    return dict(table=m.table(), H_saddle=1.0 / 6, side=float(np.linalg.norm(A - B)), eig_abs=SQ3, H_levels=(0.02, 0.08, 0.14), vecs={"A": ((1, SQ3), (1, -SQ3)), "B": ((1, -SQ3), (1, 0)), "C": ((1, 0), (1, SQ3))},
                ends={"y=-sqrt3 x+1": (0.0, SQ3 / 2), "y=sqrt3 x+1": (-SQ3 / 2, 0.0)}, y_bad=2.5)


def _part_exer1():
    m = exer1()
    return dict(table=m.table(), V_well=-0.25)


def _part_exer4():
    m = exer4()
    t = m.table()
    return dict(table=t, n=len(t), H_max=t["O"]["E"], H_min=-0.5, H_saddle=-0.25,
                n_center=sum(v["kind"] == "center" for v in t.values()), n_saddle=sum(v["kind"] == "saddle" for v in t.values()))


def _part_area():
    m0 = pendulum()
    ts, P = flow_patch(m0, (0.0, 2.0), 0.5, 2.0, n_ring=120, n_t=61)
    A0 = patch_area(P)
    md = damped_pendulum(0.15, 1.0)
    ts2, Q = flow_patch(md, (0.0, 1.0), 0.3, 10.0, n_ring=120, n_t=101)
    A1 = patch_area(Q)
    return dict(r=0.5, r_damp=0.3, c_damp=(0.0, 1.0), A0=float(PI * 0.25), A_damp0=float(A1[0]), A_ham_end=float(A0[-1]), A_ham_ptp=float(np.ptp(A0)), A_damp_end=float(A1[-1]), ratio=float(A1[-1] / A1[0]), ratio_theory=math.exp(-0.15 * 10.0), div_damp=-0.15)


def _part_ex2():
    m = ex2()
    Vx, Vy = m.dE(0.5, 1.0)
    t, X, _ = safe_orbit(m, (0.15, 1.4), 12.0, n=4)
    return dict(table=m.table(), V_well=-0.25, hess_O=m.hess(m.eqs["O"]), hess_B=m.hess(m.eqs["B"]), Vx=float(Vx), Vy=float(Vy), Vdot=-(float(Vx) ** 2 + float(Vy) ** 2), Vdot_frac=(-73, 64),
                f_H=tuple(float(a) for a in exer1().f((0.5, 1.0))), f_G=tuple(float(a) for a in m.f((0.5, 1.0))), V_start=float(m.E(0.15, 1.4)), V_end=float(m.E(*X[-1])))


def _part_ex3():
    m = ex3()
    return dict(T={r: ex3_period(r) for r in (0.5, 1.0, 1.5)}, beta=EX3_BETA, J0=m.jac((0.0, 0.0)), Vdot=0.0)


def _part_ex4():
    m = ex4()
    c = ex4_cycle()
    st = DL.cycle_stats(DL.vdp(1.0), (0.1, 0.0), 300.0)
    _, X15, _ = safe_orbit(m, (1.5, 0.0), 30.0, lim=30.0, n=6000)
    V15 = m.V(X15[:, 0], X15[:, 1])
    t205, _, s205 = safe_orbit(m, (2.05, 0.0), 40.0, lim=50.0, n=50)
    return dict(xmax=float(c[:, 0].max()), ymax=float(c[:, 1].max()), rmin=float(np.hypot(c[:, 0], c[:, 1]).min()), rmax=float(np.hypot(c[:, 0], c[:, 1]).max()), T=float(st["T"]),
                boundary=ex4_boundary(), V15_max=float(V15.max()), V15_start=float(V15[0]), t_blow=float(t205[-1]), s205=s205, eig=m.kind("O")["eig"], kind=m.kind("O")["kind"])


def _part_damped():
    c = 0.15
    m = damped_pendulum(c)
    phi0 = (2.0, 2.5, 3.0, 4.0, 5.0)
    ends = {p: damped_final(p) for p in phi0}
    th = damped_thresholds(c, 5)
    return dict(c=c, ends=ends, ends_pi={p: 2 * k for p, k in ends.items()}, thresholds=th, eig_O=m.kind("O")["eig"], eig_S=m.kind("S")["eig"], kind_O=m.kind("O")["kind"], kind_S=m.kind("S")["kind"],
                H_start={p: p * p / 2 - 1 for p in phi0})


def _part_ex5():
    m = ex5()
    U = ex5_upper(8.0, 2000)
    k = int(U[:, 1].argmax())
    fate = {}
    for z in ((0.0, 2.3), (0.0, 2.6), (4.0, 0.0), (3.0, 0.5), (-3.0, 0.5), (3.0, 1.5), (2.5, 2.4)):
        t, X, s = safe_orbit(m, z, 300.0, lim=40.0, n=4)
        fate[z] = (s, float(t[-1]))
    t200, X200, _ = safe_orbit(m, (0.0, 1.0), 200.0, lim=40.0, n=2001)
    P, Q = m.kind("P"), m.kind("Q")
    heights = {a: float(np.interp(a, U[:, 0], U[:, 1])) for a in (2.0, 4.0, 6.0)}
    return dict(heights=heights, V_starts={(4.0, 0.0): 32.0, (3.0, 0.5): 18.75, (0.0, 2.3): 15.87}, eig_S=P["eig"], V_S=float(m.V(2.0, -2.0)), kind_S=P["kind"], eig_O=m.kind("O")["eig"], ymax=float(U[k, 1]), xpeak=float(U[k, 0]), ymax_x0=float(np.interp(0.0, U[:, 0], U[:, 1])), semi=(math.sqrt(6), 2.0), V_lim=12.0,
                fate=fate, y200=float(X200[-1, 1]), y200_cm=float(center_manifold_ex5(200.0, 1.0)), x200=float(X200[-1, 0]), x200_cm=float(ex5_cm(X200[-1, 1])), S=(2.0, -2.0), Q=(-2.0, 2.0))


def _part_ex6():
    m = ex6()
    up, lo = ex6_ws()
    fate = {}
    for z in ((0.49, 0.0), (0.51, 0.0), (-5.0, 0.0), (-30.0, 0.0), (-3.0, 0.85), (-3.0, 0.93), (0.0, 0.7), (0.0, 0.85), (-1.0, -2.0), (-1.0, -3.2), (-3.5, 0.8), (-3.5, -2.0), (-1.0, -2.5), (-2.0, 0.5), (0.2, 0.8)):
        t, X, s = safe_orbit(m, z, 300.0, lim=1e3, n=4)
        fate[z] = (s, float(t[-1]))
    return dict(V_lim=0.25, eig_S=m.kind("S")["eig"], kind_S=m.kind("S")["kind"], eig_O=m.kind("O")["eig"], fate=fate, y_at_m3=float(np.interp(-3.0, up[:, 0][::-1], up[:, 1][::-1])),
                y_at_0=float(np.interp(0.0, up[:, 0][::-1], up[:, 1][::-1])), ylo_at_0=float(np.interp(0.0, lo[:, 0][::-1], lo[:, 1][::-1])))


def _part_exer6():
    m = exer6()
    k = m.kind("O")
    return dict(eig=k["eig"], kind=k["kind"], T=EXER6_T, semi=(0.5, 1.0), V_O=float(m.V(0.0, 0.0)))


def _part_exer8():
    m = exer8()
    return dict(eig=m.kind("O")["eig"], kind=m.kind("O")["kind"], r=2.0, Vdot_at1=float(m.Vdot(1.0, 0.0)), Vdot_at3=float(m.Vdot(3.0, 0.0)))


def _part_hopfield():
    g = 0.7
    fx = hopfield_fixed(g)
    xs = hopfield_xstar(g)
    a = float(hopfield_g(xs, g))
    t, X, A, V = hopfield_recall((0.3, -0.1), g, 20.0)
    sweep = {gm: dict(xstar=hopfield_xstar(gm), astar=float(hopfield_g(hopfield_xstar(gm), gm)), V_min=float(min(e["V"] for e in hopfield_fixed(gm))), n=len(hopfield_fixed(gm)), n_stable=sum(e["stable"] for e in hopfield_fixed(gm))) for gm in (0.7, 0.6, 0.55, 0.5, 0.4)}
    return dict(gamma=g, xstar=xs, astar=a, V_O=0.0, V_min=float(hopfield_V(a, a, g)), V_saddle=float(hopfield_V(a, 0.0, g)), J_O=2 * g - 1, J_min=_hop_slope(xs, g), n=len(fx), n_stable=sum(e["stable"] for e in fx),
                slope0=2 * g, gamma_c=0.5, recall_end=tuple(X[-1]), recall_a=tuple(A[-1]), recall_V0=float(V[0]), recall_V1=float(V[-1]), sweep=sweep, V_rim=float(hopfield_V(0.95, 0.0, g)), V_corner=float(hopfield_V(0.95, 0.95, g)))


_PARTS = {"pendulum": _part_pendulum, "ex1a": _part_ex1a, "ex1b": _part_ex1b, "exer1": _part_exer1, "exer4": _part_exer4, "area": _part_area, "ex2": _part_ex2, "ex3": _part_ex3,
          "ex4": _part_ex4, "damped": _part_damped, "ex5": _part_ex5, "ex6": _part_ex6, "exer6": _part_exer6, "exer8": _part_exer8, "hopfield": _part_hopfield}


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
    if not (md / "6.1.md").exists():
        return None
    t1, t2, ts = [(md / f"{k}.md").read_text(encoding="utf-8") for k in ("6.1", "6.2", "23.6")]
    return {
        "e1_local_max": "unstable critical points correspond to local maxima on the same surface" in t1,
        "e2_local_max": "local maximum at the origin corresponds to the saddle" in t1,
        "e3_ranges": "−\n√\n3x + 1, −\n√\n3\n2 < x <\n√\n3\n2 }, and {y =\n√\n3x + 1, −\n√\n3\n2 < x <\n√\n3\n2 }" in t1,
        "e4_theorem1": "center from Theorem 1" in t1 and "center by Theorem 1" in t1,
        "e5_11_4": "(11.4)" in t2,
        "e6_solution": "6. The origin is asymptotically stable." in ts,
    }


# ============================================================ 自我測試
def _near(a, b, tol, name=""):
    assert abs(a - b) <= tol, (name, a, b, tol)


def _eig_abs(c):
    return sorted(np.abs(np.asarray(c)).tolist())


def check():
    import sympy as sp
    import time
    t_start = time.time()
    rng = np.random.default_rng(6)

    def lap(name):
        print(f"  {name}（{time.time() - t_start:.1f}s）", flush=True)

    x, y = sp.symbols("x y", real=True)

    def sym_vs_model(m, Xs, pts=8):
        """sympy 的向量場 vs 模型的 fs；Jacobian：解析 vs 中心差分。"""
        fx = sp.lambdify((x, y), list(Xs))
        for _ in range(pts):
            p = rng.uniform(-1.5, 1.5, 2)
            a = np.array(fx(*p), float)
            b = np.array(m.fs(*p), float)
            assert np.allclose(a, b, atol=1e-11), (m.key, a, b)
            assert np.allclose(m.jac(p), C.jacobian(m.f, p), atol=1e-6), (m.key, "jac")

    # ---------------------------------------- 單擺
    m = pendulum()
    w = math.sqrt(5)
    V = card_values("pendulum")["pendulum"]
    _near(V["phi_max"], 4.472, 5e-4, "phi_max")
    _near(V["T0"], 2.810, 5e-4)
    for A, T in ((PI / 2, 3.317), (2.5, 4.617), (3.0, 7.225), (3.1, 9.409)):
        _near(pendulum_period(A), T, 6e-4, "T")
        _near(pendulum_period(A), pendulum_period_ode(A), 2e-6, "T ode")
    _near(pendulum_period(1e-4), 2 * PI / w, 1e-6)
    _near(pendulum_rotation_period(5.0), pendulum_rotation_ode(5.0), 2e-6, "rot")
    th, ph = sp.symbols("theta phi", real=True)
    Hp = ph ** 2 / 2 - 5 * sp.cos(th)
    H_S = sp.hessian(Hp, (th, ph)).subs({th: sp.pi, ph: 0})
    assert H_S == sp.diag(-5, 1)                                    # 書上錯誤 1：是鞍點，不是局部極大
    assert np.allclose(m.hess(m.eqs["S"]), np.diag([-5.0, 1.0]), atol=1e-12) and m.morse("S") == "saddle" and m.morse("O") == "min"
    assert m.kind("O")["kind"] == "center" and m.kind("S")["kind"] == "saddle"
    _, X, st = safe_orbit(m, (2.5, 0.0), 50.0, n=800)
    assert st == "end" and np.ptp(m.H(X[:, 0], X[:, 1])) < 1e-5
    Sep = pendulum_separatrix()
    assert np.ptp(m.H(Sep[:, 0], Sep[:, 1])) < 1e-12 and abs(m.H(0.0, 2 * w) - 5) < 1e-12
    tt = np.linspace(-3, 3, 200)
    a, b = pendulum_sep_motion(tt)
    assert np.ptp(m.H(a, b)) < 1e-9
    _near(V["T"][2.0], 3.734, 6e-4, "T(2)")
    _near(V["H_swing"], -5 * math.cos(2.0), 1e-12)
    assert np.allclose(np.gradient(a, tt)[5:-5], b[5:-5], atol=4e-3)
    lap("單擺")

    # ---------------------------------------- 例 6.1
    A1 = ex1a()
    sym_vs_model(A1, (y, x + x ** 2))
    t = A1.table()
    assert t["O"]["kind"] == "saddle" and t["P"]["kind"] == "center" and abs(t["O"]["E"]) < 1e-12 and abs(t["P"]["E"] + 1 / 6) < 1e-12
    assert np.allclose(sorted(np.imag(t["P"]["eig"])), [-1, 1])
    assert set(C.classify(A1.jac((0, 0)))["nice"]) == {(1, 1), (1, -1)}
    Ha = y ** 2 / 2 - x ** 2 / 2 - x ** 3 / 3
    assert sp.Rational(-3, 2) in sp.solve(Ha.subs(y, 0), x)
    L = ex1a_homoclinic()
    assert np.abs(A1.H(L[:, 0], L[:, 1])).max() < 1e-12
    _near(L[:, 0].min(), -1.5, 1e-12)
    a, b = stable_manifold(A1, (0.0, 0.0), t_max=40.0, lim=3.0, n=800)     # 走穩定流形的一支（同宿）：和閉曲線重合
    Ws = a if a[100, 0] < 0 else b
    _near(Ws[:, 0].min(), -1.5, 2e-4, "homoclinic tip")
    assert np.abs(A1.H(Ws[:, 0], Ws[:, 1])).max() < 1e-5
    A2 = ex1b()
    sym_vs_model(A2, (y + x ** 2 - y ** 2, -x - 2 * x * y))
    t = A2.table()
    assert t["O"]["kind"] == "center" and all(t[k]["kind"] == "saddle" and abs(t[k]["E"] - 1 / 6) < 1e-12 for k in "ABC")
    assert all(abs(abs(t[k]["eig"][0]) - SQ3) < 1e-9 for k in "ABC")
    for k, (u_, v_) in card_values("ex1b")["ex1b"]["vecs"].items():      # 特徵向量：J v 平行 v
        for v0 in (u_, v_):
            w0 = A2.jac(A2.eqs[k]) @ np.array(v0, float)
            _near(float(w0[0] * v0[1] - w0[1] * v0[0]), 0.0, 1e-9, k)
    Hb = x ** 2 / 2 + y ** 2 / 2 + x ** 2 * y - y ** 3 / 3
    assert sp.simplify(sp.expand(-sp.Rational(1, 3) * (y + sp.Rational(1, 2)) * (y - sp.sqrt(3) * x - 1) * (y + sp.sqrt(3) * x - 1) + sp.Rational(1, 6) - Hb)) == 0
    pts = rng.uniform(-2, 2, (50, 2))
    assert np.allclose(ex1b_factor(*pts.T), A2.H(*pts.T))
    Aa, Bb, Cc = ex1b_triangle()
    _near(np.linalg.norm(Aa - Bb), SQ3, 1e-12)
    _near(np.linalg.norm(Bb - Cc), SQ3, 1e-12)
    # 書上錯誤 3：y = −√3x + 1 那段只到 0 < x < √3/2；在 x = −√3/2 時 y = 5/2，在三角形外
    _near(-SQ3 * (-SQ3 / 2) + 1, 2.5, 1e-12)
    assert in_polygon(np.array([0.0]), np.array([0.0]), np.array([Aa, Bb, Cc]))[0]
    assert not in_polygon(np.array([-SQ3 / 2]), np.array([2.5]), np.array([Aa, Bb, Cc]))[0]
    _near(-SQ3 * Bb[0] + 1, Bb[1], 1e-12)
    _near(SQ3 * Cc[0] + 1, Cc[1], 1e-12)
    # 三條邊是不變直線：直線上的向量場平行直線
    for (p, q) in ((Aa, Bb), (Bb, Cc), (Cc, Aa)):
        for s_ in (0.2, 0.5, 0.8):
            z = p + s_ * (q - p)
            f_ = A2.f(z)
            assert abs(f_[0] * (q - p)[1] - f_[1] * (q - p)[0]) < 1e-12
    assert A2.f((0.0, -0.5))[0] < 0                                 # 底邊上由 B 往 C 走（順時針，和中心一樣）
    lap("例 6.1")

    # ---------------------------------------- 習題 6.1／例 6.2
    E1, E2 = exer1(), ex2()
    sym_vs_model(E1, (y, x - x ** 3))
    sym_vs_model(E2, (x - x ** 3, -y))
    t1, t2 = E1.table(), E2.table()
    assert t1["O"]["kind"] == "saddle" and t1["A"]["kind"] == "center" and t1["B"]["kind"] == "center"
    assert t2["O"]["kind"] == "saddle" and t2["A"]["kind"].startswith("stable") and t2["B"]["kind"].startswith("stable")
    assert np.allclose(E2.hess((0, 0)), np.diag([-1.0, 1.0])) and E2.morse("O") == "saddle"         # 書上錯誤 2
    Vd = -x ** 2 / 2 + x ** 4 / 4 + y ** 2 / 2
    assert sp.hessian(Vd, (x, y)).subs({x: 0, y: 0}) == sp.diag(-1, 1)
    _near(E2.E(1.0, 0.0), -0.25, 1e-12)
    V2 = card_values("ex2")["ex2"]
    _near(V2["Vx"], -3 / 8, 1e-12)
    _near(V2["Vy"], 1.0, 1e-12)
    _near(V2["Vdot"], -73 / 64, 1e-12)
    assert np.allclose(V2["f_H"], (1.0, 0.375)) and np.allclose(V2["f_G"], (0.375, -1.0)) and np.allclose(V2["hess_B"], np.diag([2.0, 1.0]))
    _near(lie_num(E2.E, E2, 0.5, 1.0), -73 / 64, 1e-8)
    # 切線 vs 法線：同一點兩個向量垂直
    for _ in range(5):
        p = rng.uniform(-1.5, 1.5, 2)
        _near(float(np.dot(E1.f(p), E2.f(p))), 0.0, 1e-12)
    lap("雙井")

    # ---------------------------------------- 習題 6.4
    E4 = exer4()
    sym_vs_model(E4, (y * (y ** 2 - 1), x * (1 - x ** 2)))
    t = E4.table()
    assert len(t) == 9
    pts = rng.uniform(-2, 2, (50, 2))
    assert np.allclose(exer4_E2(*pts.T), E4.H(*pts.T))
    assert t["O"]["morse"] == "max" and t["O"]["kind"] == "center" and abs(t["O"]["E"]) < 1e-12
    for k, v in t.items():
        if k[0] == "M":
            assert v["morse"] == "min" and v["kind"] == "center" and abs(v["E"] + 0.5) < 1e-12, k
        if k[0] == "S":
            assert v["morse"] == "saddle" and v["kind"] == "saddle" and abs(v["E"] + 0.25) < 1e-12, k
    eqn = C.equilibria(E4.f, ((-2, 2), (-2, 2)), seeds=9)
    assert len(eqn) == 9, eqn
    lap("習題 6.4")

    # ---------------------------------------- 面積
    Va = card_values("area")["area"]
    _near(Va["A_ham_end"], Va["A0"], 5e-3 * Va["A0"], "面積守恆")
    assert Va["A_ham_ptp"] < 5e-3 * Va["A0"]
    _near(Va["ratio"], Va["ratio_theory"], 1e-3, "面積 e^{-0.15t}")
    lap("面積")

    # ---------------------------------------- 例 6.3
    M3 = ex3()
    sym_vs_model(M3, (-y ** 3, x ** 3))
    Xs = (-y ** 3, x ** 3)
    assert sp.expand(sp.diff(x ** 4 + y ** 4, x) * Xs[0] + sp.diff(x ** 4 + y ** 4, y) * Xs[1]) == 0
    assert np.allclose(M3.jac((0, 0)), 0)
    for r, T in ((0.5, 29.67), (1.0, 7.416), (1.5, 3.296)):
        _near(ex3_period(r), T, 6e-3 if r == 0.5 else 6e-4, "ex3 T")
        _near(ex3_period(r), ex3_period_ode(r), 2e-4, "ex3 T ode")
    q = ex3_curve(1.3)
    assert np.ptp(M3.V(q[:, 0], q[:, 1])) < 1e-9
    lap("例 6.3")

    # ---------------------------------------- 例 6.4
    M4 = ex4()
    sym_vs_model(M4, (y, -x - y * (1 - x ** 2)))
    Xs = (y, -x - y * (1 - x ** 2))
    assert sp.factor(sp.expand(2 * x * Xs[0] + 2 * y * Xs[1])) == sp.factor(2 * y ** 2 * (x ** 2 - 1))
    pts = rng.uniform(-3, 3, (40, 2))
    assert np.allclose(M4.Vdot(*pts.T), lie_num(M4.V, M4, *pts.T), atol=1e-6)
    V4 = card_values("ex4")["ex4"]
    _near(V4["boundary"], 2.0086, 1e-3, "boundary")
    _near(V4["boundary"], V4["xmax"], 1e-3, "二分法 vs 環")
    _near(V4["V15_max"], 2.67, 0.01)
    _near(V4["t_blow"], 3.1, 0.15)
    assert V4["s205"] == "escape" and V4["kind"] == "stable focus"
    z = ex4_cycle()[100]                                           # 環真的是例 6.4 的閉軌（時間反向：往回積回到原處）
    _, X, _ = safe_orbit(M4, z, -V4["T"], lim=20.0, n=5)
    assert np.hypot(*(X[-1] - z)) < 1e-3
    lap("例 6.4")

    # ---------------------------------------- 阻尼單擺
    Vd = card_values("damped")["damped"]
    assert Vd["ends_pi"] == {2.0: 0, 2.5: 2, 3.0: 2, 4.0: 6, 5.0: 8}, Vd["ends_pi"]
    assert Vd["kind_O"] == "stable focus" and Vd["kind_S"] == "saddle"
    Dm = damped_pendulum()
    pts = rng.uniform(-3, 3, (40, 2))
    assert np.allclose(Dm.Vdot(*pts.T), lie_num(Dm.H, Dm, *pts.T), atol=1e-6)
    # 門檻：二分法 vs 穩定流形穿過 θ = 0 的高度（兩種獨立算法）
    for k, thr in enumerate(Vd["thresholds"][:3], start=1):
        Wk = damped_ws(k)
        i = int(np.argmax(Wk[:, 0] < 0))
        assert i > 0, k
        v = Wk[i - 1, 1] + (0 - Wk[i - 1, 0]) * (Wk[i, 1] - Wk[i - 1, 1]) / (Wk[i, 0] - Wk[i - 1, 0])
        _near(v, thr, 5e-3, f"threshold {k}")
    # 格點（向量化 RK4）vs LSODA
    xs, ys, L = damped_stripes(((-5.0, 30.0), (-6.0, 6.0)), (71, 25))
    for j, i in ((3, 5), (20, 10), (12, 40), (18, 3), (22, 60)):
        assert L[j, i] == damped_final(ys[j], theta0=xs[i]), (j, i, L[j, i])
    lap("阻尼單擺")

    # ---------------------------------------- 例 6.5
    M5 = ex5()
    sym_vs_model(M5, (-8 * x - x * y ** 2 - 3 * y ** 3, 2 * x ** 2 * y + 2 * x * y ** 2))
    Xs = (-8 * x - x * y ** 2 - 3 * y ** 3, 2 * x ** 2 * y + 2 * x * y ** 2)
    assert sp.factor(sp.expand(4 * x * Xs[0] + 6 * y * Xs[1])) == sp.factor(8 * x ** 2 * (y ** 2 - 4))
    V5 = card_values("ex5")["ex5"]
    for e_ in V5["eig_S"]:
        assert min(abs(e_ - (-10 + 2 * math.sqrt(57))), abs(e_ - (-10 - 2 * math.sqrt(57)))) < 1e-9
    _near(V5["V_S"], 20.0, 1e-12)
    _near(V5["ymax"], 2.487, 5e-4, "bell top")
    assert sorted(np.real(V5["eig_O"]).tolist()) == [-8.0, 0.0]
    _near(V5["y200"], 0.204, 1e-3, "y(200)")
    for z_, v_ in V5["V_starts"].items():
        _near(float(M5.V(*z_)), v_, 1e-9, "V start")
    assert V5["fate"][(3.0, 1.5)][0] == "escape" and abs(float(M5.Vdot(3.0, 1.5))) > 0 and M5.Vdot(3.0, 1.5) < 0     # 在帶子裡、V̇ < 0，還是逃掉
    _near(V5["y200_cm"], 0.202, 1e-3, "y(200) 公式")
    assert V5["fate"][(0.0, 2.3)][0] == "end" and V5["fate"][(0.0, 2.6)][0] == "escape" and V5["fate"][(4.0, 0.0)][0] == "end"
    # 真正的域：多邊形 vs 格點（向量化 RK4），邊界附近一格不算
    B5 = ex5_basin(8.0, 1200)
    xs, ys, L = basin_grid(M5, ((-7.0, 7.0), (-3.5, 3.5)), (29, 29), [(0.0, 0.0)], t_end=30.0, dt=0.0015, lim=25.0, tol=0.6)
    GX, GY = np.meshgrid(xs, ys)
    ins = in_polygon(GX, GY, B5)
    bad = 0
    for j in range(ins.shape[0]):
        for i in range(ins.shape[1]):
            if ins[j, i] != (L[j, i] == 0):
                d = np.hypot(B5[:, 0] - GX[j, i], B5[:, 1] - GY[j, i]).min()
                assert d < 0.35, (GX[j, i], GY[j, i], L[j, i], d)
                bad += 1
    assert bad <= 6, bad
    lap("例 6.5")

    # ---------------------------------------- 例 6.6
    M6 = ex6()
    sym_vs_model(M6, (-x + y ** 2 + 2 * x ** 2, -y + y ** 2))
    Xs = (-x + y ** 2 + 2 * x ** 2, -y + y ** 2)
    assert sp.expand(2 * x * Xs[0] + 2 * y * Xs[1] - 2 * (x ** 2 * (2 * x - 1) + y ** 2 * (x + y - 1))) == 0
    assert sp.solve(Xs, (x, y), dict=True).__len__() >= 2
    k = M6.kind("S")
    assert k["kind"] == "saddle" and sorted(np.real(k["eig"]).tolist()) == [-1.0, 1.0]
    _near(float(M6.V(0.5, 0.0)), 0.25, 1e-12, "圓剛好碰到鞍點")
    a = np.linspace(0, 2 * PI, 3601)[:-1]                           # 圓 r < ½ 上 V̇ < 0；r = ½ 上只有鞍點那一點是 0
    assert (M6.Vdot(0.45 * np.cos(a), 0.45 * np.sin(a)) < 0).all() and (M6.Vdot(0.5 * np.cos(a[1:]), 0.5 * np.sin(a[1:])) < 1e-12).all()
    V6 = card_values("ex6")["ex6"]
    f = V6["fate"]
    assert f[(0.49, 0.0)][0] == "end" and f[(0.51, 0.0)][0] == "escape" and f[(-30.0, 0.0)][0] == "end" and f[(-5.0, 0.0)][0] == "end"
    assert f[(0.0, 0.7)][0] == "end" and f[(0.0, 0.85)][0] == "escape"
    B6 = ex6_basin()
    xs, ys, L = basin_grid(M6, ((-3.9, 1.4), (-3.9, 1.4)), (23, 23), [(0.0, 0.0)], t_end=25.0, dt=0.004, lim=60.0, tol=0.3)
    GX, GY = np.meshgrid(xs, ys)
    ins = in_polygon(GX, GY, B6)
    bad = 0
    for j in range(ins.shape[0]):
        for i in range(ins.shape[1]):
            if ins[j, i] != (L[j, i] == 0):
                d = np.hypot(B6[:, 0] - GX[j, i], B6[:, 1] - GY[j, i]).min()
                assert d < 0.3, (GX[j, i], GY[j, i], L[j, i], d)
                bad += 1
    assert bad <= 4, bad
    lap("例 6.6")

    # ---------------------------------------- 習題 6.6、6.8
    M = exer6()
    Xs = (-y * (1 + x) / 2 + x * (1 - 4 * x ** 2 - y ** 2), 2 * x * (1 + x) + y * (1 - 4 * x ** 2 - y ** 2))
    sym_vs_model(M, Xs)
    W = 4 * x ** 2 + y ** 2
    assert sp.simplify(sp.diff(W, x) * Xs[0] + sp.diff(W, y) * Xs[1] - 2 * W * (1 - W)) == 0
    Vv = (1 - W) ** 2
    assert sp.simplify(sp.diff(Vv, x) * Xs[0] + sp.diff(Vv, y) * Xs[1] + 4 * W * (1 - W) ** 2) == 0
    ev = sp.Matrix(Xs).jacobian((x, y)).subs({x: 0, y: 0}).eigenvals()
    assert set(ev) == {1 + sp.I, 1 - sp.I}                          # 書上錯誤 6：不穩定焦點，不是漸近穩定
    assert M.kind("O")["kind"] == "unstable focus"
    pts = rng.uniform(-1.2, 1.2, (40, 2))
    assert np.allclose(M.Vdot(*pts.T), lie_num(M.V, M, *pts.T), atol=1e-5)
    t, X, st = safe_orbit(M, (0.05, 0.02), 40.0, lim=10.0, n=2000)
    assert st == "end" and abs(exer6_W(*X[-1]) - 1) < 1e-6          # 從原點旁邊出發，往橢圓去
    t, X, st = safe_orbit(M, (1.0, 1.0), 40.0, lim=10.0, n=2000)
    assert abs(exer6_W(*X[-1]) - 1) < 1e-6
    q = exer6_cycle(64)
    assert np.abs(exer6_W(q[:, 0], q[:, 1]) - 1).max() < 1e-12
    Tq = quad(lambda s: 1 / (1 + 0.5 * math.cos(s)), 0, 2 * PI)[0]
    _near(Tq, EXER6_T, 1e-9, "環的週期")
    t, X, _ = safe_orbit(M, (0.5, 0.0), EXER6_T, lim=5.0, n=5)
    assert np.hypot(*(X[-1] - X[0])) < 1e-5
    M8 = exer8()
    Xs = (x * (x ** 2 + y ** 2 - 4) - y, x + y * (x ** 2 + y ** 2 - 4))
    sym_vs_model(M8, Xs)
    assert sp.factor(sp.expand(2 * x * Xs[0] + 2 * y * Xs[1])) == sp.factor(2 * (x ** 2 + y ** 2) * (x ** 2 + y ** 2 - 4))
    assert M8.kind("O")["kind"] == "stable focus"
    assert safe_orbit(M8, (1.99, 0.0), 30.0, lim=10.0, n=5)[2] == "end" and safe_orbit(M8, (2.01, 0.0), 30.0, lim=10.0, n=5)[2] == "escape"
    lap("習題 6.6、6.8")

    # ---------------------------------------- Hopfield
    Vh = card_values("hopfield")["hopfield"]
    _near(Vh["xstar"], 1.1457, 5e-5)
    _near(Vh["astar"], 0.5729, 5e-5)
    _near(Vh["V_saddle"], -0.0530, 5e-5)
    _near(Vh["V_min"], -0.1060, 5e-5)
    _near(Vh["J_O"], 0.4, 1e-12)
    _near(Vh["J_min"], -0.4589, 5e-5)
    assert Vh["n"] == 9 and Vh["n_stable"] == 4
    assert Vh["sweep"][0.4]["n"] == 1 and Vh["sweep"][0.4]["n_stable"] == 1 and Vh["sweep"][0.5]["n"] == 1
    g = 0.7
    a = np.linspace(-0.9, 0.9, 7)                                   # ẋ = −∂V/∂a：解析 vs 差分
    for ai in a:
        h = 1e-6
        dVda = (hopfield_V(ai + h, 0.0, g) - hopfield_V(ai - h, 0.0, g)) / (2 * h)
        xi = 2 / (g * PI) * math.tan(PI * ai / 2)
        _near(float(dVda), -float(hopfield_one(xi, g)), 1e-6, "dV/da")
    t, X, A, Vt = hopfield_recall((0.3, -0.1), g, 40.0)
    assert np.all(np.diff(Vt) <= 1e-9)
    assert np.allclose(X[-1], (Vh["xstar"], -Vh["xstar"]), atol=1e-4)
    eq = C.equilibria(hopfield(g).f, ((-2, 2), (-2, 2)), seeds=9, tol=1e-9, merge=1e-4)
    assert len(eq) == 9, eq
    lap("Hopfield")

    # ---------------------------------------- 工具的第二種算法
    W_ = safe_orbit(M5, (0.0, 1.0), 5.0, lim=40.0, n=11)[1]
    Rk = C.rk4(M5.f, (0.0, 1.0), 5.0, dt=0.002)
    assert np.hypot(*(W_[-1] - Rk[-1])) < 1e-6
    b = M5.f((0.0, 1.0))
    assert np.allclose(b, (-3.0, 0.0))
    s_ = in_polygon(np.array([0.0, 2.0]), np.array([0.0, 0.0]), DL.circle((0, 0), 1.0))
    assert s_.tolist() == [True, False]
    tt_ = safe_orbit(M4, (2.2, 0.0), 1e9, lim=1e12, n=3, budget=2000)     # 預算用完不會當掉
    assert tt_[2] in ("budget", "escape")

    # ---------------------------------------- 書上原文
    vb = verify_book_text()
    if vb is not None:
        assert all(vb.values()), vb
    card_values()
    print(f"ds_hamilton 全部驗證通過（{time.time() - t_start:.1f}s）")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    check()
