# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_planar.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_planar.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 3 章 Planar Systems 的數學
（純 Python＋numpy／scipy／sympy，不 import manim；數值工具用同資料夾的 ds_core，不重寫）。
式子、頁碼與書上的錯誤見 ref\md\ch03_formulas.md（相對於 C:\mypython\manim\projects\lynch_ds）。第 4、6 章再擴充。

例子的寫法：「例 3.4」＝第 3 章 Example 4。每個例子是一個 System：
    S.key      "3.4" 之類；S.zh 中文短名；S.page 書頁；S.tex 兩行 LaTeX（字幕／畫面用，已避開 \! \; \:）
    S.f(p)     向量場，p = (x, y)（可以是 (2, …) 的網格陣列，向量化）
    S.jac(p)   解析 Jacobian（2×2）
    S.A        線性系統的矩陣（非線性系統是 None）
    S.box      建議的畫面範圍 ((x0, x1), (y0, y1))
    S.eqs      解析的平衡點 list[tuple]（整條線的系統是 []，另見 S.note）
系統一覽
    EX1  ẋ = x、ẏ = 0（整條 y 軸都是平衡點）                     EX2 = EX4  A = [[2,1],[1,2]]（不穩定節點）
    EX3  A = [[-3,4],[-2,3]]（鞍點）                                EX5  ẋ = −x−y、ẏ = x−y（穩定焦點）
    EX6  ẋ = −2x、ẏ = −4x−2y（穩定退化節點）                        EX7  ẋ = x、ẏ = x²+y²−1
    EX8  ẋ = y、ẏ = x(1−x²)+y                                      EX9  ẋ = x(1−x/2−y)、ẏ = y(x−1−y/2)
    EX10 ẋ = y²、ẏ = x（非雙曲，尖點）                             EX11 SIR：Ṡ = −τSI、İ = τSI − rI（τ = 0.003、r = 0.5）
    EX12 ḃ = k_r c − k_f a b、ċ = k_f a b − k_r c（本系列取 k_f = k_r = 1、a = 2）
    EX13 兔子：Ḣ = 3H − 6I、İ = I(H − I) − 7I（b=4、d=1、δ=6、τ=1）
    EXAMPLES   {"3.1": EX1, …, "3.13": EX13}
    spring(mu) 習題 3.3：ẍ + μẋ + 25x = 0 → ẋ = y、ẏ = −25x − μy；SPRING_MUS = (−8, 0, 8, 10, 26)
    spring_table()   每個 μ 的 dict(mu, T, D, disc, eig, kind, zh)

分類與標準型
    trace_det_region(T, D, tol=1e-9) -> (key, zh)
        五區：saddle（D<0）、stable node／unstable node（T²>4D>0）、stable focus／unstable focus（T²<4D）；
        邊界：center（T=0、D>0）、parabola（T²=4D、D>0：退化或奇異節點）、nonsimple（D=0）
    TD_ZH       上面 key -> 中文
    canonical(A) -> (P, J, kind)     J = P⁻¹AP：J1 = diag(λ1, λ2)（λ1<λ2，P 的行＝整數化特徵向量）、J2 = [[α, β], [−β, α]]
                                     （λ = α ± iβ；P = [Re v, ±Im v]，β 的正負號選成 det P > 0（保持方向），極座標 θ̇ = −β）、
                                     J3 = λI、J4 = [[λ, 1], [0, λ]]（P = [v, w]，(A−λI)w = v）
    diag_orbit(l1, l2, x0, y0, t)    對角系統的解 (x0 e^{l1 t}, y0 e^{l2 t})（L0302 的拋物線族，|y|^{l1} = K|x|^{l2}）
    polar_orbit(alpha, beta, r0, th0, t)   J2 的極座標解：r = r0 e^{αt}、θ = θ0 − βt -> (N,2) 的 (x, y)
    nullcline_lines_ex2()            例 3.2 的兩條零斜線：{"xdot0": 斜率 −2, "ydot0": 斜率 −1/2}

第 3.5 節的例子
    ex8_manifold_slopes()            例 3.8 鞍點的 E^U、E^S 斜率 ((1+√5)/2, (1−√5)/2)
    cusp_y(x, C)                     例 3.10：y³/3 = x²/2 + C ⇒ y = ∛(3x²/2 + 3C)
    sir_threshold(tau=0.003, r=0.5)  ρ = r/τ = 166.67（千人）
    sir_conserved(S, I, rho)         I + S − ρ ln S（沿軌跡不變）
    sir_peak(S0, I0, rho)            解析 I_max = S0 + I0 − ρ − ρ ln(S0/ρ)（S0 > ρ；否則 I0）
    sir_final(S0, I0, rho)           S_∞：S − ρ ln S = S0 + I0 − ρ ln S0 在 (0, ρ) 的根
    sir_orbit(S0, I0, t_end=60, n=3000) -> (t, X)    數值軌跡（solve_ivp）
    SIR_STARTS = ((1000, 1), (700, 1), (500, 1))
    rabbit_fate(H0, I0, t_end=80) -> ("P", 終點) 或 ("extinct", H 降到 0 的時刻)
    rabbit_separatrix(t_end=4)       原點鞍點的穩定流形 W^S 在第一象限的那一支（反向積分）-> (N,2)；
                                     起點在它上方（I 較大）的兔子會滅絕，下方的收斂到 P = (14, 7)
    rabbit_boundary(H0)              二分法：給 H0，會滅絕的最小 I0（和 W^S 是兩種獨立算法）
    RABBIT_P = (14, 7)；RABBIT_BOOK_STARTS = ((2, 2), (7, 14))；RABBIT_EXTINCT_START = (2, 5)

給場景的數字
    card_values() -> dict            每幕畫面上的數字（已四捨五入成字串或浮點）；場景 check_math() 只 assert 自己用到的
    verify_book_text(md_dir=None)    書上錯誤 2–4 的原文核對（讀 ref\md；找不到資料夾就回傳 None）

check()：每個例子的平衡點、特徵值、特徵向量用兩種方法（解析 Jacobian＋numpy.linalg.eig vs 中心差分＋特徵多項式求根；
平衡點：解析 vs fsolve，例 3.9 再加 sympy.solve＝Program 03c），plan_ch03.md §0 表的每個數字，書上錯誤 1–5，
SIR 的 I_max 解析 vs 積分，e^{At} vs RK4。`python utils/ds_planar.py` 印出「ds_planar 全部驗證通過」。
"""
import math
import sys
from pathlib import Path

import numpy as np

try:                                    # lynch_ds：codes/utils/ds_planar.py（utils 套件）
    from . import ds_core as C
except ImportError:
    try:                                # combkit：combkit/ds_planar.py
        from .. import ds_core as C  # type: ignore
    except (ImportError, ValueError):   # 直接執行 python utils/ds_planar.py
        import ds_core as C  # type: ignore


class System:
    def __init__(self, key, zh, page, tex, f, jac, box, eqs, A=None, note=""):
        self.key, self.zh, self.page, self.tex = key, zh, page, tex
        self.f, self.jac, self.box, self.eqs, self.note = f, jac, box, eqs, note
        self.A = None if A is None else np.array(A, dtype=float)

    def __repr__(self):
        return f"System(例 {self.key} {self.zh})"


def _linear(key, zh, page, tex, A, box=((-2, 2), (-2, 2)), eqs=((0.0, 0.0),), note=""):
    A = np.array(A, dtype=float)
    f = lambda p: np.array([A[0, 0] * p[0] + A[0, 1] * p[1], A[1, 0] * p[0] + A[1, 1] * p[1]])  # noqa: E731
    return System(key, zh, page, tex, f, lambda p: A.copy(), box, list(eqs), A=A, note=note)


EX1 = _linear("3.1", "非簡單系統", 67, (r"\dot x = x", r"\dot y = 0"), [[1, 0], [0, 0]], eqs=(),
              note="整條 y 軸都是平衡點")
EX2 = _linear("3.2", "兩條不穩定流形", 73, (r"\dot x = 2x + y", r"\dot y = x + 2y"), [[2, 1], [1, 2]])
EX4 = EX2                                   # 例 3.4 是同一個系統（標準型）
EX3 = _linear("3.3", "鞍點", 73, (r"\dot x = -3x + 4y", r"\dot y = -2x + 3y"), [[-3, 4], [-2, 3]])
EX5 = _linear("3.5", "穩定焦點", 76, (r"\dot x = -x - y", r"\dot y = x - y"), [[-1, -1], [1, -1]])
EX6 = _linear("3.6", "退化節點", 76, (r"\dot x = -2x", r"\dot y = -4x - 2y"), [[-2, 0], [-4, -2]])

EX7 = System("3.7", "節點與鞍點", 79, (r"\dot x = x", r"\dot y = x^2 + y^2 - 1"),
             lambda p: np.array([p[0], p[0] ** 2 + p[1] ** 2 - 1]),
             lambda p: np.array([[1.0, 0.0], [2 * p[0], 2 * p[1]]]),
             ((-2, 2), (-2, 2)), [(0.0, -1.0), (0.0, 1.0)])
EX8 = System("3.8", "鞍點與兩個焦點", 81, (r"\dot x = y", r"\dot y = x(1 - x^2) + y"),
             lambda p: np.array([p[1], p[0] * (1 - p[0] ** 2) + p[1]]),
             lambda p: np.array([[0.0, 1.0], [1 - 3 * p[0] ** 2, 1.0]]),
             ((-3, 3), (-3, 3)), [(-1.0, 0.0), (0.0, 0.0), (1.0, 0.0)])
EX9 = System("3.9", "四個平衡點", 82, (r"\dot x = x\Big(1 - \frac{x}{2} - y\Big)", r"\dot y = y\Big(x - 1 - \frac{y}{2}\Big)"),
             lambda p: np.array([p[0] * (1 - p[0] / 2 - p[1]), p[1] * (p[0] - 1 - p[1] / 2)]),
             lambda p: np.array([[1 - p[0] - p[1], -p[0]], [p[1], p[0] - 1 - p[1]]]),
             ((-3, 3), (-3, 3)), [(0.0, -2.0), (0.0, 0.0), (1.2, 0.4), (2.0, 0.0)])
EX10 = System("3.10", "非雙曲（尖點）", 84, (r"\dot x = y^2", r"\dot y = x"),
              lambda p: np.array([p[1] ** 2, p[0] + 0 * p[1]]),
              lambda p: np.array([[0.0, 2 * p[1]], [1.0, 0.0]]),
              ((-2, 2), (-2, 2)), [(0.0, 0.0)])

SIR_TAU, SIR_R = 0.003, 0.5
EX11 = System("3.11", "流行病 SIR", 85, (r"\dot S = -\tau S I", r"\dot I = \tau S I - r I"),
              lambda p: np.array([-SIR_TAU * p[0] * p[1], SIR_TAU * p[0] * p[1] - SIR_R * p[1]]),
              lambda p: np.array([[-SIR_TAU * p[1], -SIR_TAU * p[0]], [SIR_TAU * p[1], SIR_TAU * p[0] - SIR_R]]),
              ((0, 1000), (0, 600)), [], note="整條 S 軸（I = 0）都是平衡點；單位千人")

CHEM = dict(kf=1.0, kr=1.0, a=2.0)        # 書上沒有給數值；本系列取這組（平衡線 c = 2b）
EX12 = System("3.12", "化學反應", 86, (r"\dot b = k_r c - k_f a b", r"\dot c = k_f a b - k_r c"),
              lambda p: np.array([CHEM["kr"] * p[1] - CHEM["kf"] * CHEM["a"] * p[0],
                                  CHEM["kf"] * CHEM["a"] * p[0] - CHEM["kr"] * p[1]]),
              lambda p: np.array([[-CHEM["kf"] * CHEM["a"], CHEM["kr"]], [CHEM["kf"] * CHEM["a"], -CHEM["kr"]]]),
              ((0, 3), (0, 3)), [], A=[[-2.0, 1.0], [2.0, -1.0]], note="整條直線 c = (k_f a/k_r) b 都是平衡點；b + c 守恆")

RABBIT = dict(b=4.0, d=1.0, delta=6.0, tau=1.0)
EX13 = System("3.13", "兔子與傳染病", 86, (r"\dot H = 3H - 6I", r"\dot I = I(H - I) - 7I"),
              lambda p: np.array([3 * p[0] - 6 * p[1], p[1] * (p[0] - p[1]) - 7 * p[1]]),
              lambda p: np.array([[3.0, -6.0], [p[1], p[0] - 2 * p[1] - 7]]),
              ((0, 30), (0, 20)), [(0.0, 0.0), (14.0, 7.0)])
RABBIT_P = (14.0, 7.0)
RABBIT_BOOK_STARTS = ((2.0, 2.0), (7.0, 14.0))
RABBIT_EXTINCT_START = (2.0, 5.0)

EXAMPLES = {s.key: s for s in (EX1, EX2, EX3, EX5, EX6, EX7, EX8, EX9, EX10, EX11, EX12, EX13)}
EXAMPLES["3.4"] = EX4

SPRING_MUS = (-8, 0, 8, 10, 26)


def spring(mu):
    """習題 3.3：ẍ + μẋ + 25x = 0（ẋ = y）。"""
    return _linear(f"ex3.3(mu={mu:g})", "彈簧", 91, (r"\dot x = y", r"\dot y = -25x - \mu y"),
                   [[0, 1], [-25, -mu]], box=((-1.5, 1.5), (-8, 8)))


def spring_table():
    out = []
    for mu in SPRING_MUS:
        c = C.classify(spring(mu).A)
        out.append(dict(mu=mu, T=c["T"], D=c["D"], disc=c["disc"], eig=c["eig"], kind=c["kind"], zh=c["zh"]))
    return out


# ---------------------------------------------------------------- 分類與標準型
TD_ZH = {
    "saddle": "鞍點", "stable node": "穩定節點", "unstable node": "不穩定節點",
    "stable focus": "穩定焦點", "unstable focus": "不穩定焦點",
    "center": "中心", "parabola": "退化／奇異節點", "nonsimple": "非簡單",
}


def trace_det_region(T, D, tol=1e-9):
    """跡–行列式平面上的區域（圖 3.5）。"""
    disc = T * T - 4 * D
    if abs(D) < tol:
        key = "nonsimple"
    elif D < 0:
        key = "saddle"
    elif abs(T) < tol:
        key = "center"
    elif abs(disc) < tol * max(1.0, T * T):
        key = "parabola"
    elif disc > 0:
        key = "stable node" if T < 0 else "unstable node"
    else:
        key = "stable focus" if T < 0 else "unstable focus"
    return key, TD_ZH[key]


def canonical(A):
    """J = P⁻¹AP 的標準型（J1–J4），回傳 (P, J, kind)，kind ∈ {"J1","J2","J3","J4"}。"""
    A = np.asarray(A, dtype=float)
    c = C.classify(A)
    lam = c["eig"]
    if abs(lam.imag).max() > 1e-9:
        w, V = np.linalg.eig(A)
        k = int(np.argmax(w.imag))                           # λ = α + iβ，β > 0
        v = V[:, k]
        j = int(np.argmax(np.abs(v)))
        v = v * abs(v[j]) / v[j]                              # 相位：最大分量取正實數
        P = np.column_stack([v.real, v.imag])
        a, b = w[k].real, w[k].imag
        if np.linalg.det(P) < 0:                              # 改用共軛：P 保持方向（det P > 0）
            P[:, 1], b = -P[:, 1], -b
        P = P / np.abs(P).max()
        return P, np.array([[a, b], [-b, a]]), "J2"
    if abs(lam[0] - lam[1]) > 1e-9:
        P = np.column_stack([np.array(c["nice"][0], float), np.array(c["nice"][1], float)])
        return P, np.diag(lam.real), "J1"
    l = lam[0].real
    M = A - l * np.eye(2)
    if np.abs(M).max() < 1e-12:
        return np.eye(2), A.copy(), "J3"
    v = np.array(c["nice"][0], dtype=float)
    w = np.linalg.lstsq(M, v, rcond=None)[0]
    return np.column_stack([v, w]), np.array([[l, 1.0], [0.0, l]]), "J4"


def diag_orbit(l1, l2, x0, y0, t):
    t = np.asarray(t, dtype=float)
    return np.column_stack([x0 * np.exp(l1 * t), y0 * np.exp(l2 * t)])


def polar_orbit(alpha, beta, r0, th0, t):
    t = np.asarray(t, dtype=float)
    r, th = r0 * np.exp(alpha * t), th0 - beta * t
    return np.column_stack([r * np.cos(th), r * np.sin(th)])


def nullcline_lines_ex2():
    """例 3.2：ẋ = 2x + y = 0 是 y = −2x；ẏ = x + 2y = 0 是 y = −x/2。"""
    return {"xdot0": -2.0, "ydot0": -0.5}


# ---------------------------------------------------------------- 第 3.5 節
def ex8_manifold_slopes():
    s5 = math.sqrt(5.0)
    return (1 + s5) / 2, (1 - s5) / 2


def cusp_y(x, C0):
    return np.cbrt(1.5 * np.asarray(x, dtype=float) ** 2 + 3 * C0)


def sir_threshold(tau=SIR_TAU, r=SIR_R):
    return r / tau


def sir_conserved(S, I, rho=None):
    rho = sir_threshold() if rho is None else rho
    return I + S - rho * np.log(S)


def sir_peak(S0, I0, rho=None):
    rho = sir_threshold() if rho is None else rho
    if S0 <= rho:
        return float(I0)
    return float(S0 + I0 - rho - rho * math.log(S0 / rho))


def sir_final(S0, I0, rho=None):
    from scipy.optimize import brentq

    rho = sir_threshold() if rho is None else rho
    c = S0 + I0 - rho * math.log(S0)
    return float(brentq(lambda s: s - rho * math.log(s) - c, 1e-12, rho))


SIR_STARTS = ((1000.0, 1.0), (700.0, 1.0), (500.0, 1.0))


def sir_orbit(S0, I0, t_end=60.0, n=3000):
    return C.solve(EX11.f, (S0, I0), (0.0, t_end), n=n)


def _h_zero(t, p):
    return p[0]


_h_zero.terminal, _h_zero.direction = True, -1


def _near_P(t, p):
    return math.hypot(p[0] - RABBIT_P[0], p[1] - RABBIT_P[1]) - 0.5


_near_P.terminal = True


def rabbit_fate(H0, I0, t_end=80.0):
    """('P', 終點) 或 ('extinct', H 降到 0 的時刻)。"""
    from scipy.integrate import solve_ivp

    sol = solve_ivp(lambda s, p: EX13.f(p), (0, t_end), (H0, I0), events=_h_zero, rtol=1e-10, atol=1e-12,
                    method="DOP853")
    if sol.status == 1:
        return "extinct", float(sol.t_events[0][0])
    return "P", sol.y[:, -1]


def _goes_extinct(H0, I0, t_end=30.0):
    """快速判斷：H 先降到 0（滅絕）或先進入 P 的 0.5 鄰域（穩定焦點，之後不會滅絕）。"""
    from scipy.integrate import solve_ivp

    s = solve_ivp(lambda t, p: EX13.f(p), (0, t_end), (H0, I0), events=(_h_zero, _near_P), rtol=1e-9, atol=1e-11,
                  method="DOP853")
    return len(s.t_events[0]) > 0


def rabbit_separatrix(t_end=4.0, box=((0, 30), (0, 20))):
    """原點鞍點的穩定流形，第一象限那一支（沿 (3,5) 反向積分）。"""
    W = C.saddle_manifolds(EX13.f, (0.0, 0.0), J=EX13.jac((0, 0)), eps=1e-6, t_end=t_end, box=box, n=4000)
    br = [b for b in W["Ws"] if b[len(b) // 2, 0] > 0]
    return br[0]


def rabbit_boundary(H0, hi=100.0, iters=36, t_end=30.0):
    """二分法：會滅絕的最小 I0（精度 hi/2^iters；t_end 內 H 沒有降到 0 就算收斂到 P）。"""
    lo = 0.0
    for _ in range(iters):
        m = (lo + hi) / 2
        lo, hi = (lo, m) if _goes_extinct(H0, m, t_end) else (m, hi)
    return hi


# ---------------------------------------------------------------- 給場景的數字
def card_values():
    rho = sir_threshold()
    s5 = math.sqrt(5)
    v = {
        "ex2": dict(charpoly=(1, -4, 3), eig=(1, 3), vec=((1, -1), (1, 1)), P=((1, 1), (-1, 1)), J=((1, 0), (0, 3)),
                    Pinv=((0.5, -0.5), (0.5, 0.5)), nullcline_ydot0=-0.5, nullcline_xdot0=-2.0),
        "ex3": dict(charpoly=(1, 0, -1), eig=(-1, 1), vec={-1: (2, 1), 1: (1, 1)}),
        "ex5": dict(eig=(-1 - 1j, -1 + 1j), rdot="-r", thetadot=1),
        "ex6": dict(charpoly=(1, 4, 4), book_charpoly=(1, -4, 4), eig=(-2, -2), vec=(0, 1)),
        "ex7": {(0, 1): dict(J=((1, 0), (0, 2)), kind="unstable node"), (0, -1): dict(J=((1, 0), (0, -2)), kind="saddle")},
        "ex8": dict(saddle_eig=((1 + s5) / 2, (1 - s5) / 2), focus_eig="(1\\pm i\\sqrt{7})/2", focus_re=0.5,
                    focus_im=math.sqrt(7) / 2),
        "ex9": {(0, 0): dict(kind="saddle", eig=(-1, 1)),
                (2, 0): dict(kind="saddle", J=((-1, -2), (0, 1)), eig=(-1, 1), vec={-1: (1, 0), 1: (1, -1)}),
                (0, -2): dict(kind="unstable node", J=((3, 0), (-2, 1)), eig=(1, 3), vec={1: (0, 1), 3: (1, -1)}),
                (1.2, 0.4): dict(kind="stable focus", J=((-0.6, -1.2), (0.4, -0.2)), eig="(-2\\pm i\\sqrt{11})/5",
                                 re=-0.4, im=math.sqrt(11) / 5)},
        "ex10": dict(J=((0, 0), (1, 0))),
        "ex11": dict(rho=rho, starts=SIR_STARTS, Imax=[sir_peak(*s) for s in SIR_STARTS],
                     Sinf=[sir_final(*s) for s in SIR_STARTS]),
        "ex13": dict(P=RABBIT_P, saddle_eig=(3, -7), saddle_vec={3: (1, 0), -7: (3, 5)}, P_eig="-2\\pm i\\sqrt{17}",
                     P_re=-2.0, P_im=math.sqrt(17), extinct_start=RABBIT_EXTINCT_START,
                     extinct_time=rabbit_fate(*RABBIT_EXTINCT_START)[1]),
        "spring": spring_table(),
        "spiral_factor": math.exp(-2 * math.pi),
    }
    return v


def verify_book_text(md_dir=None):
    """書上錯誤 2–4 的原文核對；md_dir 預設是本檔往上兩層的 ref\\md（combkit 裡沒有就回傳 None）。"""
    md = Path(md_dir) if md_dir else Path(__file__).resolve().parents[2] / "ref" / "md"
    if not (md / "3.5.md").exists():
        return None
    rd = lambda n: (md / n).read_text(encoding="utf-8")  # noqa: E731
    return {
        "err2_ch8_in_text": "were introduced in Chapter 8" in rd("3.5.md"),
        "err2_ch2_is_kinetics": "Chemical Kinetics" in rd("2.2.md").splitlines()[0],
        "err3_ch14_in_text": "three-dimensional systems will be discussed in Chapter 14" in rd("3.4.md"),
        "err3_ch8_is_3d": "Three-Dimensional" in rd("8.1.md")[:300] and "manifold" in rd("8.1.md"),
        "err3_ch14_is_maps": "Nonlinear Discrete" in rd("14.0.md")[:300],
        "err4_hyberbolic": "nonhyberbolic" in rd("3.5.md"),
        "err4_iii_twice": "(iii) μ = 8,\nand (iii) μ = 26" in rd("3.7.md"),
        "err1_book_charpoly": "λ2 −4λ + 4 = 0" in rd("3.3.md"),
    }


# ---------------------------------------------------------------- 自我測試
def _two_ways(S, p, tol=1e-6):
    """解析 Jacobian＋eig vs 中心差分＋特徵多項式根；回傳 classify(解析)。"""
    Ja = S.jac(np.array(p, dtype=float))
    Jn = C.jacobian(S.f, p)
    assert np.allclose(Ja, Jn, atol=1e-6), (S.key, p, Ja, Jn)
    c = C.classify(Ja)
    assert np.allclose(c["eig"], C.eig_charpoly(Jn), atol=tol), (S.key, p)
    return c


def _same_line(u, v):
    u, v = np.asarray(u, float), np.asarray(v, float)
    return abs(u[0] * v[1] - u[1] * v[0]) < 1e-6 * np.linalg.norm(u) * np.linalg.norm(v)


def check():
    V = card_values()
    # 例 3.1：det A = 0、整條 y 軸是平衡點、流向水平
    assert np.linalg.det(EX1.A) == 0 and C.classify(EX1.A)["kind"] == "nonhyperbolic"
    ys = np.linspace(-2, 2, 9)
    assert np.allclose(EX1.f(np.array([0 * ys, ys])), 0)
    assert EX1.f(np.array([0.5, 1.0]))[0] > 0 and EX1.f(np.array([0.5, 1.0]))[1] == 0
    # 例 3.2／3.4
    c = _two_ways(EX2, (0, 0))
    assert np.allclose(C.char_poly(EX2.A), V["ex2"]["charpoly"]) and c["kind"] == "unstable node"
    assert np.allclose(c["eig"].real, (1, 3)) and c["nice"] == [(1, -1), (1, 1)]
    P, J, kind = canonical(EX2.A)
    assert kind == "J1" and np.allclose(P, V["ex2"]["P"]) and np.allclose(J, V["ex2"]["J"])
    assert np.allclose(np.linalg.inv(P), V["ex2"]["Pinv"]) and np.allclose(np.linalg.inv(P) @ EX2.A @ P, J)
    xs = np.linspace(-1, 1, 5)
    assert np.allclose(EX2.f(np.array([xs, -xs / 2]))[1], 0) and np.allclose(EX2.f(np.array([xs, -xs / 2]))[0], 1.5 * xs)
    assert np.allclose(EX2.f(np.array([xs, -2 * xs]))[0], 0) and np.allclose(EX2.f(np.array([xs, -2 * xs]))[1], -3 * xs)
    # 例 3.3：鞍點、通解 vs e^{At}
    c = _two_ways(EX3, (0, 0))
    assert c["kind"] == "saddle" and np.allclose(C.char_poly(EX3.A), (1, 0, -1))
    assert c["nice"] == [(2, 1), (1, 1)]                     # λ = −1：(2,1)；λ = 1：(1,1)
    C1, C2, t = 0.3, -0.2, 0.7
    x0 = C1 * np.array([1, 1]) + C2 * np.array([2, 1])
    assert np.allclose(C.linear_flow(EX3.A, x0, t), C1 * math.e ** t * np.array([1, 1]) + C2 * math.e ** -t * np.array([2, 1]))
    assert np.allclose(C.linear_flow(EX3.A, x0, t), C.rk4(EX3.f, x0, t, 0.001)[-1], atol=1e-10)
    # 例 3.5：−1 ± i；ṙ = −r、θ̇ = 1
    c = _two_ways(EX5, (0, 0))
    assert c["kind"] == "stable focus" and np.allclose(c["eig"], (-1 - 1j, -1 + 1j))
    p = np.array([0.6, -0.8])
    v = EX5.f(p)
    r = np.linalg.norm(p)
    assert np.isclose((p @ v) / r, -r) and np.isclose((p[0] * v[1] - p[1] * v[0]) / r ** 2, 1.0)
    Pc, Jc, kind = canonical(EX5.A)
    assert kind == "J2" and np.allclose(np.linalg.inv(Pc) @ EX5.A @ Pc, Jc) and np.allclose(Jc, [[-1, -1], [1, -1]])
    assert np.linalg.det(Pc) > 0 and np.allclose(Pc, np.eye(2))                # 例 3.5 本身就是 J2（β = −1）
    assert np.allclose(polar_orbit(-1, -1, 1, 0, [0.5]), C.linear_flow(EX5.A, (1, 0), 0.5))   # J2 β = −1 ⇒ θ̇ = +1
    assert abs(V["spiral_factor"] - 0.001867) < 1e-6
    # 例 3.6：書上錯誤 1（特徵多項式）；重根、一個特徵向量
    c = _two_ways(EX6, (0, 0))
    assert np.allclose(C.char_poly(EX6.A), (1, 4, 4)) and not np.allclose(C.char_poly(EX6.A), (1, -4, 4))
    assert c["kind"] == "stable degenerate node" and c["n_indep"] == 1 and c["nice"] == [(0, 1)]
    assert np.allclose(EX6.f(np.array([xs, -2 * xs]))[1], 0)
    P6, J6, kind = canonical(EX6.A)
    assert kind == "J4" and np.allclose(np.linalg.inv(P6) @ EX6.A @ P6, J6)
    # 平衡點：解析 vs fsolve（孤立平衡點的例子）
    for S in (EX7, EX8, EX9, EX13):
        got = C.equilibria(S.f, ((-3, 30), (-3, 20)) if S is EX13 else S.box, seeds=13)
        assert len(got) == len(S.eqs) and np.allclose(got, sorted(S.eqs), atol=1e-8), (S.key, got)
    # 例 3.9：再用 sympy（Program 03c）
    import sympy as sp

    x, y = sp.symbols("x y")
    sol = sp.solve([x * (1 - x / 2 - y), y * (x - 1 - y / 2)], [x, y])
    assert sorted((float(a), float(b)) for a, b in sol) == sorted(EX9.eqs)
    # 例 3.7
    for (pt, kind, lam) in (((0, 1), "unstable node", (1, 2)), ((0, -1), "saddle", (-2, 1))):
        c = _two_ways(EX7, pt)
        assert c["kind"] == kind and np.allclose(c["eig"].real, lam) and sorted(c["nice"]) == [(0, 1), (1, 0)]
    xs = np.linspace(-1, 1, 7)
    assert np.allclose(EX7.f(np.array([np.cos(3 * xs), np.sin(3 * xs)]))[1], 0)     # ẏ = 0 是單位圓
    # 例 3.8
    c = _two_ways(EX8, (0, 0))
    lu, ls = ex8_manifold_slopes()
    assert c["kind"] == "saddle" and np.allclose(c["eig"].real, (ls, lu)) and abs(lu - 1.618) < 1e-3 and abs(ls + 0.618) < 1e-3
    assert _same_line(c["vecs"][:, 1], (1, lu)) and _same_line(c["vecs"][:, 0], (1, ls))
    W = C.saddle_manifolds(EX8.f, (0, 0), eps=1e-7, t_end=3)
    q = W["Wu"][0][len(W["Wu"][0]) // 4]
    assert np.linalg.norm(q) < 1e-3 and abs(q[1] / q[0] - lu) < 1e-3                  # W^U 切於 E^U
    for xe in (-1.0, 1.0):
        c = _two_ways(EX8, (xe, 0))
        assert c["kind"] == "unstable focus" and np.allclose(c["eig"], (0.5 - 1j * math.sqrt(7) / 2, 0.5 + 1j * math.sqrt(7) / 2))
    for xe in (-1.0, 0.0, 1.0):
        vv = EX8.f(np.array([xe, 0.7]))
        assert np.isclose(vv[1] / vv[0], 1.0)
    # 例 3.9 的四個點
    want = {(0.0, 0.0): ("saddle", (-1, 1), None), (2.0, 0.0): ("saddle", (-1, 1), [(1, 0), (1, -1)]),
            (0.0, -2.0): ("unstable node", (1, 3), [(0, 1), (1, -1)]), (1.2, 0.4): ("stable focus", None, None)}
    for pt, (kind, lam, vecs) in want.items():
        c = _two_ways(EX9, pt)
        assert c["kind"] == kind, (pt, c["kind"])
        if lam:
            assert np.allclose(c["eig"].real, lam)
        if vecs:
            assert c["nice"] == vecs, (pt, c["nice"])
        if pt == (1.2, 0.4):
            assert np.allclose(c["eig"], ((-2 - 1j * math.sqrt(11)) / 5, (-2 + 1j * math.sqrt(11)) / 5))
    assert np.allclose(EX9.f(np.array([0 * xs, xs]))[0], 0) and np.allclose(EX9.f(np.array([xs, 0 * xs]))[1], 0)  # 兩軸不變
    # 例 3.10：非雙曲；y³/3 − x²/2 沿軌跡不變
    c = _two_ways(EX10, (0, 0))
    assert c["kind"] == "nonhyperbolic" and np.allclose(EX10.jac((0, 0)), V["ex10"]["J"])
    _, X = C.solve(EX10.f, (0.5, -0.8), (0, 1.0), n=50)
    H = X[:, 1] ** 3 / 3 - X[:, 0] ** 2 / 2
    assert np.ptp(H) < 1e-9
    C0 = (-0.8) ** 3 / 3 - 0.25 / 2
    assert np.allclose(cusp_y(X[:, 0], C0), X[:, 1], atol=1e-8)
    # 例 3.11：SIR
    rho = sir_threshold()
    assert abs(rho - 166.67) < 0.01
    for (S0, I0), imax, sinf in zip(SIR_STARTS, (535.71, 295.15, 151.23), (2.50, 11.16, 29.54)):
        t, X = sir_orbit(S0, I0, t_end=80, n=8001)
        k = int(np.argmax(X[:, 1]))
        assert abs(sir_peak(S0, I0) - imax) < 0.005 and abs(X[k, 1] - sir_peak(S0, I0)) < 0.01, (S0, X[k, 1])
        assert X[k - 1, 0] > rho - 3 and X[k + 1, 0] < rho + 3             # 在 S = ρ 附近達到最高（每格 S 變 ~2.7）
        assert abs(np.interp(rho, X[::-1, 0], X[::-1, 1]) - imax) < 0.05  # 插值到 S = ρ 的 I 就是 I_max
        assert np.ptp(sir_conserved(X[:, 0], X[:, 1])) < 1e-6
        assert abs(sir_final(S0, I0) - sinf) < 0.005 and abs(X[-1, 0] - sir_final(S0, I0)) < 1e-3 and X[-1, 1] < 1e-3
    # 例 3.12：平衡線、dc/db = −1、b + c 守恆
    bs = np.linspace(0.1, 1.4, 6)
    assert np.allclose(EX12.f(np.array([bs, CHEM["kf"] * CHEM["a"] / CHEM["kr"] * bs])), 0)
    vv = EX12.f(np.array([1.0, 0.3]))
    assert np.isclose(vv[1] / vv[0], -1.0)
    _, X = C.solve(EX12.f, (2.5, 0.0), (0, 5), n=20)
    assert np.ptp(X.sum(axis=1)) < 1e-9 and np.allclose(X[-1], (2.5 / 3, 5 / 3), atol=1e-4)
    # 例 3.13：兔子
    c = _two_ways(EX13, (0, 0))
    assert c["kind"] == "saddle" and np.allclose(c["eig"].real, (-7, 3)) and c["nice"] == [(3, 5), (1, 0)]
    c = _two_ways(EX13, RABBIT_P)
    assert c["kind"] == "stable focus" and np.allclose(c["eig"], (-2 - 1j * math.sqrt(17), -2 + 1j * math.sqrt(17)))
    # 書上錯誤 5：書上的兩個起點都收斂到 P；W^S 上方的起點滅絕
    for s in RABBIT_BOOK_STARTS:
        fate, end = rabbit_fate(*s)
        assert fate == "P" and np.allclose(end, RABBIT_P, atol=1e-4), (s, fate, end)
    fate, te = rabbit_fate(*RABBIT_EXTINCT_START)
    assert fate == "extinct" and 0.1 < te < 1.0, (fate, te)
    Ws = rabbit_separatrix()
    for H0 in (1.0, 2.0, 5.0):
        b = rabbit_boundary(H0)
        Iw = np.interp(H0, Ws[:, 0], Ws[:, 1])
        assert abs(b - Iw) < 1e-3 * max(1, b), (H0, b, Iw)          # 二分法 vs 穩定流形
    assert rabbit_boundary(2.0) < 5.0 < rabbit_boundary(7.0) and rabbit_boundary(7.0) > 14.0
    # 習題 3.3：彈簧
    want = {-8: ("unstable focus", (4 - 3j, 4 + 3j)), 0: ("center", (-5j, 5j)), 8: ("stable focus", (-4 - 3j, -4 + 3j)),
            10: ("stable degenerate node", (-5, -5)), 26: ("stable node", (-25, -1))}
    for row in spring_table():
        kind, lam = want[row["mu"]]
        assert row["kind"] == kind and np.allclose(row["eig"], lam, atol=1e-6) and row["T"] == -row["mu"] and np.isclose(row["D"], 25)
        assert np.allclose(row["eig"], C.eig_charpoly(spring(row["mu"]).A), atol=1e-6)
        assert np.isclose(row["disc"], row["mu"] ** 2 - 100)
    assert np.allclose(C.linear_flow(spring(8).A, (1, 0), 0.9), C.rk4(spring(8).f, (1, 0), 0.9, 0.0005)[-1], atol=1e-10)
    # 跡–行列式區域 vs classify
    regions = {"saddle": (1, -2), "stable node": (-5, 4), "unstable node": (5, 4), "stable focus": (-1, 4),
               "unstable focus": (1, 4), "center": (0, 4), "parabola": (-4, 4), "nonsimple": (2, 0)}
    for key, (T, D) in regions.items():
        assert trace_det_region(T, D)[0] == key
        M = np.array([[0.0, 1.0], [-D, T]])
        ck = C.classify(M)["kind"]
        assert key in ck or (key == "parabola" and "degenerate" in ck) or (key == "nonsimple" and ck == "nonhyperbolic"), (key, ck)
    # 標準型：J3
    P3, J3, kind = canonical([[2, 0], [0, 2]])
    assert kind == "J3"
    # 書上錯誤 2–4（原文）
    bt = verify_book_text()
    if bt is not None:
        assert all(bt.values()), bt
    print("ds_planar 全部驗證通過")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    check()
