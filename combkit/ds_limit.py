# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_limit.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_limit.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 5 章 Limit Cycles 的數學
（純 Python＋numpy／scipy，不 import manim；sympy 只在 check() 裡用。第 10、11 章再擴充）。
式子、頁碼、參數來源與書上的錯誤見 ref\md\ch05_formulas.md（相對於 C:\mypython\manim\projects\lynch_ds）。

模型物件 Model（和 ds_species 同一個類別）
    m.key、m.zh、m.page、m.tex（兩行 LaTeX，已避開 \! \; \:）、m.labels、m.box、m.params、m.eqs（dict 名稱 -> 點）
    m.fs(x, y) -> (ẋ, ẏ)    純算術；m.f(p) 給 PhasePlane.field／nullcline；m.jac(p) 解析 Jacobian；m.kind(name) 分類
    rayleigh(eps=1)          式 (5.1)  ẋ = y、ẏ = −x − ε(y²/3 − 1)y
    vdp(eps=1)               式 (5.2)  ẋ = y、ẏ = −x − ε(x² − 1)y（正確符號，等同 ẍ + x = ε(1 − x²)ẋ）
    vdp_printed(eps)         式 (5.13) 照印的符號 ẍ + x = ε(x² − 1)ẋ（書上錯誤 1：原點穩定、振幅衰減，只用來對照）
    fhn(gamma, theta, omega, eps)、FHN_BOOK   FitzHugh–Nagumo（圖 5.3）；軸 (u, v)；eqs {"E": 平衡點}；FHN_START = (0.5, 0.09)（Program 05a）
    fhn_nullclines(m, u) -> (v1, v2)   u̇ = 0：v = −u(u − θ)(u − 1) + ω；v̇ = 0：v = u/γ
    polar_cycles()           例 5.1  ṙ = r(1 − r)(2 − r)(3 − r)、θ̇ = −1（直角座標寫法；EX1_P = (0.5, 0)、EX1_Q = (4, 0)）
    semistable()             本專案加的 ṙ = r(1 − r)²、θ̇ = −1（r = 1 半穩定：內側吸、外側推）
    rdot_ex1(r)、rdot_semi(r)  兩個 ṙ；rdot_slope(rdot, r) 數值斜率
    ex2()                    例 5.2  ẋ = y − 8x³、ẏ = 2y − 4x − 2y³；ex2_poly(x) = 1 − 4x² + 256x⁸；ex2_poly_min() -> (最小值, x)
    ex2_sides() -> dict      矩形四邊 top、bottom、right、left 的 (法向分量的最不利值)；ex2_V(x, y) = 5x² − xy + y²（V̇ 的線性部分 = 4x² + 3y²）
    ex2_Vdot(x, y)、ex2_ellipse(c=EX2_C, n=240) -> (N,2)   挖掉的小橢圓 V = c（上面流向外）
    ex3()                    例 5.3（式 (5.7)）；ex3_rdot(r, th) = r(1 − 2r² − r² sin²θ)；ex3_div_ellipse(n=240) -> (n,2)  div X = 0 的橢圓 4x² + 6y² = 1
    ex5(k)                   例 5.5 的 k = "a"…"e"；.psi（只有 (e) 有 1/(xy)）；ex6()  例 5.6
    ex6_div(x, y, m_, n_)    div(ψX) 的正確公式：x^m y^n[(m+2n+3) + (−4m+3n−5)x + (m−2n−3)y]；EX6_BOOK = (1/2, −5/4)、EX6_FIX = (0, −3/2)
    lienard14()              例 5.4（圖 5.8）的 14 次 Liénard；LIENARD_A = {2: 90, …}；lienard_f(x)
    exer1()                  習題 5.1（備用）

積分與極限環（一律 LSODA；stiff 的系統不要用 RK45）
    orbit(m, z0, t_end, n=2000, rtol=1e-9, atol=1e-11, method="LSODA") -> (t, X)   t_end < 0 就往回積
    cycle_stats(m, z0, t_settle=300, t_more=None, col=0) -> dict(T, T_fft, xmin, xmax, ymin, ymax, cycle)   有快取
        穩定化之後用截面（事件法）與 FFT 兩種算法求週期；cycle 是一整圈 (N,2)；**不穩定環不能用這個**（反向用 first_return）
    first_return(m, x0, sign=1, t_max=400) -> (x1, T)   正 x 軸上 y = 0 的回返映射（sign = −1：反向積分）；出框回傳 (None, None)
    find_cycles_lienard() -> dict(stable=[…], unstable=[…])   例 5.4 所有的環；每個 dict(x, T, xmax, ymax, mu, cycle)；mu＝∮div X dt（< 0 穩定、> 0 不穩定）；有快取
    floquet_exponent(m, cycle_pts, T)   ∮ div X dt（沿一圈的梯形積分）

判準
    div(m, p, h=1e-5)                  數值散度（中心差分）；weighted_div(m, psi, p, h=1e-5)   數值 div(ψX)
    index_along(F, curve) -> float     沿閉曲線累加向量方向角 / 2π（F(p) -> (u, v)，curve (N,2)，首尾不必相同）
    angles_along(F, curve) -> (N,)     累加後的角度（弧度，由 0 起算；Compass 同一公式）
    circle(c, r, n=720) -> (N,2)       逆時針的圓；INDEX_FIELDS  dict 名稱 -> 線性場（node、focus、center、saddle），指標例子
    closed_flux(m, pts)                ∮ P dy − Q dx（Green 定理的邊界項，閉軌上 = 0）
    div_area(m, pts, nr=400, nth=720) -> (total, pos, neg)    區域內（對原點星形）∬ div X 的總和、正部、負部

攝動（ε 預設照書）
    ex7_terms(t) -> (x0, x1, x2)、ex7_approx(t, eps, order)、ex7_exact(t, eps)
    duffing_x0(t)、duffing_x1(t)、duffing_xP(t, eps)、duffing_tau(t, eps)、duffing_xLP(t, eps)、duffing_numeric(t, eps)、duffing_period_lp(eps)
    ex10_resonance(a, w1) -> (sin 係數, cos 係數)   例 5.10：O(ε) 右邊 sin τ、cos τ 的係數 −a(1 − a²/4)、2ω₁a
    R_slow(tau1, a)、Rdot(R) = R/2 − R³/8、vdp_ms(t, eps, a)、vdp_numeric(t, eps, a) -> (x, ẋ)、amp_cross(t, X, level)（數值振幅第一次超過 level 的時刻）、ms_cross(level, a, eps)（公式的同一件事）

給場景的數字
    card_values(*parts) -> dict    不給 parts 就全算（約 20 秒，含例 5.4）；parts 是 "vdp"、"fhn"、"ex1"、"ex2"、"ex3"、"ex4"、"ex5"、"ex6"、"ex7"、"ex8"、"ex10"、"ex11"、"exer1" 的子集；
                                   場景的 check_math() 只取自己要的 part（例 V = DL.card_values("ex2")["ex2"]）；process 內有快取
    verify_book_text(md_dir=None)  書上錯誤的原文核對（讀 ref\md\5.1.md–5.4.md；找不到資料夾就回傳 None）

check()：ref\md\ch05_formulas.md 的每個數字，兩種獨立算法（截面 vs FFT、LSODA vs Radau、正向 vs 反向、解析 vs 數值、sympy vs 差分）；
書上錯誤 1–8；`python utils/ds_limit.py` 印出「ds_limit 全部驗證通過」（約 1 分鐘）。
"""
import math
import sys

import numpy as np
from scipy.integrate import solve_ivp

try:                                    # lynch_ds：codes/utils/ds_limit.py；combkit：combkit/ds_limit.py
    from . import ds_core as C
    from . import ds_species as SP
except ImportError:
    try:
        from .. import ds_core as C  # type: ignore
        from .. import ds_species as SP  # type: ignore
    except (ImportError, ValueError):   # 直接執行 python utils/ds_limit.py
        import ds_core as C  # type: ignore
        import ds_species as SP  # type: ignore

Model = SP.Model
TOL = dict(rtol=1e-9, atol=1e-11)


def _numjac(fs):
    def J(x, y):
        return C.jacobian(lambda p: np.array(fs(p[0], p[1]), dtype=float), (x, y))
    return J


# ============================================================ 5.1 歷史：Rayleigh、van der Pol、FitzHugh–Nagumo、Liénard
def rayleigh(eps=1.0):
    def fs(x, y):
        return y, -x - eps * (y * y / 3 - 1) * y

    def jac(x, y):
        return [[0.0, 1.0], [-1.0, -eps * (y * y - 1)]]
    tex = (r"\dot x=y", r"\dot y=-x-\varepsilon\Big(\frac{y^2}{3}-1\Big)y")
    return Model(f"5.1(eps={eps})", "Rayleigh（小提琴弦）", 114, tex, fs, jac, {"O": (0.0, 0.0)}, ((-3, 3), (-3, 3)), dict(eps=eps))


def vdp(eps=1.0):
    def fs(x, y):
        return y, -x - eps * (x * x - 1) * y

    def jac(x, y):
        return [[0.0, 1.0], [-1.0 - 2 * eps * x * y, -eps * (x * x - 1)]]
    tex = (r"\dot x=y", r"\dot y=-x-\varepsilon\Big(x^2-1\Big)y")
    box = ((-3, 3), (-9, 9)) if eps > 2 else ((-3, 3), (-3, 3))
    return Model(f"5.2(eps={eps})", "van der Pol（真空管）", 114, tex, fs, jac, {"O": (0.0, 0.0)}, box, dict(eps=eps))


def vdp_printed(eps=0.01):
    """式 (5.13) 照書上印的符號（書上錯誤 1）：ẍ + x = ε(x² − 1)ẋ。"""
    def fs(x, y):
        return y, -x + eps * (x * x - 1) * y

    def jac(x, y):
        return [[0.0, 1.0], [-1.0 + 2 * eps * x * y, eps * (x * x - 1)]]
    tex = (r"\dot x=y", r"\dot y=-x+\varepsilon\Big(x^2-1\Big)y")
    return Model(f"5.13printed(eps={eps})", "式 (5.13) 照印的符號", 130, tex, fs, jac, {"O": (0.0, 0.0)}, ((-3, 3), (-3, 3)), dict(eps=eps))


def fhn(gamma=2.54, theta=0.14, omega=0.112, eps=0.01):
    def fs(u, v):
        return -u * (u - theta) * (u - 1) - v + omega, eps * (u - gamma * v)

    def jac(u, v):
        return [[-(3 * u * u - 2 * (1 + theta) * u + theta), -1.0], [eps, -eps * gamma]]
    roots = np.roots([-1.0, 1 + theta, -theta - 1 / gamma, omega])
    ue = float(min(roots[np.abs(roots.imag) < 1e-9].real, key=lambda r: abs(r - 0.5)))
    tex = (r"\dot u=-u(u-\theta)(u-1)-v+\omega", r"\dot v=\varepsilon(u-\gamma v)")
    return Model("5.3fig", "FitzHugh–Nagumo 神經元", 116, tex, fs, jac, {"E": (ue, ue / gamma)}, ((-0.5, 1.5), (0.0, 0.3)),
                 dict(gamma=gamma, theta=theta, omega=omega, eps=eps), labels=("u", "v"))


FHN_BOOK = fhn()
FHN_START = (0.5, 0.09)                     # Program 05a 的起點


def fhn_nullclines(m, u):
    p = m.params
    u = np.asarray(u, float)
    return -u * (u - p["theta"]) * (u - 1) + p["omega"], u / p["gamma"]


LIENARD_A = {2: 90.0, 4: -882.0, 6: 2598.4, 8: -3359.997, 10: 2133.34, 12: -651.638, 14: 76.38}
_LIEN_C = [LIENARD_A[k] for k in sorted(LIENARD_A, reverse=True)]       # a14, …, a2


def lienard_f(x):
    """例 5.4 的阻尼 f(x) = a₂x² + … + a₁₄x¹⁴（Horner）。"""
    u, s = x * x, 0.0
    for c in _LIEN_C:
        s = (s + c) * u
    return s


def _lienard_fp(x):
    u, s = x * x, 0.0
    for k, c in zip(range(14, 0, -2), _LIEN_C):
        s = s * u + k * c
    return s * x


def lienard14():
    def fs(x, y):
        return y, -x - y * lienard_f(x)

    def jac(x, y):
        return [[0.0, 1.0], [-1.0 - y * _lienard_fp(x), -lienard_f(x)]]
    tex = (r"\dot x=y", r"\dot y=-x-y\Big(a_2x^2+a_4x^4+\cdots+a_{14}x^{14}\Big)")
    return Model("5.4", "14 次 Liénard 系統", 123, tex, fs, jac, {"O": (0.0, 0.0)}, ((-2.5, 2.5), (-3.5, 3.5)), dict(LIENARD_A))


# ============================================================ 5.2 極限集、Poincaré–Bendixson、Dulac
EX1_P = (0.5, 0.0)
EX1_Q = (4.0, 0.0)


def rdot_ex1(r):
    return r * (1 - r) * (2 - r) * (3 - r)


def rdot_semi(r):
    return r * (1 - r) ** 2


def rdot_slope(rdot, r, h=1e-6):
    return (rdot(r + h) - rdot(r - h)) / (2 * h)


def _polar_model(key, zh, page, g, gp, tex):
    """ṙ = r g(r)、θ̇ = −1 的直角座標寫法：ẋ = g x + y、ẏ = g y − x。"""
    def fs(x, y):
        rr = np.sqrt(x * x + y * y)
        gg = g(rr)
        return gg * x + y, gg * y - x

    def jac(x, y):
        rr = math.hypot(x, y)
        gg = g(rr)
        k = gp(rr) / rr if rr > 1e-12 else 0.0
        return [[gg + k * x * x, 1.0 + k * x * y], [-1.0 + k * x * y, gg + k * y * y]]
    return Model(key, zh, page, tex, fs, jac, {"O": (0.0, 0.0)}, ((-4.5, 4.5), (-4.5, 4.5)), {})


def polar_cycles():
    return _polar_model("5.1ex", "三個同心圓", 119,
                        lambda r: (1 - r) * (2 - r) * (3 - r), lambda r: -(2 - r) * (3 - r) - (1 - r) * (3 - r) - (1 - r) * (2 - r),
                        (r"\dot r=r(1-r)(2-r)(3-r)", r"\dot\theta=-1"))


def semistable():
    return _polar_model("semi", "半穩定的環（本系列的例子）", 118, lambda r: (1 - r) ** 2, lambda r: -2 * (1 - r),
                        (r"\dot r=r(1-r)^2", r"\dot\theta=-1"))


EX2_RECT = ((-1.0, 1.0), (-2.0, 2.0))
EX2_C = 0.1                                  # 挖掉的小橢圓 V = 0.1


def ex2():
    def fs(x, y):
        return y - 8 * x ** 3, 2 * y - 4 * x - 2 * y ** 3

    def jac(x, y):
        return [[-24 * x * x, 1.0], [-4.0, 2 - 6 * y * y]]
    tex = (r"\dot x=y-8x^3", r"\dot y=2y-4x-2y^3")
    return Model("5.2ex", "例 5.2：矩形陷阱", 120, tex, fs, jac, {"O": (0.0, 0.0)}, ((-1.2, 1.2), (-2.4, 2.4)), {})


def ex2_poly(x):
    x = np.asarray(x, float)
    return 1 - 4 * x ** 2 + 256 * x ** 8


def ex2_poly_min():
    """p′ = −8x + 2048x⁷ = 0 ⇒ x⁶ = 1/256 ⇒ x = 2^{−4/3}；最小值 1 − 3·2^{−8/3}。"""
    x = 2.0 ** (-4 / 3)
    return 1 - 3 * 2.0 ** (-8 / 3), x


def ex2_sides(n=401):
    m = ex2()
    xs, ys = np.linspace(-1, 1, n), np.linspace(-2, 2, n)
    return dict(top=float(np.max(m.fs(xs, 2.0)[1])), bottom=float(np.min(m.fs(xs, -2.0)[1])),
                right=float(np.max(m.fs(1.0, ys)[0])), left=float(np.min(m.fs(-1.0, ys)[0])))


def ex2_V(x, y):
    return 5 * x * x - x * y + y * y


def ex2_Vdot(x, y):
    """V̇ = ∂V/∂x ẋ + ∂V/∂y ẏ = 4x² + 3y² − 80x⁴ + 8x³y + 2xy³ − 4y⁴。"""
    return 4 * x * x + 3 * y * y - 80 * x ** 4 + 8 * x ** 3 * y + 2 * x * y ** 3 - 4 * y ** 4


def ex2_ellipse(c=EX2_C, n=240):
    A = np.array([[5.0, -0.5], [-0.5, 1.0]])
    w, Q = np.linalg.eigh(A)
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    U = np.column_stack([np.sqrt(c / w[0]) * np.cos(th), np.sqrt(c / w[1]) * np.sin(th)])
    return U @ Q.T


def ex3():
    def fs(x, y):
        g = 1 - 2 * x * x - 3 * y * y
        return -y + x * g, x + y * g

    def jac(x, y):
        g = 1 - 2 * x * x - 3 * y * y
        return [[g - 4 * x * x, -1 - 6 * x * y], [1 - 4 * x * y, g - 6 * y * y]]
    tex = (r"\dot x=-y+x(1-2x^2-3y^2)", r"\dot y=x+y(1-2x^2-3y^2)")
    return Model("5.3ex", "例 5.3：環形區域", 122, tex, fs, jac, {"O": (0.0, 0.0)}, ((-1.2, 1.2), (-1.2, 1.2)), {})


def ex3_rdot(r, th):
    return r * (1 - 2 * r * r - r * r * np.sin(th) ** 2)


def ex3_div_ellipse(n=240):
    """div X = 0 的橢圓 4x² + 6y² = 1（在極限環裡面）：內部 div X > 0、外部 < 0。"""
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return np.column_stack([0.5 * np.cos(th), math.sqrt(1 / 6) * np.sin(th)])


# ============================================================ 5.3 不存在
def ex5(k):
    if k == "a":
        fs = lambda x, y: (1 + y * y - np.exp(x * y), x * y + np.cos(y) ** 2)                  # noqa: E731
        tex = (r"\dot x=1+y^2-e^{xy}", r"\dot y=xy+\cos^2 y")
        eqs, psi = {}, None
    elif k == "b":
        fs = lambda x, y: (y * y - x, y + x * x + y * x ** 3)                                   # noqa: E731
        tex = (r"\dot x=y^2-x", r"\dot y=y+x^2+yx^3")
        eqs, psi = {"O": (0.0, 0.0)}, None
    elif k == "c":
        fs = lambda x, y: (y + x ** 3, x + y + y ** 3)                                          # noqa: E731
        tex = (r"\dot x=y+x^3", r"\dot y=x+y+y^3")
        eqs, psi = {"O": (0.0, 0.0)}, None
    elif k == "d":
        fs = lambda x, y: (2 * x * y - 2 * y ** 4, x * x - y * y - x * y ** 3)                  # noqa: E731
        tex = (r"\dot x=2xy-2y^4", r"\dot y=x^2-y^2-xy^3")
        eqs, psi = {"O": (0.0, 0.0)}, None
    elif k == "e":
        fs = lambda x, y: (x * (2 - y - x), y * (4 * x - x * x - 3))                            # noqa: E731
        tex = (r"\dot x=x(2-y-x)", r"\dot y=y(4x-x^2-3)")
        eqs, psi = {"O": (0.0, 0.0), "A": (2.0, 0.0), "B": (1.0, 1.0), "C": (3.0, -1.0)}, (lambda x, y: 1 / (x * y))
    else:
        raise ValueError(k)
    m = Model(f"5.5{k}", f"例 5.5({k})", 126, tex, fs, _numjac(fs), eqs, ((-3, 3), (-3, 3)), {})
    m.psi = psi
    return m


EX6_BOOK = (0.5, -1.25)
EX6_FIX = (0.0, -1.5)


def ex6():
    def fs(x, y):
        return x * (1 - 4 * x + y), y * (2 + 3 * x - 2 * y)

    def jac(x, y):
        return [[1 - 8 * x + y, x], [3 * y, 2 + 3 * x - 4 * y]]
    tex = (r"\dot x=x(1-4x+y)", r"\dot y=y(2+3x-2y)")
    return Model("5.6ex", "例 5.6", 126, tex, fs, jac, {"O": (0.0, 0.0)}, ((-1, 2), (-1, 2)), {})


def ex6_div(x, y, m_, n_):
    """div(ψX)，ψ = x^m y^n（x、y > 0）的正確公式（第一個係數是 m+2n+3，書上印 m+2n+2）。"""
    return x ** m_ * y ** n_ * ((m_ + 2 * n_ + 3) + (-4 * m_ + 3 * n_ - 5) * x + (m_ - 2 * n_ - 3) * y)


def exer1():
    def fs(x, y):
        r2 = x * x + y * y
        return y + x * (0.5 - r2), -x + y * (1 - r2)

    def jac(x, y):
        r2 = x * x + y * y
        return [[0.5 - r2 - 2 * x * x, 1 - 2 * x * y], [-1 - 2 * x * y, 1 - r2 - 2 * y * y]]
    tex = (r"\dot x=y+x\Big(\frac12-x^2-y^2\Big)", r"\dot y=-x+y\Big(1-x^2-y^2\Big)")
    return Model("5.E1", "習題 5.1", 139, tex, fs, jac, {"O": (0.0, 0.0)}, ((-1.5, 1.5), (-1.5, 1.5)), {})


# ============================================================ 積分與極限環
def _rhs(m, sign=1):
    def g(t, z):
        a, b = m.fs(z[0], z[1])
        return [sign * a, sign * b]
    return g


def _jac(m, sign=1):
    return lambda t, z: sign * m.jac(z)


def orbit(m, z0, t_end, n=2000, rtol=1e-9, atol=1e-11, method="LSODA", t_eval=None):
    """(t, X)：X 是 (N,2)。stiff 系統（vdp ε=5、FHN、Liénard）都安全。t_end < 0 往回積。"""
    t_eval = np.linspace(0.0, t_end, n) if t_eval is None else np.asarray(t_eval, float)
    kw = {} if method in ("RK45", "RK23", "DOP853") else {"jac": _jac(m)}
    s = solve_ivp(_rhs(m), (0.0, float(t_end)), np.array(z0, float), t_eval=t_eval, method=method, rtol=rtol, atol=atol, **kw)
    if not s.success:
        raise RuntimeError(s.message)
    return s.t, s.y.T


_CYCLE_CACHE = {}


def cycle_stats(m, z0, t_settle=300.0, t_more=None, col=0, n_cycle=1600):
    """穩定化之後的週期（截面事件法 vs FFT）、範圍與一整圈的點列。"""
    key = (m.key, tuple(np.round(z0, 9)), t_settle)
    if key in _CYCLE_CACHE:
        return _CYCLE_CACHE[key]
    _, X0 = orbit(m, z0, t_settle, n=2)
    z1 = X0[-1]
    t_try = t_more or 60.0
    t, X = orbit(m, z1, t_try, n=4001)
    lvl = 0.5 * (X[:, col].min() + X[:, col].max())

    def sec(tt, z):
        return z[col] - lvl
    sec.direction = 1
    s = solve_ivp(_rhs(m), (0.0, t_try), z1, events=sec, method="LSODA", jac=_jac(m), **TOL)
    te = s.t_events[0]
    while len(te) < 3:
        t_try *= 3
        s = solve_ivp(_rhs(m), (0.0, t_try), z1, events=sec, method="LSODA", jac=_jac(m), **TOL)
        te = s.t_events[0]
    T = float(np.mean(np.diff(te)))
    zs = s.y_events[0][1]
    # 一整圈（從截面上的點出發）：範圍用這一圈的密集取樣
    tc, Xc = orbit(m, zs, T, n=n_cycle)
    tf, Xf = orbit(m, zs, 12 * T, n=12 * 512 + 1)
    T_fft = SP.fft_period(tf, Xf, col=col)
    out = dict(T=T, T_fft=float(T_fft), xmin=float(Xc[:, 0].min()), xmax=float(Xc[:, 0].max()),
               ymin=float(Xc[:, 1].min()), ymax=float(Xc[:, 1].max()), cycle=Xc, z=zs.copy())
    _CYCLE_CACHE[key] = out
    return out


def first_return(m, x0, sign=1, t_max=400.0, ybound=40.0, rtol=1e-9, atol=1e-11, method="LSODA"):
    """從 (x0, 0)（x0 > 0）出發，順時針繞一圈回到正 x 軸（sign = −1：反向時間）-> (x1, T)；逃走或超時回傳 (None, None)。"""
    def sec(t, z):
        return z[1]
    sec.direction = -sign

    def esc(t, z):
        return ybound - abs(z[1])
    esc.terminal = True
    s = solve_ivp(_rhs(m, sign), (0.0, t_max), [x0, 0.0], events=(sec, esc), method=method, jac=_jac(m, sign), rtol=rtol, atol=atol)
    for tt, zz in zip(s.t_events[0], s.y_events[0]):
        if tt > 1e-3 and zz[0] > 0:
            return float(zz[0]), float(tt)
    return None, None


def floquet_exponent(m, pts, T):
    """沿一圈的 ∮ div X dt（pts 是等時間間隔的一圈，首尾相接）：< 0 穩定、> 0 不穩定（特徵乘數 = e^{這個值}）。"""
    d = np.array([np.trace(m.jac(p)) for p in pts])
    return float(np.trapezoid(d, dx=T / (len(pts) - 1))) if hasattr(np, "trapezoid") else float(np.trapz(d, dx=T / (len(pts) - 1)))


LIENARD_SEEDS = (1.0, 1.4, 1.75)            # 穩定環的起點（正 x 軸）
LIENARD_GAPS = ((0.70, 0.75), (1.20, 1.25), (1.55, 1.70))     # 回返映射的跳躍（不穩定環在裡面）
_LIEN = {}


def _cycle_from(m, x, T, sign=1):
    """一整圈的點列；不穩定環（sign = −1）往回積（正向積分會離開它），再反過來排成正向時間。"""
    t, X = orbit(m, (x, 0.0), sign * T, n=2400, method="Radau", rtol=1e-8, atol=1e-10)
    if sign < 0:
        X = X[::-1]
    return dict(x=x, T=T, xmax=float(np.abs(X[:, 0]).max()), ymax=float(np.abs(X[:, 1]).max()),
                mu=floquet_exponent(m, X, T), cycle=X)


def find_cycles_lienard():
    """穩定環：正向回返映射迭代；不穩定環：反向回返映射迭代（反向時它們才是吸引的）。"""
    if _LIEN:
        return _LIEN
    m = lienard14()
    stable, unstable = [], []
    for x0 in LIENARD_SEEDS:
        x = x0
        for _ in range(6):
            x1, T = first_return(m, x, 1)
            done = abs(x1 - x) < 1e-7
            x = x1
            if done:
                break
        stable.append(_cycle_from(m, x, T))
    for a, b in LIENARD_GAPS:
        x = 0.5 * (a + b)
        T = None
        for _ in range(8):
            x1, T = first_return(m, x, -1)
            if x1 is None:
                raise RuntimeError(f"反向積分逃走了 x={x}")
            done = abs(x1 - x) < 1e-7
            x = x1
            if done:
                break
        unstable.append(_cycle_from(m, x, T, -1))
    _LIEN.update(stable=stable, unstable=unstable)
    return _LIEN


# ============================================================ 判準
def div(m, p, h=1e-5):
    x, y = float(p[0]), float(p[1])
    return (m.fs(x + h, y)[0] - m.fs(x - h, y)[0] + m.fs(x, y + h)[1] - m.fs(x, y - h)[1]) / (2 * h)


def weighted_div(m, psi, p, h=1e-5):
    x, y = float(p[0]), float(p[1])

    def W(a, b):
        u, v = m.fs(a, b)
        return psi(a, b) * u, psi(a, b) * v
    return (W(x + h, y)[0] - W(x - h, y)[0] + W(x, y + h)[1] - W(x, y - h)[1]) / (2 * h)


def angles_along(F, curve):
    """沿 curve 的向量方向角，累加（去 2π 跳躍）、由 0 起算。curve 要夠密（相鄰點的方向差 < π）。"""
    pts = np.asarray(curve, float)
    th = np.array([math.atan2(*reversed([float(c) for c in F(p)])) for p in pts])
    th = np.unwrap(th)
    return th - th[0]


def index_along(F, curve):
    pts = np.asarray(curve, float)
    closed = np.vstack([pts, pts[:1]]) if np.linalg.norm(pts[0] - pts[-1]) > 1e-12 else pts
    return float(angles_along(F, closed)[-1] / (2 * np.pi))


def circle(c=(0.0, 0.0), r=1.0, n=720):
    th = np.linspace(0, 2 * np.pi, n + 1)
    return np.column_stack([c[0] + r * np.cos(th), c[1] + r * np.sin(th)])


INDEX_FIELDS = {
    "node": lambda p: (-p[0], -2 * p[1]),
    "focus": lambda p: (-p[0] - p[1], p[0] - p[1]),
    "center": lambda p: (-p[1], p[0]),
    "saddle": lambda p: (p[0], -p[1]),
}
INDEX_ZH = {"node": "節點", "focus": "焦點", "center": "中心", "saddle": "鞍點"}


def closed_flux(m, pts):
    """∮ P dy − Q dx（梯形）；pts 首尾相接。"""
    pts = np.asarray(pts, float)
    P, Q = m.fs(pts[:, 0], pts[:, 1])
    mx, my = 0.5 * (P[1:] + P[:-1]), 0.5 * (Q[1:] + Q[:-1])
    return float(np.sum(mx * np.diff(pts[:, 1]) - my * np.diff(pts[:, 0])))


def div_area(m, pts, nr=400, nth=720):
    """∬ div X（區域對原點星形，邊界 pts）-> (total, pos, neg)；極座標中點法，散度用中心差分。"""
    pts = np.asarray(pts, float)
    th0 = np.unwrap(np.arctan2(pts[:, 1], pts[:, 0]))
    rho0 = np.hypot(pts[:, 0], pts[:, 1])
    sgn = np.sign(th0[-1] - th0[0])
    order = np.argsort(sgn * th0)
    ths = (np.arange(nth) + 0.5) * 2 * np.pi / nth
    rho = np.interp(ths, (sgn * th0[order] - (sgn * th0[order])[0]), rho0[order], period=2 * np.pi)
    # 以上取 th 由 th0[0] 起算；再把角度平移回去
    base = sgn * th0[order][0]
    TH = ths[:, None] + base
    S = (np.arange(nr) + 0.5) / nr
    R = rho[:, None] * S[None, :]
    X, Y = R * np.cos(sgn * TH), R * np.sin(sgn * TH)
    h = 1e-5
    D = (m.fs(X + h, Y)[0] - m.fs(X - h, Y)[0] + m.fs(X, Y + h)[1] - m.fs(X, Y - h)[1]) / (2 * h)
    w = R * (rho[:, None] / nr) * (2 * np.pi / nth)
    v = D * w
    return float(v.sum()), float(v[v > 0].sum()), float(v[v < 0].sum())


# ============================================================ 5.4 攝動
def ex7_terms(t):
    t = np.asarray(t, float)
    e = np.exp(-t)
    return 2 * e, 4 * (e - e ** 2), 8 * (e - 2 * e ** 2 + e ** 3)


def ex7_approx(t, eps=0.3, order=2):
    x0, x1, x2 = ex7_terms(t)
    return x0 + (eps * x1 if order >= 1 else 0) + (eps ** 2 * x2 if order >= 2 else 0)


def ex7_exact(t, eps=0.3):
    return 1 / (eps + (0.5 - eps) * np.exp(np.asarray(t, float)))


def duffing_x0(t):
    return np.cos(np.asarray(t, float))


def duffing_x1(t):
    t = np.asarray(t, float)
    return 3 / 8 * t * np.sin(t) + np.cos(t) / 8 - np.cos(t) ** 3 / 8


def duffing_xP(t, eps=0.01):
    return duffing_x0(t) + eps * duffing_x1(t)


def duffing_tau(t, eps=0.01):
    return np.asarray(t, float) * (1 - 3 / 8 * eps - 21 / 256 * eps ** 2)


def duffing_xLP(t, eps=0.01):
    tau = duffing_tau(t, eps)
    return np.cos(tau) + eps / 8 * np.sin(tau) ** 2 * np.cos(tau)


def duffing_period_lp(eps=0.01):
    return 2 * np.pi / (1 - 3 / 8 * eps - 21 / 256 * eps ** 2)


def _duffing_model(eps):
    def fs(x, y):
        return y, -x + eps * x ** 3

    def jac(x, y):
        return [[0.0, 1.0], [-1 + 3 * eps * x * x, 0.0]]
    return Model(f"5.12(eps={eps})", "Duffing", 129, (r"\dot x=y", r"\dot y=-x+\varepsilon x^3"), fs, jac,
                 {"O": (0.0, 0.0)}, ((-2, 2), (-2, 2)), dict(eps=eps))


def duffing_numeric(t, eps=0.01, x0=1.0):
    t = np.asarray(t, float)
    return orbit(_duffing_model(eps), (x0, 0.0), float(t[-1]), t_eval=t, rtol=1e-10, atol=1e-12, method="DOP853")[1][:, 0]


def ex10_resonance(a, w1):
    """x₀ = a cos τ 代入 O(ε) 的右邊 (1 − x₀²)x₀′ − 2ω₁x₀″：sin τ、cos τ 的係數。"""
    return -a * (1 - a * a / 4), 2 * w1 * a


def R_slow(tau1, a):
    return 2 / np.sqrt(1 + (4 / a ** 2 - 1) * np.exp(-np.asarray(tau1, float)))


def Rdot(R):
    R = np.asarray(R, float)
    return R / 2 - R ** 3 / 8


def vdp_ms(t, eps=0.01, a=1.0):
    t = np.asarray(t, float)
    return R_slow(eps * t, a) * np.cos(t)


def vdp_numeric(t, eps=0.01, a=1.0):
    """(x, ẋ)（(N,) 兩條）：ẍ + x = ε(1 − x²)ẋ，x(0) = a、ẋ(0) = 0，t 是等距的取樣點（t[0] = 0）。"""
    t = np.asarray(t, float)
    _, X = orbit(vdp(eps), (a, 0.0), float(t[-1]), t_eval=t, rtol=1e-9, atol=1e-11)
    return X[:, 0], X[:, 1]


def ms_cross(level, a=0.1, eps=0.05):
    """公式 R(εt) = level 的時刻：t = ln[(4/a² − 1)/(4/level² − 1)]/ε。"""
    return math.log((4 / a ** 2 - 1) / (4 / level ** 2 - 1)) / eps


def amp_cross(t, X, level):
    """振幅 √(x² + ẋ²) 第一次超過 level 的時刻（線性內插）。"""
    r = np.hypot(X[:, 0], X[:, 1])
    k = int(np.argmax(r > level))
    return float(t[k - 1] + (level - r[k - 1]) / (r[k] - r[k - 1]) * (t[k] - t[k - 1]))


# ============================================================ 給場景的數字
_CARD = {}


def _part_vdp():
    out = {"rayleigh": {}, "vdp": {}}
    c = cycle_stats(rayleigh(1.0), (0.1, 0.0), 200.0)
    out["rayleigh"][1.0] = {k: c[k] for k in ("T", "T_fft", "xmin", "xmax", "ymin", "ymax")}
    for eps, ts in ((0.05, 2000.0), (1.0, 300.0), (5.0, 300.0)):
        c = cycle_stats(vdp(eps), (0.1, 0.0), ts)
        out["vdp"][eps] = {k: c[k] for k in ("T", "T_fft", "xmin", "xmax", "ymin", "ymax")}
    return out


def _part_fhn():
    m = FHN_BOOK
    k = m.kind("E")
    c = cycle_stats(m, FHN_START, 1500.0, t_more=400.0)
    return dict(E=m.eqs["E"], eig=k["eig"], kind=k["kind"], T=c["T"], T_fft=c["T_fft"], umin=c["xmin"], umax=c["xmax"], vmin=c["ymin"], vmax=c["ymax"])


def _part_ex1():
    slopes = {r: float(rdot_slope(rdot_ex1, r)) for r in (1.0, 2.0, 3.0)}
    return dict(slopes=slopes, signs={r: float(np.sign(rdot_ex1(r))) for r in (0.5, 1.5, 2.5, 3.5)},
                T=2 * math.pi, semi_slope_left=float(rdot_slope(rdot_semi, 1.0)), origin_eig=polar_cycles().kind("O")["eig"])


def _part_ex2():
    m = ex2()
    pmin, xmin = ex2_poly_min()
    c = cycle_stats(m, (0.05, 0.0), 100.0)
    k = m.kind("O")
    E = ex2_ellipse()
    V = ex2_Vdot(E[:, 0], E[:, 1])
    return dict(pmin=pmin, xmin=xmin, eig=k["eig"], kind=k["kind"], sides=ex2_sides(), T=c["T"], T_fft=c["T_fft"],
                xmax=c["xmax"], ymax=c["ymax"], ell_c=EX2_C, ell_xmax=float(np.abs(E[:, 0]).max()), ell_ymax=float(np.abs(E[:, 1]).max()), Vdot_min=float(V.min()))


def _part_ex3():
    m = ex3()
    c = cycle_stats(m, (0.1, 0.0), 60.0)
    rr = np.hypot(c["cycle"][:, 0], c["cycle"][:, 1])
    th = np.linspace(0, 2 * np.pi, 721)
    tot, pos, neg = div_area(m, c["cycle"])
    return dict(T=c["T"], T_fft=c["T_fft"], rmin=float(rr.min()), rmax=float(rr.max()), xmax=c["xmax"], ymax=c["ymax"],
                rb=(1 / math.sqrt(3), 1 / math.sqrt(2)), rdot_half=(float(ex3_rdot(0.5, th).min()), float(ex3_rdot(0.5, th).max())),
                rdot_one=(float(ex3_rdot(1.0, th).min()), float(ex3_rdot(1.0, th).max())),
                flux=closed_flux(m, c["cycle"]), div_total=tot, div_pos=pos, div_neg=neg)


def _part_ex4():
    L = find_cycles_lienard()
    f = lambda d: {k: d[k] for k in ("x", "T", "xmax", "ymax", "mu")}       # noqa: E731
    return dict(stable=[f(d) for d in L["stable"]], unstable=[f(d) for d in L["unstable"]],
                f16=float(lienard_f(1.6)), f2=float(lienard_f(2.0)), a2=LIENARD_A[2])


def _part_ex5():
    out = {}
    for k, pts in (("b", [(0.0, 0.0)]),):
        out[k] = dict(eig=ex5(k).kind("O")["eig"], kind=ex5(k).kind("O")["kind"],
                      index=index_along(lambda p: ex5(k).fs(p[0], p[1]), circle((0, 0), 0.2)))
    return out


def _part_ex6():
    return dict(book=EX6_BOOK, fix=EX6_FIX, c_book=(1.0, -43 / 4), x_root=4 / 43, c_fix=-19 / 2)


def _part_ex7():
    t = np.linspace(0, 5, 501)
    ex = ex7_exact(t)
    return dict(errs={o: float(np.abs(ex - ex7_approx(t, 0.3, o)).max()) for o in (0, 1, 2)})


def _part_ex8():
    t = np.linspace(0, 100, 20001)
    N = duffing_numeric(t)
    e0, eP, eL = np.abs(N - duffing_x0(t)), np.abs(N - duffing_xP(t)), np.abs(N - duffing_xLP(t))
    ev = lambda tt, z: z[1]                                                  # noqa: E731
    ev.direction = -1
    s = solve_ivp(_rhs(_duffing_model(0.01)), (0, 100), [1.0, 0.0], events=ev, method="DOP853", rtol=1e-11, atol=1e-12)
    Tn = float(np.diff(s.t_events[0]).mean())
    return dict(e0=float(e0.max()), eP=float(eP.max()), eLP=float(eL.max()), w1=-3 / 8, w2=-21 / 256, T_lp=float(duffing_period_lp()), T_num=Tn,
                eP_early=float(eP[t <= 10].max()))


def _part_ex10():
    return dict(a1=ex10_resonance(1.0, 0.0), a2=ex10_resonance(2.0, 0.0), sin_a1=-3 / 4)


def _part_ex11():
    t = np.linspace(0, 100, 20001)
    xN, yN = vdp_numeric(t, 0.01, 1.0)
    ms = vdp_ms(t, 0.01, 1.0)
    amp_num = float(np.abs(xN[-700:]).max())
    t2 = np.linspace(0, 800, 40001)
    X2 = np.column_stack(vdp_numeric(t2, 0.05, 0.1))
    tc1, tc2 = amp_cross(t2, X2, 1.0), amp_cross(t2, X2, 1.9)
    xb = orbit(vdp_printed(0.01), (1.0, 0.0), 100.0, t_eval=t)[1][:, 0]
    return dict(fig514_printed=float(np.abs(xb - ms).max()), err=float(np.abs(xN - ms).max()), amp100_num=amp_num, amp100_ms=float(R_slow(1.0, 1.0)), printed_amp100=float(np.abs(xb[-700:]).max()),
                t_num={1.0: tc1, 1.9: tc2}, t_ms={1.0: ms_cross(1.0), 1.9: ms_cross(1.9)}, turns19=tc2 / (2 * math.pi))


def _part_exer1():
    c = cycle_stats(exer1(), (0.1, 0.0), 80.0)
    return {k: c[k] for k in ("T", "xmax", "ymax")}


_PARTS = dict(vdp=_part_vdp, fhn=_part_fhn, ex1=_part_ex1, ex2=_part_ex2, ex3=_part_ex3, ex4=_part_ex4, ex5=_part_ex5, ex6=_part_ex6,
              ex7=_part_ex7, ex8=_part_ex8, ex10=_part_ex10, ex11=_part_ex11, exer1=_part_exer1)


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
    if not (md / "5.2.md").exists():
        return None
    t2, t3, t4 = [(md / f"5.{k}.md").read_text(encoding="utf-8") for k in (2, 3, 4)]
    return {
        "e1_513_sign": "ẍ + x = ϵ\n▯\nx2 −1\n▯\nẋ.\n(5.13)" in t4,
        "e2_R0": "R(0) = a\n2." in t4,
        "e3_5d_div": "−3x2y" in t3,
        "e4_ex6_coeff": "(m+2n+2)xmyn" in t3 and "Select m = 1\n2 and n = −5\n4" in t3,
        "e5_ex2_side": "On x = −1, |y| ≤2, ẏ = y + 8 > 0." in t2,
        "e6_linstedt": "Linstedt-Poincaré expansion" in t4,
        "e7_518_sign": "−R(τ1) sin(τ0 + θ(τ1))" in t4 and "= −2\n▯ dR\ndτ1\nsin(τ0 + θ(τ1)) + R(τ1) dθ" in t4,
    }


# ============================================================ 自我測試
def _near(a, b, tol, name=""):
    assert abs(a - b) <= tol, (name, a, b, tol)


def check():
    import sympy as sp
    import time
    t_start = time.time()

    def lap(name):
        print(f"  {name}（{time.time() - t_start:.1f}s）", flush=True)

    # ---- 5.1 van der Pol、Rayleigh：截面 vs FFT，LSODA vs Radau
    V = card_values("vdp", "fhn")
    R = V["vdp"]["rayleigh"][1.0]
    _near(R["T"], 6.6633, 2e-4, "Rayleigh T")
    _near(R["T_fft"], R["T"], 2e-2)
    _near(R["xmax"], 2.173, 2e-3)
    _near(R["ymax"], 2.009, 2e-3)
    expect = {0.05: (6.2842, 2.000, None), 1.0: (6.6633, 2.009, 2.678), 5.0: (11.6122, 2.022, 7.637)}
    for eps, (T, xm, ym) in expect.items():
        c = V["vdp"]["vdp"][eps]
        _near(c["T"], T, 2e-4, f"vdp {eps} T")
        _near(c["T_fft"], c["T"], 3e-2, f"vdp {eps} T_fft")
        _near(c["xmax"], xm, 1.5e-3, f"vdp {eps} xmax")
        _near(c["xmin"], -c["xmax"], 2e-3)
        if ym:
            _near(c["ymax"], ym, 1.5e-3, f"vdp {eps} ymax")
    _near(V["vdp"]["rayleigh"][1.0]["ymax"], V["vdp"]["vdp"][1.0]["xmax"], 1e-3, "Rayleigh 的 y 振幅＝vdP 的 x 振幅")
    _near(V["vdp"]["rayleigh"][1.0]["T"], V["vdp"]["vdp"][1.0]["T"], 1e-4)
    z = cycle_stats(vdp(5.0), (0.1, 0.0), 300.0)["z"]
    s = solve_ivp(_rhs(vdp(5.0)), (0, 11.6122 * 3), z, method="Radau", rtol=1e-8, atol=1e-10)
    assert np.linalg.norm(s.y[:, -1] - z) < 2e-2, "vdP ε=5：Radau 繞三圈回到同一點"
    # van der Pol 的積分器核對：自己的 RK4
    t_rk, X_rk = SP.rk4(vdp(1.0).fs, (1.0, 0.0), 30.0, 0.002, every=500)
    t_ls, X_ls = orbit(vdp(1.0), (1.0, 0.0), 30.0, t_eval=t_rk)
    assert np.abs(X_rk - X_ls).max() < 1e-5
    F = V["fhn"]
    _near(F["E"][0], 0.5329, 1e-4)
    _near(F["E"][1], 0.2098, 1e-4)
    _near(sorted(F["eig"].real)[0], 0.0251, 1e-4)
    _near(sorted(F["eig"].real)[1], 0.1726, 1e-4)
    assert F["kind"] == "unstable node"
    _near(F["T"], 94.8, 0.1, "FHN T")
    _near(F["T_fft"], F["T"], 0.5)
    for k, val in (("umin", -0.200), ("umax", 0.983), ("vmin", 0.085), ("vmax", 0.244)):
        _near(F[k], val, 1.5e-3, k)
    lap("5.1 Rayleigh、van der Pol、FitzHugh–Nagumo")

    # ---- 例 5.1、半穩定
    V = card_values("ex1")["ex1"]
    assert all(abs(V["slopes"][r] - v) < 1e-5 for r, v in ((1.0, -2), (2.0, 2), (3.0, -6)))
    assert [V["signs"][r] for r in (0.5, 1.5, 2.5, 3.5)] == [1, -1, 1, -1]
    m = polar_cycles()
    _, X = orbit(m, EX1_P, 40.0)
    _near(np.hypot(*X[-1]), 1.0, 1e-5, "Λ+(P)")
    _, X = orbit(m, EX1_P, -40.0)
    _near(np.hypot(*X[-1]), 0.0, 1e-5, "Λ−(P)")
    _, X = orbit(m, EX1_Q, 40.0)
    _near(np.hypot(*X[-1]), 3.0, 1e-5, "Λ+(Q)")
    _, X = orbit(m, (2.5, 0.0), 40.0)
    _near(np.hypot(*X[-1]), 3.0, 1e-5)
    _, X = orbit(m, (1.5, 0.0), 40.0)
    _near(np.hypot(*X[-1]), 1.0, 1e-5)
    _, X = orbit(m, (1.5, 0.0), -40.0)
    _near(np.hypot(*X[-1]), 2.0, 1e-5, "Γ2 是不穩定環")
    # 由 ∫dr/ṙ 驗證 Q 往回積會在有限時間逃到 ∞
    tb = -sum(1.0 / rdot_ex1(r) * (0.02) for r in np.arange(4.01, 2000, 0.02))
    assert tb < 0.4, "Λ−(Q) = ∞：往回積在有限時間跑到無限遠"
    tq = (lambda ti: ti[np.argmax(ti > 0)])(solve_ivp(_rhs(m), (0, 8), [1.0, 0.0], events=lambda t, z: z[1], rtol=1e-10, atol=1e-12).t_events[0])
    # Γ1 上順時針：t = π 到 (−1, 0)
    _near(tq, math.pi, 1e-6, "t1 = π")
    semi = semistable()
    _, X = orbit(semi, (0.5, 0.0), 80.0)
    assert 0.9 < np.hypot(*X[-1]) < 1.0, "半穩定：內側吸"
    _, X = orbit(semi, (1.2, 0.0), 3.0)
    assert np.hypot(*X[-1]) > 1.4, "半穩定：外側推"
    lap("例 5.1、半穩定")

    # ---- 例 5.2、5.3
    V = card_values("ex2", "ex3")
    E2 = V["ex2"]
    xs = np.linspace(0, 1, 200001)
    k = np.argmin(ex2_poly(xs))
    _near(E2["pmin"], float(ex2_poly(xs[k])), 1e-9, "例 5.2 最小值：解析 vs 掃描")
    _near(E2["pmin"], 0.5275, 1e-4)
    _near(E2["xmin"], 0.3969, 1e-4)
    assert np.allclose(sorted(E2["eig"], key=lambda z: z.imag), [1 - 1j * math.sqrt(3), 1 + 1j * math.sqrt(3)]) and E2["kind"] == "unstable focus"
    assert E2["sides"] == dict(top=-8.0, bottom=8.0, right=-6.0, left=6.0)
    X_, Y_ = sp.symbols("x y")
    P_, Q_ = Y_ - 8 * X_ ** 3, 2 * Y_ - 4 * X_ - 2 * Y_ ** 3
    assert sp.expand(sp.diff(5 * X_ ** 2 - X_ * Y_ + Y_ ** 2, X_) * P_ + sp.diff(5 * X_ ** 2 - X_ * Y_ + Y_ ** 2, Y_) * Q_
                     - (4 * X_ ** 2 + 3 * Y_ ** 2 - 80 * X_ ** 4 + 8 * X_ ** 3 * Y_ + 2 * X_ * Y_ ** 3 - 4 * Y_ ** 4)) == 0
    assert sp.expand(Q_.subs(Y_, 8 * X_ ** 3) + 4 * X_ * (1 - 4 * X_ ** 2 + 256 * X_ ** 8)) == 0
    assert E2["Vdot_min"] > 0, "小橢圓上流向外"
    _near(E2["T"], 3.7375, 2e-4)
    _near(E2["T_fft"], E2["T"], 1e-2)
    _near(E2["xmax"], 0.392, 1e-3)
    _near(E2["ymax"], 0.844, 1e-3)
    assert E2["ell_xmax"] < E2["xmax"] and E2["ell_ymax"] < E2["ymax"], "小橢圓在極限環裡面"
    # 兩種方向：從外面、從裡面都收斂到同一條
    c1 = cycle_stats(ex2(), (0.05, 0.0), 100.0)["cycle"]
    c2 = cycle_stats(ex2(), (0.9, 1.5), 100.0)["cycle"]
    assert SP.hausdorff(c1, c2) < 2e-3, "例 5.2：內外收斂到同一環"
    E3 = V["ex3"]
    _near(E3["rmin"], 0.5920, 1e-4)
    _near(E3["rmax"], 0.68256, 1e-5)         # 計畫 §0 的 0.6842 是暫態（極座標 dr/dθ 直接積分：0.682559）
    sP = solve_ivp(lambda th, r: r * (1 - 2 * r * r - r * r * np.sin(th) ** 2), (0, 40 * np.pi), [0.6], rtol=1e-11, atol=1e-13, dense_output=True)
    rP = sP.sol(np.linspace(38 * np.pi, 40 * np.pi, 4001))[0]
    _near(rP.max(), E3["rmax"], 1e-6, "例 5.3：dr/dθ vs 直角座標")
    _near(rP.min(), E3["rmin"], 1e-6)
    _near(E3["T"], 2 * math.pi, 1e-5)
    _near(E3["T_fft"], 2 * math.pi, 1e-2)
    assert E3["rb"][0] < E3["rmin"] and E3["rmax"] < E3["rb"][1]
    assert E3["rdot_half"][0] > 0 and E3["rdot_one"][1] < 0
    _near(E3["rdot_half"][0], 1 / 8, 1e-9)
    _near(E3["rdot_half"][1], 1 / 4, 1e-9)
    _near(E3["rdot_one"][0], -2.0, 1e-9)
    _near(E3["rdot_one"][1], -1.0, 1e-9)
    assert abs(E3["flux"]) < 2e-4, "閉軌上 ∮P dy − Q dx = 0"
    _near(E3["div_total"], 0.0, 5e-3, "Green：閉軌圍的 ∬div X = 0")
    assert E3["div_pos"] > 0.1 and E3["div_neg"] < -0.1
    m3 = ex3()
    P3 = -Y_ + X_ * (1 - 2 * X_ ** 2 - 3 * Y_ ** 2)
    Q3 = X_ + Y_ * (1 - 2 * X_ ** 2 - 3 * Y_ ** 2)
    assert sp.expand(sp.diff(P3, X_) + sp.diff(Q3, Y_) - 2 * (1 - 4 * X_ ** 2 - 6 * Y_ ** 2)) == 0
    rr = np.linspace(0.5001, 1, 40)
    tt = np.linspace(0, 2 * np.pi, 73)
    for r in rr:
        for th in tt:
            assert div(m3, (r * math.cos(th), r * math.sin(th))) < 0
    lap("例 5.2、5.3")

    # ---- 例 5.4：正向找穩定環、反向找不穩定環
    L = find_cycles_lienard()
    S, U = L["stable"], L["unstable"]
    _near(S[0]["xmax"], 1.025, 1e-3)
    _near(S[0]["ymax"], 1.843, 1e-3)
    _near(S[1]["xmax"], 1.419, 1e-3)
    _near(S[1]["ymax"], 2.288, 1e-3)
    assert all(d["mu"] < 0 for d in S) and all(d["mu"] > 0 for d in U), [(d["mu"]) for d in S + U]
    assert U[0]["x"] < S[0]["x"] < U[1]["x"] < S[1]["x"] < U[2]["x"] < S[2]["x"], "環一穩一不穩交替"
    m4 = lienard14()
    for u, lo, hi in zip(U, (None, S[0]["x"], S[1]["x"]), (S[0]["x"], S[1]["x"], S[2]["x"])):
        x0 = u["x"]
        up, _ = first_return(m4, x0 + 2e-3)
        dn, _ = first_return(m4, x0 - 2e-3)
        _near(up, hi, 1e-3, "不穩定環外側 → 下一個穩定環（正向）")
        assert dn < x0 - 2e-3, "不穩定環內側往內掉（正向）"
    # 穩定環用第二種積分器（Radau）再繞一圈
    for d in S:
        s = solve_ivp(_rhs(m4), (0.0, d["T"] * 1.02), [d["x"], 0.0], method="Radau", jac=_jac(m4), rtol=1e-8, atol=1e-10)
        k = np.argmin(np.abs(s.t - d["T"]))
        _near(s.y[0, k], d["x"], 3e-2, "Radau 再繞一圈")
    # 原點穩定：a2 = 90 > 0，小振幅回返映射往內
    assert first_return(m4, 0.2)[0] < 0.2 and lienard_f(0.1) > 0
    _near(lienard_f(1.6), -85.7, 0.1)
    assert lienard_f(2.0) > 1e4
    lap("例 5.4 Liénard：" + "、".join(f"{d['x']:.3f}" for d in sorted(S + U, key=lambda d: d["x"])))

    # ---- 例 5.5、5.6：sympy vs 差分
    k5 = {k: ex5(k) for k in "abcde"}
    syms = {"c": (Y_ + X_ ** 3, X_ + Y_ + Y_ ** 3, sp.Integer(1), 3 * X_ ** 2 + 3 * Y_ ** 2 + 1),
            "d": (2 * X_ * Y_ - 2 * Y_ ** 4, X_ ** 2 - Y_ ** 2 - X_ * Y_ ** 3, sp.Integer(1), -3 * X_ * Y_ ** 2),
            "e": (X_ * (2 - Y_ - X_), Y_ * (4 * X_ - X_ ** 2 - 3), 1 / (X_ * Y_), -1 / Y_)}
    for k, (Ps, Qs, psi, ans) in syms.items():
        assert sp.simplify(sp.diff(psi * Ps, X_) + sp.diff(psi * Qs, Y_) - ans) == 0, k
        pp = (0.7, 1.3)
        fun = lambda a, b: float(psi.subs({X_: a, Y_: b}))                   # noqa: E731
        _near(weighted_div(k5[k], fun, pp), float(ans.subs({X_: pp[0], Y_: pp[1]})), 1e-5, k)
    assert all(abs(float(sp.im(r))) > 1e-6 for r in sp.Poly(1 + Y_ ** 3 + Y_ ** 6).nroots()), "5(b) 只有原點"
    Vb = card_values("ex5")["ex5"]["b"]
    assert Vb["kind"] == "saddle" and abs(Vb["index"] + 1) < 1e-9
    # 5(a)：xy ≤ 0 時 e^{xy} ≤ 1 ≤ 1 + y²，等號只在 y = 0，但那時 ẏ = 1
    grid = np.linspace(-6, 6, 801)
    GX, GY = np.meshgrid(grid, grid)
    pa, qa = k5["a"].fs(GX, GY)
    assert (np.abs(pa) + np.abs(qa)).min() > 1e-3, "5(a) 格點上沒有平衡點"
    # 指標：線性場的四個例子，再用例 5.2、5.3 的極限環（Theorem 1）
    for name, val in (("node", 1), ("focus", 1), ("center", 1), ("saddle", -1)):
        _near(index_along(INDEX_FIELDS[name], circle((0, 0), 1.0)), val, 1e-9, name)
    _near(index_along(INDEX_FIELDS["saddle"], circle((3, 0), 1.0)), 0, 1e-9, "不圍住平衡點：指標 0")
    for mm, p0, ts in ((ex2(), (0.05, 0.0), 100.0), (ex3(), (0.1, 0.0), 60.0)):
        c = cycle_stats(mm, p0, ts)["cycle"]
        _near(index_along(lambda p: mm.fs(p[0], p[1]), c), -1 if mm.key == "5.2ex" else 1, 1e-9, "沿極限環走（順時針走 → −1）")
        _near(index_along(lambda p: mm.fs(p[0], p[1]), c[::-1] if mm.key == "5.2ex" else c), 1, 1e-9, "逆時針走 → +1")
    # 例 5.6
    m_, n_ = sp.symbols("m n")
    psi = X_ ** m_ * Y_ ** n_
    P6, Q6 = X_ * (1 - 4 * X_ + Y_), Y_ * (2 + 3 * X_ - 2 * Y_)
    expr = sp.simplify((sp.diff(psi * P6, X_) + sp.diff(psi * Q6, Y_)) / psi)
    assert sp.expand(expr - ((m_ + 2 * n_ + 3) + (-4 * m_ + 3 * n_ - 5) * X_ + (m_ - 2 * n_ - 3) * Y_)) == 0, "書上錯誤 4"
    assert sp.solve([m_ + 2 * n_ + 3, m_ - 2 * n_ - 3], [m_, n_]) == {m_: 0, n_: sp.Rational(-3, 2)}
    assert (-4 * sp.Integer(0) + 3 * sp.Rational(-3, 2) - 5) == sp.Rational(-19, 2)
    m6 = ex6()
    bk = lambda x, y: x ** EX6_BOOK[0] * y ** EX6_BOOK[1]                    # noqa: E731
    fx = lambda x, y: abs(y) ** EX6_FIX[1]                                   # noqa: E731
    _near(weighted_div(m6, bk, (0.03, 0.7)), 0.03 ** 0.5 * 0.7 ** -1.25 * (1 - 43 / 4 * 0.03), 1e-5)
    assert weighted_div(m6, bk, (0.03, 0.7)) > 0 > weighted_div(m6, bk, (1.0, 0.7)), "書上的 ψ：div(ψX) 在 x = 4/43 變號"
    _near(weighted_div(m6, fx, (0.8, 1.1)), -19 / 2 * 0.8 * 1.1 ** -1.5, 1e-5)
    _near(weighted_div(m6, fx, (-0.8, -1.1)), 19 / 2 * 0.8 * 1.1 ** -1.5, 1e-5, "第三象限：ψ = |y|^{−3/2}，同一公式")
    _near(ex6_div(0.8, 1.1, *EX6_FIX), -19 / 2 * 0.8 * 1.1 ** -1.5, 1e-12)
    lap("例 5.5、5.6、指標")

    # ---- 攝動：解析 vs 數值，sympy 驗代數
    V = card_values("ex7", "ex8", "ex10", "ex11")
    t = np.linspace(0, 5, 501)
    num = solve_ivp(lambda tt_, z: [-z[0] + 0.3 * z[0] ** 2], (0, 5), [2.0], t_eval=t, method="DOP853", rtol=1e-11, atol=1e-13).y[0]
    assert np.abs(num - ex7_exact(t)).max() < 1e-8
    for o, val in ((0, 0.450), (1, 0.184), (2, 0.085)):
        _near(V["ex7"]["errs"][o], val, 1e-3, f"例 5.7 O({o})")
    tsym = sp.symbols("t")
    e_ = sp.exp(-tsym)
    x0s, x1s, x2s = 2 * e_, 4 * (e_ - e_ ** 2), 8 * (e_ - 2 * e_ ** 2 + e_ ** 3)
    assert sp.simplify(sp.diff(x1s, tsym) + x1s - x0s ** 2) == 0 and sp.simplify(sp.diff(x2s, tsym) + x2s - 2 * x0s * x1s) == 0
    assert x1s.subs(tsym, 0) == 0 and x2s.subs(tsym, 0) == 0
    x1d = sp.Rational(3, 8) * tsym * sp.sin(tsym) + sp.cos(tsym) / 8 - sp.cos(tsym) ** 3 / 8
    assert sp.simplify(sp.diff(x1d, tsym, 2) + x1d - sp.cos(tsym) ** 3) == 0, "例 5.8 x1"
    assert x1d.subs(tsym, 0) == 0 and sp.diff(x1d, tsym).subs(tsym, 0) == 0
    _near(V["ex8"]["e0"], 0.371, 1e-3, "例 5.8 x0")
    _near(V["ex8"]["eP"], 0.0668, 1e-4, "例 5.8 xP")
    assert V["ex8"]["eLP"] < 1e-5, V["ex8"]["eLP"]
    _near(V["ex8"]["eLP"], 6.9e-6, 1e-6)
    assert V["ex8"]["eP_early"] < V["ex8"]["eP"] / 3, "長期項：誤差越來越大"
    _near(V["ex8"]["T_lp"], 6.306888, 2e-6)
    _near(V["ex8"]["T_num"], V["ex8"]["T_lp"], 2e-5, "LP 週期＝數值週期")
    w1, w2, ta = sp.Rational(-3, 8), sp.Rational(-21, 256), sp.symbols("tau")
    x0l, x1l = sp.cos(ta), sp.sin(ta) ** 2 * sp.cos(ta) / 8
    assert sp.simplify(sp.diff(x1l, ta, 2) + x1l - (x0l ** 3 - 2 * w1 * sp.diff(x0l, ta, 2))) == 0, "例 5.9 x1"
    rhs2 = 3 * x0l ** 2 * x1l - 2 * w1 * sp.diff(x1l, ta, 2) - (w1 ** 2 + 2 * w2) * sp.diff(x0l, ta, 2)
    assert sp.integrate(sp.expand(rhs2 * sp.cos(ta)), (ta, 0, 2 * sp.pi)) == 0, "例 5.9：ω₂ 消掉 cos τ 共振"
    aa, om = sp.symbols("a omega_1")
    x0a = aa * sp.cos(ta)
    rhs = (1 - x0a ** 2) * sp.diff(x0a, ta) - 2 * om * sp.diff(x0a, ta, 2)
    c_s = sp.simplify(sp.integrate(sp.expand(rhs * sp.sin(ta)), (ta, 0, 2 * sp.pi)) / sp.pi)
    c_c = sp.simplify(sp.integrate(sp.expand(rhs * sp.cos(ta)), (ta, 0, 2 * sp.pi)) / sp.pi)
    assert sp.simplify(c_s + aa * (1 - aa ** 2 / 4)) == 0 and sp.simplify(c_c - 2 * om * aa) == 0, "例 5.10 共振項"
    assert sp.simplify(sp.expand((1 - sp.cos(ta) ** 2) * (-sp.sin(ta))) - (-sp.Rational(3, 4) * sp.sin(ta) + sp.sin(3 * ta) / 4)) == 0
    assert ex10_resonance(2.0, 0.0) == (0.0, 0.0) and ex10_resonance(1.0, 0.0)[0] == -0.75
    # 例 5.11：(5.18) 的符號（書上錯誤 7）與 (5.19)
    t0_, t1_ = sp.symbols("tau_0 tau_1")
    Rf, Tf = sp.Function("R")(t1_), sp.Function("theta")(t1_)
    ph = t0_ + Tf
    x00 = Rf * sp.cos(ph)
    rhs518 = -2 * sp.diff(x00, t0_, t1_) - (x00 ** 2 - 1) * sp.diff(x00, t0_)
    correct = 2 * (sp.diff(Rf, t1_) * sp.sin(ph) + Rf * sp.diff(Tf, t1_) * sp.cos(ph)) + Rf * sp.sin(ph) * (Rf ** 2 * sp.cos(ph) ** 2 - 1)
    assert sp.simplify(sp.expand(rhs518 - correct)) == 0, "(5.18) 正確的符號是＋（書上整個右邊差一個負號）"
    Rs = 2 / sp.sqrt(1 + (4 / aa ** 2 - 1) * sp.exp(-t1_))
    assert sp.simplify(sp.diff(Rs, t1_) - (Rs / 2 - Rs ** 3 / 8)) == 0, "例 5.11 R 解 (5.19)"
    _near(float(R_slow(0.0, 1.3)), 1.3, 1e-12, "書上錯誤 2：R(0) = a")
    h = 1e-6
    for a in (0.1, 1.0, 3.0):
        _near((float(R_slow(0.5 + h, a)) - float(R_slow(0.5 - h, a))) / (2 * h), float(Rdot(R_slow(0.5, a))), 1e-7)
    assert abs(float(Rdot(2.0))) < 1e-12 and float(rdot_slope(Rdot, 2.0)) < 0, "R = 2 穩定"
    E = V["ex11"]
    _near(E["err"], 0.00335, 5e-5, "正確符號的誤差")
    _near(E["fig514_printed"], 0.70, 0.01, "書上錯誤 8：圖 5.14 的 ±0.7 是拿照印的符號（振幅衰減）去減 xMS")
    _near(E["amp100_num"], 1.369, 1e-3)
    _near(E["amp100_ms"], 1.379, 1e-3)
    _near(E["printed_amp100"], 0.669, 1e-3, "書上錯誤 1：照印的符號振幅衰減")
    _near(E["t_num"][1.0], 98.5, 0.2)
    _near(E["t_num"][1.9], 159.1, 0.2)
    _near(E["t_ms"][1.0], 97.8, 0.1)
    _near(E["t_ms"][1.9], 164.3, 0.1)
    _near(E["turns19"], 25.3, 0.1)
    Lp = vdp_printed(0.01).kind("O")
    assert Lp["stable"], "照印的符號：原點穩定"
    assert not vdp(0.01).kind("O")["stable"]
    lap("攝動")

    # ---- 習題 5.1
    X1 = card_values("exer1")["exer1"]
    _near(X1["T"], 6.4892, 2e-4)
    _near(X1["xmax"], 0.812, 1e-3)
    _near(X1["ymax"], 0.917, 1e-3)

    # ---- 書上的原文
    book = verify_book_text()
    if book is not None:
        assert all(book.values()), book
    print(f"ds_limit 全部驗證通過（{time.time() - t_start:.1f} 秒）")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    check()
