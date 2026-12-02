"""
implicit_extremum.py（由 apostol_ma 的 codes\\utils\\ma_implicit.py 同步）—— Apostol《Mathematical Analysis》第 13 章 Implicit Functions and Extremum Problems 的數學（場景記作 IM：from combkit import implicit_extremum as IM）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。純 Python：math、numpy；
check() 的第二法用 sympy（符號 Jacobian、Hessian、解方程、特徵值）或另一種數值算法；最後讀 sage_check\\ma_implicit_sage.json 和 SageMath 10.9 的結果比對。）

共用工具
    det2(A)、det3(A)：小行列式（展開式）；cramer(A, b)：Cramer 法則（回傳 D、各 A_k、解）
    jac(F, p, h=1e-6)：中央差分的 Jacobian；jdet(F, p)：Jacobian 行列式；newton(F, x0, y)：解 F(x) = y（二維，Newton 法）
    hess(f, p, h=1e-4)：二階偏導（數值）；classify(A, B, C)：Thm 13.11 的判別（"min"／"max"／"saddle"／"?"）；minors(M)：Δ₀, Δ₁, …, Δₙ
    poly_area(pts)：多邊形面積（鞋帶公式）
    範例函數：f_sq = (x² − y², 2xy)（z²）、f_exp = (eˣ cos y, eˣ sin y)（e^z）、f_fold = (x², y)（摺疊）、f_polar(r, θ) = (r cos θ, r sin θ)、g_polar（反函數）、
              F_circle = x² + y² − 5、F_quint = y⁵ + y − x、g_quint(x)（y⁵ + y = x 的解）、f_book = (y − x²)(y − 2x²)、f_cubic = x³ − 3x + y³ − 3y、
              e8a–e8d（習題 13.8）、q_ell = 5x² + 4xy + 2y²

一、Jacobian 行列式（§13.1，A1301）
    R1301：Cramer：2x + y = 5、x − y = 1：D = −3、A₁ = −6、A₂ = −3 ⇒ (x, y) = (2, 1)；
           z² 在 c = (1, 1)：J = 8 = |f'(c)|² = |2 + 2i|²（Thm 13.1）；c 附近邊長 2r 的方格，像的面積 ÷ 原面積 = 8 + 8r²/3 → 8（書外）；
           極座標 ∂(x, y)/∂(r, θ) = r（習題 13.4(a)）；e^z：J = e^{2x}；z̄：J = −1；1/z̄ 在 1 + i：J = −|z|⁻⁴ = −1/4（習題 13.1）
二、Jacobian 不為零（§13.2，Thm 13.2–13.5，A1302）
    R1302：Thm 13.2 用 z²、a = (1, 1)、r = 1/2：m = min_{∂B} ‖f(x) − f(a)‖ = √2 − 1/4 = 1.1642，T = B(f(a); m/2)；T 裡取 8 個點用 Newton 法找到 B 裡的原像；
           e^z：J = e^{2x} > 0，但 e⁰ = e^{2πi} = 1（局部一對一、整體不是）；f_fold：J = 2x，在 x = 0 為 0，圓盤的像是 {u ≥ 0} 的一塊（不是開集）；
           z² 在 0：J = 0、不是局部一對一（z 與 −z），但半徑 ρ 的圓盤映成半徑 ρ² 的圓盤（J ≠ 0 是充分條件，不是必要）
三、反函數定理（§13.3，A1303）
    R1303：f_polar、a = (2, π/3)、b = f(a) = (1, √3)：Df(a) = [[1/2, −√3], [√3/2, 1]]、J = 2；Dg(b) = [[1/2, √3/2], [−√3/4, 1/4]]、Df(a)Dg(b) = I、det Dg = 1/2；
           b + (0.1, 0)：g = (2.05183, 1.00475)，線性近似 a + Dg(b)(0.1, 0) = (2.05, 1.00389)；θ 加 2π 同一點（整體不是一對一）；
           x³：一對一、反函數連續，但 (x^{1/3})' 在 0 爆掉（x = 10⁻³、10⁻⁶ → 33.3、3333），因為 f'(0) = 0
四、隱函數定理（§13.4，A1304）
    R1304：圓 x² + y² = 5：(1, 2)：D₁F = 2、D₂F = 4 ⇒ g'(1) = −D₁F/D₂F = −1/2（g = √(5 − x²)）；(2, 1)：g' = −2；(√5, 0)：D₂F = 0（解不出 y）；
           y⁵ + y = x：D₂F = 5y⁴ + 1 > 0，g 處處有定義；(2, 1)：g'(2) = 1/6；g(2.1) = 1.01622（Newton），線性近似 1.01667；
           n = 2、k = 1：x² + y² + t² = 3、x + y + t = 1 在 (1, −1; 1)：det = 4、x'(1) = −1、y'(1) = 0；J_F = det[[2, −2, 2], [1, 1, 1], [0, 0, 1]] = 4
五、單變數與多變數的極值（§13.5–13.6，A1305）
    R1305：Thm 13.8：x³（n = 3、奇 ⇒ 沒有極值）、x⁴（n = 4、24 > 0 ⇒ 極小）、cos x + x²/2（n = 4、f⁽⁴⁾(0) = 1 ⇒ 極小；f(0.5) − f(0) = 0.0025826 ≈ 0.5⁴/24 = 0.0026042）、
           sin x − x（n = 3 ⇒ 沒有）；f_book：∇f(0) = 0；直線 y = mx 上 f = x²(m − x)(m − 2x)，0 < |x| < |m|/2 時 > 0（每條直線上都是極小）；
           拋物線 y = 1.5x² 上 f = −0.25x⁴ < 0 ⇒ 鞍點；f_cubic 在 (1, 1)：t = (0.1, 0.1)：f(a + t) − f(a) = 0.062、Q(t) = 0.06、‖t‖²E(t) = 0.002
六、二階導數判別法（§13.6，Thm 13.10–13.11，A1306）
    R1306：f_cubic 的四個駐點：(1, 1) 極小 −4、(−1, −1) 極大 4、(1, −1)、(−1, 1) 鞍點 0（A = 6x、B = 0、C = 6y、Δ = 36xy）；
           習題 13.8：(a) 原點 Δ = 0，f = (y + x²/2)² + 3x⁴/4 ⇒ 極小；(b) (−1/3, −1/3)：A = 2、B = 1、C = 2、Δ = 3 ⇒ 極小 −1/3；(c) (1, 1) Δ = 0、極小 0；(d) 原點 Δ = 0、都不是；
           Δ = 0 三兄弟 x⁴ + y⁴（極小）、−x⁴ − y⁴（極大）、x⁴ − y⁴（鞍點）；
           H = [[2, 1, 0], [1, 2, 1], [0, 1, 2]]：Δ₀..Δ₃ = 1, 2, 3, 4（正定）、−H：1, −2, 3, −4（負定）；特徵值 2 − √2、2、2 + √2
七、附加條件的極值（§13.7，Thm 13.12，A1307）
    R1307：橢圓 5x² + 4xy + 2y² = 1 上 ‖x‖² 的極值：特徵方程 t² − 7t + 6 = 0 ⇒ t = 1、6，半軸 1、1/√6 = 0.4082；端點 (1, −2)/√5、(2, 1)/√30；λ = −f = −1、−1/6；
           習題 13.9（b = 5）：(0, 5) 到 x² = 4y：候選 (0, 0)（d = 5、λ = −5/2）、(±2√3, 3)（d = 4、λ = −1）；b > 2 時最短 2√(b − 1)；
           書上的二次曲面例子用 H：t = 2 − √2、2、2 + √2 ⇒ 半軸 1.30656、0.70711、0.54120

card_values(code) 回傳該幕要用的數字；check() 用第二法逐項核對，再和 Sage 的 json 比對。
"""
import json
import math
from pathlib import Path

import numpy as np

SAGE_DIR = Path(__file__).resolve().parent / "data"
PI = math.pi
S2 = math.sqrt(2)
S3 = math.sqrt(3)


# =============================================================================
# 共用工具
# =============================================================================
def det2(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def det3(A):
    return (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))


def cramer(A, b):
    D = det2(A)
    Ak = [det2([[b[0], A[0][1]], [b[1], A[1][1]]]), det2([[A[0][0], b[0]], [A[1][0], b[1]]])]
    return D, Ak, tuple(a / D for a in Ak)


def jac(F, p, h=1e-6):
    n = len(p)
    cols = []
    for k in range(n):
        e = [0.0] * n
        e[k] = h
        a = F(*[pi + ei for pi, ei in zip(p, e)])
        b = F(*[pi - ei for pi, ei in zip(p, e)])
        cols.append([(ai - bi) / (2 * h) for ai, bi in zip(a, b)])
    return [[cols[k][i] for k in range(n)] for i in range(len(cols[0]))]


def jdet(F, p):
    J = jac(F, p)
    return det2(J) if len(J) == 2 else det3(J)


def newton(F, x0, y, steps=40):
    x = np.array(x0, float)
    for _ in range(steps):
        r = np.array(F(*x), float) - np.array(y, float)
        if np.linalg.norm(r) < 1e-14:
            break
        x = x - np.linalg.solve(np.array(jac(F, x), float), r)
    return tuple(x)


def hess(f, p, h=1e-4):
    x, y = p
    A = (f(x + h, y) - 2 * f(x, y) + f(x - h, y)) / h ** 2
    C = (f(x, y + h) - 2 * f(x, y) + f(x, y - h)) / h ** 2
    B = (f(x + h, y + h) - f(x + h, y - h) - f(x - h, y + h) + f(x - h, y - h)) / (4 * h * h)
    return A, B, C


def classify(A, B, C):
    D = A * C - B * B
    if D > 0:
        return "min" if A > 0 else "max"
    if D < 0:
        return "saddle"
    return "?"


def minors(M):
    out = [1]
    for k in range(1, len(M) + 1):
        sub = [row[:k] for row in M[:k]]
        out.append(sub[0][0] if k == 1 else det2(sub) if k == 2 else det3(sub))
    return out


def poly_area(pts):
    s = 0.0
    for (x0, y0), (x1, y1) in zip(pts, pts[1:] + pts[:1]):
        s += x0 * y1 - x1 * y0
    return abs(s) / 2


# 範例函數 -------------------------------------------------------------------
def f_sq(x, y):
    return (x * x - y * y, 2 * x * y)


def f_exp(x, y):
    return (math.exp(x) * math.cos(y), math.exp(x) * math.sin(y))


def f_fold(x, y):
    return (x * x, y)


def f_polar(r, t):
    return (r * math.cos(t), r * math.sin(t))


def g_polar(x, y):
    return (math.hypot(x, y), math.atan2(y, x))


def F_circle(x, y):
    return x * x + y * y - 5


def F_quint(x, y):
    return y ** 5 + y - x


def g_quint(x):
    y = 0.0 if abs(x) < 2 else math.copysign(abs(x) ** 0.2, x)
    for _ in range(60):
        y -= (y ** 5 + y - x) / (5 * y ** 4 + 1)
    return y


def f_book(x, y):
    return (y - x * x) * (y - 2 * x * x)


def f_cubic(x, y):
    return x ** 3 - 3 * x + y ** 3 - 3 * y


def e8a(x, y):
    return y * y + x * x * y + x ** 4


def e8b(x, y):
    return x * x + y * y + x + y + x * y


def e8c(x, y):
    return (x - 1) ** 4 + (x - y) ** 4


def e8d(x, y):
    return y * y - x ** 3


def q_ell(x, y):
    return 5 * x * x + 4 * x * y + 2 * y * y


# =============================================================================
# 一、Jacobian 行列式（A1301）
# =============================================================================
def _square_ratio(F, c, r, m=400):
    s = np.linspace(-r, r, m, endpoint=False)
    pts = ([(c[0] + a, c[1] - r) for a in s] + [(c[0] + r, c[1] + a) for a in s]
           + [(c[0] - a, c[1] + r) for a in s] + [(c[0] - r, c[1] - a) for a in s])
    return poly_area([F(*p) for p in pts]) / (2 * r) ** 2


def _r1301():
    A, b = [[2, 1], [1, -1]], (5, 1)
    D, Ak, sol = cramer(A, b)
    c = (1.0, 1.0)
    return dict(A=A, b=b, D=D, Ak=Ak, sol=sol, c=c, J_sq=jdet(f_sq, c), fprime=complex(2, 2), fprime_abs2=abs(complex(2, 2)) ** 2,
                Df=[[2, -2], [2, 2]], ratio={r: _square_ratio(f_sq, c, r) for r in (0.2, 0.1, 0.05)},
                ratio_formula={r: 8 + 8 * r * r / 3 for r in (0.2, 0.1, 0.05)},
                J_polar=jdet(f_polar, (2.0, PI / 3)), J_exp={x: jdet(f_exp, (x, 1.0)) for x in (-1.0, 0.0, 0.5)},
                J_conj=jdet(lambda x, y: (x, -y), (0.7, 0.3)),
                J_invconj=jdet(lambda x, y: (x / (x * x + y * y), y / (x * x + y * y)), (1.0, 1.0)))


R1301 = _r1301()
"""Cramer、Thm 13.1（J = |f'|²）、面積放大倍率 → J（書外）、極座標 J = r、e^z、z̄、1/z̄。"""


# =============================================================================
# 二、Jacobian 不為零（A1302）
# =============================================================================
def _r1302():
    a, r = (1.0, 1.0), 0.5
    fa = f_sq(*a)
    ths = np.linspace(0, 2 * PI, 4001)
    dist = [math.dist(f_sq(a[0] + r * math.cos(t), a[1] + r * math.sin(t)), fa) for t in ths]
    m = min(dist)
    pre = {}
    for k in range(8):
        ang = k * PI / 4
        y = (fa[0] + 0.95 * m / 2 * math.cos(ang), fa[1] + 0.95 * m / 2 * math.sin(ang))
        x = newton(f_sq, a, y)
        pre[k] = (y, x, math.dist(x, a))
    return dict(a=a, r=r, fa=fa, m=m, m_exact=S2 - 0.25, T_r=m / 2, pre=pre,
                exp_same=(f_exp(0.0, 0.0), f_exp(0.0, 2 * PI)), J_exp_min=math.exp(-2),
                J_fold={x: jdet(f_fold, (x, 0.3)) for x in (-0.5, 0.0, 0.5)},
                sq0_pair=(f_sq(0.3, 0.2), f_sq(-0.3, -0.2)), sq0_rho={rho: rho * rho for rho in (0.5, 0.25)})


R1302 = _r1302()
"""Thm 13.2 的 m 與 T、Newton 找原像；e^z 整體不是一對一；摺疊 (x², y) 的像不是開集；z² 在 0（J = 0 仍是開映射）。"""


# =============================================================================
# 三、反函數定理（A1303）
# =============================================================================
def _r1303():
    a = (2.0, PI / 3)
    b = f_polar(*a)
    Df = [[0.5, -S3], [S3 / 2, 1.0]]
    Dg = [[0.5, S3 / 2], [-S3 / 4, 0.25]]
    prod = [[sum(Df[i][k] * Dg[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    d = (0.1, 0.0)
    exact = g_polar(b[0] + d[0], b[1] + d[1])
    lin = (a[0] + Dg[0][0] * d[0] + Dg[0][1] * d[1], a[1] + Dg[1][0] * d[0] + Dg[1][1] * d[1])
    return dict(a=a, b=b, Df=Df, J=det2(Df), Dg=Dg, Dg_num=jac(g_polar, b), prod=prod, detDg=det2(Dg), d=d, exact=exact, lin=lin,
                wrap=(f_polar(2.0, PI / 3), f_polar(2.0, PI / 3 + 2 * PI)),
                cube={x: (1 / 3) * x ** (-2 / 3) for x in (1e-3, 1e-6)})


R1303 = _r1303()
"""極座標的反函數：Df(a)Dg(b) = I；線性近似；θ + 2π；x³ 的反函數在 0 不可微。"""


# =============================================================================
# 四、隱函數定理（A1304）
# =============================================================================
def _r1304():
    circ = {}
    for p in ((1.0, 2.0), (2.0, 1.0)):
        D1, D2 = 2 * p[0], 2 * p[1]
        circ[p] = dict(D1=D1, D2=D2, slope=-D1 / D2)
    g = lambda x: math.sqrt(5 - x * x)                                      # noqa: E731
    slope_num = (g(1 + 1e-6) - g(1 - 1e-6)) / 2e-6
    q = dict(p=(2.0, 1.0), D2=5 * 1 + 1, slope=1 / 6, g21=g_quint(2.1), lin21=1 + 0.1 / 6, g0=g_quint(0.0),
             vals={x: g_quint(x) for x in (-2.0, 0.0, 2.0, 10.0)})
    # 兩個方程、一個參數
    def solve_xy(t):
        F = lambda x, y: (x * x + y * y + t * t - 3, x + y + t - 1)        # noqa: E731
        return newton(F, (1.0, -1.0), (0.0, 0.0))
    h = 1e-5
    xp, xm = solve_xy(1 + h), solve_xy(1 - h)
    sysd = dict(p=(1.0, -1.0, 1.0), det=det2([[2, -2], [1, 1]]), dx=-1.0, dy=0.0,
                dx_num=(xp[0] - xm[0]) / (2 * h), dy_num=(xp[1] - xm[1]) / (2 * h),
                JF=[[2, -2, 2], [1, 1, 1], [0, 0, 1]], JF_det=det3([[2, -2, 2], [1, 1, 1], [0, 0, 1]]))
    return dict(circ=circ, slope_num=slope_num, edge=(math.sqrt(5), 0.0), edge_D2=0.0, quint=q, sys=sysd)


R1304 = _r1304()
"""圓的隱函數與斜率；y⁵ + y = x（解不出公式但導數知道）；n = 2、k = 1 的方程組與 J_F 的分塊。"""


# =============================================================================
# 五、單變數與多變數的極值（A1305）
# =============================================================================
def _r1305():
    th8 = {"x^3": (3, 6.0, "none"), "x^4": (4, 24.0, "min"), "cos x + x^2/2": (4, 1.0, "min"), "sin x - x": (3, -1.0, "none")}
    cosd = math.cos(0.5) + 0.125 - 1.0
    lines = {}
    for m in (1.0, 0.5, -1.0, 0.2):
        lines[m] = {x: f_book(x, m * x) for x in (m / 4, m / 8, -m / 4)}
    axes = {"y=0": {x: f_book(x, 0.0) for x in (0.1, -0.1)}, "x=0": {y: f_book(0.0, y) for y in (0.1, -0.1)}}
    par = {x: f_book(x, 1.5 * x * x) for x in (0.4, 0.2, 0.1)}
    a, t = (1.0, 1.0), (0.1, 0.1)
    diff = f_cubic(a[0] + t[0], a[1] + t[1]) - f_cubic(*a)
    Q = 0.5 * (6 * t[0] ** 2 + 6 * t[1] ** 2)
    return dict(th8=th8, cos_diff=cosd, cos_approx=0.5 ** 4 / 24, grad0=(0.0, 0.0), lines=lines, axes=axes, par=par,
                a=a, t=t, diff=diff, Q=Q, E_term=diff - Q)


R1305 = _r1305()
"""Thm 13.8 的四個例子；(y − x²)(y − 2x²) 沿每條直線極小、沿 y = 1.5x² 為負；Taylor (4) 的 Q 與誤差項。"""


# =============================================================================
# 六、二階導數判別法（A1306）
# =============================================================================
def _r1306():
    cub = {}
    for p in ((1, 1), (-1, -1), (1, -1), (-1, 1)):
        A, B, C = 6 * p[0], 0, 6 * p[1]
        cub[p] = dict(A=A, B=B, C=C, D=A * C - B * B, kind=classify(A, B, C), val=f_cubic(*p))
    e8 = {"a": dict(p=(0, 0), ABC=(0, 0, 2), D=0, kind="min", val=0.0),
          "b": dict(p=(-1 / 3, -1 / 3), ABC=(2, 1, 2), D=3, kind="min", val=-1 / 3),
          "c": dict(p=(1, 1), ABC=(0, 0, 0), D=0, kind="min", val=0.0),
          "d": dict(p=(0, 0), ABC=(0, 0, 2), D=0, kind="none", val=0.0)}
    H = [[2, 1, 0], [1, 2, 1], [0, 1, 2]]
    negH = [[-v for v in row] for row in H]
    return dict(cub=cub, e8=e8, trio={"x^4+y^4": "min", "-x^4-y^4": "max", "x^4-y^4": "saddle"},
                H=H, minors=minors(H), minors_neg=minors(negH), eig=sorted(np.linalg.eigvalsh(np.array(H, float)).tolist()),
                e8a_sq=lambda x, y: (y + x * x / 2) ** 2 + 0.75 * x ** 4)


R1306 = _r1306()
"""f_cubic 的四個駐點、習題 13.8 的分類、Δ = 0 三兄弟、Δ_k 判準。"""


# =============================================================================
# 七、附加條件的極值（A1307）
# =============================================================================
def _r1307():
    M = [[5, 2], [2, 2]]
    t = sorted(np.linalg.eigvalsh(np.array(M, float)).tolist())
    semi = [1 / math.sqrt(v) for v in t]
    p_long = (1 / math.sqrt(5), -2 / math.sqrt(5))
    p_short = (2 / math.sqrt(30), 1 / math.sqrt(30))
    lam = {"long": -(p_long[0] ** 2 + p_long[1] ** 2), "short": -(p_short[0] ** 2 + p_short[1] ** 2)}
    b = 5.0
    cand = {"origin": dict(p=(0.0, 0.0), d=5.0, lam=-2.5), "side": dict(p=(2 * S3, 3.0), d=4.0, lam=-1.0)}
    H = [[2, 1, 0], [1, 2, 1], [0, 1, 2]]
    t3 = sorted(np.linalg.eigvalsh(np.array(H, float)).tolist())
    return dict(M=M, t=t, semi=semi, p_long=p_long, p_short=p_short, lam=lam, b=b, cand=cand, dmin=lambda bb: 2 * math.sqrt(bb - 1),
                t3=t3, semi3=[1 / math.sqrt(v) for v in t3])


R1307 = _r1307()
"""橢圓的半軸（Lagrange ⇒ 特徵方程）、習題 13.9（b = 5）、三維二次曲面。"""


def card_values(code):
    return {"A1301": R1301, "A1302": R1302, "A1303": R1303, "A1304": R1304, "A1305": R1305, "A1306": R1306, "A1307": R1307}[code]


# =============================================================================
# 核對
# =============================================================================
def check():
    import sympy as sp

    x, y, t, r_, th = sp.symbols("x y t r theta", real=True)
    # A1301
    r = R1301
    sol = sp.solve([2 * x + y - 5, x - y - 1], [x, y])
    assert (sol[x], sol[y]) == (2, 1) and r["sol"] == (2.0, 1.0) and r["D"] == -3 and r["Ak"] == [-6, -3]
    Jsq = sp.Matrix([x ** 2 - y ** 2, 2 * x * y]).jacobian([x, y])
    assert sp.expand(Jsq.det()) == 4 * x ** 2 + 4 * y ** 2 and Jsq.det().subs({x: 1, y: 1}) == 8 and abs(r["J_sq"] - 8) < 1e-6
    assert abs(r["fprime_abs2"] - 8) < 1e-12 and Jsq.subs({x: 1, y: 1}).tolist() == r["Df"]
    for rr in r["ratio"]:
        assert abs(r["ratio"][rr] - r["ratio_formula"][rr]) < 1e-3                               # 鞋帶公式 vs ∬J/面積
        mean = sp.integrate(sp.integrate(4 * (x ** 2 + y ** 2), (x, 1 - rr, 1 + rr)), (y, 1 - rr, 1 + rr)) / (2 * rr) ** 2
        assert abs(float(mean) - r["ratio_formula"][rr]) < 1e-9
    assert sp.simplify(sp.Matrix([r_ * sp.cos(th), r_ * sp.sin(th)]).jacobian([r_, th]).det()) == r_ and abs(r["J_polar"] - 2) < 1e-6
    Je = sp.simplify(sp.Matrix([sp.exp(x) * sp.cos(y), sp.exp(x) * sp.sin(y)]).jacobian([x, y]).det())
    assert sp.simplify(Je - sp.exp(2 * x)) == 0 and all(abs(v - math.exp(2 * xx)) < 1e-6 for xx, v in r["J_exp"].items())
    assert abs(r["J_conj"] + 1) < 1e-9
    Jic = sp.simplify(sp.Matrix([x / (x ** 2 + y ** 2), y / (x ** 2 + y ** 2)]).jacobian([x, y]).det())
    assert sp.simplify(Jic + (x ** 2 + y ** 2) ** -2) == 0 and abs(r["J_invconj"] + 0.25) < 1e-6
    # A1302
    r = R1302
    assert abs(r["m"] - r["m_exact"]) < 1e-6 and r["fa"] == (0.0, 2.0)
    for yv, xv, dd in r["pre"].values():
        assert dd < r["r"] and math.dist(f_sq(*xv), yv) < 1e-10
    assert max(abs(u - v) for u, v in zip(*r["exp_same"])) < 1e-12
    assert r["J_fold"][0.0] == 0 and r["J_fold"][0.5] > 0 > r["J_fold"][-0.5]
    assert r["sq0_pair"][0] == r["sq0_pair"][1]
    # A1303
    r = R1303
    Dfs = sp.Matrix([r_ * sp.cos(th), r_ * sp.sin(th)]).jacobian([r_, th]).subs({r_: 2, th: sp.pi / 3})
    Dgs = sp.Matrix([sp.sqrt(x ** 2 + y ** 2), sp.atan2(y, x)]).jacobian([x, y]).subs({x: 1, y: sp.sqrt(3)})
    assert sp.simplify(Dfs * Dgs - sp.eye(2)) == sp.zeros(2) and sp.simplify(Dgs.det()) == sp.Rational(1, 2)
    assert np.allclose(np.array(Dgs.evalf().tolist(), float), r["Dg"]) and np.allclose(r["Dg_num"], r["Dg"], atol=1e-7)
    assert np.allclose(r["prod"], [[1, 0], [0, 1]], atol=1e-14) and abs(r["J"] - 2) < 1e-14 and abs(r["detDg"] - 0.5) < 1e-14
    assert abs(r["exact"][0] - math.sqrt(1.21 + 3)) < 1e-14 and abs(r["exact"][1] - math.atan2(S3, 1.1)) < 1e-14
    assert math.dist(r["exact"], r["lin"]) < 0.01 and math.dist(*r["wrap"]) < 1e-12
    # A1304
    r = R1304
    assert r["circ"][(1.0, 2.0)]["slope"] == -0.5 and abs(r["slope_num"] + 0.5) < 1e-8 and r["circ"][(2.0, 1.0)]["slope"] == -2
    q = r["quint"]
    assert abs(q["g21"] ** 5 + q["g21"] - 2.1) < 1e-13 and abs((g_quint(2 + 1e-6) - g_quint(2 - 1e-6)) / 2e-6 - 1 / 6) < 1e-8
    assert q["g21"] < q["lin21"] and q["g0"] == 0
    s = r["sys"]
    xs, ys = sp.symbols("xs ys")
    f1, f2 = x ** 2 + y ** 2 + t ** 2 - 3, x + y + t - 1                     # 對 t 隱式微分：D_x f·x' + D_y f·y' + D_t f = 0
    pt = {x: 1, y: -1, t: 1}
    dsol = sp.solve([sp.diff(f, x).subs(pt) * xs + sp.diff(f, y).subs(pt) * ys + sp.diff(f, t).subs(pt) for f in (f1, f2)], [xs, ys])
    assert (dsol[xs], dsol[ys]) == (-1, 0) and abs(s["dx_num"] + 1) < 1e-6 and abs(s["dy_num"]) < 1e-6
    assert sp.Matrix([f1, f2, t]).jacobian([x, y, t]).subs(pt).tolist() == s["JF"]
    assert s["det"] == 4 and s["JF_det"] == 4
    # A1305
    r = R1305
    for expr, key in ((x ** 3, "x^3"), (x ** 4, "x^4"), (sp.cos(x) + x ** 2 / 2, "cos x + x^2/2"), (sp.sin(x) - x, "sin x - x")):
        n = next(k for k in range(1, 8) if sp.diff(expr, x, k).subs(x, 0) != 0)
        assert (n, float(sp.diff(expr, x, n).subs(x, 0))) == r["th8"][key][:2]
    assert abs(r["cos_diff"] - r["cos_approx"]) < 3e-5
    fb = (y - x ** 2) * (y - 2 * x ** 2)
    assert [sp.diff(fb, s_).subs({x: 0, y: 0}) for s_ in (x, y)] == [0, 0]
    m_ = sp.symbols("m")
    assert sp.factor(fb.subs(y, m_ * x)) == x ** 2 * (m_ - 2 * x) * (m_ - x) or sp.expand(fb.subs(y, m_ * x) - x ** 2 * (m_ - x) * (m_ - 2 * x)) == 0
    assert all(v > 0 for d in r["lines"].values() for v in d.values()) and all(v > 0 for d in r["axes"].values() for v in d.values())
    assert sp.expand(fb.subs(y, sp.Rational(3, 2) * x ** 2)) == -x ** 4 / 4 and all(v < 0 for v in r["par"].values())
    assert abs(r["diff"] - 0.062) < 1e-12 and abs(r["Q"] - 0.06) < 1e-12
    # A1306
    r = R1306
    fc = x ** 3 - 3 * x + y ** 3 - 3 * y
    crit = sp.solve([sp.diff(fc, x), sp.diff(fc, y)], [x, y], dict=True)
    assert {(int(c[x]), int(c[y])) for c in crit} == set(r["cub"])
    for p, d in r["cub"].items():
        Hs = sp.hessian(fc, (x, y)).subs({x: p[0], y: p[1]})
        assert (Hs[0, 0], Hs[0, 1], Hs[1, 1]) == (d["A"], d["B"], d["C"]) and fc.subs({x: p[0], y: p[1]}) == d["val"]
    assert r["cub"][(1, 1)]["kind"] == "min" and r["cub"][(-1, -1)]["kind"] == "max" and r["cub"][(1, -1)]["kind"] == "saddle"
    for key, fn in (("a", y ** 2 + x ** 2 * y + x ** 4), ("b", x ** 2 + y ** 2 + x + y + x * y), ("c", (x - 1) ** 4 + (x - y) ** 4), ("d", y ** 2 - x ** 3)):
        d = r["e8"][key]
        p = tuple(sp.nsimplify(v) for v in d["p"])
        assert [sp.diff(fn, s_).subs({x: p[0], y: p[1]}) for s_ in (x, y)] == [0, 0]
        Hs = sp.hessian(fn, (x, y)).subs({x: p[0], y: p[1]})
        assert (Hs[0, 0], Hs[0, 1], Hs[1, 1]) == d["ABC"] and Hs.det() == d["D"] and abs(float(fn.subs({x: p[0], y: p[1]})) - d["val"]) < 1e-15
    assert sp.expand((y + x ** 2 / 2) ** 2 + sp.Rational(3, 4) * x ** 4 - (y ** 2 + x ** 2 * y + x ** 4)) == 0
    assert sp.solve([sp.diff(y ** 2 + x ** 2 * y + x ** 4, s_) for s_ in (x, y)], [x, y], dict=True) == [{x: 0, y: 0}]
    assert r["minors"] == [1, 2, 3, 4] and r["minors_neg"] == [1, -2, 3, -4]
    ev = sorted(sp.Matrix(r["H"]).eigenvals())
    assert np.allclose([float(e) for e in ev], r["eig"]) and abs(r["eig"][0] - (2 - S2)) < 1e-12
    A_, B_, C_ = 2, 1, 2
    assert sp.expand(sp.Rational(1, 2) * (A_ * x ** 2 + 2 * B_ * x * y + C_ * y ** 2) - sp.Rational(1, 2 * A_) * ((A_ * x + B_ * y) ** 2 + (A_ * C_ - B_ ** 2) * y ** 2)) == 0
    # A1307
    r = R1307
    tt = sp.symbols("tt")
    assert sp.expand(sp.Matrix([[5 - tt, 2], [2, 2 - tt]]).det()) == tt ** 2 - 7 * tt + 6 and np.allclose(r["t"], [1, 6])
    for key, p in (("long", r["p_long"]), ("short", r["p_short"])):
        assert abs(q_ell(*p) - 1) < 1e-12
        lam = r["lam"][key]
        gq = (10 * p[0] + 4 * p[1], 4 * p[0] + 4 * p[1])
        assert abs(2 * p[0] + lam * gq[0]) < 1e-12 and abs(2 * p[1] + lam * gq[1]) < 1e-12        # ∇f + λ∇q = 0
    assert abs(math.hypot(*r["p_long"]) - r["semi"][0]) < 1e-12 and abs(math.hypot(*r["p_short"]) - r["semi"][1]) < 1e-12
    lam_ = sp.symbols("lam")
    sols = sp.solve([2 * x + lam_ * 2 * x, 2 * (y - 5) - 4 * lam_, x ** 2 - 4 * y], [x, y, lam_], dict=True)
    got = {(float(s_[x]), float(s_[y]), float(s_[lam_])) for s_ in sols}
    assert got == {(0.0, 0.0, -2.5), (2 * S3, 3.0, -1.0), (-2 * S3, 3.0, -1.0)}
    assert abs(math.hypot(2 * S3, 3 - 5) - 4) < 1e-12 and abs(r["dmin"](5) - 4) < 1e-12
    ts3 = sorted(float(e) for e in sp.Matrix(r["H"] if "H" in r else R1306["H"]).eigenvals())
    assert np.allclose(ts3, r["t3"]) and abs(r["semi3"][0] - 1 / math.sqrt(2 - S2)) < 1e-12
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "implicit_extremum_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    tol = lambda a, b, e=1e-12: abs(a - b) < e      # noqa: E731
    assert S["a1301"]["sol"] == ["2", "1"] and S["a1301"]["J_sq"] == "4*x^2 + 4*y^2" and S["a1301"]["J_polar"] == "r"
    assert S["a1301"]["J_exp"] == "e^(2*x)" and S["a1301"]["J_invconj"] == "-1/(x^4 + 2*x^2*y^2 + y^4)"
    assert S["a1302"]["m2"] == "-1/2*sqrt(2) + 33/16" and tol(R1302["m_exact"] ** 2, 33 / 16 - S2 / 2) and tol(R1302["m"], R1302["m_exact"], 1e-6)
    assert S["a1303"]["prod"] == [["1", "0"], ["0", "1"]] and S["a1303"]["detDg"] == "1/2"
    assert S["a1304"]["slope"] == "-1/2" and tol(S["a1304"]["g21"], R1304["quint"]["g21"]) and S["a1304"]["dxdy"] == ["-1", "0"]
    assert S["a1305"]["fb_line"] == "(m - x)*(m - 2*x)*x^2"
    assert sorted(S["a1306"]["crit"]) == sorted([list(p) for p in R1306["cub"]]) and S["a1306"]["minors"] == R1306["minors"]
    for p, d in R1306["cub"].items():
        assert S["a1306"]["hess"][f"{p[0]},{p[1]}"] == [d["A"], d["B"], d["B"], d["C"]]
    assert S["a1306"]["e8b"] == ["-1/3", "-1/3", "3"] and np.allclose(S["a1306"]["eig"], R1306["eig"], atol=1e-12)
    assert S["a1307"]["t"] == [1, 6] and S["a1307"]["charpoly"] == "t^2 - 7*t + 6" and np.allclose(S["a1307"]["t"], R1307["t"])
    assert np.allclose(S["a1307"]["parab"], sorted([[-2 * S3, 3.0, -1.0], [0.0, 0.0, -2.5], [2 * S3, 3.0, -1.0]]), atol=1e-12)
    assert np.allclose(S["a1307"]["semi3"], R1307["semi3"], atol=1e-12)
    return True


if __name__ == "__main__":
    import sys

    if __package__ in (None, ""):
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_implicit：Jacobian 行列式、Jacobian 不為零的函數、反函數定理、隱函數定理、單變數與多變數的極值、二階導數判別法、"
          "附加條件的極值全部驗證通過" + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_implicit_sage.json）"))
