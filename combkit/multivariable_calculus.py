"""
multivariable_calculus.py（由 apostol_ma 的 codes\\utils\\ma_multivar.py 同步）—— Apostol《Mathematical Analysis》第 12 章 Multivariable Differential Calculus 的數學（場景記作 MV：from combkit import multivariable_calculus as MV）

（相對路徑以 manim\\projects\\apostol_ma\\codes\\ 為基準。純 Python：math、numpy、scipy；
check() 的第二法用 sympy（符號微分、極限）或有限差分；最後讀 sage_check\\ma_multivar_sage.json 和 SageMath 10.9 的結果比對。）

共用工具
    grad(f, p, h=1e-6)、jac(F, p, h=1e-6)：中央差分的梯度、Jacobian（數值）；dirq(f, c, u, h)：方向導數的差商 (f(c + hu) − f(c))/h
    matmul(A, B)、matvec(A, v)：小矩陣（list of lists）的乘法
    範例函數：f_axes（軸上 x + y、其他地方 1）、f_parab = xy²/(x² + y⁴)（x = 0 時 0）、f_wiggle = x² sin(1/x) + y² sin(1/y)、
              f_mixed = xy(x² − y²)/(x² + y²)、f_norm2 = x² + y²、f_xe = x e^y、f_sq = (x² − y², 2xy)（即 z²）

一、方向導數（§12.1–12.2，A1201）
    R1201：f = ‖x‖²、c = (1, 2)、u = (3, 1)：f'(c; u) = 2c·u = 10；差商 10 + 10h（h = 1, 0.1, 0.01）；u 加倍 → 20（書上不要求 ‖u‖ = 1）；
           F(t) = f(c + tu)：F'(1/2) = f'(c + u/2; u) = 20；線性 T(x, y) = (2x + y, x − y)：T'(c; u) = T(u) = (7, 2)
二、方向導數不夠好（§12.3，A1202）
    R1202：f_axes：D₁f(0) = D₂f(0) = 1，但 u = (1, 1) 的差商 1/h（h = 0.1, 0.01, 0.001 → 10, 100, 1000）；
           f_parab：f'(0; u) = a₂²/a₁（u = (1,1), (1,2), (2,1), (−1,1), (0,1) → 1, 4, 1/2, −1, 0）；拋物線 x = y² 上 f = 1/2；直線 y = x 上 f(t, t) = t/(1 + t²) → 0
三、全導數與梯度（§12.4–12.5，A1203）
    R1203：f = x e^y、c = (1, 0)：∇f(c) = (1, 1)；f'(c; (3, 1)) = ∇f·u = 4；誤差 E(v) = (f(c + v) − f(c) − ∇f·v)/‖v‖（v = r(0.6, 0.8)，r = 0.1, 0.01, 0.001）→ 0；
           單位向量 u = (cos φ, sin φ) 的方向導數 cos φ + sin φ，最大 √2 在 φ = 45°（梯度方向）；過 c 的等高線 y = −ln x 的切向 (1, −1) ⊥ ∇f
四、線性函數的矩陣、Jacobian、Cauchy–Riemann（§12.6–12.8，A1204）
    R1204：m(T) = [[2, 1], [1, −1]]、m(S) = [[1, 1], [0, 2]]（S(x, y) = (x + y, 2y)）、m(S∘T) = m(S)m(T) = [[3, 0], [2, −2]]；
           f_sq 在 c = (1, 1)：Df(c) = [[2, −2], [2, 2]]（= 2√2 × 旋轉 45°）；v = (0.1, 0.05)：f(c + v) − f(c) = (0.1075, 0.31)、Df(c)v = (0.1, 0.3)、差 = f_sq(v)；
           Cauchy–Riemann：D₁u = D₂v = 2、D₁v = −D₂u = 2 ⇒ f'(1 + i) = 2 + 2i = 2z；z̄（u = x、v = −y）：D₁u = 1 ≠ D₂v = −1；
           (12) 的 M = Σ‖∇f_k(c)‖ = 4√2，實際放大倍率 ‖Df(c)‖ = 2√2
五、連鎖律（§12.9–12.10，A1205）
    R1205：f(x, y) = x²y、g(r, θ) = (r cos θ, r sin θ)、a = (2, π/3)、b = g(a) = (1, √3)：Df(b) = [2√3, 1]、Dg(a) = [[1/2, −√3], [√3/2, 1]]、
           Dh(a) = Df(b)Dg(a) = [3√3/2, −5]（直接微分 h = r³cos²θ sin θ 核對）；p = 1：h(t) = f(cos t, sin t)，h'(π/3) = ∇f·g' = −5/8
六、積分號下微分與均值定理（Thm 12.8、§12.11，A1206）
    R1206：F(y) = ∫_y^{y²} sin(xy)/x dx = Si(y³) − Si(y²)：F'(y) = (3 sin y³ − 2 sin y²)/y；y = 1：內部 0 + 上限 2 sin 1 − 下限 sin 1 = sin 1；y = 1.3 的三項；
           均值定理對向量值函數不成立：f(t) = (cos t, sin t) 在 [0, 2π]：f(2π) − f(0) = 0，但 ‖f'(z)(2π)‖ = 2π（習題 12.19）；
           內積版 (23) 在 [0, π/2]：a = (1, 0) → θ = arcsin(2/π) = 0.6901、a = (0, 1) → θ = arccos(2/π) = 0.8807（z 依賴 a）；
           Thm 12.10 需要連通：{x ≠ 0} 上的 sign x 導數處處 0 卻不是常數
七、可微的充分條件、混合偏導（§12.12–12.13，A1207）
    R1207：Thm 12.11 的伸縮和（f = x e^y、c = (1, 0)、v = (0.3, 0.2)）：兩段 0.3 + 1.3(e^{0.2} − 1) = 0.5878，對照 ∇f·v = 0.5；
           f_wiggle：|f(v)| ≤ ‖v‖² ⇒ 在 0 可微，但 D₁f(x, 0) = 2x sin(1/x) − cos(1/x) 在 x = 1/(kπ) 交替 ±1（偏導不連續；習題 12.5 型）；
           f_mixed：D₁f(0, y) = −y、D₂f(x, 0) = x ⇒ D₂,₁f(0, 0) = −1、D₁,₂f(0, 0) = 1；Δ(h, k)/(hk) = (h² − k²)/(h² + k²)（k = h/10 → 0.9802，h = k/10 → −0.9802，h = k → 0）；
           f = x e^y 在 c = (1, 0)：Δ(h)/h² = (e^h − 1)/h → 1 = D₁,₂f = D₂,₁f；k 階偏導個數 2^k、相異的 k + 1（兩變數）；n^k 與 C(n + k − 1, k)
八、多變數 Taylor 公式（§12.14，A1208）
    R1208：f = e^x cos y、a = (0, 0)、b = (1/2, 1/2)：f(b) = 1.44689；T₁ = T₂ = 1.5、T₃ = 1.45833、T₄ = 1.44792（= Re e^z 的部分和）；
           m = 2 的餘項：f(b) − f(a) − f'(a; t) = −0.05311 = (1/2)f''(z; t) = −(1/4)e^{θ/2} sin(θ/2) ⇒ θ = 0.3573；f''(x; t) = Σ D_{i,j}f t_i t_j

主線：「可微嗎」記分板 MV_ROWS／MV_COLS／MV_BOARD／MV_STAGES（5 個函數 × 偏導都存在、方向導數都存在、連續、可微、偏導連續、D₁,₂f = D₂,₁f）
card_values(code) 回傳該幕要用的數字；check() 用第二法逐項核對，再和 Sage 的 json 比對。
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import sici

SAGE_DIR = Path(__file__).resolve().parent / "data"
PI = math.pi
S3 = math.sqrt(3)


# =============================================================================
# 共用工具
# =============================================================================
def grad(f, p, h=1e-6):
    p = np.asarray(p, float)
    return np.array([(f(*(p + h * e)) - f(*(p - h * e))) / (2 * h) for e in np.eye(len(p))])


def jac(F, p, h=1e-6):
    p = np.asarray(p, float)
    cols = [(np.asarray(F(*(p + h * e)), float) - np.asarray(F(*(p - h * e)), float)) / (2 * h) for e in np.eye(len(p))]
    return np.array(cols).T


def dirq(f, c, u, h):
    c, u = np.asarray(c, float), np.asarray(u, float)
    return (np.asarray(f(*(c + h * u)), float) - np.asarray(f(*c), float)) / h


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def matvec(A, v):
    return [sum(A[i][k] * v[k] for k in range(len(v))) for i in range(len(A))]


def f_axes(x, y):
    return x + y if (x == 0 or y == 0) else 1.0


def f_parab(x, y):
    return 0.0 if x == 0 else x * y * y / (x * x + y ** 4)


def _g(t):
    return 0.0 if t == 0 else t * t * math.sin(1 / t)


def f_wiggle(x, y):
    return _g(x) + _g(y)


def f_mixed(x, y):
    return 0.0 if x == 0 and y == 0 else x * y * (x * x - y * y) / (x * x + y * y)


def f_norm2(x, y):
    return x * x + y * y


def f_xe(x, y):
    return x * math.exp(y)


def f_sq(x, y):
    return (x * x - y * y, 2 * x * y)


def si(x):
    return float(sici(x)[0])


# =============================================================================
# 一、方向導數（A1201）
# =============================================================================
def _r1201():
    c, u = (1.0, 2.0), (3.0, 1.0)
    f = lambda x, y: x * x + y * y                                                        # noqa: E731
    T = lambda x, y: (2 * x + y, x - y)                                                   # noqa: E731
    return dict(c=c, u=u, dd=2 * (c[0] * u[0] + c[1] * u[1]), quot={h: float(dirq(f, c, u, h)) for h in (1, 0.1, 0.01)},
                dd2=2 * (c[0] * 6 + c[1] * 2), F_half=2 * ((c[0] + 1.5) * 3 + (c[1] + 0.5) * 1),
                T=((2, 1), (1, -1)), T_u=tuple(T(*u)), unorm2=u[0] ** 2 + u[1] ** 2)


R1201 = _r1201()
"""dd = 10；quot = {1: 20, 0.1: 11, 0.01: 10.1}（= 10 + 10h）；dd2 = 20（u 加倍）；F_half = F'(1/2) = 20；T_u = (7, 2)。"""


# =============================================================================
# 二、方向導數不夠好（A1202）
# =============================================================================
def _r1202():
    us = [(1, 1), (1, 2), (2, 1), (-1, 1), (0, 1)]
    return dict(axes_D=(float(dirq(f_axes, (0, 0), (1, 0), 1e-7)), float(dirq(f_axes, (0, 0), (0, 1), 1e-7))),
                axes_q={h: float(dirq(f_axes, (0, 0), (1, 1), h)) for h in (0.1, 0.01, 0.001)},
                parab_dd={u: (0.0 if u[0] == 0 else u[1] ** 2 / u[0]) for u in us},
                parab_q={u: float(dirq(f_parab, (0, 0), u, 1e-5)) for u in us},
                parab_on={n: f_parab(1 / n ** 2, 1 / n) for n in (1, 2, 10, 100)},
                diag={tt: f_parab(tt, tt) for tt in (1, 0.5, 0.1, 0.01)})


R1202 = _r1202()
"""axes_D = (1, 1)；axes_q = {0.1: 10, 0.01: 100, 0.001: 1000}；parab_dd = {(1,1): 1, (1,2): 4, (2,1): 0.5, (−1,1): −1, (0,1): 0}；
parab_on 全是 0.5；diag：f(t, t) = t/(1 + t²) = 0.5, 0.4, 0.099, 0.0100。"""


# =============================================================================
# 三、全導數與梯度（A1203）
# =============================================================================
def _r1203():
    c = (1.0, 0.0)
    g = (1.0, 1.0)                                                                        # ∇(x e^y) = (e^y, x e^y)
    E = {}
    for r in (0.1, 0.01, 0.001):
        v = (0.6 * r, 0.8 * r)
        E[r] = (f_xe(c[0] + v[0], c[1] + v[1]) - f_xe(*c) - (g[0] * v[0] + g[1] * v[1])) / r
    dd_phi = {deg: math.cos(math.radians(deg)) + math.sin(math.radians(deg)) for deg in (0, 45, 90, 135, 180, 225)}
    return dict(c=c, grad=g, dd_u=g[0] * 3 + g[1] * 1, E=E, dd_phi=dd_phi, max_dd=math.sqrt(2), tangent=(1.0, -1.0))


R1203 = _r1203()
"""grad = (1, 1)；dd_u = f'(c; (3, 1)) = 4；E = {0.1: 0.0828, 0.01: 0.00803, 0.001: 0.000800}（約 0.8r）；dd_phi：0°→1、45°→√2、90°→1、135°→0、180°→−1、225°→−√2。"""


# =============================================================================
# 四、線性函數的矩陣、Jacobian、Cauchy–Riemann（A1204）
# =============================================================================
def _r1204():
    T = [[2, 1], [1, -1]]
    S = [[1, 1], [0, 2]]
    c, v = (1.0, 1.0), (0.1, 0.05)
    J = [[2 * c[0], -2 * c[1]], [2 * c[1], 2 * c[0]]]
    fc, fv = f_sq(*c), f_sq(c[0] + v[0], c[1] + v[1])
    return dict(T=T, S=S, ST=matmul(S, T), c=c, v=v, J=J, delta=(fv[0] - fc[0], fv[1] - fc[1]), Jv=tuple(matvec(J, v)),
                err=f_sq(*v), cr=dict(D1u=2.0, D2u=-2.0, D1v=2.0, D2v=2.0), fprime=complex(2, 2),
                conj=dict(D1u=1.0, D2u=0.0, D1v=0.0, D2v=-1.0), M=4 * math.sqrt(2), opnorm=2 * math.sqrt(2))


R1204 = _r1204()
"""ST = [[3, 0], [2, −2]]；J = [[2, −2], [2, 2]]；delta = (0.1075, 0.31)、Jv = (0.1, 0.3)、err = (0.0075, 0.01)；fprime = 2 + 2i；M = 4√2 = 5.657、opnorm = 2√2 = 2.828。"""


# =============================================================================
# 五、連鎖律（A1205）
# =============================================================================
def _r1205():
    r, th = 2.0, PI / 3
    b = (r * math.cos(th), r * math.sin(th))
    Df = [[2 * b[0] * b[1], b[0] ** 2]]
    Dg = [[math.cos(th), -r * math.sin(th)], [math.sin(th), r * math.cos(th)]]
    Dh = matmul(Df, Dg)[0]
    t = PI / 3
    p = (math.cos(t), math.sin(t))
    gf = (2 * p[0] * p[1], p[0] ** 2)
    gp = (-math.sin(t), math.cos(t))
    return dict(a=(r, th), b=b, Df=Df, Dg=Dg, Dh=Dh, Dh_exact=(3 * S3 / 2, -5.0), h1=gf[0] * gp[0] + gf[1] * gp[1], h1_exact=-5 / 8,
                gradf_curve=gf, gprime=gp)


R1205 = _r1205()
"""b = (1, √3)；Df = [2√3, 1]；Dg = [[1/2, −√3], [√3/2, 1]]；Dh = (3√3/2, −5) = (2.598, −5)；h1 = −5/8。"""


# =============================================================================
# 六、積分號下微分、均值定理（A1206）
# =============================================================================
def _leib(y):
    inner = (math.sin(y ** 3) - math.sin(y ** 2)) / y                                     # ∫_y^{y²} cos(xy) dx
    top = math.sin(y ** 3) / y ** 2 * 2 * y                                               # f(q(y), y) q'(y)
    bot = math.sin(y ** 2) / y * 1                                                        # f(p(y), y) p'(y)
    return dict(inner=inner, top=top, bot=bot, total=inner + top - bot)


def _r1206():
    F = lambda y: si(y ** 3) - si(y ** 2)                                                 # noqa: E731
    leib = {y: _leib(y) for y in (1.0, 1.3)}
    fd = {y: (F(y + 1e-6) - F(y - 1e-6)) / 2e-6 for y in (1.0, 1.3)}
    return dict(leib=leib, fd=fd, F={y: F(y) for y in (1.0, 1.3)}, circle_len=2 * PI,
                theta_a1=math.asin(2 / PI), theta_a2=math.acos(2 / PI))


R1206 = _r1206()
"""leib[1] = 內部 0、上限 2 sin 1 = 1.683、下限 sin 1 = 0.841、合計 sin 1 = 0.8415；leib[1.3]：合計 0.3423；
circle_len = 2π；theta_a1 = 0.6901、theta_a2 = 0.8807。"""


# =============================================================================
# 七、可微的充分條件、混合偏導（A1207）
# =============================================================================
def _r1207():
    c, v = (1.0, 0.0), (0.3, 0.2)
    leg1 = f_xe(c[0] + v[0], c[1]) - f_xe(*c)
    leg2 = f_xe(c[0] + v[0], c[1] + v[1]) - f_xe(c[0] + v[0], c[1])
    d1w = lambda xx: 2 * xx * math.sin(1 / xx) - math.cos(1 / xx)                          # noqa: E731
    wig = {k: d1w(1 / (k * PI)) for k in (1, 2, 3, 10, 11)}
    wE = {r: abs(f_wiggle(0.6 * r, 0.8 * r)) / r for r in (0.1, 0.01, 0.001)}
    rect = {name: (hh * hh - kk * kk) / (hh * hh + kk * kk) for name, (hh, kk) in
            dict(k_small=(0.1, 0.01), h_small=(0.01, 0.1), equal=(0.1, 0.1)).items()}
    rect_direct = {name: (f_mixed(hh, kk) - f_mixed(hh, 0) - f_mixed(0, kk) + f_mixed(0, 0)) / (hh * kk) for name, (hh, kk) in
                   dict(k_small=(0.1, 0.01), h_small=(0.01, 0.1), equal=(0.1, 0.1)).items()}
    sq = {hh: (f_xe(1 + hh, hh) - f_xe(1 + hh, 0) - f_xe(1, hh) + f_xe(1, 0)) / hh ** 2 for hh in (0.1, 0.01, 0.001)}
    counts = {k: (2 ** k, k + 1) for k in range(1, 6)}
    return dict(c=c, v=v, leg1=leg1, leg2=leg2, tele=leg1 + leg2, lin=v[0] + v[1], wig=wig, wE=wE,
                D1_0y={yy: float(dirq(f_mixed, (0, yy), (1, 0), 1e-7)) for yy in (0.5, 1.0)},
                D2_x0={xx: float(dirq(f_mixed, (xx, 0), (0, 1), 1e-7)) for xx in (0.5, 1.0)},
                D21=-1, D12=1, rect=rect, rect_direct=rect_direct, sq=sq, counts=counts, n3k2=(9, math.comb(4, 2)))


R1207 = _r1207()
"""tele = 0.5878、lin = 0.5；wig：k 奇 → +1、k 偶 → −1（再加 2x sin(1/x) = 0）；wE ≤ r；D1_0y = −y、D2_x0 = x；
rect = {k_small: 0.9802, h_small: −0.9802, equal: 0}；sq = (e^h − 1)/h → 1；counts：k = 1..5 → (2, 2), (4, 3), (8, 4), (16, 5), (32, 6)；n3k2 = (9, 6)。"""


# =============================================================================
# 八、多變數 Taylor 公式（A1208）
# =============================================================================
def _taylor_exp_cos(x, y, m):
    z = complex(x, y)
    return sum((z ** k / math.factorial(k)).real for k in range(m + 1))


def _r1208():
    x, y = 0.5, 0.5
    fb = math.exp(x) * math.cos(y)
    T = {m: _taylor_exp_cos(x, y, m) for m in (1, 2, 3, 4, 6)}
    rem2 = fb - 1 - 0.5
    theta = brentq(lambda th: -0.25 * math.exp(th / 2) * math.sin(th / 2) - rem2, 1e-9, 1 - 1e-9)
    return dict(a=(0.0, 0.0), b=(x, y), fb=fb, T=T, err={m: abs(fb - v) for m, v in T.items()}, rem2=rem2, theta=theta,
                z=(theta * x, theta * y))


R1208 = _r1208()
"""fb = 1.44689；T = {1: 1.5, 2: 1.5, 3: 1.45833, 4: 1.44792, 6: 1.446875}；rem2 = −0.05311；theta = 0.3573。"""


# =============================================================================
# 主線：「可微嗎」記分板
# =============================================================================
MV_ROWS = [("axes", r"x+y\text{ on axes, }1\text{ else}"), ("parab", r"\frac{xy^2}{x^2+y^4}"), ("wiggle", r"x^2\sin\frac1x+y^2\sin\frac1y"),
           ("mixed", r"\frac{xy(x^2-y^2)}{x^2+y^2}"), ("norm2", r"x^2+y^2")]
MV_COLS = [("partial", (("偏導",), ("都存在",))), ("dir", (("方向導數",), ("都存在",))), ("cont", (("連續",),)), ("diff", (("可微",),)),
           ("c1", (("偏導",), ("連續",))), ("sym", (("$D_{1,2}f=D_{2,1}f$",),))]
Y, N_, NA = "yes", "no", "na"
MV_BOARD = {
    ("axes", "partial"): (Y, r"D_1f(\mathbf0)=D_2f(\mathbf0)=1"), ("axes", "dir"): (N_, r"\frac{f(h\mathbf u)}{h}=\frac1h"),
    ("axes", "cont"): (N_, r"f=1\text{ off the axes}"), ("axes", "diff"): (N_, r"\text{not continuous}"),
    ("axes", "c1"): (N_, r"D_1f(0,y)\text{ does not exist}"), ("axes", "sym"): (NA, r"D_{2,1}f(\mathbf0)\text{ undefined}"),
    ("parab", "partial"): (Y, r"D_1f(\mathbf0)=D_2f(\mathbf0)=0"), ("parab", "dir"): (Y, r"f'(\mathbf0;\mathbf u)=a_2^2/a_1"),
    ("parab", "cont"): (N_, r"f=\frac12\text{ on }x=y^2"), ("parab", "diff"): (N_, r"\text{not continuous (Thm 12.4)}"),
    ("parab", "c1"): (N_, r"\text{not differentiable}"), ("parab", "sym"): (NA, r"D_{2,1}f(\mathbf0)\text{ undefined}"),
    ("wiggle", "partial"): (Y, r"D_1f(\mathbf0)=D_2f(\mathbf0)=0"), ("wiggle", "dir"): (Y, r"\text{differentiable}"),
    ("wiggle", "cont"): (Y, r"\lvert f\rvert\le\Vert\mathbf v\Vert^2"), ("wiggle", "diff"): (Y, r"\lvert f(\mathbf v)\rvert\le\Vert\mathbf v\Vert^2"),
    ("wiggle", "c1"): (N_, r"D_1f(x,0)=2x\sin\frac1x-\cos\frac1x"), ("wiggle", "sym"): (Y, r"D_{1,2}f=D_{2,1}f=0"),
    ("mixed", "partial"): (Y, r"D_1f(\mathbf0)=D_2f(\mathbf0)=0"), ("mixed", "dir"): (Y, r"\text{differentiable}"),
    ("mixed", "cont"): (Y, r"\lvert f\rvert\le\lvert xy\rvert"), ("mixed", "diff"): (Y, r"\text{Thm 12.11}"),
    ("mixed", "c1"): (Y, r"\lvert D_1f\rvert\le2\lvert y\rvert"), ("mixed", "sym"): (N_, r"D_{2,1}f(\mathbf0)=-1,\ D_{1,2}f(\mathbf0)=1"),
    ("norm2", "partial"): (Y, r"\nabla f=2\mathbf x"), ("norm2", "dir"): (Y, r"f'(\mathbf c;\mathbf u)=2\mathbf c\cdot\mathbf u"),
    ("norm2", "cont"): (Y, r"\text{polynomial}"), ("norm2", "diff"): (Y, r"\text{polynomial}"),
    ("norm2", "c1"): (Y, r"\text{polynomial}"), ("norm2", "sym"): (Y, r"D_{1,2}f=D_{2,1}f=0"),
}
MV_STAGES = {"A1202": [(r, c) for r in ("axes", "parab") for c in ("partial", "dir", "cont")],
             "A1203": [("axes", "diff"), ("parab", "diff")] + [("norm2", c) for c in ("partial", "dir", "cont", "diff")],
             "A1207": [("wiggle", c) for c in ("partial", "dir", "cont", "diff", "c1")] + [("mixed", c) for c in ("partial", "dir", "cont", "diff", "c1")]
                      + [(r, "c1") for r in ("axes", "parab", "norm2")] + [(r, "sym") for r, _ in MV_ROWS]}
"""A1207 收尾：可微 ⇒ 連續 ⇒（不能倒推）；偏導連續 ⇒ 可微（Thm 12.11），但 x² sin(1/x) + … 可微而偏導不連續；
偏導連續也不保證 D₁,₂f = D₂,₁f（f_mixed），要二階偏導連續（Thm 12.13）。"""


def card_values(code):
    return {"A1201": R1201, "A1202": R1202, "A1203": R1203, "A1204": R1204, "A1205": R1205, "A1206": R1206, "A1207": R1207,
            "A1208": R1208}[code]


# =============================================================================
# 核對
# =============================================================================
def check():
    import sympy as sp

    x, y, t, h, a1, a2, r_, th = sp.symbols("x y t h a1 a2 r theta", real=True)
    # A1201
    r = R1201
    F = sum((ci + t * ui) ** 2 for ci, ui in zip(r["c"], r["u"]))
    assert sp.diff(F, t).subs(t, 0) == r["dd"] == 10 and sp.diff(F, t).subs(t, sp.Rational(1, 2)) == r["F_half"] == 20
    assert all(abs(v - (10 + 10 * hh)) < 1e-9 for hh, v in r["quot"].items()) and r["dd2"] == 20 and r["T_u"] == (7, 2)
    # A1202
    r = R1202
    assert r["axes_D"] == (1.0, 1.0) and all(abs(v - 1 / hh) < 1e-6 for hh, v in r["axes_q"].items())
    fp = x * y ** 2 / (x ** 2 + y ** 4)
    assert sp.simplify(sp.limit(fp.subs({x: h * a1, y: h * a2}) / h, h, 0) - a2 ** 2 / a1) == 0
    assert all(abs(r["parab_q"][u] - r["parab_dd"][u]) < 1e-5 for u in r["parab_dd"])
    assert sp.simplify(fp.subs(x, y ** 2)) == sp.Rational(1, 2) and all(abs(v - 0.5) < 1e-12 for v in r["parab_on"].values())
    assert all(abs(v - tt / (1 + tt * tt)) < 1e-15 for tt, v in r["diag"].items())
    # A1203
    r = R1203
    fx = x * sp.exp(y)
    assert [sp.diff(fx, s).subs({x: 1, y: 0}) for s in (x, y)] == [1, 1]
    assert np.allclose(grad(f_xe, r["c"]), r["grad"], atol=1e-8) and r["dd_u"] == 4
    assert r["E"][0.001] < r["E"][0.01] < r["E"][0.1] and abs(r["E"][0.01] / 0.01 - r["E"][0.1] / 0.1) < 0.1   # E ~ 常數 × r
    tang = (1.0, -1.0)
    assert abs(sp.diff(-sp.log(x), x).subs(x, 1) - tang[1] / tang[0]) == 0 and tang[0] * r["grad"][0] + tang[1] * r["grad"][1] == 0
    # A1204
    r = R1204
    T, S = sp.Matrix(r["T"]), sp.Matrix(r["S"])
    assert (S * T).tolist() == r["ST"] == [[3, 0], [2, -2]]
    J = sp.Matrix([x ** 2 - y ** 2, 2 * x * y]).jacobian([x, y]).subs({x: 1, y: 1})
    assert J.tolist() == r["J"] and np.allclose(jac(f_sq, r["c"]), r["J"], atol=1e-7)
    assert np.allclose(np.subtract(r["delta"], r["Jv"]), r["err"], atol=1e-14)
    assert abs((1 + 1j) ** 2 * 0 + 2 * (1 + 1j) - r["fprime"]) < 1e-15                    # (z²)' = 2z
    assert abs(np.linalg.norm(np.array(r["J"], float), 2) - r["opnorm"]) < 1e-12 and r["opnorm"] < r["M"]
    # A1205
    r = R1205
    hsym = (r_ * sp.cos(th)) ** 2 * (r_ * sp.sin(th))
    D = [sp.nsimplify(sp.diff(hsym, s).subs({r_: 2, th: sp.pi / 3})) for s in (r_, th)]
    assert D == [3 * sp.sqrt(3) / 2, -5] and np.allclose(r["Dh"], r["Dh_exact"], atol=1e-12)
    ht = sp.cos(t) ** 2 * sp.sin(t)
    assert sp.nsimplify(sp.diff(ht, t).subs(t, sp.pi / 3)) == sp.Rational(-5, 8) and abs(r["h1"] + 5 / 8) < 1e-14
    # A1206
    r = R1206
    for yy, d in r["leib"].items():
        assert abs(d["total"] - r["fd"][yy]) < 1e-6 and abs(d["total"] - (3 * math.sin(yy ** 3) - 2 * math.sin(yy ** 2)) / yy) < 1e-12
    assert abs(r["leib"][1.0]["inner"]) < 1e-15 and abs(r["leib"][1.0]["total"] - math.sin(1)) < 1e-15
    from scipy.integrate import quad
    assert abs(quad(lambda u: math.sin(u * 1.3) / u, 1.3, 1.69)[0] - r["F"][1.3]) < 1e-10
    assert abs(-math.sin(r["theta_a1"]) * PI / 2 + 1) < 1e-12 and abs(math.cos(r["theta_a2"]) * PI / 2 - 1) < 1e-12
    # A1207
    r = R1207
    assert abs(r["tele"] - (0.3 + 1.3 * (math.exp(0.2) - 1))) < 1e-14 and r["tele"] > r["lin"]
    assert all(abs(v - (-1) ** (k + 1)) < 1e-12 for k, v in r["wig"].items()) and all(v <= rr for rr, v in r["wE"].items())
    fm = x * y * (x ** 2 - y ** 2) / (x ** 2 + y ** 2)
    assert sp.limit((fm.subs({x: h}) - 0) / h, h, 0) == -y and sp.limit(fm.subs({y: h}) / h, h, 0) == x
    assert all(abs(v + yy) < 1e-6 for yy, v in r["D1_0y"].items()) and all(abs(v - xx) < 1e-6 for xx, v in r["D2_x0"].items())
    assert all(abs(r["rect"][k] - r["rect_direct"][k]) < 1e-12 for k in r["rect"]) and abs(r["rect"]["k_small"] - 99 / 101) < 1e-12
    assert all(abs(v - (math.exp(hh) - 1) / hh) < 1e-6 for hh, v in r["sq"].items())
    assert r["counts"][3] == (8, 4) and r["n3k2"] == (9, 6)
    # A1208
    r = R1208
    ser = sp.series(sp.exp(x) * sp.cos(y), x, 0, 5).removeO()
    tay = sp.expand(sp.series(ser, y, 0, 5).removeO())
    T4 = sum(term for term in tay.as_ordered_terms() if sp.Poly(term, x, y).total_degree() <= 4)
    assert abs(float(T4.subs({x: 0.5, y: 0.5})) - r["T"][4]) < 1e-12
    assert r["err"][4] < r["err"][3] < r["err"][2] and r["T"][1] == r["T"][2] == 1.5
    th_ = r["theta"]
    assert 0 < th_ < 1 and abs(-0.25 * math.exp(th_ / 2) * math.sin(th_ / 2) - r["rem2"]) < 1e-12
    H = sp.hessian(sp.exp(x) * sp.cos(y), (x, y)).subs({x: th_ / 2, y: th_ / 2})
    tv = sp.Matrix([0.5, 0.5])
    assert abs(float((tv.T * H * tv)[0]) / 2 - r["rem2"]) < 1e-10
    # 記分板
    assert len(MV_BOARD) == len(MV_ROWS) * len(MV_COLS)
    for row, _ in MV_ROWS:
        st = {c: MV_BOARD[(row, c)][0] for c, _ in MV_COLS}
        if st["diff"] == Y:
            assert st["cont"] == Y and st["dir"] == Y                    # Thm 12.3、12.4
        if st["dir"] == Y:
            assert st["partial"] == Y
        if st["c1"] == Y:
            assert st["diff"] == Y                                        # Thm 12.11
    assert MV_BOARD[("wiggle", "diff")][0] == Y and MV_BOARD[("wiggle", "c1")][0] == N_          # 可微不必偏導連續
    assert MV_BOARD[("mixed", "c1")][0] == Y and MV_BOARD[("mixed", "sym")][0] == N_            # 偏導連續不保證 D₁₂ = D₂₁
    cells = {c for v in MV_STAGES.values() for c in v}
    assert cells == set(MV_BOARD) and sum(len(v) for v in MV_STAGES.values()) == len(MV_BOARD)
    return _check_sage()


def _check_sage():
    sj = SAGE_DIR / "multivariable_calculus_sage.json"
    if not sj.exists():
        return False
    S = json.loads(sj.read_text(encoding="utf-8"))
    tol = lambda a, b, e=1e-12: abs(a - b) < e      # noqa: E731
    assert S["a1201"]["dd"] == "10" and S["a1201"]["F_half"] == "20"
    assert S["a1202"]["dd"] == "a2^2/a1" and S["a1202"]["parab"] == "1/2"
    assert S["a1203"]["grad"] == ["1", "1"]
    assert S["a1204"]["ST"] == [["3", "0"], ["2", "-2"]] and S["a1204"]["J"] == [["2", "-2"], ["2", "2"]] and S["a1204"]["fprime"] == "2*I + 2"
    assert S["a1205"]["Dh"] == ["3/2*sqrt(3)", "-5"] and S["a1205"]["h1"] == "-5/8"
    assert S["a1206"]["dF1"] == "sin(1)" and tol(S["a1206"]["dF13"], R1206["leib"][1.3]["total"], 1e-10)
    assert tol(S["a1206"]["theta_a1"], R1206["theta_a1"])
    assert S["a1207"]["D1_0y"] == "-y" and S["a1207"]["D2_x0"] == "x" and S["a1207"]["rect"] == "(h^2 - k^2)/(h^2 + k^2)"
    assert tol(S["a1208"]["fb"], R1208["fb"]) and tol(S["a1208"]["T4"], R1208["T"][4]) and tol(S["a1208"]["theta"], R1208["theta"], 1e-10)
    return True


if __name__ == "__main__":
    import sys

    if __package__ in (None, ""):
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("ma_multivar：方向導數、方向導數與連續、全導數與梯度、Jacobian 與 Cauchy–Riemann、連鎖律、積分號下微分與均值定理、"
          "可微的充分條件與混合偏導、Taylor 公式全部驗證通過" + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 ma_multivar_sage.json）"))
