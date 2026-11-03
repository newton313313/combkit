# 由 combkit/tools/sync_from_tu_manifolds.py 從 tu_manifolds 專案的 codes/utils/tu_ch7.py 複製；請改 tu_manifolds 那份再同步。
r"""
tu_ch7.py —— Tu《An Introduction to Manifolds》第 7 章（§24–§29）用到的數學（純 Python，不 import manim）

（相對路徑以 C:\mypython\manim\projects\tu_manifolds\codes\ 為基準。）場景裡記作 TC：from utils import tu_ch7 as TC
形式運算沿用 tu_ch5（TF），σ、Möbius、Ω 沿用 tu_ch6（TI）。慣例同書與讀本 ref\ai\tu_reader_ch7.md §4：
j(ω, τ) = τ − ω（第二項減第一項）；圓的標準覆蓋照 Fig. 26.2（U 左、V 右、A 上、B 下，逆時針）：∫ d*(a, b) = a − b；
Tu 的 K：K(f dt∧π*η) = (∫₀¹ f dt) η，dt 在最左；dK + Kd = i₁* − i₀*（次序：1 減 0）。環面週期 1（§28.2），ch6 的 E268 是 2π。

§24 上同調
    OM269、OM0、PATHS、line(a, c, lo, hi)      E269 的閉形式、ω₀、三條路徑、符號線積分
    path_pt(i, s)、run269(i, s)               路徑上的點；到參數 s 為止 (∫ω, ∫ω₀)，計數器用它，與曲線一致
    tau_form(p)、TAU1、f270(p)                 τ_p、τ₀ + df（E270）；tau_vec(q)、grad270(q)  場的箭頭（數值）
    period(P, Q, g, T)、period_tau(g, c, T)    閉曲線的週期（週期梯形法）
    winding(g, p, T)、run_winding(g, p, ts)    捲繞數；累計轉角 / 2π（箭頭追曲線）
    limacon、eight、eight2、loop276、WINDING    E276、E277、E328 的曲線與捲繞數表
    dzz_ellipse()                             E278 的 ∮dz/z
    primitive(f, t)、gap(f)                    Lemma 24.5（E274）；f273、g273、C273（E273）；theta1、theta2（E275）
    MAPS、pull_degree(F)                       z^m 等映射：F*τ₀ = mτ₀（E279）
    e280()、f282(t)、df282(t)、T2_CRIT          E280、E282
§25 正合列、複形
    rank(M)、exact_at(f, g)、alt_sum(d)、rank_chain(d)、H_dims(ds, dims)
    closure、coboundary、betti(tris)、TRI_D0    單純 cochain 複形（E284、E301、E326）
    poly_complex(N)                           多項式 de Rham 複形（E285）
    DB、DA、a_of_t(t)、SN_I、SN_J、SN_BETA      E288、E289
§26 Mayer–Vietoris
    ARC_U、ARC_V、ARC_A、ARC_B、rho_U、rho_V、drho_U、dsigma     S¹ 的標準覆蓋與單位分解（w = 過渡帶半寬）
    in_arc(th, arc)、fV_s1、fU_s1、dstar_form(a, b, th)、dstar_period(a, b)、dstar_num(a, b)   E294
    gbar295(T)                                E295 的 ḡ
    theta_U、theta_V、zeta296、h_U、h_V、theta_slit_U、theta_slit_V、   E296、E297
    rho_V_line、rho_U_line、f290、fV290、fU290、wrong291                 E290、E291（M = ℝ；c 是階梯的平移量）
    dstar_s2()、dstar_torus()、dstar_punct()  E298、E315、E322 的積分
    MV_I、MV_J、MV_D                          E299 S¹ 的三個矩陣
    chi(h)、CHI_TABLE、PLATONIC、SEVEN_TORUS、seven_label(m, n)、RP2_TRIS、BETTI   E300、E301、E326、E331
§27 同倫
    naive303、G303、dG303                     E303（折角 vs. 磨平）
    H304、H_zero(r)、scale305、F305、tstar305、F_a、F_b   E304–E306（只有 F_a、F_b 真的固定 S¹）
    F308(q, t, p)、flux(c, R, c0)、g312(t, phi)、f313    E308、E310、E312、E313
§28 計算
    mv_torus(beta)、BETA_T、BETA_K、h_torus(n)  表 (28.1)、Klein 瓶、Pascal
    period_pq(p, q)、edge_periods(p, q)        E318；方形四邊的讀數（T2803）；cat(x, y)
    residues321()、punct_periods(pts, c)      E321、E329
    genus(g)、punct_genus(g)、hs(n)、rn_minus(n, k)   Betti 數
    word(s)、BOOK_OCTAGON、WORDS、word_complex(w)、word_vertices(w, upto)、splice(w, lb, v)   多邊形字（E325）；
    SQUARE_L、SQUARE_R、PENT_L、PENT_R        Fig. 28.7、28.8 的字（箭頭照書）
§29 同倫公理的證明
    K_op(a, n, tv)、restrict(a, n, tv, val)、K_iota(a, n, tv)、hP(a, xs, p)   K、i_t^*、內蘊公式、Poincaré 算子 P
    cone_ops()                                E333 的錐算子
    g344(a)、Theta344(a)、dg344(a)            E344
    g_U(th)、g_V(th)                          E345
    P337(q)、Ptau(q, c)、flow_K(p)            E337、E341–E342、E346
檔尾自我測試：python utils/tu_ch7.py（在 codes\ 裡）。
"""
import itertools
import math
import sys
from pathlib import Path

import numpy as np
import sympy as sp
from scipy import ndimage
from scipy.integrate import quad

from combkit import tu_ch5 as TF  # noqa: E402
from combkit import tu_ch6 as TI  # noqa: E402

x, y, z = TF.x, TF.y, TF.z
t, th = sp.symbols("t theta", real=True)
XY, XYZ = TF.XY, TF.XYZ
PI = math.pi
sigma = TI.sigma
OM0 = TF.omega0
TAU0 = TF.tau0
OMEGA = TI.OMEGA


def Q(f, a, b, **kw):
    return quad(f, a, b, limit=400, epsabs=1e-11, epsrel=1e-11, **kw)[0]


# ============================================================================= §24 上同調
OM269 = TF._form({(0,): 2 * x * y, (1,): x**2})                                 # = d(x²y)
PATHS = [(t, 2 * t), (t, 2 * t**2), (t**2, 2 * t**3)]


def line(a, c, lo=0, hi=1):
    return TI.param_int(a, list(c), XY, [t], [(lo, hi)])


def path_pt(i, s):
    return [(s, 2 * s), (s, 2 * s * s), (s * s, 2 * s**3)][i]


def run269(i, s):
    """到參數 s 為止的 (∫ω, ∫ω₀)：恰當的那個只看端點 x²y，ω₀ 的三條是 0、2s³/3、2s⁵/5。"""
    px, py = path_pt(i, s)
    return px * px * py, [0.0, 2 * s**3 / 3, 2 * s**5 / 5][i]


def tau_form(p=(0, 0)):
    X, Y = x - p[0], y - p[1]
    return TF._form({(0,): -Y / (X**2 + Y**2), (1,): X / (X**2 + Y**2)})


TAU1 = TF.add(TAU0, TF.d(TF.fn(x / (x**2 + y**2)), XY))                         # E270：τ₁ = τ₀ + df


def f270(px, py):
    return px / (px * px + py * py)


def tau_vec(q):
    return np.array([-q[1], q[0]]) / (q[0]**2 + q[1]**2)


def grad270(q):
    r4 = (q[0]**2 + q[1]**2)**2
    return np.array([(q[1]**2 - q[0]**2) / r4, -2 * q[0] * q[1] / r4])


def period(P, Q_, g, T=2 * PI, h=1e-6, N=20000):
    """∮_g P dx + Q dy；g:[0, T] → ℝ² 閉曲線（週期梯形法，對光滑閉曲線指數收斂）。P、Q 接受 numpy 陣列。"""
    ts = np.linspace(0, T, N, endpoint=False)
    p0 = np.array([g(s) for s in ts])
    v = (np.array([g(s + h) for s in ts]) - np.array([g(s - h) for s in ts])) / (2 * h)
    return float((P(p0[:, 0], p0[:, 1]) * v[:, 0] + Q_(p0[:, 0], p0[:, 1]) * v[:, 1]).sum() * T / N)


def period_tau(g, c=(0.0, 0.0), T=2 * PI):
    return period(lambda a, b: -(b - c[1]) / ((a - c[0])**2 + (b - c[1])**2),
                  lambda a, b: (a - c[0]) / ((a - c[0])**2 + (b - c[1])**2), g, T)


def winding(g, p=(0.0, 0.0), T=2 * PI):
    return period_tau(g, p, T) / (2 * PI)


def run_winding(g, p, ts):
    """g(ts) 相對於 p 的累計轉角 / 2π（ts 要夠密，相鄰兩點的轉角 < π）；箭頭追曲線的計數器用它。"""
    pts = np.array([g(s) for s in ts]) - np.array(p)
    a = np.unwrap(np.arctan2(pts[:, 1], pts[:, 0]))
    return (a - a[0]) / (2 * PI)


def limacon(s):
    r = 1 + 2 * math.cos(s)
    return r * math.cos(s), r * math.sin(s)


def eight(s):
    return math.sin(s), math.sin(2 * s)


def eight2(s):
    return 2 * math.sin(s), math.sin(2 * s)


def loop276(s):
    return 2 * math.cos(s), 0.5 * math.sin(s) + 0.3 * math.cos(3 * s)


def circle_at(c, r):
    return lambda s: (c[0] + r * math.cos(s), c[1] + r * math.sin(s))


WINDING = [("cos3t", lambda s: (math.cos(3 * s), math.sin(3 * s)), (0.0, 0.0), 3),
           ("reverse", lambda s: (math.cos(s), -math.sin(s)), (0.0, 0.0), -1),
           ("limacon", limacon, (0.5, 0.0), 2), ("limacon", limacon, (2.0, 0.0), 1), ("limacon", limacon, (-1.0, 1.0), 0),
           ("eight", eight, (0.7, 0.0), -1), ("eight", eight, (-0.7, 0.0), 1), ("eight", eight, (3.0, 0.0), 0)]


def dzz_ellipse(N=4000):
    ts = np.linspace(0, 2 * PI, N, endpoint=False)
    zz = 2 * np.cos(ts) + 1j * np.sin(ts)
    return complex((( -2 * np.sin(ts) + 1j * np.cos(ts)) / zz).sum() * 2 * PI / N)


def f273(s):
    return 1 + math.cos(s) + math.sin(s)**2


def g273(s):
    return math.sin(s) - 0.25 * math.sin(2 * s)


C273 = 1.5


def primitive(f, s):
    return Q(f, 0, s)


def gap(f):
    return Q(f, 0, 2 * PI)


def theta1(px, py):
    return 2 * math.atan(py / (1 + px))


def theta2(px, py):
    return PI + 2 * math.atan(py / (px - 1))


MAPS = {"conj": [x, -y], "z2": [x**2 - y**2, 2 * x * y], "z3": [x**3 - 3 * x * y**2, 3 * x**2 * y - y**3],
        "inv": [x / (x**2 + y**2), -y / (x**2 + y**2)]}


def pull_degree(F):
    """F*τ₀ = mτ₀ 的 m（不是倍數就 None）。"""
    w = TF.pull(TAU0, F, XY, XY)
    m = sp.simplify(w[(1,)] / TAU0[(1,)])
    return int(m) if m.is_number and TF.same(w, TF.scale(m, TAU0)) else None


def e280():
    """E280：α∧(β + dg)、g = sin2πx cos2πy/2π。回傳 (dg 的修正項 α∧dg, d(gα), [0,1]² 上的積分)。"""
    g = sp.sin(2 * sp.pi * x) * sp.cos(2 * sp.pi * y) / (2 * sp.pi)
    al, be = TF.dx(0), TF.dx(1)
    dg = TF.d(TF.fn(g), XY)
    tot = TF.wedge(al, TF.add(be, dg))
    return TF.wedge(al, dg), TF.d(TF.wedge(TF.fn(g), al), XY), sp.integrate(sp.integrate(tot[(0, 1)], (x, 0, 1)), (y, 0, 1))


def f282(s):
    return math.cos(s)**2 + 3 * math.sin(s)


def df282(s):
    return math.cos(s) * (3 - 2 * math.sin(s))


T2_CRIT = [(PI / 2, PI / 2, 2), (PI / 2, 3 * PI / 2, 0), (3 * PI / 2, PI / 2, 0), (3 * PI / 2, 3 * PI / 2, -2)]


def components_xy1():
    """ℝ² − {xy = 1} 的分量數：加粗的雙曲線拿掉後數格點連通塊（E271）。"""
    g = np.linspace(-4, 4, 801)
    XX, YY = np.meshgrid(g, g + 0.0013)
    return ndimage.label(np.abs(XX * YY - 1) > 0.04)[1]


# ============================================================================= §25 正合列、複形
def rank(M):
    return sp.Matrix(np.array(M).tolist()).rank()


def exact_at(f, g):
    """A –f→ B –g→ C 在 B 正合：gf = 0 且 rank f + rank g = dim B。f 的行數 = dim B。"""
    f, g = np.array(f), np.array(g)
    return not (g @ f).any() and rank(f) + rank(g) == f.shape[0]


def alt_sum(dims):
    return sum((-1)**k * v for k, v in enumerate(dims))


def rank_chain(dims):
    """E299：正合列 r_k = dim A_k − r_{k−1}；最後一個必為 0。"""
    r, prev = [], 0
    for v in dims:
        prev = v - prev
        r.append(prev)
    return r


def H_dims(ds, dims):
    """dims[k] = dim C^k，ds[k]: C^k → C^{k+1}（長度 len(dims) − 1）。"""
    r = [0] + [rank(M) if np.array(M).size else 0 for M in ds] + [0]
    return [dims[k] - r[k + 1] - r[k] for k in range(len(dims))]


def closure(maxsimp):
    S = {}
    for s in maxsimp:
        s = tuple(sorted(s))
        for k in range(1, len(s) + 1):
            for f in itertools.combinations(s, k):
                S.setdefault(k - 1, set()).add(f)
    return {k: sorted(v) for k, v in S.items()}


def coboundary(lo, hi):
    idx = {s: i for i, s in enumerate(lo)}
    M = np.zeros((len(hi), len(lo)), dtype=int)
    for r, s in enumerate(hi):
        for i in range(len(s)):
            M[r, idx[s[:i] + s[i + 1:]]] = (-1)**i
    return M


def betti(tris):
    S = closure(tris)
    top = max(S)
    dims = [len(S[k]) for k in range(top + 1)]
    return H_dims([coboundary(S[k], S[k + 1]) for k in range(top)], dims), dims


TRI_D0 = np.array([[-1, 1, 0], [0, -1, 1], [1, 0, -1]])                          # E284：邊 e01, e12, e20


def poly_complex(N):
    mon = lambda D: [(i, j) for i in range(D + 1) for j in range(D + 1 - i)]  # noqa: E731
    B0, B1, B2 = mon(N), mon(N - 1), mon(N - 2)
    i1 = {("x",) + m: k for k, m in enumerate(B1)}
    i1.update({("y",) + m: k + len(B1) for k, m in enumerate(B1)})
    i2 = {m: k for k, m in enumerate(B2)}
    d0 = np.zeros((2 * len(B1), len(B0)), dtype=int)
    for c, (i, j) in enumerate(B0):
        if i:
            d0[i1[("x", i - 1, j)], c] = i
        if j:
            d0[i1[("y", i, j - 1)], c] = j
    d1 = np.zeros((len(B2), 2 * len(B1)), dtype=int)
    for c, (i, j) in enumerate(B1):                                              # P dx：−P_y；Q dy：Q_x
        if j:
            d1[i2[(i, j - 1)], i1[("x", i, j)]] = -j
        if i:
            d1[i2[(i - 1, j)], i1[("y", i, j)]] = i
    return [len(B0), 2 * len(B1), len(B2)], [d0, d1]


DB = TRI_D0                                                                      # E288 的 B = 空心三角形
DA = np.array([[0], [1], [-1]])                                                  # d_A(s) = (0, s, −s)


def a_of_t(s):
    """E288：c = (0, 1)，b_t = (0, 1, t)，a_t = db_t = (1, t−1, −t)。"""
    return DB @ np.array([0, 1, s])


SN_I = np.array([[1], [0]])                                                      # E289：兩行都是 0 → ℝ → ℝ² → ℝ → 0
SN_J = np.array([[0, 1]])
SN_BETA = np.array([[0, 1], [0, 0]])

# ============================================================================= §26 Mayer–Vietoris
ARC_U, ARC_V = (PI / 4, 7 * PI / 4), (-3 * PI / 4, 3 * PI / 4)                   # 左弧、右弧（Fig. 26.2）
ARC_A, ARC_B = (PI / 4, 3 * PI / 4), (5 * PI / 4, 7 * PI / 4)                    # 上、下


def dpsi(q):
    return math.exp(-1 / q) / (q * q) if q > 0 else 0.0


def dsigma(q):
    if q <= 0 or q >= 1:
        return 0.0
    a, b = TF.psi(q), TF.psi(1 - q)
    return (dpsi(q) * b + a * dpsi(1 - q)) / (a + b)**2


def rho_U(a, w=PI / 8):
    q = a % (2 * PI)
    a0, a1, b0, b1 = PI / 2 - w, PI / 2 + w, 3 * PI / 2 - w, 3 * PI / 2 + w
    if q <= a0 or q >= b1:
        return 0.0
    if a1 <= q <= b0:
        return 1.0
    return sigma((q - a0) / (2 * w)) if q < a1 else 1.0 - sigma((q - b0) / (2 * w))


def rho_V(a, w=PI / 8):
    return 1.0 - rho_U(a, w)


def drho_U(a, w=PI / 8):
    q = a % (2 * PI)
    if PI / 2 - w < q < PI / 2 + w:
        return dsigma((q - PI / 2 + w) / (2 * w)) / (2 * w)
    if 3 * PI / 2 - w < q < 3 * PI / 2 + w:
        return -dsigma((q - 3 * PI / 2 + w) / (2 * w)) / (2 * w)
    return 0.0


def in_arc(a, arc):
    """a 在弧 arc = (lo, hi) 內（mod 2π）。"""
    return arc[0] < arc[0] + ((a - arc[0]) % (2 * PI)) < arc[1]


def fV_s1(a):
    """E294：f = (1 於 A, 0 於 B) 的 f_V：A 上是 ρ_U，V 其餘是 0。只在 V 上有定義（否則 None）。"""
    return None if not in_arc(a, ARC_V) else (rho_U(a) if in_arc(a, ARC_A) else 0.0)


def fU_s1(a):
    """f_U：A 上是 ρ_V，U 其餘是 0。只在 U 上有定義（否則 None）。"""
    return None if not in_arc(a, ARC_U) else (rho_V(a) if in_arc(a, ARC_A) else 0.0)


def dstar_form(p, q, a, w=PI / 8):
    """d*(p, q) 的代表 α = c(θ)dθ 的係數：p ρ_U' 於 A、q ρ_U' 於 B。"""
    return (p if in_arc(a, ARC_A) else q if in_arc(a, ARC_B) else 0.0) * drho_U(a, w)


def dstar_period(p, q):
    return p - q


def dstar_num(p, q, w=PI / 8):
    pts = [PI / 2 - w, PI / 2 + w, 3 * PI / 2 - w, 3 * PI / 2 + w]
    return Q(lambda a: dstar_form(p, q, a, w), pts[0], pts[1]) + Q(lambda a: dstar_form(p, q, a, w), pts[2], pts[3])


def gbar295(T):
    """E295：ḡ(T) = ∫₀ᵀ (鼓包 − 1/2π)：鼓包只在 A，積到 T 是 ρ_U(T)（T ≤ 13π/8 前）；T 之後保持 1。"""
    q = T % (2 * PI)
    rise = rho_U(q) if q <= PI else 1.0
    return rise - q / (2 * PI)


def theta_U(a):
    return a % (2 * PI)


def theta_V(a):
    return (a + PI) % (2 * PI) - PI


def zeta296(a):
    return theta_V(a) - theta_U(a)


def h_U(a):
    return theta_U(a) + rho_V(a) * zeta296(a)


def h_V(a):
    return theta_V(a) - rho_U(a) * zeta296(a)


def theta_slit_U(px, py):
    return math.atan2(py, px) % (2 * PI)


def theta_slit_V(px, py):
    return math.atan2(py, px)


def rho_V_line(q, c=0.0):
    return sigma(q + 0.5 - c)


def rho_U_line(q, c=0.0):
    return 1 - rho_V_line(q, c)


def f290(q):
    return 1 / (1 - q * q)


def fV290(q, c=0.0):
    """V = (−1, ∞)：ρ_U f 零延拓；x ≥ ½ + c 全 0。"""
    return rho_U_line(q, c) * f290(q) if q < 1 else 0.0


def fU290(q, c=0.0):
    """U = (−∞, 1)：ρ_V f 零延拓；x ≤ −½ + c 全 0。"""
    return rho_V_line(q, c) * f290(q) if q > -1 else 0.0


def wrong291(q):
    return rho_V_line(q) * f290(q)


def dstar_s2():
    return 2 * PI * Q(lambda q: dsigma(q + 0.5), -0.5, 0.5)


def dstar_torus():
    return Q(lambda q: 2 * PI * drho_U(2 * PI * q), 3 / 16, 5 / 16)


def dstar_punct():
    return -2 * PI * Q(lambda r: dsigma((r - 0.1) / 0.2) / 0.2, 0.1, 0.3)


MV_I = np.array([[1], [1]])                                                      # E299：S¹ 的 i*、j*、d*
MV_J = np.array([[-1, 1], [-1, 1]])
MV_D = np.array([[1, -1]])


def chi(h):
    return alt_sum(h)


CHI_TABLE = [("S1", 0, 1, 1, 2), ("S2", 2, 1, 1, 0), ("T2", 0, 0, 0, 0), ("R2-pq", -1, 0, 0, 1),
             ("Sigma2", -2, -1, -1, 0), ("RP2", 1, 0, 1, 0), ("Klein", 0, 0, 0, 0)]       # (名, χ(M), χ(U), χ(V), χ(U∩V))
PLATONIC = [("tetra", 4, 6, 4), ("cube", 8, 12, 6), ("octa", 6, 12, 8), ("dodeca", 20, 30, 12), ("icosa", 12, 30, 20)]
SEVEN_TORUS = [tuple(sorted((i % 7, (i + a) % 7, (i + 3) % 7))) for i in range(7) for a in (1, 2)]


def seven_label(m, n):
    """三角格子 (m, n) 的標號 m + 3n mod 7：(m,n), (m+1,n), (m,n+1) 與 (m+1,n), (m,n+1), (m+1,n+1) 正好是 SEVEN_TORUS 的三角形。"""
    return (m + 3 * n) % 7


RP2_TRIS = [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5), (0, 1, 5), (1, 2, 4), (2, 3, 5), (1, 3, 4), (2, 4, 5), (1, 3, 5)]
BETTI = {"pt": [1], "S1": [1, 1], "S2": [1, 0, 1], "S3": [1, 0, 0, 1], "T2": [1, 2, 1], "T3": [1, 3, 3, 1],
         "Sigma2": [1, 4, 1], "Sigma3": [1, 6, 1], "T2-p": [1, 2, 0], "Sigma2-p": [1, 4, 0], "RP2": [1, 0, 0],
         "Klein": [1, 1, 0], "R2-2": [1, 2, 0], "R2-3": [1, 3, 0]}


# ============================================================================= §27 同倫
def naive303(q, s):
    """E303 直接接：F₁(x, 2t) 再 F₂(x, 2t−1)，接點折角。"""
    return 2 * s * q if s <= 0.5 else (2 - 2 * s) * q + (2 * s - 1) * q * q


def G303(q, s):
    return sigma(2 * s) * q if s <= 0.5 else (1 - sigma(2 * s - 1)) * q + sigma(2 * s - 1) * q * q


def dG303(q, s):
    """G 對 t 的導數（畫速度曲線用；x = 3 時峰值 12、24）。"""
    return 2 * dsigma(2 * s) * q if s <= 0.5 else 2 * dsigma(2 * s - 1) * (q * q - q)


def _v(p):
    return np.asarray(p, float)


def H304(p, s):
    p = _v(p)
    return (1 - s) * p + s * p / np.linalg.norm(p)


def H_zero(r):
    return r / (r - 1)


def scale305(r, s):
    return (1 - s)**2 + s * s / r


def F305(p, s):
    p = _v(p)
    return scale305(np.linalg.norm(p), s) * p


def tstar305(r):
    return r / (1 + r)


def F_a(p, s):
    p = _v(p)
    return p * np.linalg.norm(p)**(-s)


def F_b(p, s):
    p = _v(p)
    return (1 - sigma(s)) * p + sigma(s) * p / np.linalg.norm(p)


def F308(q, s, p):
    return (1 - s) * _v(q) + s * _v(p)


def flux(c, R, c0=(0, 0, 0), n=120):
    """Φ（心在 c0 的立體角形式）在心 c、半徑 R 的球面上的通量（E310、E330）。"""
    gl, wg = np.polynomial.legendre.leggauss(n)
    ph, wp = (gl + 1) * PI / 2, wg * PI / 2
    ths = np.linspace(0, 2 * PI, 2 * n, endpoint=False)
    tot = 0.0
    for pv, w in zip(ph, wp):
        nx, ny, nz = np.sin(pv) * np.cos(ths), np.sin(pv) * np.sin(ths), np.cos(pv) * np.ones_like(ths)
        P = np.array([c[0] + R * nx - c0[0], c[1] + R * ny - c0[1], c[2] + R * nz - c0[2]])
        Fn = (P[0] * nx + P[1] * ny + P[2] * nz) / np.sqrt((P**2).sum(0))**3
        tot += w * np.sin(pv) * Fn.sum() * (2 * PI / (2 * n)) * R * R
    return float(tot)


def g312(s, phi=0.5):
    """E312：cos²(t+φ) − cos²t = g'，g = ¼(sin(2t+2φ) − sin 2t)。"""
    return 0.25 * (math.sin(2 * s + 2 * phi) - math.sin(2 * s))


def f313(a, s):
    return math.exp(s) * math.cos(a), math.exp(s) * math.sin(a)


# ============================================================================= §28 計算
BETA_T = np.array([[-1, 1], [-1, 1]])                                            # 表 (28.1) 的 α、β（§28.1 的代號）
BETA_K = np.array([[-1, 1], [-1, -1]])                                           # Klein 瓶：β(a, b) = (b−a, −b−a)


def mv_torus(beta):
    """E314、E316：回傳 (h¹, h²)；α 恆為 BETA_T。"""
    return (2 - rank(BETA_T)) + (2 - rank(beta)), 2 - rank(beta)


def h_torus(n):
    h = [1]
    for _ in range(n):
        h = [(h[k] if k < len(h) else 0) + (h[k - 1] if k >= 1 else 0) for k in range(len(h) + 1)]
    return h


def period_pq(p, q):
    """E318：ω = 2α − β + dg 在 (p, q)-環上的週期，= 2p − q（dg 沒有貢獻）。"""
    g = sp.sin(2 * sp.pi * x) * sp.sin(2 * sp.pi * y) / (2 * sp.pi)
    w = TF.add(TF._form({(0,): 2, (1,): -1}), TF.d(TF.fn(g), XY))
    return line(w, (p * t, q * t))


def edge_periods(p, q):
    """方形 a, b, a⁻¹, b⁻¹ 四邊的週期讀數；閉形式週期 (p, q)，和為 0（Lemma 28.3 在環面上的樣子，本系列的例子）。"""
    return p, q, -p, -q


def cat(px, py):
    return 2 * px + py, px + py


def residues321():
    """E321：ω = τ_a − τ_b，a = (−1, 0)，b = (1, 0)：繞 a、繞 b、半徑 5 大圓的週期。"""
    a, b = (-1.0, 0.0), (1.0, 0.0)
    f = lambda g: period_tau(g, a) - period_tau(g, b)  # noqa: E731
    return f(circle_at(a, 0.5)), f(circle_at(b, 0.5)), f(circle_at((0, 0), 5))


def punct_periods(pts, loops):
    """E328、E329：週期矩陣 ∮τ_p/2π：列 = 迴路，行 = 孔。"""
    return np.array([[period_tau(g, p) / (2 * PI) for p in pts] for g in loops])


def genus(g):
    return 1, 2 * g, 1


def punct_genus(g):
    return 1, 2 * g, 0


def hs(n):
    return [1] + [0] * (n - 1) + [1]


def rn_minus(n, k):
    if n == 1:
        return [k + 1, 0]
    h = [0] * n
    h[0] += 1
    h[n - 1] += k
    return h


def word(s):
    """'c-b a b- a- d c d-' → [('c', −1), ('b', 1), …]。"""
    return [(w.rstrip("-"), -1 if w.endswith("-") else 1) for w in s.split()]


BOOK_OCTAGON = word("c- b a b- a- d c d-")        # Fig. 28.5：順時針、從頂邊讀；+ 表示箭頭順著讀的方向
WORDS = {"S2": word("a a-"), "T2": word("a b a- b-"), "Klein": word("a b a- b"), "RP2": word("a a"), "Sigma2": BOOK_OCTAGON,
         "Sigma3": word("a1 a2 a1- a2- b1 b2 b1- b2- c1 c2 c1- c2-")}
WORD_EXPECT = {"S2": ((2, 1, 1), [1, 0, 1]), "T2": ((1, 2, 1), [1, 2, 1]), "Klein": ((1, 2, 1), [1, 1, 0]),
               "RP2": ((1, 1, 1), [1, 0, 0]), "Sigma2": ((1, 4, 1), [1, 4, 1]), "Sigma3": ((1, 6, 1), [1, 6, 1])}

SQUARE_L, SQUARE_R = word("d- c- d c"), word("b a- b- a")     # Fig. 28.7：左方形（c, d）、右方形（a, b）
PENT_L, PENT_R = word("c- e d c d-"), word("b a b- a- e-")    # Fig. 28.8：左、右五邊形，沿 e 貼回得 Fig. 28.5


def splice(w, lb, v):
    """把 w 裡的邊 lb 換成一串邊 v（E325：沿 e 貼回）。"""
    out = []
    for a, sg in w:
        out.extend(v if a == lb and sg > 0 else [(b, -t) for b, t in reversed(v)] if a == lb else [(a, sg)])
    return out


def _word_uf(w, upto=None):
    """邊兩兩黏合後的頂點類（union-find）：回傳 (fnd, seen)；upto = 只黏前幾個字母（依首次出現序）。"""
    L = len(w)
    par = list(range(L))

    def fnd(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    seen, order = {}, []
    for i, (lb, sg) in enumerate(w):
        st, en = (i, (i + 1) % L) if sg > 0 else ((i + 1) % L, i)
        if lb in seen:
            if upto is None or order.index(lb) < upto:
                s0, e0 = seen[lb]
                par[fnd(st)] = fnd(s0)
                par[fnd(en)] = fnd(e0)
        else:
            seen[lb] = (st, en)
            order.append(lb)
    return fnd, seen


def word_vertices(w, upto=None):
    """多邊形第 i 個頂點（邊 i 的讀序起點）所屬的類別編號；類別數就是目前的 V。upto：動畫逐對黏合時用。"""
    fnd, _ = _word_uf(w, upto)
    roots = sorted({fnd(i) for i in range(len(w))})
    return [roots.index(fnd(i)) for i in range(len(w))]


def word_complex(w):
    """回傳 ((V, E, F), [h⁰, h¹, h²])。d⁰ = 邊端點差，d¹ = 字中各字母指數和。"""
    fnd, seen = _word_uf(w)
    L = len(w)
    verts = sorted({fnd(i) for i in range(L)})
    labels = sorted(seen)
    d0 = np.zeros((len(labels), len(verts)), dtype=int)
    for r, lb in enumerate(labels):
        st, en = seen[lb]
        d0[r, verts.index(fnd(en))] += 1
        d0[r, verts.index(fnd(st))] -= 1
    d1 = np.zeros((1, len(labels)), dtype=int)
    for lb, sg in w:
        d1[0, labels.index(lb)] += sg
    dims = [len(verts), len(labels), 1]
    return tuple(dims), H_dims([d0, d1], dims)


# ============================================================================= §29 同倫公理的證明
def K_op(a, n, tv=t):
    """Tu 的 K：a 的座標是 x₀…x_{n−1}, t（t 的指標 = n，排序後 dt 在最後）。dx^J∧dt = (−1)^{|J|} dt∧dx^J 先換到左邊。"""
    out = {}
    for I, u in a.items():
        if n in I:
            J = tuple(i for i in I if i != n)
            out[J] = out.get(J, 0) + (-1)**len(J) * sp.integrate(sp.sympify(u), (tv, 0, 1))
    return TF.clean(out)


def restrict(a, n, tv, val):
    """i_val^*：丟掉含 dt 的項，代 t = val。"""
    return TF.clean({I: sp.sympify(u).subs(tv, val) for I, u in a.items() if n not in I})


def K_iota(a, n, tv=t):
    """內蘊公式 ∫₀¹ i_t^* ι_{∂t}（E336；ι 塞第一格，所以與「dt 在左」同一約定）。"""
    w = TF.iota([0] * n + [1], a)
    return TF.clean({I: sp.integrate(u, (tv, 0, 1)) for I, u in w.items()})


def hP(a, xs, p=None):
    """Poincaré 算子 P = K∘F*，F(x, t) = p + t(x − p)；dP + Pd = 1 − c_p^*（E337–E340）。"""
    tt = sp.Symbol("tt", real=True)
    n = len(xs)
    p = [0] * n if p is None else p
    return K_op(TF.pull(a, [p[i] + tt * (xs[i] - p[i]) for i in range(n)], list(xs), list(xs) + [tt]), n, tt)


def cone_ops():
    """E333：實心三角形的 d⁰、d¹、K¹、K²、ε。Kd = 1 − ε（C⁰）；dK + Kd = 1（C¹）；dK = 1（C²）。"""
    S = closure([(0, 1, 2)])
    d0, d1 = coboundary(S[0], S[1]), coboundary(S[1], S[2])
    K1 = np.zeros((3, 3), dtype=int)
    for r, v in enumerate(S[0]):
        if v[0] != 0:
            K1[r, S[1].index((0, v[0]))] = 1
    K2 = np.zeros((3, 1), dtype=int)
    for r, e in enumerate(S[1]):
        if e[0] != 0:
            K2[r, 0] = 1
    eps = np.zeros((3, 3), dtype=int)
    eps[:, 0] = 1
    return d0, d1, K1, K2, eps


def g344(a):
    return Q(lambda r: -math.sin(a) * math.cos(a) / ((1 + r)**2 * math.cos(a)**2 + math.sin(a)**2), 0, 1)


def Theta344(a):
    return math.atan2(math.sin(a), 2 * math.cos(a))


def dg344(a):
    return 2 / (4 * math.cos(a)**2 + math.sin(a)**2) - 1


def ellipse344(a, s):
    return (1 + s) * math.cos(a), math.sin(a)


def g_U(a):
    """E345：= 1 於 supp ρ_U = [3π/8, 13π/8]，支撐 [5π/16, 27π/16] ⊂ U。"""
    q = a % (2 * PI)
    if q <= 5 * PI / 16 or q >= 27 * PI / 16:
        return 0.0
    if 3 * PI / 8 <= q <= 13 * PI / 8:
        return 1.0
    return sigma((q - 5 * PI / 16) / (PI / 16)) if q < 3 * PI / 8 else 1 - sigma((q - 13 * PI / 8) / (PI / 16))


def g_V(a):
    return g_U(a + PI)


def P337(q):
    """E337：Pω(q) = q₁²q₂ + q₁q₂²，等於 ω 沿線段 0 → q 的線積分。"""
    return q[0]**2 * q[1] + q[0] * q[1]**2


def Ptau(q, c=(1.0, 0.0)):
    """E341–E342：τ₀ 沿線段 c → q 的積分（線段不過原點時）。"""
    dx_, dy_ = q[0] - c[0], q[1] - c[1]

    def f(r):
        px, py = c[0] + r * dx_, c[1] + r * dy_
        return (-py * dx_ + px * dy_) / (px * px + py * py)
    return Q(f, 0, 1)


def flow_K(p):
    """E346：K Φ*(x dy) = ∫₀¹ (x cos t − y sin t)² dt。"""
    return Q(lambda s: (p[0] * math.cos(s) - p[1] * math.sin(s))**2, 0, 1)


# ============================================================================= 自我測試
def _near(a, b, tol=1e-8):
    return abs(float(a) - float(b)) < tol


def check():
    pi = sp.pi
    # §24：E269、E270
    assert [line(OM269, c) for c in PATHS] == [2, 2, 2]
    assert [line(OM0, c) for c in PATHS] == [0, sp.Rational(2, 3), sp.Rational(2, 5)]
    S = sp.Rational(1, 2)
    for i, c in enumerate(PATHS):
        a, b = run269(i, 0.5)
        assert _near(a, line(OM269, c, 0, S)) and _near(b, line(OM0, c, 0, S))
    assert TF.d(OM269, XY) == {} and TF.same(TF.d(TF.fn(x**2 * y), XY), OM269) and TF.d(OM0, XY) == {(0, 1): 2}
    assert TF.d(TAU1, XY) == {} and TF.d(TAU0, XY) == {}
    assert f270(1, 0) == 1 and _near(f270(3, 0), 1 / 3)
    assert np.allclose(tau_vec((1, 0)), (0, 1)) and np.allclose(grad270((1, 0)), (-1, 0)) and np.allclose(grad270((0, 2)), (0.25, 0))
    gf = lambda a, b: (b**2 - a**2) / (a**2 + b**2)**2   # noqa: E731  ∂x(x/r²)
    gg = lambda a, b: -2 * a * b / (a**2 + b**2)**2   # noqa: E731  ∂y(x/r²)
    for r in (1, 3):
        v = period(lambda a, b: -b / (a**2 + b**2) + gf(a, b), lambda a, b: a / (a**2 + b**2) + gg(a, b), circle_at((0, 0), r))
        assert _near(v, 2 * PI, 1e-6)
    # E271、E272、E273–E275
    assert components_xy1() == 3 and math.floor(3.5) == 3
    assert _near((1 - math.exp(-1)) / 2, primitive(lambda s: s * math.exp(-s * s), 1))
    assert _near(gap(f273), 3 * PI) and _near(gap(f273) / (2 * PI), C273)
    for s in (0.3, 1.7, 4.1):
        h = 1e-6
        assert _near((g273(s + h) - g273(s - h)) / (2 * h), f273(s) - C273, 1e-7)
    assert _near(primitive(lambda s: math.cos(s) + math.cos(2 * s), PI / 2), 1)
    assert _near(gap(lambda s: 1 + math.cos(s)), 2 * PI) and _near(gap(lambda s: 3 + 2 * math.cos(s)), 6 * PI)
    assert _near(theta2(0, 1) - theta1(0, 1), 0) and _near(theta2(0, -1) - theta1(0, -1), 2 * PI)
    # E276–E279
    assert _near(period_tau(loop276), 2 * PI, 1e-6)
    for _, g, p, w in WINDING:
        assert _near(winding(g, p), w, 1e-6)
    ts = np.linspace(0, 2 * PI, 801)
    assert _near(run_winding(limacon, (0.5, 0.0), ts)[-1], 2, 1e-9)
    assert abs(dzz_ellipse() - 2j * PI) < 1e-9
    assert [pull_degree(MAPS[k]) for k in ("conj", "z2", "z3", "inv")] == [-1, 2, 3, -1]
    assert TF.same(TF.pull(TF.pull(TAU0, MAPS["z2"], XY, XY), MAPS["z3"], XY, XY), TF.scale(6, TAU0))
    # E280–E282
    ad, dga, val = e280()
    assert TF.same(ad, TF.scale(-1, dga)) and val == 1
    a1, b1 = TF._form({(0,): 2, (1,): 1}), TF._form({(0,): 1, (1,): -1})
    assert TF.wedge(a1, b1) == {(0, 1): -3} and TF.wedge(b1, a1) == {(0, 1): 3} and TF.wedge(a1, a1) == {}
    a3, b3 = TF._form({(0,): 1, (2,): 1}), TF._form({(0, 1): 1, (1, 2): 1})
    assert TF.wedge(a3, b3) == {(0, 1, 2): 2} == TF.wedge(b3, a3)
    c4 = TF._form({(0, 1): 1, (2, 3): 1})
    assert TF.wedge(c4, c4) == {(0, 1, 2, 3): 2}
    assert _near(f282(PI / 2), 3) and _near(f282(3 * PI / 2), -3) and _near(df282(PI / 2), 0)
    assert [round(math.sin(a) + math.sin(b)) for a, b, _ in T2_CRIT] == [v for *_, v in T2_CRIT]
    # §25
    F1, G1 = np.array([[1], [1]]), np.array([[-1, 1]])
    assert exact_at(F1, G1) and alt_sum([1, 2, 1]) == 0
    assert not exact_at(F1, np.array([[1, -2]]) * 0 + np.array([[1, 1]]))
    assert rank(TRI_D0) == 2 and np.array([1, 1, 1]) @ TRI_D0 @ np.array([3, 5, 9]) == 0
    assert betti([(0, 1), (1, 2), (0, 2)]) == ([1, 1], [3, 3]) and betti([(0, 1, 2)]) == ([1, 0, 0], [3, 3, 1])
    assert betti(list(itertools.combinations(range(4), 3))) == ([1, 0, 1], [4, 6, 4])
    for N, dd, rr in [(2, [6, 6, 1], (5, 1)), (3, [10, 12, 3], (9, 3)), (4, [15, 20, 6], (14, 6)), (5, [21, 30, 10], (20, 10))]:
        dims, ds = poly_complex(N)
        assert dims == dd and not (ds[1] @ ds[0]).any() and (rank(ds[0]), rank(ds[1])) == rr and H_dims(ds, dims) == [1, 0, 0]
        assert alt_sum(dims) == 1
    assert (a_of_t(0) == [1, -1, 0]).all() and (a_of_t(5) == [1, 4, -5]).all()
    assert (a_of_t(5) - a_of_t(0) == (DA * 5).ravel()).all() and a_of_t(3).sum() == 0
    assert (DB @ np.array([1, 1, 2]) == (DA * 1).ravel()).all()
    assert alt_sum([0, 1, 2, 2, 1, 0]) == 0 and alt_sum([0, 1, 2, 1, 0]) == 0
    assert not (SN_BETA @ SN_I).any() and not (SN_J @ SN_BETA).any() and not (SN_J @ SN_I).any()
    assert (SN_BETA @ np.array([0, 1]) == SN_I.ravel()).all()
    # §26：E290–E296
    for q in np.linspace(-0.99, 0.99, 41):
        assert abs(fV290(q) + fU290(q) - f290(q)) < 1e-9
    assert [round(fV290(q), 4) for q in (-0.25, 0, 0.25, 0.5, 0.75)] == [0.9974, 0.5, 0.0693, 0, 0]
    assert [round(wrong291(q), 3) for q in (0.9, 0.99, 0.999)] == [5.263, 50.251, 500.25]
    for c in (-0.2, 0.2):
        assert fV290(0.5 + c, c) == 0 and fV290(0.9, c) == 0 and fU290(-0.5 + c, c) == 0
        assert abs(fV290(0.3, c) + fU290(0.3, c) - f290(0.3)) < 1e-12
    assert [round(sigma(q), 4) for q in (0.25, 0.5, 0.75)] == [0.065, 0.5, 0.935] and _near(dsigma(0.5), 2)
    assert [round(rho_U(3 * PI / 8 + q * PI / 4), 4) for q in (0, 0.25, 0.5, 0.75, 1)] == [0, 0.065, 0.5, 0.935, 1]
    assert _near(drho_U(PI / 2), 8 / PI) and _near(drho_U(PI / 2, PI / 16), 16 / PI)
    assert all(in_arc(a, ARC_V) for a in (0.1, -2.2, 2.2, 4.1, 6.2)) and not in_arc(PI, ARC_V) and in_arc(PI, ARC_U)
    assert fV_s1(PI / 2) == 0.5 and fV_s1(3 * PI / 2) == 0 and fV_s1(0.0) == 0 and fV_s1(PI) is None
    assert fU_s1(PI / 2) == 0.5 and fU_s1(PI) == 0 and fU_s1(0.0) is None
    for a in (1.0, 1.4, 1.7, 2.0):
        assert _near(fV_s1(a) + fU_s1(a), 1)
    for p, q in [(1, 0), (0, 1), (1, 1), (0, -2 * PI), (3, 5)]:
        assert _near(dstar_num(p, q), dstar_period(p, q), 1e-7)
    assert _near(dstar_num(1, 0, PI / 16), 1, 1e-7)
    assert _near(gbar295(PI / 2), 0.25) and _near(gbar295(PI), 0.5) and _near(gbar295(3 * PI / 2), 0.25) and _near(gbar295(2 * PI - 1e-9), 0, 1e-8)
    g295 = [gbar295(a) for a in np.linspace(0, 6.28, 629)]
    assert -0.21 < min(g295) and max(g295) < 0.71                                # T2602 的圖 y 範圍 (−0.3, 0.8) 裝得下
    assert _near(Q(lambda a: dstar_form(1, 0, a) - 1 / (2 * PI), 0, PI, points=[3 * PI / 8, 5 * PI / 8]), gbar295(PI), 1e-8)
    gd = lambda a: rho_U(a, PI / 16) - rho_U(a)   # noqa: E731
    assert round(gd(7 * PI / 16), 4) == -0.065 and round(gd(9 * PI / 16), 4) == 0.065 and _near(gd(PI / 2), 0)
    assert _near(zeta296(PI / 2), 0) and _near(zeta296(3 * PI / 2), -2 * PI)
    assert _near(h_U(PI / 2), PI / 2) and _near(h_U(3 * PI / 2), PI / 2)
    for a in (0.9, 2.3, 4.0, 5.3):
        assert _near(h_U(a), h_V(a), 1e-12)
    assert _near(theta_slit_V(0, -1) - theta_slit_U(0, -1), -2 * PI) and _near(theta_slit_V(0, 1) - theta_slit_U(0, 1), 0)
    assert _near(dstar_s2(), 2 * PI, 1e-7) and _near(dstar_torus(), 1, 1e-7) and _near(dstar_punct(), -2 * PI, 1e-7)
    u_, v_ = sp.symbols("u v", real=True)
    assert TF.pull(OMEGA, [sp.sqrt(1 - z**2) * sp.cos(th), sp.sqrt(1 - z**2) * sp.sin(th), z], XYZ, [z, th]) == {(0, 1): -1}
    # E299–E301
    assert rank_chain([1, 2, 2, 1]) == [1, 1, 1, 0] and rank_chain([1, 2, 2, 2, 2, 2, 1]) == [1, 1, 1, 1, 1, 1, 0]
    assert exact_at(MV_I, MV_J) and exact_at(MV_J, MV_D)
    assert (rank(MV_I), rank(MV_J), rank(MV_D)) == (1, 1, 1)
    assert all(m == a + b - c for _, m, a, b, c in CHI_TABLE)
    assert all(V - E + F == 2 for _, V, E, F in PLATONIC)
    assert betti(SEVEN_TORUS) == ([1, 2, 1], [7, 21, 14]) and betti(RP2_TRIS) == ([1, 0, 0], [6, 15, 10])
    lat = set()
    for m_ in range(7):
        for n_ in range(7):
            lat.add(tuple(sorted((seven_label(m_, n_), seven_label(m_ + 1, n_), seven_label(m_, n_ + 1)))))
            lat.add(tuple(sorted((seven_label(m_ + 1, n_), seven_label(m_, n_ + 1), seven_label(m_ + 1, n_ + 1)))))
    assert lat == set(SEVEN_TORUS)
    assert chi(BETTI["T2-p"]) == -1 and chi(BETTI["Sigma2-p"]) == -3 and chi(BETTI["R2-3"]) == -2 and chi(BETTI["T3"]) == 0
    # §27
    assert naive303(3, 0.5) == 3 and naive303(3, 0.75) == 6 and naive303(3, 1) == 9
    assert [round(G303(3, s), 4) for s in (0, 0.25, 0.5, 0.75, 1)] == [0, 1.5, 3, 6, 9]
    assert _near(dG303(3, 0.25), 12) and _near(dG303(3, 0.75), 24) and dG303(3, 0.5) == 0
    assert np.allclose(H304((2, 0), 2), 0) and np.allclose(H304((0.5, 0), -1), 0) and H_zero(2) == 2 and H_zero(0.5) == -1
    assert [2 * scale305(2, s) for s in (0, 0.5, 1, 2)] == [2, 0.75, 1, 6]
    for r in (0.25, 0.5, 1, 2, 7):
        assert _near(scale305(r, tstar305(r)), 1 / (1 + r))
    assert np.allclose(F305((1, 0), 0.5), (0.5, 0))                              # p. 299 的錯：t = ½ 時單位圓縮一半
    s_ = (math.cos(0.7), math.sin(0.7))
    for s in (-3, 0.2, 0.5, 4):
        assert np.allclose(F_a(s_, s), s_) and np.allclose(F_b(s_, s), s_)
        assert np.linalg.norm(F_a((0.3, 0.4), s)) > 0 and np.linalg.norm(F_b((0.3, 0.4), s)) > 0
    assert np.allclose(F_a((2, 0), -1), (4, 0)) and np.allclose(F_a((2, 0), 0.5), (2**0.5, 0)) and np.allclose(F_b((2, 0), 1), (1, 0))
    assert np.allclose(F308((3, 0), 0.5, (1, 2)), (2, 1)) and np.allclose(F308((3, 0), 1, (1, 2)), (1, 2))
    assert _near(flux((0, 0, 0), 1), 4 * PI, 1e-6) and _near(flux((0.5, 0, 0), 2), 4 * PI, 1e-6) and _near(flux((3, 0, 0), 1), 0, 1e-6)
    assert np.allclose(TI.mobius(1.3 + 2 * PI, -0.2), TI.mobius(1.3, 0.2)) and not np.allclose(TI.mobius(0.4 + 2 * PI, 0.5), TI.mobius(0.4, 0.5))
    assert np.allclose(TI.mobius(0.4 + 4 * PI, 0.5), TI.mobius(0.4, 0.5))
    assert _near((g312(1.2 + 1e-6) - g312(1.2 - 1e-6)) / 2e-6, math.cos(1.7)**2 - math.cos(1.2)**2, 1e-7)
    assert _near(gap(lambda s: math.cos(s + 0.5)**2), PI) and _near(gap(lambda s: math.cos(s)**2), PI)
    assert TF.same(TF.pull(TAU0, [sp.exp(t) * sp.cos(th), sp.exp(t) * sp.sin(th)], XY, [th, t]), {(0,): sp.Integer(1)})
    # §28：E314–E331
    assert mv_torus(BETA_T) == (2, 1) and mv_torus(BETA_K) == (1, 0)
    assert alt_sum([1, 2, 2, 2, 2, 2, 1]) == 0
    assert [period_pq(*pq) for pq in [(1, 0), (0, 1), (1, 1), (3, 1)]] == [2, -1, 1, 5]
    assert sum(edge_periods(2, -1)) == 0 and cat(1, 0) == (2, 1) and cat(0, 1) == (1, 1)
    assert TF.pull(TF.dx(0), [2 * x + y, x + y], XY, XY) == {(0,): 2, (1,): 1} and TF.pull({(0, 1): 1}, [2 * x + y, x + y], XY, XY) == {(0, 1): 1}
    assert TF.wedge(TF._form({(0,): 2, (1,): 3}), TF._form({(0,): 1, (1,): -1})) == {(0, 1): -5}
    tp = TF.wedge(TF.wedge(TF._form({(0,): 1, (1,): 1}), TF._form({(1,): 1, (2,): 1})), TF._form({(2,): 1, (0,): 1}))
    assert tp == {(0, 1, 2): 2}
    assert [h_torus(n) for n in (1, 2, 3)] == [[1, 1], [1, 2, 1], [1, 3, 3, 1]]
    assert all(h_torus(n) == [math.comb(n, k) for k in range(n + 1)] and chi(h_torus(n)) == 0 for n in range(1, 8))
    ra, rb, rc = residues321()
    assert _near(ra, 2 * PI, 1e-6) and _near(rb, -2 * PI, 1e-6) and _near(rc, 0, 1e-6)
    p_, q_ = (-1.0, 0.0), (1.0, 0.0)
    assert np.allclose(punct_periods((p_, q_), (circle_at(p_, 0.5), circle_at(q_, 0.5), circle_at((0, 0), 3), eight2)),
                       [[1, 0], [0, 1], [1, 1], [1, -1]], atol=1e-6)
    pts4 = [(0.0, 0.0), (2.0, 0.0), (0.0, 2.0), (3.0, 3.0)]
    assert np.allclose(punct_periods(pts4, [circle_at(p, 0.25) for p in pts4]), np.eye(4), atol=1e-6)
    big = circle_at((1, 1), 8)
    assert _near(sum(c * period_tau(big, p) for c, p in zip((1, -2, 3, 0.5), pts4)), 5 * PI, 1e-5)
    assert [genus(g)[1] for g in range(6)] == [0, 2, 4, 6, 8, 10] and [chi(genus(g)) for g in range(6)] == [2, 0, -2, -4, -6, -8]
    assert all(chi(punct_genus(g)) == chi(genus(g)) - 1 for g in range(6))
    for nm, w in WORDS.items():
        assert word_complex(w) == WORD_EXPECT[nm], nm
    assert len(BOOK_OCTAGON) == 8 and [lb for lb, _ in BOOK_OCTAGON] == list("cbabadcd")
    assert word_complex(SQUARE_L) == word_complex(SQUARE_R) == WORD_EXPECT["T2"]
    assert splice(PENT_L, "e", word("b a b- a-")) == BOOK_OCTAGON and PENT_R == word("b a b- a-") + word("e-")
    assert [len(set(word_vertices(BOOK_OCTAGON, u))) for u in range(5)] == [8, 6, 4, 2, 1]
    assert [len(set(word_vertices(BOOK_OCTAGON, u))) for u in range(5)][-1] == 1 and len(set(word_vertices(BOOK_OCTAGON, 0))) == 8
    assert [hs(n) for n in (1, 2, 3)] == [[1, 1], [1, 0, 1], [1, 0, 0, 1]] and all(chi(hs(n)) == 1 + (-1)**n for n in range(1, 8))
    assert rn_minus(1, 2) == [3, 0] and rn_minus(2, 2) == [1, 2] and rn_minus(3, 2) == [1, 0, 2]
    assert all(chi(rn_minus(n, k)) == 1 + (-1)**(n - 1) * k for n in range(1, 6) for k in range(5))
    assert _near(flux((1, 0, 0), 0.3, (1, 0, 0)), 4 * PI, 1e-6) and _near(flux((1, 0, 0), 0.3, (-1, 0, 0)), 0, 1e-6)
    assert _near(flux((0, 0, 0), 3, (1, 0, 0)), 4 * PI, 1e-6)
    # §29：E332–E346
    F = [x + t, x * t]
    Fw = TF.pull(TF._form({(0,): y, (1,): x**2}), F, XY, [x, t])
    wN = TF._form({(0,): y, (1,): x**2})
    assert restrict(Fw, 1, t, 0) == {} and TF.same(restrict(Fw, 1, t, 1), TF.pull(wN, [x + 1, x], XY, [x]))
    d0, d1, K1, K2, eps = cone_ops()
    assert (K1 @ d0 == np.eye(3, dtype=int) - eps).all() and (d0 @ K1 + K2 @ d1 == np.eye(3, dtype=int)).all() and (d1 @ K2 == [[1]]).all()
    assert K_op({(0, 1): 3 * x}, 1) == {(0,): -3 * x} and K_op({(0,): x * t}, 1) == {}
    Xt = [x, t]
    fx = x**2 * t + t**2
    assert TF.same(K_op(TF.d(TF.fn(fx), Xt), 1), TF.fn(x**2 + 1))
    wm = TF._form({(0,): x * t, (1,): x + t**2})
    Kw = K_op(wm, 1)
    assert TF.same(Kw, TF.fn(x + sp.Rational(1, 3)))
    dw = TF.d(wm, Xt)
    assert TF.same(dw, {(0, 1): 1 - x}) and TF.same(K_op(dw, 1), {(0,): x - 1})
    assert TF.same(TF.add(TF.d(Kw, [x]), K_op(dw, 1)), {(0,): x}) and TF.same(TF.add(restrict(wm, 1, t, 1), restrict(wm, 1, t, 0), -1), {(0,): x})
    for Xs, a in [(XY, TF._form({(0, 2): x * t**2, (1,): y * t + x**2})), (XYZ, TF._form({(0, 3): y * t, (1, 2): z * t**2, (3,): x * y}))]:
        n = len(Xs)
        lhs = TF.add(TF.d(K_op(a, n), Xs), K_op(TF.d(a, Xs + [t]), n))
        assert TF.same(lhs, TF.add(restrict(a, n, t, 1), restrict(a, n, t, 0), -1)) and TF.same(K_op(a, n), K_iota(a, n))
    wcl = TF._form({(0,): 2 * x * y + y**2, (1,): x**2 + 2 * x * y})
    Pw = hP(wcl, XY)
    assert TF.same(Pw, TF.fn(x**2 * y + x * y**2)) and TF.same(TF.d(Pw, XY), wcl) and Pw[()].subs({x: 1, y: 2}) == 6 == P337((1, 2))
    assert hP(OM0, XY) == {} and TF.same(hP(TF.d(OM0, XY), XY), OM0)
    assert TF.same(hP(TF._form({(0,): y * z, (1,): x * z, (2,): x * y}), XYZ), TF.fn(x * y * z))
    bet = TF._form({(0, 2): y, (1, 2): x})
    Pb = hP(bet, XYZ)
    assert TF.same(Pb, TF._form({(2,): 2 * x * y / 3, (0,): -y * z / 3, (1,): -x * z / 3})) and TF.same(TF.d(Pb, XYZ), bet)
    assert TF.same(TF.add(Pb, {(2,): x * y}, -1), TF.d(TF.fn(-x * y * z / 3), XYZ))
    assert TF.same(hP({(0, 1, 2): sp.Integer(1)}, XYZ), TF.scale(sp.Rational(1, 3), OMEGA))
    ff = 3 + x**2 - x * y
    assert TF.same(hP(TF.d(TF.fn(ff), XY), XY), TF.fn(ff - 3)) and TF.same(hP(TF.d(TF.fn(ff), XY), XY, [1, 2]), TF.fn(ff - 2))
    for q in [(0, 1), (-1, 1), (2, -3), (-3, 0.01), (-3, -0.01), (1, 5)]:
        assert _near(Ptau(q), math.atan2(q[1], q[0]), 1e-7)
    assert [round(Ptau((-1, e)), 4) for e in (0.1, 0.01, -0.01, -0.1)] == [3.0419, 3.1316, -3.1316, -3.0419]
    cyl = TF.d(TF.fn(th + t * sp.sin(th)), [th, t])
    Kc = K_op(cyl, 1)
    assert TF.same(Kc, TF.fn(sp.sin(th))) and TF.same(TF.add(restrict(cyl, 1, t, 1), restrict(cyl, 1, t, 0), -1), TF.d(Kc, [th]))
    assert _near(g344(PI / 4), math.atan(0.5) - PI / 4, 1e-9) and _near(g344(0), 0) and _near(g344(PI / 2), 0)
    for a in (0.3, 1.2, 2.5, 4.0):
        assert _near(g344(a), (Theta344(a) - a + PI) % (2 * PI) - PI, 1e-8)
    assert _near((g344(PI / 4 + 1e-5) - g344(PI / 4 - 1e-5)) / 2e-5, dg344(PI / 4), 1e-6) and _near(dg344(PI / 4), -0.2)
    assert _near(dg344(0), -0.5) and _near(dg344(PI / 2), 1)
    for a in np.linspace(0, 6.28, 201):
        assert rho_U(a) == 0 or g_U(a) == 1 and (rho_V(a) == 0 or g_V(a) == 1)
        assert _near(rho_U(a) * g_U(a) + rho_V(a) * g_V(a), 1, 1e-12)
    assert _near(flow_K((1, 0)), 0.5 + math.sin(2) / 4, 1e-9) and round(flow_K((1, 0)), 4) == 0.7273
    Fl = [x * sp.cos(t) - y * sp.sin(t), x * sp.sin(t) + y * sp.cos(t)]
    Phi = TF.pull({(1,): x}, Fl, XY, [x, y, t])
    assert TF.same(K_op(Phi, 2), TF.fn(sp.integrate((x * sp.cos(t) - y * sp.sin(t))**2, (t, 0, 1))))
    print("tu_ch7：§24–§29 的數學全部驗證通過")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
