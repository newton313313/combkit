# 由 combkit/tools/sync_from_freed_cs.py 從 freed_cs 專案的 codes/utils/cs_core.py 複製；請改 freed_cs 那份再同步。
r"""
cs_core.py —— freed_cs 的數學模組（SU(2) Chern–Simons 的小計算；依據 Freed 1992 與 ref\ai\freed_reader.md 的 E01–E28）

（相對路徑以 C:\mypython\manim\projects\freed_cs\codes\ 為基準。）場景裡記作 CS：

    from utils import cs_core as CS
    S = CS.screen_numbers()                    畫面上會出現的數字（全部由下面的函式算出）
    CS.E[0..2]                                 su(2) 基底 e_a = iσ_a；[e_a, e_b] = −2ε_abc e_c
    CS.inner(a, b, k)                          (6.2) ⟨a⊗b⟩ = −k/(8π²) Tr(ab)；⟨e_a, e_b⟩ = k/(4π²) δ_ab
    CS.hedgehog_degree(n)                      刺蝟映射 g = cos f + i sin f x̂·σ、f = nπ(1−r) 的 (1/24π²)∫Tr(g⁻¹dg)³ = −n
    CS.path_action(t, k, deg)                  A_t = t g⁻¹dg 的作用量 k(3t² − 2t³)·deg
    CS.cs_density(Afun, x)                     Tr(A∧dA + ⅔A∧A∧A) 在 x 的 dx∧dy∧dz 係數（有限差分）
    CS.conj_angle(h)                           SU(2) 共軛類參數 ϑ = arccos(½ tr h) ∈ [0, π]
    CS.holonomy(Afun, n)                       圓 [0,1] 上 g' = −A g 的和樂 h = P exp(−∫A)（RK4）
    CS.dim_closed / dim_based / dim_boundary   (3.9)、(4.43)、(4.44) 的維數公式
    CS.pillow_point(u, v)                      環面模空間 T×T/W 的商：(u, v) ~ (−u, −v)（枕頭）

慣例（與讀本 §2.0 相同）：矩陣群 θ = g⁻¹dg、F = dA + A∧A、規範變換 A ↦ g⁻¹Ag + g⁻¹dg；
作用量 S = −k/(8π²)∫Tr(A dA + ⅔A³)（(6.3)，原文 Ω³ 為 Ω¹ 之誤）；ℝ³ 定向 dx∧dy∧dz；和樂 h = P exp(−∫A)。
檔尾自我測試：python utils/cs_core.py（在 codes\ 裡，約 5 秒）。
"""
import math
import sys

import numpy as np

PI = math.pi
I2 = np.eye(2, dtype=complex)
SIGMA = [np.array([[0, 1], [1, 0]], dtype=complex),
         np.array([[0, -1j], [1j, 0]], dtype=complex),
         np.array([[1, 0], [0, -1]], dtype=complex)]
E = [1j * s for s in SIGMA]                       # su(2) 基底 e_a = iσ_a（反厄米、跡為 0）
EPS = np.zeros((3, 3, 3))
for _a, _b, _c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    EPS[_a, _b, _c], EPS[_b, _a, _c] = 1.0, -1.0


# ============================================================================= su(2) 與 SU(2)
def bracket(a, b):
    return a @ b - b @ a


def inner(a, b, k=1.0):
    """(6.2)：⟨a⊗b⟩ = −k/(8π²) Tr(ab)（k > 0 時在 su(2) 上正定）。"""
    return float(np.real(-k / (8 * PI ** 2) * np.trace(a @ b)))


def su2(x):
    """3 維係數 → su(2) 矩陣 Σ x_a e_a。"""
    return x[0] * E[0] + x[1] * E[1] + x[2] * E[2]


def coeffs(a):
    """su(2) 矩陣 → 係數（Tr(e_a e_b) = −2δ_ab）。"""
    return np.array([-np.real(np.trace(a @ e)) / 2 for e in E])


def exp_su2(x):
    """exp(Σ x_a e_a) = cos|x| + sin|x| x̂·(iσ)。"""
    x = np.asarray(x, float)
    r = np.linalg.norm(x)
    if r < 1e-15:
        return I2.copy()
    return math.cos(r) * I2 + math.sin(r) / r * su2(x)


def random_su2(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    return q[0] * I2 + su2(q[1:])


def conj_angle(h):
    """SU(2) 元素的共軛類：h ~ diag(e^{iϑ}, e^{−iϑ})，ϑ = arccos(½ tr h) ∈ [0, π]。"""
    return math.acos(max(-1.0, min(1.0, float(np.real(np.trace(h))) / 2)))


def Ad(g):
    """Ad_g 在基底 e_a 下的 3×3 矩陣：X ↦ g X g⁻¹。"""
    gi = np.linalg.inv(g)
    return np.column_stack([coeffs(g @ e @ gi) for e in E])


def sphere_to_su2(q):
    """S³ ⊂ ℝ⁴ → SU(2)：(x0, x1, x2, x3) ↦ x0 + i(x1σ1 + x2σ2 + x3σ3)（讀本 E03 的定向）。"""
    return q[0] * I2 + su2(q[1:])


def su2_to_sphere(g):
    return np.array([np.real(g[0, 0]), *coeffs(g - np.real(g[0, 0]) * I2)])


# ============================================================================= 微分形式（ℝ³ 上、矩陣值、在一點用有限差分）
def wedge12_top(a, b):
    """1-形式 a（a[i] 為 dx^i 的係數）∧ 2-形式 b（b[i][j] 為 dx^i∧dx^j 的反對稱係數）的 dx∧dy∧dz 係數；矩陣次序 a 在前。"""
    return a[0] @ b[1][2] - a[1] @ b[0][2] + a[2] @ b[0][1]


def wedge11(a, b):
    """兩個矩陣值 1-形式的楔積 a∧b（2-形式，反對稱係數）。"""
    return [[a[i] @ b[j] - a[j] @ b[i] for j in range(3)] for i in range(3)]


def jac(Afun, x, h=1e-5):
    """∂_j A_i 在 x 的中心差分：回傳 D[i][j]。"""
    x = np.asarray(x, float)
    D = [[None] * 3 for _ in range(3)]
    for j in range(3):
        dx = np.zeros(3)
        dx[j] = h
        Ap, Am = Afun(x + dx), Afun(x - dx)
        for i in range(3):
            D[i][j] = (Ap[i] - Am[i]) / (2 * h)
    return D


def d1(Afun, x, h=1e-5):
    """1-形式的外微分 (dA)_ij = ∂_i A_j − ∂_j A_i。"""
    D = jac(Afun, x, h)
    return [[D[j][i] - D[i][j] for j in range(3)] for i in range(3)]


def curvature(Afun, x, h=1e-5):
    """F = dA + A∧A。"""
    A = Afun(np.asarray(x, float))
    dA, AA = d1(Afun, x, h), wedge11(A, A)
    return [[dA[i][j] + AA[i][j] for j in range(3)] for i in range(3)]


def tr3(A):
    """Tr(A∧A∧A) 的 dx∧dy∧dz 係數 = 3 Tr(A_1 [A_2, A_3])。"""
    return float(np.real(3 * np.trace(A[0] @ bracket(A[1], A[2]))))


def cs_density(Afun, x, h=1e-5):
    """Tr(A∧dA + ⅔ A∧A∧A) 的 dx∧dy∧dz 係數；作用量密度 = −k/(8π²) × 這個值。"""
    A = Afun(np.asarray(x, float))
    return float(np.real(np.trace(wedge12_top(A, d1(Afun, x, h))))) + 2.0 / 3.0 * tr3(A)


def alpha_126(A, dA, k=1.0):
    """直接照 (1.26)：α = ⟨Θ∧Ω⟩ − ⅙⟨Θ∧[Θ∧Θ]⟩，[Θ∧Θ] = 2Θ∧Θ（矩陣群），Ω = dA + ½[A∧A]。回傳 dx∧dy∧dz 係數。"""
    AA = wedge11(A, A)
    br = [[2 * AA[i][j] for j in range(3)] for i in range(3)]                 # [A∧A]
    Om = [[dA[i][j] + 0.5 * br[i][j] for j in range(3)] for i in range(3)]
    c = -k / (8 * PI ** 2)
    return float(np.real(c * np.trace(wedge12_top(A, Om)) - c / 6 * np.trace(wedge12_top(A, br))))


def mc_form(gfun, x, h=1e-5):
    """θ = g⁻¹dg 的係數 L_i = g⁻¹ ∂_i g。"""
    x = np.asarray(x, float)
    g = gfun(x)
    gi = np.linalg.inv(g)
    out = []
    for i in range(3):
        dx = np.zeros(3)
        dx[i] = h
        out.append(gi @ (gfun(x + dx) - gfun(x - dx)) / (2 * h))
    return out


def gauge(Afun, gfun):
    """A^g = g⁻¹ A g + g⁻¹ dg（回傳新的 Afun）。"""
    def Ag(x):
        g = gfun(x)
        gi = np.linalg.inv(g)
        L = mc_form(gfun, x)
        return [gi @ a @ g + l for a, l in zip(Afun(x), L)]
    return Ag


# ============================================================================= 刺蝟映射、捲繞數與作用量
def hedgehog(f):
    """g(x) = cos f(r) + i sin f(r) x̂·σ（f 為徑向函數）。"""
    def g(x):
        r = float(np.linalg.norm(x))
        if r < 1e-14:
            return math.cos(f(0.0)) * I2
        return math.cos(f(r)) * I2 + math.sin(f(r)) / r * su2(x)
    return g


def winding_density(gfun, x, h=1e-5):
    """(1/24π²) Tr(θ∧θ∧θ) 的 dx∧dy∧dz 係數；積分 = 映射度（號誌依 ℝ³ 定向 dx∧dy∧dz）。"""
    return tr3(mc_form(gfun, x, h)) / (24 * PI ** 2)


def radial_integral(dens, R, direction=(0.36, 0.48, 0.8), n=160):
    """球對稱密度在半徑 R 的球上積分：∫ 4πr² ρ(r·d̂) dr（Gauss–Legendre）。"""
    d = np.asarray(direction, float)
    d /= np.linalg.norm(d)
    xs, ws = np.polynomial.legendre.leggauss(n)
    rs, ws = 0.5 * R * (xs + 1), 0.5 * R * ws
    return float(sum(w * 4 * PI * r * r * dens(r * d) for r, w in zip(rs, ws)))


def hedgehog_f(n, R=1.0, f0=None, f1=0.0):
    """徑向角函數：f 從 f0（中心，預設 nπ）線性變到 f1（r = R）。"""
    f0 = n * PI if f0 is None else f0
    return lambda r: f0 + (f1 - f0) * min(r / R, 1.0)


def hedgehog_degree(n, R=1.0, direction=(0.36, 0.48, 0.8)):
    """E06：f = nπ(1 − r/R) 的 (1/24π²)∫Tr θ³；理論值 −n（dx∧dy∧dz 定向）。"""
    g = hedgehog(hedgehog_f(n, R))
    return radial_integral(lambda x: winding_density(g, x), R, direction)


def hedgehog_degree_analytic(f0, f1):
    """徑向公式：(1/24π²)∫Tr θ³ = (2/π)∫ sin²f df（f 由 f0 到 f1）= (1/π)[f − sin f cos f]_{f0}^{f1}。"""
    F = lambda f: f - math.sin(f) * math.cos(f)
    return (F(f1) - F(f0)) / PI


def filling_degree(f_center, f_boundary=PI / 2, R=0.5):
    """E08：半徑 R 的球、邊界值 g|S² = cos f_b + i sin f_b x̂·σ；兩種填法的 (1/24π²)∫Tr θ³。"""
    g = hedgehog(hedgehog_f(0, R, f0=f_center, f1=f_boundary))
    return radial_integral(lambda x: winding_density(g, x), R)


def path_action(t, k=1.0, deg=1):
    """E07：A_t = t g⁻¹dg 的作用量 S(A_t) = k(3t² − 2t³)·deg（F_t = (t² − t)θ∧θ；t = 0、1 兩端都平坦）。"""
    return k * (3 * t ** 2 - 2 * t ** 3) * deg


def path_action_slope(t, k=1.0, deg=1):
    """dS/dt = 6k t(1−t)·deg = 2∫⟨F_t∧Ȧ_t⟩（(3.2)）。"""
    return 6 * k * t * (1 - t) * deg


def path_action_numeric(t, k=1.0, n=1):
    """直接數值積分 −k/(8π²)∫Tr(A dA + ⅔A³)，A_t = t g⁻¹dg（刺蝟 n）。用 Tr(A dA + ⅔A³) = (−t² + ⅔t³) Tr θ³ 在射線上抽查。"""
    g = hedgehog(hedgehog_f(n))
    dens = lambda x: tr3(mc_form(g, x)) * (-t ** 2 + 2.0 / 3.0 * t ** 3)
    return -k / (8 * PI ** 2) * radial_integral(dens, 1.0)


# ============================================================================= T³ 上的兩個例子（E09、E10）與變分 (3.2)
def helical_A(lam):
    """E09：A = λ e_3 (cos 2πz dx + sin 2πz dy)（阿貝爾，A∧A = 0）。"""
    return lambda x: [lam * math.cos(2 * PI * x[2]) * E[2], lam * math.sin(2 * PI * x[2]) * E[2], 0 * I2]


def helical_action(lam, k=1.0):
    """S = −kλ²/(2π)（mod 1）。"""
    return -k * lam ** 2 / (2 * PI)


def constant_A(lam):
    """E10：A = λ(e_1 dx + e_2 dy + e_3 dz)（dA = 0，F = A∧A）。"""
    return lambda x: [lam * E[0], lam * E[1], lam * E[2]]


def constant_action(lam, k=1.0):
    """S = −kλ³/π²；唯一臨界點 λ = 0（也是唯一平坦者）。"""
    return -k * lam ** 3 / PI ** 2


def torus_action_numeric(Afun, k=1.0, nz=64):
    """T³ = (ℝ/ℤ)³ 上的作用量：密度只依賴 z 時對 z 取中點和（其他兩個方向長度 1）。"""
    zs = (np.arange(nz) + 0.5) / nz
    return float(-k / (8 * PI ** 2) * np.mean([cs_density(Afun, np.array([0.1, 0.2, z])) for z in zs]))


def variation_numeric(Afun, dAfun, k=1.0, nz=64):
    """(3.2) 右邊：2∫⟨F∧Ȧ⟩ = 2·(−k/8π²)∫Tr(F∧Ȧ)。"""
    vals = []
    for z in (np.arange(nz) + 0.5) / nz:
        x = np.array([0.1, 0.2, z])
        F, Ad_ = curvature(Afun, x), dAfun(x)
        vals.append(np.real(np.trace(F[0][1] @ Ad_[2] - F[0][2] @ Ad_[1] + F[1][2] @ Ad_[0])))
    return float(2 * (-k / (8 * PI ** 2)) * np.mean(vals))


# ============================================================================= 柱面 [0,1] × T² 上的阿貝爾路徑（C06、C07）
def cylinder_action(u, v, k=1.0, n=2000):
    """η_t = 2π e_3 (u(t) dx + v(t) dy) 在時間規範下：S = −∫dt∫⟨η∧η̇⟩ = −k∫(u v̇ − v u̇) dt（(3.21)）。"""
    ts = np.linspace(0, 1, n + 1)
    U, V = np.array([u(t) for t in ts]), np.array([v(t) for t in ts])
    dU, dV = np.gradient(U, ts), np.gradient(V, ts)
    return float(-k * np.trapz(U * dV - V * dU, ts))


def cylinder_gauge_shift(v0, v1, n_wind, k=1.0):
    """換截面 g = exp(2πn x e_3)：作用量的改變 = 邊界項 ∫_∂⟨Ad a∧φ_g⟩ = −kn(v1 − v0)（(2.11)，W 項為 0）。"""
    return -k * n_wind * (v1 - v0)


# ============================================================================= 圓上的聯絡與和樂（C09、C10）
def holonomy(Afun, n=2000):
    """圓 S¹ = [0,1]/0~1 上 A = a(s) ds：水平截面 g' = −a g，h = g(1) = P exp(−∫a)（RK4，n 步）。"""
    g, h = I2.copy(), 1.0 / n
    for j in range(n):
        s = j * h
        k1 = -Afun(s) @ g
        k2 = -Afun(s + h / 2) @ (g + h / 2 * k1)
        k3 = -Afun(s + h / 2) @ (g + h / 2 * k2)
        k4 = -Afun(s + h) @ (g + h * k3)
        g = g + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return g


def holonomy_variation(X, zeta0, dA, k=1.0, eps=1e-5, n=2000):
    """E15（引理 4.18(iv)，(4.21)）：左邊 ⟨ζ0, h⁻¹δh⟩，右邊 −∫⟨ζ(s), Ȧ(s)⟩，ζ(s) = e^{−sX} ζ0 e^{sX}。"""
    hp = holonomy(lambda s: X + eps * dA(s), n)
    hm = holonomy(lambda s: X - eps * dA(s), n)
    h0 = holonomy(lambda s: X, n)
    lhs = inner(zeta0, np.linalg.inv(h0) @ (hp - hm) / (2 * eps), k)
    xs, ws = np.polynomial.legendre.leggauss(40)
    ss, ws = 0.5 * (xs + 1), 0.5 * ws
    xv = coeffs(X)
    rhs = 0.0
    for s, w in zip(ss, ws):
        z = exp_su2(-s * xv) @ zeta0 @ exp_su2(s * xv)
        rhs -= w * inner(z, dA(s), k)
    return lhs, rhs


def basepoint_derivative(h, bdot, eps=1e-6):
    """E14（(4.19)）：h⁻¹ d/dt (g_t⁻¹ h g_t)|₀，g_t = exp(t ḃ)；回傳 (數值, (1 − Ad_{h⁻¹}) ḃ)。"""
    gp, gm = exp_su2(eps * coeffs(bdot)), exp_su2(-eps * coeffs(bdot))
    num = np.linalg.inv(h) @ (np.linalg.inv(gp) @ h @ gp - np.linalg.inv(gm) @ h @ gm) / (2 * eps)
    hi = np.linalg.inv(h)
    return num, bdot - hi @ bdot @ h


def rank_one_minus_Ad(h, tol=1e-9):
    """rank(1 − Ad_{h⁻¹})：一般 h 為 2，h = ±1 為 0（像空間 = 共軛類的切空間）。"""
    M = np.eye(3) - Ad(np.linalg.inv(h))
    return int(np.sum(np.linalg.svd(M, compute_uv=False) > tol))


def cutoff_integral(rho, n=4000):
    """E16：∫₀¹ ρ'(ρ² − ρ) ds = −1/6（與 ρ 的形狀無關，只要 ρ(0) = 0、ρ(1) = 1）。"""
    s = np.linspace(0, 1, n + 1)
    r = np.array([rho(x) for x in s])
    return float(np.trapz(np.gradient(r, s) * (r ** 2 - r), s))


def time_gauge(xi, T=3.0, n=3000):
    """E17（引理 1.21）：∂_t g = −ξ_t g、g_0 = 1；回傳 (ts, gs)。g⁻¹ξg + g⁻¹∂_t g = 0（dt 分量被梳掉）。"""
    ts = np.linspace(0, T, n + 1)
    g, h, out = I2.copy(), T / n, [I2.copy()]
    for j in range(n):
        t = ts[j]
        k1 = -xi(t) @ g
        k2 = -xi(t + h / 2) @ (g + h / 2 * k1)
        k3 = -xi(t + h / 2) @ (g + h / 2 * k2)
        k4 = -xi(t + h) @ (g + h * k3)
        g = g + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out.append(g)
    return ts, out


# ============================================================================= 模空間的維數（(3.9)、(4.43)、(4.44)；G = SU(2)，dim G = 3）
def dim_closed(chi, dimZ_eta, dimG=3):
    """(3.9)：閉曲面 dim M_Y = −dim G·χ(Y) + 2 dim Z_η。"""
    return -dimG * chi + 2 * dimZ_eta


def dim_based(chi, dimZ_eta, dimG=3):
    """(4.43)：帶邊界、帶基點 dim M' = −dim G·χ(Y) + dim Z_η。"""
    return -dimG * chi + dimZ_eta


def dim_boundary(chi, dimZ_h, dimZ_eta, dimG=3):
    """(4.44)：dim M_{Y; h̄} = −dim G·χ(Y) − Σ dim Z_{h_i} + 2 dim Z_η。"""
    return -dimG * chi - sum(dimZ_h) + 2 * dimZ_eta


def dim_boundary_closed_form(chi, dimZ_h, dimZ_eta, dimG=3):
    """(4.44) 第二式：−dim G·χ(Ȳ) + Σ (dim G − dim Z_{h_i}) + 2 dim Z_η，χ(Ȳ) = χ(Y) + 洞數。"""
    return -dimG * (chi + len(dimZ_h)) + sum(dimG - z for z in dimZ_h) + 2 * dimZ_eta


SURFACES = [   # (名稱, χ(Y), 邊界和樂的 dim Z_h, dim Z_η)；E23 的表
    ("褲子", -1, (1, 1, 1), 0),
    ("4 洞球", -2, (1, 1, 1, 1), 0),
    ("1 洞環面", -1, (1,), 0),
    ("圓盤（h = 1）", 1, (3,), 3),
    ("環帶", 0, (1, 1), 1),
]
CLOSED = [     # (名稱, χ, dim Z_η)；E18 的表
    ("球面 S²", 2, 3),
    ("環面 T²", 0, 1),
    ("虧格 2", -2, 0),
    ("虧格 3", -4, 0),
]


# ============================================================================= 環面與枕頭（C13）
def pillow_point(u, v):
    """(u, v) ∈ (ℝ/ℤ)² 在 W = ℤ/2（(u,v) ↦ (−u,−v)）下的代表：u ∈ [0, ½]；u = 0 或 ½ 的邊上再把 v 折到 [0, ½]。"""
    u, v = u % 1.0, v % 1.0
    if u > 0.5:
        u, v = 1.0 - u, (1.0 - v) % 1.0
    if (abs(u) < 1e-12 or abs(u - 0.5) < 1e-12) and v > 0.5:
        v = 1.0 - v
    return u, v


PILLOW_CORNERS = [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5), (0.5, 0.5)]    # 和樂 (±1, ±1)：W 的四個固定點


def torus_holonomies(u, v):
    """η_{u,v} = 2π e_3 (u dx + v dy) 沿 x、y 兩個圈的和樂 = (exp(−2πu e_3), exp(−2πv e_3))。"""
    return exp_su2([0, 0, -2 * PI * u]), exp_su2([0, 0, -2 * PI * v])


def torus_omega(k=1.0):
    """E20（(3.18)）：ω(∂_u, ∂_v) = −2∫⟨2πe_3 dx ∧ 2πe_3 dy⟩ = −2k。"""
    return -2 * inner(2 * PI * E[2], 2 * PI * E[2], k)


def loop_phase(area, k=1.0):
    """E21：(u,v) 平面上有號面積 𝒜 的閉迴路，CS 線叢的和樂 e^{2πi∫ω} = exp(−4πik𝒜)；回傳相位（弧度）。"""
    return -4 * PI * k * area


def loop_phase_numeric(radius=0.2, k=1.0, n=4000):
    """沿圓迴路積分聯絡 θ = 2πik(u dv − v du)，和樂 = exp(−∮θ)；回傳相位。"""
    s = np.linspace(0, 2 * PI, n + 1)
    u, v = 0.25 + radius * np.cos(s), 0.25 + radius * np.sin(s)
    du, dv = np.gradient(u, s), np.gradient(v, s)
    return float(-2 * PI * k * np.trapz(u * dv - v * du, s))


# ============================================================================= 矩映射恆等式（E22，64×64 環面網格、譜微分）
def _spec_d(f, axis, n):
    kk = np.fft.fftfreq(n, d=1.0 / n) * 2 * PI
    shape = [1, 1, 1]
    shape[axis] = n
    return np.real(np.fft.ifft(1j * kk.reshape(shape) * np.fft.fft(f, axis=axis), axis=axis))


def _smooth_field(rng, n, modes=3):
    x = np.arange(n) / n
    X, Y = np.meshgrid(x, x, indexing="ij")
    out = np.zeros((n, n, 3))
    for a in range(3):
        for p in range(-modes, modes + 1):
            for q in range(-modes, modes + 1):
                c, ph = rng.normal() / (1 + p * p + q * q), rng.uniform(0, 2 * PI)
                out[:, :, a] += c * np.cos(2 * PI * (p * X + q * Y) + ph)
    return out


def moment_map_identity(seed=7, n=64, k=1.0):
    """ω(d_η ξ, η̇) 與 dμ_ξ(η̇) = 2∫⟨(d_η η̇)_{xy}, ξ⟩（(3.18)(3.19)）；su(2) 用 3 維係數，[x, y] = −2 x×y。"""
    rng = np.random.default_rng(seed)
    ex, ey, xi, dx_, dy_ = (_smooth_field(rng, n) for _ in range(5))
    br = lambda a, b: -2 * np.cross(a, b)
    ip = lambda a, b: k / (4 * PI ** 2) * np.sum(a * b, axis=-1)
    D = lambda f, ax: _spec_d(f, ax, n)
    dxi = (D(xi, 0) + br(ex, xi), D(xi, 1) + br(ey, xi))                      # d_η ξ
    omega = -2 * np.mean(ip(dxi[0], dy_) - ip(dxi[1], dx_))                    # −2∫⟨a∧b⟩
    curv = D(dy_, 0) - D(dx_, 1) + br(ex, dy_) + br(dx_, ey)                   # (d_η η̇)_{xy}
    dmu = 2 * np.mean(ip(curv, xi))
    return float(omega), float(dmu)


# ============================================================================= 帶邊界曲面（C12）
def pants_range(t1, t2):
    """E24（背景補充）：h1、h2 共軛角固定，ϑ(h1 h2) 的範圍 [|ϑ1 − ϑ2|, min(ϑ1 + ϑ2, 2π − ϑ1 − ϑ2)]。"""
    return abs(t1 - t2), min(t1 + t2, 2 * PI - t1 - t2)


def pants_sample(t1, t2, n=20000, seed=3):
    rng = np.random.default_rng(seed)
    h1 = exp_su2([0, 0, t1])
    vals = []
    for _ in range(n):
        u = random_su2(rng)
        vals.append(conj_angle(h1 @ u @ exp_su2([0, 0, t2]) @ np.linalg.inv(u)))
    return min(vals), max(vals)


def fricke(A, B):
    """E25（背景補充）：tr[A,B] 與 x² + y² + z² − xyz − 2（x = tr A、y = tr B、z = tr AB）。"""
    x, y, z = (float(np.real(np.trace(M))) for M in (A, B, A @ B))
    lhs = float(np.real(np.trace(A @ B @ np.linalg.inv(A) @ np.linalg.inv(B))))
    return lhs, x * x + y * y + z * z - x * y * z - 2


def fricke_level(theta):
    """1 洞環面、邊界和樂角 ϑ：x² + y² + z² − xyz − 2 = 2cos ϑ；ϑ → 0 時是 Cayley 三次曲面（4 個奇點 = 枕頭 4 角）。"""
    return 2 * math.cos(theta) + 2


def loop_curvature(k=1.0):
    """E27（附錄 A (A.15)）：γ(s) = exp(2πs e_3)、ξ1 = e_1、ξ2 = e_2：τ = −∫⟨[ξ1, ξ2]∧φ⟩ = k/π。"""
    return -inner(bracket(E[0], E[1]), 2 * PI * E[2], k)


def lens_cs_set(p):
    """（背景補充，號誌依定向約定）L(p,1) 的可約平坦聯絡 ρ_n（n = 0..⌊p/2⌋）的 CS 值集合 {n²/p mod 1} = {−n²/p mod 1}。"""
    a = sorted({(n * n / p) % 1.0 for n in range(p // 2 + 1)})
    b = sorted({(-n * n / p) % 1.0 for n in range(p // 2 + 1)})
    return a, b


# ============================================================================= 畫面上的數字
def screen_numbers():
    S = {}
    S["e_inner"] = inner(E[0], E[0], 1.0)                                  # k/(4π²) = 0.02533
    S["tr_theta3_id"] = tr3(E)                                              # 12
    S["vol_S3"] = 2 * PI ** 2
    S["int_tr_theta3"] = S["tr_theta3_id"] * S["vol_S3"]                    # 24π²
    S["deg_n1"] = hedgehog_degree(1)
    S["deg_n2"] = hedgehog_degree(2)
    S["fill_a"] = filling_degree(PI)                                        # f: π → π/2：−0.5
    S["fill_b"] = filling_degree(0.0)                                       # f: 0 → π/2：+0.5
    S["path_half"] = path_action(0.5, 1, -1)                                # −k/2
    S["path_one"] = path_action(1.0, 1, -1)                                 # −k
    S["helical_l1"] = helical_action(1.0)                                   # −0.159155
    S["helical_l1_mod1"] = helical_action(1.0) % 1.0                        # 0.840845
    S["const_l03"] = constant_action(0.3)                                   # −0.0027357
    S["omega_torus"] = torus_omega(1.0)                                     # −2
    S["loop_phase_k3"] = loop_phase(PI * 0.2 ** 2, 3)                       # −4.737
    S["tau_loop"] = loop_curvature(1.0)                                     # 1/π = 0.3183
    S["cutoff"] = cutoff_integral(lambda s: 3 * s * s - 2 * s ** 3)         # −1/6
    S["holvar"] = holonomy_variation(0.9 * E[2], E[2], lambda s: math.cos(2 * PI * s) * E[0] + math.sin(3 * s) * E[1] + s * E[2])
    S["pants"] = pants_range(0.9, 2.0)                                      # (1.1, 2.9)
    S["dims_closed"] = [(nm, chi, dim_closed(chi, z)) for nm, chi, z in CLOSED]
    S["dims_boundary"] = [(nm, chi, dim_based(chi, ze), dim_boundary(chi, zh, ze)) for nm, chi, zh, ze in SURFACES]
    return S


# ============================================================================= 自我測試
def check():
    rng = np.random.default_rng(11)
    # E01：su(2) 括號與 level 內積
    for a in range(3):
        for b in range(3):
            assert np.allclose(bracket(E[a], E[b]), sum(-2 * EPS[a, b, c] * E[c] for c in range(3)))
            assert abs(inner(E[a], E[b], 2.0) - (2.0 / (4 * PI ** 2) if a == b else 0.0)) < 1e-15
    assert abs(inner(E[0], E[0]) - 0.025330295910584444) < 1e-15
    # E02：Maurer–Cartan dθ + θ∧θ = 0（Euler 角）
    gE = lambda x: exp_su2([0, 0, x[0]]) @ exp_su2([0, x[1], 0]) @ exp_su2([0, 0, x[2]])
    x0 = np.array([0.3, 1.1, -0.7])
    th = lambda x: mc_form(gE, x, 1e-5)
    dth, L = d1(th, x0, 1e-4), th(x0)
    res = max(np.abs(dth[i][j] + L[i] @ L[j] - L[j] @ L[i]).max() for i in range(3) for j in range(3))
    assert res < 1e-6, res
    # E03：Tr θ³(e1, e2, e3) = 12，∫_{SU(2)} = 24π²
    assert abs(tr3(E) - 12.0) < 1e-12
    # E04：(1.26) 與 (6.3) 一致（線性的 A，在原點比較）
    A0 = [su2(rng.normal(size=3)) for _ in range(3)]
    B = [[su2(rng.normal(size=3)) for _ in range(3)] for _ in range(3)]
    Alin = lambda x: [A0[i] + sum(B[i][j] * x[j] for j in range(3)) for i in range(3)]
    dA = d1(Alin, np.zeros(3))
    lhs = alpha_126(A0, dA, 1.0)
    rhs = -1.0 / (8 * PI ** 2) * cs_density(Alin, np.zeros(3))
    assert abs(lhs - rhs) < 1e-9 * max(1.0, abs(lhs)), (lhs, rhs)
    # E05：規範變換 F ↦ g⁻¹ F g
    cA = rng.normal(size=(3, 3, 3))
    Atrig = lambda x: [su2([cA[i, a, 0] * math.sin(x[0] + cA[i, a, 1] * x[1]) + cA[i, a, 2] * math.cos(x[2]) for a in range(3)])
                       for i in range(3)]
    gtrig = lambda x: exp_su2([math.sin(x[0] + x[1]), 0.5 * math.cos(x[2]), x[0] * x[1] - 0.3 * x[2]])
    xp = np.array([0.2, -0.4, 0.7])
    Fg = curvature(gauge(Atrig, gtrig), xp, 1e-4)
    F = curvature(Atrig, xp, 1e-4)
    g = gtrig(xp)
    err = np.abs(Fg[0][1] - np.linalg.inv(g) @ F[0][1] @ g).max()
    assert err < 1e-6 and np.abs(F[0][1]).max() > 0.5, err
    # E06：刺蝟的映射度 −n；徑向公式；兩個方向（球對稱）
    d1v, d2v = hedgehog_degree(1), hedgehog_degree(2)
    assert abs(d1v + 1) < 1e-6 and abs(d2v + 2) < 1e-6, (d1v, d2v)
    assert abs(hedgehog_degree(1, direction=(1.0, -0.2, 0.1)) - d1v) < 1e-8
    assert abs(hedgehog_degree_analytic(PI, 0.0) + 1) < 1e-12
    # E07：A_t = t g⁻¹dg 的作用量 k(3t² − 2t³)·deg（deg = −1）
    for t in (0.25, 0.5, 1.0):
        assert abs(path_action_numeric(t, 1.0, 1) - path_action(t, 1.0, -1)) < 1e-6
    x1 = np.array([0.2, 0.15, -0.3])
    gh = hedgehog(hedgehog_f(1))
    At = lambda x: [0.4 * l for l in mc_form(gh, x)]
    th_ = mc_form(gh, x1)
    assert abs(cs_density(At, x1, 1e-4) - (-0.16 + 2 / 3 * 0.064) * tr3(th_)) < 1e-5 * abs(tr3(th_))
    # E08：同一個邊界、兩種填法，差一個整數
    fa, fb = filling_degree(PI), filling_degree(0.0)
    assert abs(fa + 0.5) < 1e-6 and abs(fb - 0.5) < 1e-6 and abs((fb - fa) - round(fb - fa)) < 1e-6
    # E09、E10：T³ 上的作用量與變分 (3.2)
    assert abs(torus_action_numeric(helical_A(1.0)) - helical_action(1.0)) < 1e-7
    assert abs(helical_action(1.0) + 0.15915494309189535) < 1e-14
    assert abs(torus_action_numeric(constant_A(0.3), nz=4) - constant_action(0.3)) < 1e-10
    assert abs(constant_action(0.3) + 0.0027356719) < 1e-9
    v_num = variation_numeric(constant_A(0.3), lambda x: [E[0], E[1], E[2]], nz=4)
    assert abs(v_num - (-3 * 0.09 / PI ** 2)) < 1e-9
    v_hel = variation_numeric(helical_A(0.7), lambda x: [math.cos(2 * PI * x[2]) * E[2], math.sin(2 * PI * x[2]) * E[2], 0 * I2])
    assert abs(v_hel - (-0.7 / PI)) < 1e-6
    # 柱面：換截面的改變 = 邊界項
    u, v = (lambda t: 0.1 + 0.3 * t), (lambda t: 0.2 + 0.25 * t * t)
    s0, s1 = cylinder_action(u, v), cylinder_action(lambda t: u(t) + 1, v)
    assert abs((s1 - s0) - cylinder_gauge_shift(v(0), v(1), 1)) < 1e-6
    # E13、E14：共軛類與基點導數
    for t, rk in ((0.0, 0), (0.7, 2), (PI, 0)):
        assert rank_one_minus_Ad(exp_su2([0, 0, t])) == rk
    h = random_su2(rng)
    u_ = random_su2(rng)
    assert abs(conj_angle(u_ @ h @ np.linalg.inv(u_)) - conj_angle(h)) < 1e-12
    num, form = basepoint_derivative(h, su2(rng.normal(size=3)))
    assert np.abs(num - form).max() < 1e-8
    # E15：(4.21)
    lhs, rhs = S_hv = holonomy_variation(0.9 * E[2], E[2], lambda s: math.cos(2 * PI * s) * E[0] + math.sin(3 * s) * E[1] + s * E[2])
    assert abs(lhs - rhs) < 1e-9 and abs(rhs + 1 / (8 * PI ** 2)) < 1e-9, S_hv
    # E16：截斷函數
    for rho in ((lambda s: 3 * s * s - 2 * s ** 3), (lambda s: math.sin(PI * s / 2) ** 2), (lambda s: s ** 5)):
        assert abs(cutoff_integral(rho) + 1 / 6) < 1e-6
    # E17：時間規範
    ts, gs = time_gauge(lambda t: math.cos(t) * E[0] + math.sin(t) * E[1])
    assert max(np.abs(G.conj().T @ G - I2).max() for G in gs) < 1e-9 and abs(np.linalg.det(gs[-1]) - 1) < 1e-9
    # E18、E23：維數
    assert [d for _, _, d in screen_numbers_dims_closed()] == [0, 2, 6, 12]
    for nm, chi, zh, ze in SURFACES:
        assert dim_boundary(chi, zh, ze) == dim_boundary_closed_form(chi, zh, ze)
    assert [dim_boundary(c, zh, ze) for _, c, zh, ze in SURFACES] == [0, 2, 2, 0, 0]
    assert [dim_based(c, ze) for _, c, _, ze in SURFACES[:3]] == [3, 6, 3]
    # E19–E21：枕頭、辛形式、迴路相位
    for (a, b) in PILLOW_CORNERS:
        assert pillow_point(-a, -b) == pillow_point(a, b) == (a, b)
        h1, h2 = torus_holonomies(a, b)
        assert np.allclose(h1, h1[0, 0] * I2) and np.allclose(h2, h2[0, 0] * I2)        # ±1
    assert np.allclose(pillow_point(0.7, 0.4), pillow_point(0.3, 0.6))
    assert abs(torus_omega(1.0) + 2.0) < 1e-12 and abs(torus_omega(3.0) + 6.0) < 1e-12
    assert abs(loop_phase_numeric(0.2, 3.0) - loop_phase(PI * 0.04, 3.0)) < 1e-5
    # E22：矩映射
    om, dmu = moment_map_identity()
    assert abs(om - dmu) < 1e-10 * max(1.0, abs(om)) and abs(om) > 1e-3, (om, dmu)
    # E24、E25、E27
    lo, hi = pants_sample(0.9, 2.0)
    assert abs(lo - 1.1) < 5e-3 and abs(hi - 2.9) < 5e-3, (lo, hi)
    A_, B_ = random_su2(rng), random_su2(rng)
    l_, r_ = fricke(A_, B_)
    assert abs(l_ - r_) < 1e-12
    assert abs(loop_curvature(1.0) - 1 / PI) < 1e-15
    a_, b_ = lens_cs_set(5)
    assert np.allclose(a_, b_) and np.allclose(a_, [0.0, 0.2, 0.8])
    print("cs_core：全部驗證通過")


def screen_numbers_dims_closed():
    return [(nm, chi, dim_closed(chi, z)) for nm, chi, z in CLOSED]


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    import time
    t0 = time.time()
    check()
    S = screen_numbers()
    for key in ("e_inner", "deg_n1", "deg_n2", "fill_a", "fill_b", "helical_l1", "const_l03", "loop_phase_k3", "tau_loop", "cutoff", "holvar"):
        print(f"  {key} = {S[key]}")
    print(f"  E22 = {moment_map_identity()}")
    print(f"  ({time.time() - t0:.1f} 秒)")
