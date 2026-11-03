# 由 combkit/tools/sync_from_tu_dg.py 從 tu_dg 專案的 codes/utils/dg_core.py 複製；請改 tu_dg 那份再同步。
r"""
dg_core.py —— Tu《Differential Geometry》第 1–2 章（§1–§12）共用的數學（純 numpy／sympy，不 import manim）

（相對路徑以 C:\mypython\manim\projects\tu_dg\codes\ 為基準。）場景裡記作 DG：from utils import dg_core as DG
慣例同書與 ref\ai\dg_reader_ch1-2.md §4：L(X) = −D_X N；II(X,Y) = ⟨LX,Y⟩；H = (κ₁+κ₂)/2；R(X,Y)Z = ∇X∇YZ − ∇Y∇XZ − ∇[X,Y]Z；
∇_{∂i}∂j = Γ^k_ij ∂k；∇_X e_j = ω^i_j(X) e_i（上指標列、下指標行）；(α∧β)(X,Y) = α(X)β(Y) − α(Y)β(X)，無 ½。
符號變數 DG.u、DG.v、DG.x、DG.y、DG.z、DG.t。向量場＝座標分量的 list（sympy 式子或數字）；2 維座標上的 1-形式＝(a, b)，即 a dx + b dy。

共用小工具
    near(a, b, tol)                    assert 用：陣列逐項接近（預設 tol = 6e-5，配合讀本 4–5 位小數）
    gauss(f, a, b, n)、gauss2(f, ur, vr, n)   Gauss–Legendre 數值積分（f 要吃陣列）
    ev(expr, coords, at)               sympy 式子或 list 在 at 的數值（float／ndarray）
    inner(A, x, y)、angle(A, x, y)      內積 xᵀAy、夾角（度）
    pr(N, X)                           X − ⟨X,N⟩N（Prop 6.8）；gram_schmidt(vs)  (11.5)(11.6)，不單位化
    bump(t, a, b)                      鼓包：|t| ≤ a 為 1，|t| ≥ b 為 0，中點 0.5
    diquet(C, rho)                     3(2πρ − C)/(πρ³)：由測地圓周長估 K（E38）
曲線 Curve((x(t), y(t)[, z(t)]))
    .c(t)、.d1、.d2、.d3                位置與導數（吃陣列）；.speed(t)
    .kappa(t)                          平面：有號曲率；空間：‖c'×c''‖/‖c'‖³ ≥ 0；.tau(t) 撓率（B' = −τN）
    .frame(t)                          平面 (T, n)；空間 (T, N, B)，B = T×N
    .arclen(a, b, w=None)              ∫‖c'‖ dt；w(點陣列) 是共形因子（半平面用 w = 1/y）
    .turning(a, b)                     總轉角 ∫κ ds；.angle(ts) 切向的連續轉角（平面）
曲面 Surface(expr, coords=(u, v), sign=1)：N = sign·(r_u × r_v)/‖·‖；要換法向用 .flipped()
    .r、.ru、.rv、.ruu、.ruv、.rvv、.N  都吃陣列，傳回 (...,3)
    .first(a,b)→(E,F,G)；.second(a,b)→(e,f,g)；.I(a,b)、.II(a,b) 2×2；.L(a,b) = [I]⁻¹[II]（行是像的座標）
    .K、.H、.principal(a,b)→(κ₁≥κ₂)；.principal_dirs(a,b)→(w₁,w₂) ℝ³ 單位向量；.dA 面積元
    .kappa_dir(a,b,p,q)                切向 p r_u + q r_v 的法曲率（Prop 5.5）
    .area(ur,vr)、.total_K(ur,vr)      面積、∫K dS
    .section(a,b,p,q,ds,n)→(s, pts)    過該點、含 N 與該切向的法截線（數值追蹤），s = 0 在該點
    .metric_sym()                      符號度量 [[E,F],[F,G]]；.sym 符號 r
具體曲面（標明法向）
    torus(R=2, r=1) 外法向             r = ((R + r cos u)cos v, (R + r cos u)sin v, r sin u)（E20）
    sphere(a) 外法向                   u = φ（由北極量）、v = θ（E19）
    cylinder(a) 外法向                 (a cos(u/a), a sin(u/a), v)，u 是弧長（E37）
    plane()、graph(h(u,v)) 上法向、saddle() z = xy、monkey()、hyperboloid() N ∝ r_u×r_v（E21）
    ellipsoid(c)、paraboloid_polar()、revolution(f(u), g(u))（E25，N ∝ r_u×r_v）、pseudosphere()
    catenoid()、helicoid()             (sinh u cos v, sinh u sin v, v)，N ∝ r_u×r_v（E37）；對應點同 (u, v)
    X_alpha(u, v, alpha)               懸鏈面→螺旋面的**等距**形變（E26，吃陣列、快，給動畫用）；alpha_surface(alpha) 同式的 Surface（驗算用）
度量與聯絡
    christoffel(g, coords)             Γ[k][i][j]
    Conn(Gamma, coords)；Conn.levi_civita(g, coords)；Conn.flat(coords)
        .nabla(X,Y)、.torsion(X,Y)、.curvature(X,Y,Z)、.omega_coord()（座標標架的 ω：om[i][j] = (ω^i_j(∂₁), ω^i_j(∂₂))，2 維）
    bracket(X,Y,coords)、deriv(X,f,coords)、dot(g,X,Y)
    K_intrinsic(g, coords)             2 維度量的 K（符號式；Prop 8.4）
    sectional(g, coords, X, Y, at)     截面曲率（§12.4）；gauss_sectional(L, X, Y) = II(X,X)II(Y,Y) − II(X,Y)²（Cor 9.5）
    graph_shape(h, coords, at)         n 維圖形 w = h(x)：回傳 (I, II, L)（上法向，ℝ^{n+1}）
微分形式（2 維座標）
    d1(a, coords)、wedge(a, b)、on(a, X)    dα 與 α∧β 的 dx∧dy 係數；α(X)
    omega12(th1, th2, coords)          么正餘標架解 (11.9)：ω¹₂ = (p, q)
    K_coframe(th1, th2, coords)        K = dω¹₂ / θ¹∧θ²（(12.9)，符號式）
    curvature_forms(om, coords)        Ω = dω + ω∧ω 的 dx∧dy 係數矩陣（om 是 r×r 的 1-形式）
    frame_forms(S)                     Gram–Schmidt 標架（§12.1）：dict e1,e2,e3,th1,th2,w12,w13,w23,dw12,w13w23（符號；e3 = e1×e2，N = −e3 時才是書的號）

檔尾自我測試：python utils/dg_core.py（在 codes\ 裡）；讀本 E1–E55 上畫面的數字都在 check() 裡，場景的 check_math() 照那裡的寫法取值。
"""
import copy
import sys

import numpy as np
import sympy as sp

u, v = sp.symbols("u v", real=True)
x, y, z = sp.symbols("x y z", real=True)
t = sp.Symbol("t", real=True)
TAU = 2 * np.pi


# ============================================================================= 小工具
def near(a, b, tol=6e-5):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return bool(np.all(np.abs(a - b) < tol))


def gauss(f, a, b, n=240):
    xs, ws = np.polynomial.legendre.leggauss(n)
    mid, half = 0.5 * (a + b), 0.5 * (b - a)
    return float(half * np.sum(ws * f(mid + half * xs)))


def gauss2(f, ur, vr, n=120):
    xs, ws = np.polynomial.legendre.leggauss(n)
    U = 0.5 * (ur[0] + ur[1]) + 0.5 * (ur[1] - ur[0]) * xs
    V = 0.5 * (vr[0] + vr[1]) + 0.5 * (vr[1] - vr[0]) * xs
    A, B = np.meshgrid(U, V, indexing="ij")
    return float(0.25 * (ur[1] - ur[0]) * (vr[1] - vr[0]) * np.sum(np.outer(ws, ws) * f(A, B)))


def ev(expr, coords, at):
    sub = dict(zip(coords, at))
    if isinstance(expr, sp.MatrixBase):
        return np.array([ev(e, coords, at) for e in expr], float).reshape(expr.shape).squeeze()
    if isinstance(expr, (list, tuple)):
        return np.array([ev(e, coords, at) for e in expr], float)
    return float(sp.N(sp.sympify(expr).subs(sub), 30))


def inner(A, a, b):
    return float(np.asarray(a, float) @ np.asarray(A, float) @ np.asarray(b, float))


def angle(A, a, b):
    return float(np.degrees(np.arccos(inner(A, a, b) / np.sqrt(inner(A, a, a) * inner(A, b, b)))))


def pr(N, X):
    N, X = np.asarray(N, float), np.asarray(X, float)
    N = N / np.linalg.norm(N)
    return X - np.dot(X, N) * N


def gram_schmidt(vs):
    out = []
    for w in vs:
        w = np.asarray(w, float)
        out.append(w - sum((np.dot(w, q) / np.dot(q, q) * q for q in out), np.zeros_like(w)))
    return out


def bump(s, a=1.0, b=1.4):
    s = np.abs(np.asarray(s, float))
    q = np.clip((b - s) / (b - a), 0.0, 1.0)
    h = lambda w: np.where(w > 0, np.exp(-1.0 / np.maximum(w, 1e-300)), 0.0)  # noqa: E731
    return h(q) / (h(q) + h(1 - q))


def diquet(C, rho):
    return 3 * (TAU * rho - C) / (np.pi * rho**3)


def _vec(exprs, args):
    fn = sp.lambdify(args, list(exprs), "numpy")

    def call(*a):
        arr = [np.asarray(q, float) for q in a]
        shape = np.broadcast(*arr).shape if len(arr) > 1 else arr[0].shape
        return np.stack([np.broadcast_to(np.asarray(w, float), shape) for w in fn(*arr)], axis=-1)
    return call


def _dot(a, b):
    return np.sum(a * b, axis=-1)


# ============================================================================= 曲線
class Curve:
    def __init__(self, expr, var=t):
        self.sym = sp.Matrix(list(expr))
        self.dim = len(self.sym)
        self.var = var
        self.c = _vec(self.sym, (var,))
        self.d1 = _vec(self.sym.diff(var), (var,))
        self.d2 = _vec(self.sym.diff(var, 2), (var,))
        self.d3 = _vec(self.sym.diff(var, 3), (var,))

    def speed(self, s):
        return np.linalg.norm(self.d1(s), axis=-1)

    def kappa(self, s):
        a, b = self.d1(s), self.d2(s)
        if self.dim == 2:
            return (a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]) / self.speed(s)**3
        return np.linalg.norm(np.cross(a, b), axis=-1) / self.speed(s)**3

    def tau(self, s):
        a, b, c = self.d1(s), self.d2(s), self.d3(s)
        w = np.cross(a, b)
        return _dot(w, c) / _dot(w, w)

    def frame(self, s):
        a, b = self.d1(s), self.d2(s)
        T = a / np.linalg.norm(a, axis=-1, keepdims=True)
        if self.dim == 2:
            return T, np.stack([-T[..., 1], T[..., 0]], axis=-1)
        B = np.cross(a, b)
        B = B / np.linalg.norm(B, axis=-1, keepdims=True)
        return T, np.cross(B, T), B

    def arclen(self, a, b, w=None):
        return gauss(lambda s: self.speed(s) * (1.0 if w is None else w(self.c(s))), a, b)

    def turning(self, a, b):
        return gauss(lambda s: self.kappa(s) * self.speed(s), a, b)

    def angle(self, ts):
        d = self.d1(np.asarray(ts, float))
        return np.unwrap(np.arctan2(d[..., 1], d[..., 0]))


# ============================================================================= 曲面
class Surface:
    def __init__(self, expr, coords=(u, v), sign=1):
        self.sym = sp.Matrix(list(expr))
        self.coords, self.sign = tuple(coords), sign
        a, b = self.coords
        self.dA_, self.dB_ = self.sym.diff(a), self.sym.diff(b)
        self.r = _vec(self.sym, self.coords)
        self.ru, self.rv = _vec(self.dA_, self.coords), _vec(self.dB_, self.coords)
        self.ruu = _vec(self.dA_.diff(a), self.coords)
        self.ruv = _vec(self.dA_.diff(b), self.coords)
        self.rvv = _vec(self.dB_.diff(b), self.coords)

    def flipped(self):
        S = copy.copy(self)
        S.sign = -self.sign
        return S

    def N(self, a, b):
        w = np.cross(self.ru(a, b), self.rv(a, b))
        return self.sign * w / np.linalg.norm(w, axis=-1, keepdims=True)

    def first(self, a, b):
        p, q = self.ru(a, b), self.rv(a, b)
        return _dot(p, p), _dot(p, q), _dot(q, q)

    def second(self, a, b):
        n = self.N(a, b)
        return _dot(self.ruu(a, b), n), _dot(self.ruv(a, b), n), _dot(self.rvv(a, b), n)

    def I(self, a, b):
        E, F, G = self.first(a, b)
        return np.stack([np.stack([E, F], -1), np.stack([F, G], -1)], -2)

    def II(self, a, b):
        e, f, g = self.second(a, b)
        return np.stack([np.stack([e, f], -1), np.stack([f, g], -1)], -2)

    def L(self, a, b):
        return np.linalg.solve(self.I(a, b), self.II(a, b))

    def K(self, a, b):
        E, F, G = self.first(a, b)
        e, f, g = self.second(a, b)
        return (e * g - f * f) / (E * G - F * F)

    def H(self, a, b):
        E, F, G = self.first(a, b)
        e, f, g = self.second(a, b)
        return (e * G - 2 * f * F + g * E) / (2 * (E * G - F * F))

    def principal(self, a, b):
        h, k = self.H(a, b), self.K(a, b)
        d = np.sqrt(np.maximum(h * h - k, 0.0))
        return h + d, h - d

    def principal_dirs(self, a, b):
        vals, vecs = np.linalg.eig(self.L(a, b))
        p, q = self.ru(a, b), self.rv(a, b)
        out = []
        for k in np.argsort(-vals.real):
            w = vecs[0, k].real * p + vecs[1, k].real * q
            out.append(w / np.linalg.norm(w))
        return out[0], out[1]

    def dA(self, a, b):
        E, F, G = self.first(a, b)
        return np.sqrt(E * G - F * F)

    def kappa_dir(self, a, b, p, q):
        E, F, G = self.first(a, b)
        e, f, g = self.second(a, b)
        return (e * p * p + 2 * f * p * q + g * q * q) / (E * p * p + 2 * F * p * q + G * q * q)

    def area(self, ur, vr, n=120):
        return gauss2(self.dA, ur, vr, n)

    def total_K(self, ur, vr, n=120):
        return gauss2(lambda a, b: self.K(a, b) * self.dA(a, b), ur, vr, n)

    def metric_sym(self):
        p, q = self.dA_, self.dB_
        return sp.Matrix([[p.dot(p), p.dot(q)], [p.dot(q), q.dot(q)]])

    def section(self, a, b, p, q, ds=0.02, n=60):
        p0, nrm = self.r(a, b), self.N(a, b)
        w = p * self.ru(a, b) + q * self.rv(a, b)
        nP = np.cross(nrm, w / np.linalg.norm(w))

        def march(sgn):
            uv, prev, pts = np.array([a, b], float), sgn * np.array([p, q], float), []
            for _ in range(n):
                ru, rv = self.ru(*uv), self.rv(*uv)
                g = np.array([ru @ nP, rv @ nP])
                d = np.array([g[1], -g[0]])
                d = d / np.linalg.norm(d[0] * ru + d[1] * rv)
                if d @ prev < 0:
                    d = -d
                uv, prev = uv + ds * d, d
                for _ in range(3):
                    ru, rv = self.ru(*uv), self.rv(*uv)
                    g = np.array([ru @ nP, rv @ nP])
                    uv = uv - (self.r(*uv) - p0) @ nP * g / (g @ g)
                pts.append(self.r(*uv))
            return pts
        pts = np.array(march(-1)[::-1] + [p0] + march(1))
        return ds * np.arange(-n, n + 1), pts


def torus(R=2, r=1):
    rho = R + r * sp.cos(u)
    return Surface((rho * sp.cos(v), rho * sp.sin(v), r * sp.sin(u)), sign=-1)


def sphere(a=1):
    return Surface((a * sp.sin(u) * sp.cos(v), a * sp.sin(u) * sp.sin(v), a * sp.cos(u)))


def cylinder(a=2):
    return Surface((a * sp.cos(u / a), a * sp.sin(u / a), v))


def plane():
    return Surface((u, v, sp.Integer(0)))


def graph(h):
    return Surface((u, v, h))


def saddle():
    return graph(u * v)


def monkey():
    return graph(u**3 - 3 * u * v**2)


def hyperboloid():
    return Surface((sp.cosh(u) * sp.cos(v), sp.cosh(u) * sp.sin(v), sp.sinh(u)))


def ellipsoid(c=2):
    return Surface((sp.sin(u) * sp.cos(v), sp.sin(u) * sp.sin(v), c * sp.cos(u)))


def paraboloid_polar():
    return Surface((u * sp.cos(v), u * sp.sin(v), u**2))


def revolution(f, g):
    return Surface((f * sp.cos(v), f * sp.sin(v), g))


def pseudosphere():
    return revolution(sp.exp(-u), sp.acosh(sp.exp(u)) - sp.sqrt(1 - sp.exp(-2 * u)))


def catenoid():
    return Surface((sp.cosh(u) * sp.cos(v), sp.cosh(u) * sp.sin(v), u))


def helicoid():
    return Surface((sp.sinh(u) * sp.cos(v), sp.sinh(u) * sp.sin(v), v))


def X_alpha(a, b, alpha):
    """X_α(u, θ) = cos α·懸鏈面 + sin α·(sinh u sin θ, −sinh u cos θ, θ)；第二項是書上螺旋面繞 z 轉 −90°（E26）。"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    ca, sa = np.cos(alpha), np.sin(alpha)
    return np.stack([ca * np.cosh(a) * np.cos(b) + sa * np.sinh(a) * np.sin(b),
                     ca * np.cosh(a) * np.sin(b) - sa * np.sinh(a) * np.cos(b),
                     ca * a + sa * b], axis=-1)


def alpha_surface(alpha):
    ca, sa = sp.cos(alpha), sp.sin(alpha)
    return Surface((ca * sp.cosh(u) * sp.cos(v) + sa * sp.sinh(u) * sp.sin(v),
                    ca * sp.cosh(u) * sp.sin(v) - sa * sp.sinh(u) * sp.cos(v), ca * u + sa * v))


# ============================================================================= 度量與聯絡
def christoffel(g, coords):
    n = len(coords)
    g = sp.Matrix(g)
    gi = g.inv(method="ADJ") if n > 1 else g.inv()
    return [[[sum(gi[k, m] * (g[m, i].diff(coords[j]) + g[m, j].diff(coords[i]) - g[i, j].diff(coords[m])) for m in range(n)) / 2
              for j in range(n)] for i in range(n)] for k in range(n)]


def bracket(X, Y, coords):
    return [sum(X[i] * sp.diff(Y[k], coords[i]) - Y[i] * sp.diff(X[k], coords[i]) for i in range(len(coords))) for k in range(len(coords))]


def deriv(X, f, coords):
    return sum(X[i] * sp.diff(f, coords[i]) for i in range(len(coords)))


def dot(g, X, Y):
    g = sp.Matrix(g)
    return sum(g[i, j] * X[i] * Y[j] for i in range(len(X)) for j in range(len(Y)))


class Conn:
    def __init__(self, Gamma, coords):
        self.G, self.coords, self.n = Gamma, tuple(coords), len(coords)

    @classmethod
    def levi_civita(cls, g, coords):
        return cls(christoffel(g, coords), coords)

    @classmethod
    def flat(cls, coords):
        n = len(coords)
        return cls([[[0] * n for _ in range(n)] for _ in range(n)], coords)

    def nabla(self, X, Y):
        rng = range(self.n)
        return [deriv(X, Y[k], self.coords) + sum(X[i] * Y[j] * self.G[k][i][j] for i in rng for j in rng) for k in rng]

    def torsion(self, X, Y):
        a, b, c = self.nabla(X, Y), self.nabla(Y, X), bracket(X, Y, self.coords)
        return [a[k] - b[k] - c[k] for k in range(self.n)]

    def curvature(self, X, Y, Z):
        a = self.nabla(X, self.nabla(Y, Z))
        b = self.nabla(Y, self.nabla(X, Z))
        c = self.nabla(bracket(X, Y, self.coords), Z)
        return [a[k] - b[k] - c[k] for k in range(self.n)]

    def omega_coord(self):
        rng = range(self.n)
        return [[tuple(self.G[i][k][j] for k in rng) for j in rng] for i in rng]


def K_intrinsic(g, coords):
    g = sp.Matrix(g)
    C = Conn.levi_civita(g, coords)
    e1, e2 = [1, 0], [0, 1]
    return dot(g, C.curvature(e1, e2, e2), e1) / g.det()


def sectional(g, coords, X, Y, at):
    g = sp.Matrix(g)
    C = Conn.levi_civita(g, coords)
    num = dot(g, C.curvature(X, Y, Y), X)
    den = dot(g, X, X) * dot(g, Y, Y) - dot(g, X, Y)**2
    return ev(num, coords, at) / ev(den, coords, at)


def gauss_sectional(L, X, Y):
    L, X, Y = np.asarray(L, float), np.asarray(X, float), np.asarray(Y, float)
    return float((L @ X @ X) * (L @ Y @ Y) - (L @ X @ Y)**2)


def graph_shape(h, coords, at):
    n = len(coords)
    grad = [sp.diff(h, c) for c in coords]
    w = sp.sqrt(1 + sum(q * q for q in grad))
    I_ = np.array([[ev((1 if i == j else 0) + grad[i] * grad[j], coords, at) for j in range(n)] for i in range(n)], float)
    II_ = np.array([[ev(sp.diff(h, coords[i], coords[j]) / w, coords, at) for j in range(n)] for i in range(n)], float)
    return I_, II_, np.linalg.solve(I_, II_)


# ============================================================================= 微分形式（2 維座標）
def d1(a, coords):
    return sp.diff(a[1], coords[0]) - sp.diff(a[0], coords[1])


def wedge(a, b):
    return a[0] * b[1] - a[1] * b[0]


def on(a, X):
    return a[0] * X[0] + a[1] * X[1]


def omega12(th1, th2, coords):
    """解 dθ¹ = −ω∧θ²、dθ² = ω∧θ¹（(11.9) 取 ω²₁ = −ω¹₂），傳回 ω¹₂ = (p, q)。"""
    a1, a2 = th1
    b1, b2 = th2
    A, B = -d1(th1, coords), d1(th2, coords)          # p b2 − q b1 = A；p a2 − q a1 = B
    D = -a1 * b2 + a2 * b1
    return sp.simplify((-A * a1 + B * b1) / D), sp.simplify((b2 * B - a2 * A) / D)


def K_coframe(th1, th2, coords):
    return sp.simplify(d1(omega12(th1, th2, coords), coords) / wedge(th1, th2))


def curvature_forms(om, coords):
    r = len(om)
    return [[d1(om[i][j], coords) + sum(wedge(om[i][k], om[k][j]) for k in range(r)) for j in range(r)] for i in range(r)]


def frame_forms(S):
    """§12.1：S.sym 做 Gram–Schmidt 得 e1、e2，e3 = e1×e2。ω^i_j(∂k) = ⟨∂k e_j, e_i⟩。"""
    a, b = S.coords
    ru, rv = S.dA_, S.dB_
    e1 = ru / sp.sqrt(ru.dot(ru))
    w2 = rv - rv.dot(e1) * e1
    e2 = w2 / sp.sqrt(w2.dot(w2))
    e3 = e1.cross(e2)
    form = lambda p, q: (p.diff(a).dot(q), p.diff(b).dot(q))  # noqa: E731     # ⟨D p, q⟩
    w12, w13, w23 = form(e2, e1), form(e3, e1), form(e3, e2)
    return {"e1": e1, "e2": e2, "e3": e3, "th1": (ru.dot(e1), rv.dot(e1)), "th2": (ru.dot(e2), rv.dot(e2)),
            "w12": w12, "w13": w13, "w23": w23, "dw12": d1(w12, S.coords), "w13w23": wedge(w13, w23)}


# ============================================================================= 自我測試
def check():
    pi = np.pi
    # §1 ---------------------------------------------------------------- E1–E4
    A = [[2, 1], [1, 3]]
    a_, b_ = (1, 2), (3, -1)
    assert near(inner(A, a_, b_), 5) and near(inner(A, a_, a_), 18) and near(inner(A, b_, b_), 15)
    assert near(5 / np.sqrt(270), 0.30429) and near(angle(A, a_, b_), 72.28, 0.005) and near(np.linalg.det(A), 5)
    c2 = Curve((sp.cos(2 * t), sp.sin(2 * t)))
    assert near(c2.speed(0.3), 2) and near(c2.arclen(0, TAU), 12.5664)
    w_hp = lambda p: 1 / p[..., 1]  # noqa: E731
    assert near(np.linalg.norm((3, 4)) / 2, 2.5)
    assert near(Curve((sp.Integer(0), t)).arclen(1, np.e, w_hp), 1) and near(Curve((t, sp.Integer(2))).arclen(0, 6, w_hp), 3)
    assert near(angle(np.eye(2) / 4, (1, 0), (1, 1)), 45) and near(angle(np.eye(2), (1, 0), (1, 1)), 45)
    g4 = 0.25 * np.eye(2) + 0.75 * np.array(A, float)
    assert near(g4, [[7 / 4, 3 / 4], [3 / 4, 5 / 2]]) and near(np.linalg.det(g4), 3.8125)
    # §2 ---------------------------------------------------------------- E5–E10
    c5 = Curve((t**3, t**2))
    assert near(c5.d1(0.0), [0, 0]) and near(c5.arclen(0, 1), (13**1.5 - 8) / 27) and near(c5.arclen(0, 1), 1.4397)
    c6 = Curve((2 * sp.cos(t / 2), 2 * sp.sin(t / 2)))
    T6, n6 = c6.frame(pi)
    assert near(c6.c(pi), [0, 2]) and near(T6, [-1, 0]) and near(n6, [0, -1]) and near(c6.d2(pi), [0, -0.5]) and near(c6.kappa(pi), 0.5)
    assert near(Curve((2 * sp.cos(-t / 2), 2 * sp.sin(-t / 2))).kappa(pi), -0.5)
    c7 = Curve((3 * sp.cos(t), 2 * sp.sin(t)))
    assert near(c7.kappa(0.0), 0.75) and near(c7.kappa(pi / 2), 0.2222) and near(c7.kappa(pi / 4), 0.36206)
    assert near(6 / (3**2 * 0 + 2**2), 1.5)                                      # ER1 印錯的式子
    par = Curve((t, t**2))
    assert near(par.kappa(0.0), 2) and near(par.kappa(1.0), 2 / 5**1.5) and near(par.kappa(1.0), 0.17889)
    assert near(c7.turning(0, TAU), TAU) and near(Curve((sp.sin(t), sp.sin(2 * t))).turning(0, TAU), 0, 1e-6)
    c9 = Curve((3 * sp.cos(t), 3 * sp.sin(t), 4 * t))
    T9, N9, B9 = c9.frame(0.0)
    assert near(c9.speed(0.7), 5) and near(c9.kappa(0.7), 0.12) and near(c9.tau(0.7), 0.16)
    assert near(T9, [0, 0.6, 0.8]) and near(N9, [-1, 0, 0]) and near(B9, [0, -0.8, 0.6])
    h = 1e-5                                                                     # Frenet 三式（對弧長微分）
    dT, dN, dB = [(np.array(c9.frame(0.3 + h)[k]) - np.array(c9.frame(0.3 - h)[k])) / (2 * h * 5) for k in range(3)]
    T3, N3, B3 = c9.frame(0.3)
    assert near(dT, 0.12 * N3) and near(dN, -0.12 * T3 + 0.16 * B3) and near(dB, -0.16 * N3)
    c10 = Curve((t, t**2, t**3))
    assert near(c10.kappa(0.0), 2) and near(c10.tau(0.0), 3) and near(c10.kappa(1.0), 0.16642) and near(c10.tau(1.0), 0.15789)
    assert near(np.cross(c10.d1(1.0), c10.d2(1.0)), [6, -6, 2])
    # §3 ---------------------------------------------------------------- E11–E13
    Sph2i, Cyl2i = sphere(2).flipped(), cylinder(2).flipped()
    assert near(Sph2i.kappa_dir(1.0, 0.4, 0.3, 0.8), 0.5) and near(Sph2i.H(1.0, 0.4), 0.5) and near(Sph2i.K(1.0, 0.4), 0.25)
    assert near(Cyl2i.kappa_dir(0.3, 0.2, 1, 1), 0.25) and near(Curve((2 * np.sqrt(2) * sp.cos(t), 2 * sp.sin(t))).kappa(pi / 2), 0.25)
    assert near(Cyl2i.principal(0.3, 0.2), [0.5, 0]) and near(Cyl2i.H(0.3, 0.2), 0.25) and near(Cyl2i.K(0.3, 0.2), 0)
    Ell = ellipsoid(2)
    assert near(sphere(2).total_K((0, pi), (0, TAU)), 12.5664) and near(Ell.total_K((0, pi), (0, TAU), 200), 4 * pi, 1e-5)
    assert near(Ell.K(1e-4, 0.0), 4, 1e-3) and near(Ell.K(pi / 2, 0.0), 0.25)
    To = torus(2, 1)
    assert near(To.K(0.0, 0.3), 1 / 3) and near(To.K(pi / 2, 0.3), 0) and near(To.K(pi, 0.3), -1) and near(To.K(1.0, 0.3), np.cos(1) / (2 + np.cos(1)))
    assert near(To.total_K((-pi / 2, pi / 2), (0, TAU)), 4 * pi) and near(To.total_K((pi / 2, 3 * pi / 2), (0, TAU)), -4 * pi)
    assert near(To.total_K((-pi, pi), (0, TAU)), 0, 1e-8) and near(To.area((-pi, pi), (0, TAU)), 78.957, 5e-4)
    s_, p_ = To.section(0.0, 0.0, 1, 0, ds=0.02, n=10)                           # 法截線：外赤道 ∂u 方向是半徑 1 的子午圓
    assert near(np.linalg.norm((p_[11] - 2 * p_[10] + p_[9]) / 0.02**2), 1, 1e-3) and near(s_[10], 0)
    s_, p_ = To.section(pi / 3, 0.0, 1, 1, ds=0.02, n=10)
    assert near((p_[11] - 2 * p_[10] + p_[9]) / 0.02**2 @ To.N(pi / 3, 0.0), To.kappa_dir(pi / 3, 0.0, 1, 1), 1e-3)
    # §4 ---------------------------------------------------------------- E14–E17
    f14 = x**2 * y
    assert near(ev(deriv([3, 4], f14, (x, y)), (x, y), (1, 2)), 16)
    assert near(float(sp.diff(((1 + 3 * t + t**2)**2 * (2 + 4 * t - 5 * t**2)), t).subs(t, 0)), 16)
    X15, Y15, Z15 = [-y, x], [x, 0], [x * y, x**2]
    Fl = Conn.flat((x, y))
    p15 = (1, 2)
    assert near(ev(Fl.nabla(X15, Y15), (x, y), p15), [-2, 0]) and near(ev(Fl.nabla(Y15, X15), (x, y), p15), [0, 1])
    assert near(ev(bracket(X15, Y15, (x, y)), (x, y), p15), [-2, -1])
    assert near(ev(deriv(X15, dot(np.eye(2).tolist(), Y15, Z15), (x, y)), (x, y), p15), -7)
    assert near(ev(dot(sp.eye(2), Fl.nabla(X15, Y15), Z15), (x, y), p15), -4) and near(ev(dot(sp.eye(2), Y15, Fl.nabla(X15, Z15)), (x, y), p15), -3)
    assert all(sp.simplify(w) == 0 for w in Fl.curvature(X15, Y15, Z15))
    T16 = [-y / 2, x / 2]
    DT = ev(Fl.nabla(T16, T16), (x, y), (2, 0))
    T0 = ev(T16, (x, y), (2, 0))
    assert near(T0, [0, 1]) and near(DT, [-0.5, 0]) and near(DT @ T0, 0)
    X17 = [-y, x, sp.Integer(1)]
    t17 = pi / 3
    c17 = Curve((sp.cos(t), sp.sin(t), t))
    assert near(c17.d2(t17), [-0.5, -0.86603, 0])
    assert near(ev(Conn.flat((x, y, z)).nabla(list(c17.d1(t17)), X17), (x, y, z), c17.c(t17)), [-0.5, -0.86603, 0])
    # §5 ---------------------------------------------------------------- E18–E27
    Cy2 = cylinder(2)
    assert near(Cy2.L(0.3, 0.2), [[-0.5, 0], [0, 0]]) and near(Cy2.H(0.3, 0.2), -0.25) and near(Cy2.K(0.3, 0.2), 0)
    Sp2 = sphere(2)
    f3 = pi / 3
    assert near(Sp2.first(f3, 0.2), [4, 0, 3]) and near(Sp2.second(f3, 0.2), [-2, 0, -1.5]) and near(Sp2.L(f3, 0.2), -0.5 * np.eye(2))
    assert near(Sp2.H(f3, 0.2), -0.5) and near(Sp2.K(f3, 0.2), 0.25)
    assert near(To.first(f3, 0.2), [1, 0, 6.25]) and near(To.second(f3, 0.2), [-1, 0, -1.25])
    assert near(To.L(f3, 0.2), [[-1, 0], [0, -0.2]]) and near(To.K(f3, 0.2), 0.2) and near(To.H(f3, 0.2), -0.6)
    for a0, k2 in ((0.0, -1 / 3), (pi / 2, 0.0), (pi, 1.0)):
        assert near(To.L(a0, 0.2), [[-1, 0], [0, k2]])
    assert near(To.K(pi, 0.2), -1) and near(To.H(pi, 0.2), 0)
    Hy = hyperboloid()
    assert near(Hy.K(0.0, 0.3), -1) and near(Hy.H(0.0, 0.3), 0) and near(Hy.principal(0.0, 0.3), [1, -1])
    assert near(Hy.first(1.0, 0.3), [np.cosh(2), 0, np.cosh(1)**2]) and near(Hy.first(1.0, 0.3)[0], 3.7622) and near(Hy.first(1.0, 0.3)[2], 2.3811)
    assert near(Hy.K(1.0, 0.3), -0.07065) and near(abs(Hy.H(1.0, 0.3)), 0.18926) and near(sorted(Hy.principal(1.0, 0.3)), [-0.13704, 0.51556])
    Sa = saddle()
    assert near(Sa.L(0.0, 0.0), [[0, 1], [1, 0]]) and near(Sa.principal(0.0, 0.0), [1, -1]) and near(Sa.K(0.0, 0.0), -1) and near(Sa.H(0.0, 0.0), 0)
    w1, w2 = Sa.principal_dirs(0.0, 0.0)
    assert near(np.abs(w1), [1 / np.sqrt(2), 1 / np.sqrt(2), 0]) and near(w1[0] * w1[1], 0.5) and near(w2[0] * w2[1], -0.5)
    assert near(Sa.first(1.0, 1.0), [2, 1, 2]) and near(Sa.second(1.0, 1.0), [0, 0.57735, 0]) and near(Sa.K(1.0, 1.0), -0.1111) and near(Sa.H(1.0, 1.0), -0.19245)
    Mk = monkey()
    assert near(Mk.L(0.0, 0.0), np.zeros((2, 2))) and near(Mk.K(1.0, 0.0), -0.36) and near(Mk.H(1.0, 0.0), -0.8538)
    S23 = graph((3 * u**2 + v**2) / 2)
    assert near(S23.principal(0.0, 0.0), [3, 1]) and near(S23.H(0.0, 0.0), 2) and near(S23.K(0.0, 0.0), 3)
    assert near(S23.kappa_dir(0.0, 0.0, np.cos(pi / 6), np.sin(pi / 6)), 2.5)
    assert near(gauss(lambda q: S23.kappa_dir(0.0, 0.0, np.cos(q), np.sin(q)), 0, TAU) / TAU, 2, 1e-7)
    assert near(1 + 2, 3) and near(1 - 2, -1) and near(2 + np.sqrt(4 - 3), 3)
    S24 = graph(u**2 + 2 * v**2)
    r21 = np.sqrt(21)
    assert near(S24.first(1.0, 1.0), [5, 8, 17]) and near(S24.second(1.0, 1.0), [2 / r21, 0, 4 / r21])
    L24 = S24.L(1.0, 1.0)
    assert near(L24, [[0.3533, -0.3325], [-0.1663, 0.2078]]) and not near(L24[0, 1], L24[1, 0], 0.1)
    assert near(S24.K(1.0, 1.0), 0.01814) and near(S24.H(1.0, 1.0), 0.2806) and near(S24.principal(1.0, 1.0), [0.52669, 0.03444])
    w1, w2 = S24.principal_dirs(1.0, 1.0)
    assert near(w1 @ w2, 0, 1e-9)                                                # 不對稱的 L，主方向仍正交（自伴）
    I24, II24, L2b = graph_shape(x**2 + 2 * y**2, (x, y), (1, 1))
    assert near(L2b, L24)
    Ps = pseudosphere()
    assert near(Ps.K(1.0, 0.2), -1) and near(Ps.K(0.4, 0.2), -1) and near(Ps.first(1.0, 0.2), [1, 0, 0.13534])
    assert near(np.abs(np.diag(Ps.L(1.0, 0.2))), [0.39562, 2.5277]) and near(Ps.L(1.0, 0.2)[0, 0] * Ps.L(1.0, 0.2)[1, 1], -1)
    assert near(revolution(sp.cos(u), sp.sin(u)).K(0.5, 0.2), 1)
    Ca, Hl = catenoid(), helicoid()
    assert near(Ca.r(1.0, pi / 4), [1.0911, 1.0911, 1]) and near(Hl.r(1.0, pi / 4), [0.8310, 0.8310, 0.7854])
    c1 = np.cosh(1)**2
    for S in (Ca, Hl):
        assert near(S.first(1.0, pi / 4), [c1, 0, c1]) and near(S.first(1.0, pi / 4)[0], 2.3811) and near(S.K(1.0, pi / 4), -0.17638) and near(S.H(1.0, pi / 4), 0)
    for al in (0.0, 0.3, pi / 4, 1.2, pi / 2):                                   # E26：每個 α 都等距
        Sa_ = alpha_surface(al)
        for q in ((1.0, pi / 4), (-0.7, 2.0)):
            E_, F_, G_ = Sa_.first(*q)
            assert near([E_, F_, G_], [np.cosh(q[0])**2, 0, np.cosh(q[0])**2], 1e-9) and near(Sa_.K(*q), -1 / np.cosh(q[0])**4, 1e-9)
            assert near(Sa_.H(*q), 0, 1e-9) and near(X_alpha(q[0], q[1], al), Sa_.r(*q), 1e-12)
    assert near(X_alpha(1.0, pi / 4, 0.0), Ca.r(1.0, pi / 4)) and near(X_alpha(1.0, pi / 4, pi / 2), [0.8310, -0.8310, 0.7854])
    bad = Surface(((sp.cosh(u) * sp.cos(v) + sp.sinh(u) * sp.cos(v)) / sp.sqrt(2), (sp.cosh(u) * sp.sin(v) + sp.sinh(u) * sp.sin(v)) / sp.sqrt(2), (u + v) / sp.sqrt(2)))
    assert not near(bad.first(1.0, pi / 4)[0], c1, 0.05)                         # 書上兩式直接相加不等距
    Pb = paraboloid_polar()
    assert near(Pb.total_K((0, 1), (0, TAU)), 2 * pi * (1 - 1 / np.sqrt(5))) and near(Pb.total_K((0, 1), (0, TAU)), 3.4733) and near(1 / np.sqrt(5), 0.44721)
    assert near(Pb.N(1.0, 0.3)[2], 0.44721)
    for r0 in (0.3, 0.6, 1.0):                                                   # G0504：累計全曲率 = 球冠面積
        assert near(Pb.total_K((0, r0), (0, TAU)), TAU * (1 - 1 / np.sqrt(1 + 4 * r0**2)))
    Gr = graph(u**2 + v**2)
    h = 1e-5
    dNu = (Gr.N(1.0 + h, 1.0) - Gr.N(1.0 - h, 1.0)) / (2 * h)
    Lg = Gr.L(1.0, 1.0)
    assert near(dNu, -(Lg[0, 0] * Gr.ru(1.0, 1.0) + Lg[1, 0] * Gr.rv(1.0, 1.0)), 1e-6)   # ν_* = −L
    assert near(To.N(np.array([0.0, pi]), 0.0), [[1, 0, 0], [-1, 0, 0]])         # 環面反例：u=0 與 u=π 的 ν 互為對蹠，內外各蓋一次球
    # §6 ---------------------------------------------------------------- E28–E31
    r_, th_ = sp.symbols("r theta", positive=True)
    gp = sp.diag(1, r_**2)
    Gp = christoffel(gp, (r_, th_))
    assert sp.simplify(Gp[0][1][1] + r_) == 0 and sp.simplify(Gp[1][0][1] - 1 / r_) == 0 and sp.simplify(Gp[1][1][0] - 1 / r_) == 0
    assert near(ev(Gp[0][1][1], (r_, th_), (2, 0)), -2) and near(ev(Gp[1][0][1], (r_, th_), (2, 0)), 0.5)
    S1 = sphere(1)
    gs = sp.simplify(S1.metric_sym())
    Gs = christoffel(gs, (u, v))
    assert near(ev(Gs[0][1][1], (u, v), (f3, 0)), -0.43301) and near(ev(Gs[1][0][1], (u, v), (f3, 0)), 0.57735)
    prr = pr(S1.N(f3, 0.2), S1.rvv(f3, 0.2))
    assert near(prr, -np.sin(f3) * np.cos(f3) * S1.ru(f3, 0.2))
    assert near(pr((1, 2, 2), (3, 0, 0)), [2.6667, -0.6667, -0.6667])
    Tw = Conn([[[0, 1], [0, 0]], [[0, 0], [0, 0]]], (x, y))                      # E30：∇_{∂1}∂2 = ∂1
    X30, Y30 = [y, sp.Integer(1)], [sp.Integer(1), x]
    f30, g30 = x**2, y
    assert near(ev(Tw.torsion([1, 0], [0, 1]), (x, y), (0, 0)), [1, 0])
    assert near(ev(Tw.torsion([f30 * q for q in X30], [g30 * q for q in Y30]), (x, y), (1, 2)), [2, 0])
    assert near(ev([2 * q for q in Tw.torsion(X30, Y30)], (x, y), (1, 2)), [2, 0])
    diff30 = [a - g30 * b for a, b in zip(Tw.nabla(X30, [g30 * q for q in Y30]), Tw.nabla(X30, Y30))]
    assert near(ev(diff30, (x, y), (1, 2)), [1, 1])
    assert near(ev(Tw.curvature([1, 0], [0, 1], X30), (x, y), (1, 2)), [0, 0]) and near(ev(Tw.curvature(X30, Y30, [x, y]), (x, y), (1, 2)), [0, 0])
    C1 = Conn(Gs, (u, v))
    assert near(ev(C1.curvature([1, 0], [0, 1], [0, 1]), (u, v), (f3, 0)), [0.75, 0])
    gh = sp.diag(1 / y**2, 1 / y**2)
    Ch = Conn.levi_civita(gh, (x, y))
    X31, Y31, Z31, f31 = [y, x], [sp.Integer(1), x], [x, y], x**2 + y
    p31 = (1, 2)
    Rf = ev(Ch.curvature([f31 * q for q in X31], Y31, Z31), (x, y), p31)
    assert near(Rf, [-1.5, 0.75]) and near(Rf, 3 * ev(Ch.curvature(X31, Y31, Z31), (x, y), p31))
    rhs = [-(dot(gh, Y31, Z31) * a - dot(gh, X31, Z31) * b) for a, b in zip(X31, Y31)]
    assert near(ev(Ch.curvature(X31, Y31, Z31), (x, y), p31), ev(rhs, (x, y), p31))
    # §7 ---------------------------------------------------------------- E32–E33
    for k, zeros in ((1, 1), (3, 3)):
        ts = np.linspace(0, 1, 2001)
        sg = np.cos(k * pi * ts)
        assert near(sg[-1], -sg[0]) and np.sum(sg[:-1] * sg[1:] < 0) == zeros
    assert near(bump(np.array([0.0, 1.0, 1.2, 1.4, 1.5])), [1, 1, 0.5, 0, 0], 1e-9)
    assert near(bump(0.5) * np.tan(0.5), 0.5463) and near(bump(1.2) * np.tan(1.2), 1.2861)
    al = sp.Matrix([[1, x], [0, 2]])
    assert near(ev(al * sp.Matrix([1, 1]), (x,), (3,)), [4, 2]) and near(ev(al * sp.Matrix([x - 3, x - 3]), (x,), (3,)), [0, 0])
    assert near(ev(on((2, x), (1, 1)), (x,), (3,)), 5)
    # §8 ---------------------------------------------------------------- E34–E38
    Le = Sp2.L(f3, 0.2)
    assert near(Le[1, 1]**2, 0.25)                                               # ⟨Le₂,e₂⟩Le₁ = 0.25 e₁
    assert near(ev(K_intrinsic(sp.diag(4, 4 * sp.sin(u)**2), (u, v)), (u, v), (f3, 0)), 0.25)
    gT = sp.diag(1, (2 + sp.cos(u))**2)
    KT = K_intrinsic(gT, (u, v))
    for a0, k0 in ((f3, 0.2), (0.0, 1 / 3), (pi, -1)):
        assert near(ev(KT, (u, v), (a0, 0)), k0) and near(To.K(a0, 0.0), k0)
    gS = saddle().metric_sym()
    assert near(ev(gS, (u, v), (1, 2)), [[5, 2], [2, 2]])
    CS = Conn.levi_civita(gS, (u, v))
    num = dot(gS, CS.curvature([1, 0], [0, 1], [0, 1]), [1, 0])
    assert near(ev(num, (u, v), (1, 2)), -1 / 6) and near(ev(gS.det(), (u, v), (1, 2)), 6) and near(-1 / 6 / 6, -1 / 36) and near(-1 / 36, -0.02778)
    assert near(sectional(gS, (u, v), [1, 1], [1, -2], (1, 2)), -1 / 36) and near(saddle().K(1.0, 2.0), -1 / 36)
    # Codazzi：環面
    Ct = Conn.levi_civita(gT, (u, v))
    rho = 2 + sp.cos(u)
    LX, LY = [-1, 0], [0, -sp.cos(u) / rho]
    n1, n2 = ev(Ct.nabla([1, 0], LY), (u, v), (f3, 0)), ev(Ct.nabla([0, 1], LX), (u, v), (f3, 0))
    assert near(n1, [0, 0.34641]) and near(n2, [0, 0.34641]) and near(np.sin(f3) / 2.5, 0.34641)
    Pl = plane()
    Cy0 = cylinder(2)
    assert near(Pl.first(1.0, 0.5), [1, 0, 1]) and near(Cy0.first(1.0, 0.5), [1, 0, 1]) and near(Cy0.L(1.0, 0.5), [[-0.5, 0], [0, 0]]) and near(Pl.K(1.0, 0.5), 0)
    La, Lh = Ca.L(1.0, 0.0), Hl.L(1.0, 0.0)
    assert near(La, [[-0.41997, 0], [0, 0.41997]]) and near(np.abs(Lh), [[0, 0.41997], [0.41997, 0]]) and near(np.diag(Lh), [0, 0])
    assert near(np.linalg.det(La), -0.17638) and near(np.linalg.det(Lh), -0.17638)
    assert near(sorted(Ca.principal(1.0, 0.0)), sorted(Hl.principal(1.0, 0.0)))
    for al in np.linspace(0, pi / 2, 7):                                         # G0802：L 跟著 α 變，det L 不變
        assert near(np.linalg.det(alpha_surface(al).L(1.0, 0.0)), -0.17638)
    assert near(alpha_surface(0).L(1.0, 0.0), La) and near(np.diag(alpha_surface(pi / 2).L(1.0, 0.0)), [0, 0]) and near(abs(alpha_surface(pi / 2).L(1.0, 0.0)[0, 1]), 0.41997)
    assert near(TAU * np.sin(0.5), 3.0123) and near(diquet(TAU * np.sin(0.5), 0.5), 0.98757) and near(diquet(TAU * np.sin(0.1), 0.1), 0.99950)
    assert near(diquet(TAU * np.sinh(0.5), 0.5), -1.01257) and near(diquet(TAU * 0.5, 0.5), 0)
    # §9 ---------------------------------------------------------------- E39–E41
    L39 = -0.5 * np.eye(3)
    assert near(np.trace(L39) / 3, -0.5) and near(np.linalg.det(L39), -0.125) and near(np.linalg.det(-L39), 0.125)
    assert near(gauss_sectional(L39, (1, 0, 0), (0, 1, 0)), 0.25)
    a3, b3, c3 = sp.symbols("a b c", positive=True)
    g39 = sp.diag(4, 4 * sp.sin(a3)**2, 4 * sp.sin(a3)**2 * sp.sin(b3)**2)
    assert near(sectional(g39, (a3, b3, c3), [1, 0, 0], [0, 1, 0], (1.0, 1.0, 0.0)), 0.25)
    assert near(sectional(g39, (a3, b3, c3), [1, 0, 0], [0, 0, 1], (1.0, 1.0, 0.0)), 0.25)
    L40 = np.diag([-0.5, -0.5, 0.0])
    aa = pi / 3
    assert near(np.trace(L40) / 3, -0.3333) and near(np.linalg.det(L40), 0)
    assert near(gauss_sectional(L40, (1, 0, 0), (0, 1, 0)), 0.25) and near(gauss_sectional(L40, (1, 0, 0), (0, 0, 1)), 0)
    assert near(gauss_sectional(L40, (0, 1, 0), (np.cos(aa), 0, np.sin(aa))), 0.0625)
    h41 = x**2 + 2 * y**2 + 3 * z**2
    I41, II41, L41 = graph_shape(h41, (x, y, z), (0, 0, 0))
    assert near(L41, np.diag([2, 4, 6])) and near(np.trace(L41) / 3, 4) and near(np.linalg.det(L41), 48) and near((L41 @ L41)[0, 0], 4)
    grad41 = [sp.diff(h41, q) for q in (x, y, z)]
    g41 = sp.Matrix(3, 3, lambda i, j: (1 if i == j else 0) + grad41[i] * grad41[j])
    for (i, j), val in (((0, 1), 8), ((1, 2), 24), ((0, 2), 12)):
        Ei, Ej = [int(k == i) for k in range(3)], [int(k == j) for k in range(3)]
        assert near(sectional(g41, (x, y, z), Ei, Ej, (0, 0, 0)), val) and near(gauss_sectional(L41, Ei, Ej), val)
    # §10 --------------------------------------------------------------- E42–E44
    assert near(np.exp(-1.0), 0.36788)
    a42 = 2 * x
    nab = lambda s, a: sp.diff(s, x) + a * s  # noqa: E731
    f42 = x**2
    assert sp.simplify(nab(sp.exp(-x**2), a42)) == 0
    sum_conn = lambda s: nab(s, 0) + nab(s, a42)  # noqa: E731
    assert near(float((sum_conn(f42 * 1) - f42 * sum_conn(sp.Integer(1))).subs(x, 1)), 4)
    assert near(np.exp(-0.5 * TAU), 0.04321)
    c43 = 0.25
    st = np.array([np.cos(c43 * TAU), -np.sin(c43 * TAU)])
    assert near(st, [0, -1])
    W = np.array([[0, -c43], [c43, 0]])
    h = 1e-5
    ds = (np.array([np.cos(c43 * (1 + h)), -np.sin(c43 * (1 + h))]) - np.array([np.cos(c43 * (1 - h)), -np.sin(c43 * (1 - h))])) / (2 * h)
    assert near(ds + W @ np.array([np.cos(c43), -np.sin(c43)]), [0, 0], 1e-8)    # s' + ωs = 0
    Om43 = curvature_forms([[(0, 0), (0, -x)], [(0, x), (0, 0)]], (x, y))
    assert Om43 == [[0, -1], [1, 0]]
    e_x = sp.Matrix([sp.cos(x), -sp.sin(x)])                                     # E₁ 在 e' 下的座標，∇'E₁ = ∂x(座標)·e'
    rot = sp.Matrix([[sp.cos(x), -sp.sin(x)], [sp.sin(x), sp.cos(x)]])
    assert near(ev(rot * e_x.diff(x), (x,), (0.7,)), [0, -1])
    s44, t44 = [x, y], [x, 3 * y]
    Fl44 = Conn.flat((x, y))
    assert near(ev(Fl44.nabla([1, 0], s44), (x, y), (0, 0)), [1, 0]) and near(ev(Fl44.nabla([1, 0], t44), (x, y), (0, 0)), [1, 0])
    assert near(ev(Fl44.nabla([0, 1], s44), (x, y), (0, 0)), [0, 1]) and near(ev(Fl44.nabla([0, 1], t44), (x, y), (0, 0)), [0, 3])
    # §11 --------------------------------------------------------------- E45–E50
    om45 = omega12((sp.Integer(1), sp.Integer(0)), (sp.Integer(0), r_), (r_, th_))
    assert om45 == (0, -1) and K_coframe((sp.Integer(1), sp.Integer(0)), (sp.Integer(0), r_), (r_, th_)) == 0
    omc = Conn.levi_civita(gp, (r_, th_)).omega_coord()
    assert sp.simplify(omc[0][1][1] + r_) == 0 and sp.simplify(omc[1][0][1] - 1 / r_) == 0 and sp.simplify(omc[1][1][0] - 1 / r_) == 0
    assert all(sp.simplify(q) == 0 for row in curvature_forms(omc, (r_, th_)) for q in row)
    assert near(ev([omc[0][1][1], omc[1][0][1], omc[1][1][0]], (r_, th_), (2, 0)), [-2, 0.5, 0.5])
    th46 = (sp.Integer(2), sp.Integer(0)), (sp.Integer(0), 2 * sp.sin(u))
    om46 = omega12(*th46, (u, v))
    assert sp.simplify(om46[0]) == 0 and sp.simplify(om46[1] + sp.cos(u)) == 0 and near(ev(om46[1], (u, v), (f3, 0)), -0.5)
    assert near(ev(d1(om46, (u, v)), (u, v), (f3, 0)), 0.86603) and sp.simplify(K_coframe(*th46, (u, v)) - sp.Rational(1, 4)) == 0
    th47 = (sp.Integer(1), sp.Integer(0)), (sp.Integer(0), 2 + sp.cos(u))
    om47 = omega12(*th47, (u, v))
    assert om47[0] == 0 and sp.simplify(om47[1] - sp.sin(u)) == 0 and near(ev(om47[1], (u, v), (f3, 0)), 0.86603)
    K47 = K_coframe(*th47, (u, v))
    assert near(ev(K47, (u, v), (f3, 0)), 0.2) and near(ev(K47, (u, v), (pi, 0)), -1)
    den = 1 - x**2 - y**2
    th48 = (2 / den, sp.Integer(0)), (sp.Integer(0), 2 / den)
    om48 = omega12(*th48, (x, y))
    assert near(ev(list(om48), (x, y), (0.5, 0)), [0, -1.3333]) and near(ev(d1(om48, (x, y)), (x, y), (0.5, 0)), -7.1111) and near(ev(K_coframe(*th48, (x, y)), (x, y), (0.3, 0.1)), -1)
    w_ = gram_schmidt([(1, 1, 0), (1, 0, 1), (0, 1, 1)])
    assert near(w_[1], [0.5, -0.5, 1]) and near(w_[2], [-2 / 3, 2 / 3, 2 / 3]) and near(w_[1] @ w_[1], 1.5) and near(w_[2] @ w_[2], 4 / 3)
    w_ = gram_schmidt([(1, 0, 2), (0, 1, 1)])
    assert near(w_[1], [-0.4, 1, 0.2]) and near(w_[1] @ w_[1], 1.2) and near(w_[1] / np.sqrt(1.2), [-0.36515, 0.91287, 0.18257])
    al50, be50, X50, Y50 = (sp.Integer(0), x), (sp.Integer(1), y), [sp.Integer(1), y], [sp.Integer(0), x]
    p50 = (1, 2)
    vals = [ev(on(a, b), (x, y), p50) for a in (al50, be50) for b in (X50, Y50)]
    assert near(vals, [2, 1, 5, 2]) and near(vals[0] * vals[3] - vals[1] * vals[2], -1) and near(ev(d1(al50, (x, y)), (x, y), p50), 1)
    assert near(ev(deriv(X50, on(al50, Y50), (x, y)) - deriv(Y50, on(al50, X50), (x, y)) - on(al50, bracket(X50, Y50, (x, y))), (x, y), p50), 1)
    omT = Tw.omega_coord()
    th_std = (sp.Integer(1), sp.Integer(0)), (sp.Integer(0), sp.Integer(1))
    assert omT[0][1] == (1, 0)                                                   # ω¹₂ = dx
    tau1 = d1(th_std[0], (x, y)) + sum(wedge(omT[0][j], th_std[j]) for j in range(2))
    tau2 = d1(th_std[1], (x, y)) + sum(wedge(omT[1][j], th_std[j]) for j in range(2))
    assert tau1 == 1 and tau2 == 0 and curvature_forms(omT, (x, y)) == [[0, 0], [0, 0]]
    # §12 --------------------------------------------------------------- E51–E55
    th51 = (1 / y, sp.Integer(0)), (sp.Integer(0), 1 / y)
    om51 = omega12(*th51, (x, y))
    assert sp.simplify(om51[0] + 1 / y) == 0 and om51[1] == 0 and near(ev(d1(th51[0], (x, y)), (x, y), (0, 2)), 0.25)
    assert near(ev(om51[0], (x, y), (0, 2)), -0.5) and near(ev(d1(om51, (x, y)), (x, y), (0, 2)), -0.25) and K_coframe(*th51, (x, y)) == -1
    F52 = frame_forms(sphere(2))
    q52 = (f3, 0.2)
    assert near(ev(F52["w12"][1], (u, v), q52), -0.5) and near(ev(F52["w13"][0], (u, v), q52), 1) and near(ev(F52["w23"][1], (u, v), q52), 0.86603)
    assert near(ev(F52["dw12"], (u, v), q52), np.sin(f3)) and near(ev(F52["w13w23"], (u, v), q52), np.sin(f3))
    assert near(ev(F52["dw12"] / wedge(F52["th1"], F52["th2"]), (u, v), q52), 0.25)
    assert near(ev(F52["e3"], (u, v), q52), sphere(2).N(*q52))                   # e₃ = 外法向
    F53 = frame_forms(saddle())
    q53 = (1, 2)
    assert near(ev(list(F53["w12"]), (u, v), q53), [0, -0.08165]) and near(ev(F53["dw12"], (u, v), q53), -np.sqrt(6) / 36) and near(-np.sqrt(6) / 36, -0.06804)
    assert near(ev(F53["w13w23"], (u, v), q53), -np.sqrt(6) / 36) and near(ev(wedge(F53["th1"], F53["th2"]), (u, v), q53), np.sqrt(6))
    assert near(ev(F53["e2"], (u, v), q53), [-0.36515, 0.91287, 0.18257]) and near(ev(F53["dw12"] / wedge(F53["th1"], F53["th2"]), (u, v), q53), -1 / 36)
    assert near(ev(F53["e3"], (u, v), q53), saddle().N(1.0, 2.0))
    hh = sp.Function("h")(x)
    thh = (sp.Integer(1), sp.Integer(0)), (sp.Integer(0), hh)
    assert sp.simplify(omega12(*thh, (x, y))[1] + hh.diff(x)) == 0 and sp.simplify(K_coframe(*thh, (x, y)) + hh.diff(x, 2) / hh) == 0
    for h_, at_, val in ((sp.cosh(x), 0.7, -1), (sp.cos(x), 0.7, 1), (x, 0.7, 0), (1 + x**2, 1.0, -1)):
        assert near(float(K_coframe((sp.Integer(1), sp.Integer(0)), (sp.Integer(0), h_), (x, y)).subs(x, at_)), val)
    assert near(float(((0 - sp.Rational(1, 2) * (sp.diff(sp.log(1 / y**2), y, 2))) * y**2).subs(y, 2)), -1)   # 共形：(K − ½Δln a)/a，平面 → 半平面
    al55 = x
    ca, sa = sp.cos(al55), sp.sin(al55)
    tb1 = tuple(ca * a + sa * b for a, b in zip(*th51))
    tb2 = tuple(-sa * a + ca * b for a, b in zip(*th51))
    om55 = omega12(tb1, tb2, (x, y))
    assert near(ev(list(om55), (x, y), (0.4, 2)), [-1.5, 0]) and sp.simplify(d1(om55, (x, y)) - d1(om51, (x, y))) == 0 and sp.simplify(K_coframe(tb1, tb2, (x, y)) + 1) == 0
    om55b = omega12(th51[1], th51[0], (x, y))                                    # 反射 e₁↔e₂
    assert sp.simplify(om55b[0] - 1 / y) == 0 and sp.simplify(K_coframe(th51[1], th51[0], (x, y)) + 1) == 0
    print("dg_core：全部驗證通過")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
