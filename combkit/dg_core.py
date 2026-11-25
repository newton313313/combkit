# 由 combkit/tools/sync_from_tu_dg.py 從 tu_dg 專案的 codes/utils/dg_core.py 複製；請改 tu_dg 那份再同步。
r"""
dg_core.py —— Tu《Differential Geometry》第 1–2 章（§1–§12）共用的數學（純 numpy／sympy，不 import manim）

（相對路徑以 manim\projects\tu_dg\codes\ 為基準。）場景裡記作 DG：from utils import dg_core as DG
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


# ============================================================================= 第 3 章（§13–§17）
# 測地線、平行移動、Exp、Lie 群、距離與體積、Gauss–Bonnet。依據 ref\ai\dg_reader_ch3.md（F1–F35 的數字都在 check_ch3() 裡）。
# 全部是 numpy 數值（不 import manim）。座標點、向量＝長度 n 的 ndarray；Gam(p) → 陣列 G[k, i, j] = Γ^k_ij(p)；gfun(p) → n×n 度量。
# 球面一律 (φ, θ)：φ＝與 +z 夾角（餘緯度）、θ＝方位角；半平面 (x, y)，y > 0；正定向＝座標序 (x¹, x²)。
#
# Christoffel 與測地線
#     christoffel_fn(g, coords)           sympy 度量 → 數值 Gam(p)；christoffel_num(gfun, p) 由度量函式中心差分
#     GAM_HP、GAM_SPHERE、GAM_POLAR       現成的 Γ（半平面、單位球 (φ,θ)、極座標 (r,θ)）；g_hp、g_sphere(p, a)、g_polar、g_disk 度量
#     fd1(c, t)、fd2(c, t)                曲線 c(t) 的一、二階中心差分
#     cov_along(Gam, c, V, t)             DV/dt = v̇ᵏ + Γᵏ_ij ċⁱ vʲ（(13.1)）；cov_accel(Gam, c, t) = c̈ + Γ ċ ċ（(14.3) 的殘差）
#     rk4(f, y0, t0, t1, n)→(ts, ys)      通用 RK4（f(t, y)）
#     geodesic(Gam, p, v, t1, n)→(ts, P, V)   測地方程 (14.3) 數值解；P[k] 是 t = ts[k] 的座標
# 平行移動
#     parallel_coord(Gam, c, v0, t0, t1, n)→(ts, V)   v̇ᵏ = −Γᵏ_ij ċⁱ vʲ
#     parallel_frame(W, v0, t0, t1, n)→(ts, V)        (14.11)：v̇ⁱ = −ω^i_j(c'(t)) vʲ，W(t) 傳回矩陣 [ω^i_j(c'(t))]
#     parallel_angle2(w12, t0, t1, alpha0, n)→(ts, α) 2 維么正框架：V = cos α e₁ + sin α e₂ 平行 ⇔ α' = ω¹₂(c'(t))
#     parallel_R3(c, Nfun, V0, t0, t1, n)→(ts, V)     ℝ³ 投影形式：V' = −⟨V, (N∘c)'⟩N（單位球即 V' = −⟨V, γ'⟩γ）
# 球面
#     sph(φ, θ, a)、e_phi(φ, θ)、e_theta(φ, θ)、latitude(φ0, n, a)   點與單位切向量（吃陣列，回傳 (...,3)）
#     exp_sphere(p, v)、exp_N(w)、exp_N_jac(w)、normal_metric_N(X)    Exp_p(v) = cos|v| p + sin|v| v̂；北極版 w ∈ ℝ²；Jacobian 3×2；法座標度量 JᵀJ
#     great_arc(a, b, n)、rot_axis(n, ang)   兩單位向量間的劣弧點列；繞軸 n 轉 ang（右手）
# 半平面 ℍ²
#     hp_geodesic_through(p, q)→(d, R)    圓心 (d, 0)、半徑 R 的半圓；垂直線傳回 (x0, inf)
#     hp_unit_geodesic(d, R, t, y0=1)     單位速率 (d + R tanh t, R sech t)；垂直線 (d, y0 eᵗ)
#     hp_arc(p, q, n)、hp_tangent(p, q)   p 到 q 的測地線段點列 (n,2)；p 點朝 q 的單位（歐氏）切向
#     hp_dist(p, q)、hp_circle(c, ρ)→(中心, 半徑)、hp_triangle(A, B, C)→(三內角, 面積)、hp_area_poly(verts)、hp_area_rect(xr, yr)
# 曲率、角度
#     kg_coord(Gam, gfun, c, t)→(κ̃_g, κ_g)   座標中的測地曲率；n 使 (T, n) 正定向
#     kg_R3(c, Nfun, t)→(κ̃_g, κ_g)          ℝ³ 曲面上：κ_g = ⟨c'', N×c'⟩/|c'|³
#     angle_fn(c1, c2)                     atan2 + unwrap（FR9）：c1、c2 是切向在 e₁、e₂ 上的分量陣列
#     secant_angles(p, L, n)→(角OA, 角AL)   17.A 的割線角：OA（t₁ = 0）、AL（t₂ = L）兩段，連續提升
#     K_torus(u, R, r)、K_ellipsoid(P, abc)、K_revolution(f, g, u)、total_K_param(P, ur, vr, n)   K 與 ∫K dA（參數式數值）
#     gb_hp_rect(x0, x1, y0, y1)、gb_cap(φ0)  Gauss–Bonnet 三項對帳的 dict（F31）
# Lie 群
#     expm(A)、hat(w)、vee(W)、comm(A, B)、Ad(g, X)、so3_inner(X, Y)；E11、E12、E21、J2；affine(b, a)、affine_ba(g)
# 距離與體積
#     curve_length(gfun, c, t0, t1, n)、detour_length(ε)、polar_frame_change(r, θ)→(A, A⁻¹)、sqrt_det_g(gfun, p)、vol_sphere(n) = |Sⁿ|
# 自我測試：check_ch3()（python utils/dg_core.py 會一起跑）


def christoffel_fn(g, coords):
    """sympy 度量 → 數值 Gam(p)，傳回 (n,n,n) 陣列 G[k,i,j] = Γ^k_ij（用上面的 christoffel）。"""
    n = len(coords)
    G = christoffel(g, coords)
    fn = sp.lambdify(coords, [sp.simplify(G[k][i][j]) for k in range(n) for i in range(n) for j in range(n)], "numpy")

    def Gam(p):
        return np.array([float(q) for q in fn(*[float(c) for c in p])], float).reshape(n, n, n)
    return Gam


def christoffel_num(gfun, p, h=1e-5):
    """度量函式 gfun(p) → p 點的 Γ[k,i,j]（中心差分）：Γ^k_ij = ½ g^{km}(∂_i g_mj + ∂_j g_mi − ∂_m g_ij)。"""
    p = np.asarray(p, float)
    n = len(p)
    dg = np.zeros((n, n, n))                                  # dg[m, i, j] = ∂_m g_ij
    for m in range(n):
        e = np.zeros(n)
        e[m] = h
        dg[m] = (np.asarray(gfun(p + e), float) - np.asarray(gfun(p - e), float)) / (2 * h)
    A = np.einsum("imj->mij", dg) + np.einsum("jmi->mij", dg) - dg
    return 0.5 * np.einsum("km,mij->kij", np.linalg.inv(np.asarray(gfun(p), float)), A)


def GAM_HP(p):
    """半平面 (dx²+dy²)/y² 的 Γ（Ex 13.7）：Γ²₁₁ = 1/y，Γ¹₁₂ = Γ¹₂₁ = −1/y，Γ²₂₂ = −1/y。"""
    G = np.zeros((2, 2, 2))
    w = 1.0 / float(p[1])
    G[0, 0, 1] = G[0, 1, 0] = -w
    G[1, 0, 0] = w
    G[1, 1, 1] = -w
    return G


def GAM_SPHERE(p):
    """單位球 (φ, θ)：Γ^φ_θθ = −sin φ cos φ，Γ^θ_φθ = Γ^θ_θφ = cot φ（半徑 a 也一樣）。"""
    G = np.zeros((2, 2, 2))
    f = float(p[0])
    G[0, 1, 1] = -np.sin(f) * np.cos(f)
    G[1, 0, 1] = G[1, 1, 0] = np.cos(f) / np.sin(f)
    return G


def GAM_POLAR(p):
    """平面極座標 (r, θ)：Γ^r_θθ = −r，Γ^θ_rθ = Γ^θ_θr = 1/r（F1）。"""
    G = np.zeros((2, 2, 2))
    r = float(p[0])
    G[0, 1, 1] = -r
    G[1, 0, 1] = G[1, 1, 0] = 1.0 / r
    return G


def g_hp(p):
    return np.eye(2) / float(p[1]) ** 2


def g_sphere(p, a=1.0):
    return np.diag([a * a, (a * np.sin(float(p[0]))) ** 2])


def g_polar(p):
    return np.diag([1.0, float(p[0]) ** 2])


def g_disk(p):
    return 4 * np.eye(2) / (1 - float(p[0]) ** 2 - float(p[1]) ** 2) ** 2


def fd1(c, t, h=1e-5):
    return (np.asarray(c(t + h), float) - np.asarray(c(t - h), float)) / (2 * h)


def fd2(c, t, h=1e-4):
    return (np.asarray(c(t + h), float) - 2 * np.asarray(c(t), float) + np.asarray(c(t - h), float)) / (h * h)


def cov_along(Gam, c, V, t, h=1e-5):
    """沿 c 的協變導數 DV/dt = v̇ᵏ + Γᵏ_ij ċⁱ vʲ（(13.1) 寫成座標框架）；c(t)、V(t) 傳回座標分量。"""
    return fd1(V, t, h) + np.einsum("kij,i,j->k", Gam(c(t)), fd1(c, t, h), np.asarray(V(t), float))


def cov_accel(Gam, c, t, h=1e-4):
    """D c'/dt = c̈ + Γ ċ ċ：測地方程 (14.3) 的殘差（0 ⇔ 測地線）。"""
    return fd2(c, t, h) + np.einsum("kij,i,j->k", Gam(c(t)), fd1(c, t, h * 0.1), fd1(c, t, h * 0.1))


def rk4(f, y0, t0, t1, n=400):
    ts = np.linspace(t0, t1, n + 1)
    ys = np.empty((n + 1, len(y0)))
    ys[0] = np.asarray(y0, float)
    h = (t1 - t0) / n
    for k in range(n):
        tk, yk = ts[k], ys[k]
        k1 = f(tk, yk)
        k2 = f(tk + h / 2, yk + h / 2 * k1)
        k3 = f(tk + h / 2, yk + h / 2 * k2)
        k4 = f(tk + h, yk + h * k3)
        ys[k + 1] = yk + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return ts, ys


def geodesic(Gam, p, v, t1, n=400, t0=0.0):
    """測地方程 (14.3) ÿᵏ + Γᵏ_ij ẏⁱ ẏʲ = 0，初值 (p, v)；傳回 ts、位置 P (n+1, dim)、速度 V (n+1, dim)。"""
    p, v = np.asarray(p, float), np.asarray(v, float)
    m = len(p)

    def f(_, s):
        q, w = s[:m], s[m:]
        return np.concatenate([w, -np.einsum("kij,i,j->k", Gam(q), w, w)])
    ts, ys = rk4(f, np.concatenate([p, v]), t0, t1, n)
    return ts, ys[:, :m], ys[:, m:]


def parallel_coord(Gam, c, v0, t0, t1, n=400, h=1e-5):
    """沿 c 平行移動（座標形式）：v̇ᵏ = −Γᵏ_ij ċⁱ vʲ；傳回 ts、V (n+1, dim)。"""
    return rk4(lambda s, w: -np.einsum("kij,i,j->k", Gam(c(s)), fd1(c, s, h), w), np.asarray(v0, float), t0, t1, n)


def parallel_frame(W, v0, t0, t1, n=400):
    """(14.11) 框架形式：v̇ⁱ + Σ_j ω^i_j(c'(t)) vʲ = 0；W(t) 傳回矩陣 [ω^i_j(c'(t))]（列 i、行 j）。"""
    return rk4(lambda s, w: -np.asarray(W(s), float) @ w, np.asarray(v0, float), t0, t1, n)


def parallel_angle2(w12, t0, t1, alpha0=0.0, n=400):
    """2 維么正框架：V = cos α e₁ + sin α e₂ 平行 ⇔ α' = ω¹₂(c'(t))；w12(t) 傳回 ω¹₂(c'(t))；傳回 ts、α (n+1,)。"""
    ts, ys = rk4(lambda s, a: np.array([float(w12(s))]), [alpha0], t0, t1, n)
    return ts, ys[:, 0]


def parallel_R3(c, Nfun, V0, t0, t1, n=400, h=1e-5):
    """ℝ³ 中曲面上的平行移動：DV/dt = pr(V') = 0 ⇔ V' = −⟨V, (N∘c)'⟩N。c(t) ∈ ℝ³，Nfun(p) 單位法向。"""
    def f(s, V):
        N = np.asarray(Nfun(c(s)), float)
        dN = (np.asarray(Nfun(c(s + h)), float) - np.asarray(Nfun(c(s - h)), float)) / (2 * h)
        return -np.dot(V, dN) * N
    return rk4(f, np.asarray(V0, float), t0, t1, n)


# ----------------------------------------------------------------------------- 球面
def sph(phi, theta, a=1.0):
    phi, theta = np.asarray(phi, float), np.asarray(theta, float)
    return a * np.stack(np.broadcast_arrays(np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)), -1)


def e_phi(phi, theta):
    phi, theta = np.asarray(phi, float), np.asarray(theta, float)
    return np.stack(np.broadcast_arrays(np.cos(phi) * np.cos(theta), np.cos(phi) * np.sin(theta), -np.sin(phi)), -1)


def e_theta(phi, theta):
    phi, theta = np.asarray(phi, float), np.asarray(theta, float)
    return np.stack(np.broadcast_arrays(-np.sin(theta), np.cos(theta), 0 * phi + 0 * theta), -1)


def latitude(phi0, n=121, a=1.0):
    return sph(phi0, np.linspace(0, TAU, n), a)


def exp_sphere(p, v):
    """單位球 Exp_p(v) = cos|v| p + sin|v| v/|v|（v ⊥ p；v 可以是 (...,3) 陣列）。"""
    p, v = np.asarray(p, float), np.asarray(v, float)
    r = np.linalg.norm(v, axis=-1, keepdims=True)
    safe = np.where(r < 1e-15, 1.0, r)
    return np.cos(r) * p + np.where(r < 1e-15, 0.0, np.sin(r) / safe) * v


def exp_N(w):
    """北極 N = (0,0,1) 的 Exp：w = (w₁, w₂) ∈ T_N S² ≅ ℝ²（吃 (...,2)）。"""
    w = np.asarray(w, float)
    return exp_sphere(np.array([0.0, 0.0, 1.0]), np.concatenate([w, np.zeros(w.shape[:-1] + (1,))], -1))


def exp_N_jac(w, h=1e-6):
    """(Exp_N)_* 在 w 的 3×2 Jacobian（中心差分；行 0 = ∂/∂w₁）。"""
    w = np.asarray(w, float)
    return np.column_stack([(exp_N(w + h * e) - exp_N(w - h * e)) / (2 * h) for e in np.eye(2)])


def normal_metric_N(X):
    """北極法座標 X = (X₁, X₂) 的度量 g = JᵀJ（F16：g₁₁ 徑向 1，切向 (sin r / r)²）。"""
    J = exp_N_jac(X)
    return J.T @ J


def great_arc(a, b, n=61):
    """兩單位向量 a、b 間的劣弧點列 (n,3)。"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    om = np.arccos(np.clip(a @ b, -1, 1))
    if om < 1e-12:
        return np.repeat(a[None], n, 0)
    s = np.linspace(0, 1, n)[:, None]
    return (np.sin((1 - s) * om) * a + np.sin(s * om) * b) / np.sin(om)


def hat(w):
    w = np.asarray(w, float)
    return np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])


def vee(W):
    W = np.asarray(W, float)
    return np.array([W[2, 1], W[0, 2], W[1, 0]])


def expm(A):
    """矩陣指數（scipy 有就用；沒有就縮放平方＋級數）。"""
    A = np.asarray(A, float)
    try:
        from scipy.linalg import expm as _e
        return _e(A)
    except ImportError:                                       # pragma: no cover
        k = max(0, int(np.ceil(np.log2(max(np.linalg.norm(A, 1), 1e-16)))) + 1)
        B = A / 2**k
        out, term = np.eye(len(A)), np.eye(len(A))
        for m in range(1, 20):
            term = term @ B / m
            out = out + term
        for _ in range(k):
            out = out @ out
        return out


def rot_axis(n, ang):
    n = np.asarray(n, float)
    return expm(ang * hat(n / np.linalg.norm(n)))


def comm(A, B):
    A, B = np.asarray(A, float), np.asarray(B, float)
    return A @ B - B @ A


def Ad(g, X):
    g = np.asarray(g, float)
    return g @ np.asarray(X, float) @ np.linalg.inv(g)


def so3_inner(X, Y):
    """𝔰𝔬(3) 的雙不變內積 ⟨X, Y⟩ = −½ tr(XY)（＝軸向量內積，F21）。"""
    return float(-0.5 * np.trace(np.asarray(X, float) @ np.asarray(Y, float)))


E11 = np.array([[1.0, 0.0], [0.0, 0.0]])
E12 = np.array([[0.0, 1.0], [0.0, 0.0]])
E21 = np.array([[0.0, 0.0], [1.0, 0.0]])
J2 = np.array([[0.0, -1.0], [1.0, 0.0]])


def affine(b, a):
    """ax+b 群的元素 [[a, b], [0, 1]]（a > 0）；畫成半平面的點 (x, y) = (b, a)。"""
    return np.array([[float(a), float(b)], [0.0, 1.0]])


def affine_ba(g):
    return np.array([g[0, 1], g[0, 0]])


# ----------------------------------------------------------------------------- 半平面
def hp_geodesic_through(p, q):
    """過 p、q 的半平面測地線：(d, R) 是圓心 (d, 0)、半徑 R 的半圓；垂直線傳回 (x0, inf)。"""
    (px, py), (qx, qy) = p, q
    if abs(qx - px) < 1e-12:
        return float(px), np.inf
    d = (qx * qx + qy * qy - px * px - py * py) / (2 * (qx - px))
    return float(d), float(np.hypot(px - d, py))


def hp_unit_geodesic(d, R, t, y0=1.0):
    """單位速率參數化：(d + R tanh t, R sech t)；垂直線 R = inf 時 (d, y0 eᵗ)。吃陣列 t，傳回 (...,2)。"""
    t = np.asarray(t, float)
    if np.isinf(R):
        return np.stack(np.broadcast_arrays(d + 0 * t, y0 * np.exp(t)), -1)
    return np.stack([d + R * np.tanh(t), R / np.cosh(t)], -1)


def hp_arc(p, q, n=81):
    """p 到 q 的測地線段點列 (n,2)（半圓用圓心角等分，垂直線用 log y 等分）。"""
    d, R = hp_geodesic_through(p, q)
    s = np.linspace(0, 1, n)
    if np.isinf(R):
        return np.stack([np.full(n, float(p[0])), np.exp(np.log(p[1]) + s * (np.log(q[1]) - np.log(p[1])))], -1)
    a0, a1 = np.arctan2(p[1], p[0] - d), np.arctan2(q[1], q[0] - d)
    a = a0 + s * (a1 - a0)
    return np.stack([d + R * np.cos(a), R * np.sin(a)], -1)


def hp_tangent(p, q):
    """p 點上、朝 q 走的測地線單位切向（歐氏長度 1；共形，角度與雙曲相同）。"""
    d, R = hp_geodesic_through(p, q)
    if np.isinf(R):
        return np.array([0.0, np.sign(q[1] - p[1])])
    a0, a1 = np.arctan2(p[1], p[0] - d), np.arctan2(q[1], q[0] - d)
    return np.sign(a1 - a0) * np.array([-np.sin(a0), np.cos(a0)])


def hp_dist(p, q):
    """cosh d = 1 + |p − q|² / (2 p_y q_y)。"""
    p, q = np.asarray(p, float), np.asarray(q, float)
    return float(np.arccosh(1 + np.sum((p - q) ** 2) / (2 * p[1] * q[1])))


def hp_circle(c, rho):
    """以 c 為心、雙曲半徑 ρ 的圓：歐氏圓心 (c_x, c_y cosh ρ)、歐氏半徑 c_y sinh ρ。"""
    return np.array([c[0], c[1] * np.cosh(rho)]), float(c[1] * np.sinh(rho))


def hp_triangle(A, B, C):
    """雙曲（測地）三角形 → (β_A, β_B, β_C), 面積 π − Σβ（Cor 17.8）。"""
    P = [np.asarray(A, float), np.asarray(B, float), np.asarray(C, float)]
    bs = []
    for i in range(3):
        u1, u2 = hp_tangent(P[i], P[(i + 1) % 3]), hp_tangent(P[i], P[(i + 2) % 3])
        bs.append(float(np.arccos(np.clip(u1 @ u2, -1, 1))))
    return tuple(bs), float(np.pi - sum(bs))


def hp_area_poly(verts, n=401):
    """測地多邊形的雙曲面積 |∮ dx / y|（Green：∫∫ dx dy / y² = ∮ dx / y，逆時針）。"""
    tot = 0.0
    for i in range(len(verts)):
        pts = hp_arc(verts[i], verts[(i + 1) % len(verts)], n)
        xm, ym = 0.5 * (pts[1:, 0] + pts[:-1, 0]), 0.5 * (pts[1:, 1] + pts[:-1, 1])
        dx = np.diff(pts[:, 0])
        tot += float(np.sum(dx / ym)) if xm.size else 0.0
    return abs(tot)


def hp_area_rect(xr, yr):
    return float((xr[1] - xr[0]) * (1 / yr[0] - 1 / yr[1]))


# ----------------------------------------------------------------------------- 測地曲率、角度函數
def kg_coord(Gam, gfun, c, t, h=1e-4):
    """座標中的測地曲率 → (κ̃_g ≥ 0, 有號 κ_g)。DT/ds = (A − ⟨A,ċ⟩ċ/|ċ|²)/|ċ|²，A = cov_accel；
    n = T 在度量中轉 +90°（(T, n) 與座標序同向），κ_g = ⟨DT/ds, n⟩。"""
    p = np.asarray(c(t), float)
    g = np.asarray(gfun(p), float)
    cd = fd1(c, t, h * 0.1)
    A = cov_accel(Gam, c, t, h)
    s2 = cd @ g @ cd
    DT = (A - (A @ g @ cd) / s2 * cd) / s2
    Tl = g @ (cd / np.sqrt(s2))
    n_ = np.array([-Tl[1], Tl[0]]) / np.sqrt(np.linalg.det(g))
    return float(np.sqrt(max(DT @ g @ DT, 0.0))), float(DT @ g @ n_)


def kg_R3(c, Nfun, t, h=1e-4):
    """ℝ³ 曲面上的測地曲率 → (κ̃_g, κ_g)，κ_g = ⟨c'', N×c'⟩/|c'|³（n = N×T，外法向 N 時與 kg_coord 同號）。"""
    cd, cdd = fd1(c, t, h * 0.1), fd2(c, t, h)
    N = np.asarray(Nfun(c(t)), float)
    k = float(cdd @ np.cross(N, cd) / np.linalg.norm(cd) ** 3)
    return abs(k), k


def angle_fn(c1, c2):
    """角度函數（§17.2，FR9）：切向在 e₁、e₂ 上的分量陣列 → atan2 再 unwrap 的連續提升。"""
    return np.unwrap(np.arctan2(np.asarray(c2, float), np.asarray(c1, float)))


def secant_angles(p, L, n=400, h=1e-6):
    """17.A：閉曲線 p(t)（t ∈ [0, L]，p(0) = p(L) = O）的割線角。OA 段 t₁ = 0、t₂: 0 → L；AL 段 t₂ = L、t₁: 0 → L。
    傳回 (angOA, angAL)，各 (n+1,)，從切向角 ζ(0) 起連續提升（AL 接在 OA 後面）。"""
    tan0 = fd1(p, 0.0, h)
    tanL = fd1(p, L, h)
    s = np.linspace(0, L, n + 1)
    vOA = [tan0] + [np.asarray(p(q), float) - np.asarray(p(0.0), float) for q in s[1:-1]] + [-tan0]
    vAL = [-tan0] + [np.asarray(p(L), float) - np.asarray(p(q), float) for q in s[1:-1]] + [tanL]
    V = np.array(vOA + vAL)
    ang = angle_fn(V[:, 0], V[:, 1])
    return ang[: n + 1], ang[n + 1:]


# ----------------------------------------------------------------------------- Gauss 曲率、Gauss–Bonnet
def K_torus(u_, R=2.0, r=1.0):
    u_ = np.asarray(u_, float)
    return np.cos(u_) / (r * (R + r * np.cos(u_)))


def K_ellipsoid(P, abc=(1.0, 1.0, 2.0)):
    """x²/a² + y²/b² + z²/c² = 1 上的 K = 1 / (a²b²c² (x²/a⁴ + y²/b⁴ + z²/c⁴)²)；P 是 (...,3)。"""
    P = np.asarray(P, float)
    a, b, c = abc
    q = P[..., 0] ** 2 / a**4 + P[..., 1] ** 2 / b**4 + P[..., 2] ** 2 / c**4
    return 1.0 / ((a * b * c) ** 2 * q * q)


def K_revolution(f, g, u_, h=1e-4):
    """旋轉面 (f(u) cos v, f(u) sin v, g(u))：K = g'(f'g'' − f''g') / (f (f'² + g'²)²)；f、g 是吃 float 的函式。"""
    f1, g1, f2, g2 = fd1(f, u_, h * 0.1), fd1(g, u_, h * 0.1), fd2(f, u_, h), fd2(g, u_, h)
    return float(g1 * (f1 * g2 - f2 * g1) / (f(u_) * (f1 * f1 + g1 * g1) ** 2))


def total_K_param(P, ur, vr, n=120, h=1e-4):
    """參數曲面 P(U, V) → (...,3)（吃陣列）的 ∫K dA（中心差分算 E,F,G、e,f,g；與法向號無關）。"""
    def KdA(U, V):
        r_u = (P(U + h, V) - P(U - h, V)) / (2 * h)
        r_v = (P(U, V + h) - P(U, V - h)) / (2 * h)
        r_uu = (P(U + h, V) - 2 * P(U, V) + P(U - h, V)) / h**2
        r_vv = (P(U, V + h) - 2 * P(U, V) + P(U, V - h)) / h**2
        r_uv = (P(U + h, V + h) - P(U + h, V - h) - P(U - h, V + h) + P(U - h, V - h)) / (4 * h * h)
        Nn = np.cross(r_u, r_v)
        W = np.linalg.norm(Nn, axis=-1)
        Nn = Nn / W[..., None]
        e_, f_, g_ = _dot(r_uu, Nn), _dot(r_uv, Nn), _dot(r_vv, Nn)
        return (e_ * g_ - f_ * f_) / W
    return gauss2(KdA, ur, vr, n)


def gb_hp_rect(x0, x1, y0, y1):
    """半平面矩形 [x0,x1]×[y0,y1]（逆時針）的 Thm 17.5 三項：∫κ_g ds = 2π − Σε − ∫K vol。"""
    L_bot, L_top, L_side = (x1 - x0) / y0, (x1 - x0) / y1, float(np.log(y1 / y0))
    int_kg = L_bot * 1.0 + L_top * (-1.0)
    eps = [np.pi / 2] * 4
    int_K = -hp_area_rect((x0, x1), (y0, y1))
    return dict(kg=(1.0, 0.0, -1.0, 0.0), lengths=(L_bot, L_side, L_top, L_side), int_kg=int_kg, eps=eps,
                int_K=int_K, rhs=TAU - sum(eps) - int_K)


def gb_cap(phi0):
    """單位球北冠 φ ≤ φ0：∫κ_g = 2π sin φ0 cot φ0、∫K = 2π(1 − cos φ0)；FR8 用 (e_φ, e_θ) 時 ∫ω¹₂ = −2π cos φ0。"""
    int_kg = TAU * np.sin(phi0) * np.cos(phi0) / np.sin(phi0)
    int_K = TAU * (1 - np.cos(phi0))
    return dict(int_kg=float(int_kg), int_K=float(int_K), rhs=float(TAU - int_K), int_w12=float(-TAU * np.cos(phi0)))


# ----------------------------------------------------------------------------- 距離、體積
def curve_length(gfun, c, t0, t1, n=200, h=1e-6):
    """ℓ(c) = ∫ √(ċᵀ g ċ) dt（Gauss–Legendre；c(t) 傳回座標）。"""
    xs, ws = np.polynomial.legendre.leggauss(n)
    mid, half = 0.5 * (t0 + t1), 0.5 * (t1 - t0)
    tot = 0.0
    for xk, wk in zip(xs, ws):
        tk = mid + half * xk
        cd = fd1(c, tk, h)
        tot += wk * np.sqrt(cd @ np.asarray(gfun(c(tk)), float) @ cd)
    return float(half * tot)


def detour_length(eps):
    """挖洞平面 (−1,−1) → (1,1)：沿對角線走、繞原點半徑 ε 的半圓；長度 2(√2 − ε) + π ε ↓ 2√2（Ex 16.3）。"""
    return float(2 * (np.sqrt(2) - eps) + np.pi * eps)


def polar_frame_change(r, th):
    """(∂_r, ∂_θ) = (∂_x, ∂_y) A：A = [[cos θ, −r sin θ], [sin θ, r cos θ]]；傳回 (A, A⁻¹)，θ̄ = A⁻¹θ（Prop 16.7）。"""
    A = np.array([[np.cos(th), -r * np.sin(th)], [np.sin(th), r * np.cos(th)]])
    return A, np.linalg.inv(A)


def sqrt_det_g(gfun, p):
    return float(np.sqrt(np.linalg.det(np.asarray(gfun(p), float))))


def vol_sphere(n):
    """|Sⁿ| = 2π^{(n+1)/2} / Γ((n+1)/2)：|S¹| = 2π、|S²| = 4π、|S³| = 2π²、|S⁴| = 8π²/3。"""
    import math
    return float(2 * np.pi ** ((n + 1) / 2) / math.gamma((n + 1) / 2))


# ----------------------------------------------------------------------------- 第 3 章自我測試
def check_ch3():
    cnt = [0]

    def ok(cond, tag):
        assert cond, tag
        cnt[0] += 1

    pi = np.pi
    # F1：極座標單位圓 V = ∂r → DV/dt = ∂θ
    cF1 = lambda s: np.array([1.0, s])  # noqa: E731
    D1 = cov_along(GAM_POLAR, cF1, lambda s: np.array([1.0, 0.0]), pi / 3)
    ok(near(D1, [0, 1]), "F1 DV/dt")
    th = pi / 3
    to_xy = lambda r, q, w: w[0] * np.array([np.cos(q), np.sin(q)]) + w[1] * r * np.array([-np.sin(q), np.cos(q)])  # noqa: E731
    ok(near(to_xy(1, th, D1), [-0.8660, 0.5000]), "F1 xy")
    ok(near(to_xy(1, th, cov_along(GAM_POLAR, cF1, lambda s: np.array([0.0, 1.0]), th)), [-0.5, -0.8660]), "F1 W")
    ok(near(christoffel_num(g_polar, (2.0, 0.3)), GAM_POLAR((2.0, 0.3)), 1e-6), "F1 Γ 差分")
    # F2：緯線 φ0 = π/3 弧長參數
    f0 = pi / 3
    gam = lambda s: sph(f0, s / np.sin(f0))  # noqa: E731
    acc = fd2(gam, 0.4)
    Nn = gam(0.4)
    ok(near(np.linalg.norm(acc), 1.1547) and near(abs(acc @ Nn), 1.0), "F2 |γ''|")
    prj = pr(Nn, acc)
    ok(near(np.linalg.norm(prj), 0.5774) and prj[2] > 0, "F2 pr")
    # F3：半平面縮放
    for lam in (0.5, 2.0, 3.0):
        p0 = np.array([0.7, 1.3])
        ok(near(lam**2 * GAM_HP(lam * p0), lam * GAM_HP(p0), 1e-12), "F3 縮放")
    ok(near(GAM_HP((0, 2))[1, 0, 0], 0.5) and near(GAM_HP((0, 4))[1, 0, 0], 0.25), "F3 Γ²₁₁")
    ok(near(np.linalg.norm(np.diag([2.0, 1.0]) @ [1, 0]), 2), "F3 非等距")
    # F4：Ex 13.7 表
    Ghp = christoffel_fn(sp.eye(2) / y**2, (x, y))
    ok(near(Ghp((0.3, 2.0)), GAM_HP((0.3, 2.0)), 1e-12), "F4 表")
    G4 = GAM_HP((0, 2))
    ok(near([G4[1, 0, 0], G4[0, 0, 1], G4[0, 1, 0], G4[1, 1, 1], G4[0, 0, 0], G4[1, 0, 1], G4[0, 1, 1]],
            [0.5, -0.5, -0.5, -0.5, 0, 0, 0]) and near(G4, G4.transpose(0, 2, 1)), "F4 值、對稱")
    ok(near(christoffel_num(g_hp, (0.3, 2.0)), G4, 1e-6), "F4 差分")
    # F5：環面、球面
    Gt = christoffel_fn(sp.diag(1, (2 + sp.cos(u)) ** 2), (u, v))((pi / 3, 0.0))
    ok(near(Gt[0, 1, 1], 2.1651) and near(Gt[1, 0, 1], -0.3464) and near(Gt[0, 0, 0], 0), "F5 環面")
    Gs = GAM_SPHERE((pi / 4, 0))
    ok(near(Gs[0, 1, 1], -0.5) and near(Gs[1, 0, 1], 1.0), "F5 球")
    ok(near(christoffel_num(g_sphere, (pi / 4, 0.2)), Gs, 1e-6), "F5 差分")
    # F6：Poincaré 圓盤
    Gd = christoffel_fn(4 * sp.eye(2) / (1 - x**2 - y**2) ** 2, (x, y))
    a6, b6 = Gd((0.5, 0.0)), Gd((0.3, 0.4))
    ok(near([a6[0, 0, 0], a6[0, 1, 1], a6[1, 0, 1]], [1.3333, -1.3333, 1.3333]) and near(a6[1, 0, 0], 0), "F6 (0.5,0)")
    ok(near(b6[0, 0, 0], 0.8) and near(b6[1, 0, 0], -1.0667), "F6 (0.3,0.4)")
    ok(near(christoffel_num(g_disk, (0.3, 0.4)), b6, 1e-5), "F6 差分")
    # F7：大圓 a = 2、緯線 π/6、半平面單位速率
    gc = lambda s: 2 * np.array([np.cos(s / 2), np.sin(s / 2), 0.0])  # noqa: E731
    a7 = fd2(gc, 0.7)
    ok(near(np.linalg.norm(a7), 0.5) and near(np.linalg.norm(pr(gc(0.7), a7)), 0), "F7 大圓")
    ok(near(kg_R3(lambda s: sph(pi / 6, s), lambda q: q, 0.3)[0], 1.7321), "F7 緯線")
    ok(near(np.linalg.norm(fd1(lambda s: hp_unit_geodesic(0, 1, s), 0.8)) / hp_unit_geodesic(0, 1, 0.8)[1], 1), "F7 速率")
    # F8：重參數化殘差
    r8 = cov_accel(GAM_HP, lambda s: np.array([0.0, np.exp(s * s)]), 1.0)
    ok(near(r8, [0, 2 * np.e], 2e-4) and near(2 * np.e, 5.4366), "F8 u=t²")
    ok(near(cov_accel(GAM_HP, lambda s: np.array([0.0, np.exp(3 * s + 1)]), 0.3), [0, 0], 5e-4), "F8 u=3t+1")
    ok(near(geodesic(GAM_HP, (0, 1), (0, 2), 0.5)[1][-1], [0, np.e]) and near(np.e, 2.7183), "F8 γ_2v")
    # F9：測地方程數值解
    ok(near(geodesic(GAM_HP, (0, 1), (1, 0), 1.0)[1][-1], [0.7616, 0.6481]), "F9 半平面")
    ts9, P9, _ = geodesic(GAM_SPHERE, (pi / 4, 0), (0, np.sqrt(2)), pi, n=2000)
    ok(near(P9[1000], [1.5708, 1.5708]) and near(P9[-1], [2.3562, 3.1416]), "F9 球")
    X9 = sph(P9[::250, 0], P9[::250, 1])
    nrm = np.cross(X9[0], X9[2])
    ok(len(X9) == 9 and np.max(np.abs(X9 @ (nrm / np.linalg.norm(nrm)))) < 1e-8, "F9 大圓平面")
    # F10：過 (0,1)、(1,1) 的測地線；不交 x = 0 的族
    d10, R10 = hp_geodesic_through((0, 1), (1, 1))
    ok(near([d10, R10, 1 / R10], [0.5, 1.1180, 0.8944]), "F10 d,R,k")
    q10 = lambda s: hp_unit_geodesic(d10, R10, s)  # noqa: E731
    xd, yy = fd1(q10, 0.3), q10(0.3)
    ok(near(xd[0], yy[1] ** 2 / R10) and near(xd @ xd, yy[1] ** 2), "F10 (14.8)(14.7)")
    ok(near(hp_geodesic_through((1, 1), (2, np.sqrt(2)))[1], 1.4142) and near(2 - np.sqrt(2), 0.5858), "F10 d=2")
    ok(near(hp_geodesic_through((1, 1), (1.6, 0.8)), [1, 1]), "F10 d=1")
    k_, y_ = sp.symbols("k y_", positive=True)
    ok(sp.simplify(sp.diff(y_ * sp.sqrt(1 - k_**2 * y_**2), y_) * y_ * sp.sqrt(1 - k_**2 * y_**2) - (y_ - 2 * k_**2 * y_**3)) == 0, "F10 Problem 14.1")
    # F11：緯線 π/6 平行移動
    f11 = pi / 6
    L11 = TAU * np.sin(f11)
    _, al = parallel_angle2(lambda s: -np.cos(f11) / np.sin(f11), 0, L11)
    ok(near(L11, 3.1416) and near(al[-1], -5.4414) and near(al[-1] + TAU, 0.8418) and near(TAU * (1 - np.cos(f11)), 0.8418), "F11 框架")
    _, V11 = parallel_R3(lambda s: sph(f11, s / np.sin(f11)), lambda q: q / np.linalg.norm(q), e_phi(f11, 0), 0, L11, n=800)
    end = V11[-1]
    ok(near(np.arctan2(end @ e_theta(f11, TAU), end @ e_phi(f11, TAU)), 0.8418, 2e-4), "F11 ℝ³")
    _, Vfr = parallel_frame(lambda s: np.array([[0, -np.cos(f11) / np.sin(f11)], [np.cos(f11) / np.sin(f11), 0]]), [1, 0], 0, L11)
    ok(near(np.arctan2(Vfr[-1, 1], Vfr[-1, 0]), 0.8418, 2e-4), "F11 (14.11) 矩陣")
    # F12：半平面水平線
    _, V12 = parallel_coord(GAM_HP, lambda s: np.array([s, 1.0]), (1, 0), 0, 3)
    ok(near(V12[-1], [-0.9900, -0.1411]), "F12 y=1")
    _, V12b = parallel_coord(GAM_HP, lambda s: np.array([s, 2.0]), (2, 0), 0, 3)
    ok(near(V12b[-1, 0] / 2, 0.0707), "F12 y=2")
    _, e1 = parallel_coord(GAM_HP, lambda s: np.array([s, 1.0]), (1, 0), 0, 3)
    _, e2 = parallel_coord(GAM_HP, lambda s: np.array([s, 1.0]), (0, 1), 0, 3)
    ok(near(np.linalg.det(np.column_stack([e1[-1], e2[-1]])), 1), "F12 det")
    # F13：緯線 π/3 反向、保角；Ex 14.17
    f13 = pi / 3
    L13 = TAU * np.sin(f13)
    cc = lambda s: sph(f13, s / np.sin(f13))  # noqa: E731
    Nf = lambda q: q / np.linalg.norm(q)  # noqa: E731
    _, Va = parallel_R3(cc, Nf, e_phi(f13, 0), 0, L13, n=800)
    W0 = (e_phi(f13, 0) + e_theta(f13, 0)) / np.sqrt(2)
    _, Wa = parallel_R3(cc, Nf, W0, 0, L13, n=800)
    ok(near(L13, 5.4414) and near(Va[-1] @ Va[0], -1, 1e-4) and near(np.linalg.norm(Va[-1]), 1, 1e-6), "F13 反向")
    ok(near(np.degrees(np.arccos(Va[-1] @ Wa[-1])), 45, 1e-3), "F13 45 度")
    th3 = pi / 3
    _, s1 = parallel_R3(lambda s: sph(s, 0.0), Nf, (1, 0, 0), 0, pi / 2)
    _, s2 = parallel_R3(lambda s: sph(pi / 2, s), Nf, s1[-1], 0, th3)
    _, s3 = parallel_R3(lambda s: sph(pi / 2 - s, th3), Nf, s2[-1], 0, pi / 2)
    ok(near(np.arctan2(s3[-1, 1], s3[-1, 0]), 1.0472, 1e-4) and near(th3 + pi / 2 + pi / 2 - pi, 1.0472), "F13 Ex 14.17")
    # F14：Exp
    ok(near(exp_N((1, 1)), [0.6985, 0.6985, 0.1559]) and near(exp_N((pi, 0)), [0, 0, -1]), "F14 球")
    vF = np.array([0.6, -0.8])
    ok(near(exp_N(0.7 * vF), sph(0.7, np.arctan2(vF[1], vF[0]))), "F14 大圓")
    ok(near(geodesic(GAM_HP, (0, 1), (0, 1), 1)[1][-1], [0, 2.7183]) and near(geodesic(GAM_HP, (0, 1), (1, 0), 1)[1][-1], [0.7616, 0.6481]), "F14 半平面")
    # F15：Jacobian
    ok(near(exp_N_jac((1e-7, 0))[:2], np.eye(2), 1e-6), "F15 w→0")
    J15 = exp_N_jac((pi / 2, 0))
    ok(near(np.linalg.norm(J15[:, 0]), 1) and near(np.linalg.norm(J15[:, 1]), 0.6366), "F15 π/2")
    ok(near(np.linalg.norm(exp_N_jac((pi, 0))[:, 1]), 0) and near(np.linalg.norm(exp_N_jac((1, 0))[:, 1]), 0.8415), "F15 π、1")
    # F16：法座標
    g16 = normal_metric_N((0.3, 0))
    ok(near(g16, [[1, 0], [0, 0.9704]]) and near(1 - 0.3**2 / 3, 0.9700), "F16 g")
    hh = 1e-3
    dgk = [(normal_metric_N(hh * e) - normal_metric_N(-hh * e)) / (2 * hh) for e in np.eye(2)]
    ok(near(dgk, np.zeros((2, 2, 2)), 1e-5), "F16 ∂g(0)=0")
    ok(near(GAM_SPHERE((0.1, 0))[1, 0, 1], 9.9666), "F16 cot 0.1")
    # F17：ax+b 群
    g0 = affine(1, 2)
    ok(near(affine_ba(g0 @ expm(E11)), [1, 5.4366]) and near(affine_ba(g0 @ expm(E12)), [3, 2]), "F17 流線")
    _, cs = rk4(lambda s, w: (w.reshape(2, 2) @ E12).ravel(), g0.ravel(), 0, 1)
    ok(near(cs[-1].reshape(2, 2), g0 @ expm(E12)), "F17 ODE")
    hg = affine(-0.4, 0.7)
    ok(near(hg @ (g0 @ expm(0.6 * E11)), (hg @ g0) @ expm(0.6 * E11), 1e-12), "F17 左平移")
    # F18：exp
    ok(near(expm(pi / 3 * J2), [[0.5, -0.8660], [0.8660, 0.5]]), "F18 SO(2)")
    ok(near(rot_axis((1, 1, 1), TAU / 3), [[0, 0, 1], [1, 0, 0], [0, 1, 0]]), "F18 SO(3)")
    ok(near(expm(E12 + E21), [[1.5431, 1.1752], [1.1752, 1.5431]]) and near(expm(E12), [[1, 1], [0, 1]]), "F18 SL(2)")
    ok(near(expm(E12) @ expm(E21), [[2, 1], [1, 1]]) and not near(expm(E12) @ expm(E21), expm(E12 + E21)), "F18 不交換")
    rng = np.random.default_rng(0)
    trs = []
    for _ in range(4000):
        a_, b_, c_ = rng.normal(0, 2, 3)
        trs.append(np.trace(expm(np.array([[a_, b_], [c_, -a_]]))))
    ok(min(trs) >= -2 - 1e-9, "F18 tr ≥ −2")
    X18 = rng.normal(size=(3, 3))
    ok(near(expm(0.7 * X18), expm(0.3 * X18) @ expm(0.4 * X18), 1e-9), "F18 (iii)")
    # F19：det∘exp = exp∘tr
    A19 = np.array([[1.0, 2.0], [3.0, 4.0]])
    ok(near(np.linalg.det(expm(A19)), 148.4132, 1e-3) and near(np.exp(np.trace(A19)), 148.4132, 1e-3), "F19")
    hh = 1e-6
    ok(near((np.linalg.det(np.eye(2) + hh * A19) - np.linalg.det(np.eye(2) - hh * A19)) / (2 * hh), 5), "F19 det_* = tr")
    # F20：Ad
    ok(near(Ad(expm(0.5 * E12), E21), [[0.5, -0.25], [1, -0.5]]), "F20 t=0.5")
    hh = 1e-5
    dAd = (Ad(expm(hh * E12), E21) - Ad(expm(-hh * E12), E21)) / (2 * hh)
    ok(near(dAd, [[1, 0], [0, -1]]) and near(comm(E12, E21), [[1, 0], [0, -1]]), "F20 [A,B]")
    # F21：雙不變
    X21, Y21, Z21 = hat((1, 2, 0)), hat((0, 1, 3)), hat((2, 0, 1))
    ok(near(so3_inner(comm(X21, Y21), Z21), 13) and near(so3_inner(X21, comm(Y21, Z21)), 13), "F21 13")
    ok(near(np.linalg.det(np.array([[1, 2, 0], [0, 1, 3], [2, 0, 1]], float)), 13) and near(vee(comm(X21, Y21)), np.cross((1, 2, 0), (0, 1, 3))), "F21 det、叉積")
    Rr = rot_axis(rng.normal(size=3), 1.234)
    ok(near(so3_inner(Ad(Rr, X21), Ad(Rr, Z21)), so3_inner(X21, Z21)), "F21 Ad 不變")
    ok(near(comm(E11, E12), E12), "F21 [A,B]=B")
    gA = Ad(affine(1, 1), E11)                                # ‖Ad(g)A‖² 用 A、B 為么正基
    ok(near(gA[0, 0] ** 2 + gA[0, 1] ** 2, 2), "F21 非 Ad 不變")
    # F22：自然性
    fR = rot_axis((0, 1, 0), pi / 2)
    N0, v22 = np.array([0.0, 0.0, 1.0]), np.array([0.0, 1.0, 0.0])
    ok(near(exp_sphere(N0, v22), [0, 0.8415, 0.5403]) and near(fR @ N0, [1, 0, 0]), "F22 Exp")
    ok(near(fR @ exp_sphere(N0, v22), exp_sphere(fR @ N0, fR @ v22)) and near(fR @ exp_sphere(N0, v22), [0.5403, 0.8415, 0]), "F22 交換")
    for _ in range(3):
        Rq = rot_axis(rng.normal(size=3), rng.uniform(0, 3))
        pq = rng.normal(size=3)
        pq /= np.linalg.norm(pq)
        vq = pr(pq, rng.normal(size=3))
        ok(near(Rq @ exp_sphere(pq, vq), exp_sphere(Rq @ pq, Rq @ vq), 1e-10), "F22 隨機")
    # F23：距離
    eps_ = [0.5, 0.2, 0.05, 0.01]
    ok(all(detour_length(a) > detour_length(b) for a, b in zip(eps_, eps_[1:])) and near(detour_length(1e-7), 2.8284), "F23 繞洞")
    ok(near(curve_length(g_hp, lambda s: np.array([s, 1.0]), 0, 1), 1) and near(hp_dist((0, 1), (1, 1)), 0.9624), "F23 半平面")
    ok(near(curve_length(g_hp, lambda s: np.array([0.5 + R10 * np.cos(s), R10 * np.sin(s)]),
                         np.arctan2(1, 0.5), np.arctan2(1, -0.5)), 0.9624), "F23 弧長")
    ok(near(hp_dist((0, 1), (0, np.e)), 1) and near(np.arccos(0.0), 1.5708), "F23 其他")
    # F24：完備
    ok(near(curve_length(lambda q: np.eye(2), lambda s: np.array([s, s]), 0, 1), 1.4142), "F24 撞洞")
    ok(near(curve_length(g_hp, lambda s: np.array([0.0, np.exp(s)]), np.log(1e-3), 0), 6.9078), "F24 ln 1000")
    # F25：換框架
    A25, Ai25 = polar_frame_change(2, pi / 6)
    ok(near(A25, [[0.8660, -1.0], [0.5, 1.7321]]) and near(np.linalg.det(A25), 2), "F25 A")
    ok(near(Ai25, [[0.8660, 0.5], [-0.25, 0.4330]]) and near(np.linalg.det(Ai25), 0.5), "F25 A⁻¹")
    Aon = A25 @ np.diag([1, 0.5])
    ok(near(Aon.T @ Aon, np.eye(2)) and near(np.linalg.det(Aon), 1), "F25 么正")
    B25 = rng.normal(size=(3, 3))
    th_ = rng.normal(size=(3, 3))                              # θ 在三個向量上的值（行＝向量）
    ok(near(np.linalg.det(B25 @ th_), np.linalg.det(B25) * np.linalg.det(th_), 1e-9), "F25 Prop 16.8")
    # F26：體積形式
    ok(near(hp_area_rect((0, 1), (1, 2)), 0.5) and near(gauss2(lambda X_, Y_: 1 / Y_**2, (0, 1), (1, 2)), 0.5), "F26 半平面")
    ok(near(gauss(lambda s: np.cos(s) * np.cos(s) + np.sin(s) * np.sin(s), 0, TAU), 6.2832), "F26 S¹")
    aR = 2.0

    def sph_form(F_, T_):
        P_ = sph(F_, T_, aR)
        dF, dT = aR * e_phi(F_, T_), aR * np.sin(F_)[..., None] * e_theta(F_, T_)
        return _dot(P_, np.cross(dF, dT)) / aR             # (1/a)Σ(−1)^{i−1} xⁱ dx^…：就是 ⟨P, r_φ × r_θ⟩/a
    ok(near(gauss2(sph_form, (0, pi), (0, TAU)), 50.2655, 1e-3), "F26 16π")
    # F27：座標中的體積形式
    ok(near(gauss2(lambda F_, T_: 1.5**2 * np.sin(F_), (0, pi), (0, TAU)), 28.2743, 1e-3) and near(sqrt_det_g(lambda q: g_sphere(q, 1.5), (0.5, 0)), 2.25 * np.sin(0.5)), "F27 9π")
    ok(near(sqrt_det_g(g_disk, (0.5, 0)), 7.1111) and near(gauss2(lambda R_, T_: 4 * R_ / (1 - R_**2) ** 2, (0, 0.5), (0, TAU)), 4.1888), "F27 圓盤")
    ok(near(vol_sphere(3), 19.7392) and near(vol_sphere(2), 4 * pi) and near(vol_sphere(1), TAU), "F27 |Sⁿ|")
    ok(all(near(gauss(lambda s: np.sin(s) ** m, 0, pi), (m - 1) / m * gauss(lambda s: np.sin(s) ** (m - 2), 0, pi)) for m in (3, 4, 5, 6)), "F27 遞迴")
    ok(near(np.linalg.det(polar_frame_change(2, 0.4)[0][:, ::-1]), -2), "F27 FR5")      # (θ, r) 序：Jacobian 行列式 −2
    # F28：κ̃_g
    lat = lambda s: np.array([pi / 3, s])  # noqa: E731
    ok(near(kg_coord(GAM_SPHERE, g_sphere, lat, 0.4)[0], 0.5774), "F28 緯線")
    ok(near(Curve((2 * sp.cos(t), 2 * sp.sin(t))).kappa(0.3), 0.5), "F28 平面圓")
    ok(near(kg_coord(GAM_HP, g_hp, lambda s: np.array([s, 0.5]), 0.2)[0], 1) and near(kg_coord(GAM_HP, g_hp, lambda s: np.array([s, 2.0]), 0.2)[0], 1), "F28 horocycle")
    cen, rad = hp_circle((0, 1), 1.0)
    hc = lambda s: cen + rad * np.array([np.cos(s), np.sin(s)])  # noqa: E731
    ok(near(kg_coord(GAM_HP, g_hp, hc, 0.3)[0], 1.3130, 1e-4) and near(kg_coord(GAM_HP, g_hp, hc, 2.2)[0], 1.3130, 1e-4), "F28 雙曲圓")
    # F29：角度函數
    ts29 = np.linspace(0, TAU, 801)
    z29 = angle_fn(-2 * np.sin(ts29), np.cos(ts29))
    ok(near([z29[0], z29[100], z29[200]], [1.5708, 2.6779, 3.1416]) and near(z29[-1] - z29[0], 6.2832), "F29")
    # F30：有號 κ_g
    k30 = kg_coord(GAM_SPHERE, g_sphere, lat, 0.4)[1]
    k30r = kg_coord(GAM_SPHERE, g_sphere, lambda s: np.array([pi / 3, -s]), 0.4)[1]
    k30R3 = kg_R3(lambda s: sph(pi / 3, s), lambda q: q, 0.4)[1]
    ok(near(k30, 0.5774) and near(k30r, -0.5774) and near(k30R3, 0.5774), "F30 緯線")
    ok(near(0 - (-np.cos(pi / 3) / np.sin(pi / 3)), 0.5774), "F30 dζ/ds − ω(T)")
    ok(near(kg_coord(GAM_HP, g_hp, lambda s: np.array([s, 1.0]), 0.2)[1], 1) and near(kg_coord(GAM_HP, g_hp, lambda s: np.array([-s, 1.0]), 0.2)[1], -1), "F30 半平面")
    ok(near(gauss(lambda s: 0 * s + np.cos(pi / 3), 0, pi), 1.5708), "F30 Cor 17.3")
    # F31：矩形與球冠
    G31 = gb_hp_rect(0, 1, 1, 2)
    ok(near(G31["int_kg"], 0.5) and near(G31["int_K"], -0.5) and near(G31["rhs"], 0.5) and near(G31["lengths"][2], 0.5), "F31 矩形")
    ok(near(kg_coord(GAM_HP, g_hp, lambda s: np.array([0.0, 1 + s]), 0.4)[1], 0, 1e-4), "F31 側邊測地")
    C31 = gb_cap(pi / 3)
    ok(near(C31["int_kg"], 3.1416) and near(C31["rhs"], 3.1416) and near(C31["int_w12"], -3.1416), "F31 球冠、FR8")
    # F32：三角形
    (bA, bB, bC), ar32 = hp_triangle((0, 1), (1, 1), (0, 2))
    ok(near([bA, bB, bC], [1.1071, 0.6435, 1.1071]) and near(bA + bB + bC, 2.8578) and near(ar32, 0.2838), "F32 內角")
    ok(near(hp_area_poly([(0, 1), (1, 1), (0, 2)], 4001), 0.2838, 1e-4), "F32 面積積分")
    ok(near(hp_geodesic_through((1, 1), (0, 2)), [-1, np.sqrt(5)]) and near(3 * pi / 2, 4.7124), "F32 BC、八分之一")
    # F33：環面
    ok(near(K_torus(0.0), 1 / 3) and near(K_torus(pi), -1) and near(K_revolution(lambda s: 2 + np.cos(s), np.sin, 0.0), 1 / 3, 1e-4), "F33 K")
    Ptor = lambda U, V: np.stack([(2 + np.cos(U)) * np.cos(V), (2 + np.cos(U)) * np.sin(V), np.sin(U)], -1)  # noqa: E731
    ok(near(total_K_param(Ptor, (0, TAU), (0, TAU)), 0, 1e-4) and near(total_K_param(Ptor, (-pi / 2, pi / 2), (0, TAU)), 4 * pi, 1e-3), "F33 ∫K")
    ok(near(TAU * 2, 12.5664) and near(TAU * (2 - 4), -12.5664) and 8 - 12 + 6 == 2 and near(8 * pi, 25.1327), "F33 χ")
    # F34：超曲面
    ok(near(vol_sphere(4), 26.3189) and near(vol_sphere(4) / 2 * 2, vol_sphere(4)), "F34 S⁴")
    ok(near(K_ellipsoid((1, 0, 0)), 0.25) and near(K_ellipsoid((0, 0, 2)), 4), "F34 K")
    Pell = lambda U, V: np.stack([np.sin(U) * np.cos(V), np.sin(U) * np.sin(V), 2 * np.cos(U)], -1)  # noqa: E731
    ok(near(total_K_param(Pell, (0, pi), (0, TAU)), 12.5664, 1e-3), "F34 ∫K = 4π")
    # F35：割線角
    aOA, aAL = secant_angles(lambda s: np.array([2 * np.sin(s), 1 - np.cos(s)]), TAU)
    ok(near(aOA[0], 0) and near(aOA[-1] - aOA[0], 3.1416, 1e-4) and near(aAL[-1] - aAL[0], 3.1416, 1e-4) and near(aAL[-1] - aOA[0], 6.2832, 1e-4), "F35")
    ok(np.all(np.diff(aOA) > -1e-9) and np.all(np.diff(aAL) > -1e-9), "F35 單調")
    print(f"dg_core 第 3 章：{cnt[0]} 項全部驗證通過")


# ============================================================================= 第 4 章（§18–§21）
# 第 4 章 API 一覽（本段第 1592–1641 行；函式第 1646–2239 行；check_ch4() 第 2242–2493 行）
# 張量、外冪、向量叢運算、向量值形式。依據 ref\ai\dg_reader_ch4.md（H1–H37 的數字都在 check_ch4() 裡；每段函式前有 # Hnn： 標記）。
# 約定（讀本 §4）：v⊗w ↔ 外積矩陣 vwᵀ（列＝V 的指標、行＝W 的指標），向量形式＝列優先 kron(v, w)（(i, j) ↦ i·m + j）；
# f⊗g ↔ kron(f, g) ↔ X ↦ f X gᵀ；多重指標 I 由小到大、字典序；指標在 API 裡一律 0 起算，畫面上 +1。
# 配對 ⟨β¹∧…∧βᵏ, v₁∧…∧vₖ⟩ = det[βⁱ(vⱼ)]，沒有 k!；(α∧β) = (k,ℓ)-洗牌和；[α,β] 洗牌和、無 ½；MC：dθ + ½[θ,θ] = 0。
#
# 張量積（§18）
#     tensor_mat(v, w) = vwᵀ；kron_vec(*vs)；mat_rank(M)；is_decomposable(M)（秩 ≤ 1）                         H1
#     bilin(A, v, w) = vᵀAw；template_sum(A, X) = Σ A_ij X_ij（f̃ 在矩陣形式上）                               H2
#     swap_matrix(n, m)→K（K·kron(v,w) = kron(w,v)）；swap_fixed(n, m)、swap_cycles(n, m)（0 起算 (i, j)）       H3
#     tensor_basis(n, m)→[((i, j), E_ij)]；coeff_readout(X, k, l) = f^{kl}(X)                                  H4
#     dual_basis(*es)→[αⁱ]（基底矩陣之逆的列）                                                                 H5
#     hom_from(α, w) = wα（dim W × dim V）；pair_tensor(α, β, v, w) = α(v)β(w)                                  H6、H7
#     smith_diag(A)→不變因子；zmod_tensor(m, n)→(循環因子 list, 自由秩)（照 Def 18.2 的關係矩陣）；bezout(m, n)→(g, x, y)  H8
#     kron_map(f, g)；mat_form_map(f, g, X) = f X gᵀ                                                           H9
#     levi_civita3()→ε (3,3,3)；trilinear(T, u, v, w)                                                         H10
#     kron3(u, v, w)→(2,3,2) 這類三維係數方塊                                                                  H11
#     tower_dims(n, kmax) = [nᵏ]；ideal_dim(n, k) = dim Iᵏ；ext_dims(n) = [C(n,k)]                             H12、H13
# 外冪（§19）
#     perm_sign(seq)；wedge_index(n, k)→[I]；wedge_coords(*vs)→Plücker 座標（字典序）；wedge_area(u, v)          H14
#     alt_tilde(A, u, v) = Σ_{i<j} A_ij p_ij（反對稱 A）                                                       H15
#     plucker_rel(p)（ℝ⁴ 2-向量）；wedge_sq(p)＝ω∧ω 的 e₁₂₃₄ 係數；complement_sign(J, n)＝e_J∧e_J′ 的號          H16
#     pairing_info(B)→dict(det, left, right)（核的基底，列向量）                                               H17
#     pair_det(alphas, vs) = det[αⁱ(vⱼ)]；form_image(alphas, v)→(α¹(v), …)                                   H18
#     shuffles(k, l)→[(π, sgn)]（π 0 起算）；kform(coeffs)→callable（coeffs {(i, j): c}，0 起算）；
#     shuffle_terms(α, k, β, l, vs)→[(π, sgn, 值)]；alt_full(α, k, β, l, vs) = (1/k!ℓ!) Σ_{S_{k+ℓ}}            H19
# 向量叢（§20）
#     frame_extension(p)→(b, det b)（基底重排 (e₃, e₁, e₂)）                                                   H20
#     tangent_proj(p) = I − ppᵀ                                                                              H21
#     normal_quotient(v, p)→(c̄ = v·p, 切向部分)；mobius_line(θ) = (cos θ/2, sin θ/2)；mobius_perp(θ)           H22
#     mobius_pullback(k, t) = (cos kt/2, sin kt/2)；mobius_monodromy(k) = (−1)ᵏ                                H23
#     fig8(t) = (sin 2t, sin t)、fig8_vel(t)；lat_speed(φ0) = sin φ0                                         H24
#     tn_sum(u, λ, p) = u + λp、tn_split(v, p)→(u, λ)；ll_frame(θ)→(F₁, F₂) ∈ ℝ⁴（L⊕L 的全域框架）             H25
#     dual_transition(g) = (g⁻¹)ᵀ；hom_transition(g, h, A) = hAg⁻¹；metric_transition(g, G) = g⁻ᵀGg⁻¹         H26
# 向量值形式（§21）：形式＝dict {多重指標 tuple（0 起算、遞增）: 值}；值可以是數字、ndarray、sympy Matrix
#     vform_wedge(a, b, mu)（mu 預設乘法；矩陣值用 matmul）；vform_bracket(a, b)；vform_add(a, b, s=1)；
#     vform_d(a, coords)（sympy）；vform_pullback(a, F, new_coords)（sympy，F＝舊座標用新座標表示）；vform_is_zero(a)   H28、H30–H33、H37
#     vv1_example(p, u) = (u₁, x·u₂)                                                                         H27
#     vv_product(α, k, β, l, mu, ts)（洗牌和）、vv_product_full(…)（(21.3) 全和 /k!ℓ!）；cross3、dot3           H28
#     jacobian(f, p)；dir_deriv(f, p, X)（中心差分 d/dt f(p + tX)）                                            H29
#     lie_bracket_num(X, Y, p)；d_vv1(P, Q, p)＝d(P dx + Q dy) 的 dx∧dy 係數（向量）；
#     eval_vv1(P, Q, p, X)；d_formula(P, Q, X, Y, p) = Xω(Y) − Yω(X) − ω([X,Y])                              H30
#     mc_axb()→dict（ax+b 群的 θ、dθ、[θ,θ]，sympy；符號 MC_A、MC_B）；HH = diag(1, −1)                       H31、H32
#     axb_exp(t, X) = expm(tX)；matmul、lie（矩陣乘法、交換子，numpy／sympy 都可）                            H33
#     R_const(K, X, Y)→2×2 矩陣 R(X,Y)（常曲率 K，么正框架）                                                    H34
#     polar_jac(r, θ)；polar_metric(r)                                                                       H35
#     nabla_const(Gam, X, Y, p)（常數 Γ[k,i,j]）；torsion_num(Gam, X, Y, p)                                    H36
#     sign_table(kmax) = [(−1)^{kℓ+1}]                                                                       H37
# 自我測試：check_ch4()（python utils/dg_core.py 會一起跑）
import itertools as _it  # noqa: E402
import math as _math  # noqa: E402


# H1：可分解＝秩 1
def tensor_mat(v, w):
    return np.outer(np.asarray(v, float), np.asarray(w, float))


def kron_vec(*vs):
    out = np.ones(1)
    for q in vs:
        out = np.kron(out, np.asarray(q, float))
    return out


def mat_rank(M, tol=1e-9):
    return int(np.linalg.matrix_rank(np.asarray(M, float), tol=tol))


def is_decomposable(M):
    return mat_rank(M) <= 1


# H2：雙線性 → 唯一線性
def bilin(A, v, w):
    return float(np.asarray(v, float) @ np.asarray(A, float) @ np.asarray(w, float))


def template_sum(A, X):
    return float(np.sum(np.asarray(A, float) * np.asarray(X, float)))


# H3：交換映射＝轉置（K 是 nm×nm 置換矩陣）
def swap_matrix(n, m):
    K = np.zeros((n * m, n * m))
    for i in range(n):
        for j in range(m):
            K[j * n + i, i * m + j] = 1.0
    return K


def swap_fixed(n, m):
    return [(i, j) for i in range(n) for j in range(m) if i * m + j == j * n + i]


def swap_cycles(n, m):
    """kron 指標的置換 i·m+j ↦ j·n+i 的循環（每個元素是 0 起算的 (i, j) 在 n×m 格的位置序列）。"""
    perm = {i * m + j: j * n + i for i in range(n) for j in range(m)}
    seen, out = set(), []
    for s in range(n * m):
        if s in seen:
            continue
        cyc, q = [], s
        while q not in seen:
            seen.add(q)
            cyc.append(divmod(q, m))
            q = perm[q]
        out.append(cyc)
    return out


# H4：基底 e_i⊗f_j 與探照燈 f^{kl}
def tensor_basis(n, m):
    return [((i, j), tensor_mat(np.eye(n)[i], np.eye(m)[j])) for i in range(n) for j in range(m)]


def coeff_readout(X, k, l):
    return float(np.asarray(X, float)[k, l])


# H5：對偶基底
def dual_basis(*es):
    B = np.column_stack([np.asarray(e, float) for e in es])
    return list(np.linalg.inv(B))


# H6、H7：Hom 與 (V⊗W)^∨
def hom_from(alpha, w):
    return np.outer(np.asarray(w, float), np.asarray(alpha, float))


def pair_tensor(alpha, beta, v, w):
    return float(kron_vec(alpha, beta) @ kron_vec(v, w))


# H8：Z/m ⊗ Z/n（Smith 標準形）
def smith_diag(A):
    """整數矩陣的 Smith 標準形對角（非零的不變因子，由小到大，各個整除下一個）。純 Python 整數運算。"""
    A = [list(map(int, r)) for r in A if any(int(q) for q in r)]
    A = [list(r) for r in dict.fromkeys(tuple(r) for r in A)]
    if not A:
        return []
    m, n = len(A), len(A[0])
    d, t0 = [], 0
    while t0 < min(m, n):
        piv = None
        for i in range(t0, m):
            for j in range(t0, n):
                if A[i][j] and (piv is None or abs(A[i][j]) < abs(A[piv[0]][piv[1]])):
                    piv = (i, j)
        if piv is None:
            break
        A[t0], A[piv[0]] = A[piv[0]], A[t0]
        for r in A:
            r[t0], r[piv[1]] = r[piv[1]], r[t0]
        while True:
            p = A[t0][t0]
            clean = True
            for i in range(t0 + 1, m):
                q = A[i][t0] // p
                if q:
                    A[i] = [a - q * b for a, b in zip(A[i], A[t0])]
                if A[i][t0]:
                    clean = False
            for j in range(t0 + 1, n):
                q = A[t0][j] // p
                if q:
                    for r in A:
                        r[j] -= q * r[t0]
                if A[t0][j]:
                    clean = False
            if clean:
                bad = next(((i, j) for i in range(t0 + 1, m) for j in range(t0 + 1, n) if A[i][j] % p), None)
                if bad is None:
                    break
                A[t0] = [a + b for a, b in zip(A[t0], A[bad[0]])]
                continue
            cand = [(abs(A[i][t0]), i, t0) for i in range(t0, m) if A[i][t0]] + [(abs(A[t0][j]), t0, j) for j in range(t0, n) if A[t0][j]]
            _, i, j = min(cand)
            A[t0], A[i] = A[i], A[t0]
            for r in A:
                r[t0], r[j] = r[j], r[t0]
        d.append(abs(A[t0][t0]))
        t0 += 1
    return d


def zmod_tensor(m, n):
    """照 Def 18.2：Free(Z/m × Z/n) 以 mn 個序對為生成元，關係＝(18.1) 的加法關係（純量關係由加法推得）。
    傳回 (循環因子 [d > 1], 自由秩)：Z/m⊗Z/n ≅ ⊕ Z/d ⊕ Z^自由秩。"""
    idx = lambda a, b: (a % m) * n + (b % n)  # noqa: E731
    rows = []
    for a1 in range(m):
        for a2 in range(m):
            for b in range(n):
                r = [0] * (m * n)
                r[idx(a1 + a2, b)] += 1
                r[idx(a1, b)] -= 1
                r[idx(a2, b)] -= 1
                rows.append(r)
    for a in range(m):
        for b1 in range(n):
            for b2 in range(n):
                r = [0] * (m * n)
                r[idx(a, b1 + b2)] += 1
                r[idx(a, b1)] -= 1
                r[idx(a, b2)] -= 1
                rows.append(r)
    dd = smith_diag(rows)
    return [q for q in dd if q > 1], m * n - len(dd)


def bezout(m, n):
    """(g, x, y)：g = gcd(m, n) = m·x + n·y（擴充歐幾里得；4, 6 → (2, −1, 1)）。"""
    x0, y0, x1, y1, a, b = 1, 0, 0, 1, int(m), int(n)
    while b:
        q = a // b
        a, b = b, a - q * b
        x0, x1 = x1, x0 - q * x1
        y0, y1 = y1, y0 - q * y1
    return a, x0, y0


# H9：f⊗g＝Kronecker
def kron_map(f, g):
    return np.kron(np.asarray(f, float), np.asarray(g, float))


def mat_form_map(f, g, X):
    return np.asarray(f, float) @ np.asarray(X, float) @ np.asarray(g, float).T


# H10：ε 方塊
def levi_civita3():
    E = np.zeros((3, 3, 3))
    for p in _it.permutations(range(3)):
        E[p] = perm_sign(p)
    return E


def trilinear(T, u, v, w):
    return float(np.einsum("ijk,i,j,k->", np.asarray(T, float), u, v, w))


# H11：結合律的三維係數方塊
def kron3(u, v, w):
    return np.einsum("i,j,k->ijk", np.asarray(u, float), np.asarray(v, float), np.asarray(w, float))


# H12、H13：塔與理想
def tower_dims(n, kmax):
    return [n ** k for k in range(kmax + 1)]


def ideal_dim(n, k):
    """dim Iᵏ(ℝⁿ)：Iᵏ = Σ_pos T^a ⊗ I² ⊗ T^b，I² = span{v⊗v}（對稱張量）；數值秩。"""
    if k < 2:
        return 0
    E = np.eye(n)
    sym = [kron_vec(E[i], E[i]) for i in range(n)] + [kron_vec(E[i], E[j]) + kron_vec(E[j], E[i]) for i in range(n) for j in range(i + 1, n)]
    rows = []
    for a in range(k - 1):
        b = k - 2 - a
        for L in _it.product(range(n), repeat=a):
            for R in _it.product(range(n), repeat=b):
                for s in sym:
                    rows.append(kron_vec(*[E[i] for i in L], s, *[E[i] for i in R]))
    return mat_rank(np.array(rows))


def ext_dims(n):
    return [_math.comb(n, k) for k in range(n + 1)]


# H14：楔積座標（Plücker）
def perm_sign(seq):
    seq = list(seq)
    inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
    return -1 if inv % 2 else 1


def wedge_index(n, k):
    return list(_it.combinations(range(n), k))


def wedge_coords(*vs):
    """k 個 ℝⁿ 向量的楔積在 e_I（字典序）下的座標＝各 k×k 子式。"""
    V = np.column_stack([np.asarray(q, float) for q in vs])
    n, k = V.shape
    return np.array([np.linalg.det(V[list(I), :]) for I in wedge_index(n, k)])


def wedge_area(u, v):
    return float(np.linalg.norm(wedge_coords(u, v)))


# H15：交錯雙線性經 ∧²
def alt_tilde(A, u, v):
    A = np.asarray(A, float)
    n = A.shape[0]
    return float(sum(A[i, j] * p for (i, j), p in zip(wedge_index(n, 2), wedge_coords(u, v))))


# H16：ℝ⁴ 的 2-向量
def plucker_rel(p):
    p12, p13, p14, p23, p24, p34 = p
    return float(p12 * p34 - p13 * p24 + p14 * p23)


def wedge_sq(p):
    return 2 * plucker_rel(p)


def complement_sign(J, n):
    """e_J ∧ e_J′ = ± e_{1…n}（J′ 是 J 的補集、遞增；0 起算）。"""
    Jp = [i for i in range(n) if i not in J]
    return perm_sign(list(J) + Jp)


# H17：配對
def _null(M, tol=1e-9):
    M = np.atleast_2d(np.asarray(M, float))
    _, s, Vt = np.linalg.svd(M)
    r = int(np.sum(s > tol))
    return Vt[r:]


def pairing_info(B):
    B = np.asarray(B, float)
    return {"det": float(np.linalg.det(B)) if B.shape[0] == B.shape[1] else None,
            "left": _null(B.T), "right": _null(B)}


# H18：配對＝det[αⁱ(vⱼ)]
def pair_det(alphas, vs):
    return float(np.linalg.det(np.array([[np.dot(a, q) for q in vs] for a in alphas], float)))


def form_image(alphas, v):
    return np.array([np.dot(a, v) for a in alphas], float)


# H19：洗牌
def shuffles(k, l):
    out = []
    for S in _it.combinations(range(k + l), k):
        pi = tuple(S) + tuple(i for i in range(k + l) if i not in S)
        out.append((pi, perm_sign(pi)))
    return out


def kform(coeffs):
    """常係數 k-形式 Σ c_I e^I（coeffs {(i, j, …): c}，0 起算）→ 吃 k 個向量的函數。"""
    def f(*vs):
        V = np.column_stack([np.asarray(q, float) for q in vs])
        return float(sum(c * np.linalg.det(V[list(I), :]) for I, c in coeffs.items()))
    return f


def shuffle_terms(alpha, k, beta, l, vs):
    return [(pi, s, s * alpha(*[vs[i] for i in pi[:k]]) * beta(*[vs[i] for i in pi[k:]])) for pi, s in shuffles(k, l)]


def alt_full(alpha, k, beta, l, vs):
    tot = sum(perm_sign(p) * alpha(*[vs[i] for i in p[:k]]) * beta(*[vs[i] for i in p[k:]]) for p in _it.permutations(range(k + l)))
    return float(tot / (_math.factorial(k) * _math.factorial(l)))


# H20：框架擴充（Lem 20.3）
def frame_extension(p):
    p = np.asarray(p, float)
    b = np.array([[p[2], 0, 0], [p[0], 1, 0], [p[1], 0, 1]])
    return b, float(np.linalg.det(b))


# H21：子叢判準
def tangent_proj(p):
    p = np.asarray(p, float)
    return np.eye(len(p)) - np.outer(p, p)


# H22：商叢
def normal_quotient(v, p):
    v, p = np.asarray(v, float), np.asarray(p, float)
    c = float(v @ p)
    return c, v - c * p


def mobius_line(theta):
    return np.array([np.cos(theta / 2), np.sin(theta / 2)])


def mobius_perp(theta):
    return np.array([-np.sin(theta / 2), np.cos(theta / 2)])


# H23：拉回 Möbius
def mobius_pullback(k, t_):
    return np.array([np.cos(k * t_ / 2), np.sin(k * t_ / 2)])


def mobius_monodromy(k):
    return int(round(mobius_pullback(k, TAU) @ mobius_pullback(k, 0.0)))


# H24：8 字曲線、緯線
def fig8(t_):
    return np.array([np.sin(2 * t_), np.sin(t_)])


def fig8_vel(t_):
    return np.array([2 * np.cos(2 * t_), np.cos(t_)])


def lat_speed(phi0):
    return float(np.sin(phi0))


# H25：直和
def tn_sum(u_, lam, p):
    return np.asarray(u_, float) + lam * np.asarray(p, float)


def tn_split(v_, p):
    lam, u_ = normal_quotient(v_, p)
    return u_, lam


def ll_frame(theta):
    """L⊕L ⊂ ℝ²⊕ℝ² 的全域框架（H25）：F₁ = (cos(θ/2)u, sin(θ/2)u)、F₂ = (−sin(θ/2)u, cos(θ/2)u)，u = (cos θ/2, sin θ/2)。"""
    uu = mobius_line(theta)
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    return np.concatenate([c * uu, s * uu]), np.concatenate([-s * uu, c * uu])


# H26：其他運算的轉移函數
def dual_transition(g):
    return np.linalg.inv(np.asarray(g, float)).T


def hom_transition(g, h, A):
    return np.asarray(h, float) @ np.asarray(A, float) @ np.linalg.inv(np.asarray(g, float))


def metric_transition(g, G):
    gi = np.linalg.inv(np.asarray(g, float))
    return gi.T @ np.asarray(G, float) @ gi


# H27：ℝ² 值 1-形式 α = dx⊗e₁ + x dy⊗e₂
def vv1_example(p, u_):
    return np.array([u_[0], p[0] * u_[1]], float)


# H28：向量值形式的積
def cross3(a, b):
    return np.cross(np.asarray(a, float), np.asarray(b, float))


def dot3(a, b):
    return float(np.dot(a, b))


def vv_product(alpha, k, beta, l, mu, ts):
    out = None
    for pi, s in shuffles(k, l):
        term = s * np.asarray(mu(alpha(*[ts[i] for i in pi[:k]]), beta(*[ts[i] for i in pi[k:]])), float)
        out = term if out is None else out + term
    return out


def vv_product_full(alpha, k, beta, l, mu, ts):
    out = None
    for p in _it.permutations(range(k + l)):
        term = perm_sign(p) * np.asarray(mu(alpha(*[ts[i] for i in p[:k]]), beta(*[ts[i] for i in p[k:]])), float)
        out = term if out is None else out + term
    return out / (_math.factorial(k) * _math.factorial(l))


# 形式代數：dict {I: 值}（H28、H30–H33、H37 共用）
def _merge_idx(I, J):
    if set(I) & set(J):
        return None
    return tuple(sorted(I + J)), perm_sign(I + J)


def vform_wedge(a, b, mu=None):
    """(Σ a_I dx^I)·(Σ b_J dx^J) = Σ ±(dx^I∧dx^J) μ(a_I, b_J)（Prop 21.1）。mu 預設普通乘法；矩陣值 wedge 傳 matmul。"""
    mu = mu or (lambda p, q: p * q)
    out = {}
    for I, va in a.items():
        for J, vb in b.items():
            m = _merge_idx(tuple(I), tuple(J))
            if m is None:
                continue
            K, s = m
            val = s * mu(va, vb)
            out[K] = out[K] + val if K in out else val
    return out


def matmul(p, q):
    return p @ q if isinstance(p, np.ndarray) else p * q


def lie(p, q):
    return matmul(p, q) - matmul(q, p)


def vform_bracket(a, b):
    return vform_wedge(a, b, lie)


def vform_add(a, b, s=1):
    out = dict(a)
    for K, vb in b.items():
        out[K] = out[K] + s * vb if K in out else s * vb
    return out


def vform_is_zero(a, tol=1e-9):
    for vv in a.values():
        if isinstance(vv, sp.MatrixBase) or isinstance(vv, sp.Expr):
            if sp.simplify(vv) != (sp.zeros(*vv.shape) if isinstance(vv, sp.MatrixBase) else 0):
                return False
        elif np.any(np.abs(np.asarray(vv, float)) > tol):
            return False
    return True


def vform_d(a, coords):
    """sympy：d(Σ a_I dx^I) = Σ_k ∂_k a_I dx^k∧dx^I（(21.7) 逐分量）。"""
    out = {}
    for I, va in a.items():
        for k, c in enumerate(coords):
            m = _merge_idx((k,), tuple(I))
            if m is None:
                continue
            K, s = m
            val = s * sp.diff(va, c)
            out[K] = out[K] + val if K in out else val
    return out


def vform_pullback(a, F, old_coords, new_coords):
    """sympy：f*(Σ a_I dx^I)，F[i] = 舊座標 xⁱ 用新座標表示（Prop 21.8 (i)）。"""
    sub = dict(zip(old_coords, F))
    dF = [{(j,): sp.diff(F[i], c) for j, c in enumerate(new_coords)} for i in range(len(F))]
    out = {}
    for I, va in a.items():
        sc = {(): sp.Integer(1)}
        for i in I:
            sc = vform_wedge(sc, dF[i])
        val0 = va.subs(sub)
        for K, cK in sc.items():
            out[K] = out[K] + cK * val0 if K in out else cK * val0
    return {K: sp.simplify(vv) for K, vv in out.items()}


# H29：向量值函數的方向導數
def jacobian(f, p, h=1e-6):
    p = np.asarray(p, float)
    cols = []
    for k in range(len(p)):
        e = np.zeros(len(p))
        e[k] = h
        cols.append((np.asarray(f(p + e), float) - np.asarray(f(p - e), float)) / (2 * h))
    return np.column_stack(cols)


def dir_deriv(f, p, X, h=1e-6):
    p, X = np.asarray(p, float), np.asarray(X, float)
    return (np.asarray(f(p + h * X), float) - np.asarray(f(p - h * X), float)) / (2 * h)


# H30：向量值 1-形式的外微分
def lie_bracket_num(X, Y, p, h=1e-5):
    """[X,Y] = (DY)X − (DX)Y（X、Y 是吃點、吐分量的函數）。"""
    return jacobian(Y, p, h) @ np.asarray(X(p), float) - jacobian(X, p, h) @ np.asarray(Y(p), float)


def d_vv1(P, Q, p, h=1e-5):
    """ω = P dx + Q dy（P、Q 吃點、吐 V 中向量）→ dω 的 dx∧dy 係數 ∂ₓQ − ∂ᵧP。"""
    return jacobian(Q, p, h)[:, 0] - jacobian(P, p, h)[:, 1]


def eval_vv1(P, Q, p, X):
    return np.asarray(P(p), float) * X[0] + np.asarray(Q(p), float) * X[1]


def d_formula(P, Q, X, Y, p, h=1e-5):
    wY = lambda q: eval_vv1(P, Q, q, np.asarray(Y(q), float))  # noqa: E731
    wX = lambda q: eval_vv1(P, Q, q, np.asarray(X(q), float))  # noqa: E731
    return (dir_deriv(wY, p, X(p), h) - dir_deriv(wX, p, Y(p), h) - eval_vv1(P, Q, p, lie_bracket_num(X, Y, p, h)))


# H31、H32：gl(2) 值形式與 Maurer–Cartan
HH = np.array([[1.0, 0.0], [0.0, -1.0]])
MC_A, MC_B = sp.symbols("a b", positive=True)


def mc_axb():
    """ax+b 群 g = [[a, b], [0, 1]]（a > 0）：θ = g⁻¹dg 與 dθ、θ∧θ、[θ,θ]（座標序 (a, b)；dict 的 (0, 1) 是 da∧db 係數）。"""
    g = sp.Matrix([[MC_A, MC_B], [0, 1]])
    gi = g.inv()
    th = {(0,): sp.simplify(gi * g.diff(MC_A)), (1,): sp.simplify(gi * g.diff(MC_B))}
    return {"g": g, "theta": th, "dtheta": vform_d(th, (MC_A, MC_B)),
            "wedge": vform_wedge(th, th, matmul), "bracket": vform_bracket(th, th)}


# H33：單參數子群
def axb_exp(t_, X):
    return expm(t_ * np.asarray(X, float))


# H34：常曲率的曲率算子
def R_const(K, X, Y):
    """R(X,Y)Z = K(⟨Y,Z⟩X − ⟨X,Z⟩Y)；回傳 2×2 矩陣（第 j 行＝R(X,Y)eⱼ）。"""
    X, Y = np.asarray(X, float), np.asarray(Y, float)
    return np.column_stack([K * (Y[j] * X - X[j] * Y) for j in range(len(X))])


# H35：極座標
def polar_jac(r, th):
    return np.array([[np.cos(th), -r * np.sin(th)], [np.sin(th), r * np.cos(th)]])


def polar_metric(r):
    J = polar_jac(r, 0.37)
    return J.T @ J


# H36：張量判準
def nabla_const(Gam, X, Y, p, h=1e-5):
    """常數 Christoffel Γ[k, i, j] 的 ∇_X Y = (DY)X + Γ^k_ij Xⁱ Yʲ。"""
    Xp, Yp = np.asarray(X(p), float), np.asarray(Y(p), float)
    return jacobian(Y, p, h) @ Xp + np.einsum("kij,i,j->k", np.asarray(Gam, float), Xp, Yp)


def torsion_num(Gam, X, Y, p, h=1e-5):
    return nabla_const(Gam, X, Y, p, h) - nabla_const(Gam, Y, X, p, h) - lie_bracket_num(X, Y, p, h)


# H37：號表
def sign_table(kmax=2):
    return [[(-1) ** (k * l + 1) for l in range(kmax + 1)] for k in range(kmax + 1)]


# ----------------------------------------------------------------------------- 第 4 章自我測試
def check_ch4():
    cnt = [0]

    def ok(cond, tag):
        assert cond, tag
        cnt[0] += 1

    pi = np.pi
    rng = np.random.default_rng(4)
    # H1
    T1 = tensor_mat((1, 2), (1, 2, 3))
    ok(near(T1, [[1, 2, 3], [2, 4, 6]]) and mat_rank(T1) == 1 and is_decomposable(T1), "H1 秩 1")
    D1 = tensor_mat((1, 0), (1, 0, 0)) + tensor_mat((0, 1), (0, 1, 0))
    ok(near(D1, [[1, 0, 0], [0, 1, 0]]) and mat_rank(D1) == 2 and near(np.linalg.svd(D1)[1], [1, 1]) and not is_decomposable(D1), "H1 不可分解")
    ok(near(tensor_mat((1, 0), (1, 2, 3)) + tensor_mat((0, 1), (1, 2, 3)), tensor_mat((1, 1), (1, 2, 3))), "H1 分解不唯一")
    ok(near(tensor_mat((1, 1), (1, 2, 3)), [[1, 2, 3], [1, 2, 3]]) and (0 * 1) % 2 == (2 * 1) % 2 == 0, "H1 Ex 18.1")
    ok(near(kron_vec((1, 2), (1, 2, 3)), T1.ravel()), "H1 kron = 列優先")
    # H2
    A2 = np.array([[1, 2, 0], [0, -1, 3]], float)
    v2, w2 = np.array([2.0, -1]), np.array([1.0, 0, 4])
    ok(near(bilin(A2, v2, w2), -10) and near(template_sum(A2, tensor_mat(v2, w2)), -10), "H2 −10")
    ok(near(template_sum(A2, D1), 0), "H2 不可分解上")
    ok(near(bilin(A2, 2 * v2, 2 * w2), -40) and near(2 * bilin(A2, v2, w2), -20), "H2 不線性")
    # H3
    K3 = swap_matrix(2, 3)
    ok(near(K3 @ kron_vec(v2, w2), kron_vec(w2, v2)) and near(np.linalg.det(K3), -1), "H3 K")
    ok(swap_fixed(2, 3) == [(0, 0), (1, 2)] and sum(len(c) for c in swap_cycles(2, 3)) == 6, "H3 固定 2 格")
    ok(near(swap_matrix(3, 2) @ K3, np.eye(6)), "H3 逆")
    v3, w3 = np.array([1.0, 0]), np.array([2.0, 0, 0])
    ok(near(tensor_mat(2 * v3, w3), tensor_mat(v3, 2 * w3)) and near(tensor_mat(2 * v3, w3), [[4, 0, 0], [0, 0, 0]]), "H3 同一張量")
    ok(2 * v3[0] + w3[0] == 4 and v3[0] + 2 * w3[0] == 5, "H3 4 ≠ 5")
    # H4
    X4 = tensor_mat(v2, w2)
    ok(near(X4, [[2, 0, 8], [-1, 0, -4]]) and near(coeff_readout(X4, 0, 2), 8), "H4 f^13")
    ok(mat_rank(np.array([E.ravel() for _, E in tensor_basis(2, 3)])) == 6 == 2 * 3, "H4 rk 6")
    # H5
    a1, a2 = dual_basis((1, 1), (1, 2))
    ok(near(a1, [2, -1]) and near(a2, [-1, 1]), "H5 對偶")
    ok(near([[a @ e for e in ((1, 1), (1, 2))] for a in (a1, a2)], np.eye(2)), "H5 δ")
    ok(near([a1 @ (3, 5), a2 @ (3, 5)], [1, 2]) and near(1 * np.array([1, 1]) + 2 * np.array([1, 2]), [3, 5]), "H5 (1,2)")
    ok(len(tensor_basis(2, 3)) == 6, "H5 Hom 秩 6")
    # H6
    M6 = hom_from((1, 2), (3, 0, -1))
    ok(near(M6, [[3, 6], [0, 0], [-1, -2]]) and near(np.dot((1, 2), (1, 1)), 3) and near(M6 @ (1, 1), [9, 0, -3]), "H6")
    ok(mat_rank([[1, 0], [0, 1], [1, 1]]) == 2, "H6 至少 2 項")
    # H7
    ok(near(np.dot((1, 2), (3, 1)), 5) and near(np.dot((0, 1, -1), (1, 0, 4)), -4) and near(pair_tensor((1, 2), (0, 1, -1), (3, 1), (1, 0, 4)), -20), "H7 −20")
    # H8
    ok(zmod_tensor(2, 3) == ([], 0), "H8 Z/2⊗Z/3 = 0")
    ok(zmod_tensor(4, 6) == ([2], 0) and zmod_tensor(6, 9) == ([3], 0) and zmod_tensor(3, 3) == ([3], 0), "H8 gcd")
    ok(all(zmod_tensor(m, n) == (([_math.gcd(m, n)] if _math.gcd(m, n) > 1 else []), 0) for m, n in ((2, 4), (5, 3), (4, 4))), "H8 其他")
    ok(bezout(4, 6) == (2, -1, 1) and 4 * (-1) + 6 * 1 == 2, "H8 Bézout")
    # H9
    f9, g9 = np.array([[1, 1], [0, 1]], float), np.diag([2.0, 1, -1])
    v9, w9 = np.array([1.0, 2]), np.array([3.0, -1, 2])
    F9 = kron_map(f9, g9)
    ok(near(F9 @ kron_vec(v9, w9), kron_vec(f9 @ v9, g9 @ w9)), "H9 fv⊗gw")
    X9 = rng.integers(-3, 4, (2, 3)).astype(float)
    ok(near(F9 @ X9.ravel(), mat_form_map(f9, g9, X9).ravel()), "H9 fXgᵀ")
    ok(near(np.linalg.det(F9), 4) and near(np.trace(F9), 4) and near(np.linalg.det(f9) ** 3 * np.linalg.det(g9) ** 2, 4), "H9 det tr")
    fp = np.array([[0, 1], [1, 0]], float)
    ok(near(kron_map(fp, np.eye(3)) @ F9, kron_map(fp @ f9, g9)) and near(kron_map(np.eye(2), np.eye(3)), np.eye(6)), "H9 函子")
    # H10
    eps = levi_civita3()
    ok(int(np.sum(eps != 0)) == 6 and near(trilinear(eps, (1, 0, 0), (1, 2, 0), (1, 1, 3)), 6)
       and near(np.linalg.det([[1, 0, 0], [1, 2, 0], [1, 1, 3]]), 6), "H10 det 6")
    ok(near(eps.ravel() @ kron_vec((1, 0, 0), (1, 2, 0), (1, 1, 3)), 6), "H10 kron")
    # H11
    u11, v11, w11 = np.array([1.0, 2]), np.array([1.0, 1, -1]), np.array([3.0, 1])
    C11 = kron3(u11, v11, w11)
    ok(near(kron_vec(kron_vec(u11, v11), w11), kron_vec(u11, kron_vec(v11, w11))) and C11.size == 12, "H11 結合")
    ok(near(C11.sum(), 12) and near(C11[1, 2, 0], -6), "H11 和 12、−6")
    # H12
    ok(tower_dims(2, 4) == [1, 2, 4, 8, 16] and sum(tower_dims(2, 4)) == 31 and tower_dims(3, 3) == [1, 3, 9, 27], "H12 塔")
    ok(not near(kron_vec((1, 0), (0, 1)), kron_vec((0, 1), (1, 0))) and len(kron_vec(np.ones(4), np.ones(2))) == 8, "H12 不交換")
    # H13
    S13 = np.array([kron_vec(q, q) for q in rng.normal(size=(20, 3))])
    ok(ideal_dim(3, 2) == 6 == mat_rank(S13) and ideal_dim(3, 3) == 26, "H13 I² I³")
    ok([1, 3, 9 - 6, 27 - 26] == ext_dims(3) and sum(ext_dims(3)) == 8 and sum(tower_dims(3, 3)) == 40, "H13 1331")
    # H14
    u14, v14 = np.array([1.0, 2, 0]), np.array([0.0, 1, 3])
    ok(near(wedge_coords(u14, v14), [1, 3, 6]) and near(wedge_coords(v14, u14), [-1, -3, -6]), "H14 座標")
    ok(near(wedge_area(u14, v14), 6.7823) and near(wedge_area(u14, v14), np.linalg.norm(np.cross(u14, v14))) and near(wedge_coords(u14, u14), 0), "H14 面積")
    ok((-1) ** (2 * 1) == 1 and (-1) ** (1 * 1) == -1, "H14 Prop 19.3 號")
    ok(perm_sign((3, 1, 2)) == 1 and perm_sign((2, 1, 3)) == -1 and perm_sign((3, 2, 1)) == -1, "H14 Prop 19.5")
    w14 = rng.normal(size=3)
    ok(near(wedge_coords(u14, v14, w14), wedge_coords(w14, u14, v14)), "H14 (−1)^{2·1}")
    # H15
    A15 = np.array([[0, 1, -2], [-1, 0, 3], [2, -3, 0]], float)
    ok(near(bilin(A15, u14, v14), 13) and near(alt_tilde(A15, u14, v14), 13) and near(1 * 1 + (-2) * 3 + 3 * 6, 13), "H15 13")
    ok(near(bilin(A15, u14, u14), 0) and near(u14 @ u14, 5) and 3 ** 2 == 9 and _math.comb(3, 2) == 3, "H15 對照")
    # H16
    ok(ext_dims(4) == [1, 4, 6, 4, 1] and sum(ext_dims(4)) == 16 and wedge_index(4, 2) == [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], "H16 基底")
    ok(complement_sign((0, 2), 4) == -1 and complement_sign((1, 2), 4) == 1, "H16 補指標")
    p16 = wedge_coords((1, 0, 2, 1), (0, 1, 1, 3))
    ok(near(p16, [1, 1, 3, -2, -1, 5]) and near(plucker_rel(p16), 0) and near(1 * 5 - 1 * (-1) + 3 * (-2), 0), "H16 Plücker 0")
    ok(near(plucker_rel([1, 0, 0, 0, 0, 1]), 1) and near(wedge_sq([1, 0, 0, 0, 0, 1]), 2), "H16 不可分解")
    # H17
    P1, P2 = pairing_info([[2, 1], [1, 1]]), pairing_info([[1, 2], [2, 4]])
    ok(near(P1["det"], 1) and len(P1["left"]) == 0 and near(P2["det"], 0), "H17 det")
    ok(near(np.array([2, -1]) @ np.array([[1, 2], [2, 4]]), [0, 0]) and len(P2["left"]) == 1, "H17 退化方向")
    ok(near(np.array([1, 1]) @ np.diag([1, -1]) @ np.array([1, 1]), 0) and near(np.linalg.det(np.diag([1.0, -1])), -1), "H17 Minkowski")
    ok(len(pairing_info([[1, 0, 2], [0, 1, 1]])["right"]) == 1, "H17 2×3")
    # H18
    al18 = [np.array([1.0, 0, 1]), np.array([0.0, 2, -1])]
    vs18 = [np.array([1.0, 1, 0]), np.array([0.0, 1, 2])]
    ok(near([[a @ q for q in vs18] for a in al18], [[1, 2], [2, 0]]) and near(pair_det(al18, vs18), -4), "H18 −4")
    ok(near(wedge_coords(*al18), [2, -1, -2]) and near(wedge_coords(*vs18), [1, 2, 2]) and near(wedge_coords(*al18) @ wedge_coords(*vs18), -4), "H18 Cauchy–Binet")
    ok(near(np.linalg.det(np.column_stack([form_image(al18, q) for q in vs18])), -4), "H18 像的有向面積")
    E3 = np.eye(3)
    ok(near([[pair_det([E3[i] for i in I], [E3[j] for j in J]) for J in wedge_index(3, 2)] for I in wedge_index(3, 2)], np.eye(3)), "H18 I₃")
    # H19
    sh = shuffles(2, 1)
    ok([(tuple(q + 1 for q in p), s) for p, s in sh] == [((1, 2, 3), 1), ((1, 3, 2), -1), ((2, 3, 1), 1)] and len(shuffles(2, 2)) == 6, "H19 洗牌")
    al19, be19 = kform({(0, 1): 1, (1, 2): 2}), kform({(0,): 3, (2,): -1})
    vs19 = [np.array([1.0, 0, 0]), np.array([1.0, 2, 0]), np.array([1.0, 1, 3])]
    terms = shuffle_terms(al19, 2, be19, 1, vs19)
    ok(near([q for _, _, q in terms], [0, -3, 33]) and near(sum(q for _, _, q in terms), 30), "H19 三項")
    ok(near(5 * np.linalg.det(np.array(vs19)), 30) and near(alt_full(al19, 2, be19, 1, vs19), 30), "H19 5·6、全和")
    # H20
    b20, db = frame_extension((0.6, 0, 0.8))
    ok(near(b20, [[0.8, 0, 0], [0.6, 1, 0], [0, 0, 1]]) and near(db, 0.8) and near(frame_extension((1, 0, 0))[1], 0), "H20")
    ok(near(np.linalg.det(np.column_stack([[0.6, 0, 0.8], [1, 0, 0], [0, 1, 0]])), 0.8), "H20 {n,e1,e2}")
    # H21
    a21 = tangent_proj((0.6, 0, 0.8))
    ok(near(a21, [[0.64, 0, -0.48], [0, 1, 0], [-0.48, 0, 0.36]]) and mat_rank(a21) == 2, "H21 I − ppᵀ")
    ok(near(np.sort(np.linalg.eigvalsh(a21)), [0, 1, 1]) and near(a21.T @ [0.6, 0, 0.8], 0) and near(np.linalg.det(a21[:2, :2]), 0.64), "H21 特徵值、子式")
    # H22
    c22, t22 = normal_quotient((1, 2, 3), (0.6, 0, 0.8))
    ok(near(c22, 3.0) and near(t22, [-0.8, 2, 0.6]) and near(t22 @ [0.6, 0, 0.8], 0), "H22 3.0")
    ok(near(mobius_line(0.7) @ mobius_perp(0.7), 0) and near(mobius_perp(TAU), -mobius_perp(0)), "H22 Möbius 商")
    # H23
    ok([mobius_monodromy(k) for k in (1, 2, 3, 4)] == [-1, 1, -1, 1], "H23 (−1)ᵏ")
    ok(near(mobius_pullback(2, 1.3), mobius_line(2 * 1.3)) and near(mobius_pullback(2, TAU), mobius_pullback(2, 0)), "H23 纖維")
    # H24
    ok(near(jacobian(lambda q: np.array([q[0], q[0] ** 2]), [1.0]).ravel(), [1, 2]), "H24 f̃_*")
    ok(near(fig8(0), 0) and near(fig8(pi), 0) and near(fig8_vel(0), [2, 1]) and near(fig8_vel(pi), [2, -1]), "H24 8 字")
    clat = lambda s: np.array([np.sin(pi / 3) * np.cos(s), np.sin(pi / 3) * np.sin(s), np.cos(pi / 3)])  # noqa: E731
    ok(near(fd1(clat, 0.4) @ clat(0.4), 0) and near(np.linalg.norm(fd1(clat, 0.4)), 0.8660) and near(lat_speed(pi / 3), 0.8660), "H24 緯線")
    # H25
    p25 = np.array([0.6, 0, 0.8])
    ok(near(tn_sum((0.8, 0, -0.6), 2, p25), [2, 0, 1]) and near(tn_split((2, 0, 1), p25)[1], 2) and near(tn_split((2, 0, 1), p25)[0], [0.8, 0, -0.6]), "H25 TS²⊕N")
    F1a, F2a = ll_frame(0.9)
    F1b, F2b = ll_frame(0.9 + TAU)
    ok(near(F1a, F1b) and near(F2a, F2b) and near(F1a @ F2a, 0) and near(np.linalg.norm(F1a), 1), "H25 L⊕L 週期")
    ok(near(np.linalg.det([[np.cos(0.45), -np.sin(0.45)], [np.sin(0.45), np.cos(0.45)]]), 1) and near(-np.eye(2), expm(pi * J2)), "H25 −I = 旋轉 π")
    # H26
    g26, h26 = np.array([[2, 1], [1, 1]], float), np.array([[1, 0], [3, 1]], float)
    al26, v26 = rng.normal(size=2), rng.normal(size=2)
    ok(near(dual_transition(g26), [[1, -1], [-1, 2]]) and near((dual_transition(g26) @ al26) @ (g26 @ v26), al26 @ v26), "H26 對偶")
    ok(near(np.linalg.det(g26), 1) and kron_map(g26, h26).shape == (4, 4) and mat_rank(kron_map(g26, h26)) == 4, "H26 ∧²、⊗")
    A26 = rng.normal(size=(2, 2))
    ok(near(hom_transition(g26, h26, A26).ravel(), kron_map(h26, dual_transition(g26)) @ A26.ravel()) and (-1) * (-1) == 1, "H26 Hom、L⊗L")
    G26 = metric_transition(g26, np.eye(2))
    ok(near(G26, G26.T) and np.all(np.linalg.eigvalsh(G26) > 0), "H26 度量")
    # H27
    ok(near(vv1_example((2, 1), (3, 4)), [3, 8]) and _math.comb(3, 2) * 2 == 6, "H27 (3,8)")
    # H28
    ident = lambda q: np.asarray(q, float)  # noqa: E731
    uu, vv = rng.normal(size=3), rng.normal(size=3)
    ok(near(vv_product(ident, 1, ident, 1, cross3, [uu, vv]), 2 * np.cross(uu, vv)) and near(vv_product(ident, 1, ident, 1, cross3, [E3[0], E3[1]]), [0, 0, 2]), "H28 2u×v")
    ok(near(vv_product(ident, 1, ident, 1, dot3, [uu, vv]), 0), "H28 點積 0")
    ok(near(np.cross(np.cross(E3[0], E3[0]), E3[1]), 0) and near(np.cross(E3[0], np.cross(E3[0], E3[1])), -E3[1]), "H28 不結合")
    A28 = rng.normal(size=(3, 3))
    al28 = lambda a, b: np.cross(a, b)  # noqa: E731
    be28 = lambda c: A28 @ c  # noqa: E731
    ws = list(rng.normal(size=(3, 3)))
    ok(near(vv_product(al28, 2, be28, 1, cross3, ws), vv_product_full(al28, 2, be28, 1, cross3, ws)), "H28 (21.3) = (21.4)")
    Ax, Ay, Bx, By = (rng.normal(size=(2, 2)) for _ in range(4))
    ok(near(vform_wedge({(0,): Ax, (1,): Ay}, {(0,): Bx, (1,): By}, matmul)[(0, 1)], Ax @ By - Ay @ Bx), "H28 Ex 21.2")
    # H29
    fz2 = lambda q: np.array([q[0] ** 2 - q[1] ** 2, 2 * q[0] * q[1]])  # noqa: E731
    ok(near(jacobian(fz2, (1, 1)), [[2, -2], [2, 2]]) and near(jacobian(fz2, (1, 1)) @ (1, 2), [-2, 6]) and near(dir_deriv(fz2, (1, 1), (1, 2)), [-2, 6]), "H29 (−2,6)")
    Bm = np.column_stack([[1, 1], [1, -1]]).astype(float)
    ok(near(Bm @ dir_deriv(lambda q: np.linalg.solve(Bm, fz2(q)), (1, 1), (1, 2)), [-2, 6]), "H29 換基底")
    # H30
    P30 = lambda q: np.array([q[0] * q[1], q[1]])  # noqa: E731
    Q30 = lambda q: np.array([q[0] ** 2, -q[0]])  # noqa: E731
    ok(near(d_vv1(P30, Q30, (2, 1)), [2, -2]) and near(d_vv1(P30, Q30, (-1.5, 0.3)), [-1.5, -2]), "H30 dω = (x, −2)")
    X30 = lambda q: np.array([1.0, 0.0])  # noqa: E731
    Y30 = lambda q: np.array([0.0, q[0]])  # noqa: E731
    ok(near(lie_bracket_num(X30, Y30, (2, 1)), [0, 1]) and near(d_formula(P30, Q30, X30, Y30, (2, 1)), [4, -4], 1e-4), "H30 (4,−4)")
    a30 = {(0,): sp.Matrix([y * z, 0]), (1,): sp.Matrix([0, x])}
    b30 = {(2,): sp.Matrix([x**2, 0]), (0,): sp.Matrix([0, z])}
    dotm = lambda p, q: (p.T * q)[0, 0]  # noqa: E731
    lhs = vform_d(vform_wedge(a30, b30, dotm), (x, y, z))
    rhs = vform_add(vform_wedge(vform_d(a30, (x, y, z)), b30, dotm), vform_wedge(a30, vform_d(b30, (x, y, z)), dotm), -1)
    ok(vform_is_zero(vform_add(lhs, rhs, -1)), "H30 Prop 21.3")
    # H31
    al31 = {(0,): E12, (1,): E21}
    ok(near(vform_wedge(al31, al31, matmul)[(0, 1)], HH) and near(vform_bracket(al31, al31)[(0, 1)], 2 * HH), "H31 2H")
    ok(near(comm(E12, E21) - comm(E21, E12), 2 * HH), "H31 (21.10)")
    Ri = lambda: rng.integers(-3, 4, (2, 2)).astype(float)  # noqa: E731
    a31 = {(0,): Ri(), (1,): Ri(), (2,): Ri()}
    b31 = {(0, 1): Ri(), (0, 2): Ri(), (1, 2): Ri()}
    ok(vform_is_zero(vform_add(vform_bracket(a31, b31), vform_add(vform_wedge(a31, b31, matmul), vform_wedge(b31, a31, matmul), -1), -1)), "H31 Prop 21.7")
    ok(vform_is_zero(vform_add(vform_bracket(a31, b31), vform_bracket(b31, a31))), "H31 Prop 21.5")
    ok(vform_is_zero(vform_bracket(vform_bracket(a31, a31), a31)) and vform_is_zero(vform_bracket(b31, b31)), "H31 Jacobi、[β,β]")
    # H32
    mc = mc_axb()
    E12s = sp.Matrix(E12)
    ok(sp.simplify(mc["theta"][(0,)] - sp.Matrix([[1 / MC_A, 0], [0, 0]])) == sp.zeros(2) and sp.simplify(mc["theta"][(1,)] - E12s / MC_A) == sp.zeros(2), "H32 θ")
    ok(sp.simplify(mc["dtheta"][(0, 1)] + E12s / MC_A**2) == sp.zeros(2) and sp.simplify(mc["wedge"][(0, 1)] - E12s / MC_A**2) == sp.zeros(2), "H32 dθ、θ∧θ")
    ok(sp.simplify(mc["bracket"][(0, 1)] - 2 * mc["wedge"][(0, 1)]) == sp.zeros(2) and sp.simplify(mc["dtheta"][(0, 1)] + mc["bracket"][(0, 1)] / 2) == sp.zeros(2), "H32 MC")
    ok(near(float(mc["dtheta"][(0, 1)][0, 1].subs({MC_A: 2, MC_B: 1})), -0.25), "H32 −0.25")
    ok(sp.simplify(MC_A * mc["theta"][(0,)] - sp.Matrix(E11)) == sp.zeros(2) and sp.simplify(MC_A * mc["theta"][(1,)] - E12s) == sp.zeros(2)
       and near(comm(E11, E12), E12), "H32 左不變 [X,Y]=Y")
    ok(near(-comm(E11, E12), -E12) and near(0.5 * 2 * comm(E11, E12), E12), "H32 提示兩行")
    rot = lambda s: np.array([[np.cos(s), -np.sin(s)], [np.sin(s), np.cos(s)]])  # noqa: E731
    ok(near(np.linalg.inv(rot(0.7)) @ fd1(rot, 0.7), J2), "H32 SO(2)")
    # H33
    X33 = np.array([[1, 1], [0, 0]], float)
    ok(near(axb_exp(0.6, X33), [[np.exp(0.6), np.exp(0.6) - 1], [0, 1]]) and near(np.linalg.inv(axb_exp(0.6, X33)) @ fd1(lambda s: axb_exp(s, X33), 0.6), X33), "H33 c*θ = X")
    s_, t_ = sp.symbols("s t", real=True)
    pb = vform_pullback(mc["theta"], [sp.exp(s_), t_], (MC_A, MC_B), (s_, t_))
    ok(sp.simplify(pb[(0,)] - sp.Matrix(E11)) == sp.zeros(2) and sp.simplify(pb[(1,)] - sp.exp(-s_) * E12s) == sp.zeros(2), "H33 f*θ")
    pdt = vform_pullback(mc["dtheta"], [sp.exp(s_), t_], (MC_A, MC_B), (s_, t_))
    ok(sp.simplify(vform_d(pb, (s_, t_))[(0, 1)] - pdt[(0, 1)]) == sp.zeros(2) and sp.simplify(pdt[(0, 1)] + sp.exp(-s_) * E12s) == sp.zeros(2), "H33 f*dθ = df*θ")
    pbr = vform_pullback(mc["bracket"], [sp.exp(s_), t_], (MC_A, MC_B), (s_, t_))
    ok(sp.simplify(pbr[(0, 1)] - vform_bracket(pb, pb)[(0, 1)]) == sp.zeros(2), "H33 f*[θ,θ]")
    # H34
    R34 = R_const(0.25, (1, 0), (0, 1))
    ok(near(R34, [[0, 0.25], [-0.25, 0]]) and near(1 / 2**2, 0.25), "H34 K = 0.25")
    ok(near(R_const(0.25, (1, 0), (1, 2)), 2 * R34) and near(R_const(0.25, (1, 2), (1, 0)), -2 * R34) and near(R34, -R34.T), "H34 因子 2")
    # H35
    J35 = polar_jac(2, pi / 6)
    ok(near(J35.T @ J35, np.diag([1, 4])) and near(np.linalg.solve(J35, [1, 0]), [0.8660, -0.25]), "H35")
    ok(3 ** 3 == 27 and 2 * 2 * 4 == 16 and 1 * 4 == 4, "H35 維數")
    # H36
    Xd = lambda q: np.array([1.0, 0.0])  # noqa: E731
    Yd = lambda q: np.array([0.0, 1.0])  # noqa: E731
    fY = lambda q: q[0] ** 2 * Yd(q)  # noqa: E731
    ok(near(lie_bracket_num(Xd, fY, (1, 0)) - 1.0 * lie_bracket_num(Xd, Yd, (1, 0)), [0, 2]), "H36 (Xf)Y")
    Gam36 = np.zeros((2, 2, 2))
    Gam36[0, 0, 1] = 1.0
    ok(near(torsion_num(Gam36, Xd, Yd, (0.3, 0.2)), [1, 0]), "H36 T(∂1,∂2)")
    XP = lambda q: np.array([q[0] * q[1], 1 + q[0] ** 2])  # noqa: E731
    YP = lambda q: np.array([q[1] ** 2, q[0] - q[1]])  # noqa: E731
    f1, f2 = (lambda q: 1 + q[0] * q[1]), (lambda q: q[0] ** 2 - q[1])
    p36 = np.array([0.7, -0.4])
    ok(near(torsion_num(Gam36, lambda q: f1(q) * XP(q), lambda q: f2(q) * YP(q), p36), f1(p36) * f2(p36) * torsion_num(Gam36, XP, YP, p36), 1e-6), "H36 撓率是張量")
    ok(near(nabla_const(Gam36, XP, lambda q: f1(q) * YP(q), p36) - f1(p36) * nabla_const(Gam36, XP, YP, p36),
            dir_deriv(f1, p36, XP(p36)) * YP(p36), 1e-6), "H36 ∇ 對 Y 不是張量")
    # H37
    ok(sign_table(2) == [[-1, -1, -1], [-1, 1, -1], [-1, -1, -1]], "H37 號表")
    A37, B37 = np.array([[1, 2], [0, -1]], float), np.array([[0, 1], [3, 0]], float)
    al37 = {(0,): A37, (1,): B37}
    ok(near(comm(A37, B37), [[6, 2], [-6, -6]]) and near(vform_bracket(al37, al37)[(0, 1)], [[12, 4], [-12, -12]]), "H37 2[A,B]")
    ok(near(vform_wedge(al37, al37, matmul)[(0, 1)], comm(A37, B37)) and near(0.5 * vform_bracket(al37, al37)[(0, 1)], [[6, 2], [-6, -6]]), "H37 ∧、Alt 減半")
    ok(near(vform_bracket({(): A37}, {(0,): B37})[(0,)], -vform_bracket({(0,): B37}, {(): A37})[(0,)])
       and near(vform_bracket({(0,): A37}, {(1,): B37})[(0, 1)], vform_bracket({(1,): B37}, {(0,): A37})[(0, 1)]), "H37 兩例")
    print(f"dg_core 第 4 章：{cnt[0]} 項全部驗證通過")


# ============================================================================= 第 5 章（§22–§26）
# 第 5 章 API 一覽（本段第 2496–2551 行；函式第 2552–3496 行；check_ch5() 第 3498–3740 行）
# 向量叢的聯絡、曲率、示性類。依據 ref\ai\dg_reader_ch5.md（J1–J42 的數字都在 check_ch5() 裡；每段函式前有 # Jnn： 標記）。
# 約定（讀本 §6）：∇e = eω（框架是列向量）、Ω = dω + ω∧ω、ē = ea ⇒ ω̄ = a⁻¹ωa + a⁻¹da、Ω̄ = a⁻¹Ωa；楔積無 1/k!；
# det(λI + X) = Σ f_k λ^{r−k}；Σ_k = tr X^k；Pontrjagin 用通行慣例 p(E) = det(I + Ω/2π)（書 (24.1) 的 i 號差 (−1)^k，JR4）；
# Pf(J_{2m}) = 1、Pf(AᵀXA) = det A·Pf X；Hermite 內積第一變元線性；指標在 API 裡一律 0 起算，畫面上 +1。
#
# 外代數小工具（係數是 sympy 式）
#     XForm({多重指標: 係數})：+ − *（* 是楔積）、.coef(key, at)、.is_zero()、.deg()；xdx(i) 基本 1-形式；xd(a, X) 外微分
#     fm(rows) 形式矩陣；fm_fun(M) 函數矩陣；fm_mul、fm_add、fm_sub、fm_scale、fm_pow、fm_d(A, X)、fm_tr、fm_is_zero、
#     fm_curv(ω, X) = dω + ω∧ω；fm_gauge(a, ω, X) = a⁻¹ωa + a⁻¹da；fm_conj(a, M) = a⁻¹Ma；fm_coef(M, key, at)→ndarray
#     conj(a, X) = a⁻¹Xa（數值）
# §22 聯絡與曲率
#     j1_curv(x, y, bar=False)→Ω（或 Ω̄）的 dx∧dy 係數 2×2；j1_gauge()→a⁻¹da 的 dy 係數 [[0,1],[0,0]]；J1_A(y)                J1
#     j2_dinv(x, y)→(dx 部, dy 部)；j2_naive(x, y)→「微積分式」−(da)a⁻² 的 (dx 部, dy 部)                                     J2
#     j3_bianchi(p)→dict(dOm, Ow, wO)（dx∧dy∧dz 係數 2×2）；j3_curv(p)→Ω 各元素 {(0,1): …, (0,2): …, (1,2): …}                J3
#     j4_bianchi1(p)→dict(dtau, Om_th, w_tau)（dx∧dy∧dz 係數 3 維）                                                         J4
#     R_const_vec(K, X, Y, Z)；bianchi_cycle(K, X, Y, Z)→[R(X,Y)Z, R(Y,Z)X, R(Z,X)Y]                                       J5
#     Rm_h(h, X, Y, Z, W)；sec_h(h)→截面曲率矩陣（對角 0）；rand_rm(seed, n=4)（只有 (i)(ii) 對稱的 4 階張量 callable）；
#     octa_terms(Rm, X, Y, Z, W, book=False)→4 個面 [(式號, [(標籤, 值)×3])]；octa_vertices(Rm, X, Y, Z, W)→dict T,A,B,C,D,Bot  J6
#     polar_nabla_dtheta(r) = −1/r；polar_prod(r) = −2/r；dtheta_norm(r) = 1/r                                               J7
#     j8_terms()→(−0.5, 0.25, 0.25)；j8_sec(x, y)→(K_xy, K_yz)；j8_cyclic(i, j, k, l, at)（循環和）                           J8
#     ricci_h(h) = (tr h)h − h²；scalar_h(h)；sphere_ricci(n, r) = (n−1)/r²；sphere_scalar(n, r) = n(n−1)/r²                  J9–J11
#     metric_curv(g, X)→dict(G, Rm, Ric, S)（sympy；Rm[i][j][k][l] = ⟨R(∂i,∂j)∂k, ∂l⟩）                                       J10、J11
#     sphere_omega_coord(φ)→(dφ 部, dθ 部)；sphere_gauge(φ)→a⁻¹da；sphere_conj(φ)→a⁻¹ω_e a；sphere_omega_on(φ)                J12
#     cap_area(φ0)；holonomy(φ0) ∈ [0, 2π)；lat_transport(φ0, t, v0=(1,0))→(e₁,e₂) 分量（RK4）；
#     sph_frame(φ, θ)→(p, e₁, e₂, n)；lat_vector3(φ0, t, v0)→(基點, ℝ³ 切向量)                                                J13
# §23 示性類
#     char_coeffs(X)→[f₁…f_r]；power_sums(X, k)→[Σ₁…Σ_k]；newton_residuals(X)→全 0                                          J14、J15
#     j16_entries(a=None)→2×2 的 {(i,j): 係數}（Ω 或 a⁻¹Ωa 的 2-形式元素）；j16_invariants(a=None)→dict(trO2, f2, trO_sq)（vol 係數）  J16
#     j17_info()→(tr Ω² 的單項數, d tr Ω² = 0?)                                                                             J17
#     j18_coeffs(t, x) = (sin t, t²x)；j18_integral(x) = (1 − cos 1, x/3)                                                    J18
#     j19_info()→dict（秩 1 transgression、Chern–Simons 驗證的布林）                                                          J19
#     sphere_density(z) = 4/(1+|z|²)²；z2_pull_density(z)；radial_euler(dens, R=None)＝(1/2π)∫dens dA；radial_euler_running(dens, n) J20
#     j21_pull_curv(u, v) = [[2u², 0], [2u⁴, 0]]；j21_check()                                                                J21
# §24 Pontrjagin
#     skew_powers(A, kmax)→[A, A², …]；is_sym(M)、is_skew(M)                                                                J22
#     skew4(a, b, c, d, e, f)；pf(A)（遞迴展開，數字或 sympy）；pont_std(X) = [1, p₁, p₂, …]（det(I + X/2π) 依次數）；pont_tu(X)（書的 i 號）  J24
#     gauss_eq(h)→dict(f2, trO2, pf)（Ω^i_j = ηⁱ∧ηʲ、η = hθ，ℝ⁴ 的 vol 係數）                                                 J25、J32、J40
#     whitney_blocks(x, y)→(det₁, det₂, det)（通行）；whitney_blocks_tu(x, y)                                                 J26
#     sphere_frame_conn(φ)→(dφ 部, dθ 部) 3×3（Ẽ = EᵀdE）；j27_flat()                                                         J27
# §25 Euler、Chern
#     orient_det(A)；rot2(θ)；pf(RᵀSR)                                                                                       J28、J29
#     perfect_matchings(n)→[(配對, 號)]（號 = (−1)^{交叉數}）；crossings(配對)；pf_terms(X)→[(配對, 號, 乘積)]；skew_from_upper(vals, n)  J30
#     random_SO(n, seed)、random_O_minus(n, seed)                                                                            J31
#     spheroid_point(u, v, a, c)、spheroid_K(u, a, c)、spheroid_dA(u, a, c)、spheroid_area(a, c)；torus_point(u, v, R, r)、torus_dA(u, R, r)；
#     sphere_point(u, v, R)；gb_total(kind, **kw)＝(1/2π)∫K dA；gb_running(kind, n, **kw)→由北極（u = 0）掃到南極的累積值      J33
#     genus_chi(g) = 2 − 2g；genus_tori(g, R, r)→環面中心 x 座標（虧格 g 示意＝g 個環面融合）；genus_K(x, y, z, g, R, r)（示意 K） J37
#     herm(z, w) = Σ z_j w̄_j                                                                                                J34
#     cp1_h(z)、cp1_omega(z)（dz 係數）、cp1_curv(z)（dx∧dy 係數 2i/(1+|z|²)²）、cp1_c1(z)、cp1_c1_total()                      J35、J36
#     chern_cpn(n)→[C(n+1,k)]；p1_from_chern(c1sq, c2)；realified_cp2()→(1+h)³(1−h)³ 係數                                    J36
#     CHAR_NUMBERS（流形→dict）；todd_genus(c1sq, c2)                                                                        J38
#     signature(Q)；hyperbolic_H()；e8_cartan()；k3_form()                                                                    J39、J41
#     series_sqrt_tanh(n)→√t/tanh√t 係數；L1(p1)；L2(p1, p2)                                                                 J41
#     todd_series(n)→t/(1−e^{−t}) 係數；rr_curve(d, g)；chi_cp2(d)                                                           J42
# 自我測試：check_ch5()（python utils/dg_core.py 會一起跑）
from functools import lru_cache as _lru  # noqa: E402

PHI_S, THETA_S = sp.symbols("phi theta", positive=True)


# ----------------------------------------------------------------------------- 外代數小工具
def _isign(seq):
    seq = list(seq)
    inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
    return -1 if inv % 2 else 1


class XForm:
    """微分形式 {遞增多重指標 tuple（0 起算）: sympy 係數}；+、−、*（楔積）；數字自動當 0-形式。"""

    def __init__(self, t=None):
        self.t = {}
        for k, c in (t or {}).items():
            c = sp.sympify(c)
            if c != 0:
                self.t[tuple(k)] = c

    @staticmethod
    def of(q):
        return q if isinstance(q, XForm) else XForm({(): q})

    def __add__(self, o):
        o = XForm.of(o)
        r = dict(self.t)
        for k, c in o.t.items():
            r[k] = r.get(k, 0) + c
        return XForm(r)

    __radd__ = __add__

    def __neg__(self):
        return XForm({k: -c for k, c in self.t.items()})

    def __sub__(self, o):
        return self + (-XForm.of(o))

    def __rsub__(self, o):
        return XForm.of(o) + (-self)

    def __mul__(self, o):
        o = XForm.of(o)
        r = {}
        for I, c in self.t.items():
            for J, e in o.t.items():
                if set(I) & set(J):
                    continue
                K = I + J
                key = tuple(sorted(K))
                r[key] = r.get(key, 0) + _isign(K) * c * e
        return XForm(r)

    def __rmul__(self, o):
        return XForm.of(o) * self

    def coef(self, key=(), at=None):
        c = self.t.get(tuple(key), sp.Integer(0))
        return float(sp.N(sp.sympify(c).subs(at), 30)) if at is not None else sp.simplify(c)

    def is_zero(self):
        return all(sp.simplify(c) == 0 for c in self.t.values())

    def deg(self):
        return max((len(k) for k in self.t), default=0)

    def subs(self, d):
        return XForm({k: sp.sympify(c).subs(d) for k, c in self.t.items()})


def xdx(i):
    return XForm({(i,): 1})


def xd(a, X):
    r = {}
    for I, c in XForm.of(a).t.items():
        for k, s in enumerate(X):
            if k in I:
                continue
            dc = sp.diff(c, s)
            if dc == 0:
                continue
            K = (k,) + I
            key = tuple(sorted(K))
            r[key] = r.get(key, 0) + _isign(K) * dc
    return XForm(r)


def fm(rows):
    return [[XForm.of(e) for e in row] for row in rows]


def fm_fun(M):
    M = sp.Matrix(M)
    return [[XForm.of(M[i, j]) for j in range(M.shape[1])] for i in range(M.shape[0])]


def fm_mul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), XForm()) for j in range(len(B[0]))] for i in range(len(A))]


def fm_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def fm_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def fm_scale(s, A):
    return [[XForm.of(s) * e for e in row] for row in A]


def fm_pow(A, k):
    R = A
    for _ in range(k - 1):
        R = fm_mul(R, A)
    return R


def fm_d(A, X):
    return [[xd(e, X) for e in row] for row in A]


def fm_tr(A):
    return sum((A[i][i] for i in range(len(A))), XForm())


def fm_is_zero(A):
    return all(e.is_zero() for row in A for e in row)


def fm_curv(w, X):
    return fm_add(fm_d(w, X), fm_mul(w, w))


def fm_gauge(a, w, X):
    a = sp.Matrix(a)
    ai = a.inv()
    return fm_add(fm_mul(fm_mul(fm_fun(ai), w), fm_fun(a)), fm_mul(fm_fun(ai), fm_d(fm_fun(a), X)))


def fm_conj(a, M):
    a = sp.Matrix(a)
    return fm_mul(fm_mul(fm_fun(a.inv()), M), fm_fun(a))


def fm_coef(M, key, at=None):
    if at is None:
        return sp.Matrix(len(M), len(M[0]), lambda i, j: M[i][j].coef(key))
    return np.array([[e.coef(key, at) for e in row] for row in M], float)


def conj(a, X):
    a, X = np.asarray(a, float), np.asarray(X, float)
    return np.linalg.solve(a, X @ a)


# ----------------------------------------------------------------------------- §22
# J1：ℝ² 上 ω = [[x dy, 0], [dx, 0]]，a = [[1, y], [0, 1]]
@_lru(None)
def _j1():
    X = (x, y)
    w = fm([[x * xdx(1), 0], [xdx(0), 0]])
    a = sp.Matrix([[1, y], [0, 1]])
    wbar = fm_gauge(a, w, X)
    return dict(X=X, w=w, a=a, Om=fm_curv(w, X), wbar=wbar, Ombar=fm_curv(wbar, X))


def J1_A(y_):
    return np.array([[1.0, y_], [0.0, 1.0]])


def j1_curv(x_, y_, bar=False):
    """Ω（bar=True 時 Ω̄ = a⁻¹Ωa）在 (x, y) 的 dx∧dy 係數。"""
    if bar:
        return np.array([[1 - x_ * y_, y_ * (1 - x_ * y_)], [x_, x_ * y_]], float)
    return np.array([[1.0, 0.0], [x_, 0.0]])


def j1_gauge():
    """規範項 a⁻¹da 的 dy 係數（dx 係數為 0）。"""
    return np.array([[0.0, 1.0], [0.0, 0.0]])


# J2：a = [[1+x², y], [x, 1]] 的 d(a⁻¹) = −a⁻¹(da)a⁻¹
def _j2_a(x_, y_):
    return np.array([[1 + x_ * x_, y_], [x_, 1.0]]), np.array([[2 * x_, 0.0], [1.0, 0.0]]), np.array([[0.0, 1.0], [0.0, 0.0]])


def j2_dinv(x_, y_):
    a, ax, ay = _j2_a(x_, y_)
    ai = np.linalg.inv(a)
    return -ai @ ax @ ai, -ai @ ay @ ai


def j2_naive(x_, y_):
    a, ax, ay = _j2_a(x_, y_)
    ai2 = np.linalg.matrix_power(np.linalg.inv(a), 2)
    return -ax @ ai2, -ay @ ai2


# J3：ℝ³ 上 ω = [[x dy, dz], [y dx, 0]]
@_lru(None)
def _j3():
    X = (x, y, z)
    w = fm([[x * xdx(1), xdx(2)], [y * xdx(0), 0]])
    Om = fm_curv(w, X)
    return dict(X=X, w=w, Om=Om, dOm=fm_d(Om, X), Ow=fm_mul(Om, w), wO=fm_mul(w, Om))


def j3_bianchi(p=(0, 0, 0)):
    d = _j3()
    at = dict(zip(d["X"], p))
    return {k: fm_coef(d[k], (0, 1, 2), at) for k in ("dOm", "Ow", "wO")}


def j3_curv(p=(0, 0, 0)):
    d = _j3()
    at = dict(zip(d["X"], p))
    return [[{K: e.coef(K, at) for K in ((0, 1), (0, 2), (1, 2))} for e in row] for row in d["Om"]]


# J4：第一 Bianchi（有撓率）
@_lru(None)
def _j4():
    X = (x, y, z)
    th = [[xdx(0)], [xdx(1)], [xdx(2)]]
    w = fm([[0, z * xdx(0), 0], [0, 0, x * xdx(1)], [y * xdx(2), 0, 0]])
    tau = fm_add(fm_d(th, X), fm_mul(w, th))
    Om = fm_curv(w, X)
    return dict(X=X, th=th, w=w, tau=tau, Om=Om, dtau=fm_d(tau, X), Om_th=fm_mul(Om, th), w_tau=fm_mul(w, tau))


def j4_bianchi1(p=(0, 0, 0)):
    d = _j4()
    at = dict(zip(d["X"], p))
    return {k: fm_coef(d[k], (0, 1, 2), at).ravel() for k in ("dtau", "Om_th", "w_tau")}


# J5：常曲率 R(X,Y)Z = K(⟨Y,Z⟩X − ⟨X,Z⟩Y)
def R_const_vec(K, X, Y, Z):
    X, Y, Z = (np.asarray(q, float) for q in (X, Y, Z))
    return K * ((Y @ Z) * X - (X @ Z) * Y)


def bianchi_cycle(K, X, Y, Z):
    return [R_const_vec(K, X, Y, Z), R_const_vec(K, Y, Z, X), R_const_vec(K, Z, X, Y)]


# J6：Gauss 方程模型 Rm(X,Y,Z,W) = h(X,W)h(Y,Z) − h(X,Z)h(Y,W)
def Rm_h(h, X, Y, Z, W):
    h = np.asarray(h, float)
    b = lambda p, q: float(np.asarray(p, float) @ h @ np.asarray(q, float))  # noqa: E731
    return b(X, W) * b(Y, Z) - b(X, Z) * b(Y, W)


def sec_h(h):
    n = len(h)
    E = np.eye(n)
    return np.array([[0.0 if i == j else Rm_h(h, E[i], E[j], E[j], E[i]) for j in range(n)] for i in range(n)])


def rand_rm(seed=5, n=4):
    """隨機 4 階張量，只滿足 (i) R(X,Y)=−R(Y,X) 與 (ii) 後兩變元斜對稱（不滿足 Bianchi）；回傳 callable Rm(a,b,c,d)（指標 0 起算）。"""
    T = np.random.default_rng(seed).normal(size=(n,) * 4)
    T = T - T.transpose(1, 0, 2, 3)
    T = T - T.transpose(0, 1, 3, 2)
    return lambda a, b, c, d: float(T[a, b, c, d])


_OCTA = {  # (式號, 三項)；每項 = 4 個字母（R(·,·)·, ·）；JR1：書印的 (22.6) 中項是 XWYX
    "22.5": ("XYZW", "YZXW", "ZXYW"),
    "22.6": ("YZWX", "ZWYX", "WYZX"),
    "22.7": ("ZXWY", "XWZY", "WZXY"),
    "22.8": ("WYXZ", "YXWZ", "XWYZ"),
}


def octa_terms(Rm, X=0, Y=1, Z=2, W=3, book=False):
    """四條 Bianchi (22.5)–(22.8)：[(式號, [(標籤, 值)×3])]；Rm 吃四個 X/Y/Z/W 的值（指標或向量）。book=True 用書印的 (22.6)。"""
    val = {"X": X, "Y": Y, "Z": Z, "W": W}
    out = []
    for k, terms in _OCTA.items():
        ts = list(terms)
        if book and k == "22.6":
            ts[1] = "XWYX"
        out.append((k, [(s, Rm(*[val[c] for c in s])) for s in ts]))
    return out


def octa_vertices(Rm, X=0, Y=1, Z=2, W=3):
    """八面體六頂點：T = Rm(X,Y,Z,W)（上）、Bot = Rm(Z,W,X,Y)（下）、A = Rm(Y,Z,X,W)、B = Rm(Z,X,Y,W)、C = Rm(W,Y,X,Z)、D = Rm(X,W,Y,Z)。
    上面兩面 (22.5) = {T,A,B}、(22.8) = {T,C,D}；下面兩面 (22.6) = {Bot,A,C}、(22.7) = {Bot,B,D}（差號，見 octa_terms）。"""
    val = {"X": X, "Y": Y, "Z": Z, "W": W}
    lab = {"T": "XYZW", "Bot": "ZWXY", "A": "YZXW", "B": "ZXYW", "C": "WYXZ", "D": "XWYZ"}
    return {k: (s, Rm(*[val[c] for c in s])) for k, s in lab.items()}


# J7：極座標
def polar_nabla_dtheta(r):
    return -1.0 / r


def polar_prod(r):
    return -2.0 / r


def dtheta_norm(r):
    return 1.0 / r


# J8–J11：由度量算曲率
def metric_curv(g, X):
    """sympy：dict(G = Γ[k][i][j], R[l][i][j][k]（R(∂i,∂j)∂k 的 ∂l 分量）, Rm[i][j][k][l] = ⟨R(∂i,∂j)∂k, ∂l⟩, Ric, S)。"""
    g = sp.Matrix(g)
    n = len(X)
    G = christoffel(g, X)
    R = [[[[sp.diff(G[l][j][k], X[i]) - sp.diff(G[l][i][k], X[j])
             + sum(G[l][i][m] * G[m][j][k] - G[l][j][m] * G[m][i][k] for m in range(n))
             for k in range(n)] for j in range(n)] for i in range(n)] for l in range(n)]
    Rm = [[[[sum(g[l, m] * R[m][i][j][k] for m in range(n)) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
    Ric = sp.Matrix(n, n, lambda j, k: sp.simplify(sum(R[i][i][j][k] for i in range(n))))
    gi = g.inv()
    S = sp.simplify(sum(gi[j, k] * Ric[j, k] for j in range(n) for k in range(n)))
    return dict(G=G, R=R, Rm=Rm, Ric=Ric, S=S)


@_lru(None)
def _j8():
    X = (x, y, z)
    g = sp.diag(1, 1 + x ** 2, 1 + y ** 2)
    d = metric_curv(g, X)
    G, Rm = d["G"], d["Rm"]

    def nab(m, i, j, k, l):
        e = sp.diff(Rm[i][j][k][l], X[m])
        for p in range(3):
            e -= G[p][m][i] * Rm[p][j][k][l] + G[p][m][j] * Rm[i][p][k][l] + G[p][m][k] * Rm[i][j][p][l] + G[p][m][l] * Rm[i][j][k][p]
        return e
    return dict(X=X, g=g, Rm=Rm, nab=nab)


def j8_cyclic(i, j, k, l, at=(1, 1, 0)):
    """J8 度量的第二 Bianchi 三個循環項：(i, j, k) = X, Y, Z 的座標指標，l = (V, W) 的指標對；
    回傳 [(∇_X Rm)(Y,Z,V,W), (∇_Y Rm)(Z,X,V,W), (∇_Z Rm)(X,Y,V,W)] 在 at 的值。"""
    d = _j8()
    pt = dict(zip(d["X"], at))
    V, W = l
    return [float(sp.N(d["nab"](a, b, c, V, W).subs(pt))) for a, b, c in ((i, j, k), (j, k, i), (k, i, j))]


def j8_terms():
    """(X, Y, Z) = (∂x, ∂y, ∂z)、V = ∂y、W = ∂z、點 (1, 1, 0)：三個循環項 (−0.5, 0.25, 0.25)。"""
    return tuple(j8_cyclic(0, 1, 2, (1, 2)))


def j8_sec(x_, y_):
    """g = dx² + (1+x²)dy² + (1+y²)dz² 的截面曲率 (K(∂x,∂y), K(∂y,∂z))。"""
    return -1.0 / (1 + x_ * x_) ** 2, -1.0 / ((1 + x_ * x_) * (1 + y_ * y_) ** 2)


# J9–J11
def ricci_h(h):
    h = np.asarray(h, float)
    return np.trace(h) * h - h @ h


def scalar_h(h):
    return float(np.trace(ricci_h(h)))


def sphere_ricci(n, r=1.0):
    return (n - 1) / r ** 2


def sphere_scalar(n, r=1.0):
    return n * (n - 1) / r ** 2


# J12：單位球座標框架 (∂φ, ∂θ) ↔ 正交框架，a = diag(1, 1/sin φ)
def sphere_omega_coord(phi_):
    """ω_e 的 (dφ 係數, dθ 係數)。"""
    s, c = np.sin(phi_), np.cos(phi_)
    return np.array([[0.0, 0.0], [0.0, c / s]]), np.array([[0.0, -s * c], [c / s, 0.0]])


def sphere_gauge(phi_):
    """a⁻¹da 的 (dφ 係數, dθ 係數)：dφ 部 = diag(0, −cot φ)。"""
    return np.array([[0.0, 0.0], [0.0, -np.cos(phi_) / np.sin(phi_)]]), np.zeros((2, 2))


def sphere_conj(phi_):
    """a⁻¹ω_e a 的 (dφ 係數, dθ 係數)。"""
    a = np.diag([1.0, 1.0 / np.sin(phi_)])
    P, T = sphere_omega_coord(phi_)
    return conj(a, P), conj(a, T)


def sphere_omega_on(phi_):
    c = np.cos(phi_)
    return np.zeros((2, 2)), np.array([[0.0, -c], [c, 0.0]])


@_lru(None)
def _j12():
    X = (PHI_S, THETA_S)
    g = sp.Matrix([[1, 0], [0, sp.sin(PHI_S) ** 2]])
    G = christoffel(g, X)
    we = [[sum((G[i][k][j] * xdx(k) for k in range(2)), XForm()) for j in range(2)] for i in range(2)]
    a = sp.diag(1, 1 / sp.sin(PHI_S))
    wbar = fm_gauge(a, we, X)
    return dict(X=X, we=we, a=a, wbar=wbar, Om_e=fm_curv(we, X), Om_bar=fm_curv(wbar, X))


# J13：緯線拉回與和樂
def cap_area(phi0):
    return TAU * (1 - np.cos(phi0))


def holonomy(phi0):
    return float(np.mod(-TAU * np.cos(phi0), TAU))


def lat_transport(phi0, t_, v0=(1.0, 0.0), n=None):
    """沿緯線 c(t) = (φ0, t) 平行移動：v' = −ω(c')v，ω(c') = [[0, −cos φ0], [cos φ0, 0]]；回傳 v(t) 的 (e₁, e₂) 分量（RK4）。"""
    c = np.cos(phi0)
    Aw = np.array([[0.0, -c], [c, 0.0]])
    n = n or max(40, int(400 * abs(t_) / TAU) + 1)
    _, ys = rk4(lambda s, q: -Aw @ q, np.asarray(v0, float), 0.0, float(t_), n)
    return ys[-1]


def sph_frame(phi_, theta_):
    """單位球：p、e₁ = ∂φ（向南）、e₂ = ∂θ/sin φ（向東）、n = e₁ × e₂（外法向）。"""
    sf, cf, st, ct = np.sin(phi_), np.cos(phi_), np.sin(theta_), np.cos(theta_)
    p = np.array([sf * ct, sf * st, cf])
    e1 = np.array([cf * ct, cf * st, -sf])
    e2 = np.array([-st, ct, 0.0])
    return p, e1, e2, np.cross(e1, e2)


def lat_vector3(phi0, t_, v0=(1.0, 0.0)):
    p, e1, e2, _ = sph_frame(phi0, t_)
    a, b = lat_transport(phi0, t_, v0)
    return p, a * e1 + b * e2


# ----------------------------------------------------------------------------- §23
# J14、J15：不變多項式
def char_coeffs(X):
    """det(λI + X) = λ^r + f₁λ^{r−1} + … + f_r：回傳 [f₁, …, f_r]。"""
    X = np.asarray(X, float)
    return [float(c) for c in np.poly(-X)[1:]]


def power_sums(X, k=None):
    X = np.asarray(X, float)
    k = k or len(X)
    return [float(np.trace(np.linalg.matrix_power(X, j))) for j in range(1, k + 1)]


def newton_residuals(X):
    """Σ_k − f₁Σ_{k−1} + … + (−1)^{k−1}f_{k−1}Σ₁ + (−1)^k k f_k，k = 1..r（應全為 0）。"""
    f = char_coeffs(X)
    S = power_sums(X)
    out = []
    for k in range(1, len(f) + 1):
        s = S[k - 1] + sum((-1) ** j * f[j - 1] * S[k - j - 1] for j in range(1, k)) + (-1) ** k * k * f[k - 1]
        out.append(float(s))
    return out


# J16：ℝ⁴ 一點的常係數 2-形式矩陣
def _j16(a=None):
    O = [[xdx(0) * xdx(1), xdx(0) * xdx(2)], [xdx(1) * xdx(3), xdx(2) * xdx(3)]]
    return fm_conj(sp.Matrix(a), O) if a is not None else O


def j16_entries(a=None):
    """Ω（或 a⁻¹Ωa）的 2×2 元素，每格 {(i, j): 係數}（0 起算，dxⁱ∧dxʲ）。"""
    return [[{k: float(c) for k, c in e.t.items() if c != 0} for e in row] for row in _j16(a)]


def j16_invariants(a=None):
    O = _j16(a)
    vol = (0, 1, 2, 3)
    trO2 = fm_tr(fm_mul(O, O)).coef(vol)
    f2 = (O[0][0] * O[1][1] - O[0][1] * O[1][0]).coef(vol)
    trsq = (fm_tr(O) * fm_tr(O)).coef(vol)
    return dict(trO2=float(trO2), f2=float(f2), trO_sq=float(trsq))


# J17：ℝ⁵ 上 tr Ω² 非零而閉
@_lru(None)
def j17_info():
    X5 = sp.symbols("x1:6", real=True)
    w = fm([[X5[1] * xdx(0) + X5[4] * xdx(3), X5[2] * xdx(1)], [X5[3] * xdx(2) + X5[0] * xdx(4), X5[0] * X5[2] * xdx(3)]])
    O = fm_curv(w, X5)
    t2 = fm_tr(fm_mul(O, O))
    return len([c for c in t2.t.values() if sp.simplify(c) != 0]), xd(t2, X5).is_zero()


# J18：ω_t = sin t dx + t²x dy
def j18_coeffs(t_, x_):
    return float(np.sin(t_)), float(t_ * t_ * x_)


def j18_integral(x_):
    return float(1 - np.cos(1.0)), x_ / 3.0


# J19：transgression、Chern–Simons
@_lru(None)
def j19_info():
    X2 = (x, y)
    rank1 = (xd(x * xdx(1), X2) - xdx(0) * xdx(1)).is_zero()
    Y = sp.symbols("y1:5", real=True)
    A = fm([[Y[0] * xdx(1), Y[2] * xdx(3)], [Y[1] * xdx(2), Y[3] * xdx(0) + Y[0] * xdx(2)]])
    dA = fm_d(A, Y)
    O1 = fm_add(dA, fm_mul(A, A))
    cs = fm_tr(fm_add(fm_mul(A, dA), fm_scale(sp.Rational(2, 3), fm_mul(fm_mul(A, A), A))))
    s_ = sp.Symbol("s")
    Ot = fm_add(fm_scale(s_, dA), fm_scale(s_ ** 2, fm_mul(A, A)))
    integ = fm_tr(fm_scale(2, fm_mul(Ot, A)))
    cs2 = XForm({k: sp.integrate(c, (s_, 0, 1)) for k, c in integ.t.items()})
    return dict(rank1=rank1, nonzero=not fm_tr(fm_mul(O1, O1)).is_zero(),
                cs_d=(fm_tr(fm_mul(O1, O1)) - xd(cs, Y)).is_zero(), cs_int=(cs2 - cs).is_zero())


# J20：S² = ℂ ∪ {∞}，f(z) = z²
def sphere_density(zc):
    return 4.0 / (1 + abs(zc) ** 2) ** 2


def z2_pull_density(zc):
    return 16.0 * abs(zc) ** 2 / (1 + abs(zc) ** 4) ** 2


def radial_euler(dens, R=None, n=400):
    """(1/2π)∫_{|z|<R} dens dA（dens 只依 |z|）；R=None 為整個 ℂ（ρ = tan s 換變數）。"""
    if R is None:
        return gauss(lambda s: np.array([dens(np.tan(q)) * np.tan(q) / np.cos(q) ** 2 for q in s]), 0, PI_HALF, n)
    return gauss(lambda r_: np.array([dens(q) * q for q in r_]), 0, R, n)


PI_HALF = np.pi / 2


def radial_euler_running(dens, n=60):
    """計數器用：ρ = tan(s)，s 從 0 到 π/2 等分 n 段的累積 (1/2π)∫dens dA（最後一個 = 總和）。"""
    ss = np.linspace(0, PI_HALF, n + 1)
    vals = [0.0]
    for a_, b_ in zip(ss[:-1], ss[1:]):
        vals.append(vals[-1] + gauss(lambda s: np.array([dens(np.tan(q)) * np.tan(q) / np.cos(q) ** 2 for q in s]), a_, b_, 40))
    return np.array(vals)


# J21：沿 f(u, v) = (u², uv) 拉回 J1
def j21_pull_curv(u_, v_):
    return np.array([[2 * u_ ** 2, 0.0], [2 * u_ ** 4, 0.0]])


@_lru(None)
def j21_check():
    d = _j1()
    fmap = {x: u ** 2, y: u * v}
    gs = [u ** 2, u * v]

    def pull(fo):
        res = XForm()
        for I, c in fo.t.items():
            term = XForm.of(sp.sympify(c).subs(fmap, simultaneous=True))
            for i in I:
                term = term * (sp.diff(gs[i], u) * xdx(0) + sp.diff(gs[i], v) * xdx(1))
            res = res + term
        return res
    pw = [[pull(e) for e in row] for row in d["w"]]
    pO = [[pull(e) for e in row] for row in d["Om"]]
    return fm_is_zero(fm_sub(fm_curv(pw, (u, v)), pO)) and fm_is_zero(fm_sub(pO, fm([[2 * u ** 2 * xdx(0) * xdx(1), 0], [2 * u ** 4 * xdx(0) * xdx(1), 0]])))


# ----------------------------------------------------------------------------- §24
# J22：斜對稱矩陣的冪
def skew_powers(A, kmax=3):
    A = np.asarray(A, float)
    return [np.linalg.matrix_power(A, k) for k in range(1, kmax + 1)]


def is_sym(M):
    M = np.asarray(M, float)
    return bool(np.allclose(M, M.T))


def is_skew(M):
    M = np.asarray(M, float)
    return bool(np.allclose(M, -M.T))


# J24、J30：Pfaffian
def skew4(a, b, c, d, e, f):
    return np.array([[0, a, b, c], [-a, 0, d, e], [-b, -d, 0, f], [-c, -e, -f, 0]], float)


def skew_from_upper(vals, n):
    """上三角依列填 vals（(0,1), (0,2), …, (n−2, n−1)），補成斜對稱。"""
    M = np.zeros((n, n))
    it = iter(vals)
    for i in range(n):
        for j in range(i + 1, n):
            M[i, j] = next(it)
            M[j, i] = -M[i, j]
    return M


def pf(A):
    """Pfaffian：沿第一列遞迴展開（數字矩陣或 sympy／XForm 的 list of lists 都可以）；奇數階回傳 0。"""
    if hasattr(A, "tolist"):
        A = A.tolist()
    n = len(A)
    if n == 0:
        return 1
    if n % 2:
        return 0
    tot = 0
    for j in range(1, n):
        idx = [k for k in range(n) if k not in (0, j)]
        sub = [[A[r][c] for c in idx] for r in idx]
        term = A[0][j] * pf(sub)
        tot = tot + (term if j % 2 == 1 else -1 * term)
    return tot


def crossings(pairs):
    """圓上依序排的點，配對 pairs 的弦交叉數。"""
    c = 0
    for (a, b), (p, q) in _it.combinations([tuple(sorted(s)) for s in pairs], 2):
        if (a < p < b) != (a < q < b):
            c += 1
    return c


def perfect_matchings(n):
    """{0, …, n−1} 的全部完美配對（字典序）：[(pairs, sign)]，sign = (−1)^{交叉數} = 配對排列的號。"""
    def rec(pts):
        if not pts:
            yield []
            return
        a = pts[0]
        for k in range(1, len(pts)):
            rest = pts[1:k] + pts[k + 1:]
            for m in rec(rest):
                yield [(a, pts[k])] + m
    return [(m, (-1) ** crossings(m)) for m in rec(list(range(n)))]


def pf_terms(X):
    X = np.asarray(X, float)
    return [(m, s, float(np.prod([X[a, b] for a, b in m]))) for m, s in perfect_matchings(len(X))]


def pont_std(X):
    """通行慣例 det(I + X/2π) 依次數展開：[1, f₂(X/2π), f₄(X/2π), …]（斜對稱 X 的奇次為 0）。"""
    f = char_coeffs(np.asarray(X, float) / TAU)
    return [1.0] + [f[k] for k in range(1, len(f), 2)]


def pont_tu(X):
    """書 (24.1)：f_{2k}(iX/2π) = (−1)^k f_{2k}(X/2π)。"""
    p = pont_std(X)
    return [p[0]] + [(-1) ** k * p[k] for k in range(1, len(p))]


# J25、J32、J40：Gauss 方程模型 Ω^i_j = ηⁱ∧ηʲ（η = hθ，常係數，ℝ⁴ 一點）
def gauss_eq(h):
    """h 是 4×4（形狀算子）：回傳 dict(f2, trO2, pf)＝f₂(Ω)、tr Ω²、Pf(Ω) 的 vol 係數，以及 Om（XForm 矩陣）。"""
    h = sp.Matrix(h)
    n = h.shape[0]
    assert n == 4, "gauss_eq 只做 4 維"
    eta = [sum((h[i, k] * xdx(k) for k in range(n)), XForm()) for i in range(n)]
    O = [[eta[i] * eta[j] for j in range(n)] for i in range(n)]
    vol = tuple(range(n))
    f2 = sum((O[i][i] * O[j][j] - O[i][j] * O[j][i] for i in range(n) for j in range(i + 1, n)), XForm())
    return dict(f2=float(f2.coef(vol)), trO2=float(fm_tr(fm_mul(O, O)).coef(vol)), pf=float(XForm.of(pf(O)).coef(vol)), Om=O)


# J26：Whitney
def whitney_blocks(x_, y_):
    d1, d2 = 1 + x_ * x_, 1 + y_ * y_
    return d1, d2, float(np.linalg.det(np.eye(4) + np.array([[0, x_, 0, 0], [-x_, 0, 0, 0], [0, 0, 0, y_], [0, 0, -y_, 0]])))


def whitney_blocks_tu(x_, y_):
    return 1 - x_ * x_, 1 - y_ * y_, (1 - x_ * x_) * (1 - y_ * y_)


# J27：TS² ⊕ ν = ℝ³
def sphere_frame_conn(phi_):
    """Ẽ = EᵀdE（E = [e₁ e₂ n]）的 (dφ 係數, dθ 係數)：θ¹ = dφ、θ² = sin φ dθ。"""
    s, c = np.sin(phi_), np.cos(phi_)
    Pp = np.array([[0, 0, 1.0], [0, 0, 0], [-1.0, 0, 0]])
    Pt = np.array([[0, -c, 0], [c, 0, s], [0, -s, 0]])
    return Pp, Pt


@_lru(None)
def j27_flat():
    X = (PHI_S, THETA_S)
    sf, cf, st, ct = sp.sin(PHI_S), sp.cos(PHI_S), sp.sin(THETA_S), sp.cos(THETA_S)
    E = sp.Matrix([[cf * ct, -st, sf * ct], [cf * st, ct, sf * st], [-sf, 0, cf]])
    dE = [[sp.diff(E[i, j], PHI_S) * xdx(0) + sp.diff(E[i, j], THETA_S) * xdx(1) for j in range(3)] for i in range(3)]
    w = fm_mul(fm_fun(E.T), dE)
    w = [[XForm({k: sp.simplify(c) for k, c in e.t.items()}) for e in row] for row in w]
    return fm_is_zero(fm_curv(w, X)), w


# ----------------------------------------------------------------------------- §25
# J28、J29
def orient_det(A):
    return float(np.linalg.det(np.asarray(A, float)))


def rot2(th):
    return np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])


S2STD = np.array([[0.0, 1.0], [-1.0, 0.0]])


# J31
def random_SO(n=4, seed=31):
    Q, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(n, n)))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


def random_O_minus(n=4, seed=31):
    Q = random_SO(n, seed)
    Q[:, 0] = -Q[:, 0]
    return Q


# J33：曲率熱圖
def sphere_point(u_, v_, R=1.0):
    return np.array([R * np.sin(u_) * np.cos(v_), R * np.sin(u_) * np.sin(v_), R * np.cos(u_)])


def spheroid_point(u_, v_, a=1.0, c=2.0):
    return np.array([a * np.sin(u_) * np.cos(v_), a * np.sin(u_) * np.sin(v_), c * np.cos(u_)])


def spheroid_K(u_, a=1.0, c=2.0):
    """(a sin u cos v, a sin u sin v, c cos u)：K = c²/(c² sin²u + a² cos²u)²。"""
    return c * c / (c * c * np.sin(u_) ** 2 + a * a * np.cos(u_) ** 2) ** 2


def spheroid_dA(u_, a=1.0, c=2.0):
    return a * np.sin(u_) * np.sqrt(a * a * np.cos(u_) ** 2 + c * c * np.sin(u_) ** 2)


def spheroid_area(a=1.0, c=2.0):
    return TAU * gauss(lambda U: spheroid_dA(U, a, c), 0, np.pi, 200)


def torus_point(u_, v_, R=2.0, r=1.0):
    """u 是管子上的角（u = 0 外赤道）、v 繞 z 軸。"""
    return np.array([(R + r * np.cos(u_)) * np.cos(v_), (R + r * np.cos(u_)) * np.sin(v_), r * np.sin(u_)])


def torus_dA(u_, R=2.0, r=1.0):
    return r * (R + r * np.cos(u_))


def _gb_density(kind, **kw):
    if kind == "sphere":
        return lambda U: np.sin(U) + 0 * U, (0, np.pi)
    if kind == "spheroid":
        a, c = kw.get("a", 1.0), kw.get("c", 2.0)
        return lambda U: spheroid_K(U, a, c) * spheroid_dA(U, a, c), (0, np.pi)
    if kind == "torus":
        R, r = kw.get("R", 2.0), kw.get("r", 1.0)
        return lambda U: K_torus(U, R, r) * torus_dA(U, R, r), (-np.pi, np.pi)
    raise ValueError(kind)


def gb_total(kind, **kw):
    """(1/2π)∫K dA（K dA 不依 v，所以 = ∫ K dA du 的 u 積分）：sphere → 2、spheroid → 2、torus → 0。"""
    f, ur = _gb_density(kind, **kw)
    return gauss(f, ur[0], ur[1], 200)


def gb_running(kind, n=60, **kw):
    """計數器用：u 從起點掃到終點（球、長橢球：北極→南極；環面：內赤道 −π → 外赤道 0 → 內赤道 π）的累積 (1/2π)∫K dA，長 n+1。"""
    f, ur = _gb_density(kind, **kw)
    us = np.linspace(ur[0], ur[1], n + 1)
    vals = [0.0]
    for a_, b_ in zip(us[:-1], us[1:]):
        vals.append(vals[-1] + gauss(f, a_, b_, 24))
    return np.array(vals)


# J37：虧格 g
def genus_chi(g):
    return 2 - 2 * g


def genus_tori(g, R=1.0, r=0.42, overlap=0.6):
    """虧格 g 示意＝g 個環面（大半徑 R、管半徑 r）沿 x 軸排開並融合：回傳中心 x 座標（間距 2R + overlap·r，總寬置中）。"""
    d = 2 * R + overlap * r
    return [(k - (g - 1) / 2) * d for k in range(g)]


def genus_K(px, py, pz, g, R=1.0, r=0.42):
    """虧格 g 示意曲面上一點的「示意 K」：所屬環面的 K（外正內負），在兩環接縫處加一團負曲率（鞍形頸）。"""
    cs = genus_tori(g, R, r)
    k = int(np.argmin([abs(px - c) for c in cs]))
    q = np.array([px - cs[k], py, pz])
    rho = np.hypot(q[0], q[1])
    uu = np.arctan2(q[2], rho - R)
    K = float(K_torus(uu, R, r))
    for a_, b_ in zip(cs[:-1], cs[1:]):
        K -= 2.2 * np.exp(-((px - (a_ + b_) / 2) / (0.55 * r)) ** 2)
    return K


# J34：Hermite
def herm(zv, wv):
    return complex(np.sum(np.asarray(zv, complex) * np.conj(np.asarray(wv, complex))))


# J35、J36：ℂP¹ 重言線叢
def cp1_h(zc):
    return 1 + abs(zc) ** 2


def cp1_omega(zc):
    return np.conj(zc) / (1 + abs(zc) ** 2)


def cp1_curv(zc):
    return 2j / (1 + abs(zc) ** 2) ** 2


def cp1_c1(zc):
    """c₁ 形式 (i/2π)Ω 的 dx∧dy 係數 = −1/(π(1+|z|²)²)。"""
    return float(np.real(1j / TAU * cp1_curv(zc)))


def cp1_c1_total():
    """∫_ℂ c₁ 形式 = 2π ∫₀^∞ cp1_c1(ρ) ρ dρ = −1。"""
    return TAU * radial_euler(cp1_c1)


def chern_cpn(n):
    """c(Tℂℙⁿ) = (1+h)^{n+1}：[1, c₁, …, c_n]。"""
    return [_math.comb(n + 1, k) for k in range(n + 1)]


def p1_from_chern(c1sq, c2):
    return c1sq - 2 * c2


def realified_cp2():
    """c(T ⊗ ℂ) = (1+h)³(1−h)³ 的係數 [1, 0, −3]（截到 h²）。"""
    return [int(c) for c in np.polynomial.polynomial.polymul(np.polynomial.polynomial.polypow([1, 1], 3),
                                                              np.polynomial.polynomial.polypow([1, -1], 3))[:3]]


CHAR_NUMBERS = {  # J38（通行慣例；書外數值）
    "CP2": dict(c1sq=9, c2=3, p1=3, sigma=1, chi=3),
    "CP1xCP1": dict(c1sq=8, c2=4, p1=0, sigma=0, chi=4),
    "K3": dict(c1sq=0, c2=24, p1=-48, sigma=-16, chi=24),
    "CP3": dict(c1cube=64, c1c2=24, c3=4, chi=4),
    "HP2": dict(p1sq=4, p2=7, sigma=1, chi=3),
    "CP4": dict(p1sq=25, p2=10, sigma=1, chi=5),
}


def todd_genus(c1sq, c2):
    return (c1sq + c2) / 12


# J39、J41：交截形式與簽名
def signature(Q):
    ev_ = np.linalg.eigvalsh(np.asarray(Q, float))
    return int(np.sum(ev_ > 1e-9) - np.sum(ev_ < -1e-9))


def hyperbolic_H():
    return np.array([[0.0, 1.0], [1.0, 0.0]])


def e8_cartan():
    """E₈ 的 Cartan 矩陣（正定、det 1）。鏈 1-2-3-4-5-6-7，第 8 點接在 5 上（0 起算：7 接 4）。"""
    C = 2 * np.eye(8)
    for i in range(6):
        C[i, i + 1] = C[i + 1, i] = -1
    C[4, 7] = C[7, 4] = -1
    return C


def k3_form():
    Q = np.zeros((22, 22))
    Q[:8, :8] = -e8_cartan()
    Q[8:16, 8:16] = -e8_cartan()
    for k in range(3):
        Q[16 + 2 * k:18 + 2 * k, 16 + 2 * k:18 + 2 * k] = hyperbolic_H()
    return Q


def series_sqrt_tanh(n=4):
    """√t/tanh√t = 1 + t/3 − t²/45 + 2t³/945 − …：前 n 個係數。"""
    s = sp.Symbol("s")
    ser = sp.series(sp.sqrt(s) / sp.tanh(sp.sqrt(s)), s, 0, n).removeO()
    return [float(ser.coeff(s, k)) for k in range(n)]


def L1(p1):
    return p1 / 3


def L2(p1, p2):
    return (7 * p2 - p1 * p1) / 45


# J42：Riemann–Roch
def todd_series(n=4):
    s = sp.Symbol("s")
    ser = sp.series(s / (1 - sp.exp(-s)), s, 0, n).removeO()
    return [float(ser.coeff(s, k)) for k in range(n)]


def rr_curve(d, g):
    return d - g + 1


def chi_cp2(d):
    return (d + 1) * (d + 2) // 2


# ----------------------------------------------------------------------------- 第 5 章自我測試
def check_ch5():
    cnt = [0]

    def ok(cond, tag):
        assert cond, tag
        cnt[0] += 1

    pi = np.pi
    # J1
    d1 = _j1()
    ok(near(fm_coef(d1["Om"], (0, 1), {x: 1, y: 2}), [[1, 0], [1, 0]]) and near(j1_curv(1, 2), [[1, 0], [1, 0]]), "J1 Ω(1,2)")
    ok(near(fm_coef(d1["Ombar"], (0, 1), {x: 1, y: 2}), [[-1, -2], [1, 2]]) and near(j1_curv(1, 2, True), [[-1, -2], [1, 2]]), "J1 Ω̄(1,2)")
    ok(fm_is_zero(fm_sub(d1["Ombar"], fm_conj(d1["a"], d1["Om"]))), "J1 Ω̄ = a⁻¹Ωa")
    ok(near(conj(J1_A(2), j1_curv(1, 2)), j1_curv(1, 2, True)), "J1 數值共軛")
    for M in (j1_curv(1, 2), j1_curv(1, 2, True), j1_curv(0.3, -0.7, True)):
        ok(near(np.trace(M), 1) and near(np.linalg.det(M), 0), "J1 跡 1、det 0")
    ok(fm_is_zero(fm_sub(d1["wbar"], fm([[x * xdx(1) - y * xdx(0), x * y * xdx(1) - y ** 2 * xdx(0) + xdx(1)], [xdx(0), y * xdx(0)]]))), "J1 ω̄")
    ag = fm_mul(fm_fun(d1["a"].inv()), fm_d(fm_fun(d1["a"]), d1["X"]))
    ok(near(fm_coef(ag, (1,), {x: 0, y: 0}), j1_gauge()) and near(fm_coef(ag, (0,), {x: 0, y: 0}), np.zeros((2, 2))), "J1 規範項")
    # J2
    Dx, Dy = j2_dinv(1, 0)
    ok(near(Dx, [[-0.5, 0], [0, 0]]) and near(Dy, [[0.25, -0.5], [-0.25, 0.5]]), "J2 d(a⁻¹)")
    Nx, Ny = j2_naive(1, 0)
    ok(near(Nx, [[-0.5, 0], [-0.25, 0]]) and near(Ny, [[0.75, -1], [0, 0]]) and not near(Nx, Dx) and not near(Ny, Dy), "J2 微積分式錯")
    h_ = 1e-6
    a_p = np.linalg.inv(_j2_a(1 + h_, 0)[0])
    a_m = np.linalg.inv(_j2_a(1 - h_, 0)[0])
    ok(near((a_p - a_m) / (2 * h_), Dx, 1e-6), "J2 差分")
    # J3
    b3 = j3_bianchi((0.4, -1.3, 2.0))
    ok(near(b3["dOm"], [[1, 1], [0, -1]]) and near(b3["Ow"] - b3["wO"], b3["dOm"]), "J3 dΩ = Ωω − ωΩ")
    b30 = j3_bianchi((0, 0, 0))
    ok(near(b30["Ow"] - b30["wO"], [[1, 1], [0, -1]]), "J3 原點")
    c3 = j3_curv((1, 2, 0))
    ok(near([c3[0][0][(0, 1)], c3[0][0][(0, 2)], c3[0][1][(1, 2)], c3[1][0][(0, 1)], c3[1][1][(0, 2)]], [1, -2, 1, 1, 2]), "J3 Ω 元素")
    d3 = _j3()
    ok(fm_tr(fm_mul(d3["w"], d3["w"])).is_zero() and (fm_tr(d3["Om"]) - xdx(0) * xdx(1)).is_zero()
       and (fm_tr(d3["Om"]) - xd(fm_tr(d3["w"]), d3["X"])).is_zero(), "J3 tr(ω∧ω)=0、trΩ = d(x dy)")
    # J4
    b4 = j4_bianchi1((0.7, 0.2, -1.1))
    ok(near(b4["dtau"], [1, 1, 1]) and near(b4["Om_th"] - b4["w_tau"], b4["dtau"]), "J4 dτ = Ω∧θ − ω∧τ")
    d4 = _j4()
    ok((d4["tau"][0][0] - z * xdx(0) * xdx(1)).is_zero() and (d4["tau"][1][0] - x * xdx(1) * xdx(2)).is_zero()
       and (d4["tau"][2][0] - y * xdx(2) * xdx(0)).is_zero(), "J4 τ")
    # J5
    c5 = bianchi_cycle(1, (1, 0, 0), (0, 1, 0), (1, 1, 1))
    ok(near(c5[0], [1, -1, 0]) and near(c5[1], [0, 1, 0]) and near(c5[2], [-1, 0, 0]) and near(sum(c5), [0, 0, 0]), "J5")
    # J6
    H6 = np.diag([1.0, 2, 3])
    E3 = np.eye(3)
    Z6, W6 = np.array([1.0, 1, 0]), np.array([0.0, 1, 1])
    ok(near(Rm_h(H6, E3[0], E3[1], Z6, W6), -2) and near(Rm_h(H6, Z6, W6, E3[0], E3[1]), -2), "J6 −2 = −2")
    ok(near(sec_h(H6), [[0, 2, 3], [2, 0, 6], [3, 6, 0]]), "J6 截面曲率")
    Rh = lambda a_, b_, c_, d_: Rm_h(H6, a_, b_, c_, d_)  # noqa: E731
    vx = octa_vertices(Rh, E3[0], E3[1], Z6, W6)
    ok(near(vx["T"][1], -2) and near(vx["Bot"][1], -2), "J6 八面體上下頂點")
    for k_, terms in octa_terms(Rh, E3[0], E3[1], Z6, W6):
        ok(near(sum(v_ for _, v_ in terms), 0), f"J6 Bianchi {k_}")
    T6 = rand_rm(5)
    tot = sum(sum(v_ for _, v_ in tm) for _, tm in octa_terms(T6))
    ok(near(tot, 2 * T6(0, 1, 2, 3) - 2 * T6(2, 3, 0, 1), 1e-9), "J6 四式相加")
    totb = sum(sum(v_ for _, v_ in tm) for _, tm in octa_terms(T6, book=True))
    ok(not near(totb, 2 * T6(0, 1, 2, 3) - 2 * T6(2, 3, 0, 1), 1e-6), "J6 JR1 書印的式子合不攏")
    vt = octa_vertices(T6)
    ok(near(octa_terms(T6)[0][1][1][1], vt["A"][1]) and near(octa_terms(T6)[1][1][0][1], -vt["A"][1])
       and near(octa_terms(T6)[1][1][2][1], -vt["C"][1]) and near(octa_terms(T6)[2][1][0][1], -vt["B"][1])
       and near(octa_terms(T6)[2][1][1][1], -vt["D"][1]) and near(octa_terms(T6)[3][1][1][1], vt["T"][1])
       and near(octa_terms(T6)[1][1][1][1], -vt["Bot"][1]) and near(octa_terms(T6)[2][1][2][1], -vt["Bot"][1]), "J6 頂點對應")
    # J7
    ok(near(polar_nabla_dtheta(2), -0.5) and near(polar_prod(2), -1) and near(dtheta_norm(2), 0.5), "J7")
    G7 = christoffel(sp.Matrix([[1, 0], [0, x ** 2]]), (x, y))
    ok(sp.simplify(G7[0][1][1] + x) == 0 and sp.simplify(G7[1][0][1] - 1 / x) == 0, "J7 Γ")
    # J8
    t8 = j8_terms()
    ok(near(t8, [-0.5, 0.25, 0.25]) and near(sum(t8), 0), "J8 −½ + ¼ + ¼")
    ok(near(j8_sec(1, 1), [-0.25, -0.125]) and near(j8_sec(1, 0), [-0.25, -0.5]), "J8 截面曲率")
    rng = np.random.default_rng(8)
    for _ in range(6):
        i_, j_, k_ = (int(q) for q in rng.integers(0, 3, 3))
        l_ = tuple(int(q) for q in rng.integers(0, 3, 2))
        ok(near(sum(j8_cyclic(i_, j_, k_, l_)), 0, 1e-9), "J8 循環和")
    # J9–J11
    ok(near(ricci_h(H6), np.diag([5, 8, 9])) and near(sec_h(H6).sum(axis=1), [5, 8, 9]) and near(scalar_h(H6), 22), "J9、J11 Ric、S")
    ok(near(np.trace(H6) ** 2 - np.trace(H6 @ H6), 22), "J11 36 − 14")
    m10 = metric_curv(sp.Matrix([[4, 0], [0, 4 * sp.sin(PHI_S) ** 2]]), (PHI_S, THETA_S))
    ok(sp.simplify(m10["Ric"][0, 0] - 1) == 0 and sp.simplify(m10["Ric"][1, 1] - sp.sin(PHI_S) ** 2) == 0 and sp.simplify(m10["S"] - sp.Rational(1, 2)) == 0, "J10 S²(2)")
    ok(near(sphere_ricci(2, 2), 0.25) and near(sphere_scalar(2, 2), 0.5), "J10 0.25、0.5")
    ok([sphere_scalar(n_) for n_ in (2, 3, 4)] == [2, 6, 12] and near(sphere_ricci(3), 2), "J11 n(n−1)")
    # J12
    d12 = _j12()
    ok(fm_is_zero(fm_sub(d12["wbar"], fm([[0, -sp.cos(PHI_S) * xdx(1)], [sp.cos(PHI_S) * xdx(1), 0]]))), "J12 正交框架 ω")
    ok(sp.simplify(d12["Om_bar"][0][1].coef((0, 1)) - sp.sin(PHI_S)) == 0, "J12 Ω¹₂ = sin φ dφ∧dθ")
    ph = 0.9
    P_, T_ = sphere_conj(ph)
    Gp, Gt = sphere_gauge(ph)
    ok(near(P_ + Gp, sphere_omega_on(ph)[0]) and near(T_ + Gt, sphere_omega_on(ph)[1]), "J12 a⁻¹ω_e a + a⁻¹da")
    ok(near(P_[1, 1], np.cos(ph) / np.sin(ph)) and near(Gp[1, 1], -np.cos(ph) / np.sin(ph)), "J12 右下角互消")
    ok(near(fm_coef(d12["we"], (1,), {PHI_S: ph}), sphere_omega_coord(ph)[1]) and near(fm_coef(d12["we"], (0,), {PHI_S: ph}), sphere_omega_coord(ph)[0]), "J12 ω_e")
    # J13
    ok(near(lat_transport(pi / 3, TAU, n=4000), [-1, 0], 1e-6) and near(holonomy(pi / 3), pi), "J13 π/3 轉 π")
    v13 = lat_transport(pi / 4, TAU, n=4000)
    ok(near(v13, [-0.2663, 0.9639], 1e-4) and near(holonomy(pi / 4), 1.8403, 1e-4) and near(cap_area(pi / 4), 1.8403, 1e-4), "J13 π/4")
    ok(near(TAU * np.cos(pi / 4), 4.4429, 1e-4) and near(-np.cos(pi / 3), -0.5), "J13 4.4429、−0.5")
    p13, v3 = lat_vector3(pi / 4, 1.0)
    ok(near(p13 @ v3, 0) and near(np.linalg.norm(v3), 1), "J13 切向量")
    # J14、J15
    X14, A14 = np.array([[1.0, 2], [3, 4]]), np.array([[2.0, 1], [1, 1]])
    ok(near(conj(A14, X14), [[-6, -4], [16, 11]]) and near(char_coeffs(X14), [5, -2]) and near(char_coeffs(conj(A14, X14)), [5, -2]), "J14")
    ok(near(power_sums(X14), [5, 29]) and near(newton_residuals(X14), [0, 0]), "J14 Newton")
    X15 = np.array([[1.0, 2, 0], [0, 1, 3], [1, 0, 2]])
    A15 = np.array([[1.0, 1, 0], [0, 1, 1], [1, 0, 2]])
    ok(near(char_coeffs(X15), [4, 5, 8]) and near(power_sums(X15), [4, 6, 28]) and near(newton_residuals(X15), [0, 0, 0]), "J15")
    ok(near(char_coeffs(conj(A15, X15)), [4, 5, 8]) and near(power_sums(conj(A15, X15)), [4, 6, 28]), "J15 共軛不變")
    # J16
    i16 = j16_invariants()
    ok(near([i16["trO2"], i16["f2"], i16["trO_sq"]], [-2, 2, 2]) and near(i16["trO2"] - i16["trO_sq"] + 2 * i16["f2"], 0), "J16")
    i16b = j16_invariants([[1, 1], [0, 2]])
    ok(near([i16b["trO2"], i16b["f2"]], [-2, 2]) and j16_entries([[1, 1], [0, 2]])[0][1] != j16_entries()[0][1], "J16 共軛後")
    # J17
    n17, z17 = j17_info()
    ok(n17 > 0 and z17, "J17 tr Ω² ≠ 0、d = 0")
    # J18
    ok(near(j18_integral(1.0), [0.4597, 1 / 3], 1e-4) and near(j18_coeffs(1.0, 2.0), [np.sin(1), 2]), "J18")
    ok(near(gauss(lambda T: np.sin(T), 0, 1), 0.4597, 1e-4) and near(gauss(lambda T: T * T * 1.5, 0, 1), 0.5), "J18 數值積分")
    # J19
    i19 = j19_info()
    ok(all(i19.values()), "J19 transgression、CS")
    # J20
    ok(near(radial_euler(sphere_density), 2, 1e-6) and near(radial_euler(z2_pull_density), 4, 1e-6), "J20 2、4")
    ok(near(radial_euler_running(sphere_density)[-1], 2, 1e-6) and near(radial_euler_running(z2_pull_density)[-1], 4, 1e-6), "J20 累積")
    # J21
    ok(j21_check() and near(j21_pull_curv(1, 1), [[2, 0], [2, 0]]) and near(np.trace(j21_pull_curv(1, 1)), 2), "J21")
    # J22
    A22 = np.array([[0.0, 1, 2], [-1, 0, 3], [-2, -3, 0]])
    P22 = skew_powers(A22, 3)
    ok(near(P22[1], [[-5, -6, 3], [-6, -10, -2], [3, -2, -13]]) and is_sym(P22[1]) and near(P22[2], -14 * A22) and is_skew(P22[2]), "J22")
    ok(near([np.trace(P22[0]), np.trace(P22[1]), np.trace(P22[2]), np.linalg.det(A22)], [0, -28, 0, 0]), "J22 跡、det")
    O22 = [[XForm(), xdx(0) * xdx(1), xdx(0) * xdx(2)], [None, XForm(), xdx(2) * xdx(3)], [None, None, XForm()]]
    for i_ in range(3):
        for j_ in range(i_):
            O22[i_][j_] = -O22[j_][i_]
    ok(fm_tr(fm_pow(O22, 3)).is_zero() and fm_tr(O22).is_zero() and fm_is_zero(fm_sub(fm_pow(O22, 2), [list(r_) for r_ in zip(*fm_pow(O22, 2))])), "J22 2-形式版")
    # J23
    ok(not fm_tr(d1["Om"]).is_zero() and (fm_tr(d1["Om"]) - xd(x * xdx(1), (x, y))).is_zero(), "J23 trΩ = d(x dy)")
    # J24
    X24 = skew4(1, 2, 3, 4, 5, 6)
    ok(near(char_coeffs(X24), [0, 91, 0, 64]) and near(pf(X24), 8) and near(np.linalg.det(X24), 64), "J24 λ⁴ + 91λ² + 64")
    ok(near(pont_std(X24), [1, 2.3051, 0.0411], 1e-4) and near(pont_tu(X24), [1, -2.3051, 0.0411], 1e-4), "J24 通行與書的號")
    X2s = np.array([[0.0, 1.7], [-1.7, 0]])
    ok(near(pont_tu(X2s)[1], -(pf(X2s) / TAU) ** 2) and near(pont_std(X2s)[1], (pf(X2s) / TAU) ** 2), "J24 秩 2：p₁ = ±e²")
    # J25、J32
    g4 = gauss_eq(np.eye(4))
    ok(near([g4["f2"], g4["trO2"], g4["pf"]], [0, 0, 3]), "J25、J32 S⁴")
    vol4 = 8 * pi ** 2 / 3
    ok(near(vol4, 26.3189, 1e-4) and near(3 * vol4 / (4 * pi ** 2), 2), "J32 ∫Pf(Ω/2π) = 2")
    # J40
    g40 = gauss_eq(np.diag([1, 2, 3, 4]))
    ok(near([g40["f2"], g40["trO2"], g40["pf"]], [0, 0, 72]), "J40 diag(1,2,3,4)：f₂ = 0、Pf = 72")
    h40 = [[2, 1, 0, 0], [1, 1, 0, 1], [0, 0, 3, 1], [0, 1, 1, 1]]
    g40b = gauss_eq(h40)
    ok(near(np.linalg.det(np.array(h40, float)), -4) and near([g40b["f2"], g40b["pf"]], [0, -12]), "J40 det −4：Pf = −12")
    ok(near(3 / (4 * pi ** 2) * vol4, 2), "J40 Hopf 2·deg")
    # J26
    w26 = whitney_blocks(0.3, 0.5)
    ok(near(w26, [1.09, 1.25, 1.3625]) and near(whitney_blocks_tu(0.3, 0.5), [0.91, 0.75, 0.6825]), "J26")
    ok(near(1 + (0.09 + 0.25) + 0.09 * 0.25, 1.3625), "J26 展開")
    # J27
    flat27, w27 = j27_flat()
    ok(flat27 and near(fm_coef(w27, (1,), {PHI_S: 0.8, THETA_S: 0.3}), sphere_frame_conn(0.8)[1])
       and near(fm_coef(w27, (0,), {PHI_S: 0.8, THETA_S: 0.3}), sphere_frame_conn(0.8)[0]), "J27 Ω̃ = 0")
    # J28、J29
    ok(near(orient_det([[2, 1], [1, 3]]), 5) and near(orient_det([[0, 1], [1, 0]]), -1), "J28")
    R30 = rot2(pi / 6)
    Rf = np.diag([1.0, -1])
    A29 = np.diag([2.0, 1])
    ok(near(pf(R30.T @ S2STD @ R30), 1) and near(pf(np.linalg.inv(Rf) @ S2STD @ Rf), -1) and near(pf(A29.T @ S2STD @ A29), 2)
       and near(A29.T @ S2STD @ A29, [[0, 2], [-2, 0]]) and not is_skew(np.linalg.inv(A29) @ S2STD @ A29), "J29")
    # J30
    pm4 = perfect_matchings(4)
    ok([s_ for _, s_ in pm4] == [1, -1, 1] and [m_ for m_, _ in pm4] == [[(0, 1), (2, 3)], [(0, 2), (1, 3)], [(0, 3), (1, 2)]], "J30 4 點三種配對")
    ok(near([p_ for _, _, p_ in pf_terms(X24)], [6, 10, 12]) and near(sum(s_ * p_ for _, s_, p_ in pf_terms(X24)), 8), "J30 6 − 10 + 12")
    A30 = np.array([[1.0, 1, 0, 0], [0, 1, 0, 0], [0, 0, 2, 0], [0, 0, 1, 1]])
    ok(near(pf(A30.T @ X24 @ A30), 16) and near(np.linalg.det(A30), 2), "J30 Pf(AᵀXA) = 16")
    X6 = skew_from_upper(range(1, 16), 6)
    ok(near(pf(X6), 256) and near(np.linalg.det(X6), 65536) and len(perfect_matchings(6)) == 15, "J30 6 階")
    ok(near(sum(s_ * p_ for _, s_, p_ in pf_terms(X6)), 256), "J30 6 階配對和")
    J6m = np.zeros((6, 6))
    for k_ in range(3):
        J6m[2 * k_:2 * k_ + 2, 2 * k_:2 * k_ + 2] = S2STD
    ok(near(pf(J6m), 1) and near(pf(J6m[:4, :4]), 1), "J30 Pf(J) = 1")
    # J31
    Q31, Qm = random_SO(4), random_O_minus(4)
    ok(near(pf(Q31.T @ X24 @ Q31), 8, 1e-9) and near(pf(Qm.T @ X24 @ Qm), -8, 1e-9), "J31 SO 不變、O 變號")
    ok(near(0.25 * 16 * pi / TAU, 2), "J31 S²(2)")
    # J33
    ok(near(spheroid_K(0), 4) and near(spheroid_K(pi / 2), 0.25) and near(spheroid_area(), 21.4784, 1e-4), "J33 長橢球")
    ok(near(gb_total("spheroid"), 2, 1e-6) and near(gb_total("sphere"), 2, 1e-6) and near(gb_total("torus"), 0, 1e-6), "J33 χ")
    ok(near(gb_running("spheroid")[-1], 2, 1e-6) and near(gb_running("torus")[-1], 0, 1e-6) and gb_running("torus").max() > 0.5, "J33 累積")
    ok(near(K_torus(0.0), 1 / 3) and near(K_torus(pi), -1), "J33 環面 ⅓、−1")
    ok(near((4 * pi) ** 2 / (2 * pi) ** 2, 4), "J33 S²×S²")
    # J34
    z34, w34 = np.array([1 + 1j, 2]), np.array([1j, 1 - 1j])
    ok(near([herm(z34, w34).real, herm(z34, w34).imag, herm(w34, z34).imag], [3, 1, -1]), "J34 3 ± i")
    ok(near([herm(z34, z34).real, herm(w34, w34).real, abs(herm(z34, w34)) ** 2], [6, 3, 10]), "J34 10 ≤ 18")
    ok(near([herm(z34, 1j * w34).real, herm(z34, 1j * w34).imag, herm((2 + 1j) * z34, w34).real, herm((2 + 1j) * z34, w34).imag], [1, -3, 5, 5]), "J34 線性")
    # J35、J36
    ok(near([cp1_curv(1).real, cp1_curv(1).imag], [0, 0.5]) and near(cp1_h(1), 2) and near(cp1_c1(0), -1 / pi), "J35")
    zz, hh = 0.6 + 0.3j, 1e-6
    dh = (cp1_h(zz + hh) - cp1_h(zz - hh)) / (2 * hh)
    ok(near(2 * (cp1_omega(zz)).real, dh / cp1_h(zz), 1e-6), "J35 ω + ω̄ = dh/h（dx 部）")
    ok(near(cp1_c1_total(), -1, 1e-6), "J36 ∫c₁(O(−1)) = −1")
    ok(chern_cpn(2) == [1, 3, 3] and chern_cpn(1) == [1, 2] and p1_from_chern(9, 3) == 3 and realified_cp2() == [1, 0, -3], "J36")
    # J37
    ok([genus_chi(g_) for g_ in range(4)] == [2, 0, -2, -4] and near(-1 * 4 * pi / TAU, -2), "J37")
    ok(len(genus_tori(3)) == 3 and near(sum(genus_tori(3)), 0) and genus_K(genus_tori(2)[0] - 1.42, 0, 0, 2) > 0, "J37 示意")
    # J38
    CN = CHAR_NUMBERS
    ok(CN["CP2"]["p1"] == p1_from_chern(9, 3) and CN["CP1xCP1"]["p1"] == p1_from_chern(8, 4) and CN["K3"]["p1"] == p1_from_chern(0, 24), "J38 p₁")
    ok(todd_genus(9, 3) == 1 and todd_genus(0, 24) == 2, "J38 Todd")
    hp2 = sp.series((1 + sp.Symbol("q")) ** 6 / (1 + 4 * sp.Symbol("q")), sp.Symbol("q"), 0, 3).removeO()
    ok([hp2.coeff(sp.Symbol("q"), k_) for k_ in range(3)] == [1, 2, 7], "J38 ℍP²")
    ok(_math.comb(5, 1) ** 2 == CN["CP4"]["p1sq"] and _math.comb(5, 2) == CN["CP4"]["p2"], "J38 ℂP⁴")
    c3_ = chern_cpn(3)
    ok(c3_[1] ** 3 == 64 and c3_[1] * c3_[2] == 24 and c3_[3] == 4, "J38 ℂP³")
    # J39
    ok(signature([[1]]) == 1 and signature([[-1]]) == -1 and signature(np.diag([1, -1])) == 0 and signature(hyperbolic_H()) == 0, "J39")
    ok(3 * signature([[-1]]) == -3 and 3 + (-3) == 3 * signature(np.diag([1, -1])) and CN["CP1xCP1"]["p1"] == 0, "J39 p₁ = 3σ")
    ok(_math.comb(3, 1) == CN["CP2"]["p1"], "J38 ℂP² 由 (1+h²)³：p₁ = 3")
    # J41
    E8 = e8_cartan()
    ok(near(np.linalg.det(E8), 1, 1e-9) and np.all(np.linalg.eigvalsh(E8) > 0), "J41 E₈")
    ok(signature(k3_form()) == -16 and np.sum(np.linalg.eigvalsh(k3_form()) > 0) == 3 and near(L1(-48), -16), "J41 K3")
    ok(near(series_sqrt_tanh(3), [1, 1 / 3, -1 / 45]) and near(L1(3), 1) and near(L2(2, 7), 1) and near(L2(5, 10), 1), "J41 L")
    ok(near(L1(-3), -1), "J41 書的號 σ = −1")
    # J42
    ok(near(todd_series(3), [1, 0.5, 1 / 12]) and rr_curve(5, 2) == 4 and rr_curve(3, 0) == 4 and rr_curve(4, 3) == 2, "J42 曲線")
    ok([chi_cp2(d_) for d_ in (0, 1, 2, 3, -3)] == [1, 3, 6, 10, 1], "J42 ℂP²")
    ok(all(d_ + (2 - 2 * g_) / 2 == rr_curve(d_, g_) for d_ in range(-2, 7) for g_ in range(4)), "J42 HRR 曲線")
    hs = sp.Symbol("h")
    td2 = sp.expand(sp.series((hs / (1 - sp.exp(-hs))) ** 3, hs, 0, 3).removeO())
    ok(td2 == 1 + sp.Rational(3, 2) * hs + hs ** 2, "J42 td(ℂP²)")
    ok(all(sp.expand(sp.series(sp.exp(d_ * hs) * td2, hs, 0, 3).removeO()).coeff(hs, 2) == sp.Rational(chi_cp2(d_)) for d_ in (0, 1, 2, -3)), "J42 HRR ℂP²")
    print(f"dg_core 第 5 章：{cnt[0]} 項全部驗證通過")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    check_ch3()
    check_ch4()
    check_ch5()
