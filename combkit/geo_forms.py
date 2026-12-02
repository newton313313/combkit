r"""
geo_forms.py —— 測地線之花（geoart）的 12 張平面作品用到的數學：曲面上從一點射出的測地線、波前、共軛點、
平行移動、雙曲平面與球面的鏡射鋪磚、Zoll 曲面、懸鏈面到螺旋面的等距形變。純 numpy；dg_core 的
exp_sphere、hp_dist、hp_circle、geodesic、GAM_HP、parallel_R3、K_ellipsoid、K_torus、X_alpha 拿來當第二種算法。

旋轉面（度量 E(u) du² + G(u) dv²，u 是子午線參數、v 是經度）
    Rev(E, dE, G, dG, X, N, name)        .fan(u0, v0, psis, L, n) → ts, U, V, dU, dV（形狀 (k, n+1)）
                                         ψ 從 ∂v（往東）量起、往 ∂u 轉：速度 = cos ψ ê_v + sin ψ ê_u
    .clairaut(U, dV) = G(u) v'           沿每條測地線守恆（Clairaut）
    .embed(U, V) → (…, 3)、.normal(U, V)
    torus(R, r)、sphere()、pseudosphere()、catenoid()、zoll(a)    具體曲面（與 dg_core 的參數化相同）
    zoll_h(x, a) = a x (1 − x²)          Zoll 度量 (1 + h(cos r))² dr² + sin² r dθ²：h 奇函數 ⇒ 每條測地線都閉合、長 2π
三軸橢球（在 ℝ³ 裡積分）
    Ellipsoid(a, b, c)                   .fan(p, psis, L, n) → ts, X (k, n+1, 3), V；.normal(X)；.K(X)；.point(u, v)
共軛點
    conj_neighbors(P, Vel, Nrm, ts, tmin)   閉合扇形的第一共軛時間：相鄰兩條的差在 N × V 上的分量變號
    jacobi_t1(Kt, ts)                       J'' + K J = 0、J(0) = 0、J'(0) = 1 的第一個零點（第二種算法）
    cusp_count(t1)                          共軛軌跡的尖點數 = t₁(ψ) 的局部極值數（週期）
雙曲平面
    hp_ray(p, psi, t)                    上半平面從 p 沿歐氏方向角 ψ 射出、走雙曲長 t 的點（精確式）
    pseudo_ray(u0, v0, psi, t)           偽球面的測地線 = 半平面的半圓（x = v、y = eᵘ）
    hyp_triangle(p, q, r)                Poincaré 圓盤裡角為 π/p（在 0）、π/q（在實軸）、π/r 的三角形與第三邊的圓
    disk_fold(z, T, maxit)               把點鏡射回基本三角形：回傳 (摺好的點, 鏡射次數, 第三邊的鏡射次數, 收斂否)
球面
    sphere_fan(p, psis, ts)              單位球從 p 射出的大圓（dg_core.exp_sphere）
    holonomy(phi0) = 2π(1 − cos φ₀)      沿緯線一圈的平行移動轉角（模 2π）；transport_angle(phi0) 用 ℝ³ 數值移動量
    ico_vertices()、h3_walls()、sphere_fold(X, W)、h3_order()、ico_coloring()    (2,3,5) 三角形群
numbers()、check()                       畫面上的數字；check() 讀 data/geo_forms_sage.json（SageMath 對照）
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

from combkit import dg_core as DG

TAU = 2 * np.pi
DATA = Path(__file__).resolve().parent / "data" / "geo_forms_sage.json"


def rk4_batch(f, y0, t1, n):
    """y 是 (m, k) 陣列（m 個分量、k 條同時積）；傳回 ts (n+1,)、Y (n+1, m, k)。"""
    y = np.array(y0, float)
    h = t1 / n
    Y = np.empty((n + 1,) + y.shape)
    Y[0] = y
    for i in range(n):
        k1 = f(y)
        k2 = f(y + 0.5 * h * k1)
        k3 = f(y + 0.5 * h * k2)
        k4 = f(y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        Y[i + 1] = y
    return np.linspace(0, t1, n + 1), Y


# ============================================================================= 旋轉面
class Rev:
    def __init__(self, E, dE, G, dG, X, N, name=""):
        self.E, self.dE, self.G, self.dG, self.X, self.N, self.name = E, dE, G, dG, X, N, name

    def acc(self, s):
        u, v, du, dv = s
        E, G = self.E(u), self.G(u)
        ddu = (-self.dE(u) * du * du + self.dG(u) * dv * dv) / (2 * E)
        ddv = -self.dG(u) / G * du * dv
        return np.array([du, dv, ddu, ddv])

    def init(self, u0, v0, psis):
        psis = np.asarray(psis, float)
        u = np.full(psis.shape, float(u0))
        return np.array([u, np.full(psis.shape, float(v0)),
                         np.sin(psis) / np.sqrt(self.E(u)), np.cos(psis) / np.sqrt(self.G(u))])

    def fan(self, u0, v0, psis, L, n):
        ts, Y = rk4_batch(self.acc, self.init(u0, v0, psis), L, n)
        U, V, dU, dV = (Y[:, i, :].T for i in range(4))
        return ts, U, V, dU, dV

    def speed2(self, U, dU, dV):
        return self.E(U) * dU * dU + self.G(U) * dV * dV

    def clairaut(self, U, dV):
        return self.G(U) * dV

    def embed(self, U, V):
        return self.X(np.asarray(U, float), np.asarray(V, float))

    def normal(self, U, V):
        return self.N(np.asarray(U, float), np.asarray(V, float))

    def velocity3(self, U, V, dU, dV, h=1e-6):
        """ℝ³ 速度 X_u u' + X_v v'（差分）。"""
        Xu = (self.embed(U + h, V) - self.embed(U - h, V)) / (2 * h)
        Xv = (self.embed(U, V + h) - self.embed(U, V - h)) / (2 * h)
        return Xu * np.asarray(dU)[..., None] + Xv * np.asarray(dV)[..., None]


def _st(*a):
    return np.stack(np.broadcast_arrays(*a), -1)


def torus(R=2.0, r=1.0):
    rho = lambda u: R + r * np.cos(u)                                   # noqa: E731
    return Rev(lambda u: r * r + 0 * u, lambda u: 0 * u, lambda u: rho(u) ** 2,
               lambda u: -2 * r * np.sin(u) * rho(u),
               lambda u, v: _st(rho(u) * np.cos(v), rho(u) * np.sin(v), r * np.sin(u)),
               lambda u, v: _st(np.cos(u) * np.cos(v), np.cos(u) * np.sin(v), np.sin(u)), "torus")


def sphere():
    return Rev(lambda u: 1 + 0 * u, lambda u: 0 * u, lambda u: np.sin(u) ** 2, lambda u: 2 * np.sin(u) * np.cos(u),
               lambda u, v: _st(np.sin(u) * np.cos(v), np.sin(u) * np.sin(v), np.cos(u)),
               lambda u, v: _st(np.sin(u) * np.cos(v), np.sin(u) * np.sin(v), np.cos(u)), "sphere")


def pseudo_g(u):
    u = np.asarray(u, float)
    return np.arccosh(np.exp(u)) - np.sqrt(1 - np.exp(-2 * u))


def pseudosphere():
    """dg_core.pseudosphere()：(e^{-u} cos v, e^{-u} sin v, acosh(eᵘ) − √(1 − e^{−2u}))，u ≥ 0；度量 du² + e^{−2u} dv²。"""
    def N(u, v):
        gp = np.sqrt(np.maximum(1 - np.exp(-2 * u), 0))
        return _st(gp * np.cos(v), gp * np.sin(v), np.exp(-u))
    return Rev(lambda u: 1 + 0 * u, lambda u: 0 * u, lambda u: np.exp(-2 * u), lambda u: -2 * np.exp(-2 * u),
               lambda u, v: _st(np.exp(-u) * np.cos(v), np.exp(-u) * np.sin(v), pseudo_g(u)), N, "pseudosphere")


def catenoid():
    return Rev(lambda u: np.cosh(u) ** 2, lambda u: 2 * np.cosh(u) * np.sinh(u),
               lambda u: np.cosh(u) ** 2, lambda u: 2 * np.cosh(u) * np.sinh(u),
               lambda u, v: _st(np.cosh(u) * np.cos(v), np.cosh(u) * np.sin(v), u),
               lambda u, v: _st(-np.cos(v), -np.sin(v), np.sinh(u)) / np.cosh(u)[..., None], "catenoid")


def zoll_h(x, a):
    return a * x * (1 - x * x)


def zoll_dh(x, a):
    return a * (1 - 3 * x * x)


@lru_cache(maxsize=8)
def _zoll_profile(a, n=20001):
    r = np.linspace(0, np.pi, n)
    zp = np.sqrt(np.maximum((1 + zoll_h(np.cos(r), a)) ** 2 - np.cos(r) ** 2, 0.0))
    z = np.concatenate([[0.0], np.cumsum(0.5 * (zp[1:] + zp[:-1]) * np.diff(r))])
    return r, z, zp


def zoll_embed_margin(a, n=20001):
    """min over r of (1 + h(cos r))² − cos² r（≥ 0 才能嵌入 ℝ³ 成旋轉面）。"""
    r = np.linspace(0, np.pi, n)[1:-1]
    return float(np.min(((1 + zoll_h(np.cos(r), a)) ** 2 - np.cos(r) ** 2) / np.sin(r) ** 2))


def zoll(a=0.45):
    """(1 + h(cos r))² dr² + sin² r dθ²，h(x) = a x (1 − x²)；嵌入成 (sin r cos θ, sin r sin θ, z₀ − z(r))，z' = √((1+h)² − cos² r)。"""
    R_, Z_, ZP_ = _zoll_profile(a)
    zc = Z_[-1] / 2

    def X(u, v):
        return _st(np.sin(u) * np.cos(v), np.sin(u) * np.sin(v), zc - np.interp(u, R_, Z_))

    def N(u, v):
        zp = np.interp(u, R_, ZP_)
        w = 1 + zoll_h(np.cos(u), a)
        return _st(zp * np.cos(v), zp * np.sin(v), np.cos(u)) / w[..., None]

    one_h = lambda u: 1 + zoll_h(np.cos(u), a)                          # noqa: E731
    return Rev(lambda u: one_h(u) ** 2, lambda u: -2 * one_h(u) * zoll_dh(np.cos(u), a) * np.sin(u),
               lambda u: np.sin(u) ** 2, lambda u: 2 * np.sin(u) * np.cos(u), X, N, f"zoll({a})")


def zoll_period(c, a=0.45, n=240):
    """Clairaut 常數 c = sin r · cos ψ 的測地線，r 走一個來回：(Δθ, 長度)。h 是奇函數 ⇒ 與圓球相同：(2π, 2π)。
    代換 r = π/2 + (π/2 − r₀) sin s 去掉端點的奇異，再用 Gauss–Legendre。"""
    r0 = math.asin(c)
    A = np.pi / 2 - r0

    def parts(s):
        r = np.pi / 2 + A * np.sin(s)
        dr = A * np.cos(s)
        w = 1 + zoll_h(np.cos(r), a)
        root = np.sqrt(np.sin(r) ** 2 - c * c)
        return w, r, dr, root
    th = DG.gauss(lambda s: (lambda w, r, dr, q: c * w / (np.sin(r) * q) * dr)(*parts(s)), -np.pi / 2, np.pi / 2, n)
    L = DG.gauss(lambda s: (lambda w, r, dr, q: w * np.sin(r) / q * dr)(*parts(s)), -np.pi / 2, np.pi / 2, n)
    return 2 * float(th), 2 * float(L)


# ============================================================================= 三軸橢球
class Ellipsoid:
    def __init__(self, a=1.0, b=0.78, c=0.55):
        self.abc = (float(a), float(b), float(c))
        self.d = 1.0 / np.array(self.abc) ** 2

    def point(self, u, v):
        a, b, c = self.abc
        return _st(a * np.sin(u) * np.cos(v), b * np.sin(u) * np.sin(v), c * np.cos(u))

    def grad(self, X):
        return 2 * X * self.d

    def normal(self, X):
        g = self.grad(X)
        return g / np.linalg.norm(g, axis=-1, keepdims=True)

    def K(self, X):
        return DG.K_ellipsoid(X, self.abc)

    def frame(self, p):
        n = self.normal(np.asarray(p, float))
        e1 = np.array([0.0, 0.0, 1.0]) - n[2] * n
        e1 /= np.linalg.norm(e1)
        return e1, np.cross(n, e1), n

    def fan(self, p, psis, L, n):
        p = np.asarray(p, float)
        e1, e2, _ = self.frame(p)
        psis = np.asarray(psis, float)
        X = np.repeat(p[None], len(psis), 0)
        V = np.cos(psis)[:, None] * e1 + np.sin(psis)[:, None] * e2
        h = L / n
        XS, VS = np.empty((n + 1,) + X.shape), np.empty((n + 1,) + X.shape)
        XS[0], VS[0] = X, V

        def f(X, V):
            g = self.grad(X)
            lam = -np.sum(2 * self.d * V * V, -1) / np.sum(g * g, -1)
            return V, lam[:, None] * g
        for i in range(n):
            a1, b1 = f(X, V)
            a2, b2 = f(X + 0.5 * h * a1, V + 0.5 * h * b1)
            a3, b3 = f(X + 0.5 * h * a2, V + 0.5 * h * b2)
            a4, b4 = f(X + h * a3, V + h * b3)
            X = X + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
            V = V + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
            X = X / np.sqrt(np.sum(X * X * self.d, -1))[:, None]          # 拉回橢球面
            nn = self.normal(X)
            V = V - np.sum(V * nn, -1)[:, None] * nn
            V = V / np.linalg.norm(V, axis=-1, keepdims=True)
            XS[i + 1], VS[i + 1] = X, V
        return np.linspace(0, L, n + 1), np.swapaxes(XS, 0, 1), np.swapaxes(VS, 0, 1)


# ============================================================================= 共軛點
def conj_neighbors(P, Vel, Nrm, ts, tmin=0.2):
    """P、Vel、Nrm：(k, n+1, 3)，k 條在 ψ 上等距、首尾相接的扇形。第 i 條的 J ≈ P[i+1] − P[i−1]；
    s = J · (N × V) 從起點附近的號第一次變號的時間（線性內插）。傳回 t1 (k,)（沒有就 nan）與該點 (k, 3)。"""
    J = np.roll(P, -1, 0) - np.roll(P, 1, 0)
    s = np.sum(J * np.cross(Nrm, Vel), -1)
    i0 = np.searchsorted(ts, tmin)
    sg = np.sign(s[:, i0:i0 + 1])
    ch = (np.sign(s[:, i0:]) != sg)
    t1 = np.full(len(P), np.nan)
    pt = np.full((len(P), 3), np.nan)
    for i in range(len(P)):
        w = np.nonzero(ch[i])[0]
        if len(w) == 0:
            continue
        j = i0 + w[0]
        a, b = s[i, j - 1], s[i, j]
        f = a / (a - b)
        t1[i] = ts[j - 1] + f * (ts[j] - ts[j - 1])
        pt[i] = P[i, j - 1] + f * (P[i, j] - P[i, j - 1])
    return t1, pt


def jacobi_t1(Kt, ts):
    """沿測地線取樣的 K(t)（ts 等距）：J'' = −K J、J(0) = 0、J'(0) = 1，第一個零點（RK4 步長 2Δt，中點用樣本）。"""
    h = ts[2] - ts[0]
    y = np.array([0.0, 1.0])
    for i in range(0, len(ts) - 2, 2):
        f = lambda yy, K: np.array([yy[1], -K * yy[0]])                 # noqa: E731
        k1 = f(y, Kt[i])
        k2 = f(y + 0.5 * h * k1, Kt[i + 1])
        k3 = f(y + 0.5 * h * k2, Kt[i + 1])
        k4 = f(y + h * k3, Kt[i + 2])
        yn = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if i > 0 and yn[0] <= 0 < y[0]:
            return float(ts[i] + h * y[0] / (y[0] - yn[0]))
        y = yn
    return float("nan")


def cusp_count(t1, rel=1e-6):
    """t₁(ψ)（週期、等距）的局部極值個數。"""
    d = np.diff(np.r_[t1, t1[:1]])
    d = d[np.abs(d) > rel * np.nanmax(np.abs(d))]
    return int(np.sum(np.sign(d) != np.sign(np.roll(d, 1))))


# ============================================================================= 雙曲平面
def hp_ray(p, psi, t):
    """上半平面：從 p = (x₀, y₀) 沿歐氏方向角 ψ 出發的單位速率測地線在時間 t（吃陣列）的點 (…, 2)。"""
    x0, y0 = float(p[0]), float(p[1])
    t = np.asarray(t, float)
    c, s = math.cos(psi), math.sin(psi)
    if abs(c) < 1e-12:
        return _st(x0 + 0 * t, y0 * np.exp(math.copysign(1.0, s) * t))
    d = x0 + y0 * s / c                                                  # 圓心在實軸，與切向垂直
    R = y0 / abs(c)
    s0 = math.atanh((x0 - d) / R)
    return DG.hp_unit_geodesic(d, R, s0 + math.copysign(1.0, c) * t)


def pseudo_ray(u0, v0, psi, t):
    """偽球面 (u, v)：x = v、y = eᵘ 之後就是半平面的測地線；ψ 的量法同 Rev（∂v 方向是 +x、∂u 是 +y）。"""
    Q = hp_ray((v0, math.exp(u0)), psi, t)
    return np.log(Q[..., 1]), Q[..., 0]


def hyp_triangle(p=7, q=2, r=3):
    """角 π/p 在 A = 0、π/q 在實軸上的 B、π/r 在射線 arg = π/p 上的 C；第三邊 BC 是與單位圓正交的圓 (o, ρ)。"""
    al, be, ga = np.pi / p, np.pi / q, np.pi / r
    c = math.acosh((math.cos(ga) + math.cos(al) * math.cos(be)) / (math.sin(al) * math.sin(be)))   # AB
    b = math.acosh((math.cos(be) + math.cos(al) * math.cos(ga)) / (math.sin(al) * math.sin(ga)))   # AC
    B = complex(math.tanh(c / 2), 0)
    C = math.tanh(b / 2) * complex(math.cos(al), math.sin(al))
    M = np.array([[B.real, B.imag], [C.real, C.imag]])
    rhs = np.array([(abs(B) ** 2 + 1) / 2, (abs(C) ** 2 + 1) / 2])
    o = complex(*np.linalg.solve(M, rhs))
    rho = math.sqrt(abs(o) ** 2 - 1)
    return dict(p=p, q=q, r=r, al=al, AB=c, AC=b, A=0j, B=B, C=C, o=o, rho=rho,
                area=float(np.pi * (1 - 1 / p - 1 / q - 1 / r)))


def disk_fold(z, T, maxit=600):
    """把圓盤裡的點 z（複數陣列）用三面鏡（實軸、arg = π/p 的直線、圓 BC）摺回基本三角形。
    傳回 (摺好的點, 鏡射總次數, 圓 BC 的鏡射次數, 收斂否)。"""
    z = np.array(z, complex)
    cnt = np.zeros(z.shape, np.int32)
    inv = np.zeros(z.shape, np.int32)
    act = np.ones(z.shape, bool)
    e2 = complex(math.cos(2 * T["al"]), math.sin(2 * T["al"]))
    em = complex(math.cos(T["al"]), -math.sin(T["al"]))
    o, r2 = T["o"], T["rho"] ** 2
    idx = np.nonzero(act.ravel())[0]
    zf = z.ravel()
    cf, inf_ = cnt.ravel(), inv.ravel()
    for _ in range(maxit):
        if len(idx) == 0:
            break
        w = zf[idx]
        m1 = w.imag < 0
        m2 = ~m1 & ((w * em).imag > 0)
        d = w - o
        m3 = ~m1 & ~m2 & ((d * d.conjugate()).real < r2)
        w = np.where(m1, w.conjugate(), w)
        w = np.where(m2, e2 * w.conjugate(), w)
        w = np.where(m3, o + r2 / d.conjugate(), w)
        zf[idx] = w
        moved = m1 | m2 | m3
        cf[idx] += moved
        inf_[idx] += m3
        idx = idx[moved]
    done = np.ones(zf.shape, bool)
    done[idx] = False
    return zf.reshape(z.shape), cf.reshape(z.shape), inf_.reshape(z.shape), done.reshape(z.shape)


# ============================================================================= 球面
def sphere_fan(p, psis, ts, e1=None):
    """單位球從 p 射出的大圓：(k, len(ts), 3)。e1 是 p 點的切向基準（預設與 z 軸垂直的方向）。"""
    p = np.asarray(p, float) / np.linalg.norm(p)
    if e1 is None:
        e1 = np.cross([0.0, 0.0, 1.0], p)
        if np.linalg.norm(e1) < 1e-9:
            e1 = np.array([1.0, 0.0, 0.0])
    e1 = np.asarray(e1, float) - np.dot(e1, p) * p
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(p, e1)
    psis = np.asarray(psis, float)
    D = np.cos(psis)[:, None] * e1 + np.sin(psis)[:, None] * e2
    ts = np.asarray(ts, float)
    return DG.exp_sphere(p, D[:, None, :] * ts[None, :, None])


def holonomy(phi0):
    return float(TAU * (1 - math.cos(phi0)))


def transport_angle(phi0, n=2000):
    """ℝ³ 數值平行移動（dg_core.parallel_R3）沿緯線 φ₀ 一圈：從 e_φ 出發，回到原處時相對 e_φ 轉過的角（逆 e_φ→e_θ 量，模 2π）。"""
    c = lambda s: DG.sph(phi0, s)                                        # noqa: E731
    _, Vs = DG.parallel_R3(c, lambda q: np.asarray(q) / np.linalg.norm(q), DG.e_phi(phi0, 0.0), 0.0, TAU, n)
    W = Vs[-1]
    a = math.atan2(float(W @ DG.e_theta(phi0, TAU)), float(W @ DG.e_phi(phi0, TAU)))
    return a % TAU


def transport_frame_angle(phi0, theta):
    """沿緯線走到經度 θ 時，平行向量在 (e_φ, e_θ) 框架裡的角：α(θ) = −θ cos φ₀。"""
    return -np.asarray(theta, float) * math.cos(phi0)


PHI = (1 + 5 ** 0.5) / 2


def ico_vertices():
    V = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            for a in ((0, s1, s2 * PHI), (s1, s2 * PHI, 0), (s2 * PHI, 0, s1)):
                V.append(a)
    V = np.array(V, float)
    return V / np.linalg.norm(V, axis=1, keepdims=True)


def h3_walls():
    """(2,3,5) 基本三角形：5 次軸 P5（頂點）、3 次軸 P3（相鄰面的中心）、2 次軸 P2（邊的中點）；三面牆的單位法向朝內。"""
    a, b, c = np.array([0, 1, PHI]), np.array([0, -1, PHI]), np.array([PHI, 0, 1])
    P5 = a / np.linalg.norm(a)
    P3 = (a + b + c) / np.linalg.norm(a + b + c)
    P2 = (a + c) / np.linalg.norm(a + c)
    cen = (P5 + P3 + P2) / 3
    W = []
    for x, y in ((P5, P3), (P3, P2), (P2, P5)):
        n = np.cross(x, y)
        n /= np.linalg.norm(n)
        W.append(n if n @ cen > 0 else -n)
    return np.array(W), (P5, P3, P2)


def sphere_fold(X, W, maxit=60):
    """把單位向量 X (…, 3) 反覆鏡射到三面牆的正側；傳回 (摺好的點, 鏡射次數)。"""
    X = np.array(X, float)
    cnt = np.zeros(X.shape[:-1], np.int32)
    for _ in range(maxit):
        moved = False
        for n in W:
            s = X @ n
            m = s < 0
            if m.any():
                X[m] -= 2 * s[m][:, None] * n
                cnt[m] += 1
                moved = True
        if not moved:
            break
    return X, cnt


def h3_order():
    """三面牆的鏡射生成的矩陣群：(階, 鏡射個數)。"""
    W, _ = h3_walls()
    gens = [np.eye(3) - 2 * np.outer(n, n) for n in W]
    key = lambda M: tuple(np.round(M, 6).ravel())                       # noqa: E731
    seen = {key(np.eye(3)): np.eye(3)}
    front = [np.eye(3)]
    while front:
        nxt = []
        for M in front:
            for g in gens:
                Q = g @ M
                k = key(Q)
                if k not in seen:
                    seen[k] = Q
                    nxt.append(Q)
        front = nxt
    refl = sum(1 for M in seen.values() if abs(np.trace(M) - 1) < 1e-6 and np.linalg.det(M) < 0)
    return len(seen), refl


def h3_mirrors():
    """15 面鏡子的單位法向（群裡每個鏡射 I − 2nnᵀ 的 n，取 n 的正負號固定）。"""
    W, _ = h3_walls()
    gens = [np.eye(3) - 2 * np.outer(n, n) for n in W]
    key = lambda M: tuple(np.round(M, 6).ravel())                       # noqa: E731
    seen = {key(np.eye(3)): np.eye(3)}
    front = [np.eye(3)]
    while front:
        nxt = []
        for M in front:
            for g in gens:
                Q = g @ M
                if key(Q) not in seen:
                    seen[key(Q)] = Q
                    nxt.append(Q)
        front = nxt
    out = []
    for M in seen.values():
        if np.linalg.det(M) < 0 and abs(np.trace(M) - 1) < 1e-6:
            w, vec = np.linalg.eigh((np.eye(3) - M) / 2)
            n = vec[:, np.argmax(w)]
            n = n if (n[np.argmax(np.abs(n))] > 0) else -n
            out.append(n)
    return np.array(out)


def ico_coloring():
    """12 個頂點的 4 著色（相鄰頂點不同色；回溯法）。"""
    V = ico_vertices()
    D = V @ V.T
    adj = [[j for j in range(12) if j != i and D[i, j] > 0.4] for i in range(12)]
    col = [-1] * 12

    def go(i):
        if i == 12:
            return True
        for c in range(4):
            if all(col[j] != c for j in adj[i]):
                col[i] = c
                if go(i + 1):
                    return True
        col[i] = -1
        return False
    assert go(0)
    return np.array(col), adj


# ============================================================================= 畫面用的標準設定
TORUS = (2.0, 1.0)
ELL = (1.0, 0.78, 0.55)
ELL_P = (1.05, 0.55)                     # 橢球上的出發點 (u, v)（不是臍點）
ZOLL_A = 0.45
ZOLL_R0 = 1.0
PSEUDO_P = (0.9, 0.0)                    # 偽球面的出發點 (u, v)
HP_P = (0.0, 1.0)                        # 半平面的出發點 i


@lru_cache(maxsize=4)
def torus_conj(k=720, L=9.3, n=4650):
    """環面外赤道上一點的扇形：沿赤道那條（ψ = 0）的第一共軛時間（應為 π√3，因為赤道上 K = 1/3）。"""
    T = torus(*TORUS)
    psis = np.linspace(0, TAU, k, endpoint=False)
    ts, U, V, dU, dV = T.fan(0.0, 0.0, psis, L, n)
    P, Nr, Vel = T.embed(U, V), T.normal(U, V), T.velocity3(U, V, dU, dV)
    t1, pt = conj_neighbors(P, Vel, Nr, ts, 0.3)
    return ts, U, V, t1, pt


@lru_cache(maxsize=4)
def ellipsoid_conj(k=720, L=4.2, n=2100):
    E = Ellipsoid(*ELL)
    p = E.point(*ELL_P)
    psis = np.linspace(0, TAU, k, endpoint=False)
    ts, X, Vel = E.fan(p, psis, L, n)
    t1, pt = conj_neighbors(X, Vel, E.normal(X), ts, 0.3)
    return ts, X, t1, pt


# ============================================================================= 數字與核對
@lru_cache(maxsize=1)
def numbers():
    out = {}
    # 球面：扇形在 t = π 全部會合到 −p；Rev 數值積分和精確式相同
    p = np.array([0.3, -0.5, 0.81])
    p /= np.linalg.norm(p)
    F = sphere_fan(p, np.linspace(0, TAU, 24, endpoint=False), [np.pi])
    out["sphere_meet"] = float(np.max(np.linalg.norm(F[:, 0] + p, axis=1)))
    S = sphere()
    ts, U, V, dU, dV = S.fan(1.1, 0.3, np.linspace(0.1, TAU, 12, endpoint=False), 3.0, 1500)
    ex = sphere_fan(S.embed(1.1, 0.3), -np.linspace(0.1, TAU, 12, endpoint=False), ts, e1=_ev(1.1, 0.3))  # p × e_θ = −e_φ
    out["sphere_rev_vs_exact"] = float(np.max(np.linalg.norm(S.embed(U, V) - ex, axis=-1)))
    # 測地圓周長 C(r) = 2π sin r：用 Exp 的像量折線長
    r = 1.2
    ring = sphere_fan(p, np.linspace(0, TAU, 4001), [r])[:, 0]
    out["circ_1.2"] = float(np.sum(np.linalg.norm(np.diff(ring, axis=0), axis=1)))
    # 環面：Clairaut 守恆、K、外赤道的共軛點
    T = torus(*TORUS)
    ts, U, V, dU, dV = T.fan(np.pi, 0.0, np.linspace(0, TAU, 48, endpoint=False), 12.0, 4000)
    c = T.clairaut(U, dV)
    out["clairaut_dev"] = float(np.max(np.abs(c - c[:, :1])))
    out["speed_dev_torus"] = float(np.max(np.abs(T.speed2(U, dU, dV) - 1)))
    _, _, _, t1, _ = torus_conj()
    out["torus_conj_eq"] = float(t1[0])
    out["torus_K"] = [float(DG.K_torus(u, *TORUS)) for u in (0.0, np.pi / 2, np.pi)]
    # 半平面：精確式與 dg_core 的測地方程數值解、hp_dist
    pts = []
    for psi in (0.3, 1.2, 2.5, -0.7):
        _, P_, _ = DG.geodesic(DG.GAM_HP, HP_P, [math.cos(psi), math.sin(psi)], 2.0, n=2000)
        pts.append(float(np.linalg.norm(P_[-1] - hp_ray(HP_P, psi, 2.0))))
    out["hp_ray_vs_ode"] = max(pts)
    out["hp_dist_2"] = DG.hp_dist(HP_P, hp_ray(HP_P, 0.9, 2.0))
    # 偽球面：精確式（半平面）與 Rev 數值解
    Ps = pseudosphere()
    psis = np.array([0.2, 1.0, 2.0, 2.8, -0.5])
    ts, U, V, _, _ = Ps.fan(*PSEUDO_P, psis, 0.8, 1600)
    ex = np.array([pseudo_ray(*PSEUDO_P, s, ts) for s in psis])
    out["pseudo_vs_exact"] = float(max(np.max(np.abs(U - ex[:, 0])), np.max(np.abs(V - ex[:, 1]))))
    # (2,3,7) 三角形
    H = hyp_triangle(7, 2, 3)
    out["tri237"] = dict(AB=H["AB"], AC=H["AC"], B=H["B"].real, C=[H["C"].real, H["C"].imag],
                         o=[H["o"].real, H["o"].imag], rho=H["rho"], area=H["area"])
    out["tri237_angles"] = list(_disk_angles(H))
    # 平行移動
    out["holonomy"] = {f"{k}": [holonomy(k * np.pi / 12), transport_angle(k * np.pi / 12)] for k in (1, 3, 5)}
    # 橢球：共軛軌跡的尖點、第一共軛時間的兩種算法
    ts, X, t1, _ = ellipsoid_conj()
    E = Ellipsoid(*ELL)
    out["ell_cusps"] = cusp_count(t1)
    out["ell_t1_range"] = [float(np.nanmin(t1)), float(np.nanmax(t1))]
    jac = [jacobi_t1(E.K(X[i]), ts) for i in (0, 90, 180, 270)]
    out["ell_jacobi_dev"] = float(max(abs(a - t1[i]) for a, i in zip(jac, (0, 90, 180, 270))))
    out["ell_K_p"] = float(E.K(E.point(*ELL_P)))
    # Zoll：從 r₀ 出發的每條測地線走 2π 回到原點、原方向
    Z = zoll(ZOLL_A)
    psis = np.linspace(0, TAU, 36, endpoint=False) + TAU / 72
    ts, U, V, dU, dV = Z.fan(ZOLL_R0, 0.0, psis, TAU, 8000)
    dv = np.angle(np.exp(1j * V[:, -1]))
    out["zoll_close"] = float(max(np.max(np.abs(U[:, -1] - ZOLL_R0)), np.max(np.abs(dv)),
                                  np.max(np.abs(dU[:, -1] - dU[:, 0]))))
    out["zoll_period"] = [zoll_period(c, ZOLL_A) for c in (0.3, 0.6, 0.9)]
    out["zoll_margin"] = zoll_embed_margin(ZOLL_A)
    # 懸鏈面→螺旋面：同一條測地線在每個 X_α 上的 ℝ³ 長度相同
    Cn = catenoid()
    ts, U, V, _, _ = Cn.fan(0.0, 0.0, np.array([0.4, 1.3, 2.2]), 2.5, 2000)
    lens = []
    for alpha in np.linspace(0, np.pi / 2, 5):
        Q = DG.X_alpha(U, V, alpha)
        lens.append(float(np.max(np.abs(np.sum(np.linalg.norm(np.diff(Q, axis=1), axis=-1), axis=1) - 2.5))))
    out["assoc_len_dev"] = max(lens)
    # (2,3,5)
    out["h3"] = list(h3_order())
    out["h3_mirrors"] = int(len(h3_mirrors()))
    out["ico_colors"] = int(len(set(ico_coloring()[0])))
    return out


def _ev(u, v):
    """單位球 (u = φ, v = θ) 的 ê_v = e_θ（Rev 的 ψ = 0 方向）。"""
    return DG.e_theta(u, v)


def _disk_angles(H):
    """在三個頂點量的角（歐氏切向，圓盤是共形的）。"""
    A, B, C, o = H["A"], H["B"], H["C"], H["o"]

    def tan_line(P, Q):
        d = Q - P
        return d / abs(d)

    def tan_circ(P, Q):
        r = P - o
        t = 1j * r / abs(r)
        return t if ((Q - P) * t.conjugate()).real > 0 else -t
    ang = lambda a, b: math.acos(max(-1, min(1, (a * b.conjugate()).real)))   # noqa: E731
    return (ang(tan_line(A, B), tan_line(A, C)), ang(tan_line(B, A), tan_circ(B, C)), ang(tan_line(C, A), tan_circ(C, B)))


def check():
    N = numbers()
    ok = []

    def ck(name, cond):
        assert cond, name
        ok.append(name)
    ck("sphere_meet", N["sphere_meet"] < 1e-12)
    ck("sphere_rev", N["sphere_rev_vs_exact"] < 1e-6)
    ck("circ", abs(N["circ_1.2"] - TAU * math.sin(1.2)) < 1e-5)
    ck("clairaut", N["clairaut_dev"] < 1e-8 and N["speed_dev_torus"] < 1e-8)
    ck("torus_conj", abs(N["torus_conj_eq"] - np.pi * 3 ** 0.5) < 2e-3)
    ck("torus_K", np.allclose(N["torus_K"], [1 / 3, 0, -1]))
    ck("hp_ray", N["hp_ray_vs_ode"] < 1e-8 and abs(N["hp_dist_2"] - 2) < 1e-9)
    ck("pseudo", N["pseudo_vs_exact"] < 1e-8)
    t = N["tri237"]
    ck("tri237_angles", np.allclose(N["tri237_angles"], [np.pi / 7, np.pi / 2, np.pi / 3], atol=1e-9))
    ck("tri237_area", abs(t["area"] - np.pi / 42) < 1e-12)
    for k, (a, b) in N["holonomy"].items():
        ck(f"holonomy{k}", abs(a - b) < 1e-6)
    ck("ell_cusps", N["ell_cusps"] == 4)
    ck("ell_jacobi", N["ell_jacobi_dev"] < 5e-3)
    ck("zoll_close", N["zoll_close"] < 1e-4)
    ck("zoll_period", all(abs(a - TAU) < 1e-9 and abs(b - TAU) < 1e-9 for a, b in N["zoll_period"]))
    ck("zoll_embed", N["zoll_margin"] > 0)
    ck("assoc", N["assoc_len_dev"] < 1e-4)
    ck("h3", N["h3"] == [120, 15] and N["h3_mirrors"] == 15 and N["ico_colors"] == 4)
    # 圓盤摺疊：基本三角形裡的點不動，鏡像點摺回去
    H = hyp_triangle(7, 2, 3)
    g = (H["A"] + H["B"] + H["C"]) / 3
    zf, cnt, _, done = disk_fold(np.array([g, g.conjugate(), g * np.exp(2j * np.pi / 7)]), H)
    ck("disk_fold", done.all() and np.allclose(zf, g) and list(cnt) == [0, 1, 2])
    sage = "Sage 未對照"
    if DATA.exists():
        S = json.loads(DATA.read_text("utf-8"))
        ck("sage_torus_K", np.allclose(S["torus_K"], N["torus_K"], atol=1e-12))
        ck("sage_torus_geo", np.linalg.norm(np.array(S["torus_geo_end"]) - _torus_geo_end()) < 1e-5)
        ck("sage_pseudo_K", S["pseudo_K"] == -1)
        ck("sage_pseudo_geo", np.linalg.norm(np.array(S["pseudo_geo_end"]) - np.array(pseudo_ray(*PSEUDO_P, 1.0, 0.8))) < 1e-5)
        ck("sage_sphere_geo", np.linalg.norm(np.array(S["sphere_geo_end"]) - _sphere_geo_end()) < 1e-5)
        ck("sage_hp", abs(S["hp_dist"] - 2) < 1e-8 and np.linalg.norm(np.array(S["hp_q"]) - hp_ray(HP_P, 0.9, 2.0)) < 1e-6)
        ck("sage_tri237", abs(S["AB"] - t["AB"]) < 1e-9 and abs(S["BC_disk"] - _tri_bc(H)) < 1e-9 and abs(S["AC"] - t["AC"]) < 1e-9
           and abs(S["BC"] - _tri_bc(H)) < 1e-9 and abs(S["area237"] - t["area"]) < 1e-12)
        ck("sage_tri237_angles", np.allclose(sorted(S["angles237"]), sorted(N["tri237_angles"]), atol=1e-8))
        ck("sage_holonomy", all(abs(S["cap_area"][k] - N["holonomy"][k][0]) < 1e-12 for k in N["holonomy"]))
        ck("sage_ell_K", abs(S["ell_K_p"] - N["ell_K_p"]) < 1e-12)
        ck("sage_assoc", S["assoc_E"] and S["assoc_F"] and S["assoc_G"] and S["assoc_H"])
        ck("sage_zoll", all(abs(a - TAU) < 1e-6 and abs(b - TAU) < 1e-6 for a, b in S["zoll_period"]))
        ck("sage_h3", S["h3_order"] == 120 and S["h3_reflections"] == 15)
        ck("sage_circ", abs(S["circ_1.2"] - N["circ_1.2"]) < 1e-5)
        sage = "已和 Sage 對照"
    print(f"geo_forms：{len(ok)} 項 OK（{sage}）")
    return ok


def _tri_bc(H):
    return DG.hp_dist(*[_disk_to_hp(z) for z in (H["B"], H["C"])])


def _disk_to_hp(z):
    w = 1j * (1 + z) / (1 - z)
    return (w.real, w.imag)


def _torus_geo_end(psi=0.7, L=5.0):
    """Sage 對照用的一條：環面從 (u, v) = (π/2, 0)、ψ = 0.7 出發走 5（座標 (u, v)）。"""
    T = torus(*TORUS)
    _, U, V, _, _ = T.fan(np.pi / 2, 0.0, [psi], L, 5000)
    return np.array([U[0, -1], V[0, -1]])


def _sphere_geo_end(psi=0.4, L=2.0):
    S = sphere()
    _, U, V, _, _ = S.fan(1.0, 0.0, [psi], L, 4000)
    return np.array([U[0, -1], V[0, -1]])


if __name__ == "__main__":
    check()
