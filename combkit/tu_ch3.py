# 由 combkit/tools/sync_from_tu_manifolds.py 從 tu_manifolds 專案的 codes/utils/tu_ch3.py 複製；請改 tu_manifolds 那份再同步。
r"""
tu_ch3.py —— Tu《An Introduction to Manifolds》第 3 章（§8–§14）用到的數學（純 Python，不 import manim）

（相對路徑以 C:\mypython\manim\projects\tu_manifolds\codes\ 為基準。）場景裡記作 TV：from utils import tu_ch3 as TV
第 1、2 章的工具在 tu_core.py（TU）：jacobian、flat、stereo_*、rp_chart、circle_angle_charts…

§8 切空間與微分
    pushforward(F, p, v)            F_{*,p}(v) = J_F(p)·v（數值，中央差分）
    pushforward_curve(F, p, v, h)   同一件事用曲線算：d/dt F(p + tv)|_0（§8.7）
    polar_jacobian(r, th)           ∂(x,y)/∂(r,θ)；polar_basis(r, th) 回傳 ∂/∂r、∂/∂θ 的 (x,y) 分量
    change_of_basis(J, a)           ∂/∂y 基底的係數 b = J·a（a 是 ∂/∂x 基底的係數，J = [∂y^i/∂x^j]）
    velocity(c, t)                  曲線速度 c'(t)（數值）
    det_differential(A, X)          d(det)_A(X) = det(A)·tr(A^{-1}X)；expm_taylor(X, n)、det_along_curve(A, X, t)
    left_mult_differential(g, X)    (ℓ_g)_*(X) = gX（矩陣群）
    rank_at(F, p)                   數值 rank（SVD）；classify_map(F, p)：'immersion'／'submersion'／'both'／'neither'
§9 子流形與水平集
    grad_num(f, p)、is_regular_point(f, p)
    level_tangent_basis(grad)        ∇f ⊥ 的基底（ℝ³ 水平曲面的切平面）
    sphere_adapted(p)                S² 北半球的適配卡 (x, y, f = x²+y²+z²−1)
    sl_regular(A)                    det 在 A 的微分的秩（det A ≠ 0 時為 1）：SL(n) 是 n²−1 維
§11 常秩、像
    figure_eight(t)、cusp(t)、rank_curve(c, t)
    constant_rank_example(u, v)      F(u, v) = (u+v, (u+v)²)：處處秩 1 的例子
§12 切叢與向量叢
    tm_transition(trans, x, a)       (x, a) ↦ (y(x), J(x)a)：TM 的轉移函數
    circle_chart_transition(t, a)    S¹ 的兩張角度卡在 TS¹ 上：(t, a) ↦ (t + 2π 或 t, a)
    stereo_tm_transition(u, a)       S² 的立體投影卡在 TS² 上：(u, a) ↦ (u/|u|², J a)
    mobius_transition(s)             Möbius 線叢：上半段 +1、下半段 −1
§13 bump 函數與單位分解
    g_step(t)                        Tu (13.1)：g(t) = f(t)/(f(t)+f(1−t))，t ≤ 0 為 0、t ≥ 1 為 1
    h_ab(x, a, b)                    h(x) = g((x−a²)/(b²−a²))
    rho_ab(x, a, b)                  ρ(x) = 1 − g((x²−a²)/(b²−a²))：[−a, a] 上為 1、|x| ≥ b 為 0 的 bump（p. 143）
    sigma_nd(x, a, b)                (13.2)：σ(x) = ρ(‖x‖)（ℝⁿ 上的 bump；x 是座標向量）
    pou_circle(th)                   S¹ 上兩個函數的單位分解 (ρ_1, ρ_2)，ρ_1 + ρ_2 = 1
§14 向量場
    integral_curve(X, p, T, n)       RK4；回傳 (ts, pts)；X(p) 回傳向量
    flow(X, p, t, n)                 流 φ_t(p)
    rotation_flow(p, t)、scale_flow(p, t)、x2_flow(x, t) = x/(1 − tx)（有限時間爆掉）
    lie_bracket(Xc, Yc, vars)        [X, Y]^j = X(Y^j) − Y(X^j)（sympy）
    jacobi_check(X, Y, Z, vars)
    flow_commutator(X, Y, p, t)      ψ_{-t}∘φ_{-t}∘ψ_t∘φ_t(p) − p ≈ t²[X, Y](p)
    pushforward_field(F, Finv, X)    (F_*X)(q) = J_F(F^{-1}q)·X(F^{-1}q)

screen_numbers() 回傳畫面上會用到的主要數字（dict）。檔尾自我測試：python utils/tu_ch3.py（在 codes\ 裡）。
"""
import math
import sys
from pathlib import Path

import numpy as np
import sympy as sp

from combkit import tu_core as TU  # noqa: E402

jacobian = TU.jacobian


# ============================================================================= §8 切空間與微分
def pushforward(F, p, v):
    return jacobian(F, np.asarray(p, float)) @ np.asarray(v, float)


def pushforward_curve(F, p, v, h=1e-6):
    p, v = np.asarray(p, float), np.asarray(v, float)
    return (np.asarray(F(p + h * v), float) - np.asarray(F(p - h * v), float)) / (2 * h)


def polar_jacobian(r, th):
    return np.array([[math.cos(th), -r * math.sin(th)], [math.sin(th), r * math.cos(th)]])


def polar_basis(r, th):
    J = polar_jacobian(r, th)
    return J[:, 0], J[:, 1]


def change_of_basis(J, a):
    return np.asarray(J, float) @ np.asarray(a, float)


def velocity(c, t, h=1e-6):
    return (np.asarray(c(t + h), float) - np.asarray(c(t - h), float)) / (2 * h)


def expm_taylor(X, n=30):
    X = np.asarray(X, float)
    out, term = np.eye(len(X)), np.eye(len(X))
    for k in range(1, n):
        term = term @ X / k
        out = out + term
    return out


def det_differential(A, X):
    A, X = np.asarray(A, float), np.asarray(X, float)
    return float(np.linalg.det(A) * np.trace(np.linalg.solve(A, X)))


def det_along_curve(A, X, t):
    return float(np.linalg.det(np.asarray(A, float) @ expm_taylor(t * np.asarray(X, float))))


def left_mult_differential(g, X):
    return np.asarray(g, float) @ np.asarray(X, float)


def rank_at(F, p, tol=1e-6):
    return int(np.linalg.matrix_rank(jacobian(F, np.asarray(p, float)), tol=tol))


def classify_map(F, p):
    J = jacobian(F, np.asarray(p, float))
    r, (m, n) = int(np.linalg.matrix_rank(J, tol=1e-6)), J.shape
    imm, sub = r == n, r == m
    return "both" if imm and sub else "immersion" if imm else "submersion" if sub else "neither"


# ============================================================================= §9 子流形與水平集
def grad_num(f, p, h=1e-6):
    p = np.asarray(p, float)
    out = np.zeros_like(p)
    for i in range(len(p)):
        e = np.zeros_like(p)
        e[i] = h
        out[i] = (f(p + e) - f(p - e)) / (2 * h)
    return out


def is_regular_point(f, p, tol=1e-6):
    return bool(np.linalg.norm(grad_num(f, p)) > tol)


def level_tangent_basis(grad):
    """ℝ³：與 grad 垂直的一組單位正交基。"""
    n = np.asarray(grad, float)
    n = n / np.linalg.norm(n)
    e = np.eye(3)[int(np.argmin(np.abs(n)))]
    t1 = np.cross(n, e)
    t1 = t1 / np.linalg.norm(t1)
    return t1, np.cross(n, t1)


def sphere_adapted(p):
    """在 z ≠ 0 處：(x, y, z) ↦ (x, y, x²+y²+z²−1)。S² 對應第三座標 = 0。"""
    x, y, z = p
    return np.array([x, y, x * x + y * y + z * z - 1])


def sl_regular(A):
    """det: GL(n) → ℝ 在 A 的 Jacobian（n²×1）的秩：cofactor 矩陣不全 0 即 1。"""
    A = np.asarray(A, float)
    n = len(A)
    f = lambda v: np.array([np.linalg.det(v.reshape(n, n))])                       # noqa: E731
    return int(np.linalg.matrix_rank(jacobian(f, A.ravel()), tol=1e-6))


# ============================================================================= §11 常秩、像
def figure_eight(t):
    return np.array([math.sin(2 * t), math.sin(t)])


def cusp(t):
    return np.array([t * t, t ** 3])


def rank_curve(c, t, tol=1e-6):
    return int(np.linalg.norm(velocity(c, t)) > tol)


def constant_rank_example(u, v):
    return np.array([u + v, (u + v) ** 2])


# ============================================================================= §12 切叢與向量叢
def tm_transition(trans, x, a):
    x, a = np.asarray(x, float), np.asarray(a, float)
    return np.asarray(trans(x), float), jacobian(trans, x) @ a


def circle_chart_transition(t, a):
    _, _, tr = TU.circle_angle_charts()
    return tr(t), a


def stereo_tm_transition(u, a):
    return tm_transition(TU.stereo_transition, u, a)


def mobius_transition(s):
    """兩塊 U_1、U_2 的交集有兩段：一段 g = +1、另一段 g = −1；s > 0 表前者。"""
    return 1 if s > 0 else -1


# ============================================================================= §13 bump 與單位分解
def g_step(t):
    return TU.smooth_step(t, 0.0, 1.0)


def h_ab(x, a, b):
    return g_step((np.asarray(x, float) - a * a) / (b * b - a * a))


def rho_ab(x, a, b):
    return 1 - h_ab(np.asarray(x, float) ** 2, a, b)


def sigma_nd(x, a, b):
    return rho_ab(np.linalg.norm(np.asarray(x, float), axis=-1), a, b)


def pou_circle(th):
    """S¹ 上：ρ_1 支撐避開 θ = π，ρ_2 支撐避開 θ = 0：ρ_1 = h(1/2 + (cos θ)·2)…用 smooth_step 做。"""
    c = np.cos(np.asarray(th, float))
    r2 = TU.smooth_step(-c, -0.5, 0.5)
    return 1 - r2, r2


# ============================================================================= §14 向量場
def integral_curve(X, p, T, n=400):
    p = np.asarray(p, float)
    ts = np.linspace(0, T, n + 1)
    out = [p.copy()]
    h = T / n
    q = p.copy()
    for _ in range(n):
        k1 = np.asarray(X(q), float)
        k2 = np.asarray(X(q + 0.5 * h * k1), float)
        k3 = np.asarray(X(q + 0.5 * h * k2), float)
        k4 = np.asarray(X(q + h * k3), float)
        q = q + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out.append(q.copy())
    return ts, np.array(out)


def flow(X, p, t, n=400):
    return integral_curve(X, p, t, n)[1][-1]


def rotation_flow(p, t):
    c, s = math.cos(t), math.sin(t)
    return np.array([c * p[0] - s * p[1], s * p[0] + c * p[1]])


def scale_flow(p, t):
    return np.asarray(p, float) * math.exp(t)


def x2_flow(x, t):
    """dx/dt = x²：x(t) = x_0/(1 − t x_0)；x_0 > 0 時在 t = 1/x_0 爆掉。"""
    return x / (1 - t * x)


def lie_bracket(Xc, Yc, variables):
    out = []
    for j in range(len(variables)):
        v = sum(Xc[i] * sp.diff(Yc[j], variables[i]) - Yc[i] * sp.diff(Xc[j], variables[i]) for i in range(len(variables)))
        out.append(sp.simplify(v))
    return out


def jacobi_check(X, Y, Z, variables):
    A = lie_bracket(X, lie_bracket(Y, Z, variables), variables)
    B = lie_bracket(Y, lie_bracket(Z, X, variables), variables)
    C = lie_bracket(Z, lie_bracket(X, Y, variables), variables)
    return all(sp.simplify(a + b + c) == 0 for a, b, c in zip(A, B, C))


def flow_commutator(X, Y, p, t, n=200):
    q = np.asarray(p, float)
    q = flow(X, q, t, n)
    q = flow(Y, q, t, n)
    q = flow(lambda z: -np.asarray(X(z), float), q, t, n)
    q = flow(lambda z: -np.asarray(Y(z), float), q, t, n)
    return q - np.asarray(p, float)


def pushforward_field(F, Finv, X):
    def Y(q):
        p = np.asarray(Finv(q), float)
        return jacobian(F, p) @ np.asarray(X(p), float)
    return Y


# ============================================================================= 畫面數字
def screen_numbers():
    S = {}
    S["polar"] = polar_jacobian(2.0, math.pi / 6)
    S["figure_eight_vel0"] = velocity(figure_eight, 0.0)
    S["figure_eight_velpi"] = velocity(figure_eight, math.pi)
    A, X_ = np.array([[2.0, 1.0], [0.0, 1.0]]), np.array([[1.0, 0.0], [1.0, 3.0]])
    S["det_diff"] = det_differential(A, X_)
    S["bracket_xy"] = lie_bracket([-TU.Y, TU.X], [TU.X, TU.Y], (TU.X, TU.Y))
    return S


# ============================================================================= 自我測試
def check():
    # §8：鏈鎖律、用曲線算微分
    F = lambda q: np.array([q[0] ** 2 + q[1], q[0] * q[1], math.sin(q[1])])
    G = lambda q: np.array([q[0] + q[1] * q[2], q[2] ** 2])
    p, v = np.array([1.0, 2.0]), np.array([3.0, -1.0])
    assert np.allclose(pushforward(F, p, v), pushforward_curve(F, p, v), atol=1e-6)
    GF = lambda q: G(F(q))
    assert np.allclose(pushforward(GF, p, v), pushforward(G, F(p), pushforward(F, p, v)), atol=1e-5)   # (G∘F)_* = G_*∘F_*
    # 極座標
    J = polar_jacobian(2.0, math.pi / 6)
    er, eth = polar_basis(2.0, math.pi / 6)
    assert np.allclose(er, [math.sqrt(3) / 2, 0.5]) and np.allclose(eth, [-1.0, math.sqrt(3)])
    assert abs(np.linalg.det(J) - 2.0) < 1e-12
    pol = lambda q: np.array([q[0] * math.cos(q[1]), q[0] * math.sin(q[1])])
    assert np.allclose(jacobian(pol, np.array([2.0, math.pi / 6])), J, atol=1e-6)
    assert np.allclose(change_of_basis(J, (1, 0)), er)
    # 速度
    assert np.allclose(velocity(lambda t: np.array([math.cos(t), math.sin(t)]), 0.0), [0, 1], atol=1e-6)
    # det 的微分與 trace
    A, X_ = np.array([[2.0, 1.0], [0.0, 1.0]]), np.array([[1.0, 0.0], [1.0, 3.0]])
    d0 = det_differential(A, A @ X_)                                                # 曲線 A·exp(tX) 在 t = 0 的速度是 AX
    assert abs(d0 - (det_along_curve(A, X_, 1e-5) - det_along_curve(A, X_, -1e-5)) / 2e-5) < 1e-5
    assert abs(det_differential(np.eye(2), X_) - np.trace(X_)) < 1e-12
    g = np.array([[1.0, 2.0], [0.0, 1.0]])
    ell = lambda v_: (g @ v_.reshape(2, 2)).ravel()
    assert np.allclose(pushforward(ell, np.eye(2).ravel(), X_.ravel()), left_mult_differential(g, X_).ravel(), atol=1e-6)
    # 浸入／淹沒
    assert classify_map(F, p) == "immersion"
    assert classify_map(lambda q: np.array([q[0] + q[1]]), p) == "submersion"
    assert classify_map(lambda q: np.array([q[0] * 2, q[1] - q[0]]), p) == "both"
    assert classify_map(lambda q: np.array([q[0] + q[1], (q[0] + q[1]) ** 2]), p) == "neither"
    assert rank_at(lambda q: np.array([q[0] ** 2, q[1]]), (0.0, 1.0)) == 1
    # §9：S² 是正則水平集；f = x²+y²−z² 在 0 不是
    f = lambda q: q[0] ** 2 + q[1] ** 2 + q[2] ** 2
    assert is_regular_point(f, (0.6, 0.0, 0.8))
    cone = lambda q: q[0] ** 2 + q[1] ** 2 - q[2] ** 2
    assert not is_regular_point(cone, (0.0, 0.0, 0.0)) and is_regular_point(cone, (1.0, 0.0, 1.0))
    t1, t2 = level_tangent_basis(grad_num(f, (0.6, 0.0, 0.8)))
    gr = grad_num(f, (0.6, 0.0, 0.8))
    assert abs(t1 @ gr) < 1e-6 and abs(t2 @ gr) < 1e-6 and abs(t1 @ t2) < 1e-12
    Ja = jacobian(sphere_adapted, np.array([0.6, 0.0, 0.8]))
    assert abs(np.linalg.det(Ja) - 1.6) < 1e-6                                     # ∂f/∂z = 2z
    assert sl_regular(np.eye(3)) == 1 and sl_regular(np.array([[2.0, 1.0], [1.0, 1.0]])) == 1
    # §11
    assert np.allclose(velocity(figure_eight, 0.0), [2, 1], atol=1e-6)
    assert np.allclose(velocity(figure_eight, math.pi), [2, -1], atol=1e-6)       # 同一點、兩個方向：不是嵌入
    assert np.allclose(figure_eight(0.0), figure_eight(math.pi), atol=1e-12)
    assert rank_curve(cusp, 0.0) == 0 and rank_curve(cusp, 1.0) == 1
    for q in ((0.3, 0.2), (-1.0, 2.0)):
        assert rank_at(lambda z: constant_rank_example(z[0], z[1]), q) == 1
    # §12
    y, b = stereo_tm_transition((0.5, 0.0), (1.0, 2.0))
    assert np.allclose(y, [2.0, 0.0]) and np.allclose(b, [-4.0, 8.0], atol=1e-5)
    y2, b2 = stereo_tm_transition(y, b)                                            # 轉移函數是自己的逆
    assert np.allclose(y2, [0.5, 0.0]) and np.allclose(b2, [1.0, 2.0], atol=1e-4)
    assert circle_chart_transition(-1.0, 3.0) == (2 * math.pi - 1.0, 3.0)
    assert mobius_transition(1) * mobius_transition(-1) == -1
    # §13
    assert abs(g_step(0.5) - 0.5) < 1e-12 and g_step(0.0) == 0 and g_step(1.0) == 1
    xs = np.linspace(-3, 3, 601)
    s = rho_ab(xs, 1.0, 2.0)
    assert abs(sigma_nd((1.5, 0.0), 1.0, 2.0) - float(rho_ab(1.5, 1.0, 2.0))) < 1e-12
    assert np.allclose(s[np.abs(xs) <= 1], 1) and np.allclose(s[np.abs(xs) >= 2], 0) and np.all((s >= 0) & (s <= 1))
    r1, r2 = pou_circle(np.linspace(0, 2 * math.pi, 361))
    assert np.allclose(r1 + r2, 1) and np.all(r1 >= 0) and np.all(r2 >= 0)
    assert float(pou_circle(math.pi)[0]) == 0 and float(pou_circle(0.0)[1]) == 0
    # §14：流
    rot = lambda q: np.array([-q[1], q[0]])
    assert np.allclose(flow(rot, (1.0, 0.0), math.pi / 2), rotation_flow((1.0, 0.0), math.pi / 2), atol=1e-8)
    assert np.allclose(flow(lambda q: q, (1.0, 2.0), 1.0), scale_flow((1.0, 2.0), 1.0), atol=1e-8)
    assert abs(flow(lambda q: q * q, (1.0,), 0.5, 2000)[0] - x2_flow(1.0, 0.5)) < 1e-6 and x2_flow(1.0, 0.5) == 2.0
    # 半群：φ_s∘φ_t = φ_{s+t}
    assert np.allclose(flow(rot, flow(rot, (1.0, 0.5), 0.3), 0.4), flow(rot, (1.0, 0.5), 0.7), atol=1e-8)
    # Lie 括號
    x, y_ = sp.symbols("x y")
    assert lie_bracket([1, 0], [0, x], (x, y_)) == [0, 1]                           # [∂_x, x∂_y] = ∂_y
    assert lie_bracket([-y_, x], [x, y_], (x, y_)) == [0, 0]                        # 旋轉與放大可交換
    X1, Y1, Z1 = [y_, 0], [x ** 2, x * y_], [0, x + y_]
    assert jacobi_check(X1, Y1, Z1, (x, y_))
    Xf = lambda q: np.array([1.0, 0.0])
    Yf = lambda q: np.array([0.0, q[0]])
    t = 1e-2
    assert np.allclose(flow_commutator(Xf, Yf, (0.3, 0.4), t, 50) / t ** 2, [0.0, 1.0], atol=1e-6)
    # 推前
    Fm = lambda q: np.array([q[0] + q[1], q[1]])
    Fi = lambda q: np.array([q[0] - q[1], q[1]])
    Yp = pushforward_field(Fm, Fi, lambda q: np.array([0.0, 1.0]))
    assert np.allclose(Yp(np.array([2.0, 3.0])), [1.0, 1.0], atol=1e-6)             # F_*(∂_y) = ∂_u + ∂_v
    return True


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("tu_ch3：§8–§14 的數學全部驗證通過")
