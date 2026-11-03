# 由 combkit/tools/sync_from_tu_manifolds.py 從 tu_manifolds 專案的 codes/utils/tu_ch4.py 複製；請改 tu_manifolds 那份再同步。
r"""
tu_ch4.py —— Tu《An Introduction to Manifolds》第 4 章（§15–§16）用到的數學（純 Python，不 import manim）

（相對路徑以 C:\mypython\manim\projects\tu_manifolds\codes\ 為基準。）場景裡記作 TL：from utils import tu_ch4 as TL
第 3 章的工具在 tu_ch3.py（TV）：flow、lie_bracket、det_differential…；常用矩陣 J、N、S、X0、H、E、F、I2。

共用
    R(t)                            旋轉矩陣；mat_tex(A, nd)、mat_tex_frac(A, den) 矩陣 → LaTeX pmatrix 字串
    frob(X)                         Euclidean（Frobenius）範數 ‖X‖；‖I_n‖ = √n
§15.1 Lie 群的例子
    left_mult_vec(g)                ℓ_g 在 ℝ^{n²}（按列展平）上的矩陣 g⊗I；det = (det g)^n
    circle_mult(z1, z2)、M(z)       S¹ 的乘法；a+bi ↦ [[a,−b],[b,a]]
    torus_add(p, q)                 ℝ²/ℤ² 的加法（取小數部分）
    on_differential(A, X)           f(A) = AᵀA 的微分 XᵀA + AᵀX（Example 15.6）
    on_differential_rank(A)         它的秩：對 ℝ^{n×n} 不滿射、對 S_n 滿射
    on_solve(A, B)                  (15.3) 的解 X = ½(Aᵀ)⁻¹B
    dim_sym(n)、dim_o(n)            dim S_n、dim O(n)；dim_table() 維數總表（E137）
§15.2 Lie 子群
    torus_segments(m, n)            過 (m, n) 的直線摺回單位方格的線段（Fig. 15.1）
    frac_gap(alpha, N)              {kα} 前 N 點的最大間隙（無理斜率的稠密）
    near_returns(alpha, qs)         ‖qα‖：環面上回到原點附近的誤差
§15.3 矩陣指數
    expm(X)                         e^X（scaling and squaring；可用複矩陣）
    exp_partial(X, m)、exp_partials(X, m)  部分和 s_m；s_0..s_m 的列表
    term_norms(X, k_max)            ‖X^k/k!‖；tail_bound(X, m, l) Problem 15.1(a) 的尾界
    exp_rotation_spiral(t, m)       e^{tJ} 第一行的部分和 (c_m, s_m)（E116 的螺旋折線）
    bch_error(A, B, t, corrected)   ‖e^{tA}e^{tB} − e^{t(A+B)}‖；corrected=True 時補上 t²/2 [A,B]
§15.4–§15.5 跡與 det
    det_exp_trace(X)                (det e^X, e^{tr X})
    det_diff_identity(X, h)         det 在 I 的差商 → tr X；det_diff_at(A, Y, h) 在 A 的差商
    eigs_sum(X)                     特徵值之和
    det_poly(X)                     det(I+tX) 的係數（低次到高次）
    mu_diff(a, b, X, Y)、iota_diff(a, Y)   GL 上乘法與反元素的微分（Problems 15.5、15.6）
§16 Lie 代數
    hyperboloid_point(u, v)         對稱矩陣 [[w+u, v], [v, w−u]]（det = 1 的上葉，w = √(1+u²+v²)；SL(2) 的一片切片）
    sym_slice(M)                    對稱矩陣 → 切片座標 (u, v, w)
    left_field(g, A)、right_field(g, A)    gA、Ag
    bracket(A, B)、jacobi_sum(A, B, C)     AB − BA；Jacobi 三項和
    field_bracket_symbolic(A, B, right)    向量場直算（sympy）：[Ã, B̃] 的係數矩陣與 x_ij 的多項式
    group_commutator(A, B, t)       e^{tA}e^{tB}e^{−tA}e^{−tB}；comm_limit(A, B, t)：(·−I)/t² → [A, B]
    hat(v)、vee(A)、cross(v, w)     叉積矩陣；phi_book(A)：Problem 16.12 的 φ
    sl2_coords(X)、ad_matrix(X)     𝔰𝔩(2) 在基 (E, H, F) 的座標；ad_X 的矩陣
    Ad(a, Y)                        aYa⁻¹
    su2_basis()、su2_to_so3(U)      e_k = −(i/2)σ_k；Ad：SU(2) → SO(3)（基 e_k）
    su2_rotation(theta)             U(θ) = exp(θe₃)
    quat_mult(p, q)                 四元數乘法（S³ 的標架）

screen_numbers() 回傳畫面上會用到的主要數字（dict）。檔尾自我測試：python utils/tu_ch4.py（在 codes\ 裡）。
"""
import math
import sys
from fractions import Fraction

import numpy as np
import sympy as sp

I2 = np.eye(2)
J = np.array([[0.0, -1.0], [1.0, 0.0]])
N = np.array([[0.0, 1.0], [0.0, 0.0]])
S = np.array([[0.0, 1.0], [1.0, 0.0]])
X0 = np.array([[1.0, 2.0], [3.0, 4.0]])
H = np.array([[1.0, 0.0], [0.0, -1.0]])
E = N.copy()
F = N.T.copy()


def R(t):
    return np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]])


def _fmt(x, nd):
    x = float(x)
    if abs(x - round(x)) < 10 ** (-nd - 2):
        return str(int(round(x)))
    return f"{x:.{nd}f}"


def mat_tex(A, nd=4):
    """實矩陣 → LaTeX pmatrix 字串（整數不帶小數點）。"""
    A = np.atleast_2d(np.asarray(A, float))
    rows = [" & ".join(_fmt(x, nd) for x in row) for row in A]
    return r"\begin{pmatrix}" + r" \\ ".join(rows) + r"\end{pmatrix}"


def mat_tex_frac(A, den=1000):
    """實矩陣 → LaTeX pmatrix 字串（有理數用 \\tfrac）。"""
    def one(x):
        f = Fraction(float(x)).limit_denominator(den)
        if f.denominator == 1:
            return str(f.numerator)
        sign = "-" if f < 0 else ""
        return rf"{sign}\tfrac{{{abs(f.numerator)}}}{{{f.denominator}}}"
    A = np.atleast_2d(np.asarray(A, float))
    return r"\begin{pmatrix}" + r" \\ ".join(" & ".join(one(x) for x in row) for row in A) + r"\end{pmatrix}"


def frob(X):
    return float(np.sqrt(np.sum(np.abs(np.asarray(X)) ** 2)))


# ============================================================================= §15.1 Lie 群的例子
def left_mult_vec(g):
    g = np.asarray(g, float)
    return np.kron(g, np.eye(g.shape[0]))


def circle_mult(z1, z2):
    return complex(z1) * complex(z2)


def M(z):
    z = complex(z)
    return np.array([[z.real, -z.imag], [z.imag, z.real]])


def torus_add(p, q):
    return tuple(float((a + b) % 1.0) for a, b in zip(p, q))


def on_differential(A, X):
    A, X = np.asarray(A, float), np.asarray(X, float)
    return X.T @ A + A.T @ X


def on_differential_rank(A):
    n = np.asarray(A).shape[0]
    cols = []
    for i in range(n):
        for j in range(n):
            e = np.zeros((n, n))
            e[i, j] = 1.0
            cols.append(on_differential(A, e).ravel())
    return int(np.linalg.matrix_rank(np.array(cols).T))


def on_solve(A, B):
    return 0.5 * np.linalg.inv(np.asarray(A, float).T) @ np.asarray(B, float)


def dim_sym(n):
    return n * (n + 1) // 2


def dim_o(n):
    return n * (n - 1) // 2


def dim_table(ns=(1, 2, 3, 4)):
    return {
        "GL": [n ** 2 for n in ns], "SL": [n ** 2 - 1 for n in ns], "O": [dim_o(n) for n in ns],
        "U": [n ** 2 for n in ns], "SU": [n ** 2 - 1 for n in ns],
        "Sp": [2 * n ** 2 + n for n in ns], "SpC_real": [4 * n ** 2 + 2 * n for n in ns],
    }


# ============================================================================= §15.2 Lie 子群
def torus_segments(m, n):
    """t ∈ [0,1] 的 (mt, nt) 摺回單位方格：回傳 [((x0,y0),(x1,y1)), ...]，端點用 0/1 表示邊界。"""
    ts = sorted({Fraction(i, m) for i in range(m + 1)} | {Fraction(j, n) for j in range(n + 1)})
    segs = []
    for a, b in zip(ts[:-1], ts[1:]):
        mid = (a + b) / 2
        fx, fy = int(m * mid), int(n * mid)                      # 這一段所在的方格
        segs.append(((float(m * a - fx), float(n * a - fy)), (float(m * b - fx), float(n * b - fy))))
    return segs


def frac_gap(alpha, N_pts):
    pts = np.sort(np.mod(alpha * np.arange(N_pts), 1.0))
    gaps = np.diff(np.concatenate([pts, [pts[0] + 1.0]]))
    return float(gaps.max())


def near_returns(alpha, qs):
    return [abs(q * alpha - round(q * alpha)) for q in qs]


# ============================================================================= §15.3 矩陣指數
def expm(X):
    X = np.asarray(X)
    X = X.astype(complex) if np.iscomplexobj(X) else X.astype(float)
    nrm = max(frob(X), 1e-300)
    s = max(0, int(math.ceil(math.log2(nrm))) + 4)
    Y = X / 2 ** s
    out = np.eye(X.shape[0], dtype=X.dtype)
    term = np.eye(X.shape[0], dtype=X.dtype)
    for k in range(1, 22):
        term = term @ Y / k
        out = out + term
    for _ in range(s):
        out = out @ out
    return out


def exp_partials(X, m):
    X = np.asarray(X, float)
    term = np.eye(X.shape[0])
    out = [term.copy()]
    for k in range(1, m + 1):
        term = term @ X / k
        out.append(out[-1] + term)
    return out


def exp_partial(X, m):
    return exp_partials(X, m)[-1]


def term_norms(X, k_max):
    X = np.asarray(X, float)
    term = np.eye(X.shape[0])
    out = [frob(term)]
    for k in range(1, k_max + 1):
        term = term @ X / k
        out.append(frob(term))
    return out


def tail_bound(X, m, l):
    nx = frob(X)
    return sum(math.exp(k * math.log(nx) - math.lgamma(k + 1)) for k in range(m + 1, l + 1))


def exp_rotation_spiral(t, m):
    return [(float(s[0, 0]), float(s[1, 0])) for s in exp_partials(t * J, m)]


def bch_error(A, B, t, corrected=False):
    A, B = np.asarray(A, float), np.asarray(B, float)
    D = expm(t * A) @ expm(t * B) - expm(t * (A + B))
    if corrected:
        D = D - t ** 2 / 2 * bracket(A, B)
    return frob(D)


# ============================================================================= §15.4–§15.5 跡與 det
def det_exp_trace(X):
    return float(np.linalg.det(expm(X))), math.exp(float(np.trace(X)))


def det_diff_identity(X, h):
    X = np.asarray(X, float)
    return float((np.linalg.det(np.eye(X.shape[0]) + h * X) - 1.0) / h)


def det_diff_at(A, Y, h=1e-5):
    A, Y = np.asarray(A, float), np.asarray(Y, float)
    return float((np.linalg.det(A + h * Y) - np.linalg.det(A - h * Y)) / (2 * h))


def eigs_sum(X):
    return complex(np.sum(np.linalg.eigvals(np.asarray(X, float))))


def det_poly(X):
    t = sp.symbols("t")
    Xs = sp.Matrix(np.asarray(X).tolist()).applyfunc(sp.nsimplify)
    p = sp.Poly((sp.eye(Xs.rows) + t * Xs).det(), t)
    return [float(c) for c in reversed(p.all_coeffs())]


def mu_diff(a, b, X, Y):
    return np.asarray(X, float) @ np.asarray(b, float) + np.asarray(a, float) @ np.asarray(Y, float)


def iota_diff(a, Y):
    ai = np.linalg.inv(np.asarray(a, float))
    return -ai @ np.asarray(Y, float) @ ai


# ============================================================================= §16 Lie 代數
def hyperboloid_point(u, v):
    w = math.sqrt(1.0 + u * u + v * v)
    return np.array([[w + u, v], [v, w - u]])


def sym_slice(Mx):
    Mx = np.asarray(Mx, float)
    return float((Mx[0, 0] - Mx[1, 1]) / 2), float(Mx[0, 1]), float((Mx[0, 0] + Mx[1, 1]) / 2)


def left_field(g, A):
    return np.asarray(g, float) @ np.asarray(A, float)


def right_field(g, A):
    return np.asarray(A, float) @ np.asarray(g, float)


def bracket(A, B):
    A, B = np.asarray(A), np.asarray(B)
    return A @ B - B @ A


def jacobi_sum(A, B, C):
    return bracket(A, bracket(B, C)) + bracket(B, bracket(C, A)) + bracket(C, bracket(A, B))


def field_bracket_symbolic(A, B, right=False):
    """GL(2) 上左（right=True 時右）不變場 Ã、B̃ 的括號：回傳 sympy 矩陣 [[C^{ij}(x)]]，即 [Ã, B̃]x_ij。"""
    xs = sp.Matrix(2, 2, sp.symbols("x11 x12 x21 x22"))
    As, Bs = (sp.Matrix(np.asarray(m).tolist()).applyfunc(sp.nsimplify) for m in (A, B))
    Ax, Bx = (As * xs, Bs * xs) if right else (xs * As, xs * Bs)            # 向量場的係數矩陣
    def act(field, f):
        return sum(field[i, j] * sp.diff(f, xs[i, j]) for i in range(2) for j in range(2))
    return (xs, sp.Matrix(2, 2, lambda i, j: sp.expand(act(Ax, Bx[i, j]) - act(Bx, Ax[i, j]))))


def group_commutator(A, B, t):
    return expm(t * A) @ expm(t * B) @ expm(-t * A) @ expm(-t * B)


def comm_limit(A, B, t):
    return (group_commutator(A, B, t) - np.eye(np.asarray(A).shape[0])) / t ** 2


def hat(v):
    a, b, c = v
    return np.array([[0.0, -c, b], [c, 0.0, -a], [-b, a, 0.0]])


def vee(A):
    A = np.asarray(A, float)
    return np.array([A[2, 1], A[0, 2], A[1, 0]])


def cross(v, w):
    return np.cross(np.asarray(v, float), np.asarray(w, float))


def book_so3(a):
    """書 p. 179 的形式：第一列 0, a1, a2；第二列 −a1, 0, a3。"""
    a1, a2, a3 = a
    return np.array([[0.0, a1, a2], [-a1, 0.0, a3], [-a2, -a3, 0.0]])


def phi_book(A):
    """Problem 16.12：φ(A) = (a1, −a2, a3)。"""
    A = np.asarray(A, float)
    return np.array([A[0, 1], -A[0, 2], A[1, 2]])


def sl2_coords(X):
    X = np.asarray(X, float)
    return np.array([X[0, 1], X[0, 0], X[1, 0]])                    # (E, H, F) 的係數


def ad_matrix(X):
    return np.column_stack([sl2_coords(bracket(X, b)) for b in (E, H, F)])


def Ad(a, Y):
    a = np.asarray(a)
    return a @ np.asarray(Y) @ np.linalg.inv(a)


def su2_basis():
    s1 = np.array([[0, 1], [1, 0]], complex)
    s2 = np.array([[0, -1j], [1j, 0]], complex)
    s3 = np.array([[1, 0], [0, -1]], complex)
    return [-0.5j * s for s in (s1, s2, s3)]


def su2_to_so3(U):
    """Ad(U) 在基 e_1, e_2, e_3 下的矩陣（𝔰𝔲(2) 的內積 ⟨X, Y⟩ = −2 tr(XY)，e_k 是么正基）。"""
    es = su2_basis()
    out = np.zeros((3, 3))
    for j, ej in enumerate(es):
        Y = Ad(U, ej)
        for i, ei in enumerate(es):
            out[i, j] = float((-2 * np.trace(ei @ Y)).real)
    return out


def su2_rotation(theta):
    return expm(theta * su2_basis()[2])


def quat_mult(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return np.array([a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
                     a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e])


def screen_numbers():
    A = np.array([[3, -4], [4, 3]]) / 5
    B = np.array([[2.0, 1.0], [1.0, 0.0]])
    return {
        "X0_det": float(np.linalg.det(X0)), "X0_tr": float(np.trace(X0)),
        "exp_X0": expm(X0), "exp_J": expm(J), "exp_S": expm(S),
        "det_exp_X0": det_exp_trace(X0)[0],
        "on_X": on_solve(A, B),
        "bracket_X0_S": bracket(X0, S),
    }


def check():
    # 指數：對照讀本 E116–E123
    assert np.allclose(expm(J), R(1.0), atol=1e-12) and np.allclose(expm(math.pi / 2 * J), J, atol=1e-12)
    assert np.allclose(expm(1.5 * N), [[1, 1.5], [0, 1]]) and np.allclose(expm(X0), [[51.9690, 74.7366], [112.1048, 164.0738]], atol=1e-3)
    assert np.allclose(expm(S), [[1.5431, 1.1752], [1.1752, 1.5431]], atol=1e-3)
    assert np.allclose(expm(1j * np.eye(2)), np.exp(1j) * np.eye(2))
    assert np.allclose(exp_partial(J, 10), expm(J), atol=1e-6)
    tn = term_norms(X0, 12)
    assert abs(tn[5] - 37.85) < 0.01 and int(np.argmax(tn)) == 5
    assert abs(tail_bound(X0, 10, 200) - 5.886) < 0.01
    sp_ = exp_rotation_spiral(1.0, 3)
    assert np.allclose(sp_[3], (0.5, 0.8333), atol=1e-3)
    Err = [frob(s - expm(10 * J)) for s in exp_partials(10 * J, 10)]
    assert abs(Err[9] - 2910) < 5 and abs(Err[10] - 2750) < 5
    assert abs(bch_error(N, N.T, 0.1) - 7.08e-3) < 1e-4 and abs(bch_error(N, N.T, 0.1, True) - 2.359e-4) < 1e-6
    # §15.1
    assert abs(np.linalg.det(left_mult_vec(X0)) - 4.0) < 1e-9
    z = circle_mult(0.6 + 0.8j, 5 / 13 + 12j / 13)
    assert abs(z - (-33 / 65 + 56j / 65)) < 1e-12 and np.allclose(M(0.6 + 0.8j) @ M(5 / 13 + 12j / 13), M(z))
    assert np.allclose(torus_add((0.7, 0.6), (0.5, 0.8)), (0.2, 0.4))
    A = np.array([[3, -4], [4, 3]]) / 5
    B = np.array([[2.0, 1.0], [1.0, 0.0]])
    Xs = on_solve(A, B)
    assert np.allclose(Xs, [[0.2, 0.3], [1.1, 0.4]]) and np.allclose(on_differential(A, Xs), B)
    assert on_differential_rank(A) == 3 and on_differential_rank(np.eye(3)) == 6
    assert [dim_sym(n) for n in (1, 2, 3, 4, 5)] == [1, 3, 6, 10, 15] and [dim_o(n) for n in (1, 2, 3, 4, 5)] == [0, 1, 3, 6, 10]
    assert dim_table()["Sp"] == [3, 10, 21, 36]
    # §15.2
    assert len(torus_segments(3, 2)) == 4 and len(torus_segments(1, 1)) == 1 and len(torus_segments(5, 3)) == 7
    assert np.allclose(torus_segments(3, 2)[0], ((0, 0), (1, 2 / 3)))
    assert np.allclose(torus_segments(3, 2)[1], ((0, 2 / 3), (0.5, 1)))
    assert np.allclose(torus_segments(3, 2)[2], ((0.5, 0), (1, 1 / 3)))
    assert np.allclose(torus_segments(3, 2)[3], ((0, 1 / 3), (1, 1)))
    r2 = math.sqrt(2)
    assert abs(frac_gap(r2, 10) - 0.1716) < 1e-3 and abs(frac_gap(r2, 100) - 0.0122) < 1e-3
    assert np.allclose(near_returns(r2, (5, 12, 29)), (0.0711, 0.0294, 0.0122), atol=1e-3)
    # 跡與 det
    a, b = det_exp_trace(X0)
    assert abs(a - b) < 1e-6 * b and abs(a - 148.4132) < 1e-3
    assert abs(eigs_sum(X0) - 5) < 1e-12 and abs(eigs_sum(J)) < 1e-12
    assert np.allclose(det_poly(X0), [1, 5, -2]) and np.allclose(det_poly([[1, 2, 0], [0, 3, 1], [1, 0, 2]]), [1, 6, 11, 8])
    assert np.allclose([det_diff_identity(X0, h) for h in (0.1, 0.01, 0.001)], [4.8, 4.98, 4.998])
    Y = X0 @ np.array([[1.0, 1.0], [0.0, 1.0]])
    assert abs(det_diff_at(X0, Y) + 4.0) < 1e-6
    b2 = np.array([[1.0, 0.0], [1.0, 1.0]])
    assert np.allclose(mu_diff(X0, b2, N, np.diag([1.0, 0.0])), [[2, 1], [3, 0]])
    assert np.allclose(iota_diff(X0, np.diag([1.0, 0.0])), [[-4, 2], [3, -1.5]])
    # 切片：det = 1、I 在 (0,0,1)
    assert abs(np.linalg.det(hyperboloid_point(0.7, -0.4)) - 1.0) < 1e-12 and np.allclose(hyperboloid_point(0, 0), I2)
    Xs2 = np.array([[1.0, 2.0], [2.0, -1.0]])
    g = expm(0.3 * Xs2)
    assert abs(np.linalg.det(g) - 1) < 1e-10 and np.allclose(g, hyperboloid_point(*sym_slice(g)[:2]))
    # 括號
    assert np.allclose(bracket(X0, S), [[-1, -3], [3, 1]])
    C = np.array([[1.0, 1.0], [0.0, -1.0]])
    assert np.allclose(jacobi_sum(X0, S, C), 0) and np.allclose(bracket(X0, bracket(S, C)), [[10, 10], [0, -10]])
    xs, Br = field_bracket_symbolic(X0, S)
    assert Br == xs * sp.Matrix(bracket(X0, S).astype(int).tolist())
    xs, Br2 = field_bracket_symbolic(X0, S, right=True)
    assert Br2 == sp.Matrix(bracket(S, X0).astype(int).tolist()) * xs
    assert np.allclose(comm_limit(E, F, 0.01), [[1.0001, -0.01], [0.01, -1]], atol=1e-3)
    assert np.allclose(comm_limit(E, F, 0.1), [[1.01, -0.1], [0.1, -1]], atol=1e-2)
    assert np.allclose(bracket(H, E), 2 * E) and np.allclose(bracket(H, F), -2 * F) and np.allclose(bracket(E, F), H)
    assert np.allclose(ad_matrix(H), np.diag([2, 0, -2]))
    assert np.allclose(ad_matrix(E), [[0, -2, 0], [0, 0, 1], [0, 0, 0]]) and np.allclose(ad_matrix(F), [[0, 0, 0], [-1, 0, 0], [0, 2, 0]])
    Xa, Ya = 2 * E + 3 * H - F, E - H + 4 * F
    assert np.allclose(bracket(Xa, Ya), [[9, 10], [-22, -9]])
    v, w = np.array([1.0, 2.0, 3.0]), np.array([4.0, 5.0, 6.0])
    assert np.allclose(bracket(hat(v), hat(w)), hat(cross(v, w))) and np.allclose(cross(v, w), [-3, 6, -3])
    Ab, Bb = book_so3((1, 2, 3)), book_so3((4, 5, 6))
    assert np.allclose(phi_book(bracket(Ab, Bb)), cross(phi_book(Ab), phi_book(Bb))) and np.allclose(phi_book(bracket(Ab, Bb)), [3, 6, 3])
    assert np.allclose(vee(Ab), [-3, 2, -1])
    Rc = expm(2 * math.pi / 3 * hat(np.ones(3) / math.sqrt(3)))
    assert np.allclose(Rc, [[0, 0, 1], [1, 0, 0], [0, 1, 0]], atol=1e-12)
    e1, e2, e3 = su2_basis()
    assert np.allclose(bracket(e1, e2), e3)
    assert np.allclose(su2_rotation(2 * math.pi), -np.eye(2)) and np.allclose(su2_rotation(4 * math.pi), np.eye(2))
    assert np.allclose(su2_to_so3(su2_rotation(2 * math.pi)), np.eye(3), atol=1e-12)
    assert np.allclose(su2_to_so3(su2_rotation(math.pi / 2)), [[0, -1, 0], [1, 0, 0], [0, 0, 1]], atol=1e-12)
    assert np.allclose(su2_to_so3(expm(math.pi / 2 * e1)), expm(math.pi / 2 * hat((1, 0, 0))), atol=1e-12)
    q = (0.5, 0.5, 0.5, 0.5)
    assert np.allclose(quat_mult(q, (0, 1, 0, 0)), [-0.5, 0.5, 0.5, -0.5])
    assert np.allclose(quat_mult(q, (0, 0, 1, 0)), [-0.5, -0.5, 0.5, 0.5])
    assert np.allclose(quat_mult(q, (0, 0, 0, 1)), [-0.5, 0.5, -0.5, 0.5])
    assert mat_tex(N) == r"\begin{pmatrix}0 & 1 \\ 0 & 0\end{pmatrix}" and r"\tfrac{1}{5}" in mat_tex_frac([[0.2]])
    assert screen_numbers()["X0_tr"] == 5.0
    return True


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("tu_ch4：§15–§16 的數學全部驗證通過")
