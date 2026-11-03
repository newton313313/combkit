# 由 combkit/tools/sync_from_tu_manifolds.py 從 tu_manifolds 專案的 codes/utils/tu_ch6.py 複製；請改 tu_manifolds 那份再同步。
r"""
tu_ch6.py —— Tu《An Introduction to Manifolds》第 6 章（§21–§23）用到的數學（純 Python，不 import manim）

（相對路徑以 C:\mypython\manim\projects\tu_manifolds\codes\ 為基準。）場景裡記作 TI：from utils import tu_ch6 as TI
形式運算沿用 tu_ch5（TF）。慣例同書：ℍⁿ = {xⁿ ≥ 0}；邊界定向 ι_X ω，X 外向（外向排第一）；基底當行，[u] = [v]A。

§21 定向
    det(*vs)                          向量排成行的行列式
    change_basis(v, u)                [u] = [v]A 的 A（E202）；line_det(v, u, t) 直線路徑的行列式
    reverse_sign(n)                   (eₙ,…,e₁) 的行列式 (−1)^{n(n−1)/2}（E203）
    mobius(t, s)、mobius_frame(t)     E208 的嵌入 Φ；中心線上的 T、N、n = T×N，n(t)·n(0) = cos(t/2)
    s1_jac(i, j, t, flip)             S¹ 四圖 atlas 的轉換導數（E213；i, j = 0..3 上下右左；flip 給 4 個 ±1）
    stereo_det(u, v)                  球極投影轉換 u/|u|² 的行列式（E214）
    atlas_signs(a1, a2)               Möbius 兩圖 atlas 兩片交集的號（E216）
    rp_det(n, u)、rp_orientable(n)    ℝPⁿ 的轉換行列式、枚舉是否有全正的翻號（E217）
§22 帶邊流形
    B(t)、sigma(q)                    光滑鼓包 e^{1/(t²−1)}、光滑階梯（0 → 1；σ(q) + σ(1−q) = 1）
    classify(A, p, S, r)              點 p 在外圍 S 中屬於 A 的 'int'／'bd'／'ext'（E221）
    disk_ds(X, p)                     圓盤邊界圖 s = 1 − r：ds(X)（E224；負＝外向）
    bdry_sign(n)                      ι_{−∂ₙ}(dx¹∧…∧dxⁿ) 的號（內積算）；bdry_sign2(n) 用「外向排第一」的行列式算（E227）
    sphere_form(n)                    S^n 的 ι_X(dx¹∧…∧dx^{n+1})，X 徑向（E232；n = 1：ω₀，n = 2：Ω）
§23 積分
    lower_upper(f, n, xr, yr)         單調 f 的等分下和、上和（E235）
    thomae_upper(n)                   Thomae 函數的等分上和（E236）
    disk_cells(N)                     內接、外接格子的面積（E238）
    chart_integrals()                 E244：∫ B(x−2) dx 在三個圖的值
    pou_s1(a, b, coef)                E245：S¹ 上兩片單位分解的積分
    param_int(a, F, ys, us, box)      k-形式沿參數化 F:box → ys 的積分（符號；E239–E263 都用它）
    hill_stokes()                     E250：ℍ² 上鼓包的兩項與邊界積分
    mobius_edge_winding()             E267：∂M 的 ∮τ₀ = 4π
    loop_table()                      E266：五條迴路的 ∮τ₀、∮ω₀
檔尾自我測試：python utils/tu_ch6.py（在 codes\ 裡）。
"""
import itertools
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import quad

from combkit import tu_ch5 as TF  # noqa: E402

x, y, z = TF.x, TF.y, TF.z
XY, XYZ = TF.XY, TF.XYZ
S1 = lambda t: (math.cos(t), math.sin(t))  # noqa: E731
OMEGA = TF._form({(1, 2): x, (0, 2): -y, (0, 1): z})             # 本系列的 Ω = ι_X vol（E232）
VOL = TF._form({(0, 1, 2): 1})


# ============================================================================= §21 定向
def det(*vs):
    return float(np.linalg.det(np.array(vs, float).T))


def change_basis(v, u):
    return np.linalg.solve(np.array(v, float).T, np.array(u, float).T)


def line_det(v, u, t):
    return float(np.linalg.det((1 - t) * np.array(v, float).T + t * np.array(u, float).T))


def reverse_sign(n):
    return (-1) ** (n * (n - 1) // 2)


def mobius(t, s=0.0):
    r = 1 + s * math.cos(t / 2)
    return np.array([r * math.cos(t), r * math.sin(t), s * math.sin(t / 2)])


def mobius_frame(t):
    T = np.array([-math.sin(t), math.cos(t), 0.0])
    N = np.array([math.cos(t / 2) * math.cos(t), math.cos(t / 2) * math.sin(t), math.sin(t / 2)])
    return T, N, np.cross(T, N)


def s1_jac(i, j, t, flip=(1, 1, 1, 1)):
    speed = [-math.sin(t), -math.sin(t), math.cos(t), math.cos(t)]             # 上、下用 x；右、左用 y
    return (flip[j] * speed[j]) / (flip[i] * speed[i])


def stereo_det(u, v):
    return -1.0 / (u * u + v * v) ** 2


def atlas_signs(a1, a2):
    return a1 * a2, -a1 * a2


def rp_det(n, u):
    return -u ** (-(n + 1))


def _rp_jac_sign(n, i, j, X):
    def chart(k, P):
        return np.delete(P, k) / P[k]

    def inv(k, u):
        return np.insert(u, k, 1.0)

    u = chart(i, X)
    J = np.zeros((n, n))
    for c in range(n):
        e = np.zeros(n)
        e[c] = 1e-6
        J[:, c] = (chart(j, inv(i, u + e)) - chart(j, inv(i, u - e))) / 2e-6
    return 1 if np.linalg.det(J) > 0 else -1


def rp_orientable(n, samples=60, seed=1):
    rng = np.random.default_rng(seed)
    signs = {}
    for i, j in itertools.combinations(range(n + 1), 2):
        signs[i, j] = {_rp_jac_sign(n, i, j, rng.normal(size=n + 1)) for _ in range(samples)}
    for eps in itertools.product((1, -1), repeat=n + 1):
        if all(s == {eps[i] * eps[j]} for (i, j), s in signs.items()):
            return True
    return False


# ============================================================================= §22 帶邊流形
def B(t):
    return math.exp(1.0 / (t * t - 1)) if abs(t) < 1 else 0.0


def sigma(q):
    a, b = TF.psi(q), TF.psi(1 - q)
    return a / (a + b)


def classify(A, p, S=lambda *a: True, r=1e-3):
    p = tuple(float(v) for v in p)
    if len(p) == 1:
        dirs = [(1.0,), (-1.0,)]
    else:
        dirs = [(math.cos(k * math.pi / 4), math.sin(k * math.pi / 4)) for k in range(8)]
    near = [tuple(a + r * b for a, b in zip(p, d)) for d in dirs]
    near = [q for q in near if S(*q)]
    if A(*p) and all(A(*q) for q in near):
        return "int"
    if not A(*p) and not any(A(*q) for q in near):
        return "ext"
    return "bd"


def disk_ds(X, p):
    return -float(np.dot(X, p))


def _vol(n):
    return TF._form({tuple(range(n)): 1})


def bdry_sign(n):
    X = [0] * (n - 1) + [-1]
    a = TF.iota(X, _vol(n))
    return int(a[tuple(range(n - 1))])


def bdry_sign2(n):
    e = np.eye(n)
    return round(det(-e[n - 1], *e[:n - 1]))


def sphere_form(n):
    xs = list(sp.symbols(f"x1:{n + 2}", real=True))
    return TF.iota(xs, _vol(n + 1)), xs


# ============================================================================= §23 積分
def lower_upper(f, n, xr=(0.0, 1.0), yr=(0.0, 2.0)):
    """f 兩個變數都遞增：每格的 inf、sup 在左下、右上角。"""
    dx_, dy_ = (xr[1] - xr[0]) / n, (yr[1] - yr[0]) / n
    L = sum(f(xr[0] + i * dx_, yr[0] + j * dy_) for i in range(n) for j in range(n))
    U = sum(f(xr[0] + (i + 1) * dx_, yr[0] + (j + 1) * dy_) for i in range(n) for j in range(n))
    return L * dx_ * dy_, U * dx_ * dy_


def thomae_upper(n):
    tot = Fraction(0)
    for k in range(n):
        lo, hi = Fraction(k, n), Fraction(k + 1, n)
        q = 1
        while math.floor(hi * q) < math.ceil(lo * q):                          # 區間裡分母最小的有理數
            q += 1
        tot += Fraction(1, q)
    return float(tot / n)


def disk_cells(N):
    """閉圓盤的下和、上和：L 數含於圓盤的閉格，U 數碰到圓盤的閉格（用整數算，0.6² + 0.8² = 1 這種恰好碰圓的格子才準）。"""
    k = np.arange(N) * 2 - N                                                  # 格子左端 = k/N
    near = np.minimum(np.abs(k), np.abs(k + 2))
    far = np.maximum(np.abs(k), np.abs(k + 2))
    nx, ny = np.meshgrid(near, near)
    fx, fy = np.meshgrid(far, far)
    cell = (2.0 / N) ** 2
    return float((fx**2 + fy**2 <= N * N).sum() * cell), float((nx**2 + ny**2 <= N * N).sum() * cell)


def chart_integrals():
    a = quad(lambda s: B(s - 2), 1, 3, epsabs=1e-10)[0]
    b = quad(lambda v: B(math.exp(v) - 2) * math.exp(v), 0, math.log(3), epsabs=1e-10)[0]
    c = quad(lambda w: -B(math.exp(-w) - 2) * math.exp(-w), -math.log(3), 0, epsabs=1e-10)[0]
    return a, b, c


def pou_s1(a_, b_, coef=lambda th: 1.0):
    rho1 = lambda th: sigma((abs(th) - a_) / (b_ - a_))  # noqa: E731
    pts = [-b_, -a_, a_, b_]
    i1 = quad(lambda th: rho1(th) * coef(th), -math.pi, math.pi, points=pts, limit=200)[0]
    i2 = quad(lambda th: (1 - rho1(th)) * coef(th), -math.pi, math.pi, points=pts, limit=200)[0]
    return i1, i2


def param_int(a, F, ys, us, box):
    """∫_box F^*a：a 是 k-形式（k = len(us)），box 是 [(下, 上), …]，順序同 us；回傳 sympy 值。"""
    w = TF.pull(a, F, ys, us)
    if not w:
        return sp.Integer(0)
    e = w[tuple(range(len(us)))]
    for u, (lo, hi) in zip(us, box):
        e = sp.integrate(sp.simplify(e), (u, lo, hi))
    return sp.simplify(e)


def hill_stokes():
    intB = quad(B, -1, 1, epsabs=1e-11)[0]
    h = 1e-5
    dB = lambda t: (B(t + h) - B(t - h)) / (2 * h)  # noqa: E731
    gx = quad(lambda s: dB(s), -1, 1, limit=200)[0] * quad(B, 0, 1)[0]
    fy = intB * (-quad(lambda s: dB(s), 0, 1, limit=200)[0])
    return gx, fy, B(0) * intB


def mobius_edge_winding():
    def c(t):
        p = mobius(t, 0.5)
        return p[0], p[1]
    return TF.winding(c, 0.0, 4 * math.pi)


def loop_table():
    loops = [("unit", lambda t: (math.cos(t), math.sin(t))),
             ("ellipse", lambda t: (2 * math.cos(t), math.sin(t))),
             ("big", lambda t: (0.5 + 2 * math.cos(t), 2 * math.sin(t))),
             ("away", lambda t: (3 + math.cos(t), math.sin(t))),
             ("twice", lambda t: (math.cos(2 * t), math.sin(2 * t)))]
    P0, Q0 = (lambda a, b: -b), (lambda a, b: a)
    return [(n, TF.winding(c), TF.line_integral(P0, Q0, c, 0.0, 2 * math.pi)) for n, c in loops]


# ============================================================================= 自我測試
def check():
    pi = sp.pi
    # §21：E202–E204
    v, u = [(1, 1), (-1, 1)], [(2, 1), (1, 3)]
    A = change_basis(v, u)
    assert np.allclose(A, [[1.5, 2], [-0.5, 1]]) and abs(np.linalg.det(A) - 2.5) < 1e-12
    assert abs(line_det(v, u, 0) - 2) < 1e-12 and abs(line_det(v, u, 1) - 5) < 1e-12
    assert min(line_det(v, u, t) for t in np.linspace(0, 1, 41)) > 0
    assert abs(line_det(u, u[::-1], 0.5)) < 1e-12
    assert [reverse_sign(n) for n in range(2, 7)] == [-1, -1, 1, 1, -1]
    a, b, c = (1, 2, 0), (0, 1, 1), (1, 0, 1)
    assert abs(det(a, b, c) - 3) < 1e-12 and abs(det(b, a, c) + 3) < 1e-12 and abs(det(b, c, a) - 3) < 1e-12
    # E208 Möbius
    for t in np.linspace(0, 2 * math.pi, 9):
        T, N, n = mobius_frame(t)
        h = 1e-6
        assert np.allclose((mobius(t + h) - mobius(t - h)) / (2 * h), T, atol=1e-7)
        assert np.allclose((mobius(t, h) - mobius(t, -h)) / (2 * h), N, atol=1e-7)
        assert abs(np.dot(n, mobius_frame(0)[2]) - math.cos(t / 2)) < 1e-12
    assert np.allclose(mobius(2 * math.pi, 0.3), mobius(0, -0.3))
    assert np.allclose(mobius_frame(2 * math.pi)[1], -mobius_frame(0)[1])
    # E213、E214、E216、E217
    assert abs(s1_jac(0, 2, math.atan2(0.8, 0.6)) + 0.75) < 1e-12
    assert abs(s1_jac(0, 3, math.atan2(0.8, -0.6)) - 0.75) < 1e-12
    fix = (-1, 1, 1, -1)
    assert abs(s1_jac(0, 2, math.atan2(0.8, 0.6), fix) - 0.75) < 1e-12
    for i, j, t in [(0, 3, math.atan2(0.8, -0.6)), (1, 3, math.atan2(-0.8, -0.6)), (1, 2, math.atan2(-0.8, 0.6))]:
        assert s1_jac(i, j, t, fix) > 0
    assert stereo_det(1, 1) == -0.25
    assert all(0 not in atlas_signs(p, q) and min(atlas_signs(p, q)) == -1 for p in (1, -1) for q in (1, -1))
    assert rp_det(2, 2) == -1 / 8 and rp_det(2, -2) == 1 / 8 and rp_det(3, -2) == -1 / 16
    assert [rp_orientable(n) for n in (1, 2, 3, 4)] == [True, False, True, False]
    # §22：E221、E224、E227、E232
    box = lambda *p: 0 <= p[1] <= 1  # noqa: E731
    H2 = lambda *p: p[1] >= 0  # noqa: E731
    assert classify(box, (0, 0), H2) == "int" and classify(box, (0, 0)) == "bd" and classify(box, (0, 1), H2) == "bd"
    A1 = lambda t: 0 <= t < 1 or t == 2  # noqa: E731
    assert [classify(A1, (t,)) for t in (0, 0.5, 1, 1.5, 2)] == ["bd", "int", "bd", "ext", "bd"]
    p = (0.6, 0.8)
    assert [round(disk_ds(X, p), 6) for X in [(1, 0), (-1, 1), (-0.8, 0.6), (-0.6, -0.8)]] == [-0.6, -0.2, 0, 1]
    for n in range(2, 7):
        assert bdry_sign(n) == bdry_sign2(n) == (-1) ** n
    assert TF.same(TF.iota([x, y], _vol(2)), TF.omega0)
    assert TF.same(TF.iota([x, y, z], VOL), OMEGA)
    a2 = TF.iota([1, 0, 0], VOL)
    assert TF.same(a2, TF._form({(1, 2): 1}))
    assert len(sphere_form(3)[0]) == 4
    assert abs(TF.ev(OMEGA, [[1, 0, 0], [0, 1, 0]]).subs(z, 1) - 1) == 0
    # E210：同一個形式，值 6
    P, V, W = (sp.Rational(2, 3),) * 2 + (sp.Rational(1, 3),), (1, -1, 0), (1, 1, -4)
    assert TF.ev(OMEGA, [V, W]).subs({x: P[0], y: P[1], z: P[2]}) == 6
    # §23：E235、E236、E238、E244、E245
    L, U = lower_upper(lambda a, b: a * a + b, 4)
    assert (L, U) == (1.9375, 3.4375)
    assert np.allclose(lower_upper(lambda a, b: a * a + b, 100), (2.6367, 2.6967), atol=1e-9)
    assert [round(thomae_upper(n), 4) for n in (10, 100)] == [0.4567, 0.1308]
    assert np.allclose(disk_cells(10), (2.40, 3.84)) and disk_cells(100)[0] < math.pi < disk_cells(100)[1]
    assert np.allclose(chart_integrals(), (0.443994, 0.443994, -0.443994), atol=2e-6)
    i1, i2 = pou_s1(math.pi / 6, math.pi / 2)
    assert np.allclose((i1, i2), (4.1888, 2.0944), atol=5e-5)
    i1, i2 = pou_s1(math.pi / 6, math.pi / 2, lambda th: math.cos(th) ** 2)
    assert np.allclose((i1, i2), (1.6864, 1.4552), atol=5e-5)
    # 參數化的積分
    s, t, r_, th, ph = sp.symbols("s t r theta phi", real=True)
    assert param_int(TF._form({(0,): y**3 * -1, (1,): x**3}), [sp.cos(t), sp.sin(t)], XY, [t], [(0, 2 * pi)]) == 3 * pi / 2   # E255
    T = [2 * s + t, s - t]
    assert param_int(TF._form({(0, 1): x}), T, XY, [s, t], [(0, 1), (0, 1)]) == sp.Rational(-9, 2)                            # E240
    SPH = [sp.sin(ph) * sp.cos(th), sp.sin(ph) * sp.sin(th), sp.cos(ph)]
    assert param_int(OMEGA, SPH, XYZ, [ph, th], [(0, pi), (0, 2 * pi)]) == 4 * pi                                             # E246
    assert param_int(OMEGA, SPH, XYZ, [th, ph], [(0, 2 * pi), (0, pi)]) == -4 * pi                                            # E247
    # E259：同一邊界，三張曲面都是 π
    w = TF._form({(0,): z, (1,): x, (2,): y})
    dw = TF.d(w)
    assert param_int(w, [sp.cos(t), sp.sin(t), 0], XYZ, [t], [(0, 2 * pi)]) == pi
    assert param_int(dw, SPH, XYZ, [ph, th], [(0, pi / 2), (0, 2 * pi)]) == pi
    disk = [r_ * sp.cos(th), r_ * sp.sin(th), 0]
    para = [r_ * sp.cos(th), r_ * sp.sin(th), 1 - r_**2]
    assert param_int(dw, disk, XYZ, [r_, th], [(0, 1), (0, 2 * pi)]) == pi
    assert param_int(dw, para, XYZ, [r_, th], [(0, 1), (0, 2 * pi)]) == pi
    # E230、E258、E261
    assert param_int(TF.d(TF.omega0, XY), [r_ * sp.cos(th), r_ * sp.sin(th)], XY, [r_, th], [(1, 2), (0, 2 * pi)]) == 6 * pi
    w3 = TF._form({(1, 2): x**3, (0, 2): -y**3, (0, 1): z**3})
    SP2 = [2 * e for e in SPH]
    assert param_int(w3, SP2, XYZ, [ph, th], [(0, pi), (0, 2 * pi)]) == 384 * pi / 5
    # E250、E253、E266、E267
    gx, fy, bd = hill_stokes()
    assert abs(gx) < 1e-6 and abs(fy - 0.163336) < 2e-6 and abs(bd - 0.163336) < 2e-6
    assert abs(mobius_edge_winding() - 4 * math.pi) < 1e-5
    tab = {n: (a_, b_) for n, a_, b_ in loop_table()}
    assert np.allclose(tab["big"], (2 * math.pi, 8 * math.pi), atol=1e-5) and np.allclose(tab["away"], (0, 2 * math.pi), atol=1e-5)
    assert np.allclose(tab["twice"], (4 * math.pi, 4 * math.pi), atol=1e-5)
    print("tu_ch6：§21–§23 的數學全部驗證通過")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
