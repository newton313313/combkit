# 由 combkit/tools/sync_from_tu_manifolds.py 從 tu_manifolds 專案的 codes/utils/tu_ch5.py 複製；請改 tu_manifolds 那份再同步。
r"""
tu_ch5.py —— Tu《An Introduction to Manifolds》第 5 章（§17–§20）用到的數學（純 Python，不 import manim）

（相對路徑以 C:\mypython\manim\projects\tu_manifolds\codes\ 為基準。）場景裡記作 TF：from utils import tu_ch5 as TF
慣例同書：楔積是 shuffle 和（行列式慣例，無階乘因子）、d 的全域公式無 ½、ι 塞第一格。

符號形式（一個形式是 dict {遞增指標 tuple: sympy 式}，座標是 sympy 符號的 list；0 是 x，1 是 y…）
    x, y, z、XY、XYZ                  預設座標
    fn(f)、dx(i)、add(a, b, cb)、scale(f, a)、clean(a)、same(a, b)
    wedge(a, b)、d(a, xs)、iota(X, a)  楔積、外微分、內積（X 是係數 list）
    lie(X, a, xs)                     Cartan 公式 dι_X + ι_X d（Lie 導數）
    pull(a, F, ys, us)                沿 F:us → ys 的拉回（F 是式子的 list）
    vf(X, f, xs)、bracket(X, Y, xs)   Xf、[X, Y]
    ev(a, vecs)                       k-形式在 k 個向量（場）上的值
    at(a, xs, p)                      係數在 p 點的值：dict {指標: float}
    tex(a, names)                     形式 → LaTeX 字串
§17 1-形式
    omega0、tau0                      ω₀ = −y dx + x dy；τ₀ = ω₀/(x²+y²)（局部的 dθ）
    circle_table(t)                   E160 一列：dx(T)、dy(T)、df(T)、df(N)、ω₀(T)、ω₀(N)
    line_integral(P, Q, c, a, b)      ∫_c P dx + Q dy（c(t) 用數值微分，scipy quad）
    winding(c, a, b)                  ∫_c τ₀
§18 k-形式
    area_ratio(F, p, h)               小方格的像面積（有號）/ 原面積 → det J
    stereo_inv(u, v)                  北極投影的反映射；sphere_coeff(u, v) = 4/(1+ρ)²（E172）
    psi(s)                            e^{−1/s}（s>0）、0（s≤0）
§20 Lie 導數
    rot(t, p)、dil(t, p)、nl(t, p)    流：旋轉 x∂y − y∂x、伸縮 x∂x、(x²∂x + y∂y)
    pushback(flow, Y, p, t)           φ_{−t*} Y_{φ_t(p)}（數值微分）；lie_quotient 差商
    fig201(flow, Y, p, ts)            Fig. 20.1 的差商序列 → [X, Y]_p
    true_jac(t)、book_jac(t)          E191：x²∂x 的 (1−t)²、書 (20.6) 印的 (1+t)⁻²
    pendulum(T, q0, p0)               單擺的流與 Dφ_T（E196）
    global_lie(X, Ys, a, xs, p)       Thm 20.12（k=2）的三項（E198）
    global_d1(a, X, Y, xs, p)         Prop 20.13：Xω(Y)、Yω(X)、ω([X,Y])、dω(X,Y)
    global_d2(a, Ys, xs, p)           Thm 20.14（k=2）的六項與 dω(Y0, Y1, Y2)（E200）
    homotopy(a, xs)                   徑向同倫算子 h（E201）：dh + hd = id
    screen_numbers()                  畫面上出現的數字
檔尾自我測試：python utils/tu_ch5.py（在 codes\ 裡）。
"""
import math
import sys

import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp

x, y, z = sp.symbols("x y z", real=True)
XY = [x, y]
XYZ = [x, y, z]


def clean(a):
    out = {}
    for k, v in a.items():
        v = sp.simplify(v)
        if v != 0:
            out[k] = v
    return out


def _sign(seq):
    seq = list(seq)
    s = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def add(a, b, cb=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + cb * sp.sympify(v)
    return clean(out)


def scale(f, a):
    return clean({k: f * v for k, v in a.items()})


def fn(f):
    return clean({(): sp.sympify(f)})


def dx(i):
    return {(i,): sp.Integer(1)}


def wedge(a, b):
    out = {}
    for I, u in a.items():
        for J, v in b.items():
            if set(I) & set(J):
                continue
            K = I + J
            K2 = tuple(sorted(K))
            out[K2] = out.get(K2, 0) + _sign(K) * u * v
    return clean(out)


def d(a, xs=XYZ):
    out = {}
    for I, u in a.items():
        for j, s in enumerate(xs):
            if j in I:
                continue
            K = (j,) + I
            K2 = tuple(sorted(K))
            out[K2] = out.get(K2, 0) + _sign(K) * sp.diff(u, s)
    return clean(out)


def iota(X, a):
    out = {}
    for I, u in a.items():
        for pos, i in enumerate(I):
            J = I[:pos] + I[pos + 1:]
            out[J] = out.get(J, 0) + (-1) ** pos * X[i] * u
    return clean(out)


def lie(X, a, xs=XYZ):
    return add(d(iota(X, a), xs), iota(X, d(a, xs)))


def vf(X, f, xs=XYZ):
    return sp.simplify(sum(X[i] * sp.diff(f, xs[i]) for i in range(len(xs))))


def bracket(X, Y, xs=XYZ):
    return [sp.simplify(sum(X[k] * sp.diff(Y[i], xs[k]) - Y[k] * sp.diff(X[i], xs[k]) for k in range(len(xs))))
            for i in range(len(xs))]


def ev(a, vecs):
    k = len(vecs)
    tot = 0
    for I, u in a.items():
        M = sp.Matrix([[v[i] for v in vecs] for i in I])
        tot += u * (M.det() if k else 1)
    return sp.simplify(tot)


def pull(a, F, ys, us):
    sub = dict(zip(ys, F))
    res = {}
    for I, u in a.items():
        term = fn(sp.sympify(u).subs(sub, simultaneous=True))
        for i in I:
            term = wedge(term, d(fn(F[i]), us))
        res = add(res, term)
    return clean(res)


def same(a, b):
    return add(a, b, -1) == {}


def at(a, xs, p):
    sub = dict(zip(xs, p))
    return {k: float(sp.sympify(v).subs(sub)) for k, v in a.items()}


def tex(a, names=("x", "y", "z")):
    if not a:
        return "0"
    parts = []
    for I, u in sorted(a.items()):
        base = r"\wedge ".join(f"d{names[i]}" for i in I)
        parts.append(rf"\left({sp.latex(u)}\right){base}" if I else sp.latex(u))
    return "+".join(parts)


def _form(data):
    return clean({k: sp.sympify(v) for k, v in data.items()})


omega0 = _form({(0,): -y, (1,): x})
tau0 = _form({(0,): -y / (x**2 + y**2), (1,): x / (x**2 + y**2)})


def circle_table(t):
    c, s = math.cos(t), math.sin(t)
    T, N = (-s, c), (c, s)
    df = lambda v: 2 * c * v[0] + 2 * s * v[1]
    w0 = lambda v: -s * v[0] + c * v[1]
    return dict(p=(c, s), dxT=T[0], dyT=T[1], dfT=df(T), dfN=df(N), w0T=w0(T), w0N=w0(N))


def line_integral(P, Q, c, a, b, h=1e-6):
    def f(t):
        px, py = c(t)
        qx, qy = c(t + h), c(t - h)
        return P(px, py) * (qx[0] - qy[0]) / (2 * h) + Q(px, py) * (qx[1] - qy[1]) / (2 * h)
    return quad(f, a, b, limit=400, points=None)[0]


def winding(c, a=0.0, b=2 * math.pi):
    return line_integral(lambda u, v: -v / (u * u + v * v), lambda u, v: u / (u * u + v * v), c, a, b)


def area_ratio(F, p, h=1e-4):
    a, b = np.asarray(p, float)
    pts = [np.asarray(F(a + i * h, b + j * h), float) for i, j in ((0, 0), (1, 0), (1, 1), (0, 1))]
    s = sum(pts[i][0] * pts[(i + 1) % 4][1] - pts[(i + 1) % 4][0] * pts[i][1] for i in range(4)) / 2
    return s / h**2


def stereo_inv(u, v):
    r = u * u + v * v
    return np.array([2 * u, 2 * v, r - 1]) / (1 + r)


def sphere_coeff(u, v):
    return 4 / (1 + u * u + v * v) ** 2


def psi(s):
    return math.exp(-1 / s) if s > 0 else 0.0


def rot(t, p):
    c, s = math.cos(t), math.sin(t)
    return np.array([c * p[0] - s * p[1], s * p[0] + c * p[1]])


def dil(t, p):
    return np.array([math.exp(t) * p[0], p[1]])


def nl(t, p):
    return np.array([p[0] / (1 - t * p[0]), math.exp(t) * p[1]])


def pushback(flow, Y, p, t, h=1e-6):
    q = flow(t, p)
    Yq = np.asarray(Y(q), float)
    J = np.zeros((2, 2))
    for j in range(2):
        e = np.zeros(2)
        e[j] = h
        J[:, j] = (flow(-t, q + e) - flow(-t, q - e)) / (2 * h)
    return J @ Yq


def lie_quotient(flow, Y, p, t):
    return (pushback(flow, Y, p, t) - np.asarray(Y(p), float)) / t


def fig201(flow, Y, p, ts=(1.0, 0.5, 0.1, 0.01)):
    return [lie_quotient(flow, Y, p, t) for t in ts]


def true_jac(t):
    return (1 - t) ** 2


def book_jac(t):
    return (1 + t) ** -2


def pendulum(T, q0=1.0, p0=0.5):
    def rhs(_, u):
        q, p, a, b, c, e = u
        return [p, -math.sin(q), c, e, -math.cos(q) * a, -math.cos(q) * b]
    s = solve_ivp(rhs, (0, T), [q0, p0, 1, 0, 0, 1], rtol=1e-11, atol=1e-12)
    u = s.y[:, -1]
    return u[:2], np.array([[u[2], u[3]], [u[4], u[5]]])


def energy(q, p):
    return 0.5 * p * p + 1 - math.cos(q)


def _num(e, xs, p):
    return float(sp.sympify(e).subs(dict(zip(xs, p))))


def global_lie(X, Ys, a, xs, p):
    Y1, Y2 = Ys
    total = _num(vf(X, ev(a, [Y1, Y2]), xs), xs, p)
    t1 = _num(ev(lie(X, a, xs), [Y1, Y2]), xs, p)
    t2 = _num(ev(a, [bracket(X, Y1, xs), Y2]), xs, p)
    t3 = _num(ev(a, [Y1, bracket(X, Y2, xs)]), xs, p)
    return total, t1, t2, t3


def global_d1(a, X, Y, xs, p):
    return (_num(vf(X, ev(a, [Y]), xs), xs, p), _num(vf(Y, ev(a, [X]), xs), xs, p),
            _num(ev(a, [bracket(X, Y, xs)]), xs, p), _num(ev(d(a, xs), [X, Y]), xs, p))


def global_d2(a, Ys, xs, p):
    Y0, Y1, Y2 = Ys
    terms = [_num(vf(Y0, ev(a, [Y1, Y2]), xs), xs, p),
             -_num(vf(Y1, ev(a, [Y0, Y2]), xs), xs, p),
             _num(vf(Y2, ev(a, [Y0, Y1]), xs), xs, p),
             -_num(ev(a, [bracket(Y0, Y1, xs), Y2]), xs, p),
             _num(ev(a, [bracket(Y0, Y2, xs), Y1]), xs, p),
             -_num(ev(a, [bracket(Y1, Y2, xs), Y0]), xs, p)]
    return terms, _num(ev(d(a, xs), [Y0, Y1, Y2]), xs, p)


def homotopy(a, xs):
    s = sp.Symbol("s", positive=True)
    out = {}
    for I, u in a.items():
        k = len(I)
        one = {I: sp.sympify(u).subs({v: s * v for v in xs}, simultaneous=True)}
        for J, w in iota(list(xs), one).items():
            out[J] = out.get(J, 0) + sp.integrate(sp.expand(s ** (k - 1) * w), (s, 0, 1))
    return clean(out)


def screen_numbers():
    return dict(
        winding=[winding(lambda t: (math.cos(t), math.sin(t))) / (2 * math.pi),
                 winding(lambda t: (2 + math.cos(t), math.sin(t))) / (2 * math.pi),
                 winding(lambda t: (math.cos(2 * t), math.sin(2 * t))) / (2 * math.pi),
                 winding(lambda t: (2 * math.cos(t), -math.sin(t))) / (2 * math.pi)],
    )


def check():
    # 形式運算：對照讀本
    w = _form({(0,): x * y, (1,): y * z, (2,): z * x})
    assert same(d(w), _form({(0, 1): -x, (0, 2): z, (1, 2): -y}))                      # E177
    assert d(d(w)) == {}
    A, B = _form({(0,): y}), _form({(1,): z})
    assert same(d(wedge(A, B)), add(wedge(d(A), B), wedge(A, d(B)), -1))               # E178
    assert same(d(omega0, XY), _form({(0, 1): 2})) and d(tau0, XY) == {}
    # 拉回：極座標 dx∧dy = r dr∧dθ；E180；E158
    r, th, u, v = sp.symbols("r theta u v", positive=True)
    F = [r * sp.cos(th), r * sp.sin(th)]
    assert same(pull(_form({(0, 1): 1}), F, XY, [r, th]), _form({(0, 1): r}))
    g = fn(x**2 - y**2)
    assert same(pull(d(g, XY), F, XY, [r, th]), d(pull(g, F, XY, [r, th]), [r, th]))
    G = [u**2 - v**2, 2 * u * v]
    w = _form({(1,): x})
    assert same(d(pull(w, G, XY, [u, v]), [u, v]), pull(d(w, XY), G, XY, [u, v]))
    assert same(d(pull(w, G, XY, [u, v]), [u, v]), _form({(0, 1): 4 * u**2 + 4 * v**2}))
    # E157：(F^*ω)(v) = ω(F_* v) = 15
    a = pull(_form({(1,): x + y}), [u**2, u * v], XY, [u, v])
    assert at(a, [u, v], (1, 2)) == {(0,): 6.0, (1,): 3.0}
    # E159、E160：圓上的表
    for t in (0, math.pi / 6, math.pi / 2, math.pi):
        c = circle_table(t)
        assert abs(c["dfT"]) < 1e-12 and abs(c["dfN"] - 2) < 1e-12 and abs(c["w0T"] - 1) < 1e-12 and abs(c["w0N"]) < 1e-12
    # E163、E164：積分
    sn = screen_numbers()
    assert np.allclose(sn["winding"], [1, 0, 2, -1], atol=1e-6)
    P, Q = (lambda a, b: b), (lambda a, b: 0.0)
    pts = [line_integral(P, Q, c, 0, 1) for c in (lambda t: (t, t), lambda t: (t, 0.0), lambda t: (t, t * t), lambda t: (t * t, t))]
    assert np.allclose(pts, [1 / 2, 0, 1 / 3, 2 / 3], atol=1e-8)
    # E166、E167、E168
    w = _form({(0,): y, (1,): -z})
    t = _form({(1, 2): x, (0, 2): -1})
    assert same(wedge(w, t), _form({(0, 1, 2): x * y - z}))
    assert at(wedge(d(fn(x * y)), d(fn(y * z))), XYZ, (1, 2, 3)) == {(0, 1): 6.0, (0, 2): 4.0, (1, 2): 2.0}
    assert abs(area_ratio(lambda a, b: (a * a - b * b, 2 * a * b), (1, 2)) - 20) < 1e-2
    assert abs(area_ratio(lambda a, b: (b, a), (1, 2)) + 1) < 1e-6
    # E172：南北兩張圖係數一致（面積比）
    uu, vv = 0.7, -0.4
    tan = lambda f, e: (f(uu + e[0] * 1e-6, vv + e[1] * 1e-6) - f(uu - e[0] * 1e-6, vv - e[1] * 1e-6)) / 2e-6
    a1, a2 = tan(stereo_inv, (1, 0)), tan(stereo_inv, (0, 1))
    assert abs(np.linalg.det(np.array([stereo_inv(uu, vv), a1, a2])) + sphere_coeff(uu, vv)) < 1e-6
    # E179：curl、div、d²
    Fv = [y * z, x**2, x * y * z]
    assert same(d(_form({(0,): Fv[0], (1,): Fv[1], (2,): Fv[2]})), _form({(1, 2): x * z, (0, 2): -(y - y * z), (0, 1): 2 * x - z}))
    assert same(d(_form({(1, 2): Fv[0], (0, 2): -Fv[1], (0, 1): Fv[2]})), _form({(0, 1, 2): x * y}))
    # E187：Faraday 的平面波
    tt = sp.Symbol("t", real=True)
    co = [x, y, z, tt]
    Fw = _form({(1, 3): sp.sin(x - tt), (0, 1): sp.sin(x - tt)})
    assert d(Fw, co) == {}
    assert d(_form({(1, 3): sp.sin(x - tt), (0, 1): -sp.sin(x - tt)}), co) != {}
    # E190：差商 → 括號
    Y = lambda q: (q[1] ** 2, q[0] * q[1])
    assert np.allclose(lie_quotient(rot, Y, np.array([1.0, 2.0]), 1e-3), (6, -7), atol=1e-2)
    assert np.allclose(lie_quotient(dil, lambda q: (1.0, 0.0), np.array([1.0, 2.0]), 0.1), (-0.9516, 0), atol=1e-4)
    # E191：(20.6) 的引數
    fl = lambda s, q: np.array([q[0] / (1 - s * q[0]), q[1]])
    assert abs(pushback(fl, lambda q: (1.0, 0.0), np.array([1.0, 0.0]), 0.2)[0] - true_jac(0.2)) < 1e-7
    assert abs(true_jac(0.2) - 0.64) < 1e-12 and abs(book_jac(0.2) - 0.694444) < 1e-5
    # E192、E193：Cartan vs 流
    Xr, Xd = [-y, x], [x, 0]
    assert same(lie(Xr, dx(0), XY), _form({(1,): -1})) and same(lie(Xr, dx(1), XY), _form({(0,): 1}))
    assert lie(Xr, _form({(0, 1): 1}), XY) == {} and lie(Xr, omega0, XY) == {}
    assert same(lie(Xd, _form({(0,): x}), XY), _form({(0,): 2 * x}))
    # E195
    X = [x**2, y]
    w = _form({(0,): x * y, (1,): x})
    assert at(lie(X, w, XY), XY, (1, 2)) == {(0,): 8.0, (1,): 2.0}
    assert at(lie(X, w, XY), XY, (2, 1)) == {(0,): 14.0, (1,): 6.0}                     # 兩項都非零的點（畫面用）
    assert at(d(iota(X, w), XY), XY, (2, 1)) == {(0,): 13.0, (1,): 10.0}
    assert at(iota(X, d(w, XY)), XY, (2, 1)) == {(0,): 1.0, (1,): -4.0}
    assert at(lie(X, _form({(0, 1): x * y}), XY), XY, (1, 2)) == {(0, 1): 10.0}
    # 中心差商對 E195：dx 係數 8.0035（h = 0.01）；φ_t^* ω = xy e^t/(1−tx)³ dx + ...
    cf = lambda t: 2 * math.exp(t) / (1 - t) ** 3
    assert abs((cf(0.01) - cf(-0.01)) / 0.02 - 8.0035) < 5e-5
    # E196：單擺
    u1, D1 = pendulum(1.0)
    assert np.allclose(u1, (1.0563, -0.3920), atol=5e-5) and abs(np.linalg.det(D1) - 1) < 1e-7
    assert abs(energy(*u1) - 0.5847) < 5e-5
    # E198、E200
    Xg, Y1, Y2 = [y, x * z, 1], [z, 0, x], [1, y, 0]
    w = _form({(0, 1): x * y, (1, 2): z})
    assert global_lie(Xg, (Y1, Y2), w, XYZ, (1, 2, 3)) == (41.0, 29.0, 12.0, 0.0)
    w = _form({(0,): x * y, (1,): x**2 + y})
    assert global_d1(w, [y, 1], [x, x * y], XY, (1, 2)) == (34.0, 16.0, 15.0, 3.0)
    w = _form({(0, 1): x * z, (0, 2): x, (1, 2): y**2})
    terms, val = global_d2(w, ([y, 1, 0], [0, z, x], [x, 0, y]), XYZ, (1, 2, 3))
    assert terms == [-6.0, -47.0, 50.0, 8.0, 8.0, 0.0] and val == 13.0
    # E201：dh + hd = id
    w = _form({(0,): 2 * x + y, (1,): x + 3 * y**2})
    assert same(d(homotopy(w, XY), XY), w)
    w = _form({(0,): y})
    assert same(add(d(homotopy(w, XY), XY), homotopy(d(w, XY), XY)), w)
    c = _form({(1, 2): x, (0, 2): -y, (0, 1): -2 * z})
    assert d(c) == {} and same(d(homotopy(c, XYZ)), c)
    return True


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("tu_ch5：§17–§20 的數學全部驗證通過")
