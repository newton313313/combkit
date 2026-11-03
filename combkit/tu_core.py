# 由 combkit/tools/sync_from_tu_manifolds.py 從 tu_manifolds 專案的 codes/utils/tu_core.py 複製；請改 tu_manifolds 那份再同步。
r"""
tu_core.py —— Tu《An Introduction to Manifolds》第 1、2 章（§1–§7）用到的數學（純 Python，不 import manim）

（相對路徑以 C:\mypython\manim\projects\tu_manifolds\codes\ 為基準。）場景裡記作 TU：from utils import tu_core as TU

§1 光滑函數
    flat(x)                       f(x) = e^{-1/x}（x > 0）、0（x ≤ 0）：C^∞ 但在 0 不解析〔書 Example 1.3〕
    flat_poly(k)                  f^{(k)}(x) = p_k(1/x)·e^{-1/x} 的多項式 p_k（係數由低到高，int）
    flat_deriv(x, k)              f^{(k)}(x)；x ≤ 0 時 0
    smooth_step(x, a, b)          0（x ≤ a）→ 1（x ≥ b）的 C^∞ 階梯；bump(x, a, b, c, d) 在 [b, c] 為 1、[a, d] 外為 0
    cbrt_examples()               x^{1/3} 是 C^0 不是 C^1；g(x)=∫_0^x t^{1/3}dt = (3/4)x^{4/3} 是 C^1 不是 C^2〔Example 1.2〕
    taylor_g(f_grad, p, x, n=400) Lemma 1.4（含餘項的 Taylor）：g_i(x) = ∫_0^1 ∂f/∂x_i(p + t(x−p)) dt（Gauss–Legendre）
§2 切向量與導數子
    directional(grad, p, v)       D_v f(p) = Σ v^i ∂f/∂x^i(p)
    apply_field(coeffs, f, vars)  向量場 X = Σ a^i ∂/∂x^i 作用在 sympy 運算式 f 上
§3 多重線性代數
    sign(perm)、inversions(perm)、cycles(perm)    置換用 0 起算的 tuple 表示：perm[i] = σ(i)
    Tensor（k 階張量 = numpy 陣列，形狀 (n,)*k）：tensor(f, n, k)、evaluate(T, *vectors)、tensor_product(T, S)
    sym_op(T)、alt_op(T)          S f、A f（Tu 的定義：Σ_σ (sgn σ) σf，沒有除以 k!）
    wedge(T, S)                   f∧g = A(f⊗g)/(k! l!)；wedge_shuffle(T, S) 用 (k,l)-洗牌公式算，兩者要相等
    covector_basis(n, I)          e^I = e^{i_1}∧…∧e^{i_k}（I 是 0 起算的遞增 tuple）；dual_coords(T)：A_k 的 e^I 座標
    alt_dim(n, k)                 dim A_k(V) = C(n, k)
§4 ℝⁿ 上的微分形式（sympy）
    Form：{遞增的指標 tuple: sympy 運算式}，用 form(dict, n)；wedge_forms、d、form_str
    grad / curl / div 與 d 的對應：vec_to_1form、vec_to_2form、check_vector_calculus()
§5–§7 流形
    circle_angle_charts()         S¹ 的兩張角度座標卡與轉移函數（差 0 或 2π）〔Example 5.7〕
    circle_graph_charts()         S¹ 的四張「投影到軸」座標卡〔Example 5.16〕；coord_test_627(x, y) = 2x〔Corollary 6.27 後的例子〕
    sphere_hemisphere_charts(n)   S^n 的 2(n+1) 張半球座標卡；transition(i, j, u)
    stereo_N(x)、stereo_S(x)、stereo_inv_N(u)、stereo_transition(u) = u/|u|²
    jacobian(f, u, h=1e-6)        數值 Jacobian（中央差分）
    rp_chart(i, x)、rp_chart_inv(i, u, n)、rp_transition(i, j, u)  ℝPⁿ 的標準座標卡〔§7.7〕
    rp_cover_check(x)             齊次座標 x 落在哪些 U_i

screen_numbers() 回傳畫面上會用到的主要數字（dict）。檔尾自我測試：python utils/tu_core.py（在 codes\ 裡）。
"""
import itertools
import math
import sys
from fractions import Fraction

import numpy as np
import sympy as sp


# ============================================================================= §1 光滑函數
def flat(x):
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    m = x > 0
    out[m] = np.exp(-1.0 / x[m])
    return out if out.shape else float(out)


def flat_poly(k):
    """f^{(k)}(x) = p_k(t) e^{-t}，t = 1/x。遞迴：p_{k+1}(t) = t²(p_k(t) − p_k'(t))。回傳係數 list（t^0 起）。"""
    p = [1]
    for _ in range(k):
        dp = [i * p[i] for i in range(1, len(p))] + [0]
        q = [a - b for a, b in zip(p, dp)]
        p = [0, 0] + q
        while len(p) > 1 and p[-1] == 0:
            p.pop()
    return p


def flat_deriv(x, k):
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    m = x > 0
    t = 1.0 / x[m]
    coeffs = flat_poly(k)
    out[m] = sum(c * t ** i for i, c in enumerate(coeffs)) * np.exp(-t)
    return out if out.shape else float(out)


def smooth_step(x, a=0.0, b=1.0):
    """C^∞ 階梯：f(s)/(f(s)+f(1−s))，s = (x−a)/(b−a)；這是 Tu §13 的 bump 函數做法的一維版本。"""
    s = (np.asarray(x, dtype=float) - a) / (b - a)
    fa, fb = flat(s), flat(1 - s)
    return fa / (fa + fb)


def bump(x, a, b, c, d):
    return smooth_step(x, a, b) * (1 - smooth_step(x, c, d))


def cbrt_examples():
    """x^{1/3}：在 0 的差商 h^{1/3}/h = h^{-2/3} → ∞；g = (3/4)x^{4/3}，g' = x^{1/3} 連續、g'' = (1/3)x^{-2/3} 在 0 爆掉。"""
    hs = [1e-1, 1e-2, 1e-3]
    return {
        "dq_f": [np.cbrt(h) / h for h in hs],            # 21.54、464.2、10000
        "g_at_8": 0.75 * 8 ** (4 / 3),                   # 12
        "dg_at_8": np.cbrt(8.0),                         # 2
        "d2g_at": [(1 / 3) * h ** (-2 / 3) for h in hs],
    }


_GL_X, _GL_W = np.polynomial.legendre.leggauss(40)


def taylor_g(f_grad, p, x):
    """Lemma 1.4：g_i(x) = ∫_0^1 ∂_i f(p + t(x − p)) dt；f_grad(pt) 回傳梯度（長度 n 的 array）。40 點 Gauss–Legendre。"""
    p, x = np.asarray(p, float), np.asarray(x, float)
    ts, ws = 0.5 * (_GL_X + 1), 0.5 * _GL_W
    return sum(w * np.asarray(f_grad(p + t * (x - p)), float) for t, w in zip(ts, ws))


# ============================================================================= §2 切向量與導數子
def directional(grad, p, v):
    return float(np.dot(np.asarray(grad(np.asarray(p, float)), float), np.asarray(v, float)))


def apply_field(coeffs, f, variables):
    """X = Σ a^i ∂/∂x^i；coeffs 是 sympy 運算式的 list。回傳化簡後的 Xf。"""
    return sp.simplify(sum(a * sp.diff(f, x) for a, x in zip(coeffs, variables)))


# ============================================================================= §3 多重線性代數
def sign(perm):
    return -1 if inversions(perm) % 2 else 1


def inversions(perm):
    return sum(1 for i in range(len(perm)) for j in range(i + 1, len(perm)) if perm[i] > perm[j])


def cycles(perm):
    """不含不動點的循環分解（1 起算，方便上畫面）：(0,2,1,3)→[(2,3)]。"""
    seen, out = set(), []
    for s in range(len(perm)):
        if s in seen or perm[s] == s:
            seen.add(s)
            continue
        c, j = [], s
        while j not in seen:
            seen.add(j)
            c.append(j + 1)
            j = perm[j]
        out.append(tuple(c))
    return out


def tensor(f, n, k):
    """把 k 個 ℝⁿ 向量的多重線性函數 f(e_{i1},…,e_{ik}) 存成陣列。"""
    T = np.zeros((n,) * k)
    eye = np.eye(n)
    for idx in itertools.product(range(n), repeat=k):
        T[idx] = f(*[eye[i] for i in idx])
    return T


def evaluate(T, *vectors):
    out = T
    for v in vectors:
        out = np.tensordot(out, np.asarray(v, float), axes=([0], [0]))
    return float(out)


def tensor_product(T, S):
    return np.multiply.outer(T, S)


def _act(T, perm):
    """(σf)(v_1,…,v_k) = f(v_{σ(1)},…,v_{σ(k)})：陣列的軸要用 σ 的反置換重排。"""
    inv = np.argsort(perm)
    return np.transpose(T, axes=inv)


def sym_op(T):
    k = T.ndim
    return sum(_act(T, p) for p in itertools.permutations(range(k)))


def alt_op(T):
    k = T.ndim
    return sum(sign(p) * _act(T, p) for p in itertools.permutations(range(k)))


def wedge(T, S):
    k, l = T.ndim, S.ndim
    return alt_op(tensor_product(T, S)) / (math.factorial(k) * math.factorial(l))


def shuffles(k, l):
    """(k,l)-洗牌：σ(0)<…<σ(k−1) 且 σ(k)<…<σ(k+l−1)；共 C(k+l, k) 個。"""
    out = []
    for first in itertools.combinations(range(k + l), k):
        rest = tuple(i for i in range(k + l) if i not in first)
        out.append(first + rest)
    return out


def wedge_shuffle(T, S):
    """(f∧g)(v) = Σ_{(k,l)-洗牌 σ} sgn σ · f(v_{σ(1..k)}) g(v_{σ(k+1..k+l)})〔(3.6)〕。"""
    k, l = T.ndim, S.ndim
    TS = tensor_product(T, S)
    return sum(sign(p) * _act(TS, p) for p in shuffles(k, l))


def covector_basis(n, I):
    out = np.eye(n)[I[0]]
    for i in I[1:]:
        out = wedge(out, np.eye(n)[i])
    return out


def dual_coords(T):
    """A_k(V) 的元素在基底 e^I 下的座標：c_I = T(e_{i1},…,e_{ik})〔命題 3.29 的證明〕。"""
    n, k = T.shape[0], T.ndim
    return {I: float(T[I]) for I in itertools.combinations(range(n), k) if abs(T[I]) > 1e-12}


def alt_dim(n, k):
    return math.comb(n, k)


# ============================================================================= §4 ℝⁿ 上的微分形式
X, Y, Z = sp.symbols("x y z", real=True)
XYZ = (X, Y, Z)


def form(data, n=3):
    """data：{遞增指標 tuple（0 起算）: 運算式}；指標不遞增也行，會依置換號誌整理。"""
    out = {}
    for I, c in data.items():
        if len(set(I)) < len(I):
            continue
        perm = tuple(sorted(range(len(I)), key=lambda j: I[j]))
        key = tuple(sorted(I))
        s = sign(perm)
        out[key] = sp.simplify(out.get(key, 0) + s * sp.sympify(c))
    return {I: c for I, c in out.items() if c != 0}


def wedge_forms(a, b):
    return form({I + J: ca * cb for I, ca in a.items() for J, cb in b.items()})


def d(a, variables=XYZ):
    return form({(i,) + I: sp.diff(c, variables[i]) for I, c in a.items() for i in range(len(variables))})


def form_str(a, names=("x", "y", "z")):
    if not a:
        return "0"
    parts = []
    for I in sorted(a, key=lambda t: (len(t), t)):
        basis = r"\wedge ".join("d" + names[i] for i in I)
        parts.append(f"({sp.latex(a[I])})\\,{basis}" if I else sp.latex(a[I]))
    return " + ".join(parts)


def vec_to_1form(P, Q, R):
    return form({(0,): P, (1,): Q, (2,): R})


def vec_to_2form(P, Q, R):
    """(P,Q,R) ↔ P dy∧dz + Q dz∧dx + R dx∧dy（Tu §4.6 的對應）。"""
    return form({(1, 2): P, (2, 0): Q, (0, 1): R})


def grad(f):
    return [sp.diff(f, v) for v in XYZ]


def curl(P, Q, R):
    return [sp.diff(R, Y) - sp.diff(Q, Z), sp.diff(P, Z) - sp.diff(R, X), sp.diff(Q, X) - sp.diff(P, Y)]


def div(P, Q, R):
    return sp.diff(P, X) + sp.diff(Q, Y) + sp.diff(R, Z)


def check_vector_calculus(f, F):
    """df ↔ grad f；d(F 的 1-形式) ↔ curl F 的 2-形式；d(F 的 2-形式) ↔ (div F) dx∧dy∧dz。"""
    assert form_equal(d(form({(): f})), vec_to_1form(*grad(f)))
    assert form_equal(d(vec_to_1form(*F)), vec_to_2form(*curl(*F)))
    assert form_equal(d(vec_to_2form(*F)), form({(0, 1, 2): div(*F)}))
    return True


def form_equal(a, b):
    keys = set(a) | set(b)
    return all(sp.simplify(a.get(k, 0) - b.get(k, 0)) == 0 for k in keys)


# ============================================================================= §5–§7 流形
def circle_angle_charts():
    """書的 Example 5.7：U_1 = {e^{it} : −π < t < π}、φ_1(e^{it}) = t；U_2 = {e^{it} : 0 < t < 2π}、φ_2(e^{it}) = t。
    交集 A ∐ B（A 下半圓、B 上半圓）；φ_2 ∘ φ_1^{-1}(t) = t + 2π（t ∈ (−π, 0)）、t（t ∈ (0, π)）。"""
    def phi1(p):
        return math.atan2(p[1], p[0])

    def phi2(p):
        t = math.atan2(p[1], p[0])
        return t if t > 0 else t + 2 * math.pi

    def transition(t1):                    # φ_2 ∘ φ_1^{-1}
        return t1 + 2 * math.pi if t1 < 0 else t1
    return phi1, phi2, transition


def circle_graph_charts():
    """Example 5.16：上、下、右、左半圓 U_1..U_4，φ_1 = φ_2 = x、φ_3 = φ_4 = y。
    回傳 dict：(α, β) → φ_β ∘ φ_α^{-1}（只列書上的兩個：U_1∩U_3 是 x ↦ √(1−x²)，U_2∩U_4 是 x ↦ −√(1−x²)）。"""
    return {(1, 3): lambda x: math.sqrt(1 - x * x), (2, 4): lambda x: -math.sqrt(1 - x * x)}


def coord_test_627(x, y):
    """Corollary 6.27 後的例子：F = (x² + y² − 1, y) 的 Jacobian 行列式 = 2x；x ≠ 0 處可當座標。"""
    return float(np.linalg.det(np.array([[2 * x, 2 * y], [0.0, 1.0]])))


def sphere_hemisphere_charts(n=2):
    """S^n ⊂ ℝ^{n+1} 的半球座標卡 U_i^± = {±x_i > 0}，φ 把第 i 座標拿掉。chart k = (i, s)。"""
    def phi(i, x):
        return np.delete(np.asarray(x, float), i)

    def phi_inv(i, s, u):
        u = np.asarray(u, float)
        return np.insert(u, i, s * math.sqrt(max(0.0, 1 - float(u @ u))))

    def transition(i, s, j, t, u):         # φ_{j,t} ∘ φ_{i,s}^{-1}
        x = phi_inv(i, s, u)
        assert t * x[j] > 0, "不在交集裡"
        return phi(j, x)
    return phi, phi_inv, transition


def stereo_N(x):
    """從北極 (0,…,0,1) 投影到 x_{n+1} = 0：u = x'/(1 − x_{n+1})。"""
    x = np.asarray(x, float)
    return x[:-1] / (1 - x[-1])


def stereo_S(x):
    x = np.asarray(x, float)
    return x[:-1] / (1 + x[-1])


def stereo_inv_N(u):
    u = np.asarray(u, float)
    r2 = float(u @ u)
    return np.append(2 * u, r2 - 1) / (r2 + 1)


def stereo_transition(u):
    """σ_S ∘ σ_N^{-1}(u) = u/|u|²（u ≠ 0）。"""
    u = np.asarray(u, float)
    return u / float(u @ u)


def jacobian(f, u, h=1e-6):
    u = np.asarray(u, float)
    cols = []
    for i in range(len(u)):
        e = np.zeros_like(u)
        e[i] = h
        cols.append((np.asarray(f(u + e), float) - np.asarray(f(u - e), float)) / (2 * h))
    return np.array(cols).T


def rp_chart(i, x):
    """U_i = {[a_0:…:a_n] : a_i ≠ 0}，φ_i([a]) = (a_0/a_i, …, \hat{a_i/a_i}, …, a_n/a_i)。"""
    x = np.asarray(x, float)
    assert abs(x[i]) > 1e-12
    return np.delete(x / x[i], i)


def rp_chart_inv(i, u, n=None):
    u = np.asarray(u, float)
    return np.insert(u, i, 1.0)


def rp_transition(i, j, u):
    """φ_j ∘ φ_i^{-1}：在 φ_i(U_i ∩ U_j) = {u : 第 j 個齊次座標 ≠ 0} 上。"""
    return rp_chart(j, rp_chart_inv(i, u))


def rp_cover_check(x):
    return [i for i, a in enumerate(x) if abs(a) > 1e-12]


# ============================================================================= 畫面數字
def screen_numbers():
    S = {}
    S["flat_poly"] = {k: flat_poly(k) for k in range(5)}                # p_1 = t²、p_2 = t⁴ − 2t³ …
    S["flat_at"] = {x: flat(x) for x in (0.1, 0.5, 1.0, 2.0)}
    S["cbrt"] = cbrt_examples()
    # Lemma 1.4 的例子：f(x, y) = x²y + y³，p = (1, 1)，x = (2, 3)
    S["taylor_g"] = taylor_g(lambda q: np.array([2 * q[0] * q[1], q[0] ** 2 + 3 * q[1] ** 2]), (1, 1), (2, 3))
    # 方向導數：f = x²y，p = (1, 2)，v = (3, −1)：D_v f = 2xy·3 + x²·(−1) = 12 − 1 = 11
    S["dir"] = directional(lambda q: np.array([2 * q[0] * q[1], q[0] ** 2]), (1, 2), (3, -1))
    S["perm_sign"] = {p: sign(p) for p in [(1, 0, 2), (1, 2, 0), (2, 1, 0), (1, 0, 3, 2)]}
    v, w = np.array([3.0, 1.0]), np.array([1.0, 2.0])
    S["det_vw"] = float(np.linalg.det(np.array([v, w]).T))              # 5
    S["e12_vw"] = evaluate(covector_basis(2, (0, 1)), v, w)            # 5
    S["alt_dims_4"] = [alt_dim(4, k) for k in range(5)]                 # 1 4 6 4 1
    S["stereo"] = {"u": (0.5, 0.0), "x": tuple(stereo_inv_N((0.5, 0.0))), "uS": tuple(stereo_transition((0.5, 0.0)))}
    S["rp2"] = {"x": (2.0, 1.0, 4.0), "phi0": tuple(rp_chart(0, (2.0, 1.0, 4.0))), "phi2": tuple(rp_chart(2, (2.0, 1.0, 4.0)))}
    return S


# ============================================================================= 自我測試
def check():
    # §1：p_k 與 sympy 的導數一致；在 0 的右極限都是 0
    t = sp.symbols("t", positive=True)
    xs = sp.symbols("xs", positive=True)
    fx = sp.exp(-1 / xs)
    for k in range(6):
        pk = sum(c * (1 / xs) ** i for i, c in enumerate(flat_poly(k)))
        assert sp.simplify(sp.diff(fx, xs, k) - pk * fx) == 0
        assert sp.limit(pk * fx, xs, 0, "+") == 0
    assert flat_poly(1) == [0, 0, 1] and flat_poly(2) == [0, 0, 0, -2, 1]
    assert abs(flat_deriv(0.5, 1) - 4 * math.exp(-2)) < 1e-12 and flat_deriv(-1.0, 3) == 0.0
    assert abs(smooth_step(0.5) - 0.5) < 1e-12 and smooth_step(-1) == 0 and smooth_step(2) == 1
    assert abs(bump(0.0, -2, -1, 1, 2) - 1) < 1e-12 and bump(3.0, -2, -1, 1, 2) == 0
    cb = cbrt_examples()
    assert abs(cb["g_at_8"] - 12) < 1e-9 and abs(cb["dg_at_8"] - 2) < 1e-12 and abs(cb["dq_f"][2] - 100) < 1e-6
    # Lemma 1.4：f(x) = f(p) + Σ (x_i − p_i) g_i(x)，g_i(p) = ∂_i f(p)
    f = lambda q: q[0] ** 2 * q[1] + q[1] ** 3
    fg = lambda q: np.array([2 * q[0] * q[1], q[0] ** 2 + 3 * q[1] ** 2])
    p, x = np.array([1.0, 1.0]), np.array([2.0, 3.0])
    g = taylor_g(fg, p, x)
    assert abs(f(p) + (x - p) @ g - f(x)) < 1e-10
    assert np.allclose(taylor_g(fg, p, p), fg(p))
    xs2, ys2 = sp.symbols("x y")
    tt = sp.symbols("tt")
    g_exact = [sp.integrate(sp.diff(xs2 ** 2 * ys2 + ys2 ** 3, v).subs({xs2: 1 + tt, ys2: 1 + 2 * tt}), (tt, 0, 1)) for v in (xs2, ys2)]
    assert np.allclose(g, [float(c) for c in g_exact])                    # g(x) = (19/3, 46/3)：2 + 1·19/3 + 2·46/3 = 39 = f(2, 3)
    assert g_exact == [sp.Rational(19, 3), sp.Rational(46, 3)] and f(x) == 39
    # §2
    assert abs(directional(lambda q: np.array([2 * q[0] * q[1], q[0] ** 2]), (1, 2), (3, -1)) - 11) < 1e-12   # f = x²y
    Xf = apply_field([-Y, X, 0], X ** 2 + Y ** 2, XYZ)
    assert Xf == 0                                                     # 旋轉場把半徑平方殺掉
    fa, fb = X * Y, X + Y ** 2                                         # Leibniz：X(fg) = (Xf)g + f(Xg)
    Xc = [-Y, X, 0]
    assert sp.simplify(apply_field(Xc, fa * fb, XYZ) - apply_field(Xc, fa, XYZ) * fb - fa * apply_field(Xc, fb, XYZ)) == 0
    # §3：號誌、循環
    assert sign((1, 0, 2)) == -1 and sign((1, 2, 0)) == 1 and inversions((2, 1, 0)) == 3
    assert cycles((1, 2, 0)) == [(1, 2, 3)] and cycles((1, 0, 3, 2)) == [(1, 2), (3, 4)]
    for p in itertools.permutations(range(4)):                       # sgn σ = (−1)^{n − 循環數（含不動點）}
        fixed = sum(1 for i in range(4) if p[i] == i)
        assert sign(p) == (-1) ** (4 - len(cycles(p)) - fixed)
    rng = np.random.default_rng(1)
    n = 4
    a1, a2, a3 = (rng.normal(size=n) for _ in range(3))
    B = rng.normal(size=(n, n))
    assert np.allclose(alt_op(B), B - B.T) and np.allclose(sym_op(B), B + B.T)
    for T, S in ((a1, a2), (alt_op(B) / 2, a3), (a1, alt_op(B) / 2)):
        assert np.allclose(wedge(T, S), wedge_shuffle(T, S))
    assert np.allclose(wedge(a1, a2), -wedge(a2, a1))                    # 反交換（1-形式）
    W = alt_op(B) / 2
    assert np.allclose(wedge(W, a1), wedge(a1, W))                       # 2 與 1：(−1)^{2·1} = +1
    assert np.allclose(wedge(wedge(a1, a2), a3), wedge(a1, wedge(a2, a3)))   # 結合律
    vs = rng.normal(size=(3, n))
    M = np.array([[a @ v for v in vs] for a in (a1, a2, a3)])
    assert abs(evaluate(wedge(wedge(a1, a2), a3), *vs) - np.linalg.det(M)) < 1e-10   # 命題 3.27
    assert len(shuffles(2, 2)) == 6 and len(shuffles(1, 2)) == 3
    T = wedge(a1, a2)
    c = dual_coords(T)
    rec = sum(cI * covector_basis(n, I) for I, cI in c.items())
    assert np.allclose(rec, T) and len(c) == alt_dim(4, 2) == 6          # 命題 3.29：e^I 是基底
    assert [alt_dim(4, k) for k in range(5)] == [1, 4, 6, 4, 1] and sum(alt_dim(5, k) for k in range(6)) == 32
    # §4：d² = 0、Leibniz、向量微積分
    fx3 = X ** 2 * Y * sp.sin(Z)
    w1 = form({(0,): Y * Z, (1,): X ** 2, (2,): sp.exp(X * Y)})
    assert d(d(form({(): fx3}))) == {} and d(d(w1)) == {}
    w0 = form({(0,): -Y, (1,): X})
    assert form_equal(d(w0), form({(0, 1): 2}))                           # d(−y dx + x dy) = 2 dx∧dy
    a0 = form({(): X * Y})
    lhs = d(wedge_forms(a0, w1))
    rhs = {}
    for part in (wedge_forms(d(a0), w1), wedge_forms(a0, d(w1))):
        for k_, v_ in part.items():
            rhs[k_] = rhs.get(k_, 0) + v_
    assert form_equal(lhs, rhs)
    w2 = wedge_forms(w1, form({(1,): X}))                                 # 2-形式 ∧：d(ω∧τ) = dω∧τ + (−1)^k ω∧dτ
    tau = form({(2,): Y})
    lhs = d(wedge_forms(w2, tau))
    rhs = {}
    for part, s in ((wedge_forms(d(w2), tau), 1), (wedge_forms(w2, d(tau)), 1)):
        for k_, v_ in part.items():
            rhs[k_] = rhs.get(k_, 0) + s * v_
    assert form_equal(lhs, rhs)
    assert check_vector_calculus(fx3, [Y * Z, X ** 2 * Z, X * Y * Z])
    assert all(sp.simplify(c_) == 0 for c_ in curl(*grad(fx3)))
    assert sp.simplify(div(*curl(Y * Z ** 2, X ** 3, sp.sin(X * Y)))) == 0
    rr = X ** 2 + Y ** 2                                                   # 角形式在 ℝ² − 0 上是閉的
    assert form_equal(d(form({(0,): -Y / rr, (1,): X / rr})), {})
    # §5：S¹ 的角度座標卡
    phi1, phi2, tr = circle_angle_charts()
    for th in (0.4, 2.0, -0.5, -2.6):
        pt = (math.cos(th), math.sin(th))
        assert abs(tr(phi1(pt)) - phi2(pt)) < 1e-12
    assert abs(tr(-1.0) - (2 * math.pi - 1.0)) < 1e-12 and tr(1.0) == 1.0
    gc = circle_graph_charts()
    assert abs(gc[(1, 3)](0.6) - 0.8) < 1e-12 and abs(gc[(2, 4)](0.6) + 0.8) < 1e-12
    assert coord_test_627(0.5, 3.0) == 1.0 and coord_test_627(0.0, 0.7) == 0.0
    # 半球座標卡：轉移函數光滑，Jacobian 可逆
    phi, phi_inv, trans = sphere_hemisphere_charts(2)
    u = np.array([0.3, 0.4])                                             # 在 U_{z+}：x = (0.3, 0.4, √0.75)
    xh = phi_inv(2, +1, u)
    assert abs(np.linalg.norm(xh) - 1) < 1e-12
    v_ = trans(2, +1, 0, +1, u)                                           # 換到 U_{x+}：(y, z)
    assert np.allclose(v_, [0.4, math.sqrt(0.75)])
    Jh = jacobian(lambda q: trans(2, +1, 0, +1, q), u)
    assert abs(np.linalg.det(Jh)) > 1e-3
    # 立體投影
    for xx in ([0.6, 0.0, 0.8], [0.0, 0.6, -0.8], [0.48, 0.6, 0.64]):
        xx = np.array(xx) / np.linalg.norm(xx)
        uN = stereo_N(xx)
        assert np.allclose(stereo_inv_N(uN), xx)
        assert np.allclose(stereo_S(xx), stereo_transition(uN))
    assert np.allclose(stereo_inv_N((0.5, 0.0)), [0.8, 0.0, -0.6]) and np.allclose(stereo_transition((0.5, 0.0)), [2.0, 0.0])
    Js = jacobian(stereo_transition, np.array([0.5, 0.0]))
    assert np.allclose(Js, [[-4, 0], [0, 4]], atol=1e-5)                   # u/|u|²：在 (0.5, 0) 的 Jacobian diag(−4, 4)
    # ℝP²
    xp = np.array([2.0, 1.0, 4.0])
    assert rp_cover_check(xp) == [0, 1, 2] and rp_cover_check([0.0, 1.0, 0.0]) == [1]
    assert np.allclose(rp_chart(0, xp), [0.5, 2.0]) and np.allclose(rp_chart(2, xp), [0.5, 0.25])
    assert np.allclose(rp_chart(0, -3 * xp), rp_chart(0, xp))              # 與代表元無關
    assert np.allclose(rp_transition(0, 2, rp_chart(0, xp)), rp_chart(2, xp))
    uu = rp_chart(0, xp)                                                  # φ_2∘φ_0^{-1}(u1,u2) = (1/u2, u1/u2)
    assert np.allclose(rp_transition(0, 2, uu), [1 / uu[1], uu[0] / uu[1]])
    S = screen_numbers()
    assert abs(S["det_vw"] - 5) < 1e-12 and abs(S["e12_vw"] - 5) < 1e-12 and abs(S["dir"] - 11) < 1e-12
    return True


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("tu_core：§1–§7 的數學全部驗證通過")
