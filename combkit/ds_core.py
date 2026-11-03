# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_core.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_core.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）全書共用的數值核心
（純 Python＋numpy／scipy，不 import manim；第 3 章的基礎代理人建立，之後各章擴充）。

系統的寫法：自治系統 f(p) -> np.ndarray，p 是長度 2（或 n）的陣列，例如 lambda p: np.array([p[1], -p[0]])。
所有軌跡都回傳 (N, n) 的點列（第 0 列是起點）。

積分
    rk4(f, x0, t_end, dt=0.01)            固定步長 RK4；t_end < 0 就往回積（dt 自動變號）；回傳 (N, n)
    solve(f, x0, t_span, n=1000, rtol=1e-10, atol=1e-12, events=None, method="DOP853")
                                          solve_ivp 包裝 -> (t, X)；X 是 (N, n)；events 照 solve_ivp（可加 .terminal）
    solve_in_box(f, x0, t_span, box, n=1000, margin=0.2)
                                          同 solve，但離開放大 margin 的 box 就停（非線性系統、反向積分畫圖一律用這個，不會爆掉）
    backward(f, x0, t_end, n=1000)        負時間積分（畫穩定流形）：solve(f, x0, (0, -t_end)) -> (t, X)
    linear_flow(A, x0, t)                 e^{At} x0（scipy.linalg.expm）；t 是純量 -> (n,)，t 是陣列 -> (len(t), n)
    saddle_manifolds(f, x0, J=None, eps=1e-4, t_end=10, box=None, n=1500)
                                          鞍點的四支流形：dict(Wu=[正向, 反向], Ws=[正向, 反向])，各是 (N, n) 點列；
                                          從 x0 ± eps·v 出發（Wu 正向積分、Ws 反向積分），box=(xlim, ylim) 時超出就截斷

向量場與零斜線
    field_samples(f, xlim, ylim, n=12)    n×n 格點（格子中心）-> (P, U, M)：位置 (m,2)、單位方向 (m,2)、大小 (m,)；|f|≈0 的點略過
    nullcline_points(f, which, xlim, ylim, n=401)
                                          which = 0：ẋ=0、1：ẏ=0；contourpy 數值等高線 -> list[(N,2) 陣列]（每一支一條）
    clip_box(pts, xlim, ylim, pad=0.0)    把點列切成落在框內的幾段 -> list[(N,2)]（給畫圖）
    thin(pts, nmax=2000)                  均勻抽樣到 ≤ nmax 點（保留最後一點）

平衡點與線性化
    equilibria(f, box, seeds=9, tol=1e-10, merge=1e-6)
                                          fsolve 多起點（box 內 seeds×seeds 個）＋去重 -> list[np.ndarray]（依 x、再依 y 排序）；
                                          非孤立的平衡點（整條線）會回傳很多點，只用在簡單系統
    jacobian(f, x, h=1e-6)                中心差分 Jacobian (n×n)
    char_poly(A)                          2×2：[1, -T, D]（λ² − Tλ + D）
    eig_charpoly(A)                       用特徵多項式的根算特徵值（np.roots；和 np.linalg.eig 是兩種獨立方法）
    classify(J, tol=1e-9) -> dict         平面線性化的分類：
        kind   "saddle"、"stable node"、"unstable node"、"stable focus"、"unstable focus"、"center"、
               "stable degenerate node"、"unstable degenerate node"、"stable singular node"、"unstable singular node"、"nonhyperbolic"
               （D = 0 時一律 "nonhyperbolic"；T = 0、D > 0 是 "center"，同時 hyperbolic=False）
        zh     中文名稱（KIND_ZH）；stable（bool，所有 Re λ < 0）；hyperbolic（所有 Re λ ≠ 0）
        T, D, disc（T² − 4D）、eig（依實部、再依虛部排序的特徵值，complex 陣列）
        vecs   實特徵值：與 eig 同序的單位特徵向量（2×2，第 k 行）；複數：None
        nice   實特徵值：整數化的特徵向量 list[tuple]（nice_vec），重根只有一個方向時只回傳一個
        n_indep  重根時線性獨立特徵向量的個數（1 = 退化、2 = 奇異）
    nice_vec(v, tol=1e-6, maxden=12)      把方向整數化：(0.707, -0.707) -> (1, -1)；第一個非零分量取正；做不到就回傳單位向量
    KIND_ZH                               kind -> 中文（字幕用）

慣例：所有函式只用浮點；sympy 只在 ds_planar 的核對裡用。check() 用兩種獨立方法核對每一件事，`python utils/ds_core.py` 印出「ds_core 全部驗證通過」。
"""
import sys
from fractions import Fraction

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import fsolve

KIND_ZH = {
    "saddle": "鞍點",
    "stable node": "穩定節點",
    "unstable node": "不穩定節點",
    "stable focus": "穩定焦點",
    "unstable focus": "不穩定焦點",
    "center": "中心",
    "stable degenerate node": "穩定退化節點",
    "unstable degenerate node": "不穩定退化節點",
    "stable singular node": "穩定奇異節點",
    "unstable singular node": "不穩定奇異節點",
    "nonhyperbolic": "非雙曲",
}


# ---------------------------------------------------------------- 積分
def rk4(f, x0, t_end, dt=0.01):
    """固定步長 RK4；t_end < 0 時往回積。步數 = ceil(|t_end|/dt)，步長微調成剛好停在 t_end。回傳 (步數+1, n)。"""
    x = np.array(x0, dtype=float)
    steps = max(1, int(np.ceil(abs(t_end) / dt - 1e-9)))
    h = t_end / steps                                   # 剛好停在 t_end
    out = np.empty((steps + 1, x.size))
    out[0] = x
    for k in range(steps):
        k1 = np.asarray(f(x), dtype=float)
        k2 = np.asarray(f(x + h / 2 * k1), dtype=float)
        k3 = np.asarray(f(x + h / 2 * k2), dtype=float)
        k4 = np.asarray(f(x + h * k3), dtype=float)
        x = x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out[k + 1] = x
    return out


def solve(f, x0, t_span, n=1000, rtol=1e-10, atol=1e-12, events=None, method="DOP853"):
    """solve_ivp 包裝：回傳 (t, X)，X 是 (N, n)。有 terminal 事件時 N 可能少於 n。"""
    t_eval = np.linspace(t_span[0], t_span[1], n)
    sol = solve_ivp(lambda t, x: f(x), t_span, np.array(x0, dtype=float), t_eval=t_eval,
                    rtol=rtol, atol=atol, events=events, method=method)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.t, sol.y.T


def solve_in_box(f, x0, t_span, box, n=1000, margin=0.2, rtol=1e-10, atol=1e-12):
    """和 solve 一樣，但離開（每邊放大 margin 倍寬度的）box 就停——有限時間爆掉的非線性系統、反向積分都用這個。"""
    (a0, a1), (b0, b1) = box
    mx, my = margin * (a1 - a0), margin * (b1 - b0)

    def leave(t, p):
        return min(p[0] - a0 + mx, a1 + mx - p[0], p[1] - b0 + my, b1 + my - p[1])
    leave.terminal = True
    return solve(f, x0, t_span, n=n, rtol=rtol, atol=atol, events=leave)


def backward(f, x0, t_end, n=1000):
    """負時間積分：(t, X)，t 從 0 到 −t_end。"""
    return solve(f, x0, (0.0, -abs(t_end)), n=n)


def linear_flow(A, x0, t):
    """e^{At} x0；t 可以是純量或陣列。"""
    A = np.asarray(A, dtype=float)
    x0 = np.asarray(x0, dtype=float)
    if np.ndim(t) == 0:
        return expm(A * float(t)) @ x0
    return np.array([expm(A * float(s)) @ x0 for s in t])


def _in_box(p, box):
    if box is None:
        return True
    (x0, x1), (y0, y1) = box
    return x0 <= p[0] <= x1 and y0 <= p[1] <= y1


def _cut(X, box):
    if box is None:
        return X
    for k, p in enumerate(X):
        if not _in_box(p, box):
            return X[: k + 1]
    return X


def saddle_manifolds(f, x0, J=None, eps=1e-4, t_end=10.0, box=None, n=1500):
    """鞍點 x0 的不穩定流形 Wu（正向積分）與穩定流形 Ws（反向積分），各兩支（沿 +v、−v）。"""
    x0 = np.asarray(x0, dtype=float)
    J = jacobian(f, x0) if J is None else np.asarray(J, dtype=float)
    c = classify(J)
    assert c["kind"] == "saddle", c["kind"]
    out = {"Wu": [], "Ws": []}
    for lam, v in zip(c["eig"].real, c["vecs"].T):
        key, sgn = ("Wu", 1.0) if lam > 0 else ("Ws", -1.0)
        for s in (1.0, -1.0):
            if box is None:
                _, X = solve(f, x0 + s * eps * v, (0.0, sgn * t_end), n=n)
            else:
                _, X = solve_in_box(f, x0 + s * eps * v, (0.0, sgn * t_end), box, n=n)
            out[key].append(_cut(np.vstack([x0, X]), box))
    return out


# ---------------------------------------------------------------- 向量場與零斜線
def field_samples(f, xlim, ylim, n=12):
    """n×n 個格子中心的向量：(P, U, M)。"""
    xs = xlim[0] + (np.arange(n) + 0.5) * (xlim[1] - xlim[0]) / n
    ys = ylim[0] + (np.arange(n) + 0.5) * (ylim[1] - ylim[0]) / n
    P, U, M = [], [], []
    for x in xs:
        for y in ys:
            v = np.asarray(f(np.array([x, y])), dtype=float)
            m = float(np.hypot(*v))
            if m < 1e-12:
                continue
            P.append((x, y))
            U.append(v / m)
            M.append(m)
    return np.array(P), np.array(U), np.array(M)


def nullcline_points(f, which, xlim, ylim, n=401):
    """which = 0：ẋ = 0；which = 1：ẏ = 0。回傳每一支等高線的 (N, 2) 點列。"""
    import contourpy

    xs = np.linspace(xlim[0], xlim[1], n)
    ys = np.linspace(ylim[0], ylim[1], n)
    X, Y = np.meshgrid(xs, ys)
    Z = np.asarray(f(np.array([X, Y]))[which], dtype=float) * np.ones_like(X)
    gen = contourpy.contour_generator(X, Y, Z)
    return [np.asarray(L) for L in gen.lines(0.0) if len(L) >= 2]


def clip_box(pts, xlim, ylim, pad=0.0):
    """把點列切成落在 [xlim]×[ylim]（各向外放寬 pad）內的幾段。"""
    pts = np.asarray(pts, dtype=float)
    inside = ((pts[:, 0] >= xlim[0] - pad) & (pts[:, 0] <= xlim[1] + pad)
              & (pts[:, 1] >= ylim[0] - pad) & (pts[:, 1] <= ylim[1] + pad))
    segs, start = [], None
    for k, ok in enumerate(inside):
        if ok and start is None:
            start = k
        if (not ok or k == len(pts) - 1) and start is not None:
            end = k + 1 if ok else k
            if end - start >= 2:
                segs.append(pts[start:end])
            start = None
    return segs


def thin(pts, nmax=2000):
    """均勻抽樣到 ≤ nmax 點（保留第一點與最後一點）。"""
    pts = np.asarray(pts)
    if len(pts) <= nmax:
        return pts
    idx = np.unique(np.linspace(0, len(pts) - 1, nmax).round().astype(int))
    return pts[idx]


# ---------------------------------------------------------------- 平衡點與線性化
def equilibria(f, box, seeds=9, tol=1e-10, merge=1e-6):
    """box = ((x0, x1), (y0, y1))；fsolve 從 seeds×seeds 個起點出發，留下 |f| < tol 且在 box 內的解，去重後排序。"""
    (x0, x1), (y0, y1) = box
    found = []
    for x in np.linspace(x0, x1, seeds):
        for y in np.linspace(y0, y1, seeds):
            p, info, ier, _ = fsolve(lambda q: f(q), [x, y], full_output=True, xtol=1e-13)
            if ier != 1 or np.linalg.norm(f(p)) > tol or not _in_box(p, box):
                continue
            if all(np.linalg.norm(p - q) > merge for q in found):
                found.append(p)
    found = [np.where(np.abs(p) < 1e-12, 0.0, p) for p in found]
    return sorted(found, key=lambda p: (round(p[0], 8), round(p[1], 8)))


def jacobian(f, x, h=1e-6):
    """中心差分 Jacobian。"""
    x = np.asarray(x, dtype=float)
    n = x.size
    J = np.empty((n, n))
    for j in range(n):
        e = np.zeros(n)
        e[j] = h
        J[:, j] = (np.asarray(f(x + e), dtype=float) - np.asarray(f(x - e), dtype=float)) / (2 * h)
    return J


def char_poly(A):
    """2×2 矩陣的特徵多項式係數 [1, −T, D]。"""
    A = np.asarray(A, dtype=float)
    return np.array([1.0, -np.trace(A), np.linalg.det(A)])


def eig_charpoly(A):
    """特徵多項式求根（和 numpy.linalg.eig 獨立），依實部、再依虛部排序。"""
    r = np.roots(char_poly(A)).astype(complex)
    return np.array(sorted(r, key=lambda z: (round(z.real, 9), round(z.imag, 9))))


def nice_vec(v, tol=1e-6, maxden=12):
    """把方向寫成小整數：第一個非零分量取正；做不到就回傳單位向量（浮點）。"""
    v = np.asarray(v, dtype=float)
    v = v / np.linalg.norm(v)
    k = next(i for i in range(v.size) if abs(v[i]) > tol)
    v = v * np.sign(v[k])
    m = min(abs(c) for c in v if abs(c) > tol)
    w = v / m
    fr = [Fraction(c).limit_denominator(maxden) for c in w]
    if all(abs(float(q) - c) < 1e-6 for q, c in zip(fr, w)):
        den = np.lcm.reduce([q.denominator for q in fr])
        ints = [int(q * den) for q in fr]
        g = np.gcd.reduce([abs(i) for i in ints if i != 0])
        return tuple(i // g for i in ints)
    return tuple(float(c) for c in v)


def classify(J, tol=1e-9):
    """平面線性化 ẋ = Jx 的原點分類（見檔頭）。"""
    J = np.asarray(J, dtype=float)
    T, D = float(np.trace(J)), float(np.linalg.det(J))
    disc = T * T - 4 * D
    w, V = np.linalg.eig(J)
    order = sorted(range(2), key=lambda k: (round(w[k].real, 9), round(w[k].imag, 9)))
    w, V = w[order].astype(complex), V[:, order]
    out = dict(T=T, D=D, disc=disc, eig=w, vecs=None, nice=None, n_indep=None)
    if abs(D) < tol:
        kind = "nonhyperbolic"
    elif D < 0:
        kind = "saddle"
    elif abs(T) < tol:
        kind = "center"
    elif abs(disc) < tol * max(1.0, T * T):
        lam = T / 2
        rank = np.linalg.matrix_rank(J - lam * np.eye(2), tol=1e-7)
        out["n_indep"] = 2 - rank
        kind = ("stable " if lam < 0 else "unstable ") + ("singular node" if rank == 0 else "degenerate node")
    elif disc > 0:
        kind = "stable node" if T < 0 else "unstable node"
    else:
        kind = "stable focus" if T < 0 else "unstable focus"
    if abs(w.imag).max() < tol:
        out["vecs"] = np.real(V)
        if out["n_indep"] == 1:
            lam = T / 2
            M = J - lam * np.eye(2)
            r = M[np.argmax(np.abs(M).sum(axis=1))]       # 核 ⟂ 非零列
            out["nice"] = [nice_vec((-r[1], r[0]))]
        elif out["n_indep"] == 2:
            out["nice"] = [(1, 0), (0, 1)]
        else:
            out["nice"] = [nice_vec(V[:, k].real) for k in range(2)]
            if np.allclose(out["nice"][0], out["nice"][1], atol=1e-6):     # 例如 [[0,0],[1,0]]：只有一個方向
                out["nice"] = out["nice"][:1]
    re = w.real
    out.update(kind=kind, zh=KIND_ZH[kind], stable=bool((re < -tol).all()), hyperbolic=bool((np.abs(re) > tol).all()))
    return out


# ---------------------------------------------------------------- 自我測試
def check():
    # 1. RK4 vs solve_ivp vs 解析解（諧振子 ẋ = y、ẏ = −x）
    f = lambda p: np.array([p[1], -p[0]])  # noqa: E731
    X = rk4(f, (1.0, 0.0), 2 * np.pi, dt=0.001)
    t, Y = solve(f, (1.0, 0.0), (0, 2 * np.pi), n=50)
    assert np.allclose(X[-1], (1, 0), atol=1e-9) and np.allclose(Y[-1], (1, 0), atol=1e-9)
    assert np.allclose(Y[:, 0], np.cos(t), atol=1e-9)
    Xb = rk4(f, (1.0, 0.0), -np.pi / 2, dt=0.001)
    assert np.allclose(Xb[-1], (0, 1), atol=1e-9), Xb[-1]                  # (cos t, −sin t) 在 t = −π/2
    _, Yb = backward(f, (1.0, 0.0), np.pi / 2, n=10)
    assert np.allclose(Yb[-1], Xb[-1], atol=1e-9)
    # 2. e^{At} vs RK4
    A = np.array([[2.0, 1.0], [1.0, 2.0]])
    assert np.allclose(linear_flow(A, (0.3, -0.1), 1.3), rk4(lambda p: A @ p, (0.3, -0.1), 1.3, 0.001)[-1], rtol=1e-9)
    assert linear_flow(A, (1, 0), np.linspace(0, 1, 5)).shape == (5, 2)
    # 3. 分類：特徵值兩種方法
    cases = {
        "saddle": [[-3, 4], [-2, 3]], "unstable node": [[2, 1], [1, 2]], "stable node": [[-1, 0], [0, -3]],
        "stable focus": [[-1, -1], [1, -1]], "unstable focus": [[1, 2], [-2, 1]], "center": [[0, 1], [-25, 0]],
        "stable degenerate node": [[-2, 0], [-4, -2]], "unstable singular node": [[2, 0], [0, 2]],
        "nonhyperbolic": [[1, 0], [0, 0]],
    }
    for kind, M in cases.items():
        c = classify(M)
        assert c["kind"] == kind, (kind, c["kind"])
        assert np.allclose(c["eig"], eig_charpoly(M), atol=1e-7), kind
        if c["vecs"] is not None and c["n_indep"] is None:
            for k in range(2):
                v = c["vecs"][:, k]
                assert np.allclose(np.asarray(M) @ v, c["eig"][k].real * v, atol=1e-9)
    assert classify([[-2, 0], [-4, -2]])["nice"] == [(0, 1)]
    assert classify([[2, 1], [1, 2]])["nice"] == [(1, -1), (1, 1)]
    assert nice_vec((-3, -5)) == (3, 5) and nice_vec((0.6, 1.0)) == (3, 5)
    # 4. Jacobian：中心差分 vs 解析
    g = lambda p: np.array([p[0] * (1 - p[0] / 2 - p[1]), p[1] * (p[0] - 1 - p[1] / 2)])  # noqa: E731
    assert np.allclose(jacobian(g, (1.2, 0.4)), [[-0.6, -1.2], [0.4, -0.2]], atol=1e-8)
    # 5. 平衡點：fsolve 多起點 vs 已知四點
    eq = equilibria(g, ((-3, 3), (-3, 3)))
    assert len(eq) == 4 and np.allclose(eq, [(0, -2), (0, 0), (1.2, 0.4), (2, 0)], atol=1e-9), eq
    # 6. 零斜線：ẏ = 0 for A=[[2,1],[1,2]] 是 y = −x/2
    L = nullcline_points(lambda p: np.array([2 * p[0] + p[1], p[0] + 2 * p[1]]), 1, (-1, 1), (-1, 1))
    pts = np.vstack(L)
    assert np.allclose(pts[:, 1], -pts[:, 0] / 2, atol=1e-6)
    # 7. 框內切段、抽樣、取樣
    segs = clip_box(np.array([[0, 0], [0.5, 0], [2, 0], [0.9, 0], [0.8, 0], [0.1, 0]]), (-1, 1), (-1, 1))
    assert [len(s) for s in segs] == [2, 3]
    assert len(thin(np.zeros((5000, 2)), 2000)) <= 2000
    P, U, M = field_samples(lambda p: np.array([p[1], -p[0]]), (-1, 1), (-1, 1), 12)
    assert P.shape == (144, 2) and np.allclose(np.hypot(*U.T), 1)
    # 8. 鞍點流形：A=[[-3,4],[-2,3]]（例 3.3）的 Wu 在 (1,1) 方向
    h = lambda p: np.array([-3 * p[0] + 4 * p[1], -2 * p[0] + 3 * p[1]])  # noqa: E731
    W = saddle_manifolds(h, (0, 0), t_end=12, box=((-2, 2), (-2, 2)))
    end = W["Wu"][0][-1]
    assert abs(end[0] - end[1]) < 1e-6 * max(1, abs(end[0])) and np.abs(end).max() >= 2 - 1e-9
    endS = W["Ws"][0][-1]
    assert abs(endS[0] - 2 * endS[1]) < 1e-5
    print("ds_core 全部驗證通過")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    check()
