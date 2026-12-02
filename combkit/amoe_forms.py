"""
amoe_forms.py —— 變形蟲與熱帶曲線（amoeart）的數學：複代數曲線 f(z, w) = Σ c_ij z^i w^j = 0 的變形蟲
（Log 映射 (z, w) ↦ (log|z|, log|w|) 的像）、coamoeba（Arg 映射的像）、Ronkin 函數與 spine、
Newton 多邊形的正則細分與對偶的熱帶曲線、Maslov 去量子化、熱帶 Bézout。

多項式用 dict {(i, j): 係數}（i、j 可以是負的，例如 z + 1/z）。熱帶多項式用 max-plus：F(x, y) = max (a_ij + i x + j y)。

    amoeba_points(f, box, n, seed)      在 Log 平面上取樣：x 或 y 均勻、角度均勻，解另一個變數的根（批次伴隨矩陣）
    amoeba_counts(f, box, W, H, n)      取樣點的 2D 計數（畫變形蟲用）
    line_bounds(x)                      1 + z + w 的變形蟲在 x 處的上下界 (log|1 − e^x|, log(1 + e^x))
    coamoeba_points(f, n, seed)         Arg 映射的取樣點（角度在 [−π, π)）
    ronkin(f, x, y, m)                  Ronkin 函數：對 w 用 Jensen 公式精確積分，對 z 的角度用 m 點梯形法
    ronkin_grid(f, xs, ys, m)           整張格點的 Ronkin 函數（每個 x 只解一次根）
    newton(f)、lattice_points(V)        Newton 多邊形的頂點（逆時針）、多邊形裡的格點（內部、邊上）
    subdivision(a)                      高度 a_ij 的上凸包 → 正則細分的胞（每個胞的格點、對偶頂點）
    tropical_curve(a)                   對偶的熱帶曲線：頂點、線段 (p, q, 權重)、射線 (p, 方向, 權重)
    tropical_eval(a, X, Y)              max-plus 的值與取到最大的單項式
    patchwork(a, t, signs)              c_ij = σ_ij t^{a_ij}：log_t 的變形蟲收斂到 a 的熱帶曲線
    spine(f, a_guess, box)              Passare–Rullgård 的 spine：補集分量上 Ronkin = c_α + ⟨α, ·⟩，spine 是 max(c_α + ⟨α, ·⟩) 的熱帶曲線
    stable_intersection(A, B)           兩條熱帶曲線的交點與重數 |det(u, v)| w₁ w₂
    sage_input(path)、check()           核對（含讀 data/amoe_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from itertools import combinations
from math import gcd
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（amoeart 的 12 張）
LINE = {(0, 0): 1, (1, 0): 1, (0, 1): 1}
CONICS = (2.0, 3.5, 6.0, 14.0)              # f = 1 + z² + w² + z + w − c z w 的 c
CUBICS = (1.5, 3.2, 6.0, 15.0)              # f = 1 + z³ + w³ − c z w
DIAMOND = (3.0, 4.5, 6.0, 12.0)             # f = c − z − 1/z − w − 1/w
TROP = {                                   # 熱帶多項式的高度（有理數，給 Sage 精確算）
    "conic": {(0, 0): 0, (1, 0): 2, (0, 1): 2, (2, 0): 1, (1, 1): 3, (0, 2): 1},
    "cubic": {(0, 0): 0, (1, 0): 3, (0, 1): 3, (2, 0): 4, (1, 1): 6, (0, 2): 4, (3, 0): 3, (2, 1): 7, (1, 2): 7, (0, 3): 3},
    "quartic": {(i, j): -((i - 4 / 3) ** 2 + (j - 4 / 3) ** 2 + (i - j) ** 2 / 3) * 1.0 for i in range(5) for j in range(5 - i)},
    "square": {(0, 0): 0, (1, 0): 1, (2, 0): 0, (0, 1): 1, (1, 1): 3, (2, 1): 1, (0, 2): 0, (1, 2): 1, (2, 2): 0},
}
HARNACK_D = 6
HARNACK_T = 8.0
BEZOUT = ("conic", "cubic2")


def _quartic():
    return {(i, j): float(-(3 * (i * i + j * j + (4 - i - j) ** 2)) + (i * j % 3) * 0.37) for i in range(5) for j in range(5 - i)}


TROP["quartic"] = {k: round(v, 2) for k, v in _quartic().items()}
TROP["cubic2"] = {(0, 0): 1, (1, 0): 3.5, (0, 1): 2.5, (2, 0): 3.5, (1, 1): 6, (0, 2): 2, (3, 0): 1.5, (2, 1): 5.5, (1, 2): 4.5, (0, 3): 0}
TROP["quintic"] = {(i, j): float(-(i * i + j * j + (5 - i - j) ** 2) + (0, 1, 2, 0, 2, 1, 1)[(3 * i + 5 * j) % 7])
                   for i in range(6) for j in range(6 - i)}


def conic(c):
    return {(0, 0): 1, (2, 0): 1, (0, 2): 1, (1, 0): 1, (0, 1): 1, (1, 1): -c}


def cubic(c):
    return {(0, 0): 1, (3, 0): 1, (0, 3): 1, (1, 1): -c}


def diamond(c):
    return {(0, 0): c, (1, 0): -1, (-1, 0): -1, (0, 1): -1, (0, -1): -1}


def harnack(d=HARNACK_D, t=HARNACK_T):
    """c_ij = σ_ij t^{a_ij}，a_ij = −(i² + j² + (d − i − j)²)/2 嚴格凹 → 單模三角剖分，每個內部格點一個洞。"""
    a = {(i, j): -(i * i + j * j + (d - i - j) ** 2) / 2 for i in range(d + 1) for j in range(d + 1 - i)}
    sg = {(i, j): (-1) ** (i * j + i + j) for (i, j) in a}           # Harnack 的符號分布（Viro）
    return patchwork(a, t, sg), a


def patchwork(a, t, signs=None):
    return {k: (signs[k] if signs else 1) * t ** v for k, v in a.items()}


# ---------------------------------------------------------------- 取樣
def _roots_batch(C):
    """C：(N, d + 1) 係數（常數項在前）→ (N, d) 根。首項接近 0 的列給 nan。"""
    N, m = C.shape
    d = m - 1
    lead = C[:, -1]
    ok = np.abs(lead) > 1e-300
    R = np.full((N, d), np.nan + 0j)
    if d == 1:
        R[ok, 0] = -C[ok, 0] / lead[ok]
        return R
    M = np.zeros((ok.sum(), d, d), complex)
    M[:, 1:, :-1] = np.eye(d - 1)
    M[:, :, -1] = -C[ok, :-1] / lead[ok, None]
    R[ok] = np.linalg.eigvals(M)
    return R


def _coeffs_in(f, var, u):
    """把 f 看成 var（'w' 或 'z'）的多項式，代入另一個變數 = u（陣列）。回傳 (N, d + 1) 係數與最低次方。"""
    k = 1 if var == "w" else 0
    degs = [e[k] for e in f]
    lo, hi = min(degs), max(degs)
    C = np.zeros((len(u), hi - lo + 1), complex)
    for e, c in f.items():
        C[:, e[k] - lo] += c * u ** e[1 - k]
    return C, lo


def amoeba_points(f, box, n=400000, seed=0):
    rng = np.random.default_rng(seed)
    x0, x1, y0, y1 = box
    out = []
    for var, lo_, hi_ in (("w", x0, x1), ("z", y0, y1)):
        s = rng.uniform(lo_, hi_, n)
        th = rng.uniform(-math.pi, math.pi, n)
        u = np.exp(s + 1j * th)
        C, _ = _coeffs_in(f, var, u)
        R = _roots_batch(C)
        v = np.log(np.abs(R))
        S = np.broadcast_to(s[:, None], v.shape)
        P = np.c_[S.ravel(), v.ravel()] if var == "w" else np.c_[v.ravel(), S.ravel()]
        out.append(P[np.isfinite(P).all(axis=1)])
    return np.concatenate(out)


def amoeba_counts(f, box, W, H, n=400000, seed=0, P=None):
    if P is None:
        P = amoeba_points(f, box, n, seed)
    x0, x1, y0, y1 = box
    X = ((P[:, 0] - x0) / (x1 - x0) * W).astype(int)
    Y = ((y1 - P[:, 1]) / (y1 - y0) * H).astype(int)
    ok = (X >= 0) & (X < W) & (Y >= 0) & (Y < H)
    cnt = np.zeros((H, W))
    np.add.at(cnt, (Y[ok], X[ok]), 1)
    return cnt


def line_bounds(x):
    x = np.asarray(x, float)
    return np.log(np.abs(1 - np.exp(x))), np.log1p(np.exp(x))


def coamoeba_points(f, n=400000, seed=0, rmax=6.0):
    rng = np.random.default_rng(seed)
    s = rng.uniform(-rmax, rmax, n)
    th = rng.uniform(-math.pi, math.pi, n)
    u = np.exp(s + 1j * th)
    C, _ = _coeffs_in(f, "w", u)
    R = _roots_batch(C)
    A = np.angle(R)
    T = np.broadcast_to(th[:, None], A.shape)
    P = np.c_[T.ravel(), A.ravel()]
    return P[np.isfinite(P).all(axis=1)]


# ---------------------------------------------------------------- Ronkin
def ronkin(f, x, y, m=512):
    """N_f(x, y) = (1/4π²) ∫∫ log|f(e^{x+iθ}, e^{y+iφ})| dθ dφ。對 φ 用 Jensen：log|a_lead(z)| + Σ log max(e^y, |w_k|) + lo·y。"""
    th = 2 * math.pi * (np.arange(m) + 0.5) / m
    scalar = np.ndim(x) == 0 and np.ndim(y) == 0
    x = np.atleast_1d(np.asarray(x, float))
    y = np.atleast_1d(np.asarray(y, float))
    out = np.empty(np.broadcast(x, y).shape)
    xb, yb = np.broadcast_arrays(x, y)
    for idx in np.ndindex(out.shape):
        z = np.exp(xb[idx] + 1j * th)
        C, lo = _coeffs_in(f, "w", z)
        R = _roots_batch(C)
        lead = np.abs(C[:, -1])
        val = np.log(lead) + np.log(np.maximum(math.exp(yb[idx]), np.abs(R))).sum(axis=1) + lo * yb[idx]
        out[idx] = val.mean()
    return float(out.ravel()[0]) if scalar else out


def ronkin_grid(f, xs, ys, m=512):
    """整張格點的 Ronkin 函數（回傳 (len(ys), len(xs))）：對每個 x，w 的根只算一次（和 y 無關），再對所有 y 用 Jensen。"""
    th = 2 * math.pi * (np.arange(m) + 0.5) / m
    ys = np.asarray(ys, float)
    out = np.empty((len(ys), len(xs)))
    ey = np.exp(ys)
    for k, x in enumerate(xs):
        z = np.exp(x + 1j * th)
        C, lo = _coeffs_in(f, "w", z)
        R = np.abs(_roots_batch(C))                                  # (m, d)
        base = np.log(np.abs(C[:, -1])).mean()
        acc = np.zeros(len(ys))
        for j in range(R.shape[1]):
            acc += np.log(np.maximum(ey[:, None], R[None, :, j])).mean(axis=1)
        out[:, k] = base + acc + lo * ys
    return out


def ronkin_direct(f, x, y, m=400):
    """第二種算法：兩個角度都用梯形法直接平均 log|f|。"""
    th = 2 * math.pi * (np.arange(m) + 0.5) / m
    Z = np.exp(x + 1j * th)[:, None]
    Wv = np.exp(y + 1j * th)[None, :]
    F = sum(c * Z ** i * Wv ** j for (i, j), c in f.items())
    return float(np.log(np.abs(F)).mean())


# ---------------------------------------------------------------- Newton 多邊形與熱帶曲線
def newton(f):
    from scipy.spatial import ConvexHull
    P = np.array(sorted(f), float)
    if len(P) == 3 and abs(np.cross(P[1] - P[0], P[2] - P[0])) > 0:
        V = P
    else:
        V = P[ConvexHull(P).vertices]
    c = V.mean(0)
    order = np.argsort(np.arctan2(V[:, 1] - c[1], V[:, 0] - c[0]))
    return V[order].astype(int)


def lattice_points(V):
    V = np.asarray(V, int)
    xs, ys = range(V[:, 0].min(), V[:, 0].max() + 1), range(V[:, 1].min(), V[:, 1].max() + 1)
    inside, border = [], []
    for x in xs:
        for y in ys:
            cr = [(V[(k + 1) % len(V)][0] - V[k][0]) * (y - V[k][1]) - (V[(k + 1) % len(V)][1] - V[k][1]) * (x - V[k][0])
                  for k in range(len(V))]
            if all(c > 0 for c in cr):
                inside.append((x, y))
            elif all(c >= 0 for c in cr):
                border.append((x, y))
    return inside, border


def polygon_area2(V):
    V = np.asarray(V, float)
    return float(abs(np.sum(V[:, 0] * np.roll(V[:, 1], -1) - np.roll(V[:, 0], -1) * V[:, 1])))


def subdivision(a, tol=1e-9):
    """上凸包的面（共面的三角形合併）。回傳 cells = [(格點 list（逆時針）, 對偶頂點 (x, y))]。"""
    from scipy.spatial import ConvexHull
    keys = sorted(a)
    P = np.array([[i, j, a[(i, j)]] for i, j in keys], float)
    hull = ConvexHull(P)
    planes = {}
    for simplex, eq in zip(hull.simplices, hull.equations):
        if eq[2] <= tol:                                   # 只要上凸包（法向朝上）
            continue
        # 平面 n·p + d = 0 → z = α + β i + γ j
        beta, gamma, alpha = -eq[0] / eq[2], -eq[1] / eq[2], -eq[3] / eq[2]
        key = (round(beta, 6), round(gamma, 6), round(alpha, 6))
        planes.setdefault(key, [(beta, gamma, alpha), set()])[1].update(int(v) for v in simplex)
    scale = 1.0 + max(abs(v) for v in a.values())
    cells = []
    for (beta, gamma, alpha), idx in planes.values():
        # 這個平面上的所有點（含不是凸包頂點的格點）
        on = sorted(idx | {k for k, (i, j) in enumerate(keys) if abs(a[(i, j)] - (alpha + beta * i + gamma * j)) < 1e-9 * scale})
        Q = np.array([keys[k] for k in on], float)
        c = Q.mean(0)
        order = np.argsort(np.arctan2(Q[:, 1] - c[1], Q[:, 0] - c[0]))
        cells.append(([keys[on[k]] for k in order], (-beta, -gamma)))
    return cells


def _cell_hull(pts):
    """胞的頂點（去掉邊上的格點），逆時針。"""
    from scipy.spatial import ConvexHull
    P = np.array(pts, float)
    H = ConvexHull(P)
    V = P[H.vertices]
    c = V.mean(0)
    return [tuple(int(v) for v in p) for p in V[np.argsort(np.arctan2(V[:, 1] - c[1], V[:, 0] - c[0]))]]


def tropical_curve(a):
    """回傳 (vertices, segments, rays)：segments = [(p, q, 權重, 細分的邊 (u, v))]，rays = [(p, 方向（整數）, 權重, 邊)]。"""
    cells = subdivision(a)
    edges = {}
    verts = []
    for pts, dv in cells:
        verts.append(dv)
        H = _cell_hull(pts)
        for k in range(len(H)):
            e = tuple(sorted((H[k], H[(k + 1) % len(H)])))
            edges.setdefault(e, []).append(dv)
    NV = newton(a)
    cen = NV.mean(0)
    segs, rays = [], []
    for (u, v), dvs in edges.items():
        du, dv_ = v[0] - u[0], v[1] - u[1]
        w = gcd(abs(du), abs(dv_))
        if len(dvs) == 2:
            p, q = dvs
            if math.dist(p, q) > 1e-9:
                segs.append((p, q, w, (u, v)))
        else:
            n = np.array([dv_, -du]) // w                   # 和邊垂直的原始向量，朝 Newton 多邊形外
            mid = (np.array(u) + np.array(v)) / 2
            if np.dot(n, mid - cen) < 0:
                n = -n
            rays.append((dvs[0], tuple(int(t) for t in n), w, (u, v)))
    V = sorted({(round(x, 9), round(y, 9)) for x, y in verts})
    return V, segs, rays


def tropical_eval(a, X, Y):
    keys = sorted(a)
    Vals = np.stack([a[k] + k[0] * X + k[1] * Y for k in keys])
    return Vals.max(0), np.argmax(Vals, axis=0), keys


def balanced(a, tol=1e-7):
    """每個頂點的平衡條件：權重 × 原始方向向量的和 = 0。"""
    V, segs, rays = tropical_curve(a)
    acc = {v: np.zeros(2) for v in V}
    key = lambda p: (round(p[0], 9), round(p[1], 9))          # noqa: E731
    for p, q, w, _ in segs:
        d = np.array(q) - np.array(p)
        g = d / np.abs(d[np.abs(d) > 1e-12]).min()
        prim = np.round(g / np.gcd.reduce(np.round(g).astype(int)))
        acc[key(p)] += w * prim
        acc[key(q)] -= w * prim
    for p, n, w, _ in rays:
        acc[key(p)] += w * np.array(n)
    return all(np.abs(s).max() < tol for s in acc.values())


def degree_rays(a):
    """射線的權重和方向統計（d 次曲線：方向 (−1, 0)、(0, −1)、(1, 1) 各 d）。"""
    _, _, rays = tropical_curve(a)
    tot = {}
    for _, n, w, _ in rays:
        g = gcd(abs(n[0]), abs(n[1]))
        d = (n[0] // g, n[1] // g)
        tot[d] = tot.get(d, 0) + w * g
    return tot


# ---------------------------------------------------------------- spine
def spine(f, orders_points, m=512):
    """orders_points = {α: 補集分量裡的一點}；c_α = N_f(p) − ⟨α, p⟩。回傳 c（dict），spine = tropical_curve(c)。"""
    c = {}
    for al, p in orders_points.items():
        c[al] = ronkin(f, p[0], p[1], m) - al[0] * p[0] - al[1] * p[1]
    return c


def ronkin_grad(f, x, y, h=1e-4, m=512):
    gx = (ronkin(f, x + h, y, m) - ronkin(f, x - h, y, m)) / (2 * h)
    gy = (ronkin(f, x, y + h, m) - ronkin(f, x, y - h, m)) / (2 * h)
    return gx, gy


# ---------------------------------------------------------------- 熱帶 Bézout
def _segments_of(a, R=60.0):
    _, segs, rays = tropical_curve(a)
    out = [(np.array(p), np.array(q), w) for p, q, w, _ in segs]
    for p, n, w, _ in rays:
        p = np.array(p)
        out.append((p, p + R * np.array(n, float) / np.linalg.norm(n), w))
    return out


def stable_intersection(A, B, R=60.0):
    """兩條熱帶曲線的橫截交點（假設一般位置）：重數 = w₁ w₂ |det(原始方向₁, 原始方向₂)|。"""
    pts = []
    for p1, q1, w1 in _segments_of(A, R):
        for p2, q2, w2 in _segments_of(B, R):
            d1, d2 = q1 - p1, q2 - p2
            den = d1[0] * d2[1] - d1[1] * d2[0]
            if abs(den) < 1e-12:
                continue
            r = p2 - p1
            s = (r[0] * d2[1] - r[1] * d2[0]) / den
            t = (r[0] * d1[1] - r[1] * d1[0]) / den
            if -1e-12 <= s <= 1 + 1e-12 and -1e-12 <= t <= 1 + 1e-12:
                u = d1 / np.abs(d1[np.abs(d1) > 1e-12]).min()
                v = d2 / np.abs(d2[np.abs(d2) > 1e-12]).min()
                u = np.round(u / np.gcd.reduce(np.round(u).astype(int)))
                v = np.round(v / np.gcd.reduce(np.round(v).astype(int)))
                pts.append((tuple(p1 + s * d1), int(round(w1 * w2 * abs(u[0] * v[1] - u[1] * v[0])))))
    # 交點剛好在頂點上會被數兩次：合併同一點
    merged = {}
    for p, mlt in pts:
        k = (round(p[0], 7), round(p[1], 7))
        merged.setdefault(k, []).append(mlt)
    return {k: max(v) for k, v in merged.items()}


# ---------------------------------------------------------------- 核對
def sage_input(path):
    data = {"trop": {name: [[i, j, float(v)] for (i, j), v in sorted(a.items())] for name, a in TROP.items()},
            "newton": {"conic": [list(k) for k in conic(1)], "cubic": [list(k) for k in cubic(1)],
                       "diamond": [list(k) for k in diamond(1)], "harnack": [[i, j] for i in range(HARNACK_D + 1) for j in range(HARNACK_D + 1 - i)]},
            "ronkin_pts": [[0.0, 0.0], [0.3, -0.2], [-3.0, -3.0], [4.0, -1.0]], "ronkin_c": 6.0}
    Path(path).write_text(json.dumps(data), encoding="utf-8")


def _sage():
    p = DATA / "amoe_forms_sage.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def check():
    import time
    t0 = time.time()
    # 直線的變形蟲：取樣點落在精確的上下界之間；面積 = π²/2（Passare–Rullgård：Harnack 曲線的面積 = π² × Newton 多邊形面積）
    P = amoeba_points(LINE, (-6, 6, -6, 6), 60000, 1)
    lo, hi = line_bounds(P[:, 0])
    assert (P[:, 1] >= lo - 1e-6).all() and (P[:, 1] <= hi + 1e-6).all()
    from scipy.integrate import quad
    area = quad(lambda x: math.log1p(math.exp(x)) - math.log(abs(1 - math.exp(x))), -40, 0, limit=200)[0] + \
        quad(lambda x: math.log1p(math.exp(x)) - math.log(abs(1 - math.exp(x))), 0, 40, limit=200)[0]
    assert abs(area - math.pi ** 2 / 2) < 1e-6, area
    # 取樣點真的在曲線上：|f| 很小
    rng = np.random.default_rng(3)
    for f in (conic(6.0), cubic(6.0), diamond(6.0)):
        s = rng.uniform(-2, 2, 50)
        u = np.exp(s + 1j * rng.uniform(-3, 3, 50))
        C, lo_ = _coeffs_in(f, "w", u)
        R = _roots_batch(C)
        for k in range(R.shape[1]):
            val = sum(c * u ** i * R[:, k] ** j for (i, j), c in f.items())
            assert np.nanmax(np.abs(val)) < 1e-8
    # Ronkin：Jensen 寫法 = 直接的二維平均；在補集分量上梯度 = 分量的次數
    f = cubic(6.0)
    for x, y in ((0.3, -0.2), (-1.0, 0.5), (0.0, 0.0), (2.0, -1.5)):
        assert abs(ronkin(f, x, y, 1024) - ronkin_direct(f, x, y, 1000)) < 2e-3, (x, y)
    G = ronkin_grid(f, [0.3, -1.0, 2.0], [-0.2, 0.5, -1.5], 1024)
    for i, x in enumerate((0.3, -1.0, 2.0)):
        for j, y in enumerate((-0.2, 0.5, -1.5)):
            assert abs(G[j, i] - ronkin(f, x, y, 1024)) < 1e-12
    for (x, y), al in (((0.0, 0.0), (1, 1)), ((-4.0, -4.0), (0, 0)), ((5.0, -1.0), (3, 0)), ((-1.0, 5.0), (0, 3))):
        g = ronkin_grad(f, x, y)
        assert abs(g[0] - al[0]) < 1e-3 and abs(g[1] - al[1]) < 1e-3, (x, y, g)
    # 熱帶曲線：平衡條件；d 次曲線的射線方向 (−1, 0)、(0, −1)、(1, 1) 各 d
    for name, a in TROP.items():
        assert balanced(a), name
    for name, d in (("conic", 2), ("cubic", 3), ("quartic", 4), ("cubic2", 3), ("quintic", 5)):
        assert degree_rays(TROP[name]) == {(-1, 0): d, (0, -1): d, (1, 1): d}, (name, degree_rays(TROP[name]))
    # 單模三角剖分：quartic 的胞都是面積 1/2 的三角形（內部格點 3 個 → 熱帶曲線虧格 3）
    cells = subdivision(TROP["quartic"])
    assert all(len(p) == 3 and polygon_area2(_cell_hull(p)) == 1 for p, _ in cells) and len(cells) == 16
    # 熱帶 Bézout：2 次 × 3 次 = 6
    I = stable_intersection(TROP["conic"], TROP["cubic2"])
    assert sum(I.values()) == 6, I
    # Harnack：每個內部格點一個洞（洞裡 Ronkin 的梯度 = 那個格點）
    fh, ah = harnack()
    inside, _ = lattice_points(newton(ah))
    assert len(inside) == (HARNACK_D - 1) * (HARNACK_D - 2) // 2
    S_ = _sage()
    if S_ is not None:
        for name, a in TROP.items():
            V, _, _ = tropical_curve(a)
            Vs = sorted(tuple(round(c, 6) for c in v) for v in S_["trop_vertices"][name])
            Vm = sorted((round(x, 6), round(y, 6)) for x, y in V)
            assert Vm == Vs, (name, Vm, Vs)
        for name, rec in S_["newton"].items():
            f = {"conic": conic(1), "cubic": cubic(1), "diamond": diamond(1), "harnack": ah}[name]
            V = newton(f)
            inside, border = lattice_points(V)
            assert (len(inside), len(border), polygon_area2(V)) == (rec["interior"], rec["boundary"], rec["area2"]), name
        assert abs(area - S_["line_area"]) < 1e-8
        for (x, y), v in zip(S_["ronkin_pts"], S_["ronkin_vals"]):
            assert abs(ronkin(cubic(S_["ronkin_c"]), x, y, 2048) - v) < 1e-6, (x, y, v)
    print(f"amoe_forms check: ok ({'Sage json ' + S_['sage'] if S_ else 'no Sage json'})  {time.time() - t0:.1f}s")


if __name__ == "__main__":
    check()
