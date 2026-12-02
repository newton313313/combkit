"""
billi_forms.py —— 撞球軌跡（billiart）的數學：多邊形撞球（展開法、Fagnano 軌道）、橢圓撞球（焦散線、
Joachimsthal 不變量、Poncelet 閉合）、體育場撞球（Birkhoff 座標、Lyapunov 指數）、Lorentz 氣體（Sinai 撞球展開）、
外撞球（period 圖）。

    reflect(v, n)                        對法向 n 的鏡射
    poly_orbit(V, p, v, n)               多邊形 V（逆時針）裡從 p 沿 v 出發、撞 n 次的折線；回傳 (點, 撞到的邊)
    square_fold(p, q, x0)                正方形裡斜率 p/q 的週期軌道（展開成直線再摺回來，第二種算法）
    fagnano(T)                           銳角三角形的垂足三角形（Fagnano 軌道）
    ell_orbit(p, v, n, a, b)             橢圓 x²/a² + y²/b² = 1 裡的軌跡
    caustic_dir(P, lam, a, b)            從橢圓上的點 P 出發、切共焦二次曲線（參數 λ）的方向（逆時針、向內）
    joachimsthal(q, v, a, b)             J = ⟨v, A q⟩ / |v|（A = diag(1/a², 1/b²)）；沿軌跡不變，J² = λ / (a²b²)
    winding(P)                           折線繞原點轉的總角度
    poncelet_lambda(m, n, a, b)          轉數 m/n 的焦散線參數 λ（用撞 n 次後轉了 2πm 求根；和 Sage 的 Cayley 判準對照）
    poncelet_polygon(lam, phi, n, a, b)  從角度 φ 的點出發的 Poncelet 多邊形
    stadium_hit / stadium_orbit(L, p, v, n)   體育場（半徑 1 的半圓、直邊半長 L）
    stadium_map(L, s, pc)、ellipse_map(a, b, s, pc)   Birkhoff 座標（弧長或角參數 s、cos 角 pc）的撞球映射
    lyapunov(map_, x0, n)                Benettin 法的最大 Lyapunov 指數（每次碰撞）
    lorentz_orbit(r, p, v, n)            三角格（間距 1）上半徑 r 的圓盤的 Lorentz 氣體
    outer_map(V, P)、outer_periods(V, P, nmax)   外撞球 T(p) = 2v − p（多邊形在射線 p→v 的右邊）與週期
    outer_periods_grid(V, X, Y, nmax)    整張格點的週期（快速版，只比相鄰兩條邊）
    PENT_AFF、pent_to_regular(P)         座標在 Q(√5) 裡的仿射正五邊形（外撞球在仿射變換下不變）
    sage_input(path)、check()            核對（含讀 data/billi_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（billiart 的 12 張）
SLOPES = ((0, 1), (1, 1), (1, 2), (2, 3), (1, 3), (3, 4), (2, 5), (3, 5), (1, 4), (4, 5), (3, 7), (5, 8))   # (p, q)：斜率 p/q
TRIANGLES = (((0, 0), (4, 0), (1, 3)), ((0, 0), (5, 0), (2, 4)), ((0, 0), (6, 0), (3, 5)),
             ((0, 0), (5, 0), (3, 3)), ((0, 0), (7, 0), (3, 4)), ((0, 0), (4, 0), (2, 5)))   # 銳角三角形（有理頂點）
ELL = (1.6, 1.0)                     # 橢圓半軸 a、b（a² = 64/25）
ELL_Q = ((-24, 25, 4, 5), (1, -2))   # Sage 精確軌跡的起點 (−24/25, 4/5) 與方向 (1, −2)（向內）
PONCELET_N = (3, 4, 5, 6, 7, 8)
PORISM = ((2, 7), (2, 9), (3, 11), (3, 13))
STADIUM_L = 1.0
LYAP_L = tuple(round(x, 2) for x in np.r_[np.linspace(0.05, 0.5, 10), np.linspace(0.6, 2.4, 10)])
LORENTZ_R = 0.45                    # 三角格的有限視野：√3/4 < r < 1/2
_S = math.sin(2 * math.pi / 5)
PENT = np.array([[math.cos(2 * math.pi * k / 5), math.sin(2 * math.pi * k / 5)] for k in range(5)])
PENT_AFF = PENT * np.array([1.0, 1.0 / _S])          # y 除以 sin(2π/5)：座標都在 Q(√5)
SQUARE = np.array([[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]])
OUTER_START = ((3, 2, 1, 3), (5, 4, 2, 7), (7, 3, -1, 2), (2, 1, 9, 5), (11, 4, 1, 6), (9, 5, -3, 4))   # 起點 (a/b, c/d)


def cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def reflect(v, n):
    n = np.asarray(n, float)
    return v - 2 * np.dot(v, n) / np.dot(n, n) * n


# ---------------------------------------------------------------- 多邊形
def poly_hit(V, p, v, skip=-1):
    k = len(V)
    best = (math.inf, None, -1)
    for i in range(k):
        if i == skip:
            continue
        a, e = V[i], V[(i + 1) % k] - V[i]
        den = cross(v, e)
        if abs(den) < 1e-15:
            continue
        w = a - p
        t, s = cross(w, e) / den, cross(w, v) / den
        if t > 1e-12 and -1e-12 <= s <= 1 + 1e-12 and t < best[0]:
            best = (t, p + t * v, i)
    return best


def poly_orbit(V, p, v, n):
    V = np.asarray(V, float)
    p, v = np.asarray(p, float), np.asarray(v, float)
    pts, edges, skip = [p], [], -1
    for _ in range(n):
        t, q, i = poly_hit(V, p, v, skip)
        if q is None:
            break
        e = V[(i + 1) % len(V)] - V[i]
        v = reflect(v, (e[1], -e[0]))
        p, skip = q, i
        pts.append(q)
        edges.append(i)
    return np.array(pts), edges


def fold(u):
    u = np.mod(u, 2.0)
    return np.where(u <= 1, u, 2 - u)


def square_fold(p, q, x0=0.2, y0=0.0):
    """單位正方形裡方向 (q, p) 的軌道：展開成直線 (x0 + q t, y0 + p t)，t ∈ [0, 2]，在每個整數線上摺回來。"""
    ts = {0.0, 2.0}
    for c, d, w in ((x0, q, 0), (y0, p, 1)):
        if d:
            k0, k1 = math.ceil(min(c, c + 2 * d)), math.floor(max(c, c + 2 * d))
            ts.update((k - c) / d for k in range(k0, k1 + 1) if 0 <= (k - c) / d <= 2)
    ts = np.array(sorted(ts))
    return np.c_[fold(x0 + q * ts), fold(y0 + p * ts)]


def feet(T):
    T = np.asarray(T, float)
    out = []
    for i in range(3):
        a, b, c = T[i], T[(i + 1) % 3], T[(i + 2) % 3]
        e = c - b
        out.append(b + np.dot(a - b, e) / np.dot(e, e) * e)          # 頂點 a 到對邊 bc 的垂足
    return np.array(out)


def fagnano(T):
    """垂足三角形（頂點依序在邊 BC、CA、AB 上）。"""
    return feet(T)


# ---------------------------------------------------------------- 橢圓
def ell_next(p, v, a, b):
    A = np.array([1 / a ** 2, 1 / b ** 2])
    al, be, ga = np.dot(v * A, v), np.dot(p * A, v), np.dot(p * A, p) - 1
    t = (-be + math.sqrt(max(be * be - al * ga, 0.0))) / al
    q = p + t * v
    return q, reflect(v, q * A)


def ell_orbit(p, v, n, a=ELL[0], b=ELL[1]):
    p, v = np.asarray(p, float), np.asarray(v, float)
    pts, vs = [p], [v]
    for _ in range(n):
        p, v = ell_next(p, v, a, b)
        pts.append(p)
        vs.append(v)
    return np.array(pts), np.array(vs)


def joachimsthal(q, v, a=ELL[0], b=ELL[1]):
    return (v[0] * q[0] / a ** 2 + v[1] * q[1] / b ** 2) / math.hypot(*v)


def caustic_dir(P, lam, a=ELL[0], b=ELL[1]):
    """切共焦曲線 x²/(a² − λ) + y²/(b² − λ) = 1 的方向：vᵀ (D P Pᵀ D − g D) v = 0，取向內且逆時針轉的那個。"""
    P = np.asarray(P, float)
    D = np.diag([1 / (a * a - lam), 1 / (b * b - lam)])
    g = P @ D @ P - 1
    M = np.outer(D @ P, D @ P) - g * D
    cands = []
    if abs(M[1, 1]) < 1e-14:
        cands.append(np.array([0.0, 1.0]))
        if abs(M[0, 1]) > 1e-14:
            cands.append(np.array([1.0, -M[0, 0] / (2 * M[0, 1])]))
    else:
        disc = math.sqrt(max(M[0, 1] ** 2 - M[0, 0] * M[1, 1], 0.0))
        for s in (1, -1):
            cands.append(np.array([1.0, (-M[0, 1] + s * disc) / M[1, 1]]))
    A = np.array([1 / a ** 2, 1 / b ** 2])
    for c in cands:
        for s in (1, -1):
            v = s * c / np.linalg.norm(c)
            if np.dot(v, A * P) < -1e-12 and cross(P, v) > 0:
                return v
    raise ValueError("no inward ccw tangent")


def winding(P):
    z = P[:, 0] + 1j * P[:, 1]
    return float(np.sum(np.mod(np.angle(z[1:] / z[:-1]), 2 * math.pi)))


def poncelet_polygon(lam, phi, n, a=ELL[0], b=ELL[1]):
    P0 = np.array([a * math.cos(phi), b * math.sin(phi)])
    return ell_orbit(P0, caustic_dir(P0, lam, a, b), n, a, b)[0]


def poncelet_lambda(m, n, a=ELL[0], b=ELL[1]):
    """橢圓焦散線（0 < λ < b²）中撞 n 次剛好轉 m 圈的 λ。"""
    f = lambda lam: winding(poncelet_polygon(lam, math.pi / 2, n, a, b)) - 2 * math.pi * m   # noqa: E731
    return brentq(f, 1e-9, b * b * (1 - 1e-9), xtol=1e-15, rtol=1e-15)


def ellipse_map(a, b, s, pc):
    """Birkhoff 座標：s = 角參數（點 (a cos s, b sin s)），pc = cos(出射方向與逆時針切線的夾角)。"""
    q = np.array([a * math.cos(s), b * math.sin(s)])
    T = np.array([-a * math.sin(s), b * math.cos(s)])
    T /= np.linalg.norm(T)
    N = np.array([-T[1], T[0]])                      # 逆時針切線左轉 90° 是向內
    v = pc * T + math.sqrt(max(1 - pc * pc, 0.0)) * N
    q2, v2 = ell_next(q, v, a, b)
    s2 = math.atan2(q2[1] / b, q2[0] / a) % (2 * math.pi)
    T2 = np.array([-a * math.sin(s2), b * math.cos(s2)])
    T2 /= np.linalg.norm(T2)
    return s2, float(np.dot(v2, T2))


# ---------------------------------------------------------------- 體育場
def stadium_hit(L, p, v):
    best = (math.inf, None, None)
    for yy in (-1.0, 1.0):
        if abs(v[1]) > 1e-15:
            t = (yy - p[1]) / v[1]
            x = p[0] + t * v[0]
            if t > 1e-10 and abs(x) <= L + 1e-12 and t < best[0]:
                best = (t, np.array([x, yy]), np.array([0.0, -yy]))
    for cx in (-L, L):
        w = p - np.array([cx, 0.0])
        bb, cc = np.dot(w, v), np.dot(w, w) - 1
        d = bb * bb - cc
        if d < 0:
            continue
        t = -bb + math.sqrt(d)
        q = p + t * v
        if t > 1e-10 and (q[0] - cx) * np.sign(cx if cx else 1) >= -1e-12 and t < best[0]:
            best = (t, q, np.array([cx, 0.0]) - q)
    return best


def stadium_orbit(L, p, v, n):
    p, v = np.asarray(p, float), np.asarray(v, float) / np.linalg.norm(v)
    pts = [p]
    for _ in range(n):
        t, q, nn = stadium_hit(L, p, v)
        v = reflect(v, nn)
        p = q
        pts.append(q)
    return np.array(pts)


def stadium_point(L, s):
    """弧長 s（從 (−L, −1) 逆時針）→ (點, 單位逆時針切線)。"""
    per = 4 * L + 2 * math.pi
    s = s % per
    if s < 2 * L:
        return np.array([-L + s, -1.0]), np.array([1.0, 0.0])
    s -= 2 * L
    if s < math.pi:
        th = -math.pi / 2 + s
        return np.array([L + math.cos(th), math.sin(th)]), np.array([-math.sin(th), math.cos(th)])
    s -= math.pi
    if s < 2 * L:
        return np.array([L - s, 1.0]), np.array([-1.0, 0.0])
    th = math.pi / 2 + (s - 2 * L)
    return np.array([-L + math.cos(th), math.sin(th)]), np.array([-math.sin(th), math.cos(th)])


def stadium_s(L, q):
    x, y = q
    if x > L:
        return 2 * L + math.atan2(y, x - L) + math.pi / 2
    if x < -L:
        return 4 * L + math.pi + ((math.atan2(y, x + L) - math.pi / 2) % (2 * math.pi))
    if y < 0:
        return x + L
    return 2 * L + math.pi + (L - x)


def stadium_map(L, s, pc):
    q, T = stadium_point(L, s)
    N = np.array([-T[1], T[0]])
    v = pc * T + math.sqrt(max(1 - pc * pc, 0.0)) * N
    q2 = q + 1e-13 * N
    t, q3, nn = stadium_hit(L, q2, v)
    v2 = reflect(v, nn)
    s2 = stadium_s(L, q3)
    _, T2 = stadium_point(L, s2)
    return s2, float(np.dot(v2, T2))


def lyapunov(map_, x0, n=4000, d0=1e-7, period=None, burn=50):
    """Benettin：沿軌道把小擾動往前推、每步重新歸一化，平均 log 伸長率。period：s 的週期（相減時取最近的）。"""
    s, p = x0
    for _ in range(burn):
        s, p = map_(s, p)
    u = np.array([1.0, 1.0]) / math.sqrt(2)
    acc = 0.0
    for _ in range(n):
        s1, p1 = map_(s, p)
        pp = min(max(p + d0 * u[1], -1 + 1e-12), 1 - 1e-12)
        s2, p2 = map_(s + d0 * u[0], pp)
        ds = s2 - s1
        if period:
            ds = (ds + period / 2) % period - period / 2
        w = np.array([ds, p2 - p1]) / d0
        nw = np.linalg.norm(w)
        acc += math.log(nw)
        u = w / nw
        s, p = s1, p1
    return acc / n


# ---------------------------------------------------------------- Lorentz 氣體
def lattice_pt(i, j):
    return np.array([i + 0.5 * j, j * math.sqrt(3) / 2])


def lorentz_orbit(r, p, v, n):
    p, v = np.asarray(p, float), np.asarray(v, float) / np.linalg.norm(v)
    pts, hits, last = [p], [], None
    h = math.sqrt(3) / 2
    for _ in range(n):
        j0 = int(round(p[1] / h))
        i0 = int(round(p[0] - 0.5 * j0))
        best = (math.inf, None, None)
        for dj in range(-3, 4):
            for di in range(-3, 4):
                key = (i0 + di, j0 + dj)
                if key == last:
                    continue
                c = lattice_pt(*key)
                w = p - c
                bb, cc = np.dot(w, v), np.dot(w, w) - r * r
                d = bb * bb - cc
                if d < 0:
                    continue
                t = -bb - math.sqrt(d)
                if 1e-10 < t < best[0]:
                    best = (t, key, c)
        t, key, c = best
        assert key is not None, "free path longer than the search window"
        q = p + t * v
        v = reflect(v, q - c)
        p, last = q, key
        pts.append(q)
        hits.append(key)
    return np.array(pts), hits


# ---------------------------------------------------------------- 外撞球
def outer_map(V, P):
    """T(p) = 2v − p：v 是使整個多邊形落在射線 p → v 右邊的頂點（P 可以是 (N, 2)）。"""
    V = np.asarray(V, float)
    P = np.atleast_2d(np.asarray(P, float))
    D = V[None, :, :] - P[:, None, :]                              # (N, k, 2)
    C = D[:, :, None, 0] * D[:, None, :, 1] - D[:, :, None, 1] * D[:, None, :, 0]   # cross(d_i, d_j)
    ok = (C <= 1e-12).all(axis=2)                                   # 其他頂點都在 d_i 的右邊
    k = np.argmax(ok, axis=1)
    return 2 * V[k] - P, k


def outer_periods(V, P, nmax=600, tol=1e-9):
    P0 = np.atleast_2d(np.asarray(P, float))
    X = P0.copy()
    per = np.zeros(len(P0), int)
    for n in range(1, nmax + 1):
        X, _ = outer_map(V, X)
        hit = (per == 0) & (np.abs(X - P0).max(axis=1) < tol * (1 + np.abs(P0).max(axis=1)))
        per[hit] = n
    return per


def outer_periods_grid(V, X, Y, nmax=400, tol=1e-8):
    """整張格點的週期（快速版：T 的頂點只看相鄰兩條邊的直線，W_k = {E_k ≤ 0, E_(k−1) ≥ 0}，E_j(p) = (V_(j+1) − V_j) × (p − V_j)）。
    多邊形裡面的點和 nmax 步內沒回來的點都是 0。已經找到週期的點不再迭代。"""
    V = np.asarray(V, float)
    E = np.roll(V, -1, 0) - V
    x0, y0 = np.asarray(X, float).ravel(), np.asarray(Y, float).ravel()
    S0 = E[:, 0][None, :] * (y0[:, None] - V[:, 1][None, :]) - E[:, 1][None, :] * (x0[:, None] - V[:, 0][None, :])
    per = np.zeros(len(x0), np.int32)
    act = np.flatnonzero(~(S0 >= 0).all(axis=1))
    x, y = x0[act].copy(), y0[act].copy()
    for n in range(1, nmax + 1):
        S = E[:, 0][None, :] * (y[:, None] - V[:, 1][None, :]) - E[:, 1][None, :] * (x[:, None] - V[:, 0][None, :])
        kk = np.argmax((S <= 0) & (np.roll(S, 1, axis=1) >= 0), axis=1)
        x, y = 2 * V[kk, 0] - x, 2 * V[kk, 1] - y
        xa, ya = x0[act], y0[act]
        hit = np.abs(x - xa) + np.abs(y - ya) < tol * (1 + np.abs(xa) + np.abs(ya))
        if hit.any():
            per[act[hit]] = n
            keep = ~hit
            act, x, y = act[keep], x[keep], y[keep]
        if not len(act):
            break
    return per.reshape(np.shape(X))


def pent_to_regular(P):
    return np.asarray(P, float) * np.array([1.0, _S])


# ---------------------------------------------------------------- 核對
def sage_input(path):
    data = {"triangles": [list(map(list, t)) for t in TRIANGLES], "ell_a2": [64, 25], "ell_b2": [1, 1],
            "ell_start": list(ELL_Q[0]), "ell_dir": list(ELL_Q[1]), "ell_bounces": 10,
            "poncelet_n": sorted(set(PONCELET_N) | {n for _, n in PORISM}), "outer_start": [list(s) for s in OUTER_START], "outer_nmax": 4000}
    Path(path).write_text(json.dumps(data), encoding="utf-8")


def _sage():
    p = DATA / "billi_forms_sage.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def ell_exact_start():
    (a1, a2, b1, b2), d = ELL_Q
    return np.array([a1 / a2, b1 / b2]), np.array(d, float)


def check():
    import time
    t0 = time.time()
    a, b = ELL
    # 正方形：模擬 = 展開後摺回來（兩種算法），週期軌道撞 2(p + q) 次
    sq = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
    for p, q in SLOPES[1:]:
        F = square_fold(p, q, 0.2137, 0.0)
        Pm, _ = poly_orbit(sq, (0.2137, 0.0), (q, p), 2 * (p + q))
        assert len(F) == 2 * (p + q) + 1, (p, q, len(F))
        assert np.allclose(Pm, F, atol=1e-9), (p, q)
        assert np.allclose(Pm[-1], Pm[0], atol=1e-9)
    # Fagnano：垂足三角形是 3 週期的撞球軌道
    for T in TRIANGLES:
        T = np.array(T, float)
        for i in range(3):
            u, w = T[(i + 1) % 3] - T[i], T[(i + 2) % 3] - T[i]
            assert np.dot(u, w) > 0                                   # 銳角
        F = fagnano(T)
        Pm, _ = poly_orbit(T, F[0], F[1] - F[0], 3)
        assert np.allclose(Pm[:3], F, atol=1e-9) and np.allclose(Pm[3], F[0], atol=1e-9)
    # 橢圓：Joachimsthal 不變，J² = λ/(a²b²)
    for lam in (0.3, 0.7, 1.6, 2.2):
        P0 = np.array([0.0, b])
        v = caustic_dir(P0, lam)
        Q, Vs = ell_orbit(P0, v, 60)
        J = [joachimsthal(q, vv) for q, vv in zip(Q, Vs)]
        assert np.allclose(np.abs(J), abs(J[0]), atol=1e-10) and abs(J[0] ** 2 - lam / (a * a * b * b)) < 1e-12
        # 每條弦都切焦散線：直線到焦散線的「切」條件
        D = np.diag([1 / (a * a - lam), 1 / (b * b - lam)])
        for q, vv in zip(Q[:-1], Vs[:-1]):
            g = q @ D @ q - 1
            assert abs((q @ D @ vv) ** 2 - g * (vv @ D @ vv)) < 1e-8
    # Poncelet：轉數 m/n 的 λ，換起點也閉合（閉合定理）
    for n in PONCELET_N:
        lam = poncelet_lambda(1, n)
        for phi in (0.3, 1.1, 2.9, 4.4):
            Pg = poncelet_polygon(lam, phi, n)
            assert np.allclose(Pg[-1], Pg[0], atol=1e-8), (n, phi)
    # 圓（a = b = R）時 n = 3 的焦散線半徑 R/2：λ = R² − R²/4
    lc = poncelet_lambda(1, 3, 1.0 + 1e-9, 1.0)
    assert abs(lc - 0.75) < 1e-6, lc
    # 橢圓的 Birkhoff 映射保持 J（第二種寫法）
    s, pc, J0 = 0.4, 0.3, None
    for _ in range(30):
        q = np.array([a * math.cos(s), b * math.sin(s)])
        T = np.array([-a * math.sin(s), b * math.cos(s)])
        T /= np.linalg.norm(T)
        v = pc * T + math.sqrt(1 - pc * pc) * np.array([-T[1], T[0]])
        J = abs(joachimsthal(q, v))
        J0 = J if J0 is None else J0
        assert abs(J - J0) < 1e-10
        s, pc = ellipse_map(a, b, s, pc)
    # 體育場：碰撞點在邊界上、Birkhoff 映射往返一致；Lyapunov > 0（體育場）且 ≈ 0（橢圓）
    L = STADIUM_L
    Pst = stadium_orbit(L, (0.1, 0.2), (0.7, 0.3), 200)
    for q in Pst[1:]:
        if abs(q[0]) <= L:
            assert abs(abs(q[1]) - 1) < 1e-9
        else:
            assert abs(math.hypot(abs(q[0]) - L, q[1]) - 1) < 1e-9
    for s in (0.3, 1.7, 3.0, 5.5, 7.1):
        q, T = stadium_point(L, s)
        assert abs(stadium_s(L, q) - s % (4 * L + 2 * math.pi)) < 1e-9, s
    lam_st = lyapunov(lambda s_, p_: stadium_map(L, s_, p_), (0.7, 0.2), 3000, period=4 * L + 2 * math.pi)
    lam_st2 = lyapunov(lambda s_, p_: stadium_map(L, s_, p_), (3.9, -0.55), 3000, period=4 * L + 2 * math.pi)
    lam_el = lyapunov(lambda s_, p_: ellipse_map(a, b, s_, p_), (0.7, 0.2), 3000, period=2 * math.pi)
    assert lam_st > 0.3 and abs(lam_st - lam_st2) < 0.15 * lam_st, (lam_st, lam_st2)
    assert abs(lam_el) < 0.02, lam_el
    # Lorentz 氣體：碰撞點在圓上；有限視野（自由路徑有上限，搜尋窗 ±3 格夠用）
    Pl, H = lorentz_orbit(LORENTZ_R, (0.5, 0.29), (0.8, 0.35), 500)
    for q, key in zip(Pl[1:], H):
        assert abs(np.linalg.norm(q - lattice_pt(*key)) - LORENTZ_R) < 1e-9
    assert np.linalg.norm(np.diff(Pl[1:], axis=0), axis=1).max() < 1.5
    # 外撞球：|T(p) − v| = |p − v|（v 是中點）；正方形（格多邊形）的軌道都是週期的
    X = np.array([[2.3, 0.7], [-1.9, 2.2], [0.4, -3.1]])
    Y, k = outer_map(SQUARE, X)
    assert np.allclose((X + Y) / 2, SQUARE[k])
    assert (outer_periods(SQUARE, np.random.default_rng(1).uniform(-4, 4, (50, 2)), 400) > 0).all()
    starts = np.array([[a1 / a2, c1 / c2] for a1, a2, c1, c2 in OUTER_START])
    per = outer_periods(PENT_AFF, starts, 4000)
    # 快速版 = 一般版；仿射正五邊形與正五邊形的週期相同（外撞球和仿射變換可交換）
    G = np.random.default_rng(5).uniform(-5, 5, (400, 2))
    pg = outer_periods_grid(PENT, G[:, 0], G[:, 1], 300)
    pa = outer_periods(PENT, G, 300)
    inside = (cross(np.roll(PENT, -1, 0)[None] - PENT[None], G[:, None, :] - PENT[None]) >= 0).all(axis=1)
    assert (pg[~inside] == pa[~inside]).all() and (pg[inside] == 0).all()
    assert (outer_periods(PENT_AFF, G[~inside] / np.array([1.0, _S]), 300) == pa[~inside]).all()
    S_ = _sage()
    if S_ is not None:
        # Poncelet：我的 λ（撞 n 次後轉 1 圈）是 Sage 用 Cayley 判準精確算的根
        for n in PONCELET_N:
            roots = S_["cayley_roots"][str(n)]
            lam = poncelet_lambda(1, n)
            assert min(abs(lam - r) for r in roots) < 1e-9, (n, lam, roots)
        for m, n in PORISM:
            lam = poncelet_lambda(m, n)
            assert min(abs(lam - r) for r in S_["cayley_roots"][str(n)]) < 1e-9, (m, n)
        # 橢圓的精確軌跡（有理數）與 Joachimsthal 精確不變
        p0, d0 = ell_exact_start()
        Q, _ = ell_orbit(p0, d0, len(S_["ell_points"]) - 1)
        assert np.allclose(Q, np.array(S_["ell_points"]), atol=1e-9)
        assert S_["ell_J2_constant"]
        assert abs(joachimsthal(p0, d0) ** 2 - S_["ell_J2"]) < 1e-12
        # Fagnano：垂足（有理數）與反射律
        for T, rec in zip(TRIANGLES, S_["fagnano"]):
            assert np.allclose(fagnano(T), np.array(rec["feet"]), atol=1e-12)
            assert rec["reflects"]
        # 外撞球的週期（Sage 在 Q(√5) 裡精確算）
        assert list(map(int, per)) == S_["outer_periods"], (list(per), S_["outer_periods"])
        assert list(map(int, outer_periods(SQUARE, starts, 4000))) == S_["outer_periods_square"]
    print(f"billi_forms check: ok ({'Sage json ' + S_['sage'] if S_ else 'no Sage json'})  {time.time() - t0:.1f}s")


if __name__ == "__main__":
    check()
