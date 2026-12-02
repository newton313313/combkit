"""
topo_forms.py —— apostolart 第二批（Apostol《Mathematical Analysis》2e 第 3 章「點集拓撲」）10 張平面作品（11–20）的數學。純 Python＋numpy、mpmath，附 check()。

    LP_P、lp_outline(p, m)、lp_area(p)、lp_area_num(p)     11  ℓᵖ 單位球 |x|ᵖ+|y|ᵖ ≤ 1（p < 1 不是範數）
    svc_components(K)、svc_remaining(k)、svc_label(iv)      12  胖 Cantor 集（Smith–Volterra–Cantor）的補集拆成互斥開區間（定理 3.11）
    harm_isolation(m, n, N)                                 13  P = {(1/m, 1/n)} 的導集 P′、P″、P‴
    orbit_gaps(N)、gap_exponents(N)                         14  {nα mod 1}（α = (√5 − 1)/2）的間隔：三間隔定理，每段都是 αʲ
    bw_points(N)、bw_track(P, depth)                        15  Bolzano–Weierstrass：每次切成 4 塊，取點最多的
    cantor_squares(k)、cantor_bars(k)、base3(x, k)           16  Cantor 塵 C×C 的套疊閉集（Cantor 交集定理）
    lindelof_balls(K)                                       17  Lindelöf：有理中心、有理半徑的球蓋住開集 U
    HB_COVER、greedy_subcover、min_subcover                 18  (0,1) 被 (1/n, 2/n) 覆蓋卻沒有有限子覆蓋；[0,1] 只要 7 個
    METRICS、metric_ball_mask(kind, X, Y, a, r)、ball_area  19  同一個中心、同樣半徑，六種度量的球
    padic_pos(n)、vp(n, p)、padic_dist(x, y)                20  3 進度量的球（超度量：球裡每一點都是中心）

和 SageMath 10.9 對照的數字在 sage_check/topo_forms_sage.json（check() 讀它比對，平常不需要 Sage）。
"""
import json
import math
from fractions import Fraction as Fr
from itertools import combinations
from functools import lru_cache

import mpmath
import numpy as np

from pathlib import Path

SAGE_JSON = Path(__file__).resolve().parent / "sage_check" / "topo_forms_sage.json"
INF = math.inf


# ============================================================== 11 ℓᵖ 單位球
LP_P = [Fr(1, 2), Fr(2, 3), Fr(1), Fr(5, 4), Fr(3, 2), Fr(2), Fr(3), Fr(4), Fr(8), INF]


def lp_norm(v, p):
    v = np.abs(np.asarray(v, float))
    if p == INF:
        return v.max(-1)
    p = float(p)
    return (v ** p).sum(-1) ** (1 / p)


def lp_outline(p, m=1600):
    """|x|ᵖ + |y|ᵖ = 1 的封閉曲線（超橢圓參數式），p = INF 是正方形。"""
    t = np.linspace(0, 2 * np.pi, m, endpoint=False)
    if p == INF:
        c, s = np.cos(t), np.sin(t)
        k = np.maximum(np.abs(c), np.abs(s))
        return np.c_[c / k, s / k]
    e = 2 / float(p)
    c, s = np.cos(t), np.sin(t)
    return np.c_[np.sign(c) * np.abs(c) ** e, np.sign(s) * np.abs(s) ** e]


def lp_area(p):
    """面積 4 Γ(1 + 1/p)² / Γ(1 + 2/p)（p = INF 時是 4）。"""
    if p == INF:
        return 4.0
    p = mpmath.mpf(p.numerator) / p.denominator
    return float(4 * mpmath.gamma(1 + 1 / p) ** 2 / mpmath.gamma(1 + 2 / p))


def lp_area_num(p):
    """第二法：4 ∫₀¹ (1 − xᵖ)^{1/p} dx（mpmath 數值積分）。"""
    if p == INF:
        return 4.0
    q = mpmath.mpf(p.numerator) / p.denominator
    return float(4 * mpmath.quad(lambda x: (1 - x ** q) ** (1 / q), [0, 0.5, 1]))


def lp_e1e2(p):
    """‖e₁ + e₂‖_p = 2^{1/p}；p < 1 時 > 2 = ‖e₁‖ + ‖e₂‖，三角不等式不成立。"""
    return 2.0 ** (1 / float(p))


# ============================================================== 12 胖 Cantor 集的補集（定理 3.11）
SVC_K = 8


def svc_remaining(k):
    """第 k 步之後剩下的 2ᵏ 個閉區間（第 j 步從每段挖掉正中間長 4^{−j} 的開區間）。"""
    segs = [(Fr(0), Fr(1))]
    for j in range(1, k + 1):
        h = Fr(1, 4 ** j) / 2
        nxt = []
        for a, b in segs:
            m = (a + b) / 2
            nxt += [(a, m - h), (m + h, b)]
        segs = nxt
    return segs


def svc_components(K=SVC_K):
    """前 K 步挖掉的開區間 [(a, b, j)]：第 j 步 2^{j−1} 個，長 4^{−j}。它們就是開集 U = [0,1] − C 的成分區間。"""
    out = []
    for j in range(1, K + 1):
        h = Fr(1, 4 ** j) / 2
        for a, b in svc_remaining(j - 1):
            m = (a + b) / 2
            out.append((m - h, m + h, j))
    return sorted(out)


def simplest_between(lo, hi):
    """開區間 (lo, hi)（0 ≤ lo < hi，Fraction）裡分母最小（同分母取分子最小）的有理數：Stern–Brocot 遞迴。"""
    n = lo.numerator // lo.denominator
    if n + 1 < hi:
        return Fr(n + 1)
    lo2, hi2 = lo - n, hi - n
    if lo2 == 0:
        inv = Fr(math.floor(1 / hi2) + 1)
    else:
        inv = simplest_between(1 / hi2, 1 / lo2)
    return n + 1 / inv


def _simplest_brute(lo, hi, qmax=4000):
    for q in range(1, qmax):
        p = math.floor(lo * q) + 1
        if Fr(p, q) < hi:
            return Fr(p, q)
    raise ValueError


SVC_LABEL_LEVELS = 3        # 前 3 層（7 個成分區間）標出裡面最簡單的有理數


# ============================================================== 13 P = {(1/m, 1/n)} 的導集
HARM_N = 70                 # 畫 m, n ≤ 70


def harm_isolation(m, n, N=2000):
    """(1/m, 1/n) 到 P 的其他點（m′, n′ ≤ N）的最近距離（暴力），證明它是孤立點。"""
    a = 1 / np.arange(1, N + 1)
    best = INF
    for mm in range(max(1, m - 2), m + 3):
        d = np.hypot(1 / mm - 1 / m, a - 1 / n)
        if mm == m:
            d[n - 1] = INF
        best = min(best, d.min())
    return best


def harm_isolation_formula(m, n):
    """最近的鄰居在同一行或同一列：min(1/m − 1/(m+1), 1/n − 1/(n+1))。"""
    return min(1 / m - 1 / (m + 1), 1 / n - 1 / (n + 1))


# ============================================================== 14 {nα mod 1} 的間隔
ALPHA = (math.sqrt(5) - 1) / 2
ORBIT_N = list(range(2, 35))     # 33 個圓環，N = 2..34


def orbit_gaps(N, alpha=ALPHA):
    """n = 1..N 的 nα mod 1 放在圓周（長 1）上，相鄰兩點之間的弧長（依位置排序，從最小的點開始）。"""
    x = np.sort(np.mod(np.arange(1, N + 1) * alpha, 1.0))
    return np.diff(np.r_[x, x[0] + 1.0]), x


def _orbit_gaps_mp(N):
    mpmath.mp.dps = 50
    a = (mpmath.sqrt(5) - 1) / 2
    x = sorted(mpmath.frac(n * a) for n in range(1, N + 1))
    g = [x[i + 1] - x[i] for i in range(N - 1)] + [x[0] + 1 - x[-1]]
    return g, a


def gap_exponents(N):
    """每段間隔都是 αʲ：回傳整數 j 的陣列（mpmath 50 位驗證誤差 < 1e−40）。"""
    g, a = _orbit_gaps_mp(N)
    out = []
    for v in g:
        j = int(mpmath.nint(mpmath.log(v) / mpmath.log(a)))
        assert abs(v - a ** j) < mpmath.mpf(10) ** -40, (N, v)
        out.append(j)
    return out


def orbit_ngaps(N):
    return len(set(gap_exponents(N)))


# ============================================================== 15 Bolzano–Weierstrass：二分法
BW_N, BW_DEPTH = 6000, 7


def bw_points(N=BW_N):
    """(cos n, sin 2n)，n = 1..N（落在 8 字形 y = ±2x√(1 − x²) 上）。"""
    n = np.arange(1, N + 1, dtype=float)
    return np.c_[np.cos(n), np.sin(2 * n)]


def bw_track(P, depth=BW_DEPTH):
    """J₁ = [−1,1]²，之後每次切成 4 塊（閉方塊），取點最多的（同樣多依左下、右下、左上、右上）。
    回傳 [(x0, x1, y0, y1, 點數)]，邊界是 Fraction。"""
    x0, x1, y0, y1 = Fr(-1), Fr(1), Fr(-1), Fr(1)
    X, Y = P[:, 0], P[:, 1]
    out = [(x0, x1, y0, y1, len(P))]
    for _ in range(depth - 1):
        xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
        best = None
        for (u0, u1, v0, v1) in ((x0, xm, y0, ym), (xm, x1, y0, ym), (x0, xm, ym, y1), (xm, x1, ym, y1)):
            f0, f1, g0, g1 = float(u0), float(u1), float(v0), float(v1)     # 二進分數，float 精確
            c = int(((X >= f0) & (X <= f1) & (Y >= g0) & (Y <= g1)).sum())
            if best is None or c > best[4]:
                best = (u0, u1, v0, v1, c)
        x0, x1, y0, y1 = best[:4]
        out.append(best)
    return out


def _bw_track_mp(N=BW_N, depth=BW_DEPTH):
    """第二法：mpmath 30 位算點、純 Python 逐點數。"""
    mpmath.mp.dps = 30
    P = [(mpmath.cos(n), mpmath.sin(2 * n)) for n in range(1, N + 1)]
    x0, x1, y0, y1 = Fr(-1), Fr(1), Fr(-1), Fr(1)
    out = [N]
    for _ in range(depth - 1):
        xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
        best = None
        for (u0, u1, v0, v1) in ((x0, xm, y0, ym), (xm, x1, y0, ym), (x0, xm, ym, y1), (xm, x1, ym, y1)):
            fu0, fu1, fv0, fv1 = (mpmath.mpf(t.numerator) / t.denominator for t in (u0, u1, v0, v1))
            c = sum(1 for p, q in P if fu0 <= p <= fu1 and fv0 <= q <= fv1)
            if best is None or c > best[4]:
                best = (u0, u1, v0, v1, c)
        x0, x1, y0, y1 = best[:4]
        out.append(best[4])
    return out


# ============================================================== 16 Cantor 塵與 Cantor 交集定理
CANTOR_K = 5
CANTOR_PT = (Fr(1, 4), Fr(3, 4))


def cantor_bars(k):
    """Cantor 三分集第 k 層的 2ᵏ 個閉區間。"""
    segs = [(Fr(0), Fr(1))]
    for _ in range(k):
        segs = [s for a, b in segs for s in ((a, a + (b - a) / 3), (b - (b - a) / 3, b))]
    return segs


def cantor_squares(k):
    """C_k × C_k：4ᵏ 個邊長 3^{−k} 的閉方塊（左下角）。"""
    B = cantor_bars(k)
    return [(a, c) for a, _ in B for c, _ in B]


def base3(x, k):
    """x ∈ [0,1) 的三進位前 k 位（字串）。"""
    s = ""
    for _ in range(k):
        x *= 3
        d = math.floor(x)
        s += str(d)
        x -= d
    return s


def in_cantor_level(x, k):
    return any(a <= x <= b for a, b in cantor_bars(k))


# ============================================================== 17 Lindelöf：有理球
LIN_K = 7                                   # 第 k 層：中心在 2^{−k}ℤ²、半徑 2^{−k}
LIN_HOLE = (Fr(3, 10), Fr(1, 10), Fr(3, 10))  # 挖掉的閉圓盤（中心 x, y、半徑）


def _lin_inside(px, py, r, S):
    """B(p; r) ⊂ U = {|z| < 1} − 閉圓盤 hole？全部用整數（座標放大 S = 2^K 倍、hole 再放大 10 倍）精確判斷。"""
    hx, hy, hr = LIN_HOLE
    # |p| ≤ 1 − r（r ≤ 1）
    ok = (px * px + py * py) <= (S - r) ** 2
    # |p − c| ≥ hr + r：乘 10 變整數
    dx, dy = 10 * px - int(hx * 10) * S, 10 * py - int(hy * 10) * S
    ok &= dx * dx + dy * dy >= (int(hr * 10) * S + 10 * r) ** 2
    return ok


@lru_cache(maxsize=None)
def lindelof_balls(K=LIN_K):
    """回傳 [(k, 中心 x, 中心 y, 半徑)]（Fraction）：第 k 層的球 B(p; 2^{−k})，p ∈ 2^{−k}ℤ²，
    留下包含於 U、又不被更早（更大）的球包含的。"""
    S = 2 ** K
    kept = []          # 整數座標（單位 1/S）
    out = []
    for k in range(1, K + 1):
        step = S // 2 ** k
        r = step
        g = np.arange(-S, S + 1, step, dtype=np.int64)
        PX, PY = np.meshgrid(g, g)
        PX, PY = PX.ravel(), PY.ravel()
        ok = _lin_inside(PX, PY, r, S)
        PX, PY = PX[ok], PY[ok]
        if kept:
            Kx = np.array([b[0] for b in kept], np.int64)
            Ky = np.array([b[1] for b in kept], np.int64)
            Kr = np.array([b[2] for b in kept], np.int64)
            inner = np.zeros(len(PX), bool)
            for i in range(0, len(PX), 2000):
                dx = PX[i:i + 2000, None] - Kx[None]
                dy = PY[i:i + 2000, None] - Ky[None]
                inner[i:i + 2000] = ((dx * dx + dy * dy) <= (Kr[None] - r) ** 2).any(1)
            PX, PY = PX[~inner], PY[~inner]
        for x, y in zip(PX.tolist(), PY.tolist()):
            kept.append((x, y, r))
            out.append((k, Fr(x, S), Fr(y, S), Fr(r, S)))
    return tuple(out)


def _lindelof_brute(K=LIN_K):
    """第二法：純 Python 整數（座標單位 1/(10·2^K)）逐一判斷，更大的球用 1/4 的格子分桶找（包含 ⇒ 圓心距 < 1/4）。"""
    S = 10 * 2 ** K
    hx, hy, hr = (int(v * S) for v in LIN_HOLE)
    big, grid, counts = [], {}, []
    for k in range(1, K + 1):
        r = S // 2 ** k
        c = 0
        for i in range(-(2 ** k), 2 ** k + 1):
            for j in range(-(2 ** k), 2 ** k + 1):
                x, y = i * r, j * r
                if x * x + y * y > (S - r) ** 2 or (x - hx) ** 2 + (y - hy) ** 2 < (hr + r) ** 2:
                    continue
                cx, cy = (4 * x) // S, (4 * y) // S
                near = big + [q for u in (-1, 0, 1) for v in (-1, 0, 1) for q in grid.get((cx + u, cy + v), ())]
                if any(rr > r and (x - xx) ** 2 + (y - yy) ** 2 <= (rr - r) ** 2 for xx, yy, rr in near):
                    continue
                (big if k == 1 else grid.setdefault((cx, cy), [])).append((x, y, r))
                c += 1
        counts.append(c)
    return counts


def lindelof_counts(K=LIN_K):
    B = lindelof_balls(K)
    return [sum(1 for b in B if b[0] == k) for k in range(1, K + 1)]


def lin_margin(K=LIN_K):
    """證明裡的界：到 U 的邊界距離 d ≥ (1 + 1/√2)·2^{−K} 的點 x，一定被第 K 層以前的某個球蓋住。
    理由：取最近的格點 p ∈ (2^{−K}ℤ)²，|x − p| ≤ 2^{−K}/√2 < r = 2^{−K}，所以 x ∈ B(p; r)；
    又 dist(p, U^c) ≥ d − |x − p| ≥ 2^{−K}，所以 B(p; r) ⊂ U，是候選球。它若被丟掉，是因為包含在一個更大的已留球裡，x 也在那個球裡。"""
    return (1 + 1 / math.sqrt(2)) / 2 ** K


def lin_covered(X, Y, K=LIN_K):
    """X, Y 的每一點是否落在某個留下的（開）球裡。"""
    B = lindelof_balls(K)
    X, Y = np.asarray(X, float).ravel(), np.asarray(Y, float).ravel()
    cov = np.zeros(X.shape, bool)
    o = np.argsort(X)
    Xs = X[o]
    for _, x, y, r in B:
        x, y, r = float(x), float(y), float(r)
        i0, i1 = np.searchsorted(Xs, [x - r, x + r])
        idx = o[i0:i1]
        cov[idx] |= (X[idx] - x) ** 2 + (Y[idx] - y) ** 2 < r * r
    return cov


def lin_dist_boundary(X, Y):
    hx, hy, hr = (float(v) for v in LIN_HOLE)
    return np.minimum(1 - np.hypot(X, Y), np.hypot(X - hx, Y - hy) - hr)


# ============================================================== 18 Heine–Borel
HB_N = 80                                   # (0,1) 上畫 (1/n, 2/n)，n = 2..80
HB_COVER = [(Fr(-1, 10), Fr(1, 10)), (Fr(9, 10), Fr(11, 10))] + [(Fr(1, n), Fr(2, n)) for n in range(2, 41)]


def union_cover(N):
    """(1/n, 2/n)，n = 2..N 的聯集：回傳互斥開區間的串列（應該只有 (1/N, 1) 一段）。"""
    ivs = sorted((Fr(1, n), Fr(2, n)) for n in range(2, N + 1))
    out = [list(ivs[0])]
    for a, b in ivs[1:]:
        if a < out[-1][1]:                  # 開區間：要真的重疊才接得起來
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [tuple(v) for v in out]


def greedy_subcover(intervals, a, b):
    """用開區間蓋住 [a, b]：從 a 開始，每次在蓋住目前這一點的區間裡挑右端最遠的。"""
    x, used = Fr(a), []
    while True:
        cand = [i for i in intervals if i[0] < x < i[1]]
        if not cand:
            raise ValueError(f"{x} 蓋不到")
        best = max(cand, key=lambda i: i[1])
        used.append(best)
        if best[1] > b:
            return used
        x = best[1]


def min_subcover(intervals, a, b):
    """第二法：BFS（每一層是「目前蓋到的最右端」，所有區間都試），最少要幾個。"""
    frontier, steps = {Fr(a)}, 0
    while frontier and steps < 50:
        steps += 1
        nxt = set()
        for x in frontier:
            for i in intervals:
                if i[0] < x < i[1]:
                    if i[1] > b:
                        return steps
                    nxt.add(i[1])
        frontier = nxt
    raise ValueError


def covers_closed(intervals, a, b):
    """這些開區間是否蓋住 [a, b]（端點全部檢查：在所有端點與中點上測）。"""
    pts = {Fr(a), Fr(b)} | {e for i in intervals for e in i if a <= e <= b}
    pts = sorted(pts)
    pts += [(u + v) / 2 for u, v in zip(pts, pts[1:])]
    return all(any(i[0] < p < i[1] for i in intervals) for p in pts)


# ============================================================== 19 六種度量的球
MET_A = (0.3, 0.4)                          # 中心 a，|a| = 1/2
MET_R = (0.25, 0.5, 0.75, 1.0, 1.25)
METRICS = ["l2", "l1", "linf", "ell", "sncf", "discrete"]
MET_AREA1 = {"l2": math.pi, "l1": 2.0, "linf": 4.0, "ell": math.pi / 2, "sncf": math.pi / 4, "discrete": 0.0}


def metric_dist(kind, X, Y, a=MET_A):
    ax, ay = a
    dx, dy = X - ax, Y - ay
    if kind == "l2":
        return np.hypot(dx, dy)
    if kind == "l1":
        return np.abs(dx) + np.abs(dy)
    if kind == "linf":
        return np.maximum(np.abs(dx), np.abs(dy))
    if kind == "ell":
        return np.hypot(dx, 2 * dy)
    if kind == "sncf":                       # 法國鐵路：和原點共線就直走，否則經過巴黎（原點）
        straight = np.hypot(dx, dy)
        col = np.abs(X * ay - Y * ax) < 1e-12
        return np.where(col, straight, np.hypot(X, Y) + math.hypot(ax, ay))
    if kind == "discrete":
        return np.where((dx == 0) & (dy == 0), 0.0, 1.0)
    raise KeyError(kind)


def ball_area(kind, r, a=MET_A):
    """B(a; r) 的面積（公式）。"""
    A = math.hypot(*a)
    if kind == "l2":
        return math.pi * r * r
    if kind == "l1":
        return 2 * r * r
    if kind == "linf":
        return 4 * r * r
    if kind == "ell":
        return math.pi * r * r / 2
    if kind == "sncf":
        return math.pi * max(r - A, 0) ** 2
    if kind == "discrete":
        return 0.0 if r <= 1 else INF
    raise KeyError(kind)


def ball_area_grid(kind, r, n=2000, a=MET_A):
    """第二法：在 [−2, 2]² 的 n×n 格點中心數落在球裡的。"""
    xs = -2 + (np.arange(n) + 0.5) * 4 / n
    X, Y = np.meshgrid(xs, xs)
    return float((metric_dist(kind, X, Y, a) < r).sum()) * (4 / n) ** 2


# ============================================================== 20 3 進度量
PADIC_P, PADIC_D = 3, 6                     # 0..3⁶ − 1 = 728
PADIC_T, PADIC_S = 0.44, 0.54               # 子圓半徑比、子圓心距離比（3 個子圓互不相交、都在母圓裡）
PADIC_TRI = (7, 16, 10)                     # |7 − 16|₃ = 1/9，|7 − 10|₃ = |16 − 10|₃ = 1/3


def vp(n, p=PADIC_P):
    n = abs(n)
    if n == 0:
        return INF
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def padic_dist(x, y, p=PADIC_P):
    v = vp(x - y, p)
    return 0.0 if v == INF else float(p) ** -v


def padic_digits(n, p=PADIC_P, d=PADIC_D):
    return [(n // p ** k) % p for k in range(d)]


def padic_pos(n, p=PADIC_P, d=PADIC_D, R=1.0):
    """第 k 位數字決定第 k 層往哪個子圓走（最低位最先）：n 落在半徑 R t^d 的小圓中心。"""
    c = np.zeros(2)
    rho = R
    for k, dig in enumerate(padic_digits(n, p, d)):
        th = np.pi / 2 + 2 * np.pi * dig / p + (np.pi / p if k % 2 else 0.0)
        c = c + PADIC_S * rho * np.array([np.cos(th), np.sin(th)])
        rho *= PADIC_T
    return c


def padic_discs(p=PADIC_P, d=PADIC_D, R=1.0):
    """[(層 k, 餘數 n mod pᵏ, 圓心, 半徑)]：球 {y : |y − n|_p ≤ p^{−k}} = n + pᵏℤ_p。"""
    out = []
    for k in range(d):
        for r in range(p ** k):
            c = padic_pos(r, p, k, R) if k else np.zeros(2)
            out.append((k, r, c, R * PADIC_T ** k))
    return out


# ============================================================== Sage 對照
def sage_values():
    """和 sage_check/topo_forms_sage.py 同樣的數字，由本模組算。"""
    comps = svc_components()
    lab = [c for c in comps if c[2] <= SVC_LABEL_LEVELS]
    tr = bw_track(bw_points())
    return {
        "lp_area": [round(lp_area(p), 12) for p in LP_P],
        "svc_ncomp": len(comps),
        "svc_len": str(sum(b - a for a, b, _ in comps)),
        "svc_simplest": [str(simplest_between(a, b)) for a, b, _ in lab],
        "orbit_ngaps": [orbit_ngaps(N) for N in ORBIT_N],
        "bw_counts": [t[4] for t in tr],
        "cantor_len": [str(Fr(2, 3) ** k) for k in range(7)],
        "cantor_base3": [base3(CANTOR_PT[0], 12), base3(CANTOR_PT[1], 12)],
        "lin_counts": lindelof_counts(),
        "hb_union": [str(a) + "," + str(b) for a, b in union_cover(HB_N)],
        "hb_greedy": [str(a) + "," + str(b) for a, b in greedy_subcover(HB_COVER, 0, 1)],
        "hb_greedy_covers": covers_closed(greedy_subcover(HB_COVER, 0, 1), 0, 1),
        "met_area1": [round(ball_area(k, 1.0), 12) for k in METRICS],
        "padic_tri": [padic_dist(PADIC_TRI[0], PADIC_TRI[1]), padic_dist(PADIC_TRI[0], PADIC_TRI[2]), padic_dist(PADIC_TRI[1], PADIC_TRI[2])],
        "padic_v": [vp(n) if n else -1 for n in range(1, 82)],
    }


def check_sage():
    if not SAGE_JSON.exists():
        print("（找不到", SAGE_JSON.name, "，Sage 未對照）")
        return False
    S = json.loads(SAGE_JSON.read_text(encoding="utf-8"))["values"]
    M = sage_values()
    for k, v in S.items():
        m = M[k]
        if isinstance(v, list) and v and isinstance(v[0], float):
            assert np.allclose(v, m, rtol=1e-10, atol=1e-12), (k, v, m)
        elif isinstance(v, float):
            assert abs(v - m) < 1e-10, (k, v, m)
        else:
            assert v == m, (k, v, m)
    assert set(S) == set(M), set(S) ^ set(M)
    return True


def check():
    # 11：面積公式 vs 數值積分；p < 1 三角不等式不成立；外框（多邊形）面積
    for p in LP_P:
        assert abs(lp_area(p) - lp_area_num(p)) < 1e-9, p
        P = lp_outline(p, 20000)
        sh = 0.5 * abs(np.dot(P[:, 0], np.roll(P[:, 1], -1)) - np.dot(P[:, 1], np.roll(P[:, 0], -1)))
        assert abs(sh - lp_area(p)) < 2e-3, (p, sh)
        assert np.allclose(lp_norm(P, p), 1.0, atol=1e-9), p
    assert abs(lp_area(Fr(1, 2)) - 2 / 3) < 1e-12 and abs(lp_area(Fr(2)) - math.pi) < 1e-12
    assert lp_e1e2(Fr(1, 2)) == 4.0 and lp_e1e2(Fr(2, 3)) > 2 and lp_e1e2(Fr(1)) == 2.0
    # 12：255 個成分區間互斥、兩兩閉包也不相交（中間一定還有 C 的點）；長度和；剩下的長度
    comps = svc_components()
    assert len(comps) == 2 ** SVC_K - 1
    for (a, b, _), (c, d, _) in zip(comps, comps[1:]):
        assert b < c
    assert sum(b - a for a, b, _ in comps) == Fr(1, 2) * (1 - Fr(1, 2 ** SVC_K))
    assert sum(b - a for a, b in svc_remaining(SVC_K)) == 1 - sum(b - a for a, b, _ in comps)
    for j in range(1, SVC_K + 1):
        L = [b - a for a, b, jj in comps if jj == j]
        assert len(L) == 2 ** (j - 1) and set(L) == {Fr(1, 4 ** j)}
    for a, b, j in comps:
        if j <= SVC_LABEL_LEVELS:
            assert simplest_between(a, b) == _simplest_brute(a, b)
    # 13：(1/m, 1/n) 是孤立點（暴力距離 = 公式）；(1/m, 0) 是聚點（P 裡距離 1/N 的點）
    for m in range(1, 9):
        for n in range(1, 9):
            assert abs(harm_isolation(m, n) - harm_isolation_formula(m, n)) < 1e-15, (m, n)
    # 14：每段間隔都是 αʲ；個數 2 或 3（三間隔定理）；mpmath 與 float 一致
    for N in ORBIT_N:
        J = gap_exponents(N)
        assert len(set(J)) in (2, 3), (N, J)
        g, _ = orbit_gaps(N)
        assert np.allclose(sorted(g), sorted(ALPHA ** np.array(J, float)), atol=1e-12)
        assert abs(g.sum() - 1) < 1e-12
    # 15：浮點 numpy 與 mpmath 逐點數一致；方塊邊長 2/2^k
    tr = bw_track(bw_points())
    assert [t[4] for t in tr] == _bw_track_mp(), [t[4] for t in tr]
    for k, t in enumerate(tr):
        assert t[1] - t[0] == Fr(2, 2 ** k) == t[3] - t[2]
    # 16：(1/4, 3/4) 在每一層的 C_k × C_k 裡；三進位只有 0、2
    for k in range(10):
        assert in_cantor_level(CANTOR_PT[0], k) and in_cantor_level(CANTOR_PT[1], k)
        B = cantor_bars(k)
        assert len(B) == 2 ** k and sum(b - a for a, b in B) == Fr(2, 3) ** k
    assert base3(CANTOR_PT[0], 12) == "02" * 6 and base3(CANTOR_PT[1], 12) == "20" * 6
    # 17：整數向量化與 Fraction 逐一判斷一致；離邊界 ≥ margin 的點都被蓋住
    assert lindelof_counts() == _lindelof_brute()
    xs = np.linspace(-1, 1, 801)
    X, Y = np.meshgrid(xs, xs)
    far = lin_dist_boundary(X, Y) >= lin_margin()
    assert lin_covered(X[far], Y[far]).all()
    # 18：聯集 = (1/N, 1)；貪婪 7 個 = BFS 最少個數；7 個真的蓋住 [0,1]；只用 (1/n, 2/n) 蓋不住 0 附近
    assert union_cover(HB_N) == [(Fr(1, HB_N), Fr(1))]
    G = greedy_subcover(HB_COVER, 0, 1)
    assert len(G) == min_subcover(HB_COVER, 0, 1) == 7 and covers_closed(G, 0, 1)
    assert not covers_closed([(Fr(1, n), Fr(2, n)) for n in range(2, 200)], Fr(1, 1000), Fr(1, 2))
    # 19：面積公式 vs 格點計數
    for k in METRICS:
        for r in (0.5, 1.0):
            if k == "discrete":
                continue
            assert abs(ball_area(k, r) - ball_area_grid(k, r)) < 0.01, (k, r)
    assert all(abs(ball_area(k, 1.0) - MET_AREA1[k]) < 1e-12 for k in METRICS)
    # 20：強三角不等式（暴力）；示範三角形；子圓不相交、在母圓內
    for x, y, z in combinations(range(60), 3):
        assert padic_dist(x, z) <= max(padic_dist(x, y), padic_dist(y, z))
    assert [padic_dist(7, 16), padic_dist(7, 10), padic_dist(16, 10)] == [1 / 9, 1 / 3, 1 / 3]
    assert PADIC_S + PADIC_T < 1 and PADIC_S * math.sqrt(3) > 2 * PADIC_T
    pos = np.array([padic_pos(n) for n in range(PADIC_P ** PADIC_D)])
    D = np.hypot(pos[:, None, 0] - pos[None, :, 0], pos[:, None, 1] - pos[None, :, 1])
    dmin = D[np.triu_indices(len(pos), 1)].min()
    assert dmin > 2 * PADIC_T ** PADIC_D, dmin
    sg = check_sage()
    if sg:
        S = json.loads(SAGE_JSON.read_text(encoding="utf-8"))
        print("topo_forms：Sage 對照", len(S["values"]), "項一致（" + S["sage"] + "）")
    else:
        print("topo_forms：找不到 Sage 結果，只做了本機的兩法核對（Sage 未對照）")
    print("topo_forms：全部驗證通過")


if __name__ == "__main__":
    check()
