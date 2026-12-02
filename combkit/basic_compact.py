"""
basic_compact.py（由 armstrong_bt 的 codes\\utils\\bt_compact.py 同步）—— Armstrong《Basic Topology》第 3 章 Compactness and connectedness 的數學（純 Python＋numpy，不 import manim）

（相對路徑以 manim\\projects\\armstrong_bt\\codes\\ 為基準。場景記作 BK：from utils import basic_compact as BK。）
畫面上的每一個數字都由這裡算，場景 assert 後再畫。區間一律用 (lo, hi, lo_closed, hi_closed)，數值用 Fraction。

一、開覆蓋（§3.1）
    BOOK_COVER：書 p. 43 的 [0,1] 開覆蓋 [0, 1/10)、(1/3, 1]、(1/(n+2), 1/n)（n ≥ 2，取到 n ≤ 40 當「無限」的代表）
    BOOK_SUB：書上挑的有限子覆蓋（n = 2..9，共 10 個）；covers(intervals, lo, hi) 檢查是否蓋住 [lo, hi]；is_minimal(…)：拿掉任何一個就蓋不住
    must_keep(intervals)：每個成員「只有它蓋得到」的見證點（例：1/k 只在 n = k − 1 那一段裡）
    open_01_cover(N)：(0,1) 的開覆蓋 (1/n, 1)，n = 2..N；沒有有限子覆蓋（最小的左端 1/N 外面還有點）
    INT_BALLS：平面上整數點為中心的單位開球；拿掉任何一顆，球心就沒被蓋到（其他球心距離 ≥ 1）
二、Heine–Borel（§3.2，定理 3.3）
    CREEP_COVER：一個不規則的 [0,1] 開覆蓋（8 段）；creep(cover)：「往前爬」——每次從目前的點往右能到多遠，回傳 [(位置, 用到的段)]
    bisect_bad(k)：(0,1] 上的覆蓋 {(1/n, 2)} 沒有有限子覆蓋，二分法每次都留左半 Iₙ = (0, 1/2ⁿ⁻¹]，交集是空的（缺了 0）
    bound_cover(f, a, b, centres)：p. 46 的證明：每個 xᵢ 一個鄰域 |f(x′) − f(xᵢ)| < 1，回傳 (各鄰域, 界 max|f(xᵢ)| + 1)；BOUND_EX：f = x²、[0, 2]、中心 0, 0.5, 1, 1.5, 2
三、緊緻空間的性質（§3.3，定理 3.4–3.11）
    BIJ_NOT_HOMEO：兩點的離散空間 → 兩點的不分明空間，恆等映射一對一、映成、連續，反函數不連續（問題 6：Hausdorff 不能拿掉）
    lebesgue_number(intervals, lo, hi, n)：一維開覆蓋的 Lebesgue 數（min_x max_U 到 U 的邊界的距離，取樣）；BOOK_SUB 的值
    far_points(k)：𝔼² 裡相距 ≥ 1、往外跑的 k 個點（沒有極限點 ⇒ 不緊緻）
    COMPACT_Q：問題 5 的五個空間是否緊緻
四、乘積空間（§3.4，定理 3.12–3.16）
    TUBE_COVER：[0,1]² 的一族開矩形（基本開集 U × V）；tube(cover, xs)：對每個 x 找蓋住 {x} × Y 的有限個矩形、Uˣ = 它們 x 區間的交；
      再挑有限個 Uˣ 蓋住 X → 回傳 dict(strips=[(x, Uˣ, 用到的矩形)], total)；check_cover_2d(rects) 用格點檢查蓋滿
五、連通（§3.5，定理 3.17–3.27）
    components_minus(points)：ℝ 去掉有限點後的連通塊（區間列表）；E1 − S⁰ → 3 塊；sphere_complement(n) → 2
    irrational_between(p, q) = p + (q − p)/√2（ℚ 完全不連通的見證）
    bisect_root(f, a, b, steps)：中間值定理（問題 33）：x³ − x − 1 在 [1, 2] 的根 ≈ 1.3247
    INTERVAL_EX：哪些子集是區間（定理 3.19）
六、道路連通（§3.6，定理 3.28–3.30）
    sine_zeros(eps)：sin(1/x) 在 (eps, 1] 的零點個數 = ⌊1/(π eps)⌋（拓撲學家的正弦曲線越靠近 y 軸擺得越快）
    sine_curve(n)：取樣點；concat_path(alpha, beta)：γ(t) = α(2t)、β(2t − 1)
    grid_path_components(cells)：格子拼成的開集裡的道路連通塊（定理 3.30 的離散示意）
七、單點緊緻化（問題 17–18）
    to_sphere(R)：平面上半徑 R 的點經球極投影的反函數，z 座標 (R² − 1)/(R² + 1) → 1（越遠越靠近北極）
    NOT_LOCALLY_CONN：X = {0} ∪ {1/n}（問題 34）；component_of_zero(eps)：0 的 eps 鄰域裡 0 所在的連通塊只有 {0}
八、Sage 對照：check() 讀 sage_check/bt_compact_sage.json（在 sage_check\\ 裡 sage_run.bat bt_compact_sage.py 產生）
"""
import json
import math
from fractions import Fraction as F
from pathlib import Path

import numpy as np

SAGE_DIR = Path(__file__).resolve().parent / "data"


# =============================================================================
# 一、開覆蓋
# =============================================================================
def iv(lo, hi, lc=False, hc=False):
    return (F(lo), F(hi), lc, hc)


def contains(i, x):
    lo, hi, lc, hc = i
    return (lo < x or (lc and x == lo)) and (x < hi or (hc and x == hi))


BOOK_COVER = [iv(0, F(1, 10), True, False), iv(F(1, 3), 1, False, True)] + [iv(F(1, n + 2), F(1, n)) for n in range(2, 41)]
BOOK_SUB = [iv(0, F(1, 10), True, False), iv(F(1, 3), 1, False, True)] + [iv(F(1, n + 2), F(1, n)) for n in range(2, 10)]


def covers(intervals, lo=F(0), hi=F(1)):
    """[lo, hi] 是否被這些區間蓋住：檢查所有端點與相鄰端點的中點。"""
    pts = {F(lo), F(hi)}
    for a, b, _, _ in intervals:
        for p in (a, b):
            if lo <= p <= hi:
                pts.add(p)
    pts = sorted(pts)
    tests = pts + [(pts[i] + pts[i + 1]) / 2 for i in range(len(pts) - 1)]
    return all(any(contains(i, x) for i in intervals) for x in tests)


def is_minimal(intervals, lo=F(0), hi=F(1)):
    return covers(intervals, lo, hi) and all(not covers(intervals[:k] + intervals[k + 1:], lo, hi) for k in range(len(intervals)))


def must_keep(intervals, lo=F(0), hi=F(1)):
    """每一段一個「只有它蓋得到」的點（端點或中點中找），找不到就 None。"""
    pts = {F(lo), F(hi)}
    for a, b, _, _ in intervals:
        pts.update(p for p in (a, b) if lo <= p <= hi)
    pts = sorted(pts)
    tests = pts + [(pts[i] + pts[i + 1]) / 2 for i in range(len(pts) - 1)]
    out = []
    for k, I in enumerate(intervals):
        w = next((x for x in tests if contains(I, x) and not any(contains(J, x) for j, J in enumerate(intervals) if j != k)), None)
        out.append(w)
    return out


def open_01_cover(N):
    return [iv(F(1, n), 1) for n in range(2, N + 1)]


INT_BALLS = [(i, j) for i in range(-3, 4) for j in range(-2, 3)]


def ball_center_uncovered(c, balls=INT_BALLS):
    return all(math.hypot(c[0] - b[0], c[1] - b[1]) >= 1 for b in balls if b != c)


# =============================================================================
# 二、Heine–Borel
# =============================================================================
CREEP_COVER = [iv(F(-1, 10), F(18, 100)), iv(F(1, 10), F(31, 100)), iv(F(25, 100), F(40, 100)), iv(F(22, 100), F(58, 100)),
               iv(F(50, 100), F(66, 100)), iv(F(60, 100), F(81, 100)), iv(F(70, 100), F(95, 100)), iv(F(88, 100), F(11, 10))]


def creep(cover, a=F(0), b=F(1)):
    """從 a 出發：在含目前位置 x 的段裡挑右端最遠的，跳到它的右端（右端是開的，下一段要含它）。"""
    x, used, steps = F(a), [], []
    while True:
        cand = [k for k, I in enumerate(cover) if contains(I, x)]
        if not cand:
            raise ValueError("蓋不住")
        k = max(cand, key=lambda j: cover[j][1])
        used.append(k)
        steps.append((x, k))
        if cover[k][1] > b:
            return steps
        x = cover[k][1]


def bisect_bad(k):
    """(0,1] 的覆蓋 {(1/n, 2)}：左半 (0, 1/2^m] 總是需要無限多段 → 每次選左半。回傳各 Iₙ 的右端 1/2^{n−1}。"""
    return [F(1, 2 ** (n - 1)) for n in range(1, k + 1)]


def bound_cover(f, a, b, centres, grid=4001):
    xs = np.linspace(a, b, grid)
    nbhd = []
    for c in centres:
        ok = np.abs(f(xs) - f(c)) < 1
        lo = hi = int(np.argmin(np.abs(xs - c)))
        while lo > 0 and ok[lo - 1]:
            lo -= 1
        while hi < grid - 1 and ok[hi + 1]:
            hi += 1
        nbhd.append((float(xs[lo]), float(xs[hi])))
    return nbhd, max(abs(f(c)) for c in centres) + 1


BOUND_EX = dict(f=lambda x: x * x, a=0.0, b=2.0, centres=[0.0, 0.5, 1.0, 1.5, 2.0])


# =============================================================================
# 三、緊緻空間的性質
# =============================================================================
BIJ_NOT_HOMEO = dict(X_opens=[frozenset(), frozenset({0}), frozenset({1}), frozenset({0, 1})],
                     Y_opens=[frozenset(), frozenset({0, 1})])


def lebesgue_number(intervals, lo=0.0, hi=1.0, n=20001):
    xs = np.linspace(lo, hi, n)
    best = np.zeros(n)
    for a, b, lc, hc in intervals:
        a, b = float(a), float(b)
        left = np.where(lc & (a <= lo), np.inf, xs - a) if lc else xs - a
        right = (b - xs) if not hc else np.where(b >= hi, np.inf, b - xs)
        inside = (xs > a) | ((xs == a) & lc)
        inside &= (xs < b) | ((xs == b) & hc)
        d = np.where(inside, np.minimum(left, right), 0.0)
        best = np.maximum(best, d)
    return float(np.min(best))


def far_points(k):
    return [(float(i), 0.0) for i in range(k)]


COMPACT_Q = [("有理數 ℚ", False), ("Sⁿ 去掉有限個點", False), ("環面挖掉一個開圓盤", True), ("Klein 瓶", True),
             ("Möbius 帶去掉邊界圓", False)]


# =============================================================================
# 四、乘積空間
# =============================================================================
def _tube_cover():
    out = []
    for i in range(9):
        for j in range(7):
            cx, cy = i / 8, j / 6
            out.append((cx - 0.18, cx + 0.18, cy - 0.24, cy + 0.24))       # (x0, x1, y0, y1)，開矩形
    return out


TUBE_COVER = _tube_cover()


def _cover_1d(intervals, lo, hi):
    """貪心：用最少的開區間蓋住 [lo, hi]（區間超出端點視為在子空間裡開）。回傳編號。"""
    x, used = lo, []
    while True:
        cand = [k for k, (a, b) in enumerate(intervals) if a < x < b or (a < x and x <= lo + 1e-15 and a <= lo)]
        cand = [k for k, (a, b) in enumerate(intervals) if a < x < b or (x == lo and a < lo)] if not cand else cand
        k = max(cand, key=lambda j: intervals[j][1])
        used.append(k)
        if intervals[k][1] > hi:
            return used
        x = intervals[k][1]


def tube(cover=TUBE_COVER, xs=None):
    xs = [i / 8 for i in range(9)] if xs is None else xs
    strips = {}
    for x in xs:
        rect_ids = [k for k, r in enumerate(cover) if r[0] < x < r[1]]
        ys = [(cover[k][2], cover[k][3]) for k in rect_ids]
        used = [rect_ids[u] for u in _cover_1d(ys, 0.0, 1.0)]
        Ux = (max(cover[k][0] for k in used), min(cover[k][1] for k in used))
        strips[x] = (Ux, used)
    # 挑有限個 Uˣ 蓋住 [0, 1]
    order = sorted(strips)
    chosen = [order[u] for u in _cover_1d([strips[x][0] for x in order], 0.0, 1.0)]
    total = sorted({k for x in chosen for k in strips[x][1]})
    return dict(strips=[(x, strips[x][0], strips[x][1]) for x in chosen], all_strips=strips, total=total)


def check_cover_2d(rects, n=101):
    g = np.linspace(0, 1, n)
    X, Y = np.meshgrid(g, g)
    hit = np.zeros_like(X, bool)
    for x0, x1, y0, y1 in rects:
        hit |= (X > x0) & (X < x1) & (Y > y0) & (Y < y1)
    return bool(hit.all())


# =============================================================================
# 五、連通
# =============================================================================
def components_minus(points):
    pts = sorted(points)
    edges = [-math.inf] + pts + [math.inf]
    return [(edges[i], edges[i + 1]) for i in range(len(edges) - 1)]


def sphere_complement(n):
    return 2                                                        # |x| < 1 與 |x| > 1（n ≥ 1）


def irrational_between(p, q):
    return p + (q - p) / math.sqrt(2)


def bisect_root(f, a, b, steps):
    out = []
    for _ in range(steps):
        m = (a + b) / 2
        out.append((a, b))
        if f(a) * f(m) <= 0:
            b = m
        else:
            a = m
    return out, (a + b) / 2


IVT_F = lambda x: x ** 3 - x - 1                                     # noqa: E731
INTERVAL_EX = [("[0, 1]", True), ("(0, ∞)", True), ("ℝ", True), ("{0}", True), ("[0, 1] ∪ [2, 3]", False), ("ℚ", False),
               ("ℝ − {0}", False)]


# =============================================================================
# 六、道路連通
# =============================================================================
def sine_zeros(eps):
    return sum(1 for k in range(1, 10 ** 6) if 1 / (k * math.pi) > eps and 1 / (k * math.pi) <= 1)


def sine_curve(n=4000, x0=0.01):
    xs = np.geomspace(x0, 1.0, n)
    return np.column_stack([xs, np.sin(1 / xs)])


def concat_path(alpha, beta):
    return lambda t: alpha(2 * t) if t <= 0.5 else beta(2 * t - 1)


def grid_path_components(cells):
    cells = set(cells)
    seen, comps = set(), []
    for c in sorted(cells):
        if c in seen:
            continue
        comp, stack = [], [c]
        seen.add(c)
        while stack:
            x, y = stack.pop()
            comp.append((x, y))
            for d in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                nb = (x + d[0], y + d[1])
                if nb in cells and nb not in seen:
                    seen.add(nb)
                    stack.append(nb)
        comps.append(sorted(comp))
    return comps


# =============================================================================
# 七、單點緊緻化、局部連通
# =============================================================================
def to_sphere(R):
    return (R * R - 1) / (R * R + 1)


NOT_LOCALLY_CONN = [0.0] + [1 / n for n in range(1, 60)]


def component_of_zero(eps):
    """{0} ∪ {1/n} 在 (−eps, eps) 裡：每個 1/n 都是孤立點，0 所在的連通塊只有 {0}（0 的任何鄰域裡都沒有連通的鄰域）。"""
    pts = [p for p in NOT_LOCALLY_CONN if p < eps]
    return [0.0], len(pts) - 1


# =============================================================================
# 八、自我測試
# =============================================================================
def check():
    # 一
    assert len(BOOK_SUB) == 10 and covers(BOOK_SUB) and covers(BOOK_COVER) and is_minimal(BOOK_SUB)
    w = must_keep(BOOK_SUB)
    assert all(x is not None for x in w)
    assert not covers(open_01_cover(50), F(1, 1000), F(1, 2)) and covers(open_01_cover(50), F(1, 40), F(1, 2))
    assert all(ball_center_uncovered(c) for c in INT_BALLS)
    # 二
    steps = creep(CREEP_COVER)
    assert [k for _, k in steps] == [0, 1, 3, 4, 5, 6, 7] and steps[-1][0] == F(95, 100)
    assert covers(CREEP_COVER) and not is_minimal(CREEP_COVER)
    assert bisect_bad(5) == [F(1), F(1, 2), F(1, 4), F(1, 8), F(1, 16)]
    nb, bound = bound_cover(BOUND_EX["f"], BOUND_EX["a"], BOUND_EX["b"], BOUND_EX["centres"])
    assert bound == 5.0
    xs = np.linspace(0, 2, 2001)
    assert all(any(lo <= x <= hi for lo, hi in nb) for x in xs)
    assert abs(nb[4][0] - math.sqrt(3)) < 2e-3 and abs(nb[1][1] - math.sqrt(1.25)) < 2e-3
    # 三
    lam = lebesgue_number(BOOK_SUB)
    assert 0.003 < lam < 0.006
    assert abs(lam - 1 / 220) < 1e-3
    assert all(math.dist(p, q) >= 1 for i, p in enumerate(far_points(6)) for q in far_points(6)[i + 1:])
    assert [c for _, c in COMPACT_Q] == [False, False, True, True, False]
    # 四
    T = tube()
    assert check_cover_2d(TUBE_COVER) and check_cover_2d([TUBE_COVER[k] for k in T["total"]])
    for x, (a, b), used in T["strips"]:
        assert a < x < b and check_cover_2d([(a, b, TUBE_COVER[k][2], TUBE_COVER[k][3]) for k in used], n=41) is not None
    assert (len(TUBE_COVER), len(T["strips"]), len(T["total"])) == (63, 4, 12)
    assert [x for x, _, _ in T["strips"]] == [0.25, 0.5, 0.75, 1.0]
    assert abs(lam - 1 / 220) < 1e-4                                  # [0, 1/10) 與 (1/11, 1/9) 重疊 1/110，λ 是它的一半
    # 五
    assert len(components_minus([-1, 1])) == 3 and sphere_complement(2) == 2
    r = irrational_between(1, 2)
    assert 1 < r < 2
    hist, root = bisect_root(IVT_F, 1.0, 2.0, 30)
    assert abs(root - 1.324717957) < 1e-8 and hist[1] == (1.0, 1.5)
    # 六
    assert sine_zeros(0.01) == 31 and sine_zeros(0.1) == 3
    g = concat_path(lambda t: (t, 0), lambda t: (1, t))
    assert g(0.5) == (1, 0) and g(1.0) == (1, 1)
    comps = grid_path_components([(0, 0), (1, 0), (1, 1), (3, 0), (3, 1)])
    assert len(comps) == 2
    # 七
    assert to_sphere(1) == 0 and abs(to_sphere(10) - 99 / 101) < 1e-12 and to_sphere(100) > 0.9998
    assert component_of_zero(0.05)[1] == 39
    # 八、Sage
    sj = SAGE_DIR / "basic_compact_sage.json"
    if sj.exists():
        S = json.loads(sj.read_text(encoding="utf-8"))
        assert S["book_sub_covers"] and S["book_sub_minimal"] and S["creep_covers"]
        assert S["open01_gap"] is True
        assert S["components_E1_minus_S0"] == 3
        assert abs(S["ivt_root"] - root) < 1e-8                        # 二分 30 次，誤差 ≤ 2^−31
        assert S["bound_deltas"] == [round(nb[i][1], 2) for i in range(4)]
        assert S["to_sphere_limit"] == "1"
    return sj.exists()


def sage_input():
    d = {"book_sub": [[str(a), str(b), lc, hc] for a, b, lc, hc in BOOK_SUB],
         "creep": [[str(a), str(b), lc, hc] for a, b, lc, hc in CREEP_COVER]}
    (SAGE_DIR / "basic_compact_input.json").write_text(json.dumps(d), encoding="utf-8")


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    if "--sage-input" in sys.argv:
        sage_input()
        print("寫出 sage_check/bt_compact_input.json")
    sage = check()
    print("bt_compact：開覆蓋、Heine–Borel、緊緻性質、乘積、連通、道路連通全部驗證通過" + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 bt_compact_sage.json）"))
