"""
basic_cont.py（由 armstrong_bt 的 codes\\utils\\bt_cont.py 同步）—— Armstrong《Basic Topology》第 2 章 Continuity 的數學（純 Python＋numpy，不 import manim）

（相對路徑以 manim\\projects\\armstrong_bt\\codes\\ 為基準。場景記作 BC：from utils import basic_cont as BC。）
畫面上的每一個數字都由這裡算，場景 assert 後再畫。

一、開集與拓撲（§2.1，定義 2.1）—— 有限空間（點是 0..n−1，集合是 frozenset）
    is_topology(n, opens)：含 ∅ 與全集、對聯集與交集封閉
    all_topologies(n)：n ≤ 4 的全部拓撲（暴力）；count_topologies(n) → 1, 4, 29, 355（n = 1..4）
    count_preorders(n)：第二種算法（有限拓撲 ↔ 預序 x ≤ y ⇔ x 在 y 的每個開集裡）；與上面相同
    count_t0(n) → 1, 3, 19, 219（T0 拓撲 ↔ 偏序）；count_t0_iso(n) → 1, 2, 5, 16（不計標號）
    EX3：{a, b, c} 上的幾個拓撲（名稱 → opens）；SIERPINSKI = 兩點 {0, 1}，開集 ∅、{1}、{0, 1}
    BALL_SHRINK：半徑 1/n 的開球交起來只剩原點（n = 1..5 的半徑）
二、閉集、極限點、閉包、內部、邊界（§2.1，定理 2.2–2.5）
    closure(n, opens, A)、interior(n, opens, A)、frontier(n, opens, A)、limit_points(n, opens, A)、is_closed、is_dense
    seq_set(k)：{1/n | n ≤ k}；double_set(k)：{1/m + 1/n}（問題 4a，極限點是 0 與 1/k）；sin_set(k)：{(1/n) sin n}（問題 4b，極限點只有 0）
    near_count(points, p, eps)：p 的 eps 鄰域裡（不算 p 自己）有幾個點（看極限點用）
三、連續（§2.2，定理 2.6–2.9）
    is_continuous(n, opens_X, m, opens_Y, f)：每個開集的原像都是開集；count_continuous(...)（S → S 是 3 個）
    wrap(x) = e^{2πix}；wrap_preimage(a_deg, b_deg)：圓上的開弧（角度 a → b，可跨過 0°）拉回 [0,1) → 區間列表；
        跨過 0° 的弧 → [0, a) ∪ (b, 1)；f([0, 1/2)) 是上半圓加上 1 那一點（不是開集）
    stereo(x)：Sⁿ − {北極} → 𝔼ⁿ（任意維），stereo_inv(y)
    cone_extend(g, x)：引理 2.10，圓的同胚 g（角度 → 角度）錐狀延伸到圓盤 x ↦ |x| g(x/|x|)；CIRCLE_G(θ) = θ + 0.5 sin θ
    ball_to_cube(x)、cube_to_ball(y)：問題 21（沿射線伸縮）
    logistic(x) = eˣ/(1+eˣ)（問題 14）：ℝ → (0,1)，反函數 logit(y) = log(y/(1−y))（§2.4 不能延伸的那個函數）
四、Peano 曲線（§2.3，圖 2.3）
    peano_points(n, side=0.5)：f_n 的折線頂點（2·4^{n−1} 段，每段 t 長相同；從左下頂點到右下頂點）
    peano_f(n, t, side)：f_n(t)；PEANO_ORDER：四個小三角形的順序（左下 → 中間 → 上 → 右下）
    sup_gap(m, n)：max_t |f_m(t) − f_n(t)|（≤ 1/2^m）；cover_gap(n)：三角形裡的點離 f_n 的像最遠多少（≤ 1/2^n）
五、距離空間與 Tietze（§2.4，定義 2.12、引理 2.13–2.14、定理 2.15）
    d1、d2、d3（歐氏、max、和）；METRIC_AREAS：平面上三種單位球的面積 π、4、2
    dist_to_set(x, A)；urysohn(x, A, B) = (d(x,B) − d(x,A)) / (d(x,A) + d(x,B))（A 上 1、B 上 −1）
    tietze(xs, on_C, fvals, M, steps)：在一維格點上照書的證明逐步做 g_1, g_2, …；回傳 dict(g=[…], partial=[…], err=[…])
    TIETZE_EX：X = [−3, 3]，C = [−3, −1] ∪ [1, 3]，f(x) = sin(1.5x)（M = 1）；tietze_example(steps)
    geom_sum(k) = Σ_{n≤k} 2^{n−1}/3^n（→ 1）；THIRDS：(2/3)^n M 的誤差界
六、習題
    hyperbola_gap(x) = 1/x（問題 31：xy = 1 與 x 軸都閉、不相交，距離是 0）
七、Sage 對照：python utils/bt_cont.py --check 讀 sage_check/bt_cont_sage.json（在 sage_check\\ 裡 sage_run.bat bt_cont_sage.py 產生）
"""
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

SAGE_DIR = Path(__file__).resolve().parent / "data"


# =============================================================================
# 一、有限拓撲
# =============================================================================
def _all_subsets(n):
    return [frozenset(c) for k in range(n + 1) for c in itertools.combinations(range(n), k)]


def is_topology(n, opens):
    S = set(opens)
    if frozenset() not in S or frozenset(range(n)) not in S:
        return False
    return all(a | b in S and a & b in S for a in S for b in S)


def all_topologies(n):
    """n ≤ 4：拓撲由最小開集 U_x 決定（U_x 必含 x、y ∈ U_x ⇒ U_y ⊆ U_x），從預序生成以免暴力列舉 2^(2^n)。"""
    out = set()
    for rel in _preorders(n):
        U = [frozenset(y for y in range(n) if rel[y][x]) for x in range(n)]      # U_x = {y | y ≤ x}
        opens = {frozenset()}
        for k in range(1, n + 1):
            for c in itertools.combinations(range(n), k):
                opens.add(frozenset().union(*[U[x] for x in c]))
        out.add(frozenset(opens))
    return out


def _preorders(n):
    pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
    for bits in itertools.product((0, 1), repeat=len(pairs)):
        r = [[i == j for j in range(n)] for i in range(n)]
        for (i, j), b in zip(pairs, bits):
            r[i][j] = bool(b)
        if all(not (r[i][j] and r[j][k]) or r[i][k] for i in range(n) for j in range(n) for k in range(n)):
            yield r


def count_topologies(n):
    return len(all_topologies(n))


def count_preorders(n):
    return sum(1 for _ in _preorders(n))


def _is_t0(n, opens):
    return all(any((i in U) != (j in U) for U in opens) for i in range(n) for j in range(i + 1, n))


def count_t0(n):
    return sum(1 for T in all_topologies(n) if _is_t0(n, T))


def count_t0_iso(n):
    seen = set()
    for T in all_topologies(n):
        if not _is_t0(n, T):
            continue
        canon = min(tuple(sorted(tuple(sorted(p[i] for i in U)) for U in T)) for p in itertools.permutations(range(n)))
        seen.add(canon)
    return len(seen)


def _T(*sets):
    return [frozenset(s) for s in sets]


EX3 = {
    "不分明（只有 ∅ 與 X）": _T((), (0, 1, 2)),
    "離散（每個子集）": _all_subsets(3),
    "一條鏈": _T((), (0,), (0, 1), (0, 1, 2)),
    "兩個開集分開": _T((), (0,), (1,), (0, 1), (0, 1, 2)),
}
NOT_TOP = _T((), (0,), (1,), (0, 1, 2))                         # 缺 {0,1}：聯集不封閉
SIERPINSKI = _T((), (1,), (0, 1))
BALL_SHRINK = [Fraction(1, k) for k in range(1, 6)]


# =============================================================================
# 二、閉包、內部、邊界、極限點（有限空間）
# =============================================================================
def is_closed(n, opens, A):
    return frozenset(range(n)) - frozenset(A) in set(opens)


def closure(n, opens, A):
    A = frozenset(A)
    return frozenset(x for x in range(n) if all(U & A for U in opens if x in U))


def interior(n, opens, A):
    A = frozenset(A)
    return frozenset().union(*[U for U in opens if U <= A]) if opens else frozenset()


def frontier(n, opens, A):
    X = frozenset(range(n))
    return closure(n, opens, A) & closure(n, opens, X - frozenset(A))


def limit_points(n, opens, A):
    A = frozenset(A)
    return frozenset(x for x in range(n) if all(U & (A - {x}) for U in opens if x in U))


def is_dense(n, opens, A):
    return closure(n, opens, A) == frozenset(range(n))


def seq_set(k):
    return [1 / i for i in range(1, k + 1)]


def double_set(k):
    return sorted({1 / a + 1 / b for a in range(1, k + 1) for b in range(1, k + 1)})


def sin_set(k):
    return [math.sin(i) / i for i in range(1, k + 1)]


def near_count(points, p, eps):
    return sum(1 for q in points if 0 < abs(q - p) < eps)


# =============================================================================
# 三、連續
# =============================================================================
def is_continuous(n, opens_X, m, opens_Y, f):
    SX = set(opens_X)
    return all(frozenset(x for x in range(n) if f[x] in V) in SX for V in opens_Y)


def count_continuous(n, opens_X, m, opens_Y):
    return sum(1 for f in itertools.product(range(m), repeat=n) if is_continuous(n, opens_X, m, opens_Y, f))


def wrap(x):
    return complex(math.cos(2 * math.pi * x), math.sin(2 * math.pi * x))


def wrap_preimage(a_deg, b_deg):
    """圓上的開弧：從角度 a 逆時針到 b（0 ≤ a, b < 360；a > b 表示跨過 0°）。回傳 [0,1) 裡的區間 (lo, hi, lo_closed)。"""
    a, b = Fraction(a_deg) / 360, Fraction(b_deg) / 360
    if a < b:
        return [(a, b, False)]
    return [(Fraction(0), b, True), (a, Fraction(1), False)]


def stereo(x):
    x = np.asarray(x, float)
    return x[:-1] / (1 - x[-1])


def stereo_inv(y):
    y = np.asarray(y, float)
    s = float(y @ y)
    return np.append(2 * y / (s + 1), (s - 1) / (s + 1))


def CIRCLE_G(theta):
    return theta + 0.5 * math.sin(theta)


def _circle_g_inv(phi):
    t = phi
    for _ in range(60):
        t -= (CIRCLE_G(t) - phi) / (1 + 0.5 * math.cos(t))
    return t


def cone_extend(g, x):
    x = np.asarray(x, float)
    r = float(np.hypot(*x))
    if r == 0:
        return np.zeros(2)
    th = g(math.atan2(x[1], x[0]))
    return r * np.array([math.cos(th), math.sin(th)])


def ball_to_cube(x):
    x = np.asarray(x, float)
    m = float(np.max(np.abs(x)))
    return x if m == 0 else x * float(np.linalg.norm(x)) / m


def cube_to_ball(y):
    y = np.asarray(y, float)
    m = float(np.max(np.abs(y)))
    return y if m == 0 else y * m / float(np.linalg.norm(y))


def logistic(x):
    return math.exp(x) / (1 + math.exp(x))


def logit(y):
    return math.log(y / (1 - y))


# =============================================================================
# 四、Peano 曲線
# =============================================================================
PEANO_ORDER = ["左下", "中間（倒三角形）", "上", "右下"]


def _tri(side):
    h = side * math.sqrt(3) / 2
    return np.array([0.0, 0.0]), np.array([side, 0.0]), np.array([side / 2, h])


def _peano(P, Q, R, n):
    if n == 1:
        return [P, (P + Q + R) / 3, Q]
    mPQ, mQR, mRP = (P + Q) / 2, (Q + R) / 2, (R + P) / 2
    out = []
    for a, b, c in ((P, mPQ, mRP), (mPQ, mRP, mQR), (mRP, mQR, R), (mQR, Q, mPQ)):
        seg = _peano(a, b, c, n - 1)
        out += seg if not out else seg[1:]
    return out


def peano_points(n, side=0.5):
    return np.array(_peano(*_tri(side), n))


def peano_f(n, t, side=0.5, pts=None):
    pts = peano_points(n, side) if pts is None else pts
    k = len(pts) - 1
    s = min(max(t, 0.0), 1.0) * k
    i = min(int(s), k - 1)
    return pts[i] + (s - i) * (pts[i + 1] - pts[i])


def sup_gap(m, n, side=0.5, samples=4097):
    pm, pn = peano_points(m, side), peano_points(n, side)
    return max(float(np.linalg.norm(peano_f(m, t, side, pm) - peano_f(n, t, side, pn))) for t in np.linspace(0, 1, samples))


def cover_gap(n, side=0.5, grid=40):
    pts = peano_points(n, side)
    dense = np.concatenate([np.linspace(pts[i], pts[i + 1], 12, endpoint=False) for i in range(len(pts) - 1)] + [pts[-1:]])
    A, B, C = _tri(side)
    worst = 0.0
    for i in range(grid + 1):
        for j in range(grid + 1 - i):
            p = A + (B - A) * i / grid + (C - A) * j / grid
            worst = max(worst, float(np.min(np.linalg.norm(dense - p, axis=1))))
    return worst


# =============================================================================
# 五、距離空間與 Tietze
# =============================================================================
def d1(x, y):
    return float(np.linalg.norm(np.asarray(x, float) - np.asarray(y, float)))


def d2(x, y):
    return float(np.max(np.abs(np.asarray(x, float) - np.asarray(y, float))))


def d3(x, y):
    return float(np.sum(np.abs(np.asarray(x, float) - np.asarray(y, float))))


METRIC_AREAS = {"d1": math.pi, "d2": 4.0, "d3": 2.0}


def dist_to_set(x, A):
    A = np.atleast_1d(np.asarray(A, float))
    return float(np.min(np.abs(A - x))) if A.ndim == 1 else float(np.min(np.linalg.norm(A - np.asarray(x, float), axis=1)))


def urysohn(x, A, B):
    da, db = dist_to_set(x, A), dist_to_set(x, B)
    return (db - da) / (da + db)


def _sep(xs, Aidx, Bidx, c):
    """引理 2.14 乘上 c：A 上 c、B 上 −c、其他點嚴格介於兩者之間；A 或 B 空時用單邊的版本。"""
    xs = np.asarray(xs, float)
    if len(Aidx) == 0 and len(Bidx) == 0:
        return np.zeros_like(xs)
    if len(Aidx) == 0:
        dB = np.array([dist_to_set(x, xs[Bidx]) for x in xs])
        return -c * np.exp(-dB)
    if len(Bidx) == 0:
        dA = np.array([dist_to_set(x, xs[Aidx]) for x in xs])
        return c * np.exp(-dA)
    return c * np.array([urysohn(x, xs[Aidx], xs[Bidx]) for x in xs])


def tietze(xs, on_C, fvals, M, steps):
    xs = np.asarray(xs, float)
    on_C = np.asarray(on_C, bool)
    S = np.zeros_like(xs)
    gs, partial, err = [], [], []
    for k in range(1, steps + 1):
        c = (2 ** (k - 1)) * M / 3 ** k
        r = np.where(on_C, fvals - S, 0.0)
        A = np.where(on_C & (r >= c))[0]
        B = np.where(on_C & (r <= -c))[0]
        g = _sep(xs, A, B, c)
        S = S + g
        gs.append(g)
        partial.append(S.copy())
        err.append(float(np.max(np.abs(fvals - S)[on_C])))
    return dict(g=gs, partial=partial, err=err)


TIETZE_EX = dict(a=-3.0, b=3.0, C=[(-3.0, -1.0), (1.0, 3.0)], M=1.0, f="sin(1.5x)", n=601)


def tietze_example(steps=6):
    e = TIETZE_EX
    xs = np.linspace(e["a"], e["b"], e["n"])
    on_C = np.zeros(len(xs), bool)
    for lo, hi in e["C"]:
        on_C |= (xs >= lo - 1e-12) & (xs <= hi + 1e-12)
    fv = np.where(on_C, np.sin(1.5 * xs), 0.0)
    return xs, on_C, fv, tietze(xs, on_C, fv, e["M"], steps)


def geom_sum(k):
    return sum(Fraction(2 ** (n - 1), 3 ** n) for n in range(1, k + 1))


THIRDS = [Fraction(2, 3) ** k for k in range(1, 7)]


def hyperbola_gap(x):
    return 1 / x


# =============================================================================
# 七、自我測試
# =============================================================================
def check():
    # 一
    assert [count_topologies(n) for n in range(1, 5)] == [1, 4, 29, 355] == [count_preorders(n) for n in range(1, 5)]
    assert [count_t0(n) for n in range(1, 5)] == [1, 3, 19, 219]
    assert [count_t0_iso(n) for n in range(1, 5)] == [1, 2, 5, 16]
    assert all(is_topology(3, T) for T in EX3.values()) and not is_topology(3, NOT_TOP) and is_topology(2, SIERPINSKI)
    assert len(EX3["離散（每個子集）"]) == 8
    # 二
    T = EX3["一條鏈"]                                              # 開集 ∅ ⊂ {0} ⊂ {0,1} ⊂ X
    assert closure(3, T, {2}) == {2} and closure(3, T, {0}) == {0, 1, 2} and is_dense(3, T, {0})
    assert interior(3, T, {1, 2}) == frozenset() and frontier(3, T, {1}) == {1, 2} and limit_points(3, T, {0}) == {1, 2}
    assert is_closed(3, T, {1, 2}) and not is_closed(3, T, {0})
    s = seq_set(200)
    assert near_count(s, 0.0, 0.01) > 50 and near_count(s, 0.5, 0.01) == 0
    d60, d240 = double_set(60), double_set(240)                     # 極限點附近的點數隨 k 增加；其他地方不變
    for p in (0.0, 0.5, 1 / 3, 0.25):
        assert near_count(d240, p, 0.02) > near_count(d60, p, 0.02) + 5
    for p in (0.37, 0.62):
        assert near_count(d240, p, 0.004) == near_count(d60, p, 0.004)
    ss = sin_set(4000)
    assert near_count(ss, 0.0, 0.01) > 100 and max(abs(v) for v in ss[100:]) < 0.01
    # 三
    S = SIERPINSKI
    assert count_continuous(2, S, 2, S) == 3
    assert count_continuous(3, EX3["一條鏈"], 2, S) == 4               # 原像 {x | f(x) = 1} 必須是 ∅、{0}、{0,1}、X
    assert wrap_preimage(30, 90) == [(Fraction(1, 12), Fraction(1, 4), False)]
    assert wrap_preimage(330, 30) == [(Fraction(0), Fraction(1, 12), True), (Fraction(11, 12), Fraction(1), False)]
    assert abs(wrap(0.25) - 1j) < 1e-12
    for x in ([0.6, 0.0, 0.8], [0.0, -0.6, -0.8], [0.48, 0.0, 0.0, 0.6, -0.64]):
        x = np.asarray(x) / np.linalg.norm(x)
        assert np.allclose(stereo_inv(stereo(x)), x)
    assert np.allclose(stereo([0.6, 0.0, 0.8]), [3.0, 0.0])
    for th in np.linspace(-3, 3, 13):
        assert abs(_circle_g_inv(CIRCLE_G(th)) - th) < 1e-10
    for x in ([0.3, 0.4], [-0.5, 0.2], [0.0, 0.0]):
        y = cone_extend(CIRCLE_G, x)
        assert abs(np.hypot(*y) - np.hypot(*x)) < 1e-12
    for y in ([1.0, 0.3], [-0.2, 1.0], [0.5, -0.5]):
        assert np.allclose(ball_to_cube(cube_to_ball(y)), y) and abs(np.linalg.norm(cube_to_ball(y)) - np.max(np.abs(y))) < 1e-12
    assert abs(logistic(0) - 0.5) < 1e-12 and all(abs(logit(logistic(x)) - x) < 1e-9 for x in (-3, -1, 0, 2, 5))
    # 四
    for n in range(1, 6):
        assert len(peano_points(n)) == 2 * 4 ** (n - 1) + 1
    p = peano_points(3)
    assert np.allclose(p[0], [0, 0]) and np.allclose(p[-1], [0.5, 0])
    for m in range(1, 5):
        assert sup_gap(m, m + 2, samples=2049) <= 0.5 ** m + 1e-12
    for n in range(1, 5):
        assert cover_gap(n) <= 0.5 ** n + 1e-12
    # 五
    rng = np.random.default_rng(1)
    for _ in range(200):
        x, y = rng.normal(size=2), rng.normal(size=2)
        assert d2(x, y) <= d1(x, y) + 1e-12 <= d3(x, y) + 2e-12 and d3(x, y) <= 2 * d2(x, y) + 1e-12
    assert abs(urysohn(0.0, [-1.0], [1.0])) < 1e-12 and urysohn(-1.0, [-1.0], [1.0]) == 1.0
    xs, on_C, fv, R = tietze_example(6)
    for k, e in enumerate(R["err"], 1):
        assert e <= (2 / 3) ** k * 1.0 + 1e-9
    for k, g in enumerate(R["g"], 1):
        assert np.max(np.abs(g)) <= 2 ** (k - 1) / 3 ** k + 1e-12
    assert np.max(np.abs(R["partial"][-1])) <= 1.0 + 1e-12
    assert geom_sum(6) == Fraction(665, 729) and 1 - geom_sum(30) < Fraction(1, 10 ** 5)
    assert [round(float(x), 4) for x in THIRDS[:3]] == [0.6667, 0.4444, 0.2963]
    assert hyperbola_gap(100) == 0.01
    # 七、Sage
    sj = SAGE_DIR / "basic_cont_sage.json"
    if sj.exists():
        S_ = json.loads(sj.read_text(encoding="utf-8"))
        assert S_["posets_unlabeled"] == [count_t0_iso(n) for n in range(1, 5)]
        assert S_["posets_labeled"] == [count_t0(n) for n in range(1, 5)]
        assert S_["preorders_labeled"] == [count_topologies(n) for n in range(1, 5)]
        assert S_["geom_series"] == "1" and S_["geom_6"] == str(geom_sum(6))
        assert S_["logistic_inverse_ok"] and S_["stereo_inverse_ok"]
    return sj.exists()


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("bt_cont：有限拓撲、閉包、連續、Peano 曲線、距離、Tietze 全部驗證通過" + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 bt_cont_sage.json）"))
