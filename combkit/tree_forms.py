"""
tree_forms.py —— Butcher 樹林（treeart）的數學：有根樹、樹的階乘 γ(t)、對稱因子 σ(t)、α(t) = n!/(σγ)、
Runge–Kutta 法的基本權重 Φ(t) 與階條件 Φ(t) = 1/γ(t)、B 級數、Connes–Kreimer 的可容許切法、穩定多項式與階星。

樹用巢狀的 tuple 表示：一棵樹 = 它的子樹組成的 tuple（依標準形排序）；單點樹是 ()。
標準字串 key(t)：每棵樹寫成 "(" + 子樹的字串依字典序排好 + ")"；SageMath 腳本用同一個函數。

    trees(n)                 n 個頂點的全部有根樹（標準形）：1, 1, 2, 4, 9, 20, 48, 115, …
    count_trees(n)           個數（Cayley 的遞迴，到 n = 40 也很快）
    order(t)、gamma(t)、sigma(t)、alpha(t)
    METHODS                  Runge–Kutta 法的 Butcher 表（分數）：名稱 → (A, b)
    phi(t, A, b)             基本權重 Φ(t) = bᵀ Ψ(t)，Ψ(單點) = 1、Ψ(t) = ∏_子樹 (A Ψ(子樹))（逐分量）
    method_order(A, b, pmax) 滿足 Φ(t) = 1/γ(t) 的最大階
    cuts(t)                  可容許切法：回傳 [(剪下的子樹們, 留下的主幹)]（含「不切」與「全切」）
    stability(A, b)          R(z) = det(I − zA + z 1 bᵀ) / det(I − zA)：(分子係數, 分母係數)（升冪、分數）
    layout(t)                畫樹用的頂點座標（根在下）與邊
    check()                  所有核對（含讀 data/tree_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（treeart 的 12 張）
FOREST_N = 7
BIG_N = 8
MOSAIC_N = 6
COUNT_N = 20
OTTER_ALPHA, OTTER_C = 2.9557652856519949747, 0.43992401257102530404    # 文獻值（Otter 1948），只當參考
CUT_TREE = ((), ((),), (((),),))         # 08 的樹（5 個頂點）
CIRCLE_N = 6


# ================================================================ 樹
def key(t):
    return "(" + "".join(sorted(key(c) for c in t)) + ")"


def normal(t):
    return tuple(sorted((normal(c) for c in t), key=key))


@lru_cache(maxsize=None)
def trees(n):
    if n == 1:
        return ((),)
    out = []
    # 根的子樹的大小是 n − 1 的分割；同樣大小的子樹取多重組合
    def parts(m, maxp):
        if m == 0:
            yield []
            return
        for p in range(min(m, maxp), 0, -1):
            for rest in parts(m - p, p):
                yield [p] + rest
    seen = set()
    for P in parts(n - 1, n - 1):
        groups = {}
        for p in P:
            groups[p] = groups.get(p, 0) + 1
        choices = [list(combinations_with_replacement(range(len(trees(p))), k)) for p, k in groups.items()]
        sizes = list(groups)
        for pick in product(*choices):
            kids = []
            for p, idx in zip(sizes, pick):
                kids.extend(trees(p)[i] for i in idx)
            t = normal(tuple(kids))
            k = key(t)
            if k not in seen:
                seen.add(k)
                out.append(t)
    return tuple(sorted(out, key=lambda t: (depth(t), key(t))))


def depth(t):
    return 1 + max((depth(c) for c in t), default=0)


def count_trees(n):
    """a(n+1) = (1/n) Σ_{k=1}^{n} (Σ_{d|k} d·a(d)) a(n−k+1)。"""
    a = [0, 1]
    for m in range(1, n):
        s = 0
        for k in range(1, m + 1):
            s += sum(d * a[d] for d in range(1, k + 1) if k % d == 0) * a[m - k + 1]
        a.append(s // m)
    return a[n]


def order(t):
    return 1 + sum(order(c) for c in t)


def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


def sigma(t):
    s = 1
    counts = {}
    for c in t:
        counts[key(c)] = counts.get(key(c), 0) + 1
        s *= sigma(c)
    for k in counts.values():
        s *= math.factorial(k)
    return s


def alpha(t):
    return math.factorial(order(t)) // (sigma(t) * gamma(t))


# ================================================================ Runge–Kutta
def _m(rows):
    return [[Fr(x) for x in r] for r in rows]


METHODS = {
    "Euler": (_m([[0]]), [Fr(1)]),
    "Midpoint": (_m([[0, 0], ["1/2", 0]]), [Fr(0), Fr(1)]),
    "Heun": (_m([[0, 0], [1, 0]]), [Fr(1, 2), Fr(1, 2)]),
    "Ralston": (_m([[0, 0], ["2/3", 0]]), [Fr(1, 4), Fr(3, 4)]),
    "Kutta3": (_m([[0, 0, 0], ["1/2", 0, 0], [-1, 2, 0]]), [Fr(1, 6), Fr(2, 3), Fr(1, 6)]),
    "Heun3": (_m([[0, 0, 0], ["1/3", 0, 0], [0, "2/3", 0]]), [Fr(1, 4), Fr(0), Fr(3, 4)]),
    "RK4": (_m([[0, 0, 0, 0], ["1/2", 0, 0, 0], [0, "1/2", 0, 0], [0, 0, 1, 0]]), [Fr(1, 6), Fr(1, 3), Fr(1, 3), Fr(1, 6)]),
    "3/8 rule": (_m([[0, 0, 0, 0], ["1/3", 0, 0, 0], ["-1/3", 1, 0, 0], [1, -1, 1, 0]]), [Fr(1, 8), Fr(3, 8), Fr(3, 8), Fr(1, 8)]),
    "Butcher5": (_m([[0, 0, 0, 0, 0, 0], ["1/4", 0, 0, 0, 0, 0], ["1/8", "1/8", 0, 0, 0, 0], [0, "-1/2", 1, 0, 0, 0],
                     ["3/16", 0, 0, "9/16", 0, 0], ["-3/7", "2/7", "12/7", "-12/7", "8/7", 0]]),
                 [Fr(7, 90), Fr(0), Fr(32, 90), Fr(12, 90), Fr(32, 90), Fr(7, 90)]),
    "Implicit midpoint": (_m([["1/2"]]), [Fr(1)]),
    "Trapezoid": (_m([[0, 0], ["1/2", "1/2"]]), [Fr(1, 2), Fr(1, 2)]),
    "Radau IIA": (_m([["5/12", "-1/12"], ["3/4", "1/4"]]), [Fr(3, 4), Fr(1, 4)]),
}
EXPLICIT = ("Euler", "Heun", "Kutta3", "RK4", "Butcher5")


def psi(t, A):
    s = len(A)
    v = [Fr(1)] * s
    for c in t:
        u = psi(c, A)
        Au = [sum(A[i][j] * u[j] for j in range(s)) for i in range(s)]
        v = [v[i] * Au[i] for i in range(s)]
    return v


def phi(t, A, b):
    return sum(bi * x for bi, x in zip(b, psi(t, A)))


def method_order(A, b, pmax=7):
    p = 0
    for n in range(1, pmax + 1):
        if all(phi(t, A, b) == Fr(1, gamma(t)) for t in trees(n)):
            p = n
        else:
            break
    return p


# ================================================================ Connes–Kreimer
def _subtree_paths(t, path=()):
    out = [path]
    for i, c in enumerate(t):
        out.extend(_subtree_paths(c, path + (i,)))
    return out


def _get(t, path):
    for i in path:
        t = t[i]
    return t


def _remove(t, paths):
    """刪掉 paths 指到的子樹（paths 不互為祖先）。"""
    if () in paths:
        return None
    kids = []
    for i, c in enumerate(t):
        sub = [p[1:] for p in paths if p and p[0] == i]
        if () in sub:
            continue
        kids.append(_remove(c, sub) if sub else c)
    return normal(tuple(kids))


def cuts(t):
    """可容許切法：一組邊（以子節點的路徑表示），任兩條不在同一條從根出發的路徑上。
    回傳 [(剪下的子樹 list, 主幹或 None)]；含空切法（不切）與「整棵剪下」（主幹 = None，只算一次）。"""
    nodes = [p for p in _subtree_paths(t) if p]
    out = [([], t)]
    for r in range(1, len(nodes) + 1):
        for S in combinations_with_replacement(range(len(nodes)), r):
            if len(set(S)) < r:
                continue
            P = [nodes[i] for i in S]
            if any(a != b and b[:len(a)] == a for a in P for b in P):
                continue
            out.append(([normal(_get(t, p)) for p in P], _remove(t, P)))
    out.append(([t], None))
    return out


# ================================================================ 穩定多項式
def _poly_det(M):
    """多項式矩陣（每個元素是升冪的 Fraction 係數 list）的行列式（Laplace 展開，s ≤ 6）。"""
    n = len(M)
    if n == 1:
        return M[0][0]
    tot = [Fr(0)]
    for j in range(n):
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        d = _pmul(M[0][j], _poly_det(minor))
        if j % 2:
            d = [-x for x in d]
        tot = _padd(tot, d)
    return tot


def _padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]


def _pmul(p, q):
    out = [Fr(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


def _trim(p):
    while len(p) > 1 and p[-1] == 0:
        p = p[:-1]
    return p


def stability(A, b):
    s = len(A)
    D = [[[Fr(int(i == j)), -A[i][j]] for j in range(s)] for i in range(s)]
    N = [[[Fr(int(i == j)), -A[i][j] + b[j]] for j in range(s)] for i in range(s)]
    return _trim(_poly_det(N)), _trim(_poly_det(D))


def r_eval(num, den, z):
    z = np.asarray(z, complex)
    return np.polyval([complex(c) for c in num[::-1]], z) / np.polyval([complex(c) for c in den[::-1]], z)


# ================================================================ 畫樹
def layout(t):
    """根在 (0, 0)，往上長；葉子之間間距 1，父節點在子節點的中間。回傳 (點 list, 邊 list, 寬)。"""
    pts, edges = [], []

    def rec(t, x0, y):
        if not t:
            pts.append((x0 + 0.5, y))
            return len(pts) - 1, 1.0
        xs, w = [], 0.0
        ids = []
        for c in t:
            i, wc = rec(c, x0 + w, y + 1)
            ids.append(i)
            w += wc
        me = len(pts)
        pts.append(((pts[ids[0]][0] + pts[ids[-1]][0]) / 2, y))
        for i in ids:
            edges.append((me, i))
        return me, w
    root, w = rec(t, 0.0, 0)
    P = np.array(pts, float)
    P[:, 0] -= P[root, 0]
    return P, edges, w, root


# ================================================================ 核對
def _sage():
    p = DATA / "tree_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/tree_forms_sage.json missing"
    g = 0
    for n, c in S["count"].items():
        assert count_trees(int(n)) == c, n
        if int(n) <= 9:
            assert len(trees(int(n))) == c, n
    g += 1
    for k, v in S["tree"].items():
        t = None
        n = k.count("(")
        for u in trees(n):
            if key(u) == k:
                t = u
        assert t is not None, k
        assert gamma(t) == v["gamma"] and sigma(t) == v["sigma"], k
    for n in range(1, 9):                                      # 第二種算法：Σ α(t) = (n − 1)!
        assert sum(alpha(t) for t in trees(n)) == math.factorial(n - 1)
        assert sum(Fr(1, sigma(t)) for t in trees(n)) > 0
    g += 1
    for name, v in S["methods"].items():
        A, b = METHODS[name]
        assert method_order(A, b) == v["order"], name
        for k, val in v["phi"].items():
            t = [u for u in trees(k.count("(")) if key(u) == k][0]
            assert phi(t, A, b) == Fr(val), (name, k)
        num, den = stability(A, b)
        assert [str(x) for x in num] == v["num"] and [str(x) for x in den] == v["den"], name
    g += 1
    # 可容許切法的個數：第二種算法（遞迴：c(t) = ∏_子樹 (c(子樹) + 1) 個「含根的」切法，再加整棵剪下）
    def ccount(t):
        r = 1
        for c in t:
            r *= ccount(c) + 1
        return r
    for n in range(1, 8):
        for t in trees(n):
            assert len(cuts(t)) == ccount(t) + 1, key(t)
    # 顯式 RK 的穩定函數 = e^z 的前 p 項（s = p ≤ 4）
    for name in ("Euler", "Heun", "Kutta3", "RK4"):
        num, den = stability(*METHODS[name])
        p = method_order(*METHODS[name])
        assert den == [1] and num == [Fr(1, math.factorial(k)) for k in range(p + 1)], name
    g += 1
    print(f"tree_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
