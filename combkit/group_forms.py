"""
group_forms.py —— 小群的肖像（groupart）的數學：用乘法表表示有限群（階 ≤ 27）：循環群、二面體群、dicyclic 群、
C_m ⋊ C_n 與交換群被循環群的半直積、直積、置換群、矩陣群（SL(2,3)、Pauli 群）的閉包；
元素的階、共軛類、中心、子群（全部列舉）、極大循環子群（循環圖）、平方映射、商群的陪集排序、
Burnside–Dixon 的特徵標表（數值）。所有群都用 GAP 的 IdGroup 對照（data/group_forms_sage.json）。

    Group                    乘法表 T（T[a, b] = ab，0 是單位元）、名稱、宣稱的 SmallGroup 編號
    cyclic、dihedral、dicyclic、metacyclic、semidirect、direct、from_perms、from_matrices
    catalog()                本專案用到的 31 個群（階 8 的 5 個、12 的 5 個、16 的 14 個、24 的 2 個、27 的 5 個）
    orders(G)、classes(G)、center(G)、subgroups(G)、maximal_cyclic(G)、square_map(G)
    coset_order(G, N)        依正規子群 N 的陪集排列元素
    character_table(G)       χ_i(C_j)（複數），依次數排序
    regular_gens(G)          左正則表示下的一組生成元（1 起算的置換），給 GAP 用
    check()                  所有核對
"""
import itertools
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"


class Group:
    def __init__(self, name, T, labels=None, sid=None, tex=None):
        self.name, self.T, self.sid = name, np.asarray(T, np.int64), sid
        self.n = len(self.T)
        self.labels = labels or [str(i) for i in range(self.n)]
        self.tex = tex or name
        assert (self.T[0] == np.arange(self.n)).all() and (self.T[:, 0] == np.arange(self.n)).all(), name
        self.inv = np.array([int(np.flatnonzero(self.T[a] == 0)[0]) for a in range(self.n)])

    def mul(self, a, b):
        return int(self.T[a, b])


def _table(elems, mul, e):
    elems = [e] + [x for x in elems if x != e]
    idx = {x: i for i, x in enumerate(elems)}
    n = len(elems)
    T = np.zeros((n, n), np.int64)
    for i, x in enumerate(elems):
        for j, y in enumerate(elems):
            T[i, j] = idx[mul(x, y)]
    return T, elems


def closure(gens, mul, e):
    seen = {e}
    frontier = [e]
    while frontier:
        new = []
        for x in frontier:
            for g in gens:
                y = mul(x, g)
                if y not in seen:
                    seen.add(y)
                    new.append(y)
        frontier = new
    return sorted(seen, key=lambda x: (x != e, str(x)))


def cyclic(n, sid=None):
    T, el = _table(list(range(n)), lambda a, b: (a + b) % n, 0)
    return Group(f"C{n}", T, [str(x) for x in el], sid, rf"C_{{{n}}}")


def metacyclic(m, n, r, c=0, name=None, sid=None, tex=None):
    """⟨a, x | a^m, x^n = a^c, x a x⁻¹ = a^r⟩，元素 a^k x^j。"""
    assert pow(r, n, m) == 1 and (c * (r - 1)) % m == 0

    def mul(p, q):
        k1, j1 = p
        k2, j2 = q
        k = (k1 + pow(r, j1, m) * k2) % m
        j = j1 + j2
        if j >= n:
            j -= n
            k = (k + c) % m
        return (k, j)
    el = [(k, j) for j in range(n) for k in range(m)]
    T, el = _table(el, mul, (0, 0))
    return Group(name or f"C{m}:C{n}", T, [f"a{k}x{j}" for k, j in el], sid, tex)


def dihedral(n, sid=None):
    return metacyclic(n, 2, n - 1, 0, f"D{n}", sid, rf"D_{{{n}}}")


def dicyclic(n, sid=None):
    """Dic_n（階 4n）：a^{2n} = 1、x² = a^n、x a x⁻¹ = a⁻¹。"""
    name = "Q8" if n == 2 else "Q16" if n == 4 else f"Dic{n}"
    tex = r"Q_8" if n == 2 else r"Q_{16}" if n == 4 else rf"\mathrm{{Dic}}_{{{n}}}"
    return metacyclic(2 * n, 2, 2 * n - 1, n, name, sid, tex)


def semidirect(mods, A, n, name, sid=None, tex=None):
    """(ℤ_{m1} × …) ⋊ C_n，C_n 的生成元以整數矩陣 A 作用。"""
    A = np.array(A, np.int64)
    mods = np.array(mods, np.int64)
    k = len(mods)
    P = [np.eye(k, dtype=np.int64)]
    for _ in range(n):
        P.append(P[-1] @ A)
    assert all(((P[n] - np.eye(k, dtype=np.int64)) % mods[:, None] == 0).all() for _ in [0])

    def mul(p, q):
        v1, h1 = p
        v2, h2 = q
        v = (np.array(v1) + P[h1] @ np.array(v2)) % mods
        return (tuple(int(x) for x in v), (h1 + h2) % n)
    el = [(tuple(v), h) for h in range(n) for v in itertools.product(*[range(m) for m in mods])]
    T, el = _table(el, mul, (tuple([0] * k), 0))
    return Group(name, T, [str(x) for x in el], sid, tex)


def direct(G, H, name, sid=None, tex=None):
    n, m = G.n, H.n
    T = np.zeros((n * m, n * m), np.int64)
    for a in range(n):
        for b in range(m):
            for c in range(n):
                for d in range(m):
                    T[a * m + b, c * m + d] = G.T[a, c] * m + H.T[b, d]
    return Group(name, T, [f"({x},{y})" for x in G.labels for y in H.labels], sid, tex)


def from_perms(gens, name, sid=None, tex=None):
    e = tuple(range(len(gens[0])))
    mul = lambda p, q: tuple(p[i] for i in q)          # (p q)(i) = p(q(i))
    el = closure([tuple(g) for g in gens], mul, e)
    T, el = _table(el, mul, e)
    return Group(name, T, ["".join(str(i + 1) for i in p) for p in el], sid, tex)


def from_matrices(gens, mod, name, sid=None, tex=None):
    def key(M):
        M = np.asarray(M)
        if mod:
            return tuple((M % mod).ravel().tolist())
        return tuple((int(round(z.real)), int(round(z.imag))) for z in M.ravel())

    def unkey(k, size):
        if mod:
            return np.array(k, np.int64).reshape(size, size)
        return np.array([complex(a, b) for a, b in k]).reshape(size, size)
    size = len(gens[0])
    e = key(np.eye(size, dtype=np.int64 if mod else complex))
    G = [key(g) for g in gens]
    mul = lambda p, q: key(unkey(p, size) @ unkey(q, size))
    el = closure(G, mul, e)
    T, el = _table(el, mul, e)
    return Group(name, T, None, sid, tex)


@lru_cache(maxsize=1)
def catalog():
    C = {}

    def add(G):
        C[G.name] = G
    # 階 8
    add(cyclic(8, (8, 1)))
    add(direct(cyclic(4), cyclic(2), "C4xC2", (8, 2), r"C_4\times C_2"))
    add(dihedral(4, (8, 3)))
    add(dicyclic(2, (8, 4)))
    add(direct(direct(cyclic(2), cyclic(2), "C2xC2"), cyclic(2), "C2^3", (8, 5), r"C_2^3"))
    # 階 12
    add(metacyclic(3, 4, 2, 0, "Dic3", (12, 1), r"\mathrm{Dic}_3"))
    add(cyclic(12, (12, 2)))
    add(from_perms([(1, 2, 0, 3), (1, 0, 3, 2)], "A4", (12, 3), r"A_4"))
    add(dihedral(6, (12, 4)))
    add(direct(cyclic(6), cyclic(2), "C6xC2", (12, 5), r"C_6\times C_2"))
    # 階 16
    add(cyclic(16, (16, 1)))
    add(direct(cyclic(4), cyclic(4), "C4xC4", (16, 2), r"C_4\times C_4"))
    add(semidirect((2, 2), [[0, 1], [1, 0]], 4, "C2^2:C4", (16, 3), r"C_2^2\rtimes C_4"))
    add(metacyclic(4, 4, 3, 0, "C4:C4", (16, 4), r"C_4\rtimes C_4"))
    add(direct(cyclic(8), cyclic(2), "C8xC2", (16, 5), r"C_8\times C_2"))
    add(metacyclic(8, 2, 5, 0, "M16", (16, 6), r"M_{16}"))
    add(dihedral(8, (16, 7)))
    add(metacyclic(8, 2, 3, 0, "SD16", (16, 8), r"SD_{16}"))
    add(dicyclic(4, (16, 9)))
    add(direct(direct(cyclic(4), cyclic(2), "C4xC2"), cyclic(2), "C4xC2^2", (16, 10), r"C_4\times C_2^2"))
    add(direct(cyclic(2), dihedral(4), "C2xD4", (16, 11), r"C_2\times D_4"))
    add(direct(cyclic(2), dicyclic(2), "C2xQ8", (16, 12), r"C_2\times Q_8"))
    I = np.eye(2, dtype=complex)
    add(from_matrices([np.array([[0, 1], [1, 0]], complex), np.array([[1, 0], [0, -1]], complex), 1j * I], None,
                      "Pauli", (16, 13), r"C_4\circ D_4"))
    add(direct(direct(direct(cyclic(2), cyclic(2), "a"), cyclic(2), "b"), cyclic(2), "C2^4", (16, 14), r"C_2^4"))
    # 階 24
    add(from_perms([(1, 2, 3, 0), (1, 0, 2, 3)], "S4", (24, 12), r"S_4"))
    add(from_matrices([np.array([[1, 1], [0, 1]]), np.array([[0, 2], [1, 0]])], 3, "SL(2,3)", (24, 3), r"\mathrm{SL}(2,3)"))
    # 階 27
    add(cyclic(27, (27, 1)))
    add(direct(cyclic(9), cyclic(3), "C9xC3", (27, 2), r"C_9\times C_3"))
    add(semidirect((3, 3), [[1, 1], [0, 1]], 3, "Heis3", (27, 3), r"\mathrm{Heis}(3)"))
    add(metacyclic(9, 3, 4, 0, "C9:C3", (27, 4), r"C_9\rtimes C_3"))
    add(direct(direct(cyclic(3), cyclic(3), "C3xC3"), cyclic(3), "C3^3", (27, 5), r"C_3^3"))
    return C


ORDER8 = ("C8", "C4xC2", "D4", "Q8", "C2^3")
ORDER12 = ("Dic3", "C12", "A4", "D6", "C6xC2")
ORDER16 = ("C16", "C4xC4", "C2^2:C4", "C4:C4", "C8xC2", "M16", "D8", "SD16", "Q16", "C4xC2^2", "C2xD4", "C2xQ8", "Pauli", "C2^4")
ORDER27 = ("C27", "C9xC3", "Heis3", "C9:C3", "C3^3")
CHARS = ("S4", "SL(2,3)", "A4", "Q8", "D4", "Dic3")
QUOTIENTS = (("S4", 4), ("SL(2,3)", 8), ("Q8", 2), ("D6", 3))          # (群, 正規子群的階)


# ================================================================ 不變量
def orders(G):
    out = np.zeros(G.n, np.int64)
    for a in range(G.n):
        x, k = a, 1
        while x != 0:
            x = G.T[x, a]
            k += 1
        out[a] = k
    return out


def classes(G):
    seen, out = set(), []
    for a in range(G.n):
        if a in seen:
            continue
        cl = sorted({int(G.T[G.T[g, a], G.inv[g]]) for g in range(G.n)})
        seen.update(cl)
        out.append(cl)
    return out


def center(G):
    return [a for a in range(G.n) if (G.T[a] == G.T[:, a]).all()]


def generated(G, S):
    H = {0}
    frontier = [0]
    S = list(S)
    while frontier:
        new = []
        for x in frontier:
            for g in S:
                y = int(G.T[x, g])
                if y not in H:
                    H.add(y)
                    new.append(y)
        frontier = new
    return frozenset(H)


@lru_cache(maxsize=None)
def _subgroups(name):
    G = catalog()[name]
    cyc = {generated(G, [g]) for g in range(G.n)}
    subs = set(cyc)
    frontier = set(cyc)
    while frontier:
        new = set()
        for H in frontier:
            for C in cyc:
                if not C <= H:
                    K = generated(G, list(H | C))
                    if K not in subs:
                        new.add(K)
        subs |= new
        frontier = new
    return sorted(subs, key=lambda H: (len(H), sorted(H)))


def subgroups(G):
    return _subgroups(G.name)


def is_normal(G, H):
    return all(int(G.T[G.T[g, h], G.inv[g]]) in H for g in range(G.n) for h in H)


def subgroup_classes(G):
    subs = subgroups(G)
    idx = {H: i for i, H in enumerate(subs)}
    cls = [-1] * len(subs)
    c = 0
    for i, H in enumerate(subs):
        if cls[i] >= 0:
            continue
        for g in range(G.n):
            K = frozenset(int(G.T[G.T[g, h], G.inv[g]]) for h in H)
            cls[idx[K]] = c
        c += 1
    return cls


def maximal_cyclic(G):
    cyc = {}
    for g in range(G.n):
        H = generated(G, [g])
        cyc.setdefault(H, g)
    maxi = [H for H in cyc if not any(H < K for K in cyc)]
    out = []
    for H in sorted(maxi, key=lambda H: (-len(H), sorted(H))):
        g = cyc[H]
        seq, x = [0], g
        while x != 0:
            seq.append(x)
            x = int(G.T[x, g])
        out.append(seq)
    return out


def square_map(G):
    return [int(G.T[a, a]) for a in range(G.n)]


def coset_order(G, N):
    N = sorted(N)
    seen, order, coset_id = set(), [], {}
    c = 0
    for g in range(G.n):
        if g in seen:
            continue
        cos = sorted(int(G.T[g, h]) for h in N)
        for x in cos:
            seen.add(x)
            order.append(x)
            coset_id[x] = c
        c += 1
    return order, coset_id


def character_table(G, seed=0):
    C = classes(G)
    k = len(C)
    cls_of = np.zeros(G.n, np.int64)
    for i, cl in enumerate(C):
        cls_of[cl] = i
    reps = [cl[0] for cl in C]
    # a[i, j, l] = #{x ∈ C_i : x⁻¹ z ∈ C_j}，z 是 C_l 的代表
    a = np.zeros((k, k, k))
    for l, z in enumerate(reps):
        for i, cl in enumerate(C):
            for x in cl:
                y = int(G.T[G.inv[x], z])
                a[i, cls_of[y], l] += 1
    rng = np.random.default_rng(seed)
    M = sum(rng.normal() * a[i] for i in range(k))
    w, V = np.linalg.eig(M)
    sizes = np.array([len(cl) for cl in C], float)
    rows = []
    for t in range(k):
        v = V[:, t] / V[0, t]
        deg = math.sqrt(G.n / np.sum(np.abs(v) ** 2 / sizes))
        rows.append(v * deg / sizes)
    rows.sort(key=lambda r: (round(r[0].real, 6), [round(-x.real, 6) for x in r]))
    return np.array(rows), C


def regular_gens(G):
    S, H = [], {0}
    for g in range(G.n):
        if g not in H:
            S.append(g)
            H = generated(G, S)
            if len(H) == G.n:
                break
    return [[int(G.T[g, x]) + 1 for x in range(G.n)] for g in S]


def write_gap_input(path):
    out = {}
    for name, G in catalog().items():
        out[name] = dict(n=G.n, gens=regular_gens(G), sid=list(G.sid))
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f)


# ================================================================ 核對
def _sage():
    p = DATA / "group_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/group_forms_sage.json missing"
    g = 0
    for name, G in catalog().items():
        v = S["groups"][name]
        assert tuple(v["id"]) == G.sid, (name, v["id"], G.sid)
        assert sorted(len(c) for c in classes(G)) == sorted(v["class_sizes"]), name
        assert np.bincount(orders(G)).tolist() == v["order_counts"], name
        assert len(center(G)) == v["center"], name
        # 群公理（結合律）
        T = G.T
        assert np.array_equal(T[T[:, :, None], np.arange(G.n)[None, None, :]], T[np.arange(G.n)[:, None, None], T[None, :, :]]), name
    g += 1
    for name in list(ORDER16) + ["S4", "A4", "D4", "Q8", "SL(2,3)"]:
        G = catalog()[name]
        v = S["groups"][name]
        assert len(subgroups(G)) == v["nsub"], (name, len(subgroups(G)), v["nsub"])
        assert len(set(subgroup_classes(G))) == v["nsubclasses"], name
    g += 1
    for name in CHARS:
        G = catalog()[name]
        X, C = character_table(G)
        cls_of = {x: i for i, cl in enumerate(C) for x in cl}
        gap = S["chars"][name]
        reps = [r - 1 for r in gap["reps"]]
        mine = np.array([[row[cls_of[r]] for r in reps] for row in X])
        theirs = np.array([[complex(a, b) for a, b in row] for row in gap["values"]])
        used = set()
        for row in theirs:
            j = next(j for j in range(len(mine)) if j not in used and np.abs(mine[j] - row).max() < 1e-8)
            used.add(j)
    g += 1
    for n, v in S["nsmall"].items():
        n = int(n)
        mine = {8: 5, 12: 5, 16: 14, 27: 5}.get(n)
        if mine is not None:
            assert v == mine == len([G for G in catalog().values() if G.n == n])
        f = _factor(n)
        if len(f) == 1 and list(f.values())[0] <= 2:
            assert v == list(f.values())[0], n                          # p → 1，p² → 2
        if len(f) == 2 and all(e == 1 for e in f.values()):
            p, q = sorted(f)
            assert v == (2 if (q - 1) % p == 0 else 1), n                # pq：q ≡ 1 (mod p) 時 2 個
    g += 1
    print(f"group_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


def _factor(n):
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


if __name__ == "__main__":
    check()
