# 由 combkit/tools/sync_from_sjt_perm.py 從 sjt_perm 專案的 codes/utils/hamilton.py 複製；請改 sjt_perm 那份再同步。
"""
hamilton.py —— Hamilton 路徑與 Hamilton 圈的數學（純 Python＋numpy，不 import manim；記作 HM）

（相對路徑以 manim\\projects\\sjt_perm\\codes\\ 為基準。）來源：維基〈Hamiltonian path〉（ref\\wiki2\\Hamiltonian_path\\）。
和 SageMath 的對照：codes\\sage_check\\hamilton_sage.py → hamilton_sage.json（Herschel、Petersen 的邊與平面座標也取自那裡）。
    python utils/hamilton.py      自我測試 check()，最後印出「hamilton：…全部驗證通過」

圖一律是 (n, edges)：頂點 0..n−1，edges 是 (u, v) 的串列；有向圖用 arcs。
一、搜尋
    adj(n, edges)                     鄰接集合
    ham_cycles(n, edges, limit=None)  所有 Hamilton 圈（從 0 出發、去掉方向重複：第二個頂點 < 最後一個頂點）
    ham_cycle(n, edges)               找一個（回溯）；ham_path(n, edges)：找一條 Hamilton 路徑
    is_hamiltonian、is_traceable、count_ham_cycles
    count_ham_paths_digraph(n, arcs)  有向圖的 Hamilton 路徑數（位元 DP）
二、例子
    complete(n)、cycle_graph(n)、platonic(name)（tetra、cube、octa、dodeca、icosa：由座標與最短距離建邊，回傳 (n, edges, xyz)）
    DODECA_HAMILTON                   Hamilton 的 icosian 遊戲：十二面體上的一個 Hamilton 圈
    herschel()、petersen()            取自 Sage（json）：(n, edges, pos2d)；Herschel 是二部圖 5＋6 → 沒有 Hamilton 圈
    bipartition(n, edges)             兩部分（不是二部圖回傳 None）
    knight_graph(r, c)                騎士圖；knight_tour(r, c, closed)（Warnsdorff＋隨機重來）
    cayley_s4()                       S₄ 由相鄰對換生成的 Cayley 圖（＝排列多面體的骨架）；SJT 給出 Hamilton 圈
    line_graph(n, edges)、is_eulerian(n, edges)、is_biconnected(n, edges)
三、定理
    dirac(n, edges)、ore(n, edges)、closure(n, edges)（Bondy–Chvátal：deg u + deg v ≥ n 就補邊，直到不能再補）
    rahman_kaykobad(n, edges)         非相鄰對：deg u + deg v + dist(u, v) > n → 有 Hamilton 路徑
    all_graphs(n)                     n 個頂點的所有標號圖（n ≤ 6 才用）
    tournaments(n)                    所有標號錦標賽；is_strongly_connected
    ham_cycle_polynomial(W)           Σ_{n 循環 σ} Π W[i, σ(i)]（＝帶權完全有向圖的 Hamilton 圈）
check()
"""
from __future__ import annotations

import json
import sys
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, sqrt
from pathlib import Path

import numpy as np

from combkit import sjt as SJ  # noqa: E402

SAGE_JSON = Path(__file__).resolve().parent / "data" / "hamilton_sage.json"
PHI = (1 + sqrt(5)) / 2


# ---------------------------------------------------------------------------
# 一、搜尋
# ---------------------------------------------------------------------------
def adj(n: int, edges) -> list:
    A = [set() for _ in range(n)]
    for u, v in edges:
        A[u].add(v)
        A[v].add(u)
    return A


def _search(n, A, cycle: bool, start: int, limit=None, collect=True):
    out = []
    path = [start]
    used = [False] * n
    used[start] = True

    def rec():
        if limit is not None and len(out) >= limit:
            return
        u = path[-1]
        if len(path) == n:
            if not cycle:
                out.append(tuple(path))
            elif start in A[u] and (n <= 2 or path[1] < path[-1]):
                out.append(tuple(path))
            return
        for w in sorted(A[u]):
            if not used[w]:
                used[w] = True
                path.append(w)
                rec()
                path.pop()
                used[w] = False

    rec()
    return out


def ham_cycles(n: int, edges, limit=None) -> list:
    return _search(n, adj(n, edges), True, 0, limit)


def ham_cycle(n: int, edges):
    c = ham_cycles(n, edges, limit=1)
    return c[0] if c else None


def ham_path(n: int, edges):
    A = adj(n, edges)
    for s in range(n):
        p = _search(n, A, False, s, limit=1)
        if p:
            return p[0]
    return None


def is_hamiltonian(n: int, edges) -> bool:
    return n >= 3 and ham_cycle(n, edges) is not None


def is_traceable(n: int, edges) -> bool:
    return ham_path(n, edges) is not None


def count_ham_cycles(n: int, edges) -> int:
    return len(ham_cycles(n, edges))


def count_ham_paths_digraph(n: int, arcs) -> int:
    out = [0] * n
    for u, v in arcs:
        out[u] |= 1 << v
    full = (1 << n) - 1

    @lru_cache(maxsize=None)
    def f(mask, last):
        if mask == full:
            return 1
        tot = 0
        rest = out[last] & ~mask
        while rest:
            b = rest & -rest
            w = b.bit_length() - 1
            tot += f(mask | b, w)
            rest ^= b
        return tot

    return sum(f(1 << s, s) for s in range(n))


# ---------------------------------------------------------------------------
# 二、例子
# ---------------------------------------------------------------------------
def complete(n: int):
    return n, list(combinations(range(n), 2))


def cycle_graph(n: int):
    return n, [(i, (i + 1) % n) for i in range(n)]


def _from_points(P):
    P = np.asarray(P, float)
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))
    m = D[D > 1e-9].min()
    E = [(i, j) for i, j in combinations(range(len(P)), 2) if abs(D[i, j] - m) < 1e-6]
    return len(P), E, P


def platonic(name: str):
    if name == "tetra":
        P = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    elif name == "cube":
        P = list(product((-1, 1), repeat=3))
    elif name == "octa":
        P = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    elif name == "dodeca":
        P = list(product((-1, 1), repeat=3))
        for a, b in product((-1, 1), repeat=2):
            P += [(0, a / PHI, b * PHI), (a / PHI, b * PHI, 0), (a * PHI, 0, b / PHI)]
    elif name == "icosa":
        P = []
        for a, b in product((-1, 1), repeat=2):
            P += [(0, a, b * PHI), (a, b * PHI, 0), (a * PHI, 0, b)]
    else:
        raise ValueError(name)
    return _from_points(P)


def _dodeca_cycle():
    n, E, _ = platonic("dodeca")
    return ham_cycle(n, E)


DODECA_HAMILTON = None          # 延後計算（第一次用到時）


def dodeca_hamilton():
    global DODECA_HAMILTON
    if DODECA_HAMILTON is None:
        DODECA_HAMILTON = _dodeca_cycle()
    return DODECA_HAMILTON


def _sage() -> dict:
    return json.loads(SAGE_JSON.read_text(encoding="utf-8")) if SAGE_JSON.exists() else {}


def _sage_graph(key):
    g = _sage()["graphs"][key]
    return g["n"], [tuple(e) for e in g["edges"]], [tuple(p) for p in g["pos"]]


def herschel():
    return _sage_graph("herschel")


def petersen():
    return _sage_graph("petersen")


def bipartition(n: int, edges):
    A = adj(n, edges)
    col = [-1] * n
    for s in range(n):
        if col[s] >= 0:
            continue
        col[s] = 0
        stack = [s]
        while stack:
            u = stack.pop()
            for w in A[u]:
                if col[w] < 0:
                    col[w] = 1 - col[u]
                    stack.append(w)
                elif col[w] == col[u]:
                    return None
    return [i for i in range(n) if col[i] == 0], [i for i in range(n) if col[i] == 1]


MOVES = [(1, 2), (2, 1), (2, -1), (1, -2), (-1, -2), (-2, -1), (-2, 1), (-1, 2)]


def knight_graph(r: int, c: int):
    idx = lambda i, j: i * c + j                                    # noqa: E731
    E = set()
    for i in range(r):
        for j in range(c):
            for di, dj in MOVES:
                a, b = i + di, j + dj
                if 0 <= a < r and 0 <= b < c:
                    E.add(tuple(sorted((idx(i, j), idx(a, b)))))
    return r * c, sorted(E)


def knight_tour(r: int, c: int, closed: bool = False, start: int = 0, seed: int = 1, tries: int = 5000):
    """Warnsdorff（每步走「還能走的格子最少」的那格，一樣多時隨機挑），不回溯、失敗就換亂數重來（固定種子，結果每次相同）。
    回傳格子編號的序列（格子 = 列·c + 行）；試 tries 次都失敗回傳 None。"""
    import random
    n, E = knight_graph(r, c)
    A = adj(n, E)
    rng = random.Random(seed)
    for _ in range(tries):
        path, used = [start], {start}
        while len(path) < n:
            u = path[-1]
            cand = [w for w in A[u] if w not in used]
            if not cand:
                break
            deg = {w: sum(1 for x in A[w] if x not in used) for w in cand}
            m = min(deg.values())
            w = rng.choice(sorted(w for w in cand if deg[w] == m))
            path.append(w)
            used.add(w)
        if len(path) == n and ((not closed) or start in A[path[-1]]):
            return tuple(path)
    return None


def cayley_s4():
    """頂點 = S₄ 的排列（SJ.sjt 的順序之外另編號），邊 = 相鄰對換。回傳 (n, edges, perms)。"""
    perms = list(permutations((1, 2, 3, 4)))
    ix = {p: i for i, p in enumerate(perms)}
    E = set()
    for p in perms:
        for k in range(3):
            q = list(p)
            q[k], q[k + 1] = q[k + 1], q[k]
            E.add(tuple(sorted((ix[p], ix[tuple(q)]))))
    return len(perms), sorted(E), perms


def line_graph(n: int, edges):
    E = [tuple(e) for e in edges]
    L = [(a, b) for a, b in combinations(range(len(E)), 2) if set(E[a]) & set(E[b])]
    return len(E), L


def connected(n: int, edges, removed=()) -> bool:
    keep = [v for v in range(n) if v not in removed]
    if not keep:
        return True
    A = adj(n, edges)
    seen, stack = {keep[0]}, [keep[0]]
    while stack:
        u = stack.pop()
        for w in A[u]:
            if w not in seen and w not in removed:
                seen.add(w)
                stack.append(w)
    return len(seen) == len(keep)


def is_eulerian(n: int, edges) -> bool:
    A = adj(n, edges)
    return connected(n, edges) and all(len(A[v]) % 2 == 0 for v in range(n))


def is_biconnected(n: int, edges) -> bool:
    return connected(n, edges) and all(connected(n, edges, (v,)) for v in range(n))


# ---------------------------------------------------------------------------
# 三、定理
# ---------------------------------------------------------------------------
def degrees(n: int, edges) -> list:
    return [len(s) for s in adj(n, edges)]


def dirac(n: int, edges) -> bool:
    return n >= 3 and all(2 * d >= n for d in degrees(n, edges))


def ore(n: int, edges) -> bool:
    A = adj(n, edges)
    d = degrees(n, edges)
    return n >= 3 and all(d[u] + d[v] >= n for u, v in combinations(range(n), 2) if v not in A[u])


def closure(n: int, edges) -> list:
    E = {tuple(sorted(e)) for e in edges}
    changed = True
    while changed:
        changed = False
        d = degrees(n, list(E))
        for u, v in combinations(range(n), 2):
            if (u, v) not in E and d[u] + d[v] >= n:
                E.add((u, v))
                changed = True
                break
    return sorted(E)


def _dist(n, edges):
    A = adj(n, edges)
    D = [[None] * n for _ in range(n)]
    for s in range(n):
        D[s][s] = 0
        q = [s]
        for u in q:
            for w in A[u]:
                if D[s][w] is None:
                    D[s][w] = D[s][u] + 1
                    q.append(w)
    return D


def rahman_kaykobad(n: int, edges) -> bool:
    A = adj(n, edges)
    d = degrees(n, edges)
    D = _dist(n, edges)
    for u, v in combinations(range(n), 2):
        if v not in A[u]:
            if D[u][v] is None or d[u] + d[v] + D[u][v] <= n:
                return False
    return True


def all_graphs(n: int):
    pairs = list(combinations(range(n), 2))
    for bits in range(1 << len(pairs)):
        yield [pairs[k] for k in range(len(pairs)) if bits >> k & 1]


def tournaments(n: int):
    pairs = list(combinations(range(n), 2))
    for bits in range(1 << len(pairs)):
        yield [(u, v) if bits >> k & 1 else (v, u) for k, (u, v) in enumerate(pairs)]


def is_strongly_connected(n: int, arcs) -> bool:
    def reach(rev):
        out = [set() for _ in range(n)]
        for u, v in arcs:
            (out[v] if rev else out[u]).add(u if rev else v)
        seen, stack = {0}, [0]
        while stack:
            u = stack.pop()
            for w in out[u]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        return len(seen) == n
    return reach(False) and reach(True)


def is_ham_digraph(n: int, arcs) -> bool:
    out = [set() for _ in range(n)]
    for u, v in arcs:
        out[u].add(v)
    for rest in permutations(range(1, n)):
        cyc = (0,) + rest
        if all(cyc[(i + 1) % n] in out[cyc[i]] for i in range(n)):
            return True
    return False


def ham_cycle_polynomial(W) -> int:
    n = len(W)
    tot = 0
    for rest in permutations(range(1, n)):
        cyc = (0,) + rest
        p = 1
        for i in range(n):
            p *= W[cyc[i]][cyc[(i + 1) % n]]
        tot += p
    return tot


# ---------------------------------------------------------------------------
def check():
    for n in range(3, 8):
        assert count_ham_cycles(*complete(n)) == factorial(n - 1) // 2
        assert count_ham_cycles(*cycle_graph(n)) == 1
        Kd = [(u, v) for u in range(n) for v in range(n) if u != v]
        assert ham_cycle_polynomial([[1 if i != j else 0 for j in range(n)] for i in range(n)]) == factorial(n - 1)
        assert is_ham_digraph(n, Kd)
    for name, (V, Ecount) in {"tetra": (4, 6), "cube": (8, 12), "octa": (6, 12), "dodeca": (20, 30), "icosa": (12, 30)}.items():
        n, E, _ = platonic(name)
        assert (n, len(E)) == (V, Ecount) and is_hamiltonian(n, E)
    c = dodeca_hamilton()
    n, E, _ = platonic("dodeca")
    Es = {frozenset(e) for e in E}
    assert len(c) == 20 and all(frozenset((c[i], c[(i + 1) % 20])) in Es for i in range(20))
    # 定理：n ≤ 5 的所有標號圖（n = 6、7 用下面 Sage 給的不同構圖）
    s = _sage()
    pool = [(n, E) for n in range(3, 6) for E in all_graphs(n)]
    if s:
        pool += [(int(k), [tuple(e) for e in edges]) for k, lst in s["small_graphs"].items() if int(k) >= 6
                 for edges, _ in lst]
    for n, E in pool:
        if True:
            h = is_hamiltonian(n, E)
            if dirac(n, E) or ore(n, E):
                assert h
            assert h == is_hamiltonian(n, closure(n, E))          # Bondy–Chvátal
            if h:
                assert is_biconnected(n, E)
            if rahman_kaykobad(n, E):
                assert is_traceable(n, E)
    # 錦標賽：Hamilton 路徑數一定是奇數（Rédei）；n ≥ 3 時 Hamilton ⇔ 強連通
    for n in range(2, 6):
        for T in tournaments(n):
            assert count_ham_paths_digraph(n, T) % 2 == 1
            if n >= 3:
                assert is_ham_digraph(n, T) == is_strongly_connected(n, T)
    # 線圖：Euler 圖的線圖是 Hamilton 圖；Hamilton 圖的線圖也是
    for n in range(3, 6):
        for E in all_graphs(n):
            if E and connected(n, E) and (is_eulerian(n, E) or is_hamiltonian(n, E)):
                assert is_hamiltonian(*line_graph(n, E))
    # 騎士：5×5 沒有封閉的巡邏（二部圖 13＋12），但有開放的；6×6 有封閉的
    n5, E5 = knight_graph(5, 5)
    parts = bipartition(n5, E5)
    assert sorted(map(len, parts)) == [12, 13]          # 兩部分不一樣大 → 不可能有 Hamilton 圈（不用搜尋）
    t5 = knight_tour(5, 5, closed=False)
    assert t5 is not None and len(set(t5)) == 25
    t6 = knight_tour(6, 6, closed=True, start=1)          # 從角落出發的 Warnsdorff 很難閉合
    E6 = {frozenset(e) for e in knight_graph(6, 6)[1]}
    assert t6 is not None and all(frozenset((t6[i], t6[(i + 1) % 36])) in E6 for i in range(36))
    # S₄ 的 Cayley 圖：SJT 是一個 Hamilton 圈
    n, E, perms = cayley_s4()
    ix = {p: i for i, p in enumerate(perms)}
    seq = [ix[p] for p in SJ.sjt(4)]
    Es = {frozenset(e) for e in E}
    assert len(E) == 36 and all(frozenset((seq[i], seq[(i + 1) % 24])) in Es for i in range(24))
    W = [[0, 2, 3], [5, 0, 7], [11, 13, 0]]
    assert ham_cycle_polynomial(W) == 2 * 7 * 11 + 3 * 13 * 5
    if s:
        hn, hE, _ = herschel()
        pn, pE, _ = petersen()
        assert (hn, len(hE)) == (11, 18) and sorted(map(len, bipartition(hn, hE))) == [5, 6]
        assert not is_hamiltonian(hn, hE) and is_traceable(hn, hE)
        assert (pn, len(pE)) == (10, 15) and not is_hamiltonian(pn, pE) and is_biconnected(pn, pE) and is_traceable(pn, pE)
        assert s["herschel"] == {"hamiltonian": False, "traceable": True, "bipartite_sizes": [5, 6]}
        assert s["petersen"] == {"hamiltonian": False, "biconnected": True}
        assert s["dodeca_isomorphic"] is True and s["platonic_hamiltonian"] == [True] * 5
        assert s["K_cycles"] == [factorial(n - 1) // 2 for n in range(3, 8)]
        assert s["K_dicycles"] == [factorial(n - 1) for n in range(3, 7)]
        for key, lst in s["small_graphs"].items():
            n = int(key)
            for edges, h in lst:
                assert is_hamiltonian(n, [tuple(e) for e in edges]) == h
        assert s["tournament_paths_odd"] is True and s["tournament_ham_iff_strong"] is True
        assert s["knight"] == {"5x5_ham": False, "5x5_traceable": True, "6x6_ham": True}
        assert s["cayley_s4_ham"] is True and s["cayley_s4_edges"] == 36
        assert s["ham_poly"] == ham_cycle_polynomial(W)
    return bool(s)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("hamilton：K_n 的圈數、正多面體、Dirac／Ore／閉包、Rahman–Kaykobad、Rédei、錦標賽、線圖、騎士、S₄ Cayley 圖、Herschel、Petersen 全部驗證通過"
          + ("（已和 Sage 對照）" if sage else "（Sage 未對照）"))
