# 由 combkit/tools/sync_from_sjt_perm.py 從 sjt_perm 專案的 codes/utils/perm_hedron.py 複製；請改 sjt_perm 那份再同步。
"""
perm_hedron.py —— 排列多面體（permutohedron）的數學（純 Python＋numpy，不 import manim；記作 PH）

（相對路徑以 manim\\projects\\sjt_perm\\codes\\ 為基準。）來源：維基〈Permutohedron〉（ref\\wiki2\\Permutohedron\\）。
頂點、邊、投影沿用 utils/sjt.py（SJ）。和 SageMath 的對照：codes\\sage_check\\perm_hedron_sage.py → perm_hedron_sage.json。
    python utils/perm_hedron.py      自我測試 check()，最後印出「perm_hedron：…全部驗證通過」

一、頂點與邊
    vertices(n) = SJ.permutohedron_vertices(n)；edges(n) = SJ.permutohedron_edges(n)
    degree(n) = n − 1；edge_count(n) = (n − 1)·n!/2；coord_sum(n) = n(n+1)/2；edge_length2(a, b)（邊長平方 = 2）
    edge_places(a, b)            一條邊交換的兩個「位置」(i, j)（0 起算）——邊的方向／顏色；n = 4 共 C(4,2) = 6 種
    PLACE_COLORS                 6 種位置對 → 顏色名（和維基的圖一樣：最後兩位 (2, 3) 是紅、前兩位 (0, 1) 是藍）
二、面 ＝ 有序集合分割（strict weak ordering）
    ordered_partitions(n)        {1..n} 的有序分割 (B_1, …, B_k)（每塊是 frozenset，依序是「最小的值放在 B_1 的位置」）
    face_vertices(blocks)        這個面的頂點：B_1 的位置拿最小的 |B_1| 個值、B_2 拿接下來的……
    face_dim(blocks) = n − k；face_counts(n)[d] = 維數 d 的面數；T(n, k) = k!·S(n, k)（stirling2）；ordered_bell(n)
    facets(n)                    非空真子集 S ↔ 面 (S, Sᶜ)：2ⁿ − 2 個；facet_vertex_count(n, |S|) = |S|!·(n − |S|)!
    rado_inside(x)               Rado 的不等式：Σ_{i∈S} x_i ≥ |S|(|S|+1)/2（全部 S）且總和 = n(n+1)/2 → 在多面體裡
三、其他性質
    zonotope_vertices(n)         線段 [e_i, e_j]（i < j）的 Minkowski 和：每個頂點是一個「錦標賽」的得分向量；
                                 加 (1, …, 1) 後的凸包就是排列多面體（極點 = (1..n) 的排列）
    lattice_gens(n)              A*_{n−1} 的生成向量：(1, …, 1, −(n−1))、…（每個坐標 ≡ 1 mod n，總和 0）
    tile_index(x, n)             點 x（坐標和 = n(n+1)/2）落在哪一塊平移的多面體裡（格點向量）；None = 落在邊界
    act(g, v)                    S_n 作用在坐標上（頂點傳遞）
check()
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial
from pathlib import Path

import numpy as np

from combkit import sjt as SJ  # noqa: E402

SAGE_JSON = Path(__file__).resolve().parent / "data" / "perm_hedron_sage.json"
PLACE_COLORS = {(0, 1): "blue", (0, 2): "green", (0, 3): "purple", (1, 2): "orange", (1, 3): "teal", (2, 3): "red"}


# ---------------------------------------------------------------------------
def vertices(n: int) -> list:
    return SJ.permutohedron_vertices(n)


def edges(n: int) -> list:
    return SJ.permutohedron_edges(n)


def degree(n: int) -> int:
    return n - 1


def edge_count(n: int) -> int:
    return (n - 1) * factorial(n) // 2


def coord_sum(n: int) -> int:
    return n * (n + 1) // 2


def edge_length2(a, b) -> int:
    return sum((x - y) ** 2 for x, y in zip(a, b))


def edge_places(a, b) -> tuple:
    d = tuple(i for i in range(len(a)) if a[i] != b[i])
    assert len(d) == 2
    return d


# ---------------------------------------------------------------------------
def ordered_partitions(n: int) -> list:
    """{1..n} 的所有有序分割，每塊是 frozenset（元素是「位置」1..n）。"""
    out = []
    for labels in product(range(n), repeat=n):
        k = max(labels) + 1
        if set(labels) == set(range(k)):
            out.append(tuple(frozenset(i + 1 for i in range(n) if labels[i] == b) for b in range(k)))
    return out


def face_vertices(blocks) -> list:
    n = sum(len(b) for b in blocks)
    out = []
    for v in vertices(n):
        lo, ok = 0, True
        for b in blocks:
            vals = {v[i - 1] for i in b}
            if vals != set(range(lo + 1, lo + len(b) + 1)):
                ok = False
                break
            lo += len(b)
        if ok:
            out.append(v)
    return out


def face_dim(blocks) -> int:
    return sum(len(b) for b in blocks) - len(blocks)


def stirling2(n: int, k: int) -> int:
    if n == k:
        return 1
    if k == 0 or k > n:
        return 0
    return k * stirling2(n - 1, k) + stirling2(n - 1, k - 1)


def T(n: int, k: int) -> int:
    return factorial(k) * stirling2(n, k)


def ordered_bell(n: int) -> int:
    return sum(T(n, k) for k in range(1, n + 1))


def face_counts(n: int) -> list:
    """[f_0, f_1, …, f_{n−1}]：由有序分割數出來。"""
    c = [0] * n
    for bl in ordered_partitions(n):
        c[face_dim(bl)] += 1
    return c


def facets(n: int) -> list:
    return [(frozenset(S), frozenset(set(range(1, n + 1)) - set(S)))
            for r in range(1, n) for S in combinations(range(1, n + 1), r)]


def facet_vertex_count(n: int, s: int) -> int:
    return factorial(s) * factorial(n - s)


def rado_inside(x, tol: float = 1e-9) -> bool:
    n = len(x)
    if abs(sum(x) - coord_sum(n)) > 1e-7:
        return False
    return all(sum(x[i] for i in S) >= r * (r + 1) / 2 - tol for r in range(1, n) for S in combinations(range(n), r))


# ---------------------------------------------------------------------------
def zonotope_vertices(n: int) -> set:
    """Σ_{i<j} [e_i, e_j] 的所有「頂點候選」：每條線段取一端（i 或 j 得 1 分）→ 得分向量，再加 (1, …, 1)。"""
    pairs = list(combinations(range(n), 2))
    out = set()
    for choice in product((0, 1), repeat=len(pairs)):
        s = [1] * n
        for (i, j), c in zip(pairs, choice):
            s[j if c else i] += 1
        out.add(tuple(s))
    return out


def lattice_gens(n: int) -> list:
    return [tuple(-(n - 1) if i == k else 1 for i in range(n)) for k in range(n - 1, -1, -1)]


def tile_index(x, n: int):
    """x 在哪一塊（平移向量 L ∈ A*_{n−1} 的整數組合）：試 −5..5 的係數，嚴格在內部才算。"""
    gens = lattice_gens(n)[: n - 1]
    hits = []
    for cs in product(range(-5, 6), repeat=n - 1):
        L = [sum(c * g[i] for c, g in zip(cs, gens)) for i in range(n)]
        y = [x[i] - L[i] for i in range(n)]
        if rado_inside(y, tol=-1e-9):           # 負的容差 = 嚴格不等式
            hits.append(tuple(L))
    return hits[0] if len(hits) == 1 else None


def act(g, v) -> tuple:
    """g 是位置的排列（0 起算）：新頂點的第 i 個坐標 = v[g[i]]。"""
    return tuple(v[g[i]] for i in range(len(v)))


# ---------------------------------------------------------------------------
def _sage() -> dict:
    return json.loads(SAGE_JSON.read_text(encoding="utf-8")) if SAGE_JSON.exists() else {}


def check():
    for n in range(2, 6):
        V, E = vertices(n), edges(n)
        assert len(V) == factorial(n) and len(E) == edge_count(n)
        assert all(sum(v) == coord_sum(n) for v in V)
        deg = {v: 0 for v in V}
        for a, b in E:
            deg[a] += 1
            deg[b] += 1
            assert edge_length2(a, b) == 2
        assert set(deg.values()) == {degree(n)}
        fc = face_counts(n)
        assert fc == [T(n, n - d) for d in range(n)] and sum(fc) == ordered_bell(n)
        assert fc[n - 2] == len(facets(n)) == 2 ** n - 2
        assert fc[0] == len(V) and fc[1] == len(E)
        for bl in ordered_partitions(n):
            assert len(face_vertices(bl)) == np.prod([factorial(len(b)) for b in bl])
        for S, Sc in facets(n):
            assert len(face_vertices((S, Sc))) == facet_vertex_count(n, len(S))
        assert all(rado_inside(v) for v in V)
        Z = zonotope_vertices(n)
        assert set(V) <= Z and all(rado_inside(z) for z in Z)
        for g in permutations(range(n)):
            img = {act(g, v) for v in V}
            assert img == set(V)
            assert all(frozenset((act(g, a), act(g, b))) in {frozenset(e) for e in E} for a, b in E[:6])
    assert [ordered_bell(n) for n in range(1, 6)] == [1, 3, 13, 75, 541]
    assert [[T(n, k) for k in range(1, n + 1)] for n in range(1, 6)] == [
        [1], [1, 2], [1, 6, 6], [1, 14, 36, 24], [1, 30, 150, 240, 120]]
    # 維基的例子：(3,2,1,4)—(2,3,1,4) 是藍色邊（前兩位）；頂上的正方形 = 子集 {3, 4}
    a, b = (3, 2, 1, 4), (2, 3, 1, 4)
    assert frozenset((a, b)) in {frozenset(e) for e in edges(4)} and PLACE_COLORS[edge_places(a, b)] == "blue"
    top = face_vertices((frozenset({3, 4}), frozenset({1, 2})))
    assert sorted(top) == [(3, 4, 1, 2), (3, 4, 2, 1), (4, 3, 1, 2), (4, 3, 2, 1)]
    sq = [bl for bl in ordered_partitions(4) if face_dim(bl) == 2 and len(face_vertices(bl)) == 4]
    hx = [bl for bl in ordered_partitions(4) if face_dim(bl) == 2 and len(face_vertices(bl)) == 6]
    assert (len(sq), len(hx)) == (6, 8)
    assert len({edge_places(*e) for e in edges(4)}) == comb(4, 2) == 6
    # 鋪滿：A*_{n−1} 的生成向量，每個坐標 ≡ 1 (mod n)、總和 0
    assert lattice_gens(4) == [(1, 1, 1, -3), (1, 1, -3, 1), (1, -3, 1, 1), (-3, 1, 1, 1)]
    for n in (3, 4):
        for g in lattice_gens(n):
            assert sum(g) == 0 and all(c % n == 1 % n for c in g)
    rng = np.random.default_rng(3)
    for n in (3, 4):
        for _ in range(60):
            z = rng.normal(size=n) * 2
            x = list(z - z.mean() + (n + 1) / 2)
            t = tile_index(x, n)
            assert t is not None                    # 隨機點幾乎一定在某一塊的內部，而且只在一塊裡
    # Sage（polytopes.permutahedron、stirling_number2）
    s = _sage()
    if s:
        for n in range(2, 6):
            assert s["f_vector"][str(n)] == [1] + face_counts(n)          # Sage 的 f 向量前面多一個空面
            assert s["n_vertices"][str(n)] == factorial(n) and s["n_edges"][str(n)] == edge_count(n)
            assert s["edge_len2"][str(n)] == 2 and s["dim"][str(n)] == n - 1
        assert s["stirling_T"] == [[T(n, k) for k in range(1, n + 1)] for n in range(1, 7)]
        assert s["ordered_bell"] == [ordered_bell(n) for n in range(1, 7)]
        assert s["zonotope_equal"] == [True, True, True]
        assert s["facet_sizes4"] == sorted(len(face_vertices(f)) for f in facets(4))
    return bool(s)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("perm_hedron：頂點、邊、面＝有序分割、T(n,k)、Rado、zonotope、鋪滿、頂點傳遞全部驗證通過"
          + ("（已和 Sage 對照）" if sage else "（Sage 未對照）"))
