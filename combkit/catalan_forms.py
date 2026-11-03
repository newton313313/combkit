"""
catalan_forms.py —— 卡塔蘭物件的「形狀資料」（catart 平面藝術用；純 Python，不 import manim）。

每一種物件都能完整列舉，個數一律用公式或第二種方法核對：
    triangle_faces(m, diagonals)      三角剖分的 m−2 個三角形 (a, b, c)
    face_type(m, face)                三角形的形狀：三段弧長由小到大，例如 (1, 2, 4)
    face_types(m)                     m 邊形所有可能的形狀（由尖到鈍排序）
    segner_counts(n)                  Segner 遞迴的各項 C_k C_{n−1−k}（binary_trees(n) 依此分組）
    narayana(n, k)                    Narayana 數 N(n, k)，k = 1…n
    peaks(word) / dyck_heights(word)  Dyck 字的山峰數、高度序列
    cell_counts(n)                    Dyck 路徑圖上每個菱形格被幾條路徑蓋住：{(x, y): 條數}
    arc_depths(word)                  配對的弧與巢狀深度：[(i, j, 深度)]，外層先
    noncrossing_partitions(n)         {0…n−1} 的全部不交叉分割（區塊由小到大的 tuple）
    tamari_covers(n)                  Tamari 格的覆蓋關係：(樹列表, [(i, j)]）
    tamari_ranks(n)                   每棵樹到最小元的最長鏈長度
    tamari_layers(n)                  Hasse 圖的分層（重心法排序）
    tree_flip(t, u, m)                兩棵樹的三角剖分差幾條對角線（覆蓋關係應差一條）
    mondrian(tree, x, y, w, h)        二元樹 → 交替直切橫切的矩形分割：[(x, y, w, h, 深度)]
    polyominoes(n)                    半周長 n+1 的全部平行四邊形多連方：[(寬, 方格集合)]
    block_layout(counts, W, H, aspect, gap)  把幾群格子排成直欄：(每群的中心座標, 格高)
"""
from __future__ import annotations

from functools import lru_cache
from itertools import combinations
from math import ceil, comb

from combkit.counting import (binary_trees, catalan, dyck_to_matching, dyck_words, is_dyck, is_noncrossing,
                              tree_to_triangulation, triangulations)


# ---------- 三角剖分 ----------

def triangle_faces(m: int, diagonals) -> list:
    """由對角線與邊界邊找出全部三角形（三個頂點兩兩相連、且內部沒有別的對角線穿過）。"""
    edges = {tuple(sorted(d)) for d in diagonals} | {tuple(sorted((i, (i + 1) % m))) for i in range(m)}
    return [f for f in combinations(range(m), 3) if all(tuple(sorted(e)) in edges for e in combinations(f, 2))]


def face_type(m: int, face) -> tuple:
    a, b, c = sorted(face)
    return tuple(sorted((b - a, c - b, m - (c - a))))


def face_types(m: int) -> list:
    return sorted({face_type(m, f) for f in combinations(range(m), 3)})


def segner_counts(n: int) -> list:
    return [catalan(k) * catalan(n - 1 - k) for k in range(n)]


# ---------- Dyck 路徑 ----------

def narayana(n: int, k: int) -> int:
    return comb(n, k) * comb(n, k - 1) // n


def dyck_heights(word: str) -> list:
    h = [0]
    for c in word:
        h.append(h[-1] + (1 if c == "U" else -1))
    return h


def peaks(word: str) -> int:
    return word.count("UD")


def cell_counts(n: int) -> dict:
    """把路徑下方切成單位菱形（中心 (x, y)，x+y 為奇，y ≥ 1）；回傳每格被幾條路徑蓋住（h(x) ≥ y+1）。"""
    out = {}
    for w in dyck_words(n):
        h = dyck_heights(w)
        for x in range(1, 2 * n):
            for y in range(1, h[x]):
                if (x + y) % 2 == 1:
                    out[(x, y)] = out.get((x, y), 0) + 1
    return out


def arc_depths(word: str) -> list:
    """(i, j, 深度)：深度 0 是最外層；依 (深度, i) 排序，畫的時候外層先畫。"""
    pairs = dyck_to_matching(word)
    out = []
    for i, j in pairs:
        d = sum(1 for a, b in pairs if a < i and j < b)
        out.append((i, j, d))
    return sorted(out, key=lambda t: (t[2], t[0]))


# ---------- 不交叉分割 ----------

def _set_partitions(n: int):
    """限制增長字串列舉全部集合分割（個數是 Bell 數）。"""
    def rec(i, a, top):
        if i == n:
            yield tuple(a)
            return
        for v in range(top + 2):
            a.append(v)
            yield from rec(i + 1, a, max(top, v))
            a.pop()
    yield from rec(0, [], -1)


def noncrossing_partitions(n: int) -> list:
    out = []
    for a in _set_partitions(n):
        blocks = {}
        for i, v in enumerate(a):
            blocks.setdefault(v, []).append(i)
        B = tuple(tuple(b) for b in blocks.values())
        if is_noncrossing(B):
            out.append(B)
    return sorted(out, key=lambda B: (len(B), B))


# ---------- Tamari 格 ----------

def _rotations(t):
    """t 的所有一步右旋 ((a, b), c) → (a, (b, c))。"""
    if t is None:
        return
    a, c = t
    if a is not None:
        yield (a[0], (a[1], c))
    for x in _rotations(a):
        yield (x, c)
    for x in _rotations(c):
        yield (a, x)


def tamari_covers(n: int):
    T = list(binary_trees(n))
    idx = {t: i for i, t in enumerate(T)}
    E = sorted({(idx[t], idx[u]) for t in T for u in _rotations(t)})
    return T, E


def tamari_ranks(n: int) -> list:
    T, E = tamari_covers(n)
    pred = {i: [] for i in range(len(T))}
    for a, b in E:
        pred[b].append(a)

    @lru_cache(maxsize=None)
    def r(i):
        return max((r(a) + 1 for a in pred[i]), default=0)

    return [r(i) for i in range(len(T))]


def tamari_layers(n: int, sweeps: int = 12) -> list:
    """Hasse 圖的分層：每層是樹的編號，用重心法來回排序以減少交叉。"""
    _, E = tamari_covers(n)
    R = tamari_ranks(n)
    L = [[i for i, r in enumerate(R) if r == k] for k in range(max(R) + 1)]
    nb = {i: [] for i in range(len(R))}
    for a, b in E:
        nb[a].append(b)
        nb[b].append(a)

    def pos(layer):
        return {v: (k - (len(layer) - 1) / 2) for k, v in enumerate(layer)}

    for s in range(sweeps):
        order = range(1, len(L)) if s % 2 == 0 else range(len(L) - 2, -1, -1)
        for k in order:
            ref = pos(L[k - 1 if s % 2 == 0 else k + 1])
            L[k].sort(key=lambda v: (sum(ref[u] for u in nb[v] if u in ref) / max(1, sum(u in ref for u in nb[v])), v))
    return L


def tree_flip(t, u, m: int) -> int:
    A = {tuple(sorted(d)) for d in tree_to_triangulation(t, 0, m - 1)}
    B = {tuple(sorted(d)) for d in tree_to_triangulation(u, 0, m - 1)}
    return len(A - B)


# ---------- Mondrian：二元樹的矩形分割 ----------

def _leaves(t) -> int:
    return 1 if t is None else _leaves(t[0]) + _leaves(t[1])


def mondrian(tree, x=0.0, y=0.0, w=1.0, h=1.0, depth=0) -> list:
    """每個內部節點切一刀，深度偶數直切、奇數橫切；兩邊的面積比＝左右子樹的葉子數比。回傳每個葉子的矩形。"""
    if tree is None:
        return [(x, y, w, h, depth)]
    a, b = tree
    f = _leaves(a) / _leaves(tree)
    if depth % 2 == 0:
        return mondrian(a, x, y, w * f, h, depth + 1) + mondrian(b, x + w * f, y, w * (1 - f), h, depth + 1)
    return mondrian(a, x, y + h * (1 - f), w, h * f, depth + 1) + mondrian(b, x, y, w, h * (1 - f), depth + 1)


# ---------- 平行四邊形多連方 ----------

def polyominoes(n: int) -> list:
    """半周長 n+1：上下兩條格路從 (0,0) 走到 (a,b)（a+b=n+1），只在兩端相遇。回傳 [(a, frozenset 方格 (x, y))]，依寬 a 排序。"""
    out = []
    for a in range(1, n + 1):
        b = n + 1 - a
        ws = _paths(a, b)
        for up in ws:
            if up[0] != "N":
                continue
            for lo in ws:
                if lo[0] != "E" or not _strict(up, lo):
                    continue
                out.append((a, _cells(up, lo, a)))
    return out


def _paths(a: int, b: int) -> list:
    L = a + b
    return ["".join("E" if i in s else "N" for i in range(L)) for s in combinations(range(L), a)]


def _strict(up: str, lo: str) -> bool:
    """除了兩端，上路徑嚴格在下路徑的左上方（同步數時 y_up > y_lo）。"""
    yu = yl = 0
    for k in range(len(up) - 1):
        yu += up[k] == "N"
        yl += lo[k] == "N"
        if yu <= yl:
            return False
    return True


def _cells(up: str, lo: str, a: int) -> frozenset:
    def top(w):
        y, h = 0, {}
        x = 0
        for c in w:
            if c == "N":
                y += 1
            else:
                h[x] = y
                x += 1
        return h

    hi, low = top(up), top(lo)
    return frozenset((x, y) for x in range(a) for y in range(low[x], hi[x]))


# ---------- 版面 ----------

def block_layout(counts, W: float, H: float, aspect: float = 1.0, gap: float = 0.8):
    """把幾群格子各排成直欄，群與群之間空 gap 格寬；挑格子最大的列數 r。每群由上往下、由左往右填，格子中心對齊原點。
    回傳 (groups, cell_h)：groups[k] 是第 k 群的中心座標；格寬 = aspect·cell_h。"""
    best = None
    for r in range(1, max(counts) + 1):
        cols = [ceil(c / r) for c in counts]
        total = sum(cols) + gap * (len(cols) - 1)
        s = min(H / r, W / (total * aspect))
        if best is None or s > best[0] * (1 + 1e-9):
            best = (s, r, cols, total)
    s, r, cols, total = best
    groups = []
    x = -total * aspect * s / 2
    for c, nc in zip(counts, cols):
        pts = []
        for k in range(c):
            i, j = k % r, k // r
            rows = r if j < nc - 1 or c % r == 0 else c % r
            pts.append((x + (j + 0.5) * aspect * s, ((rows - 1) / 2 - i) * s))
        groups.append(pts)
        x += (nc + gap) * aspect * s
    return groups, s


def check() -> bool:
    for m, n in ((6, 4), (7, 5), (8, 6), (9, 7)):
        T = triangulations(m)
        assert len(T) == catalan(n)
        for D in T:
            F = triangle_faces(m, D)
            assert len(F) == m - 2
            assert sum(sum(face_type(m, f)) for f in F) == m * (m - 2)
        assert {face_type(m, f) for D in T for f in triangle_faces(m, D)} == set(face_types(m))
    assert [len(face_types(m)) for m in (6, 7, 8, 9)] == [3, 4, 5, 7]
    assert segner_counts(5) == [14, 5, 4, 5, 14] and segner_counts(6) == [42, 14, 10, 10, 14, 42]
    assert segner_counts(7) == [132, 42, 28, 25, 28, 42, 132] and sum(segner_counts(7)) == 429
    # binary_trees 確實依左子樹大小分組（Segner 版面靠這件事）
    for n in (4, 5, 6):
        k = 0
        for g, c in enumerate(segner_counts(n)):
            for t in binary_trees(n)[k:k + c]:
                assert (0 if t[0] is None else _leaves(t[0]) - 1) == g
            k += c
    # Narayana：公式 vs 數山峰
    for n in (5, 6, 7):
        W = dyck_words(n)
        assert all(is_dyck(w) for w in W)
        got = [sum(peaks(w) == k for w in W) for k in range(1, n + 1)]
        assert got == [narayana(n, k) for k in range(1, n + 1)]
    assert [narayana(5, k) for k in range(1, 6)] == [1, 10, 20, 10, 1]
    # 菱形格：各格條數之和 = 全部路徑下方的菱形數（每欄 h(x)//2 格）
    for n in (4, 5, 6):
        area = sum(h // 2 for w in dyck_words(n) for h in dyck_heights(w))
        assert sum(cell_counts(n).values()) == area
    assert max(cell_counts(6).values()) < 132
    # 配對：弧數 = n、巢狀深度和用另一種算法（高度）核對
    for w in dyck_words(5):
        A = arc_depths(w)
        assert len(A) == 5
        h = dyck_heights(w)
        assert sum(d for _, _, d in A) == sum(h[i + 1] - 1 for i, c in enumerate(w) if c == "U")
    # 不交叉分割：卡塔蘭，依區塊數是 Narayana
    for n in (4, 5, 6):
        P = noncrossing_partitions(n)
        assert len(P) == catalan(n)
        assert [sum(len(B) == k for B in P) for k in range(1, n + 1)] == [narayana(n, k) for k in range(1, n + 1)]
    # Tamari：邊數 = C_n(n−1)/2，每條覆蓋都是一次對角線翻轉，最長鏈 n(n−1)/2
    for n in (3, 4, 5):
        T, E = tamari_covers(n)
        assert len(T) == catalan(n) and len(E) == catalan(n) * (n - 1) // 2
        assert all(tree_flip(T[a], T[b], n + 2) == 1 for a, b in E)
        R = tamari_ranks(n)
        assert max(R) == n * (n - 1) // 2 and R.count(0) == 1 and R.count(max(R)) == 1
        assert all(R[a] < R[b] for a, b in E)
        assert sorted(v for l in tamari_layers(n) for v in l) == list(range(len(T)))
    # Mondrian：n+1 個矩形，面積和 1，且不同的樹給不同的圖
    for n in (3, 4, 5):
        seen = set()
        for t in binary_trees(n):
            M = mondrian(t)
            assert len(M) == n + 1
            assert abs(sum(r[2] * r[3] for r in M) - 1) < 1e-12
            seen.add(tuple(round(v, 9) for r in M for v in r[:4]))
        assert len(seen) == catalan(n)
    # 多連方：個數是卡塔蘭、依寬度是 Narayana、周長核對、彼此不同
    for n in (3, 4, 5, 6):
        P = polyominoes(n)
        assert len(P) == catalan(n) and len({c for _, c in P}) == catalan(n)
        assert [sum(a == k for a, _ in P) for k in range(1, n + 1)] == [narayana(n, k) for k in range(1, n + 1)]
        for a, c in P:
            per = sum(4 - sum((x + dx, y + dy) in c for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))) for x, y in c)
            assert per == 2 * (n + 1) and max(x for x, _ in c) + 1 == a
    # 版面：格子數對、都在框內
    G, s = block_layout(segner_counts(6), 13.2, 6.6)
    assert [len(g) for g in G] == segner_counts(6)
    assert all(abs(x) <= 6.6 + 1e-9 - s / 2 + 1e-9 and abs(y) <= 3.3 - s / 2 + 1e-9 for g in G for x, y in g)
    return True


if __name__ == "__main__":
    check()
    print("catalan_forms：三角形、Narayana、不交叉分割、Tamari、Mondrian、多連方全部驗證通過")
