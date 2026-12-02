# 由 combkit/tools/sync_from_sjt_perm.py 從 sjt_perm 專案的 codes/utils/sjt.py 複製；請改 sjt_perm 那份再同步。
"""
sjt.py —— Steinhaus–Johnson–Trotter 演算法（plain changes）的數學（純 Python，不 import manim）

排列一律寫成 1 起算的值組成的 tuple，例如 (1, 3, 2)；位置 0 起算。

產生全部排列（四種做法，自我測試核對四者完全相同）
    sjt_recursive(n)        遞迴：在 n−1 的序列的每一個排列裡插入 n，第 0、2、4… 塊由右往左，第 1、3… 塊由左往右
    sjt_greedy(n)           貪心：每次把「能移動的最大數」和左或右鄰居交換，得到沒出現過的排列（Williams 2013）
    johnson_next(p)         Johnson (1963) 的原始版：由 1..i−1 的奇偶決定 i 往左或往右；回傳下一個排列或 None
    sjt_johnson(n)          反覆呼叫 johnson_next
    even_states(n)          Even (1973) 的方向版：回傳每一步的 (排列, 方向)；方向 −1 左、+1 右、0 停
    sjt_even(n)             even_states 只取排列
    sjt(n)                  = sjt_recursive(n)（快取）
序列的性質
    swap_index(p, q)        p、q 只差相鄰兩格交換時，回傳左邊那格的位置 k（交換 k、k+1），否則 None
    moved_value(p, q)       那次交換裡較大的數（「這一步是誰在動」）
    moves_by_value(n)       {m: m 在整個序列裡移動的次數}；= (m−1)·(m−1)!
    is_hamiltonian_cycle(seq)  每個排列恰好一次、相鄰兩個（含最後→第一個）都只差一次相鄰交換
    rank(p)、unrank(n, r)   SJT 序列裡的編號（0 起算）與反函數
奇偶、逆序、階乘進位
    parity(p)               0 偶、1 奇（逆序數的奇偶）
    inversions(p)           逆序數
    inversion_vector(p)     (c_1, …, c_n)，c_i = i 右邊比 i 小的數的個數（維基的定義）
    factorial_number(c)     Σ c_i·(i−1)!（維基的例子 (3,1,4,5,2) → (0,0,2,1,1) → 34）
    reflected_gray(n)       反射式混合進位 Gray 碼（c_n 變得最快）；等於 SJT 的逆序向量序列
    same_parity_list(n, par)  只取偶（par=0）或奇排列：SJT 每隔一個取一個
Even 版的代價
    even_scan_cost(n)       找「最大的可動數」由 n 往下數到 m 要看 n−m+1 個數；全部步數的總和與平均
排列多面體與 Cayley 圖
    inverse(p)
    permutohedron_vertices(n)   頂點 = (1..n) 的排列向量；SJT 第 t 個排列 π 對應頂點 π 的逆
    permutohedron_edges(n)      兩頂點相鄰 ⇔ 只差把兩個相差 1 的值互換
    project(v)              把 R^n 裡的點投影到和 (1,…,1) 垂直的 n−1 維座標（正交基）；n = 3 給平面、n = 4 給空間
其他
    bell_violations(seq)    敲鐘的現代規則：同一個鐘連續三行在同一位置 → 回傳 (行號, 鐘) 清單
    particle_orders(xs, vs) Steinhaus 的粒子：x_i + v_i t 的由左到右順序，依時間列出所有不同的順序
    max_particle_orders(n)  C(n,2)+1：每一對最多超車一次
    heap(n)                 Heap 演算法（對照：交換的兩格常常不相鄰）
    check()                 自我測試
"""
from __future__ import annotations

from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial, sqrt


# ---------------------------------------------------------------------------
# 1. 四種產生法
# ---------------------------------------------------------------------------
def sjt_recursive(n: int) -> list:
    if n == 1:
        return [(1,)]
    out = []
    for b, q in enumerate(sjt_recursive(n - 1)):
        spots = range(n - 1, -1, -1) if b % 2 == 0 else range(n)
        for j in spots:
            out.append(q[:j] + (n,) + q[j:])
    return out


@lru_cache(maxsize=None)
def _sjt_cached(n: int) -> tuple:
    return tuple(sjt_recursive(n))


def sjt(n: int) -> list:
    return list(_sjt_cached(n))


def sjt_greedy(n: int) -> list:
    p = tuple(range(1, n + 1))
    seen, out = {p}, [p]
    while True:
        pos = {v: i for i, v in enumerate(p)}
        for m in range(n, 1, -1):
            nxt = None
            for d in (-1, 1):
                k = pos[m] + d
                if 0 <= k < n:
                    q = list(p)
                    q[pos[m]], q[k] = q[k], q[pos[m]]
                    q = tuple(q)
                    if q not in seen:
                        nxt = q
                        break
            if nxt:
                break
        else:
            return out
        p = nxt
        seen.add(p)
        out.append(p)


def parity(p) -> int:
    return inversions(p) % 2


def inversions(p) -> int:
    return sum(1 for i, j in combinations(range(len(p)), 2) if p[i] > p[j])


def johnson_next(p):
    n = len(p)
    x = {v: i for i, v in enumerate(p)}
    for i in range(n, 1, -1):
        sub = tuple(v for v in p if v < i)                  # 1..i−1 在 p 裡的先後順序
        y = x[i] - 1 if parity(sub) == 0 else x[i] + 1
        if 0 <= y < n and p[y] < i:
            q = list(p)
            q[x[i]], q[y] = q[y], q[x[i]]
            return tuple(q)
    return None


def sjt_johnson(n: int) -> list:
    out = [tuple(range(1, n + 1))]
    while (q := johnson_next(out[-1])) is not None:
        out.append(q)
    return out


def even_states(n: int) -> list:
    p = list(range(1, n + 1))
    d = [0] + [-1] * (n - 1)
    out = [(tuple(p), tuple(d))]
    while True:
        movable = [i for i in range(n) if d[i] != 0]
        if not movable:
            return out
        i = max(movable, key=lambda k: p[k])
        m, s = p[i], d[i]
        j = i + s
        p[i], p[j] = p[j], p[i]
        d[i], d[j] = d[j], d[i]
        k = j + s
        if k < 0 or k >= n or p[k] > m:
            d[j] = 0
        for t in range(n):
            if p[t] > m:
                d[t] = 1 if t < j else -1
        out.append((tuple(p), tuple(d)))


def sjt_even(n: int) -> list:
    return [p for p, _ in even_states(n)]


# ---------------------------------------------------------------------------
# 2. 序列的性質
# ---------------------------------------------------------------------------
def swap_index(p, q):
    diff = [i for i in range(len(p)) if p[i] != q[i]]
    if len(diff) == 2 and diff[1] == diff[0] + 1 and p[diff[0]] == q[diff[1]] and p[diff[1]] == q[diff[0]]:
        return diff[0]
    return None


def moved_value(p, q) -> int:
    k = swap_index(p, q)
    return max(p[k], p[k + 1])


def moves_by_value(n: int) -> dict:
    seq = sjt(n)
    out = {m: 0 for m in range(2, n + 1)}
    for p, q in zip(seq, seq[1:]):
        out[moved_value(p, q)] += 1
    return out


def is_hamiltonian_cycle(seq) -> bool:
    n = len(seq[0])
    return (len(seq) == factorial(n) == len(set(seq))
            and all(swap_index(p, q) is not None for p, q in zip(seq, seq[1:] + seq[:1])))


def rank(p) -> int:
    n = len(p)
    if n == 1:
        return 0
    j = p.index(n)
    q = tuple(v for v in p if v != n)
    r = rank(q)
    return r * n + ((n - 1 - j) if r % 2 == 0 else j)


def unrank(n: int, r: int) -> tuple:
    if n == 1:
        return (1,)
    rq, k = divmod(r, n)
    q = unrank(n - 1, rq)
    j = (n - 1 - k) if rq % 2 == 0 else k
    return q[:j] + (n,) + q[j:]


# ---------------------------------------------------------------------------
# 3. 逆序向量、階乘進位、Gray 碼
# ---------------------------------------------------------------------------
def inversion_vector(p) -> tuple:
    pos = {v: i for i, v in enumerate(p)}
    return tuple(sum(1 for w in p[pos[i] + 1:] if w < i) for i in range(1, len(p) + 1))


def factorial_number(c) -> int:
    return sum(ci * factorial(i) for i, ci in enumerate(c))


def reflected_gray(n: int) -> list:
    """(c_1, …, c_n)，c_i ∈ [0, i−1]；c_n 走得最快，方向由 c_2 + … + c_{n−1} 的奇偶決定。"""
    if n == 1:
        return [(0,)]
    out = []
    for b, c in enumerate(reflected_gray(n - 1)):
        up = sum(c) % 2 == 0
        for v in (range(n) if up else range(n - 1, -1, -1)):
            out.append(c + (v,))
    return out


def same_parity_list(n: int, par: int = 0) -> list:
    return [p for p in sjt(n) if parity(p) == par]


def even_scan_cost(n: int) -> tuple:
    """每一步把要動的數 m 找出來要看 n − m + 1 個數（由 n 往下）。回傳 (總代價, 步數, 平均)。"""
    mv = moves_by_value(n)
    total = sum((n - m + 1) * k for m, k in mv.items())
    steps = sum(mv.values())
    return total, steps, total / steps


# ---------------------------------------------------------------------------
# 4. 排列多面體
# ---------------------------------------------------------------------------
def inverse(p) -> tuple:
    out = [0] * len(p)
    for i, v in enumerate(p):
        out[v - 1] = i + 1
    return tuple(out)


def permutohedron_vertices(n: int) -> list:
    return list(permutations(range(1, n + 1)))


def permutohedron_edges(n: int) -> list:
    vs = permutohedron_vertices(n)
    out = []
    for a, b in combinations(vs, 2):
        diff = [i for i in range(n) if a[i] != b[i]]
        if len(diff) == 2 and abs(a[diff[0]] - a[diff[1]]) == 1:
            out.append((a, b))
    return out


def _basis(n: int) -> list:
    """和 (1,…,1) 垂直的正交基（Gram–Schmidt，e_1 − e_2, …）。"""
    vecs = []
    for k in range(1, n):
        v = [1.0] * k + [-float(k)] + [0.0] * (n - k - 1)
        s = sqrt(sum(x * x for x in v))
        vecs.append([x / s for x in v])
    return vecs


def project(v) -> tuple:
    n = len(v)
    c = (n + 1) / 2
    return tuple(sum((v[i] - c) * b[i] for i in range(n)) for b in _basis(n))


# ---------------------------------------------------------------------------
# 5. 其他
# ---------------------------------------------------------------------------
def bell_violations(seq) -> list:
    out = []
    for t in range(len(seq) - 2):
        for k in range(len(seq[0])):
            if seq[t][k] == seq[t + 1][k] == seq[t + 2][k]:
                out.append((t, seq[t][k]))
    return out


def particle_orders(xs, vs) -> list:
    """粒子 i（值 i+1）在 x_i + v_i t（t ≥ 0）；依時間列出由左到右的順序（只在有人超車時改變）。"""
    n = len(xs)
    times = sorted({(xs[j] - xs[i]) / (vs[i] - vs[j]) for i, j in combinations(range(n), 2)
                    if vs[i] != vs[j] and (xs[j] - xs[i]) / (vs[i] - vs[j]) > 0})
    probes = [0.0] + [(a + b) / 2 for a, b in zip(times, times[1:])] + ([times[-1] + 1.0] if times else [])
    out = []
    for t in probes:
        order = tuple(i + 1 for i in sorted(range(n), key=lambda i: xs[i] + vs[i] * t))
        if not out or out[-1] != order:
            out.append(order)
    return out


def max_particle_orders(n: int) -> int:
    return comb(n, 2) + 1


def heap(n: int) -> list:
    a = list(range(1, n + 1))
    out = [tuple(a)]
    c = [0] * n
    i = 1
    while i < n:
        if c[i] < i:
            k = 0 if i % 2 == 0 else c[i]
            a[k], a[i] = a[i], a[k]
            out.append(tuple(a))
            c[i] += 1
            i = 1
        else:
            c[i] = 0
            i += 1
    return out


# ---------------------------------------------------------------------------
# 自我測試
# ---------------------------------------------------------------------------
PARTICLE_X, PARTICLE_V = (0, 1, 2, 3), (2.3, 1.6, 0.75, 0.0)   # 超車時間都不同
WIKI_N3 = [(1, 2, 3), (1, 3, 2), (3, 1, 2), (3, 2, 1), (2, 3, 1), (2, 1, 3)]
WIKI_EVEN = [((1, 2, 3), (0, -1, -1)), ((1, 3, 2), (0, -1, -1)), ((3, 1, 2), (0, 0, -1)),
             ((3, 2, 1), (1, 0, 0)), ((2, 3, 1), (0, 1, 0)), ((2, 1, 3), (0, 0, 0))]


def check():
    assert sjt(2) == [(1, 2), (2, 1)] and sjt(3) == WIKI_N3
    assert even_states(3) == WIKI_EVEN
    for n in range(1, 8):
        s = sjt(n)
        assert s == sjt_greedy(n) == sjt_johnson(n) == sjt_even(n), n
        assert len(s) == factorial(n) == len(set(s))
        if n >= 2:
            assert is_hamiltonian_cycle(s)
            assert s[-1] == (2, 1) + tuple(range(3, n + 1))
            assert all(parity(p) == t % 2 for t, p in enumerate(s))
            mv = moves_by_value(n)
            assert mv == {m: (m - 1) * factorial(m - 1) for m in range(2, n + 1)}
            assert sum(mv.values()) == factorial(n) - 1
            assert all(rank(p) == t and unrank(n, t) == p for t, p in enumerate(s))
            cs = [inversion_vector(p) for p in s]
            assert cs == reflected_gray(n)
            assert len({factorial_number(c) for c in cs}) == factorial(n)
            assert all(sum(abs(a - b) for a, b in zip(c1, c2)) == 1 for c1, c2 in zip(cs, cs[1:]))
            assert all(abs(inversions(p) - inversions(q)) == 1 for p, q in zip(s, s[1:]))
            ev = same_parity_list(n, 0)
            assert ev == s[::2] and len(ev) == factorial(n) // 2
            assert all(inverse(inverse(p)) == p for p in s)
            if n <= 5:
                edges = {frozenset(e) for e in permutohedron_edges(n)}
                assert len(edges) == factorial(n) * (n - 1) // 2
                assert all(frozenset((inverse(p), inverse(q))) in edges for p, q in zip(s, s[1:] + s[:1]))
    # 維基的例子
    assert inversion_vector((3, 1, 4, 5, 2)) == (0, 0, 2, 1, 1) and factorial_number((0, 0, 2, 1, 1)) == 34
    assert sjt(4)[:6] == [(1, 2, 3, 4), (1, 2, 4, 3), (1, 4, 2, 3), (4, 1, 2, 3), (4, 1, 3, 2), (1, 4, 3, 2)]
    # 投影：n = 3 是正六邊形（邊長 √2），n = 4 是截角八面體（24 頂點、36 邊）
    for a, b in permutohedron_edges(3):
        pa, pb = project(a), project(b)
        assert abs(sum((x - y) ** 2 for x, y in zip(pa, pb)) - 2) < 1e-9
    assert len(permutohedron_edges(4)) == 36 and len(project((1, 2, 3, 4))) == 3
    # 敲鐘：plain changes 違反「連續三行不在同一位置」
    assert bell_violations(sjt(4))[0] == (0, 1)
    # Steinhaus 的粒子：每一對最多超車一次，所以最多 C(n,2)+1 種順序 < n!（n ≥ 3）
    orders = particle_orders(PARTICLE_X, PARTICLE_V)
    assert len(orders) == max_particle_orders(4) == 7 < factorial(4) and orders[-1] == (4, 3, 2, 1)
    assert all(swap_index(p, q) is not None for p, q in zip(orders, orders[1:]))
    # Heap：全部排列，但交換不一定相鄰
    h = heap(3)
    assert sorted(h) == sorted(WIKI_N3) and h == [(1, 2, 3), (2, 1, 3), (3, 1, 2), (1, 3, 2), (2, 3, 1), (3, 2, 1)]
    assert any(swap_index(p, q) is None for p, q in zip(h, h[1:]))
    # Even 版：平均代價有界
    assert even_scan_cost(3) == (1 * 4 + 2 * 1, 5, 6 / 5)
    assert all(even_scan_cost(n)[2] < 1.5 for n in range(3, 9))
    return True


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("sjt：遞迴＝貪心＝Johnson＝Even、Hamilton 圈、編號、逆序向量＝反射 Gray 碼、排列多面體、敲鐘、粒子、Heap 全部驗證通過")
