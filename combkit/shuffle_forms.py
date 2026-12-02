"""
shuffle_forms.py —— 洗牌的偏差（shuffleart）用的機率表與排列（numpy；不 import manim）。

「位置表」P[a][b] = 原本在位置 a 的牌，洗完落在位置 b 的機率（位置 0 起算，0 是最上面）。
一張牌的位置是馬可夫鏈：每一步的轉移矩陣只看這一步怎麼動，所以 n = 52 也能精確算（不必列舉 n! 或 n^n）。
每個函數都接受 num = float（numpy 陣列）或 num = Fraction（物件陣列，精確，給小 n 的核對用）。

一、天真洗牌（i = 0..n−1，j 在 [0, n) 均勻，交換 a[i]、a[j]）與 Fisher–Yates
    naive_matrix(n, num)       位置表：第 i 步，在 i 的牌跑到均勻的 j；其他牌以 1/n 跑到 i
    fy_matrix(n, num)          Fisher–Yates（Durstenfeld）的位置表：全部 1/n
    naive_counts(n)            n^n 種骰子結果落在 n! 個排列的次數（字典序；用 fy_shuffle.shuffle_dist 列舉）
二、取模的偏差
    mod_rows(S, ms)            0..S−1 取 mod m：每列 (m, q = S // m, 多一次的餘數個數 S mod m)
三、用硬幣當比較函數的排序（比較的結果與牌無關，各 1/2）
    bubble_matrix、insertion_matrix、merge_matrix、quick_matrix(n, num)
    coin_sort(kind, a, coin)   把排序真的跑一次（coin() 回傳 True／False）；coin_sort_enum(kind, n) 走遍所有硬幣序列（第二法）
四、riffle 洗牌（Gilbert–Shannon–Reeds：切牌 ~ Binomial(n, 1/2)，兩疊均勻交錯）
    riffle_matrix(n, num)、riffle_enum(n)（走遍 2^n 個上疊位置集合，第二法）
    eulerian(n)                A(n, r)：r 個上升序列（rising sequences）的排列個數，r = 1..n
    rising_dist(n, k)          洗 k 次後上升序列個數的分布：A(n, r)·C(2^k + n − r, n) / 2^{kn}（Bayer–Diaconis）
    riffle_tv(n, k)            洗 k 次後和均勻分布的全變差距離（Fraction）；tv_map(ns, ks) 浮點表
    rising(p)、riffle_perm_dist(n, k)   上升序列個數；小 n 的 k 次 riffle 分布（排列卷積，第二法）
五、overhand 洗牌（n − 1 個縫各以 p 切開，各疊順序倒過來、疊內順序不變）
    overhand_matrix(n, p, num)、overhand_enum(n, p)（走遍 2^{n−1} 種切法，第二法）
六、完美洗牌（Faro）與 Sattolo
    faro_out(n)、faro_in(n)    牌在位置 i 洗一次後的位置（out：上下兩張不動；in：最上面一張換到第二）
    cycles(p)、order(p)、weave(p, K)   循環分解、階、K 次後每張牌的位置（列 = 牌，欄 = 次數）
    sattolo_cycles(n)          Sattolo 洗牌的 (n − 1)! 個結果（都是 n 循環），依「畫在圓上的交叉數」排序
    crossings(path)            圓上的點依 path 連成閉折線時，弦的交叉數
numbers()、check()（讀 data/shuffle_forms_sage.json：SageMath 對照）

SageMath 對照：manim\\projects\\art\\shuffleart\\codes\\sage_check\\shuffle_forms_sage.py → data/shuffle_forms_sage.json。
"""
import json
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from math import comb, factorial
from pathlib import Path

import numpy as np

from combkit import fy_shuffle as FY

SAGE_JSON = Path(__file__).resolve().parent / "data" / "shuffle_forms_sage.json"
DECK = 52
SORT_N = 52                      # 05：硬幣排序的牌數（2 的冪時合併排序的位置表剛好均勻，所以用 52）
RIFFLE_K = (1, 2, 3, 4, 5, 6)    # 07
RIDGE_K = tuple(range(1, 13))    # 08
TV_NS = tuple(range(2, 53))      # 09
TV_KS = tuple(range(1, 17))
OVER_K = (1, 10, 100, 300)       # 10
MOD_S = 256                      # 04


# ---------------------------------------------------------------------------
def _zeros(n, num, m=None):
    m = n if m is None else m
    if num is float:
        return np.zeros((n, m))
    Z = np.empty((n, m), dtype=object)
    Z[:] = Fraction(0)
    return Z


def _one(num):
    return 1.0 if num is float else Fraction(1)


def _eye(n, num):
    Z = _zeros(n, num)
    for i in range(n):
        Z[i, i] = _one(num)
    return Z


def _mul(A, B):
    return A @ B if A.dtype != object else np.dot(A, B)


def mpow(M, k):
    R = _eye(M.shape[0], float if M.dtype != object else Fraction)
    B = M
    while k:
        if k & 1:
            R = _mul(R, B)
        B = _mul(B, B)
        k >>= 1
    return R


# ---------------------------------------------------------------- 一、天真洗牌
def naive_step(n, i, num=float):
    T = _zeros(n, num)
    u = _one(num) / n
    for p in range(n):
        if p == i:
            T[p, :] = u
        else:
            T[p, p] = _one(num) - u
            T[p, i] = u
    return T


def naive_matrix(n, num=float):
    M = _eye(n, num)
    for i in range(n):
        M = _mul(M, naive_step(n, i, num))
    return M


def fy_matrix(n, num=float):
    Z = _zeros(n, num)
    Z[:] = _one(num) / n
    return Z


def naive_counts(n):
    """字典序的 n! 個排列（值 1..n 的序列），各自出現的次數。"""
    d = FY.shuffle_dist(n, "naive")
    return [d.get(p, 0) for p in permutations(range(1, n + 1))]


# ---------------------------------------------------------------- 二、取模
def mod_rows(S=MOD_S, ms=None):
    ms = range(1, S + 1) if ms is None else ms
    return [(m, S // m, S % m) for m in ms]


# ---------------------------------------------------------------- 三、硬幣排序
def _binom_row(m, num):
    h = _one(num) / 2
    return [comb(m, x) * h ** m for x in range(m + 1)]


def bubble_matrix(n, num=float):
    M = _eye(n, num)
    h = _one(num) / 2
    for p in range(n - 1):
        for k in range(n - 1 - p):
            T = _eye(n, num)
            T[k, k] = T[k + 1, k + 1] = h
            T[k, k + 1] = T[k + 1, k] = h
            M = _mul(M, T)
    return M


def insertion_matrix(n, num=float):
    M = _eye(n, num)
    h = _one(num) / 2
    for i in range(1, n):
        # 被插入的牌往前走 t 格：P(t) = 2^{−(t+1)}（t < i），P(t = i) = 2^{−i}
        pt = [h ** (t + 1) for t in range(i)] + [h ** i]
        T = _zeros(n, num)
        for p in range(n):
            if p == i:
                for t in range(i + 1):
                    T[p, i - t] += pt[t]
            elif p < i:
                go = sum(pt[i - p:], _zeros(1, num)[0, 0])        # t ≥ i − p：往後推一格
                T[p, p + 1] += go
                T[p, p] += _one(num) - go
            else:
                T[p, p] = _one(num)
        M = _mul(M, T)
    return M


def _merge_out(p, q, num):
    """兩疊（大小 p、q）用硬幣合併：左疊第 u 張落在位置 b 的機率 GL[u][b]；右疊 GR[v][b]。"""
    h = _one(num) / 2
    W = _zeros(p + 1, num, q + 1)
    W[0, 0] = _one(num)
    GL, GR = _zeros(p, num, p + q), _zeros(q, num, p + q)
    for s in range(p + q):
        for i in range(max(0, s - q), min(p, s) + 1):
            j = s - i
            w = W[i, j]
            if w == 0:
                continue
            if i < p and j < q:
                GL[i, s] += w * h
                GR[j, s] += w * h
                W[i + 1, j] += w * h
                W[i, j + 1] += w * h
            elif i < p:
                GL[i, s] += w
                W[i + 1, j] += w
            elif j < q:
                GR[j, s] += w
                W[i, j + 1] += w
    return GL, GR


def merge_matrix(n, num=float):
    if n <= 1:
        return _eye(n, num)
    p = n // 2
    q = n - p
    A, B = merge_matrix(p, num), merge_matrix(q, num)
    GL, GR = _merge_out(p, q, num)
    M = _zeros(n, num)
    M[:p] = _mul(A, GL)
    M[p:] = _mul(B, GR)
    return M


def quick_matrix(n, num=float):
    """第一張當基準點；其餘每張以 1/2 進左疊（保持原順序），左右兩疊遞迴。"""
    memo = {}

    def Q(m):
        if m in memo:
            return memo[m]
        M = _zeros(m, num)
        if m == 1:
            M[0, 0] = _one(num)
        elif m > 1:
            h = _one(num) / 2
            Bn = _binom_row(m - 1, num)
            for L in range(m):
                M[0, L] = Bn[L]
            for a in range(1, m):
                bef, aft = a - 1, m - 1 - a
                Bb, Ba = _binom_row(bef, num), _binom_row(aft, num)
                for X in range(bef + 1):
                    for Y in range(aft + 1):
                        w = Bb[X] * Ba[Y] * h
                        L = X + 1 + Y                      # 這張進左疊
                        M[a, :L] += w * Q(L)[X]
                        L2 = X + Y                         # 這張進右疊
                        R = m - 1 - L2
                        M[a, L2 + 1:] += w * Q(R)[bef - X]
        memo[m] = M
        return M
    return Q(n)


def coin_sort(kind, a, coin):
    a = list(a)
    n = len(a)
    if kind == "bubble":
        for p in range(n - 1):
            for k in range(n - 1 - p):
                if coin():
                    a[k], a[k + 1] = a[k + 1], a[k]
        return a
    if kind == "insertion":
        for i in range(1, n):
            key, j = a[i], i - 1
            while j >= 0 and coin():
                a[j + 1] = a[j]
                j -= 1
            a[j + 1] = key
        return a
    if kind == "merge":
        if n <= 1:
            return a
        L, R = coin_sort("merge", a[:n // 2], coin), coin_sort("merge", a[n // 2:], coin)
        out = []
        while L and R:
            out.append(L.pop(0) if coin() else R.pop(0))
        return out + L + R
    if kind == "quick":
        if n <= 1:
            return a
        piv, L, R = a[0], [], []
        for x in a[1:]:
            (L if coin() else R).append(x)
        return coin_sort("quick", L, coin) + [piv] + coin_sort("quick", R, coin)
    raise ValueError(kind)


class _More(Exception):
    pass


def coin_sort_enum(kind, n):
    """走遍所有硬幣序列（深度優先、重播前綴），精確的位置表（Fraction）與排列分布。"""
    M = _zeros(n, Fraction)
    dist = {}
    stack = [()]
    while stack:
        pre = stack.pop()
        pos = [0]

        def coin():
            if pos[0] < len(pre):
                pos[0] += 1
                return pre[pos[0] - 1]
            raise _More
        try:
            out = coin_sort(kind, range(n), coin)
        except _More:
            stack.append(pre + (False,))
            stack.append(pre + (True,))
            continue
        w = Fraction(1, 2 ** len(pre))
        for b, v in enumerate(out):
            M[v, b] += w
        dist[tuple(out)] = dist.get(tuple(out), 0) + w
    return M, dist


# ---------------------------------------------------------------- 四、riffle
def riffle_matrix(n, num=float):
    """GSR：切在 c 的機率 C(n, c)/2^n；上疊第 a 張落在 b 的機率 C(b, a)·C(n−1−b, c−1−a)/C(n, c)。"""
    M = _zeros(n, num)
    tot = _one(num) / 2 ** n
    for c in range(n + 1):
        for a in range(n):
            if a < c:
                u, s, t = a, c, n - c                       # 上疊（大小 c）的第 u 張
            else:
                u, s, t = a - c, n - c, c
            for b in range(u, n - (s - 1 - u)):
                M[a, b] += tot * comb(b, u) * comb(n - 1 - b, s - 1 - u)
    return M


def riffle_enum(n):
    """走遍 2^n 個「上疊佔的位置」集合 S（每個機率 1/2^n）：精確的位置表與一次 riffle 的排列分布。"""
    M = _zeros(n, Fraction)
    dist = {}
    w = Fraction(1, 2 ** n)
    for bits in product((0, 1), repeat=n):
        S = [b for b in range(n) if bits[b]]
        Tc = [b for b in range(n) if not bits[b]]
        c = len(S)
        out = [None] * n
        for a in range(n):
            out[S[a] if a < c else Tc[a - c]] = a
        for b, v in enumerate(out):
            M[v, b] += w
        dist[tuple(out)] = dist.get(tuple(out), 0) + w
    return M, dist


@lru_cache(maxsize=None)
def eulerian(n):
    """A(n, r)，r = 1..n（r 個上升序列 = 逆排列有 r − 1 個下降）。"""
    row = [1]
    for m in range(2, n + 1):
        new = [0] * m
        for r in range(1, m + 1):
            a = row[r - 1] if r - 1 < len(row) else 0
            b = row[r - 2] if 1 <= r - 1 <= len(row) else 0
            new[r - 1] = r * a + (m - r + 1) * b
        row = new
    return tuple(row)


def rising(p):
    """上升序列個數：值 v + 1 出現在 v 的左邊就要多開一條（p 是 0..n−1 的排列，p[位置] = 牌）。"""
    where = {v: i for i, v in enumerate(p)}
    return 1 + sum(1 for v in range(len(p) - 1) if where[v + 1] < where[v])


@lru_cache(maxsize=None)
def rising_exact(n, k):
    A = eulerian(n)
    den = 2 ** (k * n)
    return tuple(Fraction(A[r - 1] * comb(2 ** k + n - r, n), den) for r in range(1, n + 1))


def rising_dist(n, k):
    return np.array([float(x) for x in rising_exact(n, k)])


@lru_cache(maxsize=None)
def riffle_tv(n, k):
    A = eulerian(n)
    den, f = 2 ** (k * n), factorial(n)
    s = sum(A[r - 1] * abs(Fraction(comb(2 ** k + n - r, n), den) - Fraction(1, f)) for r in range(1, n + 1))
    return s / 2


def tv_map(ns=TV_NS, ks=TV_KS):
    return np.array([[float(riffle_tv(n, k)) for n in ns] for k in ks])


def riffle_perm_dist(n, k):
    """k 次 riffle 的排列分布（一次的分布自己卷積 k 次；p[位置] = 牌）。"""
    _, one = riffle_enum(n)
    d = {tuple(range(n)): Fraction(1)}
    for _ in range(k):
        nd = {}
        for p, w in d.items():
            for q, v in one.items():
                r = tuple(p[q[b]] for b in range(n))         # 先 p 再洗一次 q
                nd[r] = nd.get(r, 0) + w * v
        d = nd
    return d


# ---------------------------------------------------------------- 五、overhand
def overhand_matrix(n, p=0.5, num=float):
    """位置 a 的牌所在的那一疊是 [s, e]：洗完位置 = (n − 1 − e) + (a − s)。"""
    p = Fraction(p) if num is Fraction else float(p)
    q = 1 - p
    M = _zeros(n, num)
    for a in range(n):
        for s in range(a + 1):
            ws = (p if s > 0 else 1) * q ** (a - s)
            for e in range(a, n):
                we = (p if e < n - 1 else 1) * q ** (e - a)
                M[a, (n - 1 - e) + (a - s)] += ws * we
    return M


def overhand_enum(n, p=Fraction(1, 2)):
    M = _zeros(n, Fraction)
    for cuts in product((0, 1), repeat=n - 1):
        w = Fraction(1)
        for c in cuts:
            w *= p if c else 1 - p
        packs, cur = [], [0]
        for i in range(1, n):
            if cuts[i - 1]:
                packs.append(cur)
                cur = []
            cur.append(i)
        packs.append(cur)
        out = [x for pk in reversed(packs) for x in pk]
        for b, v in enumerate(out):
            M[v, b] += w
    return M


# ---------------------------------------------------------------- 六、完美洗牌與 Sattolo
def faro_out(n=DECK):
    """out-shuffle：上半 0..n/2−1 到偶數位、下半到奇數位；位置 i → 2i mod (n − 1)，最後一張不動。"""
    return tuple((2 * i) % (n - 1) if i < n - 1 else n - 1 for i in range(n))


def faro_in(n=DECK):
    """in-shuffle：下半的第一張變成最上面；位置 i → 2(i + 1) mod (n + 1) − 1。"""
    return tuple((2 * (i + 1)) % (n + 1) - 1 for i in range(n))


def cycles(p):
    seen, out = set(), []
    for s in range(len(p)):
        if s in seen:
            continue
        c, x = [], s
        while x not in seen:
            seen.add(x)
            c.append(x)
            x = p[x]
        out.append(tuple(c))
    return out


def order(p):
    from math import lcm
    r = 1
    for c in cycles(p):
        r = lcm(r, len(c))
    return r


def weave(p, K):
    """W[c, k] = 牌 c（原位置 c）洗 k 次後的位置，k = 0..K。"""
    n = len(p)
    W = np.zeros((n, K + 1), int)
    W[:, 0] = np.arange(n)
    for k in range(K):
        W[:, k + 1] = [p[x] for x in W[:, k]]
    return W


def crossings(path):
    """path 是圓上點的閉合走法（點編號 = 圓上的順序）；兩條弦（沒有共同端點）交叉 ⇔ 端點交錯。"""
    m = len(path)
    E = [(path[i], path[(i + 1) % m]) for i in range(m)]
    c = 0
    for i in range(m):
        for j in range(i + 1, m):
            a, b = sorted(E[i])
            x, y = sorted(E[j])
            if len({a, b, x, y}) < 4:
                continue
            if (a < x < b) != (a < y < b):
                c += 1
    return c


def sattolo_cycles(n=6):
    """回傳 [(排列, 走法, 交叉數)]；排列 p[位置] = 牌（0 起算），走法從 0 出發沿 i → p[i]。"""
    out = []
    for v in FY.shuffle_dist(n, "sattolo"):
        p = tuple(x - 1 for x in v)
        path, x = [0], p[0]
        while x != 0:
            path.append(x)
            x = p[x]
        out.append((p, tuple(path), crossings(path)))
    out.sort(key=lambda t: (t[2], t[1]))
    return out


# ---------------------------------------------------------------------------
@lru_cache(maxsize=None)
def numbers():
    N = {}
    M = naive_matrix(DECK)
    R = M * DECK
    N["naive_max"] = float(R.max())
    N["naive_min"] = float(R.min())
    N["naive_argmax"] = tuple(int(x) for x in np.unravel_index(R.argmax(), R.shape))
    N["naive_argmin"] = tuple(int(x) for x in np.unravel_index(R.argmin(), R.shape))
    M7 = naive_matrix(7, Fraction)
    N["naive7"] = [[str(x) for x in r] for r in M7]
    N["naive7_max"] = max(max(r) for r in M7)
    N["naive7_min"] = min(min(r) for r in M7)
    c6 = naive_counts(6)
    N["naive6_minmax"] = (min(c6), max(c6))
    N["naive6_id"] = c6[0]
    N["mod256_100"] = (MOD_S // 100, MOD_S % 100)
    for k in ("bubble", "insertion", "merge", "quick"):
        S = {"bubble": bubble_matrix, "insertion": insertion_matrix, "merge": merge_matrix, "quick": quick_matrix}[k](SORT_N)
        N[f"{k}_max"] = float((S * SORT_N).max())
    N["tv52"] = [float(riffle_tv(DECK, k)) for k in range(1, 13)]
    N["tv52_7"] = N["tv52"][6]
    N["sattolo6"] = len(sattolo_cycles(6))
    N["out_order"] = order(faro_out())
    N["in_order"] = order(faro_in())
    N["out_cycles"] = sorted(len(c) for c in cycles(faro_out()))
    O = overhand_matrix(DECK)
    N["over_dev"] = [float(np.abs(mpow(O, k) * DECK - 1).max()) for k in OVER_K + (1000,)]
    return N


def check():
    N = numbers()
    ok = []

    def ck(name, cond):
        assert cond, name
        ok.append(name)
    F = Fraction
    # 01、02：天真洗牌的馬可夫積 = 逐一列舉 n^n（第二法：fy_shuffle.position_matrix）
    for n in range(2, 7):
        A = naive_matrix(n, F)
        B = FY.position_matrix(n, "naive")
        ck(f"naive_enum_{n}", all(A[a, b] == B[a][b] for a in range(n) for b in range(n)))
        D = FY.position_matrix(n, "down")
        ck(f"fy_uniform_{n}", all(D[a][b] == F(1, n) for a in range(n) for b in range(n)))
    M52 = naive_matrix(DECK)
    ck("naive_stochastic", np.allclose(M52.sum(1), 1) and np.allclose(M52.sum(0), 1))
    ck("naive_first_row", np.allclose(M52[0], 1 / DECK))          # 第一張完全均勻（維基）
    ck("naive_float_exact", np.allclose(naive_matrix(12), naive_matrix(12, F).astype(float), atol=1e-15))
    ck("naive_counts_6", sum(naive_counts(6)) == 6 ** 6 and len(naive_counts(6)) == 720)
    # 04：取模
    rows = mod_rows()
    ck("mod_rows", all(q * m + r == MOD_S and FY.modulo_counts(MOD_S, m) == [q + 1] * r + [q] * (m - r)
                       for m, q, r in rows[:60]))
    # 05：四種硬幣排序（第二法：走遍所有硬幣序列，n = 2..6）
    fn = {"bubble": bubble_matrix, "insertion": insertion_matrix, "merge": merge_matrix, "quick": quick_matrix}
    for k, f in fn.items():
        for n in range(2, 7 if k != "bubble" else 6):
            A, _ = coin_sort_enum(k, n)
            ck(f"{k}_enum_{n}", all(f(n, F)[a, b] == A[a, b] for a in range(n) for b in range(n)))
        S = f(SORT_N)
        ck(f"{k}_stochastic", np.allclose(S.sum(1), 1) and np.allclose(S.sum(0), 1))
    ck("quick_pivot", all(quick_matrix(7, F)[0, b] == FY.pivot_position_dist(7)[b] for b in range(7)))
    # 06：Sattolo
    sc = sattolo_cycles(6)
    ck("sattolo6", len(sc) == 120 and all(len(path) == 6 for _, path, _ in sc) and len({p for p, _, _ in sc}) == 120)
    ck("crossing_pentagram", crossings((0, 2, 4, 1, 3)) == 5 and crossings((0, 1, 2, 3, 4)) == 0)
    # 07：riffle 的位置表（第二法：走遍 2^n 個集合）
    for n in range(2, 8):
        A, _ = riffle_enum(n)
        ck(f"riffle_enum_{n}", all(riffle_matrix(n, F)[a, b] == A[a, b] for a in range(n) for b in range(n)))
    ck("riffle_stochastic", np.allclose(riffle_matrix(DECK).sum(1), 1) and np.allclose(riffle_matrix(DECK).sum(0), 1))
    # 08、09：Bayer–Diaconis 公式（第二法：小 n 的排列卷積）
    ck("eulerian", eulerian(4) == (1, 11, 11, 1) and sum(eulerian(10)) == factorial(10))
    for n in (3, 4, 5):
        for k in (1, 2, 3):
            d = riffle_perm_dist(n, k)
            form = rising_exact(n, k)
            ck(f"bd_{n}_{k}", all(w == form[rising(p) - 1] / eulerian(n)[rising(p) - 1] for p, w in d.items())
               and sum(d.values()) == 1)
            tv = sum(abs(d.get(p, 0) - F(1, factorial(n))) for p in permutations(range(n))) / 2
            ck(f"tv_{n}_{k}", tv == riffle_tv(n, k))
    ck("rising_sum", all(sum(rising_exact(DECK, k)) == 1 for k in RIDGE_K))
    ck("tv52_known", [round(x, 3) for x in N["tv52"][3:10]] == [1.0, 0.924, 0.614, 0.334, 0.167, 0.085, 0.043])
    # 10：overhand（第二法：走遍 2^{n−1} 種切法）
    for n in range(2, 9):
        ck(f"overhand_enum_{n}", all(overhand_matrix(n, F(1, 2), F)[a, b] == overhand_enum(n)[a, b]
                                     for a in range(n) for b in range(n)))
    dv = N["over_dev"]
    ck("overhand_slow", all(dv[i] > dv[i + 1] for i in range(len(dv) - 1)) and dv[2] > 0.5 and dv[-1] < 0.01)
    ck("merge_pow2", np.allclose(merge_matrix(16) * 16, 1) and not np.allclose(merge_matrix(24) * 24, 1))
    # 11、12：完美洗牌
    ck("faro_out", N["out_order"] == 8 and N["out_cycles"] == [1, 1, 2] + [8] * 6)
    ck("faro_in", N["in_order"] == 52 and len(cycles(faro_in())) == 1)
    W = weave(faro_out(), 8)
    ck("weave_back", np.all(W[:, 8] == np.arange(DECK)) and not np.any(np.all(W[:, 1:8] == np.arange(DECK)[:, None], 0)))
    ck("faro_halves", faro_out()[:26] == tuple(range(0, 52, 2)) and faro_in()[26:] == tuple(range(0, 52, 2)))
    sage = "Sage 未對照"
    if SAGE_JSON.exists():
        S = json.loads(SAGE_JSON.read_text("utf-8"))
        ck("sage_naive7", S["naive7"] == N["naive7"])
        ck("sage_naive52", np.allclose(np.array(S["naive52_rows"], float), M52[[0, 1, 25, 50, 51]], atol=1e-15))
        ck("sage_naive6", S["naive6_counts"] == naive_counts(6))
        ck("sage_bubble5", S["bubble5_counts"] == {"".join(map(str, p)): str(w) for p, w in
                                                  sorted(coin_sort_enum("bubble", 5)[1].items())})
        ck("sage_mod", S["mod_rows"] == [list(r) for r in mod_rows()])
        ck("sage_sattolo6", S["sattolo6"] == sorted("".join(str(x + 1) for x in p) for p, _, _ in sattolo_cycles(6)))
        ck("sage_eulerian", S["eulerian52"] == [str(a) for a in eulerian(DECK)])
        ck("sage_tv52", S["tv52"] == [str(riffle_tv(DECK, k)) for k in range(1, 13)])
        ck("sage_rising52", all(S["rising52"][str(k)] == [str(x) for x in rising_exact(DECK, k)] for k in RIDGE_K))
        ck("sage_faro", S["out_order"] == 8 and S["in_order"] == 52 and S["ord2_51"] == 8 and S["ord2_53"] == 52
           and S["out_cycle_type"] == sorted(N["out_cycles"], reverse=True))
        sage = "已和 Sage 對照"
    print(f"shuffle_forms：{len(ok)} 項 OK（{sage}）")
    return ok


if __name__ == "__main__":
    check()
