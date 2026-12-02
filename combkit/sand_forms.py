"""
sand_forms.py —— 沙堆的恆等元（sandart）用的 Abelian sandpile 計算（numpy；不 import manim）。

慣例（和 SageMath 的 sandpiles.Grid(m, n) 相同）：
    m × n 方格，每格 4 個鄰居；格子外面是「匯」（sink）：邊上的格子倒出去的沙就消失（角落兩粒）。
    高度 ≥ 4 的格子「倒塌」：自己 −4，四個鄰居各 +1。倒到沒有格子 ≥ 4 為止，叫穩定化 z°。
    Abelian：倒塌的順序不影響結果，也不影響每格倒了幾次（odometer）。所以可以每一輪讓所有格子一次倒 ⌊z/4⌋ 次。
    陣列 z[i, j]：第 i 列（由上往下）第 j 欄；Sage 的頂點是 (i + 1, j + 1)，匯是 (0, 0)。

一、方格
    stabilize(z, odo)            穩定化（每一輪全部一起倒，只在有在倒的範圍附近算）；odo=True 一併回傳每格倒的次數
    add(a, b)                    沙堆群的加法 (a + b)°
    c_max(m, n)                  全部是 3（最大的穩定組態）
    identity(m, n, k=6)          沙堆群的恆等元 (k − (k)°)°（k ≥ 6 都對；check 用 k = 6、8 兩種核對）
    burning(m, n)                燃燒組態 β：每格到匯的邊數
    burn(c)                      燃燒演算法：c + β 一輪一輪地倒；回傳 (是否遞迴, 每格在第幾輪倒)；遞迴 ⇔ 每格剛好倒一次且回到 c
    inverse(c)                   群裡的反元素：((6 − (6)°) − c + e)°
    center_pile(N, lattice)      無限格子上中心放 N 粒的穩定結果（陣列夠大，沙碰不到邊；check 驗證）與 odometer
二、三角格（6 個鄰居，門檻 6）與蜂巢格（3 個鄰居，門檻 3）
    tri_stabilize(z)、hex_stabilize(A, B)     A、B 是蜂巢格的兩個子格
    lattice_xy(kind, shape)                    格點在平面上的位置（給畫圖用）
三、崩塌（一次加一粒，倒完再加下一粒）
    lcg_sites(V, count, seed)    線性同餘亂數 x ← (1103515245 x + 12345) mod 2³¹ 的 x mod V（Sage 腳本用同一個）
    avalanches(m, n, count, warm, seed, keep)  從 c_max 開始；回傳每次崩塌的 (倒塌次數, 面積) 與倒塌次數最大的 keep 次的足跡
四、群的結構
    laplacian(m, n)              約化的 Laplacian（m n × m n，對角 4）
    det_exact(M)                 整數行列式（Bareiss，Python 整數，精確）
    order_formula(m, n)          ∏(4 − 2cos(jπ/(m+1)) − 2cos(kπ/(n+1)))（浮點；群的階 = 生成樹個數）
numbers()、check()（讀 data/sand_forms_sage.json：SageMath 對照）

SageMath 對照：manim\\projects\\art\\sandart\\codes\\sage_check\\sand_forms_sage.py → data/sand_forms_sage.json。
"""
import heapq
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

SAGE_JSON = Path(__file__).resolve().parent / "data" / "sand_forms_sage.json"

HERO_N = 300                              # 01
FAMILY_N = (8, 16, 32, 64, 128, 256)      # 02
RECT = ((180, 60), (180, 120), (180, 180))  # 03：(列, 欄)
INV_N = 120                               # 04
BURN_N = 160                              # 05
PILE_K = 17                               # 06、08：2^17 粒
DOUBLING_K = (9, 10, 11, 12, 13, 14)      # 07
AV_N, AV_COUNT, AV_WARM, AV_SEED, AV_KEEP = 64, 40000, 8000, 2026, 8   # 09、10
LAT_N = 2 ** 13                           # 11
GROUP_N = tuple(range(1, 17))             # 12

SQ = ((1, 0), (-1, 0), (0, 1), (0, -1))
TRI = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1))


# ---------------------------------------------------------------- 一、方格
def _shift_add(w, q, shifts):
    """w[i + di, j + dj] += q[i, j]（超出 w 的就丟掉）。"""
    for di, dj in shifts:
        si = slice(max(di, 0), w.shape[0] + min(di, 0))
        ti = slice(max(-di, 0), w.shape[0] + min(-di, 0))
        sj = slice(max(dj, 0), w.shape[1] + min(dj, 0))
        tj = slice(max(-dj, 0), w.shape[1] + min(-dj, 0))
        w[si, sj] += q[ti, tj]


def _stab(z, shifts, deg, odo, batch=24):
    """每一輪所有 ≥ deg 的格子一起倒 ⌊z/deg⌋ 次。只在「在倒的格子」外加 batch + 1 格的窗裡算：
    一輪最多往外擴一格，所以 batch 輪之內窗外不會有東西倒，窗的邊也不會倒（不會漏沙）。"""
    z = np.array(z, np.int64)
    u = np.zeros_like(z) if odo else None
    m, n = z.shape
    g = batch + 1
    while True:
        I, J = np.nonzero(z >= deg)
        if len(I) == 0:
            break
        i0, i1 = max(I.min() - g, 0), min(I.max() + g + 1, m)
        j0, j1 = max(J.min() - g, 0), min(J.max() + g + 1, n)
        w = z[i0:i1, j0:j1]
        uw = u[i0:i1, j0:j1] if odo else None
        for _ in range(batch):
            q = w // deg
            if not q.any():
                break
            w -= deg * q
            _shift_add(w, q, shifts)
            if odo:
                uw += q
    return (z, u) if odo else z


def stabilize(z, odo=False):
    return _stab(z, SQ, 4, odo)


def add(a, b):
    return stabilize(np.asarray(a) + np.asarray(b))


def c_max(m, n=None):
    return np.full((m, m if n is None else n), 3, np.int64)


@lru_cache(maxsize=None)
def _identity(m, n, k):
    K = np.full((m, n), k, np.int64)
    e = stabilize(K - stabilize(K))
    e.setflags(write=False)
    return e


def identity(m, n=None, k=6):
    return _identity(m, m if n is None else n, k).copy()


def burning(m, n=None):
    n = m if n is None else n
    b = np.zeros((m, n), np.int64)
    b[0] += 1
    b[-1] += 1
    b[:, 0] += 1
    b[:, -1] += 1
    return b


def burn(c):
    """燃燒演算法：c + β，一輪一輪地倒（每格 ≥ 4 就倒一次）。回傳 (遞迴?, 每格在第幾輪倒（1 起算；沒倒是 0）)。"""
    c = np.asarray(c, np.int64)
    z = c + burning(*c.shape)
    t = np.zeros_like(z)
    cnt = np.zeros_like(z)
    r = 0
    while True:
        q = (z >= 4).astype(np.int64)
        if not q.any():
            break
        r += 1
        z -= 4 * q
        _shift_add(z, q, SQ)
        t[(q > 0) & (t == 0)] = r
        cnt += q
    return bool(np.all(cnt == 1) and np.array_equal(z, c)), t


def inverse(c):
    m, n = c.shape
    K = np.full((m, n), 6, np.int64)
    zero = K - stabilize(K)                 # 和 0 等價、每格 ≥ 3
    return stabilize(zero - c + identity(m, n))


@lru_cache(maxsize=None)
def center_pile(N, lattice="sq"):
    """無限格子上中心放 N 粒。回傳 (穩定組態, odometer)（蜂巢格回傳 ((A, B), (uA, uB))）。"""
    if lattice == "sq":
        S = int(1.05 * math.sqrt(N)) // 2 * 2 + 25
        z = np.zeros((S, S), np.int64)
        z[S // 2, S // 2] = N
        out = stabilize(z, True)
    elif lattice == "tri":
        S = int(0.95 * math.sqrt(N)) // 2 * 2 + 25
        z = np.zeros((S, S), np.int64)
        z[S // 2, S // 2] = N
        out = tri_stabilize(z, True)
    else:
        S = int(1.3 * math.sqrt(N)) // 2 * 2 + 25
        A = np.zeros((S, S), np.int64)
        A[S // 2, S // 2] = N
        out = hex_stabilize(A, np.zeros_like(A), True)
    return out


def _edge_clear(a):
    return not (a[0].any() or a[-1].any() or a[:, 0].any() or a[:, -1].any())


# ---------------------------------------------------------------- 二、三角格與蜂巢格
def tri_stabilize(z, odo=False):
    """三角格（軸座標 (a, b)：鄰居 (±1, 0)、(0, ±1)、(1, −1)、(−1, 1)），門檻 6。"""
    return _stab(z, TRI, 6, odo)


def hex_stabilize(A, B, odo=False):
    """蜂巢格：A(a, b) 的鄰居是 B(a, b)、B(a − 1, b)、B(a, b − 1)；B(a, b) 的鄰居是 A(a, b)、A(a + 1, b)、A(a, b + 1)。門檻 3。
    每一輪 A、B 一起倒（都用這一輪開始時的高度）。"""
    A = np.array(A, np.int64)
    B = np.array(B, np.int64)
    uA, uB = np.zeros_like(A), np.zeros_like(B)
    while True:
        qA, qB = A // 3, B // 3
        if not (qA.any() or qB.any()):
            break
        A -= 3 * qA
        B -= 3 * qB
        B += qA
        B[:-1] += qA[1:]
        B[:, :-1] += qA[:, 1:]
        A += qB
        A[1:] += qB[:-1]
        A[:, 1:] += qB[:, :-1]
        uA += qA
        uB += qB
    return ((A, B), (uA, uB)) if odo else (A, B)


def lattice_xy(kind, shape):
    """格點 [i, j] 的平面座標（最近鄰距離 1）。sq：x = j、y = −i；tri：x = a + b/2、y = b√3/2（a = i、b = j）；
    hexA／hexB：A = a e₁ + b e₂（e₁ = (√3, 0)、e₂ = (√3/2, 3/2)），B = A + (√3/2, 1/2)。"""
    I, J = np.meshgrid(np.arange(shape[0]), np.arange(shape[1]), indexing="ij")
    if kind == "sq":
        return np.stack([J, -I], -1).astype(float)
    if kind == "tri":
        return np.stack([I + J / 2, J * math.sqrt(3) / 2], -1)
    r3 = math.sqrt(3)
    X = np.stack([I * r3 + J * r3 / 2, J * 1.5], -1)
    return X if kind == "hexA" else X + np.array([r3 / 2, 0.5])


# ---------------------------------------------------------------- 三、崩塌
def lcg_sites(V, count, seed):
    out = np.empty(count, np.int64)
    x = seed
    for t in range(count):
        x = (1103515245 * x + 12345) % 2147483648
        out[t] = x % V
    return out


def _nbr_lists(m, n):
    nb = []
    for i in range(m):
        for j in range(n):
            nb.append([(i + di) * n + (j + dj) for di, dj in SQ if 0 <= i + di < m and 0 <= j + dj < n])
    return nb


@lru_cache(maxsize=None)
def avalanches(m, n, count, warm, seed, keep):
    """從 c_max 開始一次加一粒（位置用 lcg_sites），每次倒完再加下一粒。前 warm 粒不記。
    回傳 (sizes, areas, top, z)：sizes／areas 是每一粒引起的倒塌次數與倒過的格數（沒倒是 0）；
    top 是倒塌次數最大的 keep 次 [(size, 第幾粒, 足跡 m×n 的倒塌次數)]，依時間排序；z 是最後的組態。"""
    V = m * n
    nb = _nbr_lists(m, n)
    z = [3] * V
    sites = lcg_sites(V, warm + count, seed).tolist()
    sizes, areas, heap = [], [], []
    for t, s in enumerate(sites):
        z[s] += 1
        if z[s] < 4:
            if t >= warm:
                sizes.append(0)
                areas.append(0)
            continue
        fp = {}
        stack = [s]
        while stack:
            v = stack.pop()
            k = z[v] >> 2
            if k == 0:
                continue
            z[v] -= 4 * k
            fp[v] = fp.get(v, 0) + k
            for w in nb[v]:
                z[w] += k
                if z[w] >= 4:
                    stack.append(w)
        if t < warm:
            continue
        sz = sum(fp.values())
        sizes.append(sz)
        areas.append(len(fp))
        item = (sz, t - warm, fp)
        if len(heap) < keep:
            heapq.heappush(heap, item)
        elif sz > heap[0][0]:
            heapq.heapreplace(heap, item)
    top = []
    for sz, t, fp in sorted(heap, key=lambda x: x[1]):
        F = np.zeros(V, np.int64)
        for v, k in fp.items():
            F[v] = k
        top.append((sz, t, F.reshape(m, n)))
    return np.array(sizes), np.array(areas), tuple(top), np.array(z).reshape(m, n)


def log_hist(x, per_decade=4):
    """正值的 log 分箱（每十倍 per_decade 箱，邊界取整數）：回傳 (箱的邊界（比箱數多一個）, 每箱的密度 = 個數 / 箱寬 / 總數, 個數)。"""
    x = np.asarray(x)
    x = x[x > 0]
    top = math.ceil(math.log10(x.max()) * per_decade) / per_decade
    edges = 10 ** np.arange(0, top + 1e-9, 1 / per_decade)
    edges = np.unique(np.ceil(edges).astype(np.int64))
    c, _ = np.histogram(x, edges)
    return edges, c / np.diff(edges) / len(x), c


# ---------------------------------------------------------------- 四、群的結構
def laplacian(m, n=None):
    n = m if n is None else n
    V = m * n
    L = [[0] * V for _ in range(V)]
    for i in range(m):
        for j in range(n):
            v = i * n + j
            L[v][v] = 4
            for di, dj in SQ:
                if 0 <= i + di < m and 0 <= j + dj < n:
                    L[v][(i + di) * n + j + dj] = -1
    return L


def det_exact(M):
    """Bareiss 演算法（整數，精確）。"""
    A = [list(r) for r in M]
    n = len(A)
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for r in range(k + 1, n):
                if A[r][k] != 0:
                    A[k], A[r] = A[r], A[k]
                    sign = -sign
                    break
            else:
                return 0
        akk = A[k][k]
        for i in range(k + 1, n):
            aik = A[i][k]
            Ai, Ak = A[i], A[k]
            for j in range(k + 1, n):
                Ai[j] = (Ai[j] * akk - aik * Ak[j]) // prev
        prev = akk
    return sign * A[-1][-1]


def order_formula(m, n=None):
    n = m if n is None else n
    j = np.arange(1, m + 1)[:, None]
    k = np.arange(1, n + 1)[None, :]
    lam = 4 - 2 * np.cos(j * np.pi / (m + 1)) - 2 * np.cos(k * np.pi / (n + 1))
    return float(np.sum(np.log10(lam)))           # log10 的階


@lru_cache(maxsize=None)
def group_orders(ns=GROUP_N):
    return {n: det_exact(laplacian(n)) for n in ns}


# ---------------------------------------------------------------------------
@lru_cache(maxsize=None)
def numbers():
    N = {}
    N["family_counts"] = {n: tuple(int(x) for x in np.bincount(identity(n).ravel(), minlength=4)) for n in FAMILY_N[:4]}
    N["group_orders"] = group_orders()
    N["order_digits"] = {n: len(str(v)) for n, v in N["group_orders"].items()}
    return N


def check():
    ok = []

    def ck(name, cond):
        assert cond, name
        ok.append(name)
    # 穩定化：守恆、和逐格一次倒一格的慢算法一致（第二法）、abelian
    rng = np.random.default_rng(5)
    for m, n in ((5, 7), (9, 9), (12, 6)):
        z = rng.integers(0, 12, (m, n))
        s, u = stabilize(z, True)
        L = np.array(laplacian(m, n))
        ck(f"stab_lap_{m}x{n}", np.array_equal(s.ravel(), z.ravel() - L @ u.ravel()) and s.max() < 4 and s.min() >= 0)
        w = z.astype(np.int64).copy()
        cnt = np.zeros_like(w)
        while (w >= 4).any():
            i, j = np.argwhere(w >= 4)[-1]
            w[i, j] -= 4
            cnt[i, j] += 1
            for di, dj in SQ:
                if 0 <= i + di < m and 0 <= j + dj < n:
                    w[i + di, j + dj] += 1
        ck(f"stab_slow_{m}x{n}", np.array_equal(w, s) and np.array_equal(cnt, u))
    big = np.random.default_rng(1).integers(0, 40, (60, 70))
    s1, u1 = stabilize(big, True)
    s2, u2 = _stab(big, SQ, 4, True, batch=1)
    ck("stab_batch", np.array_equal(s1, s2) and np.array_equal(u1, u2))
    # 恆等元：兩種算法相同、e + e = e、遞迴、e + c = c（c 遞迴）
    for m, n in ((8, 8), (16, 16), (32, 32), (24, 40), (60, 20)):
        e = identity(m, n)
        ck(f"id_k8_{m}x{n}", np.array_equal(e, identity(m, n, 8)))
        ck(f"id_idem_{m}x{n}", np.array_equal(add(e, e), e))
        ck(f"id_rec_{m}x{n}", burn(e)[0])
        ck(f"id_cmax_{m}x{n}", np.array_equal(add(e, c_max(m, n)), c_max(m, n)))
    for n in FAMILY_N:
        e = identity(n)
        ck(f"id_sym_{n}", np.array_equal(e, e[::-1]) and np.array_equal(e, e[:, ::-1]) and np.array_equal(e, e.T))
    # 燃燒：c_max 遞迴，全 0 不遞迴，β 的總數 = 到匯的邊數
    ck("burn_cmax", burn(c_max(10))[0] and not burn(np.zeros((10, 10), np.int64))[0])
    ck("burn_beta", burning(7, 9).sum() == 2 * (7 + 9))
    # 反元素
    for n in (8, 20, 41):
        cm = c_max(n)
        iv = inverse(cm)
        ck(f"inv_{n}", np.array_equal(add(iv, cm), identity(n)) and burn(iv)[0])
    # 中心沙堆：守恆、沒碰到邊（= 無限格子）、八方對稱、和小陣列的結果一致
    for k in (8, 10, 12):
        s, u = center_pile(2 ** k)
        ck(f"pile_{k}", s.sum() == 2 ** k and _edge_clear(s) and _edge_clear(u)
           and np.array_equal(s, s[::-1]) and np.array_equal(s, s.T))
    s, _ = center_pile(2 ** 10)
    big = np.zeros((141, 141), np.int64)
    big[70, 70] = 2 ** 10
    sb = stabilize(big)
    I, J = np.nonzero(s)
    I2, J2 = np.nonzero(sb)
    ck("pile_window", np.array_equal(s[I.min():I.max() + 1, J.min():J.max() + 1], sb[I2.min():I2.max() + 1, J2.min():J2.max() + 1]))
    # 三角格、蜂巢格：守恆、沒碰到邊、對稱（三角格：a ↔ b；蜂巢格：A 的 a ↔ b）
    st, ut = center_pile(2 ** 10, "tri")
    ck("tri_pile", st.sum() == 2 ** 10 and st.max() < 6 and _edge_clear(st) and np.array_equal(st, st.T))
    (A, B), _ = center_pile(2 ** 10, "hex")
    ck("hex_pile", A.sum() + B.sum() == 2 ** 10 and max(A.max(), B.max()) < 3 and _edge_clear(A) and _edge_clear(B)
       and np.array_equal(A, A.T))
    # 崩塌：倒塌次數 = 足跡總和、守恆（每粒進來，邊上流出去）
    sz, ar, top, zf = avalanches(10, 10, 3000, 500, 7, 3)
    ck("av_size", all(t[0] == t[2].sum() for t in top) and np.all(ar <= sz) and zf.max() < 4)
    ck("av_rec", burn(zf)[0])
    # 群的階：Bareiss = 特徵值的乘積（生成樹個數）
    G = group_orders()
    ck("order_small", G[1] == 4 and G[2] == 192 and G[3] == 100352)
    ck("order_formula", all(abs(math.log10(G[n]) - order_formula(n)) < 1e-9 for n in GROUP_N))
    ck("order_rect", det_exact(laplacian(3, 5)) == round(10 ** order_formula(3, 5)))
    sage = "Sage 未對照"
    if SAGE_JSON.exists():
        S = json.loads(SAGE_JSON.read_text("utf-8"))
        for key, rows in S["identity"].items():
            m, n = map(int, key.split("x"))
            ck(f"sage_id_{key}", np.array_equal(np.array(rows), identity(m, n)))
        ck("sage_burning", np.array_equal(np.array(S["burning_5x7"]), burning(5, 7)))
        ck("sage_inverse", np.array_equal(np.array(S["inverse_cmax_8"]), inverse(c_max(8))))
        p = S["pile_grid"]
        z = np.zeros((p["n"], p["n"]), np.int64)
        z[p["n"] // 2, p["n"] // 2] = p["N"]
        s, u = stabilize(z, True)
        ck("sage_pile", np.array_equal(np.array(p["config"]), s) and np.array_equal(np.array(p["firing"]), u))
        p = S["pile_tri"]
        z = np.zeros((p["n"], p["n"]), np.int64)
        z[p["n"] // 2, p["n"] // 2] = p["N"]
        s, u = tri_stabilize(z, True)
        ck("sage_tri", np.array_equal(np.array(p["config"]), s) and np.array_equal(np.array(p["firing"]), u))
        p = S["pile_hex"]
        A0 = np.zeros((p["n"], p["n"]), np.int64)
        A0[p["n"] // 2, p["n"] // 2] = p["N"]
        (A, B), (uA, uB) = hex_stabilize(A0, np.zeros_like(A0), True)
        ck("sage_hex", np.array_equal(np.array(p["A"]), A) and np.array_equal(np.array(p["B"]), B)
           and np.array_equal(np.array(p["uA"]), uA) and np.array_equal(np.array(p["uB"]), uB))
        a = S["avalanche"]
        sz, ar, _, zf = avalanches(a["m"], a["n"], a["count"], 0, a["seed"], 1)
        ck("sage_avalanche", a["sizes"] == sz.tolist() and a["areas"] == ar.tolist() and np.array_equal(np.array(a["final"]), zf))
        ck("sage_order", all(int(S["group_order"][str(n)]) == G[n] for n in GROUP_N))
        F = {int(n): [int(x) for x in v] for n, v in S["invariant_factors"].items()}
        ck("sage_factors", all(math.prod(F[n]) == G[n] and len(F[n]) == n
                               and all(F[n][i + 1] % F[n][i] == 0 for i in range(n - 1)) for n in GROUP_N))
        # 第二法：sympy 的 Smith 標準形（小 n）
        from sympy import Matrix, ZZ
        from sympy.matrices.normalforms import smith_normal_form
        for n in (2, 3, 4):
            D = smith_normal_form(Matrix(laplacian(n)), domain=ZZ)
            d = sorted(abs(int(D[i, i])) for i in range(n * n))
            ck(f"snf_sympy_{n}", [x for x in d if x > 1] == F[n])
        sage = "已和 Sage 對照"
    print(f"sand_forms：{len(ok)} 項 OK（{sage}）")
    return ok


def invariant_factors():
    """Sage 算的 n × n 方格沙堆群的不變因子（從 data/sand_forms_sage.json 讀；沒有 json 時回傳 None）。"""
    if not SAGE_JSON.exists():
        return None
    S = json.loads(SAGE_JSON.read_text("utf-8"))
    return {int(n): [int(x) for x in v] for n, v in S["invariant_factors"].items()}


if __name__ == "__main__":
    check()
