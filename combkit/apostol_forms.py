"""
apostol_forms.py —— apostolart（Apostol《Mathematical Analysis》2e 第 2 章「集合論的基本概念」）10 張平面作品的數學。純 Python，附 check()。

    ack_decode(n)、ack_encode(s)、ack_depth(n)   Ackermann 編號：自然數 n ↔ 遺傳有限集合（n 的第 i 位是 1 ⇔ 編號 i 的集合是元素）
    kur_code(a, b)                              Kuratowski 有序對 (a,b) = {{a},{a,b}} 的編號（a、b 也是編號）
    set_partitions(n)                           {1..n} 的所有分割（restricted growth string），依區塊數排序
    equiv_matrix(rgs)                           分割 → 等價關係的 0/1 矩陣
    maps(n, m)                                  {1..n} → {1..m} 的所有函數（值的 tuple）
    MIRROR_A、mirror_points(a)                  y = x³ − a x 和它的逆關係 x = y³ − a y 的實交點（公式解）
    VENN5、venn5_codes(X, Y)                    五個全等橢圓（每個轉 72°）：每一點屬於哪幾個橢圓（5 位元）
    hasse6()                                    𝒫({1..6}) 的頂點（6 個向量的和）與覆蓋邊 S → S ∪ {i}
    spf(n)、sacks(n)、layers(N, ps)             最小質因數；Sacks 螺線 r = √n、θ = 2π√n；定理 2.23 的拆法 B_k = A_k − ∪_{j<k} A_j
    polys_of_height(h)、alg_roots(H)            定理 2.20：高度 h = n + |a_0| + … + |a_n| 的整係數多項式與它們的複數根
    new_real_counts(H)                          每個高度「新出現」的實代數數個數
    sqrt_digits(k, n)、LOOM_K、loom_y(rows)     √k 小數部分的前 n 位（整數開方，精確）；對角線改法：是 1 改 2，否則改 1

和 SageMath 10.9 對照的數字在 sage_check/apostol_forms_sage.json（check() 讀它比對，平常不需要 Sage）。
"""
import json
import math
from fractions import Fraction as Fr
from itertools import combinations, product
from pathlib import Path

import numpy as np

SAGE_JSON = Path(__file__).resolve().parent / "sage_check" / "apostol_forms_sage.json"

# ============================================================== 01 遺傳有限集合
def ack_decode(n):
    return frozenset(ack_decode(i) for i in range(n.bit_length()) if n >> i & 1)


def ack_encode(s):
    return sum(1 << ack_encode(x) for x in s)


def ack_elems(n):
    return [i for i in range(n.bit_length()) if n >> i & 1]


def ack_depth(n):
    return 0 if n == 0 else 1 + max(ack_depth(i) for i in ack_elems(n))


def kur_code(a, b):
    return ack_encode(frozenset([frozenset([ack_decode(a)]), frozenset([ack_decode(a), ack_decode(b)])]))


HF_N = 32
KUR = {kur_code(a, b): (a, b) for a in range(3) for b in range(3) if kur_code(a, b) < HF_N}


def _hf_layers(k):
    """第二法：V_0 = ∅、V_{j+1} = 𝒫(V_j)，逐層用冪集展開（不經過二進位）。"""
    V = [frozenset()]
    out = [V]
    for _ in range(k):
        V = [frozenset(c) for r in range(len(V) + 1) for c in combinations(V, r)]
        out.append(V)
    return out


# ============================================================== 02 等價關係
def set_partitions(n):
    """restricted growth string：a_1 = 0、a_{i+1} ≤ max(a_1..a_i) + 1。依區塊數、再依字典序排。"""
    out = []

    def go(s, m):
        if len(s) == n:
            out.append(tuple(s))
            return
        for v in range(m + 2):
            go(s + [v], max(m, v))
    go([0], 0)
    return sorted(out, key=lambda r: (max(r), r))


def equiv_matrix(rgs):
    a = np.array(rgs)
    return (a[:, None] == a[None, :]).astype(int)


def _equiv_brute(n):
    """第二法：在所有自反、對稱的關係（上三角 2^{n(n−1)/2} 種）裡數出可遞的。"""
    pairs = list(combinations(range(n), 2))
    cnt = 0
    for bits in range(1 << len(pairs)):
        R = np.eye(n, dtype=bool)
        for k, (i, j) in enumerate(pairs):
            if bits >> k & 1:
                R[i, j] = R[j, i] = True
        if not ((R.astype(int) @ R.astype(int) > 0) & ~R).any():
            cnt += 1
    return cnt


# ============================================================== 03 函數
def maps(n=3, m=3):
    return list(product(range(m), repeat=n))


# ============================================================== 04 逆關係
MIRROR_A = [Fr(k, 4) for k in range(-4, 13)]


def mirror_points(a):
    """y = x³ − a x 與 x = y³ − a y 的實交點。相減得 (x − y)(x² + xy + y² − a + 1) = 0，相加得 (x + y)(x² − xy + y² − a − 1) = 0：
    對角線上 x = 0、±√(1 + a)；x + y = 0 上 x = ±√(a − 1)；其餘 xy = −1、x² + y² = a（a > 2 時四點）。"""
    a = float(a)
    pts = {(0.0, 0.0)}
    if a > -1:
        r = math.sqrt(1 + a)
        pts |= {(r, r), (-r, -r)}
    if a > 1:
        r = math.sqrt(a - 1)
        pts |= {(r, -r), (-r, r)}
    if a > 2:
        s, d = math.sqrt(a - 2), math.sqrt(a + 2)     # x + y = ±s、x − y = ±d
        pts |= {((u + v) / 2, (u - v) / 2) for u in (s, -s) for v in (d, -d)}
    out = []
    for p in sorted(pts):
        if not any(abs(p[0] - q[0]) + abs(p[1] - q[1]) < 1e-9 for q in out):
            out.append(p)
    return out


def _mirror_count_np(a):
    """第二法：把 y 代入第二式得 9 次多項式 (x³ − a x)³ − a (x³ − a x) − x，數相異實根。"""
    a = float(a)
    p = np.polynomial.polynomial
    y = np.array([0, -a, 0, 1.0])
    poly = p.polysub(p.polysub(p.polypow(y, 3), a * y), [0, 1.0])
    r = np.roots(poly[::-1])
    re = sorted(z.real for z in r if abs(z.imag) < 1e-6)
    return len([x for i, x in enumerate(re) if i == 0 or x - re[i - 1] > 1e-5])


# ============================================================== 05 五集合 Venn 圖
VENN5 = dict(d=0.34, a=1.0, b=0.44, psi=math.radians(13.5))
# 參數用格點搜尋找的（d 0.15–1.0、b 0.35–0.8、ψ 0–180°，再在附近細搜）：32 個碼都出現，取最小區域最大的那組。
# 「每個碼的區域連通」用像素驗不出來：這一族（五個全等橢圓、5 次旋轉對稱）的候選參數，某些區域在 1200、2400、3200
# 的格點上一下是一塊、一下是兩塊（兩塊之間只差一兩個像素），四輪搜尋（含侵蝕條件）都找不到在各解析度都穩定的參數。
# 所以本模組只斷言「32 個碼都出現」（900 與 2400 兩種格點），不宣稱每塊連通；05 張的 v2 也改了說明。


def venn5_codes(X, Y, P=None):
    P = P or VENN5
    C = np.zeros(np.shape(X), int)
    for k in range(5):
        t = np.pi / 2 + 2 * np.pi * k / 5
        ph = t + P["psi"]
        u, v = X - P["d"] * np.cos(t), Y - P["d"] * np.sin(t)
        p, q = u * np.cos(ph) + v * np.sin(ph), -u * np.sin(ph) + v * np.cos(ph)
        C |= ((p / P["a"]) ** 2 + (q / P["b"]) ** 2 < 1).astype(int) << k
    return C


def venn5_ellipse(k, m=240, P=None):
    P = P or VENN5
    t = np.pi / 2 + 2 * np.pi * k / 5
    ph = t + P["psi"]
    s = np.linspace(0, 2 * np.pi, m, endpoint=False)
    p, q = P["a"] * np.cos(s), P["b"] * np.sin(s)
    return np.c_[P["d"] * np.cos(t) + p * np.cos(ph) - q * np.sin(ph), P["d"] * np.sin(t) + p * np.sin(ph) + q * np.cos(ph)]


def venn5_regions(N=900, L=2.4):
    """每個 5 位元碼（0 = 外面）的像素數與連通塊數（連通塊數隨解析度變，只供參考）。"""
    from scipy import ndimage
    xs = np.linspace(-L, L, N)
    X, Y = np.meshgrid(xs, xs)
    C = venn5_codes(X, Y)
    cnt = np.bincount(C.ravel(), minlength=32)
    comps = [ndimage.label(C == m)[1] for m in range(32)]
    return cnt, comps


# ============================================================== 06 冪集格
HASSE_ANG = [math.pi / 12 + i * math.pi / 6 for i in range(6)]
HASSE_LEN = [1.0, 1.1, 1.3, 1.3, 1.1, 1.0]   # 一樣長時 v_0 + v_4 = v_2，會有頂點重合；長度用格點搜尋，取最近兩點距離最大的


def hasse6():
    V = np.array([[r * math.cos(t), r * math.sin(t)] for r, t in zip(HASSE_LEN, HASSE_ANG)])
    pos = {s: V[[i for i in range(6) if s >> i & 1]].sum(0) for s in range(64)}
    edges = [(s, s | 1 << i, i) for s in range(64) for i in range(6) if not s >> i & 1]
    return pos, edges


# ============================================================== 07 Sacks 螺線上的分層
SACKS_N = 3000
LAYER_P = [2, 3, 5, 7, 11]


def spf(n):
    for d in range(2, math.isqrt(n) + 1):
        if n % d == 0:
            return d
    return n


def sacks(n):
    r = math.sqrt(n)
    return r * math.cos(2 * math.pi * r), r * math.sin(2 * math.pi * r)


def layers(N=SACKS_N, ps=LAYER_P):
    """A_k = {p_k 的倍數} ∩ [2, N]，B_k = A_k − (A_1 ∪ … ∪ A_{k−1})；最後一層是其餘（最小質因數 > p_last）。"""
    A = [set(range(p, N + 1, p)) for p in ps]
    B, seen = [], set()
    for s in A:
        B.append(s - seen)
        seen |= s
    B.append(set(range(2, N + 1)) - seen)
    return A, B


# ============================================================== 09 代數數
ALG_H = 11


def polys_of_height(h):
    """係數由低到高 (a_0, …, a_n)，次數 n ≥ 1、a_n ≠ 0、n + Σ|a_k| = h。先把 h − n 拆成 n + 1 個非負整數，再配正負號。"""
    out = []
    for n in range(1, h):
        rest = h - n
        for cut in combinations(range(rest + n), n):
            parts, prev = [], -1
            for c in cut + (rest + n,):
                parts.append(c - prev - 1)
                prev = c
            if parts[-1] == 0:
                continue
            nz = [k for k, v in enumerate(parts) if v]
            for sg in product((1, -1), repeat=len(nz)):
                c = list(parts)
                for k, s in zip(nz, sg):
                    c[k] *= s
                out.append(tuple(c))
    return out


def _polys_brute(h):
    out = []
    for n in range(1, h):
        rest = h - n
        for c in product(range(-rest, rest + 1), repeat=n + 1):
            if c[-1] != 0 and sum(abs(x) for x in c) == rest:
                out.append(c)
    return out


def _roots(c):
    c = list(c)
    z = 0
    while c[0] == 0:          # x^z 的因子：根 0
        c.pop(0)
        z += 1
    r = list(np.roots(c[::-1])) if len(c) > 1 else []
    return r + [0j] * z


def alg_roots(H=ALG_H):
    """回傳 (根的複數陣列, 高度陣列)；同一個數在不同多項式重複出現時都保留（畫的時候低的高度畫在上面）。"""
    Z, Hs = [], []
    for h in range(2, H + 1):
        for c in polys_of_height(h):
            for z in _roots(c):
                Z.append(complex(z))
                Hs.append(h)
    return np.array(Z), np.array(Hs)


def new_real_counts(H=7):
    seen, out = [], []
    for h in range(2, H + 1):
        k = 0
        for c in polys_of_height(h):
            for z in _roots(c):
                if abs(z.imag) < 1e-7 and not any(abs(z.real - s) < 1e-7 for s in seen):
                    seen.append(z.real)
                    k += 1
        out.append(k)
    return out


# ============================================================== 10 對角線
LOOM_N = 24
LOOM_K = [k for k in range(2, 40) if math.isqrt(k) ** 2 != k][:LOOM_N]


def sqrt_digits(k, n=LOOM_N):
    P = 10 ** n
    return str(math.isqrt(k * P * P) - math.isqrt(k) * P).rjust(n, "0")


def loom_rows(n=LOOM_N):
    return [sqrt_digits(k, n) for k in LOOM_K[:n]]


def loom_y(rows):
    return "".join("2" if r[i] == "1" else "1" for i, r in enumerate(rows))


def _sqrt_digits_float(k, n):
    """第二法：mpmath 50 位。"""
    import mpmath
    mpmath.mp.dps = n + 20
    v = mpmath.sqrt(k)
    return str(int(mpmath.floor((v - mpmath.floor(v)) * mpmath.mpf(10) ** n))).rjust(n, "0")


# ============================================================== 08 蛇形編號
SNAKE_W, SNAKE_H = 40, 19


def snake(m, n):
    return (m + n - 1) * (m + n - 2) // 2 + m


def snake_inv(k):
    d = 2
    while (d - 1) * d // 2 < k:
        d += 1
    m = k - (d - 1) * (d - 2) // 2
    return m, d - m


# ============================================================== 對照
def sage_values():
    """和 sage_check/apostol_forms_sage.py 同樣的數字，由本模組算。"""
    parts = set_partitions(5)
    F = maps(3, 3)
    pos, edges = hasse6()
    A, B = layers()
    return {
        "bell5": len(parts),
        "stirling5": [sum(1 for r in parts if max(r) + 1 == k) for k in range(1, 6)],
        "maps33": len(F),
        "maps33_image": [sum(1 for f in F if len(set(f)) == k) for k in (1, 2, 3)],
        "mirror_counts": [len(mirror_points(a)) for a in MIRROR_A],
        "bool6": [64, len(edges), [sum(1 for s in range(64) if bin(s).count("1") == r) for r in range(7)]],
        "spf_layers": [len(b) for b in B],
        "npolys": [len(polys_of_height(h)) for h in range(2, ALG_H + 1)],
        "new_real": new_real_counts(7),
        "snake_phi": [sum(1 for m in range(1, d) if math.gcd(m, d - m) == 1) for d in range(2, 31)],
        "loom": loom_rows(),
    }


def check():
    # 01：編號是雙射；V_k 逐層冪集的第二法；Kuratowski 對
    for n in range(1 << 10):
        assert ack_encode(ack_decode(n)) == n
    L = _hf_layers(4)
    assert [len(v) for v in L] == [1, 2, 4, 16, 65536]
    assert sorted(ack_encode(s) for s in L[4]) == list(range(65536))
    assert KUR == {2: (0, 0), 4: (1, 1), 10: (0, 1), 12: (1, 0), 16: (2, 2)}, KUR
    assert max(ack_depth(n) for n in range(HF_N)) == 4
    # 02：52 個等價關係，兩種算法
    P5 = set_partitions(5)
    assert len(P5) == 52 == _equiv_brute(5)
    for r in P5:
        M = equiv_matrix(r)
        assert (np.diag(M) == 1).all() and (M == M.T).all() and not ((M @ M > 0) & (M == 0)).any()
    # 03：27 個函數，6 個一對一
    F = maps(3, 3)
    assert len(F) == 27 and sum(len(set(f)) == 3 for f in F) == 6
    # 04：交點公式解和 9 次多項式的根數一致；每個交點都在兩條曲線上
    for a in MIRROR_A:
        pts = mirror_points(a)
        assert len(pts) == _mirror_count_np(a), (a, len(pts))
        for x, y in pts:
            assert abs(y - (x ** 3 - float(a) * x)) < 1e-9 and abs(x - (y ** 3 - float(a) * y)) < 1e-9
    # 05：32 個碼都出現（900 與 2400 兩種格點）；連通與否像素驗不穩，不斷言
    for N in (900, 2400):
        cnt, comps = venn5_regions(N)
        assert (cnt > 0).all(), (N, cnt.min())
    # 06：64 個頂點互不重合；補集 = 對中心點對稱
    pos, edges = hasse6()
    Pm = np.array([pos[s] for s in range(64)])
    D = np.linalg.norm(Pm[:, None] - Pm[None], axis=-1) + np.eye(64)
    assert D.min() > 0.25 and len(edges) == 192
    for s in range(64):
        assert np.allclose(pos[s] + pos[63 - s], pos[63])
    # 07：B_k 兩兩不交、聯集是 [2, N]；和最小質因數一致
    A, B = layers()
    assert sum(len(b) for b in B) == SACKS_N - 1 and set().union(*B) == set(range(2, SACKS_N + 1))
    for k, p in enumerate(LAYER_P):
        assert all(spf(n) == p for n in B[k])
    assert all(spf(n) > LAYER_P[-1] for n in B[-1])
    # 08：蛇形編號是雙射
    for k in range(1, 5000):
        assert snake(*snake_inv(k)) == k
    assert snake(5, 7) == 60
    # 09：快速列舉 = 暴力列舉（h ≤ 7）；h ≤ 5 的新實根個數同 ma_sets 的 ALG_NEW（1, 2, 4, 12）
    for h in range(2, 8):
        assert sorted(polys_of_height(h)) == sorted(_polys_brute(h)), h
    assert new_real_counts(5) == [1, 2, 4, 12]
    # 10：整數開方 = mpmath；y 和第 n 列在第 n 位不同
    rows = loom_rows()
    for k, r in zip(LOOM_K, rows):
        assert r == _sqrt_digits_float(k, LOOM_N), k
    y = loom_y(rows)
    assert all(y[i] != rows[i][i] for i in range(LOOM_N))
    # Sage
    if SAGE_JSON.exists():
        S = json.loads(SAGE_JSON.read_text(encoding="utf-8"))
        mine = sage_values()
        for k, v in S["values"].items():
            assert mine[k] == v, (k, mine[k], v)
        print("apostol_forms：Sage 對照", len(S["values"]), "項一致（" + S["sage"] + "）")
    else:
        print("apostol_forms：找不到 Sage 結果，只做了本機的兩法核對")
    print("apostol_forms：全部驗證通過")


if __name__ == "__main__":
    check()
