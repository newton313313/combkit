"""
design_forms.py —— 有限幾何與組合設計（designart）的數學：有限體 GF(p^k)、Singer 差集與循環射影平面 PG(2, q)、
GF(q) 的互相正交拉丁方（與直積）、Steiner 三元系（Fano、AG(2,3)、循環的 STS(13)、PG(3,2)）、Kirkman 女學生問題
（PG(3,2) 的 packing）、Hadamard 矩陣（Sylvester、Paley I、Paley II）、擴張 Golay 碼的 759 個 octad（S(5,8,24)）、
廣義四邊形 GQ(2,2)（doily）、Paley 圖、Walsh 函數。

    GF(p, k)                    有限體：元素是整數（p 進位的係數），add、mul、neg、inv、log、chi（二次特徵）
    singer(q)                   PG(2, q) 的 Singer 差集 D ⊂ ℤ_v，v = q² + q + 1（GF(q³) 的跡）
    plane_blocks(q)             PG(2, q) 的線（D 的平移）
    mols(q)                     q − 1 個互相正交的拉丁方 L_a(x, y) = a x + y
    mols_product(A, B)          直積
    sts(v)                      v = 7、9、13、15 的 Steiner 三元系
    kirkman()                   15 位女學生、7 天：PG(3,2) 的 35 條線分成 7 個平行類
    hadamard(kind, n)           Sylvester、Paley I（q ≡ 3 mod 4）、Paley II（q ≡ 1 mod 4）
    golay_octads()              擴張 Golay 碼的 4096 個碼字與 759 個重量 8 的碼字
    doily()                     GQ(2,2)：15 個 duad、15 個 syntheme，與平面上的位置
    paley_graph(q)              Paley 圖的邊
    walsh(n)                    依 sequency 排序的 Walsh 函數（Sylvester 矩陣的列）
    check()                     所有核對（含讀 data/design_forms_sage.json，SageMath 10.9 算的）
"""
import itertools
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（designart 的 12 張）
PLANES = (2, 3, 4, 5, 7, 8)
GRAECO = (4, 5, 7, 8, 9, 12)
STS = (7, 9, 13, 15)
HADAMARD = (("paley2", 12), ("sylvester", 16), ("paley1", 20), ("paley1", 24), ("paley1", 28), ("paley2", 36))
PALEY = (5, 9, 13, 17, 25, 29)
WALSH_N = 32


def _factor_pp(q):
    for p in range(2, q + 1):
        if q % p == 0:
            k, r = 0, q
            while r % p == 0:
                r //= p
                k += 1
            assert r == 1, q
            return p, k


class GF:
    def __init__(self, p, k=1):
        self.p, self.k, self.q = p, k, p ** k
        q = self.q
        self.digits = np.array([[(a // p ** j) % p for j in range(k)] for a in range(q)], np.int64)
        pw = p ** np.arange(k)
        D = self.digits
        self.add_t = ((D[:, None, :] + D[None, :, :]) % p) @ pw
        self.neg_t = ((-D) % p) @ pw
        if k == 1:
            g = next(g for g in range(1, p) if all(pow(g, (p - 1) // f, p) != 1 for f in _primes_of(p - 1))) if p > 2 else 1
            exp = [pow(g, i, p) for i in range(q - 1)]
        else:
            exp = None
            for c in itertools.product(range(p), repeat=k):
                if c[0] == 0:
                    continue
                e = self._powers(c)
                if e is not None:
                    exp, self.poly = e, c
                    break
        self.exp = np.array(exp, np.int64)
        self.log = np.full(q, -1, np.int64)
        self.log[self.exp] = np.arange(q - 1)
        L = self.log
        self.mul_t = np.zeros((q, q), np.int64)
        nz = np.arange(1, q)
        self.mul_t[np.ix_(nz, nz)] = self.exp[(L[nz][:, None] + L[nz][None, :]) % (q - 1)]

    def _powers(self, c):
        """x 的冪次（以 x^k = −Σ c_j x^j 化簡）；x 的階是 q − 1 才回傳。"""
        p, k, q = self.p, self.k, self.q
        v = [1] + [0] * (k - 1)
        out = []
        for i in range(q - 1):
            a = sum(v[j] * p ** j for j in range(k))
            if i > 0 and a == 1:
                return None
            out.append(a)
            top = v[-1]
            v = [0] + v[:-1]
            v = [(v[j] - top * c[j]) % p for j in range(k)]
        return out if sum(v[j] * p ** j for j in range(k)) == 1 else None

    def add(self, a, b):
        return self.add_t[a, b]

    def mul(self, a, b):
        return self.mul_t[a, b]

    def chi(self, a):
        """二次特徵：0 → 0，非零平方 → 1，非平方 → −1。"""
        a = np.asarray(a)
        return np.where(a == 0, 0, np.where(self.log[a] % 2 == 0, 1, -1))


def _primes_of(n):
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


@lru_cache(maxsize=None)
def field(q):
    p, k = _factor_pp(q)
    return GF(p, k)


# ================================================================ 射影平面
@lru_cache(maxsize=None)
def singer(q):
    p, m = _factor_pp(q)
    F = GF(p, 3 * m)
    Q = F.q
    v = q * q + q + 1
    D = set()
    for i in range(Q - 1):
        y = F.exp[i]
        yq = F.exp[(i * q) % (Q - 1)]
        yq2 = F.exp[(i * q * q) % (Q - 1)]
        if F.add(F.add(y, yq), yq2) == 0:
            D.add(i % v)
    D = sorted(D)
    assert len(D) == q + 1
    return D


def plane_blocks(q):
    v = q * q + q + 1
    D = singer(q)
    return [sorted((d + t) % v for d in D) for t in range(v)]


def is_difference_set(D, v, lam=1):
    cnt = np.zeros(v, int)
    for a in D:
        for b in D:
            if a != b:
                cnt[(a - b) % v] += 1
    return (cnt[1:] == lam).all()


# ================================================================ 拉丁方
def mols(q):
    F = field(q)
    x = np.arange(q)
    return [F.add_t[F.mul_t[a, x][:, None], x[None, :]] for a in range(1, q)]


def mols_product(A, B):
    n, m = len(A), len(B)
    out = np.zeros((n * m, n * m), np.int64)
    for i in range(n * m):
        for j in range(n * m):
            out[i, j] = A[i // m, j // m] * m + B[i % m, j % m]
    return out


def graeco(n):
    if n == 12:
        a, b = mols(3), mols(4)
        return mols_product(a[0], b[0]), mols_product(a[1], b[1])
    L = mols(n)
    return L[0], L[1]


def is_latin(L):
    n = len(L)
    return all(sorted(r) == list(range(n)) for r in L) and all(sorted(c) == list(range(n)) for c in np.asarray(L).T)


def orthogonal(A, B):
    n = len(A)
    return len({(int(a), int(b)) for a, b in zip(np.ravel(A), np.ravel(B))}) == n * n


# ================================================================ Steiner 三元系與 Kirkman
def pg32_lines():
    return sorted({tuple(sorted((a, b, a ^ b))) for a in range(1, 16) for b in range(1, 16) if a != b})


def sts(v):
    if v == 7:
        return [tuple(b) for b in plane_blocks(2)]
    if v == 9:
        pts = [(x, y) for x in range(3) for y in range(3)]
        idx = {p: i for i, p in enumerate(pts)}
        L = set()
        for a, b in itertools.combinations(pts, 2):
            c = ((-a[0] - b[0]) % 3, (-a[1] - b[1]) % 3)
            L.add(tuple(sorted((idx[a], idx[b], idx[c]))))
        return sorted(L)
    if v == 13:
        return sorted({tuple(sorted(((x + t) % 13) for x in base)) for base in ((0, 1, 4), (0, 2, 7)) for t in range(13)})
    if v == 15:
        return [tuple(x - 1 for x in L) for L in pg32_lines()]
    raise ValueError(v)


def is_sts(B, v):
    seen = {}
    for b in B:
        for x, y in itertools.combinations(sorted(b), 2):
            seen[(x, y)] = seen.get((x, y), 0) + 1
    return len(seen) == v * (v - 1) // 2 and all(c == 1 for c in seen.values())


@lru_cache(maxsize=1)
def kirkman():
    lines = pg32_lines()
    spreads = []

    def rec(cover, chosen):
        if cover == (1 << 16) - 2:
            spreads.append(tuple(sorted(chosen)))
            return
        x = next(i for i in range(1, 16) if not cover >> i & 1)
        for L in lines:
            if x in L and not any(cover >> i & 1 for i in L):
                rec(cover | sum(1 << i for i in L), chosen + [L])
    rec(0, [])
    spreads = sorted(set(spreads))
    sets = [frozenset(s) for s in spreads]

    def pack(used, chosen):
        if len(chosen) == 7:
            return chosen
        L = next(l for l in lines if l not in used)
        for S in sets:
            if L in S and not (S & used):
                r = pack(used | S, chosen + [S])
                if r:
                    return r
        return None
    P = pack(frozenset(), [])
    days = [sorted(tuple(x - 1 for x in L) for L in S) for S in P]
    return days, len(spreads)


# ================================================================ Hadamard
def hadamard(kind, n):
    if kind == "sylvester":
        H = np.array([[1]])
        while len(H) < n:
            H = np.block([[H, H], [H, -H]])
        return H
    if kind == "paley1":
        q = n - 1
        F = field(q)
        a = np.arange(q)
        Qm = F.chi(F.add_t[a[:, None], F.neg_t[a][None, :]])           # Q_ab = χ(a − b)
        S = np.zeros((n, n), np.int64)
        S[0, 1:] = 1
        S[1:, 0] = -1
        S[1:, 1:] = Qm
        return S + np.eye(n, dtype=np.int64)
    if kind == "paley2":
        q = n // 2 - 1
        F = field(q)
        a = np.arange(q)
        Qm = F.chi(F.add_t[a[:, None], F.neg_t[a][None, :]])
        C = np.zeros((q + 1, q + 1), np.int64)
        C[0, 1:] = 1
        C[1:, 0] = 1
        C[1:, 1:] = Qm
        return np.kron(C, np.array([[1, 1], [1, -1]])) + np.kron(np.eye(q + 1, dtype=np.int64), np.array([[1, -1], [-1, -1]]))
    raise ValueError(kind)


def is_hadamard(H):
    n = len(H)
    return bool((np.abs(H) == 1).all() and (H @ H.T == n * np.eye(n)).all())


def walsh(n=WALSH_N):
    H = hadamard("sylvester", n)
    seq = [(int(np.sum(r[1:] != r[:-1])), i) for i, r in enumerate(H)]
    return H[[i for s, i in sorted(seq)]]


# ================================================================ Golay
GOLAY_G = (1, 0, 1, 0, 1, 1, 1, 0, 0, 0, 1, 1)          # 1 + x² + x⁴ + x⁵ + x⁶ + x¹⁰ + x¹¹


@lru_cache(maxsize=1)
def golay_octads():
    g = list(GOLAY_G)
    rows = []
    for s in range(12):
        r = [0] * 23
        for i, c in enumerate(g):
            r[i + s] = c
        rows.append(r + [sum(r) % 2])
    G = np.array(rows, np.int64)
    words = np.array([(np.array(bits) @ G) % 2 for bits in itertools.product((0, 1), repeat=12)])
    wt = words.sum(1)
    octads = sorted(tuple(np.flatnonzero(w).tolist()) for w in words[wt == 8])
    return words, octads


def _divides_x23(g):
    # g(x) | x²³ − 1 over GF(2)？
    num = [1] + [0] * 22 + [1]                             # 1 + x²³（係數由低到高）
    num = num[::-1]
    den = list(g)[::-1]
    num = num[:]
    while len(num) >= len(den):
        if num[0]:
            for i in range(len(den)):
                num[i] ^= den[i]
        num.pop(0)
    return not any(num)


# ================================================================ GQ(2,2)、Paley 圖
@lru_cache(maxsize=1)
def doily():
    duads = [frozenset(d) for d in itertools.combinations(range(6), 2)]
    synthemes = []
    for a in itertools.combinations(duads, 3):
        if len(frozenset().union(*a)) == 6:
            synthemes.append(frozenset(a))
    synthemes = sorted(synthemes, key=lambda s: sorted(sorted(d) for d in s))
    pos = {}
    R1, R2, R3 = 1.0, 0.62, 0.34
    ang = lambda t: math.pi / 2 - 2 * math.pi * t / 5
    for j in range(5):
        pos[frozenset((j, 5))] = (R1 * math.cos(ang(j)), R1 * math.sin(ang(j)))
        pos[frozenset((j, (j + 1) % 5))] = (R2 * math.cos(ang(j + 0.5)), R2 * math.sin(ang(j + 0.5)))
        pos[frozenset(((j - 1) % 5, (j + 1) % 5))] = (R3 * math.cos(ang(j)), R3 * math.sin(ang(j)))
    return duads, synthemes, pos


def gq_ok():
    duads, syn, pos = doily()
    for d in duads:
        if sum(1 for s in syn if d in s) != 3:
            return False
    for d in duads:
        for s in syn:
            if d in s:
                continue
            meet = [t for t in syn if d in t and (t & s)]
            if len(meet) != 1:
                return False
    return True


def paley_graph(q):
    F = field(q)
    a = np.arange(q)
    D = F.add_t[a[:, None], F.neg_t[a][None, :]]
    sq = F.chi(D) == 1
    return [(int(i), int(j)) for i in range(q) for j in range(i + 1, q) if sq[i, j]]


# ================================================================ Sage 的輸入、核對
def write_sage_input(path):
    out = {"planes": {str(q): plane_blocks(q) for q in PLANES},
           "singer": {str(q): singer(q) for q in PLANES},
           "mols": {str(q): [L.tolist() for L in mols(q)] for q in (3, 4, 5, 7, 8, 9)},
           "graeco12": [L.tolist() for L in graeco(12)],
           "sts": {str(v): [list(b) for b in sts(v)] for v in STS},
           "kirkman": [[list(t) for t in day] for day in kirkman()[0]],
           "hadamard": {f"{k}:{n}": hadamard(k, n).tolist() for k, n in HADAMARD},
           "octads": [list(o) for o in golay_octads()[1]],
           "gq_edges": [[i, j] for i, a in enumerate(doily()[0]) for j, b in enumerate(doily()[0]) if i < j and not (a & b)],
           "paley": {str(q): paley_graph(q) for q in PALEY}}
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f)


def _sage():
    p = DATA / "design_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/design_forms_sage.json missing"
    # Sage 讀的是當時的輸入；確定現在算的和當時一樣
    import hashlib
    import tempfile
    tmp = Path(tempfile.gettempdir()) / "design_in_check.json"
    write_sage_input(tmp)
    assert hashlib.sha256(tmp.read_bytes()).hexdigest() == S["input_sha256"], "input changed since the Sage run"
    g = 0
    for q in PLANES:
        assert S["planes"][str(q)] is True and S["singer"][str(q)] is True, q
        B = plane_blocks(q)
        v = q * q + q + 1
        assert is_difference_set(singer(q), v) and is_sts_like(B, v, q + 1)
    g += 1
    for q in (3, 4, 5, 7, 8, 9):
        assert S["mols"][str(q)] is True
        L = mols(q)
        assert all(is_latin(x) for x in L) and all(orthogonal(a, b) for a, b in itertools.combinations(L, 2))
    assert S["graeco12"] is True and orthogonal(*graeco(12))
    for v in STS:
        assert S["sts"][str(v)] is True and is_sts(sts(v), v)
    assert S["kirkman"] is True and S["kirkman_resolvable"] is True
    days, nspreads = kirkman()
    assert nspreads == 56
    for day in days:
        assert sorted(x for t in day for x in t) == list(range(15))
    g += 1
    for key, ok in S["hadamard"].items():
        k, n = key.split(":")
        assert ok is True and is_hadamard(hadamard(k, int(n))), key
    words, octads = golay_octads()
    wt = np.bincount(words.sum(1), minlength=25).tolist()
    assert wt == S["golay_weights"], (wt, S["golay_weights"])
    assert S["octads"] is True and len(octads) == 759
    five = set()
    for o in octads:
        for c in itertools.combinations(o, 5):
            five.add(c)
    assert len(five) == math.comb(24, 5) == 759 * 56
    assert _divides_x23(GOLAY_G)
    g += 1
    assert S["gq"] is True and gq_ok()
    for q in PALEY:
        assert S["paley"][str(q)] is True, q
    W = walsh()
    assert [int(np.sum(r[1:] != r[:-1])) for r in W] == list(range(WALSH_N))
    g += 1
    print(f"design_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


def is_sts_like(B, v, k):
    """射影平面：v 條線、每條 k 點、任兩點恰在一條線上。"""
    if len(B) != v or any(len(b) != k for b in B):
        return False
    cnt = {}
    for b in B:
        for x, y in itertools.combinations(sorted(b), 2):
            cnt[(x, y)] = cnt.get((x, y), 0) + 1
    return len(cnt) == v * (v - 1) // 2 and all(c == 1 for c in cnt.values())


if __name__ == "__main__":
    check()
