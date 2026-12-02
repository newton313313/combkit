"""
gasket_forms.py —— Apollonius 墊片與 Ford 圓（gasketart）的數學：曲率－中心座標 (k, kx, ky) 的 Apollonius 群生成、
整數墊片、根四元組與二元二次型類數、曲率的計數與 mod 24、Pappus 鏈、球面上的四面體墊片、反演成帶狀墊片、
Ford 圓與 Farey 父母、π 的連分數漸近分數。

    root_config(q)            根四元組 q = (a, b, c, d) 的四個圓：(k, k·x, k·y)（外圓在原點）
    gasket(Q, K, skip)        由四元組 Q 用 Apollonius 群生成曲率 ≤ K 的圓（每個圓只出現一次）；skip 是第一代不換的位置
    curvatures(q, K)          只算曲率（計數用）
    tree(q, depth)            Descartes 四元組的樹：節點 (四元組, 父, 深度, 新換的位置)
    root_quadruples(n)        最小曲率 −n 的本原根四元組
    reduced_forms_pm(D)       判別式 D 的本原約化二次型中 B ≥ 0 的個數 h^±(D)
    pappus(r, n)              arbelos（外徑 1、內圓直徑 r 與 1 − r）的兩條 Pappus 鏈
    sphere_caps(K)            四面體對稱的球面墊片：每個圓的球冠 (中心單位向量, 角半徑, 平面曲率)
    invert(C)                 對單位圓反演（墊片 (−1, 2, 2, 3) 的兩個 2 在原點相切，反演成寬 2 的帶）
    ford(Q, lo, hi)           Ford 圓：p/q ∈ [lo, hi]、q ≤ Q
    farey_parents(p, q)       Stern–Brocot 的兩個父母
    cf(x_frac, n)、convergents   連分數與漸近分數
    check()                   所有核對（含讀 data/gasket_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"
DELTA = 1.305686729                     # 墊片的 Hausdorff 維數（McMullen 1998）

# ---------------------------------------------------------------- 參數（gasketart 的 12 張）
ROOT = (-1, 2, 2, 3)
HERO_K = 2500
GALLERY = ((-1, 2, 2, 3), (-2, 3, 6, 7), (-3, 5, 8, 8), (-4, 8, 9, 9), (-6, 11, 14, 15), (-12, 25, 25, 28))
COUNT_K = 300000
RES_K = 20000
ARBELOS_R = 0.38
FORD_Q = 60
PI_CF = (3, 7, 15, 1, 292, 1, 1, 1, 2, 1)
ROOTS_N = 120


def root_config(q):
    a, b, c, d = q
    R = 1 / abs(a)
    zb = complex(R - 1 / b, 0)
    rc = 1 / c
    dc, dbc = R - rc, 1 / b + rc                     # |zc| 與 |zc − zb|
    x = (dc ** 2 - dbc ** 2 + zb.real ** 2) / (2 * zb.real)
    zc = complex(x, math.sqrt(max(dc ** 2 - x ** 2, 0)))
    s = np.sqrt(complex(b * c * zb * zc))
    best = None
    for sg in (1, -1):
        zd = (b * zb + c * zc + 2 * sg * s) / d
        err = abs(abs(zd) - (R - 1 / d)) + abs(abs(zd - zb) - (1 / b + 1 / d)) + abs(abs(zd - zc) - (1 / c + 1 / d))
        if best is None or err < best[0]:
            best = (err, zd)
    assert best[0] < 1e-6, best
    zd = best[1]
    out = np.array([[a, 0.0, 0.0], [b, b * zb.real, 0.0], [c, c * zc.real, c * zc.imag], [d, d * zd.real, d * zd.imag]])
    if all(float(v).is_integer() for v in out.ravel().round(9)):
        out = np.round(out).astype(np.int64)
    return out


def gasket(Q, K, skip=()):
    """Q：4 × 3 的 (k, kx, ky)。回傳 (N, 3) 的圓（含原本的四個）與每個圓的代數（0 是原本的）。"""
    Q = np.asarray(Q)
    circ = [Q]
    gens = [np.zeros(4, np.int64)]
    S = Q.sum(0)
    first = []
    for i in range(4):
        if i in skip:
            continue
        new = 2 * (S - Q[i]) - Q[i]
        if new[0] <= K:
            child = Q.copy()
            child[i] = new
            first.append((child, i))
    if not first:
        return np.asarray(Q), np.zeros(4, np.int64)
    F = np.array([c for c, i in first])
    last = np.array([i for c, i in first])
    gen = 1
    while len(F):
        circ.append(F[np.arange(len(F)), last])
        gens.append(np.full(len(F), gen))
        S = F.sum(1)
        kids, kl = [], []
        for j in range(4):
            m = last != j
            if not m.any():
                continue
            new = 2 * (S[m] - F[m, j]) - F[m, j]
            ok = new[:, 0] <= K
            if ok.any():
                ch = F[m][ok].copy()
                ch[:, j] = new[ok]
                kids.append(ch)
                kl.append(np.full(ok.sum(), j))
        if not kids:
            break
        F = np.concatenate(kids)
        last = np.concatenate(kl)
        gen += 1
    return np.concatenate(circ), np.concatenate(gens)


def curvatures(q, K):
    Q = np.array(q, np.int64)
    out = [Q.copy()]
    S = Q.sum()
    F, last = [], []
    for i in range(4):
        new = 2 * (S - Q[i]) - Q[i]
        if new <= K:
            c = Q.copy()
            c[i] = new
            F.append(c)
            last.append(i)
    F, last = np.array(F), np.array(last)
    while len(F):
        out.append(F[np.arange(len(F)), last])
        S = F.sum(1)
        kids, kl = [], []
        for j in range(4):
            m = last != j
            new = 2 * (S[m] - F[m, j]) - F[m, j]
            ok = new <= K
            if ok.any():
                ch = F[m][ok].copy()
                ch[:, j] = new[ok]
                kids.append(ch)
                kl.append(np.full(ok.sum(), j))
        if not kids:
            break
        F, last = np.concatenate(kids), np.concatenate(kl)
    return np.sort(np.concatenate(out))


def tree(q, depth):
    nodes = [(tuple(q), -1, 0, -1)]
    k = 0
    while k < len(nodes):
        Qn, par, d, last = nodes[k]
        if d < depth:
            S = sum(Qn)
            for j in range(4):
                if j == last:
                    continue
                new = list(Qn)
                new[j] = 2 * (S - Qn[j]) - Qn[j]
                nodes.append((tuple(new), k, d + 1, j))
        k += 1
    return nodes


def descartes(q):
    return 2 * sum(x * x for x in q) - sum(q) ** 2


def root_quadruples(n):
    """(−n, n + p, n + q, n + p + q − 2r)，pq = n² + r²、0 ≤ 2r ≤ p ≤ q，四數互質。"""
    out = []
    r = 0
    while 3 * r * r <= n * n:
        N = n * n + r * r
        p = max(2 * r, 1)
        while p * p <= N:
            if N % p == 0:
                qq = N // p
                quad = (-n, n + p, n + qq, n + p + qq - 2 * r)
                if math.gcd(math.gcd(n, n + p), math.gcd(n + qq, quad[3])) == 1:
                    out.append(quad)
            p += 1
        r += 1
    return sorted(set(out))


def reduced_forms_pm(D):
    N = -D
    cnt, A = 0, 1
    while 3 * A * A <= N:
        for B in range(0, A + 1):
            if (B * B + N) % (4 * A):
                continue
            C = (B * B + N) // (4 * A)
            if C >= A and math.gcd(math.gcd(A, B), C) == 1:
                cnt += 1
        A += 1
    return cnt


# ================================================================ Pappus、球面、反演
def _circle(k, x, y):
    return np.array([k, k * x, k * y], float)


def pappus(r=ARBELOS_R, n=40):
    O = _circle(-2.0, 0.5, 0.0)
    A = _circle(2 / r, r / 2, 0.0)
    B = _circle(2 / (1 - r), r + (1 - r) / 2, 0.0)
    chains = []
    for X, Y in ((A, B), (B, A)):
        # 三圓 (O, X, Y) 的上方那一個第四圓
        S = O + X + Y
        k4 = S[0] + 2 * math.sqrt(O[0] * X[0] + X[0] * Y[0] + O[0] * Y[0])
        zO, zX, zY = (O[1] + 1j * O[2]), (X[1] + 1j * X[2]), (Y[1] + 1j * Y[2])
        rt = np.sqrt(zO * zX + zX * zY + zO * zY)
        cands = [(zO + zX + zY + 2 * s * rt) for s in (1, -1)]
        kz = max(cands, key=lambda z: z.imag)
        C = [Y, np.array([k4, kz.real, kz.imag])]
        for _ in range(n):
            C.append(2 * (O + X + C[-1]) - C[-2])
        chains.append(np.array(C))
    return O, A, B, chains


def arbelos_gasket(K, r=ARBELOS_R):
    O, A, B, chains = pappus(r, 2)
    D = chains[0][1]
    Q = np.array([O, A, B, D])
    return gasket(Q, K, skip=(3,))


def sphere_caps(K):
    a = 1 + 2 / math.sqrt(3)
    rho = math.acos(-1 / 3) / 2                        # 四面體的四個相切球冠的角半徑
    s = 1 / math.tan(rho / 2)                          # 外圓 ↔ 北極附近的球冠：半徑 cot(ρ/2)
    d = 1 - 1 / a
    Q = [[-1.0, 0, 0]] + [[a, a * d * math.cos(t), a * d * math.sin(t)] for t in (math.pi / 2, math.pi / 2 + 2 * math.pi / 3,
                                                                                  math.pi / 2 + 4 * math.pi / 3)]
    C, g = gasket(np.array(Q), K)
    k = C[:, 0]
    cx, cy, rr = C[:, 1] / k * s, C[:, 2] / k * s, np.abs(1 / k) * s
    out = []
    th = np.linspace(0, 2 * np.pi, 3, endpoint=False)
    for x, y, r_, kk in zip(cx, cy, rr, k):
        P = np.c_[x + r_ * np.cos(th), y + r_ * np.sin(th)]
        q = P[:, 0] ** 2 + P[:, 1] ** 2
        V = np.c_[2 * P[:, 0] / (1 + q), 2 * P[:, 1] / (1 + q), (q - 1) / (1 + q)]   # 由北極的反立體投影
        nrm = np.cross(V[1] - V[0], V[2] - V[0])
        nrm /= np.linalg.norm(nrm)
        if nrm @ V[0] < 0:
            nrm = -nrm
        cang = float(nrm @ V[0])                         # 取較小的球冠：正曲率是圓盤的像；外圓（k < 0）是含北極的那一側
        out.append((nrm, math.acos(np.clip(cang, -1, 1)), kk))
    return out


def invert(C):
    """(k, kx, ky) 對單位圓反演：k' = (|kz|² − 1)/k，k'z' = kz/k ·k'/(|z|² − r²)…；過原點的圓（|kz| = 1）去掉。"""
    C = np.asarray(C, float)
    k, kx, ky = C[:, 0], C[:, 1], C[:, 2]
    num = kx * kx + ky * ky - 1
    keep = np.abs(num) > 1e-9
    k2 = num[keep] / k[keep]
    # 中心 c' = c/(|c|² − r²) = (kz/k)/((|kz|² − 1)/k²) = kz·k/(|kz|² − 1)，k'c' = kz
    return np.c_[k2, kx[keep], ky[keep]]


# ================================================================ Ford 圓與連分數
def ford(Q=FORD_Q, lo=0.0, hi=1.0):
    out = []
    for q in range(1, Q + 1):
        for p in range(math.floor(lo * q), math.ceil(hi * q) + 1):
            if math.gcd(p, q) == 1 and lo <= p / q <= hi:
                out.append((p, q))
    return out


def farey_parents(p, q):
    """p/q（0 < p/q < 1、互質）的兩個 Stern–Brocot 父母 (p₁/q₁, p₂/q₂)：p₁q − pq₁ = −1、p₂ = p − p₁。"""
    for q1 in range(1, q):
        if (p * q1 + 1) % q == 0:
            p1 = (p * q1 + 1) // q
            # p q1 − p1 q = −1 → p1/q1 > p/q
            return (p - p1, q - q1), (p1, q1)
    raise ValueError


def cf(x, n):
    out = []
    for _ in range(n):
        a = math.floor(x)
        out.append(a)
        if x == a:
            break
        x = 1 / (x - a)
    return out


def convergents(terms):
    h0, h1, k0, k1 = 0, 1, 1, 0
    out = []
    for a in terms:
        h0, h1 = h1, a * h1 + h0
        k0, k1 = k1, a * k1 + k0
        out.append((h1, k1))
    return out


@lru_cache(maxsize=1)
def pi_fraction():
    import mpmath
    mpmath.mp.dps = 60
    return Fraction(str(mpmath.pi))


# ================================================================ 核對
def _sage():
    p = DATA / "gasket_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/gasket_forms_sage.json missing"
    g = 0
    for n in range(1, ROOTS_N + 1):
        rq = root_quadruples(n)
        assert len(rq) == S["hpm"][str(n)] == reduced_forms_pm(-4 * n * n), n
        assert all(descartes(q) == 0 for q in rq)
    g += 1
    k = curvatures(ROOT, S["K"])
    assert np.bincount(k[k > 0]).tolist()[:S["K"] + 1] == S["kcount"][:len(np.bincount(k[k > 0]))], "curvature multiset"
    assert len(k) == S["ncircles"]
    isp = np.ones(S["K"] + 1, bool)
    isp[:2] = False
    for i in range(2, int(S["K"] ** 0.5) + 1):
        if isp[i]:
            isp[i * i::i] = False
    assert int(isp[k[k > 0]].sum()) == S["nprime_circles"]
    for q, v in S["residues"].items():
        qq = tuple(int(x) for x in q.split(","))
        kk = curvatures(qq, RES_K)
        assert sorted(set((kk[kk > 0] % 24).tolist())) == v, q
    g += 1
    conv = convergents(cf(pi_fraction(), len(PI_CF)))
    assert [list(c) for c in conv] == S["pi_conv"], conv
    assert tuple(cf(pi_fraction(), len(PI_CF))) == PI_CF
    for key, (a, b) in S["parents"].items():
        p, q = map(int, key.split("/"))
        assert sorted(farey_parents(p, q)) == sorted([tuple(a), tuple(b)]), key
    assert len(ford(50)) == S["ford50"]
    g += 1
    # 第二種算法：Descartes 二次型、Pappus 定理、反演後的曲率是整數、球冠彼此相切
    C, gen = gasket(root_config(ROOT), 400)
    for q in [n[0] for n in tree(ROOT, 6)]:
        assert descartes(q) == 0
    kz2 = C[:, 1] ** 2 + C[:, 2] ** 2
    assert ((kz2 - 1) % np.abs(C[:, 0]) == 0).all()                     # 反演後的曲率 (|kz|² − 1)/k 是整數
    O, A, B, chains = pappus()
    for ch in chains:
        for n in range(1, 12):
            k_, x, y = ch[n]
            assert abs(y / k_ - n * 2 / k_) < 1e-8 * max(1, n), (n, y / k_, 2 * n / k_)   # 中心高度 = n × 直徑
    caps = sphere_caps(60)
    big = [c for c in caps if abs(c[2]) < 3]
    for i in range(4):
        for j in range(i + 1, 4):
            ang = math.acos(np.clip(big[i][0] @ big[j][0], -1, 1))
            assert abs(ang - big[i][1] - big[j][1]) < 1e-9
    g += 1
    print(f"gasket_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
