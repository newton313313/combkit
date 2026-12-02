# 由 combkit/tools/sync_from_etudiant.py 從 etudiant/topics/hatcher_ch01 的 codes/utils/hcore.py 複製；請改那份再同步。
r"""
hcore.py —— Hatcher《Algebraic Topology》第 0–1 章：研究生 58 支演示選出的 H01–H08 的數學（純 Python，不 import manim）

（相對路徑以 manim\\projects\\etudiant\\topics\\hatcher_ch01\\codes\\ 為基準。）
來源：研究生的演示 student\\ch0_demos\\*.py、student\\ch1_demos\\*.py（演示代號 d01…g22 寫在每個函式旁）。
群論的工具（字、Smith 標準形、Tietze 化簡、數同態、Wirtinger）和 student\\ch1_demos\\fg.py（2026-11-14 重建版）是同一套算法；
多邊形的頂點類與 χ 可另外和 manim\\projects\\hatcher_at\\codes\\utils\\at_cells.py 的 polygon_surface 對照（check() 第 2 項，找得到就比）。
每個上畫面的數字在 check() 裡用兩種以上獨立的算法核對，並和 sage_check\\hcore_sage.json（SageMath 10.9）比對；check() 約 10 秒。
    python utils/hcore.py            自我測試
    python utils/hcore.py --summary  另外印出 screen_numbers()

API（場景代理人只讀這一段）——
一、字與群表現（字 = 整數串列，生成元 k ≥ 1、反元素 −k）
  inv(w)、reduce(w)、cyclic_reduce(w)、power(w, k)、comm(x, y) = xyx⁻¹y⁻¹
  word_tex(w, letters="ab…") → "aba^{-1}b^{-1}"（連續同字母寫成冪；空字 "1"）；word_str(w)（Unicode 上標）
  smith(M)（Smith 標準形對角線，含 1）、abelianize(n, rels) → (秩, [撓係數])、ab_tex(n, rels) → r"\mathbb Z^2\oplus\mathbb Z_2"
  simplify(n, rels) → (n', rels')（Tietze）、count_homs(n, rels, G)、wirtinger(curves, seed=0) → (弧數, 關係式, 交叉點)
  有限群 G = (元素, 乘法表, 反元素)，單位元編號 0：sym(n)、alt(n)、cyclic(n)、dihedral(n)、q8()
  frobenius_orientable(G, g)、frobenius_nonorientable(G, h)（用 IRREPS 的維數與 Frobenius–Schur 指標）
二、胞腔、χ、同調
  chi(cells)；surface_word(g)、nonorientable_word(h)（(字母, ±1) 串列）；polygon_surface(word, method="uf"|"bfs") → dict(V, E, F, chi, classes)
  polygon_corners(n)（正 n 邊形頂點，第 0 條邊在上方）
  homology(cells, bd) → [(Betti, [撓係數]), …]（Smith）、betti_Q(cells, bd)（numpy 秩）；cw_X_with_disks(n)、cw_necklace(n)、
  cw_wedge(circles, spheres)、cw_S2_mod_S0()、cw_S2_plus_arc()、cw_beads_on_circle(n)
三、H01 形變收縮
  annulus_retract(P, t)（d01）、punct_square_retract(P, t)（e01，正方形中心挖洞往邊界推）
  comb_teeth(Q)（分母 ≤ Q 的有理數，排好）、comb_state(x, y, t1, t2)、comb_pieces(eps, Q, method="fraction"|"totient")
四、H02 胞腔
  delaunay(k, seed=15) → (點, 三角形)；delaunay_vef(k, method="count"|"hull") → (v, e, f)（f 含外面那一塊）
  hopf_fibre(eta, phi, n=160)（S³ 的纖維，立體投影到 ℝ³，N×3）；hopf_map(z1, z2)；HOPF_PAIR = ((1.0, 0.3), (1.9, 2.2))
  linking_gauss(c1, c2)、linking_crossings(c1, c2)（投影交叉點符號和的一半）
五、H03 判準：（cw_* 見二）；v_angle(t, u)（e10 Prop 0.19 的 k_tu 轉角）、V_ALPHA_MAX = 1.5π
六、H04 提升
  loop_angle(n, coeffs, s)（f02）、lift_unwrap(theta)、winding_integral(z)
  FTA_COEFFS（f03 的 5 次多項式）、fta_roots()、fta_winding(r, method="unwrap"|"roots")
  bu_f(x)（f05 的「溫度、氣壓」，種子 3）、bu_equator_winding(method)、bu_pair() → (x*, f(x*))
  tetra_label(x)（四面體四面）、ls_labels(x)（g03 的三個閉集，種子 2）、ls_pair() → (x*, 集合編號)
  view(P, azim, elev)（3D → (x, y, 深度)，深度 > 0 朝向觀者；畫圖用）
七、H05 自由積與 van Kampen
  psl2_word_count(L, method="matrix"|"formula")、farey_triangles(depth) → [(a, b, c)]（Fraction 或 None = ∞）、farey_count(depth, method)
  to_disk(x)（ℝ ∪ ∞ → 單位圓上的點，Cayley 變換）
  PRESENT：命名表現 {"T2", "K", "RP2", "M2", "F2", "Z2", "Borromean_std", "X_tbt", "BS12", "Mg1"…} → (n, rels)
  link_curves(name)（g07："unlink"、"hopf"、"solomon"、"borromean"）
八、H06 紐結與耳環
  torus_knot(m, n, N)（g08）、knot_hom_counts(m, n, G, method="wirtinger"|"presentation"|"powers")
  earring_word(n) = [a₁,a₂][a₁,a₃]…[a₁,a_n]（約化）、EARRING 圓：中心 (1/n, 0)、半徑 1/n
九、H07 覆蓋
  tree_words(depth)、tree_pos(w, lam=0.47)（f07）、reduced_word_count(n, method)
  transitive_pairs(n)、subgroup_count(n, method="enum"|"hall")、class_count(n, method="canon"|"burnside")、cover_reps(n)、is_normal_pair(p)
  monodromy() → dict(fibre, La, Lb, Lab, group_order, base_path, tracks)（g16：z³ − 3z）
  SCHREIER_PERMS（固定的 7 葉覆蓋）、schreier_tree(perms) → (樹邊, 生成元邊)
十、H08 作用與 K(G,1)
  plate_sdf(x, y, kind="M11"|"M3")、plate_holes(kind)、plate_outlines(kind, n)（等高線，折線串列）
  commuting_pairs(G)、free_classes(G, method="orbits"|"burnside")、bs_tree(radius)、bs_spot(level, r)
screen_numbers()：每一個上畫面的數字（dict，鍵見 plan.md §3）；check()
"""
from __future__ import annotations

import functools
import itertools
import json
import math
import pathlib
import sys
import time
from collections import Counter
from fractions import Fraction
from math import factorial, gcd

import numpy as np

PI = math.pi
SUP = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")


# =============================================================================
# 一、字與群表現
# =============================================================================
def inv(w):
    return [-x for x in reversed(w)]


def reduce(w):
    out = []
    for x in w:
        x = int(x)
        if out and out[-1] == -x:
            out.pop()
        elif x:
            out.append(x)
    return out


def cyclic_reduce(w):
    w = reduce(w)
    i, j = 0, len(w) - 1
    while i < j and w[i] == -w[j]:
        i += 1
        j -= 1
    return w[i:j + 1]


def power(w, k):
    return list(w) * k if k >= 0 else inv(w) * (-k)


def comm(x, y):
    return reduce(list(x) + list(y) + inv(x) + inv(y))


def _runs(w):
    i = 0
    while i < len(w):
        j = i
        while j < len(w) and w[j] == w[i]:
            j += 1
        yield abs(w[i]), (j - i) * (1 if w[i] > 0 else -1)
        i = j


def word_tex(w, letters="abcdefghijklmnopqrstuvwxyz"):
    if not w:
        return "1"
    out = []
    for g, e in _runs(list(w)):
        name = letters[g - 1] if g <= len(letters) else f"x_{{{g}}}"
        out.append(name if e == 1 else f"{name}^{{{e}}}")
    return "".join(out)


def word_str(w, letters="abcdefghijklmnopqrstuvwxyz"):
    if not w:
        return "1"
    return "".join((letters[g - 1] if g <= len(letters) else f"x{g}") + ("" if e == 1 else str(e).translate(SUP))
                   for g, e in _runs(list(w)))


def smith(M):
    """Smith 標準形的對角線（整除鏈，含 1，0 在最後）。"""
    A = [[int(x) for x in row] for row in M]
    if not A or not A[0]:
        return []
    m, n = len(A), len(A[0])
    diag, r = [], 0
    while r < min(m, n):
        cand = [(abs(A[i][j]), i, j) for i in range(r, m) for j in range(r, n) if A[i][j]]
        if not cand:
            break
        _, i, j = min(cand)
        A[r], A[i] = A[i], A[r]
        for row in A:
            row[r], row[j] = row[j], row[r]
        while True:
            p = A[r][r]
            bad = next((i for i in range(r + 1, m) if A[i][r] % p), None)
            if bad is not None:
                q = A[bad][r] // p
                A[bad] = [a - q * b for a, b in zip(A[bad], A[r])]
                A[r], A[bad] = A[bad], A[r]
                continue
            bad = next((j for j in range(r + 1, n) if A[r][j] % p), None)
            if bad is not None:
                q = A[r][bad] // p
                for row in A:
                    row[bad] -= q * row[r]
                for row in A:
                    row[r], row[bad] = row[bad], row[r]
                continue
            for i in range(r + 1, m):
                q = A[i][r] // p
                A[i] = [a - q * b for a, b in zip(A[i], A[r])]
            for j in range(r + 1, n):
                q = A[r][j] // p
                for row in A:
                    row[j] -= q * row[r]
            bad = next((i for i in range(r + 1, m) if any(A[i][j] % p for j in range(r + 1, n))), None)
            if bad is None:
                break
            A[r] = [a + b for a, b in zip(A[r], A[bad])]
        diag.append(abs(A[r][r]))
        r += 1
    return diag + [0] * (min(m, n) - len(diag))


def exp_matrix(n, rels):
    return [[sum((1 if x > 0 else -1) for x in r if abs(x) == g) for g in range(1, n + 1)] for r in rels]


def abelianize(n, rels):
    rels = [r for r in rels if r]
    if n == 0:
        return 0, []
    if not rels:
        return n, []
    d = [x for x in smith(exp_matrix(n, rels)) if x]
    return n - len(d), [x for x in d if x > 1]


def ab_tex(n, rels):
    rk, tors = abelianize(n, rels)
    parts = ([r"\mathbb Z"] if rk == 1 else [rf"\mathbb Z^{{{rk}}}"] if rk > 1 else []) + [rf"\mathbb Z_{{{t}}}" for t in tors]
    return r"\oplus ".join(parts) or "0"


def _canon(r):
    return min(tuple(w[k:] + w[:k]) for w in (r, inv(r)) for k in range(len(w)))


def _clean(rels):
    seen, out = set(), []
    for r in rels:
        r = cyclic_reduce(r)
        if r and _canon(r) not in seen:
            seen.add(_canon(r))
            out.append(r)
    return out


def simplify(n, rels, max_len=600):
    """Tietze 化簡：某生成元在某關係式裡只出現一次就解出來代掉（挑長度增加最少的）。"""
    rels = _clean([list(map(int, r)) for r in rels])
    alive = list(range(1, n + 1))
    while True:
        occ = Counter(abs(x) for r in rels for x in r)
        best = None
        for ri, r in enumerate(rels):
            for g, c in Counter(abs(x) for x in r).items():
                if c == 1:
                    key = ((len(r) - 2) * (occ[g] - 1), len(r), g)
                    if best is None or key < best[0]:
                        best = (key, ri, g)
        if best is None:
            break
        _, ri, g = best
        r = rels[ri]
        k = next(i for i, x in enumerate(r) if abs(x) == g)
        rot = r[k:] + r[:k]
        expr = inv(rot[1:]) if rot[0] > 0 else reduce(rot[1:])
        ie = inv(expr)
        new = [[y for x in s for y in (expr if x == g else ie if x == -g else [x])] for i, s in enumerate(rels) if i != ri]
        if any(len(cyclic_reduce(s)) > max_len for s in new):
            break
        rels = _clean(new)
        alive.remove(g)
    ren = {g: i + 1 for i, g in enumerate(alive)}
    return len(alive), sorted(([(1 if x > 0 else -1) * ren[abs(x)] for x in r] for r in rels), key=lambda r: (len(r), r))


def count_homs(n, rels, G):
    """|Hom(⟨x₁…x_n | rels⟩, G)|：小的向量化窮舉，大的回溯＋傳播。"""
    _, table, invs = G
    N = len(table)
    rels = [r for r in (cyclic_reduce(list(map(int, r))) for r in rels) if r]
    if n == 0:
        return 1
    if not rels:
        return N ** n
    if N ** n <= 1_500_000:
        idx = np.indices((N,) * n).reshape(n, -1)
        ok = np.ones(idx.shape[1], bool)
        for r in rels:
            cur = np.zeros(idx.shape[1], dtype=np.int64)
            for x in r:
                g = idx[abs(x) - 1]
                cur = table[cur, g if x > 0 else invs[g]]
            ok &= cur == 0
        return int(ok.sum())
    weight = Counter(abs(x) - 1 for r in rels for x in r)

    def ev(w, a):
        c = 0
        for x in w:
            g = a[abs(x) - 1]
            c = table[c, g if x > 0 else invs[g]]
        return int(c)

    def rec(a):
        a = list(a)
        changed = True
        while changed:
            changed = False
            for r in rels:
                unk = Counter(abs(x) - 1 for x in r if a[abs(x) - 1] < 0)
                if not unk:
                    if ev(r, a):
                        return 0
                elif len(unk) == 1 and next(iter(unk.values())) == 1:
                    g = next(iter(unk))
                    k = next(i for i, x in enumerate(r) if abs(x) - 1 == g)
                    rot = r[k:] + r[:k]
                    val = ev(rot[1:], a)
                    a[g] = int(invs[val]) if rot[0] > 0 else val
                    changed = True
        free = [g for g in range(n) if a[g] < 0]
        if not free:
            return 1
        g = max(free, key=lambda h: weight[h])
        return sum(rec(a[:g] + [v] + a[g + 1:]) for v in range(N))

    return rec([-1] * n)


# ---------------------------------------------------------------- 有限群
def _group(elts, mul):
    idx = {e: i for i, e in enumerate(elts)}
    table = np.array([[idx[mul(a, b)] for b in elts] for a in elts], dtype=np.int64)
    invs = np.array([int(np.nonzero(table[i] == 0)[0][0]) for i in range(len(elts))], dtype=np.int64)
    return list(elts), table, invs


def _pmul(p, q):
    return tuple(p[q[i]] for i in range(len(q)))


def _parity(p):
    return sum(len(c) - 1 for c in _cycles(p)) % 2


def _cycles(p):
    seen, out = set(), []
    for i in range(len(p)):
        if i not in seen:
            c, j = [], i
            while j not in seen:
                seen.add(j)
                c.append(j)
                j = p[j]
            out.append(c)
    return out


@functools.lru_cache(maxsize=None)
def sym(n):
    return _group(list(itertools.permutations(range(n))), _pmul)


@functools.lru_cache(maxsize=None)
def alt(n):
    return _group([p for p in itertools.permutations(range(n)) if _parity(p) == 0], _pmul)


@functools.lru_cache(maxsize=None)
def cyclic(n):
    return _group(list(range(n)), lambda a, b: (a + b) % n)


def perm_group(gens):
    gens = [tuple(g) for g in gens]
    e = tuple(range(len(gens[0])))
    elts, seen, todo = [e], {e}, [e]
    while todo:
        x = todo.pop(0)
        for g in gens:
            y = _pmul(x, g)
            if y not in seen:
                seen.add(y)
                elts.append(y)
                todo.append(y)
    return _group(elts, _pmul)


@functools.lru_cache(maxsize=None)
def dihedral(n):
    return perm_group([tuple((i + 1) % n for i in range(n)), tuple((-i) % n for i in range(n))])


@functools.lru_cache(maxsize=None)
def q8():
    tab = {(0, 0): (1, 0), (0, 1): (1, 1), (0, 2): (1, 2), (0, 3): (1, 3), (1, 0): (1, 1), (1, 1): (-1, 0),
           (1, 2): (1, 3), (1, 3): (-1, 2), (2, 0): (1, 2), (2, 1): (-1, 3), (2, 2): (-1, 0), (2, 3): (1, 1),
           (3, 0): (1, 3), (3, 1): (1, 2), (3, 2): (-1, 1), (3, 3): (-1, 0)}
    elts = [(s, u) for u in range(4) for s in (1, -1)]
    return _group(elts, lambda a, b: (a[0] * b[0] * tab[a[1], b[1]][0], tab[a[1], b[1]][1]))


# 不可約表示：(維數, Frobenius–Schur 指標)（g21 的資料；check 用 Σ dim² = |G| 與 Sage 的特徵標表核對）
IRREPS = {"S3": [(1, 1), (1, 1), (2, 1)], "D4": [(1, 1)] * 4 + [(2, 1)], "Q8": [(1, 1)] * 4 + [(2, -1)],
          "A4": [(1, 1), (1, 0), (1, 0), (3, 1)], "S4": [(1, 1), (1, 1), (2, 1), (3, 1), (3, 1)],
          "A5": [(1, 1), (3, 1), (3, 1), (4, 1), (5, 1)]}
GROUPS = {"S3": lambda: sym(3), "D4": lambda: dihedral(4), "Q8": q8, "A4": lambda: alt(4), "S4": lambda: sym(4),
          "A5": lambda: alt(5)}


def frobenius_orientable(name, g):
    """|Hom(π₁M_g, G)| = |G|^{2g−1} Σ_χ χ(1)^{2−2g}。"""
    n = len(GROUPS[name]()[0])
    return Fraction(n) ** (2 * g - 1) * sum(Fraction(d) ** (2 - 2 * g) for d, _ in IRREPS[name])


def frobenius_nonorientable(name, h):
    """|Hom(π₁N_h, G)| = |G|^{h−1} Σ_χ ν(χ)^h χ(1)^{2−h}。"""
    n = len(GROUPS[name]()[0])
    return Fraction(n) ** (h - 1) * sum(Fraction(nu) ** h * Fraction(d) ** (2 - h) for d, nu in IRREPS[name])


# ---------------------------------------------------------------- Wirtinger（g07、g08）
def _rotation(seed):
    Q, R = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    Q = Q * np.sign(np.diag(R))
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1
    return Q


def wirtinger(curves, seed=0):
    """閉合 3D 折線（不重複首點）→ (弧數, Wirtinger 關係式, 交叉點)。隨機旋轉（種子 seed）後往 xy 平面投影。"""
    Q = _rotation(seed)
    polys = [np.asarray(c, float) @ Q.T for c in curves]
    A = np.vstack([P for P in polys])
    B = np.vstack([np.roll(P, -1, 0) for P in polys])
    comp = np.concatenate([np.full(len(P), i) for i, P in enumerate(polys)])
    kk = np.concatenate([np.arange(len(P)) for P in polys])
    lens = np.array([len(P) for P in polys])
    d = B[:, :2] - A[:, :2]
    cross = []
    for i in range(len(A)):
        j = np.arange(i + 1, len(A))
        L = lens[comp[i]]
        adj = (comp[j] == comp[i]) & (((kk[j] - kk[i]) % L == 1) | ((kk[i] - kk[j]) % L == 1))
        j = j[~adj]
        if not j.size:
            continue
        r, s = d[i], d[j]
        den = r[0] * s[:, 1] - r[1] * s[:, 0]
        qp = A[j, :2] - A[i, :2]
        with np.errstate(divide="ignore", invalid="ignore"):
            t = (qp[:, 0] * s[:, 1] - qp[:, 1] * s[:, 0]) / den
            u = (qp[:, 0] * r[1] - qp[:, 1] * r[0]) / den
        ok = (np.abs(den) > 1e-14) & (t >= 0) & (t < 1) & (u >= 0) & (u < 1)
        for jj, tt, uu in zip(j[ok], t[ok], u[ok]):
            zi = A[i, 2] + tt * (B[i, 2] - A[i, 2])
            zj = A[jj, 2] + uu * (B[jj, 2] - A[jj, 2])
            over, opos, under, upos = (i, kk[i] + tt, jj, kk[jj] + uu) if zi > zj else (jj, kk[jj] + uu, i, kk[i] + tt)
            o, un = d[over], d[under]
            cross.append((int(comp[under]), float(upos), int(comp[over]), float(opos), 1 if o[0] * un[1] - o[1] * un[0] > 0 else -1))
    under_at = {c: sorted(x[1] for x in cross if x[0] == c) for c in range(len(polys))}
    base, arcs = {}, 0
    for c in range(len(polys)):
        base[c], arcs = arcs, arcs + max(1, len(under_at[c]))
    rels = []
    for c, upos, oc, opos, sg in cross:
        us, uo = under_at[c], under_at[oc]
        k = us.index(upos)
        xj = base[oc] + (int(np.searchsorted(uo, opos)) % len(uo) + 1 if uo else 1)
        rels.append([sg * xj, base[c] + k + 1, -sg * xj, -(base[c] + (k + 1) % len(us) + 1)])
    return arcs, rels, cross


# =============================================================================
# 二、胞腔、χ、同調
# =============================================================================
def chi(cells):
    return sum((-1) ** k * c for k, c in enumerate(cells))


def surface_word(g):
    return [w for i in range(1, g + 1) for w in ((f"a{i}", 1), (f"b{i}", 1), (f"a{i}", -1), (f"b{i}", -1))]


def nonorientable_word(h):
    return [w for i in range(1, h + 1) for w in ((f"a{i}", 1), (f"a{i}", 1))]


def _edge_ends(word, i):
    n = len(word)
    return (i, (i + 1) % n) if word[i][1] == 1 else ((i + 1) % n, i)


def polygon_surface(word, method="uf"):
    """多邊形依邊字黏合（e02）：角 i = 第 i 條邊的起點。method "uf"＝聯集–查找（研究生），"bfs"＝角的認同圖做廣度優先。"""
    n = len(word)
    pairs = []
    first = {}
    for i, (L, _) in enumerate(word):
        if L in first:
            (s0, e0), (s1, e1) = _edge_ends(word, first[L]), _edge_ends(word, i)
            pairs += [(s0, s1), (e0, e1)]
        else:
            first[L] = i
    if method == "uf":
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for a, b in pairs:
            parent[find(a)] = find(b)
        groups = {}
        for v in range(n):
            groups.setdefault(find(v), []).append(v)
        classes = sorted(groups.values())
    else:
        nb = {v: set() for v in range(n)}
        for a, b in pairs:
            nb[a].add(b)
            nb[b].add(a)
        seen, classes = set(), []
        for v in range(n):
            if v not in seen:
                comp, todo = [], [v]
                seen.add(v)
                while todo:
                    x = todo.pop()
                    comp.append(x)
                    for y in nb[x] - seen:
                        seen.add(y)
                        todo.append(y)
                classes.append(sorted(comp))
        classes.sort()
    V, E = len(classes), len(first)
    return dict(V=V, E=E, F=1, chi=V - E + 1, classes=classes)


def polygon_corners(n, radius=1.0):
    """正 n 邊形頂點（逆時針；第 0 條邊在正上方，和 e02 的畫法一樣）。"""
    ang = PI / 2 - 2 * PI * (np.arange(n) - 0.5) / n
    return radius * np.c_[np.cos(ang), np.sin(ang)]


def homology(cells, bd):
    """胞腔同調 H_k（整係數）：Betti 數與撓係數。bd[k] = ∂_k 的矩陣（C_k → C_{k−1}，形狀 c_{k−1} × c_k）。"""
    out = []
    ranks, tors = {}, {}
    for k in range(1, len(cells)):
        M = np.asarray(bd.get(k, np.zeros((cells[k - 1], cells[k]))), int)
        d = [x for x in smith(M.tolist()) if x] if M.size else []
        ranks[k], tors[k] = len(d), [x for x in d if x > 1]
    for k in range(len(cells)):
        out.append((cells[k] - ranks.get(k, 0) - ranks.get(k + 1, 0), tors.get(k + 1, [])))
    return out


def betti_Q(cells, bd):
    r = {k: (int(np.linalg.matrix_rank(np.asarray(bd[k], float))) if k in bd and np.asarray(bd[k]).size else 0)
         for k in range(1, len(cells) + 1)}
    return tuple(cells[k] - r.get(k, 0) - r.get(k + 1, 0) for k in range(len(cells)))


def cw_X_with_disks(n):
    """例 0.9 的 X：環面＋n 個經向圓盤（d12 的胞腔結構）：n 個 0-胞、n 條經線弧＋n 個經圓、n 塊環面＋n 個圓盤。"""
    cells = [n, 2 * n, 2 * n]
    D1 = np.zeros((n, 2 * n), int)
    for i in range(n):
        D1[(i + 1) % n, i] += 1
        D1[i, i] -= 1
    D2 = np.zeros((2 * n, 2 * n), int)
    for i in range(n):
        D2[n + (i + 1) % n, i] += 1
        D2[n + i, i] -= 1
        D2[n + i, n + i] = 1
    return cells, {1: D1, 2: D2}


def cw_necklace(n):
    """Y：n 顆珠子，相鄰相切。n 個切點、每顆珠子一條弧（點 i → i+1）、每顆珠子一個 2-胞（沿弧來回黏，邊界 0）。"""
    D1 = np.zeros((n, n), int)
    for i in range(n):
        D1[(i + 1) % n, i] += 1
        D1[i, i] -= 1
    return [n, n, n], {1: D1, 2: np.zeros((n, n), int)}


def cw_wedge(circles, spheres):
    return [1, circles, spheres], {1: np.zeros((1, circles), int), 2: np.zeros((circles, spheres), int)}


def cw_S2_mod_S0():
    """S²/S⁰：一個 0-胞（兩極黏起來）、經線 B 變成迴圈、一個 2-胞沿 B·B⁻¹ 黏。"""
    return [1, 1, 1], {1: np.zeros((1, 1), int), 2: np.array([[1 - 1]])}


def cw_S2_plus_arc():
    """X = S² ∪ 外面的弧 A：0-胞 N、S；1-胞 B（球面上的經線）、A；2-胞沿 B·B⁻¹。"""
    return [2, 2, 1], {1: np.array([[-1, -1], [1, 1]]), 2: np.array([[0], [0]])}


def cw_beads_on_circle(n):
    """d12：圓上 n 個點各黏一個 S²（黏貼映射是常值）：n 個 0-胞、n 段弧、n 個 2-胞。"""
    D1 = np.zeros((n, n), int)
    for i in range(n):
        D1[(i + 1) % n, i] += 1
        D1[i, i] -= 1
    return [n, n, n], {1: D1, 2: np.zeros((n, n), int)}


# =============================================================================
# 三、H01：形變收縮（d01、e01、e09）
# =============================================================================
def annulus_retract(P, t):
    """d01：f_t(p) = p[(1−t) + t/|p|]，粗 O（1 ≤ r ≤ 2）收縮到細 O（r = 1）。"""
    P = np.asarray(P, float)
    return P * ((1 - t) + t / np.linalg.norm(P, axis=-1, keepdims=True))


def punct_square_retract(P, t):
    """e01：單位正方形挖掉中心 c，從 c 往邊界徑向推（sup 範數）：f_t(p) = (1−t)p + t·b(p)。"""
    P = np.asarray(P, float)
    c = np.array([0.5, 0.5])
    b = c + 0.5 * (P - c) / np.abs(P - c).max(axis=-1, keepdims=True)
    return (1 - t) * P + t * b


@functools.lru_cache(maxsize=None)
def comb_teeth(Q):
    return tuple(sorted({Fraction(p, q) for q in range(1, Q + 1) for p in range(q + 1)}))


def comb_state(x, y, t1, t2):
    """e09：先把齒壓下（t1），再把底邊滑到 0（t2）。(0, 0) 全程不動。"""
    return np.asarray(x) * (1 - t2), np.asarray(y) * (1 - t1)


def comb_pieces(eps, Q, method="fraction", p=(0.0, 0.5)):
    """梳子空間 X（齒的分母 ≤ Q）與 B(p, ε) 的交有幾段（e09）。"""
    if method == "fraction":
        cnt = 0
        for r in comb_teeth(Q):
            r = float(r)
            if abs(r - p[0]) < eps and (1 - r) > p[1] - math.sqrt(max(eps ** 2 - (r - p[0]) ** 2, 0)):
                cnt += 1
        return cnt
    # 第二種：直接數既約分數 a/q ∈ [0, ε)（p = (0, ½)、ε ≤ ½ 時條件 1 − r > ½ − √(ε² − r²) 自動成立）
    assert p == (0.0, 0.5) and eps <= 0.5
    return 1 + sum(1 for q in range(1, Q + 1) for a in range(1, q + 1) if gcd(a, q) == 1 and a < eps * q)


# =============================================================================
# 四、H02：胞腔（e02、e11、e03）
# =============================================================================
@functools.lru_cache(maxsize=None)
def _pts15(seed=15):
    return np.random.default_rng(seed).uniform(-1, 1, (60, 2))


def delaunay(k, seed=15):
    from scipy.spatial import Delaunay
    P = _pts15(seed)[:k]
    return P, Delaunay(P).simplices


def delaunay_vef(k, method="count", seed=15):
    P, T = delaunay(k, seed)
    if method == "count":
        E = {frozenset(e) for a, b, c in T for e in ((a, b), (b, c), (a, c))}
        return k, len(E), len(T) + 1
    from scipy.spatial import ConvexHull
    h = len(ConvexHull(P).vertices)
    return k, 3 * k - 3 - h, 2 * k - 1 - h


HOPF_PAIR = ((1.0, 0.3), (1.9, 2.2))


def hopf_fibre(eta, phi, n=160):
    """e03：S³ 上 h⁻¹(η, φ) = {e^{iψ}(cos η/2, e^{iφ} sin η/2)}，立體投影（從 z₂ = i）到 ℝ³。"""
    psi = np.linspace(0, 2 * PI, n, endpoint=False)
    z1 = np.cos(eta / 2) * np.exp(1j * psi)
    z2 = np.sin(eta / 2) * np.exp(1j * (psi + phi))
    dd = 1 - z2.imag
    return np.c_[z1.real / dd, z1.imag / dd, z2.real / dd]


def hopf_map(z1, z2):
    w = 2 * z1 * np.conj(z2)
    return np.c_[w.real, w.imag, np.abs(z1) ** 2 - np.abs(z2) ** 2]


def linking_gauss(A, B):
    """閉合折線（不重複首點）的 Gauss 環繞積分（中點法）。"""
    dA, dB = np.roll(A, -1, 0) - A, np.roll(B, -1, 0) - B
    mA, mB = A + dA / 2, B + dB / 2
    r = mA[:, None, :] - mB[None, :, :]
    cr = np.cross(dA[:, None, :], dB[None, :, :])
    return float((np.einsum("ijk,ijk->ij", r, cr) / np.linalg.norm(r, axis=2) ** 3).sum() / (4 * PI))


def linking_crossings(A, B, seed=3):
    """第二種算法：隨機方向投影，兩條曲線之間交叉點的符號和的一半（符號照 wirtinger 的 sg；2026-11-16 起和 linking_gauss 同號，之前多了一個負號）。"""
    _, _, cross = wirtinger([A, B], seed)
    s = 0
    for c, _, oc, _, sg in cross:
        if c != oc:
            s += sg
    return s / 2


# =============================================================================
# 五、H03：e10 的 k_tu
# =============================================================================
V_ALPHA_MAX = 1.5 * PI


def v_alpha(t):
    return V_ALPHA_MAX * np.sin(PI * np.asarray(t)) ** 2


def v_angle(t, u):
    """Prop 0.19 證明中 k_tu 的轉角：V 下方（u ≤ |2t−1|）與 u 無關，上方與 t 無關。"""
    t, u = np.asarray(t, float), np.asarray(u, float)
    return np.where(u <= np.abs(2 * t - 1), v_alpha(t), v_alpha((1 - u) / 2))


# =============================================================================
# 六、H04：提升與三個推論（f02、f03、f05、g03）
# =============================================================================
LIFT_COEFFS = (0.9, -0.6, 0.4)


def loop_angle(n, coeffs, s):
    s = np.asarray(s, float)
    return 2 * PI * n * s + sum(a * np.sin(2 * PI * (k + 1) * s) for k, a in enumerate(coeffs))


def lift_unwrap(theta):
    th = np.asarray(theta, float)
    return np.unwrap(np.arctan2(np.sin(th), np.cos(th))) / (2 * PI)


def winding_integral(z):
    """(1/2πi)∮dz/z（梯形法）。"""
    z = np.asarray(z, complex)
    dz = np.diff(z)
    return float((np.sum(dz * (1 / z[1:] + 1 / z[:-1]) / 2) / (2j * PI)).real)


FTA_COEFFS = (1, 0, -1.2 + 0.4j, 0.3, 0.8j, -0.5 + 0.2j)


def fta_roots():
    return np.roots(FTA_COEFFS)


def fta_winding(r, method="unwrap", n=4000):
    if method == "roots":
        return int(np.sum(np.abs(fta_roots()) < r))
    s = np.linspace(0, 1, n)
    w = np.polyval(FTA_COEFFS, r * np.exp(2j * PI * s))
    return int(round(np.diff(np.unwrap(np.angle(w))).sum() / (2 * PI)))


def _rand_field(seed, k, m, scale):
    rng = np.random.default_rng(seed)
    W = rng.normal(size=(k, m, 3)) * scale
    ph = rng.uniform(0, 2 * PI, (k, m)) if k == 2 else rng.uniform(0, 7, (k, m))
    amp = rng.normal(size=(k, m))
    return W, ph, amp


_BU = _rand_field(3, 2, 6, 1.6)


def bu_f(x):
    """f05 的 f: S² → ℝ²（「溫度、氣壓」，研究生的 make_f(3)）。"""
    W, ph, amp = _BU
    x = np.asarray(x, float)
    return np.stack([np.sum(amp[k] * np.cos(x @ W[k].T + ph[k]), axis=-1) for k in range(2)], axis=-1)


def sph(th, ph):
    return np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], axis=-1)


def bu_equator_winding(method="unwrap"):
    if method == "unwrap":
        s = np.linspace(0, 1, 4000)
        eta = sph(PI / 2 + 0 * s, 2 * PI * s)
        g = bu_f(eta) - bu_f(-eta)
        return int(round(np.diff(np.unwrap(np.arctan2(g[:, 1], g[:, 0]))).sum() / (2 * PI)))
    s = np.linspace(0, 1, 9001)
    eta = sph(PI / 2 + 0 * s, 2 * PI * s)
    g = bu_f(eta) - bu_f(-eta)
    return int(round(winding_integral(g[:, 0] + 1j * g[:, 1])))


@functools.lru_cache(maxsize=None)
def bu_pair():
    """f(x) = f(−x) 的點：格點找 |g| 最小，再用 Newton（scipy fsolve）收斂。回傳 (x*, f(x*))。"""
    from scipy.optimize import fsolve
    th, ph = np.meshgrid(np.linspace(0.02, PI / 2, 120), np.linspace(0, 2 * PI, 240, endpoint=False))
    X = sph(th, ph)
    g = np.linalg.norm(bu_f(X) - bu_f(-X), axis=-1)
    i = np.unravel_index(g.argmin(), g.shape)
    sol = fsolve(lambda a: (bu_f(sph(*a)) - bu_f(-sph(*a))), [th[i], ph[i]], xtol=1e-14)
    x = sph(*sol)
    if x[2] < 0:
        x = -x
    return tuple(float(v) for v in x), tuple(float(v) for v in bu_f(x))


def bu_pair_nelder():
    """第二種算法（研究生的做法）：Nelder–Mead 從多個起點最小化 |f(x) − f(−x)|²，取最好的。"""
    from scipy.optimize import minimize
    best = None
    for start in np.random.default_rng(1).uniform([0, 0], [PI, 2 * PI], (24, 2)):
        res = minimize(lambda a: np.sum((bu_f(sph(*a)) - bu_f(-sph(*a))) ** 2), start, method="Nelder-Mead",
                       options=dict(xatol=1e-12, fatol=1e-20, maxiter=4000))
        if best is None or res.fun < best.fun:
            best = res
    return sph(*best.x), math.sqrt(best.fun)


TETRA = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / math.sqrt(3)


def tetra_label(x):
    return np.asarray(x) @ TETRA.T


_LS = _rand_field(2, 3, 7, 2.1)


def ls_field(x):
    W, ph, amp = _LS
    x = np.asarray(x, float)
    return np.stack([(amp[k] * np.cos(x @ W[k].T + ph[k])).sum(-1) for k in range(3)], -1)


def ls_labels(x):
    """g03 的三個閉集 A₀, A₁, A₂：x 屬於 A_k ⇔ 第 k 個函數最大（種子 2）。"""
    return ls_field(x).argmax(-1)


@functools.lru_cache(maxsize=None)
def ls_pair(Nt=120, Np=240):
    """Borsuk–Ulam 用在 f = (d₁, d₂)（到 A₁、A₂ 的距離）：找 f(x) = f(−x) 的格點，回傳 (x*, 同在的集合)。"""
    from scipy.spatial import cKDTree
    th = (np.arange(Nt) + .5) * PI / Nt
    ph = np.arange(Np) * 2 * PI / Np
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    X = sph(TH, PH)
    anti = lambda a: np.roll(a[::-1], Np // 2, axis=1)  # noqa: E731
    lab = ls_labels(X)
    d = np.stack([cKDTree(X[lab == k]).query(X.reshape(-1, 3))[0].reshape(lab.shape) for k in range(3)], -1)
    gap = np.abs(d[..., :2] - anti(d)[..., :2]).sum(-1)
    i = np.unravel_index(gap[:Nt // 2].argmin(), gap[:Nt // 2].shape)
    sets = tuple(k for k in range(3) if max(d[i][k], anti(d)[i][k]) < 0.06)
    both = tuple(int(((lab == k) & (anti(lab) == k)).sum()) // 2 for k in range(3))
    return tuple(float(v) for v in X[i]), sets, both


def view(P, azim, elev):
    """3D → (x, y, 深度)：azim、elev 用度（同 matplotlib view_init），深度 > 0 朝向觀者。"""
    a, e = math.radians(azim), math.radians(elev)
    d = np.array([math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), math.sin(e)])
    r = np.array([-math.sin(a), math.cos(a), 0.0])
    u = np.cross(d, r)
    P = np.asarray(P, float)
    return np.stack([P @ r, P @ u, P @ d], -1)


# =============================================================================
# 七、H05：自由積與 van Kampen（g05、g06、g07）
# =============================================================================
_S = np.array([[0, -1], [1, 0]], dtype=object)
_U = np.array([[1, -1], [1, 0]], dtype=object)


def _pkey(m):
    t = tuple(int(x) for x in m.ravel())
    return max(t, tuple(-x for x in t))


def psl2_word_count(L=12, method="matrix"):
    """ℤ₂*ℤ₃ ≅ PSL₂(ℤ) 的約化字（≤ L 個音節）。matrix：實際乘出來數不同矩陣（g05）；formula：Σ(2^⌊k/2⌋ + 2^⌈k/2⌉)。"""
    if method == "formula":
        return 1 + sum(2 ** (k // 2) + 2 ** ((k + 1) // 2) for k in range(1, L + 1))
    seen = {_pkey(np.eye(2, dtype=int).astype(object))}
    words, total = [(np.array([[1, 0], [0, 1]], dtype=object), 0)], 1
    for _ in range(L):
        new = []
        for m, last in words:
            for g, tag in (((_S, 1),) if last in (0, 2) else ()) + (((_U, 2), (_U @ _U, 2)) if last in (0, 1) else ()):
                c = m @ g
                new.append((c, tag))
                seen.add(_pkey(c))
                total += 1
        words = new
    assert total == len(seen), "有多餘的關係"
    return len(seen)


def farey_triangles(depth=8):
    """Farey 鑲嵌：從 (0, 1, ∞) 出發，跨過每條邊得到新三角形（新頂點 = 中位數 (a+c)/(b+d)）。
    頂點用 (p, q)（∞ = (1, 0)），回傳 [((p,q),(p,q),(p,q)), …]，依層數排列。"""
    root = ((0, 1), (1, 1), (1, 0))
    out = [root]
    frontier = [(root, None)]
    for _ in range(depth):
        nxt = []
        for tri, came in frontier:
            for i in range(3):
                a, b = tri[i], tri[(i + 1) % 3]
                edge = frozenset((a, b))
                if edge == came:
                    continue
                c = tri[(i + 2) % 3]
                # 跨過 ab 邊的另一個三角形：第三頂點 = a ± b，取不是 c 的那一個（Farey 鄰居）
                cand = [(a[0] + b[0], a[1] + b[1]), (a[0] - b[0], a[1] - b[1]), (b[0] - a[0], b[1] - a[1])]
                cand = [((-p, -q) if (q < 0 or (q == 0 and p < 0)) else (p, q)) for p, q in cand]
                new = next(v for v in cand if v != c and v not in (a, b) and v != (0, 0))
                t2 = (a, b, new)
                out.append(t2)
                nxt.append((t2, edge))
        frontier = nxt
    return out


def farey_count(depth=8, method="tree"):
    if method == "formula":
        return 1 + 3 * (2 ** depth - 1)
    return len({frozenset(t) for t in farey_triangles(depth)})


def to_disk(v):
    """(p, q) ∈ P¹(ℚ) → 單位圓上的點（Cayley 變換 z ↦ (z − i)/(z + i)），回傳 (x, y)。"""
    p, q = v
    if q == 0:
        return (1.0, 0.0)
    z = p / q
    w = (z - 1j) / (z + 1j)
    return (w.real, w.imag)


PRESENT = {
    "T2": (2, [[1, 2, -1, -2]]), "K": (2, [[1, 2, 1, -2]]), "RP2": (1, [[1, 1]]),
    "M2": (4, [[1, 2, -1, -2, 3, 4, -3, -4]]), "F2": (2, []), "Z2": (2, [[1, 2, -1, -2]]),
    "Borromean_std": (3, [comm([1], comm([-2], [3])), comm([2], comm([-3], [1]))]),
    "X_tbt": (3, [[3, 2, -3] + inv(comm([1], [2]))]), "BS12": (2, [[2, 1, -2, -1, -1]]),
    "Z2xZ3": (2, [[1, 1], [2, 2, 2], [1, 2, -1, -2]]), "S3": (2, [[1, 1], [2, 2, 2], [1, 2, 1, 2]]),
    "K23": (2, [[1, 1, -2, -2, -2]]), "K34": (2, [[1, 1, 1, -2, -2, -2, -2]]),
    "Z2Z3": (2, [[1, 1], [2, 2, 2]]), "Z3Z4": (2, [[1, 1, 1], [2, 2, 2, 2]]),
}
for _g in (1, 2, 3):
    PRESENT[f"M{_g}"] = (2 * _g, [[y for i in range(_g) for y in comm([2 * i + 1], [2 * i + 2])]])
    PRESENT[f"N{_g}"] = (_g, [[y for i in range(1, _g + 1) for y in (i, i)]])

_T180 = np.linspace(0, 2 * PI, 180, endpoint=False)


def link_curves(name):
    """g07 的四組曲線（閉合折線，180 點）。"""
    t = _T180
    circ = lambda cx=0., r=1.: np.stack([cx + r * np.cos(t), r * np.sin(t), 0 * t], -1)  # noqa: E731
    if name == "circle":
        return [circ()]
    if name == "unlink":
        return [circ(-1.3), circ(1.3)]
    if name == "hopf":
        return [circ(-.55), np.stack([.55 + np.cos(t), 0 * t, np.sin(t)], -1)]
    if name == "solomon":
        return [np.stack([(2 + np.cos(2 * t)) * np.cos(t), (2 + np.cos(2 * t)) * np.sin(t), np.sin(2 * t)], -1),
                np.stack([(2 - np.cos(2 * t)) * np.cos(t), (2 - np.cos(2 * t)) * np.sin(t), -np.sin(2 * t)], -1)]
    if name == "borromean":
        return [np.stack([2 * np.cos(t), np.sin(t), 0 * t], -1), np.stack([0 * t, 2 * np.cos(t), np.sin(t)], -1),
                np.stack([np.sin(t), 0 * t, 2 * np.cos(t)], -1)]
    raise KeyError(name)


def link_homs(name, G, seed=0):
    n, rels, _ = wirtinger(link_curves(name), seed)
    return count_homs(*simplify(n, rels), G)


# =============================================================================
# 八、H06：表現、紐結、耳環（f08、g08、g10）
# =============================================================================
def torus_knot(m, n, N=None, R=2.0, r=0.85):
    """g08：K(m, n) 在半徑 R、r 的環面上，經度方向 m 圈、經圓方向 n 圈（N×3，不重複首點）。"""
    N = N or 60 * (m + n)
    th = np.linspace(0, 2 * PI, N, endpoint=False)
    rho = R + r * np.cos(n * th)
    return np.stack([rho * np.cos(m * th), rho * np.sin(m * th), r * np.sin(n * th)], -1)


def _power_counts(G, k):
    _, table, _ = G
    p = np.zeros(len(table), int)
    for _ in range(k):
        p = table[p, np.arange(len(table))]
    return np.bincount(p, minlength=len(table))


def knot_hom_counts(m, n, G, method="presentation"):
    if method == "presentation":
        return count_homs(2, [power([1], m) + power([2], -n)], G)
    if method == "powers":
        return int(_power_counts(G, m) @ _power_counts(G, n))
    a, rels, _ = wirtinger([torus_knot(m, n)])
    return count_homs(*simplify(a, rels), G)


def earring_word(n):
    w = []
    for k in range(2, n + 1):
        w += comm([1], [k])
    return reduce(w)


# =============================================================================
# 九、H07：覆蓋（f07、f09、g16、f12）
# =============================================================================
TREE_DIRS = {1: (1, 0), -1: (-1, 0), 2: (0, 1), -2: (0, -1)}


def tree_words(depth):
    words, frontier = [()], [()]
    for _ in range(depth):
        frontier = [w + (c,) for w in frontier for c in (1, -1, 2, -2) if not (w and w[-1] == -c)]
        words += frontier
    return words


def tree_pos(w, lam=0.47):
    return sum((np.array(TREE_DIRS[c], float) * lam ** k for k, c in enumerate(w)), np.zeros(2))


def reduced_word_count(n, method="enum"):
    if method == "formula":
        return 4 * 3 ** (n - 1)
    return sum(1 for w in tree_words(n) if len(w) == n)


def _transitive(perms):
    n = len(perms[0])
    seen, todo = {0}, [0]
    while todo:
        x = todo.pop()
        for p in perms:
            for y in (p[x], p.index(x)):
                if y not in seen:
                    seen.add(y)
                    todo.append(y)
    return len(seen) == n


@functools.lru_cache(maxsize=None)
def transitive_pairs(n):
    P = list(itertools.permutations(range(n)))
    return [(a, b) for a in P for b in P if _transitive((a, b))]


def subgroup_count(n, method="enum", k=2):
    """F_k 中指數 n 的子群數。enum：可遞置換對 / (n−1)!（f09）；hall：M. Hall 遞迴 a_n = n(n!)^{k−1} − Σ ((n−j)!)^{k−1} a_j。"""
    if method == "enum":
        assert k == 2
        return len(transitive_pairs(n)) // factorial(n - 1)
    a = {}
    for m in range(1, n + 1):
        a[m] = m * factorial(m) ** (k - 1) - sum(factorial(m - j) ** (k - 1) * a[j] for j in range(1, m))
    return a[n]


def _conj(p, pi):
    q = [0] * len(p)
    for i in range(len(p)):
        q[pi[i]] = pi[p[i]]
    return tuple(q)


@functools.lru_cache(maxsize=None)
def cover_reps(n):
    """連通 n 葉覆蓋的同構類代表（置換對，同時共軛下取最小）。"""
    P = list(itertools.permutations(range(n)))
    return tuple(sorted({min((_conj(a, pi), _conj(b, pi)) for pi in P) for a, b in transitive_pairs(n)}))


def class_count(n, method="canon"):
    if method == "canon":
        return len(cover_reps(n))
    # Burnside：(1/n!) Σ_π #{可遞對 (a, b)：π a π⁻¹ = a、π b π⁻¹ = b}
    P = list(itertools.permutations(range(n)))
    tp = transitive_pairs(n)
    fix = sum(sum(1 for a, b in tp if _conj(a, pi) == a and _conj(b, pi) == b) for pi in P)
    assert fix % factorial(n) == 0
    return fix // factorial(n)


def is_normal_pair(pair):
    return len(perm_group(list(pair))[0]) == len(pair[0])


def _newton_track(path, start):
    out = [np.array(start, complex)]
    for w in path[1:]:
        z = out[-1].copy()
        for _ in range(4):
            z = z - (z ** 3 - 3 * z - w) / (3 * z ** 2 - 3)
        out.append(z)
    return np.array(out)


def _roots_track(path, start):
    out = [np.array(start, complex)]
    for w in path[1:]:
        r = np.roots([1, 0, -3, -w])
        prev = out[-1]
        out.append(np.array([r[np.argmin(np.abs(r - z))] for z in prev]))
    return np.array(out)


def _around(c, r=0.6, n=500):
    seg = lambda a, b, m=120: a + (b - a) * np.linspace(0, 1, m)  # noqa: E731
    start = c - np.sign(c) * r
    th = np.linspace(0, 2 * PI, n) + (PI if c > 0 else 0)
    return np.r_[seg(0, start), c + r * np.exp(1j * th), seg(start, 0)]


def monodromy(method="newton"):
    """g16：p(z) = z³ − 3z，分歧值 w = ±2；繞 +2、−2 的迴圈在纖維 p⁻¹(0) = {−√3, 0, √3} 上的置換。
    L_γ 取「終點送回起點」（研究生的約定，使 L_{γη} = L_γ L_η）。"""
    track = _newton_track if method == "newton" else _roots_track
    fib = np.sort_complex(np.roots([1, 0, -3, 0]).astype(complex))
    fib = fib[np.argsort(fib.real)]

    def fwd(path):
        end = track(path, fib)[-1]
        return tuple(int(np.argmin(abs(fib - e))) for e in end)

    invp = lambda q: tuple(int(i) for i in np.argsort(q))  # noqa: E731
    la, lb = _around(2.0), _around(-2.0)
    big = np.r_[np.linspace(0, 4j, 120), 4j * np.exp(1j * np.linspace(0, 2 * PI, 1500)), np.linspace(4j, 0, 120)]
    La, Lb, Lbig = invp(fwd(la)), invp(fwd(lb)), invp(fwd(big))
    base = np.r_[la, lb]
    return dict(fibre=fib.real.tolist(), La=La, Lb=Lb, Lbig=Lbig, group_order=len(perm_group([La, Lb])[0]),
                base_path=base, tracks=track(base, fib))


SCHREIER_PERMS = ((1, 2, 0, 4, 5, 3, 6), (3, 1, 6, 0, 2, 5, 4))   # σ_a、σ_b：7 葉、可遞（f12 的例子，固定下來）


def schreier_tree(perms=SCHREIER_PERMS):
    """BFS 極大樹（樹邊 (v, 生成元)）與剩下的邊（Schreier 生成元）。邊 (v, g) 從 v 走到 perms[g][v]。"""
    n = len(perms[0])
    seen, todo, tree = {0}, [0], []
    while todo:
        v = todo.pop(0)
        for g, p in enumerate(perms):
            w = p[v]
            if w not in seen:
                seen.add(w)
                tree.append((v, g))
                todo.append(w)
    gens = [(v, g) for v in range(n) for g in range(len(perms)) if (v, g) not in tree]
    return tree, gens


# =============================================================================
# 十、H08：作用與 K(G,1)（g17、g21、g22）
# =============================================================================
def _smin(a, b, k):
    h = np.clip(.5 + .5 * (b - a) / k, 0, 1)
    return b + (a - b) * h - k * h * (1 - h)


def plate_sdf(x, y, kind="M11"):
    """g17 的平板（負值 = 板內）：M11 = 中心圓環＋5 條手臂各 2 個洞；M3 = 一排 3 個洞。"""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if kind == "M3":
        d = np.hypot(x - np.clip(x, -2, 2), y) - .8
        for c in (-1.5, 0, 1.5):
            d = np.maximum(d, .42 - np.hypot(x - c, y))
        return d
    sec = 2 * PI / 5
    r = np.hypot(x, y)
    a = (np.arctan2(y, x) + sec / 2) % sec - sec / 2
    u, v = r * np.cos(a), r * np.sin(a)
    d = _smin(r - 1.45, np.hypot(u - np.clip(u, 0, 2.75), v) - .62, .35)
    d = np.maximum(d, .55 - r)
    for c in (1.85, 2.7):
        d = np.maximum(d, .32 - np.hypot(u - c, v))
    return d


def plate_holes(kind="M11", n=701):
    from scipy import ndimage
    g = np.linspace(-3.7, 3.7, n)
    X, Y = np.meshgrid(g, g)
    mask = plate_sdf(X, Y, kind) < 0
    _, comps = ndimage.label(mask)
    _, compl = ndimage.label(~mask)
    return comps, compl - 1


def plate_outlines(kind="M11", n=401):
    """平板邊界的等高線（折線串列，每條 (N, 2)），給畫圖用。"""
    import contourpy
    g = np.linspace(-3.4, 3.4, n)
    X, Y = np.meshgrid(g, g)
    return [np.asarray(c) for c in contourpy.contour_generator(X, Y, plate_sdf(X, Y, kind)).lines(0.0)]


def commuting_pairs(G):
    _, table, _ = G
    return int((table == table.T).sum())


def free_classes(G, method="orbits"):
    """T² → K(G,1) 的自由同倫類 = 交換對在共軛下的軌道數（g21）。"""
    _, table, invs = G
    N = len(table)
    conj = lambda h, x: int(table[table[h, x], invs[h]])  # noqa: E731
    pairs = [(x, y) for x in range(N) for y in range(N) if table[x, y] == table[y, x]]
    if method == "orbits":
        seen, k = set(), 0
        for p in pairs:
            if p not in seen:
                k += 1
                seen |= {(conj(h, p[0]), conj(h, p[1])) for h in range(N)}
        return k
    fix = sum(1 for h in range(N) for x, y in pairs if conj(h, x) == x and conj(h, y) == y)
    return fix // N


def _bs_key(level, c):
    return (level, Fraction(c) % Fraction(2) ** level)


def bs_tree(radius=7):
    """BS(1,2) 的 Bass–Serre 樹：頂點 = 陪集 (x ↦ 2^level·x + c)⟨a⟩（g22），從根出發半徑 radius 的球。回傳 (V, E)。"""
    nb = lambda v: [_bs_key(v[0] - 1, v[1]), _bs_key(v[0] + 1, v[1]), _bs_key(v[0] + 1, v[1] + Fraction(2) ** v[0])]  # noqa: E731
    root = _bs_key(0, 0)
    V, E, todo = {root}, set(), [root]
    for _ in range(radius):
        nxt = []
        for v in todo:
            for w in nb(v):
                E.add(frozenset((v, w)))
                if w not in V:
                    V.add(w)
                    nxt.append(w)
        todo = nxt
    return V, E


def bs_spot(level, r):
    """畫圖用：第 level 層、餘數 r 的頂點位置（位元反轉排列，g22）。"""
    x = sum(((r >> i) & 1) / 2 ** (i + 1) for i in range(level)) + 1 / 2 ** (level + 1)
    return np.array([3.6 * (x - .5), 1.15 - .62 * level])


# =============================================================================
# 數字
# =============================================================================
@functools.lru_cache(maxsize=None)
def screen_numbers():
    N = {}
    # H01
    N["chi_T2"], N["chi_T2_punct"], N["chi_wedge2"] = chi([1, 2, 1]), chi([1, 2]), chi([1, 2])
    N["comb_Q"] = (10, 40, 160)
    N["comb_pieces"] = {eps: [comb_pieces(eps, Q) for Q in (10, 40, 160)] for eps in (0.2, 0.1, 0.05)}
    N["comb_teeth_12"] = len(comb_teeth(12))
    # H02
    N["chi_Mg"] = [polygon_surface(surface_word(g))["chi"] for g in (1, 2, 3)]
    N["chi_Ng"] = [polygon_surface(nonorientable_word(h))["chi"] for h in (1, 2, 3)]
    N["polygon_V"] = [polygon_surface(surface_word(g))["V"] for g in (1, 2, 3)]
    N["delaunay_vef"] = {k: delaunay_vef(k) for k in (6, 20, 60)}
    A, B = (hopf_fibre(*p) for p in HOPF_PAIR)
    N["hopf_link"] = round(linking_gauss(A, B))
    N["hopf_link_gauss"] = linking_gauss(A, B)
    N["cp2_cells"], N["chi_CP2"] = (1, 0, 1, 0, 1), chi([1, 0, 1, 0, 1])
    # H03
    N["betti_X"] = tuple(b for b, _ in homology(*cw_S2_plus_arc()))
    N["betti_S2modS0"] = tuple(b for b, _ in homology(*cw_S2_mod_S0()))
    N["betti_S1vS2"] = tuple(b for b, _ in homology(*cw_wedge(1, 1)))
    N["necklace_n"] = 5
    N["necklace_betti"] = {k: tuple(b for b, _ in homology(*f(5))) for k, f in
                           (("X", cw_X_with_disks), ("Y", cw_necklace), ("W", lambda n: cw_wedge(1, n)))}
    N["necklace_chi"] = chi(cw_X_with_disks(5)[0])
    N["beads_n"] = 4
    N["beads_betti"] = tuple(b for b, _ in homology(*cw_beads_on_circle(4)))
    N["v_alpha_max_deg"] = round(math.degrees(V_ALPHA_MAX))
    # H04
    s = np.linspace(0, 1, 1500)
    N["lift_n"], N["lift_end"] = 3, round(float(lift_unwrap(loop_angle(3, LIFT_COEFFS, s))[-1]), 6)
    N["fta_moduli"] = sorted(round(float(abs(z)), 3) for z in fta_roots())
    N["fta_degree"] = len(FTA_COEFFS) - 1
    N["fta_wind_r12"] = fta_winding(1.2)
    N["bu_winding"] = bu_equator_winding()
    x, fx = bu_pair()
    N["bu_x"], N["bu_TP"] = tuple(round(v, 3) for v in x), tuple(round(v, 3) for v in fx)
    N["ls_tetra_pairs"] = 0
    N["ls_sets"] = ls_pair()[1]
    # H05
    N["psl2_words_le12"] = psl2_word_count(12)
    N["farey_depth"], N["farey_triangles"] = 8, farey_count(8)
    N["vk_S3"] = {k: count_homs(*PRESENT[k], sym(3)) for k in ("T2", "K", "RP2", "M2")}
    N["link_S3"] = {k: link_homs(k, sym(3)) for k in ("unlink", "hopf", "borromean")}
    N["link_S4"] = {k: link_homs(k, sym(4)) for k in ("unlink", "hopf", "borromean")}
    N["free3_S3"] = 6 ** 3
    N["hopf_lk"] = round(abs(linking_gauss(*link_curves("hopf"))))
    N["borromean_lk"] = [round(abs(linking_gauss(*(link_curves("borromean")[i] for i in p))), 3) for p in ((0, 1), (1, 2), (2, 0))]
    # H06
    N["ab_Mg"] = [ab_tex(*PRESENT[f"M{g}"]) for g in (1, 2, 3)]
    N["ab_Ng"] = [ab_tex(*PRESENT[f"N{g}"]) for g in (1, 2, 3)]
    N["knot_homs"] = {(m, n): {gn: knot_hom_counts(m, n, GROUPS[gn]()) for gn in ("S3", "S4", "A5")}
                      for m, n in ((2, 3), (3, 4))}
    N["knot_ab"] = r"\mathbb Z"
    N["earring_lengths"] = [len(earring_word(n)) for n in range(2, 12)]
    # H07
    N["reduced_words"] = [reduced_word_count(n) for n in range(1, 5)]
    N["subgroups_F2"] = [subgroup_count(n) for n in range(1, 6)]
    N["classes_F2"] = [class_count(n) for n in range(1, 5)]
    N["normal_index3"] = sum(is_normal_pair(p) for p in cover_reps(3))
    M = monodromy()
    N["mono_La"], N["mono_Lb"], N["mono_Lbig"], N["mono_order"] = M["La"], M["Lb"], M["Lbig"], M["group_order"]
    tree, gens = schreier_tree()
    N["ns_n"], N["ns_tree"], N["ns_rank"] = 7, len(tree), len(gens)
    # H08
    N["plate_holes"] = {k: plate_holes(k)[1] for k in ("M11", "M3")}
    N["chi_M11"], N["chi_M3"] = 2 - 2 * 11, 2 - 2 * 3
    N["hom_M3_Z5"] = count_homs(*PRESENT["M3"], cyclic(5))
    N["normal_index5_M3"] = (N["hom_M3_Z5"] - 1) // 4
    N["commuting_S3"] = commuting_pairs(sym(3))
    N["free_classes_S3"] = free_classes(sym(3))
    N["rp2_D4"], N["rp2_Q8"] = count_homs(*PRESENT["RP2"], dihedral(4)), count_homs(*PRESENT["RP2"], q8())
    N["M1_D4"], N["M1_Q8"] = count_homs(*PRESENT["M1"], dihedral(4)), count_homs(*PRESENT["M1"], q8())
    V, E = bs_tree(7)
    N["bs_V"], N["bs_E"] = len(V), len(E)
    N["ab_BS12"] = ab_tex(*PRESENT["BS12"])
    N["X_tbt_ab"] = ab_tex(*PRESENT["X_tbt"])
    N["X_tbt_S3"], N["X_tbt_S4"] = (count_homs(*simplify(*PRESENT["X_tbt"]), G) for G in (sym(3), sym(4)))
    N["F2_S3"], N["F2_S4"] = 36, 576
    return N


# =============================================================================
# 自我測試
# =============================================================================
def _sage():
    sj = pathlib.Path(__file__).resolve().parent / "sage_check" / "hcore_sage.json"
    return json.loads(sj.read_text(encoding="utf-8")) if sj.exists() else None


def _primary(invs):
    """不變因子或質數冪的串列 → 排好的質數冪串列（0 表示 ℤ）。"""
    out = []
    for d in invs:
        d = int(d)
        if d == 0:
            out.append(0)
            continue
        p = 2
        while d > 1:
            q = 1
            while d % p == 0:
                d //= p
                q *= p
            if q > 1:
                out.append(q)
            p += 1
    return sorted(out)


def _hatcher_at():
    """hatcher_at 的 at_cells（找得到才用；第三種算法）。"""
    import importlib.util
    p = next((p for p in pathlib.Path(__file__).resolve().parents if (p / "hatcher_at" / "codes").is_dir()), pathlib.Path(".")) / "hatcher_at" / "codes" / "utils" / "at_cells.py"
    if not p.exists():
        return None
    try:
        spec = importlib.util.spec_from_file_location("_hat_at_cells", p)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    except Exception:  # noqa: BLE001
        return None


def check(verbose=True):
    t0 = time.time()
    N = screen_numbers()
    # 1. H01：χ、梳子（Fraction 集合 vs 既約分數計數）、收縮公式
    assert N["chi_T2"] == 0 and N["chi_T2_punct"] == N["chi_wedge2"] == -1
    for eps, want in ((0.2, [6, 98, 1561]), (0.1, [1, 48, 779]), (0.05, [1, 21, 387])):     # 研究生 e09 印出的數
        assert N["comb_pieces"][eps] == want == [comb_pieces(eps, Q, "totient") for Q in (10, 40, 160)], eps
    phi = lambda q: sum(1 for a in range(1, q + 1) if gcd(a, q) == 1)  # noqa: E731
    assert N["comb_teeth_12"] == 1 + sum(phi(q) for q in range(1, 13)) == 47
    P = np.random.default_rng(0).uniform(1, 2, (500, 1)) * np.c_[np.cos(np.arange(500)), np.sin(np.arange(500))]
    assert np.allclose(np.linalg.norm(annulus_retract(P, 1), axis=1), 1)
    edge = np.c_[np.random.default_rng(1).uniform(0, 1, 50), np.zeros(50)]
    assert np.allclose(punct_square_retract(edge, 0.6), edge)
    Q = np.random.default_rng(2).uniform(0, 1, (500, 2))
    Q = Q[np.abs(Q - .5).max(1) > .04]
    assert np.allclose(np.abs(punct_square_retract(Q, 1) - .5).max(1), .5)
    # 2. H02：多邊形（聯集–查找 vs 廣度優先 vs hatcher_at）、Delaunay（直接數 vs 凸包公式）、Hopf 環扣（Gauss vs 交叉）
    for g in range(1, 7):
        a, b = polygon_surface(surface_word(g)), polygon_surface(surface_word(g), "bfs")
        assert a["V"] == b["V"] == 1 and a["E"] == 2 * g and a["chi"] == 2 - 2 * g == b["chi"]
    for h in range(1, 6):
        a, b = polygon_surface(nonorientable_word(h)), polygon_surface(nonorientable_word(h), "bfs")
        assert a["V"] == b["V"] == 1 and a["chi"] == 2 - h == b["chi"]
    at = _hatcher_at()
    if at is not None:
        for g in (1, 2, 3):
            assert at.polygon_surface(" ".join(f"{L}{'' if e == 1 else '^-1'}" for L, e in surface_word(g)))["chi"] == 2 - 2 * g
        assert at.necklace(5).chi == N["necklace_chi"] and at.torus_with_disks(5).chi == N["necklace_chi"]
    for k in range(4, 61):
        v, e, f = delaunay_vef(k)
        assert (v, e, f) == delaunay_vef(k, "hull") and v - e + f == 2, k
    assert N["delaunay_vef"] == {6: (6, 10, 6), 20: (20, 48, 30), 60: (60, 169, 111)}
    A, B = (hopf_fibre(*p) for p in HOPF_PAIR)
    assert abs(abs(N["hopf_link_gauss"]) - 1) < 0.02 and linking_crossings(A, B) == round(N["hopf_link_gauss"])
    z = [np.cos(e / 2) * np.exp(1j * np.linspace(0, 6, 50)) for e, _ in HOPF_PAIR]
    for (e, p), z1 in zip(HOPF_PAIR, z):
        z2 = np.sin(e / 2) * np.exp(1j * (np.linspace(0, 6, 50) + p))
        assert np.ptp(hopf_map(z1, z2), axis=0).max() < 1e-12
    assert N["chi_CP2"] == 3
    # 3. H03：同調（Smith）vs 有理秩；χ
    for cw in (cw_S2_plus_arc(), cw_S2_mod_S0(), cw_wedge(1, 1), cw_X_with_disks(5), cw_necklace(5), cw_wedge(1, 5),
               cw_beads_on_circle(4), cw_wedge(1, 4), cw_X_with_disks(1), cw_X_with_disks(3)):
        H = homology(*cw)
        assert tuple(b for b, _ in H) == betti_Q(*cw) and all(not t for _, t in H)
        assert sum((-1) ** k * b for k, (b, _) in enumerate(H)) == chi(cw[0])
    assert N["betti_X"] == N["betti_S2modS0"] == N["betti_S1vS2"] == (1, 1, 1)
    assert set(N["necklace_betti"].values()) == {(1, 1, 5)} and N["necklace_chi"] == 5 and N["beads_betti"] == (1, 1, 4)
    g = np.linspace(0, 1, 401)
    assert np.allclose(v_alpha(g), v_alpha(1 - g)) and np.allclose(v_angle(g, 0 * g), v_alpha(g))
    assert np.allclose(v_angle(0 * g, g), 0) and np.allclose(v_angle(g, 1 + 0 * g), 0) and np.allclose(v_angle(1 + 0 * g, g), 0)
    assert N["v_alpha_max_deg"] == 270
    # 4. H04：提升（unwrap vs 繞數積分）、FTA（展開輻角 vs 數根）、Borsuk–Ulam（兩種繞數、兩種找點）、四面體
    s = np.linspace(0, 1, 1500)
    for n in (-2, 0, 1, 3, 5):
        th = loop_angle(n, LIFT_COEFFS, s)
        assert round(lift_unwrap(th)[-1]) == n == round(winding_integral(np.exp(1j * th)))
    assert N["lift_end"] == 3
    roots = fta_roots()
    for r in np.linspace(0.05, 2.5, 60):
        if np.min(np.abs(np.abs(roots) - r)) > 0.01:
            assert fta_winding(r) == fta_winding(r, "roots")
    assert fta_winding(10) == 5 and fta_winding(1e-3) == 0 and N["fta_wind_r12"] == fta_winding(1.2, "roots")
    assert N["bu_winding"] % 2 == 1 and N["bu_winding"] == bu_equator_winding("integral")
    x, fx = bu_pair()
    assert np.linalg.norm(np.array(fx) - bu_f(-np.array(x))) < 1e-9
    xn, err = bu_pair_nelder()
    assert err < 1e-6 and np.linalg.norm(bu_f(xn) - bu_f(-xn)) < 1e-6
    G = sph(*np.meshgrid(np.linspace(0, PI, 91), np.linspace(0, 2 * PI, 180, endpoint=False)))
    lab = tetra_label(G).argmax(-1)
    assert not (lab == tetra_label(-G).argmax(-1)).any()                  # 四個閉面：沒有對蹠點
    xs, sets, both = ls_pair()
    assert sets and any(both)                                              # 三個閉集：有一個含對蹠點
    # 5. H05：PSL₂（矩陣 vs 公式）、Farey（樹 vs 公式）、Hom 計數（窮舉 vs Frobenius）、連結（兩個投影 vs 標準表現）
    assert N["psl2_words_le12"] == psl2_word_count(12, "formula") == 442
    assert N["farey_triangles"] == farey_count(8, "formula") == 766
    assert N["vk_S3"] == {"T2": frobenius_orientable("S3", 1), "K": frobenius_nonorientable("S3", 2),
                          "RP2": frobenius_nonorientable("S3", 1), "M2": frobenius_orientable("S3", 2)}
    assert N["vk_S3"] == {"T2": 18, "K": 18, "RP2": 4, "M2": 486}
    for k in ("unlink", "hopf", "borromean"):
        assert N["link_S3"][k] == link_homs(k, sym(3), seed=5)
    assert N["link_S3"] == {"unlink": 36, "hopf": 18, "borromean": 138} and N["link_S4"]["borromean"] == 3168
    assert count_homs(*PRESENT["Borromean_std"], sym(3)) == 138 and count_homs(*PRESENT["Borromean_std"], sym(4)) == 3168
    assert count_homs(*PRESENT["F2"], sym(3)) == 36 and count_homs(*PRESENT["Z2"], sym(4)) == 120
    assert N["hopf_lk"] == 1 and max(N["borromean_lk"]) < 0.02
    for name in ("hopf", "unlink"):
        a, b = link_curves(name)
        assert abs(linking_gauss(a, b) - linking_crossings(a, b)) < 0.02          # 帶正負號比（2026-11-16 起）
    # 6. H06：交換化（自寫 Smith vs sympy）、紐結（Wirtinger vs 表現 vs 冪次計數）、耳環長度 4(n−1)
    from sympy import Matrix
    from sympy.matrices.normalforms import smith_normal_form
    from sympy.polys.domains import ZZ
    for key, (n, rels) in PRESENT.items():
        if rels:
            D = smith_normal_form(Matrix(exp_matrix(n, rels)), domain=ZZ)
            assert sorted(abs(D[i, i]) for i in range(min(D.shape))) == sorted(smith(exp_matrix(n, rels))), key
    assert N["ab_Mg"] == [r"\mathbb Z^{2}", r"\mathbb Z^{4}", r"\mathbb Z^{6}"]
    assert N["ab_Ng"] == [r"\mathbb Z_{2}", r"\mathbb Z\oplus \mathbb Z_{2}", r"\mathbb Z^{2}\oplus \mathbb Z_{2}"]
    for (m, n), d in N["knot_homs"].items():
        assert abelianize(2, [power([1], m) + power([2], -n)]) == (1, [])
        for gn, v in d.items():
            G = GROUPS[gn]()
            assert v == knot_hom_counts(m, n, G, "powers") == knot_hom_counts(m, n, G, "wirtinger"), (m, n, gn)
    assert N["earring_lengths"] == [4 * (n - 1) for n in range(2, 12)]
    assert all(sum((x > 0) - (x < 0) for x in earring_word(9) if abs(x) == gg) == 0 for gg in range(1, 10))
    # 7. H07：約化字、子群（窮舉 vs Hall）、共軛類（正規形 vs Burnside）、正規子群、單值群（Newton vs np.roots）、Schreier
    assert N["reduced_words"] == [reduced_word_count(n, "formula") for n in range(1, 5)] == [4, 12, 36, 108]
    assert N["subgroups_F2"] == [subgroup_count(n, "hall") for n in range(1, 6)] == [1, 3, 13, 71, 461]
    assert N["classes_F2"] == [class_count(n, "burnside") for n in range(1, 5)] == [1, 3, 7, 26]
    assert N["normal_index3"] == (3 ** 2 - 1) // (3 - 1) == 4
    M2 = monodromy("roots")
    assert (N["mono_La"], N["mono_Lb"], N["mono_Lbig"]) == (M2["La"], M2["Lb"], M2["Lbig"])
    assert sorted(len(c) for c in _cycles(N["mono_La"])) == [1, 2] == sorted(len(c) for c in _cycles(N["mono_Lb"]))
    assert N["mono_La"] != N["mono_Lb"] and N["mono_order"] == 6 and len(_cycles(N["mono_Lbig"])) == 1
    assert _transitive(SCHREIER_PERMS) and N["ns_tree"] == 6 and N["ns_rank"] == 1 + 7 * (2 - 1) == 8
    assert N["ns_rank"] == 7 * 2 - 7 + 1
    # 8. H08：洞（影像連通分量 vs 1 + 5·2）、χ、Hom(π₁M₃, ℤ₅)（窮舉 vs 交換化）、交換對、軌道（直接 vs Burnside）
    assert N["plate_holes"] == {"M11": 1 + 5 * 2, "M3": 3} and plate_holes("M11")[0] == 1
    assert N["chi_M11"] == 5 * N["chi_M3"] == -20
    assert N["hom_M3_Z5"] == 5 ** abelianize(*PRESENT["M3"])[0] == 15625 and N["normal_index5_M3"] == 3906
    for name, G in GROUPS.items():
        G = G()
        assert sum(d * d for d, _ in IRREPS[name]) == len(G[0])
        assert commuting_pairs(G) == len(G[0]) * len(IRREPS[name])                 # |G|·(共軛類數)
        assert free_classes(G) == free_classes(G, "burnside")
        if len(G[0]) <= 24:
            assert count_homs(*PRESENT["M2"], G) == frobenius_orientable(name, 2)
        assert count_homs(*PRESENT["RP2"], G) == frobenius_nonorientable(name, 1)
    assert N["commuting_S3"] == 18 and N["free_classes_S3"] == 8
    assert (N["rp2_D4"], N["rp2_Q8"]) == (6, 2) and N["M1_D4"] == N["M1_Q8"]
    assert N["bs_V"] - N["bs_E"] == 1 and N["bs_V"] == 1 + 3 * (2 ** 7 - 1)
    assert N["ab_BS12"] == r"\mathbb Z" and N["X_tbt_ab"] == r"\mathbb Z^{2}"
    assert (N["X_tbt_S3"], N["X_tbt_S4"]) == (54, 1248) and N["X_tbt_S3"] != N["F2_S3"]
    # 9. SageMath
    sg = _sage()
    if sg:
        assert sg["chi"]["T2"] == N["chi_T2"] and sg["chi"]["T2_punct"] == N["chi_T2_punct"] == sg["chi"]["wedge2"]
        assert sg["chi"]["Mg"] == N["chi_Mg"] and sg["chi"]["Ng"] == N["chi_Ng"] and sg["chi"]["CP2"] == N["chi_CP2"]
        assert tuple(sg["betti"]["S1vS2"]) == N["betti_S1vS2"] and tuple(sg["betti"]["S1v5S2"]) == (1, 1, 5)
        assert tuple(sg["betti"]["S1v4S2"]) == N["beads_betti"]
        assert sg["comb_teeth_12"] == N["comb_teeth_12"]
        for key, inv_ in sg["abelian"].items():                           # Sage（GAP）給質數冪形式：ℤ₆ → (2, 3)
            rk, tors = abelianize(*PRESENT[key])
            assert _primary(inv_) == _primary([0] * rk + tors), key
        assert sg["low_index_classes"] == N["classes_F2"] and sg["low_index_subgroups"] == N["subgroups_F2"][:4]
        assert sg["normal_index3"] == N["normal_index3"] and sg["schreier_rank"] == N["ns_rank"]
        assert np.allclose(sorted(sg["fta_moduli"]), sorted(abs(roots)), atol=1e-10)
        for name, d in sg["frobenius"].items():
            assert [d[str(g)] for g in (1, 2)] == [frobenius_orientable(name, g) for g in (1, 2)], name
            assert d["indicators"] == sorted(nu for _, nu in IRREPS[name]), name
        assert sg["commuting_S3"] == N["commuting_S3"] and sg["free_classes_S3"] == N["free_classes_S3"]
        assert sg["rp2"] == {"D4": N["rp2_D4"], "Q8": N["rp2_Q8"]}
        for key, d in sg["hom_S3_S4"].items():
            n, rels = PRESENT[key]
            assert d == [count_homs(n, rels, sym(3)), count_homs(*simplify(n, rels), sym(4))], key
        for k, d in sg["knots"].items():
            m, n = map(int, k.split(","))
            assert d == [N["knot_homs"][m, n][gn] for gn in ("S3", "S4", "A5")], k
        assert sg["psl2_words_le12"] == N["psl2_words_le12"] and sg["earring_lengths"] == N["earring_lengths"]
        assert sg["hom_M3_Z5"] == N["hom_M3_Z5"] and sg["monodromy_order"] == N["mono_order"]
    dt = time.time() - t0
    if verbose:
        print(f"hcore：H01–H08 的每個數字兩種以上算法一致（梳子 Fraction/既約分數、多邊形 聯集–查找/BFS"
              f"{'/hatcher_at' if at is not None else ''}、Delaunay 直接數/凸包、Hopf Gauss/交叉、同調 Smith/有理秩、"
              f"FTA 輻角/數根、BU 兩種繞數與兩種找點、PSL₂ 矩陣/公式、Farey 樹/公式、Hom 窮舉/Frobenius、"
              f"連結 兩個投影/標準表現、紐結 Wirtinger/表現/冪次、子群 窮舉/Hall、共軛類 正規形/Burnside、單值 Newton/np.roots）"
              f"{'、SageMath 對照（hcore_sage.json）' if sg else '（Sage 未對照：找不到 sage_check/hcore_sage.json）'}"
              f"全部驗證通過（{dt:.1f} 秒）")
    return True


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    if "--summary" in sys.argv:
        for k, v in screen_numbers().items():
            print(f"  {k}: {v}")
