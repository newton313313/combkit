# 由 combkit/tools/sync_from_etudiant_art.py 從 art/hatcherart 的 codes/hatcher_forms.py 複製；請改那份再同步。
r"""
hatcher_forms.py —— hatcherart（etudiant／hatcher_ch01：Hatcher《Algebraic Topology》第 0–1 章，研究生 58 支演示）16 張桌布的數學。

（相對路徑以 manim\\projects\\art\\hatcherart\\codes\\ 為基準。）
數學主體是 combkit.hcore（= etudiant\\topics\\hatcher_ch01\\codes\\utils\\hcore.py 的同步副本；那裡每個數字已有兩種算法並和 SageMath 對照），
下面記作 H。這裡加上畫圖要的幾何與少數新的數字；新的數字在 check() 裡用兩種以上的算法核對，Sage 有對應函數的讀 sage_check\\hatcher_forms_sage.json。

    H、N = H.screen_numbers()                      子計畫的模組與它的全部畫面數字
    01  annulus_points(n, seed)、annulus_flow(P, m)     粗 O（1 ≤ r ≤ 2）的取樣點與 H.annulus_retract 的軌跡 (n, m, 2)
        square_points(n, seed)、square_flow(P, m)       挖掉中心的正方形與 H.punct_square_retract 的軌跡；square_edge(P)：落在哪條邊（0 = a、1 = b）
    02  tooth_count(Q, method)                     分母 ≤ Q 的齒數：Fraction 集合 | 1 + Σφ(q)（自己的 φ）
        comb_ball(eps, Q)                          梳子與 B(p, ε)（p = (0, ½)）交出的線段 [(r, q, y0, y1)]；段數 = H.comb_pieces
    03  word_info(kind, g)                         kind "M"（a₁b₁a₁⁻¹b₁⁻¹…）或 "N"（a₁a₁…）：邊字、配對、V、χ、H₁（Smith）的 TeX
    04  sphere_cells(k, s)                         H.delaunay(k) 的點放大 s 倍再反立體投影到 S²：頂點、三角形、邊、凸包（外面那一塊的邊界）、(v, e, f)
        inv_stereo(P)                              ℝ² → S²（從北極投影的反函數）
    05  hopf_fibres(etas, nphi, n)                 H.hopf_fibre 的纖維族 [(η, φ, (n, 3))]；pair_links(F)：所有成對的 Gauss 環繞數
    06  torus(u, v, R, r)、bead_centres(n, R)        項鍊：環面參數式；n 顆相鄰相切的珠子（球心在半徑 R 的圓上，半徑 R sin(π/n)）
    07  lift(n, coeffs, m)                         H.loop_angle 的迴圈與它在 ℝ 上的提升（H.lift_unwrap）；HOMOTOPY：同一個 n = 3 的一族係數
    08  fta_image(r, m)、fta_radii()                p(re^{it})（H.FTA_COEFFS）；畫的半徑（避開根的模）
        squash(w, s)                               w ↦ w/|w|·log(1 + |w|/s)：只改模、不改輻角（繞數不變），讓大小差很多的像放得進同一張圖
    09  globe_basis(azim, elev)                    正交投影的 (右, 上, 視線)；limb_view(x)：讓 x 與 −x 都落在輪廓上的視角
    10  psl2_edges(L)                              ℤ₂*ℤ₃ ≅ PSL₂(ℤ) 的約化字（≤ L 個音節）：每個字 γ 一條 Bass–Serre 樹的邊 γ(i)–γ(ρ)，ρ = e^{iπ/3}
        to_disc(z)                                 上半平面 → 圓盤，把 ρ 送到 0（Farey 三角形 (0, 1, ∞) 的中心在圓心）
    11  link_ab(name)、knot_ab(m, n)               Wirtinger 表現的交換化秩（H.wirtinger → H.simplify → H.abelianize）
    12  earring_lengths(nmax, method)              [a₁,a₂][a₁,a₃]⋯[a₁,a_n] 的約化長度：H.earring_word | 4(n − 1)；exp_sums(n)：每個字母的指數和
    13  WORD_F7 = abABabbaBA、tree_path(w)          f07 的提升（字首在樹上的位置）
        schreier_words(perms)                      7 葉覆蓋的 Schreier 生成元 γ_v g γ_{vg}⁻¹（γ_v = 極大樹上從 0 到 v 的字）；trace(perms, w, v)
    14  braid(M)                                   H.monodromy() 的根的軌跡 → 辮子圖 (Re z, s, Im z)
    15  plate_field(kind, X, Y)                    H.plate_sdf 與扇區編號（M11 的 5 個扇區）
    16  bs_layout(radius)                          BS(1,2) 的 Bass–Serre 樹：頂點 (層 L, c mod 2^L) → 區間 [β, β + 2^{−L})（位元反轉）→ 上半平面的點
                                                   (β + 2^{−L}/2, 2^{−L})；邊 (父, 子)；第二種算法數 V、E
    sage_input()、check()
"""
import json
import math
import sys
from fractions import Fraction
from functools import lru_cache
from math import gcd
from pathlib import Path

import numpy as np

sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
from combkit import hcore as H  # noqa: E402

HERE = Path(__file__).resolve().parent
SAGE_JSON = HERE / "sage_check" / "hatcher_forms_sage.json"
PI = math.pi


@lru_cache(maxsize=None)
def N():
    return H.screen_numbers()


# ---------------------------------------------------------------- 01 形變收縮（d01、e01）
def annulus_points(n=900, seed=1):
    rng = np.random.default_rng(seed)
    r = np.sqrt(rng.uniform(1.0, 4.0, n))              # 面積均勻
    th = np.sort(rng.uniform(0, 2 * PI, n))
    return np.c_[r * np.cos(th), r * np.sin(th)]


def annulus_flow(P, m=9):
    return np.stack([H.annulus_retract(P, t) for t in np.linspace(0, 1, m)], 1)


def square_points(n=900, seed=2, hole=0.035):
    rng = np.random.default_rng(seed)
    P = rng.uniform(0, 1, (4 * n, 2))
    P = P[np.abs(P - 0.5).max(1) > hole][:n]
    return P


def square_flow(P, m=9):
    return np.stack([H.punct_square_retract(P, t) for t in np.linspace(0, 1, m)], 1)


def square_edge(P):
    """f₁(p) 落在上、下邊（a）→ 0，左、右邊（b）→ 1。"""
    d = np.abs(np.asarray(P) - 0.5)
    return (d[:, 0] > d[:, 1]).astype(int)


# ---------------------------------------------------------------- 02 梳子空間（e09）
def _phi(q):
    return sum(1 for a in range(1, q + 1) if gcd(a, q) == 1)


def tooth_count(Q, method="fraction"):
    if method == "fraction":
        return len(H.comb_teeth(Q))
    return 1 + sum(_phi(q) for q in range(1, Q + 1))


def comb_ball(eps, Q, p=(0.0, 0.5)):
    out = []
    for r in H.comb_teeth(Q):
        x = float(r)
        if abs(x - p[0]) >= eps:
            continue
        h = math.sqrt(eps ** 2 - (x - p[0]) ** 2)
        y0, y1 = max(0.0, p[1] - h), min(1 - x, p[1] + h)
        if y1 > y0:
            out.append((x, r.denominator, y0, y1))
    return out


# ---------------------------------------------------------------- 03 多邊形的邊字（e02、f08）
def word_info(kind, g):
    word = H.surface_word(g) if kind == "M" else H.nonorientable_word(g)
    S = H.polygon_surface(word)
    letters = sorted({L for L, _ in word}, key=lambda s: (int(s[1:]), s[0]))
    gen = {L: i + 1 for i, L in enumerate(letters)}
    rel = [gen[L] * e for L, e in word]
    pairs = {}
    for i, (L, _) in enumerate(word):
        pairs.setdefault(L, []).append(i)
    return dict(word=word, rel=rel, ngen=len(letters), gen=gen, pairs=[tuple(v) for v in pairs.values()],
                V=S["V"], E=S["E"], chi=S["chi"], classes=S["classes"], ab=H.abelianize(len(letters), [rel]),
                ab_tex=H.ab_tex(len(letters), [rel]))


# ---------------------------------------------------------------- 04 S² 上的胞腔（e11）
def inv_stereo(P):
    P = np.asarray(P, float)
    q = (P ** 2).sum(-1, keepdims=True)
    return np.concatenate([2 * P / (1 + q), (q - 1) / (1 + q)], -1)


def sphere_cells(k, s=2.6):
    from scipy.spatial import ConvexHull
    P, T = H.delaunay(k)
    P = P * s
    E = sorted({tuple(sorted(e)) for a, b, c in T for e in ((a, b), (b, c), (a, c))})
    hull = ConvexHull(P).vertices.tolist()
    return dict(P=P, X=inv_stereo(P), T=[tuple(t) for t in T], E=E, hull=hull,
                vef=(k, len(E), len(T) + 1))


# ---------------------------------------------------------------- 05 Hopf 纖維（e03）
HOPF_SPEC = ((0.45, 12, 1.0), (1.0, 18, 1.0), (1.6, 16, 1.0))   # (η, 每圈幾條纖維, 畫的 φ 範圍占一圈的比例)


def hopf_fibres(spec=HOPF_SPEC, n=220):
    out = []
    for i, (eta, nphi, frac) in enumerate(spec):
        for j in range(nphi):
            if j >= frac * nphi:
                break
            phi = 2 * PI * (j + 0.5 * (i % 2)) / nphi
            out.append((eta, phi, H.hopf_fibre(eta, phi, n)))
    return out


def pair_links(F):
    return [H.linking_gauss(F[i][2], F[j][2]) for i in range(len(F)) for j in range(i + 1, len(F))]


# ---------------------------------------------------------------- 06 項鍊（e08、d12）
def torus(u, v, R=2.0, r=0.8):
    u, v = np.broadcast_arrays(np.asarray(u, float), np.asarray(v, float))
    return np.stack([(R + r * np.cos(v)) * np.cos(u), (R + r * np.cos(v)) * np.sin(u), r * np.sin(v)], -1)


def bead_centres(n=5, R=2.0):
    a = 2 * PI * np.arange(n) / n + PI / 2
    return np.c_[R * np.cos(a), R * np.sin(a), 0 * a], R * math.sin(PI / n)


# ---------------------------------------------------------------- 07 提升（f02）
HOMOTOPY = tuple(tuple(float(x) for x in (1 - lam) * np.array(H.LIFT_COEFFS) + lam * np.array(c))
                 for c in ((0.0, 0.0, 0.0), (-1.1, 0.7, 0.3), (1.4, 0.5, -0.6)) for lam in np.linspace(0, 1, 7))


def lift(n, coeffs, m=1200):
    s = np.linspace(0, 1, m)
    th = H.loop_angle(n, coeffs, s)
    return s, th, H.lift_unwrap(th)


# ---------------------------------------------------------------- 08 代數基本定理（f03）
def fta_image(r, m=2400):
    t = np.linspace(0, 2 * PI, m)
    return np.polyval(H.FTA_COEFFS, r * np.exp(1j * t))


def fta_radii():
    mods = np.sort(np.abs(H.fta_roots()))
    rs = np.linspace(0.06, 2.0, 44)
    keep = [r for r in rs if np.abs(mods - r).min() > 0.012]
    return np.array(keep)


def squash(w, s=0.35):
    w = np.asarray(w, complex)
    a = np.abs(w)
    return np.where(a > 0, w / np.maximum(a, 1e-300) * np.log1p(a / s), 0)


# ---------------------------------------------------------------- 09 Borsuk–Ulam（f05、g03）
def globe_basis(azim, elev):
    a, e = math.radians(azim), math.radians(elev)
    d = np.array([math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), math.sin(e)])
    r = np.array([-math.sin(a), math.cos(a), 0.0])
    return r, np.cross(d, r), d


def limb_view(x, tilt=0.0):
    """視線方向 d ⟂ x（x 與 −x 在輪廓上）：回傳 (azim, elev) 讓 d 是 x 的某個垂直方向（tilt 轉動）。"""
    x = np.asarray(x, float) / np.linalg.norm(x)
    a = np.cross(x, [0, 0, 1.0])
    a /= np.linalg.norm(a)
    b = np.cross(x, a)
    d = math.cos(tilt) * a + math.sin(tilt) * b
    return math.degrees(math.atan2(d[1], d[0])), math.degrees(math.asin(np.clip(d[2], -1, 1)))


# ---------------------------------------------------------------- 10 ℤ₂*ℤ₃（g05）
RHO = complex(0.5, math.sqrt(3) / 2)


def mob(m, z):
    a, b, c, d = (int(x) for x in np.asarray(m).ravel())
    return (a * z + b) / (c * z + d)


def to_disc(z):
    z = np.asarray(z, complex)
    return (z - RHO) / (z - np.conj(RHO))


@lru_cache(maxsize=None)
def psl2_edges(L=12):
    """[(音節數, 最後一個音節 'S'|'U'|'V'（V = U²）, 矩陣 (a, b, c, d), 父的編號)]，從單位元開始。"""
    S = np.array([[0, -1], [1, 0]], dtype=object)
    U = np.array([[1, -1], [1, 0]], dtype=object)
    gens = {"S": S, "U": U, "V": U @ U}
    out = [(0, "", (1, 0, 0, 1), -1)]
    front = [0]
    for k in range(1, L + 1):
        nxt = []
        for i in front:
            _, last, m, _ = out[i]
            M = np.array(m, dtype=object).reshape(2, 2)
            for g in (("S",) if last in ("", "U", "V") else ()) + (("U", "V") if last in ("", "S") else ()):
                c = M @ gens[g]
                out.append((k, g, tuple(int(x) for x in c.ravel()), i))
                nxt.append(len(out) - 1)
        front = nxt
    return tuple(out)


def psl2_points(E):
    """每條邊的兩端（圓盤座標）：γ(i)（ℤ₂ 的點，Farey 邊的中點）與 γ(ρ)（ℤ₃ 的點，三角形的中心）。"""
    zi = np.array([mob(m, 1j) for _, _, m, _ in E])
    zr = np.array([mob(m, RHO) for _, _, m, _ in E])
    return to_disc(zi), to_disc(zr)


# ---------------------------------------------------------------- 11 紐結與連結（g07、g08）
def link_ab(name):
    n, rels, _ = H.wirtinger(H.link_curves(name))
    return H.abelianize(*H.simplify(n, rels))


def knot_ab(m, n):
    a, rels, _ = H.wirtinger([H.torus_knot(m, n)])
    return H.abelianize(*H.simplify(a, rels))


# ---------------------------------------------------------------- 12 夏威夷耳環（g10）
def earring_lengths(nmax=11, method="reduce"):
    if method == "reduce":
        return [len(H.earring_word(n)) for n in range(2, nmax + 1)]
    return [4 * (n - 1) for n in range(2, nmax + 1)]


def exp_sums(n):
    w = H.earring_word(n)
    return [sum(int(np.sign(x)) for x in w if abs(x) == k) for k in range(1, n + 1)]


# ---------------------------------------------------------------- 13 樹與覆蓋（f07、f12）
WORD_F7 = (1, 2, -1, -2, 1, 2, 2, 1, -2, -1)      # abABabbaBA（A = a⁻¹、B = b⁻¹）


def tree_path(w=WORD_F7, lam=0.47):
    return np.array([H.tree_pos(w[:k], lam) for k in range(len(w) + 1)])


def _step(perms, v, x):
    p = perms[abs(x) - 1]
    return p[v] if x > 0 else p.index(v)


def trace(perms, w, v=0):
    for x in w:
        v = _step(perms, v, x)
    return v


def schreier_words(perms=H.SCHREIER_PERMS):
    tree, gens = H.schreier_tree(perms)
    path = {0: []}
    for v, g in tree:                       # BFS 順序：父一定先有字
        path[perms[g][v]] = path[v] + [g + 1]
    words = [H.reduce(path[v] + [g + 1] + H.inv(path[perms[g][v]])) for v, g in gens]
    return tree, gens, path, words


# ---------------------------------------------------------------- 14 單值群（g16）
def braid(M=None):
    M = M or H.monodromy()
    Z = np.asarray(M["tracks"])                    # (步數, 3)
    s = np.linspace(0, 1, len(Z))
    return [np.c_[Z[:, j].real, s, Z[:, j].imag] for j in range(Z.shape[1])]


# ---------------------------------------------------------------- 15 M₁₁ → M₃（g17）
def plate_field(kind, X, Y):
    d = H.plate_sdf(X, Y, kind)
    sec = np.floor(((np.arctan2(Y, X) + PI / 5) % (2 * PI)) / (2 * PI / 5)).astype(int) % 5
    return d, sec


# ---------------------------------------------------------------- 16 BS(1,2) 的 Bass–Serre 樹（g22）
def _beta(L, c):
    """c mod 2^L（c 是二進分數，取 [0, 2^L) 的代表）的位元反轉：c = Σ b_i 2^i ↦ Σ b_i 2^{−i−1}。"""
    c = Fraction(c) % (Fraction(2) ** L)
    out, i = Fraction(0), None
    den = c.denominator
    m = den.bit_length() - 1                      # c·2^m 是整數
    k = int(c * 2 ** m)
    for j in range(k.bit_length()):
        if (k >> j) & 1:
            i = j - m
            out += Fraction(1, 2) ** (i + 1) if i + 1 >= 0 else Fraction(2) ** (-(i + 1))
    return out


def bs_layout(radius=7):
    V, E = H.bs_tree(radius)
    pos = {}
    for (L, c) in V:
        b = _beta(L, c)
        w = Fraction(2) ** (-L)
        pos[(L, c)] = (float(b + w / 2), float(w))
    edges = []
    for e in E:
        a, b = tuple(e)
        child, parent = (a, b) if a[0] > b[0] else (b, a)
        edges.append((parent, child))
    return V, E, pos, edges


def bs_count_intervals(radius=7):
    """第二種算法：頂點 = 二進區間 [β, β + 2^{−L})（父 = 長度加倍的那個，子 = 兩半），從 [0, 1) 出發 BFS。"""
    root = (0, Fraction(0))
    def nb(v):
        L, b = v
        w = Fraction(2) ** (-L)
        par = (L - 1, b - (b % (2 * w)))
        return [par, (L + 1, b), (L + 1, b + w / 2)]
    seen, edges, front = {root}, set(), [root]
    for _ in range(radius):
        nxt = []
        for v in front:
            for u in nb(v):
                edges.add(frozenset((v, u)))
                if u not in seen:
                    seen.add(u)
                    nxt.append(u)
        front = nxt
    return len(seen), len(edges)


def to_disc_at(z, z0):
    z = np.asarray(z, complex)
    return (z - z0) / (z - np.conj(z0))


# ---------------------------------------------------------------- Sage
def sage_input():
    return {"genera": [1, 2, 3, 4], "comb_Q": [10, 40, 160], "schreier_perms": [list(p) for p in H.SCHREIER_PERMS],
            "schreier_words": schreier_words()[3]}


def _sage():
    return json.loads(SAGE_JSON.read_text(encoding="utf-8")) if SAGE_JSON.exists() else None


# ---------------------------------------------------------------- 核對
def check(verbose=True):
    import time
    t0 = time.time()
    H.check(verbose=False)
    n = N()
    # 01：f₀ = id、f₁ 落在 A、A 全程不動；軌跡是直線段（兩種：H 的公式 vs 極座標 r_t = (1 − t)r + t）
    P = annulus_points()
    F = annulus_flow(P)
    assert np.allclose(F[:, 0], P) and np.allclose(np.linalg.norm(F[:, -1], axis=1), 1, atol=1e-12)
    r, th = np.linalg.norm(P, axis=1), np.arctan2(P[:, 1], P[:, 0])
    for j, t in enumerate(np.linspace(0, 1, F.shape[1])):
        rt = (1 - t) * r + t
        assert np.allclose(F[:, j], np.c_[rt * np.cos(th), rt * np.sin(th)], atol=1e-12)
    circ = np.c_[np.cos(np.linspace(0, 6, 50)), np.sin(np.linspace(0, 6, 50))]
    assert np.allclose(annulus_flow(circ)[:, 4], circ)
    S = square_points()
    G = square_flow(S)
    assert (np.abs(G[:, -1] - 0.5).max(1) > 0.5 - 1e-12).all()
    edge = np.c_[np.linspace(0, 1, 30), np.zeros(30)]
    assert np.allclose(square_flow(edge)[:, 5], edge)
    e = square_edge(S)
    lands = np.where(np.isclose(np.abs(G[:, -1, 1] - 0.5), 0.5), 0, 1)
    assert (e == lands).all()
    assert (n["chi_T2"], n["chi_T2_punct"], n["chi_wedge2"]) == (0, -1, -1)
    # 02：齒數兩種算法（＋Sage 的 euler_phi）；球裡的段數 = H.comb_pieces（兩種）
    sg = _sage()
    for Q in (10, 40, 160):
        assert tooth_count(Q) == tooth_count(Q, "phi")
        if sg:
            assert tooth_count(Q) == sg["teeth"][str(Q)], Q
    for Q, want in zip((10, 40, 160), (6, 98, 1561)):
        k = len(comb_ball(0.2, Q))
        assert k == want == H.comb_pieces(0.2, Q) == H.comb_pieces(0.2, Q, "totient"), (Q, k)
    # 03：V = 1、χ = 2 − 2g／2 − g；H₁ = ℤ^{2g}／ℤ^{g−1}⊕ℤ₂（Smith vs 公式 vs Sage）
    for g in (1, 2, 3, 4):
        M, Nn = word_info("M", g), word_info("N", g)
        assert M["V"] == Nn["V"] == 1 and M["chi"] == 2 - 2 * g and Nn["chi"] == 2 - g
        assert H.polygon_surface(M["word"], "bfs")["V"] == 1 and H.polygon_surface(Nn["word"], "bfs")["V"] == 1
        assert M["ab"] == (2 * g, []) and Nn["ab"] == (g - 1, [2]), (M["ab"], Nn["ab"])
        if sg:
            assert sorted(sg["ab_M"][str(g)]) == [0] * (2 * g) and sorted(sg["ab_N"][str(g)]) == [0] * (g - 1) + [2], g
            assert sg["chi_M"][str(g)] == 2 - 2 * g and sg["chi_N"][str(g)] == 2 - g
    # 04：(v, e, f) = H.delaunay_vef 兩種；每條邊兩側各一面（3·三角形數 + 凸包邊數 = 2e）；投影到球面上
    for k in (6, 20, 60):
        C = sphere_cells(k)
        v, e_, f = C["vef"]
        assert C["vef"] == H.delaunay_vef(k) == H.delaunay_vef(k, "hull") == n["delaunay_vef"][k]
        assert 3 * len(C["T"]) + len(C["hull"]) == 2 * e_ and v - e_ + f == 2
        assert np.allclose(np.linalg.norm(C["X"], axis=1), 1)
    assert n["delaunay_vef"][6] == (6, 10, 6) and n["delaunay_vef"][20] == (20, 48, 30) and n["delaunay_vef"][60] == (60, 169, 111)
    # 05：畫的每一對纖維環繞數都是 ±1（Gauss 積分；同號），一對再用投影交叉點
    Fb = hopf_fibres()
    L = np.array(pair_links(Fb))
    assert np.abs(np.abs(L) - 1).max() < 0.02 and (np.sign(L) == np.sign(L[0])).all(), np.abs(np.abs(L) - 1).max()
    assert abs(H.linking_crossings(Fb[0][2], Fb[17][2]) - H.linking_gauss(Fb[0][2], Fb[17][2])) < 0.02   # 帶號比（2026-11-16 hcore 修正符號後）
    assert n["hopf_link"] == 1 and abs(n["hopf_link_gauss"] - 1) < 5e-3
    # 06：項鍊的 Betti 數 (1, 1, 5)、χ = 5；相鄰的珠子相切
    assert n["necklace_betti"] == {"X": (1, 1, 5), "Y": (1, 1, 5), "W": (1, 1, 5)} and n["necklace_chi"] == 5
    c, rb = bead_centres(5)
    assert abs(np.linalg.norm(c[0] - c[1]) - 2 * rb) < 1e-12
    # 07：每個同倫的迴圈的提升都從 0 走到 3（unwrap vs θ/2π vs 繞數積分）；其他 n 也是
    for co in HOMOTOPY:
        s, th, h = lift(3, co)
        assert abs(h[-1] - 3) < 1e-9 and np.allclose(h, th / (2 * PI), atol=1e-9)
        assert abs(H.winding_integral(np.exp(1j * th)) - 3) < 1e-3
    for k in (-2, -1, 0, 1, 2, 4, 5):
        s, th, h = lift(k, H.LIFT_COEFFS)
        assert abs(h[-1] - k) < 1e-9
    assert abs(n["lift_end"] - 3) < 1e-9
    # 08：每個畫的半徑：繞數（展開輻角 vs 數圓內的根）；squash 不改繞數
    for r in fta_radii():
        w = H.fta_winding(r)
        assert w == H.fta_winding(r, "roots")
        z = squash(fta_image(r))
        assert int(round(np.diff(np.unwrap(np.angle(z))).sum() / (2 * PI))) == w
    assert n["fta_moduli"] == [0.578, 0.618, 0.908, 1.283, 1.294] and n["fta_degree"] == 5 and n["fta_wind_r12"] == 3
    # 09：x* 與 −x* 的 f 相同；赤道繞數 −1；四面體沒有對蹠同色；limb_view 讓 x 在輪廓上
    x, fx = H.bu_pair()
    assert np.abs(H.bu_f(np.array(x)) - H.bu_f(-np.array(x))).max() < 1e-9
    assert n["bu_x"] == (-0.192, 0.932, 0.306) and n["bu_TP"] == (-0.71, -0.33) and n["bu_winding"] == -1
    rr, uu, dd = globe_basis(*limb_view(x, 0.5))
    assert abs(np.dot(dd, x)) < 1e-9
    xs = H.sph(*np.meshgrid(np.linspace(0.01, PI - 0.01, 80), np.linspace(0, 2 * PI, 160)))
    lab = H.tetra_label(xs).argmax(-1)
    assert (lab != H.tetra_label(-xs).argmax(-1)).all()
    assert n["ls_sets"] == (2,)
    xl, sets, _ = H.ls_pair()
    assert H.ls_labels(np.array(xl)) == 2 or H.ls_labels(-np.array(xl)) == 2
    # 10：442 個字 = 442 個相異矩陣（±）= 442 條相異的樹邊；兩種計數；Farey 766
    E = psl2_edges(12)
    keys = {max(m, tuple(-v for v in m)) for _, _, m, _ in E}
    assert len(E) == len(keys) == 442 == H.psl2_word_count(12) == H.psl2_word_count(12, "formula") == n["psl2_words_le12"]
    zi, zr = psl2_points(E)
    ends = {(round(a.real, 9), round(a.imag, 9), round(b.real, 9), round(b.imag, 9)) for a, b in zip(zi, zr)}
    assert len(ends) == 442 and np.abs(zr[0]) < 1e-12 and (np.abs(zi) < 1).all()
    for k, (_, g, m, p) in enumerate(E[1:], 1):          # 樹的結構：S 共用 i 那端、U 共用 ρ 那端
        if g == "S":
            assert abs(zi[k] - zi[p]) < 1e-9
        else:
            assert abs(zr[k] - zr[p]) < 1e-9
    assert n["farey_triangles"] == 766 == H.farey_count(8, "formula")
    # 11：H₁ 的秩（Wirtinger 的交換化 vs 分支數）；同態數（子計畫已用兩種算法＋Sage）
    for name, comp in (("unlink", 2), ("hopf", 2), ("borromean", 3)):
        assert link_ab(name) == (comp, [])
    for mn in ((2, 3), (3, 4)):
        assert knot_ab(*mn) == (1, [])
    assert n["link_S3"] == {"unlink": 36, "hopf": 18, "borromean": 138} and n["free3_S3"] == 216
    assert n["knot_homs"][(2, 3)] == {"S3": 12, "S4": 96, "A5": 360} and n["knot_homs"][(3, 4)] == {"S3": 12, "S4": 144, "A5": 360}
    for mn, G in (((2, 3), "S4"), ((3, 4), "S4")):
        assert H.knot_hom_counts(*mn, H.GROUPS[G](), "powers") == n["knot_homs"][mn][G]
    # 12：長度 4(n − 1)（約化 vs 公式）；指數和全 0
    assert earring_lengths() == earring_lengths(method="formula") == n["earring_lengths"] == list(range(4, 41, 4))
    for k in range(2, 12):
        assert exp_sums(k) == [0] * k
    # 13：約化字數；提升不回頭（每步離根更遠）；Schreier 生成元都是 0 的穩定子裡的迴圈；個數 = 1 + 7(2 − 1)
    assert n["reduced_words"] == [4, 12, 36, 108] == [H.reduced_word_count(k, "formula") for k in range(1, 5)]
    assert H.reduce(list(WORD_F7)) == list(WORD_F7)
    tree, gens, path, words = schreier_words()
    assert len(tree) == 6 == n["ns_tree"] and len(words) == 8 == n["ns_rank"] == 1 + 7 * (2 - 1)
    for w in words:
        assert trace(H.SCHREIER_PERMS, w) == 0 and w
    for v, pw in path.items():
        assert trace(H.SCHREIER_PERMS, pw) == v
    if sg:
        assert sg["schreier_index"] == 7 and sg["schreier_rank"] == 8 and sg["schreier_in_stab"] is True
    # 14：單值置換（Newton vs np.roots）
    M1, M2 = H.monodromy(), H.monodromy("roots")
    assert (M1["La"], M1["Lb"], M1["Lbig"]) == (M2["La"], M2["Lb"], M2["Lbig"]) and M1["group_order"] == 6
    B = braid(M1)
    assert len(B) == 3 and np.allclose(sorted(B[j][0, 0] for j in range(3)), [-math.sqrt(3), 0, math.sqrt(3)], atol=1e-9)
    # 15：洞數、χ、同態數（子計畫）
    assert n["plate_holes"] == {"M11": 11, "M3": 3} and n["chi_M11"] == -20 == 5 * n["chi_M3"]
    assert n["hom_M3_Z5"] == 15625 == 5 ** 6 and n["normal_index5_M3"] == 3906
    # 16：V、E（H.bs_tree vs 區間 BFS vs 公式）；版面的區間是樹（子在父的區間裡、兩個子各占一半）
    V, E2, pos, edges = bs_layout(7)
    assert (len(V), len(E2)) == bs_count_intervals(7) == (382, 381) == (n["bs_V"], n["bs_E"]) == (1 + 3 * (2 ** 7 - 1), 3 * (2 ** 7 - 1))
    for par, ch in edges:
        (xp, wp), (xc, wc) = pos[par], pos[ch]
        assert abs(wc - wp / 2) < 1e-12 and abs(abs(xc - xp) - wp / 4) < 1e-12
    assert n["ab_BS12"] == r"\mathbb Z"
    if verbose:
        print(f"hatcher_forms：全部核對通過（{time.time() - t0:.1f} 秒；Sage json {'有' if sg else '沒有'}）")
    return True


if __name__ == "__main__":
    if "--sage-input" in sys.argv:
        (HERE / "sage_check" / "hatcher_in.json").write_text(json.dumps(sage_input()), encoding="utf-8")
    else:
        check()
