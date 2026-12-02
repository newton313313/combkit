"""
basic_ident.py（由 armstrong_bt 的 codes\\utils\\bt_ident.py 同步）—— Armstrong《Basic Topology》第 4 章 Identification spaces 的數學（純 Python＋numpy，不 import manim）

（相對路徑以 manim\\projects\\armstrong_bt\\codes\\ 為基準。場景記作 BI4：from utils import basic_ident as BI4。）
畫面上的每一個數字都由這裡算，場景 assert 後再畫。

一、Möbius 帶與粘合拓撲（§4.1–4.2）
    mobius_partner(x, y)：R = [0,3] × [0,1] 上 (0, y) ~ (3, 1 − y)；mobius_point(x, y)：放進 𝔼³ 的位置（粘起來的點落在同一處）
    quotient_topology(X, opens, classes)：有限空間的粘合拓撲（O 開 ⇔ π⁻¹(O) 開）；FINITE_EX：三點的例子粘成不分明空間
    torus_classes(n)：正方形格點 (i/n, j/n) 依 f(x, y) = (e^{2πix}, e^{2πiy}) 分類：4 點一類 1 個、2 點一類 2(n − 1) 個、單點 (n − 1)² 個，共 n² 類
    cone_point(x, t)：幾何錐 t v + (1 − t) x（引理 4.5）；ball_to_sphere(p)：Bⁿ → Sⁿ，邊界全部送到北極
二、粘合引理（§4.2）
    GLUE_BAD：[0,1) 上 0、[1,2] 上 1，X 不是閉的 ⇒ 粘起來不連續；fig42_arc(n)：圖 4.2 的第 n 段弧 [2π(1 − 2^{1−n}), 2π(1 − 2^{−n})]；
    first_arc_within(eps)：p 的 eps 鄰域碰到的第一段弧（子空間拓撲下 p 的鄰域一定碰到後面的弧；粘合拓撲下不必）
    coset_meets(alpha, lo, hi)：ℝ/ℚ 不分明的見證——alpha + r ∈ (lo, hi) 的有理數 r
三、胞腔複形與商空間（軌道空間、把子複形捏成一點），同調用自己寫的 Smith 標準形（Sage 用 ChainComplex 對照）
    cube_complex(shape, periodic)、cube_surface(m)、quotient(cx, g, norm)（Z₂ 作用）、collapse(cx, parts)、homology(cx)
    SPACES：各個例子（名字 → (複形, 預期的空間)）；lens_complex(p, q)：問題 33 的雙角錐 → L(p, q)
四、拓撲群（§4.3）
    quat_mul、quat_to_rot(q)：S³ → SO(3)（q 與 −q 給同一個旋轉）；rot_path(t)：繞 z 軸轉 t，四元數 cos(t/2) + sin(t/2)k
    steps_to_reach(theta, eps)：定理 4.11——S¹ 上 (−eps, eps) 的弧走幾步到 theta；gl_path_det(t)：I → diag(1, −1) 的直線路徑的行列式 1 − 2t
    o2_relations()：問題 23（B² = I、BAB⁻¹ = A⁻¹）；o2_not_product()：O(2) 不交換、SO(2) × Z₂ 交換（問題 16）
五、軌道空間（§4.4）
    TORUS_ACTIONS：環面上三個 Z₂ 作用 → 球面、環面、Klein 瓶（圖 4.3）＋問題 27 的圓柱
    stabilizer_check(n)：O(n) → Sⁿ⁻¹，A ↦ A e₁ 的纖維是 O(n − 1) 的陪集
    flow_segments(slope, k)、bottom_hits(N, slope)、gap_lengths(N)、closest_returns(K)：斜率 √2 的無理流（1、3、7、17、41）
    dirichlet(group, p)：圖 4.5 三個平面晶體群的 Dirichlet 基本區域（精確有理數；面積 1、1/2、1/2）
六、習題：p2_embed / p2_recover（問題 10）、kb_e5 / kb_e4（問題 11、12）、HAWAII（問題 5）
七、Sage 對照：check() 讀 sage_check/bt_ident_sage.json（先 python utils/bt_ident.py --sage-input，再在 sage_check\\ 裡 sage_run.bat bt_ident_sage.py）
"""
import itertools
import json
import math
from fractions import Fraction as F
from pathlib import Path

import numpy as np

SAGE_DIR = Path(__file__).resolve().parent / "data"
TAU = 2 * math.pi


# =============================================================================
# 一、Möbius 帶與粘合拓撲
# =============================================================================
def mobius_partner(x, y):
    """R = [0,3] × [0,1]；垂直邊上的點 (0, y) 和 (3, 1 − y) 粘在一起，其他點自成一類。"""
    if x == 0:
        return (3, 1 - y)
    if x == 3:
        return (0, 1 - y)
    return None


def mobius_point(x, y, R=1.6, w=1.0):
    """R 的點 (x, y) 在 𝔼³ 裡的 Möbius 帶上的位置：繞一圈 u = 2πx/3，寬度方向轉半圈。"""
    u, s = TAU * x / 3, (y - 0.5) * w
    return np.array([(R + s * math.cos(u / 2)) * math.cos(u), (R + s * math.cos(u / 2)) * math.sin(u), s * math.sin(u / 2)])


def quotient_topology(X, opens, classes):
    """有限空間 X（opens：開集的 frozenset 列表）依 classes（分割）粘合；回傳商空間的開集（以類別編號的 frozenset 表示）。"""
    idx = {x: i for i, c in enumerate(classes) for x in c}
    assert set(idx) == set(X)
    out = []
    for r in range(len(classes) + 1):
        for S in itertools.combinations(range(len(classes)), r):
            pre = frozenset(x for x in X if idx[x] in S)
            if pre in opens:
                out.append(frozenset(S))
    return out


FINITE_EX = dict(X=("a", "b", "c"), opens=[frozenset(), frozenset("a"), frozenset("ab"), frozenset("abc")], classes=[("a", "c"), ("b",)])


def torus_classes(n):
    """格點 (i/n, j/n)（0 ≤ i, j ≤ n）依 (i mod n, j mod n) 分類 → {類的大小: 個數}。"""
    cl = {}
    for i in range(n + 1):
        for j in range(n + 1):
            cl.setdefault((i % n, j % n), []).append((i, j))
    sizes = {}
    for v in cl.values():
        sizes[len(v)] = sizes.get(len(v), 0) + 1
    return dict(sorted(sizes.items(), reverse=True)), len(cl)


def cone_point(x, t, v=None):
    """幾何錐：t v + (1 − t) x，v = (0, …, 0, 1)；x 是 𝔼ⁿ 的點（放進 𝔼ⁿ⁺¹ 的 xₙ₊₁ = 0）。"""
    x = np.append(np.asarray(x, float), 0.0)
    v = np.eye(len(x))[-1] if v is None else np.asarray(v, float)
    return t * v + (1 - t) * x


def ball_to_sphere(p):
    """Bⁿ → Sⁿ：半徑 r 的點送到「離南極 πr 弧度」的地方；r = 1（整個邊界）全部到北極。"""
    p = np.asarray(p, float)
    r = float(np.linalg.norm(p))
    d = p / r if r > 0 else np.zeros_like(p)
    return np.append(math.sin(math.pi * r) * d, -math.cos(math.pi * r))


# =============================================================================
# 二、粘合引理、圖 4.2、ℝ/ℚ
# =============================================================================
GLUE_BAD = dict(X="[0,1)", Y="[1,2]", f=0, g=1)                    # X 在 X ∪ Y = [0,2] 裡不是閉的（1 是極限點）


def glue_bad(x):
    return 0 if x < 1 else 1


def fig42_arc(n):
    return (TAU * (1 - 2.0 ** (1 - n)), TAU * (1 - 2.0 ** (-n)))


def first_arc_within(eps):
    """p = 角度 0（= 2π）；第 n 段弧的右端離 p 2π·2^{−n}；回傳第一個 < eps 的 n。"""
    n = 1
    while TAU * 2.0 ** (-n) >= eps:
        n += 1
    return n


def coset_meets(alpha, lo, hi):
    """取 (lo + hi)/2 − alpha 的小數第 d 位四捨五入（d = 1, 2, …），第一個讓 alpha + r 落進 (lo, hi) 的 r。"""
    for d in range(1, 12):
        r = F(round(((lo + hi) / 2 - alpha) * 10 ** d), 10 ** d)
        if lo < alpha + r < hi:
            return r


# =============================================================================
# 三、胞腔複形（方格）、Z₂ 商、捏點、同調
# =============================================================================
def _cube_bd(cell, norm):
    base, axes = cell
    out = {}
    for i, a in enumerate(axes):
        rest = axes[:i] + axes[i + 1:]
        up = list(base)
        up[a] += 1
        for b, s in ((tuple(up), 1), (base, -1)):
            f = (norm(b), rest)
            out[f] = out.get(f, 0) + s * (-1) ** i
    return {f: c for f, c in out.items() if c}


def _complex(cells, norm):
    return dict(cells=cells, bd={k: {c: _cube_bd(c, norm) for c in cells[k]} for k in cells if k > 0}, norm=norm)


def cube_complex(shape, periodic):
    """方格複形：週期的軸是圓、不週期的軸是線段 [0, L]。胞腔 = (左下角, 方向軸)。"""
    d = len(shape)
    cells = {k: [] for k in range(d + 1)}
    for k in range(d + 1):
        for axes in itertools.combinations(range(d), k):
            ranges = [range(shape[a]) if (periodic[a] or a in axes) else range(shape[a] + 1) for a in range(d)]
            cells[k] += [(b, axes) for b in itertools.product(*ranges)]
    return _complex(cells, lambda b: tuple(x % shape[a] if periodic[a] else x for a, x in enumerate(b)))


def cube_surface(m):
    """立方體 [−m, m]³ 的表面（= S²），每面 (2m)² 個小方格。"""
    cells = {0: [], 1: [], 2: []}
    for k in range(3):
        for axes in itertools.combinations(range(3), k):
            ranges = [range(-m, m) if a in axes else range(-m, m + 1) for a in range(3)]
            for b in itertools.product(*ranges):
                if any(abs(b[c]) == m for c in range(3) if c not in axes):
                    cells[k].append((b, axes))
    return _complex(cells, tuple)


def act(g, cell, norm):
    """g = (A, t)：A[a] = (σ(a), ±1) 表示 A e_a = ±e_σ(a)，x ↦ A x + t。回傳 (像胞腔, 定向的正負號)。"""
    A, t = g
    base, axes = cell
    y = list(t)
    for a, x in enumerate(base):
        y[A[a][0]] += A[a][1] * x
    sign, new = 1, []
    for a in axes:
        j, s = A[a]
        new.append(j)
        sign *= s
        if s < 0:
            y[j] -= 1
    sign *= (-1) ** sum(1 for i in range(len(new)) for k in range(i + 1, len(new)) if new[i] > new[k])
    return (norm(tuple(y)), tuple(sorted(new))), sign


def quotient(cx, g):
    """被 Z₂ = {1, g} 作用的商複形；要求：被 g 映到自己的胞腔是逐點固定的（否則不是胞腔作用）。"""
    norm = cx["norm"]
    rep = {}
    for k, cl in cx["cells"].items():
        for c in cl:
            im, s = act(g, c, norm)
            if im == c:
                A, t = g
                assert s == 1 and all(A[a] == (a, 1) for a in c[1]), ("胞腔被翻轉", c)
                assert act(g, (c[0], ()), norm)[0] == (c[0], ()), ("胞腔被移動", c)
                rep[c] = (c, 1)
            else:
                r = min(c, im)
                rep[c] = (r, 1 if r == c else s)
    cells = {k: sorted({rep[c][0] for c in cl}) for k, cl in cx["cells"].items()}
    bd = {}
    for k in cells:
        if k == 0:
            continue
        bd[k] = {}
        for r in cells[k]:
            out = {}
            for f, co in cx["bd"][k][r].items():
                fr, s = rep[f]
                out[fr] = out.get(fr, 0) + co * s
            bd[k][r] = {f: c for f, c in out.items() if c}
    return dict(cells=cells, bd=bd, norm=norm)


def collapse(cx, parts):
    """把每個子複形 parts[i]（判斷胞腔的函式）各自捏成一點 ('*', i)。"""
    A = [{c for k in cx["cells"] for c in cx["cells"][k] if p(c)} for p in parts]
    for Ai in A:                                                     # 必須是子複形（面也在裡面）
        for c in Ai:
            k = len(c[1])
            if k:
                assert all(f in Ai for f in cx["bd"][k][c]), ("不是子複形", c)
    where = {c: i for i, Ai in enumerate(A) for c in Ai}
    cells = {k: [c for c in cl if c not in where] for k, cl in cx["cells"].items()}
    cells[0] += [("*", i) for i in range(len(A))]
    bd = {}
    for k in cells:
        if k == 0:
            continue
        bd[k] = {}
        for c in cells[k]:
            out = {}
            for f, co in cx["bd"][k][c].items():
                if f in where:
                    if k != 1:
                        continue
                    f = ("*", where[f])
                out[f] = out.get(f, 0) + co
            bd[k][c] = {f: x for f, x in out.items() if x}
    return dict(cells=cells, bd=bd, norm=cx.get("norm"))


def matrices(cx):
    idx = {k: {c: i for i, c in enumerate(cl)} for k, cl in cx["cells"].items()}
    D = {}
    for k in cx["bd"]:
        M = [[0] * len(cx["cells"][k]) for _ in cx["cells"][k - 1]]
        for c, fs in cx["bd"][k].items():
            for f, co in fs.items():
                M[idx[k - 1][f]][idx[k][c]] += co
        D[k] = M
    return D


def smith_diag(M):
    """整數矩陣的 Smith 標準形對角元（非零的，絕對值）。"""
    A = [row[:] for row in M]
    m, n = len(A), (len(A[0]) if A else 0)
    diag, t = [], 0
    while t < min(m, n):
        piv = None
        for i in range(t, m):
            for j in range(t, n):
                if A[i][j] and (piv is None or abs(A[i][j]) < abs(A[piv[0]][piv[1]])):
                    piv = (i, j)
        if piv is None:
            break
        while True:
            i, j = piv
            A[t], A[i] = A[i], A[t]
            for row in A:
                row[t], row[j] = row[j], row[t]
            p = A[t][t]
            for i in range(t + 1, m):
                q = A[i][t] // p
                if q:
                    A[i] = [a - q * b for a, b in zip(A[i], A[t])]
            for j in range(t + 1, n):
                q = A[t][j] // p
                if q:
                    for row in A:
                        row[j] -= q * row[t]
            rest = [(i, t) for i in range(t + 1, m) if A[i][t]] + [(t, j) for j in range(t + 1, n) if A[t][j]]
            if rest:
                piv = min(rest, key=lambda ij: abs(A[ij[0]][ij[1]]))
                continue
            bad = next(((i, j) for i in range(t + 1, m) for j in range(t + 1, n) if A[i][j] % p), None)
            if bad:
                A[t] = [a + b for a, b in zip(A[t], A[bad[0]])]
                piv = (t, t)
                continue
            break
        diag.append(abs(A[t][t]))
        t += 1
    return diag


def homology(cx):
    """回傳每一維的不變量（Sage 的寫法：0 代表 ℤ，d > 1 代表 ℤ/d；排序過）。"""
    D = matrices(cx)
    top = max(cx["cells"])
    sn = {k: smith_diag(D[k]) if k in D and D[k] and D[k][0] else [] for k in range(1, top + 1)}
    out = []
    for k in range(top + 1):
        nk = len(cx["cells"][k])
        rk, rk1 = len(sn.get(k, [])), len(sn.get(k + 1, []))
        tors = [d for d in sn.get(k + 1, []) if d > 1]
        out.append(sorted(tors + [0] * (nk - rk - rk1)))
    return out


def euler(cx):
    return sum((-1) ** k * len(cl) for k, cl in cx["cells"].items())


def name_of(inv):
    """不變量 → 文字，例如 [2, 0] → 'ℤ ⊕ ℤ/2'。"""
    if not inv:
        return "0"
    parts = []
    z = inv.count(0)
    if z:
        parts.append("ℤ" if z == 1 else f"ℤ^{z}")
    parts += [f"ℤ/{d}" for d in inv if d]
    return " ⊕ ".join(parts)


ID2 = (((0, 1), (1, 1)), (0, 0))


def _g2(a, b, t):                                                    # (x, y) ↦ (a x + t₀, b y + t₁)
    return (((0, a), (1, b)), t)


N_T = 4                                                              # 環面的格子 4 × 4（偶數：轉半圈要落在格線上）
TORUS_ACTIONS = {                                                    # 角座標 (θ, φ)；書上 T 是 (x − 3)² + z² = 1 繞 z 軸
    "a": dict(book="(x, y, z) ↦ (x, −y, −z)：繞 x 軸轉 π", g=_g2(-1, -1, (0, 0)), space="S2", name="球面"),
    "b": dict(book="(x, y, z) ↦ (−x, −y, z)：繞 z 軸轉 π", g=_g2(1, 1, (N_T // 2, 0)), space="T2", name="環面"),
    "c": dict(book="(x, y, z) ↦ (−x, −y, −z)：對原點反射", g=_g2(1, -1, (N_T // 2, 0)), space="K", name="Klein 瓶"),
    "cyl": dict(book="問題 27：(x, y, z) ↦ (x, y, −z)：對 xy 平面反射", g=_g2(1, -1, (0, 0)), space="S1", name="圓柱（環帶）"),
}


def lens_complex(p, q):
    """問題 33 的雙角錐粘成 L(p, q)：頂點 a（所有 aᵢ）、b（b₀ = b_q）；邊 E = [aᵢ, aᵢ₊₁]、Fᵢ = [aᵢ, b₀]；三角形 Tᵢ；一個 3 胞腔。"""
    assert math.gcd(p, q) == 1
    E, Fs, Ts = ("E",), [("F", i) for i in range(p)], [("T", i) for i in range(p)]
    cells = {0: [("a",), ("b",)], 1: [E] + Fs, 2: Ts, 3: [("X",)]}
    bd = {1: {E: {}, **{f: {("b",): 1, ("a",): -1} for f in Fs}},
          2: {("T", i): {E: 1, ("F", (i + 1) % p): 1, ("F", i): -1} for i in range(p)},
          3: {("X",): {}}}                                           # ∂E = a − a = 0；∂X = Σ Tᵢ − Σ L_j，L_{i+q} 粘成 Tᵢ ⇒ 0
    return dict(cells=cells, bd=bd)


def _spaces():
    T = cube_complex((N_T, N_T), (True, True))
    cyl = cube_complex((4, 2), (True, False))
    S = cube_surface(1)
    sq = cube_complex((3, 3), (False, False))
    mob = quotient(cyl, _g2(1, -1, (2, 2)))                          # 問題 26：(x, y) ↦ (x + 1, 1 − y) 在 ℝ × [0,1]；這裡先繞成圓柱再除 Z₂
    sp = {
        "torus": (T, "T2"),
        "torus_a": (quotient(T, TORUS_ACTIONS["a"]["g"]), "S2"),
        "torus_b": (quotient(T, TORUS_ACTIONS["b"]["g"]), "T2"),
        "torus_c": (quotient(T, TORUS_ACTIONS["c"]["g"]), "K"),
        "torus_cyl": (quotient(T, TORUS_ACTIONS["cyl"]["g"]), "S1"),
        "P2": (quotient(S, ((((0, -1), (1, -1), (2, -1)), (0, 0, 0)))), "P2"),
        "mobius": (mob, "S1"),
        "mobius_pinched": (collapse(mob, [lambda c: isinstance(c[1], tuple) and len(c[1]) < 2 and c[0][1] in (0, 2) and 1 not in c[1]]), "P2"),
        "disc_pinched": (collapse(sq, [lambda c: len(c[1]) < 2 and (any(c[0][a] in (0, 3) for a in range(2) if a not in c[1]))]), "S2"),
        "cyl_ends": (collapse(cyl, [lambda c: len(c[1]) < 2 and 1 not in c[1] and c[0][1] == 0,
                                    lambda c: len(c[1]) < 2 and 1 not in c[1] and c[0][1] == 2]), "S2"),
        "torus_ml": (collapse(T, [lambda c: len(c[1]) < 2 and ((c[0][0] == 0 and 0 not in c[1]) or (c[0][1] == 0 and 1 not in c[1]))]), "S2"),
        "sphere_equator": (collapse(S, [lambda c: len(c[1]) < 2 and 2 not in c[1] and c[0][2] == 0]), "S2vS2"),
        "lens_2_1": (lens_complex(2, 1), "RP3"),
        "lens_5_2": (lens_complex(5, 2), None),
    }
    return sp


SPACES = _spaces()
EXPECT = {"S2": [[0], [], [0]], "T2": [[0], [0, 0], [0]], "K": [[0], [0, 2], []], "P2": [[0], [2], []], "S1": [[0], [0], []],
          "S2vS2": [[0], [], [0, 0]], "RP3": [[0], [2], [], [0]]}


def problem7_table():
    """問題 7 (a)–(c) 與問題 2、Bⁿ/Sⁿ⁻¹ 的同調（(d) 是無限的，見導讀）。"""
    keys = ["cyl_ends", "torus_ml", "sphere_equator", "mobius_pinched", "disc_pinched"]
    return {k: [name_of(h) for h in homology(SPACES[k][0])] for k in keys}


# =============================================================================
# 四、拓撲群
# =============================================================================
def quat_mul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2, a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2, a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)


def quat_to_rot(q):
    """v ↦ q v q⁻¹ 在純四元數 (i, j, k) 上的矩陣；q 不必是單位的（除以 |q|²）。可用 Fraction。"""
    w, x, y, z = q
    N = w * w + x * x + y * y + z * z
    M = [[w * w + x * x - y * y - z * z, 2 * (x * y - w * z), 2 * (x * z + w * y)],
         [2 * (x * y + w * z), w * w - x * x + y * y - z * z, 2 * (y * z - w * x)],
         [2 * (x * z - w * y), 2 * (y * z + w * x), w * w - x * x - y * y + z * z]]
    return [[e / N for e in row] for row in M]


QUATS = [(1, 1, 0, 0), (1, 1, 1, 1), (2, 1, -1, 3), (0, 0, 0, 1), (3, 0, 4, 0)]


def rot_path(t):
    """繞 z 軸轉 t：四元數 (cos(t/2), 0, 0, sin(t/2))；t = 2π 時四元數是 −1，旋轉是 I。"""
    return (math.cos(t / 2), 0.0, 0.0, math.sin(t / 2))


def steps_to_reach(theta, eps):
    """定理 4.11：每步最多轉 eps（開弧 (−eps, eps)），到 theta 至少要幾步。"""
    return math.floor(theta / eps + 1e-9) + 1 if theta > 0 else 0       # 每步嚴格小於 eps：θ/ε 是整數 k 時要 k + 1 步


def gl_path_det(t):
    """I 到 diag(1, −1) 的直線路徑 (1 − t)I + t·diag(1, −1) 的行列式 = 1 − 2t：t = 1/2 時掉出 GL(2)。"""
    M = np.array([[1.0, 0], [0, 1 - 2 * t]])
    return float(np.linalg.det(M))


def rot2(a):
    return np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])


def refl2(a):
    """對角度 a/2 的直線反射（行列式 −1）。"""
    return np.array([[math.cos(a), math.sin(a)], [math.sin(a), -math.cos(a)]])


def o2_relations(a=0.7, b=1.9):
    A, B = rot2(a), refl2(b)
    return bool(np.allclose(B @ B, np.eye(2))), bool(np.allclose(B @ A @ np.linalg.inv(B), np.linalg.inv(A)))


def o2_not_product():
    A, B = rot2(math.pi / 2), refl2(0)
    return bool(not np.allclose(A @ B, B @ A))                       # O(2) 不交換；SO(2) × Z₂ 交換 ⇒ 不同構


# =============================================================================
# 五、軌道空間
# =============================================================================
def stabilizer_check(n=3, trials=20, seed=4):
    """A e₁ = B e₁ ⇒ A⁻¹B 固定 e₁ ⇒ A⁻¹B = diag(1, C)，C ∈ O(n − 1)。"""
    rng = np.random.default_rng(seed)
    e1 = np.eye(n)[0]
    for _ in range(trials):
        A, _ = np.linalg.qr(rng.normal(size=(n, n)))
        C, _ = np.linalg.qr(rng.normal(size=(n - 1, n - 1)))
        B = A @ np.block([[np.ones((1, 1)), np.zeros((1, n - 1))], [np.zeros((n - 1, 1)), C]])
        assert np.allclose(A @ e1, B @ e1)
        K = np.linalg.inv(A) @ B
        assert np.allclose(K[0], e1) and np.allclose(K[:, 0], e1) and np.allclose(K[1:, 1:].T @ K[1:, 1:], np.eye(n - 1))
    return True


SQ2 = math.sqrt(2)


def flow_segments(slope, k):
    """從 (0, 0) 出發、斜率 slope 的直線在單位正方形裡的前 k 段（碰到邊就從對邊進來）。"""
    segs, x, y = [], 0.0, 0.0
    for _ in range(k):
        tx, ty = (1 - x), (1 - y) / slope                             # 碰到右邊、上邊所需的 x 增量
        dx = min(tx, ty)
        x1, y1 = x + dx, y + dx * slope
        segs.append(((x, y), (x1, y1)))
        x, y = (0.0 if abs(x1 - 1) < 1e-12 else x1), (0.0 if abs(y1 - 1) < 1e-12 else y1)
    return segs


def bottom_hits(N, slope=SQ2):
    """直線 y = slope·x 碰到 y = k（k = 0..N−1）時的 x mod 1：環面上軌道和「底邊圓」的交點。"""
    return [(k / slope) % 1.0 for k in range(N)]


def gap_lengths(N, slope=SQ2):
    xs = sorted(bottom_hits(N, slope))
    gaps = [b - a for a, b in zip(xs, xs[1:])] + [1 - xs[-1] + xs[0]]
    return sorted({round(g, 9) for g in gaps}), max(gaps)


def closest_returns(K, slope=SQ2):
    """k = 1..K 裡，k/slope 離整數的距離創新低的 k（回到出發點附近最近的時刻）。"""
    best, out = 1.0, []
    for k in range(1, K + 1):
        d = abs(k / slope - round(k / slope))
        if d < best - 1e-15:
            best = d
            out.append(k)
    return out


def segments_until_closed(p, q):
    """斜率 q/p（最簡）的直線從 (0,0) 出發，在正方形裡走幾段回到原點（= p + q − 1）。"""
    segs, x, y, n = [], F(0), F(0), 0
    while True:
        tx, ty = 1 - x, (1 - y) * F(p, q)
        dx = min(tx, ty)
        x, y = x + dx, y + dx * F(q, p)
        n += 1
        x, y = (F(0) if x == 1 else x), (F(0) if y == 1 else y)
        if x == 0 and y == 0:
            return n


CRYST = {                                                            # 圖 4.5：生成元 → 群的元素（軌道點）
    "a": dict(name="兩個平移", orbit="T2"),
    "b": dict(name="三個半轉（繞 (0,0)、(1/2,0)、(0,1/2)）", orbit="S2"),
    "c": dict(name="兩個平行的滑移反射（沿 y = 0 與 y = 1/2，滑 1/2）", orbit="K"),
}
P_DIR = (F(1, 5), F(3, 20))


def cryst_orbit(key, p=P_DIR, R=3):
    x, y = p
    pts = []
    for m in range(-R, R + 1):
        for n in range(-R, R + 1):
            pts.append((x + m, y + n))
            if key == "b":
                pts.append((-x + m, -y + n))
            if key == "c":
                pts.append((x + F(1, 2) + m, -y + n))
    return [q for q in pts if q != p]


def dirichlet(key, p=P_DIR):
    """{x : |x − p| ≤ |x − g(p)|，所有 g} 的多邊形（精確有理數）→ (頂點, 面積)。"""
    poly = [(p[0] - 2, p[1] - 2), (p[0] + 2, p[1] - 2), (p[0] + 2, p[1] + 2), (p[0] - 2, p[1] + 2)]
    for q in cryst_orbit(key, p):
        a = (2 * (q[0] - p[0]), 2 * (q[1] - p[1]))
        b = q[0] ** 2 + q[1] ** 2 - p[0] ** 2 - p[1] ** 2              # a·x ≤ b
        new = []
        for i in range(len(poly)):
            P1, P2 = poly[i], poly[(i + 1) % len(poly)]
            v1, v2 = a[0] * P1[0] + a[1] * P1[1] - b, a[0] * P2[0] + a[1] * P2[1] - b
            if v1 <= 0:
                new.append(P1)
            if (v1 < 0 < v2) or (v2 < 0 < v1):
                s = v1 / (v1 - v2)
                new.append((P1[0] + s * (P2[0] - P1[0]), P1[1] + s * (P2[1] - P1[1])))
        poly = [pt for i, pt in enumerate(new) if pt != new[i - 1]]
    area = sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1] for i in range(len(poly))) / 2
    return poly, abs(area)


# =============================================================================
# 六、習題
# =============================================================================
def p2_embed(p):
    x, y, z = p
    return np.array([x * x - y * y, x * y, x * z, y * z])


def p2_recover(j):
    """從 j(p) 算回 ±p：x² + y² = √((x² − y²)² + 4(xy)²) 是實數才成立的關鍵一步。"""
    a, b, c, d = j
    s = math.sqrt(a * a + 4 * b * b)
    M = np.array([[(s + a) / 2, b, c], [b, (s - a) / 2, d], [c, d, 1 - s]])
    i = int(np.argmax(np.diag(M)))
    pi = math.sqrt(max(M[i, i], 0))
    return M[i] / pi


def kb_e5(x, y):
    return np.array([math.cos(x), math.cos(2 * y), math.sin(2 * y), math.sin(x) * math.cos(y), math.sin(x) * math.sin(y)])


def kb_e4(x, y):
    r = 2 + math.cos(x)
    return np.array([r * math.cos(2 * y), r * math.sin(2 * y), math.sin(x) * math.cos(y), math.sin(x) * math.sin(y)])


def kb_class(i, j, N, M):
    """[0, 2π] × [0, π] 的格點 (2πi/N, πj/M)：(0, y) ~ (2π, y)、(x, 0) ~ (2π − x, π)；回傳代表元。"""
    cands = {(i % N, j)}
    if j in (0, M):
        cands |= {((N - i) % N, M - j)}
    return min(cands)


def kb_injective(f, N=24, M=12):
    groups = {}
    for i in range(N + 1):
        for j in range(M + 1):
            key = tuple(np.round(f(TAU * i / N, math.pi * j / M), 9) + 0.0)
            groups.setdefault(key, set()).add(kb_class(i, j, N, M))
    return all(len(g) == 1 for g in groups.values()), len(groups)


HAWAII = dict(radii=[F(1, n) for n in range(1, 9)], X="⋃ 圓 (x − 1/n)² + y² = (1/n)²：有界閉 ⇒ 緊緻", Y="ℝ 的整數捏成一點：不緊緻（Vₙ = π((n, n+1)) 加上一個含整數的開集，沒有有限子覆蓋）")


# =============================================================================
# 七、自我測試與 Sage 對照
# =============================================================================
def check():
    # 一
    assert mobius_partner(0, F(3, 10)) == (3, F(7, 10)) and mobius_partner(1, 0.3) is None
    for y in np.linspace(0, 1, 11):
        assert np.allclose(mobius_point(0, y), mobius_point(3, 1 - y))
    pts = [(x, y) for x in np.linspace(0.05, 2.95, 30) for y in np.linspace(0, 1, 7)]
    P = np.array([mobius_point(*q) for q in pts])
    dmin = min(np.linalg.norm(P[i] - P[j]) for i in range(len(P)) for j in range(i + 1, len(P)))
    assert dmin > 0.05                                                # 內部一對一
    Y = quotient_topology(**FINITE_EX)
    assert Y == [frozenset(), frozenset({0, 1})]                       # 粘成兩點的不分明空間
    assert torus_classes(4) == ({4: 1, 2: 6, 1: 9}, 16)
    for n in (2, 3, 5):
        s, tot = torus_classes(n)
        assert tot == n * n and s == {4: 1, 2: 2 * (n - 1), 1: (n - 1) ** 2}
    assert np.allclose(cone_point((1, 0), 1), (0, 0, 1)) and np.allclose(cone_point((1, 0), 0.5), (0.5, 0, 0.5))
    for th in np.linspace(0, TAU, 9):
        assert np.allclose(ball_to_sphere((math.cos(th), math.sin(th))), (0, 0, 1))
    assert np.allclose(ball_to_sphere((0, 0)), (0, 0, -1))
    assert np.allclose(ball_to_sphere((1,)), ball_to_sphere((-1,))) and np.allclose(ball_to_sphere((0.5,)), (1, 0))
    for p in np.random.default_rng(1).uniform(-0.7, 0.7, (40, 2)):
        assert abs(np.linalg.norm(ball_to_sphere(p)) - 1) < 1e-12
    # 二
    assert glue_bad(0.999) == 0 and glue_bad(1) == 1
    assert fig42_arc(1) == (0.0, math.pi) and abs(fig42_arc(3)[0] - 1.5 * math.pi) < 1e-12
    assert first_arc_within(0.1) == 6 and first_arc_within(1.0) == 3
    r = coset_meets(SQ2, 0.3, 0.31)
    assert r == F(-111, 100)
    # 三
    for k, (cx, sp) in SPACES.items():
        h = homology(cx)
        if sp:
            assert h == EXPECT[sp], (k, h)
    assert homology(SPACES["lens_5_2"][0]) == [[0], [5], [], [0]]
    assert euler(SPACES["torus_a"][0]) == 2 and euler(SPACES["torus_c"][0]) == 0 and euler(SPACES["P2"][0]) == 1
    T = SPACES["torus"][0]
    assert [len(T["cells"][k]) for k in range(3)] == [16, 32, 16]
    assert [len(SPACES["torus_a"][0]["cells"][k]) for k in range(3)] == [10, 16, 8]   # 4 個固定點 + 6 對
    assert problem7_table()["sphere_equator"] == ["ℤ", "0", "ℤ^2"]
    # 四
    for q in QUATS:
        R = np.array(quat_to_rot(tuple(F(v) for v in q)), dtype=object)
        Rf = R.astype(float)
        assert np.allclose(Rf.T @ Rf, np.eye(3)) and abs(np.linalg.det(Rf) - 1) < 1e-12
        assert quat_to_rot(tuple(F(-v) for v in q)) == quat_to_rot(tuple(F(v) for v in q))
    for p_, q_ in itertools.combinations(QUATS, 2):
        A = np.array(quat_to_rot(quat_mul(p_, q_)), float)
        B = np.array(quat_to_rot(p_), float) @ np.array(quat_to_rot(q_), float)
        assert np.allclose(A, B)
    assert np.allclose(np.array(quat_to_rot((1, 1, 0, 0)), float), [[1, 0, 0], [0, 0, -1], [0, 1, 0]])   # 繞 x 軸 90°
    assert np.allclose(rot_path(TAU), (-1, 0, 0, 0)) and np.allclose(np.array(quat_to_rot(rot_path(TAU)), float), np.eye(3))
    assert steps_to_reach(math.radians(100), math.radians(15)) == 7 and steps_to_reach(7.3, 1) == 8
    assert steps_to_reach(math.radians(90), math.radians(15)) == 7 and steps_to_reach(3, 1) == 4
    assert gl_path_det(0.5) == 0 and gl_path_det(0) == 1 and gl_path_det(1) == -1
    assert o2_relations() == (True, True) and o2_not_product()
    # 五
    assert stabilizer_check(3) and stabilizer_check(4)
    segs = flow_segments(SQ2, 3)
    assert np.allclose(segs[0][1], (1 / SQ2, 1)) and np.allclose(segs[1][0], (1 / SQ2, 0)) and np.allclose(segs[1][1], (1, SQ2 - 1))
    assert np.allclose(segs[2][0], (0, SQ2 - 1))
    for N in (10, 50, 200):
        assert len(gap_lengths(N)[0]) <= 3                            # 三間隙定理
    assert gap_lengths(200)[1] < gap_lengths(10)[1] < 0.2
    assert closest_returns(50) == [1, 3, 7, 17, 41]
    assert segments_until_closed(3, 2) == 4 and segments_until_closed(1, 1) == 1 and segments_until_closed(5, 3) == 7
    D = {k: dirichlet(k) for k in CRYST}
    assert [D[k][1] for k in "abc"] == [1, F(1, 2), F(1, 2)]
    assert len(D["a"][0]) == 4
    # 六
    rng = np.random.default_rng(7)
    for _ in range(50):
        p = rng.normal(size=3)
        p /= np.linalg.norm(p)
        q = p2_recover(p2_embed(p))
        assert np.allclose(q, p) or np.allclose(q, -p)
    assert np.allclose(p2_embed((0.6, 0, 0.8)), p2_embed((-0.6, 0, -0.8)))
    assert kb_injective(kb_e5)[0] and kb_injective(kb_e4)[0]
    # 七、Sage
    sj = SAGE_DIR / "basic_ident_sage.json"
    if sj.exists():
        S = json.loads(sj.read_text(encoding="utf-8"))
        for k, (cx, sp) in SPACES.items():
            assert [sorted(v) for v in S["homology"][k]] == homology(cx), k
            if sp:
                nm = [sorted(v) for v in S["named"][sp]]
                assert nm + [[]] * (len(EXPECT[sp]) - len(nm)) == EXPECT[sp], sp     # S¹ 只有到 1 維
        for q, M in zip(QUATS, S["quat_rot"]):
            assert [[F(e) for e in row] for row in M] == quat_to_rot(tuple(F(v) for v in q))
        assert S["p2_components"] == 2 and S["kb_e5_components"] == 2 and S["kb_e4_components"] == 2
        assert S["sqrt2_numerators"] == closest_returns(50)
        for k in "abc":
            assert F(S["dirichlet"][k]["area"]) == D[k][1] and S["dirichlet"][k]["n_vertices"] == len(D[k][0])
        assert S["coset_ok"] is True
    return sj.exists()


def sage_input():
    out = {"complexes": {}}
    for k, (cx, sp) in SPACES.items():
        D = matrices(cx)
        top = max(cx["cells"])
        out["complexes"][k] = dict(dims=[len(cx["cells"][i]) for i in range(top + 1)],
                                   d={str(i): [[r, c, v] for r, row in enumerate(D[i]) for c, v in enumerate(row) if v] for i in D},
                                   space=sp)
    out["quats"] = QUATS
    out["p_dir"] = [str(v) for v in P_DIR]
    (SAGE_DIR / "basic_ident_input.json").write_text(json.dumps(out), encoding="utf-8")


if __name__ == "__main__":
    import sys

    sys.stdout.reconfigure(encoding="utf-8")
    if "--sage-input" in sys.argv:
        sage_input()
        print("寫出 sage_check/bt_ident_input.json")
    sage = check()
    print("bt_ident：Möbius、粘合拓撲、錐、粘合引理、商複形的同調、拓撲群、軌道空間、無理流、晶體群、嵌入全部驗證通過"
          + ("（含 Sage 對照）" if sage else "（Sage 未對照：還沒有 bt_ident_sage.json）"))
