"""
wedge_sum.py（由 wedge_sum 的 codes\\utils\\wedge.py 同步）—— 楔和（wedge sum）X∨Y 的數學（純 Python＋numpy，不 import manim）

（本檔的相對路徑以 manim\\projects\\wedge_sum\\codes\\ 為基準。）
    python utils/wedge.py      自我測試 check()，最後印出「wedge：…全部驗證通過」
內容依講義 ref\\Wedge_sum_feynman_lecture_v2.tex（§1–§13）。胞腔、同調、字與覆疊沿用 combkit：
at_cells（AC）、at_homology（AH）、at_pi1（AP）、smash（SM）。Sage 對照：sage_check\\wedge_sage.py → wedge_sage.json。

一、定義（W01）
    glue_segments(how)          兩條線段（各 3 個頂點）黏一點：how = "end"（端點對端點）| "mid"（端點對中點）→ AC.Graph
    cut_pieces(G)               每個頂點去掉以後剩幾塊（list）；線段最多 2、T 字有一個 3
二、楔和是加法（W02）
    MODELS = {"S1", "S2", "T", "RP2"}：單純複形的 facets（三角形邊界、四面體表面、7 頂點環面、6 頂點 ℝP²，頂點都從 0 起）
    wedge_facets(F, G)          黏 F 的頂點 0 與 G 的頂點 0（G 其他頂點改名）；wedge_many(*Fs)
    f_vector(F)                 (頂點, 邊, 三角形) 的個數；chi(F)
    groups(F)                   整數同調 [(rank, 撓係數)]（AH.DeltaComplex.simplicial(...).groups()）
    rose_chi(n) = 1 − n；surface_minus_point_chi(g) = 1 − 2g（= 2g 瓣花）
三、字與 Cayley 樹（W03）
    字＝字串，小寫是生成元、大寫是反元素（AP 的慣例）：reduce = AP.reduce、sanov = AP.sanov
    reduced_words(r, n)         長度恰為 n 的約化字（暴力列舉）；count_reduced(r, n) = 2r(2r−1)^{n−1}
    ball_size(n) = 2·3^n − 1（F₂ 的 Cayley 樹半徑 n 以內的頂點數）
    DIRS = {a: 右, A: 左, b: 上, B: 下}；tree_pos(w, L, lam)：約化字 w 在樹上的座標（第 i 步長 L·lam^i）
    tree_words(depth)           半徑 depth 以內的約化字；lift_path(w)：w 的每個前綴約化後（樹上走過的頂點）
    SANOV_AB, SANOV_BA, SANOV_COMM：ab、ba、aba⁻¹b⁻¹ 的 Sanov 矩陣（4 元組）
四、子群與覆疊（W04）
    hall_counts(r, K)           M. Hall 遞迴：F_r 指數 k 的子群個數，k = 1..K（r = 2：1, 3, 13, 71, 461）
    subgroup_counts(K)          暴力：連通（可遞）置換對 /(k−1)!
    INDEX2 = [Cover, …]（3 個指數 2 子群的陪集圖）、INDEX3（一個指數 3 的例子）；schreier_rank(k, n) = 1 + k(n − 1)
五、方格圖（W05）
    grid(m)                     m×m 方格圖（AC.Graph，頂點 r·m + c，座標 (c, r)）
    grid_tree(m)                從頂點 0 做 BFS 的生成樹（邊編號）；non_tree(m) 其餘的邊
    bad_square(m)               含兩條非樹邊的單位方格（四條邊的編號；第一個找到的）
    simple_cycles(m)            簡單迴圈個數：循環空間 2^{E−V+1} 個元素逐一檢查（4×4：213；3×3：13）
    spanning_tree_count(m)      Kirchhoff 矩陣樹定理（4×4：100352）
六、捏赤道（W06）
    loop_k(k, wiggle)           繞 k 圈、帶擾動的迴圈 s ↦ z(s)（numpy 複數）；sum_loop(f, g)：先 f 後 g
    winding(z)                  繞數（AP.winding_unwrap）
    s2_degree(k, m, N)          上半球 (θ, φ) ↦ (2θ, kφ)、下半球 (θ, φ) ↦ (2π − 2θ, −mφ)：拉回面積形式積分 /4π = k + m
    equator_complex(n)          Sⁿ 的「赤道」胞腔結構：每維兩個胞腔，∂ = [[1, −1], [1, −1]]
七、同調看不見（W07）
    torus_cw() = AH.cw_presentation("ab", ["abAB"])；wedge_s1s1s2_cw()：胞腔 (1, 2, 1)，微分全零
八、Smash 積（W08）
    smash_reduced(C, D) = SM.smash_groups（約化同調）、reduced_chi(cells)、SM.reduced_kunneth
九、夏威夷耳環（W09）
    missed_circles(eps)         開球 B(0, ε) 漏掉幾個圓：#{n : 2/n ≥ ε} = ⌊2/ε⌋（ε = 0.013 → 153）
    earring_circle(n, N)        第 n 圓（圓心 (1/n, 0)、半徑 1/n）的點；p_n = (2/n, 0)
    comm_word(N)                ∏_{n=2}^{N} [ℓ₁, ℓ_n] 的截斷（ℓ₁ = a，ℓ_n = 第 n 個字母）；kill(w, x) 刪掉生成元 x
十、連通和（W10）
    torus_wedge_torus()、torus_sum_torus()：7 頂點環面兩份，黏一點／挖掉三角形 {0, 1, 3} 沿邊界黏
check()
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np


from combkit import at_cells as AC  # noqa: E402
from combkit import at_homology as AH  # noqa: E402
from combkit import at_pi1 as AP  # noqa: E402
from combkit import smash as SM  # noqa: E402

SAGE_JSON = Path(__file__).resolve().parent / "data" / "wedge_sum_sage.json"


# ---------------------------------------------------------------------------------------------- 一、定義
def glue_segments(how: str) -> AC.Graph:
    """X = 0–1–2，Y = 3–4–5；end：2 ~ 3；mid：1 ~ 3（Y 的端點黏到 X 的中點）。"""
    target = {"end": 2, "mid": 1}[how]
    rel = lambda v: target if v == 3 else (v if v < 3 else v - 1)      # noqa: E731
    edges = [(0, 1), (1, 2)] + [(rel(a), rel(b)) for a, b in ((3, 4), (4, 5))]
    return AC.Graph(5, edges, name=how)


def cut_pieces(G: AC.Graph) -> list:
    out = []
    for v in range(G.n):
        keep = [u for u in range(G.n) if u != v]
        idx = {u: i for i, u in enumerate(keep)}
        E = [(idx[a], idx[b]) for a, b in G.edges if v not in (a, b)]
        out.append(AC.Graph(len(keep), E).components())
    return out


# ---------------------------------------------------------------------------------------------- 二、可加
MODELS = {
    "S1": [(0, 1), (1, 2), (0, 2)],
    "S2": [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)],
    "T": list(AH.TORUS7),
    "RP2": [tuple(v - 1 for v in f) for f in AH.RP2_6],
}


def _verts(F) -> list:
    return sorted({v for f in F for v in f})


def wedge_facets(F, G) -> list:
    """F 的頂點 0 與 G 的頂點 0 黏起來；G 的其他頂點改成 max(F)+1 起。"""
    off = max(_verts(F)) + 1
    return list(F) + [tuple(sorted(0 if v == 0 else v + off for v in g)) for g in G]


def wedge_many(*Fs) -> list:
    out = list(Fs[0])
    for G in Fs[1:]:
        out = wedge_facets(out, G)
    return out


def f_vector(F) -> tuple:
    faces = set()
    for f in F:
        for k in range(1, len(f) + 1):
            faces.update(itertools.combinations(sorted(f), k))
    top = max(len(f) for f in faces)
    return tuple(sum(1 for f in faces if len(f) == k) for k in range(1, top + 1))


def chi(F) -> int:
    return sum((-1) ** i * c for i, c in enumerate(f_vector(F)))


def groups(F) -> list:
    return AH.DeltaComplex.simplicial(F).groups()


def rose_chi(n: int) -> int:
    return 1 - n


def surface_minus_point_chi(g: int) -> int:
    return AC.surface(g).chi - 1          # 拿掉唯一的 2 胞腔


# ---------------------------------------------------------------------------------------------- 三、字與樹
reduce = AP.reduce
sanov = AP.sanov
LETTERS = "abcdefgh"


def reduced_words(r: int, n: int) -> list:
    al = LETTERS[:r] + LETTERS[:r].upper()
    out = [""]
    for _ in range(n):
        out = [w + x for w in out for x in al if not (w and w[-1] == x.swapcase())]
    return out


def count_reduced(r: int, n: int) -> int:
    return 1 if n == 0 else 2 * r * (2 * r - 1) ** (n - 1)


def ball_size(n: int) -> int:
    return 2 * 3 ** n - 1


DIRS = {"a": (1.0, 0.0), "A": (-1.0, 0.0), "b": (0.0, 1.0), "B": (0.0, -1.0)}


def tree_pos(w: str, L: float = 1.0, lam: float = 0.44) -> tuple:
    x = y = 0.0
    for i, c in enumerate(reduce(w)):
        dx, dy = DIRS[c]
        x += L * lam ** i * dx
        y += L * lam ** i * dy
    return x, y


def tree_words(depth: int) -> list:
    out = []
    for n in range(depth + 1):
        out += reduced_words(2, n)
    return out


def lift_path(w: str) -> list:
    return [reduce(w[:i]) for i in range(len(w) + 1)]


SANOV_AB = sanov("ab")
SANOV_BA = sanov("ba")
SANOV_COMM = sanov("abAB")


# ---------------------------------------------------------------------------------------------- 四、子群
def hall_counts(r: int, K: int) -> list:
    N = []
    for k in range(1, K + 1):
        s = k * math.factorial(k) ** (r - 1) - sum(math.factorial(k - i) ** (r - 1) * N[i - 1] for i in range(1, k))
        N.append(s)
    return N


def subgroup_counts(K: int) -> list:
    return [len(AP.transitive_pairs(k)) // math.factorial(k - 1) for k in range(1, K + 1)]


INDEX2 = [AP.Cover({"a": [1, 0], "b": [0, 1]}, name="a 換、b 不動"),
          AP.Cover({"a": [0, 1], "b": [1, 0]}, name="a 不動、b 換"),
          AP.Cover({"a": [1, 0], "b": [1, 0]}, name="a、b 都換")]
INDEX3 = AP.Cover({"a": [1, 2, 0], "b": [1, 0, 2]}, name="a 轉一圈、b 換前兩個")


def schreier_rank(k: int, n: int) -> int:
    return 1 + k * (n - 1)


# ---------------------------------------------------------------------------------------------- 五、方格圖
def grid(m: int) -> AC.Graph:
    E = [(r * m + c, r * m + c + 1) for r in range(m) for c in range(m - 1)] + \
        [(r * m + c, (r + 1) * m + c) for r in range(m - 1) for c in range(m)]
    pos = [(c, r) for r in range(m) for c in range(m)]
    return AC.Graph(m * m, E, pos, name=f"grid{m}")


def grid_tree(m: int) -> list:
    return grid(m).spanning_tree("bfs")


def non_tree(m: int) -> list:
    T = set(grid_tree(m))
    return [i for i in range(grid(m).E) if i not in T]


def square_edges(m: int, r: int, c: int) -> list:
    G = grid(m)
    v = r * m + c
    want = {(v, v + 1), (v + m, v + m + 1), (v, v + m), (v + 1, v + m + 1)}
    return [i for i, e in enumerate(G.edges) if e in want]


def bad_square(m: int):
    NT = set(non_tree(m))
    for r in range(m - 1):
        for c in range(m - 1):
            sq = square_edges(m, r, c)
            if sum(1 for i in sq if i in NT) >= 2:
                return (r, c), sq
    return None


def _is_simple_cycle(G: AC.Graph, S) -> bool:
    if not S:
        return False
    deg = {}
    for i in S:
        a, b = G.edges[i]
        deg[a] = deg.get(a, 0) + 1
        deg[b] = deg.get(b, 0) + 1
    if any(d != 2 for d in deg.values()):
        return False
    vs = sorted(deg)
    idx = {v: k for k, v in enumerate(vs)}
    return AC.Graph(len(vs), [(idx[G.edges[i][0]], idx[G.edges[i][1]]) for i in S]).components() == 1


def fundamental_cycles(m: int) -> list:
    """每條非樹邊 + 樹上連接兩端的路徑（邊編號的集合）。"""
    G = grid(m)
    T = grid_tree(m)
    adj = {v: [] for v in range(G.n)}
    for i in T:
        a, b = G.edges[i]
        adj[a].append((b, i))
        adj[b].append((a, i))

    def path(u, w):
        prev = {u: None}
        q = [u]
        while q:
            x = q.pop(0)
            for y, i in adj[x]:
                if y not in prev:
                    prev[y] = (x, i)
                    q.append(y)
        out = set()
        while w != u:
            x, i = prev[w]
            out.add(i)
            w = x
        return out

    return [path(*G.edges[e]) | {e} for e in non_tree(m)]


def simple_cycles(m: int) -> int:
    G = grid(m)
    F = fundamental_cycles(m)
    count = 0
    for mask in range(1, 2 ** len(F)):
        S = set()
        for k in range(len(F)):
            if mask >> k & 1:
                S ^= F[k]
        count += _is_simple_cycle(G, S)
    return count


def spanning_tree_count(m: int) -> int:
    G = grid(m)
    n = G.n
    Lp = [[0] * n for _ in range(n)]
    for a, b in G.edges:
        Lp[a][a] += 1
        Lp[b][b] += 1
        Lp[a][b] -= 1
        Lp[b][a] -= 1
    return AH.det_int([row[1:] for row in Lp[1:]])


# ---------------------------------------------------------------------------------------------- 六、捏赤道
def loop_k(k: int, wiggle: float = 0.3, n: int = 801):
    s = np.linspace(0.0, 1.0, n)
    ang = 2 * np.pi * k * s + wiggle * np.sin(2 * np.pi * 3 * s)
    r = 1.0 + 0.25 * np.sin(2 * np.pi * 2 * s) ** 2
    return r * np.exp(1j * ang)


def sum_loop(f, g):
    return np.concatenate([f, g[1:]])


def winding(z) -> int:
    w = AP.winding_unwrap(z)
    assert abs(w - round(w)) < 1e-9
    return int(round(w))


def s2_degree(k: int, m: int, N: int = 400) -> float:
    """∫∫ sinΘ · det ∂(Θ, Φ)/∂(θ, φ) dθ dφ / 4π（中點法）；Φ 的偏導與 φ 無關，φ 的積分 = 2π。"""
    th = (np.arange(N) + 0.5) * (np.pi / N)
    up = th <= np.pi / 2
    Th = np.where(up, 2 * th, 2 * np.pi - 2 * th)
    dTh = np.where(up, 2.0, -2.0)
    dPh = np.where(up, k, -m)
    return float(np.sum(np.sin(Th) * dTh * dPh) * (np.pi / N) * 2 * np.pi / (4 * np.pi))


def equator_complex(n: int) -> AH.ChainComplex:
    D = [[1, -1], [1, -1]]
    return AH.ChainComplex([2] * (n + 1), {k: D for k in range(1, n + 1)}, title=f"S{n} equator")


def equator_relative(n: int) -> list:
    """(Sⁿ, 赤道) 的相對同調：去掉 n−1 維以下的胞腔，只剩第 n 維的兩個胞腔、微分零。"""
    return equator_complex(n).relative({k: [0, 1] for k in range(n)}).groups()


# ---------------------------------------------------------------------------------------------- 七、同調看不見
def torus_cw() -> AH.ChainComplex:
    return AH.cw_presentation("ab", ["abAB"])


def wedge_s1s1s2_cw() -> AH.ChainComplex:
    return AH.ChainComplex([1, 2, 1], {}, title="S1vS1vS2")


# ---------------------------------------------------------------------------------------------- 八、smash
def smash_reduced(C, D) -> list:
    return SM.smash_groups(C, D)


def reduced_chi(cells) -> int:
    return cells.chi - 1


# ---------------------------------------------------------------------------------------------- 九、耳環
def missed_circles(eps: float) -> int:
    return math.floor(2 / eps)


def missed_brute(eps: float, nmax: int = 100000) -> int:
    return sum(1 for n in range(1, nmax + 1) if 2 / n >= eps)


def earring_circle(n: int, N: int = 120):
    t = np.linspace(0, 2 * np.pi, N)
    return np.stack([1 / n + np.cos(t + np.pi) / n, np.sin(t + np.pi) / n], axis=1)   # 從原點出發


def comm_word(N: int) -> str:
    return "".join("a" + LETTERS[n - 1] + "A" + LETTERS[n - 1].upper() for n in range(2, N + 1))


def kill(w: str, x: str) -> str:
    return reduce("".join(c for c in w if c.lower() != x))


# ---------------------------------------------------------------------------------------------- 十、連通和
def torus_wedge_torus() -> list:
    return wedge_facets(MODELS["T"], MODELS["T"])


def torus_sum_torus() -> list:
    hole = (0, 1, 3)
    A = [f for f in MODELS["T"] if tuple(sorted(f)) != hole]
    B = [tuple(sorted(v if v in hole else v + 7 for v in f)) for f in A]
    return A + B


# ---------------------------------------------------------------------------------------------- 自我測試
def G(rank, *tors):
    return (rank, tuple(tors))


def check(verbose: bool = False) -> int:
    n = 0

    def ok(cond, msg=""):
        nonlocal n
        assert cond, msg
        n += 1

    # 一、線段的兩種黏法
    ok(max(cut_pieces(glue_segments("end"))) == 2 and max(cut_pieces(glue_segments("mid"))) == 3)
    ok(glue_segments("end").E == glue_segments("mid").E == 4)

    # 二、χ 與同調可加（10 種組合）
    names = list(MODELS)
    for i, p in enumerate(names):
        for q in names[i:]:
            W = wedge_facets(MODELS[p], MODELS[q])
            ok(chi(W) == chi(MODELS[p]) + chi(MODELS[q]) - 1, (p, q))
            gw, gp, gq = (groups(F) + [(0, ())] * 2 for F in (W, MODELS[p], MODELS[q]))
            for k in range(1, 3):
                a = gp[k] if k < len(gp) else (0, ())
                b = gq[k] if k < len(gq) else (0, ())
                ok(gw[k] == (a[0] + b[0], tuple(sorted(a[1] + b[1]))), (p, q, k))
    ok(groups(wedge_facets(MODELS["RP2"], MODELS["T"])) == [G(1), G(2, 2), G(1)])
    ok(AH.cw_presentation("abc", ["abAB", "cc"]).groups() == [G(1), G(2, 2), G(1)])      # 第二種算法：胞腔
    A1 = wedge_many(wedge_facets(MODELS["T"], MODELS["RP2"]), MODELS["S2"])
    A2 = wedge_facets(MODELS["T"], wedge_facets(MODELS["RP2"], MODELS["S2"]))
    ok(f_vector(A1) == f_vector(A2) == (15, 42, 28) and groups(A1) == groups(A2))
    ok([chi(MODELS[x]) for x in names] == [0, 2, 0, 1])
    for g in range(1, 5):
        ok(surface_minus_point_chi(g) == rose_chi(2 * g) == AC.bouquet(2 * g).chi == 1 - 2 * g)

    # 三、字、樹、Sanov
    for r in (1, 2, 3):
        for L in range(0, 6):
            ok(len(reduced_words(r, L)) == count_reduced(r, L))
    ok([count_reduced(2, k) for k in range(1, 5)] == [4, 12, 36, 108])
    ok([len(tree_words(k)) for k in range(7)] == [ball_size(k) for k in range(7)] == [1, 5, 17, 53, 161, 485, 1457])
    ok(lift_path("abAB") == ["", "a", "ab", "abA", "abAB"] and reduce("abAB") == "abAB")
    ok(lift_path("abBA") == ["", "a", "ab", "a", ""])
    pts = np.array([tree_pos(w) for w in tree_words(5)])
    dmin = min(np.linalg.norm(pts[i] - pts[j]) for i in range(len(pts)) for j in range(i))
    ok(dmin > 1e-3, dmin)
    ok(SANOV_AB == (5, 2, 2, 1) and SANOV_BA == (1, 2, 2, 5) and SANOV_COMM == (21, -8, 8, -3))
    W7 = tree_words(7)
    ok(len(W7) == 4373 and len({sanov(w) for w in W7}) == 4373)
    rng = np.random.default_rng(1)
    for _ in range(200):                                       # 消去順序無關：隨機一處消 vs 堆疊
        w = "".join(rng.choice(list("aAbB"), size=rng.integers(0, 14)))
        s = list(w)
        while True:
            idx = [i for i in range(len(s) - 1) if s[i] == s[i + 1].swapcase()]
            if not idx:
                break
            i = int(rng.choice(idx))
            del s[i:i + 2]
        ok("".join(s) == reduce(w))

    # 四、子群
    ok(hall_counts(2, 5) == [1, 3, 13, 71, 461])
    ok(subgroup_counts(4) == hall_counts(2, 4))
    ok([AP.count_covers(k)["pointed"] for k in (1, 2, 3)] == [1, 3, 13])
    ok(hall_counts(3, 3) == [1, 7, 97])
    ok(all(C.is_connected() and C.rank == 3 == schreier_rank(2, 2) for C in INDEX2))
    ok(len({C.canonical(0) for C in INDEX2}) == 3)
    ok(INDEX3.is_connected() and INDEX3.rank == 4 == schreier_rank(3, 2))

    # 五、方格圖
    G4 = grid(4)
    ok((G4.V, G4.E, len(grid_tree(4)), len(non_tree(4))) == (16, 24, 15, 9))
    ok(G4.collapse(grid_tree(4)) == (1, 9))
    sq = bad_square(4)
    ok(sq is not None and sum(1 for i in sq[1] if i in set(non_tree(4))) == 2)
    ok(simple_cycles(3) == 13 and simple_cycles(4) == 213)
    ok(spanning_tree_count(4) == 100352 and spanning_tree_count(3) == 192)
    ok(AH.DeltaComplex.simplicial(G4.edges).groups()[1] == G(9))

    # 六、捏赤道
    for k, m in ((1, 1), (2, -1), (3, 2), (-1, -2)):
        ok(winding(loop_k(k)) == k and winding(sum_loop(loop_k(k), loop_k(m, 0.5))) == k + m)
        ok(abs(s2_degree(k, m) - (k + m)) < 1e-4)
    for d in range(1, 6):
        E = equator_complex(d)
        ok(E.check() and E.groups() == [G(1)] + [G(0)] * (d - 1) + [G(1)])
        ok(equator_relative(d)[d] == G(2))

    # 七、同調看不見
    ok(torus_cw().groups() == wedge_s1s1s2_cw().groups() == [G(1), G(2), G(1)])
    ok(groups(MODELS["T"]) == torus_cw().groups())
    ok(AP.exp_sum("abAB", "a") == AP.exp_sum("abAB", "b") == 0)

    # 八、smash
    S = {k: AH.cw_sphere(k) for k in (1, 2, 3)}
    for a in (1, 2, 3):
        for b in (1, 2, 3):
            red = smash_reduced(S[a], S[b])
            ok(red == [G(0)] * (a + b) + [G(1)] and AC.sphere(a).smash(AC.sphere(b)) == AC.sphere(a + b))
    rp = smash_reduced(AH.cw_rp(2), AH.cw_rp(2))
    ok(rp == [G(0), G(0), G(0, 2), G(0, 2), G(0)] and rp == SM.reduced_kunneth(AH.cw_rp(2), AH.cw_rp(2)))
    cells = {"S1": AC.sphere(1), "S2": AC.sphere(2), "T": AC.surface(1), "RP2": AC.rp(2)}
    for p in cells:
        for q in cells:
            ok(reduced_chi(cells[p].smash(cells[q])) == reduced_chi(cells[p]) * reduced_chi(cells[q]))
            ok(reduced_chi(cells[p].wedge(cells[q])) == reduced_chi(cells[p]) + reduced_chi(cells[q]))

    # 九、耳環
    for eps in (0.5, 0.1, 0.013, 0.003):
        ok(missed_circles(eps) == missed_brute(eps))
    ok(missed_circles(0.013) == 153)
    for k in range(1, 30):
        P = earring_circle(k, 721)
        ok(abs(np.max(np.linalg.norm(P, axis=1)) - 2 / k) < 1e-4 and np.linalg.norm(P[0]) < 1e-12)
    for N in range(2, 9):
        w = comm_word(N)
        ok(reduce(w) == w and len(w) == 4 * (N - 1))
        ok(kill(w, LETTERS[N - 1]) == comm_word(N - 1) if N > 2 else kill(w, "b") == "")
        ok(sum(1 for c in w if c in "aA") == 2 * (N - 1))

    # 十、連通和
    TT, TS = torus_wedge_torus(), torus_sum_torus()
    ok(chi(TT) == -1 and groups(TT) == [G(1), G(4), G(2)])
    ok(chi(TS) == -2 and groups(TS) == [G(1), G(4), G(1)])
    ok(AH.cw_surface(2).groups() == groups(TS))

    # Sage
    if SAGE_JSON.exists():
        SJ = json.loads(SAGE_JSON.read_text(encoding="utf-8"))
        ok(SJ["grid4_spanning_trees"] == spanning_tree_count(4))
        ok(SJ["grid4_simple_cycles"] == simple_cycles(4) and SJ["grid3_simple_cycles"] == simple_cycles(3))
        ok(SJ["subgroups_F2"] == hall_counts(2, 5))
        ok(SJ["sanov"] == [list(SANOV_AB), list(SANOV_BA), list(SANOV_COMM)])
        ok(SJ["sanov_distinct_le7"] == 4373)
        for key, F in (("T_v_RP2", wedge_facets(MODELS["RP2"], MODELS["T"])), ("T_v_T", TT), ("T_sum_T", TS),
                       ("T", MODELS["T"])):
            ours = [[r, list(t)] for r, t in groups(F)]
            ok(SJ["homology"][key] == ours, key)
        ok(SJ["fvector_TvRP2vS2"] == list(f_vector(A1)))
        ok(SJ["smash_RP2_RP2"] == [[r, list(t)] for r, t in rp][1:])
        ok(SJ["smash_S1_S1"] == [[r, list(t)] for r, t in smash_reduced(AH.cw_sphere(1), AH.cw_sphere(1))][1:])
    elif verbose:
        print("（沒有 wedge_sage.json：Sage 未對照）")
    return n


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    import time
    t0 = time.time()
    k = check(verbose=True)
    print(f"wedge：{k} 項全部驗證通過（{time.time() - t0:.1f} 秒）")
