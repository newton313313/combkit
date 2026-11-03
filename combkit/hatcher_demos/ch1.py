# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/demos/ch1.py 複製；請改 hatcher_at 那份再同步。
"""
ch1.py —— 第 1 章 The Fundamental Group（含 1.A、1.B）的演示（44 個）

（相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\ 為基準：數學模組 codes\\utils\\at_pi1.py（AP）與 codes\\utils\\at_cells.py（AC），
  式子與書頁 ref\\md\\ch1_formulas.md，演示表 notes\\plan_ch01.md §10，中文術語 notes\\plan_ch01.md §0（「同胚」一律寫文字，同構寫 ≅）。）

1.0（3）linking_numbers、borromean_word、hopf_vs_unlinked
1.1（6）winding_lift、path_group_axioms、fta_winding、brouwer_ray、borsuk_ulam、tetra_cover
1.2（6）free_word_product、dihedral_inf、abelianizations、cube_rank、vk_grid_overlap、torus_knot_group
1.3（5）book_covers、infinite_covers、deck_groups、universal_tree、count_covers
1.A（3）schreier_rank、commutator_basis、max_tree_layers
1.B（3）sinf_contraction、bar_complex、baumslag_solitar
1.E（18）習題 1.1.8、1.1.12、1.1.16、1.1.17、1.2.4、1.2.8、1.2.14、1.2.22、1.3.10、1.3.12、1.3.13、1.3.18、1.3.25、1.3.33、
        1.A.3、1.A.8、1.B.5、1.B.6

本檔自己寫、AP 還沒有的小算法（之後收進 AP）：_floyd（Floyd–Warshall 距離矩陣，與 BFS 樹對照）、_lattice_step（ℤ^r 格子＝F_r 的萬有交換覆疊）、
  _bs_coset_key／_bs_neighbor_cosets（BS(1,2) 的 Bass–Serre 樹：用仿射表示數 g⟨a⟩ 的鄰居陪集）、_dyadic_images／_factorial_images
  （直極限 ℤ →×2 ℤ →×2 … 與 ℤ →×2 ℤ →×3 … 的像）、_solid_torus_clasp（習題 1.1.16(c) 的圓：繞核心一圈又繞回）、
  _retract_cases（習題 1.1.16 六題的 π₁ 資料）、_ex1325_g／_box_image（習題 1.3.25 的作用與方盒的像）、_heis_matrix（習題 1.3.13 頂點 → Heisenberg 矩陣）、
  _apow（a^k 的字）、_k33（K_{3,3}）。
"""
import itertools
import math
import random
from fractions import Fraction

import numpy as np
from matplotlib.patches import Rectangle

from .core import PALETTE, demo, load

AP = load("at_pi1")
AC = load("at_cells")

SECTIONS = [
    ("1.0", "The Idea of the Fundamental Group（pp. 21–24）"),
    ("1.1", "Basic Constructions（pp. 25–40）"),
    ("1.2", "Van Kampen's Theorem（pp. 40–55）"),
    ("1.3", "Covering Spaces（pp. 56–82）"),
    ("1.A", "Graphs and Free Groups（pp. 83–87）"),
    ("1.B", "K(G,1) Spaces and Graphs of Groups（pp. 87–96）"),
    ("1.E", "Exercises（pp. 38–40、52–55、79–82、86–87、96）"),
]

TAU = 2 * math.pi
S721 = np.linspace(0, 1, 721)
COL = {"a": PALETTE[1], "b": PALETTE[0], "c": PALETTE[2]}
ID2 = (1, 0, 0, 1)


# ---------------------------------------------------------------- 小工具（計算）
def _apow(k, x="a") -> str:
    """a^k 的字（k < 0 用大寫）。"""
    return x * k if k >= 0 else x.upper() * (-k)


def _floyd(n, pairs) -> np.ndarray:
    """無向圖的距離矩陣（Floyd–Warshall；與 BFS 樹的層是不同的算法）。"""
    D = np.full((n, n), np.inf)
    np.fill_diagonal(D, 0)
    for v, u in pairs:
        if v != u:
            D[v, u] = D[u, v] = 1
    for k in range(n):
        D = np.minimum(D, D[:, k:k + 1] + D[k:k + 1, :])
    return D


def _lattice_step(r):
    """ℤ^r 格子（F_r 的萬有交換覆疊）：第 i 個生成元往第 i 個座標走一格。回傳 (step, 基點)。"""
    gens = "abc"[:r]

    def step(v, x):
        w = list(v)
        w[gens.index(x.lower())] += 1 if x.islower() else -1
        return tuple(w)
    return step, (0,) * r


def _bs_coset_key(g) -> tuple:
    """仿射映射 g: x ↦ s·x + t（Fraction），陪集 g⟨a⟩ = {x ↦ s·x + t + s·k} 由 (s, t mod s) 決定。"""
    s, t = g
    return s, t % s


def _bs_neighbor_cosets(K=6) -> tuple:
    """BS(1,2) 的 Bass–Serre 樹上，頂點 ⟨a⟩ 的鄰居 a^k b⟨a⟩、a^k b⁻¹⟨a⟩（|k| ≤ K）：不同陪集的個數 (b 方向, b⁻¹ 方向)。"""
    up = {_bs_coset_key(AP.bs_affine(_apow(k) + "b")) for k in range(-K, K + 1)}
    down = {_bs_coset_key(AP.bs_affine(_apow(k) + "B")) for k in range(-K, K + 1)}
    return len(up), len(down)


def _dyadic_images(k, N=2) -> set:
    """直極限 ℤ →×2 ℤ →×2 …：第 j 個 ℤ 的 n ↦ n/2^j；取 j ≤ k、值在 [−N, N] 的全部像。"""
    return {Fraction(n, 2 ** j) for j in range(k + 1) for n in range(-N * 2 ** j, N * 2 ** j + 1)}


def _factorial_images(k, N=1) -> set:
    """ℤ →×2 ℤ →×3 ℤ →×4 …：第 j 個 ℤ 的 n ↦ n/(j+1)!；取 j ≤ k、值在 [−N, N] 的全部像。"""
    out = set()
    for j in range(k + 1):
        f = math.factorial(j + 1)
        out |= {Fraction(n, f) for n in range(-N * f, N * f + 1)}
    return out


def _solid_torus_clasp(n=400, R=1.6) -> np.ndarray:
    """習題 1.1.16(c) 的圓（模型）：在實心環面裡沿經度角 θ(t) = π(1 − cos 2πt) 繞核心一圈又繞回來（嵌入：ρ、z 錯開）。"""
    t = np.linspace(0, 1, n + 1)
    th = np.pi * (1 - np.cos(TAU * t))
    rho = R + 0.3 * np.cos(TAU * t)
    return np.stack([rho * np.cos(th), rho * np.sin(th), 0.3 * np.sin(TAU * t)], axis=1)


def _retract_cases() -> list:
    """習題 1.1.16 的六題：(名稱, X 的 π₁ 生成元與關係子, A 的 π₁ 生成元與關係子, i_* 是乘幾（兩邊都是 ℤ 時；否則 None）)。"""
    return [
        ("(a) ℝ³ → A ≈ S¹", ("", []), ("a", []), None),
        ("(b) S¹×D² → 邊界環面", ("a", []), ("ab", ["abAB"]), None),
        ("(c) S¹×D² → 圖中的圓", ("a", []), ("a", []), 0),
        ("(d) D²∨D² → S¹∨S¹", ("", []), ("ab", []), None),
        ("(e) 黏兩點的圓盤 → 邊界", ("a", []), ("ab", []), None),
        ("(f) Möbius 帶 → 邊界圓", ("a", []), ("a", []), 2),
    ]


def _ex1325_g(p, n=1) -> np.ndarray:
    """習題 1.3.25 的作用 g^n(x, y) = (2^n x, y/2^n)。"""
    p = np.asarray(p, float)
    return np.array([p[0] * 2.0 ** n, p[1] / 2.0 ** n])


def _box_image(box, n) -> tuple:
    """方盒 (x0, x1, y0, y1) 在 g^n 下的像（g 是對角線性映射，方盒映成方盒）。"""
    x0, x1, y0, y1 = box
    return x0 * 2.0 ** n, x1 * 2.0 ** n, y0 / 2.0 ** n, y1 / 2.0 ** n


def _boxes_disjoint(b1, b2) -> bool:
    return b1[1] <= b2[0] or b2[1] <= b1[0] or b1[3] <= b2[2] or b2[3] <= b1[2]


def _heis_matrix(w, mod=3) -> np.ndarray:
    """字 → Heisenberg 群 (mod 3) 的矩陣：a ↦ E + e₁₂、b ↦ E + e₂₃（大寫取逆）。"""
    A, B = AP.PRESENTATIONS["B(2,3)"][3]
    rep = {"a": A, "b": B, "A": np.linalg.matrix_power(A, mod - 1), "B": np.linalg.matrix_power(B, mod - 1)}
    M = np.eye(3, dtype=int)
    for x in w:
        M = (M @ rep[x]) % mod
    return M


def _k33():
    return AC.Graph(6, [(i, j) for i in range(3) for j in range(3, 6)],
                    pos=[(-1, 0.8), (0, 0.8), (1, 0.8), (-1, -0.8), (0, -0.8), (1, -0.8)], name="K33")


def _unit(rng, k) -> np.ndarray:
    v = rng.normal(size=k)
    return v / np.linalg.norm(v)


# ---------------------------------------------------------------- 小工具（出圖）
def _ax3d(fig, *pos, elev=25, azim=-60):
    ax = fig.add_subplot(*(pos or (111,)), projection="3d")
    ax.view_init(elev=elev, azim=azim)
    return ax


def _equal3d(ax, P):
    P = np.asarray(P, float)
    c = (P.max(0) + P.min(0)) / 2
    r = float((P.max(0) - P.min(0)).max()) / 2 or 1.0
    ax.set_xlim(c[0] - r, c[0] + r)
    ax.set_ylim(c[1] - r, c[1] + r)
    ax.set_zlim(c[2] - r, c[2] + r)
    try:
        ax.set_box_aspect((1, 1, 1))
    except AttributeError:
        pass
    ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])


def _draw_cover(ax, pos, edges, base=0, title="", loop_r=0.16):
    """畫覆疊圖：a 邊紅、b 邊藍（有方向）；自迴圈畫成小圓；重邊彎開。"""
    from matplotlib.patches import Circle, FancyArrowPatch
    pos = np.asarray(pos, float)
    ctr = pos.mean(0)
    seen = {}
    for v, u, g in edges:
        col = COL.get(g, "k")
        if v == u:
            out = pos[v] - ctr
            ang = math.atan2(out[1], out[0]) if np.linalg.norm(out) > 1e-9 else math.pi / 2
            ang += 0.7 if g == "a" else -0.7
            c = pos[v] + loop_r * np.array([math.cos(ang), math.sin(ang)])
            ax.add_patch(Circle(c, loop_r, fill=False, ec=col, lw=1.3))
            continue
        key = tuple(sorted((v, u)))
        k = seen.get(key, 0)
        seen[key] = k + 1
        rad = (0.0, 0.3, -0.3, 0.55, -0.55, 0.75, -0.75)[k % 7] * (1 if v < u else -1)
        ax.add_patch(FancyArrowPatch(pos[v], pos[u], connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>",
                                     mutation_scale=8, color=col, lw=1.2, shrinkA=3, shrinkB=3))
    ax.scatter(pos[:, 0], pos[:, 1], s=14, c="k", zorder=3)
    if base is not None:
        ax.scatter([pos[base, 0]], [pos[base, 1]], s=70, facecolors="none", edgecolors="k", zorder=4)
    lo, hi = pos.min(0) - 0.45, pos.max(0) + 0.45
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1])
    ax.set_aspect("equal"); ax.axis("off")
    if title:
        ax.set_title(title, fontsize=8)


def _bs_tree_plot(ax, depth=4):
    """BS(1,2) 的 Bass–Serre 樹（局部）：每點往上 2 條（b 方向的兩個陪集）、往下 1 條。"""
    pts = {(): (0.0, 0.0)}
    frontier = [()]
    for h in range(1, depth + 1):
        new = []
        for w in frontier:
            x, y = pts[w]
            for e in (0, 1):
                c = w + (e,)
                pts[c] = (x + (e - 0.5) * 2.0 ** (2 - h), y + 1)
                ax.plot([x, pts[c][0]], [y, y + 1], color=PALETTE[0], lw=1)
                new.append(c)
        frontier = new
    ax.plot([0, 0], [0, -1], color=PALETTE[1], lw=1.5)
    ax.plot([0, 2.2], [-1, 0], color=PALETTE[0], lw=1, ls="--")
    P = np.array(list(pts.values()))
    ax.scatter(P[:, 0], P[:, 1], s=8, c="k")
    ax.scatter([0], [0], s=60, facecolors="none", edgecolors="k")
    ax.set_aspect("equal"); ax.axis("off")


# ================================================================ 1.0
@demo("1.0", "B_k 對 A 的環繞數", pages="pp. 21–22")
def linking_numbers(d, kmax=3):
    A = AP.circle_A(160)
    ks = list(range(kmax + 1))
    Bs = [AP.b_loop(k, 200) for k in ks]
    gauss = np.array([AP.linking_gauss(B, A) for B in Bs])
    cross = [AP.linking_crossings(B, A) for B in Bs]
    d.value("Gauss 積分", gauss)
    d.value("交叉點符號和的一半", cross)
    d.say("A 是 xy 平面上的單位圓；B_k 是環面 (R, r) = (1, 0.4) 上經度 1 圈、經圓 k 圈的曲線：繞 A 恰好 k 次。")
    d.say("環繞數兩種算法：Gauss 雙重積分 (1/4π)∮∮(r₁ − r₂)·(dr₁ × dr₂)/|r₁ − r₂|³，與從上往下看的交叉點符號和除以 2。")
    d.say("π₁(ℝ³ − A) ≅ ℤ 由環繞數讀出：B_k 對應整數 k。")
    d.check("Gauss 積分 ≈ k（k = 0…kmax，容差 0.02）", gauss, np.array(ks, float), tol=0.02)
    d.check("第二種算法：交叉點符號和的一半 = k", cross, ks)
    d.check_true("B_k 與 A 不相交（最小距離 > 0.3）", all(AP.min_distance(A, B) > 0.3 for B in Bs))

    @d.plot(size=(6.4, 4.6))
    def _(fig):
        ax = _ax3d(fig, elev=30)
        ax.plot(*A.T, color="k", lw=2, label="A")
        B = Bs[-1]
        ax.plot(*B.T, color=PALETTE[1], lw=1.4, label=f"$B_{{{ks[-1]}}}$")
        _equal3d(ax, np.vstack([A, B]))
        ax.legend(loc="upper left")
        ax.set_title(f"$B_{{{ks[-1]}}}$ 繞 A {ks[-1]} 次：Gauss = {gauss[-1]:.3f}、交叉 = {cross[-1]:g}")


@demo("1.0", "拉開的 Borromean 環：C 的字 aba⁻¹b⁻¹", pages="p. 23")
def borromean_word(d):
    AB, C = AP.apart_AB(160), AP.apart_C(400)
    disks = [(*AP.APART_CENTERS[0], AP.APART_RADIUS), (*AP.APART_CENTERS[1], AP.APART_RADIUS)]
    word = d.value("C 的字", AP.disk_word(C, disks))
    lk = d.value("C 對 A、B 的環繞數（Gauss）", np.array([AP.linking_gauss(C, X) for X in AB]))
    bor = AP.BORROMEAN(160)
    pair = d.value("三個橢圓兩兩環繞數", np.array([AP.linking_gauss(bor[i], bor[j]) for i, j in ((0, 1), (0, 2), (1, 2))]))
    d.value("Sanov 矩陣", AP.sanov(word))
    d.say("Borromean 環：任兩個不互鎖，三個卻拆不開。把 A、B 拉開放在 z = 0 平面上，C 依序往下穿 A、往下穿 B、往上穿 A、往上穿 B。")
    d.say("ℝ³ − (A ∪ B) 的 π₁ 是自由群 F(a, b)，C 的字是 aba⁻¹b⁻¹：指數和都是 0（所以環繞數 0），但字不能約化成空字。")
    d.check("穿過圓盤的順序 = abAB（aba⁻¹b⁻¹）、已約化", (word, AP.is_reduced(word)), ("abAB", True))
    d.check("第二種算法：指數和 (a, b) = (0, 0) ＝ Gauss 環繞數", (AP.exp_sum(word, "a"), AP.exp_sum(word, "b"), *np.round(lk, 6)),
            (0, 0, 0.0, 0.0), tol=0.02)
    d.check_true("Sanov 矩陣 ≠ I：C 在 F(a, b) 裡非平凡", AP.sanov(word) != ID2)
    d.check("三個橢圓兩兩環繞數 0", pair, np.zeros(3), tol=0.02)

    @d.plot(size=(6.4, 4.6))
    def _(fig):
        ax = _ax3d(fig, elev=28, azim=-70)
        for X, nm, col in zip(AB, "AB", (PALETTE[1], PALETTE[0])):
            ax.plot(*X.T, color=col, lw=2, label=nm)
        ax.plot(*C.T, color="k", lw=1.2, label="C")
        _equal3d(ax, np.vstack([*AB, C]))
        ax.legend(loc="upper left")
        ax.set_title("C 的字 $" + AP.word_tex(word) + "$：環繞數 0 但非平凡")


@demo("1.0", "互鎖與不互鎖：Hopf 環與拉開的兩圓", pages="pp. 21–22")
def hopf_vs_unlinked(d):
    hop = AP.hopf_pair(160)
    AB = AP.apart_AB(160)
    g_h, c_h = AP.linking_gauss(*hop), AP.linking_crossings(*hop)
    g_u, c_u = AP.linking_gauss(*AB), AP.linking_crossings(*AB)
    d.value("Hopf：Gauss、交叉", (round(g_h, 4), c_h))
    d.value("拉開：Gauss、交叉", (round(g_u, 4), c_u))
    d.say("Hopf 環：A 在 xy 平面、B 在 xz 平面且穿過 A 一次，環繞數 ±1；B 在 ℝ³ − A 裡代表 π₁ ≅ ℤ 的生成元。")
    d.say("拉開的 A、B：環繞數 0，B 在 ℝ³ − A 裡可縮。")
    d.check("Hopf：|Gauss| ≈ 1", abs(g_h), 1.0, tol=0.02)
    d.check("第二種算法：Hopf 交叉點符號和的一半 = ±1", abs(c_h), 1)
    d.check("拉開：Gauss ≈ 0、交叉 0（兩種算法）", (g_u, c_u), (0.0, 0), tol=0.02)

    @d.plot(size=(7.6, 3.8))
    def _(fig):
        for k, (pair, ttl) in enumerate(((hop, f"Hopf：lk = {c_h:+g}"), (AB, f"拉開：lk = {c_u:g}"))):
            ax = _ax3d(fig, 1, 2, k + 1, elev=25)
            ax.plot(*pair[0].T, color=PALETTE[1], lw=2)
            ax.plot(*pair[1].T, color=PALETTE[0], lw=2)
            _equal3d(ax, np.vstack(pair))
            ax.set_title(ttl)


# ================================================================ 1.1
@demo("1.1", "ω_{n1}·ω_{n2} 沿螺旋線提升", pages="pp. 29–30")
def winding_lift(d, n1=2, n2=-1):
    prod = np.array([AP.loop_product(lambda u: AP.omega(n1, u), lambda u: AP.omega(n2, u))(x) for x in S721])
    lift = AP.lift_turns(prod)
    end = d.value("提升終點（圈）", float(lift[-1]))
    mid = d.value("s = 1/2 的提升", float(lift[360]))
    integ = d.value("(1/2πi)∮dz/z", AP.winding_integral(prod))
    d.say(f"ω_n(s) = e^{{2πins}}。積 ω_{n1}·ω_{n2}：前半段兩倍速走 ω_{n1}、後半段走 ω_{n2}。")
    d.say("沿 p: ℝ → S¹ 提升（從 0 起）：前半段升到 n1，後半段再走 n2；終點 n1 + n2，所以 [ω_m][ω_n] = [ω_{m+n}]，π₁(S¹) ≅ ℤ。")
    d.check("提升終點 = n1 + n2（展開輻角）", end, n1 + n2)
    d.check("提升在 s = 1/2 是 n1", mid, n1)
    d.check("第二種算法：中點積分 (1/2πi)∮dz/z = n1 + n2", integ, n1 + n2, tol=1e-3)

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ax.plot(S721, lift, color=PALETTE[0], lw=2, label="提升 $\\tilde f(s)$")
        ax.axhline(n1, color="gray", ls=":")
        ax.axhline(n1 + n2, color=PALETTE[1], ls="--", label=f"終點 {n1 + n2}")
        ax.set_xlabel("s"); ax.set_ylabel("圈數")
        ax.legend()
        ax.set_title(f"$\\omega_{{{n1}}}\\cdot\\omega_{{{n2}}}$ 的提升")


@demo("1.1", "道路的群公理：結合律的 φ 與 V 形同倫", pages="pp. 26–27")
def path_group_axioms(d):
    f = lambda u: np.array([u, u * u])                                     # noqa: E731
    g = lambda u: np.array([1 + u, math.sin(3 * u)])                        # noqa: E731  g(0) = f(1)
    h = lambda u: np.array([2 - u, 2 * u]) - np.array([2, 0]) + g(1)        # noqa: E731  h(0) = g(1)
    left = AP.loop_product(f, AP.loop_product(g, h))
    right = AP.loop_product(AP.loop_product(f, g), h)
    xs = np.linspace(0, 1, 81)
    err = d.value("max|f·(g·h) − ((f·g)·h)∘φ|", max(float(np.linalg.norm(left(x) - right(AP.assoc_phi(x)))) for x in xs))
    nodes = d.value("φ(0, 1/2, 3/4, 1)", [AP.assoc_phi(x) for x in (0, 0.5, 0.75, 1)])
    H1, H2 = AP.v_homotopy(AP.A102_F), AP.v_homotopy_book(AP.A102_F)
    grid = [(s, t) for s in np.linspace(0, 1, 21) for t in np.linspace(0, 1, 11)]
    dv = d.value("max|閉式 − 照書組合|", max(float(np.linalg.norm(H1(s, t) - H2(s, t))) for s, t in grid))
    ends = max(float(np.linalg.norm(H1(e, t) - AP.A102_F(0))) for e in (0, 1) for t in np.linspace(0, 1, 11))
    top = max(float(np.linalg.norm(H1(s, 1) - AP.A102_F(0))) for s in np.linspace(0, 1, 21))
    d.say("結合律：f·(g·h) = ((f·g)·h)∘φ，φ 過 (0,0)、(1/2,1/4)、(3/4,1/2)、(1,1)（斜率 1/2、1、2），φ 與 id 同倫 ⇒ 兩者同倫。")
    d.say("反元素：H(s, t) = f(min(2s, 2 − 2s, 1 − t))（V 形）把 f·f̄ 縮成常數道路，端點全程固定。")
    d.check("f·(g·h) = ((f·g)·h)∘φ（81 個取樣點）", err, 0.0)
    d.check("φ 的節點 (0, 1/4, 1/2, 1)", nodes, [0, 0.25, 0.5, 1])
    d.check("第二種算法：V 形同倫閉式 ＝ 照書組合 h_t = f_t·f̄_t（v_homotopy_book）", dv, 0.0)
    d.check("端點固定、t = 1 是常數道路", (ends, top), (0.0, 0.0))

    @d.plot(size=(7.6, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(xs, [AP.assoc_phi(x) for x in xs], color=PALETTE[0], lw=2)
        ax.plot([0, 1], [0, 1], color="gray", ls=":")
        ax.set_title("結合律的 $\\varphi$"); ax.set_aspect("equal")
        ax2 = fig.add_subplot(1, 2, 2)
        S, T = np.meshgrid(np.linspace(0, 1, 201), np.linspace(0, 1, 201))
        code = {"left": 0, "right": 1, "top": 2}
        Z = np.vectorize(lambda s, t: code[AP.V_REGION(s, t)])(S, T)
        ax2.imshow(Z, origin="lower", extent=(0, 1, 0, 1), cmap="Pastel1", vmin=0, vmax=8)
        ax2.plot([0, 0.5, 1], [0, 1, 0], color="k", lw=1.5)
        ax2.set_xlabel("s"); ax2.set_ylabel("t")
        ax2.set_title("V 形同倫：$f\\cdot\\bar f\\simeq c$")


@demo("1.1", "代數基本定理：多項式像的繞數", pages="pp. 31–32")
def fta_winding(d, coeffs=(1, 0, -1, 1), rs=(2.5, 1.0, 0.5)):
    coeffs = list(coeffs)
    wu = d.value("展開輻角", [AP.poly_winding(coeffs, r, "unwrap") for r in rs])
    wa = d.value("輻角原理 (1/2πi)∮p'/p", [AP.poly_winding(coeffs, r, "argument") for r in rs])
    wr = d.value("numpy 根中 |z| < r 的個數", [AP.poly_winding(coeffs, r, "roots") for r in rs])
    d.value("根的模", np.sort(np.abs(np.roots(coeffs))))
    d.say("p(z) = z³ − z + 1。圓 |z| = r 的像 p(re^{2πis}) 繞 0 的圈數 = 圓內的根數；r 大時是 deg p = 3（主項 z³ 壓過其餘）。")
    d.say("若 p 沒有根，f_r 在 S¹ − {0} 裡從 r = 0（常數）同倫到 r 大（繞 n 圈），矛盾 ⇒ 有根。")
    book = coeffs == AP.P_A104 and list(rs) == list(AP.R_A104)
    d.check("展開輻角：r = 2.5, 1, 0.5 繞 3、2、0 圈（書上的例子 A104）" if book else "展開輻角 ＝ 圓內的根數", wu, [3, 2, 0] if book else wr)
    d.check("第二種算法：輻角原理 ＝ numpy 根數 ＝ 展開", (wa, wr), (wu, wu))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        for r, w, col in zip(rs, wu, PALETTE):
            z = AP.poly_loop(coeffs, r)
            ax.plot(z.real, z.imag, color=col, lw=1.3, label=f"r = {r}：繞 {w} 圈")
        ax.plot([0], [0], "k+", ms=12)
        ax.set_aspect("equal"); ax.legend()
        ax.set_title("$p(re^{2\\pi is})$，$p = z^3 - z + 1$")


@demo("1.1", "Brouwer：射線收縮 r(x)", pages="pp. 31–32")
def brouwer_ray(d, x=(0.3, -0.4), n=40, seed=1):
    x = np.asarray(x, float)
    hx = AP.H_A104(x)
    r1, r2 = AP.brouwer_ray(x, hx), AP.brouwer_ray_bisect(x, hx)
    d.value("x、h(x)", (x, hx))
    d.value("r(x)", r1)
    rng = np.random.default_rng(seed)
    pts = [p for p in rng.uniform(-0.7, 0.7, (n, 2)) if np.linalg.norm(p - AP.H_A104(p)) > 1e-3]
    dev = max(abs(float(np.linalg.norm(AP.brouwer_ray(p, AP.H_A104(p)))) - 1) for p in pts)
    agree = max(float(np.linalg.norm(AP.brouwer_ray(p, AP.H_A104(p)) - AP.brouwer_ray_bisect(p, AP.H_A104(p)))) for p in pts)
    bd = [np.array([math.cos(a), math.sin(a)]) for a in np.linspace(0, TAU, 13)[:-1]]
    bfix = max(float(np.linalg.norm(AP.brouwer_ray(b, AP.H_A104(b)) - b)) for b in bd)
    fp1, fp2 = AP.brouwer_fixed_point("linear"), AP.brouwer_fixed_point("iterate")
    d.value("不動點", fp1)
    d.say("h(x) = ½·(旋轉 90°)x + (0.3, 0.1)。若 h 沒有不動點，從 h(x) 經 x 的射線打到 S¹ 的點 r(x) 給出收縮 D² → S¹，與 π₁(S¹) ≠ 0 矛盾。")
    d.say(f"所以 h 必有不動點：解 (I − ½R)x = c 得 ({fp1[0]:.4f}, {fp1[1]:.4f})。")
    d.check(f"公式：|r(x)| = 1（x 與 {len(pts)} 個隨機點）", (float(np.linalg.norm(r1)), dev), (1.0, 0.0))
    d.check("第二種算法：沿射線二分法 ＝ 公式", (float(np.linalg.norm(r1 - r2)), agree), (0.0, 0.0), tol=1e-9)
    d.check("邊界上 r(x) = x（12 點）", bfix, 0.0)
    d.check("不動點：解線性方程 ＝ 迭代（壓縮比 ½）、h(x*) = x*", (float(np.linalg.norm(fp1 - fp2)), float(np.linalg.norm(AP.H_A104(fp1) - fp1))), (0.0, 0.0))

    @d.plot(size=(5.0, 5.0))
    def _(fig):
        ax = fig.add_subplot()
        t = np.linspace(0, TAU, 200)
        ax.plot(np.cos(t), np.sin(t), color="k")
        ax.plot([hx[0], r1[0]], [hx[1], r1[1]], color=PALETTE[0], lw=1.5)
        ax.scatter(*x, color=PALETTE[0], zorder=3, label="x")
        ax.scatter(*hx, color=PALETTE[1], zorder=3, label="h(x)")
        ax.scatter(*r1, color=PALETTE[2], zorder=3, label="r(x)")
        ax.scatter(*fp1, color="k", marker="*", s=90, zorder=3, label="不動點")
        ax.set_aspect("equal"); ax.legend(loc="lower left")
        ax.set_title("從 h(x) 經 x 的射線打到 $S^1$")


@demo("1.1", "Borsuk–Ulam：f(x) = f(−x) 的點", pages="pp. 32–33")
def borsuk_ulam(d, n=91):
    p = AP.BU_POINT
    gap = d.value("|f(x*) − f(−x*)|", float(np.linalg.norm(AP.BU_F(p) - AP.BU_F(-p))))
    g = d.value("格點搜尋的點", AP.bu_search(n))
    dist = min(float(np.linalg.norm(g - p)), float(np.linalg.norm(g + p)))
    eq = np.array([[math.cos(TAU * s), math.sin(TAU * s), 0.0] for s in S721])
    gz = np.array([complex(*(AP.BU_F(q) - AP.BU_F(-q))) for q in eq])
    w = d.value("赤道上 g = f(x) − f(−x) 的繞數", (round(AP.winding_unwrap(gz)), round(AP.winding_integral(gz))))
    odd = []
    for q in (1, 3, 5):
        hq = AP.odd_loop(q)
        odd.append((bool(np.allclose(hq(S721[:361] + 0.5), -hq(S721[:361]))), round(AP.winding_unwrap(hq(S721)))))
    d.value("奇迴圈 (h(s+½) = −h(s), 繞數)", odd)
    d.say("f(x, y, z) = (x + 0.6z + 0.3y², y − 0.5z + 0.4xz)。偶部分 (0.3y², 0.4xz) 在 x ↦ −x 下不變，奇部分 (x + 0.6z, y − 0.5z) = 0 給出閉式的點。")
    d.say("證明的核心：g(x) = f(x) − f(−x) 是奇映射，限制在赤道上繞奇數圈，不能延拓到半球 ⇒ g 有零點。")
    d.check("閉式：|f(x*) − f(−x*)| = 0、|x*| = 1", (gap, float(np.linalg.norm(p))), (0.0, 1.0))
    d.check(f"第二種算法：格點搜尋（{n}×{4 * n}）的點離 ±x* < 0.05", dist < 0.05, True)
    d.check("赤道上的奇映射繞奇數圈（展開＝積分＝1）", w, (1, 1))
    d.check_true("odd_loop(q)：h(s+½) = −h(s) 且繞數 q 為奇數（q = 1, 3, 5）", all(a and b % 2 == 1 for a, b in odd))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        TH, PH = np.meshgrid(np.linspace(0, math.pi / 2, 91), np.linspace(0, TAU, 181))
        P = np.stack([np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)])
        F = np.linalg.norm(np.array(AP.BU_F(P)) - np.array(AP.BU_F(-P)), axis=0)
        im = ax.contourf(PH, TH, F, 30, cmap="viridis")
        fig.colorbar(im, ax=ax)
        q = p if p[2] >= 0 else -p
        ax.scatter([math.atan2(q[1], q[0]) % TAU], [math.acos(q[2])], color="r", marker="*", s=120)
        ax.set_xlabel("經度 $\\phi$"); ax.set_ylabel("餘緯 $\\theta$")
        ax.set_title("$|f(x) - f(-x)|$ 在上半球（紅星：零點）")


@demo("1.1", "四面體的四個閉集沒有對蹠點對", pages="p. 33")
def tetra_cover(d, n=2000, seed=7):
    rng = np.random.default_rng(seed)
    X = np.array([_unit(rng, 3) for _ in range(n)])
    ok = d.value("沒有對蹠點的取樣數", sum(AP.tetra_cover_ok(x) for x in X))
    V = X @ AP.TETRA_NORMALS.T
    mm = d.value("min(max⟨x, nᵢ⟩)、max(min⟨x, nᵢ⟩)", (float(V.max(1).min()), float(V.min(1).max())))
    faces = d.value("四塊各有幾點", np.bincount([AP.tetra_face(x) for x in X], minlength=4))
    d.say("S² 被四面體四面的徑向投影蓋成四個閉集 A₁…A₄：沒有一塊含一對對蹠點 x、−x。")
    d.say("所以 Lusternik–Schnirelmann（任三個閉集蓋 S² 必有一塊含對蹠點）的「三」不能換成「四」。")
    d.check(f"隨機 {n} 點：x 與 −x 不在同一個閉集", ok, n)
    d.check_true("第二種算法：Σnᵢ = 0 ⇒ max⟨x, nᵢ⟩ > 0 > min⟨x, nᵢ⟩（x 在的塊 −x 不在）", mm[0] > 0 > mm[1])
    d.check("Σnᵢ = 0", np.abs(AP.TETRA_NORMALS.sum(0)).max(), 0.0)

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        lab = np.array([AP.tetra_face(x) for x in X])
        lon, lat = np.degrees(np.arctan2(X[:, 1], X[:, 0])), np.degrees(np.arcsin(X[:, 2]))
        for k in range(4):
            ax.scatter(lon[lab == k], lat[lab == k], s=4, color=PALETTE[k], label=f"$A_{k + 1}$")
        ax.set_xlabel("經度"); ax.set_ylabel("緯度"); ax.legend(markerscale=4)
        ax.set_title("四個閉集（經緯度）")


# ================================================================ 1.2
@demo("1.2", "自由群：約化字的乘積與反元素", pages="pp. 41–42")
def free_word_product(d, u="b^4a^5b^2a^-3", v="a^4b^-1ab^3", seed=3):
    U, V = AP.parse(u), AP.parse(v)
    UV = d.value("uv（約化）", AP.mul(U, V))
    w = AP.parse("ab^2a^-3b^-4")
    Wi = d.value("(ab²a⁻³b⁻⁴)⁻¹", AP.inv(w))
    steps = AP.reduce_steps(U + V)
    d.value("消去的位置對", steps)
    d.say(f"u = ${AP.word_tex(U)}$、v = ${AP.word_tex(V)}$：接起來後 a⁻³a⁴ 合併成 a（書 p. 41 的例子）。")
    d.say("自由群的乘法＝接起來再自由約化；反元素＝倒過來寫、每個字母取逆。")
    d.check("自由約化：uv = b⁴a⁵b²ab⁻¹ab³（書上的答案）", UV, AP.parse("b^4a^5b^2ab^-1ab^3") if (u, v) == ("b^4a^5b^2a^-3", "a^4b^-1ab^3") else AP.reduce(U + V))
    d.check("反元素 b⁴a³b⁻²a⁻¹（書上的答案）", Wi, AP.parse("b^4a^3b^-2a^-1"))
    rng = random.Random(seed)
    agree = 0
    for _ in range(200):
        x = "".join(rng.choice("aAbB") for _ in range(rng.randint(0, 9)))
        y = "".join(rng.choice("aAbB") for _ in range(rng.randint(0, 9)))
        agree += (AP.reduce(x) == AP.reduce(y)) == (AP.sanov(x) == AP.sanov(y))
    d.check("第二種算法：Sanov 矩陣 S(u)S(v) = S(uv)、S(w w⁻¹) = I", (AP.sanov(U + V) == AP.sanov(UV), AP.sanov(w + Wi)), (True, ID2))
    d.check("200 對隨機字：約化相同 ⇔ Sanov 矩陣相同（表示忠實）", agree, 200)

    @d.plot(size=(7.0, 3.0))
    def _(fig):
        ax = fig.add_subplot()
        gone = {i for p in steps for i in p}
        for row, (wd, lab) in enumerate(((U + V, "u v"), (UV, "uv 約化"))):
            for i, x in enumerate(wd):
                col = COL[x.lower()]
                face = col if x.islower() else "white"
                alpha = 0.25 if (row == 0 and i in gone) else 1.0
                ax.add_patch(Rectangle(
                    (i,-row * 1.4), 0.9, 0.9, fc=face, ec=col, lw=1.5, alpha=alpha))
            ax.text(-0.5, -row * 1.4 + 0.45, lab, ha="right", va="center")
        ax.set_xlim(-3, len(U + V) + 1); ax.set_ylim(-2, 1.2)
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_title("紅 a、藍 b；空心是反元素；淡色被消去")


@demo("1.2", "ℤ₂ * ℤ₂ 的元素與仿射表示", pages="p. 42")
def dihedral_inf(d, L=4):
    E = AP.fp_elements({"a": 2, "b": 2}, L)
    mats = {AP.d_inf_matrix(w) for w in E}
    d.value("約化字", ["".join(g for g, _ in w) or "e" for w in E])
    T = np.array(AP.d_inf_matrix((("a", 1), ("b", 1)))).reshape(2, 2)
    d.value("ab 的矩陣", T)
    d.say("ℤ₂ * ℤ₂ = ⟨a, b | a², b²⟩：約化字是 a、b 交替（e, a, b, ab, ba, aba, …），長度 ≤ L 的有 2L + 1 個。")
    d.say("表示成 ℝ 上的仿射映射 a: x ↦ −x、b: x ↦ 1 − x（兩個反射），ab 是平移 x ↦ x − 1（無限階），所以群是無限二面體群。")
    d.check(f"約化字 2L + 1 = {2 * L + 1} 個", len(E), 2 * L + 1)
    d.check("第二種算法：仿射表示的矩陣兩兩相異", len(mats), len(E))
    d.check_true("ab 是非零平移（無限階）", T[0, 0] == 1 and T[0, 1] != 0)

    @d.plot(size=(7.0, 3.2))
    def _(fig):
        ax = fig.add_subplot()
        for k, w in enumerate(E):
            M = np.array(AP.d_inf_matrix(w)).reshape(2, 2)
            x0, x1 = sorted((M[0, 1], M[0, 0] + M[0, 1]))
            ax.plot([x0, x1], [0, 0], lw=8, color=PALETTE[k % 10], solid_capstyle="butt")
            ax.text((x0 + x1) / 2, 0.15, "$" + ("".join(g for g, _ in w) or "e") + "$", ha="center", fontsize=9)
        ax.set_ylim(-0.5, 0.6); ax.set_yticks([])
        ax.set_title("每個元素把 [0, 1] 送到不同的一格")


@demo("1.2", "交換化：M_g、N_g、Klein 瓶、G_{m,n}", pages="pp. 50–51")
def abelianizations(d, kmax=5):
    cases = [("$M_1$", [AP.surface_relator(1)], AP.surface_gens(1), (2, [])),
             ("$M_2$", [AP.surface_relator(2)], AP.surface_gens(2), (4, [])),
             ("$N_1$", [AP.nonorientable_relator(1)], "a", (0, [2])),
             ("$N_2$", [AP.nonorientable_relator(2)], "ab", (1, [2])),
             ("$N_3$", [AP.nonorientable_relator(3)], "abc", (2, [2])),
             ("Klein $aba^{-1}b$", ["abAb"], "ab", (1, [2])),
             ("Klein $a^2c^2$", ["aacc"], "ac", (1, [2])),
             ("$G_{2,3}$", [AP.torus_knot_relator(2, 3)], "ab", (1, [])),
             ("$G_{3,4}$", [AP.torus_knot_relator(3, 4)], "ab", (1, [])),
             ("$G_{2,2}$", [AP.torus_knot_relator(2, 2)], "ab", (1, [2]))]
    got = [AP.abelianize(r, g) for _, r, g, _ in cases]
    d.value("交換化 (秩, 撓)", {nm: ab for (nm, *_), ab in zip(cases, got)})
    homs = [[AP.hom_count(r, g, k) for k in range(2, kmax + 1)] for _, r, g, _ in cases]
    pred = [[AP.hom_count_predicted(*ab, k) for k in range(2, kmax + 1)] for ab in got]
    d.say("π₁ 由胞腔讀出：一個 0 胞腔、每條邊一個生成元、每塊 2 胞腔一個關係子。交換化 ＝ 關係矩陣的 Smith 標準形。")
    d.say("M_g → ℤ^{2g}、N_g → ℤ^{g−1} ⊕ ℤ₂、Klein 瓶兩種表示都 → ℤ ⊕ ℤ₂、G_{m,n}（gcd = 1）→ ℤ：交換化不同 ⇒ 曲面互不同胚。")
    d.check("Smith 標準形 ＝ 書上的答案", got, [c[3] for c in cases])
    d.check(f"第二種算法：|Hom(G, ℤ_k)| 暴力數 ＝ 由交換化預測（k = 2…{kmax}）", homs, pred)

    @d.plot(size=(6.4, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        ax.axis("off")
        for i, ((nm, _, _, _), ab) in enumerate(zip(cases, got)):
            ax.text(0.02, 1 - (i + 0.5) / len(cases), nm, fontsize=10, va="center")
            ax.text(0.45, 1 - (i + 0.5) / len(cases), "$\\cong " + AP.ab_tex(*ab) + "$", fontsize=10, va="center")
            ax.text(0.75, 1 - (i + 0.5) / len(cases), f"Hom→$\\mathbb{{Z}}_2$：{homs[i][0]}", fontsize=9, va="center")
        ax.set_title("$\\pi_1$ 的交換化")


@demo("1.2", "立方體的 1 骨架：π₁ 自由、秩 5", pages="p. 43")
def cube_rank(d):
    G = AP.cube_graph()
    tb, tk = G.spanning_tree("bfs"), G.spanning_tree("kruskal")
    d.value("(V, E)", (G.V, G.E))
    d.value("BFS 樹邊、Kruskal 樹邊", (len(tb), len(tk)))
    d.say("圖的 π₁ 是自由群：壓掉一棵極大樹（7 條邊）後剩 1 個頂點、5 個圈 ⇒ π₁ ≅ F₅。")
    d.check("BFS 樹：7 條邊、壓掉後 (1 點, 5 圈)", (len(tb), G.collapse(tb)), (7, (1, 5)))
    d.check("第二種算法：Kruskal 樹 7 條邊、E − V + 1 = 5 ＝ 圈秩", (len(tk), G.E - G.V + 1, G.circles), (7, 5, 5))

    @d.plot(size=(5.0, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        P = G.pos
        for i, (a, b) in enumerate(G.edges):
            on = i in set(tb)
            ax.plot(*P[[a, b]].T, color=PALETTE[2] if on else PALETTE[1], lw=3 if on else 1.2, ls="-" if on else "--")
        ax.scatter(*P.T, c="k", zorder=3)
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_title("綠：BFS 極大樹；紅虛線：5 個生成元")


@demo("1.2", "van Kampen 證明的格子：每點最多在 3 塊裡", pages="p. 45")
def vk_grid_overlap(d, m=4, n=3):
    R1, R0 = AP.vk_grid(m, n), AP.vk_grid(m, n, False)
    c1, g1 = AP.vk_max_overlap(R1), AP.vk_max_overlap(R1, "grid")
    c0, g0 = AP.vk_max_overlap(R0), AP.vk_max_overlap(R0, "grid")
    area = sum((x1 - x0) * (y1 - y0) for x0, x1, y0, y1 in R1)
    d.value("錯開：角、全部交點", (c1, g1))
    d.value("不錯開：角、全部交點", (c0, g0))
    d.say(f"I×I 切成 {n} 列、每列 {m} 塊；奇數列的直線錯開半格，所以每個點最多落在 3 塊（閉）長方形裡。")
    d.say("這讓證明裡的「每點附近的 F 落在三個開集的交集裡」成立（題設要三重交集道路連通）。")
    d.check("只看長方形的角：最多 3 塊", c1, 3)
    d.check("第二種算法：所有直線交點都看 ＝ 3；不錯開時 4（角與交點都是）", (g1, c0, g0), (3, 4, 4))
    d.check("長方形面積和 = 1（不重疊地鋪滿）", area, 1.0, tol=1e-12)

    @d.plot(size=(5.0, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        for k, (x0, x1, y0, y1) in enumerate(R1):
            ax.add_patch(Rectangle(
                (x0, y0), x1 - x0, y1 - y0, fc=PALETTE[k % 10], alpha=0.25, ec="k"))
            ax.text((x0 + x1) / 2, (y0 + y1) / 2, f"$R_{{{k + 1}}}$", ha="center", va="center", fontsize=8)
        gm = np.array(AP.vk_gamma(R1, len(R1) // 2))
        ax.plot(gm[:, 0], gm[:, 1], color="k", lw=2.5, label=f"$\\gamma_{{{len(R1) // 2}}}$")
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal"); ax.legend(loc="upper right")
        ax.set_title("錯開的格子與路徑 $\\gamma_r$")


@demo("1.2", "環面紐結群 G_{m,n} 讀回 {m, n}", pages="pp. 47–48")
def torus_knot_group(d, m=2, n=3):
    ti = AP.torus_knot_invariants(m, n)
    d.value("交換化", ti["ab"])
    d.value("G/C ≅ ℤ_m*ℤ_n 交換化的階、最大撓階", (ti["quotient_order"], ti["max_torsion"]))
    K = AP.torus_knot(m, n, 360)
    nc = d.value("從上往下看的交叉點數", len(AP.crossings(K)))
    d.say(f"K_{{{m},{n}}} 的補集的 π₁ ＝ G_{{m,n}} = ⟨a, b | a^m = b^n⟩（a 是實心環面的核心、b 是外面的）。")
    d.say("中心 C = ⟨a^m⟩，G/C ≅ ℤ_m * ℤ_n：交換化 ℤ_{mn}（階 mn），最大有限階 max(m, n) ⇒ 讀回 {m, n}，不同的環面紐結不同痕。")
    d.check("交換化 ℤ、讀回 {m, n}", (ti["ab"], ti["recovered"]), ((1, []), tuple(sorted((m, n)))))
    pairs = [(p, q) for p in range(2, 12) for q in range(p + 1, 12) if math.gcd(p, q) == 1]
    d.check("(mn, max) 對 gcd = 1 的 2 ≤ m < n ≤ 11 互不相同", len({(p * q, q) for p, q in pairs}), len(pairs))
    d.check(f"第二種算法：投影的交叉點數 n(m − 1) = {n * (m - 1)}", nc, n * (m - 1))
    if (m, n) == (2, 3):
        a2, b3 = AP.mat_word("aa", AP.B3_SL2), AP.mat_word("bbb", AP.B3_SL2)
        cen = all((AP.mat_word(w, AP.B3_SL2) @ a2 == a2 @ AP.mat_word(w, AP.B3_SL2)).all() for w in ("a", "b", "aB", "abAB"))
        d.check_true("第二種算法：SL(2, ℤ) 裡 a² = b³ = −I 在中心（(2,3) 三葉結）", (a2 == -np.eye(2)).all() and (b3 == -np.eye(2)).all() and cen)

    @d.plot(size=(5.6, 4.6))
    def _(fig):
        ax = _ax3d(fig, elev=50)
        ax.plot(*K.T, color=PALETTE[3], lw=2)
        _equal3d(ax, K)
        ax.set_title(f"$K_{{{m},{n}}}$：交叉點 {nc} 個")


# ================================================================ 1.3
@demo("1.3", "p. 58 的有限覆疊 (1)–(9)", pages="p. 58")
def book_covers(d):
    rows = []
    for k, C in AP.BOOK_COVERS.items():
        basis = AP.book_basis(k)
        St = AP.stallings(basis)
        rows.append((k, C.n, len(basis), all(C.closes(w) for w in basis), St.complete and St.canonical() == C.canonical(),
                     AP.stallings_rank(St), C.rank))
    d.value("(k, 葉數, 基的個數)", [(k, n, r) for k, n, r, *_ in rows])
    d.say("S¹ ∨ S¹ 的 n 葉覆疊 ＝ 一對置換 (a, b)：頂點 v 沿 a 邊走到 a(v)。書上每個圖旁邊寫著 p_*π₁ 的一組基。")
    d.say("Stallings 摺疊：把基的字畫成基點上的花瓣，同一點出發、同標號的邊合併，摺完就是書上的圖。")
    d.check_true("圖的置換：書上的基都在基點閉合（9 個）", all(r[3] for r in rows))
    d.check_true("第二種算法：Stallings 摺疊 ＝ 同一個圖（canonical 相同）", all(r[4] for r in rows))
    d.check("秩 ＝ 葉數 + 1 ＝ 基的個數 ＝ 摺疊圖的 E − V + 1", [(r[2], r[5], r[6]) for r in rows], [(r[1] + 1,) * 3 for r in rows])

    @d.plot(size=(7.2, 6.6))
    def _(fig):
        for i, k in enumerate(AP.BOOK_COVERS):
            L = AP.cover_layout(k)
            _draw_cover(fig.add_subplot(3, 3, i + 1), L["pos"], L["edges"], L["base"], f"({k})")


@demo("1.3", "p. 58 的無限覆疊 (10)–(14)", pages="p. 58")
def infinite_covers(d, N=3):
    ok = {k: all(AP.closes_inf(*AP.infinite_cover(k), w) for w in AP.book_basis(k, N)) for k in (10, 11, 12, 13, 14)}
    d.value("基閉合", ok)
    ls = {k: set(AP.line_schreier(k, range(-4, 6) if k == 10 else range(-2, 3))) == set(AP.book_basis(k, 2)) for k in (10, 11)}
    inc = {k: (AP.stallings(AP.book_basis(k)).complete, AP.closes_inf(*AP.infinite_cover(k), "b")) for k in (12, 13, 14)}
    d.value("(12)–(14)：摺疊完整？b 閉合？", inc)
    d.say("(10)、(11)：頂點是整數，b 往右一格；(12)–(14)：一個小核心圖往外接上萬有覆疊的樹。都是無限葉，子群指數無限。")
    d.say("(10)、(11) 取「b 那條線」當極大樹，每條 a 邊給一個 Schreier 生成元 b^v a b^{−a(v)}：正是書上的無限基。")
    d.check_true(f"規則上書上的基都閉合（|n| ≤ {N}）", all(ok.values()))
    d.check_true("第二種算法：(10)(11) 以 b 線為樹的 Schreier 基 ＝ 書上的基", all(ls.values()))
    d.check_true("(12)–(14)：摺疊不完整（無限指數）、b 不閉合", all(not c and not b for c, b in inc.values()))

    @d.plot(size=(7.6, 5.0))
    def _(fig):
        for i, k in enumerate((10, 11, 12, 13, 14)):
            L = AP.cover_layout(k, 2 if k >= 12 else 3)
            _draw_cover(fig.add_subplot(2, 3, i + 1), L["pos"], L["edges"], L["base"], f"({k})", loop_r=0.12)


@demo("1.3", "(1)–(9) 的 deck 變換群", pages="pp. 70–71")
def deck_groups(d):
    rows = {}
    for k, C in AP.BOOK_COVERS.items():
        rows[k] = (C.n, len(C.deck_group()), len(C.centralizer()), C.is_normal())
    d.value("(葉數, |deck|, |中心化子|, 正規)", rows)
    d.value("(7)、(8) 的 deck 群", (AP.group_type(AP.BOOK_COVERS[7].deck_group()), AP.group_type(AP.BOOK_COVERS[8].deck_group())))
    d.say("deck 變換：保持標號的自同構，由基點的像決定；基點可以送到 v ⇔ 以 v 為基點的圖與原圖同構（canonical 相同）。")
    d.say("正規覆疊 ⇔ deck 群在每一葉上可遞 ⇔ |deck| = 葉數。書上 (1)(2)(5)(6)(7)(8) 是正規的，(3)(4)(9) 不是。")
    d.check("canonical 相同的頂點數 ＝ 置換群的中心化子大小", [r[1] for r in rows.values()], [r[2] for r in rows.values()])
    d.check("第二種算法：正規 ⟺ |deck| = 葉數 ⟺ 書上的正規清單", [(r[3], r[1] == r[0]) for r in rows.values()],
            [(k in AP.BOOK_NORMAL,) * 2 for k in rows])
    d.check("(7) 的 deck 群 ℤ₄、(8) 的 ℤ₂×ℤ₂（中心化子也一樣）",
            (AP.group_type(AP.BOOK_COVERS[7].centralizer()), AP.group_type(AP.BOOK_COVERS[8].centralizer())), ("Z4", "Z2xZ2"))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ks = list(rows)
        ax.bar([k - 0.2 for k in ks], [rows[k][0] for k in ks], 0.4, color="lightgray", label="葉數")
        ax.bar([k + 0.2 for k in ks], [rows[k][1] for k in ks], 0.4,
               color=[PALETTE[2] if rows[k][3] else PALETTE[1] for k in ks], label="|deck|（綠：正規）")
        ax.set_xticks(ks); ax.set_xticklabels([f"({k})" for k in ks]); ax.legend()
        ax.set_title("deck 群的大小")


@demo("1.3", "萬有覆疊的樹（p. 59）", pages="p. 59")
def universal_tree(d, levels=5, lam=1 / 3):
    cnt = d.value("各層新頂點數（列舉約化字）", AP.tree_counts(levels))
    T = AP.fractal_tree(min(levels, 4), lam)
    P = list(T["pos"].values())
    distinct = len({tuple(np.round(p, 12)) for p in P})
    cross = AP.segments_cross([(T["pos"][u], T["pos"][v]) for u, v, _, _ in T["edges"]])
    lens = max(abs(math.dist(T["pos"][u], T["pos"][v]) - (1 - lam) * lam ** (k - 1)) for u, v, _, k in T["edges"])
    d.say("S¹ ∨ S¹ 的萬有覆疊：頂點 ＝ F(a, b) 的約化字，每點四條邊（a 左右、b 上下），第 k 層的邊長 (1 − λ)λ^{k−1}（λ = 1/3）。")
    d.say("第 n 層有 4·3^{n−1} 個新頂點（第一步 4 個方向，之後不能走回頭）。這棵樹可縮，所以是單連通的覆疊。")
    d.check("列舉約化字 ＝ 4·3^{n−1}", cnt, [4 * 3 ** (k - 1) for k in range(1, levels + 1)])
    d.check(f"第二種算法：座標不重合（{len(P)} 點）、邊兩兩不相交", (distinct, cross), (len(P), 0))
    d.check("邊長 (1 − λ)λ^{k−1}", lens, 0.0, tol=1e-12)

    @d.plot(size=(5.2, 5.2))
    def _(fig):
        ax = fig.add_subplot()
        for u, v, lab, k in T["edges"]:
            ax.plot(*np.array([T["pos"][u], T["pos"][v]]).T, color=COL[lab], lw=max(0.6, 2.2 - 0.4 * k))
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_title("$S^1\\vee S^1$ 的萬有覆疊（紅 a、藍 b）")


@demo("1.3", "S¹ ∨ S¹ 的連通 n 葉覆疊計數", pages="pp. 68–69")
def count_covers(d, n=3):
    c = AP.count_covers(n)
    d.value("暴力列舉", c)
    hall = d.value("Hall 遞迴（有基點）", AP.hall_count(n))
    d.say("連通 n 葉覆疊 ＝ 生成可遞群的置換對 (a, b)。有基點的同構類 ＝ 指數 n 的子群；無基點的 ＝ 子群的共軛類。")
    d.say(f"n = {n}：有基點 {c['pointed']} 個、無基點 {c['unpointed']} 個；置換對 {c['pairs']} = {c['pointed']}·({n} − 1)!。")
    if n in (2, 3):
        d.check("書上的答案：n = 2 有 3 個、n = 3 有 7 個（無基點）", c["unpointed"], {2: 3, 3: 7}[n])
    d.check("第二種算法：有基點的個數 ＝ Hall 遞迴", c["pointed"], hall)
    d.check("無基點：canonical 去重 ＝ 共軛軌道數；置換對 ＝ 有基點 × (n−1)!", (c["unpointed"], c["pairs"]),
            (c["conj_orbits"], c["pointed"] * math.factorial(n - 1)))

    @d.plot(size=(7.6, 4.0))
    def _(fig):
        reps = AP.cover_representatives(n)
        pos = AP.cover_ring_layout(n)
        cols = (len(reps) + 1) // 2
        for i, (C, k) in enumerate(reps):
            _draw_cover(fig.add_subplot(2, cols, i + 1), pos, C.edges(), 0, f"有基點 {k} 個", loop_r=0.14)


# ================================================================ 1.A
@demo("1.A", "指數 n 子群的秩 1 + n(r − 1)", pages="p. 85")
def schreier_rank(d, n=3, r=2, sample=30):
    pairs = AP.transitive_pairs(n)[:sample] if r == 2 else None
    lens = []
    if r == 2:
        for a, b in pairs:
            C = AP.Cover({"a": a, "b": b})
            B = C.schreier_basis()
            lens.append((len(B), all(C.closes(w) for w in B), 1 - (C.n - len(C.edges()))))
    else:
        rng = random.Random(1)
        for _ in range(sample):
            perms = {g: rng.sample(range(n), n) for g in "abc"[:r]}
            C = AP.Cover(perms)
            if C.is_connected():
                B = C.schreier_basis()
                lens.append((len(B), all(C.closes(w) for w in B), 1 - (C.n - len(C.edges()))))
    d.value("(Schreier 基長度, 都閉合, 1 − χ)", lens[:6])
    want = AP.schreier_rank(n, r)
    d.say(f"F_r 的指數 n 子群 ＝ ⋁_r S¹ 的 n 葉連通覆疊：V = n、E = rn，χ = n − rn，秩 1 − χ = 1 + n(r − 1) = {want}。")
    d.say("Schreier 基：BFS 極大樹以外的每條邊 v →g u 給 γ_v g γ_u⁻¹（γ_v 是樹上從基點到 v 的字）。")
    d.check(f"Schreier 基長度 ＝ {want}（{len(lens)} 個覆疊）、每個都閉合", [(L, ok) for L, ok, _ in lens], [(want, True)] * len(lens))
    d.check("第二種算法：1 + n(r − 1) ＝ 1 − χ", [x for _, _, x in lens], [want] * len(lens))
    C3 = AP.Cover({"a": [1, 0], "b": [0, 1], "c": [1, 0]})
    d.check("3 個生成元、指數 2：秩 5", len(C3.schreier_basis()), AP.schreier_rank(2, 3))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ns = np.arange(1, 9)
        for rr, col in zip((2, 3, 4), PALETTE):
            ax.plot(ns, [AP.schreier_rank(k, rr) for k in ns], "o-", color=col, label=f"r = {rr}")
        ax.scatter([n], [want], s=150, facecolors="none", edgecolors="k")
        ax.set_xlabel("指數 n"); ax.set_ylabel("秩"); ax.legend()
        ax.set_title("子群的秩 $1 + n(r - 1)$")


@demo("1.A", "交換子群 F₂' 的基", pages="p. 87")
def commutator_basis(d, M=2, N=2):
    cb, ls = AP.commutator_basis(M, N), AP.lattice_schreier(M, N)
    d.value("書的公式（前 4 個）", cb[:4])
    step, b0 = AP.lattice_cover(max(M, N) + 1)
    closes = all(AP.closes_inf(step, b0, w) for w in cb)
    es = all(AP.exp_sum(w, "a") == 0 == AP.exp_sum(w, "b") for w in cb)
    St = AP.stallings(cb)
    d.say("F₂' 的覆疊是 ℤ² 格子（a 往右、b 往上）；極大樹取 x 軸 ∪ 所有直線，剩下的每條 a 邊給一個基元素。")
    d.say(f"基：a^m b^n a b^{{−n}} a^{{−m−1}}（m ∈ ℤ、n ≠ 0）；這裡 |m| ≤ {M}、1 ≤ |n| ≤ {N}，共 {len(cb)} 個。")
    d.check("書的公式 ＝ 格子上的 Schreier 生成元（同順序）", cb, ls)
    d.check_true("第二種算法：指數和都是 0、在格子覆疊上閉合（都在 F₂' 裡）", es and closes)
    d.check("自由獨立：Stallings 摺疊圖的秩 ＝ 字數", AP.stallings_rank(St), len(cb))

    @d.plot(size=(5.6, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        R = max(M, N) + 1
        for y in range(-R, R + 1):
            for x in range(-R, R):
                ax.plot([x, x + 1], [y, y], color=PALETTE[2] if y == 0 else PALETTE[1], lw=3 if y == 0 else 1, ls="-" if y == 0 else "--")
        for x in range(-R, R + 1):
            ax.plot([x, x], [-R, R], color=PALETTE[2], lw=3)
        ax.scatter([0], [0], s=80, facecolors="none", edgecolors="k", zorder=3)
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_title("綠：極大樹；紅虛線：每條給一個基元素")


@demo("1.A", "極大樹逐層長出", pages="p. 84")
def max_tree_layers(d):
    idx, perms = AP.coset_enumerate(AP.PRESENTATIONS["B(2,3)"][1], "ab")
    C = AP.Cover(perms)
    paths = C.spanning_tree()
    layers = d.value("BFS 層的頂點數", np.bincount([len(w) for w in paths.values()]))
    D = _floyd(C.n, [(v, u) for v, u, _ in C.edges()])
    dist = d.value("Floyd–Warshall 距離分布", np.bincount(D[C.base].astype(int)))
    d.say(f"以 Burnside 群 B(2,3) 的 Cayley 圖（{C.n} 個頂點、{len(C.edges())} 條邊）為例：從基點 BFS，一層一層把新頂點接上樹。")
    d.say("每層只接第一次碰到的頂點，所以 BFS 樹是極大樹，且樹上到 v 的路徑是最短路徑。")
    d.check("樹含每個頂點、樹邊 = V − 1", (len(paths), len(C.tree_edges())), (C.n, C.n - 1))
    d.check("第二種算法：每層頂點數 ＝ Floyd–Warshall 的距離分布", layers, dist)

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ax.bar(range(len(layers)), layers, color=PALETTE[2])
        ax.plot(range(len(dist)), dist, "ko", label="距離分布")
        ax.set_xlabel("層（到基點的距離）"); ax.set_ylabel("頂點數"); ax.legend()
        ax.set_title("BFS 極大樹的層（B(2,3) 的 Cayley 圖）")


# ================================================================ 1.B
@demo("1.B", "S^∞ 的收縮永不經過 0", pages="p. 88")
def sinf_contraction(d, dim=6, trials=20, seed=5):
    rng = np.random.default_rng(seed)
    xs = [np.concatenate([_unit(rng, dim - 1), [0.0]]) for _ in range(trials)]
    mins = np.array([AP.sinf_min_norm(x, 801) for x in xs])
    lbs = np.array([AP.sinf_lower_bound(x) for x in xs])
    d.value("最小模（取樣）", np.round(mins, 4))
    d.value("下界公式", np.round(lbs, 4))
    ends = max(float(np.linalg.norm(AP.sinf_contract(x, 0) - x)) + float(np.linalg.norm(AP.sinf_contract(x, 2) - np.eye(dim)[0])) for x in xs)
    d.say("S^∞ 可縮：先 f_t = (1 − t)x + t·(0, x₁, x₂, …)（右移），再直線推到 e₁；兩段都不經過 0，正規化就是 S^∞ 裡的同倫。")
    d.say("所以 S^∞ 是 K(ℤ₂, 1) = ℝP^∞ 的萬有覆疊（可縮）。")
    d.check_true(f"取樣（801 點）：最小模 > 0.3（{trials} 個隨機 x）", mins.min() > 0.3)
    d.check_true("第二種算法：最小模 ≥ 下界公式", bool(np.all(mins >= lbs - 1e-9)))
    d.check("起點 x、終點 e₁", ends, 0.0)

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ts = np.linspace(0, 2, 201)
        for k, x in enumerate(xs[:5]):
            ax.plot(ts, [np.linalg.norm(AP.sinf_contract(x, t)) for t in ts], color=PALETTE[k])
            ax.axhline(lbs[k], color=PALETTE[k], ls=":", lw=0.8)
        ax.set_xlabel("t"); ax.set_ylabel("$|f_t(x)|$"); ax.set_ylim(0, 1.1)
        ax.set_title("收縮途中的模（虛線：下界）")


@demo("1.B", "Bℤ_m 的單形與 ∂∂ = 0", pages="pp. 89–90")
def bar_complex(d, m=3, nmax=3):
    counts = d.value("n 維單形數", [len(AP.bar_simplices(m, k)) for k in range(nmax + 1)])
    eg = [AP.eg_simplices_count(m, k) for k in range(nmax + 1)]
    dd = sum(len(AP.bar_boundary(AP.bar_boundary({s: 1}, m), m)) for k in range(2, nmax + 1) for s in AP.bar_simplices(m, k))
    d.say(f"EG 的 n 維單形是 [g₀, …, gₙ]（{m}^{{n+1}} 個），G 自由作用，BG = EG/G 的單形 [g₁|…|gₙ] 有 {m}^n 個。")
    d.say("面 d_i：i = 0 去掉 g₁、i = n 去掉 gₙ、其餘把 g_i、g_{i+1} 相乘；Δ 複形的邊界 ∂ = Σ(−1)^i d_i。")
    d.check(f"m^n 個（m = {m}）", counts, [m ** k for k in range(nmax + 1)])
    d.check("第二種算法：EG 的 m^{n+1}/m 個", eg, counts)
    d.check("∂∂ = 0（每個 2…nmax 維單形）", dd, 0)

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        for mm, col in zip((2, 3, 4), PALETTE):
            ax.semilogy(range(nmax + 2), [mm ** k for k in range(nmax + 2)], "o-", color=col, label=f"m = {mm}")
        ax.set_xlabel("維數 n"); ax.set_ylabel("單形數"); ax.legend()
        ax.set_title("$B\\mathbb{Z}_m$ 的 n 維單形數 $m^n$")


@demo("1.B", "Baumslag–Solitar 群 BS(1,2)", pages="pp. 94–95")
def baumslag_solitar(d, K=6):
    rel = AP.bs_affine("baBAA")
    d.value("bab⁻¹a⁻² 的仿射映射", rel)
    up, down = _bs_neighbor_cosets(K)
    ab = d.value("交換化", AP.abelianize(["baBAA"], "ab"))
    homs = [AP.hom_count(["baBAA"], "ab", k) for k in range(2, 7)]
    d.say("BS(1,2) = ⟨a, b | bab⁻¹ = a²⟩：一個頂點群 ℤ = ⟨a⟩、一條自迴圈邊，兩端的包含是 ×1 與 ×2。")
    d.say("表示成仿射映射 a: x ↦ x + 1、b: x ↦ 2x；Bass–Serre 樹每點度數 ＝ 邊群在頂點群裡的指數和 1 + 2 = 3。")
    d.check("仿射表示：bab⁻¹a⁻² = id、bab⁻¹ = a²、ab ≠ ba", (rel, AP.bs_affine("baB") == AP.bs_affine("aa"), AP.bs_affine("ab") != AP.bs_affine("ba")),
            ((1, 0), True, True))
    d.check("樹的度數 1 + 2；第二種算法：仿射表示數鄰居陪集 (b⁻¹ 方向, b 方向)", (AP.graph_of_groups_degree([1, 2]), down, up), (3, 1, 2))
    d.check("交換化 ℤ（Smith）＝ Hom 計數 |Hom(G, ℤ_k)| = k", (ab, homs), ((1, []), [AP.hom_count_predicted(*ab, k) for k in range(2, 7)]))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        xs = np.linspace(-2, 2, 5)
        ax.plot(xs, xs + 1, color=PALETTE[1], label="a: x+1")
        ax.plot(xs, 2 * xs, color=PALETTE[0], label="b: 2x")
        ax.plot(xs, xs + 2, color="k", ls=":", lw=2, label="$bab^{-1} = a^2$: x+2")
        ax.set_aspect("equal"); ax.legend()
        ax.set_title("BS(1,2) 的仿射表示")


# ================================================================ 1.E 習題
@demo("1.E", "習題 1.1.8：環面上不必有 f(x) = f(−x)", pages="p. 38")
def ex1_1_8_torus(d, n=200, seed=2):
    th = np.linspace(0, TAU, n, endpoint=False)
    fx = lambda a: np.stack([np.cos(a), np.sin(a)], -1)                   # noqa: E731  f(x, y) = x ∈ S¹ ⊂ ℝ²
    TH, PH = np.meshgrid(th, th)
    gap = np.linalg.norm(fx(TH) - fx(TH + np.pi), axis=-1)
    rng = np.random.default_rng(seed)
    a = rng.uniform(0, TAU, 5000)
    gap2 = np.linalg.norm(fx(a) - fx(a + np.pi), axis=-1)
    d.value("格點 min|f(p) − f(−p)|", float(gap.min()))
    d.value("隨機 min|f(p) − f(−p)|", float(gap2.min()))
    d.say("環面 S¹×S¹ 上的「對蹠」(x, y) ↦ (−x, −y)。f(x, y) = x ∈ S¹ ⊂ ℝ²：f(x, y) = f(−x, −y) 要 x = −x，不可能。")
    d.say("|f(p) − f(−p)| = |2x| = 2 處處成立 ⇒ Borsuk–Ulam 對環面不成立（π₁ 的論證要用到 S² 的奇映射）。")
    d.check(f"格點 {n}×{n}：|f(p) − f(−p)| ≡ 2", (float(gap.min()), float(gap.max())), (2.0, 2.0), tol=1e-12)
    d.check("第二種算法：隨機 5000 點的最小距離 2", float(gap2.min()), 2.0, tol=1e-12)

    @d.plot(size=(7.0, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.imshow(gap, origin="lower", extent=(0, TAU, 0, TAU), vmin=0, vmax=2.5)
        ax.set_title("環面：$|f(p)-f(-p)| = 2$"); ax.set_xlabel("x 角"); ax.set_ylabel("y 角")
        ax2 = fig.add_subplot(1, 2, 2)
        TT, PP = np.meshgrid(np.linspace(0, math.pi / 2, 61), np.linspace(0, TAU, 121))
        P = np.stack([np.sin(TT) * np.cos(PP), np.sin(TT) * np.sin(PP), np.cos(TT)])
        F = np.linalg.norm(np.array(AP.BU_F(P)) - np.array(AP.BU_F(-P)), axis=0)
        ax2.contourf(PP, TT, F, 20, vmin=0, vmax=2.5)
        ax2.set_title("對照：$S^2$ 上有零點")


@demo("1.E", "習題 1.1.12：π₁(S¹) → π₁(S¹) 的同態都由 z ↦ zⁿ 誘導", pages="p. 38")
def ex1_1_12_hom(d, nmax=3):
    ns = list(range(-nmax, nmax + 1))
    wu = d.value("z ↦ zⁿ 把生成元送到（展開）", [round(AP.winding_unwrap(AP.omega(n, S721))) for n in ns])
    wi = [AP.winding_integral(AP.omega(n, S721)) for n in ns]
    comp = [(n, m, round(AP.winding_unwrap(AP.omega(n * m, S721)))) for n in (2, -1) for m in (3, -2)]
    d.say("ℤ → ℤ 的同態由 1 的像 n 決定（乘 n）。φ(z) = zⁿ 把 ω₁ 送到 ω_n，所以 φ_* = 乘 n：每個同態都實現了。")
    d.say("合成：(zⁿ)ᵐ = z^{nm} 誘導乘 nm（φ ↦ φ_* 是函子）。")
    d.check("zⁿ 的繞數 n（展開輻角）", wu, ns)
    d.check("第二種算法：積分 (1/2πi)∮dz/z = n", np.array(wi), np.array(ns, float), tol=1e-3)
    d.check("合成 z ↦ (zⁿ)ᵐ 的繞數 nm", [w for *_, w in comp], [n * m for n, m, _ in comp])

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        for n, col in zip((1, 2, 3), PALETTE):
            ax.plot(S721, AP.lift_turns(AP.omega(n, S721)), color=col, label=f"$z^{n}$")
        ax.set_xlabel("s"); ax.set_ylabel("提升（圈）"); ax.legend()
        ax.set_title("$z\\mapsto z^n$ 誘導乘 n")


@demo("1.E", "習題 1.1.16：六個不存在的收縮", pages="p. 39")
def ex1_1_16_retracts(d):
    cases = _retract_cases()
    rows = []
    for name, (xg, xr), (ag, ar), k in cases:
        rx, ra = AP.abelianize(xr, xg)[0], AP.abelianize(ar, ag)[0]
        imp = (ra > rx) if k is None else (k not in (1, -1))
        hx, ha = AP.hom_count(xr, xg, 2), AP.hom_count(ar, ag, 2)
        rows.append((name, rx, ra, k, imp, hx, ha))
    d.value("(題, π₁(X) 秩, π₁(A) 秩, i_* = ×k)", [(r[0], r[1], r[2], r[3]) for r in rows])
    R = 1.6
    mob = np.array([AC.mobius_point(u, 0.4, R) for u in np.linspace(0, 2 * TAU, 801)])
    k_f = round(AP.winding_unwrap(mob[:, 0] + 1j * mob[:, 1]))
    clasp = _solid_torus_clasp()
    k_c = round(AP.winding_unwrap(clasp[:, 0] + 1j * clasp[:, 1]))
    d.value("Möbius 邊界、(c) 的圓繞核心的圈數", (k_f, k_c))
    d.say("收縮 r: X → A 給 r_* i_* = id：π₁(A) 要是 π₁(X) 的「直和項」。")
    d.say("(a)(d)：π₁(X) = 0 而 π₁(A) ≠ 0；(b)(e)：π₁(A) 交換化的秩 2 > π₁(X) 的 1；(c)：圖中的圓在 X 裡繞核心淨 0 圈，i_* = 0；(f)：邊界繞核心 2 圈，i_* = ×2，r_*(2) = 1 在 ℤ 裡無解。")
    d.check_true("π₁ 的映射不可能（六題都是）", all(r[4] for r in rows))
    d.check("第二種算法：i_* 的倍數由繞數算 (f) 2、(c) 0；|Hom(−, ℤ₂)| = 2^秩 印證秩",
            (k_f, k_c, [(r[5], r[6]) for r in rows]), (2, 0, [(2 ** r[1], 2 ** r[2]) for r in rows]))

    @d.plot(size=(7.4, 3.6))
    def _(fig):
        ax = _ax3d(fig, 1, 2, 1, elev=35)
        U, V = np.meshgrid(np.linspace(0, TAU, 61), np.linspace(-0.4, 0.4, 7))
        Pm = np.array([[AC.mobius_point(u, v, R) for u, v in zip(ru, rv)] for ru, rv in zip(U, V)])
        ax.plot_surface(Pm[..., 0], Pm[..., 1], Pm[..., 2], color=PALETTE[0], alpha=0.3, linewidth=0)
        ax.plot(*mob.T, color=PALETTE[1], lw=2)
        _equal3d(ax, mob)
        ax.set_title("(f) 邊界繞 2 圈")
        ax2 = _ax3d(fig, 1, 2, 2, elev=40)
        core = np.array([[R * math.cos(t), R * math.sin(t), 0] for t in np.linspace(0, TAU, 121)])
        ax2.plot(*core.T, color="gray", ls="--")
        ax2.plot(*clasp.T, color=PALETTE[2], lw=2)
        _equal3d(ax2, clasp)
        ax2.set_title("(c) 繞過去又繞回：淨 0 圈")


@demo("1.E", "習題 1.1.17：S¹ ∨ S¹ → S¹ 有無限多個不同倫的收縮", pages="p. 39")
def ex1_1_17_retractions(d, nmax=4):
    ns = list(range(nmax + 1))
    words = d.value("r_n*(b)", [_apow(n) for n in ns])
    wb = [round(AP.winding_unwrap(AP.omega(n, S721))) for n in ns]
    wa = [round(AP.winding_integral(AP.omega(1, S721)))] * len(ns)
    d.say("r_n：第一個圓（a）上是恆等，第二個圓（b）上是 z ↦ zⁿ（基點送到基點）。r_n 限制在 a 上是恆等 ⇒ 是收縮。")
    d.say("r_n*(b) = aⁿ 兩兩不同 ⇒ r_n 兩兩不同倫（同倫的映射誘導同一個 π₁ 同態，S¹ 的 π₁ 交換，基點的問題不影響）。")
    d.check("r_n*(b) = aⁿ 互不相同", len(set(words)), len(ns))
    d.check("第二種算法：r_n∘b 的繞數 n、r_n∘a 的繞數 1（積分）", (wb, wa), (ns, [1] * len(ns)))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        for n, col in zip(ns, PALETTE):
            ax.plot(S721, AP.lift_turns(AP.omega(n, S721)), color=col, label=f"$r_{{{n}}}\\circ b$")
        ax.set_xlabel("s"); ax.set_ylabel("提升（圈）"); ax.legend()
        ax.set_title("b 圓的像繞 n 圈")


@demo("1.E", "習題 1.2.4：ℝ³ 去掉 n 條過原點的直線", pages="p. 52")
def ex1_2_4_lines(d, nmax=6, seed=4):
    ns = list(range(1, nmax + 1))
    chi = d.value("1 − χ(S² − 2n 點)", [AP.lines_complement_rank(n, "chi") for n in ns])
    gr = [AP.lines_complement_rank(n, "graph") for n in ns]
    rng = np.random.default_rng(seed)
    dirs = [_unit(rng, 3) for _ in range(nmax)]
    pts = np.array([s * v for v in dirs for s in (1, -1)])
    gaps = np.linalg.norm(pts[:, None] - pts[None], axis=-1) + 9 * np.eye(len(pts))
    d.say("ℝ³ − (n 條過原點的直線) 徑向形變收縮到 S² − 2n 點（每條直線在球面上打兩個洞），≃ 平面去 2n − 1 點 ≃ ⋁_{2n−1} S¹。")
    d.say("所以 π₁ 是秩 2n − 1 的自由群。")
    d.check("1 − χ = 2n − 1", chi, [2 * n - 1 for n in ns])
    d.check("第二種算法：2n − 1 個圓的楔和的圈秩", gr, chi)
    d.check_true(f"隨機 {nmax} 條直線在 S² 上給 2n 個相異點", gaps.min() > 1e-6)

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ax.plot(ns, chi, "o-", color=PALETTE[0])
        ax.set_xlabel("直線數 n"); ax.set_ylabel("$\\pi_1$ 的秩")
        ax.set_title("$\\mathbb{R}^3$ 去掉 n 條直線：秩 $2n - 1$")


@demo("1.E", "習題 1.2.8：兩個環面沿 S¹×{x₀} 黏起來", pages="p. 52")
def ex1_2_8_two_tori(d, kmax=5):
    gens, rels = "abc", ["abAB", "acAC"]
    ab = d.value("交換化", AP.abelianize(rels, gens))
    homs = [AP.hom_count(rels, gens, k) for k in range(2, kmax + 1)]
    cells = AC.Cells(1, 1) * AC.Cells(1, 2)
    d.value("S¹ × (S¹∨S¹) 的胞腔", str(cells))
    d.say("van Kampen：⟨a, b | [a, b]⟩ 與 ⟨a, c | [a, c]⟩ 沿共同的圓 a 融合 ⇒ ⟨a, b, c | [a, b], [a, c]⟩ ≅ ℤ × (ℤ * ℤ)。")
    d.say("空間本身是 S¹ × (S¹ ∨ S¹)：a 是 S¹ 因子，b、c 是楔和的兩個圓。")
    d.check("交換化 ℤ³", ab, (3, []))
    d.check(f"第二種算法：|Hom(G, ℤ_k)| = k³（k = 2…{kmax}）", homs, [k ** 3 for k in range(2, kmax + 1)])
    d.check("胞腔 (1, 3, 2)、χ = 0 = χ(S¹)·χ(S¹∨S¹)", (cells.c, cells.chi), ((1, 3, 2), 0))

    @d.plot(size=(5.6, 4.6))
    def _(fig):
        ax = _ax3d(fig, elev=20)
        U, V = np.meshgrid(np.linspace(0, TAU, 49), np.linspace(0, TAU, 25))
        allp = []
        for dz, col in ((0.0, PALETTE[0]), (1.2, PALETTE[1])):
            P = np.array([[AC.torus_point(u, v, 1.6, 0.6) + np.array([0, 0, dz]) for u, v in zip(ru, rv)] for ru, rv in zip(U, V)])
            ax.plot_surface(P[..., 0], P[..., 1], P[..., 2], color=col, alpha=0.3, linewidth=0)
            allp.append(P.reshape(-1, 3))
        c = np.array([[1.6 * math.cos(t), 1.6 * math.sin(t), 0.6] for t in np.linspace(0, TAU, 121)])
        ax.plot(*c.T, color="k", lw=2.5)
        _equal3d(ax, np.vstack(allp))
        ax.set_title("沿一個經度圓黏起來（黑）")


@demo("1.E", "習題 1.2.14：立方體扭四分之一黏成四元數群", pages="p. 53")
def ex1_2_14_quaternion(d):
    gens, rels, order, mats, mod = AP.PRESENTATIONS["Q8"]
    idx, _ = AP.coset_enumerate(rels, gens)
    mo = AP.matrix_group_order(mats, mod)
    cells = AC.Cells(2, 4, 3, 1)
    d.value("Todd–Coxeter 陪集數", idx)
    d.value("胞腔 (c0, c1, c2, c3)", cells.c)
    d.say("I³ 的相對面以右手四分之一扭轉黏合：胞腔 2、4、3、1（維數 0–3）。π₁ ＝ ⟨a, b | a⁴, a²b⁻², abab⁻¹⟩ ＝ 四元數群 Q₈。")
    d.say("Q₈ = {±1, ±i, ±j, ±k}：a ↦ i、b ↦ j 的 2×2 複矩陣。")
    d.check("Todd–Coxeter：階 8", idx, 8)
    d.check("第二種算法：四元數矩陣生成 8 個元素", mo, order)
    d.check("胞腔 χ = 2 − 4 + 3 − 1 = 0（閉 3 流形）", cells.chi, 0)

    @d.plot(size=(5.2, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        A, B = mats
        names = {}
        for w, nm in (("", "1"), ("aa", "-1"), ("a", "i"), ("aaa", "-i"), ("b", "j"), ("aab", "-j"), ("ab", "k"), ("aaab", "-k")):
            M = np.eye(2, dtype=complex)
            for x in w:
                M = M @ (A if x == "a" else B)
            names[nm] = M
        keys = list(names)
        T = np.zeros((8, 8), int)
        for i, x in enumerate(keys):
            for j, y in enumerate(keys):
                P = names[x] @ names[y]
                T[i, j] = next(k for k, z in enumerate(keys) if np.allclose(names[z], P))
        ax.imshow(T, cmap="tab10", vmin=0, vmax=9)
        ax.set_xticks(range(8)); ax.set_xticklabels(keys); ax.set_yticks(range(8)); ax.set_yticklabels(keys)
        ax.grid(False)
        ax.set_title("$Q_8$ 的乘法表（顏色＝乘積）")


@demo("1.E", "習題 1.2.22：三葉結的 Wirtinger 表示", pages="p. 55")
def ex1_2_22_wirtinger(d, kmax=6):
    gens, rels = AP.trefoil_wirtinger()
    ab = d.value("交換化", AP.abelianize(rels, gens))
    homs = [AP.hom_count(rels, gens, k) for k in range(2, kmax + 1)]
    d.value("關係矩陣", AP.relation_matrix(rels, gens))
    K = AP.torus_knot(2, 3, 360)
    nc = len(AP.crossings(K))
    d.say("紐結平放在桌上：每段弧 α_i 一個生成元 x_i、每個交叉一個關係 x_i x_j x_i⁻¹ = x_k。三葉結：x, y, z 與三個關係。")
    d.say("交換化後每個關係變成 x_j = x_k：所有生成元相等 ⇒ 交換化 ℤ（任何紐結都是）。")
    d.check("交換化 ℤ（Smith）", ab, (1, []))
    d.check(f"第二種算法：|Hom(G, ℤ_k)| = k（k = 2…{kmax}）", homs, list(range(2, kmax + 1)))
    d.check("弧數 ＝ 交叉數 ＝ 3（Wirtinger 生成元與關係各 3）", (len(gens), len(rels), nc), (3, 3, 3))

    @d.plot(size=(5.0, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        ax.plot(K[:, 0], K[:, 1], color=PALETTE[3], lw=2)
        for p, *_ in AP.crossings(K):
            ax.scatter(p[0], p[1], s=80, facecolors="none", edgecolors="k")
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_title("三葉結的投影：3 個交叉")


@demo("1.E", "習題 1.3.10：S¹ ∨ S¹ 的連通 2、3 葉覆疊", pages="p. 79")
def ex1_3_10_covers(d):
    c2, c3 = AP.count_covers(2), AP.count_covers(3)
    d.value("無基點 (n = 2, 3)", (c2["unpointed"], c3["unpointed"]))
    d.value("有基點 (n = 2, 3)", (c2["pointed"], c3["pointed"]))
    d.say("連通 n 葉覆疊 ↔ 可遞的置換對 (a, b) 模共軛。n = 2：3 個；n = 3：7 個（同構類，不計基點）。")
    d.check("無基點：3、7（書上的答案）", (c2["unpointed"], c3["unpointed"]), (3, 7))
    d.check("第二種算法：有基點 ＝ Hall 遞迴 3、13；無基點 ＝ 共軛軌道",
            (c2["pointed"], c3["pointed"], c2["conj_orbits"], c3["conj_orbits"]), (AP.hall_count(2), AP.hall_count(3), 3, 7))

    @d.plot(size=(7.0, 2.8))
    def _(fig):
        reps = AP.cover_representatives(2)
        pos = AP.cover_ring_layout(2)
        for i, (C, k) in enumerate(reps):
            _draw_cover(fig.add_subplot(1, 3, i + 1), pos, C.edges(), 0, f"2 葉覆疊 {i + 1}", loop_r=0.18)


@demo("1.E", "習題 1.3.12：⟨a², b², (ab)⁴⟩ 的覆疊", pages="p. 79")
def ex1_3_12_dihedral(d):
    idx, perms = AP.coset_enumerate(["aa", "bb", "abababab"], "ab")
    C = AP.Cover(perms)
    und = AC.Graph(C.n, sorted({tuple(sorted((v, C.perms[g][v]))) for g in "ab" for v in range(C.n)}))
    gens, rels, order, mats, mod = AP.PRESENTATIONS["D8"]
    d.value("葉數、deck 群", (idx, len(C.deck_group())))
    d.say("a²、b²、(ab)⁴ 生成的正規子群 ⇒ 正規覆疊，葉數 ＝ |F₂/N| = |D₈| = 8；覆疊圖是 D₈ 的 Cayley 圖。")
    d.say("每個 a² 是一個 a 二邊形、b² 是 b 二邊形；把每個二邊形看成一條邊，得到一個 8 邊形（a、b 交替）。")
    d.check("Todd–Coxeter：8 葉、正規、deck 群 8", (idx, C.is_normal(), len(C.deck_group())), (8, True, 8))
    d.check("第二種算法：二邊形合成單一 8 圈（8 條邊、連通、圈秩 1）；矩陣群 D₈ 階 8",
            (und.E, und.components(), und.circles, AP.matrix_group_order(mats, mod)), (8, 1, 1, 8))

    @d.plot(size=(5.0, 5.0))
    def _(fig):
        order_ = [0]
        for k in range(7):
            order_.append(C.perms["ab"[k % 2]][order_[-1]])
        pos = np.zeros((8, 2))
        for i, v in enumerate(order_):
            pos[v] = (math.cos(TAU * i / 8 + math.pi / 8), math.sin(TAU * i / 8 + math.pi / 8))
        _draw_cover(fig.add_subplot(), pos, C.edges(), 0, "a、b 二邊形交替的八邊形")


@demo("1.E", "習題 1.3.13：所有立方生成的子群（Burnside）", pages="p. 79")
def ex1_3_13_burnside(d):
    gens, rels, order, mats, mod = AP.PRESENTATIONS["B(2,3)"]
    idx, perms = AP.coset_enumerate(rels, gens)
    C = AP.Cover(perms)
    ab_perm = [C.perms["b"][C.perms["a"][v]] for v in range(C.n)]
    faces = d.value("aaa、bbb、ababab 面數", (AP.perm_cycles(C.perms["a"]), AP.perm_cycles(C.perms["b"]), AP.perm_cycles(ab_perm)))
    paths = C.spanning_tree()
    M = {v: _heis_matrix(w, mod) for v, w in paths.items()}
    hom = all((M[v] @ _heis_matrix(g, mod) % mod == M[C.perms[g][v]]).all() for v in range(C.n) for g in "ab")
    distinct = len({tuple(m.flatten()) for m in M.values()})
    d.say("所有立方生成的子群（正規）：F₂ 模掉它是 Burnside 群 B(2,3)，階 27 ⇒ 27 葉覆疊。")
    d.say("每個頂點黏上 aaa 三角形、bbb 三角形、ababab 六邊形：各 9 塊，χ = 27 − 54 + 27 = 0，黏出環面。")
    d.check("Todd–Coxeter：27 葉、正規", (idx, C.is_normal()), (27, True))
    d.check("面 (9, 9, 9)、χ = 27 − 54 + 27 = 0", (faces, C.n - len(C.edges()) + sum(faces)), ((9, 9, 9), 0))
    d.check("第二種算法：Heisenberg 群 mod 3 的階 27；頂點 ↦ 矩陣是 Cayley 圖的同構", (AP.matrix_group_order(mats, mod), distinct, hom),
            (27, 27, True))

    @d.plot(size=(5.4, 5.0))
    def _(fig):
        ax = fig.add_subplot()
        P = {v: (m[0, 1] + 0.28 * m[0, 2], m[1, 2] + 0.28 * m[0, 2]) for v, m in M.items()}
        for v in range(C.n):
            for g in "ab":
                u = C.perms[g][v]
                if abs(P[v][0] - P[u][0]) + abs(P[v][1] - P[u][1]) < 1.6:
                    ax.plot(*np.array([P[v], P[u]]).T, color=COL[g], lw=1)
        Q = np.array(list(P.values()))
        ax.scatter(Q[:, 0], Q[:, 1], c="k", s=12, zorder=3)
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_title("27 個頂點 ＝ Heisenberg 矩陣 (x, y, z mod 3)")


@demo("1.E", "習題 1.3.18：萬有交換覆疊＝整數格子", pages="p. 80")
def ex1_3_18_abelian_cover(d, r=2, radius=3):
    step, b0 = _lattice_step(r)
    letters = "".join(x + x.upper() for x in "abc"[:r])
    order, E, dist = AP.ball(step, b0, radius, letters)
    inner = [v for v in order if dist[v] < radius]
    degs = {len({step(v, x) for x in letters}) for v in inner}
    gens = "abc"[:r]
    comms = [x + y + x.upper() + y.upper() for x, y in itertools.combinations(gens, 2)]
    closes = all(AP.closes_inf(step, v, w) for v in inner for w in comms)
    d.value("球內頂點、內部頂點的度數", (len(order), sorted(degs)))
    d.say(f"⋁_{r} S¹ 的萬有交換覆疊對應交換子群：deck 群 ℤ^{r}，覆疊是 ℝ^{r} 裡的整數格子（每個生成元往一個座標方向走）。")
    d.say("交換子 [x, y] 在每個頂點閉合（正規、交換化）；但 xy 不閉合。")
    d.check(f"格子：每點度數 2r = {2 * r}", sorted(degs), [2 * r])
    d.check_true("第二種算法：交換子在每個內部頂點閉合；生成元的積不閉合", closes and not AP.closes_inf(step, b0, gens))

    @d.plot(size=(5.0, 5.0))
    def _(fig):
        if r == 3:
            ax = _ax3d(fig)
            for v, u, g in E:
                ax.plot(*np.array([v, u]).T, color=COL[g.lower()], lw=0.8)
            _equal3d(ax, np.array(order, float))
        else:
            ax = fig.add_subplot()
            for v, u, g in E:
                ax.plot(*np.array([v, u]).T[:2], color=COL[g.lower()], lw=1.2)
            ax.set_aspect("equal"); ax.axis("off")
        ax.set_title(f"$\\bigvee_{r} S^1$ 的萬有交換覆疊：$\\mathbb{{Z}}^{r}$")


@demo("1.E", "習題 1.3.25：(x, y) ↦ (2x, y/2) 的軌道空間", pages="p. 81")
def ex1_3_25_quotient(d, n=300, seed=6):
    rng = np.random.default_rng(seed)
    pts = rng.normal(size=(n, 2)) * 2
    moved = min(float(np.linalg.norm(_ex1325_g(p, k) - p)) for p in pts for k in (-3, -2, -1, 1, 2, 3))
    disj = True
    for p in pts:
        s = max(abs(p[0]), abs(p[1])) / 4
        box = (abs(p[0]) - s, abs(p[0]) + s, abs(p[1]) - s, abs(p[1]) + s)   # 較大的座標方向 [¾, 5/4] 倍，gᵏ 一定把它推開
        disj &= all(_boxes_disjoint(box, _box_image(box, k)) for k in (-4, -3, -2, -1, 1, 2, 3, 4))
    circ = np.exp(1j * TAU * S721)
    gc = np.array([complex(*_ex1325_g((z.real, z.imag))) for z in circ])
    w = d.value("g(單位圓) 繞 0 的圈數（展開、積分）", (round(AP.winding_unwrap(gc)), round(AP.winding_integral(gc))))
    d.value("min |gᵏ(p) − p|", moved)
    d.say("g(x, y) = (2x, y/2) 在 ℝ² − {0} 上生成 ℤ 的作用：沒有不動點，且每點有鄰域 U 使 gᵏ(U) ∩ U = ∅（k ≠ 0）⇒ 覆疊空間作用。")
    d.say("軌道空間 X（非 Hausdorff）：0 → π₁(ℝ² − 0) = ℤ → π₁(X) → ℤ → 0；g 保持繞原點的圈數（g_* = id），延伸可裂且交換 ⇒ π₁(X) ≅ ℤ × ℤ。")
    d.check_true(f"作用自由：{n} 個隨機點 gᵏ(p) ≠ p（|k| ≤ 3）", moved > 1e-3)
    d.check_true("互不重疊：每點的方盒 U 與 gᵏ(U) 不相交（|k| ≤ 4）", disj)
    d.check("第二種算法（取樣）：g(單位圓) 仍繞原點 1 圈 ⇒ g_* = id，π₁ = ℤ×ℤ", w, (1, 1))

    @d.plot(size=(5.0, 5.0))
    def _(fig):
        ax = fig.add_subplot()
        for c in (0.5, 1.0, 2.0):
            xs = np.geomspace(0.05, 8, 200)
            for sx in (1, -1):
                for sy in (1, -1):
                    ax.plot(sx * xs, sy * c / xs, color="lightgray", lw=0.8)
        p = np.array([1.0, 1.0])
        orb = np.array([_ex1325_g(p, k) for k in range(-3, 4)])
        ax.plot(orb[:, 0], orb[:, 1], "o", color=PALETTE[1], label="一個軌道")
        ax.plot(gc.real, gc.imag, color=PALETTE[0], label="g(單位圓)")
        ax.set_xlim(-4, 4); ax.set_ylim(-4, 4); ax.set_aspect("equal"); ax.legend(loc="upper left")
        ax.set_title("軌道沿雙曲線 xy = 常數")


@demo("1.E", "習題 1.3.33：環面紐結群中 K 的秩", pages="p. 82")
def ex1_3_33_kernel(d, m=4, n=6):
    def rank_pair(mm, nn):
        dd = math.gcd(mm, nn)
        a, b = mm // dd, nn // dd
        G = AC.Graph(a + b, [(i, a + j) for i in range(a) for j in range(b) for _ in range(dd)])
        return dd * a * b - a - b + 1, G.E - len(G.spanning_tree("bfs")), G.circles, G
    f, t, c, G = rank_pair(m, n)
    dd = math.gcd(m, n)
    d.value("(d, m', n')", (dd, m // dd, n // dd))
    d.value("公式、商圖 E − 樹邊、圈秩", (f, t, c))
    more = [(mm, nn, *rank_pair(mm, nn)[:3]) for mm, nn in ((2, 3), (3, 3), (2, 4), (6, 9), (4, 4))]
    d.say("例 1.44：G_{m,n} 作用在樹 T_{m,n} 上，K 自由地作用，T_{m,n}/K 是圖：m' = m/d 個 a 型頂點、n' = n/d 個 b 型，每對之間 d 條邊。")
    d.say("K = π₁(T_{m,n}/K) 是自由群，秩 E − V + 1 = dm'n' − m' − n' + 1。")
    d.check(f"公式 dm'n' − m' − n' + 1 = {f}", f, dd * (m // dd) * (n // dd) - m // dd - n // dd + 1)
    d.check("第二種算法：商圖的 E − (BFS 樹邊) ＝ 圈秩 ＝ 公式（另 5 組 (m, n)）", [(x[2], x[3], x[4]) for x in more] + [(f, t, c)],
            [(x[2],) * 3 for x in more] + [(f,) * 3])

    @d.plot(size=(5.0, 4.4))
    def _(fig):
        a, b = m // dd, n // dd
        pos = [(i - (a - 1) / 2, 1) for i in range(a)] + [(j - (b - 1) / 2, -1) for j in range(b)]
        _draw_cover(fig.add_subplot(), pos, [(u, v, "c") for u, v in G.edges], None, f"$T_{{{m},{n}}}/K$：每對 {dd} 條邊")


@demo("1.E", "習題 1.A.3：圖的 π₁ 秩 ＝ 1 − χ", pages="p. 86")
def ex1_A_3_rank(d):
    graphs = {"θ 圖": AC.THETA, "K4": AC.K4, "五邊形加對角線": AC.PENTA, "立方體": AP.cube_graph(), "K33": _k33()}
    rows = {nm: (1 - G.chi, G.E - len(G.spanning_tree("kruskal"))) for nm, G in graphs.items()}
    d.value("(1 − χ, 非樹邊)", rows)
    covs = [(C.n, len(C.schreier_basis()), 1 - (C.n - len(C.edges()))) for C in AP.BOOK_COVERS.values()]
    d.say("樹的 χ = 1（逐片拔掉葉子）。連通圖 X 壓掉極大樹 T：X ≃ X/T = ⋁ S¹，圓的個數 ＝ 非樹邊數 = E − (V − 1) = 1 − χ。")
    d.check("1 − χ ＝ Kruskal 樹以外的邊數", [r[0] for r in rows.values()], [r[1] for r in rows.values()])
    d.check("第二種算法：覆疊圖 (1)–(9) 的 Schreier 基長度 ＝ 1 − χ", [c[1] for c in covs], [c[2] for c in covs])
    d.check("K_{3,3}：1 − χ = 1 − (6 − 9) = 4", rows["K33"][0], 4)

    @d.plot(size=(5.0, 4.0))
    def _(fig):
        ax = fig.add_subplot()
        G = graphs["K33"]
        tr = set(G.spanning_tree("kruskal"))
        for i, (a, b) in enumerate(G.edges):
            ax.plot(*G.pos[[a, b]].T, color=PALETTE[2] if i in tr else PALETTE[1], lw=3 if i in tr else 1.2, ls="-" if i in tr else "--")
        ax.scatter(*G.pos.T, c="k", zorder=3)
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_title("$K_{3,3}$：極大樹（綠）以外 4 條邊")


@demo("1.E", "習題 1.A.8：F₂ 指數 n 的子群有限多個", pages="p. 86")
def ex1_A_8_subgroups(d, n=4, brute=3):
    hall = d.value("Hall 遞迴 a_1…a_n", [AP.hall_count(k) for k in range(1, n + 1)])
    br = d.value("暴力（有基點連通覆疊）", [AP.count_covers(k)["pointed"] for k in range(1, brute + 1)])
    d.say("指數 n 的子群 ↔ 有基點的連通 n 葉覆疊 ↔ 一對置換 (a, b) ∈ Σ_n²（可遞、模掉固定基點的共軛）：最多 (n!)² 個 ⇒ 有限多個。")
    d.say("Hall 遞迴 a_n = n(n!)^{r−1} − Σ_{k<n} ((n−k)!)^{r−1} a_k（r = 2）。")
    if n >= 4:
        d.check("F₂ 指數 1–4：1、3、13、71", hall[:4], [1, 3, 13, 71])
    d.check(f"第二種算法：暴力列舉（n ≤ {brute}）＝ Hall", br, hall[:brute])
    d.check_true("上界 a_n ≤ (n!)²", all(h <= math.factorial(k) ** 2 for k, h in enumerate(hall, 1)))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ks = range(1, 8)
        ax.semilogy(ks, [AP.hall_count(k) for k in ks], "o-", color=PALETTE[0], label="$a_n$（Hall）")
        ax.semilogy(ks, [math.factorial(k) ** 2 for k in ks], "--", color="gray", label="$(n!)^2$")
        ax.set_xlabel("指數 n"); ax.legend()
        ax.set_title("$F_2$ 的指數 n 子群個數")


@demo("1.E", "習題 1.B.5：BS(1,2) 的萬有覆疊 T × ℝ", pages="p. 96")
def ex1_B_5_bs(d, K=8):
    up, down = _bs_neighbor_cosets(K)
    deg = d.value("Bass–Serre 樹的度數", AP.graph_of_groups_degree([1, 2]))
    d.value("鄰居陪集（b⁻¹ 方向、b 方向）", (down, up))
    cyl = AP.cover_chi(1, 0)
    d.say("頂點 ℤ（圓 S¹）、一條邊 ℤ × I（圓柱）兩端黏上 ×1 與 ×2：π₁ = ⟨a, b | bab⁻¹a⁻²⟩。")
    d.say("萬有覆疊 ＝ T × ℝ，T 是每點度數 3 的樹（一條往 b⁻¹、兩條往 b），ℝ 是 a 方向。")
    d.check("樹的度數 3 = 1 + 2", deg, 3)
    d.check("第二種算法：仿射表示裡數 a^k b^{±1}⟨a⟩ 的相異陪集（|k| ≤ K）＝ 1 + 2", up + down, deg)
    d.check("關係 bab⁻¹ = a²（仿射）、圓柱的 χ = 0", (AP.bs_affine("baB") == AP.bs_affine("aa"), cyl), (True, 0))

    @d.plot(size=(5.6, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        _bs_tree_plot(ax)
        ax.set_title("樹 T：每點往上 2 條、往下 1 條")


@demo("1.E", "習題 1.B.6：ℤ →×2 ℤ →×2 … 的直極限", pages="p. 96")
def ex1_B_6_dyadic(d, k=6, N=2):
    compat = all(Fraction(2 * n, 2 ** (j + 1)) == Fraction(n, 2 ** j) for j in range(k) for n in range(-20, 21))
    S = _dyadic_images(k, N)
    D = {Fraction(p, 2 ** k) for p in range(-N * 2 ** k, N * 2 ** k + 1)}
    dens = {x.denominator for x in S}
    F = _factorial_images(k)
    recip = all(Fraction(1, m) in F for m in range(1, k + 2))
    d.value("像的個數、分母", (len(S), sorted(dens)))
    d.say("第 j 個 ℤ 的 n ↦ n/2^j 與 ×2 相容：直極限 ＝ 這些像的聯集 ＝ ℤ[½]（二進分數）。對應的 K(G,1) 是無限多個圓柱接起來的映射望遠鏡。")
    d.say("若改成 ℤ →×2 ℤ →×3 ℤ →×4 …（n ↦ n/(j+1)!），每個 1/m 都會出現 ⇒ 直極限 ℚ。")
    d.check_true("相容：φ_{j+1}(2n) = φ_j(n)", compat)
    d.check("第二種算法：j ≤ k 的像的聯集 ＝ 分母 2^k 的分數（閉包）", (S == D, max(dens)), (True, 2 ** k))
    d.check_true("1/3 不是二進分數；階乘版本含 1/1…1/(k+1)", Fraction(1, 3) not in S and recip)

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        for j in range(5):
            xs = [float(Fraction(n, 2 ** j)) for n in range(-2 ** j, 2 ** j + 1)]
            ax.plot(xs, [j] * len(xs), "|", ms=12, color=PALETTE[j])
        ax.set_xlabel("ℚ 裡的位置"); ax.set_ylabel("第 j 個 ℤ"); ax.set_yticks(range(5))
        ax.set_title("$n\\mapsto n/2^j$：每一層更密")
