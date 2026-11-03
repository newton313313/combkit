# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/demos/app.py 複製；請改 hatcher_at 那份再同步。
"""
app.py —— 附錄（Appendix：Topology of Cell Complexes … Combinatorial Descriptions，書 pp. 519–539）的演示（20 個）

（相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\ 為基準：數學模組 codes\\utils\\at_appendix.py（AApp），另用 codes\\utils\\at_cells.py（AC）、
  codes\\utils\\at_homology.py（AH）、codes\\utils\\at_cohomology_x.py（ACx）；演示表 notes\\plan_app.md §10，數字 §6；
  習題題意對照 ref\\ai\\app_reader.md Exercises 的 X 行。）
附錄在 book_toc.py 是第 9 章 "App"：core.CHAPTERS 的 9 ↔ 本模組 app（core.modname／chapter_of），REGISTRY 的鍵是 "app.dowker_points"。

App.1（3）line_compact_cells、earring_vs_wedge、epsilon_neighborhood
App.2（2）dowker_points、product_cells
App.3（3）dyadic_complement、cone_embedding、manifold_embedding
App.4（1）telescope_domination
App.5（3）finite_mapping_spaces、exponential_law、sup_metric_boxes
App.6（2）strom_counterexample、cylinder_retraction
App.7（2）rotation_triangle、barycentric_counts
App.8（2）product_simplicial_sets、eilenberg_zilber
App.X（2）ex_app_1（附錄習題 1）、ex_app_3（附錄習題 3）；附錄習題 2、4、5 是證明題，解答見導讀

本檔自己寫、AApp 沒有的小算法（之後可收進 AApp）：
  _line_cells_own（ℝ 的 [a, b] 碰到的胞腔：直接的不等式）、_closure_counts（碰到的胞腔的閉包＝最小子複形）、
  _dowker_own（p. 524 的 t_j、k、t_k 用 ⌊·⌋ + 1 直接算）、_cells_pairs（胞腔對的列舉）、_meets_circle_own、_dyadic_own（二進方塊：自己的精確判定、由下而上）、
  _circle_inverse（CA.9 嵌入的反函數：取離 −1 最遠的座標）、_hasse_levels（有限空間的 Hasse 圖層）、_osc_own（PA.13 盒子裡的振幅，細格取樣）、
  _ray_bisect（映射柱徑向收縮的射線二分法）、_orderings_ok（旋轉三角形的頂點順序窮舉）、_chain_counts（Δⁿ 重心細分：Σ_m C(n+1, m)·Surj(m, j+1)）、
  _strict_chains_brute（[p]×[q] 的嚴格鏈：組合窮舉）、_lift_chain（ℤ_n 覆疊提升的胞腔鏈複形：∂ 交替為 t − 1 與 1 + t + … + t^{n−1}）、
  _random_2complex、_union_find（附錄習題 3：隨機 2 維胞腔複形、並查集數分支）、_gtext（群的文字 ℤ⊕ℤ₃）。
"""
import itertools
import math
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from matplotlib.patches import Circle, Polygon, Rectangle

from .core import PALETTE, demo, load

AApp = load("at_appendix")
AC = load("at_cells")
AH = load("at_homology")
ACx = load("at_cohomology_x")

SECTIONS = [
    ("App.1", "Topology of Cell Complexes（pp. 519–523）"),
    ("App.2", "Products of CW Complexes（pp. 523–525）"),
    ("App.3", "Euclidean Neighborhood Retracts（pp. 525–528）"),
    ("App.4", "Spaces Dominated by CW Complexes（pp. 528–529）"),
    ("App.5", "The Compact-Open Topology（pp. 529–532）"),
    ("App.6", "The Homotopy Extension Property（pp. 533–534）"),
    ("App.7", "Simplicial CW Structures（pp. 534–536）"),
    ("App.8", "Combinatorial Descriptions（pp. 536–539）"),
    ("App.X", "Exercises（p. 529，附錄習題 1–5；習題 2、4、5 是證明題，解答見導讀）"),
]

TAU = 2 * math.pi


# ---------------------------------------------------------------- 小工具
def _F(x) -> Fr:
    """浮點數用十進位字串轉 Fraction（Fr(str(-2.5)) = −5/2；Fr(0.3) 會是二進位的精確值）。"""
    return x if isinstance(x, Fr) else Fr(str(x))


def _fs(xs) -> tuple:
    return tuple(str(Fr(x)) for x in xs)


_SUP = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
_SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


def _gtext(G) -> str:
    """群 (rank, torsion) → "ℤ²⊕ℤ₃"（報告用）。"""
    r, tor = G
    parts = ([] if r == 0 else ["ℤ" if r == 1 else "ℤ" + str(r).translate(_SUP)]) + ["ℤ" + str(t).translate(_SUB) for t in tor]
    return "⊕".join(parts) or "0"


def _square(ax, pad=0.08):
    ax.set_aspect("equal")
    ax.margins(pad)


# ================================================================ App.1 胞腔複形的拓樸
def _line_cells_own(a: Fr, b: Fr):
    """ℝ 的 [a, b] 碰到的胞腔（直接的不等式）：0 胞腔 n ∈ [a, b]；1 胞腔 (n, n+1) 與 [a, b] 相交 ⟺ n < b 且 n + 1 > a。"""
    zeros = list(range(math.ceil(a), math.floor(b) + 1))
    ones = [n for n in range(math.floor(a) - 1, math.ceil(b) + 1) if n < b and n + 1 > a]
    return zeros, ones


def _closure_counts(zeros, ones) -> tuple:
    """碰到的胞腔的閉包（＝包住 [a, b] 的最小子複形）的 (c0, c1)。"""
    verts = set(zeros) | {v for n in ones for v in (n, n + 1)}
    return len(verts), len(ones)


@demo("App.1", "ℝ 的緊緻集 [a, b] 只碰到有限個胞腔（PA.1）", pages="pp. 519–521")
def line_compact_cells(d, a=-2.5, b=3.2):
    A, B = _F(a), _F(b)
    z, o = AApp.line_cells_met(A, B)
    z, o = list(z), list(o)
    d.value("碰到的 0 胞腔", z)
    d.value("碰到的 1 胞腔 (n, n+1) 的左端 n", o)
    n01 = d.value("0 胞腔、1 胞腔個數", (len(z), len(o)))
    sub = d.value("最小子複形的胞腔 (c0, c1)", tuple(AApp.line_subcomplex(A, B)))
    d.say("ℝ 的 CW 結構：0 胞腔＝整數、1 胞腔＝開區間 (n, n+1)；拓樸是弱拓樸（每個閉胞腔上連續就連續）")
    d.say(f"緊緻集 [{a}, {b}] 碰到 {n01[0]} 個 0 胞腔、{n01[1]} 個 1 胞腔，共 {sum(n01)} 個——有限（PA.1）")
    d.say("PA.1 的證明：每個碰到的胞腔取一點，這個點集的每個子集都閉 ⇒ 離散又緊緻 ⇒ 有限")
    d.say(f"這些胞腔的閉包是最小子複形，胞腔數 (c0, c1) = {sub}（每個閉胞腔只碰到有限個胞腔：closure-finite）")
    samp = AApp.line_cells_sampled(A, B)
    d.check_true("公式（line_cells_met）＝取樣（line_cells_sampled，步長 1/64）", (z, o) == (list(samp[0]), list(samp[1])))
    own = _line_cells_own(A, B)
    d.check_true("第二種算法：直接不等式 n ∈ [a, b]、n < b 且 n + 1 > a", (z, o) == own)
    d.check("最小子複形＝碰到的胞腔的閉包（自己數頂點與邊）", sub, _closure_counts(*own))

    @d.plot(size=(7.2, 2.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        lo, hi = math.floor(A) - 2, math.ceil(B) + 2
        for n in range(lo, hi):
            ax.plot([n, n + 1], [0, 0], color=PALETTE[1] if n in o else "0.75", lw=4 if n in o else 2, zorder=1)
        for n in range(lo, hi + 1):
            ax.plot(n, 0, "o", color=PALETTE[0] if n in z else "0.6", ms=8 if n in z else 5, zorder=2)
        ax.plot([float(A), float(B)], [0.25, 0.25], color=PALETTE[2], lw=6, solid_capstyle="butt")
        ax.text(float(A + B) / 2, 0.42, f"[{a}, {b}]", ha="center", fontsize=9, color=PALETTE[2])
        ax.set_ylim(-0.5, 0.7)
        ax.set_yticks([])
        ax.set_title(f"藍＝碰到的 0 胞腔（{n01[0]}）、紅＝碰到的 1 胞腔（{n01[1]}）；最小子複形 (c0, c1) = {sub}", fontsize=9)


@demo("App.1", "耳環與楔和：同樣的圓、不同的拓樸（耳環是書外的例子）", pages="pp. 519–521")
def earring_vs_wedge(d, n=6, rho=0.5):
    ks = range(1, n + 1)
    dist = d.value("耳環：p_k 到楔點的距離", [str(AApp.earring_dist(k)) for k in ks])
    R = _F(rho)
    k0 = d.value(f"半徑 {R} 的球整個包住 C_k 的最小 k", AApp.earring_swallowed(R))
    pre = d.value("楔和：{p_k} 在每個 Φ_k 下的原像點數", tuple(AApp.wedge_preimages(n)))
    d.say("耳環（書外）：圓 C_k 的圓心 (1/k, 0)、半徑 1/k，都過原點；p_k = (2/k, 0) 是 C_k 上離原點最遠的點")
    d.say(f"p_k → 原點：距離 {', '.join(dist)} …；半徑 {R} 的球從 k = {k0} 起整個包住 C_k ⇒ 只剩有限個圓在球外 ⇒ 耳環緊緻，但不是 CW 拓樸")
    d.say(f"楔和 ⋁S¹（CW 拓樸）：{{p_k}} 在每個特徵映射 Φ_k 下的原像只有 {set(pre)} 個點 ⇒ 每個閉胞腔裡都閉 ⇒ 整個集合閉而且離散")
    d.say("所以楔和裡 {p_k} 是無限離散閉集 ⇒ 楔和不緊緻；同樣的圓，換了拓樸就不同")
    d.check("精確距離 2/k（Fraction）", dist, [str(Fr(2, k)) for k in ks])
    d.check("第二種算法：|p_k| 的向量長（浮點）", [float(np.linalg.norm(np.array(AApp.earring_point(k), dtype=float))) for k in ks],
            [2 / k for k in ks], tol=1e-12)
    d.check_true(f"最小 k：2/k < {R} ≤ 2/(k − 1)（直接不等式）", Fr(2, k0) < R <= Fr(2, k0 - 1) and k0 == math.floor(2 / R) + 1)
    d.check("楔和：每個 Φ_k⁻¹({p_j}) 只有 C_k 上的一點（原像點數全是 1）", pre, (1,) * n)

    @d.plot(size=(7.2, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        for k in ks:
            ax.add_patch(Circle((1 / k, 0), 1 / k, fill=False, color=PALETTE[(k - 1) % 10], lw=1.2))
            ax.plot(2 / k, 0, "o", color=PALETTE[(k - 1) % 10], ms=4)
        ax.add_patch(Circle((0, 0), float(R), fill=False, ls="--", color="k", lw=0.8))
        ax.plot(0, 0, "k*", ms=8)
        ax.set_xlim(-0.6, 2.2)
        ax.set_ylim(-1.1, 1.1)
        _square(ax)
        ax.set_title(f"耳環：p_k → 楔點；虛線＝半徑 {R} 的球（k ≥ {k0} 的圓在裡面）", fontsize=8)
        ax = fig.add_subplot(1, 2, 2)
        for k in ks:
            th = TAU * (k - 1) / n
            c = 0.5 * np.array([math.cos(th), math.sin(th)])
            ax.add_patch(Circle(c, 0.5, fill=False, color=PALETTE[(k - 1) % 10], lw=1.2))
            ax.plot(*(2 * c), "o", color=PALETTE[(k - 1) % 10], ms=4)
        ax.plot(0, 0, "k*", ms=8)
        ax.set_xlim(-1.2, 1.2)
        ax.set_ylim(-1.2, 1.2)
        _square(ax)
        ax.set_title("楔和：每個花瓣上一個 p_k，閉而且離散", fontsize=8)


@demo("App.1", "圓盤上的 N_ε(A)：歸納定義＝領口公式（PA.3–PA.5）", pages="pp. 521–523")
def epsilon_neighborhood(d, eps=(0.2, 0.25), n=41):
    X = AApp.DiskCW((0.0, math.pi))
    pts = AApp.grid_points(n)
    A, B, AB = dict(arcs=[0]), dict(arcs=[1]), dict(zeros=[0, 1])
    inA = [X.in_N(q, A, eps) for q in pts]
    inB = [X.in_N(q, B, eps) for q in pts]
    inAB = [X.in_N(q, AB, eps) for q in pts]
    d.value("格點數", len(pts))
    cnt = d.value("N(上弧)、N(下弧)、N(兩個 0 胞腔) 裡的格點數", (sum(inA), sum(inB), sum(inAB)))
    ext = math.degrees(eps[0] * X.arc_len(0) / 2)
    rng = d.value("上弧的 N_ε：角度範圍（度）", (round(-ext), round(180 + ext)))
    d.say("D² 的胞腔：∂D² 上兩個 0 胞腔（角度 0、π）、兩個 1 胞腔（上弧、下弧）、一個 2 胞腔")
    d.say("歸納定義（p. 522）：N⁰ = A ∩ X⁰；Φ⁻¹(N^{n+1}) = 開胞腔裡的 ε-鄰域 ∪ (1 − ε, 1] × Φ⁻¹(Nⁿ)")
    d.say(f"A = 上弧、ε = {eps}：先在邊界上往兩端各長 ε₁·弧長/2（角度 {rng[0]}° 到 {rng[1]}°），再往裡長一圈深 ε₂ 的領口")
    d.say(f"{len(pts)} 個格點裡：N(上弧) {cnt[0]} 個、N(下弧) {cnt[1]} 個、N(兩個 0 胞腔) {cnt[2]} 個")
    d.say("PA.5：N(A) ∩ N(B) = N(A ∩ B) ⇒ Mayer–Vietoris、van Kampen 可以直接用子複形；PA.4：N_ε(A) 形變收縮到 A")
    d.check_true("歸納定義（in_N）＝領口公式（collar_formula），上弧與下弧、全部格點",
                 all(inA[i] == X.collar_formula(q, [0], eps) and inB[i] == X.collar_formula(q, [1], eps) for i, q in enumerate(pts)))
    d.check_true("第二種算法（PA.5）：N(A) ∩ N(B) = N(A ∩ B)（A ∩ B = 兩個 0 胞腔）",
                 all((inA[i] and inB[i]) == inAB[i] for i in range(len(pts))))
    C = dict(points=[(0.0, 0.0)])
    apart = not any(X.in_N(q, C, (eps[0], 0.45)) and X.in_N(q, B, (eps[0], 0.45)) for q in pts)
    touch = any(X.in_N(q, C, (eps[0], 0.6)) and X.in_N(q, B, (eps[0], 0.6)) for q in pts)
    d.check_true("PA.3：圓心與下弧距離 1，ε₂ = 0.45 時兩個 N_ε 分開、ε₂ = 0.6 時碰在一起", apart and touch)
    x0, e4 = dict(zeros=[0]), (0.3, 0.3)
    Nx = [q for q in pts if X.in_N(q, x0, e4)]
    ok = bool(Nx)
    for q in Nx:
        ok &= all(X.in_N(AApp.pa4_retract(q, t, e4), x0, e4) or np.allclose(AApp.pa4_retract(q, t, e4), [1, 0])
                  for t in np.linspace(0, 1, 9))
        ok &= bool(np.allclose(AApp.pa4_retract(q, 1.0, e4), [1, 0]))
    d.check_true(f"PA.4：0 胞腔 x 的 N_ε(x)（{len(Nx)} 個格點）在收縮途中不離開 N_ε(x)，t = 1 時到 x", ok)

    @d.plot(size=(5.6, 4.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        P = np.array(pts)
        col = ["#9467bd" if inA[i] and inB[i] else PALETTE[0] if inA[i] else PALETTE[1] if inB[i] else "0.85" for i in range(len(pts))]
        ax.scatter(P[:, 0], P[:, 1], c=col, s=7)
        th = np.linspace(0, TAU, 200)
        ax.plot(np.cos(th), np.sin(th), "k", lw=0.8)
        ax.plot([1, -1], [0, 0], "ko", ms=5)
        _square(ax)
        ax.set_title(f"藍＝N(上弧)、紅＝N(下弧)、紫＝交集＝N(兩個 0 胞腔)；ε = {eps}", fontsize=9)


# ================================================================ App.2 CW 複形的積
def _b_sq(j):
    return Fr(1, j * j)


def _a_sum3(t):
    return Fr(1, t(1) + t(2) + t(3))


def _dowker_own(a, b):
    """p. 524 的造法，用 ⌊·⌋ + 1 直接算：t_j = 最小的整數 > max(j, 1/b_j)、k = 最小的整數 > 1/a_t。"""
    t = lambda j: math.floor(max(Fr(j), 1 / b(j))) + 1          # noqa: E731
    at = a(t)
    k = math.floor(1 / at) + 1
    return t, at, k, t(k)


@demo("App.2", "Dowker 的例子：積拓樸下楔點是 P 的極限點", pages="p. 524")
def dowker_points(d, J=5):
    W = AApp.dowker_witness(_a_sum3, _b_sq, J)
    tv = d.value("t_1..t_J（b_j = 1/j²）", tuple(W["t"]))
    at = d.value("a_t = 1/(t_1 + t_2 + t_3)", str(W["a_t"]))
    kk = d.value("k、t_k", (W["k"], W["t_k"]))
    pt = d.value("點 (1/t_k, 1/t_k)", _fs(W["point"]))
    d.say("X = ⋁_s I_s（每個序列 s：ℕ → ℕ 一個區間，不可數個）、Y = ⋁_j I_j；P = {(1/s_j, 1/s_j) ∈ I_s × I_j}")
    d.say("每個閉胞腔 I_s × I_j 只含 P 的一點 ⇒ P 在 X × Y 的 CW 拓樸下閉；但在積拓樸下楔點 (x₀, y₀) 是 P 的極限點")
    d.say(f"給鄰域 U = ⋁[0, a_s)、V = ⋁[0, b_j)，b_j = 1/j²：取 t_j > max(j, 1/b_j) ⇒ t = {tv}，a_t = {at}")
    d.say(f"再取 k > 1/a_t ⇒ k = {kk[0]}、t_k = {kk[1]}：點 {pt} 同時在 U、V 裡——不管鄰域多小都有 P 的點")
    others = [(lambda t: Fr(1, t(1)), lambda j: Fr(1, 2 ** j)), (lambda t: Fr(1, 1000), lambda j: Fr(1, 3)),
              (lambda t: Fr(1, t(5) * t(2)), lambda j: Fr(1, j ** 3 + 7))]
    ok = W["in_U"] and W["in_V"]
    for a, b in others:
        w = AApp.dowker_witness(a, b, J)
        ok &= w["in_U"] and w["in_V"] and w["k"] > 1 / w["a_t"]
    d.check_true("p. 524 的造法（dowker_witness）：點落在 U × V 裡（本例與另外三組 a、b）", ok)
    t, at2, k, tk = _dowker_own(_a_sum3, _b_sq)
    d.check_true("第二種算法：直接不等式算 t_j、k、t_k，且 1/t_k < a_t、1/t_k < b_k",
                 (tuple(t(j) for j in range(1, J + 1)), at2, k, tk) == (tv, W["a_t"], kk[0], kk[1])
                 and Fr(1, tk) < at2 and Fr(1, tk) < _b_sq(k))
    seqs = [lambda j: j, lambda j: 2 * j, lambda j: j * j + 1]
    d.check_true("每個閉胞腔 I_s × I_j 恰含 P 的一點（dowker_cell_count，三個序列）", set(AApp.dowker_cell_count(seqs)) == {1})
    P = [(si, j, Fr(1, s(j))) for si, s in enumerate(seqs) for j in range(1, 7)]
    d.check_true("第二種算法：自己列出 P 的點、按格 (s, j) 計數，每格一點", set(Counter((si, j) for si, j, _ in P).values()) == {1})

    @d.plot(size=(6.4, 3.8))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        js = np.arange(1, kk[0] + 1)
        ax.semilogy(js, [float(_b_sq(j)) for j in js], "o-", color=PALETTE[0], ms=3, label="$b_j=1/j^2$（V 的半徑）")
        ax.semilogy(js, [1 / t(j) for j in js], "s-", color=PALETTE[2], ms=3, label="$1/t_j$")
        ax.axhline(float(W["a_t"]), color=PALETTE[1], ls="--", lw=1, label="$a_t$（U 在 $I_t$ 上的半徑）")
        ax.plot(kk[0], 1 / kk[1], "*", color=PALETTE[1], ms=12, label=f"$1/t_k$，k = {kk[0]}")
        ax.set_xlabel("j")
        ax.legend(fontsize=7)
        ax.set_title("1/t_k 同時小於 a_t 與 b_k ⇒ (1/t_k, 1/t_k) ∈ U × V", fontsize=9)


def _cells_pairs(X, Y) -> tuple:
    """胞腔對的列舉：X 的 i 胞腔 × Y 的 j 胞腔 = (i + j) 胞腔。"""
    dx = [i for i, c in enumerate(X.c) for _ in range(c)]
    dy = [j for j, c in enumerate(Y.c) for _ in range(c)]
    cnt = Counter(i + j for i, j in itertools.product(dx, dy))
    return tuple(cnt.get(n, 0) for n in range(len(X.c) + len(Y.c) - 1))


@demo("App.2", "CW 複形的積：胞腔是胞腔對、χ 相乘（TA.6 的拓樸條件另列）", pages="pp. 523–525")
def product_cells(d):
    ex = [("S¹", AC.sphere(1), "S¹", AC.sphere(1)), ("ℝP²", AC.rp(2), "S¹", AC.sphere(1)),
          ("S²", AC.sphere(2), "S²", AC.sphere(2)), ("ℝP²", AC.rp(2), "ℝP²", AC.rp(2))]
    prods = {f"{a}×{b}": (X * Y) for a, X, b, Y in ex}
    for name, Z in prods.items():
        d.value(f"{name} 的胞腔", tuple(Z.c))
    ta6 = d.value("TA.6 的例子：(X×Y)_c = X×Y？", [(r[0], r[1], r[2]) for r in AApp.TA6_EXAMPLES])
    d.say("X × Y 的胞腔＝胞腔對 e^i × e^j（維數 i + j），特徵映射 Φ × Ψ：Dⁱ × Dʲ ≅ D^{i+j}")
    d.say("胞腔永遠對；拓樸要用緊緻生成的 (X × Y)_c，TA.6：X 或 Y 局部緊緻、或兩邊都只有可數個胞腔時 (X × Y)_c = X × Y")
    d.say("TA.6 的例子：" + "；".join(f"{x}×{y}：{'是' if v else '否'}" for x, y, v in ta6))
    d.check_true("AC.Cells 的乘法＝胞腔對的列舉（四例）",
                 all(tuple(prods[f"{a}×{b}"].c) == _cells_pairs(X, Y) for a, X, b, Y in ex))
    d.check("第二種算法：χ(X × Y) = χ(X)·χ(Y)", [prods[f"{a}×{b}"].chi for a, X, b, Y in ex], [X.chi * Y.chi for a, X, b, Y in ex])
    d.check("TA.6：只有 Dowker 的例子（不可數個胞腔、都不局部緊緻）不相等", [v for _, _, v in ta6], [True, True, True, False])

    @d.plot(size=(6.4, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        w = 0.2
        for k, (name, Z) in enumerate(prods.items()):
            c = list(Z.c)
            ax.bar(np.arange(len(c)) + (k - 1.5) * w, c, w, color=PALETTE[k], label=f"{name}（χ = {Z.chi}）")
        ax.set_xlabel("維數")
        ax.set_ylabel("胞腔數")
        ax.legend(fontsize=7)
        ax.set_title("積的胞腔數＝兩邊胞腔數的卷積", fontsize=9)


# ================================================================ App.3 ENR
def _meets_circle_own(x0: Fr, y0: Fr, h: Fr) -> bool:
    """閉方塊 [x0, x0+h] × [y0, y0+h] 碰單位圓 ⟺ 最近點距離² ≤ 1 ≤ 最遠角距離²（精確）。"""
    def near(lo):
        return Fr(0) if lo <= 0 <= lo + h else min(abs(lo), abs(lo + h))

    far = max(abs(x0), abs(x0 + h)) ** 2 + max(abs(y0), abs(y0 + h)) ** 2
    return near(x0) ** 2 + near(y0) ** 2 <= 1 <= far


def _dyadic_own(levels: int, R: int) -> dict:
    """自己的由下而上：第 k 層每個邊長 1/2^k 的方塊，留下「不碰 K、而父方塊碰 K（第 0 層：沒有父方塊）」的。"""
    out = {}
    for k in range(levels + 1):
        h = Fr(1, 2 ** k)
        m = 2 * R * 2 ** k
        keep = []
        for i in range(m):
            for j in range(m):
                x0, y0 = -R + i * h, -R + j * h
                if _meets_circle_own(x0, y0, h):
                    continue
                if k > 0:
                    px, py = -R + (i // 2) * 2 * h, -R + (j // 2) * 2 * h
                    if not _meets_circle_own(px, py, 2 * h):
                        continue
                keep.append((x0, y0))
        out[k] = keep
    return out


@demo("App.3", "ℝ² − K 的二進方塊（TA.7；K = 單位圓）：每層個數與面積", pages="pp. 525–528")
def dyadic_complement(d, levels=3, R=2):
    td = AApp.dyadic_cells(levels, R)
    bu = AApp.dyadic_cells_bottom_up(levels, R)
    cnt = d.value("每層方塊數 k = 0..levels", tuple(len(td[k]) for k in range(levels + 1)))
    areas = [sum(len(td[j]) * Fr(1, 4 ** j) for j in range(k + 1)) for k in range(levels + 1)]
    d.value("累計面積", [str(a) for a in areas])
    d.say(f"TA.7 的證明：方框 [−{R}, {R}]² 裡，K = 單位圓；第 k 層切成邊長 1/2^k 的方塊，留下不碰 K、又不在更早方塊裡的")
    d.say(f"每層個數 {cnt}；越靠近 K 方塊越小，這些方塊組成 ℝ² − K（方框內）的 CW 結構 ⇒ 開集是 CW 複形")
    d.say(f"累計面積 {', '.join(str(a) for a in areas)} → {(2 * R) ** 2}（K 的面積為 0）")
    d.check_true("由上而下（dyadic_cells）＝由下而上（dyadic_cells_bottom_up），每層同一組方塊",
                 all(sorted(td[k]) == sorted(bu[k]) for k in range(levels + 1)))
    own = _dyadic_own(levels, R)
    d.check("第二種算法：自己的精確碰圓判定，每層個數", tuple(len(own[k]) for k in range(levels + 1)), cnt)
    d.check("小挑戰：方框 [−3, 3]² 第 0 層的方塊數（自己的判定＝AApp）", len(_dyadic_own(0, 3)[0]), len(AApp.dyadic_cells(0, 3)[0]))
    d.check_true(f"累計面積遞增而且 < (2R)² = {(2 * R) ** 2}", all(a < b for a, b in zip(areas, areas[1:])) and areas[-1] < (2 * R) ** 2)

    @d.plot(size=(5.0, 5.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for k in range(levels + 1):
            h = 1 / 2 ** k
            for x0, y0 in td[k]:
                ax.add_patch(Rectangle((float(x0), float(y0)), h, h, fc=PALETTE[k % 10], ec="w", lw=0.4, alpha=0.75))
        th = np.linspace(0, TAU, 300)
        ax.plot(np.cos(th), np.sin(th), "k", lw=1.2)
        ax.set_xlim(-R, R)
        ax.set_ylim(-R, R)
        _square(ax, 0.02)
        ax.set_title(f"每層個數 {cnt}（顏色＝層）", fontsize=9)


@demo("App.3", "CA.10：S¹ ∪_deg e² 嵌入 ℝ⁵（投影到 ℝ³ 才交叉）", pages="pp. 525–528")
def cone_embedding(d, deg=2, n=24):
    p = AApp.cone_embed(0.3, 0.5, deg)
    dims = d.value("ℝ^k × ℝ^m × ℝ 的維數 (k, m, 總)", (2, 2, len(p)))
    d5, d3 = AApp.cone_min_gap(deg, n)
    d.value("取樣最小距離（ℝ⁵、投影到 ℝ³）", (round(d5, 4), round(d3, 4)))
    d.say(f"X = S¹ ∪_{deg} e²：吸附映射 f(x) = x^{deg}；CA.10 把 X 放進 ℝ² × ℝ² × ℝ：x 的線段 ((1 − t)x, t·f(x), t)，t ∈ [0, 1]")
    d.say(f"t = 1 的端點 (0, f(x), 1) 只看 f(x)：x 與 x·e^{{2πi/{deg}}} 黏在一起，正是 e² 沿 f 黏上去；總維數 {dims[2]}")
    d.say(f"不同線段在 ℝ⁵ 裡分開（取樣最小距離 {d5:.3f}），投影到 ℝ³ 就會交叉（取樣最小距離 {d3:.3f}）")
    ok = True
    for th in np.linspace(0.1, 6.2, 13):
        for t in (0.2, 0.5, 0.8):
            a, s = AApp.cone_unembed(AApp.cone_embed(th, t, deg), deg)
            ok &= abs((a - th + math.pi) % TAU - math.pi) < 1e-9 and abs(s - t) < 1e-12
    d.check_true("反函數還原（cone_unembed ∘ cone_embed，13 × 3 個點）", ok)
    d.check_true(f"f(x) = f(x·e^{{2πi/{deg}}})：t = 1 的端點重合（4 個 θ）",
                 all(np.allclose(AApp.cone_embed(th, 1.0, deg), AApp.cone_embed(th + TAU / deg, 1.0, deg)) for th in (0.1, 0.7, 2.0, 4.4)))
    d.check_true("第二種算法（取樣）：ℝ⁵ 裡不同線段的最小距離 > 0.05，投影到 ℝ³ 時更小", d5 > 0.05 and d3 < d5)
    if deg == 2:
        cr = AApp.cone_crossing(0.75)
        al = cr["alpha"]
        q1, q2 = AApp.cone_embed(al, 0.75), AApp.cone_embed(-al, 0.75)
        gap3 = float(np.linalg.norm(AApp.cone_project(q1) - AApp.cone_project(q2)))
        gap5 = float(np.linalg.norm(q1 - q2))
        d.value("交叉：θ = ±α（度）、ℝ⁵ 距離", (round(math.degrees(al)), round(gap5, 2)))
        d.say(f"精確的交叉點：t = 3/4、θ = ±{math.degrees(al):.0f}° 投影到同一點，但在 ℝ⁵ 裡相距 {gap5:.2f}")
        d.check_true("交叉點公式：θ = ±α、t = 3/4 的投影距離 < 10⁻⁹，ℝ⁵ 距離＝cone_crossing 的 d5",
                     gap3 < 1e-9 and abs(gap5 - cr["d5"]) < 1e-9)

    @d.plot(size=(5.6, 4.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1, projection="3d")
        ts = np.linspace(0, 1, 30)
        for k in range(16):
            th = TAU * k / 16
            P = np.array([AApp.cone_project(AApp.cone_embed(th, t, deg)) for t in ts])
            ax.plot(P[:, 0], P[:, 1], P[:, 2], color=PALETTE[k % 10], lw=1)
        th = np.linspace(0, TAU, 100)
        B = np.array([AApp.cone_project(AApp.cone_embed(a, 0.0, deg)) for a in th])
        ax.plot(B[:, 0], B[:, 1], B[:, 2], "k", lw=1.5)
        ax.set_title("投影到 ℝ³ 的線段（黑＝t = 0 的 S¹）", fontsize=9)


def _circle_inverse(E, arcs) -> float:
    """CA.9 嵌入的反函數：取離 −1 最遠的那個座標 (cos φ_i, sin φ_i)，θ = c_i + w_i·φ_i/π。"""
    best = max(range(len(arcs)), key=lambda i: math.hypot(E[2 * i] + 1, E[2 * i + 1]))
    c, w = arcs[best]
    phi = math.atan2(E[2 * best + 1], E[2 * best])
    return (c + w * phi / math.pi) % TAU


@demo("App.3", "CA.9：S¹ 用兩段弧嵌入 (S¹)² ⊂ ℝ⁴", pages="pp. 525–528")
def manifold_embedding(d, arcs=((0.0, 2.2), (math.pi, 2.2)), m=360):
    arcs = tuple(arcs)
    ths = np.linspace(0, TAU, m, endpoint=False)
    E = np.array([AApp.circle_embedding(t, arcs) for t in ths])
    D = np.sqrt(((E[:, None, :] - E[None, :, :]) ** 2).sum(-1))
    np.fill_diagonal(D, np.inf)
    gap = d.value("取樣點兩兩距離的最小值", float(D.min()))
    dims = d.value("弧數 m、嵌入的維數 2m", (len(arcs), 2 * len(arcs)))
    d.say("CA.9：緊緻流形被有限個座標球蓋住；每個球 B_i 給 f_i：M → Sⁿ（球內同胚地壓到 Sⁿ − {點}、球外送到那一點）")
    d.say(f"玩具版 M = S¹：{dims[0]} 段弧（中心、半寬）= {tuple((round(c, 3), w) for c, w in arcs)}，(f_1, …, f_m)：S¹ → (S¹)^m ⊂ ℝ^{dims[1]}")
    d.say(f"每點至少在一段弧內 ⇒ 那個座標決定 θ ⇒ 單射；{m} 個取樣點兩兩距離最小 {gap:.4f} > 0")
    d.check_true(f"取樣：{m} 個 θ 兩兩距離最小值 > 0（單射）", gap > 1e-4)
    d.check_true("弧覆蓋整個圓：每個取樣 θ 都在某段弧 (c − w, c + w) 內",
                 all(any(abs((t - c + math.pi) % TAU - math.pi) < w for c, w in arcs) for t in ths))
    back = np.array([_circle_inverse(e, arcs) for e in E])
    err = np.abs((back - ths + math.pi) % TAU - math.pi).max()
    d.check("第二種算法（反函數）：取離 −1 最遠的座標 φ_i，θ = c_i + w_i·φ_i/π 還原", float(err), 0.0, tol=1e-9)

    @d.plot(size=(6.4, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for i in range(len(arcs)):
            ax.plot(ths, np.arctan2(E[:, 2 * i + 1], E[:, 2 * i]), color=PALETTE[i], label=f"$\\varphi_{i + 1}(\\theta)$")
        ax.set_xlabel("θ")
        ax.legend(fontsize=8)
        ax.set_title("每個座標在自己的弧內遞增、弧外停在 −1（φ = ±π）", fontsize=9)


# ================================================================ App.4 被 CW 複形支配的空間
@demo("App.4", "PA.11：S¹∨S¹ 支配 S¹，四個望遠鏡的 H₁ 秩", pages="pp. 528–529")
def telescope_domination(d, N=12):
    i = np.array(AApp.DOMINATION["i"], dtype=np.int64)
    r = np.array(AApp.DOMINATION["r"], dtype=np.int64)
    tc = AApp.telescope_chain()
    keys = ["T(ir,ir,…)", "T(r,i,r,i,…)", "T(i,r,i,r,…)", "T(ri,ri,…)"]
    ranks = d.value("四個望遠鏡的 H₁ 秩", tuple(tc[k] for k in keys))
    d.value("ir、ri 在 H₁ 上", (tc["ir"], tc["ri"]))
    d.say("X = S¹_a ∨ S¹_b、Y = S¹：i = 第一個圓的包含、r = 壓掉第二個圓，r ∘ i = 1 ⇒ X 支配 Y")
    d.say("PA.11：T(ir, ir, …) ≃ T(r, i, r, i, …) ≃ T(i, r, i, r, …) ≃ T(ri, ri, …) ≃ Y（望遠鏡＝正向極限的空間版）")
    d.say(f"H₁ 上 ir = {tc['ir']}（冪等）、ri = {tc['ri']}；四個望遠鏡的 H₁ 秩 {ranks}，都等於 rank H₁(Y) = 1")
    own = (AApp.stable_rank([tc["ir"]], N), AApp.stable_rank([AApp.DOMINATION["r"], AApp.DOMINATION["i"]], N),
           AApp.stable_rank([AApp.DOMINATION["i"], AApp.DOMINATION["r"]], N), AApp.stable_rank([tc["ri"]], N))
    d.check("合成 N 次的秩（stable_rank）＝telescope_chain 的四個秩＝1", own, ranks)
    ir, ri = i @ r, r @ i
    d.check_true("第二種算法：ir 冪等（(ir)² = ir），秩＝跡 = 1；ri = 1（r ∘ i = id_Y）",
                 np.array_equal(ir @ ir, ir) and int(np.trace(ir)) == 1 and ri.tolist() == [[1]] and ir.tolist() == tc["ir"])
    d.check("自己的矩陣冪：rank((ir)^k)，k = 1..6", [int(np.linalg.matrix_rank(np.linalg.matrix_power(ir, k))) for k in range(1, 7)], [1] * 6)

    @d.plot(size=(6.4, 3.2))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        ax.bar(range(4), ranks, color=PALETTE[:4])
        ax.set_xticks(range(4))
        ax.set_xticklabels(["(ir)", "(r,i)", "(i,r)", "(ri)"], fontsize=8)
        ax.set_ylim(0, 2)
        ax.set_title("四個望遠鏡的 $H_1$ 秩", fontsize=9)
        ax = fig.add_subplot(1, 2, 2)
        ax.axis("off")
        ax.text(0.05, 0.75, f"i = {i.tolist()}   r = {r.tolist()}", fontsize=9)
        ax.text(0.05, 0.5, f"ir = {ir.tolist()}（冪等）", fontsize=9)
        ax.text(0.05, 0.25, f"ri = {ri.tolist()} = 1", fontsize=9)
        ax.set_title("$H_1$ 上的矩陣", fontsize=9)


# ================================================================ App.5 緊緻開拓樸
def _hasse_levels(X) -> dict:
    """有限空間的 Hasse 圖：|U_x| 越大的點越低（閉點在下）；邊 = x ≤ y 的覆蓋關係。"""
    size = {x: sum(X.leq(x, y) for y in X.points) for x in X.points}
    cover = [(x, y) for x in X.points for y in X.points if x != y and X.leq(x, y)
             and not any(z not in (x, y) and X.leq(x, z) and X.leq(z, y) for z in X.points)]
    return size, cover


def _draw_hasse(ax, X, title):
    size, cover = _hasse_levels(X)
    lv = sorted(set(size.values()), reverse=True)
    pos = {}
    for h, s in enumerate(lv):
        row = [x for x in X.points if size[x] == s]
        for k, x in enumerate(row):
            pos[x] = (k - (len(row) - 1) / 2, h)
    for x, y in cover:
        ax.plot(*zip(pos[x], pos[y]), color="0.5", lw=1)
    for x, (u, v) in pos.items():
        ax.plot(u, v, "o", color=PALETTE[0], ms=7)
        ax.text(u, v + 0.15, str(x).replace(" ", ""), ha="center", fontsize=7)
    ax.set_xlim(-2, 2)
    ax.set_ylim(-0.5, len(lv) - 0.3)
    ax.axis("off")
    ax.set_title(title, fontsize=8)


@demo("App.5", "有限空間的映射空間：緊緻開拓樸＝逐點序（有限空間是書外的例子）", pages="pp. 529–530")
def finite_mapping_spaces(d):
    S, P, D2 = AApp.SIERPINSKI, AApp.PSEUDO_CIRCLE, AApp.DISCRETE2
    pairs = [(S, S), (P, S), (S, P), (P, P), (D2, S)]
    nm = {id(S): "S", id(P): "四點圓", id(D2): "兩點離散"}
    sizes = d.value("|C(Y, X)|", {f"C({nm[id(Y)]},{nm[id(X)]})": len(AApp.continuous_maps(Y, X)) for Y, X in pairs})
    CSS = AApp.compact_open(S, S)
    d.value("C(S, S) 的點與開集數", (CSS.points, len(CSS.opens())))
    d.say("緊緻開拓樸的子基 M(K, U) = {f：f(K) ⊆ U}（K 緊緻、U 開）；有限空間（書外）的每個子集都緊緻")
    d.say("S = Sierpinski 空間（開集 ∅、{1}、{0, 1}）；四點圓 = a、b 開點、c、d 閉點（S¹ 的四點模型）")
    d.say("映到 S 的連續映射 ⟺ 選一個開集 f⁻¹(1)；S → Y 的連續映射 ⟺ Y 裡的一對 x ≤ y")
    d.say("映射個數：" + "、".join(f"|{k}| = {v}" for k, v in sizes.items()))
    d.check_true("連續＝開集的原像是開集（continuous_maps 與 continuous_maps_preimage 兩種列舉相同，五組）",
                 all(sorted(AApp.continuous_maps(Y, X)) == sorted(AApp.continuous_maps_preimage(Y, X)) for Y, X in pairs))
    d.check_true("第二種算法：子基 M(K, U) 生成的拓樸＝逐點序的上集拓樸（same_space，五組）",
                 all(AApp.same_space(AApp.compact_open(Y, X), AApp.pointwise_space(Y, X)) for Y, X in pairs))
    d.check("|C(四點圓, S)| = 四點圓的開集數；|C(S, 四點圓)| = #{x ≤ y}（自己數）",
            (sizes["C(四點圓,S)"], sizes["C(S,四點圓)"]), (len(P.opens()), sum(1 for x in P.points for y in P.points if P.leq(x, y))))

    @d.plot(size=(7.2, 3.0))
    def _(fig):
        _draw_hasse(fig.add_subplot(1, 3, 1), S, "S（Sierpinski）")
        _draw_hasse(fig.add_subplot(1, 3, 2), P, "四點圓")
        _draw_hasse(fig.add_subplot(1, 3, 3), CSS, f"C(S, S)：{len(CSS.points)} 點")


@demo("App.5", "指數律 C(Y×Z, X) ≅ C(Z, C(Y, X))（PA.14；有限空間是書外的例子）", pages="pp. 529–532")
def exponential_law(d):
    S, P, D2 = AApp.SIERPINSKI, AApp.PSEUDO_CIRCLE, AApp.DISCRETE2
    nm = {id(S): "S", id(P): "四點圓", id(D2): "兩點離散"}
    trips = [(S, S, S), (S, S, P), (S, P, S), (P, S, D2), (S, D2, P)]
    res = [AApp.exp_law(*t) for t in trips]
    tab = d.value("(X, Y, Z)：|C(Y×Z, X)|、|C(Z, C(Y, X))|",
                  {"(" + ",".join(nm[id(s)] for s in t) + ")": (e["left"], e["right"]) for t, e in zip(trips, res)})
    d.say("PA.14：f：Y × Z → X 對應 f̂：Z → C(Y, X)、f̂(z)(y) = f(y, z)；Y 局部緊緻 Hausdorff 時是同胚（PA.16）")
    d.say("有限空間不是 Hausdorff（書外），程式直接檢查：這幾組 f ↦ f̂ 都是雙射，而且是同胚")
    d.say("個數：" + "、".join(f"{k} → {v}" for k, v in tab.items()))
    d.check_true("f ↦ f̂ 是雙射、而且是同胚（exp_law，五組）", all(e["bijective"] and e["homeomorphic"] for e in res))
    own = [(len(AApp.continuous_maps(AApp.product(Y, Z), X)), len(AApp.continuous_maps(Z, AApp.compact_open(Y, X)))) for X, Y, Z in trips]
    d.check("第二種算法：自己數 |C(Y × Z, X)| 與 |C(Z, C(Y, X))|（continuous_maps 直接列舉）", own, list(tab.values()))
    small = [(S, S, S), (S, S, D2)]
    no = [(len(AApp.compact_open(AApp.product(Y, Z), X).opens()), len(AApp.compact_open(Z, AApp.compact_open(Y, X)).opens()))
          for X, Y, Z in small]
    d.value("兩邊的開集數（(S,S,S)、(S,S,兩點離散)）", no)
    d.check_true("同胚的必要條件：兩邊映射空間的開集數相同（(S,S,S)、(S,S,兩點離散)）", all(a == b for a, b in no))

    @d.plot(size=(6.4, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        names = list(tab)
        L = [v[0] for v in tab.values()]
        Rr = [v[1] for v in tab.values()]
        x = np.arange(len(names))
        ax.bar(x - 0.18, L, 0.36, color=PALETTE[0], label="|C(Y×Z, X)|")
        ax.bar(x + 0.18, Rr, 0.36, color=PALETTE[1], label="|C(Z, C(Y, X))|")
        ax.set_xticks(x)
        ax.set_xticklabels(names, fontsize=7)
        ax.legend(fontsize=7)
        ax.set_title("兩邊個數相同（而且是同胚）", fontsize=9)


def _osc_own(f, boxes, m=2001) -> float:
    """每個盒子 K_i 上 |f(t) − f(c_i)| 的最大值（細格取樣），取所有盒子的最大。"""
    out = 0.0
    for t0, t1, lo, hi in boxes:
        c = (lo + hi) / 2
        ts = np.linspace(t0, t1, m // len(boxes) + 2)
        out = max(out, float(np.max(np.abs(np.array([f(t) for t in ts]) - c))))
    return out


@demo("App.5", "PA.13：sup 距離的小球＝一串盒子 ∩ M(K_i, U_i)", pages="pp. 530–531")
def sup_metric_boxes(d, eps=1.2):
    f = lambda t: math.sin(TAU * t)                                 # noqa: E731
    pb = AApp.path_boxes(f, TAU, eps)
    n = d.value("盒子數 n", pb["n"])
    delta = d.value("δ = ε/2 − 振幅", round(pb["delta"], 4))
    d.value("振幅", round(pb["osc"], 4))
    d.say("PA.13：Y 緊緻、X 度量時，緊緻開拓樸＝sup 度量的拓樸")
    d.say(f"f(t) = sin 2πt、ε = {eps}：把 [0, 1] 切成 {n} 段 K_i，U_i = f(c_i) ± ε/2；f 在每段的振幅 < ε/2")
    d.say(f"⋂ M(K_i, U_i) 是 f 的鄰域，含 sup 距離 < δ = {delta} 的球，又包在 sup 距離 < ε 的球裡")
    boxes = pb["boxes"]
    osc = _osc_own(f, boxes)
    d.check_true("盒子 U_i = f(c_i) ± ε/2、δ = ε/2 − 振幅 > 0（振幅自己用細格重算）",
                 all(abs((hi - lo) - eps) < 1e-12 and abs((lo + hi) / 2 - f((t0 + t1) / 2)) < 1e-12 for t0, t1, lo, hi in boxes)
                 and abs(osc - pb["osc"]) < 1e-3 and pb["delta"] > 0)
    d.check_true("g = f + cδ·sin 17t（c = 0.9、0.5、0.2）留在盒子裡",
                 all(AApp.in_boxes(lambda t, c=c: f(t) + c * pb["delta"] * math.sin(17 * t), boxes) for c in (0.9, 0.5, 0.2)))
    ok = True
    for c in np.linspace(0.02, 1.0, 25):
        g = lambda t, c=c: f(t) + c * math.cos(5 * t)              # noqa: E731
        sd, ib = AApp.sup_dist(f, g), AApp.in_boxes(g, boxes)
        ok &= (ib or sd >= pb["delta"]) and (not ib or sd < eps)
    d.check_true("第二種算法（取樣 g = f + c·cos 5t，25 個 c）：sup 距離 < δ ⇒ 在盒子裡；在盒子裡 ⇒ sup 距離 < ε", ok)

    @d.plot(size=(6.4, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for t0, t1, lo, hi in boxes:
            ax.add_patch(Rectangle((t0, lo), t1 - t0, hi - lo, fc=PALETTE[0], alpha=0.15, ec=PALETTE[0]))
        ts = np.linspace(0, 1, 400)
        ax.plot(ts, [f(t) for t in ts], color=PALETTE[0], label="f = sin 2πt")
        ax.plot(ts, [f(t) + 0.8 * pb["delta"] * math.sin(17 * t) for t in ts], color=PALETTE[1], lw=1, label="g = f + 0.8δ sin 17t")
        ax.legend(fontsize=7)
        ax.set_title(f"{n} 個盒子 $K_i\\times U_i$，δ = {delta}", fontsize=9)


# ================================================================ App.6 HEP
@demo("App.6", "Strøm 的反例：O 不開、Y 不閉 ⇒ Y 不是 X × I 的收縮核", pages="pp. 533–534")
def strom_counterexample(d, N=3):
    W = [AApp.strom_witness(k) for k in range(1, N + 1)]
    d.value("(0,0) 的 1/n 鄰域裡不在 O 的點，n = 1..N", [_fs(w[0]) for w in W])
    q, a, b = AApp.closure_witness(1)
    d.value("Y 不閉：(1/n, 1) ∈ Y、(0, 1) ∈ Y？", (a, b))
    d.say("X = [0, 1]、A = (0, 1]（不閉）；Y = X × {0} ∪ A × I，O = {t < x 或 t = 0}")
    d.say("O 和 X × 0、A × I 的交集都相對開；可是 O 在 Y 裡不開：(0, 0) 的每個鄰域都有 Y − O 的點")
    d.say("另一個理由：(1/n, 1) ∈ Y 趨近 (0, 1) ∉ Y ⇒ Y 在 X × I 裡不閉；Hausdorff 空間的收縮核一定閉 ⇒ 沒有收縮、(X, A) 沒有 HEP")
    ok = all(iy and not io and close for _, iy, io, close in (AApp.strom_witness(k) for k in range(1, 31)))
    d.check_true("見證點（strom_witness）：(0,0) 的 1/n 鄰域裡有 Y − O 的點，n = 1..30", ok and AApp.in_O(0, 0))
    own = all(W[k - 1][0] == (Fr(1, 3 * k), Fr(2, 3 * k)) and 0 < Fr(1, 3 * k) <= 1 and Fr(2, 3 * k) >= Fr(1, 3 * k)
              and Fr(5, 9 * k * k) < Fr(1, k * k) for k in range(1, N + 1))
    d.check_true("第二種算法：自己的見證點 (1/(3n), 2/(3n))：x > 0 ⇒ 在 A × I；t = 2x ≥ x、t ≠ 0 ⇒ 不在 O；距離 √5/(3n) < 1/n", own)
    grid = [Fr(i, 12) for i in range(13)]
    rel = all(AApp.in_O(x, t) == (t < x) for x in grid[1:] for t in grid) and all(AApp.in_O(x, 0) for x in grid)
    d.check_true("O ∩ (X × 0)、O ∩ (A × I) 相對開（O_relatively_open）；第二種算法：格點上 O ∩ (A × I) = {t < x}、O ⊇ X × 0",
                 AApp.O_relatively_open(12) and rel)
    d.check_true("Y 不閉：(1/n, 1) ∈ Y、(0, 1) ∉ Y（n = 1..20）", all(AApp.closure_witness(k)[1:] == (True, False) for k in range(1, 21)))

    @d.plot(size=(4.8, 4.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.add_patch(Polygon([(0, 0), (1, 0), (1, 1)], fc=PALETTE[2], alpha=0.3, ec="none", label="O（t < x）"))
        ax.add_patch(Rectangle((0, 0), 1, 1, fc="none", ec="k", lw=1))
        ax.plot([0, 1], [0, 0], color=PALETTE[2], lw=3)
        ax.plot([0, 0], [0, 1], color="k", ls=":", lw=2, label="{0} × (0, 1]（不在 Y）")
        for k, w in enumerate(W, 1):
            ax.plot(*[float(c) for c in w[0]], "o", color=PALETTE[1], ms=5)
            ax.add_patch(Circle((0, 0), 1 / k, fill=False, ls="--", color=PALETTE[1], lw=0.6))
        _square(ax, 0.02)
        ax.set_xlim(-0.05, 1.05)
        ax.set_ylim(-0.05, 1.05)
        ax.set_xlabel("x")
        ax.set_ylabel("t")
        ax.legend(fontsize=7, loc="upper left")
        ax.set_title("紅點：(0,0) 的 1/n 鄰域裡、Y − O 的點", fontsize=9)


def _ray_bisect(u: float, s: float, c=(0.0, 2.0), it=60) -> tuple:
    """從 c 射出、經過 (u, s) 的射線，第一次碰到 {s = 0} ∪ {u = 1} 的點（g(λ) = max(−s(λ), u(λ) − 1) 的二分法）。"""
    du, ds = u - c[0], s - c[1]
    g = lambda lam: max(-(c[1] + lam * ds), c[0] + lam * du - 1)    # noqa: E731
    lo, hi = 0.0, 1.0
    while g(hi) < 0:
        hi *= 2
    for _ in range(it):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if g(mid) < 0 else (lo, mid)
    return c[0] + hi * du, c[1] + hi * ds


@demo("App.6", "映射柱的徑向收縮 M_f × I → M_f × 0 ∪ X × I", pages="pp. 533–534")
def cylinder_retraction(d, u=0.5, s=0.5):
    pts = [(Fr(1, 2), Fr(1, 2)), (Fr(9, 10), Fr(1, 2)), (Fr(1), Fr(1, 2))]
    three = d.value("r(1/2,1/2)、r(9/10,1/2)、r(1,1/2)", [_fs(AApp.cyl_retract(*p)) for p in pts])
    U, Sx = _F(u), _F(s)
    rv = d.value(f"r({U}, {Sx})", _fs(AApp.cyl_retract(U, Sx)))
    d.say("映射柱 M_f 的每根纖維 [0, 1]（X 在 u = 1）乘上 I：從 (0, 2) 徑向投影到 {s = 0} ∪ {u = 1}（P0.16 的那個投影）")
    d.say(f"三個值：{three}；r({U}, {Sx}) = {rv}；同一個投影每根纖維各做一次 ⇒ (M_f, X) 有 HEP")
    grid = [(a, b) for a in (Fr(0), Fr(1, 3), Fr(1, 2), Fr(9, 10), Fr(1)) for b in (Fr(0), Fr(1, 4), Fr(1, 2), Fr(1))]
    ok = True
    for a, b in grid:
        ue, se = AApp.cyl_retract(a, b)
        ok &= (se == 0 or ue == 1) and ((ue, se) == (a, b) if (b == 0 or a == 1) else True)
    d.check_true("精確（Fraction）：像落在 M_f × 0 ∪ X × I、上面的點不動，三個值＝(2/3, 0)、(1, 1/3)、(1, 1/2)",
                 ok and three == [("2/3", "0"), ("1", "1/3"), ("1", "1/2")])
    err = 0.0
    for a, b in grid:
        ue, se = AApp.cyl_retract(a, b)
        bu, bs = _ray_bisect(float(a), float(b))
        nu, ns = AApp.cyl_retract_numeric(float(a), float(b))
        err = max(err, abs(bu - float(ue)), abs(bs - float(se)), abs(nu - float(ue)), abs(ns - float(se)))
    d.check("第二種算法：自己的射線二分法（與 cyl_retract_numeric）＝精確值，5 × 4 個點的最大誤差", err, 0.0, tol=1e-9)

    @d.plot(size=(4.6, 5.0))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ax.add_patch(Rectangle((0, 0), 1, 1, fc="0.93", ec="k"))
        ax.plot([0, 1, 1], [0, 0, 1], color=PALETTE[1], lw=3)
        for a, b in pts + [(Fr(1, 4), Fr(3, 4)), (Fr(3, 4), Fr(3, 4))]:
            ue, se = AApp.cyl_retract(a, b)
            ax.plot([0, float(ue)], [2, float(se)], color=PALETTE[0], lw=0.7, ls="--")
            ax.plot(float(a), float(b), "o", color=PALETTE[0], ms=4)
            ax.plot(float(ue), float(se), "s", color=PALETTE[1], ms=4)
        ax.plot(0, 2, "k*", ms=8)
        _square(ax, 0.03)
        ax.set_xlabel("u（X 在 u = 1）")
        ax.set_ylabel("s")
        ax.set_title("從 (0, 2) 投影到紅色的 M_f×0 ∪ X×I", fontsize=9)


# ================================================================ App.7 單純 CW 結構
def _orderings_ok() -> int:
    """旋轉三角形：邊 [v0,v1] → [v1,v2] → [v2,v0] 依 v0↦v1、v1↦v2、v2↦v0 黏起來；頂點順序要讓每次黏合保持方向。窮舉 6 種順序。"""
    glue = [((0, 1), (1, 2)), ((1, 2), (2, 0))]
    good = 0
    for perm in itertools.permutations(range(3)):
        rank = {v: k for k, v in enumerate(perm)}
        good += all((rank[a] < rank[b]) == (rank[c] < rank[e]) for (a, b), (c, e) in glue)
    return good


@demo("App.7", "旋轉三角形：不能排序的 Δ-複形，重心細分後可以", pages="pp. 534–536")
def rotation_triangle(d):
    rt = AApp.rotation_triangle()
    cells = d.value("胞腔", tuple(rt["cells"]))
    nord = d.value("可排序的頂點順序（共 6 種）", rt["orderable"])
    d.value("重心細分後的胞腔、χ", (tuple(rt["sd_counts"]), rt["sd_chi"]))
    d.value("H_*（TeX）", AApp.htex(rt["cw_groups"]))
    Hs = d.value("H_*", "(" + ", ".join(_gtext(G) for G in rt["cw_groups"]) + ")")
    d.say("Δ² 的三條邊以 1/3 旋轉黏起來（邊字 aaa）：胞腔 (1, 1, 1)")
    d.say(f"要當 Δ-複形，頂點要排序成 v₀ < v₁ ⇒ v₁ < v₂ ⇒ v₂ < v₀：做不到（6 種順序裡 {nord} 種可以）")
    d.say(f"重心細分後是 Δ-複形（頂點按維數排序），胞腔 {tuple(rt['sd_counts'])}、χ = {rt['sd_chi']}；H_* = {Hs}（就是 ℤ₃ 的 Moore 空間）")
    d.check_true("胞腔 (1,1,1) 的 H_*＝重心細分 Δ-複形的 H_*＝AH.cw_moore(3, 1)（sd_ok）",
                 rt["sd_ok"] and rt["cw_groups"] == rt["sd_groups"] == AH.cw_moore(3, 1).groups())
    d.check("第二種算法：窮舉 6 種頂點順序，沒有一種讓黏起來的邊方向一致", _orderings_ok(), nord)
    sc = rt["sd_counts"]
    d.check("χ：重心細分 3 − 8 + 6 = 胞腔 1 − 1 + 1", sc[0] - sc[1] + sc[2], cells[0] - cells[1] + cells[2])

    @d.plot(size=(4.6, 4.2))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        V = np.array([[0, 0], [1, 0], [0.5, math.sqrt(3) / 2]])
        ax.add_patch(Polygon(V, fc=PALETTE[0], alpha=0.15, ec="k"))
        bc = V.mean(0)
        for k in range(3):
            a, b = V[k], V[(k + 1) % 3]
            ax.annotate("", xy=a + 0.6 * (b - a), xytext=a + 0.4 * (b - a), arrowprops=dict(arrowstyle="->", color=PALETTE[1], lw=1.6))
            ax.text(*(a + 0.5 * (b - a) + 0.07 * (a + 0.5 * (b - a) - bc)), "a", color=PALETTE[1], fontsize=10, ha="center")
            ax.plot(*zip(bc, V[k]), color=PALETTE[2], lw=0.8, ls="--")
            ax.plot(*zip(bc, (a + b) / 2), color=PALETTE[2], lw=0.8, ls="--")
        ax.plot(*bc, "o", color=PALETTE[2])
        _square(ax)
        ax.axis("off")
        ax.set_title("邊字 aaa；虛線＝重心細分（6 個三角形）", fontsize=9)


def _surj(m: int, r: int) -> int:
    return sum((-1) ** i * math.comb(r, i) * (r - i) ** m for i in range(r + 1))


def _chain_counts(n: int) -> tuple:
    """Δⁿ 重心細分的 j 單形＝非空面的嚴格鏈 S_0 ⊂ … ⊂ S_j：按頂集 S_j 的大小 m 數，Σ_m C(n+1, m)·Surj(m, j+1)。"""
    return tuple(sum(math.comb(n + 1, m) * _surj(m, j + 1) for m in range(1, n + 2)) for j in range(n + 1))


@demo("App.7", "Δⁿ 的重心細分：單形數＝面的鏈數、頂維 (n+1)!", pages="pp. 534–536")
def barycentric_counts(d, n=3):
    tab = d.value("Δᵏ 的重心細分單形數（k = 1..n）", {k: tuple(AH.barycentric([tuple(range(k + 1))]).counts()) for k in range(1, n + 1)})
    top = d.value("頂維單形數", tuple(tab[k][-1] for k in tab))
    d.say("重心細分把 Δⁿ 切成 (n+1)! 個 n 單形（每個頂點順序一個）：無序 Δ-複形的每個 n 胞腔有 (n+1)! 個特徵映射")
    d.say("一般地，細分的 j 單形 ⟷ 非空面的嚴格鏈 S_0 ⊂ S_1 ⊂ … ⊂ S_j（頂點＝面的重心）")
    d.say("單形數：" + "；".join(f"Δ{k}：{v}" for k, v in tab.items()))
    d.check_true("AH.barycentric 的單形數＝鏈的個數 Σ_m C(k+1, m)·Surj(m, j+1)", all(tab[k] == _chain_counts(k) for k in tab))
    d.check("第二種算法：頂維 = (k+1)!（頂點的排列數）", top, tuple(math.factorial(k + 1) for k in tab))
    d.check("χ = 1、頂點數 = 2^{k+1} − 1", [(sum((-1) ** j * c for j, c in enumerate(tab[k])), tab[k][0]) for k in tab],
            [(1, 2 ** (k + 1) - 1) for k in tab])

    @d.plot(size=(6.4, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        w = 0.8 / len(tab)
        for i, (k, v) in enumerate(tab.items()):
            ax.bar(np.arange(len(v)) + (i - (len(tab) - 1) / 2) * w, v, w, color=PALETTE[i], label=f"Δ{k}")
        ax.set_xticks(range(n + 1))
        ax.set_xlabel("維數 j")
        ax.set_yscale("log")
        ax.legend(fontsize=7)
        ax.set_title("重心細分的單形數（頂維 = (k+1)!）", fontsize=9)


# ================================================================ App.8 單純集
def _strict_chains_brute(p: int, q: int, k: int) -> int:
    """[p]×[q] 裡長 k+1 的嚴格遞增鏈：按字典序排好的元素取組合，相鄰兩個都要分量 ≤。"""
    P = sorted(itertools.product(range(p + 1), range(q + 1)))
    return sum(1 for c in itertools.combinations(P, k + 1)
               if all(c[i][0] <= c[i + 1][0] and c[i][1] <= c[i + 1][1] for i in range(k)))


@demo("App.8", "單純集的積 Δ[p] × Δ[q]：非退化單形＝格子裡的鏈", pages="pp. 536–539")
def product_simplicial_sets(d, p=1, q=1, more=((2, 1), (2, 2), (3, 2))):
    cases = [(p, q)] + [c for c in more if c != (p, q)]
    N = d.value("非退化單形數（維 0..p+q+1）", {c: AApp.nondeg_counts(*c) for c in cases})
    tops = d.value("頂維單形數", {c: N[c][sum(c)] for c in cases})
    d.say("單純集：Δ[n] 的 k 單形＝非遞減序列 [k] → [n]（含退化的）；積 Δ[p] × Δ[q] 的 k 單形＝一對序列")
    d.say("非退化 ⟺ 相鄰兩項不全相同 ⟺ [p] × [q] 裡長 k+1 的嚴格遞增鏈；頂維的鏈＝格路徑＝洗牌（A317 見過）")
    d.say("非退化單形數：" + "；".join(f"Δ[{a}]×Δ[{b}]：{v}" for (a, b), v in N.items()))
    d.check_true("序列對列舉（product_simplices）＝ nondeg_counts",
                 all(N[c] == tuple(len(AApp.product_simplices(*c, k)) for k in range(sum(c) + 2)) for c in cases))
    d.check_true("第二種算法：積序的鏈（chains_in_grid 的動態規劃、自己的組合窮舉）",
                 all(N[c] == tuple(AApp.chains_in_grid(*c, k) for k in range(sum(c) + 2))
                     == tuple(_strict_chains_brute(*c, k) for k in range(sum(c) + 2)) for c in cases))
    d.check_true("頂維 = C(p+q, p) = 洗牌數（ACx.shuffles）、χ = 1",
                 all(tops[c] == math.comb(sum(c), c[0]) == len(ACx.shuffles(*c)) and sum((-1) ** k * v for k, v in enumerate(N[c])) == 1
                     for c in cases))

    @d.plot(size=(5.2, 4.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        for a in range(p + 1):
            for b in range(q + 1):
                ax.plot(a, b, "ko", ms=5)
        for k, s in enumerate(AApp.product_simplices(p, q, p + q)):
            off = (k - (tops[(p, q)] - 1) / 2) * 0.04
            xs, ys = zip(*s)
            ax.plot(np.array(xs) + off, np.array(ys) - off, "-", color=PALETTE[k % 10], lw=2)
        _square(ax, 0.1)
        ax.set_xticks(range(p + 1))
        ax.set_yticks(range(q + 1))
        ax.set_title(f"Δ[{p}] × Δ[{q}] 的 {tops[(p, q)]} 個頂維單形（格路徑）", fontsize=9)


@demo("App.8", "Eilenberg–Zilber（PA.19）：k 單形 = Σ_j N_j·C(k, j)、分解 g*(τ) 唯一", pages="pp. 536–539")
def eilenberg_zilber(d, p=1, q=1, k=3, kmax=5):
    N = AApp.nondeg_counts(p, q)
    tot = d.value("k 單形數 C(p+k+1, k+1)·C(q+k+1, k+1)，k = 0..kmax",
                  tuple(math.comb(p + j + 1, j + 1) * math.comb(q + j + 1, j + 1) for j in range(kmax + 1)))
    d.value("非退化單形數 N_j", N)
    d.say("PA.19（Eilenberg–Zilber 是書外的名字）：單純集的每個 k 單形唯一地寫成 g*(τ)，g：[k] → [j] 滿射、τ 非退化 j 單形")
    d.say(f"所以 k 單形數 = Σ_j N_j·C(k, j)（滿射 [k] → [j] 有 C(k, j) 個）；Δ[{p}] × Δ[{q}]：N = {N}、總數 {tot}")
    d.check_true(f"ez_count：Σ_j N_j·C(k, j) = 總數，k = 0..{kmax}", all(a == b for a, b in (AApp.ez_count(p, q, j) for j in range(kmax + 1))))
    own = tuple(sum(N[j] * math.comb(kk, j) for j in range(len(N)) if j <= kk) for kk in range(kmax + 1))
    d.check("自己的計數（nondeg_counts 與 math.comb）＝序列對的總數", own, tot)
    seen = set()
    ok = True
    for a in AApp.monotone(k, p):
        for b in AApp.monotone(k, q):
            sig = tuple(zip(a, b))
            g, tau = AApp.ez_factor(sig)
            ok &= len(set(g)) == len(tau) and list(g) == sorted(g) and tuple(tau[i] for i in g) == sig
            ok &= all(tau[i] != tau[i + 1] for i in range(len(tau) - 1))
            seen.add((tuple(g), tuple(tau)))
    d.check_true(f"第二種算法：ez_factor 逐一還原 k = {k} 的每個單形（g 滿射非遞減、τ 非退化、g*(τ) = σ）", ok)
    d.check("分解互不相同：個數 = k 單形總數", len(seen), tot[k])

    @d.plot(size=(6.4, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        ks = np.arange(kmax + 1)
        bottom = np.zeros(kmax + 1)
        for j in range(len(N)):
            h = np.array([N[j] * math.comb(kk, j) if j <= kk else 0 for kk in ks])
            if h.any():
                ax.bar(ks, h, bottom=bottom, color=PALETTE[j], label=f"$N_{j}\\cdot C(k,{j})$")
                bottom += h
        ax.plot(ks, tot, "k*", ms=9, label="總數")
        ax.set_xlabel("k")
        ax.legend(fontsize=7)
        ax.set_title(f"Δ[{p}] × Δ[{q}]：k 單形按非退化部分的維數 j 分類", fontsize=9)


# ================================================================ App.X 附錄習題
def _lift_chain(n: int, m: int):
    """ℤ_n 覆疊提升的胞腔鏈複形（每維 n 個胞腔 t^i e^k）：∂ 交替為 t − 1（k 奇）與 1 + t + … + t^{n−1}（k 偶）。
    m = 1：S¹ 的 n 葉覆疊；n = 2、m = 2：S² → ℝP²；m = 3：S³ → L(n, 1)。"""
    P = np.roll(np.eye(n, dtype=np.int64), 1, axis=0)
    Nm = np.ones((n, n), dtype=np.int64)
    d = {k: (P - np.eye(n, dtype=np.int64) if k % 2 == 1 else Nm).tolist() for k in range(1, m + 1)}
    return AH.ChainComplex([n] * (m + 1), d)


@demo("App.X", "附錄習題 1：覆疊空間的胞腔＝葉數 × 底的胞腔", pages="p. 529（附錄習題 1）")
def ex_app_1(d, n=3):
    ex = [("S² → ℝP²", AC.rp(2), 2, 2, [(1, ()), (0, ()), (1, ())]),
          (f"S³ → L({n},1)", AC.Cells(1, 1, 1, 1), n, 3, [(1, ()), (0, ()), (0, ()), (1, ())]),
          (f"S¹ → S¹（{n} 葉）", AC.Cells(1, 1), n, 1, [(1, ()), (1, ())])]
    covs = {name: AApp.x1_cover_cells(k, base) for name, base, k, _, _ in ex}
    for name, base, k, _, _ in ex:
        d.value(f"{name}：底、覆疊的胞腔", (tuple(base.c), tuple(covs[name].c)))
    d.say("附錄習題 1：CW 複形的覆疊空間是 CW 複形，每個胞腔同胚地投影到底的胞腔")
    d.say("理由：每個特徵映射 Dⁿ → X 可以提升（Dⁿ 單連通），k 葉覆疊上每個胞腔恰有 k 個提升")
    d.say("例：" + "；".join(f"{nm}：{tuple(b.c)} → {tuple(covs[nm].c)}" for nm, b, *_ in ex))
    d.check_true("x1_cover_cells：覆疊的胞腔＝葉數 × 底的胞腔（三例）；S² → ℝP² 的覆疊＝AC.sphere2(2)",
                 all(tuple(covs[nm].c) == tuple(k * c for c in b.c) for nm, b, k, _, _ in ex)
                 and tuple(covs["S² → ℝP²"].c) == tuple(AC.sphere2(2).c))
    d.check("第二種算法：χ(覆疊) = 葉數 · χ(底)", [covs[nm].chi for nm, *_ in ex], [k * b.chi for _, b, k, _, _ in ex])
    d.check_true("AH 的同調：提升的胞腔鏈複形（∂ = t − 1、1 + t + … 交替）是 S²、S³、S¹",
                 all(_lift_chain(k, m).groups() == H for _, _, k, m, H in ex))

    @d.plot(size=(6.4, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        x = 0
        ticks = []
        for i, (nm, b, k, _, _) in enumerate(ex):
            for dim, (cb, cc) in enumerate(zip(b.c, covs[nm].c)):
                ax.bar(x, cb, 0.4, color=PALETTE[0], label="底" if x == 0 else None)
                ax.bar(x + 0.4, cc, 0.4, color=PALETTE[1], label="覆疊" if x == 0 else None)
                ticks.append((x + 0.2, f"{dim}"))
                x += 1
            x += 0.6
        ax.set_xticks([t for t, _ in ticks])
        ax.set_xticklabels([s for _, s in ticks], fontsize=7)
        ax.set_xlabel("維數（三例：S²→ℝP²、S³→L(n,1)、S¹→S¹）")
        ax.legend(fontsize=7)
        ax.set_title("每維的胞腔數乘上葉數", fontsize=9)


def _union_find(V: int, edges) -> int:
    par = list(range(V))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for a, b in edges:
        par[find(a)] = find(b)
    return len({find(v) for v in range(V)})


def _random_2complex(rng, V: int, E: int, F: int):
    """隨機的 2 維胞腔複形：V 個 0 胞腔、E 條邊（隨機端點）、F 個 2 胞腔沿基本閉路（或常值映射）黏上去。回傳 (edges, d1, d2)。"""
    edges = []
    while len(edges) < E:
        a, b = (int(x) for x in rng.integers(0, V, size=2))
        if a != b:
            edges.append((a, b))
    d1 = np.zeros((V, E), dtype=np.int64)
    for j, (a, b) in enumerate(edges):
        d1[a, j] -= 1
        d1[b, j] += 1
    par, tree = {}, set()                          # 生成森林（BFS），記父節點與父邊的方向
    adj = {v: [] for v in range(V)}
    for j, (a, b) in enumerate(edges):
        adj[a].append((b, j, 1))
        adj[b].append((a, j, -1))
    for root in range(V):
        if root in par:
            continue
        par[root] = None
        queue = [root]
        while queue:
            x = queue.pop(0)
            for y, j, sgn in adj[x]:
                if y not in par:
                    par[y] = (x, j, sgn)
                    tree.add(j)
                    queue.append(y)

    def path_to_root(v):
        out = {}
        while par[v] is not None:
            x, j, sgn = par[v]
            out[j] = out.get(j, 0) - sgn           # 從 v 走到 x：與邊方向 x→v 相反時記 −1
            v = x
        return out, v

    nontree = [j for j in range(E) if j not in tree]
    d2 = np.zeros((E, F), dtype=np.int64)
    for f in range(F):
        if not nontree or f % 3 == 2:              # 常值吸附映射：∂ = 0
            continue
        j = nontree[f % len(nontree)]
        a, b = edges[j]
        col = {j: 1}                               # 邊 a → b，再沿樹從 b 走回 a
        pb, _ = path_to_root(b)
        pa, _ = path_to_root(a)
        for e, c in pb.items():
            col[e] = col.get(e, 0) + c
        for e, c in pa.items():
            col[e] = col.get(e, 0) - c
        for e, c in col.items():
            d2[e, f] = c
    return edges, d1, d2


@demo("App.X", "附錄習題 3：H₀ 的秩＝1 骨架的連通分量數", pages="p. 529（附錄習題 3）")
def ex_app_3(d, V=10, E=8, F=4, seeds=(1, 2, 3, 4, 5)):
    rows, ok1, ok2, ok3 = [], True, True, True
    for sd in seeds:
        edges, d1, d2 = _random_2complex(np.random.default_rng(sd), V, E, F)
        X = AH.ChainComplex([V, E, F], {1: d1.tolist(), 2: d2.tolist()})
        X1 = AH.ChainComplex([V, E], {1: d1.tolist()})
        h0 = X.groups()[0]
        c = _union_find(V, edges)
        rows.append((sd, h0[0], c))
        ok1 &= h0[0] == c
        ok2 &= X1.groups()[0] == h0 and h0[1] == ()
        ok3 &= not (d1 @ d2).any()
    tab = d.value("(種子, rank H₀(X), 1 骨架的分支數)", rows)
    d.say("附錄習題 3：CW 複形道路連通 ⟺ 1 骨架道路連通；更精確地，道路分支 ⟷ 1 骨架的分支")
    d.say("理由：每個胞腔的閉包道路連通、而且碰到 1 骨架（胞腔逼近：道路可推到 1 骨架）；2 胞腔沿閉路黏，不會連起兩個分支")
    d.say(f"隨機例（V = {V}、E = {E}、F = {F}）：" + "；".join(f"種子 {s}：rank H₀ = {h}、分支 {c}" for s, h, c in tab))
    d.check_true("AH 的 H₀：秩＝並查集數出的 1 骨架分支數（五個隨機複形）", ok1)
    d.check_true("第二種算法：去掉 2 胞腔（只留 1 骨架）H₀ 不變，而且自由（沒有撓）", ok2)
    d.check_true("∂₁∂₂ = 0（2 胞腔沿基本閉路或常值映射黏上去）", ok3)

    @d.plot(size=(5.2, 4.6))
    def _(fig):
        ax = fig.add_subplot(1, 1, 1)
        edges, d1, d2 = _random_2complex(np.random.default_rng(seeds[0]), V, E, F)
        pos = {v: (math.cos(TAU * v / V), math.sin(TAU * v / V)) for v in range(V)}
        par = list(range(V))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        for a, b in edges:
            par[find(a)] = find(b)
        roots = sorted({find(v) for v in range(V)})
        cell_edges = {e for e in range(E) if d2[e].any()}
        for j, (a, b) in enumerate(edges):
            ax.plot(*zip(pos[a], pos[b]), color=PALETTE[1] if j in cell_edges else "0.5", lw=2.2 if j in cell_edges else 1)
        for v in range(V):
            ax.plot(*pos[v], "o", color=PALETTE[roots.index(find(v)) % 10], ms=9)
            ax.text(pos[v][0] * 1.12, pos[v][1] * 1.12, str(v), fontsize=7, ha="center", va="center")
        _square(ax)
        ax.axis("off")
        ax.set_title(f"種子 {seeds[0]}：{len(roots)} 個分支（顏色）＝rank $H_0$；紅邊＝2 胞腔的邊界", fontsize=9)
