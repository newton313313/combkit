# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/demos/ch2.py 複製；請改 hatcher_at 那份再同步。
"""
ch2.py —— 第 2 章 Homology（含 2.A、2.B、2.C）的演示（59 個）

（相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\ 為基準：數學模組 codes\\utils\\at_homology.py（AH）、codes\\utils\\at_pi1.py（AP）、
  codes\\utils\\at_cells.py（AC），演示表 notes\\plan_ch02.md §10，中文術語 notes\\plan_ch02.md §0（同構寫 ≅，「同胚」一律寫文字）。）

2.0（2）toy_holes、boundary_formula
2.1（7）delta_squares、dd_cancel、prism、sphere_homology、subdivision_diameters、smith_demo、relative_points
2.2（11）degree_preimages、antipodal_degree、cellular_surfaces、rp_cp、cube_gluings、lens、acyclic_space、euler_table、
        klein_three_ways、coefficients、mapping_tori
2.3（3）face_poset_nerve、functoriality、bar_counts
2.A（2）hurewicz_table、homotopy_square
2.B（4）sphere_complements、horned_words、hopf_squares、odd_maps
2.C（4）lefschetz_torus、lefschetz_spheres、genus3_rotation、simplicial_approx
2.E（26）習題 2.1.2、2.1.4、2.1.5、2.1.6、2.1.7、2.1.8、2.1.9、2.1.14、2.1.17、2.1.20、2.1.24、2.2.9、2.2.10、2.2.11、2.2.16、2.2.19、
        2.2.23、2.2.28、2.2.29、2.2.30、2.2.43、2.B.1、2.B.10、2.C.1、2.C.2、2.C.4

本檔自己寫、AH 還沒有的小算法（之後收進 AH）：_circle_d1（k 邊形圓的 ∂₁）、_les_relative（H(A)、H(X) 自由時由長正合序列算 H_n(X, A)）、
  _cones_complex（k 個錐沿 X 黏起來的胞腔鏈複形）、_strict_chains（Bℭ 的嚴格鏈數：容斥公式）、_weak_chains（含恆等態射的鏈數）、
  _compose_signed（帶號置換的合成）、_ext_by_smith（0 → ℤ_{p^m} → A → ℤ_{p^n} → 0 的 A：關係矩陣的 Smith 餘核）、
  _ex9_hand（習題 2.1.9 的手算鏈複形）、_rp_quot_formula（習題 2.2.19 的手算答案）、_poincare_product（Künneth 的 Poincaré 多項式乘法）、
  _order_mod_m（暴力數 H_n(X; ℤ_m) 的階）、_x1_formula（2.B 習題 1 的讀本答案）、_qmat（四元數的左乘矩陣）、_vertex_map_degree（頂點映射的度數）。
"""
import itertools
import math
import random
from fractions import Fraction

import numpy as np
from matplotlib.patches import Ellipse, Polygon

from .core import PALETTE, demo, load

AH = load("at_homology")
AP = load("at_pi1")
AC = load("at_cells")

SECTIONS = [
    ("2.0", "Homology（pp. 97–101）"),
    ("2.1", "Simplicial and Singular Homology（pp. 102–133）"),
    ("2.2", "Computations and Applications（pp. 134–159）"),
    ("2.3", "The Formal Viewpoint（pp. 160–165）"),
    ("2.A", "Homology and Fundamental Group（pp. 166–168）"),
    ("2.B", "Classical Applications（pp. 169–177）"),
    ("2.C", "Simplicial Approximation（pp. 177–184）"),
    ("2.E", "Exercises（pp. 131–133、155–159、165、176–177、184）"),
]

TAU = 2 * math.pi
ZG, O, Z2 = AH.group(1), AH.group(0), AH.group(0, (2,))
_SUP = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
_SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


# ---------------------------------------------------------------- 小工具（群的文字）
def _g(G) -> str:
    """群 (rank, torsion) → "ℤ²⊕ℤ₂"（報告用；畫圖用 AH.group_tex）。"""
    r, tor = G
    parts = ([] if r == 0 else ["ℤ" if r == 1 else "ℤ" + str(r).translate(_SUP)]) + ["ℤ" + str(t).translate(_SUB) for t in tor]
    return "⊕".join(parts) or "0"


def _gs(Gs) -> str:
    return "(" + ", ".join(_g(G) for G in Gs) + ")"


def _tex(Gs) -> str:
    return "$" + AH.hstar_tex(Gs) + "$"


def _gtex(G) -> str:
    return "$" + AH.group_tex(G) + "$"


def _pad(Gs, n) -> list:
    return list(Gs) + [O] * (n - len(Gs))


def _pow(G, k) -> tuple:
    """G^k（G 的撓只有一種係數時，不變因子就是重複 k 次）。"""
    return AH.group(G[0] * k, tuple(sorted(G[1] * k)))


# ---------------------------------------------------------------- 小工具（計算；AH 還沒有）
def _circle_d1(k) -> np.ndarray:
    """k 個頂點、k 條邊（邊 i：v_i → v_{i+1}）圍成的圓的 ∂₁。"""
    M = np.zeros((k, k), dtype=object)
    for i in range(k):
        M[(i + 1) % k, i] += 1
        M[i, i] -= 1
    return M


def _les_relative(a, x, maps) -> list:
    """長正合序列 … → H_n(A) →i_n→ H_n(X) → H_n(X, A) → H_{n−1}(A) →i_{n−1}→ …，H(A) 自由、H(X) 自由：
    H_n(X, A) ≅ coker(i_n) ⊕ ker(i_{n−1})（ker 是自由的，序列分裂）。a[n]、x[n] 是秩，maps[n] 是 x[n] × a[n] 矩陣（缺的當 0）。"""
    N = max(len(a), len(x))
    a, x = _padn(a, N), _padn(x, N)

    def M(n):
        return AH.Z(maps.get(n, np.zeros((x[n], a[n]), dtype=object)), (x[n], a[n]))

    out = []
    for n in range(N):
        if a[n] == 0 or x[n] == 0:
            cok = AH.group(x[n])
        else:
            cok = AH.cokernel(M(n), rows=x[n])
        kr = 0
        if n >= 1:
            kr = a[n - 1] - (AH.rank_Q(M(n - 1)) if a[n - 1] and x[n - 1] else 0)
        out.append(AH.group(cok[0] + kr, cok[1]))
    return out


def _padn(v, N) -> list:
    return list(v) + [0] * (N - len(v))


def _cones_complex(C, k):
    """k 個錐 CX 沿底 X 黏起來（X 的胞腔鏈複形 C）：錐 i 多一個錐點 c_i，X 的每個 m 胞腔 e 給一個 (m+1) 胞腔 ê_i；
    d(v̂_i) = v − c_i（v 是 0 胞腔），d(ê_i) = e − (∂e)^_i（m ≥ 1）。回傳 ChainComplex（∂∂ = 0 由 .check() 驗）。"""
    N = C.top
    c = [C.dim(j) for j in range(N + 1)] + [0]
    dims = [c[0] + k] + [c[j] + k * c[j - 1] for j in range(1, N + 2)]

    def off(j, i):                      # 第 j 維裡錐 i 的區塊起點
        blk = (1 if j == 0 else c[j - 1])
        return c[j] + i * blk

    ds = {}
    for j in range(1, N + 2):
        M = np.zeros((dims[j - 1], dims[j]), dtype=object)
        if c[j]:
            M[:c[j - 1], :c[j]] = C.d(j)                         # X 自己的邊界
        for i in range(k):
            for e in range(c[j - 1]):                             # ê_i，e 是 X 的 (j−1) 胞腔
                col = off(j, i) + e
                if j - 1 == 0:
                    M[e, col] += 1                                # v
                    M[off(0, i), col] -= 1                        # − c_i
                else:
                    M[e, col] += 1                                # e（X 的列）
                    Dm = C.d(j - 1)
                    for f in range(c[j - 2]):
                        if Dm[f, e]:
                            M[off(j - 1, i) + f, col] -= Dm[f, e]     # − (∂e)^_i
        ds[j] = M
    return AH.ChainComplex(dims, ds, None, f"{k} 個錐")


def _strict_chains(n, k) -> int:
    """Δⁿ 的面偏序集裡長 k+1 的嚴格鏈 X_0 ⊊ … ⊊ X_k 的個數（容斥）：每個頂點選「第幾層進來」或「不進來」，
    第 0..k 層都不能空：Σ_j (−1)^j C(k+1, j)(k+2−j)^{n+1}。"""
    return sum((-1) ** j * math.comb(k + 1, j) * (k + 2 - j) ** (n + 1) for j in range(k + 2))


def _weak_chains(n, k) -> int:
    """含恆等態射的鏈 X_0 ⊆ … ⊆ X_k（X_0 非空）：(k+2)^{n+1} − (k+1)^{n+1}。"""
    return (k + 2) ** (n + 1) - (k + 1) ** (n + 1)


def _compose_signed(p, s, q, t) -> tuple:
    """f: e_i ↦ s_i e_{p(i)}、g: e_i ↦ t_i e_{q(i)}；f∘g: e_i ↦ t_i s_{q(i)} e_{p(q(i))}。"""
    n = len(p)
    return [p[q[i]] for i in range(n)], [t[i] * s[q[i]] for i in range(n)]


def _ext_by_smith(p, m, n) -> list:
    """0 → ℤ_{p^m} = ⟨x⟩ → A → ℤ_{p^n} = ⟨ȳ⟩ → 0：A = ⟨x, y | p^m x = 0, p^n y = k x⟩（k = 0..p^m − 1 跑遍所有擴張），
    A = ℤ² / 列 (p^m, 0)、(−k, p^n) 的餘核（Smith）。回傳出現過的 (i, j)：A ≅ ℤ_{p^i} ⊕ ℤ_{p^j}（i ≤ j；i = 0 表示循環）。"""
    out = set()
    for k in range(p ** m):
        r, tor = AH.cokernel(AH.Z([[p ** m, -k], [0, p ** n]]))
        assert r == 0
        ex = sorted(int(round(math.log(t, p))) for t in tor)
        ex = [0] * (2 - len(ex)) + ex
        out.add(tuple(ex))
    return sorted(out)


def _ex9_hand(n):
    """習題 2.1.9 的手算：每維一個單形 σ_k，∂σ_k = Σ(−1)^i σ_{k−1} = σ_{k−1}（k 偶）或 0（k 奇）。"""
    return AH.ChainComplex([1] * (n + 1), {k: [[1 if k % 2 == 0 else 0]] for k in range(1, n + 1)}, None, "手算")


def _rp_quot_formula(n, m) -> list:
    """習題 2.2.19 的手算：胞腔在 0、m+1..n 維，d_{m+1} = 0、d_k = 1 + (−1)^k（k ≥ m+2）。"""
    out = [ZG] + [O] * m
    for k in range(m + 1, n + 1):
        ker = (k == m + 1) or k % 2 == 1                   # d_k = 0 ⟺ k = m+1 或 k 奇
        im2 = k + 1 <= n and (k + 1) % 2 == 0              # d_{k+1} = 2
        out.append(O if not ker else (Z2 if im2 else ZG))
    return out


def _poincare_product(r1, r2) -> list:
    """Künneth（自由情形）：Betti 數的 Poincaré 多項式相乘。"""
    out = [0] * (len(r1) + len(r2) - 1)
    for i, a in enumerate(r1):
        for j, b in enumerate(r2):
            out[i + j] += a * b
    return out


def _order_mod_m(C, n, m) -> int:
    """|H_n(C ⊗ ℤ_m)| 的暴力算法：在 (ℤ_m)^{c_n} 裡數 ker d_n，在 (ℤ_m)^{c_{n+1}} 的像裡數 Im d_{n+1}（胞腔少時才用）。"""
    cn = C.dim(n)
    if cn == 0:
        return 1
    Dn = np.array(C.d(n), dtype=np.int64) if n >= 1 and C.dim(n - 1) else np.zeros((0, cn), dtype=np.int64)
    vecs = np.array(list(itertools.product(range(m), repeat=cn)), dtype=np.int64)
    ker = int(np.sum(np.all((vecs @ Dn.T) % m == 0, axis=1))) if Dn.size else len(vecs)
    c1 = C.dim(n + 1) if n + 1 <= C.top else 0
    if c1 == 0:
        return ker
    D1 = np.array(C.d(n + 1), dtype=np.int64)
    src = np.array(list(itertools.product(range(m), repeat=c1)), dtype=np.int64)
    im = {tuple(v) for v in (src @ D1.T) % m}
    return ker // len(im)


def _x1_formula(n, k, l, disjoint) -> list:
    """2.B 習題 1 的讀本答案：H̃_i(Sⁿ − X) = ℤ 在 i = n−k−1 與 i = n−ℓ−1（相同就相加）；不交聯集在 i = n−1 再多一個 ℤ。"""
    r = [0] * (n + 1)
    r[n - k - 1] += 1
    r[n - l - 1] += 1
    if disjoint:
        r[n - 1] += 1
    return r


def _qmat(q) -> np.ndarray:
    """四元數 q = a + bi + cj + dk 的左乘矩陣 L(q)（x ↦ q·x 在基 1, i, j, k 上）。"""
    a, b, c, d = q
    return np.array([[a, -b, -c, -d], [b, a, -d, c], [c, d, a, -b], [d, -c, b, a]])


def _vertex_map_degree(g, nL) -> int:
    """K（N 邊形）→ L（nL 邊形）的頂點映射 g 的度數：沿 K 走一圈，每步在 L 上走 0 或 ±1，總和除以 nL。"""
    N = len(g)
    tot = 0
    for i in range(N):
        step = (g[(i + 1) % N] - g[i]) % nL
        tot += step if step <= nL // 2 else step - nL
    return tot // nL


# ---------------------------------------------------------------- 小工具（畫圖）
def _table(ax, rows, cols, cells, fs=9, colw=None):
    """文字表格：rows（列名）、cols（欄名）、cells[i][j]（字串，可含 $…$）。"""
    ax.axis("off")
    nr, nc = len(rows), len(cols)
    w = list(colw or [1.0] * (nc + 1))
    xs = np.concatenate([[0], np.cumsum(w)])
    ax.set_xlim(0, xs[-1])
    ax.set_ylim(nr + 1, 0)
    for j, c in enumerate(cols):
        ax.text((xs[j + 1] + xs[j + 2]) / 2, 0.5, c, ha="center", va="center", fontsize=fs, fontweight="bold")
    for i, r in enumerate(rows):
        ax.text(w[0] / 2, i + 1.5, r, ha="center", va="center", fontsize=fs, fontweight="bold")
        for j in range(nc):
            ax.text((xs[j + 1] + xs[j + 2]) / 2, i + 1.5, cells[i][j], ha="center", va="center", fontsize=fs)
    ax.plot([0, xs[-1]], [1, 1], color="k", lw=0.8)
    ax.plot([w[0], w[0]], [0, nr + 1], color="k", lw=0.8)


def _heat(ax, M, rows=None, cols=None, title=None):
    """整數矩陣的熱圖（數字寫在格子裡）。"""
    A = np.array(M, dtype=float)
    if A.ndim == 1:
        A = A[None, :]
    v = max(1.0, float(np.abs(A).max())) if A.size else 1.0
    ax.imshow(A, cmap="RdBu_r", vmin=-v, vmax=v)
    for (i, j), x in np.ndenumerate(A):
        ax.text(j, i, f"{int(x)}" if float(x).is_integer() else f"{x:.2f}", ha="center", va="center", fontsize=8)
    ax.set_xticks(range(A.shape[1]))
    ax.set_yticks(range(A.shape[0]))
    if cols is not None:
        ax.set_xticklabels(cols)
    if rows is not None:
        ax.set_yticklabels(rows)
    ax.grid(False)
    if title:
        ax.set_title(title)


def _hbars(ax, Gs, x0=0.0, width=0.8, color=PALETTE[0], label=None, text=True):
    """H_* 的條狀圖：秩（實心）＋撓係數個數（斜線），條上寫群。"""
    xs = np.arange(len(Gs)) + x0
    r = [G[0] for G in Gs]
    t = [len(G[1]) for G in Gs]
    ax.bar(xs, r, width, color=color, label=label)
    ax.bar(xs, t, width, bottom=r, color="white", edgecolor=color, hatch="//")
    if text:
        for x, G, a, b in zip(xs, Gs, r, t):
            ax.text(x, a + b + 0.05, _gtex(G), ha="center", va="bottom", fontsize=7)
    return xs


def _square(ax, kind, title=None):
    """p. 102 的正方形（SQUARE_DELTA[kind]）：邊依字母上色、箭頭，三角形 U、L。"""
    S = AH.SQUARE_DELTA[kind]
    P = {k: np.array(v) for k, v in AH.SQUARE_CORNERS.items()}
    col = {"a": PALETTE[1], "b": PALETTE[0], "c": PALETTE[2]}
    for let, s, e in S["edges"]:
        p, q = P[s], P[e]
        ax.plot(*np.stack([p, q]).T, color=col[let], lw=2)
        m, u = (p + q) / 2, (q - p) / np.linalg.norm(q - p)
        ax.annotate("", xy=m + 0.07 * u, xytext=m - 0.07 * u, arrowprops=dict(arrowstyle="-|>", color=col[let], lw=1.5))
        nrm = np.array([-u[1], u[0]])
        ax.text(*(m + 0.08 * nrm), let, color=col[let], fontsize=10, ha="center", va="center")
    for tri in ("U", "L"):
        c = np.mean([P[v] for v in S[tri]], axis=0)
        ax.text(*c, tri, fontsize=11, ha="center", va="center")
    for k, v in S["vnames"].items():
        ax.text(*(P[k] + (P[k] - 0.5) * 0.18), v, fontsize=9, ha="center", va="center")
    ax.set_aspect("equal")
    ax.set_xlim(-0.25, 1.25)
    ax.set_ylim(-0.25, 1.25)
    ax.axis("off")
    if title:
        ax.set_title(title)


def _cube(ax, kind, title=None):
    """立方體 [−1, 1]³ 與 cube_marker 的記號（−面實線、+面虛線，同色對應）。"""
    for a in itertools.product((-1, 1), repeat=3):
        for ax_i in range(3):
            if a[ax_i] == -1:
                b = list(a)
                b[ax_i] = 1
                ax.plot(*np.array([a, b]).T, color="0.6", lw=0.8)
    for i in range(3):
        p, q = AH.cube_marker(kind, i)
        ax.plot(*p.T, color=PALETTE[i], lw=2.2)
        ax.plot(*q.T, color=PALETTE[i], lw=2.2, ls="--")
    ax.set_box_aspect((1, 1, 1))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])
    if title:
        ax.set_title(title, fontsize=9)


def _tri_draw(ax, tris, color="k", lw=0.6, fill=None):
    for T in tris:
        ax.add_patch(Polygon(np.asarray(T)[:, :2], closed=True, fill=fill is not None, facecolor=fill or "none", edgecolor=color, lw=lw))
    ax.set_aspect("equal")
    ax.autoscale_view()


# ================================================================ 2.0
@demo("2.0", "玩具空間 X₁ ⊂ X₂ ⊂ X₃ ⊂ X₄ 的洞", pages="pp. 97–100")
def toy_holes(d):
    Cs = {k: AH.toy_complex(k) for k in (1, 2, 3, 4)}
    G = {k: _pad(Cs[k].groups(), 4) for k in Cs}
    rk = d.value("(rank H₁, rank H₂)", tuple((G[k][1][0], G[k][2][0]) for k in Cs))
    d.value("H_*", {f"X{k}": _gs(G[k]) for k in Cs})
    d.say("X₁：兩個頂點 x、y，四條邊 a、b、c、d 都從 x 到 y；X₂ 加 2 胞腔 A（∂A = a − b）；X₃ 再加 B（∂B = a − b）；X₄ 再加 3 胞腔 C（∂C = A − B）。")
    d.say("H₁ 數「沒被填起來的圈」：a − b、b − c、c − d 三個；A 填掉 a − b 後剩兩個；A、B 圍成一個球面 A − B（H₂ 的生成元），C 再把它填掉。")
    d.check("自己的 Smith：(rank H₁, rank H₂) = (3,0)(2,0)(2,1)(2,0)", rk, ((3, 0), (2, 0), (2, 1), (2, 0)))
    d.check("第二種算法：sympy 的秩＋不變因子 = 自己的 Smith", [_gs(Cs[k].homology_sympy()) for k in Cs], [_gs(Cs[k].groups()) for k in Cs])
    z = Cs[3].homology()[2].free_gens[0]
    d.check_true("X₃ 的 H₂ 生成元 = ±(A − B)", AH.chain_tex(z, Cs[3].name(2)) in ("A-B", "-A+B"))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        x = np.arange(4)
        ax.bar(x - 0.18, [r[0] for r in rk], 0.36, color=PALETTE[0], label="rank $H_1$")
        ax.bar(x + 0.18, [r[1] for r in rk], 0.36, color=PALETTE[1], label="rank $H_2$")
        ax.set_xticks(x)
        ax.set_xticklabels([f"$X_{k}$" for k in (1, 2, 3, 4)])
        ax.legend()
        ax.set_title("每加一塊胞腔：$H_1$ 少一個圈，或 $H_2$ 多一個／少一個球面")


@demo("2.0", "∂(ka + ℓb + mc + nd) = (k+ℓ+m+n)(y − x)", pages="p. 98")
def boundary_formula(d, k=2, l=-1, m=3, n=1):
    C = AH.toy_complex(1)
    v = AH.mm(C.d(1), AH.Z([[k, l, m, n]]).T)[:, 0]
    s = k + l + m + n
    vec = d.value("∂ 的 (x, y) 係數", tuple(int(x) for x in v))
    d.say(f"每條邊從 x 到 y：∂a = y − x，所以 ∂({k}a + {l}b + {m}c + {n}d) = {s}(y − x)；閉鏈 ⟺ 係數和為 0。")
    d.say("ker ∂ 是秩 3 的自由群，基 a − b、b − c、c − d（三個「洞」）。")
    d.check("矩陣乘法 ∂₁·(k, ℓ, m, n)ᵀ = (−s, s)", vec, (-s, s))
    basis = [[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1]]
    cyc = all(AH.is_zero(AH.mm(C.d(1), AH.Z([b]).T)) for b in basis)
    det = abs(AH.det_int(AH.Z([b[:3] for b in basis])))
    d.check("第二種算法：a−b、b−c、c−d 是閉鏈，對 (a, b, c) 座標的行列式 ±1（么模）、ker 的秩 4 − rank ∂ = 3",
            (cyc, det, 4 - AH.rank_Q(C.d(1))), (True, 1, 3))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        x0, y0 = np.array([0.0, 0.0]), np.array([1.0, 0.0])
        t = np.linspace(0, 1, 60)
        for j, (h, c, nm) in enumerate(zip((0.45, 0.15, -0.15, -0.45), (k, l, m, n), "abcd")):
            pts = np.stack([t, 4 * h * t * (1 - t)], 1)
            ax.plot(*pts.T, color=PALETTE[j], lw=2)
            ax.annotate("", xy=pts[33], xytext=pts[27], arrowprops=dict(arrowstyle="-|>", color=PALETTE[j]))
            ax.text(0.5, h + 0.06 * np.sign(h), f"{c}{nm}", color=PALETTE[j], ha="center", fontsize=10)
        ax.plot(*np.stack([x0, y0]).T, "ko")
        ax.text(-0.06, 0, "x", ha="right", va="center")
        ax.text(1.06, 0, "y", ha="left", va="center")
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"$\\partial = {s}(y - x)$；閉鏈的基 $a-b,\\ b-c,\\ c-d$")


# ================================================================ 2.1
_BOOK_BD = {"T": ("a+b-c", "a+b-c"), "RP2": ("-a+b+c", "a-b+c"), "K": ("a+b-c", "a-b+c")}
_BOOK_H = {"T": [ZG, AH.group(2), ZG], "RP2": [ZG, Z2, O], "K": [ZG, AH.group(1, (2,)), O]}


@demo("2.1", "正方形的三種黏法：T、ℝP²、K 的 ∂U、∂L 與同調", pages="pp. 102–106")
def delta_squares(d):
    bds, Hs = {}, {}
    for kind in ("T", "RP2", "K"):
        D = AH.square_delta(kind)
        nm = D.simplices[1]
        order = [nm.index(x) for x in "abc"]
        bds[kind] = tuple(AH.chain_tex([D.boundary(2)[i, c] for i in order], ["a", "b", "c"]) for c in (D.index(2, "U"), D.index(2, "L")))
        Hs[kind] = D.groups()
    d.value("(∂U, ∂L)", bds)
    d.value("H^Δ", {k: _gs(v) for k, v in Hs.items()})
    d.say("p. 102 的正方形：兩條對角線方向一樣的三角形 U、L；邊 a、b、c 的方向決定黏法。∂ 的正負號照 Σ(−1)^i 由程式算，不手抄。")
    d.say("T：∂U = ∂L = a + b − c，H₁ = ℤ²、H₂ = ℤ（U − L）；ℝP²：H₁ = ℤ₂；K：∂U − ∂L = 2a 以外還有自由的 b，H₁ = ℤ ⊕ ℤ₂。")
    d.check("書 E2.3、E2.4 的邊界式子與 H^Δ", (bds, [_gs(Hs[k]) for k in Hs]), (_BOOK_BD, [_gs(_BOOK_H[k]) for k in Hs]))
    t7, r6 = AH.DeltaComplex.simplicial(AH.TORUS7), AH.DeltaComplex.simplicial(AH.RP2_6)
    d.value("最小單純複形 (V, E, F)", (t7.counts(), r6.counts()))
    d.check("第二種算法：7 頂點環面、6 頂點 ℝP² 的單純同調 = 正方形的 Δ 同調", (_gs(t7.groups()), _gs(r6.groups())), (_gs(Hs["T"]), _gs(Hs["RP2"])))
    d.check_true("Δ 恆等式 d_i d_j = d_{j−1} d_i（三種都對）", all(AH.square_delta(k).check_identities() for k in Hs))

    @d.plot(size=(8.4, 3.4))
    def _(fig):
        for j, (kind, nm) in enumerate((("T", "環面 T"), ("RP2", "$\\mathbb{RP}^2$"), ("K", "Klein 瓶 K"))):
            ax = fig.add_subplot(1, 3, j + 1)
            _square(ax, kind, nm + "：" + _tex(Hs[kind]))


@demo("2.1", "∂∂ = 0：(n+1)n 項兩兩抵消", pages="p. 105（引理 2.1）")
def dd_cancel(d, n=3):
    T = AH.dd_terms(n)
    terms, pairs = T["terms"], T["pairs"]
    d.value("項數、配對數", (len(terms), len(pairs)))
    d.say(f"∂∂[v_0..v_{n}]：先刪 v_i 再刪 v_j 的項與先刪 v_j 再刪 v_i 的項是同一個面，正負號相反（i < j 時 (−1)^i(−1)^{{j−1}} 對 (−1)^j(−1)^i）。")
    ok_pairs = all(terms[i][0] == terms[j][0] and terms[i][1] == -terms[j][1] for i, j in pairs)
    covered = sorted(x for p in pairs for x in p) == list(range(len(terms)))
    d.check("配對數 (n+1)n/2、項數 (n+1)n", (len(terms), len(pairs)), ((n + 1) * n, (n + 1) * n // 2))
    d.check_true("每一對：同一個面、正負號相反，每一項恰在一對裡", ok_pairs and covered)
    d.check("第二種算法：fboundary 兩次 = 0（維數 1..n+2，剩下的項數）",
            [len(AH.fboundary(AH.fboundary({tuple(range(k + 1)): 1}))) for k in range(1, n + 3)], [0] * (n + 2))

    @d.plot(size=(5.4, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        for i, j in pairs:
            a, b = terms[i], terms[j]
            ax.plot([a[2], b[2]], [a[3], b[3]], color="0.7", lw=0.8, zorder=1)
        for face, sg, i, j in terms:
            ax.scatter(i, j, s=160, color=PALETTE[2] if sg > 0 else PALETTE[1], zorder=2)
            ax.text(i, j, "+" if sg > 0 else "−", color="w", ha="center", va="center", fontsize=10, zorder=3)
        ax.set_xlabel("先刪的頂點 $v_i$")
        ax.set_ylabel("後刪的頂點 $v_j$")
        ax.set_xticks(range(n + 1))
        ax.set_yticks(range(n + 1))
        ax.set_aspect("equal")
        ax.set_title(f"$\\partial\\partial[v_0..v_{n}]$：{len(terms)} 項沿對角線兩兩抵消")


@demo("2.1", "稜柱算子：Δⁿ × I 切成 n+1 塊", pages="pp. 111–113")
def prism(d, n=2, samples=200, seed=1):
    ident = d.value("∂P = W − V − P∂（k = 1..n）", [AH.prism_identity(k) for k in range(1, n + 1)])
    d.check_true("形式恆等式 ∂P(σ) = W(σ) − V(σ) − P(∂σ)（k = 1..n 維）", all(ident))
    T = AH.prism_tetra(n)
    vols = [Fraction(abs(int(round(np.linalg.det(S[1:] - S[0])))), math.factorial(n + 1)) for S in T]
    d.value("每塊體積（行列式）", [str(v) for v in vols])
    d.say(f"[v_0..v_i, w_i..w_n]（i = 0..{n}）是 Δ^{n}×I 的 {n + 1} 個 (n+1) 單形；點 (t, s) 落在 tail_{{i+1}} ≤ s ≤ tail_i 那一塊。")
    d.check("第二種算法：每塊體積 |det|/(n+1)! = 1/(n+1)!，總和 = 1/n!（= AH.prism_volumes）",
            (vols, sum(vols)), ([Fraction(1, math.factorial(n + 1))] * (n + 1), Fraction(1, math.factorial(n))))
    rng = np.random.default_rng(seed)
    hits = []
    for _ in range(samples):
        t = rng.dirichlet(np.ones(n + 1))
        s = float(rng.random())
        hits.append(AH.prism_locate_solve(t, s) == [AH.prism_locate(t, s)])
    d.check("隨機點：解方程得到的塊 = 公式的塊（只落在一塊）", sum(hits), samples)

    @d.plot(size=(6.0, 4.8))
    def _(fig):
        ax = fig.add_subplot(projection="3d")
        for j, S in enumerate(AH.prism_tetra(2)):
            c = S.mean(0)
            Q = c + 0.85 * (S - c)
            for a, b in itertools.combinations(range(4), 2):
                ax.plot(*Q[[a, b]].T, color=PALETTE[j], lw=1.5)
        ax.set_box_aspect((1, 1, 1))
        ax.set_title(f"$\\Delta^2\\times I$ 的三塊（$n = {n}$ 時每塊體積 $1/{math.factorial(n + 1)}$）")


@demo("2.1", "H̃_*(Sⁿ)：三種 Δ 結構", pages="pp. 106、114")
def sphere_homology(d, nmax=4):
    rows = []
    for n in range(1, nmax + 1):
        A, B, X = AH.simplex_boundary(n), AH.delta_sphere(n), AH.cross_polytope(n)
        rows.append((n, A.counts(), B.counts(), X.counts(),
                     A.chain_complex().reduced_groups(), B.chain_complex().reduced_groups(), X.chain_complex().reduced_groups()))
    d.value("H̃_*(Sⁿ)", {f"S{r[0]}": _gs(r[4]) for r in rows})
    d.value("單形數（∂Δ^{n+1}、兩個單形、交叉多胞形）", {f"S{r[0]}": (sum(r[1]), sum(r[2]), sum(r[3])) for r in rows})
    d.say("∂Δ^{n+1}（n+2 個頂點）、兩個 n 單形沿邊界黏（E2.5）、交叉多胞形（頂點 ±e_i）：單形數差很多，H̃ 都是 ℤ 在第 n 維。")
    d.check("∂Δ^{n+1}：H̃_i(Sⁿ) = ℤ（i = n），其餘 0", [_gs(r[4]) for r in rows], [_gs([O] * r[0] + [ZG]) for r in rows])
    d.check("第二種算法：兩個單形的結構、交叉多胞形的 H̃ 相同", [(_gs(r[5]), _gs(r[6])) for r in rows], [(_gs(r[4]), _gs(r[4])) for r in rows])
    prev = [ZG]
    ind = []
    for r in rows:
        ind.append(all(r[4][i] == prev[i - 1] for i in range(1, r[0] + 1)))
        prev = r[4]
    d.check_true("歸納（C2.14）：H̃_i(Sⁿ) ≅ H̃_{i−1}(S^{n−1})", all(ind))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        x = np.arange(1, nmax + 1)
        for j, (lab, idx) in enumerate((("$\\partial\\Delta^{n+1}$", 1), ("兩個 $n$ 單形", 2), ("交叉多胞形", 3))):
            ax.bar(x + (j - 1) * 0.27, [sum(r[idx]) for r in rows], 0.27, color=PALETTE[j], label=lab)
        ax.set_yscale("log")
        ax.set_xticks(x)
        ax.set_xticklabels([f"$S^{n}$" for n in x])
        ax.set_ylabel("單形總數")
        ax.legend()
        ax.set_title("單形數不同，$\\tilde H_*(S^n)$ 都是 $\\mathbb{Z}$ 在第 $n$ 維")


@demo("2.1", "重心細分：直徑 ≤ (n/(n+1))^k", pages="pp. 119–122")
def subdivision_diameters(d, k=4):
    di = d.value("細分 j 次的最大直徑（正三角形）", np.array(AH.subdivision_diameters(k)))
    d3 = np.array(AH.subdivision_diameters(2, np.eye(4)))
    d.value("四面體 Δ³（ℝ⁴ 的標準單形）", d3)
    d.say("每個小單形的直徑 ≤ n/(n+1) 倍：二維是 2/3。正三角形細分一次後最長的是頂點到對邊中點的一半… 實際值 1/√3。")
    d.check("數值：細分 0 次 = 1、1 次 = 1/√3", (di[0], di[1]), (1.0, 1 / math.sqrt(3)), tol=1e-12)
    d.check_true("第二種算法：上界 (2/3)^j（三角形）、(3/4)^j·diam（四面體），且嚴格遞減",
                 all(di[j] <= (2 / 3) ** j + 1e-12 for j in range(k + 1)) and all(np.diff(di) < 0)
                 and all(d3[j] <= (3 / 4) ** j * d3[0] + 1e-12 for j in range(3)))
    d.check("細分 1、2 次的小三角形數 6、36", (len(AH.subdivide([AH.EQ_TRIANGLE], 1)), len(AH.subdivide([AH.EQ_TRIANGLE], 2))), (6, 36))

    @d.plot(size=(8.0, 3.6))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        _tri_draw(ax, AH.subdivide([AH.EQ_TRIANGLE], 2), color=PALETTE[0], lw=0.5)
        _tri_draw(ax, [AH.EQ_TRIANGLE], lw=1.5)
        ax.axis("off")
        ax.set_title("細分兩次（36 塊）")
        ax2 = fig.add_subplot(1, 2, 2)
        j = np.arange(k + 1)
        ax2.semilogy(j, di, "o-", color=PALETTE[0], label="最大直徑")
        ax2.semilogy(j, (2 / 3) ** j, "--", color=PALETTE[1], label="$(2/3)^k$")
        ax2.set_xlabel("細分次數 $k$")
        ax2.legend()
        ax2.set_title("直徑 $\\to 0$")


@demo("2.1", "整數 Smith 標準形：U·A·V = D", pages="pp. 106–108（照讀本 §0 的提醒自己寫）")
def smith_demo(d, A=((2, 4, 4), (-6, 6, 12), (10, -4, -16))):
    M = AH.Z([list(r) for r in A])
    S = AH.smith(M, steps=True)
    d.value("對角", S.diag)
    d.value("步數", len(S.steps))
    d.say("列、行的交換、加倍數、變號（么模）把 A 化成對角 d₁ | d₂ | …；餘核 ℤ^m / Im A ≅ ⊕ ℤ/d_i：同調的撓係數就這樣讀出。")
    diag_ok = all(S.D[i, j] == 0 for i in range(M.shape[0]) for j in range(M.shape[1]) if i != j)
    div_ok = all(S.diag[i + 1] % S.diag[i] == 0 for i in range(len(S.diag) - 1) if S.diag[i])
    d.check_true("U·A·V = D、|det U| = |det V| = 1、D 對角且 d_i | d_{i+1}",
                 (AH.mm(AH.mm(S.U, M), S.V) == S.D).all() and abs(AH.det_int(S.U)) == 1 == abs(AH.det_int(S.V)) and diag_ok and div_ok)
    d.check("第二種算法：sympy 的 smith_normal_form（取絕對值）", S.diag, AH.smith_sympy_diag(M))
    if M.shape[0] == M.shape[1]:
        d.check("|det A| = Π d_i（Bareiss）", abs(AH.det_int(M)), math.prod(S.diag))

    @d.plot(size=(7.6, 3.4))
    def _(fig):
        _heat(fig.add_subplot(1, 2, 1), M, title="A")
        _heat(fig.add_subplot(1, 2, 2), S.D, title=f"D（{len(S.steps)} 步）")


@demo("2.1", "相對同調 H_*(S², k 點)、H_*(T², k 點)", pages="pp. 115–117；習題 2.1.17(a)")
def relative_points(d, k=3):
    Cs = AH.ChainComplex([k, k, 2], {1: _circle_d1(k), 2: AH.Z([[1, -1]] * k)}, None, "S2")
    Ct = AH.ChainComplex([k, k + 1, 1], {1: np.hstack([_circle_d1(k), np.zeros((k, 1), dtype=object)]),
                                         2: AH.Z([[0]] * (k + 1))}, None, "T2")
    sub = {0: list(range(k))}
    Rs, Rt = Cs.relative(sub).groups(), Ct.relative(sub).groups()
    d.value("H_*(S², A)", _gs(Rs))
    d.value("H_*(T², A)", _gs(Rt))
    d.say(f"S²：赤道上 {k} 個點、{k} 條邊、兩個半球；T²：a 圈分成 {k} 段，b 一條。A = 這 {k} 個頂點，相對鏈複形 C(X)/C(A) 把它們刪掉。")
    d.check("相對胞腔鏈複形：(0, ℤ^{k−1}, ℤ) 與 (0, ℤ^{k+1}, ℤ)", (_gs(Rs), _gs(Rt)),
            (_gs([O, AH.group(k - 1), ZG]), _gs([O, AH.group(k + 1), ZG])))
    ones = {0: [[1] * k]}
    Ls, Lt = _les_relative([k], [1, 0, 1], ones), _les_relative([k], [1, 2, 1], ones)
    d.check("第二種算法：長正合序列 H_n(X, A) ≅ coker(i_n) ⊕ ker(i_{n−1})", (_gs(Ls), _gs(Lt)), (_gs(Rs), _gs(Rt)))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ks = np.arange(1, 7)
        ax.plot(ks, ks - 1, "o-", color=PALETTE[0], label="rank $H_1(S^2, A)$ $= k-1$")
        ax.plot(ks, ks + 1, "s-", color=PALETTE[1], label="rank $H_1(T^2, A)$ $= k+1$")
        ax.axvline(k, color="0.6", ls=":")
        ax.set_xlabel("點數 $k$")
        ax.legend()
        ax.set_title("$H_1(X, A)$：$\\tilde H_0(A)$ 的 $k-1$ 個加上 $H_1(X)$")


# ================================================================ 2.2
@demo("2.2", "局部度數：z^k 與擺動映射", pages="pp. 135–136")
def degree_preimages(d, k=3):
    Y = AH.WIGGLE_Y
    pre, pw = AH.preimages(AH.zk(k), Y), AH.preimages(AH.WIGGLE, Y)
    d.value("z^k 的原像（θ, 局部度數）", [(round(x, 4), s) for x, s in pre])
    d.value("擺動映射的局部度數", [s for _, s in pw])
    d.say("正則值 y 的原像 x_i 各有局部度數 ±1（導數的正負號），deg f = Σ deg f|x_i（P2.30）。擺動映射在 y 上方來回：+1 − 1 + 1 = 1。")
    d.check("原像＋導數正負號：z^k 有 |k| 個、和 = k；擺動映射和 = 1 且有 −1",
            (len(pre), sum(s for _, s in pre), sum(s for _, s in pw), -1 in [s for _, s in pw]), (abs(k), k, 1, True))
    d.check("第二種算法：提升的總增量／2π、展開角度",
            (AH.circle_degree(AH.zk(k)), AH.circle_degree_unwrap(AH.zk(k)), AH.circle_degree(AH.WIGGLE), AH.circle_degree_unwrap(AH.WIGGLE)),
            (k, k, 1, 1))
    d.check_true("每個原像真的映到 y（mod 2π）",
                 all(abs(((F(x) - Y) / TAU) - round((F(x) - Y) / TAU)) < 1e-8 for F, P in ((AH.zk(k), pre), (AH.WIGGLE, pw)) for x, _ in P))

    @d.plot(size=(8.0, 3.6))
    def _(fig):
        th = np.linspace(0, TAU, 600)
        for j, (F, P, nm) in enumerate(((AH.zk(k), pre, f"$z^{{{k}}}$"), (AH.WIGGLE, pw, "擺動映射"))):
            ax = fig.add_subplot(1, 2, j + 1)
            vals = np.array([F(t) for t in th])
            ax.plot(th, vals, color=PALETTE[0])
            for m in range(int(np.floor(vals.min() / TAU)) - 1, int(np.ceil(vals.max() / TAU)) + 1):
                ax.axhline(Y + TAU * m, color="0.75", lw=0.7)
            for x, s in P:
                ax.plot(x, F(x), "o", color=PALETTE[2] if s > 0 else PALETTE[1])
            ax.set_xlabel("$\\theta$")
            ax.set_title(nm + f"：$\\deg = {sum(s for _, s in P)}$")


@demo("2.2", "deg(−𝟙) = (−1)^{n+1}、反射與帶號置換", pages="pp. 134–135")
def antipodal_degree(d, n=3, seed=2):
    rng = random.Random(seed)
    rows, ok2 = [], []
    for m in range(1, n + 1):
        ident = list(range(m + 1))
        cases = [("−𝟙", ident, [-1] * (m + 1)), ("反射", ident, [-1] + [1] * m), ("交換兩軸", [1, 0] + ident[2:], [1] * (m + 1))]
        p = ident[:]
        rng.shuffle(p)
        cases.append(("隨機", p, [rng.choice((-1, 1)) for _ in range(m + 1)]))
        degs = [AH.chain_degree(m, pp, sg) for _, pp, sg in cases]
        dets = [AH.signed_perm_det(pp, sg) for _, pp, sg in cases]
        rows.append(degs)
        ok2.append(degs == dets)
    d.value("各 Sⁿ 的度數（−𝟙、反射、交換、隨機）", rows)
    d.say("交叉多胞形 Sⁿ 上的帶號置換是單純映射：直接在 H_n 的生成元（所有面帶正負號的和）上算 f_♯z = (deg)·z。")
    d.check("鏈映射在 H_n 生成元上：deg(−𝟙) = (−1)^{n+1}、反射 −1、交換 −1", [r[:3] for r in rows],
            [[(-1) ** (m + 1), -1, -1] for m in range(1, n + 1)])
    d.check_true("第二種算法：度數 = 線性映射行列式的正負號（含隨機帶號置換）", all(ok2))

    @d.plot(size=(6.4, 3.0))
    def _(fig):
        ax = fig.add_subplot()
        _table(ax, [f"$S^{m}$" for m in range(1, n + 1)], ["$-\\mathbb{1}$", "反射", "交換兩軸", "隨機"],
               [[f"{x:+d}" for x in r] for r in rows])
        ax.set_title("度數 = 行列式的正負號")


@demo("2.2", "胞腔同調：M_g 與 N_g 的 d₂ = 指數和", pages="pp. 140–141")
def cellular_surfaces(d, g=2):
    g = max(1, g)
    M, N = AH.cw_surface(g), AH.cw_nonorientable(g)
    rM, rN = AP.surface_relator(g), AP.nonorientable_relator(g)
    gM, gN = AP.surface_gens(g), "abcdefgh"[:g]
    d.value("H_*(M_g)、H_*(N_g)", (_gs(M.groups()), _gs(N.groups())))
    d.say(f"一個 0 胞腔、每個字母一個 1 胞腔、一個 2 胞腔沿 {rM}（或 {rN}）黏；胞腔邊界公式：d₂ 的係數是字母的指數和。")
    exp_ok = [int(x) for x in M.d(2)[:, 0]] == [AP.exp_sum(rM, x) for x in gM] and \
        [int(x) for x in N.d(2)[:, 0]] == [AP.exp_sum(rN, x) for x in gN]
    d.check_true("d₂ = 指數和（M_g 全 0，N_g 全 2）", exp_ok)
    d.check("胞腔同調：M_g = (ℤ, ℤ^{2g}, ℤ)、N_g = (ℤ, ℤ^{g−1}⊕ℤ₂, 0)", (_gs(M.groups()), _gs(N.groups())),
            (_gs([ZG, AH.group(2 * g), ZG]), _gs([ZG, AH.group(g - 1, (2,)), O])))
    abM, abN = AP.abelianize([rM], gM), AP.abelianize([rN], gN)
    d.check("第二種算法：π₁ 的交換化（AP，sympy）= H₁", (_g(AH.group(abM[0], tuple(abM[1]))), _g(AH.group(abN[0], tuple(abN[1])))),
            (_g(M.groups()[1]), _g(N.groups()[1])))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        gs = np.arange(1, 6)
        ax.bar(gs - 0.18, [2 * h for h in gs], 0.36, color=PALETTE[0], label="rank $H_1(M_g)$")
        ax.bar(gs + 0.18, [h - 1 for h in gs], 0.36, color=PALETTE[1], label="rank $H_1(N_g)$（另有 $\\mathbb{Z}_2$）")
        ax.set_xlabel("$g$")
        ax.legend()
        ax.set_title(f"$H_*(M_{g})$ = {_tex(M.groups())}，$H_*(N_{g})$ = {_tex(N.groups())}")


@demo("2.2", "ℝPⁿ 與 ℂPⁿ 的胞腔同調", pages="pp. 140–144")
def rp_cp(d, n=4):
    R, C = AH.cw_rp(n).groups(), AH.cw_cp(n).groups()
    d.value("H_*(ℝPⁿ)", _gs(R))
    d.value("H_*(ℂPⁿ)", _gs(C))
    d.say("ℝPⁿ：每維一個胞腔，d_k = 1 + (−1)^k（0 或 2）；ℂPⁿ：胞腔只在偶數維，d 全是 0。")
    expR = [ZG] + [Z2 if (j % 2 == 1 and j < n) else (ZG if j == n and n % 2 == 1 else O) for j in range(1, n + 1)]
    expC = [ZG if j % 2 == 0 else O for j in range(2 * n + 1)]
    d.check("胞腔：ℝPⁿ 奇數維 ℤ₂（頂維 n 奇時 ℤ）、ℂPⁿ 偶數維 ℤ", (_gs(R), _gs(C)), (_gs(expR), _gs(expC)))
    mm_ = min(n, 4)
    d.check("第二種算法：交叉多胞形的商（對蹠全黏，n ≤ 4）的 Δ 同調 = 胞腔",
            [_gs(AH.cross_polytope(m, "rp").groups()) for m in range(1, mm_ + 1)], [_gs(AH.cw_rp(m).groups()) for m in range(1, mm_ + 1)])
    d.check("χ：胞腔數 = AC 的 χ，χ(ℂPⁿ) = n + 1", (AH.cw_rp(n).chi_cells(), AH.cw_cp(n).chi_cells()), (AC.rp(n).chi, n + 1))

    @d.plot(size=(8.0, 3.4))
    def _(fig):
        for j, (G, nm) in enumerate(((R, f"$\\mathbb{{RP}}^{n}$"), (C, f"$\\mathbb{{CP}}^{n}$"))):
            ax = fig.add_subplot(1, 2, j + 1)
            xs = _hbars(ax, G, color=PALETTE[j])
            ax.set_xticks(xs)
            ax.set_ylim(0, 1.6)
            ax.set_title(nm)


@demo("2.2", "立方體對面相黏：T³、K × S¹、四分之一扭轉", pages="pp. 142–143；習題 2.2.11")
def cube_gluings(d):
    T3, KS, Q = AH.cube_complex("T3"), AH.cube_complex("KxS1"), AH.cube_complex("quarter")
    S1 = AH.cw_circle()
    d.value("H_*", {"T3": _gs(T3.groups()), "KxS1": _gs(KS.groups()), "quarter": _gs(Q.groups())})
    d.say("黏貼映射 M_i（三個面對）自動算頂點、邊的黏合類，d₂(F_i) = +面一圈的邊，d₃ = Σ(1 + ε_i)F_i（−面帶著向外定向黏到 +面的正負號）。")
    d.check("黏貼映射自動算：T³ = (ℤ, ℤ³, ℤ³, ℤ)、K×S¹ = (ℤ, ℤ²⊕ℤ₂, ℤ⊕ℤ₂, 0)、四分之一扭轉 = (ℤ, ℤ₂², 0, ℤ)",
            (_gs(T3.groups()), _gs(KS.groups()), _gs(Q.groups())),
            (_gs([ZG, AH.group(3), AH.group(3), ZG]), _gs([ZG, AH.group(2, (2,)), AH.group(1, (2,)), O]), _gs([ZG, AH.group(0, (2, 2)), O, ZG])))
    d.check("第二種算法：Künneth（積的鏈複形 S¹⊗S¹⊗S¹、K⊗S¹）", (_gs(S1.tensor(S1).tensor(S1).groups()), _gs(AH.cw_klein().tensor(S1).groups())),
            (_gs(T3.groups()), _gs(KS.groups())))
    q8 = AH.hurewicz(*AH.PRES_Q8)[0]
    d.check("四分之一扭轉：H₁ = Q₈ 的交換化、|Q₈| = 8（Todd–Coxeter）、χ = 0",
            (_g(q8), AP.coset_enumerate(AH.PRES_Q8[1], "ab")[0], T3.chi_cells(), KS.chi_cells(), Q.chi_cells()), (_g(Q.groups()[1]), 8, 0, 0, 0))

    @d.plot(size=(9.0, 3.4))
    def _(fig):
        for j, (kind, nm) in enumerate((("T3", "$T^3$"), ("KxS1", "$K\\times S^1$"), ("quarter", "四分之一扭轉"))):
            ax = fig.add_subplot(1, 3, j + 1, projection="3d")
            _cube(ax, kind, nm)


@demo("2.2", "透鏡空間 L_m：同調、同胚類、同倫類", pages="pp. 144–146")
def lens(d, m=7):
    L, L5 = AH.cw_lens(m, 2).groups(), AH.cw_lens(m, 3).groups()
    Dx = AH.ex8(m).groups()
    hom, htp = AH.lens_classes(m), AH.lens_homotopy_classes(m)
    d.value("H_*(L_m)（3 維、5 維）", (_gs(L), _gs(L5)))
    d.value("同胚類（Reidemeister）", hom)
    d.value("同倫類（ℓ ≡ ±k²ℓ'）", htp)
    d.say(f"L_m(ℓ_1, …, ℓ_n)：胞腔每維一個，d 交錯 0、m（E2.43）。m = {m} 的 3 維透鏡 L_{{ℓ/m}} 由 ℓ 決定：同胚 ⟺ ℓ' ≡ ±ℓ^{{±1}}，同倫 ⟺ ℓ ≡ ±k²ℓ'。")
    d.check("胞腔：(ℤ, ℤ_m, 0, ℤ)、5 維 (ℤ, ℤ_m, 0, ℤ_m, 0, ℤ)", (_gs(L), _gs(L5)),
            (_gs([ZG, AH.group(0, (m,)), O, ZG]), _gs([ZG, AH.group(0, (m,)), O, AH.group(0, (m,)), O, ZG])))
    d.check("第二種算法：習題 2.1.8 的 Δ-複形（m 個四面體繞一圈）", _gs(Dx), _gs(L))
    refine = all(any(set(c) <= set(h) for h in htp) for c in hom)
    d.check_true("同胚類細分同倫類（每個同胚類落在某個同倫類裡）", refine)

    @d.plot(size=(6.4, 4.0))
    def _(fig):
        ax = fig.add_subplot()
        th = TAU * np.arange(m) / m
        ax.plot(np.cos(np.linspace(0, TAU, 200)), np.sin(np.linspace(0, TAU, 200)), color="0.6")
        for j, l in enumerate((1, 2)):
            r = 1 - 0.18 * j
            for t in th:
                t2 = AH.lens_partner(m, l, t)
                ax.annotate("", xy=(r * math.cos(t2), r * math.sin(t2)), xytext=(r * math.cos(t), r * math.sin(t)),
                            arrowprops=dict(arrowstyle="->", color=PALETTE[j], lw=1, connectionstyle="arc3,rad=0.25"))
        ax.plot(np.cos(th), np.sin(th), "ko", ms=4)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"$L_{{\\ell/{m}}}$：上面 $\\theta$ 黏到下面 $\\theta+2\\pi\\ell/{m}$（藍 $\\ell=1$、紅 $\\ell=2$）；同胚類 {len(hom)}、同倫類 {len(htp)}",
                     fontsize=9)


@demo("2.2", "零調空間（E2.38）：H̃ = 0 但 π₁ 有 120 個元素", pages="pp. 142–143")
def acyclic_space(d):
    Ac = AH.cw_acyclic()
    D2 = Ac.d(2)
    det = d.value("det d₂", AH.det_int(D2))
    d.value("關係子", AH.ACYCLIC_RELATORS)
    d.say("兩個 1 胞腔 a、b，兩個 2 胞腔沿 a⁵b⁻³、b³(ab)⁻² 黏：d₂ 是 2×2 的指數和矩陣，行列式 ±1 ⟹ H₁ = H₂ = 0。")
    d.check("d₂ = [[5, −2], [−3, 1]]、det = −1、H_* = (ℤ, 0, 0)", ([[int(x) for x in r] for r in D2], det, _gs(Ac.groups())),
            ([[5, -2], [-3, 1]], -1, _gs([ZG, O, O])))
    ab = AP.abelianize(AH.ACYCLIC_RELATORS, "ab")
    d.check("第二種算法：π₁ 的交換化 = 0，Todd–Coxeter 數出 |π₁| = 120（二元二十面體群）",
            (ab[0], list(ab[1]), AP.coset_enumerate(AH.ACYCLIC_RELATORS, "ab")[0]), (0, [], 120))

    @d.plot(size=(6.0, 3.4))
    def _(fig):
        _heat(fig.add_subplot(1, 2, 1), D2, rows=["a", "b"], cols=["$e^2_1$", "$e^2_2$"], title=f"$d_2$，det = {det}")
        ax = fig.add_subplot(1, 2, 2)
        ax.axis("off")
        ax.text(0.5, 0.6, "$a^5b^{-3}$\n$b^3(ab)^{-2}$", ha="center", va="center", fontsize=13)
        ax.text(0.5, 0.2, "$|\\pi_1| = 120$，$\\pi_1^{ab} = 0$", ha="center", fontsize=10)


@demo("2.2", "Euler 示性數：胞腔數 vs Betti 數", pages="p. 146（T2.44）")
def euler_table(d):
    sp = [("S²", AH.cw_sphere(2), AC.sphere(2).chi), ("T²", AH.cw_surface(1), AC.surface(1).chi), ("M₃", AH.cw_surface(3), AC.surface(3).chi),
          ("N₃", AH.cw_nonorientable(3), AC.nonorientable(3).chi), ("ℝP⁴", AH.cw_rp(4), AC.rp(4).chi), ("ℂP³", AH.cw_cp(3), AC.cp(3).chi),
          ("L₅", AH.cw_lens(5, 2), None), ("T³", AH.cube_complex("T3"), None), ("K×S¹", AH.cube_complex("KxS1"), None),
          ("零調", AH.cw_acyclic(), None)]
    cells = d.value("χ（胞腔數）", {nm: C.chi_cells() for nm, C, _ in sp})
    betti = {nm: C.chi_betti() for nm, C, _ in sp}
    d.say("χ = Σ(−1)^n c_n = Σ(−1)^n rank H_n：撓不影響 χ，胞腔怎麼切都一樣。")
    d.check("胞腔數：AC（第 0 章）的 χ", [cells[nm] for nm, _, a in sp if a is not None], [a for _, _, a in sp if a is not None])
    d.check("第二種算法：Betti 數的交錯和 = 胞腔數的交錯和", betti, cells)
    pairs = [(g, h) for g in range(0, 6) for h in range(1, 11) if AC.surface(g).chi == AC.nonorientable(h).chi]
    d.check("χ(M_g) = χ(N_h) ⟺ h = 2g", pairs, [(g, 2 * g) for g in range(1, 6)])

    @d.plot(size=(7.2, 3.6))
    def _(fig):
        ax = fig.add_subplot()
        nms = [nm for nm, _, _ in sp]
        ax.bar(range(len(nms)), [cells[x] for x in nms], color=[PALETTE[2] if cells[x] >= 0 else PALETTE[1] for x in nms])
        ax.set_xticks(range(len(nms)))
        ax.set_xticklabels(nms)
        ax.axhline(0, color="k", lw=0.8)
        ax.set_title("χ：胞腔交錯和 = Betti 交錯和")


@demo("2.2", "Klein 瓶三種算法：Δ、胞腔、Mayer–Vietoris", pages="pp. 102、149–150（E2.47）")
def klein_three_ways(d):
    GD, GC = AH.square_delta("K").groups(), AH.cw_klein().groups()
    km = AH.klein_mv()
    d.value("Δ、胞腔", (_gs(GD), _gs(GC)))
    d.value("MV：Φ(1)", km["phi"])
    d.say("MV：K = 兩條 Möbius 帶 A ∪ B，A ∩ B 是環帶；H₁(A∩B) = ℤ → H₁(A) ⊕ H₁(B) = ℤ²，1 ↦ (2, −2)（環帶的核心繞 Möbius 中心兩圈）。")
    d.say("H₁(K) = coker Φ = ℤ²/⟨(2, −2)⟩ ≅ ℤ ⊕ ℤ₂；H₂(K) = ker Φ = 0。")
    d.check("Δ（正方形）= 胞腔（一個 0 胞腔、a、b、d₂ = (0, 2)）= (ℤ, ℤ⊕ℤ₂, 0)", (_gs(GD), _gs(GC)), (_gs(_BOOK_H["K"]),) * 2)
    phi = AH.Z([[x] for x in km["phi"]])
    d.check("第二種算法：MV 的 Φ(1) = (2, −2)，coker Φ = ℤ⊕ℤ₂、ker Φ = 0",
            (km["phi"], _g(AH.cokernel(phi)), 1 - AH.rank_Q(phi), _g(km["H1"]), _g(km["H2"])), ((2, -2), _g(GD[1]), 0, _g(GD[1]), "0"))

    @d.plot(size=(6.4, 3.6))
    def _(fig):
        _square(fig.add_subplot(1, 2, 1), "K", "K 的 Δ 結構")
        ax = fig.add_subplot(1, 2, 2)
        ax.axis("off")
        ax.text(0.5, 0.7, "$\\Phi: \\mathbb{Z} \\to \\mathbb{Z}^2$\n$1 \\mapsto (2, -2)$", ha="center", va="center", fontsize=12)
        ax.text(0.5, 0.25, "$H_1(K) = \\mathbb{Z}\\oplus\\mathbb{Z}_2$", ha="center", fontsize=12)


@demo("2.2", "係數：ℤ_p 與 ℚ 係數的同調", pages="pp. 153–155")
def coefficients(d, p=2):
    sp = [("ℝP³", AH.cw_rp(3)), ("ℝP⁵", AH.cw_rp(5)), ("K", AH.cw_klein()), ("L₆", AH.cw_lens(6, 2)), ("M(ℤ₄,2)", AH.cw_moore(4, 2)),
          ("N₃", AH.cw_nonorientable(3)), ("習題 6", AH.ex6(3).chain_complex())]
    gf = {nm: C.dims_mod_p(p) for nm, C in sp}
    fo = {nm: [len(x) for x in AH.coeff_formula(C.groups(), p)] for nm, C in sp}
    d.value(f"dim H_n(X; ℤ_{p})", gf)
    d.say("H_n(X; ℤ_p) = ℤ_p^{b_n} ⊕（H_n 裡 p | d 的 ℤ_d 各給一個 ℤ_p）⊕（H_{n−1} 裡的也各給一個）：撓在兩個維數都看得到。")
    d.check(f"GF({p}) 上的秩（直接對 d_n mod {p} 消去）= 習題 43(c) 公式", gf, fo)
    d.check("第二種算法：ℚ 係數的維數 = H_n 的秩（Betti 數）", [C.dims_Q() for _, C in sp], [[r for r, _ in C.groups()] for _, C in sp])

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        C = AH.cw_rp(5)
        x = np.arange(6)
        ax.bar(x - 0.2, C.dims_mod_p(p), 0.4, color=PALETTE[0], label=f"$\\mathbb{{Z}}_{p}$ 係數")
        ax.bar(x + 0.2, C.dims_Q(), 0.4, color=PALETTE[1], label="$\\mathbb{Q}$ 係數")
        ax.set_xticks(x)
        ax.set_xticklabels([f"$H_{j}$" for j in x])
        ax.legend()
        ax.set_title(f"$\\mathbb{{RP}}^5$：$\\mathbb{{Z}}_{p}$ 與 $\\mathbb{{Q}}$ 係數的維數")


@demo("2.2", "映射環面 T_f：S¹ 上度數 k 的映射", pages="pp. 151–152（E2.48）")
def mapping_tori(d, ks=(1, -1, 2, 3, -2)):
    S1 = AH.cw_circle()
    rows = []
    for k in ks:
        f = {0: [[1]], 1: [[k]]}
        rows.append((k, AH.mapping_torus(S1, f).groups(), AH.mapping_torus_les(S1, f)))
    d.value("H_*(T_f)", {k: _gs(G) for k, G, _ in rows})
    d.say("T_f = X × I /(x, 0) ~ (f(x), 1)：胞腔鏈複形＝錐的鏈複形；長正合序列給 H_n(T_f) = coker(𝟙 − f_*) ⊕ ker(𝟙 − f_* on H_{n−1})。")
    d.say("S¹ 上度數 k：H₁ = ℤ ⊕ ℤ_{|1−k|}（k = 1 時 ℤ²，環面）、H₂ = ℤ 只在 k = 1；k = −1 就是 Klein 瓶。")
    exp = [[ZG, AH.group(2), ZG] if k == 1 else [ZG, AH.group(1, (abs(1 - k),) if abs(1 - k) > 1 else ()), O] for k, _, _ in rows]
    d.check("錐的鏈複形 = 公式", [_gs(G) for _, G, _ in rows], [_gs(e) for e in exp])
    d.check("第二種算法：長正合序列（coker ⊕ ker）", [_gs(L) for _, _, L in rows], [_gs(G) for _, G, _ in rows])
    d.check("k = −1 的 T_f = Klein 瓶（胞腔）", _gs(AH.mapping_torus(S1, {0: [[1]], 1: [[-1]]}).groups()), _gs(AH.cw_klein().groups()))

    @d.plot(size=(6.0, 3.2))
    def _(fig):
        ax = fig.add_subplot()
        _table(ax, [f"k = {k}" for k, _, _ in rows], ["$H_0$", "$H_1$", "$H_2$"], [[_gtex(x) for x in _pad(G, 3)] for _, G, _ in rows])
        ax.set_title("$S^1$ 上度數 $k$ 的映射環面")


# ================================================================ 2.3
@demo("2.3", "面偏序集的神經 Bℭ = 重心細分", pages="pp. 162–163")
def face_poset_nerve(d, n=2):
    P = AH.face_poset(n)
    strict = d.value("嚴格鏈的個數（k = 0..n）", tuple(AH.nerve_counts(P, k) for k in range(n + 1)))
    sd = AH.barycentric([tuple(range(n + 1))]).counts()
    weak = d.value("含恆等態射（k = 0..2）", tuple(AH.nerve_counts(P, k, strict=False) for k in range(3)))
    d.say("Δⁿ 的面（非空頂點子集）依包含成一個範疇；Bℭ 的 k 單形是長 k+1 的態射串。只數嚴格的鏈就是重心細分。")
    d.check("嚴格鏈計數 = barycentric 的單形數", strict, sd)
    d.check("第二種算法：容斥公式 Σ_j (−1)^j C(k+1, j)(k+2−j)^{n+1}", strict, tuple(_strict_chains(n, k) for k in range(n + 1)))
    d.check("含恆等態射：(k+2)^{n+1} − (k+1)^{n+1}", weak, tuple(_weak_chains(n, k) for k in range(3)))

    @d.plot(size=(5.4, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        _tri_draw(ax, AH.subdivide([AH.EQ_TRIANGLE], 1), color=PALETTE[0], lw=1)
        T = AH.EQ_TRIANGLE
        for S in itertools.chain.from_iterable(itertools.combinations(range(3), r) for r in (1, 2, 3)):
            c = T[list(S)].mean(0)
            ax.plot(*c, "o", color=PALETTE[len(S)], ms=6)
            ax.text(c[0], c[1] - 0.06, "".join(str(i) for i in S), ha="center", fontsize=8)
        ax.axis("off")
        ax.set_title(f"$B\\mathcal{{C}}(\\Delta^2)$：{sd[0]} 點、{sd[1]} 邊、{sd[2]} 三角形")


@demo("2.3", "函子性 (fg)_* = f_* g_*：交叉多胞形上的帶號置換", pages="pp. 162–163")
def functoriality(d, n=2, seed=3):
    rng = random.Random(seed)
    p, q = list(range(n + 1)), list(range(n + 1))
    rng.shuffle(p)
    rng.shuffle(q)
    s, t = [rng.choice((-1, 1)) for _ in range(n + 1)], [rng.choice((-1, 1)) for _ in range(n + 1)]
    r, u = _compose_signed(p, s, q, t)
    Mf, Mg, Mfg = AH.cross_map(n, p, s), AH.cross_map(n, q, t), AH.cross_map(n, r, u)
    degs = d.value("deg f、deg g、deg fg", (AH.chain_degree(n, p, s), AH.chain_degree(n, q, t), AH.chain_degree(n, r, u)))
    d.say("f、g 是交叉多胞形 Sⁿ 上的單純映射，鏈映射 f_♯ 在每個 C_k 上是置換矩陣帶正負號；(fg)_♯ = f_♯g_♯，所以在 H_n 上 deg(fg) = deg f · deg g。")
    d.check_true("鏈映射：f_♯ g_♯ = (fg)_♯（每一維），且 deg(fg) = deg f · deg g",
                 all((AH.mm(Mf[k], Mg[k]) == Mfg[k]).all() for k in Mf) and degs[2] == degs[0] * degs[1])
    dets = (AH.signed_perm_det(p, s), AH.signed_perm_det(q, t), AH.signed_perm_det(r, u))
    d.check("第二種算法：行列式相乘 det(fg) = det f · det g，且 = 度數", (dets[2], dets[0] * dets[1], dets), (degs[2], degs[2], degs))

    @d.plot(size=(9.0, 3.4))
    def _(fig):
        for j, (M, nm) in enumerate(((Mf[n], "$f_\\sharp$"), (Mg[n], "$g_\\sharp$"), (Mfg[n], "$(fg)_\\sharp$"))):
            _heat(fig.add_subplot(1, 3, j + 1), M, title=f"{nm} 在 $C_{n}$ 上（deg {AH.chain_degree(n, *((p, s), (q, t), (r, u))[j])}）")


@demo("2.3", "一個物件的範疇 ℤ_m：Bℤ_m 的單形數 mⁿ", pages="p. 163（E1B.7）")
def bar_counts(d, m=3, nmax=4):
    brute = d.value("可合成的 n 串（暴力）", [sum(1 for _ in itertools.product(range(m), repeat=k)) for k in range(1, nmax + 1)])
    bar = [len(AP.bar_simplices(m, k)) for k in range(1, nmax + 1)]
    d.say(f"ℤ_{m} 看成一個物件、{m} 個態射的範疇：任兩個態射都能合成，所以長 n 的串 [g₁|…|g_n] 有 {m}ⁿ 個；Bℤ_m = K(ℤ_m, 1)。")
    d.check("可合成的串的個數 = mⁿ", brute, [m ** k for k in range(1, nmax + 1)])
    d.check("第二種算法：AP.bar_simplices 的個數", bar, brute)
    dd = all(AP.bar_boundary(AP.bar_boundary({s: 1}, m), m) == {} for s in AP.bar_simplices(m, 3))
    d.check_true("bar 複形的 ∂∂ = 0（所有 3 單形）", dd)

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ks = np.arange(1, nmax + 1)
        for j, mm_ in enumerate((2, 3, 5)):
            ax.semilogy(ks, [mm_ ** k for k in ks], "o-", color=PALETTE[j], label=f"$m = {mm_}$")
        ax.set_xlabel("$n$")
        ax.legend()
        ax.set_title("$B\\mathbb{Z}_m$ 的 $n$ 維單形數 $m^n$")


# ================================================================ 2.A
@demo("2.A", "H₁ = π₁ 的交換化（Hurewicz）", pages="pp. 166–168（T2A.1）")
def hurewicz_table(d):
    cases = [(f"M{g}", AP.surface_gens(g), [AP.surface_relator(g)]) for g in (1, 2, 3)] + \
            [(f"N{h}", "abc"[:h], [AP.nonorientable_relator(h)]) for h in (1, 2, 3)] + \
            [(k, *AP.PRESENTATIONS[k][:2]) for k in ("Z3", "Z5", "Z2xZ2", "Q8", "D8", "B(2,3)")] + [("零調", "ab", AH.ACYCLIC_RELATORS)]
    ab = []
    for _, gens, rels in cases:
        r, tor = AP.abelianize(rels, gens)
        ab.append(AH.group(r, tuple(tor)))
    h1 = [AH.cw_presentation(gens, rels).groups()[1] for _, gens, rels in cases]
    d.value("π₁^ab", {nm: _g(G) for (nm, _, _), G in zip(cases, ab)})
    d.say("群表示 ⟨gens | rels⟩ 的 2 維胞腔複形 X：π₁(X) 是這個群，H₁(X) = d₂ 的餘核 = 交換化（指數和矩陣）。")
    d.check("AP 交換化：M_g → ℤ^{2g}、N_h → ℤ^{h−1}⊕ℤ₂", [_g(G) for G in ab[:6]],
            [_g(AH.group(2 * g)) for g in (1, 2, 3)] + [_g(AH.group(h - 1, (2,))) for h in (1, 2, 3)])
    d.check("第二種算法：胞腔 H₁（自己的 Smith）= π₁^ab", [_g(G) for G in h1], [_g(G) for G in ab])

    @d.plot(size=(6.4, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        _table(ax, [nm for nm, _, _ in cases], ["$\\pi_1^{ab}$", "$H_1$"], [[_gtex(a), _gtex(b)] for a, b in zip(ab, h1)], fs=8)
        ax.set_title("交換化 = 胞腔 $H_1$")


@demo("2.A", "同倫的正方形與 f·g ~ f + g 的邊界", pages="pp. 166–167")
def homotopy_square(d):
    sq = {(0, 1, 3): 1, (0, 2, 3): -1}
    b = AH.fboundary(sq)
    hand = {(0, 1): 1, (1, 3): 1, (2, 3): -1, (0, 2): -1}
    pb = AH.fboundary({(0, 1, 2): 1})
    nm = {(0, 1): "f", (2, 3): "g", (0, 2): "c_0", (1, 3): "c_1"}
    d.value("∂([v₀v₁v₃] − [v₀v₂v₃])", " ".join(f"{'+' if c > 0 else '−'}{nm[e]}" for e, c in sorted(b.items())))
    d.say("同倫 F: I × I → X 的正方形切成兩個三角形 [v₀v₁v₃] − [v₀v₂v₃]，邊界 = f − g + 兩條常值邊（常值道路是邊緣），所以 f ~ g（同調）。")
    d.say("Δ² 投影到 [v₀, v₂] 當 f·g：∂σ = g − f·g + f，所以 f·g ~ f + g——π₁ → H₁ 是同態。")
    d.check("形式鏈的邊界 = 手算 f + c₁ − g − c₀", b, hand)
    d.check("第二種算法：AH 的書上式子 square_chain、product_chain", (AH.square_chain(), AH.product_chain()), (b, pb))

    @d.plot(size=(7.4, 3.4))
    def _(fig):
        ax = fig.add_subplot(1, 2, 1)
        V = {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (1, 1)}
        for (a, c), lab in nm.items():
            ax.annotate("", xy=V[c], xytext=V[a], arrowprops=dict(arrowstyle="-|>", color=PALETTE[0] if lab in "fg" else "0.5", lw=1.6))
            m = (np.array(V[a]) + np.array(V[c])) / 2
            ax.text(*(m + (0.07 if a in (1,) or lab == "g" else -0.07)), f"${lab}$", ha="center", va="center")
        ax.plot([0, 1], [0, 1], color=PALETTE[2], ls="--")
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title("$\\partial = f - g + c_1 - c_0$")
        ax2 = fig.add_subplot(1, 2, 2)
        W = {0: (0, 0), 1: (0.5, 0.85), 2: (1, 0)}
        for (a, c), lab in (((0, 1), "f"), ((1, 2), "g"), ((0, 2), "f\\cdot g")):
            ax2.annotate("", xy=W[c], xytext=W[a], arrowprops=dict(arrowstyle="-|>", color=PALETTE[1], lw=1.6))
            m = (np.array(W[a]) + np.array(W[c])) / 2
            ax2.text(m[0], m[1] + (0.08 if lab != "f\\cdot g" else -0.1), f"${lab}$", ha="center")
        ax2.set_aspect("equal")
        ax2.axis("off")
        ax2.set_title("$\\partial\\sigma = g - f\\cdot g + f$")


# ================================================================ 2.B
@demo("2.B", "H̃_*(Sⁿ − S^k)：Jordan 曲線定理的推廣", pages="pp. 169–170（P2B.1）")
def sphere_complements(d, n=4):
    F = [AH.sphere_complement(n, k) for k in range(n)]
    R = [AH.sphere_complement_rec(n, k) for k in range(n)]
    d.value("H̃_i(Sⁿ − S^k) 的秩（k = 0..n−1）", F)
    d.say("嵌入的 S^k ⊂ Sⁿ（多麼野都行）：H̃_i(Sⁿ − h(S^k)) = ℤ 恰在 i = n − k − 1；k = n − 1 就是 Jordan：補集兩個分支。")
    d.check("公式：ℤ 恰在 i = n − k − 1", F, [[1 if i == n - k - 1 else 0 for i in range(n + 1)] for k in range(n)])
    d.check("第二種算法：證明的歸納 H̃_i(Sⁿ − S^k) ≅ H̃_{i+1}(Sⁿ − S^{k−1})，起點 Sⁿ − S⁰ ≃ S^{n−1}", R, F)

    @d.plot
    def _(fig):
        _heat(fig.add_subplot(), np.array(F), rows=[f"k={k}" for k in range(n)], cols=[f"$\\tilde H_{i}$" for i in range(n + 1)],
              title=f"$\\tilde H_i(S^{n} - S^k)$ 的秩")


@demo("2.B", "Alexander 角球面：生成元的字", pages="pp. 170–172（E2B.2）")
def horned_words(d, n=3):
    ws = [AH.horned_word(i) for i in range(n + 1)]
    d.value("各代字長", [len(w) for w in ws])
    d.value("第 2 代的字", ws[min(2, n)])
    d.say("每一代把每個生成元換成兩個新生成元的換位子 [α₁, α₂]：π₁(Y_n) = F_{2^n} 裡原來的圈是長 4ⁿ 的字。")
    d.say("指數和全 0（所以 H₁ 看不見它），但字是約化的非空字：π₁ 裡不是 1——補集不是單連通的。")
    letters = [set("abcdefghijklmnop"[: 2 ** i]) for i in range(n + 1)]
    d.check_true("指數和全 0（i ≥ 1）、字長 4^i、用到全部 2^i 個字母",
                 all(all(AP.exp_sum(w, x) == 0 for x in L) for w, L in zip(ws[1:], letters[1:]))
                 and [len(w) for w in ws] == [4 ** i for i in range(n + 1)] and all(set(w.lower()) == L for w, L in zip(ws, letters)))
    d.check("第二種算法：自由約化不變（AP.reduce(w) = w）且非空 ⟹ 非平凡", [(AP.reduce(w) == w, len(w) > 0) for w in ws], [(True, True)] * (n + 1))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ax.semilogy(range(n + 1), [len(w) for w in ws], "o-", color=PALETTE[0])
        ax.set_xlabel("代 $n$")
        ax.set_ylabel("字長")
        ax.set_xticks(range(n + 1))
        ax.text(0.02, 0.92, "$" + AP.word_tex(ws[1]) + "$", transform=ax.transAxes, fontsize=10)
        ax.set_title("字長 $4^n$，指數和 0，約化非空")


@demo("2.B", "ℂ 與四元數的平方：Hopf 定理的關鍵", pages="pp. 173–174（T2B.5）")
def hopf_squares(d, trials=20, seed=4):
    rng = np.random.default_rng(seed)
    ok = []
    for _ in range(trials):
        w = complex(*rng.normal(size=2))
        roots = np.roots([1, 0, -w * w])
        ok.append(sorted(abs(roots - w)) [0] < 1e-9 and sorted(abs(roots + w))[0] < 1e-9)
    q = AH.quaternion_square_roots()
    d.value("i²、j²、k²", [v for _, v in q])
    d.say("ℝⁿ 是可交換的可除代數 ⟹ x ↦ x² 在 S^{n−1}/±1 上單射 ⟹ n ≤ 2。ℂ：z² = w² ⟹ z = ±w。四元數不可交換：i、j、k 的平方都是 −1。")
    d.check("ℂ：z² = w² 的根恰為 ±w（隨機 w）", sum(ok), trials)
    I_, J_, K_ = (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
    sq = [tuple(int(x) for x in _qmat(e) @ np.array(e)) for e in (I_, J_, K_)]
    ijk = (tuple(int(x) for x in _qmat(I_) @ np.array(J_)), tuple(int(x) for x in _qmat(J_) @ np.array(I_)))
    d.check("第二種算法：左乘矩陣 L(q)·q：i² = j² = k² = −1（= AH），ij = k、ji = −k（不可交換）",
            (sq, [v for _, v in q], ijk), ([(-1, 0, 0, 0)] * 3, [(-1, 0, 0, 0)] * 3, ((0, 0, 0, 1), (0, 0, 0, -1))))

    @d.plot(size=(5.4, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        r2 = np.random.default_rng(seed)
        for j in range(6):
            w = complex(*r2.normal(size=2)) * 0.8
            ax.plot([w.real, -w.real], [w.imag, -w.imag], "o", color=PALETTE[j])
            ax.plot((w * w).real, (w * w).imag, "*", color=PALETTE[j], ms=11)
        ax.axhline(0, color="0.7", lw=0.7)
        ax.axvline(0, color="0.7", lw=0.7)
        ax.set_aspect("equal")
        ax.set_title("$\\pm w$（圓點）有同一個平方 $w^2$（星）")


@demo("2.B", "奇映射的度數是奇數（Borsuk–Ulam 的核心）", pages="pp. 174–176（P2B.6）；習題 2.2.14")
def odd_maps(d, kmax=5):
    ks = [k for k in range(-kmax, kmax + 1) if k]
    par = [AH.odd_map_parity(k) for k in ks]
    lift = [AH.circle_degree(AH.zk(k)) for k in ks]
    z = np.exp(1j * np.linspace(0.1, 6.0, 25))
    numeric = [bool(np.allclose((-z) ** k, -(z ** k))) for k in ks]
    d.value("度數", lift)
    d.say("z ↦ z^k：f(−z) = −f(z) ⟺ k 奇。P2B.6：奇映射 Sⁿ → Sⁿ 的度數是奇數；偶映射 f(−x) = f(x) 的度數是偶數。")
    d.check("奇偶：奇映射 ⟺ k 奇 ⟺ 度數奇", [(o, e, dg % 2 == 1) for o, e, dg in par], [(k % 2 == 1, k % 2 == 0, k % 2 == 1) for k in ks])
    d.check("第二種算法：繞數（提升）= 度數，數值檢查 f(−z) = −f(z) 與奇偶相符", (lift, numeric), ([dg for _, _, dg in par], [o for o, _, _ in par]))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ax.scatter(ks, lift, c=[PALETTE[1] if o else PALETTE[0] for o, _, _ in par], s=50)
        ax.set_xlabel("$k$")
        ax.set_ylabel("$\\deg(z^k)$")
        ax.set_title("紅：奇映射（度數奇）；藍：偶映射（度數偶）")


# ================================================================ 2.C
@demo("2.C", "環面上線性映射的 Lefschetz 數", pages="pp. 179–180")
def lefschetz_torus(d, A=((2, 1), (1, 1))):
    M = np.array(A, dtype=np.int64)
    tau, alt, nfix = AH.lefschetz_torus([list(r) for r in A])
    mine = 1 - int(np.trace(M)) + int(round(np.linalg.det(M)))
    fp = AH.torus_fixed_points([list(r) for r in A])
    d.value("τ、det(I − A)、不動點數", (tau, alt, nfix))
    d.value("不動點", [(str(x), str(y)) for x, y in fp])
    d.say("x ↦ Ax（mod ℤ²）在 H₀、H₁、H₂ 上的跡是 1、tr A、det A：τ = 1 − tr A + det A = det(I − A)；不動點是 (A − I)x ∈ ℤ²，個數 |det(I − A)|。")
    d.check("同調的跡：τ = 1 − tr A + det A", tau, mine)
    d.check("第二種算法：det(I − A)（numpy）、不動點枚舉的個數 = |τ|",
            (int(round(np.linalg.det(np.eye(2) - M))), len(fp)), (tau, abs(tau)))

    @d.plot(size=(5.0, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        g = np.linspace(0.05, 0.95, 10)
        X, Y = np.meshgrid(g, g)
        P = np.stack([X.ravel(), Y.ravel()])
        Q = (M @ P) % 1.0
        D = (Q - P + 0.5) % 1.0 - 0.5
        ax.quiver(P[0], P[1], D[0], D[1], color="0.6", angles="xy", scale_units="xy", scale=3)
        for x, y in fp:
            ax.plot(float(x), float(y), "o", color=PALETTE[1], ms=8)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.set_title(f"$\\tau = {tau}$，{len(fp)} 個不動點")


@demo("2.C", "Sⁿ 上帶號置換的 Lefschetz 數：四種算法", pages="pp. 179–181；習題 2.C.2、2.C.4")
def lefschetz_spheres(d, n=2, seed=6):
    rng = random.Random(seed)
    ident = list(range(n + 1))
    cases = [("𝟙", ident, [1] * (n + 1)), ("−𝟙", ident, [-1] * (n + 1)), ("反射", ident, [-1] + [1] * n),
             ("交換", [1, 0] + ident[2:], [1, -1] + [1] * (n - 1))]
    for j in range(3):
        p = ident[:]
        rng.shuffle(p)
        cases.append((f"隨機{j + 1}", p, [rng.choice((-1, 1)) for _ in range(n + 1)]))
    R = [AH.lefschetz_cross(n, p, s) for _, p, s in cases]
    d.value("τ（同調的跡）", [r["homology"] for r in R])
    d.say("(1) 同調的跡 1 + (−1)ⁿ deg；(2) Hopf 跡 Σ(−1)^k tr(f_♯ on C_k)；(3) χ(Fix f)（不動的單形）；(4) 幾何：Fix = ker(A − I) ∩ Sⁿ。")
    d.check("同調的跡 = Hopf 跡（鏈上的跡）", [r["homology"] for r in R], [r["hopf"] for r in R])
    d.check("第二種算法：χ(Fix f)、幾何的不動點集", [(r["chi_fix"], r["geometric"]) for r in R], [(r["homology"],) * 2 for r in R])

    @d.plot(size=(6.6, 3.8))
    def _(fig):
        ax = fig.add_subplot()
        _table(ax, [nm for nm, _, _ in cases], ["deg", "同調", "Hopf", "χ(Fix)", "幾何"],
               [[str(r[k]) for k in ("deg", "homology", "hopf", "chi_fix", "geometric")] for r in R], fs=8)
        ax.set_title(f"$S^{n}$ 上的 $\\tau(f)$")


@demo("2.C", "虧格 3 曲面轉 π（E2C.4）：τ = 0、沒有不動點", pages="pp. 180–181")
def genus3_rotation(d):
    g = AH.genus3_rotation()
    H1 = g["H1"]
    tr = d.value("tr(f_* on H₁)", int(np.trace(np.array(H1, dtype=np.int64))))
    tau = 1 - tr + 1
    d.say("α₁ ↔ α₃、β₁ ↔ β₃、α₂、β₂ 不動：tr = 2，τ = 1 − 2 + 1 = 0；f 自由地交換一個不變胞腔結構 (2, 8, 2) 的胞腔，鏈上的跡全 0。")
    d.check("同調的跡 (1, 2, 1)、τ = 0", ([1, tr, 1], tau), (g["traces"], g["tau"]))
    d.check("第二種算法：Hopf 跡 = 0（胞腔全被交換），χ = 2 − 8 + 2 = −4 = χ(M₃)",
            (g["hopf"], g["cells"][0] - g["cells"][1] + g["cells"][2], AC.surface(3).chi), (0, -4, -4))

    @d.plot(size=(5.0, 4.4))
    def _(fig):
        lab = ["$" + b + "$" for b in AH.GENUS3_BASIS]
        _heat(fig.add_subplot(), H1, rows=lab, cols=lab, title=f"$f_*$ on $H_1$：tr = {tr}，$\\tau = {tau}$")


@demo("2.C", "S¹ → S¹ 的單純逼近", pages="pp. 177–178（T2C.1）")
def simplicial_approx(d, deg=2):
    F = AH.APPROX_F if deg == 2 else (lambda t, k=deg: k * t + 0.05 * math.sin(TAU * t))
    r = AH.simplicial_approx_circle(F)
    mine = _vertex_map_degree(r["g"], 3)
    d.value("K 的邊數、細分次數", (r["N"], r["level"]))
    d.value("頂點映射 g", r["g"])
    d.say("L = 三角形，K = 3·2^s 邊形：細分到每個 K 頂點的閉星被 F 送進某個 L 頂點的開星，g(頂點) = 那個 L 頂點——g 是單純的、與 F 同倫。")
    d.check("星條件成立（單純映射），頂點映射的度數（自己沿 K 走一圈）= deg", (r["simplicial"], mine), (True, deg))
    d.check("第二種算法：F 的提升的度數 = g 的度數", (r["deg_F"], r["deg_g"]), (deg, deg))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        t = np.linspace(0, 1, 400)
        ax.plot(t, [F(x) for x in t], color=PALETTE[0], label="$F$（提升，單位：圈）")
        N = r["N"]
        lift = [r["g"][0] / 3]
        for i in range(1, N + 1):
            step = (r["g"][i % N] - r["g"][i - 1]) % 3
            lift.append(lift[-1] + (step if step <= 1 else step - 3) / 3)
        ax.step(np.arange(N + 1) / N, lift, where="mid", color=PALETTE[1], label="單純逼近 $g$")
        ax.set_xlabel("$t$")
        ax.legend()
        ax.set_title(f"$K$ 有 {N} 條邊：$\\deg g = \\deg F = {deg}$")


# ================================================================ 2.E 習題
@demo("2.E", "習題 2.1.2：Δ³ 黏兩對邊 ≃ Klein 瓶", pages="p. 131")
def ex2_1_2(d):
    D = AH.ex2_klein()
    G = D.groups()
    d.value("H^Δ", _gs(G))
    d.say("Δ³ 黏 [v₀,v₁] ~ [v₁,v₃]、[v₀,v₂] ~ [v₂,v₃]：形變收縮到 Klein 瓶（兩個三角形面黏成 K）。")
    d.check_true("Δ 恆等式成立", D.check_identities())
    d.check("Δ-複形的同調 = (ℤ, ℤ⊕ℤ₂, 0, 0)", _gs(G), _gs([ZG, AH.group(1, (2,)), O, O]))
    d.check("第二種算法：胞腔 Klein 瓶", _gs(_pad(AH.cw_klein().groups(), 4)), _gs(G))

    @d.plot(size=(5.0, 4.2))
    def _(fig):
        ax = fig.add_subplot()
        V = np.array([[0, 0], [1, 0], [0.5, 0.9], [0.55, 0.32]])
        cols = {(0, 1): PALETTE[1], (1, 3): PALETTE[1], (0, 2): PALETTE[0], (2, 3): PALETTE[0], (1, 2): "0.6", (0, 3): "0.6"}
        for (a, b), c in cols.items():
            ax.annotate("", xy=V[b], xytext=V[a], arrowprops=dict(arrowstyle="-|>", color=c, lw=2 if c != "0.6" else 1))
        for i, p in enumerate(V):
            ax.text(p[0], p[1] - 0.07, f"$v_{i}$", ha="center")
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title("紅：$[v_0v_1]\\sim[v_1v_3]$；藍：$[v_0v_2]\\sim[v_2v_3]$")


@demo("2.E", "習題 2.1.4：三角形降落傘", pages="p. 131")
def ex2_1_4(d):
    D = AH.parachute()
    G = D.groups()
    d.value("(V, E, F)", D.counts())
    d.value("H^Δ", _gs(G))
    d.say("Δ² 的三個頂點黏成一點：一個頂點、三條邊（都是圈）、一個三角形，∂ = a + b − c 只填掉一個圈。")
    d.check("H^Δ = (ℤ, ℤ², 0)", _gs(G), _gs([ZG, AH.group(2), O]))
    c = D.counts()
    d.check("第二種算法：χ = 1 − 3 + 1 = 1 − 2 + 0（Betti）", c[0] - c[1] + c[2], sum((-1) ** i * x[0] for i, x in enumerate(G)))

    @d.plot(size=(4.6, 4.0))
    def _(fig):
        ax = fig.add_subplot()
        T = AH.EQ_TRIANGLE
        for j, (a, b) in enumerate(((0, 1), (1, 2), (0, 2))):
            ax.annotate("", xy=T[b], xytext=T[a], arrowprops=dict(arrowstyle="-|>", color=PALETTE[j], lw=2))
        ax.plot(*T.T, "ko")
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title("三個頂點黏成一點：" + _tex(G))


@demo("2.E", "習題 2.1.5：Klein 瓶的單純同調", pages="p. 131")
def ex2_1_5(d):
    D = AH.square_delta("K")
    B = AH.square_boundary_matrix("K")
    S = AH.smith(B)
    d.value("∂₂（a, b, c × U, L）", B.tolist())
    d.value("Smith 對角", S.diag)
    d.say("Δ 結構：一個頂點 v、三條邊 a、b、c、兩個三角形 U、L；∂₁ = 0，∂₂ 的 Smith 對角 (1, 2)：H₁ = ℤ³/⟨…⟩ = ℤ ⊕ ℤ₂，H₂ = ker ∂₂ = 0。")
    d.check("Δ：H^Δ = (ℤ, ℤ⊕ℤ₂, 0)，Smith 對角 (1, 2)", (_gs(D.groups()), S.diag), (_gs(_BOOK_H["K"]), [1, 2]))
    d.check("第二種算法：胞腔（d₂ = (0, 2)）", _gs(AH.cw_klein().groups()), _gs(D.groups()))

    @d.plot(size=(6.4, 3.4))
    def _(fig):
        _square(fig.add_subplot(1, 2, 1), "K")
        _heat(fig.add_subplot(1, 2, 2), B, rows=["a", "b", "c"], cols=["U", "L"], title="$\\partial_2$")


@demo("2.E", "習題 2.1.6：H₁ = ℤ_{2ⁿ}", pages="p. 131")
def ex2_1_6(d, n=3):
    D = AH.ex6(n)
    C = D.chain_complex()
    d.value("H^Δ", _gs(C.groups()))
    d.value("∂₂", [[int(x) for x in r] for r in C.d(2)])
    d.say(f"Δ²_0 的三邊黏成一條邊，Δ²_i 依序黏上：∂₂ 是上三角、對角 (1, 2, …, 2)，所以 H₁ = ℤ_{{2^{n}}}。")
    d.check(f"Smith：H^Δ = (ℤ, ℤ_{2 ** n}, 0)", _gs(C.groups()), _gs([ZG, AH.group(0, (2 ** n,)), O]))
    d.check("第二種算法：sympy 的秩＋不變因子；∂₁ = 0 且 |det ∂₂| = 2ⁿ", (_gs(C.homology_sympy()), AH.is_zero(C.d(1)), abs(AH.det_int(C.d(2)))),
            (_gs(C.groups()), True, 2 ** n))

    @d.plot(size=(4.8, 4.2))
    def _(fig):
        _heat(fig.add_subplot(), C.d(2), title=f"$\\partial_2$，det = $\\pm 2^{n}$")


@demo("2.E", "習題 2.1.7：一個 3 單形的 S³", pages="p. 131")
def ex2_1_7(d):
    D = AH.ex7()
    G = D.groups()
    c = D.counts()
    d.value("(V, E, F, T)", c)
    d.value("H^Δ", _gs(G))
    d.say("Δ³ 的四個面兩兩黏：[v₀v₁v₂] ~ [v₁v₂v₃]、[v₀v₁v₃] ~ [v₀v₂v₃]，得到 S³，Δ 結構 (2, 3, 2, 1)。")
    d.check("H^Δ = (ℤ, 0, 0, ℤ)", _gs(G), _gs([ZG, O, O, ZG]))
    d.check("第二種算法：χ = 2 − 3 + 2 − 1 = 0 = Betti 交錯和", (c[0] - c[1] + c[2] - c[3], sum((-1) ** i * x[0] for i, x in enumerate(G))), (0, 0))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        x = np.arange(4)
        ax.bar(x - 0.2, c, 0.4, color=PALETTE[0], label="單形數")
        ax.bar(x + 0.2, [g[0] for g in G], 0.4, color=PALETTE[1], label="Betti 數")
        ax.set_xticks(x)
        ax.legend()
        ax.set_title("$\\chi$：2 - 3 + 2 - 1 = 1 - 0 + 0 - 1 = 0")


@demo("2.E", "習題 2.1.8：n 個四面體的透鏡空間", pages="p. 131")
def ex2_1_8(d, n=4):
    D = AH.ex8(n)
    G = D.groups()
    d.value("H^Δ", _gs(G))
    d.say(f"{n} 個四面體 T_i 繞軸排一圈，相鄰共用垂直面，T_i 的底黏到 T_{{i+1}} 的頂：H = (ℤ, ℤ_n, 0, ℤ)，這是透鏡空間 L_n。")
    d.check_true("Δ 恆等式成立、χ = 0", D.check_identities() and D.chi == 0)
    d.check(f"Δ：(ℤ, ℤ_{n}, 0, ℤ)", _gs(G), _gs([ZG, AH.group(0, (n,)), O, ZG]))
    d.check("第二種算法：胞腔透鏡 L_n（每維一個胞腔，d 交錯 0、n）", _gs(AH.cw_lens(n, 2).groups()), _gs(G))

    @d.plot(size=(4.8, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        th = TAU * np.arange(n) / n
        P = np.stack([np.cos(th), np.sin(th)], 1)
        for i in range(n):
            ax.add_patch(Polygon([[0, 0], P[i], P[(i + 1) % n]], closed=True, facecolor=PALETTE[i % 10], alpha=0.35, edgecolor="k"))
            m = (P[i] + P[(i + 1) % n]) / 3
            ax.text(*m, f"$T_{i}$", ha="center", va="center")
        ax.plot(0, 0, "ko")
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"從軸上看：{n} 個四面體，$H_1 = \\mathbb{{Z}}_{n}$")


@demo("2.E", "習題 2.1.9：Δⁿ 同維的面全部黏在一起", pages="p. 131")
def ex2_1_9(d, n=4):
    D = AH.ex9(n)
    G = D.groups()
    d.value("H^Δ", _gs(G))
    d.say("每維只剩一個單形 σ_k，∂σ_k = Σ_i (−1)^i σ_{k−1}：k 偶時 = σ_{k−1}，k 奇時 = 0。所以只有 H₀ 與（n 奇時）H_n。")
    d.check("Smith（AH 的 Δ-複形）：H₀ = ℤ，H_n = ℤ（n 奇）或 0，中間全 0", _gs(G), _gs([ZG] + [O] * (n - 1) + [ZG if n % 2 else O]))
    d.check("第二種算法：每維一個單形、∂ = Σ(−1)^i 的手算鏈複形", _gs(_ex9_hand(n).groups()), _gs(G))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ns = np.arange(1, 8)
        ax.bar(ns, [1 if m % 2 else 0 for m in ns], color=PALETTE[0])
        ax.set_xlabel("$n$")
        ax.set_ylabel("rank $H_n$")
        ax.set_title("$H_n = \\mathbb{Z}$ 恰在 $n$ 奇")


@demo("2.E", "習題 2.1.14：哪些 A 有 0 → ℤ_{p^m} → A → ℤ_{p^n} → 0", pages="p. 132")
def ex2_1_14(d, cases=((2, 1, 1), (2, 1, 2), (2, 2, 2), (3, 1, 2))):
    sub = {((2 * k) % 8, k % 2) for k in range(4)}
    q = AH.cokernel(AH.Z([[8, 0, 2], [0, 2, 1]]))
    d.say("0 → ℤ₄ → ℤ₈ ⊕ ℤ₂ → ℤ₄ → 0：1 ↦ (2, 1) 的像有 4 個元素，商 ℤ²/⟨(8,0), (0,2), (2,1)⟩ = ℤ₄。")
    d.say("一般：A ≅ ℤ_{p^i} ⊕ ℤ_{p^j}，i + j = m + n，i ≤ min(m, n)（i = 0 是循環群）。")
    brute = {c: AH.ext_cyclic_p(*c) for c in cases}
    d.value("暴力找到的 (i, j)", brute)
    d.check("ℤ₄ → ℤ₈⊕ℤ₂：像 4 個元素、商 ℤ₄", (len(sub), _g(q)), (4, _g(AH.group(0, (4,)))))
    d.check("暴力 ext_cyclic_p = 讀本答案 i = 0..min(m, n)", brute, {(p, m, n): [(i, m + n - i) for i in range(min(m, n) + 1)] for p, m, n in cases})
    d.check("第二種算法：關係矩陣 [[p^m, 0], [−k, p^n]] 的 Smith 餘核（k 跑遍）", {c: _ext_by_smith(*c) for c in cases}, brute)

    @d.plot(size=(6.0, 3.0))
    def _(fig):
        ax = fig.add_subplot()
        _table(ax, [f"$p={p}, m={m}, n={n}$" for p, m, n in cases], ["可能的 A"],
               [["，".join(f"$\\mathbb{{Z}}_{{{p ** j}}}$" if i == 0 else f"$\\mathbb{{Z}}_{{{p ** i}}}\\oplus\\mathbb{{Z}}_{{{p ** j}}}$"
                           for i, j in brute[(p, m, n)])] for p, m, n in cases], colw=[1.6, 3.0])
        ax.set_title("$0\\to\\mathbb{Z}_{p^m}\\to A\\to\\mathbb{Z}_{p^n}\\to 0$")


@demo("2.E", "習題 2.1.17：k 點與虧格 2 曲面上的圓", pages="p. 132")
def ex2_1_17(d, k=3):
    Cs = AH.ChainComplex([k, k, 2], {1: _circle_d1(k), 2: AH.Z([[1, -1]] * k)})
    Ct = AH.ChainComplex([k, k + 1, 1], {1: np.hstack([_circle_d1(k), np.zeros((k, 1), dtype=object)]), 2: AH.Z([[0]] * (k + 1))})
    ra = (Cs.relative({0: list(range(k))}).groups(), Ct.relative({0: list(range(k))}).groups())
    XA = AH.ChainComplex([1, 4, 2], {}).reduced_groups()                # X/A = T ∨ T
    XB = AH.ChainComplex([1, 3, 1], {}).reduced_groups()                # X/B ≃ T ∨ S¹
    d.value("(a) H_*(S², k 點)、H_*(T², k 點)", tuple(_gs(x) for x in ra))
    d.value("(b) H_*(X, A)、H_*(X, B)", (_gs(XA), _gs(XB)))
    d.say("(b) X = 虧格 2 曲面。A 是把 X 切成兩半的圓：X/A = T ∨ T；B 是繞一個柄的不分隔圓：X/B = 環面黏兩點 ≃ T ∨ S¹。好對：H_n(X, A) = H̃_n(X/A)。")
    d.check("相對胞腔：(a) (0, ℤ^{k−1}, ℤ)、(0, ℤ^{k+1}, ℤ)；(b) (0, ℤ⁴, ℤ²)、(0, ℤ³, ℤ)",
            (tuple(_gs(x) for x in ra), _gs(XA), _gs(XB)),
            ((_gs([O, AH.group(k - 1), ZG]), _gs([O, AH.group(k + 1), ZG])), _gs([O, AH.group(4), AH.group(2)]), _gs([O, AH.group(3), ZG])))
    LA = _les_relative([1, 1], [1, 4, 1], {0: [[1]], 1: [[0], [0], [0], [0]]})
    LB = _les_relative([1, 1], [1, 4, 1], {0: [[1]], 1: [[1], [0], [0], [0]]})
    La = (_les_relative([k], [1, 0, 1], {0: [[1] * k]}), _les_relative([k], [1, 2, 1], {0: [[1] * k]}))
    d.check("第二種算法：長正合序列（A 分隔：i_* = 0；B 不分隔：i_*(1) = α₁）", (tuple(_gs(x) for x in La), _gs(LA), _gs(LB)),
            (tuple(_gs(x) for x in ra), _gs(XA), _gs(XB)))

    @d.plot(size=(6.8, 3.4))
    def _(fig):
        ax = fig.add_subplot()
        ax.add_patch(Ellipse((0, 0), 4.0, 1.8, fill=False, lw=1.5))
        for x in (-1, 1):
            ax.add_patch(Ellipse((x, 0), 0.8, 0.4, fill=False, lw=1.2))
        ax.add_patch(Ellipse((0, 0), 0.25, 1.8, fill=False, color=PALETTE[1], lw=2))
        ax.add_patch(Ellipse((1, 0.55), 0.18, 0.7, fill=False, color=PALETTE[0], lw=2))
        ax.text(0, 1.05, "A（分隔）", color=PALETTE[1], ha="center")
        ax.text(1.35, 0.75, "B（不分隔）", color=PALETTE[0])
        ax.set_xlim(-2.2, 2.2)
        ax.set_ylim(-1.2, 1.3)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title("$H_*(X,A) = $" + _tex(XA) + "，$H_*(X,B) = $" + _tex(XB), fontsize=9)


@demo("2.E", "習題 2.1.20：k 個錐沿 X 黏起來", pages="p. 132")
def ex2_1_20(d, k=3):
    sp = [("S¹", AH.cw_circle()), ("ℝP²", AH.cw_rp(2)), ("T²", AH.cw_surface(1)), ("S²", AH.cw_sphere(2))]
    got, want, okd = [], [], []
    for _, C in sp:
        Y = _cones_complex(C, k)
        okd.append(Y.check())
        got.append(_gs(Y.reduced_groups()))
        HX = C.reduced_groups()
        want.append(_gs([O] + [_pow(HX[i - 1], k - 1) for i in range(1, C.top + 2)]))
    d.value("H̃_*(k 個錐)", {nm: g for (nm, _), g in zip(sp, got)})
    d.say(f"每個錐 CX_i 是可縮的；{k} 個錐沿底 X 黏起來 ≃ {k - 1} 個懸垂 SX 的楔和：H̃_{{n+1}} ≅ H̃_n(X)^{{k−1}}。")
    d.check_true("錐的胞腔鏈複形 ∂∂ = 0（d(v̂) = v − c_i、d(ê) = e − (∂e)^）", all(okd))
    d.check("胞腔同調（S⁰ 版：兩點連 k 條邊）", _g(AH.ChainComplex([2, k], {1: AH.Z([[-1] * k, [1] * k])}).reduced_groups()[1]), _g(AH.group(k - 1)))
    d.check("第二種算法：H̃_{n+1} = H̃_n(X)^{k−1}（S¹、ℝP²、T²、S²）", got, want)

    @d.plot(size=(6.6, 3.0))
    def _(fig):
        ax = fig.add_subplot()
        _table(ax, [nm for nm, _ in sp], ["$\\tilde H_*(X)$", f"$\\tilde H_*$（{k} 個錐）"],
               [[_tex(C.reduced_groups()), _tex(_cones_complex(C, k).reduced_groups())] for _, C in sp], fs=8, colw=[0.8, 2.0, 2.6])
        ax.set_title(f"$\\tilde H_{{n+1}} = \\tilde H_n(X)^{{{k - 1}}}$")


@demo("2.E", "習題 2.1.24：細分後的單形 = 座標的排序", pages="p. 133")
def ex2_1_24(d, n=2, samples=300, seed=5):
    rng = np.random.default_rng(seed)
    pts = [rng.dirichlet(np.ones(n + 1)) for _ in range(samples)]
    loc = [AH.sd_locate(t) for t in pts]
    d.value("用到的排列數", len(set(loc)))
    d.say(f"重心細分 Δ^{n} 的 (n+1)! = {math.factorial(n + 1)} 個 n 單形：點 t 落在 t_{{i0}} ≥ t_{{i1}} ≥ … 那一塊（i0 i1 … 是排列）。")
    d.check_true("排序：t 沿排列遞減，且出現的排列數 = (n+1)!",
                 all(all(t[p[j]] >= t[p[j + 1]] for j in range(n)) for t, p in zip(pts, loc)) and len(set(loc)) == math.factorial(n + 1))
    d.check("第二種算法：解重心座標方程（哪一塊的重心座標全 ≥ 0）", sum(AH.sd_locate_solve(t) == [p] for t, p in zip(pts, loc)), samples)

    @d.plot(size=(5.0, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        T = AH.EQ_TRIANGLE
        perms = sorted(set(AH.sd_locate(t) for t in pts)) if n == 2 else []
        _tri_draw(ax, AH.subdivide([T], 1), lw=1)
        if n == 2:
            for t, p in zip(pts, loc):
                x = t @ T
                ax.plot(*x, ".", color=PALETTE[perms.index(p)], ms=4)
        ax.axis("off")
        ax.set_title("顏色 = $t$ 的大小順序")


@demo("2.E", "習題 2.2.9：四個空間的同調", pages="p. 155")
def ex2_2_9(d, m=2, n=3):
    S1 = AH.cw_circle()
    sp = [("(a) S² 兩極黏", AH.ChainComplex([1, 1, 1], {}), [ZG, ZG, ZG]),
          ("(b) S¹×(S¹∨S¹)", S1.tensor(AH.ChainComplex([1, 2], {})), [ZG, AH.group(3), AH.group(2)]),
          ("(c) 褲子三邊黏", AH.ChainComplex([1, 3, 1], {2: AH.Z([[1], [0], [0]])}), [ZG, AH.group(2), O]),
          (f"(d) T² 商 2π/{m}、2π/{n}", AH.cw_presentation("ab", ["a" * m + "b" * n + "A" * m + "B" * n]), [ZG, AH.group(2), ZG])]
    d.value("H_*", {nm: _gs(C.groups()) for nm, C, _ in sp})
    d.say("(a) S² ∨ S¹；(b) 積的鏈複形；(c) 三個邊界圓黏成一個 c，∂P = c（順時針保持）；(d) 兩個圓各除以旋轉，2 胞腔沿 a^m b^n a^{−m} b^{−n} 黏。")
    d.check("胞腔 = 讀本答案", [_gs(C.groups()) for _, C, _ in sp], [_gs(e) for _, _, e in sp])
    d.check("第二種算法：χ（胞腔）= χ（Betti）；(b) Künneth：(1 + t)(1 + 2t) 的係數", ([C.chi_cells() for _, C, _ in sp], [r for r, _ in sp[1][1].groups()]),
            ([C.chi_betti() for _, C, _ in sp], _poincare_product([1, 1], [1, 2])))

    @d.plot(size=(6.4, 3.0))
    def _(fig):
        ax = fig.add_subplot()
        _table(ax, [nm for nm, _, _ in sp], ["$H_*$"], [[_tex(C.groups())] for _, C, _ in sp], fs=8, colw=[2.2, 2.4])


@demo("2.E", "習題 2.2.10：赤道對蹠點黏起來", pages="p. 155")
def ex2_2_10(d):
    A2 = AH.ChainComplex([1, 1, 2], {2: AH.Z([[2, 2]])})
    A3 = AH.ChainComplex([1, 1, 1, 2], {2: AH.Z([[2]]), 3: AH.Z([[0, 0]])})
    E2, E3 = AH.cross_polytope(2, "equator"), AH.cross_polytope(3, "equator")
    d.value("S²、S³", (_gs(A2.groups()), _gs(A3.groups())))
    d.say("S²：赤道變成 ℝP¹，兩個半球都沿 2 倍黏：H = (ℤ, ℤ₂, ℤ)。S³：赤道 S² 變成 ℝP²，兩個 3 胞腔邊界都是 0：(ℤ, ℤ₂, 0, ℤ²)。")
    d.check("胞腔：(ℤ, ℤ₂, ℤ) 與 (ℤ, ℤ₂, 0, ℤ²)", (_gs(A2.groups()), _gs(A3.groups())), (_gs([ZG, Z2, ZG]), _gs([ZG, Z2, O, AH.group(2)])))
    d.check("第二種算法：交叉多胞形只黏赤道（mode \"equator\"）的 Δ 同調", (_gs(E2.groups()), _gs(E3.groups())), (_gs(A2.groups()), _gs(A3.groups())))

    @d.plot(size=(4.6, 4.4))
    def _(fig):
        ax = fig.add_subplot()
        t = np.linspace(0, TAU, 200)
        ax.plot(np.cos(t), np.sin(t), color="0.5")
        ax.add_patch(Ellipse((0, 0), 2, 0.5, fill=False, color=PALETTE[1], lw=2))
        for a in (0.4, 1.3, 2.2):
            p = np.array([math.cos(a), 0.25 * math.sin(a)])
            ax.plot(*np.stack([p, -p]).T, ":", color=PALETTE[0])
            ax.plot(*p, "o", color=PALETTE[0], ms=4)
            ax.plot(*(-p), "o", color=PALETTE[0], ms=4)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title("$S^2$：赤道上 $x\\sim -x$，" + _tex(A2.groups()))


@demo("2.E", "習題 2.2.11：四分之一扭轉的立方體", pages="p. 155")
def ex2_2_11(d):
    Q = AH.cube_complex("quarter")
    q8 = AH.hurewicz(*AH.PRES_Q8)[0]
    d.value("H_*", _gs(Q.groups()))
    d.value("胞腔數", Q.dims)
    d.say("立方體每對對面轉 90° 黏（§1.2 的 Q₈ 例子）：胞腔 (2, 4, 3, 1)，H₁ = ℤ₂²、H₂ = 0、H₃ = ℤ（可定向的 3 維流形）。")
    d.check("立方體引擎（黏貼映射自動算 d）：(ℤ, ℤ₂², 0, ℤ)", _gs(Q.groups()), _gs([ZG, AH.group(0, (2, 2)), O, ZG]))
    d.check("第二種算法：H₁ = Q₈ 的交換化（AP）；χ = 2 − 4 + 3 − 1 = 0", (_g(q8), Q.chi_cells(), Q.chi_betti()), (_g(Q.groups()[1]), 0, 0))

    @d.plot(size=(4.8, 4.6))
    def _(fig):
        _cube(fig.add_subplot(projection="3d"), "quarter", "四分之一扭轉：" + _tex(Q.groups()))


@demo("2.E", "習題 2.2.16：Δⁿ 的 k 骨架", pages="p. 156")
def ex2_2_16(d, n=4):
    R, rk = [], []
    for k in range(n):
        C = AH.skeleton_of_simplex(n, k).chain_complex()
        R.append(C.reduced_groups())
        rk.append([AH.rank_Q(C.d(j)) for j in range(1, k + 1)])
    d.value("rank H̃_k((Δⁿ)^k)", [G[k][0] for k, G in enumerate(R)])
    d.say(f"Δ^{n} 的 k 骨架：鏈 C_j 的秩 C(n+1, j+1)，∂_j 的秩 C(n, j)（Pascal）；H̃_k 是秩 C(n, k+1) 的自由群，下面全 0。")
    d.check("骨架的同調：H̃_k = ℤ^{C(n, k+1)}、H̃_i = 0（i < k）", [_gs(G) for G in R], [_gs([O] * k + [AH.group(math.comb(n, k + 1))]) for k in range(n)])
    d.check("第二種算法：rank ∂_j = C(n, j)（Pascal），rank H̃_k = C(n+1, k+1) − C(n, k)（k = 0 時減 1）= C(n, k+1)",
            (rk, [math.comb(n + 1, k + 1) - (math.comb(n, k) if k else 1) for k in range(n)]),
            ([[math.comb(n, j) for j in range(1, k + 1)] for k in range(n)], [math.comb(n, k + 1) for k in range(n)]))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        M = np.array([[math.comb(m, k + 1) if k < m else 0 for k in range(6)] for m in range(1, 7)])
        _heat(ax, M, rows=[f"n={m}" for m in range(1, 7)], cols=[f"k={k}" for k in range(6)], title="rank $\\tilde H_k((\\Delta^n)^k) = \\binom{n}{k+1}$")


@demo("2.E", "習題 2.2.19：ℝPⁿ/ℝP^m", pages="p. 156")
def ex2_2_19(d, n=5, m=2):
    G = AH.cw_rp_quot(n, m).groups()
    d.value("H_*(ℝPⁿ/ℝP^m)", _gs(G))
    d.say("胞腔在 0、m+1..n 維；d_{m+1} = 0（黏到點上），d_k = 1 + (−1)^k（k ≥ m+2，照 ℝPⁿ）。")
    d.check("胞腔（AH）= 手算 d_k 的答案", _gs(G), _gs(_rp_quot_formula(n, m)))
    d.check("第二種算法：特例 m = 0 是 ℝPⁿ、m = n − 1 是 Sⁿ",
            (_gs(AH.cw_rp_quot(n, 0).groups()), _gs(AH.cw_rp_quot(n, n - 1).groups())), (_gs(AH.cw_rp(n).groups()), _gs([ZG] + [O] * (n - 1) + [ZG])))

    @d.plot(size=(6.4, 3.4))
    def _(fig):
        ax = fig.add_subplot()
        _table(ax, [f"m = {j}" for j in range(n)], [f"$H_{i}$" for i in range(n + 1)],
               [[_gtex(x) for x in AH.cw_rp_quot(n, j).groups()] for j in range(n)], fs=8)
        ax.set_title(f"$\\mathbb{{RP}}^{n}/\\mathbb{{RP}}^m$")


@demo("2.E", "習題 2.2.22–23：覆疊 M_g → M_h ⟹ g = n(h−1)+1", pages="p. 156")
def ex2_2_23(d, hmax=4, nmax=4):
    found = {}
    for h in range(1, hmax + 1):
        for n in range(1, nmax + 1):
            gs = [g for g in range(0, 60) if AC.surface(g).chi == AP.cover_chi(n, AC.surface(h).chi)]
            found[(h, n)] = gs
    d.value("χ 乘 n 找到的 g", {k: v for k, v in found.items() if k[1] <= 2})
    d.say("n 葉覆疊把每個胞腔提升成 n 個：χ(M̃) = n·χ(M)。2 − 2g = n(2 − 2h) ⟹ g = n(h − 1) + 1。")
    d.check("χ 乘 n（AP.cover_chi，掃 g = 0..59）：恰一個 g", [len(v) for v in found.values()], [1] * len(found))
    d.check("第二種算法：g = n(h−1) + 1", [v[0] for v in found.values()], [n * (h - 1) + 1 for h, n in found])

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        for h in range(1, hmax + 1):
            ax.plot(range(1, nmax + 1), [found[(h, n)][0] for n in range(1, nmax + 1)], "o-", color=PALETTE[h - 1], label=f"$h = {h}$")
        ax.set_xlabel("葉數 $n$")
        ax.set_ylabel("$g$")
        ax.legend()
        ax.set_title("$g = n(h-1)+1$")


@demo("2.E", "習題 2.2.28：Möbius 帶黏到 T² 或 ℝP²", pages="p. 157")
def ex2_2_28(d):
    ra, rb = AH.x28("a"), AH.x28("b")
    d.value("(a)、(b) 胞腔", (_gs(ra["cellular"]), _gs(rb["cellular"])))
    d.say("Möbius 帶 ≃ 中心圓 c，邊界 = 2c。胞腔：多一個 c、一個 D，∂D = a − 2c。MV：A = 曲面、B = Möbius、A∩B = S¹，Φ(1) = (i_*(1), −2)。")
    d.check("胞腔 = 讀本：(a) H₁ = ℤ²、H₂ = ℤ；(b) H₁ = ℤ₄、H₂ = 0", (_gs(ra["cellular"][1:]), _gs(rb["cellular"][1:])),
            (_gs([AH.group(2), ZG]), _gs([AH.group(0, (4,)), O])))
    d.check("第二種算法：Mayer–Vietoris", (_gs(ra["mv"][1:]), _gs(rb["mv"][1:])), (_gs(ra["cellular"][1:]), _gs(rb["cellular"][1:])))

    @d.plot(size=(5.6, 2.6))
    def _(fig):
        ax = fig.add_subplot()
        _table(ax, ["(a) $T^2$", "(b) $\\mathbb{RP}^2$"], ["胞腔", "MV"],
               [[_tex(ra["cellular"][1:]), _tex(ra["mv"][1:])], [_tex(rb["cellular"][1:]), _tex(rb["mv"][1:])]], colw=[1.2, 1.6, 1.6])
        ax.set_title("$(H_1, H_2)$")


@demo("2.E", "習題 2.2.29：柄體的 double", pages="p. 157")
def ex2_2_29(d, g=2):
    r = AH.x29_double(g)
    d.value("MV、直接、相對", (_gs(r["mv"]), _gs(r["direct"]), _gs(r["relative"])))
    d.say("R = 虧格 g 的柄體 ≃ ⋁_g S¹，兩份沿 M_g 黏。MV：Φ₁(α_i) = (x_i, −x_i)、Φ₁(β_i) = 0。結果是 g 個 S¹×S² 的連通和。")
    d.check("MV：(ℤ, ℤ^g, ℤ^g, ℤ)；H_*(R, M_g) = (0, 0, ℤ^g, ℤ)", (_gs(r["mv"]), _gs(r["relative"])),
            (_gs([ZG, AH.group(g), AH.group(g), ZG]), _gs([O, O, AH.group(g), ZG])))
    d.check("第二種算法：#_g S¹×S² 的胞腔（1, g, g, 1，邊界全 0）", _gs(r["direct"]), _gs(r["mv"]))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        gs = np.arange(1, 6)
        for j in range(4):
            ax.plot(gs, [AH.x29_double(int(h))["mv"][j][0] for h in gs], "o-", color=PALETTE[j], label=f"rank $H_{j}$")
        ax.set_xlabel("$g$")
        ax.legend()
        ax.set_title("$\\#_g S^1\\times S^2$")


@demo("2.E", "習題 2.2.30：五個映射環面", pages="p. 157")
def ex2_2_30(d):
    want = {"a": [ZG, ZG, Z2, O], "b": [ZG, ZG, O, O], "c": [ZG, AH.group(2, (2,)), AH.group(1, (2,)), O],
            "d": [ZG, AH.group(1, (2, 2)), ZG, ZG], "e": [ZG, AH.group(1, (2,)), ZG, ZG]}
    cone = {k: AH.mapping_torus(*AH.X30_MAPS[k]).groups() for k in want}
    les = {k: AH.mapping_torus_les(*AH.X30_MAPS[k]) for k in want}
    d.value("H_*(T_f)", {k: _gs(v) for k, v in cone.items()})
    d.say("(a) S² 的反射、(b) S² 上度數 2、(c) T² 上 𝟙 × 反射、(d) 反射 × 反射、(e) 交換兩因子再反射一個。")
    d.check("錐的鏈複形 = 讀本答案", {k: _gs(v) for k, v in cone.items()}, {k: _gs(v) for k, v in want.items()})
    d.check("第二種算法：長正合序列 coker(𝟙 − f_*) ⊕ ker(𝟙 − f_*)", {k: _gs(v) for k, v in les.items()}, {k: _gs(v) for k, v in cone.items()})

    @d.plot(size=(6.4, 3.4))
    def _(fig):
        ax = fig.add_subplot()
        _table(ax, [f"({k})" for k in want], ["$H_1$", "$H_2$", "$H_3$"], [[_gtex(x) for x in cone[k][1:]] for k in want], fs=8)
        ax.set_title("$T_f$ 的同調")


@demo("2.E", "習題 2.2.43(c)：任意 ℤ_m 係數的公式", pages="p. 159")
def ex2_2_43(d, ms=(4, 6), p=3):
    sp = [("ℝP³", AH.cw_rp(3)), ("K", AH.cw_klein()), ("L₆", AH.cw_lens(6, 2)), ("M(ℤ₄,2)", AH.cw_moore(4, 2))]
    form = {(nm, m): [math.prod(x) for x in AH.coeff_formula(C.groups(), m)] for nm, C in sp for m in ms}
    brute = {(nm, m): [_order_mod_m(C, i, m) for i in range(C.top + 1)] for nm, C in sp for m in ms}
    d.value("|H_n(X; ℤ_m)|（公式）", {f"{k[0]}, m={k[1]}": v for k, v in form.items()})
    d.say("H_n(X; ℤ_m) = (ℤ_m)^{b_n} ⊕ ⊕_{ℤ_d ⊂ H_n} ℤ_{gcd(d, m)} ⊕ ⊕_{ℤ_d ⊂ H_{n−1}} ℤ_{gcd(d, m)}（m 不必是質數）。")
    d.check("公式（各維循環群階的乘積）= 暴力數 ker/Im（在 (ℤ_m)^c 裡列舉）", form, brute)
    d.check(f"第二種算法（質數 p = {p}）：GF(p) 消去的維數 = 公式", [C.dims_mod_p(p) for _, C in sp], [[len(x) for x in AH.coeff_formula(C.groups(), p)] for _, C in sp])

    @d.plot(size=(6.6, 3.0))
    def _(fig):
        ax = fig.add_subplot()
        _table(ax, [nm for nm, _ in sp], [f"$m={m}$" for m in ms], [[str(form[(nm, m)]) for m in ms] for nm, _ in sp], fs=8, colw=[1.0, 1.8, 1.8])
        ax.set_title("$|H_n(X;\\mathbb{Z}_m)|$，$n = 0, 1, \\ldots$")


@demo("2.E", "習題 2.B.1：Sⁿ 去掉 S^k ∨ S^ℓ 或 S^k ⊔ S^ℓ", pages="p. 176")
def ex2_B_1(d, n=4):
    cases = [(k, l, dj) for k in range(n) for l in range(k, n) for dj in (False, True) if dj or (k and l)]
    A = {c: AH.complement_x1(n, *c) for c in cases}
    d.value("例子 (k, ℓ, 不交)", {c: A[c] for c in cases[:4]})
    d.say("H̃_i(Sⁿ − X)：ℤ 在 i = n − k − 1 與 i = n − ℓ − 1；不交聯集再多一個 ℤ 在 i = n − 1（X 的 H̃₀ 多一個）。")
    d.check("AH 的公式 = 讀本答案", A, {c: _x1_formula(n, *c) for c in cases})
    d.check("第二種算法：Alexander 對偶 H̃_i(Sⁿ − X) ≅ H̃^{n−i−1}(X)", {c: AH.complement_alexander(n, *c) for c in cases}, A)

    @d.plot(size=(6.4, 4.6))
    def _(fig):
        ax = fig.add_subplot()
        _heat(ax, np.array([A[c] for c in cases]), rows=[f"{k},{l}{'⊔' if dj else '∨'}" for k, l, dj in cases],
              cols=[f"$\\tilde H_{i}$" for i in range(n + 1)], title=f"$\\tilde H_i(S^{n} - X)$ 的秩")
        ax.tick_params(axis="y", labelsize=6)


@demo("2.E", "習題 2.B.10：H_n(ℝP^∞; ℤ₂) = ℤ₂", pages="p. 177")
def ex2_B_10(d, N=6):
    C = AH.cw_rp(N)
    gf = d.value(f"dim H_n(ℝP^{N}; ℤ₂)", C.dims_mod_p(2))
    d.say("ℤ₂ 係數下 ℝPⁿ 的胞腔邊界 1 + (−1)^k 全變 0：每維一個 ℤ₂。ℝP^∞ 的 H_n 只看 (n+1) 骨架，所以每個 n 都是 ℤ₂。")
    d.check("ℝP^N 的 ℤ₂ 係數：每維 1", gf, [1] * (N + 1))
    stable = all(AH.cw_rp(M).dims_mod_p(2)[:N] == [1] * N for M in (N + 1, N + 2))
    d.check("第二種算法：習題 43 的公式（從整係數 H_*）每維 1；N 加大不變", ([len(x) for x in AH.coeff_formula(C.groups(), 2)], stable), ([1] * (N + 1), True))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        x = np.arange(N + 1)
        ax.bar(x - 0.2, gf, 0.4, color=PALETTE[0], label="$\\mathbb{Z}_2$ 係數")
        ax.bar(x + 0.2, [r for r, _ in C.groups()], 0.4, color=PALETTE[1], label="rank（整係數）")
        ax.set_xticks(x)
        ax.legend()
        ax.set_title(f"$\\mathbb{{RP}}^{N}$：$\\mathbb{{Z}}_2$ 係數每維一個")


@demo("2.E", "習題 2.C.1：度數 n 的單純映射要 3|n| 條邊", pages="p. 184")
def ex2_C_1(d, nmax=3):
    brute = []
    for n in range(1, nmax + 1):
        k = 3
        while AH.min_edges_brute(k) < n:
            k += 1
        brute.append(k)
    best = d.value("k 邊形 → 三角形的最大 |度數|（k = 3..9）", [AH.min_edges_brute(k) for k in range(3, 10)])
    d.say("L 至少 3 條邊（單純複形）；K → L 單純、度數 n 時，K 的每 3 條邊最多讓像繞一圈，所以 K 要 3|n| 條邊，而且夠用。")
    d.check("答案 3|n|：最少邊數", brute, [3 * n for n in range(1, nmax + 1)])
    d.check("第二種算法：暴力列舉所有頂點映射，最大 |度數| = ⌊k/3⌋", best, [k // 3 for k in range(3, 10)])

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ax.step(range(3, 10), best, where="post", color=PALETTE[0])
        ax.plot(range(3, 10), best, "o", color=PALETTE[0])
        ax.set_xlabel("K 的邊數 $k$")
        ax.set_ylabel("最大 $|\\deg|$")
        ax.set_title("$\\lfloor k/3\\rfloor$")


@demo("2.E", "習題 2.C.2：τ = 0 ⟺ deg f = (−1)^{n+1}", pages="p. 184")
def ex2_C_2(d, n=3, trials=12, seed=7):
    rng = random.Random(seed)
    R = []
    for _ in range(trials):
        p = list(range(n + 1))
        rng.shuffle(p)
        R.append(AH.lefschetz_cross(n, p, [rng.choice((-1, 1)) for _ in range(n + 1)]))
    R.append(AH.lefschetz_cross(n, list(range(n + 1)), [-1] * (n + 1)))
    d.value("(deg, τ)", [(r["deg"], r["homology"]) for r in R])
    d.say(f"τ(f) = 1 + (−1)ⁿ deg f：τ = 0 ⟺ deg f = (−1)^{{n+1}} = deg(−𝟙)；τ ≠ 0 時 f 必有不動點（Lefschetz）。")
    d.check("τ = 0 ⟺ deg = (−1)^{n+1}", [r["homology"] == 0 for r in R], [r["deg"] == (-1) ** (n + 1) for r in R])
    d.check("第二種算法：四種算法（同調、Hopf、χ(Fix)、幾何）一致", [len({r["homology"], r["hopf"], r["chi_fix"], r["geometric"]}) for r in R], [1] * len(R))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        ax.scatter([r["deg"] for r in R], [r["homology"] for r in R], s=60, color=PALETTE[0])
        ax.axhline(0, color="0.7")
        ax.set_xlabel("deg f")
        ax.set_ylabel("$\\tau(f)$")
        ax.set_title(f"$S^{n}$：$\\tau = 1 + (-1)^{n}\\deg f$")


@demo("2.E", "習題 2.C.4：單純同胚的 τ = χ(Fix)", pages="p. 184")
def ex2_C_4(d, ns=(1, 2, 3), per=4, seed=8):
    rng = random.Random(seed)
    R = []
    for n in ns:
        for _ in range(per):
            p = list(range(n + 1))
            rng.shuffle(p)
            R.append((n, AH.lefschetz_cross(n, p, [rng.choice((-1, 1)) for _ in range(n + 1)])))
    g3 = AH.genus3_rotation()
    d.value("(n, χ(Fix), Hopf 跡)", [(n, r["chi_fix"], r["hopf"]) for n, r in R])
    d.say("單純同胚 f：Hopf 跡 Σ(−1)^k tr(f_♯) 只數被 f 映到自己的單形（帶定向的正負號），= χ(Fix f)；孤立不動點時就是不動點個數。")
    d.check("χ(Fix f)（不動的單形，頂點軌道數）= 幾何的不動點集", [r["chi_fix"] for _, r in R], [r["geometric"] for _, r in R])
    d.check("第二種算法：Hopf 跡 = χ(Fix)；虧格 3 轉 π 沒有不動點，Hopf 跡 0 = τ", ([r["hopf"] for _, r in R], g3["hopf"], g3["tau"]),
            ([r["chi_fix"] for _, r in R], 0, 0))

    @d.plot
    def _(fig):
        ax = fig.add_subplot()
        x = np.arange(len(R))
        ax.bar(x - 0.2, [r["chi_fix"] for _, r in R], 0.4, color=PALETTE[0], label="$\\chi(\\mathrm{Fix})$")
        ax.bar(x + 0.2, [r["hopf"] for _, r in R], 0.4, color=PALETTE[1], label="Hopf 跡")
        ax.set_xticks(x)
        ax.set_xticklabels([f"$S^{n}$" for n, _ in R], fontsize=7)
        ax.legend()
        ax.set_title("$\\tau(f) = \\chi(\\mathrm{Fix}\\, f)$")
