# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/utils/at_homology.py 複製；請改 hatcher_at 那份再同步。
"""
at_homology.py —— Hatcher《Algebraic Topology》第 2 章（同調；含 2.A、2.B、2.C）的數學（純 Python＋numpy＋sympy，不 import manim）

（本檔的相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\codes\\ 為基準。）
    python utils/at_homology.py            自我測試 check()（約 10 秒），最後印出「at_homology：…全部驗證通過」
    python utils/at_homology.py --summary  另外印出 A201–A217 畫面上的每一個數字（screen_numbers()）
場景、講義（notes\\ch2\\make_figs.py）、演示庫（codes\\demos\\ch2.py）的數字都從這裡取；每個數字在 check() 裡用兩種獨立的算法核對。
式子、書頁、行號見 ref\\md\\ch2_formulas.md。第 0 章 at_cells（AC：胞腔計數、χ）、第 1 章 at_pi1（AP：字、交換化、Todd–Coxeter）照用。
整數矩陣一律是 numpy 的 object 陣列（元素是 Python int，不會溢位）；sympy 只在 homology_sympy()、rank_Q() 裡用（延後 import）。

一、整數矩陣與 Smith 標準形
    Z(A, shape=None)：任何 2D → object 陣列；eye(n)、mm(A, B)（矩陣乘法，空矩陣也可）
    smith(A, steps=False) → SmithResult(D, U, V, Ui, Vi, diag, steps)：U·A·V = D（對角、d1 | d2 | …、非負），U、V 么模，Ui = U⁻¹、Vi = V⁻¹；
      steps=True 時 steps = [(op, D 的快照)]，op = ("rswap", i, j)、("radd", i, j, q)（R_i += q·R_j）、("rneg", i)、("cswap", …)、("cadd", …)、("cneg", …)
      op_tex(op, row_names, col_names) → 字幕用的 TeX（例 "R_{b}\\to R_{b}-R_{a}"）
    smith_sympy_diag(A)（sympy 的對角，取絕對值）、cokernel(M) → 群 ℤ^m / Im M
    群記成 (rank, (撓係數…))；group_tex(G)（ℤ^2⊕ℤ_2）、hstar_tex(Gs)（(ℤ,ℤ⊕ℤ_2,0)）、chain_tex(vec, names)（"a-b+2c"）
    rank_mod_p(M, p)、rank_Q(M)（sympy）、det_int(M)（Bareiss）
二、鏈複形
    ChainComplex(dims, d={n: ∂_n}, names={n: [名稱]})：∂_n 是 c_{n-1} × c_n 矩陣。.d(n)、.dim(n)、.top、.check()（∂∂ = 0）、
      .homology() → [HGroup(rank, torsion, free_gens, torsion_gens)]（自己的 Smith，含代表元）、.groups()、.homology_sympy()（第二種算法：秩＋不變因子）、
      .betti()、.chi_cells()、.chi_betti()、.reduced_groups()、.tex()、.dims_mod_p(p)、.dims_Q()、.tensor(D)（積的鏈複形，Künneth）、
      .relative(sub)（相對鏈複形 C(X)/C(A)，sub = {n: [胞腔編號]}）、.cycle_tex(n, vec)
    homology_from(dims, d)、exact_at(f, g)（Im f = ker g？）、ses_exact(f, g)
三、Δ-複形與單純複形
    DeltaComplex(simplices={n: [名稱]}, faces={n: [(d_0 的編號, …, d_n 的編號)]})：.boundary(n)、.chain_complex()、.homology()、.groups()、.counts()、.chi、
      .check_identities()（d_i d_j = d_{j-1} d_i）、.index(n, 名稱)、.rep[n][k]（代表：(頂名, 局部頂點)）
    DeltaComplex.glue(tops=[(名稱, 維數)], identify=[(名稱或 None, (頂名, 局部頂點), (頂名, 局部頂點), …)])：保持順序地黏面（聯集–查找，子面自動跟著黏）
    DeltaComplex.simplicial(facets)：單純複形（頂點標號可排序）
    SQUARE_DELTA[kind]（kind = "T" | "RP2" | "K"：p. 102 的正方形：角、邊（字母、起點、終點）、U／L 的頂點順序、頂點名）、square_delta(kind)
    書上的例子：toy_complex(k)（2.0 的 X_1–X_4）、delta_circle()、delta_sphere(n)（兩個 n 單形，E2.5）、simplex_boundary(n)（∂Δ^{n+1}）、
      parachute()（習題 4）、ex2_klein()（習題 2）、ex6(n)（ℤ_{2^n}）、ex7()（一個 3 單形的 S³）、ex8(n)（n 個四面體的透鏡）、ex9(n)、
      points(k)（k 個點）、TORUS7（7 頂點環面）、RP2_6（6 頂點 ℝP²）、skeleton_of_simplex(n, k)（習題 2.2.16）
    cross_polytope(n, mode)：頂點 ±e_i 的 Sⁿ；mode = "sphere" | "rp"（對蹠全黏 = ℝPⁿ，習題 2.1.3）| "equator"（只黏赤道，習題 2.2.10）
    fboundary(chain)（形式鏈 {頂點元組: 係數} 的邊界）、dd_terms(n)（∂∂[v_0..v_n] 的項與兩兩抵消的配對，L2.1）
    prism_chain(idx)（P[v_{i0}..v_{ik}] = Σ(−1)^j[v..v_{ij}, w_{ij}..w]）、prism_identity(n)（∂P = W − V − P∂）、
      prism_tetra(n)（Δⁿ×I 的 n+1 個單形座標）、prism_volumes(n)、prism_locate(t, s)（公式）／prism_locate_solve（解線性方程）
    barycentric(facets)（重心細分：面的鏈）、face_poset(n)、nerve_counts(poset, k, strict)（Bℭ 的 k 維單形數）、
      subdivide(simplices, times)、diameter(S)、subdivision_diameters(times)、sd_locate(t)（習題 24：排序）／sd_locate_solve
四、胞腔同調
    cw_presentation(gens, relators)（一個 0 胞腔；d₂ = 指數和）、cw_surface(g)（M_g）、cw_nonorientable(g)（N_g）、cw_rp(n)、cw_cp(n)、
      cw_lens(m, n)（L_m(ℓ_1..ℓ_n)，2n−1 維）、cw_moore(m, n)、cw_rp_quot(n, m)（ℝPⁿ/ℝP^m）、cw_acyclic()（E2.38）、cw_sphere(n)、cw_circle()、cw_klein()
    cube_complex(kind)（kind = "T3" | "KxS1" | "quarter"：立方體對面相黏的胞腔鏈複形，由黏貼映射自動算 d₁、d₂、d₃）、CUBE_MAPS、cube_marker(kind, axis)
    lens_partner(m, l, theta)、lens_classes(m)（Reidemeister：同胚類）、lens_homotopy_classes(m)（ℓ ≡ ±k²ℓ'）
五、度數
    circle_degree(F)（提升的總增量／2π）、preimages(F, y)（原像與局部度數 = F' 的正負號）、WIGGLE（局部度數 +、−、+ 的例子）、
    cross_map(n, perm, signs)（交叉多胞形上的帶號置換的鏈映射）、chain_degree(n, perm, signs)（作用在 H_n 生成元上）、
    tangent_field(x)（S^{2k−1} 上的 (−x₂, x₁, −x₄, x₃, …)）
六、MV、映射環面、係數
    klein_mv()、mv_cokernel(target_rel, phi)、x28(kind)、x29_double(g)、
    mapping_torus(C, f)（錐的鏈複形）、mapping_torus_les(fH)（coker(1−f_*) ⊕ ker(1−f_*)）、X30_MAPS
    coeff_formula(groups, m)（習題 43(c)：各維的 ℤ_m 係數同調，列出循環群的階）、induced_rank_mod_p(...)
七、Lefschetz 與單純逼近
    lefschetz_torus(A) → (1 − tr + det, det(I − A), 不動點數)、torus_fixed_points(A)、lefschetz_sphere(n, d)、
    genus3_rotation()（E2C.4 的 H₁ 矩陣與跡）、lefschetz_cross(n, perm, signs)（同調的跡＝Hopf 跡＝χ(Fix)＝幾何的 Fix）、
    simplicial_approx_circle(F, n)（S¹ → S¹：細分到星落在星裡）、min_edges_brute(k)
八、2.A、2.B、2.3
    hurewicz(gens, relators)（AP 的交換化 vs 胞腔 H₁）、square_chain()、product_chain()、horned_word(n)、sphere_complement(n, k)、
    complement_x1(n, k, l, disjoint)、odd_map_parity(k)、quaternion_square_roots()
九、screen_numbers() → {幕: {名稱: 值}}；exercise_answers()；check()
"""
from __future__ import annotations

import functools
import itertools
import math
import sys
from collections import namedtuple
from fractions import Fraction

import numpy as np

try:                                    # hatcher_at：codes/utils/at_homology.py（utils 套件）
    from . import at_cells as AC
    from . import at_pi1 as AP
except ImportError:
    try:                                # combkit：combkit/at_homology.py
        from .. import at_cells as AC  # type: ignore
        from .. import at_pi1 as AP  # type: ignore
    except (ImportError, ValueError):   # 直接執行 python utils/at_homology.py
        import at_cells as AC  # type: ignore
        import at_pi1 as AP  # type: ignore

PI = math.pi
TAU = 2 * math.pi


# =============================================================================
# 一、整數矩陣與 Smith 標準形
# =============================================================================
def Z(A, shape=None) -> np.ndarray:
    """任何 2D（list、numpy、object 陣列）→ object 陣列（Python int）。空矩陣用 shape 指定形狀。"""
    if isinstance(A, np.ndarray) and A.ndim == 2:
        src = A
    else:
        rows = [list(r) for r in A] if A is not None else []
        if shape is None:
            shape = (len(rows), len(rows[0]) if rows else 0)
        out = np.zeros(shape, dtype=object)
        for i, r in enumerate(rows):
            for j, x in enumerate(r):
                out[i, j] = int(x)
        return out
    out = np.zeros(src.shape, dtype=object)
    for idx in itertools.product(*[range(s) for s in src.shape]):
        out[idx] = int(src[idx])
    return out


def eye(n: int) -> np.ndarray:
    out = np.zeros((n, n), dtype=object)
    for i in range(n):
        out[i, i] = 1
    return out


def mm(A, B) -> np.ndarray:
    """整數矩陣乘法（object 陣列；內維為 0 時回傳零矩陣）。"""
    m, k = A.shape
    k2, n = B.shape
    assert k == k2, (A.shape, B.shape)
    if k == 0 or m == 0 or n == 0:
        return np.zeros((m, n), dtype=object)
    return np.dot(A.astype(object), B.astype(object))


def is_zero(A) -> bool:
    return all(x == 0 for x in np.asarray(A, dtype=object).ravel())


SmithResult = namedtuple("SmithResult", "D U V Ui Vi diag steps")


def smith(A, steps: bool = False) -> SmithResult:
    """整數 Smith 標準形：U·A·V = D。每一步是初等列（row）／行（column）運算，同時更新 U、V 與它們的逆。
    主元取剩下子矩陣裡絕對值最小的非零元；消去用最近整數商（|餘數| ≤ |主元|/2）；不整除時把那一列加到主元列。"""
    D = Z(A).copy()
    m, n = D.shape
    U, Ui, V, Vi = eye(m), eye(m), eye(n), eye(n)
    log = []

    def rec(op):
        if steps:
            log.append((op, D.copy()))

    def rswap(i, j):
        D[[i, j], :] = D[[j, i], :]
        U[[i, j], :] = U[[j, i], :]
        Ui[:, [i, j]] = Ui[:, [j, i]]
        rec(("rswap", i, j))

    def radd(i, j, q):                       # R_i += q R_j
        D[i, :] = D[i, :] + q * D[j, :]
        U[i, :] = U[i, :] + q * U[j, :]
        Ui[:, j] = Ui[:, j] - q * Ui[:, i]
        rec(("radd", i, j, q))

    def rneg(i):
        D[i, :] = -D[i, :]
        U[i, :] = -U[i, :]
        Ui[:, i] = -Ui[:, i]
        rec(("rneg", i))

    def cswap(i, j):
        D[:, [i, j]] = D[:, [j, i]]
        V[:, [i, j]] = V[:, [j, i]]
        Vi[[i, j], :] = Vi[[j, i], :]
        rec(("cswap", i, j))

    def cadd(i, j, q):                       # C_i += q C_j
        D[:, i] = D[:, i] + q * D[:, j]
        V[:, i] = V[:, i] + q * V[:, j]
        Vi[j, :] = Vi[j, :] - q * Vi[i, :]
        rec(("cadd", i, j, q))

    t = 0
    while t < min(m, n):
        nz = [(abs(D[i, j]), i, j) for i in range(t, m) for j in range(t, n) if D[i, j] != 0]
        if not nz:
            break
        _, i, j = min(nz)
        if i != t:
            rswap(t, i)
        if j != t:
            cswap(t, j)
        while True:
            for i in range(t + 1, m):
                if D[i, t] != 0:
                    q = round(Fraction(D[i, t], D[t, t]))
                    if q:
                        radd(i, t, -q)
            for j in range(t + 1, n):
                if D[t, j] != 0:
                    q = round(Fraction(D[t, j], D[t, t]))
                    if q:
                        cadd(j, t, -q)
            rest = [(abs(D[i, t]), i, "r") for i in range(t + 1, m) if D[i, t] != 0] + \
                   [(abs(D[t, j]), j, "c") for j in range(t + 1, n) if D[t, j] != 0]
            if rest:
                _, k, kind = min(rest)
                rswap(t, k) if kind == "r" else cswap(t, k)
                continue
            bad = next(((i, j) for i in range(t + 1, m) for j in range(t + 1, n) if D[i, j] % D[t, t] != 0), None)
            if bad is None:
                break
            radd(t, bad[0], 1)
        if D[t, t] < 0:
            rneg(t)
        t += 1
    diag = [int(D[k, k]) for k in range(min(m, n))]
    return SmithResult(D, U, V, Ui, Vi, diag, log)


def op_tex(op, row_names=None, col_names=None) -> str:
    """smith(steps=True) 的一步 → TeX（列 R、行 C；給名稱時用名稱當下標）。"""
    def rn(i):
        return row_names[i] if row_names else str(i + 1)

    def cn(i):
        return col_names[i] if col_names else str(i + 1)

    kind = op[0]
    if kind in ("rswap", "cswap"):
        L, f = ("R", rn) if kind == "rswap" else ("C", cn)
        return rf"{L}_{{{f(op[1])}}}\leftrightarrow {L}_{{{f(op[2])}}}"
    if kind in ("rneg", "cneg"):
        L, f = ("R", rn) if kind == "rneg" else ("C", cn)
        return rf"{L}_{{{f(op[1])}}}\to -{L}_{{{f(op[1])}}}"
    L, f = ("R", rn) if kind == "radd" else ("C", cn)
    i, j, q = op[1], op[2], op[3]
    coef = "+" if q == 1 else "-" if q == -1 else (f"+{q}" if q > 0 else f"{q}")
    return rf"{L}_{{{f(i)}}}\to {L}_{{{f(i)}}}{coef}{L}_{{{f(j)}}}"


def smith_sympy_diag(A) -> list:
    """第二種算法：sympy 的 smith_normal_form 對角（取絕對值，依整除排序）。"""
    from sympy import Matrix, ZZ
    from sympy.matrices.normalforms import smith_normal_form
    A = Z(A)
    if 0 in A.shape:
        return []
    S = smith_normal_form(Matrix(A.tolist()), domain=ZZ)
    d = [abs(int(S[i, i])) for i in range(min(A.shape))]
    nz = sorted(x for x in d if x)
    return nz + [0] * (len(d) - len(nz))


def det_int(M) -> int:
    """整數方陣的行列式（Bareiss，無分數）。"""
    A = [[int(x) for x in row] for row in Z(M).tolist()]
    n = len(A)
    if n == 0:
        return 1
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if sw is None:
                return 0
            A[k], A[sw] = A[sw], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def rank_mod_p(M, p: int) -> int:
    """GF(p) 上的秩（高斯消去）。"""
    A = [[int(x) % p for x in row] for row in Z(M).tolist()]
    if not A or not A[0]:
        return 0
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c]), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [x * inv % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % p for x, y in zip(A[i], A[r])]
        r += 1
        if r == m:
            break
    return r


def rank_Q(M) -> int:
    from sympy import Matrix
    M = Z(M)
    if 0 in M.shape:
        return 0
    return int(Matrix(M.tolist()).rank())


def group(rank: int, torsion=()) -> tuple:
    return (int(rank), tuple(sorted(int(d) for d in torsion if d > 1)))


def cokernel(M, rows: int = None) -> tuple:
    """ℤ^rows / Im M（M 是 rows × k）→ 群 (rank, torsion)。"""
    M = Z(M) if rows is None else Z(M, (rows, len(M[0]) if len(M) else 0))
    S = smith(M)
    nz = [d for d in S.diag if d]
    return group(M.shape[0] - len(nz), nz)


def group_tex(G) -> str:
    r, tors = G
    parts = []
    if r == 1:
        parts.append(r"\mathbb{Z}")
    elif r > 1:
        parts.append(rf"\mathbb{{Z}}^{{{r}}}")
    for d in sorted(set(tors)):
        k = tors.count(d)
        parts.append(rf"\mathbb{{Z}}_{{{d}}}" + (rf"^{{{k}}}" if k > 1 else ""))
    return r"\oplus".join(parts) if parts else "0"


def hstar_tex(Gs) -> str:
    return "(" + ",".join(group_tex(G) for G in Gs) + ")"


def chain_tex(vec, names) -> str:
    """係數向量 → "a-b+2c"（係數 0 略去；全 0 → "0"）。"""
    out = ""
    for c, nm in zip(vec, names):
        c = int(c)
        if c == 0:
            continue
        sgn = "-" if c < 0 else ("+" if out else "")
        mag = "" if abs(c) == 1 else str(abs(c))
        out += f"{sgn}{mag}{nm}"
    return out or "0"


# =============================================================================
# 二、鏈複形
# =============================================================================
HGroup = namedtuple("HGroup", "rank torsion free_gens torsion_gens")


class ChainComplex:
    """C_top → … → C_1 → C_0 → 0；d[n] 是 ∂_n：C_n → C_{n−1}（c_{n−1} × c_n 的整數矩陣）。names[n] 是基底的名稱。"""

    def __init__(self, dims, d=None, names=None, title=""):
        self.dims = [int(x) for x in dims]
        self.top = len(self.dims) - 1
        self._d = {}
        for n, M in (d or {}).items():
            M = Z(M, (self.dim(n - 1), self.dim(n))) if (not isinstance(M, np.ndarray) and len(M) == 0) else Z(M)
            assert M.shape == (self.dim(n - 1), self.dim(n)), (title, n, M.shape)
            self._d[n] = M
        self.names = names or {}
        self.title = title
        self._H = None

    def dim(self, n: int) -> int:
        return self.dims[n] if 0 <= n <= self.top else 0

    def d(self, n: int) -> np.ndarray:
        if n in self._d:
            return self._d[n]
        return np.zeros((self.dim(n - 1), self.dim(n)), dtype=object)

    def name(self, n: int) -> list:
        return self.names.get(n) or [f"e^{n}_{{{k}}}" for k in range(self.dim(n))]

    def check(self) -> bool:
        return all(is_zero(mm(self.d(n), self.d(n + 1))) for n in range(1, self.top + 1))

    def homology(self) -> list:
        """自己的 Smith 標準形：H_n = ker ∂_n / Im ∂_{n+1}，含代表元（free_gens：自由生成元；torsion_gens：[(階, 向量)]）。"""
        if self._H is not None:
            return self._H
        out = []
        for n in range(self.top + 1):
            dn, dn1 = self.d(n), self.d(n + 1)
            S = smith(dn)
            r = sum(1 for x in S.diag if x)
            K = S.V[:, r:]
            assert is_zero(mm(S.Vi[:r, :], dn1)) if r else True
            M = mm(S.Vi[r:, :], dn1)
            T = smith(M)
            G = mm(K, T.Ui)
            s = sum(1 for x in T.diag if x)
            free = [list(G[:, i]) for i in range(s, G.shape[1])]
            tors = [(T.diag[i], list(G[:, i])) for i in range(s) if T.diag[i] > 1]
            out.append(HGroup(G.shape[1] - s, [d for d, _ in tors], free, tors))
        self._H = out
        return out

    def groups(self) -> list:
        return [group(h.rank, h.torsion) for h in self.homology()]

    def homology_sympy(self) -> list:
        """第二種算法：rank H_n = c_n − rk ∂_n − rk ∂_{n+1}（sympy 的秩），撓係數＝∂_{n+1} 的不變因子 > 1（sympy Smith）。"""
        out = []
        for n in range(self.top + 1):
            r = rank_Q(self.d(n)) if n > 0 else 0
            r1 = rank_Q(self.d(n + 1))
            inv = smith_sympy_diag(self.d(n + 1))
            out.append(group(self.dim(n) - r - r1, [x for x in inv if x > 1]))
        return out

    def betti(self) -> list:
        return [g[0] for g in self.groups()]

    def chi_cells(self) -> int:
        return sum((-1) ** n * c for n, c in enumerate(self.dims))

    def chi_betti(self) -> int:
        return sum((-1) ** n * b for n, b in enumerate(self.betti()))

    def reduced_groups(self) -> list:
        G = self.groups()
        if G and G[0][0] > 0:
            G[0] = (G[0][0] - 1, G[0][1])
        return G

    def tex(self, reduced: bool = False) -> str:
        return hstar_tex(self.reduced_groups() if reduced else self.groups())

    def dims_mod_p(self, p: int) -> list:
        return [self.dim(n) - (rank_mod_p(self.d(n), p) if n > 0 else 0) - rank_mod_p(self.d(n + 1), p) for n in range(self.top + 1)]

    def dims_Q(self) -> list:
        return [self.dim(n) - (rank_Q(self.d(n)) if n > 0 else 0) - rank_Q(self.d(n + 1)) for n in range(self.top + 1)]

    def tensor(self, other: "ChainComplex", title="") -> "ChainComplex":
        """積的鏈複形：(C⊗D)_n = ⊕ C_p⊗D_q，∂(x⊗y) = ∂x⊗y + (−1)^p x⊗∂y（胞腔積 e^p×e^q）。"""
        top = self.top + other.top
        basis = {n: [(p, i, n - p, j) for p in range(n + 1) for i in range(self.dim(p)) for j in range(other.dim(n - p))]
                 for n in range(top + 1)}
        idx = {n: {b: k for k, b in enumerate(basis[n])} for n in basis}
        d = {}
        for n in range(1, top + 1):
            M = np.zeros((len(basis[n - 1]), len(basis[n])), dtype=object)
            for col, (p, i, q, j) in enumerate(basis[n]):
                if p > 0:
                    dp = self.d(p)
                    for i2 in range(self.dim(p - 1)):
                        if dp[i2, i]:
                            M[idx[n - 1][(p - 1, i2, q, j)], col] += dp[i2, i]
                if q > 0:
                    dq = other.d(q)
                    for j2 in range(other.dim(q - 1)):
                        if dq[j2, j]:
                            M[idx[n - 1][(p, i, q - 1, j2)], col] += (-1) ** p * dq[j2, j]
            d[n] = M
        names = {n: [f"{self.name(p)[i]}\\times {other.name(q)[j]}" for (p, i, q, j) in basis[n]] for n in basis}
        return ChainComplex([len(basis[n]) for n in range(top + 1)], d, names, title)

    def relative(self, sub: dict, title="") -> "ChainComplex":
        """相對鏈複形 C(X)/C(A)：sub = {n: [A 的 n 胞腔編號]}（A 必須是子複形）。"""
        keep = {n: [k for k in range(self.dim(n)) if k not in set(sub.get(n, []))] for n in range(self.top + 1)}
        for n in range(1, self.top + 1):                                # 子複形：∂(A 的胞腔) 落在 A 裡
            for k in sub.get(n, []):
                assert all(self.d(n)[i, k] == 0 for i in keep[n - 1]), "sub 不是子複形"
        d = {n: self.d(n)[np.ix_(keep[n - 1], keep[n])] if keep[n - 1] and keep[n] else
             np.zeros((len(keep[n - 1]), len(keep[n])), dtype=object) for n in range(1, self.top + 1)}
        names = {n: [self.name(n)[k] for k in keep[n]] for n in keep}
        return ChainComplex([len(keep[n]) for n in range(self.top + 1)], d, names, title)

    def cycle_tex(self, n: int, vec) -> str:
        return chain_tex(vec, self.name(n))


def homology_from(dims, d) -> list:
    return ChainComplex(dims, d).groups()


def exact_at(f, g) -> bool:
    """A --f--> B --g--> C 在 B 正合（整數矩陣）：g·f = 0 且 ker g / Im f = 0。"""
    f, g = Z(f), Z(g)
    if not is_zero(mm(g, f)):
        return False
    C2 = ChainComplex([g.shape[0], g.shape[1], f.shape[1]], {1: g, 2: f})
    return C2.groups()[1] == (0, ())


# =============================================================================
# 三、Δ-複形與單純複形
# =============================================================================
class DeltaComplex:
    """simplices[n] = 名稱的串列；faces[n][k] = (d_0, …, d_n)：第 k 個 n 單形去掉第 i 個頂點得到的 (n−1) 單形的編號。"""

    def __init__(self, simplices: dict, faces: dict, rep=None, title=""):
        self.simplices = {n: list(v) for n, v in simplices.items() if len(v)}
        self.faces = {n: [tuple(f) for f in v] for n, v in faces.items()}
        self.top = max(self.simplices) if self.simplices else -1
        self.rep = rep or {}
        self.title = title
        self._C = None

    def counts(self) -> tuple:
        return tuple(len(self.simplices.get(n, [])) for n in range(self.top + 1))

    @property
    def chi(self) -> int:
        return sum((-1) ** n * c for n, c in enumerate(self.counts()))

    def index(self, n: int, name: str) -> int:
        return self.simplices[n].index(name)

    def boundary(self, n: int) -> np.ndarray:
        rows, cols = len(self.simplices.get(n - 1, [])), len(self.simplices.get(n, []))
        M = np.zeros((rows, cols), dtype=object)
        if n >= 1:
            for k, fs in enumerate(self.faces.get(n, [])):
                for i, j in enumerate(fs):
                    M[j, k] += (-1) ** i
        return M

    def chain_complex(self) -> ChainComplex:
        if self._C is None:
            dims = list(self.counts())
            self._C = ChainComplex(dims, {n: self.boundary(n) for n in range(1, self.top + 1)},
                                   {n: self.simplices[n] for n in range(self.top + 1)}, self.title)
        return self._C

    def homology(self) -> list:
        return self.chain_complex().homology()

    def groups(self) -> list:
        return self.chain_complex().groups()

    def check_identities(self) -> bool:
        for n in range(2, self.top + 1):
            for fs in self.faces[n]:
                for i in range(n + 1):
                    for j in range(i + 1, n + 1):
                        if self.faces[n - 1][fs[j]][i] != self.faces[n - 1][fs[i]][j - 1]:
                            return False
        return True

    # ---------- 黏合 ----------
    @classmethod
    def glue(cls, tops, identify=(), title="") -> "DeltaComplex":
        """tops = [(名稱, 維數)]；identify = [(名稱或 None, (頂名, 局部頂點元組), (頂名, 局部頂點元組), …)]：
        把這些面依頂點順序黏在一起（第 k 個頂點對第 k 個頂點），子面自動跟著黏。局部頂點元組必須遞增。"""
        tidx = {nm: t for t, (nm, _) in enumerate(tops)}
        keys = []
        for t, (_, n) in enumerate(tops):
            for k in range(1, n + 2):
                keys += [(t, S) for S in itertools.combinations(range(n + 1), k)]
        parent = {k: k for k in keys}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def union(a, b):
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)

        pending = []
        for entry in identify:
            nm, fs = entry[0], [(tidx[f[0]], tuple(f[1])) for f in entry[1:]]
            for t, v in fs:
                assert list(v) == sorted(v) and len(set(v)) == len(v), f"局部頂點要遞增：{v}"
                assert len(v) == len(fs[0][1])
            for t, v in fs[1:]:
                t0, v0 = fs[0]
                for k in range(1, len(v) + 1):
                    for P in itertools.combinations(range(len(v)), k):
                        union((t0, tuple(v0[p] for p in P)), (t, tuple(v[p] for p in P)))
            if nm:
                pending.append((nm, fs[0]))
        order = sorted(keys, key=lambda k: (len(k[1]), k[0], k[1]))
        cls_index, simplices, rep = {}, {}, {}
        for k in order:
            r = find(k)
            n = len(k[1]) - 1
            if r not in cls_index:
                cls_index[r] = len(simplices.setdefault(n, []))
                simplices[n].append(None)
                rep.setdefault(n, []).append((tops[k[0]][0], k[1]))
        for t, (nm, n) in enumerate(tops):
            r = find((t, tuple(range(n + 1))))
            simplices[n][cls_index[r]] = nm
        for nm, f in pending:
            r = find(f)
            simplices[len(f[1]) - 1][cls_index[r]] = nm
        auto = {0: "v", 1: "e", 2: "f", 3: "t"}
        for n, lst in simplices.items():
            for i, x in enumerate(lst):
                if x is None:
                    lst[i] = f"{auto.get(n, 's' + str(n) + '_')}{i}"
        faces = {}
        for n in range(1, max(simplices) + 1):
            faces[n] = []
            for (tn, S) in rep[n]:
                t = tidx[tn]
                faces[n].append(tuple(cls_index[find((t, S[:i] + S[i + 1:]))] for i in range(len(S))))
        return cls(simplices, faces, rep, title)

    @classmethod
    def simplicial(cls, facets, title="") -> "DeltaComplex":
        """單純複形：facets 是頂點標號的元組（標號可排序）；每個單形的頂點依標號排序。"""
        allf = set()
        for F in facets:
            F = tuple(sorted(F))
            for k in range(1, len(F) + 1):
                allf.update(itertools.combinations(F, k))
        byd = {}
        for f in sorted(allf, key=lambda f: (len(f), f)):
            byd.setdefault(len(f) - 1, []).append(f)
        idx = {n: {f: i for i, f in enumerate(L)} for n, L in byd.items()}
        faces = {n: [tuple(idx[n - 1][f[:i] + f[i + 1:]] for i in range(len(f))) for f in byd[n]] for n in byd if n >= 1}
        names = {n: ["".join(str(x) for x in f) if all(len(str(x)) == 1 for x in f) else str(f) for f in L] for n, L in byd.items()}
        D = cls(names, faces, {n: [("K", f) for f in L] for n, L in byd.items()}, title)
        D.vertex_tuples = byd
        return D


# ---------- p. 102 的正方形：環面、ℝP²、Klein 瓶 ----------
SQUARE_CORNERS = {"LL": (0.0, 0.0), "LR": (1.0, 0.0), "UR": (1.0, 1.0), "UL": (0.0, 1.0)}
SQUARE_DELTA = {
    # edges: (字母, 起點角, 終點角)；U、L：三角形的頂點順序 v0 < v1 < v2；vnames：角的頂點名
    "T": dict(edges=[("a", "LL", "UL"), ("a", "LR", "UR"), ("b", "LL", "LR"), ("b", "UL", "UR"), ("c", "LL", "UR")],
              U=("LL", "UL", "UR"), L=("LL", "LR", "UR"), vnames={"LL": "v", "LR": "v", "UR": "v", "UL": "v"}),
    "RP2": dict(edges=[("a", "LL", "UL"), ("a", "UR", "LR"), ("b", "LL", "LR"), ("b", "UR", "UL"), ("c", "LL", "UR")],
                U=("LL", "UR", "UL"), L=("LL", "UR", "LR"), vnames={"LL": "v", "LR": "w", "UR": "v", "UL": "w"}),
    "K": dict(edges=[("a", "LL", "UL"), ("a", "UR", "LR"), ("b", "LL", "LR"), ("b", "UL", "UR"), ("c", "LL", "UR")],
              U=("LL", "UL", "UR"), L=("LL", "UR", "LR"), vnames={"LL": "v", "LR": "v", "UR": "v", "UL": "v"}),
}


def square_delta(kind: str) -> DeltaComplex:
    """p. 102 的 Δ-結構（kind = "T" | "RP2" | "K"）：由 SQUARE_DELTA 的角、邊、三角形頂點順序黏出（畫圖與計算同一份資料）。"""
    S = SQUARE_DELTA[kind]
    tri = {"U": S["U"], "L": S["L"]}
    groups = {}
    for (x, p, q) in S["edges"]:
        for T, order in tri.items():
            if p in order and q in order:
                i, j = order.index(p), order.index(q)
                assert i < j, f"{kind}：邊 {x} 的方向和 {T} 的頂點順序不合"
                groups.setdefault(x, []).append((T, (i, j)))
    ident = [(x, *fs) for x, fs in groups.items()]
    vg = {}
    for T, order in tri.items():
        for i, c in enumerate(order):
            vg.setdefault(S["vnames"][c], []).append((T, (i,)))
    ident += [(v, *fs) for v, fs in vg.items()]
    return DeltaComplex.glue([("U", 2), ("L", 2)], ident, title=kind)


def square_boundary_tex(kind: str) -> tuple:
    """(∂U, ∂L) 寫成 a、b、c 的組合（E2.3、E2.4、習題 5）。"""
    D = square_delta(kind)
    order = [D.simplices[1].index(x) for x in "abc"]
    return tuple(chain_tex([D.boundary(2)[i, c] for i in order], ["a", "b", "c"]) for c in (D.index(2, "U"), D.index(2, "L")))


def square_boundary_matrix(kind: str) -> np.ndarray:
    """∂₂ 的矩陣：列 a、b、c，行 U、L（A207 的 Smith 標準形從這裡開始）。"""
    D = square_delta(kind)
    order = [D.simplices[1].index(x) for x in "abc"]
    cols = [D.index(2, "U"), D.index(2, "L")]
    return D.boundary(2)[np.ix_(order, cols)]


def toy_complex(k: int) -> ChainComplex:
    """2.0 的 X_1 ⊂ X_2 ⊂ X_3 ⊂ X_4：頂點 x, y；邊 a, b, c, d（都從 x 到 y）；2 胞腔 A、B 沿 a − b；3 胞腔 C，∂C = A − B。"""
    d1 = [[-1, -1, -1, -1], [1, 1, 1, 1]]
    names = {0: ["x", "y"], 1: ["a", "b", "c", "d"]}
    if k == 1:
        return ChainComplex([2, 4], {1: d1}, names, "X_1")
    d2 = [[1, 1], [-1, -1], [0, 0], [0, 0]]
    if k == 2:
        return ChainComplex([2, 4, 1], {1: d1, 2: [[1], [-1], [0], [0]]}, {**names, 2: ["A"]}, "X_2")
    names2 = {**names, 2: ["A", "B"]}
    if k == 3:
        return ChainComplex([2, 4, 2], {1: d1, 2: d2}, names2, "X_3")
    return ChainComplex([2, 4, 2, 1], {1: d1, 2: d2, 3: [[1], [-1]]}, {**names2, 3: ["C"]}, "X_4")


def delta_circle() -> DeltaComplex:
    return DeltaComplex.glue([("e", 1)], [("v", ("e", (0,)), ("e", (1,)))], "S1")


def delta_sphere(n: int) -> DeltaComplex:
    """E2.5：兩個 n 單形 U、L，邊界依頂點順序黏起來。"""
    return DeltaComplex.glue([("U", n), ("L", n)], [(None, ("U", S), ("L", S)) for S in itertools.combinations(range(n + 1), n)],
                             f"S{n}")


def simplex_boundary(n: int) -> DeltaComplex:
    """∂Δ^{n+1} ≅ Sⁿ（單純複形）。"""
    return DeltaComplex.simplicial(list(itertools.combinations(range(n + 2), n + 1)), f"bd Delta{n + 1}")


def points(k: int) -> DeltaComplex:
    return DeltaComplex({0: [f"p{i}" for i in range(k)]}, {}, title=f"{k} points")


def parachute() -> DeltaComplex:
    """2.1 習題 4：Δ² 的三個頂點黏成一點。"""
    return DeltaComplex.glue([("T", 2)], [("v", ("T", (0,)), ("T", (1,)), ("T", (2,)))], "parachute")


def ex2_klein() -> DeltaComplex:
    """2.1 習題 2：Δ³ 的 [v0,v1] ~ [v1,v3]、[v0,v2] ~ [v2,v3]（形變收縮到 Klein 瓶）。"""
    return DeltaComplex.glue([("T", 3)], [(None, ("T", (0, 1)), ("T", (1, 3))), (None, ("T", (0, 2)), ("T", (2, 3)))], "ex2")


def ex6(n: int) -> DeltaComplex:
    """2.1 習題 6：Δ²_0 的三條邊黏成一條；i > 0：[v0,v1] ~ [v1,v2]，[v0,v2] ~ Δ²_{i−1} 的 [v0,v1]。"""
    tops = [(f"D{i}", 2) for i in range(n + 1)]
    ident = [("e0", ("D0", (0, 1)), ("D0", (1, 2)), ("D0", (0, 2)))]
    for i in range(1, n + 1):
        ident.append((f"e{i}", (f"D{i}", (0, 1)), (f"D{i}", (1, 2))))
        ident.append((None, (f"D{i}", (0, 2)), (f"D{i - 1}", (0, 1))))
    return DeltaComplex.glue(tops, ident, f"ex6({n})")


def ex7() -> DeltaComplex:
    """2.1 習題 7：一個 3 單形 T，[v0v1v2] ~ [v0v1v3]、[v0v2v3] ~ [v1v2v3] → S³。"""
    return DeltaComplex.glue([("T", 3)], [("F1", ("T", (0, 1, 2)), ("T", (0, 1, 3))), ("F2", ("T", (0, 2, 3)), ("T", (1, 2, 3)))], "ex7")


def ex8(n: int) -> DeltaComplex:
    """2.1 習題 8：n 個四面體 T_i（局部頂點 0 = 下 b、1 = 上 a、2 = c_i、3 = c_{i+1}）繞軸排一圈；
    T_i 的垂直面 [b,a,c_{i+1}] = T_{i+1} 的 [b,a,c_{i+1}]；T_i 的底 [b,c_i,c_{i+1}] = T_{i+1} 的頂 [a,c_{i+1},c_{i+2}]。"""
    tops = [(f"T{i}", 3) for i in range(n)]
    ident = []
    for i in range(n):
        j = (i + 1) % n
        ident.append((None, (f"T{i}", (0, 1, 3)), (f"T{j}", (0, 1, 2))))
        ident.append((None, (f"T{i}", (0, 2, 3)), (f"T{j}", (1, 2, 3))))
    return DeltaComplex.glue(tops, ident, f"ex8({n})")


def ex9(n: int) -> DeltaComplex:
    """2.1 習題 9：Δⁿ 的同維面全部黏在一起（每維一個單形）。"""
    ident = [(None, *[("T", S) for S in itertools.combinations(range(n + 1), k + 1)]) for k in range(n)]
    return DeltaComplex.glue([("T", n)], ident, f"ex9({n})")


TORUS7 = [tuple(sorted(((i) % 7, (i + 1) % 7, (i + 3) % 7))) for i in range(7)] + \
         [tuple(sorted(((i) % 7, (i + 2) % 7, (i + 3) % 7))) for i in range(7)]
RP2_6 = [(1, 2, 3), (1, 3, 4), (1, 4, 5), (1, 5, 6), (1, 2, 6), (2, 3, 5), (3, 4, 6), (2, 4, 5), (3, 5, 6), (2, 4, 6)]


def skeleton_of_simplex(n: int, k: int) -> DeltaComplex:
    """Δⁿ 的 k 維骨架（2.2 習題 16）。"""
    return DeltaComplex.simplicial(list(itertools.combinations(range(n + 1), k + 1)), f"Delta{n}^({k})")


@functools.lru_cache(maxsize=None)
def cross_polytope(n: int, mode: str = "sphere") -> DeltaComplex:
    """頂點 ±e_0, …, ±e_n 的 Sⁿ（單形＝帶號的指標子集，依指標排序）。mode = "sphere"；"rp"：σ ~ −σ（ℝPⁿ，2.1 習題 3）；
    "equator"：只有落在赤道 x_n = 0 的單形與它的對蹠黏（2.2 習題 10）。對蹠映射保持頂點順序，所以商仍是 Δ-複形。"""
    def norm(s):
        if mode == "rp" or (mode == "equator" and all(i < n for i, _ in s)):
            if s[0][1] < 0:
                s = tuple((i, -e) for i, e in s)
        return s

    byd = {}
    for k in range(n + 1):
        L = []
        for I in itertools.combinations(range(n + 1), k + 1):
            for sg in itertools.product((1, -1), repeat=k + 1):
                s = norm(tuple(zip(I, sg)))
                if s not in L:
                    L.append(s)
        byd[k] = L
    idx = {k: {s: i for i, s in enumerate(L)} for k, L in byd.items()}
    faces = {k: [tuple(idx[k - 1][norm(s[:i] + s[i + 1:])] for i in range(k + 1)) for s in byd[k]] for k in range(1, n + 1)}

    def nm(s):
        return "".join(("+" if e > 0 else "-") + str(i) for i, e in s)

    D = DeltaComplex({k: [nm(s) for s in L] for k, L in byd.items()}, faces, {k: [("X", s) for s in L] for k, L in byd.items()},
                     f"cross({n},{mode})")
    D.signed = byd
    return D


# ---------- 形式鏈（頂點元組） ----------
def fboundary(chain: dict) -> dict:
    out = {}
    for s, c in chain.items():
        for i in range(len(s)):
            f = s[:i] + s[i + 1:]
            out[f] = out.get(f, 0) + (-1) ** i * c
    return {k: v for k, v in out.items() if v}


def fadd(*chains) -> dict:
    out = {}
    for ch in chains:
        for k, v in ch.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def fscale(ch: dict, c: int) -> dict:
    return {k: c * v for k, v in ch.items() if c * v}


def dd_terms(n: int = 3) -> dict:
    """L2.1：∂∂[v_0..v_n] 展開成 (n+1)n 項（先刪 v_i 再刪剩下的第 j 個），每項 (面, 正負號, 先刪的頂點, 後刪的頂點)；pairs：互相抵消的兩項編號。"""
    terms = []
    s = tuple(range(n + 1))
    for i in range(n + 1):
        f = s[:i] + s[i + 1:]
        for j in range(n):
            g = f[:j] + f[j + 1:]
            terms.append((g, (-1) ** (i + j), s[i], f[j]))
    pairs = []
    used = set()
    for a, ta in enumerate(terms):
        if a in used:
            continue
        b = next(b for b, tb in enumerate(terms) if b not in used and b != a and tb[0] == ta[0] and tb[1] == -ta[1])
        used |= {a, b}
        pairs.append((a, b))
    return dict(terms=terms, pairs=pairs)


def prism_chain(idx) -> dict:
    """P[v_{i0}..v_{ik}] = Σ_j (−1)^j [v_{i0}..v_{ij}, w_{ij}..w_{ik}]（頂點記成 ("v", i)、("w", i)）。"""
    idx = tuple(idx)
    out = {}
    for j in range(len(idx)):
        s = tuple(("v", i) for i in idx[: j + 1]) + tuple(("w", i) for i in idx[j:])
        out[s] = out.get(s, 0) + (-1) ** j
    return out


def prism_apply(chain: dict) -> dict:
    """P 線性地作用在 v 的形式鏈上。"""
    return fadd(*[fscale(prism_chain([i for _, i in s]), c) for s, c in chain.items()])


def prism_identity(n: int) -> bool:
    """∂P(σ) = W(σ) − V(σ) − P(∂σ)（頂 − 底 − 側），σ = [v_0..v_n]。"""
    s = tuple(("v", i) for i in range(n + 1))
    lhs = fboundary(prism_chain(range(n + 1)))
    top = {tuple(("w", i) for i in range(n + 1)): 1}
    side = prism_apply(fboundary({s: 1}))
    rhs = fadd(top, {s: -1}, fscale(side, -1))
    return lhs == rhs


def prism_tetra(n: int) -> list:
    """Δⁿ×I 的 n+1 個 (n+1) 單形 [v_0..v_i, w_i..w_n] 的座標（Δⁿ = conv(0, e_1, …, e_n) ⊂ ℝⁿ，高度在最後一個座標）。"""
    V = [np.zeros(n + 1)] + [np.eye(n + 1)[k] for k in range(n)]
    W = [v + np.eye(n + 1)[n] for v in V]
    return [np.array(V[: i + 1] + W[i:]) for i in range(n + 1)]


def prism_volumes(n: int) -> list:
    return [Fraction(abs(round(np.linalg.det(T[1:] - T[0]))), math.factorial(n + 1)) for T in prism_tetra(n)]


def prism_locate(t, s) -> int:
    """點（Δⁿ 的重心座標 t，高度 s）在第幾塊：tail_{i+1} ≤ s ≤ tail_i，tail_i = Σ_{k≥i} t_k（公式）。"""
    tail = [sum(t[i:]) for i in range(len(t))] + [0.0]
    for i in range(len(t)):
        if tail[i + 1] - 1e-12 <= s <= tail[i] + 1e-12:
            return i
    return -1


def _bary(T, x):
    A = np.vstack([T.T, np.ones(len(T))])
    return np.linalg.solve(A, np.append(x, 1.0)) if A.shape[0] == A.shape[1] else np.linalg.lstsq(A, np.append(x, 1.0), rcond=None)[0]


def prism_locate_solve(t, s) -> list:
    """第二種算法：解重心座標，列出所有包含這一點的單形。"""
    n = len(t) - 1
    V = [np.zeros(n)] + [np.eye(n)[k] for k in range(n)]
    x = np.append(sum(ti * v for ti, v in zip(t, V)), s)
    return [i for i, T in enumerate(prism_tetra(n)) if np.all(_bary(T, x) >= -1e-9)]


# ---------- 重心細分 ----------
def barycentric(facets) -> DeltaComplex:
    """單純複形的重心細分：頂點＝原來的面，單形＝嚴格遞增的面鏈。"""
    allf = set()
    for F in facets:
        F = tuple(sorted(F))
        for k in range(1, len(F) + 1):
            allf.update(itertools.combinations(F, k))
    faces = sorted(allf, key=lambda f: (len(f), f))
    fid = {f: i for i, f in enumerate(faces)}
    chains = []
    for F in facets:
        F = tuple(sorted(F))
        for perm in itertools.permutations(F):
            chains.append(tuple(fid[tuple(sorted(perm[: j + 1]))] for j in range(len(F))))
    D = DeltaComplex.simplicial(chains, "sd")
    D.face_list = faces
    return D


def face_poset(n: int) -> list:
    """Δⁿ 的面（非空頂點子集）＝偏序集 C(Δⁿ) 的元素（依包含）。"""
    return [S for k in range(1, n + 2) for S in itertools.combinations(range(n + 1), k)]


def nerve_counts(poset, k: int, strict: bool = True) -> int:
    """Bℭ 的 k 維單形數：長度 k+1 的字串 X_0 → … → X_k。strict=True 只數嚴格的鏈（＝重心細分）；False 連恆等態射一起數。"""
    le = (lambda a, b: set(a) < set(b)) if strict else (lambda a, b: set(a) <= set(b))
    cnt = 0
    for ch in itertools.product(poset, repeat=k + 1):
        if all(le(ch[i], ch[i + 1]) for i in range(k)):
            cnt += 1
    return cnt


EQ_TRIANGLE = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, math.sqrt(3) / 2]])


def subdivide(simplices, times: int = 1) -> list:
    """幾何重心細分 times 次：每個單形（(n+1)×d 座標）→ (n+1)! 塊，第 π 塊的頂點是 v_{π0}, …, v_{π0..πj} 的重心。"""
    out = [np.asarray(S, float) for S in simplices]
    for _ in range(times):
        nxt = []
        for S in out:
            for perm in itertools.permutations(range(len(S))):
                nxt.append(np.array([S[list(perm[: j + 1])].mean(axis=0) for j in range(len(S))]))
        out = nxt
    return out


def diameter(S) -> float:
    S = np.asarray(S, float)
    return max(float(np.linalg.norm(S[i] - S[j])) for i in range(len(S)) for j in range(i + 1, len(S)))


def subdivision_diameters(times: int = 4, base=EQ_TRIANGLE) -> list:
    """細分 k 次（k = 0..times）後最大的直徑。"""
    return [max(diameter(S) for S in subdivide([base], k)) for k in range(times + 1)]


def sd_locate(t) -> tuple:
    """習題 2.1.24：重心座標 t 的點落在 t_{i0} ≥ t_{i1} ≥ … 那一塊（回傳排列 (i0, …, in)）。"""
    return tuple(int(i) for i in sorted(range(len(t)), key=lambda i: (-t[i], i)))


def sd_locate_solve(t, base=None) -> list:
    """第二種算法：對每個排列解重心座標，回傳包含這點的排列。"""
    n = len(t) - 1
    base = np.eye(n + 1) if base is None else np.asarray(base, float)
    x = np.asarray(t, float) @ base
    out = []
    for perm in itertools.permutations(range(n + 1)):
        T = np.array([base[list(perm[: j + 1])].mean(axis=0) for j in range(n + 1)])
        A = np.vstack([T.T, np.ones(n + 1)])
        c = np.linalg.lstsq(A, np.append(x, 1.0), rcond=None)[0]
        if np.all(c >= -1e-9) and np.allclose(A @ c, np.append(x, 1.0)):
            out.append(perm)
    return out


# =============================================================================
# 四、胞腔同調
# =============================================================================
def _exp_sum(word: str, g: str) -> int:
    return AP.exp_sum(word, g)


def cw_presentation(gens: str, relators, title="", rel_names=None) -> ChainComplex:
    """一個 0 胞腔、每個生成元一個 1 胞腔、每個關係子一個 2 胞腔；d₁ = 0，d₂ 的 (g, r) 元＝r 裡 g 的指數和（胞腔邊界公式）。"""
    rels = [AP.parse(r) if not set(r) <= set(gens + gens.upper()) else r for r in relators]
    d2 = [[_exp_sum(r, g) for r in rels] for g in gens]
    names = {0: ["v"], 1: list(gens), 2: rel_names or [f"R_{{{i + 1}}}" for i in range(len(rels))]}
    return ChainComplex([1, len(gens), len(rels)], {1: Z([[0] * len(gens)], (1, len(gens))), 2: Z(d2, (len(gens), len(rels)))},
                        names, title)


def cw_surface(g: int) -> ChainComplex:
    return cw_presentation(AP.surface_gens(g), [AP.surface_relator(g)], f"M_{g}", ["e^2"])


def cw_nonorientable(g: int) -> ChainComplex:
    return cw_presentation("abcdefgh"[:g], [AP.nonorientable_relator(g)], f"N_{g}", ["e^2"])


def cw_klein() -> ChainComplex:
    return cw_presentation("ab", ["abAb"], "K", ["e^2"])


def cw_acyclic() -> ChainComplex:
    """E2.38：S¹∨S¹ 貼 a⁵b⁻³、b³(ab)⁻² 兩個 2 胞腔。"""
    return cw_presentation("ab", ["aaaaaBBB", "bbbBABA"], "acyclic")


ACYCLIC_RELATORS = ["aaaaaBBB", "bbbBABA"]


def _line_complex(dims, ds, title, names=None) -> ChainComplex:
    """每維至多一個胞腔的鏈複形：ds[k] = d_k（1×1 的數）。"""
    d = {k: [[v]] for k, v in ds.items() if dims[k] and dims[k - 1]}
    return ChainComplex(dims, d, names, title)


def cw_sphere(n: int) -> ChainComplex:
    return ChainComplex([1] + [0] * (n - 1) + [1], {}, {0: ["e^0"], n: [f"e^{n}"]}, f"S{n}") if n > 0 else ChainComplex([2], {}, None, "S0")


def cw_circle() -> ChainComplex:
    return ChainComplex([1, 1], {}, {0: ["v"], 1: ["e"]}, "S1")


def cw_rp(n: int) -> ChainComplex:
    """E2.42：ℝPⁿ 每維一個胞腔，d_k = 1 + (−1)^k。"""
    return _line_complex([1] * (n + 1), {k: 1 + (-1) ** k for k in range(1, n + 1)}, f"RP{n}",
                         {k: [f"e^{k}"] for k in range(n + 1)})


def cw_cp(n: int) -> ChainComplex:
    return ChainComplex([1 if k % 2 == 0 else 0 for k in range(2 * n + 1)], {}, {k: [f"e^{k}"] for k in range(0, 2 * n + 1, 2)}, f"CP{n}")


def cw_lens(m: int, n: int) -> ChainComplex:
    """E2.43：L_m(ℓ_1, …, ℓ_n)（2n−1 維），每維一個胞腔，d_k = 0（k 奇）、m（k 偶）。"""
    return _line_complex([1] * (2 * n), {k: (m if k % 2 == 0 else 0) for k in range(1, 2 * n)}, f"L_{m}",
                         {k: [f"e^{k}"] for k in range(2 * n)})


def cw_moore(m: int, n: int) -> ChainComplex:
    """E2.40：M(ℤ_m, n) = Sⁿ ∪_m e^{n+1}。"""
    dims = [1] + [0] * (n - 1) + [1, 1]
    return ChainComplex(dims, {n + 1: [[m]]}, {0: ["e^0"], n: [f"e^{n}"], n + 1: [f"e^{n + 1}"]}, f"M(Z{m},{n})")


def cw_rp_quot(n: int, m: int) -> ChainComplex:
    """2.2 習題 19：ℝPⁿ/ℝP^m 的胞腔：0 維一個、m+1..n 維各一個；d_{m+1} = 0，d_k = 1 + (−1)^k（k ≥ m+2）。"""
    dims = [1] + [0] * m + [1] * (n - m)
    ds = {k: 1 + (-1) ** k for k in range(m + 2, n + 1)}
    return _line_complex(dims, ds, f"RP{n}/RP{m}")


# ---------- 立方體對面相黏（E2.39、2.2 習題 11） ----------
def _rot(axis: int, quarter: int = 1) -> np.ndarray:
    """繞第 axis 軸轉 quarter·90°（右手）。"""
    M = np.eye(3, dtype=int)
    j, k = (axis + 1) % 3, (axis + 2) % 3
    for _ in range(quarter % 4):
        R = np.eye(3, dtype=int)
        R[j, j], R[j, k], R[k, j], R[k, k] = 0, -1, 1, 0
        M = R @ M
    return M


CUBE_MAPS = {
    # 每一對面 x_i = −1 → x_i = +1 的黏貼映射 p ↦ M p + t（立方體 [−1, 1]³；a 沿 x、c 沿 y（前後）、b 沿 z）
    "T3": [(np.eye(3, dtype=int), 2 * np.eye(3, dtype=int)[i]) for i in range(3)],
    "KxS1": [(np.eye(3, dtype=int), 2 * np.eye(3, dtype=int)[0]),
             (np.diag([1, -1, -1]), np.zeros(3, dtype=int)),                 # 前後兩面：繞左右（x）軸轉 180°
             (np.eye(3, dtype=int), 2 * np.eye(3, dtype=int)[2])],
    "quarter": [(_rot(i, 1), 2 * np.eye(3, dtype=int)[i]) for i in range(3)],  # 每對面轉四分之一圈
}
CUBE_EDGE_NAMES = ("a", "c", "b")        # 沿 x、y、z 的邊（T³ 時各一類）
CUBE_FACE_NAMES = ("A", "C", "B")        # 垂直於 x、y、z 的面


def _cube_glue(kind):
    maps = CUBE_MAPS[kind]
    verts = [tuple(p) for p in itertools.product((-1, 1), repeat=3)]

    def g(i, p):
        M, t = maps[i]
        return tuple(int(x) for x in M @ np.array(p) + t)

    vpar = {v: v for v in verts}

    def vfind(x):
        while vpar[x] != x:
            x = vpar[x]
        return x

    for i in range(3):
        for p in verts:
            if p[i] == -1:
                a, b = vfind(p), vfind(g(i, p))
                if a != b:
                    vpar[max(a, b)] = min(a, b)
    edges = [(p, j) for p in verts for j in range(3) if p[j] == -1]           # 邊 = (起點, 方向)，方向 +e_j
    epar = {e: (e, 1) for e in edges}

    def efind(e):
        s = 1
        while epar[e][0] != e:
            e, s2 = epar[e]
            s *= s2
        return e, s

    def edge_of(p, q):
        j = next(k for k in range(3) if p[k] != q[k])
        return ((p, j), 1) if p[j] == -1 else ((q, j), -1)

    for i in range(3):
        for (p, j) in edges:
            q = tuple(p[k] + (2 if k == j else 0) for k in range(3))
            if p[i] == -1 and q[i] == -1:
                e2, s = edge_of(g(i, p), g(i, q))
                (r1, s1), (r2, s2) = efind((p, j)), efind(e2)
                if r1 != r2:
                    lo, hi = sorted([(r1, s1), (r2, s2 * s)])
                    epar[hi[0]] = (lo[0], lo[1] * hi[1])
                else:
                    assert s1 == s2 * s, "邊的方向黏合矛盾"
    return verts, vfind, edges, efind, edge_of


def cube_complex(kind: str) -> ChainComplex:
    """立方體 [−1, 1]³ 對面相黏的胞腔鏈複形（kind = "T3" | "KxS1" | "quarter"）：
    0、1 胞腔＝頂點、邊的黏合類；2 胞腔＝三對面（以 +面、向外法向量定向）；3 胞腔＝立方體。
    d₂(F_i) = +面逆時針一圈的邊；d₃ = Σ (1 + ε_i) F_i，ε_i = −det(M_i)·(M_i)_{ii}（−面帶著向外的定向黏到 +面上的正負號）。"""
    maps = CUBE_MAPS[kind]
    verts, vfind, edges, efind, edge_of = _cube_glue(kind)
    vcls = sorted({vfind(v) for v in verts})
    ecls = sorted({efind(e)[0] for e in edges})
    d1 = np.zeros((len(vcls), len(ecls)), dtype=object)
    for k, (p, j) in enumerate(ecls):
        q = tuple(p[t] + (2 if t == j else 0) for t in range(3))
        d1[vcls.index(vfind(q)), k] += 1
        d1[vcls.index(vfind(p)), k] -= 1
    d2 = np.zeros((len(ecls), 3), dtype=object)
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        corners = []
        for (u, w) in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
            p = [0, 0, 0]
            p[i], p[j], p[k] = 1, u, w
            corners.append(tuple(p))
        for a in range(4):
            e, s = edge_of(corners[a], corners[(a + 1) % 4])
            r, s2 = efind(e)
            d2[ecls.index(r), i] += s * s2
    d3 = np.zeros((3, 1), dtype=object)
    for i in range(3):
        M = maps[i][0]
        eps = -int(round(np.linalg.det(M))) * int(M[i, i])
        d3[i, 0] = 1 + eps
    enames = []
    for (p, j) in ecls:
        nm = CUBE_EDGE_NAMES[j]
        enames.append(nm if nm not in enames else nm + "'")
    names = {0: [f"v{k}" for k in range(len(vcls))], 1: enames, 2: list(CUBE_FACE_NAMES), 3: ["e^3"]}
    return ChainComplex([len(vcls), len(ecls), 3, 1], {1: d1, 2: d2, 3: d3}, names, kind)


def cube_marker(kind: str, axis: int, size: float = 0.55) -> tuple:
    """在 −面 x_axis = −1 上畫一個 L 形記號（3 點折線），回傳 (−面上的點, 黏到 +面上的點)：畫面上兩個記號互相對應。"""
    M, t = CUBE_MAPS[kind][axis]
    j, k = (axis + 1) % 3, (axis + 2) % 3
    pts = []
    for (u, w) in ((-size, size), (-size, -size), (size, -size)):
        p = np.zeros(3)
        p[axis], p[j], p[k] = -1, u, w
        pts.append(p)
    pts = np.array(pts)
    img = np.array([M @ p + t for p in pts], dtype=float)
    return pts, img


# ---------- 透鏡空間 ----------
def lens_partner(m: int, l: int, theta: float) -> float:
    """L_{ℓ/m} 的透鏡：上面角度 θ 的點黏到下面角度 θ + 2πℓ/m 的點（對邊緣平面鏡射再轉 2πℓ/m）。"""
    return theta + TAU * l / m


def lens_classes(m: int) -> list:
    """Reidemeister：L_{ℓ/m} ≈ L_{ℓ'/m} ⟺ ℓ' ≡ ±ℓ^{±1}（mod m）；回傳 1..m−1 中與 m 互質的 ℓ 的分類。"""
    ls = [l for l in range(1, m) if math.gcd(l, m) == 1]
    out, seen = [], set()
    for l in ls:
        if l in seen:
            continue
        li = pow(l, -1, m)
        cl = sorted({x % m for x in (l, -l, li, -li)})
        seen |= set(cl)
        out.append(cl)
    return out


def lens_homotopy_classes(m: int) -> list:
    """L_m(1, ℓ) ≃ L_m(1, ℓ') ⟺ ℓ ≡ ±k²ℓ'（mod m），k 與 m 互質。"""
    ls = [l for l in range(1, m) if math.gcd(l, m) == 1]
    sq = {k * k % m for k in range(1, m) if math.gcd(k, m) == 1}
    out, seen = [], set()
    for l in ls:
        if l in seen:
            continue
        cl = sorted({(s * l * e) % m for s in sq for e in (1, -1)})
        seen |= set(cl)
        out.append(cl)
    return out


# =============================================================================
# 五、度數
# =============================================================================
def circle_degree(F, n: int = 2001) -> int:
    """S¹ → S¹ 的提升 F：ℝ → ℝ（角度，F(θ + 2π) = F(θ) + 2π·deg）：deg = (F(2π) − F(0))/2π。"""
    return int(round((F(TAU) - F(0.0)) / TAU))


def circle_degree_unwrap(F, n: int = 4001) -> int:
    """第二種算法：只看 e^{iF(θ)}（不用提升），展開角度。"""
    th = np.linspace(0, TAU, n)
    z = np.exp(1j * np.array([F(t) for t in th]))
    return int(round(np.sum(np.diff(np.unwrap(np.angle(z)))) / TAU))


def preimages(F, y: float, n: int = 4000, iters: int = 60) -> list:
    """y 在 S¹ 上的原像 θ ∈ [0, 2π) 與局部度數（F' 的正負號；正則值才有意義）。"""
    th = np.linspace(0.0, TAU, n + 1)
    vals = np.array([F(t) for t in th])
    lo, hi = math.floor((vals.min() - y) / TAU) - 1, math.ceil((vals.max() - y) / TAU) + 1
    out = []
    for m in range(lo, hi + 1):
        g = vals - (y + TAU * m)
        for k in range(n):
            if g[k] == 0 or g[k] * g[k + 1] < 0:
                a, b = th[k], th[k + 1]
                fa = F(a) - (y + TAU * m)
                for _ in range(iters):
                    c = (a + b) / 2
                    fc = F(c) - (y + TAU * m)
                    if fa * fc <= 0:
                        b = c
                    else:
                        a, fa = c, fc
                x = (a + b) / 2
                if x < TAU - 1e-9:
                    out.append((x, 1 if g[k + 1] > g[k] else -1))
    out.sort()
    return out


def zk(k: int):
    return lambda t: k * t


WIGGLE_A = 1.3


def WIGGLE(t):
    """度數 1、但會折返的圓映射 θ ↦ θ + 1.3 sin 2θ（某些原像的局部度數是 −1）。"""
    return t + WIGGLE_A * math.sin(2 * t)


WIGGLE_Y = PI / 2 + 0.25


def cross_map(n: int, perm, signs, mode: str = "sphere") -> dict:
    """交叉多胞形 Sⁿ 上的帶號置換 e_i ↦ signs[i]·e_{perm[i]}（線性映射限制在 ℓ¹ 球面上，是單純映射）：
    回傳 {k: C_k 上的鏈映射矩陣}（像單形的頂點依指標重排，乘排列的正負號）。"""
    D = cross_polytope(n, mode)
    out = {}
    for k in range(n + 1):
        L = D.signed[k]
        idx = {s: i for i, s in enumerate(L)}
        M = np.zeros((len(L), len(L)), dtype=object)
        for c, s in enumerate(L):
            img = [(perm[i], e * signs[i]) for i, e in s]
            order = sorted(range(len(img)), key=lambda a: img[a][0])
            sgn = _perm_sign(order)
            t = tuple(img[a] for a in order)
            if t not in idx:                                     # 商空間：換代表
                t = tuple((i, -e) for i, e in t)
            M[idx[t], c] += sgn
        out[k] = M
    return out


def _perm_sign(p) -> int:
    p = list(p)
    s = 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]
            p[i], p[j] = p[j], p[i]
            s = -s
    return s


def chain_degree(n: int, perm, signs) -> int:
    """帶號置換在 H_n(Sⁿ) = ℤ 的生成元 z 上：f_♯ z = d·z（d = 度數；第一種算法）。"""
    D = cross_polytope(n)
    C = D.chain_complex()
    z = C.homology()[n].free_gens[0]
    F = cross_map(n, perm, signs)[n]
    fz = list(mm(F, Z([z]).T)[:, 0])
    k = next(i for i, x in enumerate(z) if x)
    d = Fraction(fz[k], z[k])
    assert all(Fraction(a) == d * b for a, b in zip(fz, z))
    return int(d)


def signed_perm_det(perm, signs) -> int:
    """第二種算法：線性映射的行列式的正負號。"""
    n = len(perm)
    M = np.zeros((n, n))
    for i in range(n):
        M[perm[i], i] = signs[i]
    return int(round(np.linalg.det(M)))


def tangent_field(x) -> np.ndarray:
    """T2.28：S^{2k−1} 上的 v(x) = (−x₂, x₁, −x₄, x₃, …)。"""
    x = np.asarray(x, float)
    v = np.empty_like(x)
    v[0::2], v[1::2] = -x[1::2], x[0::2]
    return v


# =============================================================================
# 六、Mayer–Vietoris、映射環面、係數
# =============================================================================
def mv_cokernel(target_rel, phi) -> tuple:
    """Φ：ℤ^k → G（G = ℤ^m / ⟨target_rel 的行⟩）的餘核＝ℤ^m / ⟨target_rel, Φ 的行⟩。"""
    T = Z(target_rel) if len(target_rel) else None
    P = Z(phi)
    m = P.shape[0]
    cols = ([list(T[:, j]) for j in range(T.shape[1])] if T is not None else []) + [list(P[:, j]) for j in range(P.shape[1])]
    return cokernel(Z([list(r) for r in zip(*cols)], (m, len(cols))) if cols else Z([], (m, 0)))


def klein_mv() -> dict:
    """E2.47：K = 兩條 Möbius 帶 A、B，A∩B = 環帶；H₁(A∩B) = ℤ → H₁(A)⊕H₁(B) = ℤ²：1 ↦ (2, −2)。"""
    phi = Z([[2], [-2]])
    H1 = cokernel(phi)
    H2 = group(1 - rank_Q(phi), ())                       # ker Φ
    return dict(phi=(2, -2), H1=H1, H2=H2)


def x28(kind: str) -> dict:
    """2.2 習題 28：Möbius 帶沿邊界黏到 (a) T² 的 S¹×x₀、(b) ℝP² 的 ℝP¹。
    第一種算法（胞腔）：Möbius 帶 ≃ 中心圓 c，邊界 = 2c：多一個 1 胞腔 c、一個 2 胞腔 D，∂D = a − 2c；
    第二種算法（MV）：A = 曲面、B = Möbius ≃ S¹、A∩B = S¹：H₁ = (H₁(A)⊕ℤ)/Φ(1)，Φ(1) = (i_*(1), −2)。"""
    if kind == "a":
        C = ChainComplex([1, 3, 2], {1: Z([[0, 0, 0]]), 2: Z([[0, 1], [0, 0], [0, -2]])}, {1: ["a", "b", "c"], 2: ["U", "D"]}, "T2+Mob")
        mv_H1 = mv_cokernel([], [[1], [0], [-2]])
        mv_H2 = group(1, ())                              # H₂(A) = ℤ，ker Φ₁ = 0
    else:
        C = ChainComplex([1, 2, 2], {1: Z([[0, 0]]), 2: Z([[2, 1], [0, -2]])}, {1: ["a", "c"], 2: ["U", "D"]}, "RP2+Mob")
        mv_H1 = mv_cokernel([[2], [0]], [[1], [-2]])
        mv_H2 = group(0, ())
    return dict(cellular=C.groups(), mv=[None, mv_H1, mv_H2])


def x29_double(g: int) -> dict:
    """2.2 習題 29：柄體 R 的 double。MV：A = B = R ≃ ⋁_g S¹，A∩B = M_g；Φ₁(α_i) = (x_i, −x_i)、Φ₁(β_i) = 0。
    第二種算法：g 個 S¹×S² 的連通和（胞腔 1, g, g, 1，邊界全 0）。另給 H_*(R, M_g)（長正合序列）。"""
    phi1 = np.zeros((2 * g, 2 * g), dtype=object)            # 行：α_1..α_g, β_1..β_g；列：A 的 x_i、B 的 x_i
    for i in range(g):
        phi1[i, i], phi1[g + i, i] = 1, -1
    H1 = cokernel(phi1)
    H2 = group(2 * g - rank_Q(phi1), ())                     # ker Φ₁（H₂(A)⊕H₂(B) = 0）
    H3 = group(1, ())                                        # ker(Φ₂：H₂(M_g) = ℤ → 0)
    direct = ChainComplex([1, g, g, 1], {}, None, "#g S1xS2").groups()
    incl = np.zeros((g, 2 * g), dtype=object)                # H₁(M_g) → H₁(R)：α_i ↦ x_i、β_i ↦ 0
    for i in range(g):
        incl[i, i] = 1
    rel = [group(0), cokernel(incl), group(2 * g - rank_Q(incl)), group(1)]   # H_n(R, M_g) = coker ⊕ ker
    return dict(mv=[group(1), H1, H2, H3], direct=direct, relative=rel)


def mapping_torus(C: ChainComplex, f: dict, title="T_f") -> ChainComplex:
    """映射環面的鏈複形（1 − f_♯ 的錐）：T_n = C_n ⊕ C_{n−1}，∂(a, b) = (∂a + (1 − f)b, −∂b)。f[n] 是 C_n 上的鏈映射。"""
    dims = [C.dim(n) + C.dim(n - 1) for n in range(C.top + 2)]
    d = {}
    for n in range(1, C.top + 2):
        M = np.zeros((dims[n - 1], dims[n]), dtype=object)
        a0, a1 = C.dim(n - 1), C.dim(n)                           # 行：C_n | C_{n−1}；列：C_{n−1} | C_{n−2}
        if a0 and a1:
            M[:a0, :a1] = C.d(n)
        fn = Z(f.get(n - 1, eye(C.dim(n - 1))))
        I = eye(C.dim(n - 1))
        if a0:
            M[:a0, a1:a1 + a0] = I - fn
        if C.dim(n - 2) and a0:
            M[a0:, a1:] = -C.d(n - 1)
        d[n] = M
    return ChainComplex(dims, d, None, title)


def mapping_torus_les(C: ChainComplex, f: dict) -> list:
    """第二種算法（E2.48 的長正合序列；H(X) 自由時分裂）：H_n(T_f) = coker(1 − f_* on H_n) ⊕ ker(1 − f_* on H_{n−1})。
    這裡 X 的胞腔邊界全為 0，所以鏈映射就是 f_*。"""
    assert all(is_zero(C.d(n)) for n in range(1, C.top + 1))
    out = []
    for n in range(C.top + 2):
        A = eye(C.dim(n)) - Z(f.get(n, eye(C.dim(n)))) if C.dim(n) else Z([], (0, 0))
        B = eye(C.dim(n - 1)) - Z(f.get(n - 1, eye(C.dim(n - 1)))) if C.dim(n - 1) else Z([], (0, 0))
        cok = cokernel(A) if C.dim(n) else group(0)
        ker = C.dim(n - 1) - rank_Q(B) if C.dim(n - 1) else 0
        out.append(group(cok[0] + ker, cok[1]))
    return out


S2_CELLS = ChainComplex([1, 0, 1], {}, {0: ["e^0"], 2: ["e^2"]}, "S2")
T2_CELLS = ChainComplex([1, 2, 1], {}, {0: ["v"], 1: ["a", "b"], 2: ["U"]}, "T2")
X30_MAPS = {
    "a": (S2_CELLS, {0: [[1]], 2: [[-1]]}),                         # 反射
    "b": (S2_CELLS, {0: [[1]], 2: [[2]]}),                          # 度數 2
    "c": (T2_CELLS, {0: [[1]], 1: [[1, 0], [0, -1]], 2: [[-1]]}),   # 恆等 × 反射
    "d": (T2_CELLS, {0: [[1]], 1: [[-1, 0], [0, -1]], 2: [[1]]}),   # 反射 × 反射
    "e": (T2_CELLS, {0: [[1]], 1: [[0, -1], [1, 0]], 2: [[1]]}),    # 交換兩個因子再反射一個：a ↦ b、b ↦ −a
}


def coeff_formula(groups, m: int) -> list:
    """習題 2.2.43(c)：H_n(X; ℤ_m) = ⊕(每個 ℤ：ℤ_m)⊕(H_n 的每個 ℤ_d：ℤ_{gcd(d,m)})⊕(H_{n−1} 的每個 ℤ_d：ℤ_{gcd(d,m)})；回傳各維循環群的階。"""
    out = []
    for n, (r, t) in enumerate(groups):
        orders = [m] * r + [math.gcd(d, m) for d in t]
        if n > 0:
            orders += [math.gcd(d, m) for d in groups[n - 1][1]]
        out.append(sorted(x for x in orders if x > 1))
    return out


def induced_rank_mod_p(F: dict, C: ChainComplex, D: ChainComplex, n: int, p: int) -> int:
    """鏈映射 F：C → D 在 H_n(−; F_p) 上的秩 = dim(F(Z_n(C)) + B_n(D)) − dim B_n(D)。"""
    Zc = _nullspace_mod_p(C.d(n), C.dim(n), p)
    imgs = [list(mm(Z(F[n]), Z([z]).T)[:, 0]) for z in Zc]
    B = [list(D.d(n + 1)[:, j]) for j in range(D.dim(n + 1))]
    def rk(vs):
        return rank_mod_p(Z([list(r) for r in zip(*vs)], (D.dim(n), len(vs))), p) if vs else 0
    return rk(imgs + B) - rk(B)


def _nullspace_mod_p(M, ncols: int, p: int) -> list:
    """GF(p) 上 M 的零空間的基（向量用 0..p−1 的整數）。"""
    A = [[int(x) % p for x in row] for row in Z(M).tolist()] if M.shape[0] else []
    m = len(A)
    piv_cols, r = [], 0
    for c in range(ncols):
        piv = next((i for i in range(r, m) if A[i][c]), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [x * inv % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % p for x, y in zip(A[i], A[r])]
        piv_cols.append(c)
        r += 1
    free = [c for c in range(ncols) if c not in piv_cols]
    basis = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for i, pc in enumerate(piv_cols):
            v[pc] = (-A[i][fc]) % p
        basis.append(v)
    return basis


# =============================================================================
# 七、Lefschetz 數與單純逼近
# =============================================================================
def torus_fixed_points(A) -> list:
    """環面 ℝ²/ℤ² 上線性映射 x ↦ Ax 的不動點：(A − I)x ∈ ℤ²，x ∈ [0, 1)²（精確分數）。"""
    a, b, c, d = (int(x) for x in np.asarray(A).ravel())
    B = [[a - 1, b], [c, d - 1]]
    det = B[0][0] * B[1][1] - B[0][1] * B[1][0]
    assert det != 0
    rx, ry = abs(B[0][0]) + abs(B[0][1]), abs(B[1][0]) + abs(B[1][1])
    out = set()
    for k1 in range(-rx - 1, rx + 2):
        for k2 in range(-ry - 1, ry + 2):
            x = Fraction(B[1][1] * k1 - B[0][1] * k2, det)
            y = Fraction(-B[1][0] * k1 + B[0][0] * k2, det)
            if 0 <= x < 1 and 0 <= y < 1:
                out.add((x, y))
    return sorted(out)


def lefschetz_torus(A) -> tuple:
    """τ = 1 − tr A + det A（H₀、H₁、H₂ 上的跡）、det(I − A)、不動點個數。"""
    A = np.asarray(A)
    tau = 1 - int(np.trace(A)) + int(round(np.linalg.det(A)))
    alt = int(round(np.linalg.det(np.eye(2) - A)))
    return tau, alt, len(torus_fixed_points(A))


def lefschetz_sphere(n: int, d: int) -> int:
    return 1 + (-1) ** n * d


GENUS3_BASIS = ["\\alpha_1", "\\beta_1", "\\alpha_2", "\\beta_2", "\\alpha_3", "\\beta_3"]


def genus3_rotation() -> dict:
    """E2C.4：虧格 3 曲面繞過中間洞的鉛直軸轉 π：α₁ ↔ α₃、β₁ ↔ β₃、β₂ ↦ β₂、α₂ ↦ α₂' ~ α₂。
    第一種算法：同調的跡 1 − tr(f_*|H₁) + 1；第二種：f 自由地置換一個不變胞腔結構的胞腔（M₃ 是 M₂ 的兩葉覆疊，
    M₂ 的胞腔 (1, 4, 1) 提升成 (2, 8, 2)，f 交換每對提升）⇒ 鏈上的跡全是 0（Hopf 跡公式）。"""
    P = np.zeros((6, 6), dtype=int)
    for src, dst in ((0, 4), (4, 0), (1, 5), (5, 1), (2, 2), (3, 3)):
        P[dst, src] = 1
    tr = [1, int(np.trace(P)), 1]
    tau = tr[0] - tr[1] + tr[2]
    cells = [2 * c for c in AC.surface(2).c]
    chain_tr = [0 for _ in cells]                          # 每個胞腔都被換到另一個胞腔
    hopf = sum((-1) ** n * t for n, t in enumerate(chain_tr))
    return dict(H1=P, traces=tr, tau=tau, hopf=hopf, cells=tuple(cells), chi=AC.surface(3).chi)


def lefschetz_cross(n: int, perm, signs) -> dict:
    """交叉多胞形 Sⁿ 上的帶號置換 f（單純同胚）：
    (1) 同調的跡：1 + (−1)ⁿ·deg（deg 由 H_n 生成元算）；(2) Hopf 跡：Σ(−1)^k tr(f_♯ on C_k)；
    (3) χ(Fix f) = Σ_{f(σ)=σ} (−1)^{(頂點軌道數)−1}（2.C 習題 4）；(4) 幾何：Fix = ker(A − I) ∩ Sⁿ ≅ S^{m−1}，χ = 1 + (−1)^{m−1}（m = 0 時 0）。"""
    F = cross_map(n, perm, signs)
    deg = chain_degree(n, perm, signs)
    hom = lefschetz_sphere(n, deg)
    hopf = sum((-1) ** k * sum(F[k][i, i] for i in range(F[k].shape[0])) for k in F)
    D = cross_polytope(n)
    chi_fix = 0
    for k in range(n + 1):
        for s in D.signed[k]:
            img = {(perm[i], e * signs[i]) for i, e in s}
            if img == set(s):
                vmap = {(i, e): (perm[i], e * signs[i]) for i, e in s}
                orbits, seen = 0, set()
                for v in s:
                    if v in seen:
                        continue
                    orbits += 1
                    while v not in seen:
                        seen.add(v)
                        v = vmap[v]
                chi_fix += (-1) ** (orbits - 1)
    A = np.zeros((n + 1, n + 1))
    for i in range(n + 1):
        A[perm[i], i] = signs[i]
    m = n + 1 - int(np.linalg.matrix_rank(A - np.eye(n + 1)))
    geo = 0 if m == 0 else 1 + (-1) ** (m - 1)
    return dict(deg=deg, homology=hom, hopf=int(hopf), chi_fix=chi_fix, geometric=geo)


def simplicial_approx_circle(F, n_L: int = 3, max_level: int = 8, samples: int = 64) -> dict:
    """T2C.1（S¹ → S¹）：F 是角度的提升（單位：圈，F(t + 1) = F(t) + deg）。L = n_L 邊形（頂點 j/n_L），
    K = 3·2^s 邊形（三角形重心細分 s 次）。找最小的 s 使每個 K 頂點 k 的閉星 [(k−1)/N, (k+1)/N] 被 F 送進某個 L 頂點 j 的開星
    ((j−1)/n_L, (j+1)/n_L)；g(k) = j。回傳 N、細分次數、g、g 的度數（單純算法）、F 的度數（提升）、直線同倫的檢查。"""
    for s in range(max_level + 1):
        N = 3 * 2 ** s
        g = []
        ok = True
        for k in range(N):
            ts = np.linspace((k - 1) / N, (k + 1) / N, samples)
            vals = np.array([F(t) for t in ts]) * n_L
            j = None
            for cand in range(n_L):
                w = (vals - cand + n_L / 2) % n_L - n_L / 2         # 到頂點 cand 的帶號距離（以 L 的邊長為單位）
                if np.all(np.abs(w) < 1 - 1e-9):
                    j = cand
                    break
            if j is None:
                ok = False
                break
            g.append(j)
        if ok:
            steps = [((g[(k + 1) % N] - g[k] + 1) % n_L) - 1 for k in range(N)]
            assert all(abs(x) <= 1 for x in steps)
            deg_g = Fraction(sum(steps), n_L)
            deg_F = round(F(1.0) - F(0.0))
            return dict(N=N, level=s, g=g, deg_g=int(deg_g), deg_F=int(deg_F), simplicial=all(abs(x) <= 1 for x in steps))
    raise ValueError("細分次數不夠")


def APPROX_F(t: float) -> float:
    """A217 用的 S¹ → S¹（單位：圈）：度數 2、帶一點擺動。"""
    return 2 * t + 0.12 * math.sin(TAU * t)


def min_edges_brute(k: int) -> int:
    """k 邊形 → 三角形的所有單純映射（頂點映射，任兩點都相鄰，所以全是單純的）中最大的 |度數|。"""
    best = 0
    for g in itertools.product(range(3), repeat=k):
        steps = [((g[(i + 1) % k] - g[i] + 1) % 3) - 1 for i in range(k)]
        best = max(best, abs(sum(steps)) // 3)
    return best


# =============================================================================
# 八、2.A、2.B、2.3
# =============================================================================
def hurewicz(gens: str, relators) -> tuple:
    """T2A.1：π₁ 的交換化（AP.abelianize，sympy）vs 胞腔 H₁（自己的 Smith）。回傳 (π₁^ab, H₁)。"""
    r, t = AP.abelianize(relators, gens)
    return group(r, t), cw_presentation(gens, relators).groups()[1]


def square_chain() -> dict:
    """T2A.1：同倫的正方形＝[v0,v1,v3] − [v0,v2,v3]，∂ = f − g ＋（左右兩條常值邊）。
    v0 左下、v1 右下、v2 左上、v3 右上；f = [v0,v1]（底）、g = [v2,v3]（頂）。"""
    return fboundary({(0, 1, 3): 1, (0, 2, 3): -1})


def product_chain() -> dict:
    """f·g ~ f + g：Δ² 投影到 [v0, v2] 上當 f·g，∂σ = g − f·g + f（[v1,v2] = g、[v0,v2] = f·g、[v0,v1] = f）。"""
    return fboundary({(0, 1, 2): 1})


def horned_word(n: int) -> str:
    """E2B.2：Y_0 的生成元 x 在 π₁(Y_n) = F_{2^n} 裡的字：每一代把每個生成元換成兩個新生成元的換位子 [α₁, α₂]。
    第 n 代的生成元用字母 a, b, c, …（大寫是反元素）。"""
    letters = "abcdefghijklmnop"
    word = [("g0_0", 1)]                                  # 符號：("名稱", ±1)
    for lev in range(n):
        new = []
        for (nm, e) in word:
            k = int(nm.split("_")[1])
            a, b = (f"g{lev + 1}_{2 * k}", 1), (f"g{lev + 1}_{2 * k + 1}", 1)
            comm = [a, b, (a[0], -1), (b[0], -1)]
            if e < 0:
                comm = [(x, -s) for x, s in reversed(comm)]
            new += comm
        word = new
    out = "".join(letters[int(nm.split("_")[1])] if e > 0 else letters[int(nm.split("_")[1])].upper() for nm, e in word)
    return out


def sphere_complement(n: int, k: int) -> list:
    """P2B.1(b)：H̃_i(Sⁿ − h(S^k)) = ℤ（i = n − k − 1），否則 0；回傳 i = 0..n 的秩（公式）。"""
    return [1 if i == n - k - 1 else 0 for i in range(n + 1)]


def sphere_complement_rec(n: int, k: int) -> list:
    """第二種算法：證明的歸納 H̃_i(Sⁿ − S^k) ≅ H̃_{i+1}(Sⁿ − S^{k−1})，起點 Sⁿ − S⁰ ≃ S^{n−1}。"""
    base = [1 if i == n - 1 else 0 for i in range(n + 1)]
    for _ in range(k):
        base = base[1:] + [0]
    return base


def complement_x1(n: int, k: int, l: int, disjoint: bool) -> list:
    """2.B 習題 1：H̃_i(Sⁿ − X)，X ≈ S^k ∨ S^l 或 S^k ⊔ S^l（k, l < n）：答案公式（回傳 i = 0..n 的秩）。"""
    out = [0] * (n + 1)
    out[n - k - 1] += 1
    out[n - l - 1] += 1
    if disjoint:
        out[n - 1] += 1
    return out


def complement_alexander(n: int, k: int, l: int, disjoint: bool) -> list:
    """第二種算法（Alexander 對偶，2.B 習題 2 的推廣）：H̃_i(Sⁿ − X) ≅ H̃^{n−i−1}(X)；X 的同調自由，上同調秩＝同調秩。"""
    if disjoint:
        ranks = [0] * (n + 1)
        ranks[0] += 1                                       # H̃₀(S^k ⊔ S^l) = ℤ
        ranks[k] += 1
        ranks[l] += 1
    else:
        ranks = [0] * (n + 1)
        ranks[k] += 1
        ranks[l] += 1
    return [ranks[n - i - 1] if 0 <= n - i - 1 <= n else 0 for i in range(n + 1)]


def odd_map_parity(k: int) -> tuple:
    """z ↦ z^k：奇映射（f(−z) = −f(z)）⟺ k 奇；度數 k（P2B.6：奇映射的度數是奇數；偶映射的度數是偶數，2.2 習題 14）。"""
    z = np.exp(1j * np.linspace(0, TAU, 13)[:-1])
    odd = bool(np.allclose((-z) ** k, -(z ** k)))
    even = bool(np.allclose((-z) ** k, z ** k))
    return odd, even, k


def quaternion_square_roots() -> list:
    """T2B.5 的反例（非交換）：四元數 i、j、k 的平方都是 −1，x ↦ x² 在 ℝP³ 上不是單射。回傳 [(名稱, x² 的分量)]。"""
    def qmul(p, q):
        a1, b1, c1, d1 = p
        a2, b2, c2, d2 = q
        return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2, a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
                a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2, a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)
    return [(nm, qmul(q, q)) for nm, q in (("i", (0, 1, 0, 0)), ("j", (0, 0, 1, 0)), ("k", (0, 0, 0, 1)))]


# =============================================================================
# 九、畫面上的數字
# =============================================================================
def screen_numbers() -> dict:
    S = {}
    toys = {k: toy_complex(k) for k in (1, 2, 3, 4)}
    S["A201"] = {
        "∂(ka+lb+mc+nd) 的係數（對 x、y）": ("-(k+l+m+n)", "k+l+m+n"),
        "ker ∂ 的基": ["a-b", "b-c", "c-d"],
        "X1..X4 的 (rk H1, rk H2)": tuple((toys[k].betti()[1], toys[k].betti()[2] if toys[k].top >= 2 else 0) for k in (1, 2, 3, 4)),
        "X3 的 H2 生成元": toys[3].cycle_tex(2, toys[3].homology()[2].free_gens[0]),
        "X1..X4 的 H_*": [toys[k].tex() for k in (1, 2, 3, 4)],
    }
    dd = dd_terms(3)
    sq = {k: square_delta(k) for k in ("T", "RP2", "K")}
    S["A202"] = {
        "∂∂[v0v1v2v3] 的項數、配對數": (len(dd["terms"]), len(dd["pairs"])),
        "∂U, ∂L": {k: square_boundary_tex(k) for k in sq},
        "H_*": {"S1": delta_circle().chain_complex().tex(), **{k: sq[k].chain_complex().tex() for k in sq},
                "parachute": parachute().chain_complex().tex()},
        "Δ 結構的單形數 (V, E, F)": {k: sq[k].counts() for k in sq},
        "最小單純結構 (V, E, F)": {"T": DeltaComplex.simplicial(TORUS7).counts(), "RP2": DeltaComplex.simplicial(RP2_6).counts()},
    }
    pt = ChainComplex([1] * 7, {n: [[1 if n % 2 == 0 else 0]] for n in range(1, 7)}, None, "pt")
    S["A203"] = {
        "一點的 ∂_n（n = 1..6）": tuple(1 if n % 2 == 0 else 0 for n in range(1, 7)),
        "一點的 H_*（截到 6 維）": pt.tex(),
        "三個道路分支的 H0": points(3).chain_complex().tex(),
    }
    S["A204"] = {
        "Δ1×I 的兩塊": [s for s in prism_chain(range(2))],
        "Δ2×I 的三塊體積": tuple(str(v) for v in prism_volumes(2)),
        "Δ2×I 體積和": str(sum(prism_volumes(2))),
        "∂P = W − V − P∂ 成立 n = 1..4": all(prism_identity(n) for n in range(1, 5)),
    }
    S["A205"] = {
        "0→Z→(×2)Z→Z2→0：×2 單射、餘核": (rank_Q(Z([[2]])) == 1, group_tex(cokernel(Z([[2]])))),
        "H̃_i(S^n) 表 n = 0..4": {n: simplex_boundary(n).chain_complex().tex(reduced=True) for n in range(0, 5)},
    }
    diams = subdivision_diameters(4)
    S["A206"] = {
        "細分一次的小三角形數": len(subdivide([EQ_TRIANGLE], 1)),
        "細分 k 次的直徑 k = 0..4": tuple(round(x, 4) for x in diams),
        "上界 (2/3)^k": tuple(round((2 / 3) ** k, 4) for k in range(5)),
        "一次細分的直徑比（等邊）": round(diams[1] / diams[0], 4),
        "S^n 的生成元": chain_tex(delta_sphere(2).homology()[2].free_gens[0], ["U", "L"]),
    }
    kl = square_delta("K")
    kd = square_boundary_matrix("K")
    sm = smith(kd, steps=True)
    S["A207"] = {
        "Klein 的 ∂2（列 a,b,c；行 U,L）": kd.tolist(),
        "Smith 對角": tuple(sm.diag),
        "Smith 步數": len(sm.steps),
        "Smith 各步": [(op_tex(op, list("abc"), ["U", "L"]), M.tolist()) for op, M in sm.steps],
        "Klein H_*": kl.chain_complex().tex(),
        "習題 6：H1 n = 1..4": tuple(group_tex(ex6(n).groups()[1]) for n in range(1, 5)),
        "習題 8：H_* n = 2..5": {n: ex8(n).chain_complex().tex() for n in range(2, 6)},
        "習題 9：H_* n = 2..5": {n: ex9(n).chain_complex().tex() for n in range(2, 6)},
    }
    pre = preimages(zk(3), WIGGLE_Y)
    pw = preimages(WIGGLE, WIGGLE_Y)
    S["A208"] = {
        "z^3 的原像數、局部度數": (len(pre), tuple(s for _, s in pre)),
        "z^3 的度數": circle_degree(zk(3)),
        "擺動映射的局部度數": tuple(s for _, s in pw),
        "deg(−1) on S^n, n = 1..4": tuple(chain_degree(n, list(range(n + 1)), [-1] * (n + 1)) for n in range(1, 5)),
        "反射的度數": chain_degree(2, [0, 1, 2], [-1, 1, 1]),
        "S^3 向量場": "(-x_2,x_1,-x_4,x_3)",
    }
    S["A209"] = {
        "RP4 的 d_k, k = 1..4": tuple(1 + (-1) ** k for k in range(1, 5)),
        "RP4 H_*": cw_rp(4).tex(),
        "M2 H_*": cw_surface(2).tex(),
        "N3 的 d2": tuple(int(x) for x in cw_nonorientable(3).d(2)[:, 0]),
        "N3 H_*": cw_nonorientable(3).tex(),
        "CP3 H_*": cw_cp(3).tex(),
        "Klein 胞腔 H_*": cw_klein().tex(),
    }
    T3, KS = cube_complex("T3"), cube_complex("KxS1")
    S["A210"] = {
        "T3 H_*": T3.tex(),
        "KxS1 的 d3、d2": ([int(x) for x in KS.d(3)[:, 0]], KS.d(2).tolist()),
        "KxS1 H_*": KS.tex(),
        "零調空間 d2": cw_acyclic().d(2).tolist(),
        "零調空間 det": det_int(cw_acyclic().d(2)),
        "零調空間 |π1|": AP.coset_enumerate(ACYCLIC_RELATORS, "ab")[0],
        "L_7 H_*（3 維）": cw_lens(7, 2).tex(),
        "L_m(1,l)，m = 7 的同胚類": lens_classes(7),
        "Moore M(Z3, 2) H_*": cw_moore(3, 2).tex(),
    }
    S["A211"] = {
        "χ(T3) 胞腔／Betti": (T3.chi_cells(), T3.chi_betti()),
        "χ(M_g), g = 0..4": tuple(AC.surface(g).chi for g in range(0, 5)),
        "χ(N_g), g = 1..4": tuple(AC.nonorientable(g).chi for g in range(1, 5)),
        "χ(M_g) = χ(N_2g)": all(AC.surface(g).chi == AC.nonorientable(2 * g).chi for g in range(1, 5)),
        "Möbius：H1(邊界) → H1(帶)": 2,
        "H_n(Z_m)，m = 3，n = 1..6": tuple(group_tex(G) for G in cw_lens(3, 4).groups()[1:7]),
    }
    km = klein_mv()
    S["A212"] = {
        "Klein MV：Φ(1)": km["phi"],
        "Klein MV：H1, H2": (group_tex(km["H1"]), group_tex(km["H2"])),
        "映射環面 (a)(b) H_1..3": {k: tuple(group_tex(G) for G in mapping_torus(*X30_MAPS[k]).groups()[1:4]) for k in ("a", "b")},
    }
    rp3 = cw_rp(3)
    S["A213"] = {
        "Klein 的 Z2 係數維數、∂2 mod 2": (tuple(cw_klein().dims_mod_p(2)), [[x % 2 for x in r] for r in square_boundary_matrix("K").tolist()]),
        "RP3 的 Z2 係數維數": tuple(rp3.dims_mod_p(2)),
        "RP3 的 Q 係數維數": tuple(rp3.dims_Q()),
        "RP3 的 Z3 係數維數": tuple(rp3.dims_mod_p(3)),
        "習題 40/43 公式（Z2）": tuple(len(x) for x in coeff_formula(rp3.groups(), 2)),
        "S^2 ∪_3 e^3 → S^3 在 H3(;Z3) 上的秩": induced_rank_mod_p({3: [[1]]}, cw_moore(3, 2), cw_sphere(3), 3, 3),
    }
    P = face_poset(2)
    S["A214"] = {
        "三角形的面偏序集元素數": len(P),
        "Bℭ（嚴格鏈）的單形數": tuple(nerve_counts(P, k) for k in range(3)),
        "重心細分的單形數": barycentric([(0, 1, 2)]).counts(),
        "含恆等態射的字串數 k = 0..2": tuple(nerve_counts(P, k, strict=False) for k in range(3)),
    }
    S["A215"] = {
        "正方形 [v0v1v3] − [v0v2v3] 的邊界": square_chain(),
        "f·g 的 2 單形的邊界": product_chain(),
        "M2：π1^ab 與 H1": tuple(group_tex(G) for G in hurewicz(AP.surface_gens(2), [AP.surface_relator(2)])),
    }
    S["A216"] = {
        "S1 ⊂ S2 的補集 H̃": sphere_complement(2, 1),
        "角球面第 n 代把手數、π1 的秩 n = 0..3": tuple((2 ** n, 2 ** n) for n in range(4)),
        "x 在 F_4 裡的字": horned_word(2),
    }
    g3 = genus3_rotation()
    S["A217"] = {
        "環面 A = [[2,1],[1,1]] 的 τ、det(I−A)、不動點數": lefschetz_torus([[2, 1], [1, 1]]),
        "虧格 3 轉 π：各維的跡、τ": (tuple(g3["traces"]), g3["tau"]),
        "S^n 上 τ = 1 + (−1)^n deg：n = 2，deg = −1": lefschetz_sphere(2, -1),
        "單純逼近 deg 2：K 的邊數、細分次數、deg g": (lambda r: (r["N"], r["level"], r["deg_g"]))(simplicial_approx_circle(APPROX_F)),
        "習題 2.C.1：L 3 邊、K 3|n| 邊（n = 1..3）": tuple(3 * n for n in (1, 2, 3)),
    }
    return S


def exercise_answers() -> dict:
    """可算的習題答案（讀本的 ans: 與本檔的計算；check() 逐一核對）。"""
    A = {}
    A["2.1.4 parachute"] = parachute().groups()
    A["2.1.5 Klein"] = square_delta("K").groups()
    A["2.1.6 n=1..5 H1"] = [ex6(n).groups()[1] for n in range(1, 6)]
    A["2.1.7 S3"] = ex7().groups()
    A["2.1.8 n=1..6"] = {n: ex8(n).groups() for n in range(1, 7)}
    A["2.1.9 n=1..6"] = {n: ex9(n).groups() for n in range(1, 7)}
    A["2.1.2 Klein from Delta3"] = ex2_klein().groups()
    return A


# =============================================================================
# 自我測試
# =============================================================================
def check() -> bool:
    rng = np.random.default_rng(20261027)
    Zg, Z2g = group(1), group(0, (2,))
    O = group(0)

    # ---------- Smith 標準形：自己的 vs sympy；U A V = D、么模 ----------
    for _ in range(60):
        m, n = int(rng.integers(1, 6)), int(rng.integers(1, 6))
        A = Z(rng.integers(-6, 7, size=(m, n)))
        if rng.random() < 0.3:
            A = mm(A, Z(rng.integers(-2, 3, size=(n, n))))
        S = smith(A)
        assert (mm(mm(S.U, A), S.V) == S.D).all()
        assert (mm(S.U, S.Ui) == eye(m)).all() and (mm(S.V, S.Vi) == eye(n)).all()
        assert abs(det_int(S.U)) == 1 and abs(det_int(S.V)) == 1
        assert all(S.D[i, j] == 0 for i in range(m) for j in range(n) if i != j)
        d = S.diag
        assert all(x >= 0 for x in d) and all(d[i + 1] % d[i] == 0 for i in range(len(d) - 1) if d[i])
        assert d == smith_sympy_diag(A), (A, d)
        if m == n:
            assert abs(det_int(A)) == abs(math.prod(d)) == abs(int(round(np.linalg.det(np.array(A, dtype=float)))))
    kl = square_delta("K")
    sm = smith(square_boundary_matrix("K"), steps=True)
    assert square_boundary_matrix("K").tolist() == [[1, 1], [1, -1], [-1, 1]]
    assert sm.diag == [1, 2] and (sm.steps[-1][1] == sm.D).all() and 3 <= len(sm.steps) <= 8
    assert op_tex(("radd", 1, 0, -1), ["a", "b", "c"]) == r"R_{b}\to R_{b}-R_{a}"

    # ---------- 鏈複形：自己的 Smith（含代表元）vs sympy（秩＋不變因子） ----------
    def both(C):
        assert C.check(), C.title
        G = C.groups()
        assert G == C.homology_sympy(), (C.title, G, C.homology_sympy())
        assert C.chi_cells() == C.chi_betti()
        for n, h in enumerate(C.homology()):                 # 代表元：是閉鏈；撓元素的 d 倍是邊緣、自身不是
            for z in h.free_gens + [v for _, v in h.torsion_gens]:
                assert is_zero(mm(C.d(n), Z([z]).T))
            for dd, v in h.torsion_gens:
                assert ChainComplex([C.dim(n), C.dim(n + 1) + 1], {1: np.hstack([C.d(n + 1), Z([[dd * x for x in v]]).T])}).dims_Q()[0] \
                    == ChainComplex([C.dim(n), C.dim(n + 1)], {1: C.d(n + 1)}).dims_Q()[0]
        return G

    # 2.0 的 X_1–X_4
    toys = {k: toy_complex(k) for k in (1, 2, 3, 4)}
    assert [(both(toys[k])[1][0], (toys[k].groups() + [O, O])[2][0]) for k in (1, 2, 3, 4)] == [(3, 0), (2, 0), (2, 1), (2, 0)]
    for k in (1, 2, 3, 4):
        assert toys[k].groups()[0] == Zg
    for vec in ([1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1]):
        assert is_zero(mm(toys[1].d(1), Z([vec]).T))
    assert abs(det_int(Z([[1, -1, 0], [0, 1, -1], [0, 0, 1]]))) == 1     # a−b, b−c, c−d 是 ker ∂ 的基（對 a,b,c 的座標么模）
    for k, l, m_, n_ in rng.integers(-5, 6, size=(10, 4)):
        v = mm(toys[1].d(1), Z([[k, l, m_, n_]]).T)[:, 0]
        assert list(v) == [-(k + l + m_ + n_), k + l + m_ + n_]
    assert toys[3].cycle_tex(2, toys[3].homology()[2].free_gens[0]) in ("A-B", "-A+B")
    assert toys[4].groups() == [Zg, group(2), O, O]

    # 2.1 的 Δ-複形：書上的邊界與同調
    sq = {k: square_delta(k) for k in ("T", "RP2", "K")}
    expect_bd = {"T": ("a+b-c", "a+b-c"), "RP2": ("-a+b+c", "a-b+c"), "K": ("a+b-c", "a-b+c")}
    for k, D in sq.items():
        assert D.check_identities()
        nm = D.simplices[1]
        order = [nm.index(x) for x in "abc"]
        bd = tuple(chain_tex([D.boundary(2)[i, c] for i in order], ["a", "b", "c"]) for c in (D.index(2, "U"), D.index(2, "L")))
        assert bd == expect_bd[k] == square_boundary_tex(k), (k, bd)
    assert both(sq["T"].chain_complex()) == [Zg, group(2), Zg]
    assert both(sq["RP2"].chain_complex()) == [Zg, Z2g, O]
    assert both(sq["K"].chain_complex()) == [Zg, group(1, (2,)), O]
    assert sq["T"].counts() == (1, 3, 2) and sq["RP2"].counts() == (2, 3, 2)
    assert both(delta_circle().chain_complex()) == [Zg, Zg]
    for n in range(1, 6):
        G = both(delta_sphere(n).chain_complex())
        assert G == [Zg] + [O] * (n - 1) + [Zg] == both(simplex_boundary(n).chain_complex())
        if n <= 3:
            assert both(cross_polytope(n).chain_complex()) == G
        else:
            assert cross_polytope(n).groups() == G
        assert delta_sphere(n).check_identities() and cross_polytope(n).check_identities()
    # ℝPⁿ：Δ-複形（交叉多胞形的商）vs 胞腔 d_k = 1 + (−1)^k
    for n in range(1, 5):
        D = cross_polytope(n, "rp")
        assert D.check_identities() and D.chi == AC.rp(n).chi
        assert both(D.chain_complex()) == both(cw_rp(n))
    # 7 頂點環面、6 頂點 ℝP²
    t7, r6 = DeltaComplex.simplicial(TORUS7), DeltaComplex.simplicial(RP2_6)
    assert t7.counts() == (7, 21, 14) and r6.counts() == (6, 15, 10)
    assert both(t7.chain_complex()) == both(sq["T"].chain_complex()) and both(r6.chain_complex()) == both(sq["RP2"].chain_complex())
    # 習題 2.1.2、4、5、6、7、8、9
    assert both(ex2_klein().chain_complex()) == [Zg, group(1, (2,)), O, O]
    assert both(parachute().chain_complex()) == [Zg, group(2), O]
    for n in range(1, 6):
        D = ex6(n)
        assert D.check_identities() and both(D.chain_complex()) == [Zg, group(0, (2 ** n,)), O]
    D7 = ex7()
    assert D7.check_identities() and D7.counts() == (2, 3, 2, 1) and both(D7.chain_complex()) == [Zg, O, O, Zg]
    for n in range(1, 7):
        D = ex8(n)
        assert D.check_identities() and D.chi == 0
        assert both(D.chain_complex()) == [Zg, group(0, (n,)), O, Zg] == both(cw_lens(n, 2))
    for n in range(1, 7):
        D = ex9(n)
        assert D.check_identities() and D.counts() == (1,) * (n + 1)
        assert both(D.chain_complex()) == [Zg] + [O] * (n - 1) + [Zg if n % 2 else O]
    # 一點、三點
    pt = ChainComplex([1] * 7, {n: [[1 if n % 2 == 0 else 0]] for n in range(1, 7)})
    assert both(pt) == [Zg] + [O] * 6
    sing_pt = {(0,) * (n + 1): 1 for n in range(1, 7)}               # 一點的奇異單形 σ_n：形式邊界
    for n in range(1, 7):
        assert fboundary({(0,) * (n + 1): 1}) == ({(0,) * n: 1} if n % 2 == 0 else {})
    del sing_pt
    assert both(points(3).chain_complex()) == [group(3)]

    # L2.1：∂∂ = 0 的 12 項兩兩抵消
    for n in range(1, 6):
        T = dd_terms(n)
        assert len(T["terms"]) == (n + 1) * n and len(T["pairs"]) == (n + 1) * n // 2
        assert fboundary(fboundary({tuple(range(n + 1)): 1})) == {}
    # 稜柱：形式恆等式 vs 幾何（體積、點的位置：公式 vs 解方程）
    for n in range(1, 5):
        assert prism_identity(n)
        vols = prism_volumes(n)
        assert all(v == Fraction(1, math.factorial(n + 1)) for v in vols) and sum(vols) == Fraction(1, math.factorial(n))
    for _ in range(200):
        n = int(rng.integers(1, 4))
        t = rng.dirichlet(np.ones(n + 1))
        s = float(rng.random())
        assert prism_locate_solve(t, s) == [prism_locate(t, s)]
    # 重心細分
    sd2 = barycentric([(0, 1, 2)])
    assert sd2.counts() == (7, 12, 6) and both(sd2.chain_complex()) == [Zg, O, O]
    assert both(barycentric(TORUS7).chain_complex()) == both(t7.chain_complex())
    P = face_poset(2)
    assert len(P) == 7 and tuple(nerve_counts(P, k) for k in range(3)) == sd2.counts()
    assert tuple(nerve_counts(P, k, strict=False) for k in range(2)) == (7, 19)
    for m_ in (2, 3):                                                 # 群 ℤ_m 當單一物件的範疇：Bℤ_m 的 n 單形數 = m^n（E1B.7）
        assert all(len(AP.bar_simplices(m_, n)) == m_ ** n for n in range(1, 4))
    diams = subdivision_diameters(4)
    assert len(subdivide([EQ_TRIANGLE], 1)) == 6 and len(subdivide([EQ_TRIANGLE], 3)) == 216
    assert abs(diams[1] - 1 / math.sqrt(3)) < 1e-12 and abs(diams[0] - 1) < 1e-12
    assert all(diams[k] <= (2 / 3) ** k + 1e-12 for k in range(5)) and all(diams[k + 1] < diams[k] for k in range(4))
    for n in (2, 3):
        d3 = subdivision_diameters(2, np.eye(n + 1))
        assert all(d3[k] <= (n / (n + 1)) ** k * d3[0] + 1e-12 for k in range(3))
    for _ in range(200):
        n = int(rng.integers(1, 4))
        t = rng.dirichlet(np.ones(n + 1))
        assert sd_locate_solve(t) == [sd_locate(t)]
    # 習題 2.2.16：Δⁿ 的 k 骨架
    for n in range(2, 6):
        for k in range(0, n):
            G = skeleton_of_simplex(n, k).chain_complex()
            Gr = G.reduced_groups()
            assert Gr[k] == group(math.comb(n, k + 1)) and all(Gr[i] == O for i in range(k))
            C = G
            rkZ = C.dim(k) - (rank_Q(C.d(k)) if k else 0)
            assert C.dim(k) == math.comb(n + 1, k + 1) and rkZ == math.comb(n, k + 1) + (1 if k == 0 else 0)

    # ---------- 正合 ----------
    assert exact_at(Z([[2]]), Z([[1]], (1, 1))) is False                  # ×2 之後 ×1 不是 0
    assert exact_at(Z([[2], [1]]), Z([[1, -2]]))                           # ℤ → ℤ² → ℤ：Im = ker
    for n in range(0, 5):                                                  # C2.14：H̃_i(Sⁿ) ≅ H̃_{i−1}(S^{n−1})
        G = simplex_boundary(n).chain_complex().reduced_groups() if n else [group(1)]
        G = G + [O] * (6 - len(G))
        if n >= 1:
            Gp = (simplex_boundary(n - 1).chain_complex().reduced_groups() if n > 1 else [group(1)]) + [O] * 6
            assert all(G[i] == Gp[i - 1] for i in range(1, 5))
        assert [x[0] for x in G[:5]] == [1 if i == n else 0 for i in range(5)]
    # 習題 2.1.14：0 → ℤ₄ → ℤ₈⊕ℤ₂ → ℤ₄ → 0，1 ↦ (2, 1)
    sub = {((2 * k) % 8, k % 2) for k in range(4)}
    assert len(sub) == 4
    cos = {frozenset(((a + x) % 8, (b + y) % 2) for x, y in sub) for a in range(8) for b in range(2)}
    assert len(cos) == 4 and cokernel(Z([[8, 0, 2], [0, 2, 1]])) == group(0, (4,))
    assert any(all(((k * a) % 8, (k * b) % 2) not in sub for k in (1, 2, 3)) for a in range(8) for b in range(2))   # 商裡有 4 階元
    assert [ext_cyclic_p(2, m_, n_) for m_, n_ in ((1, 1), (1, 2), (2, 2))] ==         [[(0, 2), (1, 1)], [(0, 3), (1, 2)], [(0, 4), (1, 3), (2, 2)]]                 # 0 → ℤ_{p^m} → A → ℤ_{p^n} → 0
    assert ext_cyclic_p(3, 1, 2) == [(0, 3), (1, 2)]
    for n_ in range(1, 9):                                                     # 0 → ℤ → A → ℤ_n → 0：A = ℤ ⊕ ℤ_d，d | n
        ds = sorted({cokernel(Z([[-k], [n_]]))[1][0] if cokernel(Z([[-k], [n_]]))[1] else 1 for k in range(n_)})
        assert ds == [d for d in range(1, n_ + 1) if n_ % d == 0] and all(cokernel(Z([[-k], [n_]]))[0] == 1 for k in range(n_))
    # 習題 2.1.17(a)：S² 或 T² 相對 k 點（相對胞腔 vs 長正合序列）
    for k in range(1, 5):
        Cs = ChainComplex([k, k, 2], {1: _cycle_d1(k), 2: Z([[1, -1] for _ in range(k)])}, None)
        assert both(Cs) == [Zg, O, Zg]                                      # S²：赤道上 k 個點、k 條邊、兩個半球
        R = Cs.relative({0: list(range(k))}).groups()
        assert R == [O, group(k - 1), Zg]
        Ct = ChainComplex([k, k + 1, 1], {1: np.hstack([_cycle_d1(k), np.zeros((k, 1), dtype=object)]), 2: Z([[0]] * (k + 1))})
        assert both(Ct) == [Zg, group(2), Zg]
        assert Ct.relative({0: list(range(k))}).groups() == [O, group(k + 1), Zg]
    # 習題 2.1.17(b)：虧格 2，A 分隔、B 不分隔：H_n(X, A) = H̃_n(X/A)（胞腔）vs 長正合序列
    TT = ChainComplex([1, 4, 2], {}, None).reduced_groups()                 # X/A = T∨T
    TS = ChainComplex([1, 3, 1], {}, None).reduced_groups()                 # X/B ≃ T∨S¹
    les_A = [O, cokernel(Z([[0]] * 4)), group(1 + 1)]                       # i_* = 0：H₂ = ℤ ⊕ ker(ℤ → ℤ⁴) = ℤ²
    les_B = [O, cokernel(Z([[1], [0], [0], [0]])), group(1)]
    assert TT == les_A and TS == les_B and TT[1:] == [group(4), group(2)] and TS[1:] == [group(3), group(1)]
    # 習題 2.1.20：k 個錐黏在一起（X = S⁰、S¹）
    for k in range(2, 5):
        assert ChainComplex([2, k], {1: Z([[-1] * k, [1] * k])}).reduced_groups()[1] == group(k - 1)
        assert ChainComplex([1, 1, k], {2: Z([[1] * k])}).reduced_groups()[2] == group(k - 1)

    # ---------- 胞腔同調 ----------
    for g in range(0, 5):
        assert both(cw_surface(g)) == [Zg, group(2 * g), Zg]
        assert cw_surface(g).chi_cells() == AC.surface(g).chi
    for g in range(1, 5):
        assert both(cw_nonorientable(g)) == [Zg, group(g - 1, (2,)), O]
        assert hurewicz("abcdefgh"[:g], [AP.nonorientable_relator(g)]) == (group(g - 1, (2,)),) * 2
    assert both(cw_klein()) == both(sq["K"].chain_complex()) == both(ex2_klein().chain_complex())[:3]
    for n in range(1, 8):
        G = both(cw_rp(n))
        exp = [Zg] + [Z2g if (k % 2 == 1 and k < n) else (Zg if k == n and n % 2 == 1 else O) for k in range(1, n + 1)]
        assert G == exp
        assert both(cw_cp(n)) == [Zg if k % 2 == 0 else O for k in range(2 * n + 1)]
        assert cw_cp(n).chi_cells() == AC.cp(n).chi == n + 1
    for m_ in range(2, 8):
        for n in range(1, 4):
            G = both(cw_lens(m_, n))
            assert G == [Zg] + [group(0, (m_,)) if k % 2 else O for k in range(1, 2 * n - 1)] + [Zg]
        for n in range(1, 4):
            assert both(cw_moore(m_, n))[n] == group(0, (m_,)) and sum(G[0] for G in cw_moore(m_, n).reduced_groups()) == 0
    assert lens_classes(7) == [[1, 6], [2, 3, 4, 5]] and len(lens_classes(5)) == 2
    assert len(lens_homotopy_classes(7)) == 1 and len(lens_homotopy_classes(5)) == 2
    assert lens_partner(7, 2, 0.0) == TAU * 2 / 7
    # 零調空間：d₂ 的行列式 −1；π₁ 的交換化 0；Todd–Coxeter 120
    Ac = cw_acyclic()
    assert Ac.d(2).tolist() == [[5, -2], [-3, 1]] and det_int(Ac.d(2)) == -1
    assert both(Ac) == [Zg, O, O] and hurewicz("ab", ACYCLIC_RELATORS) == (O, O)
    assert AP.coset_enumerate(ACYCLIC_RELATORS, "ab")[0] == 120
    # 立方體：T³、K×S¹（胞腔，黏貼映射自動算）vs Künneth（積的鏈複形）
    T3, KS, Q = cube_complex("T3"), cube_complex("KxS1"), cube_complex("quarter")
    S1 = cw_circle()
    assert both(T3) == both(S1.tensor(S1).tensor(S1)) == [Zg, group(3), group(3), Zg]
    assert both(KS) == both(cw_klein().tensor(S1)) == [Zg, group(2, (2,)), group(1, (2,)), O]
    assert T3.dims == [1, 3, 3, 1] == KS.dims and is_zero(T3.d(2)) and is_zero(T3.d(3))
    assert sorted(abs(int(x)) for x in KS.d(3)[:, 0]) == [0, 0, 2] and sorted(abs(int(x)) for x in KS.d(2).ravel()) == [0] * 8 + [2]
    assert KS.d(3)[1, 0] == 2 and abs(KS.d(2)[2, 0]) == 2                  # d₃e³ = 2C、d₂A = ±2b
    assert both(Q) == [Zg, group(0, (2, 2)), O, Zg] and Q.dims == [2, 4, 3, 1]          # 2.2 習題 11
    assert hurewicz(*PRES_Q8)[0] == group(0, (2, 2)) and AP.coset_enumerate(PRES_Q8[1], "ab")[0] == 8
    for kind in CUBE_MAPS:
        for ax in range(3):
            a, b = cube_marker(kind, ax)
            assert np.allclose(a[:, ax], -1) and np.allclose(b[:, ax], 1)
    # 習題 2.2.9、10、19、28、29、30
    assert both(ChainComplex([1, 1, 1], {})) == [Zg, Zg, Zg]                          # (a) S² 兩極黏：S² ∨ S¹
    assert both(cw_circle().tensor(ChainComplex([1, 2], {}))) == [Zg, group(3), group(2)]   # (b)
    assert both(ChainComplex([1, 3, 1], {2: Z([[1], [0], [0]])})) == [Zg, group(2), O]     # (c) ∂P = c
    for m_, n_ in ((2, 3), (4, 6), (5, 5)):
        assert both(cw_presentation("ab", ["a" * m_ + "b" * n_ + "A" * m_ + "B" * n_])) == [Zg, group(2), Zg]   # (d)
    assert both(ChainComplex([1, 1, 2], {2: Z([[2, 2]])})) == [Zg, Z2g, Zg]            # 習題 10：S² 赤道對蹠
    assert both(cross_polytope(2, "equator").chain_complex()) == [Zg, Z2g, Zg]
    assert both(ChainComplex([1, 1, 1, 2], {2: Z([[2]]), 3: Z([[0, 0]])})) == [Zg, Z2g, O, group(2)]
    assert both(cross_polytope(3, "equator").chain_complex()) == [Zg, Z2g, O, group(2)]
    for n in range(2, 7):
        for m_ in range(0, n):
            G = both(cw_rp_quot(n, m_))
            if m_ == 0:
                assert G == both(cw_rp(n))
            if m_ == n - 1:
                assert G == [Zg] + [O] * (n - 1) + [Zg]
    for kind, exp in (("a", [Zg, group(2), Zg]), ("b", [Zg, group(0, (4,)), O])):
        r = x28(kind)
        assert r["cellular"] == exp and r["mv"][1:] == exp[1:]
    for g in range(1, 5):
        r = x29_double(g)
        assert r["mv"] == r["direct"] == [Zg, group(g), group(g), Zg]
        assert r["relative"] == [O, O, group(g), Zg]
    x30 = {"a": [Zg, Zg, Z2g, O], "b": [Zg, Zg, O, O], "c": [Zg, group(2, (2,)), group(1, (2,)), O],
           "d": [Zg, group(1, (2, 2)), Zg, Zg], "e": [Zg, group(1, (2,)), Zg, Zg]}
    for k, exp in x30.items():
        C, f = X30_MAPS[k]
        Tf = mapping_torus(C, f)
        assert both(Tf) == exp == mapping_torus_les(C, f), k
    assert both(mapping_torus(cw_circle(), {0: [[1]], 1: [[-1]]})) == both(cw_klein())          # E2.48：反射的映射環面 = Klein
    # Klein 瓶的 MV
    km = klein_mv()
    assert km["H1"] == group(1, (2,)) and km["H2"] == O and [km["H1"], km["H2"]] == cw_klein().groups()[1:]
    # χ（T2.44）、χ(M_g) = χ(N_2g)、習題 2.2.20–23、25
    for C in (T3, KS, Q, cw_rp(5), cw_lens(5, 3), Ac, cw_surface(3)):
        assert C.chi_cells() == C.chi_betti()
    assert T3.chi_cells() == 0 and [AC.surface(g).chi for g in range(5)] == [2, 0, -2, -4, -6]
    assert [AC.nonorientable(g).chi for g in range(1, 5)] == [1, 0, -1, -2]
    pairs = [(g, h) for g in range(0, 6) for h in range(1, 11) if AC.surface(g).chi == AC.nonorientable(h).chi]
    assert pairs == [(g, 2 * g) for g in range(1, 6)]
    for (X, Y) in ((cw_surface(2), cw_rp(3)), (cw_klein(), S1), (cw_lens(3, 2), cw_surface(1))):
        assert X.tensor(Y).chi_betti() == X.chi_betti() * Y.chi_betti()
    for h in range(1, 4):
        for n in range(1, 4):
            g = n * (h - 1) + 1
            assert AC.surface(g).chi == n * AC.surface(h).chi
    for _ in range(10):                                                    # φ = n(χ − 1)：φ(X) = φ(A) + φ(X/A)
        Xc = AC.Cells(*[int(x) for x in rng.integers(1, 5, size=3)])
        Ac_ = AC.Cells(1, int(rng.integers(0, Xc.c[1] + 1)))
        assert (Xc.chi - 1) == (Ac_.chi - 1) + (Xc.quotient(Ac_).chi - 1)
    # 係數：直接算（GF(p)、ℚ 的秩）vs 習題 43(c) 的公式
    for C in (cw_rp(5), cw_lens(6, 3), cw_klein(), KS, Q, cw_moore(4, 2), cw_nonorientable(3), ex6(3).chain_complex()):
        G = C.groups()
        for p in (2, 3, 5):
            assert C.dims_mod_p(p) == [len(x) for x in coeff_formula(G, p)], (C.title, p)
        assert C.dims_Q() == [r for r, _ in G]
    for n in range(1, 8):                                                   # E2.50
        assert cw_rp(n).dims_mod_p(2) == [1] * (n + 1)
        assert cw_rp(n).dims_mod_p(3) == cw_rp(n).dims_Q() == [1] + [0] * (n - 1) + [1 if n % 2 else 0]
    for m_ in (2, 3, 5):                                                    # E2.51
        X, Sn = cw_moore(m_, 2), cw_sphere(3)
        assert X.reduced_groups()[3] == O and induced_rank_mod_p({3: [[1]]}, X, Sn, 3, m_) == 1
        assert induced_rank_mod_p({3: [[1]]}, X, Sn, 3, 7 if m_ != 7 else 11) == 0

    # ---------- 度數 ----------
    for k in range(-4, 5):
        if k == 0:
            continue
        pre = preimages(zk(k), WIGGLE_Y)
        assert len(pre) == abs(k) and sum(s for _, s in pre) == k == circle_degree(zk(k)) == circle_degree_unwrap(zk(k))
    pw = preimages(WIGGLE, WIGGLE_Y)
    assert sum(s for _, s in pw) == 1 == circle_degree(WIGGLE) == circle_degree_unwrap(WIGGLE) and -1 in [s for _, s in pw]
    assert all(abs((WIGGLE(x) - WIGGLE_Y) / TAU - round((WIGGLE(x) - WIGGLE_Y) / TAU)) < 1e-9 for x, _ in pw)
    for n in range(1, 5):
        perm = list(range(n + 1))
        assert chain_degree(n, perm, [-1] * (n + 1)) == (-1) ** (n + 1) == signed_perm_det(perm, [-1] * (n + 1))
        for _ in range(4):
            p = list(rng.permutation(n + 1))
            sg = [int(x) for x in rng.choice([-1, 1], size=n + 1)]
            assert chain_degree(n, p, sg) == signed_perm_det(p, sg)
    for k in (1, 2, 3):
        for _ in range(50):
            x = rng.normal(size=2 * k)
            x /= np.linalg.norm(x)
            v = tangent_field(x)
            assert abs(np.linalg.norm(v) - 1) < 1e-12 and abs(v @ x) < 1e-12
            assert np.allclose(math.cos(PI) * x + math.sin(PI) * v, -x)
    for k in range(-5, 6):                                                  # P2B.6、2.2 習題 14
        odd, even, d = odd_map_parity(k)
        if k:
            assert odd == (k % 2 != 0) and even == (k % 2 == 0) and (d % 2 == 1) == odd
    q = quaternion_square_roots()
    assert all(v == (-1, 0, 0, 0) for _, v in q)
    for _ in range(20):                                                     # ℂ：z² = w² ⇒ z = ±w
        z, w = complex(*rng.normal(size=2)), complex(*rng.normal(size=2))
        assert (abs(z * z - w * w) < 1e-12) == (abs(z - w) < 1e-12 or abs(z + w) < 1e-12)

    # ---------- Lefschetz ----------
    for A in ([[2, 1], [1, 1]], [[0, -1], [1, 0]], [[3, 2], [1, 1]], [[-1, 0], [0, -1]], [[2, 0], [0, 3]], [[1, 2], [3, 1]]):
        tau, alt, nfix = lefschetz_torus(A)
        assert tau == alt and nfix == abs(alt)
    assert lefschetz_torus([[2, 1], [1, 1]]) == (-1, -1, 1)
    g3 = genus3_rotation()
    assert g3["traces"] == [1, 2, 1] and g3["tau"] == 0 == g3["hopf"] and g3["cells"] == (2, 8, 2)
    assert sum((-1) ** n * c for n, c in enumerate(g3["cells"])) == g3["chi"] == -4
    for n in (1, 2, 3):
        cases = [(list(range(n + 1)), [1] * (n + 1)), (list(range(n + 1)), [-1] * (n + 1)),
                 (list(range(n + 1)), [-1] + [1] * n), ([1, 0] + list(range(2, n + 1)), [1, -1] + [1] * (n - 1))]
        for _ in range(5):
            cases.append(([int(x) for x in rng.permutation(n + 1)], [int(x) for x in rng.choice([-1, 1], size=n + 1)]))
        for perm, sg in cases:
            r = lefschetz_cross(n, perm, sg)
            assert r["homology"] == r["hopf"] == r["chi_fix"] == r["geometric"], (n, perm, sg, r)
            assert (r["deg"] == (-1) ** (n + 1)) == (r["homology"] == 0)    # 2.C 習題 2
    for n in range(1, 5):
        assert lefschetz_sphere(n, (-1) ** (n + 1)) == 0 and lefschetz_sphere(n, 1) == AC.sphere(n).chi == 1 + (-1) ** n
    ap = simplicial_approx_circle(APPROX_F)
    assert ap["deg_g"] == ap["deg_F"] == 2 and ap["simplicial"]
    for deg in (1, -1, 3):
        r = simplicial_approx_circle(lambda t, d=deg: d * t + 0.05 * math.sin(TAU * t))
        assert r["deg_g"] == r["deg_F"] == deg and r["N"] >= 3 * abs(deg)
    for k in range(3, 10):                                                  # 2.C 習題 1：k 邊形最多到 |度數| ⌊k/3⌋
        assert min_edges_brute(k) == k // 3

    # ---------- 2.A、2.B ----------
    assert square_chain() == {(0, 1): 1, (1, 3): 1, (2, 3): -1, (0, 2): -1}
    assert product_chain() == {(1, 2): 1, (0, 2): -1, (0, 1): 1}
    for g in range(1, 4):
        assert hurewicz(AP.surface_gens(g), [AP.surface_relator(g)]) == (group(2 * g),) * 2
    for name in ("Z3", "Z5", "Z2xZ2", "Q8", "D8"):
        gens, rels = AP.PRESENTATIONS[name][:2]
        a, b = hurewicz(gens, rels)
        assert a == b
    for n in range(0, 4):
        w = horned_word(n)
        letters = "abcdefghijklmnop"[: 2 ** n]
        assert len(w) == 4 ** n and AP.reduce(w) == w and all(AP.exp_sum(w, x) == 0 for x in letters) == (n > 0)
        assert set(w.lower()) == set(letters)
    for n in range(2, 6):
        for k in range(0, n):
            assert sphere_complement(n, k) == sphere_complement_rec(n, k)
        for k in range(0, n):
            for l in range(0, n):
                for dj in (False, True):
                    if not dj and (k == 0 or l == 0):
                        continue
                    assert complement_x1(n, k, l, dj) == complement_alexander(n, k, l, dj)

    # ---------- 畫面上的數字 ----------
    EA = exercise_answers()
    assert EA["2.1.4 parachute"] == [Zg, group(2), O] and EA["2.1.5 Klein"] == [Zg, group(1, (2,)), O]
    assert EA["2.1.6 n=1..5 H1"] == [group(0, (2 ** n,)) for n in range(1, 6)] and EA["2.1.7 S3"] == [Zg, O, O, Zg]
    S = screen_numbers()
    assert S["A201"]["X1..X4 的 (rk H1, rk H2)"] == ((3, 0), (2, 0), (2, 1), (2, 0))
    assert S["A202"]["∂∂[v0v1v2v3] 的項數、配對數"] == (12, 6)
    assert S["A202"]["H_*"]["K"] == r"(\mathbb{Z},\mathbb{Z}\oplus\mathbb{Z}_{2},0)"
    assert S["A202"]["最小單純結構 (V, E, F)"] == {"T": (7, 21, 14), "RP2": (6, 15, 10)}
    assert S["A204"]["Δ2×I 的三塊體積"] == ("1/6",) * 3 and S["A204"]["Δ2×I 體積和"] == "1/2"
    assert S["A206"]["細分一次的小三角形數"] == 6 and S["A206"]["S^n 的生成元"] in ("U-L", "-U+L")
    assert S["A207"]["Smith 對角"] == (1, 2) and S["A207"]["習題 6：H1 n = 1..4"] == tuple(rf"\mathbb{{Z}}_{{{2 ** n}}}" for n in range(1, 5))
    assert S["A208"]["z^3 的原像數、局部度數"] == (3, (1, 1, 1)) and S["A208"]["deg(−1) on S^n, n = 1..4"] == (1, -1, 1, -1)
    assert S["A208"]["擺動映射的局部度數"] == (1, -1, 1, -1, 1) or sum(S["A208"]["擺動映射的局部度數"]) == 1
    assert S["A209"]["RP4 H_*"] == r"(\mathbb{Z},\mathbb{Z}_{2},0,\mathbb{Z}_{2},0)" and S["A209"]["N3 的 d2"] == (2, 2, 2)
    assert S["A210"]["零調空間 det"] == -1 and S["A210"]["零調空間 |π1|"] == 120
    assert S["A210"]["L_7 H_*（3 維）"] == r"(\mathbb{Z},\mathbb{Z}_{7},0,\mathbb{Z})"
    assert S["A211"]["χ(T3) 胞腔／Betti"] == (0, 0)
    assert S["A212"]["Klein MV：H1, H2"] == (r"\mathbb{Z}\oplus\mathbb{Z}_{2}", "0")
    assert S["A213"]["RP3 的 Z2 係數維數"] == (1, 1, 1, 1) == S["A213"]["習題 40/43 公式（Z2）"]
    assert S["A213"]["Klein 的 Z2 係數維數、∂2 mod 2"][0] == (1, 2, 1) == tuple(len(x) for x in coeff_formula(cw_klein().groups(), 2))
    assert square_delta("K").chain_complex().dims_mod_p(2) == [1, 2, 1]
    assert S["A213"]["RP3 的 Q 係數維數"] == (1, 0, 0, 1) and S["A213"]["S^2 ∪_3 e^3 → S^3 在 H3(;Z3) 上的秩"] == 1
    assert S["A214"]["Bℭ（嚴格鏈）的單形數"] == (7, 12, 6) == S["A214"]["重心細分的單形數"]
    assert S["A215"]["M2：π1^ab 與 H1"] == (r"\mathbb{Z}^{4}",) * 2
    assert S["A217"]["環面 A = [[2,1],[1,1]] 的 τ、det(I−A)、不動點數"] == (-1, -1, 1)
    assert S["A217"]["虧格 3 轉 π：各維的跡、τ"] == ((1, 2, 1), 0)
    return True


PRES_Q8 = ("ab", ["aaaa", "aaBB", "abaB"])


def ext_cyclic_p(p: int, m: int, n: int) -> list:
    """習題 2.1.14：哪些 A = ℤ_{p^i} ⊕ ℤ_{p^j}（i ≤ j，i + j = m + n）有正合 0 → ℤ_{p^m} → A → ℤ_{p^n} → 0？
    暴力：找 p^m 階元素 x，使 A/⟨x⟩ 是循環群（有元素的階＝|A|/p^m）。回傳 [(i, j)]（i = 0 表示 A 循環）。"""
    out = []
    for i in range(0, (m + n) // 2 + 1):
        j = m + n - i
        a, b = p ** i, p ** j
        elems = [(u, v) for u in range(a) for v in range(b)]

        def order(x):
            k, y = 1, x
            while y != (0, 0):
                y = ((y[0] + x[0]) % a, (y[1] + x[1]) % b)
                k += 1
            return k
        ok = False
        for x in elems:
            if order(x) != p ** m:
                continue
            sub = {((k * x[0]) % a, (k * x[1]) % b) for k in range(p ** m)}
            for y in elems:
                k, z = 1, y
                while z not in sub:
                    z = ((z[0] + y[0]) % a, (z[1] + y[1]) % b)
                    k += 1
                if k == p ** n:
                    ok = True
                    break
            if ok:
                break
        if ok:
            out.append((i, j))
    return out


def _cycle_d1(k: int) -> np.ndarray:
    """k 個頂點、k 條邊圍成的圓（邊 i：v_i → v_{i+1}）的 ∂₁。"""
    M = np.zeros((k, k), dtype=object)
    for i in range(k):
        M[(i + 1) % k, i] += 1
        M[i, i] -= 1
    return M


if __name__ == "__main__":
    import time

    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    t0 = time.time()
    check()
    if "--summary" in sys.argv:
        for scene, items in screen_numbers().items():
            print(scene)
            for k, v in items.items():
                print(f"    {k}：{v}")
    print(f"at_homology：Smith 標準形（自己的＝sympy，含變換矩陣）、同調代表元、X1–X4、T／ℝP²／K（書上的邊界）、Sⁿ 三種結構、"
          f"ℝPⁿ（Δ 商＝胞腔）、最小三角剖分、習題 2.1.2/4–9/14/16/17/20、∂∂ 的抵消、稜柱（形式＝幾何）、重心細分（直徑、排序＝解方程）、"
          f"胞腔 M_g/N_g/ℝPⁿ/ℂPⁿ/透鏡/Moore、零調空間（det −1、|π₁| = 120）、立方體 T³／K×S¹（黏貼＝Künneth）、四元數立方體、"
          f"習題 2.2.9–11/19/20–23/25/28–30、Klein 的 MV、映射環面（錐＝長正合序列）、係數（GF(p)＝習題 43）、度數（原像＝繞數、鏈上＝行列式）、"
          f"Lefschetz（環面、Sⁿ 四種算法、虧格 3）、單純逼近、Hurewicz（交換化＝H₁）、角球面的字、補集（歸納＝Alexander） "
          f"全部驗證通過（{time.time() - t0:.1f} 秒）")
