# 由 combkit/tools/sync_from_hopf_alg.py 從 hopf_alg 專案的 codes/utils/hopf.py 複製；請改 hopf_alg 那份再同步。
"""
hopf.py —— hopf_alg 的數學模組（不需要 manim）：有限維 Hopf 代數的結構常數、檢查公理、解出對極，以及維基條目裡的每一個例子。

（相對路徑以 manim\\projects\\hopf_alg\\codes\\ 為基準。）執行 `python utils/hopf.py` 跑自我測試，最後印「…全部驗證通過」。

有限維 Hopf 代數 FinHopf（係數用 numpy complex，比較用容差 TOL；整數例子印出來都是整數）
    基底 e_0 … e_{d−1}（basis 是名字），乘法 mu[i,j,k]：e_i e_j = Σ_k mu[i,j,k] e_k；單位 unit（向量）
    餘乘法 delta[i,j,k]：Δ e_i = Σ delta[i,j,k] e_j⊗e_k；餘單位 eps（向量）；對極 S[i,j]：S e_i = Σ_j S[i,j] e_j（向量 a 的像是 a @ S）
    H.vec(i)、H.el("cx")              基底向量
    H.mul(a, b)、H.comul(a)           乘法；餘乘法（回傳矩陣 T，T[j,k] = e_j⊗e_k 的係數）
    H.mul2(T, U)                      H⊗H 裡的乘法（分量各自相乘）
    H.axioms()                        dict：assoc、unit、coassoc、counit、bialg（Δ、ε 是代數同態）、antipode → True/False
    H.conv(F, G)                      捲積 F⋆G = ∇∘(F⊗G)∘Δ（F、G 是 d×d 矩陣，同 S 的寫法）；H.etaeps() = η∘ε 是捲積的單位
    H.solve_antipode()                解 id⋆S = S⋆id = η∘ε 這個線性方程組 → (S, rank)；rank = d² 表示解唯一
    H.is_comm()、H.is_cocomm()、H.dual()、H.S_order()、H.antihom_S()
    H.group_likes(values)             在係數 ∈ values 的向量裡找 Δx = x⊗x（搜尋，只用在小例子）
    H.primitives()                    Δx = x⊗1 + 1⊗x 的解空間（零空間的基底）
    H.is_hopf_sub(vectors)            這些向量張成的子空間是否為 Hopf 子代數
    H.terms(T)                        把 H⊗H 的矩陣寫成 [(係數, "c", "x"), …]（給畫面用）
例子
    group_algebra(G)、function_algebra(G)   KG（Δg = g⊗g、S(g) = g⁻¹）與 K^G（Δf(x,y) = f(xy)）；G = cyclic(n) 或 S3
    taft(n)                                 Taft 代數（g^n = 1、x^n = 0、xg = q·gx，Δg = g⊗g，Δx = g⊗x + x⊗1），維數 n²，S 的階 2n
    sweedler()                              = taft(2)，基底 1、c、x、cx（維基表格最後的例子）
    set_group_check(G)                      集合版的 Hopf：μ∘(S×id)∘Δ(x) = x⁻¹x = e
    wiki_connecting_axiom(H, S)             維基「Structure constants」那條式子（只要求兩邊相等）：S = 0 也滿足 → 附錄 A
無窮維、分次的例子（截到某個次數驗證）
    binom_coproduct(n)、exp_grouplike(N)    多項式 K[x]：Δx^n = Σ C(n,k) x^k⊗x^{n−k}；S(x^n) = (−x)^n；e^{tx} 是 group-like
    char_p_frobenius(p)                     特徵 p：C(p,k) ≡ 0（0<k<p），所以 K[x]/(x^p) 也是 Hopf 代數
    T(V)：shuffle_delta(w)、words_check(alphabet, L)   字的串接＋「拆成兩個子字」的餘乘法、S(w) = (−1)^{|w|} 反轉
    對稱函數：e_list、h_list、p_list、alphabet_split_check、antipode_h()（S(h_k) = (−1)^k e_k）
    Lie 群：POINCARE、poincare(name)、graded_square_coeff(deg)、hopf_theorem_check()
表示論：sweedler_rep()、tensor_rep、dual_rep、evaluation_checks()（M*⊗M → K 是模同態、M⊗M* → K 不是）
弱 Hopf：matrix_groupoid(n)、weak_checks(n)（Δ(1) ≠ 1⊗1、ε(ab) ≠ ε(a)ε(b)，但弱公理都成立）
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np

TOL = 1e-9


def _es(*a):
    return np.einsum(*a, optimize=True)


def close(a, b) -> bool:
    return bool(np.allclose(np.asarray(a, dtype=complex), np.asarray(b, dtype=complex), atol=TOL))


def nice(z):
    """複數 → 印出來好看的數（整數、實數或複數）。"""
    z = complex(z)
    if abs(z.imag) < TOL:
        r = z.real
        return int(round(r)) if abs(r - round(r)) < TOL else round(r, 6)
    return complex(round(z.real, 6), round(z.imag, 6))


# =============================================================================== 有限維 Hopf 代數
class FinHopf:
    def __init__(self, name, basis, mu, unit, delta, eps, S=None):
        self.name, self.basis = name, list(basis)
        self.d = len(self.basis)
        self.mu = np.asarray(mu, dtype=complex)
        self.unit = np.asarray(unit, dtype=complex)
        self.delta = np.asarray(delta, dtype=complex)
        self.eps = np.asarray(eps, dtype=complex)
        self.S = None if S is None else np.asarray(S, dtype=complex)

    # ---- 基本運算
    def vec(self, i):
        v = np.zeros(self.d, dtype=complex)
        v[i] = 1
        return v

    def el(self, name):
        return self.vec(self.basis.index(name))

    def mul(self, a, b):
        return _es("i,j,ijk->k", a, b, self.mu)

    def comul(self, a):
        return _es("i,ijk->jk", a, self.delta)

    def mul2(self, T, U):
        return _es("ij,kl,ikm,jln->mn", T, U, self.mu, self.mu)

    def counit(self, a):
        return complex(np.dot(a, self.eps))

    def antipode(self, a):
        return a @ self.S

    def etaeps(self):
        return np.outer(self.eps, self.unit)

    def conv(self, F, G):
        """(F⋆G)(e_i) = Σ delta[i,j,k] F(e_j) G(e_k)。"""
        return _es("ijk,ja,kb,abm->im", self.delta, F, G, self.mu)

    # ---- 公理
    def axioms(self):
        mu, de, I = self.mu, self.delta, np.eye(self.d)
        r = dict(
            assoc=close(_es("ijk,kln->ijln", mu, mu), _es("jlk,ikn->ijln", mu, mu)),
            unit=close(_es("i,ijk->jk", self.unit, mu), I) and close(_es("j,ijk->ik", self.unit, mu), I),
            coassoc=close(_es("ijk,jab->iabk", de, de), _es("ijk,kab->ijab", de, de)),
            counit=close(_es("ijk,j->ik", de, self.eps), I) and close(_es("ijk,k->ij", de, self.eps), I),
            bialg=(close(_es("ijk,kab->ijab", mu, de), _es("iac,jbd,abm,cdn->ijmn", de, de, mu, mu))
                   and close(_es("ijk,k->ij", mu, self.eps), np.outer(self.eps, self.eps))
                   and close(self.comul(self.unit), np.outer(self.unit, self.unit))
                   and close(self.counit(self.unit), 1)),
        )
        if self.S is not None:
            I = np.eye(self.d)
            r["antipode"] = close(self.conv(self.S, I), self.etaeps()) and close(self.conv(I, self.S), self.etaeps())
        return r

    def is_hopf(self):
        return all(self.axioms().values())

    def is_comm(self):
        return close(self.mu, self.mu.transpose(1, 0, 2))

    def is_cocomm(self):
        return close(self.delta, self.delta.transpose(0, 2, 1))

    def solve_antipode(self):
        """id⋆S = η∘ε 與 S⋆id = η∘ε 對 S 是線性的：寫成 (2d², d²) 的方程組。回傳 (S, rank)。"""
        d = self.d
        A1 = _es("ijk,jbm->imkb", self.delta, self.mu).reshape(d * d, d * d)     # (id⋆S)[i,m]
        A2 = _es("ijk,bkm->imjb", self.delta, self.mu).reshape(d * d, d * d)     # (S⋆id)[i,m]
        A = np.vstack([A1, A2])
        rhs = np.concatenate([self.etaeps().ravel()] * 2)
        s, *_ = np.linalg.lstsq(A, rhs, rcond=None)
        S = s.reshape(d, d)
        assert close(A @ s, rhs), f"{self.name}：沒有對極"
        return S, int(np.linalg.matrix_rank(A, tol=1e-8))

    def antihom_S(self):
        """S(ab) = S(b)S(a) 對所有基底。"""
        S = self.S
        lhs = _es("ijk,km->ijm", self.mu, S)
        rhs = _es("ia,jb,bam->ijm", S, S, self.mu)
        return close(lhs, rhs)

    def S_order(self, kmax=24):
        P = np.eye(self.d, dtype=complex)
        for k in range(1, kmax + 1):
            P = P @ self.S
            if close(P, np.eye(self.d)):
                return k
        return None

    def dual(self):
        """H*：乘法來自 Δ 的轉置、餘乘法來自 ∇ 的轉置；單位 = ε、餘單位 = 1、對極 = Sᵀ。"""
        mu_d = _es("cab->abc", self.delta)
        de_d = _es("abc->cab", self.mu)
        return FinHopf(self.name + "*", [b + "*" for b in self.basis], mu_d, self.eps, de_d, self.unit,
                       None if self.S is None else self.S.T)

    def group_likes(self, values=(0, 1, -1)):
        out = []
        for coeffs in itertools.product(values, repeat=self.d):
            x = np.array(coeffs, dtype=complex)
            if np.allclose(x, 0):
                continue
            if close(self.comul(x), np.outer(x, x)):
                out.append(x)
        return out

    def primitives(self):
        d = self.d
        M = np.zeros((d * d, d), dtype=complex)
        for i in range(d):
            e = self.vec(i)
            M[:, i] = (self.comul(e) - np.outer(e, self.unit) - np.outer(self.unit, e)).ravel()
        _, sv, vh = np.linalg.svd(M)
        rank = int((sv > 1e-8).sum())
        return [vh[k].conj() for k in range(rank, d)]

    def is_hopf_sub(self, vectors):
        B = np.array(vectors, dtype=complex).T                          # d × r
        r = np.linalg.matrix_rank(B)

        def inside(v):
            return np.linalg.matrix_rank(np.column_stack([B, v])) == r
        ok = inside(self.unit) and all(inside(self.mul(a, b)) for a in vectors for b in vectors)
        ok = ok and all(inside(self.antipode(a)) for a in vectors)
        for a in vectors:                                               # Δa ∈ A⊗A：每一列、每一行都落在 A 裡
            T = self.comul(a)
            ok = ok and all(inside(T[j]) for j in range(self.d)) and all(inside(T[:, k]) for k in range(self.d))
        return bool(ok)

    def terms(self, T):
        return [(nice(T[j, k]), self.basis[j], self.basis[k]) for j in range(self.d) for k in range(self.d)
                if abs(T[j, k]) > TOL]

    def name_of(self, v):
        return [(nice(v[i]), self.basis[i]) for i in range(self.d) if abs(v[i]) > TOL]


# =============================================================================== 群
def cyclic(n):
    """Z_n：元素 0…n−1、名字 g^k。回傳 (元素, 乘法, 名字)。"""
    els = list(range(n))
    names = ["e"] + [f"g^{k}" if k > 1 else "g" for k in range(1, n)]
    return els, (lambda a, b: (a + b) % n), names


def _cycle_name(p):
    seen, cyc = set(), []
    for i in range(len(p)):
        if i in seen or p[i] == i:
            continue
        c, j = [], i
        while j not in seen:
            seen.add(j)
            c.append(j + 1)
            j = p[j]
        cyc.append("(" + "".join(map(str, c)) + ")")
    return "".join(cyc) or "e"


S3_ELEMENTS = [(0, 1, 2), (1, 0, 2), (2, 1, 0), (0, 2, 1), (1, 2, 0), (2, 0, 1)]


def S3():
    """S3：元素是 (0,1,2) 的排列，(p∘q)(i) = p(q(i))；名字 e、(12)、(13)、(23)、(123)、(132)。"""
    els = S3_ELEMENTS
    return els, (lambda p, q: tuple(p[q[i]] for i in range(3))), [_cycle_name(p) for p in els]


def _group_tables(G):
    els, op, names = G
    idx = {g: i for i, g in enumerate(els)}
    n = len(els)
    e = next(i for i, g in enumerate(els) if all(op(g, h) == h for h in els))
    table = [[idx[op(a, b)] for b in els] for a in els]
    inv = [next(j for j in range(n) if table[i][j] == e) for i in range(n)]
    return n, e, table, inv, names


def group_algebra(G, name="KG"):
    n, e, table, inv, names = _group_tables(G)
    mu = np.zeros((n, n, n))
    de = np.zeros((n, n, n))
    S = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            mu[i, j, table[i][j]] = 1
        de[i, i, i] = 1
        S[i, inv[i]] = 1
    unit = np.eye(n)[e]
    return FinHopf(name, names, mu, unit, de, np.ones(n), S)


def function_algebra(G, name="K^G"):
    """基底 δ_g（在 g 是 1、其他是 0 的函數）：δ_gδ_h = [g=h]δ_g，Δδ_g = Σ_{ab=g} δ_a⊗δ_b，ε(δ_g) = [g=e]，S(δ_g) = δ_{g⁻¹}。"""
    n, e, table, inv, names = _group_tables(G)
    mu = np.zeros((n, n, n))
    de = np.zeros((n, n, n))
    S = np.zeros((n, n))
    for i in range(n):
        mu[i, i, i] = 1
        S[i, inv[i]] = 1
        for a in range(n):
            for b in range(n):
                if table[a][b] == i:
                    de[i, a, b] = 1
    return FinHopf(name, ["δ_" + s for s in names], mu, np.ones(n), de, np.eye(n)[e], S)


def set_group_check(G):
    """集合版：Δ(x) = (x, x)，再 (S×id)、再相乘 → x⁻¹x = e（每一個 x 都一樣），另一邊 xx⁻¹ = e。"""
    n, e, table, inv, _ = _group_tables(G)
    return all(table[inv[x]][x] == e and table[x][inv[x]] == e for x in range(n))


# =============================================================================== Taft / Sweedler
def taft(n, names=None):
    """g^a x^b 的指標 a + n·b。q = e^{2πi/n}；n = 2 時 q = −1，就是 Sweedler 的四維 Hopf 代數。"""
    q = np.exp(2j * np.pi / n) if n != 2 else -1.0
    d = n * n
    idx = lambda a, b: (a % n) + n * b                              # noqa: E731
    mu = np.zeros((d, d, d), dtype=complex)
    for a, b, a2, b2 in itertools.product(range(n), repeat=4):
        if b + b2 < n:
            mu[idx(a, b), idx(a2, b2), idx(a + a2, b + b2)] = q ** (b * a2)
    unit = np.eye(d)[0]
    eps = np.array([1.0 if b == 0 else 0.0 for b in range(n) for a in range(n)])
    if names is None:
        names = []
        for b in range(n):
            for a in range(n):
                s = ("" if a == 0 else ("g" if a == 1 else f"g^{a}")) + ("" if b == 0 else ("x" if b == 1 else f"x^{b}"))
                names.append(s or "1")
    H = FinHopf(f"Taft{n}", names, mu, unit, np.zeros((d, d, d)), eps)
    g, x = H.vec(idx(1, 0)), H.vec(idx(0, 1))
    one = H.unit
    dg, dx = np.outer(g, g), np.outer(g, x) + np.outer(x, one)
    de = np.zeros((d, d, d), dtype=complex)
    Sg = H.vec(idx(n - 1, 0))
    Sx = -H.mul(Sg, x)
    S = np.zeros((d, d), dtype=complex)
    for b in range(n):
        for a in range(n):
            T = np.outer(one, one)
            for _ in range(a):
                T = H.mul2(T, dg)
            for _ in range(b):
                T = H.mul2(T, dx)
            de[idx(a, b)] = T
            v = one.copy()                                           # S(g^a x^b) = S(x)^b S(g)^a
            for _ in range(b):
                v = H.mul(v, Sx)
            for _ in range(a):
                v = H.mul(v, Sg)
            S[idx(a, b)] = v
    H.delta, H.S = de, S
    return H


def sweedler():
    H = taft(2, names=["1", "c", "x", "cx"])
    H.name = "H4"
    return H


SWEEDLER_MUL = {                                 # 乘法表（列 × 行）：從 sweedler() 讀出並在 self_test 核對
    ("x", "c"): (-1, "cx"), ("c", "x"): (1, "cx"), ("x", "x"): (0, None), ("c", "c"): (1, "1"),
    ("cx", "c"): (-1, "x"), ("c", "cx"): (1, "x"), ("cx", "x"): (0, None), ("x", "cx"): (0, None), ("cx", "cx"): (0, None),
}


def wiki_connecting_axiom(H, S):
    """維基寫的 ν_k^{ij} τ_j^m μ^n_{im} = ν_k^{jm} τ_j^i μ^n_{im}：只說 id⋆S = S⋆id，沒說兩邊都等於 η∘ε。"""
    I = np.eye(H.d)
    return close(H.conv(I, S), H.conv(S, I))


# =============================================================================== 多項式、特徵 p
def binom_coproduct(n):
    return [math.comb(n, k) for k in range(n + 1)]


def antipode_poly_check(n):
    """Σ_k C(n,k) S(x^k) x^{n−k} = Σ_k C(n,k)(−1)^k x^n = 0（n ≥ 1）。"""
    return sum(math.comb(n, k) * (-1) ** k for k in range(n + 1)) == (1 if n == 0 else 0)


def exp_grouplike(N):
    """e^{tx} = Σ t^n x^n / n!：Δ(e^{tx}) 的 x^i⊗x^j 係數 = C(i+j,i)/(i+j)! = (1/i!)(1/j!)，所以 Δ(e^{tx}) = e^{tx}⊗e^{tx}。"""
    return all(Fraction(math.comb(i + j, i), math.factorial(i + j)) == Fraction(1, math.factorial(i) * math.factorial(j))
               for i in range(N + 1) for j in range(N + 1 - i))


def char_p_frobenius(p):
    return all(math.comb(p, k) % p == 0 for k in range(1, p))


# =============================================================================== 張量代數 T(V)
def shuffle_delta(w):
    """Δ(字) = Σ_{位置子集 I} w_I ⊗ w_{I^c}（字母是本原元素：Δa = a⊗1 + 1⊗a）。回傳 {(左, 右): 係數}。"""
    out = {}
    n = len(w)
    for mask in range(1 << n):
        L = tuple(w[i] for i in range(n) if mask >> i & 1)
        R = tuple(w[i] for i in range(n) if not mask >> i & 1)
        out[(L, R)] = out.get((L, R), 0) + 1
    return out


def T_antipode(w):
    return (-1) ** len(w), tuple(reversed(w))


def _tt_mul(A, B):
    out = {}
    for (a1, a2), x in A.items():
        for (b1, b2), y in B.items():
            k = (a1 + b1, a2 + b2)
            out[k] = out.get(k, 0) + x * y
    return {k: v for k, v in out.items() if v}


def words_check(alphabet=("a", "b"), L=4):
    """長度 ≤ L 的字：Δ(uv) = Δ(u)Δ(v)、餘結合、對極公理 Σ S(w₁)w₂ = ε(w)；交換 ⟺ 只有一個字母。"""
    words = [w for n in range(L + 1) for w in itertools.product(alphabet, repeat=n)]
    ok = True
    for u in words:
        for v in words:
            if len(u) + len(v) <= L:
                ok &= shuffle_delta(u + v) == _tt_mul(shuffle_delta(u), shuffle_delta(v))
    for w in words:
        left, right = {}, {}                                         # (Δ⊗id)Δ 與 (id⊗Δ)Δ
        for (a, b), x in shuffle_delta(w).items():
            for (a1, a2), y in shuffle_delta(a).items():
                left[(a1, a2, b)] = left.get((a1, a2, b), 0) + x * y
            for (b1, b2), y in shuffle_delta(b).items():
                right[(a, b1, b2)] = right.get((a, b1, b2), 0) + x * y
        ok &= left == right
        acc = {}
        for (a, b), x in shuffle_delta(w).items():
            s, ra = T_antipode(a)
            acc[ra + b] = acc.get(ra + b, 0) + s * x
        acc = {k: v for k, v in acc.items() if v}
        ok &= acc == ({(): 1} if not w else {})
    return bool(ok)


def commutator_primitive():
    """[a,b] = ab − ba 也是本原的：Δ(ab − ba) = (ab − ba)⊗1 + 1⊗(ab − ba)。"""
    D = {}
    for w, s in ((("a", "b"), 1), (("b", "a"), -1)):
        for k, v in shuffle_delta(w).items():
            D[k] = D.get(k, 0) + s * v
    D = {k: v for k, v in D.items() if v}
    return D == {(("a", "b"), ()): 1, (("b", "a"), ()): -1, ((), ("a", "b")): 1, ((), ("b", "a")): -1}


# =============================================================================== 對稱函數
def _series_mul(A, B, K):
    return [sum(A[i] * B[k - i] for i in range(k + 1)) for k in range(K + 1)]


def e_list(xs, K):
    """e_0 … e_K：∏(1 + x t) 的係數。"""
    E = [Fraction(1)] + [Fraction(0)] * K
    for x in xs:
        E = _series_mul(E, [Fraction(1), Fraction(x)] + [Fraction(0)] * (K - 1), K)
    return E


def h_list(xs, K):
    """h_0 … h_K：∏ 1/(1 − x t) 的係數。"""
    H = [Fraction(1)] + [Fraction(0)] * K
    for x in xs:
        H = _series_mul(H, [Fraction(x) ** k for k in range(K + 1)], K)
    return H


def p_list(xs, K):
    return [Fraction(len(xs))] + [sum(Fraction(x) ** k for x in xs) for k in range(1, K + 1)]


def alphabet_split_check(xs, ys, K):
    """把變數分成兩堆 x、y：h_k(x∪y) = Σ h_i(x)h_{k−i}(y)；e 一樣；p_k(x∪y) = p_k(x) + p_k(y)（本原）。"""
    hx, hy, hxy = h_list(xs, K), h_list(ys, K), h_list(list(xs) + list(ys), K)
    ex, ey, exy = e_list(xs, K), e_list(ys, K), e_list(list(xs) + list(ys), K)
    px, py, pxy = p_list(xs, K), p_list(ys, K), p_list(list(xs) + list(ys), K)
    return (hxy == _series_mul(hx, hy, K) and exy == _series_mul(ex, ey, K)
            and all(pxy[k] == px[k] + py[k] for k in range(1, K + 1)))


def eh_identity(xs, K):
    """Σ_{i=0}^{k} (−1)^i e_i h_{k−i} = 0（k ≥ 1）：這正是對極公理 Σ S(h_i) h_{k−i} = 0。"""
    e, h = e_list(xs, K), h_list(xs, K)
    return all(sum((-1) ** i * e[i] * h[k - i] for i in range(k + 1)) == 0 for k in range(1, K + 1))


def antipode_h(K=6):
    """在 Q[h_1, h_2, …] 裡由對極公理遞迴解 S(h_k)，再和 (−1)^k e_k（用 h 表示）比較。回傳 S(h_1..h_K) 的 sympy 式子。"""
    import sympy as sp
    h = [sp.Integer(1)] + list(sp.symbols(f"h1:{K + 1}"))
    S = [sp.Integer(1)]
    for k in range(1, K + 1):
        S.append(sp.expand(-sum(S[i] * h[k - i] for i in range(k))))
    e = [sp.Integer(1)]                                              # (−1)^k e_k = −Σ_{i<k} (−1)^i e_i h_{k−i}
    for k in range(1, K + 1):
        e.append(sp.expand((-1) ** (k + 1) * sum((-1) ** i * e[i] * h[k - i] for i in range(k))))
    assert all(sp.expand(S[k] - (-1) ** k * e[k]) == 0 for k in range(K + 1))
    return S, e, h


# =============================================================================== Lie 群的上同調（Hopf 定理）
POINCARE = {                                       # 外代數生成元的次數（有理係數）
    "S^1": (1,), "S^3=SU(2)": (3,), "SO(3)": (3,), "U(2)": (1, 3), "U(3)": (1, 3, 5), "SU(3)": (3, 5),
    "U(4)": (1, 3, 5, 7), "Sp(2)": (3, 7), "G_2": (3, 11), "T^2": (1, 1),
}
LIE_DIM = {"S^1": 1, "S^3=SU(2)": 3, "SO(3)": 3, "U(2)": 4, "U(3)": 9, "SU(3)": 8, "U(4)": 16, "Sp(2)": 10, "G_2": 14, "T^2": 2}


def poincare(name):
    """∏(1 + t^d) 的係數串列（第 k 個 = dim H^k）。"""
    c = [1]
    for d in POINCARE[name]:
        new = c + [0] * d
        for k, v in enumerate(c):
            new[k + d] += v
        c = new
    return c


def graded_square_coeff(deg):
    """(x⊗1 + 1⊗x)² 裡 x⊗x 的係數：(x⊗1)(1⊗x) + (1⊗x)(x⊗1) = (1 + (−1)^{deg·deg}) x⊗x。奇數次 → 0（和 x² = 0 相容）。"""
    return 1 + (-1) ** (deg * deg)


def power_cross_coeff(k, p=0):
    """y 是偶數次本原元：Δ(y^k) 裡 y^{k−1}⊗y 的係數 = k（特徵 p 時取 mod p）。不為 0 ⇒ y^{k−1} ≠ 0 推得 y^k ≠ 0。"""
    return k % p if p else k


def hopf_theorem_check():
    ok = True
    for name, degs in POINCARE.items():
        c = poincare(name)
        ok &= all(d % 2 == 1 for d in degs)
        ok &= sum(degs) == LIE_DIM[name] == len(c) - 1               # 最高次 = 流形的維數
        ok &= sum(c) == 2 ** len(degs)                               # P(1) = 2^秩
        ok &= sum((-1) ** k * v for k, v in enumerate(c)) == 0       # P(−1) = 0：Euler 示性數 0
        ok &= c == c[::-1]                                           # Poincaré 對偶
    ok &= graded_square_coeff(1) == 0 and graded_square_coeff(3) == 0 and graded_square_coeff(2) == 2
    ok &= all(power_cross_coeff(k) != 0 for k in range(1, 50))
    ok &= power_cross_coeff(5, 5) == 0                               # 特徵 5：y^5 可以是 0
    return bool(ok)


def connected_counterexample():
    """維基的 Hopf 定理少了「連通（A⁰ = K）」：KZ₂ 放在 0 次是有限維、交換、餘交換，卻不是外代數（1 − g 不冪零）。"""
    H = group_algebra(cyclic(2), "KZ2")
    a = H.unit - H.vec(1)                                            # 1 − g，ε(1 − g) = 0
    a2 = H.mul(a, a)
    return H.is_hopf() and H.is_comm() and H.is_cocomm() and close(a2, 2 * a) and not close(a2, 0)


# =============================================================================== 表示論（Sweedler 的二維表示）
REP_C = np.array([[1, 0], [0, -1]], dtype=complex)
REP_X = np.array([[0, 0], [1, 0]], dtype=complex)                    # x e₁ = e₂、x e₂ = 0


def sweedler_rep(H=None):
    """ρ(c^a x^b) = ρ(c)^a ρ(x)^b；回傳 [ρ(1), ρ(c), ρ(x), ρ(cx)]。"""
    return [np.linalg.matrix_power(REP_C, a) @ np.linalg.matrix_power(REP_X, b) for b in range(2) for a in range(2)]


def is_rep(H, rho):
    return all(close(rho[i] @ rho[j], sum(H.mu[i, j, k] * rho[k] for k in range(H.d))) for i in range(H.d)
               for j in range(H.d)) and close(sum(H.unit[k] * rho[k] for k in range(H.d)), np.eye(rho[0].shape[0]))


def tensor_rep(H, r1, r2):
    """a·(m⊗n) = Δ(a)(m⊗n) = Σ a₁m ⊗ a₂n。"""
    return [sum(H.delta[i, j, k] * np.kron(r1[j], r2[k]) for j in range(H.d) for k in range(H.d)) for i in range(H.d)]


def dual_rep(H, r):
    """(a·f)(m) = f(S(a)m)：矩陣是 ρ(S a) 的轉置。"""
    return [sum(H.S[i, j] * r[j] for j in range(H.d)).T for i in range(H.d)]


def evaluation_checks():
    """M*⊗M → K（f⊗m ↦ f(m)）是模同態；M⊗M* → K（m⊗f ↦ f(m)）不是。回傳 (左邊成立, 右邊成立, 反例 a 的名字)。"""
    H = sweedler()
    r = sweedler_rep(H)
    rd = dual_rep(H, r)
    n = r[0].shape[0]
    ev = np.eye(n).reshape(1, n * n)                                 # f_i ⊗ m_j ↦ δ_ij，兩種排法都是單位矩陣攤平
    left = tensor_rep(H, rd, r)
    right = tensor_rep(H, r, rd)
    okL = all(close(ev @ left[i], H.eps[i] * ev) for i in range(H.d))
    bad = [H.basis[i] for i in range(H.d) if not close(ev @ right[i], H.eps[i] * ev)]
    return okL, not bad, bad


# =============================================================================== 弱 Hopf 代數：矩陣（成對群胚）
def matrix_groupoid(n):
    """基底 e_ij（指標 i·n + j）：e_ij e_kl = δ_jk e_il；Δe_ij = e_ij⊗e_ij；ε(e_ij) = 1；S(e_ij) = e_ji。"""
    d = n * n
    I = lambda i, j: i * n + j                                       # noqa: E731
    mu = np.zeros((d, d, d))
    de = np.zeros((d, d, d))
    S = np.zeros((d, d))
    for i, j in itertools.product(range(n), repeat=2):
        de[I(i, j), I(i, j), I(i, j)] = 1
        S[I(i, j), I(j, i)] = 1
        for l in range(n):
            mu[I(i, j), I(j, l), I(i, l)] = 1
    unit = sum(np.eye(d)[I(i, i)] for i in range(n))
    return FinHopf(f"M{n}", [f"e_{i + 1}{j + 1}" for i in range(n) for j in range(n)], mu, unit, de, np.ones(d), S)


def weak_checks(n=2):
    H = matrix_groupoid(n)
    d, mu, de, eps = H.d, H.mu, H.delta, H.eps
    one = H.unit
    D1 = H.comul(one)
    ax = H.axioms()
    r = dict(assoc=ax["assoc"], unit=ax["unit"], coassoc=ax["coassoc"], counit=ax["counit"],
             delta_mult=close(_es("ijk,kab->ijab", mu, de), _es("iac,jbd,abm,cdn->ijmn", de, de, mu, mu)),
             delta1_not_11=not close(D1, np.outer(one, one)),
             eps_not_mult=not close(_es("ijk,k->ij", mu, eps), np.outer(eps, eps)))
    # (Δ(1)⊗1)(1⊗Δ(1)) = (1⊗Δ(1))(Δ(1)⊗1) = (Δ⊗id)Δ(1)：三階張量
    A = _es("ab,c->abc", D1, one)
    B = _es("a,bc->abc", one, D1)
    m3 = lambda X, Y: _es("abc,def,adx,bey,cfz->xyz", X, Y, mu, mu, mu)          # noqa: E731
    r["delta1"] = close(m3(A, B), m3(B, A)) and close(m3(A, B), _es("jk,jab->abk", D1, de))
    # ε(abc) = Σ ε(ab₁)ε(b₂c) = Σ ε(ab₂)ε(b₁c)
    m = lambda a, b: H.mul(a, b)                                     # noqa: E731
    E2 = _es("abk,k->ab", mu, eps)                                   # E2[a,b] = ε(e_a e_b)
    lhs = _es("abk,kc->abc", mu, E2)
    s1 = _es("bjk,aj,kc->abc", de, E2, E2)
    s2 = _es("bjk,ak,jc->abc", de, E2, E2)
    r["eps3"] = close(lhs, s1) and close(lhs, s2)
    # 弱對極的三條：S(a₁)a₂ = 1₁ ε(a1₂)、a₁S(a₂) = ε(1₁a)1₂、S(a₁)a₂S(a₃) = S(a)
    ok1 = ok2 = ok3 = True
    PiR, PiL = [], []
    for a in range(d):
        va = H.vec(a)
        T = H.comul(va)
        l1 = sum(T[j, k] * m(H.antipode(H.vec(j)), H.vec(k)) for j in range(d) for k in range(d))
        r1 = sum(D1[j, k] * H.counit(m(va, H.vec(k))) * H.vec(j) for j in range(d) for k in range(d))
        l2 = sum(T[j, k] * m(H.vec(j), H.antipode(H.vec(k))) for j in range(d) for k in range(d))
        r2 = sum(D1[j, k] * H.counit(m(H.vec(j), va)) * H.vec(k) for j in range(d) for k in range(d))
        T3 = _es("jk,jab->abk", T, de)                          # (Δ⊗id)Δa
        l3 = sum(T3[i, j, k] * m(m(H.antipode(H.vec(i)), H.vec(j)), H.antipode(H.vec(k)))
                 for i in range(d) for j in range(d) for k in range(d))
        ok1 &= close(l1, r1)
        ok2 &= close(l2, r2)
        ok3 &= close(l3, H.antipode(va))
        PiR.append(l1)
        PiL.append(l2)
    r.update(S1=bool(ok1), S2=bool(ok2), S3=bool(ok3))
    diag = [i * n + i for i in range(n)]
    in_diag = lambda v: all(abs(v[k]) < TOL for k in range(d) if k not in diag)          # noqa: E731
    r["images_diagonal"] = all(in_diag(v) for v in PiR + PiL) and np.linalg.matrix_rank(np.array(PiR)) == n
    return r


# =============================================================================== 自我測試
def self_test():
    # ---- 群代數與函數代數
    for G, nm in ((cyclic(3), "Z3"), (S3(), "S3")):
        KG, KG_ = group_algebra(G), function_algebra(G)
        assert KG.is_hopf() and KG_.is_hopf(), nm
        assert KG.is_cocomm() and KG_.is_comm()
        abelian = nm == "Z3"
        assert KG.is_comm() == abelian and KG_.is_cocomm() == abelian
        D = KG.dual()
        assert D.is_hopf() and close(D.mu, KG_.mu) and close(D.delta, KG_.delta) and close(D.S, KG_.S)
        S, rank = KG.solve_antipode()
        assert close(S, KG.S) and rank == KG.d ** 2                  # 唯一
        assert KG.antihom_S() and KG.S_order() == 2
        assert set_group_check(G)
        assert wiki_connecting_axiom(KG, np.zeros((KG.d, KG.d)))     # S = 0 也滿足維基那條式子
        assert not close(KG.conv(np.eye(KG.d), np.zeros((KG.d, KG.d))), KG.etaeps())
    KS3 = group_algebra(S3())
    assert KS3.basis == ["e", "(12)", "(13)", "(23)", "(123)", "(132)"]
    assert len(KS3.group_likes()) == 6                               # 群元素（係數 0、±1 的向量裡只有它們）
    assert len(function_algebra(S3()).group_likes()) == 2            # K^{S3} 的 group-like = 特徵標：1 與 sign
    sub = {"{e}": ["e"], "<(12)>": ["e", "(12)"], "<(123)>": ["e", "(123)", "(132)"], "S3": KS3.basis}
    for k, v in sub.items():
        assert KS3.is_hopf_sub([KS3.el(b) for b in v]) and 6 % len(v) == 0, k
    assert not KS3.is_hopf_sub([KS3.el("e"), KS3.el("(12)"), KS3.el("(13)")])
    # 捲積：KG 上 (f⋆g)(x) = f(x)g(x)
    I = np.eye(6)
    assert close(KS3.conv(I, I), np.array([KS3.mul(KS3.vec(i), KS3.vec(i)) for i in range(6)]))

    # ---- Sweedler 與 Taft
    H = sweedler()
    assert H.is_hopf() and not H.is_comm() and not H.is_cocomm() and H.d == 4
    for (a, b), (s, c) in SWEEDLER_MUL.items():
        p = H.mul(H.el(a), H.el(b))
        assert close(p, 0) if c is None else close(p, s * H.el(c)), (a, b)
    assert H.terms(H.comul(H.el("x"))) == [(1, "c", "x"), (1, "x", "1")]
    assert H.terms(H.comul(H.el("cx"))) == [(1, "1", "cx"), (1, "cx", "c")]
    assert H.name_of(H.antipode(H.el("x"))) == [(-1, "cx")] and H.name_of(H.antipode(H.el("cx"))) == [(1, "x")]
    assert H.name_of(H.antipode(H.el("c"))) == [(1, "c")]
    assert H.S_order() == 4 and H.antihom_S()
    S2x = H.antipode(H.antipode(H.el("x")))
    assert close(S2x, -H.el("x"))
    S, rank = H.solve_antipode()
    assert close(S, H.S) and rank == 16
    gl = H.group_likes()
    assert len(gl) == 2 and any(close(g, H.el("1")) for g in gl) and any(close(g, H.el("c")) for g in gl)
    assert H.primitives() == []
    assert H.is_hopf_sub([H.el("1"), H.el("c")])                    # K[c]：2 | 4（Nichols–Zoeller）
    D = H.dual()
    assert D.is_hopf() and not D.is_comm() and not D.is_cocomm()
    for n in (3, 4):
        T = taft(n)
        assert T.is_hopf() and T.S_order() == 2 * n and T.d == n * n and not T.is_comm() and not T.is_cocomm()
    assert wiki_connecting_axiom(H, np.zeros((4, 4)))

    # ---- 多項式、特徵 p
    assert binom_coproduct(4) == [1, 4, 6, 4, 1]
    assert all(antipode_poly_check(n) for n in range(12))
    assert exp_grouplike(10)
    assert char_p_frobenius(2) and char_p_frobenius(3) and char_p_frobenius(5)
    assert not char_p_frobenius(4)                                   # 4 不是質數：C(4,2) = 6 不被 4 整除

    # ---- 張量代數
    assert words_check(("a", "b"), 4) and words_check(("a",), 6)
    assert len(shuffle_delta(("a", "b", "c"))) == 8
    assert shuffle_delta(("a", "a")) == {(("a", "a"), ()): 1, (("a",), ("a",)): 2, ((), ("a", "a")): 1}
    assert T_antipode(("a", "b", "c")) == (-1, ("c", "b", "a"))
    assert commutator_primitive()

    # ---- 對稱函數
    assert alphabet_split_check([1, 2], [3], 5) and alphabet_split_check([1, 2, 5], [3, 4], 6)
    assert eh_identity([1, 2, 3, 4], 8)
    assert e_list([1, 2, 3], 3) == [1, 6, 11, 6] and h_list([1, 2, 3], 3) == [1, 6, 25, 90]
    Sh, e, h = antipode_h(6)
    import sympy as sp
    assert sp.expand(Sh[2] - (h[1] ** 2 - h[2])) == 0
    assert sp.expand(Sh[3] - (-(h[1] ** 3) + 2 * h[1] * h[2] - h[3])) == 0
    xs = [1, 2, 3]
    vals = dict(zip(h[1:], h_list(xs, 6)[1:]))
    E = e_list(xs, 6)
    assert all(Sh[k].subs(vals) == (-1) ** k * E[k] for k in range(1, 7))

    # ---- Lie 群
    assert hopf_theorem_check()
    assert poincare("U(2)") == [1, 1, 0, 1, 1] and poincare("SU(3)") == [1, 0, 0, 1, 0, 1, 0, 0, 1]
    assert connected_counterexample()

    # ---- 表示論
    rho = sweedler_rep(H)
    assert is_rep(H, rho) and is_rep(H, tensor_rep(H, rho, rho)) and is_rep(H, dual_rep(H, rho))
    assert is_rep(H, [np.array([[e]]) for e in H.eps])               # 平凡表示 ε
    okL, okR, bad = evaluation_checks()
    assert okL and not okR and bad == ["x", "cx"]

    # ---- 弱 Hopf
    for n in (2, 3):
        r = weak_checks(n)
        assert all(r.values()), r
    M2 = matrix_groupoid(2)
    assert not M2.axioms()["bialg"]                                 # 不是一般的雙代數
    return True


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    self_test()
    H = sweedler()
    print("Sweedler：Δx =", H.terms(H.comul(H.el("x"))), "；S 的階 =", H.S_order())
    print("Taft 3、4：S 的階 =", taft(3).S_order(), taft(4).S_order())
    print("求值映射：M*⊗M→K 成立 =", evaluation_checks()[0], "；M⊗M*→K 失敗的基底 =", evaluation_checks()[2])
    print("hopf.py 全部驗證通過")
