# 由 combkit/tools/sync_from_smash_prod.py 從 smash_prod 專案的 codes/utils/smash.py 複製；請改 smash_prod 那份再同步。
"""
smash.py —— 粉碎積（smash product）X∧Y 的數學（純 Python＋numpy，不 import manim）

（相對路徑以 manim\\projects\\smash_prod\\codes\\ 為基準。）胞腔計數與同調沿用 combkit 的 at_cells（AC）、at_homology（AH）。
    python utils/smash.py      自我測試 check()，最後印出「smash：…全部驗證通過」

一、有基點的有限集合（「玩具模型」：一個點當作 0）
    pset(n) = (0, 1, …, n−1)，基點是 0
    smash_class(x, y)          (x, y) 在 X∧Y 裡的類：x = 0 或 y = 0 → 0（基點），否則 (x, y)
    smash_set(nx, ny)          X∧Y 的元素（基點 0 在最前面）；smash_size(nx, ny) = (nx−1)(ny−1)+1
    wedge_size(nx, ny) = nx+ny−1；product_size = nx·ny；product − wedge + 1 = smash
    swap_map(nx, ny)           X∧Y → Y∧X 的對應（dict）；assoc_map(nx, ny, nz)：(X∧Y)∧Z → X∧(Y∧Z)
    unit_map(nx)               X∧S⁰ → X（S⁰ = {0, 1}）
    maps_star(na, ny)          所有保基點的映射 A → Y（tuple：f[a]）；個數 ny^(na−1)
    curry(f, nx, na, ny)       f：X∧A → Y（dict：類 → 值）變成 g：X → Maps*(A, Y)（tuple，g[x] 是一個映射）
    uncurry(g, nx, na)         反過來
    adjunction_counts(nx, na, ny)  兩邊的個數（暴力列舉）與公式 ny^((nx−1)(na−1))
    flat_domain_smash(k1, k2)  平坦定義域 D⊥（k 個值＋⊥）的嚴格積：k1·k2 + 1 個元素（⊥ 當基點）
二、幾何（畫圖與影片用的公式）
    sq_to_sphere(x, y)         [−1, 1]² → S²：取 r = max(|x|, |y|)，方向 (x, y)/|(x, y)|，極角 θ = πr；
                               中心 → 北極 (0,0,1)，整個邊界 → 南極 (0,0,−1)：I²/∂I² ≅ S² ＝ S¹∧S¹
    sq_to_disk(x, y)           同一個方向、半徑 r 的圓盤點（正方形 → 圓盤）
    torus_uv_to_square(u, v)   環面參數 (u, v) ∈ [0, 2π)² → 正方形 [−1, 1]²：楔和（u = 0 或 v = 0）落在正方形的邊上
    torus_to_sphere(u, v)      合成：T² → T²/(S¹∨S¹) ≅ S²
    injectivity_gap(f, N)      在內部的 N×N 格點上，不同點的像的最小距離（> 0 表示看起來是一對一）
    collapse_point(x, y, t, bx, by)  「壓掉 X∨Y」的動畫：t = 1 時每個象限變成以基點為尖端的花瓣（X∨Y 全部到基點）
    collapse_components(bx, by, N)  I×I 以 (bx, by) 為基點時，壓掉 X∨Y（x = bx 或 y = by 兩條線）後，
                               基點以外剩幾塊（格點上的連通分量）：角落 1、邊上 2、中心 4 ——粉碎積跟基點有關
三、胞腔（AC.Cells 的多項式 P(t)）
    smash_cells(X, Y)          = X.smash(Y)；reduced_chi(X) = χ(X) − 1（乘法性：χ̃(X∧Y) = χ̃(X)·χ̃(Y)）
    sphere_smash(m, n)         S^m∧S^n 的胞腔 = S^{m+n} 的胞腔
四、同調（AH.ChainComplex）
    smash_chain(C, D)          C⊗D（胞腔積）再除掉含基點 0 胞腔（第 0 個 0 胞腔）的胞腔：X∧Y 的胞腔鏈複形
    smash_groups(C, D)         X∧Y 的約化同調（相對鏈複形的同調 = H̃(X∧Y)；(rank, 撓係數) 的串列）；reduced_kunneth(C, D) 用約化 Künneth 公式另算一次
                               例：ℝP²∧ℝP² 的約化同調 0, 0, ℤ₂, ℤ₂（第 3 維的 ℤ₂ 來自 Tor）
check()
"""
from __future__ import annotations

import math
import sys
from itertools import product
from math import gcd
from pathlib import Path

import numpy as np


from combkit import at_cells as AC  # noqa: E402
from combkit import at_homology as AH  # noqa: E402

PI, TAU = math.pi, math.tau


# ---------------------------------------------------------------------------
# 一、有基點的有限集合
# ---------------------------------------------------------------------------
def pset(n: int) -> tuple:
    return tuple(range(n))


def smash_class(x, y):
    return 0 if (x == 0 or y == 0) else (x, y)


def smash_set(nx: int, ny: int) -> list:
    return [0] + [(x, y) for x in range(1, nx) for y in range(1, ny)]


def smash_size(nx: int, ny: int) -> int:
    return (nx - 1) * (ny - 1) + 1


def wedge_size(nx: int, ny: int) -> int:
    return nx + ny - 1


def product_size(nx: int, ny: int) -> int:
    return nx * ny


def swap_map(nx: int, ny: int) -> dict:
    return {c: (0 if c == 0 else (c[1], c[0])) for c in smash_set(nx, ny)}


def assoc_map(nx: int, ny: int, nz: int) -> dict:
    """((x, y), z) ↦ (x, (y, z))；基點 ↦ 基點。在 (X∧Y)∧Z 的類上定義，檢查它是良定義的雙射。"""
    out = {}
    for x, y, z in product(range(nx), range(ny), range(nz)):
        left = smash_class(smash_class(x, y), z)
        right = smash_class(x, smash_class(y, z))
        assert out.get(left, right) == right, "不是良定義"
        out[left] = right
    return out


def unit_map(nx: int) -> dict:
    """X∧S⁰ → X：(x, 1) ↦ x，基點 ↦ 0。"""
    return {c: (0 if c == 0 else c[0]) for c in smash_set(nx, 2)}


def maps_star(na: int, ny: int) -> list:
    return [(0,) + rest for rest in product(range(ny), repeat=na - 1)]


def curry(f: dict, nx: int, na: int, ny: int) -> tuple:
    return tuple(tuple(f[smash_class(x, a)] for a in range(na)) for x in range(nx))


def uncurry(g: tuple, nx: int, na: int) -> dict:
    return {smash_class(x, a): g[x][a] for x in range(nx) for a in range(na)}


def smash_maps(nx: int, na: int, ny: int) -> list:
    """所有保基點的映射 X∧A → Y（dict：類 → 值）。"""
    cls = smash_set(nx, na)[1:]
    return [dict(zip([0] + cls, (0,) + vals)) for vals in product(range(ny), repeat=len(cls))]


def adjunction_counts(nx: int, na: int, ny: int) -> tuple:
    left = smash_maps(nx, na, ny)
    hom_ay = maps_star(na, ny)
    right = [(hom_ay[0],) + rest for rest in product(hom_ay, repeat=nx - 1)]   # g(0) 必須是常數映射（基點）
    return len(left), len(right), ny ** ((nx - 1) * (na - 1))


def flat_domain_smash(k1: int, k2: int) -> int:
    return k1 * k2 + 1


# ---------------------------------------------------------------------------
# 二、幾何
# ---------------------------------------------------------------------------
def sq_to_disk(x: float, y: float) -> np.ndarray:
    r = max(abs(x), abs(y))
    if r < 1e-15:
        return np.zeros(2)
    d = np.array([x, y]) / math.hypot(x, y)
    return r * d


def sq_to_sphere(x: float, y: float) -> np.ndarray:
    r = max(abs(x), abs(y))
    if r < 1e-15:
        return np.array([0.0, 0.0, 1.0])
    d = np.array([x, y]) / math.hypot(x, y)
    th = PI * r
    return np.array([math.sin(th) * d[0], math.sin(th) * d[1], math.cos(th)])


def torus_uv_to_square(u: float, v: float) -> tuple:
    """u, v ∈ [0, 2π)：u = 0（一條經線）與 v = 0（最內圈的緯線）是楔和 S¹∨S¹，送到正方形的邊 x = ±1、y = ±1。"""
    return (u % TAU) / PI - 1.0, (v % TAU) / PI - 1.0


def torus_to_sphere(u: float, v: float) -> np.ndarray:
    return sq_to_sphere(*torus_uv_to_square(u, v))


def injectivity_gap(f, N: int = 24) -> float:
    pts = [np.asarray(f(x, y), float) for x in np.linspace(-1, 1, N + 2)[1:-1] for y in np.linspace(-1, 1, N + 2)[1:-1]]
    P = np.array(pts)
    D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
    np.fill_diagonal(D, np.inf)
    return float(D.min())


def collapse_point(x: float, y: float, t: float, bx: float = 0.0, by: float = 0.0, width: float = 1.6) -> np.ndarray:
    """I×I 的點在「壓掉 X∨Y」動畫的時刻 t ∈ [0, 1] 的位置（平面座標，正方形是 [0,1]²）。
    每個象限（以基點 (bx, by) 為角）各自處理：局部座標 a, b ∈ [0, 1]（到兩條線的距離除以象限的寬、高），
    d = min(a, b)（到 X∨Y 的「距離」），s = a − b；t = 1 時送到以基點為尖端、沿象限對角線伸出的花瓣：
    對角方向走 √2·d·(象限大小)、橫向走 width·s·d/√2·(象限大小)。d = 0（X∨Y 上）全部送到基點。"""
    sx, sy = (1.0 if x >= bx else -1.0), (1.0 if y >= by else -1.0)
    W = (1.0 - bx) if sx > 0 else bx
    H = (1.0 - by) if sy > 0 else by
    if W <= 0 or H <= 0:
        return np.array([x, y])
    a, b = abs(x - bx) / W, abs(y - by) / H
    d, s = min(a, b), a - b
    size = math.sqrt(W * H)
    w = np.array([sx, sy]) / math.sqrt(2)
    n = np.array([sx, -sy]) / math.sqrt(2)
    petal = np.array([bx, by]) + size * (math.sqrt(2) * d * w + width * s * d / math.sqrt(2) * n)
    return (1 - t) * np.array([x, y]) + t * petal


def collapse_components(bx: float, by: float, N: int = 60) -> int:
    """I×I（[0,1]²）的格點，去掉 x = bx 或 y = by 那兩條線（壓成基點的 X∨Y），數剩下的連通塊。"""
    xs = (np.arange(N) + 0.5) / N
    alive = np.array([[not (abs(x - bx) < 0.5 / N or abs(y - by) < 0.5 / N) for y in xs] for x in xs])
    seen = np.zeros_like(alive)
    comps = 0
    for i in range(N):
        for j in range(N):
            if alive[i, j] and not seen[i, j]:
                comps += 1
                stack = [(i, j)]
                seen[i, j] = True
                while stack:
                    a, b = stack.pop()
                    for c, d in ((a + 1, b), (a - 1, b), (a, b + 1), (a, b - 1)):
                        if 0 <= c < N and 0 <= d < N and alive[c, d] and not seen[c, d]:
                            seen[c, d] = True
                            stack.append((c, d))
    return comps


# ---------------------------------------------------------------------------
# 三、胞腔
# ---------------------------------------------------------------------------
def smash_cells(X, Y):
    return X.smash(Y)


def reduced_chi(X) -> int:
    return X.chi - 1


def sphere_smash(m: int, n: int):
    return AC.sphere(m).smash(AC.sphere(n))


# ---------------------------------------------------------------------------
# 四、同調
# ---------------------------------------------------------------------------
def smash_chain(C, D):
    T = C.tensor(D)
    top = C.top + D.top
    sub = {}
    for n in range(top + 1):
        basis = [(p, i, n - p, j) for p in range(n + 1) for i in range(C.dim(p)) for j in range(D.dim(n - p))]
        sub[n] = [k for k, (p, i, q, j) in enumerate(basis) if (p == 0 and i == 0) or (q == 0 and j == 0)]
    return T.relative(sub)


def smash_groups(C, D) -> list:
    return smash_chain(C, D).groups()


def _tensor_groups(G, H) -> tuple:
    """(r1, t1) ⊗ (r2, t2) 與 Tor：回傳 (rank, 撓係數的排序 tuple)。"""
    r1, t1 = G
    r2, t2 = H
    rank = r1 * r2
    tor = [a for a in t1 for _ in range(r2)] + [b for b in t2 for _ in range(r1)] + [gcd(a, b) for a in t1 for b in t2]
    return rank, tuple(sorted(x for x in tor if x > 1))


def _tor_groups(G, H) -> tuple:
    return 0, tuple(sorted(g for g in (gcd(a, b) for a in G[1] for b in H[1]) if g > 1))


def _add(G, H) -> tuple:
    return G[0] + H[0], tuple(sorted(G[1] + H[1]))


def reduced_kunneth(C, D) -> list:
    """約化 Künneth：H̃_n(X∧Y) = ⊕_{p+q=n} H̃_p⊗H̃_q ⊕ ⊕_{p+q=n−1} Tor(H̃_p, H̃_q)。"""
    A, B = C.reduced_groups(), D.reduced_groups()
    top = C.top + D.top
    out = []
    for n in range(top + 1):
        g = (0, ())
        for p in range(len(A)):
            q = n - p
            if 0 <= q < len(B):
                g = _add(g, _tensor_groups(A[p], B[q]))
            q = n - 1 - p
            if 0 <= q < len(B):
                g = _add(g, _tor_groups(A[p], B[q]))
        out.append(g)
    return out


def _norm(groups) -> list:
    return [(r, tuple(sorted(t for t in tor if t > 1))) for r, tor in groups]


# ---------------------------------------------------------------------------
def check():
    # 一、有限集合
    for nx in range(1, 6):
        for ny in range(1, 6):
            S = smash_set(nx, ny)
            assert len(S) == smash_size(nx, ny) == product_size(nx, ny) - wedge_size(nx, ny) + 1
            assert len({smash_class(x, y) for x in range(nx) for y in range(ny)}) == len(S)
            sw = swap_map(nx, ny)
            assert sorted(map(str, sw.values())) == sorted(map(str, smash_set(ny, nx)))
            for nz in range(1, 4):
                a = assoc_map(nx, ny, nz)
                assert len(a) == len(set(a.values())) == smash_size(smash_size(nx, ny), nz) == smash_size(nx, smash_size(ny, nz))
        u = unit_map(nx)
        assert sorted(u.values()) == list(range(nx))
    assert smash_size(4, 3) == 7 and wedge_size(4, 3) == 6 and product_size(4, 3) == 12
    for nx, na, ny in [(2, 2, 3), (3, 2, 2), (3, 3, 2), (2, 3, 3), (3, 2, 3)]:
        L, R, F = adjunction_counts(nx, na, ny)
        assert L == R == F
        for f in smash_maps(nx, na, ny):
            g = curry(f, nx, na, ny)
            assert g[0] == (0,) * na and all(gx[0] == 0 for gx in g) and uncurry(g, nx, na) == f
    assert adjunction_counts(3, 3, 2) == (16, 16, 16)
    assert flat_domain_smash(2, 2) == 5 and (2 + 1) * (2 + 1) == 9
    # 二、幾何
    assert np.allclose(sq_to_sphere(0, 0), (0, 0, 1))
    for t in np.linspace(-1, 1, 9):
        for p in ((1, t), (-1, t), (t, 1), (t, -1)):
            assert np.allclose(sq_to_sphere(*p), (0, 0, -1))
    assert abs(np.linalg.norm(sq_to_sphere(0.3, -0.7)) - 1) < 1e-12
    assert injectivity_gap(sq_to_sphere, 20) > 1e-3
    for u in np.linspace(0, TAU, 7, endpoint=False):
        assert np.allclose(torus_to_sphere(u, 0.0), (0, 0, -1)) and np.allclose(torus_to_sphere(0.0, u), (0, 0, -1))
    assert np.allclose(torus_to_sphere(PI, PI), (0, 0, 1))
    assert [collapse_components(0, 0), collapse_components(0, 0.5), collapse_components(0.5, 0.5)] == [1, 2, 4]
    for bx, by in ((0, 0), (0, 0.5), (0.5, 0.5)):
        for t in np.linspace(0, 1, 5):
            assert np.allclose(collapse_point(bx, 0.3, t, bx, by), collapse_point(bx, 0.3, 0, bx, by)) or t > 0
        for v in np.linspace(0, 1, 7):
            assert np.allclose(collapse_point(bx, v, 1, bx, by), (bx, by)) and np.allclose(collapse_point(v, by, 1, bx, by), (bx, by))
        assert injectivity_gap(lambda x, y: collapse_point((x + 1) / 2, (y + 1) / 2, 1, bx, by), 16) > 1e-4
        assert np.allclose(collapse_point(0.37, 0.81, 0, bx, by), (0.37, 0.81))
    # 三、胞腔
    for m in range(0, 5):
        for n in range(0, 5):
            if m + n > 0:
                assert sphere_smash(m, n) == AC.sphere(m + n)
    for X in (AC.sphere(1), AC.rp(2), AC.surface(1), AC.cp(2), AC.sphere(0)):
        assert X.reduced_suspension() == X.smash(AC.sphere(1))
        assert X.smash(AC.sphere(0)) == X
        for Y in (AC.sphere(2), AC.rp(3), AC.surface(2)):
            assert reduced_chi(X.smash(Y)) == reduced_chi(X) * reduced_chi(Y)
            assert X.smash(Y) == Y.smash(X)
    T = AC.surface(1)
    assert T.c == (1, 2, 1) and T.quotient(AC.sphere(1).wedge(AC.sphere(1))) == AC.sphere(2)
    # 四、同調
    S = AH.cw_sphere
    assert _norm(smash_groups(S(1), S(1))) == _norm(S(2).reduced_groups())
    assert _norm(smash_groups(S(2), S(3))) == _norm(S(5).reduced_groups())
    rp = AH.cw_rp(2)
    g = _norm(smash_groups(rp, rp))
    assert g == [(0, ()), (0, ()), (0, (2,)), (0, (2,)), (0, ())]
    for C in (S(1), S(2), rp, AH.cw_surface(1), AH.cw_rp(3), AH.cw_moore(3, 1)):
        for D in (S(1), rp, AH.cw_moore(2, 2), AH.cw_surface(1)):
            got = _norm(smash_groups(C, D))
            want = _norm(reduced_kunneth(C, D))
            assert got == want, (C, D, got, want)
    T2 = AH.cw_surface(1)
    assert _norm(T2.relative({0: [0], 1: [0, 1]}).groups()) == [(0, ()), (0, ()), (1, ())]
    sigT = _norm(smash_groups(T2, S(1)))
    assert sigT == [(0, ()), (0, ()), (2, ()), (1, ())]
    return True


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("smash：有基點的有限集合（大小、交換、結合、單位、伴隨）、I²/∂I² → S²、基點的影響、胞腔、Künneth 全部驗證通過")
