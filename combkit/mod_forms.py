"""
mod_forms.py —— 模形式的色相圖（modart）的數學：Eisenstein 級數 E_k、判別式 Δ、j 不變量、模 λ 函數的 q 展開與求值，
Ramanujan 的 τ(n)、分割數 p(n)、虛二次點（CM 點）的 j 值、E_k 在基本區域裡的零點。

求值：上半平面的點 τ 先化到基本區域 F（|Re τ| ≤ ½、|τ| ≥ 1），記下 γ = (a b; c d) 使 τ' = γτ；
在 F 裡 |q| = |e^{2πiτ'}| ≤ e^{−π√3} ≈ 0.0043，q 展開取 20 項就到機器精度；再用 f(τ) = f(τ') (cτ + d)^{−k}。
λ 是 Γ(2) 的函數：化約的每一步 τ ↦ τ − n、τ ↦ −1/τ 對 λ 分別是 x ↦ x/(x − 1)（n 為奇數時）與 x ↦ 1 − x，一併追蹤。

    sigma(k, n)                     Σ_{d|n} d^k
    eisenstein(k, N)                E_k 的 q 展開（常數項 1）
    delta(N)                        Δ = q ∏ (1 − qⁿ)^24 的係數 τ(1…N)（整數；用 Jacobi 的 ∏(1 − qⁿ)³ 再三次平方）
    j_coeffs(N)                     j = q⁻¹ + 744 + 196884 q + …：回傳 dict {次方: 係數}（次方從 −1）
    partitions(N)                   p(0…N)（五邊形數遞迴）
    reduce(tau)                     向量化的化約：(τ', (a, b, c, d), λ 的 Möbius 矩陣)
    evaluate(name, tau)             E4、E6、E8…、Δ、j、λ 在任意 τ 的值（name ∈ {"E4", …, "Delta", "j", "lambda"}）
    invariant(name, tau)            |f(τ)| y^{k/2}（Γ 不變的大小）
    domain_rgb(F, cols, …)          相位色相 + log|F| 的明暗帶
    cm_points()                     類數 1 的九個虛二次域的 τ = (−b + √−d)/2 與它們的 j（整數）
    check()                         所有核對（含讀 data/mod_forms_sage.json，SageMath 10.9 算的）
"""
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

# ---------------------------------------------------------------- 參數（modart 的 12 張）
NTERMS = 24
TAU_N = 2000
PART_N = 2000
J_N = 60
EK = (4, 6, 8, 10, 12, 14)
CM_D = (3, 4, 7, 8, 11, 19, 43, 67, 163)
CM_J = {3: 0, 4: 1728, 7: -3375, 8: 8000, 11: -32768, 19: -884736, 43: -884736000,
        67: -147197952000, 163: -262537412640768000}


# ================================================================ q 展開
def sigma(k, n):
    return sum(d ** k for d in range(1, n + 1) if n % d == 0)


@lru_cache(maxsize=None)
def eisenstein(k, N=NTERMS):
    from fractions import Fraction
    B = {4: Fraction(-1, 30), 6: Fraction(1, 42), 8: Fraction(-1, 30), 10: Fraction(5, 66), 12: Fraction(-691, 2730),
         14: Fraction(7, 6)}[k]
    c = -2 * k / B                                      # E_k = 1 − (2k/B_k) Σ σ_{k−1}(n) qⁿ
    out = [Fraction(1)] + [c * sigma(k - 1, n) for n in range(1, N + 1)]
    return tuple(int(x) if x.denominator == 1 else x for x in out)        # E12 的係數有分母 691


def _mul(a, b, N):
    out = [0] * (N + 1)
    for i, x in enumerate(a[:N + 1]):
        if x:
            for j, y in enumerate(b[:N + 1 - i]):
                out[i + j] += x * y
    return out


@lru_cache(maxsize=None)
def delta(N=TAU_N):
    """τ(n), n = 1…N：Δ = q · (∏(1 − qⁿ)³)^8，∏(1 − qⁿ)³ = Σ (−1)^k (2k + 1) q^{k(k+1)/2}（Jacobi）。"""
    P = [0] * N
    k = 0
    while k * (k + 1) // 2 < N:
        P[k * (k + 1) // 2] += (-1) ** k * (2 * k + 1)
        k += 1
    M = N - 1
    P2 = _mul(P, P, M)
    P4 = _mul(P2, P2, M)
    P8 = _mul(P4, P4, M)
    return (0,) + tuple(P8[:N])                         # 索引 n → τ(n)


@lru_cache(maxsize=None)
def j_coeffs(N=J_N):
    """j = E4³/Δ。Δ = q·D(q)，D = Σ τ(n+1) qⁿ；j = q⁻¹ E4³/D。"""
    E4 = list(eisenstein(4, N + 2))
    E43 = _mul(_mul(E4, E4, N + 1), E4, N + 1)
    t = delta(N + 2)
    D = [t[n + 1] for n in range(N + 2)]
    inv = [0] * (N + 2)                                 # 1/D（D 的常數項 1）
    inv[0] = 1
    for n in range(1, N + 2):
        inv[n] = -sum(D[k] * inv[n - k] for k in range(1, n + 1))
    Q = _mul(E43, inv, N + 1)
    return {n - 1: Q[n] for n in range(N + 2)}


@lru_cache(maxsize=None)
def partitions(N=PART_N):
    p = [1] + [0] * N
    for n in range(1, N + 1):
        s, k = 0, 1
        while True:
            g1 = k * (3 * k - 1) // 2
            if g1 > n:
                break
            sg = 1 if k % 2 else -1
            s += sg * p[n - g1]
            g2 = k * (3 * k + 1) // 2
            if g2 <= n:
                s += sg * p[n - g2]
            k += 1
        p[n] = s
    return tuple(p)


# ================================================================ 化約與求值
def reduce(tau, maxit=400):
    z = np.array(tau, complex)
    a = np.ones(z.shape)
    b = np.zeros(z.shape)
    c = np.zeros(z.shape)
    d = np.ones(z.shape)
    L = np.zeros(z.shape + (2, 2))                       # λ(原點) = M(λ(化後))，M 是 Möbius 矩陣
    L[..., 0, 0] = 1
    L[..., 1, 1] = 1
    A = np.array([[1.0, 0.0], [1.0, -1.0]])              # x ↦ x/(x − 1)
    Bm = np.array([[-1.0, 1.0], [0.0, 1.0]])             # x ↦ 1 − x
    for _ in range(maxit):
        n = np.floor(z.real + 0.5)
        z = z - n
        a, b = a - n * c, b - n * d
        odd = (np.abs(n) % 2) == 1
        L = np.where(odd[..., None, None], L @ A, L)
        small = np.abs(z) < 1 - 1e-13
        if not small.any():
            break
        z = np.where(small, -1 / z, z)
        a, b, c, d = np.where(small, -c, a), np.where(small, -d, b), np.where(small, a, c), np.where(small, b, d)
        L = np.where(small[..., None, None], L @ Bm, L)
    return z, (a, b, c, d), L


def _series(coeffs, q, shift=0):
    """Σ coeffs[n] q^{n+shift}（Horner）。"""
    s = np.zeros_like(q)
    for cf in reversed(coeffs):
        s = s * q + cf
    return s * q ** shift if shift else s


def _theta(qn):
    """θ₂、θ₃（nome q = e^{iπτ}）。"""
    t2 = np.zeros_like(qn)
    t3 = np.ones_like(qn)
    for m in range(0, 12):
        t2 = t2 + 2 * qn ** ((m + 0.5) ** 2)
        if m:
            t3 = t3 + 2 * qn ** (m * m)
    return t2, t3


def _raw(name, tp):
    q = np.exp(2j * np.pi * tp)
    if name == "Delta":
        t = delta(NTERMS + 1)
        return q * _series([float(t[n + 1]) for n in range(NTERMS)], q)
    if name == "j":
        J = j_coeffs(NTERMS)
        return _series([float(J[n - 1]) for n in range(NTERMS + 1)], q, -1)
    if name == "lambda":
        qn = np.exp(1j * np.pi * tp)
        t2, t3 = _theta(qn)
        return (t2 / t3) ** 4
    k = int(name[1:])
    return _series([float(x) for x in eisenstein(k, NTERMS)], q)


def weight(name):
    return {"Delta": 12, "j": 0, "lambda": 0}.get(name, int(name[1:]) if name.startswith("E") else 0)


def evaluate(name, tau):
    tp, (a, b, c, d), L = reduce(tau)
    f = _raw(name, tp)
    if name == "lambda":
        num = L[..., 0, 0] * f + L[..., 0, 1]
        den = L[..., 1, 0] * f + L[..., 1, 1]
        return num / den
    k = weight(name)
    tau = np.asarray(tau, complex)
    return f * (c * tau + d) ** (-k) if k else f


def invariant(name, tau):
    tp, _, _ = reduce(tau)
    return np.abs(_raw(name, tp)) * tp.imag ** (weight(name) / 2)


def to_disk(t):
    return (t - 1j) / (t + 1j)


def to_half(w):
    return 1j * (1 + w) / (1 - w)


def domain_rgb(F, cols, nb=12, step=1.0, light=0.35, bg=None, mask=None):
    """相位分 nb 個色相帶（沿 cols 循環），log|F| 每 step 一條明暗交替的帶。"""
    F = np.asarray(F, complex)
    th = (np.angle(F) / (2 * np.pi)) % 1.0
    k = np.floor(th * nb).astype(int) % nb
    C = np.array([cols[i % len(cols)] for i in range(len(cols))], float)
    t = (k / nb) * len(C)
    i = np.floor(t).astype(int) % len(C)
    f = (t - np.floor(t))[..., None]
    base = C[i] * (1 - f) + C[(i + 1) % len(C)] * f
    with np.errstate(divide="ignore", invalid="ignore"):
        lg = np.log(np.abs(F)) / step
    band = (np.floor(np.nan_to_num(lg, nan=0.0, posinf=0.0, neginf=0.0)) % 2 == 0)[..., None]
    out = np.where(band, base, base * (1 - light))
    if mask is not None and bg is not None:
        out[~mask] = bg
    return out


def cm_points():
    out = []
    for d in CM_D:
        tau = complex(-(d % 2) / 2, math.sqrt(d) / 2) if d % 4 == 3 else complex(0, math.sqrt(d / 4))
        if d == 4:
            tau = 1j
        if d == 8:
            tau = complex(0, math.sqrt(2))
        out.append((d, tau, CM_J[d]))
    return out


# ================================================================ 核對
def _sage():
    p = DATA / "mod_forms_sage.json"
    if not p.exists():
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def check():
    import time
    t0 = time.time()
    S = _sage()
    assert S is not None, "data/mod_forms_sage.json missing"
    g = 0
    from fractions import Fraction
    for k, co in S["eisenstein"].items():
        assert [Fraction(x) for x in eisenstein(int(k), len(co) - 1)] == [Fraction(x) for x in co], k
    t = delta(TAU_N)
    assert list(t[1:len(S["tau"]) + 1]) == S["tau"]
    J = j_coeffs(len(S["j"]) - 2)
    assert [J[n] for n in range(-1, len(S["j"]) - 1)] == S["j"]
    assert list(partitions(PART_N)[:len(S["partitions"])]) == S["partitions"]
    g += 1
    # j 的值 = Sage 的 elliptic_j（隨機點，含靠近實軸的）
    tau = np.array([complex(x, y) for x, y in S["ejpts"]])
    v = evaluate("j", tau)
    ref = np.array([complex(a, b) for a, b in S["ejvals"]])
    assert np.allclose(v, ref, rtol=1e-7, atol=1e-6), np.max(np.abs(v - ref) / np.abs(ref))
    # CM 值是整數：j(τ_d)（Sage 的 cm_j_invariants(QQ) 列出同樣的 13 個有理 CM 值）
    for d, tau_, jv in cm_points():
        x = evaluate("j", np.array([tau_]))[0]
        assert abs(x.real - jv) < 1e-6 * max(1, abs(jv)) and abs(x.imag) < 1e-6 * max(1, abs(jv)), (d, x, jv)
    assert set(CM_J.values()) <= set(S["cm_j"])
    g += 1
    # 第二種算法：變換律（f(τ+1) = f(τ)、f(−1/τ) = τ^k f(τ)）、λ 與 j 的關係 j = 256(1 − λ + λ²)³/(λ²(1 − λ)²)、
    # λ 的直接 θ 級數（Im τ 夠大時）
    rng = np.random.default_rng(3)
    z = rng.uniform(-2, 2, 400) + 1j * rng.uniform(0.15, 2.0, 400)
    for nm in ("E4", "E6", "Delta", "j"):
        k = weight(nm)
        f = evaluate(nm, z)
        assert np.allclose(evaluate(nm, z + 1), f, rtol=1e-8)
        assert np.allclose(evaluate(nm, -1 / z), z ** k * f, rtol=1e-7)
    lam = evaluate("lambda", z)
    jj = 256 * (1 - lam + lam ** 2) ** 3 / (lam ** 2 * (1 - lam) ** 2)
    assert np.allclose(jj, evaluate("j", z), rtol=1e-6)
    zz = rng.uniform(-1, 1, 200) + 1j * rng.uniform(0.7, 2.0, 200)
    t2, t3 = _theta(np.exp(1j * np.pi * zz))
    assert np.allclose(evaluate("lambda", zz), (t2 / t3) ** 4, rtol=1e-9)
    # E4³ − E6² = 1728 Δ（q 展開）
    E4, E6 = eisenstein(4, 40), eisenstein(6, 40)
    lhs = [a - b for a, b in zip(_mul(_mul(list(E4), list(E4), 40), list(E4), 40), _mul(list(E6), list(E6), 40))]
    assert lhs == [0] + [1728 * t[n] for n in range(1, 41)]
    g += 1
    print(f"mod_forms.check: {g} groups OK ({time.time() - t0:.1f}s)")
    return True


if __name__ == "__main__":
    check()
