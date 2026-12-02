r"""
soft_photon.py —— 軟光子因子分解恆等式（Peskin–Schroeder §6.5）與它的置換群計數證明
（1.229.0，整理自 math_proj/soft_photon/verify.py；純 Python，Fraction 精確計算）

恆等式    Σ_{σ ∈ S_n} ∏_{k=1}^{n} 1/(a_{σ(1)} + … + a_{σ(k)}) = 1/(a_1 a_2 ⋯ a_n)
    證明一（歸納）：最後一個部分和永遠是 a_1 + … + a_n，按 σ(n) 分組後用歸納假設。
    證明二（積分）：1/a = ∫_0^∞ e^{−a t} dt，n 個獨立積分按時間先後排序，切成 n! 塊，每塊積出一個項。
    證明三（數格子，a_i 為正整數）：N = Σ a_i，S_N 裡循環型 (a_1, …, a_n) 的置換共 N!/∏a_i 個（a_i 相異時）。
        把循環按「最大元素」遞減排好，長度依序是 l_1, …, l_n；這個順序出現的個數 = N!/∏_k R_k，
        R_k = l_k + … + l_n 是**尾端和**（不是前綴和；前綴和給的是倒過來的順序）。對所有順序加總就是恆等式。
    兩邊都是有理函數，對所有正整數成立 ⇒ 對所有使分母不為零的 a_i 成立。

    soft_sum(a)               左邊（a 可以是 int、Fraction 或 float）
    rhs(a)                    1/∏a
    cycle_orders(a)           暴力列舉 S_N：循環型為 a 的置換，按「最大元素遞減」排列後的長度順序 → 計數 dict
    tail_formula(order)       N!/∏ R_k（R_k 尾端和）
    prefix_formula(order)     N!/∏ M_k（M_k 前綴和）——手寫筆記裡的錯誤版本
    integral_check(a, n_mc)   證明二：時間排序的 Monte Carlo（各 a_i 的指數分布，最先發生的順序機率）
    check()                   python -m combkit.soft_photon（不到 1 秒）
"""
import itertools
import math
from fractions import Fraction


def soft_sum(a):
    s = 0
    for p in itertools.permutations(a):
        t, prod = 0, 1
        for x in p:
            t += x; prod *= t
        s += Fraction(1) / prod if isinstance(prod, (int, Fraction)) else 1 / prod
    return s


def rhs(a):
    p = math.prod(a)
    return Fraction(1) / p if isinstance(p, (int, Fraction)) else 1 / p


def _cycles(perm):
    seen, out = set(), []
    for s in range(len(perm)):
        if s in seen:
            continue
        c, x = [], s
        while x not in seen:
            seen.add(x); c.append(x); x = perm[x]
        out.append(c)
    return out


def cycle_orders(a):
    target = sorted(a)
    counts = {}
    for perm in itertools.permutations(range(sum(a))):
        cyc = _cycles(perm)
        if sorted(len(c) for c in cyc) != target:
            continue
        cyc.sort(key=lambda c: -max(c))
        key = tuple(len(c) for c in cyc)
        counts[key] = counts.get(key, 0) + 1
    return counts


def tail_formula(order):
    N = sum(order)
    return Fraction(math.factorial(N), math.prod(sum(order[k:]) for k in range(len(order))))


def prefix_formula(order):
    N = sum(order)
    return Fraction(math.factorial(N), math.prod(sum(order[:k + 1]) for k in range(len(order))))


def integral_check(a, n_mc=200_000, seed=0):
    """t_i ~ Exp(a_i) 獨立：P(t_{σ(n)} < … < t_{σ(1)}) = ∏a · ∏_k 1/(a_{σ(1)}+…+a_{σ(k)})（最後發生的是 σ(1)）。
    回傳 [(σ, 頻率, 理論)]。"""
    import numpy as np
    rng = np.random.default_rng(seed)
    a = np.asarray(a, float)
    T = rng.exponential(1 / a, size=(n_mc, len(a)))
    order = np.argsort(-T, axis=1)                     # 由晚到早：σ(1) 最晚
    out = []
    for p in itertools.permutations(range(len(a))):
        freq = np.mean(np.all(order == p, axis=1))
        th = np.prod(a) / np.prod(np.cumsum(a[list(p)]))
        out.append((p, freq, th))
    return out


def check():
    # [1] 精確有理數
    for a in [(1, 2, 3), (1, 2, 3, 4), (2, 5, 7, 11, 13), (Fraction(1, 3), Fraction(5, 2), 4, 7)]:
        assert soft_sum(a) == rhs(a), a
    print("[1] 精確：(1,2,3)、(1,2,3,4)、(2,5,7,11,13)、(1/3, 5/2, 4, 7) 左右相等")
    # [2] 浮點、負數（分母不為 0 即可）
    import random
    random.seed(0)
    err = 0.0
    for n in (3, 5, 6):
        a = [random.uniform(0.1, 5) for _ in range(n)]
        err = max(err, abs(soft_sum(a) * math.prod(a) - 1))
    neg = (3, -1, Fraction(5, 2), -Fraction(7, 3))
    assert soft_sum(neg) == rhs(neg)
    print(f"[2] 隨機實數 n = 3, 5, 6：相對誤差 {err:.1e}；含負數 (3, −1, 5/2, −7/3) 仍精確相等")
    assert err < 1e-12
    # [3] 數格子：尾端和公式對、前綴和公式給倒過來的順序
    for a in [(1, 2), (1, 2, 3), (1, 3, 4)]:
        cnt = cycle_orders(a)
        N = sum(a)
        assert sum(cnt.values()) == math.factorial(N) // math.prod(a)
        for order, c in cnt.items():
            assert tail_formula(order) == c
            assert prefix_formula(order[::-1]) == c
        print(f"[3] 循環型 {a}（N = {N}）：{len(cnt)} 種順序，計數 {dict(sorted(cnt.items()))} "
              f"= N!/∏(尾端和)，總和 N!/∏a = {sum(cnt.values())}")
    # [4] 積分（時間排序）的 Monte Carlo
    res = integral_check((1.0, 2.0, 3.5), 400_000)
    dev = max(abs(f - t) for _, f, t in res)
    tot = sum(t for _, _, t in res)
    print(f"[4] 時間排序 Monte Carlo（a = 1, 2, 3.5）：6 種順序的機率最大偏差 {dev:.1e}，理論機率和 = {tot:.12f}")
    assert dev < 5e-3 and abs(tot - 1) < 1e-12
    print("soft_photon 全部驗證通過")


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
