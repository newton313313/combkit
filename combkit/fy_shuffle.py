# 由 combkit/tools/sync_from_sjt_perm.py 從 sjt_perm 專案的 codes/utils/fy_shuffle.py 複製；請改 sjt_perm 那份再同步。
"""
fy_shuffle.py —— Fisher–Yates 洗牌、Sattolo、常見的偏差（純 Python，不 import manim；記作 FY）

（相對路徑以 manim\\projects\\sjt_perm\\codes\\ 為基準。）來源：維基〈Fisher–Yates shuffle〉（ref\\wiki2\\Fisher–Yates_shuffle\\）。
和 SageMath 的對照：codes\\sage_check\\fy_shuffle_sage.py → fy_shuffle_sage.json。所有機率都用 Fraction（精確）。
    python utils/fy_shuffle.py      自我測試 check()，最後印出「fy_shuffle：…全部驗證通過」

一、維基的兩個紙筆例子（骰子點數 1 起算）
    original_steps(items, rolls)     Fisher–Yates 1938：每次劃掉第 k 個還沒劃掉的，寫到結果最後；回傳每一步 (範圍, 點數, 劃掉的, 結果)
    durstenfeld_steps(items, rolls)  Durstenfeld 1964：第 j 個和「最後一個還沒選的」交換；回傳每一步 (範圍, 點數, 草稿, 結果)
    WIKI_ORIG_ROLLS = (3, 4, 5, 3, 4, 1, 2) → CEGDHAFB；WIKI_DUR_ROLLS = (6, 2, 6, 1, 3, 3, 1) → GEDCAHBF
二、把所有骰子結果走一遍（精確的分布）
    shuffle_dist(n, variant)         variant = "down"（i 從 n−1 到 1，j ∈ [0, i]）、"up"（i 從 0 到 n−2，j ∈ [i, n−1]）、
                                     "down_rev"、"up_rev"（維基的另外兩種方向）、"sattolo"（j ∈ [0, i−1]）、"naive"（j ∈ [0, n−1]，每個 i）
                                     → {排列: 出現次數}；總次數 = 骰子結果的個數
    is_cycle(p)、cycle_count(p)、fixed_points(p)
    position_matrix(n, variant)      P[元素 a 的原位置][最後的位置]（Fraction）；naive 時維基說「回到原位最不可能、往後一格最可能」
三、亂數的來源
    modulo_counts(source, m)         0..source−1 取 mod m 的次數（100 mod 16：0–3 各 7 次、其他 6 次 → 多 1/6 ≈ 17%）
    reject_expected_tries(source, m) 丟掉不完整的那一段重抽，期望的重抽次數（< 1）
    max_list_len(bits)               2^bits ≥ n! 的最大 n（維基的表）；WIKI_BITS_TABLE；log2_factorial(n)
    pivot_position_dist(n)           用「隨機比較」的快速排序時，第一個基準點最後的位置 ~ Binomial(n−1, 1/2)
    coin_flip_possible(n)            用公平硬幣（有限次）能不能剛好得到 1/n!：只有 n! 是 2 的冪（n ≤ 2）才行
check()
"""
from __future__ import annotations

import json
import sys
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial, lgamma, log, log2
from pathlib import Path

SAGE_JSON = Path(__file__).resolve().parent / "data" / "fy_shuffle_sage.json"
LETTERS = "ABCDEFGH"
WIKI_ORIG_ROLLS = (3, 4, 5, 3, 4, 1, 2)
WIKI_DUR_ROLLS = (6, 2, 6, 1, 3, 3, 1)
WIKI_BITS_TABLE = {0: 1, 1: 2, 3: 3, 5: 4, 7: 5, 10: 6, 13: 7, 16: 8, 22: 10, 24: 10, 32: 12, 48: 16, 64: 20, 128: 34,
                   160: 40, 226: 52, 256: 57, 512: 98, 1024: 170, 1600: 245, 19937: 2080, 44497: 4199}
WIKI_SATTOLO = {"BCDA": ["ABCD", "DABC", "CDAB", "BCDA"], "DABC": ["ABCD", "BCDA", "CDAB", "DABC"],
                "BDAC": ["ABCD", "CADB", "DCBA", "BDAC"], "CADB": ["ABCD", "BDAC", "DCBA", "CADB"],
                "CDBA": ["ABCD", "DCAB", "BADC", "CDBA"], "DCAB": ["ABCD", "CDBA", "BADC", "DCAB"]}


# ---------------------------------------------------------------------------
def original_steps(items, rolls) -> list:
    left, res, out = list(items), [], []
    for k in list(rolls) + [1]:
        rng = len(left)
        x = left.pop(k - 1)
        res.append(x)
        out.append((rng, k, x, "".join(res)))
    return out


def durstenfeld_steps(items, rolls) -> list:
    a, out = list(items), []
    for t, k in enumerate(rolls):
        last = len(a) - 1 - t
        a[k - 1], a[last] = a[last], a[k - 1]
        out.append((last + 1, k, "".join(a[:last]), "".join(a[last:])))
    return out


def _apply(n, variant, js):
    a = list(range(1, n + 1))
    if variant in ("down", "sattolo"):
        for i, j in zip(range(n - 1, 0, -1), js):
            a[i], a[j] = a[j], a[i]
    elif variant == "up":
        for i, j in zip(range(0, n - 1), js):
            a[i], a[j] = a[j], a[i]
    elif variant == "down_rev":                 # i 從 1 到 n−1，j ∈ [0, i]
        for i, j in zip(range(1, n), js):
            a[i], a[j] = a[j], a[i]
    elif variant == "up_rev":                   # i 從 n−2 到 0，j ∈ [i, n−1]
        for i, j in zip(range(n - 2, -1, -1), js):
            a[i], a[j] = a[j], a[i]
    elif variant == "naive":
        for i, j in zip(range(n), js):
            a[i], a[j] = a[j], a[i]
    return tuple(a)


def _ranges(n, variant):
    if variant == "down":
        return [range(0, i + 1) for i in range(n - 1, 0, -1)]
    if variant == "sattolo":
        return [range(0, i) for i in range(n - 1, 0, -1)]
    if variant == "up":
        return [range(i, n) for i in range(0, n - 1)]
    if variant == "down_rev":
        return [range(0, i + 1) for i in range(1, n)]
    if variant == "up_rev":
        return [range(i, n) for i in range(n - 2, -1, -1)]
    if variant == "naive":
        return [range(n)] * n
    raise ValueError(variant)


def shuffle_dist(n: int, variant: str = "down") -> Counter:
    return Counter(_apply(n, variant, js) for js in product(*_ranges(n, variant)))


def cycle_count(p) -> int:
    seen, c = set(), 0
    for s in range(len(p)):
        if s not in seen:
            c += 1
            x = s
            while x not in seen:
                seen.add(x)
                x = p[x] - 1
    return c


def is_cycle(p) -> bool:
    return cycle_count(p) == 1


def fixed_points(p) -> int:
    return sum(1 for i, v in enumerate(p) if v == i + 1)


def position_matrix(n: int, variant: str = "naive") -> list:
    """P[a][b]：原本在位置 a 的元素（值 a+1）最後落在位置 b 的機率。"""
    d = shuffle_dist(n, variant)
    tot = sum(d.values())
    M = [[Fraction(0)] * n for _ in range(n)]
    for p, c in d.items():
        for b, v in enumerate(p):
            M[v - 1][b] += Fraction(c, tot)
    return M


def sattolo_chain(cyc: str) -> list:
    """維基表格的鏈：ABCD 反覆套用「cyc 的反排列」，第 3 步得到 cyc、第 4 步回到 ABCD。"""
    perm = [ord(c) - 65 for c in cyc]               # cyc 的第 i 個字母 = 原本第 perm[i] 個
    inv = [perm.index(i) for i in range(len(perm))]
    s, out = "ABCD", ["ABCD"]
    for _ in range(3):
        s = "".join(s[inv[i]] for i in range(len(s)))
        out.append(s)
    return out


# ---------------------------------------------------------------------------
def modulo_counts(source: int, m: int) -> list:
    return [sum(1 for x in range(source) if x % m == r) for r in range(m)]


def reject_expected_tries(source: int, m: int) -> Fraction:
    keep = (source // m) * m
    p = Fraction(keep, source)
    return (1 - p) / p


def log2_factorial(n: int) -> float:
    return lgamma(n + 1) / log(2)


def max_list_len(bits: int) -> int:
    n = 1
    while factorial(n + 1) <= 2 ** bits:
        n += 1
    return n


def pivot_position_dist(n: int) -> list:
    return [Fraction(comb(n - 1, k), 2 ** (n - 1)) for k in range(n)]


def coin_flip_possible(n: int) -> bool:
    f = factorial(n)
    return f & (f - 1) == 0


# ---------------------------------------------------------------------------
def _sage() -> dict:
    return json.loads(SAGE_JSON.read_text(encoding="utf-8")) if SAGE_JSON.exists() else {}


def check():
    o = original_steps(LETTERS, WIKI_ORIG_ROLLS)
    assert [s[2] for s in o] == list("CEGDHAFB") and o[-1][3] == "CEGDHAFB" and [s[0] for s in o] == list(range(8, 0, -1))
    d = durstenfeld_steps(LETTERS, WIKI_DUR_ROLLS)
    assert [(s[2], s[3]) for s in d] == [("ABCDEHG", "F"), ("AGCDEH", "BF"), ("AGCDE", "HBF"), ("EGCD", "AHBF"),
                                        ("EGD", "CAHBF"), ("EG", "DCAHBF"), ("G", "EDCAHBF")]
    assert d[-1][2] + d[-1][3] == "GEDCAHBF"
    for n in range(1, 7):
        for v in ("down", "up", "down_rev", "up_rev"):
            dist = shuffle_dist(n, v)
            assert len(dist) == factorial(n) and set(dist.values()) == {1}
        if n >= 2:
            sat = shuffle_dist(n, "sattolo")
            assert len(sat) == factorial(n - 1) and set(sat.values()) == {1}
            assert all(is_cycle(p) and fixed_points(p) == 0 for p in sat)
        if n >= 3:
            nv = shuffle_dist(n, "naive")
            assert sum(nv.values()) == n ** n and len(set(nv.values())) > 1 and n ** n % factorial(n) != 0
    nv3 = shuffle_dist(3, "naive")
    assert {p for p, c in nv3.items() if c == 4} == {(1, 2, 3), (3, 1, 2), (3, 2, 1)} and sorted(nv3.values()) == [4, 4, 4, 5, 5, 5]
    M = position_matrix(7, "naive")
    for a in range(1, 5):                        # 位置 1–4：回到原位最小、往後一格最大（維基說「大部分」）
        row = M[a]
        assert row[a] == min(row) and row[a - 1] == max(row)
    assert all(x == Fraction(1, 7) for x in M[0])           # 第一個元素：完全均勻
    assert M[5].index(min(M[5])) == 0 and M[5][4] == max(M[5])   # 位置 5、6：最小的是跑到最前面
    assert M[6].index(min(M[6])) == 0 and M[6][5] == max(M[6])
    assert all(sum(r) == 1 for r in M)
    for cyc, chain in WIKI_SATTOLO.items():
        assert sattolo_chain(cyc) == chain
    assert modulo_counts(100, 16) == [7] * 4 + [6] * 12 and Fraction(7, 6) - 1 == Fraction(1, 6)
    assert reject_expected_tries(100, 16) == Fraction(1, 24) < 1
    for bits, n in WIKI_BITS_TABLE.items():
        assert max_list_len(bits) == n, (bits, n, max_list_len(bits))
    assert abs(log2_factorial(52) - 225.58) < 0.01 and max_list_len(225) == 51 and max_list_len(226) == 52
    assert pivot_position_dist(7) == [Fraction(c, 64) for c in (1, 6, 15, 20, 15, 6, 1)]
    assert [coin_flip_possible(n) for n in range(1, 6)] == [True, True, False, False, False]
    s = _sage()
    if s:
        assert s["n_cycles"] == [factorial(n - 1) for n in range(2, 8)]
        for n in range(2, 7):
            assert s["sattolo_is_cycles"][str(n)] is True
            if n <= 5:
                assert s["naive_counts"][str(n)] == sorted(shuffle_dist(n, "naive").values())
        assert s["log2_52fact"].startswith("225.58")
        assert s["bits_table"] == {str(b): n for b, n in WIKI_BITS_TABLE.items()}
        assert s["derangements"] == [sum(1 for p in shuffle_dist(n, "down") if fixed_points(p) == 0) for n in range(1, 7)]
    return bool(s)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("fy_shuffle：紙筆兩例、四種方向都均勻、Sattolo＝n 循環、naive 的偏差、mod 偏差、PRNG 位元表、硬幣不可能全部驗證通過"
          + ("（已和 Sage 對照）" if sage else "（Sage 未對照）"))
