# 由 combkit/tools/sync_from_sjt_perm.py 從 sjt_perm 專案的 codes/utils/heap_perm.py 複製；請改 sjt_perm 那份再同步。
"""
heap_perm.py —— Heap 演算法（1963）的數學（純 Python，不 import manim；記作 HP）

（相對路徑以 manim\\projects\\sjt_perm\\codes\\ 為基準。）來源：維基〈Heap's algorithm〉（ref\\wiki2\\Heap's_algorithm\\）。
和 SageMath 的對照：codes\\sage_check\\heap_perm_sage.py → heap_perm_sage.json。
    python utils/heap_perm.py      自我測試 check()，最後印出「heap_perm：…全部驗證通過」

產生排列（位置 0 起算；排列是值的 tuple）
    heap_recursive(n)        維基的第一個遞迴版：先遞迴一次，再 k−1 次「交換＋遞迴」（k 偶：交換 A[i]、A[k−1]；k 奇：A[0]、A[k−1]）
    heap_iterative(n)        維基的非遞迴版（c 陣列＝堆疊狀態）；= SJ.heap(n)
    heap_swaps(n)            每一步交換的兩個位置 (i, j)，i < j（n! − 1 步）；nonadjacent_swaps(n)：不相鄰的有幾步
    is_prefix(n)             n 個物件的序列是 n+1 個物件的序列的開頭（後面的數不動）
「證明用」的版本（迴圈 k 次、每次遞迴後都交換）
    heap_loopk(A, k, log)    回傳 (輸出的排列, 最後的 A, 交換次數（不算原地不動的交換）)；log 收集最上層每一圈的
                             「遞迴後」與「交換後」兩個狀態（維基 n = 4、5 的兩張表）
    final_state(n)           n 奇：A 不變；n 偶：A 向右轉一格（最後一個移到最前）
    loopk_swaps(n)           維基「常見的錯誤」表的 swaps 欄：S(k) = k·S(k−1) + (k−1 若 k 偶，否則 k)
    WIKI_EXTRA               維基表格：n = 1..9 的 (n! − 1, swaps, additional)
其他
    parity_alternates(seq)   每一步一次交換 → 奇偶交替
    wheel_rows(n)            輪狀圖用：第 t 個排列
check()
"""
from __future__ import annotations

import json
import sys
from math import factorial
from pathlib import Path

from combkit import sjt as SJ  # noqa: E402

SAGE_JSON = Path(__file__).resolve().parent / "data" / "heap_perm_sage.json"
WIKI_EXTRA = {1: (0, 0, 0), 2: (1, 1, 0), 3: (5, 6, 1), 4: (23, 27, 4), 5: (119, 140, 21), 6: (719, 845, 126),
              7: (5039, 5922, 883), 8: (40319, 47383, 7064), 9: (362879, 426456, 63577)}
WIKI_N4_TRACE = [(1, 2, 3, 4), (1, 2, 3, 4), (4, 2, 3, 1), (4, 2, 3, 1), (4, 1, 3, 2), (4, 1, 3, 2), (4, 1, 2, 3),
                 (4, 1, 2, 3), (4, 1, 2, 3)]
WIKI_N5_TRACE = [(1, 2, 3, 4, 5), (4, 1, 2, 3, 5), (5, 1, 2, 3, 4), (3, 5, 1, 2, 4), (4, 5, 1, 2, 3), (2, 4, 5, 1, 3),
                 (3, 4, 5, 1, 2), (1, 3, 4, 5, 2), (2, 3, 4, 5, 1), (5, 2, 3, 4, 1), (1, 2, 3, 4, 5)]


def heap_recursive(n: int) -> list:
    A = list(range(1, n + 1))
    out = []

    def rec(k):
        if k == 1:
            out.append(tuple(A))
            return
        rec(k - 1)
        for i in range(k - 1):
            if k % 2 == 0:
                A[i], A[k - 1] = A[k - 1], A[i]
            else:
                A[0], A[k - 1] = A[k - 1], A[0]
            rec(k - 1)

    rec(n)
    return out


def heap_iterative(n: int) -> list:
    A = list(range(1, n + 1))
    c = [0] * n
    out = [tuple(A)]
    i = 1
    while i < n:
        if c[i] < i:
            if i % 2 == 0:
                A[0], A[i] = A[i], A[0]
            else:
                A[c[i]], A[i] = A[i], A[c[i]]
            out.append(tuple(A))
            c[i] += 1
            i = 1
        else:
            c[i] = 0
            i += 1
    return out


def heap_swaps(n: int) -> list:
    seq = heap_recursive(n)
    out = []
    for p, q in zip(seq, seq[1:]):
        d = [i for i in range(n) if p[i] != q[i]]
        assert len(d) == 2
        out.append(tuple(d))
    return out


def nonadjacent_swaps(n: int) -> int:
    return sum(1 for i, j in heap_swaps(n) if j - i > 1)


def is_prefix(n: int) -> bool:
    a = heap_recursive(n)
    b = heap_recursive(n + 1)[: len(a)]
    return b == [p + (n + 1,) for p in a]


def heap_loopk(A: list, k: int, log=None) -> tuple:
    outs = []
    swaps = [0]

    def rec(k, top=False):
        if k == 1:
            outs.append(tuple(A))
            return
        for i in range(k):
            rec(k - 1)
            if top and log is not None:
                log.append(tuple(A))
            a, b = (i, k - 1) if k % 2 == 0 else (0, k - 1)
            if a != b:
                A[a], A[b] = A[b], A[a]
                swaps[0] += 1
            if top and log is not None:
                log.append(tuple(A))

    rec(k, top=True)
    return outs, tuple(A), swaps[0]


def final_state(n: int) -> tuple:
    return heap_loopk(list(range(1, n + 1)), n)[1]


def loopk_swaps(n: int) -> int:
    s = 0
    for k in range(2, n + 1):
        s = k * s + (k - 1 if k % 2 == 0 else k)
    return s


def parity_alternates(seq) -> bool:
    return all(SJ.parity(p) == t % 2 for t, p in enumerate(seq))


def wheel_rows(n: int) -> list:
    return heap_recursive(n)


def _sage() -> dict:
    return json.loads(SAGE_JSON.read_text(encoding="utf-8")) if SAGE_JSON.exists() else {}


def check():
    for n in range(1, 8):
        r, it = heap_recursive(n), heap_iterative(n)
        assert r == it == SJ.heap(n) and len(set(r)) == factorial(n) == len(r)
        assert parity_alternates(r)
        if n <= 6:
            assert is_prefix(n)
        outs, fin, sw = heap_loopk(list(range(1, n + 1)), n)
        assert len(outs) == factorial(n) and len(set(outs)) == factorial(n)
        base = tuple(range(1, n + 1))
        assert fin == (base if n % 2 == 1 else base[-1:] + base[:-1])
        assert sw == loopk_swaps(n)
    for n, (a, b, c) in WIKI_EXTRA.items():
        assert a == factorial(n) - 1 and b == loopk_swaps(n) and c == b - a
    assert heap_recursive(3) == [(1, 2, 3), (2, 1, 3), (3, 1, 2), (1, 3, 2), (2, 3, 1), (3, 2, 1)]
    assert heap_recursive(4)[:6] == heap_recursive(3)[:0] + [p + (4,) for p in heap_recursive(3)]
    assert [nonadjacent_swaps(n) for n in range(2, 7)] == [0, 2, 10, 54, 328]
    for n, trace in ((4, WIKI_N4_TRACE), (5, WIKI_N5_TRACE)):
        log = []
        heap_loopk(list(range(1, n + 1)), n, log)
        assert [tuple(range(1, n + 1))] + log == trace
    s = _sage()
    if s:
        for n in range(1, 7):
            seq = heap_recursive(n)
            assert s["is_all_perms"][str(n)] is True
            assert s["signs"][str(n)] == [1 - 2 * SJ.parity(p) for p in seq]
            assert s["transposition_count"][str(n)] == len(heap_swaps(n))
        assert s["factorial_minus1"] == [factorial(n) - 1 for n in range(1, 10)]
    return bool(s)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sage = check()
    print("heap_perm：遞迴＝非遞迴、前綴、奇偶交替、證明版（奇不變、偶右轉）、錯誤版的交換數表全部驗證通過"
          + ("（已和 Sage 對照）" if sage else "（Sage 未對照）"))
