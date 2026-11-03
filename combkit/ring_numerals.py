"""
ring_numerals.py —— 同心環數字（ringnum 專案；純 Python，不 import manim）。

一個數字寫成一組同心環：最內環是個位，每多一位就往外加一環，所以位數越多、字形越大。
每環分成 10 格，從正上方順時針塗滿 d 格就代表數字 d；0 就是一格都不塗。最外環一定不是 0。

    digits(n)                   十進位數字，高位在前
    rings(n)                    [(環序 k, 數字 d)]，k = 0 是最內環（個位）
    unrings(R)                  rings 的反函數
    ring_radii(k, u)            第 k 環的內外半徑（u 是一環的寬度單位）
    glyph_radius(n, u)          字形的外半徑
    circle_width(d, u)          onlycircle 版：數字 d 的圓框粗細，(d + 1) 個 THIN
    circle_digit(t, u)          circle_width 的反函數（量到的粗細 → 最接近的數字）
    pi_digits(m)               π 的前 m 位（3, 1, 4, 1, 5, …），Machin 公式的整數運算
    pi_digits_spigot(m)         同上，用 Gibbons 的 spigot 另算一次
    pi_prefixes(t)              3, 31, 314, 3141, …
    fibonacci(t)                0, 1, 1, 2, 3, 5, …
    catalans(t)                 1, 1, 2, 5, 14, 42, …
    fill_rows(terms, u, W, H, gap)   由左到右、由上到下把字形排滿，回傳 (放得下的項數, [(x, y)])
"""
from __future__ import annotations

from combkit.counting import catalan

R0 = 1.6          # 最內環的內半徑（單位 u）；中心留給原點
THICK = 0.78      # 環的厚度（單位 u）；環與環之間空 1 − THICK
THIN = THICK / 10 # onlycircle 版的粗細單位：0 是 1 個 THIN，9 是 10 個，剛好等於 THICK


def digits(n: int) -> list:
    return [int(c) for c in str(n)]


def rings(n: int) -> list:
    return [(k, d) for k, d in enumerate(reversed(digits(n)))]


def unrings(R) -> int:
    return sum(d * 10 ** k for k, d in R)


def ring_radii(k: int, u: float) -> tuple:
    return ((R0 + k) * u, (R0 + k + THICK) * u)


def glyph_radius(n: int, u: float) -> float:
    return ring_radii(len(digits(n)) - 1, u)[1]


def circle_width(d: int, u: float) -> float:
    return (d + 1) * THIN * u


def circle_digit(t: float, u: float) -> int:
    return max(0, min(9, round(t / (THIN * u)) - 1))


def _arctan_inv(x: int, one: int) -> int:
    """arctan(1/x)·one 的整數級數。"""
    total = term = one // x
    x2, k, sign = x * x, 3, -1
    while term:
        term //= x2
        total += sign * (term // k)
        k, sign = k + 2, -sign
    return total


def pi_digits(m: int) -> list:
    one = 10 ** (m + 12)
    p = 4 * (4 * _arctan_inv(5, one) - _arctan_inv(239, one))
    return digits(p // 10 ** 12)[:m]


def pi_digits_spigot(m: int) -> list:
    q, r, t, k, n, l = 1, 0, 1, 1, 3, 3
    out = []
    while len(out) < m:
        if 4 * q + r - t < n * t:
            out.append(n)
            q, r, t, k, n, l = (10 * q, 10 * (r - n * t), t, k, (10 * (3 * q + r)) // t - 10 * n, l)
        else:
            q, r, t, k, n, l = (q * k, (2 * q + r) * l, t * l, k + 1, (q * (7 * k + 2) + r * l) // (t * l), l + 2)
    return out


def pi_prefixes(t: int) -> list:
    D = pi_digits(t)
    return [int("".join(map(str, D[:k]))) for k in range(1, t + 1)]


def fibonacci(t: int) -> list:
    out = [0, 1]
    while len(out) < t:
        out.append(out[-1] + out[-2])
    return out[:t]


def catalans(t: int) -> list:
    return [catalan(k) for k in range(t)]


def fill_rows(terms, u: float, W: float, H: float, gap: float):
    """每列左右撐滿、高度的留白平均分到列與列之間和上下兩端；最後一列也要排滿 W，放不下的項就捨去。框的中心是原點。"""
    rows, cur, used = [], [], 0.0
    for n in terms:
        d = 2 * glyph_radius(n, u)
        if cur and used + gap + d > W:
            rows.append(cur)
            cur, used = [], 0.0
        used += d + (gap if cur else 0.0)
        cur.append(d)
    while rows and sum(max(r) for r in rows) + gap * (len(rows) - 1) > H:
        rows.pop()
    total = sum(max(r) for r in rows)
    vgap = (H - total) / (len(rows) + 1)
    out, y = [], H / 2 - vgap
    for r in rows:
        h = max(r)
        space = (W - sum(r)) / max(1, len(r) - 1)
        x = -W / 2
        for d in r:
            out.append((x + d / 2, y - h / 2))
            x += d + space
        y -= h + vgap
    return len(out), out


def check() -> bool:
    assert digits(129) == [1, 2, 9] and rings(129) == [(0, 9), (1, 2), (2, 1)]
    assert all(unrings(rings(n)) == n for n in list(range(2000)) + [10 ** 20 + 7])
    assert all(rings(n)[-1][1] != 0 for n in range(1, 2000))          # 最外環不是 0
    assert glyph_radius(9, 1) < glyph_radius(10, 1) < glyph_radius(100, 1)
    assert all(circle_digit(circle_width(d, 0.09), 0.09) == d for d in range(10))
    assert abs(circle_width(9, 1) - THICK) < 1e-12 and circle_width(0, 1) > 0     # 0 也看得見，圓的數目才等於位數
    assert pi_digits(40) == pi_digits_spigot(40)
    assert pi_digits(50) == pi_digits_spigot(50) and pi_digits(5) == [3, 1, 4, 1, 5]
    P = pi_prefixes(8)
    assert P == [3, 31, 314, 3141, 31415, 314159, 3141592, 31415926]
    F = fibonacci(90)
    assert F[:8] == [0, 1, 1, 2, 3, 5, 8, 13] and F[89] == 1779979416004714189
    assert all(F[k - 1] * F[k + 1] - F[k] ** 2 == (-1) ** k for k in range(1, 89))      # Cassini
    C = catalans(30)
    assert C[:7] == [1, 1, 2, 5, 14, 42, 132]
    assert all(C[k + 1] == sum(C[i] * C[k - i] for i in range(k + 1)) for k in range(29))  # Segner
    k, pts = fill_rows(F[:60], 0.07, 13.0, 6.5, 0.1)
    assert len(pts) == k
    for n, (x, y) in zip(F, pts):
        r = glyph_radius(n, 0.07)
        assert abs(x) + r <= 6.5 + 1e-9 and abs(y) + r <= 3.25 + 1e-9
    return True


if __name__ == "__main__":
    check()
    print("ring_numerals：環的編解碼、π 兩種算法、Fibonacci、Catalan、排版全部驗證通過")
