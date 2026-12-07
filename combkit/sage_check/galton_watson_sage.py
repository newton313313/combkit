"""combkit.galton_watson 的 Sage 10.9 對照。在本資料夾（combkit\\sage_check\\）裡執行：
    ..\\..\\..\\..\\sage_check\\sage_run.bat galton_watson_sage.py

和 galton_watson.py 用不同的算法：
    f_n 的係數          QQ[s] 多項式環的合成（galton_watson.py 用自己寫的係數乘法）
    Var Z_n             f_n 的導數：f_n''(1) + f_n'(1) − f_n'(1)²（galton_watson.py 用遞迴解出的公式）
    f(s) = s 的根       多項式的 roots()
    Poisson 的 q        Lambert W：q = −W(−m e^{−m})/m（galton_watson.py 用疊代）
    Poisson(1) 的 f_n(0)  RealField(200) 高精度疊代
    兩個封閉形式         符號合成後化簡，和猜的公式相減是 0
    總後代數            s = h/f(h) 的冪級數反演（Lagrange 反演；galton_watson.py 用 Dwass 公式）
    Borel               樹函數：h = s e^{m(h−1)} 的冪級數反演係數
"""
from sage.all import *
import json
import os

out = {}
R = PolynomialRing(QQ, "s")
s = R.gen()
f = QQ(1) / 4 + s / 4 + s ** 2 / 2

f2 = f(f)
f3 = f(f2)
out["toy_f2"] = [str(c) for c in f2.list()]
out["toy_f3"] = [str(c) for c in f3.list()]
out["toy_f3_0"] = str(f3(0))


def var_of(g):
    d1, d2 = g.derivative()(1), g.derivative(2)(1)
    return d2 + d1 - d1 ** 2


out["toy_var_z2"] = str(var_of(f2))
out["toy_var_z3"] = str(var_of(f3))
out["toy_roots"] = [str(r) for r in sorted(r for r, _ in (f - s).roots())]

# Poisson：q = −W(−m e^{−m})/m
RF = RealField(200)
out["pois_q"] = {}
for m in [QQ(11) / 10, QQ(3) / 2, QQ(8) / 5, QQ(2), QQ(3)]:
    mm = RF(m)
    q = -lambert_w(0, -mm * exp(-mm)) / mm
    out["pois_q"][str(float(m))] = float(q)

out["pois1_fn0"] = {}
x = RF(0)
for n in range(1, 81):
    x = exp(x - 1)
    if n in (10, 20, 40, 80):
        out["pois1_fn0"][str(n)] = float(x)

# 兩個封閉形式
t = var("t")
g = t
ok = True
for n in range(1, 9):
    g = 1 / (2 - g)
    ok = ok and bool((g - (n - (n - 1) * t) / ((n + 1) - n * t)).simplify_full() == 0)
out["geo_fn_ok"] = ok
g = t
ok = True
for n in range(1, 9):
    g = 2 / (3 - g)
    r = (QQ(1) / 2) ** n * (1 - t) / (2 - t)
    ok = ok and bool((g - (1 - r / (1 - r))).simplify_full() == 0)
out["sub_fn_ok"] = ok

# 總後代數：h = s f(h) ⇔ s = h/f(h)，冪級數反演
P = PowerSeriesRing(QQ, "h", default_prec=14)
h = P.gen()


def progeny(coeffs, K=10):
    fh = sum(QQ(c) * h ** k for k, c in enumerate(coeffs))
    inv = (h / fh).reverse()
    return [str(inv[k]) for k in range(1, K + 1)]


out["toy_progeny"] = progeny([QQ(1) / 4, QQ(1) / 4, QQ(1) / 2])
out["sub_progeny"] = progeny([QQ(1) / 2, QQ(1) / 4, QQ(1) / 4])

# Borel：h = s e^{m(h−1)}，m = 4/5。先在 QQ[[h]] 裡反演 s' = h e^{−m h}（s' = s e^{−m}），再乘回 e^{−mk}
m = QQ(4) / 5
PR = PowerSeriesRing(QQ, "h", default_prec=44)
hh = PR.gen()
tree = (hh * exp(-m * hh)).reverse()                 # 係數 (mk)^{k−1}/k!
out["borel_08"] = {}
ok = True
for k in (1, 2, 3, 5, 10, 20, 40):
    val = RF(tree[k]) * exp(-RF(m) * k)
    ok = ok and tree[k] == (m * k) ** (k - 1) / factorial(k)
    out["borel_08"][str(k)] = float(val)
out["borel_series_ok"] = bool(ok)

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "galton_watson_sage.json"), "w", encoding="utf-8") as fh_:
    json.dump(out, fh_, ensure_ascii=False, indent=1, sort_keys=True)
print("galton_watson_sage: wrote", len(out), "items")
