"""threshold_sde 的 Sage 10.9 對照。在本資料夾（sage_check\）裡執行：
    ..\..\..\..\sage_check\sage_run.bat threshold_sde_sage.py

和 threshold_sde.py 用不同的算法：
    四段的質量          有理數參數＋RealField(200) 的不完全 Gamma 函數（PARI），再用 numerical_integral（GSL）驗一次
                        （threshold_sde.py：scipy 的 gammainc，以及格點上的梯形積分）
    log κ               有理數參數的 κ 遞迴，RealField(200)
    OU 兩個 σ 的例子    符號積分：A＝4/(3√π)、質量 2/3 與 1/3；兩個門檻的習題同樣用符號積分
    C(30,3)             binomial
    反射原理            erfc，RealField(200)
    平均首達時間        分段解 ODE：(1) 習題的常數係數情形在 QQ 上解 3×3 線性方程組得 5/32；
                        (2) μ＝−x、σ＝1|2：RK4 打靶（threshold_sde.py 用 scale／speed 的積分公式）
    Mehler              符號代入 ∂τψ＝½ψ''−½x²ψ，殘差化簡為 0
    Itô 的例子          desolve：m'＝m/2 → e^{t/2}；m'＝−2m+1 的極限 1/2；E(ΔW)⁴＝3Δ²
"""
from sage.all import *
import json
import os

out = {}
RF = RealField(200)
R_ = [QQ(1), QQ(123) / 100, QQ(145) / 100]
B_ = [(QQ(708) / 1000, -QQ(8) / 10), (QQ(5575) / 10000, -QQ(1) / 2), (QQ(67) / 100, -QQ(1) / 2), (QQ(1248) / 1000, -QQ(8) / 10)]
S_ = [QQ(3) / 10, QQ(2) / 10, QQ(25) / 100, QQ(3) / 10]

# γ＝1/2：π_k ∝ κ_k x^{a_k−1} e^{−λ_k x}
a_ = [2 * b0 / s ** 2 for (b0, b1), s in zip(B_, S_)]
lam_ = [-2 * b1 / s ** 2 for (b0, b1), s in zip(B_, S_)]
out["gamma_params"] = [[float(a), float(l)] for a, l in zip(a_, lam_)]


def Phi(k, x):                                       # (2/σ²)(β0 log x + β1 x)
    return a_[k] * log(RF(x)) - lam_[k] * RF(x)


lk = [RF(0)]
for k in range(3):
    lk.append(lk[-1] + 2 * log(RF(S_[k] / S_[k + 1])) + Phi(k, R_[k]) - Phi(k + 1, R_[k]))
out["log_kappa"] = [float(v) for v in lk[1:]]

edges = [RF(0)] + [RF(v) for v in R_] + [None]
logm = []
for k in range(4):
    a, l = RF(a_[k]), RF(lam_[k])
    up_lo = gamma_inc(a, l * edges[k]) if edges[k] > 0 else gamma(a)            # 上不完全 Γ(a, λ·下界)
    up_hi = gamma_inc(a, l * edges[k + 1]) if edges[k + 1] is not None else RF(0)
    logm.append(lk[k] - a * log(l) + log(RF(up_lo) - RF(up_hi)))
mx = max(logm)
m = [exp(v - mx) for v in logm]
tot = sum(m)
masses = [v / tot for v in m]
out["masses"] = [float(v) for v in masses]

# 第二種算法：直接數值積分
ref = float(mx)
num = []
import math as _math


def _piece(k):
    c0, c1, c2 = float(lk[k]) - ref, float(a_[k]) - 1, float(lam_[k])
    return lambda xv: _math.exp(c0 + c1 * _math.log(xv) - c2 * xv)


for k in range(4):
    lo = float(edges[k]) if k else 1e-9
    hi = float(edges[k + 1]) if k < 3 else 8.0
    num.append(numerical_integral(_piece(k), lo, hi, eps_abs=1e-14, eps_rel=1e-12)[0])
num = [v / sum(num) for v in num]
assert max(abs(u - float(v)) for u, v in zip(num, masses)) < 1e-9, (num, masses)
out["masses_quad_agree"] = True

# OU 兩個 σ
x, t = var("x t")
left = integrate(exp(-x ** 2), x, -oo, 0)
right = integrate(exp(-x ** 2 / 4) / 4, x, 0, oo)
A = 1 / (left + right)
assert bool((A - 4 / (3 * sqrt(pi))).simplify_full() == 0)
out["ou_A"] = float(A)
out["ou_left"] = float(A * left)
assert bool((A * left - QQ(2) / 3).simplify_full() == 0) and bool((A * right - QQ(1) / 3).simplify_full() == 0)

# 兩個門檻的習題：|x|>1 時 σ＝1，|x|≤1 時 σ＝2
outer = 2 * integrate(exp(-x ** 2), x, 1, oo)
mid = integrate(exp(-x ** 2 / 4), x, -1, 1) * exp(-QQ(3) / 4) / 4
A2 = 1 / (outer + mid)
out["two_A"] = float(A2)
out["two_out"] = float(A2 * outer)
out["two_mid"] = float(A2 * mid)

out["comb_30_3"] = int(binomial(30, 3))
out["cross_half"] = float(erfc(RF(1) / 2 / sqrt(RF(2))))

# 平均首達時間：習題（μ＝0；σ＝1｜2，門檻 1/2）
M = matrix(QQ, [[0, 1, 1], [1, -1, 0], [QQ(1) / 2, -QQ(1) / 2, -1]])
rhs = vector(QQ, [QQ(1) / 4, QQ(3) / 4, QQ(1) / 4 - QQ(1) / 16])
c1, c2, c3 = M.solve_right(rhs)
Thalf = -QQ(1) / 4 + c1 / 2
assert (c1, c2, c3) == (QQ(13) / 16, QQ(1) / 16, QQ(3) / 16)
out["mfpt_half_exact"] = str(Thalf)
out["mfpt_half"] = float(Thalf)


# μ＝−x、σ²＝1（x≤0）｜4（x>0），離開 (−1, 1)：RK4 打靶；T 對起始斜率是仿射的，兩次積分就能定出來
def shoot(p, n=20000):
    h = 2.0 / n
    xx, T, dT = -1.0, 0.0, float(p)
    mid_val = None

    def acc(xv, dv, s2):
        return (-1.0 + xv * dv) * 2.0 / s2                  # ½σ²T''−xT'＝−1

    for i in range(n):
        s2 = 1.0 if i < n // 2 else 4.0                     # 門檻剛好在格點上，T 與 T' 直接接過去（都連續）
        k1 = (dT, acc(xx, dT, s2))
        k2 = (dT + h / 2 * k1[1], acc(xx + h / 2, dT + h / 2 * k1[1], s2))
        k3 = (dT + h / 2 * k2[1], acc(xx + h / 2, dT + h / 2 * k2[1], s2))
        k4 = (dT + h * k3[1], acc(xx + h, dT + h * k3[1], s2))
        T += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        dT += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        xx += h
        if i == n // 2 - 1:
            mid_val = T
    return T, mid_val


e0, m0 = shoot(0.0)
e1, m1 = shoot(1.0)
p = -e0 / (e1 - e0)
out["mfpt_ou"] = float(m0 + p * (m1 - m0))

# Mehler
tau = var("tau")
psi = cosh(tau) ** (-QQ(1) / 2) * exp(-x ** 2 * tanh(tau) / 2)
res = (diff(psi, tau) - (diff(psi, x, 2) / 2 - x ** 2 * psi / 2)) / psi
res = res.simplify_full()
if not bool(res == 0):
    res = res._sympy_().rewrite("exp").simplify()
out["mehler_pde_residual"] = str(res)
out["mehler_06_07"] = float(psi.subs(x=QQ(6) / 10, tau=QQ(7) / 10))

# Itô 的例子
mfun = function("m")(t)
sol = desolve(diff(mfun, t) - mfun / 2, mfun, ics=[0, 1])
out["ito_mean_exp_t2"] = float(sol.subs(t=2))
sol2 = desolve(diff(mfun, t) + 2 * mfun - 1, mfun, ics=[0, 0])
out["ou_mean_limit"] = str(limit(sol2, t=oo))
D = var("D", domain="positive")
m4 = integrate(x ** 4 * exp(-x ** 2 / (2 * D)) / sqrt(2 * pi * D), x, -oo, oo)
out["dw4_over_d2"] = str((m4 / D ** 2).canonicalize_radical())
out["kl_example"] = str(QQ(1) / 2 * 1 * QQ(1) / 2 * 5)           # ½·(f*−fθ)²/x²·E X²·T＝½·1·½·5

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "threshold_sde_sage.json"), "w", encoding="utf-8") as fh_:
    json.dump(out, fh_, ensure_ascii=False, indent=1, sort_keys=True)
print("threshold_sde_sage: wrote", len(out), "items")
for k_ in sorted(out):
    print(" ", k_, out[k_])
