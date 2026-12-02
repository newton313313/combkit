"""combkit.lattice_levy 的 Sage 10.9 對照（複製自 walk017 LecNew analog_rw2）。在本資料夾（combkit\\sage_check\\）裡執行：
    ..\\..\\..\\..\\sage_check\\sage_run.bat lattice_levy_sage.py

和 lattice_levy.py 用不同的算法：
    c_α：閉式  π/(2ζ(1+α)Γ(1+α)sin(πα/2))，再用 numerical_integral 驗 ∫(1−cos u)/u^{1+α} du
    φ_α(k)：PARI 的 Hurwitz ζ（Hurwitz 公式），lattice_levy.py 用的是 k 的冪級數
    u_t：numerical_integral（GSL），lattice_levy.py 用的是自己的 Gauss–Legendre
    α = 1：u_t = ∫_0^1 (1 − 3x + 3x²/2)^t dx 的精確有理數，更新方程解出 f_t
    回家機率 1 − 1/U(1)：numerical_integral 積 1/(1 − φ)
"""
from sage.all import *
import json
import os

out = {}
ALPHAS = [QQ(1) / 2, QQ(6) / 5, QQ(3) / 2, QQ(4) / 5]


def key(a):
    return str(float(a))


# c_α 與 A_α
out["c_alpha"], out["A_alpha"], out["c_integral_check"] = {}, {}, {}
for a in ALPHAS + [QQ(1)]:
    c = pi / (2 * zeta(1 + a) * gamma(1 + a) * sin(pi * a / 2))
    out["c_alpha"][key(a)] = float(c.n(80))
    out["A_alpha"][key(a)] = float((gamma(1 / a) / (pi * a * c ** (1 / a))).n(80))
    # ∫_0^∞ (1−cos u)/u^{1+α} du 用 mpmath 的 quadosc（振盪積分），和閉式 π/(2Γ(1+α)sin(πα/2)) 比
    import mpmath
    af = float(a)
    I = mpmath.quad(lambda u: (1 - mpmath.cos(u)) / u ** (1 + af), [0, 1]) + 1 / af - mpmath.quadosc(lambda u: mpmath.cos(u) / u ** (1 + af), [1, mpmath.inf], period=2 * mpmath.pi)
    exact = float((pi / (2 * gamma(1 + a) * sin(pi * a / 2))).n())
    out["c_integral_check"][key(a)] = [float(I), exact]


# φ_α(k)：Σ cos(nk)/n^s = (2π)^s [ζ(1−s,x) + ζ(1−s,1−x)] / (4Γ(s)cos(πs/2))，x = k/(2π)
def phi_sage(a, k):
    s = 1 + a
    x = k / (2 * pi)
    zh = pari.zetahurwitz(RealField(100)(1 - s), RealField(100)(x)) + pari.zetahurwitz(RealField(100)(1 - s), RealField(100)(1 - x))
    C = (2 * pi) ** s * RealField(100)(zh) / (4 * gamma(s) * cos(pi * s / 2))
    return RealField(100)(C / zeta(s))


out["phi"] = {}
for a in [QQ(1) / 2, QQ(6) / 5, QQ(3) / 2]:
    out["phi"][key(a)] = {str(float(k)): float(phi_sage(a, k)) for k in [RR(0.1), RR(0.7), RR(2.0), RR(pi)]}

# u_t（數值積分）：k = 0 有 |k|^α 的尖點，分段積
SPLIT = [(0.0, 1e-14)] + [(10.0 ** (-j - 1), 10.0 ** (-j)) for j in range(13, -1, -1)] + [(1.0, float(pi))]
out["u_t"] = {}
for a in [QQ(1) / 2, QQ(6) / 5]:
    d = {}
    for t in [2, 3, 5, 10, 20]:
        d[str(t)] = sum(numerical_integral(lambda k: float(phi_sage(a, k)) ** t, lo, hi, eps_rel=1e-13)[0]
                        for lo, hi in SPLIT) / float(pi)
    out["u_t"][key(a)] = d

# α = 1 的精確值
x = polygen(QQ, "x")
ph = 1 - 3 * x + QQ(3) / 2 * x ** 2
u = [QQ(1)] + [(ph ** t).integral()(1) for t in range(1, 13)]
f = [QQ(0)] * 13
for t in range(1, 13):
    f[t] = u[t] - sum(f[j] * u[t - j] for j in range(1, t))
out["alpha1_u"] = [str(v) for v in u]
out["alpha1_f"] = [str(v) for v in f]
out["u2_alpha1"] = str(zeta(4) / (2 * zeta(2) ** 2))
# 一般 α：u_2 = ζ(2+2α)/(2ζ(1+α)²)
out["u2"] = {key(a): float((zeta(2 + 2 * a) / (2 * zeta(1 + a) ** 2)).n(80)) for a in ALPHAS}

# 回家機率（α < 1）：U(1) = (1/π)∫_0^π dk/(1 − φ)
out["return_prob"] = {}
for a in [QQ(1) / 2, QQ(4) / 5]:
    # 扣掉奇異部分 1/(c k^α)（解析積分 π^{1−α}/(c(1−α))），剩下的在 k = 0 有界
    c = float((pi / (2 * zeta(1 + a) * gamma(1 + a) * sin(pi * a / 2))).n())
    af = float(a)
    reg = sum(numerical_integral(lambda k: 1 / (1 - float(phi_sage(a, k))) - 1 / (c * k ** af), lo, hi, eps_rel=1e-12)[0]
              for lo, hi in SPLIT[1:])
    U1 = (reg + float(pi) ** (1 - af) / (c * (1 - af))) / float(pi)
    out["return_prob"][key(a)] = 1 - 1 / U1

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "lattice_levy_sage.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print("written", json.dumps(out, indent=1))
