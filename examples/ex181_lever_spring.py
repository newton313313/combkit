"""
ex181_lever_spring.py —— combkit.lever_spring：槓桿＋彈簧的精確週期與分岔集合（不需要 ManimGL）。

    左：T/T_lin 對振幅 θ0（H/x = 1, 2, 5）與 H → ∞ 的 (2/π)K(sin²θ0)、小振幅的 1 + θ0²/4；
        assert θ 積分 = genus-2 的 ℓ 積分、轉折點 = ℓ 空間的封閉式
    右：(ℓ0, τg) 平面上平衡點個數的分區與分岔集合（封閉參數式），標出 3 個尖點
輸出 ex181_LeverSpring.png
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ellipk

from combkit.lever_spring import (Lever, bifurcation_set, crit_amplitude, cusps, n_equilibria,
                                  period_ell, theta_min_closed)

sys.stdout.reconfigure(encoding="utf-8")
plt.rcParams.update({"font.family": ["Microsoft JhengHei", "DejaVu Sans"], "axes.unicode_minus": False,
                     "mathtext.fontset": "stix"})
D = np.degrees
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))

for H, c in ((1.0, "#c0392b"), (2.0, "#e67e22"), (5.0, "#27ae60")):
    L = Lever(H=H)
    thc = crit_amplitude(L)
    g = np.radians(np.linspace(0.5, D(thc) - 0.05, 100))
    T = np.array([L.period(t) for t in g])
    for t in g[::20]:
        assert abs(period_ell(L, t) / L.period(t) - 1) < 1e-9
        assert abs(theta_min_closed(L, t) - L.turning_points(t)[0]) < 1e-10
    ax1.plot(D(g), T / (2 * np.pi), color=c, label=rf"$H/x={H:g}$, $\theta_c={D(thc):.1f}°$")
    print(f"H/x = {H:g}: θ_c = {D(thc):.4f}°, T/T_lin(θ0 = 30°) = {L.period(np.radians(30)) / (2 * np.pi):.6f}")
g = np.radians(np.linspace(0.5, 85, 200))
ax1.plot(D(g), 2 / np.pi * ellipk(np.sin(g) ** 2), "k--", label=r"$H\to\infty$: $\frac{2}{\pi}K(\sin^2\theta_0)$")
ax1.plot(D(g), 1 + g ** 2 / 4, ":", color="0.5", label=r"$1+\theta_0^2/4$")
ax1.set_ylim(0.98, 2.2)
ax1.set_xlabel(r"$\theta_0$ (°)")
ax1.set_ylabel(r"$T/T_{\rm lin}$")
ax1.legend(frameon=False, fontsize=8.5)

L = Lever(H=2.0)
L0g, Tg = np.meshgrid(np.linspace(-0.2, 4.6, 240), np.linspace(-1.6, 1.6, 180))
neq = n_equilibria(L, L0g, Tg, n=960)
ax2.contourf(L0g, Tg, neq, levels=[1, 3, 5, 7], colors=["#ffffff", "#dbe6f4", "#a9c4e6"])
th, l0b, taub = bifurcation_set(L)
ok = np.abs(taub) < 3
ax2.plot(np.where(ok, l0b, np.nan), np.where(ok, taub, np.nan), "k", lw=1.1)
for _, a, b in cusps(L):
    ax2.plot(a, b, "o", color="#c0392b", ms=6)
    print(f"尖點 (ℓ0, τg) = ({a:.5f}, {b:.5f})")
ax2.set_xlim(-0.2, 4.6)
ax2.set_ylim(-1.6, 1.6)
ax2.set_xlabel(r"$\ell_0/x$")
ax2.set_ylabel(r"$\tau_g/(kx^2)$")
ax2.set_title(r"$H/x=2$：平衡點 2 個（白）／4 個（藍）；紅點 = 尖點", fontsize=10)
out = Path(__file__).with_name("ex181_LeverSpring.png")
fig.savefig(out, dpi=150, bbox_inches="tight")
print("寫出", out.name)
