"""
範例 207：彈簧磚塊＋下掛單擺 m2，被天花板單擺 m1 撞擊（combkit.impact_pendulum，1.229.0；整理自 math_proj/pendulum_block/sim.py）。

在 examples/ 資料夾裡執行：
    python ex207_impact_pendulum.py            → renders/ex207_impact_pendulum.png（x、θ、φ、能量誤差；紅線 = 碰撞）
                                                 renders/ex207_impact_pendulum.gif（12 秒動畫，約 1 分鐘）
    python ex207_impact_pendulum.py --no-gif   只畫靜態圖
    python ex207_impact_pendulum.py --e 0.7    改恢復係數
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
from combkit.impact_pendulum import S0, ImpactPendulum  # noqa: E402

matplotlib.rcParams["font.family"] = ["Microsoft JhengHei", "DejaVu Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False

e = float(sys.argv[sys.argv.index("--e") + 1]) if "--e" in sys.argv else 1.0
T_END, X_WALL = 12.0, -1.3
sy = ImpactPendulum(e=e)
p = sy.p
t, S, hits = sy.simulate(S0, T_END)
E = np.array([sy.energy(s) for s in S])
outdir = Path(__file__).resolve().parent / "renders"
outdir.mkdir(exist_ok=True)

fig, ax = plt.subplots(4, 1, figsize=(10, 9), sharex=True)
for a, y, lab in zip(ax, [S[:, 0], S[:, 1], S[:, 2], E - E[0]], ["x（m）", "θ（rad）", "φ（rad）", "E(t) − E(0)（J）"]):
    a.plot(t, y); a.set_ylabel(lab); a.grid(alpha=0.3)
    for tc, *_ in hits:
        a.axvline(tc, c="r", lw=0.5, alpha=0.4)
ax[3].set_xlabel("t（s）")
fig.suptitle(f"彈簧磚塊＋下掛單擺，被單擺 m1 撞擊（e = {e}，{len(hits)} 次碰撞）")
fig.tight_layout(); fig.savefig(outdir / "ex207_impact_pendulum.png", dpi=110)
print(outdir / "ex207_impact_pendulum.png")
if "--no-gif" in sys.argv:
    sys.exit()

fps, Y0 = 25, p["L1"]
idx = np.searchsorted(t, np.arange(0, T_END, 1 / fps))
fig = plt.figure(figsize=(9, 6.2))
axs = fig.add_axes([0.04, 0.30, 0.92, 0.68]); axe = fig.add_axes([0.08, 0.06, 0.88, 0.18])
axs.set_xlim(-1.45, 1.6); axs.set_ylim(-1.0, Y0 + 0.12); axs.set_aspect("equal"); axs.axis("off")
axs.plot([-1.45, 1.6], [0, 0], c="0.6", lw=1)
axs.plot([X_WALL, X_WALL], [-0.05, 0.35], c="k", lw=3)
axs.plot([p["Xp"] - 0.3, p["Xp"] + 0.3], [Y0, Y0], c="k", lw=3)
spring, = axs.plot([], [], c="tab:gray", lw=1.5)
block = plt.Rectangle((0, 0), p["w"], p["h"], fc="tab:blue", ec="k"); axs.add_patch(block)
rod1, = axs.plot([], [], c="k", lw=2); rod2, = axs.plot([], [], c="k", lw=2)
bob1 = plt.Circle((0, 0), p["r"], fc="tab:red", ec="k"); axs.add_patch(bob1)
bob2 = plt.Circle((0, 0), 0.07, fc="tab:green", ec="k"); axs.add_patch(bob2)
label = axs.text(-1.4, Y0 - 0.05, "", fontsize=10, va="top")
axe.plot(t, E - E[0], c="tab:purple", lw=1); axe.set_xlim(0, T_END)
axe.set_ylabel("E − E0（J）"); axe.set_xlabel("t（s）"); axe.grid(alpha=0.3)
cursor = axe.axvline(0, c="k", lw=1)


def frame(i):
    k = idx[i]; P = sy.positions(S[k]); x = S[k, 0]
    xs = np.linspace(X_WALL, x - p["w"] / 2, 60)
    spring.set_data(xs, p["h"] / 2 + 0.05 * np.sin(np.linspace(0, 16 * np.pi, 60)) * (np.arange(60) % 59 != 0))
    block.set_xy((x - p["w"] / 2, 0))
    rod1.set_data(*zip(P["pivot1"], P["bob1"])); bob1.center = P["bob1"]
    rod2.set_data(*zip(P["pivot2"], P["bob2"])); bob2.center = P["bob2"]
    label.set_text(f"t = {t[k]:5.2f} s   碰撞 {sum(1 for h in hits if h[0] <= t[k])} 次")
    cursor.set_xdata([t[k], t[k]])
    return spring, block, rod1, rod2, bob1, bob2, label, cursor


FuncAnimation(fig, frame, frames=len(idx), blit=True).save(outdir / "ex207_impact_pendulum.gif",
                                                           writer=PillowWriter(fps=fps), dpi=70)
print(outdir / "ex207_impact_pendulum.gif")
