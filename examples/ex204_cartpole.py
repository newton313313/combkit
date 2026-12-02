"""
範例 204：推車倒單擺（combkit.cartpole，1.229.0；整理自 math_proj/math_qa/cartpole_sim.py）。
3×3 圖：A. LQR 穩定＋隨機踢、B. 指定 θ(t) = 0.6 sin 2t、C. 維持固定傾角 0.3 rad；每欄畫 θ、推車位置、力。

在 examples/ 資料夾裡執行：
    python ex204_cartpole.py   → renders/ex204_cartpole.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
from combkit.cartpole import CartPole  # noqa: E402

matplotlib.rcParams["font.family"] = ["Microsoft JhengHei", "DejaVu Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False

cp = CartPole()
K = cp.lqr()
rng = np.random.default_rng(1)
kicks = [(t, rng.uniform(-1, 1)) for t in (3, 5, 7, 9)]
runA = cp.simulate(lambda t, s: -K @ s, [0, 0, 0.25, 0], 12, kicks=kicks)
amp, w = 0.6, 2.0
th_ref = lambda t: amp * np.sin(w * t)
runB = cp.simulate(cp.track(th_ref, lambda t: amp * w * np.cos(w * t), lambda t: -amp * w**2 * np.sin(w * t)),
                   [0, 0, 0.1, 0], 10)
runC = cp.simulate(cp.track(lambda t: 0.3, lambda t: 0.0, lambda t: 0.0), [0, 0, 0.3, 0], 4)

fig, ax = plt.subplots(3, 3, figsize=(15, 10))
titles = ["A. LQR 穩定＋隨機踢（紅線）", "B. 指定 θ(t) = 0.6 sin 2t", "C. 維持固定傾角 0.3 rad（x ≈ ½ g tan θ₀ t²）"]
for j, (t, S, F) in enumerate([runA, runB, runC]):
    ax[0, j].plot(t, np.degrees(S[:, 2]), label="θ")
    if j == 0:
        for tk, _ in kicks:
            ax[0, j].axvline(tk, c="r", lw=0.6, alpha=0.6)
    if j == 1:
        ax[0, j].plot(t, np.degrees(th_ref(t)), "--", label="θ_ref")
    if j == 2:
        ax[0, j].axhline(np.degrees(0.3), ls="--", c="k", label="目標")
    ax[0, j].set_ylabel("θ（度）"); ax[0, j].set_title(titles[j]); ax[0, j].legend()
    ax[1, j].plot(t, S[:, 0], c="g"); ax[1, j].set_ylabel("推車 x（m）")
    ax[2, j].plot(t, F, c="m"); ax[2, j].set_ylabel("力 F（N）"); ax[2, j].set_xlabel("t（s）")
    for i in range(3):
        ax[i, j].grid(alpha=0.3)
fig.tight_layout()
out = Path(__file__).resolve().parent / "renders" / "ex204_cartpole.png"
out.parent.mkdir(exist_ok=True)
fig.savefig(out, dpi=110)
print(out)
