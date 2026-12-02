"""
範例 202：一維自避 Lévy flight（combkit.sa_levy，1.228.0）。整理自 math_proj/sa_levy。

    run2(α, N)          兩條平衡的自避鏈：內部距離 D(m) → ν_int(m)，接合 J_N = Z_2N/Z_N²
    nu_int(R)           ν_int(m) = [D(2m) − D(m)]/log 2
    SCAN2               正式掃描（N ≤ 16384）的 ν、γ
    analyze / plot      讀 scan2.npz（若有）畫四格圖

小規模（α = 0.35、0.8、1.5，N = 1024，幾十秒）：平均場 α = 0.35 的 ν_int 平台接近 1/α；α = 0.8 在 Flory 與 ε 展開之間；α = 1.5 → 1。

在 examples/ 資料夾裡執行：
    python ex202_sa_levy.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.stdout.reconfigure(encoding="utf-8")

import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from combkit import sa_levy as s  # noqa: E402

matplotlib.rcParams["font.family"] = ["Microsoft JhengHei", "DejaVu Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False

if __name__ == "__main__":
    out = Path(__file__).resolve().parent / "renders"
    out.mkdir(exist_ok=True)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for a, c in ((0.35, "#440154"), (0.8, "#21918c"), (1.5, "#fde725")):
        R = s.run2(a, 1024, n_meas=3000, thin=50, seed=2)
        m, nu = s.nu_int(R)
        ax.plot(m, nu, "o-", color=c, ms=3, label=f"α = {a}（J_1024 = {R['J'].mean():.3f}，SCAN2 ν = {s.SCAN2[a][0]:.3f}）")
        th = s.theory_nu(a)
        if not np.isnan(th):
            ax.axhline(th, color=c, ls=":", lw=0.8)
        print(f"α = {a}: ν_int(m ≈ 90) = {nu[6]:.3f}，接受率 {R['acc']:.2f}")
    ax.set_xscale("log")
    ax.set_xlabel("m")
    ax.set_ylabel("ν_int(m)")
    ax.set_title("一維自避 Lévy flight：內部距離的有效指數（N = 1024）")
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(out / "ex202_sa_levy.png", dpi=120)
    print(out / "ex202_sa_levy.png")
    npz = Path(r"C:\MyFortran\math_proj\sa_levy\scan2.npz")
    if npz.exists():
        print(s.plot(dict(np.load(npz)), str(out / "ex202_sa_levy_scan2.png")))
