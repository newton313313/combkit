"""
ex172_attractor3d.py —— combkit.attractor3d 的示範：先算、assert、再畫（不需要 ManimGL）。

    1. Halvorsen（a = 1.4）與 Thomas（b = 0.18）的 Lyapunov 譜，assert 總和 = 散度（-3a、-3b）
    2. 兩個吸引子各一張發光點雲 PNG（沿 (1,1,1) 傾 32° 看，顏色 = 速度 |f|）
    3. Halvorsen 繞 (1,1,1) 轉 120° 的 24 格無縫 GIF（循環對稱 ⇒ 第 0 格與第 24 格相同）
輸出 ex172_*.png、ex172_halvorsen_spin.gif（在 examples/ 裡，打包時略過）。完整的 5 段 GIF（點群散開、Thomas 的 b 掃描）見 C:\\MyFortran\\math_proj\\attractors\\make_attractor_gifs.py。
執行：python ex172_attractor3d.py（在 examples\\ 裡，約 1 分鐘）
"""
import sys
from pathlib import Path

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from combkit import attractor3d as A  # noqa: E402

OUT = Path(__file__).resolve().parent


# 1. 先算、assert
lam_h = A.lyapunov("halvorsen", T=100.0, n_traj=4)
lam_t = A.lyapunov("thomas", T=1000.0, n_traj=4, b=0.18)
assert abs(sum(lam_h) + 3 * 1.4) < 0.05 and lam_h[0] > 0.5
assert abs(sum(lam_t) + 3 * 0.18) < 0.02 and lam_t[0] > 0.01
print("Halvorsen λ =", np.round(lam_h, 3), "  Thomas λ =", np.round(lam_t, 3))

# 2. 發光點雲
W = 480
bg = A.background(W, W)
for name, p, kw, pal in (("halvorsen", {}, dict(n_part=1500, t_trans=60.0, t_keep=10.0, every=3), "ember"),
                         ("thomas", dict(b=0.18), dict(n_part=800, t_trans=300.0, t_keep=200.0, every=3), "ice")):
    P = A.symmetrize(A.cloud(name, **kw, **p)[::3])
    cols = A.palette(pal)(A.speed_t(name, P, **p))
    img, _ = A.render(P, A.Camera(tilt=32.0), W, W, colors=cols, fill=0.85)
    Image.fromarray((A.screen(bg, img) * 255).astype(np.uint8)).save(OUT / f"ex172_{name}.png")
    if name == "halvorsen":
        # 3. 無縫 GIF：固定中心、半徑與亮度尺度
        c = P.mean(0)
        rad = max(np.percentile(np.hypot(*A.Camera(tilt=32.0, phi=f).project(P[::5], c)[:, :2].T), 99.9)
                  for f in (0, 40, 80))
        frames, ref = [], None
        for i in range(25):
            im, r = A.render(P, A.Camera(tilt=32.0, phi=120.0 * i / 24), W, W, center=c, radius=rad, colors=cols, ref=ref)
            ref = ref or r
            frames.append((A.screen(bg, im) * 255).astype(np.uint8))
        assert np.abs(frames[0].astype(int) - frames[24].astype(int)).mean() < 0.5   # symmetrize ⇒ 轉 120° 回到原圖
        A.to_gif(frames[:24], OUT / "ex172_halvorsen_spin.gif", fps=12)
print("寫好", *sorted(f.name for f in OUT.glob("ex172_*")))
