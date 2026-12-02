"""跑-轉＋Vicsek 混合模型的三支動畫與統計圖（模型見 combkit/rt_vicsek.py）。

旋鈕 w：Vicsek 對齊的權重；翻滾機率 = (1−w)·p0。
  w = 0.2：跑-轉效應較大　w = 0.5：兩者各半　w = 0.8：Vicsek 效應較大
參數：N = 400、L = 20（密度 1）、r = 1、v0 = 0.15、η = 0.4、p0 = 0.1、翻滾 4 步。

用法（在 combkit/examples/ 底下；walk017 的 codes/gifs/rt_vicsek_gif.py 的副本）：
  python ex100_rt_vicsek.py anim 0.2     # 一支動畫：先存母帶 _hq.mp4，再轉手機版 MP4 與 GIF（約 2 分鐘）
  python ex100_rt_vicsek.py stats        # 統計圖（掃描 w，約 6 分鐘，結果快取在 npz）
輸出：examples/ex100_rtv/
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, FFMpegWriter
from matplotlib.collections import LineCollection, PolyCollection

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # 讓 combkit 可以 import（已 pip install 就不需要）
from combkit.rt_vicsek import RTVicsek, simulate   # noqa: E402

plt.rcParams["font.family"] = ["Microsoft YaHei"]
OUTDIR = Path(__file__).resolve().parent / "ex100_rtv"
CASES = {0.2: "跑-轉效應較大", 0.5: "兩者各半", 0.8: "Vicsek 效應較大"}
CCOL = {0.2: "#d1495b", 0.5: "#edae49", 0.8: "#2e86ab"}

# ---------------------------------------------------------------- 菌的形狀（縮小版）
SC = 0.42
LB, RB = 1.5 * SC, 0.30 * SC


def _capsule():
    a = np.linspace(-np.pi / 2, np.pi / 2, 7)
    h = LB / 2 - RB
    return np.vstack([np.c_[h + RB * np.cos(a), RB * np.sin(a)],
                      np.c_[-h - RB * np.cos(a), -RB * np.sin(a)]])


CAP = _capsule()
SF = np.linspace(0, 1.7 * SC, 14)


def bodies(pos, th):
    c, s = np.cos(th)[:, None], np.sin(th)[:, None]
    x = CAP[None, :, 0] * c - CAP[None, :, 1] * s + pos[:, :1]
    y = CAP[None, :, 0] * s + CAP[None, :, 1] * c + pos[:, 1:]
    return np.stack([x, y], -1)


def flagella(pos, th, tumbling, phase):
    """(N*3, len(SF), 2)：游泳時三根併成一束，翻滾時散開。"""
    spread = tumbling.astype(float)
    out = []
    for j, off in enumerate((-1, 0, 1)):
        ang = np.pi + off * (0.08 + 0.9 * spread)                       # (N,)
        amp = SC * (0.13 + 0.10 * spread)
        yy = amp[:, None] * np.sin(5.5 / SC * SF[None] - phase[:, None] - 2.0 * j * spread[:, None]) \
            * np.minimum(SF / (0.4 * SC), 1)[None]
        lx = SF[None] * np.cos(ang)[:, None] - yy * np.sin(ang)[:, None] - LB / 2 + 0.02
        ly = SF[None] * np.sin(ang)[:, None] + yy * np.cos(ang)[:, None]
        c, s = np.cos(th)[:, None], np.sin(th)[:, None]
        out.append(np.stack([lx * c - ly * s + pos[:, :1], lx * s + ly * c + pos[:, 1:]], -1))
    return np.concatenate(out, 0)


def unwrap_segments(segs, L):
    """跨週期邊界的線段不畫（避免橫跨整個盒子）。"""
    jump = np.abs(np.diff(segs, axis=1)).max(axis=(1, 2)) > L / 2
    return segs[~jump]


# ---------------------------------------------------------------- 一支動畫
def anim(w, steps_per_frame=2, fps=20, seconds=24, seed=5):
    s = RTVicsek(w=w, seed=seed)
    L = s.L
    nfr = fps * seconds
    phase = np.random.default_rng(seed).uniform(0, 2 * np.pi, s.N)
    hsv = plt.get_cmap("hsv")

    fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
    ax = fig.add_axes([0.015, 0.03, 0.53, 0.86])
    ax.set_xlim(0, L); ax.set_ylim(0, L); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_facecolor("#fbfaf5")
    fig.text(0.28, 0.955, f"{CASES[w]}　w = {w}", ha="center", fontsize=17, weight="bold", color=CCOL[w])
    fig.text(0.28, 0.915, f"對齊權重 w = {w}，翻滾機率 (1−w)·p0 = {(1 - w) * s.p0:.2f}／步", ha="center", fontsize=11)
    flag = LineCollection([], linewidths=0.6, colors="#4a3b2c", zorder=2); ax.add_collection(flag)
    body = PolyCollection([], linewidths=0.4, edgecolors="#333333", zorder=3); ax.add_collection(body)

    axp = fig.add_axes([0.61, 0.60, 0.37, 0.30])
    T_tot = nfr * steps_per_frame
    axp.set_xlim(0, T_tot); axp.set_ylim(0, 1.02)
    axp.set_title("極序參數 φ = |平均方向|（1 = 全部同向）", fontsize=11)
    axp.set_xlabel("步數", fontsize=9)
    lphi, = axp.plot([], [], color=CCOL[w], lw=1.6)
    axp.axhline(1 / np.sqrt(s.N), color="0.5", ls=":", lw=1)
    axp.text(T_tot * 0.99, 1 / np.sqrt(s.N) + 0.02, "完全亂向 ≈ 1/√N", ha="right", fontsize=8, color="0.4")

    axr = fig.add_axes([0.60, 0.08, 0.20, 0.38], projection="polar")
    nb = 24
    edges = np.linspace(-np.pi, np.pi, nb + 1)
    bars = axr.bar(edges[:-1], np.zeros(nb), width=2 * np.pi / nb, align="edge",
                   color=[hsv((e + np.pi) / (2 * np.pi)) for e in edges[:-1]], edgecolor="white", lw=0.4)
    axr.set_ylim(0, 1.05); axr.set_yticks([]); axr.set_xticks(np.linspace(0, 2 * np.pi, 8, endpoint=False))
    axr.set_xticklabels([]); axr.set_title("方向分布（顏色＝菌身顏色）", fontsize=10, pad=10)
    stat_txt = fig.text(0.83, 0.42, "", fontsize=11, va="top", family="Microsoft YaHei")
    fig.text(0.83, 0.12, "菌身顏色＝游的方向\n白色菌＋散開的鞭毛＝翻滾中", fontsize=9, color="0.3", va="top")

    phis = []

    def frame(i):
        for _ in range(steps_per_frame if i else 0):
            s.step()
            phis.append(s.order())
        tum = s.tum_left > 0
        phase[:] += np.where(tum, 0.6, 1.4)
        body.set_verts(bodies(s.pos, s.th))
        fc = hsv((s.th + np.pi) / (2 * np.pi))
        fc[tum] = (1, 1, 1, 1)
        body.set_facecolor(fc)
        flag.set_segments(unwrap_segments(flagella(s.pos, s.th, tum, phase), L))
        if phis:
            lphi.set_data(np.arange(1, len(phis) + 1), phis)
        h, _ = np.histogram(s.th, bins=edges)
        for b, v in zip(bars, h / h.max()):
            b.set_height(v)
        big = s.clusters()[0]
        stat_txt.set_text(f"步數　{s.t}\nφ　{s.order():.2f}\n翻滾中　{tum.mean() * 100:4.1f}%\n"
                          f"累計翻滾　{s.n_tumbles}\n最大群集　{big} 隻")
        return []

    OUTDIR.mkdir(parents=True, exist_ok=True)
    hq = OUTDIR / f"rtv_w{int(w * 10):02d}_hq.mp4"                 # 母帶（crf 22）
    FuncAnimation(fig, frame, frames=nfr, blit=False).save(
        hq, writer=FFMpegWriter(fps=fps, codec="libx264", bitrate=-1,
                                extra_args=["-pix_fmt", "yuv420p", "-crf", "22", "-movflags", "+faststart"]))
    mp4, gif = hq.with_name(hq.name.replace("_hq", "")), hq.with_name(hq.stem.replace("_hq", "") + ".gif")
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", str(hq), "-c:v", "libx264", "-crf", "28", "-preset", "slow",
                    "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(mp4)], check=True)      # 手機版
    subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", str(hq), "-vf",
                    "fps=10,scale=640:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=64[p];[b][p]paletteuse=dither=bayer:bayer_scale=4",
                    "-loop", "0", str(gif)], check=True)
    for f in (hq, mp4, gif):
        print("wrote", f, f"{f.stat().st_size / 1e6:.1f} MB")
    print("final phi", round(s.order(), 3))


# ---------------------------------------------------------------- 統計
def stats():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    cache = OUTDIR / "rtv_stats.npz"
    W = np.round(np.linspace(0, 1, 11), 2)
    seeds = (1, 2, 3)
    if cache.exists():
        z = np.load(cache, allow_pickle=True)
        PHI, TF, BIG, SUS = z["PHI"], z["TF"], z["BIG"], z["SUS"]
        ser = z["ser"].item(); msd = z["msd"].item(); clus = z["clus"].item(); head = z["head"].item()
    else:
        PHI = np.zeros((len(W), len(seeds))); TF = np.zeros_like(PHI); BIG = np.zeros_like(PHI); SUS = np.zeros_like(PHI)
        ser = {}
        for i, w in enumerate(W):
            for j, sd in enumerate(seeds):
                phi, m, tf, big = simulate(w, n_steps=1500, n_avg=500, seed=sd)
                PHI[i, j], TF[i, j], BIG[i, j] = m, tf, big
                SUS[i, j] = 400 * phi[-500:].var()
                if w in CASES:
                    ser.setdefault(w, []).append(phi)
            print(f"w={w}: phi={PHI[i].mean():.3f}", flush=True)
        msd, clus, head = {}, {}, {}
        for w in CASES:
            s = RTVicsek(w=w, seed=9).run(800)
            traj, cs, hs = [], [], []
            for k in range(1000):
                s.step()
                traj.append(s.unwrapped.copy())
                if k % 20 == 0:
                    cs.extend(s.clusters()); hs.append(s.th - np.angle(np.exp(1j * s.th).mean()))
            traj = np.array(traj)
            lags = np.unique(np.logspace(0, np.log10(500), 30).astype(int))
            msd[w] = (lags, np.array([((traj[l:] - traj[:-l]) ** 2).sum(-1).mean() for l in lags]))
            clus[w] = np.array(cs); head[w] = np.concatenate(hs)
            print("case", w, "done", flush=True)
        np.savez(cache, PHI=PHI, TF=TF, BIG=BIG, SUS=SUS, ser=ser, msd=msd, clus=clus, head=head)

    fig = plt.figure(figsize=(15, 9.2), dpi=110)
    gs = fig.add_gridspec(2, 3, hspace=0.38, wspace=0.27, left=0.05, right=0.98, top=0.90, bottom=0.07)
    fig.suptitle("跑-轉 ＋ Vicsek 混合模型的統計（N = 400、L = 20、r = 1、v0 = 0.15、η = 0.4、p0 = 0.1）", fontsize=15)

    a = fig.add_subplot(gs[0, 0])
    a.errorbar(W, PHI.mean(1), PHI.std(1), color="k", marker="o", ms=4, capsize=3, label="φ（3 個種子）")
    a.plot(W, BIG.mean(1), "s--", color="0.55", ms=4, label="最大群集比例")
    a.plot(W, TF.mean(1), "^:", color="#7a5c3e", ms=4, label="翻滾中比例")
    for w in CASES:
        a.axvline(w, color=CCOL[w], lw=6, alpha=0.25)
    a.set_xlabel("w（0 = 純跑-轉，1 = 純 Vicsek）"); a.set_ylim(0, 1.02)
    a.set_title("(a) 序參數對 w：從亂到成群", fontsize=12); a.legend(fontsize=9, loc="center right")

    b = fig.add_subplot(gs[0, 1])
    for w in CASES:
        for k, p in enumerate(ser[w]):
            b.plot(p, color=CCOL[w], lw=1.0 if k == 0 else 0.5, alpha=1 if k == 0 else 0.5,
                   label=f"w = {w}（{CASES[w]}）" if k == 0 else None)
    b.set_xlabel("步數"); b.set_ylim(0, 1.02); b.legend(fontsize=9, loc="lower right")
    b.set_title("(b) φ 隨時間（粗線種子 1，細線種子 2、3）", fontsize=12)

    c = fig.add_subplot(gs[0, 2])
    c.errorbar(W, SUS.mean(1), SUS.std(1), color="k", marker="o", ms=4, capsize=3)
    for w in CASES:
        c.axvline(w, color=CCOL[w], lw=6, alpha=0.25)
    c.set_xlabel("w"); c.set_title("(c) 漲落 χ = N·Var(φ)：轉變附近最大", fontsize=12)

    d = fig.add_subplot(gs[1, 0])
    for w in CASES:
        lags, m = msd[w]
        d.loglog(lags, m, "o-", ms=3, color=CCOL[w], label=f"w = {w}")
    lg = np.array([1, 500.0])
    d.loglog(lg, 0.15 ** 2 * lg ** 2, "k--", lw=0.8); d.text(3, 0.15 ** 2 * 9 * 1.6, "斜率 2（直線跑）", fontsize=8)
    d.loglog(lg, 0.3 * lg, "k:", lw=0.8); d.text(150, 0.3 * 150 * 0.45, "斜率 1（擴散）", fontsize=8)
    d.set_xlabel("時間差（步）"); d.set_ylabel("均方位移"); d.legend(fontsize=9)
    d.set_title("(d) 均方位移：成群後一直直線跑", fontsize=12)

    e = fig.add_subplot(gs[1, 1])
    for w in CASES:
        cs = clus[w]
        sz = np.sort(cs)
        ccdf = 1 - np.arange(len(sz)) / len(sz)
        e.loglog(sz, ccdf, color=CCOL[w], lw=1.6, label=f"w = {w}")
    e.set_xlabel("群集大小 n（隻）"); e.set_ylabel("P(群集 ≥ n)"); e.legend(fontsize=9)
    e.set_title("(e) 群集大小分布（累積）", fontsize=12)

    f = fig.add_subplot(gs[1, 2], projection="polar")
    edges = np.linspace(-np.pi, np.pi, 37)
    for w in CASES:
        h, _ = np.histogram((head[w] + np.pi) % (2 * np.pi) - np.pi, bins=edges, density=True)
        f.plot(np.r_[edges[:-1], edges[0]] + np.pi / 36, np.r_[h, h[0]], color=CCOL[w], lw=1.8, label=f"w = {w}")
    f.set_yticklabels([]); f.set_title("(f) 方向分布（相對於平均方向）", fontsize=12, pad=14)
    f.legend(fontsize=8, loc="upper left", bbox_to_anchor=(0.92, 1.12))

    out = OUTDIR / "rtv_stats.png"
    fig.savefig(out)
    print("wrote", out)
    print("phi(w) =", dict(zip(W.tolist(), np.round(PHI.mean(1), 3).tolist())))


if __name__ == "__main__":
    if sys.argv[1] == "anim":
        anim(float(sys.argv[2]))
    else:
        stats()
