"""一維跑-轉（run-and-tumble）趨化模型的 GIF。

模型照 UFL PHZ4710 講義 "Run-and-Tumble"（unit 1）的 RunTumble1D：
  * 每一步先擲公正硬幣決定方向 d = ±1（翻轉機率 1/2），以速度 speed 跑 dt；
  * 若跑完後濃度上升（c_new > c_old），就沿同方向多跑 extra_t = (c_new - c_old)·alpha；
  * 濃度 c(x) = x（定梯度 1）；無邊界、無位能。
所以往右的一段跑 1+alpha，往左的一段跑 1（dt = speed = 1）。

更新-報酬（renewal-reward）推得（本檔自行推導，講義只給圖）：
  漂移   v = E[位移]/E[時長] = (alpha/2)/(1 + alpha/2) = alpha/(2+alpha)
  變異數成長率 = E[(X - vτ)^2]/E[τ]，alpha = 1 時 v = 1/3、成長率 = 32/27。
check() 用講義的原始迴圈（逐步、各粒子各自計時）做蒙地卡羅驗證這些式子。

用法（在 combkit/examples/ 底下）：
  python ex98_rt_chemotaxis_gif.py          # 先 check() 再出 GIF（walk017 的 codes/gifs/rt_chemotaxis_gif.py 的副本）
輸出：examples/ex98_rt_chemotaxis.gif
"""
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

plt.rcParams["font.family"] = ["Microsoft YaHei"]   # 正黑體缺負號，用雅黑
plt.rcParams["axes.unicode_minus"] = True

OUT = Path(__file__).resolve().parent / "ex98_rt_chemotaxis.gif"


# ---------------------------------------------------------------- 理論
def drift(alpha):
    return alpha / (2.0 + alpha)


def var_rate(alpha):
    v = drift(alpha)
    ey2 = 0.5 * ((1 + alpha) ** 2 * (1 - v) ** 2 + (1 + v) ** 2)
    return ey2 / (1 + alpha / 2)


def exact_alpha1():
    """alpha = 1 的精確分數：(v, 變異數成長率)。"""
    a = Fr(1)
    v = a / (2 + a)
    ey2 = Fr(1, 2) * ((1 + a) ** 2 * (1 - v) ** 2 + (1 + v) ** 2)
    return v, ey2 / (1 + a / 2)


# ---------------------------------------------------------------- 講義原始演算法
def page_run(T, alpha, rng):
    """照講義 RunTumble1D.run 逐步執行（c(x)=x），回傳 while t<T 結束時的 x。"""
    t = 0.0; x = 0.0; c_old = x
    while t < T:
        d = -1 if rng.random() < 0.5 else 1
        t += 1.0; x += d
        c_new = x
        if c_new > c_old:
            extra = (c_new - c_old) * alpha
            t += extra; x += extra * d
            c_new = x
        c_old = c_new
    return x


# ---------------------------------------------------------------- 連續時間軌跡（給動畫用）
def trajectories(N, T, alpha, rng):
    """每顆粒子的轉向時刻與位置；回傳函式 pos(t) -> (x[N], dir[N])。"""
    nstep = int(T) + 5                      # 每段至少 1 單位時間
    d = np.where(rng.random((N, nstep)) < 0.5, -1.0, 1.0)
    dur = np.where(d > 0, 1.0 + alpha, 1.0)
    tk = np.concatenate([np.zeros((N, 1)), np.cumsum(dur, axis=1)], axis=1)
    xk = np.concatenate([np.zeros((N, 1)), np.cumsum(d * dur, axis=1)], axis=1)
    rows = np.arange(N)

    def pos(t):
        k = np.array([np.searchsorted(tk[i], t, side="right") - 1 for i in rows])
        return xk[rows, k] + d[rows, k] * (t - tk[rows, k]), d[rows, k]
    return pos


# ---------------------------------------------------------------- 自我測試
def check(seed=1):
    rng = np.random.default_rng(seed)
    v, g = exact_alpha1()
    assert (v, g) == (Fr(1, 3), Fr(32, 27)), (v, g)
    assert abs(drift(1) - 1 / 3) < 1e-15 and abs(var_rate(1) - 32 / 27) < 1e-15
    assert drift(0) == 0 and abs(var_rate(0) - 1) < 1e-15
    T, N = 400, 4000
    for a in (0.0, 1.0, 3.0):
        xs = np.array([page_run(T, a, rng) for _ in range(N)])
        m, s2 = xs.mean(), xs.var()
        m_th, s2_th = drift(a) * T, var_rate(a) * T
        se = np.sqrt(s2_th / N)
        print(f"alpha={a}: <x>={m:8.2f} (理論 {m_th:7.2f})  Var={s2:8.1f} (理論 {s2_th:7.1f})")
        assert abs(m - m_th) < 4 * se + 2.0, (a, m, m_th)          # +2：while t<T 的超出量
        assert abs(s2 / s2_th - 1) < 0.08, (a, s2, s2_th)
    # 連續時間版與講義版一致
    pos = trajectories(N, T, 1.0, rng)
    xc, _ = pos(float(T))
    assert abs(xc.mean() - T / 3) < 4 * np.sqrt(var_rate(1) * T / N) + 1.0, xc.mean()
    print("check OK")


# ---------------------------------------------------------------- GIF
def make_gif(seed=7, T=150.0, fps=15, seconds=10, N_show=160, N_stat=3000):
    rng = np.random.default_rng(seed)
    alphas = (0.0, 1.0)
    pos = [trajectories(N_stat, T, a, rng) for a in alphas]
    jit = [rng.uniform(0.08, 0.92, N_show) for _ in alphas]
    nfr = fps * seconds
    times = np.linspace(0.0, T, nfr)
    snap = [[p(t) for t in times] for p in pos]           # 預先算好
    mean = np.array([[s[0].mean() for s in sn] for sn in snap])
    var = np.array([[s[0].var() for s in sn] for sn in snap])

    # drift vs alpha（講義第 4 張圖）：用講義原始演算法
    a_list = np.arange(0.3, 3.01, 0.3)
    dr = []
    for a in a_list:
        xs = np.array([page_run(300, a, rng) for _ in range(800)])
        dr.append(xs.mean() / 300)

    XL = (-45, 95)
    col = {1.0: "#d1495b", -1.0: "#2e86ab"}
    fig = plt.figure(figsize=(12, 6.75), dpi=90)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], hspace=0.42, wspace=0.28,
                          left=0.06, right=0.98, top=0.90, bottom=0.09)
    ax = fig.add_subplot(gs[0, :])
    axh = fig.add_subplot(gs[1, 0]); axm = fig.add_subplot(gs[1, 1]); axd = fig.add_subplot(gs[1, 2])

    # 濃度背景
    grad = np.linspace(0, 1, 256)[None, :]
    ax.imshow(grad, extent=(XL[0], XL[1], 0, 2), aspect="auto", cmap="Greens", alpha=0.35, origin="lower")
    ax.axhline(1, color="0.4", lw=0.8)
    ax.axvline(0, color="0.3", lw=0.8, ls=":")
    ax.set_xlim(*XL); ax.set_ylim(0, 2); ax.set_yticks([0.5, 1.5])
    ax.set_yticklabels(["有趨化\nα = 1", "無趨化\nα = 0"])
    ax.set_xlabel("位置 x　（背景越綠＝濃度 c(x) = x 越高）")
    title = fig.suptitle("", fontsize=15)
    scat = [ax.scatter([], [], s=16) for _ in alphas]
    mk = [ax.plot([], [], "k^", ms=10)[0] for _ in alphas]
    ax.text(XL[1] - 1, 1.93, "紅：往右跑（往高濃度）　藍：往左跑", ha="right", va="top", fontsize=10,
            bbox=dict(fc="white", ec="0.7", alpha=0.85))
    ymid = {0.0: 1.0, 1.0: 0.0}                       # α=0 在上排

    bins = np.linspace(XL[0], XL[1], 41)
    axh.set_xlim(*XL); axh.set_title("位置分布（各 %d 顆）" % N_stat, fontsize=11)
    axh.set_xlabel("x")
    tline = np.linspace(0, T, 50)
    for a, c in zip(alphas, ("0.45", "#d1495b")):
        axm.plot(tline, drift(a) * tline, color=c, lw=1, ls="--")
    axm.set_xlim(0, T); axm.set_ylim(-5, max(drift(1) * T, 5) * 1.15)
    axm.set_title(r"平均位置 $\langle x\rangle$（虛線：v t）", fontsize=11); axm.set_xlabel("時間 t")
    lm = [axm.plot([], [], color=c, lw=2, label=f"α = {a:g}")[0] for a, c in zip(alphas, ("0.45", "#d1495b"))]
    axm.legend(loc="upper left", fontsize=9)

    aa = np.linspace(0, 3.1, 100)
    axd.plot(aa, drift(aa), color="k", lw=1.2, label="v = α/(2+α)")
    axd.plot(a_list, dr, "o", color="#d1495b", ms=5, label="模擬（講義演算法）")
    axd.set_xlim(0, 3.1); axd.set_ylim(0, 0.7); axd.legend(loc="lower right", fontsize=9)
    axd.set_title("漂移速度 v 對 α", fontsize=11); axd.set_xlabel("α")

    hist_art = []

    def frame(i):
        t = times[i]
        for j, a in enumerate(alphas):
            x, d = snap[j][i]
            xs, ds = x[:N_show], d[:N_show]
            scat[j].set_offsets(np.c_[xs, ymid[a] + jit[j]])
            scat[j].set_color([col[v] for v in ds])
            mk[j].set_data([mean[j, i]], [ymid[a] + 0.04])
            lm[j].set_data(times[:i + 1], mean[j, :i + 1])
        for h in hist_art:
            h.remove()
        hist_art.clear()
        for j, (a, c) in enumerate(zip(alphas, ("0.45", "#d1495b"))):
            _, _, p = axh.hist(snap[j][i][0], bins=bins, density=True, color=c, alpha=0.55)
            hist_art.extend(p)
        axh.set_ylim(0, 0.25 if t < 15 else 0.08)
        title.set_text(f"一維跑-轉趨化模型　t = {t:5.1f}　"
                       rf"$\langle x\rangle$：α=0 → {mean[0, i]:5.1f}，α=1 → {mean[1, i]:5.1f}（理論 t/3 = {t / 3:5.1f}）")
        return []

    OUT.parent.mkdir(parents=True, exist_ok=True)
    anim = FuncAnimation(fig, frame, frames=nfr, blit=False)
    anim.save(OUT, writer=PillowWriter(fps=fps))
    print("wrote", OUT, f"{OUT.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    check()
    make_gif()
