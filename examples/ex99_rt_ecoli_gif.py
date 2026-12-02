"""大腸桿菌跑-轉（run-and-tumble）的二維 GIF：畫出會游、會翻滾的大腸桿菌。

規則把 UFL PHZ4710 講義〈Run-and-Tumble〉的 RunTumble1D 搬到平面上：
  * 翻滾（tumble）後隨機選一個新方向 θ（均勻分布），以速度 1 先跑 1 單位時間；
  * 若跑完濃度上升（c(x, y) = x，往右越高），就沿同方向多跑 alpha·Δc = alpha·cos θ；
  * 然後原地翻滾 TUMBLE = 0.2 單位時間（講義的翻滾是瞬間的；這裡為了看得見，給它一點時間，
    真實大腸桿菌約跑 1 秒、翻 0.1 秒），再選新方向。
翻滾時鞭毛束散開（真實情形：馬達反轉、鞭毛束解開），游泳時鞭毛併成一束在後面擺動。

更新-報酬給往右的漂移（本檔自行推導）：
  一段位移的 x 分量期望值 E[X] = alpha·E[cos²θ; cos θ > 0] = alpha/4
  一段的期望時長      E[τ] = 1 + alpha·E[cos θ; cos θ > 0] + TUMBLE = 1 + alpha/π + TUMBLE
  v = (alpha/4) / (1 + alpha/π + TUMBLE)；alpha = 2 時 v = 0.5/(1.2 + 2/π) ≈ 0.2722。
check() 用講義式的逐段迴圈（各菌各自計時）做蒙地卡羅核對。

用法（在 combkit/examples/ 底下；walk017 的 codes/gifs/rt_ecoli_gif.py 的副本）：
  python ex99_rt_ecoli_gif.py
輸出：examples/ex99_rt_ecoli.gif
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.collections import LineCollection, PolyCollection

plt.rcParams["font.family"] = ["Microsoft YaHei"]

OUT = Path(__file__).resolve().parent / "ex99_rt_ecoli.gif"
TUMBLE = 0.2
ALPHAS = (0.0, 2.0)


# ---------------------------------------------------------------- 理論
def drift(alpha, tumble=TUMBLE):
    return (alpha / 4) / (1 + alpha / np.pi + tumble)


# ---------------------------------------------------------------- 講義式逐段迴圈（二維）
def page_run_2d(T, alpha, rng, tumble=TUMBLE):
    t = 0.0; x = 0.0; c_old = x
    while t < T:
        th = rng.uniform(0, 2 * np.pi)
        c, s = np.cos(th), np.sin(th)
        t += 1.0; x += c
        c_new = x
        if c_new > c_old:
            extra = (c_new - c_old) * alpha
            t += extra; x += extra * c
            c_new = x
        c_old = c_new
        t += tumble
    return x


# ---------------------------------------------------------------- 事件式軌跡（給動畫用）
class Swarm:
    """N 隻菌的分段軌跡：第 k 段 = 跑 R_k（方向 θ_k）＋翻滾 TUMBLE（θ_k → θ_{k+1}）。"""

    def __init__(self, N, T, alpha, rng, start_sd=1.0):
        K = int(T / (1 + TUMBLE)) + 8
        self.N = N
        self.th = rng.uniform(0, 2 * np.pi, (N, K + 1))
        cs = np.cos(self.th)
        self.R = 1.0 + alpha * np.maximum(cs, 0.0)                 # Δc = cos θ > 0 才多跑
        per = self.R + TUMBLE
        u = rng.uniform(0, 1, N) * per[:, 0]                       # 錯開起始相位
        self.S = np.concatenate([-u[:, None], -u[:, None] + np.cumsum(per, axis=1)], axis=1)
        step = np.stack([np.cos(self.th), np.sin(self.th)], -1) * self.R[..., None]
        p0 = rng.normal(0, start_sd, (N, 2))
        first = np.minimum(u, self.R[:, 0])[:, None] * step[:, 0] / self.R[:, 0, None]
        P0 = p0 - first
        self.P = np.concatenate([P0[:, None], P0[:, None] + np.cumsum(step, axis=1)], axis=1)
        self.k = np.zeros(N, int)
        self.rows = np.arange(N)

    def at(self, t):
        """回傳 位置 (N,2)、朝向 (N,)、翻滾進度 (N,)（游泳時為 -1）。t 必須遞增。"""
        r = self.rows
        while True:
            m = self.S[r, self.k + 1] <= t
            if not m.any():
                break
            self.k[m] += 1
        k = self.k
        tau = t - self.S[r, k]
        R = self.R[r, k]
        th0 = self.th[r, k]
        run = tau < R
        e = np.stack([np.cos(th0), np.sin(th0)], -1)
        pos = self.P[r, k] + np.minimum(tau, R)[:, None] * e
        prog = np.where(run, -1.0, (tau - R) / TUMBLE)
        dth = (self.th[r, k + 1] - th0 + np.pi) % (2 * np.pi) - np.pi
        head = np.where(run, th0, th0 + np.clip(prog, 0, 1) * dth)
        return pos, head, prog


# ---------------------------------------------------------------- 菌的形狀
L_BODY, R_BODY = 1.5, 0.30


def capsule():
    a = np.linspace(-np.pi / 2, np.pi / 2, 9)
    h = L_BODY / 2 - R_BODY
    front = np.c_[h + R_BODY * np.cos(a), R_BODY * np.sin(a)]
    back = np.c_[-h - R_BODY * np.cos(a), -R_BODY * np.sin(a)]
    return np.vstack([front, back])


CAP = capsule()
S_FL = np.linspace(0, 1.9, 22)


def rot(xy, th):
    c, s = np.cos(th), np.sin(th)
    return np.c_[c * xy[:, 0] - s * xy[:, 1], s * xy[:, 0] + c * xy[:, 1]]


def flagella(pos, head, prog, phase):
    """每隻菌 3 根鞭毛：游泳時併成一束，翻滾時散開。"""
    segs = []
    for p, th, g, ph in zip(pos, head, prog, phase):
        spread = np.sin(np.pi * np.clip(g, 0, 1)) if g >= 0 else 0.0
        for j, off in enumerate((-1, 0, 1)):
            ang = np.pi + off * (0.08 + 1.0 * spread)                # 由尾端往後，散開時張開
            amp = 0.13 + 0.12 * spread
            yy = amp * np.sin(5.5 * S_FL - ph - 2.1 * j * spread) * np.minimum(S_FL / 0.4, 1)
            loc = np.c_[S_FL, yy]
            loc = rot(loc, ang) + np.array([-L_BODY / 2 + 0.05, 0.0])
            segs.append(rot(loc, th) + p)
    return segs


# ---------------------------------------------------------------- 自我測試
def check(seed=3):
    rng = np.random.default_rng(seed)
    assert abs(drift(2) - 0.5 / (1.2 + 2 / np.pi)) < 1e-15
    assert drift(0) == 0
    T, N = 300, 3000
    for a in (0.0, 1.0, 2.0):
        xs = np.array([page_run_2d(T, a, rng) for _ in range(N)])
        se = xs.std() / np.sqrt(N)
        print(f"alpha={a}: <x>/T = {xs.mean() / T:.4f}  理論 {drift(a):.4f}  (±{se / T:.4f})")
        assert abs(xs.mean() - drift(a) * T) < 4 * se + 2.0
    sw = Swarm(N, T, 2.0, rng, start_sd=0.0)
    x, _, _ = sw.at(float(T))
    se = x[:, 0].std() / np.sqrt(N)
    print(f"Swarm alpha=2: <x>/T = {x[:, 0].mean() / T:.4f}")
    assert abs(x[:, 0].mean() - drift(2) * T) < 4 * se + 2.0
    print("check OK")


# ---------------------------------------------------------------- GIF
def make_gif(seed=11, T=45.0, fps=15, seconds=18, N_show=36, N_stat=2000):
    rng = np.random.default_rng(seed)
    show = [Swarm(N_show, T, a, rng, start_sd=2.0) for a in ALPHAS]
    stat = [Swarm(N_stat, T, a, rng, start_sd=2.0) for a in ALPHAS]
    phase = [rng.uniform(0, 2 * np.pi, N_show) for _ in ALPHAS]
    nfr = fps * seconds
    times = np.linspace(0, T, nfr)
    XL, YL = (-14, 26), (-11, 11)
    bins = np.linspace(*XL, 33)
    TRAIL = 30

    fig = plt.figure(figsize=(12, 5.75), dpi=96)
    gs = fig.add_gridspec(2, 2, height_ratios=[3.4, 1], hspace=0.10, wspace=0.06,
                          left=0.03, right=0.99, top=0.86, bottom=0.07)
    title = fig.suptitle("", fontsize=15)
    arts = []
    for j, a in enumerate(ALPHAS):
        ax = fig.add_subplot(gs[0, j]); axh = fig.add_subplot(gs[1, j], sharex=ax)
        grad = np.linspace(0, 1, 256)[None, :]
        if a > 0:
            ax.imshow(grad, extent=(*XL, *YL), aspect="auto", cmap="YlGn", alpha=0.45, origin="lower", zorder=0)
            ax.text(XL[1] - 0.4, YL[1] - 0.5, "食物濃度 c = x 往右越高 →", ha="right", va="top", fontsize=10,
                    bbox=dict(fc="white", ec="0.7", alpha=0.85), zorder=6)
        else:
            ax.set_facecolor("#f4f4f0")
            ax.text(XL[1] - 0.4, YL[1] - 0.5, "沒有趨化：不看濃度", ha="right", va="top", fontsize=10,
                    bbox=dict(fc="white", ec="0.7", alpha=0.85), zorder=6)
        ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_aspect("equal", adjustable="box")
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"α = {a:g}" + ("（無趨化）" if a == 0 else "（濃度上升就多跑 α·Δc）"), fontsize=12)
        ax.plot([0], [0], "+", color="k", ms=12, mew=1.5, zorder=1)
        trail = LineCollection([], linewidths=1.0, zorder=2); ax.add_collection(trail)
        flag = LineCollection([], linewidths=0.9, colors="#5a4632", zorder=3); ax.add_collection(flag)
        body = PolyCollection([], edgecolors="#3d5a2a", linewidths=0.8, zorder=4); ax.add_collection(body)
        mk = ax.axvline(0, color="#c0392b", lw=1.3, ls="--", zorder=5)
        h = np.zeros(len(bins) - 1)
        bars = axh.bar(bins[:-1], h, width=np.diff(bins), align="edge",
                       color="#7fb069" if a else "0.6", edgecolor="white", lw=0.4)
        axh.set_ylim(0, 0.16); axh.set_yticks([])
        axh.set_xlabel("x（下圖：%d 隻菌的位置分布；紅虛線：平均 x）" % N_stat, fontsize=9)
        arts.append(dict(trail=trail, flag=flag, body=body, mk=mk, bars=bars, hist=[], axh=axh))

    hist = [[] for _ in ALPHAS]

    def frame(i):
        t = times[i]
        means = []
        for j, a in enumerate(ALPHAS):
            A = arts[j]
            pos, head, prog = show[j].at(t)
            phase[j] += 1.3
            A["hist"].append(pos.copy())
            if len(A["hist"]) > TRAIL:
                A["hist"].pop(0)
            H = np.array(A["hist"])                               # (n, N, 2)
            segs, cols = [], []
            for m in range(N_show):
                for q in range(len(H) - 1):
                    segs.append(H[q:q + 2, m])
                    cols.append((0.25, 0.35, 0.55, 0.45 * (q + 1) / len(H)))
            A["trail"].set_segments(segs); A["trail"].set_color(cols)
            A["body"].set_verts([rot(CAP, th) + p for p, th in zip(pos, head)])
            A["body"].set_facecolor(["#f0a35e" if g >= 0 else "#a8d08d" for g in prog])
            A["flag"].set_segments(flagella(pos, head, prog, phase[j]))
            xs = stat[j].at(t)[0][:, 0]
            cnt, _ = np.histogram(xs, bins=bins)
            for b, c in zip(A["bars"], cnt / len(xs)):
                b.set_height(c)
            A["axh"].set_ylim(0, max(0.12, 1.1 * cnt.max() / len(xs)))
            A["mk"].set_xdata([xs.mean()] * 2)
            means.append(xs.mean())
        title.set_text(f"大腸桿菌的跑與轉　t = {t:4.1f}　平均 x：α=0 → {means[0]:5.2f}，"
                       f"α=2 → {means[1]:5.2f}（長時間理論 v t = {drift(2) * t:5.2f}）"
                       "\n綠色：游（鞭毛併成一束）　橘色：翻滾（鞭毛散開、換方向）")
        return []

    OUT.parent.mkdir(parents=True, exist_ok=True)
    FuncAnimation(fig, frame, frames=nfr, blit=False).save(OUT, writer=PillowWriter(fps=fps))
    print("wrote", OUT, f"{OUT.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    import sys
    if "--no-check" not in sys.argv:
        check()
    make_gif()
