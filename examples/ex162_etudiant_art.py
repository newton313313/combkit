"""
範例 162：etudiant 五個子計畫的藝術桌布（kacart、delayart、hatcherart、landauart、rpsart，2026-11-16）各一張小樣。
底部標題用 BD Plakatbau（combkit.draw.etu_art.EtuPlate；字型檔不在 combkit 裡時自動退回正黑體）。
輸出 ex162_<名稱>.png（960×540），五張共約 20 秒。每張先 assert 再畫。
完整的 5 × 16 張在 manim\\projects\\art\\{kacart,delayart,hatcherart,landauart,rpsart}\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex162_etudiant_art.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.kac_art import *                                # noqa: E402,F401,F403
from combkit.draw.kac_art import KacPlate                         # noqa: E402
from combkit.draw.delay_art import DelayPlate                     # noqa: E402
from combkit.draw.hatcher_art import HatcherPlate                 # noqa: E402
from combkit.draw.landau_art import LanPlate                      # noqa: E402
from combkit.draw.rps_art import RpsPlate                         # noqa: E402
from combkit import dde_core as DC                                # noqa: E402
from combkit import hcore as H                                    # noqa: E402
from combkit import kac as K                                      # noqa: E402
from combkit import landau as L                                   # noqa: E402
from combkit import rps as R                                      # noqa: E402

BOX = (13.2, 6.3)


class KacWalks(KacPlate):
    plate, pal, KEY = 1, "KAC_BRASS", "ex162"
    title = "Persistent Walks"
    sub_tex = r"p=a\Delta t=0.1:\ \text{every path stays inside }|x|\le n"

    def art(self):
        W = K.discrete_walk(60, 60, rng=7)                         # (路徑, 步) 的位置
        assert np.abs(W).max() <= 60 and np.all(np.abs(np.diff(W, axis=1)) == 1)
        n = W.shape[1]
        items = [(np.c_[w, np.arange(n)], self.C(1 + i % 5), 1.4) for i, w in enumerate(W)]
        cone = [(np.array([[-n, n], [0, 0], [n, n]], float), self.C(3), 2.2)]
        self.paths(Frame(at(0, 0), *BOX, (-62, 62, -1, 61)), "walks", items, top=cone)


class LambertRoots(DelayPlate):
    plate, pal, KEY = 2, "DLY_INDIGO", "ex162"
    title = "Branches of Lambert W"
    sub_tex = r"\lambda_k=W_k(r\tau)/\tau,\ r=-1:\ \text{the rightmost pair crosses } \pm i \text{ at } \tau=\pi/2"

    def art(self):
        taus = np.linspace(0.2, 6.0, 240)
        R_ = np.array([DC.malthus_roots(-1.0, t, range(-5, 5)) for t in taus])   # (τ, 分支)
        assert np.max(np.abs(R_ + np.exp(-R_ * taus[:, None]))) < 1e-10        # λ + e^{−λτ} = 0
        lam = DC.malthus_roots(-1.0, math.pi / 2, [0])[0]
        assert abs(lam - 1j) < 1e-12
        items = [(np.c_[R_[:, k].real, R_[:, k].imag], self.C(1 + k % 6), 2.0) for k in range(R_.shape[1])]
        self.paths(Frame(at(0, 0), *BOX, (-3.2, 1.2, -18, 18)), "lw", items,
                   dots=[(np.array([[0.0, 1.0], [0.0, -1.0]]), self.P["ink"], 8.0)])


class Subgroups(HatcherPlate):
    plate, pal, KEY = 3, "HAT_INDIGO", "ex162"
    title = "Index Three Covers"
    sub_tex = r"\text{subgroups of index }n\text{ in }F_2:\ 1,\ 3,\ 13,\ 71"

    def art(self):
        assert [H.subgroup_count(n, "enum") for n in (1, 2, 3, 4)] == [1, 3, 13, 71] == [H.subgroup_count(n, "hall") for n in (1, 2, 3, 4)]
        pairs = H.transitive_pairs(3)
        pts = np.array([[math.cos(math.pi / 2 + 2 * math.pi * i / 3), math.sin(math.pi / 2 + 2 * math.pi * i / 3)] for i in range(3)])
        items = []
        for k, (a, b) in enumerate(pairs[:12]):
            c = np.array([-7.5 + 3.0 * (k % 6), 1.7 - 3.6 * (k // 6)])
            for perm, col, bend in ((a, self.C(1), 0.25), (b, self.C(2), -0.25)):
                for i in range(3):
                    p, q = c + pts[i], c + pts[perm[i]]
                    if i == perm[i]:
                        u = np.linspace(0, 2 * math.pi, 40)
                        items.append((p + 0.32 * np.c_[np.cos(u), np.sin(u)] + 0.32 * (p - c), col, 1.8))
                    else:
                        m = (p + q) / 2 + bend * np.array([-(q - p)[1], (q - p)[0]])
                        s = np.linspace(0, 1, 30)[:, None]
                        items.append(((1 - s) ** 2 * p + 2 * s * (1 - s) * m + s * s * q, col, 1.8))
        self.paths(Frame(at(0, 0), *BOX, (-9.4, 9.4, -3.0, 3.0)), "cov", items)


class LowestLevel(LanPlate):
    plate, pal, KEY = 4, "LAN_AURORA", "ex162"
    title = "Rings of the Lowest Landau Level"
    sub_tex = r"\psi_M\propto w^Me^{-|w|^2/4l_B^2}:\ |\psi_M|^2\text{ peaks at }r=\sqrt{2M}\,l_B"

    def art(self):
        r = np.linspace(0, 9, 2001)
        items = []
        for M in range(0, 31):
            d = np.abs(L.lll_state(M, r, 0 * r)) ** 2 * r          # 2πr|ψ|² 的形狀（差一個常數）
            if M:
                assert abs(r[np.argmax(np.abs(L.lll_state(M, r, 0 * r)))] - L.ring_radius(M)) < 0.01
            items.append((np.c_[r, d / d.max() + 0.0], self.C(1 + M % 6), 1.6))
        self.paths(Frame(at(0, 0), *BOX, (-0.2, 9.2, -0.05, 1.08)), "lll", items)


class SimplexOrbits(RpsPlate):
    plate, pal, KEY = 5, "RPS_TERRA", "ex162"
    title = "The Moving Referee"
    sub_tex = r"P^w_{ij}=P_{ij}+\mu(w_i-w_j),\ \mu=0.1:\ H=D(x)+\mu D(w)\text{ is constant}"

    def art(self):
        V = np.array([[0.0, 1.0], [-math.sqrt(3) / 2, -0.5], [math.sqrt(3) / 2, -0.5]])
        items = []
        for k, x0 in enumerate([(0.36, 0.33, 0.31), (0.45, 0.33, 0.22), (0.5, 0.3, 0.2), (0.6, 0.25, 0.15)]):
            t, lx, lw = R.solve(x0=x0, mu=0.1, T=150.0, t_eval=np.linspace(0, 150, 3001))
            x, w = np.exp(lx), np.exp(lw)
            Hs = np.array([R.H(a, b, 0.1) for a, b in zip(x, w)])
            assert np.ptp(Hs) / Hs[0] < 1e-9
            items.append((x @ V - [1.05, 0], self.C(1 + k), 1.8))
            items.append((w @ V + [1.05, 0], self.C(4 + k % 3), 1.2))
        tri = [(np.r_[V, V[:1]] + s, self.P["ink"], 1.6) for s in ([-1.05, 0], [1.05, 0])]
        self.paths(Frame(at(0, 0), *BOX, (-2.3, 2.3, -0.62, 1.08)), "rps", items, top=tri)


if __name__ == "__main__":
    for cls in (KacWalks, LambertRoots, Subgroups, LowestLevel, SimplexOrbits):
        out = f"ex162_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print(out)
