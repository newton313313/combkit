"""
範例 208：宙黑體＋三個新模組（sa_levy、clifford_torus、six_circles），一張圖三格，每個記號都是宙黑體的字。
    左：一維自避 Lévy flight（α = 0.7、N = 40）的弧圖：格點照位置排，弧照走的順序連；第 j 個到達的格點標千字文的第 j 個字
        （千字文的字不重複，正好對應「每個格點只踩一次」）。取樣用 sa_levy 的 Markov 鏈（反射 pivot＋重抽一步）。
    中：12 條 Hopf 纖維 θ₁ − θ₂ = c 的球極投影（clifford_torus）：都是半徑 √2 的 Villarceau 圓；越近的字越粗。
    右：六圓定理（six_circles）：A、B、C、A、B、C 六個角上的圓用「壹貳參肆伍陸」排成一圈，第 7 個「柒」就是第 1 個。
輸出 ex208_ZevNewModules.png（960×540）。12 張 4K 範例與理論說明在 manim\\projects\\art\\fontart\\（第五批 40–51、notes\\fontart5_理論.md）。

需要先安裝宙黑體（github.com/chiron-fonts/zev-hei-tc，SIL OFL 1.1，字型檔不隨 combkit 散布）；沒裝時只印訊息、不出圖。

先 assert 再畫：走路自避、纖維投影是半徑 √2 的圓、第 7 個圓的切線長 = 第 1 個。

在 examples/ 資料夾裡執行：
    python ex208_zev_new_modules.py
"""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from numba import njit                                             # noqa: E402
from combkit import font_forms as FF                               # noqa: E402
from combkit import sa_levy as SL, clifford_torus as CT, six_circles as SC   # noqa: E402

if not FF.zev_installed():
    print("Zev Hei TC not installed: no picture")
    sys.exit(0)

QIANZI = "天地玄黃宇宙洪荒日月盈昃辰宿列張寒來暑往秋收冬藏閏餘成歲律呂調陽雲騰致雨露結為霜金生麗水玉出崑岡"
BIG = "壹貳參肆伍陸柒"


@njit(cache=True)
def sa_sample(alpha, N, burn, seed):
    np.random.seed(seed)
    M = 1
    while M < 4 * (N + 1):
        M *= 2
    keys, vals, buf = np.empty(M, np.int64), np.empty(M, np.int64), np.empty(N + 1, np.int64)
    pos = SL._init(N, alpha, keys, vals, M - 1)
    for _ in range(burn):
        SL._attempt(pos, alpha, keys, vals, M - 1, buf)
    return pos


N = 40
pos = sa_sample(0.7, N, 200 * N + 20000, 4)
assert len(set(pos.tolist())) == N + 1 and len(set(QIANZI[:N + 1])) == N + 1
t = np.linspace(0, 2 * np.pi, 400, endpoint=False)
fibers = [CT.stereo(CT.fiber(2 * np.pi * i / 12, t)) for i in range(12)]
for F in fibers:
    assert abs(CT.circle_fit(F)[2] - math.sqrt(2)) < 1e-9
R = SC.numbers()
assert abs(R["d"][6] - R["d"][0]) < 1e-11

from combkit.draw.font_art import ZevPlate, ZevCanvas, render_png   # noqa: E402
from combkit.draw.art_kit import lerp_hex                            # noqa: E402


def view(P, azim=0.5, elev=0.62):
    x, y, z = P[..., 0], P[..., 1], P[..., 2]
    x1, y1 = math.cos(azim) * x - math.sin(azim) * y, math.sin(azim) * x + math.cos(azim) * y
    return x1, z * math.cos(elev) + y1 * math.sin(elev), -y1 * math.cos(elev) + z * math.sin(elev)


class ZevNewModules(ZevPlate):
    pal = "HK_WATERWAYS"
    plate = 208
    title_zh = "自避、纖維、六個圓"
    title_en = "sa_levy · clifford_torus · six_circles, every mark a Zev Hei character"

    def art(self):
        cv = ZevCanvas()
        # 左：弧圖
        rank = np.argsort(np.argsort(pos))
        X = -6.6 + rank * (4.0 / N)
        span = np.abs(np.diff(X))
        k = 2.2 / np.sqrt(span.max())

        def arcs(d, Pp, kk):
            for j in range(1, N + 1):
                c, r = (X[j - 1] + X[j]) / 2, abs(X[j] - X[j - 1]) / 2
                h = np.sqrt(2 * r) * k * (1 if j % 2 else -1)
                a = np.linspace(0, np.pi, 40)
                d.line([Pp(c + r * np.cos(u), 0.6 + h * np.sin(u)) for u in a],
                       fill=lerp_hex(self.C(0), self.C(4), j / N), width=max(1, int(kk * 0.008)))
        cv.shapes(arcs, alpha=0.6)
        for j in range(N + 1):
            cv.text(QIANZI[j], X[j], 0.6, 0.1, self.P["ink"] if j == 0 else lerp_hex(self.C(0), self.C(4), j / N), 1.0,
                    wght=900 if j == 0 else 400)
        # 中：Hopf 纖維
        items = []
        for i, F in enumerate(fibers):
            x, y, dd = view(F)
            for n in range(0, len(t), 8):
                items.append((dd[n], QIANZI[i], 0.1 + 0.85 * x[n], 0.5 + 0.85 * y[n], lerp_hex(self.C(0), self.C(6), i / 11)))
        lo, hi = min(it[0] for it in items), max(it[0] for it in items)
        for dd, ch, x, y, col in sorted(items):
            u = (dd - lo) / (hi - lo)
            cv.text(ch, x, y, 0.11, col, 0.3 + 0.7 * u, wght=int(50 * round((200 + 700 * u) / 50)))
        # 右：六圓
        T, d = R["T"], R["d"]
        s, off = 0.6, np.array([2.5, -1.6])
        V = [off + s * p for p in T["P"]]
        cv.shapes(lambda dr, Pp, kk: dr.line([Pp(*V[i]) for i in (0, 1, 2, 0)], fill=self.P["ink"], width=int(kk * 0.01)), 0.8)
        for i in range(7):
            O, r = SC.corner_circle(T, SC.ORDER[i], d[i])
            O, r = off + s * O, s * r * (0.8 if i == 6 else 1.0)
            n = max(6, int(2 * math.pi * r / 0.12))
            for m in range(n):
                a = 2 * math.pi * m / n
                cv.text(BIG[i], O[0] + r * math.cos(a), O[1] + r * math.sin(a), 0.1, self.C(i % 4), 0.95 if i < 6 else 0.6,
                        wght=700 if i < 6 else 300, angle=math.degrees(a) - 90)
        self.add(cv.mob("ex208"))


out = Path(__file__).with_name("ex208_ZevNewModules.png")
render_png(ZevNewModules, (960, 540), out)
print("wrote", out.name)
