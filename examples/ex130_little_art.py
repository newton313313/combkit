"""
範例 130：根之美——z = 0.6 + 0.35i 的「龍」{Σ_{k<20} ±z^k}（Littlewood 多項式的根在 z 附近的樣子），
以及 s_n(nz) = Σ_{k≤n} (nz)^k/k! 的零點（n = 20、40、60）與 Szegő 曲線 |z e^{1−z}| = 1。
輸出 ex130_Dragon.png 與 ex130_Szego.png（960×540）。兩張各約 3–10 秒。
完整的 12 張在 manim\\projects\\art\\littleart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex130_little_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.little_art import *                             # noqa: E402,F401,F403
from combkit import little_forms as LF                            # noqa: E402


class Dragon(LittlePlate):
    plate, pal, title = 1, "SABLE", "The Dragon at z = 0.60 + 0.35i"
    sub_tex = r"\{\textstyle\sum_{k<20}\pm z^k\}"
    KEY = "ex130"

    def art(self):
        P = LF.dragon(0.6 + 0.35j, 20)
        assert len(P) == 2 ** 20
        r = float(np.abs(P).max()) * 1.04
        box = (-r * 16 / 9, r * 16 / 9, -r, r)
        fr = Frame(at(0, 0), 11.0, 11.0 * 9 / 16, box)

        def make(W, H):
            cnt = np.zeros((H, W), np.int64)
            LF.hist_add(cnt, P, box)
            return cnt
        bg, ink = self.P["bg"][0], self.P["ink"]
        self.counts(fr, "dragon", make, [bg, lerp_hex(bg, self.C(1), 0.45), self.C(1), self.C(5), ink], gamma=1.1)


class Szego(LittlePlate):
    plate, pal, title = 2, "NEBULA", "Zeros of Partial Sums of exp"
    sub_tex = r"|ze^{1-z}|=1"
    KEY = "ex130"

    def art(self):
        ink, bg = self.P["ink"], self.P["bg"][0]
        fr = Frame(at(0, 0), 6.0, 6.0, (-0.42, 1.12, -0.77, 0.77))
        C = LF.szego_curve(2000)
        self.add(polyline(fr.to(np.c_[C.real, C.imag]), lerp_hex(ink, bg, 0.4), 1.6))
        for k, n in enumerate((20, 40, 60)):
            R = LF.szego_roots(n)
            assert len(R) == n
            for z in R:
                q = fr.to(np.array([[z.real, z.imag]]))[0]
                self.add(Dot([q[0], q[1], 0], radius=0.04).set_fill(self.C(1 + k), 1))


if __name__ == "__main__":
    for cls in (Dragon, Szego):
        out = f"ex130_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
