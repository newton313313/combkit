"""
範例 177：apostolart 第四批（Apostol《Mathematical Analysis》第 5 章，導數）——
習題 5.12 的曲線 (g(t), f(t))：26 條切線（seg_in_box，斜率 f′/g′ = t）包出曲線，尖點在 t* = (3 + √33)/12 ≈ 0.7287；
以及 §5.16 的例子（Cauchy–Riemann 在 0 成立卻不可微）：差商 f(z)/z 隨方向 θ 畫出圓心 ¾(1 + i)、半徑 √2/4 的圓（書外的觀察）。
輸出 ex177_CuspEnvelope.png 與 ex177_QuotientCircle.png（960×540）。兩張各約 3–10 秒。
完整的 10 張（31–40）在 manim\\projects\\art\\apostolart\\codes\\art\\plates5.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex177_apostol_deriv_art.py
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.apostol_art import *                            # noqa: E402,F401,F403
from combkit import deriv_forms as DF                             # noqa: E402


class CuspEnvelope(ApostolPlate):
    plate, pal = 1, "DERIV_CREAM"
    title = "The Curve Behind Cauchy's Mean Value"
    sub_tex = r"f'(t)=t\,g'(t),\qquad t^*=\tfrac{3+\sqrt{33}}{12}"
    KEY = "ex177"

    def art(self):
        assert abs(DF.dg512(DF.T_CUSP)) < 1e-12 and abs(DF.df512(DF.T_CUSP)) < 1e-12
        ink, bg = self.P["ink"], self.P["bg"][0]
        t = np.linspace(-0.3, 1.1, 1500)
        C = np.c_[DF.g512(t), DF.f512(t)]
        fr = box_frame((C[:, 0].min() - 0.1, C[:, 0].max() + 0.1), (C[:, 1].min() - 0.1, C[:, 1].max() + 0.1))
        stops = [self.C(2), self.C(5), self.C(1), self.C(3)]
        items = []
        for s in [j / 25 for j in range(26)]:
            seg = seg_in_box((DF.g512(s), DF.f512(s)), s, fr.box)          # 切線斜率 f′/g′ = s
            if seg is not None:
                items.append((seg, lerp_hex(bg, stops[min(3, int(s * 3.999))], 0.5), 1.4))
        tm = np.linspace(0, 1, 800)
        top = ramp_items(np.c_[DF.g512(tm), DF.f512(tm)], stops, k=40, w=4.0)
        cx, cy = DF.cusp37()
        self.paths(fr, "cusp", items=items, top=top, rings=[((cx, cy), 0.03, bg, ink, 2.6)])


class QuotientCircle(ApostolPlate):
    plate, pal = 2, "DERIV_DUSK"
    title = "Cauchy-Riemann: Necessary, Not Enough"
    sub_tex = r"\frac{f(z)}{z}=\tfrac34(1+i)+\tfrac{\sqrt2}{4}e^{i(\pi/4-4\theta)}"
    KEY = "ex177"

    def art(self):
        ink, bg = self.P["ink"], self.P["bg"][0]
        th = np.linspace(0, math.pi / 2, 600)
        Q = np.array([DF.ex_quot(v) for v in th])
        assert np.allclose(np.abs(Q - DF.QUOT_CENTER), DF.QUOT_RADIUS, atol=1e-12)
        fr = box_frame((-0.1, 1.5), (-0.1, 1.5))
        stops = [self.C(2), self.C(5), self.C(1), self.C(3), self.C(2)]
        axes = clip_rect(np.array([[-0.1, 0], [1.5, 0]]), fr.box) + clip_rect(np.array([[0, -0.1], [0, 1.5]]), fr.box)
        items = [(P, lerp_hex(bg, ink, 0.35), 1.4) for P in axes]
        items += ramp_items(np.c_[Q.real, Q.imag], stops, k=60, w=4.0)
        dots = [(np.array([[1.0, 1.0]]), ink, 8.0), (np.array([[0.5, 0.5]]), self.C(1), 8.0)]
        self.paths(fr, "quot", items=items, dots=dots)


if __name__ == "__main__":
    for cls in (CuspEnvelope, QuotientCircle):
        out = f"ex177_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
