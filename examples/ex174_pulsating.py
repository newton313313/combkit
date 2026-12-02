"""
範例 174：會脹縮的粒子（Zhang & Fodor, Pulsating Active Matter, PRL 131, 238302, 2023）。
左：一盒 600 顆粒子（ρ0 = 1.4、ε = 10，參數是 pulsating_am 系列自訂的值），從亂相位跑 6 圈，看同步長出來（r 由小變大）；
右上：相位色環與指針、下：半徑 σ0(1+λ sinθ)/(1+λ) 的單顆粒子（λ = 0.2 放大示意）。
數字：兩顆 Kuramoto（ε = 1）相差 120° 在 t = 0.5 剩 65.0°；搓衣板 θ̇ = 1 − 0.9 cosθ 的週期 14.415。
先算、assert、再畫。完整的八幕動畫在 manim\\projects\\pulsating_am\\codes\\scenes\\（P01–P08）。

試渲染（在 combkit\\ 裡執行）：
    python tools/render_check.py examples/ex174_pulsating.py PulsatingBox --tile 480
"""
import math
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *  # noqa: E402,F401,F403

from combkit import pulsating as P                                # noqa: E402
from combkit import pulsating_raster as PR                        # noqa: E402
from combkit.draw import pulsating_draw as PD                     # noqa: E402
from combkit.draw.fulton_draw import assert_in_frame              # noqa: E402


def simulate():
    p = P.params(1.4, 10.0)
    st = P.init_state(p, 600, seed=1, relax_steps=1500)
    o = P.run(p, st, t_end=6 * 2 * math.pi, sample_dt=2 * math.pi / 4, obs_dt=0.05, seed=2)
    return p, o


class PulsatingBox(Scene):
    def construct(self):
        assert abs(math.degrees(P.kuramoto_pair(2 * math.pi / 3, 1.0, 0.5)) - 65.0) < 0.05
        assert abs(P.adler_period(1.0, 0.9) - 14.415) < 1e-3
        p, o = simulate()
        r0, r1 = float(o["r"][0]), float(o["r"][-1])
        assert r0 < 0.2 and r1 > 0.9, (r0, r1)                    # 亂相位 → 同步
        tmp = Path(tempfile.gettempdir())
        paths = []
        for k in range(len(o["t_frame"])):
            th = o["theta"][k]
            img = PR.particles(o["x"][k], o["y"][k], th, o["L"], P.sigma(th, p), size=480)
            f = tmp / f"ex174_{k}.png"
            img.convert("RGB").save(f)
            paths.append(f)
        box = Group(*[ImageMobject(str(f), height=4.8) for f in paths]).to_edge(LEFT, buff=0.7).shift(0.4 * UP)
        for im in box[1:]:
            im.set_opacity(0)
        th = ValueTracker(0.0)
        wheel = PD.phase_wheel(1.0).move_to(3.6 * RIGHT + 1.4 * UP)
        ptr = PD.wheel_pointer(wheel, th)
        disc = PD.breathing_disc(th, r0=0.75, lam=0.2, center=3.6 * RIGHT + 1.6 * DOWN)
        lab = Tex(r"r=" + f"{r0:.2f}", font_size=40).next_to(box, DOWN, buff=0.2)
        assert_in_frame(box, wheel, disc, lab)
        self.add(box, wheel, ptr, disc, lab)
        for k in range(1, len(paths)):
            rk = float(o["r"][int(round(o["t_frame"][k] / 0.05))])
            new = Tex(r"r=" + f"{rk:.2f}", font_size=40).move_to(lab)
            self.play(box[k].animate.set_opacity(1), box[k - 1].animate.set_opacity(0),
                      th.animate.increment_value(TAU / 4), Transform(lab, new), run_time=0.5, rate_func=linear)
        self.wait(0.5)
