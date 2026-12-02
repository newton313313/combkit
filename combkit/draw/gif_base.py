"""
combkit.draw.gif_base —— 短循環動畫的底座（ManimGL）：一個概念一段，頭尾相接，轉成 GIF 放進網頁（combkit.gifsite）。

做法：`GifScene` 有一個主時鐘 u（0 → 1，線性走 T 秒）；畫面上的一切都是 u 的函數，u 回到起點時畫面也回到起點，所以循環沒有接縫。
    class G01(GifScene):
        T = 8
        def build(self):
            view = View3D(-30, 65, 1.4)
            self.draw(lambda u: AD.mobius_wireframe(view, w=0.7 * (1 - tent(u))))
用 ramp(u, a, b)（在 [a, b] 平滑地 0 → 1）、tent(u)（升、停、降、停）、win(u, a, b)（只在 [a, b] 這一段是 1，頭尾淡入淡出）組出節奏。
"""
import numpy as np
from manimlib import *  # noqa: F401,F403

from combkit.draw.styles import zh


def ramp(u, a, b):
    x = min(max((u - a) / (b - a), 0.0), 1.0)
    return x * x * (3 - 2 * x)


def tent(u, rise=(0.08, 0.42), fall=(0.6, 0.94)):
    return ramp(u, *rise) * (1 - ramp(u, *fall))


def win(u, a, b, edge=0.04):
    return ramp(u, a, a + edge) * (1 - ramp(u, b - edge, b))


class GifScene(Scene):
    T = 8.0

    def construct(self):
        self.u = ValueTracker(0.0)
        self.add(self.u)
        self.build()
        self.play(self.u.animate.set_value(1.0), run_time=self.T, rate_func=linear)

    def build(self):
        raise NotImplementedError

    def U(self) -> float:
        return float(self.u.get_value())

    def draw(self, f):
        """f(u) 回傳這一格的物件（每格重畫）。"""
        m = always_redraw(lambda: f(self.U()))
        self.add(m)
        return m

    def track(self, mob, f):
        """f(mob, u) 改現有的物件（比重畫省）。"""
        mob.add_updater(lambda m: f(m, self.U()))
        self.add(mob)
        return mob

    def label(self, s, pos, size=26, color=WHITE):
        m = zh(s, font_size=size, color=color).move_to(np.array([pos[0], pos[1], 0.0]))
        self.add(m)
        return m

    def tex(self, s, pos, size=36, color=WHITE):
        m = Tex(s, font_size=size).set_color(color).move_to(np.array([pos[0], pos[1], 0.0]))
        self.add(m)
        return m

    def show_in(self, mob, a, b, edge=0.03):
        """mob 只在 u ∈ [a, b] 出現（頭尾用縮放進出，不動原本各部分的不透明度）。"""
        ref = mob.copy()

        def upd(m, u):
            w = win(u, a, b, edge)
            if w < 1e-3:
                m.become(ref.copy().scale(0.001).set_opacity(0))
            else:
                m.become(ref.copy().scale(w))
        return self.track(mob, upd)

    def visible_when(self, mob, cond):
        """cond(u) 為真時 mob 在原位，否則移到畫面外（不改各部分的不透明度，空心、半透明的填色都保留）。"""
        home = mob.get_center().copy()
        return self.track(mob, lambda m, u: m.move_to(home if cond(u) else home + 40 * RIGHT))

    def readout(self, f, pos, name="t", size=32, places=2):
        """畫面上的數字：name = f(u)。"""
        num = DecimalNumber(f(0.0), num_decimal_places=places, font_size=size)
        g = VGroup(Tex(name + "=", font_size=size), num).arrange(RIGHT, buff=0.12).move_to(np.array([pos[0], pos[1], 0.0]))
        self.add(g)
        num.add_updater(lambda m: m.set_value(f(self.U())))
        return g
