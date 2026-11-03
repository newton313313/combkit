"""
範例 48：沒有瓶頸的塞車（Sugiyama 2008 的環形道路；sugiyama_ring 的 S01、S09）

`combkit.ring_ovm`：含車長與反應延遲的 Optimal Velocity Model（延遲微分方程 τ v' = V(s(t−τ_r)) − v），
主設定 N = 22、L = 230 m、τ = 0.15 s、τ_r = 0.3 s。先算、assert，再畫：
    均勻車速 V(L/N) = 30 km/h；N = 22 的無延遲門檻 1/(1+cos(2π/22)) = 0.51034；
    飽和塞車波速 ≈ −18.5 km/h，而且 Newell 關係 −h_jam/Δt 給出同一個值（差 < 0.1 km/h）。
`combkit.draw.ring_draw`：RingRoad、CarSet（顏色＝車速）、SimClock（播放模擬）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    manimgl ex48_sugiyama_ring.py SugiyamaRingExample
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）

from manimlib import *

from combkit import ring_ovm as RO
from combkit.draw import ring_draw as RD
from combkit.draw.fulton_draw import assert_in_frame
from combkit.draw.scene_base import ChuScene


def check():
    S = RO.screen_numbers()
    assert f"{S['v0_kmh']:.1f}" == "30.0" and f"{S['thr_N22']:.5f}" == "0.51034"
    assert f"{S['wave_main_kmh']:.1f}" == "-18.5" and abs(S["newell_main_kmh"] - S["wave_main_kmh"]) < 0.1
    return S


class SugiyamaRingExample(ChuScene):
    def construct(self):
        S = check()
        self.show_header("範例 48  環形道路的自發塞車")
        sim = RO.run()
        ring = RD.RingRoad(center=LEFT * 3, radius=2.3)
        cars = RD.CarSet(ring, n=S["N"], style="car")
        clock = RD.SimClock(sim, cars)
        info = VGroup(
            Tex(r"V(L/N)=" + f"{S['v0_kmh']:.0f}" + r"\ \mathrm{km/h}", font_size=34),
            Tex(r"c=" + f"{S['wave_main_kmh']:.1f}" + r"\ \mathrm{km/h}", font_size=34),
            Tex(r"-h_{\mathrm{jam}}/\Delta t=" + f"{S['newell_main_kmh']:.1f}" + r"\ \mathrm{km/h}", font_size=34),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.35).move_to(RIGHT * 3.2)
        assert_in_frame(ring, info)
        self.add(ring, cars)
        self.say("22 台車，只推第 1 台 5 公分")
        clock.play(self, 60.0, run_time=5)
        self.play(FadeIn(info[:2]))
        self.say("塞車團往後退：Newell 關係給出同一個波速")
        clock.play(self, 160.0, run_time=6)
        self.play(FadeIn(info[2]))
        self.wait(1.0)
