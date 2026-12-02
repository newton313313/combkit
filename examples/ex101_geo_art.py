"""
範例 101：測地線之花——單位球從一點射出的大圓（球面依到 p 的距離分 12 圈上色、依朝向分階變淡，
被擋住的線段不畫），以及雙曲上半平面從 i 射出的測地線（半圓）和以 i 為心的測地圓（歐氏圓，圓心往上偏）。
輸出 ex101_Rose.png 與 ex101_Bloom.png（960×540）。完整的 12 張在
manim\\projects\\art\\geoart\\codes\\art\\plates.py。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex101_geo_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                # noqa: E402

from combkit import dg_core as DG                                 # noqa: E402
from combkit import geo_forms as GF                               # noqa: E402
from combkit.draw.geo_art import *                                # noqa: E402,F401,F403


class Rose(GeoPlate):
    plate, pal, title = 1, "PLUM", "All Roads Meet Again"
    sub_tex = r"\exp_p(\pi v)=-p"

    def art(self):
        p = np.array([0.0, 0.0, 1.0])
        R = DG.rot_axis([1.0, 1.0, 0.0], 0.75)                    # p 轉到左上前方
        rad, c = 2.95, at(0)
        BG = hexrgb(self.P["bg"][0]).astype(np.float32)
        bands = rgbs([lerp_hex(self.C(1), self.C(3), k / 11) for k in range(12)])
        ras = Raster((c[0] - rad, c[1] - rad, c[0] + rad, c[1] + rad), self.P["bg"][0])
        m, W, nz = sphere_hits(ras, R, rad, c)
        b = np.minimum((np.arccos(np.clip(W @ p, -1, 1)) / (np.pi / 12)).astype(int), 11)
        base = np.where((b % 2 == 1)[:, None], mix(bands[b], BG, 0.28), bands[b])
        ras.paint(m, shade_rgb(base, nz, BG, 4, 0.5), z=nz)
        path = ras.save(self.cache("rose"))
        self.add(ras.mob(self, path))
        for P3 in GF.sphere_fan(p, np.linspace(0, 2 * np.pi, 24, endpoint=False), np.linspace(0, np.pi, 400)):
            for P in runs(ras, P3, R, rad, c, tol=0.02):
                self.add(polyline(P, self.C(0), 1.4, opacity=0.9))


class Bloom(GeoPlate):
    plate, pal, title = 2, "MARINE", "Half-Plane Bloom"
    sub_tex = r"\cosh d=1+\frac{|p-q|^2}{2\,y_p\,y_q}"

    def art(self):
        s, y0 = 1.27, BOX_Y - BOX_H / 2
        for k, rho in enumerate([0.25 * j for j in range(7, 0, -1)]):
            cc, rr = DG.hp_circle(GF.HP_P, rho)
            col = self.C(1 + k % 3)
            self.add(Circle(radius=rr * s).move_to([cc[0] * s, y0 + cc[1] * s, 0]).set_fill(col, 1).set_stroke(width=0))
        box = (-BOX_W / 2, y0, BOX_W / 2, y0 + BOX_H)
        for psi in np.linspace(0, 2 * np.pi, 32, endpoint=False) + np.pi / 32:
            Q = GF.hp_ray(GF.HP_P, psi, np.linspace(0, 4.5, 600))
            for P in chart_runs(np.c_[Q[:, 0] * s, y0 + Q[:, 1] * s], box, jump=2.0):
                self.add(polyline(P, self.C(0), 1.2, opacity=0.8))
        mask_outside(self, *box)


if __name__ == "__main__":
    for cls in (Rose, Bloom):
        out = f"ex101_{cls.__name__}.png"
        render_png(cls, (960, 540), out)
        print("wrote", out)
