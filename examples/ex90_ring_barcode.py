"""
範例 90：環形道路塞車的時空條碼（jamcode 的做法）——ring_barcode 把 ring_ovm 的模擬整理成「位置 × 時間」的車速陣列，
ring_art 把陣列上色成平面色帶。先算、assert，再畫。這裡畫兩張：22 輛車、230 m 的環，540 秒的時空圖（6 階色帶，
塞車帶以 −18.5 km/h 往後退），與 88 輛車、隨機起點的一個早晨，跟著波走（x − ct）時塞車團站成 12 條直的黑槓。
輸出 ex90_*.png（960×540；改 RES 可出 4K）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex90_ring_barcode.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit import ring_barcode as RB                            # noqa: E402
from combkit import ring_ovm as RO                                # noqa: E402
from combkit.draw.ring_art import *                               # noqa: E402

RES = (960, 540)


class Barcode(RingPlate):
    plate, pal = 1, "SIGNAL"
    title = "Twenty-Two Cars, Two Jams"
    sub_tex = r"N=22,\ L=230\ \mathrm{m},\ c=-18.5\ \mathrm{km/h}"

    def art(self):
        S = RB.numbers()
        assert S["N"] == 22 and S["jams_main"] == 2 and f"{S['c_main_kmh']:.1f}" == "-18.5"
        F = RB.speed_field(RB.sim(RB.MAIN), *px(BOX_W, BOX_H))
        stops = [self.C(0), self.C(1), self.C(2), "#EAE2D0"]
        self.add(self.image(field_png(F, stops, self.cache("f"), 0, F.max(), bands=6), BOX_W, BOX_H, at(0)))


class StopAndGo(RingPlate):
    plate, pal = 2, "SIGNAL"
    title = "Stop and Go"
    sub_tex = r"N=88,\ 12\ \mathrm{jams},\ x-ct"

    def art(self):
        S = RB.numbers()
        assert S["mornings"][1] == 12
        s = RB.sim(RB.morning(2), 600.0)
        w, h = 10.4, 5.2
        W, H = px(w, h)
        F = RB.speed_field(s, H, W, 150.0, 600.0, frame=S["mornings_c_kmh"][1] / RO.KMH)[::-1].T   # 時間往下、位置往右
        B = (F < RO.jam_speed_threshold(s)).astype(float)
        last = B[-1] > 0
        assert int(np.sum(last & ~np.roll(last, 1))) == 12
        self.add(self.image(field_png(B, ["#FFFFFF", self.C(0)], self.cache("f"), 0, 1, bands=2), w, h, at(0)))


if __name__ == "__main__":
    outs = []
    for cls in (Barcode, StopAndGo):
        out = Path(f"ex90_{cls.__name__}.png")
        render_png(cls, RES, out)
        outs.append(out)
        print("wrote", out)
    contact_sheet(outs, Path("ex90_sheet.png"), cols=2)
    print("wrote ex90_sheet.png")
