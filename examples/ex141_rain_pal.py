"""
範例 141：雨世界（Rain World）區域地圖的第一批 10 個調色盤（RAIN1；第二批見 ex142）（combkit/draw/rain_pal.py）。
輸出：
    ex141_swatches.png      10 個調色盤的色票表（1920×1080，PIL 直接畫，不經 manimgl）
    ex141_RW_*.png          每個調色盤一張「程序產生的區域地圖」（960×540，每張約 2–3 秒）
    ex141_sheet.png         10 張地圖的接觸表
地圖是程序產生的（房間樹＋幾條回路），不是遊戲裡的地圖；只有顏色取自各區域地圖。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex141_rain_pal.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.orbit_art import *                              # noqa: E402,F401,F403
from combkit.draw import rain_pal as RP                           # noqa: E402

W, H = 26, 12
_ASPECT = 13.2 / 6.29


class RegionMap(OrbitPlate):
    plate, pal = 1, "RW_OUTSKIRTS"
    title = "Outskirts"
    sub_tex = r"\text{palette RW\_OUTSKIRTS}"
    KEY = "ex141"
    seed = 0

    def art(self):
        m = RP.region_map(self.seed, W=W, H=H)
        bg, ink = self.P["bg"][0], self.P["ink"]
        g = np.random.default_rng(self.seed + 7)
        items = [(np.array([p, q]), lerp_hex(bg, self.C(0), 0.7), 5.0) for p, q in m["links"]]
        polys = []
        for x0, y0, x1, y1, kind in m["rooms"]:
            P = np.array([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
            if kind == 1:                                   # 大廳：主色、亮邊
                fill = self.C(1) if g.random() < 0.3 else lerp_hex(self.C(0), self.C(1), 0.25 * g.random())
                edge = self.C(1)
            elif kind == 2:                                 # 庇護所：點綴色
                fill, edge = self.C(3), ink
            elif kind == 3:                                 # 閘門：字色
                fill, edge = ink, self.C(0)
            else:                                           # 一般房間：主色的深淺
                fill, edge = lerp_hex(self.C(2), self.C(0), g.random()), lerp_hex(bg, self.C(1), 0.75)
            polys.append((P, fill, edge, 2.0))
        ww = (H + 1.6) * _ASPECT                            # 上下各留 0.8 格
        self.paths(Frame(at(0, 0), 13.2, 6.29, (W / 2 - ww / 2, W / 2 + ww / 2, -0.8, H + 0.8)), f"rmap{self.seed}", items, polys)


def plate_for(i, name):
    R = RP.RAIN_REGIONS[name]
    return type(name, (RegionMap,), dict(plate=i + 1, pal=name, title=R["region"],
                                         sub_tex=r"\text{palette " + name.replace("_", r"\_") + "}", seed=i))


if __name__ == "__main__":
    print("wrote", RP.swatch_sheet("ex141_swatches.png", RP.RAIN1))
    outs = []
    for i, name in enumerate(RP.RAIN1):
        out = f"ex141_{name}.png"
        render_png(plate_for(i, name), (960, 540), out)
        outs.append(out)
        print("wrote", out)
    contact_sheet(outs, "ex141_sheet.png", cols=5, tw=480, th=270)
    print("wrote ex141_sheet.png")
