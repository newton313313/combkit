"""
範例 149：Portal 2 八張代表地圖的調色盤（P2_VAULT … P2_COOP；combkit/draw/p2_pal.py）。
畫法和 ex141 一樣（從 ex141_rain_pal 借 RegionMap）。
輸出：
    ex149_swatches.png      8 個調色盤的色票表（1920×1080，PIL 直接畫，不經 manimgl）
    ex149_P2_*.png          每個調色盤一張程序產生的區域地圖（960×540，每張約 2–4 秒）
    ex149_sheet.png         8 張地圖的接觸表
地圖是程序產生的（房間樹＋幾條回路），不是遊戲裡的地圖；只有顏色取自各地圖的截圖。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex149_p2_pal.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))         # 借用同資料夾的 ex141_rain_pal
from ex141_rain_pal import *                                      # noqa: E402,F401,F403  （含 combkit.draw.orbit_art 的一切）
from ex141_rain_pal import RegionMap                              # noqa: E402
from combkit.draw import p2_pal as BP                             # noqa: E402


def plate_for(i, name):
    A = BP.P2_MAPS[name]
    return type(name, (RegionMap,), dict(plate=i + 1, pal=name, title=A['map'], KEY="ex149",
                                         sub_tex=r"\text{palette " + name.replace("_", r"\_") + "}", seed=80 + i))


if __name__ == "__main__":
    BP.check()
    print("wrote", BP.swatch_sheet("ex149_swatches.png"))
    outs = []
    for i, name in enumerate(BP.P2):
        out = f"ex149_{name}.png"
        render_png(plate_for(i, name), (960, 540), out)
        outs.append(out)
        print("wrote", out)
    contact_sheet(outs, "ex149_sheet.png", cols=4, tw=480, th=270)
    print("wrote ex149_sheet.png")
