"""
範例 150：使用者給的 12 張配色卡與 18 張圖做成的 30 個調色盤（RUSTIC_EARTHLINE … CIRCUMCIRCLE；combkit/draw/swatch_pal.py）。
畫法和 ex141 一樣（從 ex141_rain_pal 借 RegionMap）。
輸出：
    ex150_swatches.png      27 個調色盤的色票表（1920×1700，PIL 直接畫，不經 manimgl）
    ex150_<名稱>.png          每個調色盤一張程序產生的區域地圖（960×540，每張約 2–4 秒）
    ex150_sheet.png         27 張地圖的接觸表
地圖是程序產生的（房間樹＋幾條回路），不是遊戲裡的地圖；顏色取自配色卡。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex150_swatch_pal.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))         # 借用同資料夾的 ex141_rain_pal
from ex141_rain_pal import *                                      # noqa: E402,F401,F403  （含 combkit.draw.orbit_art 的一切）
from ex141_rain_pal import RegionMap                              # noqa: E402
from combkit.draw import swatch_pal as BP                             # noqa: E402


def plate_for(i, name):
    A = BP.SW_CARDS[name]
    return type(name, (RegionMap,), dict(plate=i + 1, pal=name, title=A['title'], KEY="ex150",
                                         sub_tex=r"\text{palette " + name.replace("_", r"\_") + "}", seed=100 + i))


if __name__ == "__main__":
    BP.check()
    print("wrote", BP.swatch_sheet("ex150_swatches.png"))
    outs = []
    for i, name in enumerate(BP.SW):
        out = f"ex150_{name}.png"
        render_png(plate_for(i, name), (960, 540), out)
        outs.append(out)
        print("wrote", out)
    contact_sheet(outs, "ex150_sheet.png", cols=5, tw=480, th=270)
    print("wrote ex150_sheet.png")
