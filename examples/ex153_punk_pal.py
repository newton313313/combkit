"""
範例 153：6 種龐克美學（cyber、steam、atom、diesel、tao、bronze）的演示用調色盤（combkit/draw/punk_pal.py）。
畫法和 ex141 一樣（從 ex141_rain_pal 借 RegionMap）。
輸出：
    ex153_swatches.png      6 個調色盤的色票表（1920×960，PIL 直接畫，不經 manimgl）
    ex153_<名稱>.png          每個調色盤一張程序產生的區域地圖（960×540，每張約 2–4 秒）
    ex153_sheet.png         6 張地圖的接觸表
地圖是程序產生的（房間樹＋幾條回路）；顏色依各龐克風格配。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex153_punk_pal.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))         # 借用同資料夾的 ex141_rain_pal
from ex141_rain_pal import *                                      # noqa: E402,F401,F403  （含 combkit.draw.orbit_art 的一切）
from ex141_rain_pal import RegionMap                              # noqa: E402
from combkit.draw import punk_pal as BP                          # noqa: E402


def plate_for(i, name):
    A = BP.PUNK_CARDS[name]
    return type(name, (RegionMap,), dict(plate=i + 1, pal=name, title=A['genre'], KEY="ex153",
                                         sub_tex=r"\text{palette " + name.replace("_", r"\_") + "}", seed=170 + i))


if __name__ == "__main__":
    BP.check()
    print("wrote", BP.swatch_sheet("ex153_swatches.png"))
    outs = []
    for i, name in enumerate(BP.PUNK):
        out = f"ex153_{name}.png"
        render_png(plate_for(i, name), (960, 540), out)
        outs.append(out)
        print("wrote", out)
    contact_sheet(outs, "ex153_sheet.png", cols=3, tw=480, th=270)
    print("wrote ex153_sheet.png")
