"""
範例 142：雨世界（Rain World）區域地圖的第二批 10 個調色盤（RAIN2：原作的 Farm Arrays、The Exterior，
Downpour 的 The Rot、Rubicon、Looks to the Moon，Watcher 的 Signal Spires、Stormy Coast、Coral Caves、Ancient Urban、
Decaying Tunnels；combkit/draw/rain_pal.py）。畫法和 ex141 一樣（從 ex141_rain_pal 借 RegionMap）。
輸出：
    ex142_swatches.png      第二批的色票表（1920×1080，PIL 直接畫，不經 manimgl）
    ex142_RW_*.png          每個調色盤一張程序產生的區域地圖（960×540，每張約 2–4 秒）
    ex142_sheet.png         10 張地圖的接觸表
    ex142_all_swatches.png  20 個調色盤的總色票表

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex142_rain_pal2.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))         # 借用同資料夾的 ex141_rain_pal
from ex141_rain_pal import *                                      # noqa: E402,F401,F403  （含 combkit.draw.orbit_art 的一切）
from ex141_rain_pal import RegionMap, RP                          # noqa: E402


def plate_for2(i, name):
    R = RP.RAIN_REGIONS[name]
    return type(name, (RegionMap,), dict(plate=i + 1, pal=name, title=R["region"], KEY="ex142",
                                         sub_tex=r"\text{palette " + name.replace("_", r"\_") + "}", seed=10 + i))


if __name__ == "__main__":
    print("wrote", RP.swatch_sheet("ex142_swatches.png", RP.RAIN2))
    print("wrote", RP.swatch_sheet("ex142_all_swatches.png", RP.RAIN, h=1440))
    outs = []
    for i, name in enumerate(RP.RAIN2):
        out = f"ex142_{name}.png"
        render_png(plate_for2(i, name), (960, 540), out)
        outs.append(out)
        print("wrote", out)
    contact_sheet(outs, "ex142_sheet.png", cols=5, tw=480, th=270)
    print("wrote ex142_sheet.png")
