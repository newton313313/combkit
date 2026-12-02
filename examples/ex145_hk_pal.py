"""
範例 145：空洞騎士（Hollow Knight）19 個區域的調色盤（HK_ABYSS … HK_PALACE；combkit/draw/hk_pal.py）。
畫法和 ex141 一樣（從 ex141_rain_pal 借 RegionMap）。
輸出：
    ex145_swatches.png      19 個調色盤的色票表（1920×1440，PIL 直接畫，不經 manimgl）
    ex145_HK_*.png          每個調色盤一張程序產生的區域地圖（960×540，每張約 2–4 秒）
    ex145_sheet.png         19 張地圖的接觸表
地圖是程序產生的（房間樹＋幾條回路），不是遊戲裡的地圖；只有顏色取自各區域的 wiki 地圖（Godhome、White Palace 取自截圖）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex145_hk_pal.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))         # 借用同資料夾的 ex141_rain_pal
from ex141_rain_pal import *                                      # noqa: E402,F401,F403  （含 combkit.draw.orbit_art 的一切）
from ex141_rain_pal import RegionMap                              # noqa: E402
from combkit.draw import hk_pal as HP                             # noqa: E402


def plate_for(i, name):
    A = HP.HK_AREAS[name]
    return type(name, (RegionMap,), dict(plate=i + 1, pal=name, title=A["area"], KEY="ex145",
                                         sub_tex=r"\text{palette " + name.replace("_", r"\_") + "}", seed=30 + i))


if __name__ == "__main__":
    HP.check()
    print("wrote", HP.swatch_sheet("ex145_swatches.png", h=1440))
    outs = []
    for i, name in enumerate(HP.HK):
        out = f"ex145_{name}.png"
        render_png(plate_for(i, name), (960, 540), out)
        outs.append(out)
        print("wrote", out)
    contact_sheet(outs, "ex145_sheet.png", cols=5, tw=480, th=270)
    print("wrote ex145_sheet.png")
