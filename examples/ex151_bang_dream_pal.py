"""
範例 151：BanG Dream!（MyGO!!!!!、Ave Mujica）的 40 個調色盤（combkit/draw/bang_dream_pal.py）：
10 位角色便服＋舞台服 20 個（BD），同樂團兩人一組的便服混色 20 個（BD_MIX）。
畫法和 ex141 一樣（從 ex141_rain_pal 借 RegionMap）。
輸出：
    ex151_swatches.png      BD 20 個調色盤的色票表（1920×1600，PIL 直接畫，不經 manimgl）
    ex151_mix_swatches.png  BD_MIX 20 個的色票表
    ex151_BD_*.png          每個調色盤一張程序產生的區域地圖（960×540，每張約 2–4 秒；共 40 張）
    ex151_sheet.png         BD 20 張地圖的接觸表
    ex151_mix_sheet.png     BD_MIX 20 張地圖的接觸表
地圖是程序產生的（房間樹＋幾條回路）；顏色取自角色立繪。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex151_bang_dream_pal.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))         # 借用同資料夾的 ex141_rain_pal
from ex141_rain_pal import *                                      # noqa: E402,F401,F403  （含 combkit.draw.orbit_art 的一切）
from ex141_rain_pal import RegionMap                              # noqa: E402
from combkit.draw import bang_dream_pal as BP                     # noqa: E402


def plate_for(i, name):
    if name in BP.BD_OUTFITS:
        A = BP.BD_OUTFITS[name]
        title = f"{A['character']}  {A['outfit']}"
    else:
        title = " x ".join(BP.BD_MIXES[name]["pair"])
    return type(name, (RegionMap,), dict(plate=i + 1, pal=name, title=title, KEY="ex151",
                                         sub_tex=r"\text{palette " + name.replace("_", r"\_") + "}", seed=120 + i))


if __name__ == "__main__":
    BP.check()
    print("wrote", BP.swatch_sheet("ex151_swatches.png"))
    print("wrote", BP.swatch_sheet("ex151_mix_swatches.png", BP.BD_MIX))
    for names, sheet, i0 in ((BP.BD, "ex151_sheet.png", 0), (BP.BD_MIX, "ex151_mix_sheet.png", 20)):
        outs = []
        for i, name in enumerate(names):
            out = f"ex151_{name}.png"
            render_png(plate_for(i0 + i, name), (960, 540), out)
            outs.append(out)
            print("wrote", out)
        contact_sheet(outs, sheet, cols=5, tw=480, th=270)
        print("wrote", sheet)
