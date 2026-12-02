"""
範例 165：球形兔子（combkit/draw/bunny.py，荷蘭兔花色）——正面、側面、上方各一張，再加一張換成蝙蝠耳朵
（ears="bat"），並排成一張圖。輸出 ex165_Bunny.png（2560×360，約 15 秒）。14 秒的短片在
manim\\projects\\art\\bunny\\（codes\\scenes.py、videos\\BunnyBall.mp4）。

先算、assert，再畫：
  * 花紋左右對稱；白鼻樑在正前方、眼罩在眼睛的方向（check()）；
  * 每個角度都畫得出東西；倒影用一半密度的網格，面數約為本體的 15%–60%；
  * 閉眼時眼睛的面還在、但壓扁到原本高度的 7%；
  * 蝙蝠耳朵正面看得到膜上的橫紋（線段），耳尖比頭頂高。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex165_bunny.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                 # noqa: E402
from PIL import Image                                              # noqa: E402
from manimlib import Scene                                         # noqa: E402

from combkit.draw.bunny import Bunny, Room, check                 # noqa: E402
from combkit.draw.art_kit import render_png                       # noqa: E402

check(verbose=False)
VIEWS = [("front", dict()), ("side", dict(cam_yaw=0.8)), ("above", dict(cam_pitch=0.45, cam_yaw=-0.35)),
         ("bat", dict(ears="bat", cam_yaw=0.3))]
files = []
for name, kw in VIEWS:
    class View(Scene):
        def construct(self, kw=kw):
            room = Room()
            B = Bunny(room=room, **kw)
            st = B.last_stats
            assert st["drawn"] > 0.2 * st["faces"] and 0.15 * st["drawn"] < st["mirror"] < 0.6 * st["drawn"], st
            eye = next(p for p in B.parts if p["name"] == "eye1")
            B.blink.set_value(1.0)
            quads, _, _, _ = B.part_faces(eye)
            h = np.ptp(quads[..., 1])
            assert abs(h - 2 * eye["radii"][1] * 0.07) < 1e-6, h      # 閉眼：高度剩 7%
            B.blink.set_value(0.0)
            B.refresh()
            if kw.get("ears") == "bat":
                ribs = sum(len(B.bat_ribs(p, np.ones(len(p["quad"]), bool))) for p in B.parts
                           if p.get("bat") and not p.get("tragus"))
                assert ribs >= 2 * 6 * 5, ribs                          # 兩耳 × 6 條橫紋，幾乎每段都在
                ear = next(p for p in B.parts if p["name"] == "bat1")
                quads, _, _, _ = B.part_faces(ear)
                head = next(p for p in B.parts if p["name"] == "head")
                hq, _, _, _ = B.part_faces(head)
                assert quads[..., 1].max() > hq[..., 1].max() + 0.5
            self.add(room, B)

    out = f"ex165_{name}.png"
    render_png(View, (640, 360), out)
    files.append(out)

row = Image.new("RGB", (640 * len(files), 360))
for k, f in enumerate(files):
    row.paste(Image.open(f), (640 * k, 0))
    Path(f).unlink()
row.save("ex165_Bunny.png")
print("wrote ex165_Bunny.png")
