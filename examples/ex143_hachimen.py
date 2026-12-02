"""
範例 143：吉祥物「八面君」（combkit/draw/hachimen.py）的四種表情，四個調色盤各一隻。
輸出 ex143_Hachimen.png（960×540，約 3 秒）。三支 5 秒短片在
manim\\projects\\art\\hachimen\\（codes\\scenes.py、videos\\）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex143_hachimen.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

from combkit.draw.hachimen import *                               # noqa: E402,F401,F403
from combkit.draw.hachimen import Hachimen, VIEW                  # noqa: E402

LOOKS = [  # (調色盤, 表情的 tracker 值, 標籤)
    ("RW_CORAL", dict(smile=1.0, cheek=0.75), "開心"),
    ("RW_SIGNAL", dict(smile=0.0, mouth=1.0, blink=-0.25), "驚訝"),
    ("RW_PEBBLES", dict(smile=0.3, blink=0.6, yaw=VIEW[0] + 0.5), "想睡"),
    ("RW_SKY", dict(smile=-0.4, cheek=0.2, pitch=VIEW[1] + 0.25), "苦惱"),
]


class Faces(Scene):
    def construct(self):
        for k, (pal, vals, name) in enumerate(LOOKS):
            x = -5.3325 + 3.555 * k                        # 第 k 格的中心
            P = PAL[pal]
            tile = Rectangle(width=3.555, height=8.0).move_to([x, 0, 0])
            tile.set_fill(P["bg"][0], 1).set_stroke(width=0)
            self.add(tile)
            kw = dict(hex_col=P["c"][1], sq_col=P["c"][3]) if P["light"] else {}
            H = Hachimen(pal, size=1.25, center=(x, 0.2), **kw)
            for key, v in vals.items():
                getattr(H, key).set_value(v)
            H.lx.set_value(x)
            H.ly.set_value(-3.0)
            self.add(H)
            self.add(Text(name, font=CJK, font_size=30).set_fill(P["ink"], 0.9).move_to([x, -2.6, 0]))
            self.add(Text(pal, font="Arial", font_size=16).set_fill(P["ink"], 0.6).move_to([x, -3.2, 0]))


if __name__ == "__main__":
    render_png(Faces, (960, 540), "ex143_Hachimen.png")
    print("wrote ex143_Hachimen.png")
