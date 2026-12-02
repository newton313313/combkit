"""
範例 166：後室（Backrooms）Level 0 的小平面圖，全部用字畫（combkit/back_forms.py、combkit/draw/back_art.py）。
遞迴切分出房間，牆用方框字元（─│┌┐└┘├┤┬┴┼，端點用半段 ╴╵╶╷），每個房間一個不重複的編號，
中間一列的直牆都留門：一直往右走會從左邊回來。輸出 ex166_BackPlan.png（960×540）。
6 張 4K 桌布在 manim\\projects\\art\\backroomart\\。設定出自 Backrooms Wiki 中文站（CC BY-SA）。

需要先安裝源樣明體、Fira Math（見 ex164）；沒裝時只跑 assert。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex166_back_art.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                 # noqa: E402
from combkit import back_forms as B                                # noqa: E402
from combkit import font_forms as FF                               # noqa: E402

NX, NY, ROW = 24, 9, 4
rooms, walls = B.divide(NX, NY, seed=2, max_w=7, max_h=4, through_row=ROW)
cover = np.zeros((NY, NX), int)
for x0, y0, x1, y1 in rooms:
    cover[y0:y1, x0:x1] += 1
assert (cover == 1).all()                                          # 房間鋪滿、不重疊
assert not any(("v", x, ROW) in walls for x in range(NX + 1))      # 穿越列沒有直牆
assert B.components(NX * NY, B.cell_graph(NX, NY, walls)) == 1     # 連通
if not FF.fonts_installed():
    print("fonts not installed: asserts passed, no picture")
    sys.exit(0)

from combkit.draw.back_art import BackPlate, stamp, glyph_row     # noqa: E402
from combkit.draw.art_kit import render_png                        # noqa: E402


class BackPlan(BackPlate):
    pal, plate, level, klass = "BR_PLAN", 166, "0", "1"
    title_zh = "Level 0 · 小平面圖"
    title_en = "Rooms from recursive division, walls from box-drawing characters"

    def art(self):
        G = B.plan_chars(NX, NY, walls)
        cs, x0, y0 = 0.27, -6.5, 3.2
        for r, row in enumerate(G):
            for c, ch in enumerate(row):
                if ch != " ":
                    self.add(stamp(ch, x0 + c * cs, y0 - r * cs, cs, self.P["ink"], 0.9, w="H"))
        for k, (a, b, c_, d) in enumerate(rooms):
            if c_ - a >= 3 and d - b >= 2 and not (b <= ROW < d):
                self.add(glyph_row(B.room_ids(rooms, 2)[k], 0.2, font=FF.FIRA, color=self.C(2))
                         .move_to([x0 + (a + c_) * cs, y0 - (b + d) * cs, 0]))
        for c in range(len(G[0])):
            if G[2 * ROW + 1][c] == " ":
                self.add(stamp("起" if c == 9 else "→", x0 + c * cs, y0 - (2 * ROW + 1) * cs, cs * 0.9, self.C(1), 1.0))


out = Path(__file__).with_name("ex166_BackPlan.png")
render_png(BackPlan, (960, 540), out)
print("wrote", out.name)
