"""
範例 163：會拍翅的魟魚（combkit/draw/manta.py），從上方、側面、下方各看一隻，翅膀停在拍翅的不同時刻。
輸出 ex163_Manta.png（960×540，約 3 秒）。14 秒的短片在
manim\\projects\\art\\manta\\（codes\\scenes.py、videos\\MantaFlap.mp4）。

先算、assert，再畫：
  * 翼尖擺幅 0.36、身體中心只有 −0.1·sin(ωt)；
  * 翼尖比 u = 0.5 的地方晚 1.2·0.5/ω 秒到最高點（波從身體往外傳）；
  * 從正上方看，看得到的面大約一半（背面剔除）。

在 examples/ 資料夾裡執行（這裡有 custom_config.yml）：
    python ex163_manta.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                       # manimlib 以「寫檔、不開視窗」初始化

import numpy as np                                                 # noqa: E402
from manimlib import Scene, Text                                   # noqa: E402

from combkit.draw.manta import Manta, Seawater, flap_dy, check    # noqa: E402
from combkit.draw.art_kit import render_png                       # noqa: E402

OMEGA = 2.6
check(verbose=False)
ts = np.linspace(0, 2 * np.pi / OMEGA, 2001)
assert abs((flap_dy(1.0, ts, omega=OMEGA) + 0.1 * np.sin(OMEGA * ts)).max() - 0.36) < 1e-4
assert np.allclose(flap_dy(0.0, ts, omega=OMEGA), -0.1 * np.sin(OMEGA * ts))

VIEWS = [  # (標籤, 畫面中心 x, 相機 yaw, 相機 pitch, 拍翅時刻 t)
    ("從上方看", -4.6, 0.0, 0.95, 0.3),
    ("從側面看", 0.0, -1.35, 0.08, 0.9),
    ("從下方看", 4.6, -0.4, -0.75, 1.6),
]


class Views(Scene):
    def construct(self):
        self.add(Seawater(seed=5, n_specks=40))
        for name, x, yaw, pitch, t in VIEWS:
            M = Manta(size=1.55, center=(x, 0.35), heading=0.9, cam_yaw=yaw, cam_pitch=pitch, omega=OMEGA)
            M.t.set_value(t)
            M.refresh()
            assert M.last_stats["visible"] > 0.3 * M.last_stats["faces"], M.last_stats
            self.add(M)
            self.add(Text(name, font="Microsoft JhengHei", font_size=28).set_fill("#EAF6F8", 0.9).move_to([x, -2.7, 0]))
        top = Manta(cam_yaw=0.0, cam_pitch=np.pi / 2 - 1e-3, heading=0.0)
        v = top.last_stats["visible"] / top.last_stats["faces"]
        assert 0.4 < v < 0.65, v                                 # 正上方：大約只看得到上背那一半


if __name__ == "__main__":
    render_png(Views, (960, 540), "ex163_Manta.png")
    print("wrote ex163_Manta.png")
