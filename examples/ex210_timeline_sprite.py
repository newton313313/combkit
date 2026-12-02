"""
範例 210：一個 pose(t) 管全片的短片（combkit.draw.sprite_kit，1.232.0；整理自 wojak 計畫的 film10.py）。
四秒：一顆頭坐在往上爬的折線尖端 → 到頂停一下 → 翻一圈掉下來 → 落地壓扁回彈，閃電一閃。
聲音用同一條時間軸合成（音高跟著高度走），最後量成品檔並抽格拼圖。

在 examples/ 資料夾裡執行：
    python ex210_timeline_sprite.py   → renders/ex210_timeline_sprite.mp4（640×360、有聲音）、renders/ex210_sheet.png
"""
import math
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE.parent))                             # 讓 combkit 可以 import（已 pip install 就不需要）
sys.argv = ["manimgl", "-w"]                                     # 以「寫檔、不開視窗」初始化 manimlib

from combkit.draw.art_kit import render_video  # noqa: E402
from combkit.draw.sprite_kit import *  # noqa: E402,F401,F403
from combkit.draw.storm_fx import bolt, demo_face  # noqa: E402

OUT = HERE / "renders"
OUT.mkdir(exist_ok=True)
FPS, DUR = 30, 4.0
T_TOP, T_FALL, T_HIT = 1.8, 2.1, 2.7
PEAK, FLOOR = 3.0, -2.0

# ---- 時間軸（畫面和聲音共用）：折線的節點
_r = rng(210)
_up = np.r_[0, np.cumsum(0.2 + 0.25 * _r.random(18))]
T_N = np.r_[np.linspace(0, T_TOP, 19), T_FALL, T_HIT]
X_N = np.r_[np.linspace(-4, 1, 19), 1.0, 2.2]
Y_N = np.r_[FLOOR + (PEAK - FLOOR) * _up / _up[-1], PEAK, FLOOR]


def head_y(t):
    return np.interp(t, T_N, Y_N)


def head_x(t):
    return np.interp(t, T_N, X_N)


assert head_y(T_TOP) == PEAK and head_y(2.0) == PEAK and head_y(DUR) == FLOOR


class Ride(TimelineScene):
    DUR = DUR

    def build(self):
        self.add(Line([-8, FLOOR, 0], [8, FLOOR, 0]).set_stroke("#FF5A6E", 2, 0.7))
        self.line = glow(path([[0, 0], [0.01, 0]], WHITE, 2.5))
        face = OUT / "_ex210_face.png"
        demo_face(400).save(face)
        self.hero = Sprite(face, 1.5, folder=OUT, prefix="_ex210_")
        strokes = VGroup(*[path(pts, "#DCE4FF", 5.0 * 0.5 ** lv, opacity=0.9 * 0.75 ** lv)
                           for pts, lv in bolt(rng(5), (X_N[-1] + 2.5, FLOOR + 7), (X_N[-1], FLOOR + 1.4))])
        self.bolts = glow(strokes)
        self.add(self.line, self.hero.mob, self.bolts)

    def pose(self, t):
        x, y, tau = float(head_x(t)), float(head_y(t)), t - T_HIT
        k = int(np.searchsorted(T_N, t, side="right"))
        pts = [[X_N[i], Y_N[i]] for i in range(k)] + [[x + 1e-4, y]]
        if len(pts) < 2:
            pts.append([x + 2e-4, y])
        for layer in self.line:
            layer.set_points_as_corners(to3(pts))
        if t < T_FALL:                                           # 坐在線頭，輕輕晃
            self.hero.put((x, y + self.hero.h / 2), angle=0.07 * math.sin(2 * math.pi * 2.5 * t))
        elif tau < 0:                                            # 翻一圈往下掉
            self.hero.put((x, y + self.hero.h / 2), angle=-2 * math.pi * (t - T_FALL) / (T_HIT - T_FALL))
        else:                                                    # 落地：壓扁回彈
            self.hero.squash(x, FLOOR, bounce(tau))
        self.bolts.set_opacity(0)
        if 0 <= tau < 0.4 and int(tau * FPS) % 3 != 1:           # 閃電閃 0.4 秒
            for layer, op in zip(self.bolts, (0.10, 0.25, 1.0)):
                layer.set_stroke(opacity=op * (1 - tau / 0.4))
        cy = lagged(head_y, t) + 0.6                             # 鏡頭跟著主角（過去 0.12 秒的平均）
        amp = 0.3 * math.exp(-5 * tau) if tau >= 0 else 0.0      # 落地時鏡頭震動
        self.frame.set_height(7.0)
        self.frame.move_to([x * 0.5 + amp * math.sin(97 * tau), cy * 0.6 + amp * math.cos(131 * tau), 0])


def sound(sr=44100):
    t = np.arange(int(DUR * sr)) / sr
    y = head_y(t)
    f = 220 * 2 ** ((y - FLOOR) / (PEAK - FLOOR) * 1.585)        # 音高跟著高度
    tone = np.sin(2 * np.pi * np.cumsum(f) / sr)
    pluck = np.exp(-((t % 0.1) / 0.1) * 3.2)
    up = 0.25 * tone * pluck * (t < T_TOP)
    fall = 0.25 * tone * (t >= T_FALL) * (t < T_HIT)
    th = np.clip(t - T_HIT, 0, None)
    hit = 0.9 * np.sin(2 * np.pi * np.cumsum((150 * np.exp(-th * 18) + 38) * (t >= T_HIT)) / sr) * np.exp(-th * 5) * (t >= T_HIT)
    return (up + fall + hit) * np.clip((DUR - t) / 0.3, 0, 1)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    wav = write_wav(OUT / "_ex210.wav", sound())
    render_video(Ride, (640, 360), FPS, OUT, "_ex210_silent")
    mp4 = deliver(OUT / "_ex210_silent.mp4", wav, OUT / "ex210_timeline_sprite.mp4", DUR)
    (OUT / "_ex210_silent.mp4").unlink()
    v = verify(mp4)
    assert v["decode_ok"] and v["frames"] == int(DUR * FPS) and abs(v["v_dur"] - DUR) < 0.01 and abs(v["a_dur"] - DUR) < 0.05, v
    assert v["peak_db"] < -1.0, v
    frame_sheet(mp4, OUT / "ex210_sheet.png", fps=3, cols=4, rows=3, width=480)
    print(f"{mp4.name}: {v['width']}x{v['height']}、{v['frames']} 格、影 {v['v_dur']:.2f}s 音 {v['a_dur']:.2f}s、"
          f"峰值 {v['peak_db']} dBFS、響度 {v['lufs']} LUFS（聲音只量過）")
