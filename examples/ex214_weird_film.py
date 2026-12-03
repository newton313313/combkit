"""
範例 214：怪核短片「歡迎回家」（20 秒，1280×720，30 fps；combkit.draw.weird_fx＋art_kit.render_video，1.235.0）。
全部是程式畫的，聲音也是程式合成的（numpy）；沒有用任何外部素材。

發生的事：你沿著小路走向粉紅色的小屋，天上的眼睛一隻一隻睜開。草地上一扇紅門自己開了，門裡是棋盤地板的黑暗；
你穿過去，兩排眼睛蘑菇從身邊經過，盡頭又是一扇紅門。門後是同一片草地——但小屋的窗戶裡現在有眼睛，天上的眼睛一起睜開看你。

    0.0– 5.5  草地、小屋、「你記得這裡嗎？」，眼睛一隻一隻睜開，鏡頭慢慢往前
    5.5– 9.5  一扇站在草地上的紅門，一格一格打開，鏡頭鑽進門裡
    9.5–15.5  棋盤地板往後流，蘑菇從兩側經過，重影字，盡頭的紅門打開、變白
   15.5–18.6  回到草地：窗戶裡的眼睛、「歡迎回家」、天上的眼睛一起睜開
   18.6–20.0  黑畫面：「你的工作階段已過期」，然後全黑

做法（以後做同類短片可以照抄）：
  - 畫面用 1280×720 的像素座標設計（P(x, y) 換成場景座標）；每個物件是一張 ImageMobject。
  - 每個鏡頭一個「時間的函數」：一個計時用的更新函數累加 t，其他東西的位置、大小、透明度都寫成 t 的函數。
    硬切（不淡入淡出）、一格一格的動作，比平滑的動畫更像怪核。
  - 會動的地板：預先算 15 張（剛好一個循環），每格換一張。
  - 雜訊：三張雜訊輪流顯示，用 fix_in_frame() 釘在畫面上，鏡頭推進時不會跟著放大。
  - 聲音：低頻嗡聲＋變調的音樂盒＋事件音（睜眼的滴答、門的吱嘎、錯誤提示音），整段加一點磁帶的音高飄移。
    我聽不到聲音，只量過峰值和長度；配樂可以換成用 weird_fx.WEIRD_MUSIC_PROMPTS 生成的音樂。

在 examples/ 資料夾裡執行：
    python ex214_weird_film.py   → renders/ex214_weird_film.mp4（有聲音）、ex214_weird_film.wav（約兩分鐘）
"""
import math
import os
import subprocess
import sys
import wave
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE.parent))
sys.argv = ["manimgl", "-w"]

import numpy as np  # noqa: E402
from PIL import Image  # noqa: E402

from combkit.draw import weird_fx as Wf  # noqa: E402

RENDERS = HERE / "renders"
CACHE = RENDERS / "_ex214"
CACHE.mkdir(parents=True, exist_ok=True)
W, H, FPS = 1280, 720, 30
HZ = 0.58                                                        # 草地的地平線
T1, T2, T3, T4, T5 = 5.5, 9.5, 15.5, 18.6, 19.5                  # 各鏡頭結束的時間
EYE_T = [1.2 + 0.6 * i for i in range(6)]                        # 第一個鏡頭每隻眼睛睜開的時間
EYE_POS = [(210, 110), (560, 70), (1010, 120), (120, 300), (860, 270), (1150, 330)]
TXT3 = [("沒有東西收斂", 0.7, 1.9, 640, 70), ("醒醒", 2.3, 3.1, 830, 250), ("你不是良定義的", 3.7, 5.0, 520, 560)]
V_FLOOR, TILE, HZ3 = 2.0, 0.5, 0.52                              # 虛空：前進速度、格子邊長、地平線


# ---------------------------------------------------------------- 圖（PIL）
def rough(im, seed, col="#FFFFFF", pixel=1.0):
    fr = max(2, int(0.022 * min(im.size)))
    return Wf.rough_cutout(im, seed, fr, col, 0.7, pixel)


def meadow():
    bg, _ = Wf.SCENES["meadow"]((W, H), 1)
    bg.alpha_composite(Wf.path_layer((W, H), HZ, x_far=0.5, x_near=0.46, width=0.36, wiggle=0.05, seed=1))
    return Wf.lowres(bg, 0.32)


def house_img(eyes):
    hs = Wf.house(300)
    if eyes:
        for x0 in (0.12, 0.70):
            e = Wf.eye(int(0.27 * hs.width), "#2A1A14", look=(0, 0.2), seed=3 + int(x0 * 10), pupil=0.55)
            hs.alpha_composite(e, (int((x0 + 0.09) * hs.width - e.width / 2), int(0.745 * hs.height - e.height / 2)))
    return rough(hs, 5)


def floor_frame(off):
    u, z, mask = Wf.floor_uv((W, H), HZ3)
    zz = np.where(mask, z, 0.0)
    k = ((np.floor(np.where(mask, u, 0.0) / TILE) + np.floor((zz + off) / TILE)) % 2)[..., None]
    col = 244 * (1 - k) + 10 * k
    t = np.clip(zz * zz / H / (0.5 * TILE), 0, 1)[..., None]
    col = col * (1 - t) + 127 * t
    t = np.clip(zz / 16.0, 0, 1)[..., None]
    col = (col * (1 - t) + 11 * t) * np.ones((1, 1, 3))
    out = Image.new("RGBA", (W, H), "#0B0B0C")
    out.alpha_composite(Wf._img(col, mask.astype(float)))
    return Wf.lowres(out, 0.5)


def void_still():
    im = floor_frame(0.0)
    d = Wf.door(70)
    im.alpha_composite(d, (W // 2 - d.width // 2, int(HZ3 * H) - 30))
    return im


# ---------------------------------------------------------------- 聲音（numpy 合成）
def make_audio(path, dur=20.0, sr=44100):
    rng = np.random.default_rng(7)
    n = int(dur * sr)
    t = np.arange(n) / sr
    out = np.zeros(n)

    def env(t0, t1, a=0.05, r=0.3):
        return np.clip((t - t0) / a, 0, 1) * np.clip((t1 - t) / r, 0, 1)

    def note(t0, f, length=2.2, amp=0.20):                       # 音樂盒：衰減的正弦加一個泛音
        m = (t >= t0) & (t < t0 + length)
        tt = t[m] - t0
        out[m] += amp * np.exp(-tt * 2.6) * (np.sin(2 * math.pi * f * tt) + 0.35 * np.sin(2 * math.pi * 3.01 * f * tt) * np.exp(-tt * 6))

    def noise(t0, t1, lo, hi, amp):                              # 帶通雜訊（門、風）
        m = (t >= t0) & (t < t1)
        k = int(m.sum())
        sp = np.fft.rfft(rng.normal(0, 1, k))
        fr = np.fft.rfftfreq(k, 1 / sr)
        sp[(fr < lo) | (fr > hi)] = 0
        x = np.fft.irfft(sp, k)
        out[m] += amp * x / max(1e-9, np.abs(x).max()) * env(t0, t1, 0.08, 0.25)[m]

    lfo = 0.6 + 0.4 * np.sin(2 * math.pi * 0.11 * t)
    drone = sum(np.sin(2 * math.pi * f * t + p) for f, p in ((55.0, 0), (55.4, 1), (82.4, 2), (110.3, 0.5))) / 4
    out += 0.16 * drone * lfo * env(0, T4, 1.5, 0.05)
    out += 0.012 * rng.normal(0, 1, n) * env(0, T4, 0.3, 0.02)                                # 磁帶底噪
    mel = [392.0, 329.6, 440.0, 392.0, 293.7, 329.6, 261.6]                                    # 音樂盒：很慢的幾個音
    for i, f in enumerate(mel):
        note(0.3 + 0.75 * i, f)
    for i, t0 in enumerate(EYE_T):                                                            # 眼睛睜開：滴答
        m = (t >= t0) & (t < t0 + 0.05)
        out[m] += 0.22 * np.sin(2 * math.pi * (1400 + 90 * i) * (t[m] - t0)) * np.exp(-(t[m] - t0) * 90)
    for k in range(6):                                                                        # 門一格一格打開：吱嘎
        noise(T1 + 1.6 + 0.16 * k, T1 + 1.6 + 0.16 * k + 0.13, 500 + 120 * k, 1600 + 200 * k, 0.16)
    noise(T1 + 2.6, T2, 80, 900, 0.20)                                                        # 鑽進門裡
    pulse = np.sin(2 * math.pi * 46 * t) * np.exp(-((t * 1.6) % 1.0) * 7)                      # 虛空：心跳似的低頻
    out += 0.30 * pulse * env(T2, T3, 0.2, 0.3)
    out += 0.10 * np.sin(2 * math.pi * 31 * t) * env(T2, T3, 0.5, 0.2)
    for _, a, b, _, _ in TXT3:                                                                # 重影字：短促的雜音
        noise(T2 + a, T2 + a + 0.12, 2000, 6000, 0.10)
    for k in range(6):
        noise(T2 + 4.8 + 0.07 * k, T2 + 4.8 + 0.07 * k + 0.06, 600 + 150 * k, 2000, 0.14)
    sw = (t >= T3 - 1.0) & (t < T3)                                                           # 變白之前：越來越高的聲音
    out[sw] += 0.18 * np.sin(2 * math.pi * (200 * (t[sw] - T3 + 1.0) + 400 * (t[sw] - T3 + 1.0) ** 3)) * (t[sw] - T3 + 1.0) ** 2
    for i, f in enumerate([370.0, 311.1, 415.3, 277.2]):                                      # 回到草地：同一段旋律，低半音
        note(T3 + 0.2 + 0.7 * i, f, amp=0.18)
    for f in (277.2, 329.6, 392.0, 466.2):                                                    # 眼睛一起睜開：不協和的和弦
        note(T3 + 2.5, f, 1.2, 0.14)
    m = (t >= T4) & (t < T4 + 0.32)                                                           # 錯誤提示音
    out[m] += 0.22 * np.sign(np.sin(2 * math.pi * np.where(t[m] < T4 + 0.16, 660, 440) * t[m])) * 0.5
    out[t >= T5] = 0
    warp = t + 0.004 * np.sin(2 * math.pi * 0.7 * t) + 0.0015 * np.sin(2 * math.pi * 5.3 * t)    # 磁帶的音高飄移
    out = np.interp(warp, t, out)
    out = out / np.abs(out).max() * 10 ** (-3 / 20)                                           # 峰值 −3 dBFS
    st = np.stack([out, np.roll(out, 220)], axis=1)                                           # 右聲道晚 5 毫秒
    with wave.open(str(path), "wb") as f:
        f.setnchannels(2)
        f.setsampwidth(2)
        f.setframerate(sr)
        f.writeframes((st * 32767).astype("<i2").tobytes())
    return float(np.abs(out).max()), n / sr


# ---------------------------------------------------------------- 場景（ManimGL）
from manimlib import *  # noqa: E402,F401,F403

from combkit.draw.art_kit import render_video  # noqa: E402

U = FRAME_HEIGHT / H


def P(x, y):
    return np.array([(x - W / 2) * U, (H / 2 - y) * U, 0.0])


class Film(Scene):
    def img(self, im, name):
        p = CACHE / f"{name}.png"
        im.save(p)
        m = ImageMobject(str(p)).set_height(im.height * U)
        m.px_h = im.height
        return m

    def shot(self, length, fn):
        """演一個鏡頭：fn(t) 每格被呼叫一次，t 從 0 到 length。"""
        fn(0.0)
        self.t = 0.0

        def tick(m, dt):
            self.t = min(length, self.t + dt)
            fn(self.t)

        clock = Mobject()
        clock.add_updater(tick)
        self.add(clock)
        self.wait(length)
        clock.clear_updaters()
        self.remove(clock)

    def grain(self, t):
        for i, g in enumerate(self.grains):
            g.set_opacity(1.0 if int(t * 12) % 3 == i else 0.0)

    def cam(self, zoom, centre):
        self.camera.frame.set_height(FRAME_HEIGHT / zoom).move_to(centre)

    def construct(self):
        self.grains = [self.img(Wf.grain_layer((W, H), 0.14, s, cell=2), f"grain{s}").fix_in_frame() for s in range(3)]
        bg = self.img(meadow(), "meadow")
        house0, house1 = self.img(house_img(False), "house0"), self.img(house_img(True), "house1")
        hc = P(640, HZ * H + 6 - house0.px_h / 2)
        for m in (house0, house1):
            m.move_to(hc)
        eyes_open, eyes_shut = [], []
        for i, (x, y) in enumerate(EYE_POS):
            d = 150 + 22 * (i % 3)
            look = ((640 - x) / 640, 0.6)
            eyes_open.append(self.img(rough(Wf.eye(d, Wf.IRISES[i], look, seed=i), i, [None, "#FFFFFF", "#BFD8F0"][i % 3]), f"eye{i}").move_to(P(x, y)))
            eyes_shut.append(self.img(rough(Wf.eye(d, Wf.IRISES[i], look, lid=0.24, seed=i), i, None), f"eyes{i}").move_to(P(x, y)))
        stare = [self.img(rough(Wf.eye(int(1.25 * (150 + 22 * (i % 3))), Wf.IRISES[i], (0, 0), seed=i, pupil=0.6), i), f"stare{i}").move_to(P(x, y))
                 for i, (x, y) in enumerate(EYE_POS)]
        txt1 = self.img(Wf.paint_text("你記得這裡嗎？", 60, "mingliu.ttc", "#FFFF00"), "txt1").move_to(P(930, 590))

        # ---- 1：草地、小屋，眼睛一隻一隻睜開
        self.add(bg, house0, txt1, *eyes_open, *self.grains)
        heights = [e.get_height() for e in eyes_open]

        def s1(t):
            self.cam(1 + 0.16 * t / T1, P(640, 360) + (hc - P(640, 360)) * 0.5 * t / T1)
            txt1.set_opacity(1.0 if t >= 0.7 else 0.0)
            for e, h, t0, (x, y) in zip(eyes_open, heights, EYE_T, EYE_POS):
                a = float(np.clip((t - t0) / 0.2, 0.05, 1))
                e.set_opacity(1.0 if t >= t0 else 0.0)
                e.set_height(h * a, stretch=True).move_to(P(x, y + 4 * math.sin(1.7 * t + x)))
            self.grain(t)

        self.shot(T1, s1)

        # ---- 2：站在草地上的紅門，一格一格打開；鏡頭鑽進去
        self.clear()
        bg2 = self.img(Wf.lowres(meadow().crop((320, 180, 960, 540)).resize((W, H)), 0.5), "meadow2")
        inside = void_still()
        swings = [0.0, 0.2, 0.4, 0.6, 0.8, 0.95]
        doors = [self.img(Wf.door(360, swing=s, inside=inside), f"door{k}") for k, s in enumerate(swings)]
        right, base = 770, 590                                    # 門框的右緣、門的底（像素）
        for m in doors:
            m.move_to(P(right - m.get_width() / U / 2, base - 180))
        hole = P(right - 0.46 * 360 / 2, base - 180)
        corners = [(170, 130), (1120, 110), (150, 560), (1130, 600)]
        eyes2 = [self.img(rough(Wf.eye(300, Wf.IRISES[i + 1], ((690 - x) / 500, (410 - y) / 300), seed=20 + i), 30 + i, [None, "#FFFFFF"][i % 2], [1.0, 0.5][i % 2]),
                          f"eye2_{i}").move_to(P(x, y)) for i, (x, y) in enumerate(corners)]
        txt2 = self.img(Wf.paint_text("門沒有鎖喔 :)", 76, "kaiu.ttf", "#FF00FF", sx=1.2), "txt2").move_to(P(340, 345))
        arrow = self.img(Wf.scribble(170, "arrow", "#FF0000", seed=2), "arrow").move_to(P(505, 420))
        self.add(bg2, *doors, *eyes2, txt2, arrow, *self.grains)

        def s2(t):
            k = int(np.clip((t - 1.6) / 0.16, 0, len(doors) - 1))
            for j, m in enumerate(doors):
                m.set_opacity(1.0 if j == k else 0.0)
            txt2.set_opacity(1.0 if t >= 0.5 else 0.0)
            arrow.set_opacity(1.0 if 1.0 <= t < 2.9 else 0.0)
            for e, (x, y) in zip(eyes2, corners):
                c = 0.10 * min(t, 2.6) / 2.6
                e.move_to(P(x + (690 - x) * c, y + (410 - y) * c))
            a = float(np.clip((t - 2.6) / (T2 - T1 - 2.6), 0, 1)) ** 2.2
            self.cam(1 + 8.0 * a, P(640, 360) + (hole - P(640, 360)) * min(1.0, a * 3))
            self.grain(t)

        self.shot(T2 - T1, s2)

        # ---- 3：棋盤虛空，蘑菇從兩側經過，盡頭的紅門
        self.clear()
        self.cam(1, ORIGIN)
        n_loop = int(round(2 * TILE / V_FLOOR * FPS))
        floors = [self.img(floor_frame(2 * TILE * j / n_loop), f"floor{j}") for j in range(n_loop)]
        far_door = self.img(Wf.door(400), "fdoor")
        far_open = self.img(Wf.door(400, swing=0.9, inside=Wf.lowres(meadow(), 0.3)), "fopen")
        mush = []
        for i in range(6, -1, -1):                                # 遠的先加
            for sg in (-1, 1):
                m = self.img(rough(Wf.mushroom(300, n_eyes=5, seed=10 * i + sg + 1), 50 + 2 * i + sg, None, [1.0, 0.6][i % 2]), f"mush{i}{sg}")
                mush.append((m, 2.5 + 3.0 * i, sg * 1.75))
        texts = [(self.img(Wf.ghost_text(s, 54, "hei"), f"txt3_{i}").fix_in_frame(), a, b, x, y) for i, (s, a, b, x, y) in enumerate(TXT3)]
        white = self.img(Image.new("RGBA", (W, H), "#FFFFFF"), "white").fix_in_frame()
        self.add(*floors, far_door, far_open, *[m for m, _, _ in mush], *[m for m, *_ in texts], white, *self.grains)
        yh = HZ3 * H
        rng = np.random.default_rng(3)

        def ground(z, x0, hgt):                                   # 深度 z、橫向 x0、高 hgt（相機高 = 1）→ 中心（像素）與高度（像素）
            hp = hgt * H / z
            return P(W / 2 + x0 * H / z, yh + H / z - hp / 2), hp

        def s3(t):
            for j, m in enumerate(floors):
                m.set_opacity(1.0 if j == int(round(t * FPS)) % n_loop else 0.0)
            for m, z0, x0 in mush:
                z = z0 - V_FLOOR * t
                if 0.75 < z < 16:
                    c, hp = ground(z, x0, 2.4)
                    m.set_height(hp * U).move_to(c).set_opacity(float(np.clip((16 - z) / 4, 0, 1)))
                else:
                    m.set_opacity(0.0)
            zd = 17.0 - V_FLOOR * t
            c, hp = ground(zd, 0.0, 2.3)
            opened = t >= 4.8
            far_door.set_height(hp * U).move_to(c).set_opacity(0.0 if opened else float(np.clip((17.5 - zd) / 3, 0, 1)))
            far_open.set_height(hp * 1.12 * U).set_opacity(1.0 if opened else 0.0)
            far_open.move_to(c + (hp * 0.46 / 2 - far_open.get_width() / U / 2) * U * RIGHT)
            for m, a, b, x, y in texts:
                on = a <= t < b
                m.set_opacity(1.0 if on else 0.0)
                if on:
                    m.move_to(P(x + rng.integers(-3, 4), y + rng.integers(-3, 4)))
            a = float(np.clip((t - 5.0) / 1.0, 0, 1)) ** 2
            self.cam(1 + 5.0 * a, c * min(1.0, 2.5 * a))
            white.set_opacity(float(np.clip((t - 5.55) / 0.4, 0, 1)))
            self.grain(t)

        self.shot(T3 - T2, s3)

        # ---- 4：同一片草地——窗戶裡有眼睛，「歡迎回家」，天上的眼睛一起睜開
        self.clear()
        self.cam(1, ORIGIN)
        txt4 = self.img(Wf.paint_text("歡迎回家", 58, "mingliu.ttc", "#000000", box="#FFFFFF"), "txt4").move_to(P(905, 470))
        circle = self.img(Wf.scribble(260, "circle", "#FF0000", seed=4), "circle").move_to(hc + 0.55 * DOWN)
        self.add(bg, house0, house1, *eyes_shut, *stare, txt4, circle, white, *self.grains)

        def s4(t):
            self.cam(1.16 - 0.04 * t / (T4 - T3), P(640, 360) + (hc - P(640, 360)) * 0.5)
            white.set_opacity(float(np.clip(1 - t / 0.25, 0, 1)))
            house1.set_opacity(1.0 if t >= 1.0 else 0.0)
            house0.set_opacity(0.0 if t >= 1.0 else 1.0)
            circle.set_opacity(1.0 if 1.3 <= t < 2.5 else 0.0)
            txt4.set_opacity(1.0 if t >= 1.7 else 0.0)
            for a, b in zip(eyes_shut, stare):
                a.set_opacity(0.0 if t >= 2.5 else 1.0)
                b.set_opacity(1.0 if t >= 2.5 else 0.0)
            self.grain(t)

        self.shot(T4 - T3, s4)

        # ---- 5：黑畫面上的系統訊息，然後全黑
        self.clear()
        self.cam(1, ORIGIN)
        black = self.img(Image.new("RGBA", (W, H), "#000000"), "black")
        msg = self.img(Wf.paint_text("你的工作階段已過期", 46, "mingliu.ttc", "#FFFFFF"), "msg").move_to(P(330, 120))
        cur = self.img(Wf.paint_text("_", 46, "cour.ttf", "#FFFFFF"), "cur").next_to(msg, RIGHT, buff=0.1, aligned_edge=DOWN)
        self.add(black, msg, cur)
        self.shot(T5 - T4, lambda t: cur.set_opacity(1.0 if int(t * 5) % 2 == 0 else 0.0))
        self.clear()
        self.add(black)
        self.shot(20.0 - T5, lambda t: None)


peak, dur = make_audio(RENDERS / "ex214_weird_film.wav")
assert abs(dur - 20.0) < 1e-6 and peak <= 0.71
render_video(Film, (W, H), FPS, RENDERS, "_ex214_silent")
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(RENDERS / "_ex214_silent.mp4"), "-i", str(RENDERS / "ex214_weird_film.wav"),
                "-c:v", "copy", "-c:a", "aac", "-b:a", "192k", "-shortest", str(RENDERS / "ex214_weird_film.mp4")], check=True)
print("ex214_weird_film.mp4")
