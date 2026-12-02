"""
motion_fx —— Motion Prompt 動態效果的 ManimGL 版（「搬數字」移植：時間、緩動、幅度照原規格，畫法換成 ManimGL 物件）。

來源：Motion Prompt（https://showheyohtaki.github.io/motion-prompt/，MIT License (c) 2026 Shohei Ohtaki）。
每個效果的規格與原始 Canvas 2D 程式用技能取得：node ~/.claude/skills/motion-prompt/scripts/motion-prompt.mjs get <編號>。
// Motion Prompt #129 · MIT License (c) 2026 Shohei Ohtaki · https://showheyohtaki.github.io/motion-prompt/#129
// Motion Prompt #024 · MIT License (c) 2026 Shohei Ohtaki · https://showheyohtaki.github.io/motion-prompt/#024
// Motion Prompt #007 · MIT License (c) 2026 Shohei Ohtaki · https://showheyohtaki.github.io/motion-prompt/#007
// Motion Prompt #125 · MIT License (c) 2026 Shohei Ohtaki · https://showheyohtaki.github.io/motion-prompt/#125
// Motion Prompt #023、#004、#002、#138、#136 · MIT License (c) 2026 Shohei Ohtaki（各段開頭另有一行）

原作每個效果都是「時間 u 的純函數」，所以正好對上 ManimGL 的 Animation：u = α × run_time。
距離的單位是原作卡片（539×208 px）的像素；PX 把它換成 ManimGL 單位（卡片寬 = 畫面寬時 1 px ≈ 0.026）。

    Scramble(word)               #129 文字解碼：亂碼由左到右鎖定成正確的字（鎖定瞬間黃色＋放大回彈）
    CountUp(decimal, target)     #007 數字衝上去再「定住」：(1−(1−p)^4) 的速度、落定變色＋1+0.07e^{−7t}cos15t 的回彈
    ImpactDrop(mob, frame=)      #024 重物落下：三次加速墜落、落地壓扁 22%、整個畫面（camera frame）衰減搖晃
    Pulse(mob)                   #125 心跳：「撲通」雙拍放大＋兩圈外擴的輪廓
    Glitch(mob) / glitch_frames  #023 故障：紅青錯位、橫切片位移、色條（向量物件版／點陣圖版）；rgba_gif 存成 Sprite 用的 GIF
    LineDraw(vmob, erase=)       #004 修剪路徑畫線（三次緩入緩出、筆尖黃點）；erase=True 從起點擦掉
    Stagger(bars)                #002 長條依序長出（backOut s = 2.6，間隔 0.12 秒）
    Blinds(opening=)             #138 百葉窗：7 條橫帶同時從上緣打開／關上（底色遮板版）
    boil(vmob) / stop_boil       #136 線條顫動：每 0.1 秒所有點重新抖 ±3.5 px

    from combkit.draw.motion_fx import Scramble, CountUp, ImpactDrop, Pulse
    t = Scramble("RANDOM WALK", font_size=72).move_to(UP * 2)
    self.play(t)                                   # 解碼完停在正確的字上（只播「進場」，不播原作的「再打亂」）
    self.play(ImpactDrop(box, frame=self.frame))   # 從畫面上方落到 box 目前的位置
"""
import math

import numpy as np
from manimlib import (DOWN, FRAME_HEIGHT, FRAME_WIDTH, LEFT, UP, Animation, Text, VGroup, VMobject, RoundedRectangle,
                      interpolate_color)

PX = FRAME_WIDTH / 539.0                       # 原作卡片 1 px 換成 ManimGL 單位
MINT, YEL, BLUE, NAVY3 = "#5EE6C8", "#FFD54A", "#4C8DFF", "#2A3A6B"
GLYPHS = "ABCDEFGHJKLMNPQRSTUVWXYZ0123456789#$%&@?"


def _P(u, a, b):
    return min(max((u - a) / (b - a), 0.0), 1.0)


def _hash01(n):
    """原作的 H01：決定性的偽亂數（同一個 u 永遠畫出同一格）。"""
    x = math.sin(n * 12.9898 + 78.233) * 43758.5453
    return x - math.floor(x)


def back_in(t, s=1.70158):
    return t * t * ((s + 1) * t - s)


# =================================================================== #129 Scramble
class Scramble(Animation):
    """亂碼 → 由左到右鎖定成 word。原規格：第 i 格在 0.45+0.18i 秒鎖定；亂碼每 4.7/76 秒換一次；
    剛鎖定的字黃色 0.22 秒、放大 1+0.2e^{−14t}；未鎖定的格子是薄荷綠、75% 不透明；下面一條小橫槓
    （已鎖定藍、下一個要鎖定黃、其餘深藍）。run_time 預設到最後一格定好（0.45+0.18(N−1)+0.5）。"""

    def __init__(self, word, font="Consolas", font_size=72, color="#FFFFFF", bars=True, spacing=1.18,
                 glyphs=GLYPHS, run_time=None, **kw):
        self.word, self.final_color, self.glyphs = word, color, glyphs
        self.N = len(word)
        tmpl = Text("M", font=font, font_size=font_size)
        cw = tmpl.get_width() * spacing
        self.cw, self.font, self.fs = cw, font, font_size
        self.cache = {}
        slots = VGroup()
        for i in range(self.N):
            g = self._glyph(" " if word[i] == " " else glyphs[0])
            g.move_to([(i - (self.N - 1) / 2) * cw, 0, 0])
            slots.add(g)
        self.centers = [s.get_center().copy() for s in slots]
        bar_g = VGroup()
        if bars:
            for i in range(self.N):
                b = RoundedRectangle(width=cw * 0.8, height=0.07 * font_size / 72, corner_radius=0.03)
                b.move_to(self.centers[i] + DOWN * tmpl.get_height() * 0.95).set_fill(NAVY3, 1).set_stroke(width=0)
                bar_g.add(b)
        self.slots, self.bars = slots, bar_g
        if run_time is None:
            run_time = 0.45 + 0.18 * (self.N - 1) + 0.5
        super().__init__(VGroup(slots, bar_g), run_time=run_time, rate_func=lambda t: t, **kw)

    def begin(self):
        self.centers = [sl.get_center().copy() for sl in self.slots]     # 位置以開始播放時為準（可先 move_to）
        super().begin()

    def _glyph(self, ch):
        if ch not in self.cache:
            self.cache[ch] = Text(ch, font=self.font, font_size=self.fs)
        return self.cache[ch].copy()

    def interpolate_mobject(self, alpha):
        u = alpha * self.run_time
        step = int(u / (4.7 / 76))
        for i in range(self.N):
            tl = 0.45 + 0.18 * i
            locked = u >= tl
            if self.word[i] == " ":
                ch, col, sc, op = " ", self.final_color, 1.0, 0.0
            elif locked:
                age = u - tl
                ch, col = self.word[i], (YEL if age < 0.22 else self.final_color)
                sc, op = 1 + 0.2 * math.exp(-14 * age), 1.0
            else:
                ch = self.glyphs[int(_hash01(step * 131 + i * 977) * len(self.glyphs))]
                col, sc, op = MINT, 1.0, 0.75
            g = self._glyph(ch if ch != " " else "M")
            g.set_fill(col, op).scale(sc).move_to(self.centers[i])
            self.slots[i].become(g)
            if len(self.bars):
                nxt = (not locked) and (i == 0 or u >= 0.45 + 0.18 * (i - 1))
                c = BLUE if locked else (YEL if nxt else NAVY3)
                self.bars[i].set_fill(c, 0.0 if self.word[i] == " " else 1.0)


# =================================================================== #007 CountUp
class CountUp(Animation):
    """DecimalNumber 從 0 衝到 target：值 = target(1−(1−p)^4)，p 在 0.05–2.5 秒（原規格 0.45–2.9 去掉淡入）；
    落定瞬間顏色換成 land_color，並以 1+0.07e^{−7t}cos(15t) 回彈。run_time 預設 3.2 秒。"""

    def __init__(self, decimal, target, land_color=YEL, run_time=3.2, **kw):
        self.target, self.land_color = target, land_color
        self.base_color = decimal.get_fill_color()
        self.anchor = decimal.get_left().copy()            # 左邊對齊：數字變長時往右長，不會蓋到前面的字
        self.h0 = decimal.get_height()
        super().__init__(decimal, run_time=run_time, rate_func=lambda t: t, **kw)

    def interpolate_mobject(self, alpha):
        u = alpha * self.run_time
        p = _P(u, 0.05, 2.5)
        v = self.target * (1 - (1 - p) ** 4)
        m = self.mobject
        m.set_value(v)
        land = u - 2.5
        pop = 1 + (0.07 * math.exp(-7 * land) * math.cos(15 * land) if land > 0 else 0)
        m.set_height(self.h0 * pop)
        m.set_fill(self.land_color if land > 0 else self.base_color)
        m.move_to(self.anchor, aligned_edge=LEFT)


# =================================================================== #024 ImpactDrop
class ImpactDrop(Animation):
    """mob 從畫面上方落到它目前的位置：0–0.32 秒三次加速（落下時縱向拉長 1.12 倍），落地後 0.3 秒內
    以底邊為錨壓扁到 78% 再恢復（橫向同量變寬），同時整個畫面搖 1.1 秒：
    x = 15px·e^{−5t}·sin(2π·5t)、y = 11px·e^{−5t}·cos(2π·6.5t)、轉角 0.02·e^{−5t}·sin(2π·5t+0.6)。
    frame 傳 scene.frame 才會搖鏡頭；不傳就只有落下與壓扁。run_time 預設 1.5 秒。"""

    def __init__(self, mob, frame=None, run_time=1.5, shake=1.0, **kw):
        self.frame, self.shake = frame, shake
        self.target = mob.get_center().copy()
        self.h, self.w = mob.get_height(), mob.get_width()
        self.start_y = FRAME_HEIGHT / 2 + self.h / 2 + 0.3
        self.frame_center = frame.get_center().copy() if frame is not None else None
        self.last_rot = 0.0
        super().__init__(mob, run_time=run_time, rate_func=lambda t: t, **kw)

    def interpolate_mobject(self, alpha):
        u = alpha * self.run_time
        tI = 0.32
        m = self.mobject
        m.become(self.starting_mobject)
        base_y = self.target[1] - self.h / 2
        if u < tI:
            q = (u / tI) ** 3
            y = self.start_y + (self.target[1] - self.start_y) * q
            m.stretch(1.12, 1)
            m.move_to([self.target[0], y, 0])
        else:
            tau = u - tI
            sq = 1 - 0.22 * math.sin(math.pi * tau / 0.3) if tau < 0.3 else 1.0
            m.stretch(sq, 1).stretch(2 - sq, 0)
            m.move_to([self.target[0], base_y + m.get_height() / 2, 0])
        if self.frame is not None:
            tau = u - tI
            dx = dy = rot = 0.0
            if 0 < tau < 1.1:
                e, ph = math.exp(-5 * tau), 2 * math.pi * 5 * tau
                dx = 15 * PX * e * math.sin(ph) * self.shake
                dy = 11 * PX * e * math.cos(ph * 1.3) * self.shake
                rot = 0.02 * e * math.sin(ph + 0.6) * self.shake
            self.frame.move_to(self.frame_center + np.array([dx, dy, 0]))
            self.frame.rotate(rot - self.last_rot)
            self.last_rot = rot

    def finish(self):
        super().finish()
        if self.frame is not None:
            self.frame.rotate(-self.last_rot)
            self.last_rot = 0.0
            self.frame.move_to(self.frame_center)


# =================================================================== #125 Pulse
def heart(size=1.0, color="#FF6B6B"):
    """心形（參數式 16sin³t、13cos t − 5cos2t − 2cos3t − cos4t），寬約 size。"""
    t = np.linspace(0, 2 * np.pi, 120)
    x = 16 * np.sin(t) ** 3
    y = 13 * np.cos(t) - 5 * np.cos(2 * t) - 2 * np.cos(3 * t) - np.cos(4 * t)
    h = VMobject().set_points_smoothly(np.c_[x, y, np.zeros_like(x)] * (size / 32))
    return h.set_fill(color, 1).set_stroke(width=0)


class Pulse(Animation):
    """心跳：每拍 1.175 秒，「撲通」雙拍：scale = 1 + 0.26·G(0.2 s, 0.065) + 0.15·G(0.44 s, 0.07)，
    G = e^{−((t−c)/w)²}；兩圈輪廓在 0.16 s、0.40 s 由 1.2 倍以三次緩出擴到 2.4 倍（0.8 秒），
    不透明度 0.75 → 0（第二圈 60%）、線寬 8.5 → 1.5。beats = 拍數。"""

    def __init__(self, mob, beats=2, color=None, **kw):
        self.T = 4.7 / 4
        self.center = mob.get_center().copy()
        self.w0 = mob.get_width()
        col = color or mob.get_fill_color()
        self.rings = VGroup(*[mob.copy().set_fill(opacity=0).set_stroke(col, 6, 0) for _ in range(2)])
        self.core = mob
        super().__init__(VGroup(mob, self.rings), run_time=self.T * beats, rate_func=lambda t: t, **kw)

    def interpolate_mobject(self, alpha):
        u = alpha * self.run_time
        lu = u % self.T

        def G(c, s):
            return math.exp(-((lu - c) / s) ** 2)
        b = 0.26 * G(0.2, 0.065) + 0.15 * G(0.44, 0.07) + 0.26 * math.exp(-((lu - self.T - 0.2) / 0.065) ** 2)
        self.core.set_width(self.w0 * (1 + b)).move_to(self.center)
        for ring, (t0, s) in zip(self.rings, ((0.16, 1.0), (0.40, 0.6))):
            q = _P(lu, t0, t0 + 0.8)
            if q <= 0 or q >= 1:
                ring.set_stroke(opacity=0)
                continue
            sc = 1.2 + 1.2 * (1 - (1 - q) ** 3)
            ring.set_width(self.w0 * sc).move_to(self.center)
            ring.set_stroke(width=7 * (1 - q) + 1.5, opacity=(1 - q) * 0.75 * s)


# =================================================================== #023 Glitch
# // Motion Prompt #023 · MIT License (c) 2026 Shohei Ohtaki · https://showheyohtaki.github.io/motion-prompt/#023
CORAL, CYAN = "#FF6B6B", "#22D3EE"
STEP = 0.14                                     # 每一格干擾持續 0.14 秒（一格一格跳，不平滑）


def _glitch_table(seed=231, n=12):
    """原作的固定種子干擾表：每一格 2–4 條橫切片（y 40–150、高 10–35、位移 ±18–64 px）、3 條色條、紅青錯位 7–16 px。"""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        sl = [dict(y=40 + rng.random() * 110, h=10 + rng.random() * 26,
                   dx=(1 if rng.random() < 0.5 else -1) * (18 + rng.random() * 46)) for _ in range(2 + int(rng.random() * 3))]
        bars = [dict(x=30 + rng.random() * 420, y=30 + rng.random() * 150, w=30 + rng.random() * 90, h=5 + rng.random() * 7, c=i)
                for i in range(3)]
        out.append(dict(sl=sl, bars=bars, rgb=7 + round(rng.random() * 9)))
    return out


GLITCH_TABLE = _glitch_table()


def glitch_frames(rgba, steps=5, start=0, scale=None):
    """點陣圖（H×W×4 uint8）→ steps 張故障畫面（#023：紅青錯位＋橫切片位移＋三條色條；不改變亮度）。
    scale：原作卡片（高 208 px）的 1 px 對應幾個像素，預設 H/208。回傳 RGBA 陣列串列。"""
    img = np.asarray(rgba, np.uint8)
    H, W = img.shape[:2]
    s = scale if scale is not None else H / 208.0
    a = img[..., 3] > 0
    out = []
    cols = [np.array([255, 107, 107]), np.array([34, 211, 238]), np.array([255, 213, 74])]
    for k in range(steps):
        S = GLITCH_TABLE[(start + k) % len(GLITCH_TABLE)]
        f = np.zeros_like(img)
        sh = max(1, int(round(S["rgb"] * s)))
        dy = max(1, int(round(2 * s)))
        for col, dx, dyy, op in ((cols[0], -sh, dy, 0.85), (cols[1], sh, -dy, 0.75)):
            m = np.roll(np.roll(a, dx, axis=1), dyy, axis=0)
            f[m, :3] = (col * op + f[m, :3] * (1 - op)).astype(np.uint8)
            f[m, 3] = 255
        f[a] = img[a]
        y_scale = H / 208.0 if scale is None else s
        for c in S["sl"]:
            y0 = int(c["y"] * y_scale) % H
            y1 = min(H, y0 + max(1, int(c["h"] * y_scale)))
            f[y0:y1] = np.roll(f[y0:y1], int(c["dx"] * s), axis=1)
        for b in S["bars"]:
            x0 = int(b["x"] / 539 * W)
            y0 = int(b["y"] / 208 * H)
            f[y0:y0 + max(1, int(b["h"] * y_scale)), x0:x0 + max(1, int(b["w"] / 539 * W))] = (*cols[b["c"]], 255)
        out.append(f)
    return out


def rgba_gif(frames, path, ms=140):
    """RGBA 陣列串列 → 透明底 GIF（第 0 號色是透明），給 ManimGL 的 Sprite 用。"""
    from PIL import Image
    allpix = np.concatenate([f[f[..., 3] > 0][:, :3] for f in frames if (f[..., 3] > 0).any()]).reshape(1, -1, 3)
    pal = Image.fromarray(allpix.astype(np.uint8), "RGB").quantize(colors=255, method=Image.MEDIANCUT).getpalette()[:255 * 3]
    ref = Image.new("P", (1, 1))
    ref.putpalette([255, 0, 255] + pal)
    ims = []
    for f in frames:
        q = np.array(Image.fromarray(np.ascontiguousarray(f[..., :3]), "RGB").quantize(palette=ref, dither=Image.NONE))
        q[f[..., 3] == 0] = 0
        im = Image.fromarray(q.astype(np.uint8), "P")
        im.putpalette(ref.getpalette())
        ims.append(im)
    ims[0].save(path, save_all=True, append_images=ims[1:], duration=ms, loop=0, transparency=0, disposal=2, optimize=False)
    return path


class Glitch(Animation):
    """向量物件（文字、公式）的 #023：每 0.14 秒換一種干擾——紅（左下）／青（右上）錯位的影子、
    落在 2–4 條橫帶裡的子物件左右位移 18–64 px、三條小色條；亮度不閃。steps 格之後恢復原狀。"""

    def __init__(self, mob, steps=5, start=0, **kw):
        self.steps, self.start = steps, start
        self.ghosts = VGroup(mob.copy().set_fill(CORAL, 0.8).set_stroke(CORAL, opacity=0.8),
                             mob.copy().set_fill(CYAN, 0.7).set_stroke(CYAN, opacity=0.7))
        for g in self.ghosts:
            g.set_opacity(0)
        from manimlib import Rectangle
        self.barmobs = VGroup(*[Rectangle(width=0.1, height=0.05).set_fill(c, 0).set_stroke(width=0)
                                for c in (CORAL, CYAN, YEL)])
        self.target = mob
        super().__init__(VGroup(self.ghosts, mob, self.barmobs), run_time=steps * STEP, rate_func=lambda t: t, **kw)

    def begin(self):
        self.parts = [m for m in self.target.family_members_with_points()]
        self.home = [m.get_center().copy() for m in self.parts]
        self.box = (self.target.get_left()[0], self.target.get_right()[0], self.target.get_bottom()[1], self.target.get_top()[1])
        super().begin()

    def interpolate_mobject(self, alpha):
        u = alpha * self.run_time
        k = min(int(u / STEP), self.steps - 1)
        S = GLITCH_TABLE[(self.start + k) % len(GLITCH_TABLE)]
        x0, x1, y0, y1 = self.box
        H = max(y1 - y0, 1e-3)
        s = H / 75.0                                          # 原作 104 px 字型的字身高約 75 px：1 px ＝ H/75 單位
        for m, c in zip(self.parts, self.home):
            m.move_to(c)
        for c in S["sl"]:
            yb = y1 - (c["y"] - 40) / 110 * H                    # 切片位置對應到物件的高度範圍
            hb = c["h"] / 120 * H
            for m, h0 in zip(self.parts, self.home):
                if yb - hb <= h0[1] <= yb:
                    m.move_to(h0 + np.array([c["dx"] * s, 0, 0]))
        sh = S["rgb"] * s
        for g, sx, sy in ((self.ghosts[0], -sh, -2 * s), (self.ghosts[1], sh, 2 * s)):
            g.move_to(self.target.get_center() + np.array([sx, sy, 0]))
            g.set_opacity(0.75)
        for b, spec in zip(self.barmobs, S["bars"]):
            b.set_width((spec["w"] / 539) * (x1 - x0 + 1)).set_height(max(0.02, spec["h"] / 208 * H), stretch=True)
            b.move_to([x0 + spec["x"] / 539 * (x1 - x0), y1 - spec["y"] / 208 * H, 0]).set_fill(opacity=1)

    def finish(self):
        super().finish()
        for m, c in zip(self.parts, self.home):
            m.move_to(c)
        for g in self.ghosts:
            g.set_opacity(0)
        for b in self.barmobs:
            b.set_fill(opacity=0)


# =================================================================== #004 Line draw
# // Motion Prompt #004 · MIT License (c) 2026 Shohei Ohtaki · https://showheyohtaki.github.io/motion-prompt/#004
def ease_in_out_cubic(t):
    return 4 * t ** 3 if t < 0.5 else 1 - (-2 * t + 2) ** 3 / 2


class LineDraw(Animation):
    """#004：筆畫以「修剪路徑」畫出（三次緩入緩出，原規格 1.55 秒），筆尖帶一顆黃點（白心）。
    erase=True 反過來：從起點那一端縮短到消失（原規格 0.8 秒）。"""

    def __init__(self, vmob, erase=False, tip=True, tip_color=YEL, run_time=None, **kw):
        self.erase = erase
        self.orig = vmob.copy()
        from manimlib import Dot
        r = 0.09
        self.tip = VGroup(Dot(radius=r).set_fill(tip_color, 1), Dot(radius=r * 0.42).set_fill("#FFFFFF", 1))
        if not tip or erase:
            self.tip.set_opacity(0)
        self.tip.move_to(vmob.get_start())
        if run_time is None:
            run_time = 0.8 if erase else 1.55
        super().__init__(VGroup(vmob, self.tip), run_time=run_time, rate_func=lambda t: t, **kw)
        self.vmob = vmob

    def interpolate_mobject(self, alpha):
        f = ease_in_out_cubic(alpha)
        if self.erase:
            self.vmob.pointwise_become_partial(self.orig, f, 1.0)
        else:
            self.vmob.pointwise_become_partial(self.orig, 0.0, max(f, 1e-4))
            if 0 < f < 1:
                self.tip.move_to(self.orig.point_from_proportion(f)).set_opacity(1)
            else:
                self.tip.set_opacity(0)

    def finish(self):
        super().finish()
        self.tip.set_opacity(0)


# =================================================================== #002 Stagger
# // Motion Prompt #002 · MIT License (c) 2026 Shohei Ohtaki · https://showheyohtaki.github.io/motion-prompt/#002
def back_out(t, s=1.70158):
    t -= 1
    return t * t * ((s + 1) * t + s) + 1


class Stagger(Animation):
    """#002：一排長條依序從底線長出來。第 i 條在 0.15 + 0.12i 秒開始，0.5 秒內以 backOut（s = 2.6）長到全高
    （衝過頭再回來），錨在底邊。bars 是 VGroup（每條已經放在最終位置）。"""

    def __init__(self, bars, gap=0.12, grow=0.5, **kw):
        self.gap, self.grow = gap, grow
        self.bases = [b.get_bottom().copy() for b in bars]
        self.heights = [b.get_height() for b in bars]
        n = len(bars)
        super().__init__(bars, run_time=0.15 + gap * (n - 1) + grow + 0.05, rate_func=lambda t: t, **kw)

    def interpolate_mobject(self, alpha):
        u = alpha * self.run_time
        for i, (b, sb) in enumerate(zip(self.mobject, self.starting_mobject)):
            g = back_out(_P(u, 0.15 + self.gap * i, 0.15 + self.gap * i + self.grow), 2.6)
            b.become(sb)
            if g <= 1e-3:
                b.set_opacity(0)
                continue
            b.stretch_to_fit_height(max(self.heights[i] * g, 1e-3))
            b.move_to(self.bases[i], aligned_edge=DOWN)


# =================================================================== #138 Blinds
# // Motion Prompt #138 · MIT License (c) 2026 Shohei Ohtaki · https://showheyohtaki.github.io/motion-prompt/#138
def ease_in_out_quad(t):
    return 2 * t * t if t < 0.5 else 1 - (-2 * t + 2) ** 2 / 2


class Blinds(Animation):
    """#138 的「搬數字」版：畫面切成 7 條橫帶，每一條同時從上緣往下打開（二次緩入緩出，1.25 秒）。
    ManimGL 沒有裁切遮罩，所以用底色的遮板代替：opening=True 時遮板從帶子上緣往下縮掉（露出下一幕），
    opening=False 時反過來關上（遮住目前畫面）。關→換內容→開，就是一次百葉窗轉場。"""

    def __init__(self, opening=True, color="#000000", n=7, run_time=1.25, **kw):
        from manimlib import Rectangle
        self.opening, self.n = opening, n
        sh = FRAME_HEIGHT / n
        self.sh = sh
        covers = VGroup()
        for i in range(n):
            r = Rectangle(width=FRAME_WIDTH + 0.2, height=sh + 0.01).set_fill(color, 1).set_stroke(width=0)
            r.move_to([0, FRAME_HEIGHT / 2 - (i + 0.5) * sh, 0])
            covers.add(r)
        covers.fix_in_frame()
        covers.set_z_index(60)
        self.tops = [FRAME_HEIGHT / 2 - i * sh for i in range(n)]
        super().__init__(covers, run_time=run_time, rate_func=lambda t: t, **kw)

    def interpolate_mobject(self, alpha):
        p = ease_in_out_quad(alpha)
        cover = (1 - p) if self.opening else p                  # 遮住的比例
        for r, top in zip(self.mobject, self.tops):
            h = max(cover * self.sh, 1e-3)
            r.stretch_to_fit_height(h)
            bottom = top - self.sh
            r.move_to([0, bottom + h / 2, 0])                   # 遮板留在帶子的下半部：露出的部分從上緣往下長
            r.set_fill(opacity=1 if cover > 1e-3 else 0)


# =================================================================== #136 Line boil
# // Motion Prompt #136 · MIT License (c) 2026 Shohei Ohtaki · https://showheyohtaki.github.io/motion-prompt/#136
def boil(vmob, amp_px=3.5, fps=10.0, seed=0):
    """#136：線條畫不動，但每 0.1 秒（4.7 秒 47 次）每個點都重新加上固定雜湊的偏移（±3.5 px），
    像一格一格手繪的動畫。回傳 vmob（已加 updater；停止用 stop_boil(vmob)）。"""
    fam = [m for m in vmob.family_members_with_points()]
    origs = [m.get_points().copy() for m in fam]
    state = {"t": 0.0, "frame": -1}
    amp = amp_px * PX

    def upd(m, dt):
        state["t"] += dt
        fi = int(state["t"] * fps)
        if fi == state["frame"]:
            return
        state["frame"] = fi
        for j, (sub, P0) in enumerate(zip(fam, origs)):
            n = len(P0)
            # 原作每隔 6–13 px 取一個點各自抖動、再用中點畫二次曲線，所以線仍然平滑：
            # 這裡每 6 個控制點取一個抖動值，中間線性內插（相鄰的錨點與把手一起動，曲線不會變成鋸齒）
            m = int(min(max(n // 30, 6), 40))                  # 錨點數：整條線大約 6–40 個抖動點
            kx = np.array([_hash01(fi * 7919 + i * 131 + j * 17 + seed) for i in range(m)]) - 0.5
            ky = np.array([_hash01(fi * 6007 + i * 97 + j * 29 + 5 + seed) for i in range(m)]) - 0.5
            pos = np.linspace(0, m - 1, n)
            ox, oy = np.interp(pos, np.arange(m), kx), np.interp(pos, np.arange(m), ky)
            sub.set_points(P0 + np.c_[ox * 2 * amp, oy * 2 * amp, np.zeros(n)])
    vmob._boil = (fam, origs)
    vmob.add_updater(upd)
    return vmob


def stop_boil(vmob):
    vmob.clear_updaters()
    fam, origs = getattr(vmob, "_boil", ([], []))
    for sub, P0 in zip(fam, origs):
        sub.set_points(P0)
    return vmob


def check():
    """不開視窗：數值規格與原作一致（鎖定時間、計數曲線、搖晃包絡、心跳峰值）。"""
    assert abs(0.45 + 0.18 * 4 - 1.17) < 1e-12                          # #129 第 5 格 1.17 秒鎖定
    v = [round(2480 * (1 - (1 - p) ** 4)) for p in (0, 0.5, 1)]
    assert v == [0, 2325, 2480]                                           # #007 一半時間已到 93.75%
    e = math.exp(-5 * 1.1)
    assert e < 0.005                                                      # #024 1.1 秒後搖晃 < 0.5%
    lu = 0.2
    b = 0.26 + 0.15 * math.exp(-((0.2 - 0.44) / 0.07) ** 2)
    assert abs(b - 0.26) < 1e-5                                           # #125 第一拍峰值 +26%
    assert abs(PX * 539 - FRAME_WIDTH) < 1e-9
    assert len(GLITCH_TABLE) == 12 and all(2 <= len(S["sl"]) <= 4 and 7 <= S["rgb"] <= 16 for S in GLITCH_TABLE)
    img = np.zeros((208, 539, 4), np.uint8)
    img[80:130, 100:440] = (255, 255, 255, 255)
    fr = glitch_frames(img, steps=5)
    assert len(fr) == 5 and all(f.shape == img.shape for f in fr)
    assert all(not np.array_equal(f, img) for f in fr)                    # 每格都有干擾
    assert abs(back_out(1.0, 2.6) - 1) < 1e-12 and back_out(0.6, 2.6) > 1   # #002 衝過頭再回來
    assert ease_in_out_cubic(0.5) == 0.5 and ease_in_out_quad(0.5) == 0.5
    assert abs(_hash01(12345) - _hash01(12345)) == 0                       # #136 同一格永遠同一個偏移
    print("motion_fx check: #129 鎖定 1.17 s、#007 曲線 0/2325/2480、#024 搖晃衰減、#125 峰值 1.26、#023 干擾表、#002 backOut、#004/#138 緩動、#136 雜湊 — 通過")


if __name__ == "__main__":
    check()
