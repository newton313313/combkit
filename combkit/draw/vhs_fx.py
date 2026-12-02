"""
vhs_fx —— VHS 錄影帶／analog horror 的外觀（ManimGL 1.7.2）。從 walk017 LecNew「離格通知」影片（analog_rw）整理出來。

畫面：VHS 藍底、掃描線、四角暗角、白色雜訊短線（每格都換）、左上「▶ PLAY」、右上頻道「CH 2.24」、
左下 OSD 方框字時間碼「2025年12月32日 00:MM:SS」（照影片時間走，clock0 讓好幾幕接得起來）。
效果：疊影字 ghost（三層暗色殘影＋紅色錯位）、OSD 方框字 osd／osd_number、OSD 計數器 count_osd（#007 的速度曲線）、
雜訊密度 set_noise、追蹤帶 tracking、畫面上下跳 roll、訊號入侵 intrude（預設是莫比烏斯天使，每次花紋微妙不同）、
SMPTE 彩條 color_bars（加 1 kHz 測試音）。
聲音：tone_wav（測試音）、static_wav（靜電）、radio_voice（把任何旁白 wav 做成舊電視／收音機聲：300–3400 Hz、壓縮、軟削波）。
1.224.0（整理自續集「離格通知２」，analog_rw2）：
    vhs_photo(path)        照片／AI 圖 → 褪色、偏 VHS 藍、紅色錯位幾 px 的 ImageMobject（快取；keep_alpha 保留透明，
                           半透明的地方可以把別的東西放在圖的「後面」透出來）
    img_point(px, py, …)   原圖的像素座標 → 畫面座標（圖放在原點、高 height 時），用來把字疊在門牌、螢幕上
    scene.flash(mob, 2)    閃現幾格（潛意識畫面；逐格播放才看得清楚）
    morse_wav(word)、color_bars(morse="SOS")   測試音打出摩斯電碼（彩蛋）
    clock_json／write_clock_json(...)          好幾幕各自渲染時，把前面各幕的長度加起來當下一幕的起始時間碼

    from combkit.draw.vhs_fx import *

    class MyTape(VHSScene):
        clock0 = 150                      # 這一幕開始時的時間碼（秒）
        def construct(self):
            self.color_bars(hold=2)
            ...
            self.add(ghost("離格通知", 72).move_to(UP))
            self.tracking(True); self.roll(); self.intrude(frames=2); self.tracking(False)

字型：OSD_FONT（英數，預設 Consolas）與 CJK_FONT（中文，預設微軟正黑體）是模組變數，可以改。
材質快取在 combkit/draw/cache/vhs/。radio_voice 需要 ffmpeg。
    python -m combkit.draw.vhs_fx          # 不開視窗的檢查
"""
from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import wave
from pathlib import Path

import numpy as np
from PIL import Image
from manimlib import (DL, DOWN, FRAME_HEIGHT, FRAME_WIDTH, LEFT, ORIGIN, RIGHT, UL, UP, UR, BackgroundRectangle, Group,
                      ImageMobject, Polygon, Rectangle, Scene, Sprite, Text, UpdateFromAlphaFunc, VGroup, linear)

VHSBLUE = "#1F25C9"
OSDBOX = "#0B0F5C"
VHSRED = "#FF5A3C"
VHSWHITE = "#F4F4FF"
VHSCYAN = "#4FF0FF"
# OSD 的英數字型。Windows 的 OCR A Extended、Lucida Console 在 ManimGL 的 Pango 裡載不進來（會退回 Sans，
# 註冊字型檔也一樣），Consolas 可以；有 VCR OSD Mono 之類的字型可以自己改這個變數。
OSD_FONT = "Consolas"
CJK_FONT = "Microsoft JhengHei"          # 不要把字型常數取名 BOLD：會蓋掉 manimlib 的字重常數
BARS = ["#BFBFBF", "#BFBF00", "#00BFBF", "#00BF00", "#BF00BF", "#BF0000", "#0000BF"]
SR = 44100

CACHE = Path(__file__).resolve().parent / "cache" / "vhs"


# ================================================================== 材質
def _cached(name: str, make) -> str:
    p = CACHE / name
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        make(p)
    return str(p)


def _scanlines(p, period=9, dark=4, alpha=28):
    a = np.zeros((1080, 16, 4), np.uint8)
    for y in range(0, 1080, period):
        a[y:y + dark, :, 3] = alpha
    Image.fromarray(a).save(p)


def _vignette(p, start=0.62, strength=150):
    w, h = 640, 360
    y, x = np.mgrid[0:h, 0:w]
    r = np.maximum(np.abs(x - w / 2) / (w / 2), np.abs(y - h / 2) / (h / 2))
    img = np.zeros((h, w, 4), np.uint8)
    img[..., 3] = (np.clip((r - start) / (1 - start), 0, 1) ** 1.8 * strength).astype(np.uint8)
    Image.fromarray(img).save(p)


def noise_gif(n_dash: int = 70, frames: int = 12, band: tuple | None = None, seed: int = 5) -> str:
    """白色雜訊短線（透明底，480×270，frames 張循環）。band=(y0, y1)（0–1，從上算）時另加追蹤帶與紅線。"""
    name = f"noise_{n_dash}_{frames}_{seed}" + (f"_b{int(band[0] * 100)}_{int(band[1] * 100)}" if band else "") + ".gif"
    p = CACHE / name
    if p.exists():
        return str(p)
    CACHE.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    W, H = 480, 270
    ims = []
    for _ in range(frames):
        q = np.zeros((H, W), np.uint8)
        for _ in range(n_dash):
            x, y = rng.integers(0, W), rng.integers(0, H)
            q[y, x:x + rng.integers(1, 12)] = 1
        if band is not None:
            y0, y1 = int(band[0] * H), int(band[1] * H)
            yy = max(y0 + int(rng.integers(-3, 4)), 0)
            q[yy:y1, :][rng.random((y1 - yy, W)) < 0.10] = 1
            for _ in range(70):
                y, x = rng.integers(yy, y1), rng.integers(0, W)
                q[y, x:x + rng.integers(4, 40)] = 1
            q[min(y1, H - 1), :] = 2
        im = Image.fromarray(q, "P")
        im.putpalette([255, 0, 255, 244, 244, 255, 255, 90, 60] + [0, 0, 0] * 253)
        ims.append(im)
    ims[0].save(p, save_all=True, append_images=ims[1:], duration=67, loop=0, transparency=0, disposal=2)
    return str(p)


def _loop_sprite(path: str, opacity: float = 1.0, z: int = 55) -> Sprite:
    s = Sprite(path, height=FRAME_HEIGHT, loop=True, preload=True).set_width(FRAME_WIDTH, stretch=True)
    s.set_opacity(opacity)
    s.add_updater(lambda m, dt: m.increment_time(dt))
    s.fix_in_frame()
    s.set_z_index(z)
    return s


# ================================================================== 聲音
def _write_wav(p, x):
    x = np.clip(np.asarray(x, float), -1, 1)
    with wave.open(str(p), "wb") as w:
        w.setnchannels(1)
        w.setsampwidth(2)
        w.setframerate(SR)
        w.writeframes((x * 32767).astype("<i2").tobytes())


def tone_wav(seconds: float = 3.0, freq: float = 1000.0) -> str:
    """測試音（彩條用），頭尾 20 ms 淡入淡出。"""
    def make(p):
        t = np.arange(int(SR * seconds)) / SR
        _write_wav(p, 0.5 * np.sin(2 * np.pi * freq * t) * np.minimum(1, np.minimum(t / 0.02, (seconds - t) / 0.02)))
    return _cached(f"tone{int(freq)}_{seconds:.2f}.wav", make)


def static_wav(seconds: float = 0.5, seed: int = 3) -> str:
    """靜電聲：白雜訊＋隨機斷續，頭尾淡入淡出。"""
    def make(p):
        rng = np.random.default_rng(seed)
        n = int(SR * seconds)
        x = rng.normal(0, 0.35, n)
        gate = np.repeat(rng.random(n // 441 + 1) < 0.8, 441)[:n]
        env = np.minimum(1, np.minimum(np.arange(n) / 400, (n - np.arange(n)) / 2000))
        _write_wav(p, x * gate * env)
    return _cached(f"static_{seconds:.2f}_{seed}.wav", make)


def radio_voice(src: str, out: str | None = None) -> str:
    """任何旁白 wav → 舊電視／收音機聲（300–3400 Hz 帶通、壓縮、軟削波）。out 預設是 src 旁邊的 <名>_radio.wav。"""
    out = out or str(Path(src).with_name(Path(src).stem + "_radio.wav"))
    if not Path(out).exists():
        subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", str(src), "-af",
                        "highpass=f=300,lowpass=f=3400,acompressor=threshold=-18dB:ratio=4:attack=5:release=60,"
                        "volume=2.2,asoftclip=type=tanh,volume=0.75", out], check=True)
    return out


# ================================================================== 文字
def vtxt(s: str, size: float = 30, color=VHSWHITE, font: str | None = None, bold: bool = False) -> Text:
    return Text(s, font=font or CJK_FONT, font_size=size, fill_color=color, weight="BOLD" if bold else "NORMAL")


def ghost(s: str, size: float = 34, color=VHSWHITE, font: str | None = None) -> VGroup:
    """疊影字：三層暗藍殘影往右下、一層紅色錯位、主字在最上（最後一個子物件是主字）。"""
    base = Text(s, font=font or CJK_FONT, font_size=size, weight="BOLD")
    u = base.get_height()
    layers = VGroup()
    for (dx, dy, col) in ((0.07, -0.065, "#05062E"), (0.035, -0.03, "#0A0E55"), (-0.03, 0.025, "#121A80"),
                          (0.025, 0.01, "#9B3A6B")):
        layers.add(base.copy().set_fill(col, 1).shift(np.array([dx, dy, 0]) * u))
    layers.add(base.copy().set_fill(color, 1))
    return layers


def osd(s: str, size: float = 30) -> VGroup:
    """OSD 方框字：每個字一個深藍方框；| 分段（段與段之間空一格）。"""
    parts = VGroup()
    for seg in s.split("|"):
        g = VGroup()
        for ch in seg:
            t = Text(ch, font=OSD_FONT if ch.isascii() else CJK_FONT, font_size=size, fill_color=VHSWHITE)
            box = Rectangle(width=max(t.get_width(), size * 0.012) + 0.06, height=size * 0.024 + 0.06)
            box.set_fill(OSDBOX, 1).set_stroke(width=0)
            t.move_to(box)
            g.add(VGroup(box, t))
        parts.add(g.arrange(RIGHT, buff=0.025))
    return parts.arrange(RIGHT, buff=size * 0.009)


def osd_number(n: int, digits: int, size: float = 40, prefix: str = "第", suffix: str = "步") -> VGroup:
    """OSD 方框數字，例如 osd_number(1000, 6) → 「第 001000 步」。prefix／suffix 給空字串就不加。"""
    return osd("|".join(x for x in (prefix, f"{n:0{digits}d}", suffix) if x), size)


def count_osd(scene: Scene, mob: VGroup, n0: int, n1: int, digits: int, run_time: float = 2.0, size: float = 40,
              prefix: str = "第", suffix: str = "步"):
    """OSD 計數器：mob（osd_number 做的）從 n0 跳到 n1，速度照 Motion Prompt #007 的 1 − (1 − t)^4。"""
    def upd(m, a):
        v = int(round(n0 + (n1 - n0) * (1 - (1 - a) ** 4)))
        m.become(osd_number(v, digits, size, prefix, suffix).move_to(m))
    scene.play(UpdateFromAlphaFunc(mob, upd), run_time=run_time, rate_func=linear)


# ================================================================== 莫比烏斯天使（訊號入侵用）
_VARIANT = {"base": 0, "n": 0}


def next_variant() -> int:
    """下一個花紋變體。VHSScene 每一幕從自己的編號起算，所以不同幕不重複、同一幕重新渲染結果相同。"""
    _VARIANT["n"] += 1
    return _VARIANT["base"] + _VARIANT["n"]


def angel_sprite(height: float = 6.0, variant: int | None = None, angle: float = 0.0, frames: int = 72):
    """莫比烏斯天使（combkit.mobius_angel）的 StackSprite。variant=None：每次換一個花紋變體（細節微妙不同）；
    variant=0：原本的花紋。第一次用某個變體要算十幾秒（之後有快取）。"""
    from combkit.draw.sprite_stack_draw import StackSprite
    from combkit.mobius_angel import mobius_angel_volume
    v = next_variant() if variant is None else int(variant)
    s = StackSprite(mobius_angel_volume(variant=v), height=height, frames=frames, angle=angle, shadow=False)
    s.variant = v
    return s


# ================================================================== 圖片
def vhs_photo(path, height: float = 8.0, fade: float = 0.78, blue: float = 0.14, shift_px: int = 4,
              keep_alpha: bool = False) -> ImageMobject:
    """照片 → VHS 版本：彩度乘 fade、和 VHS 藍混 blue、紅色通道往右錯 shift_px 像素。快取在 cache/vhs/ph_*.png。
    16:9 附近的圖用 height=8 剛好鋪滿畫面（2752×1536 的圖寬 14.33，比畫面略寬，不會露邊）。
    keep_alpha=True 保留原圖的透明度：半透明的地方，放在圖後面（z_index 較小）的物件會透出來。"""
    src = Path(path)
    key = hashlib.md5(f"{src.resolve()}|{fade}|{blue}|{shift_px}|{keep_alpha}|{src.stat().st_mtime}".encode()).hexdigest()[:10]

    def make(out):
        a = np.asarray(Image.open(src).convert("RGBA")).astype(float)
        rgb, al = a[..., :3], a[..., 3:]
        grey = rgb.mean(axis=2, keepdims=True)
        rgb = grey + (rgb - grey) * fade
        rgb = rgb * (1 - blue) + np.array([31, 37, 201]) * blue
        if shift_px:
            rgb[..., 0] = np.roll(rgb[..., 0], shift_px, axis=1)
        out_a = np.concatenate([np.clip(rgb, 0, 255), al if keep_alpha else np.full_like(al, 255)], axis=2)
        Image.fromarray(out_a.astype(np.uint8), "RGBA").save(out)
    return ImageMobject(_cached(f"ph_{src.stem}_{key}.png", make)).set_height(height)


def img_point(px: float, py: float, W: int, H: int, height: float = 8.0, center=ORIGIN):
    """原圖（W×H 像素）的像素座標 → 畫面座標；圖放在 center、高 height（和 vhs_photo 相同的放法）。"""
    w = height * W / H
    return np.array([(px / W - 0.5) * w, (0.5 - py / H) * height, 0]) + np.asarray(center, float)


# ================================================================== 摩斯電碼
MORSE = {"A": ".-", "B": "-...", "C": "-.-.", "D": "-..", "E": ".", "F": "..-.", "G": "--.", "H": "....", "I": "..",
         "J": ".---", "K": "-.-", "L": ".-..", "M": "--", "N": "-.", "O": "---", "P": ".--.", "Q": "--.-", "R": ".-.",
         "S": "...", "T": "-", "U": "..-", "V": "...-", "W": ".--", "X": "-..-", "Y": "-.--", "Z": "--..",
         "0": "-----", "1": ".----", "2": "..---", "3": "...--", "4": "....-", "5": ".....", "6": "-....",
         "7": "--...", "8": "---..", "9": "----."}


def morse_seconds(word: str, unit: float = 0.09, lead: float = 0.35) -> float:
    """morse_wav 打完 word 需要的秒數（點 1 單位、劃 3 單位、符號間 1、字母間 3、字間 7）。"""
    t = lead
    for ch in word.upper():
        if ch == " ":
            t += 4 * unit
            continue
        for sym in MORSE[ch]:
            t += unit * (1 if sym == "." else 3) + unit
        t += 2 * unit
    return t


def morse_wav(word: str, seconds: float | None = None, unit: float = 0.09, freq: float = 1000.0) -> str:
    """測試音（freq Hz）打出 word 的摩斯電碼；seconds 不足時自動加長，多的補靜音。"""
    seconds = max(seconds or 0, morse_seconds(word, unit) + 0.2)

    def make(p):
        n = int(SR * seconds)
        x = np.zeros(n)
        t0 = 0.35
        for ch in word.upper():
            if ch == " ":
                t0 += 4 * unit
                continue
            for sym in MORSE[ch]:
                d = unit * (1 if sym == "." else 3)
                i0, i1 = int(t0 * SR), int((t0 + d) * SR)
                tt = np.arange(i1 - i0) / SR
                x[i0:i1] = 0.5 * np.sin(2 * np.pi * freq * tt) * np.minimum(1, np.minimum(tt / 0.004, (d - tt) / 0.004))
                t0 += d + unit
            t0 += 2 * unit
        _write_wav(p, x)
    return _cached(f"morse_{word.upper().replace(' ', '_')}_{seconds:.2f}_{unit}_{int(freq)}.wav", make)


def decode_morse(wav: str, unit: float = 0.09) -> str:
    """把 morse_wav 的聲音解回字（給檢查用）。"""
    with wave.open(wav) as w:
        x = np.frombuffer(w.readframes(w.getnframes()), "<i2").astype(float)
        sr = w.getframerate()
    on = np.convolve(np.abs(x) > 1000, np.ones(int(sr * 0.003)), "same") > 0
    d = np.diff(on.astype(int))
    st, en = np.where(d == 1)[0], np.where(d == -1)[0]
    inv = {v: k for k, v in MORSE.items()}
    out, cur = "", ""
    for i in range(len(st)):
        cur += "." if (en[i] - st[i]) / sr < 2 * unit else "-"
        gap = (st[i + 1] - en[i]) / sr if i + 1 < len(st) else 99
        if gap > 2 * unit:
            out += inv[cur]
            cur = ""
            if gap > 5 * unit and i + 1 < len(st):
                out += " "
    return out


# ================================================================== 好幾幕的時間碼
def write_clock_json(path, scenes, video_dir, start: int = 150, upto: str | None = None) -> dict:
    """scenes 依序播放；每一幕的起始時間碼 = start + 前面各幕影片（video_dir/<幕>.mp4，用 ffprobe 量）的長度。
    遇到 upto 或第一個還沒渲染的幕就停。寫成 json（VHSScene.clock_json 讀它）並回傳 dict。"""
    clock, t = {}, float(start)
    for s in scenes:
        clock[s] = int(t)
        v = Path(video_dir) / f"{s}.mp4"
        if s == upto or not v.exists():
            break
        t += float(subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", str(v)],
                                  capture_output=True, text=True).stdout.strip())
    Path(path).write_text(json.dumps(clock, indent=1), encoding="utf-8")
    return clock


# ================================================================== 場景
class VHSScene(Scene):
    """VHS 錄影帶外觀的場景。子類別照常寫 construct()。"""
    clock0 = 0                    # 這一幕開始時的時間碼（秒）
    noise_dashes = 70             # 雜訊短線的密度
    noise_opacity = 0.55
    channel = "CH 2.24"
    date = "2025年12月32日"
    bg = VHSBLUE
    sound_fx = True               # roll / intrude 配靜電聲
    clock_json = None             # 路徑：有這個 json（write_clock_json 寫的）時，clock0 改讀 json[類別名稱]

    def setup(self):
        super().setup()
        if self.clock_json:
            try:
                self.clock0 = json.loads(Path(self.clock_json).read_text(encoding="utf-8")).get(type(self).__name__, self.clock0)
            except (OSError, ValueError):
                pass
        import zlib
        _VARIANT["base"] = 1 + (zlib.crc32(type(self).__name__.encode()) % 9973) * 100
        _VARIANT["n"] = 0
        self.backdrop = Rectangle(width=FRAME_WIDTH + 0.1, height=FRAME_HEIGHT + 0.1).set_fill(self.bg, 1).set_stroke(width=0)
        self.backdrop.fix_in_frame()
        self.backdrop.set_z_index(-100)
        sl = ImageMobject(_cached("scanlines.png", _scanlines), height=FRAME_HEIGHT).set_width(FRAME_WIDTH, stretch=True)
        vg = ImageMobject(_cached("vignette.png", _vignette), height=FRAME_HEIGHT).set_width(FRAME_WIDTH, stretch=True)
        self.noise = _loop_sprite(noise_gif(self.noise_dashes), self.noise_opacity)
        tri = Polygon(LEFT * 0.12 + UP * 0.12, LEFT * 0.12 + DOWN * 0.12, RIGHT * 0.12).set_fill(VHSWHITE, 1).set_stroke(width=0)
        play = VGroup(tri, Text("PLAY", font=OSD_FONT, font_size=30, fill_color=VHSWHITE)).arrange(RIGHT, buff=0.18)
        play.to_corner(UL, buff=0.35)
        ch = Text(self.channel, font=OSD_FONT, font_size=30, fill_color=VHSWHITE).to_corner(UR, buff=0.35)
        self.clock = VGroup()
        self._last_sec = -1
        self._track = None
        self._update_clock()
        self.overlay = Group(sl, vg, self.noise, play, ch)
        for m in self.overlay:
            m.fix_in_frame()
            m.set_z_index(55)
        self.add(self.backdrop, self.overlay, self.clock)

    # ---------------------------------------------------------------- 時間碼
    def clock_text(self, sec: int) -> VGroup:
        hh, rem = divmod(int(sec), 3600)
        mm, ss = divmod(rem, 60)
        return osd(f"{self.date}|{hh:02d}:{mm:02d}:{ss:02d}", 26).to_corner(DL, buff=0.32)

    def _update_clock(self):
        sec = self.clock0 + int(self.get_time())
        if sec == self._last_sec:
            return
        self._last_sec = sec
        new = self.clock_text(sec)
        new.fix_in_frame()
        new.set_z_index(56)
        if len(self.clock):
            self.clock.become(new)
        else:
            self.clock.add(*new.submobjects)
            self.clock.fix_in_frame()
            self.clock.set_z_index(56)
            self.clock.add_updater(lambda m, dt: self._update_clock())

    # ---------------------------------------------------------------- 效果
    def set_noise(self, n_dash: int):
        """換雜訊密度（故障段落加大，例如 320、1400）。"""
        new = _loop_sprite(noise_gif(n_dash, seed=n_dash), self.noise_opacity if n_dash < 400 else 0.75)
        self.noise.clear_updaters()
        self.remove(self.noise)
        self.noise = new
        self.add(new)

    def tracking(self, on: bool = True, y=(0.72, 0.80), dashes: int = 260):
        """追蹤帶（雜訊帶＋紅線，y 是從上算的比例）；on=False 拿掉。"""
        if self._track is not None:
            self._track.clear_updaters()
            self.remove(self._track)
            self._track = None
        if on:
            self._track = _loop_sprite(noise_gif(dashes, band=tuple(y), seed=9), 1.0, z=54)
            self.add(self._track)

    def roll(self, n: int = 6, amp: float = 0.35):
        """訊號不穩：整個畫面上下跳 n 格（OSD 疊層固定不動）。"""
        base = self.frame.get_center().copy()
        rng = np.random.default_rng(n * 13 + int(self.get_time() * 10))
        if self.sound_fx:
            self.add_sound(static_wav(n / 15 + 0.2), gain=-6)
        for _ in range(n):
            self.frame.move_to(base + np.array([rng.normal(0, 0.05), rng.choice([-1, 1]) * rng.uniform(0.1, amp), 0]))
            self.wait(1 / 15)
        self.frame.move_to(base)

    def intrude(self, mob=None, frames: int = 2, height: float = 11.0, at=ORIGIN):
        """訊號入侵：mob（預設是莫比烏斯天使，每次花紋微妙不同）閃現 frames 格（30 fps），配靜電。"""
        m = mob if mob is not None else angel_sprite(height=height)
        m.move_to(at)
        m.set_z_index(40)
        if self.sound_fx:
            self.add_sound(static_wav(0.4, seed=7), gain=-2)
        self.add(m)
        self.wait(frames / 30)
        m.clear_updaters()
        self.remove(m)
        return m

    def flash(self, mob, frames: int = 2, gain: float = -8):
        """mob 閃現 frames 格（30 fps）就消失，配一點靜電。潛意識畫面：逐格播放才看得清楚。"""
        if self.sound_fx:
            self.add_sound(static_wav(0.3, seed=11), gain=gain)
        self.add(mob)
        self.wait(frames / 30)
        self.remove(mob)

    def color_bars(self, hold: float = 3.0, tone: bool = True, title: str = "請稍候", source: str | None = None,
                   morse: str | None = None):
        """SMPTE 彩條（上 70% 七色、下 30% PLUGE），中間黑底白字；tone=True 加 1 kHz 測試音；
        morse="SOS" 時測試音改成摩斯電碼（hold 不夠長會自動加長）。回傳彩條（要自己 remove）。"""
        if morse:
            hold = max(hold, morse_seconds(morse) + 0.3)
        cols = VGroup(*[Rectangle(width=FRAME_WIDTH / 7 + 0.01, height=FRAME_HEIGHT * 0.7).set_fill(c, 1).set_stroke(width=0)
                        for c in BARS]).arrange(RIGHT, buff=0).to_edge(UP, buff=0)
        low = VGroup(*[Rectangle(width=w, height=FRAME_HEIGHT * 0.3).set_fill(c, 1).set_stroke(width=0)
                       for c, w in (("#00214C", 2.6), ("#FFFFFF", 2.6), ("#32006A", 2.6), ("#000000", 3.0),
                                    ("#131313", 2.0), ("#000000", FRAME_WIDTH - 12.8))]).arrange(RIGHT, buff=0).to_edge(DOWN, buff=0)
        t1 = Text(title, font=CJK_FONT, font_size=44, fill_color=VHSWHITE)
        g1 = VGroup(BackgroundRectangle(t1, fill_opacity=1, buff=0.18).set_fill("#000000", 1), t1).move_to(UP * 1.0)
        src = source if source is not None else f"訊號來源：{self.channel}"
        t2 = Text(src, font=CJK_FONT, font_size=26, fill_color=VHSWHITE)
        g2 = VGroup(BackgroundRectangle(t2, fill_opacity=1, buff=0.1).set_fill("#000000", 1), t2).next_to(g1, DOWN, buff=0.35)
        tone_t = Text("1 kHz  TONE", font=OSD_FONT, font_size=24, fill_color=VHSWHITE).move_to(DOWN * 1.55)
        bars = Group(cols, low, g1, g2, tone_t)
        bars.set_z_index(10)
        self.add(bars)
        if morse:
            self.add_sound(morse_wav(morse, hold), gain=-14)
        elif tone:
            self.add_sound(tone_wav(hold), gain=-14)
        self.wait(hold)
        return bars


# ================================================================== 檢查
def check() -> None:
    """不開視窗的檢查：雜訊 GIF 的格數與透明、追蹤帶的紅線、OSD 的字數、疊影字的層數、聲音檔長度、收音機濾波。"""
    import av
    p = noise_gif(40, frames=6, seed=1)
    with av.open(p) as c:
        fr = [f.to_ndarray(format="rgba") for f in c.decode(c.streams.video[0])]
    assert len(fr) == 6 and all(f.shape == (270, 480, 4) for f in fr)
    lit = [(f[..., 3] > 0).mean() for f in fr]
    assert all(0 < x < 0.05 for x in lit), lit                         # 稀疏的短線，其他透明
    assert not np.array_equal(fr[0], fr[1]), "每格的雜訊要不同"
    pb = noise_gif(200, frames=3, band=(0.7, 0.8), seed=2)
    with av.open(pb) as c:
        f0 = next(iter(c.decode(c.streams.video[0]))).to_ndarray(format="rgba")
    red_row = int(0.8 * 270)
    assert (f0[red_row, :, 0] > 200).mean() > 0.95 and (f0[red_row, :, 1] < 120).mean() > 0.95, "追蹤帶底下的紅線"
    band_fill = (f0[int(0.72 * 270):red_row, :, 3] > 0).mean()
    assert band_fill > 3 * (f0[:int(0.6 * 270), :, 3] > 0).mean(), "追蹤帶比其他地方密"
    o = osd("2025年12月32日|00:01:05", 26)
    assert len(o) == 2 and len(o[0]) == 11 and len(o[1]) == 8, [len(x) for x in o]
    n = osd_number(42, 6)
    assert [len(x) for x in n] == [1, 6, 1]
    assert len(ghost("離格", 40)) == 5
    for word in ("SARAN", "SOS 24"):
        assert decode_morse(morse_wav(word)) == word, word
    img = np.zeros((90, 160, 4), np.uint8)
    img[..., 0], img[..., 3] = 200, 255
    img[30:60, 60:100, 3] = 120                                        # 半透明的「照片框」
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "t.png"
        Image.fromarray(img, "RGBA").save(src)
        ph = vhs_photo(src, keep_alpha=True)
        got = np.asarray(Image.open(sorted(CACHE.glob("ph_t_*.png"))[-1]))
        assert got[45, 80, 3] == 120 and got[0, 0, 3] == 255, "keep_alpha"
        assert got[0, 10, 2] > 20 and got[0, 10, 0] < 200, "偏藍、褪色"
        assert abs(ph.get_height() - 8.0) < 1e-6
    assert np.allclose(img_point(1376, 768, 2752, 1536), 0) and np.allclose(img_point(0, 0, 2752, 1536, 8.0), [-8 * 2752 / 1536 / 2, 4, 0])
    for f, sec in ((tone_wav(0.5), 0.5), (static_wav(0.3), 0.3)):
        with wave.open(f) as w:
            assert w.getframerate() == SR and abs(w.getnframes() / SR - sec) < 0.01
    if shutil.which("ffmpeg"):
        import tempfile
        with tempfile.TemporaryDirectory() as td:
            src = Path(td) / "white.wav"
            _write_wav(src, np.random.default_rng(0).normal(0, 0.2, SR))
            out = radio_voice(str(src))
            with wave.open(out) as w:
                y = np.frombuffer(w.readframes(w.getnframes()), "<i2").astype(float)
                sr = w.getframerate()
            spec = np.abs(np.fft.rfft(y)) ** 2
            fq = np.fft.rfftfreq(len(y), 1 / sr)
            mid, hi = spec[(fq > 800) & (fq < 2500)].mean(), spec[fq > 8000].mean()
            assert hi < mid / 30, (mid, hi)                              # 高頻被切掉
        print("vhs_fx check: 雜訊 GIF、追蹤帶、OSD、疊影字、摩斯電碼、VHS 照片、測試音／靜電、收音機濾波（高頻 −{:.0f} dB）".format(
            10 * np.log10(mid / hi)))
    else:
        print("vhs_fx check: 雜訊 GIF、追蹤帶、OSD、疊影字、摩斯電碼、VHS 照片、測試音／靜電（沒有 ffmpeg，略過收音機濾波）")


if __name__ == "__main__":
    check()
