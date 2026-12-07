"""
weird_sound.py —— 怪核教學影片的聲音：旁白軌、音效、白雜訊、配樂、混音（不需要 ManimGL；要 ffmpeg／ffprobe）

場景（combkit.draw.weird_film.FilmScene）輸出時，把旁白與音效的時刻記在 <類別><尾巴>.cues.json。這裡把它們變成聲音：

    sfx(name, dur, rng)                          一個音效（全部用 numpy 合成，沒有外部音效檔），峰值 1
    weird_voice(x, amount)                       把旁白弄得機械、怪一點（環形調變＋梳狀濾波＋降取樣＋磁帶飄移＋窄頻）；長度不變
    scene_tracks(cues, seconds, voice_dir, …)    一幕的 (旁白, 音效＋白雜訊)，兩條 44.1 kHz 單聲道 float32
    make_music(path, music_dir, playlist, finale, total)   把曲目接到夠長、交叉淡化、最後一首剛好在片尾結束
    make_film(files, out, music_dir, playlist, finale, voice_dir, …)   接片＋混音＋ .srt ＋章節表
    srt(lines)、stamp(t)、duration(path)、WavOut、plain_tex(s)（字幕的 TeX → .srt 用的純文字）
    morse(text, unit, freq)、morse_decode(x, unit)、morse_plan(total, words, seed, gap, level)   背景的隨機摩斯密碼
                                                 （make_film(..., morse_words=[...])；每一則的時刻寫在 <out>_morse.txt）

音效的種類（name）
    start／cut   換背景：低頻的一下＋開關聲            clear   清舞台：一小段往上的雜訊
    glitch       雜訊畫面：白雜訊（長度＝畫面的長度）   flash   閃字：雜訊＋低頻
    pop          紙片或視窗出現：短促的上滑音           title   標題：兩個音樂盒的音
    move         一般的動畫（play）：很輕的呼聲          tick    拿掉東西／一小步：一下喀
    coin         擲硬幣：金屬的叮                       step    隨機遊走的一步：悶悶的一下
    ding         答案揭曉：一個鐘聲                     buzz    錯誤：低的方波
    reel         開始播一段資料：三下喀噠
白雜訊（HISS）整部片都有，音量慢慢起伏。

    python -m combkit.draw.weird_sound          自我測試（不需要 ffmpeg）
"""
import json
import math
import re
import subprocess
import wave
from pathlib import Path

import numpy as np
from scipy.signal import butter, lfilter

SR = 44100
HISS = 0.011                      # 白雜訊的 RMS（約 −39 dBFS）
GAIN = {"start": 0.42, "cut": 0.42, "clear": 0.26, "glitch": 0.40, "flash": 0.50, "pop": 0.17, "title": 0.24, "move": 0.10, "reel": 0.20, "tick": 0.12,
        "coin": 0.20, "step": 0.22, "ding": 0.26, "buzz": 0.24}
MIN_GAP = {"move": 0.35, "pop": 0.15, "tick": 0.08, "coin": 0.08, "step": 0.08}      # 同一種音效太密時略過後面的
XF = 3.0                          # 曲與曲之間交叉淡化的秒數
MUSIC_LUFS = -23                  # 有旁白時音樂的響度
DUCK = "threshold=0.03:ratio=3:attack=40:release=700"   # 旁白出聲時音樂再讓一點


def _filt(x, lo=None, hi=None):
    if lo and hi:
        b, a = butter(2, [lo / (SR / 2), hi / (SR / 2)], "band")
    elif hi:
        b, a = butter(2, hi / (SR / 2), "low")
    else:
        b, a = butter(2, lo / (SR / 2), "high")
    return lfilter(b, a, x).astype(np.float32)


def _t(sec):
    return np.arange(int(sec * SR), dtype=np.float32) / SR


def _edges(x, ms=4):
    k = min(int(ms / 1000 * SR), len(x) // 2)
    if k > 0:
        ramp = np.linspace(0, 1, k, dtype=np.float32)
        x[:k] *= ramp
        x[-k:] *= ramp[::-1]
    return x


def _norm(x):
    m = float(np.abs(x).max())
    return x / m if m > 0 else x


def sfx(name, dur, rng):
    """回傳峰值 1 的單聲道音效（之後乘 GAIN）。"""
    if name in ("start", "cut"):
        t = _t(0.45)
        x = np.sin(2 * math.pi * (62 - 30 * t) * t) * np.exp(-t * 11)                      # 低頻的一下
        x[int(0.005 * SR):int(0.009 * SR)] += rng.normal(0, 1.2, int(0.009 * SR) - int(0.005 * SR))                           # 開關
        x += 0.25 * _filt(rng.normal(0, 1, len(t)), 800, 5000) * np.exp(-t * 18)
        if name == "start":
            x += 0.2 * _filt(rng.normal(0, 1, len(t)), hi=3000) * np.minimum(1, t / 0.3) * np.exp(-np.maximum(0, t - 0.3) * 20)
    elif name == "clear":
        t = _t(0.28)
        x = _filt(rng.normal(0, 1, len(t)), 500, 7000) * (t / 0.28) ** 2
    elif name == "glitch":
        t = _t(max(0.08, dur))
        x = rng.normal(0, 1, len(t)).astype(np.float32)
        k = int(SR * 0.02)                                                                   # 每 20 毫秒換一次音量，有的整段沒聲音
        gate = np.repeat(rng.choice([0.0, 0.5, 1.0, 1.0], len(t) // k + 1), k)[:len(t)]
        x = x * (0.25 + 0.75 * gate) + 0.5 * np.sign(np.sin(2 * math.pi * 50 * t))
    elif name == "flash":
        t = _t(0.7)
        x = np.sin(2 * math.pi * 46 * t) * np.exp(-t * 6) + 0.8 * rng.normal(0, 1, len(t)) * (t < 0.13)
    elif name == "pop":
        t = _t(0.09)
        x = np.sin(2 * math.pi * (780 * t + 2600 * t * t)) * np.exp(-t * 38)
    elif name == "title":
        t = _t(1.3)
        x = np.zeros(len(t), dtype=np.float32)
        for f, t0 in ((523.3, 0.0), (784.0, 0.16)):
            tt = np.maximum(t - t0, 0)
            x += (t >= t0) * np.exp(-tt * 3.4) * (np.sin(2 * math.pi * f * tt) + 0.3 * np.sin(2 * math.pi * 3.01 * f * tt) * np.exp(-tt * 8))
    elif name == "move":
        d = float(np.clip(dur, 0.25, 1.2))
        t = _t(d)
        x = _filt(rng.normal(0, 1, len(t)), 300, 1800) * np.sin(math.pi * t / d) ** 2
    elif name == "reel":
        t = _t(0.5)
        x = np.zeros(len(t), dtype=np.float32)
        for t0 in (0.0, 0.14, 0.28):
            i = int(t0 * SR)
            k = int(0.012 * SR)
            x[i:i + k] += rng.normal(0, 1, k) * np.exp(-np.arange(k) / (0.003 * SR))
        x = _filt(x, 1000, 6000)
    elif name == "coin":
        t = _t(0.35)
        f0 = 2300 * (1 + 0.04 * rng.uniform(-1, 1))
        x = np.exp(-t * 16) * (np.sin(2 * math.pi * f0 * t) + 0.6 * np.sin(2 * math.pi * 1.47 * f0 * t) + 0.35 * np.sin(2 * math.pi * 2.09 * f0 * t))
    elif name == "step":
        t = _t(0.12)
        x = np.sin(2 * math.pi * (140 - 400 * t) * t) * np.exp(-t * 40) + 0.2 * _filt(rng.normal(0, 1, len(t)), hi=900) * np.exp(-t * 60)
    elif name == "ding":
        t = _t(1.6)
        x = np.exp(-t * 2.6) * (np.sin(2 * math.pi * 880 * t) + 0.5 * np.sin(2 * math.pi * 2.76 * 880 * t) * np.exp(-t * 5) + 0.25 * np.sin(2 * math.pi * 5.4 * 880 * t) * np.exp(-t * 9))
    elif name == "buzz":
        t = _t(0.42)
        x = np.sign(np.sin(2 * math.pi * 98 * t)) * 0.7 + 0.3 * np.sign(np.sin(2 * math.pi * 104 * t))
        x = _filt(x * np.minimum(1, (0.42 - t) / 0.05), hi=2500)
    else:                                                                                    # tick
        t = _t(0.03)
        x = _filt(rng.normal(0, 1, len(t)) * np.exp(-t * 300), lo=1500)
    return _norm(_edges(np.asarray(x, dtype=np.float32).copy()))


def weird_voice(x, amount=0.6, seed=0):
    """
    把旁白弄得機械、怪一點；長度與峰值不變，字還聽得懂（amount＝0 原樣，1 最重）。
      1. 磁帶飄移：音高每 1.7 秒上下晃約 ±0.4%
      2. 環形調變：和 52 Hz 的正弦相乘後混回去（機器人的顫音）
      3. 梳狀濾波：加上 6.5 與 11 毫秒前的自己（金屬管裡的聲音）
      4. 降取樣：每 4 個取樣只留 1 個再混回去（舊數位錄音的毛邊）
      5. 窄頻：只留 170–5200 Hz（小喇叭）
    """
    x = np.asarray(x, dtype=np.float32)
    if amount <= 0 or len(x) < 64 or float(np.abs(x).max()) == 0:
        return x.copy()
    a = float(min(amount, 1.0))
    peak = float(np.abs(x).max())
    n = len(x)
    t = np.arange(n, dtype=np.float64) / SR
    warp = t + a * 0.0011 * np.sin(2 * math.pi * 0.6 * t + seed)                             # 1
    y = np.interp(warp, t, x).astype(np.float32)
    y = (1 - 0.42 * a) * y + 0.42 * a * y * np.sin(2 * math.pi * 52.0 * t).astype(np.float32) * 1.6   # 2
    for ms, g in ((6.5, 0.38), (11.0, 0.22)):                                                # 3
        k = int(ms / 1000 * SR)
        d = np.zeros_like(y)
        d[k:] = y[:-k]
        y = y + a * g * d
    hold = np.repeat(y[::4], 4)[:n]                                                          # 4
    y = (1 - 0.30 * a) * y + 0.30 * a * hold
    y = _filt(y, 170, 5200)                                                                  # 5
    m = float(np.abs(y).max())
    return (y * (peak / m)).astype(np.float32) if m > 0 else y


def read_wav(path):
    """wav → 44.1 kHz 單聲道 float32。"""
    with wave.open(str(path), "rb") as f:
        assert f.getsampwidth() == 2 and f.getframerate() == SR, path
        a = np.frombuffer(f.readframes(f.getnframes()), dtype="<i2").astype(np.float32) / 32768
        if f.getnchannels() == 2:
            a = a.reshape(-1, 2).mean(axis=1)
    return a


MORSE = {"A": ".-", "B": "-...", "C": "-.-.", "D": "-..", "E": ".", "F": "..-.", "G": "--.", "H": "....", "I": "..", "J": ".---", "K": "-.-", "L": ".-..",
         "M": "--", "N": "-.", "O": "---", "P": ".--.", "Q": "--.-", "R": ".-.", "S": "...", "T": "-", "U": "..-", "V": "...-", "W": ".--", "X": "-..-",
         "Y": "-.--", "Z": "--..", "0": "-----", "1": ".----", "2": "..---", "3": "...--", "4": "....-", "5": ".....", "6": "-....", "7": "--...",
         "8": "---..", "9": "----."}
MORSE_GAP = (45.0, 110.0)         # 背景摩斯密碼：兩則之間隔幾秒（在這個範圍裡隨機）
MORSE_LEVEL = 0.045               # 背景摩斯密碼的峰值（約 −27 dBFS；每一則再隨機 ×0.7–1.3）


def _morse_keys(text):
    """→ [(開或關, 幾個單位)]：點 1、劃 3、符號之間 1、字母之間 3、字之間 7。"""
    keys = []
    for wi, word in enumerate(text.upper().split()):
        if wi:
            keys.append((0, 7))
        for li, ch in enumerate(word):
            assert ch in MORSE, f"摩斯密碼沒有這個字元：{ch!r}（只有英文字母與數字）"
            if li:
                keys.append((0, 3))
            for si, s in enumerate(MORSE[ch]):
                if si:
                    keys.append((0, 1))
                keys.append((1, 1 if s == "." else 3))
    return keys


def morse_units(text):
    return sum(u for _, u in _morse_keys(text))


def morse(text, unit=0.07, freq=700.0):
    """把 text 打成摩斯密碼的聲音（峰值 1）。unit：一個點的秒數（1.2 ÷ 每分鐘字數）；freq：音高。按鍵的邊緣磨掉 5 毫秒，不會喀喀響。"""
    n = max(int(round(unit * SR)), 8)
    env = np.concatenate([np.full(u * n, float(on), dtype=np.float32) for on, u in _morse_keys(text)])
    k = max(int(0.005 * SR), 1)
    w = np.hanning(2 * k + 1)
    env = np.convolve(env, w / w.sum(), mode="same")
    t = np.arange(len(env), dtype=np.float64) / SR
    x = env * (np.sin(2 * math.pi * freq * t) + 0.15 * np.sin(4 * math.pi * freq * t))
    return (x / float(np.abs(x).max())).astype(np.float32)


def morse_decode(x, unit=0.07):
    """把 morse() 的聲音解回字（檢查用；雜訊小的時候才解得出來）。"""
    n = max(int(round(unit * SR)), 8)
    k = max(n // 4, 1)
    env = np.convolve(np.abs(np.asarray(x, dtype=np.float64)), np.ones(k) / k, mode="same")
    on = env > 0.3 * env.max()
    edges = np.flatnonzero(np.diff(on.astype(np.int8))) + 1
    runs = np.diff(np.concatenate([[0], edges, [len(on)]]))
    inv = {v: k2 for k2, v in MORSE.items()}
    out, cur, state = [], "", bool(on[0])
    for r in runs:
        u = int(round(r / n))
        if state:
            cur += "." if u <= 1 else "-"
        elif u >= 2 and cur:
            out.append(inv.get(cur, "?"))
            cur = ""
            if u >= 5:
                out.append(" ")
        state = not state
    if cur:
        out.append(inv.get(cur, "?"))
    return "".join(out).strip()


def morse_plan(total, words, seed=0, gap=MORSE_GAP, level=MORSE_LEVEL, wpm=(13.0, 20.0), freq=(480.0, 960.0)):
    """
    在 total 秒裡隨機排背景摩斯密碼 → [dict(t, word, unit, freq, level, dur)]（照時間排）。
    words 輪流出現（每一輪的順序重新洗牌，所以每個字出現的次數差不多）；每一則的間隔、速度、音高、音量都隨機。同一個 seed 排出來的一樣。
    """
    words = [w for w in words if w.strip()]
    rng = np.random.default_rng([int(seed), 0x4D52])
    out, bag = [], []
    t = float(rng.uniform(6.0, max(gap[0], 6.5)))
    while words:
        if not bag:
            bag = [words[i] for i in rng.permutation(len(words))]
        w = bag.pop()
        unit = 1.2 / float(rng.uniform(*wpm))
        dur = morse_units(w) * unit
        if t + dur > total - 4.0:
            break
        out.append(dict(t=round(t, 3), word=w, unit=round(unit, 5), freq=round(float(rng.uniform(*freq)), 1),
                        level=round(float(level * rng.uniform(0.7, 1.3)), 5), dur=round(dur, 3)))
        t += dur + float(rng.uniform(*gap))
    return out


def _put_morse(track, s0, events):
    """把落在這一段（從全片的 s0 秒開始）的摩斯密碼加進 track；跨段的照樣接得上。"""
    d = len(track) / SR
    for e in events:
        if e["t"] < s0 + d and e["t"] + e["dur"] > s0:
            x = e["level"] * morse(e["word"], e["unit"], e["freq"])
            i = int(round((e["t"] - s0) * SR))
            if i < 0:
                x, i = x[-i:], 0
            _put(track, i, x)


def wav_seconds(path):
    with wave.open(str(path), "rb") as f:
        return f.getnframes() / f.getframerate()


def _put(track, i, x):
    k = min(len(x), len(track) - i)
    if k > 0 and i >= 0:
        track[i:i + k] += x[:k]


def scene_tracks(cues, seconds, voice_dir, seed=0, weird=0.6, hiss=HISS):
    n = int(round(seconds * SR))
    rng = np.random.default_rng(2026 + seed)
    voice = np.zeros(n, dtype=np.float32)
    fx = np.zeros(n, dtype=np.float32)
    last = {}
    for j, c in enumerate(cues):
        i = int(c["t"] * SR)
        if c["kind"] == "voice":
            _put(voice, i, weird_voice(read_wav(Path(voice_dir) / c["name"]), weird, seed=j))
        else:
            name = c["name"]
            if c["t"] - last.get(name, -9) < MIN_GAP.get(name, 0):
                continue
            last[name] = c["t"]
            _put(fx, i, GAIN[name] * sfx(name, c.get("dur", 0.3), rng))
    t = np.arange(n, dtype=np.float32) / SR
    noise = _filt(rng.normal(0, 1, n), hi=9000)
    noise *= hiss / float(np.sqrt(np.mean(noise ** 2))) * (1.0 + 0.22 * np.sin(2 * math.pi * 0.11 * t + seed))
    return voice, fx + noise


class WavOut:
    """一段一段寫的單聲道 16 位元 wav。close() 回傳 (峰值 dBFS, 平均 dB)。"""

    def __init__(self, path):
        self.f = wave.open(str(path), "wb")
        self.f.setnchannels(1)
        self.f.setsampwidth(2)
        self.f.setframerate(SR)
        self.peak, self.sq, self.n = 0.0, 0.0, 0

    def write(self, x):
        self.peak = max(self.peak, float(np.abs(x).max()))
        self.sq += float(np.sum(x.astype(np.float64) ** 2))
        self.n += len(x)
        self.f.writeframes((np.clip(x, -1, 1) * 32767).astype("<i2").tobytes())

    def close(self):
        self.f.close()
        return 20 * math.log10(max(self.peak, 1e-9)), 10 * math.log10(max(self.sq / max(self.n, 1), 1e-12))


def stamp(t):
    ms = int(round(t * 1000))
    return f"{ms // 3600000:02d}:{ms // 60000 % 60:02d}:{ms // 1000 % 60:02d},{ms % 1000:03d}"


def srt(lines):
    return "".join(f"{k}\n{stamp(a)} --> {stamp(b)}\n{s}\n\n" for k, (a, b, s) in enumerate(lines, 1))


def duration(p):
    r = subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", str(p)], capture_output=True, text=True)
    return float(r.stdout.strip())


def make_music(path, music_dir, playlist, finale, total, loud=MUSIC_LUFS):
    """把 playlist 輪流接到夠長、交叉淡化 XF 秒，最後接 finale 並讓它在 total 秒結束。回傳 [(開始秒, 曲名)]。"""
    music_dir = Path(music_dir)
    fin = duration(music_dir / f"{finale}.mp3")
    body = max(total - fin + XF, XF + 1.0)                   # finale 之前那一段要多長
    names, cues, t, k = [], [], 0.0, 0
    while t < body:
        n = playlist[k % len(playlist)]
        names.append(n)
        cues.append((t, n))
        t += duration(music_dir / f"{n}.mp3") - XF
        k += 1
    cues.append((body - XF, finale))
    cmd = ["ffmpeg", "-loglevel", "error", "-y"]
    for n in names + [finale]:
        cmd += ["-i", str(music_dir / f"{n}.mp3")]
    fc = [f"[{i}:a]aformat=sample_rates=44100:channel_layouts=stereo[a{i}]" for i in range(len(names) + 1)]   # 有的檔是單聲道
    cur = "[a0]"
    for i in range(1, len(names)):
        fc.append(f"{cur}[a{i}]acrossfade=d={XF}:c1=tri:c2=tri[x{i}]")
        cur = f"[x{i}]"
    fc.append(f"{cur}atrim=0:{body:.3f},asetpts=PTS-STARTPTS[body]")
    fc.append(f"[body][a{len(names)}]acrossfade=d={XF}:c1=tri:c2=tri[all]")
    fc.append(f"[all]loudnorm=I={loud}:TP=-3:LRA=11,afade=t=in:d=1.5,afade=t=out:st={total - 3:.3f}:d=3,aformat=sample_rates=44100:channel_layouts=stereo[out]")
    cmd += ["-filter_complex", ";".join(fc), "-map", "[out]", "-c:a", "aac", "-b:a", "160k", str(path)]
    subprocess.run(cmd, check=True)
    return cues


def frame_rate(p):
    r = subprocess.run(["ffprobe", "-v", "error", "-select_streams", "v:0", "-show_entries", "stream=r_frame_rate", "-of", "csv=p=0", str(p)],
                       capture_output=True, text=True)
    a, _, b = r.stdout.strip().partition("/")
    return float(a) / float(b or 1)


def scale_cues(cues, speed):
    """時刻表的每個時刻除以 speed（給加速播放用；音效自己的長度 dur 不變，旁白的 dur 跟著縮）。"""
    return [{**c, "t": c["t"] / speed, **({"dur": c["dur"] / speed} if c["kind"] == "voice" and "dur" in c else {})} for c in cues]


def make_film(files, out, music_dir, playlist, finale, voice_dir, names=None, weird=0.6, hiss=HISS, pitch=1.0, caption=None, log=print,
              morse_words=(), morse_seed=0, morse_gap=MORSE_GAP, morse_level=MORSE_LEVEL, speed=1.0, height=None, crf=20):
    """
    files：每一幕的 mp4（旁邊要有同名的 .cues.json）。out：成品 mp4 的路徑。
    做的事：無損接片 → 每幕的旁白軌（weird_voice）與音效＋白雜訊軌 → 配樂 → 混音（旁白出聲時音樂讓一點）→
            <out>.srt（字幕）與 <out>_chapters.txt（各幕與各曲的起點）。
    pitch：整條旁白的音高倍數（0.94＝低一點；長度不變）。caption：字幕的鍵 → .srt 用的字（預設 plain_tex：TeX 換成純文字）。
    music_dir＝None 或 playlist 是空的：不加配樂。finale＝None：用 playlist 的最後一首收尾。
    morse_words：給一串字（英文字母與數字），就在背景隨機打摩斯密碼（morse_plan；morse_seed 換一種排法、morse_gap 兩則的間隔、
                 morse_level 音量），加在音效軌，另寫 <out>_morse.txt 列出每一則的時刻。
    cues.json 的旁白有 "en"（FilmScene.subs）時，另寫 <out>.en.srt。
    speed：播放的倍率（1.5＝快 1.5 倍）。畫面重新編碼（影格率不變，多的格丟掉）；旁白用 atempo 加快、音高不變；音效與摩斯密碼
           照新的時刻放、本身不加快；配樂維持原速、照新的全長排；字幕與章節的時刻跟著縮。
    height：把畫面縮放到這個高度（例如拿 1080p 的各幕做 720p 的成品）；和 speed 一樣要重新編碼（crf 是 x264 的品質）。
    回傳 dict(seconds, voices, sfx, music＝[(秒, 曲名)], voice_db＝(峰值, 平均), fx_db, morse＝[…], speed)。
    """
    files = [Path(p) for p in files]
    out = Path(out)
    work = out.parent
    stem = out.stem
    names = names or [p.stem for p in files]
    speed = float(speed)
    fast = abs(speed - 1) > 1e-6
    durs0 = [duration(p) for p in files]                     # 各幕原來的長度（時刻表用的時間）
    durs = [d / speed for d in durs0]
    starts = [sum(durs[:i]) for i in range(len(durs))]
    lst = work / f"_{stem}_concat.txt"
    lst.write_text("".join(f"file '{p.resolve().as_posix()}'\n" for p in files), encoding="utf-8")
    silent = work / f"{stem}_silent.mp4"
    if fast or height:
        vf = ([f"setpts=PTS/{speed:.6f}", f"fps={frame_rate(files[0]):g}"] if fast else []) + ([f"scale=-2:{int(height)}"] if height else [])
        subprocess.run(["ffmpeg", "-loglevel", "error", "-y", "-f", "concat", "-safe", "0", "-i", str(lst), "-vf", ",".join(vf), "-an",
                        "-c:v", "libx264", "-preset", "medium", "-crf", str(crf), "-pix_fmt", "yuv420p", str(silent)], check=True)
    else:
        subprocess.run(["ffmpeg", "-loglevel", "error", "-y", "-f", "concat", "-safe", "0", "-i", str(lst), "-c", "copy", str(silent)], check=True)
    lst.unlink()
    total = duration(silent)
    log(f"接好 {len(files)} 幕，全長 {total:.1f} 秒（{total / 60:.1f} 分）" + (f"；{speed:g} 倍速，原來 {sum(durs0) / 60:.1f} 分" if fast else ""))

    vpath, fpath = work / f"{stem}_voice.wav", work / f"{stem}_sfx.wav"
    vout, fout = WavOut(vpath), WavOut(fpath)
    lines, nfx = [], 0
    mplan = morse_plan(total, morse_words, morse_seed, morse_gap, morse_level) if morse_words else []
    for k, (p, s0, d, d0) in enumerate(zip(files, starts, durs, durs0)):
        c = json.loads(p.with_suffix(".cues.json").read_text(encoding="utf-8"))
        assert abs(c["seconds"] - d0) < 0.6, f"{p.name}：cues.json 記的長度 {c['seconds']} 和影片 {d0:.2f} 不合，這一幕要重新輸出"
        v, f = scene_tracks(c["cues"], d0, voice_dir, seed=k, weird=weird, hiss=hiss)   # 旁白軌照原來的時間做，混音時整條加快
        if fast:
            c["cues"] = scale_cues(c["cues"], speed)
            _, f = scene_tracks([x for x in c["cues"] if x["kind"] != "voice"], d, voice_dir, seed=k, weird=weird, hiss=hiss)
        _put_morse(f, s0, mplan)
        vout.write(v)
        fout.write(f)
        vs = [x for x in c["cues"] if x["kind"] == "voice"]
        nfx += len(c["cues"]) - len(vs)
        for a, x in enumerate(vs):
            end = min(x["t"] + x["dur"] + 0.6, vs[a + 1]["t"] - 0.05 if a + 1 < len(vs) else d)
            lines.append((s0 + x["t"], s0 + end, x["text"], x.get("en", "")))
    vdb, fdb = vout.close(), fout.close()
    cap = caption or plain_tex
    out.with_suffix(".srt").write_text(srt([(a, b, cap(z)) for a, b, z, _ in lines]), encoding="utf-8")
    if any(e for *_, e in lines):
        out.with_suffix(".en.srt").write_text(srt([(a, b, e) for a, b, _, e in lines if e]), encoding="utf-8")
    log(f"旁白 {len(lines)} 句（峰值 {vdb[0]:.1f} dBFS、平均 {vdb[1]:.1f} dB），音效 {nfx} 個＋白雜訊（峰值 {fdb[0]:.1f} dBFS、平均 {fdb[1]:.1f} dB）")
    if mplan:
        (work / f"{stem}_morse.txt").write_text("".join(
            f"{int(e['t'] // 60):02d}:{e['t'] % 60:04.1f}  {e['word']:<14s}{1.2 / e['unit']:5.1f} wpm  {e['freq']:6.1f} Hz  "
            f"{20 * math.log10(e['level']):6.1f} dBFS  {e['dur']:5.1f} s\n" for e in mplan), encoding="utf-8")
        log(f"背景摩斯密碼 {len(mplan)} 則：" + "、".join(f"{w}×{sum(e['word'] == w for e in mplan)}" for w in dict.fromkeys(morse_words)))

    st = "aformat=sample_fmts=fltp:sample_rates=44100:channel_layouts=stereo"
    vp = f"asetrate={SR * pitch:.0f},aresample={SR},atempo={1 / pitch:.6f}," if abs(pitch - 1) > 1e-3 else ""
    vp += f"atempo={speed:.6f}," if fast else ""
    if music_dir is not None and playlist:
        music = work / f"{stem}_music.m4a"
        mcues = make_music(music, music_dir, playlist, finale or playlist[-1], total)
        fc = (f"[1:a]{st}[m];[2:a]{vp}{st},asplit[v1][v2];[3:a]{st}[fx];[m][v1]sidechaincompress={DUCK}[md];"
              f"[md][v2][fx]amix=inputs=3:duration=first:dropout_transition=0,volume=3,alimiter=limit=0.9:level=0[out]")
        ins = ["-i", str(music), "-i", str(vpath), "-i", str(fpath)]
    else:                                                    # 沒有配樂：只有旁白＋音效＋白雜訊
        mcues = []
        fc = (f"[1:a]{vp}{st}[v];[2:a]{st}[fx];"
              f"[v][fx]amix=inputs=2:duration=first:dropout_transition=0,volume=2,alimiter=limit=0.9:level=0[out]")
        ins = ["-i", str(vpath), "-i", str(fpath)]
    subprocess.run(["ffmpeg", "-loglevel", "error", "-y", "-i", str(silent), *ins,
                    "-filter_complex", fc, "-map", "0:v", "-map", "[out]", "-c:v", "copy", "-c:a", "aac", "-b:a", "192k", "-shortest", str(out)], check=True)
    chap = work / f"{stem}_chapters.txt"
    chap.write_text("".join(f"{int(s // 60):02d}:{int(s % 60):02d}  {n}\n" for s, n in zip(starts, names))
                    + "\n音樂\n" + "".join(f"{int(t // 60):02d}:{int(t % 60):02d}  {n}\n" for t, n in mcues), encoding="utf-8")
    log(f"旁白＋音效＋白雜訊{f'＋音樂 {len(mcues)} 段' if mcues else '（沒有配樂）'} → {out.name}（{duration(out):.1f} 秒）")
    return dict(seconds=total, voices=len(lines), sfx=nfx, music=mcues, voice_db=vdb, fx_db=fdb, morse=mplan, speed=speed)


_TEX = {"ell": "ℓ", "tau": "τ", "sigma": "σ", "mu": "μ", "pi": "π", "hbar": "ℏ", "Delta": "Δ", "beta": "β", "gamma": "γ", "kappa": "κ", "alpha": "α",
        "lambda": "λ", "theta": "θ", "phi": "φ", "psi": "ψ", "rho": "ρ", "Gamma": "Γ", "Sigma": "Σ", "le": "≤", "ge": "≥", "to": "→", "infty": "∞",
        "approx": "≈", "sim": "∼", "cdot": "·", "times": "×", "partial": "∂", "int": "∫", "sum": "Σ", "pm": "±", "ne": "≠", "propto": "∝",
        "mathcal": "", "mathrm": "", "hat": "", "bar": "", "tfrac": "", "frac": "", "left": "", "right": "", "quad": " ", "exp": "exp", "log": "log",
        "ln": "ln", "sqrt": "√"}
_SUP = str.maketrans("0123456789+-n", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻ⁿ")


def plain_tex(s):
    """字幕裡的 TeX → 給 .srt 用的純文字：\\ell → ℓ、\\sqrt{\\tau} → √τ、\\frac{a}{b} → a/b、x^2 → x²；不認得的指令只拿掉反斜線。"""
    s = s.replace("$", "")
    if "\\" not in s and "^" not in s and "{" not in s:
        return s
    s = re.sub(r"\\t?frac\s*\{([^{}]*)\}\s*\{([^{}]*)\}", r"\1/\2", s)
    s = re.sub(r"\\([A-Za-z]+)", lambda m: _TEX.get(m.group(1), m.group(1)), s)
    s = re.sub(r"\\[,;!:\s]", " ", s).replace("\\", "")
    s = re.sub(r"\^\{?([0-9+\-n]+)\}?", lambda m: m.group(1).translate(_SUP), s)
    return re.sub(r"\s{2,}", " ", s.replace("{", "").replace("}", "")).strip()


def check():
    rng = np.random.default_rng(0)
    assert plain_tex("步長是 $\\ell$") == "步長是 ℓ" and plain_tex("寫成 \\ell=\\sigma\\sqrt{\\tau}，\\tau 剛好約掉") == "寫成 ℓ=σ√τ，τ 剛好約掉"
    assert plain_tex("變異數是 t/\\tau 乘 \\ell^2") == "變異數是 t/τ 乘 ℓ²" and plain_tex("$\\tfrac{1}{2}\\sigma^{2}$") == "1/2σ²" and plain_tex("沒有數學") == "沒有數學"
    for name in GAIN:
        x = sfx(name, 0.4, rng)
        assert x.dtype == np.float32 and 0.5 < float(np.abs(x).max()) <= 1.0001 and np.isfinite(x).all(), name
    v, f = scene_tracks([dict(t=0.0, kind="sfx", name="start"), dict(t=1.0, kind="sfx", name="glitch", dur=0.3), dict(t=1.5, kind="sfx", name="coin"),
                         dict(t=1.52, kind="sfx", name="coin")], 3.0, None)
    assert len(v) == len(f) == 3 * SR and float(np.abs(v).max()) == 0 and 0.2 < float(np.abs(f).max()) < 0.7
    t = np.arange(SR, dtype=np.float32) / SR
    tone = (0.5 * np.sin(2 * math.pi * 220 * t) * np.sin(math.pi * t) ** 2).astype(np.float32)
    w = weird_voice(tone, 0.6)
    assert len(w) == len(tone) and abs(float(np.abs(w).max()) - 0.5) < 1e-4 and np.isfinite(w).all()
    assert np.array_equal(weird_voice(tone, 0.0), tone) and float(np.mean((w - tone) ** 2)) > 1e-4          # 真的有變
    spec = np.abs(np.fft.rfft(w))
    f0 = np.fft.rfftfreq(len(w), 1 / SR)
    side = spec[(np.abs(f0 - 272) < 4) | (np.abs(f0 - 168) < 4)].max()                                       # 環形調變的邊帶 220±52 Hz
    assert side > 0.05 * spec.max(), (side, spec.max())
    words = ("saran", "maka albarn", "sos 73")                                                                # 摩斯密碼：打得出來、解得回去
    for wd, u, fq in zip(words, (0.06, 0.07, 0.09), (500.0, 700.0, 950.0)):
        m = morse(wd, u, fq)
        assert m.dtype == np.float32 and abs(float(np.abs(m).max()) - 1) < 1e-5 and abs(len(m) / SR - morse_units(wd) * u) < 0.01
        assert morse_decode(m, u) == wd.upper(), (wd, morse_decode(m, u))
    assert morse_units("e") == 1 and morse_units("sos") == 5 + 3 + 11 + 3 + 5 and morse_units("e e") == 9
    plan = morse_plan(3000.0, words, seed=5)
    assert plan == morse_plan(3000.0, words, seed=5) and plan != morse_plan(3000.0, words, seed=6) and morse_plan(3000.0, ()) == []
    assert 20 < len(plan) < 70 and {e["word"] for e in plan} == set(words) and plan[-1]["t"] + plan[-1]["dur"] < 3000
    gaps = [b["t"] - a["t"] - a["dur"] for a, b in zip(plan, plan[1:])]
    assert MORSE_GAP[0] - 0.01 <= min(gaps) and max(gaps) <= MORSE_GAP[1] + 0.01
    e0 = plan[0]                                                                                              # 跨兩段也接得上
    cut = e0["t"] + e0["dur"] / 2
    a, b = np.zeros(int(cut * SR), dtype=np.float32), np.zeros(int((e0["dur"] + 2) * SR), dtype=np.float32)
    _put_morse(a, 0.0, plan)
    _put_morse(b, len(a) / SR, plan)
    whole = np.concatenate([a, b])[int(e0["t"] * SR):int((e0["t"] + e0["dur"]) * SR) + 1]
    assert morse_decode(whole, e0["unit"]) == e0["word"].upper() and abs(float(np.abs(whole).max()) - e0["level"]) < 1e-3
    assert stamp(3661.5) == "01:01:01,500" and srt([(0, 1.5, "a")]).startswith("1\n00:00:00,000 --> 00:00:01,500\na")
    sc = scale_cues([dict(t=3.0, kind="voice", name="a.wav", dur=1.5, text="x"), dict(t=6.0, kind="sfx", name="glitch", dur=0.3)], 1.5)   # 加速播放的時刻表
    assert sc[0]["t"] == 2.0 and sc[0]["dur"] == 1.0 and sc[0]["text"] == "x" and sc[1]["t"] == 4.0 and sc[1]["dur"] == 0.3
    print(f"weird_sound check: 音效 {len(GAIN)} 種、白雜訊、weird_voice（長度與峰值不變、有 220±52 Hz 的邊帶）、摩斯密碼（打→解、隨機排程、跨段）、srt、plain_tex  OK")
    return True


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
