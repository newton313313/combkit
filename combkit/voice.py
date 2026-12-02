"""
voice.py —— ManimGL 自動配音：旁白文字 → 語音（快取）→ 動畫配合語音長度 → 同名 .srt 字幕檔

    from manimlib import *
    from combkit.voice import VoiceScene

    class Demo(VoiceScene):
        def construct(self):
            c = Circle()
            with self.voice("先畫一個單位圓。") as v:            # 開始念；v.duration＝這句幾秒
                self.play(ShowCreation(c), run_time=v.duration)  # 動畫配合語音長度
            with self.voice("圓的方程式是 $x^2+y^2=1$。"):       # 離開 with 時還沒念完就等到念完
                self.play(Write(Tex("x^2+y^2=1")))
            self.say("一句話，念完才往下。")                     # 沒有動畫的一句
            with self.voice("畫面寫數學、念白話", speak="x 平方加 y 平方等於一"):
                ...

- 念法：句子裡的 $...$ 自動轉成中文念法（沿用 combkit.pulsating_voice.read_math；可往 PV.READ 加符號）；
  轉不了就報錯，用 speak= 指定念法。破音字念錯時也用 speak= 改寫。
- 字幕：SUBTITLE = True 時在畫面底部顯示這句（$...$ 轉成 Unicode）；不論開不開，渲染完都在影片旁寫同名 .srt。
- 語音引擎（ENGINE）：
    "edge"：edge-tts（微軟線上語音，要連網；文字會送到微軟）。edge-tts 裝在 conda 環境 tts，
            執行檔位置用環境變數 EDGE_TTS 指定（預設 %USERPROFILE%\\anaconda3\\envs\\tts\\Scripts\\edge-tts.exe）。
    "sapi"：Windows 內建語音（離線；台灣中文是 Microsoft Hanhan，比較機械）。
    "auto"（預設）：先試 edge，失敗（沒網路）就用 sapi。
- 快取：合成好的 wav 放在 VOICE_CACHE（預設是目前資料夾的 voice_cache\\，可用環境變數 COMBKIT_VOICE_CACHE 改），
  檔名是（引擎、聲音、語速、文字）的雜湊；同一句只合成一次，重新渲染不需要網路。
- 環境變數 COMBKIT_VOICE=0：不合成、不放聲音，每句長度用字數估（排版試跑用）。

聲音：zh-TW-HsiaoChenNeural（女，預設）、zh-TW-HsiaoYuNeural（女）、zh-TW-YunJheNeural（男）；
英文例如 en-US-AriaNeural。語速 RATE 例如 "-5%"、"+10%"。

    python -X utf8 -m combkit.voice          自我測試（離線：念法、字幕、時間安排、SRT）
    python -X utf8 -m combkit.voice --net    另外真的合成一句（edge 與 sapi）
"""
from __future__ import annotations

import hashlib
import os
import re
import subprocess
import sys
import time
from contextlib import contextmanager
from pathlib import Path

from combkit import pulsating_voice as PV

EDGE_TTS = PV.EDGE_TTS
RATE_HZ = 44100
PEAK = -3.0                          # 語音峰值 dBFS
PAD = 0.35                           # 每句念完後的留白（秒）
SEC_PER_CHAR = 0.24                  # COMBKIT_VOICE=0 時估長度用


def cache_dir():
    return Path(os.environ.get("COMBKIT_VOICE_CACHE", Path.cwd() / "voice_cache"))


def enabled():
    return os.environ.get("COMBKIT_VOICE", "1") != "0"


# ---------------------------------------------------------------- 文字：念法與字幕

def speakable(text):
    """含 $...$ 的句子 → 要念的話。"""
    return PV.speakable(text)


def caption(text):
    """含 $...$ 的句子 → 字幕文字（數學轉 Unicode）。"""
    from combkit import pulsating_subs as SB
    parts = [p for p in re.split(r"(\$[^$]*\$)", text) if p]
    return SB.caption_text(parts)


# ---------------------------------------------------------------- 合成

def _postprocess(src, wav):
    from pydub import AudioSegment
    from pydub.silence import detect_leading_silence
    a = AudioSegment.from_file(src).set_frame_rate(RATE_HZ).set_channels(2).set_sample_width(2)
    lead = detect_leading_silence(a, silence_threshold=a.max_dBFS - 40.0, chunk_size=5)
    tail = detect_leading_silence(a.reverse(), silence_threshold=a.max_dBFS - 40.0, chunk_size=5)
    a = a[max(lead - 10, 0):len(a) - max(tail - 60, 0)]
    a = a.apply_gain(PEAK - a.max_dBFS).fade_out(40)
    a.export(wav, format="wav")


def _edge(text, voice, rate, out_mp3):
    cmd = [str(EDGE_TTS), "--voice", voice, f"--rate={rate}", "--text", text, "--write-media", str(out_mp3)]
    r = None
    for attempt in range(3):                          # 服務偶爾回 NoAudioReceived：重試
        r = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
        if r.returncode == 0 and out_mp3.exists() and out_mp3.stat().st_size > 0:
            return
        time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"edge-tts 失敗（要連網；EDGE_TTS={EDGE_TTS}）：{(r.stderr or '').strip()[-300:]}")


def _sapi(text, voice, rate, out_wav):
    """Windows 內建語音（System.Speech）。voice 不是 SAPI 的聲音名稱時，用第一個 zh-TW 聲音。"""
    pct = int(re.sub(r"[^\d-]", "", rate) or 0) if rate else 0
    sapi_rate = max(-10, min(10, round(pct / 10)))
    txt = out_wav.with_suffix(".in.txt")
    txt.write_text(text, encoding="utf-8")
    ps = (
        "Add-Type -AssemblyName System.Speech;"
        "$s = New-Object System.Speech.Synthesis.SpeechSynthesizer;"
        f"$want = '{voice}';"
        "$names = $s.GetInstalledVoices() | % { $_.VoiceInfo.Name };"
        "if ($names -contains $want) { $s.SelectVoice($want) } else {"
        " $tw = $s.GetInstalledVoices() | ? { $_.VoiceInfo.Culture.Name -eq 'zh-TW' } | select -First 1;"
        " if ($tw) { $s.SelectVoice($tw.VoiceInfo.Name) } };"
        f"$s.Rate = {sapi_rate};"
        f"$s.SetOutputToWaveFile('{out_wav}');"
        f"$s.Speak([IO.File]::ReadAllText('{txt}', [Text.Encoding]::UTF8));"
        "$s.Dispose()"
    )
    r = subprocess.run(["powershell", "-NoProfile", "-Command", ps], capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    txt.unlink(missing_ok=True)
    if r.returncode != 0 or not out_wav.exists():
        raise RuntimeError(f"SAPI 失敗：{r.stderr.strip()[-300:]}")


def synth(text, voice="zh-TW-HsiaoChenNeural", rate="-5%", engine="auto"):
    """要念的話 → 處理好的 wav（有快取就直接用）。回傳 (wav 路徑, 實際用的引擎)。"""
    cache = cache_dir()
    cache.mkdir(parents=True, exist_ok=True)
    engines = ["edge", "sapi"] if engine == "auto" else [engine]
    for eng in engines:                               # 先找快取（auto 時 edge 的優先）
        h = hashlib.md5(repr((eng, voice, rate, PEAK, text)).encode("utf-8")).hexdigest()[:12]
        wav = cache / f"{h}.wav"
        if wav.exists():
            return wav, eng
    err = None
    for eng in engines:
        h = hashlib.md5(repr((eng, voice, rate, PEAK, text)).encode("utf-8")).hexdigest()[:12]
        wav = cache / f"{h}.wav"
        raw = cache / f"{h}.raw.{'mp3' if eng == 'edge' else 'wav'}"
        try:
            (_edge if eng == "edge" else _sapi)(text, voice, rate, raw)
        except Exception as e:                        # noqa: BLE001
            err = e
            if engine == "auto" and eng == "edge":
                print(f"[voice] edge-tts 不能用，改用 Windows 內建語音：{str(e)[:120]}")
            continue
        _postprocess(raw, wav)
        raw.unlink(missing_ok=True)
        (cache / f"{h}.txt").write_text(f"{eng} {voice} {rate}\n{text}\n", encoding="utf-8")
        return wav, eng
    raise RuntimeError(f"配音失敗：{err}")


def duration(path):
    from pydub import AudioSegment
    return AudioSegment.from_file(path).duration_seconds


# ---------------------------------------------------------------- 字幕檔

def stamp(t):
    ms = int(round(t * 1000))
    h, ms = divmod(ms, 3600_000)
    m, ms = divmod(ms, 60_000)
    s, ms = divmod(ms, 1000)
    return f"{h:02d}:{m:02d}:{s:02d},{ms:03d}"


def srt(lines, pad=PAD, gap=0.05):
    """[dict(t=開始, d=長度, text=字幕)] → SRT 文字。每段到念完後 pad 秒，不超過下一句開始前 gap 秒。"""
    rows = []
    for k, ln in enumerate(lines):
        t0, t1 = ln["t"], ln["t"] + ln["d"] + pad
        if k + 1 < len(lines):
            t1 = min(t1, lines[k + 1]["t"] - gap)
        rows.append(f"{k + 1}\n{stamp(t0)} --> {stamp(t1)}\n{ln['text']}\n")
    return "\n".join(rows)


# ---------------------------------------------------------------- 場景

class Line:
    """一句旁白：start＝開始的場景時間，duration＝語音長度（秒）。"""

    def __init__(self, scene, start, duration, text):
        self.scene, self.start, self.duration, self.text = scene, start, duration, text

    @property
    def end(self):
        return self.start + self.duration

    def left(self, minimum=0.1):
        """這句還剩幾秒（給接下來的動畫當 run_time；至少 minimum）。"""
        return max(minimum, self.end - self.scene.get_time())


class VoiceMixin:
    """放在 Scene 前面：class S(VoiceMixin, Scene)。也可直接用 VoiceScene。"""
    VOICE = "zh-TW-HsiaoChenNeural"
    RATE = "-5%"
    ENGINE = "auto"
    SUBTITLE = False
    SUBTITLE_FONT = "Microsoft JhengHei"
    SUBTITLE_SIZE = 30
    SUBTITLE_COLOR = "#FFFFFF"

    def _vstate(self):
        if not hasattr(self, "_voice_log"):
            self._voice_log, self._voice_end, self._voice_sub = [], 0.0, None
        return self

    def wait_voice(self, extra=0.0):
        """等到上一句念完（加 PAD 留白）。"""
        self._vstate()
        left = self._voice_end + PAD + extra - self.get_time()
        if left > 1e-3 and self._voice_log:
            self.wait(left)

    def _subtitle(self, text):
        """換字幕：舊的直接拿掉、新的直接放上（不佔時間）；text 空字串＝只收字幕。"""
        from manimlib import DOWN, Text
        if self._voice_sub is not None:
            self.remove(self._voice_sub)
            self._voice_sub = None
        if text:
            sub = Text(text, font=self.SUBTITLE_FONT, font_size=self.SUBTITLE_SIZE, color=self.SUBTITLE_COLOR)
            if sub.get_width() > 13:
                sub.set_width(13)
            sub.to_edge(DOWN, buff=0.3)
            sub.set_backstroke("#000000", 4)
            self.add(sub)
            self._voice_sub = sub

    def start_voice(self, text, speak=None, voice=None, rate=None, subtitle=None):
        """先等上一句念完，再開始念這句（不等它念完）。回傳 Line。"""
        self._vstate()
        self.wait_voice()
        say_text = speak if speak is not None else speakable(text)
        if enabled():
            wav, _ = synth(say_text, voice or self.VOICE, rate or self.RATE, self.ENGINE)
            d = duration(wav)
            self.add_sound(str(wav), time_offset=0.0)
        else:
            d = max(0.8, SEC_PER_CHAR * len(re.sub(r"\s", "", say_text)))
        t = self.get_time()
        cap = caption(text)
        self._voice_end = t + d
        self._voice_log.append(dict(t=t, d=d, text=cap))
        if self.SUBTITLE if subtitle is None else subtitle:
            self._subtitle(cap)
        return Line(self, t, d, cap)

    @contextmanager
    def voice(self, text, speak=None, voice=None, rate=None, subtitle=None):
        """with self.voice("...") as v: 這段動畫配著這句；離開時等到念完。"""
        line = self.start_voice(text, speak, voice, rate, subtitle)
        yield line
        self.wait_voice()

    def say(self, text, **kw):
        """念一句、念完才往下（沒有動畫）。回傳 Line。"""
        with self.voice(text, **kw) as line:
            pass
        return line

    def voice_lines(self):
        return list(self._vstate()._voice_log)

    def tear_down(self):
        self._vstate()
        if self._voice_sub is not None:
            self.remove(self._voice_sub)
        super().tear_down()
        fw = getattr(self, "file_writer", None)
        path = getattr(fw, "final_file_path", None) or getattr(fw, "movie_file_path", None)
        if path and self._voice_log:
            p = Path(str(path).replace("_temp.", "."))
            p.with_suffix(".srt").write_text(srt(self._voice_log), encoding="utf-8")
            print(f"[voice] 字幕檔 {p.with_suffix('.srt')}（{len(self._voice_log)} 句）")


def _make_voice_scene():
    from manimlib import Scene

    class VoiceScene(VoiceMixin, Scene):
        pass
    return VoiceScene


def __getattr__(name):                                  # VoiceScene 用到才 import manimlib（自我測試不需要 ManimGL）
    if name == "VoiceScene":
        return _make_voice_scene()
    raise AttributeError(name)


# ---------------------------------------------------------------- 自我測試

class _FakeScene(VoiceMixin):
    """不用 ManimGL 的假場景：只有時間、wait、add_sound。"""

    def __init__(self):
        self.t, self.sounds = 0.0, []

    def get_time(self):
        return self.t

    def wait(self, d):
        self.t += d

    def play(self, run_time=1.0):
        self.t += run_time

    def add_sound(self, path, time_offset=0.0):
        self.sounds.append((self.t + time_offset, path))


def check(net=False):
    assert speakable("圓的方程式是 $x^2+y^2=1$。") == "圓的方程式是 x 平方 加 y 平方 等於 1 。"
    assert caption("圓的方程式是 $x^2+y^2=1$。") == "圓的方程式是 x² + y² = 1。", caption("圓的方程式是 $x^2+y^2=1$。")
    assert stamp(3725.5) == "01:02:05,500"
    old = os.environ.get("COMBKIT_VOICE")
    os.environ["COMBKIT_VOICE"] = "0"                    # 離線：長度用字數估
    try:
        s = _FakeScene()
        with s.voice("一二三四五六七八九十") as v:       # 10 字 → 2.4 秒
            assert abs(v.duration - 2.4) < 1e-9
            s.play(run_time=1.0)
            assert abs(v.left() - 1.4) < 1e-9
        assert abs(s.t - (2.4 + PAD)) < 1e-9             # 離開 with：等到念完＋留白
        with s.voice("短句") as v:                       # 動畫比語音長：不多等
            s.play(run_time=3.0)
        t_after = s.t
        s.say("再一句")
        assert abs(s.voice_lines()[2]["t"] - t_after) < 1e-9   # 上一句早念完：馬上開始
        text = srt(s.voice_lines())
        assert text.startswith("1\n00:00:00,000 --> 00:00:02,700\n一二三四五六七八九十\n"), text
        assert text.count("-->") == 3
    finally:
        if old is None:
            os.environ.pop("COMBKIT_VOICE", None)
        else:
            os.environ["COMBKIT_VOICE"] = old
    if net:
        import tempfile
        from pydub import AudioSegment
        with tempfile.TemporaryDirectory() as td:
            os.environ["COMBKIT_VOICE_CACHE"] = td
            for eng in ("edge", "sapi"):
                w, used = synth("測試一句。", engine=eng)
                a = AudioSegment.from_file(w)
                assert used == eng and a.frame_rate == RATE_HZ and abs(a.max_dBFS - PEAK) < 0.2
                print(f"  {eng}：{a.duration_seconds:.2f} 秒")
            os.environ.pop("COMBKIT_VOICE_CACHE")
    print("voice check: OK (speak/caption, timing, srt" + (", edge+sapi" if net else "") + ")")
    return True


if __name__ == "__main__":
    check(net="--net" in sys.argv)
