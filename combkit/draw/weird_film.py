"""
weird_film.py —— 有旁白、音效與隨機背景的怪核教學影片基底（ManimGL）

    class A01(FilmScene):
        voice_dir = ...                       # 旁白 wav 的快取資料夾
        weird_lines = ("門檻在看你", ...)      # 背景上隨機出現的句子（可省）
        def construct(self):
            self.rand_backdrop()              # 隨機調色盤＋隨機怪核模板（或隨機混搭的場景），由 film_seed 與第幾段決定，每次輸出都一樣
            self.title("A01　問題")
            f = self.formula(r"dX=\\mu\\,dt+\\sigma\\,dW")
            self.pop(f)
            self.say("粒子往哪裡漂，由 ", "$\\mu$", " 決定", speak="粒子往哪裡漂，由 mu 決定")
            self.clear_stage(glitch=3)

FilmScene 是 WeirdLesson 的子類別（白紙、win95、字幕、deco、eye… 都照舊），多了：
  隨機背景   rand_backdrop(text, lines, seed, pal, kind, dark, cut)
               pal="random"：從 pal_pool 抽一組調色盤（不和上一段重複）；kind="random"：tpl_share 的機率用六個怪核模板之一
               （layout="random"），其餘用隨機混搭（場景 × 物件，個數隨機）。這一段用了什麼記在 self.looks，也寫進 cues.json。
  旁白       say(..., speak=None)：念 speak；沒給就把字幕裡的 $...$ 轉成中文念法（combkit.voice.speakable），轉不了就略過數學式。
               用 combkit.voice.synth（edge-tts，要連網；快取在 voice_dir）。下一句字幕出現前會等上一句念完。
               環境變數 WEIRD_VOICE=0：不合成，長度用字數估（排版試跑用，不寫旁白提示）。
  英文字幕   類別屬性 subs = load_subs(資料夾)（{中文字幕: 英文}）：查得到的句子，字幕下面多一行小字英文（en_size、en_font、en_color），
               英文也記進 cues.json（make_film 另寫 .en.srt）。環境變數 WEIRD_EN=0 不畫。
  音效提示   換背景、清舞台、雜訊、閃字、標題、pop、play、cutaway 自動記；另外可以自己記 self.sfx("coin")（種類見 weird_sound）。
  提示檔     輸出影片時寫 <影片檔名>.cues.json（放在影片旁邊）：每句旁白與每個音效的時刻。weird_sound.make_film 用它混音。
  低影格率   --fps 6 之類：雜訊畫面與閃字至少兩格。
  小工具     card(*rows)、reveal(card, …)、table(rows)；plot(xr, yr, size, pos, xs, ys, title)（軸交在範圍左下角的圖）、
             curve(ax, x, y)、hist(ax, mids, h)、dots(ax, x, y)、vline(ax, x)、area(ax, x, y)

模組函式：tag(height, fps)（輸出檔名的尾巴）、plain(key)、speak_text(key)、load_subs(資料夾)、
          look_rng(film_seed, 類別名稱, 第幾段)、pick_look(rng, …)（rand_backdrop 怎麼抽；不需要開視窗就能算）。
完整的例子：範例 ex218（短片）與 manim\\projects\\amle_weird（12 幕）。

    python -m combkit.draw.weird_film        自我測試
"""
import json
import math
import os
import re
import zlib
from pathlib import Path

import numpy as np
from manimlib import *
from PIL import Image

from combkit.draw import weird_fx as Wf
from combkit.draw import weird_sound as WS
from combkit.draw.weird_lesson import (CRI, INK, PAPER, PBLUE, PGREEN, PORANGE, PPINK, PRED, PX_H, PX_W, PYELLOW, SUB, SUP, U, WIN_BLUE, WIN_GREY,
                                       WeirdLesson, px)

VOICE_ON = os.environ.get("WEIRD_VOICE", "1") != "0"
EN_ON = os.environ.get("WEIRD_EN", "1") != "0"         # WEIRD_EN=0：有 subs 也不畫英文字幕
SEC_PER_CHAR = 0.24                     # WEIRD_VOICE=0 時估旁白長度
MIX_PROPS = {"eye": (2, 6), "mushroom": (1, 3), "flower": (2, 5), "door": (1, 2), "door_open": 1, "chair": (1, 3), "window": (1, 2),
             "house": 1, "figure": (1, 2), "child": 1, "tv": (1, 2), "exit_sign": 1}


def tag(height, fps):
    """輸出檔名的尾巴：720p 30 fps 不加；其餘例如 _1080p、_720p6。"""
    if (height, fps) == (720, 30):
        return ""
    return f"_{height}p" + ("" if fps == 30 else str(fps))


def plain(key):
    """把 $...$ 拿掉。"""
    return re.sub(r"\s+", " ", re.sub(r"\$[^$]*\$", " ", key)).strip()


def speak_text(key):
    """字幕 → 要念的話：$...$ 轉成中文念法；轉不了就把數學式略過。回傳 (話, "auto" 或 "plain")。"""
    if "$" not in key:
        return key, "auto"
    try:
        from combkit import voice as V
        return V.speakable(key), "auto"
    except Exception:                                   # noqa: BLE001
        return plain(key), "plain"


def load_subs(folder, pattern="*.json"):
    """
    讀英文字幕 → {中文字幕（say 的各段接起來）: 英文}。folder 裡每個 json 是一串 {"zh": …, "en": …}（多的欄位不管），
    或直接是 {中文: 英文}。沒有英文的略過；資料夾不存在就回傳空的。
    """
    d = {}
    folder = Path(folder)
    for p in sorted(folder.glob(pattern)) if folder.is_dir() else ():
        data = json.loads(p.read_text(encoding="utf-8"))
        items = data.items() if isinstance(data, dict) else ((e["zh"], e.get("en")) for e in data)
        d.update({zh: en.strip() for zh, en in items if isinstance(en, str) and en.strip()})
    return d


def look_rng(film_seed, cls_name, seg):
    """rand_backdrop 的亂數：由影片的種子、類別名稱、第幾段決定，所以每次輸出抽到的都一樣。"""
    return np.random.default_rng([int(film_seed), zlib.crc32(str(cls_name).encode()), int(seg)])


def pick_look(rng, pal="random", kind="random", last_pal=None, recent=(), pal_pool=("original",) + tuple(Wf.WEIRD_PALS), tpl_share=0.5):
    """
    抽這一段的樣子 → (調色盤, "template" 或 "mix", 模板或場景的名稱, 構圖的種子)。
      pal="random"   從 pal_pool 抽，不和 last_pal 相同；其他值照給的（None＝不換）
      kind="random"  tpl_share 的機率是 "template"（六個怪核模板），其餘 "mix"（七個場景的隨機混搭）；
                     也可以直接給 "template"、"mix" 或模板／場景的名稱。名稱不和 recent 最後三個重複。
    """
    if pal == "random":
        pool = [p for p in pal_pool if p != last_pal] or list(pal_pool)
        pal = pool[int(rng.integers(len(pool)))]
    if kind == "random":
        kind = "template" if rng.random() < tpl_share else "mix"
    if kind in ("template", "mix"):
        names = sorted(Wf.TEMPLATES) if kind == "template" else sorted(Wf.SCENES)
        pool = [n for n in names if n not in list(recent)[-3:]] or names
        name = pool[int(rng.integers(len(pool)))]
    else:
        assert kind in Wf.TEMPLATES or kind in Wf.SCENES, f"沒有這個模板或場景：{kind}"
        name, kind = kind, ("template" if kind in Wf.TEMPLATES else "mix")
    return pal, kind, name, int(rng.integers(1, 1 << 30))


class FilmScene(WeirdLesson):
    voice_dir = None                                    # 旁白 wav 的快取；None ＝ 執行時所在資料夾的 voice_cache\
    voice_name, voice_rate = "zh-TW-HsiaoChenNeural", "+6%"
    voice_gap = 0.25                                    # 一句念完到下一句字幕之間至少留這麼久
    film_seed = 0                                       # 隨機背景的種子（和類別名稱、第幾段一起決定）
    pal_pool = ("original",) + tuple(Wf.WEIRD_PALS)     # rand_backdrop 抽調色盤的範圍
    tpl_share = 0.5                                     # rand_backdrop 用六個模板的機率（其餘是隨機混搭）
    weird_lines = ()                                    # 模板上的句子從這裡抽；空的就用模板自己的
    subs = None                                         # {字幕各段接起來的字: 英文}（load_subs 讀）；給了就在字幕下面加一行小字英文
    en_size, en_font, en_color = 17, "Arial", "#D0D0D0"

    def setup(self):
        super().setup()
        self._cues, self._voice_end, self._quiet, self._seg = [], 0.0, 0, 0
        self.looks, self._last_pal, self._recent = [], None, []

    # ------------------------------------------------------------------ 提示
    def cue(self, kind, name, **kw):
        self._cues.append(dict(t=round(float(self.time), 4), kind=kind, name=name, **kw))

    def sfx(self, name, **kw):
        assert name in WS.GAIN, f"沒有這種音效：{name}（有 {sorted(WS.GAIN)}）"
        self.cue("sfx", name, **kw)

    def _finish_voice(self):
        left = self._voice_end - self.time
        if left > 1e-3:
            self.wait(left)

    def tear_down(self):
        self._finish_voice()
        path = getattr(self.file_writer, "movie_file_path", None) if getattr(self, "file_writer", None) is not None else None
        if path and getattr(self.file_writer, "write_to_movie", False) and not self.skip_animations:
            out = Path(path).with_suffix(".cues.json")
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text(json.dumps(dict(scene=type(self).__name__, height=self.camera.get_pixel_height(), fps=self.camera.fps, seconds=round(float(self.time), 4),
                                           voice=VOICE_ON, looks=self.looks, cues=self._cues), ensure_ascii=False, indent=0), encoding="utf-8")
        super().tear_down()

    # ------------------------------------------------------------------ 字幕＋旁白
    def _synth(self, text):
        os.environ["COMBKIT_VOICE_CACHE"] = str(self.voice_dir or Path.cwd() / "voice_cache")
        from combkit import voice as V
        return V.synth(text, voice=self.voice_name, rate=self.voice_rate, engine="edge")[0]

    def make_caption(self, *parts, color=PAPER):
        """字幕；self.subs 裡查得到英文時，在下面加一行小字（黑底一起包住）。"""
        cap = super().make_caption(*parts, color=color)
        en = (self.subs or {}).get("".join(p for p in parts if isinstance(p, str)))
        if not (EN_ON and en):
            return cap
        _, body = cap
        e = Text(en, font=self.en_font, font_size=self.en_size, color=self.en_color)
        if e.get_width() > FRAME_WIDTH - 1.0:
            e.set_width(FRAME_WIDTH - 1.0)
        body.shift(0.12 * UP)
        e.move_to((self.caption_y - 0.34) * UP)
        top, bot = body.get_top()[1] + 0.13, e.get_bottom()[1] - 0.09
        box = Rectangle(width=max(body.get_width(), e.get_width()) + 0.5, height=top - bot, stroke_width=0, fill_color=INK, fill_opacity=0.88)
        box.move_to((top + bot) / 2 * UP)
        return VGroup(box, body, e)

    def say(self, *parts, wait=None, color=PAPER, speak=None):
        self._finish_voice()
        key = "".join(p for p in parts if isinstance(p, str))
        if key:
            text, how = (speak, "given") if speak else speak_text(key)
            if VOICE_ON:
                wav = self._synth(text)
                d = WS.wav_seconds(wav)
                self.cue("voice", wav.name, dur=round(d, 3), text=key, speak=text, how=how, en=(self.subs or {}).get(key, ""))
            else:
                d = SEC_PER_CHAR * len(text)
            self._voice_end = self.time + d + self.voice_gap
        return super().say(*parts, wait=0 if wait is None and key else wait, color=color)

    def clear_say(self):
        self._finish_voice()
        super().clear_say()

    # ------------------------------------------------------------------ 背景
    def set_backdrop(self, bg, cut=True):
        """把一張現成的圖（self.img 做的 ImageMobject）換成背景。"""
        self.sfx("start" if self.time < 0.05 else "cut")
        if cut and self._bg is not None:
            self.glitch(3)
        if self._bg is not None:
            self.remove(self._bg)
        self._bg = bg
        self.add(bg)
        if not self._grains and self.grain_amount:      # 顆粒層（和 WeirdLesson.backdrop 相同）
            self._grains = [self.img(lambda s=s: Wf.grain_layer((PX_W, PX_H), self.grain_amount, s, cell=2), "grain", self.grain_amount, s, height=FRAME_HEIGHT)
                            for s in range(3)]
            st, gs = {"t": 0.0}, self._grains

            def tick(m, dt):
                st["t"] += dt
                i = int(st["t"] * 10) % len(gs)
                for j, g in enumerate(gs):
                    g.set_opacity(1.0 if j == i else 0.0)

            gs[0].add_updater(tick)
        for g in self._grains:
            self.remove(g)
        self.add(*self._grains)
        for g in reversed(self._grains):
            self.bring_to_back(g)
        self.bring_to_back(bg)
        return bg

    def backdrop(self, *args, **kw):
        self.sfx("start" if self.time < 0.05 else "cut")
        return super().backdrop(*args, **kw)

    def rand_backdrop(self, text=None, lines=None, seed=None, pal="random", kind="random", dark=0.0, cut=True):
        """
        隨機背景：調色盤與構圖都抽籤。
          text／lines   畫在背景上的句子（一句／幾句）；都不給就從 weird_lines 抽，weird_lines 是空的就用模板自己的
          seed          None：由 film_seed、類別名稱與「第幾次呼叫」決定（每次輸出都一樣）；給數字就照那個數字
          pal           "random"；或直接指定（寫法見 weird_fx.as_pal；"original"＝原色）；None＝不換，沿用目前的
          kind          "random"、"template"、"mix"，或六個模板／七個場景的名稱（"watchers"…"pool"、"meadow"…）
        這次抽到什麼記在 self.looks[-1]：dict(seg, pal, kind, name, seed)。
        """
        self._seg += 1
        rng = look_rng(self.film_seed, type(self).__name__, self._seg) if seed is None else np.random.default_rng([int(seed), 77])
        pal, kind, name, s = pick_look(rng, pal, kind, self._last_pal, self._recent, self.pal_pool, self.tpl_share)
        if pal is not None:
            self._last_pal = pal
            self.set_palette(None if pal == "original" else pal)
        self._recent.append(name)
        if lines is None and text is None and self.weird_lines:
            k = int(rng.integers(1, 3))
            lines = [str(v) for v in rng.choice(list(self.weird_lines), size=min(k, len(self.weird_lines)), replace=False)]
        if lines is None and text is not None:
            lines = [text]
        self.looks.append(dict(seg=self._seg, pal=str(self._last_pal), kind=kind, name=name, seed=s, t=round(float(self.time), 2)))
        if kind == "template":
            def make():
                kw = dict(size=(PX_W, PX_H), seed=s, layout="random")
                if lines:
                    kw.update(lines=tuple(lines)) if name in ("mushroom", "pool") else kw.update(text=lines[0])
                im = Wf.TEMPLATES[name](**kw).flatten().convert("RGB")
                im = Wf.degrade(im, 0.6, 40)
                return Image.blend(im, Image.new("RGB", im.size, "#000000"), dark) if dark else im

            bg = self.img(make, "tplbg", name, s, tuple(lines or ()), dark, height=FRAME_HEIGHT)
            return self.set_backdrop(bg, cut=cut)
        kinds = [str(v) for v in rng.choice(sorted(MIX_PROPS), size=int(rng.integers(2, 4)), replace=False)]
        props = [(n, MIX_PROPS[n]) for n in kinds]
        stairs = bool(name in ("meadow", "pastel", "clouds", "dusk") and rng.random() < 0.25)
        return self.backdrop(name, props, seed=s % 100000, text=list(lines) if lines else None, dark=dark, stairs=stairs, cut=cut)

    # ------------------------------------------------------------------ 轉場與變換（都記一個音效）
    def title(self, *args, **kw):
        self.sfx("title")
        return super().title(*args, **kw)

    def pop(self, *mobs, **kw):
        self.sfx("pop")
        self._quiet += 1
        try:
            return super().pop(*mobs, **kw)
        finally:
            self._quiet -= 1

    def play(self, *anims, **kw):
        if not self._quiet:
            self.sfx("move", dur=float(kw.get("run_time") or 1.0))
        return super().play(*anims, **kw)

    def cutaway(self, *mobs):
        self.sfx("tick")
        return super().cutaway(*mobs)

    def clear_stage(self, keep=(), glitch=0):
        self._finish_voice()
        if not glitch:
            self.sfx("clear")
        return super().clear_stage(keep=keep, glitch=glitch)

    def glitch(self, frames=4):
        fps = self.camera.fps
        if fps >= 24:
            self.sfx("glitch", dur=frames / 30)
            return super().glitch(frames)
        n = max(2, round(frames * fps / 30))              # 低影格率：至少兩格雜訊
        self.sfx("glitch", dur=n / fps)
        super().glitch(0)                                 # 只把雜訊圖做出來
        for i in range(n):
            m = self._noise[i % 3]
            self.add(m)
            self.wait(1 / fps)
            self.remove(m)

    def flash_text(self, text, frames=5, **kw):
        fps = self.camera.fps
        if fps < 24:                                      # 低影格率：至少兩格，不然一閃就沒了
            frames = max(frames, math.ceil(2 * 30 / fps))
        self.sfx("flash", dur=frames / 30)
        return super().flash_text(text, frames, **kw)

    # ------------------------------------------------------------------ 小工具
    def card(self, *rows, title=None, buff=0.22, align=LEFT, pad=0.3, fill=PAPER):
        """幾列（Mobject，或字串＝一行中文）由上往下排在一張白紙上；title 給了就改用 Windows 95 視窗。.rows 是各列。"""
        mobs = [self.line(r, size=28) if isinstance(r, str) else r for r in rows]
        body = VGroup(*mobs).arrange(DOWN, buff=buff, aligned_edge=align)
        g = self.win95(body, title=title, pad=pad) if title else self.paper(body, pad=pad, fill=fill)
        g.rows = mobs
        return g

    def reveal(self, card, says=(), gap=0.5, **kw):
        """先出紙，再一列一列出內容。says[i] 是第 i 列出現時的字幕（字串、tuple＝幾段、dict＝say 的參數，None＝不說）。"""
        rows = card.rows
        shell = [m for m in card if m is not card.body]
        self.sfx("pop")
        self.add(*shell)
        for i, r in enumerate(rows):
            s = says[i] if i < len(says) else None
            if isinstance(s, dict):
                self.say(*s["parts"], speak=s.get("speak"))
            elif isinstance(s, (tuple, list)):
                self.say(*s)
            elif s:
                self.say(s)
            self._quiet += 1
            try:
                self.play(FadeIn(r, shift=0.08 * UP), run_time=0.3)
            finally:
                self._quiet -= 1
            self.sfx("tick")
            if self._cap is not None:
                self.bring_to_front(self._cap)
            self.wait(gap)
        return card

    def table(self, rows, col_buff=0.45, row_buff=0.2, align=None):
        """rows：二維的 Mobject。每一欄照自己最寬的那格對齊（align[j]＝LEFT／RIGHT／ORIGIN）。回傳 VGroup（.cells[i][j]）。"""
        nc = max(len(r) for r in rows)
        wid = [max(r[j].get_width() for r in rows if j < len(r)) for j in range(nc)]
        hei = [max(m.get_height() for m in r) for r in rows]
        g = VGroup()
        y = 0.0
        for i, r in enumerate(rows):
            x = 0.0
            for j, m in enumerate(r):
                side = float(align[j][0]) if align else 0.0
                m.move_to(np.array([x + wid[j] / 2, y - hei[i] / 2, 0.0]))
                if side < 0:
                    m.shift((x - m.get_left()[0]) * RIGHT)
                elif side > 0:
                    m.shift((x + wid[j] - m.get_right()[0]) * RIGHT)
                g.add(m)
                x += wid[j] + col_buff
            y -= hei[i] + row_buff
        g.cells = rows
        return g.center()

    def plot(self, xr, yr, size=(6.0, 4.0), pos=ORIGIN, xs=(), ys=(), title=None, tick=22, fmt="{:g}", margin=(0.7, 0.4, 0.3, 0.55)):
        """
        一張放在 Windows 95 視窗（給 title）或白紙（title=None）上的圖：左軸與下軸交在 (xr[0], yr[0])。
        ManimGL 的 Axes 兩條軸一定交在 (0, 0)，範圍不含 0 時軸會跑到圖外面；這裡只拿 Axes 換座標，軸與刻度自己畫。
          xr、yr   (最小, 最大)；size＝整張紙的 (寬, 高)；pos＝中心；xs、ys＝要標數字的刻度；margin＝(左, 右, 上, 下) 留白
        回傳 (紙或視窗, ax, 軸與刻度的 VGroup)。ax 不用加進畫面，只用來換座標：curve／hist／dots／vline／area 都吃它。
        """
        w, h = size
        ml, mr, mt, mb = margin
        shell = self.win95(size=(w, h), title=title) if title else self.paper(Rectangle(width=w, height=h, stroke_width=0, fill_opacity=0), pad=0.0)
        shell.move_to(pos)
        box = shell.inner if title else shell.body
        ax = self.axes((xr[0], xr[1], xr[1] - xr[0]), (yr[0], yr[1], yr[1] - yr[0]), width=w - ml - mr, height=h - mt - mb)
        want = box.get_center() + (ml - mr) / 2 * RIGHT + (mb - mt) / 2 * UP
        ax.shift(want - (ax.c2p(xr[0], yr[0]) + ax.c2p(xr[1], yr[1])) / 2)
        o = ax.c2p(xr[0], yr[0])
        fr = VGroup(Line(o, ax.c2p(xr[1], yr[0])).set_stroke(INK, 2.5), Line(o, ax.c2p(xr[0], yr[1])).set_stroke(INK, 2.5))
        for v in xs:
            q = ax.c2p(v, yr[0])
            fr.add(Line(q, q + 0.08 * DOWN).set_stroke(INK, 2), self.tex(fmt.format(v), tick).next_to(q, DOWN, buff=0.14))
        for v in ys:
            q = ax.c2p(xr[0], v)
            fr.add(Line(q, q + 0.08 * LEFT).set_stroke(INK, 2), self.tex(fmt.format(v), tick).next_to(q, LEFT, buff=0.14))
        return shell, ax, fr

    def area(self, ax, x, y, color=PBLUE, opacity=0.3, base=None):
        """曲線底下的面積（填色，沒有邊線）；base＝底線的高度（預設是 y 軸的下端）。"""
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        b = ax.y_range[0] if base is None else base
        m = VMobject()
        m.set_points_as_corners(self._map(ax, np.concatenate([[x[0]], x, [x[-1], x[0]]]), np.concatenate([[b], y, [b, b]])))
        return m.set_stroke(color, 0).set_fill(color, opacity)

    @staticmethod
    def _map(ax, x, y):
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        x0, y0 = ax.x_range[0], ax.y_range[0]
        p0, p1, p2 = ax.c2p(x0, y0), ax.c2p(x0 + 1, y0), ax.c2p(x0, y0 + 1)
        return p0 + np.outer(x - x0, p1 - p0) + np.outer(y - y0, p2 - p0)

    def curve(self, ax, x, y, color=INK, width=3.0):
        """資料點連成的折線（一個 VMobject）。"""
        m = VMobject()
        m.set_points_as_corners(self._map(ax, x, y))
        return m.set_stroke(color, width)

    def hist(self, ax, mids, h, color=PBLUE, opacity=0.45, width=1.5):
        """直方圖：一個填色的階梯形（mids 是每格的中點、等寬）。"""
        mids, h = np.asarray(mids, dtype=float), np.asarray(h, dtype=float)
        w = mids[1] - mids[0]
        xs = np.repeat(np.concatenate([mids - w / 2, [mids[-1] + w / 2]]), 2)
        ys = np.concatenate([[ax.y_range[0]], np.repeat(h, 2), [ax.y_range[0]]])
        m = VMobject()
        m.set_points_as_corners(self._map(ax, np.append(xs, xs[0]), np.append(ys, ys[0])))
        return m.set_stroke(color, width).set_fill(color, opacity)

    def dots(self, ax, x, y, r=0.05, color=PRED):
        return VGroup(*[Dot(p, radius=r, fill_color=color) for p in self._map(ax, x, y)])

    def vline(self, ax, x, color=PRED, width=3.0, dash=0.1):
        a, b = self._map(ax, [x, x], [ax.y_range[0], ax.y_range[1]])
        return DashedLine(a, b, dash_length=dash).set_stroke(color, width)


def check():
    assert tag(720, 30) == "" and tag(720, 6) == "_720p6" and tag(1080, 30) == "_1080p" and tag(2160, 6) == "_2160p6"
    assert plain("由 $\\mu$ 決定") == "由 決定" and speak_text("沒有數學")[0] == "沒有數學"
    t, how = speak_text("由 $\\mu$ 決定")
    assert "$" not in t and how in ("auto", "plain")
    # 抽籤：同樣的種子抽到一樣的；調色盤不連續重複；名稱不和前三個重複；模板約佔 tpl_share
    last, recent, pals, kinds = None, [], [], []
    for seg in range(1, 401):
        a = pick_look(look_rng(7, "X", seg), last_pal=last, recent=recent)
        assert a == pick_look(look_rng(7, "X", seg), last_pal=last, recent=recent)
        pal, kind, name, s = a
        assert pal != last and name not in recent[-3:] and 1 <= s < 1 << 30
        assert (kind == "template" and name in Wf.TEMPLATES) or (kind == "mix" and name in Wf.SCENES)
        last = pal
        recent.append(name)
        pals.append(pal)
        kinds.append(kind)
    assert set(pals) == {"original", *Wf.WEIRD_PALS} and 0.4 < kinds.count("template") / 400 < 0.6
    assert pick_look(look_rng(7, "X", 1)) != pick_look(look_rng(8, "X", 1)) or pick_look(look_rng(7, "X", 2)) != pick_look(look_rng(8, "X", 2))
    assert pick_look(look_rng(1, "X", 1), pal="night", kind="pool")[:3] == ("night", "template", "pool")
    assert pick_look(look_rng(1, "X", 1), pal=None, kind="meadow")[:3] == (None, "mix", "meadow")
    assert set(MIX_PROPS) <= set(Wf.PROPS) and all(n in WS.GAIN for n in ("start", "cut", "clear", "glitch", "flash", "pop", "title", "move", "tick"))
    for name in ("say", "make_caption", "rand_backdrop", "card", "reveal", "table", "plot", "curve", "hist", "dots", "vline", "area", "sfx"):
        assert callable(getattr(FilmScene, name))
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:                # 英文字幕檔：兩種寫法都讀、沒有英文的略過
        Path(tmp, "a.json").write_text(json.dumps([dict(zh="門檻", en=" threshold ", speak="x"), dict(zh="空的", en="")], ensure_ascii=False), encoding="utf-8")
        Path(tmp, "b.json").write_text(json.dumps({"粒子": "particle"}, ensure_ascii=False), encoding="utf-8")
        assert load_subs(tmp) == {"門檻": "threshold", "粒子": "particle"} and load_subs(Path(tmp) / "nothing") == {}
    assert FilmScene.subs is None
    print(f"weird_film check: 檔名尾巴、字幕→念法、英文字幕檔、隨機背景的抽籤（400 段：{len(set(pals))} 組調色盤都抽到、不連續重複、"
          f"模板佔 {kinds.count('template') / 4:.0f}%、可重現）  OK")
    return True


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
