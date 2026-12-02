"""
combkit.draw.sprite_kit —— 現成圖片當角色：圖片加工、每格重擺的 Sprite、一個 pose(t) 管全片的 TimelineScene、交件檢查
（1.232.0；Pillow＋ManimGL＋ffmpeg）。整理自 wojak 計畫的 plates.py（十張範例圖）與 film10.py（十秒短片）。

    圖片加工（PIL）  rgba、cached、duotone、face_tile、dye、stack_layers
    ManimGL          pic（圖檔 → ImageMobject，先轉 RGBA 並快取）、Sprite、sprite_points、TimelineScene
    聲音與交件       write_wav、deliver（無聲影片＋wav → 成品）、verify（量成品檔）、frame_sheet（抽格拼圖）

做的時候學到的：
  - 外來素材的格式很雜（調色盤 PNG、灰階加透明、webp）。直接給 ImageMobject 會出錯，一律先用 rgba() 轉成 RGBA。
  - 像素畫（例如 100×100 的零件）放大要用最近鄰（Image.NEAREST），不然會糊。
  - 分層零件裡的洋紅色常是「之後要染色」的記號，用 dye() 換成指定的顏色，明暗照原來的。
  - 只有線、沒有填色的 SVG 會透出後面的東西；帶白色方形底的 SVG 放在有顏色的背景上會露出白框。優先用透明底的 PNG。
  - 整支片用一個 pose(t) 擺好所有東西（TimelineScene），聲音用同一條時間軸合成，畫面和聲音就不會對不上。
    不要用一串 self.play：改一個時間點，後面全部要跟著改。
  - ImageMobject 每一格要平移、旋轉、壓扁時，不要累加變換；記住原始的四個角，每格從頭算（Sprite.put）。
  - 鏡頭跟著主角時，用「過去 0.1 秒的平均位置」當鏡頭位置（不用存狀態）；主角速度快的時候平均的時間要短，不然會跑出畫面。
  - 先用 640×360 做有聲音的粗剪，抽格拼成一張圖（frame_sheet）看過再算成品；第一版通常是主角太小、畫面太空。
  - 交件前量成品檔（verify）：解碼有沒有錯、格數、影音長度、峰值與響度。聲音聽不到的時候要在報告裡說「只量過」。
    numpy 合成的聲音正規化到峰值 −3 dBFS 後，響度大約只有 −27 LUFS；要大聲一點用 film_kit.master 拉到 −16 LUFS。

用法：python -m combkit.draw.sprite_kit   只跑自我測試（不產生檔案）
"""
import hashlib
import math
import re
import subprocess
import wave
from pathlib import Path

import numpy as np
from PIL import Image

from combkit.draw.art_kit import *  # noqa: F401,F403  （manimlib 的名稱與 hexrgb、rng）


# ---------------------------------------------------------------- 圖片加工（PIL）
def rgba(path):
    """讀圖並轉成 RGBA（調色盤 PNG、LA、webp 都先過這一關）。"""
    return Image.open(path).convert("RGBA")


def cached(name, make, *deps, folder=None, prefix=""):
    """make() 回傳 PIL 圖；存成 <folder>\\<prefix><name>_<雜湊>.png，回傳路徑字串。deps 變了就重做。folder 預設是執行資料夾的 _artcache。"""
    folder = Path(folder) if folder else Path.cwd() / "_artcache"
    folder.mkdir(exist_ok=True)
    p = folder / f"{prefix}{name}_{hashlib.md5(repr(deps).encode()).hexdigest()[:8]}.png"
    if not p.exists():
        make().save(p)
    return str(p)


def duotone(img, dark, light, gamma=1.2):
    """線稿 → 雙色：暗的像素變 dark、亮的變 light（十六進位色碼），透明度不變。"""
    a = np.asarray(img.convert("RGBA")).astype(float)
    t = (a[..., :3].mean(axis=2, keepdims=True) / 255) ** gamma
    rgb = (1 - t) * hexrgb(dark) + t * hexrgb(light)
    return Image.fromarray(np.dstack([rgb, a[..., 3]]).astype(np.uint8), "RGBA")


def face_tile(img, size, bg):
    """把一張透明底的圖縮到 size×size 的色塊上，貼齊底部（拼貼用的一格）。bg 是 PIL 認得的顏色。"""
    im = img.convert("RGBA")
    s = size / max(im.size)
    im = im.resize((max(1, round(im.width * s)), max(1, round(im.height * s))), Image.LANCZOS)
    tile = Image.new("RGBA", (size, size), bg)
    tile.alpha_composite(im, ((size - im.width) // 2, size - im.height))
    return tile


def dye(layer, color, margin=50, gain=1.15):
    """把洋紅色的記號像素（紅、藍都比綠高 margin 以上）換成 color，明暗照原來的。"""
    a = np.asarray(layer.convert("RGBA")).astype(float)
    r, g, b = a[..., 0], a[..., 1], a[..., 2]
    mag = (r > g + margin) & (b > g + margin)
    shade = (np.maximum(r, b) / 255)[..., None] * gain
    a[..., :3] = np.where(mag[..., None], np.clip(hexrgb(color) * shade, 0, 255), a[..., :3])
    return Image.fromarray(a.astype(np.uint8), "RGBA")


def stack_layers(layers, scale=1):
    """同尺寸的 RGBA 圖由下往上疊；scale > 1 時用最近鄰放大（像素畫）。大小不合的圖層略過。"""
    layers = [im.convert("RGBA") for im in layers]
    out = Image.new("RGBA", layers[0].size)
    for im in layers:
        if im.size == out.size:
            out.alpha_composite(im)
    return out.resize((out.width * scale, out.height * scale), Image.NEAREST) if scale != 1 else out


# ---------------------------------------------------------------- ManimGL
def pic(path, height, folder=None, prefix=""):
    """圖檔 → ImageMobject（先轉 RGBA 存到快取，再讀快取的檔）。"""
    p = Path(path)
    return ImageMobject(cached(p.stem, lambda: rgba(p), str(p), p.stat().st_size, folder=folder, prefix=prefix)).set_height(height)


def sprite_points(pts0, center, angle=0.0, sx=1.0, sy=1.0):
    """pts0（中心在原點的點）先各軸縮放、再轉 angle、再移到 center。"""
    c, s = math.cos(angle), math.sin(angle)
    p = np.asarray(pts0, dtype=float) * np.array([sx, sy, 1.0])
    q = np.c_[c * p[:, 0] - s * p[:, 1], s * p[:, 0] + c * p[:, 1], p[:, 2]]
    return q + np.array([center[0], center[1], 0.0])


class Sprite:
    """一張圖，每一格從原始的四個角重新擺：位置、角度、壓扁、透明度。src 是圖檔路徑或現成的 ImageMobject。"""

    def __init__(self, src, height, **kw):
        self.mob = src.set_height(height) if isinstance(src, Mobject) else pic(src, height, **kw)
        self.mob.move_to(ORIGIN)
        self.pts0 = self.mob.get_points().copy()
        self.h = height

    def put(self, center, angle=0.0, sx=1.0, sy=1.0, op=1.0):
        self.mob.set_points(sprite_points(self.pts0, center, angle, sx, sy))
        self.mob.set_opacity(op)
        return self

    def squash(self, x, floor, s):
        """站在 floor 上、高度變成 s 倍、寬度變成 1/√s 倍（落地的壓扁回彈）。"""
        return self.put((x, floor + s * self.h / 2), sx=1 / math.sqrt(s), sy=s)


def bounce(tau, depth=0.45, decay=6.0, freq=18.0):
    """落地後 tau 秒的高度倍率：1 − depth·e^(−decay·tau)·cos(freq·tau)。tau = 0 時最扁。"""
    return 1 - depth * math.exp(-decay * tau) * math.cos(freq * tau)


def lagged(f, t, window=0.12, n=5):
    """f 在過去 window 秒的平均（鏡頭跟拍用，不存狀態）。f 要能吃陣列。"""
    return float(np.mean(f(t - np.linspace(0, window, n))))


class TimelineScene(Scene):
    """
    整支片由一個時間變數決定。子類別寫：
        DUR      片長（秒）
        build()  建好所有物件並 add
        pose(t)  把每個物件擺到時刻 t 的樣子（位置、透明度、鏡頭 self.frame）
    用 art_kit.render_video(子類別, (寬, 高), fps, 資料夾, 檔名) 算成無聲 mp4，再用 deliver() 配上聲音。
    """
    DUR = 10.0

    def build(self):
        raise NotImplementedError

    def pose(self, t):
        raise NotImplementedError

    def construct(self):
        self.build()
        self.T = 0.0
        self.pose(0.0)
        clock = Mobject()

        def tick(m, dt):
            self.T += dt
            self.pose(min(self.T, self.DUR))
        clock.add_updater(tick)
        self.add(clock)
        self.wait(self.DUR)


# ---------------------------------------------------------------- 聲音與交件
def write_wav(path, x, sr=44100, peak=0.70):
    """x 是 (n,) 或 (n, 2) 的浮點陣列；正規化到峰值 peak（0.70 ≈ −3 dBFS），存成 16 位元 wav。"""
    x = np.asarray(x, dtype=float)
    x = x * (peak / max(np.abs(x).max(), 1e-12))
    with wave.open(str(path), "wb") as w:
        w.setnchannels(1 if x.ndim == 1 else x.shape[1])
        w.setsampwidth(2)
        w.setframerate(sr)
        w.writeframes(np.int16(x * 32767).tobytes())
    return path


def deliver(silent, wav, out, dur, abr="192k"):
    """無聲影片＋wav → 成品 mp4（畫面直接複製、聲音轉 AAC、長度切到 dur 秒）。"""
    subprocess.run(["ffmpeg", "-y", "-v", "error", "-i", str(silent), "-i", str(wav), "-map", "0:v:0", "-map", "1:a:0",
                    "-c:v", "copy", "-c:a", "aac", "-b:a", abr, "-t", str(dur), str(out)], check=True)
    return out


def verify(path):
    """量成品檔：尺寸、格數、影音長度、解碼有沒有錯、響度（LUFS）與峰值（dBFS）。沒有聲音軌時後面三項是 None。"""
    def probe(sel, entries):
        r = subprocess.run(["ffprobe", "-v", "error", "-select_streams", sel, "-show_entries", f"stream={entries}", "-of", "csv=p=0", str(path)],
                           capture_output=True, text=True)
        return r.stdout.strip().split(",") if r.stdout.strip() else None
    v, a = probe("v:0", "width,height,duration,nb_frames"), probe("a:0", "duration")
    dec = subprocess.run(["ffmpeg", "-v", "error", "-xerror", "-i", str(path), "-f", "null", "-"], capture_output=True, text=True)
    out = dict(width=int(v[0]), height=int(v[1]), v_dur=float(v[2]), frames=int(v[3]), a_dur=float(a[0]) if a else None,
               decode_ok=dec.returncode == 0 and not dec.stderr.strip(), lufs=None, peak_db=None)
    if a:
        r = subprocess.run(["ffmpeg", "-hide_banner", "-nostats", "-i", str(path), "-map", "0:a:0", "-af", "ebur128=peak=true", "-f", "null", "-"],
                           capture_output=True, text=True, errors="replace")
        tail = r.stderr[r.stderr.rfind("Summary:"):]
        m1, m2 = re.search(r"I:\s*(-?[\d.]+) LUFS", tail), re.search(r"Peak:\s*(-?[\d.]+) dBFS", tail)
        out.update(lufs=float(m1.group(1)) if m1 else None, peak_db=float(m2.group(1)) if m2 else None)
    return out


def frame_sheet(path, out, frames=None, fps=3, cols=6, rows=5, width=426):
    """抽格拼成一張圖。frames 給格號的串列就只抽那幾格（3 欄）；不給就每秒抽 fps 格、排成 cols×rows。"""
    if frames:
        sel = "+".join(f"eq(n,{n})" for n in frames)
        vf = f"select='{sel}',scale={width}:-1,tile=3x{math.ceil(len(frames) / 3)}"
        cmd = ["ffmpeg", "-y", "-v", "error", "-i", str(path), "-vf", vf, "-vsync", "0", "-frames:v", "1", str(out)]
    else:
        cmd = ["ffmpeg", "-y", "-v", "error", "-i", str(path), "-vf", f"fps={fps},scale={width}:-1,tile={cols}x{rows}", "-frames:v", "1", str(out)]
    subprocess.run(cmd, check=True)
    return out


def check():
    im = Image.new("RGBA", (4, 4), (255, 255, 255, 255))
    im.putpixel((0, 0), (0, 0, 0, 255))
    im.putpixel((1, 0), (255, 0, 255, 255))
    im.putpixel((2, 0), (128, 0, 128, 255))
    d = np.asarray(duotone(im, "#102030", "#F0E0D0"))
    assert tuple(d[0, 0, :3]) == (0x10, 0x20, 0x30) and tuple(d[3, 3, :3]) == (0xF0, 0xE0, 0xD0)
    y = np.asarray(dye(im, "#404040"))
    assert tuple(y[0, 1, :3]) == (73, 73, 73) and tuple(y[0, 2, :3]) == (36, 36, 36) and tuple(y[0, 0, :3]) == (0, 0, 0)   # 洋紅換色、明暗保留、其他不動
    t = face_tile(Image.new("RGBA", (10, 20), (255, 0, 0, 255)), 40, "#00FF00")
    ta = np.asarray(t)
    assert t.size == (40, 40) and tuple(ta[39, 20, :3]) == (255, 0, 0) and tuple(ta[39, 2, :3]) == (0, 255, 0)
    top = Image.new("RGBA", (4, 4), (0, 0, 0, 0))
    top.putpixel((3, 3), (0, 0, 255, 255))
    s = stack_layers([im, top, Image.new("RGBA", (5, 5))], scale=3)
    assert s.size == (12, 12) and s.getpixel((11, 11)) == (0, 0, 255, 255) and s.getpixel((0, 0)) == (0, 0, 0, 255)
    sq = np.array([[-1, 1, 0], [-1, -1, 0], [1, 1, 0], [1, -1, 0]], dtype=float)
    q = sprite_points(sq, (5, 2), angle=math.pi / 2, sx=2.0, sy=0.5)
    assert np.allclose(q[0], [5 - 0.5, 2 - 2, 0]) and np.allclose(q.mean(axis=0), [5, 2, 0])
    assert abs(bounce(0) - 0.55) < 1e-12 and abs(bounce(5) - 1) < 1e-9
    assert abs(lagged(lambda u: 2 * u, 1.0, window=0.2) - 1.8) < 1e-12
    print("sprite_kit check: duotone、dye、face_tile、stack_layers、sprite_points、bounce、lagged  OK")


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
