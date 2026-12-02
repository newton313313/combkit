"""
back_film.py —— 後室 Level 0–9 合成影片（720p、30 fps、約 3 分 47 秒）：使用者給的兩首背景音樂＋taira-komori.net 的音效，和 Level 0–9 的循環動畫逐格對齊。

    畫面：每個 level 用它 GIF 那一個函式（back_gif 的 level0/1/2/4/6/7、back_more 的 14/15/18/19 號），
          在 1600×900（徑向漸層底）畫，再用「攝影機」裁切縮放到 1280×720，所以可以慢慢推近、搖鏡、震動。
    音樂：兩首都是 80 BPM（一小節 3.00 秒）。The Beige Corridor 從 0.03 秒開始（前 24 秒是安靜的前奏，24.10 秒進拍），
          Unending Hallway 接在 156.10 秒（它在 60.05 秒戛然而止 → 216.10 秒畫面一起斷電）。
          所有換關都落在小節線上；Beige 兩次「抽空」（106.6–108.1、130.6–132.1 秒）正好是 4→5（雷光、關門的黑、開門）與 5→6（熄燈）。
    循環：每個 level 的循環拉長成 6 秒（2 小節），相位讓事件（斷電、地震、閃電、停電、路燈閃）落在拍點上；
          某幾圈不要事件時，把 t 換成 t + 1（back_gif 的函式用 0.55 <= t < 0.72 這種判斷，t + 1 就不成立，其餘都是週期 1 的函式，畫面不變）。
    音效：由同一張時間表推出每個事件的時刻（event_times），音效就放在那裡；位置換成左右聲道（pan）。
          燈管閃爍的亮度是由音效檔裡的起音時刻（FLUOR1_ON、FLUOR2_ON）決定的，所以閃一下就響一下。

用法（在 codes\\ 裡）：
    python back_film.py                 只跑 check()（時間表、拍點、事件與音效對齊）
    python back_film.py still 24.2 …    單格預覽到 ..\\video\\_stills\\（可覆蓋）
    python back_film.py sheet           關鍵時刻拼成 ..\\video\\_stills\\sheet.png
    python back_film.py video [N]       用 N 個行程（預設 10）分段算圖 → ..\\video\\_build\\silent.mp4（已算好的段落會沿用；--fresh 重算）
    python back_film.py audio           混音 → ..\\video\\_build\\mix.wav
    python back_film.py mux             合成 ..\\video\\Backrooms_L00-09_vN.mp4（N 取下一個沒用過的，絕不覆寫）
    python back_film.py all             video ＋ audio ＋ mux

通用的零件（緩動、節拍格、循環與事件掃描、攝影機、9 種轉場、字、分段算圖、混音、母帶、字幕）在 combkit.film_kit；
這裡只留後室專用的部分：關卡表、場景、事件旗標、每個轉場要接哪兩關、音效的編排。
"""
import json
import math
import os
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFilter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(next((p for p in Path(__file__).resolve().parents if (p / "combkit" / "combkit").is_dir()), Path(".")) / "combkit"))
try:
    import back_forms as B
    import back_gif as G
    import back_more as M
except ImportError:
    from combkit import back_forms as B
    from combkit import back_gif as G
    from combkit import back_more as M
from combkit import font_forms as FF   # noqa: E402
from combkit import film_kit as FK     # noqa: E402

VIDEO = HERE.parent / "video"
BUILD = VIDEO / "_build"
STILLS = VIDEO / "_stills"
SFX = Path(os.environ.get("TAIRA_SFX") or r"C:\MyFortran\workspall\downweb104\files\taira-komori.net\sound_os2")   # 外部音效庫；換位置時設環境變數 TAIRA_SFX
MUSIC = {"beige": Path.home() / "Downloads" / "The_Beige_Corridor.mp4", "hall": Path.home() / "Downloads" / "Unending_Hallway.mp4"}

FPS, OW, OH = 30, 1280, 720
SW, SH = 1600, 900                       # 場景先畫在這個大小，攝影機最多推近 1.25 倍仍是原生解析度
FW = 8 * 16 / 9
US, UO = SW / FW, OW / FW                # 每個畫面單位的像素數（場景、輸出）
PX = OW / 1280                           # 像素尺寸（字級、條紋寬、波長…）都以 720p 為準乘上它
RES = "720p"
SCR = FK.Screen(OW, OH, FPS)


def set_res(name="720p"):
    """切換解析度：720p（場景 1600×900 → 1280×720）或 4k（場景 4800×2700 → 3840×2160）。要在 init() 之前呼叫。"""
    global OW, OH, SW, SH, US, UO, PX, RES, BUILD, BUBBLES, SCR
    k = {"720p": 1, "4k": 3}[name]
    OW, OH, SW, SH = 1280 * k, 720 * k, 1600 * k, 900 * k
    US, UO, PX, RES = SW / FW, OW / FW, OW / 1280, name
    SCR = FK.Screen(OW, OH, FPS)
    BUILD = VIDEO / ("_build" if k == 1 else "_build_4k")
    BUBBLES = None
    _INIT.clear()
    grad.cache_clear()
    text_mask.cache_clear()


def P(v):
    return v * PX
TAU = 2 * math.pi

# ---------------------------------------------------------------- 音樂的時間格
BAR, BEAT = 3.0, 0.75                    # 80 BPM
BEIGE_AT = 0.03                          # The Beige Corridor 在影片的起點（讓小節線落在整數格上）
D0 = 24.07 + BEIGE_AT                    # Beige 進拍的那一個強拍
HALL_BEAT0 = 0.045                       # Unending Hallway 第一拍在檔案裡的時刻
HALL_LEN = 60.045                        # 它在這裡結束（20 小節）
GRID = FK.Beats(80, D0, FPS)


def bar(k):
    return GRID.bar(k)


HALL_AT = round(bar(44) - HALL_BEAT0, 4)  # Hallway 的第一拍落在第 44 小節線（Beige 結束的那一拍）
T_TITLE = bar(-7)                         # 片名的燈管亮起
T_TITLE_OFF = bar(-5) - BEAT              # 片名熄滅（喀一聲）
CUT = bar(64)                             # Hallway 結束 → 斷電
TOTAL = round(CUT + 11.0, 4)
NFRAMES = int(round(TOTAL * FPS))
PERIOD = 6.0                              # 每個循環 2 小節

# ---------------------------------------------------------------- 各 level：起點、相位、哪幾圈有事件、攝影機關鍵格 (時刻, 縮放, 中心 x, 中心 y)
LV = {
    0: dict(start=bar(-5), phase=0.15, cam=[(bar(-5), 1.0, 0.0, 0.0), (bar(-1), 1.12, 0.0, 0.25)]),
    1: dict(start=bar(0), phase=0.05, on=(1, 2), cam=[(bar(0), 1.23, 0.0, 0.0), (bar(1), 1.2, 0.0, 0.6), (bar(7) - 3.0, 1.18, 0.0, -0.65)]),
    2: dict(start=bar(7), phase=0.30, on=(1, 3), cam=[(bar(7), 1.2, -0.4, 0.6), (bar(13), 1.06, 0.0, 0.0)]),
    3: dict(start=bar(14), phase=0.12, cam=[(bar(14), 1.0, 0.0, 0.0), (bar(21) - 3.0, 1.15, -0.6, 0.3)]),
    4: dict(start=bar(21), phase=0.37, on=(1, 3), cam=[(bar(21), 1.0, 0.0, 0.0), (bar(28) - 1.5, 1.18, 1.08, 0.6)]),
    5: dict(start=bar(28), phase=0.0, cam=[(bar(28) - 0.5, 1.25, 0.0, 0.3), (bar(29), 1.2, 0.0, 0.3), (bar(36) - 1.5, 1.0, 0.0, 0.0)]),
    6: dict(start=bar(36), phase=0.0, cam=[(bar(36), 1.1, -0.6, 0.0), (bar(44), 1.1, 0.6, 0.0)]),
    7: dict(start=bar(44), phase=0.0, cam=[(bar(44), 1.15, 0.0, 0.45), (bar(51) - 3.0, 1.15, 0.0, -0.45)]),
    8: dict(start=bar(51), phase=0.0, cam=[(bar(51), 1.0, 0.0, 0.0), (bar(58) - 3.0, 1.2, 0.6, 0.6)]),
    9: dict(start=bar(58), phase=0.9, cam=[(bar(58), 1.2, 0.0, 0.4), (bar(64), 1.0, 0.0, 0.0)]),
}
GIF_LV = (0, 1, 2, 4, 6, 7)               # back_gif 的函式
MORE_LV = (3, 5, 8, 9)                    # back_more 的 GIF 那一張

# 轉場：(名稱, 前一關, 後一關, 開始, 結束)；結束都在小節線上（4→5、5→6 跨過 Beige 的抽空）
TRANS = [
    ("noclip", 0, 1, bar(-1), bar(0)),
    ("descend", 1, 2, bar(7) - 3.0, bar(7)),
    ("glitch", 2, 3, bar(14) - 1.5, bar(14)),
    ("burn", 3, 4, bar(21) - 3.0, bar(21)),
    ("door", 4, 5, bar(28) - 1.5, bar(28) + 1.5),
    ("lightsout", 5, 6, bar(36) - 1.5, bar(36) + 1.5),
    ("flood", 6, 7, bar(43), bar(44)),
    ("sink", 7, 8, bar(51) - 3.0, bar(51)),
    ("iris", 8, 9, bar(58) - 3.0, bar(58)),
]

# 音效檔裡的起音時刻（秒；check() 會用檔案重新量一次）：燈管閃的節奏照這些時刻
FLUOR1_ON = [0.14, 0.40]                                 # electric01/fluorescent_switch1：Level 0 亮起
FLUOR2_ON = [0.06, 0.20, 0.40, 0.90, 1.26, 1.58]         # electric01/fluorescent_switch2：片名亮起
LIGHTSOUT = [(0.00, 0.10), (0.20, 0.07), (0.38, 0.12), (0.62, 0.05)]   # 5→6：熄燈前的四次斷續（相對 130.6 秒；每次配一聲燈管的喀滋）
LIGHTSOUT_OFF = 0.75                                     # 之後跳電（相對 130.6 秒）


smooth, ease_out, hexrgb, glitch_env = FK.smooth, FK.ease_out, FK.hexrgb, FK.hump


# ---------------------------------------------------------------- 循環位置與事件
def tl(lv, T):
    """level lv 在影片時刻 T 的循環位置 t（傳給畫面函式的值）；這一圈不要事件時回傳 t + 1。"""
    d = LV[lv]
    return FK.loop_pos(T, d["start"], PERIOD, d["phase"], d.get("on"))


def _flags(lv, t):
    """畫面函式裡的事件狀態（和 back_gif / back_more 的判斷一字不差）。"""
    tm = t % 1
    if lv == 0:
        return {"flick": (int(t * 100) % 100) in range(40, 46)}
    if lv == 1:
        return {"blackout": 0.55 <= t < 0.72}
    if lv == 2:
        return {"quake": 0.30 <= t < 0.38}
    if lv == 3:
        return {"outage": 0.62 <= tm < 0.72}
    if lv == 4:
        return {"flash": 0.62 <= t < 0.65}
    if lv == 9:
        return {"lamp": 0.4 <= tm < 0.46 or 0.5 <= tm < 0.53}
    return {}


def window(lv):
    """level lv 在影片裡出現的時段（含前後轉場）。"""
    a = LV[lv]["start"]
    b = CUT
    for name, x, y, t0, t1 in TRANS:
        if y == lv:
            a = min(a, t0)
        if x == lv:
            b = t1
    return a, b


@lru_cache(maxsize=None)
def event_times(lv, key):
    """逐格掃過 level lv 出現的時段，回傳事件 key 每次開始、結束的影片時刻 [(開始, 結束)]。"""
    a, b = window(lv)
    return FK.scan_events(lambda T: _flags(lv, tl(lv, T)).get(key, False), a, b, FPS)


def shown_events(lv, key):
    """只留這一關「看得到」的事件：從它的起點到下一個轉場開始之前（轉場裡的小窗不算）。"""
    nxt = next((t0 for n, x, y, t0, t1 in TRANS if x == lv), CUT)
    return [s for s, e in event_times(lv, key) if LV[lv]["start"] - 1e-6 <= s <= nxt + 1e-6]


# ---------------------------------------------------------------- 場景（每個行程初始化一次）
_INIT = {}


@lru_cache(maxsize=None)
def grad(pal, cx=0.5, cy=0.45, seed=7):
    """和 back_more.Canvas(flat=False) 一樣的徑向漸層底（雜訊固定，不會每格跳）。"""
    P = B.BR_PAL[pal]
    b0, b1 = (np.array(hexrgb(h), np.float32) for h in P["bg"])
    yy, xx = np.mgrid[0:SH, 0:SW].astype(np.float32)
    r = np.hypot((xx / SW - cx) * 16 / 9, yy / SH - cy) / 1.05
    tt = (np.clip(r, 0, 1) ** 1.15)[..., None]
    a = b0 * (1 - tt) + b1 * tt + np.random.default_rng(seed).normal(0, 1.1, (SH, SW, 1)).astype(np.float32)
    return Image.fromarray(np.clip(a, 0, 255).astype(np.uint8), "RGB")


def init():
    if _INIT:
        return
    G.W, G.H, G.U = SW, SH, SW / FW                   # back_gif 的函式讀模組裡的 W、H、U
    G.background = lambda pal, cx=0.5, cy=0.45: grad(pal, cx, cy)
    G.dim = lambda x, y: 1.0                          # 不用把字幕底下的字調暗：字幕自己有底
    rec = []
    G.caption = lambda d, pal, title, sub, level, klass: rec.append((pal, title, sub, level, klass))
    cap = {}
    for lv in GIF_LV:
        rec.clear()
        G.LEVELS[str(lv)][0](1.0)
        cap[lv] = rec[0]
    G.caption = lambda *a, **k: None
    for lv in MORE_LV:
        f, _, pal, l_, k_, title, sub = M.PLATES[M.GIFS[str(lv)]]
        cap[lv] = (pal, title, sub, l_, k_)
    _INIT["cap"] = cap
    _INIT["vig"] = FK.vignette(SCR)
    _INIT["scrim"] = FK.bottom_scrim(SCR)          # 字幕的底：左下最濃，右下（出處那一行）也有一點
    _INIT["burn"] = FK.burn_field(SCR)


def cap(lv):
    init()
    return _INIT["cap"][lv]


def pal(lv):
    return cap(lv)[0]


def scene(lv, T):
    """level lv 在影片時刻 T 的整張場景（1600×900 PIL 圖）。"""
    init()
    t = tl(lv, T)
    if lv in GIF_LV:
        return G.LEVELS[str(lv)][0](t)
    n = M.GIFS[str(lv)]
    f, _, p, *_ = M.PLATES[n]
    cv = M.Canvas(p, SW, SH, flat=True, seed=n)
    cv.img = grad(p).copy()
    f(cv, t)
    return cv.img


def cam(lv, T):
    z, cx, cy = FK.KeyCam(LV[lv]["cam"]).at(T)
    dx = dy = 0.0
    if lv == 1:                                                         # 落地的震動
        dx, dy = FK.shake(T, bar(0), 0.06, 0.18, 101, FPS)
    if lv == 2:                                                         # 地震時鏡頭一起晃
        for a, b in event_times(2, "quake"):
            if a <= T < b + 0.5:
                dx, dy = FK.shake(T, a, 0.05, 0.35, 202, FPS)
    return FK.clamp_cam(z, cx + dx, cy + dy, FW / 2, 4)


def view(src, z, cx, cy, fill=(0, 0, 0)):
    """場景圖 src（SW×SH）在縮放 z、中心 (cx, cy)（畫面單位）下的 OW×OH 畫面。z < 1 時四周補 fill。"""
    return FK.view(src, z, cx, cy, OW, OH, US, fill)


arr = FK.arr


def shot(lv, T, src=None):
    z, cx, cy = cam(lv, T)
    return arr(view(src or scene(lv, T), z, cx, cy))


def to_screen(lv, T, x, y):
    return FK.to_screen(*cam(lv, T), x, y, SCR)


def pan_of(lv, T, x):
    return FK.pan_of(*cam(lv, T), x, SCR)


# ---------------------------------------------------------------- 轉場
L0P = G.L0


def wall_rect():
    """Level 0 走廊盡頭那面牆（字格的外緣）在場景裡的範圍：半寬、半高（中心在消失點 (0, HY)）。"""
    p = L0P
    hx = p["F"] * p["W"] / p["Z1"]
    hy = p["F"] * p["H"] / p["Z1"]
    return hx, hy


def tr_noclip(T, t0, t1):
    """Level 0 → 1：衝進走廊的消失點。盡頭那面牆變成 Level 1 的窗，越衝越快，牆撐滿畫面時正好是 Beige 進拍。"""
    hx, hy = wall_rect()
    z0 = cam(0, t0)[0]
    srcA, srcB = scene(0, T), scene(1, T)
    fill = hexrgb(B.BR_PAL[pal(1)]["bg"][0])
    return FK.portal_zoom(lambda z: view(srcA, z, 0.0, L0P["HY"]), lambda z: view(srcB, z, 0.0, 0.0, fill=fill),
                          (T - t0) / (t1 - t0), t1 - t0, SCR, hx, hy, z0, (FW / (2 * hx)) / z0, 2 * hy / 8)


def tr_descend(T, t0, t1):
    """Level 1 → 2：一層層往下沉；兩關之間隔一塊樓板，帶垂直動態模糊。"""
    slab = FK.floor_slab(SCR, hexrgb(B.BR_PAL[pal(1)]["bg"][1]), hexrgb(B.BR_PAL[pal(2)]["bg"][1]), hexrgb(B.BR_PAL[pal(1)]["c"][3]))
    return FK.slide(shot(1, T), shot(2, T), (T - t0) / (t1 - t0), t1 - t0, SCR, slab)


def tr_glitch(T, t0, t1):
    """Level 2 → 3：訊號干擾。水平條紋各自錯位、RGB 分離，條紋一條條換成下一關；每 2 格換一次亂數。"""
    return FK.glitch(shot(2, T), shot(3, T), (T - t0) / (t1 - t0), SCR, int(T * FPS) // 2 + 2300)


def tr_burn(T, t0, t1):
    """Level 3 → 4：電弧燒穿。門檻掃過一張雜訊場，燒到的地方露出下一關，邊緣是電的顏色。"""
    return FK.burn(shot(3, T), shot(4, T), (T - t0) / (t1 - t0), _INIT["burn"], hexrgb(B.BR_PAL[pal(3)]["c"][3]))


def tr_door(T, t0, t1):
    """Level 4 → 5（Beige 的第一次抽空）：閃電一亮（Level 4 這一圈的閃光正好在 t0）→ 黑 → 門縫透光 → 音樂回來時門打開，門後是 1930 年代的旅館。"""
    return FK.door(lambda T: shot(4, T), lambda T: shot(5, T), T, t0, bar(28), t1, SCR, hexrgb(B.BR_PAL[pal(5)]["c"][4]))


def tr_lightsout(T, t0, t1):
    """Level 5 → 6（第二次抽空）：吊燈斷斷續續（每次斷都配一聲燈管喀滋）→ 跳電 → 全黑一拍 → Level 6 在黑暗裡亮起那條調亮帶。"""
    return FK.lights_out(lambda T: shot(5, T), lambda T: shot(6, T), T, t0, LIGHTSOUT_OFF, bar(36), t1, SCR, LIGHTSOUT)


def tr_flood(T, t0, t1):
    """Level 6 → 7：水從畫面下方漲上來，水面以下是 Level 7（有水波折射），水面一道亮線；最後一拍整個沒入水中。"""
    return FK.flood(shot(6, T), shot(7, T), T, (T - t0) / (t1 - t0), SCR, hexrgb(B.BR_PAL[pal(7)]["c"][1]))


def ripple(img, T, amp):
    return FK.ripple(img, T, amp, SCR)


BUBBLES = None


def bubbles():
    global BUBBLES
    if BUBBLES is None:
        BUBBLES = FK.make_bubbles(SCR)
    return BUBBLES


def tr_sink(T, t0, t1):
    """Level 7 → 8：往下沉。水波越來越大、整個畫面往上漂，下一關從下方的黑暗浮出來，一串氣泡往上冒。"""
    return FK.sink(shot(7, T), shot(8, T), T, (T - t0) / (t1 - t0), t1 - t0, SCR, bubbles(), lambda px: G.font("Yo", "TW", "L", px))


def tr_iris(T, t0, t1):
    """Level 8 → 9：飛蛾繞著的那盞唯一的光撐開成一個圓，圓裡是 Level 9 的鈉燈夜色，圓周是暖光。"""
    return FK.iris(shot(8, T), shot(9, T), (T - t0) / (t1 - t0), to_screen(8, T, 0.6, 0.6), SCR, hexrgb(B.BR_PAL[pal(9)]["c"][3]))


TR_FN = {"noclip": tr_noclip, "descend": tr_descend, "glitch": tr_glitch, "burn": tr_burn, "door": tr_door,
         "lightsout": tr_lightsout, "flood": tr_flood, "sink": tr_sink, "iris": tr_iris}


# ---------------------------------------------------------------- 字（片名、字幕、片尾）
@lru_cache(maxsize=None)
def text_mask(s, series, w, px, spacing=0.0, fira=False):
    """一行字的灰階遮罩（numpy 0–1）。px、spacing 以 720p 的像素計，這裡乘上 PX。"""
    px, spacing = int(round(P(px))), P(spacing)
    f = G.fira(px) if fira else G.font(series, "TW", w, px)
    return FK.text_mask(s, f, px, spacing, P(4))


stamp = FK.stamp                                   # 把遮罩貼在 (x, y)（anchor：l 左、m 中、r 右；y 是遮罩的上緣）


def level_label(lv, T, out):
    """左下的標題＋英文副標（進場時往上滑、淡入，一條細線從左邊長出來），右上的 LEVEL / CLASS，右下的出處。"""
    p_, title, sub, level, klass = cap(lv)
    ink = hexrgb(B.BR_PAL[p_]["ink"])
    t_in = LV[lv]["start"] + (2.25 if lv == 5 else 1.5)
    t_out = t_in + 8.25
    a = smooth((T - t_in) / 0.75) * (1 - smooth((T - t_out) / 0.75))
    if a > 0:
        bgc = np.array(hexrgb(B.BR_PAL[p_]["bg"][1]), np.float32) * 0.45
        s = _INIT["scrim"] * (0.72 * a)
        out[:] = out * (1 - s) + bgc * s
        dy = P(10) * (1 - ease_out((T - t_in) / 0.9))
        stamp(out, text_mask(title, "Ki", "B", 32), P(34), OH - P(110) + dy, ink, 0.96 * a)
        a2 = smooth((T - t_in - 0.4) / 0.75) * (1 - smooth((T - t_out) / 0.75))
        stamp(out, text_mask(sub, "Yo", "R", 15), P(36), OH - P(52) + dy * 0.6, ink, 0.85 * a2)
        L = int(P(300) * ease_out((T - t_in - 0.2) / 1.2))
        if L > 0:
            y, x0, th = int(OH - P(58) + dy * 0.8), int(P(38)), max(1, int(P(1)))
            out[y:y + th, x0:x0 + L] = out[y:y + th, x0:x0 + L] * (1 - 0.5 * a) + np.array(ink, np.float32) * 0.5 * a


def corner_tags(T, out):
    """右上 BACKROOMS · LEVEL n · CLASS k：轉場時新舊交叉淡入淡出。"""
    shown = []
    for lv in LV:
        a, b = window(lv)
        if not (a <= T < b):
            continue
        al = 1.0
        for name, x, y, t0, t1 in TRANS:
            if y == lv and t0 <= T < t1:
                al = smooth((T - t0) / (t1 - t0))
            if x == lv and t0 <= T < t1:
                al = 1 - smooth((T - t0) / (t1 - t0))
        shown.append((lv, al))
    for lv, al in shown:
        p_, _, _, level, klass = cap(lv)
        ink = hexrgb(B.BR_PAL[p_]["ink"])
        stamp(out, text_mask(f"BACKROOMS  ·  LEVEL {level}  ·  CLASS {klass}", "Yo", "L", 12), OW - P(30), P(18), ink, 0.55 * al, "r")
        stamp(out, text_mask(G.SOURCE, "Yo", "L", 10), OW - P(26), OH - P(34), ink, 0.45 * al, "r")


def title_frame(T):
    out = np.zeros((OH, OW, 3), np.float32)
    on = [T_TITLE - FLUOR2_ON[0] + o for o in FLUOR2_ON]
    b = 0.0
    for o in on[:-1]:
        if T >= o:
            b = max(b, math.exp(-(T - o) / 0.06))
    if T >= on[-1]:
        b = min(1.0, 0.6 + (T - on[-1]) / 0.3) * (0.96 + 0.04 * math.sin(TAU * 6 * T))
    if T >= T_TITLE_OFF:
        b = 0.0
    if b <= 0:
        return out
    col = hexrgb("#F1E4B0")
    glow = np.array(hexrgb(B.BR_PAL["BR_LOBBY"]["c"][1]), np.float32)
    lay = np.zeros((OH, OW, 3), np.float32)
    stamp(lay, text_mask("後室", "Ki", "H", 150, spacing=40), OW / 2, P(150), col, 1.0, "m")
    stamp(lay, text_mask("THE  BACKROOMS", "", "", 30, spacing=9, fira=True), OW / 2, P(380), col, 0.95, "m")
    stamp(lay, text_mask("LEVEL 0 — 9", "Yo", "L", 18, spacing=6), OW / 2, P(452), col, 0.7, "m")
    g = np.asarray(Image.fromarray(np.clip(lay, 0, 255).astype(np.uint8)).filter(ImageFilter.GaussianBlur(P(16))), np.float32)
    return (lay + g * 0.9 * glow / 255 * 1.6) * b


CREDITS = [("後室 · Level 0 – 9", "Ki", "B", 34),
           ("設定：Backrooms Wiki 中文站（CC BY-SA）", "Yo", "L", 17),
           ("背景音樂：The Beige Corridor、Unending Hallway", "Yo", "L", 17),
           ("音效：taira-komori.net", "Yo", "L", 17),
           ("字型：GenYo / GenKi Serif、Fira Math（SIL OFL）", "Yo", "L", 17),
           ("全部只用字畫成", "Yo", "L", 15)]


def credits_frame(T):
    out = np.zeros((OH, OW, 3), np.float32)
    t0 = CUT + 1.0
    col = hexrgb("#E7DDC0")
    y = P(210)
    for k, (s, ser, w, px) in enumerate(CREDITS):
        a = smooth((T - t0 - 0.6 * k) / 0.8) * (1 - smooth((T - (TOTAL - 1.6)) / 1.0))
        stamp(out, text_mask(s, ser, w, px), OW / 2, y, col, 0.92 * a if k == 0 else 0.7 * a, "m")
        y += P(78) if k == 0 else P(44)
    return out


# ---------------------------------------------------------------- 一格畫面
def frame(i):
    init()
    T = i / FPS
    if T < LV[0]["start"]:
        out = title_frame(T)
    elif T >= CUT:
        out = credits_frame(T)
    else:
        tr = next(((n, a, b, t0, t1) for n, a, b, t0, t1 in TRANS if t0 <= T < t1), None)
        if tr:
            out = TR_FN[tr[0]](T, tr[3], tr[4])
        else:
            lv = max(l_ for l_ in LV if LV[l_]["start"] <= T)
            out = shot(lv, T)
            if lv == 0 and T < LV[0]["start"] + 0.6:                    # 燈管亮起：照 fluorescent_switch1 的兩下起音
                o1, o2 = (LV[0]["start"] - FLUOR1_ON[0] + o for o in FLUOR1_ON)
                k = 1.0 if o1 <= T < o1 + 0.08 else (0.06 if T < o2 else min(1.0, 0.75 + (T - o2) / 0.2))
                out = out * k
            for key, lvk, k in (("blackout", 1, 0.3), ("outage", 3, 0.45)):   # 斷電：整個空間暗下來（底色也是），和跳電聲同一格
                if lv == lvk and any(s0 <= T < e0 for s0, e0 in event_times(lvk, key)):
                    out = out * k
            if lv == 4:                                                 # 閃電：畫面整個亮一下（和雷聲同一格）
                for s0 in shown_events(4, "flash"):
                    if s0 <= T < s0 + 0.6:
                        out = out + (255 - out) * 0.6 * math.exp(-(T - s0) / 0.09)
            if lv == 7 and T < LV[7]["start"] + 1.5:                    # 剛沒入水裡：水波慢慢平息
                out = ripple(out, T, 7.0 * (1 - smooth((T - LV[7]["start"]) / 1.5)))
            if lv == 1 and T < bar(0) + 0.75:                           # 落地：一閃＋色散
                u = T - bar(0)
                out = out + (255 - out) * 0.5 * math.exp(-u / 0.16)
                FK.chroma_split(out, int(round(P(12) * math.exp(-u / 0.22))))
        for lv in LV:
            if LV[lv]["start"] - 0.1 <= T < LV[lv]["start"] + 11.5:
                level_label(lv, T, out)
        sc = _INIT["scrim"] * 0.35                                      # 右下出處那一行的淡底（一直都在）
        out = out * (1 - sc)
        corner_tags(T, out)
    out = out * _INIT["vig"]
    out += FK.grain(SCR, i)
    return np.clip(out, 0, 255).astype(np.uint8)


# ---------------------------------------------------------------- 算圖（分段、平行、再接起來）
def render_video(workers=10, fresh=False, step=90):
    return FK.render_chunks(frame, NFRAMES, OW, OH, FPS, BUILD, workers, step, 17 if RES == "720p" else 20, fresh,
                            initializer=set_res, initargs=(RES,))


# ---------------------------------------------------------------- 音效
SR = FK.SR
seg, fades, loop_to, filt, reverb, db, noise, env_arr, Mix = FK.seg, FK.fades, FK.loop_to, FK.filt, FK.reverb, FK.db, FK.noise, FK.env_arr, FK.Mix


@lru_cache(maxsize=None)
def load(name):
    """音效（類別/檔名）或音樂（beige、hall）→ 48 kHz 立體聲 float32。"""
    return FK.load_audio(MUSIC[name] if name in MUSIC else SFX / (name.replace("/", "\\") + ".mp3"), SR)


def onset_grains(name, onsets, pre=0.02, post=0.3):
    return FK.onset_grains(load(name), onsets, pre, post)


def spark_events():
    """Level 3（back_more.l3_circuit）的火花：照同一串亂數重算 14 個火花的位置、頻率、相位 → 每次閃到最亮的影片時刻。"""
    r = np.random.default_rng(14)
    for g, X0, Y0, Mm, loops, adj, col, arr_ in M.circuits():
        inside = np.argwhere(Mm)
        r.choice(len(inside), size=min(len(inside), 26), replace=False)
    sparks = [(r.uniform(-6.5, 6.5), r.uniform(-2.2, 3.6), int(r.integers(1, 4)), r.uniform()) for _ in range(14)]
    a, b = window(3)
    out = []
    d = LV[3]
    for x, y, f, ph in sparks:
        k0 = math.floor(((a - d["start"]) / PERIOD + d["phase"]) * f + ph - 0.25) - 1
        for k in range(k0, k0 + 200):
            tt = (k + 0.25 - ph) / f                                      # 這一圈的 t（未取餘數）
            T = d["start"] + (tt - d["phase"]) * PERIOD
            if T > b:
                break
            if T >= a and not any(s <= T < e for s, e in event_times(3, "outage")):
                out.append((round(T, 4), x))
    return sorted(out)


def word_events():
    """Level 6 的幻聽：26 個詞各自 sin² 起伏，最亮的時刻配上那種聲音。只留彼此間隔 ≥ 0.55 秒的。"""
    rng = np.random.default_rng(66)
    words = []
    for _ in range(26):
        x, y, ph = rng.uniform(-6.8, 6.8), rng.uniform(0.4, 3.5), rng.uniform()
        words.append((x, ["鳥鳴", "沙沙", "有人", "啾啾", "腳步"][int(rng.integers(5))], ph))
    a, b = window(6)
    d = LV[6]
    ev = []
    for x, w, ph in words:
        for k in range(-2, 8):
            tt = k + 0.25 - ph
            T = d["start"] + (tt - d["phase"]) * PERIOD
            if max(a, d["start"] + 1.0) <= T < b - 1.0:
                ev.append((T, x, w))
    ev.sort()
    keep = []
    for e in ev:
        if not keep or e[0] - keep[-1][0] >= 0.55:
            keep.append(e)
    return keep


def moth_paths(n=5):
    """Level 8 的飛蛾：照 l8_moths 的亂數，取軌道最大的 n 隻（飛過整個畫面，左右聲道跟著牠走）。"""
    r = np.random.default_rng(18)
    ms = [(r.uniform(0.8, 4.6), int(r.choice([1, 1, 2, -1])), r.uniform(0, TAU), r.uniform()) for _ in range(48)]
    return sorted(ms, key=lambda m: -m[0])[:n]


def build_mix():
    mx = Mix(TOTAL)
    A = mx.add
    # ---- 背景音樂（小聲）
    beige = load("beige")
    env = np.ones(len(beige), np.float32)
    i0, i1 = int((bar(44) - BEIGE_AT) * SR), int((bar(44) - BEIGE_AT + 2.5) * SR)
    env[i0:i1] = np.linspace(1, 0, i1 - i0)
    env[i1:] = 0
    A(beige, BEIGE_AT, -13.0, bus="bgm", env=env, note="The Beige Corridor")
    hall = seg(load("hall"), 0, CUT - HALL_AT)
    A(fades(hall, 0.002, 0.01), HALL_AT, -13.0, bus="bgm", note="Unending Hallway")

    # ---- 片名：嗡嗡聲 → 燈管亮 → 喀一聲熄滅
    hum = loop_to(load("sample_noise/electrical_noise1"), CUT)
    e = env_arr(bar(0) - 0.03, lambda tt: np.interp(tt, [0, 2.5, T_TITLE_OFF, T_TITLE_OFF + 0.02, LV[0]["start"], LV[0]["start"] + 0.3, bar(-1), bar(0) - 0.2, bar(0) - 0.03],
                                                    [0, 0.35, 0.35, 0.12, 0.12, 1.0, 1.0, 1.6, 0.0]))
    A(hum[:len(e)], 0.03, -24, env=e, note="hum bed")
    A(load("electric01/fluorescent_switch2"), T_TITLE - FLUOR2_ON[0], -5, note="title flicker on")
    A(fades(seg(load("electric01/switch1"), 0.02)), T_TITLE_OFF - 0.04, -8, note="title off")

    # ---- Level 0：燈管亮起、腳步踩在每一拍、某幾排燈閃
    A(load("electric01/fluorescent_switch1"), LV[0]["start"] - FLUOR1_ON[0], -3, note="L0 lights on")
    steps = onset_grains("human01/walking_on_floor2", [0.38, 0.78, 1.18, 1.56, 1.96, 2.36, 2.74], 0.03, 0.33)
    steps = [filt(s, hi=2800) for s in steps]
    k = 0
    T = LV[0]["start"] + BEAT
    while T < bar(-1) - 0.1:
        A(steps[k % len(steps)], T - 0.03, -15, pan=0.08 if k % 2 else -0.08)
        k += 1
        T += BEAT
    buzz = fades(seg(load("electric01/fluorescent_switch3"), 0.42, 0.95), 0.003, 0.08)
    for s in shown_events(0, "flick"):
        if True:
            A(buzz, s - 0.06, -10, note="L0 lamp flicker")
    # noclip：反向的躍遷聲當作吸入、時光機聲漸強，進拍那一下低頻一震
    warp = load("magic01/warp1")[::-1].copy()
    A(fades(warp, 0.3, 0.01), bar(0) - len(warp) / SR, -6, note="noclip riser")
    tm = fades(seg(load("sf01/time_machine1"), 2.0, 5.0), 0.8, 0.02)
    A(tm, bar(-1), -12, env=np.linspace(0.3, 1.0, len(tm)).astype(np.float32), note="noclip whoosh")
    A(load("sf01/deep_bass_vib"), bar(0) - 0.06, -10, note="landing hit")

    # ---- Level 1：通風、滴水、燈管嗡嗡（斷電時跟著斷）
    t_a, t_b = bar(0), bar(7)
    dur = t_b - t_a + 1
    A(fades(loop_to(load("environment02/ventilator"), dur), 0.5, 1.5), t_a, -28, note="L1 ventilator")
    A(fades(loop_to(load("daily01/waterdrops"), dur), 0.5, 1.5), t_a, -20, note="L1 drips")
    hum1 = fades(loop_to(load("sample_noise/electrical_noise3"), dur), 0.3, 1.5)
    tt = np.arange(len(hum1)) / SR + t_a
    e1 = np.ones(len(hum1), np.float32)
    for s, e_ in event_times(1, "blackout"):
        e1[(tt >= s) & (tt < e_)] = 0.03
        A(load("electric01/cutting_a_breaker"), s - 0.06, -6, note="L1 blackout")
        A(load("electric01/fluorescent_switch1"), e_ - FLUOR1_ON[0], -9, note="L1 lights back")
    A(hum1, t_a, -24, env=e1, note="L1 hum")
    t0, t1 = TRANS[1][3], TRANS[1][4]
    ev = fades(seg(load("environment01/elevator_down1"), 1.0, 1.0 + (t1 - t0) + 0.6), 0.4, 0.6)
    A(ev, t0, -14, note="descend elevator")
    wn = filt(noise(t1 - t0, 12), 180, 1600)
    vel = env_arr(t1 - t0, lambda u: 30 * (u / (t1 - t0)) ** 2 * (1 - u / (t1 - t0)) ** 2 / 1.875)   # 下沉的速度（smoothstep 的導數）
    A(wn, t0, -16, env=vel, note="descend whoosh")

    # ---- Level 2：鍋爐房、漏氣、冷風；地震時隆隆＋管子哐啷（鏡頭同時晃）
    t_a, t_b = bar(7), bar(14)
    dur = t_b - t_a + 1
    A(fades(loop_to(load("transfer01/boiler_room"), dur + 2), 1.5, 1.0), t_a - 1.5, -16, note="L2 boiler")
    A(fades(seg(load("horror02/air_leaking1"), 0, 8.0), 1.0, 2.0), t_a + 2.25, -28, pan=-0.5, note="L2 air leak")
    A(fades(loop_to(load("nature01/wind_at_night1"), dur), 2.0, 1.0), t_a, -27, note="L2 cold wind")
    for s, e_ in event_times(2, "quake"):
        A(fades(seg(load("horror02/begining_of_earthquake"), 0.05, 1.7), 0.01, 0.7), s - 0.05, -6, note="L2 quake")
        A(fades(seg(load("daily01/knocking_an_iron_door3"), 0.05, 1.3), 0.005, 0.3), s + 0.02, -15, pan=0.3, note="L2 pipes rattle")
    t0, t1 = TRANS[2][3], TRANS[2][4]
    tv = fades(seg(load("sample_noise/tv_noise1"), 0.5, 0.5 + (t1 - t0)), 0.01, 0.05)
    fr = np.arange(int((t1 - t0) * FPS) + 1)                             # 和畫面同一串亂數：每 2 格一次，條紋越亂聲音越大
    gf = np.array([glitch_env(j / FPS / (t1 - t0)) * (0.55 + 0.45 * np.random.default_rng(int(round(t0 * FPS + j)) // 2 + 2300).random()) for j in fr])
    gl = np.repeat(gf, SR // FPS)[:int((t1 - t0) * SR)].astype(np.float32)
    A(tv, t0, -12, env=gl, note="glitch noise")
    A(fades(seg(load("sf01/electric_shock3"), 0.35, 1.0), 0.003, 0.2), t0 + 0.75, -10, note="glitch zap")

    # ---- Level 3：電流的嗡聲（停電時斷）、火花的劈啪（每一顆閃到最亮時一聲、左右照位置）
    t_a, t_b = bar(14), bar(21)
    dur = t_b - t_a + 1
    h3 = fades(loop_to(load("sample_noise/electrical_noise4"), dur + 1.5), 1.2, 1.0)
    tt = np.arange(len(h3)) / SR + t_a - 1.5
    e3 = np.ones(len(h3), np.float32)
    for s, e_ in event_times(3, "outage"):
        e3[(tt >= s) & (tt < e_)] = 0.02
        A(load("electric01/cutting_a_breaker"), s - 0.06, -7, note="L3 outage")
        A(fades(seg(load("electric01/switch1"), 0.02)), e_ - 0.04, -10, note="L3 power back")
    A(h3, t_a - 1.5, -17, env=e3, note="L3 current hum")
    A(fades(loop_to(load("sample_noise/electrical_noise2"), dur), 1.0, 1.0), t_a, -27, pan=0.4, note="L3 transformer")
    chain = load("sf01/electric_chain")
    grains = [fades(seg(chain, 0.03, 0.28), 0.002, 0.08), fades(seg(chain, 0.57, 0.82), 0.002, 0.08)]
    rng = np.random.default_rng(303)
    for T, x in spark_events():
        if T < t_b:
            A(grains[int(rng.integers(2))], T - 0.03, -18 + rng.uniform(-3, 2), pan=pan_of(3, T, x))
    t0, t1 = TRANS[3][3], TRANS[3][4]
    zz = fades(seg(load("sf01/electric_shock3"), 0.3, 0.3 + (t1 - t0)), 0.2, 0.15)
    A(zz, t0, -11, env=env_arr(t1 - t0, lambda u: np.sin(np.pi * u / (t1 - t0)) ** 0.7), note="burn sizzle")
    A(load("sf01/electric_chain"), t1 - 0.5, -12, note="burn crack")

    # ---- Level 4：雨、冷氣；閃電那一格雷聲炸開（第二次的雷在 Beige 抽空裡滾下去）
    t_a, t_b = TRANS[3][3], TRANS[4][3]
    rain = fades(seg(load("environment01/rain_at_building2"), 10, 10 + (t_b - t_a) + 1.3), 1.8, 1.2)
    A(rain, t_a, -17, note="L4 rain")
    A(fades(loop_to(load("sample_noise/air_conditioner1"), t_b - t_a), 1.5, 1.0), t_a, -32, note="L4 aircon")
    fl = event_times(4, "flash")
    A(fades(seg(load("nature01/lightning2"), 1.6, 9.0), 0.01, 2.5), fl[0][0] - 0.14, -4, note="L4 thunder 1")
    A(fades(seg(load("nature01/thunder1"), 1.85, 6.0), 0.01, 1.6), fl[1][0] - 0.11, -3, note="L4 thunder 2 (in the break)")
    A(fades(seg(load("electric01/click"), 0.04)), bar(28) - 0.5 - 0.1, -6, note="door latch")
    A(load("openclose01/room_door_O"), bar(28) - 0.08, -9, note="door opens")

    # ---- Level 5：旅館：老鐘踩在每一拍、吊燈每亮一次叮一聲；5→6 吊燈斷續、跳電
    t_a, t_b = bar(28), bar(36)
    A(fades(loop_to(load("sample_noise/frige_noise1"), t_b - t_a), 1.0, 0.3), t_a, -21, note="L5 room tone")
    A(fades(loop_to(load("horror01/dark_atmosphere"), t_b - t_a), 2.0, 0.4), t_a, -15, note="L5 atmosphere")
    tick = onset_grains("electric01/clock2", [0.06, 1.02], 0.01, 0.22)
    T, k = t_a + BEAT, 0
    while T < TRANS[5][3]:
        A(tick[k % 2], T - 0.01, -10, pan=-0.35)
        T += BEAT
        k += 1
    ice = [load("nature01/small_ice1"), load("nature01/small_ice2")]
    T, k = t_a + (1 / 12 - LV[5]["phase"]) * PERIOD % 2.0, 0
    while T < TRANS[5][3]:
        if T > t_a + 0.3:
            A(ice[k % 2], T - 0.1, -15 + 2 * math.sin(k), pan=pan_of(5, T, 0.0))
        T += 2.0
        k += 1
    A(load("horror01/suspicion2"), bar(32) - 0.06, -22, note="L5 the eyes")
    t0 = TRANS[5][3]
    zap = fades(seg(load("electric01/fluorescent_switch1"), 0.10, 0.34), 0.002, 0.05)
    for a, d in LIGHTSOUT:
        A(zap, t0 + a - 0.02, -8, note="L5 flicker")
    A(load("electric01/cutting_a_breaker"), t0 + LIGHTSOUT_OFF - 0.06, -4, note="L5 breaker")

    # ---- Level 6：黑暗。調亮帶掃過＝一陣跟著它從左到右的風聲；方尖碑每換字一聲輕響；幻聽的詞＝那種聲音，從那個方向傳來
    t_a, t_b = bar(36), bar(44)
    A(fades(loop_to(load("nature01/wind_at_night2"), t_b - t_a + 3), 1.0, 3.0), t_a, -15, note="L6 wind")
    d = LV[6]
    for n in range(4):
        T0 = t_a + n * PERIOD
        nz = filt(noise(PERIOD, 60 + n), 250, 2400)
        tt = np.arange(len(nz)) / SR
        u = tt / PERIOD + d["phase"]
        xb = -9.8 + 17.6 * (u % 1) + 1.2
        pan = np.array([pan_of(6, T0 + v, x) for v, x in zip(tt[::480], xb[::480])])
        pan = np.repeat(pan, 480)[:len(nz)]
        en = np.exp(-((xb - 0.0) / 6.0) ** 2).astype(np.float32) * np.clip(tt / 0.3, 0, 1) * np.clip((PERIOD - tt) / 0.3, 0, 1)
        A(nz, T0, -9, pan=pan, env=en.astype(np.float32), note="L6 sweep" if n == 0 else "")
    click = load("electric01/click")
    T = t_a + 0.6
    while T < t_b - 0.5:
        A(click, T - 0.14, -10, pan=pan_of(6, T, 0.9))
        T += 0.1 * PERIOD
    src = {"鳥鳴": ("animals01/warbler1", 0.95, 1.7), "啾啾": ("animals01/sparrows", 0.28, 1.25), "沙沙": ("human01/walking_on_leaves1", 0.9, 1.95),
           "有人": ("horror01/ghost_sigh", 0.85, 2.6), "腳步": ("horror01/footsteps_of the_past", 2.4, 3.2)}
    for T, x, w in word_events():
        nm, a, b = src[w]
        g = reverb(filt(fades(seg(load(nm), a, b), 0.05, 0.25), 200, 3500), 1.4, 0.55, seed=len(w))
        A(g, T - 0.35, -12, pan=pan_of(6, T, x))

    # ---- 6→7 淹水：水聲漲上來、沒入水中
    t0, t1 = TRANS[6][3], TRANS[6][4]
    rr = fades(seg(load("nature01/river_rising"), 10.0, 10.0 + (t1 - t0) + 0.3), 0.6, 0.3)
    A(rr, t0, -14, env=np.linspace(0.2, 1.0, len(rr)).astype(np.float32), note="flood rising")
    A(load("nature01/diving1"), t1 - 0.08, -6, note="plunge")

    # ---- Level 7：倒掛的海（悶住的浪）、往上流的水牆（右邊）、遠方的船；每一圈（兩小節）的開頭一道低頻
    t_a, t_b = bar(44), bar(51)
    dur = t_b - t_a + 1
    A(fades(filt(loop_to(seg(load("nature01/ocean_wave1"), 5), dur), hi=900), 1.5, 1.2), t_a, -12, note="L7 muffled sea")
    A(fades(loop_to(load("nature01/waterfall1"), dur), 1.5, 1.2), t_a, -27, pan=pan_of(7, t_a + 8, 4.0), note="L7 water wall")
    A(fades(filt(loop_to(load("transfer01/boat_engine"), dur), hi=500), 2.0, 2.0), t_a, -30, pan=0.8, note="L7 distant ship")
    for n in range(1, 4):
        A(fades(filt(load("sf01/deep_bass_vib"), hi=220), 0.01, 2.0), t_a + n * PERIOD - 0.06, -14, note="L7 deep pulse" if n == 1 else "")
    t0, t1 = TRANS[7][3], TRANS[7][4]
    A(load("magic01/bubble_attack1"), t0 + 0.45, -12, note="sink bubbles")
    A(load("magic01/bubble_attack2"), t0 + 1.25, -14)
    A(fades(filt(load("sf01/deep_bass_vib"), hi=180), 0.01, 2.5), t1 - 0.06, -12)

    # ---- Level 8：洞穴（滴水、回聲）、那盞光的嗡聲、飛蛾的翅膀（大軌道的 5 隻，聲道跟著牠繞）
    t_a, t_b = bar(51), bar(58)
    dur = t_b - t_a + 1
    A(fades(seg(load("nature01/limestone_cave1"), 3, 3 + dur), 1.5, 1.2), t_a, -11, note="L8 cave")
    A(fades(filt(loop_to(load("sample_noise/electrical_noise1"), dur), hi=900), 1.5, 1.0), t_a, -34, note="L8 light hum")
    d = LV[8]
    for j, (R0, om, ph, ps) in enumerate(moth_paths()):
        T0 = TRANS[7][3]
        L = t_b + 0.5 - T0
        nz = filt(noise(L, 80 + j), 300, 1800)
        tt = np.arange(len(nz)) / SR
        u = (T0 + tt - d["start"]) / PERIOD + d["phase"]
        th = ph + TAU * om * u
        rr = R0 * (1 + 0.12 * np.sin(TAU * (2 * u + ps)))
        x = 0.6 + 1.3 * rr * np.cos(th)
        step = 480
        pan = np.repeat(np.array([pan_of(8, T0 + a, b) for a, b in zip(tt[::step], x[::step])]), step)[:len(nz)]
        wing = (0.5 + 0.5 * np.sin(TAU * (19 + 3 * j) * tt)) ** 3
        near = 0.55 + 0.45 * np.sin(th)
        A(fades(nz, 1.0, 0.5), T0, -26 + 1.5 * (R0 - 3), pan=pan, env=(wing * near).astype(np.float32), note="L8 moth wings" if j == 0 else "")
    t0, t1 = TRANS[8][3], TRANS[8][4]
    vl = load("magic01/voice_of_light")
    A(fades(vl[::-1].copy(), 0.4, 0.01), t1 - len(vl) / SR, -10, note="iris swell")
    A(vl, t1 - 0.12, -12)

    # ---- Level 9：蟲鳴、夜風、鈉燈的嗡聲；第三盞路燈閃時（右邊）喀滋；遠處的狗
    t_a, t_b = bar(58), CUT
    dur = t_b - TRANS[8][3]
    A(fades(seg(load("nature01/autumn_insects1"), 4, 4 + dur), 2.0, 0.005), TRANS[8][3], -11, note="L9 insects")
    A(fades(loop_to(load("nature01/wind_at_night1"), dur), 2.0, 0.005), TRANS[8][3], -22, note="L9 wind")
    A(fades(loop_to(load("sample_noise/electrical_noise1"), dur), 2.0, 0.005), TRANS[8][3], -29, note="L9 sodium hum")
    for s in shown_events(9, "lamp"):
        A(zap, s - 0.02, -11, pan=pan_of(9, s, 3.7), note="L9 lamp flicker")
    A(fades(filt(seg(load("horror01/barking_dog_in_dream"), 8.1, 10.3), hi=2500), 0.05, 0.6), bar(60) + 1.5, -24, pan=-0.6, note="L9 dog")

    # ---- 斷電：一切停在 Hallway 的最後一拍，只剩耳鳴
    mx.hard_cut(CUT)
    tin = fades(seg(load("horror01/tinnitus1"), 0, 6.8), 1.2, 3.5)
    A(tin, CUT + 0.15, -27, note="tinnitus")
    return mx


def master(mx, out_wav):
    I, g = FK.master(mx.total(TOTAL), out_wav, SR, -16.0, -1.0, BUILD / "_pre.wav")
    print(f"loudness before {I:.1f} LUFS → gain {20 * math.log10(g):+.1f} dB → {out_wav}")
    return I, g


def section_levels(mx):
    """每一段裡背景音樂與音效的平均音量（dBFS），調配比用。"""
    rows = []
    marks = [(0, LV[0]["start"], "title")] + [(LV[lv]["start"], (LV[lv + 1]["start"] if lv < 9 else CUT), f"L{lv}") for lv in LV]
    for a, b, nm in marks:
        rows.append((nm, round(mx.level_db("bgm", a, b), 1), round(mx.level_db("sfx", a, b), 1)))
    return rows


def make_audio():
    BUILD.mkdir(parents=True, exist_ok=True)
    mx = build_mix()
    for nm, bg, sf in section_levels(mx):
        print(f"  {nm:6s} music {bg:6.1f} dBFS   sfx {sf:6.1f} dBFS")
    (BUILD / "cues.json").write_text(json.dumps(mx.log, ensure_ascii=False, indent=0), encoding="utf-8")
    master(mx, BUILD / "mix.wav")
    return BUILD / "mix.wav"


def mux(stem="Backrooms_L00-09"):
    """畫面用目前解析度的 silent.mp4；聲音一律用 720p 那次混好的 _build/mix.wav（和解析度無關）。"""
    out = FK.mux(BUILD / "silent.mp4", VIDEO / "_build" / "mix.wav", FK.next_version(VIDEO, stem))
    print("video:", out, f"{out.stat().st_size / 1e6:.1f} MB")
    return out


# ---------------------------------------------------------------- 檢查
def _file_onsets(name):
    return FK.file_onsets(load(name), SR)


def check():
    on_frame = lambda t: abs(t * FPS - round(t * FPS)) < 1e-6           # noqa: E731
    for k in range(-8, 65):
        assert on_frame(bar(k)), k                                       # 每一條小節線都落在整數格上
    assert abs(HALL_AT + HALL_LEN - CUT) < 0.005                         # Hallway 的最後一拍＝斷電
    for lv in LV:
        assert LV[lv]["start"] in [bar(k) for k in range(-8, 65)], lv    # 每一關都從小節線開始
    for name, a, b, t0, t1 in TRANS:
        assert b == a + 1 and t0 < t1 and on_frame(t0) and on_frame(t1), name
        assert abs(((t1 - D0) / BEAT) - round((t1 - D0) / BEAT)) < 1e-6, name   # 轉場結束在拍點上
    # 事件落在拍點上（音效照同一張表放，所以畫面一閃就有聲音）
    on_beat = lambda t: abs((t - D0) / BEAT - round((t - D0) / BEAT)) < 1e-6   # noqa: E731
    exp = {(1, "blackout"): [bar(3), bar(5)], (2, "quake"): [bar(9), bar(13)], (3, "outage"): [bar(15), bar(17), bar(19)],
           (4, "flash"): [bar(23) + 1.5, bar(28) - 1.5], (9, "lamp"): [bar(59), bar(59) + 0.6, bar(61), bar(61) + 0.6, bar(63), bar(63) + 0.6]}
    for (lv, key), want in exp.items():
        got = shown_events(lv, key)
        assert all(abs(g - w) < 1 / FPS + 1e-6 for g, w in zip(got, want)) and len(got) == len(want), (lv, key, got, want)
        assert all(on_beat(w) or lv == 9 for w in want)
    assert abs(event_times(4, "flash")[1][0] - TRANS[4][3]) < 1e-6                   # 抽空的那一道閃電＝轉場的起點
    fl0 = shown_events(0, "flick")
    assert all(on_beat(s) for s in fl0), fl0
    # 火花：重算的位置與相位和 l3_circuit 畫出來的亮度一致（亮度在算出的時刻是最大值 1）
    sp = spark_events()
    assert len(sp) > 60
    # 音效檔裡的起音（有音效庫才量）
    if SFX.exists():
        for nm, want in (("electric01/fluorescent_switch1", FLUOR1_ON), ("electric01/fluorescent_switch2", FLUOR2_ON)):
            got = _file_onsets(nm)
            assert len(got) == len(want) and all(abs(g - w) < 0.03 for g, w in zip(got, want)), (nm, got)
    return "ok"


def sheet():
    init()
    STILLS.mkdir(parents=True, exist_ok=True)
    ts = [4.7, 9.5, 15.0, 22.3, 23.6, 24.2, 30.0, 33.3, 43.9, 50.0, 51.2, 65.2, 72.0, 85.9, 92.0, 94.65, 106.62, 107.9, 108.7, 115.0,
          130.65, 133.0, 140.0, 154.6, 155.7, 160.0, 175.9, 185.0, 197.0, 205.0, 213.15, 219.5]
    ims = [Image.fromarray(frame(int(round(t * FPS)))) for t in ts]
    cols, w = 4, 480
    h = w * 9 // 16
    S = Image.new("RGB", (cols * (w + 8) + 8, ((len(ims) + cols - 1) // cols) * (h + 26) + 8), (18, 18, 18))
    d = ImageDraw.Draw(S)
    for k, (t, im) in enumerate(zip(ts, ims)):
        x, y = 8 + (k % cols) * (w + 8), 8 + (k // cols) * (h + 26)
        S.paste(im.resize((w, h), Image.LANCZOS), (x, y))
        d.text((x + 4, y + h + 4), f"{t:.2f} s", fill=(220, 220, 220), font=G.font("Yo", "TW", "L", 14))
    S.save(STILLS / "sheet.png")
    print(STILLS / "sheet.png")


if __name__ == "__main__":
    args = sys.argv[1:]
    if "--4k" in args:
        args.remove("--4k")
        set_res("4k")
    if not args or args == ["--check"]:
        print("back_film check", check() if FF.fonts_installed() else "ok (fonts not installed, skipped)")
    elif args[0] == "still":
        STILLS.mkdir(parents=True, exist_ok=True)
        for t in args[1:]:
            i = int(round(float(t) * FPS))
            Image.fromarray(frame(i)).save(STILLS / f"f{i:05d}.png")
            print(STILLS / f"f{i:05d}.png")
    elif args[0] == "sheet":
        sheet()
    elif args[0] == "video":
        render_video(int(args[1]) if len(args) > 1 and args[1].isdigit() else 10, fresh="--fresh" in args)
    elif args[0] == "audio":
        make_audio()
    elif args[0] == "mux":
        mux(*args[1:2])
    elif args[0] == "all":
        render_video()
        make_audio()
        mux()
