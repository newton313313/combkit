"""
球形兔子（荷蘭兔花色），給 ManimGL 用的假 3D。做法和 combkit/draw/manta.py 一樣：

  1. 每個部位是一顆橢球（經緯網格）：身體、頭、兩隻耳朵、兩隻前腳、兩顆眼睛（含反光點）、鼻子；
     嘴是畫在頭表面上的線。
  2. 花紋是「球面方向 → 顏色」的函數：身體前半白、側邊和背上灰；頭的中間一條白鼻樑、
     兩眼周圍灰色眼罩、下巴白。顏色只和方向有關，所以只在建構時算一次。
  3. 每格：部位的局部座標 →（頭的轉動）→ 身體座標 →（呼吸、蹲下、跳、轉身）→ 世界 → 相機 → 透視。
     藏在別的部位裡面的面不畫（例如頭埋進身體的那一半），其餘背面剔除、依深度由遠到近畫。
  4. 地板倒影：把世界座標的 y 翻成 −y 再畫一次，顏色往地板色混（越往下越淡）。

座標：地板 y = 0、兔子面向 +z（朝相機）、右 +x、上 +y。身體半徑約 1。

用法：
    from combkit.draw.bunny import Bunny, Room
    room = Room()                         # 牆、踢腳板、地板（跟著相機的 pitch 算地平線）
    B = Bunny(size=1.7, room=room)        # 自帶 updater：呼吸、鼻子抽動
    self.add(room, B)
    self.play(B.blink.animate.set_value(1), rate_func=there_and_back, run_time=0.25)

可動的 ValueTracker：yaw（整隻轉身）、head_yaw、head_pitch、blink（1 閉眼）、ears（耳朵抬起，弧度）、
squash（0…1 蹲扁）、hop（離地高度）、breath（呼吸幅度倍數）、twitch（鼻子抽動幅度倍數）、
cam_yaw、cam_pitch（相機）、cx、cy（畫面上的對準點）。
"""
import numpy as np
from manimlib import FRAME_HEIGHT, FRAME_WIDTH, Group, VGroup, VMobject, ValueTracker

from combkit.draw.manta import _hex, _rgb, _sstep, rot_x, rot_y

TAU = 2 * np.pi

BUNNY_COLORS = {
    "white": "#F3F1EE",
    "grey": "#8E8681",       # 身體的灰褐
    "mask": "#8B8886",       # 眼罩
    "ear": "#7D7572",
    "batear": "#7D7572",     # 蝙蝠耳朵：外側和邊緣（和兔耳同一個灰）
    "membrane": "#D7B6B1",   # 蝙蝠耳朵：內側的膜（淡粉灰，和鼻子同一個色系）
    "rib": "#A68C88",        # 蝙蝠耳朵：膜上的橫紋
    "eye": "#120E0D",
    "nose": "#E7B3B6",
    "mouth": "#9A817E",
    "wall": "#D8D3CB",
    "skirting": "#6F5B48",
    "floor": "#B5B2AE",
}


# ----------------------------------------------------------------------------- 花紋
def body_pattern(d, C):
    """身體：胸前白，從正面看兩側一圈灰、頭後面那一圈也灰。d：(N, 3) 單位方向。"""
    grey = body_field(d) > 0
    return np.where(grey[:, None], C["grey"], C["white"])


def body_field(d):
    """身體花紋的有號場：> 0 灰、< 0 白（白色區：|x| < 0.56、z > 0.07、y < 0.58）。"""
    return np.maximum.reduce([np.abs(d[:, 0]) - 0.56, 0.07 - d[:, 2], d[:, 1] - 0.58])


def head_field(d):
    """頭花紋的有號場：> 0 灰（眼罩、後腦）、< 0 白（鼻樑上窄下寬、下巴）。"""
    ax, y, z = np.abs(d[:, 0]), d[:, 1], d[:, 2]
    w = 0.13 + 0.24 * _sstep(0.45, -0.12, y) + 1.2 * _sstep(-0.22, -0.5, y)
    return np.maximum(ax - (w + 0.03), np.minimum(-z, y + 0.45))


def head_pattern(d, C):
    """頭：白鼻樑（上窄下寬）、兩眼周圍灰色眼罩、下巴白、後腦灰。"""
    grey = head_field(d) > 0
    return np.where(grey[:, None], C["mask"], C["white"])


def _solid(col):
    return lambda d, C: np.repeat(C[col][None, :], len(d), axis=0)


# ----------------------------------------------------------------------------- 部位
HEAD_C = np.array([0.0, 1.30, 0.50])          # 頭在身體座標的中心
HEAD_R = np.array([0.57, 0.51, 0.53])
EYE_DIR = np.array([0.53, 0.27, 0.80])
NOSE_DIR = np.array([0.0, -0.20, 0.98])


def _on_head(dirn, lift=1.0):
    d = np.asarray(dirn, float)
    d = d / np.linalg.norm(d)
    return HEAD_R * d * lift


# ----------------------------------------------------------------------------- 蝙蝠耳朵
# 一片很薄的封閉殼。網格仍用單位球的經緯網格 D：u = (y+1)/2 是由耳根（0）到耳尖（1），
# 繞一圈的角 φ：φ = 0 是內側（朝前）、|sin φ| = 1 是耳朵邊緣、φ = π 是外側（朝後）。
BAT_BASE = np.array([0.42, 0.88, -0.10])      # 耳根在頭上的方向（右耳；左耳 x 取負）
BAT_H, BAT_W = 0.92, 0.44                      # 高度、半寬的尺度（頭的半徑約 0.55）
BAT_RIBS = (0.24, 0.34, 0.44, 0.54, 0.64, 0.74)  # 膜上橫紋的高度 u
TRAGUS = dict(H=0.30, W=0.075, up=0.02, fwd=0.075, side=-0.05)   # 耳屏：耳孔前面那片小尖葉


def _bat_ring(D):
    x, y, z = D[..., 0], D[..., 1], D[..., 2]
    r = np.sqrt(x * x + z * z) + 1e-12
    return (y + 1) / 2, x / r, z / r


def bat_width(u, W=BAT_W):
    """耳朵的半寬：耳根寬、圓圓的，往上收成尖的耳尖；耳根最底下收攏（埋在頭裡）。"""
    u = np.clip(u, 0, 1)
    return W * (1 - u) ** 0.75 * np.sqrt(0.55 + 1.2 * u) * np.sqrt(np.clip(u / 0.08, 0, 1))


def bat_field(D):
    """蝙蝠耳朵花紋的有號場：> 0 灰（外側、邊緣、耳尖）、< 0 膜（內側，越往上越窄）。"""
    u, s, c = _bat_ring(D)
    return np.maximum.reduce([np.abs(s) - (0.80 - 0.18 * u), -c, u - 0.90])


def bat_pattern(d, C):
    return np.where((bat_field(d) > 0)[:, None], C["batear"], C["membrane"])


def bat_frame(side, lift=0.0, swivel=0.0):
    """耳朵的座標架（頭的局部座標）：耳根點 base、往外的寬度軸 e1、往上的軸 up、內側朝向 e3。
    lift（ears 追蹤器）讓耳朵豎直、朝前；swivel 讓耳朵左右轉（蝙蝠的耳朵會各自轉）。"""
    splay = 0.42 - 0.35 * lift                  # 往外張的角度
    back = 0.12 - 0.25 * lift                   # 往後躺的角度
    yaw = 0.30 - 0.45 * lift + swivel           # 耳朵開口朝外偏的角度
    base = _on_head(BAT_BASE * [side, 1, 1], 0.90)
    up = np.array([side * np.sin(splay), np.cos(splay) * np.cos(back), -np.cos(splay) * np.sin(back)])
    fwd = np.array([side * np.sin(yaw), 0.0, np.cos(yaw)])
    e1 = np.cross(up, fwd)
    e1 = e1 / np.linalg.norm(e1) * (1 if np.cross(up, fwd)[0] * side > 0 else -1)
    e3 = np.cross(e1, up)
    e3 = e3 / np.linalg.norm(e3)
    if e3 @ fwd < 0:
        e3 = -e3
    return base, e1, up, e3


def bat_ear_points(D, frame, tragus=False):
    """單位球網格點 D → 耳朵表面（頭的局部座標）。外側的邊比內側寬、耳根外側有一個缺口（對耳屏），
    內側沿邊緣往前捲成凹的（cup），耳尖往外、往後彎一點。tragus=True：耳孔前面的小耳屏。"""
    base, e1, up, e3 = frame
    u, s, c = _bat_ring(D)
    if tragus:
        T = TRAGUS
        base = base + T["up"] * up + T["fwd"] * e3 + T["side"] * e1
        w = bat_width(u, T["W"])
        th = 0.004 + 0.012 * (1 - u)
        X = w * s - 0.03 * u * u
        Y = -0.04 + T["H"] * u
        Z = th * c + 0.02 * s * s + 0.04 * u
        return base + X[..., None] * e1 + Y[..., None] * up + Z[..., None] * e3
    notch = 1 - 0.22 * np.exp(-((u - 0.16) / 0.05) ** 2)          # 外側邊緣靠耳根的小缺口
    w = bat_width(u) * np.where(s > 0, 1.18 * notch, 0.80)
    th = 0.006 + 0.026 * (1 - 0.5 * u) * np.sqrt(np.clip(u / 0.08, 0, 1)) * (1 - u) ** 0.3
    X = w * s + 0.12 * u ** 2.5
    Y = -0.10 + BAT_H * u
    Z = th * c + 0.13 * (1 - 0.7 * u) * s * s - 0.08 * u * u
    return base + X[..., None] * e1 + Y[..., None] * up + Z[..., None] * e3


def bat_rib_dirs(u0, n=7):
    """一條橫紋（膜上的皺褶）在單位球上的方向：高度 u0、兩端往下垂一點，只在膜的範圍內。"""
    sm = 0.82 * (0.80 - 0.18 * u0)
    s = np.linspace(-sm, sm, n)
    u = u0 - 0.05 * (s / sm) ** 2
    y = 2 * u - 1
    r = np.sqrt(1 - y * y)
    return np.stack([r * s, y, r * np.sqrt(1 - s * s)], axis=-1)


def default_parts(ears="bunny"):
    """部位清單。parent：'body' 或 'head'（頭的局部座標以頭中心為原點）；cull：要躲在哪些實心部位後面不畫。
    ears：'bunny'（兔子耳朵，往後躺）或 'bat'（蝙蝠耳朵，豎起、往外張）。"""
    P = [
        dict(name="body", parent="body", center=(0, 0.95, 0), radii=(1.0, 0.95, 1.0), nl=34, nm=50,
             color=body_pattern, field=body_field, cpos="grey", cneg="white", cull=["head"]),
        dict(name="head", parent="body", center=tuple(HEAD_C), radii=tuple(HEAD_R), nl=32, nm=48,
             color=head_pattern, field=head_field, cpos="mask", cneg="white", cull=["body"]),
    ]
    for sx in (-1, 1):
        if ears == "bat":
            P.append(dict(name=f"bat{sx}", parent="head", center=(0, 0, 0), radii=(1, 1, 1), nl=20, nm=28,
                          color=bat_pattern, field=bat_field, cpos="batear", cneg="membrane", cull=["head", "body"],
                          bat=sx))
            P.append(dict(name=f"tragus{sx}", parent="head", center=(0, 0, 0), radii=(1, 1, 1), nl=8, nm=10,
                          color=_solid("rib"), cull=["head"], bat=sx, tragus=True, bias=0.01))
        else:
            P.append(dict(name=f"ear{sx}", parent="head", center=(0.21 * sx, 0.30, -0.42), radii=(0.15, 0.055, 0.46),
                          nl=8, nm=12, color=_solid("ear"), cull=["head", "body"], tilt=0.55, ear=sx))
        P.append(dict(name=f"paw{sx}", parent="body", center=(0.16 * sx, 0.06, 0.46), radii=(0.15, 0.075, 0.24),
                      nl=6, nm=10, color=_solid("white"), cull=["body"]))
        P.append(dict(name=f"eye{sx}", parent="head", center=tuple(_on_head(EYE_DIR * [sx, 1, 1], 0.97)),
                      radii=(0.07, 0.08, 0.05), nl=8, nm=14, color=_solid("eye"), cull=["head"], eye=True, spec=0.5,
                      bias=0.05))
        P.append(dict(name=f"shine{sx}", parent="head",
                      center=tuple(_on_head(EYE_DIR * [sx, 1, 1], 0.97) + np.array([0.015 * sx - 0.012, 0.03, 0.045])),
                      radii=(0.018, 0.018, 0.012), nl=4, nm=6, color=_solid("white"), cull=[], unlit=True, shine=True, bias=0.07))
    P.append(dict(name="nose", parent="head", center=tuple(_on_head(NOSE_DIR, 0.97)), radii=(0.075, 0.05, 0.05),
                  nl=8, nm=12, color=_solid("nose"), cull=["head"], nose=True, spec=0.25, bias=0.05))
    return P


def _uv_grid(nl, nm):
    th = np.linspace(0, np.pi, nl + 1)           # 0 = 頂、π = 底
    ph = np.linspace(0, TAU, nm + 1)
    T, Ph = np.meshgrid(th, ph, indexing="ij")
    D = np.stack([np.sin(T) * np.sin(Ph), np.cos(T), np.sin(T) * np.cos(Ph)], axis=-1)   # φ = 0 朝 +z
    tc = 0.5 * (th[:-1] + th[1:])
    pc = 0.5 * (ph[:-1] + ph[1:])
    Tc, Pc = np.meshgrid(tc, pc, indexing="ij")
    Dc = np.stack([np.sin(Tc) * np.sin(Pc), np.cos(Tc), np.sin(Tc) * np.cos(Pc)], axis=-1).reshape(-1, 3)
    i, j = np.meshgrid(np.arange(nl), np.arange(nm), indexing="ij")
    i, j = i.ravel(), j.ravel()
    W = nm + 1
    quad = np.stack([i * W + j, (i + 1) * W + j, (i + 1) * W + j + 1, i * W + j + 1], axis=1)
    return D.reshape(-1, 3), Dc, quad


def split_quad(f):
    """四個角的場值 f（> 0 一邊、<= 0 另一邊）→ (正的多邊形清單, 負的多邊形清單)。
    每個頂點寫成 (a, b, t)：位置 = 角 a + t·(角 b − 角 a)，所以網格變形時照樣適用（像 marching squares）。
    對角同號的「鞍點」情形，用四角平均決定哪一邊連通：連通的那邊是一塊六邊形，另一邊是兩個角上的三角形。"""
    pos = [bool(v > 0) for v in f]
    cross = {}
    for k in range(4):
        n = (k + 1) % 4
        if pos[k] != pos[n]:
            cross[k] = (k, n, float(f[k] / (f[k] - f[n])))
    walk = {True: [], False: []}
    for k in range(4):
        walk[pos[k]].append((k, k, 0.0))
        if k in cross:
            walk[True].append(cross[k])
            walk[False].append(cross[k])
    if len(cross) < 4:
        return [walk[True]], [walk[False]]
    major = bool(np.mean(f) > 0)                    # 鞍點：中心那邊連通
    tris = [[(k, k, 0.0), cross[k], cross[(k - 1) % 4]] for k in range(4) if pos[k] != major]
    return ([walk[True]], tris) if major else (tris, [walk[False]])


QUAD_POLY = [(0, 0, 0.0), (1, 1, 0.0), (2, 2, 0.0), (3, 3, 0.0)]
BODY_C = np.array([0.0, 0.95, 0.0])
BODY_R = np.array([1.0, 0.95, 1.0])


def _depth_in(p, c, r):
    """埋進橢球 (c, r) 的程度：1 − |(p − c)/r|²（> 0 在裡面、< 0 在外面）。"""
    q = (p - c) / r
    return 1.0 - (q * q).sum(axis=-1)


def clip_outside(pts, g):
    """Sutherland–Hodgman：只留多邊形裡 g <= 0（露在外面）的部分，邊上用線性內插找 g = 0 的點。"""
    out = []
    n = len(pts)
    for k in range(n):
        a, b = pts[k], pts[(k + 1) % n]
        ga, gb = g[k], g[(k + 1) % n]
        if ga <= 0:
            out.append(a)
        if (ga <= 0) != (gb <= 0):
            out.append(a + ga / (ga - gb) * (b - a))
    return np.array(out)


def _inside(p, c, r, margin=0.985):
    q = (p - c) / r
    return (q * q).sum(axis=-1) < margin


# ----------------------------------------------------------------------------- 房間
class Room(VGroup):
    """牆、踢腳板、地板。地平線（牆腳）跟著兔子的相機算，所以要把 Room 傳給 Bunny。"""

    def __init__(self, colors=None, wall_z=-5.0, skirting_h=0.3, **kw):
        super().__init__(**kw)
        self.C = dict(BUNNY_COLORS, **(colors or {}))
        self.wall_z, self.skirting_h = wall_z, skirting_h
        self.wall, self.skirt, self.floor = VMobject(), VMobject(), VMobject()
        self.bands = VGroup(*[VMobject() for _ in range(6)])        # 地板上淡淡的明暗帶
        self.add(self.wall, self.floor, self.bands, self.skirt)

    def place(self, y_base, y_top):
        hw, top, bot = FRAME_WIDTH / 2 + 0.1, FRAME_HEIGHT / 2 + 0.1, -FRAME_HEIGHT / 2 - 0.1

        def rect(m, y0, y1, col, op=1.0):
            m.set_points_as_corners(np.array([[-hw, y0, 0], [hw, y0, 0], [hw, y1, 0], [-hw, y1, 0], [-hw, y0, 0]]))
            m.set_fill(col, op).set_stroke(width=0)

        rect(self.wall, y_top, top, self.C["wall"])
        rect(self.skirt, y_base, y_top, self.C["skirting"])
        rect(self.floor, bot, y_base, self.C["floor"])
        f = _rgb(self.C["floor"])
        for k, b in enumerate(self.bands):          # 越靠近牆越亮一點
            y0 = y_base - (y_base - bot) * k / len(self.bands)
            y1 = y_base - (y_base - bot) * (k + 1) / len(self.bands)
            rect(b, y1, y0, _hex(f * (1.04 - 0.03 * k)), 1.0)


# ----------------------------------------------------------------------------- 兔子
class Bunny(VGroup):
    def __init__(self, size=2.15, center=(0.0, 0.25), look_at=(0.0, 0.95, 0.0), cam_yaw=0.0, cam_pitch=0.04,
                 dist=6.0, light=(-0.45, 1.0, 0.75), colors=None, room=None, reflect=True, auto=True, mirror_detail=0.5,
                 ears="bunny", swivel=1.0, **kw):
        super().__init__(**kw)
        self.ear_style, self.swivel_amp = ears, float(swivel)
        self.C = {k: _rgb(v) for k, v in dict(BUNNY_COLORS, **(colors or {})).items()}
        self.size, self.dist = float(size), float(dist)
        self.look = np.asarray(look_at, float)
        L = np.asarray(light, float)
        self.L = L / np.linalg.norm(L)
        self.room, self.reflect, self.auto = room, reflect, auto
        self.parts = self._build_parts(1.0)
        # 倒影本來就淡，用比較粗的網格（mirror_detail 倍的經緯數）省時間
        self.mparts = self.parts if mirror_detail >= 1 else self._build_parts(mirror_detail)
        self.n_faces = sum(len(p["quad"]) for p in self.parts)
        T = ValueTracker
        self.t = T(0.0)
        self.yaw, self.head_yaw, self.head_pitch = T(0.0), T(0.0), T(0.0)
        self.blink, self.ears, self.squash, self.hop = T(0.0), T(0.0), T(0.0), T(0.0)
        self.breath, self.twitch = T(1.0), T(1.0)
        self.cam_yaw, self.cam_pitch = T(cam_yaw), T(cam_pitch)
        self.cx, self.cy = T(float(center[0])), T(float(center[1]))
        self.trackers = [self.t, self.yaw, self.head_yaw, self.head_pitch, self.blink, self.ears, self.squash,
                         self.hop, self.breath, self.twitch, self.cam_yaw, self.cam_pitch, self.cx, self.cy]
        self.mirror = VGroup(*[VMobject() for _ in range(self.n_faces // 2 + 40)])
        self.shadow = VMobject()
        self.slots = VGroup(*[VMobject() for _ in range(self.n_faces // 2 + 40)])
        self.add(self.mirror, self.shadow, self.slots)
        self.drivers = []
        self.last_stats = {}
        self.refresh()
        self.add_updater(lambda mob, dt: mob._tick(dt))

    # ---------------------------------------------------------------- 時間
    def _tick(self, dt):
        if self.auto:
            self.t.increment_value(dt)
        for fn in list(self.drivers):
            fn(self)
        self.refresh()

    def add_driver(self, fn):
        self.drivers.append(fn)
        return self

    # ---------------------------------------------------------------- 相機
    def cam_rot(self):
        return rot_x(self.cam_pitch.get_value()) @ rot_y(self.cam_yaw.get_value())

    def project(self, W):
        V = (W - self.look) @ self.cam_rot().T
        f = self.dist / np.maximum(self.dist - V[..., 2], 1e-3)
        xy = V[..., :2] * f[..., None] * self.size + np.array([self.cx.get_value(), self.cy.get_value()])
        return xy, V

    # ---------------------------------------------------------------- 幾何
    def _breath(self):
        t = self.t.get_value()
        return 0.014 * self.breath.get_value() * np.sin(TAU * 0.85 * t)

    def body_to_world(self, P):
        q = self.squash.get_value()
        b = self._breath()
        S = np.array([1 + 0.32 * q - 0.4 * b, (1 - 0.38 * q) * (1 + b), 1 + 0.32 * q - 0.4 * b])
        return (P * S) @ rot_y(self.yaw.get_value()).T + np.array([0.0, self.hop.get_value(), 0.0])

    def head_rot(self):
        return rot_y(self.head_yaw.get_value()) @ rot_x(-self.head_pitch.get_value())

    def _nose_dy(self):
        t = self.t.get_value()
        burst = _sstep(0.55, 0.9, np.sin(TAU * 0.23 * t))          # 一陣一陣地抽
        return 0.012 * self.twitch.get_value() * burst * np.sin(TAU * 7.0 * t)

    def part_faces(self, p):
        """一個部位目前的面：(身體座標的四角 (F,4,3)、身體座標的法向量 (F,3)、要畫的面 mask、
        四角的「埋進去」場 G (F,4)：> 0 表示那個角在別的實心部位裡面)。
        四角全埋進去的面不畫；部分埋進去的面在 _collect 裡沿 G = 0 切掉埋進去的那塊。"""
        Rl = np.eye(3)
        c = p["center"].copy()
        r = p["radii"].copy()
        if "tilt" in p:                                         # 耳朵：往後躺，ears 抬起
            Rl = rot_x(p["tilt"] - self.ears.get_value()) @ rot_y(0.12 * p["ear"])
        if p.get("eye"):
            r[1] = r[1] * max(1 - 0.93 * self.blink.get_value(), 0.04)
        if p.get("shine") and self.blink.get_value() > 0.4:
            r = r * 0.01
        if p.get("nose"):
            c[1] += self._nose_dy()
        if p.get("bat"):                                        # 蝙蝠耳朵：薄殼，法向量由面算
            quads = bat_ear_points(p["D"], self.bat_frame(p["bat"]), p.get("tragus", False))[p["quad"]]
            N = np.cross(quads[:, 2] - quads[:, 0], quads[:, 3] - quads[:, 1]) * p["nsign"]
        else:
            V = (p["D"] * r) @ Rl.T + c
            N = (p["Dc"] / r) @ Rl.T
            quads = V[p["quad"]]
        G = np.full(quads.shape[:2], -1.0)
        if p["parent"] == "head":
            if "head" in p["cull"]:
                G = np.maximum(G, _depth_in(quads, 0.0, HEAD_R))
            Rh = self.head_rot()
            quads = quads @ Rh.T + HEAD_C
            N = N @ Rh.T
        if "body" in p["cull"]:
            G = np.maximum(G, _depth_in(quads, BODY_C, BODY_R))
        if p["parent"] == "body" and "head" in p["cull"]:        # 身體埋進頭的那一小塊也切掉
            G = np.maximum(G, _depth_in((quads - HEAD_C) @ self.head_rot(), 0.0, HEAD_R))
        keep = (G <= 0).any(axis=1)
        return quads, N / np.maximum(np.linalg.norm(N, axis=1, keepdims=True), 1e-12), keep, G

    def bat_frame(self, side):
        """目前的耳朵座標架：ears 追蹤器豎起耳朵；auto 時兩耳各自慢慢左右轉（swivel 倍數）。"""
        t = self.t.get_value()
        sw = self.swivel_amp * (0.10 * np.sin(TAU * 0.37 * t + 1.3 * side) + 0.04 * np.sin(TAU * 0.91 * t + side))
        return bat_frame(side, self.ears.get_value(), sw)

    def bat_ribs(self, p, vis):
        """膜上的橫紋：頭的局部座標的短線段清單，只留落在「看得到的面」上的段。"""
        fr = self.bat_frame(p["bat"])
        nl, nm = p["nl"], p["nm"]
        out = []
        for u0 in BAT_RIBS:
            Dr = bat_rib_dirs(u0)
            P = bat_ear_points(Dr, fr) + 0.006 * fr[3]
            th = np.arccos(np.clip(Dr[:, 1], -1, 1))
            ph = np.mod(np.arctan2(Dr[:, 0], Dr[:, 2]), TAU)
            face = np.minimum((th / (np.pi / nl)).astype(int), nl - 1) * nm + (ph / (TAU / nm)).astype(int) % nm
            for k in range(len(P) - 1):
                if vis[face[k]] and vis[face[k + 1]]:
                    out.append(P[k:k + 2])
        return out

    def mouth_lines(self):
        """嘴：鼻子下面一條短線，再分成左右兩撇（頭的局部座標，貼在頭表面）。"""
        dy = self._nose_dy()
        a = _on_head([0, -0.30, 0.95], 1.004) + [0, dy * 0.5, 0]
        b = _on_head([0, -0.42, 0.90], 1.004)
        segs = [(a, b), (b, _on_head([-0.10, -0.50, 0.86], 1.004)), (b, _on_head([0.10, -0.50, 0.86], 1.004))]
        Rh = self.head_rot()
        return [np.array([p, q]) @ Rh.T + HEAD_C for p, q in segs]

    # ---------------------------------------------------------------- 畫
    def _shade(self, base, n, unlit=False, spec=0.0):
        if unlit:
            return base
        ndl = n @ self.L
        lam = np.clip((ndl + 0.45) / 1.45, 0, 1) ** 1.3          # 包覆式光照：毛茸茸、明暗過渡軟
        c = base * (0.56 + 0.50 * lam)[:, None]
        if spec:
            c = c + spec * np.maximum(ndl, 0)[:, None] ** 12
        return c

    def _build_parts(self, detail):
        parts = []
        for spec in default_parts(self.ear_style):
            nl = max(4, int(round(spec["nl"] * detail)))
            nm = max(6, int(round(spec["nm"] * detail)))
            D, Dc, quad = _uv_grid(nl, nm)
            spec = dict(spec, nl=nl, nm=nm, D=D, Dc=Dc, quad=quad, center=np.array(spec["center"], float),
                        radii=np.array(spec["radii"], float), base=spec["color"](Dc, self.C), split={})
            if spec.get("bat"):                               # 面的頂點順序決定的法向量要乘的正負號：讓內側朝 e3
                fr = bat_frame(spec["bat"])
                q = bat_ear_points(D, fr, spec.get("tragus", False))[quad]
                n = np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1])
                i = int(np.argmax(Dc[:, 2] * (np.abs(Dc[:, 1]) < 0.5)))
                spec["nsign"] = 1.0 if n[i] @ fr[3] > 0 else -1.0
            if "field" in spec:
                fq = spec["field"](D)[quad]                   # 每個面四個角的場值
                pos = (fq > 0).all(axis=1)
                spec["base"] = np.where(pos[:, None], self.C[spec["cpos"]], self.C[spec["cneg"]])
                for i in np.nonzero((fq > 0).any(axis=1) & (fq <= 0).any(axis=1))[0]:
                    spec["split"][int(i)] = split_quad(fq[i])
            parts.append(spec)
        return parts

    def _collect(self, mirror=False):
        cr = self.cam_rot()
        cam = np.array([0.0, 0.0, self.dist])
        prims = []
        Ryaw = rot_y(self.yaw.get_value())
        for p in (self.mparts if mirror else self.parts):
            quads, N, keep, G = self.part_faces(p)
            W = self.body_to_world(quads)
            Nw = N @ Ryaw.T
            if mirror:
                W = W * np.array([1, -1, 1])
                Nw = Nw * np.array([1, -1, 1])
            xy, V = self.project(W)
            cv = V.mean(axis=1)
            vis = keep & (np.einsum("ij,ij->i", Nw @ cr.T, cam - cv) > 0)
            if p.get("bat") and not p.get("tragus") and not mirror:
                Rh = self.head_rot()
                for seg in self.bat_ribs(p, vis):
                    sxy, sV = self.project(self.body_to_world(seg @ Rh.T + HEAD_C))
                    prims.append((float(sV[:, 2].mean()) + 0.012, "l", sxy, _hex(self.C["rib"]), 1.8))
            idx = np.nonzero(vis)[0]
            if not len(idx):
                continue
            fac = self._shade(np.ones((len(idx), 3)), Nw[idx], p.get("unlit", False), 0.0)
            cols = self._shade(p["base"][idx], Nw[idx], p.get("unlit", False), p.get("spec", 0.0))
            k = (0.55 + 0.4 * _sstep(0.0, 1.9, -W[idx].mean(axis=1)[:, 1])) if mirror else np.zeros(len(idx))
            floor = self.C["floor"]
            mix = lambda c, n_: c * (1 - k[n_]) + floor * k[n_]
            bias = p.get("bias", 0.0)
            for n_, i in enumerate(idx):
                depth = float(cv[i, 2]) + bias
                sp = p["split"].get(int(i))
                g4 = G[i]
                clip = bool((g4 > 0).any())
                if sp is None and not clip:
                    prims.append((depth, "f", xy[i], _hex(mix(cols[n_], n_))))
                    continue
                q = np.c_[xy[i], V[i][:, 2]]          # 畫面座標＋深度，一起內插、一起裁切
                if sp is None:
                    pieces = [(QUAD_POLY, cols[n_])]
                else:
                    pieces = [(poly, self.C[cname] * fac[n_]) for polys, cname in ((sp[0], p["cpos"]), (sp[1], p["cneg"]))
                              for poly in polys]
                for poly, col in pieces:
                    pts = np.array([q[a] + t * (q[b] - q[a]) for a, b, t in poly])
                    if clip:
                        gs = np.array([g4[a] + t * (g4[b] - g4[a]) for a, b, t in poly])
                        pts = clip_outside(pts, gs)
                        if len(pts) < 3:
                            continue
                    # 每一塊用自己頂點的平均深度排序（不是整片的），交界處才不會互相蓋錯
                    prims.append((float(pts[:, 2].mean()) + bias, "f", pts[:, :2], _hex(mix(col, n_))))
        if not mirror:
            for seg in self.mouth_lines():
                W = self.body_to_world(seg)
                xy, V = self.project(W)
                prims.append((float(V[:, 2].mean()) + 0.02, "l", xy, _hex(self.C["mouth"]), 2.2))
        prims.sort(key=lambda q: q[0])
        return prims

    @staticmethod
    def _fill(slots, prims):
        for s, p in zip(slots, prims):
            pts3 = np.c_[p[2], np.zeros(len(p[2]))]
            if p[1] == "f":
                s.set_points_as_corners(np.r_[pts3, pts3[:1]])
                s.set_fill(p[3], 1.0).set_stroke(p[3], 1.0, 1.0)
            else:
                s.set_points_as_corners(pts3)
                s.set_fill(opacity=0).set_stroke(p[3], p[4], 1.0)
        for s in slots[len(prims):]:
            s.set_points_as_corners(np.zeros((2, 3)))
            s.set_fill(opacity=0).set_stroke(width=0, opacity=0)

    def _grow_slots(self, group, n):
        while len(group) < n:
            group.add(VMobject())

    def refresh(self):
        # 房間的地平線
        if self.room is not None:
            yb = self.project(np.array([0.0, 0.0, self.room.wall_z]))[0][1]
            yt = self.project(np.array([0.0, self.room.skirting_h, self.room.wall_z]))[0][1]
            self.room.place(yb, yt)
        prims = self._collect()
        self._grow_slots(self.slots, len(prims))
        self._fill(self.slots, prims)
        mprims = self._collect(mirror=True) if self.reflect else []
        self._grow_slots(self.mirror, len(mprims))
        self._fill(self.mirror, mprims)
        # 接觸陰影：地上一圈淡淡的暗影（跳起來就變小變淡）
        h = self.hop.get_value()
        a = np.linspace(0, TAU, 49)
        rs = 0.95 * (1 + 0.3 * self.squash.get_value()) / (1 + 0.6 * h)
        ring = np.c_[rs * np.sin(a), np.full_like(a, 0.002), 0.25 + rs * 0.85 * np.cos(a)]
        xy, _ = self.project(ring)
        self.shadow.set_points_as_corners(np.c_[xy, np.zeros(len(xy))])
        self.shadow.set_fill("#5E5A57", 0.32 / (1 + 2.5 * h)).set_stroke(width=0)
        self.last_stats = {"faces": self.n_faces, "drawn": len(prims), "mirror": len(mprims)}
        return self


# ----------------------------------------------------------------------------- 自我測試
def check(verbose=True):
    C = {k: _rgb(v) for k, v in BUNNY_COLORS.items()}
    D, Dc, quad = _uv_grid(8, 12)
    assert D.shape == (9 * 13, 3) and quad.shape == (96, 4) and np.allclose(np.linalg.norm(Dc, axis=1), 1)
    # 花紋：身體正前白、正後灰；頭正前（鼻樑）白、眼睛那裡灰、下巴白、後腦灰
    probe = lambda f, d: f(np.array([d], float) / np.linalg.norm(d), C)[0]
    assert np.allclose(probe(body_pattern, [0, 0, 1]), C["white"]) and np.allclose(probe(body_pattern, [0, 0, -1]), C["grey"])
    assert np.allclose(probe(head_pattern, [0, 0.2, 1]), C["white"])
    assert np.allclose(probe(head_pattern, EYE_DIR), C["mask"])
    assert np.allclose(probe(head_pattern, [0.3, -0.75, 0.6]), C["white"])
    assert np.allclose(probe(head_pattern, [0, 0.3, -1]), C["mask"])
    # 左右對稱：x → −x 花紋一樣
    for f in (body_pattern, head_pattern):
        assert np.allclose(f(Dc, C), f(Dc * [-1, 1, 1], C))
    # 眼睛、鼻子在頭的表面附近；頭的前面突出身體
    assert abs(np.linalg.norm(_on_head(EYE_DIR) / HEAD_R) - 1) < 1e-9
    zb = 1.0 * np.sqrt(1 - ((HEAD_C[1] - 0.95) / 0.95) ** 2)
    assert HEAD_C[2] + HEAD_R[2] > zb + 0.05
    sq = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
    area = lambda pts: 0.5 * abs(np.dot(pts[:, 0], np.roll(pts[:, 1], -1)) - np.dot(pts[:, 1], np.roll(pts[:, 0], -1)))
    rng = np.random.default_rng(0)
    for _ in range(200):
        f = rng.normal(size=4)
        if (f > 0).all() or (f <= 0).all():
            continue
        tot = 0.0
        for polys in split_quad(f):
            for poly in polys:
                tot += area(np.array([sq[a_] + t * (sq[b_] - sq[a_]) for a_, b_, t in poly]))
        assert abs(tot - 1) < 1e-9, (f, tot)
    tri = clip_outside(sq, np.array([1.0, -1.0, -1.0, -1.0]))          # 只有一個角在裡面：切掉一個三角形
    assert len(tri) == 5 and abs(area(tri) - (1 - 0.5 * 0.5 * 0.5)) < 1e-9
    assert len(clip_outside(sq, np.ones(4))) == 0 and len(clip_outside(sq, -np.ones(4))) == 4
    # 蝙蝠耳朵：內側正中是膜、外側和邊緣灰；左右對稱；耳尖在耳根上方且露出頭外；內側法向量朝 e3
    assert bat_field(np.array([[0.0, 0.0, 1.0]]))[0] < 0 and bat_field(np.array([[0.0, 0.0, -1.0]]))[0] > 0
    assert bat_field(np.array([[1.0, 0.0, 0.0]]))[0] > 0
    assert np.allclose(bat_field(Dc), bat_field(Dc * [-1, 1, 1]))
    for sd in (-1, 1):
        fr = bat_frame(sd)
        tip = bat_ear_points(np.array([[0.0, 1.0, 0.0]]), fr)[0]
        assert tip[1] > fr[0][1] + 0.6 and _depth_in(tip, 0.0, HEAD_R) < 0 and tip[0] * sd > 0
        Dg, Dcg, qg = _uv_grid(20, 28)
        q = bat_ear_points(Dg, fr)[qg]
        n = np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1])
        i = int(np.argmax(Dcg[:, 2] * (np.abs(Dcg[:, 1]) < 0.5)))
        assert abs(n[i] @ fr[3]) > 0.8 * np.linalg.norm(n[i])              # 內側正中的面朝 ±e3（薄片的正面）
        mirror = bat_ear_points(Dg, bat_frame(-sd))
        assert np.allclose(bat_ear_points(Dg, fr) * [-1, 1, 1], mirror)        # 左右耳互為鏡像（外側都比內側寬）
    if verbose:
        print("bunny check: bat ears (membrane/rim field, mirror pair, tip above head),", end=" ")
        print("UV grid, Dutch pattern (blaze white, eye mask grey, symmetric), split faces keep area, clipping by depth field, head sticks out of body")
    return True


if __name__ == "__main__":
    check()
