"""
hachimen.py —— 吉祥物「八面君」（Hachimen）：身體是排列多面體 Π₄（截角八面體，permart 的那顆），
會轉身、眨眼、看東西、笑、張嘴、蹲下彈跳。原創角色，只用 ManimGL 的基本圖形畫成（combkit 1.151.0 起；
三支短片在 manim\\projects\\art\\hachimen）。

    H = Hachimen("RW_CORAL", size=1.6, center=(0, -0.3))      # 任何 art_kit.PAL 的調色盤
    scene.add(H)                                               # 自帶 updater，每一格依下列 tracker 重畫
    H.add_driver(fn) / H.remove_driver(fn)                     # fn(H) 在每格重畫之前先跑（例如讓眼睛跟著光球）
    scene.play(H.blink.animate.set_value(1), rate_func=there_and_back, run_time=0.3)

可動的 ValueTracker（都是 H 的屬性；用 .animate.set_value(...) 或 set_value 驅動）：
    yaw, pitch      身體的轉角（弧度；perm_forms.rot(yaw, pitch)，預設是 permart 的標準視角 VIEW）
    cx, cy          身體中心的位置（畫面座標）
    grow            整體大小的倍率（0 → 1 是「冒出來」）
    squash          壓扁（> 0 蹲下、< 0 拉長；保持底部不動的感覺由呼叫端搭配 cy 做）
    blink           0 張眼、1 閉眼（< 0 是睜大眼）
    lx, ly          眼睛看的點（畫面座標）
    smile           嘴角：1 大笑、0 平、−1 苦臉
    mouth           張嘴：0 閉、1 張大（「哦！」）
    cheek           臉頰紅暈的不透明度

幾何來自 combkit.perm_forms.solid()（Π₄：24 頂點、36 稜、14 面，已和 SageMath 對照過）；
六邊形面用調色盤的 c[0]、正方形面用 c[1]，依面朝向觀者的程度分階加深（perm_art.shade）。
眼睛、嘴、臉頰、腳是平面的卡通部件，永遠朝向觀者。

    bubble(text, at, pal, ...)     對話泡泡（圓角框＋尾巴＋文字）
    ease_out_back(t)               冒出來用的「衝過頭再回來」速率函數
    check()                        自我測試（Π₄ 的 f-向量、14 面 = 6 正方形 + 8 六邊形、任何轉角下都看得到 3–7 面）
"""
import numpy as np

from combkit.draw.perm_art import *  # noqa: F401,F403   （含 perm_art 以前的調色盤與畫法：PAL、shade、lerp_hex…）
from combkit.draw.perm_art import shade
from combkit.draw import rain_pal as _rain  # noqa: F401   （登記雨世界調色盤）
from combkit import perm_forms as PF

CJK = "Microsoft JhengHei"
VIEW = (0.593, -1.15)                 # permart 的標準視角
_V, _P3, _F = PF.solid()
_R0 = float(np.max(np.linalg.norm(_P3, axis=1)))       # 外接球半徑（= √5，邊長 √2）


def ease_out_back(t, s=1.70158):
    t = t - 1
    return 1 + (s + 1) * t ** 3 + s * t ** 2


def _ell(c, rx, ry, n=40):
    th = np.linspace(0, 2 * np.pi, n + 1)
    return np.c_[c[0] + rx * np.cos(th), c[1] + ry * np.sin(th), np.zeros(n + 1)]


def _closed(pts2):
    P = np.c_[pts2, np.zeros(len(pts2))]
    return np.r_[P, P[:1]]


class Hachimen(VGroup):
    def __init__(self, pal="RW_CORAL", size=1.6, center=(0.0, 0.0), hex_col=None, sq_col=None, **kw):
        super().__init__(**kw)
        P = PAL[pal]
        self.pal = pal
        self.size = float(size)
        self.bg = P["bg"][0]
        self.light = bool(P["light"])
        self.hex_col = hex_col or P["c"][0]
        self.sq_col = sq_col or P["c"][1]
        self.ink = P["ink"] if self.light else lerp_hex(self.bg, "#000000", 0.35)   # 瞳孔、嘴的顏色
        self.dark = lerp_hex(P["ink"], P["bg"][0], 0.35) if self.light else lerp_hex(self.bg, "#000000", 0.2)
        if _rain.contrast(self.ink, self.hex_col) < 3.0:        # 身體太暗、嘴和瞳孔會看不見：改用身體色的深色版
            self.ink = lerp_hex(self.hex_col, "#000000", 0.8)
        self.white = "#FFFFFF" if not self.light else lerp_hex("#FFFFFF", P["bg"][0], 0.15)
        self.cheek_col = "#FF7A9C"
        T = ValueTracker
        self.yaw, self.pitch = T(VIEW[0]), T(VIEW[1])
        self.cx, self.cy = T(float(center[0])), T(float(center[1]))
        self.grow, self.squash, self.blink = T(1.0), T(0.0), T(0.0)
        self.lx, self.ly = T(float(center[0])), T(float(center[1]) - 3.0)      # 預設看向觀者（略往下）
        self.smile, self.mouth, self.cheek = T(0.6), T(0.0), T(0.45)
        self.trackers = [self.yaw, self.pitch, self.cx, self.cy, self.grow, self.squash, self.blink,
                         self.lx, self.ly, self.smile, self.mouth, self.cheek]
        self.feet = VGroup(VMobject(), VMobject())
        self.faces = VGroup(*[VMobject() for _ in _F])
        self.cheeks = VGroup(VMobject(), VMobject())
        self.whites = VGroup(VMobject(), VMobject())
        self.pupils = VGroup(VMobject(), VMobject())
        self.shines = VGroup(VMobject(), VMobject())
        self.mouth_mob = VMobject()
        self.add(self.feet, self.faces, self.cheeks, self.whites, self.pupils, self.shines, self.mouth_mob)
        self.drivers = []               # 每格重畫前先跑的函式 fn(H)（例如讓 lx、ly 跟著別的物件）
        self.refresh()
        self.add_updater(lambda m: m._tick())

    def _tick(self):
        for fn in list(self.drivers):
            fn(self)
        self.refresh()

    def add_driver(self, fn):
        self.drivers.append(fn)
        return self

    def remove_driver(self, fn):
        self.drivers = [d for d in self.drivers if d is not fn]
        return self

    # ------------------------------------------------------------------
    def body_pts(self):
        """目前各面的畫面座標（(面編號, (k, 2) 點, nz)），以及縮放後的大小 s 與中心 c。"""
        g = self.grow.get_value()
        s = self.size * max(g, 1e-4)
        q = self.squash.get_value()
        sx, sy = 1 + 0.5 * q, 1 - q
        c = np.array([self.cx.get_value(), self.cy.get_value()])
        R = PF.rot(self.yaw.get_value(), self.pitch.get_value())
        Q = _P3 @ R.T / _R0
        out = []
        for f, (idx, nrm) in enumerate(_F):
            nz = float((R @ nrm)[2])
            out.append((f, Q[idx][:, :2] * s * np.array([sx, sy]) + c, nz))
        return out, s, c, (sx, sy)

    def refresh(self):
        faces, s, c, (sx, sy) = self.body_pts()
        ymin = c[1]
        for f, pts, nz in faces:
            m = self.faces[f]
            m.set_points_as_corners(_closed(pts))
            if nz <= 1e-6:
                m.set_fill(opacity=0).set_stroke(width=0, opacity=0)
                continue
            base = self.hex_col if len(_F[f][0]) == 6 else self.sq_col
            col = shade(base, nz, self.dark, 4, 0.55)
            m.set_fill(col, 1).set_stroke(lerp_hex(col, self.dark, 0.55), 1.6, 1)
            ymin = min(ymin, float(pts[:, 1].min()))
        # 腳：貼在身體最低點下面
        fc = lerp_hex(self.sq_col, self.dark, 0.35)
        for k, sg in enumerate((-1, 1)):
            self.feet[k].set_points_as_corners(_ell((c[0] + sg * 0.34 * s * sx, ymin - 0.02 * s), 0.21 * s * sx, 0.09 * s))
            self.feet[k].set_fill(fc, 1).set_stroke(lerp_hex(fc, self.dark, 0.5), 1.4)
        # 眼睛
        b = self.blink.get_value()
        L = np.array([self.lx.get_value(), self.ly.get_value()])
        for k, sg in enumerate((-1, 1)):
            e = c + np.array([sg * 0.30 * s * sx, 0.12 * s * sy])
            rx, ry = 0.16 * s * sx, max(0.20 * s * sy * (1 - 0.93 * b), 0.006 * s)
            self.whites[k].set_points_as_corners(_ell(e, rx, ry)).set_fill(self.white, 1).set_stroke(self.ink, 2.2)
            d = L - e
            nd = float(np.linalg.norm(d))
            off = d / nd * min(0.07 * s, 0.25 * nd) if nd > 1e-9 else np.zeros(2)
            off = off * np.array([1.0, min(1.0, ry / (0.2 * s))])
            pr = 0.085 * s
            pry = min(pr, ry * 0.75)
            p = e + off
            self.pupils[k].set_points_as_corners(_ell(p, pr * sx, pry)).set_fill(self.ink, 1).set_stroke(width=0)
            hs = 0.028 * s if b < 0.5 else 0.0
            self.shines[k].set_points_as_corners(_ell(p + np.array([0.03, 0.035]) * s, hs, hs, 16))
            self.shines[k].set_fill("#FFFFFF", 0.95 if hs else 0).set_stroke(width=0)
        # 臉頰
        ch = self.cheek.get_value()
        for k, sg in enumerate((-1, 1)):
            self.cheeks[k].set_points_as_corners(_ell(c + np.array([sg * 0.50 * s * sx, -0.10 * s * sy]), 0.10 * s, 0.055 * s))
            self.cheeks[k].set_fill(self.cheek_col, ch).set_stroke(width=0)
        # 嘴：上緣是拋物線（smile 決定彎度），張嘴時下緣往下拉
        sm, mo = self.smile.get_value(), max(self.mouth.get_value(), 0.0)
        w = 0.17 * s * sx * (1 - 0.35 * mo)
        m0 = c + np.array([0.0, -0.22 * s * sy])
        x = np.linspace(-1, 1, 25)
        bump = 1 - x ** 2
        top = np.c_[m0[0] + w * x, m0[1] - sm * 0.075 * s * bump]
        bot = np.c_[m0[0] + w * x[::-1], m0[1] - sm * 0.075 * s * bump[::-1] - mo * 0.17 * s * np.sqrt(bump[::-1])]
        if mo > 0.02:
            self.mouth_mob.set_points_as_corners(_closed(np.r_[top, bot]))
            self.mouth_mob.set_fill(self.ink, 1).set_stroke(self.ink, 3.0)
        else:
            self.mouth_mob.set_points_as_corners(np.c_[top, np.zeros(len(top))])
            self.mouth_mob.set_fill(opacity=0).set_stroke(self.ink, 4.0)
        return self

    # ------------------------------------------------------------------
    def head_top(self):
        faces, s, c, _ = self.body_pts()
        ys = [p[:, 1].max() for _, p, nz in faces if nz > 1e-6]
        return np.array([c[0], max(ys) if ys else c[1] + s])

    def visible_faces(self):
        return sum(nz > 1e-6 for _, _, nz in self.body_pts()[0])


def bubble(text, at, pal="RW_CORAL", font_size=30, tail=(-0.6, -0.5), pad=0.28):
    """對話泡泡：文字置中於 at，尾巴往 tail（相對於框左下角）伸。回傳 VGroup(框, 尾巴, 文字)。"""
    P = PAL[pal]
    fill = lerp_hex("#FFFFFF", P["bg"][0], 0.06) if not P["light"] else lerp_hex(P["ink"], P["bg"][0], 0.0)
    tcol = lerp_hex(P["bg"][0], "#000000", 0.3) if not P["light"] else P["bg"][0]
    t = Text(text, font=CJK, font_size=font_size).set_fill(tcol)
    t.move_to([at[0], at[1], 0])
    box = RoundedRectangle(width=t.get_width() + 2 * pad, height=t.get_height() + 2 * pad, corner_radius=0.22)
    box.move_to(t).set_fill(fill, 1).set_stroke(width=0)
    bl = box.get_corner(DL) + RIGHT * 0.45
    tip = bl + np.array([tail[0], tail[1], 0])
    tl = Polygon(bl, bl + RIGHT * 0.35, tip).set_fill(fill, 1).set_stroke(width=0)
    return VGroup(tl, box, t)


def check(verbose=True):
    f = PF.fvector(_P3)
    assert f == [24, 36, 14, 1], f
    sizes = sorted(len(idx) for idx, _ in _F)
    assert sizes == [4] * 6 + [6] * 8, sizes
    rng = np.random.default_rng(0)
    for _ in range(200):
        R = PF.rot(rng.uniform(0, 2 * np.pi), rng.uniform(-np.pi, np.pi))
        vis = sum((R @ n)[2] > 1e-6 for _, n in _F)
        assert 3 <= vis <= 7, vis
    assert abs(_R0 ** 2 - 5) < 1e-9
    if verbose:
        print("hachimen check: f = (24, 36, 14), 6 squares + 8 hexagons, 3-7 faces visible")
    return True


if __name__ == "__main__":
    check()
