"""
transitions —— 100 種轉場（ManimGL 1.7.2），任何計畫都能用（combkit 1.243.0）。

    from combkit.draw.transitions import play_transition, TransitionMixin, TRANSITIONS, find
    play_transition(self, old, new, "iris_star")          # 名稱
    play_transition(self, old, new, 24, run_time=1.4)     # 編號（1–100）
    play_transition(self, old, new, "random", seed=7)     # 隨機抽一種（可限定 family="光圈"）
    play_transition(self, None, new, "wipe_lr")           # 沒有舊畫面也可以（片頭）

    class MyScene(TransitionMixin, Scene):                 # 自動記住「目前畫面」
        def construct(self):
            self.go(slide1, "fade_black")
            self.go(slide2, "shatter")

old、new 是任何 Mobject（通常是一整頁的 VGroup：文字、公式、圖形、ImageMobject 都可以）。
轉場只動它們的複本：播完後 old 從場景移除、new 加進場景，兩者本身都保持原樣，可以再用。
選項：run_time（預設每種不同，約 0.8–1.6 秒）、color（遮板顏色，預設＝場景背景色）、
accents（點綴色，預設 ACCENTS 五色；可以傳任何 combkit 調色盤的顏色清單）、seed（隨機的轉場可重現）。

十大類，每類十種（完整清單：TRANSITIONS，或 python -m combkit.draw.transitions 印出來）：
     1–10  擦除   由左、右、下、上、斜向擦入，左右／上下對開門，寬銀幕黑邊，時鐘，波浪
    11–20  遮板   百葉窗（橫、直、斜），錯落長條，彩色疊板，棋盤格，隨機、對角、螺旋方塊，六角磚
    21–30  光圈   圓、方、菱形、星、心、六角、三角光圈，同心圓環，墨滴，泡泡
    31–40  推移   向左右上下推，新頁蓋上，舊頁滑落，左右裂開，旋轉木馬，彈性推移，甩鏡
    41–50  縮放   穿越放大，後退縮小，旋轉放大，縮成一點，九十度翻轉，滾動，鏡頭推近，鏡頭旋轉，盪出，螺旋吸入
    51–60  翻轉   水平／垂直翻牌，立方體，雙門，手風琴，翻頁，向後倒，翻板，骨牌，摺角
    61–70  溶解   交叉溶解，淡出黑、白、彩色，像素溶解，逐件淡出，柔光帶，閃光硬切，色洗，頻閃
    71–80  粒子   碎裂，化為灰燼，飛入組合，炸開再組合，重力掉落，漩渦，彩紙，沙落，磁吸，形狀變形
    81–90  扭曲   水波，扭轉，融化，魚眼，吸入，旗幟，斜切，果凍，拉長閃切，電視關機
    91–100 故障   紅藍錯位，橫切錯位，錄影帶跳軌，雜訊，底片燒灼，漏光，漫畫爆炸，速度線，字元雨，心跳

寫法：
  * ManimGL 沒有裁切遮罩，所以「遮住再露出」類用遮板（fix_in_frame、z_index 900）：關上 → 換內容 → 打開。
    光圈類的打開用「中間挖洞」的遮板：外框逆時針、洞順時針（本機 ManimGL 用環繞數填色，方向相同不會挖空）。
  * 「動內容」類記下每個子物件的原始點與不透明度（Snap），每一格從原始值重算（不用 become，快又不累積誤差）。
    淡出淡入用乘法：原本沒有填色的圖形不會被填上顏色。
  * 碎裂、粒子類以「葉子」子物件為碎片（Text 的每個字、Tex 的每個符號）；碎片太少時另外撒三角碎片。
  * 鏡頭類（47、48）動 scene.frame，播完還原。
自我測試：python -m combkit.draw.transitions（只檢查清單與幾何小函數；畫面請跑 examples/ex220_transitions.py）。
"""
import math

import numpy as np
from manimlib import (FRAME_HEIGHT, FRAME_WIDTH, PI, TAU, Mobject, Text, TransformMatchingShapes, UpdateFromAlphaFunc,
                      VGroup, VMobject, interpolate_color, linear, rgb_to_hex)

W, H = FRAME_WIDTH, FRAME_HEIGHT
HW, HH = W / 2, H / 2
DIAG = math.hypot(HW, HH)
ACCENTS = ["#FF5E5B", "#FFD166", "#06D6A0", "#118AB2", "#9B5DE5"]
Z = 900

# ===================================================================== 小工具


def seg(a, t0, t1):
    """a 在 [t0, t1] 之間對應到 [0, 1]（外面截斷）。"""
    return min(1.0, max(0.0, (a - t0) / (t1 - t0))) if t1 > t0 else float(a >= t1)


def eio(t):
    return 4 * t ** 3 if t < 0.5 else 1 - (-2 * t + 2) ** 3 / 2


def eout(t):
    return 1 - (1 - t) ** 3


def ein(t):
    return t ** 3


def back_out(t, s=1.70158):
    c3 = s + 1
    return 1 + c3 * (t - 1) ** 3 + s * (t - 1) ** 2


def elastic_out(t):
    if t <= 0 or t >= 1:
        return float(t >= 1)
    return 2 ** (-10 * t) * math.sin((t * 10 - 0.75) * TAU / 3) + 1


def bounce_out(t):
    n1, d1 = 7.5625, 2.75
    if t < 1 / d1:
        return n1 * t * t
    if t < 2 / d1:
        t -= 1.5 / d1
        return n1 * t * t + 0.75
    if t < 2.5 / d1:
        t -= 2.25 / d1
        return n1 * t * t + 0.9375
    t -= 2.625 / d1
    return n1 * t * t + 0.984375


def hash01(*k):
    """固定的偽隨機數 [0,1)：同樣的引數永遠得到同樣的值。"""
    x = math.sin(sum((i + 1) * 12.9898 * v for i, v in enumerate(k)) + 78.233) * 43758.5453
    return x - math.floor(x)


def _p(x, y):
    return np.array([x, y, 0.0])


def signed_area(pts):
    a = 0.0
    for i in range(len(pts)):
        x0, y0 = pts[i][0], pts[i][1]
        x1, y1 = pts[(i + 1) % len(pts)][0], pts[(i + 1) % len(pts)][1]
        a += x0 * y1 - x1 * y0
    return a / 2


def ccw(pts):
    """讓多邊形逆時針（面積為正）。"""
    pts = [np.array(p, float) for p in pts]
    return pts if signed_area(pts) >= 0 else pts[::-1]


def inradius(pts, per_edge=24):
    """原點到多邊形邊界的最短距離（取樣）：形狀要放大幾倍才蓋滿畫面。"""
    best = 1e9
    for i in range(len(pts)):
        a, b = np.array(pts[i], float), np.array(pts[(i + 1) % len(pts)], float)
        for t in np.linspace(0, 1, per_edge):
            best = min(best, float(np.linalg.norm((a + (b - a) * t)[:2])))
    return best


def regular(k, r=1.0, rot=PI / 2):
    return [_p(r * math.cos(rot + TAU * i / k), r * math.sin(rot + TAU * i / k)) for i in range(k)]


def star(k=5, r=1.0, ratio=0.45, rot=PI / 2):
    return [_p((r if i % 2 == 0 else r * ratio) * math.cos(rot + PI * i / k),
               (r if i % 2 == 0 else r * ratio) * math.sin(rot + PI * i / k)) for i in range(2 * k)]


def heart(n=72):
    pts = []
    for t in np.linspace(0, TAU, n, endpoint=False):
        x = 16 * math.sin(t) ** 3
        y = 13 * math.cos(t) - 5 * math.cos(2 * t) - 2 * math.cos(3 * t) - math.cos(4 * t)
        pts.append(_p(x / 17, y / 17 + 0.15))
    return pts


def circle_pts(r=1.0, n=72, c=(0, 0)):
    return [_p(c[0] + r * math.cos(t), c[1] + r * math.sin(t)) for t in np.linspace(0, TAU, n, endpoint=False)]


def unit_shape(pts):
    """縮放到內切半徑 = 1、逆時針。"""
    pts = ccw(pts)
    r = inradius(pts)
    return [p / r for p in pts]


def clip_half(poly, n, k):
    """Sutherland–Hodgman：留下 dot(p, n) <= k 的部分。"""
    out = []
    m = len(poly)
    for i in range(m):
        a, b = poly[i], poly[(i + 1) % m]
        da, db = float(np.dot(a[:2], n)) - k, float(np.dot(b[:2], n)) - k
        if da <= 0:
            out.append(a)
        if (da <= 0) != (db <= 0):
            t = da / (da - db)
            out.append(a + (b - a) * t)
    return out


SCREEN = [_p(-HW - 0.1, -HH - 0.1), _p(HW + 0.1, -HH - 0.1), _p(HW + 0.1, HH + 0.1), _p(-HW - 0.1, HH + 0.1)]


def set_poly(vm, pts, holes=()):
    """把 vm 的形狀設成多邊形 pts（可加洞；洞會自動改成順時針）。點太少就藏起來。"""
    if len(pts) < 3:
        vm.set_points_as_corners([_p(0, 0), _p(0, 0), _p(0, 0)])
        return vm
    pts = ccw(pts)
    vm.set_points_as_corners(list(pts) + [pts[0]])
    for h in holes:
        if len(h) >= 3 and abs(signed_area(h)) > 1e-6:
            hh = ccw(h)[::-1]
            vm.add_subpath(VMobject().set_points_as_corners(list(hh) + [hh[0]]).get_points())
    return vm


def shape(pts=None, color="#000000", opacity=1.0, stroke=None, width=0.0):
    vm = VMobject()
    set_poly(vm, pts or [_p(0, 0), _p(1e-3, 0), _p(0, 1e-3)])
    vm.set_fill(color, opacity)
    vm.set_stroke(stroke or color, width)
    return vm


def rect_pts(x0, y0, x1, y1):
    return [_p(x0, y0), _p(x1, y0), _p(x1, y1), _p(x0, y1)]


def rot_rect(c, length, thick, ang):
    u, v = np.array([math.cos(ang), math.sin(ang), 0]), np.array([-math.sin(ang), math.cos(ang), 0])
    c = np.array(c, float)
    return [c - u * length / 2 - v * thick / 2, c + u * length / 2 - v * thick / 2,
            c + u * length / 2 + v * thick / 2, c - u * length / 2 + v * thick / 2]


def rotate_pts(P, c, ang):
    ca, sa = math.cos(ang), math.sin(ang)
    Q = P - c
    x, y = Q[:, 0].copy(), Q[:, 1].copy()
    Q[:, 0], Q[:, 1] = ca * x - sa * y, sa * x + ca * y
    return Q + c


def aff(P, c, s=1.0, ang=0.0, d=(0, 0, 0), sx=1.0, sy=1.0):
    """以 c 為中心：先 sx、sy、s 縮放，再轉 ang，再平移 d。P 是 (N,3) 陣列。"""
    Q = (P - c).copy()
    Q[:, 0] *= sx * s
    Q[:, 1] *= sy * s
    if ang:
        ca, sa = math.cos(ang), math.sin(ang)
        x, y = Q[:, 0].copy(), Q[:, 1].copy()
        Q[:, 0], Q[:, 1] = ca * x - sa * y, sa * x + ca * y
    return Q + c + np.array(d, float)


# ===================================================================== 內容快照


class Snap:
    """記下 mob 每個有點的子物件的原始點與不透明度；map / each 從原始值重算，fade 用乘法。
    pieces=True 只取葉子（Text 的每個字），當碎片用。"""

    def __init__(self, mob, pieces=False):
        fam = [m for m in mob.get_family() if m.has_points()]
        if pieces:
            leaf = [m for m in fam if not any(s.has_points() for s in m.get_family()[1:])]
            fam = leaf or fam
        self.mobs = fam
        self.P0 = [m.get_points().copy() for m in fam]
        self.C0 = [(P.min(0) + P.max(0)) / 2 if len(P) else np.zeros(3) for P in self.P0]
        self.op0 = []
        for m in fam:
            if isinstance(m, VMobject):
                self.op0.append((float(m.get_fill_opacity()), float(m.get_stroke_opacity())))
            else:
                self.op0.append(None)
        if fam:
            allp = np.vstack([P for P in self.P0 if len(P)])
            self.lo, self.hi = allp.min(0), allp.max(0)
        else:
            self.lo, self.hi = _p(-1, -1), _p(1, 1)
        self.c = (self.lo + self.hi) / 2
        self.w = max(float(self.hi[0] - self.lo[0]), 0.5)
        self.h = max(float(self.hi[1] - self.lo[1]), 0.5)
        self.n = len(fam)

    def map(self, f):
        for m, P in zip(self.mobs, self.P0):
            m.set_points(f(P))

    def each(self, f):
        for i, (m, P, c) in enumerate(zip(self.mobs, self.P0, self.C0)):
            m.set_points(f(i, P, c))

    def reset(self):
        self.map(lambda P: P)
        self.fade(1.0)

    def fade(self, k):
        ks = k if hasattr(k, "__len__") else [k] * self.n
        for m, o, kk in zip(self.mobs, self.op0, ks):
            kk = min(1.0, max(0.0, float(kk)))
            if o is None:
                try:
                    m.set_opacity(kk)
                except Exception:
                    pass
            else:
                m.set_fill(opacity=o[0] * kk, recurse=False)
                m.set_stroke(opacity=o[1] * kk, recurse=False)

    def order(self, key="x"):
        """碎片的排序值（0–1）：x 由左到右、y 由下到上、r 由中心往外。"""
        if not self.n:
            return []
        if key == "x":
            v = [c[0] for c in self.C0]
        elif key == "y":
            v = [c[1] for c in self.C0]
        else:
            v = [float(np.linalg.norm((c - self.c)[:2])) for c in self.C0]
        lo, hi = min(v), max(v)
        return [(x - lo) / (hi - lo) if hi > lo else 0.0 for x in v]


# ===================================================================== 執行器


class _Run:
    def __init__(self, scene, old, new, rt, color, accents, seed):
        self.s = scene
        self.rt = rt
        self.seed = seed
        self.rng = np.random.default_rng(seed)
        try:
            self.bg = rgb_to_hex(scene.camera.background_rgba[:3])
        except Exception:
            self.bg = "#000000"
        self.col = color or self.bg
        self.acc = list(accents or ACCENTS)
        self.old, self.new = old, new
        self.o = old.copy() if old is not None else VGroup()
        self.n = new.copy()
        if old is not None:
            scene.remove(old)
        scene.add(self.o)
        self.d = VGroup()
        self.extra = []

    def a(self, i):
        return self.acc[i % len(self.acc)]

    def play(self, fn, rt=None):
        fn(0.0)
        self.s.play(UpdateFromAlphaFunc(self.d, lambda m, a: fn(a), run_time=rt or self.rt, rate_func=linear))

    def add_fx(self, *mobs, fixed=True):
        for m in mobs:
            if fixed:
                m.fix_in_frame()
            m.set_z_index(Z)
            self.extra.append(m)
        self.s.add(*mobs)

    def rm_fx(self, *mobs):
        self.s.remove(*mobs)

    def swap(self):
        self.s.remove(self.o)
        self.s.add(self.n)
        for m in self.extra:
            if m in self.s.mobjects:
                self.s.add(m)                         # 遮板保持在最上面

    def both(self):
        self.s.add(self.n)

    def done(self):
        self.s.remove(self.o, self.n, self.d, *self.extra)
        self.s.add(self.new)


def _cover(T, build, upd, rt=None, hold=0.0):
    """遮板轉場：upd(g, s)，s 從 0（沒遮）到 1（全遮）到 2（又全露出）。中間換內容。"""
    rt = rt or T.rt
    g = build()
    upd(g, 0.0)
    T.add_fx(g)
    T.play(lambda a: upd(g, a), rt / 2)
    T.swap()
    if hold:
        T.s.wait(hold)
    T.play(lambda a: upd(g, 1 + a), rt / 2)
    T.rm_fx(g)


def _cover_eased(s):
    """關上時 0→1、打開時 1→2，都用 eio。"""
    return eio(s) if s <= 1 else 1 + eio(s - 1)


def _closing(s):
    """遮住的程度：關上時增加，打開時減少（對稱的遮板用）。"""
    return eio(s) if s <= 1 else eio(2 - s)


# ===================================================================== 登錄

TRANSITIONS = []          # [(編號, 名稱, 中文, 類別, 函數, 預設秒數)]
_BY = {}
FAMILIES = ["擦除", "遮板", "光圈", "推移", "縮放", "翻轉", "溶解", "粒子", "扭曲", "故障"]


def _tr(num, key, zh, rt=1.2):
    def deco(f):
        fam = FAMILIES[(num - 1) // 10]
        entry = (num, key, zh, fam, f, rt)
        TRANSITIONS.append(entry)
        _BY[key] = entry
        _BY[num] = entry
        return f
    return deco


# ===================================================================== 1–10 擦除

def _wipe(T, d, edge=True):
    d = np.array([d[0], d[1], 0.0], float)
    d /= np.linalg.norm(d)
    diag = abs(d[0]) > 1e-6 and abs(d[1]) > 1e-6
    ang = math.atan2(d[1], d[0])
    L = 2 * DIAG + 0.4 if diag else (W + 0.4 if abs(d[0]) > 0.5 else H + 0.4)
    side = 2 * DIAG + 0.4 if diag else (H + 0.4 if abs(d[0]) > 0.5 else W + 0.4)
    bar = 0.16

    def build():
        return VGroup(shape(color=T.a(0)), shape(color=T.col), shape(color=T.a(1)))

    def upd(g, s):
        p = _cover_eased(s)
        c = d * (p - 1) * L
        set_poly(g[1], rot_rect(c, L, side, ang))
        lead = c + d * (L / 2 + bar / 2)
        trail = c - d * (L / 2 + bar / 2)
        set_poly(g[2], rot_rect(lead, bar, side, ang) if edge else [])
        set_poly(g[0], rot_rect(trail, bar, side, ang) if edge else [])
    _cover(T, build, upd)


@_tr(1, "wipe_lr", "由左擦入")
def _t1(T):
    _wipe(T, (1, 0))


@_tr(2, "wipe_rl", "由右擦入")
def _t2(T):
    _wipe(T, (-1, 0))


@_tr(3, "wipe_up", "由下擦上")
def _t3(T):
    _wipe(T, (0, 1))


@_tr(4, "wipe_down", "由上擦下")
def _t4(T):
    _wipe(T, (0, -1))


@_tr(5, "wipe_diag", "斜向擦入")
def _t5(T):
    _wipe(T, (1, -0.62))


def _doors(T, horizontal=True):
    def build():
        return VGroup(shape(color=T.col), shape(color=T.col), shape(color=T.a(0)), shape(color=T.a(0)))

    def upd(g, s):
        c = _closing(s)
        e = 0.08
        if horizontal:
            x = -HW + HW * c
            set_poly(g[0], rect_pts(-HW - 0.2, -HH - 0.2, x, HH + 0.2))
            set_poly(g[1], rect_pts(-x, -HH - 0.2, HW + 0.2, HH + 0.2))
            set_poly(g[2], rect_pts(x - e, -HH - 0.2, x, HH + 0.2) if c > 0.01 else [])
            set_poly(g[3], rect_pts(-x, -HH - 0.2, -x + e, HH + 0.2) if c > 0.01 else [])
        else:
            y = -HH + HH * c
            set_poly(g[0], rect_pts(-HW - 0.2, -HH - 0.2, HW + 0.2, y))
            set_poly(g[1], rect_pts(-HW - 0.2, -y, HW + 0.2, HH + 0.2))
            set_poly(g[2], rect_pts(-HW - 0.2, y - e, HW + 0.2, y) if c > 0.01 else [])
            set_poly(g[3], rect_pts(-HW - 0.2, -y, HW + 0.2, -y + e) if c > 0.01 else [])
    _cover(T, build, upd)


@_tr(6, "barn_h", "左右對開門")
def _t6(T):
    _doors(T, True)


@_tr(7, "barn_v", "上下對開門")
def _t7(T):
    _doors(T, False)


@_tr(8, "letterbox", "寬銀幕黑邊", 1.6)
def _t8(T):
    def build():
        return VGroup(shape(color=T.col), shape(color=T.col), shape(color=T.a(1)), shape(color=T.a(1)))

    def amount(s):
        if s <= 1:
            return 0.13 * eio(seg(s, 0, 0.45)) + 0.87 * ein(seg(s, 0.55, 1))
        s = 2 - s
        return 0.13 * eio(seg(s, 0, 0.45)) + 0.87 * ein(seg(s, 0.55, 1))

    def upd(g, s):
        c = amount(s)
        y = HH - HH * c
        set_poly(g[0], rect_pts(-HW - 0.2, y, HW + 0.2, HH + 0.2))
        set_poly(g[1], rect_pts(-HW - 0.2, -HH - 0.2, HW + 0.2, -y))
        e = 0.05 if c > 0.01 else 0
        set_poly(g[2], rect_pts(-HW - 0.2, y - e, HW + 0.2, y) if e else [])
        set_poly(g[3], rect_pts(-HW - 0.2, -y, HW + 0.2, -y + e) if e else [])
    _cover(T, build, upd)


@_tr(9, "clock", "時鐘擦除", 1.4)
def _t9(T):
    R = DIAG + 0.5

    def wedge(a0, a1):
        if abs(a1 - a0) < 1e-3:
            return []
        n = max(3, int(abs(a1 - a0) / 0.05))
        return [_p(0, 0)] + [_p(R * math.cos(t), R * math.sin(t)) for t in np.linspace(a0, a1, n)]

    def build():
        return VGroup(shape(color=T.col), shape(color=T.a(0), opacity=0.0, stroke=T.a(0), width=8))

    def upd(g, s):
        top = PI / 2
        if s <= 1:
            p = eio(s)
            a0, a1 = top - TAU * p, top
        else:
            p = eio(s - 1)
            a0, a1 = top - TAU, top - TAU * p
        set_poly(g[0], wedge(a0, a1))
        hand = top - TAU * (eio(s) if s <= 1 else eio(s - 1))
        g[1].set_points_as_corners([_p(0, 0), _p(R * math.cos(hand), R * math.sin(hand))])
        g[1].set_stroke(opacity=1.0 if 0.002 < (s % 1) < 0.998 else 0.0)
    _cover(T, build, upd)


@_tr(10, "wave_wipe", "波浪擦除", 1.4)
def _t10(T):
    A, k = 0.55, 2.1

    def edge(x0, ph):
        return [_p(x0 + A * math.sin(k * y + ph), y) for y in np.linspace(-HH - 0.2, HH + 0.2, 60)]

    def build():
        return VGroup(shape(color=T.a(3)), shape(color=T.col))

    def upd(g, s):
        if s <= 1:
            x0 = -HW - 1 - A + (W + 2 + 2 * A) * eio(s)
            e = edge(x0, 6 * s)
            e2 = edge(x0 + 0.35, 6 * s)
            set_poly(g[1], [_p(-HW - 2, -HH - 0.2)] + e + [_p(-HW - 2, HH + 0.2)])
            set_poly(g[0], [_p(-HW - 2, -HH - 0.2)] + e2 + [_p(-HW - 2, HH + 0.2)])
        else:
            x1 = -HW - 1 - A + (W + 2 + 2 * A) * eio(s - 1)
            e = edge(x1, 6 * s)
            e2 = edge(x1 - 0.35, 6 * s)
            set_poly(g[1], [_p(HW + 2, -HH - 0.2), _p(HW + 2, HH + 0.2)] + e[::-1])
            set_poly(g[0], [_p(HW + 2, -HH - 0.2), _p(HW + 2, HH + 0.2)] + e2[::-1])
    _cover(T, build, upd)


# ===================================================================== 11–20 遮板與格子

def _strips(T, n, vertical=False, ang=None, lag=0.35, colors=None):
    """n 條帶子同時（稍微錯開）關上、再往同方向打開。"""
    if ang is not None:
        thick = 2 * DIAG / n

        def strip(i, f0, f1):              # 帶子在法向的 [f0, f1] 部分（0–1）
            v = np.array([-math.sin(ang), math.cos(ang), 0])
            base = -DIAG + i * thick
            a0, a1 = base + thick * f0, base + thick * f1
            return rot_rect(v * (a0 + a1) / 2, 2 * DIAG + 0.4, max(a1 - a0, 0), ang)
    elif vertical:
        thick = W / n

        def strip(i, f0, f1):
            x = -HW + i * thick
            return rect_pts(x + thick * f0, -HH - 0.2, x + thick * f1 + 0.01, HH + 0.2)
    else:
        thick = H / n

        def strip(i, f0, f1):
            y = HH - i * thick
            return rect_pts(-HW - 0.2, y - thick * f1 - 0.01, HW + 0.2, y - thick * f0)

    colors = colors or [T.a(i) for i in range(n)]

    def build():
        return VGroup(*[shape(color=colors[i % len(colors)]) for i in range(n)])

    def upd(g, s):
        for i, m in enumerate(g):
            t0 = lag * i / max(n - 1, 1)
            if s <= 1:
                p = eio(seg(s, t0, t0 + 1 - lag))
                set_poly(m, strip(i, 0, p) if p > 1e-3 else [])
            else:
                p = eio(seg(s - 1, t0, t0 + 1 - lag))
                set_poly(m, strip(i, p, 1) if p < 1 - 1e-3 else [])
    _cover(T, build, upd)


@_tr(11, "blinds_h", "橫向百葉窗")
def _t11(T):
    _strips(T, 8)


@_tr(12, "blinds_v", "直向百葉窗")
def _t12(T):
    _strips(T, 10, vertical=True)


@_tr(13, "blinds_diag", "斜向百葉窗")
def _t13(T):
    _strips(T, 12, ang=-0.6)


@_tr(14, "bars_stagger", "錯落長條", 1.4)
def _t14(T):
    n = 12
    bw = W / n
    order = T.rng.permutation(n) / (n - 1) * 0.45

    def build():
        return VGroup(*[shape(color=T.a(i)) for i in range(n)], *[shape(color="#FFFFFF") for i in range(n)])

    def upd(g, s):
        for i in range(n):
            x0 = -HW + i * bw
            t0 = order[i]
            if s <= 1:
                y = HH + 0.2 - (H + 0.4) * eio(seg(s, t0, t0 + 0.55))
                set_poly(g[i], rect_pts(x0, y, x0 + bw + 0.01, HH + 0.2) if y < HH + 0.15 else [])
                cap = y
            else:
                y = HH + 0.2 - (H + 0.4) * eio(seg(s - 1, t0, t0 + 0.55))
                set_poly(g[i], rect_pts(x0, -HH - 0.2, x0 + bw + 0.01, y) if y > -HH - 0.15 else [])
                cap = y
            vis = -HH - 0.1 < cap < HH + 0.1
            set_poly(g[n + i], rect_pts(x0, cap - 0.12, x0 + bw + 0.01, cap) if vis else [])
    _cover(T, build, upd)


@_tr(15, "color_stack", "彩色疊板", 1.5)
def _t15(T):
    cols = [T.a(0), T.a(2), T.col]

    def build():
        return VGroup(*[shape(color=c) for c in cols])

    def upd(g, s):
        for k, m in enumerate(g):
            if s <= 1:
                t0 = 0.17 * k
                x = -W - 0.4 + (W + 0.4) * eio(seg(s, t0, t0 + 0.66))
            else:
                t0 = 0.17 * (2 - k)
                x = (W + 0.4) * eio(seg(s - 1, t0, t0 + 0.66))
            set_poly(m, rect_pts(x - HW - 0.2, -HH - 0.2, x + HW + 0.2, HH + 0.2))
    _cover(T, build, upd)


def _cells(T, cells, t_close, t_open, dur=0.35, colors=None, spin=0.0):
    """格子遮板：cells = [(中心, 單位形狀點)]；每格在 t_close[i] 開始長大、在 t_open[i] 開始縮小。"""
    colors = colors or [T.col] * len(cells)

    def build():
        return VGroup(*[shape(color=c) for c in colors])

    def upd(g, s):
        for i, (m, (c, unit)) in enumerate(zip(g, cells)):
            if s <= 1:
                k = eout(seg(s, t_close[i], t_close[i] + dur))
            else:
                k = 1 - ein(seg(s - 1, t_open[i], t_open[i] + dur))
            if k < 1e-3:
                set_poly(m, [])
                continue
            ang = spin * (1 - k)
            pts = [c + rotate_pts(np.array([u * k]), np.zeros(3), ang)[0] for u in unit]
            set_poly(m, pts)
    _cover(T, build, upd)


def _grid(nx, ny):
    cw, ch = W / nx, H / ny
    cells = []
    for j in range(ny):
        for i in range(nx):
            c = _p(-HW + (i + 0.5) * cw, -HH + (j + 0.5) * ch)
            e = 0.51
            cells.append((c, [_p(-cw * e, -ch * e), _p(cw * e, -ch * e), _p(cw * e, ch * e), _p(-cw * e, ch * e)], i, j))
    return cells


@_tr(16, "checker", "棋盤格", 1.3)
def _t16(T):
    g = _grid(8, 5)
    tc = [0.0 if (i + j) % 2 == 0 else 0.45 for _, _, i, j in g]
    _cells(T, [(c, u) for c, u, _, _ in g], tc, tc, dur=0.55, colors=[T.a(0) if (i + j) % 2 else T.a(3) for _, _, i, j in g])


@_tr(17, "tiles_random", "隨機方塊", 1.3)
def _t17(T):
    g = _grid(12, 7)
    tc = list(T.rng.random(len(g)) * 0.65)
    to = list(T.rng.random(len(g)) * 0.65)
    _cells(T, [(c, u) for c, u, _, _ in g], tc, to, colors=[T.a(int(k)) for k in T.rng.integers(0, 5, len(g))])


@_tr(18, "tiles_diag", "對角方塊波", 1.3)
def _t18(T):
    nx, ny = 12, 7
    g = _grid(nx, ny)
    tc = [0.62 * (i + (ny - 1 - j)) / (nx + ny - 2) for _, _, i, j in g]
    _cells(T, [(c, u) for c, u, _, _ in g], tc, tc, colors=[T.a((i + j) // 2) for _, _, i, j in g], spin=1.2)


@_tr(19, "tiles_spiral", "螺旋方塊", 1.5)
def _t19(T):
    nx, ny = 10, 6
    g = _grid(nx, ny)
    idx = {}
    x0, y0, x1, y1, k = 0, 0, nx - 1, ny - 1, 0
    while x0 <= x1 and y0 <= y1:
        for i in range(x0, x1 + 1):
            idx.setdefault((i, y1), k)
            k += 1
        for j in range(y1 - 1, y0 - 1, -1):
            idx.setdefault((x1, j), k)
            k += 1
        for i in range(x1 - 1, x0 - 1, -1):
            idx.setdefault((i, y0), k)
            k += 1
        for j in range(y0 + 1, y1):
            idx.setdefault((x0, j), k)
            k += 1
        x0, y0, x1, y1 = x0 + 1, y0 + 1, x1 - 1, y1 - 1
    tot = max(idx.values())
    tc = [0.7 * idx[(i, j)] / tot for _, _, i, j in g]
    _cells(T, [(c, u) for c, u, _, _ in g], tc, tc, dur=0.3,
           colors=[interpolate_color(T.a(0), T.a(4), t / 0.7) for t in tc])


@_tr(20, "hex_tiles", "六角磚", 1.4)
def _t20(T):
    r = 0.78
    dx, dy = math.sqrt(3) * r, 1.5 * r
    unit = [p * 1.04 for p in regular(6, r, PI / 6)]
    cells, tc = [], []
    j = 0
    y = -HH - dy
    while y < HH + dy:
        x = -HW - dx + (dx / 2 if j % 2 else 0)
        while x < HW + dx:
            cells.append((_p(x, y), unit))
            tc.append(0.62 * ((x + HW) / W * 0.75 + hash01(x, y) * 0.25))
            x += dx
        y += dy
        j += 1
    tc = [min(max(t, 0), 0.65) for t in tc]
    _cells(T, cells, tc, tc, colors=[T.a(int(hash01(i, 3) * 5)) for i in range(len(cells))], spin=1.0)


# ===================================================================== 21–30 光圈

def _iris(T, unit, spin=0.0, outline=True):
    unit = unit_shape(unit)
    R = DIAG + 0.4

    def build():
        return VGroup(shape(color=T.col), shape(color=T.a(0), opacity=0.0, stroke=T.a(0), width=10 if outline else 0))

    def upd(g, s):
        if s <= 1:                                     # 關上：洞從滿畫面縮到 0
            r = R * (1 - eio(s))
            ang = spin * s
        else:                                          # 打開：洞從 0 長到滿畫面
            r = R * eio(s - 1)
            ang = -spin * (2 - s)
        pts = [rotate_pts(np.array([u * r]), np.zeros(3), ang)[0] for u in unit]
        set_poly(g[0], SCREEN, holes=[pts] if r > 1e-3 else [])
        if outline and 1e-3 < r < R * 0.98:
            g[1].set_points_as_corners(list(pts) + [pts[0]])
            g[1].set_stroke(opacity=1)
        else:
            g[1].set_stroke(opacity=0)
    _cover(T, build, upd)


@_tr(21, "iris_circle", "圓形光圈")
def _t21(T):
    _iris(T, circle_pts(1, 96))


@_tr(22, "iris_square", "方形光圈")
def _t22(T):
    _iris(T, regular(4, 1, PI / 4), spin=PI / 2)


@_tr(23, "iris_diamond", "菱形光圈")
def _t23(T):
    _iris(T, [_p(1.25, 0), _p(0, 1), _p(-1.25, 0), _p(0, -1)])


@_tr(24, "iris_star", "星形光圈", 1.4)
def _t24(T):
    _iris(T, star(5, 1, 0.45), spin=1.2)


@_tr(25, "iris_heart", "心形光圈", 1.4)
def _t25(T):
    _iris(T, heart())


@_tr(26, "iris_hex", "六角光圈")
def _t26(T):
    _iris(T, regular(6, 1, 0), spin=PI / 3)


@_tr(27, "iris_triangle", "三角光圈")
def _t27(T):
    _iris(T, regular(3, 1, PI / 2), spin=2 * PI / 3)


@_tr(28, "rings", "同心圓環", 1.5)
def _t28(T):
    k = 6
    R = DIAG + 0.4

    def build():
        g = VGroup(*[shape(color=T.a(i) if i < k - 1 else T.col) for i in range(k)])
        g.add(*[shape(color=T.a(i), opacity=0.0, stroke=T.a(i), width=12) for i in range(3)])
        return g

    def upd(g, s):
        if s <= 1:
            for i in range(k):
                t0 = 0.1 * i
                r = R * eio(seg(s, t0, t0 + 0.5))
                set_poly(g[i], circle_pts(r) if r > 1e-3 else [])
            for i in range(3):
                g[k + i].set_stroke(opacity=0)
        else:
            for i in range(k - 1):
                set_poly(g[i], [])
            r = R * eio(s - 1)
            set_poly(g[k - 1], SCREEN, holes=[circle_pts(r)] if r > 1e-3 else [])
            for i in range(3):
                rr = r * (1 + 0.12 * (i + 1))
                if 1e-3 < r and rr < R:
                    g[k + i].set_points_as_corners(circle_pts(rr) + [circle_pts(rr)[0]])
                    g[k + i].set_stroke(opacity=1 - 0.3 * i)
                else:
                    g[k + i].set_stroke(opacity=0)
    _cover(T, build, upd)


@_tr(29, "ink_drops", "墨滴", 1.6)
def _t29(T):
    n = 10
    cs = [_p(T.rng.uniform(-HW, HW), T.rng.uniform(-HH, HH)) for _ in range(n)]
    Rs = T.rng.uniform(0.35, 0.6, n) * W
    t0 = np.sort(T.rng.uniform(0, 0.45, n))
    cols = [T.a(i) for i in range(n)]

    def build():
        return VGroup(*[shape(color=c) for c in cols], shape(color=T.col, opacity=0))

    def upd(g, s):
        for i in range(n):
            if s <= 1:
                r = Rs[i] * eout(seg(s, t0[i], t0[i] + 0.55))
            else:
                j = n - 1 - i
                r = Rs[i] * (1 - ein(seg(s - 1, t0[j] * 0.8, t0[j] * 0.8 + 0.55)))
            set_poly(g[i], circle_pts(r, 48, (cs[i][0], cs[i][1])) if r > 1e-3 else [])
        full = seg(s, 0.85, 1.0) if s <= 1 else 1 - seg(s - 1, 0.0, 0.2)
        set_poly(g[n], SCREEN)
        g[n].set_fill(opacity=full)
    _cover(T, build, upd)


@_tr(30, "bubbles", "泡泡", 1.6)
def _t30(T):
    n = 36
    xs = T.rng.uniform(-HW, HW, n)
    rs = T.rng.uniform(0.15, 0.55, n)
    ph = T.rng.uniform(0, 1, n)

    def build():
        return VGroup(shape(color=T.col), *[shape(color=T.a(i), opacity=0.85) for i in range(n)])

    def upd(g, s):
        if s <= 1:
            top = -HH - 0.3 + (H + 0.6) * eio(s)
            set_poly(g[0], rect_pts(-HW - 0.2, -HH - 0.2, HW + 0.2, top))
            front = top
        else:
            bot = -HH - 0.3 + (H + 0.6) * eio(s - 1)
            set_poly(g[0], rect_pts(-HW - 0.2, bot, HW + 0.2, HH + 0.2))
            front = bot
        for i in range(n):
            y = front + (0.2 + 2.2 * ((ph[i] + 1.6 * (s % 1)) % 1)) * (1 if s <= 1 else -1)
            vis = (0.02 < s < 0.98) or (1.02 < s < 1.98)
            r = rs[i] * (0.6 + 0.4 * math.sin(PI * (s % 1)))
            set_poly(g[1 + i], circle_pts(r, 24, (xs[i], y)) if vis and -HH - 1 < y < HH + 1 else [])
    _cover(T, build, upd)


# ===================================================================== 31–40 推移

def _push(T, d, ease=eio, dist=None):
    d = np.array(d, float)
    dist = dist or (W if abs(d[0]) > 0.5 else H)
    so, sn = Snap(T.o), Snap(T.n)

    def fn(a):
        p = ease(a)
        so.map(lambda P: P + d * dist * p)
        sn.map(lambda P: P - d * dist * (1 - p))
    fn(0)
    T.both()
    T.play(fn)


@_tr(31, "push_left", "向左推")
def _t31(T):
    _push(T, (-1, 0, 0))


@_tr(32, "push_right", "向右推")
def _t32(T):
    _push(T, (1, 0, 0))


@_tr(33, "push_up", "向上推")
def _t33(T):
    _push(T, (0, 1, 0))


@_tr(34, "push_down", "向下推")
def _t34(T):
    _push(T, (0, -1, 0))


def _panel(T, mob):
    """和頁面一起動的不透明底板（背景色），讓滑動的頁面蓋得住底下那一頁。"""
    c = T.s.frame.get_center()
    return shape(rect_pts(c[0] - HW - 0.05, c[1] - HH - 0.05, c[0] + HW + 0.05, c[1] + HH + 0.05), color=T.bg)


@_tr(35, "slide_over", "新頁蓋上")
def _t35(T):
    pn = _panel(T, T.n)
    so, sn = Snap(T.o), Snap(VGroup(pn, T.n))
    T.extra.append(pn)
    sh = shape(rect_pts(-HW, -HH, HW, HH), color="#000000", opacity=0)

    def fn(a):
        p = eio(a)
        so.map(lambda P: aff(P, so.c, s=1 - 0.08 * p, d=(-0.25 * W * p, 0, 0)))
        so.fade(1 - 0.6 * p)
        sn.map(lambda P: P + np.array([W * (1 - p), 0, 0]))
        set_poly(sh, rect_pts(HW - 0.4 + W * (1 - p), -HH - 0.2, HW + W * (1 - p), HH + 0.2))
        sh.set_fill(opacity=0.35 * math.sin(PI * p))
    fn(0)
    T.s.add(sh, pn, T.n)
    T.extra.append(sh)
    T.play(fn)


@_tr(36, "slide_away", "舊頁滑落")
def _t36(T):
    po = _panel(T, T.o)
    T.extra.append(po)
    so, sn = Snap(VGroup(po, T.o)), Snap(T.n)

    def fn(a):
        p = ein(a)
        so.map(lambda P: aff(P, so.c, ang=-0.25 * p, d=(0.6 * p, -1.2 * H * p, 0)))
        q = eout(seg(a, 0.15, 1))
        sn.map(lambda P: aff(P, sn.c, s=0.9 + 0.1 * q))
        sn.fade(q)
    fn(0)
    T.s.add(T.n)
    T.s.add(po, T.o)
    T.play(fn)


@_tr(37, "split_out", "左右裂開")
def _t37(T):
    so, sn = Snap(T.o, pieces=True), Snap(T.n)
    cx = so.c[0]

    def fn(a):
        p = ein(a)
        so.each(lambda i, P, c: P + np.array([(-1 if c[0] < cx else 1) * 0.65 * W * p, 0, 0]))
        q = eout(seg(a, 0.45, 1))
        sn.map(lambda P: aff(P, sn.c, s=1.12 - 0.12 * q))
        sn.fade(q)
    fn(0)
    T.s.add(T.n)
    T.s.add(T.o)
    T.play(fn)


@_tr(38, "carousel", "旋轉木馬", 1.3)
def _t38(T):
    so, sn = Snap(T.o), Snap(T.n)

    def fn(a):
        p = eio(a)
        so.map(lambda P: aff(P, so.c, s=1 - 0.6 * p, d=(-0.8 * W * p, 0.8 * math.sin(PI * p), 0)))
        so.fade(1 - p)
        sn.map(lambda P: aff(P, sn.c, s=0.4 + 0.6 * p, d=(0.8 * W * (1 - p), 0.8 * math.sin(PI * p), 0)))
        sn.fade(p)
    fn(0)
    T.both()
    T.play(fn)


@_tr(39, "elastic_push", "彈性推移", 1.3)
def _t39(T):
    _push(T, (-1, 0, 0), ease=lambda t: back_out(eio(min(1, t * 1.0)), 1.2))


@_tr(40, "whip_pan", "甩鏡", 0.8)
def _t40(T):
    lines = VGroup(*[shape(color="#FFFFFF", opacity=0) for _ in range(28)])
    ys = T.rng.uniform(-HH, HH, 28)
    ls = T.rng.uniform(1.5, 6, 28)
    xs = T.rng.uniform(-HW, HW, 28)
    T.add_fx(lines)
    so, sn = Snap(T.o), Snap(T.n)

    def fn(a):
        p = a * a * (3 - 2 * a)
        p = p * p * (3 - 2 * p)
        so.map(lambda P: P + np.array([-W * 1.1 * p, 0, 0]))
        sn.map(lambda P: P + np.array([W * 1.1 * (1 - p), 0, 0]))
        blur = math.sin(PI * a) ** 2
        so.fade(1 - 0.5 * blur)
        sn.fade(1 - 0.5 * blur)
        for i, m in enumerate(lines):
            x = xs[i] - 30 * a
            x = (x + HW) % W - HW
            set_poly(m, rect_pts(x, ys[i], x + ls[i], ys[i] + 0.03))
            m.set_fill(opacity=0.55 * blur)
    fn(0)
    T.both()
    T.s.add(lines)
    T.play(fn)
    T.rm_fx(lines)


# ===================================================================== 41–50 縮放與旋轉

def _two(T, fo, fn_, simultaneous=True):
    """同時播舊、新兩邊；fo(so, a)、fn_(sn, a) 自己決定時間分配。"""
    so, sn = Snap(T.o), Snap(T.n)

    def fn(a):
        fo(so, a)
        fn_(sn, a)
    fn(0)
    T.both()
    T.play(fn)


@_tr(41, "zoom_through", "穿越放大")
def _t41(T):
    def fo(S, a):
        p = ein(seg(a, 0, 0.65))
        S.map(lambda P: aff(P, S.c, s=1 + 2.6 * p))
        S.fade(1 - seg(a, 0.2, 0.6))

    def fn_(S, a):
        q = eout(seg(a, 0.35, 1))
        S.map(lambda P: aff(P, S.c, s=0.25 + 0.75 * q))
        S.fade(q)
    _two(T, fo, fn_)


@_tr(42, "zoom_back", "後退縮小")
def _t42(T):
    def fo(S, a):
        p = eio(seg(a, 0, 0.65))
        S.map(lambda P: aff(P, S.c, s=1 - 0.8 * p))
        S.fade(1 - seg(a, 0.2, 0.6))

    def fn_(S, a):
        q = eout(seg(a, 0.35, 1))
        S.map(lambda P: aff(P, S.c, s=2.6 - 1.6 * q))
        S.fade(q)
    _two(T, fo, fn_)


@_tr(43, "spin_zoom", "旋轉放大", 1.3)
def _t43(T):
    def fo(S, a):
        p = ein(seg(a, 0, 0.6))
        S.map(lambda P: aff(P, S.c, s=1 + 1.5 * p, ang=PI / 2 * p))
        S.fade(1 - seg(a, 0.15, 0.55))

    def fn_(S, a):
        q = eout(seg(a, 0.4, 1))
        S.map(lambda P: aff(P, S.c, s=0.3 + 0.7 * q, ang=-PI / 2 * (1 - q)))
        S.fade(q)
    _two(T, fo, fn_)


@_tr(44, "point_collapse", "縮成一點", 1.3)
def _t44(T):
    dot = shape(circle_pts(1), color=T.a(1))
    T.add_fx(dot, fixed=False)
    so, sn = Snap(T.o), Snap(T.n)

    def fn(a):
        p = ein(seg(a, 0, 0.42))
        so.map(lambda P: aff(P, so.c, s=max(1 - p, 1e-3)))
        q = back_out(seg(a, 0.55, 1))
        sn.map(lambda P: aff(P, sn.c, s=max(q, 1e-3)))
        r = 0.35 * math.sin(PI * seg(a, 0.35, 0.65))
        set_poly(dot, circle_pts(r, 40, (so.c[0], so.c[1])) if r > 1e-3 else [])
    fn(0)
    T.both()
    T.s.add(dot)
    T.play(fn)
    T.rm_fx(dot)


@_tr(45, "rotate_swap", "九十度翻轉")
def _t45(T):
    def fo(S, a):
        p = ein(seg(a, 0, 0.55))
        S.map(lambda P: aff(P, S.c, s=1 - 0.3 * p, ang=-PI / 2 * p))
        S.fade(1 - p)

    def fn_(S, a):
        q = eout(seg(a, 0.45, 1))
        S.map(lambda P: aff(P, S.c, s=0.7 + 0.3 * q, ang=PI / 2 * (1 - q)))
        S.fade(q)
    _two(T, fo, fn_)


@_tr(46, "roll", "滾動", 1.3)
def _t46(T):
    def fo(S, a):
        p = eio(a)
        dx = -1.1 * W * p
        S.map(lambda P: aff(P, S.c, ang=-dx / max(S.h / 2, 1.0), d=(dx, 0, 0)))

    def fn_(S, a):
        p = eio(a)
        dx = 1.1 * W * (1 - p)
        S.map(lambda P: aff(P, S.c, ang=-dx / max(S.h / 2, 1.0), d=(dx, 0, 0)))
    _two(T, fo, fn_)


def _camera(T, tilt=0.0, zoom=0.12):
    f = T.s.frame
    P0 = f.get_points().copy()                         # 每一格都從原始畫框重算（不用 set_height：本機版本會把高度縮成 0）
    O0 = f.get_orientation()
    c0, h0 = P0[0].copy(), 1.0
    cov = shape(SCREEN, color=T.col, opacity=0)
    T.add_fx(cov)
    so = Snap(T.o)
    sn = Snap(T.n)
    target = so.c

    def place(center, h, ang):
        f.set_points(P0.copy())
        f.set_orientation(O0)
        f.scale(h, about_point=P0[0])
        f.shift(np.array(center) - P0[0])
        if ang:
            f.rotate(ang)

    def first(a):
        p = ein(a)
        place(c0 + (target - c0) * eio(a), h0 * (1 - (1 - zoom) * p), tilt * p)
        cov.set_fill(opacity=seg(a, 0.75, 1.0))

    def second(a):
        p = eout(a)
        place(sn.c + (c0 - sn.c) * eio(a), h0 * (zoom + (1 - zoom) * p), -tilt * (1 - p))
        cov.set_fill(opacity=1 - seg(a, 0.0, 0.25))
    T.play(first, T.rt / 2)
    T.swap()
    T.play(second, T.rt / 2)
    place(c0, h0, 0.0)
    T.rm_fx(cov)


@_tr(47, "camera_dolly", "鏡頭推近", 1.4)
def _t47(T):
    _camera(T, 0.0, 0.12)


@_tr(48, "camera_tilt", "鏡頭旋轉", 1.4)
def _t48(T):
    _camera(T, 0.55, 0.3)


@_tr(49, "swing_out", "盪出", 1.5)
def _t49(T):
    def fo(S, a):
        p = ein(seg(a, 0, 0.6))
        piv = _p(S.lo[0], S.hi[1])
        S.map(lambda P: rotate_pts(P, piv, -1.9 * p) + np.array([0, -2.5 * p * p, 0]))
        S.fade(1 - seg(a, 0.35, 0.6))

    def fn_(S, a):
        q = seg(a, 0.4, 1)
        piv = _p(S.lo[0], S.hi[1])
        ang = 1.2 * (1 - elastic_out(q)) if q > 0 else 1.2
        S.map(lambda P: rotate_pts(P, piv, ang))
        S.fade(seg(a, 0.4, 0.55))
    _two(T, fo, fn_)


@_tr(50, "spiral", "螺旋吸入", 1.4)
def _t50(T):
    def fo(S, a):
        p = ein(seg(a, 0, 0.55))
        ctr = S.c + np.array([1.5 * math.cos(6 * p) * (1 - p), 1.5 * math.sin(6 * p) * (1 - p), 0]) * p
        S.map(lambda P: aff(P, S.c, s=max(1 - p, 1e-3), ang=4 * p, d=ctr - S.c))
        S.fade(1 - seg(a, 0.4, 0.55))

    def fn_(S, a):
        q = eout(seg(a, 0.45, 1))
        S.map(lambda P: aff(P, S.c, s=max(q, 1e-3), ang=-4 * (1 - q)))
        S.fade(seg(a, 0.45, 0.6))
    _two(T, fo, fn_)


# ===================================================================== 51–60 翻轉（假 3D）

@_tr(51, "flip_h", "水平翻牌")
def _t51(T):
    def fo(S, a):
        p = eio(seg(a, 0, 0.5))
        S.map(lambda P: aff(P, S.c, sx=max(math.cos(PI / 2 * p), 1e-3), sy=1 + 0.06 * p))
        S.fade(1 - 0.5 * p if a < 0.5 else 0)

    def fn_(S, a):
        q = eio(seg(a, 0.5, 1))
        S.map(lambda P: aff(P, S.c, sx=max(math.sin(PI / 2 * q), 1e-3), sy=1.06 - 0.06 * q))
        S.fade(0 if a < 0.5 else 0.5 + 0.5 * q)
    _two(T, fo, fn_)


@_tr(52, "flip_v", "垂直翻牌")
def _t52(T):
    def fo(S, a):
        p = eio(seg(a, 0, 0.5))
        S.map(lambda P: aff(P, S.c, sy=max(math.cos(PI / 2 * p), 1e-3), sx=1 + 0.06 * p))
        S.fade(1 - 0.5 * p if a < 0.5 else 0)

    def fn_(S, a):
        q = eio(seg(a, 0.5, 1))
        S.map(lambda P: aff(P, S.c, sy=max(math.sin(PI / 2 * q), 1e-3), sx=1.06 - 0.06 * q))
        S.fade(0 if a < 0.5 else 0.5 + 0.5 * q)
    _two(T, fo, fn_)


@_tr(53, "cube", "立方體轉動", 1.3)
def _t53(T):
    def persp(P, left_anchor, p, outgoing):
        Q = P.copy()
        if outgoing:                                   # 往左邊的稜收：x 壓扁、右側變矮
            u = (Q[:, 0] + HW) / W
            Q[:, 0] = -HW + (Q[:, 0] + HW) * (1 - p)
            Q[:, 1] = Q[:, 1] * (1 - 0.25 * p * u)
        else:                                          # 從右邊的稜展開
            u = (HW - Q[:, 0]) / W
            Q[:, 0] = HW - (HW - Q[:, 0]) * p
            Q[:, 1] = Q[:, 1] * (1 - 0.25 * (1 - p) * u)
        return Q

    def fo(S, a):
        p = eio(a)
        S.map(lambda P: persp(P, True, max(p, 0), True))
        S.fade(1 - 0.7 * p)

    def fn_(S, a):
        q = max(eio(a), 1e-3)
        S.map(lambda P: persp(P, False, q, False))
        S.fade(0.3 + 0.7 * q)
    _two(T, fo, fn_)


@_tr(54, "doors", "雙門打開", 1.3)
def _t54(T):
    so, sn = Snap(T.o, pieces=True), Snap(T.n)
    cx = so.c[0]

    def door(P, c, p):
        Q = P.copy()
        if c[0] < cx:
            u = (Q[:, 0] + HW) / max(cx + HW, 0.5)
            Q[:, 0] = -HW + (Q[:, 0] + HW) * (1 - p)
        else:
            u = (HW - Q[:, 0]) / max(HW - cx, 0.5)
            Q[:, 0] = HW - (HW - Q[:, 0]) * (1 - p)
        Q[:, 1] = Q[:, 1] * (1 + 0.18 * p * u)
        return Q

    def fn(a):
        p = eio(seg(a, 0, 0.6))
        so.each(lambda i, P, c: door(P, c, p))
        so.fade(1 - seg(a, 0.3, 0.6))
        q = eout(seg(a, 0.45, 1))
        sn.map(lambda P: aff(P, sn.c, s=0.82 + 0.18 * q))
        sn.fade(q)
    fn(0)
    T.s.add(T.n)
    T.s.add(T.o)
    T.play(fn)


@_tr(55, "accordion", "手風琴", 1.3)
def _t55(T):
    def fold(S, P, p):
        Q = P.copy()
        Q[:, 0] = S.c[0] + (Q[:, 0] - S.c[0]) * (1 - p)
        Q[:, 1] = Q[:, 1] + 0.45 * p * np.sign(np.sin(5 * (P[:, 0] - S.c[0]))) * np.abs(np.sin(5 * (P[:, 0] - S.c[0])))
        return Q

    def fo(S, a):
        p = ein(seg(a, 0, 0.55))
        S.map(lambda P: fold(S, P, min(p, 0.999)))
        S.fade(1 - seg(a, 0.3, 0.55))

    def fn_(S, a):
        q = eout(seg(a, 0.45, 1))
        S.map(lambda P: fold(S, P, min(1 - q, 0.999)))
        S.fade(seg(a, 0.45, 0.6))
    _two(T, fo, fn_)


@_tr(56, "page_turn", "翻頁", 1.4)
def _t56(T):
    po = _panel(T, T.o)
    T.extra.append(po)
    so, sn = Snap(VGroup(po, T.o)), Snap(T.n)
    L = min(so.lo[0], -HW * 0.95)
    span = max(so.hi[0] - L, 1.0)

    def page(P, th):
        Q = P.copy()
        u = (P[:, 0] - L) / span
        Q[:, 0] = L + (P[:, 0] - L) * math.cos(th)
        Q[:, 1] = so.c[1] + (P[:, 1] - so.c[1]) * (1 + 0.18 * math.sin(th) * u)
        return Q

    def fn(a):
        th = PI * eio(a)
        so.map(lambda P: page(P, th))
        so.fade(1.0 if th < PI / 2 else max(0.0, 1 - 2.5 * (th / PI - 0.5)))
        sn.fade(0.35 + 0.65 * eio(a))
    fn(0)
    T.s.add(T.n)
    T.s.add(po, T.o)
    T.play(fn)


@_tr(57, "tilt_back", "向後倒", 1.3)
def _t57(T):
    def tilt(S, P, th):
        Q = P.copy()
        B = S.lo[1]
        v = (P[:, 1] - B) / S.h
        Q[:, 1] = B + (P[:, 1] - B) * math.cos(th)
        Q[:, 0] = S.c[0] + (P[:, 0] - S.c[0]) * (1 - 0.4 * v * math.sin(th))
        return Q

    def fo(S, a):
        th = 1.45 * ein(seg(a, 0, 0.55))
        S.map(lambda P: tilt(S, P, th))
        S.fade(1 - seg(a, 0.3, 0.55))

    def fn_(S, a):
        q = seg(a, 0.45, 1)
        th = 1.45 * (1 - back_out(q, 1.2)) if q > 0 else 1.45
        S.map(lambda P: tilt(S, P, max(min(th, 1.5), -0.3)))
        S.fade(seg(a, 0.45, 0.6))
    _two(T, fo, fn_)


@_tr(58, "venetian_flip", "翻板", 1.4)
def _t58(T):
    n = 9
    sw = W / n

    def build():
        return VGroup(*[shape(color=T.a(0)) for _ in range(n)])

    def upd(g, s):
        for i, m in enumerate(g):
            t0 = 0.4 * i / (n - 1)
            if s <= 1:
                ph = seg(s, t0, t0 + 0.6)
                w = sw * math.sin(PI / 2 * eio(ph))
                col = interpolate_color(T.a(0), T.col, eio(ph))
            else:
                ph = seg(s - 1, t0, t0 + 0.6)
                w = sw * math.cos(PI / 2 * eio(ph))
                col = interpolate_color(T.col, T.a(3), eio(ph))
            cx = -HW + (i + 0.5) * sw
            set_poly(m, rect_pts(cx - w / 2 - 0.005, -HH - 0.2, cx + w / 2 + 0.005, HH + 0.2) if w > 1e-3 else [])
            m.set_fill(col, 1)
    _cover(T, build, upd)


@_tr(59, "domino", "骨牌", 1.5)
def _t59(T):
    n = 10
    sw = W / n

    def build():
        return VGroup(*[shape(color=T.col if i % 2 else T.a(2)) for i in range(n)])

    def upd(g, s):
        for i, m in enumerate(g):
            x0 = -HW + i * sw
            r = rect_pts(x0 - 0.005, -HH - 0.2, x0 + sw + 0.005, HH + 0.2)
            if s <= 1:
                t0 = 0.45 * i / (n - 1)
                ang = PI / 2 * (1 - eout(seg(s, t0, t0 + 0.55)))
                pts = [rotate_pts(np.array([p]), _p(x0, -HH - 0.2), ang)[0] for p in r]
                set_poly(m, pts if ang < PI / 2 - 1e-3 else [])
            else:
                t0 = 0.45 * i / (n - 1)
                ang = -PI / 2 * ein(seg(s - 1, t0, t0 + 0.55))
                pts = [rotate_pts(np.array([p]), _p(x0 + sw, -HH - 0.2), ang)[0] for p in r]
                set_poly(m, pts if ang > -PI / 2 + 1e-3 else [])
            m.set_fill(T.col if (s > 1 or i % 2) else T.a(2), 1)
    _cover(T, build, upd)


@_tr(60, "fold_corner", "摺角", 1.4)
def _t60(T):
    nrm = np.array([1.0, -1.0]) / math.sqrt(2)
    K = (HW + HH) / math.sqrt(2) + 0.3

    def reflect(pts, k):
        out = []
        for p in pts:
            d = float(np.dot(p[:2], nrm)) - k
            out.append(p - 2 * d * np.array([nrm[0], nrm[1], 0]))
        return out

    def build():
        return VGroup(shape(color=T.col), shape(color=T.a(1)), shape(color="#000000", opacity=0.25))

    def upd(g, s):
        if s <= 1:
            k = K - 2 * K * eio(s)                    # 遮住 dot(p, n) >= k 的部分（從右下角往左上長）
            cov = clip_half(SCREEN, -nrm, -k)
            band = clip_half(cov, nrm, k + 2.5) if cov else []
            flap = reflect(band, k) if band else []
            set_poly(g[0], cov)
            set_poly(g[1], flap if 0.01 < s < 0.99 else [])
            set_poly(g[2], [p + _p(0.12, -0.12) for p in flap] if 0.01 < s < 0.99 else [])
        else:
            k = K - 2 * K * eio(s - 1)                # 露出 dot(p, n) >= k 的部分
            cov = clip_half(SCREEN, nrm, k)
            rev = clip_half(SCREEN, -nrm, -k)
            band = clip_half(rev, nrm, k + 2.5) if rev else []
            flap = reflect(band, k) if band else []
            set_poly(g[0], cov)
            set_poly(g[1], flap if 0.01 < s - 1 < 0.99 else [])
            set_poly(g[2], [p + _p(-0.12, 0.12) for p in flap] if 0.01 < s - 1 < 0.99 else [])
    _cover(T, build, upd)


# ===================================================================== 61–70 溶解與色彩

@_tr(61, "crossfade", "交叉溶解", 1.0)
def _t61(T):
    so, sn = Snap(T.o), Snap(T.n)

    def fn(a):
        so.fade(1 - eio(a))
        sn.fade(eio(a))
    fn(0)
    T.both()
    T.play(fn)


def _dip(T, color, curve=eio):
    def build():
        return shape(SCREEN, color=color, opacity=0)

    def upd(g, s):
        g.set_fill(opacity=curve(s) if s <= 1 else 1 - curve(s - 1))
    _cover(T, build, upd)


@_tr(62, "fade_black", "淡出黑", 1.4)
def _t62(T):
    _dip(T, "#000000")


@_tr(63, "fade_white", "淡出白", 1.2)
def _t63(T):
    _dip(T, "#FFFFFF")


@_tr(64, "fade_color", "淡出彩色", 1.2)
def _t64(T):
    _dip(T, T.a(4))


@_tr(65, "pixel_dissolve", "像素溶解", 1.3)
def _t65(T):
    nx, ny = 24, 14
    cw, ch = W / nx, H / ny
    rc = T.rng.random(nx * ny)
    ro = T.rng.random(nx * ny)

    def build():
        g = VGroup()
        for j in range(ny):
            for i in range(nx):
                x, y = -HW + i * cw, -HH + j * ch
                g.add(shape(rect_pts(x - 0.005, y - 0.005, x + cw + 0.005, y + ch + 0.005), color=T.col, opacity=0))
        return g

    def upd(g, s):
        for k, m in enumerate(g):
            on = (s * 1.05 > rc[k]) if s <= 1 else (s - 1 < ro[k] * 0.95)
            m.set_fill(opacity=1.0 if on else 0.0)
    _cover(T, build, upd)


@_tr(66, "stagger_fade", "逐件淡出", 1.4)
def _t66(T):
    so, sn = Snap(T.o, pieces=True), Snap(T.n, pieces=True)
    oo, on = so.order("x"), sn.order("x")

    def fn(a):
        ko = [1 - eio(seg(a, 0.45 * o, 0.45 * o + 0.25)) for o in oo]
        so.each(lambda i, P, c: P + np.array([0, 0.35 * (1 - ko[i]), 0]))
        so.fade(ko)
        kn = [eout(seg(a, 0.35 + 0.4 * o, 0.35 + 0.4 * o + 0.25)) for o in on]
        sn.each(lambda i, P, c: P + np.array([0, -0.35 * (1 - kn[i]), 0]))
        sn.fade(kn)
    fn(0)
    T.both()
    T.play(fn)


@_tr(67, "soft_sweep", "柔光帶", 1.4)
def _t67(T):
    n = 14
    band = 2.2

    def build():
        glow = [interpolate_color(T.a(1), "#FFFFFF", 0.35)] * (2 * n)      # 光帶用亮色，底色和背景同色時也看得見
        return VGroup(shape(color=T.col), *[shape(color=glow[i], opacity=0) for i in range(2 * n)])

    def upd(g, s):
        x = -HW - band - 0.2 + (W + 2 * band + 0.4) * eio(s % 1 if s < 2 else 1)
        if s <= 1:
            set_poly(g[0], rect_pts(-HW - 0.2, -HH - 0.2, x, HH + 0.2))
            lead = [(x + band * k / n, 0.85 * math.sin(PI * (k + 0.5) / n)) for k in range(n)]
            trail = []
        else:
            set_poly(g[0], rect_pts(x, -HH - 0.2, HW + 0.2, HH + 0.2))
            trail = [(x - band * (k + 1) / n, 0.85 * math.sin(PI * (k + 0.5) / n)) for k in range(n)]
            lead = []
        for k in range(n):
            m = g[1 + k]
            if lead:
                x0, op = lead[k]
                set_poly(m, rect_pts(x0, -HH - 0.2, x0 + band / n + 0.003, HH + 0.2))
                m.set_fill(opacity=op)
            else:
                set_poly(m, [])
            m2 = g[1 + n + k]
            if trail:
                x0, op = trail[k]
                set_poly(m2, rect_pts(x0, -HH - 0.2, x0 + band / n + 0.003, HH + 0.2))
                m2.set_fill(opacity=op)
            else:
                set_poly(m2, [])
    _cover(T, build, upd)


@_tr(68, "flash_cut", "閃光硬切", 0.9)
def _t68(T):
    def build():
        return shape(SCREEN, color="#FFFFFF", opacity=0)

    def upd(g, s):
        g.set_fill(opacity=(seg(s, 0.8, 1.0)) if s <= 1 else (1 - eout(seg(s - 1, 0, 1))))
    sn = Snap(T.n)
    _cover(T, build, upd)
    sn.reset()


@_tr(69, "color_wash", "色洗", 1.3)
def _t69(T):
    def build():
        return shape(SCREEN, color=T.a(0), opacity=0)

    def upd(g, s):
        if s <= 1:
            g.set_fill(interpolate_color(T.a(0), T.a(3), eio(s)), 0.95 * eio(s))
        else:
            g.set_fill(interpolate_color(T.a(3), T.a(2), eio(s - 1)), 0.95 * (1 - eio(s - 1)))
        if abs(s - 1) < 1e-6:
            g.set_fill(opacity=1)
    _cover(T, build, upd)


@_tr(70, "strobe", "頻閃", 1.0)
def _t70(T):
    def build():
        return shape(SCREEN, color=T.col, opacity=0)

    def upd(g, s):
        k = int(s * 7)
        on = k % 2 == 1 or abs(s - 1) < 0.08
        g.set_fill(T.a(k) if k % 4 == 3 else ("#FFFFFF" if k % 4 == 1 else T.col), 1.0 if on else 0.0)
    _cover(T, build, upd)


# ===================================================================== 71–80 粒子

def _shards(T, S, n=40):
    """碎片太少時，在內容的方框裡撒三角碎片（顏色取內容的主色）。"""
    try:
        col = S.mobs[0].get_color() if S.n else T.a(0)
    except Exception:
        col = T.a(0)
    g = VGroup()
    for _ in range(n):
        c = _p(T.rng.uniform(S.lo[0], S.hi[0]), T.rng.uniform(S.lo[1], S.hi[1]))
        r = T.rng.uniform(0.12, 0.35)
        a0 = T.rng.uniform(0, TAU)
        g.add(shape([c + _p(r * math.cos(a0 + k * TAU / 3 + T.rng.uniform(-0.4, 0.4)),
                            r * math.sin(a0 + k * TAU / 3 + T.rng.uniform(-0.4, 0.4))) for k in range(3)], color=col))
    return g


def _pieces_or_shards(T, mob):
    S = Snap(mob, pieces=True)
    if S.n >= 10:
        return S, None
    sh = _shards(T, S)
    return Snap(sh, pieces=True), sh


@_tr(71, "shatter", "碎裂", 1.4)
def _t71(T):
    so, extra = _pieces_or_shards(T, T.o)
    full = Snap(T.o)
    sn = Snap(T.n)
    rng = T.rng
    vel = [((c - so.c) * rng.uniform(0.8, 1.6) + _p(rng.uniform(-1, 1), rng.uniform(0, 2))) for c in so.C0]
    spin = rng.uniform(-6, 6, so.n)
    if extra is not None:
        T.add_fx(extra, fixed=False)

    def fn(a):
        p = seg(a, 0, 0.75)
        t = 1.6 * p
        so.each(lambda i, P, c: rotate_pts(P, c, spin[i] * p) + vel[i] * t + _p(0, -2.5 * t * t))
        so.fade(1 - seg(a, 0.3, 0.75))
        if extra is not None:
            full.fade(1 - seg(a, 0, 0.08))
        q = eout(seg(a, 0.35, 1))
        sn.map(lambda P: aff(P, sn.c, s=0.92 + 0.08 * q))
        sn.fade(q)
    fn(0)
    T.both()
    if extra is not None:
        T.s.add(extra)
    T.play(fn)
    if extra is not None:
        T.rm_fx(extra)


@_tr(72, "disintegrate", "化為灰燼", 1.6)
def _t72(T):
    so, sn = Snap(T.o, pieces=True), Snap(T.n)
    od = so.order("x")
    rng = T.rng
    drift = [_p(rng.uniform(0.6, 2.0), rng.uniform(0.8, 2.2)) for _ in range(so.n)]
    dust = VGroup(*[shape(circle_pts(0.035, 8), color=T.a(1), opacity=0) for _ in range(70)])
    dpos = [_p(rng.uniform(so.lo[0], so.hi[0]), rng.uniform(so.lo[1], so.hi[1])) for _ in range(70)]
    dvel = [_p(rng.uniform(0.5, 2.5), rng.uniform(0.5, 2.5)) for _ in range(70)]
    dord = [(p[0] - so.lo[0]) / so.w for p in dpos]
    T.add_fx(dust, fixed=False)

    def fn(a):
        ks = [seg(a, 0.5 * o, 0.5 * o + 0.4) for o in od]
        so.each(lambda i, P, c: aff(P, c, s=1 - 0.6 * ks[i], ang=0.8 * ks[i]) + drift[i] * ks[i] ** 1.5)
        so.fade([1 - k for k in ks])
        for j, m in enumerate(dust):
            k = seg(a, 0.5 * dord[j], 0.5 * dord[j] + 0.5)
            pos = dpos[j] + dvel[j] * k
            set_poly(m, circle_pts(0.035, 8, (pos[0], pos[1])))
            m.set_fill(opacity=math.sin(PI * k) * 0.9)
        q = eio(seg(a, 0.45, 1))
        sn.fade(q)
    fn(0)
    T.both()
    T.s.add(dust)
    T.play(fn)
    T.rm_fx(dust)


@_tr(73, "assemble", "飛入組合", 1.5)
def _t73(T):
    so = Snap(T.o)
    sn, extra = Snap(T.n, pieces=True), None
    rng = T.rng
    start = [_p(rng.uniform(-HW * 1.4, HW * 1.4), rng.choice([-1, 1]) * rng.uniform(HH, HH * 1.6)) for _ in range(sn.n)]
    spin = rng.uniform(-4, 4, sn.n)
    lag = rng.uniform(0, 0.35, sn.n)

    def fn(a):
        so.fade(1 - eio(seg(a, 0, 0.3)))
        so.map(lambda P: aff(P, so.c, s=1 - 0.1 * seg(a, 0, 0.3)))
        ks = [eout(seg(a, 0.15 + lag[i], 0.15 + lag[i] + 0.5)) for i in range(sn.n)]
        sn.each(lambda i, P, c: rotate_pts(P, c, spin[i] * (1 - ks[i])) + (start[i] - c) * (1 - ks[i]))
        sn.fade([seg(k, 0, 0.3) for k in ks])
    fn(0)
    T.both()
    T.play(fn)


@_tr(74, "explode_assemble", "炸開再組合", 1.6)
def _t74(T):
    so, extra = _pieces_or_shards(T, T.o)
    full = Snap(T.o)
    sn = Snap(T.n, pieces=True)
    rng = T.rng
    vo = [(c - so.c) * 1.2 + _p(rng.uniform(-2, 2), rng.uniform(-2, 2)) for c in so.C0]
    vn = [(c - sn.c) * 1.2 + _p(rng.uniform(-2, 2), rng.uniform(-2, 2)) for c in sn.C0]
    sp_o, sp_n = rng.uniform(-5, 5, so.n), rng.uniform(-5, 5, sn.n)
    if extra is not None:
        T.add_fx(extra, fixed=False)

    def fn(a):
        p = eout(seg(a, 0, 0.5))
        so.each(lambda i, P, c: rotate_pts(P, c, sp_o[i] * p) + vo[i] * 1.5 * p)
        so.fade(1 - seg(a, 0.25, 0.5))
        if extra is not None:
            full.fade(1 - seg(a, 0, 0.06))
        q = 1 - eio(seg(a, 0.45, 1))
        sn.each(lambda i, P, c: rotate_pts(P, c, sp_n[i] * q) + vn[i] * 1.5 * q)
        sn.fade(seg(a, 0.45, 0.65))
    fn(0)
    T.both()
    if extra is not None:
        T.s.add(extra)
    T.play(fn)
    if extra is not None:
        T.rm_fx(extra)


@_tr(75, "gravity", "重力掉落", 1.7)
def _t75(T):
    so, extra = _pieces_or_shards(T, T.o)
    full = Snap(T.o)
    sn = Snap(T.n, pieces=True)
    rng = T.rng
    d_o = rng.uniform(0, 0.25, so.n)
    sp = rng.uniform(-3, 3, so.n)
    d_n = sn.order("x")
    if extra is not None:
        T.add_fx(extra, fixed=False)

    def fn(a):
        def fall(i, P, c):
            t = max(0.0, a - d_o[i]) * 1.8
            return rotate_pts(P, c, sp[i] * t) + _p(0, -9.0 * t * t)
        so.each(fall)
        so.fade(1 - seg(a, 0.35, 0.6))
        if extra is not None:
            full.fade(1 - seg(a, 0, 0.06))
        ks = [bounce_out(seg(a, 0.4 + 0.25 * o, 0.4 + 0.25 * o + 0.35)) for o in d_n]
        sn.each(lambda i, P, c: P + _p(0, (1 - ks[i]) * (HH + 2 - c[1])))
        sn.fade([seg(a, 0.4 + 0.25 * o, 0.45 + 0.25 * o) for o in d_n])
    fn(0)
    T.both()
    if extra is not None:
        T.s.add(extra)
    T.play(fn)
    if extra is not None:
        T.rm_fx(extra)


@_tr(76, "vortex", "漩渦", 1.6)
def _t76(T):
    so, sn = Snap(T.o, pieces=True), Snap(T.n, pieces=True)
    arcs = VGroup(*[shape(color=T.a(i), opacity=0.0, stroke=T.a(i), width=6) for i in range(5)])
    T.add_fx(arcs, fixed=False)
    ctr = (so.c + sn.c) / 2

    def swirl(i, P, c, k, sign):
        rel = c - ctr
        r = float(np.linalg.norm(rel[:2]))
        th = math.atan2(rel[1], rel[0]) + sign * 5 * k * k
        r2 = r * (1 - k)
        nc = ctr + _p(r2 * math.cos(th), r2 * math.sin(th))
        return aff(P, c, s=max(1 - k, 1e-3), ang=sign * 4 * k, d=nc - c)

    def fn(a):
        k = ein(seg(a, 0, 0.55))
        so.each(lambda i, P, c: swirl(i, P, c, k, 1))
        so.fade(1 - seg(a, 0.4, 0.55))
        q = 1 - eout(seg(a, 0.45, 1))
        sn.each(lambda i, P, c: swirl(i, P, c, q, -1))
        sn.fade(seg(a, 0.45, 0.6))
        for j, m in enumerate(arcs):
            rr = 0.6 + 0.7 * j
            a0 = 6 * a + j
            pts = [ctr + _p(rr * (1 - 0.3 * t) * math.cos(a0 + 2.2 * t), rr * (1 - 0.3 * t) * math.sin(a0 + 2.2 * t))
                   for t in np.linspace(0, 1, 20)]
            m.set_points_as_corners(pts)
            m.set_stroke(opacity=0.8 * math.sin(PI * a))
    fn(0)
    T.both()
    T.s.add(arcs)
    T.play(fn)
    T.rm_fx(arcs)


@_tr(77, "confetti", "彩紙", 1.8)
def _t77(T):
    n = 110
    rng = T.rng
    side = rng.choice([-1, 1], n)
    v0 = [_p(-side[i] * rng.uniform(2, 7), rng.uniform(7, 12)) for i in range(n)]
    start = [_p(side[i] * HW, -HH) for i in range(n)]
    sp = rng.uniform(-12, 12, n)
    size = rng.uniform(0.09, 0.2, n)
    conf = VGroup(*[shape(color=T.a(i), opacity=1) for i in range(n)])
    T.add_fx(conf)
    so, sn = Snap(T.o), Snap(T.n)

    def fn(a):
        t = 1.6 * a
        for i, m in enumerate(conf):
            p = start[i] + v0[i] * t + _p(0, -9.0 * t * t)
            set_poly(m, rot_rect(p, size[i] * 1.6, size[i] * abs(math.cos(sp[i] * t)) + 0.02, sp[i] * t * 0.7))
        q = eio(seg(a, 0.25, 0.75))
        so.fade(1 - q)
        sn.fade(q)
    fn(0)
    T.both()
    T.s.add(conf)
    T.play(fn)
    T.rm_fx(conf)


@_tr(78, "sand", "沙落", 1.6)
def _t78(T):
    so, sn = Snap(T.o, pieces=True), Snap(T.n, pieces=True)
    od, nd = so.order("x"), sn.order("x")
    floor = -HH + 0.15

    def fn(a):
        def drop(i, P, c):
            k = ein(seg(a, 0.35 * od[i], 0.35 * od[i] + 0.35))
            Q = P.copy()
            target = floor + (P[:, 1] - c[1]) * 0.15
            Q[:, 1] = P[:, 1] + (target - P[:, 1]) * k
            Q[:, 0] = c[0] + (P[:, 0] - c[0]) * (1 + 0.6 * k)
            return Q
        so.each(drop)
        so.fade([1 - seg(a, 0.35 * o + 0.2, 0.35 * o + 0.4) for o in od])
        ks = [eout(seg(a, 0.4 + 0.3 * o, 0.4 + 0.3 * o + 0.3)) for o in nd]
        sn.each(lambda i, P, c: P + _p(0, (1 - ks[i]) * (HH + 1 - c[1])))
        sn.fade([seg(k, 0, 0.2) for k in ks])
    fn(0)
    T.both()
    T.play(fn)


@_tr(79, "magnet", "磁吸", 1.4)
def _t79(T):
    so, sn = Snap(T.o, pieces=True), Snap(T.n, pieces=True)
    od = so.order("x")
    nd = sn.order("x")

    def fn(a):
        def pull(i, P, c):
            k = ein(seg(a, 0.3 * (1 - od[i]), 0.3 * (1 - od[i]) + 0.4))
            Q = P.copy()
            dx = (HW + 1 - c[0]) * k
            Q[:, 0] = c[0] + dx + (P[:, 0] - c[0]) * (1 + 2.5 * k)
            Q[:, 1] = c[1] + (P[:, 1] - c[1]) * (1 - 0.7 * k)
            return Q
        so.each(pull)
        so.fade([1 - seg(a, 0.3 * (1 - o) + 0.25, 0.3 * (1 - o) + 0.4) for o in od])

        def push(i, P, c):
            k = 1 - eout(seg(a, 0.45 + 0.3 * nd[i], 0.45 + 0.3 * nd[i] + 0.25))
            Q = P.copy()
            dx = (-HW - 1 - c[0]) * k
            Q[:, 0] = c[0] + dx + (P[:, 0] - c[0]) * (1 + 2.5 * k)
            Q[:, 1] = c[1] + (P[:, 1] - c[1]) * (1 - 0.7 * k)
            return Q
        sn.each(push)
        sn.fade([seg(a, 0.45 + 0.3 * o, 0.5 + 0.3 * o) for o in nd])
    fn(0)
    T.both()
    T.play(fn)


@_tr(80, "morph", "形狀變形", 1.4)
def _t80(T):
    if not Snap(T.o).n:
        sn = Snap(T.n)
        T.both()
        T.play(lambda a: sn.fade(eio(a)))
        return
    try:
        T.s.play(TransformMatchingShapes(T.o, T.n), run_time=T.rt)
    except Exception:
        from manimlib import Transform
        T.s.play(Transform(T.o, T.n), run_time=T.rt)


# ===================================================================== 81–90 扭曲

def _warp(T, fwarp, split=(0.55, 0.45)):
    """fwarp(S, P, k)：k = 0 原樣、1 最扭曲。舊的從 0 扭到 1 並淡出，新的從 1 扭回 0 並淡入。"""
    a1, a2 = split

    def fo(S, a):
        k = ein(seg(a, 0, a1))
        S.map(lambda P: fwarp(S, P, k))
        S.fade(1 - seg(a, a1 * 0.55, a1))

    def fn_(S, a):
        k = 1 - eout(seg(a, a2, 1))
        S.map(lambda P: fwarp(S, P, k))
        S.fade(seg(a, a2, a2 + 0.25))
    _two(T, fo, fn_)


def _polar(S, P):
    Q = P - S.c
    r = np.sqrt(Q[:, 0] ** 2 + Q[:, 1] ** 2) + 1e-9
    return Q, r


@_tr(81, "ripple", "水波", 1.4)
def _t81(T):
    def f(S, P, k):
        Q, r = _polar(S, P)
        disp = 0.45 * k * np.sin(5 * r - 10 * k)
        return S.c + Q * ((r + disp) / r)[:, None]
    _warp(T, f)


@_tr(82, "twirl", "扭轉", 1.4)
def _t82(T):
    def f(S, P, k):
        Q, r = _polar(S, P)
        R = max(S.w, S.h) / 2 + 0.5
        th = 4.5 * k * np.clip(1 - r / R, 0, 1) ** 2 + 0.6 * k
        x, y = Q[:, 0].copy(), Q[:, 1].copy()
        Q[:, 0], Q[:, 1] = np.cos(th) * x - np.sin(th) * y, np.sin(th) * x + np.cos(th) * y
        return S.c + Q
    _warp(T, f)


@_tr(83, "melt", "融化", 1.6)
def _t83(T):
    def f(S, P, k):
        Q = P.copy()
        x = P[:, 0]
        noise = 0.5 + 0.5 * np.sin(2.3 * x + 1.7) * np.sin(0.9 * x + 0.4) + 0.3 * np.sin(5.1 * x)
        low = (S.hi[1] - P[:, 1]) / S.h
        Q[:, 1] = P[:, 1] - k * k * (1.2 + 3.5 * noise) * (0.4 + 0.6 * low)
        Q[:, 0] = x + 0.15 * k * np.sin(3 * P[:, 1])
        return Q
    _warp(T, f, (0.6, 0.45))


@_tr(84, "bulge", "魚眼", 1.3)
def _t84(T):
    def f(S, P, k):
        Q, r = _polar(S, P)
        R = max(S.w, S.h) / 2 + 0.3
        fac = 1 + 1.8 * k * np.exp(-(r / R) ** 2 * 1.5) + 0.8 * k
        return S.c + Q * fac[:, None]
    _warp(T, f)


@_tr(85, "pinch", "吸入", 1.3)
def _t85(T):
    def f(S, P, k):
        Q, r = _polar(S, P)
        R = max(S.w, S.h) / 2 + 0.3
        fac = (1 - k) ** 1.5 * (1 - 0.5 * k * np.exp(-(r / R) ** 2)) + 1e-3
        return S.c + Q * fac[:, None]
    _warp(T, f)


@_tr(86, "flag", "旗幟", 1.5)
def _t86(T):
    def f(S, P, k):
        Q = P.copy()
        L = S.lo[0]
        u = (P[:, 0] - L) / S.w
        Q[:, 1] = P[:, 1] + 0.9 * k * u * np.sin(6 * u - 9 * k)
        Q[:, 0] = L + (P[:, 0] - L) * (1 - 0.55 * k) + 0.3 * k * np.sin(4 * P[:, 1])
        return Q
    _warp(T, f)


@_tr(87, "shear", "斜切", 1.1)
def _t87(T):
    def fo(S, a):
        p = ein(seg(a, 0, 0.6))
        S.map(lambda P: P + np.c_[1.4 * p * (P[:, 1] - S.c[1]) + 1.2 * W * p, np.zeros(len(P)), np.zeros(len(P))])
        S.fade(1 - seg(a, 0.35, 0.6))

    def fn_(S, a):
        q = 1 - eout(seg(a, 0.35, 1))
        S.map(lambda P: P + np.c_[1.4 * q * (P[:, 1] - S.c[1]) - 1.2 * W * q, np.zeros(len(P)), np.zeros(len(P))])
        S.fade(seg(a, 0.35, 0.55))
    _two(T, fo, fn_)


@_tr(88, "jello", "果凍", 1.5)
def _t88(T):
    def fo(S, a):
        p = seg(a, 0, 0.5)
        w = 0.25 * math.sin(3 * PI * p) * (1 - p)
        s = 1 - ein(seg(a, 0.25, 0.5))
        S.map(lambda P: aff(P, S.c, s=max(s, 1e-3), sx=1 + w, sy=1 - w))

    def fn_(S, a):
        q = seg(a, 0.5, 1)
        s = elastic_out(q) if q > 0 else 1e-3
        w = 0.3 * math.sin(4 * PI * q) * (1 - q)
        S.map(lambda P: aff(P, S.c, s=max(s, 1e-3), sx=1 - w, sy=1 + w))
        S.fade(seg(a, 0.5, 0.55))
    _two(T, fo, fn_)


@_tr(89, "stretch_snap", "拉長閃切", 1.1)
def _t89(T):
    line = shape(color="#FFFFFF", opacity=0)
    T.add_fx(line)
    so, sn = Snap(T.o), Snap(T.n)

    def fn(a):
        p = ein(seg(a, 0, 0.45))
        so.map(lambda P: aff(P, so.c, sx=1 + 5 * p, sy=max(1 - p, 0.01)))
        so.fade(1 - seg(a, 0.35, 0.45))
        q = eout(seg(a, 0.55, 1))
        sn.map(lambda P: aff(P, sn.c, sx=6 - 5 * q, sy=max(q, 0.01)))
        sn.fade(seg(a, 0.55, 0.62))
        k = math.sin(PI * seg(a, 0.35, 0.65))
        set_poly(line, rect_pts(-HW - 0.2, -0.04 - 0.1 * k, HW + 0.2, 0.04 + 0.1 * k))
        line.set_fill(opacity=k)
    fn(0)
    T.both()
    T.s.add(line)
    T.play(fn)
    T.rm_fx(line)


@_tr(90, "tv_off", "電視關機", 1.5)
def _t90(T):
    glow = shape(color="#FFFFFF", opacity=0)
    T.add_fx(glow)
    so, sn = Snap(T.o), Snap(T.n)

    def tv(S, k1, k2):
        S.map(lambda P: aff(P, _p(0, 0), sx=max(1 - k2, 1e-3), sy=max(1 - 0.99 * k1, 1e-3)))

    def fn(a):
        k1, k2 = ein(seg(a, 0, 0.25)), ein(seg(a, 0.25, 0.4))
        tv(so, k1, k2)
        so.fade(1 if a < 0.4 else 0)
        m1, m2 = 1 - eout(seg(a, 0.75, 1)), 1 - eout(seg(a, 0.6, 0.75))
        tv(sn, m1, m2)
        sn.fade(1 if a > 0.6 else 0)
        if a < 0.5:
            wv = W * (1 - k2)
            hv = 0.06 + 0.2 * (1 - k1) if k1 > 0.5 else 0
            op = seg(a, 0.15, 0.25) * (1 - seg(a, 0.4, 0.48))
        else:
            wv = W * (1 - m2)
            hv = 0.06 + 0.2 * (1 - m1) if m1 > 0.5 else 0
            op = seg(a, 0.52, 0.6) * (1 - seg(a, 0.75, 0.85))
        wv = max(wv, 0.12)
        hv = max(hv, 0.06)
        set_poly(glow, rect_pts(-wv / 2, -hv / 2, wv / 2, hv / 2))
        glow.set_fill(opacity=op)
    fn(0)
    T.both()
    T.s.add(glow)
    T.play(fn)
    T.rm_fx(glow)


# ===================================================================== 91–100 故障與風格

@_tr(91, "glitch_rgb", "紅藍錯位", 1.0)
def _t91(T):
    gh = []
    for base in (T.o, T.n):
        r, c = base.copy(), base.copy()
        for g, col in ((r, "#FF2050"), (c, "#00E5FF")):
            for m in g.get_family():
                if isinstance(m, VMobject):
                    m.set_color(col)
        gh.append((r, c))
    snaps = [(Snap(r), Snap(c)) for r, c in gh]
    so, sn = Snap(T.o), Snap(T.n)
    for r, c in gh:
        T.add_fx(r, c, fixed=False)
    for r, c in gh:
        r.set_z_index(0)
        c.set_z_index(0)

    def fn(a):
        step = int(a * 18)
        amp = 0.5 * math.sin(PI * a) ** 0.7
        jx = (hash01(step, 1) - 0.5) * 2 * amp
        jy = (hash01(step, 2) - 0.5) * 0.4 * amp
        first = a < 0.5
        for k, ((sr, sc), S) in enumerate(zip(snaps, (so, sn))):
            show = first if k == 0 else not first
            sr.map(lambda P: P + _p(-jx - 0.08, jy))
            sc.map(lambda P: P + _p(jx + 0.08, -jy))
            sr.fade(0.75 if show and amp > 0.05 else 0)
            sc.fade(0.75 if show and amp > 0.05 else 0)
            S.map(lambda P: P + _p(0.3 * jx, 0))
            S.fade(1 if show else 0)
    fn(0)
    T.s.remove(T.o)
    for r, c in gh:
        T.s.add(r, c)
    T.s.add(T.o, T.n)
    T.play(fn)
    for r, c in gh:
        T.rm_fx(r, c)


@_tr(92, "glitch_slices", "橫切錯位", 1.0)
def _t92(T):
    bars = VGroup(*[shape(color=T.a(i), opacity=0) for i in range(8)])
    T.add_fx(bars)
    so, sn = Snap(T.o), Snap(T.n)

    def slice_map(S, P, step, amp):
        b = np.floor((P[:, 1] + 10) / 0.35)
        off = np.array([hash01(bb, step) - 0.5 for bb in b]) * 2 * amp
        off *= (np.array([hash01(bb, step, 7) for bb in b]) > 0.45)
        return P + np.c_[off, np.zeros(len(P)), np.zeros(len(P))]

    def fn(a):
        step = int(a * 16)
        amp = 1.4 * math.sin(PI * a) ** 1.5
        so.map(lambda P: slice_map(so, P, step, amp))
        sn.map(lambda P: slice_map(sn, P, step + 50, amp))
        so.fade(1 if a < 0.5 else 0)
        sn.fade(0 if a < 0.5 else 1)
        for i, m in enumerate(bars):
            y = (hash01(step, i, 3) - 0.5) * H
            x = (hash01(step, i, 4) - 0.5) * W
            w = 1 + 5 * hash01(step, i, 5)
            set_poly(m, rect_pts(x - w / 2, y, x + w / 2, y + 0.08 + 0.2 * hash01(step, i, 6)))
            m.set_fill(opacity=0.85 if hash01(step, i, 8) < amp * 0.6 else 0)
    fn(0)
    T.both()
    T.s.add(bars)
    T.play(fn)
    T.rm_fx(bars)


@_tr(93, "vhs_tracking", "錄影帶跳軌", 1.4)
def _t93(T):
    nl = 10
    band = shape(color="#000000", opacity=0)
    lines = VGroup(*[shape(color="#FFFFFF", opacity=0) for _ in range(nl)])
    scan = VGroup(*[shape(rect_pts(-HW - 0.2, y, HW + 0.2, y + 0.02), color="#000000", opacity=0)
                    for y in np.arange(-HH, HH, 0.12)])
    T.add_fx(scan, band, lines)
    so, sn = Snap(T.o), Snap(T.n)

    def fn(a):
        by = -HH - 1 + (H + 2) * a
        step = int(a * 20)

        def jit(S, P):
            near = np.exp(-((P[:, 1] - by) / 0.6) ** 2)
            off = near * 0.6 * np.sin(17 * P[:, 1] + step) + 0.06 * (hash01(step, 9) - 0.5)
            return P + np.c_[off, np.zeros(len(P)) + 0.05 * (hash01(step, 4) - 0.5), np.zeros(len(P))]
        so.map(lambda P: jit(so, P))
        sn.map(lambda P: jit(sn, P))
        so.fade(1 if a < 0.5 else 0)
        sn.fade(0 if a < 0.5 else 1)
        env = math.sin(PI * a)
        set_poly(band, rect_pts(-HW - 0.2, by - 0.35, HW + 0.2, by + 0.35))
        band.set_fill(opacity=0.45 * env)
        for i, m in enumerate(lines):
            y = by + (hash01(step, i) - 0.5) * 0.7
            x = (hash01(step, i, 2) - 0.5) * W
            w = 0.5 + 3 * hash01(step, i, 3)
            set_poly(m, rect_pts(x, y, x + w, y + 0.03))
            m.set_fill(opacity=0.8 * env)
        for m in scan:
            m.set_fill(opacity=0.22 * env)
    fn(0)
    T.both()
    T.s.add(scan, band, lines)
    T.play(fn)
    T.rm_fx(scan, band, lines)


@_tr(94, "static", "雜訊", 1.0)
def _t94(T):
    nx, ny = 32, 18
    cw, ch = W / nx, H / ny

    def build():
        g = VGroup()
        for j in range(ny):
            for i in range(nx):
                x, y = -HW + i * cw, -HH + j * ch
                g.add(shape(rect_pts(x - 0.004, y - 0.004, x + cw + 0.004, y + ch + 0.004), color="#808080", opacity=0))
        return g

    def upd(g, s):
        step = int(s * 12)
        env = seg(s, 0, 0.5) if s <= 1 else 1 - seg(s - 1, 0.5, 1)
        for k, m in enumerate(g):
            v = hash01(k, step)
            m.set_fill(interpolate_color("#000000", "#FFFFFF", v), env)
    _cover(T, build, upd)


@_tr(95, "film_burn", "底片燒灼", 1.6)
def _t95(T):
    n = 9
    rng = T.rng
    cs = [_p(HW + rng.uniform(-1, 1.5), rng.uniform(-HH, HH)) for _ in range(n)]
    cols = ["#7A1E00", "#D9480F", "#FF8C1A", "#FFC24D", "#FFE8A3", "#FFFFFF"]

    def build():
        return VGroup(*[shape(color=cols[min(i * len(cols) // n, len(cols) - 1)]) for i in range(n)],
                      shape(SCREEN, color="#FFFFFF", opacity=0))

    def upd(g, s):
        for i in range(n):
            t0 = 0.05 * i
            if s <= 1:
                r = (W * 1.15) * ein(seg(s, t0, t0 + 0.6)) ** 0.8
            else:
                r = (W * 1.15) * (1 - eout(seg(s - 1, 0.04 * (n - i), 0.04 * (n - i) + 0.5)))
            pts = [cs[i] + _p(r * (1 + 0.15 * math.sin(5 * t + i)) * math.cos(t), r * (1 + 0.15 * math.sin(5 * t + i))
                              * math.sin(t)) for t in np.linspace(0, TAU, 48, endpoint=False)]
            set_poly(g[i], pts if r > 1e-3 else [])
        g[n].set_fill(opacity=seg(s, 0.8, 1) if s <= 1 else 1 - seg(s - 1, 0, 0.3))
    _cover(T, build, upd)


@_tr(96, "light_leak", "漏光", 1.8)
def _t96(T):
    n = 6
    rng = T.rng
    ys = rng.uniform(-HH, HH, n)
    rs = rng.uniform(2.5, 4.5, n)
    cols = ["#FF6B35", "#FFB347", "#FF3D7F", "#FFD166", "#FF9F1C", "#FFE5B4"]
    blobs = VGroup(*[shape(color=cols[i % len(cols)], opacity=0) for i in range(n)])
    white = shape(SCREEN, color="#FFF4E0", opacity=0)
    T.add_fx(blobs, white)

    def fn(a):
        for i, m in enumerate(blobs):
            x = -HW - 4 + (W + 8) * (a * 0.9 + 0.1 * hash01(i, 1))
            r = rs[i] * (0.8 + 0.6 * math.sin(PI * a))
            set_poly(m, circle_pts(r, 40, (x, ys[i] + 0.5 * math.sin(3 * a + i))))
            m.set_fill(opacity=0.45 * math.sin(PI * a))
        white.set_fill(opacity=0.95 * math.exp(-((a - 0.5) / 0.12) ** 2))
    sn = Snap(T.n)

    def first(a):
        fn(a / 2)

    def second(a):
        fn(0.5 + a / 2)
    T.s.add(blobs, white)
    T.play(first, T.rt / 2)
    T.swap()
    T.s.add(blobs, white)
    T.play(second, T.rt / 2)
    sn.reset()
    T.rm_fx(blobs, white)


@_tr(97, "comic_burst", "漫畫爆炸", 1.3)
def _t97(T):
    k = 14
    rng = T.rng
    radii = [1.0 if i % 2 == 0 else rng.uniform(0.5, 0.7) for i in range(2 * k)]
    burst = [_p(radii[i] * math.cos(PI * i / k + 0.1), radii[i] * math.sin(PI * i / k + 0.1)) for i in range(2 * k)]
    unit = unit_shape(burst)
    R = DIAG + 0.4

    def build():
        return VGroup(shape(color=T.a(1), stroke="#111111", width=10), shape(color=T.a(0)), shape(color=T.col),
                      shape(color=T.a(0), opacity=0, stroke="#111111", width=10))

    def upd(g, s):
        if s <= 1:
            r = R * eout(s)
            set_poly(g[0], [u * r * 1.0 for u in unit] if r > 1e-3 else [])
            r2 = R * eout(seg(s, 0.15, 1))
            set_poly(g[1], [rotate_pts(np.array([u * r2]), np.zeros(3), 0.3)[0] for u in unit] if r2 > 1e-3 else [])
            r3 = R * eio(seg(s, 0.4, 1))
            set_poly(g[2], [rotate_pts(np.array([u * r3]), np.zeros(3), 0.15)[0] for u in unit] if r3 > 1e-3 else [])
            g[3].set_stroke(opacity=0)
            g[0].set_stroke(opacity=1)
        else:
            set_poly(g[0], [])
            set_poly(g[1], [])
            r = R * eout(s - 1)
            hole = [u * r for u in unit]
            set_poly(g[2], SCREEN, holes=[hole] if r > 1e-3 else [])
            if 1e-3 < r < R * 0.98:
                g[3].set_points_as_corners(hole + [hole[0]])
                g[3].set_stroke(opacity=1)
            else:
                g[3].set_stroke(opacity=0)
    _cover(T, build, upd)


@_tr(98, "speed_lines", "速度線", 1.2)
def _t98(T):
    n = 64
    rng = T.rng
    angs = rng.uniform(0, TAU, n)
    wid = rng.uniform(0.015, 0.05, n)
    lines = VGroup(*[shape(color="#FFFFFF", opacity=0) for _ in range(n)])
    flash = shape(SCREEN, color="#FFFFFF", opacity=0)
    T.add_fx(lines, flash)
    so, sn = Snap(T.o), Snap(T.n)

    def ray(i, r_in):
        a = angs[i]
        R = DIAG + 1
        u = np.array([math.cos(a), math.sin(a), 0])
        v = np.array([-math.sin(a), math.cos(a), 0])
        return [u * r_in, u * R - v * wid[i] * R, u * R + v * wid[i] * R]

    def fn(a):
        if a < 0.5:
            k = eio(seg(a, 0, 0.5))
            r_in = DIAG - (DIAG - 1.2) * k
        else:
            k = 1 - eio(seg(a, 0.5, 1))
            r_in = DIAG - (DIAG - 1.2) * k
        for i, m in enumerate(lines):
            set_poly(m, ray(i, r_in + 0.6 * hash01(i, int(a * 20))))
            m.set_fill(opacity=0.85 * k)
        so.map(lambda P: aff(P, so.c, s=1 + 0.4 * ein(seg(a, 0, 0.5))))
        sn.map(lambda P: aff(P, sn.c, s=1.3 - 0.3 * eout(seg(a, 0.5, 1))))
        so.fade(1 if a < 0.5 else 0)
        sn.fade(0 if a < 0.5 else 1)
        flash.set_fill(opacity=math.exp(-((a - 0.5) / 0.05) ** 2))
    fn(0)
    T.both()
    T.s.add(lines, flash)
    T.play(fn)
    T.rm_fx(lines, flash)


@_tr(99, "matrix_rain", "字元雨", 1.8)
def _t99(T):
    n = 22
    cw = W / n
    rng = T.rng
    chars = "0123456789ABCDEF<>#$%&*+=?"
    cols = []
    for i in range(n):
        s = "\n".join(rng.choice(list(chars)) for _ in range(9))
        cols.append(Text(s, font="Consolas", font_size=22))
    for t in cols:
        t.set_color(T.a(2))
    t0 = rng.uniform(0, 0.35, n)

    def build():
        g = VGroup(*[shape(color=T.col) for _ in range(n)])
        g.add(*cols)
        return g

    def upd(g, s):
        for i in range(n):
            x0 = -HW + i * cw
            txt = g[n + i]
            if s <= 1:
                y = HH + 0.2 - (H + 0.4 + txt.get_height()) * eio(seg(s, t0[i], t0[i] + 0.65))
                set_poly(g[i], rect_pts(x0 - 0.005, min(y + txt.get_height(), HH + 0.2), x0 + cw + 0.005, HH + 0.2)
                         if y + txt.get_height() < HH + 0.2 else [])
                txt.move_to(_p(x0 + cw / 2, y + txt.get_height() / 2))
                op = 1.0 if 0.0 < s < 1.0 else 0.0
            else:
                y = HH + 0.2 - (H + 0.4 + txt.get_height()) * eio(seg(s - 1, t0[i], t0[i] + 0.65))
                set_poly(g[i], rect_pts(x0 - 0.005, -HH - 0.2, x0 + cw + 0.005, y)
                         if y > -HH - 0.2 else [])
                txt.move_to(_p(x0 + cw / 2, y + txt.get_height() / 2))
                op = 1.0 if 1.0 < s < 2.0 else 0.0
            txt.set_opacity(op)
    _cover(T, build, upd)


@_tr(100, "heartbeat", "心跳", 1.8)
def _t100(T):
    rings = VGroup(*[shape(color=T.a(0), opacity=0.0, stroke=T.a(0), width=8) for _ in range(3)])
    dip = shape(SCREEN, color=T.col, opacity=0)
    T.add_fx(rings, dip)
    so, sn = Snap(T.o), Snap(T.n)
    beats = [0.08, 0.22, 0.7]

    def pulse(a):
        return sum(math.exp(-((a - b) / 0.035) ** 2) for b in beats)

    def fn(a):
        k = pulse(a)
        so.map(lambda P: aff(P, so.c, s=1 + 0.07 * k))
        sn.map(lambda P: aff(P, sn.c, s=1 + 0.07 * k))
        so.fade(1 if a < 0.45 else 0)
        sn.fade(0 if a < 0.45 else 1)
        dip.set_fill(opacity=math.sin(PI * seg(a, 0.32, 0.58)) ** 0.5 if 0.32 < a < 0.58 else 0)
        for j, m in enumerate(rings):
            b = beats[j]
            t = seg(a, b, b + 0.3)
            c = so.c if j < 2 else sn.c
            r = max(so.w, so.h, 2) * 0.35 + 3.5 * eout(t)
            m.set_points_as_corners(circle_pts(r, 72, (c[0], c[1])) + [circle_pts(r, 72, (c[0], c[1]))[0]])
            m.set_stroke(opacity=(1 - t) if 0 < t < 1 else 0)
    fn(0)
    T.both()
    T.s.add(rings, dip)
    T.play(fn)
    T.rm_fx(rings, dip)


# ===================================================================== 對外介面

TRANSITIONS.sort(key=lambda e: e[0])
KEYS = [e[1] for e in TRANSITIONS]


def find(how):
    """編號（1–100）或名稱 → (編號, 名稱, 中文, 類別, 函數, 預設秒數)。"""
    if how in _BY:
        return _BY[how]
    raise KeyError(f"沒有這個轉場：{how!r}（可用 1–100 或 {KEYS[:3]}… 之類的名稱）")


def pick(seed=None, family=None, exclude=()):
    """隨機抽一種（可限定類別，例如 family="光圈"）。"""
    rng = np.random.default_rng(seed)
    pool = [e for e in TRANSITIONS if (family is None or e[3] == family) and e[1] not in exclude and e[0] not in exclude]
    return pool[int(rng.integers(len(pool)))]


def play_transition(scene, old, new, how="crossfade", run_time=None, color=None, accents=None, seed=0, family=None):
    """播一個轉場：old（可為 None）→ new。回傳用到的轉場名稱。"""
    entry = pick(seed, family) if how == "random" else find(how)
    num, key, zh, fam, f, rt = entry
    T = _Run(scene, old, new, run_time or rt, color, accents, seed)
    try:
        f(T)
    finally:
        T.done()
    return key


class TransitionMixin:
    """場景混入：self.go(new, how) 會從「目前畫面」轉到 new，並記住 new 是目前畫面。"""

    def go(self, new, how="random", **kw):
        old = getattr(self, "_tr_current", None)
        key = play_transition(self, old, new, how, **kw)
        self._tr_current = new
        return key

    def set_current(self, mob):
        self._tr_current = mob


def catalogue():
    """[(編號, 名稱, 中文, 類別, 預設秒數)]。"""
    return [(n, k, z, f, rt) for n, k, z, f, _, rt in TRANSITIONS]


def check():
    assert len(TRANSITIONS) == 100, len(TRANSITIONS)
    assert [e[0] for e in TRANSITIONS] == list(range(1, 101))
    assert len(set(KEYS)) == 100
    for fam in FAMILIES:
        assert sum(e[3] == fam for e in TRANSITIONS) == 10, fam
    sq = regular(4, 1, PI / 4)
    assert abs(inradius(sq) - math.sqrt(2) / 2) < 1e-2
    assert abs(inradius(unit_shape(star())) - 1) < 1e-2
    assert signed_area(ccw(circle_pts()[::-1])) > 0
    half = clip_half(rect_pts(-1, -1, 1, 1), np.array([1.0, 0.0]), 0.0)
    assert abs(signed_area(half) - 2) < 1e-9
    assert abs(back_out(1) - 1) < 1e-9 and abs(bounce_out(1) - 1) < 1e-9 and elastic_out(1) == 1
    assert find(24)[1] == "iris_star" and find("heartbeat")[0] == 100
    return "transitions：100 種轉場（10 類 × 10），清單與幾何小函數檢查通過"


if __name__ == "__main__":
    import sys
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    for n, k, z, f, rt in catalogue():
        print(f"{n:3d}  {f}  {k:<17s} {z}（{rt} 秒）")
    print(check())
