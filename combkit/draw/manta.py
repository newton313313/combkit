"""
會拍翅的魟魚（manta ray），給 ManimGL 用的假 3D。

這台的 ManimGL（wgpu 版）一碰 Surface、Sphere 等 3D 物件就出錯，所以這裡全部自己算：
  1. 網格：翼展座標 u ∈ [-1, 1] 切成 nu+1 個斷面，每個斷面一圈 m 個點（扁橢圓）。
     模型座標：翼展沿 x（半翼展 = 1）、上方 +y、鼻子 +z。
  2. 拍翅：每個斷面整圈一起上下移動
         dy(u, t) = A·|u|^1.6·sin(ωt + φ − 1.2|u|) − 0.1·sin(ωt + φ)
     離身體越遠擺幅越大、相位越晚，所以看起來是一道波從身體傳到翼尖；
     後面那一項是身體本身反方向的小起伏。
  3. 投影：模型 → 世界（航向、俯仰、側傾、位置）→ 相機（yaw、pitch）→ 透視。
  4. 畫法：背面剔除、依深度由遠到近排序（畫家演算法），每個面用平面著色
     （上背深色、腹面淺色、肩上淺色斑），再依距離混入水色（霧）。

網格與拍翅公式改寫自 Noniv/abyssal-garden（MIT 授權）的 source/src/world.js meshManta
與 source/src/shaders.js vsManta。

用法：
    from combkit.draw.manta import Manta, Seawater
    sea = Seawater()                     # 背景（漸層圖＋光束＋漂浮粒子）
    M = Manta(size=3.0)                  # 一隻魟魚，自己會拍翅（updater 推進時間）
    self.add(*sea, M)
    self.play(M.cam_yaw.animate.set_value(-0.9), run_time=4)

可動的 ValueTracker：heading、pitch、bank（魟魚姿態，弧度）、px、py、pz（世界位置）、
cam_yaw、cam_pitch（相機）、cx、cy（畫面中心）、grow（0→1 長出來）、amp（拍翅幅度倍數）、speed（時間倍速）。
"""
import os
import tempfile

import numpy as np
from manimlib import (FRAME_HEIGHT, FRAME_WIDTH, Circle, Group, ImageMobject, VGroup, VMobject,
                      ValueTracker)

TAU = 2 * np.pi

# 顏色（可在建構時覆寫）
MANTA_COLORS = {
    "back": "#1F2C38",      # 上背
    "patch": "#9DB3BF",     # 肩上的淺色斑
    "belly": "#E4ECEF",     # 腹面
    "rim": "#3C4E5C",       # 腹面翼緣的深色邊
    "fog": "#0E4A63",       # 水色（遠處混進去）
}


# ----------------------------------------------------------------------------- 小工具
def _rgb(h):
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) for i in (0, 2, 4)], float) / 255.0


def _hex(c):
    c = np.clip(np.asarray(c, float), 0, 1)
    return "#%02X%02X%02X" % tuple(int(round(v * 255)) for v in c)


def _sstep(a, b, x):
    t = np.clip((np.asarray(x, float) - a) / (b - a), 0.0, 1.0)
    return t * t * (3 - 2 * t)


def rot_x(t):
    c, s = np.cos(t), np.sin(t)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def rot_y(t):
    c, s = np.cos(t), np.sin(t)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def rot_z(t):
    c, s = np.cos(t), np.sin(t)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


# ----------------------------------------------------------------------------- 網格
def manta_rings(nu=40, m=12):
    """靜止的身體網格。回傳 (P, u)：P 形狀 (nu+1, m, 3)，u 形狀 (nu+1,)。

    斷面第 k 點的角度 a = 2πk/m：a = 0 是前緣、a = π 是後緣，sin a > 0 的一半是上背。
    """
    u = np.linspace(-1.0, 1.0, nu + 1)
    au = np.abs(u)
    zl = (0.52 - 0.74 * au ** 1.35 + 0.07 * np.exp(-((au - 0.13) / 0.05) ** 2)
          - 0.05 * np.exp(-(au / 0.05) ** 2) - 0.08 * au ** 5)          # 前緣
    zt = -0.5 + 0.3 * au ** 0.8 + 0.02 - 0.08 * au ** 5                  # 後緣
    zl = np.maximum(zl, zt + 0.004)
    th = 0.08 * (1 - au) ** 1.15 + 0.004 + 0.12 * np.exp(-(u / 0.2) ** 2)   # 厚度
    a = np.arange(m) / m * TAU
    x = np.repeat(u[:, None], m, axis=1)
    y = th[:, None] * (np.sin(a) * (0.62 + 0.38 * np.cos(a)))[None, :]
    z = zt[:, None] + (zl - zt)[:, None] * (0.5 + 0.5 * np.cos(a))[None, :]
    return np.stack([x, y, z], axis=-1), u


def tail_points(n=8):
    """尾巴中心線（模型座標），n+1 個點，往 −z 延伸。"""
    return np.array([[0.0, 0.0, -0.42 - i * 0.19] for i in range(n + 1)])


FIN_POINTS = np.array([[0.12, -0.02, 0.48], [0.135, -0.05, 0.60], [0.115, -0.09, 0.69], [0.085, -0.125, 0.74]])


def flap_dy(u, t, omega=2.6, phase=0.0, amp=0.36, lag=1.2):
    """翼展座標 u 的斷面在時間 t 的上下位移。"""
    au = np.abs(u)
    return amp * au ** 1.6 * np.sin(omega * t + phase - lag * au) - 0.1 * np.sin(omega * t + phase)


def flapped(P, u, t, **kw):
    """把拍翅位移加到靜止網格上（整圈一起移動）。"""
    Q = P.copy()
    Q[..., 1] += flap_dy(u, t, **kw)[:, None]
    return Q


def _face_data(Q):
    """四邊形面的四個角 (F, 4, 3)，以及 (j, k) 索引。"""
    nu1, m, _ = Q.shape
    j, k = np.meshgrid(np.arange(nu1 - 1), np.arange(m), indexing="ij")
    j, k = j.ravel(), k.ravel()
    k2 = (k + 1) % m
    quads = np.stack([Q[j, k], Q[j + 1, k], Q[j + 1, k2], Q[j, k2]], axis=1)
    return quads, j, k


def _outward_sign(P):
    """每個面的法向量要乘的正負號，讓它朝外（用靜止網格決定一次）。"""
    quads, j, _ = _face_data(P)
    n = np.cross(quads[:, 2] - quads[:, 0], quads[:, 3] - quads[:, 1])
    cen = quads.mean(axis=1)
    axis = np.stack([cen[:, 0], np.zeros(len(cen)), cen[:, 2]], axis=1)
    # 斷面中心：同一個 u 的那一圈的平均
    ring_c = P.mean(axis=1)
    rc = 0.5 * (ring_c[j] + ring_c[j + 1])
    axis[:, 1] = rc[:, 1]
    axis[:, 2] = rc[:, 2]
    s = np.sign(np.einsum("ij,ij->i", n, cen - axis))
    s[s == 0] = 1.0
    return s


# ----------------------------------------------------------------------------- 魟魚
class Manta(VGroup):
    """會拍翅的魟魚。每格依 ValueTracker 重算網格、投影、排序、著色。

    size：模型 1 單位（半翼展）在畫面上的長度（相機距離 dist 時、深度 0 處）。
    center：畫面上看的中心點（相機對準的世界原點畫在這裡）。
    """

    def __init__(self, size=3.0, center=(0.0, 0.0), nu=40, m=12, omega=2.6, phase=0.0,
                 heading=0.0, pitch=0.0, bank=0.0, cam_yaw=0.5, cam_pitch=0.45, dist=14.0,
                 fog=0.05, light=(0.35, 1.0, 0.45), colors=None, auto=True, **kw):
        super().__init__(**kw)
        self.C = dict(MANTA_COLORS, **(colors or {}))
        self.rgb = {k: _rgb(v) for k, v in self.C.items()}
        self.size = float(size)
        self.omega, self.phase = float(omega), float(phase)
        self.dist, self.fog = float(dist), float(fog)
        L = np.asarray(light, float)
        self.L = L / np.linalg.norm(L)
        self.P0, self.u = manta_rings(nu, m)
        self.sign = _outward_sign(self.P0)
        _, self.fj, self.fk = _face_data(self.P0)
        a = (self.fk + 0.5) / m * TAU
        self.face_u = 0.5 * (self.u[self.fj] + self.u[self.fj + 1])
        self.face_v = 0.5 + 0.5 * np.cos(a)              # 1 = 前緣、0 = 後緣
        T = ValueTracker
        self.t = T(0.0)
        self.heading, self.pitch, self.bank = T(heading), T(pitch), T(bank)
        self.px, self.py, self.pz = T(0.0), T(0.0), T(0.0)
        self.cx, self.cy = T(float(center[0])), T(float(center[1]))   # 畫面上的中心
        self.cam_yaw, self.cam_pitch = T(cam_yaw), T(cam_pitch)
        self.grow, self.amp, self.speed = T(1.0), T(1.0), T(1.0)
        self.trackers = [self.t, self.heading, self.pitch, self.bank, self.px, self.py, self.pz,
                         self.cam_yaw, self.cam_pitch, self.grow, self.amp, self.speed, self.cx, self.cy]
        n_lines = 8 + 2 * 3                               # 尾巴 8 段、兩片頭鰭各 3 段
        self.n_slots = len(self.fj) + n_lines
        self.slots = VGroup(*[VMobject() for _ in range(self.n_slots)])
        self.add(self.slots)
        self.drivers = []
        self.auto = auto
        self.last_stats = {}
        self.refresh()
        self.add_updater(lambda mob, dt: mob._tick(dt))

    # ---------------------------------------------------------------- 時間
    def _tick(self, dt):
        if self.auto:
            self.t.increment_value(dt * self.speed.get_value())
        for fn in list(self.drivers):
            fn(self)
        self.refresh()

    def add_driver(self, fn):
        self.drivers.append(fn)
        return self

    # ---------------------------------------------------------------- 幾何
    def model_rot(self):
        return rot_y(self.heading.get_value()) @ rot_x(-self.pitch.get_value()) @ rot_z(self.bank.get_value())

    def cam_rot(self):
        return rot_x(self.cam_pitch.get_value()) @ rot_y(self.cam_yaw.get_value())

    def project(self, W):
        """世界座標 (…, 3) → 畫面座標 (…, 2) 與到相機的距離 (…)。"""
        V = W @ self.cam_rot().T
        d = self.dist
        f = d / np.maximum(d - V[..., 2], 1e-3)
        xy = V[..., :2] * f[..., None] * self.size + np.array([self.cx.get_value(), self.cy.get_value()])
        return xy, d - V[..., 2], V

    def to_world(self, X):
        g = max(self.grow.get_value(), 1e-4)
        pos = np.array([self.px.get_value(), self.py.get_value(), self.pz.get_value()])
        return (X * g) @ self.model_rot().T + pos

    def current_mesh(self):
        t = self.t.get_value()
        kw = dict(omega=self.omega, phase=self.phase, amp=0.36 * self.amp.get_value())
        Q = flapped(self.P0, self.u, t, **kw)
        dy0 = flap_dy(np.zeros(1), t, **kw)[0]
        tail = tail_points()
        tail[:, 1] += dy0
        tz = tail[:, 2]
        tail[:, 0] += _sstep(-0.5, -1.9, tz) * np.sin(t * 0.8 * self.omega / 1.25 + tz * 2.0) * 0.12
        fins = []
        for sx in (-1.0, 1.0):
            F = FIN_POINTS * np.array([sx, 1.0, 1.0])
            F[:, 1] += flap_dy(np.array([0.1]), t, **kw)[0]
            fins.append(F)
        return Q, tail, fins

    # ---------------------------------------------------------------- 著色
    def _shade(self, base, n_world, dist):
        ndl = float(n_world @ self.L)
        diff, back = max(ndl, 0.0), max(-ndl, 0.0)      # back：從下方反射上來的散射光（腹面才不會一片灰）
        c = base * (0.42 + 0.68 * diff + 0.42 * back) + 0.05
        fogk = 1.0 - np.exp(-self.fog * max(dist - self.dist * 0.6, 0.0))
        return c * (1 - fogk) + self.rgb["fog"] * fogk

    def refresh(self):
        Q, tail, fins = self.current_mesh()
        quads, _, _ = _face_data(Q)
        nm = np.cross(quads[:, 2] - quads[:, 0], quads[:, 3] - quads[:, 1]) * self.sign[:, None]
        nm /= np.maximum(np.linalg.norm(nm, axis=1, keepdims=True), 1e-12)
        R = self.model_rot()
        Wq = self.to_world(quads)                       # (F, 4, 3)
        nw = nm @ R.T
        xy, dist, V = self.project(Wq)
        cen_v = V.mean(axis=1)
        nv = nw @ self.cam_rot().T
        to_cam = np.array([0.0, 0.0, self.dist]) - cen_v
        visible = np.einsum("ij,ij->i", nv, to_cam) > 0
        prims = []                                      # (深度, 種類, 資料)
        top = _sstep(-0.2, 0.25, nm[:, 1])
        au = np.abs(self.face_u)
        patch = top * _sstep(0.08, 0.16, au) * (1 - _sstep(0.34, 0.46, au)) * _sstep(0.5, 0.72, self.face_v)
        rim = (1 - top) * _sstep(0.72, 0.95, au)
        for i in np.nonzero(visible)[0]:
            base = self.rgb["belly"] * (1 - top[i]) + self.rgb["back"] * top[i]
            base = base * (1 - 0.55 * patch[i]) + self.rgb["patch"] * 0.55 * patch[i]
            base = base * (1 - 0.6 * rim[i]) + self.rgb["rim"] * 0.6 * rim[i]
            col = self._shade(base, nw[i], float(dist[i].mean()))
            prims.append((float(cen_v[i, 2]), "f", xy[i], _hex(col)))
        # 尾巴與頭鰭：短線段
        g = max(self.grow.get_value(), 1e-4)
        segs = [(tail, lambda k: 0.032 * (1 - k / 9.0))] + [(F, lambda k: 0.045 * (1 - k / 4.4)) for F in fins]
        for pts, wfn in segs:
            Wp = self.to_world(pts)
            pxy, pd, pv = self.project(Wp)
            for k in range(len(pts) - 1):
                depth = float(0.5 * (pv[k, 2] + pv[k + 1, 2]))
                persp = self.dist / max(float(0.5 * (pd[k] + pd[k + 1])), 1e-3)
                width = wfn(k) * g * self.size * persp * 100.0
                col = self._shade(self.rgb["back"], np.array([0.0, 1.0, 0.0]) @ R.T, float(pd[k]))
                prims.append((depth, "l", pxy[k:k + 2], _hex(col), width))
        prims.sort(key=lambda p: p[0])                  # 遠（深度小）先畫
        for s, p in zip(self.slots, prims):
            pts3 = np.c_[p[2], np.zeros(len(p[2]))]
            if p[1] == "f":
                s.set_points_as_corners(np.r_[pts3, pts3[:1]])
                s.set_fill(p[3], 1.0).set_stroke(p[3], 0.9, 1.0)
            else:
                s.set_points_as_corners(pts3)
                s.set_fill(opacity=0).set_stroke(p[3], p[4], 1.0)
        for s in self.slots[len(prims):]:
            s.set_points_as_corners(np.zeros((2, 3)) + np.array([self.cx.get_value(), self.cy.get_value(), 0.0]))
            s.set_fill(opacity=0).set_stroke(width=0, opacity=0)
        self.last_stats = {"faces": int(len(self.fj)), "visible": int(visible.sum()), "prims": len(prims)}
        return self

    def screen_bbox(self):
        """目前魟魚在畫面上的範圍 (xmin, xmax, ymin, ymax)（只算看得到的面）。"""
        Q, _, _ = self.current_mesh()
        xy, _, _ = self.project(self.to_world(Q.reshape(-1, 3)))
        return float(xy[:, 0].min()), float(xy[:, 0].max()), float(xy[:, 1].min()), float(xy[:, 1].max())


# ----------------------------------------------------------------------------- 海水背景
def water_image(path=None, w=1280, h=720, top="#3FA3B5", mid="#0F5A78", bottom="#04182B", seed=0):
    """畫一張水下漸層圖（上亮下暗，頂端中間有一團光），存成 PNG 並回傳路徑。"""
    from PIL import Image
    if path is None:
        path = os.path.join(tempfile.gettempdir(), f"combkit_manta_water_{w}x{h}_{seed}.png")
    if os.path.exists(path):
        return path
    y = np.linspace(0, 1, h)[:, None]
    x = np.linspace(-1, 1, w)[None, :] * (w / h)
    ct, cm, cb = _rgb(top), _rgb(mid), _rgb(bottom)
    k1 = _sstep(0.0, 0.55, y)
    k2 = _sstep(0.45, 1.0, y)
    img = ct * (1 - k1)[..., None] + cm * k1[..., None]
    img = img * (1 - k2)[..., None] + cb * k2[..., None]
    glow = np.exp(-((x * 0.55) ** 2 + (y * 2.2) ** 2))[..., None]
    img = img + 0.22 * glow * np.array([0.75, 0.95, 1.0])
    rng = np.random.default_rng(seed)
    img = img + rng.normal(0, 0.006, img.shape)
    Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8)).save(path)
    return path


class Seawater(Group):
    """背景：漸層圖、幾道會晃的光束、往上漂的小粒子。用 self.add(*sea) 或 self.add(sea)。"""

    def __init__(self, n_rays=7, n_specks=70, seed=1, image_path=None, **kw):
        super().__init__(**kw)
        rng = np.random.default_rng(seed)
        self.bg = ImageMobject(water_image(image_path), height=FRAME_HEIGHT)
        self.bg.set_width(FRAME_WIDTH, stretch=True)
        self.rays = VGroup()
        self.ray_par = []
        for i in range(n_rays):
            x0 = rng.uniform(-6.5, 6.5)
            w0, w1 = rng.uniform(0.25, 0.7), rng.uniform(1.2, 2.6)
            sl = rng.uniform(-0.35, 0.05)
            op = rng.uniform(0.035, 0.08)
            ph, sp = rng.uniform(0, TAU), rng.uniform(0.25, 0.6)
            r = VMobject()
            self.ray_par.append((x0, w0, w1, sl, op, ph, sp))
            self.rays.add(r)
        self.specks = VGroup()
        self.speck_par = []
        for i in range(n_specks):
            rad = rng.uniform(0.012, 0.035)
            c = Circle(radius=rad, n_components=8).set_fill("#CFEFF5", rng.uniform(0.25, 0.7)).set_stroke(width=0)
            c.move_to([rng.uniform(-7.4, 7.4), rng.uniform(-4.2, 4.2), 0])
            self.speck_par.append((rng.uniform(0.04, 0.16), rng.uniform(0, TAU), rng.uniform(0.3, 0.9)))
            self.specks.add(c)
        self.time = 0.0
        self.add(self.bg, self.rays, self.specks)
        self._draw_rays()
        self.add_updater(lambda mob, dt: mob._tick(dt))

    def _draw_rays(self):
        t = self.time
        y0, y1 = FRAME_HEIGHT / 2 + 0.1, -FRAME_HEIGHT / 2 - 0.5
        for r, (x0, w0, w1, sl, op, ph, sp) in zip(self.rays, self.ray_par):
            x = x0 + 0.35 * np.sin(sp * t + ph)
            dx = sl * (y0 - y1)
            pts = np.array([[x - w0 / 2, y0, 0], [x + w0 / 2, y0, 0],
                            [x + dx + w1 / 2, y1, 0], [x + dx - w1 / 2, y1, 0], [x - w0 / 2, y0, 0]])
            r.set_points_as_corners(pts)
            r.set_fill("#E6FBFF", op * (0.75 + 0.25 * np.sin(1.3 * sp * t + 2 * ph))).set_stroke(width=0)

    def _tick(self, dt):
        self.time += dt
        hw, hh = FRAME_WIDTH / 2 + 0.2, FRAME_HEIGHT / 2 + 0.2
        for c, (vy, ph, wob) in zip(self.specks, self.speck_par):
            p = c.get_center()
            nx = p[0] + 0.05 * np.cos(wob * self.time + ph) * dt
            ny = p[1] + vy * dt
            if ny > hh:
                ny = -hh
            c.move_to([nx if abs(nx) < hw else -np.sign(nx) * hw, ny, 0])
        self._draw_rays()


# ----------------------------------------------------------------------------- 自我測試
def check(verbose=True):
    P, u = manta_rings(40, 12)
    assert P.shape == (41, 12, 3) and u.shape == (41,)
    # 左右對稱：x → −x 時網格一樣
    assert np.allclose(P[::-1, :, 0], -P[:, :, 0]) and np.allclose(P[::-1, :, 1:], P[:, :, 1:])
    # 翼尖很薄、中間最厚
    th = P[:, :, 1].max(axis=1)
    assert th[20] == th.max() and th[0] < 0.01 and th[20] > 0.12
    # 拍翅：身體中心只有 −0.1 sin(ωt)，翼尖擺幅 0.36，翼尖相位比 u = 0.5 晚 1.2·0.5/ω
    w = 2.6
    ts = np.linspace(0, TAU / w, 4001)
    assert np.allclose(flap_dy(0.0, ts, omega=w), -0.1 * np.sin(w * ts))
    tip = flap_dy(1.0, ts, omega=w) + 0.1 * np.sin(w * ts)
    half = flap_dy(0.5, ts, omega=w) + 0.1 * np.sin(w * ts)
    assert abs(tip.max() - 0.36) < 1e-4
    lag = (ts[np.argmax(tip)] - ts[np.argmax(half)]) % (TAU / w)
    assert abs(lag - 1.2 * 0.5 / w) < 2e-3, lag
    # 法向量朝外：靜止網格上背面的法向量 y > 0
    quads, j, k = _face_data(P)
    n = np.cross(quads[:, 2] - quads[:, 0], quads[:, 3] - quads[:, 1]) * _outward_sign(P)[:, None]
    a = (k + 0.5) / 12 * TAU
    upper = (np.sin(a) > 0.3) & (np.abs(0.5 * (u[j] + u[j + 1])) < 0.9)
    assert (n[upper, 1] > 0).all()
    if verbose:
        print("manta check: 41x12 rings, symmetric, flap amp 0.36, lag 1.2|u|/omega, outward normals")
    return True


if __name__ == "__main__":
    check()
