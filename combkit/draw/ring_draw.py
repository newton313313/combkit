# 由 combkit/tools/sync_from_sugiyama_ring.py 從 sugiyama_ring 專案的 codes/utils/ring_draw.py 複製；請改 sugiyama_ring 那份再同步。
r"""
ring_draw.py —— sugiyama_ring 的畫圖模組（ManimGL 1.7.2；數學一律由 utils\ring_ovm.py 算）

（相對路徑以 C:\mypython\manim\projects\sugiyama_ring\codes\ 為基準。）場景裡記作 RD：

    from utils import ring_ovm as RO
    from utils import ring_draw as RD

    ring = RD.RingRoad(center=LEFT * 3, radius=2.2)          # 路面；ring.point(x) 把路座標 x [m] 換成畫面點（逆時針＝前進方向）
    cars = RD.CarSet(ring, n=22, style="car")                # 22 台小車（style="doro" 用 Doro 小圖＋速度色環）
    sim = RO.run()                                           # 主設定的模擬（有快取；output_dt = 0.15 s）
    clock = RD.SimClock(sim, cars)                           # cars 會跟著 clock.t 更新
    scene.add(ring, cars); clock.play(scene, 60.0, run_time=6)   # 把模擬從目前時刻播到 60 s，用 6 秒

    st = RD.SpaceTime(sim, t0=150, t1=260, width=6, height=4)  # 時空圖：世界線（灰）＋每團塞車中心（紅點）
    RD.speed_color(v)     車速 [m/s] → 顏色（慢紅、中黃、快藍；與 traffic027 的 RdYlBu 一致）
    RD.speed_legend()     小色條；RD.source_tag() 右上角「模型模擬，非論文實測」；RD.polyline(points, color)

所有 updater 都用閉包（不用帶預設參數的 lambda）。檔尾自我測試：python utils/ring_draw.py（在 codes\ 裡）。
"""
import sys
from pathlib import Path

import numpy as np
from manimlib import *  # noqa: F401,F403

HERE = Path(__file__).resolve().parent
ASSETS = HERE.parent / "assets"
DORO = ASSETS / "doro_sprite.png"

ROAD_COLOR = "#3A3F47"
LANE_COLOR = "#8A939E"
WORLDLINE_COLOR = "#7F8C99"
JAM_COLOR = "#E8505B"
SLOW, MID, FAST = "#D73027", "#FEE08B", "#4575B4"
V_TOP = 10.76                    # m/s，色階上限（≈ vmax）


# ============================================================================= 顏色
def speed_color(v, vmax=V_TOP):
    """車速 [m/s] → 顏色：0 紅、中間黃、vmax 藍。"""
    a = float(np.clip(v / vmax, 0.0, 1.0))
    c1, c2, b = (SLOW, MID, a / 0.5) if a < 0.5 else (MID, FAST, (a - 0.5) / 0.5)
    rgb = (1 - b) * hex_to_rgb(c1) + b * hex_to_rgb(c2)
    return rgb_to_hex(rgb)


def speed_legend(width=2.4, height=0.16, n=12, font_size=20):
    """色條＋兩端標籤（0、39 km/h）。"""
    cells = VGroup(*[Rectangle(width=width / n, height=height).set_stroke(width=0)
                     .set_fill(speed_color(V_TOP * (k + 0.5) / n), 1) for k in range(n)]).arrange(RIGHT, buff=0)
    lo = Tex(r"0", font_size=font_size).next_to(cells, LEFT, buff=0.1)
    hi = Tex(r"39\ \mathrm{km/h}", font_size=font_size).next_to(cells, RIGHT, buff=0.1)
    title = Text("車速", font="Microsoft JhengHei", font_size=font_size).next_to(cells, UP, buff=0.08)
    return VGroup(cells, lo, hi, title)


def source_tag(text="模型模擬，非論文實測", font_size=18):
    """右上角的小字：提醒畫面上的是模擬。"""
    tag = Text(text, font="Microsoft JhengHei", font_size=font_size, color=GREY_B)
    tag.to_corner(UR, buff=0.3)
    return tag


def polyline(points, color=WHITE, width=3.0):
    pts = [np.array([p[0], p[1], 0.0]) if len(p) == 2 else np.asarray(p, float) for p in points]
    return VMobject().set_points_as_corners(pts).set_stroke(color, width)


# ============================================================================= 環形道路
class RingRoad(VGroup):
    """圓環路面。路座標 x ∈ [0, L) 從正下方開始、逆時針（＝車子前進方向）。"""

    def __init__(self, center=ORIGIN, radius=2.2, length=230.0, road_width=22.0, **kwargs):
        super().__init__(**kwargs)
        self.c = np.asarray(center, float)
        self.r = radius
        self.L = length
        road = Circle(radius=radius).move_to(self.c).set_stroke(ROAD_COLOR, road_width)
        lane = DashedVMobject(Circle(radius=radius).move_to(self.c), num_dashes=46).set_stroke(LANE_COLOR, 1.2)
        self.add(road, lane)

    def angle(self, x):
        return -PI / 2 + TAU * (np.asarray(x, float) % self.L) / self.L

    def point(self, x, dr=0.0):
        th = self.angle(x)
        return self.c + (self.r + dr) * np.array([np.cos(th), np.sin(th), 0.0])


# ============================================================================= 車
def _car_shape(width=0.30, height=0.15):
    return RoundedRectangle(width=width, height=height, corner_radius=0.05).set_stroke(BLACK, 1.0)


class CarSet(Group):
    """n 台車沿著 RingRoad。style="car"：小車（車頭朝前進方向、填色＝車速）；style="doro"：Doro 小圖＋速度色環。"""

    def __init__(self, ring, n=22, style="car", size=0.30, **kwargs):
        super().__init__(**kwargs)
        self.ring = ring
        self.style = style
        self.n = n
        self._angles = np.zeros(n)
        for _ in range(n):
            if style == "doro":
                halo = Circle(radius=0.62 * size).set_stroke(speed_color(V_TOP), 3).set_fill(BLACK, 0.0)
                img = ImageMobject(str(DORO), height=1.15 * size)
                self.add(Group(halo, img))
            else:
                self.add(_car_shape(size, size / 2).set_fill(speed_color(V_TOP), 1))
        self.set_state(np.arange(n) * ring.L / n, np.full(n, V_TOP * 0.77))

    def set_state(self, x, v):
        """x：路座標 [m]（可以是未取模的展開座標），v：車速 [m/s]。"""
        for k, car in enumerate(self.submobjects):
            p = self.ring.point(x[k])
            col = speed_color(v[k])
            if self.style == "doro":
                car.move_to(p)
                car[0].set_stroke(col, 3)
            else:
                th = float(self.ring.angle(x[k])) + PI / 2      # 切線方向
                car.rotate(th - self._angles[k])
                self._angles[k] = th
                car.move_to(p)
                car.set_fill(col, 1)
        return self

    def highlight(self, k, color=WHITE, radius=0.28):
        """跟著第 k 台車的圓圈（回傳的 Mobject 要另外 add；用 follow_updater 綁定）。"""
        ring = Circle(radius=radius).set_stroke(color, 2.5)

        def upd(m, dt):
            m.move_to(self.submobjects[k].get_center())
        ring.add_updater(upd)
        return ring


class SimClock:
    """用 ValueTracker 播放模擬：cars（以及之後 add_listener 的函式）跟著 self.t 更新。"""

    def __init__(self, sim, cars=None, t=0.0):
        self.sim = sim
        self.t = ValueTracker(float(t))
        self.dt_out = float(sim.time[1] - sim.time[0])
        self.listeners = []
        if cars is not None:
            self.attach(cars)

    def index(self, t=None):
        t = self.t.get_value() if t is None else t
        return int(np.clip(round((t - self.sim.time[0]) / self.dt_out), 0, len(self.sim.time) - 1))

    def attach(self, cars):
        def upd(m, dt):
            i = self.index()
            m.set_state(self.sim.x[i], self.sim.v[i])
        cars.add_updater(upd)
        upd(cars, 0)
        return cars

    def play(self, scene, t_end, run_time=4.0, **kwargs):
        scene.play(self.t.animate.set_value(float(t_end)), run_time=run_time, rate_func=linear, **kwargs)


# ============================================================================= 時空圖
class SpaceTime(VGroup):
    """x（路座標 0–L，往右＝往前）× t（往上）的時空圖：灰色世界線、紅點＝每團塞車的中心。

    st.axes 是 manimlib 的 Axes；st.c2p(x, t) 換畫面點。jam_stride：每隔幾秒畫一次塞車中心。
    """

    def __init__(self, sim, t0=150.0, t1=260.0, width=6.0, height=4.0, line_stride=0.75,
                 jam_stride=2.25, show_jams=True, line_color=WORLDLINE_COLOR, **kwargs):
        super().__init__(**kwargs)
        L = sim.cfg.length
        self.sim, self.t0, self.t1 = sim, t0, t1
        # ManimGL 1.7.2 的 Axes 一定從 0 畫軸；範圍不含 0 時外框會變得很大，所以縱軸用 t - t0（標籤仍寫真實的 t）
        self.axes = Axes(x_range=(0, L, 50), y_range=(0, t1 - t0, 20), width=width, height=height,
                         axis_config={"stroke_color": GREY_B, "include_tip": False})
        self.add(self.axes)
        xl = Tex(r"x\ (\mathrm{m})", font_size=24).next_to(self.axes.x_axis, DOWN, buff=0.15).align_to(self.axes.x_axis, RIGHT)
        tl = Tex(r"t\ (\mathrm{s})", font_size=24).next_to(self.axes.y_axis, UP, buff=0.1)
        ticks = VGroup(*[Tex(str(v), font_size=20).next_to(self.c2p(v, t0), DOWN, buff=0.08) for v in (0, 100, 200)])
        tticks = VGroup(*[Tex(str(int(v)), font_size=20).next_to(self.c2p(0, v), LEFT, buff=0.08)
                          for v in np.arange(np.ceil(t0 / 20) * 20, t1 + 1e-9, 20)])
        self.labels = VGroup(xl, tl, ticks, tticks)
        self.add(self.labels)
        stride = max(1, int(round(line_stride / (sim.time[1] - sim.time[0]))))
        sel = np.nonzero((sim.time >= t0) & (sim.time <= t1))[0][::stride]
        self.lines = VGroup()
        for j in range(sim.cfg.n):
            xs = sim.x[sel, j] % L
            ts = sim.time[sel]
            cut = np.nonzero(np.diff(xs) < -L / 2)[0] + 1
            for a, b in zip(np.r_[0, cut], np.r_[cut, len(xs)]):
                if b - a >= 2:
                    self.lines.add(polyline([self.c2p(x, t) for x, t in zip(xs[a:b], ts[a:b])], line_color, 1.4))
        self.add(self.lines)
        self.jams = VGroup()
        if show_jams:
            jstride = max(1, int(round(jam_stride / (sim.time[1] - sim.time[0]))))
            vth = None
            for i in np.nonzero((sim.time >= t0) & (sim.time <= t1))[0][::jstride]:
                if vth is None:
                    lo, hi = np.percentile(sim.v, [5, 95])
                    vth = (lo + hi) / 2
                for xc in _jam_centers(sim, i, vth):
                    self.jams.add(Dot(self.c2p(xc, sim.time[i]), radius=0.035, fill_color=JAM_COLOR))
            self.add(self.jams)

    def c2p(self, x, t):
        """路座標 x [m]、真實時間 t [s] → 畫面點。"""
        return self.axes.c2p(x, t - self.t0)


def _ro():
    """數學模組：sugiyama_ring 的 utils 套件裡用 `from . import`，複製到 combkit/draw/ 後用 `from .. import`；直接執行本檔時退回 sys.path。"""
    try:
        from . import ring_ovm as RO
    except ImportError:
        try:
            from .. import ring_ovm as RO
        except (ImportError, ValueError):
            sys.path.insert(0, str(HERE.parent))
            from utils import ring_ovm as RO
    return RO


def _jam_centers(sim, i, vth):
    return _ro().jam_centers(sim, i, vth)


# ============================================================================= 自我測試
def check():
    RO = _ro()

    ring = RingRoad(center=np.array([1.0, 0.5, 0.0]), radius=2.0)
    assert np.allclose(ring.point(0.0), [1.0, -1.5, 0.0])                    # 正下方
    assert np.allclose(ring.point(57.5), [3.0, 0.5, 0.0])                    # 四分之一圈 → 右側（逆時針）
    assert np.allclose(ring.point(230.0 + 57.5), ring.point(57.5))           # 展開座標取模
    assert speed_color(0.0) == SLOW.upper() and speed_color(V_TOP) == FAST.upper()
    sim = RO.run()
    cars = CarSet(ring, n=22, style="car")
    clock = SimClock(sim, cars)
    clock.t.set_value(100.0)
    i = clock.index()
    assert abs(sim.time[i] - 100.0) <= clock.dt_out / 2 + 1e-9
    cars.update(0)
    assert np.allclose(cars[3].get_center(), ring.point(sim.x[i, 3]))
    doros = CarSet(ring, n=22, style="doro")
    doros.set_state(sim.x[i], sim.v[i])
    assert np.allclose(doros[5].get_center(), ring.point(sim.x[i, 5]), atol=1e-6)
    st = SpaceTime(sim, t0=150, t1=260)
    assert abs(st.axes.get_height() - 4.0) < 0.2 and np.allclose(st.c2p(0, 150), st.axes.c2p(0, 0))
    assert len(st.lines) >= 22 and len(st.jams) > 20
    assert all(len(l.get_points()) <= 3 * 160 for l in st.lines)
    print("ring_draw：全部驗證通過")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
