# 從 C:\MyFortran\math_proj\attractors\attractor3d.py 複製（Halvorsen／Thomas 吸引子的 GIF）；改那一份再複製過來。
"""
attractor3d.py —— 三維奇異吸引子（Halvorsen、Thomas，可再加）的模擬、Lyapunov 指數與「發光」點雲渲染（numpy + scipy，不需要 manim）。

    SYSTEMS[name]                       dict(f, jac, p, h, x0, scale)：向量場 f(X, **p)（X 形狀 (..., 3)）、Jacobian、預設參數、步長、起點
    rk4(f, X, h, n, every, **p)         整批粒子一起走 RK4，回傳 (n//every+1, ..., 3)
    cloud(name, n_part, t_trans, t_keep, every, seed, **p)
                                        先讓 n_part 個粒子走 t_trans 進入吸引子，再取樣 t_keep → (M, 3) 點雲
    lyapunov(name, T, n_traj, **p)      Benettin + QR 的 Lyapunov 譜（n_traj 條軌道平均），回傳 (λ1, λ2, λ3)
    Camera(axis, tilt, phi)             繞 axis 轉 phi、視線偏離 axis tilt 度的正交投影
    render(P, cam, W, H, ...)           點雲 → RGB 浮點影像（加權直方圖 + 色調壓縮 + 高斯光暈 + 景深淡出），顏色依速度 |f|
    to_gif(frames, out, fps)            全域調色盤 + Floyd–Steinberg，避免逐格閃爍；to_gif_small(…, max_mb=5) 另存縮小版
    symmetrize(P, inversion=False)      補上循環置換的兩個像 → 點雲嚴格 120° 對稱（旋轉 GIF 首尾逐像素相接）
    circ_eigs(c0, c1, c2)               循環矩陣 circ(c0, c1, c2) 的特徵值 c0 + c1 ω^k + c2 ω^2k（對角線上平衡點的 Jacobian 都是循環矩陣）
    equilibria(name, box, n, **p)       隨機起點 fsolve 找平衡點（去重）
    halvorsen_diag(a)                   Halvorsen 對角線平衡點 s* = -(a+8) 與兩個的特徵值公式；平板界 -3(a+8) <= x+y+z <= 0
    thomas_hopf()                       Thomas 的 Hopf 點：tan s = -s/2 ⇒ s_H = 2.288930，b_H = -cos(s_H)/2 = 0.328990
    kaplan_yorke(lam)                   Kaplan–Yorke 維度
    thomas_scan(bs, ...)                一整批 b 同時 RK4：x 的局部極大值（分岔圖）與 λ1(b)
    check()                             斷言：Jacobian = 差分、循環對稱、散度 = -3a / -3b、原點特徵值 (-a-8, 4-a, 4-a)、Lyapunov 和 = 散度、
                                        平衡點個數與特徵值公式、Hopf 點、Thomas 的 λ1(b) 在混沌帶與穩定區的符號
"""
import numpy as np
from scipy.ndimage import gaussian_filter


# ---------------------------------------------------------------- 系統
def halvorsen(X, a=1.4):
    x, y, z = X[..., 0], X[..., 1], X[..., 2]
    return np.stack([-a * x - 4 * y - 4 * z - y * y,
                     -a * y - 4 * z - 4 * x - z * z,
                     -a * z - 4 * x - 4 * y - x * x], -1)


def halvorsen_jac(X, a=1.4):
    x, y, z = X[..., 0], X[..., 1], X[..., 2]
    J = np.empty(X.shape[:-1] + (3, 3))
    J[..., 0, :] = np.stack([np.full_like(x, -a), -4 - 2 * y, np.full_like(x, -4.0)], -1)
    J[..., 1, :] = np.stack([np.full_like(x, -4.0), np.full_like(x, -a), -4 - 2 * z], -1)
    J[..., 2, :] = np.stack([-4 - 2 * x, np.full_like(x, -4.0), np.full_like(x, -a)], -1)
    return J


def thomas(X, b=0.208186):
    x, y, z = X[..., 0], X[..., 1], X[..., 2]
    return np.stack([np.sin(y) - b * x, np.sin(z) - b * y, np.sin(x) - b * z], -1)


def thomas_jac(X, b=0.208186):
    x, y, z = X[..., 0], X[..., 1], X[..., 2]
    o, m = np.zeros_like(x), np.full_like(x, -b)
    J = np.empty(X.shape[:-1] + (3, 3))
    J[..., 0, :] = np.stack([m, np.cos(y), o], -1)
    J[..., 1, :] = np.stack([o, m, np.cos(z)], -1)
    J[..., 2, :] = np.stack([np.cos(x), o, m], -1)
    return J


SYSTEMS = {
    "halvorsen": dict(f=halvorsen, jac=halvorsen_jac, p=dict(a=1.4), h=0.004, x0=(-5.0, 0.0, 0.0)),
    "thomas": dict(f=thomas, jac=thomas_jac, p=dict(b=0.208186), h=0.04, x0=(1.0, 0.5, -0.3)),
}


def _par(name, p):
    q = dict(SYSTEMS[name]["p"])
    q.update(p)
    return q


# ---------------------------------------------------------------- 積分
def rk4_step(f, X, h, **p):
    k1 = f(X, **p)
    k2 = f(X + 0.5 * h * k1, **p)
    k3 = f(X + 0.5 * h * k2, **p)
    k4 = f(X + h * k3, **p)
    return X + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


def rk4(f, X, h, n, every=1, **p):
    X = np.array(X, float)
    out = [X.copy()]
    for i in range(1, n + 1):
        X = rk4_step(f, X, h, **p)
        if i % every == 0:
            out.append(X.copy())
    return np.array(out)


def on_attractor(name, n_part=1, t_trans=200.0, seed=0, spread=0.5, **p):
    """n_part 個已經落在吸引子上的點（起點附近隨機撒，再走 t_trans）。"""
    S = SYSTEMS[name]
    q = _par(name, p)
    rng = np.random.default_rng(seed)
    X = np.asarray(S["x0"], float) + spread * rng.standard_normal((n_part, 3))
    h = S["h"]
    for _ in range(int(round(t_trans / h))):
        X = rk4_step(S["f"], X, h, **q)
    ok = np.isfinite(X).all(1) & (np.abs(X).max(1) < 1e3)
    return X[ok]


def cloud(name, n_part=4000, t_trans=200.0, t_keep=60.0, every=2, seed=0, **p):
    """吸引子的點雲 (M, 3)：n_part 條軌道各取 t_keep 時間、每 every 步一點。"""
    S = SYSTEMS[name]
    q = _par(name, p)
    X = on_attractor(name, n_part, t_trans, seed, **p)
    traj = rk4(S["f"], X, S["h"], int(round(t_keep / S["h"])), every, **q)
    P = traj.reshape(-1, 3)
    return P[np.isfinite(P).all(1)]


def symmetrize(P, inversion=False):
    """補上循環置換 (x,y,z) → (y,z,x) 的兩個像（Thomas 可再加 -P）：點雲在繞 (1,1,1) 轉 120° 下嚴格不變，旋轉動畫首尾逐像素相接。"""
    Q = [P, P[:, [1, 2, 0]], P[:, [2, 0, 1]]]
    if inversion:
        Q += [-q for q in Q]
    return np.concatenate(Q, 0)


# ---------------------------------------------------------------- Lyapunov
def lyapunov(name, T=400.0, n_traj=8, renorm=10, t_trans=200.0, seed=1, per=False, **p):
    """Benettin–QR：切向量與狀態用同一個 RK4 一起走，每 renorm 步做一次 QR。回傳由大到小的 (λ1, λ2, λ3)。"""
    S = SYSTEMS[name]
    q = _par(name, p)
    f, jac, h = S["f"], S["jac"], S["h"]
    X = on_attractor(name, n_traj, t_trans, seed, **p)
    Q = np.broadcast_to(np.eye(3), (len(X), 3, 3)).copy()

    def F(X, Q):
        return f(X, **q), jac(X, **q) @ Q

    acc = np.zeros((len(X), 3))
    n = int(round(T / h))
    for i in range(1, n + 1):
        k1x, k1q = F(X, Q)
        k2x, k2q = F(X + 0.5 * h * k1x, Q + 0.5 * h * k1q)
        k3x, k3q = F(X + 0.5 * h * k2x, Q + 0.5 * h * k2q)
        k4x, k4q = F(X + h * k3x, Q + h * k3q)
        X = X + h / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
        Q = Q + h / 6 * (k1q + 2 * k2q + 2 * k3q + k4q)
        if i % renorm == 0:
            Q, R = np.linalg.qr(Q)
            d = np.diagonal(R, axis1=1, axis2=2)
            acc += np.log(np.abs(d))
            Q = Q * np.sign(d)[:, None, :]
    lam = acc / (n * h)
    if per:
        return np.sort(lam, 1)[:, ::-1]
    return tuple(np.sort(lam.mean(0))[::-1])


# ---------------------------------------------------------------- 渲染
def _unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def rot(axis, ang):
    """繞 axis 轉 ang（弧度）的旋轉矩陣（Rodrigues）。"""
    k = _unit(axis)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * K @ K


class Camera:
    """物體先繞 axis 轉 phi 度；觀察方向 = axis 往 side 方向傾 tilt 度；axis 在畫面上朝上。"""

    def __init__(self, axis=(1, 1, 1), tilt=30.0, phi=0.0, side=(1, -1, 0), roll=0.0):
        d = _unit(axis)
        s = _unit(np.asarray(side, float) - np.dot(side, d) * d)
        t = np.radians(tilt)
        c = np.cos(t) * d + np.sin(t) * s           # 從場景指向觀察者
        right = _unit(np.cross(d, c)) if tilt else _unit(np.cross(d, s))
        up = np.cross(c, right)
        r = np.radians(roll)                        # 畫面內再轉 roll 度
        right, up = np.cos(r) * right + np.sin(r) * up, -np.sin(r) * right + np.cos(r) * up
        self.M = np.array([right, up, c])
        self.R = rot(d, np.radians(phi))

    def project(self, P, center):
        """(N, 3) → (N, 3)：(u 往右, v 往上, depth 越大越靠近觀察者)。"""
        return (np.asarray(P) - center) @ (self.M @ self.R).T


def palette(name="ember"):
    """把 t ∈ [0, 1] 映到 RGB 的分段線性色帶。"""
    P = {
        "ember": ["#2b1b6b", "#5b2a9b", "#b43a8f", "#f0605d", "#ffb347", "#fff1c1"],
        "ice": ["#0b2a5b", "#1565a8", "#22a1c4", "#5ee0d0", "#c7fff0", "#ffffff"],
        "aurora": ["#1d1a5e", "#3b3fb0", "#1fa3a3", "#7fe08a", "#f5e663", "#fff8d6"],
    }[name]
    C = np.array([[int(c[i:i + 2], 16) / 255 for i in (1, 3, 5)] for c in P])
    xs = np.linspace(0, 1, len(C))

    def cmap(t):
        t = np.clip(t, 0, 1)
        return np.stack([np.interp(t, xs, C[:, k]) for k in range(3)], -1)
    return cmap


def speed_t(name, P, lo=2.0, hi=98.0, **p):
    """每點的速度 |f| 依百分位數壓到 [0, 1]（循環置換下不變，所以 120° 轉一圈的動畫首尾相接）。"""
    s = np.linalg.norm(SYSTEMS[name]["f"](P, **_par(name, p)), axis=1)
    a, b = np.percentile(s, [lo, hi])
    return np.clip((s - a) / (b - a), 0, 1)


def render(P, cam, W=640, H=640, center=None, radius=None, colors=None, weights=None,
           gain=2.2, glow=(0.55, 0.35), sigmas=(2.0, 9.0), depth_cue=0.55, ss=2, ref=None,
           fill=0.88):
    """點雲 → (H, W, 3) 浮點影像 ∈ [0, 1]（不含背景）。ss = 超取樣倍數；ref 固定亮度尺度（動畫逐格一致）。"""
    if center is None:
        center = P.mean(0)
    Q = cam.project(P, center)
    if radius is None:
        radius = np.percentile(np.hypot(Q[:, 0], Q[:, 1]), 99.9)
    Ws, Hs = W * ss, H * ss
    sc = fill * 0.5 * min(Ws, Hs) / radius
    ix = (Q[:, 0] * sc + Ws / 2).astype(np.int64)
    iy = (Hs / 2 - Q[:, 1] * sc).astype(np.int64)
    ok = (ix >= 0) & (ix < Ws) & (iy >= 0) & (iy < Hs)
    dz = Q[:, 2]
    dn = (dz - dz.min()) / (np.ptp(dz) + 1e-12)
    w = (1 - depth_cue) + depth_cue * dn
    if weights is not None:
        w = w * weights
    if colors is None:
        colors = np.ones((len(P), 3))
    idx = (iy * Ws + ix)[ok]
    acc = np.stack([np.bincount(idx, (w * colors[:, k])[ok], Ws * Hs) for k in range(3)], -1)
    acc = acc.reshape(Hs, Ws, 3).reshape(H, ss, W, ss, 3).mean((1, 3))
    lum = acc.sum(-1)
    if ref is None:
        nz = lum[lum > 0]
        ref = np.percentile(nz, 99.5) if nz.size else 1.0
    img = 1 - np.exp(-gain * acc / ref)
    out = img.copy()
    for g, s in zip(glow, sigmas):
        out += g * gaussian_filter(img, (s, s, 0))
    return np.clip(out, 0, 1), ref


def background(W, H, inner="#141a33", outer="#05060c"):
    c0 = np.array([int(inner[i:i + 2], 16) / 255 for i in (1, 3, 5)])
    c1 = np.array([int(outer[i:i + 2], 16) / 255 for i in (1, 3, 5)])
    y, x = np.mgrid[0:H, 0:W]
    r = np.hypot((x - W / 2) / (0.75 * W), (y - H / 2) / (0.75 * H))
    t = np.clip(r, 0, 1)[..., None] ** 1.3
    return c0 * (1 - t) + c1 * t


def screen(bg, img):
    """螢幕混合：1 - (1-a)(1-b)，亮處不會爆掉。"""
    return 1 - (1 - bg) * (1 - img)


def to_gif(frames, out, fps=25, n_sample=8, colors=255):
    """frames：uint8 (H, W, 3) 串列。取 n_sample 格建全域調色盤，再逐格 Floyd–Steinberg。"""
    from PIL import Image
    idx = np.linspace(0, len(frames) - 1, min(n_sample, len(frames))).astype(int)
    strip = np.concatenate([frames[i][::2, ::2] for i in idx], 0)
    pal = Image.fromarray(strip).quantize(colors, method=Image.Quantize.MEDIANCUT)
    ims = [Image.fromarray(f).quantize(palette=pal, dither=Image.Dither.FLOYDSTEINBERG) for f in frames]
    ims[0].save(out, save_all=True, append_images=ims[1:], duration=int(round(1000 / fps)),
                loop=0, optimize=False, disposal=1)


def to_gif_small(frames, out, fps=25, max_mb=5.0):
    """同樣的格數，邊長依 0.8、0.7、… 縮到檔案 < max_mb，存成 <名稱>_small.gif；回傳 (路徑, 縮放比)。"""
    from pathlib import Path
    from PIL import Image
    out = Path(out)
    small = out.with_name(out.stem + "_small.gif")
    for s in (0.8, 0.7, 0.6, 0.5, 0.4):
        H, W = frames[0].shape[:2]
        sz = (int(W * s) // 2 * 2, int(H * s) // 2 * 2)
        fr = [np.asarray(Image.fromarray(f).resize(sz, Image.LANCZOS)) for f in frames]
        to_gif(fr, small, fps)
        if small.stat().st_size < max_mb * 1e6:
            return small, s
    return small, s


# ---------------------------------------------------------------- 理論（attractors_note.tex）
def circ_eigs(c0, c1, c2):
    w = np.exp(2j * np.pi / 3)
    return np.array([c0 + c1 + c2, c0 + c1 * w + c2 * w * w, c0 + c1 * w * w + c2 * w])


def equilibria(name, box=None, n=4000, seed=0, tol=1e-10, **p):
    """在 [-box, box]³ 撒 n 個起點用 fsolve 找 f = 0 的解（去重）。Thomas 預設 box = 1/b（吸收立方體）。"""
    from scipy.optimize import fsolve
    q = _par(name, p)
    f = SYSTEMS[name]["f"]
    if box is None:
        box = 1 / q["b"] if name == "thomas" else 30.0
    rng = np.random.default_rng(seed)
    R = []
    for X0 in rng.uniform(-box, box, (n, 3)):
        X, _, ier, _ = fsolve(lambda X: f(X, **q), X0, full_output=True)
        if ier == 1 and np.abs(f(X, **q)).max() < tol and not any(np.abs(X - r).max() < 1e-6 for r in R):
            R.append(X)
    return np.array(R)


def halvorsen_diag(a=1.4):
    """對角線 x = y = z = s：ṡ = -s(a + 8 + s) ⇒ s = 0、s* = -(a+8)。Jacobian 是循環矩陣 circ(-a, -4-2s, -4)。
    S = x+y+z 滿足 Ṡ <= -S(a+8+S)/3 ⇒ 吸引子在平板 -3(a+8) <= S <= 0 裡，S < -3(a+8) 的起點有限時間爆破。"""
    s = -(a + 8)
    return dict(s_star=s, eig0=circ_eigs(-a, -4, -4), eig_star=circ_eigs(-a, -4 - 2 * s, -4), slab=(3 * s, 0.0))


def thomas_hopf():
    """對角線平衡點 (s,s,s)：sin s = b s，Jacobian = circ(-b, cos s, 0)，複特徵值實部 -b - cos(s)/2 = 0
    ⇒ b = -cos(s)/2，代回 sin s = b s ⇒ tan s = -s/2。回傳 (s_H, b_H)。"""
    from scipy.optimize import brentq
    sH = brentq(lambda s: np.tan(s) + s / 2, 1.6, 3.0, xtol=1e-15)
    return sH, -np.cos(sH) / 2


def kaplan_yorke(lam):
    lam = np.sort(np.asarray(lam, float))[::-1]
    c = np.cumsum(lam)
    j = int(np.sum(c >= 0))
    return float(len(lam)) if j == len(lam) else j + c[j - 1] / abs(lam[j]) if j > 0 else 0.0


def thomas_scan(bs, h=0.04, t_trans=1500.0, t_keep=600.0, seed=5):
    """一整批 b 同時走 RK4（含切向量）。回傳 (pb, px, lam1)：每個 x 的局部極大值 (b, x) 與 λ1(b)。"""
    bs = np.asarray(bs, float)
    rng = np.random.default_rng(seed)
    X = rng.uniform(-0.5, 0.5, (len(bs), 3)) + np.array([0.6, 0.0, -0.3])
    V = np.tile([1.0, 0.0, 0.0], (len(bs), 1))
    bb = bs[:, None]

    def F(X, V):
        return np.sin(np.roll(X, -1, 1)) - bb * X, np.cos(np.roll(X, -1, 1)) * np.roll(V, -1, 1) - bb * V

    def step(X, V):
        k1, l1 = F(X, V)
        k2, l2 = F(X + h / 2 * k1, V + h / 2 * l1)
        k3, l3 = F(X + h / 2 * k2, V + h / 2 * l2)
        k4, l4 = F(X + h * k3, V + h * l3)
        return X + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), V + h / 6 * (l1 + 2 * l2 + 2 * l3 + l4)

    for _ in range(int(t_trans / h)):
        X, V = step(X, V)
        V /= np.linalg.norm(V, axis=1, keepdims=True)
    pts_b, pts_x, logs = [], [], np.zeros(len(bs))
    xm2, xm1 = None, X[:, 0].copy()
    for _ in range(int(t_keep / h)):
        X, V = step(X, V)
        nv = np.linalg.norm(V, axis=1)
        logs += np.log(nv)
        V /= nv[:, None]
        x = X[:, 0]
        if xm2 is not None:
            pk = (xm1 > xm2) & (xm1 >= x)
            pts_b.append(bs[pk])
            pts_x.append(xm1[pk])
        xm2, xm1 = xm1, x.copy()
    return np.concatenate(pts_b), np.concatenate(pts_x), logs / t_keep


# ---------------------------------------------------------------- 檢查
def check(verbose=True):
    rng = np.random.default_rng(3)
    X = rng.standard_normal((50, 3)) * 3
    sig = X[:, [1, 2, 0]]
    for name in SYSTEMS:
        S = SYSTEMS[name]
        f, jac, q = S["f"], S["jac"], S["p"]
        # Jacobian 與差分一致
        e = 1e-6
        Jn = np.stack([(f(X + e * np.eye(3)[k], **q) - f(X - e * np.eye(3)[k], **q)) / (2 * e) for k in range(3)], -1)
        assert np.abs(Jn - jac(X, **q)).max() < 1e-6, name
        # 循環對稱：f(σX) = σ f(X)
        assert np.allclose(f(sig, **q), f(X, **q)[:, [1, 2, 0]]), name
    a, b = SYSTEMS["halvorsen"]["p"]["a"], SYSTEMS["thomas"]["p"]["b"]
    assert np.allclose(np.trace(halvorsen_jac(X), axis1=1, axis2=2), -3 * a)
    assert np.allclose(np.trace(thomas_jac(X), axis1=1, axis2=2), -3 * b)
    ev = np.sort(np.linalg.eigvals(halvorsen_jac(np.zeros(3))).real)
    assert np.allclose(ev, [-a - 8, 4 - a, 4 - a])
    # Thomas 也對 X → -X 對稱
    assert np.allclose(thomas(-X), -thomas(X))
    # 120° 旋轉就是循環置換；symmetrize 後的點雲投影在 phi 與 phi + 120° 完全一樣
    assert np.allclose(rot((1, 1, 1), 2 * np.pi / 3), np.eye(3)[[2, 0, 1]])
    P = symmetrize(rng.standard_normal((40, 3)))
    Q0 = Camera(tilt=30, phi=10).project(P, 0)
    Q1 = Camera(tilt=30, phi=130).project(P, 0)
    assert np.allclose(np.sort(Q0, 0), np.sort(Q1, 0))
    res = {}
    for name, T, p, div in (("halvorsen", 100.0, {}, -3 * a), ("thomas", 1000.0, dict(b=0.18), -3 * 0.18)):
        lam = lyapunov(name, T=T, n_traj=4, **p)
        assert abs(sum(lam) - div) < 0.02 * abs(div), (name, lam)
        assert lam[0] > 0.01 and abs(lam[1]) < 0.03, (name, lam)
        res[name] = lam
        if verbose:
            print(name, p, "λ =", ", ".join(f"{v:+.4f}" for v in lam), " 和 =", f"{sum(lam):+.4f}", " 散度 =", f"{div:+.4f}")
    # 理論：平衡點與特徵值公式、Hopf 點、λ1(b) 的符號
    hd = halvorsen_diag(a)
    E = equilibria("halvorsen", n=600)
    assert len(E) == 2, E
    assert any(np.allclose(e, hd["s_star"]) for e in E) and any(np.allclose(e, 0) for e in E)
    assert np.allclose(np.sort_complex(np.linalg.eigvals(halvorsen_jac(np.full(3, hd["s_star"]), a=a))),
                       np.sort_complex(hd["eig_star"]))
    assert [len(equilibria("thomas", n=n, b=bq)) for bq, n in ((0.5, 600), (0.3, 1500))] == [3, 15]
    sH, bH = thomas_hopf()
    ev = circ_eigs(-bH, np.cos(sH), 0)
    assert abs(np.sin(sH) - bH * sH) < 1e-12 and abs(ev.real[1]) < 1e-12 and abs(bH - 0.328990) < 1e-6
    assert np.allclose(np.sort_complex(np.linalg.eigvals(thomas_jac(np.full(3, sH), b=bH))), np.sort_complex(ev))
    assert abs(kaplan_yorke(res["halvorsen"]) - 2.14) < 0.02
    _, _, l1 = thomas_scan(np.array([0.18, 0.35]), t_trans=500, t_keep=400)
    assert l1[0] > 0.02 and l1[1] < -0.01, l1
    if verbose:
        print(f"平衡點：Halvorsen 2 個（0 與 s* = {hd['s_star']:.1f}），Thomas b = 0.5 / 0.3 有 3 / 15 個；"
              f"Hopf s_H = {sH:.6f}, b_H = {bH:.6f}；D_KY(Halvorsen) = {kaplan_yorke(res['halvorsen']):.3f}；"
              f"λ1(b = 0.18) = {l1[0]:+.3f}，λ1(b = 0.35) = {l1[1]:+.3f}")
    print("attractor3d 全部驗證通過")
    return res


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
