# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_neural.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_neural.py —— Lynch《Dynamical Systems with Applications using Python》第 20 章「Neural Networks」（場景別名 D20）
（純 Python＋numpy／scipy／sympy；不 import manim；numba 不需要（最慢的是 81 個神經元的回憶統計與 OGY 等待時間，靠 .npz 快取）。
第 20 章的基礎代理人建立；結構照 ds_control.py：檔頭 docstring 就是 API，card20(part) 是畫面數字，check20() 用第二法核對每個數字。
為什麼另開一個檔、不接在 ds_apps 後面：第 20 章的三塊（學習律、Hopfield、神經模組）和第 16 章的光學完全無關，又要自己的快取與 Sage 對照檔；
照第 18、19 章（ds_image、ds_control）一章一檔，場景代理人只要讀一個檔頭。）

第 20 章：神經網路（書 pp. 519–555、解答 pp. 640–641；公式與書上錯誤見 ref\\md\\ch20_formulas.md，計畫見 notes\\plan_ch20.md；`from utils import ds_neural as D20`）
**數值結果（訓練誤差、Lyapunov 指數、回憶成功率、等待時間、遲滯的跳點）是數值佐證，不是證明**；設定（起點、步數、學習率、亂數種子）都寫在函式的預設值裡。
Sage 對照：codes\\sage_check\\ds_neural_sage.py 在 WSL 的 SageMath 10.9 算出的值存在 ds_neural_sage.json（進 git），check20() 讀它比對（平常不需要 Sage；combkit 的複本讀 combkit\\sage_check\\ds_neural_sage.json）。
波士頓房價讀 sklearn 內附的 CSV（要有 sklearn；Sage 對照腳本從 WSL 讀同一個檔）。

激活函數（20.1；圖 20.2；習題 20.1）
    phi_a(v) 雙極的階梯（v ≥ 0 → 1，否則 −1）；phi_b(v) 分段線性（**中段是 2v**，圖 20.2(b) 的樣子）；phi_b_book(v)（書上印的：中段 v，在 ±0.5 跳一格）
    phi_c(v, a=FIG202_A["c"]) = tanh(av)；phi_d(v, a=FIG202_A["d"]) = (1/2a) log(cosh(a(v+1))/cosh(a(v−1)))（數值穩定的寫法）
    FIG202_A = {"c": 0.5, "d": 5.0}（圖 20.2(c)(d) 的 a，**從圖讀出來的（推論）**，書上沒給）
    dphi_sig(v, a)、dphi_atanh(v, a, b)、dphi_d(v, a)：習題 20.1 (a)(b)(c) 的導數（sympy 與 Sage 都核對）
感知器（20.1 的歷史；非書上的公式）
    LOGIC = {"AND", "OR", "XOR"} → (X (4,2) 雙極輸入, t (4,))；perceptron(X, t, eta=1, epochs=50) -> dict(w, b, epochs, converged, errors)
        Rosenblatt 的規則 w ← w + η(t − y)x（每次答錯才改）；AND、OR 幾個 epoch 就收斂，XOR 永遠不收斂
    xor_infeasible() -> True：證明（四個不等式相加矛盾）＋ scipy linprog 第二法
delta 學習律與波士頓房價（20.2；定理 1、2；例 1；Program 20a；圖 20.7）
    boston() -> (506, 14)：sklearn 1.2.1 內附的 boston_house_prices.csv（推論：和書上的 housing.txt 是同一份；書上的檔沒有下載）
    boston_xt(cols=(5, 8, 12)) -> (X (506, 4)（第 0 欄是偏差 1）, t)：Program 20a 的縮放（X 標準化、t 用 (max+min)/2、(max−min)/2）
    prog20a(seed=0, epochs=10, eta=0.001) -> (5060, 4) 權重歷史   照抄（np.random.random 改成固定 seed 的 RandomState）
    tanh_opt() -> w*：½ mean (tanh(Xw) − t)² 的極小值（BFGS）；tanh_gd(eta=1, n=20000)：同一個損失的批次梯度下降（第二法）
    lin_system() -> dict(R, p, w, eig, eta_crit)：線性神經元的批次 delta 律 w ← w − η(Rw − p)，誤差 e_{n+1} = (I − ηR)e_n（證明），倍率 1 − ηλ_i，η < 2/λ_max 才收斂（非書上）
    lin_gd(eta, n=40) -> (n+1,) 的 |w_n − w*|
反向傳播（定理 3；(20.3)、(20.4)；例 2；圖 20.8；習題 20.2、20.3）
    boston_all() -> (Xb (506, 14)（偏差＋13 個標準化的屬性）, MEDV)；mlp_loss(Xb, t, W1, W2, out) = ½ mean (y − t)²
    mlp_forward(Xb, W1, W2, out) -> (H, y)；mlp_grad(Xb, t, W1, W2, out) -> (g1, g2)：(20.4) 的反向傳播；mlp_grad_fd(...) 中心差分（第二法）
    mlp_batch(nh, seed=0, eta=0.05, epochs=2000, out="lin", tgt="std") -> (epochs,) 每個 epoch 的 MSE（例 2：13 個屬性＋偏差、一層隱藏層 tanh、批次平均梯度）
        **設定是推論**：書上沒給程式；out="lin"、tgt="std"（輸出線性、目標標準化）才對得上圖 20.8 的 1 → 0.2、0.14；輸出也用 tanh 時是 0.35、0.32
    xor_mlp(seeds=100, eta=0.1, epochs=5000) -> dict(success, y, W1, W2)：2-2-1 的 tanh 網路學 XOR（非書上；數值）
連續 Hopfield 網路（20.3；(20.5)、(20.6)；定理 4；例 3、4；圖 20.10、20.11；習題 20.5）
    hop_a(x, g) = (2/π) atan(γπx/2)；hop_ainv(a, g) = (2/γπ) tan(πa/2)；hop_int(a, g) = ∫0^a φ⁻¹ = −4/(γπ²) log cos(πa/2)
    hop_V(a, W, g, b=None)：(20.6)；hop_V_quad(a, W, g)：同一件事用數值積分（第二法）
    hop_rhs(W, g, b=None) -> f(z)；hop_eq(W, g, box, seeds=13) -> list[dict(z, eig, stable)]；hop_jac(W, g, z) 解析（ds_core.jacobian 是第二法）
    ex3_c(g)：例 3 的對稱平衡點 x = y = c（c = (2/π) atan(γπc/2)，γ > 1 才有 c > 0）；ex4_c(g)：例 4 的 c（c = (4/π) atan(γπc/2)，γ > 1/2）
    W_EX3 = [[0,1],[1,0]]、W_EX4 = 2I、W_EX5 = [[7,6],[6,−2]]（習題 20.5(b)）
    hop_traj(W, g, z0, T=12, n=600) -> (t, Z, V)：沿軌道的 V（遞減；定理 4 的數值佐證，證明在 sympy／Sage）
離散 Hopfield 網路（20.3；例 5、6；Program 20b；圖 20.12；習題 20.6、20.7）
    MEM5 (3, 5)；hebb(X) -> (W·N 的整數矩陣, N)：W = (1/N)Σ x xᵀ − (M/N)I；W5 = hebb(MEM5)[0]（例 5 的 5W）
    hsgn(v, x)：v > 0 → 1、v < 0 → −1、v = 0 → 不變；energy(s, Wn, N) = −½ sᵀWs（Fraction）
    async_run(x, order, Wn) -> (x, fields)：照順序一個一個更新（fields 是每一步的 v，Fraction）；converge(x, order, Wn) -> (x, sweeps)：同一個順序重複到不動
    sync_step(x, Wn)：同時更新（非書上：會有 2 週期，能量論證不成立）
    fixed_states(Wn) -> list：2^N 個狀態裡每個神經元都不想動的（N ≤ 12）
    order_outcomes(x, Wn) -> dict：5! 種順序各收斂到哪裡（例 5 的「隨機順序會影響結果」）
    prog20b(perm, x=(1,−1,−1,1,1)) 照抄（**for j in range(4) 只更新 4 個神經元**）；prog20b_counts() -> dict
    name_of(s)：x1、x2、x3、−x1…，其餘回傳字串
    DIGITS：圖 20.12 的 5 個 9×9 圖樣 0、1、2、4、6（**從圖讀出來的（推論）**）；digits_X() -> (5, 81)
    recall81(noise=1/3, trials=200, seed=20) -> dict：例 6 的回憶統計（非同步、隨機順序到不動；數值）；recall_demo(key="2", seed=…) -> 一次回憶的每一步
神經模組（20.4；(20.7)–(20.11)；Program 20c、20d；圖 20.13–20.16；習題 20.8–20.10）
    NM_CHAOS = (20.9)（σ(x) = 1/(1+e^{−x})）；NM_BIST = (20.10)＋(20.11)（tanh(x)、tanh(0.3y)）；參數是 dict(b1, b2, w11, w12, w21, w22, phi, a, al)
    nm_step(x, y, p)（(20.7)，同時更新）；nm_orbit(p, x0, y0, n) -> (n, 2)（Program 20c 存的是第 1…n 步）；nm_jac(p, z)；nm_jac_fd（第二法）
    nm_fixed(p) -> list[dict(z, eig, rho)]（消去 y 的一維求根）；nm_fixed_2d(p)：二維 fsolve（第二法）；nm_cycle2(p) -> list[(z0, z1, 倍率)]
    nm_lyap(p, z0, n, burn) -> (λ1, λ2)（QR）；nm_lyap_benettin(p, z0, n, burn) -> λ1（兩條軌道重新正規化；第二法）；nm_logdet(p, Z) 平均 log|det J|（= λ1 + λ2）
    nm_ogy(eps, n_ic=200, seed=10, nmax=6000) -> dict(first, ok, kick)：習題 20.10 的 OGY（控制參數 b1，K = (λ_u, J12)，極點 {0, λ_s}；非書上；數值；快取）
    nm_K_ogy() -> (K, P11, J)；ogy_series(eps=0.2, x0=0, y0=2, n=300) -> (Z (n+1, 2), δb1 (n,))：一條受控的軌道（給動畫）
    ex188() -> dict：第 18 章習題 18.8 的參數（2、3.5、−4、3、5，σ）收斂到不動點 (−1.020, 4.325)（接 L1804）
    nm_ramp(p, par, values, x0, y0, order="sim") -> x 陣列（遲滯：參數慢慢掃，每個值迭代一步；order="gs" 是 Program 20d 的寫法：y 用剛算好的 x）
    hysteresis(par, lo, hi, n_half, x0, y0, p=NM_BIST, order="sim") -> (up, x_up, down, x_down)：往上掃再往下掃（同一條軌道接著走）；jump_at(vals, xs, level) 第一次越過 level 的參數值
    prog20d() -> dict(up, down)   照抄（**用的是 σ 不是 (20.11) 的 tanh**，註解寫「圖 20.16」，掃的是 b1＝圖 20.15）
    bist_fixed(**kw) -> list[dict(z, eig, rho)]（NM_BIST 改一個參數）；fold_b1() -> (−0.935, 3.550)（h = 0、h′ = 0）；fold_w11() -> [(3.7097, x)]
    loss_lower(par, lo, hi) -> 參數值：最下面那支不動點的譜半徑 = 1 的地方（α：0.576；b1：3.159；w11：5.703；都是複數對穿過單位圓）
    X_BOUND = 13：|x_{n+1} − b1| ≤ |w11| + |w12|，所以 x ∈ (−9, 13)（證明；書上「跳到約 15」不可能）
    ex209() -> dict：習題 20.9（w11 = 3.5）：唯一的不動點是不穩定焦點（|λ| = 2.137），λ1 ≈ 0，繞不動點的旋轉數 0.094（擬週期；數值）
    pas_step(a, gamma, theta, w)；pas_curves(a, gamma) -> (θ_b, w_b, θ_c, w_c)（習題 20.8(b)(c) 的參數式）；pas_bistable(theta=−2.4, gamma=0) -> (4.638, 5.208)；pas_bif(theta=4, w=−16) -> (γ, a) 點
畫面數字
    card20(part) -> dict（＝ card_values(part)[part]，算一次就記住）：neuron（L2001）、backprop（L2002）、hopc（L2003）、hopd（L2004）、chaos（L2005）、bist（L2006）；key 全表在 ref\\md\\ch20_formulas.md §8
    check20()   第 20 章全部驗證（check() 也跑它）；`python utils/ds_neural.py` 印「ds_neural 全部驗證通過」
"""
import itertools
import json
import math
import os
import sys
import time
import warnings
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, fsolve, minimize

if __name__ == "__main__":                 # 直接執行時也能 import 同目錄的模組（第二法用到 ds_core）
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)
CACHE = Path(__file__).resolve().parent / "cache"
SAGE_JSON = next((p for p in (Path(__file__).resolve().parents[1] / "sage_check" / "ds_neural_sage.json",     # lynch_ds：codes/sage_check/
                               Path(__file__).resolve().parent / "sage_check" / "ds_neural_sage.json")          # combkit：combkit/sage_check/
                  if p.exists()), Path(__file__).resolve().parents[1] / "sage_check" / "ds_neural_sage.json")
_MEMO = {}
_CARD = {}


def _core():
    try:
        from . import ds_core as M
    except ImportError:
        import ds_core as M  # type: ignore
    return M


def _memo(key, build):
    if key not in _MEMO:
        _MEMO[key] = build()
    return _MEMO[key]


def _cached(name, version, build):
    """長計算的 .npz 快取：version 改了就重算。"""
    def load():
        path = CACHE / f"{name}.npz"
        if path.exists():
            d = np.load(path)
            if int(d["version"]) == version:
                return {k: d[k] for k in d.files if k != "version"}
        out = build()
        CACHE.mkdir(exist_ok=True)
        np.savez_compressed(path, version=version, **out)
        return out
    return _memo(name, load)


def sig(x):
    return 1.0 / (1.0 + np.exp(-x))


# ====================================================================== 激活函數（圖 20.2、習題 20.1）
FIG202_A = {"c": 0.5, "d": 5.0}


def phi_a(v):
    return np.where(np.asarray(v) >= 0, 1.0, -1.0)


def phi_b(v):
    v = np.asarray(v, dtype=float)
    return np.clip(2 * v, -1.0, 1.0)


def phi_b_book(v):
    v = np.asarray(v, dtype=float)
    return np.where(v >= 0.5, 1.0, np.where(v <= -0.5, -1.0, v))


def phi_c(v, a=FIG202_A["c"]):
    return np.tanh(a * np.asarray(v, dtype=float))


def _logcosh(z):
    z = np.abs(z)
    return z + np.log1p(np.exp(-2 * z)) - math.log(2.0)


def phi_d(v, a=FIG202_A["d"]):
    v = np.asarray(v, dtype=float)
    return (_logcosh(a * (v + 1)) - _logcosh(a * (v - 1))) / (2 * a)


def dphi_sig(v, a=1.0):
    s = sig(a * np.asarray(v, dtype=float))
    return a * s * (1 - s)


def dphi_atanh(v, a=1.0, b=1.0):
    p = a * np.tanh(b * np.asarray(v, dtype=float))
    return b / a * (a * a - p * p)


def dphi_d(v, a=FIG202_A["d"]):
    v = np.asarray(v, dtype=float)
    return (np.tanh(a * (v + 1)) - np.tanh(a * (v - 1))) / 2


# ====================================================================== 感知器與 XOR（非書上的公式）
LOGIC = {
    "AND": (np.array([[-1, -1], [-1, 1], [1, -1], [1, 1]], float), np.array([-1, -1, -1, 1], float)),
    "OR": (np.array([[-1, -1], [-1, 1], [1, -1], [1, 1]], float), np.array([-1, 1, 1, 1], float)),
    "XOR": (np.array([[-1, -1], [-1, 1], [1, -1], [1, 1]], float), np.array([-1, 1, 1, -1], float)),
}


def perceptron(X, t, eta=1.0, epochs=50):
    """Rosenblatt：y = φ_a(w·x + b)；答錯時 w ← w + η(t − y)x、b ← b + η(t − y)。依序走過資料，w0 = 0。"""
    w = np.zeros(X.shape[1])
    b = 0.0
    errs = []
    for ep in range(1, epochs + 1):
        e = 0
        for x, tt in zip(X, t):
            y = 1.0 if w @ x + b >= 0 else -1.0
            if y != tt:
                w = w + eta * (tt - y) * x
                b = b + eta * (tt - y)
                e += 1
        errs.append(e)
        if e == 0:
            return dict(w=w, b=b, epochs=ep, converged=True, errors=errs)
    return dict(w=w, b=b, epochs=epochs, converged=False, errors=errs)


def xor_infeasible():
    """XOR 沒有一條直線分得開：w·x+b > 0 在 (−1,1)、(1,−1)，< 0 在 (−1,−1)、(1,1)；前兩式相加 2b > 0、後兩式相加 2b < 0，矛盾（證明）。
    第二法：linprog 找 margin ≥ 1 的 (w, b)，不可行。"""
    from scipy.optimize import linprog
    X, t = LOGIC["XOR"]
    A = -(t[:, None] * np.c_[X, np.ones(4)])
    r = linprog(np.zeros(3), A_ub=A, b_ub=-np.ones(4), bounds=[(None, None)] * 3, method="highs")
    rand = LOGIC["AND"]
    A2 = -(rand[1][:, None] * np.c_[rand[0], np.ones(4)])
    r2 = linprog(np.zeros(3), A_ub=A2, b_ub=-np.ones(4), bounds=[(None, None)] * 3, method="highs")
    return (r.status == 2) and (r2.status == 0)


# ====================================================================== delta 學習律、波士頓房價（20.2）
BOSTON_COLS = ("RM（平均房間數）", "RAD（到放射狀公路的方便程度）", "LSTAT（低收入人口比例）")


def boston():
    def load():
        import sklearn
        p = Path(sklearn.__file__).resolve().parent / "datasets" / "data" / "boston_house_prices.csv"
        if not p.exists():
            raise FileNotFoundError(f"找不到 {p}（sklearn 內附的波士頓房價資料）")
        return np.loadtxt(p, delimiter=",", skiprows=2)
    return _memo("boston", load)


def boston_xt(cols=(5, 8, 12)):
    d = boston()
    rows = d.shape[0]
    X = d[:, list(cols)]
    X = (X - X.mean(0)) / X.std(0)
    X = np.c_[np.ones(rows), X]
    t = d[:, 13]
    t = (t - (t.max() + t.min()) / 2) / ((t.max() - t.min()) / 2)
    return X, t


def prog20a(seed=0, epochs=10, eta=0.001):
    """照抄 Program 20a（逐筆更新，tanh）；回傳每一次更新後的 (b, w1, w2, w3)。"""
    X, t = boston_xt()
    rng = np.random.RandomState(seed)
    w = 0.1 * rng.random_sample(4)
    hist = np.empty((epochs * X.shape[0], 4))
    k = 0
    for _ in range(epochs):
        for n in range(X.shape[0]):
            yk = np.tanh(X[n].dot(w))
            err = yk - t[n]
            g = X[n] * ((1 - yk ** 2) * err)
            w = w - eta * g
            hist[k] = w
            k += 1
    return hist


def tanh_opt():
    def build():
        X, t = boston_xt()
        fun = lambda w: 0.5 * np.mean((np.tanh(X @ w) - t) ** 2)
        jac = lambda w: X.T @ ((np.tanh(X @ w) - t) * (1 - np.tanh(X @ w) ** 2)) / len(t)
        r = minimize(fun, np.zeros(4), jac=jac, method="BFGS", tol=1e-13)
        return r.x
    return _memo("tanh_opt", build)


def tanh_gd(eta=1.0, n=20000):
    """第二法：批次梯度下降（同一個損失）。"""
    X, t = boston_xt()
    w = np.zeros(4)
    for _ in range(n):
        y = np.tanh(X @ w)
        w = w - eta * X.T @ ((y - t) * (1 - y * y)) / len(t)
    return w


def lin_system():
    def build():
        X, t = boston_xt()
        R = X.T @ X / len(t)
        p = X.T @ t / len(t)
        w = np.linalg.solve(R, p)
        ev = np.linalg.eigvalsh(R)
        return dict(R=R, p=p, w=w, eig=ev, eta_crit=2 / ev.max())
    return _memo("lin_system", build)


def lin_gd(eta, n=40):
    S = lin_system()
    w = np.zeros(4)
    out = [np.linalg.norm(w - S["w"])]
    for _ in range(n):
        w = w - eta * (S["R"] @ w - S["p"])
        out.append(np.linalg.norm(w - S["w"]))
    return np.array(out)


# ====================================================================== 反向傳播（定理 3）
def boston_all():
    d = boston()
    X = d[:, :13]
    X = (X - X.mean(0)) / X.std(0)
    return np.c_[np.ones(len(d)), X], d[:, 13]


def mlp_forward(Xb, W1, W2, out="lin"):
    H = np.tanh(Xb @ W1)
    Hb = np.c_[np.ones(len(Xb)), H]
    v = Hb @ W2
    return H, (np.tanh(v) if out == "tanh" else v)


def mlp_loss(Xb, t, W1, W2, out="lin"):
    return 0.5 * np.mean((mlp_forward(Xb, W1, W2, out)[1] - t) ** 2)


def mlp_grad(Xb, t, W1, W2, out="lin"):
    """(20.4)：輸出層 δ_k = (y_k − t_k)φ′(v_k)；隱藏層 g_ji = Σ_k δ_k w_kj φ′(v_j) u_i（批次平均）。"""
    H, y = mlp_forward(Xb, W1, W2, out)
    Hb = np.c_[np.ones(len(Xb)), H]
    d2 = (y - t) * ((1 - y * y) if out == "tanh" else 1.0)
    g2 = Hb.T @ d2 / len(t)
    d1 = d2[:, None] * W2[None, 1:] * (1 - H * H)
    g1 = Xb.T @ d1 / len(t)
    return g1, g2


def mlp_grad_fd(Xb, t, W1, W2, out="lin", h=1e-6):
    g1 = np.zeros_like(W1)
    g2 = np.zeros_like(W2)
    for idx in np.ndindex(W1.shape):
        A = W1.copy(); A[idx] += h
        B = W1.copy(); B[idx] -= h
        g1[idx] = (mlp_loss(Xb, t, A, W2, out) - mlp_loss(Xb, t, B, W2, out)) / (2 * h)
    for i in range(len(W2)):
        A = W2.copy(); A[i] += h
        B = W2.copy(); B[i] -= h
        g2[i] = (mlp_loss(Xb, t, W1, A, out) - mlp_loss(Xb, t, W1, B, out)) / (2 * h)
    return g1, g2


def mlp_batch(nh, seed=0, eta=0.05, epochs=2000, out="lin", tgt="std", scale=0.1):
    def build():
        Xb, t0 = boston_all()
        t = (t0 - t0.mean()) / t0.std() if tgt == "std" else (t0 - 27.5) / 22.5
        rng = np.random.RandomState(seed)
        W1 = scale * rng.randn(14, nh)
        W2 = scale * rng.randn(nh + 1)
        mse = np.empty(epochs)
        for e in range(epochs):
            H, y = mlp_forward(Xb, W1, W2, out)
            mse[e] = np.mean((y - t) ** 2)
            g1, g2 = mlp_grad(Xb, t, W1, W2, out)
            W1 = W1 - eta * g1
            W2 = W2 - eta * g2
        return dict(mse=mse)
    return _cached(f"ch20_mlp_{nh}_{seed}_{eta}_{epochs}_{out}_{tgt}", 1, build)["mse"]


def xor_mlp(seeds=100, eta=0.1, epochs=5000, scale=0.5):
    """2-2-1 tanh 網路學 XOR（批次、所有 seed 一起算；seed s 用 RandomState(s)）。"""
    def build():
        X, t = LOGIC["XOR"]
        Xb = np.c_[np.ones(4), X]
        W1 = np.array([np.random.RandomState(s).randn(3, 2) * scale for s in range(seeds)])
        W2 = np.array([np.random.RandomState(s).randn(9)[6:] * scale for s in range(seeds)])
        for _ in range(epochs):
            H = np.tanh(np.einsum("ni,sij->snj", Xb, W1))
            Hb = np.concatenate([np.ones((seeds, 4, 1)), H], axis=2)
            y = np.tanh(np.einsum("snj,sj->sn", Hb, W2))
            d2 = (y - t) * (1 - y * y)
            d1 = d2[:, :, None] * W2[:, None, 1:] * (1 - H * H)
            W2 = W2 - eta * np.einsum("snj,sn->sj", Hb, d2)
            W1 = W1 - eta * np.einsum("ni,snj->sij", Xb, d1)
        H = np.tanh(np.einsum("ni,sij->snj", Xb, W1))
        Hb = np.concatenate([np.ones((seeds, 4, 1)), H], axis=2)
        y = np.tanh(np.einsum("snj,sj->sn", Hb, W2))
        ok = np.all(np.sign(y) == t, axis=1)
        return dict(success=ok, y=y, W1=W1, W2=W2)
    return _cached(f"ch20_xor_{seeds}_{eta}_{epochs}", 1, build)


# ====================================================================== 連續 Hopfield（定理 4、例 3、4、習題 20.5）
W_EX3 = np.array([[0.0, 1.0], [1.0, 0.0]])
W_EX4 = np.array([[2.0, 0.0], [0.0, 2.0]])
W_EX5 = np.array([[7.0, 6.0], [6.0, -2.0]])


def hop_a(x, g):
    return 2 / np.pi * np.arctan(g * np.pi * np.asarray(x, dtype=float) / 2)


def hop_ainv(a, g):
    return 2 / (g * np.pi) * np.tan(np.pi * np.asarray(a, dtype=float) / 2)


def hop_int(a, g):
    return -4 / (g * np.pi ** 2) * np.log(np.cos(np.pi * np.asarray(a, dtype=float) / 2))


def hop_V(a, W, g, b=None):
    a = np.asarray(a, dtype=float)
    b = np.zeros(len(a)) if b is None else np.asarray(b, dtype=float)
    return -0.5 * a @ W @ a + float(np.sum(hop_int(a, g))) - b @ a


def hop_V_quad(a, W, g):
    from scipy.integrate import quad
    a = np.asarray(a, dtype=float)
    return -0.5 * a @ W @ a + sum(quad(lambda u: float(hop_ainv(u, g)), 0, ai, epsabs=1e-13, epsrel=1e-13)[0] for ai in a)


def hop_rhs(W, g, b=None):
    b = np.zeros(W.shape[0]) if b is None else np.asarray(b, dtype=float)
    return lambda z: -np.asarray(z, dtype=float) + W @ hop_a(z, g) + b


def hop_jac(W, g, z):
    z = np.asarray(z, dtype=float)
    d = g / (1 + (g * np.pi * z / 2) ** 2)
    return -np.eye(len(z)) + W * d[None, :]


def hop_eq(W, g, box=3.0, seeds=13):
    f = hop_rhs(W, g)
    sols = []
    for x0 in np.linspace(-box, box, seeds):
        for y0 in np.linspace(-box, box, seeds):
            s, _, ier, _ = fsolve(f, [x0, y0], full_output=True, xtol=1e-13)
            if ier == 1 and np.linalg.norm(f(s)) < 1e-10 and not any(np.linalg.norm(s - q) < 1e-6 for q in sols):
                sols.append(s)
    sols.sort(key=lambda q: (round(q[0], 6), round(q[1], 6)))
    out = []
    for s in sols:
        e = np.linalg.eigvals(hop_jac(W, g, s))
        out.append(dict(z=s, eig=e, stable=bool(np.all(e.real < 0))))
    return out


def ex3_c(g):
    if g <= 1:
        return 0.0
    return brentq(lambda c: c - float(hop_a(c, g)), 1e-9, 1.0)


def ex4_c(g):
    if g <= 0.5:
        return 0.0
    return brentq(lambda c: c - 2 * float(hop_a(c, g)), 1e-9, 2.0)


def hop_traj(W, g, z0, T=12.0, n=600):
    C = _core()
    t, Z = C.solve(hop_rhs(W, g), np.asarray(z0, float), (0.0, T), n=n)
    V = np.array([hop_V(hop_a(z, g), W, g) for z in Z])
    return t, Z, V


# ====================================================================== 離散 Hopfield（例 5、6、Program 20b、習題 20.6）
MEM5 = np.array([[1, 1, 1, 1, 1], [1, -1, -1, 1, -1], [-1, 1, -1, 1, 1]])


def hebb(X):
    X = np.asarray(X, dtype=int)
    M, N = X.shape
    return X.T @ X - M * np.eye(N, dtype=int), N


W5 = hebb(MEM5)[0]


def hsgn(v, x):
    return 1 if v > 0 else (-1 if v < 0 else x)


def energy(s, Wn=W5, N=5):
    s = np.asarray(s, dtype=int)
    return Fraction(-int(s @ Wn @ s), 2 * N)


def async_run(x, order, Wn=W5, N=5):
    x = list(x)
    fields = []
    for i in order:
        v = Fraction(int(np.asarray(Wn[i]) @ np.asarray(x)), N)
        fields.append(v)
        x[i] = hsgn(v, x[i])
    return x, fields


def converge(x, order, Wn=W5, N=5, maxsweep=50):
    x = list(x)
    for s in range(1, maxsweep + 1):
        x0 = list(x)
        x, _ = async_run(x, order, Wn, N)
        if x == x0:
            return x, s
    return x, None


def sync_step(x, Wn=W5):
    v = np.asarray(Wn) @ np.asarray(x)
    return [hsgn(v[i], x[i]) for i in range(len(x))]


def fixed_states(Wn=W5):
    N = Wn.shape[0]
    out = []
    for s in itertools.product([-1, 1], repeat=N):
        v = Wn @ np.array(s)
        if all(hsgn(v[i], s[i]) == s[i] for i in range(N)):
            out.append(s)
    return out


_NAMES = {}
for _k in range(3):
    _NAMES[tuple(MEM5[_k])] = f"x{_k + 1}"
    _NAMES[tuple(-MEM5[_k])] = f"-x{_k + 1}"


def name_of(s):
    return _NAMES.get(tuple(int(v) for v in s), str(tuple(int(v) for v in s)))


def order_outcomes(x, Wn=W5):
    cnt = {}
    for p in itertools.permutations(range(len(x))):
        r, _ = converge(x, p, Wn)
        k = name_of(r)
        cnt[k] = cnt.get(k, 0) + 1
    return cnt


def prog20b(perm, x=(1, -1, -1, 1, 1)):
    """照抄 Program 20b：W = XᵀX/5 − 3I/5、hsgn，**for j in range(4)**（只更新 n[0..3]）。"""
    xt = list(x)
    for j in range(4):
        M = Fraction(int(W5[perm[j]] @ np.array(xt)), 5)
        xt[perm[j]] = hsgn(M, xt[perm[j]])
    return xt


def prog20b_counts(full=False):
    cnt = {}
    for p in itertools.permutations(range(5)):
        r = async_run([1, -1, -1, 1, 1], p)[0] if full else prog20b(p)
        k = name_of(r)
        cnt[k] = cnt.get(k, 0) + 1
    return cnt


DIGITS = {
    "0": [".........", "...###...", "..##.##..", "..##.##..", "..##.##..", "..##.##..", "..##.##..", "...###...", "........."],
    "1": ["...###..."] * 9,
    "2": ["..#####..", ".#.....#.", ".......#.", "......#..", ".....#...", "....#....", "...#.....", "..#......", ".#######."],
    "4": [".##...##."] * 4 + [".#######."] + ["......##."] * 4,
    "6": ["######...", "##.......", "##.......", "######...", "##..##...", "##..##...", "##..##...", "##..##...", "######..."],
}
DIGIT_KEYS = ("0", "1", "2", "4", "6")


def digits_X():
    return np.array([[1 if c == "#" else -1 for r in DIGITS[k] for c in r] for k in DIGIT_KEYS], dtype=int)


def _recall_one(x, Wn, rng, maxsweep=60):
    x = x.copy()
    flips = 0
    for sweep in range(1, maxsweep + 1):
        ch = 0
        for i in rng.permutation(len(x)):
            v = int(Wn[i] @ x)
            new = 1 if v > 0 else (-1 if v < 0 else x[i])
            if new != x[i]:
                x[i] = new
                ch += 1
        flips += ch
        if ch == 0:
            return x, flips, sweep
    return x, flips, None


def _label81(y, D):
    for k, row in zip(DIGIT_KEYS, D):
        if (y == row).all():
            return k
        if (y == -row).all():
            return "-" + k
    return "spur"


def recall81(noise=1 / 3, trials=200, seed=20):
    def build():
        D = digits_X()
        Wn = hebb(D)[0]
        rng = np.random.default_rng(seed)
        ok = np.zeros(len(D))
        wrong = np.zeros(len(D))
        spur = np.zeros(len(D))
        flips = []
        nflip = []
        for j, row in enumerate(D):
            for _ in range(trials):
                m = rng.random(81) < noise
                x = row.copy()
                x[m] *= -1
                y, f, s = _recall_one(x, Wn, rng)
                lab = _label81(y, D)
                ok[j] += lab == DIGIT_KEYS[j]
                spur[j] += lab == "spur"
                wrong[j] += lab not in (DIGIT_KEYS[j], "spur")
                flips.append(f)
                nflip.append(int(m.sum()))
        return dict(ok=ok / trials, wrong=wrong / trials, spur=spur / trials, flips=np.array(flips), nflip=np.array(nflip))
    return _cached(f"ch20_recall81_{trials}_{seed}", 1, build)


def recall_demo(key="2", seed=3, noise=1 / 3):
    """一次回憶（非同步、隨機順序）：回傳每改一個神經元之後的狀態（states (k+1, 81)）與能量。"""
    D = digits_X()
    Wn = hebb(D)[0]
    j = DIGIT_KEYS.index(key)
    rng = np.random.default_rng(seed)
    m = rng.random(81) < noise
    x = D[j].copy()
    x[m] *= -1
    states = [x.copy()]
    for _ in range(60):
        ch = 0
        for i in rng.permutation(81):
            v = int(Wn[i] @ x)
            new = 1 if v > 0 else (-1 if v < 0 else x[i])
            if new != x[i]:
                x[i] = new
                ch += 1
                states.append(x.copy())
        if ch == 0:
            break
    S = np.array(states)
    E = np.array([float(energy(s, Wn, 81)) for s in S])
    return dict(states=S, E=E, noisy=S[0], final=S[-1], label=_label81(S[-1], D), nflip=int(m.sum()))


# ====================================================================== 神經模組（20.4）
NM_CHAOS = dict(b1=-2.0, b2=3.0, w11=-20.0, w12=6.0, w21=-6.0, w22=0.0, phi="sig", a=1.0, al=1.0)
NM_BIST = dict(b1=2.0, b2=3.0, w11=7.0, w12=-4.0, w21=5.0, w22=0.0, phi="tanh", a=1.0, al=0.3)
X_BOUND = 13.0


def _phis(p):
    if p["phi"] == "sig":
        f1 = lambda x: 1.0 / (1.0 + math.exp(-p["a"] * x))
        f2 = lambda y: 1.0 / (1.0 + math.exp(-p["al"] * y))
        d1 = lambda x: p["a"] * f1(x) * (1 - f1(x))
        d2 = lambda y: p["al"] * f2(y) * (1 - f2(y))
    else:
        f1 = lambda x: math.tanh(p["a"] * x)
        f2 = lambda y: math.tanh(p["al"] * y)
        d1 = lambda x: p["a"] * (1 - math.tanh(p["a"] * x) ** 2)
        d2 = lambda y: p["al"] * (1 - math.tanh(p["al"] * y) ** 2)
    return f1, f2, d1, d2


def nm_step(x, y, p):
    f1, f2, _, _ = _phis(p)
    u, v = f1(x), f2(y)
    return p["b1"] + p["w11"] * u + p["w12"] * v, p["b2"] + p["w21"] * u + p["w22"] * v


def nm_orbit(p, x0, y0, n):
    out = np.empty((n, 2))
    x, y = x0, y0
    for i in range(n):
        x, y = nm_step(x, y, p)
        out[i] = (x, y)
    return out


def nm_jac(p, z):
    _, _, d1, d2 = _phis(p)
    a, b = d1(z[0]), d2(z[1])
    return np.array([[p["w11"] * a, p["w12"] * b], [p["w21"] * a, p["w22"] * b]])


def nm_jac_fd(p, z, h=1e-6):
    C = _core()
    return C.jacobian(lambda q: np.array(nm_step(q[0], q[1], p)) - q, np.asarray(z, float), h) + np.eye(2)


def _fix_h(p):
    f1, f2, _, _ = _phis(p)
    assert p["w22"] == 0.0
    return lambda x: p["b1"] + p["w11"] * f1(x) + p["w12"] * f2(p["b2"] + p["w21"] * f1(x)) - x


def nm_fixed(p, lo=-25.0, hi=25.0, n=50001):
    h = _fix_h(p)
    xs = np.linspace(lo, hi, n)
    v = np.array([h(x) for x in xs])
    f1 = _phis(p)[0]
    out = []
    for i in np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]:
        x = brentq(h, xs[i], xs[i + 1], xtol=1e-14)
        z = np.array([x, p["b2"] + p["w21"] * f1(x)])
        e = np.linalg.eigvals(nm_jac(p, z))
        out.append(dict(z=z, eig=e, rho=float(np.max(np.abs(e)))))
    return out


def nm_fixed_2d(p, box=((-15, 15), (-10, 10)), seeds=9):
    sols = []
    F = lambda q: np.array(nm_step(q[0], q[1], p)) - q
    for x0 in np.linspace(*box[0], seeds):
        for y0 in np.linspace(*box[1], seeds):
            s, _, ier, _ = fsolve(F, [x0, y0], full_output=True, xtol=1e-13)
            if ier == 1 and np.linalg.norm(F(s)) < 1e-10 and not any(np.linalg.norm(s - q) < 1e-6 for q in sols):
                sols.append(s)
    return sorted(sols, key=lambda q: q[0])


def nm_cycle2(p, seed=0, tries=300, box=((-15, 6), (-4, 4))):
    rng = np.random.default_rng(seed)
    F2 = lambda q: np.array(nm_step(*nm_step(q[0], q[1], p), p)) - q
    fixed = [d["z"] for d in nm_fixed(p)]
    pts = []
    for _ in range(tries):
        z0 = rng.uniform([box[0][0], box[1][0]], [box[0][1], box[1][1]])
        s, _, ier, _ = fsolve(F2, z0, full_output=True, xtol=1e-13)
        if ier == 1 and np.linalg.norm(F2(s)) < 1e-10 and min(np.linalg.norm(s - q) for q in fixed) > 1e-6 \
                and not any(np.linalg.norm(s - q) < 1e-6 for q in pts):
            pts.append(s)
    out = []
    for s in sorted(pts, key=lambda q: q[0]):
        z1 = np.array(nm_step(s[0], s[1], p))
        if any(np.linalg.norm(z1 - o[0]) < 1e-6 for o in out):
            continue
        M = nm_jac(p, z1) @ nm_jac(p, s)
        out.append((s, z1, np.linalg.eigvals(M)))
    return out


def nm_lyap(p, z0=(0.0, 2.0), n=200000, burn=1000):
    x, y = z0
    for _ in range(burn):
        x, y = nm_step(x, y, p)
    q11, q21, q12, q22 = 1.0, 0.0, 0.0, 1.0
    s1 = s2 = 0.0
    _, _, d1, d2 = _phis(p)
    for _ in range(n):
        a, b = d1(x), d2(y)
        j11, j12, j21, j22 = p["w11"] * a, p["w12"] * b, p["w21"] * a, p["w22"] * b
        x, y = nm_step(x, y, p)
        u1, u2 = j11 * q11 + j12 * q21, j21 * q11 + j22 * q21
        v1, v2 = j11 * q12 + j12 * q22, j21 * q12 + j22 * q22
        r11 = math.hypot(u1, u2)
        q11, q21 = u1 / r11, u2 / r11
        r12 = q11 * v1 + q21 * v2
        v1, v2 = v1 - r12 * q11, v2 - r12 * q21
        r22 = math.hypot(v1, v2)
        q12, q22 = v1 / r22, v2 / r22
        s1 += math.log(r11)
        s2 += math.log(r22)
    return s1 / n, s2 / n


def nm_lyap_benettin(p, z0=(0.0, 2.0), n=200000, burn=1000, d0=1e-8):
    x, y = z0
    for _ in range(burn):
        x, y = nm_step(x, y, p)
    xp, yp = x + d0, y
    s = 0.0
    for _ in range(n):
        x, y = nm_step(x, y, p)
        xp, yp = nm_step(xp, yp, p)
        d = math.hypot(xp - x, yp - y)
        s += math.log(d / d0)
        xp, yp = x + (xp - x) * d0 / d, y + (yp - y) * d0 / d
    return s / n


def nm_logdet(p, Z):
    return float(np.mean([math.log(abs(np.linalg.det(nm_jac(p, z)))) for z in Z]))


def nm_K_ogy(p=NM_CHAOS):
    z = nm_fixed(p)[0]["z"]
    J = nm_jac(p, z)
    e = np.linalg.eigvals(J)
    lu = float(np.real(e[np.argmax(np.abs(e))]))
    return np.array([lu, J[0, 1]]), z, J


def nm_ogy(eps, n_ic=200, seed=10, nmax=6000, hold=200):
    """習題 20.10（非書上）：只在 |Z − P11| < ε 時把 b1 改成 b1 − K(Z − P11)。回傳每個起點第一次推的那一步（抓不到是 −1）與最大推力。"""
    def build():
        p = dict(NM_CHAOS)
        K, P, _ = nm_K_ogy(p)
        rng = np.random.default_rng(seed)
        first = np.full(n_ic, -1)
        kick = 0.0
        ok = np.zeros(n_ic, bool)
        for k in range(n_ic):
            x, y = rng.uniform(-13, 1.8), rng.uniform(-2.2, 3.0)
            for _ in range(500):
                x, y = nm_step(x, y, p)
            c = None
            for n in range(nmax):
                dx, dy = x - P[0], y - P[1]
                if dx * dx + dy * dy < eps * eps:
                    db = -(K[0] * dx + K[1] * dy)
                    kick = max(kick, abs(db))
                    q = dict(p)
                    q["b1"] = p["b1"] + db
                    x, y = nm_step(x, y, q)
                    if c is None:
                        c = n
                else:
                    x, y = nm_step(x, y, p)
                if c is not None and n > c + hold:
                    break
            if c is not None:
                first[k] = c
                ok[k] = math.hypot(x - P[0], y - P[1]) < 1e-8
        return dict(first=first, ok=ok, kick=np.array(kick))
    return _cached(f"ch20_ogy_{eps}_{n_ic}_{seed}_{nmax}", 1, build)


def ogy_series(eps=0.2, x0=0.0, y0=2.0, n=300):
    p = dict(NM_CHAOS)
    K, P, _ = nm_K_ogy(p)
    x, y = x0, y0
    X = [(x, y)]
    db = []
    for _ in range(n):
        dx, dy = x - P[0], y - P[1]
        d = -(K[0] * dx + K[1] * dy) if dx * dx + dy * dy < eps * eps else 0.0
        q = dict(p)
        q["b1"] = p["b1"] + d
        x, y = nm_step(x, y, q)
        X.append((x, y))
        db.append(d)
    return np.array(X), np.array(db)


def ex188():
    p = dict(b1=2.0, b2=3.0, w11=3.5, w12=-4.0, w21=5.0, w22=0.0, phi="sig", a=1.0, al=1.0)
    F = nm_fixed(p)
    Z = nm_orbit(p, 1.0, 0.0, 10000)
    return dict(p=p, fixed=F, end=Z[-1], lyap=nm_lyap(p, (1.0, 0.0), 20000, 1000))


def nm_ramp(p, par, values, x0, y0, order="sim"):
    x, y = x0, y0
    q = dict(p)
    out = np.empty(len(values))
    f1, f2, _, _ = _phis(q)
    for i, v in enumerate(values):
        q[par] = v
        if par in ("a", "al"):
            f1, f2, _, _ = _phis(q)
        if order == "sim":
            u = f1(x)
            x, y = q["b1"] + q["w11"] * u + q["w12"] * f2(y), q["b2"] + q["w21"] * u
        else:
            x = q["b1"] + q["w11"] * f1(x) + q["w12"] * f2(y)
            y = q["b2"] + q["w21"] * f1(x)
        out[i] = x
    return out


def hysteresis(par, lo, hi, n_half, x0, y0, p=None, order="sim"):
    """往上掃再往下掃（同一條軌道接著走）；回傳 (up, x_up, down, x_down)。"""
    p = dict(NM_BIST) if p is None else p
    up = np.linspace(lo, hi, n_half)
    down = up[::-1]
    vals = np.concatenate([up, down])
    xs = nm_ramp(p, par, vals, x0, y0, order)
    return up, xs[:n_half], down, xs[n_half:]


def jump_at(vals, xs, level):
    """第一次越過 level 的參數值（線性內插）。"""
    s = np.sign(xs - level)
    i = np.where(s[:-1] != s[1:])[0]
    if len(i) == 0:
        return None
    i = i[0]
    return float(vals[i])


def prog20d():
    """照抄 Program 20d（σ、a = 1、y 用剛算好的 x；b1 從 −5 掃到 5 再掃回來）。"""
    b2, w11, w21, w12, a = 3, 7, 5, -4, 1
    start, mx = -5, 10
    half_N = 1999
    N = 2 * half_N + 1
    N1 = 1 + half_N
    up, down = [], []
    x, y = -10.0, -3.0
    for n in range(half_N):
        b1 = start + n * mx / half_N
        x = b1 + w11 / (1 + math.exp(-a * x)) + w12 / (1 + math.exp(-a * y))
        y = b2 + w21 / (1 + math.exp(-a * x))
        up.append((b1, x))
    for n in range(N1, N):
        b1 = start + 2 * mx - n * mx / half_N
        x = b1 + w11 / (1 + math.exp(-a * x)) + w12 / (1 + math.exp(-a * y))
        y = b2 + w21 / (1 + math.exp(-a * x))
        down.append((b1, x))
    return dict(up=np.array(up), down=np.array(down))


def bist_fixed(**kw):
    p = dict(NM_BIST)
    p.update(kw)
    return nm_fixed(p, -15.0, 15.0, 30001)


def fold_b1():
    """h(x; b1) = b1 + 7 tanh x − 4 tanh(0.3(3 + 5 tanh x)) − x：h′ = 0 和 b1 無關（7s − 6s sech²(0.3y) = 1，s = sech²x），
    兩個根各給一個折點 b1 = x − 7 tanh x + 4 tanh(0.3y)。"""
    def hp(x):
        s = 1 - math.tanh(x) ** 2
        y = 3 + 5 * math.tanh(x)
        return 7 * s - 6 * s * (1 - math.tanh(0.3 * y) ** 2) - 1
    xs = np.linspace(-6, 6, 12001)
    v = np.array([hp(x) for x in xs])
    out = []
    for i in np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]:
        x = brentq(hp, xs[i], xs[i + 1], xtol=1e-14)
        y = 3 + 5 * math.tanh(x)
        out.append(x - 7 * math.tanh(x) + 4 * math.tanh(0.3 * y))
    return tuple(sorted(out))


def fold_w11():
    """w11 的折點：W s − 6 s sech²(0.3y) = 1 且 x = 2 + W tanh x − 4 tanh(0.3y)（消去 W，一維求根）。"""
    def g(x):
        s = 1 - math.tanh(x) ** 2
        y = 3 + 5 * math.tanh(x)
        W = (1 + 6 * s * (1 - math.tanh(0.3 * y) ** 2)) / s
        return 2 + W * math.tanh(x) - 4 * math.tanh(0.3 * y) - x
    xs = np.linspace(0.05, 4, 4000)
    v = np.array([g(x) for x in xs])
    out = []
    for i in np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]:
        x = brentq(g, xs[i], xs[i + 1], xtol=1e-14)
        s = 1 - math.tanh(x) ** 2
        y = 3 + 5 * math.tanh(x)
        out.append(((1 + 6 * s * (1 - math.tanh(0.3 * y) ** 2)) / s, x))
    return out


def loss_lower(par, lo, hi):
    """最下面（x 最小）那支不動點的譜半徑 = 1 的參數值。"""
    f = lambda v: bist_fixed(**{par: v})[0]["rho"] - 1.0
    return brentq(f, lo, hi, xtol=1e-10)


def ex209():
    p = dict(NM_BIST)
    p["w11"] = 3.5
    F = nm_fixed(p, -15, 15, 30001)
    Z = nm_orbit(p, 1.0, 0.0, 12000)[2000:]
    c = F[0]["z"]
    ang = np.unwrap(np.angle((Z[:, 0] - c[0]) + 1j * (Z[:, 1] - c[1])))
    rot = (ang[-1] - ang[0]) / (2 * np.pi * (len(Z) - 1))
    lam = nm_lyap(p, (1.0, 0.0), 100000, 2000)
    lb = nm_lyap_benettin(p, (1.0, 0.0), 100000, 2000)
    return dict(p=p, fixed=F, P=Z, rot=float(rot), lyap=lam, lyap_b=lb,
                xr=(float(Z[:, 0].min()), float(Z[:, 0].max())), yr=(float(Z[:, 1].min()), float(Z[:, 1].max())))


def pas_step(a, gamma, theta, w):
    return gamma * a + theta + w / (1 + math.exp(-a))


def pas_curves(a, gamma=0.0):
    s = 1 / (1 + np.exp(-np.asarray(a, float)))
    ds = s * (1 - s)
    a = np.asarray(a, float)
    return ((1 - gamma) * a - (1 - gamma) / (1 - s), (1 - gamma) / ds,
            (1 - gamma) * a + (1 + gamma) / (1 - s), -(1 + gamma) / ds)


def pas_bistable(theta=-2.4, gamma=0.0):
    f = lambda a: (1 - gamma) * a - (1 - gamma) / (1 - 1 / (1 + math.exp(-a))) - theta
    xs = np.linspace(-12, 6, 18001)
    v = np.array([f(x) for x in xs])
    r = [brentq(f, xs[i], xs[i + 1], xtol=1e-14) for i in np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]]
    ws = sorted((1 - gamma) / (s * (1 - s)) for s in (1 / (1 + math.exp(-a)) for a in r))
    return tuple(ws)


def pas_ramp(theta=-2.4, gamma=0.0, lo=3.0, hi=7.0, n=4000, a0=-3.0):
    up = np.linspace(lo, hi, n)
    a = a0
    xu, xd = [], []
    for w in up:
        a = pas_step(a, gamma, theta, w)
        xu.append(a)
    for w in up[::-1]:
        a = pas_step(a, gamma, theta, w)
        xd.append(a)
    return up, np.array(xu), up[::-1], np.array(xd)


def pas_bif(theta=4.0, w=-16.0, n_g=400, keep=60, burn=600):
    def build():
        G, A = [], []
        for g in np.linspace(0.0, 0.99, n_g):
            a = 0.1
            for _ in range(burn):
                a = pas_step(a, g, theta, w)
            for _ in range(keep):
                a = pas_step(a, g, theta, w)
                G.append(g)
                A.append(a)
        return dict(g=np.array(G), a=np.array(A))
    return _cached(f"ch20_pasbif_{theta}_{w}_{n_g}", 1, build)


# ====================================================================== 畫面數字
def _r(v, d=4):
    return round(float(v), d)


def _card_neuron():
    v = np.linspace(-2, 2, 801)
    v10 = np.linspace(-10, 10, 801)
    fig = dict(a=(v, phi_a(v)), b=(v, phi_b(v)), c=(v10, phi_c(v10)), d=(v, phi_d(v)))
    per = {k: perceptron(*LOGIC[k]) for k in ("AND", "OR", "XOR")}
    S = lin_system()
    gd = {eta: lin_gd(eta, 40) for eta in (0.5, 1.0, 1.2)}
    mult = {eta: tuple(1 - eta * S["eig"]) for eta in (0.5, 1.0, 1.2)}
    X, t = boston_xt()
    return dict(fig=fig, A=dict(FIG202_A), jump_book=(float(phi_b_book(0.4999999)), float(phi_b_book(0.5))), slope_b=2.0,
                per=per, and_epochs=per["AND"]["epochs"], or_epochs=per["OR"]["epochs"], xor_conv=per["XOR"]["converged"],
                xor_errors=per["XOR"]["errors"][:10], R_eig=S["eig"], eta_crit=S["eta_crit"], w_lin=S["w"], gd=gd, mult=mult,
                n_rows=X.shape[0], cols=BOSTON_COLS, eta_book=0.001, t_range=(float(t.min()), float(t.max())))


def _card_backprop():
    H = prog20a()
    Hs = [prog20a(s)[-1] for s in range(5)]
    wo = tanh_opt()
    X = xor_mlp()
    s_demo = int(np.where(X["success"])[0][0])
    m1, m2 = mlp_batch(1), mlp_batch(2)
    t1, t2 = mlp_batch(1, out="tanh"), mlp_batch(2, out="tanh")
    seeds1 = [float(mlp_batch(1, s)[-1]) for s in range(5)]
    seeds2 = [float(mlp_batch(2, s)[-1]) for s in range(5)]
    return dict(hist=H, n_iter=H.shape[0], w_end=H[-1], w_book=(-0.27, 0.2, -0.04, -0.24), w_seeds=np.array(Hs), w_opt=wo, w_1000=H[999],
                xor_success=int(X["success"].sum()), xor_seeds=len(X["success"]), xor_demo=dict(seed=s_demo, W1=X["W1"][s_demo], W2=X["W2"][s_demo], y=X["y"][s_demo]),
                mse1=m1, mse2=m2, mse1_end=float(m1[-1]), mse2_end=float(m2[-1]), mse_tanh=(float(t1[-1]), float(t2[-1])),
                mse_seeds=(seeds1, seeds2), mse_start=(float(m1[0]), float(m2[0])), eta=0.05, epochs=2000)


def _card_hopc():
    ex3 = {g: hop_eq(W_EX3, g, 2.0) for g in (0.5, 1.5, 4.0, 20.0)}
    gs = np.linspace(0.0, 4.0, 201)
    branch = np.array([ex3_c(g) for g in gs])
    ex4 = hop_eq(W_EX4, 0.7, 3.0)
    ex5 = {g: [d for d in hop_eq(W_EX5, g, 15.0, 15) if d["stable"]] for g in (0.5, 0.7, 1.0, 2.0, 10.0, 50.0)}
    t, Z, V = hop_traj(W_EX4, 0.7, (0.3, -0.2))
    t5, Z5, V5 = hop_traj(W_EX5, 0.7, (0.3, -1.0), 12.0)
    return dict(ex3=ex3, gs=gs, branch=branch, c15=ex3_c(1.5), c20=ex3_c(20.0), ex4=ex4, n4=len(ex4), n4_stable=sum(d["stable"] for d in ex4),
                c4=ex4_c(0.7), ex5=ex5, ex5_07=ex5[0.7][-1]["z"], sol5=(12.98, 3.99), traj4=(t, Z, V), traj5=(t5, Z5, V5), g4=0.7)


def _card_hopd():
    fs = fixed_states()
    E_all = {s: energy(s) for s in itertools.product([-1, 1], repeat=5)}
    x6 = [-1, 1, 1, 1, -1]
    book_orders = {"x1": ([1, 1, 1, 1, 1], [3, 4, 1, 5, 2]), "x2": ([1, -1, -1, 1, -1], [5, 3, 4, 1, 2]), "x3": ([-1, 1, -1, 1, 1], [5, 1, 4, 2, 3]),
                   "x4": ([1, -1, 1, 1, 1], [2, 4, 3, 5, 1]), "x5": ([0, 1, -1, 1, 1], [4, 5, 1, 2, 3]), "x6": (x6, [3, 2, 5, 4, 1])}
    ex5 = {}
    for k, (x, o) in book_orders.items():
        oo = [i - 1 for i in o]
        r, fl = async_run(x, oo)
        r2, sw = converge(x, oo)
        steps = []
        xx = list(x)
        for i in oo:
            v = Fraction(int(W5[i] @ np.array(xx)), 5)
            xx[i] = hsgn(v, xx[i])
            steps.append((i + 1, v, list(xx)))
        ex5[k] = dict(x=x, order=o, fields=fl, result=name_of(r2), sweeps=sw, steps=steps)
    x7 = [-1, -1, 1, 1, 1]
    ex6 = {lab: name_of(converge(x7, [i - 1 for i in o])[0]) for lab, o in zip("abcd", ([3, 4, 5, 2, 1], [1, 4, 3, 2, 5], [5, 3, 2, 1, 4], [3, 5, 2, 4, 1]))}
    seq = [[1, -1, 1, 1, 1]]
    for _ in range(4):
        seq.append(sync_step(seq[-1]))
    cyc = sum(1 for s in itertools.product([-1, 1], repeat=5) if sync_step(sync_step(list(s))) == list(s) and sync_step(list(s)) != list(s))
    # x6 在書上的順序下每一步的能量
    xx = list(x6)
    Es = [energy(xx)]
    for i in [2, 1, 4, 3, 0]:
        xx[i] = hsgn(int(W5[i] @ np.array(xx)), xx[i])
        Es.append(energy(xx))
    D = digits_X()
    R = recall81()
    demo = recall_demo()
    mix = [int(v) for v in np.sign(MEM5[0] - MEM5[1] + MEM5[2])]
    return dict(W5=W5, mem=MEM5, fixed=fs, fixed_names=[name_of(s) for s in fs], E_fixed=sorted(set(E_all[s] for s in fs)), E_levels=sorted(set(E_all.values())),
                E_all=E_all, eigW=np.linalg.eigvalsh(W5 / 5.0), ex5=ex5, x6_outcomes=order_outcomes(x6), x4_outcomes=order_outcomes([1, -1, 1, 1, 1]),
                prog20b=prog20b_counts(), prog20b_full=prog20b_counts(True), ex6=ex6, sync_seq=seq, sync_cycles=cyc, E_x6=Es, mix=mix,
                digits=D, digit_keys=DIGIT_KEYS, overlap=D @ D.T / 81.0, recall=dict(ok=R["ok"], wrong=R["wrong"], spur=R["spur"]),
                mean_flips=float(R["flips"].mean()), mean_noise=float(R["nflip"].mean()), demo=demo, noise=1 / 3, trials=200)


def _card_chaos():
    p = NM_CHAOS
    P = nm_orbit(p, 0.0, 2.0, 10000)
    F = nm_fixed(p)
    C2 = nm_cycle2(p)
    lam = nm_lyap(p)
    K, P11, J = nm_K_ogy()
    tab = {}
    for eps in (0.2, 0.1, 0.05):
        O = nm_ogy(eps)
        f = O["first"][O["first"] >= 0]
        tab[eps] = dict(frac=float((O["first"] >= 0).mean()), median=float(np.median(f)), mean=float(f.mean()), kick=float(O["kick"]), ok=float(O["ok"][O["first"] >= 0].mean()))
    S, db = ogy_series(0.2)
    E = ex188()
    return dict(P=P, xr=(float(P[:, 0].min()), float(P[:, 0].max())), yr=(float(P[:, 1].min()), float(P[:, 1].max())), P11=F[0]["z"], eig=np.sort(np.real(F[0]["eig"])),
                n_fixed=len(F), cyc2=[(c[0], c[1]) for c in C2], cyc2_mult=np.sort(np.real(C2[0][2])), lyap=lam, J=J, K=K, poles=np.sort(np.real(np.linalg.eigvals(J - np.outer([1, 0], K)))),
                ogy=tab, series=S, db=db, first_kick=int(np.nonzero(db)[0][0]), db_first=float(db[np.nonzero(db)[0][0]]), normK=float(np.linalg.norm(K)),
                lyap_b=nm_lyap_benettin(p), logdet=nm_logdet(p, P[1000:]), n_ic=200,
                ex188=dict(fixed=E["fixed"][0]["z"], eig=np.sort(np.real(E["fixed"][0]["eig"])), lyap=E["lyap"]))


def _low5(sig, n=400):
    """b1 = −5 時下支的穩態不動點（從 (−10, −3) 迭代 n 步；sig=True 是 Program 20d 的 σ，False 是 (20.11) 的 tanh）。"""
    x, y = -10.0, -3.0
    for _ in range(n):
        if sig:
            x, y = -5 + 7 / (1 + math.exp(-x)) - 4 / (1 + math.exp(-y)), 3 + 5 / (1 + math.exp(-x))
        else:
            x, y = -5 + 7 * math.tanh(x) - 4 * math.tanh(0.3 * y), 3 + 5 * math.tanh(x)
    return float(x)


def _card_bist():
    F = bist_fixed()
    up_a, xu_a, dn_a, xd_a = hysteresis("al", -5, 5, 1000, -10.0, -3.0)
    up_b, xu_b, dn_b, xd_b = hysteresis("b1", -5, 5, 2000, -10.0, -3.0)
    dn_w = np.linspace(7, 0, 5000)
    xw = nm_ramp(dict(NM_BIST), "w11", np.concatenate([dn_w, dn_w[::-1]]), -3.0, -2.0)
    D = prog20d()
    E9 = ex209()
    fb = fold_b1()
    return dict(fixed=[d["z"] for d in F], eig=[d["eig"] for d in F], rho=[d["rho"] for d in F], book_eig11=(complex(0.0481, 0.2388), complex(0.0481, -0.2020)),
                alpha=dict(up=up_a, xu=xu_a, down=dn_a, xd=xd_a, jump=jump_at(up_a, xu_a, 2.0), ns=loss_lower("al", 0.3, 0.9)),
                b1=dict(up=up_b, xu=xu_b, down=dn_b, xd=xd_b, jump_up=jump_at(up_b, xu_b, 1.0), jump_down=jump_at(dn_b, xd_b, 1.0), folds=fb, loss=loss_lower("b1", 2.0, 3.54)),
                w11=dict(down=dn_w, xd=xw[:5000], up=dn_w[::-1], xu=xw[5000:], ns=loss_lower("w11", 5.0, 6.5), fold=fold_w11()[0][0]),
                prog20d=D, p20d_up=jump_at(D["up"][:, 0], D["up"][:, 1], 0.9), p20d_down=jump_at(D["down"][:, 0], D["down"][:, 1], 0.9),
                low5=dict(tanh=_low5(False), sig=_low5(True)), bound=X_BOUND,
                ex209=dict(fixed=E9["fixed"][0]["z"], mod=float(abs(E9["fixed"][0]["eig"][0])), lyap=E9["lyap"], rot=E9["rot"], P=E9["P"], xr=E9["xr"], yr=E9["yr"]),
                ex208=dict(w=pas_bistable(), sol=(4.5, 5.5), ramp=pas_ramp(), bif=pas_bif()))


_PARTS = {"neuron": _card_neuron, "backprop": _card_backprop, "hopc": _card_hopc, "hopd": _card_hopd, "chaos": _card_chaos, "bist": _card_bist}


def card_values(part=None):
    parts = list(_PARTS) if part is None else [part]
    for p in parts:
        if p not in _CARD:
            _CARD[p] = _PARTS[p]()
    return {p: _CARD[p] for p in parts}


def card20(part):
    return card_values(part)[part]


# ====================================================================== 驗證
def _near(a, b, tol):
    return abs(a - b) <= tol


def _sage():
    if not SAGE_JSON.exists():
        return None
    return json.loads(SAGE_JSON.read_text(encoding="utf-8"))


def check20():
    t0 = time.time()
    # ---------------------------------------------------------------- 激活函數（圖 20.2、習題 20.1）
    assert phi_b_book(0.4999999) < 0.51 and phi_b_book(0.5) == 1.0                       # 書上的 (b)：在 0.5 從 0.5 跳到 1
    assert np.all(np.abs(np.diff(phi_b(np.linspace(-1, 1, 2001)))) < 0.003)              # 2v 的版本連續（圖 20.2(b) 的樣子：(±0.5, ±1) 連起來）
    assert phi_b(0.25) == 0.5 and phi_b(-0.5) == -1.0
    v = np.linspace(-3, 3, 601)
    h = 1e-6
    for a in (0.5, 1.0, 2.0):
        assert np.abs((sig(a * (v + h)) - sig(a * (v - h))) / (2 * h) - dphi_sig(v, a)).max() < 1e-8          # 習題 20.1(a)
        for b in (0.7, 1.3):
            fd = (a * np.tanh(b * (v + h)) - a * np.tanh(b * (v - h))) / (2 * h)
            assert np.abs(fd - dphi_atanh(v, a, b)).max() < 1e-7                                            # 習題 20.1(b)
        fd = (phi_d(v + h, a) - phi_d(v - h, a)) / (2 * h)
        assert np.abs(fd - dphi_d(v, a)).max() < 1e-7                                                       # 習題 20.1(c)
    assert np.abs(1 - np.tanh(v) ** 2 - dphi_atanh(v, 1, 1)).max() < 1e-15                                 # 例 1 的 φ′ = 1 − φ²
    assert _near(float(phi_d(5.0)), 1.0, 1e-12) and _near(float(phi_d(-5.0)), -1.0, 1e-12) and _near(float(phi_d(0.0)), 0.0, 1e-15)
    import sympy as sp
    vv, aa, bb = sp.symbols("v a b", positive=True)
    sg = 1 / (1 + sp.exp(-aa * vv))
    assert sp.simplify(sp.diff(sg, vv) - aa * sg * (1 - sg)) == 0
    assert sp.simplify(sp.diff(aa * sp.tanh(bb * vv), vv) - bb / aa * (aa ** 2 - (aa * sp.tanh(bb * vv)) ** 2)) == 0
    pd = sp.log(sp.cosh(aa * (vv + 1)) / sp.cosh(aa * (vv - 1))) / (2 * aa)
    assert sp.simplify(sp.diff(pd, vv) - (sp.tanh(aa * (vv + 1)) - sp.tanh(aa * (vv - 1))) / 2) == 0
    # ---------------------------------------------------------------- 感知器與 XOR（非書上）
    P = {k: perceptron(*LOGIC[k]) for k in LOGIC}
    assert P["AND"]["converged"] and P["OR"]["converged"] and not P["XOR"]["converged"]
    for k in ("AND", "OR"):
        X, t = LOGIC[k]
        assert np.all(np.where(X @ P[k]["w"] + P[k]["b"] >= 0, 1, -1) == t)
    assert xor_infeasible()
    # ---------------------------------------------------------------- delta 學習律（定理 1、2、例 1、Program 20a、圖 20.7）
    d = boston()
    assert d.shape == (506, 14) and _near(d[0, 13], 24.0, 1e-12) and _near(d[0, 5], 6.575, 1e-12)
    X, t = boston_xt()
    assert _near(t.min(), -1.0, 1e-15) and _near(t.max(), 1.0, 1e-15) and np.abs(X[:, 1:].mean(0)).max() < 1e-12
    H = prog20a()
    assert H.shape == (5060, 4)
    we = H[-1]
    assert np.allclose(we, [-0.264, 0.219, -0.045, -0.213], atol=0.003)                 # 圖 20.7 的終點（seed 0）；書上的文字：−0.27、0.2、−0.04、−0.24
    Ws = np.array([prog20a(s)[-1] for s in range(5)])
    assert np.abs(Ws[:, 0] + 0.264).max() < 0.003 and np.abs(Ws[:, 3] + 0.215).max() < 0.012   # 換 seed 也差不多（數值）
    wo = tanh_opt()
    assert np.allclose(wo, tanh_gd(1.0, 20000), atol=1e-6)                               # 第二法：批次梯度下降
    assert np.allclose(wo, [-0.2840, 0.1958, -0.0092, -0.2841], atol=1e-4)               # 真正的極小值：5060 步時 w3 還在走（−0.213 → −0.284）
    assert abs(we[3] - wo[3]) > 0.06 and abs(we[2] - wo[2]) > 0.03
    S = lin_system()
    assert np.allclose(S["eig"], [0.3091, 0.7963, 1.0, 1.8946], atol=1e-4) and _near(S["eta_crit"], 1.0556, 1e-4)
    assert _near(S["eig"][2], 1.0, 1e-12)                                                 # 偏差那一欄和標準化的欄正交：特徵值恰好 1
    e = {eta: lin_gd(eta, 200) for eta in (0.5, 1.0, 1.04, 1.07, 1.2)}
    assert e[0.5][-1] < 1e-12 and e[1.0][-1] < 1e-9 and e[1.04][-1] < 1e-3 and e[1.07][-1] > e[1.07][0] and e[1.2][-1] > 1e10
    E0 = np.zeros(4) - S["w"]                                                            # e_{n+1} = (I − ηR) e_n（證明）→ 和直接迭代一樣
    M = np.eye(4) - 1.0 * S["R"]
    assert _near(np.linalg.norm(np.linalg.matrix_power(M, 40) @ E0), lin_gd(1.0, 40)[-1], 1e-12)
    # ---------------------------------------------------------------- 反向傳播（定理 3、(20.4)、例 2、圖 20.8）
    Xb, t0_ = boston_all()
    rng = np.random.RandomState(7)
    for out in ("lin", "tanh"):
        W1 = 0.3 * rng.randn(14, 2)
        W2 = 0.3 * rng.randn(3)
        tt = (t0_ - t0_.mean()) / t0_.std()
        g1, g2 = mlp_grad(Xb, tt, W1, W2, out)
        f1, f2 = mlp_grad_fd(Xb, tt, W1, W2, out)
        assert np.abs(g1 - f1).max() < 1e-7 and np.abs(g2 - f2).max() < 1e-7             # (20.4) 的號與指標對（第二法：中心差分）
    m1, m2 = mlp_batch(1), mlp_batch(2)
    assert 0.9 < m1[0] < 1.1 and 0.9 < m2[0] < 1.1                                       # 圖 20.8 從 1 開始
    assert _near(m1[-1], 0.199, 0.01) and _near(m2[-1], 0.143, 0.01)                      # 書：約 0.2、0.14（設定是推論）
    s1 = [mlp_batch(1, s)[-1] for s in range(5)]
    s2 = [mlp_batch(2, s)[-1] for s in range(5)]
    assert max(s1) - min(s1) < 0.02 and max(s2) < 0.17 and min(s2) > 0.12                  # 換 seed（數值）
    assert mlp_batch(1, out="tanh")[-1] > 0.3 and mlp_batch(2, out="tanh")[-1] > 0.28        # 輸出用 tanh 對不上圖 20.8
    Xr = xor_mlp()
    assert 60 <= Xr["success"].sum() <= 90                                               # 2-2-1 學 XOR：100 個 seed 約 3/4 成功（數值）
    # ---------------------------------------------------------------- 連續 Hopfield（定理 4、例 3、4、習題 20.5）
    for g in (0.5, 1.5, 4.0):
        for a in ((0.3, -0.5), (0.9, 0.2)):
            for W in (W_EX3, W_EX4, W_EX5):
                assert _near(hop_V(a, W, g), hop_V_quad(a, W, g), 1e-10)                  # (20.6) 的積分閉式 vs 數值積分
    for g in (0.5, 0.9):
        E = hop_eq(W_EX3, g, 2.0)
        assert len(E) == 1 and E[0]["stable"] and np.allclose(sorted(E[0]["eig"].real), [-1 - g, -1 + g])
    for g in (1.5, 4.0, 20.0):
        E = hop_eq(W_EX3, g, 2.0)
        c = ex3_c(g)
        assert len(E) == 3 and [d["stable"] for d in E] == [True, False, True] and np.allclose(E[2]["z"], [c, c], atol=1e-8)
    assert _near(ex3_c(1.5), 0.615868, 1e-6) and _near(ex3_c(20.0), 0.979315, 1e-6)      # γ → ∞ 趨近 (1, 1)
    E4 = hop_eq(W_EX4, 0.7, 3.0)
    assert len(E4) == 9 and sum(d["stable"] for d in E4) == 4                              # 圖 20.11：9 個臨界點、4 穩定 5 不穩定
    assert _near(ex4_c(0.7), 1.145746, 1e-6)
    C = _core()
    for d_ in E4:
        assert np.allclose(hop_jac(W_EX4, 0.7, d_["z"]), C.jacobian(hop_rhs(W_EX4, 0.7), d_["z"]), atol=1e-6)
    for W, g, z0 in ((W_EX4, 0.7, (0.3, -0.2)), (W_EX5, 0.7, (0.3, -1.0)), (W_EX3, 1.5, (0.8, -0.1))):
        _, Z, V = hop_traj(W, g, z0)
        assert np.all(np.diff(V) <= 1e-10) and V[-1] < V[0] - 0.05                         # V 沿軌道遞減（定理 4；W 對稱，有自回饋也可以）
    st = {g: [d for d in hop_eq(W_EX5, g, 15.0, 15) if d["stable"]] for g in (0.7, 50.0)}
    assert len(st[0.7]) == 2 and np.allclose(st[0.7][1]["z"], [11.8015, 3.9915], atol=1e-3)
    assert np.allclose(st[50.0][1]["z"], [12.9835, 4.0003], atol=1e-3)                     # 解答的 (12.98, 3.99)：γ 大時 x 對、y 是 4.00
    gg = np.geomspace(0.3, 1000, 120)
    best = min(abs(z[0] - 12.98) + abs(z[1] - 3.99) for z in ([d["z"] for d in hop_eq(W_EX5, g, 15.0, 7) if d["stable"]][-1] for g in gg))
    assert best > 0.009                                                                  # 沒有 γ 讓兩個座標同時是 (12.98, 3.99)（數值掃描）
    # ---------------------------------------------------------------- 離散 Hopfield（例 5、Program 20b、習題 20.6）
    assert W5.tolist() == [[0, -1, 1, 1, -1], [-1, 0, 1, 1, 3], [1, 1, 0, -1, 1], [1, 1, -1, 0, 1], [-1, 3, 1, 1, 0]]   # 書 p. 538 的 5W：對
    Wf = (MEM5.T @ MEM5) / 5 - 3 * np.eye(5) / 5
    assert np.allclose(Wf * 5, W5) and np.all(np.diag(W5) == 0)
    HD = _card_hopd()
    book_fields = {"x1": [0.4, 0.4, 0, 0.8, 0.8], "x2": [-0.8, -0.4, 0, 0.4, -0.8], "x3": [0.8, -0.4, 0.4, 0.8, 0], "x4": [0.8, 0.4, 0.4, 0.8, 0],
                   "x5": [0.6, 0.6, -0.4, 0.8, 0], "x6": [-0.4, -0.4, -0.4, -0.4, 0]}
    for k, fl in book_fields.items():
        assert [float(q) for q in HD["ex5"][k]["fields"]] == fl                              # 例 5 每一步的 v：全部對
    assert [HD["ex5"][k]["result"] for k in ("x1", "x2", "x3", "x4", "x5", "x6")] == ["x1", "x2", "x3", "x1", "x3", "-x1"]
    assert HD["ex6"] == {"a": "x2", "b": "x1", "c": "x3", "d": "-x1"}                     # 解答 20.6：對
    names = sorted(HD["fixed_names"])
    assert len(HD["fixed"]) == 8 and names == sorted(["x1", "x2", "x3", "-x1", "-x2", "-x3", "(-1, 1, 1, 1, 1)", "(1, -1, -1, -1, -1)"])
    assert HD["E_fixed"] == [Fraction(-6, 5)] and HD["E_levels"] == [Fraction(-6, 5), Fraction(-2, 5), Fraction(2, 5), Fraction(6, 5)]
    assert HD["mix"] == [-1, 1, 1, 1, 1]                                                  # 假記憶 = sgn(x1 − x2 + x3)（混合態）
    assert HD["prog20b"] == {"x1": 21, "x2": 60, "x3": 21, "(1, 1, -1, 1, 1)": 18}         # Program 20b：只有一半的順序印「x2」
    assert HD["prog20b_full"] == {"x1": 25, "x2": 60, "x3": 25, "(1, 1, -1, 1, 1)": 10}
    assert HD["x6_outcomes"] == {"x2": 12, "-x3": 12, "x1": 18, "x3": 18, "-x2": 18, "(-1, 1, 1, 1, 1)": 30, "-x1": 12}
    assert sum(HD["x6_outcomes"].values()) == 120
    assert HD["sync_seq"][0] == HD["sync_seq"][2] and HD["sync_seq"][1] == [1, 1, 1, 1, -1] and HD["sync_cycles"] == 12   # 同時更新：2 週期
    assert all(a >= b for a, b in zip(HD["E_x6"], HD["E_x6"][1:])) and HD["E_x6"][-1] == Fraction(-6, 5)
    for s in itertools.product([-1, 1], repeat=5):                                         # 非同步一步的能量變化 ΔE = −2|v_i| ≤ 0（證明：W 對稱、對角線 0）
        for i in range(5):
            v_ = int(W5[i] @ np.array(s))
            s2 = list(s)
            s2[i] = hsgn(v_, s[i])
            assert energy(s2) - energy(s) == (Fraction(-2 * abs(v_), 5) if s2[i] != s[i] else 0)
    rng = np.random.RandomState(11)                                                       # 有自回饋時（v_i 含 w_ii x_i）：翻轉一位 ΔE = −2|v_i| − 2w_ii（證明）
    for _ in range(40):                                                                  # ⇒ w_ii ≥ 0 也遞減（書 p. 535「要沒有自回饋」是充分條件）
        A = rng.randint(-3, 4, (6, 6))
        Wd = A + A.T
        s = rng.choice([-1, 1], 6)
        for i in range(6):
            v_ = int(Wd[i] @ s)
            s2 = s.copy()
            s2[i] = hsgn(v_, s[i])
            if s2[i] != s[i]:
                assert energy(s2, Wd, 1) - energy(s, Wd, 1) == -2 * abs(v_) - 2 * int(Wd[i, i])
    Wneg = np.array([[-3, 1], [1, 0]])                                                   # 負的自回饋：能量會上升（(1, 1) 更新第 1 個 → (−1, 1)，E 0.5 → 2.5）
    assert energy([1, 1], Wneg, 1) == Fraction(1, 2) and hsgn(int(Wneg[0] @ np.array([1, 1])), 1) == -1 and energy([-1, 1], Wneg, 1) == Fraction(5, 2)
    D = digits_X()
    assert D.shape == (5, 81) and [int((r > 0).sum()) for r in D] == [26, 27, 20, 31, 38]
    Wn = hebb(D)[0]
    for r in D:
        assert np.all(np.where(Wn @ r > 0, 1, -1) == r)                                   # 5 個數字都是不動點（N = 81）
    R = HD["recall"]
    assert R["ok"].min() > 0.5 and R["ok"].max() < 0.95 and _near(HD["mean_flips"], 28.6, 1.5) and _near(HD["mean_noise"], 27.0, 0.6)
    assert HD["demo"]["label"] == "2" and np.all(np.diff(HD["demo"]["E"]) < 0)
    # ---------------------------------------------------------------- 最小混沌神經模組（(20.7)–(20.9)、圖 20.13、Program 20c）
    F = nm_fixed(NM_CHAOS)
    F2 = nm_fixed_2d(NM_CHAOS)
    assert len(F) == 1 and len(F2) == 1 and np.allclose(F[0]["z"], F2[0], atol=1e-10)
    assert np.allclose(F[0]["z"], [-1.2804, 1.6951], atol=6e-5)                            # 書：P11 = (−1.2804, 1.6951)
    ev = np.sort(np.real(F[0]["eig"]))
    assert np.allclose(ev, [-3.1487, -0.2550], atol=6e-5)                                  # 書：−3.1487、−0.2550（鞍點）：對
    assert np.allclose(nm_jac(NM_CHAOS, F[0]["z"]), nm_jac_fd(NM_CHAOS, F[0]["z"]), atol=1e-6)
    C2 = nm_cycle2(NM_CHAOS)
    assert len(C2) == 1
    z0, z1, mu = C2[0]
    pts = sorted([z0, z1], key=lambda q: q[0])
    assert np.allclose(pts[0], [-7.8262, -0.4623], atol=6e-5) and np.allclose(pts[1], [0.3107, 2.9976], atol=6e-5)   # 書：P21、P22：對
    assert np.allclose(np.sort(np.real(mu)), [-2.0443, -0.00066], atol=1e-4)                # 不穩定（書：對）
    Pn = nm_orbit(NM_CHAOS, 0.0, 2.0, 10000)
    assert -13.8 < Pn[:, 0].min() < -13.5 and 1.8 < Pn[:, 0].max() < 1.9 and -2.3 < Pn[:, 1].min() < -2.1   # 圖 20.13 的範圍
    lam = nm_lyap(NM_CHAOS)
    lb = nm_lyap_benettin(NM_CHAOS)
    assert _near(lam[0], 0.230, 0.01) and _near(lb, lam[0], 0.01)                        # 混沌（數值；兩種算法）
    assert _near(lam[0] + lam[1], nm_logdet(NM_CHAOS, Pn[1000:]), 0.01)                   # λ1 + λ2 = 平均 log|det J|
    K, P11, J = nm_K_ogy()
    assert np.allclose(np.sort(np.real(np.linalg.eigvals(J - np.outer([1, 0], K)))), [ev[1], 0.0], atol=1e-10)   # OGY 增益：極點 {λ_s, 0}
    for eps, med_lo, med_hi in ((0.2, 20, 120), (0.1, 120, 600), (0.05, 600, 3000)):
        O = nm_ogy(eps)
        f = O["first"][O["first"] >= 0]
        assert len(f) > 0.8 * len(O["first"]) and med_lo < np.median(f) < med_hi and O["ok"][O["first"] >= 0].mean() > 0.95
        assert float(O["kick"]) <= np.linalg.norm(K) * eps + 1e-12
    E8 = ex188()
    assert np.allclose(E8["fixed"][0]["z"], [-1.020, 4.325], atol=1e-3) and np.linalg.norm(E8["end"] - E8["fixed"][0]["z"]) < 1e-9   # 接 L1804
    assert _near(E8["lyap"][0], math.log(0.598), 0.01)
    # ---------------------------------------------------------------- 雙穩神經模組（(20.10)、(20.11)、圖 20.14–20.16、Program 20d）
    B = bist_fixed()
    assert len(B) == 3
    assert np.allclose([d["z"] for d in B], [[-2.8331, -1.9655], [0.2371, 4.1638], [5.0648, 7.9996]], atol=6e-5)   # 書：三個不動點：對
    e11 = B[0]["eig"]
    assert np.allclose(sorted(e11, key=lambda q: q.imag), [0.0481 - 0.2388j, 0.0481 + 0.2388j], atol=6e-5)        # 實矩陣：共軛（書上印 −0.2020i）
    assert np.allclose(sorted(np.real(B[1]["eig"])), [0.2502, 6.3706], atol=6e-5) and np.allclose(sorted(B[2]["eig"], key=lambda q: q.imag), [0.0006 - 0.0055j, 0.0006 + 0.0055j], atol=6e-5)
    BD = _card_bist()
    for arr in (BD["alpha"]["xu"], BD["alpha"]["xd"], BD["b1"]["xu"], BD["b1"]["xd"]):
        assert np.abs(arr - 0).max() < 13.0 + 5.0 and arr.max() < 13.0 + 1e-9              # x < 13（b1 ≤ 2 的段）
    assert BD["alpha"]["xd"].max() > 12.99                                                # 往回掃停在 13，不是 15
    assert _near(BD["alpha"]["ns"], 0.5758, 1e-3) and 0.6 < BD["alpha"]["jump"] < 1.1       # 下支在 α = 0.576 失穩；掃描時約 0.8 跳（書：約 1）
    assert np.abs(np.diff(BD["alpha"]["xd"])).max() < 0.35 and np.abs(np.diff(BD["alpha"]["xu"])).max() > 2.0                             # 往回掃沒有跳：從 5 慢慢升到 13
    fb = BD["b1"]["folds"]
    assert _near(fb[0], -0.935, 1e-3) and _near(fb[1], 3.550, 1e-3)                         # 書：−1 < b1 < 3.5
    assert _near(BD["b1"]["loss"], 3.159, 0.002) and _near(BD["b1"]["jump_down"], -1.0, 0.05) and 3.35 < BD["b1"]["jump_up"] < 3.6
    assert _near(BD["low5"]["tanh"], -9.85, 0.01) and _near(BD["low5"]["sig"], -8.81, 0.01)   # 圖 20.15 左端 −9.85：是 tanh，不是 Program 20d 的 σ
    assert _near(BD["p20d_up"], 1.24, 0.03) and _near(BD["p20d_down"], -0.33, 0.03)          # Program 20d 照抄：迴圈是 (−0.33, 1.24)，對不上圖 20.15
    assert _near(BD["w11"]["ns"], 5.703, 1e-3) and _near(BD["w11"]["fold"], 3.7097, 2e-4)
    xw_up = BD["w11"]["xu"]
    assert xw_up[-1] > 4.9 and BD["w11"]["xd"][0] < -2.0                                    # w11 = 7：往下掃從下支開始、往上掃回到上支（圖 20.16 的雙穩）
    E9 = BD["ex209"]
    assert _near(E9["mod"], 2.1366, 1e-3) and abs(E9["lyap"][0]) < 0.01 and _near(E9["rot"], 0.0939, 0.002)   # 習題 20.9：擬週期（數值）
    w8 = BD["ex208"]["w"]
    assert _near(w8[0], 4.6377, 1e-3) and _near(w8[1], 5.2078, 1e-3)                        # 習題 20.8(e)：解答「約 4.5 < w < 5.5」
    up, xu, dn, xd = BD["ex208"]["ramp"]
    assert 5.2 < jump_at(up, xu, 0.0) < 5.4 and 4.5 < jump_at(dn, xd, 0.0) < 4.65
    aa_ = np.linspace(-6, 6, 13)
    thb, wb, thc, wc = pas_curves(aa_, 0.3)
    for a_, th_, w_ in zip(aa_, thb, wb):                                                  # 習題 20.8(b)：fixed point 且 γ + wσ′ = 1
        s_ = 1 / (1 + math.exp(-a_))
        assert _near(0.3 * a_ + th_ + w_ * s_, a_, 1e-9) and _near(0.3 + w_ * s_ * (1 - s_), 1.0, 1e-12)
    for a_, th_, w_ in zip(aa_, thc, wc):                                                  # (c)：γ + wσ′ = −1
        s_ = 1 / (1 + math.exp(-a_))
        assert _near(0.3 * a_ + th_ + w_ * s_, a_, 1e-9) and _near(0.3 + w_ * s_ * (1 - s_), -1.0, 1e-12)
    # ---------------------------------------------------------------- Sage 對照（codes\sage_check\ds_neural_sage.json）
    sj = _sage()
    assert sj is not None, "缺 sage_check/ds_neural_sage.json（Sage 對照）"
    assert sj["W5"] == W5.tolist() and sj["W5_eig"] == ["-3/5", "-3/5", "1/5", "1/5", "4/5"]
    assert sorted(str(Fraction(q).limit_denominator(100)) for q in np.round(np.linalg.eigvalsh(W5 / 5), 12)) == sorted(sj["W5_eig"])
    assert {k: str(v) for k, v in zip(map(lambda s: ",".join(map(str, s)), itertools.product([-1, 1], repeat=5)), (energy(s) for s in itertools.product([-1, 1], repeat=5)))} == sj["energy"]
    assert sorted(",".join(map(str, s)) for s in HD["fixed"]) == sorted(sj["fixed"])
    assert {k: [str(q) for q in HD["ex5"][k]["fields"]] for k in HD["ex5"]} == sj["ex5_fields"]
    assert HD["ex6"] == sj["ex6"] and HD["prog20b"] == sj["prog20b"] and HD["x6_outcomes"] == sj["x6_outcomes"] and HD["sync_cycles"] == sj["sync_cycles"]
    assert all(sj["deriv"].values()) and sj["lyap_identity"] and sj["hop_int"]
    assert sorted(sj["ex3_origin_eig"]) == ["-gamma - 1", "gamma - 1"] and sj["ex4_origin_eig"] == ["2*gamma - 1", "2*gamma - 1"]   # 例 3：−1 ± γ（γ = 1 分岔）；例 4：2γ − 1（γ = 1/2）
    num = lambda key: np.array([float(q) for q in sj[key]])
    assert np.allclose(num("nm_P11"), F[0]["z"], atol=1e-10) and np.allclose(np.sort(num("nm_P11_eig")), ev, atol=1e-9)
    assert np.allclose(num("nm_P21"), pts[0], atol=1e-9) and np.allclose(num("nm_P22"), pts[1], atol=1e-9)
    assert np.allclose(num("bist_x"), [d["z"][0] for d in B], atol=1e-10)
    assert np.allclose(num("bist_P11_eig_im"), sorted(e11.imag), atol=1e-9)
    assert np.allclose(num("fold_b1"), fb, atol=1e-9) and _near(float(sj["fold_w11"]), BD["w11"]["fold"], 1e-8)
    assert _near(float(sj["ns_alpha"]), BD["alpha"]["ns"], 1e-7) and _near(float(sj["ns_w11"]), BD["w11"]["ns"], 1e-7)
    assert np.allclose(num("pas_w"), w8, atol=1e-9) and _near(float(sj["ex4_c"]), ex4_c(0.7), 1e-10) and _near(float(sj["ex3_c15"]), ex3_c(1.5), 1e-10)
    assert np.allclose(num("ex5b_07"), st[0.7][1]["z"], atol=1e-8) and np.allclose(num("R_eig"), S["eig"], atol=1e-10)
    assert _near(float(sj["ex209_mod"]), E9["mod"], 1e-9) and np.allclose(num("ex188"), E8["fixed"][0]["z"], atol=1e-9)
    return time.time() - t0


def check():
    t = check20()
    print(f"check20 {t:.1f} 秒")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("ds_neural 全部驗證通過")
