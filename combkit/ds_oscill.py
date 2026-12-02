# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_oscill.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_oscill.py —— Lynch《Dynamical Systems with Applications using Python》第 21 章「Binary Oscillator Computing」（場景別名 D21）
（純 Python＋numpy／scipy；不 import manim；numba 不需要（最慢的是 2×2 乘法器的 24 維 ODE、雜訊試驗、權重衰退的二分搜尋、Josephson 結的掃描，靠 .npz 快取）。
第 21 章的基礎代理人建立；結構照 ds_neural.py：檔頭 docstring 就是 API，card21(part) 是畫面數字，check21() 用第二法核對每個數字。
為什麼另開一個檔、不接在 ds_apps 後面（plan_book.md §5 原本說第 16、20、21 章共用）：本章的 Hodgkin–Huxley、FitzHugh–Nagumo 電路、Josephson 結和第 16 章的光學無關，
也和第 20 章的學習律、Hopfield 無關，又要自己的快取與 Sage 對照檔；照第 18–20 章一章一檔，場景代理人只要讀一個檔頭。）

第 21 章：二元振子計算（書 pp. 557–589、解答 pp. 640–641；公式與書上錯誤見 ref\\md\\ch21_formulas.md，計畫見 notes\\plan_ch21.md；`from utils import ds_oscill as D21`）
**數值結果（放電次數、頻率、閾值的二分搜尋、真值表的模擬、雜訊試驗、退化區間、掃描的跳點）是數值佐證，不是證明**；設定（積分器、容差、時間、起點、種子）都寫在函式的預設值裡。
Sage 對照：codes\\sage_check\\ds_oscill_sage.py 在 WSL 的 SageMath 10.9 算出的值存在 ds_oscill_sage.json（進 git），check21() 讀它比對（平常不需要 Sage；combkit 的複本讀 combkit\\sage_check\\ds_oscill_sage.json）。
「振盪＝1」的判準（本模組的約定，非書上）：一段時間的後半段 u 的峰對峰值 > AMP_ON = 0.2（Program 21b 的參數下，開著的振子峰對峰 ≥ 0.57、關著的 → 0）。

Hodgkin–Huxley（21.1–21.5；圖 21.2、21.3；Program 21a；習題 21.1）
    HH = dict(C, gNa, gK, gL, VNa, VK, VL)（(21.5)）；HH_Y0 = (−65, 0.05, 0.6, 0.32)（Program 21a 的起點＝靜止態）
    hh_rates(V) -> (αm, βm, αh, βh, αn, βn)（(21.4)；V = −40、−55 的 0/0 用極限值）；hh_inf(V) -> (V, m∞, h∞, n∞)
    hh_rhs(X, t, I)（(21.2)、(21.3)；I 是常數或 I(t)）；hh_rest(I=0) -> X（靜止態：**V = −65.000 mV**，所以 V 是膜電位本身、不是「和靜止電位的差」）
    hh_jac(X, I)（中心差分）；hh_hopf() -> (I_H, V_H)：靜止態失穩（複數對穿過虛軸）的電流 9.750（非書上；Sage 用 Hurwitz 行列式獨立算）
    prog21a(dt=0.1) -> dict(t, V, m, h, n, I, spikes)   照抄（odeint）；I = 10（100 < t ≤ 200）、25（t > 300）；圖 21.3：7 個、10 個放電
    hh_spikes(I, T=1000, dt=0.02, method="odeint"|"lsoda") -> 放電時刻（V 往上穿過 0 mV）；hh_freq(I) -> Hz（500 ms 以後的平均間隔）
    hh_thresholds() -> dict(single, repetitive, hopf)：從靜止態加常數電流：一次放電 2.34、持續放電 6.25（解答「約 6.3」對）、Hopf 9.75（數值；非書上）
    hh_fI() -> dict(I, f)：頻率–電流曲線（6.3 → 52.6 Hz 起跳：不是從 0 開始；8 → 62.5 Hz（解答對）、20 → 86.5 Hz（解答「約 80 Hz」對不上））
FitzHugh–Nagumo 閾值振子（(21.6)；圖 21.5；習題 21.2；Program 21b 的參數）
    FHN_TH = FHN_GA = FHN_EP = 0.1（Program 21b）；fhn_f(u) = u(u − θ)(1 − u)；fhn_eq(C) -> (u, v)（唯一：C = u/γ − f(u) 遞增，判別式 < 0，證明）
    fhn_jac(u) = [[f′(u), −1], [ε, −εγ]]；fhn_hopf() -> (C_H1, C_H2) = (0.54207, 6.66741)：tr J = 0（f′(u) = εγ）；C_H1 < C < C_H2 才振盪
    fhn_run(C, T=1500, u0=(0.3, C)) -> (t, X)；fhn_amp(C) 後段峰對峰值；fhn_period(C)（C = 1：22.9）
    **書上 p. 567「輸入用 C = 0.5」**：0.5 < C_H1，唯一的平衡點是穩定焦點、不振盪；Program 21b 用的是 1（證明＋數值）
    ex2_rhs(cst=−0.0035)：解答 21.2 的系統 ẋ = (x+0.1)(x−0.039)(0.9−x) + cst − y、ẏ = 0.008(x − 2.54y)；
        **印的 −0.0035 讓 ẋ(0,0) = −0.00701 ≠ 0**；+0.0035 才幾乎在原點（−0.00001；精確要 +0.00351）；ex2_cycle(cst) -> dict(eq, xr, yr, period, t, x, y)
        +0.0035 的極限環週期 128.1、x ∈ [−0.341, 0.842]，和圖 21.5 的 8 個峰對得上（推論：圖 21.5 就是這個系統）；−0.0035 是 143.4（[0, 1000] 有 6 個峰）
振子電路（21.2；(21.7)–(21.11)；Program 21b；圖 21.6–21.8、21.15、21.16、23.3；習題 21.3–21.8）
    s_couple(v)：Program 21b 的 1/(1 + e^{−100v + 60})（＝(21.10) 的 m = 100、c = 0.6，**程式的 m = −100、c = 60 是另一種寫法**；耦合走慢變數 v）
    circuit(n_in, W, drives, bias=None) -> rhs；W[i, j] 是 i → j 的權重（(21.11) 的寫法）；drives(t) -> (n_in,)（輸入振子的電流）
    circuit_run(rhs, N, T, y0=None, dt=0.1, method="odeint"|"lsoda") -> (t, X)（X 的第 2k、2k+1 欄是第 k 個振子的 u、v）
    seg_bits(t, X, k, seg, nseg) -> list[0/1]：每段後半的峰對峰值 > AMP_ON
    W_HALF（(21.11)）、W_FULL、W_MULT、W_COUNT7＋B_COUNT7（後兩個非書上）；HALF_DRIVE（Program 21b）、FULL_SEQ（圖 21.7 的 8 段）、MULT_DRIVE（圖 23.3 的 16 段）
    prog21b(fixed=True) -> dict(t, U (N,4), bits)   fixed=False 照抄：**du3 的括號把 −v3 與輸入都乘上 −u3，u3(0) = 0 就永遠是 0：O1 從不振盪**；fixed=True 改成和 du4 一樣
    half_sim()、full_sim()、mult_sim()、count7_sim() -> dict(t, U, bits)（快取）；transmission() -> dict(C, smin, smean, amp)：一個振子收到常數 C 時 s(v) 的值（0.45 → 0、0.8 → 1）
    門的邏輯（精確，Fraction）：gate(total, T)；t_window(on, off) -> (max off, min on)；half_window()、full_window() -> (9/20, 4/5)（同一組 W 兩者都行；Sage 同）
        half_ineq_ok(w1, T, x1)：(21.9) 第三列 2w1 − x1 < T ⇔ **x1 > 2w1 − T**（書上 p. 566 寫 T/2 + w1，不等價：反例 T = 0.5、w1 = 0.8、x1 = 1.08 書上的條件成立、O1 卻沒被壓住）
        count7_logic(w, b, x) -> 8×3 的位元；COUNT7_W：w = 0.35、b = (0.45, 0.1, −0.6)、x21 = 0.7、x31 = x32 = 1.4（＝2w、4w、4w：二進位權重）；count7_nobias_infeasible() -> True（證明）
        mult_table() -> 16 列 (I1..I4, O1, O5, O7, O8)：A = (I2 I1)、B = (I4 I3)、O1 O5 O7 O8 = p0 p1 p2 p3（從圖 21.16 推論的對應）；BOOK_MULT（圖 23.3(a) 照抄）一致
    flip_run(IC=1, w1=1, x1=1, p1=(950, 1000), p2=(1950, 2000), T=3000, sigma=0, seed=0) -> dict(t, U, bits)（SR 正反器；書上沒給參數，本模組的選擇＝非書上）
    flip_states(IC, w1, x1) -> 自洽的 (Ô1, Ô2)：只有 (1,0)、(0,1)（邏輯層，證明）；flip_min_pulse() 最短的觸發脈衝長度（數值）
    flip_noise(sigmas, seeds=20) -> dict：雜訊（Euler–Maruyama，dt = 0.05）下記憶不翻、而且置位／重置都成功的比例（數值；習題 21.8）
    degrade() -> dict(lo, hi, logic_lo, logic_hi)：半加器的所有權重乘 s，模擬上真值表還對的 s 區間（數值；21.4 的「退化檢驗」的示意，非書上）
Josephson 結與憶阻器（21.3；(21.12)–(21.15)；圖 21.9、21.10、21.12；Program 21c–21e；習題 21.9、21.10）
    jj_rhs(k, b)：φ′ = Ω、Ω′ = κ − βΩ − sin φ（(21.13)）；jj_eq(k) -> [(φ, 種類)]（κ < 1：sin φ = κ 兩個；κ = 1 合併＝鞍結；κ > 1 沒有）
    jj_H(phi, Om) = Ω²/2 − cos φ（κ = β = 0；習題 21.9）；prog21c(kappa=1.4, b=1.2) -> (sin φ, Ω)   照抄
    jj_omega_range(k, b) -> 後段 Ω 的 (min, max)：κ = 1.4 → (0.479, 1.717)（**圖 21.9 是 κ = 1.4**；書上文字寫 κ = 2：(1.14, 2.13)）
    jj_period(k, b)：β = 1.2、κ → 1⁺ 週期 → ∞（從 0 頻率起跳；和 HH 對照）
    jj_retrap(b) -> κ_r：往下掃時跑動態消失的電流（鞍點不穩定流形的打靶法）；β = 0.6 → 0.6963（書上 κ_c ≈ 0.6965：推論圖 21.10 用 β_J = 0.6）
    jj_beta_star() -> β*≈1.19：β ≥ β* 沒有遲滯（κ_r = 1）；**Program 21c、21d 的 β_J = 1.2 在 β* 以上**，所以圖 21.10 的遲滯不是這個 β
    jj_beta_for(kc=0.6965) -> 0.6002（κ_r(β) = κ_c 的 β）；fhn_field(C)、ex2_field(cst)、jj_field(k, b)：給 PhasePlane.field 的 f(p)；hh_trace(I) 常數電流的 V(t)
    jj_sweep(b=0.6) -> dict(ku, eu, kd, ed, eu_avg, ed_avg)：κ 慢慢往上再往下（每個 κ 積 150、量後半），⟨η⟩ = β(max Ω + min Ω)/2（書上的定義）與時間平均 β⟨Ω⟩_t
        時間平均的恆等式 β⟨Ω⟩_t = κ − ⟨sin φ⟩_t（證明）：「κ = ⟨η⟩」只在 κ 大時近似成立
    mem_loop(w0=0.5, T=20, t_end=40) -> dict(t, v, i, w)   Program 21e（圖 21.12 (a) w0 = 0.5、(b) 0.6）；v = sin(2πt/T)（**圖 21.12 的說明寫 sin(πt/T)**）
畫面數字
    card21(part) -> dict（＝ card_values(part)[part]，算一次就記住）：hh（L2101）、fhn（L2102）、half（L2103）、full（L2104）、flip（L2105）、jj（L2106）；key 全表在 ref\\md\\ch21_formulas.md §8
    thin_trace(t, u, n=1500) -> (t, u)：每格保留最小、最大值（尖峰不會被抽樣吃掉）
    check21()   第 21 章全部驗證（check() 也跑它）；`python utils/ds_oscill.py` 印「ds_oscill 全部驗證通過」
"""
import json
import math
import sys
import time
import warnings
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import odeint, solve_ivp
from scipy.optimize import brentq

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

warnings.filterwarnings("ignore", category=RuntimeWarning)
warnings.filterwarnings("ignore", category=DeprecationWarning)
CACHE = Path(__file__).resolve().parent / "cache"
SAGE_JSON = next((p for p in (Path(__file__).resolve().parents[1] / "sage_check" / "ds_oscill_sage.json",     # lynch_ds：codes/sage_check/
                               Path(__file__).resolve().parent / "sage_check" / "ds_oscill_sage.json")          # combkit：combkit/sage_check/
                  if p.exists()), Path(__file__).resolve().parents[1] / "sage_check" / "ds_oscill_sage.json")
_MEMO = {}
_CARD = {}
AMP_ON = 0.2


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
        out = {k: np.asarray(v) for k, v in build().items()}
        CACHE.mkdir(exist_ok=True)
        np.savez_compressed(path, version=version, **out)
        return out
    return _memo(name, load)


def thin_trace(t, u, n=1500):
    """每格保留最小、最大值（照時間先後），點數 ≤ 2n。"""
    t, u = np.asarray(t, float), np.asarray(u, float)
    if len(t) <= 2 * n:
        return t, u
    edges = np.linspace(0, len(t), n + 1).astype(int)
    idx = []
    for a, b in zip(edges[:-1], edges[1:]):
        seg = u[a:b]
        i, j = a + int(np.argmin(seg)), a + int(np.argmax(seg))
        idx += sorted({i, j})
    idx = np.array(idx)
    return t[idx], u[idx]


# ====================================================================== Hodgkin–Huxley（21.1–21.5）
HH = dict(C=1.0, gNa=120.0, gK=36.0, gL=0.3, VNa=50.0, VK=-77.0, VL=-54.402)
HH_Y0 = (-65.0, 0.05, 0.6, 0.32)


def _xexp(z):
    """z / (1 − e^{−z})，z → 0 時 → 1。"""
    z = np.asarray(z, float)
    small = np.abs(z) < 1e-7
    return np.where(small, 1.0 + z / 2, z / np.where(small, 1.0, -np.expm1(-z)))


def hh_rates(V):
    am = _xexp(0.1 * (V + 40.0))                     # 0.1(V+40)/(1 − e^{−0.1(V+40)})
    bm = 4.0 * np.exp(-0.0556 * (V + 65.0))
    ah = 0.07 * np.exp(-0.05 * (V + 65.0))
    bh = 1.0 / (1.0 + np.exp(-0.1 * (V + 35.0)))
    an = 0.1 * _xexp(0.1 * (V + 55.0))               # 0.01(V+55)/(1 − e^{−0.1(V+55)})
    bn = 0.125 * np.exp(-0.0125 * (V + 65.0))
    return am, bm, ah, bh, an, bn


def hh_inf(V):
    am, bm, ah, bh, an, bn = hh_rates(V)
    return np.array([V, am / (am + bm), ah / (ah + bh), an / (an + bn)], float)


def _hh_ionic(V, m, h, n):
    p = HH
    return p["gNa"] * m ** 3 * h * (V - p["VNa"]) + p["gK"] * n ** 4 * (V - p["VK"]) + p["gL"] * (V - p["VL"])


def hh_rhs(X, t, I):
    V, m, h, n = X
    Iv = I(t) if callable(I) else I
    am, bm, ah, bh, an, bn = hh_rates(V)
    return [(Iv - _hh_ionic(V, m, h, n)) / HH["C"], am * (1 - m) - bm * m, ah * (1 - h) - bh * h, an * (1 - n) - bn * n]


def _hh_Iss(V):
    """穩態分支上維持 V 所需的常數電流。"""
    return float(_hh_ionic(*hh_inf(V)))


def hh_rest(I=0.0):
    V = brentq(lambda V: _hh_Iss(V) - I, -80.0, -45.0, xtol=1e-13)
    return hh_inf(V)


def hh_jac(X, I, h=1e-6):
    X = np.asarray(X, float)
    return np.array([(np.array(hh_rhs(X + h * e, 0, I)) - np.array(hh_rhs(X - h * e, 0, I))) / (2 * h) for e in np.eye(4)]).T


def hh_hopf():
    def maxre(I):
        return np.linalg.eigvals(hh_jac(hh_rest(I), I)).real.max()
    I = brentq(maxre, 5.0, 15.0, xtol=1e-10)
    return I, float(hh_rest(I)[0])


def hh_trace(I, T=150.0, dt=0.05):
    """常數電流 I 從靜止態開始的 V(t)（給畫面：2.0 不放電、2.5 放一次、8 一直放）。"""
    def build():
        t = np.arange(0.0, T, dt)
        X = odeint(hh_rhs, list(HH_Y0), t, args=(I,), rtol=1e-8, atol=1e-10)
        return dict(t=t, V=X[:, 0], spikes=_upcross(t, X[:, 0]))
    return _memo(("hht", I, T, dt), build)


def hh_input(t):
    return 10.0 * (t > 100) - 10.0 * (t > 200) + 25.0 * (t > 300)


def _upcross(t, V, level=0.0):
    k = np.where((V[1:] > level) & (V[:-1] <= level))[0]
    return t[k + 1]


def prog21a(dt=0.1):
    def build():
        t = np.arange(0.0, 400.0, dt)
        X = odeint(hh_rhs, list(HH_Y0), t, args=(hh_input,))
        return dict(t=t, V=X[:, 0], m=X[:, 1], h=X[:, 2], n=X[:, 3], I=hh_input(t), spikes=_upcross(t, X[:, 0]))
    return _memo(("p21a", dt), build)


def hh_spikes(I, T=1000.0, dt=0.02, method="odeint", y0=HH_Y0):
    t = np.arange(0.0, T, dt)
    if method == "odeint":
        X = odeint(hh_rhs, list(y0), t, args=(I,), rtol=1e-8, atol=1e-10)
    else:
        X = solve_ivp(lambda tt, x: hh_rhs(x, tt, I), (0, T), list(y0), method="LSODA", t_eval=t, rtol=1e-9, atol=1e-11, max_step=0.5).y.T
    return _upcross(t, X[:, 0])


def hh_freq(I, method="odeint"):
    s = hh_spikes(I, method=method)
    s = s[s > 500.0]
    return 1000.0 / float(np.mean(np.diff(s))) if len(s) > 2 else 0.0


def hh_thresholds():
    def build():
        rep = brentq(lambda I: (np.sum(hh_spikes(I, T=600.0) > 400.0) > 0) - 0.5, 6.0, 6.5, xtol=1e-4)
        one = brentq(lambda I: (len(hh_spikes(I, T=100.0)) > 0) - 0.5, 1.0, 3.0, xtol=1e-4)
        IH, VH = hh_hopf()
        return dict(single=one, repetitive=rep, hopf=IH, hopf_V=VH)
    return {k: float(v) for k, v in _cached("ch21_hh_thr", 1, build).items()}


HH_FI_I = (6.3, 6.5, 7.0, 8.0, 9.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 40.0)


def hh_fI():
    return _cached("ch21_hh_fI", 1, lambda: dict(I=np.array(HH_FI_I), f=np.array([hh_freq(I) for I in HH_FI_I])))


# ====================================================================== FitzHugh–Nagumo（(21.6)；Program 21b 的參數）
FHN_TH = FHN_GA = FHN_EP = 0.1


def fhn_f(u, th=FHN_TH):
    return u * (u - th) * (1.0 - u)


def fhn_fp(u, th=FHN_TH):
    return -3.0 * u ** 2 + 2.0 * (1.0 + th) * u - th


def fhn_eq(C):
    u = brentq(lambda u: u / FHN_GA - fhn_f(u) - C, -5.0, 20.0, xtol=1e-14)
    return u, u / FHN_GA


def fhn_jac(u):
    return np.array([[fhn_fp(u), -1.0], [FHN_EP, -FHN_EP * FHN_GA]])


def fhn_hopf():
    """tr J = 0：3u² − 2(1+θ)u + θ + εγ = 0；C = u/γ − f(u)。回傳 (C_H1, C_H2, u_H1, u_H2)。"""
    a, b, c = 3.0, -2.0 * (1 + FHN_TH), FHN_TH + FHN_EP * FHN_GA
    r = sorted(((-b - math.sqrt(b * b - 4 * a * c)) / (2 * a), (-b + math.sqrt(b * b - 4 * a * c)) / (2 * a)))
    C = [u / FHN_GA - fhn_f(u) for u in r]
    return C[0], C[1], r[0], r[1]


def fhn_rhs(C):
    return lambda t, x: [fhn_f(x[0]) - x[1] + C, FHN_EP * (x[0] - FHN_GA * x[1])]


def fhn_field(C):
    """給 PhasePlane.field 的 f(p)：p = (u, v)（Program 21b 的寫法；(21.6) 的 (v, w)）。"""
    return lambda p: np.array(fhn_rhs(C)(0.0, p))


def fhn_run(C, T=1500.0, u0=None, n=15001):
    u0 = (0.3, C) if u0 is None else u0
    s = solve_ivp(fhn_rhs(C), (0, T), list(u0), rtol=1e-9, atol=1e-11, max_step=0.5, dense_output=True)
    t = np.linspace(0, T, n)
    return t, s.sol(t).T


def fhn_amp(C, T=3000.0, u0=None):
    t, X = fhn_run(C, T, u0, n=30001)
    u = X[t > T - 500, 0]
    return float(u.max() - u.min())


def fhn_period(C, T=1500.0):
    t, X = fhn_run(C, T)
    s = _upcross(t, X[:, 0], 0.3)
    s = s[s > T / 2]
    return float(np.mean(np.diff(s)))


FHN_AMP_C = (0.45, 0.5, 0.53, 0.545, 0.55, 0.56, 0.58, 0.6, 0.65, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5)


def fhn_amp_curve():
    return _cached("ch21_fhn_amp", 1, lambda: dict(C=np.array(FHN_AMP_C), amp=np.array([fhn_amp(C) for C in FHN_AMP_C]),
                                                   amp_far=np.array([fhn_amp(C, u0=(0.9, 0.0)) for C in FHN_AMP_C])))


EX2_BOOK = -0.0035


def _ex2_g(x):
    return (x + 0.1) * ((x - 0.039) * (0.9 - x))


def ex2_rhs(cst=EX2_BOOK):
    return lambda t, z: [_ex2_g(z[0]) + cst - z[1], 0.008 * (z[0] - 2.54 * z[1])]


def ex2_field(cst=EX2_BOOK):
    return lambda p: np.array(ex2_rhs(cst)(0.0, p))


def ex2_cycle(cst=EX2_BOOK, T=3000.0):
    def build():
        x = brentq(lambda x: _ex2_g(x) + cst - x / 2.54, -0.2, 0.1, xtol=1e-15)
        s = solve_ivp(ex2_rhs(cst), (0, T), [0.01, 0.0], rtol=1e-10, atol=1e-12, max_step=0.5, dense_output=True)
        tt = np.linspace(1000, T, 40001)
        Z = s.sol(tt)
        up = _upcross(tt, Z[0], 0.3)
        tf = np.linspace(0, 1000, 4001)
        Zf = s.sol(tf)
        return dict(eq=(x, x / 2.54), xr=(float(Z[0].min()), float(Z[0].max())), yr=(float(Z[1].min()), float(Z[1].max())),
                    period=float(np.mean(np.diff(up))), t=tf, x=Zf[0], y=Zf[1], peaks=int(len(_upcross(tf, Zf[0], 0.6))))
    return _memo(("ex2", cst), build)


# ====================================================================== 振子電路（(21.7)–(21.11)）
def s_couple(v, m=-100.0, c=60.0):
    """Program 21b 的 1/(1 + exp(m v + c))；m = −100、c = 60 ⇔ (21.10) 的 1/(1 + e^{100(−v + 0.6)})。"""
    return 1.0 / (1.0 + np.exp(np.clip(m * np.asarray(v, float) + c, -700, 700)))


def s_book(x, m=100.0, c=0.6):
    """(21.10)：1/(1 + e^{m(−x + c)})；S(c) = 1/2（c 是中點）。"""
    return 1.0 / (1.0 + np.exp(np.clip(m * (-np.asarray(x, float) + c), -700, 700)))


def circuit(n_in, W, drives, bias=None):
    W = np.asarray(W, float)
    N = W.shape[0]
    bias = np.zeros(N) if bias is None else np.asarray(bias, float)

    def rhs(X, t):
        u, v = X[0::2], X[1::2]
        I = bias.copy()
        I[:n_in] += drives(t)
        I += s_couple(v) @ W
        out = np.empty_like(X)
        out[0::2] = fhn_f(u) - v + I
        out[1::2] = FHN_EP * (u - FHN_GA * v)
        return out
    return rhs


def circuit_run(rhs, N, T, y0=None, dt=0.1, method="odeint"):
    t = np.arange(0.0, T, dt)
    y0 = np.zeros(2 * N) if y0 is None else np.asarray(y0, float)
    if method == "odeint":
        X = odeint(rhs, y0, t, rtol=1e-6, hmax=0.5)
    else:
        X = solve_ivp(lambda tt, x: rhs(x, tt), (0, T), y0, method="LSODA", t_eval=t, rtol=1e-8, atol=1e-10, max_step=0.5).y.T
    return t, X


def seg_bits(t, X, k, seg, nseg, amp=AMP_ON):
    u = X[:, 2 * k]
    out = []
    for a in range(nseg):
        s = (t > a * seg + 0.5 * seg) & (t < (a + 1) * seg)
        out.append(int(u[s].max() - u[s].min() > amp))
    return out


def _W(N, edges):
    W = np.zeros((N, N))
    for i, j, w in edges:
        W[i, j] = w
    return W


W_HALF = _W(4, [(0, 2, 0.8), (1, 2, 0.8), (0, 3, 0.45), (1, 3, 0.45), (3, 2, -1.5)])          # (21.11)：I1, I2, O1, O2
W_FULL = _W(5, [(i, 3, 0.8) for i in range(3)] + [(i, 4, 0.45) for i in range(3)] + [(4, 3, -1.5)])   # I1..I3, O1, O2（同一組權重；非書上）


def HALF_DRIVE(t):
    return np.array([1.0 * (t > 500) - 1.0 * (t > 1000) + 1.0 * (t > 1500), 1.0 * (t > 1000)])


FULL_SEQ = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1))   # 圖 21.7(b) 的 8 段（每段 500）


def FULL_DRIVE(t):
    return np.array(FULL_SEQ[min(int(t // 500), 7)], float)


def _mult_W():
    g = lambda i: 3 + i                         # O_i 的索引（I1..I4 是 0..3）
    e = []
    for o, a, b in ((1, 0, 2), (2, 0, 3), (3, 1, 2), (4, 1, 3)):     # O1 = I1∧I3、O2 = I1∧I4、O3 = I2∧I3、O4 = I2∧I4
        e += [(a, g(o), 0.45), (b, g(o), 0.45)]
    e += [(g(2), g(5), 0.8), (g(3), g(5), 0.8), (g(2), g(6), 0.45), (g(3), g(6), 0.45), (g(6), g(5), -1.5)]   # O5 = O2⊕O3、O6 = O2∧O3
    e += [(g(4), g(7), 0.8), (g(6), g(7), 0.8), (g(4), g(8), 0.45), (g(6), g(8), 0.45), (g(8), g(7), -1.5)]   # O7 = O4⊕O6、O8 = O4∧O6
    return _W(12, e)


W_MULT = _mult_W()


def MULT_DRIVE(t):
    a = min(int(t // 500), 15)
    return np.array([(a >> (3 - i)) & 1 for i in range(4)], float)        # 列的順序 I1 I2 I3 I4（I4 變得最快，圖 23.3(b)）


COUNT7_W = dict(w=0.35, b=(0.45, 0.1, -0.6), x21=0.7, x31=1.4, x32=1.4)   # 非書上：O1、O2、O3 的偏差；抑制 = 2w、4w、4w


def _count7_W():
    c = COUNT7_W
    O1, O2, O3 = 7, 8, 9
    e = [(i, o, c["w"]) for i in range(7) for o in (O1, O2, O3)] + [(O2, O1, -c["x21"]), (O3, O1, -c["x31"]), (O3, O2, -c["x32"])]
    return _W(10, e), np.array([0.0] * 7 + list(c["b"]))


W_COUNT7, B_COUNT7 = _count7_W()


def COUNT7_DRIVE(t):
    k = min(int(t // 500), 7)
    return np.array([1.0 if i < k else 0.0 for i in range(7)])


def _prog21b_rhs_printed():
    th = ga = ep = FHN_TH
    m, c = -100, 60

    def rhs(X, t):
        u1, v1, u2, v2, u3, v3, u4, v4 = X
        i1, i2 = HALF_DRIVE(t)
        S = lambda v: 1 / (1 + np.exp(m * v + c))
        du3 = -u3 * ((u3 - th) * (u3 - 1) - v3 + 0.8 * S(v1) + 0.8 * S(v2) - 1.5 * S(v4))     # 照印的括號
        du4 = -u4 * (u4 - th) * (u4 - 1) - v4 + 0.45 * S(v1) + 0.45 * S(v2)
        return [-u1 * (u1 - th) * (u1 - 1) - v1 + i1, ep * (u1 - ga * v1), -u2 * (u2 - th) * (u2 - 1) - v2 + i2, ep * (u2 - ga * v2),
                du3, ep * (u3 - ga * v3), du4, ep * (u4 - ga * v4)]
    return rhs


PROG21B_Y0 = (0.01, 0.01, 0.01, 0.01, 0, 0, 0, 0)


def prog21b(fixed=True, method="odeint"):
    def build():
        rhs = circuit(2, W_HALF, HALF_DRIVE) if fixed else _prog21b_rhs_printed()
        t, X = circuit_run(rhs, 4, 2000.0, PROG21B_Y0, method=method)
        return dict(t=t, U=X[:, 0::2], bits=[seg_bits(t, X, k, 500, 4) for k in range(4)])
    return _memo(("p21b", fixed, method), build)


def _sim_cache(name, n_in, W, drive, N, T, seg, bias=None, version=1):
    def build():
        t, X = circuit_run(circuit(n_in, W, drive, bias), N, T)
        return dict(t=t[::2], U=X[::2, 0::2], bits=np.array([seg_bits(t, X, k, seg, int(T // seg)) for k in range(N)]))
    return _cached(name, version, build)


def half_sim():
    return _sim_cache("ch21_half", 2, W_HALF, HALF_DRIVE, 4, 2000.0, 500)


def full_sim():
    return _sim_cache("ch21_full", 3, W_FULL, FULL_DRIVE, 5, 4000.0, 500)


def mult_sim():
    return _sim_cache("ch21_mult", 4, W_MULT, MULT_DRIVE, 12, 8000.0, 500)


def count7_sim():
    return _sim_cache("ch21_count7", 7, W_COUNT7, COUNT7_DRIVE, 10, 4000.0, 500, bias=B_COUNT7)


TRANS_C = (0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.9, 1.0)


def transmission():
    def build():
        smin, smean, amp = [], [], []
        for C in TRANS_C:
            t, X = fhn_run(C, 1500.0)
            s = t > 1000
            sv = s_couple(X[s, 1])
            smin.append(sv.min()); smean.append(sv.mean()); amp.append(X[s, 0].max() - X[s, 0].min())
        return dict(C=np.array(TRANS_C), smin=np.array(smin), smean=np.array(smean), amp=np.array(amp))
    return _cached("ch21_trans", 1, build)


# ---------------------------------------------------------------- 門的邏輯（精確）
def gate(total, T):
    total, T = Fr(total), Fr(T)
    return None if total == T else int(total > T)


def t_window(on, off):
    """要開的總輸入都 > T、要關的都 < T：T ∈ (max off, min on)。"""
    return max(map(Fr, off)), min(map(Fr, on))


def _q(x):
    return Fr(str(x))


def half_window(w1=0.8, w2=0.45, x1=1.5):
    w1, w2, x1 = _q(w1), _q(w2), _q(x1)
    on, off = [], []
    for I in product((0, 1), repeat=2):
        k = sum(I)
        c, s = int(k == 2), k % 2
        (on if c else off).append(k * w2)
        (on if s else off).append(k * w1 - c * x1)
    return t_window(on, off)


def full_window(w1=0.8, w2=0.45, x1=1.5):
    w1, w2, x1 = _q(w1), _q(w2), _q(x1)
    on, off = [], []
    for I in product((0, 1), repeat=3):
        k = sum(I)
        c, s = int(k >= 2), k % 2
        (on if c else off).append(k * w2)
        (on if s else off).append(k * w1 - c * x1)
    return t_window(on, off)


def half_table(T, w1=0.8, w2=0.45, x1=1.5):
    out = []
    for I in product((0, 1), repeat=2):
        k = sum(I)
        o2 = gate(k * _q(w2), _q(T))
        o1 = gate(k * _q(w1) - o2 * _q(x1), _q(T))
        out.append((I, o1, o2))
    return out


def full_table(T, w1=0.8, w2=0.45, x1=1.5):
    out = []
    for I in product((0, 1), repeat=3):
        k = sum(I)
        o2 = gate(k * _q(w2), _q(T))
        o1 = gate(k * _q(w1) - o2 * _q(x1), _q(T))
        out.append((I, o1, o2))
    return out


def half_ineq_ok(w1, T, x1):
    """(21.9) 第三列 ΣIw1 − Ô2x1 < T（ΣI = 2、Ô2 = 1）是否成立；正確的條件 x1 > 2w1 − T。"""
    return 2 * _q(w1) - _q(x1) < _q(T)


def book_suppress(w1, T, x1):
    """書上 p. 566 的條件 Ô2x1 > T/2 + w1（Ô2 = 1）。"""
    return _q(x1) > _q(T) / 2 + _q(w1)


OFF_MAX, ON_MIN = Fr(9, 20), Fr(4, 5)     # 書上的權重給出的兩個水準 0.45、0.8：關的總輸入 ≤ 0.45、開的 ≥ 0.8（本模組的設計窗）


def count7_logic(w=None, b=None, x=None):
    c = COUNT7_W
    w = _q(c["w"] if w is None else w)
    b = [_q(v) for v in (c["b"] if b is None else b)]
    x21, x31, x32 = [_q(v) for v in ((c["x21"], c["x31"], c["x32"]) if x is None else x)]
    rows = []
    for k in range(8):
        t3 = k * w + b[2]
        o3 = int(t3 >= ON_MIN)
        assert t3 >= ON_MIN or t3 <= OFF_MAX
        t2 = k * w + b[1] - o3 * x32
        o2 = int(t2 >= ON_MIN)
        assert t2 >= ON_MIN or t2 <= OFF_MAX
        t1 = k * w + b[0] - o2 * x21 - o3 * x31
        o1 = int(t1 >= ON_MIN)
        assert t1 >= ON_MIN or t1 <= OFF_MAX
        rows.append((o1, o2, o3, (t1, t2, t3)))
    return rows


def count7_nobias_infeasible():
    """沒有偏差時 O3（7 個輸入裡 ≥ 4 個才開）：3w ≤ 0.45 且 4w ≥ 0.8 ⇒ w ≤ 0.15 且 w ≥ 0.2，矛盾（證明）。"""
    return OFF_MAX / 3 < ON_MIN / 4


BOOK_MULT = ("0000", "0000", "0000", "0000", "0000", "0010", "0100", "0110", "0000", "0100", "1000", "1100", "0000", "0110", "1100", "1001")   # 圖 23.3(a)：O1 O5 O7 O8


def mult_table():
    rows = []
    for a in range(16):
        I = [(a >> (3 - i)) & 1 for i in range(4)]
        A, B = I[0] + 2 * I[1], I[2] + 2 * I[3]
        P = A * B
        rows.append((tuple(I), "".join(str((P >> k) & 1) for k in range(4)), A, B, P))
    return rows


def mult_logic():
    """圖 21.16 的閾值電路（W_MULT 的權重，T 取 (0.45, 0.8) 裡的 0.6）逐列精確求值 -> 16 個 "O1O5O7O8"。"""
    T = Fr(3, 5)
    out = []
    for a in range(16):
        I = [(a >> (3 - i)) & 1 for i in range(4)]
        A = lambda x, y: gate(_q(0.45) * (x + y), T)
        o1, o2, o3, o4 = A(I[0], I[2]), A(I[0], I[3]), A(I[1], I[2]), A(I[1], I[3])
        o6 = A(o2, o3)
        o5 = gate(_q(0.8) * (o2 + o3) - _q(1.5) * o6, T)
        o8 = A(o4, o6)
        o7 = gate(_q(0.8) * (o4 + o6) - _q(1.5) * o8, T)
        out.append(f"{o1}{o5}{o7}{o8}")
    return out


# ---------------------------------------------------------------- SR 正反器（圖 21.8；習題 21.7、21.8；非書上的參數）
FLIP = dict(IC=1.0, w1=1.0, x1=1.0)
FLIP_Y0 = (0, 0, 0, 0, 0, 0, 0.4, 1.0)          # O2 開著（u2 = 0.4、v2 = 1）、O1 關著


def _flip_W(w1, x1):
    return _W(4, [(0, 2, w1), (1, 3, w1), (2, 3, -x1), (3, 2, -x1)])     # I1 → O1、I2 → O2、O1 ⊣ O2、O2 ⊣ O1


def flip_states(IC=1.0, w1=1.0, x1=1.0):
    """邏輯層：自洽的 (Ô1, Ô2)（總輸入 IC − x1·對方 ≥ 0.8 ⇔ 開、≤ 0.45 ⇔ 關）。"""
    out = []
    for o1, o2 in product((0, 1), repeat=2):
        t1, t2 = _q(IC) - o2 * _q(x1), _q(IC) - o1 * _q(x1)
        if all(tt >= ON_MIN or tt <= OFF_MAX for tt in (t1, t2)) and (int(t1 >= ON_MIN), int(t2 >= ON_MIN)) == (o1, o2):
            out.append((o1, o2))
    return out


def _flip_drive(p1, p2):
    return lambda t: np.array([1.0 * (p1[0] < t < p1[1]), 1.0 * (p2[0] < t < p2[1])])


FLIP_WIN = ((300, 900), (1300, 1900), (2300, 2900))


def _amp_win(t, U, k, a, b):
    s = (t > a) & (t < b)
    return float(U[s, k].max() - U[s, k].min())


def flip_run(IC=1.0, w1=1.0, x1=1.0, p1=(950, 1000), p2=(1950, 2000), T=3000.0, method="odeint"):
    def build():
        rhs = circuit(2, _flip_W(w1, x1), _flip_drive(p1, p2), [0, 0, IC, IC])
        t, X = circuit_run(rhs, 4, T, FLIP_Y0, method=method)
        U = X[:, 0::2]
        bits = [[int(_amp_win(t, U, k, a, b) > AMP_ON) for a, b in FLIP_WIN] for k in (2, 3)]
        return dict(t=t, U=U, bits=bits)
    return _memo(("flip", IC, w1, x1, p1, p2, T, method), build)


def flip_min_pulse():
    """置位脈衝（950 起）最短要多長才切換（二分搜尋，數值）；輸入振子在 C = 1 的週期 ≈ 22.9。"""
    def ok(L):
        r = flip_run(p1=(950, 950 + L), p2=(1950, 1950 + L))
        return r["bits"] == [[0, 1, 0], [1, 0, 1]]
    return float(_cached("ch21_flip_pulse", 1, lambda: dict(L=brentq(lambda L: ok(L) - 0.5, 2.0, 30.0, xtol=1e-3)))["L"])


FLIP_SIGMAS = (0.02, 0.05, 0.1, 0.2, 0.3)


def _flip_em(sigma, seeds, dt=0.05, T=3000.0, IC=1.0, w1=1.0, x1=1.0, p1=(950, 1000), p2=(1950, 2000)):
    """Euler–Maruyama（每個 u 加 σ dW），seeds 條同時算；回傳每條在三個窗的 (O1, O2) 位元（窗裡 v 的平均 > 0.5）。"""
    rng = np.random.default_rng(21)
    X = np.tile(np.array(FLIP_Y0, float), (seeds, 1))
    n = int(T / dt)
    acc = np.zeros((seeds, 3, 2))
    cnt = np.zeros(3)
    for k in range(n):
        t = k * dt
        F = _vec_rhs(X, t, IC, w1, x1, p1, p2)
        X = X + dt * F
        X[:, 0::2] += sigma * math.sqrt(dt) * rng.standard_normal((seeds, 4))
        for w, (a, b) in enumerate(FLIP_WIN):
            if a < t < b:
                acc[:, w, :] += X[:, [5, 7]]
                cnt[w] += 1
    return (acc / cnt[None, :, None] > 0.5).astype(int)      # (seeds, 3, 2)：窗裡慢變數 v 的平均 > 0.5 ⇔ 開（雜訊下峰對峰值不能用）


def _vec_rhs(X, t, IC, w1, x1, p1, p2):
    u, v = X[:, 0::2], X[:, 1::2]
    S = s_couple(v)
    d = _flip_drive(p1, p2)(t)
    I = np.zeros_like(u)
    I[:, 0], I[:, 1] = d[0], d[1]
    I[:, 2] = IC + w1 * S[:, 0] - x1 * S[:, 3]
    I[:, 3] = IC + w1 * S[:, 1] - x1 * S[:, 2]
    out = np.empty_like(X)
    out[:, 0::2] = fhn_f(u) - v + I
    out[:, 1::2] = FHN_EP * (u - FHN_GA * v)
    return out


def flip_noise(seeds=20):
    def build():
        ok = []
        for s in FLIP_SIGMAS:
            B = _flip_em(s, seeds)
            want = np.array([[0, 1], [1, 0], [0, 1]])
            ok.append(np.mean(np.all(B == want, axis=(1, 2))))
        return dict(sigma=np.array(FLIP_SIGMAS), ok=np.array(ok), seeds=seeds)
    return _cached("ch21_flip_noise", 2, build)


def _half_ok(s):
    t, X = circuit_run(circuit(2, s * W_HALF, HALF_DRIVE), 4, 2000.0, PROG21B_Y0)
    return [seg_bits(t, X, k, 500, 4) for k in (2, 3)] == [[0, 1, 1, 0], [0, 0, 0, 1]]


def degrade():
    """半加器的權重全部乘 s：模擬上真值表還對的 s 區間（二分，數值）；logic_lo/hi 是只用振盪閾值 C_H1 的預測（0.8s > C_H1、0.45s < C_H1）。"""
    def build():
        assert _half_ok(1.0)
        lo = brentq(lambda s: _half_ok(s) - 0.5, 0.3, 1.0, xtol=1e-3)
        hi = brentq(lambda s: _half_ok(s) - 0.5, 1.0, 2.0, xtol=1e-3)
        CH = fhn_hopf()[0]
        return dict(lo=lo, hi=hi, logic_lo=CH / 0.8, logic_hi=CH / 0.45)
    return {k: float(v) for k, v in _cached("ch21_degrade", 1, build).items()}


# ====================================================================== Josephson 結（(21.12)、(21.13)）與憶阻器（(21.14)、(21.15)）
def jj_rhs(k, b):
    return lambda t, x: [x[1], k - b * x[1] - math.sin(x[0])]


def jj_field(k, b):
    return lambda p: np.array(jj_rhs(k, b)(0.0, p))


def jj_eq(k, b=1.2):
    """平衡點 (φ, 0)：sin φ = κ。J = [[0, 1], [−cos φ, −β]]，det = cos φ：φ = arcsin κ 穩定（det > 0）、π − arcsin κ 鞍點；κ = 1 兩個合併（鞍結）。"""
    if k > 1:
        return []
    a = math.asin(k)
    out = []
    for p in sorted({a, math.pi - a}):
        J = np.array([[0.0, 1.0], [-math.cos(p), -b]])
        out.append(dict(phi=p, eig=np.linalg.eigvals(J), det=float(np.linalg.det(J))))
    return out


def jj_H(phi, Om):
    return 0.5 * np.asarray(Om) ** 2 - np.cos(phi)


def prog21c(kappa=1.4, b=1.2):
    def build():
        time_ = np.arange(0, 100, 0.1)
        xs = odeint(lambda x, t: [x[1], kappa - b * x[1] - np.sin(x[0])], [0.1, 0.1], time_)
        return dict(t=time_, s=np.sin(xs[:, 0]), Om=xs[:, 1], phi=xs[:, 0])
    return _memo(("p21c", kappa, b), build)


def jj_omega_range(k, b=1.2, T=300.0):
    s = solve_ivp(jj_rhs(k, b), (0, T), [0.1, 0.1], rtol=1e-10, atol=1e-12, dense_output=True)
    tt = np.linspace(T / 2, T, 20001)
    Om = s.sol(tt)[1]
    return float(Om.min()), float(Om.max())


def jj_period(k, b=1.2):
    """跑動態的週期：φ 每增加 2π 的時間（從後段量）。"""
    ev = lambda t, x: math.sin((x[0] - 0.5 * math.pi) / 2)          # 零點 φ = π/2 + 2nπ：每轉一圈一次
    s = solve_ivp(jj_rhs(k, b), (0, 500.0), [0.0, 0.0], rtol=1e-10, atol=1e-12, events=ev)
    te = s.t_events[0]
    return float(te[-1] - te[-2])


def _goes_over(k, b, off=1e-6, tmax=3000.0):
    ps = math.pi - math.asin(k)
    lam = (-b + math.sqrt(b * b + 4 * math.sqrt(1 - k * k))) / 2
    v = np.array([1.0, lam]) / math.hypot(1.0, lam)
    ev1 = lambda t, x: x[0] - (ps + 2 * math.pi)
    ev1.terminal = True
    ev2 = lambda t, x: x[1]
    ev2.terminal, ev2.direction = True, -1
    s = solve_ivp(jj_rhs(k, b), (0, tmax), np.array([ps, 0.0]) + off * v, events=(ev1, ev2), rtol=1e-10, atol=1e-12)
    return len(s.t_events[0]) > 0


def jj_retrap(b):
    """往下掃時跑動態消失的 κ_r（鞍點不穩定流形往右那一支：翻過下一個鞍點 ⇔ 跑動態存在）。"""
    if not _goes_over(1 - 1e-4, b, off=1e-4):
        return 1.0
    return brentq(lambda k: 1.0 if _goes_over(k, b) else -1.0, 1e-3, 1 - 1e-4, xtol=1e-9)


def jj_beta_star(delta=0.01):
    """κ = 1 時：從鞍結點 (π/2 + δ, 0) 往右的軌道回到 π/2 + 2π + δ ⇔ 跑動態還在（β < β*）。"""
    def over(b):
        ev = lambda t, x: x[0] - (2.5 * math.pi + delta)
        ev.terminal = True
        ev2 = lambda t, x: x[1]
        ev2.terminal, ev2.direction = True, -1
        s = solve_ivp(jj_rhs(1.0, b), (0, 5000.0), [0.5 * math.pi + delta, 0.0], events=(ev, ev2), rtol=1e-10, atol=1e-12)
        return len(s.t_events[0]) > 0
    return float(_cached(f"ch21_bstar_{int(round(delta * 1e4))}", 1, lambda: dict(b=brentq(lambda b: over(b) - 0.5, 1.0, 1.4, xtol=1e-6)))["b"])


def jj_beta_for(kc=0.6965):
    """哪個 β 的回捕電流 κ_r(β) = kc（書上的 κ_c ≈ 0.6965 → β ≈ 0.600；推論圖 21.10 的 β_J）。"""
    return float(_cached(f"ch21_bkc_{int(round(kc * 1e4))}", 1, lambda: dict(b=brentq(lambda b: jj_retrap(b) - kc, 0.5, 0.7, xtol=1e-6)))["b"])


def jj_sweep(b=0.6, dk=0.01, tau=150.0):
    def build():
        ks = np.round(np.arange(0.0, 2.0 + 1e-9, dk), 10)
        x = np.array([0.0, 0.0])
        res = {}
        for name, seq in (("u", ks), ("d", ks[::-1])):
            eb, ea, rot = [], [], []
            for k in seq:
                s = solve_ivp(jj_rhs(k, b), (0, tau), x, rtol=1e-8, atol=1e-10, dense_output=True)
                tt = np.linspace(tau / 2, tau, 3001)
                P = s.sol(tt)
                rot.append((P[0][-1] - P[0][0]) / (2 * math.pi))           # 後半段轉了幾圈
                running = rot[-1] >= 1.0
                eb.append(b * (P[1].max() + P[1].min()) / 2 if running else 0.0)   # 書上的 ⟨η⟩ = β (max Ω + min Ω)/2（靜止時 0）
                ea.append(b * (P[0][-1] - P[0][0]) / (tau / 2))            # 時間平均 β⟨Ω⟩_t
                x = s.y[:, -1].copy()
                x[0] = math.fmod(x[0], 2 * math.pi)
            res["k" + name], res["e" + name], res["e" + name + "_avg"], res["r" + name] = seq, np.array(eb), np.array(ea), np.array(rot)
        return res
    return _cached(f"ch21_jj_sweep_{int(round(b * 100))}", 1, build)


def jump_k(ks, rots, up=True):
    """往上掃：第一個在後半段轉滿一圈的 κ；往下掃：第一個轉不滿一圈的 κ。"""
    for k, r in zip(ks, rots):
        if (r >= 1.0) if up else (r < 1.0):
            return float(k)
    return None


def mem_loop(w0=0.5, T=20.0, t_end=40.0, eta=1.0, Roff=70.0, Ron=1.0, p=10.0, dt=0.01):
    """Program 21e 照抄（odeint、rtol 1e-12）。"""
    def build():
        t = np.arange(0.0, t_end, dt)
        f = lambda w, t: (eta * (1 - (2 * w - 1) ** (2 * p)) * np.sin(2 * np.pi * t / T)) / (Roff - (Roff - Ron) * w)
        w = odeint(f, [w0], t, rtol=1e-12)[:, 0]
        v = np.sin(2 * np.pi * t / T)
        return dict(t=t, v=v, i=v / (Roff - (Roff - Ron) * w), w=w)
    return _memo(("mem", w0, T, t_end), build)


# ====================================================================== 畫面數字
def _card_hh():
    P = prog21a()
    sp = P["spikes"]
    thr = hh_thresholds()
    fI = hh_fI()
    return dict(prog=P, n10=int(np.sum((sp > 100) & (sp <= 200))), n25=int(np.sum(sp > 300)), rest=float(hh_rest()[0]), rest_X=hh_rest(),
                traces={I: hh_trace(I) for I in (2.0, 2.5, 8.0)},
                thr=thr, fI=fI, f8=float(fI["f"][list(HH_FI_I).index(8.0)]), f20=float(fI["f"][list(HH_FI_I).index(20.0)]),
                book=dict(thr=6.3, f8=62.5, f20=80.0), period20=1000.0 / float(fI["f"][list(HH_FI_I).index(20.0)]))


def _card_fhn():
    CH1, CH2, uH1, uH2 = fhn_hopf()
    u05, v05 = fhn_eq(0.5)
    e05 = np.linalg.eigvals(fhn_jac(u05))
    u1, v1 = fhn_eq(1.0)
    e1 = np.linalg.eigvals(fhn_jac(u1))
    ta, Xa = fhn_run(0.45, 600.0, u0=(0.6, 0.0), n=6001)
    tb, Xb = fhn_run(1.0, 600.0, u0=(0.3, 1.0), n=6001)
    ex = {k: ex2_cycle(c) for k, c in (("book", EX2_BOOK), ("plus", 0.0035))}
    return dict(CH=(CH1, CH2), uH=(uH1, uH2), eq05=(u05, v05), eig05=e05, eq1=(u1, v1), eig1=e1, amp=fhn_amp_curve(),
                period1=fhn_period(1.0), rest=dict(t=ta, X=Xa), osc=dict(t=tb, X=Xb), ex2=ex,
                ex2_origin=dict(book=_ex2_g(0.0) + EX2_BOOK, plus=_ex2_g(0.0) + 0.0035, exact=-_ex2_g(0.0)),
                hopf_period=2 * math.pi / math.sqrt(np.linalg.det(fhn_jac(uH1))))


def _card_half():
    pr, fx = prog21b(False), prog21b(True)
    win = half_window()
    return dict(W=W_HALF, printed_u3max=float(np.abs(pr["U"][:, 2]).max()), printed_bits=pr["bits"], sim=fx, bits=fx["bits"],
                window=(float(win[0]), float(win[1])), CH=fhn_hopf()[0], trans=transmission(),
                and_w=(0.5, 1.0), counter=dict(T=0.5, w1=0.8, x1=1.08, correct=float(2 * 0.8 - 0.5), book=float(0.5 / 2 + 0.8)),
                s_mid=float(s_book(0.6)), S_prog=dict(m=-100, c=60), S_book=dict(m=100, c=0.6))


def _card_full():
    F, M, K = full_sim(), mult_sim(), count7_sim()
    win = full_window()
    return dict(full=F, full_bits=F["bits"][3:5].tolist(), window=(float(win[0]), float(win[1])), W=W_FULL,
                mult=M, mult_bits=M["bits"][[4, 8, 10, 11]].tolist(), mult_table=mult_table(), book_mult=BOOK_MULT,
                count7=K, count7_bits=K["bits"][7:10].tolist(), count7_W=COUNT7_W, count7_rows=count7_logic(), seq=FULL_SEQ)


def _card_flip():
    r = flip_run()
    return dict(sim=r, bits=r["bits"], params=FLIP, states=flip_states(), min_pulse=flip_min_pulse(), period_in=fhn_period(1.0),
                noise=flip_noise(), degrade=degrade(), fail_x2=flip_run(x1=2.0)["bits"], fail_w03=flip_run(w1=0.3)["bits"])


def _card_jj():
    sw6, sw12 = jj_sweep(0.6), jj_sweep(1.2)
    return dict(prog=prog21c(), om14=jj_omega_range(1.4), om2=jj_omega_range(2.0), eq05=jj_eq(0.5),
                periods={k: jj_period(k) for k in (1.01, 1.1, 1.4, 2.0)}, kr06=jj_retrap(0.6), bstar=jj_beta_star(),
                sweep06=sw6, sweep12=sw12, up06=jump_k(sw6["ku"], sw6["ru"]), dn06=jump_k(sw6["kd"], sw6["rd"], up=False),
                up12=jump_k(sw12["ku"], sw12["ru"]), dn12=jump_k(sw12["kd"], sw12["rd"], up=False),
                mem=dict(a=mem_loop(0.5), b=mem_loop(0.6)), book_kc=0.6965, beta_kc=jj_beta_for(0.6965),
                eta_jump=dict(up=float(sw6["eu"][list(np.round(sw6["ku"], 2)).index(1.01)]), down=float(sw6["ed"][list(np.round(sw6["kd"], 2)).index(0.7)])))


_PARTS = {"hh": _card_hh, "fhn": _card_fhn, "half": _card_half, "full": _card_full, "flip": _card_flip, "jj": _card_jj}


def card_values(part=None):
    parts = list(_PARTS) if part is None else [part]
    for p in parts:
        if p not in _CARD:
            _CARD[p] = _PARTS[p]()
    return {p: _CARD[p] for p in parts}


def card21(part):
    return card_values(part)[part]


# ====================================================================== 驗證
def _near(a, b, tol):
    return abs(a - b) <= tol


def _sage():
    if not SAGE_JSON.exists():
        return None
    return json.loads(SAGE_JSON.read_text(encoding="utf-8"))


def check21():
    t0 = time.time()
    # ---------------------------------------------------------------- HH
    H = card21("hh")
    assert H["n10"] == 7 and H["n25"] == 10                                                     # 圖 21.3：7 個、10 個
    sp2 = hh_spikes(hh_input, T=400.0, dt=0.1, method="lsoda")                                 # 第二法：LSODA、緊的容差
    assert np.sum((sp2 > 100) & (sp2 <= 200)) == 7 and np.sum(sp2 > 300) == 10
    assert np.allclose(sp2, H["prog"]["spikes"], atol=0.25)
    assert _near(H["rest"], -65.0, 0.01) and _near(_hh_Iss(H["rest"]), 0.0, 1e-9)             # 靜止態 V ≈ −65（V 是膜電位本身）
    X0 = hh_rest()
    assert np.max(np.abs(np.array(HH_Y0[1:]) - X0[1:])) < 0.005                                 # Program 21a 的起點就是靜止態
    assert np.all(np.linalg.eigvals(hh_jac(X0, 0.0)).real < 0)
    thr = H["thr"]
    assert 2.30 < thr["single"] < 2.40 and 6.2 < thr["repetitive"] < 6.3 and 9.70 < thr["hopf"] < 9.80
    assert np.sum(hh_spikes(thr["repetitive"] - 0.01, T=600.0) > 400) == 0 and np.sum(hh_spikes(thr["repetitive"] + 0.01, T=600.0) > 400) > 0
    assert _near(H["f8"], 62.5, 0.1) and 86.0 < H["f20"] < 87.0                                 # 解答：62.5（對）、80（對不上）
    assert _near(hh_freq(8.0, "lsoda"), H["f8"], 0.05) and _near(hh_freq(20.0, "lsoda"), H["f20"], 0.05)
    assert np.all(np.diff(H["fI"]["f"]) > 0) and H["fI"]["f"][0] > 50.0                         # 頻率隨電流變大；一開始就 > 50 Hz
    # ---------------------------------------------------------------- FHN
    Fh = card21("fhn")
    CH1, CH2 = Fh["CH"]
    assert _near(CH1, 0.5420729687, 1e-9) and _near(CH2, 6.6674085128, 1e-9)
    uu = np.linspace(-3, 3, 6001)
    assert np.all(1 / FHN_GA - fhn_fp(uu) > 0)                                                  # C(u) = u/γ − f(u) 遞增 ⇒ 平衡點唯一
    assert (2.0 * (1 + FHN_TH)) ** 2 - 4 * 3 * (FHN_TH + 1 / FHN_GA) < 0
    assert np.all(Fh["eig05"].real < 0) and np.all(Fh["eig1"].real > 0)                         # C = 0.5 穩定、C = 1 不穩定
    assert _near(Fh["eq1"][0], 0.1, 1e-12) and _near(Fh["eq1"][1], 1.0, 1e-11)                  # C = 1：(0.1, 1) 精確（f(0.1) = 0）
    A = Fh["amp"]
    a = dict(zip(np.round(A["C"], 3), A["amp"]))
    assert a[0.45] < 1e-6 and a[0.5] < 0.01 and a[0.6] > 0.2 and a[1.0] > 0.7
    assert np.allclose(A["amp"], A["amp_far"], atol=0.01)                                       # 兩個起點同一個結果（沒有雙穩定，數值）
    assert _near(fhn_amp(0.5, T=6000.0), 0.0, 1e-3)
    assert _near(Fh["period1"], 22.9, 0.1)
    e = Fh["ex2_origin"]
    assert _near(e["book"], -0.00701, 1e-12) and _near(e["plus"], -0.00001, 1e-12) and _near(e["exact"], 0.00351, 1e-12)
    eb, ep = Fh["ex2"]["book"], Fh["ex2"]["plus"]
    assert _near(eb["eq"][0], -0.01991, 1e-4) and abs(ep["eq"][0]) < 1e-4
    assert _near(ep["period"], 128.1, 0.3) and _near(eb["period"], 143.4, 0.3)
    assert _near(ep["xr"][1], 0.842, 0.002) and _near(ep["xr"][0], -0.341, 0.002) and ep["yr"][1] < 0.15
    # ---------------------------------------------------------------- 半加器
    Hf = card21("half")
    assert Hf["printed_u3max"] == 0.0 and Hf["printed_bits"][2] == [0, 0, 0, 0]                 # 照印的 Program 21b：O1 永遠 0
    assert Hf["bits"] == [[0, 1, 0, 1], [0, 0, 1, 1], [0, 1, 1, 0], [0, 0, 0, 1]]
    assert prog21b(True, "lsoda")["bits"] == Hf["bits"] and half_sim()["bits"].tolist() == Hf["bits"]
    assert half_window() == (Fr(9, 20), Fr(4, 5)) and full_window() == (Fr(9, 20), Fr(4, 5))
    assert Hf["window"][0] < CH1 < Hf["window"][1]                                              # FHN 的振盪閾值落在窗裡
    for T in (Fr(1, 2), Fr(3, 5), Fr(7, 10)):
        assert [(o1, o2) for _, o1, o2 in half_table(T)] == [(0, 0), (1, 0), (1, 0), (0, 1)]
        assert [(o1, o2) for I, o1, o2 in full_table(T)] == [(sum(I) % 2, int(sum(I) >= 2)) for I in product((0, 1), repeat=3)]
    assert half_table(Fr(2, 5))[1][2] == 1 and half_table(Fr(17, 20))[1][1] == 0                  # 窗外：T = 0.4 進位亂開、T = 0.85 和不開
    c = Hf["counter"]
    assert book_suppress(0.8, 0.5, 1.08) and not half_ineq_ok(0.8, 0.5, 1.08)                   # 反例：書上的條件成立，O1 卻沒被壓住（2·0.8 − 1.08 = 0.52 > 0.5）
    assert half_ineq_ok(0.8, 0.6, 1.05) and not book_suppress(0.8, 0.6, 1.05)                   # 另一邊：壓得住，書上的條件卻說不行 ⇒ 不等價
    assert _near(c["correct"], 1.1, 1e-12) and _near(c["book"], 1.05, 1e-12)
    assert _near(Hf["s_mid"], 0.5, 1e-12) and np.allclose(s_couple(np.linspace(-1, 2, 31)), s_book(np.linspace(-1, 2, 31)), atol=1e-12)
    tr = Hf["trans"]
    td = dict(zip(np.round(tr["C"], 2), tr["smean"]))
    assert td[0.45] < 1e-6 and td[0.8] > 0.999 and dict(zip(np.round(tr["C"], 2), tr["smin"]))[0.8] > 0.999
    # ---------------------------------------------------------------- 全加器、乘法器、7 輸入計數器
    Fu = card21("full")
    assert Fu["full_bits"] == [[0, 1, 1, 1, 0, 0, 0, 1], [0, 0, 0, 0, 1, 1, 1, 1]]
    t_, X_ = circuit_run(circuit(3, W_FULL, FULL_DRIVE), 5, 4000.0, method="lsoda")
    assert [seg_bits(t_, X_, k, 500, 8) for k in (3, 4)] == Fu["full_bits"]
    assert [r[1] for r in mult_table()] == list(BOOK_MULT) == mult_logic()                       # 圖 23.3(a)：A·B 的二進位（O1 = p0 … O8 = p3）
    assert mult_table()[15][4] == 9 and BOOK_MULT[15] == "1001"
    assert ["".join(str(Fu["mult_bits"][j][a]) for j in range(4)) for a in range(16)] == list(BOOK_MULT)
    assert Fu["count7_bits"] == [[k & 1 for k in range(8)], [(k >> 1) & 1 for k in range(8)], [(k >> 2) & 1 for k in range(8)]]
    assert [r[:3] for r in Fu["count7_rows"]] == [(k & 1, (k >> 1) & 1, (k >> 2) & 1) for k in range(8)]
    assert count7_nobias_infeasible()
    w3 = Fr(2, 7)                                                                              # 沒有窗的純閾值邏輯：T/4 < w3 < T/3 可行（T = 1）
    assert all(gate(k * w3, 1) == int(k >= 4) for k in range(8))
    # ---------------------------------------------------------------- 正反器
    Fl = card21("flip")
    assert Fl["bits"] == [[0, 1, 0], [1, 0, 1]] and flip_run(method="lsoda")["bits"] == Fl["bits"]
    assert Fl["states"] == [(0, 1), (1, 0)]
    assert Fl["fail_x2"] == [[0, 0, 0], [1, 1, 1]] and Fl["fail_w03"] == [[0, 0, 0], [1, 1, 1]]
    assert 5.0 < Fl["min_pulse"] < 10.0 and Fl["min_pulse"] < Fl["period_in"]
    nz = dict(zip(np.round(Fl["noise"]["sigma"], 3), Fl["noise"]["ok"]))
    assert nz[0.05] == 1.0 and nz[0.2] == 1.0 and nz[0.3] >= 0.9                                 # 雜訊（數值：每個 σ 20 條）
    assert np.all(_flip_em(0.0, 1) == np.array([[0, 1], [1, 0], [0, 1]]))                       # σ = 0 的 Euler（dt = 0.05）＝ odeint 的結果
    dg = Fl["degrade"]
    assert 0.6 < dg["lo"] < 0.9 and 1.0 < dg["hi"] < 1.3 and _near(dg["logic_lo"], CH1 / 0.8, 1e-12)
    # ---------------------------------------------------------------- Josephson 結、憶阻器
    J = card21("jj")
    assert _near(J["om14"][0], 0.479, 0.002) and _near(J["om14"][1], 1.717, 0.002)              # 圖 21.9：κ = 1.4
    assert J["om2"][0] > 1.1 and J["om2"][1] > 2.1
    P = J["prog"]
    assert _near(P["Om"][P["t"] > 60].min(), J["om14"][0], 0.01) and _near(P["Om"].max(), J["om14"][1], 0.01)
    eq = J["eq05"]
    assert eq[0]["det"] > 0 and np.all(eq[0]["eig"].real < 0) and eq[1]["det"] < 0               # κ = 0.5：穩定點＋鞍點
    assert jj_eq(1.2) == [] and _near(jj_eq(1.0)[0]["phi"], math.pi / 2, 1e-12) and len(jj_eq(1.0)) == 1
    per = J["periods"]
    assert per[1.01] > per[1.1] > per[1.4] > per[2.0] and per[1.01] > 30
    assert _near(J["kr06"], 0.69628, 2e-4) and _near(J["kr06"], J["book_kc"], 5e-4)
    assert 0.6 < J["dn06"] <= 0.70 and _near(J["up06"], 1.01, 1e-9)                             # 掃描：往上在 κ = 1 跳、往下在 0.70 跳回
    assert _near(J["up12"], 1.01, 1e-9) and J["dn12"] >= 0.99                                  # β = 1.2：沒有遲滯
    assert 1.15 < J["bstar"] < 1.2 and 1.15 < jj_beta_star(0.005) < 1.2 and abs(jj_beta_star(0.005) - J["bstar"]) < 0.01
    assert jj_retrap(1.2) == 1.0 and _near(J["beta_kc"], 0.6002, 2e-4) and _near(jj_retrap(J["beta_kc"]), 0.6965, 1e-5)
    assert _near(J["eta_jump"]["up"], 0.98, 0.01) and _near(J["eta_jump"]["down"], 0.573, 0.01)      # 圖 21.10：跳到 ⟨η⟩ ≈ 1、從 ≈ 0.57（圖上的 2Δ/e）跳回
    tr_ = H["traces"]
    assert len(tr_[2.0]["spikes"]) == 0 and len(tr_[2.5]["spikes"]) == 1 and len(tr_[8.0]["spikes"]) >= 8
    sw = J["sweep06"]
    hiK = sw["ku"] > 1.5
    assert np.all(np.abs(sw["eu_avg"][hiK] - sw["ku"][hiK]) < 0.12)                              # κ 大時 ⟨η⟩ ≈ κ（近似）
    s_ = solve_ivp(jj_rhs(1.4, 0.6), (0, 400), [0, 2.4], rtol=1e-10, atol=1e-12, dense_output=True)
    tt = np.linspace(200, 400, 40001)
    Pq = s_.sol(tt)
    assert _near(0.6 * (Pq[0][-1] - Pq[0][0]) / 200, 1.4 - np.trapz(np.sin(Pq[0]), tt) / 200, 2e-3)   # β⟨Ω⟩ = κ − ⟨sin φ⟩
    m5, m6 = J["mem"]["a"], J["mem"]["b"]
    try:
        from . import ds_ode as D2
    except ImportError:
        import ds_ode as D2  # type: ignore
    M2 = D2.memristor(20.0)
    assert np.allclose(np.interp(M2["t"], m5["t"], m5["i"]), M2["i"], atol=2e-5)              # 第 2 章的同一個迴圈（不同積分器）
    for m_ in (m5, m6):
        assert np.allclose(m_["i"] * (70.0 - 69.0 * m_["w"]), m_["v"], atol=1e-14)            # i = v/M(w)：v = 0 ⇔ i = 0（夾擠，證明）
    # ---------------------------------------------------------------- Sage 對照（codes\sage_check\ds_oscill_sage.json）
    sj = _sage()
    assert sj is not None, "缺 sage_check/ds_oscill_sage.json（Sage 對照）"
    assert _near(float(sj["fhn_CH1"]), CH1, 1e-12) and _near(float(sj["fhn_CH2"]), CH2, 1e-11)
    assert Fr(sj["fhn_disc"]) < 0 and sj["fhn_C05_stable"] and sj["fhn_C1_eq"] == ["1/10", "1"]
    assert sj["ex2_origin"] == {"book": "-701/100000", "plus": "-1/100000", "exact": "351/100000"}
    assert sj["half_window"] == ["9/20", "4/5"] and sj["full_window"] == ["9/20", "4/5"]
    assert sj["half_book_condition_equiv"] is False and sj["count7_nobias_window"] is False and sj["count7_bias_ok"] is True
    assert sj["mult_table"] == list(BOOK_MULT) and sj["mult_anf_ok"] and sj["half_tt"] == ["00", "10", "10", "01"]
    assert sj["full_tt"] == ["".join(map(str, (sum(I) % 2, int(sum(I) >= 2)))) for I in product((0, 1), repeat=3)]
    assert sj["flip_states"] == ["01", "10"]
    assert sj["jj_H_conserved"] and sj["jj_sn_kappa"] == "1" and sj["jj_det"] == "cos(phi)"
    assert _near(float(sj["hh_rest"]), H["rest"], 1e-8) and _near(float(sj["hh_hopf_I"]), thr["hopf"], 1e-5)
    assert _near(float(sj["hh_hopf_V"]), thr["hopf_V"], 1e-5)
    return time.time() - t0


def check():
    t = check21()
    print(f"check21 {t:.1f} 秒")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("ds_oscill 全部驗證通過")
