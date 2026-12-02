# 由 combkit/tools/sync_from_walk017.py 從 walk017 專案的 codes/utils/rnt.py 複製；請改 walk017 那份再同步。
"""
rnt.py —— 延伸篇：Garcia-Millan & Pruessner《Run-and-tumble motion: field theory and entropy production》（arXiv:2012.02900v1）的數學
（純 Python＋numpy／scipy（integrate、sparse、special）／mpmath，不 import manim；用到同資料夾的 walk_var（第 5 章電報方程 tele_var，
＝本篇 k = 0、D = 0 的特例）——在 walk017 是 utils 套件、在 combkit 是 combkit 套件，都用相對 import；直接執行本檔時退回絕對 import）

模型（一維跑-轉粒子＝兩種粒子互換）：ẋ = −kx + σw + η，σ = ±1（右行 φ 紅、左行 ψ 藍），σ 以速率 α/2 換號（每次「轉身」一半機率換方向），
⟨η(t)η(t')⟩ = 2Dδ(t − t')；位能 V = kx²/2；L = √(D/k)；ξ = w/k（D = 0 時粒子到不了 |x| > ξ）。原文的式號照抄（(24b)、(G.3)…）；
原文筆誤與核對數字見 ref/md/rnt_formulas.md（私人，不進 git）。參數一律用關鍵字 w、k、alpha、D（Python 不能叫 lambda，α 叫 alpha）。
k = 0 與 k = α 的極限都用穩定寫法處理（_dexp、_phi1），所以 Fig. 2 的 k = α = 1 也能算。

例子參數
    BASE = dict(w=1, k=1, alpha=2, D=0.2)（主例；L = 0.4472、ξ = 1、w/√(kD) = 2.2361）；FIG3 = 三組 (w, k) ∈ {(2,2), (1,1), (0.5,0.5)}，α = 2、D = 0.01

閉式
    ou_kernel(y, x, tau, k, D)                 OU 的轉移密度（w = α = 0 的精確解；k = 0 退回熱核）
    prop_24b(y, x, tau, **p) / prop_24e(...)   (24b) φ→φ、(24e) φ→ψ 的短時傳播子（對 w 的一階微擾）
    prop_24c(y, x, tau, fixed=False, **p)      (24c) 照印的（熱核×括號）；fixed=True 補上漏掉的 OU 因子 e^{−k(y²−x²)/4D}(1 + (k/2 − k²x²/4D)τ)
    prop_24f(y, x, tau, **p)                   (24f) = 熱核·ατ/2
    prop1_hermite(y, x, tau, printed=False, nmax=80, **p)
                                               用 (B.3)(B.4)＋(B.7) 的 Hermite 級數算 (24b) 的 w 項（printed=True 用照印的 (t'−t') 指數 → 對不上）
    B1..B6：bprop(kind, dt, m, printed=False, **p)  kind ∈ {'B1','B2','B3','B4','B5','B6'}，dt = t − t'；bprop_numeric(kind, dt, m, **p)（時間序積分）
    m0_phi(t, alpha)（(26a)）、m1_phi(t, x0, **p)（(26b)）、m1_phi_stat、m2_phi_stat、m0_phi_stat（(27a–c)）
    mean_x(t, x0, **p)（(C.2)）、mean_x2(t, x0, **p)（(C.3)，穩定寫法）、mean_x2_printed（照印的 (C.3)）、mean_sx(t, x0, **p) = ⟨σx⟩、
    msd(t, x0, **p) = R²(t)、msd_stat(x0, **p)（(C.4)）；x2_stat(**p) = D/k + w²/(k(k+α))
    vel_phi(t, x0, **p)（(D.2)）、vel_phi_stat(**p) = αw/(k+α)（(D.3)）
    two_time_factor(delta, k, alpha, printed=False)   更正：(e^{−αΔ} − e^{−kΔ})/(k − α)；照印：e^{−kΔ}(1 − e^{−(k+α)Δ})/(k + α)
    xx_two_time(t, tp, x0, printed=False, **p) ⟨x(t)x(t')⟩（(F.3)；t > t'）＝ e^{−kΔ}⟨x²(t')⟩ ＋ w·factor·⟨σx⟩(t')
    stat_coeff(n, **p)                         (G.3)(G.7) 的係數 (w/√(kD))ⁿ Π_{j≤n} 1/(j + p_j/k)，p_j = α（j 奇）、0（j 偶）
    p_stat(x, species='all'|'phi'|'psi', printed=False, nmax=None, **p)
                                               (G.3)／(G.7) 的 Hermite 級數（mpmath，He_n 用遞迴，自動決定階數與位數；D = 0.01 要到 n ≈ 500）
                                               printed=True 照印的 (G.7)（少 ½，積分 = 1 而不是 ½）
    p_stat_partial(x, N, species='all', **p)  只加到 n ≤ N 的部分和（numpy；R04 的梯子一階一階長）
    p_stat_d0(x, w, k, alpha)                  (G.4)（D = 0；x ∈ [−ξ, ξ]）；p_phi_d0／p_psi_d0 = P(w ± kx)/(2w)
    sigma_phi(x, w, k, D)（(37)）、sigma_psi = σ_φ(−x)；epr_total(**p) = αw²/(D(k+α))（(38)）；epr_from_moments(**p)（(36)＋(27)）；
    epr_free(w, D) = w²/D；sigma_neg_interval(**p) = (ξ − L, ξ + L)（σ_φ < 0 的區間）
    logratio_34(x, y, w, k, D)（(34)）、logratio_24b(x, y, tau, **p)（從 (24b) 直接算）、logratio_33(x, y, tau, **p)（(24e) 的正反比）
    gen_test(f, x, version, **p)               (35) 的核作用在測試函數上：'exact'（精確短時核的 (∫Wf − f)/τ）、'right'（更正）、'printed'（照印、δ' 對引數微分）、
                                               'printed_dy'（照印、δ' 讀成 ∂_y）、'24c'（從照印的 (24c) 求出的核）；epr_from_24c(**p) = (38) − k
第二法
    moments_ode(t, x0, sigma0=1, **p)          ⟨σ⟩、⟨x⟩、⟨σx⟩、⟨x²⟩ 的線性 ODE（solve_ivp）
    xx_ode(t, tp, x0, **p)                     ⟨x(s)x(t')⟩ 對 s 的 ODE，⟨σ(s)x(t')⟩ = ⟨σx⟩(t')e^{−α(s−t')}
    fp_stationary(n=2000, X=None, **p)         兩種粒子的穩態 Fokker–Planck（有限體積、Scharfetter–Gummel 通量、守恆）→ (x, P_φ, P_ψ)
    epr_fp(**p) → (Σ∫P σ, 擴散＋轉向)          穩態熵產生的兩種數值積分（局部 (37) 形與 Schnakenberg 形）；
    epr_parts(**p) → (Σ∫J²/(DP), (α/2)∫(P_φ−P_ψ)ln(P_φ/P_ψ))   主例 2.8286 + 0.5048 = 3.3333（兩項各自四捨五入；實值 0.50477）
    simulate(N, T, dt, seed, rec_dt, x0, sigma0, epr=False, **p)
                                               模擬：每步精確的 OU 步進（σ 固定時是精確解）＋ Poisson 轉向（步內轉向時刻均勻、拆兩段）；
                                               回傳 dict(t, x[時刻, 粒子], s, S（沿軌跡累加的 log 似然比，中點力）, flips（Σσx_f）)
    trajectory(T=8, dt=0.01, seed=3, **p)      一條軌跡（畫圖用）→ dict(t, x, s, S)；主例 S(8)/8 = 3.087（11 次轉向）；α = 0 同種子 S(8) = 2.4965 = −ΔU/D
    mc(name)（快取）、mc_at(name, t) → (x, σ)、mc_hist(name, t, edges)、mc_epr_rates(name)：MC_SPECS 的六組模擬
        'tele'（k = D = 0，N = 10⁴，T = 10）、'base'（主例，N = 2×10⁴，T = 6，x0 = 0 右行，每 0.1 記一次）、'epr'／'epr0'（主例／α = 0，
        N = 2000，先跑 5 再累加 20）、'd0a'／'d0b'（D = 0、w = k = 1、α = 2／4，T = 8）；全部約 2.6 秒（第一次呼叫時跑）
hermite（機率學家的 He_n，(A.1)）
    he(n, x)（numpy）、hermite_orth(nmax)（Gauss–Hermite 求積，(A.2)）、hermite_eigen_resid(n)（(A.3)，多項式係數）、
    hermite_recur_resid(n)（(A.4)）、mehler_sum(x, y, s, nmax)／mehler_closed(x, y, s)（(A.5)）、u_fun(n, x, L)、u_eigen_resid(n, L)（(7)(8)）
電報方程極限
    msd_tele(t, w, alpha) = walk_var.tele_var(t, v=w, gam=α/2) = 2w²/α·[t − (1 − e^{−αt})/α]

卡上的數字（summary() 的鍵；全部在 check() 裡用第二法 assert；python utils/rnt.py --summary 印出全部）
  R01 tele_msd：k = D = 0、w = 1、α = 2 的 ⟨x²⟩ = 0.0094（t = 0.1；彈道 w²t² = 0.0100）、0.5677（t = 1）、9.5000（t = 10；擴散 2D_eff t = 10，D_eff = w²/α = ½）
      ＝ walk_var.tele_var ＝ 模擬 tele_mc 0.0094、0.5701、9.6459（標準誤 0.126）
  R02 (G.4)：w = k = 1、α = 2 → P = 0.5000（均勻）；α = 4 → ¾(1 − x²)，P(0) = 0.7500；指數 α/2k − 1：w = k = 0.5、1、2 → +1、0、−0.5（鐘、平、U）；
      Fig. G1 的 P(0)：D = 0：0.7500、0.5000、0.3183（= 1/π）；D = 0.01：0.7350、0.5000、0.3191；P(ξ = 1)（D = 0.01）：0.0771、0.2500、0.7343
  R03 L = √(D/k) = 0.4472（主例）；He_0..He_4 = 1、x、x² − 1、x³ − 3x、x⁴ − 6x² + 3；√(2π)n! = 2.5066、2.5066、5.0133、15.0398、60.1591；
      本徵值 −n/L²（衰減率 ρ_n：nk；ν_n：nk + α）；Mehler (x, y, s) = (0.3, −0.5, 0.6)：0.9435（級數 ＝ 閉式）
  R04 頂點 w/L → 級數參數 w/√(kD) = 2.2361；係數 c_n（n = 0..6）1.0000、0.7454、0.8333（= 5/6）、0.3727、0.2083（= 5/24）、0.0665、0.0248；
      P(0) 的部分和 N = 0、2、4、6、8、20：0.8921、0.1487、0.7062、0.3743、0.5357、0.4873 → 0.4873（FP 0.48732）；
      (B.3)(B.4) m = 0、Δ = 1：0.2325、0.3167；D = 0.01（Fig. 3b）只加到 n = 104 發散（~10¹⁸），300 階才收斂（P(0) = 0.5000、P(1) = 0.2500）
  R05 主例穩態 ⟨x_φ⟩ = 0.1667、⟨x²_φ⟩ = 0.2667、⟨x²⟩ = 0.5333、⟨W_φ⟩ = αw/(k+α) = 0.6667；模擬（t = 6）0.1616、0.5289、0.6773；
      Fig. 2（α = 1、k = w）⟨x_φ⟩/⟨x⁰_φ⟩ → w/(k+α) = 0.5000；Fig. C1a（x0 = 0.5、α = 1、D = 0.7）R²(∞) = 1.4500（w = k = 1）、1.2667（w = k = 2）
  R06 主例 Ṡ = αw²/(D(k+α)) = 3.3333 ＝ FP 的 (36) 積分 ＝ 擴散 2.8286 ＋ 轉向 0.5048；(34) 例 (x, y) = (0.3, 0.32)：0.0690；
      Fig. 3/4（α = 2、D = 0.01、ξ = 1）：w = k = 2、1、0.5 → Ṡ = 200.00、66.67、20.00；自由 w²/D = 100.00；σ_φ(0) = 99.00、σ_φ(ξ) = −1.00（= −k），
      σ_φ < 0 的區間 (ξ − L, ξ + L) = (0.9000, 1.1000)
  R07 模擬 2000 條 × 20：中點對數比 3.340 ± 0.017、轉向估計 (2w/D)Σσx_f/T = 3.344（= (αw/D)⟨σx⟩，⟨σx⟩ = 0.3333）；α = 0：0.0004 ± 0.0011；
      單一軌跡 traj（seed 3）S(8)/8 = 3.087（11 次轉向）；α = 0 同種子 S(8) = 2.4965 = −ΔU/D，S/8 = 0.3121（有界，T → ∞ 時 → 0）
  R08 兩時因子（k = 1、α = 2、Δ = 1）更正 0.2325 vs 照印 0.1165；⟨x(6)x(5)⟩（x0 = 0）更正 0.2737（＝ ODE）vs 照印 0.2350，模擬 0.2679 ± 0.0039；
      (B.3)(B.4) m = 1、Δ = 0.7：0.1241／0.1453，照印 (t'−t') 得 0.2500／0.0000；(B.7) 級數 ＝ (24b) 的 w 項 0.4214（照印 1.4594）；
      (24c) 相對誤差（y − x = √τ、x = 0.5）：τ = 10⁻⁴ 照印 1.27e−02（∝ √τ），補 OU 因子 6.32e−07（∝ τ^{3/2}）；
      (35) 作用在 ℓ(y) = (34)：精確 ＝ 更正 ＝ 照印(∂_y 讀法) = 1.4500 = σ_φ(0.3)，照印(對引數微分) = −3.4500；
      若真的從照印的 (24c) 求 Ẇ：2.5000，總熵產生 epr_from_24c = 2.3333（＝ (38) − k）；(G.7) 照印的積分 = 1.0000（應為 ½）

check() 驗證全部（每個數字至少兩種獨立算法；有 codes/sage_check/rnt_sage.json 時再和 Sage 對照）；直接執行本檔會跑 check()（約 5–7 秒，模擬佔大半）。
最慢的呼叫：mc(name) 第一次各 0.3–0.6 秒（之後快取）；p_stat 在 D = 0.01 每點約 0.02 秒；fp_stationary(n=4000) 約 0.1 秒。
"""
import functools
import math

import mpmath as mp
import numpy as np
from numpy.polynomial import hermite_e as HE
from scipy import integrate, sparse
from scipy.sparse.linalg import spsolve

try:                                    # walk017：utils 套件；combkit：combkit 套件
    from . import walk_var as WV
except ImportError:                     # 直接執行本檔
    import walk_var as WV

PI = math.pi
BASE = dict(w=1.0, k=1.0, alpha=2.0, D=0.2)
FIG3 = ((2.0, 2.0), (1.0, 1.0), (0.5, 0.5))      # (w, k)，α = 2、D = 0.01、ξ = 1
FIG3_AD = (2.0, 0.01)


def _p(p):
    q = dict(BASE)
    q.update(p)
    return q["w"], q["k"], q["alpha"], q["D"]


def _f4(x):
    return f"{float(x):.4f}"


def _phi1(a, t):
    """(1 − e^{−at})/a，a → 0 時 → t。"""
    if abs(a * t) < 1e-8:
        return t * (1 - a * t / 2)
    return -math.expm1(-a * t) / a


def _dexp(a, b, t):
    """(e^{−at} − e^{−bt})/(b − a)，a → b 時 → t e^{−at}。"""
    d = b - a
    if abs(d * t) < 1e-8:
        return t * math.exp(-a * t) * (1 - d * t / 2)
    return math.exp(-a * t) * (-math.expm1(-d * t)) / d


# ======================================================================
# 短時傳播子 (24)
# ======================================================================
def ou_kernel(y, x, tau, k, D):
    y = np.asarray(y, float)
    var = 2 * D * _phi1(2 * k, tau)
    return np.exp(-(y - x * math.exp(-k * tau)) ** 2 / (2 * var)) / math.sqrt(2 * PI * var)


def heat_kernel(y, x, tau, D):
    y = np.asarray(y, float)
    return np.exp(-(y - x) ** 2 / (4 * D * tau)) / math.sqrt(4 * PI * D * tau)


def _b34(tau, k, alpha):
    return _dexp(alpha, k, tau), _phi1(k + alpha, tau)        # (B.3)、(B.4) 的 m = 0 時間因子（除掉 w）


def prop_24b(y, x, tau, **p):
    w, k, a, D = _p(p)
    b3, b4 = _b34(tau, k, a)
    y = np.asarray(y, float)
    g = (y - x * math.exp(-k * tau)) / (2 * D * _phi1(2 * k, tau))     # = k(y − xe^{−kτ})/(D(1 − e^{−2kτ}))
    return 0.5 * ou_kernel(y, x, tau, k, D) * (1 + math.exp(-a * tau) + w * g * (b3 + b4))


def prop_24e(y, x, tau, **p):
    w, k, a, D = _p(p)
    b3, b4 = _b34(tau, k, a)
    y = np.asarray(y, float)
    g = (y - x * math.exp(-k * tau)) / (2 * D * _phi1(2 * k, tau))
    return 0.5 * ou_kernel(y, x, tau, k, D) * (-math.expm1(-a * tau) + w * g * (b3 - b4))


def prop_24c(y, x, tau, fixed=False, **p):
    """(24c)：照印的＝熱核 ×(1 + w(y−x)/2D + (−α/2 + w(k(x+y) − α(y−x))/4D)τ)；
    fixed=True 再乘 OU 核相對於熱核的因子 e^{−k(y²−x²)/4D}(1 + (k/2 − k²x²/4D)τ)（y − x ~ √τ 時到 O(τ) 都對）。"""
    w, k, a, D = _p(p)
    y = np.asarray(y, float)
    br = 1 + w * (y - x) / (2 * D) + (-a / 2 + w / (4 * D) * (k * (x + y) - a * (y - x))) * tau
    out = heat_kernel(y, x, tau, D) * br
    if fixed:
        out = out * np.exp(-k * (y * y - x * x) / (4 * D)) * (1 + (k / 2 - k * k * x * x / (4 * D)) * tau)
    return out


def prop_24f(y, x, tau, **p):
    w, k, a, D = _p(p)
    return heat_kernel(y, x, tau, D) * a * tau / 2


def u_fun(n, x, L):
    """(8) Hermite 函數 u_n(x) = e^{−x²/2L²} He_n(x/L)。"""
    x = np.asarray(x, float)
    return np.exp(-x * x / (2 * L * L)) * he(n, x / L)


def ut_fun(n, x, L):
    """(9) ũ_n(x) = He_n(x/L)/(√(2π) n!)。"""
    return he(n, np.asarray(x, float) / L) / (math.sqrt(2 * PI) * math.factorial(n))


def bprop(kind, dt, m, printed=False, **p):
    """附錄 B 的 (B.1)–(B.6)（係數，不含 δ）；dt = t − t'。printed=True：(B.3)(B.4) 照印的 (t'−t')（＝ 0）。"""
    w, k, a, D = _p(p)
    L = math.sqrt(D / k)
    em = 1.0 if (printed and kind in ("B3", "B4")) else math.exp(-m * k * dt)
    if kind == "B1":
        return L * math.exp(-m * k * dt)
    if kind == "B2":
        return L * math.exp(-(m * k + a) * dt)
    if kind == "B3":
        return w * em * _dexp(a, k, dt)
    if kind == "B4":
        return w * em * (0.0 if printed else _phi1(k + a, dt))
    if kind == "B5":
        return w * w / L * em * (math.exp(-2 * k * dt) / (2 * k * (k - a)) + math.exp(-(k + a) * dt) / ((k + a) * (a - k))
                                  + 1 / (2 * k * (k + a)))
    if kind == "B6":
        return w * w / L * em * (math.exp(-(2 * k + a) * dt) / (2 * k * (k + a)) + math.exp(-k * dt) / ((k + a) * (a - k))
                                  + math.exp(-a * dt) / (2 * k * (k - a)))
    raise ValueError(kind)


def bprop_numeric(kind, dt, m, **p):
    """時間序積分（獨立算法）：裸線 e^{−rate·(時間長)}（(15) 的極點 → 衰減率 nk 或 nk + α），每個頂點在 (t', t) 內任一時刻，
    前置因子照附錄 B 的約定（一個頂點 w、兩個頂點 w²/L）；B3 = ρ←ν、B4 = ν←ρ、B5 = ρ←ν←ρ、B6 = ν←ρ←ν。"""
    w, k, a, D = _p(p)
    L = math.sqrt(D / k)
    rr = lambda n: n * k                          # ρ_n 的衰減率
    rv = lambda n: n * k + a                      # ν_n 的衰減率
    if kind in ("B3", "B4"):
        r_in, r_out = (rv(m), rr(m + 1)) if kind == "B3" else (rr(m), rv(m + 1))
        f = lambda s: math.exp(-r_out * (dt - s) - r_in * s)
        return w * integrate.quad(f, 0, dt, epsabs=1e-14, epsrel=1e-12)[0]
    if kind in ("B5", "B6"):
        if kind == "B5":
            r1, r2, r3 = rr(m), rv(m + 1), rr(m + 2)
        else:
            r1, r2, r3 = rv(m), rr(m + 1), rv(m + 2)
        f = lambda s2, s1: math.exp(-r3 * (dt - s2) - r2 * (s2 - s1) - r1 * s1)
        val = integrate.dblquad(f, 0, dt, lambda s1: s1, lambda s1: dt, epsabs=1e-14, epsrel=1e-12)[0]
        return val * w * w / L
    raise ValueError(kind)


def prop1_hermite(y, x, tau, printed=False, nmax=80, **p):
    """(B.7)：(1/L²)Σ_m u_{m+1}(y) ũ_m(x)[B3 + B4]_m(τ) × ½ ＝ (24b) 的 w 項。"""
    w, k, a, D = _p(p)
    L = math.sqrt(D / k)
    tot = 0.0
    for m in range(nmax):
        c = bprop("B3", tau, m, printed, **p) + bprop("B4", tau, m, printed, **p)
        tot += u_fun(m + 1, y, L) * ut_fun(m, x, L) * c
    return 0.5 * tot / L ** 2


def prop1_closed(y, x, tau, **p):
    """(24b) 裡正比於 w 的那一項。"""
    w, k, a, D = _p(p)
    b3, b4 = _b34(tau, k, a)
    g = (np.asarray(y, float) - x * math.exp(-k * tau)) / (2 * D * _phi1(2 * k, tau))
    return 0.5 * ou_kernel(y, x, tau, k, D) * w * g * (b3 + b4)


# ======================================================================
# 動差 (26)(27)、附錄 C、D、F
# ======================================================================
def m0_phi(t, alpha):
    return 0.5 * (1 + math.exp(-alpha * t))


def mean_sx(t, x0, sigma0=1, **p):
    """⟨σx⟩(t) = σ0 x0 e^{−(k+α)t} + w(1 − e^{−(k+α)t})/(k+α)。"""
    w, k, a, D = _p(p)
    return sigma0 * x0 * math.exp(-(k + a) * t) + w * _phi1(k + a, t)


def mean_x(t, x0, sigma0=1, **p):
    """(C.2)：x0e^{−kt} + σ0 w(e^{−αt} − e^{−kt})/(k − α)。"""
    w, k, a, D = _p(p)
    return x0 * math.exp(-k * t) + sigma0 * w * _dexp(a, k, t)


def mean_x2(t, x0, sigma0=1, **p):
    """(C.3) 的穩定寫法：x0²e^{−2kt} + 2Dφ(2k) + 2σ0x0w·[e^{−(k+α)t} − e^{−2kt}]/(k−α) + (2w²/(k+α))[φ(2k) − [e^{−(k+α)t} − e^{−2kt}]/(k−α)]。"""
    w, k, a, D = _p(p)
    ph = _phi1(2 * k, t)
    dd = _dexp(k + a, 2 * k, t)
    return x0 * x0 * math.exp(-2 * k * t) + 2 * D * ph + 2 * sigma0 * x0 * w * dd + 2 * w * w / (k + a) * (ph - dd)


def mean_x2_printed(t, x0, **p):
    """照印的 (C.3)（k ≠ α、k > 0）。"""
    w, k, a, D = _p(p)
    return (x0 * x0 * math.exp(-2 * k * t) + D / k * (1 - math.exp(-2 * k * t))
            + 2 * x0 * w / (k - a) * (math.exp(-(k + a) * t) - math.exp(-2 * k * t))
            + 2 * w * w * (math.exp(-2 * k * t) / (2 * k * (k - a)) + math.exp(-(k + a) * t) / ((k + a) * (a - k))
                           + 1 / (2 * k * (k + a))))


def m1_phi(t, x0, **p):
    """(26b) = (⟨x⟩ + ⟨σx⟩)/2。"""
    w, k, a, D = _p(p)
    return 0.5 * x0 * math.exp(-k * t) * (1 + math.exp(-a * t)) + 0.5 * w * (_dexp(a, k, t) + _phi1(k + a, t))


def m0_phi_stat():
    return 0.5


def m1_phi_stat(**p):
    w, k, a, D = _p(p)
    return 0.5 * w / (k + a)


def m2_phi_stat(**p):
    w, k, a, D = _p(p)
    return D / (2 * k) + w * w / (2 * k * (k + a))


def x2_stat(**p):
    w, k, a, D = _p(p)
    return D / k + w * w / (k * (k + a))


def msd(t, x0, **p):
    """R²(t) = ⟨x²⟩ − 2x0⟨x⟩ + x0²（右行出發）。"""
    return mean_x2(t, x0, **p) - 2 * x0 * mean_x(t, x0, **p) + x0 * x0


def msd_stat(x0, **p):
    """(C.4)。"""
    return x0 * x0 + x2_stat(**p)


def msd_tele(t, w=1.0, alpha=2.0):
    """第 5 章電報方程（walk_var.tele_var，換向率 γ = α/2）＝ 本篇 k = D = 0、x0 = 0。"""
    return WV.tele_var(t, v=w, gam=alpha / 2)


def vel_phi(t, x0, **p):
    """(D.2)：[w⟨x⁰_φ⟩ − k⟨x_φ⟩]/⟨x⁰_φ⟩。"""
    w, k, a, D = _p(p)
    m0 = m0_phi(t, a)
    return (w * m0 - k * m1_phi(t, x0, **p)) / m0


def vel_phi_stat(**p):
    w, k, a, D = _p(p)
    return a * w / (k + a)


def two_time_factor(delta, k, alpha, printed=False):
    if printed:
        return math.exp(-k * delta) * _phi1(k + alpha, delta)
    return _dexp(alpha, k, delta)


def xx_two_time(t, tp, x0, printed=False, **p):
    """(F.3)：e^{−k(t−t')}⟨x²(t')⟩ + w·factor(t−t')·⟨σx⟩(t')；printed=True 用照印的時間因子。"""
    w, k, a, D = _p(p)
    dl = t - tp
    return math.exp(-k * dl) * mean_x2(tp, x0, **p) + w * two_time_factor(dl, k, a, printed) * mean_sx(tp, x0, **p)


def moments_ode(t, x0, sigma0=1, **p):
    """第二法：y = (⟨σ⟩, ⟨x⟩, ⟨σx⟩, ⟨x²⟩) 的線性 ODE（σ² = 1）。"""
    w, k, a, D = _p(p)

    def rhs(_, y):
        s, x, sx, x2 = y
        return [-a * s, -k * x + w * s, -(k + a) * sx + w, -2 * k * x2 + 2 * w * sx + 2 * D]
    if t == 0:
        return np.array([sigma0, x0, sigma0 * x0, x0 * x0], float)
    sol = integrate.solve_ivp(rhs, (0, t), [sigma0, x0, sigma0 * x0, x0 * x0], rtol=1e-11, atol=1e-13, method="DOP853")
    return sol.y[:, -1]


def xx_ode(t, tp, x0, **p):
    """第二法：z(s) = ⟨x(s)x(t')⟩，dz/ds = −kz + w v，v = ⟨σ(s)x(t')⟩，dv/ds = −αv；初值 z = ⟨x²⟩(t')、v = ⟨σx⟩(t')（都由 ODE 算）。"""
    w, k, a, D = _p(p)
    _, _, sx, x2 = moments_ode(tp, x0, **p)
    sol = integrate.solve_ivp(lambda _, y: [-k * y[0] + w * y[1], -a * y[1]], (tp, t), [x2, sx],
                              rtol=1e-11, atol=1e-13, method="DOP853")
    return float(sol.y[0, -1])


# ======================================================================
# 穩態分布 (G.3)(G.4)(G.7)
# ======================================================================
def stat_coeff(n, **p):
    """(w/√(kD))ⁿ Π_{j=1}^{n} 1/(j + p_j/k)，p_j = α（j 奇）、0（j 偶）。"""
    w, k, a, D = _p(p)
    c = w / math.sqrt(k * D)
    v = 1.0
    for j in range(1, n + 1):
        v *= c / (j + (a / k if j % 2 else 0.0))
    return v


def p_stat(x, species="all", printed=False, nmax=None, **p):
    """(G.3)（'all'）、(G.7)（'phi'；printed=True 不乘 ½）、'psi' = P_φ(−x)。mpmath 求和。"""
    w, k, a, D = _p(p)
    xs = np.atleast_1d(np.asarray(x, float))
    c = w / math.sqrt(k * D)
    ymax = float(np.max(np.abs(xs))) * math.sqrt(k / D)
    dps = 30 + int(0.5 * c * c / 2.302585) + int(ymax * ymax / 2 / 2.302585) // 2
    nm = nmax or int(4 * c * (c + ymax) + 6 * c + 60)
    with mp.workdps(dps):
        coef = [mp.mpf(1)]
        for j in range(1, nm + 1):
            coef.append(coef[-1] * mp.mpf(w) / mp.sqrt(mp.mpf(k) * D) / (j + (mp.mpf(a) / k if j % 2 else 0)))
        out = []
        sgn = -1 if species == "psi" else 1
        for xv in xs:
            y = mp.mpf(xv) * mp.sqrt(mp.mpf(k) / D) * sgn
            h0, h1 = mp.mpf(1), y
            tot = coef[0]
            for n in range(1, nm + 1):
                if n == 1:
                    hn = h1
                else:
                    h0, h1 = h1, y * h1 - (n - 1) * h0
                    hn = h1
                if species == "all" and n % 2:
                    continue
                tot += coef[n] * hn
            pref = mp.sqrt(mp.mpf(k) / (2 * mp.pi * D)) * mp.exp(-y * y / 2)
            val = pref * tot
            if species in ("phi", "psi") and not printed:
                val /= 2
            out.append(float(val))
    out = np.array(out)
    return out if np.ndim(x) else float(out[0])


def p_stat_partial(x, N, species="all", **p):
    """部分和：只加 n ≤ N（numpy He_n）。"""
    w, k, a, D = _p(p)
    xs = np.asarray(x, float)
    y = xs * math.sqrt(k / D)
    cs = np.zeros(N + 1)
    for n in range(N + 1):
        if species == "all" and n % 2:
            continue
        cs[n] = stat_coeff(n, **p)
    val = math.sqrt(k / (2 * PI * D)) * np.exp(-y * y / 2) * HE.hermeval(y, cs)
    return val / 2 if species == "phi" else val


def p_stat_d0(x, w, k, alpha):
    """(G.4)：D = 0 的穩態 P(x) = kΓ(½ + α/2k)/(√π wΓ(α/2k)) [1 − (kx/w)²]^{α/2k − 1}，|x| < ξ。"""
    a = alpha / (2 * k)
    C = k * math.exp(math.lgamma(0.5 + a) - math.lgamma(a)) / (math.sqrt(PI) * w)
    x = np.asarray(x, float)
    u = 1 - (k * x / w) ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(u > 0, C * np.abs(u) ** (a - 1), 0.0)


def p_phi_d0(x, w, k, alpha):
    return p_stat_d0(x, w, k, alpha) * (w + k * np.asarray(x, float)) / (2 * w)


def fp_stationary(n=2000, X=None, **p):
    """兩種粒子的穩態 FP：有限體積、Scharfetter–Gummel 通量（零通量邊界、守恆）；歸一化取代一列。→ (x, P_φ, P_ψ)。"""
    w, k, a, D = _p(p)
    if X is None:
        X = w / k + 8 * math.sqrt(D / k) + 0.2
    h = 2 * X / n
    xc = -X + h * (np.arange(n) + 0.5)
    xf = -X + h * np.arange(1, n)                      # 內部界面

    def B(z):
        z = np.asarray(z, float)
        out = np.ones_like(z)
        nz = np.abs(z) > 1e-10
        out[nz] = z[nz] / np.expm1(z[nz])
        return out
    rows, cols, vals = [], [], []

    def add(r, c, v):
        rows.append(r)
        cols.append(c)
        vals.append(v)
    for s_idx, sg in enumerate((1.0, -1.0)):
        off = s_idx * n
        F = sg * w - k * xf
        z = F * h / D
        cl = D / h * B(-z)          # J = cl P_i − cr P_{i+1}
        cr = D / h * B(z)
        for i in range(n - 1):      # 界面 i+1/2
            add(off + i, off + i, -cl[i] / h)
            add(off + i, off + i + 1, cr[i] / h)
            add(off + i + 1, off + i, cl[i] / h)
            add(off + i + 1, off + i + 1, -cr[i] / h)
        oth = (1 - s_idx) * n
        for i in range(n):
            add(off + i, off + i, -a / 2)
            add(off + i, oth + i, a / 2)
    M = sparse.csr_matrix((vals, (rows, cols)), shape=(2 * n, 2 * n)).tolil()
    M[2 * n - 1, :] = h
    rhs = np.zeros(2 * n)
    rhs[-1] = 1.0
    sol = spsolve(M.tocsr(), rhs)
    return xc, sol[:n], sol[n:]


@functools.lru_cache(maxsize=16)
def _fp_cached(w, k, a, D, n):
    return fp_stationary(n=n, w=w, k=k, alpha=a, D=D)


def fp_cached(n=2000, **p):
    w, k, a, D = _p(p)
    return _fp_cached(w, k, a, D, n)


# ======================================================================
# 熵產生 (28)–(38)
# ======================================================================
def sigma_phi(x, w, k, D):
    """(37)：σ_φ(x) = (w − kx)²/D − k。"""
    x = np.asarray(x, float)
    return (w - k * x) ** 2 / D - k


def sigma_psi(x, w, k, D):
    return sigma_phi(-np.asarray(x, float), w, k, D)


def sigma_neg_interval(**p):
    w, k, a, D = _p(p)
    L = math.sqrt(D / k)
    return w / k - L, w / k + L


def epr_total(**p):
    """(38)：αw²/(D(k+α))。"""
    w, k, a, D = _p(p)
    return a * w * w / (D * (k + a))


def epr_from_moments(**p):
    """(36) 用 (27)：2[(w²m0 − 2wk m1 + k²m2)/D − k m0]。"""
    w, k, a, D = _p(p)
    m0, m1, m2 = m0_phi_stat(), m1_phi_stat(**p), m2_phi_stat(**p)
    return 2 * ((w * w * m0 - 2 * w * k * m1 + k * k * m2) / D - k * m0)


def epr_free(w, D):
    return w * w / D


def epr_fp(n=2000, **p):
    """穩態 FP 數值解的兩種積分：(Σ_s ∫P_s σ_s dx（局部 (37) 形）, 擴散部分＋轉向部分（Schnakenberg 形）)。"""
    w, k, a, D = _p(p)
    x, pp, pm = fp_cached(n=n, **p)
    h = x[1] - x[0]
    loc = np.sum(pp * sigma_phi(x, w, k, D) + pm * sigma_psi(x, w, k, D)) * h
    dif, tum = epr_parts(n=n, **p)
    return float(loc), dif + tum


def epr_parts(n=2000, **p):
    """Schnakenberg 的分解：(擴散 Σ_s ∫J_s²/(D P_s) dx, 轉向 (α/2)∫(P_φ − P_ψ) ln(P_φ/P_ψ) dx)；和 = (38)。
    （轉向本身前後對稱、不產生「介質」的熵；這一項是分布不對稱造成的，在穩態由擴散部分的邊界項補回來，總和不變。）"""
    w, k, a, D = _p(p)
    x, pp, pm = fp_cached(n=n, **p)
    h = x[1] - x[0]
    dif = 0.0
    for P, sg in ((pp, 1.0), (pm, -1.0)):
        J = (sg * w - k * x) * P - D * np.gradient(P, h)
        msk = P > 1e-300
        dif += np.sum(J[msk] ** 2 / (D * P[msk])) * h
    msk = (pp > 1e-300) & (pm > 1e-300)
    tum = a / 2 * np.sum((pp[msk] - pm[msk]) * np.log(pp[msk] / pm[msk])) * h
    return float(dif), float(tum)


def logratio_34(x, y, w, k, D):
    """(34)：(y − x)(w − k(x+y)/2)/D。"""
    return (y - x) * (w - k * (x + y) / 2) / D


def logratio_24b(x, y, tau, **p):
    return float(np.log(prop_24b(y, x, tau, **p) / prop_24b(x, y, tau, **p)))


def logratio_33(x, y, tau, **p):
    """(24e) 的正反比 W(x→y, φ→ψ)/W(y→x, ψ→φ)，W(y→x, ψ→φ) = W(−y→−x, φ→ψ)（鏡射）。"""
    return float(np.log(prop_24e(y, x, tau, **p) / prop_24e(-x, -y, tau, **p)))


def gen_test(f, x, version="exact", tau=1e-5, **p):
    """(35) 的核 Ẇ 作用在測試函數 f（要能吃 numpy 陣列）：∫dy Ẇ(x→y) f(y)。
    'exact'：精確的「沒轉向」短時核 e^{−ατ/2}·K_{σ=+1}(x→y; τ)，(∫Kf − f)/τ（Gauss–Hermite 求積）；
    'right'：Df'' + (w − kx)f' − (α/2)f（＝ Dδ''(x−y) + (w−ky)δ'(x−y) + (k − α/2)δ(x−y)，δ' 對引數微分）；
    'printed'：照印的 (35)，δ' 對引數微分 → Df'' − (w − kx)f' + kf − (α/2)f；
    'printed_dy'：照印的 (35)，δ'(x−y) 讀成 ∂_y δ(x−y) → Df'' + (w − kx)f' − kf − (α/2)f（只少 +kδ）。"""
    w, k, a, D = _p(p)
    hh = 1e-4
    f0 = f(np.array([x]))[0]
    f1 = (f(np.array([x + hh]))[0] - f(np.array([x - hh]))[0]) / (2 * hh)
    f2 = (f(np.array([x + hh]))[0] - 2 * f0 + f(np.array([x - hh]))[0]) / hh ** 2
    if version == "exact":
        mean = x * math.exp(-k * tau) + w * _phi1(k, tau)
        sd = math.sqrt(2 * D * _phi1(2 * k, tau))
        z, wt = HE.hermegauss(40)
        Ef = float(np.sum(wt * f(mean + sd * z)) / math.sqrt(2 * PI))
        return (math.exp(-a * tau / 2) * Ef - f0) / tau
    if version == "right":
        return D * f2 + (w - k * x) * f1 - a / 2 * f0
    if version == "printed":
        return D * f2 - (w - k * x) * f1 + k * f0 - a / 2 * f0
    if version == "printed_dy":
        return D * f2 + (w - k * x) * f1 - k * f0 - a / 2 * f0
    if version == "24c":                     # 照印的 (24c) 對 τ 微分：Dδ'' − w∂_yδ + (wkx/2D − α/2)δ（漂移裡沒有 −ky）
        return D * f2 + w * f1 + (w * k * x / (2 * D) - a / 2) * f0
    raise ValueError(version)


def epr_from_24c(**p):
    """假如照印的 (24c) 求 Ẇ：σ 變成 w(w − kx)/D − k，總和 2[(w²m0 − wk m1)/D − k m0] = αw²/(D(k+α)) − k（多減一個 k）。"""
    w, k, a, D = _p(p)
    m0, m1 = m0_phi_stat(), m1_phi_stat(**p)
    return 2 * ((w * w * m0 - w * k * m1) / D - k * m0)


# ======================================================================
# 模擬
# ======================================================================
def _ou_step(x, s, hlen, z, w, k, D):
    """σ 固定時長度 hlen 的精確 OU 步進（hlen 可以是陣列）。"""
    ek = np.exp(-k * hlen)
    ph1 = hlen if k == 0 else -np.expm1(-k * hlen) / k
    var = 2 * D * hlen if k == 0 else D * (-np.expm1(-2 * k * hlen)) / k
    return x * ek + s * w * ph1 + np.sqrt(np.maximum(var, 0.0)) * z


def simulate(N, T, dt, seed, rec_dt=0.1, x0=0.0, sigma0=1, epr=False, burn=0.0, **p):
    """N 個粒子，固定種子。每步：以機率 1 − e^{−α dt/2} 在步內均勻時刻轉向一次（拆兩段精確 OU 步進）。
    epr=True 時沿軌跡累加 log 似然比 S = Σ Δx·(σw − k x_mid)/D（中點力；σ 固定時等於 −ΔU_σ/D，精確），
    並記 flips = Σ_轉向 σ_before·x_f（另一種估計：Ṡ = (2w/D)·flips/T）。burn > 0：先跑 burn 時間再開始記錄與累加。"""
    w, k, a, D = _p(p)
    rng = np.random.default_rng(seed)
    x = np.full(N, float(x0))
    s = np.full(N, float(sigma0))
    pflip = -math.expm1(-a * dt / 2)
    nsteps = int(round((T + burn) / dt))
    nb = int(round(burn / dt))
    every = max(1, int(round(rec_dt / dt)))
    rec_t, rec_x, rec_s = [], [], []
    S = np.zeros(N)
    fl = np.zeros(N)
    for i in range(nsteps + 1):
        if i >= nb and (i - nb) % every == 0:
            rec_t.append((i - nb) * dt)
            rec_x.append(x.copy())
            rec_s.append(s.copy())
        if i == nsteps:
            break
        flip = rng.random(N) < pflip
        u = np.where(flip, dt * rng.random(N), dt)
        z1 = rng.standard_normal(N)
        x1 = _ou_step(x, s, u, z1, w, k, D)
        if epr and i >= nb:
            S += (x1 - x) * (s * w - k * (x1 + x) / 2) / D
            fl += np.where(flip, s * x1, 0.0)
        s = np.where(flip, -s, s)
        z2 = rng.standard_normal(N)
        x2 = _ou_step(x1, s, dt - u, z2, w, k, D)
        if epr and i >= nb:
            S += (x2 - x1) * (s * w - k * (x2 + x1) / 2) / D
        x = x2
    return dict(t=np.array(rec_t), x=np.array(rec_x), s=np.array(rec_s), S=S, flips=fl, T=T)


def trajectory(T=8.0, dt=0.01, seed=3, x0=0.0, sigma0=1, **p):
    """一條軌跡（畫圖用）：t、x、σ、累加的 log 似然比 S(t)（每 dt 一點；畫圖時自己抽 ≤ 60 點）。"""
    w, k, a, D = _p(p)
    rng = np.random.default_rng(seed)
    n = int(round(T / dt))
    t = np.arange(n + 1) * dt
    xs = np.empty(n + 1)
    ss = np.empty(n + 1)
    Ss = np.zeros(n + 1)
    x, s, S = float(x0), float(sigma0), 0.0
    xs[0], ss[0] = x, s
    pflip = -math.expm1(-a * dt / 2)
    for i in range(n):
        flip = rng.random() < pflip
        u = dt * rng.random() if flip else dt
        x1 = float(_ou_step(x, s, u, rng.standard_normal(), w, k, D))
        if D > 0:
            S += (x1 - x) * (s * w - k * (x1 + x) / 2) / D
        if flip:
            s = -s
        x2 = float(_ou_step(x1, s, dt - u, rng.standard_normal(), w, k, D))
        if D > 0:
            S += (x2 - x1) * (s * w - k * (x2 + x1) / 2) / D
        x = x2
        xs[i + 1], ss[i + 1], Ss[i + 1] = x, s, S
    return dict(t=t, x=xs, s=ss, S=Ss)


MC_SPECS = {
    # 名稱：(參數, N, T, dt, seed, rec_dt, x0, epr, burn)
    "tele": (dict(w=1.0, k=0.0, alpha=2.0, D=0.0), 10000, 10.0, 0.01, 11, 0.1, 0.0, False, 0.0),   # R01：k = D = 0（電報方程）
    "base": (dict(BASE), 20000, 6.0, 0.01, 12, 0.1, 0.0, False, 0.0),                                 # R02/R05/R08：主例
    "epr": (dict(BASE), 2000, 20.0, 0.01, 13, 1.0, 0.0, True, 5.0),                                  # R07：熵產生
    "epr0": (dict(BASE, alpha=0.0), 2000, 20.0, 0.01, 14, 1.0, 0.0, True, 5.0),                     # R07：α = 0（OU）
    "d0a": (dict(w=1.0, k=1.0, alpha=2.0, D=0.0), 20000, 8.0, 0.01, 15, 8.0, 0.0, False, 0.0),     # R02：D = 0、α = 2 → 均勻
    "d0b": (dict(w=1.0, k=1.0, alpha=4.0, D=0.0), 20000, 8.0, 0.01, 16, 8.0, 0.0, False, 0.0),     # R02：α = 4 → ¾(1 − x²)
}


@functools.lru_cache(maxsize=None)
def mc(name):
    par, N, T, dt, seed, rec, x0, epr, burn = MC_SPECS[name]
    return simulate(N, T, dt, seed, rec, x0, 1, epr, burn, **par)


def mc_epr_rates(name="epr"):
    """(中點 log 似然比 S/T 的平均, 標準誤, 轉向估計 (2w/D)·flips/T 的平均)。"""
    par = MC_SPECS[name][0]
    r = mc(name)
    S = r["S"] / r["T"]
    fl = 2 * par["w"] / par["D"] * r["flips"] / r["T"]
    return float(S.mean()), float(S.std() / math.sqrt(len(S))), float(fl.mean())


def mc_at(name, t):
    r = mc(name)
    i = int(np.argmin(np.abs(r["t"] - t)))
    return r["x"][i], r["s"][i]


def mc_hist(name, t, edges):
    x, _ = mc_at(name, t)
    h, _ = np.histogram(x, bins=edges, density=True)
    return h


# ======================================================================
# Hermite（機率學家，(A.1)）
# ======================================================================
def he(n, x):
    c = np.zeros(n + 1)
    c[n] = 1
    return HE.hermeval(np.asarray(x, float), c)


def hermite_orth(nmax=6, nodes=40):
    """(A.2)：∫e^{−x²/2}He_n He_m dx /(√(2π) n!) → 單位矩陣。"""
    z, wt = HE.hermegauss(nodes)
    G = np.array([[np.sum(wt * he(n, z) * he(m, z)) for m in range(nmax + 1)] for n in range(nmax + 1)])
    return G / np.array([math.sqrt(2 * PI) * math.factorial(n) for n in range(nmax + 1)])[:, None]


def hermite_eigen_resid(n):
    """(A.3)：H'' − xH' + nH 的係數（應全為 0）。"""
    c = np.zeros(n + 1)
    c[n] = 1
    d1 = HE.hermeder(c)
    d2 = HE.hermeder(c, 2)
    xd1 = HE.hermemulx(d1) if len(d1) else np.zeros(1)
    res = HE.hermesub(HE.hermesub(d2, xd1), -n * c)
    return float(np.max(np.abs(res)))


def hermite_recur_resid(n):
    """(A.4)：He_{n+1} − (xHe_n − He_n') 的係數。"""
    c = np.zeros(n + 1)
    c[n] = 1
    c1 = np.zeros(n + 2)
    c1[n + 1] = 1
    res = HE.hermesub(c1, HE.hermesub(HE.hermemulx(c), HE.hermeder(c)))
    return float(np.max(np.abs(res)))


def u_eigen_resid(n, L, xs=(-0.7, 0.2, 1.1)):
    """(7)(8)：u'' + (xu)'/L² + (n/L²)u（差分），相對大小。"""
    h = 1e-3
    out = 0.0
    for x in xs:
        u = lambda z: float(u_fun(n, z, L))
        upp = (u(x + h) - 2 * u(x) + u(x - h)) / h ** 2
        xu_p = ((x + h) * u(x + h) - (x - h) * u(x - h)) / (2 * h)
        r = upp + xu_p / L ** 2 + n / L ** 2 * u(x)
        out = max(out, abs(r) / max(1.0, abs(upp)))
    return out


def mehler_sum(x, y, s, nmax=60):
    """(A.5) 左邊：e^{−x²/2}Σ sⁿ/n! He_n(x)He_n(y)。"""
    tot = 0.0
    for n in range(nmax + 1):
        tot += s ** n / math.factorial(n) * he(n, x) * he(n, y)
    return float(math.exp(-x * x / 2) * tot)


def mehler_closed(x, y, s):
    return math.exp(-(x - y * s) ** 2 / (2 * (1 - s * s))) / math.sqrt(1 - s * s)


# ======================================================================
# 卡上的數字
# ======================================================================
TELE_T = (0.1, 1.0, 10.0)               # R01
G1_WK = (0.5, 1.0, 2.0)                 # R02：w = k，α = 2，ξ = 1
PARTIAL_N = (0, 2, 4, 6, 8, 20)         # R04：P(0) 的部分和
NMAX_TEST = (104, 200, 300)             # R04：D = 0.01 要爬幾階
TT = (6.0, 5.0)                         # R08：(t, t')，x0 = 0，主例
LR_XY = (0.3, 0.32)                     # R06/R07：(34) 的例子
MEHLER_XYS = (0.3, -0.5, 0.6)           # R03


def _sage_json():
    import json
    import pathlib
    sj = pathlib.Path(__file__).resolve().parent.parent / "sage_check" / "rnt_sage.json"
    if sj.exists():
        return json.loads(sj.read_text(encoding="utf-8"))
    return None


def summary():
    """場景卡與講義用的全部數字（字串；check() 逐一用第二法核對）。"""
    S = {}
    P = BASE
    w, k, a, D = _p(P)
    # R01
    S["tele_msd"] = [_f4(msd_tele(t)) for t in TELE_T]                        # 0.0094、0.5677、9.5000
    S["tele_ballistic"] = _f4(0.1 ** 2)                                         # w²t² = 0.0100
    S["tele_diffusive"] = _f4(2 * 0.5 * 10)                                     # 2D_eff t = 10
    S["tele_mc"] = [f"{float(np.mean(mc_at('tele', t)[0] ** 2)):.4f}" for t in TELE_T]
    # R02
    S["g4_alpha2"] = _f4(p_stat_d0(0.3, 1, 1, 2))                               # 0.5000
    S["g4_alpha4_P0"] = _f4(p_stat_d0(0.0, 1, 1, 4))                            # 0.7500
    S["g1_P0_D0"] = [_f4(p_stat_d0(0.0, v, v, 2)) for v in G1_WK]               # 0.7500、0.5000、0.3183
    S["g1_P0_D001"] = [_f4(p_stat(0.0, w=v, k=v, alpha=2, D=0.01)) for v in G1_WK]
    S["g1_Pxi_D001"] = [_f4(p_stat(1.0, w=v, k=v, alpha=2, D=0.01)) for v in G1_WK]
    S["g4_exponent"] = [f"{2 / (2 * v) - 1:+.2f}" for v in G1_WK]               # α/2k − 1：+1.00、+0.00、−0.50
    # R03
    S["L_base"] = _f4(math.sqrt(D / k))                                         # 0.4472
    S["orth_norm"] = [_f4(math.sqrt(2 * PI) * math.factorial(n)) for n in range(5)]
    S["mehler"] = _f4(mehler_closed(*MEHLER_XYS))
    # R04
    S["vertex_w_over_L"] = _f4(w / math.sqrt(D / k))                            # 2.2361 = w/√(kD)（k = 1）
    S["coef"] = [_f4(stat_coeff(n, **P)) for n in range(7)]
    S["partial_P0"] = [_f4(p_stat_partial(0.0, N, **P)) for N in PARTIAL_N]
    S["P0_series"] = _f4(p_stat(0.0, **P))
    S["B3_m0_D1"] = _f4(bprop("B3", 1.0, 0, **P))                               # 0.2325
    S["B4_m0_D1"] = _f4(bprop("B4", 1.0, 0, **P))                               # 0.3167
    # R05
    S["m1phi_stat"] = _f4(m1_phi_stat(**P))                                     # 0.1667
    S["m2phi_stat"] = _f4(m2_phi_stat(**P))                                     # 0.2667
    S["x2_stat"] = _f4(x2_stat(**P))                                            # 0.5333
    S["vel_stat"] = _f4(vel_phi_stat(**P))                                      # 0.6667
    xb, sb = mc_at("base", 6.0)
    S["mc_base"] = dict(m1phi=_f4(np.mean(xb * (sb > 0))), x2=_f4(np.mean(xb ** 2)),
                        vel=_f4(np.mean((w - k * xb) * (sb > 0)) / np.mean(sb > 0)))
    S["fig2_ratio_stat"] = _f4(1 / (1 + 1))                                     # α = 1、k = w = 1：w/(k+α) = 0.5
    S["msd_stat_figC1"] = [_f4(msd_stat(0.5, w=v, k=v, alpha=1, D=0.7)) for v in (1.0, 2.0)]
    # R06
    S["epr_base"] = _f4(epr_total(**P))                                         # 3.3333
    S["epr_parts"] = [_f4(v) for v in epr_parts(**P)]                           # 2.8286、0.5048
    S["epr_fig3"] = [f"{epr_total(w=v, k=v, alpha=2, D=0.01):.2f}" for v in (2.0, 1.0, 0.5)]   # 200.00、66.67、20.00
    S["epr_free"] = f"{epr_free(1.0, 0.01):.2f}"                                # 100.00
    S["sigma_fig3b"] = [f"{float(sigma_phi(x, 1, 1, 0.01)):.2f}" for x in (0.0, 1.0)]      # 99.00、−1.00
    S["sigma_neg"] = [_f4(v) for v in sigma_neg_interval(w=1, k=1, alpha=2, D=0.01)]      # 0.9000、1.1000
    S["logratio_34"] = _f4(logratio_34(*LR_XY, w, k, D))                        # 0.0690
    # R07
    m_s, m_se, m_fl = mc_epr_rates("epr")
    S["mc_epr"] = (f"{m_s:.3f}", f"{m_se:.3f}", f"{m_fl:.3f}")
    z_s, z_se, _ = mc_epr_rates("epr0")
    S["mc_epr0"] = (f"{z_s:.4f}", f"{z_se:.4f}")
    S["sx_stat"] = _f4(w / (k + a))                                             # ⟨σx⟩ = 1/3
    tr, tr0 = trajectory(**P), trajectory(**dict(P, alpha=0.0))
    S["traj"] = dict(rate=f"{tr['S'][-1] / 8:.3f}", flips=int(np.sum(np.diff(tr["s"]) != 0)), S0=f"{tr0['S'][-1]:.4f}", rate0=f"{tr0['S'][-1] / 8:.4f}")
    # R08
    S["factor"] = (_f4(two_time_factor(1, 1, 2)), _f4(two_time_factor(1, 1, 2, printed=True)))   # 0.2325、0.1165
    t, tp = TT
    S["xx"] = (_f4(xx_two_time(t, tp, 0.0, **P)), _f4(xx_two_time(t, tp, 0.0, printed=True, **P)))
    x5, _ = mc_at("base", tp)
    x6, _ = mc_at("base", t)
    S["xx_mc"] = (_f4(np.mean(x5 * x6)), _f4(np.std(x5 * x6) / math.sqrt(len(x5))))
    S["B_m1_07"] = [(_f4(bprop(kd, 0.7, 1, **P)), _f4(bprop(kd, 0.7, 1, printed=True, **P))) for kd in ("B3", "B4")]
    S["prop1_check"] = (_f4(prop1_closed(0.3, 0.1, 0.5, **P)), _f4(prop1_hermite(0.3, 0.1, 0.5, **P)),
                        _f4(prop1_hermite(0.3, 0.1, 0.5, printed=True, **P)))
    rel = []
    for tau in (1e-2, 1e-4, 1e-6):
        y = 0.5 + math.sqrt(tau)
        b = prop_24b(y, 0.5, tau, **P)
        rel.append((f"{tau:.0e}", f"{float(prop_24c(y, 0.5, tau, **P) / b - 1):.2e}",
                    f"{float(prop_24c(y, 0.5, tau, fixed=True, **P) / b - 1):.2e}"))
    S["c24_relerr"] = rel
    f = lambda z: np.asarray(logratio_34(0.3, z, w, k, D))
    S["gen35"] = {v: f"{gen_test(f, 0.3, v, tau=1e-6, **P):.4f}" for v in ("exact", "right", "printed", "printed_dy", "24c")}
    S["epr_24c"] = _f4(epr_from_24c(**P))                                       # 2.3333（照 (24c) 會少 k）
    S["g7_mass_printed"] = "1.0000"
    return S


def check():
    import warnings
    warnings.simplefilter("ignore")
    P = BASE
    w, k, a, D = _p(P)
    S = summary()

    def tol(x, y, r=1e-9):
        return abs(float(x) - float(y)) <= r * max(1.0, abs(float(y)))
    # ---- R01：電報方程極限（本篇 (C.3) 取 k → 0、D = 0 ＝ walk_var.tele_var ＝ 模擬）
    assert S["tele_msd"] == ["0.0094", "0.5677", "9.5000"] and S["tele_ballistic"] == "0.0100" and S["tele_diffusive"] == "10.0000"
    for t in TELE_T + (3.3,):
        assert tol(msd(t, 0.0, w=1, k=0, alpha=2, D=0), msd_tele(t), 1e-12)
        assert tol(msd(t, 0.0, w=1, k=1e-6, alpha=2, D=0), msd_tele(t), 1e-4)               # 穩定寫法取 k 很小
        assert tol(mean_x2_printed(t, 0.0, w=1, k=1e-4, alpha=2, D=0), msd_tele(t), 1e-3)  # 照印的 (C.3) 取 k 很小
        assert tol(WV.tele_var_numeric(t, 1.0, 1.0), msd_tele(t), 1e-5)                    # 第 5 章的數值積分
    r = mc("tele")
    for t in TELE_T:
        i = int(np.argmin(np.abs(r["t"] - t)))
        x2 = r["x"][i] ** 2
        assert abs(x2.mean() - msd_tele(t)) < 4 * x2.std() / math.sqrt(len(x2))
    assert S["tele_mc"] == ["0.0094", "0.5701", "9.6459"], S["tele_mc"]
    # ---- R02：(G.4) ＝ D = 0 的穩態方程 ＝ 模擬直方圖；D = 0.01 的 (G.3) ＝ 有限體積 FP
    assert S["g4_alpha2"] == "0.5000" and S["g4_alpha4_P0"] == "0.7500"
    xs = np.linspace(-0.95, 0.95, 39)
    assert np.allclose(p_stat_d0(xs, 1, 1, 4), 0.75 * (1 - xs ** 2), atol=1e-12)
    for (wv, kv, av) in ((1, 1, 2), (1, 1, 4), (2, 2, 2), (0.5, 0.5, 2), (1, 0.7, 3)):
        mass = integrate.quad(lambda x: float(p_stat_d0(x, wv, kv, av)), -wv / kv, wv / kv, limit=200)[0]
        assert tol(mass, 1.0, 1e-6)
        x2 = integrate.quad(lambda x: x * x * float(p_stat_d0(x, wv, kv, av)), -wv / kv, wv / kv, limit=200)[0]
        assert tol(x2, x2_stat(w=wv, k=kv, alpha=av, D=0.0), 1e-6)                          # 第二動差 ＝ 動差 ODE 的穩態（D = 0）
        h = 1e-5
        for x in (-0.4 * wv / kv, 0.1 * wv / kv, 0.6 * wv / kv):                           # d/dx[(w − kx)P_φ] = (α/2)(P_ψ − P_φ)
            J = lambda zz: (wv - kv * zz) * float(p_phi_d0(zz, wv, kv, av))
            lhs = (J(x + h) - J(x - h)) / (2 * h)
            pphi = float(p_phi_d0(x, wv, kv, av))
            rhs = av / 2 * (float(p_stat_d0(x, wv, kv, av)) - 2 * pphi)
            assert abs(lhs - rhs) < 1e-6 * max(1, abs(rhs))
    e2 = np.linspace(-1, 1, 11)
    for name, av in (("d0a", 2.0), ("d0b", 4.0)):
        x8, _ = mc_at(name, 8.0)
        cnt = np.histogram(x8, e2)[0]
        exact = np.array([integrate.quad(lambda x: float(p_stat_d0(x, 1, 1, av)), e2[i], e2[i + 1])[0] for i in range(10)])
        chi2 = float(np.sum((cnt - len(x8) * exact) ** 2 / (len(x8) * exact)))
        assert chi2 < 30, (name, chi2)                                                       # 10 格，自由度 9
    assert S["g1_P0_D0"] == ["0.7500", "0.5000", "0.3183"] and S["g4_exponent"] == ["+1.00", "+0.00", "-0.50"]
    assert tol(p_stat_d0(0.0, 2, 2, 2), 1 / PI, 1e-12)
    assert S["g1_P0_D001"] == ["0.7350", "0.5000", "0.3191"] and S["g1_Pxi_D001"] == ["0.0771", "0.2500", "0.7343"], (S["g1_P0_D001"], S["g1_Pxi_D001"])
    for v in G1_WK:
        par = dict(w=v, k=v, alpha=2.0, D=0.01)
        xf, pp, pm = fp_cached(n=4000, **par)
        xt = np.array([0.0, 0.5, 0.9, 1.0, 1.1])
        assert np.allclose(p_stat(xt, **par), np.interp(xt, xf, pp + pm), rtol=2e-4, atol=2e-5)
        assert np.allclose(p_stat(xt, species="phi", **par), np.interp(xt, xf, pp), rtol=2e-4, atol=2e-5)
    # ---- R03：Hermite (A.1)–(A.5)、(7)(8)(10)
    assert np.allclose(hermite_orth(8), np.eye(9), atol=1e-10)
    assert max(hermite_eigen_resid(n) for n in range(12)) < 1e-9 and max(hermite_recur_resid(n) for n in range(12)) < 1e-9
    L = math.sqrt(D / k)
    assert S["L_base"] == "0.4472" and max(u_eigen_resid(n, L) for n in range(6)) < 1e-4
    z, wt = HE.hermegauss(60)
    for n in range(5):                                         # (10)：∫u_n ũ_m dx = L δ（x = L z）
        for m in range(5):
            val = L * np.sum(wt * he(n, z) * he(m, z)) / (math.sqrt(2 * PI) * math.factorial(m))
            assert abs(val - (L if n == m else 0.0)) < 1e-10
    assert S["orth_norm"] == ["2.5066", "2.5066", "5.0133", "15.0398", "60.1591"]
    assert tol(mehler_sum(*MEHLER_XYS, nmax=80), mehler_closed(*MEHLER_XYS), 1e-12) and S["mehler"] == _f4(mehler_closed(*MEHLER_XYS))
    # ---- R04：附錄 B（閉式 ＝ 時間序積分）、(B.7) 的 Hermite 級數 ＝ (24b)、(G.3) 部分和 ＝ FP
    for kd in ("B3", "B4", "B5", "B6"):
        for m in (0, 1, 3):
            for dt in (0.3, 0.7, 2.0):
                assert tol(bprop(kd, dt, m, **P), bprop_numeric(kd, dt, m, **P), 1e-9)
    for (y, x, tau) in ((0.3, 0.1, 0.5), (0.2, 0.2, 1.0), (-0.4, 0.3, 0.8)):
        assert tol(prop1_hermite(y, x, tau, **P), prop1_closed(y, x, tau, **P), 1e-9)
        assert not tol(prop1_hermite(y, x, tau, printed=True, **P), prop1_closed(y, x, tau, **P), 1e-2)
    assert S["vertex_w_over_L"] == "2.2361" and S["B3_m0_D1"] == "0.2325" and S["B4_m0_D1"] == "0.3167"
    assert S["coef"] == ["1.0000", "0.7454", "0.8333", "0.3727", "0.2083", "0.0665", "0.0248"]
    assert tol(stat_coeff(2, **P), w * w / (k * D) / (3 * 2), 1e-12) and tol(stat_coeff(4, **P), 5 / 24, 1e-12)
    assert S["partial_P0"] == ["0.8921", "0.1487", "0.7062", "0.3743", "0.5357", "0.4873"], S["partial_P0"]
    xf, pp, pm = fp_cached(**P)
    assert S["P0_series"] == "0.4873" and abs(np.interp(0.0, xf, pp + pm) - p_stat(0.0, **P)) < 1e-5
    xt = np.linspace(-1.6, 1.6, 9)
    assert np.allclose(p_stat(xt, **P), np.interp(xt, xf, pp + pm), rtol=1e-4, atol=1e-6)
    assert np.allclose(p_stat_partial(xt, 60, **P), p_stat(xt, **P), rtol=1e-9, atol=1e-12)
    par = dict(w=1.0, k=1.0, alpha=2.0, D=0.01)                 # 原文 Fig. 3(b)：只加到 n = 104 會發散，要約 300 階
    v104, v200, v300 = (p_stat(np.array([0.0, 1.0]), nmax=nm, **par) for nm in NMAX_TEST)
    assert abs(v104[0]) > 1e10 and abs(v200[0]) > 1e5 and np.allclose(v300, [0.5, 0.25], atol=1e-4)
    xg = np.linspace(-4, 4, 801)
    gphi = p_stat(xg, species="phi", **P)
    mass_phi, mass_phi_pr = np.trapz(gphi, xg), np.trapz(2 * gphi, xg)
    assert tol(mass_phi, 0.5, 1e-7) and tol(mass_phi_pr, 1.0, 1e-7)                       # (G.7) 照印的積分是 1（應為 ½）
    assert np.allclose(p_stat(xg[::40], species="phi", printed=True, **P), 2 * gphi[::40], rtol=1e-12)
    # ---- R05：動差（閉式 ＝ ODE ＝ 模擬）、(D.3)
    for t in (0.0, 0.5, 2.0, 7.0):
        for x0 in (0.0, 0.5, -0.5):
            sg, xm, sx, x2 = moments_ode(t, x0, **P)
            assert tol(xm, mean_x(t, x0, **P), 1e-9) and tol(sx, mean_sx(t, x0, **P), 1e-9) and tol(x2, mean_x2(t, x0, **P), 1e-9)
            assert tol(mean_x2(t, x0, **P), mean_x2_printed(t, x0, **P), 1e-12)
            assert tol(m1_phi(t, x0, **P), (xm + sx) / 2, 1e-9) and tol(m0_phi(t, a), (1 + sg) / 2, 1e-9)
    for t in (0.5, 3.0):                                       # Fig. 2：k = α = 1 的極限（穩定寫法 ＝ ODE）
        sg, xm, sx, x2 = moments_ode(t, 0.5, w=1, k=1, alpha=1, D=0)
        assert tol(m1_phi(t, 0.5, w=1, k=1, alpha=1, D=0), (xm + sx) / 2, 1e-9)
        assert tol(mean_x2(t, 0.5, w=1, k=1, alpha=1, D=0.7), moments_ode(t, 0.5, w=1, k=1, alpha=1, D=0.7)[3], 1e-9)
    ys = np.linspace(-6, 6, 24001)                             # (24b) 的零、一階動差 ＝ (26a)(26b)（對任何 τ）
    for tau in (0.3, 1.0):
        f = prop_24b(ys, 0.4, tau, **P)
        assert tol(np.trapz(f, ys), m0_phi(tau, a), 1e-9) and tol(np.trapz(ys * f, ys), m1_phi(tau, 0.4, **P), 1e-9)
    assert (S["m1phi_stat"], S["m2phi_stat"], S["x2_stat"], S["vel_stat"]) == ("0.1667", "0.2667", "0.5333", "0.6667")
    assert tol(vel_phi(40.0, 0.5, **P), vel_phi_stat(**P), 1e-12) and tol(vel_phi(0.0, 0.5, **P), w - k * 0.5, 1e-12)
    assert tol(m1_phi(40.0, 0.5, **P), m1_phi_stat(**P), 1e-12) and tol(mean_x2(40.0, 0.5, **P), x2_stat(**P), 1e-12)
    xb, sb = mc_at("base", 6.0)
    n = len(xb)
    for val, ex in ((xb * (sb > 0), m1_phi_stat(**P)), (xb ** 2, x2_stat(**P)), ((sb > 0).astype(float), 0.5)):
        assert abs(val.mean() - ex) < 4 * val.std() / math.sqrt(n)
    assert abs(float(S["mc_base"]["vel"]) - vel_phi_stat(**P)) < 0.02
    assert S["mc_base"] == dict(m1phi="0.1616", x2="0.5289", vel="0.6773"), S["mc_base"]
    x1, s1 = mc_at("base", 1.0)
    assert abs(x1.mean() - mean_x(1.0, 0.0, **P)) < 4 * x1.std() / math.sqrt(n)
    assert S["fig2_ratio_stat"] == "0.5000" and tol(m1_phi(60, 0.5, w=1, k=1, alpha=1, D=0) / m0_phi(60, 1), 0.5, 1e-9)
    assert S["msd_stat_figC1"] == ["1.4500", "1.2667"]
    edges = np.linspace(-2, 2, 21)                             # R02 用的主例直方圖 vs (G.3)
    cnt = np.histogram(xb, edges)[0]
    xg = np.linspace(-2, 2, 401)
    gg = p_stat(xg, **P)
    ex = np.array([np.trapz(gg[20 * i:20 * i + 21], xg[20 * i:20 * i + 21]) for i in range(20)])
    assert float(np.sum((cnt - n * ex) ** 2 / (n * ex))) < 45
    # ---- R06：熵產生（(38) ＝ (36)＋(27) ＝ FP 的 (36) 積分 ＝ Schnakenberg 分解）
    for par in (P, dict(w=0.7, k=0.4, alpha=1.3, D=0.5), dict(w=2.0, k=2.0, alpha=2.0, D=0.01), dict(w=1.0, k=1.0, alpha=2.0, D=0.01),
                dict(w=0.5, k=0.5, alpha=2.0, D=0.01)):
        nn = 2000 if par["D"] > 0.1 else 4000
        loc, sch = epr_fp(n=nn, **par)
        ex = epr_total(**par)
        assert tol(epr_from_moments(**par), ex, 1e-12) and abs(loc - ex) < 2e-4 * ex and abs(sch - ex) < 2e-4 * ex, (par, loc, sch, ex)
    assert S["epr_base"] == "3.3333" and S["epr_parts"] == ["2.8286", "0.5048"]
    assert S["epr_fig3"] == ["200.00", "66.67", "20.00"] and S["epr_free"] == "100.00"
    assert tol(epr_total(w=1.3, k=1e-9, alpha=0.8, D=0.4), epr_free(1.3, 0.4), 1e-8) and epr_total(w=1, k=1, alpha=0, D=0.2) == 0
    assert S["sigma_fig3b"] == ["99.00", "-1.00"] and S["sigma_neg"] == ["0.9000", "1.1000"]
    assert tol(sigma_phi(1.0, 1, 1, 0.01), -1.0) and tol(sigma_psi(0.4, 1, 1, 0.2), sigma_phi(-0.4, 1, 1, 0.2))
    assert S["logratio_34"] == "0.0690" and abs(logratio_24b(*LR_XY, 1e-6, **P) - logratio_34(*LR_XY, w, k, D)) < 1e-3
    for (x, y) in ((0.3, 0.3001), (-0.5, -0.5002), (1.2, 1.2001)):                       # (34) ＝ (24b) 的對數比（|y − x| 小）
        assert abs(logratio_24b(x, y, 1e-7, **P) - logratio_34(x, y, w, k, D)) < 1e-6
    # ---- R07：沿軌跡的對數比（中點力）＝ 轉向估計 (αw/D)⟨σx⟩ ＝ (38)；α = 0 → 0
    m_s, m_se, m_fl = mc_epr_rates("epr")
    assert abs(m_s - epr_total(**P)) < 4 * m_se and abs(m_fl - epr_total(**P)) < 4 * m_se
    assert tol(a * w / D * (w / (k + a)), epr_total(**P), 1e-12) and S["sx_stat"] == "0.3333"
    z_s, z_se, z_fl = mc_epr_rates("epr0")
    assert abs(z_s) < 4 * z_se and z_fl == 0.0
    assert S["mc_epr"] == ("3.340", "0.017", "3.344") and S["mc_epr0"] == ("0.0004", "0.0011"), (S["mc_epr"], S["mc_epr0"])
    tr = trajectory(**P)
    assert len(tr["t"]) == 801 and f"{tr['S'][-1] / 8:.3f}" == "3.087" and int(np.sum(np.diff(tr["s"]) != 0)) == 11
    tr0 = trajectory(**dict(P, alpha=0.0))                     # α = 0：S ＝ −ΔU/D（U = kx²/2 − wx），有界 → 速率 → 0
    U = lambda zz: k * zz * zz / 2 - w * zz
    assert tol(tr0["S"][-1], -(U(tr0["x"][-1]) - U(tr0["x"][0])) / D, 1e-9) and f"{tr0['S'][-1]:.4f}" == "2.4965"
    assert S["traj"] == dict(rate="3.087", flips=11, S0="2.4965", rate0="0.3121")
    # ---- R08：筆誤
    assert S["factor"] == ("0.2325", "0.1165") and tol(two_time_factor(1, 1, 2), math.exp(-1) - math.exp(-2), 1e-14)
    t, tp = TT
    assert tol(xx_ode(t, tp, 0.0, **P), xx_two_time(t, tp, 0.0, **P), 1e-9)
    for (tt, ttp, x0) in ((1.5, 0.5, 0.5), (3.0, 1.0, -0.3)):
        assert tol(xx_ode(tt, ttp, x0, **P), xx_two_time(tt, ttp, x0, **P), 1e-9)
        assert not tol(xx_ode(tt, ttp, x0, **P), xx_two_time(tt, ttp, x0, printed=True, **P), 1e-3)
    assert S["xx"] == ("0.2737", "0.2350") and S["xx_mc"] == ("0.2679", "0.0039"), S["xx_mc"]
    se = float(S["xx_mc"][1])
    assert abs(float(S["xx_mc"][0]) - xx_two_time(t, tp, 0.0, **P)) < 2 * se
    assert abs(float(S["xx_mc"][0]) - xx_two_time(t, tp, 0.0, printed=True, **P)) > 8 * se
    assert S["B_m1_07"] == [("0.1241", "0.2500"), ("0.1453", "0.0000")]
    assert S["prop1_check"] == ("0.4214", "0.4214", "1.4594")
    ratios = [float(r[1]) for r in S["c24_relerr"]]
    fixed = [float(r[2]) for r in S["c24_relerr"]]
    assert 9 < ratios[1] / ratios[2] < 11 and 900 < fixed[1] / fixed[2] < 1100                # 照印 ∝ √τ；補上 OU 因子後 ∝ τ^{3/2}
    assert S["c24_relerr"][1] == ("1e-04", "1.27e-02", "6.32e-07"), S["c24_relerr"]
    assert prop_24c(0.31, 0.3, 1e-4, w=0.0, k=1.0, alpha=0.0, D=0.2) == heat_kernel(0.31, 0.3, 1e-4, 0.2)    # w = α = 0：(24c) 只剩熱核
    for tau in (1e-4, 1e-6):                                   # (24f)：同樣少了 OU 因子 → 相對誤差 ∝ √τ（不是 O(τ)）
        y = 0.5 + math.sqrt(tau)
        e = float(prop_24f(y, 0.5, tau, **P) / prop_24e(y, 0.5, tau, **P) - 1)
        assert 0.5 < abs(e) / math.sqrt(tau) < 2
    assert abs(logratio_33(0.3, 0.32, 1e-6, **P) + k * (0.32 ** 2 - 0.3 ** 2) / (2 * D)) < 1e-6 and abs(logratio_33(0.3, 0.3, 1e-6, **P)) < 1e-6
    g = S["gen35"]
    assert g["exact"] == g["right"] == g["printed_dy"] == "1.4500" == f"{float(sigma_phi(0.3, w, k, D)):.4f}" and g["printed"] == "-3.4500", g
    ftest = lambda zz: np.sin(zz) + 0.5 * zz * zz
    ex35 = gen_test(ftest, 0.3, "exact", tau=1e-6, **P)
    assert abs(ex35 - gen_test(ftest, 0.3, "right", **P)) < 1e-4
    assert abs(ex35 - gen_test(ftest, 0.3, "printed_dy", **P) - k * float(ftest(np.array([0.3]))[0])) < 1e-4   # 照印只少 +kδ
    assert abs(ex35 - gen_test(ftest, 0.3, "printed", **P)) > 1.0
    assert g["24c"] == "2.5000" and S["epr_24c"] == "2.3333" and tol(epr_from_24c(**P), epr_total(**P) - k, 1e-12)
    # ---- SageMath（codes/sage_check/rnt_sage.py → rnt_sage.json）
    sj = _sage_json()
    if sj is not None:
        for key in ("C2_ok", "C3_ok", "26b_ok", "27b_ok", "27c_ok", "C4_ok", "F3_factor_right_ok", "B3_corrected_ok", "B4_corrected_ok",
                    "B5_ok", "B6_ok", "G4_stationary_ok", "G4_zero_current_ok", "A3_ok", "A4_ok", "eigen_7_8_ok", "shift_un_ok", "A5_ok",
                    "eq38_ok", "sigma_min_ok"):
            assert sj[key] is True, key
        assert sj["F3_factor_printed_ok"] is False and sj["B3_printed_ok"] is False and sj["B4_printed_ok"] is False
        nm = sj["num"]
        P1 = dict(w=1.0, k=1.0, alpha=2.0, D=0.2)
        assert tol(nm["C2"], mean_x(1.0, 0.5, **P1), 1e-12) and tol(nm["C3"], mean_x2(1.0, 0.5, **P1), 1e-12)
        assert tol(nm["26b"], m1_phi(1.0, 0.5, **P1), 1e-12) and tol(nm["sx"], mean_sx(1.0, 0.5, **P1), 1e-12)
        assert tol(nm["F3_factor_right"], two_time_factor(1, 1, 2), 1e-12) and tol(nm["F3_factor_printed"], two_time_factor(1, 1, 2, True), 1e-12)
        assert tol(nm["xx_t6_tp5"], xx_two_time(6, 5, 0.0, **P1), 1e-12) and tol(nm["xx_t6_tp5_printed"], xx_two_time(6, 5, 0.0, True, **P1), 1e-12)
        for kd in ("B3", "B4", "B5", "B6"):
            assert tol(nm["B"][kd], bprop(kd, 0.7, 1, **P1), 1e-12)
        assert tol(nm["eq38_base"], epr_total(**P1), 1e-12) and set(sj["G4_norm"].values()) == {"1"}
        assert sj["G4_P0_alpha2"] == "1/2" and sj["G4_P0_alpha4"] == "3/4"
        assert all(sj["A2_orth"][i][j] == ("1" if i == j else "0") for i in range(6) for j in range(6))
        assert sj["He"] == ["1", "x", "x^2 - 1", "x^3 - 3*x", "x^4 - 6*x^2 + 3"]
    return sj is not None


if __name__ == "__main__":
    import sys
    import time
    import warnings
    sys.stdout.reconfigure(encoding="utf-8")
    warnings.simplefilter("ignore")
    if "--summary" in sys.argv:
        for kk, vv in summary().items():
            print(kk, vv)
        sys.exit(0)
    t0 = time.time()
    sage = check()
    print(f"rnt（跑-轉粒子）：電報方程極限（閉式＝walk_var＝模擬）、(G.4)（歸一化＝穩態方程＝直方圖）、(G.3)(G.7)（mpmath Hermite 級數＝有限體積 FP）、"
          f"Hermite (A.2)–(A.5)、附錄 B（閉式＝時間序積分）、(B.7) 級數＝(24b)、動差（閉式＝ODE＝模擬）、"
          f"熵產生（(38)＝(36)＝FP＝Schnakenberg＝軌跡對數比＝轉向估計）、筆誤（(B.3)(B.4)、(F.3)、(24c)(24f)、(35)、(G.7)）的數值"
          f"{'、SageMath 對照（rnt_sage.json）' if sage else '（Sage 未對照：找不到 rnt_sage.json）'}全部驗證通過（{time.time() - t0:.1f} 秒）")
