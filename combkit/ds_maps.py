# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_maps.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_maps.py —— Lynch《Dynamical Systems with Applications using Python》離散動力系統（第 13、14、15、17 章共用；別名 D13）
（純 Python＋numpy／sympy／mpmath；numba 可有可無（沒有 numba 時第 14 章慢約 100 倍）；不 import manim。第 13 章的基礎代理人建立，之後各章往下加一節，不要改前面的節。）

第 13 章：線性離散系統（書 pp. 327–346；公式與書上錯誤見 ref\md\ch13_formulas.md，計畫見 notes\plan_ch13.md）

一階、二階遞迴
    iterate(f, x0, n) -> list          x_{k+1} = f(x_k) 的 [x_0, …, x_n]（Fraction 進、Fraction 出）
    rec1(m, c, x0, n) -> list          x_{k+1} = m x_k + c（式 13.2）直接迭代
    rec1_closed(m, c, x0, n)           定理 1 的閉式（第二法）
    rec1_fixed(m, c)                   平衡點 c/(1−m)（m ≠ 1）
    rec2(p, q, x0, x1, n, g=None)      x_{k+2} = p x_{k+1} + q x_k + g(k) 直接迭代 -> list
    char2(a, b, c) -> (λ1, λ2)         aλ² − bλ − c = 0 的兩根（式 13.4），|大|的在前；複數時 Im λ1 > 0
    solve2(a, b, c, x0, x1) -> dict    定理 2：kind（"distinct"／"repeated"／"complex"）、lam (λ1, λ2)、k (k1, k2)；repeated 時 k = (k3, k4)；
                                       f(n) 閉式（回傳實數）；complex 時另有 r、theta、A、B（r^n(A cos nθ + B sin nθ)）
    fib(n)、binet(n)                   Fibonacci（F_1 = F_2 = 1）的整數、Binet 公式（第二法）；PHI
    income(alpha, beta, G, I0, I1, n)  例 13.3 的模型直接走 S、P、I：S_{k+1} = αI_k、P_{k+1} = β(S_{k+1} − S_k)、I = S + P + G -> list
    forced3(n)                         習題 13.2(e)(iii) 的正確閉式（f(n) = e^n）；book_forced3(n) 書上印的（已知是錯的）

Leslie 模型（b = (b_1…b_n)、c = (c_1…c_{n−1})；都可以給 Fraction 或浮點）
    leslie(b, c) -> ndarray            n×n 浮點 Leslie 矩陣；leslie_frac(b, c) -> list[list[Fraction]]
    pop_run(L, X0, K) -> (K+1, n)      直接迭代 X^{(k)}（numba 有就用）；pop_exact(L, X0, K) -> list[list[Fraction]]（只回傳第 K 步用 pop_exact(...)[-1]）
    shares(X) -> 同形                  每列除以總和（比例）
    leslie_poly(b, c) -> list          特徵多項式係數 [1, −b_1, −b_2c_1, −b_3c_1c_2, …]（λ^n 起）；poly_eval(coef, x)
    euler_p(b, c, lam)                 習題 13.6 的 p(λ) = b_1/λ + b_2c_1/λ² + …；net_rate(b, c) 淨繁殖率 R = p(1)
    dominant(M) -> dict                numpy 特徵值：eig（依 |λ| 由大到小）、lam（實數）、vec（比例和為 1）、lam2（第二大）、ratio |λ2|/λ1、strict（嚴格主導？）
    power_lam(M, X0=None, steps=4000)  冪法（直接迭代，第二法）-> (λ, 比例向量)
    stable_vec(b, c, lam)              閉式 (1, c_1/λ, c_1c_2/λ², …) 比例和為 1（第三法）
    positive_root(b, c)                二分法解 p(λ) = 1（第四法）
    cycle_gcd(b, c=None)               能生的年齡類 {i : b_i > 0，且 c_1…c_{i−1} > 0} 的 gcd：1 ＝有嚴格主導，k > 1 ＝週期 k（非書上）
    harvest(L, d) -> M                 M = (I − D)L（式 13.6）；d 是長度 n 的比例；**先生、再老一格、再捕**（§ 下面的約定）
    sustain_lhs(b, c, d)               式 (13.7) 更正版的左邊：(1−d_1)(b_1 + b_2c_1(1−d_2) + … + b_n c_1…c_{n−1}(1−d_2)…(1−d_n))
    sustain_printed(b, c, d)           書上印的左邊（b_2 項與最後一項多乘 1−d_1）
    sustain_vec(b, c, d)               λ = 1 的特徵向量（p. 339）比例和為 1；policy_d(L_b, L_c, kind) 解策略：kind "uniform"、1、2、3…（只捕第 i 類）-> list d 或 None（無解）
    catch(L, d, X) -> dict             X 是捕完後的分布：before = LX、killed = DLX、total、share = 捕走／捕前總數、per_left = 捕走／X 的總數
    run_policy(L, d, X0, K) -> dict    直接迭代：left (K+1, n) 捕完後、killed (K+1,)（killed[0] = 0）

**收穫的約定（全章固定）**：一期＝一個年齡類的長度。X 是**上一次捕完**的分布；這一期先生、再老一格（LX），到期末才捕（DLX），留下 (I − D)LX。
書上說 X 是「捕之前」的分布，但它的式子都是上面這個順序。d_i 是**剛進入第 i 類**的比例（d_1 是新生的）。

畫面數字
    card_values(part=None) -> dict     每幕要的全部數字；part：bank、firstorder、euler、carpet、roots、fibo、exer2、income、force、bird、theorem、human、beetle、fish、pfun、insect、ex9、ex10、ledger
                                       key 全表在 ref\md\ch13_formulas.md 最後一節。
    check()                            全部驗證；`python utils/ds_maps.py` 印「ds_maps 全部驗證通過」

第 14 章：非線性離散系統（書 pp. 347–384；公式與書上錯誤見 ref\md\ch14_formulas.md，計畫見 notes\plan_ch14.md；場景別名 D14）

一維映射（numba 核心；kind："logistic"、"tent"、"gauss"（p=β，q=α）、"gauss_a"（p=α，q=β）、"blood"（p=a）、"day"（p=B）、"sine"）
    orbit1(kind, p, x0, n, skip=0, q=0.0) -> (n+1,)   丟 skip 步後的軌道（迭代次數等間隔）
    bif_points(kind, ps, x0=.1, skip=500, keep=50, q=0.0) -> (P, X)   分岔圖的扁平陣列：每個參數都從 x0 重新開始（書上的 first iterative method）
    lyap1(kind, p, x0=.1, n=50000, skip=0, q=0.0)   切線法（定義 14.3）；lyap1_fd(kind, p, x0, n, skip, q, d0=1e-9, every=5) 有限差分（第二法）；lyap_curve(mus, x0, n, skip, kind, q) -> 陣列
    period_of(o, tol=1e-6, nmax=64)   序列的最小週期，0 ＝ nmax 內不週期；cycle_mult(kind, p, x0, per, skip, q) 穩定週期 per 的倍率
帳篷（**μ = 2 一律用 Fraction：浮點第 55 步變 0**）
    tent(x, mu=2)、tent_orbit(x0, mu, n) -> list；tent_cycle(x0, mu) -> (前段, 週期)；tent_kinks(mu, N) -> (xs, ys) T^N 的折點；tent_fixed(mu, N)、tent_period(mu, N) 精確的不動點、最小週期 N 的點（Fraction）
    prime_count(N)、moebius_count(N)   μ = 2 的週期 N 點數（書上的遞迴、Möbius）；float_collapse(x0)；prog14a(x0, n)（Program 14a 照原樣）；tent_bands(mu) 吸引區間端點 c1…c4；fold_frames(K, n, per) -> (F, n, 2)（FoldBar）
logistic
    logistic(x, mu)、log_cycle2(mu)、mult_fix(mu) = 2 − μ、mult_2(mu) = 4 + 2μ − μ²；log_path(n=60) -> dict(mu, mult (N,2))：三段的倍率路徑，μ 只在每段內等間隔
    feig_bk(kmax) -> list[mpf] 失穩點（牛頓法，50 位）；feig_sk(kmax) 超穩定（第二法）；ratios(seq)、feig_limit(seq)；period3(target) -> (μ, x)：(f³)′ = target（1、−1、0）
    intermit(mu, x0, n, skip, tol) -> dict(lam, burst, frac, n_lam)；intermit_series(mu, x0, n, skip, tol) -> dict(x, spans)
高斯、應用
    gauss(x, alpha, beta)（向量化）、gauss_fixed(alpha, beta)、gauss_slope(x, alpha)、gauss_pd(alpha) -> (β1, β2)：主枝倍率 −1、gauss_path(alpha, betas) -> (N,2)
    blood(c, a)、blood_fixed(a) -> list[(c, 倍率)]；day_fixed(B) -> (k, 倍率)；neuro_f(p)、neuro_fixed()、neuro_eig(p)；ikeda(E)、ikeda_inv(E)、ikeda_orbit(n, skip) -> (P, h1, h2)；infl_map(U, I, b)、infl_fixed()、infl_eig(b)
    BLOOD、DAY、NEURO、IKEDA（非書上）、INFL：參數
Hénon
    henon_orbit(alpha, beta, x0=.1, y0=0, n=10000, skip=0) -> (n+1, 2)（逃走回傳 nan）；henon_fixed(alpha, beta)、henon_J(alpha, beta, x)、henon_eig(alpha, beta, x)、henon_a1(beta)、henon_a2(beta)、henon_cycle2(alpha, beta)
    henon_qr(alpha, beta, x0, y0, n, skip) -> (h1, h2)；henon_fd(…) 有限差分；prog14e(steps=490)（Program 14e 照原樣）；henon_bif_points(alphas, beta, x0, y0, skip, keep) -> (P, X)；henon_square(alpha, beta, k, n) -> (k+1, 4n, 2)（FrameCurve）、polygon_area(q)
    ex7_map(x, y)、ex7_inv(x, y)（Fraction 就是精確的）、ex7_cycle()
畫面數字
    card14(part) -> dict（＝ card_values(part)[part]）：tent、exact、periods、tentbif、logistic、ex5、cascade、universal、window、intermit、lyap、density、gauss、bistable、blood、dayk、henon、square、hperiod、coexist、attract、ex7、ikeda、neuro、infl；key 全表在 ref\md\ch14_formulas.md §8。card_values() 不給 part 只回傳第 13 章。
    check14()   第 14 章全部驗證（check() 也跑它）

第 15 章：複數迭代映射（書 pp. 385–401；公式與書上錯誤見 ref\md\ch15_formulas.md，計畫見 notes\plan_ch15.md；場景別名 D15，`from utils import ds_maps as D15`）

**「摺點」**＝z = 0（f_c′(0) = 0；英文也叫 critical point，和第 3 章起的 critical point（平衡點）是兩回事）。**倍率**＝導數（第 13、14 章的盤子）。
參數 c 一律 Python complex；J(a, b) 的 c = a + ib。z_{1,1} 是主值根號的 (1 + √(1−4c))/2：它永遠不吸引，吸引的是 z_{1,2}。
不動點、週期區
    fc(z, c)、fix_points(c) -> (z11, z12)、fix_mult(c) -> (2z11, 2z12)、stable_mult(c) = 1 − √(1−4c)、c_of_mu(μ) = μ/2 − μ²/4（式 15.6；也是 logistic 的 μ 換到 c）、in_cardioid(c)、in_cardioid_q(x, y)（第二法）
    cycle2(c) -> (z21, z22)、mult2(c) = 4 + 4c、c2_of_mu(μ) = μ/4 − 1；mult3_coef(c)、mult3(c) -> (小, 大)、c3_of_mu(m) -> 三個 c（非書上：m² − 8(c+2)m + 64(c³+2c²+c+1) = 0）、p3_centers() -> [實根, 上, 下]
    cardioid(n) (n,2)、disc2(n) (n,2)、p3_curves(n) -> [飛機, 上, 下]（各 (n,2)）、shape_area(P)
軌道
    esc_time(c, z0=0, N=200000, R=2.0) -> 第一個 |z_n| > R 的 n（−1 沒逃）；orbit(c, z0, n) complex 陣列；orbit_mp(c, z0, n, dps)、esc_mp(c, N, dps)（高精度，c 是字串對）；attract_period(c, burn, tol) -> (週期, 點, 倍率)；qcycle_mult(c, z0, per)；pi_count(eps)
格點與圖（全部是像素中心、第 0 列在上）
    esc_grid(mode, box, W, H, N, R, c, d) -> (E, S)：mode 見 ESC_MODES（mandel、julia、multi、neg、shift0、shift1、cubic），E 是逃逸步數（−1 沒逃），S 是平滑步數
    frac_spec(kind, box, W, H, N, R=8.0, c=0j, d=2, upto=None, coef=None) -> dict：一張圖的描述，交給 DD.FracImage；frac_data(spec) -> (E, S)；kind 另有 "newton"（coef）、"prog15d"；upto = n 畫 K_n
    k_components(c, n, box, W, R)（K_n 的塊數，格點，到 n = 7 準）；mset_area(W, H, N)（數像素，往大偏）
反向迭代
    book_inverse(w, c) -> (根 1, 根 2)（書上的演算法）；inverse_points(c, n, seed, z0=None) -> (n,2)（Program 15a）；inverse_tree(c, depth) -> 每層全部的根；near_counts(c, P, delta, m, N, R) -> (n,2) 周圍逃走／沒逃的個數；j_coverage(c, P, W, box, N) -> (比例, 邊界像素數)；periodic_points(c, per) -> f^per 的不動點（牛頓法，含吸引的那個）；qcycle_mult(c, z0, per) 倍率 Π 2z_k
書上的程式（修掉印錯的變數名）
    prog15b(c, im_w, im_h, max_abs_z, max_iter)、prog15c(h, w, max_iter)、prog15d(width) -> (步數, 最後的 z)
牛頓法
    COEF_Z3、COEF_EX10、ROOTS_Z3；newton_map(z, coef)、newton_slope(z, coef) = p p″/p′²、newton_roots(coef)、newton_grid(coef, box, W, H, N, tol) -> (R, T)（R 是根的編號，−1 沒收斂）；n3_preimages(z) -> (…,3)、n3_tree(depth)、n3_near_roots(P, delta, m)
習題
    ex4_fixed() -> list、ex4_map(z)、shift_fix(c)、shift_cyc(c)、shift_orbit(c, z0, n)（z² − 2z + c）
畫面數字
    card15(part) -> dict（＝ card_values(part)[part]）：zsquare、inverse、dust、mset、shadow、newton；key 全表在 ref\md\ch15_formulas.md §8。
    check15()   第 15 章全部驗證（check() 也跑它）

第 17 章：碎形與多重碎形（書 pp. 433–470、解答 pp. 638–639；公式與書上錯誤見 ref\md\ch17_formulas.md，計畫見 notes\plan_ch17.md；場景別名 D17，`from utils import ds_maps as D17`）

**精確的用 Fraction**（Cantor 區間、三進位、面積、Pascal）；曲線是 complex 點列（c2xy(z) 轉 (n,2)）；盒計數、多重碎形用 numpy。像素與盒計數都是**數值佐證**，不是證明。
Cantor 集
    cantor_intervals(k, keep="cantor") -> [(a, b), …]（Fraction）；keep="ex1a" 是習題 17.1(a)（留 [0,1/5]、[2/5,3/5]、[4/5,1]），或自己給 ((a,b), …)
    ternary_book(x, n) -> (數字, 每步乘 3 後的分子)（p. 435 的演算法）；ternary_period(x) -> (前段, 循環節)；in_cantor(x, keep)（精確；沿反函數走）；cantor_fn(x)（0、2 換成 0、1 讀成二進位；非書上）
    ex6_sets(n)、ex6_f(x)：習題 17.6 的 S_n（Fraction 區間）與映射
Koch 曲線、Koch 方形、雪花、Lévy（MOTIFS：koch、square、levy；角度逆時針為正）
    motif_curve(k, motif="koch", z0=0, z1=1) -> complex (段數^k+1,)；prog17a(k=6) -> (x, y)（Program 17a 照原樣）
    island(k, motif="square", sides=4, inward=False) -> 閉折線 complex（逆時針，不重複起點）：sides=4 Koch 方形（單位正方形）、sides=3 雪花（邊長 1）；inward=True 往裡長
    shoelace(z) 有號面積；winding(z, X, Y) 繞數（int 陣列，同 X 的形）；lattice_cells(k, box) 邊長 3^{-k} 的格子中心 (X, Y, h)
    koch_square_area(k)（書上的級數，Fraction；= 2 − (5/9)^k）、snow_area(k)（÷ √3/4；= 8/5 − (3/5)(4/9)^k）
Sierpiński、Pascal、地毯、IFS
    SIER_V（Program 17b 的頂點 0、2+2√3i、4）；prog17b(iterates=50000, seed=17) -> (x, y)（照原樣，random 模組）；chaos_game(n, seed, z0, V) -> (n+1, 2)；sier_maps(V)
    sier_depth(P, m, V, tol) -> bool（在第 m 階的三角形裡？重心座標法）；sier_triangles(k) -> (3^k, 3) complex；tri_dist(z, V) 到實心三角形的距離
    pascal(rows)、pascal_cells(rows) -> (m,2) 奇數的位置 (k − n/2, −n)（Lucas）；carpet_squares(k) -> [(x0, y0, 邊長)]（Fraction）
    FERN_BOOK（Program 17c 的四個映射：(矩陣, 平移)）、FERN_STD（文獻（未驗證）常見的係數）、FERN_P；ifs_points(maps, probs, n, seed, z0, skip) -> (n, 2)；ifs_norms(maps) -> [(σ1, σ2, det)]；prog17c(num_points, seed) -> (300×300 陣列, (cx 最小, 最大, cy 最小, 最大))
維數與盒計數
    sim_dim(N, l)（定義 17.3）、moran_dim(ratios)（Σ r^D = 1，第二法）；DIM_ROWS
    box_counts(P, inv, origin, unit) -> 每個 l = unit/inv 的非空格數；box_cells(P, l, origin) -> 非空格的左下角 (m,2)；densify(z, h) 折線補點；loglog_fit(inv, N) -> (斜率, 截距, r)；local_slopes(inv, N)；split_runs(P, nmax=2000)
    TABLE171、TABLE172（書上的表與擬合）；henon17(n, skip, x0, y0, a=1.2, b=0.4)（例 17.3；= 第 14 章 Hénon 換座標 (αX, αY/β)）
    sfr_attractor(A=10, B=0.15, n, skip) -> (點 (n,2), h1, h2)（第 16 章的 SFR 映射，φ_L = 0；切向量法）；ky_dim(h1, h2) = 1 + h1/|h2|（Kaplan–Yorke，非書上）
多重碎形（比例都是 r 的自相似測度；EX4、EX7、EX8、EX9、FIG1717 是書上的權重）
    tau_c(q, p, r=1/3) = ln Σp^q / ln(1/r)；tau_eq(q, p, r)（式 17.3 二分法，比例可不等）；Dq_c(q, p, r)（q = 1 是 D1 = Σp ln p / Σp ln r）；alpha_c(q, p, r) -> (α, f)（α = −τ′、f = qα + τ）
    legendre(alphas, qs, taus)（數值 inf）；cascade_1d(k, p)、partition(k, p, q)（直接加 Z_q）；binom_spectrum(k, groups, r) -> (α_s, f_s)（書上的參數曲線；groups = ((p1, m1), (p2, m2))）
    spec_ends(groups, r) -> dict(amin, amax, f_amin, f_amax)（端點的 f 是那幾段自己的維數，不一定是 0）；multinom_count(k, n)（k!/∏n_i!）
    cascade_2d(level, p4) 圖 17.17 的影像測度（第 0 列在上）；coarse(M, j)；chhabra(M, qs, levels) -> (α(q), f(q))（式 17.7、17.8）；prog17d(p1, p2, k)（Program 17d，scipy.special.comb）
畫面數字
    card17(part) -> dict：cantor、koch、chaos、dim、box、tau、falpha；key 全表在 ref\md\ch17_formulas.md §8。
    check17()   第 17 章全部驗證（check() 也跑它）

後面的章：往下加一節（標題照這個寫），共用 iterate；check() 分節（check13、check14、check15…），card_values 的 part 加新的名字即可。
"""
import cmath
import math
import sys
from fractions import Fraction
from functools import reduce
from pathlib import Path

import numpy as np

if __name__ == "__main__":                 # numba 的快取記下模組名（場景 import 時是 utils.ds_maps）；直接執行本檔時也要找得到它
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

try:
    from numba import njit
    HAS_NUMBA = True
except ImportError:                       # numba 可有可無
    HAS_NUMBA = False

    def njit(f=None, **kw):
        return f if f is not None else (lambda g: g)

PHI = (1 + math.sqrt(5)) / 2


# ---------------------------------------------------------------- 工具
def _fr(v):
    """浮點用十進位字串轉 Fraction（0.3 → 3/10），不是二進位展開。"""
    if isinstance(v, Fraction):
        return v
    if isinstance(v, int):
        return Fraction(v)
    return Fraction(str(v))


def _prod(xs):
    return reduce(lambda p, q: p * q, xs, 1)


# ---------------------------------------------------------------- 一階、二階遞迴（13.1 節）
def iterate(f, x0, n):
    out = [x0]
    for _ in range(n):
        out.append(f(out[-1]))
    return out


def rec1(m, c, x0, n):
    return iterate(lambda x: m * x + c, x0, n)


def rec1_closed(m, c, x0, n):
    """定理 1：m ≠ 1 時 m^n x0 + (m^n − 1)/(m − 1) c；m = 1 時 x0 + nc。"""
    if m == 1:
        return x0 + n * c
    return m ** n * x0 + (m ** n - 1) * c / (m - 1)


def rec1_fixed(m, c):
    return c / (1 - m)


def rec2(p, q, x0, x1, n, g=None):
    out = [x0, x1]
    for k in range(n - 1):
        out.append(p * out[-1] + q * out[-2] + (g(k) if g is not None else 0))
    return out


def char2(a, b, c):
    d = cmath.sqrt(b * b + 4 * a * c)
    r1, r2 = (b + d) / (2 * a), (b - d) / (2 * a)
    if abs(r1.imag) < 1e-14:
        r1, r2 = r1.real, r2.real
        return (r1, r2) if abs(r1) >= abs(r2) else (r2, r1)
    return (r1, r2) if r1.imag > 0 else (r2, r1)


def solve2(a, b, c, x0, x1):
    """定理 2。解 a x_{n+2} = b x_{n+1} + c x_n。"""
    l1, l2 = char2(a, b, c)
    disc = b * b + 4 * a * c
    if abs(disc) < 1e-12:
        k3 = x0
        k4 = x1 / l1 - x0
        return dict(kind="repeated", lam=(l1, l1), k=(k3, k4), f=lambda n: (k3 + k4 * n) * l1 ** n)
    k1 = (x1 - l2 * x0) / (l1 - l2)
    k2 = x0 - k1
    out = dict(kind="complex" if disc < 0 else "distinct", lam=(l1, l2), k=(k1, k2))
    if disc < 0:
        r, th = abs(l1), cmath.phase(l1)
        A, B = (k1 + k2).real, (1j * (k1 - k2)).real
        out.update(r=r, theta=th, A=A, B=B, f=lambda n: r ** n * (A * math.cos(n * th) + B * math.sin(n * th)))
    else:
        out["f"] = lambda n: k1 * l1 ** n + k2 * l2 ** n
    return out


def fib(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def binet(n):
    return (PHI ** n - (-1 / PHI) ** n) / math.sqrt(5)


def income(alpha, beta, G, I0, I1, n):
    """例 13.3 的假設直接走：回傳 [I_0, …, I_n]。"""
    Is = [I0, I1]
    S = alpha * I0                      # S_1
    for _ in range(n - 1):
        S1 = alpha * Is[-1]
        P1 = beta * (S1 - S)
        Is.append(S1 + P1 + G)
        S = S1
    return Is


def forced3(n):
    """x_{n+2} = x_{n+1} + 2x_n − e^n，x_0 = 2、x_1 = 3 的正確解。"""
    e = math.e
    A = -1 / ((e - 2) * (e + 1))
    a = (5 * e - 9) / (3 * (e - 2))
    b = e / (3 * (e + 1))
    return a * 2.0 ** n + b * (-1.0) ** n + A * e ** n


def book_forced3(n):
    """解答 13.2(e)(iii) 印的式子：等於齊次解＋e^n·h(n)，h 解 f = 1、h(0) = h(1) = 0：把 e^n 當常數了。"""
    e = math.e
    return (-1.0) ** n / 3 + 5 / 3 * 2.0 ** n - e ** n * (-1.0) ** n / 6 - e ** n * 2.0 ** n / 3 + e ** n / 2


# ---------------------------------------------------------------- Leslie 模型（13.2 節）
def leslie(b, c):
    n = len(b)
    L = np.zeros((n, n))
    L[0, :] = [float(v) for v in b]
    for i, v in enumerate(c):
        L[i + 1, i] = float(v)
    return L


def leslie_frac(b, c):
    n = len(b)
    L = [[Fraction(0)] * n for _ in range(n)]
    L[0] = [_fr(v) for v in b]
    for i, v in enumerate(c):
        L[i + 1][i] = _fr(v)
    return L


@njit
def _run(L, x, K):
    n = x.shape[0]
    out = np.zeros((K + 1, n))
    out[0] = x
    for k in range(K):
        out[k + 1] = L @ out[k]
    return out


def pop_run(L, X0, K):
    return _run(np.asarray(L, float), np.asarray(X0, float), int(K))


def pop_exact(L, X0, K):
    out = [[_fr(v) for v in X0]]
    for _ in range(K):
        x = out[-1]
        out.append([sum(a * q for a, q in zip(row, x)) for row in L])
    return out


def shares(X):
    X = np.asarray(X, float)
    return X / X.sum(axis=-1, keepdims=True)


def leslie_poly(b, c):
    b, c = [_fr(v) for v in b], [_fr(v) for v in c]
    out = [Fraction(1)]
    p = Fraction(1)
    for i, bi in enumerate(b):
        out.append(-bi * p)
        if i < len(c):
            p *= c[i]
    return out


def poly_eval(coef, x):
    v = 0
    for a in coef:
        v = v * x + a
    return v


def euler_p(b, c, lam):
    s, p = 0, 1
    for i, bi in enumerate(b):
        s += bi * p / lam ** (i + 1)
        if i < len(c):
            p = p * c[i]
    return s


def net_rate(b, c):
    return euler_p(b, c, 1)


def dominant(M):
    M = np.asarray(M, float)
    e, V = np.linalg.eig(M)
    o = sorted(range(len(e)), key=lambda i: (-round(abs(e[i]), 10), -e[i].real))
    e, V = e[o], V[:, o]
    v = V[:, 0]
    v = (v / v.sum()).real
    a = np.abs(e)
    return dict(eig=e, lam=float(e[0].real), vec=v, lam2=e[1], ratio=float(a[1] / a[0]), strict=bool(a[1] < a[0] - 1e-9))


def power_lam(M, X0=None, steps=4000):
    M = np.asarray(M, float)
    x = np.ones(len(M)) if X0 is None else np.asarray(X0, float)
    x = x / x.sum()
    lam = 1.0
    for _ in range(steps):
        y = M @ x
        lam = y.sum()
        x = y / lam
    return float(lam), x


def stable_vec(b, c, lam):
    v, p = [1.0], 1.0
    for i, ci in enumerate(c):
        p = p * float(ci) / lam
        v.append(p)
    v = np.array(v)
    return v / v.sum()


def positive_root(b, c, tol=1e-13):
    b, c = [float(v) for v in b], [float(v) for v in c]
    lo, hi = 1e-9, 1.0
    while euler_p(b, c, hi) > 1:
        hi *= 2
    while hi - lo > tol:
        m = (lo + hi) / 2
        if euler_p(b, c, m) > 1:
            lo = m
        else:
            hi = m
    return (lo + hi) / 2


def cycle_gcd(b, c=None):
    idx, alive = [], True
    for i, bi in enumerate(b):
        if alive and bi > 0:
            idx.append(i + 1)
        if c is not None and i < len(c) and c[i] == 0:
            alive = False
    return reduce(math.gcd, idx)


# ---------------------------------------------------------------- 收穫（13.3 節）
def harvest(L, d):
    return np.diag(1 - np.asarray(d, float)) @ np.asarray(L, float)


def sustain_lhs(b, c, d):
    """式 (13.7) 的正確左邊（等於 1 − det(I − M)）。Fraction 進、Fraction 出。"""
    h = [1 - v for v in d]
    s = b[0]
    for i in range(1, len(b)):
        s = s + b[i] * _prod(c[:i]) * _prod(h[1:i + 1])
    return h[0] * s


def sustain_printed(b, c, d):
    """書上 p. 339 印的左邊：b_2 項是 (1−d_1)、最後一項是 (1−d_1)…(1−d_n)；中間的項是對的。n ≥ 4 才看得到最後一項的差別。"""
    h = [1 - v for v in d]
    n = len(b)
    s = b[0] + b[1] * c[0] * h[0]
    for i in range(2, n):
        if i == n - 1 and n > 3:
            s = s + b[i] * _prod(c[:i]) * _prod(h)
        else:
            s = s + b[i] * _prod(c[:i]) * _prod(h[1:i + 1])
    return h[0] * s


def sustain_vec(b, c, d):
    h = [1 - v for v in d]
    v = [1]
    for i in range(len(c)):
        v.append(v[-1] * h[i + 1] * c[i])
    t = sum(v)
    return [q / t for q in v]


def policy_d(b, c, kind):
    """解 (13.7)。kind = "uniform"：d = 1 − 1/λ1（Fraction 算不出時用浮點）；kind = i（1 起）：只捕第 i 類 -> d（list）或 None。"""
    n = len(b)
    if kind == "uniform":
        lam = positive_root(b, c)
        return [1 - 1 / lam] * n
    d0 = [0] * n
    i = kind - 1
    A = sustain_lhs(b, c, [1 if j == i else 0 for j in range(n)])       # h_i = 0 的值（d_i = 1）
    B = sustain_lhs(b, c, d0) - A                                       # h_i 的係數
    hi = (1 - A) / B
    if hi < 0 or hi > 1:
        return None
    return [1 - hi if j == i else 0 * hi for j in range(n)]


def catch(L, d, X):
    L, d, X = np.asarray(L, float), np.asarray(d, float), np.asarray(X, float)
    y = L @ X
    k = d * y
    return dict(before=y, killed=k, total=float(k.sum()), share=float(k.sum() / y.sum()), per_left=float(k.sum() / X.sum()))


def run_policy(L, d, X0, K):
    L, d = np.asarray(L, float), np.asarray(d, float)
    left = np.zeros((K + 1, len(X0)))
    killed = np.zeros(K + 1)
    left[0] = X0
    for k in range(K):
        y = L @ left[k]
        killed[k + 1] = (d * y).sum()
        left[k + 1] = y - d * y
    return dict(left=left, killed=killed)


# ---------------------------------------------------------------- 全章的例子
BIRD = dict(b=(0, 3, 1), c=(0.3, 0.5), X0=(1000, 2000, 3000))                       # 例 13.4、13.5
HUMAN = dict(b=(0, 1, 0.5), c=(0.9, 0.8), X0=(10000, 15000, 8000))                  # 習題 13.3
BEETLE = dict(b=(0, 0, 6), c=(Fraction(1, 2), Fraction(1, 3)), X0=(3000, 1000, 500))        # 習題 13.4（初值非書上）
HUMAN5 = dict(b=(0, 1, 1.5, 0, 0), c=(0.9, 0.8, 0.7, 0.5))                          # 習題 13.5
FISH = dict(b=(0, 4, 3), c=(0.5, 0.25))                                             # 例 13.6
INSECT = dict(b=(0, 4, 10), c=(0.4, 0.2))                                           # 習題 13.7、13.8
FISH9 = dict(b=(0, 3, 36), c=(Fraction(1, 3), Fraction(1, 2)), X0=(24, 4, 1))       # 習題 13.9、13.10（初值：未捕的穩定比例）


def _L(S):
    return leslie(S["b"], S["c"])


def card_values(part=None):
    """每幕要的數字。part=None 回傳第 13 章全部；第 14 章的 part 見 _CARD14（一次只算一個 part，算完記住）。"""
    if part in _CARD15:
        return {part: card15(part)}
    if part in _CARD14:
        return {part: card14(part)}
    V = {}
    # ---------- L1301
    x5 = rec1(1.03, 0, 10000.0, 5)[-1]
    V["bank"] = dict(x5=x5, xs=rec1(1.03, 0, 10000.0, 5), cont=10000 * math.exp(0.15), gap=10000 * math.exp(0.15) - x5, x0=10000, rate=0.03)
    V["firstorder"] = dict(cases={m: dict(c=2 * (1 - m), xstar=2.0, xs=rec1(m, 2 * (1 - m), 1.6, 6)) for m in (0.5, -0.5, 1.3, -1.3)}, x0=1.6, n=6)
    V["euler"] = dict(r=-1.0, h=(0.5, 1.5, 2.2), m=(0.5, -0.5, -1.2), h_max=2.0,
                      xs={h: rec1(1 - h, 0.0, 1.0, int(round(12 / h))) for h in (0.5, 1.5, 2.2)})
    V["carpet"] = dict(c=0.1, n=10, l10=math.pi * (4 * 10 + 0.1 * 10 * 9), ls=[math.pi * (4 * n + 0.1 * n * (n - 1)) for n in range(11)])
    # ---------- L1302
    s1, s2, s3 = solve2(1, 1, 6, 1, 2), solve2(1, 4, -4, 1, 3), solve2(1, 1, -1, 1, 2)
    V["roots"] = dict(
        i=dict(lam=s1["lam"], k=s1["k"], xs=rec2(1, 6, 1, 2, 10), ratio10=rec2(1, 6, 1, 2, 10)[10] / rec2(1, 6, 1, 2, 10)[9]),
        ii=dict(lam=s2["lam"], k=s2["k"], xs=rec2(4, -4, 1, 3, 10)),
        iii=dict(lam=s3["lam"], r=s3["r"], theta=s3["theta"], A=s3["A"], B=s3["B"], k=s3["k"], xs=rec2(1, -1, 1, 2, 12),
                 book_k=(0.5 - 0.5j / math.sqrt(3), 0.5 + 0.5j / math.sqrt(3)), book_x1=1.0),
    )
    V["fibo"] = dict(F=[fib(n) for n in range(0, 21)], phi=PHI, psi=-1 / PHI, ratio=[fib(n + 1) / fib(n) for n in range(1, 21)], F20=fib(20))
    V["exer2"] = dict(a=rec2(5, -6, 1, 4, 6), b=rec2(1, Fraction(-1, 4), Fraction(1), Fraction(2), 6), c=rec2(2, -2, 1, 2, 8),
                      e1=rec2(1, 2, 2, 3, 6, lambda k: -2), e2=rec2(1, 2, 2, 3, 6, lambda k: -2 * k))
    # ---------- L1303
    I_b = [float(v) for v in income(Fraction(2, 3), Fraction(1, 4), Fraction(1), Fraction(1), Fraction(3, 2), 12)]
    I_d = [float(v) for v in income(Fraction(1, 6), Fraction(1), Fraction(1), Fraction(1), Fraction(3, 2), 12)]
    rt = char2(1, Fraction(1, 3), Fraction(-1, 6))
    V["income"] = dict(book=I_b, derived=I_d, I5_book=I_b[5], I5_derived=I_d[5], limit_book=3.0, limit_derived=1.2, lam_book=(0.5, 1 / 3), k_book=(-5.0, 3.0),
                       lam_derived=rt, mod_derived=abs(rt[0]), alpha=2 / 3, beta=1 / 4)
    V["force"] = dict(x_true=[forced3(n) for n in range(7)], x_book=[book_forced3(n) for n in range(7)], x2_true=6.0, x2_book=book_forced3(2),
                      A=-1 / ((math.e - 2) * (math.e + 1)), a=(5 * math.e - 9) / (3 * (math.e - 2)), b=math.e / (3 * (math.e + 1)),
                      e1=[2.0 ** n + 1 for n in range(7)], e2=[0.5 * (-1.0) ** n + 2.0 ** n + n + 0.5 for n in range(7)])
    # ---------- L1304
    L = _L(BIRD)
    R = pop_run(L, BIRD["X0"], 60)
    D = dominant(L)
    V["bird"] = dict(X10=R[10], X20=R[20], X50=R[50], run=R, share=shares(R), total=R.sum(axis=1), floor50=np.floor(R[50]), round50=np.round(R[50]))
    V["theorem"] = dict(eig=D["eig"].real, lam=D["lam"], vec=D["vec"], ratio=D["ratio"], growth=D["lam"] - 1, x_unit=np.array([1.0, 0.3 / D["lam"], 0.15 / D["lam"] ** 2]),
                        book_x=(2.929, 0.859, 0.420), book_printed=0.855)
    Lh = _L(HUMAN)
    Rh = pop_run(Lh, HUMAN["X0"], 100)
    Dh = dominant(Lh)
    D5 = dominant(_L(HUMAN5))
    V["human"] = dict(lam=Dh["lam"], X15=Rh[15], X50=Rh[50], X100=Rh[100], lam5=D5["lam"], eig5=D5["eig"], vec5=D5["vec"], vec3=Dh["vec"])
    Lb = _L(BEETLE)
    V["beetle"] = dict(run=pop_run(Lb, BEETLE["X0"], 12), eig=dominant(Lb)["eig"], gcd=cycle_gcd(BEETLE["b"]), vec=stable_vec(BEETLE["b"], BEETLE["c"], 1.0), X0=BEETLE["X0"])
    # ---------- L1305
    Lf = _L(FISH)
    Df = dominant(Lf)
    pol = {}
    for name, d in (("uniform", [Fraction(1, 3)] * 3), ("young", [Fraction(11, 19), Fraction(0), Fraction(0)]), ("middle", [Fraction(0), Fraction(11, 19), Fraction(0)])):
        X = sustain_vec([_fr(v) for v in FISH["b"]], [_fr(v) for v in FISH["c"]], d)
        C = catch(Lf, [float(v) for v in d], [float(v) for v in X])
        pol[name] = dict(d=[float(v) for v in d], X=np.array([float(v) for v in X]), share=C["share"], per_left=C["per_left"], killed=C["killed"], before=C["before"],
                         eig=dominant(harvest(Lf, [float(v) for v in d]))["eig"].real)
    V["fish"] = dict(lam=Df["lam"], eig=Df["eig"].real, vec=Df["vec"], book_vec=(0.529, 0.177, 0.294), unit=Df["vec"] / np.linalg.norm(Df["vec"]), R=net_rate(FISH["b"], FISH["c"]),
                     pol=pol, oldest_lam=dominant(harvest(Lf, [0, 0, 1]))["lam"])
    lam = np.linspace(0.5, 3.0, 201)
    V["pfun"] = dict(lam=lam, p=euler_p(FISH["b"], FISH["c"], lam), R=net_rate(FISH["b"], FISH["c"]), root=1.5)
    # ---------- L1306
    Li = _L(INSECT)
    Di = dominant(Li)
    M7 = harvest(Li, [0.5, 0, 0])
    M8 = harvest(Li, [0.1, 0.4, 0.6])
    Ri = net_rate(INSECT["b"], INSECT["c"])
    V["insect"] = dict(lam=Di["lam"], vec=Di["vec"], lam7=dominant(M7)["lam"], vec7=dominant(M7)["vec"], lam8=dominant(M8)["lam"], vec8=dominant(M8)["vec"],
                       R=Ri, need_d=1 - 1 / Ri)
    L9 = _L(FISH9)
    D9 = dominant(L9)

    def ex9(d):
        q = dominant(harvest(L9, d))
        return dict(d=list(d), lam=q["lam"], vec=q["vec"])
    v_e = ex9([0, 0, 0.5])["vec"]
    u_e = v_e / np.linalg.norm(v_e)
    from scipy.optimize import brentq

    def gap(h):
        v = dominant(harvest(L9, [1 - h, 0, 0]))["vec"]
        y = L9 @ v
        return (1 - h) * y[0] - 0.5 * y.sum()
    hs = brentq(gap, 0.05, 0.95)
    V["ex9"] = dict(lam=D9["lam"], eig=D9["eig"], vec=D9["vec"], R=net_rate(FISH9["b"], FISH9["c"]),
                    a=ex9([0.5, 0.5, 0.5]), b=ex9([6 / 7, 0, 0]), c=ex9([0.5, 0, 0]), d=ex9([29 / 48, 0, 0]), e=ex9([0, 0, 0.5]), e_unit=u_e,
                    d_self=1 - hs, lam_self=dominant(harvest(L9, [1 - hs, 0, 0]))["lam"], book_e=(0.668, 0.132, 0.199))
    d_a, d_b = [0, 0, 1], [0, 6 / 7, 0]
    Ra, Rb = run_policy(L9, d_a, FISH9["X0"], 12), run_policy(L9, d_b, FISH9["X0"], 40)
    X_b = np.array(sustain_vec([float(v) for v in FISH9["b"]], [float(v) for v in FISH9["c"]], d_b))
    V["ex10"] = dict(eig_oldest=np.sort(np.linalg.eigvals(harvest(L9, d_a)).real)[::-1], eig_middle=dominant(harvest(L9, d_b))["eig"], ratio_middle=dominant(harvest(L9, d_b))["ratio"],
                     d_oldest=d_a, d_middle=d_b, run_oldest=Ra, run_middle=Rb, vec_oldest=np.array([0.75, 0.25, 0.0]), vec_middle=X_b,
                     share_oldest=catch(L9, d_a, [0.75, 0.25, 0.0])["share"], share_middle=catch(L9, d_b, X_b)["share"],
                     catch_oldest=(float(Ra["killed"][1]), float(Ra["killed"][2]), float(Ra["killed"][3])), gcd=cycle_gcd(FISH9["b"], (Fraction(1, 3), 0)))
    V["ledger"] = dict(names=("銀行", "例 13.2(i)", "黃金比", "例 13.3", "鳥", "魚"), lams=(1.03, 3.0, PHI, 0.5, D["lam"], 1.5))
    if part is None:
        return V
    return {part: V[part]}


# ---------------------------------------------------------------- 驗證
def _close(a, b, tol=1e-9):
    return abs(a - b) <= tol


def check13():
    import sympy as sp
    F = Fraction
    # ---- 例 13.1：x_5 = 11592.74（複利）；Program 13a
    xs = rec1(F(103, 100), F(0), F(10000), 5)
    assert xs[5] == 10000 * F(103, 100) ** 5 and round(float(xs[5]), 2) == 11592.74
    n = sp.Symbol("n", integer=True)
    x_ = sp.Function("x")
    sol = sp.rsolve(x_(n + 1) - sp.Rational(103, 100) * x_(n), x_(n), {x_(0): 10000})
    assert sp.nsimplify(sol.subs(n, 5) - xs[5].numerator / sp.Integer(xs[5].denominator)) == 0
    # ---- 定理 1：閉式 = 直接迭代（四種 m，有理數）；m = 1；極限
    for m, c, x0 in ((F(1, 2), F(1), F(3)), (F(-1, 2), F(3), F(1)), (F(13, 10), F(-3, 5), F(8, 5)), (F(-13, 10), F(23, 5), F(8, 5)), (F(1), F(2), F(5))):
        ys = rec1(m, c, x0, 12)
        assert all(ys[k] == rec1_closed(m, c, x0, k) for k in range(13))
    assert _close(rec1(0.5, 1.0, 3.0, 80)[-1], 2.0) and _close(rec1(-0.5, 3.0, 1.0, 80)[-1], 2.0)
    assert rec1_fixed(F(1, 2), F(1)) == 2 and rec1_fixed(F(-13, 10), F(23, 5)) == 2
    # 歐拉：x' = −x，步長 h 的倍率 1 − h：h < 2 收斂（非書上）
    assert abs(rec1(1 - 1.5, 0.0, 1.0, 60)[-1]) < 1e-15 and abs(rec1(1 - 2.2, 0.0, 1.0, 60)[-1]) > 50
    # ---- 習題 13.1：l_n = l_0 + π(4n + cn(n−1))；解答省略 l_0（＝ 假設 l_0 = 0）
    c = sp.Symbol("c")
    l = [sp.Symbol("l0")]
    for k in range(6):
        l.append(l[-1] + sp.pi * (4 + 2 * c * k))
    assert all(sp.expand(l[k] - (l[0] + sp.pi * (4 * k + c * k * (k - 1)))) == 0 for k in range(7))

    # ---- 定理 2、例 13.2
    s = solve2(1, 1, 6, 1, 2)
    assert s["kind"] == "distinct" and _close(s["lam"][0], 3) and _close(s["lam"][1], -2) and _close(s["k"][0], 0.8) and _close(s["k"][1], 0.2)
    ex = rec2(F(1), F(6), F(1), F(2), 14)
    assert all(ex[k] == F(4, 5) * 3 ** k + F(1, 5) * (-2) ** k for k in range(15))
    assert sp.simplify(sp.rsolve(x_(n + 2) - x_(n + 1) - 6 * x_(n), x_(n), {x_(0): 1, x_(1): 2}) - (sp.Integer(4) * 3 ** n + (-2) ** n) / 5) == 0     # Program 13b
    s = solve2(1, 4, -4, 1, 3)
    assert s["kind"] == "repeated" and _close(s["lam"][0], 2) and _close(s["k"][1], 0.5)
    ex = rec2(F(4), F(-4), F(1), F(3), 14)
    assert all(ex[k] == (1 + F(k, 2)) * 2 ** k for k in range(15))
    # 重根的通解：knλ^n 是解（符號），書上的 kλ_1 少了 n 次方：殘差 = kλ^{n+1}(2aλ − b)
    a_, b_, lam_, k_, N_ = sp.symbols("a b lambda k n", positive=True)
    res = a_ * (N_ + 2) * k_ * lam_ ** (N_ + 2) - b_ * (N_ + 1) * k_ * lam_ ** (N_ + 1) - (-a_ * lam_ ** 2) * N_ * k_ * lam_ ** N_
    assert sp.simplify(res - (k_ * N_ * lam_ ** N_ * (a_ * lam_ ** 2 - b_ * lam_ + a_ * lam_ ** 2) + k_ * lam_ ** (N_ + 1) * (2 * a_ * lam_ - b_))) == 0
    s = solve2(1, 1, -1, 1, 2)
    assert s["kind"] == "complex" and _close(s["r"], 1) and _close(s["theta"], math.pi / 3) and _close(s["A"], 1) and _close(s["B"], math.sqrt(3))
    ex = rec2(1, -1, 1, 2, 13)
    assert ex[:7] == [1, 2, 1, -1, -2, -1, 1] and ex[6:12] == ex[:6]              # 週期 6
    assert all(_close(ex[k], math.cos(k * math.pi / 3) + math.sqrt(3) * math.sin(k * math.pi / 3)) for k in range(14))
    # 書上錯誤：k_1, k_2 應為 1/2 ∓ (√3/2)i；印的 1/2 ∓ i/(2√3) 給 x_1 = 1
    k1, k2 = s["k"]
    assert _close(k1.real, 0.5) and _close(abs(k1.imag), math.sqrt(3) / 2) and _close(k1.imag, -math.sqrt(3) / 2)
    p1 = 0.5 - 0.5j / math.sqrt(3)
    p2 = p1.conjugate()
    assert _close((p1 * s["lam"][0] + p2 * s["lam"][1]).real, 1.0)
    # ---- 例 13.3
    assert round(float(rec2(F(5, 6), F(-1, 6), F(1), F(3, 2), 5, lambda k: 1)[5]), 3) == 2.856
    t = rec2(F(5, 6), F(-1, 6), F(1), F(3, 2), 12, lambda k: 1)
    assert all(t[k] == -5 * F(1, 2) ** k + 3 * F(1, 3) ** k + 3 for k in range(13))
    # 書上錯誤：題目的假設（S = I/6、P = S_{n+1} − S_n）推出 1/3、不是 5/6；5/6 要 α = 2/3、β = 1/4
    I, Ip, Im = sp.symbols("I Ip Im")          # I_{n+1}, I_n, I_{n-1}
    al, be, G = sp.symbols("alpha beta G")
    assert sp.expand((al * Ip + be * (al * Ip - al * Im) + G) - (al * (1 + be) * Ip - al * be * Im + G)) == 0
    drv = income(F(1, 6), F(1), F(1), F(1), F(3, 2), 12)
    assert all(drv[k + 2] == F(1, 3) * drv[k + 1] - F(1, 6) * drv[k] + 1 for k in range(11))
    assert drv[2] == F(4, 3) and t[2] == F(25, 12) and drv[2] != t[2]
    bk = income(F(2, 3), F(1, 4), F(1), F(1), F(3, 2), 12)
    assert bk == t                                             # α = 2/3、β = 1/4 重現 (13.5)
    assert round(float(drv[5]), 4) == 1.1929 and _close(abs(char2(1, F(1, 3), F(-1, 6))[0]), 1 / math.sqrt(6)) and _close(rec2(1 / 3, -1 / 6, 1.0, 1.5, 200, lambda k: 1.0)[-1], 1.2)
    # ---- Fibonacci
    assert all(fib(k) == round(binet(k)) for k in range(1, 41)) and fib(10) == 55 and fib(20) == 6765 and _close(fib(21) / fib(20), PHI, 1e-7)
    # ---- 習題 13.2
    ex = rec2(5, -6, 1, 4, 12)
    assert all(ex[k] == 2 * 3 ** k - 2 ** k for k in range(13))
    ex = rec2(F(1), F(-1, 4), F(1), F(2), 12)
    assert all(ex[k] == F(3 * k + 1, 2 ** k) for k in range(13))
    ex = rec2(2, -2, 1, 2, 12)
    assert all(_close(ex[k], 2 ** (k / 2) * (math.cos(k * math.pi / 4) + math.sin(k * math.pi / 4)), 1e-8) for k in range(13))
    ex = rec2(F(1), F(2), F(2), F(3), 12, lambda k: -2)
    assert all(ex[k] == 2 ** k + 1 for k in range(13))
    ex = rec2(F(1), F(2), F(2), F(3), 12, lambda k: -2 * k)
    assert all(ex[k] == F((-1) ** k, 2) + 2 ** k + k + F(1, 2) for k in range(13))
    # (e)(iii) 書上的式子錯：x_2 應為 6（x_1 + 2x_0 − e^0），印的 7 − e²；它＝齊次解 + e^n h(n)，h 解 f = 1（把 e^n 當常數）
    ex = rec2(1.0, 2.0, 2.0, 3.0, 10, lambda k: -math.exp(k))
    assert ex[2] == 6.0 and all(_close(ex[k], forced3(k), 1e-8) for k in range(11))
    assert _close(book_forced3(0), 2) and _close(book_forced3(1), 3) and _close(book_forced3(2), 7 - math.e ** 2) and not _close(book_forced3(2), 6.0)
    h = [F(1, 2) - F((-1) ** k, 6) - F(2 ** k, 3) for k in range(10)]
    assert h[0] == 0 and h[1] == 0 and all(h[k + 2] == h[k + 1] + 2 * h[k] - 1 for k in range(8))
    assert sp.simplify(sp.rsolve(x_(n + 2) - x_(n + 1) - 2 * x_(n) + sp.exp(n), x_(n), {x_(0): 2, x_(1): 3}).subs(n, 2) - 6) == 0     # 第二法

    # ---- 例 13.4（有理數精確）、Program 13c
    Lq = leslie_frac(BIRD["b"], BIRD["c"])
    Lf = leslie(BIRD["b"], BIRD["c"])
    R = pop_exact(Lq, BIRD["X0"], 50)
    assert [[math.floor(v) for v in R[k]] for k in (10, 20, 50)] == [[5383, 2177, 712], [7740, 2388, 1097], [15695, 4603, 2249]]      # 書上「rounded down」
    assert [round(float(v)) for v in R[50]] == [15696, 4604, 2249]                                                                     # Program 13c 用 round
    assert np.allclose(np.linalg.matrix_power(Lf, 50) @ np.array(BIRD["X0"], float), [float(v) for v in R[50]], rtol=1e-11)
    assert np.allclose(pop_run(Lf, BIRD["X0"], 50)[50], [float(v) for v in R[50]], rtol=1e-11)
    # ---- 例 13.5
    assert leslie_poly(BIRD["b"], BIRD["c"]) == [1, 0, F(-9, 10), F(-3, 20)]
    D = dominant(Lf)
    assert [round(float(v), 3) for v in D["eig"].real] == [1.023, -0.851, -0.172] and round(D["lam"], 5) == 1.02305
    assert np.allclose(D["eig"].real, sorted(np.roots([1, 0, -0.9, -0.15]).real, key=lambda v: -abs(v)))
    pw, vp = power_lam(Lf)
    assert _close(pw, D["lam"]) and np.allclose(vp, D["vec"]) and np.allclose(stable_vec(BIRD["b"], BIRD["c"], D["lam"]), D["vec"]) and _close(positive_root(BIRD["b"], BIRD["c"]), D["lam"], 1e-10)
    assert [round(float(v), 3) for v in D["vec"]] == [0.696, 0.204, 0.1]
    # 直接迭代的比例也到這裡：X(60)
    assert np.allclose(shares(pop_run(Lf, BIRD["X0"], 200)[200]), D["vec"])
    # 書上小錯：x2 = 0.855 應為 0.859（第二列 0.3·2.929/1.023；印的代回第一列殘差大 19 倍）
    assert round(0.3 * 2.929 / 1.023, 3) == 0.859 and round(1.023 * 0.420 / 0.5, 3) == 0.859
    assert abs(-1.023 * 2.929 + 3 * 0.859 + 0.420) < 0.001 and abs(-1.023 * 2.929 + 3 * 0.855 + 0.420) > 0.011
    # 程式輸出的特徵向量（p. 343）：單位長度、依 λ1, λ2, λ3 的順序
    e, V_ = np.linalg.eig(Lf)
    for j, want in enumerate(((0.950645, 0.278769, 0.136245), (-0.925557, 0.326403, -0.191846), (0.184033, -0.320326, 0.929259))):
        assert np.allclose(np.abs(V_[:, j]), np.abs(want), atol=2e-6)
    # ---- 定理 3：隨機測試；(b) 是充分、不是必要：真正的條件是 gcd = 1（非書上）
    rng = np.random.default_rng(13)
    for _ in range(300):
        n_ = int(rng.integers(2, 8))
        b = rng.uniform(0, 3, n_) * (rng.random(n_) < 0.6)
        i = int(rng.integers(0, n_ - 1))
        b[i], b[i + 1] = rng.uniform(0.1, 3), rng.uniform(0.1, 3)
        c = rng.uniform(0.05, 1, n_ - 1)
        q = dominant(leslie(b, c))
        pos = [z for z in q["eig"] if abs(z.imag) < 1e-9 and z.real > 1e-9]
        assert len(pos) == 1 and q["strict"] and np.all(q["vec"] > 0) and _close(positive_root(b, c), q["lam"], 1e-8) and cycle_gcd(b) == 1
    assert dominant(leslie((1, 0, 1), (0.5, 0.5)))["strict"] and cycle_gcd((1, 0, 1)) == 1       # 沒有相鄰的 b_i，還是主導
    assert not dominant(leslie((0, 1, 0, 1), (0.5, 0.5, 0.5)))["strict"] and cycle_gcd((0, 1, 0, 1)) == 2
    # λ1 > 1 ⇔ R > 1（p(1) = R，p 遞減）
    for S in (BIRD, HUMAN, FISH, INSECT, FISH9):
        b, c = [float(v) for v in S["b"]], [float(v) for v in S["c"]]
        assert (net_rate(b, c) > 1) == (dominant(leslie(b, c))["lam"] > 1) and _close(euler_p(b, c, dominant(leslie(b, c))["lam"]), 1.0, 1e-9)
    # ---- 習題 13.3
    Rh = pop_exact(leslie_frac(HUMAN["b"], HUMAN["c"]), HUMAN["X0"], 100)
    assert [math.floor(v) for v in Rh[15]] == [64932, 52799, 38156]
    assert [round(float(v) / 1e6, 3) for v in Rh[50]] == [2.271, 1.847, 1.335] and [round(float(v) / 1e8, 3) for v in Rh[100]] == [3.645, 2.964, 2.142]
    assert round(dominant(leslie(HUMAN["b"], HUMAN["c"]))["lam"], 3) == 1.107
    # ---- 習題 13.4：L³ = I（有理數）；沒有主導；週期 3，不是穩定下來
    Lb = leslie_frac(BEETLE["b"], BEETLE["c"])
    M3 = sp.Matrix(Lb) ** 3
    assert M3 == sp.eye(3)
    assert leslie_poly(BEETLE["b"], BEETLE["c"]) == [1, 0, 0, -1]
    e = np.linalg.eigvals(leslie(BEETLE["b"], BEETLE["c"]))
    assert np.allclose(np.abs(e), 1) and cycle_gcd(BEETLE["b"]) == 3
    assert np.allclose(sorted(e.imag), [-math.sqrt(3) / 2, 0, math.sqrt(3) / 2]) and np.allclose(sorted(e.real), [-0.5, -0.5, 1])
    r3 = pop_exact(Lb, BEETLE["X0"], 6)
    assert r3[3] == r3[0] and r3[6] == r3[0] and r3[1] != r3[0]
    assert pop_exact(Lb, (6, 3, 1), 1)[1] == [F(6), F(3), F(1)]                                # 只有 (6, 3, 1) 的倍數不動
    # ---- 習題 13.5：特徵值；0 是二重但只有一個特徵向量：不可對角化（書上的假設不成立），結論仍成立
    L5 = leslie(HUMAN5["b"], HUMAN5["c"])
    D5 = dominant(L5)
    assert round(D5["lam"], 3) == 1.313
    assert _close(D5["lam"], 1.3125617, 1e-6) and np.allclose(sorted(np.abs(D5["eig"]))[:2], [0, 0], atol=1e-6)
    z = [q for q in D5["eig"] if q.imag > 0.1][0]
    assert round(z.real, 3) == -0.656 and round(z.imag, 3) == 0.626
    assert [round(float(v), 3) for v in D5["vec"]] == [0.415, 0.284, 0.173, 0.092, 0.035]      # 解答印 0.283
    assert np.linalg.matrix_rank(L5) == 4 and np.linalg.matrix_rank(L5 @ L5) == 3
    assert np.allclose(shares(pop_run(L5, (1, 1, 1, 1, 1), 300)[300]), D5["vec"], atol=1e-9)
    # ---- 習題 13.6：p(λ) = 1 ⇔ λ 是非零特徵值；λ = 0 時 p 沒有定義（習題 13.5 就有）
    for S in (BIRD, HUMAN, FISH, INSECT, FISH9, HUMAN5):
        b, c = S["b"], S["c"]
        for z in np.linalg.eigvals(leslie(b, c)):
            if abs(z) > 1e-6:
                assert abs(euler_p([float(v) for v in b], [float(v) for v in c], z) - 1) < 1e-8
    lg = np.linspace(0.3, 5, 300)
    assert np.all(np.diff(euler_p([float(v) for v in FISH["b"]], [float(v) for v in FISH["c"]], lg)) < 0)

    # ---- (13.7) 更正版 ＝ 1 − det(I − M)（符號，n = 4）；印的不等
    b = sp.symbols("b1:5")
    c = sp.symbols("c1:4")
    d = sp.symbols("d1:5")
    M4 = sp.Matrix(4, 4, lambda i, j: (b[j] if i == 0 else (c[j] if i == j + 1 else 0)))
    Mh = sp.diag(*[1 - v for v in d]) * M4
    assert sp.expand((sp.eye(4) - Mh).det() - (1 - sustain_lhs(list(b), list(c), list(d)))) == 0
    assert sp.expand(sustain_printed(list(b), list(c), list(d)) - sustain_lhs(list(b), list(c), list(d))) != 0
    # ---- 例 13.6
    bf, cf = FISH["b"], FISH["c"]
    Lq = leslie_frac(bf, cf)
    bq, cq = [_fr(v) for v in bf], [_fr(v) for v in cf]
    assert leslie_poly(bf, cf) == [1, 0, -2, F(-3, 8)] and poly_eval(leslie_poly(bf, cf), F(3, 2)) == 0
    Lfish = leslie(bf, cf)
    Df = dominant(Lfish)
    assert _close(Df["lam"], 1.5) and sorted(round(float(v), 3) for v in Df["eig"].real) == [-1.309, -0.191, 1.5]
    # 書上錯誤：X̂_1 = (0.529, 0.177, 0.294) 不是特徵向量；正確 (18, 6, 1)/25
    assert np.allclose(Df["vec"], [0.72, 0.24, 0.04]) and sum(a * q for a, q in zip(Lq[0], (F(18, 25), F(6, 25), F(1, 25)))) == F(3, 2) * F(18, 25)
    assert abs((Lfish @ np.array([0.529, 0.177, 0.294]))[0] - 1.5 * 0.529) > 0.7
    u = Df["vec"] / np.linalg.norm(Df["vec"])
    w = np.array([u[0], u[1], 10 * u[2]])
    assert [round(float(v), 2) for v in w / w.sum()] == [0.53, 0.18, 0.29]              # 推論：第三分量抄大十倍
    # (13.8)：印的 (13.7) 在這題不成立，p. 340 的版本才對
    pols = {"uniform": [F(1, 3)] * 3, "young": [F(11, 19), F(0), F(0)], "middle": [F(0), F(11, 19), F(0)]}
    for key, d_ in pols.items():
        assert sustain_lhs(bq, cq, d_) == 1
        h = [1 - v for v in d_]
        assert h[0] * h[1] * (2 + F(3, 8) * h[2]) == 1
    assert sustain_printed(bq, cq, pols["young"]) != 1 and sustain_printed(bq, cq, pols["middle"]) != 1
    assert sustain_lhs(bq, cq, [F(0), F(0), F(1)]) == 2                                 # 全捕最老的，左邊還是 2 > 1：(iv) 無解
    assert policy_d(bq, cq, 3) is None and policy_d(bq, cq, 1) == pols["young"] and policy_d(bq, cq, 2) == pols["middle"]
    assert _close(float(policy_d(bf, cf, "uniform")[0]), 1 / 3, 1e-10)
    # 三個策略：向量（有理數）、捕完不動（有理數）、數值迭代
    want = {"uniform": (F(18, 25), F(6, 25), F(1, 25)), "young": (F(8, 13), F(4, 13), F(1, 13)), "middle": (F(19, 24), F(1, 6), F(1, 24))}
    for key, d_ in pols.items():
        X = sustain_vec(bq, cq, d_)
        assert tuple(X) == want[key]
        y = [sum(a * q for a, q in zip(r, X)) for r in Lq]
        assert [(1 - e_) * q for e_, q in zip(d_, y)] == list(X)
        q = dominant(harvest(Lfish, [float(v) for v in d_]))
        assert _close(q["lam"], 1.0) and np.allclose(q["vec"], [float(v) for v in X]) and q["strict"]
        rp = run_policy(Lfish, [float(v) for v in d_], (1, 1, 1), 300)
        assert np.allclose(shares(rp["left"][300]), [float(v) for v in X], atol=1e-8) and _close(rp["killed"][300], rp["killed"][299], 1e-6)
    assert [round(float(v), 3) for v in want["young"]] == [0.615, 0.308, 0.077] and [round(float(v), 3) for v in want["middle"]] == [0.792, 0.167, 0.042]     # 書上 0.791
    assert [round(float(v), 3) for v in want["uniform"]] == [0.72, 0.24, 0.04]
    # 捕獲量（非書上）：share = 捕走／捕前總數；youngest 11/24、uniform 1/3、middle 11/59；格子搜尋沒有更大的
    sh = {k: catch(Lfish, [float(v) for v in pols[k]], [float(v) for v in want[k]])["share"] for k in pols}
    assert _close(sh["young"], 11 / 24) and _close(sh["uniform"], 1 / 3) and _close(sh["middle"], 11 / 59)
    best = 0.0
    for h1 in np.linspace(0.02, 1, 99):
        for h2 in np.linspace(0.02, 1, 99):
            h3 = (1 / (h1 * h2) - 2) / 0.375
            if 0 <= h3 <= 1:
                q = dominant(np.diag([h1, h2, h3]) @ Lfish)["vec"]
                best = max(best, catch(Lfish, [1 - h1, 1 - h2, 1 - h3], q)["share"])
    assert best <= sh["young"] + 1e-9
    # 全捕最老的類：λ1 = √2 > 1（還在長）
    assert _close(dominant(harvest(Lfish, [0, 0, 1]))["lam"], math.sqrt(2))
    # (I−D)L 與 L(I−D) 特徵值相同（捕的時機不影響永續條件），分布不同
    M1, M2 = harvest(Lfish, [11 / 19, 0, 0]), Lfish @ np.diag([8 / 19, 1, 1])
    assert np.allclose(sorted(np.linalg.eigvals(M1).real), sorted(np.linalg.eigvals(M2).real)) and not np.allclose(dominant(M1)["vec"], dominant(M2)["vec"])
    # ---- 習題 13.7、13.8
    Li = leslie(INSECT["b"], INSECT["c"])
    q = dominant(Li)
    assert round(q["lam"], 3) == 1.465 and [round(float(v), 3) for v in q["vec"]] == [0.763, 0.208, 0.028]      # 解答印 0.764
    q7 = dominant(harvest(Li, [0.5, 0, 0]))
    assert round(q7["lam"], 3) == 1.082 and [round(float(v), 3) for v in q7["vec"]] == [0.695, 0.257, 0.048]
    q8 = dominant(harvest(Li, [0.1, 0.4, 0.6]))
    assert round(q8["lam"], 3) == 1.017 and [round(float(v), 3) for v in q8["vec"]] == [0.797, 0.188, 0.015]
    for M_, z_ in ((Li, q), (harvest(Li, [0.5, 0, 0]), q7), (harvest(Li, [0.1, 0.4, 0.6]), q8)):
        pw, vp = power_lam(M_)
        assert _close(pw, z_["lam"], 1e-9) and np.allclose(vp, z_["vec"], atol=1e-9)
    assert sustain_lhs([_fr(v) for v in INSECT["b"]], [_fr(v) for v in INSECT["c"]], [F(7, 12), F(0), F(0)]) == 1    # 要擋住成長：d_1 = 7/12（非書上）
    # ---- 習題 13.9
    L9q = leslie_frac(FISH9["b"], FISH9["c"])
    b9, c9 = list(FISH9["b"]), list(FISH9["c"])
    b9 = [F(v) for v in b9]
    L9 = leslie(FISH9["b"], FISH9["c"])
    assert leslie_poly(b9, c9) == [1, 0, -1, -6] and poly_eval(leslie_poly(b9, c9), F(2)) == 0
    assert net_rate(b9, c9) == 7
    z = sp.Matrix(L9q).eigenvals()
    assert sp.Integer(2) in z
    assert np.allclose(np.abs(dominant(L9)["eig"]), [2, math.sqrt(3), math.sqrt(3)])
    # (a)
    q = dominant(harvest(L9, [0.5, 0.5, 0.5]))
    assert _close(q["lam"], 1) and np.allclose(q["vec"], [24 / 29, 4 / 29, 1 / 29])
    # (b) 書上 h_1 = 6/7 應為 d_1 = 6/7（h_1 = 1/7）
    assert sustain_lhs(b9, c9, [F(6, 7), F(0), F(0)]) == 1 and sustain_lhs(b9, c9, [F(1, 7), F(0), F(0)]) != 1
    q = dominant(harvest(L9, [6 / 7, 0, 0]))
    assert _close(q["lam"], 1) and np.allclose(q["vec"], [2 / 3, 2 / 9, 1 / 9])
    assert _close(dominant(harvest(L9, [1 / 7, 0, 0]))["lam"], 1.8911745749244, 1e-9)
    # (c)
    q = dominant(harvest(L9, [0.5, 0, 0]))
    assert round(q["lam"], 3) == 1.558 and [round(float(v), 3) for v in q["vec"]] == [0.78, 0.167, 0.054]       # 解答印 0.053
    # (d) 書上 h_1 = 0.604 應為 d_1 = 29/48 = 0.604（h_1 = 19/48）：29/48 是用「沒捕時」的比例 24/29 算的
    assert F(1, 2) / F(24, 29) == F(29, 48) and round(float(F(29, 48)), 3) == 0.604
    q = dominant(harvest(L9, [29 / 48, 0, 0]))
    assert round(q["lam"], 3) == 1.433 and [round(float(v), 3) for v in q["vec"]] == [0.761, 0.177, 0.062]
    assert round(dominant(harvest(L9, [1 - 0.604, 0, 0]))["lam"], 3) == 1.667                    # 照印的 h_1 = 0.604 不是 1.433
    v9 = card_values("ex9")["ex9"]
    y = L9 @ dominant(harvest(L9, [v9["d_self"], 0, 0]))["vec"]
    assert _close(v9["d_self"] * y[0], 0.5 * y.sum(), 1e-9) and round(v9["d_self"], 3) == 0.565 and round(v9["lam_self"], 3) == 1.481   # 真的每期捕掉總數的一半
    # (e) 解答的向量錯：第三分量和例 13.6 一樣大了十倍
    q = dominant(harvest(L9, [0, 0, 0.5]))
    assert round(q["lam"], 3) == 1.672 and [round(float(v), 3) for v in q["vec"]] == [0.814, 0.162, 0.024]
    pw, vp = power_lam(harvest(L9, [0, 0, 0.5]))
    assert _close(pw, q["lam"], 1e-8) and np.allclose(vp, q["vec"], atol=1e-8)
    u = q["vec"] / np.linalg.norm(q["vec"])
    w = np.array([u[0], u[1], 10 * u[2]])
    assert [round(float(v), 2) for v in w / w.sum()] == [0.67, 0.13, 0.20]
    assert abs((harvest(L9, [0, 0, 0.5]) @ np.array([0.668, 0.132, 0.199]))[2] - q["lam"] * 0.199) > 0.28
    # ---- 習題 13.10：h_1 = 1：h_2(1 + 6h_3) = 1；定義 13.2 的兩種形狀：(1, 1, 0)、(1, 1/7, 1)
    assert sustain_lhs(b9, c9, [F(0), F(0), F(1)]) == 1 and sustain_lhs(b9, c9, [F(0), F(6, 7), F(0)]) == 1
    assert sustain_lhs(b9, c9, [F(0), F(0), F(0)]) == 7                                          # 書上 h_2 = h_3 = 1：沒有捕，λ = 2
    assert np.allclose(sorted(np.linalg.eigvals(harvest(L9, [0, 0, 1])).real), [-1, 0, 1])
    M10 = sp.diag(1, 1, 0) * sp.Matrix(L9q)
    assert sorted(M10.eigenvals().keys()) == [-1, 0, 1]
    r = pop_exact(M10.tolist(), (24, 4, 1), 5)
    assert [[int(v) for v in q] for q in r[1:5]] == [[48, 8, 0], [24, 16, 0], [48, 8, 0], [24, 16, 0]]     # 週期 2：不是穩定下來
    rp = run_policy(L9, [0, 0, 1], FISH9["X0"], 8)
    assert list(rp["killed"][1:5]) == [2.0, 4.0, 8.0, 4.0]                                       # 捕獲量也跳，不符定義 13.1
    assert np.allclose(run_policy(L9, [0, 0, 1], (3, 1, 0), 6)["left"][6], (3, 1, 0))            # 只有 (3, 1, 0) 的倍數才不動
    assert cycle_gcd(b9, (F(1, 3), 0)) == 2
    q = dominant(harvest(L9, [0, 6 / 7, 0]))
    assert _close(q["lam"], 1) and q["strict"] and _close(q["ratio"], math.sqrt(6 / 7)) and np.allclose(q["vec"], [14 / 15, 2 / 45, 1 / 45])
    c10 = card_values("ex10")["ex10"]
    assert _close(c10["share_oldest"], 1 / 9) and _close(c10["share_middle"], 4 / 19)
    rp = run_policy(L9, [0, 6 / 7, 0], FISH9["X0"], 400)
    assert np.allclose(shares(rp["left"][400]), [14 / 15, 2 / 45, 1 / 45], atol=1e-9)
    # 第二段：card_values 全部算得出來
    V = card_values()
    assert set(V) == {"bank", "firstorder", "euler", "carpet", "roots", "fibo", "exer2", "income", "force", "bird", "theorem", "human", "beetle", "fish", "pfun", "insect", "ex9", "ex10", "ledger"}
    assert round(V["bank"]["gap"], 2) == 25.60 and round(V["carpet"]["l10"], 2) == 153.94
    assert round(V["bank"]["cont"], 2) == 11618.34 and round(V["roots"]["i"]["ratio10"], 3) == 3.033 and round(V["theorem"]["ratio"], 4) == 0.8315
    assert [round(float(v), 6) for v in (V["fibo"]["phi"], V["fibo"]["psi"])] == [1.618034, -0.618034] and V["fibo"]["F20"] == 6765
    assert round(V["income"]["I5_book"], 3) == 2.856 and round(V["income"]["I5_derived"], 3) == 1.193 and round(V["income"]["mod_derived"], 3) == 0.408
    assert round(V["force"]["x2_book"], 3) == -0.389 and round(V["theorem"]["growth"], 3) == 0.023 and round(V["fish"]["oldest_lam"], 3) == 1.414
    assert [round(float(v), 3) for v in V["fish"]["pol"]["young"]["eig"]] == [1.0, -0.803, -0.197]
    z = [q for q in V["ex10"]["eig_middle"] if q.imag > 0.1][0]
    assert round(z.real, 3) == -0.5 and round(z.imag, 3) == 0.779 and round(V["ex10"]["ratio_middle"], 3) == 0.926
    assert [round(100 * V["fish"]["pol"][k]["share"], 1) for k in ("uniform", "young", "middle")] == [33.3, 45.8, 18.6]
    assert round(100 * V["ex10"]["share_oldest"], 1) == 11.1 and round(100 * V["ex10"]["share_middle"], 1) == 21.1
    assert round(V["insect"]["need_d"], 3) == 0.583 and round(V["ex9"]["R"], 9) == 7 and V["beetle"]["gcd"] == 3 and V["ex10"]["gcd"] == 2


# ================================================================ 第 14 章：非線性離散系統（API 在檔頭 docstring）
KINDS = dict(logistic=0, tent=1, gauss=2, blood=3, day=4, sine=5, gauss_a=6)
BLOOD = dict(b=1.1e6, r=8.0, s=16.0)                                     # 式 (14.6) 的參數（習題 14.9(a)）
DAY = dict(sigma=0.5, beta=0.3, gamma=0.2, lam=0.2, m=1.0)               # 式 (14.7) 的參數（習題 14.9(b)）
IKEDA = dict(A=1.0, B=0.9, C=6.0, phi=0.4)                               # 非書上：書上沒有給數值（p. 375）
NEURO = dict(th1=-2.0, th2=3.0, w11=-20.0, w12=6.0, w21=-6.0)            # 習題 14.9(d)
INFL = dict(m=2.0, beta1=-2.5, beta2=20.0, c=0.18)                       # 習題 14.10


@njit(cache=True)
def _f1(kind, x, p, q):
    if kind == 0:
        return p * x * (1 - x)
    if kind == 1:
        return p * x if x < 0.5 else p * (1 - x)
    if kind == 2:
        return math.exp(-q * x * x) + p
    if kind == 3:
        return (1 - p) * x + 1.1e6 * x ** 8 * math.exp(-16.0 * x)
    if kind == 4:
        if x <= 0.0 or x >= 1.0:
            return 0.0
        return 0.5 * p * x ** 0.3 * (1 - x) ** 0.2 / 1.2
    if kind == 5:
        return p * math.sin(math.pi * x)
    return math.exp(-p * x * x) + q


@njit(cache=True)
def _df1(kind, x, p, q):
    if kind == 0:
        return p * (1 - 2 * x)
    if kind == 1:
        return p if x < 0.5 else -p
    if kind == 2:
        return -2 * q * x * math.exp(-q * x * x)
    if kind == 3:
        return (1 - p) + 1.1e6 * x ** 7 * math.exp(-16.0 * x) * (8.0 - 16.0 * x)
    if kind == 4:
        if x <= 0.0 or x >= 1.0:
            return 0.0
        return 0.5 * p / 1.2 * x ** 0.3 * (1 - x) ** 0.2 * (0.3 / x - 0.2 / (1 - x))
    if kind == 5:
        return p * math.pi * math.cos(math.pi * x)
    return -2 * p * x * math.exp(-p * x * x)


@njit(cache=True)
def _orbit1(kind, x, n, skip, p, q):
    for _ in range(skip):
        x = _f1(kind, x, p, q)
    out = np.empty(n + 1)
    out[0] = x
    for i in range(n):
        x = _f1(kind, x, p, q)
        out[i + 1] = x
    return out


@njit(cache=True)
def _bif(kind, ps, x0, skip, keep, q):
    n = len(ps)
    P, X = np.empty(n * keep), np.empty(n * keep)
    for i in range(n):
        x, p = x0, ps[i]
        for _ in range(skip):
            x = _f1(kind, x, p, q)
        for j in range(keep):
            x = _f1(kind, x, p, q)
            P[i * keep + j], X[i * keep + j] = p, x
    return P, X


@njit(cache=True)
def _lyap(kind, x, n, skip, p, q):
    for _ in range(skip):
        x = _f1(kind, x, p, q)
    s = 0.0
    for _ in range(n):
        x = _f1(kind, x, p, q)
        s += math.log(max(abs(_df1(kind, x, p, q)), 1e-300))
    return s / n


@njit(cache=True)
def _lyap_many(kind, ps, x0, n, skip, q):
    out = np.empty(len(ps))
    for i in range(len(ps)):
        out[i] = _lyap(kind, x0, n, skip, ps[i], q)
    return out


@njit(cache=True)
def _lyap_fd(kind, x, n, skip, p, q, d0, every):
    for _ in range(skip):
        x = _f1(kind, x, p, q)
    y, s, m = x + d0, 0.0, 0
    for _ in range(n // every):
        for _ in range(every):
            x = _f1(kind, x, p, q)
            y = _f1(kind, y, p, q)
        d = abs(y - x)
        if d == 0.0:
            d = 1e-300
        s += math.log(d / d0)
        m += every
        y = x + d0 if y >= x else x - d0
    return s / m


@njit(cache=True)
def _laminar(mu, x, n, skip, tol):
    for _ in range(skip):
        x = mu * x * (1 - x)
    lam, nl, bur, nb, run, brun = 0, 0, 0, 0, 0, 0
    for _ in range(n):
        y = mu * x * (1 - x)
        z = mu * y * (1 - y)
        w = mu * z * (1 - z)
        if abs(w - x) < tol:
            run += 1
            if brun > 0:
                bur += brun
                nb += 1
                brun = 0
        else:
            brun += 1
            if run > 0:
                lam += run
                nl += 1
                run = 0
        x = y
    return lam, nl, bur, nb


@njit(cache=True)
def _hen_orbit(a, b, x, y, n, skip):
    for _ in range(skip):
        x, y = 1 - a * x * x + y, b * x
        if abs(x) > 1e6:
            return np.full((n + 1, 2), np.nan)
    out = np.empty((n + 1, 2))
    out[0, 0], out[0, 1] = x, y
    for i in range(n):
        x, y = 1 - a * x * x + y, b * x
        if abs(x) > 1e6:
            return np.full((n + 1, 2), np.nan)
        out[i + 1, 0], out[i + 1, 1] = x, y
    return out


@njit(cache=True)
def _hen_bif(alphas, b, x0, y0, skip, keep):
    n = len(alphas)
    P, X = np.full(n * keep, np.nan), np.full(n * keep, np.nan)
    for i in range(n):
        a, x, y, ok = alphas[i], x0, y0, True
        for _ in range(skip):
            x, y = 1 - a * x * x + y, b * x
            if abs(x) > 1e6:
                ok = False
                break
        if not ok:
            continue
        for j in range(keep):
            x, y = 1 - a * x * x + y, b * x
            if abs(x) > 1e6:
                break
            P[i * keep + j], X[i * keep + j] = a, x
    return P, X


@njit(cache=True)
def _hen_qr(a, b, x, y, n, skip):
    for _ in range(skip):
        x, y = 1 - a * x * x + y, b * x
    q11, q21, q12, q22, s1, s2 = 1.0, 0.0, 0.0, 1.0, 0.0, 0.0
    for _ in range(n):
        j11 = -2 * a * x
        x, y = 1 - a * x * x + y, b * x
        a1, a2 = j11 * q11 + q21, b * q11
        c1, c2 = j11 * q12 + q22, b * q12
        r = math.sqrt(a1 * a1 + a2 * a2)
        q11, q21 = a1 / r, a2 / r
        t = q11 * c1 + q21 * c2
        c1, c2 = c1 - t * q11, c2 - t * q21
        r2 = math.sqrt(c1 * c1 + c2 * c2)
        q12, q22 = c1 / r2, c2 / r2
        s1 += math.log(r)
        s2 += math.log(r2)
    return s1 / n, s2 / n


@njit(cache=True)
def _hen_fd(a, b, x, y, n, skip, d0, every):
    for _ in range(skip):
        x, y = 1 - a * x * x + y, b * x
    u, v, s, m = x + d0, y, 0.0, 0
    for _ in range(n // every):
        for _ in range(every):
            x, y = 1 - a * x * x + y, b * x
            u, v = 1 - a * u * u + v, b * u
        d = math.sqrt((u - x) ** 2 + (v - y) ** 2)
        s += math.log(d / d0)
        m += every
        u, v = x + (u - x) * d0 / d, y + (v - y) * d0 / d
    return s / m


@njit(cache=True)
def _ikeda(A, B, C, phi, x, y, n, skip):
    for _ in range(skip):
        t = phi - C / (1 + x * x + y * y)
        c, s = math.cos(t), math.sin(t)
        x, y = A + B * (x * c - y * s), B * (x * s + y * c)
    out = np.empty((n + 1, 2))
    out[0, 0], out[0, 1] = x, y
    q11, q21, q12, q22, s1, s2 = 1.0, 0.0, 0.0, 1.0, 0.0, 0.0
    for i in range(n):
        d = 1 + x * x + y * y
        t = phi - C / d
        c, s = math.cos(t), math.sin(t)
        tx, ty = 2 * C * x / (d * d), 2 * C * y / (d * d)
        g, h = x * s + y * c, x * c - y * s
        j11, j12 = B * (c - g * tx), B * (-s - g * ty)
        j21, j22 = B * (s + h * tx), B * (c + h * ty)
        x, y = A + B * h, B * g
        out[i + 1, 0], out[i + 1, 1] = x, y
        a1, a2 = j11 * q11 + j12 * q21, j21 * q11 + j22 * q21
        c1, c2 = j11 * q12 + j12 * q22, j21 * q12 + j22 * q22
        r = math.sqrt(a1 * a1 + a2 * a2)
        q11, q21 = a1 / r, a2 / r
        u = q11 * c1 + q21 * c2
        c1, c2 = c1 - u * q11, c2 - u * q21
        r2 = math.sqrt(c1 * c1 + c2 * c2)
        q12, q22 = c1 / r2, c2 / r2
        s1 += math.log(r)
        s2 += math.log(r2)
    return out, s1 / n, s2 / n


def _k(kind):
    return KINDS[kind] if isinstance(kind, str) else kind


def orbit1(kind, p, x0, n, skip=0, q=0.0):
    """一維映射的軌道 [x_skip, …, x_{skip+n}]（長度 n+1，等間隔的迭代次數）。"""
    return _orbit1(_k(kind), float(x0), int(n), int(skip), float(p), float(q))


def bif_points(kind, ps, x0=0.1, skip=500, keep=50, q=0.0):
    """分岔圖：每個參數都從 x0 重新開始（書上的 first iterative method），丟 skip、留 keep -> (P, X) 扁平陣列。"""
    return _bif(_k(kind), np.asarray(ps, float), float(x0), int(skip), int(keep), float(q))


def lyap1(kind, p, x0=0.1, n=50000, skip=0, q=0.0):
    """切線法（定義 14.3）：丟 skip 步後 n 步的 ln|f'(x_i)| 平均。"""
    return float(_lyap(_k(kind), float(x0), int(n), int(skip), float(p), float(q)))


def lyap1_fd(kind, p, x0=0.1, n=2000000, skip=1000, q=0.0, d0=1e-9, every=5):
    """有限差分（第二法）：兩條軌道每 every 步量距離、拉回 d0。"""
    return float(_lyap_fd(_k(kind), float(x0), int(n), int(skip), float(p), float(q), float(d0), int(every)))


def lyap_curve(mus, x0=0.1, n=20000, skip=1000, kind="logistic", q=0.0):
    return _lyap_many(_k(kind), np.asarray(mus, float), float(x0), int(n), int(skip), float(q))


def period_of(o, tol=1e-6, nmax=64):
    """o 是一維序列（已過暫態）：最小週期；nmax 內不週期回傳 0。"""
    o = np.asarray(o, float)
    for p in range(1, nmax + 1):
        if len(o) > 2 * p and np.max(np.abs(o[p:] - o[:-p])) < tol:
            return p
    return 0


# ---------------------------------------------------------------- 帳篷映射（精確）
def tent(x, mu=2):
    """式 (14.1)。Fraction 進就是精確的；x < 1/2 用比較，不轉浮點。"""
    return mu * x if x < Fraction(1, 2) else mu * (1 - x)


def tent_orbit(x0, mu, n):
    return iterate(lambda x: tent(x, mu), x0, n)


def tent_cycle(x0, mu, nmax=100000):
    """精確迭代：回傳 (前段長度, 週期)；nmax 內沒有重複回傳 (None, None)。"""
    seen, x = {}, x0
    for k in range(nmax):
        if x in seen:
            return seen[x], k - seen[x]
        seen[x] = k
        x = tent(x, mu)
    return None, None


def tent_kinks(mu, N):
    """T^N 的折點：-> (xs, ys) 都是 Fraction 串列（含 0、1），相鄰兩點之間 T^N 是直線。"""
    xs = {Fraction(0), Fraction(1), Fraction(1, 2)}
    half = Fraction(1, 2)
    cur = {half}
    for _ in range(N - 1):
        nxt = set()
        for y in cur:
            a, b = y / mu, 1 - y / mu        # 兩支的反函數
            if a < half:
                nxt.add(a)
            if b >= half and b <= 1:
                nxt.add(b)
        nxt = {z for z in nxt if 0 <= z <= 1}
        xs |= nxt
        cur = nxt
    xs = sorted(xs)

    def TN(x):
        for _ in range(N):
            x = tent(x, mu)
        return x
    return xs, [TN(x) for x in xs]


def tent_fixed(mu, N):
    """T^N(x) = x 的全部解（Fraction，由小到大）；μ = 1 那種整段不動的情形不用這支。"""
    xs, ys = tent_kinks(mu, N)
    out = set()
    for i in range(len(xs) - 1):
        x0, x1, y0, y1 = xs[i], xs[i + 1], ys[i], ys[i + 1]
        s = (y1 - y0) / (x1 - x0)
        if s == 1:
            continue
        x = (y0 - s * x0) / (1 - s)
        if x0 <= x <= x1:
            out.add(x)
    return sorted(out)


def tent_period(mu, N):
    """最小週期恰為 N 的點（Fraction，由小到大）。"""
    pts = set(tent_fixed(mu, N))
    for d in range(1, N):
        if N % d == 0:
            pts -= set(tent_fixed(mu, d))
    return sorted(pts)


def prime_count(N):
    """μ = 2 帳篷、μ = 4 logistic：最小週期恰為 N 的點數（書上的遞迴：2^N 減去真因數的個數；第二法 moebius_count）。"""
    return 2 ** N - sum(prime_count(d) for d in range(1, N) if N % d == 0)


def moebius_count(N):
    def mob(n):
        r, p = 1, 2
        while p * p <= n:
            if n % p == 0:
                n //= p
                if n % p == 0:
                    return 0
                r = -r
            p += 1
        return -r if n > 1 else r
    return sum(mob(d) * 2 ** (N // d) for d in range(1, N + 1) if N % d == 0)


def float_collapse(x0, mu=2.0, nmax=5000):
    """浮點迭代第幾步變成 0（二進位左移，53 位用完）；沒有回傳 None。"""
    x = float(x0)
    for k in range(1, nmax + 1):
        x = mu * x if x < 0.5 else mu * (1 - x)
        if x == 0.0:
            return k
    return None


def prog14a(x0, n):
    """Program 14a 的分支（x < 1/2、x > 1/2；x = 1/2 兩支都不走）照原樣 -> list[Fraction]。"""
    x, out = Fraction(x0), [Fraction(x0)]
    for _ in range(n):
        if x < Fraction(1, 2):
            x = 2 * x
        elif x > Fraction(1, 2):
            x = 2 - 2 * x
        out.append(x)
    return out


def tent_bands(mu):
    """吸引區間的端點：c1 = μ/2、c2 = T(c1)、c3、c4；1 < μ < √2 時兩段 [c2, c4]、[c3, c1]；√2 ≤ μ ≤ 2 時一段 [c2, c1]（非書上）。"""
    c1 = mu / 2
    c2 = mu * (1 - c1)
    c3 = tent(c2, mu)
    c4 = tent(c3, mu)
    return dict(c1=c1, c2=c2, c3=c3, c4=c4, two=mu < math.sqrt(2))


def fold_frames(K=4, n=1200, per=12):
    """拉開、摺回的點列（FoldBar 用）：u 在 [0,1) 均勻 n 點；第 k 步先拉長成 2 倍、再以 x = 1 為軸把右半翻過來 -> (F, n, 2)，F = K·per + 1，座標 x ∈ [0,2]、y ≥ 0。
    每 per 幀是一次 T（μ = 2）；x 的順序就是 u 的順序，分色時照索引切（group）。"""
    u = (np.arange(n) + 0.5) / n
    fr = []
    for k in range(K):
        for j in range(per):
            s = j / per
            if s < 0.5:
                w = 2 * s
                fr.append(np.column_stack([(1 + w) * u, 0 * u]))
            else:
                w = 2 * (s - 0.5)
                x = 2 * u
                r = x - 1
                th = np.pi * w
                X = np.where(x <= 1, x, 1 + r * np.cos(th))
                Y = np.where(x <= 1, 0.0, r * np.sin(th))
                fr.append(np.column_stack([X, Y]))
        u = np.where(u < 0.5, 2 * u, 2 * (1 - u))
    fr.append(np.column_stack([u, 0 * u]))
    return np.array(fr)


# ---------------------------------------------------------------- logistic
def logistic(x, mu):
    return mu * x * (1 - x)


def log_cycle2(mu):
    """式 (14.4) 之後的兩個週期 2 點 (x_{2,1}, x_{2,2})（x_{2,1} 大）；μ < 3 回傳 None。"""
    if mu < 3:
        return None
    r = math.sqrt((mu - 3) * (mu + 1))
    return (mu + 1 + r) / (2 * mu), (mu + 1 - r) / (2 * mu)


def mult_fix(mu):
    """x_{1,2} 的倍率 2 − μ。"""
    return 2 - mu


def mult_2(mu):
    """週期 2 的倍率 (f²)′ = 4 + 2μ − μ²（非書上的閉式；第二法 cycle_mult）。"""
    return 4 + 2 * mu - mu * mu


def cycle_mult(kind, p, x0, per, skip=200000, q=0.0):
    """穩定週期 per 的倍率：先迭代到軌道上，再連乘 f′。"""
    o = orbit1(kind, p, x0, per - 1, skip, q)
    return float(np.prod([_df1(_k(kind), float(x), float(p), float(q)) for x in o]))


def log_path(n=60):
    """logistic 的倍率路徑 -> dict(mu, mult)：μ 從 1 走到 b3，依序是 x_{1,2}、週期 2、週期 4 的倍率；每次出 −1 就換下一條軌道（從 +1 開始）。
    mult (N,2)（兩欄相同）給 MultiplierDisk.track。μ 不是等間隔（三段各 n 點）。"""
    b = feig_bk(3)
    mus1 = np.linspace(1.0, 3.0, n)
    mus2 = np.linspace(3.0, float(b[1]), n)
    mus3 = np.linspace(float(b[1]) + 1e-6, float(b[2]) - 1e-6, n)
    m3 = [_mult4(m) for m in mus3]
    mus = np.concatenate([mus1, mus2, mus3])
    mult = np.concatenate([mult_fix(mus1), mult_2(mus2), np.array(m3)])
    return dict(mu=mus, mult=np.column_stack([mult, mult]))


def _mult4(mu):
    """週期 4 的倍率（牛頓法解 f⁴(x) = x，從上一條週期 2 分裂的點開始）。"""
    x = 0.5
    for _ in range(40000):
        x = mu * x * (1 - x)
    for _ in range(50):
        v, d = x, 1.0
        for _ in range(4):
            d *= mu * (1 - 2 * v)
            v = mu * v * (1 - v)
        if abs(d - 1) < 1e-14:
            break
        dx = (v - x) / (1 - d)
        x += dx
        if abs(dx) < 1e-15:
            break
    d, v = 1.0, x
    for _ in range(4):
        d *= mu * (1 - 2 * v)
        v = mu * v * (1 - v)
    return d


def _mp():
    import mpmath
    return mpmath


_FEIG = {}


def _log_jet(mp, mu, x, n):
    """f^n 在 (x, μ) 的值與偏導：-> (v, v_x, v_μ, v_xx, v_xμ)。"""
    v, vx, vm, vxx, vxm = x, mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0)
    for _ in range(n):
        fv, fm, fvm = mu * (1 - 2 * v), v * (1 - v), 1 - 2 * v
        vxx, vxm, vx, vm, v = -2 * mu * vx * vx + fv * vxx, -2 * mu * vx * vm + fvm * vx + fv * vxm, fv * vx, fm + fv * vm, mu * v * (1 - v)
    return v, vx, vm, vxx, vxm


def feig_bk(kmax=8):
    """b_1, b_2, …, b_kmax（週期 2^{k−1} 失穩）：牛頓法同時解 f^n(x) = x、(f^n)′(x) = −1，50 位 -> list[mpf]。"""
    if len(_FEIG.get("b", [])) >= kmax:
        return _FEIG["b"][:kmax]
    mp = _mp()
    mp.mp.dps = 50
    B = [mp.mpf(3), 1 + mp.sqrt(6)]
    for k in range(3, kmax + 1):
        mu, x, n = B[-1] + (B[-1] - (B[-2])) / mp.mpf("4.669"), mp.mpf(1) / 2, 2 ** (k - 1)
        for _ in range(60):
            v, vx, vm, vxx, vxm = _log_jet(mp, mu, x, n)
            d = mp.lu_solve(mp.matrix([[vx - 1, vm], [vxx, vxm]]), mp.matrix([x - v, -1 - vx]))
            x, mu = x + d[0], mu + d[1]
            if abs(d[0]) + abs(d[1]) < mp.mpf(10) ** -42:
                break
        B.append(mu)
    _FEIG["b"] = B
    return B[:kmax]


def _super_series(key, kmax):
    """超穩定參數 s_k：週期 2^k 的軌道經過臨界點。key：logistic、sine、gauss8（x → e^{−8x²} + β）、quartic（x → 1 − a x⁴；z = 4，另一個普適類）。"""
    tag = "s_" + key
    if len(_FEIG.get(tag, [])) >= kmax:
        return _FEIG[tag][:kmax]
    mp = _mp()
    mp.mp.dps = 50
    if key == "logistic":
        crit, S, d0, f = mp.mpf(1) / 2, [mp.mpf(2), 1 + mp.sqrt(5)], mp.mpf("4.669"), lambda x, p: (p * x * (1 - x), p * (1 - 2 * x), x * (1 - x))
    elif key == "sine":
        crit, S, d0 = mp.mpf(1) / 2, [mp.mpf(1) / 2, mp.mpf("0.77773"), mp.mpf("0.84638")], mp.mpf("4.669")
        f = lambda x, p: (p * mp.sin(mp.pi * x), p * mp.pi * mp.cos(mp.pi * x), mp.sin(mp.pi * x))
    elif key == "gauss8":
        crit, S, d0 = mp.mpf(0), [mp.mpf(-1), mp.mpf("-0.86577"), mp.mpf("-0.81222")], mp.mpf("4.669")
        f = lambda x, p: (mp.exp(-8 * x * x) + p, -16 * x * mp.exp(-8 * x * x), mp.mpf(1))
    else:
        crit, S, d0 = mp.mpf(0), [mp.mpf(1), mp.mpf("1.50396"), mp.mpf("1.58226")], mp.mpf("7.28")
        f = lambda x, p: (1 - p * x ** 4, -4 * p * x ** 3, -x ** 4)
    first = 1 if key == "quartic" else 0                      # quartic 的 S[0] 是週期 2

    def refine(p, k):
        n = 2 ** k
        for _ in range(100):
            v, vp = crit, mp.mpf(0)
            for _ in range(n):
                y, dx, dp = f(v, p)
                vp = dp + dx * vp
                v = y
            d = (v - crit) / vp
            p -= d
            if abs(d) < mp.mpf(10) ** -42:
                break
        return p
    S = [S[0], S[1]] + ([] if len(S) == 2 else [S[2]])
    S = [refine(s, first + i) if not (key == "logistic" or i == 0) else s for i, s in enumerate(S)]
    while len(S) < kmax:
        S.append(refine(S[-1] + (S[-1] - S[-2]) / d0, first + len(S)))
    _FEIG[tag] = S
    return S[:kmax]


def feig_sk(kmax=12):
    return _super_series("logistic", kmax)


def ratios(seq):
    """(a_k − a_{k−1})/(a_{k+1} − a_k) -> list[float]；第 1 個是 (a_2 − a_1)/(a_3 − a_2)。"""
    return [float((seq[i] - seq[i - 1]) / (seq[i + 1] - seq[i])) for i in range(1, len(seq) - 1)]


def feig_limit(seq):
    """Aitken 外插：序列的極限。"""
    d = (seq[-2] - seq[-3]) / (seq[-1] - seq[-2])
    return float(seq[-1] + (seq[-1] - seq[-2]) / (d - 1))


def period3(target=1):
    """週期 3 的 μ：(f³)′ = target 的解（target = 1：切分岔，窗的開始 1 + √8；−1：窗裡的倍週期；0：超穩定）-> (μ, x)。"""
    mp = _mp()
    mp.mp.dps = 50
    guess = {1: ("3.8284271", "0.5143"), -1: ("3.8415", "0.48"), 0: ("3.8319", "0.5")}[target]
    mu, x = mp.mpf(guess[0]), mp.mpf(guess[1])
    for _ in range(80):
        v, vx, vm, vxx, vxm = _log_jet(mp, mu, x, 3)
        d = mp.lu_solve(mp.matrix([[vx - 1, vm], [vxx, vxm]]), mp.matrix([x - v, target - vx]))
        x, mu = x + d[0], mu + d[1]
        if abs(d[0]) + abs(d[1]) < mp.mpf(10) ** -40:
            break
    return mu, x


def intermit(mu, x0=0.2, n=4000000, skip=1000, tol=0.01):
    """間歇性的統計：|f³(x) − x| < tol 算層流 -> dict(lam 平均層流長度, burst 平均爆發長度, frac 層流占的比例, n_lam)。"""
    lam, nl, bur, nb = _laminar(float(mu), float(x0), int(n), int(skip), float(tol))
    return dict(lam=lam / max(nl, 1), burst=bur / max(nb, 1), frac=lam / max(lam + bur, 1), n_lam=int(nl))


def intermit_series(mu, x0=0.2, n=240, skip=100, tol=0.01):
    """-> dict(x (n+1,)、spans list[(n0, n1)] 爆發的區段)。n 是迭代次數（等間隔）。"""
    x = orbit1("logistic", mu, x0, n + 3, skip)
    f3 = x[3:]
    bad = np.abs(f3 - x[:-3]) >= tol
    spans, i = [], 0
    while i < len(bad):
        if bad[i]:
            j = i
            while j + 1 < len(bad) and bad[j + 1]:
                j += 1
            spans.append((i, j + 1))
            i = j + 1
        i += 1
    return dict(x=x[:n + 1], spans=spans)


# ---------------------------------------------------------------- 高斯映射
def gauss(x, alpha, beta):
    return np.exp(-alpha * x * x) + beta


def gauss_fixed(alpha, beta):
    """G(x) = x 的全部實根（由小到大）。"""
    xs = np.linspace(-3.00123, 3.00771, 240017)
    g = gauss(xs, alpha, beta) - xs
    idx = np.nonzero(g[:-1] * g[1:] < 0)[0]
    out = []
    for i in idx:
        a, b = xs[i], xs[i + 1]
        for _ in range(70):
            c = 0.5 * (a + b)
            if (math.exp(-alpha * a * a) + beta - a) * (math.exp(-alpha * c * c) + beta - c) <= 0:
                b = c
            else:
                a = c
        out.append(0.5 * (a + b))
    return out


def gauss_slope(x, alpha):
    return -2 * alpha * x * math.exp(-alpha * x * x)


def gauss_pd(alpha):
    """x 上的主枝（最右邊的不動點）倍率等於 −1 的兩個 β：2αx e^{−αx²} = 1 的兩根 -> (β_1, β_2)（α > e/2 才有）。"""
    g = lambda x: 2 * alpha * x * math.exp(-alpha * x * x) - 1
    xm = 1 / math.sqrt(2 * alpha)
    res = []
    for a, b in ((1e-9, xm), (xm, 3.0)):
        fa = g(a)
        for _ in range(80):
            c = 0.5 * (a + b)
            if fa * g(c) <= 0:
                b = c
            else:
                a, fa = c, g(c)
        x = 0.5 * (a + b)
        res.append(x - math.exp(-alpha * x * x))
    return tuple(res)


def gauss_path(alpha, betas):
    """主枝的倍率 (N,2)（兩欄相同），給 MultiplierDisk.track；betas 等間隔。"""
    m = [gauss_slope(max(gauss_fixed(alpha, float(b)) + [0.0] if abs(float(b) + 1) < 1e-12 else gauss_fixed(alpha, float(b))), alpha) for b in betas]
    return np.column_stack([m, m])


# ---------------------------------------------------------------- 應用
def blood(c, a):
    """式 (14.6)。"""
    return (1 - a) * c + BLOOD["b"] * c ** BLOOD["r"] * math.exp(-BLOOD["s"] * c)


def blood_fixed(a):
    """不動點與倍率 -> list[(c, f′(c))]（含 c = 0）。"""
    g = lambda c: BLOOD["b"] * c ** 7 * math.exp(-BLOOD["s"] * c) - a
    cs = np.linspace(1e-3, 3.0, 30001)
    v = np.array([g(float(c)) for c in cs])
    out = [(0.0, 1 - a)]
    for i in np.nonzero(v[:-1] * v[1:] < 0)[0]:
        lo, hi = float(cs[i]), float(cs[i + 1])
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if g(lo) * g(mid) <= 0:
                hi = mid
            else:
                lo = mid
        c = 0.5 * (lo + hi)
        out.append((c, float(_df1(3, c, float(a), 0.0))))
    return out


def day_fixed(B):
    """式 (14.7) 非零的不動點與倍率 -> (k, F′(k))（第二法：直接迭代只對穩定的成立）。"""
    lo, hi = 1e-6, 1 - 1e-9
    g = lambda k: float(_f1(4, k, float(B), 0.0)) - k
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(lo) * g(mid) <= 0:
            hi = mid
        else:
            lo = mid
    k = 0.5 * (lo + hi)
    return k, float(_df1(4, k, float(B), 0.0))


def neuro_f(p):
    """式 (14.10)，參數 NEURO。"""
    s = lambda t: 1 / (1 + math.exp(-t))
    N = NEURO
    return np.array([N["th1"] + N["w11"] * s(p[0]) + N["w12"] * s(p[1]), N["th2"] + N["w21"] * s(p[0])])


def neuro_fixed():
    """一維化：y = θ2 + w21 σ(x) 代入，h(x) = 0 的全部根；-> list[(x, y)]。"""
    N, s = NEURO, (lambda t: 1 / (1 + np.exp(-t)))
    h = lambda x: N["th1"] + N["w11"] * s(x) + N["w12"] * s(N["th2"] + N["w21"] * s(x)) - x
    xs = np.linspace(-40.0, 20.0, 600011)
    v = h(xs)
    out = []
    for i in np.nonzero(v[:-1] * v[1:] < 0)[0]:
        a, b = float(xs[i]), float(xs[i + 1])
        for _ in range(70):
            c = 0.5 * (a + b)
            if h(a) * h(c) <= 0:
                b = c
            else:
                a = c
        x = 0.5 * (a + b)
        out.append((x, float(N["th2"] + N["w21"] * s(x))))
    return out


def neuro_eig(p):
    N = NEURO
    ds = lambda t: math.exp(-t) / (1 + math.exp(-t)) ** 2
    J = np.array([[N["w11"] * ds(p[0]), N["w12"] * ds(p[1])], [N["w21"] * ds(p[0]), 0.0]])
    return J, np.sort(np.linalg.eigvals(J))


def ikeda(E, A=1.0, B=0.9, C=6.0, phi=0.4):
    """式 (14.8)（複數）。"""
    return A + B * E * cmath.exp(1j * (phi - C / (1 + abs(E) ** 2)))


def ikeda_inv(E, A=1.0, B=0.9, C=6.0, phi=0.4):
    """習題 14.9(c) 的反映射。"""
    return (E - A) / B * cmath.exp(-1j * (phi - C * B ** 2 / (B ** 2 + abs(E - A) ** 2)))


def ikeda_orbit(n=20000, skip=1000, z0=(0.1, 0.1)):
    """-> (out (n+1,2), h1, h2)：QR 的兩個 Lyapunov 指數（和應等於 2 ln B）。參數 IKEDA（非書上）。"""
    P = IKEDA
    out, h1, h2 = _ikeda(P["A"], P["B"], P["C"], P["phi"], float(z0[0]), float(z0[1]), int(n), int(skip))
    return out, float(h1), float(h2)


def infl_map(U, I, b, c=0.18, m=2.0, beta1=-2.5, beta2=20.0):
    f = lambda u: beta1 + beta2 * math.exp(-u)
    return U - b * (m - I), I - (1 - c) * f(U) + f(U - b * (m - I))


def infl_fixed(beta1=-2.5, beta2=20.0, m=2.0):
    return math.log(-beta2 / beta1), m


def infl_eig(b, c=0.18):
    """習題 14.10 的閉式 1 − 5b/4 ± √(25b² − 40bc)/4 -> (λ1, λ2)。"""
    r = cmath.sqrt(25 * b * b - 40 * b * c)
    return 1 - 5 * b / 4 + r / 4, 1 - 5 * b / 4 - r / 4


# ---------------------------------------------------------------- Hénon
def henon_orbit(alpha, beta, x0=0.1, y0=0.0, n=10000, skip=0):
    """(n+1, 2)；逃到無窮就回傳全 nan。"""
    return _hen_orbit(float(alpha), float(beta), float(x0), float(y0), int(n), int(skip))


def henon_fixed(alpha, beta):
    """(x_-, y_-), (x_+, y_+)（p. 372）。"""
    r = math.sqrt((1 - beta) ** 2 + 4 * alpha)
    a, b = ((beta - 1) - r) / (2 * alpha), ((beta - 1) + r) / (2 * alpha)
    return (a, beta * a), (b, beta * b)


def henon_J(alpha, beta, x):
    return np.array([[-2 * alpha * x, 1.0], [beta, 0.0]])


def henon_eig(alpha, beta, x):
    """−αx ± √(α²x² + β)（解答 14.8(a)）-> (λ1, λ2)，λ1 較大。"""
    r = cmath.sqrt(alpha * alpha * x * x + beta)
    v = (-alpha * x + r, -alpha * x - r)
    return tuple(float(z.real) if abs(z.imag) < 1e-14 else z for z in v)


def henon_a1(beta):
    """週期 1 → 2 的 α：3(1 − β)²/4（習題 14.8(a)）。"""
    return 3 * (1 - beta) ** 2 / 4


def henon_a2(beta):
    """週期 2 → 4 的 α：5(1 − β)²/4 + β（非書上）。"""
    return 5 * (1 - beta) ** 2 / 4 + beta


def henon_cycle2(alpha, beta):
    """週期 2 的兩個 x：((1 − β) ± √(4α − 3(1 − β)²))/(2α)（非書上）。"""
    r = math.sqrt(4 * alpha - 3 * (1 - beta) ** 2)
    return ((1 - beta) + r) / (2 * alpha), ((1 - beta) - r) / (2 * alpha)


def henon_qr(alpha, beta, x0=0.1, y0=0.0, n=2000000, skip=1000):
    """QR 法 -> (h1, h2)；h1 + h2 = ln|β|。"""
    h1, h2 = _hen_qr(float(alpha), float(beta), float(x0), float(y0), int(n), int(skip))
    return float(h1), float(h2)


def henon_fd(alpha, beta, x0=0.1, y0=0.0, n=2000000, skip=1000, d0=1e-9, every=5):
    """有限差分的最大指數（第二法）。"""
    return float(_hen_fd(float(alpha), float(beta), float(x0), float(y0), int(n), int(skip), float(d0), int(every)))


def prog14e(steps=490):
    """Program 14e 照原樣（i 從 0 起，除以最後一個 i）-> (h1, h2)。"""
    a, b, x, y = 1.2, 0.4, 0.0, 0.0
    v1, v2, h1, h2 = np.array([1.0, 0.0]), np.array([0.0, 1.0]), 0.0, 0.0
    with np.errstate(all="ignore"):
        for i in range(steps):
            x, y = 1 - a * x * x + y, b * x
            J = np.array([[-2 * a * x, 1.0], [b, 0.0]])
            v1, v2 = J.dot(v1), J.dot(v2)
            d1, d2 = np.dot(v1, v1), np.dot(v1, v2)
            v2 = v2 - (d2 / d1) * v1
            area = v1[0] * v2[1] - v1[1] * v2[0]
            h1 = np.log(np.sqrt(d1)) / np.float64(i)
            h2 = np.log(area) / np.float64(i) - h1
    return float(h1), float(h2)


def henon_square(alpha=1.2, beta=0.4, k=2, n=801):
    """邊長 2 的正方形邊界 -> frames (k+1, 4n, 2)：第 j 幀是迭代 j 次（給 FrameCurve）；閉合。"""
    t = np.linspace(-1, 1, n, endpoint=False)
    sq = np.vstack([np.column_stack([t, -1 + 0 * t]), np.column_stack([1 + 0 * t, t]), np.column_stack([-t, 1 + 0 * t]), np.column_stack([-1 + 0 * t, -t])])
    fr = [sq]
    for _ in range(k):
        q = fr[-1]
        fr.append(np.column_stack([1 - alpha * q[:, 0] ** 2 + q[:, 1], beta * q[:, 0]]))
    return np.array(fr)


def polygon_area(q):
    x, y = q[:, 0], q[:, 1]
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def ex7_map(x, y):
    """習題 14.7（用 Fraction 就是精確的）。"""
    return Fraction(3, 50) + Fraction(9, 10) * y - x * x if isinstance(x, Fraction) else 0.06 + 0.9 * y - x * x, x


def ex7_inv(x, y):
    return y, Fraction(10, 9) * (x - Fraction(3, 50) + y * y) if isinstance(x, Fraction) else (x - 0.06 + y * y) * 10 / 9


def ex7_cycle():
    """更正版：週期 2 的兩點 (x, 0.1 − x)，x = u/2，5u² − u − 1 = 0；-> ((x1, y1), (x2, y2))。"""
    u1, u2 = (1 + math.sqrt(21)) / 10, (1 - math.sqrt(21)) / 10
    return (u1 / 2, 0.1 - u1 / 2), (u2 / 2, 0.1 - u2 / 2)


# ---------------------------------------------------------------- 畫面數字
_C14 = {}


def _exact_pair(n=20):
    a, b = tent_orbit(Fraction(1, 5), Fraction(2), n), tent_orbit(Fraction(2001, 10000), Fraction(2), n)
    return [float(t) for t in a], [float(t) for t in b]


def _c_tent():
    F = Fraction
    ex1 = dict(
        I=[tent_orbit(F(k, 4), F(1, 2), 4) for k in (1, 2, 3)],
        II=[tent_orbit(F(k, 3), F(1), 4) for k in (1, 2)],
        III=[tent_orbit(F(3, 5), F(3, 2), 4), tent_orbit(F(6, 13), F(3, 2), 4), tent_orbit(F(1, 3), F(3, 2), 10)],
        IV=[tent_orbit(F(1, q), F(2), 8) for q in (3, 5, 7, 11)])
    a, b = _exact_pair(20)
    gap = [abs(x - y) for x, y in zip(a, b)]
    return dict(ex1=ex1, cases=[(0.5, 0.25), (1.0, 2 / 3), (1.5, 6 / 13), (2.0, 1 / 7)], periods=[("0", None), (1, "1/3"), (2, None), (3, None)],
                x=a, y=b, gap=gap, eps=1e-4, first_big=next(i for i, g in enumerate(gap) if g > 0.1))


def _c_exact():
    F = Fraction
    pre, per = tent_cycle(F(2001, 10000), F(2))
    o = tent_orbit(F(1, 3), F(3, 2), 200)
    dens = [t.denominator for t in o]
    return dict(collapse={k: float_collapse(v) for k, v in dict(a=0.2, b=0.2001, c=1 / 3, d=0.1).items()}, pre=pre, per=per, odd=625,
                dens=dens[:12], all_double=all(dens[i] == 2 ** i for i in range(1, 201)), bug=prog14a(F(1, 4), 4), right=tent_orbit(F(1, 4), F(2), 4),
                ex1=[tent_cycle(F(1, 4), F(2)), tent_cycle(F(1, 6), F(2)), tent_cycle(F(5, 7), F(2)), tent_cycle(F(1, 19), F(2))],
                orbit200=[float(t) for t in o])


def _c_periods():
    F = Fraction
    k2, k3 = tent_kinks(F(2), 2), tent_kinks(F(2), 3)
    fl = lambda v: [float(t) for t in v]
    return dict(T2=(fl(k2[0]), fl(k2[1])), T3=(fl(k3[0]), fl(k3[1])), T4=tuple(fl(v) for v in tent_kinks(F(2), 4)), f1=tent_fixed(F(2), 1), f2=tent_fixed(F(2), 2), f3=tent_fixed(F(2), 3),
                p2=tent_period(F(2), 2), p3=tent_period(F(2), 3), p4=tent_period(F(2), 4), count=[prime_count(N) for N in range(1, 11)],
                p10=prime_count(10), fix32=F(3, 5), cyc32=(F(6, 13), F(9, 13)), mu_gold=PHI,
                p3_15=tent_period(F(3, 2), 3), p2_15=tent_period(F(3, 2), 2), p1_95=tent_period(F(9, 5), 1), p2_95=tent_period(F(9, 5), 2), p3_95=tent_period(F(9, 5), 3),
                T2_15=tuple(fl(v) for v in tent_kinks(F(3, 2), 2)), T3_15=tuple(fl(v) for v in tent_kinks(F(3, 2), 3)),
                fix=[(m, m / (1 + m)) for m in (1.5, 2.0)], cyc=lambda m: (m / (1 + m * m), m * m / (1 + m * m)))


def _c_tentbif():
    ps = np.linspace(0.0, 1.999, 1600)
    P, X = bif_points("tent", ps, x0=0.1234, skip=2000, keep=60)
    return dict(P=P, X=X, sqrt2=math.sqrt(2), b15=tent_bands(1.5), b13=tent_bands(1.3), b19=tent_bands(1.9),
                L=[(m, math.log(m)) for m in (1.2, 1.5, 2.0)])


def _c_logistic():
    bs = feig_bk(3)
    mus = (2.0, 3.2, 3.5, 4.0)
    s = {m: orbit1("logistic", m, 0.2, 100) for m in mus}
    return dict(mus=mus, series=s, x12=dict((m, 1 - 1 / m) for m in (2.0, 2.5)), b1=3.0, b2=float(bs[1]), b3=float(bs[2]),
                c32=log_cycle2(3.2), c35=sorted(set(np.round(orbit1("logistic", 3.5, 0.2, 7, 20000), 6))),
                m32=mult_2(3.2), m_fix32=mult_fix(3.2), f2=lambda x, m: logistic(logistic(x, m), m), path=log_path(), f4_count=[prime_count(n) for n in (1, 2, 3, 4)],
                bif13=_bif13())


def _bif13():
    return bif_points("logistic", np.linspace(0.0, 3.5, 800), x0=0.1, skip=2000, keep=40)


def _c_ex5():
    mu = 0.032
    a, b = log_cycle2(100 * mu)
    return dict(book=0.011, r_book=1.1, x_book=100 * (1 - 1 / 1.1), lo=0.03, hi=(1 + math.sqrt(6)) / 100, mu=mu, cycle=(100 * b, 100 * a), disc_book=0.011 ** 2 * (100 * 0.011 + 1) * (100 * 0.011 - 3))


def _c_cascade():
    ps = np.linspace(2.5, 4.0, 1800)
    P, X = bif_points("logistic", ps, x0=0.1, skip=600, keep=120)
    P0, X0 = bif_points("logistic", np.linspace(0.0, 4.0, 2000), x0=0.1, skip=500, keep=50)
    b, s = feig_bk(9), feig_sk(12)
    return dict(P=P, X=X, P0=P0, X0=X0, b=[float(t) for t in b], r_b=ratios(b), s=[float(t) for t in s], r_s=ratios(s), mu_inf=feig_limit(s), mu_inf_b=feig_limit(b),
                delta=ratios(s)[-1])


def _c_universal():
    out = {}
    for k, kmax in (("logistic", 12), ("sine", 10), ("gauss8", 10), ("quartic", 9)):
        s = _super_series(k, kmax)
        out[k] = dict(s=[float(t) for t in s], r=ratios(s), delta=ratios(s)[-1], lim=feig_limit(s))
    return out


def _c_window():
    ps = np.linspace(3.5, 4.0, 1600)
    P, X = bif_points("logistic", ps, x0=0.1, skip=800, keep=150)
    ps2 = np.linspace(3.82, 3.86, 1400)
    P2, X2 = bif_points("logistic", ps2, x0=0.1, skip=4000, keep=200)
    m1, x1 = period3(1)
    m2, _ = period3(-1)
    m0, _ = period3(0)
    return dict(P=P, X=X, P2=P2, X2=X2, mu3=float(m1), mu3_pd=float(m2), mu3_super=float(m0), L383=lyap1("logistic", 3.83, 0.2, 2000000, 1000), L3829=lyap1("logistic", 3.8285, 0.2, 4000000, 20000),
                orbit3=sorted(set(np.round(orbit1("logistic", 3.83, 0.2, 5, 20000), 5))))


def _c_intermit():
    mus = (3.82, 3.825, 3.828, 3.8282, 3.8283, 3.8284, 3.82842)
    tab = {m: intermit(m) for m in mus}
    s = intermit_series(3.8282, 0.2, 300, 0)
    return dict(mus=mus, tab=tab, series=s, mu_c=1 + math.sqrt(8), book_mu=3.8282, f3=lambda x, m=3.8282: logistic(logistic(logistic(x, m), m), m))


def _c_lyap():
    mus = (0.5, 1.0, 2.1, 3.0, 3.5, 3.8282, 4.0)
    book = (-0.6932, -0.0003, -2.3025, -0.0002, -0.8720, 0.2632, 0.6932)
    rep = {m: lyap1("logistic", m, 0.1, 50000) for m in mus}
    lim = (math.log(0.5), 0.0, math.log(0.1), 0.0, _L35(), None, math.log(2))
    long3 = [lyap1("logistic", 3.8282, x0, 40000000, 1000) for x0 in (0.2, 0.37)]
    seeds = [lyap1("logistic", 3.8282, x0, 50000) for x0 in (0.1, 0.2, 0.3)]
    ms = np.linspace(3.0, 4.0, 801)
    Lc = lyap_curve(ms, 0.1, 20000, 2000)
    L14c = lyap_curve(ms, 0.1, 100, 0)
    P, X = bif_points("logistic", np.linspace(3.0, 4.0, 1200), x0=0.1, skip=600, keep=80)
    return dict(mus=mus, book=book, rep=rep, lim=lim, long=long3, seeds=seeds, ms=ms, Lc=Lc, L14c=L14c, P=P, X=X, ln2=math.log(2), tent=[(m, math.log(m)) for m in (0.5, 1.5, 2.0)],
                L32=math.log(abs(mult_2(3.2))) / 2, L383=lyap1("logistic", 3.83, 0.2, 2000000, 1000), L_sqrt2=0.5 * math.log(2), L_unstable=math.log(1.2))


def _L35():
    """μ = 3.5 的週期 4 軌道：¼ ln|Π f′|（精確的週期點，第二法）。"""
    return math.log(abs(cycle_mult("logistic", 3.5, 0.2, 4))) / 4


def _c_density():
    o = orbit1("logistic", 4.0, 0.2345, 2000000, 100)
    h, e = np.histogram(o, bins=20, range=(0, 1), density=True)
    cdf = lambda x: 2 / math.pi * np.arcsin(np.sqrt(x))
    exact = np.array([(cdf(e[i + 1]) - cdf(e[i])) / (e[i + 1] - e[i]) for i in range(20)])
    return dict(edges=e, hist=h, exact=exact, first=float(cdf(0.05)), mid=float(cdf(0.525) - cdf(0.475)), uniform=0.05, tent_hist=None)


def _c_gauss():
    b1, b2 = gauss_pd(4.0)
    bs = np.linspace(-1.0, 1.0, 241)
    P4, X4 = bif_points("gauss", np.linspace(-1, 1, 1500), x0=0.0, skip=3000, keep=64, q=4.0)
    return dict(beta_pd=(b1, b2), path=gauss_path(4.0, bs), betas=bs, inflect=1 / math.sqrt(8.0), slope_max=math.sqrt(8.0) * math.exp(-0.5), alpha_min=math.e / 2,
                P=P4, X=X4, seq={b: period_of(orbit1("gauss", b, 0.0, 512, 20000, 4.0)) for b in (-0.9, -0.6, -0.45, 0.0, 0.6)},
                counts={b: len(gauss_fixed(8.0, b)) for b in (0.5, -0.65, -0.9)})


def _c_bistable():
    ps = np.linspace(-1, 1, 1500)
    Pa, Xa = bif_points("gauss", ps, x0=0.0, skip=3000, keep=64, q=8.0)
    Pb, Xb = bif_points("gauss", ps, x0=-1.0, skip=3000, keep=64, q=8.0)
    Pc, Xc = bif_points("gauss", ps, x0=0.0, skip=3000, keep=64, q=20.0)
    Pd, Xd = bif_points("gauss_a", np.linspace(0, 20, 1500), x0=0.0, skip=3000, keep=64, q=-0.5)
    a0, b0 = orbit1("gauss", -1.0, 0.0, 3, 2000, 8.0), orbit1("gauss", -1.0, -1.0, 3, 2000, 8.0)
    beta_jump = _jump_beta()
    return dict(Pa=Pa, Xa=Xa, Pb=Pb, Xb=Xb, Pc=Pc, Xc=Xc, Pd=Pd, Xd=Xd, fix0=float(a0[-1]), fix1=float(b0[-1]), jump=beta_jump, slope=[abs(gauss_slope(float(a0[-1]), 8.0)), abs(gauss_slope(float(b0[-1]), 8.0))])


def _jump_beta():
    """α = 8：左邊的穩定不動點消失（鞍結）的 β：G(x) = x、G′(x) = 1 同時成立。"""
    a, b = -0.2, -0.05
    g = lambda x: 16 * (-x) * math.exp(-8 * x * x) - 1
    a, b = -0.7, -1 / math.sqrt(16.0)
    for _ in range(80):
        c = 0.5 * (a + b)
        if g(a) * g(c) <= 0:
            b = c
        else:
            a = c
    x = 0.5 * (a + b)
    return x - math.exp(-8 * x * x)


def _c_blood():
    P, X = bif_points("blood", np.linspace(0.05, 1.0, 1400), x0=0.9, skip=3000, keep=100)
    o2 = orbit1("blood", 0.2, 0.5, 2, 20000)
    o3 = orbit1("blood", 0.3, 0.5, 2, 20000)
    return dict(a2=blood_fixed(0.2), a3=blood_fixed(0.3), P=P, X=X, stable02=float(o2[-1]), cyc3=tuple(sorted(float(t) for t in o3[:2])), low=float(orbit1("blood", 0.2, 0.1, 1, 20000)[-1]))


def _c_day():
    B_max = 1.2 / (0.5 * 0.6 ** 0.3 * 0.4 ** 0.2)                      # F 的最大值在 k = 0.6；B 再大就超出 (0, m)
    P, X = bif_points("day", np.linspace(1.0, B_max - 1e-3, 1400), x0=0.3, skip=3000, keep=80)
    o = orbit1("day", 3.3, 0.3, 2, 20000)
    return dict(B1=day_fixed(1.0), B33=day_fixed(3.3), cyc=tuple(sorted(float(t) for t in o[:2])), P=P, X=X, book=(0.263, 0.873), B_max=B_max)


def _c_henon():
    a, be = 3 / 16, 0.5
    A, B = henon_fixed(a, be)
    return dict(alpha=a, beta=be, A=A, B=B, eigA=henon_eig(a, be, A[0]), eigB=henon_eig(a, be, B[0]), det=-0.4, a1=henon_a1(0.4), a2=henon_a2(0.4),
                decay=_b_decay())


def _b_decay(n=200000):
    a, b = 3 / 16, 0.5
    x, y = 4 / 3 + 0.05, 2 / 3
    o = _hen_orbit(a, b, x, y, n, 0)
    return dict(n=n, d0=0.05, d=float(abs(o[-1, 0] - 4 / 3)), scaled=float(abs(o[-1, 0] - 4 / 3) * math.sqrt(n)), theory=math.sqrt(32 / 3))


def _c_square():
    fr = henon_square(1.2, 0.4, 2)
    return dict(frames=fr, areas=[float(polygon_area(q)) for q in fr], box1=(float(fr[1, :, 0].min()), float(fr[1, :, 0].max())), box2=(float(fr[2, :, 0].min()), float(fr[2, :, 0].max())))


def _c_hperiod():
    b = 0.4
    out = {}
    for a in (0.2, 0.5, 0.9):
        o = henon_orbit(a, b, 0.1, 0.0, 16, 300000)
        p = period_of(o[:, 0], 1e-9, 8)
        out[a] = dict(period=p, pts=np.array(o[:p]))
    al = np.linspace(0.05, 0.6, 121)
    x = np.array([henon_fixed(t, b)[1][0] for t in al])
    eig = np.array([henon_eig(t, b, q) for t, q in zip(al, x)], dtype=complex)
    P, X = henon_bif_points(np.linspace(0.0, 1.25, 1500), b)
    return dict(tab=out, a1=henon_a1(b), a2=henon_a2(b), alphas=al, eig=eig, P=P, X=X, cyc5=henon_cycle2(0.5, b))


def henon_bif_points(alphas, beta=0.4, x0=0.1, y0=0.0, skip=2000, keep=64):
    """Hénon 的分岔圖（習題 14.8(b)）-> (P, X)，逃走的欄位略過。"""
    P, X = _hen_bif(np.asarray(alphas, float), float(beta), float(x0), float(y0), int(skip), int(keep))
    ok = np.isfinite(X)
    return P[ok], X[ok]


def _c_coexist():
    a, b = 0.97, 0.4
    u = henon_orbit(a, b, 0.1, 0.0, 6000, 200000)
    v = henon_orbit(a, b, 0.3, 0.3, 6000, 200000)
    return dict(alpha=a, beta=b, A=u, B=v, pA=period_of(u[:, 0], 1e-7, 16), pB=period_of(v[:, 0], 1e-7, 64), LA=henon_qr(a, b, 0.1, 0.0, 400000, 200000)[0], LB=henon_qr(a, b, 0.3, 0.3, 2000000, 200000)[0],
                a95=(period_of(henon_orbit(0.95, b, 0.1, 0.0, 256, 400000)[:, 0], 1e-7, 16), period_of(henon_orbit(0.95, b, 0.3, 0.3, 256, 400000)[:, 0], 1e-7, 16)))


def _c_attract():
    b = 0.4
    a1 = henon_orbit(1.0, b, 0.1, 0.0, 30000, 100)
    a2 = henon_orbit(1.2, b, 0.1, 0.0, 30000, 100)
    q = henon_qr(1.2, b, 0.1, 0.0, 8000000, 1000)
    q2 = henon_qr(1.2, b, 0.3, 0.3, 8000000, 1000)
    q1 = henon_qr(1.0, b, 0.1, 0.0, 8000000, 1000)
    return dict(A1=a1, A2=a2, h=q, h_b=q2, h10=q1, fd=henon_fd(1.2, b, 0.1, 0.0, 8000000), ln_b=math.log(0.4), book=(0.33916, -1.25654), prog=prog14e(490), prog_odd=prog14e(491),
                dky=1 + q[0] / abs(q[1]))


def _c_ex7():
    F = Fraction
    (a, b) = ex7_cycle()
    u = (1 + math.sqrt(21)) / 10
    pb = (u / 2, (0.1 - u) / 2)
    return dict(fix=[(F(-3, 10), F(-3, 10)), (F(1, 5), F(1, 5))], cycle=(a, b), book_pt=pb, book_err=abs(ex7_map(*ex7_map(*pb))[0] - pb[0]) + abs(ex7_map(*ex7_map(*pb))[1] - pb[1]), u=u)


def _c_ikeda():
    o, h1, h2 = ikeda_orbit(30000, 1000)
    return dict(P=o, h=(h1, h2), sum2=2 * math.log(IKEDA["B"]), par=dict(IKEDA))


def _c_neuro():
    fx = neuro_fixed()
    J, e = neuro_eig(fx[0])
    return dict(fixed=fx, J=J, eig=e, book=(-1.280, 1.695))


def _c_infl():
    b = 0.5
    return dict(fixed=infl_fixed(), bpd=4 / (2.5 * (2 - INFL["c"])), bc=1.6 * INFL["c"], eig=infl_eig(b), b=b)


_CARD14 = dict(tent=_c_tent, exact=_c_exact, periods=_c_periods, tentbif=_c_tentbif, logistic=_c_logistic, ex5=_c_ex5, cascade=_c_cascade, universal=_c_universal, window=_c_window,
               intermit=_c_intermit, lyap=_c_lyap, density=_c_density, gauss=_c_gauss, bistable=_c_bistable, blood=_c_blood, dayk=_c_day, henon=_c_henon, square=_c_square,
               hperiod=_c_hperiod, coexist=_c_coexist, attract=_c_attract, ex7=_c_ex7, ikeda=_c_ikeda, neuro=_c_neuro, infl=_c_infl)


def card14(part):
    """第 14 章的畫面數字（算一次就記住）。"""
    if part not in _C14:
        _C14[part] = _CARD14[part]()
    return _C14[part]


def check14():
    """第 14 章：每個例子、表、解答、書上錯誤都重算；第二法寫在各段。"""
    F = Fraction
    # ---------- 例 14.1（精確）
    h, one = F(1, 2), F(1)
    V = card14("tent")
    ex = V["ex1"]
    assert ex["I"][0][:4] == [F(1, 4), F(1, 8), F(1, 16), F(1, 32)] and ex["I"][1][:3] == [h, F(1, 4), F(1, 8)] and ex["I"][2][:4] == [F(3, 4), F(1, 8), F(1, 16), F(1, 32)]
    assert ex["I"][2][1] != F(3, 8) and all(ex["I"][j][n] == [F(1, 4), h][j] / 2 ** n for j in range(2) for n in range(5))      # 書上錯誤：x_1 = 1/8，不是 3/8（3/4 在右半支）
    assert ex["II"][0][:3] == [F(1, 3)] * 3 and ex["II"][1][:3] == [F(2, 3), F(1, 3), F(1, 3)]
    assert ex["III"][0][:3] == [F(3, 5)] * 3 and ex["III"][1][:4] == [F(6, 13), F(9, 13)] * 2
    assert ex["III"][2] == [F(1, 3), h, F(3, 4), F(3, 8), F(9, 16), F(21, 32), F(33, 64), F(93, 128), F(105, 256), F(315, 512), F(591, 1024)]
    assert ex["IV"][0][:3] == [F(1, 3), F(2, 3), F(2, 3)] and ex["IV"][1][:5] == [F(1, 5), F(2, 5), F(4, 5), F(2, 5), F(4, 5)]
    assert ex["IV"][2][:6] == [F(1, 7), F(2, 7), F(4, 7), F(6, 7), F(2, 7), F(4, 7)]
    assert ex["IV"][3][:8] == [F(k, 11) for k in (1, 2, 4, 8, 6, 10, 2, 4)]
    # 表 14.1（精確分數算的，逐項比書）
    tab2 = (0.2001, 0.4002, 0.8004, 0.3992, 0.7984, 0.4032, 0.8064, 0.3872, 0.7744, 0.4512, 0.9024, 0.1952, 0.3904, 0.7808, 0.4384, 0.8768, 0.2464, 0.4928, 0.9856, 0.0288, 0.0576)
    assert all(abs(a - b) < 1e-12 for a, b in zip(V["y"], tab2)) and all(abs(V["x"][k] - (0.2 if k == 0 else 0.4 if k % 2 else 0.8)) < 1e-12 for k in range(21))
    assert V["first_big"] == 10 and abs(V["gap"][9] - 0.0512) < 1e-12 and abs(V["gap"][10] - 0.1024) < 1e-12
    # 精確 vs 浮點（書上沒有；Program 14a 用 Rational 的理由）
    E = card14("exact")
    assert E["collapse"] == dict(a=55, b=55, c=55, d=56) and (E["pre"], E["per"]) == (5, 250) and E["all_double"]
    assert E["bug"] == [F(1, 4), h, h, h, h] and E["right"] == [F(1, 4), h, one, F(0), F(0)]
    assert [p for _, p in E["ex1"]] == [1, 1, 3, 9]                                              # 解答 14.1
    assert pow(2, 250, 625) == 624 and all(pow(2, d, 625) not in (1, 624) for d in range(1, 250))  # 2^250 ≡ −1 (mod 625)：週期 250 的理由（第二法）
    # 週期點（定義 14.1、14.2；pp. 357–360）
    P = card14("periods")
    assert P["f1"] == [F(0), F(2, 3)] and P["f2"] == [F(0), F(2, 5), F(2, 3), F(4, 5)] and P["f3"] == [F(0), F(2, 9), F(2, 7), F(4, 9), F(4, 7), F(2, 3), F(6, 7), F(8, 9)]
    assert P["p2"] == [F(2, 5), F(4, 5)] and len(P["p3"]) == 6 and len(P["p4"]) == 12
    T2book = lambda x: 4 * x if x < F(1, 4) else 2 - 4 * x if x < h else 4 * x - 2 if x < F(3, 4) else 4 - 4 * x
    br = [(F(1, 8), lambda x: 8 * x), (F(1, 4), lambda x: 2 - 8 * x), (F(3, 8), lambda x: 8 * x - 2), (h, lambda x: 4 - 8 * x), (F(5, 8), lambda x: 8 * x - 4), (F(3, 4), lambda x: 6 - 8 * x), (F(7, 8), lambda x: 8 * x - 6), (F(2), lambda x: 8 - 8 * x)]
    T3book = lambda x: next(g(x) for e, g in br if x < e)
    for k in range(1081):
        x = F(k, 1080)
        t = tent(tent(x, F(2)), F(2))
        assert t == T2book(x) and tent(t, F(2)) == T3book(x)
    # 第二法：T^N 的不動點 = {2k/(2^N ± 1)}（非書上）；計數兩法
    for N in range(1, 7):
        fx = set(tent_fixed(F(2), N))
        assert fx == {F(2 * k, 2 ** N - 1) for k in range(2 ** (N - 1))} | {F(2 * k, 2 ** N + 1) for k in range(2 ** (N - 1) + 1)} and len(fx) == 2 ** N
        assert len(tent_period(F(2), N)) == prime_count(N) == moebius_count(N)
    assert P["count"][:6] == [2, 2, 6, 12, 30, 54] and prime_count(10) == 990
    # 一般 μ 的週期 2；黃金比門檻（非書上：T³(1/2) ≤ 1/2 ⟺ (μ − 1)(μ² − μ − 1) ≥ 0）
    for mu in (F(3, 2), F(9, 5), F(2)):
        assert tent_period(mu, 2) == [mu / (1 + mu * mu), mu * mu / (1 + mu * mu)] and tent_period(mu, 1)[1] == mu / (1 + mu)
    assert tent_period(F(161, 100), 3) == [] and len(tent_period(F(162, 100), 3)) == 6
    # 習題 14.2
    assert P["p2_15"] == [F(6, 13), F(9, 13)] and P["p3_15"] == [] and tent_period(F(3, 2), 1) == [F(0), F(3, 5)]
    T2s = lambda x: F(9, 4) * x if x < F(1, 3) else F(3, 2) - F(9, 4) * x if x < h else F(9, 4) * x - F(3, 4) if x < F(2, 3) else F(9, 4) * (1 - x)
    bs = [(F(2, 9), lambda x: F(27, 8) * x), (F(1, 3), lambda x: F(3, 2) - F(27, 8) * x), (F(4, 9), lambda x: F(27, 8) * x - F(3, 4)), (h, lambda x: F(9, 4) - F(27, 8) * x),
          (F(5, 9), lambda x: F(27, 8) * x - F(9, 8)), (F(2, 3), lambda x: F(21, 8) - F(27, 8) * x), (F(7, 9), lambda x: F(27, 8) * x - F(15, 8)), (F(2), lambda x: F(27, 8) * (1 - x))]
    T3s = lambda x: next(g(x) for e, g in bs if x < e)
    m = F(3, 2)
    for k in range(1261):
        x = F(k, 1260)
        t = tent(tent(x, m), m)
        assert t == T2s(x) and tent(t, m) == T3s(x)
    assert P["p1_95"] == [F(0), F(9, 14)] and P["p2_95"] == [F(45, 106), F(81, 106)]
    assert set(P["p3_95"]) == {F(45, 151), F(81, 151), F(126, 151), F(225, 854), F(405, 854), F(729, 854)}
    # 帳篷的分岔（習題 14.3）：吸引區間、√2 合併
    TB = card14("tentbif")
    assert abs(TB["b15"]["c2"] - 0.375) < 1e-12 and abs(TB["b15"]["c1"] - 0.75) < 1e-12
    for mu in (1.2, 1.3, 1.4, 1.5, 1.9):
        o = orbit1("tent", mu, 0.1234, 40000, 5000)
        b = tent_bands(mu)
        assert o.max() <= b["c1"] + 1e-9 and o.min() >= b["c2"] - 1e-9
    o = orbit1("tent", 1.3, 0.1234, 40000, 5000)
    b = tent_bands(1.3)
    assert not np.any((o > b["c4"] + 1e-9) & (o < b["c3"] - 1e-9)) and abs(lyap1("tent", 1.3, 0.1234, 200000, 100) - math.log(1.3)) < 1e-9
    assert abs(tent_bands(math.sqrt(2))["c3"] - tent_bands(math.sqrt(2))["c4"]) < 1e-12
    bands = lambda m_: int(np.sum(np.diff(np.sort(orbit1("tent", m_, 0.1234, 400000, 5000))) > 3e-4)) + 1      # 由間隙數段數（2^{1/2}、2^{1/4} 是合併點，非書上）
    assert (bands(1.15), bands(1.3), bands(1.42)) == (4, 2, 1)
    # ---------- logistic（式 14.3–14.4，定理 14.1）
    import sympy as sp
    x, mu = sp.symbols("x mu")
    f = mu * x * (1 - x)
    f2 = f.subs(x, f)
    fac = x * (x - (1 - 1 / mu)) * (-mu ** 3 * x ** 2 + (mu ** 2 + mu ** 3) * x - (mu ** 2 + mu))
    assert sp.simplify(sp.expand(f2 - x - fac)) == 0
    assert sp.simplify(sp.diff(f2, x) - (-4 * mu ** 3 * x ** 3 + 6 * mu ** 3 * x ** 2 - 2 * (mu ** 2 + mu ** 3) * x + mu ** 2)) == 0
    r = sp.sqrt((mu - 3) * (mu + 1))
    x21 = (mu + 1 + r) / (2 * mu)
    assert abs(sp.N((sp.diff(f2, x).subs(x, x21) - (4 + 2 * mu - mu ** 2)).subs(mu, sp.Rational(33, 10)), 30)) < 1e-25
    assert sp.solve(4 + 2 * mu - mu ** 2 + 1, mu) == [1 - sp.sqrt(6), 1 + sp.sqrt(6)]
    L = card14("logistic")
    assert abs(L["b2"] - (1 + math.sqrt(6))) < 1e-14 and round(L["b2"], 6) == 3.44949 and abs(mult_2(3.2) - 0.16) < 1e-12 and abs(cycle_mult("logistic", 3.2, 0.2, 2) - 0.16) < 1e-9
    assert abs(L["c32"][0] - 0.799455) < 1e-6 and abs(L["c32"][1] - 0.513045) < 1e-6
    assert period_of(L["series"][3.2][60:], 1e-7) == 2 and period_of(L["series"][3.5][60:], 1e-6) == 4 and abs(L["series"][2.0][-1] - 0.5) < 1e-12
    assert abs(L["path"]["mult"][59, 0] + 1) < 1e-12 and abs(L["path"]["mult"][119, 0] + 1) < 1e-9 and abs(L["path"]["mult"][120, 0] - 1) < 1e-4 and abs(L["path"]["mult"][-1, 0] + 1) < 1e-4
    # μ = 3：|f′| = 1，定理 1 不下結論；中心方向 g(s) = −s − 3s²，g²(s) = s − 18s³ ⇒ 穩定，|x_n − 2/3|√n → 1/√18（第二法：直接迭代）
    o = orbit1("logistic", 3.0, 0.3, 10, 4000000)
    assert abs(abs(o[0] - 2 / 3) * math.sqrt(4000000) - 1 / math.sqrt(18)) < 0.002
    # 習題 14.4：f^N(x) − x 的根全是實的（第二法：sin²(πk/(2^N ∓ 1))）
    for N in (1, 2, 3, 4):
        q = np.polynomial.polynomial.Polynomial([0.0, 1.0])
        for _ in range(N):
            q = 4 * q * (1 - q)
        q = q - np.polynomial.polynomial.Polynomial([0.0, 1.0])
        rts = np.sort(q.roots().real)
        th = np.sort(np.unique(np.round(np.concatenate([np.sin(np.pi * np.arange(2 ** N) / (2 ** N - 1)) ** 2, np.sin(np.pi * np.arange(2 ** N + 1) / (2 ** N + 1)) ** 2]), 9)))
        assert len(rts) == 2 ** N == len(th) and np.max(np.abs(rts - th)) < 1e-6
    # 共軛 h(y) = sin²(πy/2)：h∘T = f∘h
    y = np.linspace(0, 1, 2001)
    Ty = np.where(y < 0.5, 2 * y, 2 * (1 - y))
    assert np.max(np.abs(np.sin(np.pi * Ty / 2) ** 2 - 4 * np.sin(np.pi * y / 2) ** 2 * (1 - np.sin(np.pi * y / 2) ** 2))) < 1e-12
    # 習題 14.5：解答的 μ = 0.011 不是週期 2（書上錯誤）
    Q = card14("ex5")
    x_ = sp.Symbol("x")
    u = sp.Symbol("u", positive=True)
    pp = sp.expand((u * x_ * (100 - x_)))
    pp2 = sp.expand(u * pp * (100 - pp) - x_)
    factor = sp.expand(x_ * (u * (100 - x_) - 1) * (u ** 2 * x_ ** 2 - 100 * u ** 2 * x_ - u * x_ + 100 * u + 1))
    assert sp.simplify(pp2 - factor) == 0
    assert Q["disc_book"] < 0 and abs(orbit1("logistic", 1.1, 0.3, 2, 2000)[-1] - 1 / 11) < 1e-12
    assert 0.03 < Q["mu"] < Q["hi"] and period_of(orbit1("logistic", 3.2, 0.3, 64, 4000), 1e-9) == 2
    assert abs(Q["cycle"][0] - 51.3045) < 1e-3 and abs(Q["cycle"][1] - 79.9455) < 1e-3
    # ---------- Feigenbaum（兩法：失穩點 b_k、超穩定 s_k；mpmath 50 位）
    C = card14("cascade")
    book = (3.0, 3.449490, 3.544090, 3.564407, 3.568759, 3.569692, 3.569891)
    assert [round(t, 6) for t in C["b"][:7]] == [round(t, 6) for t in book]
    assert abs(C["mu_inf"] - 3.5699456718) < 1e-8 and abs(C["mu_inf"] - C["mu_inf_b"]) < 1e-8 and C["mu_inf"] > 3.569945
    assert abs(C["r_s"][-1] - 4.669201609) < 2e-6 and abs(C["r_b"][-1] - 4.669201609) < 1e-4 and round(C["r_s"][-1], 5) == 4.6692
    assert abs(C["s"][1] - (1 + math.sqrt(5))) < 1e-12
    U = card14("universal")
    for k in ("logistic", "sine", "gauss8"):
        assert abs(U[k]["r"][-1] - 4.6692) < 2e-3
    assert abs(U["quartic"]["r"][-1] - 7.2847) < 2e-2                # 另一個普適類（文獻值 7.2846…，z = 4）
    assert abs(U["sine"]["lim"] - 0.8655) < 1e-3 and abs(U["gauss8"]["lim"] + 0.79449) < 1e-4
    # 週期 3 窗（第二法：sympy 的判別式 → 1 + √8 只在 μ² − 2μ − 7 = 0）
    W = card14("window")
    assert abs(W["mu3"] - (1 + math.sqrt(8))) < 1e-13 and abs(W["mu3_pd"] - 3.841499) < 1e-6 and abs(W["mu3_super"] - 3.831874) < 1e-6
    assert abs(float(sp.Poly(mu ** 2 - 2 * mu - 7, mu).eval(1 + sp.sqrt(8)).simplify())) < 1e-12
    assert period_of(orbit1("logistic", 3.8285, 0.2, 64, 2000000), 1e-6) == 3 and W["L3829"] < 0 and W["L383"] < 0
    # 間歇性（書上錯誤）：μ 往窗走，層流變長、爆發變少；往下才是混沌變多
    I = card14("intermit")
    lams = [I["tab"][m]["lam"] for m in I["mus"]]
    fr = [I["tab"][m]["frac"] for m in I["mus"]]
    nb = [I["tab"][m]["n_lam"] for m in I["mus"][2:]]
    assert all(lams[i] < lams[i + 1] for i in range(len(lams) - 1)) and all(fr[i] < fr[i + 1] for i in range(len(fr) - 1)) and all(nb[i] > nb[i + 1] for i in range(len(nb) - 1))
    q = np.polyfit([math.log(I["mu_c"] - m) for m in I["mus"][2:]], [math.log(t) for t in lams[2:]], 1)[0]
    assert -0.62 < q < -0.42                                         # Pomeau–Manneville：(μ_c − μ)^{−1/2}
    assert 12 < I["tab"][3.8282]["burst"] < 14.5 and I["series"]["spans"]
    # Lyapunov（定義 14.3、表 14.2）：切線法照書（x0 = 0.1、50000 次、不丟暫態）；第二法有限差分；第三法精確週期點
    Y = card14("lyap")
    for m, b in zip(Y["mus"], Y["book"]):
        assert abs(Y["rep"][m] - b) < 1.2e-4 + (0 if m != 3.8282 else 1e-4), (m, Y["rep"][m], b)
    assert abs(Y["lim"][4] + 0.872507) < 2e-6 and abs(lyap1("logistic", 3.5, 0.1, 2000000, 1000) - Y["lim"][4]) < 2e-5
    assert abs(lyap1_fd("logistic", 3.5, 0.1) - Y["lim"][4]) < 1e-3 and abs(lyap1_fd("logistic", 4.0, 0.2345, 6000000) - math.log(2)) < 3e-3
    assert abs(lyap1_fd("logistic", 3.8282, 0.2, 6000000) - sum(Y["long"]) / 2) < 8e-3 and abs(Y["long"][0] - Y["long"][1]) < 2e-3 and 0.255 < Y["long"][0] < 0.261
    assert max(Y["seeds"]) - min(Y["seeds"]) > 0.01                  # 50000 次的第 3 位就不穩
    assert abs(Y["L32"] - lyap1("logistic", 3.2, 0.2, 200000, 2000)) < 1e-9 and abs(math.exp(Y["L32"] * 2) - 0.16) < 1e-9
    assert all(abs(lyap1("tent", m, 0.1234, 300000, 1000) - math.log(m)) < 1e-6 for m in (0.5, 1.5))
    mp = _mp()
    mp.mp.dps = 20
    v = mp.quad(lambda t: mp.log(abs(4 * mp.cos(mp.pi * t))), [0, 0.5, 1])            # x = sin²(πt/2) 換元後的 ∫ρ ln|f′|
    assert abs(v - mp.log(2)) < 1e-12
    # 定理 14.2 的反例：L = 0 卻沒有分岔（f = −x）、L > 0 卻沒有混沌（2x 無界；不穩定不動點）、L ≠ 0 卻有分岔（帳篷 √2 合併，L = ln√2）、L < 0 但有週期 3（μ = 3.83，Li–Yorke）
    assert abs(Y["L_unstable"] - math.log(1.2)) < 1e-12 and Y["L383"] < -0.3 and abs(lyap1("tent", math.sqrt(2), 0.1234, 200000, 100) - 0.5 * math.log(2)) < 1e-9
    assert len(card14("window")["orbit3"]) == 3
    # 遍歷不是等機率（書上錯誤）：μ = 4 的不變密度是反正弦，第一格 14.4%，不是 5%
    D = card14("density")
    assert abs(D["first"] - 0.14357) < 1e-4 and abs(D["hist"][0] * 0.05 - D["first"]) < 2e-3 and np.max(np.abs(D["hist"] - D["exact"]) / D["exact"]) < 0.02
    assert abs(D["mid"] - 0.03184) < 1e-4
    # ---------- 高斯
    G = card14("gauss")
    assert abs(G["inflect"] - 1 / math.sqrt(8)) < 1e-14 and abs(max(abs(gauss_slope(t, 4.0)) for t in np.linspace(0, 1, 20001)) - G["slope_max"]) < 1e-6
    assert max(abs(gauss_slope(t, 1.3)) for t in np.linspace(0, 1, 2001)) < 1 < max(abs(gauss_slope(t, 1.4)) for t in np.linspace(0, 1, 2001))
    d2 = lambda t, a=4.0, e=1e-4: (math.exp(-a * (t + e) ** 2) - 2 * math.exp(-a * t * t) + math.exp(-a * (t - e) ** 2)) / e ** 2
    assert abs(d2(G["inflect"])) < 1e-5
    assert G["seq"] == {-0.9: 1, -0.6: 2, -0.45: 4, 0.0: 2, 0.6: 1} and abs(G["beta_pd"][0] + 0.79597) < 1e-4 and abs(G["beta_pd"][1] - 0.44276) < 1e-4
    assert period_of(orbit1("gauss", -0.80, 0.0, 256, 400000, 4.0), 1e-6) == 1 and period_of(orbit1("gauss", -0.79, 0.0, 256, 400000, 4.0), 1e-6) == 2
    assert G["counts"] == {0.5: 1, -0.65: 3, -0.9: 3}
    B = card14("bistable")
    assert B["fix0"] == 0.0 and abs(B["fix1"] + 0.99966) < 1e-5 and abs(B["jump"] + 0.6348) < 1e-3
    assert len(gauss_fixed(8.0, -0.5)) == 1
    assert period_of(orbit1("gauss", -0.64, -1.0, 64, 40000, 8.0), 1e-9) == 1 and period_of(orbit1("gauss", -0.63, -1.0, 64, 40000, 8.0), 1e-5) != 1
    for m in np.linspace(1.2, 3.95, 12):                              # logistic：從兩個起點到同一個吸引集（抽查，定理是文獻）
        a_, b_ = orbit1("logistic", m, 0.13, 4000, 20000), orbit1("logistic", m, 0.77, 4000, 20000)
        assert abs(a_.max() - b_.max()) < 2e-2 and abs(a_.min() - b_.min()) < 2e-2
    # ---------- Hénon
    H = card14("henon")
    assert H["A"] == (-4.0, -2.0) and abs(H["B"][0] - 4 / 3) < 1e-14 and abs(H["B"][1] - 2 / 3) < 1e-14
    assert abs(H["eigA"][1] + 0.2808) < 1e-3 and abs(H["eigA"][0] - 1.7808) < 1e-3 and abs(H["eigB"][0] - 0.5) < 1e-14 and abs(H["eigB"][1] + 1) < 1e-14
    assert np.allclose(np.sort(np.linalg.eigvals(henon_J(3 / 16, 0.5, -4.0))), [H["eigA"][1], H["eigA"][0]])
    assert abs(np.linalg.det(henon_J(1.2, 0.4, 0.7)) + 0.4) < 1e-14 and abs(np.linalg.det(henon_J(1.2, -0.4, 0.7)) - 0.4) < 1e-14    # det J = −β，不是 |β|（書上錯誤）
    # B 非雙曲但穩定：中心流形 s′ = −s − s²/8 + s³/32 ⇒ g²(s) = s − (3/32)s³ ⇒ |x_n − 4/3|√n → √(32/3)（書上「otherwise 不穩定」要改）
    s, h2, h3 = sp.symbols("s h2 h3")
    hh = h2 * s ** 2 + h3 * s ** 3
    sn = -s - sp.Rational(1, 8) * (s + hh) ** 2
    tn = hh / 2 - sp.Rational(1, 16) * (s + hh) ** 2
    eq = sp.series(hh.subs(s, sn) - tn, s, 0, 4).removeO()
    sol = sp.solve([eq.coeff(s, 2), eq.coeff(s, 3)], [h2, h3], dict=True)[0]
    assert sol[h2] == sp.Rational(-1, 8) and sol[h3] == sp.Rational(-1, 32)
    g = sp.series(sn.subs(sol), s, 0, 4).removeO()
    gg = sp.series(g.subs(s, g), s, 0, 4).removeO()
    assert sp.Poly(gg, s).coeff_monomial(s ** 3) == sp.Rational(-3, 32) and sp.Poly(gg, s).coeff_monomial(s) == 1
    o = _hen_orbit(3 / 16, 0.5, 4 / 3 + 0.05, 2 / 3, 8000000, 0)
    assert abs(abs(o[-1, 0] - 4 / 3) * math.sqrt(8000000) - math.sqrt(32 / 3)) < 0.02
    # 正方形（圖 14.24）
    S = card14("square")
    assert abs(S["areas"][0] - 4) < 1e-9 and abs(S["areas"][1] - 1.6) < 1e-6 and abs(S["areas"][2] - 0.64) < 1e-5
    assert abs(S["box1"][0] + 1.2) < 1e-9 and abs(S["box1"][1] - 2) < 1e-4 and abs(S["box2"][0] + 3.8069) < 1e-3 and abs(S["box2"][1] - 1.4) < 1e-4
    # 週期 1、2、4（p. 372）；邊界（習題 14.8(a)、非書上 a2）；閉式
    R = card14("hperiod")
    assert [R["tab"][a]["period"] for a in (0.2, 0.5, 0.9)] == [1, 2, 4] and abs(R["a1"] - 0.27) < 1e-14 and abs(R["a2"] - 0.85) < 1e-14
    assert abs(sorted(R["cyc5"])[1] - float(np.max(R["tab"][0.5]["pts"][:, 0]))) < 1e-9 and abs(sorted(R["cyc5"])[0] - float(np.min(R["tab"][0.5]["pts"][:, 0]))) < 1e-9
    for a, want in ((0.26, 1), (0.28, 2), (0.84, 2), (0.86, 4)):
        assert period_of(henon_orbit(a, 0.4, 0.3, 0.3, 64, 3000000)[:, 0], 1e-5, 16) == want, a
    a_, b_ = sp.symbols("alpha beta", positive=True)
    xf = (b_ - 1 + sp.sqrt((1 - b_) ** 2 + 4 * a_)) / (2 * a_)
    assert abs(sp.N((1 - 2 * a_ * xf - b_).subs({a_: henon_a1(sp.Rational(2, 5)), b_: sp.Rational(2, 5)}), 30)) < 1e-25        # λ = −1 ⟺ 1 − 2αx = β

    assert abs(np.linalg.det(henon_J(0.85, 0.4, R["a1"]) @ henon_J(0.85, 0.4, 0.3)) - 0.16) < 1e-12
    c1, c2 = henon_cycle2(0.85, 0.4)
    assert abs(np.trace(henon_J(0.85, 0.4, c2) @ henon_J(0.85, 0.4, c1)) + (1 + 0.16)) < 1e-9        # 週期 2 的倍率 −1 與 −0.16
    # 多吸引子（p. 372）：α = 0.97 週期 8 與混沌並存（兩個都是混沌：β = 0.4 沒有找到）
    X = card14("coexist")
    assert X["pA"] == 8 and X["pB"] == 0 and X["LA"] < 0 < X["LB"] and X["a95"] == (4, 6)
    # Lyapunov（QR、有限差分、Program 14e）
    A = card14("attract")
    assert abs(A["h"][0] + A["h"][1] - math.log(0.4)) < 1e-9 and abs(A["h_b"][0] + A["h_b"][1] - math.log(0.4)) < 1e-9 and abs(A["h"][0] - A["fd"]) < 3e-3 and abs(A["h"][0] - A["h_b"][0]) < 1e-3 and 0.335 < A["h"][0] < 0.338
    assert abs(A["prog"][0] - 0.33916) < 1e-5 and abs(A["prog"][1] + 1.25654) < 1e-5 and math.isnan(A["prog_odd"][1]) and abs(A["h10"][0] - 0.0959) < 1e-3
    assert abs(sum(A["prog"]) - math.log(0.4) * 490 / 489) < 2e-3                                   # 程式除以 489 而且含暫態
    u_ = henon_orbit(1.2, 0.4, 0.3, 0.3, 10000, 100)                                               # Program 14d 的起點也在同一個吸引子（有界）
    assert np.isfinite(u_).all() and abs(u_[:, 0].max() - A["A2"][:, 0].max()) < 0.02
    # 習題 14.7
    T = card14("ex7")
    a7, b7 = ex7_map(F(-3, 10), F(-3, 10)), ex7_map(F(1, 5), F(1, 5))
    assert a7 == (F(-3, 10), F(-3, 10)) and b7 == (F(1, 5), F(1, 5))
    for p in T["cycle"]:
        q = ex7_map(*ex7_map(*p))
        assert abs(q[0] - p[0]) < 1e-14 and abs(q[1] - p[1]) < 1e-14
    assert T["book_err"] > 0.02                                                                      # 解答的 (x_1 − 0.1)…
    p0 = (F(7, 10), F(-3, 5))
    assert ex7_inv(*ex7_map(*p0)) == p0 and ex7_map(*ex7_inv(*p0)) == p0
    u_ = sp.Symbol("u")
    assert sp.expand(5 * u_ ** 2 - u_ - 1 - 20 * ((u_ / 2) ** 2 - sp.Rational(1, 10) * (u_ / 2) - sp.Rational(1, 20))) == 0
    # 應用
    Bl = card14("blood")
    assert [round(t, 3) for t, _ in Bl["a2"]] == [0, 0.155, 0.945] and [round(t, 3) for t, _ in Bl["a3"]] == [0, 0.170, 0.897]
    assert [abs(m) < 1 for _, m in Bl["a2"]] == [True, False, True] and [abs(m) < 1 for _, m in Bl["a3"]] == [True, False, False]
    assert abs(Bl["stable02"] - Bl["a2"][2][0]) < 1e-9 and Bl["low"] < 1e-9 and abs(Bl["cyc3"][0] - 0.8182) < 1e-3 and abs(Bl["cyc3"][1] - 1.0287) < 1e-3
    Dy = card14("dayk")
    assert round(Dy["B1"][0], 3) == 0.262 and 0 < Dy["B1"][1] < 1 and round(Dy["B33"][0], 3) == 0.873 and Dy["B33"][1] < -1
    assert abs(0.5 * 0.26246 ** 0.3 * 0.73754 ** 0.2 / 1.2 - 0.26246) < 1e-4 and abs(0.5 * 0.26246 ** 0.3 * 0.73754 ** 0.2 / 1.44 - 0.26246) > 0.04     # 解答只除一次 1 + λ：f(k) 不該再帶分母
    assert abs(Dy["cyc"][0] - 0.6127) < 1e-3 and abs(Dy["cyc"][1] - 0.9819) < 1e-3 and abs(_f1(4, Dy["B1"][0], 1.0, 0.0) - Dy["B1"][0]) < 1e-12
    Ik = card14("ikeda")
    assert abs(sum(Ik["h"]) - Ik["sum2"]) < 1e-9 and Ik["h"][0] > 0.4
    Z = 0.3 + 0.2j
    assert abs(ikeda_inv(ikeda(Z)) - Z) < 1e-13 and abs(ikeda(ikeda_inv(Z)) - Z) < 1e-13
    t_ = 0.4 - 6 / (1 + abs(Z) ** 2)
    assert abs(ikeda(Z) - complex(1 + 0.9 * (Z.real * math.cos(t_) - Z.imag * math.sin(t_)), 0.9 * (Z.real * math.sin(t_) + Z.imag * math.cos(t_)))) < 1e-13   # (14.8) = (14.9)
    N_ = card14("neuro")
    assert len(N_["fixed"]) == 1 and abs(N_["fixed"][0][0] + 1.280) < 1e-3 and abs(N_["fixed"][0][1] - 1.695) < 1e-3
    assert abs(N_["eig"][0] + 3.1487) < 1e-3 and abs(N_["eig"][1] + 0.2550) < 1e-3 and np.linalg.norm(neuro_f(N_["fixed"][0]) - np.array(N_["fixed"][0])) < 1e-9
    b_s, c_s, U_s, I_s = sp.symbols("b c U I")
    fU = lambda t: -sp.Rational(5, 2) + 20 * sp.exp(-t)
    Up, Ip = U_s - b_s * (2 - I_s), I_s - (1 - c_s) * fU(U_s) + fU(U_s - b_s * (2 - I_s))
    Js = sp.Matrix([[Up.diff(U_s), Up.diff(I_s)], [Ip.diff(U_s), Ip.diff(I_s)]]).subs(I_s, 2).subs(U_s, sp.log(8))
    assert sp.simplify(Js.trace() - (2 - sp.Rational(5, 2) * b_s)) == 0 and sp.simplify(Js.det() - (1 - sp.Rational(5, 2) * b_s + sp.Rational(5, 2) * b_s * c_s)) == 0
    assert abs(sum(infl_eig(0.5)) - (2 - 1.25)) < 1e-12 and abs(infl_eig(0.5)[0] * infl_eig(0.5)[1] - (1 - 1.25 + 1.25 * 0.18)) < 1e-12
    fx = infl_fixed()
    assert abs(infl_map(fx[0], fx[1], 0.5)[0] - fx[0]) < 1e-12 and abs(infl_map(fx[0], fx[1], 0.5)[1] - fx[1]) < 1e-12
    assert abs(infl_eig(card14("infl")["bpd"])[1] + 1) < 1e-12
    # Program 14c 的變數名：印的版本跑不起來
    try:
        exec("Numpoints = 16000\nmult = (4 - 3) * num_points", {})
        raise AssertionError
    except NameError:
        pass


# ================================================================ 第 15 章：複數迭代映射（API 在檔頭 docstring）
BOX_J = ((-2.0, 2.0), (-2.0, 2.0))             # Program 15b 的範圍
BOX_M = ((-2.5, 1.0), (-1.5, 1.5))             # Program 15c 的範圍
FIG15_1 = {"a": -0.5 + 0.3j, "b": 1j, "c": -1 + 0j, "d": 1.1j}                                                                  # 圖 15.1
FIG15_2 = {"a": -0.5 + 0.3j, "b": 1.000001j, "c": -1 + 0j, "d": 1.1j, "e": -0.123 + 0.745j, "f": -0.1 + 0.65j}                  # 圖 15.2
COEF_Z3 = (1.0, 0.0, 0.0, -1.0)                # z³ − 1
COEF_EX10 = (1.0, 0.0, -2.0, 2.0)              # 習題 15.10 的 z³ − 2z + 2
ROOTS_Z3 = (1 + 0j, cmath.exp(2j * math.pi / 3), cmath.exp(-2j * math.pi / 3))
ESC_MODES = dict(mandel=0, julia=1, multi=2, neg=3, shift0=4, shift1=5, cubic=6)


# ---------------------------------------------------------------- 不動點、週期 2、週期 3 與倍率
def fc(z, c):
    return z * z + c


def fix_points(c):
    """(z_{1,1}, z_{1,2}) = (1 ± √(1−4c))/2，主值根號（Re √ ≥ 0），所以 Re z_{1,1} ≥ 1/2：z_{1,1} 的倍率 |2z_{1,1}| ≥ 1，永遠不是吸引的。"""
    s = cmath.sqrt(1 - 4 * complex(c))
    return (1 + s) / 2, (1 - s) / 2


def fix_mult(c):
    z1, z2 = fix_points(c)
    return 2 * z1, 2 * z2


def stable_mult(c):
    """較小的那個倍率 1 − √(1−4c)（＝2z_{1,2}）。|·| < 1 ⇔ c 在心臟線內。"""
    return 1 - cmath.sqrt(1 - 4 * complex(c))


def c_of_mu(mu):
    """倍率 μ 的不動點 z = μ/2 對應的 c = μ/2 − μ²/4（式 15.6）。同一條公式把 logistic 的 μ 換成 c。"""
    return mu / 2 - mu * mu / 4


def in_cardioid(c):
    return abs(stable_mult(c)) < 1


def in_cardioid_q(x, y):
    """第二法：q(q + x − ¼) < y²/4，q = (x − ¼)² + y²；x、y 可以是陣列。"""
    q = (x - 0.25) ** 2 + y * y
    return q * (q + x - 0.25) < 0.25 * y * y


def cycle2(c):
    """(z_{2,1}, z_{2,2}) = (−1 ± √(−3−4c))/2（式 15.8 的根）。"""
    s = cmath.sqrt(-3 - 4 * complex(c))
    return (-1 + s) / 2, (-1 - s) / 2


def mult2(c):
    return 4 * (1 + c)


def c2_of_mu(mu):
    return mu / 4 - 1


def mult3_coef(c):
    """週期 3 的倍率方程（非書上，sympy 消去法）：m² − 8(c + 2)m + 64(c³ + 2c² + c + 1) = 0 -> (1, b, c0)。兩根對應 z² + c 的兩條 3-週期軌道。"""
    return 1.0, -8 * (c + 2), 64 * (c ** 3 + 2 * c ** 2 + c + 1)


def mult3(c):
    a, b, d = mult3_coef(c)
    s = cmath.sqrt(b * b - 4 * a * d)
    r = ((-b + s) / 2, (-b - s) / 2)
    return r if abs(r[0]) <= abs(r[1]) else r[::-1]


def c3_of_mu(mu):
    """倍率 m 的 3-週期軌道的 c：64c³ + 128c² + (64 − 8m)c + (64 − 16m + m²) = 0 的三根。"""
    return np.roots([64.0, 128.0, 64 - 8 * mu, 64 - 16 * mu + mu * mu])


def p3_centers():
    """超穩定（m = 0）：c³ + 2c² + c + 1 = 0：實根（飛機）、上半、下半。"""
    r = np.roots([1, 2, 1, 1])
    return sorted(r, key=lambda z: (abs(z.imag) > 1e-9, -z.imag))


def cardioid(n=721):
    """週期 1 區的邊界 (n,2)：c(e^{iθ})，θ 從 0 到 2π（書上的參數式）。"""
    t = np.linspace(0, 2 * np.pi, n)
    return np.column_stack([0.5 * np.cos(t) - 0.25 * np.cos(2 * t), 0.5 * np.sin(t) - 0.25 * np.sin(2 * t)])


def disc2(n=361):
    t = np.linspace(0, 2 * np.pi, n)
    return np.column_stack([-1 + 0.25 * np.cos(t), 0.25 * np.sin(t)])


def p3_curves(n=361):
    """三塊週期 3 區的邊界（非書上）：m = e^{iθ} 代入 c3_of_mu，逐點接續 -> [飛機, 上, 下]，各 (n,2)。"""
    t = np.linspace(0, 2 * np.pi, n)
    cur = np.array(sorted(c3_of_mu(1 + 0j), key=lambda z: (abs(z.imag) > 1e-9, -z.imag)))
    C = np.zeros((n, 3), complex)
    C[0] = cur
    for k in range(1, n):
        r = c3_of_mu(cmath.exp(1j * t[k]))
        for j in range(3):
            C[k, j] = r[np.argmin(np.abs(r - C[k - 1, j]))]
    return [np.column_stack([C[:, j].real, C[:, j].imag]) for j in range(3)]


def shape_area(P):
    """閉折線的面積（鞋帶公式）。"""
    x, y = P[:, 0], P[:, 1]
    return 0.5 * abs(np.dot(x[:-1], y[1:]) - np.dot(x[1:], y[:-1]))


# ---------------------------------------------------------------- 軌道與逃逸
@njit(cache=True)
def _esc1(cr, ci, zr, zi, N, R):
    r2 = R * R
    for n in range(N):
        if zr * zr + zi * zi > r2:
            return n
        zr, zi = zr * zr - zi * zi + cr, 2 * zr * zi + ci
    return -1


def esc_time(c, z0=0j, N=200000, R=2.0):
    """z_{n+1} = z_n² + c：第一個 |z_n| > R 的 n；N 步內沒有 -> −1。"""
    c, z0 = complex(c), complex(z0)
    return int(_esc1(c.real, c.imag, z0.real, z0.imag, N, R))


def orbit(c, z0, n):
    """[z_0, …, z_n] -> complex ndarray；太大就停在 inf 之前（超過 1e150 後面補 nan）。"""
    out = np.full(n + 1, np.nan + 0j)
    z = complex(z0)
    out[0] = z
    for k in range(1, n + 1):
        if abs(z) > 1e150:
            break
        z = z * z + c
        out[k] = z
    return out


def orbit_mp(c, z0, n, dps=400):
    """高精度 [z_0, …, z_n]（mpmath）；c、z0 可以是字串對 ("-0.5", "0.3")。"""
    import mpmath as mp
    with mp.workdps(dps):
        cc = mp.mpc(*map(mp.mpf, c)) if isinstance(c, tuple) else mp.mpmathify(c)
        z = mp.mpc(*map(mp.mpf, z0)) if isinstance(z0, tuple) else mp.mpmathify(z0)
        out = [z]
        for _ in range(n):
            z = z * z + cc
            out.append(z)
        return out


def esc_mp(c, N=2000, dps=400):
    """z0 = 0 的逃逸步數（高精度，第二法）；c 是字串對。"""
    import mpmath as mp
    with mp.workdps(dps):
        cc = mp.mpc(*map(mp.mpf, c))
        z = mp.mpc(0)
        for n in range(N):
            if abs(z) > 2:
                return n
            z = z * z + cc
    return -1


def attract_period(c, burn=200000, tol=1e-10, pmax=64):
    """c 的吸引週期（z0 = 0 跑 burn 步）-> (週期, 軌道上一點, 倍率)；逃走或沒找到 -> (0, nan, None)。"""
    c = complex(c)
    z = 0j
    for _ in range(burn):
        z = z * z + c
        if abs(z) > 2:
            return 0, complex("nan"), None
    z0 = z
    for p in range(1, pmax + 1):
        z = z * z + c
        if abs(z - z0) < tol:
            m, w = 1, z0
            for _ in range(p):
                m, w = m * 2 * w, w * w + c
            return p, z0, m
    return 0, z0, None


def pi_count(eps):
    """c = ¼ + ε、z0 = 0、R = 2 的逃逸步數（非書上）：N√ε → π。"""
    return esc_time(0.25 + eps, 0j, 10 ** 9)


# ---------------------------------------------------------------- 逃逸時間的格點（一格一個像素中心；第 0 列在上）
@njit(cache=True)
def _esc_grid(mode, pr, pi, d, x0, x1, y0, y1, W, H, N, R):
    E = np.full((H, W), -1, np.int32)
    S = np.zeros((H, W), np.float64)
    dx, dy = (x1 - x0) / W, (y1 - y0) / H
    r2 = R * R
    lnR = math.log(R)
    deg = float(d) if mode == 2 else (3.0 if mode == 6 else 2.0)
    lnd = math.log(deg)
    for j in range(H):
        y = y1 - (j + 0.5) * dy
        for i in range(W):
            x = x0 + (i + 0.5) * dx
            if mode == 0:
                q = (x - 0.25) * (x - 0.25) + y * y
                if q * (q + x - 0.25) < 0.25 * y * y or (x + 1) * (x + 1) + y * y < 0.0625:
                    continue
            if mode == 1 or mode == 6:
                zr, zi, cr, ci = x, y, pr, pi
            elif mode == 5:
                zr, zi, cr, ci = 1.0, 0.0, x, y
            else:
                zr, zi, cr, ci = 0.0, 0.0, x, y
            for n in range(N):
                q = zr * zr + zi * zi
                if q > r2:
                    E[j, i] = n
                    S[j, i] = n + 1 - math.log(0.5 * math.log(q) / lnR) / lnd
                    break
                if mode <= 1:
                    zr, zi = zr * zr - zi * zi + cr, 2 * zr * zi + ci
                elif mode == 2:
                    ar, ai = 1.0, 0.0
                    for _ in range(d):
                        ar, ai = ar * zr - ai * zi, ar * zi + ai * zr
                    zr, zi = ar + cr, ai + ci
                elif mode == 3:
                    zr, zi = cr - zr * zr + zi * zi, ci - 2 * zr * zi
                elif mode == 6:                    # z³ + 3z²
                    ar, ai = zr * zr - zi * zi, 2 * zr * zi
                    zr, zi = ar * zr - ai * zi + 3 * ar, ar * zi + ai * zr + 3 * ai
                else:                              # z² − 2z + c
                    zr, zi = zr * zr - zi * zi - 2 * zr + cr, 2 * zr * zi - 2 * zi + ci
    return E, S


def esc_grid(mode, box=BOX_M, W=700, H=600, N=200, R=8.0, c=0j, d=2):
    """逃逸時間：mode 見 ESC_MODES -> (E, S)。E (H,W) int32：第一個 |z_n| > R 的 n，沒逃是 −1；S：平滑步數（上色用）。第 0 列是 y 的上界。
    mandel：z²+c，z0 = 0，c 是像素（心臟線與週期 2 圓內直接算沒逃）；julia：z²+c，z0 是像素，c 給定；multi：z^d+c；neg：c−z²；
    shift0：z²−2z+c，z0 = 0（書上圖 15.6）；shift1：z²−2z+c，z0 = 1（正確的摺點）；cubic：z³+3z²，z0 是像素。"""
    (x0, x1), (y0, y1) = box
    c = complex(c)
    return _esc_grid(ESC_MODES[mode], c.real, c.imag, int(d), float(x0), float(x1), float(y0), float(y1), int(W), int(H), int(N), float(R))


def frac_spec(kind, box, W, H, N, R=8.0, c=0j, d=2, upto=None, coef=None):
    """一張碎形圖的完整描述（dict，可以 json）：DD.FracImage 依它算一次、存 PNG（檔名是它的雜湊），第二次直接讀檔。
    upto = n 時是 K_n：n 步內沒有離開 |z| ≤ R 的點（E == −1 或 E > n）。kind = "newton" 時給 coef（高次到常數的實係數）。"""
    (x0, x1), (y0, y1) = box
    c = complex(c)
    return dict(kind=kind, box=[[float(x0), float(x1)], [float(y0), float(y1)]], W=int(W), H=int(H), N=int(N), R=float(R), c=[c.real, c.imag], d=int(d), upto=upto, coef=None if coef is None else [float(a) for a in coef])


def frac_data(spec):
    """frac_spec 的 dict -> (E, S)：newton 時 E 是根的編號（−1 沒收斂）、S 是步數。"""
    if spec["kind"] == "newton":
        return newton_grid(spec["coef"], spec["box"], spec["W"], spec["H"], spec["N"])
    if spec["kind"] == "prog15d":
        I = _prog15d_grid(spec["W"])[::-1]                # 第 0 列在上（程式的第 0 列是 y 的下界）
        return I, I.astype(float)
    return esc_grid(spec["kind"], spec["box"], spec["W"], spec["H"], spec["N"], spec["R"], complex(*spec["c"]), spec["d"])


def k_components(c, n, box=BOX_J, W=900, R=2.0):
    """K_n（n 步內 |z_k| ≤ R 的點）在 W×W 格點上的連通塊數（數值佐證，不是證明）。"""
    from scipy import ndimage
    E, _ = esc_grid("julia", box, W, W, n + 2, R, c)
    return int(ndimage.label((E < 0) | (E > n))[1])


# ---------------------------------------------------------------- 反向迭代（式 15.2）
def book_inverse(w, c):
    """書上 15.1 節的演算法：w = z_{n+1} -> (根 1, 根 2)，根 1 的實部 ≥ 0。"""
    X, Y = w.real - c.real, w.imag - c.imag
    u, v = math.hypot(X, Y) / 2, X / 2
    x1, y1 = math.sqrt(max(u + v, 0.0)), math.sqrt(max(u - v, 0.0))
    if Y < 0:
        y1 = -y1
    return complex(x1, y1), complex(-x1, -y1)


@njit(cache=True)
def _inverse_walk(cr, ci, zr, zi, n, seed):
    np.random.seed(seed)
    P = np.zeros((n, 2))
    for k in range(n):
        X, Y = zr - cr, zi - ci
        u, v = 0.5 * math.sqrt(X * X + Y * Y), 0.5 * X
        x1, y1 = math.sqrt(max(u + v, 0.0)), math.sqrt(max(u - v, 0.0))
        if Y < 0:
            y1 = -y1
        if np.random.random() < 0.5:
            x1, y1 = -x1, -y1
        zr, zi = x1, y1
        P[k, 0], P[k, 1] = zr, zi
    return P


def inverse_points(c, n=2 ** 15, seed=15, z0=None):
    """Program 15a 的迭代（每步隨機取一個根，從不穩定的 z_{1,1} 出發）-> (n,2)。"""
    c = complex(c)
    z = fix_points(c)[0] if z0 is None else complex(z0)
    return _inverse_walk(c.real, c.imag, z.real, z.imag, int(n), int(seed))


def inverse_tree(c, depth):
    """從 z_{1,1} 往回走，每一層取全部的根 -> [第 0 層 (1,), 第 1 層 (2,), …, 第 depth 層 (2^depth,)]（complex）。"""
    c = complex(c)
    lev = [np.array([fix_points(c)[0]], complex)]
    for _ in range(depth):
        s = np.sqrt(lev[-1] - c)
        lev.append(np.concatenate([s, -s]))
    return lev


@njit(cache=True)
def _near_counts(cr, ci, px, py, delta, m, N, R):
    A = np.zeros((len(px), 2), np.int32)
    for k in range(len(px)):
        for j in range(m):
            t = 2 * math.pi * j / m
            e = _esc1(cr, ci, px[k] + delta * math.cos(t), py[k] + delta * math.sin(t), N, R)
            A[k, 0 if e >= 0 else 1] += 1
    return A


def near_counts(c, P, delta=0.005, m=24, N=3000, R=4.0):
    """每個點周圍半徑 delta 的 m 個點：(n, 2) 陣列：逃走幾個、沒逃幾個。J 上的點兩邊都不是 0（K 沒有內部時第二欄可以是 0）。"""
    c = complex(c)
    P = np.asarray(P, float)
    return _near_counts(c.real, c.imag, P[:, 0], P[:, 1], float(delta), int(m), int(N), float(R))


def j_coverage(c, P, W=1200, box=BOX_J, N=800):
    """escape 圖上 K 的邊界像素，有多少比例被點列 P 打到（量反向迭代的疏密）。"""
    from scipy import ndimage
    E, _ = esc_grid("julia", box, W, W, N, 8.0, c)
    K = E < 0
    edge = K & ~ndimage.binary_erosion(K)
    (x0, x1), (y0, y1) = box
    ix = np.clip(((P[:, 0] - x0) / (x1 - x0) * W).astype(int), 0, W - 1)
    iy = np.clip(((y1 - P[:, 1]) / (y1 - y0) * W).astype(int), 0, W - 1)
    hit = np.zeros((W, W), bool)
    hit[iy, ix] = True
    hit = ndimage.binary_dilation(hit, iterations=1)
    return float((hit & edge).sum() / edge.sum()), int(edge.sum())


def periodic_points(c, per, seeds=None, steps=40):
    """f^per(z) = z 在 J 附近的解（向量化牛頓法，種子是反向迭代的點）-> complex ndarray（去重後依幅角排序）。"""
    c = complex(c)
    z = (inverse_points(c, 80 * 2 ** per, seed=per) @ np.array([1, 1j])) if seeds is None else np.asarray(seeds, complex)
    for _ in range(steps):
        w, dw = z.copy(), np.ones_like(z)
        for _ in range(per):
            dw = 2 * w * dw
            w = w * w + c
        with np.errstate(all="ignore"):
            z = z - (w - z) / (dw - 1)
        z = np.where(np.abs(z) < 4, z, 0)
    w = z.copy()
    for _ in range(per):
        w = w * w + c
    z = z[np.abs(w - z) < 1e-10]
    out = []
    for q in z:
        if not any(abs(q - r) < 1e-8 for r in out):
            out.append(q)
    return np.array(sorted(out, key=cmath.phase), complex)


def qcycle_mult(c, z0, per):
    """從 z0 走 per 步的倍率 Π 2z_k。"""
    m, w = 1, complex(z0)
    for _ in range(per):
        m, w = m * 2 * w, w * w + c
    return m


# ---------------------------------------------------------------- 書上的程式（修掉印錯的變數名，其餘照抄）
def prog15c(h=1000, w=1000, max_iter=50):
    y, x = np.ogrid[-1.5:1.5:h * 1j, -2.5:1:w * 1j]
    c = x + y * 1j
    z = c
    div_iter = max_iter + np.zeros(z.shape, dtype=int)
    for i in range(max_iter):
        z = z ** 2 + c
        div_test = z * np.conj(z) > 2 ** 2
        div_num = div_test & (div_iter == max_iter)
        div_iter[div_num] = i
        z[div_test] = 2
    return div_iter


def prog15b(c=-0.1 + 0.65j, im_w=120, im_h=120, max_abs_z=10, max_iter=1000):
    xmin, xmax, ymin, ymax = -2, 2, -2, 2
    xrange, yrange = xmax - xmin, ymax - ymin
    julia = np.zeros((im_w, im_h))
    for re_z in range(im_w):
        for im_y in range(im_h):
            nit = 0
            z = complex(re_z / im_w * xrange + xmin, im_y / im_h * yrange + ymin)
            while abs(z) <= max_abs_z and nit < max_iter:
                z = z ** 2 + c
                nit += 1
            julia[-im_y, re_z] = nit / max_iter
    return julia


def prog15d(width=128):
    """Program 15d：回傳 (步數 i, 最後的 z)；著色 (i%4·64, i%8·32, i%16·16) 只看步數，看不出是哪個根。"""
    height = width
    xmin, xmax, ymin, ymax = -1.5, 1.5, -1.5, 1.5
    max_iter, h, eps = 20, 1e-6, 1e-3
    f = lambda z: z ** 3 - 1.0
    out, last = np.zeros((height, width), int), np.zeros((height, width), complex)
    for y in range(height):
        zy = y * (ymax - ymin) / (height - 1) + ymin
        for x in range(width):
            zx = x * (xmax - xmin) / (width - 1) + xmin
            z = complex(zx, zy)
            for i in range(max_iter):
                dz = (f(z + complex(h, h)) - f(z)) / complex(h, h)
                z0 = z - f(z) / dz
                if abs(z0 - z) < eps:
                    break
                z = z0
            out[y, x], last[y, x] = i, z
    return out, last


# ---------------------------------------------------------------- 牛頓法
def newton_map(z, coef=COEF_Z3):
    """N(z) = z − p(z)/p′(z)；z 可以是陣列。"""
    p = np.polyval(coef, z)
    dp = np.polyval(np.polyder(coef), z)
    return z - p / dp


def newton_slope(z, coef=COEF_Z3):
    """N′(z) = p p″ / p′²（在單根上是 0：根是超穩定的）。"""
    return np.polyval(coef, z) * np.polyval(np.polyder(coef, 2), z) / np.polyval(np.polyder(coef), z) ** 2


@njit(cache=True)
def _newton_grid(a, rts, x0, x1, y0, y1, W, H, N, tol):
    R = np.full((H, W), -1, np.int32)
    T = np.full((H, W), float(N), np.float64)
    dx, dy = (x1 - x0) / W, (y1 - y0) / H
    m = len(a)
    for j in range(H):
        y = y1 - (j + 0.5) * dy
        for i in range(W):
            z = complex(x0 + (i + 0.5) * dx, y)
            for n in range(N):
                p, dp = 0j + a[0], 0j
                for k in range(1, m):
                    dp = dp * z + p
                    p = p * z + a[k]
                hit = -1
                for r in range(len(rts)):
                    e = z - rts[r]
                    if e.real * e.real + e.imag * e.imag < tol * tol:
                        hit = r
                if hit >= 0:
                    R[j, i] = hit
                    T[j, i] = n
                    break
                if dp == 0:
                    break
                z = z - p / dp
    return R, T


def newton_grid(coef=COEF_Z3, box=((-1.5, 1.5), (-1.5, 1.5)), W=512, H=512, N=60, tol=1e-6):
    """-> (R, T)：R (H,W) 收斂到 np.roots(coef)（依幅角排序）的第幾個根，−1 沒收斂；T 步數。"""
    (x0, x1), (y0, y1) = box
    rts = newton_roots(coef)
    return _newton_grid(np.array(coef, float), rts, float(x0), float(x1), float(y0), float(y1), int(W), int(H), int(N), float(tol))


def newton_roots(coef=COEF_Z3):
    r = np.roots(coef).astype(complex)
    return np.array(sorted(r, key=lambda z: (round(cmath.phase(z), 9))), complex)


def n3_preimages(z):
    """N(w) = z 的三個根（N 是 z³ − 1 的牛頓映射）：令 t = 1/w，得 t³ − 3zt + 2 = 0；t = u + z/u，u³ = −1 ± √(1 − z³)。z (…) -> (…, 3)。"""
    z = np.asarray(z, complex)
    s = np.sqrt(1 - z ** 3 + 0j)
    v = np.where(np.abs(-1 - s) >= np.abs(-1 + s), -1 - s, -1 + s)
    u = np.abs(v) ** (1 / 3) * np.exp(1j * np.angle(v) / 3)
    w3 = np.exp(2j * np.pi / 3)
    t = np.stack([u * w3 ** k + z / (u * w3 ** k) for k in range(3)], axis=-1)
    return 1 / t


def n3_tree(depth):
    """從 z = 0（N 的極點）往回走，每層全部的根 -> [第 1 層 (3,), …, 第 depth 層 (3^depth,)]。這些點都在 J(N) 上。"""
    lev = [n3_preimages(np.array([0j]))[0]]
    for _ in range(depth - 1):
        lev.append(n3_preimages(lev[-1]).ravel())
    return lev


def n3_near_roots(P, delta=1e-4, m=48):
    """每個點周圍半徑 delta 的 m 個點：牛頓法走到幾個不同的根 -> (n,) int。"""
    P = np.asarray(P, complex)
    z = P[:, None] + delta * np.exp(2j * np.pi * np.arange(m) / m)
    rts = np.array(ROOTS_Z3)
    for _ in range(90):
        with np.errstate(all="ignore"):
            z = (2 * z ** 3 + 1) / (3 * z ** 2)
        z = np.where(np.isfinite(z), z, 1e3)
    idx = np.abs(z[..., None] - rts).argmin(-1)
    return np.array([len(set(r)) for r in idx])


@njit(cache=True)
def _prog15d_grid(width):
    """Program 15d 的迴圈（numba 版），一格一個 i。"""
    I = np.zeros((width, width), np.int32)
    h = complex(1e-6, 1e-6)
    for y in range(width):
        zy = y * 3.0 / (width - 1) - 1.5
        for x in range(width):
            z = complex(x * 3.0 / (width - 1) - 1.5, zy)
            i = 0
            for i in range(20):
                f = z * z * z - 1.0
                g = z + h
                dz = (g * g * g - 1.0 - f) / h
                z0 = z - f / dz
                if abs(z0 - z) < 1e-3:
                    break
                z = z0
            I[y, x] = i
    return I


# ---------------------------------------------------------------- 習題
def ex4_fixed():
    """習題 15.4：z = 2 + z e^{i|z|²}/10。令 θ = |z|²，則 z = 2/(1 − e^{iθ}/10)，θ = 4/|1 − e^{iθ}/10|²；右邊在 [3.31, 4.94] 內，掃描這一段的變號點 -> list[z]。"""
    th = np.linspace(3.0, 5.2, 220001)
    g = th - 4 / np.abs(1 - np.exp(1j * th) / 10) ** 2
    out = []
    for i in np.where(np.sign(g[:-1]) != np.sign(g[1:]))[0]:
        a, b = th[i], th[i + 1]
        for _ in range(60):
            m = (a + b) / 2
            if (a - 4 / abs(1 - cmath.exp(1j * a) / 10) ** 2) * (m - 4 / abs(1 - cmath.exp(1j * m) / 10) ** 2) <= 0:
                b = m
            else:
                a = m
        out.append(2 / (1 - cmath.exp(1j * a) / 10))
    return out


def ex4_map(z):
    return 2 + z * cmath.exp(1j * abs(z) ** 2) / 10


def shift_fix(c):
    """習題 15.7：z² − 2z + c 的週期 1 點 (3 ± √(9−4c))/2。"""
    s = cmath.sqrt(9 - 4 * complex(c))
    return (3 + s) / 2, (3 - s) / 2


def shift_cyc(c):
    """習題 15.7：週期 2 點 (1 ± √(5−4c))/2。"""
    s = cmath.sqrt(5 - 4 * complex(c))
    return (1 + s) / 2, (1 - s) / 2


def shift_orbit(c, z0, n):
    out = [z0]
    for _ in range(n):
        out.append(out[-1] ** 2 - 2 * out[-1] + c)
    return out


# ---------------------------------------------------------------- 畫面數字
def _spec_list(path, per, W, H, N, box=BOX_J, R=8.0):
    """c 沿折線 path 走，每段 per 幀 -> (specs, cs)。"""
    cs = []
    for a, b in zip(path[:-1], path[1:]):
        cs += [a + (b - a) * k / per for k in range(per)]
    cs.append(path[-1])
    return [frac_spec("julia", box, W, H, N, R, c=q) for q in cs], np.array(cs, complex)


def _c15_square():
    """L1501。"""
    c = -0.5 + 0.3j
    z1, z2 = fix_points(c)
    high = orbit_mp(("-0.5", "0.3"), 0, 500, 60)
    out = orbit_mp(("-0.5", "0.3"), ("-1", "-1"), 10, 60)
    c2 = -1 + 1j
    return dict(c=c, z11=z1, z12=z2, m11=2 * z1, m12=2 * z2, orb_in=orbit(c, 0j, 30), z500=complex(high[-1]), orb_out=[complex(q) for q in out[:5]], z10=complex(out[-1]),
                c2=c2, ex2_esc=esc_time(c2), ex2_fix=fix_points(c2), ex2_m=fix_mult(c2), ex2_cyc=cycle2(c2), ex2_m2=mult2(c2),
                ex1_m=abs(2 * z2), minus=[-1, 1, 1], dbl7=[Fraction(1, 7) * 2 ** k % 1 for k in range(5)], inside=0.8 * cmath.exp(0.7j), outside=1.1 * cmath.exp(0.7j), onc=cmath.exp(2j * math.pi / 7),
                fig=frac_spec("julia", BOX_J, 700, 700, 300, 8.0, c=c), circle=frac_spec("julia", BOX_J, 700, 700, 60, 8.0, c=0j))


def _c_inverse():
    """L1502。"""
    P = {k: inverse_points(c, 2 ** 15) for k, c in FIG15_1.items()}
    c = FIG15_1["a"]
    tree = inverse_tree(c, 15)
    near = {k: near_counts(FIG15_1[k], P[k][::16]) for k in ("a", "c")}
    zp = complex(*P["a"][777])
    push = [orbit(c, zp * s_, 14) for s_ in (1.03, 0.9)]              # 從 J 兩側出發，被推開
    return dict(P=P, tree=[np.column_stack([t.real, t.imag]) for t in tree], push=push, c=c, start={k: fix_points(v)[0] for k, v in FIG15_1.items()}, start_m={k: abs(2 * fix_points(v)[0]) for k, v in FIG15_1.items()},
                ex=(2 + 1j, -2 - 1j), w=3 + 4j, near=near, near_ok={k: (int((near[k][:, 0] > 0).sum()), int((near[k][:, 1] > 0).sum()), len(near[k])) for k in near},
                cover={k: j_coverage(FIG15_1[k], P[k])[0] for k in ("a", "c")}, specs={k: frac_spec("julia", BOX_J, 560, 560, 300, 8.0, c=v) for k, v in FIG15_1.items()}, k_prog=15, k_text=16)


def _c_dust():
    """L1503。"""
    a, d = FIG15_1["a"], FIG15_1["d"]
    cn = {"in": [k_components(a, n) for n in range(0, 8)], "out": [k_components(d, n) for n in range(0, 8)]}
    specs_K = {k: [frac_spec("julia", BOX_J, 480, 480, 12, 2.0, c=v, upto=n) for n in range(0, 8)] for k, v in (("in", a), ("out", d))}
    sweep, cs = _spec_list([0j, -0.5 + 0.3j, -1 + 0j, -0.123 + 0.745j, 1j, 1.1j], 12, 400, 400, 240)
    per = [periodic_points(a, p) for p in range(1, 7)]
    return dict(a=a, d=d, cn=cn, specs_K=specs_K, sweep=sweep, cs=cs, fig2={k: frac_spec("julia", BOX_J, 400, 400, 1000, 10.0, c=v) for k, v in FIG15_2.items()},
                orb_i=[0j, 1j, -1 + 1j, -1j, -1 + 1j], orb_11=orbit(1.1j, 0j, 5), esc={k: esc_time(v) for k, v in FIG15_2.items()}, esc_mp=dict(b=esc_mp(("0", "1.000001")), f=esc_mp(("-0.1", "0.65"))),
                mu_f=abs(stable_mult(FIG15_2["f"])), per_count=[len(p) for p in per], per_rep=[int(sum(abs(qcycle_mult(a, z, n + 1)) > 1 for z in p)) for n, p in enumerate(per)],
                per_low=[float(sorted(abs(qcycle_mult(a, z, n + 1)) for z in p)[1]) for n, p in enumerate(per)],
                ex3={k: frac_spec("julia", BOX_J, 400, 400, 300, 8.0, c=complex(k)) for k in (0, -0.5, -0.7, -2)}, ex3_escape={k: esc_time(k) for k in (0, -0.5, -0.7, -2)},
                cubic=frac_spec("cubic", ((-3.4, 1.0), (-2.2, 2.2)), 600, 600, 200, 50.0), cubic_crit=[-2, 4, 112], cubic_comp=_cubic_comp())


def _cubic_comp():
    from scipy import ndimage
    E, _ = esc_grid("cubic", ((-3.4, 1.0), (-2.2, 2.2)), 1000, 1000, 200, 50.0)
    lab, n = ndimage.label(E < 0)
    size = np.bincount(lab.ravel())[1:]
    return dict(n=int(n), big=int(size.max()), second=int(np.sort(size)[-2]))


def mset_area(W=1600, H=740, N=2000):
    """上半平面數像素再乘 2 -> 面積（往大偏：沒逃的像素都算進去）。"""
    box = ((-2.05, 0.55), (0.0, 1.2))
    E, _ = esc_grid("mandel", box, W, H, N, 2.0)
    return 2 * float((E < 0).sum()) * 2.6 / W * 1.2 / H


def _c_mset():
    """L1504。"""
    b = [float(q) for q in feig_bk(8)]
    cb = [c_of_mu(q) for q in b]
    mus = np.linspace(1.0, 4.0, 1500)
    P, X = bif_points("logistic", mus, x0=0.3, skip=800, keep=80)
    Cp, Zp = c_of_mu(P), P * (0.5 - X)
    r = prog15c(1000, 1000, 50)
    E4, _ = esc_grid("mandel", ((-2.5, 1.0), (-1.5, 1.5)), 1000, 1000, 50, 4.0)
    E2, _ = esc_grid("mandel", ((-2.5, 1.0), (-1.5, 1.5)), 1000, 1000, 50, 2.0)
    frames = [frac_spec("mandel", BOX_M, 560, 480, 14, 2.0, upto=n) for n in range(0, 13)]
    W16, H16 = 640, 360
    zoom, cz, wz = [], [], []
    for k in range(90):
        s = k / 89
        cx = -0.75 + (MINI_C - -0.75) * s ** 0.6
        w = 3.6 * (0.06 / 3.6) ** s
        zoom.append(frac_spec("mandel", ((cx - w / 2, cx + w / 2), (-w * 9 / 32, w * 9 / 32)), W16, H16, int(200 + 800 * s), 8.0))
        cz.append(cx), wz.append(w)
    walk, cs = _spec_list([-0.5 + 0.3j, -1 + 0j, -0.123 + 0.745j, 1j, -2 + 0j, 1.1j], 12, 400, 400, 240)
    return dict(area=mset_area(), a_card=3 * math.pi / 8, a_disc=math.pi / 16, full=frac_spec("mandel", BOX_M, 1050, 900, 400, 8.0), strip=frac_spec("mandel", ((-2.0, 0.3), (-0.3, 0.3)), 920, 240, 400, 8.0), frames=frames,
                conj=[(3.0, -0.75), (1 + math.sqrt(6), -1.25), (float(feig_limit(feig_bk(8))), None), (1 + math.sqrt(8), -1.75), (4.0, -2.0)], cb=cb, r_cb=[(cb[k] - cb[k + 1]) / (cb[k + 1] - cb[k + 2]) for k in range(len(cb) - 2)],
                slice=(Cp, Zp), n_slice=len(Cp), radius=dict(in2=int((E2 < 0).sum()), in4=int((E4 < 0).sum()), diff=int(((E2 < 0) != (E4 < 0)).sum()), mean=float((E4 - E2)[(E2 >= 0) & (E4 >= 0)].mean()), prog=int((r == 50).sum()), total=1000000),
                zoom=zoom, zoom_c=np.array(cz), zoom_w=np.array(wz), mini=float(p3_centers()[0].real), mini_c=MINI_C, ulp=float(np.spacing(1.75)), float_w=float(W16 * np.spacing(1.75)), float_zoom=float(3.6 / (W16 * np.spacing(1.75))), walk=walk, walk_c=cs)


MINI_C = -1.7685                                # 放大的終點（週期 3 窗從 c = −7/4 往左開始；小複製品的中心 −1.754878 在畫面內）


def _c_shadow():
    """L1505。"""
    th13 = 2 * math.pi / 3
    r13 = c_of_mu(cmath.exp(1j * th13))
    curves = p3_curves()
    ex9 = {k: attract_period(v) for k, v in {"i": -1.3 + 0j, "ii": -0.1 + 0.8j}.items()}
    warp = dict(rings=[np.array([c_of_mu(r * cmath.exp(1j * t)) for t in np.linspace(0, 2 * math.pi, 181)]) for r in (0.25, 0.5, 0.75, 1.0)],
                rays=[np.array([c_of_mu(r * cmath.exp(1j * t)) for r in np.linspace(0, 1, 41)]) for t in np.linspace(0, 2 * math.pi, 12, endpoint=False)],
                mu_rings=[r * np.exp(1j * np.linspace(0, 2 * math.pi, 181)) for r in (0.25, 0.5, 0.75, 1.0)], mu_rays=[np.linspace(0, 1, 41) * cmath.exp(1j * t) for t in np.linspace(0, 2 * math.pi, 12, endpoint=False)])
    box156 = ((-2.0, 2.4), (-1.0, 1.0))
    orb, crit = shift_orbit(-1, 0, 5), shift_orbit(-1, 1, 3)
    c1 = np.linspace(0.25, -0.75, 60)                                  # 實軸上走：週期 1 的倍率從 +1 走到 −1，接週期 2 的倍率從 +1 走到 −1
    c2 = np.linspace(-0.75, -1.25, 61)[1:]
    real_c = np.concatenate([c1, c2])
    real_mu = np.concatenate([1 - np.sqrt(1 - 4 * c1), 4 * (1 + c2)])
    pi = [(eps, pi_count(eps), pi_count(eps) * math.sqrt(eps)) for eps in (1e-2, 1e-4, 1e-6)]
    return dict(card=cardioid(), disc=disc2(), curves=curves, real_c=real_c, real_mu=real_mu, cusp=0.25, root2=-0.75, root13=r13, centers=p3_centers(), ex9=ex9, warp=warp, a_card=shape_area(cardioid(2001)), a_disc=shape_area(disc2(2001)),
                mu_c=np.exp(1j * np.linspace(0, 2 * np.pi, 241)), full=frac_spec("mandel", ((-2.2, 0.6), (-1.2, 1.2)), 840, 720, 300, 8.0), pair_c=-0.75,
                ex5=dict(card=-cardioid(), center2=1.0),
                fig6=frac_spec("shift0", box156, 660, 300, 50, 4.0), fig6_ok=frac_spec("shift1", box156, 660, 300, 200, 4.0), neg=frac_spec("neg", ((-1.0, 2.5), (-1.5, 1.5)), 490, 420, 200, 8.0),
                orb156=orb, crit156=crit, pi=pi, multi={d: frac_spec("multi", ((-1.6, 1.6), (-1.6, 1.6)), 400, 400, 200, 4.0, d=d) for d in (3, 4)})


def _c_newton():
    """L1506。"""
    box = ((-1.5, 1.5), (-1.5, 1.5))
    R, T = newton_grid(COEF_Z3, box, 900, 900, 80)
    tree = n3_tree(7)
    pts = np.concatenate(tree[:6])
    near = n3_near_roots(pts, delta=1e-5)
    R10, T10 = newton_grid(COEF_EX10, ((-2.0, 2.0), (-2.0, 2.0)), 800, 800, 120)
    rts10 = newton_roots(COEF_EX10)
    rad = np.hypot(*np.meshgrid((np.arange(900) + .5) / 900 * 3 - 1.5, (np.arange(900) + .5) / 900 * 3 - 1.5))
    return dict(roots=newton_roots(COEF_Z3), share=[float((R[rad < 1.5] == k).mean()) for k in range(3)], fail=float((R[rad < 1.5] < 0).mean()), tree=tree, tree_n=[len(t) for t in tree], near=near, near3=(int((near == 3).sum()), len(near)),
                spec=frac_spec("newton", box, 720, 720, 60, coef=COEF_Z3), spec_zoom=[frac_spec("newton", ((cx - w / 2, cx + w / 2), (-w / 2, w / 2)), 480, 480, 80, coef=COEF_Z3) for cx, w in [(-0.5 ** (1 / 3) * (1 - (1 - min(1.0, s / 0.3)) ** 2), 3.0 * (0.02 / 3.0) ** s) for s in np.linspace(0, 1, 60)]],
                pole=-0.5 ** (1 / 3), spec10=frac_spec("newton", ((-2.0, 2.0), (-2.0, 2.0)), 640, 640, 120, coef=COEF_EX10), roots10=rts10, fail10=float((R10 < 0).mean()), n01=(newton_map(0j, COEF_EX10), newton_map(1 + 0j, COEF_EX10)), s01=(newton_slope(0j, COEF_EX10), newton_slope(1 + 0j, COEF_EX10)),
                slope_root=[newton_slope(r) for r in ROOTS_Z3], inf_mult=1.5, book=frac_spec("prog15d", box, 512, 512, 20))


_CARD15 = dict(zsquare=_c15_square, inverse=_c_inverse, dust=_c_dust, mset=_c_mset, shadow=_c_shadow, newton=_c_newton)
_C15 = {}


def card15(part):
    """第 15 章的畫面數字（算一次就記住）。"""
    if part not in _C15:
        _C15[part] = _CARD15[part]()
    return _C15[part]


def check15():
    """第 15 章：每個數字、書上錯誤都重算；第二法寫在各段（ref\\md\\ch15_formulas.md §5）。"""
    import sympy as sp
    from scipy import ndimage
    rng = np.random.default_rng(15)
    # ---------- 式 (15.4)–(15.8)：符號核對
    z, cs, m = sp.symbols("z c m")
    f2 = sp.expand((z ** 2 + cs) ** 2 + cs - z)
    assert sp.expand((z ** 2 - z + cs) * (z ** 2 + z + cs + 1)) == f2 == z ** 4 + 2 * cs * z ** 2 - z + cs ** 2 + cs
    assert sp.expand(sp.diff((z ** 2 + cs) ** 2 + cs, z) - 4 * z * (z ** 2 + cs)) == 0
    assert sp.rem(4 * z * (z ** 2 + cs) - (4 + 4 * cs), z ** 2 + z + cs + 1, z) == 0                    # (f²)′ = 4 + 4c 在週期 2 點上
    mu = sp.symbols("mu")
    assert sp.expand((mu / 2) ** 2 - mu / 2 + (mu / 2 - mu ** 2 / 4)) == 0                              # 式 (15.6)
    # ---------- 不動點的倍率：z_{1,1} 永遠不吸引（書上錯誤）；心臟線兩法
    C = rng.uniform(-2.2, 0.8, 4000) + 1j * rng.uniform(-1.3, 1.3, 4000)
    for c in C[:600]:
        z1, z2 = fix_points(c)
        assert abs(z1 * z1 + c - z1) < 1e-12 and abs(z2 * z2 + c - z2) < 1e-12 and abs(z1 + z2 - 1) < 1e-12        # 倍率和 = 2（非書上）
        assert z1.real >= 0.5 and abs(2 * z1) >= 1
    assert all(in_cardioid(c) == bool(in_cardioid_q(c.real, c.imag)) for c in C)
    ins = [c for c in C if in_cardioid(c) and abs(stable_mult(c)) < 0.9]
    assert len(ins) > 300 and all(abs(attract_period(c, 4000)[2] - stable_mult(c)) < 1e-6 and attract_period(c, 4000)[0] == 1 for c in ins[:80])   # 第二法：直接迭代的倍率
    for t in rng.uniform(0, 7, 50):                                                                     # μ ↦ c 在圓盤內一對一：兩個 μ 同像 ⇔ μ + ν = 2
        mu_ = 0.97 * cmath.exp(1j * t)
        assert abs(c_of_mu(2 - mu_) - c_of_mu(mu_)) < 1e-12 and abs(stable_mult(c_of_mu(mu_)) - mu_) < 1e-10
    P = cardioid(2001)
    assert abs(shape_area(P) - 3 * math.pi / 8) < 1e-4 and abs(shape_area(disc2(2001)) - math.pi / 16) < 1e-4       # 面積 π Σ n|a_n|²
    assert abs(c_of_mu(1) - 0.25) < 1e-15 and abs(c_of_mu(-1) + 0.75) < 1e-15 and abs(max(P[:, 1]) - 3 * math.sqrt(3) / 8) < 1e-5
    # ---------- 週期 2、3
    for c in C[:200]:
        a, b = cycle2(c)
        assert abs(a * a + c - b) < 1e-11 and abs(b * b + c - a) < 1e-11 and abs(4 * a * b - mult2(c)) < 1e-10
    for c in (-1 + 0.1j, -0.9 - 0.15j, -1.1 + 0j):
        assert attract_period(c)[0] == 2 and abs(attract_period(c)[2] - mult2(c)) < 1e-8
    assert attract_period(-1.3 + 0j)[0] == 4 and abs(attract_period(-1.3 + 0j)[2] - 0.18054) < 1e-4 and abs(mult2(-1.3)) > 1            # 習題 15.9(i)
    phi3 = lambda c: [1, 1, 3 * c + 1, 2 * c + 1, 3 * c * c + 3 * c + 1, c * c + 2 * c + 1, c ** 3 + 2 * c * c + c + 1]
    for c in (-0.1 + 0.8j, -1.76 + 0j, 0.3 - 0.4j):                                                     # 第二法：Φ₃ 的根直接算倍率
        got = sorted(np.round([qcycle_mult(c, q, 3) for q in np.roots(phi3(c))], 6), key=abs)
        want = mult3(c)
        assert abs(got[0] - want[0]) < 1e-5 and abs(got[-1] - want[1]) < 1e-5
    p9 = attract_period(-0.1 + 0.8j)
    assert p9[0] == 3 and abs(p9[2] - (-0.604219 + 0.204468j)) < 1e-5 and abs(p9[2] - mult3(-0.1 + 0.8j)[0]) < 1e-8               # 習題 15.9(ii)
    cen = p3_centers()
    assert abs(cen[0] + 1.754878) < 1e-5 and abs(cen[1] - (-0.122561 + 0.744862j)) < 1e-5 and all(abs(mult3(q)[0]) < 1e-6 for q in cen)
    r13 = c_of_mu(cmath.exp(2j * math.pi / 3))
    assert abs(r13 - (-0.125 + 3 * math.sqrt(3) / 8 * 1j)) < 1e-13 and abs(mult3(r13)[0] - 1) < 1e-9 and abs(mult3(-1.75)[0] - 1) < 1e-6
    Cv = p3_curves()
    for q in Cv:
        assert np.abs(q[0] - q[-1]).max() < 1e-6 and all(abs(abs(mult3(complex(*r))[0]) - 1) < 1e-6 for r in q[::60])
    # ---------- 例、解答 15.1、15.2、15.4
    V = card15("zsquare")
    high = orbit_mp(("-0.5", "0.3"), 0, 500, 60)[-1]
    assert abs(complex(high) - fix_points(-0.5 + 0.3j)[1]) < 1e-12 and round(V["z500"].real, 4) == -0.3825 and round(V["z500"].imag, 4) == 0.17      # 書上錯誤：解答 15.1(a) 印 −0.3829
    assert round(V["ex1_m"], 4) == 0.8372
    z10 = V["z10"]
    assert round(z10.real / 1e197, 4) == -0.6674 and round(z10.imag / 1e197, 4) == 0.2396
    s41, s17 = math.sqrt(41), math.sqrt(17)
    z1, z2 = V["ex2_fix"]
    assert abs(z1 - complex(0.5 + math.sqrt(10 + 2 * s41) / 4, -math.sqrt(2 * s41 - 10) / 4)) < 1e-13 and abs(z2 - complex(0.5 - math.sqrt(10 + 2 * s41) / 4, math.sqrt(2 * s41 - 10) / 4)) < 1e-13
    a, b = V["ex2_cyc"]
    assert abs(a - complex(-0.5 + math.sqrt(2 + 2 * s17) / 4, -math.sqrt(2 * s17 - 2) / 4)) < 1e-13 and abs(b - complex(-0.5 - math.sqrt(2 + 2 * s17) / 4, math.sqrt(2 * s17 - 2) / 4)) < 1e-13
    assert abs(V["ex2_m2"] - 4j) < 1e-12 and abs(V["ex2_m"][0]) > 3 and abs(V["ex2_m"][1]) > 1.6 and V["ex2_esc"] > 0
    fx = ex4_fixed()
    assert len(fx) == 1 and round(fx[0].real, 4) == 1.8202 and round(fx[0].imag, 4) == -0.0284 and abs(ex4_map(fx[0]) - fx[0]) < 1e-12
    th = np.linspace(0, 40, 400001)                                                                     # 第二法：全範圍掃一次
    g = th - 4 / np.abs(1 - np.exp(1j * th) / 10) ** 2
    assert int((np.sign(g[:-1]) != np.sign(g[1:])).sum()) == 1
    # ---------- 逃逸半徑
    Z = rng.uniform(-6, 6, 20000) + 1j * rng.uniform(-6, 6, 20000)
    Cc = rng.uniform(-3, 3, 20000) + 1j * rng.uniform(-3, 3, 20000)
    k = np.abs(Z) > np.maximum(2, np.abs(Cc))
    assert (np.abs(Z[k] ** 2 + Cc[k]) > np.abs(Z[k])).all()
    # ---------- z²：角度加倍；性質的反例
    assert V["dbl7"][3] == Fraction(1, 7) and V["minus"] == [-1, 1, 1] and (-1) ** 2 == 1                 # J(0,0) 上的 −1 是先週期（書上「週期或混沌」要補）
    assert abs(abs(cmath.exp(0.3j) ** 2) - 1) < 1e-14
    assert esc_time(0j, 2 + 0j) == 1 and esc_time(0j, 0j) == -1                                          # 書上「軌道有界」要指明 z0 = 0：c = 0、z0 = 2 也連通卻發散
    w = 0.0                                                                                             # c = ¼：½ ∈ J，內部的點卻收斂到它（不是處處排斥）
    for n in range(1, 2000001):
        w = w * w + 0.25
    assert 0.9 < 2000000 * (0.5 - w) < 1.1 and esc_time(0.25, 0.5 + 1e-3) > 0 and esc_time(0.25, 0j, 20000) == -1
    pc = [pi_count(e) for e in (1e-2, 1e-4, 1e-6)]
    assert pc == [30, 312, 3140] and abs(pc[2] * 1e-3 - math.pi) < 0.01
    # ---------- 反向迭代：式 (15.2) 與演算法
    for _ in range(4000):
        w_, c = complex(*rng.normal(size=2)), complex(*rng.normal(size=2))
        r1, r2 = book_inverse(w_, c)
        assert abs(r1 * r1 + c - w_) < 1e-9 and abs(r1 + r2) < 1e-14 and abs(min(abs(r1 - cmath.sqrt(w_ - c)), abs(r1 + cmath.sqrt(w_ - c)))) < 1e-9
    assert book_inverse(3 + 4j, 0j) == (2 + 1j, -2 - 1j)
    V = card15("inverse")
    assert V["ex"] == (2 + 1j, -2 - 1j) and (2 + 1j) ** 2 == 3 + 4j
    assert np.nanmax(np.abs(V["push"][0])) > 1e6 and abs(V["push"][1][-1] - fix_points(V["c"])[1]) < 0.15
    assert abs(V["start"]["d"] - (1.33008 - 0.66259j)) < 1e-4 and round(V["start_m"]["d"], 3) == 2.972 and all(v > 2 for v in V["start_m"].values())
    Pa = V["P"]["a"]
    assert len(Pa) == 2 ** 15 and V["k_prog"] == 15 and V["k_text"] == 16
    r = Pa @ np.array([1, 1j])
    assert np.abs(r[1:] ** 2 + V["c"] - r[:-1]).max() < 1e-9                                            # 每一步都是逆像
    assert V["near_ok"]["a"] == (2048, 2048, 2048) and V["near_ok"]["c"][0] == 2048 and V["near_ok"]["c"][1] >= 2000       # 第二法：逃逸時間（δ = 0.005，24 個方向，3000 步）
    assert 0.90 < V["cover"]["a"] < 0.93 and 0.58 < V["cover"]["c"] < 0.62                               # 圖 15.1(c) 較疏
    q0 = inverse_points(0j, 4096, z0=3 + 4j)
    assert abs(np.hypot(*q0[60:].T) - 1).max() < 1e-9                                                   # c = 0：往回走收斂到單位圓
    q2 = inverse_points(-2 + 0j, 4096)
    assert np.abs(q2[:, 1]).max() < 1e-7 and np.abs(q2[:, 0]).max() <= 2 + 1e-9                          # c = −2：線段 [−2, 2]
    t = rng.uniform(0, 7, 200)
    assert np.abs((2 * np.cos(t)) ** 2 - 2 - 2 * np.cos(2 * t)).max() < 1e-12                            # 第二法：z = 2cos t 把它變成 t ↦ 2t
    tr = inverse_tree(V["c"], 6)
    assert [len(q) for q in tr] == [1, 2, 4, 8, 16, 32, 64]
    # ---------- 連通或塵埃
    V = card15("dust")
    assert V["cn"]["in"] == [1] * 8 and V["cn"]["out"] == [1, 1, 1, 1, 2, 4, 8, 16]                      # K_n 的塊數（900×900 格點，數值佐證）；4 ＝ c = 1.1i 的逃逸步數
    assert V["esc"] == dict(a=-1, b=18, c=-1, d=4, e=-1, f=75) and V["esc_mp"] == dict(b=18, f=75)      # 第二法：400 位
    assert round(V["mu_f"], 4) == 1.0012
    assert V["orb_i"] == [0, 1j, -1 + 1j, -1j, -1 + 1j] and all(V["orb_i"][k + 1] == V["orb_i"][k] ** 2 + 1j for k in range(4))
    assert V["per_count"] == [2, 4, 8, 16, 32, 64] and V["per_rep"] == [1, 3, 7, 15, 31, 63] and min(V["per_low"]) > 2     # 2^N 個根：只有一個吸引的不動點
    Q = np.concatenate([periodic_points(V["a"], p) for p in (3, 4)])
    Qr = Q[[abs(qcycle_mult(V["a"], q, 12)) > 1 for q in Q]]
    nc = near_counts(V["a"], np.column_stack([Qr.real, Qr.imag]), delta=0.01, m=32)
    assert (nc > 0).all()                                                                               # 不穩定週期點都在 K 的邊界上
    assert [V["cubic_crit"][k + 1] for k in range(2)] == [q ** 3 + 3 * q ** 2 for q in V["cubic_crit"][:2]] and 0 ** 3 + 3 * 0 ** 2 == 0
    assert V["cubic_comp"]["big"] > 15000 and V["cubic_comp"]["n"] >= 5                                  # 圖上：一大塊＋小塊
    # ---------- Mandelbrot：程式與文字
    for src, err in (("Num_iterations = 2**15\nfor i in range(num_iterations):\n    pass\n", NameError), ("def m(h, w, Max_it=50):\n    return max_iter + 0\nm(1, 1)\n", NameError)):
        try:
            exec(src, {})
            raise AssertionError
        except err:
            pass
    try:
        np.linspace(-2.5, 1, 3.5 / 0.5)
        raise AssertionError
    except TypeError:
        pass
    A = prog15c(120, 140, 50)
    ys, xs = np.linspace(-1.5, 1.5, 120), np.linspace(-2.5, 1, 140)
    B = np.array([[_esc1(x, y, 0.0, 0.0, 52, 2.0) for x in xs] for y in ys])
    assert ((A == 50) == (B < 0)).all()                                                                 # 程式的半徑就是 2（文字寫 4 是錯的）
    V = card15("mset")
    assert V["radius"]["diff"] == 196 and V["radius"]["in2"] < V["radius"]["in4"] and 1 < V["radius"]["mean"] < 1.3
    assert 1.50 < V["area"] < 1.52 and abs(V["a_card"] + V["a_disc"] - 1.374447) < 1e-5
    E, _ = esc_grid("mandel", ((-2.05, 0.55), (-1.2, 1.2)), 260, 240, 300, 2.0)
    assert ((E < 0) == (_esc_nobulb(((-2.05, 0.55), (-1.2, 1.2)), 260, 240, 300) < 0)).mean() > 0.999    # 跳過心臟線的捷徑不改結果
    for mu_, c_ in V["conj"]:
        if c_ is not None:
            assert abs(c_of_mu(mu_) - c_) < 1e-12
    assert abs(c_of_mu(V["conj"][2][0]) + 1.401155) < 1e-5
    assert abs(V["cb"][0] + 0.75) < 1e-10 and abs(V["cb"][1] + 1.25) < 1e-10 and abs(V["r_cb"][-1] - 4.669) < 2e-3
    for mu_ in rng.uniform(1, 4, 40):                                                                    # 共軛 x = ½ − z/μ
        x = rng.uniform(0, 1)
        zz = mu_ * (0.5 - x)
        assert abs(zz * zz + c_of_mu(mu_) - mu_ * (0.5 - mu_ * x * (1 - x))) < 1e-12
    Cp, Zp = V["slice"]
    assert Cp.min() >= -2 - 1e-9 and Cp.max() <= 0.25 + 1e-9 and np.abs(Zp).max() <= 2 + 1e-9
    assert esc_time(0.26) > 0 and esc_time(0.25, 0j, 20000) == -1 and esc_time(-2 + 0j) == -1 and esc_time(-2.01 + 0j) > 0
    assert abs(V["mini"] + 1.754878) < 1e-5 and -1.79 < V["mini_c"] < -1.75 and V["zoom_w"][-1] > 1000 * V["float_w"]
    # ---------- 圖 15.6 與習題 15.5–15.8
    V = card15("shadow")
    assert V["orb156"] == [0, -1, 2, -1, 2, -1] and V["crit156"] == [1, -2, 7, 34]
    assert abs(V["real_mu"][0] - 1) < 1e-12 and abs(V["real_mu"][59] + 1) < 1e-12 and abs(V["real_mu"][60] - 29 / 30) < 1e-9 and abs(V["real_mu"][-1] + 1) < 1e-12
    assert shift_orbit(2.2, 0, 8)[-1] > 1e3 and abs(shift_orbit(2.2, 1, 40)[-1] - shift_fix(2.2)[1]) < 1e-6      # c = 2.2：在 M + 2 裡，z0 = 0 卻逃走
    box = ((-2.0, 2.4), (-1.0, 1.0))
    E1, _ = esc_grid("shift1", box, 330, 150, 200, 4.0)
    E2, _ = esc_grid("shift0", box, 330, 150, 200, 4.0)
    M2 = _esc_nobulb(((-4.0, 0.4), (-1.0, 1.0)), 330, 150, 200, 5.0)
    assert ((E1 < 0) == (M2 < 0)).mean() > 0.998 and ((E1 < 0) != (E2 < 0)).mean() > 0.03                 # 正確的集合 ＝ M + 2；z0 = 0 的不是
    for c in (0.3 + 0.2j, -1 + 1j, 2 - 1j):
        a, b = shift_fix(c)
        assert abs(a * a - 2 * a + c - a) < 1e-12 and abs(b * b - 2 * b + c - b) < 1e-12
        a, b = shift_cyc(c)
        assert abs(a * a - 2 * a + c - b) < 1e-12 and abs(b * b - 2 * b + c - a) < 1e-12
    En, _ = esc_grid("neg", ((-1.0, 2.5), (-1.5, 1.5)), 70, 60, 100, 4.0)
    Em = _esc_nobulb(((-2.5, 1.0), (-1.5, 1.5)), 70, 60, 100, 4.0)[::-1, ::-1]
    assert ((En < 0) == (Em < 0)).mean() > 0.995                                                         # 習題 15.5、15.6：M 轉 180°
    for q in (2, 3, 4):
        assert esc_grid("multi", ((-0.3, 0.3), (-0.3, 0.3)), 8, 8, 60, 4.0, d=q)[0].max() == -1
    assert (esc_grid("multi", ((-0.7, 0.7), (-0.7, 0.7)), 60, 60, 80, 4.0, d=3)[0] < 0).sum() == (esc_grid("multi", ((-0.7, 0.7), (-0.7, 0.7)), 60, 60, 80, 4.0, d=3)[0][::-1, ::-1] < 0).sum()
    # ---------- 牛頓
    z_ = sp.symbols("z")
    N3 = z_ - (z_ ** 3 - 1) / (3 * z_ ** 2)
    assert sp.simplify(N3 - (2 * z_ ** 3 + 1) / (3 * z_ ** 2)) == 0 and sp.simplify(sp.diff(N3, z_) - sp.Rational(2, 3) * (1 - z_ ** -3)) == 0
    N10 = z_ - (z_ ** 3 - 2 * z_ + 2) / (3 * z_ ** 2 - 2)
    assert N10.subs(z_, 0) == 1 and N10.subs(z_, 1) == 0 and sp.diff(N10, z_).subs(z_, 0) == 0 and sp.diff(N10, z_).subs(z_, 1) == 6
    V = card15("newton")
    assert max(abs(q) for q in V["slope_root"]) < 1e-14 and V["n01"] == (1, 0) and V["s01"][0] == 0 and V["s01"][1] == 6
    assert all(abs(q - 1 / 3) < 1e-3 for q in V["share"]) and V["fail"] < 1e-3 and V["near3"] == (1092, 1092) and V["tree_n"] == [3, 9, 27, 81, 243, 729, 2187]
    assert np.abs(newton_map(newton_map(V["tree"][1]))).max() < 1e-8                                       # 第 2 層走兩步回到極點 0
    pts = rng.uniform(-2, 2, 200) + 1j * rng.uniform(-2, 2, 200)
    assert np.abs(newton_map(n3_preimages(pts)) - pts[:, None]).max() < 1e-9                              # 逆映射的三個根
    assert abs(V["pole"] + 0.793700526) < 1e-8 and abs(newton_map(V["pole"] + 0j)) < 1e-12
    J15 = prog15b(-1 + 0j, 24, 24, 10, 200)                                                              # Program 15b 照抄版跑得動；c = −1 的 K 有內部
    assert J15.max() == 1 and J15.min() < 0.02 and (J15 == 1).mean() > 0.05
    I, last = prog15d(48)
    assert (I == _prog15d_grid(48)).all()                                                               # numba 版＝照抄版
    Rn, _ = newton_grid(COEF_Z3, ((-1.5, 1.5), (-1.5, 1.5)), 48, 48, 80)
    gx = (np.arange(48) + .5) / 48 * 3 - 1.5
    rt = newton_roots()
    ok = 0
    for j, y in enumerate(gx[::-1]):
        for i, x in enumerate(gx):
            q = complex(x, y)
            for _ in range(80):
                q = (2 * q ** 3 + 1) / (3 * q ** 2)
            ok += int(np.abs(rt - q).argmin() == Rn[j, i])
    assert ok == 48 * 48                                                                                 # 第二法：照公式迭代
    assert 0.009 < V["fail10"] < 0.012
    Rb, _ = newton_grid(COEF_EX10, ((-0.05, 0.05), (-0.05, 0.05)), 40, 40, 200)
    assert (Rb == -1).all()                                                                              # z = 0 附近一整塊不收斂
    q = 0.05 + 0.03j
    for _ in range(40):
        q = newton_map(q, COEF_EX10)
    assert min(abs(q), abs(q - 1)) < 1e-12
    # ---------- 圖 15.2 的 c 落在哪裡
    assert all(in_cardioid(c) for c in (-0.5 + 0.3j, 0j, -0.5 + 0j, -0.7 + 0j)) and not in_cardioid(-0.1 + 0.65j) and not in_cardioid(-1 + 0j)
    assert attract_period(-1 + 0j)[0] == 2 and attract_period(-0.123 + 0.745j)[0] == 3 and abs(attract_period(-0.123 + 0.745j)[2]) < 0.01
    assert abs(stable_mult(-0.1 + 0.65j)) - 1 < 0.0013
    # ---------- notes\\plan_ch15.md §0 的數字表（照印出來的位數）
    V = card15("zsquare")
    r2 = lambda z, d=4: (round(z.real, d), round(z.imag, d))
    assert r2(V["z11"]) == (1.3825, -0.17) and r2(V["z12"]) == (-0.3825, 0.17) and round(abs(V["m11"]), 3) == 2.786 and round(abs(V["m12"]), 3) == 0.837
    assert r2(V["ex2_fix"][0]) == (1.6939, -0.4188) and r2(V["ex2_fix"][1]) == (-0.6939, 0.4188) and r2(V["ex2_cyc"][0]) == (0.3002, -0.6248) and r2(V["ex2_cyc"][1]) == (-1.3002, 0.6248)
    assert round(abs(V["ex2_m"][0]), 3) == 3.49 and round(abs(V["ex2_m"][1]), 3) == 1.621 and V["ex2_esc"] == 3
    V = card15("inverse")
    assert [round(V["start_m"][k], 3) for k in "abcd"] == [2.786, 2.885, 3.236, 2.972] and round(V["cover"]["a"], 3) == 0.913 and round(V["cover"]["c"], 3) == 0.597 and V["near_ok"]["c"][1] == 2006
    assert [round(q, 2) for q in card15("dust")["per_low"]] == [2.79, 2.33, 5.27, 5.44, 7.1, 12.69]
    V = card15("mset")
    assert [round(q, 6) for q in V["cb"][:6]] == [-0.75, -1.25, -1.368099, -1.394046, -1.399631, -1.400829] and [round(q, 4) for q in V["r_cb"]] == [4.2337, 4.5515, 4.6458, 4.6639, 4.6681, 4.669]
    assert round(V["area"], 3) == 1.508 and round(V["a_card"], 4) == 1.1781 and round(V["a_disc"], 4) == 0.1963 and round(V["a_card"] + V["a_disc"], 4) == 1.3744
    assert round(V["float_w"] * 1e13, 1) == 1.4 and round(V["ulp"] * 1e16, 1) == 2.2 and round(V["zoom_w"][0] / V["zoom_w"][-1]) == 60 and len(V["zoom"]) == 90 and len(V["walk"]) == 61 and len(V["frames"]) == 13
    assert [round(m, 6) for m, _ in V["conj"]] == [3.0, 3.44949, 3.569946, 3.828427, 4.0] and round(c_of_mu(V["conj"][2][0]), 6) == -1.401155
    V = card15("shadow")
    assert round(V["root13"].real, 3) == -0.125 and round(V["root13"].imag, 4) == 0.6495 and [round(q.real, 6) for q in V["centers"]] == [-1.754878, -0.122561, -0.122561] and round(V["centers"][1].imag, 6) == 0.744862
    assert round(V["ex9"]["i"][2].real, 4) == 0.1805 and r2(V["ex9"]["ii"][2]) == (-0.6042, 0.2045) and round(abs(V["ex9"]["ii"][2]), 3) == 0.638 and len(V["real_mu"]) == 120
    assert [(p_[1], round(p_[2], 2)) for p_ in V["pi"]] == [(30, 3.0), (312, 3.12), (3140, 3.14)]
    V = card15("newton")
    assert [round(q, 4) for q in V["share"]] == [0.3334, 0.3333, 0.3334] and round(V["fail10"], 4) == 0.0106 and round(V["pole"], 6) == -0.793701 and len(V["spec_zoom"]) == 60
    assert [round(q.real, 5) for q in sorted(V["roots10"], key=lambda z: z.real)] == [-1.76929, 0.88465, 0.88465] and round(abs(V["roots10"][0].imag), 5) == 0.58974


def _esc_nobulb(box, W, H, N, R=2.0):
    """第二法：不跳過心臟線的 z² + c 逃逸格點（用 z0 = 0 的 multi，d = 2）-> E。"""
    return esc_grid("multi", box, W, H, N, R, d=2)[0]


# ================================================================ 第 17 章：碎形與多重碎形（API 在檔頭 docstring）
LN2, LN3 = math.log(2.0), math.log(3.0)
MOTIFS = {"koch": (1 / 3, cmath.exp(1j * math.pi / 3) / 3, cmath.exp(-1j * math.pi / 3) / 3, 1 / 3),      # Program 17a 的四段（角 0、π/3、−π/3、0）
          "square": (1 / 3, 1j / 3, 1 / 3, -1j / 3, 1 / 3),                                              # Koch 方形的五段
          "levy": ((1 + 1j) / 2, (1 - 1j) / 2)}                                                          # 習題 17.1(b)：直角尺，兩段 1/√2
CANTOR_KEEP = {"cantor": ((Fraction(0), Fraction(1, 3)), (Fraction(2, 3), Fraction(1))),
               "ex1a": ((Fraction(0), Fraction(1, 5)), (Fraction(2, 5), Fraction(3, 5)), (Fraction(4, 5), Fraction(1)))}
SIER_V = (0j, complex(2, 2 * math.sqrt(3)), 4 + 0j)                                                    # Program 17b 的三個頂點
FERN_BOOK = ((((0.0, 0.0), (0.0, 0.2)), (0.0, 0.0)), (((0.85, 0.05), (-0.04, 0.85)), (0.0, 1.6)),      # Program 17c：(矩陣, 平移)
             (((0.2, -0.26), (0.23, 0.22)), (0.0, 1.6)), (((-0.15, 0.28), (0.26, 0.24)), (0.0, 0.44)))
FERN_STD = ((((0.0, 0.0), (0.0, 0.16)), (0.0, 0.0)), (((0.85, 0.04), (-0.04, 0.85)), (0.0, 1.6)),      # 文獻（未驗證）常見的 Barnsley 係數
            (((0.2, -0.26), (0.23, 0.22)), (0.0, 1.6)), (((-0.15, 0.28), (0.26, 0.24)), (0.0, 0.44)))
FERN_P = (0.01, 0.85, 0.07, 0.07)
TABLE171 = dict(inv=(12, 15, 18, 24, 38, 44), N=(14, 24, 28, 34, 60, 83), x=(2.4849, 2.7081, 2.8904, 3.1781, 3.6376, 3.7842),
                y=(2.6391, 3.1781, 3.3322, 3.5264, 4.0943, 4.4188), fit=(1.2246, -0.2817, 0.9857))
TABLE172 = dict(inv=(12, 16, 20, 24, 28, 32), N=(47, 58, 76, 93, 109, 131), x=(2.4849, 2.7726, 2.9957, 3.1781, 3.3322, 3.4657),
                y=(3.8501, 4.0604, 4.3307, 4.5326, 4.6914, 4.8752), fit=(1.0562, 1.1810, 0.9961))
FIG1717 = {"a": (0.05, 0.25, 0.3, 0.4), "c": (0.75, 0.1, 0.03, 0.12), "e": (0.25, 0.3, 0.2, 0.25)}      # 圖 17.17：左上、右上、左下、右下
EX4 = {"i": (1 / 3, 2 / 3), "ii": (1 / 9, 8 / 9)}
EX7 = {"i": (0.5, 0.5), "ii": (0.25, 0.75), "iii": (0.4, 0.6)}
EX8 = ((1 / 3, 2), (1 / 6, 2))          # 圖 17.20：p1 p2 p2 p1，(權重, 段數)
EX9 = ((1 / 9, 3), (1 / 3, 2))          # 圖 17.21：p1 p1 p2 p2 p1


# ---------------------------------------------------------------- Cantor 集（Fraction 是精確的）
def cantor_intervals(k, keep="cantor"):
    """第 k 階留下的區間 [(a, b), …]（Fraction，由左到右）；keep 是 CANTOR_KEEP 的鍵或 ((a,b), …)（[0,1] 裡留下的子區間）。"""
    K = CANTOR_KEEP[keep] if isinstance(keep, str) else keep
    out = [(Fraction(0), Fraction(1))]
    for _ in range(k):
        out = [(a + (b - a) * u, a + (b - a) * v) for a, b in out for u, v in K]
    return out


def ternary_book(x, n):
    """p. 435 的演算法（分子乘 3，≥ 分母就減掉、記下商）：x 是真分數 Fraction -> (前 n 位數字, 每一步乘 3 之後的分子)。"""
    x = Fraction(x)
    num, den = x.numerator, x.denominator
    digits, rows = [], []
    for _ in range(n):
        num *= 3
        rows.append(num)
        d = num // den
        digits.append(d)
        num -= d * den
    return digits, rows


def ternary_period(x):
    """有理數的三進位展開 -> (前段, 循環節)（數字串列）；有限小數的循環節是 [0]。"""
    x = Fraction(x)
    seen, digs = {}, []
    while x not in seen:
        seen[x] = len(digs)
        x *= 3
        d = int(x)
        digs.append(d)
        x -= d
    s = seen[x]
    return digs[:s], digs[s:]


def in_cantor(x, keep="cantor"):
    """精確判斷有理數 x 在不在極限集合裡：沿反函數走（每一步落在哪一段就放大回 [0,1]），走到重複就是在裡面；落在縫裡就不在。"""
    K = CANTOR_KEEP[keep] if isinstance(keep, str) else keep
    x = Fraction(x)
    if not 0 <= x <= 1:
        return False
    seen = set()
    while x not in seen:
        seen.add(x)
        for a, b in K:
            if a <= x <= b:
                x = (x - a) / (b - a)
                break
        else:
            return False
    return True


def cantor_fn(x):
    """Cantor 函數（三進位只有 0、2 的數 -> 把 2 換成 1 讀成二進位）：x 在 Cantor 集裡的有理數 -> Fraction（非書上）。"""
    pre, per = ternary_period(x)
    if 1 in pre or 1 in per:
        raise ValueError("不在 Cantor 集（或是用 1 結尾的端點）")
    b = [d // 2 for d in pre]
    c = [d // 2 for d in per]
    v = sum(Fraction(d, 2 ** (i + 1)) for i, d in enumerate(b))
    rep = sum(Fraction(d, 2 ** (i + 1)) for i, d in enumerate(c))
    return v + rep / (1 - Fraction(1, 2 ** len(c))) / 2 ** len(b)


def ex6_sets(n):
    """習題 17.6：f(x) = 1 − 4x（x ≤ 1/2）、4x − 3（x > 1/2）；S_n = 走 n 步都還在 [0,1] 的點（Fraction 區間，由左到右）。"""
    S = [(Fraction(0), Fraction(1))]
    for _ in range(n):
        T = []
        for a, b in S:
            T.append(((1 - b) / 4, (1 - a) / 4))      # 左支 x = (1 − y)/4（反向）
            T.append(((a + 3) / 4, (b + 3) / 4))      # 右支 x = (y + 3)/4
        S = sorted(T)
    return S


def ex6_f(x):
    return 1 - 4 * x if x <= Fraction(1, 2) else 4 * x - 3


# ---------------------------------------------------------------- Koch 曲線、Koch 方形、雪花、Lévy（複數點列）
def motif_curve(k, motif="koch", z0=0j, z1=1 + 0j):
    """第 k 階的折線（每段換成 motif）-> complex (段數^k + 1,)。motif 是 MOTIFS 的鍵或複數步（和為 1）；角度向左（逆時針）為正。"""
    m = np.asarray(MOTIFS[motif] if isinstance(motif, str) else motif, complex)
    steps = np.array([z1 - z0], complex)
    for _ in range(k):
        steps = (steps[:, None] * m[None, :]).ravel()
    return z0 + np.concatenate([[0j], np.cumsum(steps)])


def prog17a(k=6):
    """Program 17a 照原樣（第 i 段的方向＝i 的四進位數字對應的角加起來）-> (x, y) 陣列。"""
    n_lines = 4 ** k
    h = 3 ** (-k)
    x = [0] * (n_lines + 1)
    y = [0] * (n_lines + 1)
    segment = [0] * n_lines
    angle = [0, np.pi / 3, -np.pi / 3, 0]
    for i in range(n_lines):
        m = i
        ang = 0
        for j in range(k):
            segment[j] = np.mod(m, 4)
            m = math.floor(m / 4)
            ang = ang + angle[segment[j]]
        x[i + 1] = x[i] + h * np.cos(ang)
        y[i + 1] = y[i] + h * np.sin(ang)
    return np.array(x, float), np.array(y, float)


def island(k, motif="square", sides=4, inward=False):
    """單位正方形（sides=4）或邊長 1 的正三角形（sides=3）的每一邊換成第 k 階的 motif 曲線 -> 閉折線 complex（不重複起點，逆時針）。
    inward=False 往外長（Koch 方形、雪花），True 往裡長（倒 Koch 方形、倒雪花）。"""
    m = np.asarray(MOTIFS[motif], complex)
    m = m if inward else m.conj()                    # 逆時針走：往左是裡面
    V = [0j, 1 + 0j, 1 + 1j, 1j] if sides == 4 else [0j, 1 + 0j, cmath.exp(1j * math.pi / 3)]
    out = [motif_curve(k, m, V[i], V[(i + 1) % sides])[:-1] for i in range(sides)]
    return np.concatenate(out)


def shoelace(z):
    """閉折線的有號面積（逆時針為正）。"""
    z = np.asarray(z, complex)
    return 0.5 * float(np.sum(z.real * np.roll(z.imag, -1) - z.imag * np.roll(z.real, -1)))


def winding(z, X, Y, chunk=200000):
    """閉折線 z 在點 (X, Y)（同形陣列）的繞數（射線往右）-> int 陣列。"""
    z = np.asarray(z, complex)
    a, b = z, np.roll(z, -1)
    x0, y0, x1, y1 = a.real, a.imag, b.real, b.imag
    Xin = X
    X, Y = np.asarray(X, float).ravel(), np.asarray(Y, float).ravel()
    W = np.zeros(X.shape, int)
    step = max(1, chunk // len(z))
    for s in range(0, len(X), step):
        xs, ys = X[s:s + step], Y[s:s + step]
        up = (y0[None, :] <= ys[:, None]) & (y1[None, :] > ys[:, None])
        dn = (y1[None, :] <= ys[:, None]) & (y0[None, :] > ys[:, None])
        with np.errstate(divide="ignore", invalid="ignore"):
            xi = x0[None, :] + (ys[:, None] - y0[None, :]) * (x1 - x0)[None, :] / (y1 - y0)[None, :]
        right = xi > xs[:, None]
        W[s:s + len(xs)] = (up & right).sum(1) - (dn & right).sum(1)
    return W.reshape(np.shape(Xin))


def lattice_cells(k, box=(-1.0, 2.0)):
    """邊長 3^{-k} 的格子中心 (X, Y)（Koch 方形的邊都在這組格線上，所以每個格子整個在裡面或整個在外面）。"""
    h = 3.0 ** (-k)
    n = int(round((box[1] - box[0]) / h))
    c = box[0] + h * (np.arange(n) + 0.5)
    X, Y = np.meshgrid(c, c)
    return X, Y, h


def koch_square_area(k):
    """Koch 方形第 k 階的面積（Fraction）：書上的級數 1 + 4·3^{-2} + 4·5·3^{-4} + … + 4·5^{k−1}·3^{-2k}。閉式 2 − (5/9)^k（非書上）。"""
    return 1 + sum(Fraction(4 * 5 ** (j - 1), 9 ** j) for j in range(1, k + 1))


def snow_area(k):
    """Koch 雪花第 k 階的面積 ÷ (√3/4)（Fraction）：1 + Σ 3·4^{j−1}/9^j。閉式 8/5 − (3/5)(4/9)^k（非書上）。"""
    return 1 + sum(Fraction(3 * 4 ** (j - 1), 9 ** j) for j in range(1, k + 1))


# ---------------------------------------------------------------- Sierpiński、Pascal、地毯、IFS
def prog17b(iterates=50000, seed=17):
    """Program 17b 照原樣（random 模組，種子 seed）-> (x, y) 陣列。起點在單位正方形裡隨機，可能不在三角形裡；全部的點都畫（沒有丟掉前幾點）。"""
    import random as _r
    rnd = _r.Random(seed)
    vertices = [(0, 0), (2, 2 * np.sqrt(3)), (4, 0)]
    x, y = [0] * iterates, [0] * iterates
    x[0], y[0] = rnd.random(), rnd.random()
    for i in range(1, iterates):
        k = rnd.randint(0, 2)
        x[i], y[i] = 0.5 * (vertices[k][0] + x[i - 1]), 0.5 * (vertices[k][1] + y[i - 1])
    return np.array(x, float), np.array(y, float)


@njit(cache=True)
def _ifs_run(A, T, cum, u, x, y):
    n = len(u)
    out = np.empty((n, 2))
    for i in range(n):
        j = 0
        while u[i] > cum[j]:
            j += 1
        x, y = A[j, 0, 0] * x + A[j, 0, 1] * y + T[j, 0], A[j, 1, 0] * x + A[j, 1, 1] * y + T[j, 1]
        out[i, 0], out[i, 1] = x, y
    return out


def ifs_points(maps, probs, n, seed=17, z0=(0.0, 0.0), skip=0):
    """IFS 的混沌遊戲（定義 17.2）：maps = ((矩陣, 平移), …)，依 probs 隨機選 -> (n, 2)（丟掉前 skip 點）。"""
    A = np.array([m[0] for m in maps], float)
    T = np.array([m[1] for m in maps], float)
    cum = np.cumsum(np.asarray(probs, float))
    cum[-1] = 1.0
    u = np.random.default_rng(seed).random(n + skip)
    return _ifs_run(A, T, cum, u, float(z0[0]), float(z0[1]))[skip:]


def sier_maps(V=SIER_V):
    """混沌遊戲的三個映射 x -> (x + V_k)/2（IFS 的寫法）。"""
    return tuple((((0.5, 0.0), (0.0, 0.5)), (0.5 * v.real, 0.5 * v.imag)) for v in V)


def chaos_game(n, seed=17, z0=None, V=SIER_V):
    """混沌遊戲（三個頂點機率各 1/3）-> (n+1, 2)，第 0 點是起點（不丟暫態）。"""
    z0 = (0.3, 0.2) if z0 is None else z0
    P = ifs_points(sier_maps(V), (1 / 3, 1 / 3, 1 / 3), n, seed, z0)
    return np.vstack([np.array(z0, float)[None, :], P])


def sier_depth(P, m, V=SIER_V, tol=1e-9):
    """點 P (n,2) 是否在第 m 階的 3^m 個三角形裡（重心座標：λ_k ≥ 1/2 就在第 k 個角，放大 2 倍再看；第二法）-> bool (n,)。"""
    a, b, c = (np.array([v.real, v.imag]) for v in V)
    M = np.column_stack([b - a, c - a])
    L = np.linalg.solve(M, (np.asarray(P, float) - a).T).T
    lam = np.column_stack([1 - L.sum(1), L[:, 0], L[:, 1]])
    ok = (lam >= -tol).all(1)
    for _ in range(m):
        k = lam.argmax(1)
        top = lam[np.arange(len(lam)), k]
        ok &= top >= 0.5 - tol
        lam = 2 * lam
        lam[np.arange(len(lam)), k] -= 1
        tol *= 2
    return ok


def sier_triangles(k, V=SIER_V):
    """挖掉中間三角形的第 k 階：(3^k, 3) complex 頂點（圖 17.8 的作法；習題 17.3）。"""
    T = np.array([list(V)], complex)
    for _ in range(k):
        a, b, c = T[:, 0], T[:, 1], T[:, 2]
        ab, bc, ca = (a + b) / 2, (b + c) / 2, (c + a) / 2
        T = np.concatenate([np.stack([a, ab, ca], 1), np.stack([ab, b, bc], 1), np.stack([ca, bc, c], 1)])
    return T


def pascal(rows):
    """Pascal 三角形前 rows 列（整數）。"""
    out = [[1]]
    for _ in range(rows - 1):
        r = out[-1]
        out.append([1] + [r[i] + r[i + 1] for i in range(len(r) - 1)] + [1])
    return out


def carpet_squares(k):
    """Sierpiński 地毯第 k 階留下的 8^k 個正方形：(x0, y0, 邊長)（Fraction；習題 17.4）。"""
    out = [(Fraction(0), Fraction(0), Fraction(1))]
    for _ in range(k):
        out = [(x + i * s / 3, y + j * s / 3, s / 3) for x, y, s in out for i in range(3) for j in range(3) if (i, j) != (1, 1)]
    return out


def ifs_norms(maps):
    """每個仿射映射的線性部分的奇異值（大的在前）與行列式 -> [(σ1, σ2, det), …]：σ1 < 1 就是壓縮（hyperbolic IFS）。"""
    out = []
    for M, _ in maps:
        s = np.linalg.svd(np.array(M, float), compute_uv=False)
        out.append((float(s[0]), float(s[1]), float(np.linalg.det(np.array(M, float)))))
    return out


def prog17c(num_points=60000, seed=17):
    """Program 17c 照原樣（np.random.choice 選映射，300×300 的格子）-> (fern 陣列, 最小/最大的 cx, cy)。"""
    fs = [lambda x, y, M=M, t=t: (M[0][0] * x + M[0][1] * y + t[0], M[1][0] * x + M[1][1] * y + t[1]) for M, t in FERN_BOOK]
    rng = np.random.RandomState(seed)
    width = height = 300
    fern = np.zeros((width, height))
    x, y = 0, 0
    cxs, cys = [], []
    idx = rng.choice(4, size=num_points, p=list(FERN_P))     # 和逐次 np.random.choice(fs, p=…) 同分布（一次抽完，快）
    for i in range(num_points):
        x, y = fs[idx[i]](x, y)
        cx, cy = int(width / 2 + x * width / 10), int(y * height / 10)
        fern[cy, cx] = 1
        cxs.append(cx)
        cys.append(cy)
    return fern, (min(cxs), max(cxs), min(cys), max(cys))


# ---------------------------------------------------------------- 維數：相似維數、Moran 方程、盒計數
def sim_dim(N, l):
    """定義 17.3：D = ln N / (−ln l)。"""
    return math.log(N) / -math.log(l)


def moran_dim(ratios, lo=0.0, hi=10.0):
    """Σ r_i^D = 1 的根（二分法；比例都相等時就是 ln N/(−ln r)；第二法，非書上）。"""
    g = lambda D: sum(r ** D for r in ratios) - 1
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if g(mid) > 0 else (lo, mid)
    return (lo + hi) / 2


def box_counts(P, inv, origin=(0.0, 0.0), unit=1.0):
    """點集 P (n,2) 的盒計數：格子邊長 l = unit/inv（inv 是 1/l 的串列），格線過 origin -> 每個 l 的非空格子數（np.array）。"""
    P = np.asarray(P, float)
    out = []
    for m in inv:
        l = unit / m
        I = np.floor((P - np.asarray(origin, float)) / l).astype(np.int64)
        key = (I[:, 0] + (1 << 30)) * (1 << 31) + (I[:, 1] + (1 << 30))
        out.append(len(np.unique(key)))
    return np.array(out)


def box_cells(P, l, origin=(0.0, 0.0)):
    """非空格子的左下角 (m, 2)（資料座標；畫格子用）。"""
    I = np.unique(np.floor((np.asarray(P, float) - np.asarray(origin, float)) / l).astype(np.int64), axis=0)
    return np.asarray(origin, float) + l * I


def densify(z, h):
    """折線（complex）每段補點，間距 ≤ h -> (m, 2)：讓曲線經過的格子都有點（盒計數用）。"""
    z = np.asarray(z, complex)
    d = np.abs(np.diff(z))
    n = np.maximum(1, np.ceil(d / h).astype(int))
    parts = [z[i] + (z[i + 1] - z[i]) * np.arange(n[i]) / n[i] for i in range(len(z) - 1)] + [z[-1:]]
    w = np.concatenate(parts)
    return np.column_stack([w.real, w.imag])


def loglog_fit(inv, N):
    """最小平方法：ln N 對 −ln l = ln(inv) -> (斜率, 截距, 相關係數)。"""
    x, y = np.log(np.asarray(inv, float)), np.log(np.asarray(N, float))
    A = np.vstack([x, np.ones_like(x)]).T
    s, c = np.linalg.lstsq(A, y, rcond=None)[0]
    return float(s), float(c), float(np.corrcoef(x, y)[0, 1])


@njit(cache=True)
def _hen17(a, b, x, y, n, skip):
    out = np.empty((n, 2))
    for i in range(n + skip):
        x, y = a + b * y - x * x, x
        if i >= skip:
            out[i - skip, 0], out[i - skip, 1] = x, y
    return out


def henon17(n=5000, skip=100, x0=0.1, y0=0.1, a=1.2, b=0.4):
    """例 17.3：x' = 1.2 + 0.4y − x²、y' = x -> (n, 2)（丟掉 skip 步）。和第 14 章 x' = 1 − αx² + y、y' = βx 共軛：(x, y) = (αX, αY/β)（非書上）。"""
    return _hen17(float(a), float(b), float(x0), float(y0), int(n), int(skip))


@njit(cache=True)
def _sfr_run(A, B, zr, zi, n, skip):
    out = np.empty((n, 2))
    lam1 = 0.0
    lam2 = 0.0
    v1r, v1i, v2r, v2i = 1.0, 0.0, 0.0, 1.0
    for i in range(n + skip):
        r2 = zr * zr + zi * zi
        c, s = math.cos(r2), math.sin(r2)
        # E' = A + B E e^{i|E|²}；Jacobian（實形式）
        ur, ui = zr * c - zi * s, zr * s + zi * c
        j11 = B * (c - 2 * zr * ui)
        j12 = B * (-s - 2 * zi * ui)
        j21 = B * (s + 2 * zr * ur)
        j22 = B * (c + 2 * zi * ur)
        zr, zi = A + B * ur, B * ui
        if i >= skip:
            out[i - skip, 0], out[i - skip, 1] = zr, zi
            a1, a2 = j11 * v1r + j12 * v1i, j21 * v1r + j22 * v1i
            b1, b2 = j11 * v2r + j12 * v2i, j21 * v2r + j22 * v2i
            n1 = math.hypot(a1, a2)
            a1, a2 = a1 / n1, a2 / n1
            d = b1 * a1 + b2 * a2
            b1, b2 = b1 - d * a1, b2 - d * a2
            n2 = math.hypot(b1, b2)
            v1r, v1i, v2r, v2i = a1, a2, b1 / n2, b2 / n2
            lam1 += math.log(n1)
            lam2 += math.log(n2)
    return out, lam1 / n, lam2 / n


def sfr_attractor(A=10.0, B=0.15, n=200000, skip=1000):
    """第 16 章的 SFR 映射 E' = A + B E e^{i|E|²}（φ_L = 0）：(點 (n,2), h1, h2)（切向量＋Gram–Schmidt）。面積每步乘 B²（det J = B²）。"""
    return _sfr_run(float(A), float(B), float(A), 0.0, int(n), int(skip))


def ky_dim(h1, h2):
    """Kaplan–Yorke 維數 1 + h1/|h2|（h1 > 0 > h2；非書上，數值佐證）。"""
    return 1 + h1 / abs(h2)


# ---------------------------------------------------------------- 多重碎形
def tau_c(q, p, r=1 / 3):
    """自相似測度、比例都是 r：τ(q) = ln Σ p_i^q / ln(1/r)（式 17.3 的解；例 17.4 的 ln(p1^q + p2^q)/ln 3）。q 可以是陣列。"""
    q = np.asarray(q, float)
    p = np.asarray(p, float)
    return np.log(np.sum(p[:, None] ** q.ravel()[None, :], 0)).reshape(q.shape) / math.log(1 / r)


def tau_eq(q, p, r, lo=-200.0, hi=200.0):
    """式 (17.3)：Σ p_i^q r_i^τ = 1 的根（二分法；比例可以不等；第二法）。"""
    g = lambda t: sum(pi ** q * ri ** t for pi, ri in zip(p, r)) - 1      # τ 越大越小
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if g(mid) > 0 else (lo, mid)
    return (lo + hi) / 2


def Dq_c(q, p, r=1 / 3):
    """D_q = τ(q)/(1 − q)；q = 1 時是 D_1 = Σ p ln p / Σ p ln r（資訊維數；正確的號，非書上 p. 449 的寫法）。"""
    q = np.atleast_1d(np.asarray(q, float))
    p = np.asarray(p, float)
    out = np.empty_like(q)
    one = np.abs(q - 1) < 1e-9
    out[~one] = tau_c(q[~one], p, r) / (1 - q[~one])
    out[one] = float(np.sum(p * np.log(p)) / math.log(r))
    return out


def alpha_c(q, p, r=1 / 3):
    """α(q) = −τ′(q) = −Σ p^q ln p / (Σ p^q · ln(1/r))；f(q) = qα + τ（式 17.6）-> (α, f)。"""
    q = np.asarray(q, float)
    p = np.asarray(p, float)
    w = p[:, None] ** q.ravel()[None, :]
    a = (-(w * np.log(p)[:, None]).sum(0) / w.sum(0) / math.log(1 / r)).reshape(q.shape)
    return a, q * a + tau_c(q, p, r)


def legendre(alphas, qs, taus):
    """數值 Legendre：f(α) = min_q (τ(q) + αq)（p. 450；第二法）。"""
    alphas = np.asarray(alphas, float)
    return np.min(np.asarray(taus, float)[None, :] + alphas[:, None] * np.asarray(qs, float)[None, :], axis=1)


def cascade_1d(k, p):
    """多重碎形 Cantor：第 k 階 len(p)^k 段的重量（由左到右；圖 17.14 的排法 p1 在左）。"""
    m = np.array([1.0])
    p = np.asarray(p, float)
    for _ in range(k):
        m = np.kron(m, p)
    return m


def partition(k, p, q):
    """直接加：Z_q(3^{-k}) = Σ μ_i^q（式 17.2）；第二法對照 (p1^q + p2^q)^k。"""
    m = cascade_1d(k, p)
    return float(np.sum(m ** q))


def binom_spectrum(k, groups, r=1 / 3):
    """書上 (α_s, f_s)（例 17.4、解答 17.8、17.9）：groups = ((p1, m1), (p2, m2))（權重, 每階幾段）。
    第 k 階有 C(k,s) m1^s m2^{k−s} 段重量 p1^s p2^{k−s}：α_s = ln(p1^s p2^{k−s})/ln r^k、f_s = −ln N_s/ln r^k -> (α (k+1,), f (k+1,))，s = 0…k。"""
    (p1, m1), (p2, m2) = groups
    s = np.arange(k + 1, dtype=float)
    lnC = np.array([math.lgamma(k + 1) - math.lgamma(j + 1) - math.lgamma(k - j + 1) for j in range(k + 1)])
    L = k * math.log(r)
    a = (s * math.log(p1) + (k - s) * math.log(p2)) / L
    f = -(lnC + s * math.log(m1) + (k - s) * math.log(m2)) / L
    return a, f


def spec_ends(groups, r=1 / 3):
    """α_min、α_max 與端點的 f（非書上：端點的 f 是「重量最大（最小）的那幾段」自己的維數 ln m/ln(1/r)，不一定是 0）
    -> dict(amin, amax, f_amin, f_amax)。groups = ((p, m), …)。"""
    a = [(-math.log(p) / math.log(1 / r), m) for p, m in groups]
    lo, hi = min(a), max(a)
    return dict(amin=lo[0], amax=hi[0], f_amin=math.log(lo[1]) / math.log(1 / r), f_amax=math.log(hi[1]) / math.log(1 / r))


def multinom_count(k, n):
    """第 k 階裡 n = (n1, n2, n3, n4)（n1+…+n4 = k）那一型的段數 k!/(n1! n2! n3! n4!)（解答 17.10 寫 4!，應為 k!）。"""
    return math.factorial(k) // math.prod(math.factorial(v) for v in n)


def cascade_2d(level, p4):
    """圖 17.17 的影像：2^level × 2^level 的測度（第 0 列在上；p4 = (左上, 右上, 左下, 右下)）。"""
    P = np.array([[p4[0], p4[1]], [p4[2], p4[3]]], float)
    M = np.array([[1.0]])
    for _ in range(level):
        M = np.kron(M, P)
    return M


def coarse(M, j):
    """把 2^L × 2^L 的測度併成 2^j × 2^j 的格子（盒子的測度）。"""
    n = M.shape[0] // 2 ** j
    return M.reshape(2 ** j, n, 2 ** j, n).sum(axis=(1, 3))


def chhabra(M, qs, levels):
    """式 (17.7)、(17.8)（Chhabra 等人的直接法）：在每個 levels（盒子邊長 2^{-j}）算 Σ μ_i(q) ln μ_i(q) 與 Σ μ_i(q) ln p_i，對 ln l 取斜率 -> (α (len(qs),), f)。"""
    qs = np.asarray(qs, float)
    A, Fv = [], []
    for j in levels:
        p = coarse(M, j).ravel()
        p = p[p > 0]
        lp = np.log(p)
        w = np.exp(qs[:, None] * lp[None, :] - (qs[:, None] * lp[None, :]).max(1, keepdims=True))
        mu = w / w.sum(1, keepdims=True)
        A.append((mu * lp[None, :]).sum(1))
        Fv.append((mu * np.log(np.where(mu > 0, mu, 1))).sum(1))
    x = np.array([-j * LN2 for j in levels])
    A, Fv = np.array(A), np.array(Fv)
    sa = np.polyfit(x, A, 1)[0]
    sf = np.polyfit(x, Fv, 1)[0]
    return sa, sf


def prog17d(p1=1 / 9, p2=8 / 9, k=500):
    """Program 17d 照原樣（scipy.misc.comb 在新版 SciPy 已移除，改 scipy.special.comb，同一個函數）-> dict(q, tau, q1, Dq1, q2, Dq2, alpha, f)。
    注意 s = np.arange(500) 只到 499：少了 s = k 那一點（α = 2、f = 0）。"""
    from scipy.special import comb
    x = np.linspace(-20, 20, 1000)
    y = np.log(p1 ** x + p2 ** x) / np.log(3)
    x1 = np.linspace(-20, 0.99, 100)
    x2 = np.linspace(0.99, 20, 100)
    Dq1 = np.log(p1 ** x1 + p2 ** x1) / (np.log(3) * (1 - x1))
    Dq2 = np.log(p1 ** x2 + p2 ** x2) / (np.log(3) * (1 - x2))
    s = np.arange(500)
    a = (s * np.log(p1) + (k - s) * np.log(p2)) / (k * np.log(1 / 3))
    f = -(np.log(comb(k, s))) / (k * np.log(1 / 3))
    return dict(q=x, tau=y, q1=x1, Dq1=Dq1, q2=x2, Dq2=Dq2, alpha=a, f=f)


def _in_cantor_digits(x):
    """第二法：三進位展開沒有 1；或是有限小數、最後一位是 1、前面只有 0、2（…1 改寫成 …0222…）。"""
    pre, per = ternary_period(x)
    if per == [0]:
        d = pre[:]
        while d and d[-1] == 0:
            d.pop()
        if d and d[-1] == 1:
            d = d[:-1]
        return 1 not in d
    if per == [2] and pre and pre[-1] == 1 and 1 not in pre[:-1]:     # …1222… = …2000…（不會發生在 ternary_period 的輸出，保險）
        return True
    return 1 not in pre and 1 not in per


def _in_stages(x, k, keep="cantor"):
    """第三法：x 在第 1…k 階的某個區間裡（Fraction，精確）。"""
    x = Fraction(x)
    return any(a <= x <= b for a, b in cantor_intervals(k, keep))


def split_runs(P, nmax=2000):
    """長點列切成每段 ≤ nmax 點（相鄰兩段共用端點），給 DD.poly_lines。"""
    P = np.asarray(P)
    out, i = [], 0
    while i < len(P) - 1:
        out.append(P[i:i + nmax])
        i += nmax - 1
    return out


def c2xy(z):
    """complex -> (n, 2)。"""
    z = np.asarray(z, complex)
    return np.column_stack([z.real, z.imag])


def tri_dist(z, V=SIER_V):
    """點 z 到實心三角形 V 的距離（在裡面是 0）。"""
    a, b, c = V
    def inside(p):
        s = [((q - p0).conjugate() * (p - p0)).imag for p0, q in ((a, b), (b, c), (c, a))]
        return all(v <= 1e-15 for v in s) or all(v >= -1e-15 for v in s)
    if inside(z):
        return 0.0
    best = float("inf")
    for p0, q in ((a, b), (b, c), (c, a)):
        t = max(0.0, min(1.0, ((z - p0) * (q - p0).conjugate()).real / abs(q - p0) ** 2))
        best = min(best, abs(z - (p0 + t * (q - p0))))
    return best


def pascal_cells(rows):
    """Pascal 三角形前 rows 列的奇數位置 -> (m, 2)：第 n 列第 k 個放在 (k − n/2, −n)（畫面上一格一個小方塊）。"""
    out = []
    for n in range(rows):
        for k in range(n + 1):
            if (k & n) == k:                       # Lucas：C(n,k) 是奇數 ⇔ k 的二進位是 n 的子集（非書上）
                out.append((k - n / 2, -n))
    return np.array(out, float)


def local_slopes(inv, N):
    """相鄰兩個格子大小之間的斜率 ln(N_{j+1}/N_j)/ln(inv_{j+1}/inv_j)。"""
    return [math.log(N[i + 1] / N[i]) / math.log(inv[i + 1] / inv[i]) for i in range(len(N) - 1)]


# ---------------------------------------------------------------- 畫面數字（card17）
def _f2(v):
    return float(v)


def _c17_cantor():
    K = range(6)
    st = [[(float(a), float(b)) for a, b in cantor_intervals(k)] for k in K]
    d47, rows = ternary_book(Fraction(4, 7), 6)
    rem = [r - d * 7 for r, d in zip(rows, d47)]
    near = [Fraction(3, 4) - Fraction(2, 3 ** n) for n in (3, 5, 7, 9)]
    P, _, _ = sfr_attractor(5.0, 0.15, 5000, 1000)
    return dict(stages=st, count=[2 ** k for k in K], length=[Fraction(2, 3) ** k for k in K], length10=float(Fraction(2, 3) ** 10),
                removed=[Fraction(2 ** (k - 1), 3 ** k) for k in range(1, 6)], removed5=1 - Fraction(2, 3) ** 5,
                tern47=dict(digits=d47, rows=rows, rem=rem), tern34=ternary_period(Fraction(3, 4)), tern14=ternary_period(Fraction(1, 4)),
                member={s: in_cantor(Fraction(s)) for s in ("4/7", "3/4", "1/4", "1/3", "1/2")},
                cfn={"3/4": cantor_fn(Fraction(3, 4)), "1/4": cantor_fn(Fraction(1, 4))},
                near=near, near_in=[in_cantor(v) for v in near], near_gap=[float(Fraction(3, 4) - v) for v in near],
                ex1a=[[(float(a), float(b)) for a, b in cantor_intervals(k, "ex1a")] for k in range(4)], ex1a_len=[Fraction(3, 5) ** k for k in range(4)],
                ex1a_sol=1 - Fraction(2, 5) - 2 * Fraction(3, 25) - 2 * Fraction(9, 125),
                ex6=dict(S1=ex6_sets(1), S2=ex6_sets(2), n3=len(ex6_sets(3)), graph=np.array([[0.0, 1.0], [0.5, -1.0], [1.0, 1.0]])),
                hook=dict(P=P, det=0.15 ** 2, A=5.0, B=0.15))


def _c17_koch():
    cur = {k: c2xy(motif_curve(k)) for k in range(6)}
    sq = {k: c2xy(island(k, "square", 4)) for k in range(4)}
    sqi = {k: c2xy(island(k, "square", 4, True)) for k in range(4)}
    sn = {k: c2xy(island(k, "koch", 3)) for k in range(5)}
    sni = {k: c2xy(island(k, "koch", 3, True)) for k in range(5)}
    lv = {k: c2xy(motif_curve(k, "levy")) for k in range(11)}
    x, y = prog17a(6)
    r3 = math.sqrt(3) / 4
    return dict(curve=cur, length=[Fraction(4, 3) ** k for k in range(6)], length20=float(Fraction(4, 3) ** 20), height=math.sqrt(3) / 6,
                prog_err=float(np.max(np.abs(x + 1j * y - motif_curve(6)))),
                square=sq, square_in=sqi, sq_area=[koch_square_area(k) for k in range(6)], sq_area_in=[Fraction(5, 9) ** k for k in range(6)],
                sq_perim=[4 * Fraction(5, 3) ** k for k in range(6)], sq_perim10=float(4 * Fraction(5, 3) ** 10),
                snow=sn, snow_in=sni, snow_area=[r3 * float(snow_area(k)) for k in range(6)], snow_inf=2 * math.sqrt(3) / 5,
                snow_in_area=[r3 * float(2 - snow_area(k)) for k in range(6)], snow_in_inf=math.sqrt(3) / 10, snow_perim=[3 * Fraction(4, 3) ** k for k in range(6)],
                levy=lv, levy_len=[math.sqrt(2) ** k for k in range(11)],
                bbox={name: (tuple(np.min(np.vstack(list(d.values())), 0)), tuple(np.max(np.vstack(list(d.values())), 0))) for name, d in (("square", sq), ("square_in", sqi), ("snow", sn), ("levy", lv))})


def _c17_chaos():
    z0 = complex(0.6, 2.6)
    W = chaos_game(29, seed=3, z0=(z0.real, z0.imag))
    wz = W[:, 0] + 1j * W[:, 1]
    C = chaos_game(50000, seed=17)
    pick = np.array([np.argmin([abs(2 * complex(*C[i + 1]) - complex(*C[i]) - v) for v in SIER_V]) for i in range(3000)])
    fern = ifs_points(FERN_BOOK, FERN_P, 60000, 17, skip=20)
    _, pix = prog17c(60000, 17)
    R = pascal(16)
    return dict(walk=wz, walk_d=[tri_dist(v) for v in wz[:8]], d0=tri_dist(z0), cloud=C, share=[float((pick == j).mean()) for j in range(3)],
                in20=float(sier_depth(C[40:], 20).mean()), tri={k: sier_triangles(k) for k in range(6)}, tri_area=[Fraction(3, 4) ** k for k in range(6)],
                pascal=R[:8], odd16=sum(v % 2 for r in R for v in r), odd32=sum(v % 2 for r in pascal(32) for v in r), cells16=pascal_cells(16), cells32=pascal_cells(32),
                xs=dict(x0=R[13][5], x1=R[13][6], x2=R[14][4], x3=R[14][5], x4=R[14][6], x5=R[14][7], x6=R[15][4], x7=R[15][5], x8=R[15][6], x9=R[15][7]),
                fern=fern, norms=ifs_norms(FERN_BOOK), probs=FERN_P, pix=pix, fern_bbox=(fern.min(0), fern.max(0)),
                carpet={k: [(float(a), float(b), float(s)) for a, b, s in carpet_squares(k)] for k in range(4)}, carpet_area=[Fraction(8, 9) ** k for k in range(4)])


DIM_ROWS = (("line", 2, Fraction(1, 2)), ("square2", 4, Fraction(1, 2)), ("cube", 8, Fraction(1, 2)), ("cantor", 2, Fraction(1, 3)), ("koch", 4, Fraction(1, 3)),
            ("ksquare", 5, Fraction(1, 3)), ("sier", 3, Fraction(1, 2)), ("ex1a", 3, Fraction(1, 5)), ("levy", 2, 2 ** -0.5), ("carpet", 8, Fraction(1, 3)), ("ex6", 2, Fraction(1, 4)))


def _c17_dim():
    D = {name: sim_dim(N, float(l)) for name, N, l in DIM_ROWS}
    Mo = {name: moran_dim([float(l)] * N) for name, N, l in DIM_ROWS}
    iv = cantor_intervals(12)
    nb = [len({math.floor(a * 3 ** j) for a, _ in iv}) for j in range(1, 11)]
    return dict(D=D, moran=Mo, rows=DIM_ROWS, cantor_boxes=nb, golden=moran_dim([0.5, 0.25]), book=dict(cantor=0.6309, koch=1.2619, ksquare=1.4650, sier=1.5850, ex1a=0.6826, levy=2.0, carpet=1.8928, ex6=0.5))


def _c17_box():
    z6 = motif_curve(6)
    P = densify(z6, 3 ** -8)
    inv = TABLE171["inv"]
    N = box_counts(P, inv, (0.0, 0.0), 1.0)
    inv3 = [3 ** j for j in range(1, 6)]
    N3 = box_counts(densify(motif_curve(8), 3 ** -9), inv3, (-1e-9, -1e-9), 1.0)
    H = henon17(5000, 100)
    NH = box_counts(H, TABLE172["inv"], (-2.0, -2.0), 4.0)
    H6 = henon17(10 ** 6, 100)
    inv2 = [2 ** j for j in range(3, 11)]
    NH6 = box_counts(H6, inv2, (-1.7, -1.7), 3.4)
    hq = henon_qr(1.2, 0.4, 0.1, 0.0, 2000000, 1000)
    S6, h1, h2 = sfr_attractor(5.0, 0.15, 10 ** 6, 1000)
    lo = S6.min(0)
    wS = float((S6.max(0) - lo).max()) * 1.0001
    NS = box_counts(S6, inv2, lo - 1e-9, wS)
    _, g1, g2 = sfr_attractor(10.0, 0.15, 10 ** 6, 1000)
    F6 = ifs_points(FERN_BOOK, FERN_P, 2 * 10 ** 6, 17, skip=100)
    flo = F6.min(0)
    wF = float((F6.max(0) - flo).max()) * 1.0001
    NF = box_counts(F6, inv2, flo - 1e-9, wF)
    NF60 = box_counts(F6[:60000], inv2, flo - 1e-9, wF)
    book_fit = (loglog_fit(np.exp(TABLE171["x"]), np.exp(TABLE171["y"])), loglog_fit(np.exp(TABLE172["x"]), np.exp(TABLE172["y"])))
    return dict(koch6=split_runs(c2xy(z6)), inv=inv, N=N, fit=loglog_fit(inv, N), cells={m: box_cells(P, 1 / m) for m in (12, 24, 44)},
                inv3=inv3, N3=N3, fit3=loglog_fit(inv3, N3), true_koch=math.log(4) / LN3,
                book171=TABLE171, book172=TABLE172, book_fit=book_fit, exact_fit=(loglog_fit(TABLE171["inv"], TABLE171["N"]), loglog_fit(TABLE172["inv"], TABLE172["N"])),
                ln109=math.log(109),
                henon=H, NH=NH, fitH=loglog_fit(TABLE172["inv"], NH), henon_cells=box_cells(H, 4.0 / 12, (-2.0, -2.0)),
                inv2=inv2, NH6=NH6, slopesH6=local_slopes(inv2, NH6), fitH6=loglog_fit(inv2[2:], NH6[2:]), lyapH=hq, kyH=ky_dim(*hq), detH=-0.4,
                sfr=S6[:5000], NS=NS, slopesS=local_slopes(inv2, NS), fitS=loglog_fit(inv2[2:], NS[2:]), lyapS=(h1, h2), kyS=ky_dim(h1, h2), lyapS10=(g1, g2), kyS10=ky_dim(g1, g2), detS=0.15 ** 2,
                NF=NF, slopesF=local_slopes(inv2, NF), fitF=loglog_fit(inv2[1:6], NF[1:6]), NF60=NF60, slopesF60=local_slopes(inv2, NF60))


def _c17_tau():
    p = EX4["i"]
    wts = [dict(iv=[(float(a), float(b)) for a, b in cantor_intervals(k)], w=cascade_1d(k, p)) for k in range(4)]
    q = np.linspace(-20, 20, 401)
    out = dict(weights=wts, q=q)
    for key, pp in EX4.items():
        tq = tau_c(q, pp)
        Dq = Dq_c(q, pp)
        vals = dict(t_m20=float(tau_c(np.array([-20.0]), pp)[0]), t20=float(tau_c(np.array([20.0]), pp)[0]), t2=float(tau_c(np.array([2.0]), pp)[0]),
                    D_m20=float(Dq_c(-20.0, pp)[0]), D0=float(Dq_c(0.0, pp)[0]), D1=float(Dq_c(1.0, pp)[0]), D2=float(Dq_c(2.0, pp)[0]), D20=float(Dq_c(20.0, pp)[0]),
                    D1_book=-float(Dq_c(1.0, pp)[0]))
        ks = np.arange(4, 13)
        slope = {qq: float(np.polyfit(ks * LN3, [math.log(partition(k, pp, qq)) for k in ks], 1)[0]) for qq in (-2.0, 3.0)}
        out[key] = dict(p=pp, tau=np.column_stack([q, tq]), Dq=np.column_stack([q, Dq]), vals=vals, slope=slope)
    out["Z2"] = [(partition(k, p, 2.0), (p[0] ** 2 + p[1] ** 2) ** k) for k in range(1, 4)]
    return out


def _c17_falpha():
    out = {}
    qs = np.linspace(-60, 60, 601)
    for key, pp in EX4.items():
        a, f = alpha_c(qs, pp)
        aa, ff = binom_spectrum(500, ((pp[0], 1), (pp[1], 1)))
        e = spec_ends(((pp[0], 1), (pp[1], 1)))
        a0 = float(alpha_c(np.array([0.0]), pp)[0][0])
        out[key] = dict(leg=np.column_stack([a, f]), param=np.column_stack([aa, ff]), alpha0=a0, D0=math.log(2) / LN3, D1=float(Dq_c(1.0, pp)[0]), ends=e, fmax500=float(ff.max()))
    out["ex7"] = {k: spec_ends(((v[0], 1), (v[1], 1))) for k, v in EX7.items()}
    for name, g in (("ex8", EX8), ("ex9", EX9)):
        p = [g[0][0]] * g[0][1] + [g[1][0]] * g[1][1]
        a, f = alpha_c(qs, p)
        aa, ff = binom_spectrum(500, g)
        out[name] = dict(p=p, leg=np.column_stack([a, f]), param=np.column_stack([aa, ff]), ends=spec_ends(g), D0=math.log(len(p)) / LN3)
    from itertools import product
    out["ex10"] = dict(k=3, right=sum(multinom_count(3, n) for n in product(range(4), repeat=4) if sum(n) == 3),
                       book=sum(math.factorial(4) // math.prod(math.factorial(v) for v in n) for n in product(range(4), repeat=4) if sum(n) == 3), total=4 ** 3)
    q10 = np.linspace(-10, 10, 41)
    fig = {}
    for key, p4 in FIG1717.items():
        Mm = cascade_2d(9, p4)
        sa, sf = chhabra(Mm, q10, range(2, 9))
        a, f = alpha_c(np.linspace(-80, 80, 801), p4, 0.5)
        e = spec_ends(tuple((v, 1) for v in p4), 0.5)
        fig[key] = dict(p4=p4, img=cascade_2d(8, p4), theory=np.column_stack([a, f]), num=np.column_stack([sa, sf]), ends=e,
                        alpha0=float(alpha_c(np.array([0.0]), p4, 0.5)[0][0]), width=e["amax"] - e["amin"])
    out["fig17"] = fig
    D = prog17d()
    out["prog17d"] = dict(amax=float(D["alpha"].max()), amin=float(D["alpha"].min()), fmax=float(D["f"].max()), n=len(D["alpha"]))
    return out


_CARD17 = dict(cantor=_c17_cantor, koch=_c17_koch, chaos=_c17_chaos, dim=_c17_dim, box=_c17_box, tau=_c17_tau, falpha=_c17_falpha)
_C17 = {}


def card17(part):
    """第 17 章的畫面數字（算一次就記住）。part：cantor、koch、chaos、dim、box、tau、falpha。"""
    if part not in _C17:
        _C17[part] = _CARD17[part]()
    return _C17[part]


def check17():
    """第 17 章：每個數字、書上錯誤都重算，第二法寫在各段（ref\\md\\ch17_formulas.md §5）。"""
    F_ = Fraction
    r4 = lambda v: round(float(v), 4)
    # ---------- Cantor 集（pp. 434–435）
    V = card17("cantor")
    assert V["count"] == [1, 2, 4, 8, 16, 32] and all(len(s) == 2 ** k for k, s in enumerate(V["stages"]))
    for k in range(8):
        assert sum(b - a for a, b in cantor_intervals(k)) == F_(2, 3) ** k == 1 - sum(F_(2 ** (j - 1), 3 ** j) for j in range(1, k + 1))
    assert V["removed5"] == F_(211, 243) and round(V["length10"], 4) == 0.0173
    assert V["tern47"] == dict(digits=[1, 2, 0, 1, 0, 2], rows=[12, 15, 3, 9, 6, 18], rem=[5, 1, 3, 2, 6, 4])            # p. 435 的表
    assert ternary_period(F_(4, 7)) == ([], [1, 2, 0, 1, 0, 2]) and V["tern34"] == ([], [2, 0]) and V["tern14"] == ([], [0, 2])
    assert sum(F_(2, 3 ** (2 * i + 1)) for i in range(40)) - F_(3, 4) < F_(1, 10 ** 30)                                    # 0.2020…₃ = 3/4
    assert V["member"] == {"4/7": False, "3/4": True, "1/4": True, "1/3": True, "1/2": False}
    rng = np.random.default_rng(17)
    for _ in range(300):                                                                                                   # 三種判法一致
        d = int(rng.integers(1, 400))
        x = F_(int(rng.integers(0, d + 1)), d)
        assert in_cantor(x) == _in_cantor_digits(x) and (not in_cantor(x) or all(_in_stages(x, k) for k in (1, 3, 6, 10))), x   # 在集合裡 ⇒ 每一階都在
    assert V["cfn"] == {"3/4": F_(2, 3), "1/4": F_(1, 3)} and cantor_fn(F_(182, 243)) == F_(21, 32)
    assert all(V["near_in"]) and V["near_gap"][-1] < 2e-4                                                                  # 書上「離散的點」：3/4 旁邊要多近有多近都有點（非書上）
    assert V["ex1a_sol"] == V["ex1a_len"][3] == F_(27, 125)
    for k in range(1, 9):                                                                                                  # 解答 17.1(a) 的和 = (3/5)^k
        assert 1 - sum(2 * F_(3 ** (j - 1), 5 ** j) for j in range(1, k + 1)) == F_(3, 5) ** k == sum(b - a for a, b in cantor_intervals(k, "ex1a"))
    S1, S2 = V["ex6"]["S1"], V["ex6"]["S2"]
    assert S1 == [(F_(0), F_(1, 4)), (F_(3, 4), F_(1))] and S2 == [(F_(0), F_(1, 16)), (F_(3, 16), F_(1, 4)), (F_(3, 4), F_(13, 16)), (F_(15, 16), F_(1))]
    for n in (1, 2, 3):                                                                                                    # 第二法：直接迭代
        Sn = ex6_sets(n)
        for _ in range(200):
            d = int(rng.integers(1, 300))
            x = F_(int(rng.integers(0, d + 1)), d)
            y, ok = x, True
            for _ in range(n):
                y = ex6_f(y)
                ok &= 0 <= y <= 1
            assert ok == any(a <= x <= b for a, b in Sn), (n, x)
    assert V["ex6"]["n3"] == 8 and V["hook"]["P"].shape == (5000, 2)
    # ---------- Koch 曲線、Koch 方形、雪花、Lévy（pp. 436–438、464）
    V = card17("koch")
    assert V["prog_err"] < 1e-12 and abs(motif_curve(6)[-1] - 1) < 1e-12 and abs(V["height"] - float(np.max(motif_curve(5).imag))) < 1e-12   # Program 17a vs 遞迴
    for k in range(6):
        z = motif_curve(k)
        assert len(z) == 4 ** k + 1 and abs(float(np.sum(np.abs(np.diff(z)))) - (4 / 3) ** k) < 1e-9
    assert round(V["length20"], 1) == 315.3 and V["length"][5] == F_(1024, 243)
    for k in range(5):
        assert koch_square_area(k) == 2 - F_(5, 9) ** k and abs(shoelace(island(k, "square", 4)) - float(koch_square_area(k))) < 1e-9
        assert abs(shoelace(island(k, "square", 4, True)) - float(F_(5, 9) ** k)) < 1e-9
        assert abs(float(np.sum(np.abs(np.diff(np.append(island(k, "square", 4), 0j))))) - float(4 * F_(5, 3) ** k)) < 1e-9
        assert snow_area(k) == F_(8, 5) - F_(3, 5) * F_(4, 9) ** k and abs(shoelace(island(k, "koch", 3)) / (math.sqrt(3) / 4) - float(snow_area(k))) < 1e-9
        assert abs(shoelace(island(k, "koch", 3, True)) / (math.sqrt(3) / 4) - float(2 - snow_area(k))) < 1e-9
    assert F_(4, 9) + F_(4 * 5, 81) / (1 - F_(5, 9)) == 1                                                                   # p. 438 的級數：A∞ = 2
    for k in range(6):                                                                                                     # 非書上：Koch 方形都在菱形 |x−½|+|y−½| ≤ 1（面積 2）裡，所以面積 → 2 就是填滿菱形
        z = island(k, "square", 4)
        assert float(np.max(np.abs(z.real - 0.5) + np.abs(z.imag - 0.5))) <= 1 + 1e-12
    for k in (2, 3):                                                                                                       # 繞數只有 0、1：沒有重疊，鞋帶面積就是真面積（第二法：數格子）
        X, Y, h = lattice_cells(k)
        for inward, A in ((False, koch_square_area(k)), (True, F_(5, 9) ** k)):
            W = winding(island(k, "square", 4, inward), X, Y)
            assert set(np.unique(W)) <= {0, 1} and abs(int(W.sum()) * h * h - float(A)) < 1e-9
    g = np.linspace(-0.37, 1.37, 121) + 1e-7
    X, Y = np.meshgrid(g, g - 0.33)
    for inward in (False, True):
        assert set(np.unique(winding(island(3, "koch", 3, inward), X, Y))) <= {0, 1}
    assert round(V["snow_inf"], 4) == 0.6928 and round(V["snow_in_inf"], 4) == 0.1732                                    # 習題 17.1(c)：2√3/5
    assert abs(motif_curve(12, "levy")[-1] - 1) < 1e-9 and abs(float(np.abs(np.diff(motif_curve(12, "levy"))).max()) - 2 ** -6) < 1e-12 and round(V["levy_len"][10], 6) == 32
    # ---------- 混沌遊戲、IFS、Pascal、地毯（pp. 439–441、461–465）
    V = card17("chaos")
    x, y = prog17b(50000, 17)
    P = np.column_stack([x, y])
    assert sier_depth(P[40:], 20).all() and V["in20"] == 1.0                                                                # 第 40 點以後都在第 20 階的三角形裡
    assert all(abs(s - 1 / 3) < 0.03 for s in V["share"])
    for n in range(1, 8):
        assert V["walk_d"][n] <= V["walk_d"][0] / 2 ** n + 1e-12                                                            # 距離每步至少減半（非書上）
    T4 = sier_triangles(4)
    U = rng.random((3000, 2)) * [4, 2 * math.sqrt(3)]
    def in_tri(p, t):
        z = complex(*p)
        s = [((t[(i + 1) % 3] - t[i]).conjugate() * (z - t[i])).imag for i in range(3)]
        return all(v <= 1e-12 for v in s) or all(v >= -1e-12 for v in s)
    inside = np.array([any(in_tri(p, t) for t in T4) for p in U[:600]])
    assert (inside == sier_depth(U[:600], 4)).all()                                                                        # 重心座標法 vs 三角形清單（第二法）
    for k in range(6):
        assert abs(sum(abs(shoelace(t)) for t in sier_triangles(k)) / (4 * math.sqrt(3)) - float(F_(3, 4) ** k)) < 1e-12
    slopes = local_slopes([2 ** j for j in range(3, 9)], box_counts(V["cloud"][20:], [2 ** j for j in range(3, 9)], (0, 0), 4.0))
    assert all(1.5 < s < 1.7 for s in slopes), slopes                                                                    # 數值佐證：ln3/ln2 = 1.585
    assert V["odd16"] == 81 == 3 ** 4 and V["odd32"] == 243 and len(V["cells32"]) == 243
    assert all((math.comb(n, k) % 2 == 1) == ((k & n) == k) for n in range(64) for k in range(n + 1))                      # Lucas 定理（第二法）
    assert V["xs"] == dict(x0=1287, x1=1716, x2=1001, x3=2002, x4=3003, x5=3432, x6=1365, x7=3003, x8=5005, x9=6435)       # 習題 17.2 的表
    assert all(pascal(16)[n] == [math.comb(n, k) for k in range(n + 1)] for n in range(16))
    assert all(s1 < 1 for s1, _, _ in V["norms"]) and abs(sum(V["probs"]) - 1) < 1e-12 and V["pix"] == (87, 247, 2, 295)    # Program 17c：都是壓縮；格子索引不出界
    assert [round(s1, 3) for s1, _, _ in V["norms"]] == [0.2, 0.856, 0.341, 0.379]
    assert FERN_BOOK[0][0][1][1] == 0.2 and FERN_STD[0][0][1][1] == 0.16 and FERN_BOOK[1][0][0][1] == 0.05 and FERN_STD[1][0][0][1] == 0.04
    for k in range(4):
        sq = carpet_squares(k)
        assert len(sq) == 8 ** k and sum(s * s for _, _, s in sq) == F_(8, 9) ** k
    # ---------- 維數（pp. 441–443、638）
    V = card17("dim")
    for name, N, l in DIM_ROWS:
        assert abs(V["D"][name] - V["moran"][name]) < 1e-9, name                                                           # 定義 17.3 vs Moran 方程（第二法）
    assert {k: round(V["D"][k], 4) for k in V["book"]} == V["book"]                                                        # 例 17.1、解答 17.1、17.4、17.6
    assert V["cantor_boxes"] == [2 ** j for j in range(1, 11)]                                                              # 格子 3^{-j}：恰好 2^j 格
    assert [round(V["D"][k], 6) for k in ("line", "square2", "cube")] == [1, 2, 3]
    assert abs(V["golden"] - math.log(PHI) / LN2) < 1e-9 and round(V["golden"], 4) == 0.6942                             # 非書上：一段 1/2、一段 1/4：2^{-D} + 4^{-D} = 1，D = ln φ/ln 2
    # ---------- 盒計數（pp. 443–447）
    V = card17("box")
    assert [round(math.log(v), 4) for v in TABLE171["inv"]] == list(TABLE171["x"]) and [round(math.log(v), 4) for v in TABLE171["N"]] == list(TABLE171["y"])
    assert [round(math.log(v), 4) for v in TABLE172["inv"]] == list(TABLE172["x"])
    assert [round(math.log(v), 4) for v in TABLE172["N"]] == [3.8501, 4.0604, 4.3307, 4.5326, 4.6913, 4.8752] and round(V["ln109"], 4) == 4.6913   # 表 17.2：ln 109 書上 4.6914
    (s1, c1, r1), (s2, c2, r2) = V["book_fit"]
    assert (round(s1, 4), round(c1, 4), round(r1, 4)) == TABLE171["fit"] and (round(s2, 4), round(c2, 4), round(r2, 4)) == TABLE172["fit"]
    assert list(V["N"]) == [22, 32, 40, 58, 108, 130] and round(V["fit"][0], 3) == 1.346 and list(V["N3"]) == [4, 16, 68, 294, 1230]
    assert round(V["fit3"][0], 3) == 1.308 and len(V["cells"][12]) == 22
    X = henon_orbit(1.2, 0.4, 0.1, 0.05, 30, 0)                                                                           # 例 17.3 的映射 = 第 14 章 Hénon 換座標（非書上）
    Hc = henon17(30, 0, 1.2 * 0.1, 1.2 * 0.05 / 0.4)
    assert np.max(np.abs(Hc[:20] - np.column_stack([1.2 * X[1:21, 0], 1.2 * X[1:21, 1] / 0.4]))) < 1e-9
    assert list(V["NH"]) == [47, 64, 89, 108, 122, 146] and round(V["fitH"][0], 3) == 1.157 and len(V["henon_cells"]) == 47
    assert all(1.15 < s < 1.4 for s in V["slopesH6"]) and round(V["kyH"], 2) == 1.27 and abs(sum(V["lyapH"]) - math.log(0.4)) < 1e-6
    assert all(1.0 < s < 1.6 for s in V["slopesS"]) and round(V["kyS"], 2) == 1.26 and round(V["kyS10"], 2) == 1.42 and 1.1 < V["fitS"][0] < 1.4   # 數值佐證：範圍不同斜率不同
    assert abs(sum(V["lyapS"]) - 2 * math.log(0.15)) < 1e-9 and abs(sum(V["lyapS10"]) - 2 * math.log(0.15)) < 1e-9          # h1 + h2 = ln det = 2 ln B
    try:                                                                                                                   # 第二法：第 16 章 ds_apps 的 Lyapunov（Python 迴圈）
        try:
            from . import ds_apps as _DA
        except ImportError:
            import ds_apps as _DA  # type: ignore
        a1, a2 = _DA.lyap(5.0, 0.15, 60000, 1000)
        _, b1, b2 = sfr_attractor(5.0, 0.15, 60000, 1000)
        assert abs(a1 - b1) < 0.03 and abs(a2 - b2) < 0.03, (a1, b1)
    except ImportError:
        pass
    assert all(1.6 < s < 1.9 for s in V["slopesF"][:6]) and round(V["fitF"][0], 2) == 1.83 and V["slopesF60"][-1] < 1.0   # 習題 17.5：數值佐證；6 萬點在細格子就不夠
    # ---------- 多重碎形：τ(q)、D_q（pp. 448–457）
    V = card17("tau")
    p = EX4["i"]
    assert [round(float(w), 6) for w in V["weights"][2]["w"]] == [round(v, 6) for v in (1 / 9, 2 / 9, 2 / 9, 4 / 9)]            # 圖 17.14
    for k in range(1, 9):
        for qq in (-3.0, -0.5, 0.0, 0.7, 2.0, 5.0):
            for pp in EX4.values():
                assert abs(partition(k, pp, qq) / (pp[0] ** qq + pp[1] ** qq) ** k - 1) < 1e-10                             # 二項式定理（例 17.4）
    for key, pp in EX4.items():
        W = V[key]
        for qq, s in W["slope"].items():
            t = float(tau_c(np.array([qq]), pp)[0])
            assert abs(s - t) < 1e-9 and abs(tau_eq(qq, pp, (1 / 3, 1 / 3)) - t) < 1e-9                                      # ln Z 的斜率 vs 閉式 vs 式 (17.3) 二分法
        tq = W["tau"][:, 1]
        assert (np.diff(tq) < 0).all() and (np.diff(tq, 2) > -1e-12).all()                                                  # 遞減、凸
        assert abs(float(tau_c(np.array([0.0]), pp)[0]) - math.log(2) / LN3) < 1e-12 and abs(float(tau_c(np.array([1.0]), pp)[0])) < 1e-12
        assert W["vals"]["t2"] < 0 and W["vals"]["D1_book"] < 0                                                             # 書上：τ「正數」、D1 的號（p. 449）
        d1 = float(Dq_c(1 + 1e-6, pp)[0])
        assert abs(d1 - W["vals"]["D1"]) < 1e-5                                                                            # D1 = lim_{q→1} D_q（L'Hôpital）
    vi, vii = V["i"]["vals"], V["ii"]["vals"]
    assert [r4(vi[k]) for k in ("D_m20", "D0", "D1", "D2", "D20", "t_m20", "t20", "t2")] == [0.9524, 0.6309, 0.5794, 0.535, 0.3885, 20.0, -7.3814, -0.535]
    assert [r4(vii[k]) for k in ("D_m20", "D0", "D1", "D2", "D20", "t_m20", "t20", "t2")] == [1.9048, 0.6309, 0.3175, 0.2003, 0.1129, 40.0, -2.1442, -0.2003]
    # ---------- f(α)（pp. 450–451、455–460、466–467、638–639）
    V = card17("falpha")
    qs = np.linspace(-80, 80, 16001)
    for key, pp in EX4.items():
        W = V[key]
        fl = legendre(W["param"][:, 0], qs, tau_c(qs, pp))
        assert np.max(np.abs(W["param"][:, 1] - fl)) < 0.007                                                               # k = 500 的參數曲線 vs 數值 Legendre
        a, f = alpha_c(np.array([0.0, 1.0, 1 - 1e-4, 1 + 1e-4]), pp)
        assert abs(f[0] - W["D0"]) < 1e-12 and abs(f[1] - a[1]) < 1e-12 and abs(a[1] - W["D1"]) < 1e-12                       # q = 0 最高點 = D0；q = 1 碰到 f = α
        assert abs((f[3] - f[2]) / (a[3] - a[2]) - 1) < 1e-3                                                               # 切線斜率 q = 1
        t59, t60 = tau_c(np.array([59.0, 60.0]), pp)
        assert abs((t60 - t59) + W["ends"]["amin"]) < 1e-9 and W["ends"]["f_amin"] == W["ends"]["f_amax"] == 0.0           # 漸近線斜率 −α_min
        assert abs(W["leg"][0, 0] - W["ends"]["amax"]) < 1e-9 and abs(W["leg"][-1, 0] - W["ends"]["amin"]) < 1e-9
    assert [r4(V["i"][k]) for k in ("alpha0", "D1")] == [0.6845, 0.5794] and [r4(V["ii"][k]) for k in ("alpha0", "D1")] == [1.0536, 0.3175]
    assert [r4(V["i"]["ends"][k]) for k in ("amin", "amax")] == [0.3691, 1.0] and [r4(V["ii"]["ends"][k]) for k in ("amin", "amax")] == [0.1072, 2.0]
    assert round(V["i"]["fmax500"], 4) == 0.6249
    D = prog17d()
    aa, ff = binom_spectrum(500, ((1 / 9, 1), (8 / 9, 1)))
    assert np.allclose(D["alpha"], aa[:500]) and np.allclose(D["f"], ff[:500]) and round(V["prog17d"]["amax"], 4) == 1.9962   # Program 17d 少了 s = 500
    e = V["ex7"]
    assert e["i"]["amin"] == e["i"]["amax"] and [round(e["ii"][k], 2) for k in ("amax", "amin")] == [1.26, 0.26] and [round(e["iii"][k], 2) for k in ("amax", "amin")] == [0.83, 0.46]
    e8, e9 = V["ex8"]["ends"], V["ex9"]["ends"]
    assert [r4(e8[k]) for k in ("amin", "amax", "f_amin", "f_amax")] == [1.0, 1.6309, 0.6309, 0.6309]                       # 端點的 f 不是 0（書上 p. 451）
    assert [r4(e9[k]) for k in ("amin", "amax", "f_amin", "f_amax")] == [1.0, 2.0, 0.6309, 1.0]
    for name, g in (("ex8", EX8), ("ex9", EX9)):
        Wp = V[name]["param"]
        e_ = V[name]["ends"]
        assert abs(Wp[:, 0].min() - e_["amin"]) < 1e-9 and abs(Wp[:, 0].max() - e_["amax"]) < 1e-9
        ends_f = {round(float(Wp[0, 0]), 9): float(Wp[0, 1]), round(float(Wp[-1, 0]), 9): float(Wp[-1, 1])}
        assert abs(ends_f[round(e_["amin"], 9)] - e_["f_amin"]) < 1e-9 and abs(ends_f[round(e_["amax"], 9)] - e_["f_amax"]) < 1e-9
        a, f = alpha_c(np.array([300.0, -300.0]), V[name]["p"])
        assert abs(f[0] - e_["f_amin"]) < 1e-6 and abs(f[1] - e_["f_amax"]) < 1e-6                                         # Legendre 的極限也是（第二法）
    assert sum(2 ** 7 * math.comb(7, s) for s in range(8)) == 4 ** 7 and sum(3 ** (7 - s) * 2 ** s * math.comb(7, s) for s in range(8)) == 5 ** 7   # 解答 17.8、17.9 的段數
    assert V["ex10"] == dict(k=3, right=64, book=256, total=64)                                                            # 解答 17.10：4! 應為 k!
    fig = V["fig17"]
    assert all(abs(sum(fig[k]["p4"]) - 1) < 1e-12 for k in fig)
    for k in fig:
        a, f = alpha_c(np.linspace(-10, 10, 41), fig[k]["p4"], 0.5)
        assert np.max(np.abs(fig[k]["num"][:, 0] - a)) < 1e-9 and np.max(np.abs(fig[k]["num"][:, 1] - f)) < 1e-9             # 式 (17.7)、(17.8) 在影像上 = 理論
    assert [(r4(fig[k]["ends"]["amin"]), r4(fig[k]["ends"]["amax"]), r4(fig[k]["alpha0"])) for k in "ace"] == [(1.3219, 4.3219, 2.3452), (0.415, 5.0589, 2.9637), (1.737, 2.3219, 2.0147)]
    assert fig["c"]["width"] > fig["a"]["width"] > fig["e"]["width"]                                                       # 寬度：(b) 最寬、(c) 最窄（p. 457）
    assert [round(float(v), 2) for v in fig["e"]["num"][[0, -1], 1]] == [0.94, 1.13]                                       # 圖 17.18(c)：q = ±10 只到 f ≈ 1.13、0.95


def check():
    check13()
    check14()
    check15()
    check17()


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    import time
    t0 = time.time()
    check()
    print(f"ds_maps 全部驗證通過（{time.time() - t0:.1f} 秒，numba={'有' if HAS_NUMBA else '無'}）")
