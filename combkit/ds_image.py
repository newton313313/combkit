# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_image.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_image.py —— Lynch《Dynamical Systems with Applications using Python》第 18 章「Image Processing with Python」（場景別名 D18）
（純 Python＋numpy／scipy／scikit-image；不 import manim；numba 不需要（最慢的是照抄的程式迴圈，全章 check 約 15–25 秒）。
第 18 章的基礎代理人建立；結構照 ds_apps.py：檔頭 docstring 就是 API，card18(part) 是畫面數字，check18() 用第二法核對每個數字。）

第 18 章：影像處理與 FFT（書 pp. 471–489、解答 p. 639；公式與書上錯誤見 ref\\md\\ch18_formulas.md，計畫見 notes\\plan_ch18.md；`from utils import ds_image as D18`）

**影像只從套件裡讀，不下載、不存進 git**：scipy.misc.face()（scipy 1.10 內附，docstring：public-domain-image.com）＝書上的浣熊；
書上的 Microbes.png、lena.jpg 沒有：L1802 用 skimage.data.hubble_deep_field()（NASA，docstring：may be freely used in the public domain）代替 Microbes.png，
L1805 用 skimage.data.camera()（docstring：No copyright restrictions. CC0）代替 lena.jpg。**書上自己的影像的數字（106 團等）沒辦法核對**。
**座標**：numpy 的影像是 A[列, 行] ＝ A[y, x]（y 由上往下）；shape ＝ (高, 寬[, 3])。顯示用的縮圖一律是區塊平均（downsample）。

影像與矩陣（18.1，例 1、例 2，Program 18a、18b，習題 18.1–18.3）
    face() -> (768, 1024, 3) uint8；camera() -> (512, 512) uint8；hubble() -> (872, 1000, 3) uint8（第一次讀完記住）
    downsample(A, f) 區塊平均（f×f 一塊；2-D 或 3-D）；nearest(A, size) 最近鄰放大成 size×size（2×2 的母圖放大給畫面，不會被內插糊掉）
    BOOK_P = (0.3, 0.4, 0.25, 0.05)（Program 18a 的 p1, p2, p3, p4：左上、右上、左下、右下）；EX1_P（習題 18.1 的 2×2）、EX2_P（習題 18.2 的 3×3）
    prog18a(p=BOOK_P, loops=8) -> dict(M（gamma 之前）, Mg（adjust_gamma(M, 0.2)）, u16（存檔的 uint16）)   照抄（含沒用到的 M.tolist()）
    lattice(P, levels) -> P ⊗ P ⊗ … ⊗ P（levels 個；np.kron；第二法）；Program 18a 的 8 圈迴圈 ＝ levels = 9（2^9 = 512）
    lattice_entry(P, i, j, levels) -> 一個像素的值：i、j 的二進位（三進位）第 t 位決定第 t 層用哪個重量（第三法，不建矩陣）
    book_gray(M, gamma=0.2) -> 0–1：Program 18a 畫面上的灰階（M^γ 再線性拉到 [最小, 最大]）
    motif_tau(q, P) = ln Σ p^q / ln(邊長)（τ(q)，第 17 章 (17.3)，比例 r = 1/邊長）；motif_alpha(q, P) -> (α, f)；motif_ends(P) -> (α_min, α_max)（非書上）
    prog18b(img, threshold=180) -> (個數, 0/1 陣列)   照抄（逐像素 all(value > threshold)）；white_mask(img, th, strict=True) 向量化（第二法）
    green_mask(img, margin=0) -> 布林：G > R + margin 且 G > B + margin（習題 18.3 的一種規則；非書上，規則不同數字就不同）
叢集（例 3，Program 18c，習題 18.4）
    prog18c(img, thr=80) -> dict(binary, white, labels, n, areas, props_len, canny_error)   照抄（只看紅色通道 pixel[0] > thr；canny 那行在 skimage 0.19.3 會 ValueError，記下訊息）
    label_bfs(binary, conn=4) -> (labels, n)   自己寫的廣度優先標號（第二法；4 或 8 連通）；ndimage.label 預設是 4 連通（十字）
    cluster_stats(labels, n) -> dict(areas, centroids (n,2) 的 (列, 行), order（面積由大到小）)；centroids 用加權平均（第二法：regionprops）
    canny_edges(binary, sigma=2) -> 布林（book 的 low_threshold=0.5 拿掉；預設 0.1、0.2）
離散 Fourier 變換（18.2，定義 1–3）
    dft_book(x)、idft_book(X)   定義 3 照字面（1 起的 n、k；ω_N = e^{−2πi/N}；書上正變換寫 t_n，應為 x_n）；dft_matrix(N) -> N×N 的 ω^{(n−1)(k−1)}
    fft_r2(x) -> (X, 乘法次數)   自己寫的 Cooley–Tukey radix-2（遞迴；N 是 2 的冪）；dft_mults(N) = N²、fft_mults(N) = (N/2) log₂N
    ft_numeric(f, omega, T=10, n=20001) -> 定義 1 的數值積分；e^{−πt²} 的變換是 e^{−πω²}（非書上的核對）
例 4（Program 18d）
    prog18d(seed=18, Ns=1000, Fs=800, noise=0.5, fix_t=False) -> dict(t, y, x（無雜訊）, xf, A（2/N·|Y|）)   照抄（t = linspace(0, Ns·T, Ns)；fix_t=True 用 arange(Ns)·T）
    tone_amp(f0, amp, k, Ns, dt) -> 一個正弦在第 k 格的 2/N·|X_k|（閉式：兩個幾何級數；第二法）
    peak(xf, A, f0, w=5) -> (格, 頻率, 高度)；scallop(delta) = |sin(πδ)/(πδ)|（偏離格子 δ 格時剩下的比例，N 大時）
例 5（Program 18e；映射 (18.1) x' = 1 + βx − αy²、y' = x；習題 18.5–18.8）
    map181(beta, n=50000, alpha=1.0, X0=None) -> (X, Y)   起點照書 ((1−β)/2, (1−β)/2)，不丟暫態
    prog18e(beta, n=50000) -> dict(X, Y, f（書上的 linspace(−1,1,n)）, logP)   照抄（含 X = X + [xn] 的串列）
    spectrum(X) -> (ν, ln P)：正確的橫軸 ν = k/n（每步幾圈，0–0.5），k = 1…n/2
    book_f_to_nu(f) = (1 − f)/2：書上橫軸 f ∈ [0,1] 畫的其實是負頻率那一半（實數訊號 |X_k| = |X_{n−k}|）
    rotation_number(X, Y) 繞重心每步轉幾圈（β = 0.12：ρ = 0.24507；最高的 25 個峰都是 fold(kρ)）；fold(v) 折回 [0, 1/2]
    lyap181(beta, n=50000, burn=1000) -> (h1, h2)（切向量＋Gram–Schmidt）；lyap181_fd(beta, …) 兩條鄰近軌道（第二法）
    period_of(X, tol=1e-9, pmax=60) -> 週期或 None（看最後 1000 點）
    EX_MAPS：logistic（4x(1−x)，x0 = 0.1）、gauss（e^{−8x²} − 0.6）、henon（x' = 1 + y − 1.2x²、y' = 0.4x，x0 = 0.1, y0 = 0）、neuro（x' = 2 + 3.5φ(x) − 4φ(y)、y' = 3 + 5φ(x)，(1, 0)）
    ex_orbit(name, n=10000) -> (n, 2)；ex_lyap(name, n=10000, burn=0) -> (h1, h2)（一維的 h2 = nan）
    neuro_fixed18() -> (點, 特徵值)：習題 18.8 那組參數的不動點（穩定：軌道收斂到它，不是混沌）
    acf(X, k) 自相關；logistic 的 x_n − ½ = −½cos(2π 2^n θ)：k ≥ 1 的自相關是 0（非書上的證明），所以頻譜是平的
影像的 FFT 與濾波（18.3，Program 18f、18g，習題 18.9、18.10）
    fft_image(G) -> fftshift(fft2(G))；log_mag(F) = ln|F|（Program 18f 畫的那張；0 的地方用最小正值）
    radius_grid(N) -> 到中心的距離（fftshift 之後的頻率格點）
    lowpass(G, r, kind="ideal"|"gauss") -> 濾過的影像（ideal：半徑 r 的圓內全留；gauss：e^{−ρ²/(2r²)}）；highpass(G, r) = G − lowpass(G, r)（理想的互補）
    overshoot(r, N=512, kind) -> (最大, 最小)：階梯邊緣濾過之後的過衝（理想 ≈ Gibbs 0.0895；高斯 0）
    kernel_minmax(r, N=512, kind) -> 空間裡的濾波核的 最小/最大（理想有負的波瓣，高斯沒有）
    gauss2d(x, y, sigma) = e^{−(x²+y²)/(2σ²)}/(2πσ²)（解答 18.9；積分是 1）
    ROBERTS = (PD, ND)（2×2）、SOBEL = (H, V)（3×3，除以 4；skimage 0.19.3 的權重）；edges_own(G, kind) 自己做卷積（第二法：skimage.filters.roberts／sobel）
畫面數字
    card18(part) -> dict（＝ card_values(part)[part]，算一次就記住）：matrix（L1801）、blobs（L1802）、fft（L1803）、spectra（L1804）、filter（L1805）；key 全表在 ref\\md\\ch18_formulas.md §8
    check18()   第 18 章全部驗證（check() 也跑它）；`python utils/ds_image.py` 印「ds_image 全部驗證通過」
"""
import math
import sys
import time
import warnings
from pathlib import Path

import numpy as np

if __name__ == "__main__":                 # 直接執行時也能 import 同目錄的模組（第二法用到 ds_maps）
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

warnings.filterwarnings("ignore", category=DeprecationWarning)

# ====================================================================== 影像（只從套件讀）
_IMG = {}


def face():
    """scipy.misc.face()：(768, 1024, 3) uint8（書上圖 18.2(a) 的浣熊）。"""
    if "face" not in _IMG:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            from scipy import misc
            _IMG["face"] = misc.face()
    return _IMG["face"]


def camera():
    """skimage.data.camera()：(512, 512) uint8（CC0；代替 lena.jpg）。"""
    if "camera" not in _IMG:
        from skimage import data
        _IMG["camera"] = data.camera()
    return _IMG["camera"]


def hubble():
    """skimage.data.hubble_deep_field()：(872, 1000, 3) uint8（NASA，public domain；代替 Microbes.png）。"""
    if "hubble" not in _IMG:
        from skimage import data
        _IMG["hubble"] = data.hubble_deep_field()
    return _IMG["hubble"]


def downsample(A, f):
    """f×f 區塊平均（裁掉除不盡的邊）。"""
    A = np.asarray(A, float)
    H, W = (A.shape[0] // f) * f, (A.shape[1] // f) * f
    A = A[:H, :W]
    return A.reshape(H // f, f, W // f, f, *A.shape[2:]).mean(axis=(1, 3))


def nearest(A, size):
    """最近鄰放大成 size×size（size 是 A 邊長的整數倍）。"""
    A = np.asarray(A, float)
    k = size // A.shape[0]
    return np.kron(A, np.ones((k, k)))


# ====================================================================== Program 18a：多重碎形格子
BOOK_P = (0.3, 0.4, 0.25, 0.05)
EX1_P = ((0.1, 0.2), (0.2, 0.5))
EX2_P = ((0.1, 0.2, 0.05), (0.2, 0.05, 0.01), (0.3, 0.04, 0.05))


def prog18a(p=BOOK_P, loops=8):
    """Program 18a 照抄（for k in range(1, 9)：8 圈；M.tolist() 的結果沒用到）。"""
    from skimage import exposure, img_as_uint
    p1, p2, p3, p4 = p
    pp = [[p1, p2], [p3, p4]]
    M = None
    for k in range(1, loops + 1):
        M = np.zeros([2 ** (k + 1), 2 ** (k + 1)])
        M.tolist()
        for i in range(2 ** k):
            for j in range(2 ** k):
                M[i][j] = p1 * pp[i][j]
                M[i][j + 2 ** k] = p2 * pp[i][j]
                M[i + 2 ** k][j] = p3 * pp[i][j]
                M[i + 2 ** k][j + 2 ** k] = p4 * pp[i][j]
        pp = M
    M0 = M.copy()
    Mg = exposure.adjust_gamma(M, 0.2)
    im = exposure.rescale_intensity(np.array(Mg, dtype="float64"), out_range="float")
    return dict(M=M0, Mg=Mg, u16=img_as_uint(im))


def lattice(P, levels):
    """P ⊗ P ⊗ … ⊗ P（levels 個）。"""
    P = np.asarray(P, float)
    M = P.copy()
    for _ in range(levels - 1):
        M = np.kron(P, M)
    return M


def lattice_entry(P, i, j, levels):
    """不建矩陣：第 t 層（由粗到細）用 P[i 的第 t 位, j 的第 t 位]（s 進位，s = P 的邊長）。"""
    P = np.asarray(P, float)
    s = P.shape[0]
    v = 1.0
    for t in range(levels):
        d = s ** (levels - 1 - t)
        v *= P[(i // d) % s, (j // d) % s]
    return v


def book_gray(M, gamma=0.2):
    """Program 18a 畫面上的灰階：M^γ 再線性拉到 0–1（imshow 的自動範圍）。"""
    G = np.asarray(M, float) ** gamma
    return (G - G.min()) / (G.max() - G.min())


def motif_tau(q, P):
    """τ(q) = ln Σ p^q / ln s（s = 母圖邊長，每格縮成 1/s；第 17 章 (17.3)）。"""
    p = np.asarray(P, float).ravel()
    q = np.asarray(q, float)
    s = np.asarray(P).shape[0]
    return np.log(np.sum(p[:, None] ** q.ravel()[None, :], 0)).reshape(q.shape) / math.log(s)


def motif_alpha(q, P):
    """α = −τ′(q)、f = qα + τ -> (α, f)。"""
    p = np.asarray(P, float).ravel()
    s = np.asarray(P).shape[0]
    q = np.asarray(q, float)
    w = p[:, None] ** q.ravel()[None, :]
    a = (-(w * np.log(p)[:, None]).sum(0) / w.sum(0) / math.log(s)).reshape(q.shape)
    return a, q * a + motif_tau(q, P)


def motif_ends(P):
    """(α_min, α_max) = (−ln p_max/ln s, −ln p_min/ln s)。"""
    p = np.asarray(P, float).ravel()
    s = np.asarray(P).shape[0]
    return -math.log(p.max()) / math.log(s), -math.log(p.min()) / math.log(s)


# ====================================================================== Program 18b：白色像素
def prog18b(img, threshold=180):
    """Program 18b 照抄（逐像素）。-> (個數, 0/1 陣列)。注意書上 width, height, _ = face.shape 其實是 (高, 寬)。"""
    width, height, _ = img.shape
    white_pixels = np.zeros((width, height))

    def white_pixel_filter(pixel, threshold):
        return 1 if all(value > threshold for value in pixel) else 0

    for i, row in enumerate(img):
        for j, pixel in enumerate(row):
            white_pixels[i, j] = white_pixel_filter(pixel, threshold=threshold)
    return int(np.sum(white_pixels)), white_pixels


def white_mask(img, th=180, strict=True):
    return (img > th).all(axis=2) if strict else (img >= th).all(axis=2)


def green_mask(img, margin=0):
    g = np.asarray(img, int)
    return (g[..., 1] > g[..., 0] + margin) & (g[..., 1] > g[..., 2] + margin)


# ====================================================================== Program 18c：叢集
def prog18c(img, thr=80):
    """Program 18c 照抄（逐像素 pixel[0] > thr；沒有 rgb2gray）。canny 那行照書寫會 ValueError（skimage 0.19.3），記下訊息。"""
    from scipy import ndimage
    from skimage.measure import regionprops
    from skimage import feature
    width, height, _ = img.shape
    binary = np.zeros((width, height))
    for i, row in enumerate(img):
        for j, pixel in enumerate(row):
            if pixel[0] > thr:
                binary[i, j] = 1
    blobs = np.where(binary > 0.5, 1, 0)
    labels, no_objects = ndimage.label(blobs)
    props = regionprops(blobs)
    err = ""
    try:
        feature.canny(binary, sigma=2, low_threshold=0.5)
    except ValueError as e:
        err = str(e)
    areas = np.bincount(labels.ravel())[1:]
    return dict(binary=binary, white=int(np.sum(binary)), labels=labels, n=int(no_objects), areas=areas, props_len=len(props), canny_error=err)


def label_bfs(binary, conn=4):
    """自己寫的連通區塊標號（廣度優先；列優先掃描的順序和 ndimage.label 相同）。"""
    from collections import deque
    B = np.asarray(binary) > 0
    H, W = B.shape
    L = np.zeros((H, W), np.int32)
    nb = [(-1, 0), (1, 0), (0, -1), (0, 1)] + ([(-1, -1), (-1, 1), (1, -1), (1, 1)] if conn == 8 else [])
    n = 0
    for i0, j0 in zip(*np.nonzero(B)):
        if L[i0, j0]:
            continue
        n += 1
        L[i0, j0] = n
        dq = deque([(i0, j0)])
        while dq:
            i, j = dq.popleft()
            for di, dj in nb:
                a, b = i + di, j + dj
                if 0 <= a < H and 0 <= b < W and B[a, b] and not L[a, b]:
                    L[a, b] = n
                    dq.append((a, b))
    return L, n


def cluster_stats(labels, n):
    """面積、重心（列, 行）、面積由大到小的順序。"""
    lab = labels.ravel()
    areas = np.bincount(lab, minlength=n + 1)[1:]
    H, W = labels.shape
    I, J = np.mgrid[:H, :W]
    ci = np.bincount(lab, weights=I.ravel(), minlength=n + 1)[1:] / areas
    cj = np.bincount(lab, weights=J.ravel(), minlength=n + 1)[1:] / areas
    return dict(areas=areas, centroids=np.column_stack([ci, cj]), order=np.argsort(-areas, kind="stable"))


def canny_edges(binary, sigma=2):
    from skimage import feature
    return feature.canny(np.asarray(binary, float), sigma=sigma)


# ====================================================================== 定義 1–3、FFT
def dft_matrix(N):
    w = np.exp(-2j * np.pi / N)
    n = np.arange(N)
    return w ** np.outer(n, n)


def dft_book(x):
    """定義 3 照字面：X_k = Σ_{n=1}^{N} x_n ω_N^{(n−1)(k−1)}（雙重迴圈）。"""
    x = np.asarray(x, complex)
    N = len(x)
    w = np.exp(-2j * np.pi / N)
    return np.array([sum(x[n - 1] * w ** ((n - 1) * (k - 1)) for n in range(1, N + 1)) for k in range(1, N + 1)])


def idft_book(X):
    X = np.asarray(X, complex)
    N = len(X)
    w = np.exp(-2j * np.pi / N)
    return np.array([sum(X[k - 1] * w ** (-(n - 1) * (k - 1)) for k in range(1, N + 1)) / N for n in range(1, N + 1)])


def fft_r2(x):
    """Cooley–Tukey radix-2（遞迴，N = 2^m）-> (X, 複數乘法次數)。每一層 N/2 個蝴蝶，每個一次乘法。"""
    x = np.asarray(x, complex)
    N = len(x)
    if N == 1:
        return x.copy(), 0
    assert N % 2 == 0, N
    E, a = fft_r2(x[0::2])
    O, b = fft_r2(x[1::2])
    t = np.exp(-2j * np.pi * np.arange(N // 2) / N) * O
    return np.concatenate([E + t, E - t]), a + b + N // 2


def dft_mults(N):
    return N * N


def fft_mults(N):
    return N // 2 * int(round(math.log2(N)))


def ft_numeric(f, omega, T=10.0, n=20001):
    """定義 1：∫ f(t) e^{−2πiωt} dt 的數值積分（[−T, T]，梯形）。"""
    t = np.linspace(-T, T, n)
    return complex(np.trapz(f(t) * np.exp(-2j * np.pi * omega * t), t))


# ====================================================================== 例 4：Program 18d
def prog18d(seed=18, Ns=1000, Fs=800, noise=0.5, fix_t=False):
    """Program 18d 照抄（雜訊用固定 seed；fix_t=True：t = arange(Ns)·T）。"""
    from scipy.fftpack import fft
    T = 1 / Fs
    t = np.arange(Ns) * T if fix_t else np.linspace(0, Ns * T, Ns)
    x = 0.7 * np.sin(2 * np.pi * 50 * t) + 1.0 * np.sin(2 * np.pi * 120 * t)
    y = x + noise * np.random.default_rng(seed).normal(size=Ns)
    xf = np.arange(Ns // 2) * Fs / Ns if fix_t else np.linspace(0, 1 / (2 * T), Ns // 2)
    return dict(t=t, y=y, x=x, xf=xf, A=2 / Ns * np.abs(fft(y)[:Ns // 2]), A0=2 / Ns * np.abs(fft(x)[:Ns // 2]))


def tone_amp(f0, amp, k, Ns, dt):
    """A sin(2π f0 n dt) 在第 k 格的 2/N·|X_k|（閉式）：sin = (e^{iθn} − e^{−iθn})/(2i)，Σ e^{iφn} = (1 − e^{iNφ})/(1 − e^{iφ})。"""
    def S(phi):
        phi = (phi + np.pi) % (2 * np.pi) - np.pi
        return complex(Ns) if abs(phi) < 1e-14 else (1 - np.exp(1j * Ns * phi)) / (1 - np.exp(1j * phi))
    th = 2 * np.pi * f0 * dt
    ph = 2 * np.pi * k / Ns
    X = amp / 2j * (S(th - ph) - S(-th - ph))
    return X


def peak(xf, A, f0, w=5.0):
    m = np.abs(xf - f0) < w
    k = int(np.argmax(np.where(m, A, -1)))
    return k, float(xf[k]), float(A[k])


def scallop(delta):
    return 1.0 if delta == 0 else abs(math.sin(math.pi * delta) / (math.pi * delta))


# ====================================================================== 例 5：Program 18e 與映射 (18.1)
def map181(beta, n=50000, alpha=1.0, X0=None):
    x, y = ((1 - beta) / 2, (1 - beta) / 2) if X0 is None else X0
    X = np.empty(n)
    Y = np.empty(n)
    for i in range(n):
        x, y = 1 - alpha * y * y + beta * x, x
        X[i] = x
        Y[i] = y
    return X, Y


def prog18e(beta, n=50000):
    """Program 18e 照抄（a = 1；X = X + [xn] 的串列；f = linspace(−1, 1, n)、log(|fft(X)²|)）。"""
    from scipy.fftpack import fft
    a, b = 1, beta

    def map_2d(X):
        x, y = X
        return (1 - a * y ** 2 + b * x, x)

    X0 = [(1 - b) / 2, (1 - b) / 2]
    X, Y = [], []
    for i in range(n):
        xn, yn = map_2d(X0)
        X, Y = X + [xn], Y + [yn]
        X0 = [xn, yn]
    f = np.linspace(-1, 1, n)
    power = np.abs(fft(X) ** 2)
    return dict(X=np.array(X), Y=np.array(Y), f=f, logP=np.log(power))


def spectrum(X):
    """正確的單邊功率譜：ν = k/n（每步幾圈），k = 1…n/2（不含直流）-> (ν, ln P)。"""
    X = np.asarray(X, float)
    n = len(X)
    P = np.abs(np.fft.fft(X)) ** 2
    k = np.arange(1, n // 2 + 1)
    return k / n, np.log(np.maximum(P[k], 1e-300))


def book_f_to_nu(f):
    return (1 - np.asarray(f, float)) / 2


def rotation_number(X, Y):
    """繞重心每步轉幾圈（準週期的封閉曲線；不用 FFT 的第二法）。"""
    X, Y = np.asarray(X, float), np.asarray(Y, float)
    th = np.unwrap(np.arctan2(Y - Y.mean(), X - X.mean()))
    return abs(th[-1] - th[0]) / (2 * math.pi * (len(th) - 1))


def fold(v):
    """頻率折回 [0, 1/2]（實數訊號的 ν 與 1 − ν、−ν 看起來一樣）。"""
    return np.abs(((np.asarray(v, float) + 0.5) % 1) - 0.5)


def lyap181(beta, n=50000, burn=1000, alpha=1.0):
    x = y = (1 - beta) / 2
    v = np.array([1.0, 0.0])
    w = np.array([0.0, 1.0])
    s1 = s2 = 0.0
    for i in range(n + burn):
        J = np.array([[beta, -2 * alpha * y], [1.0, 0.0]])
        x, y = 1 - alpha * y * y + beta * x, x
        v = J @ v
        w = J @ w
        nv = math.hypot(*v)
        v = v / nv
        w = w - (w @ v) * v
        nw = math.hypot(*w)
        w = w / nw
        if i >= burn:
            s1 += math.log(nv)
            s2 += math.log(nw)
    return s1 / n, s2 / n


def lyap181_fd(beta, n=50000, burn=1000, d0=1e-9, alpha=1.0):
    x = y = (1 - beta) / 2
    for _ in range(burn):
        x, y = 1 - alpha * y * y + beta * x, x
    u, v = x + d0, y
    s = 0.0
    for _ in range(n):
        x, y = 1 - alpha * y * y + beta * x, x
        u, v = 1 - alpha * v * v + beta * u, u
        d = math.hypot(u - x, v - y)
        s += math.log(d / d0)
        u, v = x + (u - x) * d0 / d, y + (v - y) * d0 / d
    return s / n


def period_of(X, tol=1e-9, pmax=60):
    tail = np.asarray(X)[-1000:]
    for p in range(1, pmax + 1):
        if np.abs(tail[p:] - tail[:-p]).max() < tol:
            return p
    return None


def _sig(x):
    return 1 / (1 + math.exp(-x))


EX_MAPS = {
    "logistic": dict(f=lambda x, y: (4 * x * (1 - x), 0.0), J=lambda x, y: ((4 - 8 * x, 0.0), (0.0, 0.0)), x0=(0.1, 0.0), dim=1),
    "gauss": dict(f=lambda x, y: (math.exp(-8 * x * x) - 0.6, 0.0), J=lambda x, y: ((-16 * x * math.exp(-8 * x * x), 0.0), (0.0, 0.0)), x0=(0.1, 0.0), dim=1),
    "henon": dict(f=lambda x, y: (1 + y - 1.2 * x * x, 0.4 * x), J=lambda x, y: ((-2.4 * x, 1.0), (0.4, 0.0)), x0=(0.1, 0.0), dim=2),
    "neuro": dict(f=lambda x, y: (2 + 3.5 * _sig(x) - 4 * _sig(y), 3 + 5 * _sig(x)),
                  J=lambda x, y: ((3.5 * _sig(x) * (1 - _sig(x)), -4 * _sig(y) * (1 - _sig(y))), (5 * _sig(x) * (1 - _sig(x)), 0.0)), x0=(1.0, 0.0), dim=2),
}


def ex_orbit(name, n=10000):
    m = EX_MAPS[name]
    x, y = m["x0"]
    out = np.empty((n, 2))
    for i in range(n):
        x, y = m["f"](x, y)
        out[i] = x, y
    return out


def ex_lyap(name, n=10000, burn=0):
    m = EX_MAPS[name]
    x, y = m["x0"]
    v = np.array([1.0, 0.3])
    w = np.array([0.0, 1.0])
    s1 = s2 = 0.0
    for i in range(n + burn):
        J = np.array(m["J"](x, y))
        x, y = m["f"](x, y)
        v = J @ v
        nv = float(np.linalg.norm(v))
        v = v / nv
        if m["dim"] == 2:
            w = J @ w
            w = w - (w @ v) * v
            nw = float(np.linalg.norm(w))
            w = w / nw
        if i >= burn:
            s1 += math.log(nv)
            if m["dim"] == 2:
                s2 += math.log(nw)
    return s1 / n, (s2 / n if m["dim"] == 2 else float("nan"))


def neuro_fixed18():
    """習題 18.8 的參數：不動點（fsolve）與特徵值（模由大到小）。"""
    from scipy.optimize import fsolve
    f = EX_MAPS["neuro"]["f"]
    p = fsolve(lambda z: np.array(f(*z)) - z, [-1.0, 4.3], xtol=1e-14)
    J = np.array(EX_MAPS["neuro"]["J"](*p))
    ev = np.linalg.eigvals(J)
    return p, ev[np.argsort(-np.abs(ev))]


def acf(X, k):
    X = np.asarray(X, float) - np.mean(X)
    return float(np.mean(X[:-k] * X[k:]) / np.mean(X * X))


# ====================================================================== 影像的 FFT、濾波、邊緣
def fft_image(G):
    return np.fft.fftshift(np.fft.fft2(np.asarray(G, float)))


def log_mag(F):
    A = np.abs(F)
    return np.log(np.maximum(A, A[A > 0].min()))


def radius_grid(N):
    yy, xx = np.mgrid[:N, :N] - N // 2
    return np.hypot(xx, yy)


def _filt(G, H):
    return np.real(np.fft.ifft2(np.fft.ifftshift(fft_image(G) * H)))


def lowpass(G, r, kind="ideal"):
    R = radius_grid(np.asarray(G).shape[0])
    H = (R <= r).astype(float) if kind == "ideal" else np.exp(-R ** 2 / (2 * r * r))
    return _filt(G, H)


def highpass(G, r):
    return np.asarray(G, float) - lowpass(G, r, "ideal")


def overshoot(r, N=512, kind="ideal"):
    step = np.zeros((N, N))
    step[:, N // 2:] = 1
    row = lowpass(step, r, kind)[N // 4]
    return float(row.max()), float(row.min())


def kernel_minmax(r, N=512, kind="ideal"):
    R = radius_grid(N)
    H = (R <= r).astype(float) if kind == "ideal" else np.exp(-R ** 2 / (2 * r * r))
    h = np.real(np.fft.ifft2(np.fft.ifftshift(H)))
    return float(h.min() / h.max())


def gauss2d(x, y, sigma):
    return np.exp(-(np.asarray(x) ** 2 + np.asarray(y) ** 2) / (2 * sigma * sigma)) / (2 * math.pi * sigma * sigma)


ROBERTS = (np.array([[1.0, 0.0], [0.0, -1.0]]), np.array([[0.0, 1.0], [-1.0, 0.0]]))
SOBEL = (np.array([[1.0, 2.0, 1.0], [0.0, 0.0, 0.0], [-1.0, -2.0, -1.0]]) / 4, np.array([[1.0, 0.0, -1.0], [2.0, 0.0, -2.0], [1.0, 0.0, -1.0]]) / 4)


def edges_own(G, kind="sobel"):
    """自己做：√((a² + b²)/2)，a、b 是兩個核的卷積（Roberts：convolve；Sobel：reflect 邊界）。skimage 0.19.3 的 roberts／sobel 也是除以 √2。"""
    from scipy import ndimage
    G = np.asarray(G, float)
    if kind == "roberts":
        a, b = (ndimage.convolve(G, K) for K in ROBERTS)
    else:
        a, b = (ndimage.correlate(G, K, mode="reflect") for K in SOBEL)
    return np.sqrt((a * a + b * b) / 2)


# ====================================================================== 畫面數字
_CARD = {}


def _r(v, d=3):
    return round(float(v), d)


def _card_matrix():
    F = face()
    cnt = int(white_mask(F).sum())
    W = white_mask(F)
    G = green_mask(F)
    M = lattice(np.array(BOOK_P).reshape(2, 2), 9)
    Mg = M ** 0.2
    P = np.array(BOOK_P).reshape(2, 2)
    qs = np.linspace(-20, 20, 401)
    a, f = motif_alpha(qs, P)
    stages = [nearest(book_gray(lattice(P, k)), 512) for k in range(1, 10)]
    sweep = {th: int(white_mask(F, th).sum()) for th in (170, 175, 180, 185, 190)}
    i0, j0 = 100, 100
    return dict(
        shape=F.shape, dtype=str(F.dtype), rgb100=[int(v) for v in F[100, 100]], max8=2 ** 8 - 1,
        img=downsample(F, 2).astype(np.uint8), patch=F[i0:i0 + 6, j0:j0 + 6].astype(int), patch_at=(i0, j0),
        rowcol=dict(a=[int(v) for v in F[100, 700]], b=[int(v) for v in F[700, 100]]),
        white=cnt, white_book=61248, white_ge=int(white_mask(F, 180, False).sum()), white_frac=cnt / F[..., 0].size, sweep=sweep,
        white_img=downsample(W.astype(float), 2), green=int(G.sum()), green10=int(green_mask(F, 10).sum()), green_img=downsample(G.astype(float), 2),
        P=P, M=M, M10=float(M[10, 10]), M10g=float(Mg[10, 10]), M10_formula=BOOK_P[0] ** 7 * BOOK_P[3] ** 2, total=float(M.sum()),
        max=float(M.max()), min=float(M.min()), mean=float(M.mean()), median=float(np.median(M)), dark=float((M < 0.01 * M.max()).mean()),
        argmax=tuple(int(v) for v in np.unravel_index(M.argmax(), M.shape)), levels=9, size=512,
        stages=stages, gray=book_gray(M), lin=M / M.max(),
        tau=dict(q=qs, tau=motif_tau(qs, P), alpha=a, f=f, ends=motif_ends(P), D0=float(motif_tau(np.array(0.0), P)), D2=float(-motif_tau(np.array(2.0), P)),
                 alpha0=float(motif_alpha(np.array(0.0), P)[0])),
        ex1=dict(P=np.array(EX1_P), sum=float(np.sum(EX1_P)), size=4 ** 4, img=book_gray(lattice(EX1_P, 8)), ends=motif_ends(EX1_P)),
        ex2=dict(P=np.array(EX2_P), sum=float(np.sum(EX2_P)), size=3 ** 5, img=book_gray(lattice(EX2_P, 5)), ends=motif_ends(EX2_P)),
    )


def _card_blobs():
    Hb = hubble()
    from scipy import ndimage
    from skimage.color import rgb2gray
    B = Hb[..., 0] > 80
    L4, n4 = ndimage.label(B)
    L8, n8 = ndimage.label(B, structure=np.ones((3, 3)))
    S = cluster_stats(L4, n4)
    a = S["areas"]
    top = S["order"][:40]
    edges = canny_edges(B, 2)
    gray = rgb2gray(Hb)
    demo = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 0]])
    bins = np.array([1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048])
    hist = np.histogram(a, bins=bins)[0]
    return dict(
        shape=Hb.shape, img=downsample(Hb, 2).astype(np.uint8), mask_img=downsample(B.astype(float), 2), edges_img=downsample(edges.astype(float), 2),
        white=int(B.sum()), white_gray=int((gray > 80 / 255).sum()), n4=int(n4), n8=int(n8), props_len=1,
        area_max=int(a.max()), area_median=float(np.median(a)), ones=int((a == 1).sum()), big=int((a >= 100).sum()), area_sum=int(a.sum()),
        hist_bins=bins, hist=hist, top_cent=S["centroids"][top], top_area=a[top],
        demo=demo, demo4=int(ndimage.label(demo)[1]), demo8=int(ndimage.label(demo, structure=np.ones((3, 3)))[1]),
        canny_error="low_threshold should be lower then high_threshold", edge_px=int(edges.sum()),
    )


def _card_fft():
    x4 = np.array([1.0, 2.0, 0.0, -1.0])
    X4 = dft_book(x4)
    D = prog18d()
    Dc = prog18d(fix_t=True)
    D8 = prog18d(Ns=800, fix_t=True)
    pk = {f0: peak(D["xf"], D["A"], f0) for f0 in (50, 120)}
    pk0 = {f0: peak(D["xf"], D["A0"], f0) for f0 in (50, 120)}
    pkc = {f0: peak(Dc["xf"], Dc["A0"], f0) for f0 in (50, 120)}
    pk8 = {f0: peak(D8["xf"], D8["A0"], f0) for f0 in (50, 120)}
    mults = {N: (dft_mults(N), fft_mults(N)) for N in (8, 1024, 4096)}
    rng = np.random.default_rng(3)
    xr = rng.normal(size=8) + 1j * rng.normal(size=8)
    return dict(
        x4=x4, X4=X4, mults=mults, ratio1024=dft_mults(1024) / fft_mults(1024), err8=float(np.abs(dft_book(xr) - np.fft.fft(xr)).max()),
        t=D["t"], y=D["y"], x=D["x"], xf=D["xf"], A=D["A"], A0=D["A0"], t_end=float(D["t"][-1]), dt=float(D["t"][1] - D["t"][0]), Fs_eff=float(1 / (D["t"][1] - D["t"][0])),
        df=float(D["xf"][1] - D["xf"][0]), bin_true=float(1 / (D["t"][1] - D["t"][0]) / 1000),
        peaks=pk, peaks0=pk0, peaks_fix=pkc, peaks800=pk8, bins50=50 / 0.8, bins120=120 / 0.8, scallop_half=scallop(0.5), floor=float(np.median(D["A"])),
        floor_theory=0.5 * math.sqrt(math.pi / 1000), xf800=D8["xf"], A800=D8["A0"],
        gauss_ft={w: ft_numeric(lambda t: np.exp(-np.pi * t * t), w).real for w in (0.0, 0.5, 1.0)},
    )


def _card_spectra():
    out = {}
    for b in (0.05, 0.12, 0.3):
        X, Y = map181(b)
        nu, lp = spectrum(X)
        h = lyap181(b)
        main = int(np.argmax(lp))
        per = period_of(X)
        out[b] = dict(X=X, Y=Y, P=np.column_stack([X[1000:], Y[1000:]]), period=per, cycle=np.column_stack([X[-per:], Y[-per:]]) if per else None, lyap=h, nu=nu, logP=lp,
                      main_nu=float(nu[main]), main_f=float(1 - 2 * nu[main]), median=float(np.median(lp)),
                      rho=rotation_number(X[1000:], Y[1000:]) if b == 0.12 else None)
    ex = {}
    for name in EX_MAPS:
        P = ex_orbit(name)
        nu, lp = spectrum(P[:, 0])
        ex[name] = dict(P=P, nu=nu, logP=lp, lyap=ex_lyap(name), median=float(np.median(lp)), acf1=acf(P[:, 0], 1),
                        spread=float(np.percentile(lp, 95) - np.percentile(lp, 5)))
    fx, ev = neuro_fixed18()
    ex["neuro"].update(fixed=fx, eig=ev)
    return dict(beta=out, ex=ex, book_n10000={0.05: 16.4, 0.12: 15.9, 0.3: 15.03}, chaos20=dict(b1=-2, b2=3, w11=-20, w21=-6, w12=6))


def _card_filter():
    G = camera().astype(float) / 255
    F = fft_image(G)
    N = G.shape[0]
    R = radius_grid(N)
    E = np.abs(F) ** 2
    rows = {}
    for r in (16, 32, 64):
        lo = lowpass(G, r)
        lg = lowpass(G, r, "gauss")
        rows[r] = dict(kept=int((R <= r).sum()), frac=float((R <= r).mean()), energy=float(E[R <= r].sum() / E.sum()),
                       rmse=math.sqrt(float(np.mean((lo - G) ** 2))), rmse_g=math.sqrt(float(np.mean((lg - G) ** 2))), lo_range=(float(lo.min()), float(lo.max())))
    lo32 = lowpass(G, 32)
    return dict(
        shape=G.shape, img=G, logF=log_mag(F), DC=float(np.abs(F[N // 2, N // 2])), pix_sum=float(G.sum()), rows=rows,
        lo32=lo32, lg32=lowpass(G, 32, "gauss"), hi32=G - lo32, mask32=(R <= 32).astype(float),
        over=overshoot(32), over_g=overshoot(32, kind="gauss"), gibbs=0.0895, kern=kernel_minmax(32), kern_g=kernel_minmax(32, kind="gauss"),
        roberts=edges_own(G, "roberts"), sobel=edges_own(G, "sobel"), K_roberts=ROBERTS, K_sobel=tuple(4 * K for K in SOBEL),
        rgb2gray_error="the input array must have size 3 along `channel_axis`, got (512, 512)",
        sigma_space=N / (2 * math.pi * 32),
    )


_PARTS = dict(matrix=_card_matrix, blobs=_card_blobs, fft=_card_fft, spectra=_card_spectra, filter=_card_filter)


def card_values(part=None):
    parts = list(_PARTS) if part is None else [part]
    for p in parts:
        if p not in _CARD:
            _CARD[p] = _PARTS[p]()
    return {p: _CARD[p] for p in parts}


def card18(part):
    return card_values(part)[part]


# ====================================================================== 驗證
def _near(a, b, tol):
    return abs(a - b) <= tol


def check18():
    t0 = time.time()
    # ---------------------------------------------------------------- Program 18a
    A = prog18a()
    P = np.array(BOOK_P).reshape(2, 2)
    K = lattice(P, 9)
    assert A["M"].shape == (512, 512) and np.abs(A["M"] - K).max() == 0.0               # 8 圈迴圈 ＝ 9 層的 Kronecker 積（2^9 = 512）
    assert all(_near(lattice_entry(P, i, j, 9), K[i, j], 1e-20) for i, j in ((10, 10), (0, 511), (511, 0), (123, 456), (511, 511)))
    assert A["Mg"][10, 10] == 0.055918789097870264                                      # p. 474 的數字：gamma 之後的值（逐位相同）
    assert _near(A["M"][10, 10], BOOK_P[0] ** 7 * BOOK_P[3] ** 2, 1e-22) and _near((BOOK_P[0] ** 7 * BOOK_P[3] ** 2) ** 0.2, 0.055918789097870264, 1e-16)
    assert np.abs(A["Mg"] - A["M"] ** 0.2).max() < 1e-15 and A["u16"].dtype == np.uint16 and A["u16"].max() == 65535
    assert _near(A["M"].sum(), 1.0, 1e-12) and _near(sum(BOOK_P), 1.0, 1e-15)           # 重量和 1 ⇒ 每一層總和都是 1
    assert _near(A["M"].max(), 0.4 ** 9, 1e-18) and _near(A["M"].min(), 0.05 ** 9, 1e-25) and _near(A["M"].mean(), 2.0 ** -18, 1e-20)
    assert tuple(np.unravel_index(A["M"].argmax(), A["M"].shape)) == (0, 511)          # p2 在右上：第 0 列、最後一行
    assert _near(float((A["M"] < 0.01 * A["M"].max()).mean()), 0.741, 5e-4)
    for Q, lev, size in ((EX1_P, 8, 256), (EX2_P, 5, 243)):
        assert _near(float(np.sum(Q)), 1.0, 1e-12)                                       # 習題 18.1、18.2 的重量和都是 1
        L = lattice(Q, lev)
        assert L.shape == (size, size) and _near(L.sum(), 1.0, 1e-12)
    # 第 17 章的連結：同一組四個重量 = 圖 17.17(a)（排法不同，f(α) 一樣）
    try:
        from . import ds_maps as D17
    except ImportError:
        import ds_maps as D17  # type: ignore
    qs = np.linspace(-10, 10, 41)
    assert np.abs(motif_tau(qs, P) - D17.tau_c(qs, BOOK_P, 0.5)).max() < 1e-12
    a1, f1 = motif_alpha(qs, P)
    sa, sf = D17.chhabra(K, qs, range(3, 9))                                            # 第二法：在 512×512 影像上直接算 (17.7)、(17.8)
    assert np.abs(sa - a1).max() < 1e-8 and np.abs(sf - f1).max() < 1e-8
    a2, f2 = D17.alpha_c(qs, (0.05, 0.25, 0.3, 0.4), 0.5)                               # 圖 17.17(a) 的權重
    assert np.abs(a2 - a1).max() < 1e-12
    lo, hi = motif_ends(P)
    assert (_r(lo, 4), _r(hi, 4)) == (1.3219, 4.3219) and _r(motif_tau(np.array(0.0), P), 6) == 2.0
    # ---------------------------------------------------------------- Program 18b
    F = face()
    assert F.shape == (768, 1024, 3) and F.dtype == np.uint8 and list(F[100, 100]) == [94, 82, 92]
    n, Wp = prog18b(F)
    assert n == 61253 and n == int(white_mask(F).sum()) and np.array_equal(Wp > 0.5, white_mask(F))      # 書上印 61248（差 5）
    assert int(white_mask(F, 180, False).sum()) == 63190
    sw = [int(white_mask(F, th).sum()) for th in range(170, 191)]
    assert all(x > y for x, y in zip(sw, sw[1:])) and 61248 not in sw                 # 170–190 的門檻都得不到 61248
    assert list(F[100, 700]) != list(F[700, 100])                                       # face[列, 行]：兩個順序不同
    assert int(green_mask(F).sum()) == 343110 and int(green_mask(F, 10).sum()) == 272647
    # ---------------------------------------------------------------- Program 18c
    from scipy import ndimage
    from skimage.color import rgb2gray
    from skimage.measure import regionprops
    Hb = hubble()
    C = prog18c(Hb)
    B = Hb[..., 0] > 80
    assert C["white"] == 31906 == int(B.sum()) and C["n"] == 1077 and C["props_len"] == 1
    assert "low_threshold should be lower" in C["canny_error"]
    assert int((rgb2gray(Hb) > 80 / 255).sum()) == 27421                               # 用 rgb2gray 會得到別的數
    L4, n4 = label_bfs(B, 4)
    L8, n8 = label_bfs(B, 8)
    assert n4 == 1077 and n8 == 1048 == ndimage.label(B, structure=np.ones((3, 3)))[1]
    assert np.array_equal(L4, C["labels"])                                              # 同一個掃描順序，標號逐像素相同
    S = cluster_stats(C["labels"], C["n"])
    assert int(S["areas"].sum()) == 31906 and int(S["areas"].max()) == 1455 and float(np.median(S["areas"])) == 6.0 and int((S["areas"] == 1).sum()) == 187
    rp = regionprops(C["labels"])
    assert np.abs(np.array([r.centroid for r in rp]) - S["centroids"]).max() < 1e-9
    demo = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 0]])
    assert ndimage.label(demo)[1] == 2 and label_bfs(demo, 8)[1] == 1
    # ---------------------------------------------------------------- 定義 1–3、FFT
    from scipy.fftpack import fft as sfft
    rng = np.random.default_rng(1)
    for N in (5, 8, 12, 16):
        x = rng.normal(size=N) + 1j * rng.normal(size=N)
        X = dft_book(x)
        assert np.abs(X - np.fft.fft(x)).max() < 1e-12 and np.abs(X - sfft(x)).max() < 1e-12 and np.abs(dft_matrix(N) @ x - X).max() < 1e-12
        assert np.abs(idft_book(X) - x).max() < 1e-12
        assert np.abs(np.conj(dft_matrix(N)) @ x - N * np.fft.ifft(x)).max() < 1e-12     # 指數換成 + 號就是反變換（號不能錯）
    assert np.allclose(dft_book([1, 2, 0, -1]), [2, 1 - 3j, 0, 1 + 3j], atol=1e-12)
    for N in (8, 1024, 4096):
        x = rng.normal(size=N)
        X, m = fft_r2(x)
        assert np.abs(X - np.fft.fft(x)).max() < 1e-9 and m == fft_mults(N)
    assert (dft_mults(1024), fft_mults(1024), dft_mults(4096), fft_mults(4096)) == (1048576, 5120, 16777216, 24576)
    for w in (0.0, 0.5, 1.0):
        assert _near(ft_numeric(lambda t: np.exp(-np.pi * t * t), w).real, math.exp(-math.pi * w * w), 1e-10)
    z = ft_numeric(lambda t: np.exp(-np.pi * (t - 1) ** 2), 0.3)
    assert abs(z - math.exp(-math.pi * 0.09) * np.exp(-2j * np.pi * 0.3)) < 1e-10        # 平移 ⇒ 乘 e^{−2πiω}：定義 1 的號
    # ---------------------------------------------------------------- Program 18d
    Fv = card18("fft")
    assert _near(Fv["t_end"], 1.25, 1e-12) and _near(Fv["dt"], 1.25 / 999, 1e-15) and _near(Fv["Fs_eff"], 799.2, 1e-9)      # 0–1.25 秒，不是毫秒
    assert _near(Fv["df"], 400 / 499, 1e-12) and _near(Fv["bin_true"], 0.7992, 1e-12)
    for f0, amp in ((50, 0.7), (120, 1.0)):
        k = Fv["peaks0"][f0][0]
        Xk = tone_amp(50, 0.7, k, 1000, Fv["dt"]) + tone_amp(120, 1.0, k, 1000, Fv["dt"])
        assert _near(2 / 1000 * abs(Xk), Fv["peaks0"][f0][2], 1e-9)                     # 閉式（Dirichlet 核）＝ FFT
    assert (Fv["peaks0"][50][0], _r(Fv["peaks0"][50][2], 3), Fv["peaks0"][120][0], _r(Fv["peaks0"][120][2], 3)) == (63, 0.498, 150, 0.963)
    assert (_r(Fv["peaks"][50][2], 2), _r(Fv["peaks"][120][2], 2)) == (0.53, 0.97)
    assert (Fv["peaks_fix"][50][0], _r(Fv["peaks_fix"][50][2], 3), _r(Fv["peaks_fix"][120][2], 4)) == (62, 0.447, 1.0)
    assert _near(Fv["bins50"], 62.5, 1e-12) and _near(0.7 * Fv["scallop_half"], 0.4456, 1e-4)
    assert (_r(Fv["peaks800"][50][2], 6), _r(Fv["peaks800"][120][2], 6)) == (0.7, 1.0) and _near(Fv["xf800"][1] - Fv["xf800"][0], 1.0, 1e-12)
    assert _near(Fv["floor"], Fv["floor_theory"], 0.004)                                # 雜訊底 ≈ σ√(π/N) = 0.028
    # ---------------------------------------------------------------- Program 18e 與映射 (18.1)
    Sp = card18("spectra")["beta"]
    for b in (0.05, 0.12, 0.3):
        Xb, Yb = map181(b)
        assert np.array_equal(Xb, Sp[b]["X"])
    B5 = prog18e(0.05)
    assert np.array_equal(B5["X"], Sp[0.05]["X"])
    assert Sp[0.05]["period"] == 4 and Sp[0.12]["period"] is None and Sp[0.3]["period"] is None
    for b, h1 in ((0.05, -0.260), (0.12, 0.0), (0.3, 0.043)):
        hq = Sp[b]["lyap"][0]
        hf = lyap181_fd(b)
        assert _near(hq, h1, 0.002) and _near(hq, hf, 0.002)
    assert abs(Sp[0.12]["lyap"][0]) < 1e-4 and Sp[0.12]["lyap"][1] < -0.19
    # 書上的橫軸：第 i 點畫在 f = −1 + 2i/(n−1)；i ≥ n/2 是負頻率 ν = i/n − 1，實數訊號 |X_i| = |X_{n−i}| ⇒ 畫的是 |ν| = (1 − f)/2
    n_ = 50000
    test = np.cos(2 * np.pi * 0.1 * np.arange(n_)) + 0.01 * np.random.default_rng(2).normal(size=n_)
    lp = np.log(np.abs(sfft(test)) ** 2)
    fb = np.linspace(-1, 1, n_)
    m = fb >= 0
    fpk = fb[np.where(m)[0][np.argmax(lp[m])]]
    assert _near(fpk, 0.8, 1e-3) and _near(book_f_to_nu(fpk), 0.1, 5e-4)               # 0.1 圈／步的訊號，書上的圖畫在 0.8
    Ff = np.abs(sfft(Sp[0.3]["X"]))
    assert np.abs(Ff[1:] - Ff[1:][::-1]).max() < 1e-6 * Ff.max()
    for b, nu0 in ((0.05, 0.25), (0.12, 0.2451), (0.3, 0.2263)):
        assert _near(Sp[b]["main_nu"], nu0, 1e-4)
        fi = B5["f"] if b == 0.05 else np.linspace(-1, 1, n_)
        lpb = B5["logP"] if b == 0.05 else np.log(np.abs(sfft(Sp[b]["X"]) ** 2))
        mm = fi >= 0
        assert _near(fi[np.where(mm)[0][np.argmax(lpb[mm])]], 1 - 2 * nu0, 2e-4)        # 書上圖的峰：0.5、0.51、0.547
    rho = Sp[0.12]["rho"]                                                               # 準週期：最高的 25 個峰都是 k·ρ（折回 [0, 1/2]），ρ 由繞重心的角度算（不用 FFT）
    assert _near(rho, 0.24507, 1e-5) and _near(rho, Sp[0.12]["main_nu"], 1 / 49000)
    nu12, lp12 = spectrum(Sp[0.12]["X"][1000:])
    loc = np.where((lp12[1:-1] > lp12[:-2]) & (lp12[1:-1] > lp12[2:]))[0] + 1
    top = loc[np.argsort(lp12[loc])[-25:]]
    assert max(min(abs(nu12[i] - float(fold(k * rho))) for k in range(1, 40)) for i in top) * 49000 < 1.5
    assert _near(Sp[0.05]["X"][-4:].min(), -0.0835, 1e-4) and _near(Sp[0.05]["X"][-4:].max(), 1.0426, 1e-4)
    for b, top in ((0.05, 16.4), (0.12, 15.9), (0.3, 15.03)):                           # n = 10000 的峰高（推論：書上的圖 18.6 是 n = 10000 畫的）
        X1, _ = map181(b, 10000)
        l1 = np.log(np.abs(sfft(X1)) ** 2)
        f1_ = np.linspace(-1, 1, 10000)
        assert _near(float(l1[f1_ >= 0].max()), top, 0.01)
    assert [round(float(np.log(np.abs(sfft(Sp[b]["X"])) ** 2)[np.linspace(-1, 1, n_) >= 0].max()), 2) for b in (0.05, 0.12, 0.3)] == [19.62, 18.9, 18.26]
    # ---------------------------------------------------------------- 習題 18.5–18.8
    Ex = card18("spectra")["ex"]
    assert _near(Ex["logistic"]["lyap"][0], math.log(2), 0.002) and abs(Ex["logistic"]["acf1"]) < 0.02
    assert _near(Ex["logistic"]["lyap"][0], D17.lyap1("logistic", 4.0, 0.1, 10000), 1e-3)          # ds_maps 從 x_1 起算（差一步）
    assert _near(Ex["gauss"]["lyap"][0], D17.lyap1("gauss", -0.6, 0.1, 10000, 0, 8.0), 1e-3) and _near(Ex["gauss"]["lyap"][0], 0.496, 0.001)
    h1, h2 = D17.henon_qr(1.2, 0.4, 0.1, 0.0, 10000, 0)
    assert _near(Ex["henon"]["lyap"][0], h1, 0.01) and _near(sum(Ex["henon"]["lyap"]), math.log(0.4), 1e-9) and _near(Ex["henon"]["lyap"][0], 0.338, 0.002)
    fx, ev = Ex["neuro"]["fixed"], Ex["neuro"]["eig"]
    assert np.abs(np.array(EX_MAPS["neuro"]["f"](*fx)) - fx).max() < 1e-12 and np.abs(ev).max() < 1     # 穩定的不動點
    assert np.abs(Ex["neuro"]["P"][-1] - fx).max() < 1e-9                               # 軌道收斂到它：不是混沌
    assert Ex["neuro"]["lyap"][0] < -0.5 and _near(Ex["neuro"]["lyap"][0], math.log(abs(ev[0])), 0.02)
    assert (_r(fx[0], 3), _r(fx[1], 3)) == (-1.020, 4.325) and (_r(ev[0], 3), _r(ev[1], 3)) == (0.598, 0.084)
    for _ in range(20):                                                                 # 別的起點也收斂到同一點（數值佐證）
        x, y = rng.uniform(-10, 10, 2)
        for _ in range(400):
            x, y = EX_MAPS["neuro"]["f"](x, y)
        assert abs(x - fx[0]) + abs(y - fx[1]) < 1e-9
    # logistic 的自相關是 0（x = sin²(πθ)，θ 均勻；cos(2π 2^n θ) 與 cos(2π 2^{n+k} θ) 正交）
    th = (np.arange(200000) + 0.5) / 200000
    for k in (1, 2, 3):
        c = np.mean((np.sin(np.pi * th) ** 2 - 0.5) * (np.sin(np.pi * 2 ** k * th) ** 2 - 0.5))
        assert abs(c) < 1e-9
    assert _near(float(np.mean((np.sin(np.pi * th) ** 2 - 0.5) ** 2)), 0.125, 1e-9)
    # ---------------------------------------------------------------- 影像的 FFT、濾波、邊緣
    Fl = card18("filter")
    G = Fl["img"]
    Fi = fft_image(G)
    assert np.abs(np.fft.fftshift(np.fft.fft(np.fft.fft(G, axis=0), axis=1)) - Fi).max() < 1e-8      # 二維 = 先列後行
    assert _near(Fl["DC"], Fl["pix_sum"], 1e-6) and _near(float((np.abs(Fi) ** 2).sum() / G.size), float((G * G).sum()), 1e-6)   # 直流＝總和；Parseval
    assert Fl["rows"][32]["kept"] == 3209 and _r(Fl["rows"][32]["frac"], 4) == 0.0122 and _r(Fl["rows"][32]["energy"], 3) == 0.985
    assert _r(Fl["rows"][32]["rmse"], 3) == 0.071 and _r(Fl["rows"][32]["rmse_g"], 3) == 0.060
    assert np.abs(Fl["lo32"] + Fl["hi32"] - G).max() < 1e-12
    assert _near(Fl["over"][0] - 1, 0.088, 0.001) and _near(Fl["over"][0] - 1, Fl["gibbs"], 0.002) and Fl["over_g"][0] < 1 + 1e-9 and Fl["over_g"][1] > -1e-9
    assert _near(Fl["kern"], -0.135, 0.001) and Fl["kern_g"] > -1e-12
    from scipy.special import sici
    assert _near(sici(math.pi)[0] / math.pi - 0.5, Fl["gibbs"], 1e-4)                   # Gibbs：Si(π)/π − 1/2 = 0.0895
    gs = ndimage.gaussian_filter(G, Fl["sigma_space"], mode="wrap")
    assert np.abs(gs - Fl["lg32"]).max() < 2e-4                                         # 頻域乘高斯 ＝ 空間裡高斯模糊（σ = N/(2π·32)）
    from skimage.filters import roberts, sobel
    assert np.abs(roberts(G) - Fl["roberts"])[2:-2, 2:-2].max() < 1e-12 and np.abs(sobel(G) - Fl["sobel"]).max() < 1e-12
    try:
        rgb2gray(np.zeros((4, 4)))
        raise AssertionError("rgb2gray 2-D 應該報錯（skimage 0.19.3）")
    except ValueError:
        pass
    xs = np.linspace(-12, 12, 1201)
    Xg, Yg = np.meshgrid(xs, xs)
    assert _near(float(np.trapz(np.trapz(gauss2d(Xg, Yg, 1.5), xs), xs)), 1.0, 1e-9)    # 解答 18.9 的 G 積分是 1
    # ---------------------------------------------------------------- 畫面上的其餘數字
    Mv = card18("matrix")
    assert Mv["white"] == 61253 and Mv["white_book"] - Mv["white"] == -5 and Mv["rgb100"] == [94, 82, 92] and Mv["M10g"] == 0.055918789097870264
    assert (_r(Mv["tau"]["alpha0"], 4), _r(Mv["tau"]["D2"], 4)) == (2.3452, 1.6666)
    assert Mv["ex1"]["size"] == 256 and Mv["ex2"]["size"] == 243 and _r(Mv["ex1"]["ends"][0], 4) == 1.0 and _r(Mv["ex1"]["ends"][1], 4) == 3.3219
    Bv = card18("blobs")
    assert (Bv["n4"], Bv["n8"], Bv["demo4"], Bv["demo8"], Bv["white"], Bv["white_gray"]) == (1077, 1048, 2, 1, 31906, 27421)
    assert int(Bv["hist"].sum()) == 1077 and len(Bv["top_cent"]) == 40 and int(Bv["top_area"][0]) == 1455
    return time.time() - t0


def check():
    t = check18()
    print(f"check18 {t:.1f} 秒")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    check()
    print("ds_image 全部驗證通過")
