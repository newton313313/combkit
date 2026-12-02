r"""
six_circles.py —— 六圓定理（Evelyn、Money-Coutts、Tyrrell 1974）：三角形 ABC，在 A 角放一個切兩邊的圓，
在 B 角放一個切兩邊、又和前一個圓外切的圓，接著在 C、A、B、C……如此繞下去，第 7 個圓就是第 1 個（第 6 個圓切第 1 個）。
（math_proj/six_circles 專案，1.225.0；純 numpy＋scipy）

證明用的參數（本模組的核心）
    角 V 的圓用切線長 d（V 到切點的距離）描述：半徑 r = d tan(V/2)。
    沿邊 c = AB 外切的兩圓滿足 c = d₁ + d₂ + 2√(r₁r₂)；因為 tan(A/2) tan(B/2) = (s − c)/s，可寫成
        c = d₁ + d₂ + 2√(d₁d₂) cos β_c，    sin² β_c = c/s，cos² β_c = (s − c)/s。
    令 d = s sin² α：上式就是 sin²(α₁ + α₂) = sin² α₁ + sin² α₂ + 2 sin α₁ sin α₂ cos(α₁ + α₂)，所以
        α₂ = β_c − α₁              每一步是數線上的一個鏡射 α ↦ β − α
    三次鏡射（c、a、b 三邊）合成 α ↦ (β_b − β_a + β_c) − α，還是鏡射；鏡射做兩次是恆等 ⇒ 週期 6。
    這個 3 步映射的不動點 α_A = (β_b + β_c − β_a)/2 是 Malfatti 圓（三個圓兩兩相切，週期 3）。

    triangle(P)                 頂點 P (3, 2) → dict：a, b, c, s, 角 A, B, C, 內切圓半徑 r, beta = (β_a, β_b, β_c)
    corner_circle(T, k, d)      第 k 個頂點（0, 1, 2 = A, B, C）、切線長 d 的圓 → (圓心, 半徑)
    chain_alpha(T, a1, n=7)     α 參數下的鏈（純鏡射）→ α₁ … α_n
    chain_geo(T, d1, n=7)       直接用幾何算（圓心在角平分線上、|O_i O_{i+1}| = r_i + r_{i+1}，brentq）→ d₁ … d_n
    alpha_range(T)              六個圓都在三角形裡（d ≤ s − 對邊）的 α₁ 區間
    malfatti(T)                 3 步的不動點 → 三個 Malfatti 圓的切線長
    fake_chain(T, d1, w, n)     邊長改成 d₁ + w·d₂ + 2√(r₁r₂) 的「假」鏈：一樣單調、一樣有界，卻不封閉
                                ——只靠單調性與有界性的論證（例如把 r₇ 當新起點一直迭代）證不出 r₇ = r₁
    check()                     python -m combkit.six_circles
"""
import numpy as np
from scipy.optimize import brentq

ORDER = [0, 1, 2, 0, 1, 2, 0]          # A B C A B C A：第 i 步從頂點 ORDER[i] 走到 ORDER[i+1]


def triangle(P):
    P = np.asarray(P, float)
    A, B, C = P
    a, b, c = np.linalg.norm(B - C), np.linalg.norm(C - A), np.linalg.norm(A - B)
    s = (a + b + c) / 2
    ang = np.array([np.arccos((b * b + c * c - a * a) / (2 * b * c)),
                    np.arccos((c * c + a * a - b * b) / (2 * c * a)),
                    np.arccos((a * a + b * b - c * c) / (2 * a * b))])
    sides = np.array([a, b, c])
    r = np.sqrt((s - a) * (s - b) * (s - c) / s)
    return dict(P=P, a=a, b=b, c=c, s=s, sides=sides, ang=ang, r=r, beta=np.arcsin(np.sqrt(sides / s)))


def side_between(i, j):
    """頂點 i、j 之間那條邊的編號（= 第三個頂點的編號：邊 a 對 A）。"""
    return 3 - i - j


def corner_circle(T, k, d):
    P = T["P"]
    V, U, W = P[k], P[(k + 1) % 3], P[(k + 2) % 3]
    u, w = (U - V) / np.linalg.norm(U - V), (W - V) / np.linalg.norm(W - V)
    bis = (u + w) / np.linalg.norm(u + w)
    h = T["ang"][k] / 2
    return V + bis * d / np.cos(h), d * np.tan(h)


def chain_alpha(T, a1, n=7):
    al = [a1]
    for i in range(n - 1):
        al.append(T["beta"][side_between(ORDER[i], ORDER[i + 1])] - al[-1])
    return np.array(al)


def d_of_alpha(T, al):
    return T["s"] * np.sin(al) ** 2


def chain_geo(T, d1, n=7):
    ds = [d1]
    for i in range(n - 1):
        k0, k1 = ORDER[i], ORDER[i + 1]
        O, r = corner_circle(T, k0, ds[-1])
        L = T["sides"][side_between(k0, k1)]

        def g(d):
            O2, r2 = corner_circle(T, k1, d)
            return np.linalg.norm(O2 - O) - r - r2
        ds.append(brentq(g, 1e-14 * L, L - ds[-1], xtol=1e-15 * L, rtol=1e-15, maxiter=200))
    return np.array(ds)


def alpha_range(T, n=6):
    """α₁ 使得 α_i ∈ [0, π/2 − β_對邊]（切線長 d_i ≤ s − 對邊：圓不越過第三邊）。α_i = ±α₁ + 常數，所以是區間。"""
    lo, hi = -np.inf, np.inf
    zero = chain_alpha(T, 0.0, n)
    for i in range(n):
        sgn = 1 if i % 2 == 0 else -1
        top = np.pi / 2 - T["beta"][ORDER[i]]
        # 0 ≤ zero[i] + sgn α₁ ≤ top
        a, b = (-zero[i], top - zero[i]) if sgn > 0 else (zero[i] - top, zero[i])
        lo, hi = max(lo, a), min(hi, b)
    return lo, hi


def malfatti(T):
    bA, bB, bC = T["beta"]
    aA = (bB + bC - bA) / 2
    al = chain_alpha(T, aA, 3)
    return d_of_alpha(T, al)            # 在 A、B、C 的切線長


def fake_chain(T, d1, w=1.5, n=7):
    """「假」鏈：每條邊上改用 L = d₁ + w·d₂ + 2√(r₁r₂)（w = 1 才是真的相切）。
    一樣是「d₂ 是 d₁ 的嚴格遞減函數」、一樣有界——meta.ai 論證用到的性質全都成立——但 d₇ ≠ d₁。"""
    ds = [d1]
    for i in range(n - 1):
        m = side_between(ORDER[i], ORDER[i + 1])
        L, cb = T["sides"][m], np.cos(T["beta"][m])
        x = np.sqrt(ds[-1])
        y = (-cb * x + np.sqrt(max(cb * cb * x * x - w * (x * x - L), 0.0))) / w
        ds.append(max(y, 0.0) ** 2)
    return np.array(ds)


def random_triangle(rng):
    while True:
        P = rng.normal(size=(3, 2))
        if np.cross(P[1] - P[0], P[2] - P[0]) < 0:
            P = P[[0, 2, 1]]
        T = triangle(P)
        if T["ang"].min() > 0.12:
            return T


EXAMPLE = [(0.0, 0.0), (7.0, 0.0), (2.2, 4.6)]


def numbers():
    T = triangle(EXAMPLE)
    lo, hi = alpha_range(T)
    a1 = lo + 0.3 * (hi - lo)
    return dict(T=T, alpha_range=(lo, hi), a1=a1, alphas=chain_alpha(T, a1),
                d=chain_geo(T, d_of_alpha(T, a1)), malfatti=malfatti(T))


def check():
    rng = np.random.default_rng(7)
    # [1] 三角恆等式
    x, y = rng.uniform(0, 1.5, (2, 1000))
    e1 = np.abs(np.sin(x + y) ** 2 - np.sin(x) ** 2 - np.sin(y) ** 2 - 2 * np.sin(x) * np.sin(y) * np.cos(x + y)).max()
    print(f"[1] sin²(x+y) = sin²x + sin²y + 2 sin x sin y cos(x+y)：誤差 {e1:.1e}")
    assert e1 < 1e-14
    # [2] tan(A/2) tan(B/2) = (s − c)/s
    e2 = 0.0
    for _ in range(200):
        T = random_triangle(rng)
        A, B, C = T["ang"] / 2
        e2 = max(e2, abs(np.tan(A) * np.tan(B) - (T["s"] - T["c"]) / T["s"]),
                 abs(np.tan(B) * np.tan(C) - (T["s"] - T["a"]) / T["s"]))
    print(f"[2] tan(A/2) tan(B/2) = (s − c)/s：誤差 {e2:.1e}（200 個隨機三角形）")
    assert e2 < 1e-12
    # [3]–[4] 幾何（brentq）＝鏡射；第 7 個 = 第 1 個；相切
    e3 = e7 = et = 0.0
    n_ok = 0
    for _ in range(300):
        T = random_triangle(rng)
        lo, hi = alpha_range(T)
        if not hi > lo:
            continue
        n_ok += 1
        a1 = rng.uniform(lo, hi)
        dg = chain_geo(T, d_of_alpha(T, a1))
        da = d_of_alpha(T, chain_alpha(T, a1))
        e3 = max(e3, np.abs(dg - da).max() / T["s"])
        e7 = max(e7, abs(dg[6] - dg[0]) / T["s"])
        circ = [corner_circle(T, ORDER[i], dg[i]) for i in range(6)]
        for i in range(6):
            (O1, r1), (O2, r2) = circ[i], circ[(i + 1) % 6]
            et = max(et, abs(np.linalg.norm(O1 - O2) - r1 - r2) / T["s"])
    print(f"[3] 直接幾何作圖（brentq）與 α ↦ β − α 一致：相對誤差 {e3:.1e}（{n_ok} 個三角形）")
    print(f"[4] 第 7 個圓 = 第 1 個：|d₇ − d₁|/s ≤ {e7:.1e}；第 i、i+1 個（含第 6、第 1 個）相切：誤差 {et:.1e}")
    assert n_ok > 200 and e3 < 1e-11 and e7 < 1e-11 and et < 1e-11
    # [5] 一般不是週期 3；3 步映射遞減、6 步映射 = 恆等；週期 3 的點是 Malfatti 圓
    T = triangle(EXAMPLE)
    lo, hi = alpha_range(T)
    a1 = np.linspace(lo, hi, 9)[1:-1]
    d1 = d_of_alpha(T, a1)
    d4 = np.array([chain_geo(T, d, 4)[3] for d in d1])
    d7 = np.array([chain_geo(T, d, 7)[6] for d in d1])
    assert np.all(np.diff(d4) < 0) and np.abs(d7 - d1).max() < 1e-11 and np.abs(d4 - d1).max() > 1e-2
    dm = malfatti(T)
    cm = [corner_circle(T, k, dm[k]) for k in range(3)]
    em = max(abs(np.linalg.norm(cm[i][0] - cm[j][0]) - cm[i][1] - cm[j][1]) for i, j in [(0, 1), (1, 2), (2, 0)])
    # 文獻的 Malfatti 半徑：r_A = r (s − r + IA − IB − IC) / (2(s − a))（IA 是內心到 A 的距離）
    I = (T["sides"][:, None] * T["P"]).sum(0) / (2 * T["s"])
    dI = np.linalg.norm(T["P"] - I, axis=1)
    rlit = T["r"] * (T["s"] - T["r"] + 2 * dI - dI.sum()) / (2 * (T["s"] - T["sides"]))
    rm = np.array([c[1] for c in cm])
    print(f"[5] 例子三角形：d₄ ≠ d₁（差到 {np.abs(d4 - d1).max():.3f}），d₁ ↦ d₄ 遞減，d₁ ↦ d₇ 是恆等（誤差 {np.abs(d7 - d1).max():.1e}）")
    print(f"    α_A = (β_b + β_c − β_a)/2 是 3 步的不動點：三個圓兩兩相切（誤差 {em:.1e}），"
          f"半徑和 Malfatti 公式一致（誤差 {np.abs(rm - rlit).max():.1e}）")
    assert em < 1e-12 and np.abs(rm - rlit).max() < 1e-12
    # [6] 假鏈：遞增、有界，卻不是恆等；迭代收斂到不動點
    dd = d_of_alpha(T, np.linspace(lo, hi, 7))
    f6 = np.array([fake_chain(T, d)[6] for d in dd])
    x0 = dd[0]
    xs = [x0]
    for _ in range(80):
        xs.append(fake_chain(T, xs[-1])[6])
    print(f"[6] 假鏈（邊長 = d₁ + 1.5 d₂ + 2√(r₁r₂)）：d₁ ↦ d₇ 遞增、有界，但 max |d₇ − d₁| = {np.abs(f6 - dd).max():.3f}；"
          f"從 d₁ = {x0:.4f} 一直迭代：{xs[1]:.4f}, {xs[2]:.4f}, … → {xs[-1]:.6f}（單調收斂到不動點，沒有矛盾）")
    assert np.all(np.diff(f6) > 0) and np.abs(f6 - dd).max() > 0.5 and abs(xs[-1] - xs[-2]) < 1e-9 and xs[1] > xs[0]
    print("    ⇒ 「d₇ 是 d₁ 的遞增函數＋半徑有界」推不出 d₇ = d₁；要用到 (1) 的具體形狀（每一步是鏡射）")
    print("\nsix_circles：全部驗證通過")


if __name__ == "__main__":
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    check()
