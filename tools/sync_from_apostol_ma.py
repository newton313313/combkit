"""
sync_from_apostol_ma.py —— 把 apostol_ma 專案（Apostol《Mathematical Analysis》2e）的數學與畫圖模組同步進 combkit

（在 manim\\projects\\combkit\\ 裡執行：python tools/sync_from_apostol_ma.py）
    apostol_ma\\codes\\utils\\ma_numbers.py              → combkit\\real_complex.py（書前＋第 1 章：記分板、整數、無理數、上確界、小數、不等式、複數、無窮遠點）
    apostol_ma\\codes\\sage_check\\ma_numbers_sage.json  → combkit\\data\\real_complex_sage.json（SageMath 10.9 的對照結果）
    apostol_ma\\codes\\utils\\ma_draw.py                 → combkit\\draw\\real_complex_draw.py（記分板、數線放大鏡、歐幾里得矩形、e^z 帶子、Riemann 球、相依圖）
    apostol_ma\\codes\\utils\\ma_sets.py                 → combkit\\set_notions.py（第 2 章：有序對、關係與函數、集合代數、可數與不可數）
    apostol_ma\\codes\\sage_check\\ma_sets_sage.json     → combkit\\data\\set_notions_sage.json
    apostol_ma\\codes\\utils\\ma_sets_draw.py            → combkit\\draw\\set_notions_draw.py（定義階梯、可數性記分板、Venn、格點、對角線表）
    apostol_ma\\codes\\utils\\ma_topo.py                 → combkit\\point_topology.py（第 3 章：範數、區間代數、開閉、聚點、二分法、Cantor 集、有理球、覆蓋、度量）
    apostol_ma\\codes\\sage_check\\ma_topo_sage.json     → combkit\\data\\point_topology_sage.json
    apostol_ma\\codes\\utils\\ma_topo_draw.py            → combkit\\draw\\point_topology_draw.py（拓撲記分板、球探針、二分法、傘、Cantor 條、有理球、度量的球）
    apostol_ma\\codes\\utils\\ma_limits.py               → combkit\\limits_continuity.py（第 4 章：數列與 Cauchy、函數極限、逆像、緊集上的極值、Bolzano、連通、均勻連續、收縮、不連續）
    apostol_ma\\codes\\sage_check\\ma_limits_sage.json   → combkit\\data\\limits_continuity_sage.json
    apostol_ma\\codes\\utils\\ma_limits_draw.py          → combkit\\draw\\limits_continuity_draw.py（ε–δ 遊戲台、數列尾巴、保持記分板、逆像、蛛網圖、正弦曲線、跳躍函數）
    apostol_ma\\codes\\utils\\ma_deriv.py                → combkit\\derivatives.py（第 5 章：差商與 f*、四則與連鎖律、單側導數、極值與 Rolle、均值、Darboux、Taylor、偏導與 Cauchy–Riemann）
    apostol_ma\\codes\\sage_check\\ma_deriv_sage.json    → combkit\\data\\derivatives_sage.json
    apostol_ma\\codes\\utils\\ma_deriv_draw.py           → combkit\\draw\\derivatives_draw.py（割線放大鏡、放大框、可微記分板、參數曲線的切線）
    apostol_ma\\codes\\utils\\ma_bv.py                   → combkit\\bounded_variation.py（第 6 章：單調函數的跳躍、有界變差、總變差、Jordan 分解、可求長曲線、弧長參數）
    apostol_ma\\codes\\sage_check\\ma_bv_sage.json       → combkit\\data\\bounded_variation_sage.json
    apostol_ma\\codes\\utils\\ma_bv_draw.py              → combkit\\draw\\bounded_variation_draw.py（變差計、跳躍的圖、有界變差記分板、平面路徑與內接折線、參數數線）
    apostol_ma\\codes\\utils\\ma_rs.py                   → combkit\\riemann_stieltjes.py（第 7 章：RS 和、分部積分、階梯積分子、Euler 求和、上下積分、存在性、均值與基本定理、參數、Lebesgue 準則）
    apostol_ma\\codes\\sage_check\\ma_rs_sage.json       → combkit\\data\\riemann_stieltjes_sage.json
    apostol_ma\\codes\\utils\\ma_rs_draw.py              → combkit\\draw\\riemann_stieltjes_draw.py（α 尺、數值刻度、積分存在嗎記分板、鋸齒、有理點、覆蓋、Cantor 條）
    apostol_ma\\codes\\utils\\ma_series.py               → combkit\\infinite_series.py（第 8 章：上下極限、部分和與括號、交錯與絕對收斂、比較與積分判別法、比值與根值、Dirichlet 與 Abel、重排、二重級數、級數相乘與 Cesàro、無窮乘積與 Euler 乘積）
    apostol_ma\\codes\\sage_check\\ma_series_sage.json   → combkit\\data\\infinite_series_sage.json
    apostol_ma\\codes\\utils\\ma_series_draw.py          → combkit\\draw\\infinite_series_draw.py（部分和軌跡、收斂嗎記分板、二重格子、單位圓上的部分和、積分判別法的長條、重排的數線）
    apostol_ma\\codes\\utils\\ma_funcseq.py              → combkit\\function_sequences.py（第 9 章：逐點與均勻收斂、M 判別法與空間填充曲線、逐項積分與微分、均方收斂、冪級數、Taylor 與 Bernstein、二項級數、Abel 與 Tauber）
    apostol_ma\\codes\\sage_check\\ma_funcseq_sage.json  → combkit\\data\\function_sequences_sage.json
    apostol_ma\\codes\\utils\\ma_funcseq_draw.py         → combkit\\draw\\function_sequences_draw.py（ε 管子、交換極限嗎記分板、收斂圓盤、Schoenberg 曲線、打字機、尖峰）
    apostol_ma\\codes\\utils\\ma_lebesgue.py             → combkit\\lebesgue_integral.py（第 10 章：階梯與上函數、L(I)、Levi、控制收斂、瑕積分、Gamma 與 zeta、積分號下微分、交換次序、可測集、L² 與 Riesz–Fischer）
    apostol_ma\\codes\\sage_check\\ma_lebesgue_sage.json → combkit\\data\\lebesgue_integral_sage.json
    apostol_ma\\codes\\utils\\ma_lebesgue_draw.py        → combkit\\draw\\lebesgue_integral_draw.py（階梯梯子、可積嗎記分板、控制帶、正負部、Cantor 線、覆蓋）
    apostol_ma\\codes\\utils\\ma_fourier.py              → combkit\\fourier_series.py（第 11 章：正交系與最佳逼近、Bessel 與 Parseval、Riemann–Lebesgue、Dirichlet 核、局部化、Fejér、Weierstrass、Fourier 積分、摺積、Poisson 求和）
    apostol_ma\\codes\\sage_check\\ma_fourier_sage.json  → combkit\\data\\fourier_series_sage.json
    apostol_ma\\codes\\utils\\ma_fourier_draw.py         → combkit\\draw\\fourier_series_draw.py（合成圖、頻譜條、核的圖、收斂嗎記分板、變換對）
    apostol_ma\\codes\\utils\\ma_multivar.py             → combkit\\multivariable_calculus.py（第 12 章：方向導數、方向導數與連續、全導數與梯度、Jacobian 與 Cauchy–Riemann、連鎖律、積分號下微分與均值定理、可微的充分條件與混合偏導、Taylor 公式）
    apostol_ma\\codes\\sage_check\\ma_multivar_sage.json → combkit\\data\\multivariable_calculus_sage.json
    apostol_ma\\codes\\utils\\ma_multivar_draw.py        → combkit\\draw\\multivariable_calculus_draw.py（平面：色塊圖與等高線、切片圖、網格變形、矩陣、可微嗎記分板、伸縮和路徑）
    apostol_ma\\codes\\utils\\ma_implicit.py             → combkit\\implicit_extremum.py（第 13 章：Jacobian 行列式、Jacobian 不為零的函數、反函數定理、隱函數定理、單變數與多變數的極值、二階導數判別法、Lagrange 乘數）
    apostol_ma\\codes\\sage_check\\ma_implicit_sage.json → combkit\\data\\implicit_extremum_sage.json
    apostol_ma\\codes\\utils\\ma_implicit_draw.py        → combkit\\draw\\implicit_extremum_draw.py（長方形網格與映射、Thm 13.2 的球與像、表格、分塊虛線、Lagrange 圖、二次型等高線、一維圖）
只改 Sage json 的位置與檔名、模組之間的 import；其餘逐字相同。之後各章的模組照這個樣子加進 PAIRS、DRAWS。
"""
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")
CK = Path(__file__).resolve().parents[1]
SRC = CK.parent / "apostol_ma" / "codes"
PAIRS = [("utils/ma_numbers.py", "combkit/real_complex.py", "ma_numbers", "real_complex"),
         ("utils/ma_sets.py", "combkit/set_notions.py", "ma_sets", "set_notions"),
         ("utils/ma_topo.py", "combkit/point_topology.py", "ma_topo", "point_topology"),
         ("utils/ma_limits.py", "combkit/limits_continuity.py", "ma_limits", "limits_continuity"),
         ("utils/ma_deriv.py", "combkit/derivatives.py", "ma_deriv", "derivatives"),
         ("utils/ma_bv.py", "combkit/bounded_variation.py", "ma_bv", "bounded_variation"),
         ("utils/ma_rs.py", "combkit/riemann_stieltjes.py", "ma_rs", "riemann_stieltjes"),
         ("utils/ma_series.py", "combkit/infinite_series.py", "ma_series", "infinite_series"),
         ("utils/ma_funcseq.py", "combkit/function_sequences.py", "ma_funcseq", "function_sequences"),
         ("utils/ma_lebesgue.py", "combkit/lebesgue_integral.py", "ma_lebesgue", "lebesgue_integral"),
         ("utils/ma_fourier.py", "combkit/fourier_series.py", "ma_fourier", "fourier_series"),
         ("utils/ma_multivar.py", "combkit/multivariable_calculus.py", "ma_multivar", "multivariable_calculus"),
         ("utils/ma_implicit.py", "combkit/implicit_extremum.py", "ma_implicit", "implicit_extremum")]
DRAWS = [("utils/ma_draw.py", "combkit/draw/real_complex_draw.py", "ma_draw", "real_complex_draw"),
         ("utils/ma_sets_draw.py", "combkit/draw/set_notions_draw.py", "ma_sets_draw", "set_notions_draw"),
         ("utils/ma_topo_draw.py", "combkit/draw/point_topology_draw.py", "ma_topo_draw", "point_topology_draw"),
         ("utils/ma_limits_draw.py", "combkit/draw/limits_continuity_draw.py", "ma_limits_draw", "limits_continuity_draw"),
         ("utils/ma_deriv_draw.py", "combkit/draw/derivatives_draw.py", "ma_deriv_draw", "derivatives_draw"),
         ("utils/ma_bv_draw.py", "combkit/draw/bounded_variation_draw.py", "ma_bv_draw", "bounded_variation_draw"),
         ("utils/ma_rs_draw.py", "combkit/draw/riemann_stieltjes_draw.py", "ma_rs_draw", "riemann_stieltjes_draw"),
         ("utils/ma_series_draw.py", "combkit/draw/infinite_series_draw.py", "ma_series_draw", "infinite_series_draw"),
         ("utils/ma_funcseq_draw.py", "combkit/draw/function_sequences_draw.py", "ma_funcseq_draw", "function_sequences_draw"),
         ("utils/ma_lebesgue_draw.py", "combkit/draw/lebesgue_integral_draw.py", "ma_lebesgue_draw", "lebesgue_integral_draw"),
         ("utils/ma_fourier_draw.py", "combkit/draw/fourier_series_draw.py", "ma_fourier_draw", "fourier_series_draw"),
         ("utils/ma_multivar_draw.py", "combkit/draw/multivariable_calculus_draw.py", "ma_multivar_draw", "multivariable_calculus_draw"),
         ("utils/ma_implicit_draw.py", "combkit/draw/implicit_extremum_draw.py", "ma_implicit_draw", "implicit_extremum_draw")]


def import_reps():
    """所有 `from utils import X as` 都換成 combkit 的名字（數學模組在 combkit，畫圖模組在 combkit.draw）。"""
    reps = [(f"from utils import {o} as", f"from combkit import {n} as") for _, _, o, n in PAIRS]
    reps += [(f"from utils import {o} as", f"from combkit.draw import {n} as") for _, _, o, n in DRAWS]
    return reps


for src, dst, old, new in PAIRS:
    s = (SRC / src).read_bytes().decode("utf-8")
    must = [('SAGE_DIR = Path(__file__).resolve().parents[1] / "sage_check"', 'SAGE_DIR = Path(__file__).resolve().parent / "data"'),
            (f'"{old}_sage.json"', f'"{new}_sage.json"'),
            (f"{old}.py —— ", f"{new}.py（由 apostol_ma 的 codes\\\\utils\\\\{old}.py 同步）—— ")]
    for a, b in must:
        assert s.count(a) >= 1, a
        s = s.replace(a, b)
    for a, b in import_reps():
        s = s.replace(a, b)
    assert "from utils import" not in s, src
    (CK / dst).write_bytes(s.encode("utf-8"))
    j = SRC / "sage_check" / f"{old}_sage.json"
    (CK / "combkit" / "data" / f"{new}_sage.json").write_bytes(j.read_bytes())
    print("同步", src, "→", dst, "＋ data/" + f"{new}_sage.json")

for src, dst, old, new in DRAWS:
    s = (SRC / src).read_bytes().decode("utf-8")
    a, b = f"{old}.py —— ", f"{new}.py（由 apostol_ma 的 codes\\\\utils\\\\{old}.py 同步）—— "
    assert s.count(a) >= 1, a
    s = s.replace(a, b)
    for a, b in import_reps():
        s = s.replace(a, b)
    assert "from utils" not in s, src
    (CK / dst).write_bytes(s.encode("utf-8"))
    print("同步", src, "→", dst)
