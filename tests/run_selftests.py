"""
run_selftests.py —— 檢查 combkit 是否正常

    python tests/run_selftests.py           純 Python 部分：counting、tableaux 的自我測試，tikz 能產生圖
    python tests/run_selftests.py --draw    另外載入 combkit.draw 的每個模組（需要 ManimGL）

會自動找出 combkit/ 裡所有有 `if __name__ == "__main__":` 自我測試的模組，以及 combkit/draw/ 的所有模組，
所以新加入的模組不用改這個檔案；只有想檢查輸出裡某句話時，才在 EXPECT 加一行。
"""
import importlib
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONPATH=str(ROOT))
EXPECT = {
    "combkit.film_kit": ["film_kit check ok"],
    "combkit.pulsating_subs": ["pam_subs.check 通過"],
    "combkit.voice": ["voice check: OK"],
    "combkit.sprite_stack": ["sprite_stack 全部驗證通過"],
    "combkit.mobius_angel": ["mobius_angel 全部驗證通過"],
    "combkit.galton_watson": ["galton_watson check:", "Sage 對照 14 項"],
    "combkit.threshold_sde": ["threshold_sde check:", "Sage 對照 20 項"],
    "combkit.weird_beamer": ["weird_beamer：9 項檢查通過"],
    "combkit.lattice_levy": ["lattice_levy：跳躍分布、特徵函數、u_t、更新方程、回家機率、Monte Carlo、Sage 對照 全部驗證通過"],
    "combkit.sa_levy": ["sa_levy：精確值、篩選法、pivot、兩鏈接合、平均場平台 全部驗證通過"],
    "combkit.cartpole": ["cartpole 全部驗證通過"],
    "combkit.permuto_ham": ["permuto_ham 全部驗證通過"],
    "combkit.soft_photon": ["soft_photon 全部驗證通過"],
    "combkit.impact_pendulum": ["impact_pendulum 全部驗證通過"],
    "combkit.attractor3d": ["attractor3d 全部驗證通過"],
    "combkit.lever_spring": ["lever_spring 全部驗證通過"],
    "combkit.counting": ["全部一致", "Raney 公式證明的每一步都通過", "卡塔蘭基礎模組：所有物件的數目與一一對應都通過",
                         "MIT 補充模組：所有計數與一一對應都通過"],
    "combkit.raney": ["Raney (1960)：字、循環引理、L(n;a)、L*、Lagrange 反演、第 6–7 節全部驗證通過",
                      "Raney 引理（整數序列）、加強版、出棧、摸牌全部驗證通過",
                      "實數序列的 Raney 引理（Neylon）"],
    "combkit.raney_examples": ["Raney 例題產生器：均勻性、隨機不交叉分法、運算式、例題集全部通過"],
    "combkit.walk1d": ["walk1d（第 1 章）：計數、動差、Stirling、高斯近似、遞迴、傅立葉、生成函數、最陡下降全部驗證通過"],
    "combkit.walk_gf": ["walk_gf（第 2 章）：Legendre、統計力學、格子計數、傅立葉、高斯極限、普適性、Cauchy、擴散、補充 1–3 全部驗證通過"],
    "combkit.walk_rec": ["walk_rec（第 3 章）：到訪次數、一維／二維／三維的回家、Watson 積分、足跡全部驗證通過"],
    "combkit.walk_bc": ["walk_bc（第 4 章）：反射原理、兩牆之間、球與立方體、穩定態、點源與鏡像、吸收球、Berg–Purcell 全部驗證通過"],
    "combkit.walk_var": ["walk_var（第 5 章）：偏向漫步、有慣性的漫步、電報方程、二三維的跑與轉、連續時間漫步全部驗證通過"],
    "combkit.walk_shape": ["walk_shape（第 6 章）：迴轉半徑張量、Kramers 恆等式、非球度、無限多維的樓梯、Wick 配對、1/d 展開、Fixman 分布全部驗證通過"],
    "combkit.walk_saw": ["walk_saw（第 7 章）：路徑和的切段、高斯摺積、自迴避漫步的精確列舉、1−f 展開（排容）、弧線圖與 Dyson 方程、冪次數算、平均場、Flory 指數全部驗證通過"],
    "combkit.walk_scale": ["walk_scale（第 8 章）：長尾巴步伐的 χ(q) 與寬度 N^(1/y)、尾巴 r^(−5+δ) 與換變數、生成函數的標度塌縮與實空間 ξ、最陡下降與 Fisher 指數、γ = (2−η)ν 與比值法、重新標度與上臨界維度 4、Flory 指數全部驗證通過"],
    "combkit.walk_crit": ["walk_crit（第 9 章）：平均場與 Onsager 的 β、小 Ising 的精確列舉與 Metropolis 翻轉時間、一維 Ising 的 G、ξ、χ、標度律與 Widom 形式、Landau 雙井與 (9.34)、(z_c−z)^(−s) 的係數與 ⟨R²⟩ ∝ N^(2ν)、輔助場與高斯積分、Wick、Trotter、相交權重與 n → 0 的自迴避全部驗證通過"],
    "combkit.walk_cond": ["walk_cond（第 10 章）：環面上的自迴避列舉（三種算法、與無限平面並排）、平均場積分與 n → 0、註 3 的對照、自旋波矩陣的特徵值與逆矩陣、牆邊的 tanh、相關洞的 Coulomb 形與 Ewald 常數、erfc 形的步數、Redner–Reynolds 的 ρ 與指數全部驗證通過"],
    "combkit.walk_rg": ["walk_rg（第 11 章）：Koch 曲線與 Cantor 集的質量－半徑＝盒子計數＝複本公式、普通漫步與自迴避的碎形維度、Landau 與 Gaussian 的標度塌縮、一維 Gaussian 鏈的抽格（完成平方＝數值積分、環的行列式）、一維 Ising 的抽格（暴力＝轉移矩陣＝連乘）、x 的遞迴與 ξ、動量殼與連續流（解析＝數值）、(11.87) 的驗證、線性化與指數公式（Fraction＝Widom）全部驗證通過"],
    "combkit.walk_eps": ["walk_eps（第 12 章）：兩變數玩具（閉式＝數值積分＝擬合）、殼層體積（指數＝線性＝格點計數）、重新標度、配對列舉＝組合公式（(12:S-4)(12:S-6)、f₃ = 6）、連結叢集（四種算法、三變數 det＝求積＝環的和）、O(n) 縮併 2n+4 與 4(n+8)、不動點（Fraction＝fsolve）、線性化（閉式＝numpy＝差分＝流的時間）、u(ℓ) 與 t(ℓ)（解析＝數值）、ν 的一階公式與 Flory 展開、(12.86)＝(12.39)、冪次數算（Fraction＝數值積分）、全書回顧的數字全部驗證通過"],
    "combkit.sym_mat": ["sym_mat（第 1 章）：分析器與 Axiom 4（密度矩陣＝振幅求和）、么正性、bra/ket 與換基底、兩態拍頻（閉式＝投影算符＝expm＝ODE）、久期方程與 Hamilton–Cayley、投影算符（精確）、M⁵⁰／√M／e^Mt（譜分解＝直接）、最小方程、對易矩陣、伴隨矩陣、散射與密度矩陣、耦合振子（解析＝數值）、d/dx 與 δ 序列、預解式圍道積分＝投影算符、習題 1.1.1–1.2.8 全部核對通過"],
    "combkit.sym_abel": ["sym_abel（第 2 章）：D₂／C_n 群表與公理（含「不是群」的表）", "習題 2.3.3–2.12.3 全部核對通過"],
    "combkit.sym_nonabel": ["sym_nonabel（第 3 章）：C3v／D3／D4／C4v／D6／D3h／D3d／D2h／D4h／Q 的乘法表", "習題 3.1.1–3.5.6 全部核對通過"],
    "combkit.sym_oct": ["sym_oct（第 4 章）：O／Oh／Td／T／Th 由轉動矩陣產生", "習題 4.1.1–4.4.2 全部核對通過"],
    "combkit.harter_demos_selftest": ["harter_demos（Harter 全書演示庫，第 1–8 章）：236 個演示全部核對通過"],
    "combkit.at_cells": ["at_cells：胞腔運算與 χ", "全部驗證通過"],
    "combkit.at_pi1": ["at_pi1：", "全部驗證通過"],
    "combkit.at_homology": ["at_homology：", "全部驗證通過"],
    "combkit.at_cohomology": ["at_cohomology：", "全部驗證通過"],
    "combkit.at_homotopy": ["at_homotopy：", "全部驗證通過"],
    "combkit.at_stable": ["at_stable：", "全部驗證通過"],
    "combkit.at_cohomology_x": ["at_cohomology_x：", "全部驗證通過"],
    "combkit.at_appendix": ["at_appendix：", "全部驗證通過"],
    "combkit.hatcher_demos_selftest": ["hatcher_demos（Hatcher 演示庫，第 0–4 章＋附錄）：373 個演示全部核對通過"],
    "combkit.ring_ovm": ["ring_ovm：全部驗證通過"],
    "combkit.ring_barcode": ["ring_barcode：全部驗證通過"],
    "combkit.dde_core": ["dde_core：全部驗證通過"],
    "combkit.milling_core": ["milling_core：全部驗證通過"],
    "combkit.cs_core": ["cs_core：全部驗證通過"],
    "combkit.tu_core": ["tu_core：§1–§7 的數學全部驗證通過"],
    "combkit.tu_ch3": ["tu_ch3：§8–§14 的數學全部驗證通過"],
    "combkit.tu_ch4": ["tu_ch4：§15–§16 的數學全部驗證通過"],
    "combkit.tu_ch5": ["tu_ch5：§17–§20 的數學全部驗證通過"],
    "combkit.tu_ch6": ["tu_ch6：§21–§23 的數學全部驗證通過"],
    "combkit.tu_ch7": ["tu_ch7：§24–§29 的數學全部驗證通過"],
    "combkit.tu_appx": ["tu_appx：附錄 A–E 的數學全部驗證通過"],
    "combkit.ds_core": ["ds_core 全部驗證通過"],
    "combkit.ds_ode": ["ds_ode 全部驗證通過"],
    "combkit.ds_planar": ["ds_planar 全部驗證通過"],
    "combkit.ds_species": ["ds_species 全部驗證通過"],
    "combkit.ds_limit": ["ds_limit 全部驗證通過"],
    "combkit.ds_hamilton": ["ds_hamilton 全部驗證通過"],
    "combkit.ds_bifur": ["ds_bifur 全部驗證通過"],
    "combkit.ds_chaos": ["ds_chaos 全部驗證通過"],
    "combkit.ds_poincare": ["ds_poincare 全部驗證通過"],
    "combkit.ds_lcbif": ["ds_lcbif 全部驗證通過"],
    "combkit.ds_hilbert": ["ds_hilbert 全部驗證通過"],
    "combkit.ds_delay": ["ds_delay 全部驗證通過"],
    "combkit.ds_maps": ["ds_maps 全部驗證通過"],
    "combkit.ds_apps": ["ds_apps 全部驗證通過"],
    "combkit.ds_image": ["ds_image 全部驗證通過"],
    "combkit.ds_control": ["ds_control 全部驗證通過"],
    "combkit.ds_neural": ["ds_neural 全部驗證通過"],
    "combkit.ds_oscill": ["ds_oscill 全部驗證通過"],
    "combkit.symosc": ["symosc：D3 約化與拍、破缺到 C3／C2、Q8 的左右標籤與四元數型全部驗證通過"],
    "combkit.sym_rot": ["sym_rot（第 5 章）：O3／O2 與 D∞h、Euler ↔ Darboux ↔ 四元數", "習題 5.1.1–5.6.2 全部核對通過"],
    "combkit.sym_prod": ["sym_prod（第 6 章）：八面體上兩粒子的外積群與對角子群", "習題 6.1–6.6 全部核對通過"],
    "combkit.sym_coup": ["sym_coup（第 7 章）：R3 耦合係數", "混成與 Hückel 全部核對通過"],
    "combkit.sym_dyn": ["sym_dyn（第 8 章）：包絡與 Legendre", "Jaynes–Cummings 與 Mollow 全部核對通過"],
    "combkit.young_extras": ["young_extras（youngart 桌布）：patience、滑動路徑、擠壓路徑、影子線、快速 R-S-K、pipe 水管、雙曲面直線、Bézout 交點全部驗證通過"],
    "combkit.smash": ["smash：有基點的有限集合（大小、交換、結合、單位、伴隨）、I²/∂I² → S²、基點的影響、胞腔、Künneth 全部驗證通過"],
    "combkit.hopf": ["hopf.py 全部驗證通過"],
    "combkit.apostol_forms": ["apostol_forms：Sage 對照 11 項一致", "apostol_forms：全部驗證通過"],
    "combkit.topo_forms": ["topo_forms：Sage 對照 15 項一致", "topo_forms：全部驗證通過"],
    "combkit.limit_forms": ["limit_forms：Sage 對照 19 項一致", "limit_forms：全部驗證通過"],
    "combkit.deriv_forms": ["deriv_forms：Sage 對照 19 項一致", "deriv_forms：全部驗證通過"],
    "combkit.bv_forms": ["bv_forms：Sage 對照 20 項一致", "bv_forms：全部驗證通過"],
    "combkit.derivatives": ["全部驗證通過（含 Sage 對照）"],
    "combkit.bounded_variation": ["全部驗證通過（含 Sage 對照）"],
    "combkit.riemann_stieltjes": ["全部驗證通過（含 Sage 對照）"],
    "combkit.infinite_series": ["全部驗證通過（含 Sage 對照）"],
    "combkit.function_sequences": ["全部驗證通過（含 Sage 對照）"],
    "combkit.lebesgue_integral": ["全部驗證通過（含 Sage 對照）"],
    "combkit.fourier_series": ["全部驗證通過（含 Sage 對照）"],
    "combkit.multivariable_calculus": ["全部驗證通過（含 Sage 對照）"],
    "combkit.implicit_extremum": ["全部驗證通過（含 Sage 對照）"],
    "combkit.gillis_turn": ["項檢查", "全部驗證通過"],
    "combkit.gillis_bias": ["gillis56 check：", "項通過"],
    "combkit.wedge_sum": ["wedge：", "項全部驗證通過"],
    "combkit.perm_hedron": ["perm_hedron：頂點、邊、面＝有序分割", "（已和 Sage 對照）"],
    "combkit.heap_perm": ["heap_perm：遞迴＝非遞迴", "（已和 Sage 對照）"],
    "combkit.fy_shuffle": ["fy_shuffle：紙筆兩例", "（已和 Sage 對照）"],
    "combkit.hamilton": ["hamilton：K_n 的圈數", "（已和 Sage 對照）"],
    "combkit.sjt": ["sjt：遞迴＝貪心＝Johnson＝Even、Hamilton 圈、編號、逆序向量＝反射 Gray 碼、排列多面體、敲鐘、粒子、Heap 全部驗證通過"],
    "combkit.tableaux": ["Fulton 第 1 章：插入、乘積、jeu de taquin 全部驗證通過",
                         "Fulton 第 2–4 章：Knuth 等價、L(w,k)、R-S-K、矩陣球全部驗證通過",
                         "Fulton 第 5–6 章：Littlewood–Richardson 規則、對稱函數全部驗證通過"],
}
PURE = sorted(f"combkit.{f.stem}" for f in (ROOT / "combkit").glob("*.py")
              if '__name__ == "__main__"' in f.read_text(encoding="utf-8"))
bad = 0
for mod in PURE:
    needles = EXPECT.get(mod, [])
    r = subprocess.run([sys.executable, "-m", mod], cwd=ROOT, env=env, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    ok = r.returncode == 0 and all(n in r.stdout for n in needles)
    print(f"[{'OK' if ok else 'FAIL'}] python -m {mod}")
    bad += not ok

sys.path.insert(0, str(ROOT))
from combkit.counting import binary_trees, tree_to_triangulation  # noqa: E402
from combkit.tikz import picture, place, tri_prims  # noqa: E402

tex = picture(place(tri_prims(5, tree_to_triangulation(binary_trees(3)[0], 0, 4), 0.6), 0, 0))
ok = tex.startswith(r"\begin{tikzpicture}") and tex.rstrip().endswith(r"\end{tikzpicture}")
print(f"[{'OK' if ok else 'FAIL'}] combkit.tikz")
bad += not ok

# 雨世界調色盤（draw 模組，需要 manimlib；check() 驗證對比度與取色）
r = subprocess.run([sys.executable, "-m", "combkit.draw.rain_pal"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "rain_pal check: 20 palettes OK" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.rain_pal")
bad += not ok

# 對話氣泡無限嵌套（draw 模組，只用 numpy/scipy/Pillow；check() 驗證循環首尾一致、固定點）
r = subprocess.run([sys.executable, "-m", "combkit.draw.bubble_droste"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "bubble_droste check: OK" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.bubble_droste")
bad += not ok

# 龐克調色盤（draw 模組，需要 manimlib；check() 驗證對比度、每個顏色都有名稱）
r = subprocess.run([sys.executable, "-m", "combkit.draw.punk_pal"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "punk_pal check: 6 palettes OK" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.punk_pal")
bad += not ok

# 100 種轉場（draw 模組，需要 manimlib；check() 驗證清單與幾何小函數）
r = subprocess.run([sys.executable, "-m", "combkit.draw.transitions"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "transitions：100 種轉場（10 類 × 10），清單與幾何小函數檢查通過" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.transitions")
bad += not ok

# 國旗調色盤（draw 模組，需要 manimlib；check() 驗證對比度、每個官方色都用到）
r = subprocess.run([sys.executable, "-m", "combkit.draw.flag_pal"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "flag_pal check: 6 palettes OK" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.flag_pal")
bad += not ok

# BanG Dream 調色盤（draw 模組，需要 manimlib；check() 驗證對比度、每個色碼都用到）
r = subprocess.run([sys.executable, "-m", "combkit.draw.bang_dream_pal"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "bang_dream_pal check: 40 palettes OK" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.bang_dream_pal")
bad += not ok

# 配色卡調色盤（draw 模組，需要 manimlib；check() 驗證對比度、卡上每個顏色都用到）
r = subprocess.run([sys.executable, "-m", "combkit.draw.swatch_pal"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "swatch_pal check: 30 palettes OK" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.swatch_pal")
bad += not ok

# 古早幻燈片風格（draw 模組，需要 manimlib；check() 驗證每個調色盤都對到暗底角色、透視投影、錄影帶濾鏡）
r = subprocess.run([sys.executable, "-m", "combkit.draw.retro_slide"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "retro_slide check:" in r.stdout and "OK" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.retro_slide")
bad += not ok

# Portal 2 調色盤（draw 模組，需要 manimlib；check() 驗證對比度與取色）
r = subprocess.run([sys.executable, "-m", "combkit.draw.p2_pal"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "p2_pal check: 8 palettes OK" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.p2_pal")
bad += not ok

# 黑山調色盤（draw 模組，需要 manimlib；check() 驗證對比度、取色與 77 張地圖）
r = subprocess.run([sys.executable, "-m", "combkit.draw.bm_pal"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "bm_pal check: 19 palettes OK" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.bm_pal")
bad += not ok

# 空洞騎士調色盤（draw 模組，需要 manimlib；check() 驗證對比度與取色）
r = subprocess.run([sys.executable, "-m", "combkit.draw.hk_pal"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "hk_pal check: 19 palettes OK" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.hk_pal")
bad += not ok

# 吉祥物八面君（draw 模組，需要 manimlib；check() 驗證身體的多面體）
r = subprocess.run([sys.executable, "-m", "combkit.draw.hachimen"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "hachimen check: f = (24, 36, 14)" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.hachimen")
bad += not ok

# 會拍翅的魟魚（draw 模組，需要 manimlib；check() 驗證網格與拍翅波）
r = subprocess.run([sys.executable, "-m", "combkit.draw.manta"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "manta check:" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.manta")
bad += not ok

# 新字型測試的資料（純 Python；沒裝字型時只驗數學）
r = subprocess.run([sys.executable, "-m", "combkit.font_forms"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "font_forms check ok" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.font_forms")
bad += not ok

# 後室桌布的程序生成（純 Python＋numpy）
r = subprocess.run([sys.executable, "-m", "combkit.back_forms"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "back_forms check ok" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.back_forms")
bad += not ok

# 後室循環 GIF（Pillow；斷言 t = 0 與 t = 1 的畫面相同；沒裝字型時跳過）
r = subprocess.run([sys.executable, "-m", "combkit.back_gif", "--check"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "back_gif check ok" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.back_gif --check")
bad += not ok

# 後室第三批（Pillow 4K＋GIF；斷言循環無縫、字都在字型裡、圖數據和 SageMath 一致；沒裝字型時跳過）
r = subprocess.run([sys.executable, "-m", "combkit.back_more"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "back_more check ok" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.back_more")
bad += not ok

# 後室 Level 0–9 合成影片（只檢查時間表：小節線、事件對拍、音效檔的起音；沒裝字型時跳過）
r = subprocess.run([sys.executable, "-m", "combkit.back_film"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "back_film check ok" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.back_film")
bad += not ok

# 同一支影片的 YouTube 字幕（只檢查：句子不重疊、照時間順序）
r = subprocess.run([sys.executable, "-m", "combkit.back_srt"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "back_srt check ok" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.back_srt")
bad += not ok

# 團員剪影的文字畫（Pillow；沒有剪影素材或字型時略過）
r = subprocess.run([sys.executable, "-m", "combkit.sil_text"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "sil_text check ok" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.sil_text")
bad += not ok

# 團員剪影的文字畫（Pillow；沒有剪影素材或字型時略過）
r = subprocess.run([sys.executable, "-m", "combkit.sil_gif"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "sil_gif check ok" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.sil_gif")
bad += not ok

# 團員剪影的去背版 GIF（Pillow；沒有剪影素材或字型時略過）
r = subprocess.run([sys.executable, "-m", "combkit.sil_bare"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "sil_bare check ok" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.sil_bare")
bad += not ok

# 球形兔子（draw 模組，需要 manimlib；check() 驗證網格與花紋）
r = subprocess.run([sys.executable, "-m", "combkit.draw.bunny"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "bunny check:" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.bunny")
bad += not ok

# sprite stacking 的 ManimGL 物件（draw 模組，需要 manimlib 與 av；check() 驗證轉盤 GIF）
r = subprocess.run([sys.executable, "-m", "combkit.draw.sprite_stack_draw"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "sprite_stack_draw check:" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.sprite_stack_draw")
bad += not ok

# Motion Prompt 效果（draw 模組；check() 驗規格數值）
r = subprocess.run([sys.executable, "-m", "combkit.draw.motion_fx"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "motion_fx check:" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.motion_fx")
bad += not ok

# VHS 外觀（draw 模組；check() 驗雜訊 GIF、OSD、聲音、收音機濾波）
r = subprocess.run([sys.executable, "-m", "combkit.draw.vhs_fx"], cwd=ROOT, env=env, capture_output=True, text=True,
                   encoding="utf-8", errors="replace")
ok = r.returncode == 0 and "vhs_fx check:" in r.stdout and "摩斯電碼" in r.stdout
print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.vhs_fx")
bad += not ok

# 閃電哏圖合成、現成圖片當角色（draw 模組；check() 驗數值）
for mod, mark in (("storm_fx", "storm_fx check:"), ("sprite_kit", "sprite_kit check:"), ("plate_mix", "plate_mix check:"), ("kitsch_fx", "kitsch_fx check:"), ("weird_fx", "weird_fx check:"), ("weird_lesson", "weird_lesson check:"), ("weird_sound", "weird_sound check:"), ("weird_film", "weird_film check:")):
    r = subprocess.run([sys.executable, "-m", f"combkit.draw.{mod}"], cwd=ROOT, env=env, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    ok = r.returncode == 0 and mark in r.stdout
    print(f"[{'OK' if ok else 'FAIL'}] python -m combkit.draw.{mod}")
    bad += not ok

if "--draw" in sys.argv:
    sys.argv = sys.argv[:1]                       # manimlib 在 import 時會解析命令列
    for name in sorted(f.stem for f in (ROOT / "combkit" / "draw").glob("*.py") if f.stem != "__init__"):
        try:
            importlib.import_module(f"combkit.draw.{name}")
            print(f"[OK] import combkit.draw.{name}")
        except Exception as err:                  # noqa: BLE001
            print(f"[FAIL] import combkit.draw.{name}: {err}")
            bad += 1

print("全部通過" if not bad else f"{bad} 項失敗")
sys.exit(1 if bad else 0)
