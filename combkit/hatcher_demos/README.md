# Hatcher《Algebraic Topology》演示庫（`codes\demos\`）

（本文的相對路徑都以 `C:\mypython\manim\projects\hatcher_at\codes\` 為基準。）

A. Hatcher《Algebraic Topology》（Cambridge University Press 2002）**第 0–2 章每一個小節、第 3 章正文 3.0–3.3（第一批）與附加主題 3.A–3.H（第二批）、第 4 章正文 4.0–4.3（第一批）與附加主題 4.A–4.L（第二批）、附錄 App.1–App.8** 都備好至少兩個「演示函式」（附錄每小節至少一個），
以後做動畫、講課、出題時直接呼叫：**373 個演示、1003 項核對**，自我測試約 9 秒（含 import 約 10 秒）。演示表與分工見 `..\notes\plan_ch00.md` §10、`..\notes\plan_ch01.md` §10、`..\notes\plan_ch02.md` §10、`..\notes\plan_ch03.md` §10（第 3 章第一批）、`..\notes\plan_ch03x.md` §10（第 3 章第二批）、`..\notes\plan_ch04.md` §10（第一批）、§15（第二批）、`..\notes\plan_app.md` §10（附錄）。

| 章 | 模組 | 演示 | 核對 | 用到的數學模組 |
|---|---|---|---|---|
| 0 Some Underlying Geometric Notions | `demos\ch0.py` | 37 | 170 | `utils\at_cells.py`（`AC = load("at_cells")`） |
| 1 The Fundamental Group（含 1.A、1.B） | `demos\ch1.py` | 44 | 127 | `utils\at_pi1.py`（`AP = load("at_pi1")`）、`utils\at_cells.py`（AC） |
| 2 Homology（含 2.A、2.B、2.C） | `demos\ch2.py` | 59 | 138 | `utils\at_homology.py`（`AH = load("at_homology")`）、AP、AC |
| 3 Cohomology（正文 3.0–3.3 ＋ 附加主題 3.A–3.H） | `demos\ch3.py` | 96（50 ＋ 46） | 248（122 ＋ 126） | `utils\at_cohomology.py`（`ACo = load("at_cohomology")`）、`utils\at_cohomology_x.py`（`ACx = load("at_cohomology_x")`，第二批）、AH、AP、AC、AHt、ASt |
| 4 Homotopy Theory（正文 4.0–4.3 ＋ 附加主題 4.A–4.L） | `demos\ch4.py` | 117（66 ＋ 51） | 254（148 ＋ 106） | `utils\at_homotopy.py`（`AHt = load("at_homotopy")`）、`utils\at_stable.py`（`ASt = load("at_stable")`，第二批）、ACo、AH、AP |
| 附錄 Appendix（App.1–App.8 ＋ 習題；core 的第 9 章） | `demos\app.py` | 20 | 66 | `utils\at_appendix.py`（`AApp = load("at_appendix")`）、AC、AH、ACx |

小節分配：0.1（6 個）、0.2（5）、0.3（4）、0.4（6）、0.5（3）、0.E 習題（13：習題 1、2、13、14、15、16、18、19、21、22、24、25、29）。
第 1 章：1.0（3）、1.1（6）、1.2（6）、1.3（5）、1.A（3）、1.B（3）、1.E 習題（18：1.1.8、1.1.12、1.1.16、1.1.17、1.2.4、1.2.8、1.2.14、1.2.22、
1.3.10、1.3.12、1.3.13、1.3.18、1.3.25、1.3.33、1.A.3、1.A.8、1.B.5、1.B.6）。
第 2 章：2.0（2）、2.1（7）、2.2（11）、2.3（3）、2.A（2）、2.B（4）、2.C（4）、2.E 習題（26：2.1.2、2.1.4、2.1.5、2.1.6、2.1.7、2.1.8、2.1.9、2.1.14、2.1.17、2.1.20、2.1.24、
2.2.9、2.2.10、2.2.11、2.2.16、2.2.19、2.2.23、2.2.28、2.2.29、2.2.30、2.2.43、2.B.1、2.B.10、2.C.1、2.C.2、2.C.4）。
第 3 章：3.0（4）、3.1（5）、3.2（10）、3.3（11）、3.E 習題（20：3.1.3、3.1.6、3.1.8、3.1.10、3.2.1、3.2.3、3.2.4、3.2.5、3.2.6、3.2.7、3.2.15、3.2.18、
3.3.6、3.3.9、3.3.16、3.3.20、3.3.22、3.3.24、3.3.26、3.3.27）。
第 3 章（第二批，`..\notes\plan_ch03x.md` §10，接在第一批的習題之後、第一批的 50 個演示沒有改）：3.A（3）、3.B（4）、3.C（5）、3.D（5）、**3.EB**（5；Bockstein 同態＝書上 3.E，
因為鍵 `3.E` 已是習題）、3.F（4）、3.G（4）、3.H（4；3.H 習題 5 併在 `tree_ends`），3.E 習題再加 12 個（3.A.1、3.A.6、3.B.1、3.C.7、3.C.11、3.C.13、3.D.2、3.D.3、
3.E.1、3.F.6、3.H.1、3.H.2；題意逐題對照 `ref\ai\ch3_reader.md` 各節 Exercises 的 X 行，書頁寫成「§3.X 節末（習題 N）」）。`SECTIONS` 的 `3.E` 說明改成「§3.1–§3.3 與 3.A–3.H 的節末習題」。
第 4 章（第一批）：4.0（3）、4.1（14）、4.2（18）、4.3（9）、4.E 習題（22：4.1.1、4.1.2、4.1.5、4.1.10、4.1.12、4.1.17、4.1.20、4.2.2、4.2.3、4.2.9、4.2.10、
4.2.12、4.2.16、4.2.22、4.2.24、4.2.31、4.2.32、4.3.1、4.3.2、4.3.3、4.3.5、4.3.9）。plan §10 表上 15 個；4.1.2、4.1.10、4.1.20、4.2.9 取自 §9 的提示清單，
4.1.1、4.1.5 取自 §9 的完整解答清單，4.2.12 是原先誤標成 4.2.9 的那一題；題意已由主控者對過濃縮讀本 `ref\ai\ch4_reader.md`（4.1 習題 L108–132、4.2 習題的 X 行）。
習題的書頁寫成「§4.k 節末（習題 N）」（不寫猜的頁碼）。
第 4 章（第二批，`..\notes\plan_ch04.md` §15，接在第一批之後、第一批的 66 個演示沒有改）：4.A（4）、4.B（3）、4.C（3）、4.D（4）、**4.EF**（4；Brown 可表示性 4.E ＋ 譜 4.F 合一，
因為鍵 `4.E` 已是習題）、4.G（3）、4.H（3）、4.I（3）、4.J（3）、4.K（3）、4.L（6），4.E 習題再加 12 個（4.A.2、4.A.5、4.B.1、4.B.2、4.D.2、4.D.4、4.D.8、4.G.3、4.I.2、
4.K.4、4.L.2、4.L.5；題意逐題對照 `ref\ai\ch4_reader.md` 各節 Exercises 的 X 行，書頁寫成「§4.X 節末（習題 N）」）。`SECTIONS` 的 `4.E` 說明改成「§4.1–§4.3 與 4.A–4.L 的節末習題」。
附錄（`..\notes\plan_app.md` §10，數字見 §6；自成一章 `demos\app.py`，不接在 `ch4.py` 後面）：App.1（3）、App.2（2）、App.3（3）、App.4（1）、App.5（3）、App.6（2）、App.7（2）、App.8（2）、
App.X 習題（2：附錄習題 1、3；題意對照 `ref\ai\app_reader.md` Exercises 的 X 行，書頁寫成「p. 529（附錄習題 N）」；習題 2、4、5 是證明題，解答見導讀）。
每一小節對應哪些演示：`demos\COVERAGE.md`（`python run_demos.py --coverage` 產生）。
`demos\core.py` 的 `CHAPTERS = (0, 1, 2, 3, 4, 9)`（9 = 附錄 = `book_toc.py` 的 `"App"`）；`run_demos.py` 只跑 `demos\` 裡已經有模組（`chN.py`、`app.py`）的章
（加第 4 章時 `core.py`、`run_demos.py`、`check_env.py` 都沒有改；加附錄時改了 `core.py`、`run_demos.py`，見 §2 的「附錄」段落）。

## 1. 用法

在 `codes\` 裡：

| 目的 | 指令 |
|---|---|
| 列出全部演示（`--ch 0` 只列一章） | `python run_demos.py --list` |
| 跑一個演示（說明、數字、核對；加 `--save` 存圖到 `demos\out\ch0\`） | `python run_demos.py --run ch0.surface_Mg --save` |
| 一章全部的報告 | `python run_demos.py --ch 0 --report` |
| 自我測試（每一項核對＋每一小節都有演示），最後一行是「hatcher_demos（Hatcher 演示庫，第 0–4 章＋附錄）：373 個演示全部核對通過」 | `python run_demos.py --selftest` |
| 一章（或 `all`）每個演示的圖存成 `demos\out\chN\名稱.png`，再拼成接觸表 `demos\out\chN_gallery.png`（第 1 章約 18 秒、第 2 章約 16 秒、第 3 章約 24 秒、第 4 章約 28 秒） | `python run_demos.py --gallery 1` |
| 附錄：`--ch 9`、`--run app.dowker_points`、`--gallery 9`（或 `--gallery app`；圖在 `demos\out\app\`、接觸表 `demos\out\app_gallery.png`，約 10 秒） | `python run_demos.py --gallery 9` |
| 重寫小節 ↔ 演示對照 `demos\COVERAGE.md` | `python run_demos.py --coverage` |

在自己的程式裡（例如之後的 ManimGL 場景）：

```python
import sys; sys.path.insert(0, r"C:\mypython\manim\projects\hatcher_at\codes")
from demos import ch0
d = ch0.surface_Mg(g=3)                  # 參數都有預設值（＝書上的例子），可以換
d.ok, d.values["χ"], d.lines            # 核對是否全過、數字與陣列、中文說明
print(d.report()); d.save("mg.png")      # 文字報告、matplotlib 圖
```

combkit 的複本 `combkit.hatcher_demos`（`from combkit.hatcher_demos import ch0`，數學取 `combkit.at_cells`）由主控者執行 combkit 的
`tools\sync_from_hatcher_at.py` 產生（把這裡的 `demos\` 複製成 combkit 的 `hatcher_demos\`）；改這裡之後要再同步一次。

## 2. 架構

- `demos\core.py`：照抄 `C:\mypython\manim\projects\harter_sym\codes\demos\core.py`，只改 `CHAPTERS = (0, 1, 2, 3, 4)`（加附錄後是 `(0, 1, 2, 3, 4, 9)`，見下面「附錄」）、`load()`（先找 `utils.at_xxx`，
  找不到再找 `combkit.at_xxx`）與說明文字（Harter → Hatcher：模組說明、`demo()` 的例子、`coverage()` 的標題與相對路徑基準、「全書」→「共」）。
  內容：`@demo(section, title, pages)` 登記（`REGISTRY` 的鍵是 `"ch0.surface_Mg"`）；`Demo` 物件的 `say`／`value`／`check`／`check_true`／`plot`／`report`／`figure`／`save`；
  `same()`（數字、陣列、字串、tuple 都能比）；出圖風格（微軟雅黑：有中文也有減號 U+2212）；`selftest`、`gallery`、`coverage`。
- `demos\ch0.py`：`SECTIONS`（0.1–0.5、0.E 與書頁）＋ 37 個演示函式；模組層級的小工具以 `_` 開頭。每個演示：參數都有預設值、`d.value` 存數字、
  `d.say` 一步一行中文、至少兩項核對（其中至少一項標「第二種算法」，是獨立的算法）、一張 matplotlib 圖。數學一律走 `AC = load("at_cells")`，AC 沒有的小算法寫在本檔（§3）。
  中文術語照 `..\notes\plan_ch00.md` §0 的表；「同胚」一律寫文字。
- `demos\out\`：產生的圖與接觸表（不進 git：專案根目錄 `..\.gitignore` 有 `codes/demos/out/`）。
- `demos\ch1.py`：`SECTIONS`（1.0–1.3、1.A、1.B、1.E）＋ 44 個演示函式，規矩同 ch0；數學走 `AP = load("at_pi1")`（圖、胞腔數用 AC），AP 沒有的小算法寫在本檔（§3）。
- `demos\ch2.py`：`SECTIONS`（2.0–2.3、2.A、2.B、2.C、2.E）＋ 59 個演示函式，規矩同 ch0；數學走 `AH = load("at_homology")`（群表示、Todd–Coxeter 用 AP，χ 用 AC），AH 沒有的小算法寫在本檔（§3）。報告裡的群寫成 ℤ²⊕ℤ₂（`_g`、`_gs`），圖上用 `AH.group_tex`／`hstar_tex` 的 TeX。
- `demos\ch3.py`：`SECTIONS`（3.0–3.3、3.E、3.A–3.D、3.EB、3.F–3.H）＋ 96 個演示函式（第一批 50、第二批 46），規矩同 ch0；第一批的數學走 `ACo = load("at_cohomology")`（鏈複形、Δ-複形、胞腔複形用 AH，π₁ 的交換化用 AP，圖用 AC），
  第二批走 `ACx = load("at_cohomology_x")`（另用 AHt 的 tor／tensor／les_check、ASt 的 ext_series／unit_tangent／tensor_ranks），
  ACo／ACx 沒有的小算法寫在本檔（§3）。中文術語照 `..\notes\plan_ch03.md` §0 的表。報告裡的群寫成 ℤ²⊕ℤ₂（`_g`、`_gs`，先取不變因子），比較群的列表一律用質數冪形式（`_P`）。
- `demos\ch4.py`：`SECTIONS`（4.0–4.3、4.E、4.A–4.D、4.EF、4.G–4.L）＋ 117 個演示函式（第一批 66、第二批 51），規矩同 ch0；第一批的數學走 `AHt = load("at_homotopy")`，
  第二批走 `ASt = load("at_stable")`（上同調、UCT 用 ACo，胞腔鏈複形、張量積用 AH，字、Sanov、繞數、交叉點用 AP），AHt／ASt 沒有的小算法寫在本檔（§3）。群的寫法同 ch3（`_g`、`_gs`、`_P`），p. 339 的表用 `_pi_grid` 畫（0 灰、無限黃、有限藍）。
- `run_demos.py`：命令列入口（`--list`、`--run`、`--ch N --report`、`--selftest`、`--gallery`、`--coverage`）。selftest 的結尾把連續的章寫成「第 0–4 章」（新增一章只要放進 `demos\chN.py`，本檔不用改；加第 3、4 章時也沒有改）。
- **附錄**（`demos\app.py`）：`SECTIONS`（App.1–App.8、App.X 與書頁）＋ 20 個演示函式，規矩同 ch0；數學走 `AApp = load("at_appendix")`（胞腔數用 AC，同調用 AH，洗牌用 ACx），AApp 沒有的小算法寫在本檔（§3 最後一個表）。
  附錄在 `book_toc.py` 是第 9 章 `"App"`，模組名卻是 `app`，所以 `core.py` 加了三個小函式 `modname(n)`（9 → `"app"`、其他 → `"chN"`）、`chapter_of(mod)`（反過來）、`chapter_label(n)`（9 → 「附錄」、其他 → 「第 N 章」），
  用在 `demo()`（章號）、`Demo.report()`／`__repr__`（鍵的前綴）、`import_chapters()`（模組名）、`selftest()`（每章一行的名字）、`gallery()`（`demos\out\app\`、`app_gallery.png`）、`coverage()`（`## 附錄（demos/app.py，…）`）；
  `run_demos.py` 的 `AVAILABLE` 改用 `core.modname`、`--run` 用 `core.chapter_of`、`--gallery` 多收 `app`、`_chs_text` 把 9 拿出來接「＋附錄」（`(0,1,2,3,4,9)` → 「第 0–4 章＋附錄」、`(9,)` → 「附錄」）。第 0–4 章的輸出一字不變。

## 3. 寫在 `demos\ch0.py`、AC 還沒有的小算法（之後由基礎代理人收進 `utils\at_cells.py`）

| 函式 | 用在 | 做什麼 |
|---|---|---|
| `_crossings(A, B)` | `letter_retraction`、`two_hole_disk` | 線段 A[i] → B[i] 兩兩「真正相交」的對數（Cramer 公式；AC 私有的 `_proper_crossings` 用方向判別式，兩者互為第二種算法） |
| `_shoelace(poly)` | `two_hole_disk` | 鞋帶公式的有號面積（AC 有私有的 `_poly_area`） |
| `_dense`、`_min_dist` | `letter_retraction` | 折線密集取樣、點到點集的最小距離（量粗字母半寬 w 的第二種算法） |
| `_lin(*terms)` | `ex24_join_smash` | 胞腔數的整係數組合（子複形的聯集 A + B − A∩B；`Cells._lin` 是私有的） |
| `_strip_retract(x, t, a, b)` | `hep_counterexample` | 格子 [a, b] × I 上的 Prop 0.16 徑向投影 |
| `_ex13_r0`、`_ex13_r1`、`_ex13_family` | `ex13_family` | 環 1 ≤ \|z\| ≤ 2 → 單位圓的兩個形變收縮，與連接它們的一族 r^s_t（G^σ = r⁰_t∘r¹_{σt}、H^σ = r⁰_{(1−σ)t}∘r¹_t） |
| `_subcomplexes_by_structure(N)` | `ex15_subcomplexes` | 照結構列出 S^N 的子複形（∅、Dᵐ₊、Dᵐ₋、Sᵐ） |
| `_sinf_path(x, t)` | `ex16_sinf_contractible` | S^∞ 縮成一點的兩段直線同倫（右移，再推向 e₁） |
| `_ex19_cells(n, layout)` | `ex19_spheres` | S² 上 n 個緯圓（或 n 個過兩極的大圓）的胞腔，再加 n 塊 2 胞腔 |
| `_sphere_config`、`_sphere_union_cells`、`_incidence_graph` | `ex21_sphere_union` | 隨機的球–交點配置（任兩球至多一個交點、連通）、它的胞腔、球–交點二部圖 |
| `_revolution_cells(G, axis)` | `ex22_revolution` | 圖繞邊線旋轉的胞腔 (V, V − k + E, E) |
| `_rand_graph`、`_components` | `ex25_suspension_graph` | 有 c 個分支的隨機圖（可有圈、重邊）、廣度優先求分支 |
| `_ex29_maps()` | `ex29_extension` | 習題 29 的例子：f₀ = 包含 D² ↪ ℝ²、F(y, s) = (1 + s)·R(πs/3)·y |
| `_octa_faces_containing(p)` | `join_simplex` | 點落在八面體 S⁰*S⁰*S⁰ 的幾個面上（解重心座標） |

寫在 `demos\ch1.py`、AP 還沒有的小算法（之後由基礎代理人收進 `utils\at_pi1.py`）：

| 函式 | 用在 | 做什麼 |
|---|---|---|
| `_floyd(n, pairs)` | `max_tree_layers` | Floyd–Warshall 距離矩陣（BFS 極大樹各層的第二種算法） |
| `_lattice_step(r)` | `ex1_3_18_abelian_cover` | ℤ^r 格子＝⋁_r S¹ 的萬有交換覆疊（AP 的 `lattice_cover` 只有 r = 2） |
| `_bs_coset_key`、`_bs_neighbor_cosets(K)` | `baumslag_solitar`、`ex1_B_5_bs` | 用仿射表示數 BS(1,2) 的 Bass–Serre 樹上 ⟨a⟩ 的鄰居陪集 a^k b^{±1}⟨a⟩（陪集鍵 (s, t mod s)）：1 + 2 = 3 |
| `_dyadic_images`、`_factorial_images` | `ex1_B_6_dyadic` | 直極限 ℤ →×2 ℤ →×2 …（像 n/2^j）與 ℤ →×2 ℤ →×3 …（像 n/(j+1)!） |
| `_retract_cases()`、`_solid_torus_clasp()` | `ex1_1_16_retracts` | 習題 1.1.16 六題的 π₁ 資料；(c) 的圓的模型（繞核心一圈又繞回，淨 0 圈） |
| `_ex1325_g`、`_box_image`、`_boxes_disjoint` | `ex1_3_25_quotient` | (x, y) ↦ (2ⁿx, y/2ⁿ) 與方盒的像、方盒不相交 |
| `_heis_matrix(w, mod)` | `ex1_3_13_burnside` | 字 → Heisenberg 群 mod 3 的矩陣（覆疊頂點 ↦ 矩陣是 Cayley 圖同構） |
| `_apow(k)`、`_k33()`、`_unit` | 多處 | a^k 的字、K_{3,3}、隨機單位向量 |

寫在 `demos\ch2.py`、AH 還沒有的小算法（之後由基礎代理人收進 `utils\at_homology.py`）：

| 函式 | 用在 | 做什麼 |
|---|---|---|
| `_circle_d1(k)` | `relative_points`、`ex2_1_17` | k 邊形圓的 ∂₁（AH 有私有的 `_cycle_d1`） |
| `_les_relative(a, x, maps)` | `relative_points`、`ex2_1_17` | H(A)、H(X) 自由時由長正合序列算 H_n(X, A) ≅ coker(i_n) ⊕ ker(i_{n−1}) |
| `_cones_complex(C, k)` | `ex2_1_20` | k 個錐沿 X 黏起來的胞腔鏈複形（d(v̂) = v − c_i、d(ê) = e − (∂e)^） |
| `_strict_chains(n, k)`、`_weak_chains(n, k)` | `face_poset_nerve` | Bℭ(Δⁿ) 的嚴格鏈數（容斥 Σ(−1)^j C(k+1, j)(k+2−j)^{n+1}）、含恆等態射的鏈數 (k+2)^{n+1} − (k+1)^{n+1} |
| `_compose_signed(p, s, q, t)` | `functoriality` | 帶號置換的合成 f∘g |
| `_ext_by_smith(p, m, n)` | `ex2_1_14` | 擴張 0 → ℤ_{p^m} → A → ℤ_{p^n} → 0：關係矩陣 [[p^m, 0], [−k, p^n]] 的 Smith 餘核（`ext_cyclic_p` 暴力法的第二種算法） |
| `_ex9_hand(n)` | `ex2_1_9` | 每維一個單形、∂σ_k = σ_{k−1}（k 偶）或 0 的手算鏈複形 |
| `_rp_quot_formula(n, m)` | `ex2_2_19` | ℝPⁿ/ℝP^m 的手算答案 |
| `_poincare_product(r1, r2)` | `ex2_2_9` | Künneth（自由情形）：Betti 數的 Poincaré 多項式相乘 |
| `_order_mod_m(C, n, m)` | `ex2_2_43` | 暴力列舉 (ℤ_m)^c 數 H_n(X; ℤ_m) 的階（m 不必是質數；胞腔少時才用） |
| `_x1_formula(n, k, l, disjoint)` | `ex2_B_1` | 2.B 習題 1 的讀本答案 |
| `_qmat(q)` | `hopf_squares` | 四元數的左乘矩陣（i² = j² = k² = −1、ij = −ji 的第二種算法） |
| `_vertex_map_degree(g, nL)` | `simplicial_approx` | 頂點映射 K → L（nL 邊形）的度數：沿 K 走一圈的步數和除以 nL |

寫在 `demos\ch3.py`、ACo 還沒有的小算法（之後由基礎代理人收進 `utils\at_cohomology.py`）：

| 函式 | 用在 | 做什麼 |
|---|---|---|
| `_ext_rule(H, m)`、`_hom_rule(H, m)` | `ext_table` | Ext、Hom 的 gcd 規則（Ext(ℤ_t, ℤ_m) = ℤ_gcd、Hom(ℤ_t, ℤ_m) = ℤ_gcd；m = 0 是 ℤ），獨立於 `ACo.ext_group`／`hom_group` |
| `_rp_formula(n, m)` | `rp_cohomology` | H^*(ℝPⁿ; ℤ_m) 的手算答案（胞腔 δ_k = ×2（k 奇）或 0） |
| `_lens_formula(m, n, kind, p)` | `lens_coefficients`、`ex3_1_10` | 習題 3.1.10 的讀本答案（ℤ、ℚ、ℤ_m、ℤ_p） |
| `_arc_counts(a, b, c)`、`_half` | `triangle_values` | 三角形裡連接兩邊的橫截弧數 (\|x\| + \|y\| − \|z\|)/2 |
| `_std_J(g)` | `surface_cup`、`ex3_2_1` | 標準辛矩陣（區塊 [[0, 1], [−1, 0]]） |
| `_lucas_rows(N)` | `hopf_pascal` | Lucas 定理：Pascal 列內部全偶 ⟺ 沒有 0 < k < n 的位元 ⊆ n |
| `_ideal_ranks(n, minimal)` | `tn_subcomplex_ring` | 用 `Exterior.mul` 生成最小缺漏單項式的理想，商環各維的秩 |
| `_disk_pair(n)` | `ex3_1_8` | Dⁿ = e⁰ ∪ e^{n−1} ∪ eⁿ 的胞腔鏈複形（相對 S^{n−1} 算 H^*(Dⁿ, S^{n−1}; G)） |
| `_z4_brute()` | `ex3_1_3` | ℤ₄ 上 ×2 的核／像、Hom_{ℤ₄}(ℤ₄, ℤ₂) 的元素與對偶映射（暴力列舉） |
| `_series_div(num, den, N)` | `ex3_2_15` | 冪級數除法（Poincaré 級數的閉式 (1 − t^{2n+2})/(1 − t²) 等） |
| `_tensor_g`、`_tor_g`、`_kunneth_h(HX, HY)` | `ex3_3_24` | 同調的 Künneth 公式（⊗ 與 Tor，群記法 (rank, 撓)） |
| `_cs_rule(H1a, H1b, both)` | `ex3_3_6` | 連通和 H₁ 的規則（兩個都不可定向時一個 ℤ₂ 變 ℤ） |
| `_egcd`、`_bezout_vec`、`_symplectic_basis(M)` | `ex3_3_27` | 擴展歐幾里得；反對稱么模整數矩陣的辛基底 P（PᵀMP = J；補空間的基用 AH 的 Smith） |
| `_pfaffian(M)` | `ex3_3_27` | Pfaffian 展開（det = Pf²） |
| `_random_unimodular(rng, n)` | `ext_table`、`intersection_forms`、`ex3_3_27` | 隨機么模矩陣（基本列變換） |
| `_square_T_matrix()` | `ex3_2_1` | p. 102 正方形 T² 的 𝔽_p 杯積矩陣（RingF，代表 a、b、U − L） |
| `_stix(fig)` | 含 ⌣、⌢ 的圖 | 微軟雅黑沒有 ⌣（U+2323）、⌢（U+2322）：含 `\smile`、`\frown` 的字串改用 STIX 排數學 |

寫在 `demos\ch3.py`（第二批）、ACx（`at_cohomology_x`）沒有的小算法（之後由基礎代理人收進 `utils\at_cohomology_x.py`）：

| 函式 | 用在 | 做什麼 |
|---|---|---|
| `_rp_hom_formula(n, m)` | `uct_homology_toy` | H_*(ℝPⁿ; ℤ_m) 的手算答案（m = 0 是 ℤ） |
| `_zp_count(G, p)` | 多處 | 群裡 ℤ 與 ℤ_{p^k} 直和項的個數（ℤ_p 係數時＝維數） |
| `_tensor_named(C, D, nC, nD)` | `moore_product`、`cube_face_signs` | `AH.ChainComplex.tensor` 並照 AH 的基的次序追蹤胞腔名稱（`I⊗I⊗I` 的頂胞腔邊界） |
| `_poly_prod`、`_conv` | 多處、`cp_infinity_product` | 多項式連乘（可截斷）、係數卷積 |
| `_qbinom(a, b)` | `shuffle_triangulation`、`ex3_C_7` | Gauss 二項式（乘積公式的冪級數除法）：格路徑面積的分布；q = −1 給奇數生成元的 Δ 係數 |
| `_word_rec(degs, D)` | `james_tensor_algebra` | 有序字的計數 w(k) = Σ w(k − d) |
| `_pi_own`、`_so_free_own`、`_stiefel_formula`、`_mod2_total` | 3.D | T3D.2 的 p_i、SO(n) 的有理球面度數、V_{n,2} 的同調、UCT 數 ℤ_2 總維數 |
| `_rodrigues`、`_householder`、`_quat_rot` | `rotation_ball`、`belt_trick` | 旋轉的三種寫法（Rodrigues、兩次鏡射、四元數共軛的展開公式） |
| `_vp`、`_block_rule(k, p)` | `minimal_blocks` | p 進賦值；P3E.3 單塊 ℤ →×k ℤ 的 mod p 維數、β 的秩、BH |
| `_digits_own(x, p, k)` | `padic_arithmetic` | p 進位數字（逐次除以 p，分數用逆元；獨立於 `padic_residues`） |
| `_ker_coker_brute(n, m)` | `hom_ext_sequences` | ×n：ℤ_m → ℤ_m 的核、餘核（窮舉） |
| `_kernel_vec(M)` | `transfer_covers` | 整數矩陣的整數核（AH 的 Smith） |
| `_weight_inv`、`_orbit_count` | `cyclic_invariants`、`monomial_reynolds` | E3G.3 的權重條件窮舉；單項群不變式＝指數都被 d 整除的多重集個數 |
| `_cartan_own`、`_positive_roots` | `weyl_orders` | Dynkin 圖的 Cartan 矩陣（G2、F4、E6–E8）、單反射生成正根（數目 = Σ(d_i − 1)） |
| `_fox1(word, g, ch)` | `klein_characters` | 一維表示下的 Fox 導數（獨立於 `ACx.fox`） |
| `_twisted_cover_minus()` | `twisted_circle`、`ex3_H_1` | S¹ 的雙葉覆疊的 C⁻（基 v_0 − v_1、e_0 − e_1）：ℤ̃ 係數的鏈複形 |
| `_perm_mat(m, k)` | `twisted_circle` | ℤ[ℤ_m] 的 t^k 作用（置換矩陣） |
| `_reduced_words(g, L)` | `tree_ends` | 長 L 的約化字（逐字母生成） |
| `_element_orders(G, nmax)` | `ex3_A_6` | 有限交換群元素階的窮舉 |
| `_pont_sign(I, J)` | `ex3_C_11` | Tⁿ 的胞腔 Pontryagin 積的號（逆序數） |
| `_lattice_count`、`_ptxt` | `ex3_B_1`、`cp_infinity_product` | #{(i, j)：i + j = k}；多項式的文字 |

ACx（`at_cohomology_x`）的細節：`transfer(m, top)` 的 `H_cover`／`H_base` 是**上同調**（ℝP³ 是 (ℤ, 0, ℤ_2, ℤ)）；`is_dual(A, A)` 用恆等的基對應，ℤ_p[α]/(α^p) 會回 False（差 k! 的純量），
自對偶要用 `dual_power_height`；`meridian_double(ψ)` 吃弧度；`mittag_leffler(kind)` 只認 `"times_p"`，其他字串都當滿射的鏈；`presentation_complex("a", [], rep)` 的 dims 是 `[1, 1, 0]`（多一個空的 2 維）；
`telescope_complex` 的 n 維基是 eⁿ_0..eⁿ_N 依序；`stiefel_vs_gysin(4)` 約 0.5 秒，演示改用 `ASt.unit_tangent` 加 `ACo.cohomology`。
圖上：mathtext 沒有 `\varinjlim`（用 `\lim_{\rightarrow}`），⟺、⇒ 在 `$…$` 字串裡要寫成 `$\Leftrightarrow$`、`$\Rightarrow$`。

寫在 `demos\ch4.py`、AHt 還沒有的小算法（之後由第二批的基礎代理人收進 `utils\at_homotopy.py`）：

| 函式 | 用在 | 做什麼 |
|---|---|---|
| `_kunneth(HA, HB, N)` | `whitehead_counterexample`、`k_invariant_s2` | 同調的 Künneth（⊗ 與 Tor，用 `AHt.tensor`／`tor`；AHt 有私有的 `_kunneth`） |
| `_invariant_factors(M)` | `wedge_pi_n`、`moore_spaces` | 行列式因子 D_k（k×k 子式的 gcd）⇒ 不變因子 ⇒ coker（E4.29 的「自己的 Smith」，獨立於 AH.smith 與 sympy） |
| `_h1_index(d2, z)` | `mobius_core` | H_1 = ℤ 時閉鏈 z 生成的子群的指數：[∂_2 \| z] 的 2×2 子式 gcd（Möbius 中心圓 1、邊界 2） |
| `_rho`、`_shell_beta(path, f)`、`_radial_phi(r)` | `basepoint_change` | 殼映射 β_γ f；β_γβ_η f = β_{γη} f ∘ φ 的三段線性徑向重參數 |
| `_swap_boxes(t)`、`_overlap` | `cube_sum_swap` | f + g ≃ g + f 的兩個子方塊的軌跡與重疊面積 |
| `_les_alt(seq, open_start, open_end)` | `fibration_les`、`puppe_sequence` | 長正合序列依 0 切段：秩交錯和 0、全有限時階交錯積 1（獨立於 `AHt.les_check`） |
| `_susp(C)`、`_reduced(C)` | `puppe_sequence`（兩者）、`ex4_1_12`、`ex4_2_9`（`_reduced`） | 約化懸垂的胞腔鏈複形（k-胞腔 → (k+1)-胞腔）、約化同調 |
| `_tensor_power(n)` | `aspherical_tori`、`ex4_2_22`、`ex4_2_24`、`ex4_3_5` | n 個圓的胞腔張量積（Tⁿ） |
| `_bernoulli(n)`、`_vp(n, p)`、`_ruler_formula(p, imax)` | `im_j`、`p_rulers` | Bernoulli 遞迴、p 進賦值、p 進尺（dim 2j(p−1)−1、階 p^{1+v_p(j)}） |
| `_z2_poly_mul(P, Q)` | `cup_square_universal` | 𝔽_2[x,y]：單項式集合的對稱差（獨立於 `AHt.z2_mul`） |
| `_unit_laurent(c)` | `ex4_2_12` | ℤ[t^{±1}] 的單位 ±t^k 判定 |
| `_eckmann_hilton(f, g, h, k, s)`、`_bump` | `ex4_1_1` | 兩個座標方向的和的交換律（逐點） |
| `_quasi_circle(eps)` | `ex4_1_10` | 準圓的封閉折線與 sin(1/x) 在 [ε, 1] 的零點數 |
| `_fib_seq(k, m, n, imax)` | `ex4_2_32` | S^k → S^m → S^n 的長正合序列（給 `les_check` 窮舉） |
| `_pi_grid`、`_ax3`、`_arrow`、`_disk` | 多處 | p. 339 的表、3D 軸、箭頭、圓盤（畫圖） |

寫在 `demos\ch4.py`（第二批）、ASt（`at_stable`）沒有的小算法（之後由基礎代理人收進 `utils\at_stable.py`）：

| 函式 | 用在 | 做什麼 |
|---|---|---|
| `_reduced_transfer(L)`、`_phi`、`_necklace(L)` | `based_vs_free` | F_2 約化字的 4×4 轉移矩陣：長 L 的約化字 = A^{L−1} 的元素和、循環約化字 = tr A^L；項鍊公式 (1/L)Σ_{e\|L} φ(L/e)·tr A^e（獨立於 ASt 的窮舉） |
| `_pcomp`、`_pinv`、`_perm_group(gens)`、`_conj_orbits(G, k)`、`_class_equation(G, k)` | `kpi1_maps`、`ex4_A_2` | 置換群的閉包生成；Hom(F_k, G)/共軛 的窮舉（軌道最小代表）；類方程 Σ_C \|Z(g_C)\|^{k−1} |
| `_eulerian_rec(m)` | `cube_slabs` | Euler 數的遞迴 A(n,k) = (k+1)A(n−1,k) + (n−k)A(n−1,k−1) |
| `_cells_rule(H)` | `minimal_cell_count`、`moore_wedge` | P4C.1 的胞腔數 c_n = rank H_n + t(H_n) + t(H_{n−1}) |
| `_moore_complex(H)` | `homology_decomposition` | Moore 空間楔和的鏈複形（每個 ℤ 一個胞腔、每個 ℤ_t 兩個、∂ = t；獨立於 `ASt.minimal_complex`） |
| `_mapping_cylinder(deg)`、`_iterated_cylinder(a, b)` | `iterated_cylinder` | S¹ 的度數映射的映射柱；X_0 → X_1 → X_2（三個 S¹）的疊代映射柱 M(f_1, f_2) 的胞腔鏈複形（胞腔 (3, 6, 4, 1)） |
| `_thom_trivial(C, n)` | `ex4_D_8` | 平凡叢 B × Dⁿ 的 Thom 空間的胞腔（基點＋每個胞腔 c 給 c×eⁿ） |
| `_esym(vals)` | `roots_and_points` | 初等對稱多項式（∏(z + a_i) 的係數） |
| `_word_count(gen_degs, D)` | `bott_samelson` | 張量代數各次數的維數：多項式係數 Σ(Σc_i)!/∏c_i! |
| `_eval_rec(terms, deg)` | `adem_reducer` | Sq 單項式之和在 x_1⋯x_deg 上求值（Cartan 遞迴，`ASt.apply_word(..., method="rec")`） |
| `_bits_sub(n, k)` | `pascal_squares`、`vector_fields` | Lucas（p = 2）：C(n, k) 奇 ⟺ k 的位元 ⊆ n 的位元 |
| `_rp_tilde(m)` | `sp2_spheres` | H̃_*(ℝPᵐ) 的手算公式 |
| `_winding(z)` | `ex4_K_4` | 折線的繞數（unwrap） |
| `_sqw`、`_sqsum`、`_circle_covers`、`_lens_H` | 多處 | Sq 單項式的文字、S¹ 的 k 段弧覆蓋、K(ℤ_q, 1) 的同調（透鏡空間） |

ASt（`at_stable`）的細節：`smash_split(X, Y)` 吃 `AH.ChainComplex`（不是 `SPLIT_EXAMPLES` 的名字；名字 → 複形的 `_space` 是私有的，本檔用 `_SPACES`）；
`ACo.canon` 會把 ℤ₂⊕ℤ₃ 併成 ℤ₆（`moore_wedge` 的預設因此用 ℤ⊕ℤ₂⊕ℤ₄ 才看得到兩個 Moore 空間）；`circle_cover` 在 k = 2 的 `H_nerve` 是 `[ℤ, 0]`（尾端有 0）；
`tetra_cover(0.34, 1000)` 仍然「覆蓋」（取樣點碰不到頂點附近的小洞），示範不覆蓋要用 c = 0.4；`eval_dims(D)` 在 D = 8 約 0.2 秒、9 約 1 秒、10 約 7 秒；`flag_ranks(4)` 約 1 秒（演示預設只到 3）；
`x1_composition(k)` 的 Gauss 積分在 k = 3 約 0.06 秒；`tensor_sq` 要先建 `SqModule`。圖上：微軟雅黑與 DejaVu Sans 都沒有 𝒜（U+1D49C），演示標題寫成 A_2、A(1)，圖內用 `$\mathcal{A}$`；
含 `$…$` 的圖上字串裡的 ℤ、ℝ 會變成方塊，要寫進 mathtext（`_gt`、`ASt.htex`、`\mathbb{R}`）。

AHt（`at_homotopy`）的細節：`hopf(z0, z1)` 只吃純量（陣列要逐點）；`rp_action_sign(n)["chain"]` 在 n ≥ 4 是 None（只算 det 與可定向性）；
`wedge_pi(attach)` 的列是 (n+1)-胞腔、行是球（S²∨S² 沿 (2, 4) 是 `[[2, 4]]`）；`laurent_eval_check(c)` 只收一次、gcd = 1、常數項 ≠ 0 的 p（`[0, 1]`、`[2, 2]`、常數會出錯或不準）；
`laurent_quotient` 收常數（`(3,)`）；`les_check` 的序列從窗口中間開始時要 `bounded=(False, True)`；`fibration_les("path_s2")` 的上限 11；`pi(i, n)` 在表外又不在穩定範圍時丟 KeyError（例 π_15(S⁸)）。

寫在 `demos\app.py`、AApp（`at_appendix`）沒有的小算法（之後由基礎代理人收進 `utils\at_appendix.py`）：

| 函式 | 用在 | 做什麼 |
|---|---|---|
| `_line_cells_own(a, b)`、`_closure_counts` | `line_compact_cells` | ℝ 的 [a, b] 碰到的胞腔（直接不等式 n ∈ [a, b]、n < b 且 n + 1 > a）；碰到的胞腔的閉包＝最小子複形的 (c0, c1) |
| `_b_sq`、`_a_sum3`、`_dowker_own(a, b)` | `dowker_points` | b_j = 1/j²、a_t = 1/(t_1 + t_2 + t_3)；p. 524 的 t_j、k、t_k 用 ⌊·⌋ + 1 直接算 |
| `_cells_pairs(X, Y)` | `product_cells` | 胞腔對的列舉（`AC.Cells` 乘法的第二種算法） |
| `_meets_circle_own`、`_dyadic_own(levels, R)` | `dyadic_complement` | 閉方塊碰單位圓 ⟺ 最近點距離² ≤ 1 ≤ 最遠角距離²（Fraction）；自己的由下而上二進方塊 |
| `_circle_inverse(E, arcs)` | `manifold_embedding` | CA.9 嵌入的反函數：取離 −1 最遠的座標 φ_i，θ = c_i + w_i·φ_i/π |
| `_hasse_levels`、`_draw_hasse` | `finite_mapping_spaces` | 有限空間的 Hasse 圖（\|U_x\| 大的在下、覆蓋關係） |
| `_osc_own(f, boxes)` | `sup_metric_boxes` | 每個盒子上 \|f(t) − f(c_i)\| 的最大值（細格取樣） |
| `_ray_bisect(u, s)` | `cylinder_retraction` | 從 (0, 2) 射出的射線第一次碰到 {s = 0} ∪ {u = 1}：g(λ) = max(−s, u − 1) 的二分法 |
| `_orderings_ok()` | `rotation_triangle` | 窮舉 Δ² 的 6 種頂點順序，看旋轉黏合是否保持方向（0 種） |
| `_surj`、`_chain_counts(n)` | `barycentric_counts` | 滿射數；Δⁿ 重心細分的 j 單形數 Σ_m C(n+1, m)·Surj(m, j+1) |
| `_strict_chains_brute(p, q, k)` | `product_simplicial_sets` | [p]×[q] 的嚴格鏈（字典序排好後取組合） |
| `_lift_chain(n, m)` | `ex_app_1` | ℤ_n 覆疊提升的胞腔鏈複形（∂ 交替為 t − 1 與 1 + t + … + t^{n−1}）：S¹、S² → ℝP²、S³ → L(n, 1) |
| `_random_2complex`、`_union_find` | `ex_app_3` | 隨機 2 維胞腔複形（2 胞腔沿基本閉路或常值映射黏）、並查集數分支 |
| `_gtext(G)` | `rotation_triangle` | 群的文字 ℤ⊕ℤ₃ |

AApp（`at_appendix`）的細節：`dowker_cell_count(seqs)` 的序列要是**函式** j ↦ s_j（不是 tuple）；`dowker_witness(a, b)` 的 a 吃序列函式 t（`a(t) = 1/(t(1)+t(2)+t(3))`）；
`stable_rank(maps, N)` 的矩陣依序合成，`[i, r]` 與 `[r, i]` 形狀不同但都可以；`cone_crossing(t, c)` 沒有 deg 參數（只對 deg = 2），`cone_min_gap` 回傳 `(d5, d3)`；
`strom_witness(n)` 回傳 `(點, ∈Y, ∈O, 距離 < 1/n)`、`closure_witness(n)` 回傳 `(點, (1/n,1)∈Y, (0,1)∈Y)`；`path_boxes` 的盒子是 `(t0, t1, lo, hi)`，U_i 的中心＝f(區間中點)；
`compact_open(Y, X)` 的點是 f 在 `Y.points` 上的值組成的 tuple；`rotation_triangle()["cw_groups"]` 是 `[(1, ()), (0, (3,)), (0, ())]`。

## 4. 寫演示時發現的 AC 細節（照用不會錯，但要知道）

| 函式 | 細節 |
|---|---|
| `Cells.quotient(A)` | 只算 P_X − P_A + 1，不檢查 A 是不是子複形；X/A 把整個 A 壓成**一**點。例 0.9 是每個圓盤各自壓成一點，要逐一壓 n 次（一次壓 n 個圓盤得 (1, n, n)、χ = 1，不是項鍊） |
| `Cells.wedge`／`smash`／`reduced_suspension` | 要 c₀ ≥ 1（assert）；`Cells` 沒有減法，子複形的聯集要自己組（本檔 `_lin`） |
| `polygon_surface(w)["name"]` | 是 TeX（Möbius 帶是 `\text{M\"obius}`，matplotlib 的 mathtext 畫不出來），圖上用 `["zh"]` |
| `slide_angles(n, 0)` | 走較短方向時減了 2π，不是遞增排列：比間隔要先 mod 2π 再排序 |
| `radial_retract(x, s)` | 純量 x 也回傳一維陣列（取 `[0]`）；`radial_retract_exact` 吃 `Fraction`（`Fraction(str(0.3))` = 3/10，`Fraction(0.3)` 是二進位的精確值） |
| `sinf_subcomplexes(N)` | 暴力列舉 2^{2(N+1)} 個子集：N = 5 約 0.01 秒，N 每加 1 慢 4 倍以上 |
| `two_hole_fibres` | 外框與洞都是逆時針；纖維終點到 `graph` 折線的距離約 10⁻⁴（兩者取樣不同），核對用容差 10⁻³ |
| `Graph.spanning_tree("kruskal")` | 有座標時依邊長（同長依編號），沒有座標時依編號倒序 |
| `sphere_vef(v, f)` | 要 v + f ≥ 3（e ≥ 1，assert） |

AP（`at_pi1`）的細節：`hom_count`、`abelianize` 收空的生成元 `""` 與空的關係子 `[]`（平凡群、自由群）；`bs_affine` 回傳 `Fraction`；
`ball(step, base, radius, letters)` 回傳 `(order, edges, dist)`；`fractal_tree` 的 `segments_cross` 是 O(E²)，levels = 5 起約 0.5 秒以上（演示只畫到 4 層）。

圖上的字：微軟雅黑沒有 ≃（U+2243）、⇒（U+21D2）。含 `$…$` 的字串整串用 mathtext 排（`$` 外的字也用微軟雅黑，缺字只會變成方塊），
這兩個符號要寫進 `$\simeq$`、`$\Rightarrow$`；沒有 `$` 的字串會退到 DejaVu Sans，可以直接用。

AH（`at_homology`）的細節：`square_chain()`、`product_chain()` 回傳的是**邊界**（形式鏈 {頂點元組: 係數}），不是正方形／三角形本身；`prism_locate_solve`、`sd_locate_solve` 回傳串列（落在幾塊就幾個），`sd_locate(t)` 的排列是 t 由大到小；`cokernel(M, rows)` 在 M 沒有行時要給 rows；`simplicial_approx_circle(F)` 的 F 以「圈」為單位（F(t + 1) = F(t) + deg），`zk(k)`、`WIGGLE` 以弧度為單位；`cross_map(n, p, s)[k]` 的合成照 `mm(M_f, M_g)` = M_{f∘g}；群 `group(rank, torsion)` 是 tuple，比較時用規範形（不變因子）。

ACo（`at_cohomology`）的細節：`cohomology(C, m)`、`uct`、`hom_group` 回傳的撓係數不一定是不變因子形式（例 `hom_group((1, (6,)), 4)` = `(0, (4, 2))`），比較時用 `ACo.primary`／`ACo.same`（本檔 `_P`）；
`cohomology_Fp`、`cohomology_Q` 回傳維數（不是群）；`in_lattice(A, v)` 問 v 是否在 A 的**行**（直行）生成的格裡（δ₀ = ∂₁ᵀ 直接傳）；`_band(n, twist)` 回傳 `(Δ-複形, 三角形名稱)`；
`moore_square(m)` 的 `zero` 是「α² 是上邊緣」、`multiple_ok` 是「α² − cβ 是上邊緣」；`rp_powers(n)["nonzero"]` 從 α² 開始（第 k−2 項是 α^k）；
`poly_trunc_table(n)[i][j]` 是 i+j 或 None（α^{i+j} = 0）；`product_forms()` 的 S²×S² 有 96 個 4 單形（約 0.2 秒）；
圖上的 `\smile`、`\frown` 要用 STIX（`_stix(fig)`）；演示標題（suptitle，非數學）裡不要放 ⌣、⌢（DejaVu Sans 也沒有）。
