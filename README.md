# combkit：組合數學 × ManimGL 動畫工具包

從 catalan930 專案（卡塔蘭數、Chu 的廣義卡塔蘭數、MIT 18.212、Fulton《Young Tableaux》的演示）整理出來的程式，
可以直接拿到別的計畫用；1.6.0 起也收了 spglass（SK 自旋玻璃）專案的隨機矩陣組合。版本 1.10.1（2026-10-16）。
整台電腦的 ManimGL 環境、依賴與檔案結構，見同資料夾的 `環境與交接_ENVIRONMENT.md`（副本；正本在 `manim`）。

**路徑的寫法：** 本文件裡的相對路徑都相對於本文件所在的資料夾 `manim\projects\combkit`
（例如 `examples/ex01_dyck_paths.py` 就是 `manim\projects\combkit\examples\ex01_dyck_paths.py`）。

---

## 1. 核心想法：先算，再畫

所有演示都分成三層，數學和畫面分開：

```text
 數學層（純 Python，不需要 manim）          畫圖層                         成品
 combkit.counting ─┐                    ┌─ combkit.draw.*（ManimGL）──→ 動畫場景
 combkit.tableaux ─┼─→ 資料（樹、字、表）─┤
 combkit.raney    ─┤
 combkit.rmt_moments ┤
                   │   每個結果都用暴力   └─ combkit.tikz（TikZ 字串）──→ LaTeX 講義的圖
                   │   列舉交叉驗證
```

例如 Dyck 路徑：

1. `counting.binary_trees(3)` 列出 5 棵二元樹；`counting.tree_to_dyck(t)` 把每棵樹變成 `"UUDUDD"` 這樣的字；
   `counting.dyck_words(3)` 用另一種方法（直接暴力列舉）再算一次，兩者必須相同。
2. `draw.catalan_draw.dyck_item(t, colored=True)` 把同一棵樹畫成 manim 物件，依「根／左子樹／右子樹」上色；
   `tikz.dyck_prims(...)` 則畫成講義用的 TikZ。
3. 場景只負責排版與動畫，畫面上出現的每個數字都 `assert` 和數學層一致。

好處：數學錯誤在渲染之前就會被抓到；同一份資料可以同時產生動畫與講義的圖；
因為所有卡塔蘭物件都從同一棵樹產生，三角剖分、括號、Dyck 路徑、圓上配對……的「第 k 個」彼此真的一一對應。

---

## 2. 需求與使用方式

**全部的調色盤**（名稱、底色、字色、主色、來自哪個模組、用在哪些作品）整理在 `PALETTES.md`；色票總表 `PALETTES.png`；同樣的資料給非 manim 程式用：`data/palettes.json`。其他計畫要配色，從這三個檔案挑。

| 部分 | 需要 |
|---|---|
| `combkit.counting`、`combkit.tableaux`、`combkit.rep_data`、`combkit.raney`、`combkit.raney_examples`、`combkit.schubert`、`combkit.fulton_appendix`、`combkit.rmt_moments`、`combkit.tikz`、`combkit.tikz_trees` | 只要 Python 3.10 以上，不需要其他套件 |
| `combkit.draw.*` | 已安裝的 **ManimGL**（3Blue1Brown 版，不是 Manim Community；用 3b1b/manim commit fafa083 = v1.7.2 測過）、LaTeX（MiKTeX＋`cm-super`）、ffmpeg、中文字型「微軟正黑體」 |

兩種用法擇一：

- **A. 不安裝**：把整個 `combkit` 資料夾放在任何地方，在程式開頭加
  ```python
  import sys; sys.path.insert(0, r"manim\projects\combkit")
  ```
  （`examples/` 裡的範例就是這樣寫的。）
- **B. 安裝成套件**（可編輯模式，之後改程式不用重裝）：
  ```bash
  python -m pip install -e manim/projects/combkit
  ```
  `pyproject.toml` 刻意**沒有**列出 ManimGL，所以 pip 不會去換掉你固定版本的 ManimGL。

使用 `combkit.draw` 時，`manimgl` 必須在放有 `custom_config.yml` 的資料夾裡執行（`examples/custom_config.yml` 可以直接複製；它只能寫英文）。

---

## 3. 共用的資料表示法

| 物件 | 表示法 | 例子 |
|---|---|---|
| 二元樹（卡塔蘭的「樹」） | `None` = 空（葉子）；`(L, R)` = 一個內部節點 | `((None,(None,None)),None)` |
| Dyck 路徑 | `'U'`（上坡）、`'D'`（下坡）組成的字串 | `"UUDUDD"` |
| 格子路徑 | `'R'`（右）、`'U'`（上） | `"RURRUU"` |
| 圓上的點、配對 | 0 起算，從正上方順時針；配對是 `(a, b)` 的串列 | `[(0,5),(1,2),(3,4)]` |
| 凸多邊形的頂點 | 0 起算，底邊是 `0`–`(m−1)`，第 0 點在左下、順時針 | 三角剖分 = 對角線串列 |
| 分割 λ | 非遞增 tuple | `(4,3,1)` |
| Young 表 | 列 tuple 的 tuple；格子 `(i, j)` 從 0 起算，第 0 列在最上面 | `((1,2,4),(3,5,6))` |
| 斜表 λ/μ | 同上，第 i 列前面放 μ_i 個 `None` | `((None,None,2),(1,3))` |
| 多項式 | `{指數 tuple: 係數}` | Schur 多項式 |
| 機率 | 精確的 `Fraction` | 鉤上漫步的角落機率 |
| Raney 的字串／字列 | 自然數 tuple，第 x 項是第 x 個符號的元數（0 = 引數），前序記法；組成 $(n;a_1,a_2,\ldots)$ 寫成 `n` 與 tuple `a` | `(2,3,0,2,0,0,0,1,0)`、`L_formula(2,(0,1,1))` |
| 1/N 的多項式（隨機矩陣動差） | `{N 的冪次: 係數}` | GOE 的 E Tr J⁴ = 2N + 5 + 5/N 寫成 `{1: 2, 0: 5, -1: 5}` |
| 閉路徑 | 頂點序列（list），頂點按第一次到訪編號、從 0 起算 | `[0,1,0,2,3,2,0]` |
| 根／左／右 | 字串 `'root'`、`'left'`、`'right'`，畫圖時對應橘／青／粉紅（TikZ：`cTop`／`cLeft`／`cRight`） | `dyck_parts(t)` |
| 方格上的方向（Gillis 轉彎走路） | 索引 0–3 ＝ 東、北、西、南（逆時針）；右轉＝索引 −1、左轉＝+1；論文的 C1–C4（東、西、北、南）＝ `PAPER = [0, 2, 1, 3]` | `gillis_turn.turn_path(0.5, 60)` |

---

## 4. 模組說明

完整的函式清單（簽名＋說明第一行）見 `API.md`，由 `tools/make_api.py` 自動產生。

### 4.1 `combkit.counting`（純 Python）

直接執行 `python -m combkit.counting` 會跑完全部自我檢查（約 3 秒）。

| 節 | 內容 | 主要函式 |
|---|---|---|
| 1 | 卡塔蘭數、Chu 的廣義卡塔蘭數公式 | `catalan(n)`、`inner(n_vec, v_vec)`、`closed_form(n_vec, v_vec)` |
| 2 | 圓周上的不交叉分組（暴力列舉） | `blocks_cross`、`is_noncrossing`、`enumerate_noncrossing`、`brute_force` |
| 3 | Chu 的遞迴（固定一點的分解） | `recurrence(n_vec, v_vec)` |
| 4 | Raney 公式的證明：路徑、好路徑、循環引理、切兩段 | `step_weight`、`path_heights`、`is_good_path`、`raney_A`、`path_words`、`good_paths`、`rotate`、`good_rotations`、`cut_index` |
| 5 | 經典卡塔蘭物件，全部由同一棵樹產生 | `binary_trees(n)`、`tree_to_paren_tokens`、`tree_to_triangulation`、`triangulations`、`tree_to_dyck`、`dyck_parts`、`dyck_words`、`dyck_to_lattice`、`lattice_words`、`reflect_tail`、`dyck_to_brackets`、`dyck_to_ballot`、`bertrand_strict_count`、`dyck_to_matching`、`matching_parts`、`series_square_shift` |
| 6 | MIT 18.212 L1–4 補充 | 生成函數：`series_mul`、`sqrt_1m4x_coeffs`、`catalan_from_sqrt`；醉漢走路：`drunkard_fall_words`、`drunkard_partial_sums`；循環移位：`cycle_classes`；平面樹：`binary_to_plane`、`plane_trees`、`plane_tree_dfs`；對偶樹：`triangulation_dual`；弧圖：`perfect_matchings`、`matching_is_noncrossing`、`matching_is_nonnesting`；排序：`stack_sort`、`queue_bypass_sort`；模式：`contains_pattern`、`avoiders`；分割與 Young 表：`integer_partitions`、`hook_length`、`hook_product`、`hook_formula`、`syt`、`syt_to_dyck`；鉤上漫步：`hook_walk_probs`、`corner_prob_formula`、`hook_identity` |

### 4.2 `combkit.tableaux`（純 Python）

Fulton《Young Tableaux》Notation 與第 1 章。`python -m combkit.tableaux` 用暴力列舉驗證 Row Bumping Lemma、
乘積的結合律、rectification 與挑法無關、Rect(T∗U) = T·U、Schur 多項式的對稱性等（約 4 秒）。

- 分割：`partitions`、`conjugate`、`corners`、`skew_boxes`、`is_horizontal_strip`、`is_vertical_strip`
- 表：`is_tableau`、`is_standard`、`shape`、`transpose`、`content`、`ssyt(lam, m)`、`standard_tableaux`
- 列插入：`row_insert(T, x)` → (新表, 擠壓路徑, 新格子)、`bump_steps`（逐步動畫用）、`reverse_bump`、`tableau_word`、`insert_word_steps`、`product(T, U)`
- jeu de taquin：`inside_corners`、`outside_corners`、`forward_slide(S, corner)` → (新斜表, 洞的路徑)、`reverse_slide`、`jdt_steps`、`rectify`、`star(T, U)`
- Schur：`schur_poly(lam, m)`、`complete_h`、`elementary_e`、`kostka`
- 書上的例子：`FULTON_TABLEAU`、`FULTON_STANDARD`、`FULTON_INSERT_T`、`FULTON_PRODUCT_U`、`FULTON_SKEW`
- 第 2–4 章（第 7 節）：
  - 字：`word_runs`、`word_to_tableau`、`skew_from_word`、`column_word`
  - Knuth 等價：`knuth_moves(w)` → [(位置, 規則, 新字)]（K′、K″ 與反向）、`knuth_class`、`knuth_path(w1, w2)`、`insertion_knuth_chain(T, x)`（把一次列插入拆成基本變換）
  - 遞增子序列：`max_increasing(w, k, decreasing)` → (L(w,k), 一組子序列)、`greene_numbers`、`remove_largest`、`tableau_from_greene`（第 3 章唯一性證明當演算法）
  - R-S-K：`rsk_steps(top, bottom=None)`、`rsk`、`inverse_rsk(P, Q)`、`matrix_to_array`、`array_to_matrix`、`rsk_matrix`、`transpose_matrix`
  - 矩陣球：`ball_numbering(A)`、`derived_matrix(A)`、`matrix_ball(A)` → (P, Q, 各輪)
  - 其他：`pieri_shapes`、`poly_mul`、`poly_sum`、`lex_greater`、`kostka_matrix(n)`、`hook_content_count(λ, m)`、`count_involutions(n)`
  - 書上的例子：`CH2_WORD`、`CH2_SLIDE_*`、`CH3_WORD`、`CH3_TABLEAU`、`CH4_WORD`、`CH4_ARRAY`、`CH4_MATRIX`、`CH4_P`、`CH4_Q`、`CH4_HOOK_SHAPE`
- 第 5–6 章（第 8 節）：
  - LR 規則：`factorizations(V, λ, μ)`（T·U = V 的所有寫法）、`rectifying_skews(ν, λ, U0)`、`is_reverse_lattice`、`lattice_tableau(μ)`、`lr_tableaux(ν, λ, μ)`、`lr_coefficient(λ, μ, ν)`、`lr_product(λ, μ)`、`skew_decomposition(ν, λ)`、`reverse_numbering`、`remmel_whitney`
  - 對稱多項式：`monomial_sym`、`power_sum`、`h_lambda`、`e_lambda`、`p_lambda`、`z_lambda`、`schur_expand(f, m)`（寫成 Schur 函數的組合）、`poly_det`、`jacobi_trudi(λ, m, dual)`、`alternant`、`principal_specialization`、`character_table(n)`、`schur_inner`、`omega`
  - 書上的例子：`CH5_RL_GOOD`、`CH5_RL_BAD`、`CH5_NU`、`CH5_LAM`、`CH5_DECOMP`、`CH5_S21_SQUARED`、`CH5_ZERO`

### 4.2b `combkit.rep_data`（純 Python）

Fulton 第 7 章（對稱群的表示）的固定算例與小工具。`load(key)` 讀套件內 `data/fulton7_math.json`（已驗證的算例：主例 λ=(2,1)、(3,2)、內容 (2,2,1) 的 Young's rule、特徵標、兩輪 straightening、模 3…）；`act`、`compose`、`sign`、`cycles`、`cycle_type`（置換用一行記法）；`tabloid_key`、`polytabloid`（$v_T$）、`act_vec`、`specht21`、`rep_matrix21`（第 $j$ 欄 = 第 $j$ 個基底的像）；`gr_mul`、`symmetrizers`（$a_T,b_T,c_T$）。`python -m combkit.rep_data` 會用 `tableaux` 獨立重算並核對資料。

### 4.2c `combkit.raney`（純 Python）

G. N. Raney, *Functional composition patterns and power series reversion* (1960) 的計算；catalan930 的 `notes/raney1960_導讀.pdf`（33 頁）的數字與圖都出自這裡。記號照 Raney：字串 σ 是元數的 tuple，秩 $r(\sigma)=\sum(\sigma(x)-1)$，字＝前序寫出的平面樹，$n$ 字列＝$n$ 棵樹的森林。
- 字與字列：`rank`、`head_ranks`（秩路徑）、`is_word`、`is_list`（Rosenbloom 判別法；`is_list_recursive` 照定義）、`split_words`、`word_to_tree`、`tree_to_word`、`composition`
- 計數：`L_formula(n, a)`（定理 2.2：$mL=nM$）、`L_brute`、`lists_with`、`strings_with`、`multinomial`、`a0_of`、`length_of`、`thm23_rhs`、`thm24_rhs`、`split_head`
- 循環引理：`cyclic_variant`、`list_shifts`、`raney_alpha`、`raney_proof_trace`（照 Raney 的證明走一遍：α、σ₁、切成的字、n 種輪換）
- 和 Chu 講義（`counting` 第 4 節的路徑）互換：`to_chu_path`／`from_chu_path`（倒過來讀、符號 j 走 1−j）、`chu_heights`、`a_from_chu`；不交叉分法 ↔ 字：`partition_to_word`、`word_to_partition`；Gessel 的後序碼 `gessel_suffix_code`、`prefix_code`
- 冪級數（係數用 `Fraction`）：`ps_mul`、`ps_pow`、`ps_compose`、`solve_w`（解 $w=x\phi(w)$）、`lagrange_coeff(phi, n, t)`、`exp_series`；多變數的 $L^*$：`lstar_coeffs`、`mv_mul`、`mv_pow`
- 第 6–7 節：`trinomial_coeff`（Fuss–Catalan）、`kelly_P`／`kelly_P_brute`（Problem 4983）、`polygon_dissections_brute`、`a_table`、`b_from_a`、`c_from_b`、`gould_G`、`gould_phi`
- 第 9 節（整數序列的 Raney 引理，catalan930 的 `notes/ran_note015_改寫.pdf` 與動畫 R01–R06）：`heights`、`reading(seq, i)`（從第 i 點開始讀一圈）、`positive_count`、`is_good_reading`、`good_starts`、`last_minimum`、`positive_count_order`（加強版的排序法）、`periodic_heights`；出棧：`stack_sequences`、`stack_ops_to_steps`、`pop_order`；摸牌（洛谷 P6672）：`draws_left`、`deck_ok`、`card_game_brute`、`card_game_formula`；主例 `NOTE015_SEQ = (2,-1,-3,1,2)`

`python -m combkit.raney` 用暴力列舉驗證每個定理，並和 `counting` 交叉核對。

### 4.2d `combkit.rmt_moments`（純 Python）

高斯變數數「所有配對」，大隨機矩陣的特徵值數「不交叉配對」——spglass 專案（`manim\..\spglass`）先修講義練習解答的組合部分。
- 配對：`double_factorial_odd(k)`（$(2k-1)!!$）、`pairing_counts(k)` → (全部配對數, 不交叉配對數)
- 有限 $N$ 的精確動差（Wick 配對＋數獨立指標）：`goe_moment_poly(k)`、`gue_moment_poly(k)`（Harer–Zagier）、`normalized_moment(poly, N)`（精確 `Fraction`）。
  約定：GOE 非對角方差 $1/N$、對角 $2/N$；GUE $\mathbb{E}|H_{ab}|^2=1/N$。例：GOE $\frac1N\mathbb{E}\,\mathrm{Tr}\, J^4=2+\frac5N+\frac5{N^2}$、$\frac1N\mathbb{E}\,\mathrm{Tr}\, J^6=5+\frac{22}N+\frac{52}{N^2}+\frac{41}{N^3}$
- 存活的路徑：`tree_walks(k)`（$C_k$ 條樹形閉路徑）、`walk_to_dyck`、`walk_pairing`（同一條邊的兩次經過配成一對＝不交叉配對）

`python -m combkit.rmt_moments` 用逐指標暴力計算（直接對獨立高斯元素取動差）核對 GOE 多項式，並核對路徑 ↔ Dyck ↔ 配對的一一對應。

### 4.2d `combkit.raney_examples`（純 Python）

用循環引理「製造」例子：把符號隨機打亂、再隨機挑一個好的起點轉過去，得到的字列在同組成的字列中是**均勻分布**的（每個字列恰好被 $m$ 個（字串, 起點）讀到）。
- 抽樣：`random_string`、`random_list(n, a, rng, trace=False)`、`random_word`、`random_composition`、`random_sum_one`、`random_noncrossing(n_vec, v_vec, rng)`（均勻隨機的字 → 「固定點」的一一對應 → 均勻隨機的不交叉分法）、`multiset`
- 字 → 運算式：`word_to_expression(word)`（回傳前序寫法與一般寫法，例如 `('FTaGbcdfe', 'F(T(a,G(b,c),d),f(e))')`）
- 例題集：`examples_markdown(seed, count)`，八類題目（運算式與字、循環引理、數字列、不交叉分法、Lagrange、卷積、整數序列、摸牌），每題答案都由程式算出並 assert；命令列 `python -m combkit.raney_examples --md --seed 7 --count 3 --out 檔名`

`python -m combkit.raney_examples`（不加參數）是自我檢查：用計數檢查均勻性。

### 4.2e `combkit.schubert`（純 Python）

Fulton 第 9–10 章：旗流形、Schubert 簇與 Schubert 多項式。置換用一行記法的 tuple，多項式沿用 `tableaux` 的 `{指數 tuple: 係數}`。
- 置換與 Bruhat 序：`length`、`descents`、`act_right`、`w0`、`perms`、`rank_matrix`、`bruhat_leq`（秩矩陣）、`bruhat_leq_tableau`（前綴排序）、`bruhat_chain`（Fulton Lemma 11 的下降鏈）、`bruhat_levels`、`bruhat_covers`
- 胞腔與點數：`flag_cell_pattern(w)`、`grass_cell_pattern(lam, r, n)`（列梯形矩陣的 1／*／0）、`gaussian_binomial`、`q_factorial`、`count_subspaces_F2`、`count_flags_F2`（在 $\mathbb F_2$ 上暴力數）
- Plücker：`plucker(A)`（最大子式）、`plucker_from_coords`（由座標還原矩陣）、`flag_ring_dim`；Schubert 計算：`box_product(lam, mu, r, n)`（方框裡的 LR 乘法）、`rectangle_count`
- 多項式：`divided_difference(f, i)`（差商 $\partial_i$）、`schubert_poly(w)`、`schubert_path(m, steps)`、`pipe_dreams(w)`、`pipe_exits`、`pipe_weight`、`grassmannian_partition`、`grassmannian_perm`、`staircase_monomials`、`poly_str`

`python -m combkit.schubert` 是自我檢查：pipe dream 的總和 = Schubert 多項式（$S_4$ 全部）、Grassmann 置換的 Schubert 多項式 = Schur 多項式（$S_5$ 全部）、秩矩陣判準 = 前綴判準 = 下降鏈、$\mathbb F_2$ 上的點數 = $q$-二項式／$q$-階乘、Fulton 書上的例子逐字重現。

### 4.2f `combkit.fulton_appendix`（純 Python）

Fulton 附錄 A（組合的變形）與附錄 B（拓撲的計數）。表用列的 tuple；對偶字母在 $[N]$ 上用 $x^*=N+1-x$。
- 對偶與 evacuation：`dual_word(w, N)`、`evacuation(T, N)`、`evacuation_steps(T, N)`（逐步：剩下的表、空出的格、填進的 $x^*$）
- 行插入：`column_insert(T, x)`（回傳新表、路徑、新格子）、`column_insert_word(w)`
- 陣列與矩陣：`matrix_to_pairs`、`lex_sort`、`antilex_sort`、`rsk_array`、`burge(A)`（Burge 對應 $(R,S)$）、`corners(A)`（四個角的四對表）
- 0-1 矩陣：`dual_rsk(A)`（Knuth 的對應，形狀互為共軛）、`zero_one_matrices(rows, cols)`、`gale_ryser(lam, mu)`
- 鑰匙：`compact_skew(col_lengths)`、`frank_tableau(T, col_lengths)`、`keys(T)` → $(K_-(T),K_+(T))$
- 附錄 B：`betti_from_cells`、`chern_projective(n)`（$(1+h)^{n+1}$）、`plucker_degree(r, m)`

`python -m combkit.fulton_appendix` 是自我檢查：書上 p.184 的 $T^*$、p.209 的 frank 斜表、p.210 的鑰匙逐格重現；四個角的定理 1 用所有 $2\times2$ 矩陣核對；0-1 對應在 511 個 $3\times3$ 矩陣上一一對應；練習 19、20 在 $n\le5$ 全部核對。

### 4.2g `combkit.walk1d`（純 Python）

一維簡單隨機漫步（步長 1、左右各 1/2），J. Rudnick & G. Gaspari《Elements of the Random Walk》第 1 章用的數學；正本在 walk017 專案
（`manim\projects\walk017\codes\utils\walk1d.py`），用 `tools/sync_from_walk017.py` 複製過來。
- 計數與機率：`walk_count(N, d)`（$C(N,d)$，不同奇偶為 0）、`walk_prob`（`Fraction`）、`distribution(N)`、`biased_prob(N, n, p)`、`all_walks`、`sequences_with_heads`、`positions`；主例 `MAIN_COINS = "HTHHTHTTHH"`
- 模擬（固定種子）：`ensemble(M, N, seed)`、`finals`、`mean`、`mean_square`、`histogram`
- 動差：`moment_exact`（對分布加總）、`moment_formula`（$N,\ 3N^2-2N,\ 15N^3-30N^2+16N,\dots$）、`moment_via_cosh`（$(-2)^k\,\partial_y^k\cosh(y/2)^N$ 的冪級數）、`fourth_moment_pairings`
- Stirling 與高斯：`stirling`、`ln_stirling`、`stirling_ratio`、`gamma_integrand`／`gamma_gauss`（$w^Ne^{-w}$ 與它的高斯近似）、`gauss_density`、`gauss_prob`（含奇偶性的因子 2）、`ln_binom_approx`
- 遞迴與擴散：`pascal_rows`、`diffusion_step`（`Fraction` 精確）、`second_difference`、`heat_kernel`
- 傅立葉與生成函數：`chi_power_coeffs`、`fourier_count`（均分求積，$M>N+|d|$ 時精確）、`saddle_q0`／`saddle_both`（$q=0$ 與 $q=\pm\pi$ 兩個鞍點）、`gz0_coeffs`、`d2_gen_coeffs`、`d4_gen_coeffs`、`cauchy_coeff(f, N, r, M)`（圓周上數值取係數）、`walk_saddle_z`
- 最陡下降（$f=(z_c-z)^{-\alpha}$）：`sd_exact`、`sd_approx`（書上 (1:S-15) 的更正版，前因子 $1/\sqrt{2\pi}$）、`sd_book`（照印的 $1/2\pi$）、`sd_saddle_exact`、`sd_p`、`sd_p2`、`sd_full`

`python -m combkit.walk1d` 是自我檢查：公式 = 暴力列舉、三種動差算法一致、書上的數字（$\ln10!=15.1044$、15.0961…）與 walk017 場景卡上的每個數字。

### 4.2h `combkit.walk_gf`（純 Python）

格子上的隨機漫步與生成函數，《Elements of the Random Walk》第 2 章用的數學；正本在 walk017 專案
（`manim\projects\walk017\codes\utils\walk_gf.py`），用 `tools/sync_from_walk017.py` 複製過來。不依賴 `walk1d`。
- 生成函數入門：`exp_coeffs`、`legendre_gf`（由 $1/\sqrt{1-2xz+z^2}$ 展開，`Fraction` 精確）、`legendre_bonnet`、`poly_int11`、`ex22_integral`、`ex23_coeffs`、
  `bessel_series`／`bessel_integral`、理想氣體 `ideal_gas_Z`／`grand_probs`、會消失的走路人 `mortal_walkers`／`mortal_trail`／`mortal_origin_exact`（$(1-z)\frac2\pi K(z)$，`ellipk` 用 AGM）
- 格子計數：`SQ_STEPS`、`SC_STEPS`、`BCC_STEPS`、`FCC_STEPS`（整數座標）、`count_grid(N, steps)`（遞迴「最後一步來自鄰居」）、`count_sq`（兩枚硬幣公式）、
  `returns_sq`／`returns_sc`／`returns_bcc`／`returns_fcc`、`uv_walk`、`trail_sq`
- 傅立葉：`chi_1d`／`chi_sq`／`chi_sc`／`chi_bcc`／`chi_fcc`、`chi_from_steps`、`CHI_SMALL_Q`、`CELL_VOLUME`、`BIPARTITE`、`g_fourier`、`fourier_count_sq`／`fourier_count_sc`（均分求積，精確）、`chi2_terms`
- 高斯與普適性：`gauss_sc`（書上 (2.20)）、`gauss_sq`、`gauss_lattice(N, kind, r2, parity)`（含單胞體積與奇偶因子）、`asym_returns_sq`／`asym_returns_1d`、
  `eq222`（(2.22) 的 $q^4$ 修正）、`coin_quartic`
- 離開格子：`p_gauss`、`p_cauchy`、`chi_cauchy`（$e^{-qr_0}$）、`P_cauchy_N`、`cauchy_radial_median`、`steps_gauss_3d`／`steps_cauchy_3d`、`median_distance`
- 擴散：`prob_grid_sq`、`diffuse_sq`、`variance`、`ex28_sides`、`g_cont`／`g_cont_book`（(2.38) 的正負號）、`G1_exact`／`G1_continuum`
- 補充：`gauss_moment`、`gauss_gen`、`square_complete`、`reciprocal`、`SC_BASIS`／`BCC_BASIS`／`FCC_BASIS`、`roots_sum`、
  `series_coeffs_power`、`coeff_power_exact`／`coeff_power_asym`、`coeff_two_poles`、`coeff_log_exact`／`coeff_log_asym`（(2:S3-11) 的更正版）、`digamma`

`python -m combkit.walk_gf` 是自我檢查：遞迴＝兩枚硬幣＝傅立葉積分、書上的數字、16 處筆誤的更正與 walk017 第 2 章場景卡上的每個數字。

### 4.2i `combkit.walk_rec`（純 Python）

回家（常返）、維度與走過幾個點，《Elements of the Random Walk》第 3 章用的數學；正本在 walk017 專案
（`manim\projects\walk017\codes\utils\walk_rec.py`），用 `tools/sync_from_walk017.py` 複製過來。依賴同資料夾的 `walk_gf`。
- 到訪次數的生成函數：`walks_1d`、`visit_counts_1d`（暴力列舉）＝`visit_counts_gf_1d`（(3.9)–(3.10) 的閉式）、`visit_poly`／`counts_from_poly`（(3.1)(3.2)）、`virial_terms_1d`（Fig. 3.1 的排容）
- 一維：`never_return_1d`（$2\binom{N-1}{\lfloor(N-1)/2\rfloor}$）＝`never_return_1d_brute`＝`never_return_1d_gf`、`escape_1d`、`escape_1d_asym`（$\sqrt{2/\pi N}$）／`escape_1d_book`、
  偏硬幣 `escape_biased`／`escape_biased_series`／`escape_biased_dp`
- 各維度：`returns_count(kind, N)`（kind = '1d'、'sq'、'sc'、'bcc'、'fcc'）、`return_probs`、`first_return_probs`、`no_return_probs`（更新方程）、
  `never_return_dp`（逐步遞迴核對）、`return_count_dist`、`no_return_sq_book`／`no_return_sq_refined`、`K_d`、`tail_integral`、`G0`（$G(z;0)$；sc 用 Bessel 積分）、`G0_series`
- Watson 積分：`watson_gamma`（Gamma 閉式）、`watson_sc_bessel`、`watson_bcc_series`、`watson_fcc_series`、`G_C`、`escape`、`f_m`、`sc_correction_coeff`（練習 3.6）
- 足跡：`new_site_probs_brute`、`distinct_sites_brute`、`distinct_sites_1d`（閉式）、`distinct_sites`（生成函數）、`footprint_1d_asym`／`footprint_2d_book`／`footprint_2d_mw`
- 模擬（固定種子）：`simulate_first_returns`、`simulate_return_counts`、`simulate_distinct`、`trail`；`SIM_*`、`TRAIL_*` 是 `check()` 鎖定的結果

`python -m combkit.walk_rec` 是自我檢查：生成函數＝暴力列舉＝逐步遞迴、Watson 積分三種算法、書上的數字、筆誤的更正與 walk017 第 3 章場景卡上的每個數字（約 2 秒）。


### 4.2i′ `combkit.lattice_levy`（1.224.0；numpy＋mpmath）

整數晶格上的長程跳躍（Lévy flight）$P(\xi=n)=1/(2\zeta(1+\alpha)|n|^{1+\alpha})$：改變 α 就改變常返性。整理自 walk017 LecNew「離格通知２」（analog_rw2）。
- 特徵函數：`phi(k, α)`、`one_minus_phi(k, α)`。非整數 α 用 $\zeta(1+\alpha)(1-\phi)=-\Gamma(-\alpha)\cos(\pi\alpha/2)k^\alpha-\sum_j(-1)^j\zeta(1+\alpha-2j)k^{2j}/(2j)!$（$|k|<2\pi$ 收斂，$k\to0$ 時相對精度不掉）；α = 1 用封閉式 $1-3k/\pi+3k^2/(2\pi^2)$；其他整數 α 用 `mpmath.clcos`。`c_alpha`、`A_alpha`（$1-\phi\sim c_\alpha|k|^\alpha$、$u_t\sim A_\alpha t^{-1/\alpha}$）。
- `return_probs(α, T)`：$u_t=P(X_t=0)=\frac1\pi\int_0^\pi\phi^t\,dk$，幾何分段的 Gauss–Legendre（$k$ 從 $10^{-18}$ 到 π），T 可到 $2^{20}$（大 T 快取在 `combkit/cache/lattice_levy/`）。
- 更新方程：`first_return_direct(u)`（O(T²)）、`renewal(u)`（FFT＋Newton 求冪級數倒數，$F=1-1/U$、$\mathcal Q=1/((1-z)U)$）回傳 $f_t$、$Q_t$；`series_inverse(a, n)` 是通用的。
- `green_at_one(α)`＝$U(1)=E[N_0]$、`return_probability(α)`＝$1-1/U(1)$（α ≥ 1 為 1；α = 0.5 是 0.2041）。`exact_alpha1(t)`：α = 1 的 $u_t,f_t,Q_t$ 是有理數（$u_2=1/5$、$u_3=2/35$、$f_4=8/175$）。
- 畫面用：`spacetime_demo()`（種子 2025 的 ±1 與 α = 1 時空圖）、`example_path()`（τ = 4、第 7 步也在原點）、`propagator(α, t)`（$Z_N$ 上的 DFT）、`stable_density(α, x)`、`riemann_terms`、`mc_first_return(α, M, T)`（numpy zipf＋正負號）、`story()`（α = 1.2 的 $Q_{10^6}=5.6\%$）。
- `python -m combkit.lattice_levy`（快速版約 5 秒）／`--full`（和影片相同的規模）／`--plot`（六張圖的總覽）：機率總和、級數＝Clausen 級數、$u_1=0$、$u_2=\zeta(2+2\alpha)/(2\zeta(1+\alpha)^2)$、α = 1 的精確分數、漸近式、直接解＝FFT、回家機率、Monte Carlo（|z| < 4）、Sage 10.9 對照（`sage_check/lattice_levy_sage.json`：c_α、A_α、φ 用 PARI 的 Hurwitz ζ、u_t、精確分數、回家機率）。範例 `ex198`。
- Sage 的 GSL `numerical_integral` 積 $1/(1-\phi)\propto k^{-\alpha}$ 時誤差約 $3\times10^{-5}$：要先扣掉 $1/(c_\alpha k^\alpha)$ 用解析解積，剩下的再數值積分。

### 4.2j `combkit.walk_bc`（純 Python）

邊界條件、穩定態與靜電類比，《Elements of the Random Walk》第 4 章用的數學；正本在 walk017 專案
（`manim\projects\walk017\codes\utils\walk_bc.py`），用 `tools/sync_from_walk017.py` 複製過來。依賴同資料夾的 `walk_gf`、`walk_rec`。
約定：吸收牆是「踩到就消失」的格點；一面牆在 0（鏡像點 $-x_0$），兩面牆在 0 與 $L$（內點 $1..L-1$，特徵值 $2\cos(m\pi/L)$）。
- 反射原理：`walks`、`survivors_brute`＝`survivors_image`（$C(N;x-x_0)-C(N;x+x_0)$）＝`survivors_dp`、`reflect_first`／`reflection_pairs`（Fig. 4.1 的一一對應）、
  `survival_prob`／`survival_asym`（$x_0\sqrt{2/\pi N}$）、三維吸收平面 `survival_3d`／`survival_3d_dp`／`survival_3d_asym`、`wall_reduction_1d`（(4.8) 的一維版）
- 兩牆之間：`box_dp`＝`box_modes`（正弦模態）＝`box_images`（無窮多個鏡像，Ex. 4.3）、`box_eigs`、`box_gf`／`box_amplitude`（(4.12)(4.13) 的更正）、
  `box_total`、`box_survival`、`box_total_modes`、`box_total_cont`（(4.19)）、`box_long`、`box_survival_long`、`decay_rate`、`odd_inv_squares`（$\pi^2/8$）
- 球與立方體：`j0`、`j0_zero`、`sphere_weight`（$8R^3/\pi n^2$）／`sphere_weight_numeric`、`sphere_total_cont`、`sphere_rate`、格子球 `ball_rate`、
  立方體 `cube_total`／`cube_total_modes`（Ex. 4.5）、`PREFACTOR`
- 穩定態：`laplacian_coeff`（1/6）、`tent_lattice`＝`tent_formula`（(4.49)）、`absorb_left`（賭徒破產，Ex. 4.6）、`wall_fluxes`；點源 `time_integral`（$1/4\pi Dr$）、
  sc 格子 Green 函數 `sc_green`（$\to3/2\pi r$）；鏡像源 `conc_wall`／`plane_flux`；吸收球 `sphere_flux`、`kelvin_image`、`hit_prob`（$r_0/R$）、`cell_rmax`
- 書外補充：圓盤電容 `disk_capacitance`（$2a/\pi$）、Berg & Purcell (1977) `berg_purcell`（$na/(na+\pi r_0)$）、`bp_half`；§4.3 的吸收邊界 `half_counts`／`half_gf`（Catalan 數）

`python -m combkit.walk_bc` 是自我檢查：鏡像＝暴力列舉＝逐步遞迴＝模態和、穩定態的精確解、Green 函數、16 處筆誤的更正與 walk017 第 4 章場景卡上的每個數字（約 1 秒）。

### 4.2k `combkit.walk_var`（Python＋numpy／scipy.special）

隨機漫步的變形，《Elements of the Random Walk》第 5 章用的數學；正本在 walk017 專案
（`manim\projects\walk017\codes\utils\walk_var.py`），用 `tools/sync_from_walk017.py` 複製過來。依賴同資料夾的 `walk_bc`（→ `walk_gf`、`walk_rec`）、numpy 與 scipy.special。
約定：密度一律標準歸一化（書上二維是 $2\pi\rho$、三維是 $2\pi^2\rho$）；電報方程的 $\gamma$ 是反轉率，二三維的 $\gamma$ 是轉成隨機新方向的速率。
- 偏向漫步：`biased_pmf`＝`biased_dp`、`biased_gauss`（(5.7)）、`taylor_residual`（(5.3) 的號）、`diffusion_D`（Ex. 5.1：$2p(1-p)$ vs $\frac12$）、`width_ratio`、
  「先走一步再亂走」`shift_pmf`／`shift_dp`／`shift_fourier`（(5.9)(5.10)）
- 有慣性的漫步：`persistent_dp`（左右兩個狀態，Fraction）／`persistent_np`、`persistent_var`＝`persistent_var_formula`、`persistent_var_asym`（$NQ/(1-Q)$）、`persistence_length`、
  `T_matrix`／`T_total`、`eigs`（(5.17)(5.18)）、`eig_residual`（(5.37) 的更正）、`total_fourier`＝`total_eig`、`recursion2_residual`（(5.35)）、`gauss_persistent`
- 電報方程：`tele_cont`（更正後的 (5.61)，$I_0$、$I_1$）、`tele_spike`（$e^{-\gamma t}/2$）、`tele_mass`、`tele_var`、`tele_fourier`＝`tele_fourier_numeric`＝`talbot(tele_laplace)`、
  `tele_gauss`（$D=v^2/2\gamma$）、`tele_lattice`（Ex. 5.3 的格子極限）
- 二三維的「跑一跑、轉個彎」：`angle_avg_2d`／`angle_avg_3d`（(5.77)(5.93)）、`sm_residual`（Ex. 5.7）、`rt2_cont`／`rt2_radial`／`rt2_mass`／`rt2_hankel`（更正後的 (5.84)+(5.89)）、
  `rt3_pole_book`／`rt3_cut_book`／`rt3_once_book`（(5.101)(5.103)）、`rt3_radial`（Fig. 5.6）、`rt3_mass`、`rt3_fourier`＝`talbot(rt3_laplace)`、固定種子的模擬 `rt_mc`、`radial_fraction`
- 連續時間漫步：`survival`、`AB`（$A=1-\lambda B$）、`steps_prob`＝`steps_prob_laplace`（$A^mB$）＝`steps_prob_conv`（卷積）、`mean_steps`、`ctrw_lattice`＝`ctrw_bessel`（Ex. 5.8：$e^{-p_0t}I_x(p_0t)$）、
  `ctrw_gauss`（(5.133)）、`ctrw_transform`（(5.128)）、`mortal_total`＝`mortal_series`＝`mortal_laplace`（Ex. 5.9）；通用的數值 Laplace 反轉 `talbot(F, t)`

`python -m combkit.walk_var` 是自我檢查：精確＝逐步遞迴＝轉移矩陣、電報方程與二三維的公式＝Laplace 反轉＝模擬、總數守恆、10 處筆誤的更正與 walk017 第 5 章場景卡上的每個數字（約 1 秒）。

### 4.2l `combkit.walk_shape`（Python＋numpy／scipy.integrate）

隨機漫步的形狀，《Elements of the Random Walk》第 6 章用的數學；正本在 walk017 專案
（`manim\projects\walk017\codes\utils\walk_shape.py`），用 `tools/sync_from_walk017.py` 複製過來。不依賴其他 combkit 模組（numpy、scipy.integrate）。
約定：$N$ 步走過 $N+1$ 個點，$\overleftrightarrow T=\frac1{N+1}\sum_j(\vec r_j-\bar r)(\vec r_j-\bar r)^{\mathsf T}$，特徵值＝主迴轉半徑的平方 $R_i^2$；模擬一律固定種子。
- 迴轉半徑張量：`tensor`（定義式）＝`tensor_pairs`（兩兩差）＝`tensor_kramers`（Kramers 恆等式 (6.21)，`kramers` 是精確的 $a_{\alpha\beta}$，含對角線）、`tensor_frac`（整數點的精確值）、
  `principal`、`rotate`、`extent`（$\vec n\cdot T\cdot\vec n$）、主例 `small_example`（「東東北西」：$\frac35,\frac15$）、`cloud`／`fig63`／`fig64`（Fig. 6.1、6.3、6.4 的固定種子漫步）
- 非球度：`asph`（個別值）、`A_d`＝$\frac{4+2d}{4+5d}$、`moments_exact`（高斯：Wick 配對；格子：再加四次累積量）＝`moments_enum`（暴力列舉）、`A_exact`（有限 $N$）、
  `Aprime`（(6.17)）＝`Aprime_laplace`＝`Aprime_closed`（$\zeta(3)$）、`sim3d`（三維 2 萬條 100 步）
- 無限多維：`staircase`、`eigs_exact`（$\frac1{4(N+1)\sin^2(k\pi/2(N+1))}$）vs `eigs_asym`（$\frac{N+1}{\pi^2k^2}$）、`sine_mode`、`staircase_asph`（→ $\frac25$）、`orth_fraction`（Ex. 6.2）
- 高斯步伐與 1/d 展開：`wick_pairings`／`wick_count`（$(2m-1)!!$）、`sim_gauss_moments`、`sum_identity`（$\frac34$）、`mean_1d`／`var_1d`（(6.61)(6.62)）、
  `eig_sim(d)`（$d=100,20,3$ 的特徵值模擬，$\xi=U^{\mathsf T}\eta$ 的技巧）、`onedee_table`
- Fixman：`gamma_density`（(6.73)）、`fixman_K`（閉式 $[\sqrt z/\sinh\sqrt z]^{d/2}$）＝`fixman_K_product`、`fixman_density`（數值反轉）、`fixman_mean_var`＝`fixman_moments_numeric`；`A_saw`（(6.77)）

`python -m combkit.walk_shape` 是自我檢查：每個結果兩種以上獨立算法、書上的數字（0.394274、(6.63)–(6.71) 的比值）、12 處筆誤的更正與 walk017 第 6 章場景卡上的每個數字（約 2 秒）。

### 4.2m `combkit.walk_saw`（Python＋numpy／scipy）

路徑積分與自迴避，《Elements of the Random Walk》第 7 章用的數學；正本在 walk017 專案
（`manim\projects\walk017\codes\utils\walk_saw.py`），用 `tools/sync_from_walk017.py` 複製過來。不依賴其他 combkit 模組（numpy、scipy.integrate／special／optimize）。
約定：二維正方格子（E、N、W、S）；「嚴格」自迴避＝$N+1$ 個點兩兩不同；平均場的格點數 $\mathcal N$（程式裡 `Ns`）、步數 $m$。
- 路徑和：`count1`、`count2`、`count_brute`、`split_terms`／`split_sum`（(7.3)：一維 $1\cdot1+2\cdot2+1\cdot1=6$、二維 $36$）、`multi_split`（(7.5)）、`gauss1`／`gauss_conv`／`conv_ratio`（Ex. 7.1：變異數相加；書上的前因子少了 3）
- 自迴避漫步：`saw_enum`（DFS＋對稱，$c_N$ 與 $\sum R^2$，$N\le14$ 約 0.2 秒）＝`SAW_KNOWN_C`（文獻）＝`saw_brute`（暴力列舉 $4^N$ 條）、`saw_R2`、`saw_frac`、`saw_list`（逐條點列）、`sample_saw`／`sample_rw`、`two_nu_eff`（→ $\frac32$）
- $1-f$ 展開：`ie_terms`（逐條漫步）＝`ie_terms_subsets`（逐個子集）＝`order1_formula`（一階）、`ie_partial`（部分和，最後＝$c_N$）、`weighted_count`、`order2_types`；
  弧線圖 `matchings`、`chord_count`（$(2k-1)!!$）、`is_irreducible`／`irreducible_count`（1, 2, 10, 74）、`dyson_counts`（$1/(1-I)$ 的係數＝$(2k-1)!!$）
- 生成函數與 Dyson：`convolve`、`gf_check`、`fourier_conv_error`、`dyson_partial`／`dyson_closed`（$1/(g_0^{-1}-\Sigma)$）、`sigma1_1d`（一維一階自能 $1/\sqrt{1-4z^2}$）、`g_dyson_1d`
- 冪次與平均場：`power_exp`（$1-l(4-d)/2$）＝`power_exp_count`、`loop_slope`（數值積分量冪次）、`G_MF`（erfcx 閉式）＝`G_MF_quad`、`cmf_ratio`（(7.59) 更正版，quad／梯形／拋物柱函數／鞍點）vs `cmf_asym`（$e^{-fm^2/\mathcal N}$）、`ex75`
- Flory：`flory_F`、`flory_Rstar`（解析）＝`flory_Rstar_num`（數值最大化）、`flory_slope`（＝$\frac3{d+2}$）、`NU_QUOTED`

`python -m combkit.walk_saw` 是自我檢查：每個結果兩種以上獨立算法、13 處筆誤的更正與 walk017 第 7 章場景卡上的每個數字（約 1 秒）。

### 4.2n `combkit.walk_scale`（Python＋numpy／scipy）

標度入門，《Elements of the Random Walk》第 8 章用的數學；正本在 walk017 專案
（`manim\projects\walk017\codes\utils\walk_scale.py`），用 `tools/sync_from_walk017.py` 複製過來。用相對 import 引用同套件的 `walk_gf`（Cauchy、冪級數係數、回原點條數）與 `walk_saw`（$c_N$、Flory）。
約定：長尾巴（Pareto）步伐 $P(\text{步長}>r)=r^{-y}$（三維 $p\propto r^{-3-y}$，書上 $r^{-5+\delta}$，$y=2-\delta$）；§8.1.2 的 $a=\chi(0)$（簡單立方 $a=2d$、$b=1$、$z_c=\frac1{2d}$）；重新標度 $s'=l_2s$、$\vec r\,'=l_1\vec r$。
- 非高斯：`moment2_trunc`（(8.2) 截斷的二階動差）、`chi_pareto`（QAWF 數值）vs `chi_small`（$1-Bq^y$，`B_pareto` 閉式＝`B_pareto_quad`）、`median_width`／`width_pred`／`width_slope`（固定種子；寬度 $\propto N^{1/y}$）、`trail`、
  `levy_density`（數值逆 Fourier）vs `levy_tail`（換變數的尾巴 $r^{-5+\delta}$；$y=1$ 即第 2 章 Cauchy）、`subst_integral`／`subst_closed`（(8.6)(8.7)，$w=kr$）
- 標度形式：`g_lattice`、`g_88b`／`g_88c`、`collapse`／`collapse_limit`（一維 $(z_c-z)g\to\frac2{4+x^2}$）、`g_general`／`gamma_numeric`（$\gamma=(2-\eta)\nu$）、
  `G_lattice_sc`（三維格子 $G$ 的 Bessel 積分）vs `G_yukawa`（$\frac3{2\pi}e^{-r/\xi}/r$）、`xi_88c`／`xi_lattice`
- 最陡下降：`ratio_exact`（一維二項式）vs `sd_ratio`（(8.20) 更正版；`book=True` 照書上少了 $1-\nu$）、`sd_delta`＝`sd_delta_num`、`fisher`（$\frac1{1-\nu}$）、`gamma_exp`、`growth`／`p_numeric`、
  `ratio_method`（二維 $c_N$ 的比值法：$\hat\mu\to2.638$、$\hat\gamma\to\frac{43}{32}$）、`theta`、`return_slope`
- 重新標度：`kin_factor`、`int_factor`（＝`rescale_check` 的數值）、`sa_amplitude`（$N^{(4-d)/2}$，上臨界維度 4）、`flory_l1`＝`flory_l1_num`、`nu_rescale`（$\frac3{d+2}$）、`ex88_*`（冪次型交互作用）

`python -m combkit.walk_scale` 是自我檢查：每個結果兩種以上獨立算法、7 處筆誤的更正與 walk017 第 8 章場景卡上的每個數字（約 1 秒）。

### 4.2o `combkit.walk_crit`（Python＋numpy／scipy）

標度與臨界現象，《Elements of the Random Walk》第 9 章用的數學；正本在 walk017 專案
（`manim\projects\walk017\codes\utils\walk_crit.py`），用 `tools/sync_from_walk017.py` 複製過來。用相對 import 引用同套件的 `walk_saw`（$c_N$、$\langle R^2\rangle_N$、重合點對數、配對）與 `walk_scale`（$\mu$、$\gamma$、$\eta$、$\nu$ 的引用值）。
約定：$J=k_B=1$、$K=J/T$、無因次外場 $H=h/T$；平均場 $m=\tanh(m/T)$（$T_c=1$）、二維 Ising $T_c=2/\ln(1+\sqrt2)$；Landau $F=\frac r2m^2+\frac u4m^4-hm$；O($n$) 小圖用 $|\vec S|^2=n$、權重 $\prod(1+K\vec S_i\cdot\vec S_j)$。
- 自發磁化：`mf_m`＝`mf_m_newton`、`onsager_M`（＝低溫展開 `onsager_lowT`）、`beta_slope`（0.5000、0.1250）、`ms_table`
- 對稱破缺：`rotation_spins`／`rotation_check`（(9.4) 在整體旋轉下不變）、`ising_exact`（逐一列舉：$Z$、$\langle|m|\rangle$、$P(M)$、外場）＝`ring4_closed`、
  `mc_run`／`flip_tau`／`mc_trace`／`mc_snapshot`（棋盤式 Metropolis、固定種子；$T=2$ 的翻轉等待 133、608、2151 sweep）、`mc_check_L4`（取樣器＝精確列舉）
- 指數與標度律：一維 Ising `ising1d_G`／`ising1d_xi`／`ising1d_chi`（＝轉移矩陣＝環的列舉）、`EXPONENTS`（平均場、二維 Ising、二維自迴避）＋`laws`（Rushbrooke、Fisher、hyperscaling、Widom；Fraction）、
  `book3d_alpha`（書上 Table 9.1 的 $\alpha=0.12$ 應為 0.19）、`widom_exponents`／`widom_G`／`widom_slopes`（Ex. 9.1–9.2）
- GLW：`fourier_check`（(9.30)–(9.32) 的離散版）、`landau_F`／`landau_min`、`ex94_*`（$\beta=\frac12$、$\Delta=\frac32$、$\alpha=0$）、`zmf_avg`（(9.34) 的有限體積積分）
- §9.4：`saw_gf`＝`saw_gf_realspace`（$\xi^2$ 的兩種列舉）、`coef_log`＝`coef_log_rec`、`coef_ratio`、`r2_ratio`（(9.41) 是 $z_c^{2\nu}$，書上印成 $z_c^\gamma$）
- $n\to0$：`hs_rhs`（(9.46)）、`hs_book72`、`visit_weight`／`intersection_factor`（每相交一次 $e^{-u/2}$）、`weak_saw_count`、`heat_kernel*`、`gauss_I`＝`gauss_I_quad`、`gauss_moment`、`wick4`、`wick_count`、
  `trotter_err`／`trotter_global`（Ex. 9.6）、`ex95_check`、`ladder_G`（＝`ladder_G_ising`、`ladder_G_xy`；$n\to0$＝`ladder_saw_sum`，只剩自迴避路徑）

`python -m combkit.walk_crit` 是自我檢查：每個結果兩種以上獨立算法、10 處筆誤的更正與 walk017 第 9 章場景卡上的每個數字（約 4 秒，其中 Metropolis 約 2 秒）。

### 4.2p `combkit.walk_cond`（Python＋numpy／scipy）

O($n$) 模型的平均場、自旋波與關在盒子裡的漫步，《Elements of the Random Walk》第 10 章用的數學；正本在 walk017 專案
（`manim\projects\walk017\codes\utils\walk_cond.py`），用 `tools/sync_from_walk017.py` 複製過來。用相對 import 引用同套件的 `walk_saw`（無限平面的 $c_N$、全部 $4^N$ 條漫步、(7.57) 的 $G_{MF}$）、`walk_crit`（$z_c=1/\mu$、指數表）、`walk_rec`（sc 的 $G_c$、回家機率）與 `walk_gf`（sc 的 $C(N;0)$）。
約定：$e^{-r}=z/z_c$；平均場 $f(\lambda)=e^{-N_0(\frac r2\lambda+\frac u4\lambda^2)}$、$\Gamma_{MF}=\frac{N_0}2\int_0^\infty f$（書上的 $\frac{N_0}4$ 是筆誤）；環面格點 $s=x+Ly$。
- 環面上的自迴避漫步：`torus_counts`（位元遮罩 DFS、8 重對稱；＝`torus_counts_plain`＝`torus_counts_brute`）、`torus_vs_inf`、`torus_first_diff`（$N=L$ 時少 4 條）、`GRAY_Q4`（$16\times5712=91392$）、
  畫圖用的 `torus_walks`／`torus_example`／`torus_segments`（越界的一步拆兩個半段）／`torus_lift`、`torus_mean_N`
- 平均場：`mf_I`（erfcx＝quad）、`gamma_mf`、`gamma_n`（有限 $n$ 的徑向積分＝拋物柱函數；$n\to0$ 的極限與極限順序）、`s_integral`（$2\pi i$ 不是 $i\pi$）、漸近、`fn3_check`（＝`walk_saw.G_MF`）
- 自旋波：`wall_M`／`wall_bvp`（牆邊的 $\tanh$）、`ex101_grad_check`、`ex102_coeffs`、`sw_X`／`sw_Xinv`／`sw_lambdas`（Fraction 精確）、`sw_check`、`mode_table`（$n\to0$ 時橫向重數 $-1$）、`gauss_n2_check`
- 相關洞：`D_box`（三維週期格子，FFT）＝`D_direct`＝`D_inf`＋`box_shift`（Ewald 常數 2.837297）、`coulomb_fit`（$-D\approx c_0-c/\Delta$、$c\approx\frac1{4\pi}$）、`D_cont`（Ex. 10.5）、`case1_check`；
  §10.4：`sc_prob`／`sc_visits`（＝`sc_visits_dp`）vs `erfc_form`（(10.83) 更正版）、`green_sc`（$\to\frac3{2\pi R}$）
- Redner–Reynolds：`torus_moments`／`torus_rho`（＝`torus_rho_fd`）／`torus_peak`／`torus_curve`、`mf_rho`／`mf_chi`（$\beta'=1$、$\gamma'=\alpha'=0$）、`rr_exponents`＝`table101`、`rr_laws`、`dc_mean_field`（$d_c=4$）

`python -m combkit.walk_cond` 是自我檢查：每個結果兩種以上獨立算法、11 處筆誤的更正與 walk017 第 10 章場景卡上的每個數字（約 4 秒，其中 5×5 環面的列舉約 1 秒）。

### 4.2q `combkit.walk_rg`（Python＋numpy／scipy）

標度、碎形與重整化，《Elements of the Random Walk》第 11 章用的數學；正本在 walk017 專案
（`manim\projects\walk017\codes\utils\walk_rg.py`），用 `tools/sync_from_walk017.py` 複製過來。用相對 import 引用同套件的 `walk_saw`（四方向步伐、全部 $4^N$ 條漫步、$2\nu_{\rm eff}$）與 `walk_crit`（$\nu$ 的已知值、指數表、Landau 的根、Widom 指數）。
約定：Landau 用 $\frac r2m^2+\frac u4m^4-hm$（$u=1$）；一維 Gaussian 鏈 $\sum[\frac r2S_i^2+\frac a2(S_i-S_{i+1})^2]$、$a=1$；抽格 $b=2$、連續 $b=e^\ell$；指數用 Fraction。
- 碎形：`koch_points`／`koch_counts`、`cantor_intervals`／`cantor_counts`、`mass_table`／`mass_radius_dim`（$n(R/3)=n(R)/4$ 精確 → $\ln4/\ln3$）＝`box_dim`（盒子計數）＝`replica_dim`（(11.6)）；
  `rw_rg2`＝`rg2_exact`（$\langle R_g^2\rangle=\frac{N(N+2)}{6(N+1)}$）、`rw_df`（→ 2）、`saw_df`（$1/\nu$）、`saw_df_eff`
- 被動的重整化：`landau_m`（＝二分法＝`walk_crit.landau_min`）、`landau_scaled`／`collapse_curve`（$y+y^3=x$ 的塌縮）、`mf_rescale_check`、`gauss_rescale_check`、`gauss_exponents`（Ex. 11.4）
- 一維 Gaussian 鏈：`square_check`（完成平方＝數值積分）、`decimate_gauss`、`rr_gauss`（$r''=r(r+4a)/a$）、`hh_gauss`、`ring_decimation_check`（環的行列式；(11.31) 應為 $N/4$ 次方）、`cobweb_points`、`small_r_table`、`chain_lambdas`
- 一維 Ising：`ising_A`／`ising_Kp`、`ex118`（加外場）、`ring_Z_brute`＝`ring_Z_transfer`＝`ring_Z_decimation`（(11.63) 的指數應為 $N/2^j$）、`x_map`（$x'=\frac{2x}{1+x^2}$）、`xi_ratio`（$\to\frac12$）、`free_energy_ratio`（$F\to-NJ$）
- 動量殼與流：`alpha_q`（$a(1-\cos q)$；書上 $-2a(1-\cos q)$）、`fourier_check`、`shell_rg`＝`shell_rg_steps`、`flow`＝`flow_numeric`、`pde_residual`（(11.24) 滿足 (11.87)）、`char_check`
- 不動點與指數：`toy_eigen`／`toy_flow`（＝矩陣指數）、`rg_exponents`（(11.105)–(11.108)）＝`rg_exponents_widom`＝`walk_crit.EXPONENTS`（Gaussian $d=4$、二維 Ising、二維自迴避）、`xi_from_flow`＝`xi_from_flow_numeric`

`python -m combkit.walk_rg` 是自我檢查：每個結果兩種以上獨立算法、8 處筆誤的更正與 walk017 第 11 章場景卡上的每個數字（約 1 秒）。

### 4.2r `combkit.walk_eps`（Python＋numpy／scipy）

重整化群的 ε 展開，《Elements of the Random Walk》第 12 章（全書最後一章）用的數學；正本在 walk017 專案
（`manim\projects\walk017\codes\utils\walk_eps.py`），用 `tools/sync_from_walk017.py` 複製過來。用相對 import 引用同套件的 `walk_saw`（$c_N$、`count2`）、
`walk_crit`（$\nu$ 的已知值、$z_c$、Flory 差距）與 `walk_rg`（$\ln4/\ln3$、複本公式）。
約定：遞迴方程把書上 (12.37) 的 $d$ 併進 $u$：$\frac{dr}{d\ell}=2r+\frac{Au}{1+r}$、$\frac{du}{d\ell}=\epsilon u-\frac{Bu^2}{(1+r)^2}$，$A=4(n+2)$、$B=4(n+8)$（Ising 12、36）；分數用 Fraction。
- 積掉自由度：`toy_Heff`（兩變數玩具，閉式＝數值積分）、`toy_coeffs`（$r'=r+\frac{12u}{1+r}$、$u'=u-\frac{36u^2}{(1+r)^2}$）＝`toy_coeffs_numeric`、`toy_Z`（$Z=A\,Z'$）；
  `shell_fraction`（$1-e^{-d\delta\ell}$）＝`shell_fraction_lattice`（數格點）、`rescale_factors`（(12.33) 的筆誤）
- 配對與連結叢集：`matchings`、`type_census`／`diagram_census`（列舉）＝`pair_factor`（(12:S-4)）＝`general_factor`（(12:S-6)，`ring_aut` 的 $f_3=6$）、`ring_weight`、`egf_check`；
  `lc_average`（數值積分＝所有圖＝連通圖的指數＝閉式）、`lc_order`、`lc_cumulants_rings`＝`lc_cumulants_moments`、`lc_multi`、`on_counts`（einsum：$2n+4$、$4(n+8)$）
- 遞迴與不動點：`beta`／`beta_book`、`fixed_point`（Fraction 精確，Ising $(-\frac\epsilon{6+\epsilon},\frac\epsilon{(6+\epsilon)^2})$）＝`fixed_point_numeric`、`jacobian`＝`jacobian_fd`、`eigen`、`lambda_r_closed`、
  `flow_line`／`flow_starts`、`r_critical`（二分法；Ex. 12.4）、`u_analytic`＝`u_numeric`（(12.41)）、`int_1248`（(12.48) 的筆誤）、`t_closed`＝`t_numeric`
- $\nu$：`nu_first`（$\frac12+\frac{(n+2)\epsilon}{4(n+8)}$）、`nu_unexpanded`、`nu_eigen`＝`nu_from_flow`、`flory_series`（$\frac3{6-\epsilon}$ 的展開）、`NU_3D_CITED`（只引用）
- 圖解法：`g_numeric`（(12.86)＝(12.39)）、`pc_exponent`（$u^2r^{d-3}$；書上 $2d-3$）＝`pc_numeric`（實空間 $\int G^3$ 的數值冪次）
- 全書回顧：`BOOK_RECAP`、`recap_numbers`、`BOOK_SCENES`（共 87 幕）、`scene_range`

`python -m combkit.walk_eps` 是自我檢查：每個結果兩種以上獨立算法、11 處筆誤的數值與 walk017 第 12 章場景卡上的每個數字（約 1.2 秒）。

### 4.2s `combkit.young_extras`（Python＋numpy）

youngart（Fulton《Young Tableaux》全書 60 張 4K 藝術桌布）裡可重複使用的計算：`patience(w)`（patience sorting 的堆號與一組最長遞增子序列）、`slide_path(T)`（拿掉左上角後一次 jeu de taquin 的洞的路徑與新表；evacuation 每一步）、`bump_routes(w)`（列插入的擠壓路徑與倒序行插入的路徑，得到同一個 P）、`shadow_lines(w)`／`four_corners(w)`（Viennot 影子線；從四個角各做一次，條數是 P 的第一列長／第一行長）、`rsk_rows(w)`（bisect 版 R-S-K，n 上萬也快）、`spectral_xy`（圖的譜嵌入）、`pipe_route(D, m, i, cs)`（pipe dream 的水管折線）、`ruling`／`line_meets_hyperboloid`（單葉雙曲面的兩族直線、四條線問題的兩條橫截線）、`ellipse_curve`／`line_curve`／`cubic_curve`＋`meet`（平面曲線的實交點，Bézout 的 d·e）。自我測試：`python -m combkit.young_extras`。

### 4.2t `combkit.sym_mat`（Python＋numpy／scipy／sympy）

Harter《Principles of Symmetry, Dynamics, and Spectroscopy》（Wiley 1993）第 1 章（矩陣代數與量子力學的複習）用的數學；正本在 harter_sym 專案（`manim\projects\harter_sym\codes\utils\sym_mat.py`），用 `tools/sync_from_harter_sym.py` 複製過來。精確值用 sympy（Rational、sqrt、I）。
約定：分析器轉 $\theta$ 的轉換矩陣是書上 (1.1.3) 的 $U(\theta)=\begin{pmatrix}\cos\frac\theta2&-i\sin\frac\theta2\\-i\sin\frac\theta2&\cos\frac\theta2\end{pmatrix}$；久期多項式取首一的 $\det(\varepsilon\mathbf1-M)$。
- 分析器與 Axiom 4：`U`、`T`（$T(\beta\leftarrow\alpha)$）、`T_real`、`pass_fraction`、`analyzer_chain`（密度矩陣；只留一通道／相干合併／量了走哪條）＝`axiom4`（振幅求和）、`analyzer_chain_num`、
  `series_table`（$0\to90\to180^\circ$：0、0、$\frac12$、$\frac14$）、`problem_111`、`zeno`（$\cos^{2n}\frac\pi{4n}$）
- bra／ket 與換基底：`elementary`、`ket_primed`、`change_basis`（$T\mathcal HT^\dagger$）、`outer`、`dag`、`is_unitary`、`to_np`
- 對角化：`secular`、`eigen_mult`、`minimal_poly`、`poly_at`（Hamilton–Cayley）、`hc_factors`（$\mathfrak p_j$）、`projectors`（$\mathcal P_j$，精確）、`mat_func`（$f(M)=\sum f(\varepsilon_j)\mathcal P_j$）、
  `eig_book`（左右本徵向量、對偶）、`adj_vectors`（伴隨矩陣法）、`joint_projectors`（對易矩陣）、`lagrange_basis`、`singular_values`、`iterate_angles`、`sqrt_all`、`secular_coeffs`（三種算法）
- 散射、密度矩陣、兩態拍頻：`S_EX`、`flux_in_out`、`rho_pure`、`purity`、`H2`、`populations`＝`populations_numeric`＝`psi_t`
- 耦合振子（Fig. 1.4.1）：`force_matrix`、`mass_matrix`、`accel_matrix`（$a=m^{-1}\mathcal F$）、`omega2`、`omega2_generalized`（`eigh(F, m)`）、`osc_analytic`＝`osc_numeric`、`beat_times`、`modes_symbolic`、`spring_force_matrix`
- 連續空間：`d1_matrix`（反對稱）、`fourier_matrix`、`delta_gauss`、`delta_integral`、`delta_deriv_integrals`（(1.5.10) 的符號）、`adjoint_fd`、`resolvent`、`resolvent_adj`、`contour`（圍道積分＝投影算符）、`contour_PN`
- 習題 1.1.1–1.2.8 的資料：`P121`、`P122`、`P124`、`problem_125`、`P126_M`／`P126_N`、`P127_*`、`shift_matrix`

`python -m combkit.sym_mat` 是自我檢查：每個結果兩種以上獨立算法、可數值確認的書上筆誤與 harter_sym 第 1 章場景卡上的每個數字（約 2 秒）。

### 4.2u `combkit.sym_abel`（Python＋numpy／scipy／sympy）

Harter PSDS 第 2 章（Abel 對稱群與對稱表示）用的數學；正本在 harter_sym 的 `codes\utils\sym_abel.py`，用 `tools/sync_from_harter_sym.py` 複製過來；最小方程的投影算符借用同一個套件的 `sym_mat`（相對 import）。
約定：運動方程 $\ddot x=-\mathcal Ax$；單擺環 $\omega^2(k)=b+2a(1-\cos k)$；$\hbar=1$；書上的筆誤（$a\equiv k/m\ell^2$、(2.5.3) 的 $2A+b$、(2.7.9) 少的 $b$、(2.8.1a) 的負號、(2.12.38b) 的 $D$ 符號等）都已更正，原印的寫法另有 `book=True` 或 `*_BOOK` 可比對。
- 群：`ROT3`、`D2_TABLE_BOOK`、`table_from_matrices`／`table_from_rows`、`axioms`、`assoc_failures`（「不是群」的 (2.2.11)：100 組不結合）、`cyclic_table`、`order_counts`、`GROUP_COUNTS`（引用值，64 階 267）、`abelian_count`／`abelian_types`（分割數）
- 投影算符與特徵標：`c2_projectors`（最小方程）＝`c2_projectors_char`、`cn_projectors_minimal`＝`cn_projectors_char`（精確，$n\le4$）、`cn_projectors_np`、`cn_char_table`、`rep_projectors`、`multiplicities`、`d2_projectors_product`＝`d2_projectors_char`、`outer_char_table`（Kronecker）、`abelian_char_table`、`is_cyclic`、點群 `POINT3`／`is_group`／`point_table`
- 耦合擺：`accel2`、`Modal`（$\ddot x=-\mathcal Ax$ 的解析解，給 updater）＝`ode_solve`、`beat_times2`、`detuned_max_transfer`、`lissajous`＝`lissajous_numeric`、`closure`（$t_{\rm LJ}$、拍數）、`ellipse_axes`、`phasors`、`accel3`／`reduce3`（部分約化）、`ring_matrix`／`ring_omega2`、`wave_vector`、`dispersion`、`brillouin`、`alias`、`broken_ring_matrix`＝`broken_bands`（聲學／光學帶）、`broken_standing`、`d2_matrix`／`d2_omega2`
- 波：`swr`、`gallop_psi`、`gallop_envelope`、`gallop_zeros`、`zero_velocity`（在 $c\Delta$ 與 $c/\Delta$ 之間）
- 量子：`rotor_matrix`／`rotor_block`／`rotor_bands`（$C_{12}$ 轉子）、`pair_exact`／`pair_pert`、`tight_fit`、`tb_matrix`／`tb_levels`、`mathieu_edges`＝`mathieu_edges_scipy`、`rotor_edges`、`square_well_G`＝FFT、Kronig–Penney `kp_half_trace`＝`kp_half_trace_ode`、`kp_edges`、`kp_gap_near`、`two_level`、`tunnel_populations`、`lz_formula`＝`lz_numeric`、方井 `s_matrix`＝`s_matrix_direct`、`phase_shifts`、`transmission`、`resonances`、`crossing_step`／`crossing_well`、`s_from_c`／`c_from_s`、`bound_geometric`＝`bound_fd`、`c_barrier`／`c_valley`、`wkb_cluster`、`wkb_vs_exact`
- 習題 2.3.3–2.12.3：`problem_233` … `problem_2123`（2.12.3 用節點計數 `line_levels`＝有限差分 `line4_fd`／`ring4_fd`）

`python -m combkit.sym_abel` 是自我檢查：每個結果兩種以上獨立算法、harter_sym 第 2 章場景卡與導讀上的每個數字（約 3 秒）。

### 4.2v `combkit.sym_nonabel`（Python＋numpy／scipy／sympy）

Harter PSDS 第 3 章（非 Abel 對稱群）用的數學；正本在 harter_sym 的 `codes\utils\sym_nonabel.py`，用 `tools/sync_from_harter_sym.py` 複製過來；借用同一個套件的 `sym_abel`（平面波轉子、單擺環、外積）（相對 import）。
約定：群乘積 $ab$ ＝ 先 $b$ 後 $a$；$C_n$ 的不可約表示一律 $\mathcal D^{k_n}(r)=e^{+2\pi ik/n}$；$C_{3v}$ 的鏡線 $\sigma_3$ 沿 $x$ 軸、$\sigma_2$ 60°、$\sigma_1$ 120°；書上的筆誤（(3.3.18) 的 $\varepsilon^*r^2$、Fig. 3.4.4 型 2 的向量、(3.4.24a) 的 $\varepsilon$ 號、(3.5.13) 的 ${}^\circ c_g$、NH₃ 的 (3.7.15)–(3.7.24) 與 p. 216 的擬合）都已更正，原印的寫法另有 `book=True` 或 `*_BOOK` 可比對。
- 有限群：`FiniteGroup(mats)`、`FiniteGroup.from_generators(gens)`（任何精確矩陣群）：乘法表、共軛類、正規化子、陪集與雙陪集、換位子群、類代數的結構常數與正則表示、類算子的最小方程、全對易冪等元（逐一分裂）、群代數（`ga_mul`、`ga_dag`…）、正則表示、子群分裂與基本算子 $P^\alpha_{ij}$、由基本算子求不可約表示、特徵標表（類代數＝跡）、頻率公式、相關（subduction）表、同構；`book_order`、`outer_table`（Kronecker）、`cn_chars`、`ga_tex`（群代數元素 → TeX）
- 具體的群：`C3V`、`D3`、`D4`、`C4V`、`D2D`、`D6`、`D3H`、`D3D`、`D2H`、`D4H`、`QUAT`（四元數群）與書上的表（`*_TABLE_BOOK`、`*_CHARS_BOOK`）
- Hamilton 轉：`quat`、`qmul`、`quat_to_rot`、`su2`、`hamilton_arc`、`hamilton_product`（半角弧頭尾相接＝四元數乘積＝兩次反射）、`d3_arcs`、`conjugate_rotation`、`body_product`（本體座標的反序）
- $C_{3v}$：`c3v_split_cv`、`c3v_elementary`、`c3v_irreps`（駐波＝幾何矩陣；圓形 $\mathcal D^{3^\circ}$）、`c3v_regular_T`（正則表示的塊對角化）、三擺的 `pendulum_frequencies`、`pendulum_trace_eigs`；六自由度彈簧質量模型 `six_dof_*`（第一列公式＝彈簧幾何、對稱約化、Fig. 3.4.4 的駐波、圓周運動）
- $D_n$ 位能裡的轉子：`dn_levels`（本徵向量的對稱定標記＝$m\bmod n$）、`dn_level_paths`、`dn_gap_2x2`、`dn_density`、`dn_zeeman`
- 氨 NH₃：`nh3_geometry`、`nh3_force`（12×12）、`nh3_rep`、`nh3_projector`、`nh3_cvectors`、`nh3_reduced`＝`nh3_reduced_formulas`、`nh3_secular`、`nh3_fit`、`nh3_ratio_fit`、`nh3_crossing`、`nh3_scan`、`nh3_modes`
- 習題 3.1.1–3.5.6：`problem_311` … `problem_356`、`d4_square_matrix`

`python -m combkit.sym_nonabel` 是自我檢查：每個結果兩種以上獨立算法、harter_sym 第 3 章場景卡與導讀上的每個數字（約 3 秒）。

### 4.2w `combkit.sym_oct`（Python＋numpy／scipy／sympy）

Harter PSDS 第 4 章（八面體對稱與誘導表示）用的數學；正本在 harter_sym 的 `codes\utils\sym_oct.py`，用 `tools/sync_from_harter_sym.py` 複製過來；有限群工具全部借用同一個套件的 `sym_nonabel`（相對 import）。
約定：群乘積 $ab$ ＝ 先 $b$ 後 $a$；元素名照書（`r1`…`r4^2`、`R1^2`、`R1`、`R1^3`、`i1`…`i6`；$O_h$ 的 `I.r1`…），$r_k$ 的軸是一個正四面體的四個頂點；**$C_4$ 照本章書上 $\mathcal D^{1_4}(R_3)=-i$**（與 `sym_nonabel` 的 $+i$ 相反，相關表不受影響）；
書上的筆誤（(4.1.7) 的 $c_i^5$、(4.2.18) 的前置因子、(4.2.28) 三個元素、(4.2.36) 的對角、(4.3.46)ₓ、(4.3.63)、(4.3.66)、(4.3.71)、(4.4.22) 兩個力常數、(4.4.33) 的 $j-b$ 等）都已更正，原印的寫法另有 `book=True` 或 `*_BOOK` 可比對。
- 群：`O`、`OH`（＝ $O\times C_i$）、`TD`（$\cong O$）、`TGRP`（$T$）、`TH`；Hamilton 弧 `nomogram_product`、四條體對角線的置換 `diag_perm`、`cycle_str`（$O\cong S_4$）
- 類代數 (4.1.6)、$c_i$ 的冪與最小方程 $c^5-40c^3+144c$、全對易冪等元、特徵標表 `O_CHARS`、`OH_CHARS`、`T_CHARS`（複數）
- 不可約表示 `irrep(α, g, basis)`：四條子群鏈 `"tetragonal"`（$O\supset D_4\supset D_2$）、`"trigonal"`（$D_3\supset C_2$）、`"c4"`、`"c3"`（行進波）；鏈的冪等元分裂 `chain_split`、`d4_idempotents`、`d3_idempotents`；
  子群 `SUB` 與相關表 `correlation(key)`（(4.2.42)–(4.2.48)、$D_{4h}$、$D_{3d}$）、`conjugates`
- 誘導表示 `induced`（(4.3.34)）、`induced_char`、`frobenius(key)`（矩陣的跡＝誘導特徵標公式＝相關表的行）；六點穿隧模型 `six_*`（$H+T+4S$、$H-T$、$H+T-2S$；投影＝陪集分解）；
  外場 `vq_*`（$D_{4h}$）、`vd_*`（$C_{4v}$）、`vb_*`（磁場 $C_4$，Peierls 相位模型）、`v111_*`（(111) 電場）與能階掃描
- 六氟化物 XF$_6$：21 個座標 `XF6_NAMES`、彈簧幾何的力矩陣 `xf6_force`（＝(4.4.22) 三列＋對稱 `xf6_force_from_rows`）、`xf6_rep`、`xf6_classify`、`xf6_projected`、`xf6_numeric`＝`xf6_formulas`、
  $T_{1u}$ 的 2×2 `xf6_t1u_matrix`／`xf6_secular`、`xf6_scan`（Fig. 4.4.5–4.4.6）、`uf6_fit`、`xf6_isotope`（SF$_6$ 1.0172、1.0065）、`xf6_t1u_vectors`、`xf6_modes`
- 量子振動：截斷的升降算子 `ladder`、`ladder_commutator`、`osc_levels`、簡併度 `degeneracy`＝`degeneracy_count`（Pascal 三角形）、`harmonic_states`、`state_count`、`turning_point`
- 習題 4.1.1–4.4.2：`problem_411` … `problem_442`、`xy4_fit`（$XY_4$ 的兩參數擬合）

`python -m combkit.sym_oct` 是自我檢查：每個結果兩種以上獨立算法、harter_sym 第 4 章場景卡與導讀上的每個數字（約 11 秒）。

### 4.2x `combkit.sym_rot`（Python＋numpy／scipy／sympy）

Harter PSDS 第 5 章（連續轉動群的表示與應用）用的數學；正本在 harter_sym 的 `codes\utils\sym_rot.py`，用 `tools/sync_from_harter_sym.py` 複製過來；譜分解、Hamilton 轉與 $O$ 的特徵標借用同一個套件的
`sym_mat`、`sym_nonabel`、`sym_oct`（相對 import）。約定：角度一律用度；$R(\alpha\beta\gamma)=R_z(\alpha)R_y(\beta)R_z(\gamma)$（實驗室的軸，最右先做）；
$\mathcal D^j_{m'm}=\langle jm'|e^{-i\alpha J_z}e^{-i\beta J_y}e^{-i\gamma J_z}|jm\rangle$（標準 Wigner 相位，基底 $m=j\ldots-j$）；書上的筆誤（(5.4.25)ₓ 的 $\frac{\sqrt6}2$、(5.4.35) 四格、
(5.5.17) 的因子 2、(5.6.26)–(5.6.27)、(5.7.14)、(5.7.26b)、(5.8.6)–(5.8.10) 等）都已更正，照印的另有 `*_BOOK`。
- $O_3$、$O_2$、$D_{\infty h}$：`o2_rot`、`o2_refl`、`o2_standing`、`dinfh_chars`、`dinfh_to_dnh`（＝ $m$ 規則）
- 轉動的參數：`euler_matrix`、`euler_from_matrix`、`euler_alt`、`darboux_matrix`（＝ 五個曲柄）、`euler_to_darboux`（(5.5.2)：$(50,60,70)\to[80.00,33.69,128.68]$）、`darboux_sequence`（Fig. 5.3.5 的 720° 序列）、
  `su2_euler`、`su2_darboux`、`su2_product`（(5.5.10)）、`lab_frame_product`／`body_frame_product`（本體操作的反序）
- 生成元與表示：`GX`、`GY`、`GZ`、`gz_projectors`（譜分解）、`small_commutator`（Fig. 5.4.2）、`jmat(j)`、`wigner_d`（Wigner 公式）＝ `D_expm`（矩陣指數）＝ `D_schwinger`（兩個振子）、
  `wigner_D`、`D_axis`、`d_sym`、`D_from_u`、`d_symmetry_checks`
- Stern–Gerlach：`sg_probs`、`sg_amps`、`mean_jz`、`cone_angle`、`cone_theta`；量子轉子：`rotor_ops`（本體 ＝ $J^*$）、`rotor_levels`（數值）＝ `rotor_formula`、`asym_matrix_formula`
- 球諧：`ylm` ＝ `ylm_from_D`、`addition_theorem`、`rotated_ylm`；分裂：`chi`、`o3_to_o`（＝ 24 個矩陣的跡）、`o3_to_d6`、`o3_to_y`、`o3_to_td`、`invariant_count`、`d_orbital_states`、
  `multipole_coeffs`、`v4_identities`、`sf6_levels`（SF$_6$ 型離心扭曲，含半整數 $J$）、`sf6_clusters`、助記輪 `WHEEL_*`、`wheel_read`、`wheel_o`（讀出的次序 ＝ 能階次序）
- 射線表示：`SpinAlgebra`（帶號乘法表、類算子、冪等元）、`D6S`（(5.7.4) 121 格）、`D2S`、`OS`（八面體）、`half_correlation`、`cn_spin_chars`、`dn_ray_irreps`
- $R_4$ 與 $U_3$：`r4_generators`、`r4_regular`、`r4_ladders`、`coulomb_shell`（$M\otimes1$、$1\otimes N$ 的 $n^2$ 維表示）、`coulomb_energy`、`kepler_check`、`runge_lenz_poisson`、
  `E3`、`su3_cartan`（六邊形的根）、`su3_weights`（半標準 Young 表）、`osc_shell`、殼層閉合 `COULOMB_CLOSURES`、`OSC_CLOSURES`
- 習題 5.1.1–5.6.2：`problem_511` … `problem_561`、`card_values()`（harter_sym 第 5 章場景卡的數字）

`python -m combkit.sym_rot` 是自我檢查：每個結果兩種以上獨立算法、harter_sym 第 5 章場景卡與導讀上的每個數字（約 5 秒）。

### 4.2y `combkit.symosc`（Python＋numpy）與 `combkit.draw.osc_draw`（ManimGL）

對稱群與耦合振盪子的小演示（symosc 專案，正本 `manim\projects\symosc\codes\utils\`，用 `tools/sync_from_symosc.py` 複製過來）。
- D3：`d3_matrix`、`K_d3`、`d3_chars_of`、`decompose`、`projector_d3`、`class_sum_values`（類和＝不可約表示的標籤）、`d3_freqs`、`beat`
- 破缺：`P_CYC`、`v_m`、`H_flux`／`flux_levels`（帶相位的耦合）、`gyro_freqs`／`gyro_freqs_numeric`（陀螺項，裂距 √3 g）、`precession`、`K_c2`／`c2_levels`
- Q8：`q8_mul`、`q8_inv`、`Q8_REP2`、`L`／`R`（左右乘法）、`K_q8`、`Q8_CHARS`、`q8_levels`、`q8_irrep_vector`、`q8_E_basis`（標籤 (L(i), R(i))）、`frobenius_schur`
- 畫圖 `osc_draw`：`osc_triangle`、`spring`、`masses_updater`、`radial_bars`、`phasor(s)`、`level_diagram`、`q8_positions`、`q8_graph`

`python -m combkit.symosc` 是自我檢查（暴力積分＝公式、陀螺項的解析式＝一階化的本徵值、左右乘法互換、四元數型的 K 在 E 上是常數）。

### 4.2z `combkit.sym_prod`（Python＋numpy／scipy／sympy）

Harter PSDS 第 6 章（表示的乘積：耦合係數、張量、Wigner–Eckart、光譜選擇規則、Jahn–Teller）用的數學；正本在 harter_sym 的 `codes\utils\sym_prod.py`，用 `tools/sync_from_harter_sym.py` 複製過來；
有限群、八面體 irreps 與 XF$_6$ 模型借用同一個套件的 `sym_nonabel`、`sym_oct`、`sym_rot`（相對 import）。約定：數值的 irrep 組 `IrrepSet`（`oset(basis)`、`ohset(basis)`、`d4set`、`d2set`、`d3set`、`c3set`、`tset`、`qset`、`c3vset`）；
**耦合係數 `cg(S, a, b, gammas)` 用書上 (6.1.18b) 的相位約定**（每一份取 $N_{nkl}\ne0$ 的第一組，$\mathcal C_{kl,n}=\sqrt N>0$），書上的七張表 (6.1.19c)、(6.1.23)、(6.1.26)、(6.1.30)、(6.1.35a,b)、(6.1.36) 逐格相同（`cg_book`、`compare_table`）；
書上的筆誤（(6.1.29)–(6.1.30) 的 $d=-\sqrt2c$、(6.1.36) 的表頭、(6.3.28)ₓ、(6.3.47)、(6.4.8)、(6.4.15b) 的 $1/\ell^\gamma$、(6.5.1)、(6.5.21) 的 $2\Gamma$、(6.7.15) 等）都已更正。
- 兩粒子與外積群：`site_perm`、`outer_op`、`outer_frequencies`、`kron_example`、`two_particle_levels`（＝ 36×36 對角化）、`pair_V`、`t1u_split`（耦合係數 ＝ 直接對角化）
- 耦合係數：`cg`、`cg_norms`、`cg_reduces`、`factorization_lemma`、`unitarity_check`、`solve_6129`（(6.1.27b) 的未知數）、`d2_table`；irrep 三型 `fs_indicator`（Frobenius–Schur）＝ `irrep_type`（不變雙線性型）、`sym_squares` ＝ `cg_symmetry`
- 張量與固體：`unit_tensors`、`tensor_components`、`poly_from_tensors`、`stress_examples`、`elastic_counts`（暴力法）＝ `elastic_counts_chars`、`elastic_tensor`、`moduli` ＝ `moduli_numeric`、
  `spring_model` ＝ `spring_model_bonds`（鈣鈦礦彈簧逐根加總）、`anisotropy`（Kittel 的常數）；$C_{3v}$ 的場 `c3v_field`、`p3_12`、`striction_counts`
- 算子：`six_invariants`、`six_from_levels`、`param_count` ＝ `commutant_count`、`we_check`（六井的偶極矩陣元 ＝ 耦合係數 × 約化矩陣元）、`we_complex_check`（複係數時共軛的位置）
- 光：`lorentz_steady`、`lorentz_transient`、`lorentz_closed` ＝ `lorentz_numeric`（scipy）、`lorentz_trace`、`smith`、`epsilon`、`book_examples`、`rayleigh`、`phasor_points`；
  XF$_6$ 的 `xf6_selection`（特徵標）＝ `xf6_selection_numeric`（偶極、鍵極化率的導數）
- 泛音與 Jahn–Teller：`overtone`（Newton 遞迴 ＝ 單項式基底）、`pascal`、`combination`；`jt_matrix`、`jt_sheets`、`renner_extrema`、`jt_eigvec_track`（繞一圈 −1）、
  `jt_vibronic_levels`（二維振子基底）＝ `jt_radial_levels`（更正的 (6.7.15)）、`jt_effective`
- 習題 6.1–6.6：`problem_61` … `problem_66`（含 $D_{6h}$ 的 `d6h_group`、`d6h_chi`）、`card_values()`（harter_sym 第 6 章場景卡的數字）

`python -m combkit.sym_prod` 是自我檢查：每個結果兩種以上獨立算法、harter_sym 第 6 章場景卡與導讀上的每個數字（約 6 秒）。

### 4.2z2 `combkit.sym_coup`（Python＋numpy／scipy／sympy）

Harter PSDS 第 7 章（連續轉動群的表示乘積：$R_3$ 耦合係數、張量算子、轉子的 RE 曲面、旋量與偏振、分子軌域）用的數學；正本在 harter_sym 的 `codes\utils\sym_coup.py`，用 `tools/sync_from_harter_sym.py` 複製過來；
$J$ 矩陣、$\mathcal D^j$、球諧與 SF$_6$ 能階借用 `sym_rot`，$O$ 群與誘導表示借用 `sym_oct`（相對 import）。約定：Condon–Shortley 相位；乘積基底 $(m_1,m_2)$ 由大到小；約化矩陣元照書上的 $C^{k\,j_2\,j_1}$ 次序。
書上的筆誤（(7.1.6a)、(7.1.15)、(7.1.17)、(7.1.26)、(7.2.7)、(7.2.9)、(7.2.54)、(7.3.20)、$T_{1u}$／$T_{2u}$ 的標記、(7.3.37b)、Fig. 7.4.2、(7.4.20)、(7.4.24)、(7.5.5e)、(7.5.13)、(7.5.20)、(7.5.23)–(7.5.24)、(7.6.13)、(7.6.32a)、(7.6.40)、(7.6.47)、苯與丁二烯等 79 列）都已更正。
- 耦合係數：`cg`（sympy）＝ `cg_racah`（(7.2.57)）＝ `cg_lowering`（降算子）＝ `cg_float`（大 $J$）＝ `boson_cg`（Schwinger 玻色子 (7.2.54)）；`cg_table`、`stretched_cg`、`threej`、`threej_symmetries`、`sixj` ＝ `sixj_from_3j` ＝ `sixj_from_cg`、`factorization_check`（Euler 角數值積分）
- 原子：`hyperfine_matrix`、`hyperfine_numbers`（21 cm）、`two_electron_terms` ＝ `terms_by_symmetry`（Pauli）、`spin_orbit`、`dirac_level`、`fine_structure`、`p2_levels`（LS→jj）、`cg_curve`、`classical_range`（向量錐）
- 張量：`table_727`、`rr_tensor`、`tensor_T`、`unit_v`、`v_table`（Table 7.1–7.2）、`mixed_table`（Table 7.4）、`elementary_expansion`、`we_v_check`、`we_operator_check`、`crystal_matrix`、`crystal_levels`（O 標記）＝ `crystal_direct`（球諧積分）、`reduced_X`、`r4_hydrogen`、`d2_factor`（$6j$）＝ `d2_factor_numeric`
- 轉子：`re_rigid`、`rigid_levels`（D2 標記）、`fig742`、`rigid_correlation`、`d2_induced`、`octa_re`、`octa_clusters`（$C_4$／$C_3$ 叢與分裂樣式的擬合）、`t46_operator`、`t46_clusters`、`re46`、`sphere_contours`（球面上的 marching squares）、`rigid_paths`、`octa_paths`、`re46_paths`
- 旋量與振子：`spinor_euler`、`spin_vector`、`h_to_omega`、`evolve` ＝ `crank_evolve`、`lissajous`（解析）＝ `lissajous_numeric`（scipy）、`stokes_of`、`stokes_circular`、`stokes_linear`、`ellipse_card`、`beat`、`closure` ＝ `closure_numeric`、`anharmonic_fixed_points`、`osc_re`、`local_mode_levels`
- 分子：`h2p_integrals` ＝ `h2p_quadrature`（球體座標）、`h2p_V` ＝ `h2p_V_generalized`、`two_center`（兩中心 Coulomb 積分的多極展開）、`h2_integrals`、`hl_energy`、`h2_generalized` ＝ `vb_matrix` ＝ `mo_matrix`（更正後同本徵值）、`fig763_levels`、`hybrid_angle`、`xy2_hybrids`、`benzene`、`butadiene`、`octa_sigma`、`ligand_states`
- `card_values()`（harter_sym 第 7 章場景卡的數字）

`python -m combkit.sym_coup` 是自我檢查：每個結果兩種以上獨立算法、harter_sym 第 7 章場景卡與導讀上的每個數字（約 25 秒）。

### 4.2z3 `combkit.sym_dyn`（Python＋numpy／scipy／sympy）

Harter PSDS 第 8 章（半古典與量子動力學：接觸轉換、作用量與波前、相干態、波包與自相關、半古典輻射、兩能階、量子化的光、Jaynes–Cummings）用的數學；正本在 harter_sym 的 `codes\utils\sym_dyn.py`，
用 `tools/sync_from_harter_sym.py` 複製過來；$J$ 矩陣與 $\mathcal D^j$ 借用 `sym_rot`，自旋向量、曲柄向量、轉子能階借用 `sym_coup`（相對 import）。約定：諧振子 $\hbar=\mu=\omega=1$；兩能階照書上 (8.5.5) 的矩陣、$\Delta=\varepsilon-\Omega$；
JC 的下能階 1 = ↓、上能階 2 = ↑。書上的筆誤（(8.1.27)、(8.1.30b)、(8.2.1)、(8.2.15a)、(8.2.21)、(8.3.3)、(8.3.20)–(8.3.22)、(8.3.32)、(8.4.14)、(8.4.18a)、(8.4.37)、TRK、(8.5.10)、(8.5.21)、(8.5.32)、Fig. 8.5.3 的 $2r$、(8.6.3)、(8.6.20d)、(8.6.31) 的 $1/2\pi$、(8.7.8)、CSRS 的 $\delta/2$ 等 71 列）都已更正。
- 接觸轉換與作用量：`legendre_numeric`、`line_family`、`line_envelope`、`circle_envelope`、`SP_closed` ＝ `SP_initial` ＝ `SP_numeric`、`SH_closed` ＝ `SH_numeric`、`fall_checks`、`trajectory`、`caustic`、`wavefront`、`fig816_curves`、`orthogonality`、`semiclassical_check`、`wkb_ratio`、`huygens_card`
- 相干態：`ladder`、`xp_ops`、`disp_D`、`boost_B`、`Q_op`、`bch_check`（照印的 $+\alpha^*a$ 不么正）、`coherent_cn` ＝ `coherent_numeric`、`coherent_stats`、`ho_eigfun`、`packet_closed` ＝ `packet_sum` ＝ `packet_split_operator`、`SH_ho`
- 波包與譜：`snapshot_sum`、`snapshot_error`（$c_{15}/c_5=0.0299$）、`ac_ho`、`ftac`、`ho_maslov`（$E_{FT}=E_{SC}-2\pi\alpha/\tau$）、`rotor_exact`、`rotor_localized`、`rotor_sc`（自旋相干態 TDVP：重現書上 $E_{SC}=53.134$ 與 (8.3.31) 的係數）、`rotor_ebk`
- 輻射：`gauge_check`（sympy：$A\cdot p\leftrightarrow E\cdot r$）、`hamiltonian_check`、`S_amp`、`spectral_card`、`first_order_check`、`golden_rule_check`、`ho_strengths`、`h_strengths` ＝ `h_box_strengths`（氫 1s 的 TRK）
- 兩能階：`crank`、`h_lab`、`evolve_lab`、`spin_precession`、`rotating_check`、`rabi` ＝ `rabi_numeric`、`floquet_population`、`bloch_siegert`（Floquet：$r^2/4\varepsilon+r^4/64\varepsilon^3$）、`bloch_steady` ＝ `bloch_numeric`、`thermal_sz`、`dressed`、`ac_stark`、`circle_geometry`、`adiabatic`（＝ Landau–Zener）
- 量子化的光與 JC：`photon_elements`、`mode_energy_check`、`angular_sum` ＝ `angular_sum_mc`、`einstein_A` ＝ `einstein_A_gauss`、`h2p_A`（$6.2683\times10^8$ s⁻¹，約化質量 $6.2649\times10^8$）、`golden_A_numeric`、`number_vs_coherent`、`jc_matrix`、`jc_block`、`jc_levels`、`jc_splitting`、`mollow`、`mollow_jc`、`jc_ladder`
- `RECAP`（Harter 全書八章的回顧表）、`card_values()`（harter_sym 第 8 章場景卡的數字）

`python -m combkit.sym_dyn` 是自我檢查：每個結果兩種以上獨立算法、harter_sym 第 8 章場景卡與導讀上的每個數字（約 15 秒）。

### 4.2z4 `combkit.harter_demos`（Python＋numpy／scipy／sympy／matplotlib）

Harter PSDS **全書（第 1–8 章）的演示庫**：書上每一個小節至少一個演示函式，共 236 個（第 1–8 章：28、30、28、26、34、30、30、30），1276 項核對。
正本在 harter_sym 的 `codes\demos\`，用 `tools/sync_from_harter_sym.py` 整包複製過來；數學借用 `combkit.sym_mat` … `combkit.sym_dyn`
（`core.load("sym_xxx")` 在 harter_sym 裡取 `utils.sym_xxx`，在這裡取 `combkit.sym_xxx`）。不 import manim。

- 每個演示是一個函式，關鍵字參數有書上例子的預設值，回傳 `Demo`：`.values`（動畫要用的每一個數字與陣列）、`.lines`（一步一行的中文說明，引書上式號）、
  `.checks`（每個演示至少兩項，至少一項是獨立的第二種算法）、`.ok`、`.report()`、`.figure()`／`.save(路徑)`（matplotlib 圖，微軟雅黑字型）。
- `from combkit.harter_demos import ch8`；`d = ch8.jc_collapse_revival(nbar=20)`；`print(d.report())`；`d.save("jc.png")`。
- `core.selftest()`（全書跑一遍，約 17 秒）、`core.gallery(章, 資料夾)`（一章的圖拼成接觸表）、`core.coverage()`（小節 ↔ 演示，同 `harter_demos/COVERAGE.md`）。
- 各章模組的 `SECTIONS`：書上每一小節的代號與標題；`REGISTRY`：`"ch3.class_algebra"` 形式的鍵 → 演示函式。

`python -m combkit.harter_demos_selftest` 是自我檢查：跑全書 236 個演示的每一項核對，並確認每一小節都有演示。

### 4.2z5 `combkit.at_cells`、`combkit.at_pi1`、`combkit.at_homology`、`combkit.at_cohomology`、`combkit.at_homotopy`、`combkit.at_stable`、`combkit.at_cohomology_x`、`combkit.at_appendix`（Python＋numpy／sympy）與 `combkit.hatcher_demos`

Hatcher《Algebraic Topology》第 0 章（hatcher_at 專案，動畫 A001–A008）的數學：正本在 hatcher_at 的 `codes\utils\at_cells.py`，
`tools/sync_from_hatcher_at.py` 複製過來（之後各章的 `at_*.py` 也自動同步）。不 import manim；`python -m combkit.at_cells` 自我測試（0.4 秒）。

- 胞腔計數 `Cells`（各維胞腔數、$\chi$）與運算：積（多項式相乘）、楔和、對子複形取商、懸垂、錐、聯、粉碎積；標準空間 $S^n$（兩種胞腔結構）、$\mathbb RP^n$、$\mathbb CP^n$、$M_g$、$N_h$、
  例 0.8–0.10 的空間、兩房屋子（書上的 29、51、23）。
- 多邊形邊字 `polygon_surface("a b a^-1 b^-1")`：頂點類（`vertex_classes(w, "uf")` 聯集–查找 ＝ `"trace"` 半邊追蹤）、$(V,E,F)$、$\chi$、可定向性、邊界圓數、曲面名稱。
- 圖：生成樹（BFS ＝ Kruskal）、壓掉生成樹剩 $E-V+c$ 個圓；字母圖的洞數；粗字母與兩洞圓盤的纖維（形變收縮）；曲面參數式；Prop 0.16 的徑向投影（公式 ＝ 精確分數 ＝ 二分法）；
  黏貼映射 $z\mapsto z^k$ 的次數（角度展開 ＝ 穿越計數）；`screen_numbers()["A00x"]` 是動畫每一幕畫面上的數字；習題 1、2、14、15、18、19、20、24、25、29 的可算部分。

`combkit.at_pi1`（第 1 章，動畫 A101–A117；`python -m combkit.at_pi1` 自我測試）：繞數（展開角度 ＝ 積分）、多項式像的繞數 ＝ 圓內根數、環繞數（Gauss 積分 ＝ 交叉點符號）、Borromean 環與環面紐結的參數式；道路的積與重新參數化、V 形正方形的同倫；自由群與自由積的約化字、群表示的交換化（Smith 標準形）、Todd–Coxeter；van Kampen 的例子（$M_g$、$N_g$、$G_{m,n}$、立方體圖秩 5）；8 字的覆疊 `Cover`（a、b 兩個置換）與書上 p. 58 的 14 個覆疊 `BOOK_COVERS`：Schreier 基、正規性、deck 群、`cover_layout`（畫圖座標）、`cover_representatives(n)`（連通 $n$ 葉覆疊模共軛：$n=2,3$ 有 3、7 個）、分形樹、$T_{m,n}$；$S^\infty$ 的收縮、bar 記號、Baumslag–Solitar。

`combkit.at_homology`（第 2 章，動畫 A201–A217；`python -m combkit.at_homology` 自我測試約 6 秒）：自己寫的整數 Smith 標準形（含變換矩陣與步驟紀錄，`smith`；`smith_sympy_diag` 對照 sympy）、鏈複形 `ChainComplex`（`homology` 給自由秩＋撓係數＋代表元、$\mathbb Z_p$／$\mathbb Q$ 係數、相對、張量）、$\Delta$-複形 `DeltaComplex`（面黏合、邊界矩陣、$\partial\partial=0$）與書上的例子（$X_1$–$X_4$、$T$、$\mathbb RP^2$、Klein 瓶、降落傘、2.1 習題 6–9）、胞腔鏈複形（$M_g$、$N_g$、$\mathbb RP^n$、$\mathbb CP^n$、$T^3$、$K\times S^1$、零調空間、Moore 空間、透鏡空間）、重心細分與稜柱、度數與局部度數、Mayer–Vietoris（`klein_mv`）與映射環面、Lefschetz 數、$S^1$ 的單純逼近。

`combkit.at_cohomology`（第 3 章正文，動畫 A301–A314；`python -m combkit.at_cohomology` 約 2 秒）：上鏈複形、上同調直接算 vs 萬有係數定理（$\mathrm{Hom}\oplus\mathrm{Ext}$）、$\Delta$-複形上的杯積 `cup`（前面／後面）、Leibniz 與分次交換的核對、曲面的杯積矩陣 `surface_cup_matrix`／`nonorientable_cup_matrix`、$S^1\cup_me^2$ 的 $\alpha^2$、截斷多項式／外代數／除冪代數的乘法表、Künneth 的 Poincaré 級數、Pascal mod 2 與 Hopf 的 $2^r$、James 約化積、定向與基本類、卡積 `surface_cap`、Poincaré 對偶的 Betti 對稱、相交形式 `form_invariants`（行列式、奇偶、簽名；$S^2\times S^2$ 的單純模型）、Alexander 對偶的秩、$X_{m,n}$ 的嵌入障礙。

`combkit.at_homotopy`（第 4 章正文 4.0–4.3，動畫 A401–A417；`python -m combkit.at_homotopy` 約 2 秒）：$\pi_i(S^n)$ 表（`pi_tex`）、長正合序列核對、Hopf 纖維與環繞數（Gauss 積分＝交叉點）、Freudenthal、Hurewicz、$K(G,n)$、胞腔逼近的網格、Whitehead 積、Bott 表、穩定莖與 $p$ 進尺、Postnikov 塔與阻礙。
`combkit.at_stable`（第 4 章附加主題 4.A–4.L，動畫 A418–A431；約 4 秒）：自由同倫類計數、Hopf 不變量、最小胞腔結構、Leray–Hirsch／Thom／Gysin、Brown 與譜、神經定理、Eckmann–Hilton 對偶、穩定分裂、James 與 EHP、Dold–Thom、Steenrod 平方（`sq_rp`、`sq_cp`）、Adem 關係（`adem`、`admissible`）、Steenrod 冪。

`combkit.at_cohomology_x`（第 3 章附加主題 3.A–3.H，動畫 A315–A328；約 1.5 秒）：Tor 與同調的萬有係數、胞腔叉積與一般 Künneth（`e3b4`）、Hopf 代數（餘乘法、原始元素、除冪代數、Lucas）、$SO(n)$ 的 mod 2 與整數同調、Stiefel 流形（`stiefel_homology`）、Bockstein、正向／反向極限與 $p$ 進整數（`padic_residues`）、lim¹ 與 Milnor 序列、轉移、Weyl 群的階（`weyl_order`）、局部係數與扭曲對偶。

`combkit.at_appendix`（附錄，動畫 A901–A907；約 1.2 秒）：實數線上緊集碰到的胞腔（`line_cells_met`）、夏威夷耳環、子複形的鄰域與 PA.4 的時間表、Dowker 的乘積反例、二進方塊（`dyadic_cells`）、錐的嵌入、緊開拓樸與有限空間（`FiniteSpace`、`continuous_maps`、`exp_law`）、映射柱的徑向收縮（`cyl_retract`）、單純集的非退化單形計數。

`combkit.hatcher_demos` 是 hatcher_at `codes\demos\` 的複本（Hatcher 演示庫；`core.py` 與 `harter_demos` 同一套 `Demo` 介面，`core.load("at_cells")` 在這裡取 `combkit.at_cells`）：
第 0 章 37 個演示、170 項核對（0.1–0.5 每小節 3–6 個、習題 13 個）、第 1 章 44 個演示、127 項核對（1.0–1.B 每節 3–6 個、習題 18 個）、第 2 章 59 個演示、138 項核對（習題 26 個）、第 3 章（正文＋3.A–3.H）96 個演示、248 項核對、第 4 章（正文＋4.A–4.L）117 個演示、254 項核對、附錄 20 個演示、66 項核對（`app.py`），`from combkit.hatcher_demos import ch0`；`d = ch0.polygon_word("a b a b^-1")`；`d.report()`、`d.save(路徑)`。
`python -m combkit.hatcher_demos_selftest` 跑每一個演示的核對。

### 4.2z6 `combkit.sprite_dance`（Python＋numpy＋Pillow＋ffmpeg，不需要 manim）

「短片當舞者」的合成器（harterart《萬花筒之舞》，1.47.0）：`Sprite(clip, t0, t1, pos, size, ang, hue, alpha, shake, build)`——位置、大小、角度（度）、色相（度）、透明度、震動（像素）都是出場後秒數 τ 的函數或常數（座標以 1280×720、y 向下為準）；`ClipCache(meta)`（`meta(clip) → (路徑, 生成結束秒數, 運動結束秒數)`，解碼到運動結束、依解析度快取；`build=True` 先播生成段，之後在運動段來回播，所以永遠循環得起來）；`draw_sprite`（一次仿射變換只取看得到的部分＋色相旋轉矩陣 `hue_mat`＋濾色疊加，黑底短片疊起來不會有方框）；`background`（放射漸層＋星）、`text_img`／`paste_text`（發光文字）、`render_video(out, sprites, total, clips, k, fps, overlay=…)`（逐格合成，ffmpeg 寫 mp4）。

### 4.2z7 `combkit.ring_ovm`（Python＋numpy）與 `combkit.draw.ring_draw`（ManimGL）

Sugiyama et al. (2008) 環形道路自發塞車的模型（正本在 `manim\projects\sugiyama_ring\codes\utils\`，用 `tools/sync_from_sugiyama_ring.py` 同步）。
- `Config()`：$N=22$、$L=230$ m、車長 4.5 m、靜止安全距離 2.5 m、$\tau=0.15$ s、反應時間 $\tau_r=0.3$ s；`BASELINE` 是無延遲的 $\tau=0.46$ s。
- `simulate(cfg)`／`run(cfg)`（有快取）：延遲微分方程 $\tau\dot v_i(t)=V(s_i(t-\tau_r))-v_i(t)$ 的 RK4（過去車距用三次 Hermite 插值）；`validate` 檢查相撞。
- `linear_growth_rates(cfg, q)`：特徵方程 $\tau\sigma^2+\sigma=V'e^{-\sigma\tau_r}(e^{iq}-1)$ 的根（從 $\tau_r=0$ 的閉式解沿 $\tau_r$ 延續，步數自動加密）；`fastest_mode`、`mode_table`、`finite_n_threshold`、`c_lin`、`d_eff`。
- `wave_diagnostics(sim)`：飽和塞車波的車間延遲 $\Delta t$、恆等式 $c=\langle v\rangle-(L/N)/\Delta t$、Newell $c=-h_{\rm jam}/\Delta t$、塞車團數；`jam_centers`（每團一個中心）。
- `screen_numbers()`、`check()`：動畫與導讀用到的數字與自我測試（`python -m combkit.ring_ovm`）。
- `draw.ring_draw`：`RingRoad`（路座標→畫面點，逆時針＝前進）、`CarSet`（小車，顏色＝車速；`style="doro"` 需要 sugiyama_ring 的小圖，未複製）、`SimClock`（用 ValueTracker 播模擬）、`SpaceTime`（時空圖：世界線＋塞車中心）、`speed_color`、`source_tag`。

### 4.2z8 `combkit.ds_core`、`combkit.ds_ode`、`combkit.ds_planar`、`combkit.ds_species`、`combkit.ds_limit`、`combkit.ds_hamilton`、`combkit.ds_bifur`、`combkit.ds_chaos`、`combkit.ds_poincare`、`combkit.ds_lcbif`、`combkit.ds_hilbert`、`combkit.ds_delay`（Python＋numpy／scipy／sympy）與 `combkit.draw.ds_draw`（ManimGL）

Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）的動畫（正本在 `manim\projects\lynch_ds\codes\utils\`，用 `tools/sync_from_lynch_ds.py` 同步）。
- `ds_core`（全書共用）：`rk4`、`solve`／`solve_in_box`（出框就停）、`linear_flow`（$e^{At}x_0$）、`saddle_manifolds`、`field_samples`、`nullcline_points`、`equilibria`（fsolve 多起點＋去重）、`jacobian`、`classify`（鞍點／節點／焦點／中心／退化／奇異／非雙曲＋特徵值與整數化特徵向量）。
- `ds_planar`（第 3 章）：例 3.1–3.13 的系統 `EX1`…`EX13`（附解析 Jacobian、平衡點、TeX）、彈簧 `spring(mu)`、`trace_det_region`、`canonical`（$J_1$–$J_4$）、SIR 的閾值／守恆量／$I_{\max}$、兔子模型的滅絕分界、`card_values()`；`check()` 用兩種算法核對並驗證書上的 5 個錯誤（`python -m combkit.ds_planar`）。
- `ds_species`（第 4 章，純 numpy 的 RK4；scipy 只在 `check()` 當第二種算法）：競爭物種 `competing(...)`（$O,P,Q,R$、$C_1$–$C_3$、零斜線直線）、圖 4.1 的 `COMP_A`／`COMP_B`、習題 4.1 `EXER1`、四種零斜線排列 `ARRANGE` 與 `outcome`（截距判斷 vs 積分）、鞍點分界線 `separatrix`、推零斜線的家族 `comp_b`／`comp_k`；Lotka–Volterra `LV`（參數由圖反推）、守恆量 `lv_logK`、閉軌範圍 `lv_extent`、週期 `lv_period`（事件法 vs $\oint dx/\dot x$）、擾動 `lv_perturbed`；Holling–Tanner `HT25`／`HT05`、Hopf 值 `ht_hopf_N`（0.782）、極限環 `ht_limit_cycle`（截面 vs FFT，19.14）；宿主–寄生–掠食者 `HP_BOOK`（極限環）、`HP_EXTINCT`（$\theta=1$ 兩者滅絕）、`HP_NOPARA`；`card_values()`；`check()` 也驗證書上 3 個錯誤（`python -m combkit.ds_species`，約 6 秒）。
- `ds_limit`（第 5 章，LSODA／Radau，stiff 系統安全）：Rayleigh、van der Pol（`vdp` 正確符號、`vdp_printed` 照書上 (5.13) 印反的符號）、FitzHugh–Nagumo `FHN_BOOK`、同心圓 `polar_cycles`、半穩定 `semistable`、例 5.2 的矩形與小橢圓 `ex2_*`、例 5.3、例 5.5(a)–(e)、例 5.6（正確的 $\psi=|y|^{-3/2}$）、14 次 Liénard `lienard14`；`cycle_stats`（截面 vs FFT）、回返映射 `first_return`、`find_cycles_lienard`（圍著原點 6 個環，穩定環正向、不穩定環反向積分，$\oint\operatorname{div}X\,dt$ 判穩定性）、`index_along`（指標）、`div`／`weighted_div`、`closed_flux`／`div_area`（Green 定理）、攝動 `ex7_*`、`duffing_*`（$x_P$、$x_{LP}$）、`R_slow`、`vdp_ms`（多尺度）；`card_values(*parts)`；`check()` 驗證書上 8 個錯誤（`python -m combkit.ds_limit`，約 1 分鐘）。
- `ds_hamilton`（第 6 章；一律 LSODA＋終止事件，會爆掉的系統也不會當掉）：由一個函數產生流的 `EnergyModel`（`hamiltonian`、`gradient`：沿等高線走或往下走）、單擺 `pendulum`（週期的橢圓積分 vs 事件法、分界線解析解）、阻尼單擺 `damped_pendulum`（條紋吸引域 `damped_stripes`、門檻 `damped_thresholds`）、例 6.1–6.7 與習題 6.1、6.3、6.4、6.6、6.8、`safe_orbit`、`stable_manifold`、`basin_grid`（向量化 RK4）、`flow_patch`／`patch_area`（點群面積）、Hopfield（`hopfield_fixed`、`hopfield_recall`）、`card_values(*parts)`；`draw/ds_draw.py` 同時多了 `Pendulum`、`SurfacePlot`（`View3D` 投影、深度排序的四邊形）、`surface_ball`、`level_set`、`region`、`basin_stripes`、`epsilon_delta`、`AreaPatch`、`Readout`、`track_value`。
- `ds_bifur`（第 7 章；純 Python＋numpy／scipy，`check()` 用 sympy）：標準型 `saddle_node`、`transcritical`、`pitchfork`、`hopf`、`sub`（截斷的次臨界）、不完美乾草叉 `imperfect`（`imperfect_fold`、`imperfect_branches`）、極座標系統 `polar_model`、`model15`、`model16(mu, c)`、習題 7.9 `exer9` 與它的精確環 `exer9_w`、`exer9_cycle`、`exer9_range`、`exer9_angles`（$w=r^{-2}$ 線性化，$\sin2\theta$ 的符號已推導並積分驗證）、鬼影 `passage_time`、`ghost_x`；正規形 `ex2_series`、`ex2_exact`、`M_diag`、`M_diag3`、`resonant`、`resonance_solution`；遲滯 `folds(c)`、`curve15`、`curve16`、捕魚 `fish`、`fish_roots`、`fish_eqs`、**準靜態掃描 `sweep`**（參數連續掃會得到錯的跳點）、`hyst15`、`hyst16`、`hyst_fish`；SNIC `snic`、`snic_points`、`snic_J`、`snic_period`（公式 vs 積分）、`snic_fraction`、`snic_theta`、`snic_branches`；`card_values`。`check()` 驗證書上的錯誤 1–10（`python -m combkit.ds_bifur`，約 6 秒）。
- `ds_chaos`（第 8 章；numba 加速 RK4，沒有 numba 時同一份程式用純 Python 跑；`check()` 用 sympy）：三維模型 `Model3`（`rossler`、`lorenz`、`chen`、`chua`、`bz3`、例 8.1–8.8）、平面的 `bz2`；`trajectory`、`pair`、`peaks`、`seq_period`、`clusters`、`projection_crossings`；Lyapunov 譜 `lyapunov`（QR 法，連同散度的時間平均）、`benettin`；`blob`（一團點）、`on_attractor`、`blob_size`；`orbit_diagram`（Rössler 峰值圖，快取）、`lorenz_map`、`predict_table`（吸引子上 500 個起點平均）、`transient_life`、`intermittent`、`chua_sweep`、`chua_route`、`chua_jump`、`bz_fractions`、`bz_spikes`；`card_values`。長計算放 `cache/*.npz`（第一次約 20 秒，不進 zip）。`check()` 驗證書上的錯誤 1–8 與 §0 全部數字（`python -m combkit.ds_chaos`，約 15 秒）。
- `ds_ode`（第 2 章；純 Python，`check()` 用 sympy）：`slopes`、`integrate`、`integrate2`、`euler`、`rk4`、`euler_table`、`cumint`；例 2.1–2.15 的閉式（`ex1_sigma`、`ex2_arcs`、`ex3_curves`、`ex4_P`、`ex5_curves`、`ex6_curves`、`ex7_partial`、`ex8_series`、`ex8_true`、`ex8_prog`、`ex8_limit`（$K=0.28505$）、`ex9_c`、`ex10_c`、`ex11_I`、`ex12_I`）；隨機的 `gillespie`、分子盒 `molecule_box`、剛性 `stiff_euler`；憶阻器 `memristor`、`mem_flux`、`loop_area`；`blowup`、`cbrt_family`、`lipschitz_table`、`phase_line`、`potential`、`ex14c_tanh`；`card_values`。
- `ds_poincare`（第 9 章；numba 加速，沒有 numba 時同一份程式用純 Python 跑；`check()` 用 sympy；長計算有 `cache/` 快取）：一維返回映射 `ex1_P`、`ex2_P`、`mu_P`、`ex4_P`、`semi_P_fast`、`returns`、`cobweb`、`spiral`；圓映射 `circle_map`、三間隙 `gaps`、`rational_approx`；環面 `torus_curve`、`ex5_section`；Hénon–Heiles／Toda `hh_V`、`toda_V`、`hh_section`、`section_split`、`chaos_fraction`（400 個起點、兩種判準）、`chaos_table`；Duffing `orbit`、`strobe`（嚴格的 $t=nT$）、`P`、`fixed_point`（Newton＋變分方程）、`multipliers`、`mu_path`、`pd_points`、`pd_more`、`first_method`、`sweep`、`coin_flips`、`twin`、`exer10`、`crossing_demo`、`lyapunov_map`、`lyapunov_qr`、`attractor`、`attractor_loop`、`saddle`、`manifold`、`manifolds`、`crossings`、`gap`、`first_tangency`（四個截面相位交叉驗證）、`melnikov`；馬蹄 `horseshoe_shape`、`horseshoe_stage`；`card_values`。
- `ds_lcbif`（第 10 章；numba 加速，沒有 numba 時同一份程式用純 Python 跑；依賴同目錄的 `ds_poincare`；長計算有 `cache/` 快取）：多項式向量場 `Sys`、`lienard`、`sys1010`、`ex10`、`exer10`、`ex8`、`ex9`；返回映射與位移函數 `Ray`、`ret`、`disp`、`zeros`、`cycle`、`stable_cycle`、`traj`；玩具 `toy_d`、`toy_cycles`、`stage`；焦點量 `focal`（書上的規範，引理 10.1、例 10.7 的 $L(3)$、$L(4)$ 全部重現）；Gröbner 基 `parse`、`divide`（逐步記錄）、`s_poly`、`buchberger`、`tex_poly`、`terms_tex`；Melnikov `M_ex8`、`M_ex9`、`M_num`、`budget`、比值 `R_in`、`R_out`；同宿 `C_star`、`lam0`、`family1010`、`family_ex10`；受迫 Duffing 的 `M_duffing`、`Gamma_c`、`tangency_table`、`lobe_frames`；`card_values`。
- `ds_hilbert`（第 11 章；numba 加速，沒有 numba 時同一份程式用純 Python 跑；依賴同目錄的 `ds_lcbif`、`ds_core`；長計算有 `cache/` 快取）：Poincaré 緊化 `sphere`、`disk`、`sphere_traj`（球面上的向量場，$w=0$ 也有定義）、`g_theta`、`f_theta`、`inf_roots`、`chart_X`、`chart_Y`、`chart_sys`、`inf_points`；例 11.1、11.2 `EX1A`、`EX1B`、`EX2`、`ex2_cycles`、`ex2_arcs`、習題 `EXER`；非書上的三環二次系統 `quad3`、Bautin 焦點量 `bautin_etas`；定理 11.3、11.4 `div_loop`、`hprime`、`lyap_V`、`thm4_cycle`、`arcs4`（書上直線與更正直線的四段比較）；定理 11.5 `rel_cycle`、`jordan`、`haus`、`relax_family`、`annulus`（圖 11.14 逐段核對）；表 11.1 `TABLE`、`Hhat_formula`；式 (11.10) `ex10_cycles`、`ex10_thresh`、`mel_roots`；`BOUNDS`（書上的歷史結果，未經程式驗證）；`card_values`。
- `ds_delay`（第 12 章；numba 加速，沒有 numba 時同一份程式用純 Python 跑；`check()` 用 sympy；長計算有 `cache/` 快取；時間序列都等距，只有峰值散點不等距）：多時滯、多維的 `solve`（RK4＋三次 Hermite，四階）、`mol`（Chebyshev 方法線，第二法）、`lyapunov`（函數空間的兩條軌跡）、`lyap_tangent_mg`（切線方程）、`char_roots`（Chebyshev 特徵根）、`refine_root`、`ramp`（慢掃參數的峰值）、`maxima`、`period`、`delayed`、`spectrum`；例 12.1 的精確多項式 `steps_polys`、Lambert W 的 `lambert_roots`、`root_frames`；模型 Hutchinson（`logi_run`、`hopf_amp`）、兩個時滯的 logistic（`logi2_mu_c`，書上的負號應為正）、掠食者（`pp_run`、`pp_hopf`、`pp_diagram`）、Mackey–Glass（`mg_B`、`mg_hopf_tau`、`mg_hopf_delta`、`mg_run`、`mg_diagram`、`mg_tau_diagram`）、式 (12.10)（`mg2_run`、`mg2_star`、`mg2_ramp`、`mg2_section`；分母的 β 應去掉）、血管新生（`ang_run`，第三式更正，$n=2$）、Lang–Kobayashi（`lk_run`）、Ikeda（`ikeda_fixed`、`ikeda_hopf`、`ikeda_run`、`ikeda_map_cycle`）、雙穩態（`bistab_y`、`bistab_folds`、`bistab_roots`、`bistab_tau_c`）、ENSO（`enso_hopf`、`enso_run`、`enso_threshold`、`enso_branch`、`enso_wc`：Hopf 2.0603，1.84 只是歷史 $T=0.1$ 的門檻）、神經網路（`nn_run`、`nn_roots`、`nn_equilibria`、`nn_hopf_scale`）、`osc_growth`（習題 12.8 照印的參數無界）、`pend_root`、`card_values`、`verify_book_text`、`check`。
- `ds_maps`（第 13 章起的離散系統，第 14、15、17 章已加；numba 可有可無）：第 17 章（碎形與多重碎形）：Cantor 集 `cantor_intervals`、`ternary_book`、`ternary_period`、`in_cantor`、`cantor_fn`、`ex6_sets`；Koch／Lévy `motif_curve`、`prog17a`、`island`（Koch 方形、雪花、往裡長）、`shoelace`、`winding`、`koch_square_area`（$2-(5/9)^k$）、`snow_area`；混沌遊戲與 IFS `prog17b`、`chaos_game`、`sier_depth`、`sier_triangles`、`ifs_points`、`ifs_norms`、`prog17c`、`pascal`、`pascal_cells`、`carpet_squares`；維數 `sim_dim`、`moran_dim`、`box_counts`、`box_cells`、`densify`、`loglog_fit`、`local_slopes`、`henon17`、`sfr_attractor`、`ky_dim`；多重碎形 `tau_c`、`tau_eq`、`Dq_c`、`alpha_c`、`legendre`、`partition`、`binom_spectrum`、`spec_ends`、`multinom_count`、`cascade_2d`、`chhabra`、`prog17d`；`card17`、`check17`（書上 6 條更正全部 assert；約 7 秒）。第 13 章：`rec1`、`rec1_closed`（定理 13.1）、`rec2`、`solve2`（定理 13.2，含重根、複根）、`fib`、`binet`、`income`（例 13.3 直接走 $S,P,I$）；Leslie 模型 `leslie`、`leslie_frac`、`pop_run`、`pop_exact`、`shares`、`leslie_poly`、`euler_p`、`net_rate`、`dominant`、`power_lam`、`stable_vec`、`positive_root`、`cycle_gcd`；收穫 `harvest`、`sustain_lhs`（式 (13.7) 更正版）、`sustain_printed`、`sustain_vec`、`policy_d`、`catch`、`run_policy`；`card_values`、`check13`（有理數精確迭代、sympy `rsolve`、符號行列式、四種主特徵值算法；書上 12 處更正全部 assert；約 3 秒）。
- `ds_apps`（第 16 章起的應用章：第 16 章電磁波與光學共振腔，第 20、21 章往下加；不需要 numba）：Maxwell → 波動方程的 sympy 核對 `maxwell_sympy`、耦合器 `coupler`、Kerr 係數 `kerr_coef`；SFR 映射 `sfr`、`sfr_real`、`orbit`、一圈的幾何 `round_trip_path`、反映射 `inverse`；穩態 `steady_A2`（式 16.12）、`slope_D`（16.13）、`fix_of_I`、`fixed_points`（一維）／`fixed_points_2d`（二維 fsolve）；倍率 `jac`、`jac_fd`、`wirtinger`（ξ′ = aξ + b ξ̄）、`mults`、`mults_of_I`（乘積 B²）；`regions`、`table_row`（表 16.1）；掃描 `ramp`（第二迭代法，三角或高斯脈衝）、`jumps`、`first_method`（第一迭代法，numpy 向量化）；`prog16a`、`prog16b`、`prog16c`；`disc_radius`（定理 16.1 的圓盤）、`attractor`、`lyap`、`lyap_fd`；`card16`、`check16`（書上 8 條更正全部 assert；約 4 秒）。
- `ds_image`（第 18 章影像處理與 FFT；影像只從 scipy／skimage 內附的資料讀，不下載；不需要 numba）：影像 `face`、`camera`、`hubble`、`downsample`、`nearest`；多重碎形格子 `prog18a`（Program 18a 照抄）、`lattice`（Kronecker 積 $P^{\otimes k}$）、`lattice_entry`（一個像素＝每一位選一個重量）、`book_gray`、`motif_tau`、`motif_alpha`、`motif_ends`；計數 `prog18b`、`white_mask`、`green_mask`；叢集 `prog18c`、`label_bfs`（4／8 連通）、`cluster_stats`（面積、重心）、`canny_edges`；DFT `dft_book`、`idft_book`、`dft_matrix`、`fft_r2`（radix-2，數乘法）、`ft_numeric`；例 4 `prog18d`、`tone_amp`（頻率格子的閉式）、`peak`、`scallop`；例 5 `map181`、`prog18e`、`spectrum`（正確的頻率軸 ν）、`book_f_to_nu`、`lyap181`、`lyap181_fd`、`period_of`、習題 18.5–18.8 的 `EX_MAPS`、`ex_orbit`、`ex_lyap`、`neuro_fixed18`、`acf`；影像 FFT `fft_image`、`log_mag`、`lowpass`（理想／高斯）、`highpass`、`overshoot`（Gibbs）、`kernel_minmax`、`gauss2d`、`ROBERTS`、`SOBEL`、`edges_own`；`card18`、`check18`（書上 6 條更正全部 assert；約 15 秒）。
- `ds_control`（第 19 章混沌控制與同步；numba 可有可無，長計算存 `cache/ch19_*.npz`）：週期點 `upo_mu4`、`mult_mu4`（$\mu=4$：$2^p$ 個、倍率 $2^p$）；logistic 的週期比例脈衝 `fp`、`Cp`、`Cp_mu4`（閉式 $2^p\tan\phi\cot(2^p\phi)$）、`ranges`、`cp_runs`、`poles_mu4`、`zeros_mu4`、`k_of`、`prog19a`、`pulse_series`、`pulse_capture`；Hénon 的 OGY `hen`、`hen_orbit`、`hen_from_X`、`hen_fixed`、`hen_eig`、`hen_cycle2`、`closed_loop`、`poles`、`triangle`、`in_triangle`、`K_ogy`、`K_deadbeat`、`prog19b`、`ogy_series`、`switch_ok`、控制區域與等待 `wait_run`、`wait_stats`、`wait_table`、`escape_scan`（習題 19.4、19.5 的參數沒有吸引子）；同步 `prog19c`、`pc_rk4`、`pc_error`、`pc_bound`、`cle_pc`（三種驅動訊號的條件 Lyapunov 指數）、`prog19d`、`gs_rk4`、`gs_cle`、`gs_sweep`、`gs_basins`、`lyap_bound`；習題 `ex1_sympy`、`ikeda_fixed`；`card19`、`check19`（書上 6 條更正全部 assert；快取後約 17 秒）。
- `ds_neural`（第 20 章神經網路；長計算存 `cache/ch20_*.npz`；`check20` 讀 `sage_check/ds_neural_sage.json`（WSL 的 SageMath 10.9 算的對照值）；波士頓房價讀 sklearn 內附的 CSV）：激活函數 `phi_a`…`phi_d` 與導數（圖 20.2(b) 的中段是 $2v$）、感知器 `perceptron`、`xor_infeasible`、Program 20a `prog20a`、線性 delta 律 `lin_system`、`lin_gd`（$\eta_c=2/\lambda_{\max}$）、反向傳播 `mlp_grad`（vs `mlp_grad_fd`）、`mlp_batch`（例 2）、`xor_mlp`；連續 Hopfield `hop_V`、`hop_eq`、`ex3_c`、`ex4_c`、`hop_traj`；離散 Hopfield `hebb`、`hsgn`、`energy`、`async_run`、`converge`、`sync_step`、`fixed_states`、`order_outcomes`、`prog20b`、`DIGITS`、`recall81`、`recall_demo`；神經模組 `nm_step`、`nm_fixed`、`nm_cycle2`、`nm_lyap`、`nm_lyap_benettin`、`nm_ogy`（習題 20.10）、`hysteresis`、`prog20d`、`fold_b1`、`fold_w11`、`loss_lower`、`ex209`、`pas_bistable`；`card20(part)`、`check20()`。
- `ds_oscill`（第 21 章二元振子計算；長計算存 `cache/ch21_*.npz`；`check21` 讀 `sage_check/ds_oscill_sage.json`（WSL 的 SageMath 10.9 算的對照值）、import 同目錄的 `ds_ode` 做第二法）：Hodgkin–Huxley `hh_rhs`、`hh_rest`、`hh_hopf`、`prog21a`、`hh_spikes`、`hh_freq`、`hh_thresholds`、`hh_fI`；FitzHugh–Nagumo `fhn_eq`、`fhn_hopf`、`fhn_field`、`fhn_amp_curve`、`ex2_cycle`（習題 21.2）；振子電路 `circuit`、`circuit_run`、`seg_bits`、`prog21b`（`fixed=False` 照抄）、`half_sim`、`full_sim`、`mult_sim`、`count7_sim`、`transmission`；精確的門邏輯 `gate`、`half_window`、`full_window`、`count7_logic`、`mult_table`、`mult_logic`；SR 正反器 `flip_run`、`flip_states`、`flip_min_pulse`、`flip_noise`、`degrade`；Josephson 結 `jj_rhs`、`jj_eq`、`prog21c`、`jj_period`、`jj_retrap`、`jj_beta_star`、`jj_sweep`；憶阻器 `mem_loop`；`card21(part)`、`check21()`。
  第 15 章（複數迭代）同一個模組往下加：`fix_points`、`stable_mult`、`c_of_mu`、`cycle2`、`mult2`、`mult3`、`c3_of_mu`、`cardioid`、`disc2`、`p3_curves`、`esc_time`、`esc_grid`（Mandelbrot、Julia、$z^d+c$、$c-z^2$、$z^2-2z+c$、$z^3+3z^2$）、`frac_spec`、`frac_data`、`k_components`、`book_inverse`、`inverse_points`、`inverse_tree`、`near_counts`、`j_coverage`、`periodic_points`、`newton_grid`、`newton_map`、`n3_preimages`、`n3_tree`、`prog15b`、`prog15c`、`prog15d`、`card15`、`check15`；浮點極限、像素不是證明都寫在 `lynch_ds\notes\plan_ch15.md`。
  第 14 章（非線性離散系統）同一個模組往下加：帳篷的精確分數 `tent_orbit`、`tent_kinks`、`tent_fixed`、`tent_period`、`prime_count`、`moebius_count`、`float_collapse`；一維映射的 numba 核心 `orbit1`、`bif_points`、`lyap1`、`lyap1_fd`（kind：logistic、tent、gauss、blood、day、sine）；Feigenbaum `feig_bk`、`feig_sk`（mpmath 50 位）、`ratios`、`period3`；間歇 `intermit`；高斯 `gauss_fixed`、`gauss_pd`；Hénon `henon_orbit`、`henon_qr`、`henon_fd`、`henon_square`、`henon_a1`、`henon_a2`；`card14`（書上 13 條更正全部 assert）。
- `draw.ds_draw`：`PhasePlane`（向量場、零斜線、平衡點記號、特徵向量直線、截框軌跡、流動的點 `flow_grid`、繞平面原點的 `matrix_anim`）、`TraceDetMap`（五區上色＋中文標籤）、`TimeSeries`。這台 ManimGL 1.7.2 的 `AnimatedStreamLines` 會 TypeError，用 `flow_grid` 代替。 第 4 章加：`movable_line`（直線 $ax+by=c$ 隨 ValueTracker 移動、截框）、`tracked_dot`、`contour`（等高線）、`PopulationPlot`（獵物綠、掠食者紅、圖例、和 `flow_dots` 同步的 `grow`）；`TimeSeries.curve` 超出範圍改成斷開（`clip="clamp"` 是舊行為）；`PhasePlane(numbers=True)` 的軸名不壓刻度數字、0.5 這種刻度印小數；收進 `short_eig`、`inbox_run`、`stack_label`、`check_labels`、`fix_xlabel`。 第 5 章加：`PhaseLine`（一維相線：$\dot r$ 的圖、軸上箭頭、三種穩定性記號）、`flux_box`／`flux_curve`（邊界上的向內／向外箭頭）、`ring_region`／`annulus`（挖洞的區域）、`Compass`（沿閉曲線走的指南針，累加 $\Delta\Theta$、`dial`、`readout`）、`ErrorPlot`（誤差圖，$10^{-6}$ 也有刻度，`mark_max`）、`envelope`、`grow_curve`、`minmax_thin`；`TimeSeries` 多 `numbers=True`、`curve(..., minmax=True)`（$t\le800$ 的長時間圖）。 第 7 章加：`BifurcationDiagram`（實線虛線的枝可以隨 tracker 長出來）、`ParamSlider`、`MovingGraph`（Program 07a 的曲線、零點記號、軸上箭頭每格重算）、`LiveMarks`、`LiveField`（整個向量場一條 VMobject，每格只改點陣列；720p 比沒有箭頭只多 0.02 秒／影片秒，`always_redraw(plane.field)` 是 4.31）、`FlowStreaks`、`live_curve`、`EigenPlane`、`GridWarp`、`CircleFlow`、`HysteresisPath`、`BentRuler`、`FishIcon`。 第 8 章加（全部用 `View3D` 投影到 2D，不用 3D 相機）：`Space3D`（一個 updater 驅動全部子元件；`spin`、`follow`；`fade` tracker）、`Curve3D`（一條 VMobject，可邊畫邊長、依 $z$ 上色、`depth` 遠處變淡；15000 點幾乎不加時間）、`Dots3D`（一團點，frames 內插）、`Surface3D`、`Wire3D`（`ellipsoid`、`cylinder`、`circle`）、`RAxis`、`DataBox`（範圍不含 0 的座標框）、`ScatterImage`（大量的點畫成透明 PNG，由左往右揭開）、`Beaker`、`ChuaCircuit`、`PiecewiseG`。 第 9 章加：`to_screen`、`PointCloud2D`（一大團點放一條 VMobject，可逐點出現、幀間內插；`from_points`）、`SectionLine`（截面亮線，軌跡穿過時亮一個點、舊線變淡）、`CobwebPlot`（返回映射、蛛網、切線，可隨參數 tracker 更新）、`CircleMapDial`、`TorusWire`、`FrameFlip`、`SectionPlot`、`potential_contour`、`SteelBeam`、`StrobeLamp`、`MultiplierDisk`、`CoinStrip`、`Horseshoe`；`Space3D` 多 `axes=False`。第 12 章（1.68.0）加 `HistoryPlot`（時間軸含負的）、`step_bands`、`DelayWindow`（滑動的窗 $[t-\tau,t]$）、`DelayBelt`（輸送帶：帶上的曲線就是狀態）、`RingCavity`、`HISTORY_COLOR`、`PAST_COLOR`、`NOW_COLOR`。第 18 章（1.94.0）加 `ImageFrame`（像素座標的影像框：`.image`、`.overlay`、`.rc2p`）、`NumGrid`（數字方格：像素、卷積核）、`spec_curve`（長頻譜，minmax 抽樣）、`Butterfly`（radix-2 蝴蝶圖）、`image_rgba`、`mask_rgba`、`SIGNAL_COLOR`、`SPEC_COLOR`、`MASK_COLOR`、`EDGE_COLOR`。第 20 章（1.96.0）加 `NeuronUnit`（圖 20.1 的神經元：輸入、權重、Σ、φ、偏差、輸出；`set_weights` 依號上色、依大小加粗）、`NetDiagram`（前饋網路，可加偏差節點；`set_weights`、`set_activity`）、`RecurrentNet`（全連接的回饋網路，可加自回饋圈；`set_state`、`ring`）、`PatternGrid`（±1 圖樣，81 格不用 Tex；`set_state` 就地改）、`NEURON_COLOR`、`POS_COLOR`、`NEG_COLOR`、`TARGET_COLOR`、`ON_COLOR`、`OFF_COLOR`。第 21 章（1.98.0）加 `SpikeStrips`（疊放的時間序列，圖 21.6(b)–21.8(b)、23.3(b)：`trace` 用 minmax 抽樣、`bands`、`bit_texts`、`seg_lines`、`cursor`）、`OscCircuit`（振子電路圖：輸入、振子、輸出、常數輸入節點，興奮箭頭與抑制 ⊣、弧線、`set_on`）、`IN_COLOR`、`OUT_COLOR`、`IDLE_COLOR`。

### 4.2z8 `combkit.dde_core`、`combkit.milling_core`（Python＋numpy／scipy）與 `combkit.draw.mdraw`（ManimGL）

時滯微分方程與銑削顫振（正本在 `manim\projects\milling_dde\codes\utils\`，用 `tools/sync_from_milling_dde.py` 同步；原始程式來自使用者提供的 milling_and_DDE.zip）。
- `dde_core`：`dde_rk4(f, tau, T, phi)`（RK4，延遲中點用三次 Hermite）、`dde_rk4_varlag`（隨時間／狀態的時滯）、`malthus_steps_exact`（步進法精確解）、`malthus_roots`（$\lambda_k=W_k(r\tau)/\tau$）、`freedman_kuang_tau0`、`neutral_solve`、`hutchinson`、`hutchinson_cycle`、`sirs_tau_c`（4.62）、`si_tau_star`（16.1）、`screen_numbers`、`check`。
- `milling_core`：`PAR`（Insperger 2002 的參數）、`specific_force`、`mean_specific_force`、`max_mu_milling`（半離散化的乘子）、`sd_wcrit`、`stability_map`、`analytic_turning_lobes`、`mathieu_trace`、`delayed_mathieu_count`、`simulate`（非線性時域，max(0,·)）、`pd_depth_hill`（慢）、`chatter_frequencies`、`screen_numbers`、`check`（約 30 秒）。
- `draw.mdraw`：`Plot`（ManimGL 的 Axes 一定從 0 畫軸，`Plot` 內部平移，範圍可不含 0）、`ComplexPlane`（單位圓）、`Cutter`（端銑刀俯視，角度從 +y 順時針）、`workpiece`、`source_tag`。

### 4.2z11g `combkit.dg_core`（Python＋numpy／sympy）

來自 tu_dg 專案（Tu《Differential Geometry》第 1–2 章 → 動畫 G0101–G1202），由 `tools/sync_from_tu_dg.py` 同步；`draw/tdraw.py` 也改由這支工具同步（多了 `wire_surface`、`k_mesh`、`k_color`、`Frame3D.set_frame`）。慣例同書：形狀算子 $L(X)=-D_XN$；$\langle R(X,Y)Y,X\rangle$ 的號使球面 $K>0$。`Curve`（$\kappa$、$\tau$、Frenet）、`Surface`（`E,F,G`、`e,f,g`、`L`、`K`、`H`），具體曲面 `torus`、`sphere`、`cylinder`、`saddle`、`monkey`、`hyperboloid`、`ellipsoid`、`pseudosphere`、`catenoid`、`helicoid`、`X_alpha`（懸鏈面到螺旋面的等距形變；不能把書上兩個參數式直接相加）；`christoffel`、`Conn`、`K_intrinsic`、`sectional`、`gauss_sectional`；`d1`、`wedge`、`omega12`、`K_coframe`、`curvature_forms`、`frame_forms`。

第 3 章（Geodesics，§13–§17 → 動畫 G1301–G1708，2026-11-03）加在 `dg_core` 檔尾：Christoffel（sympy／差分）、測地方程 RK4、沿曲線平行移動（座標、框架 (14.11)、R³ 投影三種）、球面 `Exp`／Jacobian、半平面 `hp_geodesic_through`、`hp_arc`、`hp_dist`、`hp_circle`、`hp_triangle`、`hp_area_poly`、有號與無號測地曲率、角度函數（atan2＋unwrap）、矩陣指數、`Ad`、`so(3)` 內積、旋轉面／環面／橢球的 K 與 Gauss–Bonnet 數值積分；`check_ch3()` 116 項自我測試。`draw/tdraw.py` 多了 `DGScene`（讀類別屬性 `say_pad`）、`HalfPlane`、`sphere_outline`、`lat_circle`、`sph_curve`、`sph_arrow`、`sph_dot`、`AngleDial`、`MatGrid`、`CommSquare`。注意：`HalfPlane.scale` 是數字屬性，蓋掉了 `Mobject.scale()`，所以 `FadeIn(H)` 會出錯，請包成 `VGroup(H)`。

第 4 章（Tools from Algebra and Topology，§18–§21 → 動畫 G1801–G2110，2026-11-04）加在 `dg_core` 檔尾（讀本 H1–H37）：張量積的矩陣與 Kronecker 模型、對偶基底、$\mathbb Z/m\otimes\mathbb Z/n$（Smith 標準形）、$\varepsilon_{ijk}$ 方塊、張量代數與外代數的維數、楔積座標（Plücker）`wedge_coords`、配對 `pair_det`（沒有 $k!$）、洗牌和、$I-pp^T$ 子叢、Möbius 截面與拉回、轉移函數的對偶／$\wedge$／$\otimes$／Hom、向量值形式的求值與外微分、$\mathfrak{gl}(2)$ 值形式的括號、ax+b 群的 Maurer–Cartan、曲率 $R(X,Y)$、極座標度量、括號 vs 撓率；`check_ch4()` 117 項。新增 `draw/artkit.py`（使用者要求「越漂亮越好」的美術底層）：深藍漸層背景圖、`begin` 標題卡（英文標題可用 `<sup>`）、`glow`、`panel`、`chip`、`heat`、`ArtScene`（`clear_stage` 保留背景），以及 `TensorGrid`、`WedgePara`／`WedgePara3D`／`ParaBox3D`、`CommTriangle`／`CommSquareArt`（唯一箭頭發光）、`Tower`＋`ash`、`CubeLattice`、`ClockDial`、`MobiusWire`、`MatTile`、`SignTable`、`covector_stripes`。注意：`weave()` 之後那塊元件會被拆出場景（updater 不跑，要再 `add`）；`FadeIn(m, scale=s)` 的起始大小是 $1/s$。

第 5 章（Vector Bundles and Characteristic Classes，§22–§26 → 動畫 G2201–G2606，2026-11-04）加在 `dg_core` 檔尾（讀本 J1–J42）：外代數係數類 `XForm`、換框架 $a^{-1}\Omega a$、兩個 Bianchi 恆等式、Gauss 方程模型與 Ricci／純量曲率、緯線平行移動與和樂（RK4）、不變多項式 $f_k$、$\Sigma_k$ 與 Newton 恆等式、transgression 與 Chern–Simons、Pfaffian（`pf`、`perfect_matchings`、`pf_terms`）、Pontrjagin 號規（`pont_std` 通行慣例、`pont_tu` 書 (24.1)）、Whitney、長橢球／環面／虧格曲面的曲率積分、$\mathbb{CP}^1$ 重言線叢、Chern 類、示性數表、$L$ 多項式與簽名、Todd 與 Riemann–Roch；`check_ch5()` 122 項。`draw/artkit.py` 加：`CurvMatrix`＋`CoeffBars`（曲率色塊與係數條，斜對稱模式、偶數條、Pf 條）、`BianchiTriangle`／`BianchiOctahedron`、`HomotopyCylinder`／`PantsCobordism`、`PullbackTower`＋`glow_paths`、`HeatSurface`（自己拼面片、深度排序，不用 `Surface`）、`HeightField`、`Counter`、`CharGrid`、`ChordDiagram`、`EvenTower`、`kheat`。注意：元件 `copy()` 之後別再呼叫它的方法（`CurvMatrix` 例外）；`morph_to` 要在它的 `play` 前一刻呼叫；`HeatSurface` 一個 `play` 最多動兩個；`CoeffBars` 的負值條數字會壓到標籤。

### 4.2z11f `combkit.tu_appx`（Python＋numpy／sympy／scipy）

來自 tu_manifolds 專案（Tu 附錄 A–E → 動畫 T3001–T3404），由 `tools/sync_from_tu_manifolds.py` 同步；不依賴其他 `tu_` 模組。慣例同書：四元數純量在右，$q=u+\mathbf jv$，$2\times2$ 複表示 $M_q=\begin{pmatrix}u&-\bar v\\v&\bar u\end{pmatrix}$。環帶窮竭從 $i=0$ 起（$V_{-1}=\varnothing$，修正書 pp. 347–348）。畫圖在 `draw.tdraw`（多了 `RealLine`、`FiniteSpace`、`line3d`、`arrow3d`、`Frame3D`、`Brick3D`、`shell`，並轉出 `mat_tex`、`mat_entry`、`mat_row`、`mat_col`）。函式清單看模組開頭的說明；四元數是 `from_axis`、`rot`、`rot_matrix`。

### 4.2z11e `combkit.tu_ch7`（Python＋numpy／sympy／scipy）

來自 tu_manifolds 專案（Tu 第 7 章 → 動畫 T2401–T2903），由 `tools/sync_from_tu_manifolds.py` 同步。形式運算沿用 `tu_ch5`，$\sigma$、Möbius 沿用 `tu_ch6`。慣例同書：$j(\omega,\tau)=\tau-\omega$；圓的標準覆蓋 $U$ 左、$V$ 右、$A$ 上、$B$ 下，逆時針時 $\int d^*(a,b)=a-b$；$dK+Kd=i_1^*-i_0^*$（1 減 0）；環面週期 1。畫圖在 `draw.tdraw`（多了 `SpaceBox`、`ComplexBoxes`、`CDGrid`、`SnakeLES`、`TexTable`、`arc`、`circle_graph`、`CircleCover`、`torus_point`、`tube_circle`、`long_circle`、`TorusCut`、`GenusOutline`、`PolygonWord`）。

- §24 `period`、`period_tau`、`winding`、`run_winding`、`primitive`、`gap`、`pull_degree`。
- §25 `rank`、`exact_at`、`alt_sum`、`rank_chain`、`H_dims`、`closure`、`coboundary`、`betti`、`poly_complex`。
- §26 `rho_U`、`rho_V`、`dstar_form`、`dstar_period`、`dstar_num`、`gbar295`、`chi`、`CHI_TABLE`。
- §27 `H304`、`F305`、`F_a`、`F_b`、`F308`、`flux`。
- §28 `mv_torus`、`h_torus`、`period_pq`、`edge_periods`、`genus`、`punct_genus`、`rn_minus`、`word`、`word_complex`、`word_vertices`、`splice`。
- §29 `K_op`、`restrict`、`K_iota`、`hP`、`cone_ops`、`Ptau`、`flow_K`。

### 4.2z11d `combkit.tu_ch6`（Python＋numpy／sympy／scipy）

來自 tu_manifolds 專案（Tu 第 6 章 → 動畫 T2101–T2308），由 `tools/sync_from_tu_manifolds.py` 同步。形式運算沿用 `tu_ch5`。慣例同書：$\mathbb H^n=\{x^n\ge0\}$、邊界定向 $\iota_X\omega$（$X$ 外向，排第一）、基底當行 $[u]=[v]A$。畫圖在 `draw.tdraw`（多了 `surface_wire`、`surface_patch`、`mobius_wire`、`orient_loop`）。

- §21 `det`、`change_basis`、`line_det`、`reverse_sign`、`mobius`、`mobius_frame`、`s1_jac`、`stereo_det`、`atlas_signs`、`rp_det`、`rp_orientable`。
- §22 `B`、`sigma`、`classify`、`disk_ds`、`bdry_sign`、`bdry_sign2`、`sphere_form`；常數 `OMEGA`、`VOL`。
- §23 `lower_upper`、`thomae_upper`、`disk_cells`（閉圓盤的下和、上和，用整數判斷，碰圓的格子不受浮點影響）、`chart_integrals`、`pou_s1`、`param_int`、`hill_stokes`、`mobius_edge_winding`、`loop_table`。

### 4.2z11c `combkit.tu_ch5`（Python＋numpy／sympy／scipy）

來自 tu_manifolds 專案（Tu 第 5 章 → 動畫 T1701–T2006），由 `tools/sync_from_tu_manifolds.py` 同步。慣例同書：楔積是 shuffle 和（行列式慣例）、$d$ 的全域公式無 $\tfrac12$、$\iota$ 塞第一格。一個形式是 dict `{遞增指標 tuple: sympy 式}`。

- 符號：`x`、`y`、`z`、`XY`、`XYZ`、`fn`、`dx`、`add`、`scale`、`clean`、`same`、`wedge`、`d`、`iota`、`lie`、`pull`、`vf`、`bracket`、`ev`、`at`、`tex`。
- §17–§19 `omega0`、`tau0`、`circle_table`、`line_integral`、`winding`、`area_ratio`、`stereo_inv`、`sphere_coeff`、`psi`。
- §20 `rot`、`dil`、`nl`、`pushback`、`lie_quotient`、`fig201`、`true_jac`、`book_jac`、`pendulum`、`energy`、`global_lie`、`global_d1`、`global_d2`、`homotopy`。

### 4.2z11b `combkit.tu_ch4`（Python＋numpy／sympy）

來自 tu_manifolds 專案（Tu 第 4 章 → 動畫 T1501–T1604），由 `tools/sync_from_tu_manifolds.py` 同步。常用矩陣 `J`、`N`、`S`、`X0`、`H`、`E`、`F`；`R(t)`、`mat_tex`、`mat_tex_frac`、`frob`。

- §15 `left_mult_vec`、`circle_mult`、`M`、`torus_add`、`on_differential`、`on_differential_rank`、`on_solve`、`dim_sym`、`dim_o`、`dim_table`、`torus_segments`、`frac_gap`、`near_returns`、`expm`、`exp_partials`、`exp_partial`、`term_norms`、`tail_bound`、`exp_rotation_spiral`、`bch_error`、`det_exp_trace`、`det_diff_identity`、`det_diff_at`、`eigs_sum`、`det_poly`、`mu_diff`、`iota_diff`。
- §16 `hyperboloid_point`、`sym_slice`、`left_field`、`right_field`、`bracket`、`jacobi_sum`、`field_bracket_symbolic`、`group_commutator`、`comm_limit`、`hat`、`vee`、`cross`、`book_so3`、`phi_book`、`sl2_coords`、`ad_matrix`、`Ad`、`su2_basis`、`su2_to_so3`、`su2_rotation`、`quat_mult`。

### 4.2z11 `combkit.tu_ch3`（Python＋numpy／sympy）

來自 tu_manifolds 專案（Tu 第 3 章 → 動畫 T0801–T1403），由 `tools/sync_from_tu_manifolds.py` 同步；畫圖在 `draw.tdraw`（多了 `field_arrows`、`curve2d`、`plane_patch`）。

- §8 `pushforward`、`pushforward_curve`、`polar_jacobian`、`polar_basis`、`change_of_basis`、`velocity`、`expm_taylor`、`det_differential`、`det_along_curve`、`left_mult_differential`、`rank_at`、`classify_map`；§9 `grad_num`、`is_regular_point`、`level_tangent_basis`、`sphere_adapted`、`sl_regular`；§11 `figure_eight`、`cusp`、`rank_curve`、`constant_rank_example`；§12 `tm_transition`、`circle_chart_transition`、`stereo_tm_transition`、`mobius_transition`；§13 `g_step`、`h_ab`、`rho_ab`、`sigma_nd`、`pou_circle`；§14 `integral_curve`、`flow`、`rotation_flow`、`scale_flow`、`x2_flow`、`lie_bracket`、`jacobi_check`、`flow_commutator`（$\approx t^2[X,Y]$）、`pushforward_field`。

### 4.2z10 `combkit.tu_core`（Python＋numpy／sympy）與 `combkit.draw.tdraw`（ManimGL）

來自 tu_manifolds 專案（Tu《An Introduction to Manifolds》2e 第 1、2 章 → 動畫 T0101–T0702），由 `tools/sync_from_tu_manifolds.py` 同步。

- `tu_core`：§1 `flat`、`flat_poly`（$f^{(k)}=p_k(1/x)e^{-1/x}$）、`flat_deriv`、`smooth_step`、`bump`、`cbrt_examples`、`taylor_g`（Lemma 1.4）；§2 `directional`、`apply_field`；§3 `sign`、`inversions`、`cycles`、`tensor`、`evaluate`、`tensor_product`、`sym_op`、`alt_op`（Tu 的定義，不除以 $k!$）、`wedge`（(3.4)）、`shuffles`、`wedge_shuffle`（(3.6)）、`covector_basis`、`dual_coords`、`alt_dim`；§4 `form`、`wedge_forms`、`d`、`form_str`、`vec_to_1form`、`vec_to_2form`、`grad`、`curl`、`div`、`check_vector_calculus`、`form_equal`；§5–§7 `circle_angle_charts`（Example 5.7）、`circle_graph_charts`（5.16）、`coord_test_627`、`sphere_hemisphere_charts`、`stereo_N`／`stereo_S`／`stereo_inv_N`／`stereo_transition`（$u/|u|^2$）、`jacobian`、`rp_chart`／`rp_chart_inv`／`rp_transition`、`rp_cover_check`；`screen_numbers`、`check`（約 2 秒）。
- `draw.tdraw`：`COLORS`、`eq_tag`、`page_tag`、`sphere_wire`、`torus_wire`（用 `sym_draw.View3D` 投影）、`grid`、`mapped_grid`（座標卡／轉移函數的變形網格）、`perm_strings`（置換繩子圖）、`parallelogram`（有號面積換色）、`covector_lines`（餘向量等值線）、`arrow`。

### 4.2z9 `combkit.cs_core`（Python＋numpy）與 `combkit.draw.cdraw`（ManimGL）

古典 Chern–Simons 理論（正本在 `manim\projects\freed_cs\codes\utils\`，用 `tools/sync_from_freed_cs.py` 同步；依據 D. S. Freed, *Classical Chern–Simons Theory, Part 1*, 1992）。慣例：$\langle a\otimes b\rangle=-\frac{k}{8\pi^2}\mathrm{Tr}(ab)$、$\mathbb R^3$ 定向 $dx\wedge dy\wedge dz$、和樂 $h=\mathcal P\exp(-\int A)$。
- `cs_core`：`E`（$e_a=i\sigma_a$）、`inner`、`su2`／`coeffs`／`exp_su2`、`conj_angle`、`Ad`；微分形式 `d1`、`curvature`、`gauge`、`mc_form`、`tr3`、`cs_density`、`alpha_126`；`hedgehog`、`hedgehog_degree`（$-n$）、`filling_degree`、`path_action`（$k(3t^2-2t^3)\deg g$）、`helical_action`、`constant_action`、`torus_action_numeric`、`variation_numeric`；`cylinder_action`、`cylinder_gauge_shift`；`holonomy`、`holonomy_variation`（(4.21)）、`basepoint_derivative`、`cutoff_integral`（$-\tfrac16$）、`time_gauge`；`dim_closed`、`dim_based`、`dim_boundary`、`SURFACES`；`pillow_point`、`torus_omega`（$-2k$）、`loop_phase`；`moment_map_identity`、`pants_range`／`pants_sample`、`fricke`、`loop_curvature`（$k/\pi$）、`lens_cs_set`；`screen_numbers`、`check`（約 1 秒）。
- `draw.cdraw`：`PhaseDial`（$\mathbb R/\mathbb Z$ 刻度盤：`point`、`dot`、`needle`、`spiral`）、`SurfaceSketch`／`surface_sketch(genus, tubes)`（曲面簡圖，管口橢圓＝邊界圓）。

### 4.2z12 `combkit.catalan_forms`（純 Python）與 `combkit.draw.catalan_art`（ManimGL）

catart 的 12 張平面作品用的形狀資料：`triangle_faces`、`face_type`、`face_types`（三角形與形狀）、`segner_counts`、`narayana`、`peaks`、`dyck_heights`、`cell_counts`（每個菱形被幾條路徑蓋住）、`arc_depths`、`noncrossing_partitions`、`tamari_covers`、`tamari_ranks`、`tamari_layers`、`tree_flip`、`mondrian`（二元樹 → 矩形分割）、`polyominoes`、`block_layout`（把幾群格子排成直欄）。每一種物件都用公式或第二種方法核對個數（`python -m combkit.catalan_forms`）。
`catalan_art` 是純色底的 `FlatPlate`（寫 `art()`，文字自動加在底部）、六個平面調色盤與 `tri_tile`、`mountain_tile`、`arc_tile`、`nc_tile`、`mondrian_tile`、`poly_tile`、`loom_image`。範例 `ex70`；完整作品在 `manim\projects\art\catart`。

### 4.2z13 `combkit.ring_numerals`（純 Python）與 `combkit.draw.numeral_art`（ManimGL）

同心環數字：最內環是個位、每多一位往外加一環；每環 10 格，從正上方順時針塗 d 格代表 d。`digits`、`rings`、`unrings`、`ring_radii`、`glyph_radius`、`circle_width`、`circle_digit`、`pi_digits`、`pi_digits_spigot`、`pi_prefixes`、`fibonacci`、`catalans`、`fill_rows`（`python -m combkit.ring_numerals`）。
`numeral_art` 的 `NumeralPlate` 只要設定 `terms`、`u`、`stops`，就排滿字形並加上 0–20 的計數鑰匙；另有 `glyph`、`glyph_layout`、`key_layout`、`place_colors`。v2 的 `ArcPlate` 是單色、沒有刻度的版本：每環一條圓頭弧線（`arc_glyph`、`arc_stroke`），0 是一個圓點。onlycircle 的 `CirclePlate` 是純同心圓：幾位數就幾個完整的圓，數字越大圓框越粗，沒有中心點（`circle_glyph`）。範例 `ex71`、`ex72`、`ex75`；完整作品與解碼驗證在 `manim\projects\art\ringnum`。

### 4.2z14 `combkit.topo_letters`（numpy＋scipy＋contourpy）與 `combkit.draw.topo_font`（ManimGL）

拓撲字體：52 個字母（A–Z、a–z）的骨架 `STROKES`，粗字母到骨架的連續形變收縮。at_cells 的 `retract` 用最近點，在凹角不連續；這裡沿邊界走一圈，最近點跳動的地方改沿骨架走過交點，粗字母就是邊界 → 骨架的 mapping cylinder。`fibres`、`best_fibres`、`at_time`、`check_fibres`、`graph_betti`、`tube_betti`、`degrees`、`crossings`、`extent`、`word_layout`、`letters_dict`、`HOMOTOPY`（`python -m combkit.topo_letters`，約 30 秒）。
`topo_font` 的 `fibre_bundle` 畫纖維、`solid` 畫收縮到時間 t 的粗字母、`skeleton` 畫骨架，`line_of`、`line_fit` 排一行字，`Placed` 把字母放到畫面上。範例 `ex77`；完整作品與字母存檔在 `manim\projects\art\topofont`。
`draw/topo_gif.py`（只要 numpy＋PIL，不需要 ManimGL）把收縮做成循環 GIF：`RetractFrames(word).frame(t)`、`loop_times`（停、收縮、停、長回來）、`save_gif`、`ring_colors`；相鄰兩條纖維夾出的四邊形依邊界位置上色。範例 `ex82`；Nyamutsu、Nyamortis 兩支 GIF 在 topofont 的 `gifs\`。

### 4.2z15 `combkit.gifsite`（純 Python＋ffmpeg）與 `combkit.draw.gif_base`（ManimGL）

循環 GIF 學習頁（hatcher_at 第 0 章 GIF 網頁，1.78.0）。`gif_base`：`GifScene` 有主時鐘 u（0 → 1 走 `T` 秒），畫面全是 u 的函數，所以循環沒有接縫；寫 `build()`，用 `draw(f)`（每格重畫）、`track(mob, f)`（更新現有物件）、`label`、`tex`、`readout`、`show_in(mob, a, b)`，節奏用 `ramp`、`tent`、`win`。`gifsite`：`make_gif(mp4, gif, width=640, fps=15)`、`contact_sheet(mp4s, png, frac, tile, cell)`（檢查用）、`page(title, intro, sections, out, foot, links=…)`（單一 `index.html`，CSS／JS 內嵌、不連外；每張卡片有「先想／看哪裡／領悟」，點圖放大，左右鍵換張，瀏覽器記住已讀的解說；`links` 放在導覽列最前面，例如其他章）、`home(title, intro, chapters, out)`（多章總目錄）。1.81.0 起 `GifScene.visible_when(mob, cond)`：條件不成立時把物件移出畫面，不動它的不透明度（空心、半透明的填色才保得住）。1.86.0 起 `page(..., lang="en")`、`home(..., lang="en")` 換成英文介面（Think first／Watch／Insight），卡片可加 `derive=[步驟…]`（在解說後面編號列出推導）；`home` 的 intro 可放 `(文字, 網址)` 變成連結；英文版用 `gif_dir` 指回中文版的 GIF。

### 4.2z16 `combkit.sjt`（純 Python）與 `combkit.draw.sjt_draw`（ManimGL）

Steinhaus–Johnson–Trotter 演算法（plain changes，sjt_perm 專案，1.85.0）。`sjt`：四種產生法 `sjt`（遞迴）、`sjt_greedy`、`johnson_next`／`sjt_johnson`（奇偶決定方向）、`even_states`／`sjt_even`（方向箭頭），自我測試核對四者相同（n ≤ 7）；`swap_index`、`moved_value`、`moves_by_value`（m 號動 (m−1)·(m−1)! 次）、`is_hamiltonian_cycle`、`rank`／`unrank`、`parity`、`inversions`、`inversion_vector`、`factorial_number`、`reflected_gray`（＝SJT 的逆序向量序列）、`same_parity_list`、`even_scan_cost`、`inverse`、`permutohedron_vertices/edges`、`project`（投影到和 (1,…,1) 垂直的座標）、`bell_violations`、`particle_orders`、`max_particle_orders`、`heap`（`python -m combkit.sjt`）。`sjt_draw`：`PermRow`（方塊或鐘）＋`swap_anim`、`arrows_for`（Even 的箭頭）、`perm_mob`／`perm_column`／`perm_grid`（依值上色的數字）、`ringing_lines`（某個鐘的折線）、`perm_wheel`（輪狀圖）、`hedron_points/edges/path/labels`（n = 3 六邊形、n = 4 截角八面體與 Hamilton 圈）、`digit_boxes`。範例 `ex83`；8 支影片與費曼式導讀在 `manim\projects\sjt_perm`。

### 4.2z16b 第二輯：`combkit.perm_hedron`、`heap_perm`、`fy_shuffle`、`hamilton`（純 Python＋numpy）與 `combkit.draw.perm2_draw`（ManimGL）

sjt_perm 第二輯（2026-11-05，1.97.0），四個模組都已和 SageMath 對照（Sage 的結果在 `combkit/data/*_sage.json`，`check()` 讀它；沒有 json 時印「Sage 未對照」）。`perm_hedron`（PH）：排列多面體的頂點、邊、`edge_places`（邊的位置對＝顏色）、`ordered_partitions`／`face_vertices`（面＝有序分割）、`T(n,k)` = k!·S(n,k)、`ordered_bell`、`facets`、`rado_inside`、`zonotope_vertices`（錦標賽得分）、`lattice_gens`（A*_{n−1}）、`tile_index`、`act`。`heap_perm`（HP）：`heap_recursive`、`heap_iterative`、`heap_swaps`、`nonadjacent_swaps`、`is_prefix`、證明版 `heap_loopk`（奇數不變、偶數右轉一格）、`loopk_swaps`（維基「常見錯誤」表）。`fy_shuffle`（FY）：`original_steps`、`durstenfeld_steps`（維基兩個紙筆例子）、`shuffle_dist(n, variant)`（down／up／兩種反方向／sattolo／naive 的精確分布）、`position_matrix`、`modulo_counts`、`reject_expected_tries`、`max_list_len`（PRNG 位元表）、`pivot_position_dist`、`coin_flip_possible`。`hamilton`（HM）：`ham_cycles`／`ham_cycle`／`ham_path`、`count_ham_paths_digraph`、`platonic`、`dodeca_hamilton`、`herschel`、`petersen`（Sage 的邊與座標）、`bipartition`、`knight_graph`／`knight_tour`、`cayley_s4`、`line_graph`、`dirac`、`ore`、`closure`（Bondy–Chvátal）、`rahman_kaykobad`、`tournaments`、`ham_cycle_polynomial`。`perm2_draw`（P2）：`LetterRow`＋`letter_swap_anim`、`hedron_edges_by_place(n, pts, view)`（截角八面體 6 色）、`hexagon_tiles`、`GraphView`＋`cycle_overlay`、`solid_edges`（正多面體線框與 Hamilton 圈）、`Board`＋`knight_path`、`bars`、`heatmap`。範例 `ex85`；12 支影片與四份導讀在 sjt_perm。

### 4.2z17 `combkit.smash`（Python＋numpy）與 `combkit.draw.smash_draw`（ManimGL）

粉碎積 X∧Y = (X×Y)/(X∨Y)（smash_prod 專案，1.87.0）。`smash`：有基點的有限集合（`smash_class`、`smash_set`、`smash_size` = (|X|−1)(|Y|−1)+1、`wedge_size`、`swap_map`、`assoc_map`、`unit_map`、`maps_star`、`curry`／`uncurry`、`adjunction_counts`、`flat_domain_smash`）；幾何（`sq_to_sphere`：I²/∂I² → S² 的顯式公式、`sq_to_disk`、`torus_to_sphere`、`injectivity_gap`、`collapse_point`（正方形壓掉 X∨Y 變成花瓣）、`collapse_components`（基點在角、邊、中心 → 1、2、4 塊））；胞腔與同調（沿用 `at_cells`、`at_homology`：`sphere_smash`、`reduced_chi`、`smash_chain`、`smash_groups`（約化同調）、`reduced_kunneth`，例如 ℝP²∧ℝP² 的 0, 0, ℤ₂, ℤ₂）（`python -m combkit.smash`）。`smash_draw`：`PointGrid`＋`collapse_dots_anim`、`collapse_square(t, base)`、環面 → 正方形 → 圓盤 → 球的四段（`torus_stage`、`unroll_stage`、`square_disk_stage`、`wrap_stage`，View3D 線框）。範例 `ex84`；8 支影片與費曼式導讀在 `manim\projects\smash_prod`。

### 4.3 `combkit.tikz`（純 Python）

用 Python 組 TikZ：先在原點附近建立圖元，算外框後平移到指定位置（`place`），輸出成 TikZ 指令。
- 基本：`pt`、`emit`、`place`、`node`、`picture`、`colored_math`
- 卡塔蘭物件：`tri_prims`（三角剖分，可依樹上色）、`tree_prims`（二元樹）、`dyck_prims`、`lattice_prims`、`matching_prims`、`paren_math`、`word_math`
- 顏色名稱 `cA`、`cTop`、`cLeft`、`cRight`、`cBad` 要在 LaTeX 導言區用 `\colorlet` 定義（見 `examples/ex03_tikz_figure.py`）。

### 4.3b `combkit.tikz_trees`（純 Python）

平面樹（`counting.binary_to_plane` 的輸出）的 TikZ 畫法：`plane_tree_layout(pt, dx, dy)` → (前序, 座標)，葉子等距、父節點在子節點正中上方、根在 x=0；`plane_tree_prims(pt, dx, dy, labels)`（`labels=True` 標前序編號，給字串如 `"ijk"` 就當頂點名稱），圖元可直接交給 `tikz.place`。（`tikz.py` 由 catalan930 同步產生，所以新的 TikZ 畫法放在這個獨立模組。）

### 4.4 `combkit.draw`（ManimGL）

| 模組 | 內容 |
|---|---|
| `styles` | 顏色、字型、尺寸常數；`zh()` 中文字、`mixed()` 中文與 LaTeX 混排、`boxed()` 加框、`block_color(size)` |
| `scene_base` | `ChuScene`：`show_header(text)` 左上標題、`say(*parts)` 底部字幕（以 `$` 開頭的段是 LaTeX）、`clear_stage()`、`fade_all()` |
| `circle_points` | 圓周等距點（從正上方順時針、0 起算）、弦、點標籤、兩弦交點 |
| `polygon_groups` | 依點編號畫群組（2 點＝弦、3 點以上＝多邊形）、`Configuration`、`make_configuration`、根群組切出的弓形區域 |
| `root_figure` | `RootFigure`：Chu 證明用的「根分解」示意圖；`block_icon` |
| `lattice_paths` | Raney 證明用的路徑：`PathMob`、`word_tiles`、`path_thumbnail`、`level_line` |
| `catalan_draw` | 卡塔蘭物件：`TriangulationMob`、`BinaryTreeMob`、`StepPathMob`（`dyck_path_mob`、`lattice_path_mob`）、`paren_mob`（含括號由內而外長出的動畫）、`matching_item`；統一入口 `catalan_item(family, tree, scale, colored)` |
| `mit_draw` | `ArcDiagramMob`（直線上的弧圖）、`YoungDiagramMob`（英式 Young 圖：`.cell(i,j)`、填數、鉤）、`PlaneTreeMob`（平面樹）、`box_row`、`perm_row` |
| `rep_draw` | Fulton 第 7 章用：`TabloidMob`（列 tabloid）、`ColumnTabloidMob`（帶方向的行 tabloid）、`signed_sum`（帶號線性組合）、`MatrixMob`（`.col(j)`、`.entry(i,j)`）、`perm_tex`、顏色常數 |
| `schubert_draw` | Fulton 第 9–10 章：`CellMatrixMob`（列梯形矩陣，`.stars()`、`.ones()`）、`BoxDiagramMob`（方框裡的 Young 圖）、`HasseMob`（Bruhat 序的 Hasse 圖）、`PipeDreamMob`、`poly_tex`、`word_tex`。注意：`Tex(color=)` 在這版無效，同一個 play 不要同時動畫父物件與子物件 |
| `raney_draw` | 整數序列的 Raney 引理用：`IntPathMob`（每步改變高度 $x_j$ 的路徑，`.vertex(j)`、`.y_of(h)`）、`level_line`、`step_tiles`（數字方塊列）、`readings_row`（各種循環讀法排成一列、基線對齊，標 ✓/✗ 或正點數）、`CardMob`（摸牌遊戲的牌）、`draws_badge`；Raney (1960) 用：`symbol_color`、`word_tiles`（字的方塊列，可切開字列）、`WordTreeMob`（前序的字畫成平面樹，節點依元數上色，可寫標籤）、`forest_mob`、`rank_walk`（秩路徑）、`chu_walk`（倒過來讀的 Chu 路徑）；顏色規則同 Chu 講義（符號 $j$ ↔ $j$ 點群組） |
| `fulton_draw` | Fulton 第 2–4 章用：`tableau_mob`（填好數的 Young 圖）、`SkewMob`（斜表／有洞的表）、`WordMob`（字母方塊，`.apply_move` 播放一步 Knuth 變換）、`word_tex`、`TwoRowArray`（雙列陣列）、`BallMatrixMob`（矩陣球）、版面檢查 `assert_in_frame`、`assert_apart` |
| `sand_art` | 沙堆的恆等元的平面藝術（sandart）：`height_rgb`、`nearest_site`、`lattice_png`（三角格的六邊形胞、蜂巢格的三角形胞）、`SandPlate.grid`、四個調色盤（需要 `sand_forms`、`hedge_art`） |
| `braid_art` | 辮與結的平面藝術（braidart）：`tube`（管子；外圈只切開真正在後面的管子）、`ribbon`（有缺口的平面緞帶）、`dots`（很多小圓點）、`seifert_rgb`（閉合辮子的 Seifert 曲面俯視圖）、`BraidPlate.ras_panel`、四個調色盤（需要 `braid_forms`、`sand_art`） |
| `wigner_art` | 角動量的織錦的平面藝術（wignerart）：`signed_rgb`（有號的值分階成雙色）、`WignerPlate.signed`（用 cells 畫有號的地圖）、四個調色盤（需要 `wigner_forms`、`braid_art`） |
| `spin_art` | 自旋玻璃的超度量樹的平面藝術（spinart）：`band_rgb`（連續值分階漸變）、`SpinPlate.data`（數值結果的 .pkl 快取）、四個調色盤（需要 `spin_forms`、`wigner_art`） |
| `cover_art` | 覆疊空間的花窗的平面藝術（coverart）：`pil_canvas`／`pil_save`（大量線段用 Pillow 畫）、`disk_geodesic`、`schreier_mob`（小的 Schreier 圖）、`CoverPlate.pil`、四個調色盤（需要 `cover_forms`、`spin_art`） |
| `tree_art` | Butcher 樹林的平面藝術（treeart）：`tree_mob`（有根樹，根在下）、`tree_size`、`circles_mob`（巢狀圓）、`TreePlate`、四個調色盤（需要 `tree_forms`、`cover_art`） |
| `chladni_art` | 對稱的節線的平面藝術（chladniart）：`sand_rgb`（節線畫成沙）、`lattice_field`（三角格的值內插到像素）、`ChladniPlate`、四個調色盤（需要 `chladni_forms`、`tree_art`） |
| `pers_art` | 持續同調的條碼的平面藝術（persart）：`cloud_mob`、`barcode_mob`（每一維一塊、依長度排序、可限制條數）、`PersPlate`、四個調色盤（需要 `pers_forms`、`chladni_art`） |
| `tiling_art` | 北極圈的平面藝術（tilingart）：`pil_polys`（很多多邊形用 Pillow 畫）、`TilingPlate.polys`、四個調色盤（需要 `tiling_forms`、`pers_art`） |
| `mod_art` | 模形式的色相圖的平面藝術（modart）：`disk_build`、`half_build`（圓盤與上半平面的相位圖）、`ModPlate`、四個調色盤（需要 `mod_forms`、`tiling_art`） |
| `ell_art` | 有限域上的橢圓曲線的平面藝術（ellipart）：`ramp_rgb`、`ramp_hex`、`bezier`、`spring_layout`、`EllPlate`（`dots`、`segs`，用 PIL 畫點與線段）、四個調色盤（需要 `ell_forms`、`mod_art`） |
| `prime_art` | 素數的星空的平面藝術（primeart）：`hexagon`、`pil_area`（階梯函數的面積圖）、`PrimePlate`（`area`、`text`）、四個調色盤（需要 `prime_forms`、`ell_art`） |
| `root_art` | 根系與 Weyl 群的平面藝術（rootart）：`hasse_layout`（分層圖的重心法排序）、`RootPlate`（`young`、`glyph`）、四個調色盤（需要 `root_forms`、`prime_art`） |
| `gasket_art` | Apollonius 墊片與 Ford 圓的平面藝術（gasketart）：`pil_circles`（依半徑排序的填色圓，超大圓用多邊形截斷）、`GasketPlate`（`circles`）、四個調色盤（需要 `gasket_forms`、`root_art`） |
| `group_art` | 小群的肖像的平面藝術（groupart）：`stress_layout`、`best_projection`、`cycle_layout`（循環圖：核心子群上的透鏡與花瓣）、`table_colors`、`radial_tree`、`cyclo_label`、`GroupPlate`（`donut`）、四個調色盤（需要 `group_forms`、`gasket_art`） |
| `design_art` | 有限幾何與組合設計的平面藝術（designart）：`circle_points`、`arc3`（過三點的圓弧）、`DesignPlate`（`tri`）、四個調色盤（需要 `design_forms`、`group_art`） |
| `ising_art` | 二維 Ising 模型的平面藝術（isingart）：`spin_rgb`、`cluster_rgb`（FK 叢集上色）、`dual_walls`（疇壁與輪廓）、`IsingPlate`、四個調色盤（需要 `ising_forms`、`design_art`） |
| `quasi_art` | 準晶與非週期鋪磚的平面藝術（quasiart）：`band_rgb_cyclic`、`QuasiPlate`、四個調色盤（需要 `quasi_forms`、`ising_art`） |
| `poly_art` | 多面體與四維正多胞體的平面藝術（polyart）：`rot3`、`shrink`、`shaded_faces`、`PolyPlate`（`solids`、`wires`、`tubes`）、四個調色盤（需要 `poly_forms`、`quasi_art`） |
| `graph_art` | 有名的圖的平面藝術（graphart）：`normalize`、`arc_points`、`GraphPlate`（`graph`）、四個調色盤（需要 `graph_forms`、`poly_art`） |
| `class_art` | 類數與二次型的平面藝術（classart）：`dots_png`、`splat_png`、`density_rgb`、`disk_lines`、`ClassPlate`（`dots`、`splat`）、四個調色盤（需要 `class_forms`、`graph_art`） |
| `little_art` | 多項式的根與特徵值的平面藝術（littleart）：`count_png`、`ridge`、`LittlePlate`（`counts`）、四個調色盤（需要 `little_forms`、`class_art`） |
| `lattice_art` | 格與球堆積的平面藝術（latticeart）：`LatticePlate`（`discs` 把很多圓盤畫進點陣圖）、四個調色盤（需要 `lattice_forms`、`little_art`） |
| `klein_art` | Indra 的珍珠的平面藝術（kleinart）：`KleinPlate`（`segments`、`rings`、`cpoints`）、四個調色盤（需要 `klein_forms`、`lattice_art`） |
| `billi_art` | 撞球軌跡的平面藝術（billiart）：`BilliPlate`（`paths`：同一畫框的底圖、多邊形、圓、折線、點一次畫進一張點陣圖；`field`）、`trail_counts`、四個調色盤（需要 `billi_forms`、`klein_art`） |
| `automa_art` | 細胞自動機的平面藝術（automaart）：`AutomaPlate`（`bitmap`：整數陣列 → 每格一色，可留格縫）、`cell_frame`、四個調色盤（需要 `automa_forms`、`billi_art`） |
| `amoe_art` | 變形蟲與熱帶曲線的平面藝術（amoeart）：`AmoePlate`、`density_rgb`（取樣計數 → 直方圖等化色階）、`trop_items`（熱帶曲線 → 折線）、四個調色盤（需要 `amoe_forms`、`automa_art`） |
| `orbit_art` | 多體舞蹈的平面藝術（orbitart）：`OrbitPlate`、`fade_items`（軌跡從淡到濃、從細到粗）、四個調色盤（需要 `orbit_forms`、`amoe_art`） |
| `apostol_art` | Apostol 第 2 章的平面藝術（apostolart）：`ApostolPlate`、`box_frame`（等比例畫框）、`bubble_circles`（遺傳有限集合畫成套疊泡泡）、`quad_curve`、`arrow_head`、`clip_disc`、`digit_ramp`、四個調色盤 SETS_NIGHT、SETS_PLUM、SETS_VELLUM、SETS_MIST；第二批加 `semi_arch`、`band_image`、TOPO_TEAL、TOPO_LINEN（需要 `apostol_forms`、`orbit_art`；第二批的數學在 `topo_forms`）；第三批加 `cobweb_path`、`ramp_items`、`level_image`、LIMIT_INK、LIMIT_PAPER（第三批的數學在 `limit_forms`）；第四批加 `clip_rect`、`seg_in_box`、DERIV_DUSK、DERIV_CREAM（第四批的數學在 `deriv_forms`）；第五批加 `rect`、`bow_tie`、`polyline_len`、BV_SLATE、BV_SAND（第五批的數學在 `bv_forms`） |
| `bubble_droste` | 對話氣泡無限嵌套：`make`、`Pic`、`Droste`（`auto`、`render`、`frame`、`loop_window`、`fixed_point`）、`save_gif`、`save_gif_small`、`demo_pics`、`check`（只用 numpy、scipy、Pillow） |
| `punk_pal` | 6 種龐克演示用調色盤（`PUNK_CYBER` … `PUNK_BRONZE`，登記進 `art_kit.PAL`）、`PUNK`、`PUNK_CARDS`、`check`、`swatch_sheet`（需要 `rain_pal`；`orbit_art` 不含，要另外 import） |
| `flag_pal` | 6 個亞洲國旗演示用調色盤（`FLAG_JAPAN` … `FLAG_MONGOLIA`，登記進 `art_kit.PAL`）、`FLAG`、`FLAG_CARDS`、`check`、`swatch_sheet`（需要 `rain_pal`；`orbit_art` 不含，要另外 import） |
| `bang_dream_pal` | BanG Dream! 10 位角色便服與舞台服 20 個＋兩人混色 20 個調色盤（`BD_SAKIKO_STAGE`、`BD_MIX_TOMORI_ANON` 等，登記進 `art_kit.PAL`）、`BD`、`BD_OUTFITS`、`BD_MIX`、`BD_MIXES`、`check`、`swatch_sheet`（需要 `rain_pal`；`orbit_art` 不含，要另外 import） |
| `swatch_pal` | 12 張配色卡與 18 張圖的 30 個調色盤（`RUSTIC_EARTHLINE` 等，登記進 `art_kit.PAL`）、`SW`、`SW_CARDS`、`check`、`swatch_sheet`（需要 `rain_pal`；`orbit_art` 不含，要另外 import） |
| `retro_slide` | 古早教學錄影帶／字幕機幻燈片風格：`retro_style`（任何 `art_kit.PAL` → 底／字／填色／線框／強調色，亮底自動反轉）、`soften`、`project`、`cg_text`、`glow`、`scanlines`、`vignette`、`perspective_grid`、`grid_sun`、`depth_numerals`、`RetroSlide`（Scene 混入：`PAL`、`type_in` 打字機、`RECOLOR` 換色、不被 ChuScene 的 `clear_stage` 淡掉）、`retro_recolor`（`hue=True`：其他飽和色換成色相最近的主色）、`hue_nearest`、`track`（`max_grow`）、`patch_text`、`patch_colors`、`font_has`、`glyph_fallback`、`install_glyph_fallback`（Text 缺字自動改用 Cambria）、`bloom_filter`、`bg_threshold`（霓虹發光後製）、`bokeh`（散景背景，`BOKEH = 圓光數`）、`RetroCaptions`（ChuScene 系的大字幕混入：預設標楷體 42 號、自動斷行、鏡頭拉遠空出底部）、`caption_lines`、`MUTE`（保留色相只降飽和）、`vhs_filter`、`vhs_post`、`check` |
| `p2_pal` | Portal 2 八張代表地圖的調色盤（`P2_VAULT` 等，登記進 `art_kit.PAL`）、`P2`、`P2_MAPS`、`check`、`swatch_sheet`（需要 `rain_pal`；`orbit_art` 不含，要另外 import） |
| `bm_pal` | 黑山（Black Mesa）19 個主線章節的調色盤（`BM_INBOUND` 等，登記進 `art_kit.PAL`）、`BM`、`BM_CHAPTERS`、`check`、`swatch_sheet`（需要 `rain_pal`；`orbit_art` 不含，要另外 import） |
| `hk_pal` | 空洞騎士（Hollow Knight）19 個區域的調色盤（`HK_ABYSS` 等，登記進 `art_kit.PAL`）、`HK`、`HK_AREAS`、`check`、`swatch_sheet`（需要 `rain_pal`；`orbit_art` 不含，要另外 import） |
| `rain_pal` | 雨世界（Rain World）區域地圖的 20 個調色盤（`RW_OUTSKIRTS` 等，登記進 `art_kit.PAL`）、`RAIN`（`RAIN1`、`RAIN2`）、`RAIN_REGIONS`、`contrast`、`swatch_sheet`、`region_map`（`orbit_art` 會一起 import） |
| `hachimen` | 吉祥物「八面君」：`Hachimen`（截角八面體身體＋卡通眼睛、嘴、臉頰、腳；`yaw`、`pitch`、`cx`、`cy`、`grow`、`squash`、`blink`、`lx`、`ly`、`smile`、`mouth`、`cheek` 都是 ValueTracker；`add_driver`）、`bubble`、`ease_out_back`（需要 `perm_art`、`rain_pal`） |
| `manta` | 會拍翅的魟魚（假 3D）：`Manta`（翼展 u 的斷面網格、拍翅 Δy = 0.36|u|^1.6 sin(ωt − 1.2|u|)、背面剔除＋依深度排序＋平面著色＋水霧；`heading`、`pitch`、`bank`、`px`、`py`、`pz`、`cam_yaw`、`cam_pitch`、`cx`、`cy`、`grow`、`amp`、`speed` 都是 ValueTracker；`add_driver`）、`Seawater`（漸層水色＋光束＋漂浮粒子）、`manta_rings`、`flap_dy`、`check` |
| `font_art` | 新字型測試桌布（源樣明體、源起明體、Fira Math，SIL OFL）：`glyph`（fontTools 直接讀字型檔的輪廓，EL 特細與 TC 丹版也拿得到；`anchor` = em／bbox／none；`stroke` > 0 只描邊）、`fira`、`advance`、`glyph_row`、`hz`（Pango Text，字重 L 以上）、`vglyph`（直排字形）、`ftex_cjk`（公式裡排中文）、`image_mob`、`ftex`（Tex 改用 Fira Math：xelatex＋unicode-math）、`FontPlate`（中文標題＋英文副標＋字型出處）；資料在 `combkit.font_forms` |
| `back_art` | 後室（Backrooms）桌布：畫面除了底色全是字。`BackPlate`（沿用 `FontPlate`，徑向漸層底色，標題「Level N · 名稱」，右上 BACKROOMS · LEVEL · CLASS）、`stamp`、`dim_caption`；調色盤 BR_LOBBY、BR_CONCRETE、BR_ASPHALT、BR_DEEP（深）、BR_PLAN、BR_POOL（淺）；程序生成在 `combkit.back_forms` |
| `back_gif`（combkit 根目錄，不需要 manimlib） | 後室三個 level 各一段 5 秒無縫循環 GIF（1280×720，Pillow 直接用同樣的字型檔畫字）：`level0`、`level11`、`level37`（t ∈ [0, 1)）、`frames`、`save_gif`（全域調色盤、不抖色）、`make(level, out_dir=)`（另寫 < 5 MB 的 `_small.gif`：先減色再縮邊長）、`check`（t = 0 與 t = 1 逐像素相同） |
| `back_more`（combkit 根目錄，不需要 manimlib） | 後室第三批：Level 3、5、8、9、12–19 各兩張 4K（13–36）＋一段 5 秒循環 GIF。`Canvas`（Pillow，和 ManimGL 同一套畫面座標；`put` 一律用遮罩貼字，透明度才算數）、`corridor`（一點透視走廊，可彎、可往前走）、`boundary_loops`（格子集合的邊界 → 封閉迴路）、`braid_maze`（有環也有死路）、`gear_layout`（齒距相同的齒輪鏈）、`PLATES`、`GIFS`、`draw(n, t, W, H, flat)`、`make_gif(level, out_dir=)`；12 個新調色盤 BR_ELECTRIC … BR_INN 在 `back_forms.BR_PAL` |
| `back_film`（combkit 根目錄，Pillow＋numpy＋ffmpeg） | 後室 Level 0–9 合成影片（1.188.0；1.190.0 起通用零件改用 `film_kit`）：`bar(k)`（80 BPM 的小節線）、`LV`（起點、相位、哪幾圈有事件、攝影機關鍵格）、`TRANS`＋`TR_FN`（9 種轉場）、`tl(level, T)`（循環位置；不要事件時給 t + 1）、`event_times`／`shown_events`（逐格掃出事件時刻）、`view`（裁切縮放，z < 1 也行）、`frame(i)`、`render_video`（分段平行算圖再接）、`build_mix`／`master`（numpy 混音、等功率聲道、−16 LUFS）、`mux`、`check` |
| `film_kit`（combkit 根目錄，Pillow＋numpy＋ffmpeg，scipy 用於濾波與母帶） | 逐格算圖、和音樂對拍的短片通用零件（1.190.0，從 `back_film` 拆出）：`Beats`（BPM → 落在整格上的小節線、`on_beat`）、`loop_pos`（循環拉長、某幾圈關掉事件）、`scan_events`（逐格掃出事件的開始與結束）、`Screen`（輸出大小、以 720p 為準的像素倍率 `P`）、`KeyCam`／`clamp_cam`／`shake`／`view`／`to_screen`／`pan_of`、9 種轉場 `portal_zoom`、`slide`＋`floor_slab`、`glitch`、`burn`＋`burn_field`、`door`、`lights_out`、`flood`、`sink`＋`make_bubbles`、`iris`，另有 `ripple`、`flash`、`chroma_split`、`vignette`、`grain`、`bottom_scrim`；`text_mask`、`stamp`；`render_chunks`（分段平行 libx264 再 concat）、`encode`、`mux`、`next_version`；`load_audio`、`seg`、`fades`、`loop_to`、`filt`、`reverb`、`noise`、`env_arr`、`onset_grains`、`Mix`（等功率聲像、`hard_cut`）、`master`（ebur128 → 目標 LUFS＋軟限幅）、`file_onsets`；`srt`（檢查不重疊）。`python -m combkit.film_kit` 只做自我測試 |
| `sil_text`（combkit 根目錄，Pillow） | 透明背景的剪影 PNG → 4K「文字剪影＋文字邊緣」：`fill_cells`（格子覆蓋率 ≥ 0.5 放字）、`contour_path`（skimage 外輪廓依弧長取樣＋切線角）、`stream`（關鍵字 → 字塊，英數字兩個一格）、`plate`、`palette_for`（BD_* 調色盤，只用對比 ≥ 3:1 的色）、`check` |
| `sil_gif`（combkit 根目錄，Pillow） | 同一套剪影的 5 秒無縫循環 GIF 三版：`flow`（關鍵字流過剪影、輪廓上的字反向繞行）、`rain`（關鍵字雨，落進剪影的字亮起）、`blink`（每個詞各自明滅）；`make`、`check` |
| `bunny` | 球形兔子（荷蘭兔花色，假 3D）：`Bunny`（11 顆橢球、花紋函數 `body_pattern`／`head_pattern`、藏在別的部位裡的面不畫、背面剔除＋深度排序、包覆式光照、地板倒影與接觸陰影；`yaw`、`head_yaw`、`head_pitch`、`blink`、`ears`、`squash`、`hop`、`breath`、`twitch`、`cam_yaw`、`cam_pitch`、`cx`、`cy` 都是 ValueTracker）、`Room`（牆、踢腳板、地板）、`check`（需要 `manta` 的旋轉與顏色小工具） |
| `hedge_art` | Chern–Simons 刺蝟的平面藝術（hedgeart）：`signed_bands`、`arrow`、`tube_splat`（z-buffer 的管子）、三個調色盤（需要 `hedge_forms`、`shuffle_art`） |
| `shuffle_art` | 洗牌的偏差的平面藝術（shuffleart）：`log_bands`、`diverging`、`cell_rgb`、`smooth_step`、`circle_pts`、三個調色盤（需要 `shuffle_forms`、`neuro_art`） |
| `neuro_art` | 神經的節拍的平面藝術（neuroart）：`direction_bands`、`strip_rgb`、`hist_bands`、`pixel_digit`、三個調色盤（需要 `neuro_forms`、`lobe_art`） |
| `lobe_art` | 切削穩定葉的平面藝術（lobeart）：`smooth_bands`（粗格點放大後分階）、`nearest_up`、`stack_rgb`、`ridge_poly`（稜線疊圖）、三個調色盤（需要 `lobe_forms`、`cycle_art`） |
| `cycle_art` | 極限環套娃的平面藝術（cycleart）：`Frame`（相平面 ↔ 畫面、4K 超取樣點陣）、`fit_frame`、`region_rgb`、`band_field`、`smooth_up`、`dashed`、`ring_mob`、三個調色盤（需要 `cycle_forms`、`geo_art`） |
| `geo_art` | 測地線之花的平面藝術（geoart）：`Raster`（z-buffer 點陣）、`splat_surface`、`sphere_hits`、`disk_points`、`runs`、`chart_runs`、`shade_rgb`、`view`、`mask_outside`、三個調色盤（需要 `geo_forms`、`perm_art`） |
| `perm_art` | 排列多面體的平面藝術（permart）：`PermPlate`、`flat2`、`solid_faces`、`shade`、`seg`、`polyline`、三個調色盤（需要 `perm_forms`、`chaos_art`） |
| `chaos_art` | 混沌與碎形的平面藝術（chaosart）：`ChaosPlate`、`tone`、`equalize`、`density_png`、`tinted_png`、`rgb_png`、`curve`、三個調色盤（需要 `chaos_forms`、`ring_art`） |
| `ring_art` | 環形道路塞車的平面藝術（jamcode）：`RingPlate`、`px`、`colorize`（分階色帶）、`field_png`、`polar_png`、六個調色盤（需要 `ring_barcode`、`catalan_art`） |
| `catalan_art` | 卡塔蘭物件的平面藝術（catart）：純色底的 `FlatPlate`、六個平面調色盤、三角剖分／山形／半圓／不交叉分割／矩形分割／多連方的圖塊、`loom_image`（需要 `catalan_forms`） |
| `topo_font` | 拓撲字體（topofont）：`FontPlate`、`Placed`、`fibre_bundle`、`solid`、`skeleton`、`line_of`、`line_fit`（需要 `topo_letters`） |
| `topo_gif` | 拓撲字體的收縮動畫 GIF：`RetractFrames`、`loop_times`、`save_gif`、`ring_colors`（numpy＋PIL，不需要 ManimGL） |
| `poster_kit` | 現代主義海報：`PosterPlate`（直式畫面、設計稿像素座標）、`disc`、`shape`、`font_glyph`、`item`、`mask_plate`（一層的黑底白遮罩）、`outline`、`aspect`（需要 fontTools） |
| （純 numpy）`chroma` | 色差與逐層疊色：`Canvas(bg, shape).add(mask, color, amount, angle, opacity, blend)`（一次只要一層的遮罩，層數不限）、`composite`、`channel_shift`、`radial`（鏡頭式放射狀色差）、`BLENDS`（normal、multiply、screen）、`to_uint8`；`python -m combkit.chroma` 自我測試 |
| （純 numpy）`poster_layout` | 海報的隨機版面：`letters`（zigzag／scatter／line）、`circles`、`stream(seed, k)`（每層自己的亂數流）、`pick`、`inside`、`disc_inside`、`overlap`；`python -m combkit.poster_layout` 自我測試 |
| `numeral_art` | 同心環數字的桌布（ringnum）：`NumeralPlate`、`ArcPlate`、`CirclePlate`、`glyph`、`arc_glyph`、`circle_glyph`、`glyph_layout`、`key_layout`、`place_colors`（需要 `ring_numerals`） |
| `young_art` | Young 表的藝術桌布（youngart）：匯入 `art_kit` 與 `young_extras` 的一切，再加 `YPlate`（右上角 PLATE NN · CHAPTER I…X／APPENDIX A、B，改 `PARTS` 可換書）、`cell_center`／`cell_squares`／`tab_squares`（英式方格，逐格上色）、`outline_pts`（分割外框；`[1:-1]` 只剩外側階梯，可當等高線）、`perm_pts`、`rot3`／`proj`（3D 正交投影與深度）、`turn3d(items, view, angle)`（動畫：登記好的 3D 折線每格重新投影，1.26.0）、`shape_of`。注意：`ramp()` 回傳顏色物件，給 `lerp_hex` 前要 `rgb_to_hex(color_to_rgb(c))`；空的點串列不要交給 `dots`／`glow_dots` |
| `formulas` | 常用公式的 Tex：卡塔蘭數、廣義公式、生成函數方程、遞迴式 |
| `walk_draw` | 一維隨機漫步（walk017）：`coin`／`coin_row`（正反硬幣）、`number_line`＋`line_point`、`walker_dot`、`walk_axes`＋`path_point`＋`walk_path`（走法圖）、`fan`（很多條路線）、`sqrt_envelope`（$\pm\sqrt N$）、`bar_chart`＋`bar_of`、`curve`、`plot_axes`（Axes＋Tex 刻度）、`pascal_triangle`＋`pascal_entry`、`delta_grid`＋`grid_cell`、`tex_table`、`erratum_box`（「書上筆誤」紅框）、`contour_circle`、`pole_marker`；元件用原點＋單位長排好，不要事後 `.scale()` |
| `lattice_draw` | 格子上的漫步（walk017 第 2 章）：`lat_point`、`lattice_lines`、`lattice_dots`、`count_grid`＋`grid_number`（格點上的數字）、`neighbor_star`（Fig. 2.3 的四個鄰居）、`trail`（足跡）、`heat_color`／`heatmap`（布里淵區上的色塊）、`heat_cells`（機率擴散）、`bz_frame`、`roots_of_unity`／`root_chain`（單位根頭接尾）、`iso_point`／`lattice3d`（sc／bcc／fcc 的最近鄰斜投影）、`branch_cut`；不 import `walk_draw` |
| `art_kit` | 藝術桌布（walkart）：調色盤 `PAL`（10 組）、`background()`（4K 漸層＋暗角＋顆粒，快取在目前資料夾的 `_artcache/`）、`path`／`gradient_path`／`glow`（三層光暈，保留每條子線的粗細與透明度）、`dots`／`glow_dots`（半徑、顏色、透明度可逐點）、`contours`＋`grid`（contourpy 等高線）、`lattice_walk`／`gauss_walk`／`walk1d`／`pivot_saw`（樞軸法自迴避漫步）、`Plate`（只寫 `art()`；背景、右上角 PLATE 編號、右下角英文標題＋說明或公式自動加；`panel=True` 墊柔邊底色）、`render_png(cls, res, out)`（直接讀相機存 PNG，不用 `-s`；import manimlib 前要把 `sys.argv` 設成 `["manimgl", "-w"]`）、`contact_sheet`；動畫（1.24.0 起）：`animate_plate(Plate 子類別, cfg)` 照原本的 `art()` 建好物件（最後一格＝桌布），0–3 秒依種類「長出來」（線條沿路徑畫出、點雲從 1/4 大小炸開、填色放大淡入）、3–5 秒是 `cfg["B"]` 的動態段，整段鏡頭緩慢推近、文字固定在畫面上；`cfg`：`together`、`A(scene)`、`B(scene)`、`drift`；輔助 `win`（時間窗 rate function）、`travelers`（光點沿折線走，可和畫線同步）、`grow_points`（點雲依 key 逐顆亮起）、`keep`（每格重設點）、`spin`；`render_video(cls, res, fps, outdir, stem)` 直接輸出 mp4；1.26.0 起（youngart 動畫版）：`cfg["prep"](scene)` 在 `art()` 之後執行、`keyed_reveal(m, keys)`（依 key 一格格出現，一個 updater，2500 格也快）、`mirror(items, axis)`（沿平面上的軸 3D 翻轉再翻回＝鏡射）、`twinkle`（點雲逐點閃爍）、`pulse`（點雲逐點呼吸）。注意：這版 wgpu 渲染器的 DotCloud 緊接在 VMobject 後面畫會出錯，`Plate.add()` 會自動在中間夾透明小圖 |
| `harter_art` | Harter 演示庫的萬花筒畫法（harterart《對稱的萬花筒》，1.46.0）：`DRAW[kind](piece, ch)` 回傳 `(body, motion)`，kind 有 `rosette`（一維曲線繞圓 n 份＋鏡射＝花窗）、`polar`、`curves`（`mirror_x`、`rot4`）、`trail`（n 份旋轉）、`proj3d`（斜投影 3D 軌跡；給 `frames` 時畫轉動的三軸）、`mosaic`（實數／類別／複數相位上色，`grid` 方格或 `ring` 環狀扇形）、`mosaics`、`levels`（能階曼陀羅：每欄一個扇區的同心圓弧，相鄰扇區依序連線）、`field`（二維陣列著色成圓盤圖，`polar=True` 把 (β, γ) 網格捲成圓盤；`vec` 畫沿溝的箭頭）、`points`；`intro_anim(body, kind)` 生成動畫；`breathe`（放大再縮回）、`spark`（兩層光點，都是 VMobject）、`CH_PAL`（第 1–8 章的調色盤，新增 `COSMOS`）、`safe()`（JhengHei 缺的 U+2212、en dash 換成連字號）。field 的著色圖快取在目前資料夾的 `_artcache/img/` |
| `sym_draw` | Harter PSDS（harter_sym，第 1–8 章共用）：`mat_tex`（圓括號矩陣，格子可依 (i,j)／列／行上色；`mat_entry`、`mat_row`、`mat_col`、`labeled_mat`）、`analyzer`（Stern–Gerlach 分析器盒，盒內箭頭是分析器軸；`recombine=True` 是合併盒）＋`port`、`beam`（線寬隨強度）、`split_beams`、`vec_plane`、`vec_arrow`、`eigen_line`、`circle_image`（單位圓 → 橢圓的變形）、`contour_around`（圍道）、`SpringChain`（牆—彈簧—質量鏈，`set_displacements` 給 updater 用）；第 2 章（1.28.0）加 `PendulumRow`（一排單擺＋彈簧）、`PendulumRing`（俯視的單擺環，切向／徑向位移，彈簧可逐根上色、改粗細）、`PhasorClock`（相量鐘面，`set_value(z)`）、`spring`／`spring_points`（任意方向的彈簧）、`band_dots`、`band_curve`、`level_lines`（能帶、色散、能階）、`quad_contours`（二次位能的等位橢圓）；第 3 章（1.29.0）加 `mirror_lines`、`BobTriangle`（固定在紙上的鏡子與三個擺錘）、`SpringTriangle`（六自由度彈簧質量模型，`set_displacements`）、`sym_table`（群表／特徵標表）、`perm_grid`（正則表示的格子）、`View3D`＋`SphereView`（投影的 Hamilton 球與半角弧）、`NH3Model`（投影的球棍氨分子）、`polar_curve`（環上的波）；第 4 章（1.30.0）加 `CubeView`（投影的立方體＋上色的體對角線＋內接八面體，`set_rotation`）、`OctaSites`（八面體六頂點，振幅的大小與相位上色）、`level_diagram`（能階分裂／相關圖）、`XF6Model`（投影的球棍 XF6，`set_displacements`、`arrows`）、`rot_matrix`、`irrep_color`；第 5 章（1.31.0）加 `TriadBall`（投影的球＋跟著轉的赤道／子午線＋本體三腳架＋實驗室軸，`set_rotation`（可非正常）、`add_crank`、`trail`）、`VectorCone`（角動量向量錐，`set_beta` 傾斜）、`cone_family`、`ProbBars`（機率／有號振幅長條，`set_values`）、`ladder_column`（能階梯，簡併度寫成文字）、`weight_diagram`（根圖／權圖，重數畫成同心圈）、`mnemonic_wheel`＋`wheel_marker`（助記輪）；第 6 章（1.33.0）加 `PairOcta`（八面體上的兩個粒子，`set_pair`）、`PairGrid`（6×6 的兩粒子格子）、`StrainCube`（投影立方體的應變 `set_strain` 與面上的應力箭頭 `face_arrows`）、`field_glyph`（⊙ ⊗ ±）、`current_loop`、`trace_curve`（時間曲線）、`SmithChart`（Γ 圓、Δ 圓、相量）、`hat_contours`（Jahn–Teller 墨西哥帽的等高線）、`hat_profile`（截面）；第 7 章（1.34.0）加 `SpinTop`、`SpinPair`（兩個自旋小陀螺）、`vector_triangle`（角動量相加的三角形）、`CouplingCone`（$j_1$ 繞 $J$ 的錐與古典範圍，`set_phase`）、`RESurface`（RE 曲面的投影等高線＋淡色網，`set_view`；`mesh_lines`）、`PoincareSphere`（$A,B,C$ 三軸的 Stokes 球，`add_stokes`、`set_stokes`）、`polarization_ellipse`、`ellipse_from_stokes`、`projected_curve`（3D 折線，振子環面）、`box_frame`、`potential_curves`、`min_marker`；第 8 章（1.35.0）加 `polyline`、`line_family`（直線族）、`trajectory_fronts`（軌跡族＋等作用量波前）、`PhasePhasor`（相空間相量＋Gauss 圓斑，`set_alpha`）、`snapshot_stack`（波包快照列）、`CrankSphere`（曲柄與自旋向量，`add_vector`、`set_vector`、`add_trail`、`cone_rim`）、`dressed_ladder`（JC 穿衣能階梯）——3D 一律投影成 2D（這台 wgpu 渲染器的 Surface／DotCloud 緊接 VMobject 畫會出錯）；也匯出 walk_draw 的 `tex_table`、`erratum_box`、`plot_axes`、`curve`、`pole_marker` |
| `at_draw` | Hatcher《Algebraic Topology》（hatcher_at，第 0 章起）：投影線框 `surface_wireframe`、`torus_wireframe`、`sphere_wireframe`、`mobius_wireframe`、`rolled_square`（正方形 → 圓柱 → 環面）、`disk_sphere_wireframe`（$D^2$ 收口成 $S^2$）、`cylinder_wireframe`、`polyhedron`、`cube_tetra_wireframe`（$I*I$）、`cone_wireframe`、`house_two_rooms`、`torus_with_disks`；`GluingPolygon`（邊字、箭頭、頂點類上色）、`GraphDiagram`（壓掉生成樹 `set_collapse`）、`ThickStrokes`（粗字母縮成細字母 `set_t`）、`TwoHoleRetraction`、`antipodal_circle`、`bead`／`necklace`／`bead_string`／`balloon`／`bouquet`、`BeadsOnCircle`（`set_slide`）、`attach_degree_figure`、`ChiCounter`（右上角的 $\chi$ 計數器，`change()`）；不用 `Surface`／`Sphere`（這台的 wgpu 會出錯） 第 1 章加：空間曲線投影（連結的圓、Borromean、環面紐結，交叉處留缺口）、螺旋線與提升、`CoverGraph`（覆疊圖，`set_project` 投影到 8 字）、`figure_eight`、`perm_arrows`、分形樹、路徑的積與 V 形正方形、長方形網格、字的方塊列、`Pi1Badge`（右上角的 $\pi_1$ 牌子）（第 0 章的元件不變） 第 2 章加：`ChainGraph`、`DeltaSquare`、`OrientedSimplex`、`MatrixMob`（Smith 標準形步驟）、`CDGrid`（`exact_row`、`five_lemma`、`ses_grid` 追圖）、稜柱、重心細分、立方體面黏合、透鏡、角球面、虧格 $g$ 曲面、`CircleComplex`、`HBadge`（右上角的 $H_*$ 牌子） 第 3 章加：上鏈的邊值與落差、橫截弧／等高線、對偶的鏈複形（箭頭反轉）、前面／後面上色的單形、杯積表、多項式環的梯子、`PascalMod2`、沿路徑移動並翻面的定向小圓箭頭、對偶胞腔（立方體 ↔ 八面體）、帶正負號的三角形、`ConedPolygon`、相交形式矩陣、`CohBadge`（右上角的 $H^*$ 牌子） 第 4 章加：`PiBadge`、`PiTable`（$\pi_i(S^n)$ 表）、長正合序列梯子、Hopf 纖維與巢狀環面、Postnikov 塔、Bott 鐘、穩定莖點圖、Pascal mod $p$、Adem 圖等 第 3 章附加主題加：胞腔叉積格子、Bockstein 格子、望遠鏡、$p$ 進剩餘樹、權重條、$SO(n)$ 胞腔梯子等 附錄加：實數線胞腔、耳環、PA.4 領口、Dowker 格子、二進方塊、錐嵌入、有限空間、映射柱收縮、單純集格路徑等 |

---

### 4.2z18 `combkit.hopf`（Python＋numpy＋sympy）與 `combkit.draw.hopf_draw`（ManimGL）

Hopf 代數（hopf_alg 專案，1.88.0）。`hopf`：有限維 Hopf 代數 `FinHopf`（結構常數 mu、delta、unit、eps、S；`mul`、`comul`、`mul2`、`axioms`（結合、單位、餘結合、餘單位、雙代數、對極）、`conv`（捲積 ∇∘(F⊗G)∘Δ）、`solve_antipode`（解線性方程組，秩 = d² 表示唯一）、`dual`、`is_comm`／`is_cocomm`、`S_order`、`antihom_S`、`group_likes`、`primitives`、`is_hopf_sub`、`terms`）；例子 `group_algebra`／`function_algebra`（`cyclic(n)`、`S3()`）、`sweedler`（H4，S 的階 4）、`taft(n)`（維數 n²、S 的階 2n）、`set_group_check`、`wiki_connecting_axiom`（S = 0 也滿足維基那條式子）；多項式與特徵 p（`binom_coproduct`、`exp_grouplike`、`char_p_frobenius`）、張量代數（`shuffle_delta`、`T_antipode`、`words_check`、`commutator_primitive`）、對稱函數（`e_list`、`h_list`、`p_list`、`alphabet_split_check`、`eh_identity`、`antipode_h`：S(h_k) = (−1)^k e_k）、Lie 群上同調（`POINCARE`、`poincare`、`graded_square_coeff`、`hopf_theorem_check`、`connected_counterexample`）、表示（`sweedler_rep`、`tensor_rep`、`dual_rep`、`evaluation_checks`：M*⊗M → K 是模同態、M⊗M* → K 不是）、弱 Hopf（`matrix_groupoid`、`weak_checks`）（`python -m combkit.hopf`）。`hopf_draw`：弦圖元件（由下往上讀）`wire`、`merge`（∇）、`split`（Δ）、`unit_node`、`counit_node`、`sbox`、`crossing`、`straight`，現成的 `diagram_assoc/coassoc/unit/bialgebra/antipode/convolution`；`el_tex`／`tensor_tex`（由向量寫出 Tex）、`mult_table`、`coeff_grid`、`pascal`、`poincare_bars`；顏色 ∇ 藍 `ALG`、Δ 橘 `COALG`、S 粉紅 `ANTI`、η／ε 綠 `UNITC`。範例 `ex85`；10 支影片、費曼式導讀與 GIF 學習頁在 `manim\projects\hopf_alg`。

### 4.2z19 `combkit.ring_barcode`（Python＋numpy）與 `combkit.draw.ring_art`（ManimGL）

jamcode 的 12 張平面作品：把 `ring_ovm` 的環形道路模擬畫成時空色帶與條碼。`sim`（有快取的模擬，順便 `validate` 檢查沒有撞車）、
`speed_field`（(H, W) 車速陣列：欄＝時間、列＝路上位置；`frame` 換到跟著波走的座標 x − ct，`times` 可給對數時間軸）、`deviation_field`（v − v0）、
`world_lines`、`phase_path`（車頭距—車速軌跡）、`jam_count`、`density_sweep`（L = 230 m 放 16..30 輛：穩定度指標 2(τ+τ_r)V'(s0) > 1 ⇔ 塞車 ⇔ N ≥ 21）、
`morning(seed)`（88 輛車、隨機起點）、`MAIN`、`BIG`（220 輛）、`COARSE`（無延遲、塞車團 6 → 3 合併）、`numbers()`（畫面上的每個數字：波速不論車數與起點都是 −18.5 km/h）
（`python -m combkit.ring_barcode`）。
`ring_art` 的 `RingPlate`（catalan_art 的 `FlatPlate` 加 `image`、`cache`）、`px`（畫面單位 → 4K 像素）、`colorize`（可分階的平面色帶）、`field_png`、`polar_png`（時間 → 半徑、位置 → 角度）、
六個調色盤 ASPHALT、SIGNAL、TAILLIGHT、CHALK、SODIUM、DUSK。範例 `ex90`；完整作品在 `manim\projects\art\jamcode`。

### 4.2z20 `combkit.chaos_forms`（Python＋numpy）與 `combkit.draw.chaos_art`（ManimGL）

chaosart 的 12 張平面作品：Lynch 第 8、14–17 章的混沌與碎形（計算都交給 `ds_maps`、`ds_chaos`）。`hist2d`（點集 → 計數格）、`bif_density`（分岔圖的密度，每欄好幾個參數）、`lyap_columns`（每欄的 Lyapunov 指數）、`henon_hist`／`henon_multi`（同一條 Hénon 軌道分批走上億步，一次數好幾個放大框）、`ifs_hist`（IFS 混沌遊戲分批）、`bulb_centre(q, p)`（心臟線上 p/q 泡泡的中心，Newton 求 $f_c^q(0)=0$）、`julia_phase`（Julia 集內部依落入週期的相位上色）、`julia_c`、`koch_island`、`levy`、`attractor`（Lorenz、Rössler、Chua）、`numbers()`（Feigenbaum δ、λ(4) = ln 2、週期 3 窗 1 + √8、相似維數、多重碎形的 α 範圍、Lorenz 的 λ₁、SFR 的 Kaplan–Yorke 維數）；`check()` 讀 `data/chaos_forms_sage.json`（SageMath 對照）（`python -m combkit.chaos_forms`）。
`chaos_art` 的 `ChaosPlate`（`RingPlate`）、`tone`（log 密度）、`equalize`（直方圖等化，分階時每階面積相近）、`density_png`、`tinted_png`（每欄自己的顏色）、`rgb_png`、`curve`，調色盤 FOREST、PAPER、ABYSS。範例 `ex95`；完整作品在 `manim\projects\art\chaosart`。

### 4.2z21 `combkit.perm_forms`（Python＋numpy／scipy）與 `combkit.draw.perm_art`（ManimGL）

permart 的 12 張平面作品：排列多面體（頂點、邊沿用 `sjt`、`perm_hedron`、`heap_perm`）。`proj`（到和 (1, …, 1) 垂直的正交座標）、`hull_faces`（凸包 → 面，共面的三角形合併）、`fvector`（任何維數）、`rot`、`solid`（截角八面體）、`facet_subset`（每一面 ↔ 子集 S）、`axis_class`（7 種方向）、`hex_tiles`、`honeycomb`（A₃* 平移）、`covolume`、`walk`（sjt／heap／lex，換成頂點）、`steps`（每步是邊還是弦）、`barcode`、`coxeter`（Coxeter 平面投影）、`weak_order`（弱序的哈斯圖）、`mahonian`、`fubini_grid`（75 個有序分割）、`zonotope_steps`（線段 [e_i, e_j] 依序做 Minkowski 和）、`net`（展開圖：隨機生成樹、不重疊、最填滿畫框）、`hook_walk`（均勻標準楊表）、`edelman_greene`（階梯形楊表 → w₀ 的約化字）、`sorting_network`、`wiring`、`reduced_word_count`、`stanley`；`numbers()`、`check()` 讀 `data/perm_forms_sage.json`（SageMath 對照）（`python -m combkit.perm_forms`）。
`perm_art` 的 `PermPlate`（`RingPlate`）、`flat2`、`solid_faces`（朝向觀者的面，由遠到近）、`shade`（依朝向分階變淡）、`seg`、`polyline`，調色盤 PLUM、SLATE、CORAL（也帶進 `chaos_art` 的調色盤）。範例 `ex97`；完整作品在 `manim\projects\art\permart`。

### 4.2z22 `combkit.geo_forms`（Python＋numpy）與 `combkit.draw.geo_art`（ManimGL）

geoart 的 12 張平面作品：測地線之花（`dg_core` 的函數當第二種算法）。`Rev`（度量 E(u) du² + G(u) dv² 的旋轉面：`fan` 一次積一整把測地線、`clairaut`、`embed`、`normal`、`velocity3`）、`torus`、`sphere`、`pseudosphere`、`catenoid`、`zoll`（Zoll 曲面 (1 + h(cos r))² dr² + sin² r dθ²，每條測地線閉合、長 2π）、`zoll_period`、`zoll_embed_margin`、`Ellipsoid`（三軸橢球，在 ℝ³ 裡積分）、`conj_neighbors`（相鄰測地線的差變號 → 第一共軛點）、`jacobi_t1`（J'' + KJ = 0）、`cusp_count`、`hp_ray`（半平面的精確測地線）、`pseudo_ray`、`hyp_triangle`、`disk_fold`（Poincaré 圓盤的三面鏡摺疊）、`sphere_fan`、`holonomy`、`transport_angle`、`transport_frame_angle`、`ico_vertices`、`h3_walls`、`sphere_fold`、`h3_order`、`h3_mirrors`、`ico_coloring`、`torus_conj`、`ellipsoid_conj`；`numbers()`、`check()` 讀 `data/geo_forms_sage.json`（SageMath 對照）（`python -m combkit.geo_forms`）。
`geo_art` 的 `Raster`（4K z-buffer 點陣、超取樣、快取）、`splat_surface`（參數曲面取樣到點陣）、`sphere_hits`、`disk_points`（逐像素）、`runs`（ℝ³ 曲線沒被擋住的段，碎段丟掉）、`chart_runs`、`shade_rgb`、`rgbs`、`mix`、`view`、`project`、`mask_outside`、`GeoPlate`，調色盤 INDIGO、SAND、OLIVE（也帶進 `perm_art` 以前的調色盤）。範例 `ex101`；完整作品在 `manim\projects\art\geoart`。

### 4.2z23 `combkit.cycle_forms`（Python＋numpy＋numba）與 `combkit.draw.cycle_art`（ManimGL）

cycleart 的 12 張平面作品：極限環套娃（計算都交給 `ds_lcbif`、`ds_hilbert`：Lynch 第 10、11 章）。`nest_coeffs`（Liénard 的 F，Melnikov 函數 ∝ Π (r² − r_j²)）、`nest_eps`、`nest`（ẋ = y − εF(x)、ẏ = −x 的五個環）、`polar_r`、`star_ok`、`ring_index`（點在幾個環裡面）、`hilbert_cells`、`formula_ok`（表 11.1 對 p. 290 的公式）、`relax`、`waves`（μ = 0.2…20 一週期的 x(t)）、`sphere_flow`（球面上一批點同時往前流，numba 平行）、`ex2_fate`、`ex2_disk`（例 11.2 的圓盤去向格，快取）、`ex2_curves`、`ex2_extra`、`quad3`、`quad3_cycles`、`quad3_d`、`homoclinic`、`fold_point`、`fold_rings`、`eyes`、`eyes_melnikov`、`divergence`、`disp_sys`、`disp_map`（(a3, c) 平面的位移 d(c)，快取）、`disp_cycles`、`disp_thresh`；`numbers()`、`check()` 讀 `data/cycle_forms_sage.json`（SageMath 對照）（`python -m combkit.cycle_forms`）。
`cycle_art` 的 `Frame`（畫面長方形 ↔ 相平面的 box；`grid` 給 4K 超取樣格點、`png` 縮小存檔）、`fit_frame`、`region_rgb`、`band_field`、`smooth_up`、`dashed`（虛線折線）、`ring_mob`、`CyclePlate`，調色盤 PEONY、TEAL、COPPER（也帶進 `geo_art` 以前的調色盤與畫法）。範例 `ex102`；完整作品在 `manim\projects\art\cycleart`。

### 4.2z24 `combkit.lobe_forms`（Python＋numpy）與 `combkit.draw.lobe_art`（ManimGL）

lobeart 的 12 張平面作品：切削穩定葉（計算都交給 `milling_core`、`dde_core`：milling_dde 專案）。`lobe_map`（(w, Ω) 格的主導乘子 |μ|、arg μ、類別 0 穩定／1 Hopf／2 flip／3 fold，快取）、`ridge`、`ridge_whi`、`RIDGE_AD`、`k1_full`、`turning_lobes`、`chatter_freq`、`sims`（穩定、Hopf、flip 三點的時域模擬，快取）、`mult_loci`、`mathieu_grid`（Mathieu 單值矩陣的跡，整個格子一起用 RK4 積）、`mathieu_map`、`dmathieu_map`（時滯 Mathieu 的不穩定乘子個數，快取）、`lambert_loci`、`hutch_loop`；`numbers()`、`check()` 讀 `data/lobe_forms_sage.json`（SageMath 對照）（`python -m combkit.lobe_forms`）。
`lobe_art` 的 `smooth_bands`、`nearest_up`、`stack_rgb`、`ridge_poly`、`LobePlate`，調色盤 STEEL、OCHRE、SLATEBLUE（也帶進 `cycle_art` 以前的調色盤與畫法）。範例 `ex103`；完整作品在 `manim\projects\art\lobeart`。

### 4.2z25 `combkit.neuro_forms`（Python＋numpy／scipy）與 `combkit.draw.neuro_art`（ManimGL）

neuroart 的 12 張平面作品：神經的節拍（計算都交給 `ds_oscill`、`ds_neural`：Lynch 第 20、21 章）。`HH_I`、`hh_runs`（40 個常數電流的 V(t) 與放電時刻，快取）、`hh_loops`（持續放電的 (V, n) 環）、`fhn_hopf`、`fhn_field`、`fhn_C`、`fhn_cycles`、`adder`、`multiplier`（振子邏輯的 u(t) 與位元）、`jj_run`、`mem_loops`、`recall_seed`、`recall_frames`、`hop_landscape`、`hop_paths`、`nm_bif`（神經模組只改 b1 的分岔圖，快取）；`numbers()`、`check()` 讀 `data/neuro_forms_sage.json`（SageMath 對照）（`python -m combkit.neuro_forms`）。
`neuro_art` 的 `direction_bands`（向量場方向角分階）、`strip_rgb`、`hist_bands`（點雲密度分階）、`pixel_digit`（9×9 像素數字）、`NeuroPlate`，調色盤 NEURON、SYNAPSE、AXON（也帶進 `lobe_art` 以前的調色盤與畫法）。範例 `ex104`；完整作品在 `manim\projects\art\neuroart`。

### 4.2z26 `combkit.shuffle_forms`（Python＋numpy）與 `combkit.draw.shuffle_art`（ManimGL）

shuffleart 的 12 張平面作品：洗牌的偏差（天真洗牌與 Sattolo 的列舉沿用 `fy_shuffle`）。位置表 P[a][b]（原位置 a 的牌落在 b 的機率）都用「一張牌的位置是馬可夫鏈」精確算，`num=float` 或 `num=Fraction`：`naive_matrix`、`fy_matrix`、`naive_counts`（n^n 種骰子落在 n! 個排列的次數）、`mod_rows`（取模的偏差）、`bubble_matrix`、`insertion_matrix`、`merge_matrix`、`quick_matrix`（比較函數換成公平硬幣；`coin_sort`、`coin_sort_enum` 走遍所有硬幣序列）、`riffle_matrix`、`riffle_enum`（GSR）、`eulerian`、`rising_dist`、`riffle_tv`、`tv_map`（Bayer–Diaconis，精確分數）、`riffle_perm_dist`、`overhand_matrix`、`overhand_enum`、`faro_out`、`faro_in`、`cycles`、`order`、`weave`、`sattolo_cycles`、`crossings`、`mpow`；`numbers()`、`check()` 讀 `data/shuffle_forms_sage.json`（SageMath 對照）（`python -m combkit.shuffle_forms`，約 4 秒）。
`shuffle_art` 的 `log_bands`（比值取 log2 分階）、`diverging`（偏少……均勻……偏多的顏色）、`cell_rgb`（格子點陣，有縫）、`smooth_step`（S 形連線）、`circle_pts`、`ShufflePlate`（`raster`、`cells`、`curve`），調色盤 FELT、PAPER、CASINO（也帶進 `neuro_art` 以前的調色盤與畫法）。範例 `ex105`；完整作品在 `manim\projects\art\shuffleart`。

### 4.2z27 `combkit.hedge_forms`（Python＋numpy）與 `combkit.draw.hedge_art`（ManimGL）

hedgeart 的 12 張平面作品：Chern–Simons 刺蝟（慣例與小計算沿用 `cs_core`：freed_cs 專案）。SU(2) 元素存成單位四元數、全部向量化：`qmul`、`qconj`、`qmat`、`profile`、`profile_inv`（f = nπ(1 − P(r))，預設 P = 3r² − 2r³，`prof="lin"` 是 cs_core 的 P = r）、`hedge_q`、`field_q`（刺蝟的乘積）、`spines`、`density`（纏繞密度 det(v₁, v₂, v₃)/(2π²)）、`density_radial`、`degree3d`（格點積分的映射度）、`hopf`、`fiber_base`、`fiber_curves`（Hopf 纖維的原像，解析）、`fiber_points`、`linking`（Gauss 環繞數）、`lens_values`（L(p, 1) 的 CS 值 n²/p mod 1）、`fricke`、`pants_density`、`hol_path`（圓上聯絡的水平截面，RK4）、`stereo`；`numbers()`、`check()` 讀 `data/hedge_forms_sage.json`（SageMath 對照）（`python -m combkit.hedge_forms`，約 2 分鐘）。
`hedge_art` 的 `signed_bands`（有號的值分階）、`arrow`（刺）、`tube_splat`（3 維曲線畫成會互相遮住的管子，用 `geo_art.Raster` 的 z-buffer）、`HedgePlate`，調色盤 QUILL、VELLUM、AURORA（也帶進 `shuffle_art` 以前的調色盤與畫法）。範例 `ex106`；完整作品在 `manim\projects\art\hedgeart`。

### 4.2z28 `combkit.sand_forms`（Python＋numpy）與 `combkit.draw.sand_art`（ManimGL）

sandart 的 12 張平面作品：沙堆的恆等元（Abelian sandpile；方格的慣例和 SageMath 的 `sandpiles.Grid` 相同：格子外是匯）。`stabilize`（每一輪讓所有 ≥ 4 的格子一起倒 ⌊z/4⌋ 次，只在有在倒的格子附近的窗口裡算；`odo=True` 一併回傳 odometer）、`add`、`c_max`、`identity`（(k − (k)°)°）、`burning`、`burn`（燃燒演算法：是否遞迴、每格在第幾輪倒）、`inverse`、`center_pile`（無限格子上中心放 N 粒：方格、三角格、蜂巢格）、`tri_stabilize`、`hex_stabilize`、`lattice_xy`、`lcg_sites`（和 Sage 腳本相同的線性同餘亂數）、`avalanches`（一次加一粒：每次崩塌的倒塌次數、面積、最大幾次的足跡）、`log_hist`、`laplacian`、`det_exact`（Bareiss）、`order_formula`、`group_orders`、`invariant_factors`（讀 Sage 的 json）；`numbers()`、`check()` 讀 `data/sand_forms_sage.json`（SageMath 對照）（`python -m combkit.sand_forms`，約 35 秒）。
`sand_art` 的 `height_rgb`、`nearest_site`（像素 → 最近的格點）、`lattice_png`（三角格、蜂巢格的 Voronoi 胞點陣）、`SandPlate`（`grid`），調色盤 DUNE、BASALT、CORAL、GLACIER（也帶進 `hedge_art` 以前的調色盤與畫法）。範例 `ex107`；完整作品在 `manim\projects\art\sandart`。

### 4.2z29 `combkit.braid_forms`（Python＋numpy）與 `combkit.draw.braid_art`（ManimGL）

braidart 的 12 張平面作品：辮與結（辮子字詞 i = σ_i、−i = σ_i⁻¹，慣例和 SageMath 的 `BraidGroup`、`Link` 相同；σ_i 是正交叉）。`knot_table`、`knot`（KnotInfo 的 3–12 交叉 2977 個質結的辮子字詞，`data/knot_table.json`）、`perm`、`cycles`、`components`、`burau`（精確的 Laurent 多項式矩陣，reduced 與否都和 Sage 逐項相同）、`pm_entry`、`alexander`（det(I − ρ̃)·(1 − t)/(1 − tⁿ)，單位根上數值求值再 FFT 還原）、`bracket_A`、`jones_2`（Kauffman 括號在 Temperley–Lieb 基底上逐個交叉展開；Jones 的次方存成 2 × t 的次方）、`torus_alexander`、`torus_jones_2`、`braid_pd`（閉合辮子的 PD 碼與各分量的邊）、`pd_signs`、`pd_jones_2`（括號的邊界收縮法）、`pd_alexander`（Wirtinger 的 Fox 矩陣）、`arcs`、`fox`（p 著色）、`columns`、`braid_layout`、`braid_curves`、`open_strands`、`annulus`（環形畫法，位置 1 在最外圈，不是鏡像）、`curve_pd`（空間閉曲線投影後找交叉、建 PD）、`linking_numbers`、`gauss_linking`、`lissajous`、`torus_curve`、`borromean`、`view`、`identify`、`lissajous_name`；`check()` 讀 `data/braid_forms_sage.json`（SageMath 對照）（`python -m combkit.braid_forms`，約 25 秒）。
`braid_art` 的 `tube`（`hedge_art.tube_splat` 的改版：外圈的深度再降 `rim_drop`，不切到同一條管子相鄰的段落）、`ribbon`、`dots`、`seifert_rgb`、`BraidPlate`（`ras_panel`），調色盤 LOOM、LINEN、TWILL、SILK（也帶進 `sand_art` 以前的調色盤與畫法）。範例 `ex108`；完整作品在 `manim\projects\art\braidart`。

### 4.2z30 `combkit.wigner_forms`（Python＋numpy）與 `combkit.draw.wigner_art`（ManimGL）

wignerart 的 12 張平面作品：角動量的織錦（慣例和 SageMath 的 `wigner_3j`、`wigner_6j`、`wigner_9j`、`clebsch_gordan` 相同；角動量可以是半整數，內部換成兩倍的整數）。`w3j_exact`、`w3j`、`w6j_exact`、`w6j`、`cg_exact`、`cg`（精確值是 (正負號, 平方的 Fraction)）、`w9j`、`map3j`、`map3j_j`、`map6j`、`cg_matrix`（分塊對角的正交矩陣）、`racah_matrix`、`ls_jj`、`jy`、`wigner_d`（exp(−iβJ_y) 的特徵分解）、`wigner_d_racah`（mpmath 的 Racah 和）、`tetra`、`ponzano_regge`、`pr_curve`；`check()` 讀 `data/wigner_forms_sage.json`（SageMath 對照）（`python -m combkit.wigner_forms`，約 1 秒）。
`wigner_art` 的 `signed_rgb`、`WignerPlate`（`signed`），調色盤 VELVET、IVORY、ENAMEL、PORCELAIN（也帶進 `braid_art` 以前的調色盤與畫法）。範例 `ex109`；完整作品在 `manim\projects\art\wignerart`。

### 4.2z31 `combkit.spin_forms`（Python＋numpy／scipy）與 `combkit.draw.spin_art`（ManimGL）

spinart 的 12 張平面作品：自旋玻璃的超度量樹（Sherrington–Kirkpatrick 模型 H = −Σ_{i<j} J_ij σ_i σ_j，J_ij ~ N(0, 1/N)）。`lcg_uniform`、`sk_couplings`（和 Sage 腳本相同的 LCG + Box–Muller）、`spins`、`energies`（分成兩半的矩陣形式）、`flat`、`gray`、`fields`、`local_minima`（分塊）、`descent`（最陡下降的盆地）、`barrier_tree`（能障樹；`fold=True` 把 σ 和 −σ 視為同一個）、`fwht`、`popcount`、`overlap_dist`（P_J(q)，XOR 卷積）、`thermo`、`glauber_gap`（熱浴 Glauber 的譜隙，稀疏矩陣）、`gauss`（E_z f(az + b)）、`rs_q`、`at_line`、`rs_thermo`、`rsb1`、`rsb1_eq`、`ground_energy`、`ground_states`、`brute`；`check()` 讀 `data/spin_forms_sage.json`（SageMath 對照）（`python -m combkit.spin_forms`，約 2 秒）。
`spin_art` 的 `band_rgb`、`SpinPlate`（`data`），調色盤 OBSIDIAN、QUARTZ、CINDER、MIST（也帶進 `wigner_art` 以前的調色盤與畫法）。範例 `ex110`；完整作品在 `manim\projects\art\spinart`。

### 4.2z32 `combkit.cover_forms`（Python＋numpy）與 `combkit.draw.cover_art`（ManimGL＋Pillow）

coverart 的 12 張平面作品：覆疊空間的花窗（8 字形的基本群 F₂ = ⟨a, b⟩；n 葉連通覆疊 ↔ 可遞的排列對）。`inv`、`canon`（從基點 BFS 的標準形）、`covers`、`covers_unbased`、`hall`、`tree_points`（群作用的等距嵌入）、`tree_layout`（組合式畫法）、`geodesic`、`psl_schreier`、`fold`（Stallings 摺疊）、`index_of`、`farey_triangles`、`to_disk`、`to_half`、`reduce_modular`（向量化）、`cusp_class`、`cusp_classes`、`sublattices`、`sigma`；`check()` 讀 `data/cover_forms_sage.json`（SageMath／GAP 對照）（`python -m combkit.cover_forms`，約 4 秒）。
`cover_art` 的 `pil_canvas`、`pil_save`、`disk_geodesic`、`schreier_mob`、`CoverPlate`（`pil`），調色盤 FRESCO、CRYPT、LEAD、VITRAIL（也帶進 `spin_art` 以前的調色盤與畫法）。範例 `ex111`；完整作品在 `manim\projects\art\coverart`。

### 4.2z33 `combkit.tree_forms`（純 Python＋numpy）與 `combkit.draw.tree_art`（ManimGL）

treeart 的 12 張平面作品：Butcher 樹林（有根樹用巢狀 tuple 表示，標準字串 `key` 和 Sage 腳本相同）。`key`、`normal`、`trees`、`depth`、`count_trees`（Cayley 的遞迴）、`order`、`gamma`、`sigma`、`alpha`、`METHODS`（12 個 Butcher 表，分數）、`EXPLICIT`、`psi`、`phi`、`method_order`、`cuts`（Connes–Kreimer 的可容許切法）、`stability`（R(z) 的分子與分母）、`r_eval`、`layout`；`check()` 讀 `data/tree_forms_sage.json`（SageMath 對照）（`python -m combkit.tree_forms`，約 1 秒）。
`tree_art` 的 `tree_mob`、`tree_size`、`circles_mob`、`TreePlate`，調色盤 MOSS、BIRCH、CANOPY、LICHEN（也帶進 `cover_art` 以前的調色盤與畫法）。範例 `ex112`；完整作品在 `manim\projects\art\treeart`。

### 4.2z34 `combkit.chladni_forms`（Python＋numpy／scipy）與 `combkit.draw.chladni_art`（ManimGL）

chladniart 的 12 張平面作品：對稱的節線（膜的 Laplace 特徵函數）。`square_mode`、`chladni`、`circle_mode`、`bessel_zero`、`tri_lattice_domain`、`lattice_modes`（三角格的圖 Laplacian，Dirichlet）、`group_action`、`CHAR_D4`、`CHAR_D6`、`CHAR_D3`、`classify`（投影算子）、`eigenspaces`、`lattice_classified`、`symmetric_member`、`d4_classify`、`chain_modes`、`ring_modes`、`nodal_domains`、`r2`；`check()` 讀 `data/chladni_forms_sage.json`（SageMath 對照）（`python -m combkit.chladni_forms`，約 2 秒）。
`chladni_art` 的 `sand_rgb`、`lattice_field`、`ChladniPlate`，調色盤 VIOLIN、ROSIN、MAPLE、HORN（也帶進 `tree_art` 以前的調色盤與畫法）。範例 `ex113`；完整作品在 `manim\projects\art\chladniart`。

### 4.2z35 `combkit.pers_forms`（Python＋numpy）與 `combkit.draw.pers_art`（ManimGL）

persart 的 12 張平面作品：持續同調的條碼。`lcg`、`circle`、`figure8`、`torus`、`klein`、`sphere`、`three_circles`、`maxmin`、`rips`、`persistence`（Z/2 係數，欄用 Python 整數當位元集合，clearing）、`betti`、`sublevel`、`random_walk`、`clouds`；`check()` 讀 `data/pers_forms_sage.json`（SageMath 對照）（`python -m combkit.pers_forms`，約 12 秒）。
`pers_art` 的 `cloud_mob`、`barcode_mob`、`PersPlate`，調色盤 GRAPHITE、NEWSPRINT、NIGHTFALL、PUMICE（也帶進 `chladni_art` 以前的調色盤與畫法）。範例 `ex114`；完整作品在 `manim\projects\art\persart`。

### 4.2z36 `combkit.tiling_forms`（Python＋numpy）與 `combkit.draw.tiling_art`（ManimGL＋Pillow）

tilingart 的 12 張平面作品：北極圈。`aztec`（domino shuffling，均勻）、`aztec_grid`、`frozen`、`aztec_count`、`kasteleyn_aztec`、`rect_count`（Kasteleyn 的乘積公式，mpmath）、`plane_partition`（monotone coupling from the past，均勻）、`macmahon`、`lozenges`、`arctic`；`check()` 讀 `data/tiling_forms_sage.json`（SageMath 對照），另含均勻性的卡方檢定（`python -m combkit.tiling_forms`，約 45 秒）。
`tiling_art` 的 `pil_polys`、`TilingPlate`（`polys`），調色盤 AZULEJO、PARQUET、INLAY、TESSERA（也帶進 `pers_art` 以前的調色盤與畫法）。範例 `ex115`；完整作品在 `manim\projects\art\tilingart`。

### 4.2z37 `combkit.basic_topo`（純 Python）

來自 armstrong_bt 專案（Armstrong《Basic Topology》書前＋第 1 章 → 動畫 B001、B101–B110），由 `tools/sync_from_armstrong_bt.py` 同步（原檔 `codes/utils/bt_intro.py`）。多面體 `POLYS`（五種正多面體、house、L 形柱、挖空的立方體 χ = 4、方框 χ = 0、兩個立方體只碰一點 χ = 3）與 `Poly.euler()`、`is_polyhedron()`；von Staudt 的證明 `spanning_tree`、`dual_graph`、`staudt`、`find_cycle`、`CUBE_SCHLEGEL`；Legendre 的球面面積 `face_angles`、`sph_area_girard`、`sph_area_solid`、`legendre`；同胚 `hom_f`、`stereo`、`wrap`；曲面 `surface(handles, mobius)`、`SURFACE_LIST`、`mobius_cut`；不變量 `cut_components`、`cut_points`、`winding`、`ANNULUS_LOOPS`；正多面體 `regular_solutions`；`check()` 讀 `data/basic_topo_sage.json`（SageMath 10.9：f-vector、單純複形的 χ 與同調、Γ 是否為樹、曲面與連通和、正多面體方程、球面面積）（`python -m combkit.basic_topo`）。畫圖沿用 `draw/at_draw.py`。範例 `ex116`；完整動畫在 `manim\projects\armstrong_bt`。

第 2 章 Continuity 的數學是 `combkit.basic_cont`（同一支工具同步，原檔 `codes/utils/bt_cont.py`；需要 numpy）：有限拓撲 `all_topologies`、`count_topologies`（1、4、29、355）、`count_preorders`（第二種算法）、`count_t0`、`count_t0_iso`（1、2、5、16）、`closure`、`interior`、`frontier`、`limit_points`、`count_continuous`；`wrap_preimage`、`stereo`（任意維）、`cone_extend`（引理 2.10）、`ball_to_cube`、`logistic`／`logit`；Peano 三角形曲線 `peano_points`、`peano_f`、`sup_gap`、`cover_gap`；三種距離 `d1`、`d2`、`d3`、`urysohn`（引理 2.14）、`tietze`／`tietze_example`（照書的證明逐步做）、`geom_sum`；`check()` 讀 `data/basic_cont_sage.json`（SageMath：Posets 計數、Stirling 數 × 有標號偏序集 = 有標號預序、等比級數、logistic 與球極投影的反函數）。範例 `ex120`。

第 3 章 Compactness and connectedness 的數學是 `combkit.basic_compact`（同一支工具同步，原檔 `codes/utils/bt_compact.py`）：書上的 [0,1] 開覆蓋與 10 段極小子覆蓋 `BOOK_SUB`、`covers`、`is_minimal`、`must_keep`；Heine–Borel 的「往前爬」`creep` 與二分 `bisect_bad`；`bound_cover`；`lebesgue_number`；管子引理 `tube`（63 個開矩形 → 4 條 → 12 個）、`check_cover_2d`；`components_minus`、`bisect_root`、`sine_zeros`、`concat_path`、`grid_path_components`、`to_sphere`；`check()` 讀 `data/basic_compact_sage.json`（SageMath：RealSet 的聯集與子覆蓋、連通塊數、多項式的實根、極限）。範例 `ex138`。

第 4 章 Identification spaces 的數學是 `combkit.basic_ident`（同一支工具同步，原檔 `codes/utils/bt_ident.py`）：Möbius 帶的分割 `mobius_partner`／`mobius_point`、有限空間的粘合拓撲 `quotient_topology`、`torus_classes`、錐 `cone_point`、`ball_to_sphere`；粘合引理的反例與圖 4.2 的弧；方格胞腔複形 `cube_complex`、`cube_surface`、Z₂ 商 `quotient`、捏點 `collapse`、整數 Smith 標準形的 `homology`（環面的三個 Z₂ 作用 → 球面、環面、Klein 瓶；P²、透鏡空間 `lens_complex`）；四元數 `quat_to_rot`（SO(3) ≅ P³）、O(2) 的關係；無理流 `flow_segments`、`closest_returns`、`gap_lengths`；平面晶體群的 Dirichlet 區域 `dirichlet`（精確有理數）；P² 與 Klein 瓶的嵌入 `p2_recover`、`kb_injective`；`check()` 讀 `data/basic_ident_sage.json`（SageMath：ChainComplex 的同調對內建曲面、四元數代數、理想的極小素理想、√2 的連分數、Polyhedron）。範例 `ex140`。

第 5 章 The fundamental group 的數學是 `combkit.basic_fund`（同一支工具同步，原檔 `codes/utils/bt_fund.py`）：同倫（直線、球面、p. 89 例 3 的 `ex3_F`）、迴圈乘法與重新參數化 `REPARAM_ASSOC`／`REPARAM_E`／`REPARAM_INV`、定理 5.17 的 `thm517_H`；圓的路徑提升 `lift_uv`（書上的 U、V 分段法）與 `lift_unwrap`、`degree`、同倫提升 `lift_homotopy`；Klein 瓶的仿射生成元 `klein_relations`、`lens_free`、`sphere_pieces`；形變收縮 `retract_G`、笨蛋帽 `dunce_homology`、`strip_boundary_components`（圓柱 2、Möbius 1）；Brouwer `cos_fixed`、`brouwer_fixed`、`retraction_point`；多邊形的奇偶 `crossings`／`winding_poly`；代數基本定理 `fta_winding`；`check()` 讀 `data/basic_fund_sage.json`（SageMath：內建複形的 fundamental_group、Klein 瓶表現的交換化、多項式的根、find_root、符號積分）。範例 `ex144`。

第 6 章 Triangulations 的數學是 `combkit.basic_tri`（同一支工具同步，原檔 `codes/utils/bt_tri.py`）：單純複形 `closure`、`f_vector`、`euler`、`is_surface`、`boundary_edges`；四面體、Möbius 帶、圓柱、3 × 3 格子的環面與 Klein 瓶、錐、`p2_from_mobius`、`double_torus`；整數 Smith 標準形的 `homology`；重心重分 `barycentric`、`sd_counts`、`sd_geometric`（mesh 與界 (2/3)ᵐ）；單純逼近 `approx_list`（p. 129 例 6.8：K、K¹ 沒有，K² 有 32 個，其中不遞減的 6 個）、`circle_star_m`；邊群 `maximal_tree`、`presentation`（G(K, L)）、`abelianize`；八面體對蹠作用的商 `octa_quotients`、問題 28 的條件 `prob28_ok`、矩曲線 `moment_curve`；`aerial_count`、`schreier_rank`；`check()` 讀 `data/basic_tri_sage.json`（SageMath：SimplicialComplex 的同調與 fundamental_group、barycentric_subdivision、FreeGroup 表現的交換化、平面圖判定、行列式）。範例 `ex148`。

第 7 章 Surfaces 的數學是 `combkit.basic_surf`（同一支工具同步，原檔 `codes/utils/bt_surf.py`；import `basic_tri`）：組合曲面 `surface_report`（閉的或有邊界）；定向 `orient`（卡住時回傳三角形的圈）、`induced`、`orientation_signs`、`mobius_witness`；對偶圖 `dual_graph`、`dual_numbers`（χ(K) = χ(T) + χ(Γ)）、`TN_split`；快速重心重分 `sd`、`sd2`；加厚 `thicken`、`thicken_type`（圓盤／圓柱／Möbius 帶）、`star_chain`（引理 7.10）；`separates`、`fundamental_cycles`、手術 `surgery`、`reduce_to_sphere`（推論 7.12）、`klein_curves`（問題 17）、`classify`；曲面符號 `word_H`、`word_M`、`word_Hr`、`word_Mr`、`word_info`（V、E、χ、可定向、邊界圓、種類）、`pi1_ab`、`free_rank`、多邊形模型 `polygon_model`；連通和 `connected_sum`、`H_complex`、`M_complex`；無固定點作用的商 `free_quotient`（環面 → Klein 瓶）。`check()` 讀 `data/basic_surf_sage.json`（SageMath：同調、Euler 示性數、is_pseudomanifold、SurfaceOfGenus、FreeGroup 交換化、fundamental_group）。範例 `ex155`。

第 8 章 Simplicial homology 的數學是 `combkit.basic_homol`（同一支工具同步，原檔 `codes/utils/bt_homol.py`；import `basic_tri`、`basic_surf`）：有向單形與鏈 `osimp`、`chain`、`add`、`bd`（∂∂ = 0）、`cycle_of`；整數 Smith 標準形含變換 `smith_full`、`solve_int`、`is_boundary`、`homologous`；例子 `FIG85`、`fundamental_cycle`、錐的 `cone_d`、`ab_vs_H1`（H₁ = π₁ 交換化）、`dunce_hat`、`mobius_center`、`holed`、`projective(n)`（Pⁿ）、有理 `betti`；鏈映射 `chain_map`、`HEX_TO_TRI`（z ↦ z² 給 2 倍）；星形重分 `stellar`、`chi_map`、`theta_map`、`bary_by_stellar`；接近的單純映射之間的鏈同倫 `chain_homotopy`、`close_pair`。`check()` 讀 `data/basic_homol_sage.json`（SageMath：同調、fundamental_group、smith_form 判斷是不是邊界、stellar_subdivision、barycentric_subdivision）。範例 `ex156`。

來自 apostol_ma 專案（Apostol《Mathematical Analysis》2e 書前＋第 1 章 The Real and Complex Number Systems → 動畫 A001、A101–A112），由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.real_complex`（原檔 `codes/utils/ma_numbers.py`）：公理記分板 `BOARD`（ℤ、ℤ₅、ℚ、ℝ、ℂ、ℝ* × 公理 1–10，含理由）、`zmod_orders`（ℤ₅ 的 120 種排序沒有一種滿足公理 7）、ℝ* 的 `ext_add`／`ext_mul`；定理 1.6 的減法 `sub_gcd`、`ext_gcd`、`euclid_rect`；`e_trap`（e 無理的夾擠）、`pell_seq`、`q_hole`（ℚ 的洞）；`digits`（定理 1.20，兩種定義、任意進位、√m 精確）、`digits_greedy`、`nested`、`factorial_base`；`cs_parts`（Cauchy–Schwarz 的拋物線與 Lagrange 差）；數對 `Pair`、主輻角 `arg`、`n12`（定理 1.48）、`Log`、`cpow`、`roots`、`ccos`、`acos_two`、偽序 `pseudo_order`；`stereo`、`cap_height`（Riemann 球）；`demoivre`、`P_coeffs`、`cot_sums`、`basel_bounds`（π²/6 的夾擠）；書前 `DEPS`、`prerequisites`、`longest_chains`；`card_values(code)`。`check()` 讀 `data/real_complex_sage.json`（SageMath 10.9：factor、xgcd、continued_fraction、RealField、GF(5)、solve、PolynomialRing、CC、QQbar、DiGraph，34 項）（`python -m combkit.real_complex`）。畫圖 `combkit.draw.real_complex_draw`（原檔 `codes/utils/ma_draw.py`）：`AxiomBoard`、`RealLine`、`ZoomLadder`、`EuclidRect`、`cs_parabola`、`cplane`／`cvec`／`angle_arc`、`roots_circle`、`log_ladder`、`ExpStrip`（e^z 把帶子捲成平面）、`RiemannSphere`、`DepGraph`。範例 `ex157`；完整動畫在 `manim\projects\apostol_ma`。

第 2 章 Some Basic Notions of Set Theory（apostol_ma 動畫 A201–A208）同樣由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.set_notions`（原檔 `codes/utils/ma_sets.py`）：有序對的五種寫法在 $V_2$、$V_3$ 上的撞號數 `PAIR_TABLE`（Kuratowski、Wiener 不撞；$\{a,\{b\}\}$ 撞 1 次）、`kur_parts`、`cart`；圖 2.1 的四個關係 `FIG21`、`vline_hits`、`is_function`；習題 2.2 的性質表 `REL22_TABLE`；`sector_image`（$z^2$ 扇形）；習題 2.3 的合成 `EX23`、`cubic_converse`；習題 2.5 的 Venn 8 塊 `ex25_regions`、`img_sq`／`pre_sq`、`ex223`（$f(T)=2$）；`injections`、`Z_list`；定理 2.16 的 `thm216_k`、定理 2.18 的 `f23`／`f23_inv`／`f23_range`、蛇形編號 `snake`／`snake_inv`；定理 2.26 的 `disjointify`、`MULT235`；$\mathbf{Q}^+$ 的 `qplus_list`／`qplus_index`（用 $\varphi$）；代數數按高度 `alg_heights`；對角線 `diag_rows`／`diag_y`、`flip01_rows`、`cantor_D`；主線 `DEF_LADDER`、`COUNT_BOARD`；`card_values(code)`。`check()` 讀 `data/set_notions_sage.json`（SageMath 10.9：factor、solve、propcalc 的 is_tautology、primes_first_n、euler_phi、Set、PolynomialRing(ZZ).roots(AA)、RealField、falling_factorial、Subsets，23 項）（`python -m combkit.set_notions`）。畫圖 `combkit.draw.set_notions_draw`（原檔 `codes/utils/ma_sets_draw.py`）：`set_box`（集合＝盒子）、`DefLadder`（定義階梯）、`CountBoard`（可數性記分板）、`ArrowMap`、`RelationPlot`／`vline`／`vline_hits`、`MirrorPlot`（對 $y=x$ 翻轉）、`sector_pair`、`Venn2`／`Venn3`（布林運算切塊）、`CheckTable`、`PairGrid`（$2^m3^n$／蛇形／分數）、`DigitTable`（對角線）。範例 `ex167`。

第 3 章 Elements of Point Set Topology（apostol_ma 動畫 A301–A308）同樣由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.point_topology`（原檔 `codes/utils/ma_topo.py`；import `set_notions`）：範數 `dot`／`norm`／`norm1`／`norminf`；區間的有限聯集 `Interval`、`IntervalSet`（`interior`、`closure`、`boundary`、`is_open`、`is_closed`、`components`、`component_of`、`max_radius`；`iv`、`ivset` 用字串造）；$\bigcap(-1/n,1/n)$ 的 `kick_out_n`；開集結構定理的「號碼最小的有理數」`first_rational`、`R303_FIRST`；聚點 `ball_count`、習題 3.2 的 `EX32`；二分法 `bisect_track_1d`（$\sin n$）、`bisect_track_2d`（$(\cos n,\sin 2n)$）；Cantor 集 `cantor_level`、`ternary`；定理 3.27 的有理球 `simplest_between`、`rational_ball`（$(\sqrt2,\pi/3)$、$r=1/2$ → $y=(7/5,1)$、$q=1/5$）；習題 3.18 的 `disk_t_range`；覆蓋 `cover_15`、`greedy_subcover`（[0,1] 要 7 把）、`heine_borel_Q`；度量 `metric(kind)`、`ball_outline`（l1、l2、linf、ell4、lp）；主線 `TOPO_BOARD`（10 個集合 × 開、閉、有界、聚點集、緊）；`card_values(code)`。`check()` 讀 `data/point_topology_sage.json`（SageMath 10.9：vector 的 norm、RealSet 的 is_open／closure／boundary／difference、RR 的 sin、RealIntervalField.simplest_rational、solve 不等式、integrate、ceil）（`python -m combkit.point_topology`）。畫圖 `combkit.draw.point_topology_draw`（原檔 `codes/utils/ma_topo_draw.py`）：`TopoBoard`（拓撲記分板）、`draw_ivset`、`point_set`、`probe1d`／`probe2d`（球探針）、`color_by_ball`、`bisect_bars`、`nested_squares`、`umbrella`／`umbrellas`（覆蓋的傘）、`cantor_bars`、`nested_intervals`、`rational_ball_fig`（圖 3.2）、`metric_balls`、`metric_label`。範例 `ex169`。

第 4 章 Limits and Continuity（apostol_ma 動畫 A401–A408）同樣由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.limits_continuity`（原檔 `codes/utils/ma_limits.py`；import `point_topology`）：數列 `seq401`、`n_for_eps`（$1+(-1)^n/n$ 的 $\varepsilon$–$N$）、定理 4.4 的 `sqrt2_q`；$(1+\sqrt2)^n$ 的 `pell`、`RATIOS`、`cauchy_N`；`delta_rule_sq`、`best_delta_sq`（$x^2$ 在 2）、`along_line`（$\frac{xy}{x^2+y^2}$）、習題 4.17 的 `ex417_gap`；逆像 `preimage_sq`、`image_sq_sym`；$x^3-x$ 的極值、$e^{2\pi ix}$ 的 $2\sin\frac\pi n$；主線 `KEEP_BOARD`（6 個性質 × 逆像、正像、同胚）；Bolzano 勘根 `bisect_root`、`ROOT_TRACK`（$x^3-x-1$）；`local_delta`（$\frac1x$ 的 $\frac{\varepsilon p^2}{1+\varepsilon p}$）、習題 4.68(b) 的 `newton_iter`、`COS_ITER`、`DOTTIE`；五個不連續例子 `FIVE`、`one_sided`、跳躍函數 `jump_F`；`card_values(code)`。`check()` 讀 `data/limits_continuity_sage.json`（SageMath 10.9：continued_fraction、limit（含 dir）、solve、RealSet、find_local_maximum、find_root、RealIntervalField.simplest_rational）（`python -m combkit.limits_continuity`）。畫圖 `combkit.draw.limits_continuity_draw`（原檔 `codes/utils/ma_limits_draw.py`）：`plot_axes`（range 起點須是 step 的整數倍）、`curve`、`hole`、`solid`、`EpsDeltaStage`（ε–δ 遊戲台：`band`、`window`、`verdict`）、`SeqTail`、`KeepBoard`、`pullback`、`cobweb`、`sine_curve`、`step_graph`。範例 `ex173`。

第 5 章 Derivatives（apostol_ma 動畫 A501–A508）同樣由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.derivatives`（原檔 `codes/utils/ma_deriv.py`；純 Python）：`sec_slope`、`R501`（$x^2$ 在 1 的割線斜率 $3,\tfrac52,\tfrac{21}{10},\tfrac{201}{100}$、$f^*=x+1$、圖 5.1、$\lvert x\rvert$）；`R502`（積的恆等式在 $x=2$、連鎖律 24、Leibniz）；`R503`、`FIG52`（$x^{1/3}$、$\sqrt x$ 的差商、圖 5.2 的單側導數表）、`wiggle`（$x+2x^2\sin\frac1x$：$w'(0)=1$ 但附近有 $w'=-1$）；`R504`（$x^3-3x$、Rolle 的 $x^3-x$）；`R505`（$x^3$ 在 $[0,2]$ 的 $c=\frac2{\sqrt3}$、習題 5.11 的 $\theta$、習題 5.12 的陷阱 $c=\frac{3+\sqrt{33}}{12}$）；`h2`、`h2_d`、`R506`（$x^2\sin\frac1x$ 與 Darboux）；`TAYLOR_E`、`TAYLOR_X1`、`sin_taylor`、`flat`（$e^{-1/x^2}$）；`f514`、`u_ex`、`v_ex`、`ex_quot`、`R508`（偏導與 Cauchy–Riemann 的反例）；主線 `DIFF_BOARD`（7 個函數 × 在 0 連續、$f'(0)$、$f'$ 在 0 連續）；`card_values(code)`。`check()` 讀 `data/derivatives_sage.json`（SageMath 10.9：limit（含 dir）、diff、solve、taylor、find_root、複數 I）（`python -m combkit.derivatives`）。畫圖 `combkit.draw.derivatives_draw`（原檔 `codes/utils/ma_deriv_draw.py`；import `limits_continuity_draw`）：`SecantLens`（割線放大鏡：`secant`、`tangent`、`zoom_box`）、`zoom_box`（x、y 同比例的放大框）、`line_through`、`tangent_at_param`、`DiffBoard`。範例 `ex175`。

第 6 章 Functions of Bounded Variation and Rectifiable Curves（apostol_ma 動畫 A601–A606）同樣由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.bounded_variation`（原檔 `codes/utils/ma_bv.py`；numpy、scipy）：`var_sum`（分割上的 $\sum\lvert\Delta f_k\rvert$）、`poly_len`（內接折線長）、`var_by_crit`（在 $f'$ 的零點切開求總變差，習題 6.3）；`jumpy`、`jumpy_left`、`jump_at`、`jump_points`（在 $1-2^{-k}$ 跳 $2^{-k}$ 的遞增函數）、`R601`（定理 6.1 的 $y_k$ 與伸縮和、定理 6.2 的 $S_m$）、`RATS`、`rat_stair`（每個有理數都跳）；`SIN_PARTS`、`SIN_SUMS`（$\sin$ 的分割和 $0,0,2,2\sqrt3,4$）、`xcos`、`harmonic_sum`、`H`（例 1：分割和＝調和數）、`x2cos`、`x2cos_variation`（$x^2\cos\frac1x$ 的總變差 $\approx0.9312$，兩法）、`sqrtsin`（習題 6.1(b)）；`R603`（$x^3-3x$ 的 $V=12=6+6$、加點 $4\to\frac{27}4$、$\sin\pm\cos$、$\sin\cos$、$\frac1{2+\sin x}$）；`sin_V`、`sin_D`、`sin_p`、`sin_n`、`jump_sin`、`jump_sin_V`（Jordan 分解、正負變差、$V$ 隨 $f$ 跳）；`R605`、`LOOP`（正 $n$ 邊形、自交曲線 $(t^2-1,t^3-t)$ 的折線與弧長 $7.2378$）；`pause_phase`、`pause_s`、`cusp_s`、`cusp_s_inv`、`CUSP_L`、`R606`（停頓的路徑、$(t^2,t^3)$ 的弧長參數、習題 6.10 的對稱化）；主線 `BV_BOARD`（7 個函數 × 在 $[0,1]$ 連續、$f'$ 有界、有界變差）；`card_values(code)`。`check()` 讀 `data/bounded_variation_sage.json`（SageMath 10.9：sum、solve、limit、integrate、numerical_integral、find_root；Sage 沒有總變差函數，用臨界點化簡分割和）（`python -m combkit.bounded_variation`）。畫圖 `combkit.draw.bounded_variation_draw`（原檔 `codes/utils/ma_bv_draw.py`；import `limits_continuity_draw`）：`VariationMeter`（變差計：`partition`、`meter`、`meter_line`、`fit_meter`）、`jump_graph`、`BVBoard`、`PathPlot`（`polygon`、`dot`、`point`）、`time_line`。範例 `ex179`。

第 7 章 The Riemann–Stieltjes Integral（apostol_ma 動畫 A701–A710）同樣由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.riemann_stieltjes`（原檔 `codes/utils/ma_rs.py`；numpy、scipy；借用 `bounded_variation`）：`uniform`、`tags`（左／右／中點取點）、`rs_sum`（$S(P,f,\alpha)$，Fraction 時精確）、`darboux`、`bounds_mono`、`bounds_crit`（上和、下和）；`floor_`、`saw`、`sq`、`cube`、`ident`；`R701`（$\int_0^1x\,d(x^2)=\frac23$ 的左右中點和、線性與可加性）；`R702`（分部積分 $\frac35+\frac25=1$、換變數、合併分割）；`step3`、`f703`、`alpha0`、`f_book2`、`floor_plus`、`R703`（定理 7.8、7.9、7.11、7.12：階梯積分子與 $\int_0^4x^2\,d[x]=30$）；`H`、`euler_I`、`primes_upto`、`prime_pi`、`theta`、`pi_over_t`、`R704`（Euler 求和、$1-\gamma$、Stirling、$\vartheta(x)$）；`sinpi`、`R705`（上下和夾住 $\frac2\pi$、Dirichlet 函數）；`R706`（Riemann 條件、跳躍積分子、上下和不唯一）；`stair26`、`F26`、`heav`、`R707`（存在性、定義 7.1 與範數定義的差別，習題 7.3）；`F708`、`F_floor2`、`g734`、`g734_d`、`R708`（均值定理、Bonnet、$F(x)=\int_a^xf\,d\alpha$、第二基本定理）；`gauss_f`、`gauss_g`、`R709`（帶參數的積分、$\int_0^\infty e^{-x^2}dx=\frac{\sqrt\pi}2$、Fubini $\frac{13}3$、習題 7.25）；`thomae`、`thomae_sup`、`thomae_upper`、`farey_len`、`R710`（測度零的覆蓋、Cantor 集、Thomae 的上和、複數值積分 $2\pi i$）；主線 `RS_ROWS`、`RS_COLS`、`RS_BOARD`、`RS_STAGES`（8 對 $(f,\alpha)$ × 4 欄的「積分存在嗎」記分板）；`card_values(code)`。`check()` 讀 `data/riemann_stieltjes_sage.json`（SageMath 10.9：integrate、diff、sum、limit、harmonic_number、euler_gamma、prime_pi、numerical_integral、euler_phi；Sage 沒有 Riemann–Stieltjes 積分函數，有限分割的和用 QQ 精確相加，可微積分子用定理 7.8 化成 integrate）（`python -m combkit.riemann_stieltjes`）。畫圖 `combkit.draw.riemann_stieltjes_draw`（原檔 `codes/utils/ma_rs_draw.py`；import `bounded_variation_draw`、`limits_continuity_draw`）：`StieltjesStrips`（α 尺：上面是 $x$ 的尺、橫軸是 $u=\alpha(x)$；`strips`（取點／上和／下和）、`marks`、`u_pt`、`r_pt`、`area_under`、`area_left`）、`SumMeter`（數值刻度：`mark`、`bar`、`target_line`）、`RSBoard`（`fill_now`、`fill_anim`、`cell_box`、`row_box`、`col_box`、`reason`）、`step_graph`（跳點上左極限、右極限、函數值各自畫，函數值不必等於任何一邊的極限）、`saw_graph`、`rational_dots`、`cover_intervals`、`cantor_bars`。範例 `ex184`。

第 8 章 Infinite Series and Infinite Products（apostol_ma 動畫 A801–A810）同樣由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.infinite_series`（原檔 `codes/utils/ma_series.py`；mpmath）：`partial`、`H`、`Hf`、`cesaro`；`R801`（$(-1)^n(1+\frac1n)$ 的尾端 sup／inf、$n^2\sin^2\frac{n\pi}2$、習題 8.7、$\cos n$ 的紀錄高點、習題 8.13 $\to\sqrt3$、費氏比與 Cassini）；`R802`（伸縮、調和級數的段和 $\ge\frac12$、Grandi、習題 8.17）；`R803`（交錯調和的部分和與誤差、兩兩一組、$s_{2n}=x_n$、正部負部、習題 8.19）；`R804`（幾何、比較、積分判別 $d_n\searrow\gamma$、$C(2)$、$C(\frac12)$ 與習題 8.8、$\sum\frac1{n\log n}$ 的常數 $B$、Kempner $<90$）；`R805`（$\frac{n!}{n^n}$ 的比 $\to\frac1e$、習題 8.5、比值失效根值有效的 $2^{(-1)^n-n}$）；`R806`（Abel 分部求和、$\sum e^{ik}$ 的部分和落在圓上、$\sum\frac{\sin n}n=\frac{\pi-1}2$、(10)–(16) 的數值核對）；`R807`（$\frac{\pi^2}{12}$ 的重排、習題 8.18(c)、Riemann 的貪婪重排、奇偶子級數）；`R808`（$\frac{pq}{p^2+q^2}$、累次和 $-1$ 與 $1$、$2^{-m}3^{-n}$ 的排法、習題 8.28、8.29(c)、8.31）；`R809`（Cauchy 乘積、Mertens、習題 8.32、Dirichlet 乘積 $\zeta(2)^2$、Cesàro）；`R810`（無窮乘積、習題 8.39、8.42、8.43、Euler 乘積、習題 8.46）；函數 `ex1`、`ex813`、`fib`、`altharm_terms`、`d_n`、`kempner_block`、`nfact_ratio`、`odd2`、`abel_identity`、`unit_walk`、`walk_circle`、`alt_sq`、`rearr_pq`、`riemann_greedy`、`f_pq`、`f_iter`、`f_geo`、`arrangement_sums`、`diag_order`、`square_order`、`cauchy`、`d_div`、`prod_partial`；主線 `SE_ROWS`、`SE_COLS`、`SE_BOARD`、`SE_STAGES`（8 個級數 × 項 → 0、部分和有界、收斂、絕對收斂）；`card_values(code)`。`check()` 讀 `data/infinite_series_sage.json`（SageMath 10.9：sum（含無窮和）、product、limit、harmonic_number、zeta、number_of_divisors、fibonacci、primes_first_n、mpmath.jtheta；Sage 自己算出 $\sum\frac{\sin n}n=\frac\pi2-\frac12$）（`python -m combkit.infinite_series`）。畫圖 `combkit.draw.infinite_series_draw`（原檔 `codes/utils/ma_series_draw.py`；import `limits_continuity_draw`、`real_complex_draw`）：`SumWalk`（部分和軌跡：`dots`、`hops`、`stems`、`level`、`band`、`envelope`、`n_mark`；y 範圍要含 0）、`SeriesBoard`（`fill_now`、`fill_anim`、`cell_box`、`row_box`、`col_box`、`reason`）、`DoubleGrid`（`fill`、`values`、`path`、`highlight`、`diagonal`、`square`、`shell`、`hyperbola`）、`unit_walk`、`walk_circle`、`staircase`、`pos_neg_line`。範例 `ex185`。

第 9 章 Sequences of Functions（apostol_ma 動畫 A901–A910）同樣由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.function_sequences`（原檔 `codes/utils/ma_funcseq.py`；mpmath、scipy）：`quad`、`sup_gap`；`R901`（三個反例：$\frac{x^{2n}}{1+x^{2n}}$、$\int n^2x(1-x)^n=\frac{n^2}{(n+1)(n+2)}$、$f_n'(0)=\sqrt n$）；`R902`（sup 距離：$x^n$、習題 9.5、9.6）；`R903`（$M$ 判別法、Schoenberg 的 $\phi$、$(\frac58,\frac38)$ 的 $c=\frac{512}{729}$）；`R904`（$\int x^n$、習題 9.10 的 $c$ 表、習題 9.18）；`R905`（習題 9.14、9.15、$\sum\frac{e^{inx}}n$ 的界、Gibbs 的 $\mathrm{Si}(\pi)$）；`R906`（打字機 $I_n$、尖峰、習題 9.26、9.28）；`R907`（$\sum\frac{z^n}n$ 在 $i$ 的和、$(2+(-1)^n)^n$ 的半徑 $\frac13$）；`R908`（$\frac1{1-z}$ 在 $\frac12$ 重新展開、Bernoulli 數、費氏生成函數）；`R909`（$e$ 的 Taylor 餘項、$e^{-1/x^2}$、Bernstein 界、二項係數與 $x=1$ 的部分和）；`R910`（Abel：$\log2$、Grandi、Tauber 的例子、習題 9.36）；函數 `ex1`、`ex2`、`ex3`、`phi`、`f12`、`curve_points`、`c_of`、`e910`、`e914`、`e914_d`、`sawtooth_partial`、`typewriter`、`osc_coef`、`bernoulli_list`、`exp_remainder`、`binom`；主線 `FS_ROWS`、`FS_COLS`、`FS_BOARD`、`FS_STAGES`（7 個例子 × 逐點、均勻、均方、極限連續、積分可交換、導數可交換）；`card_values(code)`。`check()` 讀 `data/function_sequences_sage.json`（SageMath 10.9：integrate、limit、solve、find_local_maximum、sin_integral、bernoulli、binomial、numerical_integral；Schoenberg 的 $\phi$ 在 Sage 裡用 QQ 另寫一次）（`python -m combkit.function_sequences`）。畫圖 `combkit.draw.function_sequences_draw`（原檔 `codes/utils/ma_funcseq_draw.py`；import `limits_continuity_draw`、`real_complex_draw`）：`Tube`（ε 管子：`graph`、`band`、`sup_gap`；y 範圍要含 0）、`SwapBoard`（`fill_now`、`fill_anim`、`cell_box`、`row_box`、`col_box`、`reason`）、`DiskView`（收斂圓盤：`boundary_marks`、`partial_path`）、`schoenberg`（取樣點自動加密，N ≤ 4）、`typewriter_mark`、`spike_bar`。範例 `ex186`。

第 10 章 The Lebesgue Integral（apostol_ma 動畫 A1001–A1010）同樣由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.lebesgue_integral`（原檔 `codes/utils/ma_lebesgue.py`；mpmath、scipy）：`quad`、`step_lower`（下方階梯）；`R1001`（$x^2$、$1/\sqrt x$ 的階梯積分、定理 10.2）；`R1002`（$\sin$ 的 $f^\pm$、Dirichlet）；`R1003`（$x^s$ 的截斷、Levi 級數 $\frac{\pi^2}6$）；`R1004`（$(1-x/n)^n$ 的控制收斂）；`R1005`（$\frac1{1+x^2}$、$(-1)^n/n$ 階梯、$\frac{\sin x}x$）；`R1006`（$\Gamma$ 的值、$\zeta(s)\Gamma(s)$）；`R1007`（$\int_0^\infty e^{-xy}\frac{\sin x}x=\frac\pi2-\arctan y$）；`R1008`（$\Gamma'(1)=-\gamma$、$\mathrm{Si}(n)\to\frac\pi2$）；`R1009`（交換次序的 $\log2$、可數可加、Cantor 與胖 Cantor）；`R1010`（$L$ 與 $L^2$ 的反例、Cauchy–Schwarz、鋸齒波的 $L^2$ Cauchy 數列）；函數 `trunc_int`、`dct_seq`、`altstep`、`altstep_int`、`si`、`abs_sinc_int`、`F_sinc`、`saw_partial`；主線 `LB_ROWS`、`LB_COLS`、`LB_BOARD`、`LB_STAGES`（8 個函數 × 瑕積分 $\int f$、瑕積分 $\int\lvert f\rvert$、Lebesgue、$L^2$）；`card_values(code)`。`check()` 讀 `data/lebesgue_integral_sage.json`（SageMath 10.9：integrate（含無窮區間與參數）、sum、gamma、psi、numerical_integral）（`python -m combkit.lebesgue_integral`）。畫圖 `combkit.draw.lebesgue_integral_draw`（原檔 `codes/utils/ma_lebesgue_draw.py`；import `limits_continuity_draw`、`real_complex_draw`）：`StepLadder`（階梯梯子：`curve`、`steps`）、`IntBoard`（`fill_now`、`fill_anim`、`cell_box`、`row_box`、`col_box`、`reason`）、`DomPlot`（控制帶：`band`、`graph`）、`pos_neg`、`cantor_line`、`cover_bars`。範例 `ex187`。

第 11 章 Fourier Series and Fourier Integrals（apostol_ma 動畫 A1101–A1110）同樣由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.fourier_series`（原檔 `codes/utils/ma_fourier.py`；numpy、mpmath、scipy）：`quad`、`si`、`saw`、`square`、`saw_b`、`square_b`、`partial`、`fejer`、`dirichlet_kernel`、`fejer_kernel`、`gibbs_max`、`weier_g`、`cos_coeffs`、`tri`、`theta`；`R1101`（鋸齒波係數、$\lVert f-s_n\rVert^2$）；`R1102`（Parseval 與 $\zeta(2)$、$\sum_{\text{奇}}\frac1{n^2}$）；`R1103`（Riemann–Lebesgue）；`R1104`（$D_n$、$\int_0^\pi D_n=\frac\pi2$）；`R1105`（方波在 $\frac\pi2$、跳躍點、Gibbs）；`R1106`（Fejér 核、$\max\sigma_n<1$、逐項積分）；`R1107`（$\lvert x\rvert$ 的 Weierstrass 逼近、複數形式）；`R1108`（Fourier 積分重建）；`R1109`（摺積、Beta）；`R1110`（theta 變換式、$\coth$）；主線 `FO_ROWS`、`FO_COLS`、`FO_BOARD`、`FO_STAGES`（5 個情境 × Jordan、Dini、$s_n$ 收斂、$\sigma_n$ 收斂）；`card_values(code)`。`check()` 讀 `data/fourier_series_sage.json`（SageMath 10.9：integrate、sum、sin_integral、coth、gamma、mpmath.jtheta）（`python -m combkit.fourier_series`）。畫圖 `combkit.draw.fourier_series_draw`（原檔 `codes/utils/ma_fourier_draw.py`；import `limits_continuity_draw`、`real_complex_draw`）：`SynthPlot`（合成圖：`graph`、`partial`、`fejer`；自動標 $\pm\pi$）、`Spectrum`（頻譜條）、`KernelPlot`（`dirichlet`、`fejer`、`area`）、`FOBoard`、`TransformPair`（`lgraph`、`rgraph`）。範例 `ex188`。

第 12 章 Multivariable Differential Calculus（apostol_ma 動畫 A1201–A1208）同樣由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.multivariable_calculus`（原檔 `codes/utils/ma_multivar.py`；numpy、scipy）：`grad`、`jac`、`dirq`、`matmul`、`matvec`、範例函數 `f_axes`、`f_parab`、`f_wiggle`、`f_mixed`、`f_norm2`、`f_xe`、`f_sq`、`si`；`R1201`（$\lVert\mathbf x\rVert^2$ 的方向導數）；`R1202`（軸上 $x+y$、$\frac{xy^2}{x^2+y^4}$）；`R1203`（$xe^y$ 的梯度、誤差 $E(\mathbf v)$）；`R1204`（矩陣乘積、$z^2$ 的 Jacobian、Cauchy–Riemann）；`R1205`（極座標連鎖律）；`R1206`（積分號下微分、圓上的均值定理）；`R1207`（伸縮和、混合偏導、$\frac{h^2-k^2}{h^2+k^2}$）；`R1208`（$e^x\cos y$ 的 Taylor）；主線 `MV_ROWS`、`MV_COLS`、`MV_BOARD`、`MV_STAGES`（5 個函數 × 偏導都存在、方向導數都存在、連續、可微、偏導連續、$D_{1,2}f=D_{2,1}f$）；`card_values(code)`。`check()` 讀 `data/multivariable_calculus_sage.json`（SageMath 10.9：diff、limit、jacobian、matrix、sin_integral、find_root、taylor）（`python -m combkit.multivariable_calculus`）。畫圖 `combkit.draw.multivariable_calculus_draw`（原檔 `codes/utils/ma_multivar_draw.py`；import `limits_continuity_draw`、`real_complex_draw`；等高線用 contourpy）：`FieldPlane`（`heat` 色塊圖、`contours` 等高線、`arrow`、`ray`、`param`、`dot`）、`SliceGraph`（切片圖）、`WarpPair`（網格變形）、`MatBox`（矩陣，亮出列、行）、`MVBoard`、`stair_path`、`delta_rect`。範例 `ex189`。

第 13 章 Implicit Functions and Extremum Problems（apostol_ma 動畫 A1301–A1307）同樣由 `tools/sync_from_apostol_ma.py` 同步。數學 `combkit.implicit_extremum`（原檔 `codes/utils/ma_implicit.py`；numpy）：`det2`、`det3`、`cramer`、`jac`、`jdet`、`newton`、`hess`、`classify`、`minors`、`poly_area`、範例函數 `f_sq`、`f_exp`、`f_fold`、`f_polar`、`g_polar`、`F_circle`、`F_quint`、`g_quint`、`f_book`、`f_cubic`、`e8a`–`e8d`、`q_ell`；`R1301`（Cramer、$J=\lvert f'\rvert^2$、面積倍率）；`R1302`（Thm 13.2 的 $m$、$e^z$、摺疊）；`R1303`（極座標的反函數）；`R1304`（圓、$y^5+y=x$、兩方程一參數）；`R1305`（Thm 13.8 的四例、$(y-x^2)(y-2x^2)$）；`R1306`（$x^3-3x+y^3-3y$ 的駐點分類、習題 13.8、$\Delta_k$）；`R1307`（橢圓半軸、習題 13.9、三維半軸）；`card_values(code)`。`check()` 讀 `data/implicit_extremum_sage.json`（SageMath 10.9：solve、jacobian、det、find_root、factor、hessian、eigenvalues、charpoly）（`python -m combkit.implicit_extremum`）。畫圖 `combkit.draw.implicit_extremum_draw`（原檔 `codes/utils/ma_implicit_draw.py`；import `multivariable_calculus_draw`、`limits_continuity_draw`、`real_complex_draw`）：`rect_lines`、`map_lines`、`circle_pts`、`ball_image`（Thm 13.2 的圖）、`InfoTable`、`kind_mark`、`block_lines`、`lagrange_pic`、`quad_levels`、`graph_panel`。範例 `ex191`。

### 4.2z73 `combkit.draw.etu_art`、`combkit.draw.plakat`（ManimGL 的 art_kit 環境）

etudiant 五個子計畫的藝術桌布（`art\kacart`、`delayart`、`hatcherart`、`landauart`、`rpsart`，各 16 張 4K，2026-11-16）共用的基底。
`EtuPlate`（沿用 `OrbitPlate`：純色底、`paths`、`field`）把底部標題換成使用者給的 BD Plakatbau 字型（`plakat.py`：註冊字型、修正這款字型在 ManimGL 的離群控制點、
`code_badge`、`credit_line`；字型只有英數字與空白，`title` 不可有標點；字型檔不隨 combkit 散布，找不到時退回正黑體），右下照舊是 `sub_tex`；
另有 `tex`、`fit`、`plakat_text`。右下角公式和標題同高置中；太高時（分式、上下限）縮到 `SUB_TOP − SUB_BOTTOM` 並往上移，底部不低於 `SUB_BOTTOM`（1.172.1 起）。五個系列都直接接在 `etu_art` 之上（鏈在 orbit_art 之後分成五支）。`plakat.py` 的正本在 `etudiant\shared\plakat.py`（這份只改了字型的絕對路徑）。

### 4.2z74 `combkit.kac_forms` 與 `combkit.draw.kac_art`（kacart，子計畫 kac_telegraph）

醉漢與電報的 16 張：光錐裡的固執漫步、(1−p)^{n−1}、前向機率天際線、格點到連續的一階收斂、F 與 G 的時空場、後向 F± 與前向 ρ±、琴弦到墨水、cos 遇上 cosh、Poisson 時鐘、
Kac 公式蒙地卡羅、×67 的代價、點源的 Goldstein 尾流、尖峰與熱核、均方位移的兩條漸近線、Laplace 部分和的蛛網、二維解變負。數學建在 `combkit.kac` 之上；`check()` 讀
`sage_check/kac_forms_sage.json`（SageMath 對照）。調色盤 KAC_BRASS、KAC_CABLE（深）、KAC_TAPE、KAC_FOG（淺）。範例 `ex162`。

### 4.2z75 `combkit.delay_forms` 與 `combkit.draw.delay_art`（delayart，子計畫 dde_delay）

時滯方程的 16 張：同一個 x(0) 的多種未來、狀態是一段窗、步進法的多項式帶、遲滯型與中立型的光滑化、四種時滯、一串水槽（Erlang→時滯 SI）、Lambert W 的分支、根只往右穿、
Hutchinson 極限環與週期／τ、繁榮與崩潰的時鐘、SIR 的時滯放哪裡、暫時免疫的場（τ_c = 4.6157）、存活因子（τ* = 16.09）、ε–δ、中立型的根梯、Freedman–Kuang 圖。
數學建在 `combkit.dde_core`（2026-11-16 起 dde_rk4 在歷史不連續時也是四階）之上；`check()` 讀 `sage_check/delay_forms_sage.json` 與子計畫的 `dde_sage.json`；快取在 `combkit/cache/`。
調色盤 DLY_SLATE、DLY_INDIGO（深）、DLY_PAPER、DLY_FROST（淺）。範例 `ex162`。

### 4.2z76 `combkit.hatcher_forms` 與 `combkit.draw.hatcher_art`（hatcherart，子計畫 hatcher_ch01）

研究生 Hatcher 第 0–1 章演示的 16 張：粗 O 到細 O、梳子空間（7807 齒；6／98／1561 段）、多邊形邊字與 H₁、球面的胞腔（v − e + f = 2）、Hopf 纖維、項鍊、提升到螺旋、
代數基本定理的繞數、Borsuk–Ulam 的天氣、模群的樹（442）、紐結與連環（36／18／138 ≠ 216）、夏威夷耳環、樹與覆蓋（秩 8）、三次式的單值群、M₁₁ → M₃、BS(1,2) 的 Bass–Serre 樹。
數學建在 `combkit.hcore` 之上；`check()` 讀 `sage_check/hatcher_forms_sage.json`。調色盤 HAT_SLATE、HAT_INDIGO（深）、HAT_VELLUM、HAT_FROST（淺）。範例 `ex162`。

### 4.2z77 `combkit.landau_forms` 與 `combkit.draw.landau_art`（landauart，子計畫 landau_qhe）

磁場裡的量子的 16 張：等時的迴旋軌道、機械與正則動量、E×B 擺線、Hermite 疊層、長條疊成圓斑、Hofstadter 蝴蝶（α = j/499，間隙依 Hall 電導上色；和 Sage 的 Harper 特徵值對照）、
最低能階的圓環、最低能階的零點（晶格與葵花）、GaAs 扇形與鋸齒、霍爾平台（示意模型）、通量管與繞數、AB 環能譜與條紋、磁單極的兩塊補丁、單極圓錐、Bloch 球的進動、氫的 Zeeman 扇形。
數學建在 `combkit.landau` 之上；`check()` 讀 `sage_check/landau_forms_sage.json`；蝴蝶快取在 `combkit/cache/`（第一次約 20 秒）。調色盤 LAN_AURORA、LAN_FLUX（深）、LAN_VELLUM、LAN_FROST（淺）。範例 `ex162`。

### 4.2z78 `combkit.rps_forms` 與 `combkit.draw.rps_art`（rpsart，子計畫 rps_delay）

猜拳與環境的 16 張：靜態猜拳的閉軌、會動的裁判（論文 Fig. 1、2）、看不見的圍欄（3.507）、沒有 μ 的圍欄（n = 4，−786.4）、把三角形攤平、Liouville 細絲、一再回來、多樣性下限、
兩個頻率（152 → 4.8）、各物種自己的裁判、慢一拍（V0–V5）、小延遲棘輪、特徵根雲（τ_c = 5.64）、右半平面的根數、兩種命運、√t 棘輪。數學建在 `combkit.rps` 之上（長模擬讀 `data/rps_*.npz`）；
`check()` 讀 `sage_check/rps_forms_sage.json`（約 45 秒）。調色盤 RPS_TERRA、RPS_DUSK（深）、RPS_PAPER、RPS_LINEN（淺）。範例 `ex162`。

### 4.2z70 `combkit.landau`（Python＋numpy／scipy／sympy）與 `combkit.draw.landau_draw`（ManimGL）

來自 etudiant 專案的子計畫 landau_qhe（研究生的 Tong《Solid State Physics》第 1 章導讀 → 動畫 L01–L08），由 `tools/sync_from_etudiant.py` 同步。數學（ħ = m = q = 1，SI 常數另列）：迴旋軌道 `cyclotron`、正則動量、格點規範與波包、Landau 規範能階 `landau_psi`／`potential_k`（有限差分對角化）、長條疊加、環面格點簡併（NΦ = 2..14）、對稱規範 LLL 圓環與全純函數、GaAs 扇形與費米能鋸齒、示意的 QHE 平台模型、AB 環能譜與雙狹縫、Dirac 量子化與單極補丁、Saha 圓錐、自旋進動、g 因子 QED 級數、氫 n = 2 Zeeman；`check()` 已和 SageMath 對照（`data/landau_sage.json`；約 30 秒；`packet.npz`、`torus.npz` 快取不隨 combkit 附帶，會自動重算）。畫圖：調色盤「極光迴旋」（CLASSIC 金、PSI 綠松、AFIELD 紫、SYMG 冰藍、BFLUX 玫瑰、LEVEL 霜白、FERMI 橘；背景 #0B1220）、`plane_axes`、`curve`、`arrow_field`、`level_ladder`、`heat_image`、`phase_image`、`bloch_sphere`、`cone`。範例 `ex159`。

### 4.2z71 `combkit.rps`（Python＋numpy／scipy／sympy）與 `combkit.draw.rps_draw`（ManimGL）

來自 etudiant 專案的子計畫 rps_delay（研究生的 arXiv:1710.11249 報告：猜拳＋環境回饋，再加上延遲 → 動畫 G01–G08），由 `tools/sync_from_etudiant.py` 同步。數學：收益矩陣 `payoff`／`payoff_w`、式 (1) `rhs_xw`、守恆量 `D`／`H`、自然座標 Π 與 ∇·g = 0、高精度解 `solve`、延遲版本 V1–V5 `simulate`（Hermite-RK4 與逐段法）、命題一的 H′ 公式、小延遲棘輪律、特徵方程 Λ² − pΛ + μe^{−Λτ/n} = 0 的根與穿越計數、`tau_c`、兩種命運；長時間模擬讀 `data/rps_*.npz`（約 0.9 MB，`python -m combkit.rps --build` 可重做）；`check()` 已和 SageMath 對照（`sage_check/rps_sage.json`；約 20 秒）。畫圖：調色盤「赤陶裁判」（S1–S5 物種、ENV 薰衣草＝環境、HCON 象牙＝守恆量；背景 #1B1A17）、`simplex`、`simplex_path`、`payoff_grid`、`wall_plot`、`root_axes`、`history_tape`（`log_axes`／`line_axes` 在範圍不含 0 時軸線位置不對，見 rps_delay 的 G06 `plot_axes`）。範例 `ex160`。

### 4.2z72 `combkit.hcore`（Python＋numpy／sympy）與 `combkit.draw.hcore_draw`（ManimGL）

來自 etudiant 專案的子計畫 hatcher_ch01（研究生的 58 個 Hatcher 第 0–1 章 matplotlib 演示 → 動畫 H01–H08），由 `tools/sync_from_etudiant.py` 同步。數學：梳子空間的段數、多邊形曲面 `polygon_surface`（聯集–查找／BFS）、χ、Smith 標準形與阿貝爾化、Delaunay 的 v − e + f、Hopf 映射與環扣數、FTA 繞數、Borsuk–Ulam、PSL₂(ℤ) 與 Farey、Hom 計數與 Frobenius 公式、Wirtinger 表現、F₂ 的子群計數 `subgroup_count`（可遞置換對／M. Hall 遞迴：1, 3, 13, 71）、Schreier 秩、單值群；`check()` 已和 SageMath 對照（`sage_check/hcore_sage.json`；約 5 秒）。畫圖：調色盤「黑板與粉筆」（a 珊瑚、b 天藍、移動琥珀、覆蓋薰衣草、不動薄荷；背景 #12201B）、`polygon_word`、`square_word`、`cover_graph`、`curve3d`／`project`、`torus_wire`、`tree_mob`。範例 `ex161`。

### 4.2z39 `combkit.kac`（Python＋numpy／scipy／sympy）與 `combkit.draw.kac_draw`（ManimGL）

來自 etudiant 專案的子計畫 kac_telegraph（研究生整理的 Kac 1974〈A stochastic model related to the telegrapher's equation〉→ 動畫 K01–K08），由 `tools/sync_from_kac_telegraph.py` 同步。數學：離散遞迴（後向 `recursion`＝前向 `forward_probs`）、電報乘數 `telegraph_multiplier`、點源解 `green`＋原子 `atom_weight`、Kac 公式蒙地卡羅 `kac_mc`、隨機化時間 `randomized_time`、動差 `mu_n_exact`（sympy 部分分式反 Laplace）、Laplace (45) `laplace_g`、二維 `tele2d_radial`（會變負）；`check()` 已和 SageMath 對照（`data/kac_sage.json`）。畫圖：調色盤「電報黃銅」（RIGHT 琥珀、LEFT 青綠、TELE 象牙、HEAT 淡紫、WAVE 霧藍、CONE 珊瑚；背景 #14181F）、`cone_axes`、`cone_lines`、`curve`、`particle`。範例 `ex158`。

### 4.2z38 `combkit.mod_forms`（Python＋numpy）與 `combkit.draw.mod_art`（ManimGL）

modart 的 12 張平面作品：模形式的色相圖。`sigma`、`eisenstein`、`delta`、`j_coeffs`、`partitions`、`reduce`（化約到基本區域，並追蹤 λ 的 Möbius 作用）、`evaluate`（E_k、Δ、j、λ）、`invariant`、`weight`、`to_disk`、`to_half`、`domain_rgb`、`cm_points`；`check()` 讀 `data/mod_forms_sage.json`（SageMath 對照）（`python -m combkit.mod_forms`，約 1 秒）。
`mod_art` 的 `disk_build`、`half_build`、`ModPlate`，調色盤 LAPIS、OPAL、CINNABAR、IRIS（也帶進 `tiling_art` 以前的調色盤與畫法）。範例 `ex117`；完整作品在 `manim\projects\art\modart`。

### 4.2z39 `combkit.ell_forms`（Python＋numpy）與 `combkit.draw.ell_art`（ManimGL）

ellipart 的 12 張平面作品：有限域上的橢圓曲線。`legendre_table`、`count`、`count_all`、`points`、`add`、`mul`、`order`、`structure`、`generator`、`cyclic_walk`、`ap_list`、`hurwitz`、`trace_hist`、`multiples_Q`、`real_curve`、`supersingular_graph`、`supersingular_count`；`check()` 讀 `data/ell_forms_sage.json`（SageMath 對照）（`python -m combkit.ell_forms`，約 3 秒）。
`ell_art` 的 `ramp_rgb`、`ramp_hex`、`bezier`、`spring_layout`、`EllPlate`，調色盤 GARNET、CELADON、MALACHITE、SAFFRON（也帶進 `mod_art` 以前的調色盤與畫法）。範例 `ex118`；完整作品在 `manim\projects\art\ellipart`。

### 4.2z40 `combkit.prime_forms`（Python＋numpy）與 `combkit.draw.prime_art`（ManimGL）

primeart 的 12 張平面作品：素數的星空。`sieve`、`primes`、`prime_pi`、`li`、`gaussian_primes`、`eisenstein_primes`、`ulam`、`race`、`goldbach`、`singular_series`、`gaps`、`record_gaps`、`last_digits`、`zeta_zeros`、`psi`、`psi_explicit`、`unfolded_spacings`；`check()` 讀 `data/prime_forms_sage.json`（SageMath 對照）與 `data/prime_zeta_zeros.json`（ζ 零點的快取）（`python -m combkit.prime_forms`，約 3 秒，篩法要約 150 MB）。
`prime_art` 的 `hexagon`、`pil_area`、`PrimePlate`，調色盤 COMET、ZENITH、MAGNOLIA、CHAMOIS（也帶進 `ell_art` 以前的調色盤與畫法）。範例 `ex119`；完整作品在 `manim\projects\art\primeart`。

### 4.2z41 `combkit.root_forms`（Python＋numpy）與 `combkit.draw.root_art`（ManimGL）

rootart 的 12 張平面作品：根系與 Weyl 群。`simple_roots`、`roots`、`positive`、`heights`、`cartan`、`cartan_inverse`、`coxeter_plane`、`exponents`、`height_exponents`、`weyl_order`、`weyl_group`、`bruhat_covers`、`sphere_length`、`alcove_length`、`alcove_counts`、`bott_counts`、`fundamental_weights`、`freudenthal`、`weyl_dimension`、`plane2`、`tableaux`、`f_op`、`crystal_edges`；`check()` 讀 `data/root_forms_sage.json`（SageMath 對照）（`python -m combkit.root_forms`，約 1 秒）。
`root_art` 的 `hasse_layout`、`RootPlate`，調色盤 SAPPHIRE、ONYX、TOPAZ、PEARL（也帶進 `prime_art` 以前的調色盤與畫法）。範例 `ex120`；完整作品在 `manim\projects\art\rootart`。

### 4.2z42 `combkit.gasket_forms`（Python＋numpy）與 `combkit.draw.gasket_art`（ManimGL）

gasketart 的 12 張平面作品：Apollonius 墊片與 Ford 圓。`root_config`、`gasket`、`curvatures`、`tree`、`descartes`、`root_quadruples`、`reduced_forms_pm`、`pappus`、`arbelos_gasket`、`sphere_caps`、`invert`、`ford`、`farey_parents`、`cf`、`convergents`、`pi_fraction`；`check()` 讀 `data/gasket_forms_sage.json`（SageMath 對照）（`python -m combkit.gasket_forms`，約 1 秒）。
`gasket_art` 的 `pil_circles`、`GasketPlate`，調色盤 LAGOON、HARBOR、DAWN、SHELL（也帶進 `root_art` 以前的調色盤與畫法）。範例 `ex122`；完整作品在 `manim\projects\art\gasketart`。

### 4.2z43 `combkit.group_forms`（Python＋numpy）與 `combkit.draw.group_art`（ManimGL）

groupart 的 12 張平面作品：小群的肖像。`Group`、`cyclic`、`metacyclic`、`dihedral`、`dicyclic`、`semidirect`、`direct`、`from_perms`、`from_matrices`、`catalog`、`orders`、`classes`、`center`、`generated`、`subgroups`、`is_normal`、`subgroup_classes`、`maximal_cyclic`、`square_map`、`coset_order`、`character_table`、`regular_gens`、`write_gap_input`；`check()` 讀 `data/group_forms_sage.json`（Sage 裡的 GAP：IdGroup、共軛類、子群、特徵標表、NumberSmallGroups）（`python -m combkit.group_forms`，約 1 秒）。
`group_art` 的 `stress_layout`、`best_projection`、`cycle_layout`、`table_colors`、`radial_tree`、`cyclo_label`、`GroupPlate`，調色盤 CARMINE、SPRUCE、FLAX、CREAM（也帶進 `gasket_art` 以前的調色盤與畫法）。範例 `ex123`；完整作品在 `manim\projects\art\groupart`。

### 4.2z44 `combkit.design_forms`（Python＋numpy）與 `combkit.draw.design_art`（ManimGL）

designart 的 12 張平面作品：有限幾何與組合設計。`GF`、`field`、`singer`、`plane_blocks`、`is_difference_set`、`mols`、`mols_product`、`graeco`、`is_latin`、`orthogonal`、`pg32_lines`、`sts`、`is_sts`、`kirkman`、`hadamard`、`is_hadamard`、`walsh`、`golay_octads`、`doily`、`gq_ok`、`paley_graph`、`write_sage_input`；`check()` 讀 `data/design_forms_sage.json`（Sage 的設計函數檢驗本模組的構造，json 記了輸入的 SHA-256）（`python -m combkit.design_forms`，約 1 秒）。
`design_art` 的 `circle_points`、`arc3`、`DesignPlate`，調色盤 PRIMER、BLUEPRINT、SORBET、NAVY（也帶進 `group_art` 以前的調色盤與畫法）。範例 `ex124`；完整作品在 `manim\projects\art\designart`。

### 4.2z45 `combkit.ising_forms`（Python＋numpy、scipy、mpmath）與 `combkit.draw.ising_art`（ManimGL）

isingart 的 12 張平面作品：二維 Ising 模型。`sw_step`、`sw_run`、`cached_sw`、`quench`、`dos`、`dos_list`、`logZ_from_dos`、`kaufman_logZ`、`onsager_f`、`onsager_u`、`onsager_c`、`onsager_m`、`exact_c`、`fisher_zeros`、`lee_yang_zeros`、`mccoy_wu`、`diag_corr`、`binder`；`check()` 讀 `data/ising_forms_sage.json`（SageMath 對照）（`python -m combkit.ising_forms`，約 15 秒；8 × 8 的態密度約 6 秒）。`cached_sw` 與 `binder` 的快取在 `combkit/cache/`。
`ising_art` 的 `spin_rgb`、`cluster_rgb`、`dual_walls`、`IsingPlate`，調色盤 MAGNET、FROST、KILN、SLEET（也帶進 `design_art` 以前的調色盤與畫法）。範例 `ex125`；完整作品在 `manim\projects\art\isingart`。

### 4.2z46 `combkit.quasi_forms`（Python＋numpy）與 `combkit.draw.quasi_art`（ManimGL）

quasiart 的 12 張平面作品：準晶與非週期鋪磚。`directions`、`multigrid`、`penrose`、`ammann`、`tile_kind`、`vertices`、`vertex_types`、`perp`、`diffraction`、`robinson`、`substitution`、`rudin_shapiro`、`word`、`floor_k_alpha`、`fibonacci_cp`、`complexity`、`waves`、`fib`；`check()` 讀 `data/quasi_forms_sage.json`（SageMath 對照）（`python -m combkit.quasi_forms`，約 1 秒）。
`quasi_art` 的 `band_rgb_cyclic`、`QuasiPlate`，調色盤 GILT、PEACOCK、ALABASTER、TERRAZZO（也帶進 `ising_art` 以前的調色盤與畫法）。範例 `ex126`；完整作品在 `manim\projects\art\quasiart`。

### 4.2z47 `combkit.poly_forms`（Python＋numpy、scipy）與 `combkit.draw.poly_art`（ManimGL）

polyart 的 12 張平面作品：多面體的影子。`hull`、`face_levels`、`f_vector`、`min_edges`、`simplex`、`cube`、`cross`、`cell24`、`cell600`、`cell120`、`duoprism`、`coxeter_plane`、`petrie`、`family_petrie`、`family_f`、`schlegel`、`schlegel_limit`、`qmul`、`hopf_decagons`、`hopf_map`、`stereo`、`mirrors`、`wythoff`、`snub`、`solid`、`vertex_config`、`uniform`、`unfold_search`、`place_tree`、`nets`、`generators`、`zonohedron`、`steinitz_points`、`slice4`、`slices`；`check()` 讀 `data/poly_forms_sage.json`（SageMath 對照；扭稜十二面體另見 `data/poly_snub_sage.json`），展開圖的樹在 `data/poly_nets.json`（`python -m combkit.poly_forms`，約 2 秒）。
`poly_art` 的 `rot3`、`shrink`、`shaded_faces`、`PolyPlate`（`solids` 畫多個有分階明暗的凸多面體、`wires` 依深度畫線段與點、`tubes` 畫有遮擋縫的管子），調色盤 VERDIGRIS、SEPIA、CERAMIC、GOUACHE（也帶進 `quasi_art` 以前的調色盤與畫法）。範例 `ex127`；完整作品在 `manim\projects\art\polyart`。

### 4.2z48 `combkit.graph_forms`（Python＋numpy、networkx）與 `combkit.draw.graph_art`（ManimGL）

graphart 的 12 張平面作品：名圖譜。`graph`、`adjacency`、`neighbors`、`complement`、`circulant`、`lcf`、`gp`、`kneser`、`petersen`、`coxeter`、`tietze`、`hoffman_singleton`、`clebsch`、`shrikhande`、`rook`、`paley`、`schlafli`、`flower_snark`、`golay`、`octads`、`s3622`、`higman_sims`、`gf16_ramsey`、`named`、`distances`、`girth`、`diameter`、`spectrum`、`srg_params`、`local_graph`、`aut_order`、`aut_orbits`、`chromatic_poly`、`atlas7`、`chromatic_roots7`、`clique_number`、`independence_number`、`colorable`、`chromatic_number`、`lovasz_coloring`、`edge_color_search`、`edge_coloring`、`layout_*`；`check()` 讀 `data/graph_forms_sage.json`（SageMath 對照）與 `data/graph_named.json`（取自 Sage 圖庫的 8 個圖）（`python -m combkit.graph_forms`，約 3 秒；`--full` 另算 Tutte 12 籠的 |Aut|，約 75 秒）。
`graph_art` 的 `normalize`、`arc_points`、`GraphPlate`（`graph` 把邊與頂點一次畫進點陣圖），調色盤 INKWELL、CHARCOAL、MARZIPAN、WHEAT（也帶進 `poly_art` 以前的調色盤與畫法）。範例 `ex128`；完整作品在 `manim\projects\art\graphart`。

### 4.2z49 `combkit.class_forms`（Python＋numpy）與 `combkit.draw.class_art`（ManimGL）

classart 的 12 張平面作品：類數與二次型。`class_numbers`、`squarefree`、`fundamental`、`omega`、`primes`、`reduce_form`、`compose`、`inverse`、`reduced_forms`、`class_group`、`invariants`、`cayley_layout`、`small_class_lists`、`idoneal`、`topograph`、`river_edges`、`cf_period`、`periods`、`r3`、`hurwitz12`、`heegner_orbit`、`duke_points`、`duke_cells`、`kronecker`、`prime_classes`、`cohen_lenstra`、`divisibility_curve`、`euler_rows`、`lucky_run`；`check()` 讀 `data/class_forms_sage.json`（SageMath／PARI 對照，含 D ≤ 10⁶ 全部 303 968 個類數）（`python -m combkit.class_forms`，約 30 秒）。
`class_art` 的 `dots_png`、`splat_png`（numpy 蓋小圓盤，幾百萬點也快）、`density_rgb`、`disk_lines`（圓盤上模群基本區域的邊）、`ClassPlate`，調色盤 AMBER、COBALT、PARCHMENT、MULBERRY（也帶進 `graph_art` 以前的調色盤與畫法）。範例 `ex129`；完整作品在 `manim\projects\art\classart`。

### 4.2z50 `combkit.little_forms`（Python＋numpy、mpmath）與 `combkit.draw.little_art`（ManimGL）

littleart 的 12 張平面作品：根之美。`poly_roots`、`coef_batches`、`hist_add`、`root_hist`、`dragon`、`bohemian`、`ginibre`、`eks_real`、`hermite_functions`、`gue_density`、`semicircle`、`mp_density`、`narayana_moment`、`wishart`、`random_poly_roots`、`real_root_count`、`kac_expected_real`、`surmise`、`spacings`、`szego_roots`、`szego_curve`、`erfc_zeros`、`has_rational_root`、`is_irreducible_numeric`、`algebraic_numbers`、`match_mult`；`check()` 讀 `data/little_forms_sage.json`（SageMath 對照）（`python -m combkit.little_forms`，約 50 秒）。
`little_art` 的 `count_png`（計數格直方圖等化上色）、`ridge`（山脊線）、`LittlePlate`，調色盤 NEBULA、SABLE、BONE、POLLEN（也帶進 `class_art` 以前的調色盤與畫法）。範例 `ex130`；完整作品在 `manim\projects\art\littleart`。

### 4.2z51 `combkit.kin_bump`（Python＋numpy、scipy）與 `combkit.draw.kin_draw`（ManimGL）

Tong《Kinetic Theory》第 1 章 Things Bumping Into Other Things（`manim\projects\tong_kinetic\codes\utils\` 是正本，用 `tools/sync_from_tong_kinetic.py` 複製過來）。`maxwell`、`mean_speed`、`rms_speed`、`rel_speed_rms`、`mean_rel_speed`、`mean_free_path(n, d, dim, moving)`、`relaxation_time`、`survival`、`tau_at_T`、`walk_exact`／`walk_gauss`（(1.4)）、`diffusion_kernel`、`rms_displacement`、`eta_kinetic`／`eta_angle_quad`、`kappa_kinetic`、`diffusion_estimates`、`summary()`（室溫氮氣的全部數字）、`HardDisks`（二維等質量硬球、週期邊界、事件驅動；自由路徑／自由時間、事件快照 `positions_at`、染色球折線 `tagged_segments`、MSD 與速度自相關）、`disk_sim`／`disk_stats`／`disk_theory`（Enskog 的 χ 與 Chapman–Enskog 的 D）；`check()` 讀 `sage_check/kin_bump_sage.json`（SageMath 對照）（`python -m combkit.kin_bump`，約 8 秒）。
`kin_draw` 的 `Box`、`disks_group`、`disks_updater`、`collisions_between`、`wrapped_path`、`sweep_strip`、`cylinder_sketch`、`plates`、`velocity_profile`、`flying_molecule`、`layer_line`、`temperature_band`。範例 `ex131`。

### 4.2z52 `combkit.lattice_forms`（Python＋numpy、scipy）與 `combkit.draw.lattice_art`（ManimGL）

latticeart 的 12 張平面作品：格與球堆積。`gauss_reduce`、`tau_of`、`voronoi_2d`、`gso`、`gso_log2`、`gso_log2_fast`、`lll`、`is_lll_reduced`、`hnf`、`knapsack_basis`、`cartan`、`short_vectors`、`theta`、`sigma`、`leech_theta`、`leech_min_vectors`、`leech_pair_table`、`center_density`、`kissing`、`r2_counts`、`gauss_circle`、`visible`、`voronoi_3d`、`f_vector3`、`stacking`；`check()` 讀 `data/lattice_forms_sage.json`（SageMath 對照）（`python -m combkit.lattice_forms`，約 4 秒）。
`lattice_art` 的 `LatticePlate`（`discs`），調色盤 GRANITE、CORNFLOWER、TOFFEE、GLAZE（也帶進 `little_art` 以前的調色盤與畫法）。範例 `ex132`；完整作品在 `manim\projects\art\latticeart`。

### 4.2z53 `combkit.klein_forms`（Python＋numpy、mpmath）與 `combkit.draw.klein_art`（ManimGL）

kleinart 的 12 張平面作品：Indra 的珍珠。`mobius`、`mat`、`inv`、`tr`、`circle_image`、`fixed_points`、`pair_circles`、`schottky`、`schottky_n`、`tiles`、`fuchsian_kissing`、`loxodromic_chain`、`grandma`、`gens_of`、`word_matrix`、`limit_curve`、`maskit`、`riley`、`riley_word`、`riley_poly`、`farey_list`、`farey_traces`、`farey_words`、`maskit_trace_polys`、`maskit_cusps`、`compute_cusps`、`riley_roots`、`flow`；`check()` 讀 `data/klein_forms_sage.json`（SageMath 對照）與 `data/klein_cusps.json`（q ≤ 60 的 Maskit 尖點，逐一驗證）（`python -m combkit.klein_forms`，約 4 秒）。
`klein_art` 的 `KleinPlate`（`segments` 畫極限集的線段、`rings` 畫很多圓並可遮掉圓盤外、`cpoints`），調色盤 MOONSTONE、LACQUER、INDRA、TWILIGHT（也帶進 `lattice_art` 以前的調色盤與畫法）。範例 `ex133`；完整作品在 `manim\projects\art\kleinart`。

### 4.2z52b `combkit.kin_boltz`（Python＋numpy、scipy）與 `combkit.draw.kin_draw2`（ManimGL）

Tong《Kinetic Theory》第 2 章前半（§2.1–2.3；tong_kinetic K201–K207，正本在 `manim\projects\tong_kinetic\codes\utils\`，用 `tools/sync_from_tong_kinetic.py` 複製）。`summary_a()`（300 K 氬：nd³、τ、τ_coll）、`fn_norm`、`square`／`flow`／`blob_frames`／`shoelace_area`／`jacobian_det`（諧振子、單擺、阻尼）、`elastic_collision`、`invariants`、`db_ratio`、`b_of_theta`、`dsigma_domega`、`scatter_mc`、`broadwell_exact`／`broadwell_ode`／`H_broadwell`、`md_relax`（二維硬球的粗粒化 H 與峰度 → 2N/(N+1)）、`md_reverse`（Loschmidt 反演）、`kac_ring`／`kac_stosszahl`；`check()` 讀 `sage_check/kin_boltz_sage.json`（SageMath 對照）（`python -m combkit.kin_boltz`，約 2 秒）。依賴同資料夾的 `kin_bump`。
`kin_draw2` 的 `phase_axes`、`blob`、`separatrix`、`ladder`、`scissors`、`velocity_arrow`、`collision_diagram`、`in_out`、`broadwell_cross`／`broadwell_update`、`scatter_geometry`、`kac_ring_mob`／`kac_recolor`。範例 `ex132`。

### 4.2z54 `combkit.billi_forms`（Python＋numpy、scipy）與 `combkit.draw.billi_art`（ManimGL）

billiart 的 12 張平面作品：撞球軌跡。`reflect`、`poly_hit`、`poly_orbit`、`fold`、`square_fold`、`feet`、`fagnano`、`ell_next`、`ell_orbit`、`joachimsthal`、`caustic_dir`、`winding`、`poncelet_polygon`、`poncelet_lambda`、`ellipse_map`、`stadium_hit`、`stadium_orbit`、`stadium_point`、`stadium_s`、`stadium_map`、`lyapunov`、`lattice_pt`、`lorentz_orbit`、`outer_map`、`outer_periods`、`outer_periods_grid`、`pent_to_regular`；`check()` 讀 `data/billi_forms_sage.json`（SageMath 對照：Cayley 判準的根、橢圓的精確有理軌跡與 Joachimsthal 量、Fagnano 的反射律、Q(√5) 裡外撞球的週期）（`python -m combkit.billi_forms`，約 1 秒）。
`billi_art` 的 `BilliPlate.paths(fr, name, items, polys, rings, dots, base, top)` 把同一畫框的東西一次畫進同一張點陣圖（分開畫的話後畫的不透明底會蓋掉先畫的），調色盤 BAIZE、CUESTICK、CUSHION、MAHOGANY（也帶進 `klein_art` 以前的調色盤與畫法）。範例 `ex134`；完整作品在 `manim\projects\art\billiart`。

### 4.2z55 `combkit.automa_forms`（Python＋numpy）與 `combkit.draw.automa_art`（ManimGL）

automaart 的 12 張平面作品：細胞自動機。`eca`、`eca_seed`、`pascal_mod`、`rule110_random`、`shift_match`、`rule110_ether`、`rule110_particles`、`rule184_flux`、`rle`、`parse`、`PATTERNS`、`life_step`、`life_step_set`、`place`、`oscillation`、`life_history`、`ant`、`highway`、`cyclic`；`check()` 讀 `data/automa_forms_sage.json`（SageMath 對照：256 條規則的時空圖、Rule 30 的中間行、Pascal mod p）（`python -m combkit.automa_forms`，約 12 秒）。
`automa_art` 的 `AutomaPlate.bitmap(fr, name, A, cols, gap)` 把整數陣列畫成方格（gap > 0 留底色的縫），`cell_frame(c, shape, h)` 給方格是正方形的畫框，調色盤 PHOSPHOR、RISO、HEDDLE、CIRCUIT（也帶進 `billi_art` 以前的調色盤與畫法）。範例 `ex135`；完整作品在 `manim\projects\art\automaart`。

### 4.2z56 `combkit.amoe_forms`（Python＋numpy、scipy）與 `combkit.draw.amoe_art`（ManimGL）

amoeart 的 12 張平面作品：變形蟲與熱帶曲線。`conic`、`cubic`、`diamond`、`harnack`、`patchwork`、`amoeba_points`、`amoeba_counts`、`line_bounds`、`coamoeba_points`、`ronkin`、`ronkin_grid`、`ronkin_direct`、`ronkin_grad`、`newton`、`lattice_points`、`polygon_area2`、`subdivision`、`tropical_curve`、`tropical_eval`、`balanced`、`degree_rays`、`spine`、`stable_intersection`；`check()` 讀 `data/amoe_forms_sage.json`（SageMath 對照：`tropical_variety()` 的頂點、`Polyhedron` 的格點與面積、直線變形蟲的面積 π²/2、mpmath 二維積分的 Ronkin 值）（`python -m combkit.amoe_forms`，約 1 秒）。
`amoe_art` 的 `density_rgb`、`trop_items`，調色盤 MEMBRANE、AGAR、SPORE、PETRI（也帶進 `automa_art` 以前的調色盤與畫法）。範例 `ex136`；完整作品在 `manim\projects\art\amoeart`。

### 4.2z57 `combkit.orbit_forms`（Python＋numpy、scipy）與 `combkit.draw.orbit_art`（ManimGL）

orbitart 的 12 張平面作品：多體舞蹈。`nbody_rhs`、`nbody`、`flow_end`、`energy`、`angmom`、`fig8_state`、`suvakov_state`、`refine_periodic`、`zoo_refined`、`circular_velocities`、`lagrange_state`、`euler_ratio`、`euler_quintic`、`euler_state`、`cr3bp_rhs`、`omega`、`jacobi`、`lagrange_points`、`cr3bp`、`lyapunov_orbit`、`lyapunov_family`、`kepler`、`hodograph`、`kepler_numeric`、`power_rhs`、`power_orbit`、`apsidal`、`apsidal_numeric`、`pythag`、`binary_energy`；`check()` 讀 `data/orbit_forms_sage.json`（SageMath 對照：Euler 的間距比、L1–L3 與它們的 Jacobi 常數、Routh 值）與 `data/orbit_zoo.json`（修正後的 12 條週期三體軌道，逐條重新積分驗證）（`python -m combkit.orbit_forms`，約 25 秒）。
`orbit_art` 的 `fade_items`，調色盤 ORRERY、ALMAGEST、ZODIAC、PERIGEE（也帶進 `amoe_art` 以前的調色盤與畫法）。範例 `ex137`；完整作品在 `manim\projects\art\orbitart`。

### 4.2z58 `combkit.kin_hydro`（Python＋numpy、scipy）與 `combkit.draw.kin_draw3`（ManimGL）

Tong《Kinetic Theory》第 2 章後半（§2.4–2.6；tong_kinetic K208–K212，正本在 `manim\projects\tong_kinetic\codes\utils\`，用 `tools/sync_from_tong_kinetic.py` 複製）。`maxwell_moment`（解析／quad／蒙地卡羅：3、15、105）、`mixed_moment_quad`、`heat_moment`、`pressure_tensor`、`invariant_table`、`euler_matrix`、`sound_speed`／`newton_sound`／`adiabatic_T`、`bgk_decay`、`rta_eta`／`rta_kappa`（與 `_quad` 第二法；κ 一律 SI，Tong 的 κ 多一個 m）、`ce_hard_sphere`、`prandtl`、`compare_ch1`（氬四欄表：第 1 章／鬆弛時間／C–E／實測）、`ns_matrix`／`ns_modes`／`ns_modes_pert`（(2.76)(2.77)）、`attenuation_length`、`shear_decay`／`shear_fd`、`summary_b()`；`check()` 讀 `sage_check/kin_hydro_sage.json`（SageMath 對照）（`python -m combkit.kin_hydro`）。依賴同資料夾的 `kin_bump`、`kin_boltz`。
`kin_draw3` 的 `sieve`／`fall_off`（守恆律的篩子）、`parcel`、`stripes`／`stripes_update`／`wave_values`（密度條紋）、`decay_wave`、`skew_curve`（δf 示意）、`staircase`／`drop_note`（四層階梯）。範例 `ex133`。

### 4.2z59 `combkit.kin_stoch`（Python＋numpy、scipy）與 `combkit.draw.kin_draw4`（ManimGL）

Tong《Kinetic Theory》第 3 章（§3.1 Langevin、§3.2 Fokker–Planck；tong_kinetic K301–K310，正本在 `manim\projects\tong_kinetic\codes\utils\`，用 `tools/sync_from_tong_kinetic.py` 複製）。`bead`（Stokes γ、D = k_BT/γ、τ_v = m/γ、沉降、N_A 反推；主例 `BEAD_WATER`、`BEAD_AR`、`PERRIN`）、`msd_ou`／`msd_ou_quad`（OU 均方位移交接，Tong 符號）、`vel_corr`、`ou_paths`（精確 OU 一步）、`brownian_paths`、`msd_sim`、`white_noise`、`gauss_moment`／`wick_pairings`、`noise_moments`、`Z_discrete`／`Z_mc`、`ew_sim`／`ew_width2`（Edwards–Wilkinson 界面）、`tracer_sim`／`tracer_equipartition`／`tracer_predicted`（二維硬球中的重粒子；小盒子總動量為 0 的等分配修正）、`summary_a()`；第二輪：`heat_moments`、`km_moments`／`km_sample`（Kramers–Moyal）、`fp_operator`／`fp_evolve`（有限體積 FP）、`mehler_trap`、`trap_numbers`、`sediment`、`kramers_rate`／`mfpt_exact`／`mfpt_mp`／`escape_sim`／`escape_paths`、`velocity_kernel`、`underdamped_cloud`（Kramers 方程粒子法）、`mean_x_exact`／`mean_x_smol`、`fp_spectrum_fd`／`schrod_spectrum_fd`、`U_harm`／`osc_kernel`／`path_prefactor_check`、`jacobian_slices`、`stationary_is`／`stationary_stats`／`ito_strat_sim`（Itô 對 Stratonovich）、`summary_b()`、`check_b()`；`check()` 讀 `sage_check/kin_stoch_sage.json`（SageMath 對照）（`python -m combkit.kin_stoch`）。依賴同資料夾的 `kin_bump`。
`kin_draw4` 的 `kicked_bead`／`kick_arrows`、`tracer_disks`／`tracer_move`、`path_bundle`／`envelope`、`cloud`、`noise_bars`、`pairing_arcs`（Wick 配對弧）、`interface`、`tau_marker`；第二輪 `curve_on`／`density_fill`、`ck_fan`（Chapman–Kolmogorov 中途站）、`sediment_column`、`phase_cloud`／`phase_cloud_update`、`level_ladder`、`tri_matrix`、`step_rule`。範例 `ex139`。

### 4.2z59b `combkit.kin_resp`（Python＋numpy、scipy）與 `combkit.draw.kin_draw5`（ManimGL）

Tong《Kinetic Theory》第 4 章（Linear Response；tong_kinetic K401–K409，正本在 `manim\projects\tong_kinetic\codes\utils\`，用 `tools/sync_from_tong_kinetic.py` 複製）。約定：f(ω) = ∫dt e^{+iωt} f(t)；量子用標準號 H_source = −φO、χ = +iθ⟨[O(t), O]⟩（和 Tong 差一個負號）。`chi_osc`／`chi_t`／`chi_t_fourier`／`chi_t_residue`（阻尼振子三法）、`poles`／`pole_track`、`osc_extrema`（Fig. 11、12）、`lorentz_parts`（Fig. 9、10）、`kk_re_from_im`／`kk_im_from_re`／`kk_fft`（Kramers–Kronig）、`sum_rule`／`f_sum`、`chi_debye`、`chi_trap`／`trap_response`（第 3 章光鑷小球的兩個極點）、`power_formula`／`power_ode`／`power_trap`、`chi_JJ`／`chi_rhoJ`、`kubo_spectral`／`kubo_time`／`kubo_osc`／`random_system`／`spectral_lines`、`nB`、`psd_trap`／`psd_exact`／`psd_sim`／`fit_corner`（FDT：光鑷週期圖與擬合）、`quantum_table`、`green_kubo_D`、`drude`／`drude_numbers`／`drude_fsum`、`summary()`；`check()` 讀 `sage_check/kin_resp_sage.json`（SageMath 對照）（`python -m combkit.kin_resp`）。依賴同資料夾的 `kin_bump`、`kin_stoch`。
`kin_draw5` 的 `complex_plane`、`pole_mark`、`contour`、`chi_panels`、`kick_train`、`spikes`、`chapter_map`。範例 `ex146`。

### 4.2z60 `combkit.draw.rain_pal`（ManimGL 的 art_kit 環境；色票表與 region_map 只用 numpy、Pillow）

以《Rain World》（雨世界）各區域地圖為靈感的 20 個調色盤（第一批 `RAIN1`：原作 12 區裡的 10 區，1.149.0；第二批 `RAIN2`：原作剩下的 2 區＋Downpour 3 區＋Watcher 5 區，1.150.0），登記進 `art_kit.PAL`，任何 Plate 寫 `pal = "RW_…"` 就能用（`from combkit.draw.orbit_art import *` 已經含這個模組）：

| 調色盤 | 區域 | 底 | 主色 |
|---|---|---|---|
| `RW_OUTSKIRTS` | Outskirts 郊區 | 深綠黑 | 青綠 |
| `RW_INDUSTRIAL` | Industrial Complex 工業區 | 深青黑 | 淡青 |
| `RW_DRAINAGE` | Drainage System 排水系統 | 深紫黑 | 洋紫 |
| `RW_GARBAGE` | Garbage Wastes 垃圾廢地 | 深橄欖黑 | 黃綠 |
| `RW_SHORELINE` | Shoreline 海岸線 | 深灰綠 | 米白、灰綠 |
| `RW_CITADEL` | Shaded Citadel 陰暗城堡 | 炭灰 | 靛藍、灰 |
| `RW_PEBBLES` | Five Pebbles 五顆卵石 | 炭灰 | 螢光綠、洋紅 |
| `RW_CHIMNEY` | Chimney Canopy 煙囪樹冠 | 深褐紅 | 鏽橘 |
| `RW_SKY` | Sky Islands 天空之島 | 淺桃（亮底） | 深褐、赭 |
| `RW_SUBTERRANEAN` | Subterranean 地底 | 深酒紅 | 檸檬黃 |
| `RW_FARM` | Farm Arrays 農場陣列 | 深藍黑 | 鋼藍 |
| `RW_EXTERIOR` | The Exterior 外部 | 深褐 | 琥珀、深紅 |
| `RW_ROT` | The Rot 腐爛（Downpour） | 深紫黑 | 紫、青 |
| `RW_RUBICON` | Rubicon 盧比孔（Downpour） | 深紅 | 橘 |
| `RW_MOON` | Looks to the Moon 望月（Downpour） | 深靛 | 檸檬黃、靛藍、灰綠 |
| `RW_SIGNAL` | Signal Spires 信號尖塔（Watcher） | 深莓 | 粉紅 |
| `RW_STORMY` | Stormy Coast 風暴海岸（Watcher） | 深靛紫 | 藍紫 |
| `RW_CORAL` | Coral Caves 珊瑚洞穴（Watcher） | 深海藍 | 亮藍 |
| `RW_URBAN` | Ancient Urban 古城（Watcher） | 淡黃（亮底） | 深橄欖、土黃 |
| `RW_DECAY` | Decaying Tunnels 腐朽隧道（Watcher） | 深灰紫 | 灰紫 |

顏色的來源：2026-11-10 在 https://rainworld.miraheze.org/wiki/Regions 的各區域地圖（300 px 縮圖）上逐像素統計（每個色版 3 位元分箱、去掉透明底），取出現最多的顏色，記在 `RAIN_REGIONS[名稱]["sampled"]`；地圖上沒有、為了對比而自訂的點綴色記在 `["accents"]`。格式和其他調色盤一樣：`bg`（中心、邊緣兩色的徑向漸層）、`c`（7 色，由強到弱）、`ink`、`light`。
`check()` 驗證：20 個名稱、字色與底的對比 ≥ 7:1、主色 ≥ 3:1、每個顏色 ≥ 1.25:1、每個調色盤至少兩個主色落在地圖統計到的色箱裡（`python -m combkit.draw.rain_pal`）。`swatch_sheet(out)` 不經 manimgl 畫 1920×1080 的色票表；`region_map(seed)` 產生程序化的區域地圖（大小不一的房間、短通道、回路、庇護所與閘門；不是遊戲裡的地圖）。範例 `ex141`（第一批）、`ex142`（第二批與 20 個的總色票表）。

### 4.2z62 `combkit.draw.hk_pal`（ManimGL 的 art_kit 環境；色票表只用 Pillow）

以《Hollow Knight》（空洞騎士）各區域地圖為靈感的 19 個調色盤（https://hollowknight.fandom.com/wiki/Category:Areas_(Hollow_Knight) 的 19 區），登記進 `art_kit.PAL`。`orbit_art` 不含這個模組，要另外 `from combkit.draw import hk_pal`，之後 Plate 寫 `pal = "HK_…"` 就能用：

| 調色盤 | 區域 | 底 | 主色 |
|---|---|---|---|
| `HK_ABYSS` | Abyss 深淵 | 黑 | 白、灰（點綴淡紫） |
| `HK_BASIN` | Ancient Basin 遠古盆地 | 黑 | 灰、白（點綴金） |
| `HK_TEARS` | City of Tears 淚水之城 | 深藍黑 | 灰藍紫（點綴雨藍、燈金） |
| `HK_COLOSSEUM` | Colosseum of Fools 愚人競技場 | 暖黑 | 暖灰（點綴火橘、血紅） |
| `HK_CRYSTAL` | Crystal Peak 水晶山峰 | 深紫黑 | 灰紫（點綴水晶粉、冰青） |
| `HK_DEEPNEST` | Deepnest 深巢 | 深藍黑 | 冷灰（點綴蛋黃、暗紅） |
| `HK_DIRTMOUTH` | Dirtmouth 德特茅斯 | 深灰藍 | 灰、白（點綴燈黃） |
| `HK_FOG` | Fog Canyon 霧之峽谷 | 深紫褐 | 淡粉紫（點綴水母青） |
| `HK_CROSSROADS` | Forgotten Crossroads 遺忘十字路 | 深灰藍 | 灰藍（點綴感染橘） |
| `HK_FUNGAL` | Fungal Wastes 真菌荒地 | 深橄欖黑 | 米黃綠（點綴菇橘、酸青） |
| `HK_GODHOME` | Godhome 神居（截圖） | 淡金（亮底） | 深褐、赭 |
| `HK_GREENPATH` | Greenpath 蒼綠之徑 | 深綠黑 | 灰綠（點綴葉綠） |
| `HK_HIVE` | Hive 蜂巢 | 深褐黑 | 米黃（點綴蜜黃、橘） |
| `HK_CLIFFS` | Howling Cliffs 嚎叫懸崖 | 炭黑 | 灰、白（點綴風藍） |
| `HK_EDGE` | Kingdom's Edge 王國邊緣 | 暖黑 | 灰米（點綴灰燼橘） |
| `HK_GARDENS` | Queen's Gardens 王后花園 | 深綠黑 | 灰綠（點綴花粉紅） |
| `HK_RESTING` | Resting Grounds 安息之地 | 深褐 | 灰粉褐（點綴夢藍） |
| `HK_WATERWAYS` | Royal Waterways 皇家水道 | 深青黑 | 灰青（點綴黃綠） |
| `HK_PALACE` | White Palace 白色宮殿（截圖） | 淡藍白（亮底） | 深藍灰（點綴金） |

顏色的來源：2026-11-10 在各區域 wiki 頁面的乾淨版地圖（`… Map Clean.png`，600 px 寬）上逐像素統計（每個色版 3 位元分箱；地圖幾乎是純黑底，所以另外只統計有色調的像素），取出現最多的顏色，記在 `HK_AREAS[名稱]["sampled"]`；地圖上沒有、為了對比而自訂的點綴色記在 `["accents"]`。Godhome 與 White Palace 不在遊戲地圖上，改用 wiki 截圖（`["source"] == "screenshot"`），所以是亮底。遊戲地圖的區域色是很淡的灰調，深淵、遠古盆地、嚎叫懸崖幾乎是純灰階，所以這批比雨世界素得多。
`check()` 驗證：19 個名稱、字色與底的對比 ≥ 7:1、主色 ≥ 3:1、每個顏色 ≥ 1.25:1、點綴色都在 `c` 裡、每個調色盤至少兩個主色落在統計到的色箱裡（`python -m combkit.draw.hk_pal`）。`swatch_sheet(out)` 不經 manimgl 畫色票表；`contrast`、`region_map` 從 `rain_pal` 借來。範例 `ex145`。

### 4.2z63 `combkit.draw.bm_pal`（ManimGL 的 art_kit 環境；色票表只用 Pillow）

以《Black Mesa》（黑山）19 個主線章節為靈感的 19 個調色盤，顏色取自 Steam 指南〈Black Mesa Map List (With pictures)〉（https://steamcommunity.com/sharedfiles/filedetails/?id=1920599249）每張地圖的遊戲截圖，登記進 `art_kit.PAL`。`orbit_art` 不含這個模組，要另外 `from combkit.draw import bm_pal`，之後 Plate 寫 `pal = "BM_…"` 就能用。全部是深底：

| 調色盤 | 章 | 主色 |
|---|---|---|
| `BM_INBOUND` | 01 Black Mesa Inbound | 灰、螢光綠、木褐 |
| `BM_ANOMALOUS` | 02 Anomalous Materials | 實驗室天藍（點綴暖橘） |
| `BM_UNFORESEEN` | 03 Unforeseen Consequences | 火橘、暗褐 |
| `BM_OFFICE` | 04 Office Complex | 灰綠（點綴警報紅） |
| `BM_HOSTILES` | 05 "We Got Hostiles!" | 燈光橘、杏 |
| `BM_BLASTPIT` | 06 Blast Pit | 酸綠、鏽褐 |
| `BM_POWERUP` | 07 Power Up | 紅、白 |
| `BM_RAIL` | 08 On A Rail | 沙褐（深藍夜色底） |
| `BM_APPREHENSION` | 09 Apprehension | 白、銅褐 |
| `BM_RESIDUE` | 10 Residue Processing | 琥珀、黃褐 |
| `BM_ETHICS` | 11 Questionable Ethics | 米褐、淡藍（點綴實驗室綠） |
| `BM_SURFACE` | 12 Surface Tension | 天藍、峽谷紅褐 |
| `BM_FORGET` | 13 "Forget About Freeman!" | 塵土金褐 |
| `BM_LAMBDA` | 14 Lambda Core | 灰、深藍、綠 |
| `BM_XEN` | 15 Xen | 青藍（深靛底，點綴紫、黃綠） |
| `BM_GONARCH` | 16 Gonarch's Lair | 洞穴橘褐 |
| `BM_INTERLOPER` | 17 Interloper | 紅、紫 |
| `BM_NIHILANTH` | 18 Nihilanth | 金、黃褐（點綴紫） |
| `BM_ENDGAME` | 19 Endgame | 淡黃、灰 |

顏色的來源：2026-11-10 在指南裡每張地圖的截圖（共 77 張，縮成 480 寬）上逐像素統計，同一章的截圖合在一起（每個色版 3 位元分箱；另外分別統計有色調的像素與亮的像素），取出現最多的顏色，記在 `BM_CHAPTERS[名稱]["sampled"]`；`["maps"]` 是該章的地圖檔名，`["zh"]` 是自譯的章名。來源是 3D 場景的截圖、不是俯視地圖，畫面多半是暗褐與暗灰，所以底色取暗色、主色取亮像素；太暗分不開的換成同色相較亮的顏色，和自訂的點綴色一起記在 `["accents"]`。指南裡的第 8.5 章（第 8 章的加長版）、片尾、12 張多人地圖沒有做。
`check()` 驗證：19 個名稱、各章地圖數（3, 2, 5, …, 1，共 77）、字色與底的對比 ≥ 7:1、主色 ≥ 3:1、每個顏色 ≥ 1.25:1、點綴色都在 `c` 裡、每個調色盤至少兩個主色落在統計到的色箱裡（`python -m combkit.draw.bm_pal`）。`swatch_sheet(out)` 不經 manimgl 畫色票表；`contrast`、`region_map` 從 `rain_pal` 借來。範例 `ex147`。

### 4.2z64 `combkit.draw.p2_pal`（ManimGL 的 art_kit 環境；色票表只用 Pillow）

以《Portal 2》8 張風格各不相同的代表地圖為靈感的 8 個調色盤，顏色取自 Valve Developer Community〈List of Portal 2 Map Resources〉（https://developer.valvesoftware.com/wiki/List_of_Portal_2_Map_Resources）每張地圖附的截圖，登記進 `art_kit.PAL`。頁面上有 96 張地圖，只挑風格最不一樣的 8 張。`orbit_art` 不含這個模組，要另外 `from combkit.draw import p2_pal`，之後 Plate 寫 `pal = "P2_…"` 就能用：

| 調色盤 | 地圖（章） | 風格 | 主色 |
|---|---|---|---|
| `P2_VAULT` | `sp_a1_intro1`（1） | 休眠艙（旅館房間） | 米黃、卡其（點綴燈光金、盆栽綠） |
| `P2_OVERGROWN` | `sp_a1_intro3`（1） | 長滿植物的廢墟測試間 | 灰褐、苔綠 |
| `P2_CLEAN` | `sp_a2_triple_laser`（4） | 修好的白色測試間，**亮底** | 雷射紅、深灰、青（點綴傳送門藍） |
| `P2_FACTORY` | `sp_a2_bts4`（5） | 幕後的砲塔工廠 | 鋼藍、灰（點綴黃燈、警示紅橘） |
| `P2_SHAFT` | `sp_a3_transition01`（6） | 地底舊設施的豎井 | 藍灰、燈光褐黃 |
| `P2_SEVENTIES` | `sp_a3_speed_ramp`（7） | 1970 年代的舊測試間 | 橄欖褐、淡黃（點綴推進凝膠橘、彈跳凝膠藍） |
| `P2_WHEATLEY` | `sp_a4_tb_intro`（8） | Wheatley 的測試間 | 亮藍、灰藍（點綴牽引光束青、橘） |
| `P2_COOP` | `mp_coop_tbeam_drill`（合作第 4 關） | 合作模式的牽引光束測試間 | 深藍、白（點綴合作橘） |

顏色的來源：2026-11-10 在每張地圖的截圖（1920×1080，縮成 480 寬）上逐像素統計（每個色版 3 位元分箱；另外分別統計有色調的像素、亮的像素、鮮豔的像素），取出現最多的顏色，記在 `P2_MAPS[名稱]["sampled"]`；`["map"]` 是地圖檔名，`["chapter"]`、`["chapter_title"]` 是單人戰役的章（合作模式寫 `"coop 4"`），`["zh"]` 是自己取的中文風格名。截圖以灰為主，雷射、傳送門、燈光這些鮮豔的顏色只佔不到 1%，所以底色取暗色（白色測試間例外，做成亮底），主色取亮像素；換亮過的顏色和自訂的點綴色一起記在 `["accents"]`。
`check()` 驗證：8 個名稱、8 張不同地圖、只有 `P2_CLEAN` 是亮底、字色與底的對比 ≥ 7:1、主色 ≥ 3:1、每個顏色 ≥ 1.25:1、點綴色都在 `c` 裡、每個調色盤至少兩個主色落在統計到的色箱裡（`python -m combkit.draw.p2_pal`）。`swatch_sheet(out)` 不經 manimgl 畫色票表；`contrast`、`region_map` 從 `rain_pal` 借來。範例 `ex149`。

### 4.2z65 `combkit.draw.swatch_pal`（ManimGL 的 art_kit 環境；色票表只用 Pillow）

使用者 2026-11-10 給的 12 張配色卡（兩批）與 5 張圖（第三批）、2026-11-22 的 5 張圖（第四批）、2026-11-23 的 5 張圖（第五批）與 3 張古早教學錄影帶截圖（第六批）做成的 30 個調色盤，登記進 `art_kit.PAL`。第四批：`MIR_ORBITAL`（Dmitriev 書封：深青藍底、黃軌域、青、綠）、`GAUSS_MEASURE`（Da Prato 書封：奶油底，**亮底**，紅、橘紅、橘黃）、`PERSISTENT_BEADS`（Postol 書封：墨綠底、芥末、鏽紅、銅）、`FLORA_CARD`（花卉明信片：深藍底、芥黃、白、灰藍；圖上只有 4 色，補暗藍與白字）、`SUNNY_YOLK`（荷包蛋插畫：暖棕底、蛋黃、琥珀、焦糖、蛋白）。第五批：`DONT_PANIC`（銀河便車指南書盒：黑底、青綠、橘、紫、藍、米白）、`CITY_MEADOW`（藍天草地城市：只有 4 色，補深藍底）、`STAR_BUNNY`（紫兔插畫：奶油底，**亮底**，紫、深紫、黃星）、`GLOW_FLOCK`（羊群繪畫：墨綠底、灰青、羊毛白、橄欖；黑羊和底分不開，記在 tones）、`DUSK_HIGHWAY`（黃昏公路照片：暗角底、橘雲、紅尾燈、青綠、淡綠字）。第六批：`RETRO_GRID`（倒數片頭：黑紅底、暗紅格線、地平線紅日、粉白數字；照片偏暗，補一個 CRT 亮紅 `#D8401A` 當主色）、`CONGRUENT_SLIDE`（全等三角形字幕：墨綠黑底、灰白字、卡其實心三角形）、`CIRCUMCIRCLE`（外心字幕：墨綠黑底、淡黃綠字、橄欖色邊；三角形的暗綠填色和底分不開，記在 tones）；這種畫面的風格見 4.2z91 `retro_slide`。第三批沒有色碼：`SABI_SEIJI`（日本傳統色卡：鉄青磁、薄柿、灰桜、白練、礪茶，**亮底**）、`SEAL_SCROLL`（書法帖：墨底、金黃紙色當字、朱印紅）、`PINK_HOT_SPRING`（粉紅溫泉截圖：補的深紫底、粉紅、橘、青、紫）、`CORE_CHAMBER`（深藍大廳截圖：深藍底、白紫光、紅符紋）、`VIOLET_LAKE`（紫色湖岸截圖：深靛底、粉紅字、六階紫）的色碼是從圖上取樣（K-means 與依色相挑像素的中位數），名稱是自己取的。卡上的色碼原封不動地用；每張卡只有 2–5 個顏色，不夠的才自己補（底色的暗邊、對比不夠時的字色），補上的記在 `SW_CARDS[名稱]["derived"]`，卡上的原色記在 `["given"]`。`orbit_art` 不含這個模組，要另外 `from combkit.draw import swatch_pal`：

| 調色盤 | 配色卡 | 底 | 主色 |
|---|---|---|---|
| `RUSTIC_EARTHLINE` | AWSMCOLOR Rustic Earthline | 深可可 `#3E211E` | 駝色、鏽紅、橄欖灰 |
| `WASABI_PLUM` | AWSMCOLOR Wasabi Green / Soft Lemon / Plum Noir | 梅紫 `#4A1F3D` | 芥末綠、檸檬黃 |
| `SUNBOUND_MAJESTY` | AWSMCOLOR Sunbound Majesty | 帝王紫 `#69326E` | 向日葵黃、夕陽橘、含羞草米 |
| `RUSTIC_INDULGENCE` | AWSMCOLOR Rustic Indulgence | **亮底**香檳米 `#E7E6C2` | 辣椒紅、可可褐、開心果綠 |
| `MAGMA_MIST` | AWSMCOLOR Magma Mist | 深青 `#0A372F` | 岩漿橘、杏黃、孔雀青 |
| `COSMIC_BLAZE` | AWSMCOLOR Cosmic Violet and Solar Blaze | 宇宙紫 `#400086` | 太陽橘（字色淡橘是補的） |
| `ROUGE_GLAM` | roxystar〈Rouge Glam Color Palette〉 | 黑 | 粉紅、洋紅、正紅、香檳 |
| `ROUGE_MAXIMUM` | nathtp〈Rouge maximum〉 | 補的深紅黑 | 五種紅 |
| `FAM` | fauxdirt〈FAM palette〉 | 卡上的深紫 `#280932`→深藍 `#040839` | 紅（字色淡紫是補的；另兩個深紫藍太接近底，記在 `tones`） |
| `THOUROTTE` | nathtp〈Thourotte〉 | 卡上的近黑 `#190F10` | 黃、青綠、寶藍、深青 |
| `CALM_AUTUMN` | asiira〈Calm autumn〉 | 補的深綠 | 杏黃、芥黃、駝色、灰綠、薄荷 |
| `FAIRY_KEI` | hibigyaruo〈fairy kei 2〉 | 補的灰紫（卡上全是粉彩，放亮底看不見） | 五種粉彩 |

`check()` 驗證：卡上每個顏色都用到（`tones` 例外，且必須真的和底色分不開）、沒有卡外又沒登記的顏色、只有 `RUSTIC_INDULGENCE`、`SABI_SEIJI`、`GAUSS_MEASURE`、`STAR_BUNNY` 是亮底、字色與底的對比 ≥ 7:1、主色 ≥ 3:1、每個顏色 ≥ 1.25:1（`python -m combkit.draw.swatch_pal`）。`swatch_sheet(out)` 不經 manimgl 畫色票表。範例 `ex150`。

### 4.2z91 `combkit.draw.retro_slide`（ManimGL；後製要 ffmpeg 4.3 以上）

1980 年代教學錄影帶、字幕機（character generator）畫面的風格，任何 `art_kit.PAL` 調色盤都能套。風格分析（取樣自使用者 2026-11-23 給的 3 張截圖）：

1. 底色不是純黑，是帶色偏的墨綠黑、黑紅；最亮的字也不是純白，是米白、淡黃綠（錄影帶的黑位抬高、白位壓低）。
2. 字幕機字體：等寬、筆畫粗細一致；字距很寬（約半個字寬），行距約兩倍，靠左排；字的邊緣有一點光暈。
3. 圖形極簡：細而等寬的線框，加上單一平塗的實心色，沒有漸層和陰影；字可以直接疊在圖上。
4. 片頭：紅色透視地板格線消失在地平線，地平線上一個帶格線的紅日；斜體數字由遠到近排成一列，越遠越小、越暗。
5. 動態：字一個一個打出來（打字機＋游標），場景用硬切換。
6. 訊號瑕疵：低解析度造成的模糊、色度滲到旁邊、雜訊、掃描線、四角暗、亮度輕微閃爍。

重現分兩層：

- 場景裡：
  - `retro_style(pal)` 把調色盤「錄影帶化」（降飽和、往底色混一點），對到 `bg`、`edge`、`text`、`fill`、`line`、`accent`、`dim` 這幾個角色；亮底調色盤會反轉成暗底。
  - `cg_text` 用 Consolas 排字（這台電腦的 Pango 載不到 Lucida Console 和 OCR A）。整行先用一個 Text 排好，保留基線，再依欄位把每個字往右推，做出寬字距。
  - `glow` 疊幾層越來越粗、越來越淡的描邊當光暈。
  - `RetroSlide` 混入 Scene 時，會在最上層加掃描線、暗角（numpy 畫的 RGBA 圖）和閃爍。
  - `type_in` 是打字機效果（`ShowIncreasingSubsets`＋方塊游標）。
  - 片頭用 `perspective_grid`（`project`：X = f·x/z，Y = 地平線 − f·h/z）、`grid_sun`、`depth_numerals`（大小 ∝ 1/z，加上距離霧）。
- 渲染後：`vhs_post`（或 `python -m combkit.draw.retro_slide post 影片.mp4 [強度]`）用 ffmpeg 加質感：
  - 縮小再放大，做出模糊；
  - `chromashift` 做色滲；
  - `noise` 加雜訊；
  - `eq` 抬黑位、壓飽和；
  - `vignette` 加暗角。

  輸出寫成 `<名字>_vhs.mp4`，不覆蓋已有的檔案。

把現成的場景改成這種風格（不改原檔）：
  - 寫一個子類別 `class X(RetroSlide, 原場景)`，設 `RECOLOR = {}`。之後 add 進場景的東西，白色和 ManimGL 灰階常數會按亮度換成底色與字色之間的顏色；dict 裡列的顏色照 dict 換。只換「剛好是這些常數」的顏色，所以重複套用不會越換越暗。
  - 場景用到的顏色常數，用 `patch_colors(st, 各模組…, cmap=, names=, hue=)` 換掉：連 `from manimlib import *` 帶進各模組的 WHITE、GREY_B、YELLOW 等也一起換，所以每格重畫的 `always_redraw` 物件也是新顏色。
  - `HUE = True` 時，沒列到的飽和色（3D 曲面的明暗、程式算出來的顏色）換成調色盤裡色相最近的主色，明暗照原色縮放。
  - `patch_text(styles, scene_base, 場景模組)` 把中文字函數換成加寬字距的版本（`track`：第 k 欄往右推 k·extra）。改現成場景時加 `max_grow=1.0`：加寬後縮回原來的總寬，原本的版面檢查（`assert_in_frame`）才不會失敗。
  - 字幕改成打字機式出現、硬切換。
  - `RetroSlide` 會讓 ChuScene 的 `clear_stage`、`fade_all` 跳過底色與掃描線。
  - 實例：`smash_prod/codes/scenes/k01_toy_retro.py`（K01 → `K01ToyRetro.mp4`、`K01ToyRetro_vhs.mp4`）。
  - 實例：`smash_prod/codes/full_demo_retro.py`（八幕連續播放 → `FullDemoRetro.mp4`，調色盤 `DONT_PANIC`）。
  - `MUTE = (desat, mix)`：沒列到的飽和色保留色相，只降飽和、往底色混。顏色帶有意思、不能合併時用；和 `HUE` 二選一。
  - `RetroCaptions`（放在 `RetroSlide` 前面）：
    - 字幕的 `wait ≥ 1` 時會多停 `say_pad` 秒（tu_dg 的 DGScene 慣例；沒有這個屬性就是 0），所以長度和原版一樣；
    - 字幕用 `caption_lines` 排：預設標楷體 `DFKai-SB` 42 號，太長就在標點或中間斷行，最多 `CAPTION_LINES` 行；
    - 一個字一個字打出來；
    - `CONTENT = (原下緣, 原上緣, 新下緣)`：鏡頭拉遠並往下移，空出底部放大字幕（ChuScene 的內容原本在 y∈[-3.0, 3.2]）；`to_default_state` 也照這個比例。
  - 霓虹發光：
    - `python -m combkit.draw.retro_slide post 影片.mp4 0.6 1.2`：第 3 個數字是發光強度。
    - 先做 bloom（`bloom_filter`）：
      - 每個色版扣掉門檻（`bg_threshold` 從影片底色自動估：第 90 百分位 + 0.10），所以底色不會跟著亮；
      - 放大 1.5–4 倍，不會全部變白；
      - 三圈模糊（約 2、6、16 像素）用 screen 疊回；
    - 再加錄影帶效果；發光模式不抬黑位，背景保持深色。
    - 場景裡設 `BOKEH = 18` 可以加淡淡的散景圓光。
    - 實例：`tu_dg/codes/retro_demo.py`（scene_list 每一幕都有 `<類別>Retro`，調色盤 `NOCTURNE`）。`retro_all.py`：一條執行緒依序渲染、另一條同時做發光錄影帶後製，最後把各幕的 `_vhs` 接成各章連續播放（不重新渲染）。
  - 實例：`armstrong_bt/codes/demo_retro.py`（書前與第 1–8 章的連續播放 → `ChNDemoRetro.mp4`，調色盤 `CIRCUMCIRCLE`，字幕用標楷體，其他字用芫荽 Iansui：`manim_config.text.font` 與 `styles.CJK_FONT` 都改成 `"Iansui"`）。
  - `RetroSlide` 的調色盤角色存在 `self.retro_st`（`self.st` 只是簡寫）：有些場景自己用 `self.st`。

`check()` 驗證以下幾件事（`python -m combkit.draw.retro_slide`）：
  - 每個調色盤都對得到暗底角色；
  - 這 3 個調色盤的字和底對比至少 4.5:1；
  - 透視投影與濾鏡字串正確；
  - 換色：白色換成字色，再套一次不變；
  - 加寬字距後的寬度正確。

範例 `ex190`。

### 4.2z69 `combkit.draw.bubble_droste`（numpy＋scipy＋Pillow，不需要 manimgl）

兩張「想事情」的圖互相塞進對方的對話氣泡，A 的氣泡裡有 B、B 的氣泡裡有 A，無限嵌套（德羅斯特效應）。出自 `projects/art/bubbleloop`。
輸入是兩張正方形 RGBA 圖，**氣泡內部要是透明的**（alpha 當遮罩）；`Pic(路徑或 PIL Image)` 會建 mipmap 金字塔、找出最大透明塊（氣泡）的重心。

- 放法：客圖以相似變換放進主圖的氣泡，客圖座標 = `P + (主圖座標 − 氣泡重心) / S`。`S` 是縮放比，`P` 是客圖上對準氣泡中心的點。`P` 要選得讓客圖的右、下邊落在氣泡外，不然會看到一條硬邊。
- 每一層都直接從原圖的金字塔取樣，套幾十層也不會糊；小於一個像素就停。
- `Droste.render(window, size, start)` 畫任意視窗；整張圖的視窗就是靜止圖。
- 循環 GIF：A→B→A 兩層合成一個縮放 S² 的相似變換，有固定點 F。`loop_window()` 找最大的視窗 W*，讓縮完一輪的視窗整個落在「看得穿兩層氣泡」的地方；`frame(t)` 的視窗是 `F + S^(2t)(W* − F)`，t = 1 時和第一幀完全一樣。固定點必須在氣泡裡（`P` 離氣泡中心太遠時 W* 會是 0）。
- `save_gif` 從 8 幀拼圖取共用 256 色調色盤（兩個角色的顏色都要有，不然後半段會變色）。
- **任意兩張圖一行做完：** `make(甲, 乙, 輸出資料夾)` 輸出 `still_a.png`、`still_b.png`、`loop.gif`（往裡放大）、`loop_out.gif`（往外拉遠），以及壓到 5 MB 以下的 `loop_small.gif`、`loop_out_small.gif`（`save_gif_small`：幀數不變，邊長從 640 起每次縮 12% 直到夠小；`big=False` 只做小版）。
  - `anchor` 不給時用 `Droste.auto` 自動選：客圖的右、下邊要落在氣泡外；在這個前提下 P 盡量往下，讓臉露最多，同時兩個方向的循環視窗都要 ≥ 0.55 倍圖寬。

`check()` 用 `demo_pics()` 合成的兩張圖驗證：固定點、循環首尾一致、循環視窗不退化、自動選的參數也能循環（`python -m combkit.draw.bubble_droste`）。範例 `ex154`。

### 4.2z68 `combkit.draw.punk_pal`（ManimGL 的 art_kit 環境；色票表只用 Pillow）

6 種龐克美學的演示用調色盤，登記進 `art_kit.PAL`；`orbit_art` 不含，要另外 `from combkit.draw import punk_pal`。

| 名稱 | 風格 | 底／字色 | 主色 |
|---|---|---|---|
| `PUNK_CYBER` | cyberpunk 賽博 | 午夜紫黑／冰白 | 霓虹粉、電光青、紫外、警示黃 |
| `PUNK_STEAM` | steampunk 蒸汽 | 煤煙棕／羊皮紙 | 黃銅、紅銅、銅綠、舊紙 |
| `PUNK_ATOM` | atompunk 原子時代 | 奶油紙（唯一的亮底）／鉻灰 | 番茄紅、原子藍綠、芥末、太空藍 |
| `PUNK_DIESEL` | dieselpunk 柴油 | 槍鐵灰／象牙 | Art Deco 金、軍綠、鏽紅、鋼藍灰 |
| `PUNK_TAO` | taopunk 道家 | 墨綠／宣紙 | 硃砂、玉綠、符金、天青 |
| `PUNK_BRONZE` | bronzepunk 青銅 | 深褐／骨白 | 青銅、鏽綠、金、陶土紅 |

沒有官方色，是依各風格常見的材質與色調配的；每個顏色的名稱記在 `PUNK_CARDS[名稱]["colors"]`。`check()` 驗證：每個顏色都有名稱、字色 ≥ 7:1、每個主色和底 ≥ 3:1（`python -m combkit.draw.punk_pal`）。範例 `ex153`。

### 4.2z67 `combkit.draw.flag_pal`（ManimGL 的 art_kit 環境；色票表只用 Pillow）

6 個亞洲國家國旗配色做成的演示用調色盤 `FLAG_JAPAN`、`FLAG_KOREA`、`FLAG_TAIWAN`、`FLAG_INDIA`、`FLAG_THAILAND`、`FLAG_MONGOLIA`，登記進 `art_kit.PAL`；`orbit_art` 不含，要另外 `from combkit.draw import flag_pal`。

官方色碼記在 `FLAG_CARDS[名稱]["official"]`。為了在深底上看得清楚、彼此和諧，官方色可以調亮或降彩度（`["adjusted"]`，例如台灣旗的 `#FE0000` → `#F0414A`、`#000095` → `#7C8CF5`），並加該國的傳統色當輔助色（`["aux"]`，例如日本的藍、抹茶、金茶，韓國五方色的黃與青瓷，台灣的梅花粉，印度的孔雀藍綠，泰國的寺廟金與薰衣草紫，蒙古的草原綠）。`FLAG_JAPAN` 是唯一的亮底（和紙白底、墨字），其餘是深底，多半是旗上的藍加深；泰國直接用官方藍 `#2D2A4A` 當底。
`check()` 驗證：每個官方色都用到（直接用或調整後用）、調色盤只有官方／調整／輔助／補的顏色、字色 ≥ 7:1、每個主色和底 ≥ 3:1（演示用，比其他調色盤模組嚴）（`python -m combkit.draw.flag_pal`）。範例 `ex152`。

### 4.2z66 `combkit.draw.bang_dream_pal`（ManimGL 的 art_kit 環境；色票表只用 Pillow）

BanG Dream!（MyGO!!!!!、Ave Mujica）10 位角色各兩套衣服（便服 `CASUAL`、舞台服 `STAGE`）的 20 個調色盤 `BD_<角色>_<衣服>`，登記進 `art_kit.PAL`。色碼來自使用者自己從官方立繪取的色（K-means）：`manim\..\workspy813\huma\off\立繪\palette\palette.md` 與 `bandori_palette.json`，原封不動地記在 `BD_OUTFITS[名稱]["parts"]`（hair、eye、cloth_1…）。`orbit_art` 不含這個模組，要另外 `from combkit.draw import bang_dream_pal`。

角色：Ave Mujica 的 `SAKIKO`、`UIKA`、`MUTSUMI`、`UMIRI`、`NYAMU`；MyGO!!!!! 的 `TOMORI`、`ANON`、`RANA`、`SOYO`、`TAKI`。

排法（每個都一樣，見模組說明）：底用卡上最暗的顏色（不夠暗就用頭髮同色相的深色）；字色用最亮的顏色（對比不夠就用頭髮同色相的淡色）；其餘依對比排，頭髮夠亮就排第一。補上的顏色記在 `["derived"]`；和底分不開的記在 `["tones"]`，不放進調色盤（Sakiko 舞台服的 `#202020`、Mutsumi 與 Umiri 舞台服的深紅）。全部是深底。

另有同一個樂團兩人一組的便服混色 20 個 `BD_MIX_<A>_<B>`（C(5,2) = 10 組 × 2 個樂團；名單 `BD_MIX`），取自同資料夾的 `mix.md` / `bandori_mix.json`：兩人的頭髮在前，再加最多 3 個對比大的眼睛或衣服顏色（使用者自己挑的）。底與字色規則同上，主色保留 `mix.md` 的順序；原色與出處記在 `BD_MIXES[名稱]["parts"]`（`[出處, 色碼]`）。
`check()` 驗證：BD 與 BD_MIX 各 20 個名稱、混色的兩人同樂團且頭髮在前、每個色碼都用到（`tones` 例外，且必須真的和底分不開）、字色 ≥ 7:1、主色 ≥ 3:1、每個顏色 ≥ 1.25:1（`python -m combkit.draw.bang_dream_pal`）。範例 `ex151`。

### 4.2z81 `combkit.draw.bunny`（ManimGL）

球形兔子（荷蘭兔花色），和 `manta` 同一套假 3D：每個部位是一顆橢球的經緯網格，顏色由「球面方向 → 顏色」的花紋函數決定（建構時算一次），每格做座標轉換、剔除、排序、著色。

```python
room = Room()                                  # 牆、踢腳板、地板（牆腳跟著相機算）
B = Bunny(room=room)                           # 自帶 updater：呼吸、鼻子一陣一陣地抽
scene.add(room, B)
scene.play(B.blink.animate.set_value(1), rate_func=there_and_back, run_time=0.24)
scene.play(B.cam_yaw.animate.set_value(0.85), run_time=2)       # 繞過去看有多圓
scene.play(B.squash.animate.set_value(0.55), run_time=0.35)     # 蹲扁（hop 是離地高度）
```

- 部位：身體、頭、兩隻耳朵（往後躺，`ears` 抬起）、兩隻前腳、兩顆眼睛（`blink` 壓扁）、兩個反光點、鼻子；嘴是貼在頭表面的三條線。
- 埋在別的部位裡的面不畫（頭埋進身體的半邊、眼睛鼻子埋進頭的半邊），其餘背面剔除後由遠到近畫。
- 平滑邊緣：花紋是有號場（`body_field`、`head_field`，> 0 灰），被等高線穿過的面用 `split_quad` 切成兩塊；部分埋進別的部位的面用 `clip_outside` 沿交界裁掉；倒影用一半密度的網格（`mirror_detail=0.5`）。
- 地板倒影：世界座標 y → −y 再畫一次，顏色往地板色混、越往下越淡；另有接觸陰影（跳起來變小變淡）。
- 蝙蝠耳朵：`Bunny(ears="bat")` 把兔耳換成蝙蝠的耳朵（`swivel` 是兩耳自動左右轉的幅度倍數，0 不轉）。每隻耳朵是一片很薄的封閉殼（`bat_ear_points`：耳根寬、外側邊比內側寬、耳根外側有缺口、耳尖尖而往外往後彎、內側沿邊緣往前捲成凹的），法向量由面直接算；花紋 `bat_field`：內側是淡粉灰的膜（`membrane`）、外側和邊緣灰（`batear`）；膜上 6 條橫紋是線段（只畫落在看得到的面上的段）；耳孔前面有一片小耳屏（tragus）。`ears` 追蹤器讓耳朵豎直、朝前。座標架見 `bat_frame`。
- `check()`：蝙蝠耳朵（膜在內側正中、邊緣灰、左右耳互為鏡像、耳尖高出頭）、經緯網格、花紋左右對稱、鼻樑白、眼罩灰、下巴白、後腦灰、頭的前面突出身體（`python -m combkit.draw.bunny`）。純幾何與配色，SageMath 沒有對應的函數（不需 Sage 對照）。

短片（720p，`BunnyBall`、蝙蝠耳朵版 `BatBunny`）在 `manim\projects\art\bunny`；範例 `ex165`。

### 4.2z79 `combkit.draw.manta`（ManimGL）

會拍翅的魟魚。這台的 ManimGL（wgpu）碰到 `Surface`、`Sphere` 就出錯，所以網格、投影、排序、著色全部用 numpy 自己算，畫成一片片 2D 多邊形（畫家演算法）。
網格與拍翅公式改寫自 Noniv/abyssal-garden（MIT 授權）的 `world.js meshManta` 與 `shaders.js vsManta`。

```python
sea = Seawater()                                       # 背景：漸層圖、光束、往上漂的粒子（Group）
M = Manta(size=2.7, center=(0, 0.35), heading=1.05, cam_yaw=0, cam_pitch=0.55)
scene.add(sea, M)                                      # 兩個都自帶 updater，時間自己走
scene.play(M.cam_yaw.animate.set_value(-1.15), run_time=4)     # 相機繞到側面
M.add_driver(lambda m: m.bank.set_value(0.1 * np.sin(0.55 * m.t.get_value())))   # 輕輕側傾
```

- 網格：翼展 u ∈ [−1, 1] 切 `nu`+1 個斷面（預設 40），每圈 `m` 個點（預設 12）；模型座標翼展沿 x、上 +y、鼻 +z。
- 拍翅：`flap_dy(u, t) = 0.36·|u|^1.6·sin(ωt − 1.2|u|) − 0.1·sin(ωt)`，整圈一起移動；尾巴左右擺、兩片頭鰭跟著小幅擺。
- 著色：上背深色、肩上淺斑、腹面白、腹面翼緣深色；光從上方來，腹面另加由下往上的散射光；遠處混進水色。
- 可動的 tracker：`heading`、`pitch`、`bank`（姿態）、`px`、`py`、`pz`（世界位置）、`cam_yaw`、`cam_pitch`（相機）、`cx`、`cy`（畫面中心）、`grow`、`amp`（拍翅幅度倍數）、`speed`（時間倍速）、`t`（`auto=False` 時自己推）。
- `check()`：網格左右對稱、中間最厚翼尖最薄、翼尖擺幅 0.36、翼尖比 u = 0.5 晚 1.2·0.5/ω、上背的法向量朝外（`python -m combkit.draw.manta`）。純幾何，SageMath 沒有對應的函數（不需 Sage 對照）。

14 秒短片（720p）在 `manim\projects\art\manta`；範例 `ex163`。

### 4.2z80 `combkit.font_forms` 與 `combkit.draw.font_art`（fontart，新字型測試）

使用者 2026-11-16 安裝的三套 SIL OFL 字型做的 10 張 4K 測試桌布（`manim\projects\art\fontart`）：七種字重、月版與丹版、直排的〈登鸛雀樓〉、卡塔蘭數、
π 的對數螺旋、注音符號輪、巴斯卡三角的奇偶、Fira Math 符號牆、「龍」的七層輪廓、字型樣本。

- 字型：源樣明體 `GenYoMin2-<字重>.ttc`、源起明體 `GenKiMin2-<字重>.ttc`（字重 EL L R M SB B H；每個 ttc 有 4 個字面 0 TW 月版、1 TC 丹版、2 JP、3 PJP）、
  Fira Math 0.3.4 `FiraMath-Regular.otf`。字型檔不隨 combkit 散布，要先安裝到 `%LOCALAPPDATA%\Microsoft\Windows\Fonts`（`font_forms.FONT_DIR`）。
- 為什麼要 `glyph`：Pango（ManimGL 的 `Text`）會把 EL（usWeightClass 250）退成 L，matplotlib 也只讀得到 ttc 的第一個字面；`glyph` 用 fontTools 讀輪廓，
  任何字重、任何字面都拿得到。`Text(font="GenYoMin2 TC")` 這類 Pango 寫法仍可用在多字的說明。
- `ftex`：`Tex(..., template="empty_ctex", additional_preamble=r"\usepackage{amsmath}\usepackage{unicode-math}\setmathfont{Fira Math}")`。
- `font_forms`：`font_path`、`glyph_outline`、`has_glyph`、`weight_class`、`ink_fraction`、`glyph_diff`（兩個字面的點陣差）、`pi_digits`（mpmath）、
  `catalan`、`dyck_paths`、`pascal_rows`、`BOPOMOFO`（37 個）、`MOON_CINNABAR`（月版、丹版差最多的 24 個常用字）、`fonts_installed`。
- `check()`：字重的 usWeightClass 與墨量嚴格遞增、24 個字兩版真的不同而「永」相同、注音 37 個都有字形；π 的前 1000 位、C_0..C_30、巴斯卡三角前 32 列和
  SageMath 對照（`sage_check/font_forms_sage.json`），Lucas 定理另外核對奇偶。沒裝字型的電腦只驗數學（`python -m combkit.font_forms`）。
- 第二批（11–17，1.175.0）：字集覆蓋、源起明體的斷筆、直排標點、台羅與白話字、日文比例寬與韓文、Fira Math 進階排版、4K 字級階梯。新增：
  `font_art.glyph(..., gname=)`（直接給字形名稱）、`vglyph`（GSUB 'vert' 直排字形）、`ftex_cjk`（Fira Math 公式裡用 xeCJK 排源樣明體）、`image_mob`；
  `font_forms.BLOCKS`、`coverage`、`block_chars`、`vert_map`、`vert_name`、`run_advance`、`diff_rgba`（兩個字面的差異點陣）、`glyph_outline_name`。
  `check()` 加驗：韓文 2350 個、方音符號 28 個、Ext H 只有 2 個；11 個括號類標點有直排字形，置中的，。、；：！？沒有（台灣寫法不需要）；
  PJP 的伊呂波比 JP 窄（21.53 對 23 em）；源起與源樣差最多的「既污銬嗨」在 1000 px 差 2000 像素以上，「永」幾乎相同；台羅、白話字的附加符號都有字形。
- 第三批（1.226.0，2026-11-30）：宙黑體 Zev Hei TC，可變字型，SIL OFL 1.1。
  - 兩個檔：N 版完全拔腳、F 版保留底腳。三個軸：wght 200–900、wdth 75–125、IDSP 0–500。
  - **`font_forms` 新增：**
    - `zev_path`、`zev_installed`。
    - `zev_subset_path`：子集化成 `ZEV_TEXT`＋`ZEV_COMMON`＋`ZEV_LATIN`＋抽樣字，快取在 `combkit/cache/`。這台的 fontTools 4.25 不能直接指定軸的位置，所以要先子集化。
    - `zev_font(v, wght, wdth, idsp)`：varLib.instancer 取出的實例。
    - `zev_outline`：用 skia-pathops 把重疊的輪廓聯集，否則可變字型的重疊處會被填成洞。
    - `zev_advance`、`zev_run_advance`。
    - `zev_bitmap`、`zev_ink`：PIL 的 `set_variation_by_axes`。
    - `zev_nf_diff`、`zev_nf_ranking`、`zev_nf_rgba`、`zev_check`。
  - **`font_art` 新增：**
    - `zglyph`、`zrow`：全形空白算 1 em；`run_width` 是整行的前進寬。
    - `zt`：Pango `font="ZevHeiTC-N"`。
    - `ZevPlate`：標題全用宙黑體；`caption(ink=...)` 可換說明文字的顏色。
  - **`zev_check()` 驗了：**
    - 三個軸與 96 個具名實例。
    - 漢字前進寬恰好 = wdth/100 + IDSP/1000 em。
    - 字重越重墨越多：「永」9.89% → 43.88%（1.230.0 修正前畫布裁掉字的底部，是 8.85% → 39.32%）。
    - 拉丁字 N、F 相同；CJK 20992、韓文 11172、共 46847 字。
  - 範例 `ex199`。
- 第四批（1.226.0，2026-11-30）：用宙黑體當記號，畫 combkit 模組算出來的 12 張圖（Lévy、Ising、Pascal mod 5、Fibonacci 字、Apollonius、Ulam、Chladni、Aztec、8 字三體、鉤長、Butcher 樹、沙堆）。
  - **`font_art.ZevCanvas`：** 鋪滿畫面的 3840×2160 RGBA 點陣。`text(s, x, y, h, color, alpha, wght, wdth, idsp, angle)` 用 PIL 直接設定可變字型的三個軸，任何字都行；`shapes(fn, alpha)` 畫線與多邊形（2 倍超取樣）；`mob(name)` 變成 ImageMobject。
  - 範例 `ex201`。

### 4.2z82 `combkit.back_forms` 與 `combkit.draw.back_art`（backroomart，後室桌布）

使用者 2026-11-16 要的 6 張 4K「純文字和程式」後室桌布（`manim\projects\art\backroomart`），Level 0、11、37 各兩張，
設定出自 Backrooms Wiki 中文站（CC BY-SA）：Level 0 的字構成的透視走廊（牆「嗡」、地毯「濕」、天花板「□」與「光」）、會繞回來的平面圖；
Level 11 越往右越不一致的天際線、被不均勻引力扭曲的街區；Level 37 的瓷磚與水波、以墨量排序的字元灰階畫出的深水區。

- `back_forms`（純 Python＋numpy）：`divide`（遞迴切分；`through_row` 那一列的直牆一律留門）、`plan_chars`（牆 → 方框字元，端點用半段 ╴╵╶╷）、
  `cell_graph`（外框沒有牆，左右上下接回來）、`components`、`room_ids`、`skyline`、`lens`（引力位移與放大率 1/|det J|，解析 Jacobian）、
  `ripples`、`ink_order`（依字的墨量排序，用 `font_forms` 的點陣）。
- `check()`：房間剛好鋪滿格子、穿越列沒有直牆、房間編號不重複、方框字元和四個方向的牆一致、`lens` 的 Jacobian 和數值微分一致、
  波紋在 r = 2π/k 的值；第 2 張平面圖的格子圖（1078 點、1750 邊）連通、環數 673 和 SageMath 對照（`sage_check/back_forms_sage.json`，
  `Graph.connected_components`）（`python -m combkit.back_forms`，不需要字型）。
- 經驗：4K 上方框字元用 H 字重（R 的線只有 em 的 4%，960 預覽會斷成虛線）；大量的字（3000–6000 個）每個都是一個 VMobject，4K 一張約 5–25 秒（960 預覽反而要 20–60 秒，時間花在建構物件）。
- GIF（1.178.0）：`combkit.back_gif` 用 Pillow 畫同樣的字（每格 0.3–0.5 秒；ManimGL 每格要重建幾千個物件太慢），三段的運動週期都正好 5 秒：Level 0 走廊每 5 秒前進一個燈距（排列以 7 排為週期）、Level 11 四個質量繞小圓、Level 37 波紋相位走 2π。GIF 用單色底（256 色畫漸層會有色階）。`python -m combkit.back_gif --check`（沒裝字型時跳過）。
- 第二批（1.179.0）：Level 1、2、4、6、7、10 各一張 4K、各一段 GIF。`back_forms` 加 `pipe_mask`（起點偏北、隨機轉彎的管線，`check()` 驗每段兩端對得上、北邊比較密）、`DBL`（雙線方框字元）與調色盤 BR_GARAGE、BR_PIPE、BR_OFFICE、BR_DARK、BR_ABYSS、BR_WHEAT；`back_art` 加 `stamp_rot`（字的方向表示重力等）；`back_gif` 共 9 段，`put_rot` 用快取的旋轉遮罩貼字。`python -m combkit.back_gif` 不帶參數只做檢查（1.178.0 的版本會產生 GIF：自我測試逐一 `python -m` 時曾在 combkit 裡寫出 `wallpapers/`）。
- 第三批（1.184.0）：`combkit.back_more` 畫 Level 3、5、8、9、12、13、14、15、16、17、18、19 各兩張 4K 與一段 GIF。每個畫面是一個 f(cv, t)：桌布是 t = 0 畫在 3840×2160 漸層底，GIF 是同一個函式在 1280×720 單色底畫 100 格。注意 Pillow 9.4 的 `ImageDraw.text()` 畫在 RGB 圖上會忽略 fill 的透明度（`back_gif` 前 9 段 GIF 沒旋轉的字因此都是不透明的），`Canvas.put` 改成先畫遮罩再貼。`check()`：每段 GIF t = 0 與 t = 1 逐像素相同、24 張用到的字都在源樣明體裡、`boundary_loops` 的邊數與度數、`braid_maze` 的邊數與環；迷宮與邊界圖的點數、邊數、連通分量、環數、Euler 性和 SageMath 的 `Graph` 對照（`sage_check/back_more_sage.json`）。`python -m combkit.back_more` 只做檢查；產生檔案要給 `make_gif(level, out_dir=...)`。
- Level 0–9 合成影片（1.188.0）：`combkit.back_film`。
  - **畫面：** 每個 level 的 GIF 函式先畫在 1600×900，再由攝影機（關鍵格、smootherstep、對數縮放）裁到 1280×720。
  - **轉場：** 9 種，`TR_FN`：noclip、descend、glitch、burn、door、lightsout、flood、sink、iris。
  - **時間表：** 對齊兩首 80 BPM 背景音樂的小節線（`bar(k)`）。循環拉長成 6 秒（2 小節），相位讓事件落在拍點上；不要事件的那幾圈傳 `t + 1`。
  - **音效：** `event_times(level, 事件)` 逐格掃出事件時刻，`build_mix()` 照它放音效（numpy 混音、等功率聲道、ebur128 正規化到 −16 LUFS）。
  - **檢查：** `python -m combkit.back_film` 只檢查時間表，斷言以下幾件事：
    - 小節線落在整數格。
    - 事件＝預定拍點。
    - 燈管音效的起音和表一致。
  - **出片：** 要給 `render_video()`、`make_audio()`、`mux()`。輸出在模組旁的 `..\video\`，在 combkit 裡跑會寫到 combkit 底下，請在 backroomart 用。
- 通用零件（1.190.0）：`combkit.film_kit`。`back_film` 只留後室專用的部分（關卡表、場景、事件旗標、每個轉場接哪兩關、音效編排），其餘都呼叫 `film_kit`；拆開前後重算 61 格 720p、12 格 4K、兩軌混音、音效表與字幕，逐位元相同。
  - **轉場的介面：** 進度 `p` 0 → 1；要「那一格的另一關」時傳 callable（`door`、`lights_out` 只在用到時才算）；`portal_zoom` 傳 `view_a(z)`、`view_b(z)`（不同縮放下的畫面）。
  - **範例：** `ex171_film_kit.py`：10 張程序畫的卡用 9 種轉場接起來，120 BPM 的拍點喀聲、轉場的咻聲、結尾 `hard_cut`，720p 60 秒（`--sheet` 只出接觸表）。
- 同步：`python tools/sync_from_backroomart.py`。範例 `ex166`。

### 4.2z83 `combkit.sil_text` 與 `combkit.sil_gif`（bandsilart，團員的文字剪影）

MyGO!!!!!／Ave Mujica 十位團員 24 套立繪（`manim\projects\art\bandsilart`，2026-11-16）：
- 24 張 4K 文字剪影＋邊緣，以及 72 段 5 秒 GIF（三版 × 24）。
- 剪影 PNG 由 workspy813 的「AM論文建議」工作階段產生（`huma\off\立繪\make_silhouette.py`）。
- 關鍵字是同一工作階段從原作資料整理的種子詞（動畫台詞、pixiv、訪談、PV，不含二創語料），複製成 `data/bandsil_keywords.json`。每組前面加團員本名，低信心的詞不放進畫面。

說明：
- 調色盤用 `draw/bang_dream_pal` 的 BD_<角色>_CASUAL／STAGE（讀 `data/palettes.json`，不需要 manimlib）。
- `check()`：24 套、十人齊全、關鍵字都有字形、調色盤對比 ≥ 3:1；方塊測試的格數與周長；`sil_gif` 三版 t = 0 與 t = 1 逐像素相同。
- 剪影素材和字型不隨 combkit 散布，沒有時 `check()` 略過。
- 指令列預設輸出到 `combkit/wallpapers/`，在 combkit 裡請改用 `plate(member, outfit, path, out)`／`make` 自己給路徑。
- `sil_bare`：去背版 GIF（透明背景、畫布只框住人物、格子 10 px、關鍵字讀 `data/bandsil_keywords_x2.json`）。GIF 沒有半透明，所以「淡」用把顏色往深底色調暗表示；寫檔前先去掉預乘，邊緣不發黑；`check()` 一樣驗三版首尾相同。
- 同步：`python tools/sync_from_bandsilart.py`。

### 4.2z84 `combkit.apostol_forms` 與 `combkit.draw.apostol_art`（apostolart，Apostol 第 2 章的 10 張 4K 桌布）

使用者 2026-11-17 在 apostol_ma 第 2 章完成後要的 10 張 4K 平面作品（`manim\projects\art\apostolart`），依章節順序：遺傳有限集合（Ackermann 編號 0–31，Kuratowski 對）、
{1,…,5} 的 52 個等價關係、{1,2,3} 到自己的 27 個函數、y = x³ − a x 和它的逆關係、五個全等橢圓的 Venn 圖、𝒫({1,…,6}) 的 Hasse 圖、
Sacks 螺線上依最小質因數拆成互斥的層（定理 2.23 的手法）、ℤ⁺×ℤ⁺ 的蛇形編號、高度 ≤ 11 的代數數（定理 2.20）、√k 的對角線表（定理 2.17）。

- `apostol_forms`（純 Python＋numpy、scipy）：`ack_decode`／`ack_encode`／`ack_depth`、`kur_code`、`KUR`、`set_partitions`、`equiv_matrix`、`maps`、
  `MIRROR_A`、`mirror_points`（交點的公式解）、`VENN5`、`venn5_codes`、`venn5_ellipse`、`venn5_regions`、`hasse6`（6 個向量的和；長度 1, 1.1, 1.3, 1.3, 1.1, 1 才不會有頂點重合）、
  `spf`、`sacks`、`layers`、`polys_of_height`（Apostol 的高度 n + Σ|a_k|）、`alg_roots`、`new_real_counts`、`sqrt_digits`、`loom_rows`、`loom_y`、`snake`、`snake_inv`。
- `check()`：每一項都有第二種算法（V_k 逐層冪集、暴力數可遞關係、9 次多項式的根數、暴力列舉多項式、mpmath 開方、兩種解析度下 32 個碼都出現），
  並讀 `sage_check/apostol_forms_sage.json`（SageMath 10.9：SetPartitions、FiniteSetMaps、AA 裡的根、posets.BooleanLattice、prime_divisors、IntegerVectors、euler_phi、RealField，11 項）（`python -m combkit.apostol_forms`，約 3 秒）。
- 經驗：五個全等橢圓（5 次旋轉對稱）的 Venn 圖，「每塊連通」用像素驗不出來——連通塊數隨格點解析度變（900、2400、3200 結果不同），五輪參數搜尋都找不到穩定的；`check()` 只斷言 32 個碼都出現（900 與 2400 兩種格點），05 張改出 v2 收回「each one connected」。
- 同步：`python tools/sync_from_apostolart.py`。範例 `ex168`。

### 4.2z85 `combkit.topo_forms`（apostolart 第二批，Apostol 第 3 章的 10 張 4K 桌布）

同一天在 apostol_ma 第 3 章（點集拓撲）之後加的第二批 10 張（`manim\projects\art\apostolart`，編號 11–20）：ℓᵖ 單位球族（p = 1/2 … ∞，p < 1 不是範數）、
胖 Cantor 集補集的成分區間（定理 3.11）、P = {(1/m, 1/n)} 的導集逐層、{nα mod 1} 的三間隔圓環、Bolzano–Weierstrass 的四分法、Cantor 塵與 Cantor 交集定理、
Lindelöf 的有理球、(0,1) 沒有有限子覆蓋 vs [0,1] 的 7 個區間、六種度量的球、3 進度量的球。

- `topo_forms`（純 Python＋numpy、mpmath）：`LP_P`、`lp_outline`、`lp_area`（4Γ(1+1/p)²/Γ(1+2/p)）、`lp_area_num`、`lp_e1e2`；`svc_remaining`、`svc_components`、`simplest_between`；
  `harm_isolation`、`harm_isolation_formula`；`orbit_gaps`、`gap_exponents`（每段都是 αʲ）、`orbit_ngaps`；`bw_points`、`bw_track`；`cantor_bars`、`cantor_squares`、`base3`；
  `lindelof_balls`、`lindelof_counts`、`lin_margin`、`lin_covered`；`union_cover`、`greedy_subcover`、`min_subcover`、`covers_closed`、`HB_COVER`；
  `metric_dist`（l2、l1、linf、ell、sncf（法國鐵路）、discrete）、`ball_area`、`ball_area_grid`；`vp`、`padic_dist`、`padic_pos`、`padic_discs`。
- `check()`：每一項都有第二種算法（mpmath 積分、暴力最近距離、mpmath 50 位間隔、mpmath 30 位逐點數、純 Python 整數分桶、BFS 最少覆蓋、格點面積、強三角不等式暴力），
  並讀 `sage_check/topo_forms_sage.json`（SageMath 10.9：gamma、RealSet、RealIntervalField.simplest_rational、RealField、QQ、integrate、Qp(3)、valuation，15 項）（`python -m combkit.topo_forms`，約 40 秒）。
- 畫法（`draw/apostol_art.py` 檔尾新增）：`semi_arch`（區間上的拱門）、`band_image`（距離圖分層塗色，給 `paths(base=)`）、調色盤 TOPO_TEAL、TOPO_LINEN。
- 經驗：樣板載入 tipa，`\|` 會讓公式默默編譯失敗（拿到上一個公式），範數一律寫 `\lVert … \rVert`。
- 同步：`python tools/sync_from_apostolart.py`。範例 `ex170`。

### 4.2z87 `combkit.limit_forms`（apostolart 第三批，Apostol 第 4 章的 10 張 4K 桌布）

apostol_ma 第 4 章（極限與連續）之後加的第三批 10 張（`manim\projects\art\apostolart`，編號 21–30）：√2 的 Pell 漸近分數逐列放大（ℚ 的洞）、$x^2$ 在 2 的 ε–δ 盒子套疊、沿直線的極限（$\frac{xy}{x^2+y^2}$ 與習題 4.11(b)）、Thomae 函數（習題 4.16）、$\lvert z^2-1\rvert$ 的逆像分層、$e^{2\pi ix}$ 把 $[0,1)$ 捲成圓、介值定理的水平線、拓撲學家的正弦曲線（照書上圖 4.5 用水平線段）、習題 4.68(b) 與 $\cos x$ 的蛛網圖、可數跳躍的遞增函數。

- `limit_forms`（純 Python＋numpy、mpmath）：`pell`、`ratios`、`cauchy_N`、`sqrt2_ticks`；`best_delta`、`rule_delta`；`f_xy`、`line_limit`、`f_411b`；`thomae_points`、`count_above`、`qmin_near`；`cassini`、`band_components`、`cassini_oval`、`cassini_ball_image`；`wrap_arc`、`circ_gap`；`p27`、`crossings`、`last_crossing`；`sine_zeros`、`sine_length`；`newton_iter`、`cos_iter`、`DOTTIE`、`cos_steps`。
- `check()`：每一項都有第二種算法，並讀 `sage_check/limit_forms_sage.json`（SageMath 10.9，19 項）（`python -m combkit.limit_forms`）。
- 畫法（`draw/apostol_art.py` 檔尾新增）：`cobweb_path`、`ramp_items`（折線沿色帶漸變）、`level_image`（函數值分層塗色，給 `paths(base=)`）、調色盤 LIMIT_INK、LIMIT_PAPER。
- 同步：`python tools/sync_from_apostolart.py`。範例 `ex176`。

### 4.2z88 `combkit.deriv_forms`（apostolart 第四批，Apostol 第 5 章的 10 張 4K 桌布）

apostol_ma 第 5 章（導數）之後加的第四批 10 張（`manim\projects\art\apostolart`，編號 31–40）：$x^3$ 的割線收斂到切線與定理 5.2 的 $f^*$、四個函數在原點放大（$x^2$、$\lvert x\rvert$、$x^{1/3}$、$x\sin\frac1x$）、$x^2\sin\frac1x$ 的導數不連續但有介值性（習題 5.5(c)、定理 5.16）、Takagi 函數（書外）、Rolle 的根夾根、均值定理的 $\theta$、習題 5.12 的尖點與習題 5.13 的中點、$\log(1+x)$ 的 Taylor 多項式與 Lagrange 界、向量值函數沒有均值定理（圓與擺線的速度圖）、Cauchy–Riemann 必要不充分（$z^2$ 的保角網格；書上例子的差商是一個圓）。

- `deriv_forms`（純 Python＋numpy、scipy、mpmath）：`sec31`、`fstar31`；`gap_sq`、`gap_cbrt`、`xsin_peaks`；`h33`、`dh33`、`level_solutions`；`takagi`、`takagi_q`、`takagi_dyadic`；`poly35`、`dpoly`、`droots35`；`theta`；`f512`、`g512`、`T_CUSP`、`cusp37`；`log_taylor`、`log_err`、`log_bound`；`circle_v`、`cycloid`、`cycloid_v`、`mean_velocity`；`ex_u`、`ex_v`、`ex_quot`、`QUOT_CENTER`、`QUOT_RADIUS`、`quot_abs_range`。
- `check()`：每一項都有第二種算法，並讀 `sage_check/deriv_forms_sage.json`（SageMath 10.9，19 項）（`python -m combkit.deriv_forms`）。
- 畫法（`draw/apostol_art.py` 檔尾新增）：`clip_rect`（折線留下矩形裡的各段）、`seg_in_box`（過一點、給定斜率的直線在框裡的那段）、調色盤 DERIV_DUSK、DERIV_CREAM。
- 同步：`python tools/sync_from_apostolart.py`。範例 `ex177`。

### 4.2z89 `combkit.bv_forms`（apostolart 第五批，Apostol 第 6 章的 10 張 4K 桌布）

apostol_ma 第 6 章（有界變差函數與可求長曲線）之後加的第五批 10 張（`manim\projects\art\apostolart`，編號 41–50）：每個二進分數 $k/2^j$ 跳 $3^{-j}$ 的遞增函數（跳躍平移到 $y$ 軸互不重疊，定理 6.1、6.2）、$T_6$ 在 $[-\frac9{10},1]$ 的二分分割和只升不降、$x\cos\frac{\pi}{2x}$ 的調和數與 $x^2\cos\frac1x$ 的 $V\approx0.9312$（§6.3 例 1、2）、$\sin x+\frac12\sin3x=V-D$ 與正負變差（定理 6.12、6.13、習題 6.7）、可加性與 $V$ 跟著 $f$ 跳（定理 6.11、6.14）、五尖點內擺線的內接折線逼近 $L=32$（定義 6.16、定理 6.17）、Koch 雪花不可求長、心臟線的弧長參數（定理 6.19、習題 6.9）、斜率 $\pm3$ 的雙錐（定理 6.6）、同一個寬度的四個區域對稱化成同一個 $S_0$（習題 6.10）。

- `bv_forms`（純 Python＋numpy、scipy；借用 `bounded_variation` 的 `xcos`、`x2cos`、`H`、`x2cos_variation`）：`J41`、`f41`、`f41_left`、`dyadics41`、`jump41`、`s41_count`、`graph41`；`T6`、`part42`、`sigma42`、`V42`；`harm43`、`X2COS_V`、`x2cos_V_from`；`f44`、`V44`、`D44`、`p44`、`n44`、`V44_TOTAL`；`f45`、`f45_left`、`V45`、`V45_left`；`hypo46`、`poly46`、`L46`、`VX46`、`VY46`；`koch47`、`LEN47`；`card48`、`s48`、`s48_inv`、`T_EQ48`、`T_ARC48`；`f49`、`df49`、`V49`、`sigma49`；`MIDS50`、`shape50`、`perim50`、`PERIM0`。
- `check()`：每一項都有第二種算法，並讀 `sage_check/bv_forms_sage.json`（SageMath 10.9，20 項；Sage 沒有總變差函數，用 `numerical_integral` 或零點切開的精確和）（`python -m combkit.bv_forms`）。
- 畫法（`draw/apostol_art.py` 檔尾新增）：`rect`、`bow_tie`（雙錐）、`polyline_len`、調色盤 BV_SLATE、BV_SAND。
- 同步：`python tools/sync_from_apostolart.py`。範例 `ex180`。

### 4.2z86 `combkit.attractor3d`（Python＋numpy／scipy，Halvorsen 與 Thomas 吸引子的發光 GIF）

不需要 ManimGL：點雲直接變成影像。`SYSTEMS`（`halvorsen` a = 1.4、`thomas` b = 0.208186，各帶 `f`、`jac`、步長、起點；`f(X, **p)` 接受任何 (..., 3) 陣列）、`rk4`／`rk4_step`（整批粒子一起走）、`on_attractor`（先走過暫態）、`cloud`（(M, 3) 點雲）、`lyapunov`（Benettin–QR，切向量與狀態同一個 RK4；`per=True` 回傳每條軌道的譜）、`symmetrize`（補上 (x,y,z) → (y,z,x) 的兩個像：繞 (1,1,1) 轉 120° 恰好是這個置換，所以旋轉動畫首尾逐像素相接；Thomas 另可加 −P）、`rot`、`Camera(axis, tilt, phi, side, roll)`（物體繞 axis 轉 phi，視線傾 tilt）、`render`（加權 `bincount` 直方圖、超取樣、1 − e^{−g·acc/ref} 色調、兩層高斯光暈、景深淡出；固定 `ref` 讓逐格亮度一致）、`speed_t`（顏色依速度 |f|，在置換下不變）、`palette`（ember、ice、aurora）、`background`、`screen`（螢幕混合）、`to_gif`（取幾格建全域調色盤＋Floyd–Steinberg）、`to_gif_small`（同格數縮到 < 5 MB）。
`check()`：Jacobian = 中央差分、f(σX) = σf(X)、散度 = −3a／−3b、原點特徵值 (−a−8, 4−a, 4−a)、Thomas 對 X → −X 對稱、symmetrize 後 phi 與 phi + 120° 的投影相同、Lyapunov 和 = 散度（Halvorsen λ ≈ (0.68, 0, −4.87)；Thomas b = 0.18 λ ≈ (0.042, 0, −0.58)；b = 0.208186 只有 λ₁ ≈ 0.01，b = 0.15 落在週期窗口）（`python -m combkit.attractor3d`，約 40 秒）。
範例 `ex172`；完整的 5 段 GIF（兩個吸引子的 120° 旋轉、半徑 0.001 的點群散開與 log 擴散 vs e^{λ₁t}、Thomas 的 b 掃描與 λ₁(b)）在 `C:\MyFortran\math_proj\attractors`（`make_attractor_gifs.py`）。
理論（1.200.0 起，對應 `attractors_note.tex`）：`circ_eigs`（循環矩陣特徵值 c0 + c1ω^k + c2ω^{2k}）、`equilibria`（隨機起點 fsolve＋去重；Thomas 預設在吸收立方體 [−1/b, 1/b]³ 裡找）、`halvorsen_diag`（對角線平衡點 s* = −(a+8) 與兩組特徵值、平板界 −3(a+8) ≤ x+y+z ≤ 0）、`thomas_hopf`（tan s = −s/2 ⇒ b_H = 0.328990）、`kaplan_yorke`、`thomas_scan`（一整批 b 同時 RK4：x 的局部極大值＝分岔圖、λ1(b)）。`check()` 另外斷言 Halvorsen 2 個平衡點、Thomas b = 0.5／0.3 有 3／15 個、Hopf 處特徵值實部 0、λ1(0.18) > 0 > λ1(0.35)。

### 4.2z90 `combkit.lever_spring`（Python＋numpy／scipy，槓桿＋彈簧的精確非線性模型與理論）

槓桿繞 O 轉，掛點 P = (x cosθ, x sinθ) 走圓周，彈簧另一端固定在 Q = (x, −H)，不做小角度近似：ℓ² = x² + R² − 2xR cos(θ − θ_b)、V = ½k(ℓ − ℓ0)² + τg sinθ。`Lever(I, x, k, H, tau_g)`（`ell`、`dell`、`V`、`dV`、`rhs`、`torque_vector`（r × F 獨立檢查）、`simulate`（DOP853）、`turning_points`、`period`（θ = c + r sin u 去端點奇異，端點用極限值）、`landmarks`（θ*、θ_b、θ_top、ℓmin、ℓmax、R））；`V_gen`／`dV_gen`／`d2ell`（任意 ℓ0、τg）；τg = 0 的隱藏結構：`theta_min_closed`（ℓ(θ_min) = 2ℓ0 − ℓ(θ0) 的封閉式）、`period_ell`／`genus2_roots`（週期 = genus-2 超橢圓曲線 y² = (ℓ² − ℓmin²)(ℓmax² − ℓ²)(A² − (ℓ − ℓ0)²) 上 ℓ dℓ/y 的週期）、`crit_amplitude`（越過位壘的 θ_c）、`saddle_rate`（λ_s = √(k(ℓ0 − ℓmin)xR/(Iℓmin))，週期 ≈ −ln ΔE/λ_s）；`bifurcation_set`（V' = V'' = 0 對 (ℓ0, τg) 線性 ⇒ 以 θ 為參數的封閉式）、`cusps`、`n_equilibria`（可整批）；`homoclinic`、`melnikov_Fc`（θ'' = −V' − γθ' + F cos Ωt 的 F_c = γK/|∫θ̇ sin Ωt|）、`forced_lyap`（一整批 F 的 RK4＋變分方程 → λ1 與 Poincaré 截面）。
`check()`：ℓ = |PQ|、導數 = 差分、−V' = r × F、V''(0) = kx²（線性頻率與 H、τg 無關）、週期 = 數值積分；OQ 對稱軸、θ_min 封閉式、ℓ 積分 = θ 積分、θ⁴ 係數 x²/(8H)、T/T_lin ≈ 1 + θ0²/4、H → ∞ 的 (2/π)K(sin²θ0)、不對稱 x(1−cosθ0)²/(H cosθ0)；週期對 −ln ΔE 的斜率 = 1/λ_s；分岔集合上 V' = V'' = 0、H/x = 2 的尖點 (ℓmin, 0)、(ℓmax, 0)、(1.25, −1.25)；H/x = 1 的 K = 1.177019、F_c(γ = 0.05, Ω = 0.8) = 0.02843、λ1(F_c/2) = −γ/2、λ1(0.13) ≈ 0.09（`python -m combkit.lever_spring`，約 40 秒）。
範例 `ex181`；GIF、理論筆記 `lever_note.tex/.pdf`（genus 2、尖點突變、Melnikov）在 `C:\MyFortran\math_proj\lever_spring`。

### 4.2z61 `combkit.draw.hachimen`（ManimGL）

這套計畫自己的吉祥物「八面君」（原創角色；3Blue1Brown 的 Pi 生物不在 manim 函式庫裡）。身體是 permart 的排列多面體 Π₄（`perm_forms.solid()`：24 頂點、36 稜、14 面，已和 SageMath 對照），六邊形面用調色盤的 `c[0]`、正方形面用 `c[1]`，依朝向分階加深（`perm_art.shade`）；眼睛、嘴、臉頰、腳是永遠朝向觀者的平面部件。

```python
H = Hachimen("RW_CORAL", size=2.0, center=(-2.4, -0.5))     # 任何 art_kit.PAL 的調色盤
scene.add(H)                                                   # 自帶 updater
scene.play(H.blink.animate.set_value(1), rate_func=there_and_back, run_time=0.3)
H.add_driver(lambda h: (h.lx.set_value(orb.get_x()), h.ly.set_value(orb.get_y())))   # 眼睛跟著光球
```

可動的 tracker：`yaw`、`pitch`（轉身）、`cx`、`cy`（位置）、`grow`（冒出來）、`squash`（蹲下／拉長）、`blink`（1 閉眼、< 0 睜大）、`lx`、`ly`（看哪裡）、`smile`（−1…1）、`mouth`（0…1）、`cheek`（臉紅）。嘴與瞳孔的顏色和身體對比不到 3:1 時自動加深。`bubble(text, at, pal)` 是對話泡泡，`ease_out_back` 是冒出來用的速率函數。`check()`：f-向量 (24, 36, 14)、6 正方形＋8 六邊形、任意轉角都看得到 3–7 個面（`python -m combkit.draw.hachimen`）。
三支 5 秒短片（Hello／Look／Spin，RW_CORAL／RW_SIGNAL／RW_SKY，720p）在 `manim\projects\art\hachimen`；範例 `ex143`。

### Pulsating Active Matter（pulsating_am 專案，1.193.0；字幕檔 1.196.0；英文字幕 1.197.0）

Zhang & Fodor, *Pulsating Active Matter*, PRL 131, 238302 (2023) 的八幕動畫（P01–P08）用的模組，由 `tools/sync_from_pulsating_am.py` 從 `pulsating_am\codes\utils\` 同步（只改 import 與數據位置）。數據與快取的位置讀環境變數 `PAM_DATA`（預設 `manim\projects\pulsating_am\codes\data`）。

- 數學 `combkit.pulsating`（原檔 `pam.py`；numpy＋numba）：`Params`／`params(ρ0, ε)`（本系列自訂的參數，ρ0 ≥ 1.65 自動 dt = 10⁻³）、`sigma`、`U`、`dU`；整片模擬 `init_state`、`run`（cell list、Euler–Maruyama、平行；回傳 φ、r、ν 時間序列與幀）、`rates`／`rates_brute`（核對用）；解析小例子 `kuramoto_pair`、`adler_period`；流體式 (7) 的均勻解 `hydro_homog`、`Hydro`、`hydro_F`、`hydro_state`（D／CW／CCW／A）、二維擬譜解 `hydro_run`；缺陷 `defects`（相位場）、`particle_field`／`particle_defects`（粒子畫面粗粒化）。`python -m combkit.pulsating` 自我測試（cell list＝暴力法、∂θU 有限差分、Kuramoto、Adler、均勻解＝直接積分、粒子缺陷）。**Sage 未對照**（解析部分可補；模擬部分 Sage 沒有對應函數）。
- 點陣 `combkit.pulsating_raster`（Pillow）：`phase_rgb`（OKLab 6 錨點循環色環）、`particles`（超取樣、週期邊界、可拉近）、`color_wheel`。
- 音效 `combkit.pulsating_sound`（pydub＋ManimGL `add_sound`）：28 個 taira-komori 音效 key；`cue`、`cue_series`、`beats`、`phase_hits`、`bed`、`at_progress`；`PAM_SFX=0` 關掉。
- 配音 `combkit.pulsating_voice`（edge-tts，裝在 conda 環境 `tts`）：`say`（字幕出現同時念、念完才換下一句）、`wait_voice`、`say_len`、`read_math`（$…$ 轉中文念法）；`PAM_VOICE=0` 關掉；`LOG` 設成 list 時記下每句的時間（1.196.0）；edge-tts 執行檔的位置可用環境變數 `EDGE_TTS` 指定（1.197.0）。
- 字幕檔 `combkit.pulsating_subs`（1.196.0）：`dry_run(場景類別)` 空跑場景（時間照真的 render 一格 1/30 秒往前走，所以和成品影片一致；不畫圖、不寫檔、不解碼影片）→ 每句 `say` 的開始時間、配音長度、字幕原文；`srt(lines)` 寫成 SRT（念完後多留 0.35 秒，不超過下一句）；`tex2text`／`caption_text`（`$\dot\theta=\omega-K\cos\theta$` → θ̇ = ω − K cos θ，轉不了就報錯）；`voice_offsets(影片, lines)` 用配音互相關核對時間。import manimlib 之前先把 `sys.argv` 設成成品的品質旗標（例如 `-m`）。pulsating_am 的八幕＋PamDemo_v2 用它做出 191 句的字幕檔，核對誤差 ≤ 15 毫秒。1.197.0：`srt(lines, texts=[...])` 換成別的語言（時間不變），`wrap(英文, 42)` 在空白處折成兩行、破折號與等號不放行首——pulsating_am 的英文字幕 `<影片名>.en.srt` 就是這樣做的。範例 `ex178`。
- 畫圖 `combkit.draw.pulsating_draw`：調色盤（`DRIVE`、`REPEL`、`SYNC`、`NOISE`、`HYDRO`、`GOOD`、`WAVE`、`REGION`）、`phase_hex`；`clip`（粒子 mp4：幀間內插、另開行程平行畫、快取）、`hydro_clip`、`still`、`clip_info`、`video`（ManimGL 的 `VideoMobject`）；`phase_wheel`、`wheel_pointer`、`breathing_disc`；`why()`（和論文不同的小測試結果）。範例 `ex174`。

### 自動配音 `combkit.voice`（1.201.0；pydub＋ManimGL `add_sound`，語音用 edge-tts 或 Windows 內建語音）

把旁白寫在場景程式裡，渲染時自動合成語音、混進影片，動畫長度配合語音，渲染完在影片旁寫出同名 `.srt`。
和 `pulsating_voice`（pulsating_am 專用、配 `ChuScene.say`）不同，這個可以用在任何 ManimGL 場景；念法轉換沿用 `pulsating_voice.read_math`。

```python
from combkit.voice import VoiceMixin
class Demo(VoiceMixin, Scene):          # 或 from combkit.voice import VoiceScene
    SUBTITLE = True                      # 畫面底部顯示字幕
    def construct(self):
        with self.voice("先畫一個圓。") as v:                  # 開始念；v.duration＝這句幾秒
            self.play(ShowCreation(c), run_time=v.duration)
        with self.voice("圓的方程式是 $x^2+y^2=4$。"):        # $...$ 自動轉中文念法；離開 with 時等到念完
            self.play(Write(eq))
        with self.voice("面積是 $\pi r^2$", speak="面積是 pi r 平方"):   # 念法和字幕不同時用 speak=
            ...
        self.say("念完才往下。")
```

- `v.left()`：這句還剩幾秒（給接下來的動畫當 `run_time`）。下一句一定等上一句念完（加 0.35 秒留白），不會疊在一起。
- 引擎 `ENGINE`：`"auto"`（預設，先 edge-tts，沒網路就改用 Windows 內建的 Microsoft Hanhan）、`"edge"`、`"sapi"`。聲音 `VOICE`（預設 `zh-TW-HsiaoChenNeural`；`zh-TW-YunJheNeural` 男聲）、語速 `RATE`（預設 `"-5%"`）。
- edge-tts 裝在 conda 環境 `tts`（不進 base），執行檔位置用環境變數 `EDGE_TTS` 指定；要連網，文字會送到微軟。
- 快取：`voice_cache\`（目前資料夾；環境變數 `COMBKIT_VOICE_CACHE` 可改），同一句只合成一次，重新渲染不需要網路。
- `COMBKIT_VOICE=0`：不合成、不放聲音，每句長度用字數估（排版試跑用）。
- `check()` 離線驗念法、字幕、時間安排與 SRT（`python -X utf8 -m combkit.voice`；加 `--net` 另外真的用 edge 與 sapi 各合成一句）。範例 `ex182`。

### 楔和 `combkit.wedge_sum`（1.217.0；Python＋numpy）與 `combkit.draw.wedge_sum_draw`（ManimGL）

wedge_sum 專案（使用者的〈Wedge sum〉費曼式講義 → 10 幕動畫 W01–W10，配色 DONT_PANIC）。原檔 `wedge_sum/codes/utils/wedge.py`、`wedge_draw.py`，用 `tools/sync_from_wedge_sum.py` 同步。
- `combkit.wedge_sum`：線段兩種黏法（`glue_segments`、`cut_pieces`：2 vs 3 塊）；單純複形 `MODELS`（S¹、S²、7 頂點環面、6 頂點 ℝP²）、`wedge_facets`、`f_vector`、`chi`、`groups`（χ 與同調可加）；字與樹（`reduced_words`、`count_reduced` = 2r(2r−1)^{n−1}、`ball_size` = 2·3ⁿ−1、`tree_pos`、`tree_words`、`lift_path`、`SANOV_*`）；子群（`hall_counts`、`subgroup_counts`：1, 3, 13, 71, 461；`INDEX2`、`INDEX3`、`schreier_rank`）；方格圖（`grid`、`grid_tree`、`non_tree`、`bad_square`、`simple_cycles`：4×4 有 213 個、`spanning_tree_count`：100352）；捏赤道（`loop_k`、`sum_loop`、`winding`、`s2_degree`、`equator_complex`、`equator_relative`）；`torus_cw`、`wedge_s1s1s2_cw`；`smash_reduced`（ℝP²∧ℝP²：0, 0, ℤ₂, ℤ₂）；耳環（`missed_circles`：ε = 0.013 → 153、`earring_circle`、`comm_word`、`kill`）；`torus_wedge_torus`、`torus_sum_torus`（χ −1 vs −2）。`check()` 411 項，讀 `data/wedge_sum_sage.json`（SageMath 10.9 對照：同調、f 向量、生成樹、簡單迴圈、子群個數、Sanov、smash）。`python -m combkit.wedge_sum`。
- 畫圖 `combkit.draw.wedge_sum_draw`：顏色常數 `A_C`、`B_C`、`HI_C`、`BAD_C`、`OK_C`、`TREE_C`、`VIO_C`、`MUTED`；`pointed_circle`、`petal_pts`、`rose`、`tree_point`、`cayley_tree`、`lift_mob`、`grid_mob`、`color_tree`、`pinch_pts`、`sphere2d`、`earring`、`matrix_tex`、`torus_square`。範例 `ex192`。

### VHS 錄影帶／analog horror 外觀 `combkit.draw.vhs_fx`（1.223.0；ManimGL）

從 walk017 LecNew「離格通知」影片（`walk017\LecNew\analog_rw\animation\vhs.py`）整理出來，拿掉對該片 horror.py 的依賴。
- `VHSScene`：照常寫 `construct()`。`setup()` 鋪上 VHS 藍底 `#1F25C9`、掃描線、四角暗角、白色雜訊短線（每格都換）、左上「▶ PLAY」、右上頻道、左下 OSD 方框字時間碼（照影片時間走）。類別屬性：`clock0`（這一幕開始時的時間碼，好幾幕接得起來）、`noise_dashes`、`channel`、`date`、`bg`、`sound_fx`。
- 方法：`set_noise(n)`（雜訊密度，故障段落 320、1400）、`tracking(on, y, dashes)`（追蹤帶＋紅線）、`roll(n, amp)`（畫面上下跳，OSD 不動）、`intrude(mob=None, frames, height, at)`（訊號入侵：閃現幾格；預設是莫比烏斯天使，每次花紋微妙不同）、`color_bars(hold, tone, title, source)`（SMPTE 彩條＋1 kHz 測試音）。
- 文字：`ghost(s, size, color)`（疊影字：三層暗藍殘影＋紅色錯位＋主字）、`osd(s, size)`（每字一個深藍方框，`|` 分段）、`osd_number(n, digits)`、`count_osd(scene, mob, n0, n1, digits)`（#007 的速度曲線）、`vtxt`。
- 聲音：`tone_wav`、`static_wav`、`radio_voice(src)`（任何旁白 wav → 舊電視聲：300–3400 Hz、壓縮、軟削波；要 ffmpeg）。
- 天使：`angel_sprite(height, variant=None)`；`variant=None` 每次換一個花紋變體（`VHSScene` 每一幕從幕名的 crc 起算，所以不同幕不重複、重新渲染結果相同）。
- 字型：`OSD_FONT` 預設 Consolas。Windows 的 OCR A Extended、Lucida Console 在 ManimGL 的 Pango 裡載不進來（會退回 Sans，註冊字型檔也一樣）。`CJK_FONT` 預設微軟正黑體。
- 1.224.0（整理自續集「離格通知２」，walk017 LecNew analog_rw2）：
  - `vhs_photo(path, height=8, fade=0.78, blue=0.14, shift_px=4, keep_alpha=False)`：照片／AI 圖 → 褪色、偏 VHS 藍、紅色錯位的 `ImageMobject`（快取 `cache/vhs/ph_*.png`）。`keep_alpha=True` 保留透明度：圖上半透明的地方（例如海報的照片框），放在圖後面（z_index 較小）的天使會透出來，像印在紙上。
  - `img_point(px, py, W, H, height=8)`：原圖的像素座標 → 畫面座標（和 `vhs_photo` 相同的放法），把字疊在門牌、螢幕上；鏡頭推近用 `self.frame.animate.set_height(…).move_to(img_point(…))`（OSD 疊層固定不動）。
  - `scene.flash(mob, frames=2)`：潛意識畫面，閃現幾格就消失（逐格播放才看得清楚）。
  - `morse_wav(word)`、`color_bars(morse="SOS")`：測試音打出摩斯電碼（A–Z、0–9、空白；`hold` 不夠長會自動加長）；`decode_morse(wav)` 解回來（檢查用）。
  - `write_clock_json(path, scenes, video_dir, start=150)` ＋ 類別屬性 `clock_json = path`：好幾幕各自渲染時，下一幕的起始時間碼 = 前面各幕影片長度的和，時間碼自動接上（不用手填 `clock0`）。
- `python -m combkit.draw.vhs_fx`：雜訊 GIF 的格數與透明、追蹤帶的紅線與密度、OSD 字數、疊影字層數、摩斯電碼（產生再解回）、VHS 照片（透明度保留、偏藍）、`img_point`、聲音檔長度、收音機濾波把 8 kHz 以上壓低。範例 `ex197`、`ex198`。

### Motion Prompt 動態效果 `combkit.draw.motion_fx`（1.221.0；ManimGL）

[Motion Prompt](https://showheyohtaki.github.io/motion-prompt/)（MIT License (c) 2026 Shohei Ohtaki）是 240 個動態效果的命名圖庫，每個效果附時間、緩動、幅度的規格和 Canvas 2D 程式。Claude Code 技能裝在 `~/.claude/skills/motion-prompt/`：`node ~/.claude/skills/motion-prompt/scripts/motion-prompt.mjs search 文字 登場`、`get 129`、`pick`（開圖庫讓人勾選）。
ManimGL 不能直接跑 Canvas 程式，所以用原作 porting.md 說的「搬數字」：時間、緩動曲線、距離（原作卡片 539 px 寬，`PX` 換成畫面單位）、放大倍率照規格，畫法換成 ManimGL 物件。原作每個效果都是時間 u 的純函數，正好寫成 `Animation`（u = α × run_time）。
- `Scramble(word, font, font_size, bars=True)`（#129）：亂碼由左到右在 0.45 + 0.18i 秒鎖定成 word；鎖定瞬間黃色 0.22 秒、放大 1 + 0.2e^(−14t)；下方小橫槓（已鎖定藍、下一個黃）。可先 `.mobject.move_to(...)` 再播。
- `CountUp(decimal, target)`（#007）：DecimalNumber 依 target·(1 − (1 − p)^4) 衝上去，落定變黃並回彈 1 + 0.07e^(−7t)cos 15t。
- `ImpactDrop(mob, frame=self.frame)`（#024）：三次加速落到原位（下落時縱向拉長 1.12 倍）、落地以底邊為錨壓扁 22%、整個畫面衰減搖晃 1.1 秒（x 15 px、y 11 px、轉 0.02 rad，e^(−5t)）；結束時鏡頭歸位。
- `Pulse(mob, beats=2)`（#125）：「撲通」雙拍（+26%、+15%，高斯脈衝）＋兩圈外擴的輪廓；`heart(size, color)` 畫心形。
- 第二批（1.222.0，walk017 lec03 恐怖動畫用）：`Glitch(mob, steps)`（#023 向量版：紅青錯位影子、2–4 條橫帶裡的子物件左右位移、三條色條，每 0.14 秒一格）；`glitch_frames(rgba, steps)`（#023 點陣圖版，給精靈圖）＋ `rgba_gif(frames, path)`（存成 Sprite 用的透明 GIF）；`LineDraw(vmob, erase=False)`（#004 修剪路徑、三次緩入緩出、筆尖黃點；erase=True 從起點擦掉）；`Stagger(bars, gap=0.12)`（#002 backOut s = 2.6）；`Blinds(opening=True, color=)`（#138 七條橫帶從上緣打開／關上；ManimGL 沒有裁切遮罩，用底色遮板代替）；`boil(vmob)`／`stop_boil(vmob)`（#136 每 0.1 秒所有點抖 ±3.5 px，錨點之間內插，線不會變鋸齒）。`CountUp` 改成左邊對齊。
- `check()` 驗規格數值。範例 `ex195`、`ex196`。要加別的效果：用技能 `get <編號>` 讀規格，照同樣的方式寫成 `Animation`，保留原作第一行的 MIT 出處註解。

### 假 3D 像素圖 `combkit.sprite_stack`（1.219.0；numpy＋Pillow）與 `combkit.draw.sprite_stack_draw`（ManimGL）

sprite stacking：物件是一疊俯視的切片，每層轉同一個角度、垂直壓成 0.75、往上抬 1 px，疊起來就是任何角度都銳利的假 3D 像素圖。
**來源：** `combkit/sprite_stack.py` 的前半幾乎原封不動取自 Daniel White 的 [sprite-stacking](https://github.com/danielwh2/sprite-stacking)（commit 6fecdfd，**MIT 授權**，全文在 `combkit/sprite_stack_LICENSE.txt`）的 `views_to_slices.py`；互動檢視器樣板 `combkit/sprite_stack_viewer.html` 也是原作的。後半是 combkit 的補充。
- 原作的部分：`remove_background`、`find_views`（自動認出 TOP／SIDE／FRONT／BACK）、`strip_outline`、`carve`（visual hull；`round_=True` 把每層裁成橢圓）、`views_to_slices`（4 視圖圖 → 體積 `[z, y, x, rgba]`）、`render_stack_image`（某個角度的 1 倍像素圖，含地面陰影與外框）、`thin_runs`（1 px 細柱會閃的警告）、`compute_normals`、`detect_emissive`、`build_html_viewer`（單檔 HTML：轉盤、場景、天氣、日夜、16 方向匯出）。命令列：`python -m combkit.sprite_stack views.png slices.png --slices 36 --round --preview check.png --html viewer.html`。
- combkit 的補充：`outlined`、`make_sheet`（原生像素的四視圖 → 白底一列的 4 視圖圖；切片數用 SIDE 高度＋2）、`save_strip`／`load_strip`（寬度不是切片數整數倍就報錯）、`turntable_frames`、`save_turntable_gif`（超過 5 MB 另存 `_small.gif`）、示範物件 `lighthouse_views`、`dutch_rabbit_views`、`demo_volume(name)`。`python -m combkit.sprite_stack`（不給參數）跑自我測試：原作 tests/check.py 的五項＋補充的六項。
- 畫圖 `combkit.draw.sprite_stack_draw`：`turntable_gif(vol, frames=72)`（透明底 1 倍像素 GIF，快取在 `combkit/draw/cache/sprite_stack/`）、`StackSprite(vol, height=…)`——繼承 ManimGL 1.7.2 內建的 `Sprite`（最近鄰取樣，放多大都銳利），`set_angle(度)`、`get_angle()`、`.animate.set_angle(360)`、`spin(度每秒)`。`python -m combkit.draw.sprite_stack_draw` 檢查 GIF 的格數、透明區與顏色。範例 `ex193`。
- 畫四視圖的要點：TOP 往下看、物件前方朝下；SIDE 前方朝左；視圖裡**不要畫光影**（轉起來變成跟著轉的暗線，交給 `shade`）；同一處的顏色在各視圖要一致；細部至少 2 px；凹洞雕不出來；圓的東西加 `round_=True`。

### 莫比烏斯天使 `combkit.mobius_angel`（1.220.0；numpy＋Pillow）

用公式做的莫比烏斯帶，體素化成 `sprite_stack` 的體積格式，再用同一個渲染器轉。起因：使用者給了一張 AI 畫的「莫比烏斯天使」四視圖；直接用 `sprite_stack` 從四視圖雕刻（visual hull）只會得到一個厚環，扭轉做不出來，所以改用公式。
- 曲面：$P(u,v)=C(u)+v\,w\,b(u)$，中心線 $C$ 是直立的橢圓（`rx`、`rz`），$b=\cos\theta\,r+\sin\theta\,e_y$。`twist_angle(u, k)`：`k=None` 是平均扭轉 $\theta=\pi/2+u/2$；`k>0` 用兩個 tanh 做成平滑台階，把半圈扭轉擠在 $u=0$ 附近 $\pm k$（整圈其餘部分帶子平躺，從正面看像一個 O）；正規化後 $\theta(2\pi)-\theta(0)=\pi$ 精確成立。`twist_at` 是扭轉中心偏離頂端的角度。
- `mobius_frame`、`mobius_point`；`voxelize(points, colours, depth_key)`（通用：曲面取樣點 → 體積 `[z, y, x, rgba]`，同一體素取 depth_key 最大的點）；`angel_texture`（米白、金邊、金色羽葉、8 隻眼睛；正面底部大眼、背面底部金菱形；扭轉處的紫色是曲面上**一塊連續的區域**，越過接縫從朝正面的那面接到朝背面的那面——只有一個面，所以這樣上色是一致的）；`mobius_angel_volume(k=0.45, twist_at=0.55, …)`（預設約 105 × 25 × 85 體素；光從正上方來，繞 z 轉時光影不動）。
- `ortho_views(vol)`（TOP／SIDE／FRONT／BACK 正投影）、`view_sheet(views, path)`（深藍底、分隔線、標字的四視圖圖）。配色常數 `NAVY`、`CREAM`、`GOLD`、`GOLD_D`、`GOLD_L`、`PURPLE`、`SCLERA`、`IRIS`、`PUPIL`。
- `python -m combkit.mobius_angel`：一個面、一條邊（$P(u+2\pi,v)=P(u,-v)$）、一圈正好轉半圈、集中扭轉的平躺區；正視圖中央是洞、紫色正面右上／背面頂端偏左、大眼只在正面底部、菱形在背面底部、側面下半很薄（平均扭轉則不然）。範例 `ex194`。
- 深色背景上轉盤請關掉陰影：`save_turntable_gif(vol, …, bg=NAVY, shadow=False)`、`StackSprite(vol, shadow=False)`（陰影是淺灰藍）。
- 花紋變體（1.223.0）：`mobius_angel_volume(variant=n)`、`angel_variation(n)`。`variant=0` 是原本的花紋，逐位元相同；其他整數照同一套規則，細節微妙不同：金羽葉的斜率、相位、粗細，每隻小眼睛的位置（±1.2 體素）和大小（±12%），虹膜與米白的色調。形狀（體素位置）完全不變；同一個 variant 每次算出來都一樣。讓天使每次出場都有點不一樣：`combkit.draw.vhs_fx.angel_sprite()`。自我測試驗：形狀不變、約 2–35% 的體素顏色不同、可重現。

### Gillis 的兩種走路 `combkit.gillis_turn`、`combkit.gillis_bias`（1.202.0；Python＋numpy／scipy／mpmath）與 `combkit.draw.gillis_turn_draw`、`combkit.draw.gillis_bias_draw`（ManimGL）

由 `tools/sync_from_gillis_walk.py` 從 gillis_walk 專案（`manim\projects\gillis_walk`）同步；gillis_walk 的 `codes\utils\` 是正本，改那邊再同步。

- `combkit.gillis_turn`（原檔 `codes/utils/gillis.py`）：Gillis 1960〈A random walk problem〉——方格上每步必須左轉或右轉，右轉機率 $p=(1+a)/2$。`exact_A`、`first_return`（暴力列舉的精確分數）、`renewal_F`、`float_A`、`q_poly`、`eq1`（式 (1) 的 $A_{4n}$）、`eq1_float`、`A4`（$(1+3a^2)/4$）、`a0_formula`（$a=0$：$(\binom{2n}{n}/4^n)^2$）、`kappa`（擴散減慢 $(1-a^2)/(1+a^2)$）、`signs_corr`；生成函數 `G_solve`、`G1_eq9`（補上原文漏印的 $\cos\theta_2$）、`H_eq10`、`R_quad`、`R_lines`、`R_series`、`R_ellipk`（完全橢圓積分閉式）；`nicholson`、`addition`、`darboux`、`asym13`；動畫用 `monte_carlo`、`dist`、`turn_path`、`return_paths`、`return_prob`；補充 `srw_dist`、`srw_A`、`rot45`、`cos_moment`、`geom_avg`、`U_series`、`renewal4`、`survival`、`trunc_mean`、`nbw_*`（不可回頭可直走）、`turn3_*`（三維必轉 90°）、`srw3_return`（Pólya 0.340537）、`crossover_limit`、`crossover_table`、`eq1_mp`、`crossover_err`；`summary`、`check`（208 項，讀 `data/gillis_turn_sage.json`）、`slow_check`（`--slow`，約 3 分鐘）。`python -m combkit.gillis_turn`。
- `combkit.gillis_bias`（原檔 `codes/utils/gillis56.py`）：Gillis 1956〈Centrally biased discrete random walk〉——在 $i\ne0$ 往外 $\tfrac12(1-\varepsilon/|i|)$、往內 $\tfrac12(1+\varepsilon/|i|)$；$\gamma_N$＝第 $2N$ 步在原點。`gamma_exact`（精確分數 DP）、`gamma_dp`、`gamma_hyper`（式 (1.5) 兩個超幾何級數相除）、`gamma_riccati`、`gamma_riccati_full`、`B_integral`、`B_series`、`c_const`（$\gamma_N\sim c(\varepsilon)N^{\varepsilon-1/2}$）、`c2_coef`、`gamma_asym`、`c_const_raw`；$d$ 維 `eps_crit`（$(d-2)/(2d)$）、`gamma_d`、`gamma_d_asym`、`gamma_d_exact`、`gamma_d_brute`、`Kd_const`、`U_sum`（回家機率）；`thm2_seq`、`simulate`；動畫用 `path1d`、`dist_abs`、`bessel_abs_density`、`axis_split`；`check()` 168 項，讀 `data/gillis_bias_sage.json`。`python -m combkit.gillis_bias`。
- 兩者都已和 SageMath 10.9 對照（gillis_walk 的 `codes\sage_check\gillis_sage.py`、`gillis56_sage.py`；結果 json 複製到 `combkit\data\`）。
- 畫圖 `combkit.draw.gillis_turn_draw`（原檔 `gillis_draw.py`；借 `lattice_draw`、`walk_draw`）：顏色 `WALKER`、`RIGHT_C`、`LEFT_C`、`HOME`、`H_STEP`、`V_STEP`、`MUTED`；`walker`（三角形小車）、`home_marker`、`hv_path`、`turn_path_mob`、`turn_flash`、`four_starts`、`arrival_star`、`sign_tiles`、`cloud`（位置分布的熱度格）、`route_thumb`、`meter`、`legendre_curve`、`hline`、`mirror_line`、`erratum_box`（「原文印錯」）。
- 畫圖 `combkit.draw.gillis_bias_draw`（原檔 `gillis56_draw.py`，英文動畫 B01–B08 用；顏色從 `gillis_turn_draw` 來）：`IN_C`（往內，綠）、`OUT_C`（往外，橘）、`AX1`、`AX2`、`PUSH_C`；`site_line`、`site_pt`、`hop`、`rule_arrows`、`zero_arrows`、`log_axes`、`log_curve`、`phase_axes`、`eps_c`、`phase_fill`（(d, ε) 相圖：常返綠、暫態橘、臨界曲線紅）。範例 `ex183`。

### Clifford 環面 `combkit.clifford_torus`（1.225.0；numpy＋scipy）

整理自 math_proj/clifford_torus（筆記 clifford_note.pdf）。X(θ1, θ2) = (cos θ1, sin θ1, cos θ2, sin θ2)/√2 ∈ S³，球極投影 (x, y, z)/(1 − w)。
- 環面：`X4(t1, t2, eta)`、`R4(alpha, beta)`（(x,w)、(y,z) 平面各轉）、`stereo`、`fiber(c, t, eta)`（Hopf 纖維）、`grid`、`projected(alpha, beta, N)`；頻譜微分 `_d`、`curvatures(P)`（H、K、dA）、`willmore(P)`（∫H² dA，週期網格指數收斂）、`circle_fit`、`linking(A, B)`（Gauss 積分）。
- 測地線：`geo(t, p, q, th0)`、`kappa_tau(p, q)`（S³ 裡 κ = |p² − q²|/(p² + q²)、τ = 2|pq|/(p² + q²)）、`length(p, q)` = π√(2(p² + q²))、`shift`、`frenet_s3`（頻譜法 κ、τ）、`windings(P)`（投影的兩種圈數 → 環面結 T(p, q)）。
- 投影後的環面：保角座標，度量 ρ²(dθ1² + dθ2²)、`rho(th2)` = 1/(√2 − sin θ2)、`to3`、`lox(psi, S)`（S³ 測地線的投影＝等角螺線）、`r3_geodesic(psi, S)`（三維環面自己的測地線，Clairaut）、`PSI_STAR` = arccos(3 − 2√2) = 80.12°（從外赤道出發要大於這個角才穿洞）、`tangential_accel`。
- `check()` = `check_torus()`（平、極小、√2 : 1、W = 2π²、Dupin、Villarceau、內外翻轉經過 ∞）＋ `check_geodesics()`（環繞數 pq、T(p,q) = T(q,p)、三距離、N(L) ~ 3L²/(2π³)、Clairaut）（`python -m combkit.clifford_torus`，約 70 秒）。發光 GIF 用 `combkit.attractor3d.render`。

### 六圓定理 `combkit.six_circles`（1.225.0；numpy＋scipy）

整理自 math_proj/six_circles。在角 V 的圓用切線長 d 表示（r = d tan(V/2)）；沿邊 c 外切的兩圓滿足 c = d₁ + d₂ + 2√(r₁r₂) = d₁ + d₂ + 2√(d₁d₂) cos β_c，sin² β_c = c/s。令 d = s sin² α，每一步就是鏡射 α ↦ β − α；三次鏡射還是鏡射，平方 = 恆等 ⇒ 第 7 個圓 = 第 1 個。
- `triangle(P)`（a, b, c, s, 角, r, `beta`）、`corner_circle(T, k, d)`、`chain_alpha(T, a1, n)`（鏡射）、`d_of_alpha`、`chain_geo(T, d1, n)`（直接用圓心距 = 半徑和、brentq）、`alpha_range(T)`（六個圓都在三角形裡的 α₁ 區間）、`malfatti(T)`（3 步的不動點 α_A = (β_b + β_c − β_a)/2 = Malfatti 圓，和文獻半徑公式一致）、`fake_chain(T, d1, w)`（邊長改成 d₁ + w d₂ + 2√(r₁r₂)：一樣遞減、有界，卻不封閉——「單調＋有界」的論證證不出定理）、`numbers()`、`EXAMPLE`。
- `check()`：三角恆等式、tan(A/2)tan(B/2) = (s − c)/s、300 個隨機三角形上幾何＝鏡射（2e-15）、d₇ = d₁、六對相切、d₁ ↦ d₄ 遞減且不是恆等、Malfatti、假鏈（`python -m combkit.six_circles`，約 1 秒）。範例 `ex203`（三格圖，1.228.0 補上）。

### 一維自避 Lévy flight `combkit.sa_levy`（1.228.0；numpy＋scipy＋numba）

整理自 math_proj/sa_levy。Z 上每一步 p(n) = 1/(2ζ(1+α)|n|^{1+α})（同 `lattice_levy`），權重 ∏p、只留自避的：Z_N = 自由 flight 走 N 步都自避的機率 ~ μ^N N^{γ−1}，|ω| ~ N^ν。理論：d_c = 2α，α < 1/2 平均場（ν = 1/α、γ = 1），1/2 < α < 1 非平均場（η = 2 − α 不修正 ⇒ γ = αν），α > 1 短程（ν = γ = 1）。
- Markov 鏈（numba，開放定址雜湊查自避）：反射 pivot、重抽一步（提議 = p，MH 比 1），都保持權重，只要檢查自避。`run(α, N)`：端點 log R 與 atmosphere（E = Z_{N+1}/Z_N）；`run2(α, N)`：兩條鏈，內部距離 D(m) = 平均 log|ω_{i+m} − ω_i| 與接合 J（8 種接法，期望值恰為 Z_2N/Z_N²）。`reject_sample`（篩選法）、`exact_Z23`（用 `lattice_levy.return_probs`）、`nu_int`、`batch_err`。
- `scan(alphas, Ns, …)`（多行程，預設 = 正式掃描，最大一格單核約 9 小時）、`analyze(S)`（ν_int(m = 1024)、γ = 1 − log J_N 斜率）、`plot(S, out)`（四格圖）、`SCAN2`（正式結果：α = 0.35/0.4/0.45 的 ν = 2.78/2.43/2.25、γ = 1.00；1/2 < α < 1 的 ν 貼近 ε 展開一階 4/(2α+1)；α ≥ 0.7 時 γ 比 αν 大 0.1–0.25，N 不夠判斷）。
- **注意**：反射只改步長正負號，步長大小一次只換一步，端點 log R 的自相關時間 ~ N/接受率 次嘗試；求 ν 用 D(m)、求 γ 用 J_N，不要用端點和 atmosphere。
- `check()`：精確 Z_2、Z_3 vs 篩選法、pivot vs 篩選法（log R、Z 比）、J_4 vs Z_8/Z_4²、α = 0.35 的平均場平台（`python -m combkit.sa_levy`，約 15 秒）。範例 `ex202`。

### 推車倒單擺 `combkit.cartpole`（1.229.0；numpy＋scipy）

整理自 math_proj/math_qa（cartpole_sim.py、cartpole_verify.py）。θ 從正上方量起；推車加速度 a 才是真正的輸入，給定 a 所需的力一定解得出來（`force_for_accel`）。
- `CartPole(M, m, l, g)`：`accel`、`linear`（解析的 A、B）、`ctrb_rank`（g = 0 時降為 2）、`lqr`、`simulate`（RK4，控制在每個子步重算，可加瞬間踢）、`track`（a = (g sin θ − l v)/cos θ，誤差滿足 e'' + k_d e' + k_p e = 0）、`hold_tilt`（a = g tan θ0，開迴路不穩定）、`flat_plan`（平坦輸出 y = x + lθ、9 次多項式，從靜止到靜止）。
- `check()`：可控性、force/accel 互逆、LQR 踢四下回原點、指定 θ(t) 的誤差＝臨界阻尼解析解（1e-11）、x(4) = 8 g tan θ0 與擾動成長率 √(g/(l cos θ0))、平坦輸出端點與線性模型前饋誤差（`python -m combkit.cartpole`，約 14 秒）。範例 `ex204`。

### 排列多面體的 Hamilton 圈 `combkit.permuto_ham`（1.229.0；numpy＋networkx）

整理自 math_proj/math_qa/p4_hamilton.py。P_n = S_n 對相鄰換位的 Cayley 圖；DFS 列舉 Hamilton 圈，用 networkx 的 GraphMatcher 求全部自同構再分軌道。P_4：24 頂點、36 邊、|Aut| = 48、44 個圈、4 類（大小 24、12、4、4，穩定子 2、4、12、12）；SJT 在 s_1、s_2、s_3 用 9、6、9 次的那一類，另有兩類 doubly adjacent。
- `permutohedron`、`ham_cycles`、`classify`、`word`、`canon_word`、`doubly_adjacent`、`tutte_layout`（外圈六邊形＋鄰居平均）、`draw`。
- `check()`：P_3、P_4 的數目、每個圈合法且相異、|類|·|穩定子| = 48、SJT 與 doubly adjacent、Tutte 平衡（`python -m combkit.permuto_ham`，約 1 秒）。範例 `ex205`（每類一個代表＋全部 44 個）。

### 軟光子恆等式 `combkit.soft_photon`（1.229.0；純 Python）

整理自 math_proj/soft_photon/verify.py（筆記 soft_photon_note.pdf：歸納、積分／時序、軌道–穩定子三種證明）。Σ_σ ∏_k 1/(a_σ(1) + … + a_σ(k)) = 1/∏a。數格子證明：S_N 裡循環型 (a_1, …, a_n) 的置換，按循環的最大元素遞減排好，長度順序 (l_1, …, l_n) 出現 N!/∏R_k 次，R_k 是**尾端和**；用前綴和會得到倒過來的順序。
- `soft_sum`、`rhs`、`cycle_orders`（暴力列舉）、`tail_formula`、`prefix_formula`、`integral_check`（指數分布的時間排序 Monte Carlo）。
- `check()`：Fraction 精確相等（含負數）、浮點、循環型 (1,2)、(1,2,3)、(1,3,4) 的計數、時間排序機率（`python -m combkit.soft_photon`，不到 1 秒）。範例 `ex206`。

### 單擺撞擊彈簧磚塊 `combkit.impact_pendulum`（1.229.0；numpy＋scipy）

整理自 math_proj/pendulum_block/sim.py。磚塊 m 接彈簧、下掛單擺 m2；天花板單擺 m1 撞磚塊右側。碰撞之間用 Lagrange 方程（m2 動能是 ẋ²），碰撞用衝量映射 q̇⁺ = q̇⁻ + λM⁻¹Gᵀ、λ = −(1 + e)(Gq̇⁻)/(GM⁻¹Gᵀ)。磚塊等效質量 m + m2 sin²φ；φ = 0 時 m2 的擺錘速度在碰撞瞬間不變。
- `ImpactPendulum(**參數)`：`simulate`（DOP853＋事件偵測，hits 記錄碰撞時刻、接近速度、前後能量）、`simulate_penalty`（硬彈簧接觸，Radau）、`impact`、`energy`、`positions`。
- `check()`：等效質量、e = 1 時 12 秒 11 次碰撞能量守恆到 5e-10、e = 0.6 的損失 ½(1 − e²)v_n²/(GM⁻¹Gᵀ) 與分離速度 −e v_n、罰函數模型 K 乘 10 差距約除以 √10（`python -m combkit.impact_pendulum`，約 3 秒）。範例 `ex207`（時間序列圖＋12 秒 GIF，`--no-gif`、`--e 0.7`）。

### 閃電＋發光眼睛的哏圖 `combkit.draw.storm_fx`（1.232.0；numpy＋Pillow，不需要 ManimGL）

整理自 wojak 計畫的 `meme67.py`（四張「6 7」哏圖）。一張透明底的人像，加上閃電背景、輪廓光、發光的眼睛和一行大字。

- **光：** `blur`、`screen`（疊光不會爆白）、`bloom(layer, col, gains)`（灰階亮線 → 幾種半徑的高斯模糊染色，中心留白）。
- **背景與閃電：** `clouds`（多層雜訊）、`polyline`（中點位移法）、`bolt`（主幹加分岔，回傳 `[(點列, 層級), ...]`，座標單位不限，ManimGL 裡也能用）、`bolt_layer`。
- **字與量位置：** `text_masks`（Impact、往右斜，回傳字與外框兩張遮罩）、`measure_grid(img, out)`（每 5% 一條座標線，看圖讀出眼睛的比例座標）。
- **成品：** `storm_portrait(img, eyes, size=(1080, 1350), look="violet", lasers=None, ember=None, text=None, ...)`；配色在 `LOOKS`（`violet`、`blue_orange`、`volt`、`red`），可個別蓋掉。`finish` 做色散、暗角、顆粒。
- **限制：** 模糊半徑和線寬是照 1080 寬定的固定像素，要小圖就先做 1080 寬再縮。眼睛位置要自己量。
- `demo_face()`／`DEMO_EYES`：示範用的一顆頭，範例不帶任何外來素材。
- `check()`：折線點數與端點、閃電層級、模糊與 screen 的數值、雲的範圍、示範頭的眼睛落在臉上、成品的眼睛比整張圖亮（`python -m combkit.draw.storm_fx`）。範例 `ex209`。

### 現成圖片當角色 `combkit.draw.sprite_kit`（1.232.0；Pillow＋ManimGL＋ffmpeg）

整理自 wojak 計畫的 `plates.py`（十張範例圖）與 `film10.py`（十秒短片）。

- **圖片加工（PIL）：** `rgba`（一律先轉 RGBA）、`cached`（加工結果存 `_artcache`）、`duotone`（線稿 → 雙色）、`face_tile`（拼貼的一格）、`dye`（洋紅記號像素換色，明暗保留）、`stack_layers`（分層零件由下往上疊，像素畫用最近鄰放大）。
- **ManimGL：** `pic(path, height)`；`Sprite(src, height)` 的 `put(center, angle, sx, sy, op)` 每格從原始四個角重算，`squash(x, floor, s)` 是落地壓扁；`bounce(tau)`；`lagged(f, t)`（鏡頭跟拍，取過去 0.12 秒的平均）。
- **`TimelineScene`：** 子類別寫 `DUR`、`build()`、`pose(t)`，整支片由一個時間變數決定；聲音用同一條時間軸合成，畫面和聲音不會對不上。用 `art_kit.render_video` 算成無聲 mp4。
- **聲音與交件：** `write_wav`（峰值 −3 dBFS）、`deliver(silent, wav, out, dur)`、`verify(path)`（尺寸、格數、影音長度、解碼有沒有錯、LUFS、峰值）、`frame_sheet`（抽格拼圖，粗剪檢查用）。要拉響度用 `film_kit.master`。
- **經驗**寫在模組開頭的說明裡：素材格式、SVG 的白框、不要用一串 `self.play`、先做 640×360 有聲粗剪再看抽格圖、聲音聽不到時報告要寫「只量過」。
- `check()`：`duotone`、`dye`、`face_tile`、`stack_layers`、`sprite_points`、`bounce`、`lagged` 的數值（`python -m combkit.draw.sprite_kit`）。範例 `ex210`。

### 把現成圖片塞進數學物件 `combkit.draw.plate_mix`（1.233.0；Pillow＋numpy，畫向量的部分用 ManimGL）

整理自 wojak 計畫的 `plates2.py`（第 11–30 張範例圖：每張用一個以前沒用過的 combkit 模組）。圖片加工的基本工具（`rgba`、`cached`、`duotone`、`face_tile`）在 `sprite_kit`，這裡 `from combkit.draw.plate_mix import *` 會一起帶進來。

- **圖片 → 圖片（PIL）**：
  - `disc_face(img, d, bg, fit=1.12, top=0.07)`：圓形裁切的頭像。圖放大到比圓略大、頂端對齊，讓圓把胸口的平底切掉。
  - `mosaic(tile_at, rows, cols, cell, gap)`：一格一張圖的拼貼，`tile_at(i, j)` 回傳那一格的圖（拉丁方陣、元胞自動機的格子都用它）。
  - `packed_discs(C, kind, faces, cols, size)`：每個圓放一張頭像。`C`、`kind` 直接用 `gasket_forms.gasket` 的輸出（曲率、圓心、第幾代）。
  - `cells_image(rgb, cell, line)`：把 (rows, cols, 3) 的顏色陣列放大成點陣圖並畫格線。
  - `glow_rgba(img)`：黑底的發光圖（`attractor3d.render`、`chaos_art` 的輸出）→ 透明底，才能疊在漸層背景上。
- **圖片 → 數字**：
  - `lineart_points(img, n, dark)`：線稿上的 n 個點（最遠點取樣，分佈均勻），拿去算持續同調或當點雲畫。
  - `tone_grid(img, cols, rows)`：回傳 `(D, M)`，每格的深淺（0–1）與是否在剪影裡。先做最小值濾波把線加粗再縮小。
- **圖片 → 字**（要有源樣明體、宙黑體）：`word_fill`、`word_outline`（`sil_text` 的字填滿剪影、字沿外輪廓）、`weight_portrait(D, M, line, ink)`（`font_art.ZevCanvas`：字重 100–900 跟著深淺）。
- **ManimGL**：
  - `pil_mob(name, make, height, *deps)`：`cached` 存檔後的圖直接變成 `ImageMobject`。
  - `braid_mob(word, X, Y, colors)`：辮子，回傳 `(VGroup, T, perm)`；下股在交叉點切開。`braid_pieces` 是只算折線、不畫的版本。
  - `ring_tracks(t, x, L, TX, PX, colors)`：環形道路的時空軌跡，位置繞回起點的地方斷開（`ring_segments`）。
  - `perm_layout(yaw, pitch)`：4 階排列多面體 24 個頂點的平面座標、深度與 36 條邊；`simplex(c, s)`：三角形單體的三個頂點。
- **經驗**寫在模組開頭的說明裡：圓形頭像的平底、很粗的底色線位置會偏（所以辮子用切的）、`pers_forms.persistence` 的 maxdim 要給 2 才有 H₁、`attractor3d.render` 回傳兩個值且單組點雲稀疏、線稿縮小前先加粗、圖和字互相疊到是最常見的錯（每張都要縮成小圖實際看）。
- `check()`：十一個函數的數值（`python -m combkit.draw.plate_mix`，不產生檔案）。範例 `ex211`。

### 「糟糕設計」模板 `combkit.draw.kitsch_fx`（1.234.0；numpy＋scipy＋Pillow，進 ManimGL 用 `Kitsch.mobs()`）

仿網路哏圖的那種設計：文字藝術師立體字、過多的描邊與發光、星星邊框、泡泡、閃光。樣式參考使用者 2026-12-03 給的五張圖；只取做法，字與圖案都是自己的。

- **字**：
  - `word(text, size, font_name, sx, sy, shear, vertical, gap)`：字 → 遮罩。`sx`、`sy` 硬拉長壓扁，`shear` 斜體，`vertical` 直排。`font_name` 是 `FONTS` 裡的名稱（`hei`、`ming`、`kai`、`impact`、`cooper`、`black`、`script`）或字型檔名。
  - `style(mask, fill, grad, bevel, outline, extrude, glow, shadow)`：遮罩 → 彩色 RGBA 圖。`grad` 上下漸層、`bevel` 浮雕、`outline=[(寬, 色), ...]` 多層描邊、`extrude=dict(n, dx, dy, color, color2, stripe)` 立體擠出（側面條紋）、`glow=(半徑, 色, 強度)`、`shadow=(dx, dy, 模糊, 色, 透明度)`。
  - `rotate`、`arch`（拱形）、`glitch`（橫條錯位）、`strike`（劃掉＋手寫改正）。
- **背景**：`halftone_bg`（網點）、`moire_bg`（同心圓網紋）、`panel_bg`（白底黑粗線分格）。
- **裝飾**（都回傳透明底的圖）：`star`、`sphere`、`molecule`、`bubble`、`sparkle`、`cylinder`；`scatter` 把小圖隨機撒滿一層；`star_border`、`lace_border`、`chain`。
- **模板**：`Kitsch(bg)` 是背景加一層一層的圖，`put(name, img, cx, cy, deg)` 放一層，`flatten()` 出圖。現成五個（`TEMPLATES`），`lines` 換字、`size` 換大小、`seed` 換裝飾的位置：
  - `tpl_star`：黃色網點、星星邊框；藍色立體黑體＋銅色浮雕明體。
  - `tpl_lace`：藍底網紋、蕾絲花邊、鐵鍊；綠色深立體字、紅色斜體加黃邊加發光、拱形英文。
  - `tpl_molecule`：橘色網紋、水分子；白字黑邊、紅色浮雕大字、被劃掉的錯字。
  - `tpl_balls`：紫色網點、彩色大球；硬壓扁的紅邊黑字、螢光綠斜體、桃紅深立體字、直排發光字。
  - `tpl_rollcall(face)`：白底黑粗線分三格，一張臉 → 四張臉 → 一群臉各喊一聲。
- **ManimGL**：`Kitsch.mobs(height, folder, prefix)` 回傳 `(背景, {名稱: ImageMobject})`，位置和 `flatten()` 的圖一致，每個字可以各自做動畫。`from manimlib import *` 會帶進一個叫 `OUT` 的向量，輸出資料夾的變數不要取這個名字。方形的圖放進 16:9 的場景（解析度給 1920×1080）；直接給方形解析度畫面會被壓扁。
- **「糟糕」的五條規則**與做法上的經驗（描邊和發光共用一張距離圖、立體字記「最靠前的是第幾層」、浮雕用模糊後的梯度）寫在模組開頭的說明裡。
- `check()`：描邊後的大小、立體擠出的範圍與層數、發光遞減、漸層、浮雕的明暗方向、各裝飾的大小與透明度、`Kitsch` 的位置（`python -m combkit.draw.kitsch_fx`，不產生檔案）。範例 `ex212`。

### 怪核（weirdcore）模板 `combkit.draw.weird_fx`（1.235.0；numpy＋scipy＋Pillow，進 ManimGL 用 `Kitsch.mobs()`）

「沒有人的熟悉地方，加一兩樣不該在那裡的東西，最後弄髒」。樣式參考使用者 2026-12-03 給的六張怪核圖；全部是程式畫的，沒有用照片，圖案與字都是自己的。

- **場景**（每個像素當一條視線，算它打到哪一面）：
  - `floor_uv(size, horizon, cam_h, f, vanish)`：地平面的透視座標；`plane_tex` 把花紋鋪上去，`checker_floor` 是棋盤地板（遠處自動混成平均色，不會閃），`grass_tex`、`concrete_tex` 是花紋，`path_layer` 是彎彎的泥土路。
  - `sky`（漸層＋雜訊雲）、`fbm`（分形雜訊）。
  - `tunnel`：貼磁磚的拱形水道，一段一段變色，底下的水會倒映（`tunnel_hit` 是視線和拱形斷面的交點）。
  - `corridor`：左邊整排開窗的水泥走廊，地上長草。
  - `render_boxes(size, boxes, f, centre)`：一堆長方體的透視圖；`stairs_boxes`（往上、慢慢轉彎的樓梯）和 `chair_boxes`（木椅）給它用。
- **物件**（都回傳透明底的圖）：`eye(d, iris, look, lid, seed)`、`house`、`door(h, swing, inside)`（關著或開著，門裡可以放另一張圖）、`mushroom`（長眼睛的蘑菇）、`figure_star`（黑斗篷星星頭）、`tv_figure`（電視頭的小孩）、`flower_eye`、`rainbow`、`mist`。
- **字與後製**：`ghost_text`（重影字）、`grain_layer`（雜訊做成一層，放最上面）、`pillarbox`（左右黑邊）、`degrade(img, scale, quality)`（縮小、JPEG 壓一次、再放大）。
- **模板**（`TEMPLATES`，都回傳 `Kitsch`；`size=(寬, 高)` 換大小、`seed` 換細節）：
  - `tpl_watchers`：藍天草地、彎路、粉紅小屋，天上飄著大眼睛。
  - `tpl_corridor`：開窗的走廊、草地、黑斗篷星星頭、霧。
  - `tpl_mushroom(lines)`：黑底、棋盤地板通到紅門、兩排眼睛蘑菇、四行紅色重影字。
  - `tpl_dream`：粉紫色天空、彩虹、電視頭的小孩、飄著的開著的紅門、眼睛花。
  - `tpl_stairs(text)`：天上的木椅、通到天上的樓梯、一行紅字、很重的雜訊、左右黑邊。
  - `tpl_pool(lines)`：粉紅磁磚水道、兩行打字機似的字。
- **抽出來的美術風格**（每一條一個函數，可以單獨用在別的圖上）：
  - 低解析度背景：`lowres(img, factor, mode, colors)`。像一張小圖被硬放大；物件和背景解析度不一樣，這個落差是重點。
  - 粗糙的去背：`rough_cutout(img, seed, fringe, fringe_color, jag, pixel, chop)`。沒有柔邊、邊緣留一圈原來的白底或天空色、有的地方咬進去、有的角被一刀切掉、有的物件比背景還粗。
  - 小畫家的字：`paint_text(text, size, font_name, color, box, sx, sy)`。系統預設字型（新細明體、標楷體、Times、Arial、Comic Sans；`paint_font` 挑這台電腦有的）、純色（`PAINT_COLORS`）、沒有反鋸齒、隨手拉長壓扁、可以帶一塊不透明的底。`scribble(d, kind)` 是滑鼠畫的圈、箭頭、叉、底線。
  - 詭異的文本：`WEIRD_TEXTS` 七類（`system` 壞掉的系統訊息、`kind` 太親切的招呼、`ask` 問你記不記得、`order` 沒有理由的指示、`deny` 否定眼前的東西、`math` 數學版、`en` 英文短句），`pick_text(rng, kind)` 抽一句。都是自己寫的。
  - 配樂：`WEIRD_MUSIC_PROMPTS` 是五組給音樂生成工具的提示詞（`music_box` 空屋的音樂盒、`pool_hall` 泳池大廳、`radio_3pm` 午後三點的廣播、`checker_void` 棋盤虛空、`dream_lullaby` 夢核的搖籃曲），都是純音樂、無人聲。
  - 整張圖最後的髒法：`apply_look(img, look)`，`LOOKS` ＝ `clean`、`lowres`、`jpeg`、`gif`、`crt`、`photo`。
  - `roughen(k)`：把現成的 `Kitsch`（例如六個模板）套上前兩條。
- **混搭**：場景、物件、字各自獨立，任意組合。
  - `SCENES`（七個場景：`meadow`、`pastel`、`dusk`、`void`、`clouds`、`corridor`、`pool`）：名稱 → `f(size, seed)` → (背景圖, `{horizon, vanish, lane}`)。自己加場景就往這個字典加一項。
  - `PROPS`（十二種物件：`eye`、`house`、`door`、`door_open`、`mushroom`、`figure`、`child`、`flower`、`chair`、`window`、`exit_sign`、`tv`）：名稱 → (`f(高度, rng)` → 圖, 預設 `"float"` 飄著或 `"stand"` 站在地上, 高度佔畫面的比例)。自己加物件也是往字典加一項。
  - `compose(scene, props, text, size, seed, bg_res, rough, stairs, marks, grain)` → `Kitsch`。`props` 每項是 `"名稱"`、`("名稱", 個數)` 或 `dict(name=, n=, where=, x=, y=, depth=, scale=)`；站在地上的物件用 `place_ground` 算位置（遠的小、近的大，由遠到近疊）。`text` 給整數就從文本庫抽那麼多句。同一個 `seed` 結果相同。
  - `mix(seed, size)`：整張隨機配；配方存在 `.meta["recipe"]`，可以改一改再丟回 `compose(**recipe)`。
- **隨機擺放**（1.238.0）：六個模板的物件——眼睛、蘑菇、花、人、椅子——數量、大小、位置、角度都由 `seed` 決定，換一個 `seed` 就是另一張。
  - `layout="random"` 是預設；`layout="fixed"` 是原來手排的構圖（和 1.237.0 逐像素相同）。
  - `seed=None`：每次呼叫都不一樣；這次用的 seed 記在 `k.meta["seed"]`（`k.meta` 另有 `template`、`layout`），傳回去就能重現。
  - 數量想自己定：`n_eyes=`（`watchers`、`dream`）、`n_figures=`（`corridor`）、`rows=`（`mushroom`）、`n_flowers=`（`dream`）、`n_chairs=`（`stairs`）；給數字，或 `(最少, 最多)`。
  - 各模板會變的東西：

    | 模板 | 隨機的部分 |
    |---|---|
    | `watchers` | 眼睛 3–11 隻（大小、位置、角度、張開多少、虹膜）、小屋的位置與大小、路怎麼彎 |
    | `corridor` | 星星頭的人 1–4 個（遠近、左右、高矮）；圖層 `figure0`、`figure1`… |
    | `mushroom` | 蘑菇 2–5 排（大小、離中線多遠、傘上 1–7 隻眼睛、遠處偶爾缺一朵）、門的大小、字的位置與大小 |
    | `dream` | 雲裡的眼睛 4–10 隻、花 2–6 朵（大小、遠近）、小孩與門的位置和大小、彩虹、小路 |
    | `stairs` | 椅子 1–3 張（位置、遠近、大小、轉向）、樓梯從哪邊起與往哪邊彎、字的位置（離椅子最遠的地方）；圖層 `chair0`、`chair1`… |
    | `pool` | 沒有物件：從哪裡看進去、拱多高、水多深、磁磚多大、字的位置 |

  - `scatter(rng, n, box, r, aspect, gap, avoid, power)`：共用的「在一塊範圍裡隨機擺 n 個圓、盡量不重疊、避開指定的地方」；擠不下時不會少擺。
  - `compose` 的個數可以寫範圍：`("eye", (3, 8))`。`compose`／`mix` 的位置、大小、角度本來就由 `seed` 隨機決定（`mix` 連場景、物件種類、個數都是）。
  - 物件自己裡面的隨機（蘑菇傘上眼睛的位置、虹膜的紋路、花瓣）一直都由各自的 `seed` 決定。
- **調色盤**（1.237.0）：六個模板、`compose`、`mix`、`roughen` 都有 `pal=`，一個參數就把整張圖換成另一組顏色；不給就是原色（和以前逐像素相同）。
  - 寫法（`as_pal` 都認得）：
    - 內建的名稱 `WEIRD_PALS`（八組，每個角色都指定）：`sepia` 泛黃舊照片、`night` 半夜、`bloodmoon` 紅色的天、`acid` 顏色全部放錯、`mint` 薄荷泳池、`gameboy` 四階綠、`newsprint` 灰階加一個紅、`vapor` 蒸氣波。
    - combkit 調色盤庫的名稱（`swatch_pal`、`hk_pal`、`bm_pal`、`p2_pal`、`rain_pal`、`bang_dream_pal`、`flag_pal`、`punk_pal` 登記在 `art_kit.PAL` 的，例如 `"DONT_PANIC"`、`"HK_GREENPATH"`）。這一種會 import ManimGL。
    - `dict(sky="#200030", grass="#FF00AA")`：只換幾個角色，其餘照原色。`["#0B132B", "#3A506B", …]`：隨便一串色碼，`pal_from_colors` 自動分配。
    - `with use_palette("sepia"): …`：這一段裡畫的東西（`eye`、`house`、`compose`…）全部用這組；`set_palette` 是不會自動還原的版本；`"original"` 強制原色。
  - 角色（`ROLE_ANCHORS`，14 個）：灰階 `dark`／`stone`／`light`；有色的 `sky`／`haze`（天空下緣）／`grass`／`red`／`pink`／`yellow`／`orange`／`earth`／`violet`／`teal`；`cloud` 只給雲用。
  - 做法：模組裡每個顏色還是寫原配色的色碼，畫的時候經過 `pcol`：`role_of` 先判斷這個色碼在原配色裡是哪個角色（照 OKLab 的色相與明度；彩度很低的算灰階），
    再把「它比那個角色的基準色深多少、淡多少」搬到新顏色上（明度照折線對過去，黑還是黑、白還是白；色相跟新顏色走）。所以深草、淺草、屋子的木紋這些層次都留著。
    灰階的顏色沿著 `dark → stone → light` 內插。`lab`／`unlab` 是 sRGB ↔ OKLab，裝不下的顏色縮彩度。
  - `pal_from_colors(colors, bg, ink)`：最暗的當 `dark`、最亮的當 `light`（整組太淡或太深時自己補），`bg` 當天空，其餘角色照色相最接近的分；同一個顏色用第二次以後各調亮、調暗，免得兩種東西同色。
  - `palette_card(pal)`：一張色票。自己加一組內建的就往 `WEIRD_PALS` 加一項。
  - 限制：只換顏色，不換亮暗的安排——原圖是「亮的天、暗的門」，換完也是。調色盤庫的暗底調色盤會變成黑夜的天空。`apply_look` 的 `photo` 偏色和雜訊層不經過調色盤。
- **ManimGL**：和 `kitsch_fx` 一樣用 `k.mobs(height, folder, prefix)`，每個物件（每隻眼睛、每朵蘑菇、每行字）是一個 `ImageMobject`。眨眼用 `stretch(0.06, 1)` 再拉回來。`add_updater` 的函數只能有一個參數（多一個會被當成 `dt`），要帶別的值就用閉包。
- **怪核的五條規則**與做法上的經驗寫在模組開頭的說明裡。
- `check()`：地平面的深度公式、棋盤兩色與遠處的平均、長方體投影的寬度、拱形斷面的交點、眼睛（瞳孔、透明角落、瞇眼）、各物件的大小、重影字的大小、雜訊的平均透明度、六個模板、粗糙去背（透明度只有 0／255、白邊、切角）、小畫家的字、`place_ground`、`compose` 與 `mix` 的重現性、調色盤（OKLab 來回、角色判斷、基準色對到指定色、明暗順序不變、`with` 巢狀、各種寫法、六個模板換色後不同而且可重現、原色不受影響）、隨機擺放（`scatter` 不重疊且可重現、數量隨 seed 變、同 seed 同一張、`seed=None` 可重現、`layout="fixed"` 的圖層、個數範圍）（`python -m combkit.draw.weird_fx`，不產生檔案）。範例 `ex213`、`ex216`（調色盤）、`ex217`（隨機擺放）。只有透視投影，沒有 Sage 有對應函數的計算，所以沒有 Sage 對照。

### 4.2i″ `combkit.galton_watson`（1.236.0；numpy）＋怪核教學基底 `combkit.draw.weird_lesson`（ManimGL）

Galton–Watson 分支過程。整理自使用者的講義與動畫程式（外部素材 `D:\manim_assets\branching`，環境變數 `BRANCHING_ASSETS`）；12 幕的教學影片在 `manim\projects\gw_weird`。

- 有限後代分布（係數用 `Fraction` 就是精確的）：`TOY`＝$(\frac14,\frac14,\frac12)$（$m=\frac54$、$\sigma^2=\frac{11}{16}$、$q=\frac12$）、`mean`、`var`、`pgf`、`dpgf`、`pgf_iter(p, n)`（$f_n=f\circ\cdots\circ f$ 的係數，也就是 $Z_n$ 的整個分布）、`fn0`（$q_k=P(Z_k=0)$）、`ext_prob`（最小不動點）、`ext_prob_quadratic`、`mean_zn`／`var_zn`（公式）對 `moments_of`（直接從分布算）、`var_wn`／`var_w`（$W_n=Z_n/m^n$）。
- Poisson 後代：`pois_f`、`pois_q`、`pois_fn0`、`near_critical`（$1-q\approx2(m-1)/f''(1)$）。
- 兩個有封閉形式的例子：臨界幾何 `geo_f`／`geo_fn`（$\frac1{1-f_n(s)}=\frac1{1-s}+n$）、次臨界幾何 `sub_f`／`sub_fn`（準穩態分布 $2^{-k}$）；`phi(f, s)` 是 Kolmogorov 證明裡的「倒數的增量」。
- 總後代數：`dwass_pmf`（Otter–Dwass 公式）對 `progeny_series`（$h=s\,f(h)$ 疊代）、`borel_pmf`、`lukasiewicz`（探索過程）、`cycle_shifts`／`good_shift`（循環引理）、`tree_from_counts`。
- `gif_data(cache)`：照原來的 `make_gifs.py` 用同一個種子、同樣的順序抽樣，資料和那七支 GIF 完全相同（樹的 $Z_n$ = 1, 2, 4, 9, 13, 23, 39, 63）。
- `check()`：每個數字兩條路；`sage_check/galton_watson_sage.json` 和 SageMath 10.9 對照 14 項（`python -m combkit.galton_watson`，加 `--sim` 連模擬一起驗）。

| 函數 | Sage 用的是 |
|---|---|
| `pgf_iter`（$f_2$、$f_3$ 的係數）、`fn0` | `QQ[s]` 多項式的合成 |
| `var_zn` | $f_n$ 的導數：$f_n''(1)+f_n'(1)-f_n'(1)^2$ |
| `ext_prob_quadratic` | 多項式的 `roots()` |
| `pois_q` | `lambert_w`：$q=-W(-me^{-m})/m$ |
| `pois_fn0` | `RealField(200)` 疊代 |
| `geo_fn`、`sub_fn` | 符號合成後 `simplify_full` |
| `dwass_pmf` | 冪級數反演 `(h/f(h)).reverse()`（Lagrange 反演） |
| `borel_pmf` | `(h e^{-mh}).reverse()` 的係數 $(mk)^{k-1}/k!$ |

Sage 沒有對應函數的：`cycle_shifts`／`good_shift`（循環引理；用暴力列舉 300 組核對）、`lukasiewicz`、`tree_from_counts`、`gif_data`（模擬；和原 GIF 上的數字核對）。

**`combkit.draw.weird_lesson`**：怪核風格的教學影片基底。背景、裝飾字、眼睛照怪核畫（`weird_fx.compose`，低解析度、粗糙去背、可以糊）；
要讀的東西放在白紙或 Windows 95 視窗上，黑字、不糊、不加雜訊。

- `WeirdLesson(Scene)`：`backdrop(scene, props, seed, …)`（換背景，硬切＋幾格雜訊；圖存在 `cache_dir`）、`title`、`deco`（裝飾字，可以糊）、`eye`（會眨眼）、`person`（電視頭小孩）。
- 看得清楚的元件：`tex`、`text`、`line`（中文與公式混排）、`paper`／`formula`（白紙）、`win95`（Windows 95 視窗；`.inner` 放圖）、`axes`／`ticks`（黑色座標軸）。
- `say`（黑底白字的字幕，照字數自動停）、`pop`、`clear_stage(glitch=)`、`glitch`、`flash_text`。
- `gif(path, height)`／`play_gif`：把現成的 GIF 放進視窗裡一格一格播。
- `family_tree(par, width, height, radial)`：家族樹（`.nodes`、`.edges`、`.pos`）。
- 顏色：`INK`、`PAPER`、`PRED`、`PBLUE`、`PGREEN`、`PPINK`、`PORANGE`、`PYELLOW`，`SUB`／`CRI`／`SUP`。
- 注意：方法不能叫 `window`（ManimGL 的 `Scene.window` 是視窗物件）。
- `eyes(n, seed, box, h, avoid)`（1.238.0）：隨機擺幾隻會眨眼的眼睛——數量（預設 2–6 隻）、大小、位置、虹膜、看的方向都由 `seed` 決定；`avoid=[(x, y, r)]` 避開公式的位置。回傳的 Group 有 `.spots`。`backdrop` 的物件個數也可以寫範圍：`("mushroom", (1, 3))`。
- 調色盤（1.237.0）：類別屬性 `palette = "night"`（寫法同 `weird_fx.as_pal`）把怪核那一層——背景、標題、裝飾字、眼睛、電視頭小孩、閃字——換成那組顏色；白紙、黑字、Windows 95 視窗、字幕**不換**（公式要看得清楚）。`self.set_palette(p)` 在場景中途換，`self.c(色碼)` 給自己畫的向量圖用。原色時快取的檔名和以前一樣，所以 `gw_weird` 現有的快取不受影響。
- `check()`（`python -m combkit.draw.weird_lesson`）：座標換算、家族樹的排版、調色盤。範例 `ex215`、`ex216`。

### 4.2i‴ `combkit.threshold_sde`（1.239.0；numpy＋scipy）＋有聲的怪核教學影片 `combkit.draw.weird_film`／`combkit.draw.weird_sound`

門檻擴散 $dX=(\beta_{k0}+\beta_{k1}X)\,dt+\sigma_kX^\gamma\,dW$（$r_{k-1}<X\le r_k$）與近似最大概似估計 AMLE。
整理自使用者的講義「門檻擴散與 AMLE：從擲硬幣到傳播子」（`C:\MyFortran\workspall\r1r2_v2\feynman_amle`）與其中 Fortran 估計程式的 Python 對照；12 幕的教學影片在 `manim\projects\amle_weird`。

- 真值（Fortran 程式的模擬設定）：`TRUE_R`＝(1.00, 1.23, 1.45)、`TRUE_B`、`TRUE_S`、`GAMMA`＝½、`DT`＝0.01、`X0`、`N_OBS`；`regime`、`centres`（每段 drift 的中心 0.885、1.115、1.34、1.56）、`drift`、`diffusion`。
- 模擬：`simulate`（Euler–Maruyama 的一條路徑）、`simulate_ensemble`（很多條同時走）、`riemann_sums(W)`（$\sum W_i\Delta W_i$ 的左端點與中點兩種和）。
- 平穩密度（$J=0$；Itô 規則下在門檻連續的是 $\sigma^2\pi$）：`phi`、`log_kappa`（$\kappa$ 遞迴）、`stationary`／`log_stationary`、`stationary_density`（格點、$\pi$、各段質量）、`jump_ratios`（$\pi(r_k^+)/\pi(r_k^-)=\sigma_k^2/\sigma_{k+1}^2$）、
  `gamma_params`／`masses_gamma`（$\gamma=\frac12$ 時每段是 Gamma 分布的一截；質量 0.318、0.321、0.157、0.203）、`two_sigma_ou`（$A=4/(3\sqrt\pi)$、質量 $\frac23,\frac13$）、`two_threshold_ou`。
- AMLE：`increments`、`fit_fixed(X, r)`（固定門檻時 $\beta$、$\sigma$ 的閉式解）、`neg2loglik`、`candidates`（分位數網格）、`search`（窮舉 $\binom{30}{3}=4060$ 組，照 Fortran 的順序）、`search_fast`（排序＋前綴和，每組 $O(1)$）、`n_params`＝$4K+3$、`aic`／`bic`／`hqic`。
- 其他：`euler_kernel`、`cross_prob(a)`（反射原理）、`mfpt(x, lo, hi, mu, sig2)`（平均首達時間，係數可以分段）、`mehler(x, tau)`。
- `check()`（`python -m combkit.threshold_sde`）：讀 `sage_check/threshold_sde_sage.json` 和 SageMath 10.9 對照 20 項。

| 函數 | Sage 用的是 |
|---|---|
| `masses_gamma`、`stationary_density` | 有理數參數＋`RealField(200)` 的 `gamma_inc`，再用 `numerical_integral` 驗一次 |
| `log_kappa`、`gamma_params` | `QQ` 參數照定義算，`RealField(200)` |
| `two_sigma_ou`、`two_threshold_ou` | 符號積分 `integrate` |
| `search_count` | `binomial(30, 3)` |
| `cross_prob` | `erfc` |
| `mfpt`（常數係數的習題） | `QQ` 上的線性方程組 `solve_right`，$5/32$ |
| `mehler` | 代回 $\partial_\tau\psi=\frac12\psi''-\frac12x^2\psi$，餘式化簡為 0 |
| 恆等式 $E\,e^{W_t}=e^{t/2}$、$E(\Delta W)^4=3\Delta^2$ | `desolve`、`integrate` |

Sage 沒有對應函數的（沒有和 Sage 的函數對照，用第二種算法驗算）：`fit_fixed`（擾動 40 次都變差）、`search` 對 `search_fast`、`simulate_ensemble`（四段的比例對平穩質量）、
OU 的 `mfpt`（模組用 scale／speed 的積分公式，Sage 腳本裡另寫 RK4 打靶，都是 0.7731）。門檻搜尋另外在 Fortran 的資料檔上和 Fortran 的輸出比過（見 `manim\projects\amle_weird\codes\README.md`）。

**`combkit.draw.weird_film`**（ManimGL）：`FilmScene` 是 `WeirdLesson` 的子類別，白紙、Win95 視窗、字幕、裝飾字都照舊，多了：

- `rand_backdrop(text, lines, seed, pal, kind, dark, cut)`：背景的調色盤和構圖都抽籤。調色盤從 `pal_pool`（原色＋`WEIRD_PALS` 八組）抽、不和上一段相同；
  `tpl_share`（預設 0.5）的機率用六個怪核模板之一（`layout="random"`），其餘是七個場景的隨機混搭加道具。亂數由 `film_seed`、類別名稱、第幾段決定，所以每次輸出都一樣；
  抽到什麼記在 `self.looks`。背景上的句子從類別屬性 `weird_lines` 抽。不開視窗也能算：`pick_look(look_rng(film_seed, 類別名稱, 段))`。
- `say(..., speak=None)`：字幕同時合成旁白（`combkit.voice.synth`，edge-tts，要連網；wav 快取在 `voice_dir`），**下一句之前會等這一句念完**，所以不用自己給 `wait`，影片長度由旁白決定。
  字幕裡有 `$...$` 時給 `speak="整句的念法"`。環境變數 `WEIRD_VOICE=0`：不合成、長度用字數估（排版試跑用）。
- 英文字幕（1.240.0）：類別屬性 `subs = load_subs(資料夾)`。資料夾裡每個 json 是一串 `{"zh": 字幕各段接起來的字, "en": 英文}`（或直接 `{中文: 英文}`）；
  查得到的句子，中文字幕下面多一行小字英文（`en_size=17`、`en_font="Arial"`、`en_color`），黑底一起包住。英文也記進 `cues.json`，`make_film` 另寫 `.en.srt`。
  環境變數 `WEIRD_EN=0` 不畫。英文只影響畫面，旁白不變。
- 音效提示：換背景、清舞台、雜訊、閃字、標題、`pop`、`play`、`cutaway` 自動記；另外可以 `self.sfx("coin")`。輸出時寫 `<影片檔名>.cues.json`（旁白與音效的時刻、每一段的樣子）。
- 低影格率（`--fps 6`）：雜訊畫面至少兩格。`tag(height, fps)` 是輸出檔名的尾巴（`_720p6`）。
- 小工具：`card(*rows, title=)`（幾列排在白紙或視窗上）、`reveal(card, says)`（一列一列出現，各配一句旁白）、`table(rows)`；`plot(xr, yr, size, pos, xs, ys, title=)`（一張圖：左軸與下軸交在範圍的左下角。ManimGL 的 `Axes` 兩條軸一定交在 (0, 0)，範圍不含 0 時軸會跑到圖外面，所以這裡只拿它換座標、軸自己畫）、`curve`／`hist`／`dots`／`vline`／`area`（把資料畫上去）。
- `check()`（`python -m combkit.draw.weird_film`）：檔名尾巴、字幕→念法、抽籤（可重現、調色盤不連續重複、模板約佔一半）。

**`combkit.draw.weird_sound`**（numpy＋scipy；接片要 ffmpeg）：把 `cues.json` 變成聲音。

- `sfx(name, dur, rng)`：14 種合成音效（`start`、`cut`、`clear`、`glitch`、`flash`、`pop`、`title`、`move`、`reel`、`tick`、`coin`、`step`、`ding`、`buzz`），沒有外部音效檔；音量表 `GAIN`。
- `weird_voice(x, amount)`：把旁白弄得機械、怪一點（磁帶飄移、52 Hz 環形調變、梳狀濾波、降取樣、窄頻）；`amount=0` 是原聲，長度與峰值不變。
- `scene_tracks(cues, seconds, voice_dir)` → 一幕的（旁白軌, 音效＋白雜訊軌）；白雜訊的大小是 `HISS`（RMS 0.011，約 −39 dBFS）。
- `make_music(path, music_dir, playlist, finale, total)`：曲目輪流接到夠長、交叉淡化 3 秒、最後一首剛好在片尾結束、響度 −23 LUFS。
- `make_film(files, out, music_dir, playlist, finale, voice_dir, weird=0.6, hiss=, pitch=1.0, caption=)`：無損接片 → 旁白軌＋音效軌＋配樂（旁白出聲時音樂讓一點）→ 混音、限幅；
  另寫 `<out>.srt` 與 `<out>_chapters.txt`。`music_dir=None` 就不加配樂。`pitch=0.94` 把旁白降一點音高（長度不變）。只改聲音不用重出畫面。
- `plain_tex(s)`：字幕裡的 TeX → `.srt` 用的純文字（`\ell` → ℓ、`\sqrt{\tau}` → √τ、`x^2` → x²）；`make_film` 的 `caption` 預設用它。
- 背景的隨機摩斯密碼（1.240.0）：`make_film(..., morse_words=["saran", "sos 73"], morse_seed=0, morse_gap=(45, 110), morse_level=0.045)`。
  給的字（英文字母、數字、空白）輪流出現，每一輪重新洗牌；每一則的間隔、速度（13–20 wpm）、音高（480–960 Hz）、音量（×0.7–1.3）都隨機，同一個 `morse_seed` 排出來的一樣。
  聲音加在音效軌（約 −27 dBFS，比旁白小很多），每一則的時刻寫在 `<out>_morse.txt`。
  單獨用：`morse(text, unit, freq)`（聲音，峰值 1）、`morse_units(text)`、`morse_decode(x, unit)`（解回字，檢查用）、`morse_plan(total, words, seed)`（排程）。
- 加速與縮放（1.242.0）：`make_film(..., speed=1.5, height=720)`。旁白整條用 atempo 加快（音高不變），音效照縮短後的時刻重排，配樂不加快；`speed=1` 時行為不變。
- `check()`（`python -m combkit.draw.weird_sound`，不需要 ffmpeg）。範例 `ex218`。

### 4.2i⁗ `combkit.weird_beamer`（1.241.0；純 Python＋LaTeX，不需要 ManimGL）：把任何 beamer 變成怪核

來源：amle_weird 計畫把 53 分鐘的影片做成 12 頁 304 KB 的 beamer（`manim\projects\amle_weird\beamer\`）。樣式抽出來變成一個 beamer 主題檔，
之後任何一份 beamer 加一行就能套用。

**主題檔** `combkit/data/weird_beamer/beamerthemeweirdcore.sty`（選項與指令的完整說明在檔案開頭的註解）：

- 背景全部用 TikZ 畫：天空漸層、透視的棋盤地板、雲、眼睛、最下面兩句沒有上下文的話（中文在便條色的底上、英文用 Comic Sans）。
  每頁自動換一組調色盤（`weird_fx` 的九組：`vapor`、`original`、`night`、`gameboy`、`mint`、`bloodmoon`、`newsprint`、`sepia`、`acid`），
  眼睛和雲的位置用頁碼當亂數種子。
- `frametitle` 變成 Windows 95 的標題列（右邊是 `framesubtitle` 和頁碼）；內容在一個白色的大視窗裡（白底預設 94% 不透明，背景會淡淡透出來）；
  `block`／`alertblock`／`exampleblock`／定理是有硬陰影的白紙；`itemize`／`enumerate` 的記號是重點色的小方塊；標題頁是三層錯開的大字。
- 選項：`compact`（沒有大視窗，內容自己放進 `B` 環境的白紙方塊，邊界 4 mm；「頁數越少越好」時用）、`pal=cycle|random|名稱`、`seed=`、`eyes=`、`clouds=`、
  `opacity=`、`cjkfont=`、`keepfonts`、`nodeco`、`nozh`。
- 每頁自己指定（寫在 `\begin{frame}` 前）：`\wcpal{night}`、`\wcdeco{中文}{ENGLISH}`、`\look{night}{中文}{ENGLISH}`。
  自己加調色盤：`\newcommand\palmine{\setpal{…九個 HTML 色碼…}}` 然後 `\wcpal{mine}` 或 `pal=mine`。
- 另外提供：`\begin{B}{編號}{小標}…\end{B}`（一段一張白紙，7pt）、`col`（兩欄）、`\wctitlebar{左}{右}`、`\kb{式子}`（紅框）、`\R`、`\Bl`、`\fb`（不斷行的粗體）、`\wcbold`（會斷行的粗體）。
- 用 xelatex 編兩次（16:9 和 4:3 都試過）。lualatex、pdflatex 只用一份英文投影片試過，編得過：兩者都沒有背景上的中文句子，pdflatex 沒有 Comic Sans，lualatex 的 `\wcbold` 是真的粗體。

**PDF 為什麼小**（同一份 12 頁投影片量的）：不放點陣圖；中文只嵌一套字型（微軟正黑體 449 KB、新細明體 348 KB、細明體 347 KB、標楷體 282 KB，所以預設標楷體）；
粗體不用真的粗體也不用 xeCJK 的 `AutoFakeBold`（各多嵌一套中文字，多 70–125 KB），改成 `\fb`（同一段字錯開印兩次）或 `\wcbold`（描邊）；
英數用 Latin Modern、數學用 Computer Modern（beamer 的 serif 字型主題會把數學字母換成內文字型，要 `professionalfonts` 加 fontspec 的 `no-math`，主題已經做了）。

**`combkit.weird_beamer`**：

- `python -m combkit.weird_beamer 某份.tex [--pal random --seed 3 --opacity 1 --compact --nodeco …]`：自動轉檔。不改原檔，另外寫 `<檔名>_weird.tex`、
  把主題檔放到旁邊、編譯兩次，印出頁數、大小、超出邊界幾處、缺字幾個。它把原來的 `\usetheme`、`\usecolortheme`、`\usefonttheme`、`\useinnertheme`、`\useoutertheme` 註解掉，
  在 `\begin{document}` 前插入 `\usetheme[…]{weirdcore}`；原檔自己設顏色、字型、背景的那幾行不動，只列出來提醒。
- `python -m combkit.weird_beamer --install 資料夾`：只複製主題檔。`--demo 資料夾`：寫一份四頁的範例 `weird_demo.tex` 並編譯。
- 程式裡：`install(folder)`、`convert(tex, pal=…)`（傳回 `dict(tex, pdf, pages, kb, overfull, missing, notes)`）、`convert_text(src, options)`、`theme_options(...)`、`guess_engine(src)`、`compile_tex(tex, engine, runs)`、`demo(folder)`。
- `check()`（`python -m combkit.weird_beamer`，不需要 LaTeX）；加 `--tex` 會真的用 xelatex 編範例和一份轉檔。範例 `ex219`。

**轉完要自己看的**：自動轉檔只換樣式，不會重排內容。原來排得很滿的頁面可能超出視窗下緣（視窗比原來的版面矮約 1.2 cm）；
原檔自己設的深色配色（白字）要手動拿掉；`\fb` 和標題列的字不會斷行，太長會超出去。要做「一幕一頁」那種緊湊版，內容要重寫成 `B` 方塊，轉檔工具做不到。

### 4.2i⁗′ `combkit.draw.transitions`（1.243.0；ManimGL）：100 種轉場

給以後所有計畫用的換頁轉場，十大類、每類十種。不需要外部素材；全部用 ManimGL 的 VMobject 畫。

```python
from combkit.draw.transitions import play_transition, TransitionMixin, TRANSITIONS, find, pick
play_transition(self, old, new, "iris_star")          # 名稱
play_transition(self, old, new, 24, run_time=1.4)     # 編號 1–100
play_transition(self, old, new, "random", seed=7, family="光圈")   # 隨機（可限定類別）
play_transition(self, None, new, "wipe_lr")           # 片頭：沒有舊畫面

class MyScene(TransitionMixin, Scene):                # self.go(new, how) 自動記住目前畫面
    def construct(self):
        self.go(slide1, "fade_black")
        self.go(slide2, "shatter")
```

- `old`、`new` 是任何 Mobject（通常是一整頁的 `VGroup`）。轉場只動複本：播完 `old` 從場景移除、`new` 加進場景，兩者本身不變，可以再用。
- 選項：`run_time`（每種有自己的預設，約 0.8–1.8 秒）、`color`（遮板顏色，預設是場景背景色）、`accents`（點綴色五個，預設 `ACCENTS`；可以傳任何 combkit 調色盤的顏色）、`seed`（帶隨機的轉場可重現）。
- 清單：`TRANSITIONS`（編號、名稱、中文名、類別、預設秒數）、`KEYS`、`FAMILIES`、`find(how)`、`pick(seed, family, exclude)`、`catalogue()`（印成表）。

| 編號 | 類別 | 內容 |
|---|---|---|
| 1–10 | 擦除 | 由左、右、下、上、斜向擦入，左右／上下對開門，寬銀幕黑邊，時鐘，波浪 |
| 11–20 | 遮板 | 百葉窗（橫、直、斜），錯落長條，彩色疊板，棋盤格，隨機、對角、螺旋方塊，六角磚 |
| 21–30 | 光圈 | 圓、方、菱形、星、心、六角、三角光圈，同心圓環，墨滴，泡泡 |
| 31–40 | 推移 | 向左右上下推，新頁蓋上，舊頁滑落，左右裂開，旋轉木馬，彈性推移，甩鏡 |
| 41–50 | 縮放 | 穿越放大，後退縮小，旋轉放大，縮成一點，九十度翻轉，滾動，鏡頭推近，鏡頭旋轉，盪出，螺旋吸入 |
| 51–60 | 翻轉 | 水平／垂直翻牌，立方體，雙門，手風琴，翻頁，向後倒，翻板，骨牌，摺角 |
| 61–70 | 溶解 | 交叉溶解，淡出黑、白、彩色，像素溶解，逐件淡出，柔光帶，閃光硬切，色洗，頻閃 |
| 71–80 | 粒子 | 碎裂，化為灰燼，飛入組合，炸開再組合，重力掉落，漩渦，彩紙，沙落，磁吸，形狀變形 |
| 81–90 | 扭曲 | 水波，扭轉，融化，魚眼，吸入，旗幟，斜切，果凍，拉長閃切，電視關機 |
| 91–100 | 故障 | 紅藍錯位，橫切錯位，錄影帶跳軌，雜訊，底片燒灼，漏光，漫畫爆炸，速度線，字元雨，心跳 |

每一種的樣子看 `TRANSITIONS.png`（10×10 總覽，每格是轉場進行到 35% 的畫面）或 `examples/renders/ex220_transitions.mp4`（100 種依序播一次，約 3 分鐘）。

寫法與注意事項：

- ManimGL 沒有裁切遮罩，「遮住再露出」的轉場用遮板（`fix_in_frame`、`z_index` 900）：關上 → 換內容 → 打開。光圈類打開時用中間挖洞的遮板：本機 ManimGL 用環繞數填色，洞的方向要和外框相反（`set_poly(vm, outer, holes=[...])` 會自動反轉）。字幕之類要蓋在轉場上面的東西，`z_index` 設 1000 以上。
- 「動內容」的轉場用 `Snap`：記下每個子物件的原始點與不透明度，每一格從原始值重算；淡入淡出用乘法，原本沒填色的圖形不會被填上。
- 碎裂、粒子類以葉子子物件為碎片（`Text` 的每個字、`Tex` 的每個符號），不到 10 片時另外撒三角碎片。
- 頁面本身沒有底色時，滑動類（35 新頁蓋上、36 舊頁滑落、56 翻頁）會自動在頁面下墊一塊背景色的底板，才蓋得住底下那一頁。
- 鏡頭類（47、48）動 `scene.frame`，每一格都從原始畫框重算，播完還原。不要用 `frame.set_height()` 一格一格改：本機版本連續呼叫會把畫框高度縮成 0，之後整片全黑。
- 不是 3D：翻轉類用壓縮寬度假裝透視。場景若已經轉過 3D 鏡頭，遮板仍然是 `fix_in_frame`，但內容的變形是在畫面平面上做。
- `check()`（`python -m combkit.draw.transitions`）：清單（100 種、編號連續、名稱不重複、每類十種）與幾何小函數（多邊形方向、半平面裁切、緩動函數端點）。畫面要跑範例 `ex220`。
- 工具 `tools/transition_sheet.py`：從 `ex220` 的影片與時刻表做 10×10 總覽圖，或加 `--family 資料夾` 每類一張（每種三格：25%、50%、75%）。

### 4.2z92 `combkit.nv_core`＋`combkit.draw.nv_draw`（numpy／scipy；畫圖要 ManimGL）

Saiphet & Braun, *Simulation of the dissipative dynamics of strongly interacting NV centers with tensor networks*, PRA 111, 022604 (2025)（atom_zen 專案的動畫 Z01–Z08；正本在 `manim\projects\atom_zen\codes\utils\`，用 `tools/sync_from_atom_zen.py` 同步）。單位：rad/μs、μs、nm，ħ = 1，基底 |+1⟩, |0⟩, |−1⟩。

- 常數與幾何：`j0_mhz_nm3()`（μ0(gμ_B)²/(4πh) = 51.92 MHz·nm³，論文 52）、`q_factor()`（鏈 (1,1,0)、主軸 [111] → 1）、`c_dip(r)`、`magic_angle()`、`levels_lab(b)`、`odmr_lines(B)`、`b_field_mT()`（7.27 mT）。
- 模型：`hamiltonian(N, r, preset, omega_mult, full_dip)`＝式 (3)＋全對全 (5)（`full_dip=True` 用式 (4)）；`evolve_pure`（對角化）、`evolve_rho`（去相位主方程，Strang 分裂，每步 1 ns）、`rabi_curve`、`lab_frame_check`（式 (1) 直接積分，驗證 (3) 是它的 RWA）。
- 張量網路：`vectorize_rho`、`bond_svals`、`mps_svals`／`mpdo_svals`、`opee`（式 (12)，`normalize` 選除不除純度）、`ent_entropy`、`to_mps`／`from_mps`、`truncate_chain`、`truncation_error`（式 (11)）。
- QFI：`qfi`（特徵分解）、`qfi_pure`（4 Var）、`sld`（式 (14)）、`qfi_variational`（式 (15)）、`ghz_qfi`（N² 與 N）。
- **`PRESETS`**：`"eq"` 照論文式 (3)(5)；`"paper"`（Rabi 角頻率 √2Ω、偶極 ×½）才和論文圖 8、9 的峰位與趨勢對上——整理者的數值觀察，見模組 docstring。
- `load_data()` 讀 `data/nv_data.npz`（QFI(t)、opEE、純度、截斷誤差、奇異值；`compute_data()` 重算約 20 分鐘，`update_data()` 只重算截斷部分）。
- `check()` 56 項（每個數字兩法；`sage_check/nv_core_sage.json` 和 SageMath 10.9 對照 J₀、q、魔角、C_dip、能階、Rabi、opEE = 2S、GHZ）。
- `draw/nv_draw.py`：`R_COLORS`（和論文圖同色）、`level_diagram`、`nv_center`、`nv_chain`、`tn_chain`（MPS／MPO／MPDO）、`plot_frame`、`curve`、`sv_bars`、`dim_bar`、`legend`。ManimGL 1.7.2 的 `Dot`、`Circle` 要寫 `fill_color=`／`stroke_color=`，`color=` 無效。
- 範例 `ex200`。

## 5. 範例（`examples/`）

| 檔案 | 內容 | 執行（在 `examples\` 裡） |
|---|---|---|
| `ex01_dyck_paths.py` | 算出 n=3 的 5 條 Dyck 路徑並和暴力列舉比對，再上色畫出 | `manimgl ex01_dyck_paths.py DyckPathsExample` |
| `ex02_row_insertion.py` | Fulton p.7 的列插入：算出新表與擠壓路徑，畫出前後兩個 Young 表並標出路徑 | `manimgl ex02_row_insertion.py RowInsertionExample` |
| `ex03_tikz_figure.py` | 不用 manim：產生五邊形三角剖分＋Dyck 路徑的 TikZ 圖 | `python ex03_tikz_figure.py`，再 `xelatex ex03_tikz_figure.tex` |
| `ex04_rsk.py` | R-S-K：算出排列 4 1 3 5 2 的 (P, Q) 並確認能還原，再逐步畫出 P 長大、Q 記錄步數 | `manimgl ex04_rsk.py RSKExample` |
| `ex06_specht.py` | Specht 模組：$\lambda=(2,1)$ 的 $v_T=\{T\}-\{(13)T\}$ 與 $\rho(12)$ 的矩陣 | `manimgl ex06_specht.py SpechtExample` |
| `ex07_schur_module.py` | Schur 模（Fulton 第 8 章）：$\lambda=(2,1)$、$m=3$ 的 8 個半標準表按權重分 7 堆，合起來是 $s_{(2,1)}(x_1,x_2,x_3)$ | `manimgl ex07_schur_module.py SchurModuleExample` |
| `ex08_raney_cycle.py` | Raney 的循環引理：$\sigma=0020030$（秩 $-2$）的 7 種循環讀法中恰有 2 種是 2 字列，各畫成 Chu 講義的路徑；雙重計數得 $L(2;0,1,1)=12$ | `manimgl ex08_raney_cycle.py RaneyCycleExample` |
| `ex11_random_trees.py` | 用循環引理產生均勻隨機的樹：組成 $(1;0,2,1)$ 的 21 個字中抽 4 次，畫出打亂的字串 → 字 → 樹 → 運算式 | `manimgl ex11_random_trees.py RandomTreesExample` |
| `ex12_schubert.py` | Schubert 胞腔與 pipe dream（Fulton 第 9–10 章）：$w=21543$ 的列梯形矩陣（星號數 = 逆序數）、$S_3$ 的 Bruhat 序、$\mathfrak S_{21543}$ 裡係數 2 的兩張 pipe dream | `manimgl ex12_schubert.py SchubertExample` |
| `ex13_evacuation_keys.py` | evacuation 與鑰匙（Fulton 附錄 A）：書上 p.184 的 $T\mapsto T^*$、p.210 的 $K_-(T)$、$T$、$K_+(T)$ | `manimgl ex13_evacuation_keys.py EvacuationKeysExample` |
| `ex10_raney_lemma.py` | 整數序列的 Raney 引理：$x=(2,-1,-3,1,2)$ 的 5 種循環讀法中只有從最後一個最低點開始的是好讀法；加強版的正點數 $3,1,2,5,4$ | `manimgl ex10_raney_lemma.py RaneyLemmaExample` |
| `ex09_wick_moments.py` | 不用 manim：6 點的 15 種配對裡 5 種不交叉；GOE 的 $\frac1N\mathbb{E}\,\mathrm{Tr}\, J^4=2+5/N+5/N^2$；$k=3$ 的樹形閉路徑 ↔ Dyck ↔ 平面樹 ↔ 配對，畫成 TikZ | `python ex09_wick_moments.py`，再 `xelatex ex09_wick_moments.tex` |
| `ex05_lr_rule.py` | LR 規則：(3,2,1)/(2,1) 上內容 (2,1) 的 3 個斜表裡有 2 個 LR 斜表 = $s_{(2,1)}^2$ 裡 $s_{(3,2,1)}$ 的係數 | `manimgl ex05_lr_rule.py LRRuleExample` |
| `ex14_random_walk.py` | 一維隨機漫步（Rudnick & Gaspari 第 1 章）：十次擲幣 HTHHTHTTHH 的走法圖、40 條路線與 $\pm\sqrt N$ 包絡、$N=10$ 的二項分布（$C(10,0)=252$）與高斯曲線 | `manimgl ex14_random_walk.py RandomWalkExample` |
| `ex15_lattice_gf.py` | 格子上的漫步（Rudnick & Gaspari 第 2 章）：正方格子 $N=4$ 的走法數格子（回到原點 36＝遞迴＝兩枚硬幣＝布里淵區積分）、$(\chi/4)^4$ 的熱圖、sc／bcc／fcc 的最近鄰 | `manimgl ex15_lattice_gf.py LatticeGFExample` |
| `ex16_recurrence.py` | 回家與維度（Rudnick & Gaspari 第 3 章）：一維從不回家的走法 1…252（生成函數＝暴力列舉）、二維 400 步的足跡（159 個點）、一二三維 1000 步還沒回家的機率 0.0252／0.3218／0.6685、sc／bcc／fcc 的逃脫機率（Watson 積分） | `manimgl ex16_recurrence.py RecurrenceExample` |
| `ex17_image_walker.py` | 鏡像走路人與吸收牆（Rudnick & Gaspari 第 4 章）：碰過牆的路線 $1\to0\to1\to2\to3$ 與它的鏡像路線、$x_0=3$ 的存活機率 0.6562／0.2356／0.0756 vs $x_0\sqrt{2/\pi N}$、一維穩定態的帳篷 1.2、2.4、1.6、0.8 與流進兩牆的 3/5、2/5 | `manimgl ex17_image_walker.py ImageWalkerExample` |
| `ex18_persistent_walk.py` | 有慣性的漫步與電報方程（Rudnick & Gaspari 第 5 章）：$Q=\frac34$ 與 $\frac14$ 走 20 步的精確分布（變異數 56.00／7.11 vs $NQ/(1-Q)$ 60／6.67）與高斯、持續長度 3 與 1/3、電報方程 $t=1,3,8$ 的分布與尖峰重量 0.1839／0.02489／0.0001677 | `manimgl ex18_persistent_walk.py PersistentWalkExample` |
| `ex19_walk_shape.py` | 隨機漫步的形狀（Rudnick & Gaspari 第 6 章）：「東東北西」的 $T=\frac1{25}\begin{pmatrix}14&3\\3&6\end{pmatrix}$（定義式＝Kramers），二維 1000 步的重心與主軸（$R_1^2=258.8$、$R_2^2=31.6$，旋轉不變）、三維 2 萬條 100 步的個別非球度直方圖、$A_3=\frac{10}{19}$ vs 模擬 0.5231、$A'_3=0.394274$ | `manimgl ex19_walk_shape.py WalkShapeExample` |
| `ex20_saw_flory.py` | 自迴避漫步與 Flory 指數（Rudnick & Gaspari 第 7 章）：二維精確列舉 $c_N$（DFS＝文獻＝暴力）、$\langle R^2\rangle$ 對 $N$ 的點 vs 普通漫步的直線 $N$ 與 $N^{3/2}$（$\langle R^2\rangle_{14}=42.79$、$2\nu_{\rm eff}=1.4556$）、固定種子的 10 步自迴避／普通漫步足跡、$1-f$ 部分和 $256\to28\to124\to96\to100=c_4$、Flory $\nu=\frac3{d+2}$ | `manimgl ex20_saw_flory.py SawFloryExample` |
| `ex21_scaling_collapse.py` | 標度入門（Rudnick & Gaspari 第 8 章）：一維格子 $g(z;q)$ 在 $z_c-z=0.1,0.05,0.01$ 的三條曲線（$g(z;0)=5,10,50$）塌縮成 $(z_c-z)g=\frac2{4+x^2}$、長尾巴步伐的寬度 $\propto N$（1822 vs 28.06）、最陡下降更正版 $e^{-x^2/42}$ vs 書上 $e^{-x^2/21}$（$N=20$、$x=8$：0.2098 精確）、上臨界維度 $N^{(4-d)/2}$ | `manimgl ex21_scaling_collapse.py ScalingCollapseExample` |
| `ex22_ising_scaling.py` | 臨界現象與 $n\to0$（Rudnick & Gaspari 第 9 章）：平均場 vs 二維 Ising（Onsager）的 $M_s(T)$（log–log 斜率 $\beta=0.5000$、0.1250）、Landau 雙井 $r=1,0,-1$（谷底 $m^*=\pm1$）、一維 Ising $\chi=e^{2K}=7.3891$、三組指數的標度律、Metropolis 翻轉等待 133、608、2151 sweep、$2\times3$ 梯子上 $n\to0$ 只剩自迴避路徑（$K+K^3+K^5=0.65625$） | `manimgl ex22_ising_scaling.py IsingScalingExample` |
| `ex23_torus_saw.py` | 關在盒子裡的自迴避漫步（Rudnick & Gaspari 第 10 章）：4×4 環面的 $c_N$（$N<4$ 與無限平面相同，$N=4$ 少 4 條，走滿 16 格 5712 條，$16\times5712=91392$＝四維 Gray 碼）、一條走滿的漫步（越界的一步拆成兩個半段）、3×3、4×4、5×5 的步數密度 $\rho(z)=\langle N\rangle/V$（漲落峰 $z^*=0.4443$、0.4380、0.4272 往 $z_c$ 移） | `manimgl ex23_torus_saw.py TorusSawExample` |
| `ex24_decimation_flow.py` | 重整化的流（Rudnick & Gaspari 第 11 章）：一維 Ising 環的 $Z$（$N=4,8$；暴力＝轉移矩陣＝抽格連乘 121.2329、9160.4387）、$K_n$：1、0.6625、0.3501、0.1137 → 0，$x=e^{-2K}$ 的蛛網 $x'=\frac{2x}{1+x^2}$ 流向 1；一維 Gaussian 鏈 $r''=r(r+4)$ 的蛛網 0.05 → 0.2025 → 0.8510 → 4.1282（小 $r$ 時每次 ×4 ⇒ $\Lambda_r=2$、$\nu=\frac12$） | `manimgl ex24_decimation_flow.py DecimationFlowExample` |
| `ex25_wilson_fisher.py` | Wilson–Fisher 不動點（Rudnick & Gaspari 第 12 章）：一迴圈遞迴 $\frac{dr}{d\ell}=2r+\frac{12u}{1+r}$、$\frac{du}{d\ell}=\epsilon u-\frac{36u^2}{(1+r)^2}$ 在 $\epsilon=1$ 的 $(r,u)$ 流線（臨界線用二分法求出、流進 $(-\frac17,\frac1{49})$，特徵值 1.8968、−1.2301）、$\nu$ 的一階公式 $n=0..3$：0.5625、0.5833、0.6000、0.6136 對已知值（引用）、5 個片段的配對 $\frac{5!}{3!2!}=10$（列舉 945 種） | `manimgl ex25_wilson_fisher.py WilsonFisherExample` |
| `ex26_art_wallpaper.py` | 藝術桌布（walkart 的做法）：`Plate` 子類別只寫 `art()`，`render_png` 直接存 PNG；畫 400 條一維漫步的扇形（±√N 包絡）與第 4 代 Koch 雪花（D = ln4/ln3 ≈ 1.2619），再拼成接觸表 | `python ex26_art_wallpaper.py` |
| `ex27_art_animation.py` | 桌布變 5 秒動畫（walkart 動畫版的做法）：`animate_plate` 讓 400 條漫步一起畫出、6 顆領頭光點同步跑、鏡頭推近、文字最後淡入；`render_video` 輸出 640×360、15 fps 的 mp4 | `python ex27_art_animation.py` |
| `ex28_young_wallpaper.py` | Young 表的桌布（youngart 的做法）：`YPlate` 的角落標籤；(3,3,3) 的 42 個標準表畫成 3×3 方框 Young 格裡兩端收攏的 42 條路（$f^{(3,3,3)}=42=\deg Gr(3,6)$）、900 個數的隨機排列的 Q 表依長出來的時間上色＋等高線（`rsk_rows`，第一列長＝最長遞增子序列）；加 `--anim` 另出 5 秒動畫（`animate_plate`＋`prep`＋`keyed_reveal`：格子依長出來的時間一格格出現） | `python ex28_young_wallpaper.py`（或加 `--anim`） |
| `ex29_eigen_projectors.py` | 本徵投影算符（Harter PSDS 第 1 章 §1.2）：$M=\begin{pmatrix}4&1\\3&2\end{pmatrix}$ 的 $\mathcal P_1=\frac14\begin{pmatrix}1&-1\\-3&3\end{pmatrix}$、$\mathcal P_5=\frac14\begin{pmatrix}3&1\\3&1\end{pmatrix}$（冪等、正交、完備；$M^{50}=\mathcal P_1+5^{50}\mathcal P_5$＝直接乘；預解式的圍道積分重現 $\mathcal P_j$），畫出投影矩陣（行＝ket、列＝bra 上色）、單位圓→橢圓與本徵方向、$v=\mathcal P_1v+\mathcal P_5v$、60° 分析器 | `manimgl ex29_eigen_projectors.py EigenProjectorsExample` |
| `ex30_cn_ring.py` | C_n 對稱的單擺環（Harter PSDS 第 2 章 §2.6–2.7）：$C_3$ 投影算符「最小方程連乘」＝「特徵標」＝ `sym_mat.projectors`；6 擺環 $\omega^2=0,1,3,4,3,1$（＝數值）；24 擺環每隔一條彈簧變弱（$\bar a=\frac32$、$\underline a=\frac12$）裂成聲學帶 $[0,1]$ 與光學帶 $[3,4]$（公式＝24×24 數值），畫出 $k=1$ 行波（六個相量鐘依序差 60°）、摺疊的 $C_{24}$ 頻譜 $2\mp2\cos\frac k2$ 與兩條帶、$C_3$ 特徵標表 | `manimgl ex30_cn_ring.py CnRingExample` |
| `ex31_character_table.py` | 由生成元算特徵標表（Harter PSDS 第 3 章 §3.2、§3.5）：只給兩個 2×2 生成元，`FiniteGroup.from_generators` 封閉出 $C_{3v}$（6 個）與 $D_4$（8 個）；共軛類、類代數、最小方程（$c^3-9c$；$D_4$ 要兩個 $c^3-4c$）、全對易冪等元 ⇒ $\ell=({}^\circ G\,p_1)^{1/2}$、$\chi^*=p\,{}^\circ G/\ell$；＝不可約表示的跡＝書上的 (3.5.8)、(3.6.3)（差一個重新命名），列正交、$\sum\ell^2={}^\circ G$；畫出兩張表 | `manimgl ex31_character_table.py CharacterTableExample` |
| `ex32_octahedral_group.py` | 由轉動矩陣產生八面體群（Harter PSDS 第 4 章 §4.1–§4.2）：兩個 3×3 生成元（繞 $x$、$y$ 各 90°）封閉出 24 個轉動；類大小 1, 8, 3, 6, 6、$c_i$ 的最小方程 $c^5-40c^3+144c$、類代數的特徵標表＝書上 (4.1.11)＝`sym_oct.O_CHARS`、四條體對角線的置換 ⇒ $O\cong S_4$；`sym_oct.correlation("D4")` ＝ (4.2.42a)，並用 Frobenius（誘導表示的跡）核對每一行；畫兩張表與轉動中的立方體（`SD.CubeView`） | `manimgl ex32_octahedral_group.py OctahedralGroupExample` |
| `ex33_wigner_d.py` | Wigner 的轉動矩陣（Harter PSDS 第 5 章 §5.4D–§5.5B）：$d^j_{mn}(\beta)$ 用 Wigner 的階乘公式與 $e^{-i\beta J_y}$ 各算一次（$j=\frac12\ldots4$ 一致、$j=20$ 誤差 $<10^{-9}$），第三種算法是 Schwinger 的兩個振子；$\mathcal D^{1/2}(360^\circ)=-\mathbf 1$；書上 (5.4.35) 照印的 $\mathcal D^2$ 在 $\beta=0.7$ 時 $(\mathcal D\mathcal D^T)_{11}=1.3174$（不正交）；Stern–Gerlach：轉過 $\beta$ 的 $\vert2,1\rangle$ 五個通道的機率 $\vert\mathcal D^2_{m'1}\vert^2$（$\beta=90^\circ$：0.25, 0.25, 0, 0.25, 0.25；$\langle J_z\rangle=\cos\beta$）；畫隨 $\beta$ 傾斜的向量錐（`SD.VectorCone`）與機率長條（`SD.ProbBars`） | `manimgl ex33_wigner_d.py WignerDExample` |

| `ex34_symmetric_oscillators.py` | 對稱群與耦合振盪子（symosc）：三個擺的 D3 約化 $A_1\oplus E$ 與 $E$ 模式、$C_3$ 的相量 $(1,\omega,\omega^2)$、Q8 的 Cayley 圖與 $E$ 的相量（$E$ 出現兩次、四重簡併） | `manimgl ex34_symmetric_oscillators.py SymmetricOscillatorsExample` |
| `ex35_clebsch_gordan.py` | 投影算子算 Clebsch–Gordan 係數（Harter PSDS 第 6 章 §6.1B）：$O_h$ 的特徵標給 $T_{1u}\otimes T_{1u}=A_{1g}\oplus E_g\oplus T_{1g}\oplus T_{2g}$；投影公式 (6.1.18b)（書上的相位約定）算出的 9 × 9 表與書上 (6.1.19c) 逐格相同，$\mathcal C^\dagger(\mathcal D\otimes\mathcal D)(R_1)\mathcal C$ 是 1、2、3、3 的方塊（48 個元素都對）；$T_{1g}$ 的 $N_{123}=\frac12$；畫直積矩陣與方塊對角的格子（`SD.perm_grid`）與表的前三行（`SD.sym_table`） | `manimgl ex35_clebsch_gordan.py ClebschGordanExample` |
| `ex36_re_surface.py` | 不對稱陀螺的轉動能量（RE）曲面與量子化路徑（Harter PSDS 第 7 章 §7.4A）：$J=10$、$A,B,C=0.2,0.4,0.6$ 的 21 個能階（對角化 ＝ 三對角公式），分隔線 $BJ(J+1)=44$，上下兩邊的能階成對（$C_2(x)$ 叢 $(A_1B_1)$、$C_2(z)$ 叢 $(B_2A_1)$），最低一對只差 $8.6\times10^{-7}$ cm⁻¹；在每個本徵能量畫 RE 曲面的等高線（`SC.rigid_paths`），用 `SD.RESurface` 投影、鏡頭繞轉 | `manimgl ex36_re_surface.py RESurfaceExample` |
| `ex37_coherent_packet.py` | 相干態波包在諧振子裡來回不散（Harter PSDS 第 8 章 §8.2–8.3）：$|\alpha|^2=5$ 的 Poisson 振幅（$Q|0\rangle$ 的截斷矩陣 ＝ 閉式，$c_4=c_5=0.4189$、$\Delta n=\sqrt5$），波包閉式 (8.2.28) ＝ 本徵函數和 ＝ FFT 分裂算子；`SD.PhasePhasor` 順時針轉一圈、波包跟著來回；十張快照乘 $e^{i(5+1/2)t_p}$ 相加 ＝ $\langle x|5\rangle$（誤差 $c_{15}/c_5=0.0299$） | `manimgl ex37_coherent_packet.py CoherentPacketExample` |
| `ex38_harter_demos.py` | 從 Harter 全書演示庫直接拿數字做動畫（PSDS 第 8 章 §8.7C）：`harter_demos.ch8.jc_collapse_revival()` 先算好並核對（$\sum P_n\cos(g\sqrt{n+1}\,t)$ ＝ 完整 Jaynes–Cummings 矩陣的數值演化），場景只畫 $W(t)$：崩塌 $t_c\approx2.83$、復活 $t_R=4\pi\sqrt{10}=39.74$（數值峰 41.9） |
| `ex39_hatcher_cells.py` | 多邊形的邊字黏出哪個曲面（Hatcher 第 0 章 p. 5）：`at_cells.polygon_surface` 算頂點類（聯集–查找 ＝ 半邊追蹤）、$(V,E,F)$、$\chi$ 與名稱，`at_draw.GluingPolygon` 畫邊字與頂點類、`ChiCounter` 更新：環面 $aba^{-1}b^{-1}$（$\chi=0$）、Klein 瓶 $abab^{-1}$（0）、$\mathbb RP^2$ $aa$（1）、虧格 2 的八邊形（$-2$） | `manimgl ex39_hatcher_cells.py HatcherCellsExample` |
| `ex40_hatcher_covers.py` | 8 字的覆疊圖（Hatcher §1.3 p. 58 的 (1)(2)(5)(6)）：`at_pi1.BOOK_COVERS[k].schreier_basis()` 讀出子群的自由基，個數 ＝ $1+n$（Schreier 秩公式）；`at_draw.CoverGraph` 連續投影到 8 字 | `manimgl ex40_hatcher_covers.py HatcherCoversExample` |
| `ex41_hatcher_homology.py` | Klein 瓶的同調三種算法（Hatcher §2.1–2.2）：`at_homology.ex2_klein()`（$\Delta$-複形＋Smith 標準形）、`cw_klein()`（胞腔）、`klein_mv()`（Mayer–Vietoris，$\Phi(1)=(2,-2)$），都得 $(\mathbb Z,\mathbb Z\oplus\mathbb Z_2,0)$ | `manimgl ex41_hatcher_homology.py HatcherHomologyExample` |
| `ex42_hatcher_cup.py` | 曲面上的杯積矩陣（Hatcher §3.2 E3.7–E3.8）：`at_cohomology.surface_cup_matrix(2)` 由單純模型算出兩個斜對稱塊（$\alpha_i\smile\beta_i=\gamma=-\beta_i\smile\alpha_i$），`nonorientable_cup_matrix(2)` 在 $\mathbb Z_2$ 係數是單位矩陣 | `manimgl ex42_hatcher_cup.py HatcherCupExample` |
| `ex43_hatcher_hopf.py` | Hopf 纖維的環繞數與 Steenrod 平方（Hatcher §4.2 E4.45、§4.B、§4.L）：`at_homotopy.hopf_linking()` 用 Gauss 積分與交叉點算出兩條纖維環繞 ±1，`at_stable.sq_rp(5)` 給 $Sq(x^5)=x^5+x^6+x^9+x^{10}$ | `manimgl ex43_hatcher_hopf.py HatcherHopfExample` |
| `ex44_hatcher_tor_padic.py` | Tor 類與 3 進整數（Hatcher §3.B E3B.4、§3.F）：`at_cohomology_x.e3b4(4, 6)` 的九胞腔鏈複形直接算＝Künneth，$H_3(X\times Y)=\mathrm{Tor}(\mathbb Z_4,\mathbb Z_6)=\mathbb Z_2$；`padic_residues(-1, 3, 4)` 給 2, 8, 26, 80 | `manimgl ex44_hatcher_tor_padic.py HatcherTorPadicExample` |
| `ex45_hatcher_appendix.py` | 附錄 PA.1、PA.18：`at_appendix.line_cells_met(-2.5, 3.2)` 給 6 個 0 胞腔、7 個 1 胞腔；`cyl_retract` 的徑向收縮 $r(\tfrac12,\tfrac12)=(\tfrac23,0)$、$r(\tfrac9{10},\tfrac12)=(1,\tfrac13)$ | `manimgl ex45_hatcher_appendix.py HatcherAppendixExample` |
| `ex46_harter_art.py` | Harter 演示庫 → 萬花筒：`ch1.schrodinger_two_state_beat` 的 $P_1(t)$、$P_2(t)$（核對 $P_1+P_2=1$）畫成 D6 花窗；`ch3.c3v_multiplication_table` 畫成 C3 環狀色塊 | `manimgl ex46_harter_art.py HarterArtExample` |
| `ex47_sprite_dance.py` | 短片當舞者：用 numpy 畫兩段玫瑰線短片（畫出來再轉 2π/n，正好循環），四個舞者在 6 秒裡飄過、長大、變色、震動、飛出畫面（不需要 manim） | `python ex47_sprite_dance.py`（輸出 `runs/ex47_sprite_dance.mp4`） |
| `ex48_sugiyama_ring.py` | Sugiyama 2008 環形道路：`ring_ovm` 算出均勻車速 30 km/h、$N=22$ 門檻 0.51034、塞車波速 −18.5 km/h，並核對 Newell 關係 $-h_{
| `ex49_lynch_planar.py` | Lynch 例 3.9 畫相圖三步驟：`ds_core`／`ds_planar` 算出四個平衡點與類型（$(\tfrac65,\tfrac25)$ 穩定焦點 $\lambda=(-2\pm i\sqrt{11})/5$，兩種算法核對），`draw.ds_draw` 畫向量場、零斜線、平衡點記號、特徵向量直線、軌跡與跡–行列式地圖 | `manimgl ex49_lynch_planar.py LynchPlanarExample` |
| `ex52_freed_cs_action.py` | Chern–Simons 作用量只定義到整數（Freed 1992）：`cs_core.hedgehog_degree(1)` 給刺蝟映射的映射度 $-1$，`path_action` 沿 $A_t=t\,g^{-1}dg$ 的作用量 $k(3t^2-2t^3)\deg g$（數值積分核對 $t=\tfrac12$），`draw.cdraw.PhaseDial` 上 $e^{2\pi iS}$ 繞 $k$ 圈回原點 | `manimgl ex52_freed_cs_action.py CSActionExample` |
| `ex53_tu_wedge_charts.py` | 楔積就是行列式、$\mathbb RP^2$ 的座標卡（Tu 2e §3、§7）：`tu_core.wedge` 與洗牌公式 `wedge_shuffle` 相等，$e^1\wedge e^2(v,w)=\det[v\ w]=5$、交換變 $-5$（`draw.tdraw.parallelogram` 換色）；$[2:1:4]$ 在三張卡上是 $(0.5,2)$、$(2,4)$、$(0.5,0.25)$ | `manimgl ex53_tu_wedge_charts.py TuWedgeChartsExample` |
| `ex51_lynch_species.py` | Lynch 第 4 章物種交互作用：`ds_species` 算出圖 4.1(b) 的鞍點 $R=(\tfrac23,\tfrac23)$（$\lambda=\tfrac23,-2$）與分界線 $y=x$、Lotka–Volterra 起點 $(1,2)$ 的週期 4.296（兩種算法），`draw.ds_draw` 畫可移動的零斜線（推 $b$，交點跑出第一象限）、守恆量的等高線、與相平面同步長出的族群時間圖 | `manimgl ex51_lynch_species.py LynchSpeciesExample` |
| `ex54_lynch_limit.py` | Lynch 第 5 章極限環：`ds_limit` 算例 5.1 的斜率 $-2,+2,-6$、例 5.2 的四邊與週期 3.7375（截面 vs FFT）、鞍點指標 $-1$、Lindstedt–Poincaré 週期 6.306888，`draw.ds_draw` 畫一維相線、矩形與小橢圓的通量箭頭、挖洞的陷阱區域、指南針走一圈、誤差圖與 van der Pol 的包絡線 | `manimgl ex54_lynch_limit.py LynchLimitExample` |
| `ex55_tu_bracket_flow.py` | Lie 括號＝流的不交換（Tu 2e §14）：`tu_ch3.lie_bracket` 給 $[\partial_x,x\partial_y]=\partial_y$，`flow_commutator` 沿 $X,Y,-X,-Y$ 走一圈差 $t^2\partial_y$ | `manimgl ex55_tu_bracket_flow.py TuBracketFlowExample` |
| `ex67_tu_quaternion_rotation.py` | 單位四元數轉 $\mathbb R^3$（Tu 2e 附錄 E，本系列的例子）：`tu_appx.rot_matrix` 算繞對角線 $120^\circ$ 的輪換，$q$ 與 $-q$ 同一旋轉；用 `draw.tdraw.Frame3D` 畫 |
| `ex68_lynch_delay.py` | Lynch 第 12 章：例 12.1 的步進法與滑動的窗（`HistoryPlot`、`DelayWindow`）；Mackey–Glass 的輸送帶（`DelayBelt`）；式 (12.7) 的根穿過虛軸（`EigenPlane`） | `manimgl ex68_lynch_delay.py LynchDelayExample` |
| `ex69_lynch_maps.py` | Lynch 第 13 章：複根的兩隻手（`MultiplierDisk`、`PowerPair`）；生命週期圖與年齡長條（`LifeCycle`、`AgeBars`）走 50 年 | `manimgl ex69_lynch_maps.py LynchMapsExample` |
| `ex76_lynch_complex_maps.py` | Lynch 第 15 章：倍率走一圈畫出心臟線（`MultiplierDisk`、`track_dot`）；$c$ 走，Julia 集跟著變（`FracImage`、`frac_flip`，像素圖不是證明） | `manimgl ex76_lynch_complex_maps.py LynchComplexMapsExample` |
| `ex86_lynch_optical.py` | Lynch 第 16 章：光纖環（`FiberRing`）、一對倍率在盤上走（`MultiplierDisk(inner=B).track`，乘積 $B^2$）、S 形穩態曲線（`branch_curves`）與往上、往下掃的遲滯環 | `manimgl ex86_lynch_optical.py LynchOpticalExample` |
| `ex74_dg_torus_curvature.py` | Tu DG：環面的 $K=\cos u/(2+\cos u)$，依 $K$ 上色的網格（`dg_core.torus`、`tdraw.k_mesh`） | `manimgl ex74_dg_torus_curvature.py DgTorusCurvatureExample` |
| `ex73_lynch_nonlinear_maps.py` | Lynch 第 14 章：$T^3$ 的八個交點（`kink_curve`）；分岔圖揭開、倍率走出 $-1$（`ScatterImage`、`MultiplierDisk.track`） | `manimgl ex73_lynch_nonlinear_maps.py LynchNonlinearMapsExample` |
| `ex70_catalan_art.py` | catart：42 種七邊形三角剖分（Segner 分欄、依形狀上色）與 42 棵二元樹的矩形構圖（`FlatPlate`、`tri_tile`、`mondrian_tile`） | `python ex70_catalan_art.py` |
| `ex71_ring_numerals.py` | ringnum：用同心環數字寫出 Fibonacci 數列，底部附 0–20 的計數鑰匙（`NumeralPlate`） | `python ex71_ring_numerals.py` |
| `ex72_ring_arcs.py` | ringnum v2：同一個數字系統的單色版，每環一條圓頭弧線、沒有刻度（`ArcPlate`） | `python ex72_ring_arcs.py` |
| `ex80_poster_stack.py` | 多層隨機海報：隨機版面、每層遮罩、逐層疊色（透明度、變暗、色差）（`poster_layout`、`mask_plate`、`Canvas`） | `python ex80_poster_stack.py` |
| `ex81_dg_hyperbolic_triangle.py` | Tu DG：Poincaré 半平面的測地三角形，內角和 2.8578、面積 `π − Σβ` = 0.2838（`dg_core.hp_arc`、`hp_triangle`、`hp_area_poly`） | `manimgl ex81_dg_hyperbolic_triangle.py DgHyperbolicTriangleExample` |
| `ex87_dg_wedge_pairing.py` | Tu DG 第 4 章：外冪的配對＝像的有向面積 −4（`dg_core.pair_det`、`form_image`、`wedge_coords`；`draw.artkit` 的背景、標題卡、`TensorGrid`、`WedgePara`） | `manimgl ex87_dg_wedge_pairing.py DgWedgePairingExample` |
| `ex88_dg_pfaffian_chords.py` | Tu DG 第 5 章：Pfaffian 的完美配對弦圖，6 − 10 + 12 ＝ 8，6 點 15 種配對 Pf ＝ 256（`dg_core.perfect_matchings`、`pf_terms`、`pf`；`draw.artkit` 的 `ChordDiagram`、`ChordDiagram.grid`） | `manimgl ex88_dg_pfaffian_chords.py DgPfaffianChordsExample` |
| `ex91_lynch_image.py` | Lynch 第 18 章：Program 18a 的母圖一層一層套成 512×512 的多重碎形格子（`ImageFrame`＋`FrameFlip`）、例 4 的振幅譜（50 Hz 落在兩格中間只讀到 0.498）、$N=8$ 的蝴蝶圖（12 次乘法 vs 64） | `manimgl ex91_lynch_image.py LynchImageExample` |
| `ex92_lynch_control.py` | Lynch 第 19 章：$\mu=4$ 的控制曲線 $C^2$（真正的範圍兩段，中間的垂直線是極點）、Hénon 的 OGY 三角形與兩組 $K$、Lorenz 主從同步的誤差與上界 $\lVert e(0)\rVert e^{-t}$（`LogBox`、`FlowBlocks`） | `manimgl ex92_lynch_control.py LynchControlExample` |
| `ex93_lynch_neural.py` | Lynch 第 20 章：圖 20.1 的神經元（`NeuronUnit`）、線性 delta 律的誤差（$\eta=0.5$ 收斂、1.2 發散；$\eta_c=1.056$）、例 5 的 Hopfield（`RecurrentNet`）與 8 個能量 $-\frac65$ 的不動點（`PatternGrid`）、(20.9) 的混沌吸引子與翻轉鞍點 $P_{11}$ |
| `ex107_sand_art.py` | sandart：128 × 128 方格的沙堆群恆等元，與無限方格中心放 2^14 粒沙倒到穩定的圖案（`identity`、`burn`、`center_pile`、`SandPlate.grid`） | `python ex107_sand_art.py` |
| `ex108_braid_art.py` | braidart：8_18 的閉合辮子依 Fox 3 著色上色，與 Lissajous 結 (3, 2, 7) = 5_2 的管子（`knot`、`braid_pd`、`fox`、`braid_layout`、`annulus`、`curve_pd`、`lissajous_name`、`ribbon`、`tube`） | `python ex108_braid_art.py` |
| `ex109_wigner_art.py` | wignerart：3j 符號 (20 20 20; m1 m2 m3) 的地圖與 Wigner 小 d 矩陣 d^20(π/3)（`map3j`、`wigner_d`、`WignerPlate.signed`） | `python ex109_wigner_art.py` |
| `ex110_spin_art.py` | spinart：SK 模型 N = 14 的能量地景（Gray 碼排列）與 T = 0.4 的重疊分佈 P_J(q)（`sk_couplings`、`energies`、`gray`、`overlap_dist`、`band_rgb`） | `python ex110_spin_art.py` |
| `ex111_cover_art.py` | coverart：8 字形的 13 個有基點的 3 葉覆疊（Schreier 圖）與 PSL(2, ℤ) 在 P¹(F₁₃) 上的 Schreier 圖（`covers`、`hall`、`schreier_mob`、`psl_schreier`、`disk_geodesic`） | `python ex111_cover_art.py` |
| `ex112_tree_art.py` | treeart：5 個頂點的 9 棵有根樹與 γ(t)，RK4 的階星（`trees`、`gamma`、`tree_mob`、`stability`、`r_eval`） | `python ex112_tree_art.py` |
| `ex113_chladni_art.py` | chladniart：方板的 Chladni 圖形 φ₇₃ + φ₃₇ 與正六邊形板的一個 D₆ 模態（`chladni`、`sand_rgb`、`lattice_modes`、`lattice_classified`、`lattice_field`） | `python ex113_chladni_art.py` |
| `ex114_pers_art.py` | persart：帶雜訊的圓與 8 字形的 Vietoris–Rips 條碼（`circle`、`figure8`、`persistence`、`cloud_mob`、`barcode_mob`） | `python ex114_pers_art.py` |
| `ex115_tiling_art.py` | tilingart：order 60 的 Aztec 鑽石的隨機骨牌鋪磚，與 16³ 盒子裡的隨機平面分割（`aztec`、`aztec_grid`、`plane_partition`、`lozenges`、`TilingPlate.polys`） | `python ex115_tiling_art.py` |
| `ex116_basic_topo.py` | armstrong_bt：von Staudt 證明歐拉公式——立方體的 Schlegel 圖上生成樹 T 與對偶樹 Γ，8 − (7 + 5) + 6 = 2（`staudt`、`CUBE_SCHLEGEL`） | `python tools/render_check.py examples/ex116_basic_topo.py BasicTopoStaudt --tile 480`（在 combkit\ 裡） |
| `ex120_basic_cont.py` | armstrong_bt 第 2 章：Peano 三角形曲線 f₁ → f₄（2、8、32、128 段；`peano_points`、`sup_gap`） | `python tools/render_check.py examples/ex120_basic_cont.py BasicContPeano --tile 480`（在 combkit\ 裡） |
| `ex138_basic_compact.py` | armstrong_bt 第 3 章：Heine–Borel 往前爬（8 段開覆蓋、7 步；`creep`） | `python tools/render_check.py examples/ex138_basic_compact.py BasicCompactCreep --tile 480`（在 combkit\ 裡） |
| `ex140_basic_ident.py` | armstrong_bt 第 4 章：環面上的無理流（斜率 √2 vs 2/3；`flow_segments`） | `python tools/render_check.py examples/ex140_basic_ident.py BasicIdentFlow --tile 480`（在 combkit\ 裡） |
| `ex147_bm_pal.py` | 黑山 19 個調色盤：色票表 `ex147_swatches.png`（`swatch_sheet`），每個調色盤一張程序產生的區域地圖與接觸表 `ex147_sheet.png`（借 ex141 的 `RegionMap`） | `python ex147_bm_pal.py` |
| `ex145_hk_pal.py` | 空洞騎士 19 個調色盤：色票表 `ex145_swatches.png`（`swatch_sheet`），每個調色盤一張程序產生的區域地圖與接觸表 `ex145_sheet.png`（借 ex141 的 `RegionMap`） | `python ex145_hk_pal.py` |
| `ex144_basic_fund.py` | armstrong_bt 第 5 章：圓上的路徑提升到 ℝ（2.5 圈、6 段；`lift_uv`） | `python tools/render_check.py examples/ex144_basic_fund.py BasicFundLift --tile 480`（在 combkit\ 裡） |
| `ex154_bubble_droste.py` | 兩張合成圖互相塞進對方的氣泡：靜止圖 `ex154_still.png`、無縫循環 GIF `ex154_loop.gif` | `python ex154_bubble_droste.py` |
| `ex153_punk_pal.py` | 6 個龐克調色盤：色票表 `ex153_swatches.png`（`swatch_sheet`），每個調色盤一張程序產生的區域地圖與接觸表 `ex153_sheet.png`（借 ex141 的 `RegionMap`） | `python ex153_punk_pal.py` |
| `ex152_flag_pal.py` | 6 個國旗調色盤：色票表 `ex152_swatches.png`（`swatch_sheet`），每個調色盤一張程序產生的區域地圖與接觸表 `ex152_sheet.png`（借 ex141 的 `RegionMap`） | `python ex152_flag_pal.py` |
| `ex151_bang_dream_pal.py` | BanG Dream 40 個調色盤：色票表 `ex151_swatches.png`、`ex151_mix_swatches.png`（`swatch_sheet`），每個調色盤一張程序產生的區域地圖與接觸表 `ex151_sheet.png`、`ex151_mix_sheet.png`（借 ex141 的 `RegionMap`） | `python ex151_bang_dream_pal.py` |
| `ex150_swatch_pal.py` | 27 個配色卡與圖片的調色盤：色票表 `ex150_swatches.png`（`swatch_sheet`），每個調色盤一張程序產生的區域地圖與接觸表 `ex150_sheet.png`（借 ex141 的 `RegionMap`） | `python ex150_swatch_pal.py` |
| `ex149_p2_pal.py` | Portal 2 八個調色盤：色票表 `ex149_swatches.png`（`swatch_sheet`），每個調色盤一張程序產生的區域地圖與接觸表 `ex149_sheet.png`（借 ex141 的 `RegionMap`） | `python ex149_p2_pal.py` |
| `ex148_basic_tri.py` | armstrong_bt 第 6 章：正三角形的重心重分 K⁰ → K³（mesh 1 → 0.21；`sd_geometric`） | `python tools/render_check.py examples/ex148_basic_tri.py BasicTriSubdiv --tile 480`（在 combkit\ 裡） |
| `ex155_basic_surf.py` | armstrong_bt 第 7 章：雙環面的八邊形 aba⁻¹b⁻¹cdc⁻¹d⁻¹、頂點粘成一點、χ = −2（`word_info`） | `python tools/render_check.py examples/ex155_basic_surf.py BasicSurfOctagon --tile 480`（在 combkit\ 裡） |
| `ex156_basic_homol.py` | armstrong_bt 第 8 章：環面格子上對角圈 ~ z₁ + z₂，差是 9 個三角形的邊界（`is_boundary`） | `python tools/render_check.py examples/ex156_basic_homol.py BasicHomolTorus --tile 480`（在 combkit\ 裡） |
| `ex157_real_complex.py` | apostol_ma 第 1 章：數線放大鏡夾出 √2（1 → 1.4 → 1.41 → 1.414）＋ℚ 卡在完備性的記分板（`digits`、`ZoomLadder`、`AxiomBoard`） | `python tools/render_check.py examples/ex157_real_complex.py RealComplexZoom --tile 480`（在 combkit\ 裡） |
| `ex158_kac_telegraph.py` | etudiant／kac_telegraph：從一點出發的 Kac 粒子＝兩根原子 $e^{-at}/2$（珊瑚）＋連續尾流（象牙，Goldstein 1951），$t=0.4\to3$；先 assert 總質量 1 |
| `ex159_landau_qhe.py` | etudiant／landau_qhe：五個速率的迴旋圓同時回家（金）＋ Landau 能階梯 $(n+\tfrac12)\hbar\omega_B$；先 assert 週期與有限差分能量 |
| `ex160_rps_delay.py` | etudiant／rps_delay：猜拳＋環境回饋的物種與環境軌道（單體三角形）＋守恆量 $H$ 的水平線；先 assert $H$ 相對變動 $<10^{-9}$ |
| `ex161_hatcher_covers.py` | etudiant／hatcher_ch01：$S^1\vee S^1$ 的 3 葉覆蓋＝可遞置換對（紅 a、藍 b）＋ $F_2$ 指數 $n$ 子群數 1、3、13、71；先 assert 兩種算法一致 |
| `ex162_etudiant_art.py` | etudiant 五個藝術計畫（kacart、delayart、hatcherart、landauart、rpsart）各一張小樣：固執漫步、Lambert W 的分支、指數 3 的覆蓋、最低 Landau 能階的圓環、會動的裁判；標題用 BD Plakatbau；每張先 assert |
| `ex163_manta.py` | 會拍翅的魟魚：從上方、側面、下方各看一隻，翅膀停在拍翅的不同時刻；先 assert 翼尖擺幅、相位延遲、背面剔除的比例（`Manta`、`Seawater`） | `python ex163_manta.py` |
| `ex165_bunny.py` | 球形兔子：正面、側面、上方，再加一張蝙蝠耳朵版（`ears="bat"`）；先 assert 蝙蝠耳朵的橫紋都在、耳尖高出頭頂，以及 每個角度都畫得出東西、倒影面數和本體相當、閉眼時眼睛高度剩 7%（`Bunny`、`Room`） | `python ex165_bunny.py` |
| `ex166_back_art.py` | 後室 Level 0 的小平面圖：遞迴切分的房間、方框字元的牆、不重複的房間編號、一直往右走會繞回來的那一列；先 assert 房間鋪滿、穿越列沒有直牆、連通 | `python ex166_back_art.py` |
| `ex167_set_notions.py` | apostol_ma 第 2 章：定理 2.17 的對角線（8 個數 → $y=0.22111111\ldots$）＋$\mathbf{Z}^+\times\mathbf{Z}^+$ 的蛇形編號（`DigitTable`、`PairGrid`、`diag_y`、`snake`） | `python tools/render_check.py examples/ex167_set_notions.py SetNotionsDiagonal --tile 480`（在 combkit\ 裡） |
| `ex168_apostol_art.py` | apostolart：五個全等橢圓的 Venn 圖（`venn5_codes`、`venn5_regions` 斷言 32 塊都在且連通）與 52 個等價關係的矩陣（`set_partitions`、`equiv_matrix`） | `python ex168_apostol_art.py` |
| `ex169_point_topology.py` | apostol_ma 第 3 章：Heine–Borel 的 7 把傘與縮成空集的 $A-S_m$（`greedy_subcover`、`heine_borel_Q`、`umbrellas`）＋四種度量的單位球（`metric_balls`） | `python tools/render_check.py examples/ex169_point_topology.py PointTopologyUmbrellas --tile 480`（在 combkit\ 裡） |
| `ex173_limits_continuity.py` | apostol_ma 第 4 章：ε–δ 遊戲台（$x^2$ 在 2，$\delta=\min(1,\varepsilon/5)$）＋習題 4.68(b) 收縮的蛛網圖（→ $\sqrt2$） | `python tools/render_check.py examples/ex173_limits_continuity.py LimitsEpsDelta --tile 480`（在 combkit\ 裡） |
| `ex175_derivatives.py` | apostol_ma 第 5 章：割線放大鏡（$x^2$ 在 1 的割線 → 切線；$x^2$ 與 $\lvert x\rvert$ 的放大框）＋可微記分板（21 格） | `python tools/render_check.py examples/ex175_derivatives.py DerivativeLens --tile 480`（在 combkit\ 裡） |
| `ex174_pulsating.py` | pulsating_am：一盒 600 顆會脹縮的粒子從亂相位同步（r 0.71 → 0.99）＋相位色環與會呼吸的粒子 | `python tools/render_check.py examples/ex174_pulsating.py PulsatingBox --tile 480`（在 combkit\ 裡） |
| `ex170_apostol_topo_art.py` | apostolart 第二批：{nα mod 1} 的三間隔圓環（`orbit_gaps`、`gap_exponents`）與 Lindelöf 的有理球（`lindelof_balls`，各層 1, 11, 46, 139, 238, 516, 999 個） | `python ex170_apostol_topo_art.py`（在 examples\ 裡） |
| `ex176_apostol_limit_art.py` | apostolart 第三批：$\lvert z^2-1\rvert$ 的逆像分層（`level_image`）與 $\cos x$ 的蛛網圖（`cobweb_path`、`ramp_items`，→ 0.7390851332…） | `python ex176_apostol_limit_art.py`（在 examples\ 裡） |
| `ex177_apostol_deriv_art.py` | apostolart 第四批：習題 5.12 的曲線由 26 條切線包出（`seg_in_box`，尖點 $t^*\approx0.7287$）與 §5.16 例子的差商圓 $f(z)/z=\tfrac34(1+i)+\tfrac{\sqrt2}4e^{i(\pi/4-4\theta)}$（`clip_rect`、`ramp_items`）；輸出 `ex177_CuspEnvelope.png`、`ex177_QuotientCircle.png` |
| `ex178_pulsating_subs.py` | 字幕檔：兩句字幕的小場景空跑一次（不畫圖），每句 `pulsating_voice.say` 的時間 → SRT；第二句 $\dot\theta=\omega-K\cos\theta$ 轉成「θ̇ = ω − K cos θ」；輸出 `ex178_subs.srt` | `python -X utf8 ex178_pulsating_subs.py` |
| `ex179_bounded_variation.py` | apostol_ma 第 6 章：變差計（$\sin$ 的分割和 $2\to2\sqrt3\to4$，細分只升不降）＋有界變差記分板（21 格）＋自交曲線的內接折線（6 段 7.0854，弧長 7.2378） | `python tools/render_check.py examples/ex179_bounded_variation.py VariationMeterDemo --tile 480`（在 combkit\ 裡） |
| `ex180_apostol_bv_art.py` | apostolart 第五批：Koch 雪花第 0–5 層的內接折線（長 $3(4/3)^k\to\infty$，`polyline_len`）與定理 6.6 的雙錐（`level_image` 數 7 個斜率 $\pm3$ 雙錐的重數，$V=\frac{16\sqrt2}3-\sqrt3\le6\pi$）；輸出 `ex180_KochPolygons.png`、`ex180_SlopeCones.png` | `python ex180_apostol_bv_art.py`（在 examples\ 裡） |
| `ex171_film_kit.py` | `film_kit` 的 9 種轉場＋對拍混音：10 張程序畫的卡、120 BPM 拍點喀聲、轉場咻聲、`hard_cut`，720p 60 秒的 mp4＋接觸表（不需要 ManimGL、字型或音效檔） | `python ex171_film_kit.py [--sheet]`（在 examples\ 裡） |
| `ex172_attractor3d.py` | `attractor3d`：Halvorsen 與 Thomas 的 Lyapunov 譜（assert 和 = 散度）、兩張發光點雲 PNG、Halvorsen 繞 (1,1,1) 轉 120° 的無縫 GIF（assert 首尾相同） | `python ex172_attractor3d.py`（在 examples\ 裡） |
| `ex181_lever_spring.py` | `lever_spring`：T/T_lin 對振幅（H/x = 1, 2, 5、H → ∞ 的 (2/π)K、1 + θ0²/4；assert θ 積分 = genus-2 的 ℓ 積分、θ_min = 封閉式）＋ (ℓ0, τg) 平面的平衡點個數與分岔集合、3 個尖點；輸出 `ex181_LeverSpring.png`（不需要 ManimGL） | `python ex181_lever_spring.py`（在 examples\ 裡） |
| `ex182_voice.py` | `voice`：自動配音的小場景（畫圓、點繞一圈、方程式、面積），五句旁白、底部字幕、動畫配合語音長度；輸出 `renders\VoiceDemo.mp4` 與 `VoiceDemo.srt` | `manimgl ex182_voice.py VoiceDemo -w -m` |
| `ex183_gillis_bias.py` | gillis_walk（Gillis 1956）：格點 −4…4 上的向心偏置規則（原點左右 ½；在 ±2 往外 ½(1 − ε/2)、往內 ½(1 + ε/2)；assert ε = 1/3 的 γ_0…γ_6 精確 DP＝超幾何級數）＋ (d, ε) 相圖（臨界 ε = (d − 2)/(2d)，上方常返、下方暫態） | `python tools/render_check.py examples/ex183_gillis_bias.py GillisBiasDemo --tile 480`（在 combkit\ 裡） |
| `ex184_riemann_stieltjes.py` | apostol_ma 第 7 章：α 尺（$f=x$、$\alpha=x^2$，中點和 $\frac{21}{32}$、上和 $\frac{25}{32}$、下和 $\frac{17}{32}$ 夾住 $\frac23$）＋階梯積分子 step3 的 α 尺＋「積分存在嗎」記分板（8 對 × 4 欄） | `python tools/render_check.py examples/ex184_riemann_stieltjes.py StieltjesRulerDemo --tile 480`（在 combkit\ 裡） |
| `ex185_infinite_series.py` | apostol_ma 第 8 章：部分和軌跡（交錯調和夾住 $\log2$）＋單位圓上 $\sum e^{ik}$ 的部分和（落在一個圓上）＋「收斂嗎」記分板（8 × 4）＋二重格子（累次和 $-1$ 與 $1$ 的反例） | `python tools/render_check.py examples/ex185_infinite_series.py SeriesWalkDemo --tile 480`（在 combkit\ 裡） |
| `ex186_function_sequences.py` | apostol_ma 第 9 章：ε 管子（$x/(1+nx^2)$ 的 sup 距離 $\frac1{2\sqrt n}$）＋Schoenberg 的空間填充曲線＋「交換極限嗎」記分板（7 × 6）＋收斂圓盤上 $\sum\frac{i^n}n$ 的部分和 | `python tools/render_check.py examples/ex186_function_sequences.py UniformTubeDemo --tile 480`（在 combkit\ 裡） |
| `ex187_lebesgue_integral.py` | apostol_ma 第 10 章：階梯梯子（$1/\sqrt x$ 的下方階梯 $\to2$）＋控制帶（$(1-x/n)^n\le e^{-x}$）＋「可積嗎」記分板（8 × 4） | `python tools/render_check.py examples/ex187_lebesgue_integral.py StepLadderDemo --tile 480`（在 combkit\ 裡） |
| `ex188_fourier_series.py` | apostol_ma 第 11 章：方波的部分和（Gibbs 尖角）對 Fejér 平均（沒有尖角）＋頻譜條＋Dirichlet 核對 Fejér 核＋「收斂嗎」記分板（5 × 4） | `python tools/render_check.py examples/ex188_fourier_series.py FourierSynthDemo --tile 480`（在 combkit\ 裡） |
| `ex189_multivariable_calculus.py` | apostol_ma 第 12 章：$\frac{xy^2}{x^2+y^4}$ 的色塊圖（直線上都往 0、拋物線上恆 $\frac12$）＋$z^2$ 的網格變形對 Jacobian＋「可微嗎」記分板（5 × 6） | `python tools/render_check.py examples/ex189_multivariable_calculus.py MultivarDemo --tile 480`（在 combkit\ 裡） |
| `ex190_retro_slide.py` | 古早教學錄影帶風格：`RetroCountdown`（紅色透視格線、格線紅日、倒數數字飛來）、`CongruentSlide`（打字機問句＋四個三角形）、`CircumcircleSlide`（中垂線與外接圓），`CongruentSlide_<調色盤>` 是同一張幻燈片換 8 種調色盤 | `manimgl ex190_retro_slide.py CongruentSlide -w -m`（在 examples\ 裡）；後製 `python -m combkit.draw.retro_slide post renders\CongruentSlide.mp4` |
| `ex191_implicit_extremum.py` | apostol_ma 第 13 章：$z^2$ 的球與像含小球（Thm 13.2）＋$e^z$ 把長條捲成圓環＋$x^3-3x+y^3-3y$ 的駐點分類表＋橢圓上 $x^2+y^2$ 的 Lagrange 相切 | `python tools/render_check.py examples/ex191_implicit_extremum.py ImplicitDemo --tile 480`（在 combkit\ 裡） |
| `ex192_wedge_sum.py` | wedge_sum（楔和）：8 字上的迴圈 aba⁻¹b⁻¹ 提升到 F₂ 的 Cayley 樹，終點不是起點 → ab ≠ ba（assert 半徑 n 的球 1, 5, 17, 53、Sanov 交換子 [[21, −8], [8, −3]]） | `python tools/render_check.py examples/ex192_wedge_sum.py WedgeSumExample --tile 480`（在 combkit\ 裡） |
| `ex193_sprite_stack.py` | sprite stacking：燈塔的四視圖，雕成切片後在 ManimGL 裡轉（`StackSprite` 的 `.animate.set_angle(360)` 與 `spin`），旁邊一隻荷蘭兔反方向轉（assert 切片數、塔身是圓的、沒有 1 px 細柱） | `python tools/render_check.py examples/ex193_sprite_stack.py SpriteStackExample --tile 480`（在 combkit\ 裡） |
| `ex194_mobius_angel.py` | 莫比烏斯天使：公式做的莫比烏斯帶體素化成像素圖，用 `StackSprite` 轉；左邊扭轉集中在右上、右邊扭轉平均，上方是四個正投影（assert 一圈轉半圈、只有一條邊、正視圖中央是洞） | `python tools/render_check.py examples/ex194_mobius_angel.py MobiusAngelExample --tile 480`（在 combkit\ 裡） |
| `ex195_motion_fx.py` | Motion Prompt 效果搬進 ManimGL：標題解碼（#129）→ 公式板落下＋畫面震動（#024）→ ⟨\|X₁₀₀\|⟩ 衝到 7.96 定住（#007）→ 心跳（#125） | `python tools/render_check.py examples/ex195_motion_fx.py MotionFxExample --tile 480`（在 combkit\ 裡） |
| `ex196_motion_fx2.py` | Motion Prompt 第二批：標題故障（#023）→ 鐘形畫出（#004）並顫動（#136）→ 長條依序長出（#002）→ 擦線 → 百葉窗關上（#138） | `python tools/render_check.py examples/ex196_motion_fx2.py MotionFx2Example --tile 480`（在 combkit\ 裡） |
| `ex197_vhs.py` | VHS 錄影帶外觀：彩條＋測試音 → 疊影字標題 → OSD 步數計數器 → 追蹤帶、畫面跳動、莫比烏斯天使訊號入侵兩次（兩次花紋不同）→ 兩個花紋變體並排轉 → NO SIGNAL | `python tools/render_check.py examples/ex197_vhs.py VHSExample --tile 480`（在 combkit\ 裡） |
| `ex198_vhs_lattice_levy.py` | VHS 新工具＋長程跳躍：程式畫的門（半透明小窗後面有天使、門牌疊「0」）→ 兩格閃現 → 時空圖（±1 對 α = 1）→ 存活機率 $Q_t$（α = 0.5 停在 0.796）→ 彩條＋摩斯電碼 SOS | `python tools/render_check.py examples/ex198_vhs_lattice_levy.py VHSLatticeLevy --tile 480`（在 combkit\ 裡） |
| `ex199_zev_hei.py` | 宙黑體（可變字型）的三個軸：「宙」四種字重、「宙黑體」三種寬度、C80＋IDSP 200 和 100% 一樣長 | `python ex199_zev_hei.py`（在 examples\ 裡；要先裝宙黑體） |
| `ex200_nv_chain.py` | atom_zen（Saiphet & Braun, PRA 2025：強交互作用 NV 色心的張量網路模擬）：NV 鏈、MPDO 張量圖、N = 2 的 QFI(t)（六個間距；r = 2.5 nm 超過獨立探針的 2、r = 1.5 nm 只有 1.28）；assert J₀ = 51.92、q = 1、C(1.5 nm) = 15.41 MHz、GHZ = N² | `manimgl ex200_nv_chain.py NvChainExample` |
| `ex201_zev_canvas.py` | `ZevCanvas`：巴斯卡三角形 mod 5（`automa_forms.pascal_mod`），每個記號都是宙黑體的字，餘數 1–4 由字重 200 到 900 | `python ex201_zev_canvas.py`（在 examples\ 裡；要先裝宙黑體） |
| `ex208_zev_new_modules.py` | 宙黑體＋三個新模組，一張圖三格：自避 Lévy flight 的弧圖（`sa_levy`，格點標千字文的字）、Hopf 纖維投影成 Villarceau 圓（`clifford_torus`）、六圓定理（`six_circles`，「壹…陸」排成圓，第 7 個「柒」= 第 1 個） | `python ex208_zev_new_modules.py`（在 examples\ 裡；要先裝宙黑體） |
| `ex209_storm_portrait.py` | `draw.storm_fx`：同一顆示範用的頭套四組配色的閃電哏圖（紫色雷雨、藍光束、黃色閃電、紅眼加火光），另存一張讀眼睛位置用的座標圖；不需要 ManimGL（`python ex209_storm_portrait.py`） |
| `ex210_timeline_sprite.py` | `draw.sprite_kit`：四秒短片，一顆頭坐在折線尖端往上爬、到頂、翻一圈掉下來、落地壓扁；`TimelineScene` 的 `pose(t)` 和 numpy 合成的聲音共用時間軸，最後 `verify` 量成品、`frame_sheet` 抽格（`python ex210_timeline_sprite.py`） |
| `ex211_plate_mix.py` | `draw.plate_mix`：同一顆示範用的頭放進四種數學物件：Apollonius 墊片的每個圓（`packed_discs`）、三股辮兩端（`braid_mob`，下股在交叉點切開）、4 階希臘拉丁方陣（`mosaic`）、線稿取 160 點算持續同調的條碼（`lineart_points`）；有源樣明體與宙黑體時另存一張字的三種畫法（`word_fill`、`word_outline`、`weight_portrait`） | `python ex211_plate_mix.py` → `renders/ex211_plate_mix.png`、`ex211_type.png` |
| `ex220_transitions.py` | `draw.transitions`：100 種轉場依序播一次（`TransitionGallery`，每頁一個大編號＋中文名＋六個圖形＋長條圖，下方字幕列出編號、名稱、類別與秒數；約 3 分鐘）；`TransitionSampler` 只播十種（每類一種）。播放時刻寫在 `renders/ex220_times_<類別>.json`，給 `tools/transition_sheet.py` 做總覽圖 | `manimgl ex220_transitions.py TransitionGallery -w -m`（在 examples\ 裡）→ `renders/ex220_transitions.mp4`；總覽圖：在 `combkit` 裡 `python tools/transition_sheet.py examples/renders/ex220_transitions.mp4 examples/renders/ex220_times_TransitionGallery.json TRANSITIONS.png` |
| `ex219_weird_beamer.py` | `weird_beamer`：怪核 beamer 主題。寫一份四頁的範例（標題頁、普通的一頁、指定調色盤的一頁、緊湊寫法的一頁）並用 xelatex 編譯，再把一份套著 Madrid 主題的普通 beamer 自動轉成怪核版；不需要 ManimGL，需要 xelatex | `python ex219_weird_beamer.py` → `ex219_weird_beamer/weird_demo.pdf`、`ordinary_weird.pdf` |
| `ex218_film_scene.py` | `draw.weird_film`＋`draw.weird_sound`＋`threshold_sde`：有旁白、音效、白雜訊與隨機背景的怪核教學短片「門檻上，誰是連續的？」（約 50 秒、1280×720、每秒 6 格）：兩個 $\sigma$ 的 OU → 六萬顆粒子的直方圖在門檻斷開 → $J=0$ 所以連續的是 $\sigma^2\pi$、$\pi$ 跳 $\frac14$、質量 $\frac23,\frac13$。每一段的背景用 `rand_backdrop()` 抽（改 `film_seed` 換一套）；旁白用 edge-tts（要連網；離線設 `WEIRD_VOICE=0`），`make_film(..., music_dir=None)` 混音。輸出 `ex218_film_scene.mp4` 與 `.srt` |
| `ex217_weird_random.py` | `draw.weird_fx` 的隨機擺放：六個模板各出五張（最左是 `layout="fixed"` 原來手排的，右邊四張是不同的 `seed`），每張標出物件的個數；`seed=None` 與重現；再用 `WeirdLesson.eyes` 出一格畫面（眼睛隨機擺、避開公式） | `python ex217_weird_random.py` → `renders/ex217_sheet.png`、`ex217_lesson_eyes.png`（`--still` 不做最後一張） |
| `ex216_weird_palettes.py` | `draw.weird_fx` 的調色盤：六個怪核模板各配一組不同的調色盤（`watchers`×`STAR_BUNNY`、`corridor`×`acid`、`mushroom`×`COSMIC_BLAZE`、`dream`×`MAGMA_MIST`、`stairs`×`bloodmoon`、`pool`×`gameboy`；三組內建、三組調色盤庫），總覽圖附色票；再用 `WeirdLesson` 的 `palette = "night"` 出一格畫面（背景換色、白紙黑字不換） | `python ex216_weird_palettes.py` → `renders/ex216_<模板>_<調色盤>.png` 六張、`ex216_sheet.png`、`ex216_lesson_night.png`（`--still` 不做最後一張） |
| `ex215_weird_lesson.py` | `draw.weird_lesson`＋`galton_watson`：怪核風格的教學短片「這個姓氏會不會絕跡？」（約 27 秒、1280×720）：草地上的玩具例子與生成函數 → 棋盤虛空裡的蛛網圖（Windows 95 視窗，$q_n$ 一步一步爬向 $\frac12$）→ 天上的樓梯解 $f(s)=s$。公式在白紙上、黑字不糊，背景和裝飾字是怪核的畫法 | `python ex215_weird_lesson.py` → `renders/ex215_weird_lesson.mp4` |
| `ex214_weird_film.py` | 怪核短片「歡迎回家」（20 秒、1280×720、有聲音）：小屋與眼睛 → 草地上的紅門打開 → 穿過棋盤虛空與眼睛蘑菇 → 回到同一片草地，窗戶裡有眼睛。每個鏡頭寫成「時間的函數」、硬切、預先算好的循環地板、釘在畫面上的雜訊；聲音用 numpy 合成（沒聽過，只量過峰值） | `python ex214_weird_film.py` → `renders/ex214_weird_film.mp4`、`.wav` |
| `ex213_weird.py` | `draw.weird_fx`：六個怪核模板各出一張圖（眼睛小屋、走廊星星頭、眼睛蘑菇、電視頭、天上的樓梯、磁磚水道），美術風格對照表（`ex213_style.png`）、`mix` 隨機混搭九張（`ex213_mix.png`）、自訂配方與 `roughen`；再用 `Kitsch.mobs()` 做九秒短片：眼睛一隻一隻睜開、飄、眨眼 | `python ex213_weird.py` → `renders/ex213_*.png`、`ex213_watch.mp4`（`--still` 只出圖） |
| `ex212_kitsch.py` | `draw.kitsch_fx`：五個「糟糕設計」模板各出一張圖（星星框、蕾絲鐵鍊、水分子、彩球、分格的臉），再用 `Kitsch.mobs()` 做四秒短片：每個字是獨立的圖層，一個一個彈出來 | `python ex212_kitsch.py` → `renders/ex212_*.png`、`ex212_pop.mp4`（`--still` 只出圖） |
| `ex164_font_art.py` | 新字型測試：源樣明體七種字重的「龍」輪廓疊在一起、Fira Math 的卡塔蘭生成函數、π 的前 30 位、七種字重的「永」；先 assert usWeightClass、π、卡塔蘭數（沒裝字型時只跑 assert） | `python ex164_font_art.py` |
| `ex117_mod_art.py` | modart：j 不變量在 Poincaré 圓盤上的相位圖，與 E₄ 在上半平面的相位圖（`evaluate`、`disk_build`、`half_build`） | `python ex117_mod_art.py` |
| `ex118_ell_art.py` | ellipart：y² = x³ + x + 1 在 𝔽₁₀₀₉ 上的點（顏色 = kG 的 k），與 p = 83 的超奇異 2-同源圖（`cyclic_walk`、`supersingular_graph`、`EllPlate.dots`、`spring_layout`） | `python ex118_ell_art.py` |
| `ex119_prime_art.py` | primeart：Gauss 質數的方陣與 Sacks 螺旋（`gaussian_primes`、`PrimePlate.cells`、`dots`） | `python ex119_prime_art.py` |
| `ex120_root_art.py` | rootart：E₈ 的 240 個根在 Coxeter 平面上的投影，與 Ã₂ 的 alcove（`coxeter_plane`、`alcove_length`、`EllPlate.segs`） | `python ex120_root_art.py` |
| `ex106_hedge_art.py` | hedgeart：n = 2 的刺蝟在 z = 0 平面上的刺，與 n = 1 的刺蝟接上 Hopf 映射後赤道 16 點的原像織成的環面（`spines`、`arrow`、`fiber_curves`、`tube_splat`） | `python ex106_hedge_art.py` |
| `ex105_shuffle_art.py` | shuffleart：52 張牌天真洗牌的位置表（log2 分階的拼布）與連續 8 次完美 out-shuffle 的編織線（`naive_matrix`、`log_bands`、`cell_rgb`、`faro_out`、`weave`、`smooth_step`） | `python ex105_shuffle_art.py` |
| `ex104_neuro_art.py` | neuroart：Hodgkin–Huxley 在 40 個常數電流下的放電條碼，與 Hopfield 網路從雜訊回想出數字 2 的 8 個瞬間（`hh_runs`、`recall_frames`、`pixel_digit`） | `python ex104_neuro_art.py` |
| `ex103_lobe_art.py` | lobeart：順銑 a/D = 0.05 的穩定葉地圖（穩定區依 |μ| 分階、Hopf 與 flip 各一色、|μ| = 1 的邊界）與車削的 12 個解析穩定瓣（`lobe_map`、`smooth_up`、`nearest_up`、`turning_lobes`） | `python ex103_lobe_art.py` |
| `ex102_cycle_art.py` | cycleart：五個一層套一層的 Liénard 極限環（環與環之間用 `ring_index` 分色，穩定實線、不穩定虛線）與 μ = 1…100 的 25 條鬆弛振盪（`nest`、`Frame`、`region_rgb`、`dashed`、`relax`） | `python ex102_cycle_art.py` |
| `ex101_geo_art.py` | geoart：單位球從一點射出的大圓（球面依到 p 的距離分 12 圈、被擋住的線段不畫）與雙曲上半平面從 i 射出的測地線和測地圓（`sphere_fan`、`Raster`、`sphere_hits`、`runs`、`hp_ray`、`dg_core.hp_circle`） | `python ex101_geo_art.py` |
| `ex100_rt_vicsek.py` | walk017：跑-轉＋Vicsek 混合模型（`rt_vicsek.RTVicsek`，旋鈕 $w$：對齊權重，翻滾機率 $(1-w)p_0$）的動畫：菌身依方向著色、翻滾時鞭毛散開，旁邊是 $\varphi(t)$ 與方向玫瑰圖；`stats` 子命令畫 $\varphi$／漲落／均方位移／群集分布對 $w$ 的統計圖；需要 ffmpeg | `python ex100_rt_vicsek.py anim 0.8`、`python ex100_rt_vicsek.py stats` |
| `ex121_rt_trap.py` | walk017 延伸篇三（Angelani, arXiv:2303.03078：陷阱環境中的跑-轉運動）：安全區 $|x|<a$ 外有陷阱，20 顆紅藍粒子跑到卡住（`rt_trap_draw.trap_line`、`swarm_group`／`swarm_update`）；平均捕獲時間 (53) $1+0.25+1=2.25$（Sage 精確 9/4，模擬 2.242）、卡住位置 (50) 的直方圖對理論 | `manimgl ex121_rt_trap.py RtTrapExample` |
| `ex122_gasket_art.py` | gasketart：(−1, 2, 2, 3) 的整數墊片與 Ford 圓（`gasket`、`root_config`、`ford`、`GasketPlate.circles`） | `python ex122_gasket_art.py` |
| `ex123_group_art.py` | groupart：S₄ 依 V₄ 的陪集排列的乘法表，與 Q₈、D₄ 的循環圖（`catalog`、`coset_order`、`maximal_cyclic`、`cycle_layout`） | `python ex123_group_art.py` |
| `ex124_design_art.py` | designart：PG(2, 7) 的循環關聯矩陣，與 GF(5) 的 4 個互相正交拉丁方（`singer`、`mols`、`orthogonal`） | `python ex124_design_art.py` |
| `ex125_ising_art.py` | isingart：256 × 256 的自旋在 T_c（Swendsen–Wang），與 L = 2…8 環面的精確比熱（`sw_run`、`dos`、`exact_c`、`onsager_c`） | `python ex125_ising_art.py` |
| `ex126_quasi_art.py` | quasiart：五重網格的 Penrose 菱形鋪磚，與五道平面波的干涉（`penrose`、`tile_kind`、`waves`） | `python ex126_quasi_art.py` |
| `ex127_poly_art.py` | polyart：120 胞體投影到 H₄ 的 Coxeter 平面，與 Wythoff 萬花筒的 [5,3] 一組（`petrie`、`wythoff`、`solid`） | `python ex127_poly_art.py` |
| `ex128_graph_art.py` | graphart：Hoffman–Singleton 圖的 5 重對稱畫法，與 Petersen 圖的 4 邊著色（`hoffman_singleton`、`layout_hs`、`edge_coloring`） | `python ex128_graph_art.py` |
| `ex129_class_art.py` | classart：判別式 −23 的 Heegner 點軌道（依類上色），與 −3299 的類群 C₃ × C₉（`heegner_orbit`、`disk_lines`、`cayley_layout`） | `python ex129_class_art.py` |
| `ex146_kin_resp.py` | tong_kinetic 第 4 章：阻尼振子的極點都在下半平面（因果）、上半平面的圍道；Re χ、Im χ 雙面板（Tong 圖 11、12），白點是只用 Im χ 的 Kramers–Kronig 主值積分算出的 Re χ | `manimgl ex146_kin_resp.py KinRespExample` |
| `ex139_kin_stoch.py` | tong_kinetic 第 3 章前半：布朗軌跡束沿 ±sqrt(2Dt) 散開；OU 均方位移在雙對數圖上斜率 2 → 1，分界 τ_v = m/γ（水中 1 μm 小球 58 ns） | `manimgl ex139_kin_stoch.py KinStochExample` |
| `ex133_kin_hydro.py` | tong_kinetic 第 2 章後半：密度條紋以聲速 322.6 m/s 往右跑（比平均速率 398.7 慢）；Navier–Stokes 的聲波邊跑邊衰減，1 MHz γ = 6188.5 s⁻¹，衰減長度 ∝ f⁻² | `manimgl ex133_kin_hydro.py KinHydroExample` |
| `ex132_kin_boltz.py` | tong_kinetic 第 2 章前半：Broadwell 四方向箭頭的弛豫，H = −0.6502 → −1.3745；Kac 環 40 顆球 40 步回到全白（N = 500 時 Δ(10) = 0.136 對分子混沌 0.1074） | `manimgl ex132_kin_boltz.py KinBoltzExample` |
| `ex131_kin_hard_disks.py` | tong_kinetic 第 1 章（Tong《Kinetic Theory》）：50 顆二維硬球的動畫、染色球的軌跡；平均自由路徑 0.3333 → 0.2357（$\sqrt2$）→ 0.2228（Enskog）對模擬 0.2236（`kin_draw.Box`、`disks_updater`、`wrapped_path`） | `manimgl ex131_kin_hard_disks.py KinHardDisksExample` |
| `ex132_lattice_art.py` | latticeart：三維格的 Voronoi 胞（`voronoi_3d`、`poly_art` 的 `solids`），與六角格的殼層（`short_vectors`、`cartan`） | `python ex132_lattice_art.py` |
| `ex133_klein_art.py` | kleinart：Schottky 群的珍珠（`schottky`、`tiles`），與祖母配方 t_a = t_b = 2 的 Apollonius 墊片（`grandma`、`limit_curve`） | `python ex133_klein_art.py` |
| `ex134_billi_art.py` | billiart：轉數 2/7 的 Poncelet 星形（`poncelet_lambda`、`poncelet_polygon`）與體育場撞球（`stadium_orbit`） | `python ex134_billi_art.py` |
| `ex135_automa_art.py` | automaart：Rule 30 從一格出發（`eca_seed`）與 Gosper 滑翔機槍 180 代（`life_history`、`PATTERNS`） | `python ex135_automa_art.py` |
| `ex136_amoe_art.py` | amoeart：1 + z³ + w³ − 6zw 的變形蟲（`amoeba_counts`）與一條熱帶三次曲線（`tropical_curve`、`trop_items`） | `python ex136_amoe_art.py` |
| `ex137_orbit_art.py` | orbitart：8 字形編舞（`fig8_state`、`nbody`、`fade_items`）與半長軸相同的 Kepler 橢圓（`kepler`） | `python ex137_orbit_art.py` |
| `ex141_rain_pal.py` | 雨世界 10 個調色盤：色票表 `ex141_swatches.png`（`swatch_sheet`），每個調色盤一張程序產生的區域地圖（`region_map`）與接觸表 `ex141_sheet.png` | `python ex141_rain_pal.py` |
| `ex142_rain_pal2.py` | 雨世界第二批 10 個調色盤：色票表 `ex142_swatches.png`、20 個的總色票表 `ex142_all_swatches.png`，每個調色盤一張程序產生的區域地圖與接觸表 `ex142_sheet.png`（借 ex141 的 `RegionMap`） | `python ex142_rain_pal2.py` |
| `ex143_hachimen.py` | 吉祥物八面君的四種表情（開心、驚訝、想睡、苦惱），四個雨世界調色盤各一隻（`Hachimen`） | `python ex143_hachimen.py` |
| `ex130_little_art.py` | littleart：z = 0.6 + 0.35i 的龍（Littlewood 根的局部樣子），與 e^z 部分和的零點和 Szegő 曲線（`dragon`、`hist_add`、`szego_roots`、`szego_curve`） | `python ex130_little_art.py` |
| `ex99_rt_ecoli_gif.py` | walk017：大腸桿菌跑-轉的二維 GIF（講義 RunTumble1D 的規則搬到平面：隨機方向跑 1，濃度 $c=x$ 上升就多跑 $\alpha\cos\theta$，再翻滾 0.2）：膠囊形菌身＋三根鞭毛（游泳時併成一束擺動、翻滾時散開）、軌跡尾巴、$\alpha=0$ 對 $\alpha=2$、2000 隻的位置分布；漂移 $v=\frac{\alpha/4}{1+\alpha/\pi+0.2}$（$\alpha=2$：0.2722，`check()` 蒙地卡羅核對）；純 numpy＋matplotlib | `python ex99_rt_ecoli_gif.py` |
| `ex98_rt_chemotaxis_gif.py` | walk017：一維跑-轉趨化模型（照 UFL PHZ4710 講義 RunTumble1D：每步擲硬幣定方向，濃度 $c(x)=x$ 上升時多跑 $\alpha\Delta c$）的 GIF：$\alpha=0$ 對 $\alpha=1$ 的粒子、位置分布、$\langle x
angle$ 對 $t$、漂移 $v=\alpha/(2+\alpha)$（更新-報酬推導，$\alpha=1$：$v=1/3$、變異數成長率 $32/27$；`check()` 用講義原始迴圈蒙地卡羅核對）；純 numpy＋matplotlib | `python ex98_rt_chemotaxis_gif.py` |
| `ex97_perm_art.py` | permart：截角八面體的正面（面依子集 S ↔ 補集的方向上色、依朝向變淡）與 100 條線的隨機排序網路（均勻的階梯形楊表經 Edelman–Greene）（`solid`、`solid_faces`、`sorting_network`、`wiring`） | `python ex97_perm_art.py` |
| `ex96_rnt_bowl.py` | walk017 延伸篇（跑-轉粒子，arXiv:2012.02900）：碗裡的紅藍粒子（`rnt_draw.bowl`、`particle_on_bowl`）、$D=0$ 的穩態 (G.4) 三種形狀（$\alpha=2$、$w=k=0.5,1,2$：$P(0)=0.7500,0.5000,0.3183$）、熵產生 $\frac{\alpha w^2}{D(k+\alpha)}=3.3333<\frac{w^2}D=5$ | `manimgl ex96_rnt_bowl.py RntBowlExample` |
| `ex95_chaos_art.py` | chaosart：logistic 分岔圖的密度（直方圖等化後分 8 階）與 Douady 兔子（內部依週期 3 的相位上色）（`bif_density`、`bulb_centre`、`julia_phase`、`density_png`） | `python ex95_chaos_art.py` |
| `ex94_lynch_oscill.py` | Lynch 第 21 章：FitzHugh–Nagumo 振子做的半加器（`OscCircuit`、`SpikeStrips`；$T\in(\frac9{20},\frac45)$、Program 21b 照印時 O1 永遠不振、改括號後 O1 = 0110、O2 = 0001）、乘法器的 16 列真值表、Josephson 結 κ = 1.4 的極限環（圖 21.9） |
| `ex90_ring_barcode.py` | jamcode：22 輛車 540 秒的時空條碼（6 階色帶、塞車帶 −18.5 km/h 往後退），與 88 輛車隨機起點跟著波走時站成的 12 條黑槓（`ring_barcode.speed_field`、`ring_art.field_png`） | `python ex90_ring_barcode.py` |
| `ex89_lynch_fractals.py` | Lynch 第 17 章：Koch 方形一階一階填進菱形（面積 $2-(5/9)^k$，`fill_poly`）、倒 Koch 方形（$(5/9)^k\to0$）、多重碎形 Cantor 集與習題 17.8 的 $f(\alpha)$（端點 0.6309 不是 0；`track_dot`） | `manimgl ex89_lynch_fractals.py LynchFractalsExample` |
| `ex79_poster.py` | 現代主義海報：直式畫面、純色、大字母可超出畫面（`PosterPlate`、`font_glyph`） | `python ex79_poster.py` |
| `ex82_topo_gif.py` | topofont 收縮動畫：粗字母沿纖維收縮回骨架再長回來，存成循環 GIF（`RetractFrames`、`save_gif`） | `python ex82_topo_gif.py` |
| `ex85_perm_family.py` | sjt_perm 第二輯：六邊形鋪滿平面、Heap 與 SJT 的輪狀圖、十二面體的 Hamilton 圈、naive 洗牌的 4／5 次（`perm_hedron`、`heap_perm`、`hamilton`、`fy_shuffle`、`perm2_draw`） | `manimgl ex85_perm_family.py PermFamilyExample -w -l` |
| `ex84_smash_square.py` | 粉碎積：有限集合的點陣壓掉 X∨Y 剩 7 個點；正方形的基點在角落、邊上、中心時壓成 1、2、4 片花瓣（`smash`、`PointGrid`、`collapse_square`） | `manimgl ex84_smash_square.py SmashSquareExample -w -l` |
| `ex85_hopf_sweedler.py` | Hopf 代數：Sweedler 四維 Hopf 代數的乘法表、Δx = c⊗x + x⊗1、對極公理的弦圖，與對極的四步循環 x → −cx → −x → cx（`hopf`、`mult_table`、`diagram_antipode`） | `manimgl ex85_hopf_sweedler.py HopfSweedlerExample -w -l` |
| `ex83_plain_changes.py` | Steinhaus–Johnson–Trotter：四個鐘每次只換相鄰兩個敲遍 24 種順序，再在六邊形上走 Hamilton 圈（`sjt`、`PermRow`、`swap_anim`、`hedron_path`） | `manimgl ex83_plain_changes.py PlainChangesExample -w -l` |
| `ex77_topo_font.py` | topofont：粗字母沿纖維收縮回細骨架，先檢查同倫型與纖維不交叉（`FontPlate`、`fibre_bundle`） | `python ex77_topo_font.py` |
| `ex78_gif_site.py` | 循環 GIF 學習頁：`GifScene` 兩幕（Möbius 帶縮成圓、玫瑰線）→ GIF → 離線 `index.html` | `python ex78_gif_site.py`（輸出 `runs/ex78_site/`） |
| `ex75_only_circle.py` | ringnum onlycircle：純同心圓，圓的數目是位數、圓框粗細是數字（`CirclePlate`） | `python ex75_only_circle.py` |
| `ex63_tu_bump_form.py` | 圓的 Mayer–Vietoris（Tu 2e §26.2）：`tu_ch7.dstar_form` 畫連接同態給的鼓包 1-形式，積分 $a-b$；用 `draw.tdraw.CircleCover`、`circle_graph` 畫 |
| `ex61_tu_mobius_stokes.py` | Möbius 帶不可定向（Tu 2e §23）：`tu_ch6.mobius_edge_winding` 算邊界沿 $\tau_0$ 的積分 $4\pi\ne0$，與 Stokes 矛盾；用 `draw.tdraw.mobius_wire` 畫 |
| `ex58_tu_winding.py` | 閉而不恰當（Tu 2e §19）：`tu_ch5.winding` 算 $\tau_0$ 沿三條閉曲線的積分：$2\pi$、0、$4\pi$；用 `draw.tdraw.curve2d` 畫 |
| `ex57_tu_exp_spiral.py` | 矩陣指數的部分和（Tu 2e §15）：`tu_ch4.exp_rotation_spiral` 給 $e^{tJ}$ 的折線，每項轉 90°、以直角螺旋收進單位圓；用 `draw.tdraw.curve2d` 畫 |
| `ex59_lynch_bifur.py` | Lynch 第 7 章：鞍結分岔的相圖、拋物線、分岔圖同步（`LiveField` 13×9 支活箭頭）；魚的遲滯（`sweep`：$h=1.36$ 塌、$h=0.20$ 才恢復，`HysteresisPath`、`FishIcon`）；SNIC 圓上的一維流（`CircleFlow`，$\gamma=0.01$ 週期 44.3，卡在鬼影） |
| `ex60_lynch_chaos.py` | Lynch 第 8 章：Lorenz 邊畫邊轉（`Space3D`、`Curve3D`）；一團點，週期不散開、混沌收不回來（`Dots3D`）；Rössler 峰值圖由左往右揭開（`DataBox`、`ScatterImage`）；預報的極限（初值準 100 倍只多 5.07） |
| `ex64_lynch_ode.py` | Lynch 第 2 章：斜率場與順著走的小箭頭（`SlopeField`、`ArrowWalker`，例 2.2 的半圓）；$\dot x=x^2-1$ 的相線與地形同步（`PhaseLine.bead`、`PotentialValley`）；assert 式 (2.9) 的 $K=0.28505$、憶阻器迴圈面積 $0.01405$、$0.00188$ |
| `ex65_lynch_lcbif.py` | Lynch 第 10 章：$L$ 逐一換號孵出環（`MovingGraph`、`CycleRings`）；例 10.8 的能量收支（`BudgetRing`、`BudgetBar`）；例 10.10 的環撞上鞍點、週期發散（`FrameCurve`） | `manimgl ex65_lynch_lcbif.py LynchLcbifExample` |
| `ex66_lynch_hilbert.py` | Lynch 第 11 章：例 11.2 畫在 Poincaré 圓盤上（`PoincareDisk`），單行道兩邊各一個環；環數的尺（`BoundBar`）；表 11.1（`HatTable`） | `manimgl ex66_lynch_hilbert.py LynchHilbertExample` |
| `ex62_lynch_poincare.py` | Lynch 第 9 章：極限環的截面與蛛網（`SectionLine`、`CobwebPlot`，$M=e^{-2\pi}$）；Duffing $\Gamma=0.5$ 的 4000 個點連續走完一週，吸引子被拉長、摺回（`PointCloud2D.from_points`）；`ds_poincare` 算出首次相切 $\Gamma_c=0.2635$ 對照 Melnikov $0.2616$ |
| `ex56_lynch_hamilton.py` | Lynch 第 6 章：單擺與相點同步、$H$ 不變；曲面上 $(\pi,0)$ 是鞍點（Hessian $\operatorname{diag}(-5,1)$，更正書上的局部極大）；例 6.5 的 Lyapunov 橢圓 vs 真正的吸引域（最高 $y=2.487$） |
| `ex50_milling_multipliers.py` | 時滯微分方程與銑削顫振：`dde_core.malthus_roots(-1, π/2)` 的最右根正好是 $\pm i$；`milling_core` 的臨界切深 1.688 mm（12100 rpm，二次 Hopf）、1.096 mm（18200 rpm，倍週期）；`draw.mdraw.ComplexPlane` 上切深加大時共軛乘子穿出單位圓 | `manimgl ex50_milling_multipliers.py MillingMultipliersExample` |
m jam}/\Delta t$ 給出同一個值；`draw.ring_draw` 的 RingRoad、CarSet、SimClock 播放 22 台車 | `manimgl ex48_sugiyama_ring.py SugiyamaRingExample` |

寫新場景時照範例的結構：檔頭加 `sys.path`（或已安裝）→ 從數學層取資料並 `assert` → 用 `combkit.draw` 畫 → 繼承 `ChuScene`。

---

## 6. 工具與測試

| 指令 | 用途 |
|---|---|
| `python tests/run_selftests.py` | 純 Python 部分的自我測試；加 `--draw` 再檢查 `combkit.draw` 每個模組都能載入 |
| `python tools/render_check.py <場景檔> <類別>` | 低畫質試渲染＋總覽圖（`runs/<類別>/sheet.png`）；`--frames 3,8` 另抽原尺寸畫面、`--hd` 輸出 1080p。每次在獨立資料夾、用獨立的公式快取與嚴格 LaTeX 模式，可以同時跑好幾個 |
| `python tools/make_api.py` | 重新產生 `API.md` |
| `python -X utf8 tools/make_palettes.py` | 重新產生 `PALETTES.md`、`PALETTES.png`、`data/palettes.json`（全部調色盤；加了新調色盤之後執行） |
| `python tools/sync_from_walk017.py` | walk017 的 `codes/utils/walk1d.py`、`walk_draw.py`、`walk_gf.py`、`lattice_draw.py` 改過之後執行：複製成 `combkit/walk1d.py`、`combkit/walk_gf.py`、`combkit/draw/walk_draw.py`、`combkit/draw/lattice_draw.py`（加一行來源註記），再更新 `API.md` |
| `python tools/sync_from_harter_sym.py` | harter_sym 的 `codes/utils/sym_mat.py`、`sym_abel.py`、`sym_nonabel.py`、`sym_oct.py`、`sym_rot.py`、`sym_prod.py`、`sym_coup.py`、`sym_dyn.py`、`sym_draw.py` 改過之後執行：複製成 `combkit/sym_mat.py`、`combkit/sym_abel.py`、`combkit/sym_nonabel.py`、`combkit/sym_oct.py`、`combkit/sym_rot.py`、`combkit/sym_prod.py`、`combkit/sym_coup.py`、`combkit/sym_dyn.py`、`combkit/draw/sym_draw.py`（加來源註記），再重做 `API.md` |
| `python tools/sync_from_smash_prod.py` | smash_prod 的 `codes/utils/smash.py`、`smash_draw.py` 改過之後執行：複製成 `combkit/smash.py`、`combkit/draw/smash_draw.py`（開頭的 import 改成 combkit 的寫法），再更新 `API.md` |
| `python tools/sync_from_wedge_sum.py` | wedge_sum 的 `codes/utils/wedge.py`、`wedge_draw.py` 改過之後執行：複製成 `combkit/wedge_sum.py`、`combkit/draw/wedge_sum_draw.py`，Sage json 複製到 `combkit/data/wedge_sum_sage.json` |
| `python tools/sync_from_sjt_perm.py` | sjt_perm 的 `codes/utils/` 改過之後執行：`sjt`、`perm_hedron`、`heap_perm`、`fy_shuffle`、`hamilton` 複製成 `combkit/*.py`，`sjt_draw`、`perm2_draw` 複製成 `combkit/draw/*.py`（import 改成 combkit 的寫法），`codes/sage_check/*_sage.json` 複製到 `combkit/data/`，再更新 `API.md` |
| `python tools/sync_from_hopf_alg.py` | hopf_alg 的 `codes/utils/hopf.py`、`hopf_draw.py` 改過之後執行：複製成 `combkit/hopf.py`、`combkit/draw/hopf_draw.py`（畫圖模組的 import 改成 combkit 的寫法），再更新 `API.md` |
| `python tools/sync_from_catalan930.py` | catalan930 的 `codes/utils` 改過之後執行：只覆寫來自 catalan930 的那幾個檔案（它們請改 catalan930 那份再同步，不要在這裡直接改），其他計畫加進來的模組與 `__init__.py` 不會被動到；最後更新 `API.md` |
| `python tools/make_zip.py` | 先跑自我測試，通過後打包成 `..\combkit_v<版本>.zip`；同版本的 zip 已存在時不覆寫（要覆寫加 `--force`），所以舊版 zip 都會留著 |
| `python tools/make_bundle.py` | 連同 ManimGL 一起打包（給新機器用）：`..\combkit_v<版本>_with_manimgl.zip`，內含 `manimgl\`（`manim` 裡 git 追蹤的原始碼，commit fafa083）、`combkit\`、`docs\`（環境與交接、使用說明、新計畫起步指南）、`先讀我_README.md`、`install.bat`（裝固定版本的套件、`pip install --no-deps -e` 兩個套件、跑自我測試）、`requirements_pinned.txt`；先跑自我測試並確認 ManimGL 工作樹沒有修改，同名 zip 不覆寫 |

`runs/` 是試渲染的工作資料夾，可以隨時刪掉。

---

## 7. 在 catalan930 裡，所有程式怎麼分工

catalan930（`manim\projects\catalan930`）用的是同一批程式（放在 `codes/utils/`，import 名稱是 `utils.X`；
本工具包是它的複本，import 名稱改成 `combkit.X`）。

| catalan930 的程式 | 做什麼 | 用到的模組 |
|---|---|---|
| `codes/scenes/scene00a…00m`（卡塔蘭基礎模組） | 三角剖分、括號、二元樹、格子／Dyck 路徑、投票、配對、生成函數 | counting 第 5 節、catalan_draw、polygon_groups |
| `codes/scenes/scene01…09`（Chu 1987） | 不交叉群組、根分解、遞迴、生成函數、Raney 證明 | counting 第 1–4 節、circle_points、polygon_groups、root_figure、lattice_paths、formulas |
| `codes/scenes/sceneM01…M14`（MIT 18.212） | Cauchy 乘積、醉漢走路、平面樹、弧圖、排序、模式、Young 表、鉤長公式 | counting 第 6 節、mit_draw、catalan_draw、lattice_paths |
| `codes/scenes/sceneF01…F08`（Fulton 第 1 章） | Young 表、Schur 多項式、列插入、乘積、jeu de taquin | tableaux、mit_draw |
| `codes/scenes/sceneF09…F19`（Fulton 第 2–4 章） | Knuth 等價、主定理、Pieri、Kostka、行字、L(w,k)、唯一性、R-S-K、矩陣球、應用 | tableaux 第 7 節、fulton_draw、mit_draw |
| `codes/scenes/sceneF28…F41`（Fulton 第 7 章） | 對稱群的表示：tabloid、Specht 模、標準基底、矩陣與特徵標、Young's rule、誘導積與 $\Lambda\cong R$、Frobenius 公式、分支律、straightening、Young 對稱化子、模 3 | rep_data、rep_draw、fulton_draw、tableaux |
| `codes/scenes/sceneF20…F27`（Fulton 第 5–6 章） | 表的因數分解與 LR 數、對稱性、反格字、LR 規則、Remmel–Whitney、對稱多項式的基底、Jacobi–Trudi、對稱函數環 | tableaux 第 8 節、fulton_draw |
| `codes/scenes/sceneF42…F45`（Fulton 第 8 章） | Schur 模 $E^\lambda$、權重與 $\operatorname{Char}=s_\lambda$、Schur–Weyl $E^{\otimes n}\cong\bigoplus E^\lambda\otimes S^\lambda$、Plücker 二次關係（小工具寫在場景檔裡） | tableaux、fulton_draw |
| `codes/scenes/sceneF46…F55`（Fulton 第 9–10 章） | Plücker 座標、旗流形的座標環、Grassmannian 的胞腔、四條線問題（Schubert 計算）、旗流形的胞腔、差商、Schubert 多項式、pipe dream、Bruhat 序、Grassmann 置換 = Schur 多項式 | schubert、schubert_draw、tableaux、fulton_draw |
| `codes/scenes/sceneF56…F65`（Fulton 附錄 A–B 與全書回顧） | evacuation、行插入、Burge、四個角、0-1 矩陣與 Gale–Ryser、鑰匙；胞腔與同調、子簇的類與次數、Chern 類；全書地圖 | fulton_appendix、schubert、tableaux、fulton_draw |
| `codes/scenes/sceneR01…R06`（Raney 引理筆記） | 整數序列的 Raney 引理、最後一個最低點的證明、加強版、出棧序列與 $C_n$、摸牌遊戲 ＝ Raney 的字、勘誤小結 | raney 第 9 節、raney_draw、fulton_draw（版面檢查） |
| `codes/scenes/sceneN01…N12`（Raney (1960) 導讀） | 前序記法與字、還欠幾個引數、三種讀法、Raney 的循環引理證明、雙重計數與 Chu Fig. 1、隨機例子產生器、切開與第一個符號、L*、Lagrange 反演、三項式與 Problem 4983、卷積、總結 | raney、raney_examples、raney_draw、polygon_groups |
| `codes/main.py` | 每個場景的同名子類別＋十四種連續播放（含 `FultonDemo2`、`FultonDemo3`、F28–F41 的 `FultonDemo4`、F42–F45 的 `FultonDemo5`、F46–F55 的 `FultonDemo6`、F56–F65 的 `FultonDemo7`、R01–R06 的 `RaneyLemmaDemo`、N01–N12 的 `RaneyPaperDemo`）（`play_sequence` 依序呼叫各場景的 `construct`） | — |
| `codes/render_all.py` | 一次輸出很多支影片（`--intro`、`--chu`、`--mit`、`--fulton`、`--fulton2`、`--fulton3`、`--fulton4`、各種 demo） | — |
| `codes/check_env.py` | 環境檢查（Python、ManimGL、LaTeX、字型、兩個數學模組的自我測試、試渲染） | counting、tableaux |
| `notes/raney/make_figs.py`（Raney 導讀） | 先檢查導讀寫到的每一個數字，再產生 TikZ 圖與表（沒有對應的動畫） | raney、counting |
| `notes/make_catalan_figs.py`、`notes/make_mit_figs.py`、`notes/mit/make_figs_partK.py` | 講義第 1 節與附錄 A 的 TikZ 圖；先檢查講義寫到的數字再產生 | counting、tikz 的那些函式（本工具包的 `tikz.py` 就是從這裡抽出來的） |

各場景的內容與長度見 catalan930 的 `codes/README.md` 與 `交接說明_HANDOFF.md`。

---

## 8. 注意事項（在 catalan930 踩過的坑）

1. 這是 **ManimGL**（`manimgl`、`ShowCreation`、`from manimlib import *`），不是 Manim Community（`manim`、`Create`）。
2. `custom_config.yml` 只能寫英文（繁中 Windows 用 cp950 讀它）。
3. 中文不要放進 `Tex`，用 `styles.zh()`／`mixed()`；`t2c` 上色要整個因子一起（例如 `x_1^{n_1}`）。
4. Tex 字串開頭／結尾不要有 `\;`、`\,`；用 `t2c` 時不要用 `\left( … \right)`（改 `\Big(`）。否則「帶顏色標記」的編譯會失敗，
   ManimGL 卻不報錯、沿用上一個公式。`tools/render_check.py` 的嚴格模式會把這種錯誤直接報出來。
5. `Tex("a", "b")[1]` 是第 2 個字形，不是第 2 段。
6. 要連續播放多個場景（像 catalan930 的 `play_sequence`）時，輔助函式寫成**模組層級的函式**，不要寫成場景的方法。
7. 不要在同一個資料夾同時跑多個 `manimgl`（`latex_cache/working.tex` 會互相覆蓋）；ManimGL 預設的公式快取
   （`%LOCALAPPDATA%\manim\manim\Cache`，SQLite）在很多程式同時寫入時曾經損毀（錯誤訊息 `database disk image is malformed`）。
   平行渲染請用 `tools/render_check.py`（各自的資料夾與快取）。快取損毀時把那個資料夾刪掉或改名即可，ManimGL 會重建。
8. 自訂 Mobject 的屬性不要和 ManimGL 撞名（`.parents`、`.color`、`.stroke_width`）；放在 dict／list 裡的子物件不會跟著 `.copy()` 複製。
9. `self.play(Indicate(Dot(...)))`、`Indicate(Line(...))`：Indicate 會把**新建的**物件加進場景，動畫結束後它留在畫面上。要先存成變數，之後一起 FadeOut。
10. `ImageMobject`（照片、Sprite）不能放進 `VGroup`（`Only VMobjects can be passed into VGroup`）；和文字一起淡出用 `Group(...)`。
11. Git Bash 的 heredoc 會吃掉 Python 字串裡的反斜線（`\frac` 會變成換頁字元＋`rac`、`\alpha` 會變成響鈴字元＋`lpha`）；含反斜線的修補腳本請用檔案寫好再執行。

---

## 9. 版本、來源與授權

- 版本號只寫在 `combkit/__init__.py` 的 `__version__`（`pyproject.toml` 會讀它）。
- 1.239.0（2026-12-04）：新增 `threshold_sde.py`（門檻擴散與 AMLE：模擬、平穩密度與 $\kappa$ 遞迴、固定門檻的閉式解、門檻搜尋、資訊準則、反射原理、平均首達時間、Mehler 核；Sage 對照 20 項）、`draw/weird_film.py`（`FilmScene`：隨機調色盤＋隨機怪核模板的背景 `rand_backdrop`、照旁白長度走的 `say`、音效提示與 `cues.json`、`card`／`reveal`／`table`／`curve`／`hist`）、`draw/weird_sound.py`（合成音效、白雜訊、`weird_voice`、配樂串接、`make_film` 接片混音）。範例 `ex218`。來源：`manim\projects\amle_weird`。
- 1.240.0（2026-12-04）：`draw/weird_film.py` 的 `FilmScene` 加英文字幕（`subs`＋`load_subs`：中文字幕下面一行小字英文，另寫 `.en.srt`；`WEIRD_EN=0` 關掉）；`draw/weird_sound.py` 加背景的隨機摩斯密碼（`morse`、`morse_units`、`morse_decode`、`morse_plan`，`make_film(..., morse_words=…)`，時刻表 `_morse.txt`）與 `plain_tex`。範例 `ex218` 兩樣都用上。來源：`manim\projects\amle_weird` 的 1080p 版。
- 1.241.0（2026-12-04）：新增 `weird_beamer.py` 與 beamer 主題檔 `data/weird_beamer/beamerthemeweirdcore.sty`：任何 beamer 加一行 `\usetheme{weirdcore}` 就變怪核風格（每頁換調色盤、棋盤地板、眼睛、Win95 標題列、白色視窗、白紙方塊；全向量、中文只嵌一套標楷體、粗體不另外嵌字）；`python -m combkit.weird_beamer 某份.tex` 自動轉檔並編譯；`compact` 選項是「頁數越少越好」的緊湊版。`pyproject.toml` 的 package-data 加了 `data/weird_beamer/*.sty`。範例 `ex219`。來源：`manim\projects\amle_weird\beamer`（12 頁 304 KB，改用這個主題後逐頁比對和原來一樣）。沒有 Sage 對照：這是排版，不是數學。沒有試過 Linux／macOS（那裡沒有標楷體，主題會改用找得到的字型或關掉中文句子，這條路沒測）。
- 1.241.1（2026-12-04）：`beamerthemeweirdcore.sty` 的短指令名不再蓋掉文件自己的定義：`\R`、`\Bl`、`\kb`、`\tg`、`\blkset`、`\look` 改用 `\providecommand`，`B`、`col` 環境只在沒人定義時才定義；另外提供一定存在的 `\wcR`、`\wcBl`、`\wckb`。原因：很多講義把 `\R` 定成實數，1.241.0 會報「已經定義」。第一個實際的轉檔例子：`manim\projects\armstrong_bt\notes\ch03\slides\`（導讀 §3.1 → 普通 beamer 9 頁 → 怪核版）。只重跑了 `python -m combkit.weird_beamer --tex` 和 amle_weird 的 `build.py`，沒有重跑整套自我測試（只改了 `.sty`）。
- 1.242.0（2026-12-05）：`draw/weird_sound.py` 的 `make_film` 加 `speed`（播放倍率，例如 1.5：畫面重新編碼、影格率不變；旁白用 atempo 加快、音高不變；音效與摩斯密碼照新的時刻放、本身不加快；配樂維持原速；字幕與章節的時刻跟著縮）、`height`（把畫面縮到這個高度，例如拿 1080p 的各幕做 720p 的成品）、`crf`；另有 `frame_rate(path)`、`scale_cues(cues, speed)`。`speed=1` 且不給 `height` 時和以前一樣無損接片。來源：`manim\projects\amle_weird` 的第三版（1.5 倍速）。
- 1.243.0（2026-12-11）：新增 `draw/transitions.py`：100 種轉場（十類各十種：擦除、遮板、光圈、推移、縮放、翻轉、溶解、粒子、扭曲、故障），`play_transition(scene, old, new, how)`、`TransitionMixin.go`、`pick`／`find`／`catalogue`；範例 `ex220`（全部依序播一次＋十種精選），工具 `tools/transition_sheet.py`（總覽圖），總覽圖 `TRANSITIONS.png`。全部是自己設計的，沒有借用外部程式碼。沒有 Sage 對照：這是動畫，不是數學。
- 1.238.0（2026-12-03）：怪核模板的物件改成隨機擺放。六個模板加 `layout="random"`（預設）／`"fixed"`：眼睛、蘑菇、花、人、椅子的數量、大小、位置、角度由 `seed` 決定；`seed=None` 每次不同（seed 記在 `k.meta`）；數量參數 `n_eyes`、`n_figures`、`rows`、`n_flowers`、`n_chairs` 可給數字或範圍。新增 `scatter`、`fresh_seed`、`LAYOUTS`；`compose` 的個數可寫範圍；`WeirdLesson.eyes`。**模板不加參數時的輸出和 1.237.0 不同**（要舊的構圖加 `layout="fixed"`，逐像素相同，比對過六個模板各兩個 seed）；`compose`／`mix` 個數是整數時輸出不變（`mix` 六張比對過）。`ex213`、`ex216` 改成 `layout="fixed"`，輸出不變。範例 `ex217`。沒有 Sage 對照：這是排版，不是數學。
- 1.237.0（2026-12-03）：怪核模板可以換調色盤。`draw/weird_fx` 加 `pal=`（六個模板、`compose`、`mix`、`roughen`）、`use_palette`／`set_palette`／`as_pal`／`pcol`、`WEIRD_PALS`（八組內建）、`pal_from_colors`（任何一串色碼或調色盤庫的調色盤 → 14 個角色）、`role_of`、`lab`／`unlab`／`mix_hex`、`palette_card`；`draw/weird_lesson` 的 `WeirdLesson` 加 `palette` 屬性、`set_palette`、`c`。不給調色盤時輸出和 1.236.0 逐像素相同（六個模板、`mix` 六張、`roughen` 比對過）。範例 `ex216`。沒有 Sage 對照：Sage 沒有 OKLab；色彩換算用兩種方式核對——「來回一趟得到原色碼」，以及紅、綠、藍、白四色的 OKLab 值和 Ottosson 發表的參考值相差不到 6e-4（都在 `check()` 裡）。
- 1.236.0（2026-12-03）：新增 `galton_watson.py`（Galton–Watson 分支過程：$f_n$ 的精確係數、滅絕機率、平均與變異數、Poisson、兩個封閉形式的例子、Otter–Dwass、Borel、循環引理、和原 GIF 相同的模擬資料 `gif_data`；Sage 對照 14 項）與 `draw/weird_lesson.py`（怪核風格的教學影片基底 `WeirdLesson`：怪核背景＋白紙與 Windows 95 視窗上的清楚公式、字幕、GIF 播放器、家族樹），範例 `ex215`。來源是使用者的講義（外部素材 `BRANCHING_ASSETS`）；完整的 12 幕影片在 `manim\projects\gw_weird`。
- 1.235.0（2026-12-03）：新增 `draw/weird_fx`（怪核模板，全部程式畫：`floor_uv`／`checker_floor`／`plane_tex`／`path_layer`、`sky`、`tunnel`、`corridor`、`render_boxes`＋`stairs_boxes`／`chair_boxes`；物件 `eye`、`house`、`door`、`mushroom`、`figure_star`、`tv_figure`、`flower_eye`、`rainbow`、`mist`；`ghost_text`、`grain_layer`、`pillarbox`、`degrade`；六個模板 `tpl_watchers`／`tpl_corridor`／`tpl_mushroom`／`tpl_dream`／`tpl_stairs`／`tpl_pool`；美術風格 `lowres`、`rough_cutout`、`paint_text`、`scribble`、`WEIRD_TEXTS`／`pick_text`、`apply_look`、`roughen`；混搭 `SCENES` × `PROPS` × 字：`compose`、`mix`、`place_ground`；`WEIRD_MUSIC_PROMPTS`），範例 `ex213`、短片 `ex214`。沒有 Sage 對照（只有透視投影）。
- 1.234.0（2026-12-03）：新增 `draw/kitsch_fx`（「糟糕設計」模板：`word`／`style` 做立體字、多層描邊、浮雕、發光；背景 `halftone_bg`／`moire_bg`／`panel_bg`；裝飾 `star`、`sphere`、`molecule`、`bubble`、`sparkle`、`star_border`、`lace_border`、`chain`；`Kitsch` 圖層與五個模板 `tpl_star`／`tpl_lace`／`tpl_molecule`／`tpl_balls`／`tpl_rollcall`；`Kitsch.mobs()` 進 ManimGL），範例 `ex212`。沒有數學計算，所以沒有 Sage 對照。全套自我測試與 zip 和 1.233.0 一起做（1.233.0 沒有單獨的 zip）。
- 1.233.0（2026-12-03）：新增 `draw/plate_mix`（把現成圖片塞進數學物件：`disc_face`、`mosaic`、`packed_discs`、`cells_image`、`glow_rgba`、`lineart_points`、`tone_grid`、`word_fill`／`word_outline`／`weight_portrait`、`pil_mob`、`braid_mob`、`ring_tracks`、`perm_layout`、`simplex`），整理自 wojak 計畫第 11–30 張範例圖，做的時候學到的事寫在模組開頭；範例 `ex211`。沒有新的數學計算，所以沒有 Sage 對照。
- 1.232.0（2026-12-02）：新增 `draw/storm_fx`（閃電＋發光眼睛的哏圖合成：bloom、雲、中點位移法閃電、`storm_portrait`、`measure_grid`）與 `draw/sprite_kit`（圖片加工 `rgba`／`duotone`／`dye`／`stack_layers`、`Sprite`、`TimelineScene`、`deliver`／`verify`／`frame_sheet`）；整理自 wojak 計畫（十張範例圖、四張「6 7」哏圖、十秒短片），經驗寫在兩個模組開頭；範例 `ex209`、`ex210`（用自己畫的示範頭，不帶 Wojak 素材）。
- 1.231.0（2026-12-01）：`examples/ex208_zev_new_modules.py`：宙黑體＋`sa_levy`／`clifford_torus`／`six_circles`（fontart 第五批 40–51 的縮小版；4K 成品與理論說明在 manim\projects\art\fontart\，`notes\fontart5_理論.md`）。模組本身沒有改。
- 1.230.0（2026-11-30）：修正 `font_forms.zev_bitmap`：畫布原本只有 px＋64 高，字從 1.16 em 的上升線往下畫，底部被裁掉，墨量偏低約 10%（改成 1.6 em＋64 見方，並 assert 沒碰到邊）。新增 `zev_location`、`zev_coords`（不經 instancer 的 gvar 插值：正規化、avar、tent 函數、IUP）、`zev_shape`、`zev_nf_xor`、`zev_nf_same`（N／F 輪廓聯集後的對稱差面積；點陣比較會被 FreeType 自動 hinting 干擾）；`zev_nf_rgba` 裁成 em 方框。fontart 第 18、21 張已重出（同步自 fontart）。
- 1.229.0（2026-11-30）：新增 `cartpole`（推車倒單擺）、`permuto_ham`（P_4 的 44 個 Hamilton 圈與 4 個對稱類）、`soft_photon`（軟光子恆等式與計數證明）、`impact_pendulum`（單擺撞擊彈簧磚塊的混合系統）；整理自 math_proj 的 math_qa、soft_photon、pendulum_block；範例 `ex204`–`ex207`。
- 1.228.0（2026-11-30）：新增 `sa_levy`（一維自避 Lévy flight 的 pivot MC、內部距離與兩鏈接合估計、掃描／分析／四格圖、正式結果 `SCAN2`；整理自 math_proj/sa_levy）；`examples/ex202_sa_levy.py`；`examples/ex203_six_circles.py`（六圓定理的三格圖，原 math_proj/six_circles/make_fig.py）。
- 1.227.0（2026-11-30）：新增 `nv_core`（自旋 1 NV 鏈的精確演化、去相位主方程、MPS／MPDO 截斷、opEE、QFI／SLD／變分式、論文圖校準 PRESETS；`check()` 56 項含 SageMath 對照）與 `draw/nv_draw.py`、`data/nv_data.npz`、`sage_check/nv_core_sage.json`（同步自 atom_zen：Saiphet & Braun, PRA 111, 022604 (2025)）；`tools/sync_from_atom_zen.py`；`examples/ex200_nv_chain.py`。
- 1.226.0（2026-11-30）：`font_forms`／`draw/font_art` 加宙黑體（可變字型）的工具：`zev_*`、`zglyph`、`zrow`、`zt`、`ZevPlate`（同步自 fontart 第三批）；`examples/ex199_zev_hei.py`。第四批：`ZevCanvas`（上千個宙黑體字蓋在一張 4K 點陣上）；`examples/ex201_zev_canvas.py`。
- 1.225.0（2026-11-27）：新增 `clifford_torus`（Clifford 環面與其測地線，合併自 math_proj/clifford_torus 的 clifford.py、geodesics.py）與 `six_circles`（六圓定理：鏡射證明、Malfatti、假鏈反例）。
- 1.224.0（2026-11-27）：新增 `lattice_levy.py`（整數晶格上的長程跳躍：特徵函數級數、u_t、更新方程的 FFT 求倒數、回家機率、Monte Carlo；Sage 對照）；`draw/vhs_fx.py` 加 `vhs_photo`、`img_point`、`flash`、`morse_wav`／`decode_morse`、`color_bars(morse=)`、`write_clock_json`／`clock_json`；注意事項 9–11；`examples/ex198_vhs_lattice_levy.py`。整理自 walk017 LecNew「離格通知２」。
- 1.223.0（2026-11-26）：新增 `draw/vhs_fx.py`（VHS 錄影帶／analog horror 外觀，整理自 walk017 LecNew「離格通知」）；`mobius_angel` 加花紋變體 `variant`／`angel_variation`（0 是原本的花紋）；`tests/run_selftests.py` 跑 `combkit.draw.vhs_fx` 的檢查；`examples/ex197_vhs.py`。
- 1.222.0（2026-11-24）：`draw/motion_fx.py` 加 Motion Prompt 第二批 #023 Glitch／glitch_frames／rgba_gif、#004 LineDraw、#002 Stagger、#138 Blinds、#136 boil（walk017 LecNew lec03 恐怖動畫用）；CountUp 改左邊對齊；`examples/ex196_motion_fx2.py`。
- 1.221.0（2026-11-24）：新增 `draw/motion_fx.py`（Motion Prompt 的 #129 Scramble、#007 CountUp、#024 ImpactDrop、#125 Pulse，MIT，照原規格搬數字）；`tests/run_selftests.py` 跑 `combkit.draw.motion_fx` 的檢查；`examples/ex195_motion_fx.py`。
- 1.220.0（2026-11-24）：新增 `mobius_angel`（公式做的莫比烏斯帶 → 體素 → 像素圖；`voxelize`、`ortho_views`、`view_sheet`）；`tests/run_selftests.py` 的 EXPECT 加 `mobius_angel`；`examples/ex194_mobius_angel.py`。
- 1.219.0（2026-11-24）：sprite stacking：新增 `sprite_stack`（取自 danielwh2/sprite-stacking，MIT；附 `sprite_stack_LICENSE.txt`、`sprite_stack_viewer.html`）、`draw/sprite_stack_draw.py`（`StackSprite`，用 ManimGL 內建的 `Sprite`）；`tests/run_selftests.py` 的 EXPECT 加 `sprite_stack`，並跑 `combkit.draw.sprite_stack_draw` 的檢查；`examples/ex193_sprite_stack.py`；`save_turntable_gif` 可傳 `shadow`、`outline` 等給 `turntable_frames`（深色底用 `shadow=False`）。
- 1.218.0（2026-11-24）：`draw/retro_slide.py`：`RetroCaptions.say` 照 `say_pad` 加停留時間（tu_dg 的 DGScene 慣例），換成錄影帶版後影片長度和原版一致。實例：tu_dg 全部 119 幕與各章連續播放（`tu_dg/codes/retro_all.py`）。
- 1.217.0（2026-11-23）：wedge_sum（楔和）：新增 `wedge_sum`（含 `data/wedge_sum_sage.json`，SageMath 對照）、`draw/wedge_sum_draw.py`；新增 `tools/sync_from_wedge_sum.py`；`tests/run_selftests.py` 的 EXPECT 加 `wedge_sum`；`examples/ex192_wedge_sum.py`。
- 1.216.0（2026-11-23）：`draw/retro_slide.py` 霓虹發光：`bloom_filter`（三圈光暈、色版門檻、增益有上限）、`bg_threshold`（從影片底色估門檻）、`vhs_post(glow=)`／CLI 第 3 個數字、發光模式不抬黑位（`vhs_filter(lift=)`）；`bokeh` 散景背景（`RetroSlide.BOKEH`）；`check()` 加測 bloom 濾鏡。實例 `tu_dg/codes/retro_demo.py`。
- 1.215.0（2026-11-23）：`draw/retro_slide.py`：`font_has`、`glyph_fallback`、`install_glyph_fallback`（標楷體、芫荽沒有的符號 ≤ ⇒ ℝ ∈ ① 等自動改用 Cambria；`RetroCaptions` 會自動裝）；場景自己寫的「淡出全部」不會再淡掉底色與掃描線（`play` 濾掉、結束後補回），換場時也不再拿下疊加層；斷行：中文句子裡的空白不算斷點、數學式前後和字中間一樣罰；`check()` 加測缺字。
- 1.214.0（2026-11-23）：`draw/retro_slide.py`：`RetroCaptions`（大字幕混入，預設標楷體 42 號、自動斷行：優先斷在標點後、下一行不以標點開頭、避免孤字；鏡頭拉遠空出底部）、`caption_lines`、`MUTE`（保留色相只降飽和）、`vhs_post` 預設 crf 26（16 分鐘從 650 MB 降到約 8 MB）；調色盤角色改存 `self.retro_st`（場景自己的 `self.st` 不再衝突）；`check()` 加測斷行與 MUTE。實例 `armstrong_bt/codes/demo_retro.py`。
- 1.213.0（2026-11-23）：apostol_ma 第 13 章（隱函數與極值）：新增 `implicit_extremum`（含 `data/implicit_extremum_sage.json`，SageMath 對照）、`draw/implicit_extremum_draw.py`；`tools/sync_from_apostol_ma.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `implicit_extremum`；`examples/ex191_implicit_extremum.py`。
- 1.212.0（2026-11-23）：`draw/retro_slide.py` 可以把現成的場景改成字幕機風格：`RetroSlide.RECOLOR`（白灰與指定顏色換色，在 add 和 play 開始前換，所以 FadeIn 不會蓋回原色）、`HUE`／`hue_nearest`（其他飽和色換成色相最近的主色）、`track`、`patch_text`（中文加寬字距）、ChuScene 的 `clear_stage`／`fade_all` 不淡掉掃描線；`patch_colors`（模組命名空間裡的顏色常數一起換，always_redraw 也生效）、`track(max_grow=)`、換色結果快取；`retro_style` 多回傳 `accents`；`check()` 加測換色與字距。實例在 smash_prod：`scenes/k01_toy_retro.py`、`full_demo_retro.py`。
- 1.211.0（2026-11-23）：`draw/swatch_pal.py` 第六批：從 3 張古早教學錄影帶截圖取樣，加 `RETRO_GRID`、`CONGRUENT_SLIDE`、`CIRCUMCIRCLE`，共 30 個；新增 `draw/retro_slide.py`（字幕機幻燈片風格，任何調色盤都能套，含 ffmpeg 錄影帶後製）；`tests/run_selftests.py` 加跑 `retro_slide`，`swatch_pal` 字串改成 30；`examples/ex190_retro_slide.py`。
- 1.210.0（2026-11-23）：apostol_ma 第 12 章（多變數微分）：新增 `multivariable_calculus`（含 `data/multivariable_calculus_sage.json`，SageMath 對照）、`draw/multivariable_calculus_draw.py`；`tools/sync_from_apostol_ma.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `multivariable_calculus`；`examples/ex189_multivariable_calculus.py`。
- 1.209.0（2026-11-23）：`draw/swatch_pal.py` 第五批：從使用者給的 5 張圖取樣，加 `DONT_PANIC`、`CITY_MEADOW`、`STAR_BUNNY`、`GLOW_FLOCK`、`DUSK_HIGHWAY`，共 27 個（不足 5 色的補到 5 色）；自我測試字串改成 27；`examples/ex150_batch5_swatches.png`；`PALETTES.md` 等重出。
- 1.208.0（2026-11-22）：apostol_ma 第 11 章（Fourier 級數與 Fourier 積分）：新增 `fourier_series`（含 `data/fourier_series_sage.json`，SageMath 對照）、`draw/fourier_series_draw.py`；`tools/sync_from_apostol_ma.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `fourier_series`；`examples/ex188_fourier_series.py`。
- 1.111.0（2026-11-08）：sandart（沙堆的恆等元的 12 張平面作品）：新增 `sand_forms`（含 `data/sand_forms_sage.json`，SageMath 對照）與 `draw/sand_art.py`；`examples/ex107_sand_art.py`。
- 1.112.0（2026-11-08）：braidart（辮與結的 12 張平面作品）：新增 `braid_forms`（含 `data/knot_table.json`（KnotInfo 的結表）與 `data/braid_forms_sage.json`（SageMath 對照））與 `draw/braid_art.py`；`examples/ex108_braid_art.py`。
- 1.113.0（2026-11-08）：wignerart（角動量的織錦的 12 張平面作品）：新增 `wigner_forms`（含 `data/wigner_forms_sage.json`，SageMath 對照）與 `draw/wigner_art.py`；`examples/ex109_wigner_art.py`。
- 1.114.0（2026-11-08）：spinart（自旋玻璃的超度量樹的 12 張平面作品）：新增 `spin_forms`（含 `data/spin_forms_sage.json`，SageMath 對照）與 `draw/spin_art.py`；`examples/ex110_spin_art.py`。（1.113.0 的 zip 打包時 `spin_forms` 的草稿已在資料夾裡，所以也被包進去，但沒有登記；以本版為準。）
- 1.115.0（2026-11-08）：coverart（覆疊空間的花窗的 12 張平面作品）：新增 `cover_forms`（含 `data/cover_forms_sage.json`，SageMath／GAP 對照）與 `draw/cover_art.py`；`examples/ex111_cover_art.py`。
- 1.116.0（2026-11-08）：treeart（Butcher 樹林的 12 張平面作品）：新增 `tree_forms`（含 `data/tree_forms_sage.json`，SageMath 對照）與 `draw/tree_art.py`；`examples/ex112_tree_art.py`。
- 1.117.0（2026-11-08）：chladniart（對稱的節線的 12 張平面作品）：新增 `chladni_forms`（含 `data/chladni_forms_sage.json`，SageMath 對照）與 `draw/chladni_art.py`；`examples/ex113_chladni_art.py`。
- 1.118.0（2026-11-08）：persart（持續同調的條碼的 12 張平面作品）：新增 `pers_forms`（含 `data/pers_forms_sage.json`，SageMath 對照）與 `draw/pers_art.py`；`examples/ex114_pers_art.py`。
- 1.119.0（2026-11-08）：tilingart（北極圈的 12 張平面作品）：新增 `tiling_forms`（含 `data/tiling_forms_sage.json`，SageMath 對照）與 `draw/tiling_art.py`；`examples/ex115_tiling_art.py`。
- 1.120.0（2026-11-08）：armstrong_bt（Armstrong《Basic Topology》書前＋第 1 章）：新增 `basic_topo`（含 `data/basic_topo_sage.json`，SageMath 對照）、`tools/sync_from_armstrong_bt.py`；`examples/ex116_basic_topo.py`。
- 1.121.0（2026-11-08）：modart（模形式的色相圖的 12 張平面作品）：新增 `mod_forms`（含 `data/mod_forms_sage.json`，SageMath 對照）與 `draw/mod_art.py`；`examples/ex117_mod_art.py`。
- 1.122.0（2026-11-08）：ellipart（有限域上的橢圓曲線的 12 張平面作品）：新增 `ell_forms`（含 `data/ell_forms_sage.json`，SageMath 對照）與 `draw/ell_art.py`；`examples/ex118_ell_art.py`。
- 1.123.0（2026-11-08）：primeart（素數的星空的 12 張平面作品）：新增 `prime_forms`（含 `data/prime_forms_sage.json`，SageMath 對照；`data/prime_zeta_zeros.json`）與 `draw/prime_art.py`；`examples/ex119_prime_art.py`。
- 1.124.0（2026-11-09）：rootart（根系與 Weyl 群的 12 張平面作品）：新增 `root_forms`（含 `data/root_forms_sage.json`，SageMath 對照）與 `draw/root_art.py`；`examples/ex120_root_art.py`。
- 1.125.0（2026-11-08）：armstrong_bt 第 2 章 Continuity：新增 `basic_cont`（含 `data/basic_cont_sage.json`，SageMath 對照）；`tools/sync_from_armstrong_bt.py` 加一組；`examples/ex120_basic_cont.py`。
- 1.126.0（2026-11-09）：walk017 延伸篇三「陷阱環境中的跑-轉運動」（Angelani, arXiv:2303.03078；動畫 A01–A08）：新增 `rt_trap`（一維跑-轉＋分段常數捕獲率：無限區的 Bessel 解 (17)(19)、穩態 (20)(50)(70)、MSD (32)、Laplace 域自解 `laplace_solve` 與原文係數 (47)(48)(65)–(69)、捕獲時間分佈 (52)(72)（de Hoog 反演；Talbot 在跳躍後會偏）、平均時間 (53) 與四種極限、小 $s$ 展開 (74)(75)、存活與截斷平均、精確輸運格點 `lattice_solve`、事件驅動蒙地卡羅、分數階次擴散 MSD (87)–(97) 與逆穩定從屬子模擬；`check()` 三法互核，讀 `data/rt_trap_sage.json` 和 SageMath 對照 24 項）與 `draw/rt_trap_draw.py`（陷阱數線、粒子群、雙對數框 `LogFrame`）；`tools/sync_from_walk017.py` 加這兩個檔；範例 `examples/ex121_rt_trap.py`。
- 1.127.0（2026-11-09）：gasketart（Apollonius 墊片與 Ford 圓的 12 張平面作品）：新增 `gasket_forms`（含 `data/gasket_forms_sage.json`，SageMath 對照）與 `draw/gasket_art.py`；`examples/ex122_gasket_art.py`。
- 1.128.0（2026-11-09）：groupart（小群的肖像的 12 張平面作品）：新增 `group_forms`（含 `data/group_forms_sage.json`，GAP 對照）與 `draw/group_art.py`；`examples/ex123_group_art.py`。
- 1.129.0（2026-11-09）：designart（有限幾何與組合設計的 12 張平面作品）：新增 `design_forms`（含 `data/design_forms_sage.json`，SageMath 對照）與 `draw/design_art.py`；`examples/ex124_design_art.py`。
- 1.130.0（2026-11-09）：isingart（二維 Ising 模型的 12 張平面作品）：新增 `ising_forms`（含 `data/ising_forms_sage.json`，SageMath 對照）與 `draw/ising_art.py`；`examples/ex125_ising_art.py`。
- 1.131.0（2026-11-09）：quasiart（準晶與非週期鋪磚的 12 張平面作品）：新增 `quasi_forms`（含 `data/quasi_forms_sage.json`，SageMath 對照）與 `draw/quasi_art.py`；`examples/ex126_quasi_art.py`。
- 1.132.0（2026-11-09）：polyart（多面體的影子的 12 張平面作品）：新增 `poly_forms`（含 `data/poly_forms_sage.json`、`data/poly_nets.json`，SageMath 對照）與 `draw/poly_art.py`；`examples/ex127_poly_art.py`。
- 1.133.0（2026-11-09）：graphart（名圖譜的 12 張平面作品）：新增 `graph_forms`（含 `data/graph_forms_sage.json`、`data/graph_named.json`，SageMath 對照）與 `draw/graph_art.py`；`examples/ex128_graph_art.py`。同一版也加上 polyart 扭稜十二面體的部分 Sage 對照（`data/poly_snub_sage.json`：精確的扭稜點與邊長比；f-向量 Sage 算不動，未對照）。
- 1.134.0（2026-11-09）：classart（類數與二次型的 12 張平面作品）：新增 `class_forms`（含 `data/class_forms_sage.json`，SageMath／PARI 對照）與 `draw/class_art.py`；`examples/ex129_class_art.py`。
- 1.135.0（2026-11-09）：littleart（根之美的 12 張平面作品）：新增 `little_forms`（含 `data/little_forms_sage.json`，SageMath 對照）與 `draw/little_art.py`；`examples/ex130_little_art.py`。
- 1.136.0（2026-11-09）：tong_kinetic 第 1 章（Tong《Kinetic Theory》；動畫 K101–K105）：新增 `kin_bump`（Maxwell–Boltzmann、平均自由路徑、鬆弛時間、隨機行走、輸運係數、二維事件驅動硬球；含 `sage_check/kin_bump_sage.json`，SageMath 對照）與 `draw/kin_draw.py`；`tools/sync_from_tong_kinetic.py`；`examples/ex131_kin_hard_disks.py`。
- 1.137.0（2026-11-09）：latticeart（格與球堆積的 12 張平面作品）：新增 `lattice_forms`（含 `data/lattice_forms_sage.json`，SageMath 對照）與 `draw/lattice_art.py`；`examples/ex132_lattice_art.py`。
- 1.138.0（2026-11-09）：kleinart（Indra 的珍珠的 12 張平面作品）：新增 `klein_forms`（含 `data/klein_forms_sage.json`、`data/klein_cusps.json`，SageMath 對照）與 `draw/klein_art.py`；`examples/ex133_klein_art.py`。
- 1.139.0（2026-11-09）：tong_kinetic 第 2 章前半（動畫 K201–K207）：新增 `kin_boltz`（Liouville 相流、BBGKY 尺度、細節平衡、硬球散射、Broadwell、二維硬球 H(t) 與 Loschmidt 反演、Kac 環；含 `sage_check/kin_boltz_sage.json`，SageMath 對照）與 `draw/kin_draw2.py`；`sync_from_tong_kinetic.py` 把 `kin_draw*` 都放進 draw/；`examples/ex132_kin_boltz.py`。
- 1.140.0（2026-11-09）：billiart（撞球軌跡的 12 張平面作品）：新增 `billi_forms`（含 `data/billi_forms_sage.json`，SageMath 對照）與 `draw/billi_art.py`；`examples/ex134_billi_art.py`。
- 1.141.0（2026-11-09）：automaart（細胞自動機的 12 張平面作品）：新增 `automa_forms`（含 `data/automa_forms_sage.json`，SageMath 對照）與 `draw/automa_art.py`；`examples/ex135_automa_art.py`。
- 1.142.0（2026-11-09）：amoeart（變形蟲與熱帶曲線的 12 張平面作品）：新增 `amoe_forms`（含 `data/amoe_forms_sage.json`，SageMath 對照）與 `draw/amoe_art.py`；`examples/ex136_amoe_art.py`。
- 1.143.0（2026-11-09）：orbitart（多體舞蹈的 12 張平面作品）：新增 `orbit_forms`（含 `data/orbit_forms_sage.json`、`data/orbit_zoo.json`，SageMath 對照）與 `draw/orbit_art.py`；`examples/ex137_orbit_art.py`。
- 1.144.0（2026-11-09）：tong_kinetic 第 2 章後半（動畫 K208–K212）：新增 `kin_hydro`（Maxwell 動差、Euler 矩陣與聲速、鬆弛時間近似、Chapman–Enskog、Prandtl 四欄表、Navier–Stokes 模態；含 `sage_check/kin_hydro_sage.json`，SageMath 對照）與 `draw/kin_draw3.py`；`examples/ex133_kin_hydro.py`；README 的 kin_boltz 小節改號 4.2z52b（和 lattice_forms 撞號）。
- 1.146.0（2026-11-10）：tong_kinetic 第 3 章前半（動畫 K301–K305）：新增 `kin_stoch`（Langevin、OU 均方位移、Einstein 關係、白雜訊與 Wick、Z[J]、Edwards–Wilkinson、硬球重粒子；含 `sage_check/kin_stoch_sage.json`，SageMath 對照）與 `draw/kin_draw4.py`；`examples/ex139_kin_stoch.py`。
- 1.147.0（2026-11-10）：armstrong_bt 第 4 章 Identification spaces：新增 `basic_ident`（含 `data/basic_ident_sage.json`，SageMath 對照）；`tools/sync_from_armstrong_bt.py` 加一組；`examples/ex140_basic_ident.py`。
- 1.148.0（2026-11-10）：tong_kinetic 第 3 章後半（動畫 K306–K310）：`kin_stoch` 加 Fokker–Planck、Kramers 逃逸、Kramers 方程、路徑積分、Itô／Stratonovich（`summary_b`、`check_b`；`sage_check/kin_stoch_sage.json` 加 21 個鍵）；`draw/kin_draw4.py` 加第二輪元件。
- 1.149.0（2026-11-10）：新增 `draw/rain_pal.py`：雨世界（Rain World）區域地圖的 10 個調色盤 `RW_OUTSKIRTS` … `RW_SUBTERRANEAN`（顏色取自 wiki 地圖的像素統計），`orbit_art` 一起 import；`tests/run_selftests.py` 加跑 `python -m combkit.draw.rain_pal`；`examples/ex141_rain_pal.py`。
- 1.150.0（2026-11-10）：`rain_pal` 第二批 10 個調色盤（`RAIN2`：`RW_FARM`、`RW_EXTERIOR`、`RW_ROT`、`RW_RUBICON`、`RW_MOON`、`RW_SIGNAL`、`RW_STORMY`、`RW_CORAL`、`RW_URBAN`、`RW_DECAY`，顏色同樣取自 wiki 地圖），`RAIN_REGIONS` 加 `game`，`swatch_sheet` 可指定 names；`examples/ex142_rain_pal2.py`。
- 1.151.0（2026-11-10）：新增 `draw/hachimen.py`：吉祥物「八面君」（截角八面體身體、可動的表情與眼神、對話泡泡）；`tests/run_selftests.py` 加跑 `python -m combkit.draw.hachimen`；`examples/ex143_hachimen.py`。短片在 `projects\art\hachimen`。
- 1.152.0（2026-11-10）：armstrong_bt 第 5 章 The fundamental group：新增 `basic_fund`（含 `data/basic_fund_sage.json`，SageMath 對照）；`tools/sync_from_armstrong_bt.py` 加一組；`examples/ex144_basic_fund.py`。
- 1.153.0（2026-11-10）：新增 `PALETTES.md`（全部 173 個調色盤：底色、字色、主色、亮／暗、來源模組、用在哪些作品，以及在其他計畫裡怎麼用）、`PALETTES.png`（色票總表）、`data/palettes.json`；產生器 `tools/make_palettes.py`。
- 1.156.0（2026-11-10）：新增 `draw/bm_pal.py`：黑山（Black Mesa）19 個主線章節的調色盤 `BM_INBOUND` … `BM_ENDGAME`（顏色取自 Steam 指南裡 77 張地圖截圖的像素統計）；`tests/run_selftests.py` 加跑 `python -m combkit.draw.bm_pal`；`tools/make_palettes.py` 加說明，`PALETTES.md`、`PALETTES.png`、`data/palettes.json` 重出；`examples/ex147_bm_pal.py`。
- 1.166.0（2026-11-12）：`draw/bubble_droste.py` 加 `save_gif_small`，`make()` 另外輸出小於 5 MB 的 `*_small.gif`；`check()` 加驗小版真的壓到上限以下。
- 1.167.0（2026-11-12）：armstrong_bt 第 7 章 Surfaces：新增 `basic_surf`（含 `data/basic_surf_sage.json`，SageMath 對照）；`tools/sync_from_armstrong_bt.py` 加一組並換掉模組之間的 import；`examples/ex155_basic_surf.py`。
- 1.168.0（2026-11-13）：armstrong_bt 第 8 章 Simplicial homology：新增 `basic_homol`（含 `data/basic_homol_sage.json`，SageMath 對照）；`tools/sync_from_armstrong_bt.py` 加一組；`examples/ex156_basic_homol.py`。
- 1.207.0（2026-11-22）：apostol_ma 第 10 章（Lebesgue 積分）：新增 `lebesgue_integral`（含 `data/lebesgue_integral_sage.json`，SageMath 對照）、`draw/lebesgue_integral_draw.py`；`tools/sync_from_apostol_ma.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `lebesgue_integral`；`examples/ex187_lebesgue_integral.py`。
- 1.206.0（2026-11-22）：`draw/swatch_pal.py` 第四批：從使用者給的 5 張圖（3 張書封、明信片、插畫）取樣，加 `MIR_ORBITAL`、`GAUSS_MEASURE`、`PERSISTENT_BEADS`、`FLORA_CARD`、`SUNNY_YOLK`，共 22 個（不足 5 色的補到 5 色）；自我測試字串改成 22；`examples/ex150_batch4_swatches.png`；`PALETTES.md` 等重出。
- 1.205.0（2026-11-22）：apostol_ma 第 9 章（函數列）：新增 `function_sequences`（含 `data/function_sequences_sage.json`，SageMath 對照）、`draw/function_sequences_draw.py`；`tools/sync_from_apostol_ma.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `function_sequences`；`examples/ex186_function_sequences.py`。
- 1.204.0（2026-11-21）：apostol_ma 第 8 章（無窮級數與無窮乘積）：新增 `infinite_series`（含 `data/infinite_series_sage.json`，SageMath 對照）、`draw/infinite_series_draw.py`；`tools/sync_from_apostol_ma.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `infinite_series`；`examples/ex185_infinite_series.py`。
- 1.203.0（2026-11-21）：apostol_ma 第 7 章（Riemann–Stieltjes 積分）：新增 `riemann_stieltjes`（含 `data/riemann_stieltjes_sage.json`，SageMath 對照）、`draw/riemann_stieltjes_draw.py`；`tools/sync_from_apostol_ma.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `riemann_stieltjes`；`examples/ex184_riemann_stieltjes.py`。
- 1.202.0（2026-11-21）：gillis_walk：新增 `gillis_turn`（Gillis 1960 轉彎走路，含 `data/gillis_turn_sage.json`）、`gillis_bias`（Gillis 1956 向心偏置走路，含 `data/gillis_bias_sage.json`；兩者已和 SageMath 對照）、`draw/gillis_turn_draw.py`、`draw/gillis_bias_draw.py`；新增 `tools/sync_from_gillis_walk.py`；`tests/run_selftests.py` 的 EXPECT 加兩個模組；`examples/ex183_gillis_bias.py`。
- 1.201.0（2026-11-20）：新增 `voice`：任何 ManimGL 場景都能用的自動配音（`VoiceMixin`／`VoiceScene` 的 `voice()`、`say()`、`start_voice()`、`wait_voice()`；edge-tts 或 Windows 內建語音、快取、底部字幕、同名 .srt）；`examples/ex182_voice.py`。
- 1.200.0（2026-11-19）：新增 `lever_spring`（槓桿＋彈簧的精確模型與理論：genus-2 週期、ℓ 空間封閉式、分岔集合與尖點、Melnikov、受迫 λ1）；`attractor3d` 加理論函式（`circ_eigs`、`equilibria`、`halvorsen_diag`、`thomas_hopf`、`kaplan_yorke`、`thomas_scan`）與對應的 `check()`；`tests/run_selftests.py` 的 EXPECT 加 `lever_spring`；`examples/ex181_lever_spring.py`。
- 1.199.0（2026-11-19）：apostolart 第五批（Apostol 第 6 章的 10 張 4K 桌布，41–50）：新增 `bv_forms`（含 `sage_check/bv_forms_sage.json`，20 項）；`draw/apostol_art.py` 重新同步（檔尾加 `rect`、`bow_tie`、`polyline_len`、BV_SLATE、BV_SAND）；`tools/sync_from_apostolart.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `bv_forms`；`examples/ex180_apostol_bv_art.py`。
- 1.198.0（2026-11-19）：apostol_ma 第 6 章（有界變差與可求長曲線）：新增 `bounded_variation`（含 `data/bounded_variation_sage.json`，SageMath 對照）、`draw/bounded_variation_draw.py`；`tools/sync_from_apostol_ma.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `bounded_variation`；`examples/ex179_bounded_variation.py`。
- 1.197.0（2026-11-19）：pulsating_am 的英文字幕：`pulsating_subs.srt` 加 `texts`（換語言、時間不變）、新增 `wrap`（兩行平均折行）；`pulsating_voice.EDGE_TTS` 可用環境變數 `EDGE_TTS` 指定；由 `tools/sync_from_pulsating_am.py` 同步。
- 1.196.0（2026-11-19）：pulsating_am 的字幕檔：新增 `pulsating_subs`（空跑場景記下每句 `pulsating_voice.say` 的時間——時間照真的 render 一格一格走、不畫圖不寫檔不解碼影片；`$...$` 轉 Unicode；寫 SRT；配音互相關核對時間）；`pulsating_voice.say` 加 `LOG`（設成 list 才記錄，平常不影響）；`tools/sync_from_pulsating_am.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `pulsating_subs`；`examples/ex178_pulsating_subs.py`。
- 1.195.0（2026-11-18）：apostolart 第四批（Apostol 第 5 章的 10 張 4K 桌布，31–40）：新增 `deriv_forms`（含 `sage_check/deriv_forms_sage.json`，19 項）；`draw/apostol_art.py` 重新同步（檔尾加 `clip_rect`、`seg_in_box`、DERIV_DUSK、DERIV_CREAM）；`tools/sync_from_apostolart.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `deriv_forms`；`examples/ex177_apostol_deriv_art.py`。
- 1.194.0（2026-11-18）：apostol_ma 第 5 章（導數）：新增 `derivatives`（含 `data/derivatives_sage.json`，SageMath 對照）、`draw/derivatives_draw.py`；`tools/sync_from_apostol_ma.py` 加一組；`examples/ex175_derivatives.py`。apostolart 第三批（Apostol 第 4 章的 10 張 4K 桌布，21–30）：新增 `limit_forms`（含 `sage_check/limit_forms_sage.json`，19 項）；`draw/apostol_art.py` 重新同步（檔尾加 `cobweb_path`、`ramp_items`、`level_image`、LIMIT_INK、LIMIT_PAPER）；`tools/sync_from_apostolart.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `limit_forms`、`derivatives`；`examples/ex176_apostol_limit_art.py`。
- 1.193.0（2026-11-18）：pulsating_am（Pulsating Active Matter, PRL 2023）：新增 `pulsating`、`pulsating_raster`、`pulsating_sound`、`pulsating_voice`、`draw/pulsating_draw.py`；`tools/sync_from_pulsating_am.py`；`examples/ex174_pulsating.py`。
- 1.192.0（2026-11-18）：apostol_ma 第 4 章（極限與連續）：新增 `limits_continuity`（含 `data/limits_continuity_sage.json`，SageMath 對照）、`draw/limits_continuity_draw.py`；`tools/sync_from_apostol_ma.py` 加一組；`examples/ex173_limits_continuity.py`。
- 1.191.0（2026-11-18）：新增 `attractor3d`（Halvorsen、Thomas 吸引子：整批 RK4、Lyapunov 譜、發光點雲渲染、對稱化的無縫旋轉 GIF；不需要 ManimGL）；範例 `ex172_attractor3d`；`tests/run_selftests.py` 的 EXPECT 加 `attractor3d`。
- 1.190.0（2026-11-18）：從 `back_film` 拆出通用的 `film_kit`（節拍格、循環與事件掃描、攝影機、9 種轉場、字、分段平行算圖、混音與母帶、SRT）；`back_film`、`back_srt` 改用它（輸出逐位元不變）；範例 `ex171_film_kit`；`tests/run_selftests.py` 檢查 `film_kit check ok`。
- 1.189.0（2026-11-17）：`back_film` 加 4K（`set_res("4k")`／`--4k`：場景 4800×2700 → 3840×2160，所有像素尺寸乘 `PX = OW/1280`；`mux(檔名)`，聲音沿用 720p 的 mix.wav）；新增 `back_srt`（影片的 YouTube 字幕 SRT，時刻取自 back_film 的時間表；不帶參數只檢查，`write` 才寫檔）；`tests/run_selftests.py` 加跑 `python -m combkit.back_srt`。
- 1.188.0（2026-11-17）：backroomart Level 0–9 合成影片：新增 `back_film`（攝影機、9 種轉場、音樂小節線時間表、事件逐格掃描後放音效、numpy 混音）；`tools/sync_from_backroomart.py` 加一組；`tests/run_selftests.py` 加跑 `python -m combkit.back_film`。
- 1.187.0（2026-11-17）：apostolart 第二批（Apostol 第 3 章的 10 張 4K 桌布，11–20）：新增 `topo_forms`（含 `sage_check/topo_forms_sage.json`，SageMath 對照 15 項）；`draw/apostol_art.py` 重新同步（檔尾加 `semi_arch`、`band_image`、TOPO_TEAL、TOPO_LINEN）；`tools/sync_from_apostolart.py` 加一組；`tests/run_selftests.py` 的 EXPECT 加 `topo_forms`；`examples/ex170_apostol_topo_art.py`；順手修好 4.2z84 說明裡被跳脫字元弄壞的路徑。
- 1.186.0（2026-11-17）：修正 `back_gif`：Pillow 的 `ImageDraw.text()` 畫在 RGB 圖上會忽略 fill 的透明度，沒有旋轉的字一律變成不透明；新增 `AlphaDraw`（先畫灰階遮罩再貼），所有 `ImageDraw.Draw(img, "RGBA")` 換成它。`make()` 加參數 `suffix`（預設 `"_v2"`），修正後的 GIF 另存成 `<名稱>_v2.gif`，不會跳過或覆寫舊檔。
- 1.185.0（2026-11-17）：apostol_ma 第 3 章（點集拓撲）：新增 `point_topology`（含 `data/point_topology_sage.json`，SageMath 對照）、`draw/point_topology_draw.py`；`tools/sync_from_apostol_ma.py` 加一組；`examples/ex169_point_topology.py`；順手修好 1.182.0 說明裡被跳脫字元弄壞的 `\varphi`、`\times`。
- 1.184.0（2026-11-17）：backroomart 第三批：新增 `back_more`（後室 Level 3、5、8、9、12–19 各兩張 4K＋一段 5 秒循環 GIF，Pillow；邊界迴路與辮狀迷宮的圖數據和 SageMath 對照，`sage_check/back_more_sage.json`）；`back_forms.BR_PAL` 加 12 個調色盤；`tools/sync_from_backroomart.py` 加一組；`tests/run_selftests.py` 加跑 `python -m combkit.back_more`。
- 1.183.0（2026-11-17）：apostolart（Apostol 第 2 章的 10 張 4K 桌布）：新增 `apostol_forms`（含 `sage_check/apostol_forms_sage.json`，SageMath 對照 11 項）、`draw/apostol_art.py`（接在 `orbit_art` 之後）、`tools/sync_from_apostolart.py`；`examples/ex168_apostol_art.py`。
- 1.182.0（2026-11-17）：apostol_ma 第 2 章（集合論）：新增 `set_notions`（含 `data/set_notions_sage.json`，SageMath 對照）、`draw/set_notions_draw.py`；`tools/sync_from_apostol_ma.py` 改成一般化的 import 替換；`examples/ex167_set_notions.py`。
- 1.181.0（2026-11-16）：`draw/bunny.py` 加蝙蝠耳朵：`Bunny(ears="bat", swivel=1.0)`；新函數 `bat_frame`、`bat_ear_points`、`bat_field`、`bat_pattern`、`bat_width`、`bat_rib_dirs`，方法 `Bunny.bat_frame`、`Bunny.bat_ribs`；顏色 `batear`、`membrane`、`rib`（沿用兔子的灰與淡粉）；`check()` 多驗蝙蝠耳朵；`examples/ex165_bunny.py` 加第四張蝙蝠耳朵版，並把每張改成 640×360（原本 480×360 會把兔子壓成橢圓）。短片 `projects\art\bunny\videos\BatBunny.mp4`。
- 1.180.0（2026-11-16）：新增 `sil_text`、`sil_gif`、`sil_bare`（剪影 PNG → 關鍵字文字剪影＋沿輪廓的文字邊緣 4K，及流動／如雨若下／閃爍三版 5 秒循環 GIF；`sil_bare` 是只留人物的透明背景版，關鍵字約兩倍、字更小；出自 `projects/art/bandsilart`）、`data/bandsil_keywords.json`、`data/bandsil_keywords_x2.json`、`tools/sync_from_bandsilart.py`；`tests/run_selftests.py` 加跑兩者的 check。
- 1.179.0（2026-11-16）：backroomart 第二批：`back_forms.pipe_mask`、`DBL`、6 個 BR_* 調色盤；`draw/back_art.stamp_rot`；`back_gif` 加 Level 1、2、4、6、7、10 的循環 GIF 與 `put_rot`；修正：`python -m combkit.back_gif` 不帶參數不再產生 GIF。
- 1.178.0（2026-11-16）：新增 `back_gif`（後室 Level 0、11、37 各一段 5 秒無縫循環 GIF，720p，Pillow；`make` 另寫 < 5 MB 的小版）；`BR_*` 調色盤移到 `back_forms.BR_PAL`（`draw/back_art.py` 從那裡登記）；`tests/run_selftests.py` 加跑 `python -m combkit.back_gif --check`。
- 1.177.1（2026-11-16）：`draw/bunny.py` 花紋與交界改成平滑邊緣：花紋改為有號場（`body_field`、`head_field`），被等高線穿過的面用 `split_quad` 切成兩塊（含鞍點情形）；部分埋進別的部位的面用 `clip_outside`（Sutherland–Hodgman）沿交界裁掉，身體埋進頭的部分也裁；切出的每一塊用自己頂點的平均深度排序；眼睛、鼻子加深度偏移畫在頭的上層；倒影用一半密度網格（`mirror_detail`）；`check()` 多驗切塊面積守恆與裁切；`examples/ex165_bunny.py` 的倒影面數斷言隨之調整。短片 `projects\art\bunny\videos\BunnyBall_v3.mp4`。
- 1.177.0（2026-11-16）：新增 `back_forms`、`draw/back_art.py`（後室桌布：Level 0、11、37 的字構成的走廊、平面圖、天際線、引力扭曲街區、泳池、墨量字元灰階；出自 `projects/art/backroomart`；Sage json 在 `sage_check/back_forms_sage.json`）、`tools/sync_from_backroomart.py`；`tests/run_selftests.py` 加跑 `python -m combkit.back_forms`；`examples/ex166_back_art.py`。
- 1.176.0（2026-11-16）：新增 `draw/bunny.py`：球形兔子（荷蘭兔花色；11 顆橢球＋花紋函數＋地板倒影，會呼吸、抽鼻子、眨眼、轉頭、抬耳朵、蹲下彈跳）與房間 `Room`；`tests/run_selftests.py` 加跑 `python -m combkit.draw.bunny`；`examples/ex165_bunny.py`。短片在 `projects\art\bunny`。
- 1.175.0（2026-11-16）：fontart 第二批（7 張 4K，11–17）：`draw/font_art.py` 加 `vglyph`、`ftex_cjk`、`image_mob`、`glyph(gname=)`；`font_forms` 加 `BLOCKS`、`coverage`、`block_chars`、`vert_map`、`vert_name`、`run_advance`、`diff_rgba`、`glyph_outline_name`，`check()` 加驗字集、直排、比例寬、斷筆。
- 1.174.0（2026-11-16）：新增 `font_forms`、`draw/font_art.py`（源樣明體、源起明體、Fira Math 的輪廓與排版；出自 `projects/art/fontart` 的 10 張 4K 字型測試桌布；Sage json 在 `sage_check/font_forms_sage.json`）、`tools/sync_from_fontart.py`；`tests/run_selftests.py` 加跑 `python -m combkit.font_forms`；`examples/ex164_font_art.py`。
- 1.173.0（2026-11-16）：新增 `draw/manta.py`：會拍翅的魟魚（假 3D 網格＋拍翅波＋背面剔除與深度排序＋水霧，改寫自 Noniv/abyssal-garden，MIT）與水下背景 `Seawater`；`tests/run_selftests.py` 加跑 `python -m combkit.draw.manta`；`examples/ex163_manta.py`。短片在 `projects\art\manta`。
- 1.172.1（2026-11-16）：寫五個藝術計畫的導讀時發現的修正：`hcore.linking_crossings` 的正負號（多乘了一個 −1；改正後和 `linking_gauss` 同號，`check()` 改成帶號比；從 etudiant／hatcher_ch01 同步）；`draw/etu_art.py` 的 `EtuPlate.caption`：右下角公式太高時縮小並往上移（底部不低於 `SUB_BOTTOM = −3.88`、頂部不高於 `SUB_TOP = −3.26`；原本高的公式會碰到甚至超出畫面下緣）；`landau_forms`、`hatcher_forms`、`delay_forms` 等從各藝術計畫重新同步（新的核對與註解）。
- 1.172.0（2026-11-16）：etudiant 五個子計畫的藝術桌布（各 16 張 4K）：新增 `draw/etu_art.py`、`draw/plakat.py`（BD Plakatbau 標題）、`kac_forms`／`draw/kac_art`、`delay_forms`／`draw/delay_art`、`hatcher_forms`／`draw/hatcher_art`、`landau_forms`／`draw/landau_art`、`rps_forms`／`draw/rps_art`（Sage json 在 `sage_check/`）、`tools/sync_from_etudiant_art.py`、`examples/ex162_etudiant_art.py`；`dde_core.dde_rk4` 在歷史於 0 不連續時 [τ−h, τ] 也用左導數（從 milling_dde 同步，四階）。
- 1.171.1（2026-11-15）：修正 `dde_core.dde_rk4`（從 milling_dde 同步）：區間 [−h, 0] 的 Hermite 插值改用歷史的左極限與左導數（`left_history=True`，預設），歷史導數在 0 跳躍時回到四階（N′ = rN(t−τ) 的誤差從 r²h²/12 降到 < 1e-9）；舊行為保留為 `left_history=False`／`legacy_interpolation()`（只給 milling_dde 第 D 章的舊影片與導讀用）。
- 1.171.0（2026-11-15）：etudiant 第二批（研究生網頁合輯）：新增 `landau`（含 `data/landau_sage.json`）、`rps`（含 `sage_check/rps_sage.json`、`data/rps_*.npz`）、`hcore`（含 `sage_check/hcore_sage.json`），都已和 SageMath 對照；`draw/landau_draw.py`、`draw/rps_draw.py`、`draw/hcore_draw.py`；`tools/sync_from_etudiant.py`；`examples/ex159_landau_qhe.py`、`ex160_rps_delay.py`、`ex161_hatcher_covers.py`。
- 1.170.0（2026-11-14）：etudiant／kac_telegraph（Kac 1974 電報方程）：新增 `kac`（含 `data/kac_sage.json`，SageMath 對照）、`draw/kac_draw.py`、`tools/sync_from_kac_telegraph.py`；`examples/ex158_kac_telegraph.py`。
- 1.169.0（2026-11-13）：apostol_ma（Apostol《Mathematical Analysis》2e 書前＋第 1 章）：新增 `real_complex`（含 `data/real_complex_sage.json`，SageMath 對照）、`draw/real_complex_draw.py`、`tools/sync_from_apostol_ma.py`；`examples/ex157_real_complex.py`。
- 1.165.0（2026-11-12）：新增 `draw/bubble_droste.py`：兩張圖互相塞進對方的對話氣泡、無限嵌套的靜止圖與無縫循環 GIF（出自 `projects/art/bubbleloop`）；`tests/run_selftests.py` 加跑 `python -m combkit.draw.bubble_droste`；`examples/ex154_bubble_droste.py`。
- 1.164.0（2026-11-10）：`draw/swatch_pal.py` 第三批：從使用者給的 5 張圖取樣，加 `SABI_SEIJI`、`SEAL_SCROLL`、`PINK_HOT_SPRING`、`CORE_CHAMBER`、`VIOLET_LAKE`，共 17 個；自我測試字串改成 17；`examples/ex150_swatch_pal.py` 跟著改。
- 1.163.0（2026-11-10）：新增 `draw/punk_pal.py`：cyberpunk、steampunk、atompunk、dieselpunk、taopunk、bronzepunk 6 個演示用調色盤 `PUNK_*`（每個主色和底 ≥ 3:1）；`tests/run_selftests.py` 加跑 `python -m combkit.draw.punk_pal`；`tools/make_palettes.py` 加說明，`PALETTES.md` 等重出；`examples/ex153_punk_pal.py`。
- 1.162.0（2026-11-10）：新增 `draw/flag_pal.py`：日本、韓國、台灣、印度、泰國、蒙古 6 個國旗配色的演示用調色盤 `FLAG_*`（官方色＋調整＋輔助色，每個主色和底 ≥ 3:1）；`tests/run_selftests.py` 加跑 `python -m combkit.draw.flag_pal`；`tools/make_palettes.py` 加說明，`PALETTES.md` 等重出；`examples/ex152_flag_pal.py`。
- 1.161.0（2026-11-10）：新增 `draw/bang_dream_pal.py`：BanG Dream!（MyGO!!!!!、Ave Mujica）10 位角色便服與舞台服的 20 個調色盤 `BD_SAKIKO_CASUAL` … `BD_TAKI_STAGE`（色碼取自使用者的立繪取色 palette.md），和同樂團兩人便服混色 20 個 `BD_MIX_*`（mix.md）；`tests/run_selftests.py` 加跑 `python -m combkit.draw.bang_dream_pal`；`tools/make_palettes.py` 加說明，`PALETTES.md` 等重出；`examples/ex151_bang_dream_pal.py`。
- 1.160.0（2026-11-10）：`draw/swatch_pal.py` 加第二批 5 張配色卡（`ROUGE_MAXIMUM`、`FAM`、`THOUROTTE`、`CALM_AUTUMN`、`FAIRY_KEI`），共 12 個；`SW_CARDS` 加 `tones`（卡上和底色分不開、沒放進調色盤的顏色）；色票表改成 1920×1440；`PALETTES.md` 等重出。
- 1.159.0（2026-11-10）：新增 `draw/swatch_pal.py`：使用者給的 7 張配色卡做成的調色盤 `RUSTIC_EARTHLINE` … `ROUGE_GLAM`（色碼照卡上的用；`RUSTIC_INDULGENCE` 是亮底）；`tests/run_selftests.py` 加跑 `python -m combkit.draw.swatch_pal`；`tools/make_palettes.py` 加說明，`PALETTES.md`、`PALETTES.png`、`data/palettes.json` 重出；`examples/ex150_swatch_pal.py`。
- 1.158.0（2026-11-10）：新增 `draw/p2_pal.py`：Portal 2 八張風格不同的代表地圖的調色盤 `P2_VAULT` … `P2_COOP`（顏色取自 Valve 開發者 wiki 地圖截圖的像素統計；`P2_CLEAN` 是亮底）；`tests/run_selftests.py` 加跑 `python -m combkit.draw.p2_pal`；`tools/make_palettes.py` 加說明，`PALETTES.md`、`PALETTES.png`、`data/palettes.json` 重出；`examples/ex149_p2_pal.py`。
- 1.157.0（2026-11-10）：armstrong_bt 第 6 章 Triangulations：新增 `basic_tri`（含 `data/basic_tri_sage.json`，SageMath 對照）；`tools/sync_from_armstrong_bt.py` 加一組；`examples/ex148_basic_tri.py`。
- 1.155.0（2026-11-10）：新增 `draw/hk_pal.py`：空洞騎士（Hollow Knight）19 個區域的調色盤 `HK_ABYSS` … `HK_PALACE`（顏色取自 wiki 各區域地圖的像素統計，Godhome、White Palace 取自截圖）；`tests/run_selftests.py` 加跑 `python -m combkit.draw.hk_pal`；`tools/make_palettes.py` 加說明，`PALETTES.md`、`PALETTES.png`、`data/palettes.json` 重出；`examples/ex145_hk_pal.py`。
- 1.154.0（2026-11-10）：tong_kinetic 第 4 章 Linear Response（動畫 K401–K409，全書完成）：新增 `kin_resp`（回應函數、因果與極點、Kramers–Kronig、吸收、Kubo、FDT、Drude、Green–Kubo；含 `sage_check/kin_resp_sage.json`，SageMath 對照）與 `draw/kin_draw5.py`；`examples/ex146_kin_resp.py`。
- 1.145.0（2026-11-10）：armstrong_bt 第 3 章 Compactness and connectedness：新增 `basic_compact`（含 `data/basic_compact_sage.json`，SageMath 對照）；`tools/sync_from_armstrong_bt.py` 加一組；`examples/ex138_basic_compact.py`。
- 1.110.0（2026-11-08）：hedgeart（Chern–Simons 刺蝟的 12 張平面作品）：新增 `hedge_forms`（含 `data/hedge_forms_sage.json`，SageMath 對照）與 `draw/hedge_art.py`；`examples/ex106_hedge_art.py`。
- 1.109.0（2026-11-08）：shuffleart（洗牌的偏差的 12 張平面作品）：新增 `shuffle_forms`（含 `data/shuffle_forms_sage.json`，SageMath 對照）與 `draw/shuffle_art.py`；`examples/ex105_shuffle_art.py`。
- 1.108.0（2026-11-07）：neuroart（神經的節拍的 12 張平面作品）：新增 `neuro_forms`（含 `data/neuro_forms_sage.json`，SageMath 對照）與 `draw/neuro_art.py`；`examples/ex104_neuro_art.py`。
- 1.107.0（2026-11-07）：lobeart（切削穩定葉的 12 張平面作品）：新增 `lobe_forms`（含 `data/lobe_forms_sage.json`，SageMath 對照）與 `draw/lobe_art.py`；`examples/ex103_lobe_art.py`。
- 1.106.0（2026-11-07）：cycleart（極限環套娃的 12 張平面作品）：新增 `cycle_forms`（含 `data/cycle_forms_sage.json`，SageMath 對照）與 `draw/cycle_art.py`；`examples/ex102_cycle_art.py`。
- 1.105.0（2026-11-07）：geoart（測地線之花的 12 張平面作品）：新增 `geo_forms`（含 `data/geo_forms_sage.json`，SageMath 對照）與 `draw/geo_art.py`；`examples/ex101_geo_art.py`。
- 1.104.0（2026-11-06）：新增 `rt_vicsek`（跑-轉＋Vicsek 混合模型：週期盒子、鄰居對齊權重 $w$、翻滾機率 $(1-w)p_0$ 與翻滾時間；序參數、群集、均方位移；`check()` 用持續隨機行走 MSD 精確式與蒙地卡羅，Sage 沒有對應函數）；`tools/sync_from_walk017.py` 加這個檔；範例 `examples/ex100_rt_vicsek.py`；`tools/make_zip.py` 在 examples/ 也略過 `.npz`。
- 1.103.0（2026-11-06）：範例 `examples/ex99_rt_ecoli_gif.py`（大腸桿菌跑-轉的二維 GIF，walk017 `codes/gifs/rt_ecoli_gif.py` 的副本）。
- 1.102.0（2026-11-06）：範例 `examples/ex98_rt_chemotaxis_gif.py`（一維跑-轉趨化模型 GIF，walk017 `codes/gifs/rt_chemotaxis_gif.py` 的副本）；`tools/make_zip.py` 在 examples/ 也略過 `.gif`。
- 1.101.0（2026-11-06）：permart（排列多面體的 12 張平面作品）：新增 `perm_forms`（含 `data/perm_forms_sage.json`，SageMath 對照）與 `draw/perm_art.py`；`examples/ex97_perm_art.py`。
- 1.100.0（2026-11-06）：walk017 延伸篇「跑-轉粒子的場論與熵產生」（Garcia-Millan & Pruessner, arXiv:2012.02900；動畫 R01–R08）：新增 `rnt`（一維跑-轉粒子＋熱擴散＋諧振位能：短時傳播子 (24)、動差 (26)(27)(C)(D)、兩時相關 (F.3)（照印與更正）、穩態 Hermite 級數 (G.3)(G.7)（mpmath 高階）與 $D=0$ 的 (G.4)、熵產生 (36)–(38) 與 Schnakenberg 分解、穩態 FP 數值解、Euler–Maruyama＋Poisson 轉向模擬；`check()` 每個數字兩種以上算法，有 walk017 的 `sage_check/rnt_sage.json` 時再和 SageMath 對照）與 `draw/rnt_draw.py`（碗與紅藍粒子、時空軌跡帶、Hermite 梯子、直方圖對曲線、密度＋局部熵產生、原文筆誤框）；`tools/sync_from_walk017.py` 加這兩個檔；範例 `ex96_rnt_bowl.py`
- 1.99.0（2026-11-06）：chaosart（混沌與碎形的 12 張平面作品）：新增 `chaos_forms`（含 `data/chaos_forms_sage.json`，SageMath 對照）與 `draw/chaos_art.py`；`examples/ex95_chaos_art.py`。
- 1.98.3（2026-11-06）：walk017 講義勘誤：`walk_crit.gauss_moment` 加參數 `h`（有源高斯的原始動差：平均 $\hat T^{-1}h=(\frac23,\frac13)$，$\langle x_1x_2\rangle_h=\frac59$、$\langle x_1^2\rangle_h=\frac{10}9$、$\frac{112}{81}$、$\frac{268}{81}$；預設 $h=0$ 不變），`check()` 多用二重數值積分與 SageMath 符號積分（walk017 的 `sage_check/walk_crit_sage.json`，combkit 裡找不到時略過）核對；`walk_eps._persist_var` 的 $Q$ 改成和第 5 章相同的「同方向機率」（相關 $r=2Q-1$），全書回顧第 5 列改成 $Q=\frac34$（原寫 $Q=\frac12$，那是普通漫步、變異數 1000）
- 1.98.2（2026-11-06）：lynch_ds 的 L0402、L1206 出 `_v2`：`ds_delay.card_values("lk")["ro"]` 改成照 (12.13)（N 前有 ½）線性化的弛豫週期 $2\pi/\sqrt{P/T-((1+P)/2T)^2}=89.08$（原本 $2\pi/\sqrt{2P/T}=62.8$ 是沒有 ½ 的寫法），新增 `peak`（有回授時功率譜最高峰的週期 56.2）；`check()` 改用 κ = 0 的 solve_ivp 峰距當第二法
- 1.98.1（2026-11-06）：lynch_ds 寫詳解導讀時發現 `ds_poincare.section_area` 呼叫 numpy 1.23.5 沒有的 `np.trapezoid`（AttributeError；沒有場景與自我測試用到），改成沒有時退回 `np.trapz`（和 `ds_limit` 一樣）；E = 1/6 的截面面積 1.19999 ≈ 6/5
- 1.98.0（2026-11-05）：lynch_ds 第 21 章 Binary Oscillator Computing（基礎模組，動畫 L2101–L2106 製作中）：新增 `ds_oscill`（Hodgkin–Huxley 與 Program 21a、閾值與 f–I、FitzHugh–Nagumo 的 Hopf 閾值 $C_T=0.5421$、習題 21.2、振子閾值邏輯 (21.7)–(21.11) 的 $T$ 窗、Program 21b（照印的括號讓 O1 永遠不振）、全加器、7 輸入計數器、2×2 乘法器、SR 正反器與雜訊、權重衰退、Josephson 結的鞍結、回捕電流與 $\beta^*$、I–V 遲滯、憶阻器；`check21` 讀 `sage_check/ds_oscill_sage.json`）、`draw/ds_draw.py` 第 21 章的 `SpikeStrips`、`OscCircuit`、`IN_COLOR`、`OUT_COLOR`、`IDLE_COLOR`、範例 `ex94_lynch_oscill.py`
- 1.97.1（2026-11-05）：lynch_ds 第 20 章動畫 L2001–L2006 完成；`ds_neural` 的 `card20("bist")["low5"]` 改成 $b_1=-5$ 下支的穩態不動點（`_low5`：σ $-8.81$、tanh $-9.85$；原來的 σ $-8.77$ 是第 2 步的迭代值）。
- 1.97.0（2026-11-05）：sjt_perm 第二輯（排列多面體、Heap、Fisher–Yates、Hamilton）：新增 `perm_hedron`、`heap_perm`、`fy_shuffle`、`hamilton`、`draw/perm2_draw.py`、`data/*_sage.json`（SageMath 對照）、`examples/ex85_perm_family.py`；`tools/sync_from_sjt_perm.py` 改為同步全部七個模組。
- 1.96.0（2026-11-05）：lynch_ds 第 20 章 Neural Networks（基礎模組，動畫 L2001–L2006 製作中）：新增 `ds_neural`（激活函數與習題 20.1、感知器與 XOR、Program 20a、學習律是動態系統（$I-\eta R$）、反向傳播 vs 差分、例 2、XOR 的 2-2-1、連續 Hopfield 的 Lyapunov 函數與例 3、4、習題 20.5、離散 Hopfield 的能量、32 個狀態的 8 個不動點、120 種更新順序、同步 2 週期、81 個神經元的回憶、(20.9) 的混沌與習題 20.10 的 OGY、(20.10) 的遲滯（折點、Neimark–Sacker 失穩點、Program 20d 用 σ）、習題 20.8、20.9；書上 5 條更正全部 assert；**第一個和 SageMath 對照的 lynch_ds 模組**：`combkit/sage_check/ds_neural_sage.json`；`card20`、`check20`）；`draw/ds_draw.py` 加 `NeuronUnit`、`NetDiagram`、`RecurrentNet`、`PatternGrid`、`NEURON_COLOR`、`POS_COLOR`、`NEG_COLOR`、`TARGET_COLOR`、`ON_COLOR`、`OFF_COLOR`；`examples/ex93_lynch_neural.py`；`tools/sync_from_lynch_ds.py` 也複製 `codes/sage_check/*_sage.json`。
- 1.95.0（2026-11-04）：lynch_ds 第 19 章 Chaos Control and Synchronization（基礎模組，動畫 L1901–L1906 製作中）：新增 `ds_control`（$\mu=4$ 的週期點、週期比例脈衝與 $C^p$ 的閉式與極點、Hénon 的 OGY 極點配置與三角形、控制區域與等待時間、習題 19.3–19.9、Pecora–Carroll 完全同步的誤差上界與三種驅動訊號的條件 Lyapunov 指數、廣義同步的 $g$ 掃描、盆地與 Lyapunov 條件；書上 6 條更正全部 assert；`card19`、`check19`）；`draw/ds_draw.py` 加 `ray_line`、`LogBox`、`FlowBlocks`、`kick_arrows`、`CONTROL_COLOR`、`KICK_COLOR`、`DRIVE_COLOR`、`RESPONSE_COLOR`、`AUX_COLOR`；`examples/ex92_lynch_control.py`。
- 1.94.0（2026-11-04）：lynch_ds 第 18 章 Image Processing with Python（基礎模組，動畫 L1801–L1805 製作中）：新增 `ds_image`（多重碎形格子＝Kronecker 積、白色／綠色像素、二值化與 4／8 連通、定義 3 與自己的 radix-2 FFT、例 4 的頻率格子、例 5 的 Lyapunov 與正確頻率軸、習題 18.5–18.8、影像的理想／高斯低通與 Gibbs、Roberts／Sobel；書上 6 條更正全部 assert；`card18`、`check18`）；`draw/ds_draw.py` 加 `ImageFrame`、`NumGrid`、`spec_curve`、`Butterfly`、`image_rgba`、`mask_rgba`、`SIGNAL_COLOR`、`SPEC_COLOR`、`MASK_COLOR`、`EDGE_COLOR`；`examples/ex91_lynch_image.py`。順手修正 README 裡幾行被吃掉的反斜線（`\t`、`\a`）。
- 1.93.0（2026-11-04）：jamcode（環形道路塞車的 12 張平面作品）：新增 `ring_barcode`（時空車速陣列、世界線、相平面軌跡、密度掃描、塞車團合併、12 個早晨；`numbers()` 與 `check()`）與 `draw/ring_art.py`（`RingPlate`、分階色帶、極座標圖、六個調色盤）；`examples/ex90_ring_barcode.py`。
- 1.92.0（2026-11-04）：lynch_ds 第 17 章 Fractals and Multifractals（基礎模組，動畫 L1701–L1707 製作中）：`ds_maps` 加第 17 章（Cantor 集與三進位、Koch 曲線／方形／雪花／Lévy、混沌遊戲與 IFS、Pascal、相似維數與 Moran 方程、盒計數、例 17.3 的 Hénon、SFR 吸引子的 Kaplan–Yorke 維數、$\tau(q)$、$D_q$、$f(\alpha)$、Legendre、Chhabra 法；書上 6 條更正全部 assert；`card17`、`check17`）；`draw/ds_draw.py` 加 `fill_poly`、`poly_fill`、`squares`、`box_grid`、`interval_bars`、`interval_lines`、`measure_rgba`、`FRACTAL_COLOR`、`WEIGHT_COLOR`、`CELL_COLOR`；`examples/ex89_lynch_fractals.py`。
- 1.91.0（2026-11-04）：tu_dg 第 5 章（Vector Bundles and Characteristic Classes）：`dg_core` 加換框架、Bianchi、Ricci／純量曲率、緯線和樂、不變多項式與 Newton、Chern–Weil、transgression、Pfaffian 與完美配對、Pontrjagin／Euler／Chern 類、Whitney、曲面曲率積分、示性數、簽名公式、Riemann–Roch（`check_ch5()` 122 項）；`draw/artkit.py` 加 13 個第 5 章元件；`tools/sync_from_tu_dg.py` 把函式裡延遲 import 的 `utils.dg_core` 改成 `combkit.dg_core`（`tdraw` 原本也有 3 處）；`examples/ex88_dg_pfaffian_chords.py`。
- 1.90.0（2026-11-04）：tu_dg 第 4 章（Tools from Algebra and Topology）：`dg_core` 加張量積、外代數、配對、子叢／商叢／拉回／直和、向量值與 Lie 代數值形式、張量判準（`check_ch4()` 117 項）；新增 `draw/artkit.py`（背景、標題卡、光暈、面板與 13 個第 4 章元件），`tools/sync_from_tu_dg.py` 一併同步它；`examples/ex87_dg_wedge_pairing.py`。
- 1.89.0（2026-11-04）：lynch_ds 第 16 章 Electromagnetic Waves and Optical Resonators（基礎模組，動畫 L1601–L1606 製作中）：新增 `ds_apps`（Maxwell 的 sympy 核對、SFR 映射、穩態與 S 形曲線、一對倍率（乘積 $B^2$）、表 16.1、第一／第二迭代法、吸引子與 Lyapunov；書上 8 條更正全部 assert；第 20、21 章往下加）；`draw/ds_draw.py` 加 `PhasorWave`、`FiberRing`、`branch_curves`、`UP_COLOR`、`DOWN_COLOR`；`examples/ex86_lynch_optical.py`。
- 1.88.0（2026-11-03）：hopf_alg（Hopf 代數）：新增 `hopf`、`draw/hopf_draw.py`、`examples/ex85_hopf_sweedler.py`、`tools/sync_from_hopf_alg.py`。
- 1.87.0（2026-11-03）：smash_prod（粉碎積）：新增 `smash`、`draw/smash_draw.py`、`examples/ex84_smash_square.py`、`tools/sync_from_smash_prod.py`。
- 1.86.0（2026-11-03）：hatcher_at GIF 學習頁英文版：`gifsite.page`／`home` 加 `lang`、卡片欄位 `derive`（推導步驟）、`home` 的連結列。
- 1.85.0（2026-11-03）：sjt_perm（Steinhaus–Johnson–Trotter 演算法）：新增 `sjt`、`draw/sjt_draw.py`、`examples/ex83_plain_changes.py`、`tools/sync_from_sjt_perm.py`。
- 1.84.0（2026-11-03）：topofont 收縮動畫 GIF：新增 `draw/topo_gif.py`（numpy＋PIL）、`examples/ex82_topo_gif.py`。
- 1.83.0（2026-11-03）：tu_dg 第 3 章（Geodesics）：`dg_core` 加測地線、平行移動、指數映射、半平面、測地曲率、Gauss–Bonnet；`draw/tdraw.py` 加 `DGScene`、`HalfPlane`、球面小工具、`AngleDial`、`MatGrid`、`CommSquare`；`examples/ex81_dg_hyperbolic_triangle.py`。
- 1.82.0（2026-11-03）：多層隨機海報（nyamutsu）：新增 `poster_layout`；`chroma` 加 `Canvas`、每層透明度、`multiply`／`screen`；`draw/poster_kit.py` 加 `item`、`mask_plate`、`aspect`；`examples/ex80_poster_stack.py`。
- 1.81.0（2026-11-03）：hatcher_at 第 1 章 GIF 學習頁：`gifsite.page` 加 `links`、新增 `gifsite.home`（總目錄）、`GifScene.visible_when`。
- 1.80.0（2026-11-03）：色差（nyamutsu 海報的 chromatic aberration）：新增 `chroma`（文字、圓圈、全體可分別調整的做法見 `manim\projects\art\nyamutsu\codes\aberration.py`）。
- 1.79.0（2026-11-03）：現代主義海報（nyamutsu）：新增 `draw/poster_kit.py`、`examples/ex79_poster.py`。
- 1.78.0（2026-11-03）：hatcher_at 第 0 章 GIF 學習頁的底座 `draw/gif_base.py`、網頁產生器 `gifsite` 與範例 `ex78_gif_site.py`。
- 1.77.0（2026-11-03）：topofont（拓撲字體，52 個字母與連續的形變收縮）：新增 `topo_letters`、`draw/topo_font.py`、`examples/ex77_topo_font.py`。
- 1.76.0（2026-11-03）：lynch_ds 第 15 章 Complex Iterative Maps（基礎模組，動畫 L1501–L1506 製作中）：`ds_maps` 加第 15 章（$z^2+c$ 的不動點與倍率、週期 1／2／3 區、逃逸時間格點、反向迭代、牛頓法；書上 14 條更正全部 assert；`card15`、`check15`）；`draw/ds_draw.py` 加 `FracImage`、`frac_flip`、`frac_png`、`frac_rgba`、`track_dot`、`OrbitPath`、`poly_lines`、`box_rect`；`examples/ex76_lynch_complex_maps.py`。
- 1.75.0（2026-11-03）：ringnum onlycircle（純同心圓，圓的數目是位數、圓框粗細是數字）：`ring_numerals` 加 `circle_width`、`circle_digit`；`draw/numeral_art.py` 加 `CirclePlate`、`circle_glyph`；`examples/ex75_only_circle.py`。
- 1.73.0（2026-11-02）：lynch_ds 第 14 章 Nonlinear Discrete Dynamical Systems（基礎模組，動畫 L1401–L1407 製作中）：`ds_maps` 加第 14 章（帳篷、logistic、Feigenbaum、Lyapunov、高斯、Hénon、應用；書上 13 條更正全部 assert）；`ds_draw` 加 `FoldBar`、`NumTable`、`kink_curve`、`hist_bars`、`span_bands`、`FOLD_COLORS`；`examples/ex73_lynch_nonlinear_maps.py`。
- 1.72.0（2026-11-02）：ringnum v2（單色、無刻度、圓頭弧線）：`draw/numeral_art.py` 加 `ArcPlate`、`arc_glyph`、`arc_stroke`；`examples/ex72_ring_arcs.py`。
- 1.71.0（2026-11-02）：ringnum（同心環數字，π、Fibonacci、Catalan 三張 4K 桌布）：新增 `ring_numerals`、`draw/numeral_art.py`、`examples/ex71_ring_numerals.py`。
- 1.70.0（2026-11-02）：catart（卡塔蘭色塊，12 張 4K 平面作品）：新增 `catalan_forms`、`draw/catalan_art.py`、`examples/ex70_catalan_art.py`。
- 1.69.0（2026-11-02）：lynch_ds 第 13 章 Linear Discrete Dynamical Systems（基礎模組，動畫 L1301–L1306 製作中）：新增 `ds_maps`（遞迴、Leslie 模型、收穫；書上 12 處更正全部 assert；第 14、15、17 章往下加）；`draw/ds_draw.py` 多 `TickStrip`、`StemPlot`、`Stems`、`AgeBars`、`LifeCycle`、`PowerPair`、`root_marks`、`disk_shade`；範例 `ex69_lynch_maps.py`。
- 1.68.0（2026-11-02）：lynch_ds 第 12 章 Delay Differential Equations（基礎模組，動畫 L1201–L1207 製作中）：新增 `ds_delay`（多時滯 DDE 的 numba 積分器、Chebyshev 方法線與特徵根、兩種 Lyapunov 指數、全章模型；書上 10 處更正全部 assert；約 30 秒）；`draw/ds_draw.py` 加 `HistoryPlot`、`step_bands`、`DelayWindow`、`DelayBelt`、`RingCavity`（第 2–11 章的元件不變）；`examples/ex68_lynch_delay.py`；`tools/sync_from_lynch_ds.py`、`tests/run_selftests.py` 多處理它。
- 1.67.0（2026-11-02）：tu_manifolds 附錄 A–E（動畫 T3001–T3404）：加入 `tu_appx`（點集拓撲、反函數與隱函數、單位分解、商空間、四元數與 $Sp(n)$）；`draw/tdraw.py` 多 `RealLine`、`FiniteSpace`、`line3d`、`arrow3d`、`Frame3D`、`Brick3D`、`shell`，修正 `RealLine` 的 `-0` 刻度；範例 `ex67_tu_quaternion_rotation.py`。
- 1.66.0（2026-11-02）：lynch_ds 第 11 章 The Second Part of Hilbert's Sixteenth Problem（基礎模組，動畫 L1101–L1107 製作中）：新增 `ds_hilbert`（Poincaré 緊化、無窮遠的平衡點、例 11.2、三環二次系統、定理 11.3–11.5、表 11.1、式 (11.10)）；`draw/ds_draw.py` 加 `PoincareDisk`、`BoundBar`、`HatTable`；`examples/ex66_lynch_hilbert.py`。
- 1.65.0（2026-11-01）：lynch_ds 第 10 章 Local and Global Bifurcations（基礎模組，動畫 L1001–L1007 製作中）：新增 `ds_lcbif`（焦點量、自己的 Gröbner 基、Melnikov、同宿、受迫 Duffing 的 Melnikov 與第 9 章首次相切的比例縮小）；`draw/ds_draw.py` 加 `FrameCurve`、`CycleRings`、`BudgetRing`、`BudgetBar`、`PolyRow`、`LedgerRows`，`MovingGraph` 加 `show_arrows`；`examples/ex65_lynch_lcbif.py`。
- 1.64.0（2026-11-01）：lynch_ds 第 2 章 Differential Equations（基礎模組，動畫 L0201–L0208 製作中）：新增 `ds_ode`；`draw/ds_draw.py` 加 `SlopeField`、`ArrowWalker`、`LakeTank`、`ReactionBox`、`CircuitRLC`、`Scope`、`ElementTable`、`PotentialValley`、`LipschitzCone`、`exp_wedge`、`live_runs`、`PhaseLine.bead`；範例 `ex64_lynch_ode.py`。
- 1.63.0（2026-11-01）：tu_manifolds 第 7 章（動畫 T2401–T2903）：加入 `tu_ch7`（de Rham 上同調、正合列、Mayer–Vietoris、同倫、曲面的計算、算子 $K$）；`draw/tdraw.py` 多 `SpaceBox`、`ComplexBoxes`、`CDGrid`、`SnakeLES`、`TexTable`、`arc`、`circle_graph`、`CircleCover`、`torus_point`、`tube_circle`、`long_circle`、`TorusCut`、`GenusOutline`、`PolygonWord`；範例 `ex63_tu_bump_form.py`。
- 1.62.0（2026-11-01）：lynch_ds 第 9 章 Poincaré Maps and Nonautonomous Systems in the Plane（基礎模組，動畫 L0901–L0907 製作中）：新增 `ds_poincare`；`draw/ds_draw.py` 加 `to_screen`、`PointCloud2D`、`SectionLine`、`CobwebPlot`、`CircleMapDial`、`TorusWire`、`FrameFlip`、`SectionPlot`、`potential_contour`、`SteelBeam`、`StrobeLamp`、`MultiplierDisk`、`CoinStrip`、`Horseshoe`；`Space3D` 加 `axes=False`；範例 `ex62_lynch_poincare.py`。
- 1.56.0（2026-10-30）：lynch_ds 第 6 章 Hamiltonian Systems, Lyapunov Functions（動畫 L0601–L0606）：新增 `ds_hamilton`；`draw/ds_draw.py` 加 `Pendulum`、`SurfacePlot`（這台渲染器不能用 3D 相機，曲面用 `View3D` 投影的四邊形）、`surface_ball`、`level_set`、`region`、`basin_stripes`、`epsilon_delta`、`AreaPatch`、`Readout`；範例 `ex56_lynch_hamilton.py`；`tools/sync_from_lynch_ds.py` 自動帶入。
- 1.0.0（2026-10-06）：由 catalan930 的 `codes/utils/`（2026-10-05 版）與 `notes/make_catalan_figs.py` 產生。
- 1.1.0（2026-10-10）：加入 Fulton 第 2–4 章（`tableaux` 第 7 節、`draw/fulton_draw.py`、`examples/ex04_rsk.py`），附上環境說明。
- 1.5.0（2026-10-14）：加入 `raney`（Raney 1960 論文導讀用的數學）與 `examples/ex08_raney_cycle.py`；環境說明的副本更新到 2026-10-13 版；
  `tools/make_api.py` 改成自動找出所有模組（之前漏列 `rep_data`、`fulton_draw`、`rep_draw`）。
- 1.17.0（2026-10-18）：加入 walk017 第 7 章（Path integrals and self-avoidance，動畫 W701–W706）的 `walk_saw`（路徑和的切段、二維自迴避漫步的精確列舉、1−f 展開與弧線圖、Dyson 方程、冪次數算、平均場、Flory）與 `examples/ex20_saw_flory.py`；`tools/sync_from_walk017.py` 多同步 `walk_saw.py`，`tests/run_selftests.py` 多檢查它的成功訊息（沒有新的畫圖模組）。
- 1.18.0（2026-10-18）：加入 walk017 第 8 章（Properties of the random walk: introduction to scaling，動畫 W801–W804）的 `walk_scale`（長尾巴步伐與非高斯、生成函數的標度塌縮、最陡下降與 Fisher 指數、γ = (2−η)ν 與比值法、重新標度與上臨界維度、Flory）與 `examples/ex21_scaling_collapse.py`；`tools/sync_from_walk017.py` 多同步 `walk_scale.py`（第一個用相對 import 引用其他 walk 模組的同步檔），`tests/run_selftests.py` 多檢查它的成功訊息（沒有新的畫圖模組）。
- 1.19.0（2026-10-18）：加入 walk017 第 9 章（Scaling of walks and critical phenomena，動畫 W901–W906）的 `walk_crit`（平均場與 Onsager、小 Ising 的精確列舉與 Metropolis 翻轉時間、臨界指數與標度律、Widom 形式、Landau 與 (9.34)、係數漸近與 ⟨R²⟩ ∝ N^(2ν)、輔助場、高斯積分與 Wick、Trotter、n → 0 的梯子）與 `examples/ex22_ising_scaling.py`；`tools/sync_from_walk017.py` 多同步 `walk_crit.py`（用相對 import 引用 `walk_saw`、`walk_scale`），`tests/run_selftests.py` 多檢查它的成功訊息（沒有新的畫圖模組）。
- 1.20.0（2026-10-19）：加入 walk017 第 10 章（Walks and the O(n) model: mean field theory and spin waves，動畫 W1001–W1005）的 `walk_cond`（環面上的自迴避漫步精確列舉、平均場積分與 n → 0、註 3 的對照、自旋波矩陣的特徵值與逆矩陣、牆邊的 tanh、相關洞的 Coulomb 形與 Ewald 常數、erfc 形的步數、Redner–Reynolds 的 ρ 與指數）與 `examples/ex23_torus_saw.py`；`tools/sync_from_walk017.py` 多同步 `walk_cond.py`（用相對 import 引用 `walk_saw`、`walk_crit`、`walk_rec`、`walk_gf`），`tests/run_selftests.py` 多檢查它的成功訊息（沒有新的畫圖模組）。
- 1.21.0（2026-10-19）：加入 walk017 第 11 章（Scaling, fractals, and renormalization，動畫 W1101–W1106）的 `walk_rg`（Koch 曲線與 Cantor 集的維度、Landau／Gaussian 的標度塌縮、一維 Gaussian 鏈與 Ising 鏈的抽格、動量殼與連續重整化的流、線性化與臨界指數）與 `examples/ex24_decimation_flow.py`；`tools/sync_from_walk017.py` 多同步 `walk_rg.py`（用相對 import 引用 `walk_saw`、`walk_crit`），`tests/run_selftests.py` 多檢查它的成功訊息（沒有新的畫圖模組）。
- 1.40.0（2026-10-27）：加入 hatcher_at 第 3 章正文（上同調，動畫 A301–A314）的 `at_cohomology`；`draw/at_draw.py` 加第 3 章元件；`hatcher_demos` 多 `ch3`（50 個演示、122 項核對；共 190 個）；範例 `ex42_hatcher_cup.py`；`tests/run_selftests.py` 多檢查 `at_cohomology`。
- 1.41.0（2026-10-28）：`raney` 加第 10 節「實數序列的 Raney 引理」（T. Neylon 的筆記）：`sigma`、`sigma_fast`、`visible_points`（從右邊照得到的點）、`suffix_minima`、`sigma_bounds`（⌈S/h⌉ ≤ ν ≤ S）、`contract_once`／`contract_all`／`good_blocks`（收縮）、`stirling1`、`records_sigma_counts`（E = H_m）、`symmetric_mean_sigma`（2m·C(2m,m)/4^m）、`mc_mean_sigma`；`combkit.raney` 的自我測試多一行。對應 catalan930 的 Raney 導讀附錄 A。
- 1.42.0（2026-10-28）：加入 hatcher_at 第 4 章（正文＋附加主題 4.A–4.L，動畫 A401–A431）的 `at_homotopy`、`at_stable`；`draw/at_draw.py` 加第 4 章元件；`hatcher_demos` 多 `ch4`（117 個演示、254 項核對；共 307 個）；範例 `ex43_hatcher_hopf.py`；`tests/run_selftests.py` 多檢查 `at_homotopy`、`at_stable`。
- 1.43.0（2026-10-28）：加入 hatcher_at 第 3 章附加主題 3.A–3.H（動畫 A315–A328）的 `at_cohomology_x`；`draw/at_draw.py` 加對應元件；`hatcher_demos` 的 `ch3` 多 46 個（第 3 章 96 個；共 353 個）；範例 `ex44_hatcher_tor_padic.py`；`tests/run_selftests.py` 多檢查 `at_cohomology_x`。
- 1.44.0（2026-10-28）：加入 hatcher_at 附錄（動畫 A901–A907）的 `at_appendix`；`draw/at_draw.py` 加附錄元件；`hatcher_demos` 多 `app.py`（20 個演示；共 373 個），`hatcher_demos_selftest` 改成也跑附錄（`core.modname`）；範例 `ex45_hatcher_appendix.py`；`tests/run_selftests.py` 多檢查 `at_appendix`。
- 1.47.0（2026-10-29）：加入 harterart 續篇《萬花筒之舞》（61 個花紋 GIF 在畫面上跳舞）的合成器 `sprite_dance` 與範例 `ex47_sprite_dance.py`。
- 1.48.0（2026-10-29）：加入 sugiyama_ring（Sugiyama 2008 環形道路塞車的動畫 S01–S10）的 `ring_ovm`（含車長與反應延遲 $\tau_r$ 的 OVM、延遲方程 RK4＋Hermite 插值、線性根沿 $\tau_r$ 的自適應延續、`wave_diagnostics`、`screen_numbers`）與 `draw/ring_draw.py`（RingRoad、CarSet、SimClock、SpaceTime）；範例 `ex48_sugiyama_ring.py`；`tools/sync_from_sugiyama_ring.py`；`tests/run_selftests.py` 多檢查 `ring_ovm`。
- 1.49.0（2026-10-30）：加入 lynch_ds（Lynch《Dynamical Systems with Applications using Python》第 3 章 Planar Systems，動畫 L0301–L0308）的 `ds_core`（全書共用的數值核心）、`ds_planar`（例 3.1–3.13、彈簧、跡–行列式、標準型、SIR、兔子）與 `draw/ds_draw.py`（PhasePlane、TraceDetMap、TimeSeries）；範例 `ex49_lynch_planar.py`；`tools/sync_from_lynch_ds.py`；`tests/run_selftests.py` 多檢查 `ds_core`、`ds_planar`。
- 1.50.0（2026-10-30）：加入 milling_dde（使用者的「銑削顫振與時滯微分方程」講義 zip → 動畫 D01–D08、M01–M08）的 `dde_core`、`milling_core` 與 `draw/mdraw.py`（Plot 的範圍可以不含 0、ComplexPlane、Cutter、workpiece）；範例 `ex50_milling_multipliers.py`；`tools/sync_from_milling_dde.py`；`tests/run_selftests.py` 多檢查兩個新模組。
- 1.51.1（2026-10-30）：`ds_species.lv_perturbed(eps).tex` 改成真的帶 $-\varepsilon x$ 項（原本回傳未擾動的式子）。
- 1.51.0（2026-10-30）：lynch_ds 第 4 章 Interacting Species（動畫 L0401–L0405）：新增 `ds_species`（競爭物種、Lotka–Volterra、Holling–Tanner、宿主–寄生–掠食者）；`draw/ds_draw.py` 加 `movable_line`、`tracked_dot`、`contour`、`PopulationPlot`，修 `TimeSeries` 的壓邊界（改斷開）與 `PhasePlane(numbers=True)` 的軸名／小數刻度，收進第 3 章場景的輔助函式；範例 `ex51_lynch_species.py`；`tools/sync_from_lynch_ds.py` 說明更新；`tests/run_selftests.py` 多檢查 `ds_species`。
- 1.58.0（2026-10-31）：tu_manifolds 第 5 章（動畫 T1701–T2006）：加入 `tu_ch5`（符號微分形式、繞數與線積分、流與 pushback、單擺、全域公式、徑向同倫算子）；範例 `ex58_tu_winding.py`。
- 1.59.0（2026-10-31）：lynch_ds 第 7 章 Bifurcation Theory（基礎模組，動畫 L0701–L0706 製作中）：新增 `ds_bifur`；`draw/ds_draw.py` 加 `BifurcationDiagram`、`ParamSlider`、`MovingGraph`、`LiveMarks`、`LiveField`、`FlowStreaks`、`live_curve`、`EigenPlane`、`GridWarp`、`CircleFlow`、`HysteresisPath`、`BentRuler`、`FishIcon`；範例 `ex59_lynch_bifur.py`；`tools/sync_from_lynch_ds.py` 自動帶入。
- 1.57.0（2026-10-30）：tu_manifolds 第 4 章（動畫 T1501–T1604）：加入 `tu_ch4`（矩陣指數、$O(n)$ 的微分、環面的摺線、det 與跡、$\mathfrak{gl}(n)$ 的括號、群交換子、$\mathfrak{sl}(2)$、Ad、$SU(2)\to SO(3)$）；範例 `ex57_tu_exp_spiral.py`。
- 1.55.0（2026-10-30）：tu_manifolds 第 3 章（動畫 T0801–T1403）：加入 `tu_ch3`；`draw/tdraw.py` 多 `field_arrows`、`curve2d`、`plane_patch`；範例 `ex55_tu_bracket_flow.py`；`tools/sync_from_tu_manifolds.py`、`tests/run_selftests.py` 跟著更新。
- 1.54.0（2026-10-30）：lynch_ds 第 5 章 Limit Cycles（動畫 L0501–L0506）：新增 `ds_limit`（van der Pol、FitzHugh–Nagumo、回返映射、Liénard 的 6 個環、Dulac、指標、攝動、多尺度）；`draw/ds_draw.py` 加 `PhaseLine`、`flux_box`、`flux_curve`、`ring_region`、`annulus`、`Compass`、`ErrorPlot`、`envelope`、`grow_curve`、`minmax_thin`，`TimeSeries` 加 `numbers`、`minmax`；範例 `ex54_lynch_limit.py`；`tools/sync_from_lynch_ds.py` 說明更新；`tests/run_selftests.py` 多檢查 `ds_limit`。
- 1.53.0（2026-10-30）：加入 tu_manifolds（Tu《An Introduction to Manifolds》2e 第 1、2 章 → 動畫 T0101–T0702）的 `tu_core` 與 `draw/tdraw.py`；範例 `ex53_tu_wedge_charts.py`；`tools/sync_from_tu_manifolds.py`；`tests/run_selftests.py` 多檢查 `tu_core`。
- 1.52.0（2026-10-30）：加入 freed_cs（Freed《Classical Chern–Simons Theory, Part 1》→ 動畫 C01–C13）的 `cs_core` 與 `draw/cdraw.py`（PhaseDial、SurfaceSketch）；範例 `ex52_freed_cs_action.py`；`tools/sync_from_freed_cs.py`；`tests/run_selftests.py` 多檢查 `cs_core`。
- 1.46.0（2026-10-28）：加入 harterart（用 harter_sym 演示庫 61 個函式做的藝術影片《對稱的萬花筒》）的 `draw/harter_art.py` 與範例 `ex46_harter_art.py`。
- 1.45.0（2026-10-28）：同步 catalan930 的 Raney 導讀動畫 N13–N16（從卡塔蘭到 Chu 的對照、走路的部分和）；`draw/fulton_draw.py` 的 `assert_in_frame` 失敗時會印出物件的外框座標。
- 1.39.0（2026-10-27）：加入 hatcher_at 第 2 章（同調、2.A–2.C，動畫 A201–A217）的 `at_homology`；`draw/at_draw.py` 加第 2 章元件；`hatcher_demos` 多 `ch2`（59 個演示、138 項核對；共 140 個）；範例 `ex41_hatcher_homology.py`；`tests/run_selftests.py` 多檢查 `at_homology`。
- 1.38.0（2026-10-27）：加入 hatcher_at 第 1 章（基本群、覆疊空間、1.A 圖與自由群、1.B $K(G,1)$，動畫 A101–A117）的 `at_pi1`；`draw/at_draw.py` 加第 1 章元件；`hatcher_demos` 多 `ch1`（44 個演示、127 項核對；共 81 個）；範例 `ex40_hatcher_covers.py`；`tests/run_selftests.py` 多檢查 `at_pi1`。
- 1.37.0（2026-10-27）：加入 hatcher_at 第 0 章（Hatcher《Algebraic Topology》，動畫 A001–A008）的 `at_cells`（胞腔計數與 $\chi$、空間的運算、多邊形邊字、生成樹、形變收縮的纖維、徑向投影、黏貼次數；`check()` 兩種算法核對）、`draw/at_draw.py`（投影線框、黏合多邊形、圖、粗細字母、項鍊、$\chi$ 計數器）、`hatcher_demos`（第 0 章 37 個演示、170 項核對；自我檢查 `hatcher_demos_selftest`）、`tools/sync_from_hatcher_at.py`、範例 `ex39_hatcher_cells.py`；`tests/run_selftests.py` 多檢查 `at_cells` 與 `hatcher_demos_selftest` 的成功訊息。
- 1.36.0（2026-10-27）：加入 `harter_demos`——Harter PSDS 全書（第 1–8 章）的演示庫，236 個演示函式、1276 項核對，書上每一小節至少一個（harter_sym 的 `codes\demos\`，`tools/sync_from_harter_sym.py` 現在也同步它）；自我檢查 `harter_demos_selftest`；範例 `ex38_harter_demos.py`。
- 1.35.1（2026-10-26）：加 `tools/make_bundle.py`：combkit 連同 ManimGL 1.7.2 原始碼、環境文件、固定版本清單與 `install.bat` 打包成一個 zip（程式與 1.35.0 相同）。
- 1.35.0（2026-10-23）：加入 harter_sym 第 8 章（半古典與量子動力學，全書最後一章，動畫 H801–H813）的 `sym_dyn`（直線族與圓族的包絡、Legendre 轉換；拋射體的 $S_P$、$S_H$（閉式 ＝ 數值積分）、焦散與正交的等作用量波前；$e^{iS/\hbar}$ 的半古典極限（sympy）；截斷的升降算子、平移／推動與 BCH（照印 $+\alpha^*a$ 不么正）、相干態的 Poisson 振幅、波包閉式 ＝ 本徵函數和 ＝ FFT 分裂算子；快照合成 $\langle x|5\rangle$ 與誤差；自相關與 FTAC、Maslov 與 EBK、$J=10$ 轉子的自旋相干態半古典傳播（重現書上 53.134 與 (8.3.31)）；$A\cdot p\leftrightarrow E\cdot r$ 的 sympy 證明、譜函數、黃金律、振子強度與氫的 TRK（閉式 ＝ 盒中對角化）；兩能階的曲柄與自旋進動、轉動座標、Rabi（閉式 ＝ ODE）、Bloch–Siegert（Floquet 數值）、Bloch 方程穩態、熱平衡、穿衣態與 AC Stark、Fig. 8.5.4 的圓、絕熱跟隨 ＝ Landau–Zener；光子矩陣元、模密度、Einstein $A$（SI ＝ Gauss ＝ 原子單位；氫 2p）、Jaynes–Cummings 的 2×2 塊、$g\sqrt N$ 分裂與 Mollow 三重線；全書回顧表 `RECAP`）；`draw/sym_draw.py` 加 `polyline`、`line_family`、`trajectory_fronts`、`PhasePhasor`、`snapshot_stack`、`CrankSphere`、`dressed_ladder`（第 1–7 章的元件不變）；`examples/ex37_coherent_packet.py`；`tools/sync_from_harter_sym.py` 多同步 `sym_dyn.py`；`tests/run_selftests.py` 多檢查它的成功訊息。
- 1.34.0（2026-10-23）：加入 harter_sym 第 7 章（連續轉動群的表示乘積，動畫 H701–H714）的 `sym_coup`（$R_3$ 耦合係數的四種算法（sympy、Racah、降算子、Schwinger 玻色子）、$3j$ 對稱與 $6j$；氫的超精細與 21 cm、$(2p)^2$ 的 Pauli 項、自旋–軌道與 LS／jj 相關、向量錐的古典範圍；向量的純量／向量／張量積、張量算子與單位張量表（Table 7.1–7.4）、$R_3$ Wigner–Eckart、$j=2,3$ 的晶體場（O 標記；WE ＝ 球諧積分）、氫的 $\langle r^4\rangle$、$d^2$ 的 $6j$；剛體轉子的 RE 曲面、$J=10$ 的叢與超精細、$D_2\supset C_2$ 誘導、相關圖；八面體轉子 $J=30$ 的 $C_4$／$C_3$ 叢與分裂樣式、四階／六階混合的 12 態 $C_2$ 叢；旋量、軸角演化、Coriolis 振子、Stokes 向量與偏振橢圓、Faraday／雙折射、Rabi 拍、Lissajous 閉合、非諧局域模；H$_2^+$ 的 LCAO（閉式＝球體座標積分）、H$_2$ 的 Heitler–London、VB／MO／廣義本徵值三種 4×4、兩中心 Coulomb 積分的多極展開、混成角、Hückel 苯與丁二烯、八面體 σ／π 鍵的誘導表示）；`draw/sym_draw.py` 加 `SpinTop`、`SpinPair`、`vector_triangle`、`CouplingCone`、`RESurface`、`PoincareSphere`、`polarization_ellipse`、`ellipse_from_stokes`、`projected_curve`、`box_frame`、`potential_curves`、`min_marker`（第 1–6 章的元件不變）；`examples/ex36_re_surface.py`；`tools/sync_from_harter_sym.py` 多同步 `sym_coup.py`；`tests/run_selftests.py` 多檢查它的成功訊息。
- 1.33.0（2026-10-23）：加入 harter_sym 第 6 章（表示的乘積，動畫 H601–H614）的 `sym_prod`（八面體上兩粒子的外積群、對角子群與相互作用的分裂；投影法的 Clebsch–Gordan 係數（書上的相位約定，$O_h$ 四方、$O\supset D_4\supset D_2$、$O\supset D_3\supset C_2$ 七張表逐格相同）與 (6.1.27)–(6.1.29) 的未知數；Frobenius–Schur 三型、對稱／反對稱平方、$T$ 群的重複 irrep、正交完備與因式分解引理；單位張量、對稱化多項式、應力應變、彈性常數的計數（81→36→21→3，暴力法＝張量定理）、模數、鈣鈦礦彈簧模型、Kittel 常數的各向異性；$C_{3v}$ 的電場、磁場與伸縮常數；參數定理與 Wigner–Eckart（六井的偶極矩陣元、複係數的共軛）；Lorentz 振子（解析＝scipy）、Smith 圓、介電函數、輻射衰減與 Rayleigh；XF$_6$ 的紅外／Raman 選擇規則；泛音的對稱冪；$E\otimes e$ Jahn–Teller 的位能面、Renner 極值與振電能階（二維振子基底＝徑向方程）；習題 6.1–6.6）；`draw/sym_draw.py` 加 `PairOcta`、`PairGrid`、`StrainCube`、`field_glyph`、`current_loop`、`trace_curve`、`SmithChart`、`hat_contours`、`hat_profile`（第 1–5 章的元件不變）；`examples/ex35_clebsch_gordan.py`；`tools/sync_from_harter_sym.py` 多同步 `sym_prod.py`；`tests/run_selftests.py` 多檢查它的成功訊息。
- 1.32.0（2026-10-23）：加入 symosc 專案（D3／C3／C2／Q8 與耦合振盪子，動畫 S01–S03）的 `symosc`、`draw/osc_draw.py`、`examples/ex34_symmetric_oscillators.py` 與 `tools/sync_from_symosc.py`。
- 1.31.0（2026-10-23）：加入 harter_sym 第 5 章（連續轉動群的表示與應用，動畫 H501–H516）的 `sym_rot`（$O_3$、$O_2$、$D_{\infty h}$；Euler ↔ Darboux ↔ 四元數／SU(2) 的互換與 Fig. 5.3.5 的 720° 序列、
  實驗室與本體的反序；生成元的譜分解與小轉動的交換子；任意 $j$ 的 $J$ 與 Wigner $\mathcal D^j$（階乘公式＝矩陣指數＝Schwinger 振子，含 (5.4.35) 的更正）；Stern–Gerlach 機率與古典錐；
  球形／對稱／不對稱轉子與 Zeeman、Stark；球諧與加法定理；$O_3\downarrow O_h$、$D_6$、$T_d$、$I_h$ 相關與助記輪、$d$ 軌域、多極展開、SF$_6$ 型能階叢；$D_6$、$D_2$、$O$ 的射線代數；
  $R_4$ 的 Coulomb 對稱（Runge–Lenz、$n^2$ 簡併）與 $U_3$ 振子殼層、$SU_3$ 根與權；習題 5.1.1–5.6.2）；`draw/sym_draw.py` 加 `TriadBall`、`VectorCone`、`cone_family`、`ProbBars`、`ladder_column`、
  `weight_diagram`、`mnemonic_wheel`、`wheel_marker`（第 1–4 章的元件不變）；`examples/ex33_wigner_d.py`；`tools/sync_from_harter_sym.py` 多同步 `sym_rot.py`；`tests/run_selftests.py` 多檢查它的成功訊息。
- 1.30.0（2026-10-22）：加入 harter_sym 第 4 章（八面體對稱與誘導表示，動畫 H401–H413）的 `sym_oct`（$O$、$O_h$、$T_d$、$T$、$T_h$ 由轉動矩陣產生、Hamilton 弧與 $S_4$ 置換；類代數與最小方程、特徵標表；四條子群鏈（四方／三方駐波、$C_4$／$C_3$ 行進波）的冪等元分裂與不可約表示；相關表、共軛與正規子群；誘導表示與 Frobenius 互反；六點穿隧模型與外場 $V_Q$、$V_D$、磁場、(111) 電場的能階掃描；XF$_6$ 的 21 座標簡正模＝對稱公式、$T_{1u}$ 的 2×2、UF$_6$／SF$_6$ 的 $k/j$ 曲線與同位素位移；升降算子與簡併度；習題 4.1.1–4.4.2）；`draw/sym_draw.py` 加 `CubeView`、`OctaSites`、`level_diagram`、`XF6Model`、`rot_matrix`、`irrep_color`（第 1–3 章的元件不變）；`examples/ex32_octahedral_group.py`；`tools/sync_from_harter_sym.py` 多同步 `sym_oct.py`。
- 1.29.0（2026-10-22）：加入 harter_sym 第 3 章（非 Abel 對稱群，動畫 H301–H312）的 `sym_nonabel`（通用的有限群工具 `FiniteGroup`：乘法表、共軛類、類代數與最小方程、全對易冪等元、子群分裂的基本算子與不可約表示、正則表示的約化、特徵標表（類代數＝跡＝外積）、頻率公式、相關表；$C_{3v}$、$D_3$、$D_4$、$C_{4v}$、$D_6$、$D_{3h}$、$D_{3d}$、$D_{2h}$、$D_{4h}$、四元數群；Hamilton 轉（半角弧＝四元數＝SU(2)）；六自由度彈簧質量模型與圓周運動；$D_4$／$D_6$ 轉子能帶的對稱標記與 Zeeman；NH₃ 的 12×12 簡正模、2×2 久期方程與擬合；習題 3.1.1–3.5.6）；`draw/sym_draw.py` 加 `mirror_lines`、`BobTriangle`、`SpringTriangle`、`sym_table`、`perm_grid`、`View3D`、`SphereView`、`NH3Model`、`polar_curve`（第 1–2 章的元件不變）；`examples/ex31_character_table.py`；`tools/sync_from_harter_sym.py` 多同步 `sym_nonabel.py`。
- 1.28.0（2026-10-22）：加入 harter_sym 第 2 章（Abel 對稱群，動畫 H201–H212）的 `sym_abel`（群表與公理、群個數、$C_2$／$C_3$／$C_n$／$D_2$ 投影算符（最小方程＝特徵標）、耦合擺的拍與 Lissajous、相量、部分約化、單擺環色散與混疊、對稱破缺的能帶、奔馳波、8 階 Abel 群與點群、$C_{12}$ 轉子與 Bloch 波、緊束縛、Mathieu、Kronig–Penney、氨兩能階與 Landau–Zener、方井 $S$ 矩陣、穿越矩陣與 WKB、習題 2.3.3–2.12.3）；`draw/sym_draw.py` 加 `PendulumRow`、`PendulumRing`、`PhasorClock`、`spring`、`band_dots`、`band_curve`、`level_lines`、`quad_contours`（第 1 章的元件不變）；`examples/ex30_cn_ring.py`；`tools/sync_from_harter_sym.py` 多同步 `sym_abel.py`。
- 1.27.0（2026-10-22）：加入 harter_sym 專案（Harter《Principles of Symmetry, Dynamics, and Spectroscopy》第 1 章，動畫 H101–H109）的 `sym_mat`（分析器與 Axiom 4、么正性、換基底、兩態拍頻、久期方程、Hamilton–Cayley 投影算符與譜分解、最小方程、對易矩陣、伴隨矩陣、散射與密度矩陣、耦合振子、d/dx 與 δ 序列、預解式的圍道積分、習題 1.1.1–1.2.8；第一個用 sympy 的模組）、`draw/sym_draw.py`、`examples/ex29_eigen_projectors.py` 與 `tools/sync_from_harter_sym.py`；`combkit/__init__.py` 的說明（之前存檔時被轉碼弄壞）重寫。
- 1.26.0（2026-10-20）：youngart 動畫版（60 支 5 秒 4K 動畫＋合成）的共用工具：`art_kit` 的 `animate_plate` 多 `prep`，加 `keyed_reveal`、`mirror`、`twinkle`、`pulse`；`young_art` 加 `turn3d`；`examples/ex28_young_wallpaper.py` 加 `--anim`。
- 1.25.0（2026-10-20）：加入 youngart（Fulton《Young Tableaux》全書 60 張 4K 藝術桌布）的 `young_extras`（計算）、`draw/young_art.py`（`YPlate` 與方格／外框／投影工具）與 `examples/ex28_young_wallpaper.py`；`tests/run_selftests.py` 多檢查 `young_extras` 的成功訊息。youngart 自己保留一份 `codes/art/ykit.py`，讓 60 張桌布可以原樣重現。
- 1.24.0（2026-10-19）：`draw/art_kit.py` 加入動畫（`animate_plate`、`render_video`、`travelers`、`grow_points`、`keep`、`spin`、`win`）與 `examples/ex27_art_animation.py`，來自 walkart 動畫版（60 張桌布各做成 5 秒動畫＋合成）。
- 1.23.0（2026-10-19）：加入 walkart（《Elements of the Random Walk》全書 60 張 4K 藝術桌布）的 `draw/art_kit.py` 與 `examples/ex26_art_wallpaper.py`；這是 combkit 第一個不靠 `manimgl` 指令、用 `render_png()` 直接輸出靜態 PNG 的工具。
- 1.22.0（2026-10-19）：加入 walk017 第 12 章（More on the renormalization group，全書最後一章，動畫 W1201–W1206）的 `walk_eps`（兩變數玩具的積掉自由度、殼層體積、配對列舉與連結叢集、O(n) 縮併、一迴圈遞迴的不動點與線性化、ν 的 ε 展開與 Flory、(12.86) 與冪次數算、全書回顧的數字）與 `examples/ex25_wilson_fisher.py`；`tools/sync_from_walk017.py` 多同步 `walk_eps.py`（用相對 import 引用 `walk_saw`、`walk_crit`、`walk_rg`），`tests/run_selftests.py` 多檢查它的成功訊息（沒有新的畫圖模組）。
- 1.16.0（2026-10-18）：加入 walk017 第 6 章（The shape of a random walk，動畫 W601–W607）的 `walk_shape`（迴轉半徑張量、Kramers 恆等式、非球度、1/d 展開、Fixman）與 `examples/ex19_walk_shape.py`；`tools/sync_from_walk017.py` 多同步 `walk_shape.py`，`tests/run_selftests.py` 多檢查它的成功訊息（沒有新的畫圖模組）。
- 1.15.0（2026-10-18）：加入 walk017 第 5 章（Variations on the random walk，動畫 W501–W507）的 `walk_var`（第一個用到 numpy／scipy.special 的數學模組）與 `examples/ex18_persistent_walk.py`；`tools/sync_from_walk017.py` 多同步 `walk_var.py`，`tests/run_selftests.py` 多檢查它的成功訊息（沒有新的畫圖模組）。
- 1.14.0（2026-10-18）：加入 walk017 第 4 章（Boundary conditions, steady state，動畫 W401–W408）的 `walk_bc` 與 `examples/ex17_image_walker.py`；`tools/sync_from_walk017.py` 多同步 `walk_bc.py`，`tests/run_selftests.py` 多檢查它的成功訊息（沒有新的畫圖模組）。
- 1.13.0（2026-10-17）：加入 walk017 第 3 章（Generating functions II，動畫 W301–W308）的 `walk_rec` 與 `examples/ex16_recurrence.py`；`tools/sync_from_walk017.py` 多同步 `walk_rec.py`（沒有新的畫圖模組）。
- 1.12.0（2026-10-17）：加入 walk017 第 2 章（Generating functions I，動畫 W201–W212）的 `walk_gf`、`draw/lattice_draw.py` 與 `examples/ex15_lattice_gf.py`；`tools/sync_from_walk017.py` 多同步這兩個模組。
- 1.11.0（2026-10-17）：加入 walk017 專案（Rudnick & Gaspari《Elements of the Random Walk》第 1 章，動畫 W101–W112）的 `walk1d`、`draw/walk_draw.py`、`examples/ex14_random_walk.py` 與 `tools/sync_from_walk017.py`；`combkit/__init__.py` 的說明補上 `schubert`、`fulton_appendix`。
- 1.10.1（2026-10-16）：更新附的環境文件 `環境與交接_ENVIRONMENT.md`（Fulton 全書 F01–F65、可攜版 106）；程式與 1.10.0 相同。
- 1.10.0（2026-10-16）：加入 Fulton 附錄 A–B（`fulton_appendix`、`examples/ex13_evacuation_keys.py`）；來自 catalan930 的動畫 F56–F65。
- 1.9.0（2026-10-15）：加入 Fulton 第 9–10 章（`schubert`、`draw/schubert_draw.py`、`examples/ex12_schubert.py`）；`tools/render_check.py` 每次試渲染改用自己的 TEMP 資料夾，兩個 render_check 可以同時跑。
- 1.8.0（2026-10-15）：加入 `raney_examples`（例題產生器：均勻隨機的字／樹／不交叉分法、Markdown 例題集）、`draw/raney_draw.py` 的字／樹／秩路徑工具與 `examples/ex11_random_trees.py`；來自 catalan930 的動畫 N01–N12（Raney 導讀）。
- 1.7.0（2026-10-15）：加入整數序列的 Raney 引理（`raney` 第 9 節、`draw/raney_draw.py`、`examples/ex10_raney_lemma.py`），來自 catalan930 的動畫 R01–R06（`notes/ran_note015_改寫.pdf`）。
- 1.6.0（2026-10-14）：加入 `rmt_moments`（Wick 配對、GOE/GUE 精確動差、樹形閉路徑）、`tikz_trees`（平面樹的 TikZ）與 `examples/ex09_wick_moments.py`；來自 spglass 專案的 `codes/make_solution_tikz.py`（先修講義練習解答的圖），該檔現在改用這兩個模組。
- 1.4.0（2026-10-12）：加入 Fulton 第 8 章的範例 `examples/ex07_schur_module.py`（第 8 章沒有新增共用模組）。
- 1.3.0（2026-10-12）：加入 Fulton 第 7 章（`rep_data` 與資料檔、`draw/rep_draw.py`、`examples/ex06_specht.py`）；`render_check.py` 加 `--tile`。
- 1.2.0（2026-10-10）：加入 Fulton 第 5–6 章（`tableaux` 第 8 節：LR 規則、對稱多項式；`examples/ex05_lr_rule.py`）。
- 1.61.0（2026-11-01）：tu_manifolds 第 6 章（動畫 T2101–T2308）：加入 `tu_ch6`（定向、帶邊流形、積分、Stokes）；`draw/tdraw.py` 多 `surface_wire`、`surface_patch`、`mobius_wire`、`orient_loop`；範例 `ex61_tu_mobius_stokes.py`。
- 1.60.0（2026-11-01）：lynch_ds 第 8 章 Three-Dimensional Autonomous Systems and Chaos（動畫 L0801–L0807 ＋ Ch8Demo 已完成，720p，15:22.0）：新增 `ds_chaos`；`draw/ds_draw.py` 加 `Space3D`、`Curve3D`、`Dots3D`、`Surface3D`、`Wire3D`、`time_color`、`RAxis`、`DataBox`、`ScatterImage`、`Beaker`、`ChuaCircuit`、`PiecewiseG`；範例 `ex60_lynch_chaos.py`；`tools/sync_from_lynch_ds.py` 自動帶入。
  catalan930 仍使用自己的那一份；兩邊若要一致，改 catalan930 後執行 `tools/sync_from_catalan930.py`。
- 程式由 Claude（Anthropic）在 catalan930 專案中撰寫。數學內容依據：W. Chu (1987)、A. Selimi & M. Saračević (2019)、
  MIT 18.212 Lecture 1–4（使用者提供的整理）、W. Fulton《Young Tableaux》、G. N. Raney (1960)、I. M. Gessel (2016)；`rmt_moments` 依據標準的隨機矩陣動差法（Anderson–Guionnet–Zeitouni 第 2.1 節）與 Harer–Zagier (1986)。這些參考文獻本身不包含在工具包裡。
- ManimGL 為 MIT 授權（3Blue1Brown 與貢獻者），不包含在本工具包裡。
- **combkit 本身的授權：MIT**（2026-12-11 起），Copyright (c) 2026 newton313313，全文在 repo 根目錄的 `LICENSE`。
- 第三方的部分照各自的授權，不因上面這條改變：
  - `combkit/sprite_stack.py` 的前半與 `sprite_stack_viewer.html`：danielwh2/sprite-stacking，MIT，全文在 `combkit/sprite_stack_LICENSE.txt`；
  - `combkit/draw/motion_fx.py`：Motion Prompt，MIT License (c) 2026 Shohei Ohtaki；
  - `combkit/draw/manta.py`：改寫自 Noniv/abyssal-garden，MIT；
  - `combkit/back_*.py`、`combkit/draw/back_art.py`：關卡設定與名稱出自 Backrooms Wiki 中文站，CC BY-SA；
  - 各 `*_pal.py` 調色盤：只是從公開截圖量出的色碼，原作品的版權屬各自的權利人。
- 字型檔不包含在 combkit 裡（用到的開源字型都是 SIL OFL 1.1，要另外安裝）。

---

## 10. 加入新的演示（今後的擴充方式）

以後做的新演示（不論在哪個計畫），可重複使用的程式都收進 combkit。做法：

1. **數學**放 `combkit/<主題>.py`（純 Python，不 import manim），檔尾加 `if __name__ == "__main__":` 自我測試，
   用暴力列舉交叉驗證；最後印一句「…全部驗證通過」。
2. **畫圖**放 `combkit/draw/<主題>_draw.py`；import 一律寫 `from combkit.X import …`／`from combkit.draw.X import …`。
3. **範例**：在 `examples/` 加一個小場景 `exNN_<主題>.py`，示範「先算、assert、再畫」，並在第 5 節的表加一行。
4. **說明**：在第 4 節加該模組的介紹、第 3 節加新的資料表示法（如果有）；在 `combkit/__init__.py` 的說明列出新模組。
5. **版本**：`combkit/__init__.py` 的 `__version__` 加一版（新功能 1.x→1.(x+1)，只修錯 1.0.0→1.0.1），在第 9 節記一行。
6. **檢查與打包**（都在本資料夾執行）：
   ```bash
   python tests/run_selftests.py --draw
   ```
   ```bash
   python tools/make_api.py
   ```
   ```bash
   python tools/make_zip.py
   ```
   `run_selftests.py` 會自動找到新模組，不用改它。

catalan930 裡新增的演示則照舊：程式寫在 catalan930 的 `codes/utils/`，再執行 `tools/sync_from_catalan930.py`
（新模組會自動帶進來），然後做上面的 3–6。
