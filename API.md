# combkit API 索引

由 `tools/make_api.py` 用 ast 從原始碼自動產生；說明取自各函式 docstring 的第一行。手寫的介紹請看 README.md。

## `combkit.counting`

counting.py —— 純 Python 的計數工具（不依賴 manim）

常數：`LEAF`、`PATTERNS_3`、`MIT_EXAMPLE_TREE`

- `catalan(n: int)` — 經典卡塔蘭數 C_n = binom(2n, n) / (n + 1)。
- `inner(n_vec, v_vec)` — 內積 <n, v> = sum n_i v_i，也就是圓周上的總點數 N。
- `closed_form(n_vec, v_vec)` — 論文式 (2)：
- `blocks_cross(a, b)` — 兩個群組 a, b（點的編號集合）是否交叉。
- `is_noncrossing(blocks)` — 
- `enumerate_noncrossing(n_vec, v_vec)` — 列出所有不交叉分組。回傳 list，每個元素是 list[tuple]（各群組的點編號，0 起算）。
- `brute_force(n_vec, v_vec)` — 
- `recurrence(n_vec, v_vec)` — d(n) = sum_i sum_{r_1+...+r_{v_i} = n - e_i} d(r_1) ... d(r_{v_i})，d(0) = 1。
- `step_weight(letter: int, v_vec)` — 
- `path_heights(word, v_vec, start: int=0)` — 回傳 [S_0, S_1, ..., S_M]，S_0 = start。
- `is_good_path(word, v_vec)` — 
- `first_bad_index(word, v_vec)` — 第一個高度 <= 0 的點（不含起點）；好路徑回傳 None。
- `multinomial_vec(M: int, n_vec)` — binom(M; n) = M! / (n_1! ... n_k! (M - |n|)!)；不合法時回傳 0。
- `raney_A(t: int, n_vec, v_vec)` — A_t(n) = t / (N + t) * binom(N + t; n)。A_1 就是廣義卡塔蘭數。
- `word_content(word, k: int)` — 路徑用了幾個第 1, ..., k 型步。
- `path_words(t: int, n_vec, v_vec)` — 所有排法（依字典序排列，不含重複）。
- `good_paths(t: int, n_vec, v_vec)` — 
- `rotate(word, j: int)` — 從第 j 步開始讀（循環）。
- `good_rotations(word, v_vec)` — M 種讀法中，哪幾種是好路徑（回傳起點 j）。
- `cut_index(word, s: int, v_vec)` — 最後一個高度 <= s 的點；好路徑在這裡切成「終點 s」與「終點 t」兩段。
- `sub_vectors(n_vec)` — 所有 0 <= r <= n（逐分量）的向量 r，依字典序。
- `binary_trees(n: int)` — n 個內部節點的所有滿二元樹，依「左子樹大小」由小到大排列。
- `tree_size(t)` — 內部節點的個數。
- `tree_to_paren_tokens(t, factors='abcdefghij')` — 完全括號化（最外層不加括號），用 · 表示每一次乘法。
- `parenthesizations(n: int, factors='abcdefghij')` — n+1 個因子的所有完全括號化（字串，最外層不加括號）。
- `parenthesizations_bruteforce(seq: str)` — 獨立的列舉：把因子串切成左右兩段、各自遞迴（字串形式與上面相同）。
- `tree_to_triangulation(t, i: int, j: int)` — 凸多邊形頂點 i, i+1, ..., j（底邊為 i–j）的三角剖分，回傳對角線串列。
- `triangulation_apex(t, m: int)` — 凸 m 邊形（頂點 0..m-1，底邊 0–(m-1)）中，含底邊的那個三角形的第三個頂點。
- `triangulations(m: int)` — 凸 m 邊形的所有三角剖分（對角線的 tuple），依「含底邊三角形的頂點」由左到右排列。
- `diagonals_cross(a, b)` — 
- `triangulations_bruteforce(m: int)` — 獨立的列舉：從所有對角線裡挑 m-3 條互不相交的。
- `tree_to_dyck(t)` — Dyck 路徑（U 上坡、D 下坡）：t = (L, R) 對應 U·dyck(L)·D·dyck(R)。
- `dyck_parts(t)` — Dyck 路徑每一步屬於 'root'（第一個上坡與它對應的下坡）、'left' 或 'right'。
- `is_dyck(word: str)` — 
- `dyck_words(n: int)` — 獨立的列舉：所有 n 個 U、n 個 D、從不低於 0 的字（字典序）。
- `dyck_to_lattice(word: str)` — Dyck 上坡 -> 格子路徑往右 R；下坡 -> 往上 U。（不越過 y=x 的路徑。）
- `lattice_words(n: int)` — (0,0) 到 (n,n) 的所有單調格子路徑（n 個 R、n 個 U），字典序。
- `lattice_points(word: str, start=(0, 0))` — 
- `lattice_ok(word: str)` — 從不走到對角線 y = x 的上方（可以碰到對角線）。
- `first_bad_step(word: str)` — 第一次走到 y = x + 1 的那一步之後的位置（點的編號）；合法路徑回傳 None。
- `reflect_tail(word: str)` — 反射原理：第一次碰到 y = x + 1 之後的部分，沿著 y = x + 1 翻轉（R 與 U 互換）。
- `dyck_to_brackets(word: str)` — 
- `dyck_to_ballot(word: str)` — 
- `ballot_ok(word: str)` — 卡塔蘭特例：開票過程中 A 的票數始終 >= B 的票數，而且最後同票。
- `bertrand_strict_count(a: int, b: int)` — 暴力列舉：A 得 a 票、B 得 b 票，開票過程中 A 始終「嚴格」領先的順序數。
- `ballot_more_than_k_times(a: int, b: int, k: int)` — 暴力列舉：開票過程中 A 的票數始終「大於」B 的 k 倍的順序數（推廣的投票問題）。
- `dyck_to_matching(word: str)` — 每個上坡與它對應的下坡配成一對：圓周 2n 點的不交叉完美配對。
- `matching_parts(t)` — 配對裡每條弦屬於 'root'（含第 0 點的弦）、'left'（弦內側）或 'right'（外側）。
- `series_square_shift(coeffs: list)` — 回傳 1 + x * C(x)^2 的前 len(coeffs) 個係數。
- `series_mul(a, b, terms: int | None=None)` — 兩個冪級數（係數串列）的 Cauchy 乘積前 terms 項：[x^n](ab) = sum_{k=0}^{n} a_k b_{n-k}。
- `binom_general(r, m: int)` — 廣義二項係數 binom(r, m) = r (r-1) ... (r-m+1) / m!（r 可以是分數，例如 1/2）。
- `sqrt_1m4x_coeffs(terms: int)` — sqrt(1-4x) = sum_m binom(1/2, m) (-4)^m x^m 的前 terms 個係數：1, -2, -2, -4, -10, ...（都是整數）。
- `catalan_from_sqrt(terms: int)` — C(x) = (1 - sqrt(1-4x)) / (2x)：C_n = -[x^{n+1}] sqrt(1-4x) / 2。
- `drunkard_fall_words(n: int)` — 暴力列舉：長度 2n+1 的 U/D 字，從 0 出發、在最後一步「第一次」走到 -1（掉下懸崖）。字典序。
- `drunkard_fall_prob(n: int)` — 第 2n+1 步第一次掉下去的機率 = C_n / 2^(2n+1)（Dyck 路徑接一步往下）。
- `drunkard_partial_sums(N: int)` — [S_1, ..., S_N]，S_K = sum_{n<K} C_n / 2^(2n+1) = 1/2, 5/8, 11/16, ...（精確分數，趨近 1）。
- `cycle_words(n: int)` — n+1 個 +1（字母 0 = LEAF）與 n 個 -1（字母 1）的所有排法，長度 2n+1，共 binom(2n+1, n) 個。
- `cycle_classes(n: int)` — 依循環移位把 cycle_words(n) 分組：[(好的字, [rotate(好的字, j) for j in 0..2n]), ...]，
- `cycle_good_to_dyck(word)` — 好的字 = 一個 +1 接一條 Dyck 路徑：去掉第一個字母，0 -> 'U'、1 -> 'D'。
- `binary_to_plane(t)` — 滿二元樹（n 個內部節點）-> 平面樹（n+1 個頂點）：左小孩 = 第一個小孩、右小孩 = 下一個兄弟。
- `plane_to_binary(pt)` — binary_to_plane 的反函數。
- `plane_tree_edges(pt)` — 邊數（= 頂點數 - 1）。
- `plane_trees(n: int)` — n 條邊的所有平面樹，順序與 binary_trees(n) 相同（所以和 00k 的欄位一致）。
- `plane_trees_bruteforce(n: int)` — 獨立的列舉：根有 k 個小孩，剩下 n-k 條邊任意分給 k 棵小孩子樹。
- `plane_tree_dfs(pt)` — 深度優先走訪：走向小孩記 'U'、回到父親記 'D'。plane_tree_dfs(binary_to_plane(t)) == tree_to_dyck(t)。
- `plane_tree_preorder(pt)` — 頂點依前序（DFS 第一次到達的順序）編號 0, 1, ...（0 是根）；回傳 [(父親編號或 None, 深度), ...]。
- `plane_tree_walk(pt)` — 沿輪廓走一圈依序經過的頂點（前序編號），長度 2n+1；第 k 步從 walk[k] 走到 walk[k+1]。
- `triangulation_dual(t)` — tree_to_triangulation(t, 0, m-1)（m = n+2，底邊 0–(m-1)）的對偶樹。每個三角形一筆，依「中序」排列
- `triangulation_to_tree(m: int, diagonals)` — 獨立的反方向：只看對角線重建對偶二元樹。從底邊 (0, m-1) 出發，找含這條邊的三角形 (a, k, b)，
- `perfect_matchings(n_points: int)` — n_points 個點（0 起算）的所有完美配對，共 (n_points-1)!! 個；每個是排序好的 ((i, j), ...)，i < j。
- `arcs_cross(p, q)` — 直線上兩條弧交叉 <=> 端點交錯 i < j < k < l：(i, k)、(j, l)。
- `arcs_nest(p, q)` — 直線上兩條弧巢狀 <=> 一條在另一條裡面 i < j < k < l：(i, l)、(j, k)。
- `matching_crossings(pairs)` — 交叉的弧：[(第 x 條, 第 y 條), ...]（pairs 裡的位置）。
- `matching_nestings(pairs)` — 巢狀的弧：[(外面那條, 裡面那條), ...]（pairs 裡的位置）。
- `matching_is_noncrossing(pairs)` — 
- `matching_is_nonnesting(pairs)` — 
- `dyck_to_nonnesting(word: str)` — Dyck 路徑 -> 不巢狀配對：上坡依序排隊，每個下坡配給最早、還沒配的上坡（先進先出）。
- `matching_to_dyck(pairs)` — 配對 -> 字：每條弧的左端記 'U'、右端記 'D'（不交叉或不巢狀配對都適用）。
- `stack_sort(perm)` — 用一個堆疊排序，目標輸出 1, 2, ..., n（mit_plan.md 第 4 節 M09 的規則），每一步：
- `queue_bypass_sort(perm)` — 用「佇列＋插隊線」排序（mit_plan.md 第 1 節第 5 點），每一步：
- `sort_states(perm, ops)` — 重播 ops：回傳每一步之後的 (輸入, 容器, 輸出)，第 0 筆是開始時。
- `standardize(seq)` — 相對大小：(4, 5, 3) -> (2, 3, 1)。
- `contains_pattern(w, p)` — w 含模式 p（有子序列和 p 的相對大小相同）時，回傳第一個出現的位置（0 起算的 index tuple，
- `avoiders(n: int, p)` — 1..n 的排列中避開 p 的（依字典序）。
- `integer_partitions(n: int)` — n 的所有整數分割（由大到小的 tuple），反字典序：(5,), (4, 1), (3, 2), (3, 1, 1), ...。
- `partition_count(n: int)` — 獨立的算法：Euler 五角數定理的遞迴 p(m) = sum_k (-1)^(k+1) [p(m - k(3k-1)/2) + p(m - k(3k+1)/2)]。
- `integer_compositions(n: int)` — n 的所有合成（有順序的正整數和），共 2^(n-1) 個（n >= 1）。字典序。
- `conjugate(lam)` — 共軛分割 λ'（Young 圖轉置）：λ'_j = 第 j 行的長度。
- `young_cells(lam)` — 所有格子 (i, j)（第 i 列、第 j 行，0 起算），逐列由左到右。
- `hook_cells(lam, i: int, j: int)` — 鉤上的格子：[(i, j) 自己, 同列右邊（arm）..., 同行下面（leg）...]。
- `hook_length(lam, i: int, j: int)` — 鉤長 h(i, j) = arm + leg + 1（0 起算）。
- `hook_lengths(lam)` — 每一列的鉤長，例如 (4, 3, 1) -> [(6, 4, 3, 1), (4, 2, 1), (1,)]。
- `hook_product(lam)` — H(λ) = 所有格子鉤長的乘積。
- `hook_formula(lam)` — 鉤長公式 f^λ = n! / H(λ)。
- `corners(lam)` — 角落（拿掉後仍是 Young 圖的格子）：[(i, λ_i - 1), ...]，由上到下。
- `remove_corner(lam, c)` — λ - c：拿掉角落 c（列長變 0 就去掉那一列）。
- `syt_count(lam)` — 角落遞迴：最大的數 n 一定在角落 -> f^λ = sum_{角落 c} f^{λ-c}，f^() = 1。（λ 可以是 list 或 tuple）
- `syt(lam)` — 形狀 λ 的所有標準 Young 表（每列 →、每行 ↓ 都遞增），依「列字」的字典序。
- `syt_bruteforce(lam)` — 獨立的列舉：把 1..n 的每一種排列逐列填入，留下列、行都遞增的。
- `syt_to_rowword(T)` — 列字：第 k 個字母 = 數字 k+1 在第幾列（0 起算）。
- `rowword_to_syt(word)` — syt_to_rowword 的反函數：依序把 1, 2, ... 放到列字指定那一列的尾端。
- `rowword_counts(word, k: int | None=None)` — 累計次數表（k 維格子路徑）：第 t 筆 = 讀完前 t 個字母後各列的個數 (x_0, ..., x_{k-1})，第 0 筆全為 0。
- `is_lattice_rowword(word)` — 
- `syt_to_dyck(T)` — 形狀 (n, n)：數字 i 在第一列 -> 第 i 步 'U'、在第二列 -> 'D'。
- `dyck_to_syt(word: str)` — syt_to_dyck 的反函數：'UUDUDD' -> ((1, 2, 4), (3, 5, 6))。
- `corner_prob_formula(lam, c)` — (1/n) H(λ) / H(λ - c)。對所有角落加總 = 1 <=> 鉤長公式（對 n 歸納）。
- `hook_walks(lam, start)` — 從格子 start 出發的所有鉤上漫步：每步跳到目前格子鉤上的另一格（機率 1/(h-1)），停在角落（h = 1）。
- `hook_walk_probs(lam)` — {角落: 停在這個角落的機率}（精確分數）：起點均勻 1/n，列舉所有漫步加總。等於 corner_prob_formula。
- `walk_rows_cols(path)` — 漫步的投影：(經過的列集合 A, 經過的行集合 B)，都是排序好的 tuple。
- `hook_identity(lam, cell, c)` — 關鍵恆等式（c = (α, β) 是角落、cell = (a, b) 在 c 的左上方）：
- `hook_lemma_rhs(lam, c, A, B)` — 引理的右邊：從 (min A, min B) 出發、經過的列集合 A、行集合 B、停在角落 c = (α, β) 的所有漫步權重和
- `corner_prob_product(lam, c)` — M14 第 5 段：P(c) = (1/n) prod_{i<α} (1 + 1/(h(i,β)-1)) · prod_{j<β} (1 + 1/(h(α,j)-1))。

## `combkit.tableaux`

tableaux.py —— 純 Python 的 Young 表組合演算（不依賴 manim）

常數：`FULTON_TABLEAU`、`FULTON_STANDARD`、`FULTON_INSERT_T`、`FULTON_PRODUCT_U`、`FULTON_SKEW`、`KNUTH_RULES`、`CH2_WORD`、`CH2_SLIDE_BEFORE`、`CH2_SLIDE_AFTER`、`CH2_SLIDE_CHAIN`、`CH3_WORD`、`CH3_WORD2`、`CH3_TABLEAU`、`CH4_WORD`、`CH4_ARRAY`、`CH4_MATRIX`、`CH4_P`、`CH4_Q`、`CH4_HOOK_SHAPE`、`CH5_RL_GOOD`、`CH5_RL_BAD`、`CH5_DECOMP`、`CH5_S21_SQUARED`、`CH5_ZERO`

- `partitions(n: int, max_parts: int | None=None)` — n 的所有分割（由大到小的 tuple），反字典序；max_parts 限制列數。例：partitions(3) = [(3,), (2, 1), (1, 1, 1)]。
- `is_partition(lam)` — λ 是否為由大到小（弱遞減）的正整數序列。
- `conjugate(lam)` — 共軛分割 λ̃（沿主對角線翻轉 Young 圖）：λ̃_j = 第 j 行的長度。
- `young_boxes(lam)` — Young 圖的所有格子 (i, j)，逐列由左到右、由上到下。
- `corners(lam)` — 角（右邊與下面都沒有格子的格子）[(i, λ_i - 1), ...]，由上到下。對 λ 就是外角，對 μ 就是內角。
- `addable_boxes(lam)` — 加上去之後仍是 Young 圖的格子，由上到下（最後一個是新的一列 (len(λ), 0)）。
- `contains(lam, mu)` — μ ⊂ λ（μ 的 Young 圖包含在 λ 的裡面），也就是對所有 i 有 μ_i <= λ_i。
- `subpartitions(lam)` — 所有 μ ⊂ λ（含 λ 自己與 ()）。
- `skew_boxes(lam, mu)` — 斜圖形 λ/μ 的格子，逐列由左到右。
- `is_horizontal_strip(lam, mu)` — λ/μ 是水平帶（μ ⊂ λ，且沒有兩格在同一行）<=> λ_{i+1} <= μ_i。
- `is_vertical_strip(lam, mu)` — λ/μ 是垂直帶（μ ⊂ λ，且沒有兩格在同一列）<=> λ_i - μ_i <= 1。
- `dominates(lam, mu)` — 支配序 λ ⊵ μ：|λ| = |μ| 且每個前綴和 λ_1+...+λ_k >= μ_1+...+μ_k。
- `shape(T)` — 表（或斜表）的外形 λ = 各列長度。
- `num_boxes(S)` — 有數字的格子數（斜表不算 None）。
- `is_tableau(T)` — （半標準）Young 表：外形是分割、數字是正整數、每列弱遞增、每行嚴格遞增。
- `is_standard(T)` — 標準表：是表，且數字恰好是 1..n 各一次。
- `transpose(T)` — 轉置 T^τ（共軛圖上的編號）：T^τ 的 (j, i) = T 的 (i, j)。標準表轉置後仍是標準表，一般的表不一定。
- `content(T, m: int | None=None)` — 內容（= 單項式 x^T 的指數）：(1 出現幾次, 2 出現幾次, ..., m 出現幾次)。m 預設為最大的數。
- `ssyt(lam, m: int | None=None, content: Sequence[int] | None=None)` — 形狀 λ、數字在 [m] 的所有表，依逐列讀法的字典序。
- `standard_tableaux(lam)` — 形狀 λ 的所有標準表（= 內容為 (1, 1, ..., 1) 的表）。
- `tableaux_of_size(n: int, m: int)` — 恰有 n 格、數字在 [m] 的所有表（所有形狀）。
- `bump_steps(T, x: int)` — 列插入 T ← x 的每一步：[(格子, 放進去的數, 被擠出來的數 或 None), ...]，由上到下每列一筆。
- `row_insert(T, x: int)` — 列插入 T ← x。回傳 (新表, 擠壓路徑, 新格子)。
- `reverse_bump(T, box: Box)` — 反向擠壓（書 p.8）：從外角 box 的數 y 開始，在上一列找「最右邊、嚴格小於 y」的數，換上去並把它往上擠，
- `tableau_word(S)` — 表（或斜表）的字 w(T)：由最下面一列讀到最上面一列，每列由左到右（斜表略過 None）。
- `insert_word_steps(word, T=())` — 把字母依序列插入 T，每一步記下 (字母, 插入後的表, 擠壓路徑, 新格子)。
- `insert_word(word, T=())` — ((T ← w_1) ← w_2) ← ... ← w_k；T 預設為空表，此時就是 P(w)。
- `product(T, U)` — 乘積 T·U（§1.1）：把 U 的字 w(U)（由下而上、由左到右）依序列插入 T。
- `skew_shape(S)` — 斜表的形狀 (λ, μ)：λ_i = 第 i 列長度，μ_i = 第 i 列開頭 None 的個數。
- `skew_cells(S)` — 斜表裡有數字的格子 {(i, j): 數字}。
- `skew_from_cells(lam, mu, cells: Dict[Box, int])` — skew_cells 的反函數：給 λ、μ 與 λ/μ 每一格的數字，組回斜表。
- `is_skew_tableau(S)` — 斜表：每列是「若干 None + 正整數」，λ、μ 都是分割且 μ ⊂ λ，數字每列弱遞增、每行嚴格遞增。
- `inside_corners(S)` — 內角：μ 裡面、下面與右邊都不在 μ 的格子，由上到下。沒有內角 <=> S 已是一般的表。
- `outside_corners(S)` — 外角：λ 裡面、下面與右邊都不在 λ 的格子，由上到下（可能同時是內角，見書 p.13）。
- `forward_slide(S, corner: Box)` — 從內角 corner 做一次滑動（挖洞）。回傳 (新斜表, 洞的路徑)。
- `reverse_slide(S, box: Box)` — 反向滑動（書 p.14）：在 λ 外加上格子 box 當洞，洞往上或往左跟較大的鄰居交換（一樣大選上面），
- `jdt_steps(S, choose: Callable[[List[Box]], Box] | None=None)` — jeu de taquin：一直選內角滑動，直到沒有內角。回傳每一步 (內角, 洞的路徑, 滑動後的斜表)。
- `rectify(S, choose: Callable[[List[Box]], Box] | None=None)` — Rect(S)：jeu de taquin 做到底得到的一般表（書的 Claim 2：與內角的選法無關）。
- `star(*tabs)` — T*U（§1.2）：μ 是「T 的行數 × U 的列數」的空白矩形，T 放在矩形下面、U 放在矩形右邊（T 左下、U 右上）。
- `skew_tableaux(lam, mu, m: int)` — 形狀 λ/μ、數字在 [m] 的所有斜表，依逐列讀法的字典序。
- `schur_poly(lam, m: int)` — s_λ(x_1, ..., x_m) = Σ_T x^T（T 跑遍形狀 λ、數字在 [m] 的表）。回傳 {指數: 係數}；λ 列數 > m 時是 {}（零）。
- `complete_h(n: int, m: int)` — 完全齊次對稱多項式 h_n(x_1..x_m)：所有 n 次單項式，係數都是 1。
- `elementary_e(n: int, m: int)` — 基本對稱多項式 e_n(x_1..x_m) = Σ_{i_1 < ... < i_n} x_{i_1} ... x_{i_n}。
- `kostka(lam, mu)` — Kostka 數 K_{λμ}：形狀 λ、內容為 μ（數字 k 出現 μ_k 次）的表的個數。μ 可以是任意（弱）合成。
- `word_runs(w)` — 把字在「後一個字母嚴格變小」的地方切開，得到極大的弱遞增片段（依原來順序）。書 p.17。
- `word_to_tableau(w)` — w 若是某個表的字，傳回那個表（片段由下往上當各列），否則 None。書 p.17。
- `skew_from_word(w)` — 字為 w 的一個斜表：每個弱遞增片段當一列，每列放在下一列的整個右上方。書 p.17–18。
- `column_word(S)` — 行字 w_col(S)：由左到右逐行，每行由下往上讀（斜表略過 None）。書 p.27。
- `knuth_moves(w)` — 一步基本 Knuth 變換能到的字：[(i, 規則, 新字)]，i = 被改的三個字母的起點（0 起算）。書 p.19：
- `knuth_class(w)` — 與 w Knuth 等價的所有字（廣度優先搜尋；只適合短字）。
- `knuth_path(w1, w2)` — 從 w1 到 w2 的最短基本變換序列 [(i, 規則, 變換後的字)]；不等價時傳回 None。
- `insertion_knuth_chain(T, x)` — Knuth 對列插入的拆解（書 p.18–19）：從 w(T)·x 一步一步變到 w(T ← x)，每步一個基本變換 [(i, 規則, 新字)]。
- `max_increasing(w, k: int=1, decreasing: bool=False)` — L(w, k)（書 p.30）：從 w 取出 k 個互不相交的弱遞增子序列，長度總和的最大值，以及一組達到它的子序列
- `greene_numbers(w, decreasing: bool=False)` — L(w,1), L(w,2)-L(w,1), ...：依 Greene 定理就是 P(w) 的列長（decreasing=True 時是行長）。
- `remove_largest(w, p: int=1)` — 去掉 p 個最大的字母（相同時右邊的算比較大，先去掉）。書 p.33 Lemma 3。
- `tableau_from_greene(w)` — 第 3 章的唯一性證明當演算法（書 p.34）：只用 L(w,k) 決定形狀，一次去掉一個最大字母，
- `is_lex_array(top, bottom)` — 雙列陣列是字典序：上列弱遞增，上列相同時下列弱遞增（書 p.39 (1)(2)）。
- `rsk_steps(top, bottom=None)` — R-S-K（書 p.36–39）：陣列 (top 在上、bottom 在下，須是字典序) → 每一步 (u, v, P_k, Q_k, 新格子)：
- `rsk(top, bottom=None)` — R-S-K 對應的 (P, Q)；用法同 rsk_steps。
- `inverse_rsk(P, Q)` — 由同形狀的 (P, Q) 還原字典序陣列 (top, bottom)：每次取 Q 最大的數（相同取最右邊）那一格，對 P 反向擠出。
- `matrix_to_array(A)` — 矩陣 A（a(i,j) = (i 在上、j 在下) 出現的次數，i、j 從 1 起算）→ 字典序陣列。書 p.41。
- `array_to_matrix(top, bottom, m: int | None=None, n: int | None=None)` — 
- `rsk_matrix(A)` — 矩陣的 R-S-K：P 的數來自行號、Q 的數來自列號。
- `transpose_matrix(A)` — 
- `ball_numbering(A)` — 矩陣球的編號（書 p.42）：(i, j) 放 a(i,j) 個球（0 起算）；球的號碼 = 比它西北方所有球的號碼都大的最小整數
- `derived_matrix(A)` — 導出矩陣 A♭（書 p.43–44）：同號的 ℓ 個球由西南排到東北，除了最後一個，每個球的右邊、
- `matrix_ball(A)` — 矩陣球構造（書 §4.2）：每一輪把球編號，P 的這一列 = 各號碼最左邊的行號、Q 的這一列 = 各號碼最上面的列號
- `pieri_shapes(lam, p: int, vertical: bool=False)` — λ 加 p 格、任兩格不同行（水平條）或不同列（vertical=True，垂直條）得到的所有 μ。書 p.24 (4)(5)。
- `poly_mul(f: Poly, g: Poly)` — 
- `poly_sum(polys)` — 
- `lex_greater(lam, mu)` — 字典序 λ > μ：第一個不同的位置 λ_i > μ_i。書 p.26。
- `kostka_matrix(n: int)` — n 的所有分割（字典序由小到大，同書 p.26）與 Kostka 矩陣 K[λ][μ]（下三角、對角線為 1）。
- `hook_content_count(lam, m: int)` — Stanley 的鉤–內容公式（書 p.55）：數字在 [m] 的 λ 形表的個數 d_λ(m) = Π (m + j − i) / h(i,j)。
- `count_involutions(n: int)` — S_n 裡對合（σ² = 1）的個數 = Σ_k n! / ((n−2k)! 2^k k!)（書 p.52 Exercise 6）。
- `factorizations(V, lam, mu)` — 書 p.61 的 𝒯(λ, μ, V)：所有 [T, U]，T 形狀 λ、U 形狀 μ、T·U = V（暴力列舉）。
- `rectifying_skews(nu, lam, U0)` — 書 p.60 的 𝒮(ν/λ, U0)：形狀 ν/λ、rectification 等於 U0 的斜表。
- `is_reverse_lattice(w)` — 反格字（Yamanouchi 字，書 p.63）：從字尾往前讀到任何位置，1 的個數 ≥ 2 的個數 ≥ 3 的個數 ≥ …。
- `lattice_tableau(mu)` — U(μ)：第 i 列全是 i 的表（LR 斜表 rectify 之後的樣子，書 p.65）。
- `lr_tableaux(nu, lam, mu=None)` — ν/λ 上的 Littlewood–Richardson 斜表：字是反格字（μ 給定時只取內容為 μ 的）。
- `lr_coefficient(lam, mu, nu)` — Littlewood–Richardson 數 c^ν_{λμ} = ν/λ 上內容為 μ 的 LR 斜表個數（書 p.64 命題 3）。
- `lr_product(lam, mu)` — s_λ s_μ = Σ c^ν_{λμ} s_ν（書 p.66 (4)）：{ν: c}。
- `skew_decomposition(nu, lam)` — s_{ν/λ} = Σ_μ c^ν_{λμ} s_μ（書 p.65）：{μ: c}。
- `reverse_numbering(nu, lam)` — ν/λ 的反向編號（書 p.68）：由上到下逐列，每列由右往左編 1, 2, …。
- `remmel_whitney(nu, lam, mu)` — Remmel–Whitney（書 p.68–69 命題 4）：μ 上滿足 (i)(ii) 的標準表；個數 = c^ν_{λμ}。
- `poly_scale(f: Poly, c)` — 
- `poly_prod(polys, m: int)` — 
- `monomial_sym(lam, m: int)` — m_λ：x^λ 的所有不同排列之和（λ 的列數 > m 時是 0）。
- `power_sum(r: int, m: int)` — 
- `h_lambda(lam, m)` — 
- `e_lambda(lam, m)` — 
- `p_lambda(lam, m)` — 
- `z_lambda(lam)` — z(λ) = Π r^{m_r} m_r!（書 p.74 (3)）；n!/z(λ) 是 S_n 中循環型為 λ 的排列個數。
- `schur_expand(f: Poly, m: int)` — 把對稱多項式寫成 Σ c_λ s_λ（每次扣掉字典序最大的單項式；需要 m ≥ 次數才完整）。
- `poly_det(M, m: int)` — 多項式矩陣的行列式（Leibniz 展開；只適合小矩陣）。
- `jacobi_trudi(lam, m: int, dual: bool=False)` — (5) s_λ = det(h_{λ_i+j-i})；dual=True 時是 (6) s_λ = det(e_{λ̃_i+j-i})（書 p.75）。
- `alternant(exps, m: int)` — a(ℓ_1..ℓ_m) = det(x_j^{ℓ_i})；書 p.75 (7)：s_λ = a(λ+δ)/a(δ)，δ = (m-1, …, 1, 0)。
- `principal_specialization(lam, m: int)` — s_λ(1, q, …, q^{m-1}) 當成 q 的多項式 {次數: 係數}（書 p.76 練習 5）。
- `character_table(n: int)` — χ^λ_μ（書 p.78 (11)：p_μ = Σ_λ χ^λ_μ s_λ）。回傳 (n 的分割, 表[λ][μ])，都用 partitions(n) 的順序。
- `schur_inner(f: Poly, g: Poly, m: int)` — 對稱函數的內積：以 s_λ 為正交規範基底（書 p.78；m 要 ≥ 次數）。
- `omega(f: Poly, m: int)` — 對合 ω：s_λ ↦ s_λ̃（書 p.78）。

## `combkit.rep_data`

rep_data.py —— Fulton 第 7 章（場景 F28–F41）的固定算例與小工具（純 Python）

常數：`_HERE`、`_DATA`、`_CACHE`

- `load(key: str)` — 
- `compose(p, q)` — (p∘q)(i) = p(q(i))：先 q 後 p。
- `sign(p)` — 
- `cycles(p, keep_fixed=True)` — 
- `cycle_type(p)` — 
- `transposition(a, b, n)` — 
- `act(p, rows)` — 
- `tabloid_key(rows)` — 
- `tabloid_str(key)` — 
- `columns(rows)` — 
- `row_group(rows)` — 
- `col_group(rows)` — 
- `polytabloid(rows)` — v_T = Σ_{q∈C(T)} sgn(q) {qT}，回傳 {tabloid_key: 係數}（略去 0）。
- `act_vec(p, vec)` — 
- `t21(i)` — 
- `specht21(vec)` — 零和向量 x1 t1 + x2 t2 + x3 t3 = a v_a + b v_b：a = x3、b = x2（且 x1 = -a - b）。
- `rep_matrix21(p)` — 
- `gr_mul(a, b)` — 
- `symmetrizers(rows)` — 
- `check()` — 

## `combkit.raney`

raney.py —— G. N. Raney, *Functional composition patterns and power series reversion*,

常數：`NOTE015_SEQ`、`NEYLON_LEMMA1`、`NEYLON_LEMMA2`、`NEYLON_VIEW`、`NEYLON_CONTRACT`

- `rank(s)` — r(σ) = Σ (σ(x) − 1)。
- `head_ranks(s)` — [r(空), r(σ 的前 1 項), …, r(σ)]，也就是 Raney 的「秩路徑」。
- `is_list(s, n: int)` — s 是否為 n 字列（Rosenbloom 判別法的推廣）：r = −n，真開頭的秩都 > −n。
- `is_word(s)` — 
- `is_list_recursive(s, n: int)` — 直接照定義：空字串是 0 字列；字 = 0，或 k α_1 … α_k（α_j 是字）；n 字列 = 字接 (n−1) 字列。
- `split_words(s)` — 把字列切成字：每次取最短的、秩為 −1 的開頭（Raney 定理 2.1 證明裡的做法）。
- `word_to_tree(s)` — 字 → 樹：(arity, (子樹, …))；葉子是 (0, ())。
- `tree_to_word(tree)` — 
- `composition(s, K: int | None=None)` — (n; a_1, …, a_K)：n = −r(σ)，a_i = 符號 i 的個數。
- `a0_of(n: int, a)` — 引數（符號 0）的個數 a_0 = n + Σ (i − 1) a_i。
- `length_of(n: int, a)` — 字串長度 m = n + Σ i a_i。
- `multinomial(*parts)` — M(a_0, a_1, …) = (Σ a_i)! / Π a_i!。
- `strings_with(n: int, a)` — 所有組成為 (n; a) 的字串（字典序）。
- `lists_with(n: int, a)` — 
- `L_formula(n: int, a)` — Raney 定理 2.2：m·L(n; a) = n·M(a_0, a_1, …)。
- `L_brute(n: int, a)` — 
- `cyclic_variant(s, k: int)` — σ g_k：(σ g_k)(x) = σ(x + k mod m)，也就是從第 k 項開始讀一圈。
- `list_shifts(s)` — 所有使 σ g_k 成為 n 字列的 k（n = −r(σ)）。
- `raney_alpha(s)` — Raney 證明定理 2.1 的第一步：在所有循環變形的所有開頭裡，取秩最大、同秩中最長的 α。
- `raney_proof_trace(s)` — 照 Raney 的證明走一遍：α、σ_1、σ_1 = α_1 … α_n、n 個循環 σ_i，以及它們對應的 k。
- `split_head(s, m: int)` — (m+n) 字列唯一的「m 字列開頭」：回傳 (前 m 個字, 其餘)。
- `sub_sequences(a)` — 
- `thm23_rhs(m: int, n: int, a)` — 
- `thm24_rhs(k: int, a)` — 
- `to_chu_path(s, v_vec)` — Raney 字串 → Chu 講義（counting.py 第 4 節）的路徑字母：倒過來讀，0 → LEAF(=0)，符號 v_i → i。
- `from_chu_path(path, v_vec)` — 
- `chu_heights(s)` — Chu 講義路徑的高度（倒過來讀、每步 1 − j）。等於「後綴的秩」取負號。
- `partition_to_word(blocks, N: int)` — Chu 的不交叉分法 → Raney 的字（「固定一個點」的分解，Chu 講義第 4 節）。
- `word_to_partition(s, N: int)` — partition_to_word 的反函數。
- `gessel_suffix_code(trees)` — Gessel §4.5 的 suffix code：c(T) = c(T_1)…c(T_j) j（先寫子樹、最後寫根的小孩數）。
- `prefix_code(trees)` — Raney 的前序碼（n 字列）。
- `a_from_chu(n_vec, v_vec)` — Chu 的 (n⃗, v⃗) → Raney 的 (a_1, …, a_K)，K = max v_i。
- `ps_mul(f, g, N: int)` — 
- `ps_pow(f, m: int, N: int)` — 
- `ps_compose(phi, w, N: int)` — φ(w)，w 的常數項為 0。
- `solve_w(phi, N: int)` — Raney 式 (5.3)：w = x·Σ a_n w^n 的唯一解（逐次代入）。
- `lagrange_coeff(phi, n: int, t: int=1)` — Lagrange（–Bürmann）：[x^n] w^t = (t/n) [x^{n−t}] φ^n（n ≥ 1）。t = 1 就是 Raney 式 (5.5)。
- `exp_series(c, N: int)` — e^{c x} 的係數。
- `lstar_coeffs(K: int, max_size: int)` — L*(p) = L(1; p)，p = (p_1, …, p_K)，只取 Σ i p_i ≤ max_size。
- `mv_mul(f: dict, g: dict, max_size: int)` — 
- `mv_pow(f: dict, n: int, K: int, max_size: int)` — 
- `a_table(phi, M: int, N: int)` — a(m, n) = [x^n] φ^m，0 ≤ m ≤ M、0 ≤ n ≤ N。
- `b_from_a(phi, m: int, n: int)` — Raney 式 (7.2)：b(m, n) = m/(m+n)·a(m+n, n)，b(0, 0) = 1。
- `c_from_b(phi, alpha, k: int)` — Raney 式 (7.5)：c(α, k) = Σ_m α^m b(m, k−m)/m!。
- `gould_G(alpha, n: int, beta, gamma)` — Raney 式 (7.7)：G(α, 0; β, γ) = 1，G(α, n; β, γ) = α/n!·Π_{m=1}^{n−1} (α + βn − γm)。
- `gould_phi(beta, gamma, N: int)` — Raney 式 (7.9)：φ(x) = γ x e^{βx} / (e^{γx} − 1)（γ = 0 時是 e^{βx}）。
- `trinomial_coeff(n: int, k: int)` — Raney 式 (6.4)：w = 1 + x w^n 的 x^k 係數 = 1/(1+(n−1)k)·C(nk, k)。
- `kelly_P(n: int, r: int)` — Problem 4983（Klamkin–Shepp，Kelly 解）：n 個因子、每次 r+1 個相乘的非結合乘積個數。
- `kelly_P_brute(n: int, r: int)` — 直接數：因子 a_1 … a_n，每一對括號恰好包 r+1 個項。
- `polygon_dissections_brute(sides: int, cell: int)` — 凸 sides 邊形用不交叉的對角線切成全是 cell 邊形的方法數（暴力：選對角線集合）。
- `heights(seq)` — [S_0, S_1, …, S_M]，S_0 = 0。
- `reading(seq, i: int)` — 從第 i 點開始讀一圈：x_{i+1}, …, x_{i+M}。
- `positive_count(seq)` — 出發後高度 > 0 的點數。
- `is_good_reading(seq)` — 
- `good_starts(seq)` — 所有好讀法的起點 i。
- `last_minimum(seq)` — S_1..S_M 中最後一個最小值的位置 x（1 起算）。從第 x 點開始讀就是好讀法（和為 1 時）。
- `positive_count_order(seq)` — 加強版的排序法：1..M 依 (S_k, −k) 由小到大。排第 r 位的起點有 M − r + 1 個正的點。
- `periodic_heights(seq, periods: int)` — 重複 periods 個週期的高度 [S_0, …, S_{periods·M}]。
- `stack_ops_to_steps(ops: str)` — 進棧 'P' → +1、出棧 'O' → −1。
- `stack_sequences(n: int)` — 所有合法的進出棧操作（n 次進、n 次出、出棧時棧不空），字典序。
- `pop_order(ops: str)` — 操作序列 → 出棧順序（進棧順序 1, 2, …）。
- `draws_left(cards)` — 摸牌遊戲：一開始能摸 1 張，摸到 w 元的牌變化 w − 1。回傳 [1, 摸完第 1 張後, …]。
- `deck_ok(cards)` — 前 m 張牌（勝利牌在最底下，不列入）能否摸到勝利牌：每張之後都還能再摸。
- `card_game_brute(w, m: int)` — 所有合格的牌序（牌有標號）：特殊牌 S1..Sn（w_i），無用牌 U1..U(m−n)。回傳標號 tuple 的串列。
- `card_game_formula(w, m: int)` — m!/(m − n + 1)，n = w_i ≥ 1 的張數。
- `sigma(seq)` — 好讀法的個數 σ(x)（整數、分數、浮點數都可以）。
- `visible_points(seq)` — S_0..S_{M−1} 中比後面每一點都低的點 i（S_i < S_k，i < k ≤ M），也就是從右邊照得到的點。
- `sigma_fast(seq)` — 和 > 0 時 O(M)：先轉到最後一個最小值（一定是好讀法），再數照得到的點。
- `suffix_minima(seq)` — 原文的 S(x) = {min_{j≤i≤M} S_i : 1 ≤ j ≤ M}；出發後高度都 > 0 時 #S(x) = σ(x)。
- `sigma_bounds(seq)` — 整數序列、和 > 0：⌈S_M / m⌉ ≤ σ ≤ S_M，m = max x_i（原文性質 5）。
- `contract_once(seq, j: int)` — 把 x_j、x_{j+1}（1 起算，要求 x_{j+1} ≤ 0）合成一項。
- `contract_all(seq, pick=min)` — 一直合併到每一項都 > 0（序列要出發後高度都 > 0）。pick 從可合併的 j 中選一個；結果與選法無關。
- `good_blocks(seq)` — 在每個好讀法的起點切開（序列要出發後高度都 > 0）。
- `stirling1(n: int)` — 無號第一類 Stirling 數 c(n, k)，k = 0..n。
- `records_sigma_counts(n: int)` — 原文第 3 節：S_1..S_n 是 1..n 的一個排列（n! 種一樣可能）時，σ = k 的排列數，k = 0..n。
- `harmonic(n: int, power: int=1)` — 
- `symmetric_mean_sigma(n: int)` — 【補充】x_i 獨立、同一個對稱的連續分布、只看 S_n > 0：E[σ] = 2n·C(2n, n)/4^n（Sparre Andersen）。
- `mc_mean_sigma(n: int, trials: int, seed: int=0, draw=None)` — x_i 獨立（預設 Uniform[−1, 1]；draw(rng) 可換分布），只留 S_n > 0 的樣本，σ 的平均（蒙地卡羅）。

## `combkit.tikz`

tikz.py —— 用 Python 產生 TikZ 程式碼（純 Python，不需要 manim）

常數：`COLOR`、`FILL`

- `f(x: float)` — 
- `pt(x: float, y: float)` — 
- `bbox(prims)` — 
- `emit(prims, dx: float=0.0, dy: float=0.0)` — 
- `place(prims, cx: float, cy: float)` — 把圖元的外框中心移到 (cx, cy)。
- `node(p, text, opts='', size=(0.12, 0.12))` — 
- `colored_math(chars, parts, wrap=lambda c: c)` — 把連續屬於同一部分的字元包成一組上色（數學模式）。
- `polygon_vertices(m: int, r: float)` — 底邊（第 0 與第 m-1 點）水平放在最下面；第 0 點在左下，順時針到右下的第 m-1 點。
- `tri_prims(m: int, diags, r: float, tree=None, diag_w=1.1, dot_r=0.03)` — 凸 m 邊形的三角剖分；給 tree 時把根三角形、左右子多邊形上色。
- `tree_prims(tree, gap: float, level: float, colored=True, labels=None, node_r=0.05, leaf_s=0.04, edge_w=0.8)` — 滿二元樹，樹根在 (0, 0)。葉子依中序等距排列，內部節點放在它所有葉子的正中間
- `dyck_prims(word: str, unit: float, parts=None, w=1.1, base=True)` — 
- `lattice_prims(word: str, n: int, unit: float, color='cA', colors=None, w=1.1, ny=None)` — 
- `circle_point(i: int, npts: int, r: float)` — 
- `matching_prims(pairs, npts: int, r: float, parts=None, root=False, w=1.1, labels=False)` — 圓周 npts 點（第 0 點在正上方、順時針）的配對；root=True 時第 0 點畫成橘色。
- `paren_math(tree, factors='abcd', colored=True)` — 
- `word_math(word: str, parts, kind: str)` — Dyck 字轉成括號字串或開票順序，逐字依根／左／右上色。
- `picture(lines, opts='')` — 

## `combkit.amoe_forms`

amoe_forms.py —— 變形蟲與熱帶曲線（amoeart）的數學：複代數曲線 f(z, w) = Σ c_ij z^i w^j = 0 的變形蟲

常數：`DATA`、`LINE`、`CONICS`、`CUBICS`、`DIAMOND`、`TROP`、`HARNACK_D`、`HARNACK_T`、`BEZOUT`

- `conic(c)` — 
- `cubic(c)` — 
- `diamond(c)` — 
- `harnack(d=HARNACK_D, t=HARNACK_T)` — c_ij = σ_ij t^{a_ij}，a_ij = −(i² + j² + (d − i − j)²)/2 嚴格凹 → 單模三角剖分，每個內部格點一個洞。
- `patchwork(a, t, signs=None)` — 
- `amoeba_points(f, box, n=400000, seed=0)` — 
- `amoeba_counts(f, box, W, H, n=400000, seed=0, P=None)` — 
- `line_bounds(x)` — 
- `coamoeba_points(f, n=400000, seed=0, rmax=6.0)` — 
- `ronkin(f, x, y, m=512)` — N_f(x, y) = (1/4π²) ∫∫ log|f(e^{x+iθ}, e^{y+iφ})| dθ dφ。對 φ 用 Jensen：log|a_lead(z)| + Σ log max(e^y, |w_k|) + lo·y。
- `ronkin_grid(f, xs, ys, m=512)` — 整張格點的 Ronkin 函數（回傳 (len(ys), len(xs))）：對每個 x，w 的根只算一次（和 y 無關），再對所有 y 用 Jensen。
- `ronkin_direct(f, x, y, m=400)` — 第二種算法：兩個角度都用梯形法直接平均 log|f|。
- `newton(f)` — 
- `lattice_points(V)` — 
- `polygon_area2(V)` — 
- `subdivision(a, tol=1e-09)` — 上凸包的面（共面的三角形合併）。回傳 cells = [(格點 list（逆時針）, 對偶頂點 (x, y))]。
- `tropical_curve(a)` — 回傳 (vertices, segments, rays)：segments = [(p, q, 權重, 細分的邊 (u, v))]，rays = [(p, 方向（整數）, 權重, 邊)]。
- `tropical_eval(a, X, Y)` — 
- `balanced(a, tol=1e-07)` — 每個頂點的平衡條件：權重 × 原始方向向量的和 = 0。
- `degree_rays(a)` — 射線的權重和方向統計（d 次曲線：方向 (−1, 0)、(0, −1)、(1, 1) 各 d）。
- `spine(f, orders_points, m=512)` — orders_points = {α: 補集分量裡的一點}；c_α = N_f(p) − ⟨α, p⟩。回傳 c（dict），spine = tropical_curve(c)。
- `ronkin_grad(f, x, y, h=0.0001, m=512)` — 
- `stable_intersection(A, B, R=60.0)` — 兩條熱帶曲線的橫截交點（假設一般位置）：重數 = w₁ w₂ |det(原始方向₁, 原始方向₂)|。
- `sage_input(path)` — 
- `check()` — 

## `combkit.apostol_forms`

apostol_forms.py —— apostolart（Apostol《Mathematical Analysis》2e 第 2 章「集合論的基本概念」）10 張平面作品的數學。純 Python，附 check()。

常數：`SAGE_JSON`、`HF_N`、`KUR`、`MIRROR_A`、`VENN5`、`HASSE_ANG`、`HASSE_LEN`、`SACKS_N`、`LAYER_P`、`ALG_H`、`LOOM_N`、`LOOM_K`

- `ack_decode(n)` — 
- `ack_encode(s)` — 
- `ack_elems(n)` — 
- `ack_depth(n)` — 
- `kur_code(a, b)` — 
- `set_partitions(n)` — restricted growth string：a_1 = 0、a_{i+1} ≤ max(a_1..a_i) + 1。依區塊數、再依字典序排。
- `equiv_matrix(rgs)` — 
- `maps(n=3, m=3)` — 
- `mirror_points(a)` — y = x³ − a x 與 x = y³ − a y 的實交點。相減得 (x − y)(x² + xy + y² − a + 1) = 0，相加得 (x + y)(x² − xy + y² − a − 1) = 0：
- `venn5_codes(X, Y, P=None)` — 
- `venn5_ellipse(k, m=240, P=None)` — 
- `venn5_regions(N=900, L=2.4)` — 每個 5 位元碼（0 = 外面）的像素數與連通塊數（連通塊數隨解析度變，只供參考）。
- `hasse6()` — 
- `spf(n)` — 
- `sacks(n)` — 
- `layers(N=SACKS_N, ps=LAYER_P)` — A_k = {p_k 的倍數} ∩ [2, N]，B_k = A_k − (A_1 ∪ … ∪ A_{k−1})；最後一層是其餘（最小質因數 > p_last）。
- `polys_of_height(h)` — 係數由低到高 (a_0, …, a_n)，次數 n ≥ 1、a_n ≠ 0、n + Σ|a_k| = h。先把 h − n 拆成 n + 1 個非負整數，再配正負號。
- `alg_roots(H=ALG_H)` — 回傳 (根的複數陣列, 高度陣列)；同一個數在不同多項式重複出現時都保留（畫的時候低的高度畫在上面）。
- `new_real_counts(H=7)` — 
- `sqrt_digits(k, n=LOOM_N)` — 
- `loom_rows(n=LOOM_N)` — 
- `loom_y(rows)` — 
- `snake(m, n)` — 
- `snake_inv(k)` — 
- `sage_values()` — 和 sage_check/apostol_forms_sage.py 同樣的數字，由本模組算。
- `check()` — 

## `combkit.at_appendix`

at_appendix.py —— Hatcher《Algebraic Topology》附錄（Appendix，書 pp. 519–539）的數學（純 Python＋numpy，不 import manim）

常數：`TAU`、`TA6_EXAMPLES`、`DOMINATION`、`SIERPINSKI`、`PSEUDO_CIRCLE`、`DISCRETE2`、`POINT`

- `htex(Gs)` — 
- `line_cells_met(a, b)` — [a, b] 碰到的 0 胞腔 n（a ≤ n ≤ b）與 1 胞腔 (n, n+1)（a − 1 < n < b）。
- `line_cells_sampled(a, b, step=Fr(1, 64))` — 第二種算法：在 [a, b] 上取樣（含兩端），每個樣本點 x：整數 → 0 胞腔 x，否則 → 1 胞腔 ⌊x⌋。
- `line_subcomplex(a, b)` — 
- `earring_point(k: int)` — 
- `earring_dist(k: int)` — 
- `earring_swallowed(rho)` — C_k ⊂ B(0, rho) ⟺ 2/k < rho；回傳最小的 k。
- `wedge_preimages(k_max: int=6)` — ⋁S¹_k（每個圓一個 1 胞腔、共用一個 0 胞腔）：{p_k} 在 Φ_j 下的原像（p_k 是第 k 瓣的中點 s = 0）。
- **class `DiskCW`** — D² 的胞腔結構：0 胞腔在 ∂D² 的角度 zeros（遞增、[0, 2π)），1 胞腔 i ＝ 角度 (zeros[i], zeros[i+1]) 的開弧，2 胞腔＝開圓盤。
  - `.arc_len(i)` — 
  - `.arc_of(phi, tol=1e-12)` — 角度 φ 在哪個 1 胞腔（回傳 i）；是 0 胞腔時回傳 ("z", j)。
  - `.s_of(i, phi)` — 
  - `.phi_of(i, s)` — 
  - `.in_boundary_N(phi, A, eps)` — 
  - `.in_N(q, A, eps)` — 
  - `.collar_formula(q, arcs, eps)` — A = 幾段閉弧（子複形）時的顯式公式：角度在 [θ_a − δ_左, θ_b + δ_右]（δ = ε₁·相鄰弧長/2；端點開）、
- `pa4_schedule(m: int=0, top: int=3)` — PA.4：x ∈ X^m − X^{m−1}；n 維（n > m）的那一層在 t ∈ [1/2ⁿ, 1/2ⁿ⁻¹] 徑向壓到 N^{n−1}_ε(x)。
- `pa4_retract(q, t, eps=(0.3, 0.3))` — DiskCW((0, π)) 的 0 胞腔 x = (1, 0) 的 N_ε(x)：t ∈ [1/4, 1/2] 徑向推到邊界（2 維那層），t ∈ [1/2, 1] 沿弧縮到 x（1 維那層）。
- `grid_points(n: int=41)` — 
- `dowker_witness(a, b, J: int=5)` — p. 524：t_j = max(j, ⌊1/b_j⌋) + 1（> max(j, 1/b_j)）、k = ⌊1/a_t⌋ + 1（> 1/a_t），點 (1/t_k, 1/t_k) ∈ I_t × I_k。
- `dowker_cell_count(seqs, J: int=6)` — seqs：幾個序列（函式 j ↦ s_j）；P = {(1/s_j, 1/s_j) ∈ I_s × I_j}。回傳每個閉胞腔 I_s × I_j 裡 P 的點數（只看列出的序列與 j ≤ J）。
- `square_meets_circle(x0, y0, h)` — 閉方塊 [x0, x0+h]×[y0, y0+h] 與單位圓相交 ⟺ 到原點的最小距離² ≤ 1 ≤ 最大距離²（精確）。
- `dyadic_cells(levels: int=3, R: int=2)` — 
- `dyadic_cells_bottom_up(levels: int=3, R: int=2)` — 
- `cone_embed(theta, t, deg: int=2)` — CA.10：x = e^{iθ} ∈ S¹ = ∂D²，f(x) = x^deg ∈ A = S¹ ⊂ ℝ²；線段點 ((1−t)x, t·f(x), t) ∈ ℝ²×ℝ²×ℝ。
- `cone_unembed(p, deg: int=2)` — 反過來（0 < t < 1）：t 是最後一個座標、x = u/(1−t)；回傳 (θ, t)，並檢查 w = t·f(x)。
- `cone_project(p, c: float=0.45, H: float=1.6)` — ℝ⁵ → ℝ³ 的投影（畫圖用）：(u + c·w, H·t)。
- `cone_min_gap(deg: int=2, n: int=24, ts=(0.25, 0.5, 0.75))` — ℝ⁵ 裡：不同 θ（t < 1）的點的最小距離；投影到 ℝ³ 後的最小距離（會變成 0 附近＝交叉）。
- `cone_crossing(t: float=0.75, c: float=0.45)` — deg = 2 的投影交叉點：同一高度 t 上 g(z) = (1−t)z + c·t·z² 在 z ≠ w 時相等 ⟺ z + w = −(1−t)/(ct)，
- `collapse_map(theta, c, w)` — CA.9 的 f_i（M = S¹，球 B_i ＝ 弧 (c−w, c+w)）：B_i 同胚地映到 S¹ − {−1}，弧外 ↦ −1。
- `circle_embedding(theta, arcs=((0.0, 2.2), (math.pi, 2.2)))` — 
- `stable_rank(maps, N: int=12)` — 週期重複 maps（整數矩陣，從右往左作用：G_0 → G_1 → …）合成 N 個之後的秩（正向極限 ⊗ ℚ 的秩）。
- `telescope_chain()` — PA.11：T(ir, ir, …) ≃ T(r, i, r, i, …) ≃ T(i, r, i, r, …) ≃ T(ri, ri, …) ≃ Y：四個望遠鏡的 H_1 秩（正向極限）。
- **class `FiniteSpace`** — 有限空間：points（可雜湊的標籤）、minimal[p] = U_p（含 p 的最小開集）。開集＝每個點的 U_p 都在裡面的集合。
  - `.from_subbasis(cls, points, sub, name='')` — 
  - `.is_open(A)` — 
  - `.opens()` — 
  - `.leq(x, y)` — 特殊化序：x ≤ y ⟺ y ∈ U_x（開集＝上集）。
- `is_continuous(f: dict, Y: FiniteSpace, X: FiniteSpace)` — f: Y → X（dict）連續 ⟺ f(U_y) ⊆ U_{f(y)}。
- `continuous_maps(Y: FiniteSpace, X: FiniteSpace)` — 
- `continuous_maps_preimage(Y: FiniteSpace, X: FiniteSpace)` — 第二種算法：開集的原像是開集（全部開集都檢查）。
- `product(Y: FiniteSpace, Z: FiniteSpace)` — 
- `compact_open(Y: FiniteSpace, X: FiniteSpace)` — C(Y, X) 的緊緻開拓樸：子基 M(K, U) = {f : f(K) ⊆ U}，K ⊆ Y（有限集都緊緻）、U 開。點＝ f 的值元組（依 Y.points 的順序）。
- `pointwise_space(Y: FiniteSpace, X: FiniteSpace)` — 第二種算法：連續映射的逐點序 f ≤ g ⟺ 每個 y 都 f(y) ≤ g(y)；開集＝上集（U_f = {g : g ≥ f}）。
- `same_space(A: FiniteSpace, B: FiniteSpace)` — 
- `exp_law(X: FiniteSpace, Y: FiniteSpace, Z: FiniteSpace)` — PA.14 (b)(c)：f: Y×Z → X ↦ f̂: Z → X^Y，f̂(z)(y) = f(y, z)。回傳兩邊的個數、雙射與否、（兩邊都取緊緻開拓樸時）同胚與否。
- `path_boxes(f, L: float, eps: float, n: int=None)` — PA.13（X = ℝ、Y = I）：K_i = [i/n, (i+1)/n]，U_i = (f(c_i) − ε/2, f(c_i) + ε/2)，c_i 中點；n 取使 L/(2n) < ε/3 的最小值（L：Lipschitz 常數）。
- `in_boxes(g, boxes, m: int=201)` — 
- `sup_dist(f, g, m: int=4001)` — 
- `in_Y(x, t)` — 
- `in_O(x, t)` — 
- `strom_witness(n: int)` — (0, 0) ∈ O，但距離 √5/(3n) < 1/n 的 (1/(3n), 2/(3n)) 在 Y 裡、不在 O 裡 ⇒ O 在 Y 裡不開。
- `closure_witness(n: int)` — (1/n, 1) ∈ Y、距 (0, 1) 為 1/n，而 (0, 1) ∉ Y ⇒ Y 在 X×I 裡不閉 ⇒ 不是收縮核（Hausdorff 空間的收縮核是閉的）。
- `O_relatively_open(n: int=12)` — 格點核對：O ∩ (A×I) 的每一點 (x, t)（x > 0）有一個 A×I 裡的小鄰域留在 O 裡（半徑 (x − t)/2 或 x/2）；O ∩ (X×0) = X×0。
- `cyl_retract(u, s)` — 映射柱 M_f 的座標 (x, u)（u ∈ [0, 1]，X 在 u = 1、Y 在 u = 0）：(u, s) ↦ AC.radial_retract_exact(u, s)（從 (0, 2) 徑向投影，限制在 u ≥ 0）。
- `cyl_retract_numeric(u, s)` — 
- `monotone(k: int, n: int)` — Δ[n]（= Δ(Δⁿ)）的 k 單形：非遞減序列 (a_0 ≤ … ≤ a_k)，a_i ∈ {0..n}。
- `product_simplices(p: int, q: int, k: int)` — Δ[p]×Δ[q] 的非退化 k 單形：(a, b) 使相鄰的 (a_i, b_i) 全都不同（g* 只對每個因子作用，退化＝某個 s_i 同時重複）。
- `chains_in_grid(p: int, q: int, k: int)` — 第二種算法：[p]×[q]（積序）裡長 k+1 的嚴格遞增鏈個數（動態規劃）。
- `nondeg_counts(p: int, q: int)` — 
- `ez_factor(simplex)` — PA.19（Eilenberg–Zilber）：k 單形（頂點序列，可有相鄰重複）＝ g*(τ)：τ = 去掉相鄰重複的序列、g：[k] → [j] 是滿射（非遞減）。
- `ez_count(p: int, q: int, k: int)` — (Σ_j N_j·C(k, j), C(p+k+1, k+1)·C(q+k+1, k+1))：每個 k 單形唯一地是 g*(τ)，[k] → [j] 的非遞減滿射有 C(k, j) 個。
- `rotation_triangle()` — p. 534：Δ² 的三條邊以 1/3 旋轉黏起來（[v0,v1] → [v1,v2] → [v2,v0]，邊字 aaa）。
- `x1_cover_cells(n_sheets: int, base: AC.Cells)` — 習題 X1：覆疊 X̃ → X 的胞腔＝每個胞腔的 n 個提升。
- `screen_numbers()` — 
- `check()` — 

## `combkit.at_cells`

at_cells.py —— Hatcher《Algebraic Topology》第 0 章的數學（純 Python＋numpy，不 import manim）

常數：`PI`、`TAU`、`TWO_HOLE`、`THETA`、`EIGHT`、`GLASSES`、`PENTA`、`K4`、`LETTER_STROKES`、`LETTER_W`、`LETTER_HOLES_BOOK`、`A001_SAMPLE`、`JOIN_X`、`JOIN_Y`、`CUBE_VERTS`、`CUBE_EDGES`、`OCTA_VERTS`、`OCTA_FACES`、`TETRA_VERTS`、`TETRA_FACES`

- **class `Cells`** — 有限 CW 複形各維的胞腔數 (c0, c1, …)；運算照胞腔結構的多項式公式。
  - `.of(cls, seq)` — 
  - `.dim()` — 
  - `.total()` — 
  - `.chi()` — 
  - `.chi_tex()` — 交錯和的字串（略去 0）：(29, 51, 23) → "29-51+23"；(1, 0, 1) → "1+1"。
  - `.shift(k: int=1)` — 乘上 t^k（每個胞腔升 k 維）。
  - `.wedge(o: 'Cells')` — 
  - `.quotient(A: 'Cells')` — 
  - `.suspension()` — 
  - `.cone()` — 
  - `.reduced_suspension()` — 
  - `.join(o: 'Cells')` — 
  - `.smash(o: 'Cells')` — 
- `point()` — 
- `interval()` — 
- `sphere(n: int)` — Sⁿ = e⁰ ∪ eⁿ（例 0.3）；S⁰ 是兩點。
- `sphere2(n: int)` — Sⁿ 的另一種結構：每維兩個胞腔（Sᵏ 由赤道 Sᵏ⁻¹ 黏兩個 k 維胞腔，p. 7）。
- `disk(n: int)` — Dⁿ = Sⁿ⁻¹（最少胞腔）∪ eⁿ。
- `rp(n: int)` — 
- `cp(n: int)` — 
- `surface(g: int)` — 
- `nonorientable(h: int)` — 
- `bouquet(circles: int=0, spheres: int=0)` — 
- `torus_with_disks(n: int)` — 例 0.9 的 X：0 胞腔＝經線與 n 個經圓盤的交點；1 胞腔＝經線的 n 段＋n 個圓盤的邊界；2 胞腔＝環面的 n 塊＋n 個圓盤內部。
- `necklace(n: int)` — 例 0.9 的 Y：n 顆球，各與左右相切（n 個切點；每顆球一條連接兩切點的弧＋其餘一塊 2 胞腔）。
- `bead_string(n: int)` — 例 0.9 的 Z：一串 n 顆珠子（n−1 個切點）＋一條繩子連接兩端（繩子 2 個端點、1 條邊）；每顆球一條弧＋一塊 2 胞腔。
- `house_two_rooms()` — 
- `two_hole_disk()` — 兩洞圓盤：外圓、兩個洞的圓各 1 點 1 邊，兩條切口（外圓的點連到兩個洞），切開後剩一塊圓盤。
- `mobius_band()` — 
- `annulus()` — 
- `parse_word(word)` — 
- `letter_tex(x: str)` — 字母的 TeX：a → a、a1 → a_{1}、c12 → c_{12}。
- `word_tex(word)` — 
- `word_str(word)` — 
- `surface_word(g: int)` — 
- `nonorientable_word(h: int)` — 
- `vertex_classes(word, method: str='uf')` — 多邊形的角（頂點）黏合後的類。method="uf"：每對同字母的邊把尾黏尾、頭黏頭（聯集–查找）；
- `polygon_surface(word)` — 把多邊形依邊字黏起來：V（頂點類數）、E（字母數）、F = 1、χ、可定向性、邊界圓數、虧格與名稱。
- **class `Graph`** — 有限圖（可有圈與重邊）：頂點 0..n−1、邊 (a, b)。pos 是畫圖用的座標（可省略）。
  - `.V()` — 
  - `.E()` — 
  - `.chi()` — 
  - `.components()` — 
  - `.circles()` — E − V + 分支數（圈秩）：壓掉生成樹之後剩下的圓數。
  - `.spanning_tree(method: str='bfs')` — 生成樹（不連通就是生成森林）的邊編號。bfs：從 0 號頂點廣度優先；kruskal：邊依長度（沒有座標就依編號倒序）加入。
  - `.collapse(tree)` — 把 tree 的邊壓成點（逐條收縮）：回傳（剩下的頂點數, 變成圈的邊數）。
- `letter_graph(ch: str)` — 細字母當成圖：筆畫的端點是頂點、筆畫是邊。
- `nearest_on_strokes(strokes, x)` — 
- `retract(strokes, x, t: float)` — f_t(x) = (1−t)x + tπ(x)：沿到細字母的最近點線段等速滑進去。
- `letter_fibres(strokes, w: float=LETTER_W, spacing: float=0.11)` — 粗字母（到細字母距離 ≤ w 的點）外緣的樣本點 B 與終點 P = π(B)：只留在外緣上（距離 = w）且最近點唯一的點，
- `two_hole_fibres(kind: str, n_outer: int=96, n_hole: int=32)` — 同一個兩洞圓盤沿纖維（直線段）縮到 θ 圖、8 字或眼鏡（p. 2）。外框依八個錨點分段、各段按弧長比例對到圖的外圍路徑
- `A002_F0(s)` — 
- `A002_F1(s)` — 
- `line_homotopy(f0, f1)` — f_t = (1−t)f_0 + t f_1；f_0、f_1 端點相同時是相對 {0, 1} 的同倫。
- `torus_point(u, v, R=1.6, r=0.6)` — 
- `torus_normal(u, v)` — 
- `sphere_point(u, v, r=1.0)` — u 經度、v 緯度（−π/2 … π/2）。外法向量就是 sphere_point(u, v, 1)。
- `mobius_point(u, v, R=1.6)` — Möbius 帶：u ∈ [0, 2π]，v ∈ [−w, w]；(0, v) 與 (2π, −v) 是同一點。中心圓 v = 0。
- `cylinder_point(u, z, r=1.0)` — 
- `roll_point(u, v, s, R=1.4, r=0.55, L=4.0)` — 正方形 → 圓柱 → 環面。u, v ∈ [−π, π]；s ∈ [0, 1]：邊長 L 的正方形沿 v 方向捲成半徑 r 的圓柱（v = ±π 的兩條邊 a 黏起來）；
- `surface_normal(f, u, v, eps=0.0001)` — 參數曲面 f(u, v) 的單位法向量 ∂u f × ∂v f（中心差分）。
- `disk_to_sphere(rho, phi, s, L=1.0)` — D²（半徑 L）往下包住一顆球：s = 0 是 z = 0 的平圓盤；s ∈ (0, 1] 是半徑 L/(sπ) 的球上、角半徑 sπ 的帽子
- `disk_to_sphere_normal(rho, phi, s, L=1.0)` — 
- `cp_normalize(v)` — Cⁿ⁺¹ − 0 的向量 → 同一條複直線上、在 D^{2n}_+ = {(w, √(1−|w|²))} 裡的代表（最後座標非零時唯一，例 0.6）。
- `join_point(x, y, t)` — X*Y 的點 (1−t)·X(x) + t·Y(y)：x, y, t ∈ [0, 1]（書上寫成 t₁x + t₂y）。
- `cube_point(x, y, t)` — 
- `cube_to_tetra(x, y, t, s)` — s = 0 立方體 I×I×I，s = 1 四面體 I*I（底面 t = 0 壓成 X、頂面 t = 1 壓成 Y；p. 9 的圖）。
- `join_simplex_counts(n: int)` — n 個 S⁰ 的聯：k 維單形的個數 C(n, k+1)·2^{k+1}（每個座標軸最多選一端）。
- `radial_retract(x, s)` — 從 (0, 2) ∈ Dⁿ×R 徑向投影：Dⁿ×I → Dⁿ×{0} ∪ ∂Dⁿ×I。回傳 (x', s')。
- `radial_retract_exact(x: Fraction, s: Fraction)` — n = 1 的精確版（Fraction）。
- `radial_retract_numeric(x, s, iters: int=80)` — 第二種算法：沿射線 (0, 2) + λ((x, s) − (0, 2))（λ ≥ 1）二分法找第一次離開 {|y| < 1, h > 0} 的點。
- `skeleton_interval(n: int)` — Prop 0.16 的證明：n 維胞腔在 t ∈ [1/2^{n+1}, 1/2^n] 這段時間壓下去。
- `attach_map(k: int, theta, slide: float=0.0)` — ∂D² = S¹ → S¹，e^{iθ} ↦ e^{i(kθ + slide)}；slide 連續變動就是黏貼映射的同倫（次數不變）。
- `degree_unwrap(k: int, slide: float=0.0, n: int=721)` — 
- `degree_count(k: int, slide: float=0.0, target: float=0.731, n: int=2001)` — 第二種算法：數像曲線穿過射線 arg = target 的次數（逆時針 +1、順時針 −1），不用展開角度。
- `slide_angles(n: int, t: float, target: float=PI / 2)` — 例 0.12：n 個黏貼點從均分的位置沿圓滑到同一點 target（t = 0 → 1）。
- `ex1_retract(p, t: float)` — 習題 1：環面 = [−1, 1]² 對邊黏起來；去掉中心一點後沿射線推到邊界（‖·‖∞ = 1，即 S¹∨S¹）。
- `ex2_retract(x, t: float)` — 習題 2：Rⁿ − {0} → Sⁿ⁻¹，f_t(x) = (1−t)x + t·x/|x|。
- `sphere_vef(v: int, f: int)` — 習題 14：v 個 0 胞腔、e = v + f − 2 個 1 胞腔、f 個 2 胞腔的 S² 胞腔結構。
- `sinf_subcomplexes(N: int)` — 習題 15：S^N（每維兩個胞腔 e^k_±）的所有子複形（暴力列舉：閉 ⟺ 含 e^k 就含所有較低維的胞腔）。
- `join_s1_s1(x, y, t)` — 習題 18：S¹*S¹ → S³ ⊂ C²，(x, y, t) ↦ (cos(πt/2)·x, sin(πt/2)·y)（x, y 是單位複數）。
- `join_s1_s1_inverse(z)` — 
- `ex29_path(x, t, f0, F)` — 習題 29：A = ∂Dⁿ、X = Dⁿ（只黏一個胞腔）時，Prop 0.16 給的延拓 F̃(x, t) = (f₀ ∪ F)(r(x, t))：
- `sn_si(n: int, i: int)` — Sⁿ/Sⁱ（每維兩個胞腔的結構，Sⁱ 是子複形）與 Sⁿ ∨ Sⁱ⁺¹（最少胞腔）的胞腔數。
- `screen_numbers()` — A001–A008 畫面上的每一個數字（場景的 check_math() 只 assert 自己用到的那些）。
- `check()` — 

## `combkit.at_cohomology`

at_cohomology.py —— Hatcher《Algebraic Topology》第 3 章（上同調；正文 3.0–3.3）的數學（純 Python＋numpy＋sympy，不 import manim）

常數：`ZG`、`O`、`UCT_TOY`、`X1_V`、`X1_E`、`X1_PSI`、`TRIANGLE_VALUES`、`CIRCLE3`、`SPHERE4`、`E8`、`HYPERBOLIC`、`FORMS`

- `primary(G)` — (rank, 撓) → (rank, 質數冪排序)：ℤ_6 → (0, (2, 3))。比較兩個群用這個。
- `canon(G)` — 不變因子形式（d_1 | d_2 | …）：(0, (2, 3)) → (0, (6,))。
- `same(G, H)` — 
- `gsum(*Gs)` — 
- `gtex(G)` — 
- `htex(Gs)` — 
- `qtex(dims, F='\\mathbb{Q}')` — 體係數的元組：[1, 0, 1] → (ℚ,0,ℚ)。
- `hom_group(H, m: int=0)` — Hom(H, ℤ)（m = 0）或 Hom(H, ℤ_m)。
- `ext_group(H, m: int=0)` — 三條規則：Ext(H⊕H') = Ext ⊕ Ext；Ext(自由) = 0；Ext(ℤ_n, G) = G/nG（ℤ/nℤ = ℤ_n；ℤ_m/nℤ_m = ℤ_gcd）。
- `ext_resolution(R, m: int=0)` — H = coker(R: ℤ^a → ℤ^b)（自由分解 0 → ℤ^a → ℤ^b → H → 0）。Ext(H, G) = coker(Rᵀ: Hom(ℤ^b, G) → Hom(ℤ^a, G))。
- `hom_resolution(R, m: int=0)` — Hom(H, G) = ker(Rᵀ: G^b → G^a)。
- `cohomology(C, m: int=0)` — 直接算 H^n(C; G)，G = ℤ（m = 0）或 ℤ_m：ker δ_n / Im δ_{n−1}（δ_n 的 Smith 座標：ker ≅ ⊕ℤ_gcd(d_i, m) ⊕ ℤ_m^{c−r}）。不用同調、不用 UCT。
- `cochain_complex(C)` — 上鏈複形倒過來當鏈複形：D_k = C^{top−k}，D 的 ∂_k = δ_{top−k} = ∂_{top−k+1}ᵀ。
- `cohomology_rev(C)` — 第二種直接算法（ℤ 係數）：H^n(C) = H_{top−n}(倒過來的上鏈複形)。
- `uct(C, m: int=0)` — 萬有係數定理 T3.2：H^n(C; G) ≅ Hom(H_n(C), G) ⊕ Ext(H_{n−1}(C), G)（H_* 用 AH 的 Smith 標準形）。
- `cohomology_Fp(C, p: int)` — 𝔽_p 係數的維數：dim H^n = c_n − rk δ_n − rk δ_{n−1}（rk δ = rk ∂ᵀ，mod p 高斯消去）。
- `cohomology_Q(C)` — 
- `ext_z4_resolution(N: int=6)` — 3.1 習題 3：ℤ₂ 的 ℤ₄ 自由分解 … →2 ℤ₄ →2 ℤ₄ → ℤ₂，Hom_{ℤ₄}(−, ℤ₂) 之後每個映射都是 0，Ext^n = ℤ₂。
- `graph_complex(V, E, title='')` — V = [頂點名]，E = [(邊名, 起點, 終點)] → 1 維鏈複形（∂e = 終點 − 起點）。
- `integrate_tree(V, E, psi: dict, tree, root)` — 沿極大樹（邊名的集合）從 root 積分 ψ：φ(root) = 0，沿樹邊 φ(終點) = φ(起點) + ψ(邊)。回傳 (φ, 樹外邊的落差 ψ(e) − (φ(終點) − φ(起點)))。
- `torus_grid(n: int=3)` — n×n 格子的環面（每格沿 (i,j)–(i+1,j+1) 切成兩個三角形；n ≥ 3 是單純複形），頂點 (i, j)。
- `grid_curve_edges(n: int=3, kind: str='h', at: int=0)` — 橫截曲線穿過的邊（頂點對的 frozenset）："h"：y = at + 1/2 的水平圈（穿過 (i,at)–(i,at+1) 的垂直邊與 (i,at)–(i+1,at+1) 的對角線）；
- `grid_curve_cocycle(n: int=3, kind: str='h', at: int=0)` — 
- `grid_loop_cycle(n: int=3, kind: str='h', at: int=0)` — 格子環面上的閉鏈：kind = "h"：y = at 的水平圈（(i,at) → (i+1,at)）；"v"：x = at 的垂直圈。係數依單純複形的邊方向（頂點標號小 → 大）。
- `front(D, n: int, s: int, k: int)` — n 單形 s 的前 k 面 [v_0..v_k] 的編號（一直去掉最後一個頂點）。
- `back(D, n: int, s: int, l: int)` — n 單形 s 的後 l 面 [v_{n−l}..v_n] 的編號（一直去掉第 0 個頂點）。
- `coboundary(D, k: int, phi, m: int=0)` — δφ = φ∂：(δφ)(σ) = Σ (−1)^i φ(d_i σ)。
- `cup(D, phi, k: int, psi, l: int, m: int=0)` — (φ⌣ψ)(σ) = φ(σ|[v_0..v_k])·ψ(σ|[v_k..v_{k+l}])。
- `cap(D, chain, n: int, phi, l: int, m: int=0)` — σ⌢φ = φ(σ|[v_0..v_l])·σ|[v_l..v_n]（chain 是 n 鏈的係數向量，回傳 (n−l) 鏈）。
- `evaluate(phi, chain, m: int=0)` — 
- `chain_boundary(D, n: int, chain, m: int=0)` — 
- `in_lattice(A, v)` — v ∈ A 的行生成的 ℤ 格？（Smith：U A V = D，看 U v）
- `is_coboundary_mod(D, k: int, phi, m: int=0)` — φ ∈ Im(δ_{k−1}) + mℤ^{c_k}？（m = 0：整係數的上邊緣）
- `leibniz_terms(k: int, l: int)` — L3.6 在 [v_0..v_{k+l+1}] 上逐項展開：項 = (正負號, 前面頂點, 後面頂點)。
- `reversal_sign(n: int)` — ε_n = (−1)^{n(n+1)/2}（T3.11：把 n 單形的頂點倒過來的正負號）。
- `rho_chain_map(n: int)` — ρ(σ) = ε_n σ̄（σ̄ 是頂點倒序）是鏈映射：∂ρ(σ) = ρ(∂σ)（形式鏈，σ = [0..n]）。
- `rank_p(A, p: int)` — 
- `nullspace_p(A, p: int)` — 
- `solve_p(A, b, p: int)` — 
- **class `RingF`** — 𝔽_p 上的上同調（Δ-複形 D）：H_k 的代表閉鏈 cycles[k]（可用 reps 指定）、對偶上閉鏈 cocycles[k]（φ_i(z_j) = δ_ij、δφ_i = 0）；
  - `.dim(k: int)` — 
  - `.coords(k: int, phi)` — 
  - `.is_coboundary(k: int, phi)` — 
  - `.cup(phi, k, psi, l)` — 
  - `.product(k: int, l: int, verify: bool=True)` — [i][j] = (φ_i ⌣ φ_j) 的座標（H^{k+l} 的基）；verify：乘積 − Σ 座標·基 是上邊緣（座標法 vs 上邊緣判定）。
  - `.lift(x)` — 
- **class `PolygonComplex`** — 多邊形（字 word = [(字母, ±1)]，第 k 條邊從角 k 到角 k+1，逆時針）錐到中心 w。
  - `.fundamental()` — 
  - `.fundamental_mod2()` — 
  - `.edge_chain(x, c: int=1)` — 
  - `.potential(values: dict, m: int=0)` — 
  - `.arc_cocycle(values: dict, m: int=0)` — 外邊的值 values（字母 → 值）＋徑向邊的值 f(角)（f(c_0) = 0，沿邊 f 增加該邊的值）→ 上閉鏈（E3.7 的弧的穿越數）。
  - `.radial_support(phi)` — 
  - `.tri_support(cochain)` — 
- `surface_word(g: int)` — 
- `nonorientable_word(g: int)` — 
- `surface_polygon(g: int)` — 
- `nonorientable_polygon(g: int)` — 
- `moore_polygon(m: int)` — 
- `surface_classes(g: int)` — M_g 的 H¹ 基 α_1, β_1, …（弧的上閉鏈 φ_i、ψ_i）：[(名稱 TeX, 上閉鏈)]。
- `surface_cup_matrix(g: int)` — ⟨x ⌣ y, [M]⟩，x, y 依序 α_1, β_1, α_2, β_2, …（E3.7：α_i⌣β_j = δ_ij γ = −β_j⌣α_i，其餘 0）。
- `surface_cap(g: int)` — E3.31：[M] ⌢ φ_i、[M] ⌢ ψ_i 的 1 鏈（外邊的組合，TeX）。
- `nonorientable_cup_matrix(g: int)` — 
- `moore_square(m: int)` — E3.9：S¹ ∪_m e²，ℤ_m 係數：φ(e) = 1、φ(e_i) = i；(φ⌣φ)(T_i) = i；α² 在 ΣT_i 上的值 = 0+1+…+(m−1) mod m。
- `simplicial_product(F1: tuple, F2: tuple)` — 兩個單純複形（頂點可排序）的積：每對極大單形 [a_0..a_p] × [b_0..b_q] 切成 C(p+q, p) 個階梯單形（頂點 (a_i, b_j) 依字典序＝階梯順序）。
- `pullback(D, i: int, u: dict, k: int)` — 投影 p_i 的拉回：(p_i^*u)(σ) = u(p_i σ)，p_i σ 退化（頂點重複）時為 0。u = {頂點元組: 值}。
- `product_forms()` — T² = ∂Δ² × ∂Δ²、S²×S² = ∂Δ³ × ∂Δ³ 的杯積（叉積 α_i = p_i^* u）：在基本類上的值。
- `rp_powers(n: int)` — ℝPⁿ 的單純模型（交叉多胞形的對蹠商，AH.cross_polytope(n, "rp")）上，ℤ₂ 係數：α 生成 H¹，α^k ≠ 0（k ≤ n）⇒ ℤ₂[α]/(α^{n+1})。
- `poly_trunc_table(n: int)` — ℤ[α]/(α^{n+1})：α^i·α^j = α^{i+j}（i+j ≤ n）否則 0。回傳 [i][j] = i+j 或 None。
- `alg_mul(x: dict, y: dict, odd: bool)` — 
- **class `Exterior`** — 外代數 Λ[α_1..α_n]（|α_i| 奇）：基＝遞增指標元組；.mul(x, y)、.basis(k)、.rank(k) = C(n, k)。
  - `.basis(k: int)` — 
  - `.rank(k: int)` — 
  - `.mul(x: dict, y: dict)` — 
  - `.gen(i: int)` — 
- `elem_sym(m: int, k: int)` — 
- `james(n: int, m: int)` — P3.22：在 H*((Sⁿ)^m) 裡 q^*x_k = e_k（初等對稱和）；e_i·e_j = c·e_{i+j}，回傳 {(i, j): c}（i + j ≤ m）。
- `james_formula(n: int, i: int, j: int)` — 書上的公式：n 偶：C(i+j, i)；n 奇：i, j 都奇 → 0，否則 C(⌊(i+j)/2⌋, ⌊i/2⌋)。
- `james_power(n: int, m: int)` — x_1^m = c·x_m 的 c（n 偶：m!）：在 H*((Sⁿ)^m) 裡直接展開 (Σα_i)^m。
- `divided_power(i: int, j: int)` — 
- `divided_power_check(N: int=8)` — Γ[x] ⊂ ℚ[x]：x_i = x^i/i!，x_i·x_j = C(i+j, i)·x_{i+j}（Fraction 精確）；結合律。
- `pascal_mod2(N: int)` — Pascal 三角形 mod 2 的第 0..N 列（math.comb）。
- `pascal_mod2_rec(N: int)` — 第二種算法：逐列 r_{n+1}[k] = r_n[k−1] XOR r_n[k]。
- `two_power_rows(N: int)` — 內部全偶的列 n ≥ 1（Pascal mod 2）。
- `hopf_dims(N: int)` — (1+x)^n = 1 + x^n in ℤ₂[x] 的 n（逐次乘 (1+x)）。
- `poly_mul(a, b)` — 
- `poincare(kind: str, n: int)` — Poincaré 多項式的係數（習題 3.2.15）："S"：1 + tⁿ；"CP"：1 + t² + … + t^{2n}；"RP2"（ℤ₂）：1 + t + … + tⁿ；"T"：(1+t)ⁿ。
- `tn_subcomplex(n: int, cells)` — E3.23：Tⁿ 的子複形 X（胞腔＝{1..n} 的子集，向下封閉）。H*(X) = Λ[α_1..α_n]/(最小缺漏胞腔的單項式)。
- `tensor_zn(n: int, A)` — ℤ_n ⊗ A = A/nA（A = (rank, 撓)）。
- `orient_propagate(D)` — 從第 0 個 n 單形出發，經過共用的 (n−1) 面把正負號傳開（兩個面在共用面上的係數要抵消）。
- `fundamental_class(D)` — 閉的（每個 (n−1) 面恰在兩個 n 單形裡）可定向 Δ-複形：Σ ±σ_i（∂ = 0 在這裡核對）；不可定向回傳 None。
- `double_cover_components(D)` — 定向雙葉覆疊：點 (n 單形, ±)，相鄰單形在共用面上一致的局部定向相連；分支數 2 ⟺ 可定向（P3.25）。
- `mobius_walk(n: int=4, twist: bool=True)` — 帶著局部定向沿帶子走一圈：從 U_0（+1）出發，每一步由共用邊的係數決定下一個三角形的正負號（兩邊在共用邊上抵消），
- `band_geometry(n: int, twist: bool)` — _band 的平攤圖：三角形名稱 → 三個頂點的平面座標（依 Δ 的頂點順序；第 i 格是 [i, i+1] × [0, 1]）。
- `mobius_monodromy(n: int=6)` — 局部定向繞 Möbius 帶的核心圓一圈：用 n 個小開圓盤的轉換（每一步保持定向，最後黏回去用反射 (x, y) ↦ (x, −y)）：
- `rp_orientable(n: int)` — ℝPⁿ 可定向？兩種算法：(胞腔 H_n = ℤ, 對蹠映射 −𝟙 保持定向：det(−𝟙_{n+1}) = (−1)^{n+1} = +1)。
- `pd_table(C, n: int)` — 閉的可定向 n 維流形：[(H^k 直接算, H_{n−k})]。
- `chi_odd(C)` — 
- `interval(N: int)` — [0, N] 切成 N 段：頂點 0..N、邊 [i, i+1]。
- `grid_compact(n: int, N: int)` — I^n（每軸 N 段）相對邊界 ∂I^n 的上同調＝緊支撐上同調 H^*_c(ℝⁿ)（只在 n 維是 ℤ）。
- `sum_functional_check(N: int=5)` — E3.32：ℝ 的頂點 ℤ（截在 [0, N]，緊支撐＝相對兩端）：1 上鏈是緊支撐 0 上鏈的上邊緣 ⟺ 各邊值的和為 0。
- `form_invariants(M)` — 相交形式的不變量：det（Bareiss）、偶（對角全偶）、簽名（精確合同對角化）與 numpy 特徵值的簽名（第二種算法）。
- `cpn_forced(n: int)` — E3.40：H^{2k}(ℂPⁿ) = ℤ（加法），α^{n−1} = 生成元（歸納），α⌣(mα^{n−1}) 要生成 H^{2n} = ℤ（C3.39）⇒ m = ±1：列出 |m| ≤ 5 中合格的 m。
- `alexander(n: int, coh_ranks)` — C3.45：H̃_i(Sⁿ − K) ≅ H̃^{n−i−1}(K)；coh_ranks[j] = rank H̃^j(K)（無撓時）。回傳 i = 0..n−1 的秩。
- `link_complement(r: int)` — r 個分支的環鏈 L ⊂ S³：H̃^*(L) = (ℤ^{r−1}, ℤ^r) ⇒ H̃_*(S³ − L) = (0, ℤ^r, ℤ^{r−1})。
- `unlink_complement(r: int)` — 第二種算法（不打結的 r 個圓）：S³ − L ≃ ⋁_r S¹ ∨ ⋁_{r−1} S²（胞腔）：H̃_0、H̃_1、H̃_2 的秩。
- `x_mn_h1(m: int, n: int)` — E1.24 的 X_{m,n} = ⟨a, b | a^m b^{−n}⟩ 的胞腔複形：H_1（AH 的 Smith）。
- `lefschetz_examples()` — T3.43：H^k(M, ∂M) ≅ H_{n−k}(M)：圓柱 S¹×I、挖一個洞的環面（a b a⁻¹ b⁻¹ c，c 是邊界）。
- `screen_numbers()` — 
- `rp2_z2k_square(k: int)` — 3.2 習題 5 的 2 維部分：ℝP²（m = 2 的二邊形）ℤ_{2k} 係數，α 的代表 φ(e) = k；α² ≠ 0 ⟺ k 奇（α² = kβ）。
- `exercise_answers()` — 
- `check()` — 

## `combkit.at_cohomology_x`

at_cohomology_x.py —— Hatcher《Algebraic Topology》第 3 章附加主題 3.A–3.H 的數學（純 Python＋numpy＋sympy，不 import manim）

常數：`Z`、`O`、`ZP_HAT`、`TOY`、`WEYL`、`WEYL_BOOK_E7`、`_MARKS`、`KLEIN`

- `zm(m: int)` — 
- `htex(Gs)` — 
- `htex_items(s: str)` — htex 的字串 "(A,B,C)" → ["A", "B", "C"]（只在最外層、大括號外的逗號切開）：場景的牌子取單一個群用。
- `resolution(A)` — A = (r, (t_1..t_s)) 的自由分解 0 → ℤ^s →R ℤ^{r+s} → A → 0（R = 撓係數的對角），當成 1 維鏈複形（H_0 = A）。
- `homology_coeff(C, m: int=0)` — H_n(C; ℤ_m) 直接算：C ⊗ (ℤ →m ℤ) 的整數同調（C 自由 ⇒ 擬同構於 C ⊗ ℤ_m）；m = 0 是 H_n(C)。
- `uct_homology(C, m: int=0)` — T3A.3：H_n(C; ℤ_m) ≅ H_n(C) ⊗ ℤ_m ⊕ Tor(H_{n−1}(C), ℤ_m)（AHt.tensor、AHt.tor：gcd 規則）。
- `homology_split(C, m: int)` — 每一維的 (H_n ⊗ ℤ_m, Tor(H_{n−1}, ℤ_m))：看 ℤ_m 係數的類從哪一維來。
- `tor_resolution(A, B)` — Tor(A, B) = H_1(F_A ⊗ F_B)（兩邊都用自由分解；平衡性）。不用 gcd 規則。
- `tensor_resolution(A, B)` — 
- `tor_table(N: int=6)` — 
- `mod_p_count(Hn, Hn1, p: int)` — C3A.6(b)：H_n(X; ℤ_p) 裡 ℤ_p 的個數＝H_n 的 ℤ 個數＋H_n 的 ℤ_{p^k} 個數＋H_{n−1} 的 ℤ_{p^k} 個數。
- `toy_chase()` — ℤ →2 ℤ（1 維 → 0 維），G = ℤ_2：每一步。
- `detect_iso(d: int=2, primes=(2, 3, 5))` — C3A.7：f = 度數 d 的 S¹ → S¹。映射錐 C_f = S¹ ∪_d e²（e⁰, e¹, e²，∂e² = d e¹）。
- `x6_orders(A, B, nmax: int=12)` — 3.A 習題 6：Tor(A, B) 有 n 階元素 ⟺ A、B 都有。
- `cell_product(CX, CY)` — 
- `kunneth_homology(HX, HY, top: int)` — T3B.6：H_n(X×Y) ≅ ⊕_i H_i(X)⊗H_{n−i}(Y) ⊕ ⊕_i Tor(H_i(X), H_{n−i−1}(Y))。
- `kunneth_field(dX, dY)` — C3B.7：體係數時維數卷積。
- `e3b4(m: int=4, n: int=6)` — E3B.4：X = S¹ ∪_m e²、Y = S¹ ∪_n e²，乘積的 9 個胞腔、邊界、H_*、H_2 的叉積生成元、H_3 的 Tor 閉鏈。
- `x_times_sphere(H, k: int)` — E3B.3：H_n(X × S^k) ≅ H_n(X) ⊕ H_{n−k}(X)。
- `rp_product(m: int, n: int, p: int=0)` — 3.B 習題 1：ℝP^m × ℝP^n 的 H_*（p = 0）或 ℤ_p 維數（p = 2）。
- `cube_faces(n: int=3)` — P3B.1：∂(e_1×⋯×e_n) = Σ_i (−1)^{i+1} e_1×⋯×(1_i − 0_i)×⋯×e_n 的 2n 個面：[(i, 端點, 號)]（I 的胞腔 0, 1, e，de = 1 − 0）。
- `cube_faces_formula(n: int=3)` — 同上，照公式：第 i 個因子換成 1（號 (−1)^{i+1}）或 0（號 (−1)^i）→ [(i, 端點, 號, 名稱)]。
- `swap_sign(i: int, j: int)` — 
- `shuffles(m: int, n: int)` — Δ^m × Δ^n 的格路徑 σ：(0,0) → (m,n)，每步右或上。回傳 [(步串 "RRU…", |σ|＝路徑下方的格子數, 號 (−1)^{|σ|}, 頂點序列 [(i,j)])]。
- `shuffle_product(a: tuple, b: tuple)` — 單純叉積：a = (a_0..a_m)、b = (b_0..b_n) 的頂點序列 → Σ_σ (−1)^{|σ|} [(a_{i_k}, b_{j_k})]（形式鏈 {頂點序列: 係數}）。
- `shuffle_leibniz(m: int, n: int)` — ∂(f×g) = ∂f×g + (−1)^m f×∂g，f = [0..m]、g = [0..n]（單純鏈上逐項比較）。
- **class `HopfAlg`** — 分次代數＋餘乘法。gens = [(kind, deg, height)]；height = None 表示不截斷（poly、gamma）。
  - `.deg(e)` — 
  - `.basis(d: int)` — 
  - `.mono_mul(e, f)` — 
  - `.mul(a: dict, b: dict)` — 
  - `.tmul(T1: dict, T2: dict)` — 
  - `.coproduct(e)` — 
  - `.coproduct_el(a: dict)` — 
  - `.all_basis(D: int)` — 
  - `.check_hopf(D: int, full: bool=False)` — Δ(ab) = Δa·Δb 與 PΔ = 𝟙（Δa 的 a⊗1、1⊗a 係數為 1）。full = False：a 只跑生成元（代數由它們生成，對 b 歸納即得全部）；
  - `.primitives(d: int)` — d 維的原始元素（ℤ_p 上的基；p = 0 時用 10007 當 ℚ）。
  - `.dual_constants(D: int)` — 對偶 A*（對偶基 e*）：乘法 e*·f* = Σ_g [Δg 的 (e, f) 係數] g*；餘乘法 Δ(g*) = Σ [ef 的 g 係數] e*⊗f*。配對不加號。
  - `.struct(D: int)` — 
- `is_dual(A: HopfAlg, B: HopfAlg, D: int, emap=None, algebra_only: bool=False)` — A* ≅ B（經基的對應 emap：A 的指數 → B 的指數；預設恆等）：A* 的乘法＝B 的乘法（algebra_only），再加 A* 的餘乘法＝B 的餘乘法。
- `dual_power_height(A: HopfAlg, D: int)` — 單一生成元 x 的 A：在對偶 A* 裡 γ = (x)* 的冪 γ^k = c_k·(x^k)*，c_k = ∏ Δ 的係數；回傳第一個 c_k ≡ 0 的 k（都不是 0 回傳 None）。
- `truncated_hopf_ok(n: int, p: int)` — E3C.3：F[α]/(α^n)（|α| = 2，char p）是 Hopf 代數嗎？check_hopf vs 二項式 C(n,i) ≡ 0（0<i<n，ASt.lucas）vs n 是 p 的冪。
- `rp_hspace_candidates(N: int=31)` — ℝPⁿ（n ≤ N）的 ℤ_2[α]/(α^{n+1}) 是 Hopf ⟺ n+1 是 2 的冪（候選）；Adams：真正的只有 1, 3, 7。
- `hopf_heights(p: int, N: int=64)` — 
- `cp_inf_mult(a, b)` — ℂP^∞ 的乘法：多項式係數相乘（再除以純量）。conv：自己的卷積；numpy：np.polymul；根的聯集。
- `gamma_coeff(digits, p: int)` — α_1^{n_0} α_p^{n_1} α_{p²}^{n_2} ⋯ = c·α_n（n = Σ n_i p^i）：c = n!/∏(p^i!)^{n_i}（精確）；L3C.6 的推論：c ≢ 0 mod p ⟺ 每個 n_i < p。
- `gamma_mod_p(p: int=3, N: int=3)` — Γ_{ℤ_p}[α]：α_{p^i} 的截斷高度（最小的 h 使 α_{p^i}^h ≡ 0）＝ p；各度數的基的個數 1 ＝ ⊗ℤ_p[α_{p^i}]/(α^p) 的單項式數（p 進位數字）。
- `lucas_digits(n: int, k: int, p: int)` — 
- `primitives_Zp_x(p: int, odd: bool=False, N: int=30)` — 3.C 習題 7：ℤ_p[x] 的原始元素（每個度數一個單項式 x^k；k ≤ N）。|x| 偶或 p = 2：x^{p^i}；|x| 奇、p 奇：x、x^{2p^i}。
- `primitives_rule(p: int, odd: bool, N: int=30)` — 
- `pontryagin_J(degs, D: int)` — 
- `hopf_theorem_series(odd, even, D: int)` — T3C.4：Λ[奇] ⊗ F[偶] 的 Poincaré 級數（到 D）。
- `torus_pontryagin(n: int)` — 3.C 習題 11：H_*(Tⁿ) 的 Pontryagin 環＝Λ_ℤ[x_1..x_n]：胞腔 e_I（I ⊂ {1..n}）的乘法 e_I e_J = ±e_{I∪J} 或 0；秩 C(n,k)。
- `so_cells(n: int, low: int=1)` — 容許序列 n > i_1 > ⋯ > i_m ≥ low（{low..n−1} 的子集，降冪）；() 是 0 胞腔。依維數排（同維依字典序倒排）。
- `so_dim(n: int)` — 
- `cell_series(n: int, low: int=1)` — 
- `p_i(i: int, n: int)` — 
- `so_z2_series(n: int)` — T3D.2：∏_{i 奇 < n} (1 + t^i + ⋯ + t^{i(p_i−1)})。
- `rho_star_rank(n: int)` — T3D.2 的證明：ρ* 把 H^*(SO(n);ℤ_2) 的基 ∏_{i 奇} β_i^{k_i}（k_i < p_i）送到 ℤ_2[α_1..α_{n−1}]/(α_j^{j+1}) 裡，像的 ℤ_2 秩＝2^{n−1}（單射）。
- `so_chain_complex(n: int, low: int=1)` — P3D.3：胞腔 e^I（I 容許，i_m ≥ low），d e^i = 2e^{i−1}（i 偶）、0（i 奇）；d(e^{i_1}⋯e^{i_m}) = Σ_j (−1)^{i_1+⋯+i_{j−1}} e^{i_1}⋯de^{i_j}⋯e^{i_m}，
- `so_chain_tensor(n: int)` — C_*(SO(2k+1)) ≅ C²⊗C⁴⊗⋯⊗C^{2k}、C_*(SO(2k+2)) ≅ ⋯⊗C^{2k+1}；C^{2i} = ⟨e⁰, e^{2i−1}, e^{2i}, e^{2i}e^{2i−1}⟩（d e^{2i} = 2e^{2i−1}）。
- `so_homology(n: int)` — 
- `so_free_degs(n: int)` — 
- `so_free_series(n: int)` — 
- `stiefel_homology(n: int, k: int=2)` — 
- `stiefel_vs_gysin(n: int)` — V_{n+1,2}（Sⁿ 的單位切叢）：胞腔（P3D.3 型公式）的 H^* vs ASt.unit_tangent(n) 的 Gysin。
- `rotation_from_vector(x)` — φ(x)：繞軸 x 轉 |x|π（Rodrigues）。|x| = 1 時 φ(x) = φ(−x)。
- `reflection(v)` — 
- `rho_v(v)` — 
- `rotation_angle(R)` — 平面旋轉（2×2）或 3×3 旋轉的角度（度）。
- `meridian_double(psi: float)` — p. 295：v 與南極 −e_n 夾角 ψ（下半條經線）⇒ r(v)(e_n) 與南極夾角 2ψ。回傳 r(v)(e_2) 的夾角（n = 2 的切面）。
- `quat_mul(a, b)` — 
- `psi_so4(u, v)` — ψ(u, v)：w ↦ u w v⁻¹（u, v ∈ S³）的 4×4 矩陣。
- `belt_lift(k: int, N: int=200)` — （書外）繞 z 軸轉 2πk 的迴圈在 S³（單位四元數）上的提升 q(t) = (cos πkt, 0, 0, sin πkt) 的終點：(−1)^k ⇒ 2π 迴圈不零倫、4π 迴圈零倫。
- `bockstein_ranks(C, p: int)` — 上鏈層次的 β：H^n(C;ℤ_p) → H^{n+1}(C;ℤ_p)。上閉鏈 φ（mod p）提升到 0..p−1 的整數 φ̃，δφ̃ = pη，β[φ] = [η mod p]。
- `bh_minimal(Hcoh, p: int)` — P3E.3（由 ℤ 上同調 H^n）：rank β_n = H^{n+1} 裡恰為 ℤ_p 的直和項數；BH^n = rank H^n ＋ H^n 與 H^{n+1} 裡 ℤ_{p^k}（k>1）的項數。
- `minimal_block(k: int, n: int=1)` — P3E.3 的最小鏈複形：x 在 n 維、y 在 n+1 維，∂y = kx（加一個 0 胞腔讓空間連通時不用）。
- `p3e3_table(ks=(2, 3, 4, 8, 9), ps=(2, 3))` — 
- `lens_ring(m: int, n: int)` — E3E.2：H^*(S^{2n+1}/ℤ_m; ℤ_m) 的基 x^ε y^k（度數 ε+2k ≤ 2n+1）；乘法 x² = (m/2)y（m 偶）或 0；β(x y^k) = y^{k+1}、β(y^k) = 0。
- `x_square_mod(m: int, k: int)` — 3.E 習題 1：H^*(K(ℤ_m,1); ℤ_k)（k | m）裡 x² = c·y：胞腔杯積（ACo.moore_square(m) 的值 mod k）vs 規則（m/k 偶 ⇒ 0；奇 ⇒ k/2）。
- `rp_square_beta(N: int=8)` — E3E.5：ℤ_2[x, y]，β x^a y^b = a x^{a+1}y^b + b x^a y^{b+1}（mod 2）。每個度數 n：dim、rank β_n、dim Ker β_n；
- `rp2_integral(N: int=8)` — 第二種：ℝP^{N+1} × ℝP^{N+1} 的胞腔乘積 → ACo.cohomology，取 0..N。
- `lattice_beta_edges(N: int=6)` — p. 306 的圖：格點 (a, b) = x^a y^b（0..N）；β 的線段（a 奇 → (a+1, b)；b 奇 → (a, b+1)）；點型 "oo"（兩個奇：實心點）、"mixed"（菱形）、"ee"（圓圈）。
- `e3e6()` — E3E.6：X_1 = S²×S² ∪_2 e³、X_2 = S²∨S²∨S⁴ ∪_2 e³（同一個胞腔鏈複形 e⁰, e²_1, e²_2, e³, e⁴，∂e³ = 2e²_2）、Y = M(ℤ_2, 2)（f⁰, f², f³）。
- **class `SORing`** — H^*(SO(n);ℤ_2) = ⊗_{i 奇} ℤ_2[β_i]/(β_i^{p_i})（T3D.2）：單項式 = 奇數 i 的指數元組。
  - `.deg(e)` — 
  - `.basis()` — 
  - `.mul(A: set, B: set)` — 
  - `.gen(j: int)` — β_j（任意 j < n）：j = 2^a·o ⇒ β_o^{2^a}；j ≥ n 或超出截斷 ⇒ 0。
  - `.beta(e)` — 
  - `.beta_set(A: set)` — 
  - `.tex(A: set)` — 
- `so_bockstein(n: int)` — E3E.7：β 在 H^*(SO(n);ℤ_2) 上的秩、Ker、BH；BH 維數 vs 自由部分的秩（3.D 的 Smith）；H^i(SO(n);ℤ) 的撓＝ℤ_2^{rank β_{i−1}} vs ACo.cohomology(3.D)。
- `so5_generators()` — E3E.7 的 SO(5)：ρx = β_1²、ρy = β_1³ + β_3、ρz = β_1⁷ 都在 Ker β；ρ(y²) = β_1⁶ = ρ(x³) ≠ 0；β(β_1β_3) = β_1²β_3 + β_1⁵。
- `so7_graph()` — p. 309 的 SO(7) 圖：頂點＝相異 β_i（i = 1..6）的乘積（64 個，標籤如 "135"；單位元記 "∅"），維數＝下標和（0..21）；邊＝β 的像裡出現的頂點。
- `direct_limit_rep(maps, i: int, g: int)` — G_0 →a_0 G_1 →a_1 ⋯（都是 ℤ）：G_i ↔ (1/∏_{j<i} a_j)ℤ，g ∈ G_i ↦ g/∏_{j<i} a_j。
- `telescope_complex(p: int, N: int, n: int=2)` — 度數 p 的 Sⁿ → Sⁿ 望遠鏡的前 N 節（X_0..X_N 與 N 個映射柱）：胞腔 e⁰_i、eⁿ_i（i ≤ N）、e¹_i、e^{n+1}_i（i < N）；
- `telescope_h(p: int, N: int, n: int=2)` — H_n(T_N) = ℤ（T_N ≃ X_N）；eⁿ_i 的類 = p^{N−i}·(eⁿ_N 的類) ⇒ 極限裡 eⁿ_i ↦ 1/p^i。
- `padic_residues(x, p: int, k: int)` — x（整數或分母與 p 互質的分數）在 ℤ/p^j 的餘數，j = 1..k。
- `padic_digits(x, p: int, k: int)` — p 進位數字 b_0, b_1, …, b_{k−1}（由 x mod p^k）。
- `padic_add(a: list, b: list, p: int)` — 
- `padic_mul_small(a: list, m: int, p: int)` — 逐位乘一個小整數 m（帶進位）→ [(位, 進位)]。
- `padic_tree(p: int, depth: int)` — 餘數樹：第 k 層＝ℤ/p^k 的 p^k 個餘數，父節點＝mod p^{k−1}。
- `lim1_truncated(p: int, N: int)` — φ*（N×N 截斷：對角 p、對角線下 −1）的餘核：AH.smith vs det（Bareiss）vs sympy 的不變因子 ⇒ ℤ_{p^N}。
- `lim1_is_integer(x, p: int, K: int=12)` — E3F.7：δ(y) = (y_1 − p y_2, y_2 − p y_3, …)；x = Σ b_j p^j ∈ ℤ̂_p 的序列 (b_0, b_1, …) 在 Im δ 裡 ⟺ y_1 ≡ x mod p^K（所有 K）有整數解 ⟺ x ∈ ℤ。
- `mittag_leffler(kind: str='times_p', n: int=5, p: int=2)` — G_{i+k} → G_i 的像在 G_i 裡的指數：×p 的 ℤ 鏈：p^k（不穩定 ⇒ lim¹ ≠ 0）；ℤ_{p^{i+1}} ↠ ℤ_{p^i}：1（穩定 ⇒ lim¹ = 0）。
- `ext_zpinf_zp(p: int, N: int=6)` — 3.F 習題 6：Ext(ℤ_{p^∞}, ℤ_p)：φ(e_1) = p e_1、φ(e_j) = p e_j − e_{j−1} 的轉置 mod p（截斷 N）的餘核＝ℤ_p；核＝0（Hom(ℤ_{p^∞}, ℤ_p) = 0）。
- `milnor_table()` — 
- `hom_ext_six(m: int, n: int)` — P3F.11 對 0 → ℤ →n ℤ → ℤ_n → 0、G = ℤ_m：
- `err_ext_sum()` — 讀本 L545 的勘誤：Ext(A, ⊕B_i) ≅ ⊕Ext(A, B_i) 只在 A 有限生成時成立。
- `cyclic_cover(m: int, top: int)` — S^top 上 ℤ_m 的等變胞腔（每維 m 個胞腔 = ℤ[ℤ_m]）：∂_k = t − 1（k 奇）、N = 1 + t + ⋯ + t^{m−1}（k 偶）。m > 2 時 top 要奇。
- `quotient_complex(m: int, top: int)` — 
- `transfer(m: int, top: int)` — π_♯：C(X̃) → C(X)（每個提升 ↦ 胞腔）、τ：C(X) → C(X̃)（胞腔 ↦ m 個提升之和）。都是鏈映射；π_♯τ = m。
- `rp_rational_invariant(n: int)` — P3G.1：H^n(ℝPⁿ;ℚ) = H^n(Sⁿ;ℚ)^{ℤ_2}；對蹠映射 T 的度數：等變胞腔（cyclic_cover(2, n)）的基本閉鏈 f 滿足 Tf = deg·f
- `e3g2(n: int=3, k: int=2)` — E3G.2：X = S¹ ∨ S^k，X̃ = 圓上掛 n 顆 S^k（ℤ_n 旋轉）。H¹ 上 π*(a*) = Σ a_j* = n·(生成元)；不變量：H^k 裡各球相等的值。
- `invariants_cyclic(p: int, d: int=None, D: int=20)` — E3G.3（d = p−1）／E3G.4（d | p−1）：Γ = ⟨γ⟩ ⊂ Aut(ℤ_p) 的 d 階子群，γ = m^{(p−1)/d}（m 原根）作用在 α^ε β^k 上乘 γ^{k+ε}。
- `monomial_invariants(n: int, d: int, p: int, D: int, q: int=None)` — E3G.6：Γ = 置換 × 每個因子的 d 次單位根（|Γ| = dⁿ n!）；E3G.7（q 給定）：子群 ∏(非零元)^q = 1。
- `weyl_order(name: str)` — |W| 兩種：度數之積（WEYL 表）vs r!·∏(最高根的係數)·det(Cartan)（獨立的公式）。
- `fox(word: str, g: str, rep: dict)` — Fox 導數 ∂word/∂g 在表示 rep（字母 → 整數矩陣）下的值；大寫字母是反元素：∂(g⁻¹)/∂g = −g⁻¹。
- `presentation_complex(gens: str, rels, rep: dict, title: str='')` — ⟨gens | rels⟩ 的 2 維複形（一個 0 胞腔）以 M = ℤ^k（π 經 rep 作用）為係數的鏈複形：∂_1 = [ρ(g) − 1]、∂_2 = [ρ(∂r/∂g)]。
- `cyclic_local(m: int, top: int, T)` — ℤ[ℤ_m] 鏈複形（cyclic_cover 的 ∂：t − 1 與 N）⊗_π M，M = ℤ^k、t ↦ T：∂_奇 = T − 1、∂_偶 = 1 + T + ⋯ + T^{m−1}。m = 0 表示 π = ℤ（只到 1 維）。
- `local_homology(C)` — 
- `local_cohomology(C)` — M = ℤ̃（秩 1、±1 作用）時 Hom_{ℤ[π]}(C(X̃), M) ≅ Hom_ℤ(C(X̃)⊗_π M, ℤ)：直接用 ACo.cohomology。
- `chars(gens: str)` — 
- `nonorientable(g: int)` — 
- `klein_table()` — 
- `orientation_character(gens: str, rels)` — 定向特徵：唯一使 H_2(M;ℤ_χ) = ℤ 的非平凡字元（第一種）；第二種：χ 對應的雙葉覆疊（ℤ[π/ker χ] 係數，E3H.2）可定向（H_2 = ℤ）。
- `t3h6_table(name: str)` — T3H.6：H^k(M;ℤ) ≅ H_{n−k}(M;ℤ̃)、H^k(M;ℤ̃) ≅ H_{n−k}(M;ℤ)。
- `twisted_les(name: str='RP2')` — E3H.3：⋯ → H_n(X;ℤ̃) → H_n(X′) → H_n(X) → H_{n−1}(X;ℤ̃) → ⋯（X′ = 定向雙葉覆疊；ℝPⁿ：X′ = Sⁿ）。
- `cover_via_coeffs()` — E3H.2：H_n(X;ℤ[π/π′]) ≅ H_n(X′)：S¹ 用 ℤ[ℤ_3]（循環置換）vs 3 葉覆疊（3 邊形）；ℝP² 用 ℤ[ℤ_2] vs S²（每維兩個胞腔）；ℝP² 的 ℤ、ℤ̃。
- `tree_ends(g: int, depth: int=3)` — 3.H 習題 5（P3H.5）：⋁_g S¹ 的萬有覆疊＝2g-正則樹；H¹(X̃, X̃ − T_i) 的秩＝(T_i 外的分支數) − 1，T_i＝半徑 i 的球。
- `group_ring_torus()` — P3H.5：H^*(T^n;ℤ[π]) ≅ H^*_c(ℝⁿ)：n = 1：ℤ[t^{±1}] →(t−1) ℤ[t^{±1}] 的上鏈 H¹ = ℤ[t^±]/(t−1)（AHt.laurent_quotient）；H^*_c(ℝⁿ)：ACo.grid_compact。
- `screen_numbers()` — 
- `check()` — 

## `combkit.at_homology`

at_homology.py —— Hatcher《Algebraic Topology》第 2 章（同調；含 2.A、2.B、2.C）的數學（純 Python＋numpy＋sympy，不 import manim）

常數：`PI`、`TAU`、`SQUARE_CORNERS`、`SQUARE_DELTA`、`TORUS7`、`RP2_6`、`EQ_TRIANGLE`、`ACYCLIC_RELATORS`、`CUBE_MAPS`、`CUBE_EDGE_NAMES`、`CUBE_FACE_NAMES`、`WIGGLE_A`、`WIGGLE_Y`、`S2_CELLS`、`T2_CELLS`、`X30_MAPS`、`GENUS3_BASIS`、`PRES_Q8`

- `Z(A, shape=None)` — 任何 2D（list、numpy、object 陣列）→ object 陣列（Python int）。空矩陣用 shape 指定形狀。
- `eye(n: int)` — 
- `mm(A, B)` — 整數矩陣乘法（object 陣列；內維為 0 時回傳零矩陣）。
- `is_zero(A)` — 
- `smith(A, steps: bool=False)` — 整數 Smith 標準形：U·A·V = D。每一步是初等列（row）／行（column）運算，同時更新 U、V 與它們的逆。
- `op_tex(op, row_names=None, col_names=None)` — smith(steps=True) 的一步 → TeX（列 R、行 C；給名稱時用名稱當下標）。
- `smith_sympy_diag(A)` — 第二種算法：sympy 的 smith_normal_form 對角（取絕對值，依整除排序）。
- `det_int(M)` — 整數方陣的行列式（Bareiss，無分數）。
- `rank_mod_p(M, p: int)` — GF(p) 上的秩（高斯消去）。
- `rank_Q(M)` — 
- `group(rank: int, torsion=())` — 
- `cokernel(M, rows: int=None)` — ℤ^rows / Im M（M 是 rows × k）→ 群 (rank, torsion)。
- `group_tex(G)` — 
- `hstar_tex(Gs)` — 
- `chain_tex(vec, names)` — 係數向量 → "a-b+2c"（係數 0 略去；全 0 → "0"）。
- **class `ChainComplex`** — C_top → … → C_1 → C_0 → 0；d[n] 是 ∂_n：C_n → C_{n−1}（c_{n−1} × c_n 的整數矩陣）。names[n] 是基底的名稱。
  - `.dim(n: int)` — 
  - `.d(n: int)` — 
  - `.name(n: int)` — 
  - `.check()` — 
  - `.homology()` — 自己的 Smith 標準形：H_n = ker ∂_n / Im ∂_{n+1}，含代表元（free_gens：自由生成元；torsion_gens：[(階, 向量)]）。
  - `.groups()` — 
  - `.homology_sympy()` — 第二種算法：rank H_n = c_n − rk ∂_n − rk ∂_{n+1}（sympy 的秩），撓係數＝∂_{n+1} 的不變因子 > 1（sympy Smith）。
  - `.betti()` — 
  - `.chi_cells()` — 
  - `.chi_betti()` — 
  - `.reduced_groups()` — 
  - `.tex(reduced: bool=False)` — 
  - `.dims_mod_p(p: int)` — 
  - `.dims_Q()` — 
  - `.tensor(other: 'ChainComplex', title='')` — 積的鏈複形：(C⊗D)_n = ⊕ C_p⊗D_q，∂(x⊗y) = ∂x⊗y + (−1)^p x⊗∂y（胞腔積 e^p×e^q）。
  - `.relative(sub: dict, title='')` — 相對鏈複形 C(X)/C(A)：sub = {n: [A 的 n 胞腔編號]}（A 必須是子複形）。
  - `.cycle_tex(n: int, vec)` — 
- `homology_from(dims, d)` — 
- `exact_at(f, g)` — A --f--> B --g--> C 在 B 正合（整數矩陣）：g·f = 0 且 ker g / Im f = 0。
- **class `DeltaComplex`** — simplices[n] = 名稱的串列；faces[n][k] = (d_0, …, d_n)：第 k 個 n 單形去掉第 i 個頂點得到的 (n−1) 單形的編號。
  - `.counts()` — 
  - `.chi()` — 
  - `.index(n: int, name: str)` — 
  - `.boundary(n: int)` — 
  - `.chain_complex()` — 
  - `.homology()` — 
  - `.groups()` — 
  - `.check_identities()` — 
  - `.glue(cls, tops, identify=(), title='')` — tops = [(名稱, 維數)]；identify = [(名稱或 None, (頂名, 局部頂點元組), (頂名, 局部頂點元組), …)]：
  - `.simplicial(cls, facets, title='')` — 單純複形：facets 是頂點標號的元組（標號可排序）；每個單形的頂點依標號排序。
- `square_delta(kind: str)` — p. 102 的 Δ-結構（kind = "T" | "RP2" | "K"）：由 SQUARE_DELTA 的角、邊、三角形頂點順序黏出（畫圖與計算同一份資料）。
- `square_boundary_tex(kind: str)` — (∂U, ∂L) 寫成 a、b、c 的組合（E2.3、E2.4、習題 5）。
- `square_boundary_matrix(kind: str)` — ∂₂ 的矩陣：列 a、b、c，行 U、L（A207 的 Smith 標準形從這裡開始）。
- `toy_complex(k: int)` — 2.0 的 X_1 ⊂ X_2 ⊂ X_3 ⊂ X_4：頂點 x, y；邊 a, b, c, d（都從 x 到 y）；2 胞腔 A、B 沿 a − b；3 胞腔 C，∂C = A − B。
- `delta_circle()` — 
- `delta_sphere(n: int)` — E2.5：兩個 n 單形 U、L，邊界依頂點順序黏起來。
- `simplex_boundary(n: int)` — ∂Δ^{n+1} ≅ Sⁿ（單純複形）。
- `points(k: int)` — 
- `parachute()` — 2.1 習題 4：Δ² 的三個頂點黏成一點。
- `ex2_klein()` — 2.1 習題 2：Δ³ 的 [v0,v1] ~ [v1,v3]、[v0,v2] ~ [v2,v3]（形變收縮到 Klein 瓶）。
- `ex6(n: int)` — 2.1 習題 6：Δ²_0 的三條邊黏成一條；i > 0：[v0,v1] ~ [v1,v2]，[v0,v2] ~ Δ²_{i−1} 的 [v0,v1]。
- `ex7()` — 2.1 習題 7：一個 3 單形 T，[v0v1v2] ~ [v0v1v3]、[v0v2v3] ~ [v1v2v3] → S³。
- `ex8(n: int)` — 2.1 習題 8：n 個四面體 T_i（局部頂點 0 = 下 b、1 = 上 a、2 = c_i、3 = c_{i+1}）繞軸排一圈；
- `ex9(n: int)` — 2.1 習題 9：Δⁿ 的同維面全部黏在一起（每維一個單形）。
- `skeleton_of_simplex(n: int, k: int)` — Δⁿ 的 k 維骨架（2.2 習題 16）。
- `cross_polytope(n: int, mode: str='sphere')` — 頂點 ±e_0, …, ±e_n 的 Sⁿ（單形＝帶號的指標子集，依指標排序）。mode = "sphere"；"rp"：σ ~ −σ（ℝPⁿ，2.1 習題 3）；
- `fboundary(chain: dict)` — 
- `fadd(*chains)` — 
- `fscale(ch: dict, c: int)` — 
- `dd_terms(n: int=3)` — L2.1：∂∂[v_0..v_n] 展開成 (n+1)n 項（先刪 v_i 再刪剩下的第 j 個），每項 (面, 正負號, 先刪的頂點, 後刪的頂點)；pairs：互相抵消的兩項編號。
- `prism_chain(idx)` — P[v_{i0}..v_{ik}] = Σ_j (−1)^j [v_{i0}..v_{ij}, w_{ij}..w_{ik}]（頂點記成 ("v", i)、("w", i)）。
- `prism_apply(chain: dict)` — P 線性地作用在 v 的形式鏈上。
- `prism_identity(n: int)` — ∂P(σ) = W(σ) − V(σ) − P(∂σ)（頂 − 底 − 側），σ = [v_0..v_n]。
- `prism_tetra(n: int)` — Δⁿ×I 的 n+1 個 (n+1) 單形 [v_0..v_i, w_i..w_n] 的座標（Δⁿ = conv(0, e_1, …, e_n) ⊂ ℝⁿ，高度在最後一個座標）。
- `prism_volumes(n: int)` — 
- `prism_locate(t, s)` — 點（Δⁿ 的重心座標 t，高度 s）在第幾塊：tail_{i+1} ≤ s ≤ tail_i，tail_i = Σ_{k≥i} t_k（公式）。
- `prism_locate_solve(t, s)` — 第二種算法：解重心座標，列出所有包含這一點的單形。
- `barycentric(facets)` — 單純複形的重心細分：頂點＝原來的面，單形＝嚴格遞增的面鏈。
- `face_poset(n: int)` — Δⁿ 的面（非空頂點子集）＝偏序集 C(Δⁿ) 的元素（依包含）。
- `nerve_counts(poset, k: int, strict: bool=True)` — Bℭ 的 k 維單形數：長度 k+1 的字串 X_0 → … → X_k。strict=True 只數嚴格的鏈（＝重心細分）；False 連恆等態射一起數。
- `subdivide(simplices, times: int=1)` — 幾何重心細分 times 次：每個單形（(n+1)×d 座標）→ (n+1)! 塊，第 π 塊的頂點是 v_{π0}, …, v_{π0..πj} 的重心。
- `diameter(S)` — 
- `subdivision_diameters(times: int=4, base=EQ_TRIANGLE)` — 細分 k 次（k = 0..times）後最大的直徑。
- `sd_locate(t)` — 習題 2.1.24：重心座標 t 的點落在 t_{i0} ≥ t_{i1} ≥ … 那一塊（回傳排列 (i0, …, in)）。
- `sd_locate_solve(t, base=None)` — 第二種算法：對每個排列解重心座標，回傳包含這點的排列。
- `cw_presentation(gens: str, relators, title='', rel_names=None)` — 一個 0 胞腔、每個生成元一個 1 胞腔、每個關係子一個 2 胞腔；d₁ = 0，d₂ 的 (g, r) 元＝r 裡 g 的指數和（胞腔邊界公式）。
- `cw_surface(g: int)` — 
- `cw_nonorientable(g: int)` — 
- `cw_klein()` — 
- `cw_acyclic()` — E2.38：S¹∨S¹ 貼 a⁵b⁻³、b³(ab)⁻² 兩個 2 胞腔。
- `cw_sphere(n: int)` — 
- `cw_circle()` — 
- `cw_rp(n: int)` — E2.42：ℝPⁿ 每維一個胞腔，d_k = 1 + (−1)^k。
- `cw_cp(n: int)` — 
- `cw_lens(m: int, n: int)` — E2.43：L_m(ℓ_1, …, ℓ_n)（2n−1 維），每維一個胞腔，d_k = 0（k 奇）、m（k 偶）。
- `cw_moore(m: int, n: int)` — E2.40：M(ℤ_m, n) = Sⁿ ∪_m e^{n+1}。
- `cw_rp_quot(n: int, m: int)` — 2.2 習題 19：ℝPⁿ/ℝP^m 的胞腔：0 維一個、m+1..n 維各一個；d_{m+1} = 0，d_k = 1 + (−1)^k（k ≥ m+2）。
- `cube_complex(kind: str)` — 立方體 [−1, 1]³ 對面相黏的胞腔鏈複形（kind = "T3" | "KxS1" | "quarter"）：
- `cube_marker(kind: str, axis: int, size: float=0.55)` — 在 −面 x_axis = −1 上畫一個 L 形記號（3 點折線），回傳 (−面上的點, 黏到 +面上的點)：畫面上兩個記號互相對應。
- `lens_partner(m: int, l: int, theta: float)` — L_{ℓ/m} 的透鏡：上面角度 θ 的點黏到下面角度 θ + 2πℓ/m 的點（對邊緣平面鏡射再轉 2πℓ/m）。
- `lens_classes(m: int)` — Reidemeister：L_{ℓ/m} ≈ L_{ℓ'/m} ⟺ ℓ' ≡ ±ℓ^{±1}（mod m）；回傳 1..m−1 中與 m 互質的 ℓ 的分類。
- `lens_homotopy_classes(m: int)` — L_m(1, ℓ) ≃ L_m(1, ℓ') ⟺ ℓ ≡ ±k²ℓ'（mod m），k 與 m 互質。
- `circle_degree(F, n: int=2001)` — S¹ → S¹ 的提升 F：ℝ → ℝ（角度，F(θ + 2π) = F(θ) + 2π·deg）：deg = (F(2π) − F(0))/2π。
- `circle_degree_unwrap(F, n: int=4001)` — 第二種算法：只看 e^{iF(θ)}（不用提升），展開角度。
- `preimages(F, y: float, n: int=4000, iters: int=60)` — y 在 S¹ 上的原像 θ ∈ [0, 2π) 與局部度數（F' 的正負號；正則值才有意義）。
- `zk(k: int)` — 
- `WIGGLE(t)` — 度數 1、但會折返的圓映射 θ ↦ θ + 1.3 sin 2θ（某些原像的局部度數是 −1）。
- `cross_map(n: int, perm, signs, mode: str='sphere')` — 交叉多胞形 Sⁿ 上的帶號置換 e_i ↦ signs[i]·e_{perm[i]}（線性映射限制在 ℓ¹ 球面上，是單純映射）：
- `chain_degree(n: int, perm, signs)` — 帶號置換在 H_n(Sⁿ) = ℤ 的生成元 z 上：f_♯ z = d·z（d = 度數；第一種算法）。
- `signed_perm_det(perm, signs)` — 第二種算法：線性映射的行列式的正負號。
- `tangent_field(x)` — T2.28：S^{2k−1} 上的 v(x) = (−x₂, x₁, −x₄, x₃, …)。
- `mv_cokernel(target_rel, phi)` — Φ：ℤ^k → G（G = ℤ^m / ⟨target_rel 的行⟩）的餘核＝ℤ^m / ⟨target_rel, Φ 的行⟩。
- `klein_mv()` — E2.47：K = 兩條 Möbius 帶 A、B，A∩B = 環帶；H₁(A∩B) = ℤ → H₁(A)⊕H₁(B) = ℤ²：1 ↦ (2, −2)。
- `x28(kind: str)` — 2.2 習題 28：Möbius 帶沿邊界黏到 (a) T² 的 S¹×x₀、(b) ℝP² 的 ℝP¹。
- `x29_double(g: int)` — 2.2 習題 29：柄體 R 的 double。MV：A = B = R ≃ ⋁_g S¹，A∩B = M_g；Φ₁(α_i) = (x_i, −x_i)、Φ₁(β_i) = 0。
- `mapping_torus(C: ChainComplex, f: dict, title='T_f')` — 映射環面的鏈複形（1 − f_♯ 的錐）：T_n = C_n ⊕ C_{n−1}，∂(a, b) = (∂a + (1 − f)b, −∂b)。f[n] 是 C_n 上的鏈映射。
- `mapping_torus_les(C: ChainComplex, f: dict)` — 第二種算法（E2.48 的長正合序列；H(X) 自由時分裂）：H_n(T_f) = coker(1 − f_* on H_n) ⊕ ker(1 − f_* on H_{n−1})。
- `coeff_formula(groups, m: int)` — 習題 2.2.43(c)：H_n(X; ℤ_m) = ⊕(每個 ℤ：ℤ_m)⊕(H_n 的每個 ℤ_d：ℤ_{gcd(d,m)})⊕(H_{n−1} 的每個 ℤ_d：ℤ_{gcd(d,m)})；回傳各維循環群的階。
- `induced_rank_mod_p(F: dict, C: ChainComplex, D: ChainComplex, n: int, p: int)` — 鏈映射 F：C → D 在 H_n(−; F_p) 上的秩 = dim(F(Z_n(C)) + B_n(D)) − dim B_n(D)。
- `torus_fixed_points(A)` — 環面 ℝ²/ℤ² 上線性映射 x ↦ Ax 的不動點：(A − I)x ∈ ℤ²，x ∈ [0, 1)²（精確分數）。
- `lefschetz_torus(A)` — τ = 1 − tr A + det A（H₀、H₁、H₂ 上的跡）、det(I − A)、不動點個數。
- `lefschetz_sphere(n: int, d: int)` — 
- `genus3_rotation()` — E2C.4：虧格 3 曲面繞過中間洞的鉛直軸轉 π：α₁ ↔ α₃、β₁ ↔ β₃、β₂ ↦ β₂、α₂ ↦ α₂' ~ α₂。
- `lefschetz_cross(n: int, perm, signs)` — 交叉多胞形 Sⁿ 上的帶號置換 f（單純同胚）：
- `simplicial_approx_circle(F, n_L: int=3, max_level: int=8, samples: int=64)` — T2C.1（S¹ → S¹）：F 是角度的提升（單位：圈，F(t + 1) = F(t) + deg）。L = n_L 邊形（頂點 j/n_L），
- `APPROX_F(t: float)` — A217 用的 S¹ → S¹（單位：圈）：度數 2、帶一點擺動。
- `min_edges_brute(k: int)` — k 邊形 → 三角形的所有單純映射（頂點映射，任兩點都相鄰，所以全是單純的）中最大的 |度數|。
- `hurewicz(gens: str, relators)` — T2A.1：π₁ 的交換化（AP.abelianize，sympy）vs 胞腔 H₁（自己的 Smith）。回傳 (π₁^ab, H₁)。
- `square_chain()` — T2A.1：同倫的正方形＝[v0,v1,v3] − [v0,v2,v3]，∂ = f − g ＋（左右兩條常值邊）。
- `product_chain()` — f·g ~ f + g：Δ² 投影到 [v0, v2] 上當 f·g，∂σ = g − f·g + f（[v1,v2] = g、[v0,v2] = f·g、[v0,v1] = f）。
- `horned_word(n: int)` — E2B.2：Y_0 的生成元 x 在 π₁(Y_n) = F_{2^n} 裡的字：每一代把每個生成元換成兩個新生成元的換位子 [α₁, α₂]。
- `sphere_complement(n: int, k: int)` — P2B.1(b)：H̃_i(Sⁿ − h(S^k)) = ℤ（i = n − k − 1），否則 0；回傳 i = 0..n 的秩（公式）。
- `sphere_complement_rec(n: int, k: int)` — 第二種算法：證明的歸納 H̃_i(Sⁿ − S^k) ≅ H̃_{i+1}(Sⁿ − S^{k−1})，起點 Sⁿ − S⁰ ≃ S^{n−1}。
- `complement_x1(n: int, k: int, l: int, disjoint: bool)` — 2.B 習題 1：H̃_i(Sⁿ − X)，X ≈ S^k ∨ S^l 或 S^k ⊔ S^l（k, l < n）：答案公式（回傳 i = 0..n 的秩）。
- `complement_alexander(n: int, k: int, l: int, disjoint: bool)` — 第二種算法（Alexander 對偶，2.B 習題 2 的推廣）：H̃_i(Sⁿ − X) ≅ H̃^{n−i−1}(X)；X 的同調自由，上同調秩＝同調秩。
- `odd_map_parity(k: int)` — z ↦ z^k：奇映射（f(−z) = −f(z)）⟺ k 奇；度數 k（P2B.6：奇映射的度數是奇數；偶映射的度數是偶數，2.2 習題 14）。
- `quaternion_square_roots()` — T2B.5 的反例（非交換）：四元數 i、j、k 的平方都是 −1，x ↦ x² 在 ℝP³ 上不是單射。回傳 [(名稱, x² 的分量)]。
- `screen_numbers()` — 
- `exercise_answers()` — 可算的習題答案（讀本的 ans: 與本檔的計算；check() 逐一核對）。
- `check()` — 
- `ext_cyclic_p(p: int, m: int, n: int)` — 習題 2.1.14：哪些 A = ℤ_{p^i} ⊕ ℤ_{p^j}（i ≤ j，i + j = m + n）有正合 0 → ℤ_{p^m} → A → ℤ_{p^n} → 0？

## `combkit.at_homotopy`

at_homotopy.py —— Hatcher《Algebraic Topology》第 4 章第一批（正文 4.0–4.3：同倫論）的數學（純 Python＋numpy＋sympy，不 import manim）

常數：`Z`、`O`、`PI_SPHERES_BOOK`、`PI_SPHERES`、`STABLE_STEMS_BOOK`、`STABLE_STEMS`、`BOTT_BOOK`、`BOTT`、`K_Z3_HOMOLOGY_BOOK`、`K_Z3_HOMOLOGY`、`TWO_PRIMARY_ETA`、`TWO_PRIMARY_NU`、`TWO_PRIMARY_NAMES`、`PROOF`、`FIBRATIONS`、`FIB_IMAX`、`HOPF_RHOS`、`GRID_LIP`

- `Zm(m: int)` — 
- `grp(r: int=0, *tors)` — 
- `parse_book(s: str)` — 書的寫法 → 群："0"、"Z"、"Z12"、"ZxZ12"、"Z24xZ3"、"Z2xZ2"、"Z2^3"、"Z480xZ2"。
- `book_tex(s: str)` — 書的寫法照抄成 TeX（ℤ×ℤ_12、ℤ_24×ℤ_3、ℤ_2^3）。只在 A401「書的寫法 vs 不變因子」並列一次用。
- `order(G)` — 
- `is_finite(G)` — 
- `p_part(G, p: int)` — 撓部分的 p 部分：ℤ_{p^a} 的指數 a（由大到小）。
- `primes_of(G)` — 
- `odd_part(G)` — 去掉自由部分與 2-撓：奇數階的撓部分（質數冪形式）。
- `is_quotient(G, H)` — H 是 G 的商（有映成 G → H）？秩 H ≤ 秩 G，且對每個 p，(H 的 p-分割，自由部分算 ∞) 逐項 ≤ (G 的)。
- `is_subgroup(H, G)` — H 同構於 G 的子群？秩 H ≤ 秩 G，且 H 的撓（p-分割）逐項 ≤ G 的撓。
- `tor(G, H)` — Tor(G, H)（f.g. 交換群）：⊕ ℤ_gcd(a, b)（a、b 跑兩邊的撓係數）。
- `tensor(G, H)` — 
- `two_primary_columns(imax: int=11)` — 每欄 ₂π^s_i 的鏈長（ℤ_{2^h} 的 h；自由的 ℤ 記成 None＝一整串往上）。由 STABLE_STEMS 算。
- `proof_status(i: int, n: int)` — "書證"（第 4 章正文或附加主題證明了這一格的值）或 "引用"。
- `pi(i: int, n: int)` — π_i(Sⁿ)。表內查表；表外：i < n → 0（C4.9）；n = 1、i ≥ 2 → 0（P4.1）；n ≥ i+2（穩定範圍）→ π^s_{i−n}；
- `pi_tex(i: int, n: int)` — 
- `htex(Gs)` — 
- `freudenthal(i: int, n: int)` — C4.24：Σ: π_i(Sⁿ) → π_{i+1}(S^{n+1}) 在 i < 2n−1 同構、i = 2n−1 映成。
- `suspension_checks()` — 表裡每一支 (i, n) → (i+1, n+1)：iso 的兩端同構、onto 的右端是左端的商。回傳 {(i, n): 種類}。
- `stable_from(k: int)` — 
- `stable_diagonal(k: int)` — 表中的第 k 條對角線 [(n, π_{n+k}(Sⁿ))]（n+k ≤ 12）。
- `table_patterns()` — 
- `les_check(seq, bounded=(True, True))` — seq = 群的串列（依箭頭方向）。依 0 切段；bounded[0] = False 時第一段（還沒碰到 0）不檢查（窗口外還有東西），bounded[1] 同理。
- `lattice_exact(RG, F, RH, Gm, RK)` — G = ℤ^a/Im RG →F→ H = ℤ^b/Im RH →Gm→ K = ℤ^c/Im RK 在 H 正合？（Im F + Im RH = {y : Gm y ∈ Im RK}；Smith 求核、ACo.in_lattice 判定）
- `pi_cp(i: int, n: int)` — ℂPⁿ（n = ∞ 用 math.inf）：纖維化 S¹ → S^{2n+1} → ℂPⁿ（E4.44）⇒ π_1 = 0、π_2 = ℤ、π_i = π_i(S^{2n+1})（i ≥ 3）。
- `pi_hp_inf(i: int)` — ℍP^∞：S³ → S^∞ → ℍP^∞ ⇒ π_i = π_{i−1}(S³)（E4.50）。
- `pi_rp(i: int, n: int)` — ℝPⁿ（n ≥ 2）：π_1 = ℤ_2，π_i = π_i(Sⁿ)（i ≥ 2，覆疊 P4.1）。
- `pi_so(i: int, n: int)` — π_i(SO(n))：SO(1) = 點、SO(2) = S¹、SO(3) = ℝP³（萬有覆疊 S³）、SO(4) ≅ S³ × SO(3)（同胚，書外）。
- `pi_u(i: int, n: int)` — U(1) = S¹、U(2) ≅ S¹ × S³（同胚，書外）。
- `pi_classical(G: str, n: int, i: int)` — 穩定範圍（E4.55 的三個纖維叢）：O(n)：i < n−1；U(n)：i < 2n；Sp(n)：i < 4n+2 ⇒ 等於 BOTT。
- `pi_sp2(i: int)` — 
- `fibration_les(name: str, imax: int=None)` — [(i, π_iF, π_iE, π_iB)]，i = imax..0（π_0 當群：離散纖維記成它的點數的循環群，只用來數）。
- `fibration_seq(name: str, imax: int=None)` — 攤平：π_imax F → π_imax E → π_imax B → π_{imax−1} F → … → π_0 B。
- `stiefel_conn(field: str, n: int, k: int)` — 遞迴：V_1(F^k) = S^{dk−1}（(dk−2)-連通）；V_{n−1}(F^{k−1}) → V_n(F^k) → S^{dk−1} 的長正合序列 ⇒ 連通度 = min(纖維, 底空間)。
- `stiefel_conn_formula(field: str, n: int, k: int)` — E4.53：V_n(ℝ^k) (k−n−1)-、V_n(ℂ^k) (2k−2n)-、V_n(ℍ^k) (4k−4n+2)-連通。
- `cp_killing(kmax: int=4)` — 從 S² = ℂP¹ 開始殺 π_{≥3}：ℂP^k 在 3..2k 的 π 全 0、第一個非 0 是 π_{2k+1} = ℤ（纖維化 S¹ → S^{2k+1} → ℂP^k）
- `hopf(z0, z1)` — 
- `hopf_s2(z0, z1)` — (z0, z1) ∈ S³ ↦ (2 z0 z̄1, |z0|² − |z1|²) ∈ S² ⊂ ℝ³（＝ z0/z1 的反立體投影）。
- `w_to_s2(w)` — ℂ ∪ ∞ → S²：w ↦ (2w, |w|² − 1)/(|w|² + 1)（∞ ↦ 北極）。
- `hopf_fiber(w, N: int=120)` — p⁻¹(w)：(z0, z1) = e^{it}(w, 1)/√(1+|w|²)（w = ∞：(e^{it}, 0)）；t 等分 N 段、首尾相同（N+1 點）。
- `to_r4(z0, z1)` — 
- `stereo(p4)` — 從 (z0, z1) = (0, 1)（ℝ⁴ 的 (0,0,1,0)）立體投影：(x1, x2, x4)/(1 − x3)。
- `hopf_fiber_r3(w, N: int=120)` — 
- `torus_point(rho: float, a: float, b: float)` — T_ρ 上的點：r0 = ρ/√(1+ρ²)、r1 = 1/√(1+ρ²)、(z0, z1) = (r0 e^{ia}, r1 e^{ib})，立體投影到 ℝ³。
- `torus_fibers(rho: float, k: int, N: int=120, phase: float=0.0)` — T_ρ 上 k 條纖維（θ0 − θ1 = 常數 = phase + 2πj/k，斜率 1）＝ hopf_fiber(ρ e^{i(phase+2πj/k)})。
- `circle_fit(pts)` — 3D 點是不是一個圓：平面（最小奇異值）、中心（平面上最小平方擬合）、半徑偏差。
- `linking_gauss(c1, c2)` — Gauss 環繞積分（本檔自己的寫法：每段用端點的梯形近似，與 AP.linking_gauss 的中點法互為對照）。
- `hopf_linking(w1=1.0 + 0j, w2=-1.0 + 0j, N: int=240)` — 
- `hopf_invariant_eta()` — η：Hopf 不變量 = 兩條纖維的環繞數（書外，4.B）vs C_η = ℂP² 的 α² = 1·β（AH.cw_cp 的胞腔＋ℂP² 的環）。
- `whitehead_square(n: int=2)` — [ι_n, ι_n]：S^{2n−1} → Sⁿ 黏出 J_2(Sⁿ) 的 2n 胞腔；H = α² 的係數。
- `wedge_pi(attach)` — E4.29：X = ⋁ Sⁿ_α ∪ e^{n+1}_β，attach = 每個 β 一行（[φ_β] 在 ⊕ℤ 的座標）⇒ π_n(X) = ⊕ℤ / ⟨[φ_β]⟩（AH 自己的 Smith）。
- `wedge_pi_sympy(attach)` — 
- `hurewicz_cells(attach, n: int=2)` — 同一個 X 的胞腔同調 H_n（AH.ChainComplex，d_{n+1} = 黏貼映射的度數矩陣）。
- `laurent_quotient(coeffs)` — ℤ[t^{±1}]/(p)，p = Σ coeffs[k] t^k（4.2 X10、E4.35）。π′_n = π_n/(t−1) = ℤ/p(1)；
- `laurent_eval_check(coeffs, N: int=6)` — 第二種算法（一次多項式 a t + b，gcd(a,b) = 1）：t ↦ r = −b/a 的求值 ℤ[t^{±1}] → ℚ，核 = (p)；
- `cover_window(N: int=3)` — E4.27：S¹ ∨ Sⁿ 的萬有覆疊＝ℝ，每個整數掛一顆 Sⁿ；窗口 [−N, N] 裡的球數。
- `wedge_pi3_rank(k: int)` — 
- `wedge_pi3_count(k: int)` — E4.52：π_3(⋁_k S²) 的基 = k 個 Hopf 映射（π_3(∏S²) = ⊕π_3(S²)）＋ ∏S² 的 4 胞腔 e²_α×e²_β（α < β）的黏貼映射：逐一數。
- `moore_pi(m: int, n: int)` — M(ℤ_m, n) = Sⁿ ∪_m e^{n+1}：π_n = ℤ/m（E4.29）。
- `e435_homology(n: int=2)` — E4.35：X = (S¹ ∨ Sⁿ) ∪ e^{n+1}，黏貼 2t − 1：胞腔邊界的度數 2 − 1 = 1 ⇒ H_*(X) = H_*(S¹)。
- `rp_action_sign(n: int)` — ℝPⁿ：π_1 = ℤ_2 的生成元在 π_n(ℝPⁿ) = π_n(Sⁿ) = ℤ 上乘以對蹠映射的度數（4.2 X2）。
- `torus_homology(n: int)` — Tⁿ（K(ℤⁿ,1)）：秩 C(n, i)（Künneth）vs 胞腔張量積（AH：S¹ 的胞腔鏈複形 n 次張量）。
- `rp2_vs_s2rpinf(N: int=5)` — ℝP² 與 S²×ℝP^∞（π_* 同構，H_* 不同）：H_0..H_N。S²×ℝP^∞：Künneth（Tor 項）vs 胞腔張量積（AH：S² ⊗ ℝP^{N+2}）。
- `mobius_pi1(N: int=400, R: float=1.6, w: float=0.5)` — Möbius 帶 ≃ 中心圓：中心圓的包含在 π_1 上是 ×1、邊界圓是 ×2（E4.43 的帶子；繞 z 軸的繞數 = 收縮到中心圓後的度數）。
- `GRID_F(s, t)` — L4.10 示意用的 f: I² → e² ≅ ℝ²（本系列取的）：f = 4.5·(s − ½, t − ½) + 0.2·(sin 2πt, sin 2πs)。
- `cellular_grid(N: int=18, M: int=21)` — L4.10 的網格（Hatcher 的 B_1 ⊂ B_2：半徑 1、2）：K_1 = 碰到 f⁻¹(B_1) 的方格、K_2 = 碰到 K_1 的方格（含只碰一角）。
- `grid_preimage_curve(r: float, n: int=96)` — f⁻¹(∂B_r) ⊂ I²（f = GRID_F 近似相似變換，對 (½, ½) 是星形）：每個方向二分法解 |f(½ + ρ(cos φ, sin φ))| = r；回傳 (n+1)×2，首尾相同。
- `grid_pl_image(N: int=18, cells=None)` — K_1（或給定的方格）的 PL 化：每個方格沿 (i,j)–(i+1,j+1) 切成兩個三角形，頂點的像 f(v)；回傳 [三角形的三個像點 (2D)]。
- `pl_sphere_curve(n: int=16)` — A405 的白板例：f: S¹ → S²（一條繞來繞去的曲線，本系列取的）在 n 個點取樣，PL 化成 n 段大圓弧；找一個沒被碰到的點 p。
- `pl_sphere_polyline(n: int=16, per: int=7)` — pl_sphere_curve(n) 的 n 段大圓弧，每段 per 個點（含起點），首尾相同：(n·per+1)×3（n = 16、per = 7 → 113 點，畫圖用）。
- `cw_conn_pair(cell_dims, n: int)` — C4.12：X − A 的胞腔維數都 > n ⇒ (X, A) n-連通。
- `hurewicz_examples()` — 第一個非 0 的 π_n 與 H_n（T4.32）：π 由 E4.29／表／覆疊算，H 由 AH 的胞腔鏈複形算。
- `kg1_examples()` — K(G,1)：H_1 = G^{ab}（n = 1 的 Hurewicz，A215）。算法一：胞腔 H_1（AH）；算法二：AP 交換化或直接寫出的 G^{ab}。
- `rep_examples()` — T4.57：⟨X, K(G,n)⟩ = Hⁿ(X;G)：直接上同調（ACo.cohomology）vs UCT（ACo.uct）。
- `maps_to_spheres()` — 4.3 X5：n 維 CW 複形 X：[X, Sⁿ] = Hⁿ(X;ℤ)（直接 vs UCT）。
- `x431(N: int=7)` — 4.3 X1：ℝP^∞ → ℂP^∞（H² 的生成元的拉回）：H̃_*(ℝP^∞) 只在奇數維非 0、H̃_*(ℂP^∞) 只在偶數維 ⇒ 在 H̃_* 上為 0；
- `z2_mul(p: dict, q: dict)` — 𝔽_2[x, y] 的乘法：多項式 = {(a, b): 1}（係數 mod 2）。
- `gamma_powers(k: int=0, mmax: int=4)` — γ = x^{2k}(x²y + xy²) 的冪 γ^m 的項數（都 > 0：在多項式環 𝔽_2[x,y] 裡），m = 1..mmax。
- `kz3_mod_p_betti(p: int)` — K(ℤ,3) 的 H^i(;ℤ_p) 維數（i = 0..12），由書的整數同調表 + UCT：秩 + #(p | 撓 at i) + #(p | 撓 at i−1)。
- `poincare_mod2_kz3(dmax: int=12)` — H*(K(ℤ,3);ℤ_2) = ℤ_2[x_3, x_5, x_9, x_17, …]（書 p. 404，Serre）。
- `poincare_mod3_kz3(dmax: int=12)` — 書外（Cartan）：H*(K(ℤ,3);ℤ_3) 在 ≤ 12 維 = Λ[x_3, y_7] ⊗ ℤ_3[z_8]（下一個生成元在 19 維以上）。
- `postnikov_stages(pis: dict, nmax: int, imax: int=None)` — pis = {i: π_i(X)}；X_n 保留 π_{i ≤ n}、殺掉 π_{i > n}（E4.16）。回傳 {n: [π_1(X_n), …, π_imax(X_n)]}。
- `s2_tower(nmax: int=4, imax: int=4)` — 
- `k_invariant_group_s2()` — k_2 ∈ H⁴(X_2; π_3 S²) = H⁴(ℂP^∞; ℤ)（ℂP^∞ 的 4 維上同調只看 5-骨架以內：ℂP³）。
- `s3_cpinf_vs_s2(imax: int=12)` — E4.51：S² 與 S³×ℂP^∞ 的 π_i 一樣（P4.2 的乘積），H_* 不一樣（H_3：0 vs ℤ；Künneth vs 胞腔張量積）。
- `obstruction_disk(d: int, N: int=801)` — S¹ →(z^d) S¹ 延拓到 D²：阻礙 = d ∈ H²(D², S¹; ℤ) = ℤ。算法一：胞腔（黏貼映射度數 1 × d）；算法二：數值繞數。
- `obstruction_rp2(d: int, N: int=801)` — ℝP¹ →(度數 d) S¹ 延拓到 ℝP²：2-胞腔的黏貼映射繞 ℝP¹ 兩次 ⇒ 合成的度數 = 2d（胞腔阻礙）；數值：z ↦ z^{2d}。
- `p_ruler(p: int, imax: int=19)` — p. 387：ℤ_{p^{m+1}} ⊂ ₚπ^s_{2j(p−1)−1}，p^m ∥ j（p 奇）。回傳 {維數: p 部分的階}。
- `ruler_vs_table(imax: int=19)` — 每個奇質數 p ≤ imax+1：表的 p 部分的最大循環因子 vs 尺；回傳不由尺說明的 p 部分（應只有 3 在 10、13 維：β_1、α_1β_1）。
- `im_j_order(k: int)` — （書外）Im J ⊂ π^s_{4k−1} 的階 = B_{2k}/4k 的分母（Adams）。
- `im_j_formula(k: int)` — 第二種：2 部分 2^{ν_2(4k)+1}（二進尺）× 每個 (p−1) | 2k 的奇質數 p 的 p^{ν_p(k)+1}（p 進尺）。
- `eta_cubed()` — η³ 是 2 階元（2η = 0），而 ℤ_24、ℤ_8 都只有一個 2 階元：m/2 ⇒ ℤ_24 裡 η³ = 12ν、₂π^s_3 = ℤ_8 裡 η³ = 4ν。
- `graded_sign(i: int, j: int)` — 
- `screen_numbers()` — 
- `check()` — 

## `combkit.at_pi1`

at_pi1.py —— Hatcher《Algebraic Topology》第 1 章（基本群；含 1.A、1.B）的數學（純 Python＋numpy＋sympy，不 import manim）

常數：`PI`、`TAU`、`FREEHAND`、`P_A104`、`R_A104`、`_R90`、`H_A104_C`、`BU_POINT`、`TETRA_NORMALS`、`APART_CENTERS`、`APART_RADIUS`、`_SANOV`、`D_INF_REP`、`KLEIN_RELATORS`、`QUAT`、`PRESENTATIONS`、`B3_SL2`、`BOOK_COVERS`、`BOOK_BASES`、`BOOK_SHEETS`、`BOOK_NORMAL`、`_DIR`

- `omega(n, s)` — ω_n(s) = e^{2πins}（T1.7）。
- `helix_point(s)` — 螺旋線 s ↦ (cos 2πs, sin 2πs, s)；往下投影就是 p: ℝ → S¹。
- `lift_turns(z)` — 迴圈（複數陣列，z[0] 在正實軸上）沿 p: ℝ → S¹ 的提升，從 0 起；單位：圈。
- `winding_unwrap(z)` — 繞數，算法一：沿迴圈把輻角展開（提升的終點）。
- `winding_integral(z)` — 繞數，算法二：(1/2πi)∮dz/z 的中點法（Σ Δz / z_mid）。
- `loop_product(f, g)` — f·g：前半段走 f（兩倍速），後半段走 g（書 p. 26）。f(1) = g(0)。
- `loop_inverse(f)` — 
- `poly_loop(coeffs, r, n=721)` — 
- `poly_winding(coeffs, r, method='unwrap', n=2001)` — |z| = r 在多項式下的像繞 0 幾圈。unwrap：展開輻角；argument：(1/2πi)∮p'/p dz；roots：numpy 的根中 |z| < r 的個數。
- `fta_loop(coeffs, r, s)` — 書 T1.8 的 f_r(s) = (p(re^{2πis})/p(r)) / |p(re^{2πis})/p(r)|（S¹ 上、基點 1 的迴圈）。
- `fta_bound(coeffs)` — 
- `brouwer_ray(x, hx)` — 從 h(x) 經 x 的射線離開 D² 的點 r(x)（解 |h + t(x − h)| = 1, t ≥ 1）。
- `brouwer_ray_bisect(x, hx, iters=60)` — 
- `H_A104(x)` — A104 的例子 h: D² → D²：h(x) = ½·(旋轉 90°)x + (0.3, 0.1)（|h(x)| ≤ 0.5 + 0.32 < 1）。
- `brouwer_fixed_point(method='linear')` — H_A104 的不動點：linear 解 (I − ½R)x = c；iterate 迭代（壓縮映射，比例 ½）。
- `BU_F(p)` — 一個具體的 f: S² → ℝ²：f(x, y, z) = (x + 0.6z + 0.3y², y − 0.5z + 0.4xz)。奇部分 (x + 0.6z, y − 0.5z)。
- `bu_search(n=181)` — 格點搜尋 |f(x) − f(−x)| 的最小值（上半球，z ≥ 0）。
- `odd_loop(q, wiggle=0.12)` — h(s) = exp(2πi(q s + wiggle·sin 4πs))：q 奇數時 h(s + ½) = −h(s)（奇映射在赤道上的像）。
- `tetra_face(x)` — S² 上的點屬於四面體哪一面的徑向投影（閉集 A_i = {x : ⟨x, n_i⟩ 最大}）。
- `tetra_cover_ok(x, tol=1e-12)` — x 與 −x 不在同一個閉集裡（⟨x, n_i⟩ 的最大值 > 0 > 最小值，因為 Σn_i = 0）。
- `circle_A(n=120, R=1.0)` — 
- `b_loop(k, n=120, R=1.0, r=0.4)` — B_k：環面 (R, r) 上經度 1 圈、經圓 k 圈的曲線，對 A（核心圓）的環繞數 k；k = 0 是 A 外面的同心圓。
- `BORROMEAN(n=120)` — 三個互相垂直的橢圓（半軸 2、1）：任兩個不互鎖，三個拆不開。
- `hopf_pair(n=120)` — 互鎖的 A、B（Hopf 環）：A 在 xy 平面（圓心原點），B 在 xz 平面（圓心 (1, 0, 0)）。
- `apart_AB(n=120)` — 
- `apart_C(n=240)` — A、B 拉開時的 C：t = 0, 1/4, 1/2, 3/4 依序往下穿 A、往下穿 B、往上穿 A、往上穿 B ⇒ 字 aba⁻¹b⁻¹（書 p. 23）。
- `torus_knot(m, n, N=240, R=1.6, r=0.6)` — K_{m,n}：z ↦ (z^m, z^n)，經度（繞 z 軸）m 圈、經圓 n 圈（AC.torus_point(u, v) 的 u = 2πms、v = 2πns）。
- `linking_gauss(c1, c2)` — Gauss 環繞積分 (1/4π)∮∮ (r1 − r2)·(dr1 × dr2)/|r1 − r2|³（中點法）。
- `crossings(c1, c2=None, axis=2)` — 投影（沿 axis 看，預設從 +z 往下看）的交叉點：[(點, 上面的曲線 0/1, 符號, i, j)]；c2 省略就是自交叉。
- `linking_crossings(c1, c2)` — 環繞數＝兩條曲線之間交叉點符號和的一半。
- `min_self_distance(c, skip=3)` — 
- `min_distance(c1, c2)` — 
- `disk_word(curve, disks, letters='ab')` — 曲線穿過 z = 0 平面上的圓盤（(圓心, 半徑)）的順序：往下穿＝小寫、往上穿＝大寫。
- `assoc_phi(s)` — f·(g·h) = ((f·g)·h)∘φ 的 φ：過 (0,0)、(1/2,1/4)、(3/4,1/2)、(1,1)，斜率 1/2、1、2。
- `v_homotopy(f)` — f·f̄ ≃ c 的同倫 H(s, t) = f(min(2s, 2 − 2s, 1 − t))（書：f_t 在 [0, 1−t] 是 f、之後停住；h_t = f_t·f̄_t）。
- `v_homotopy_book(f)` — 同一個同倫照書的定義逐步組出來：f_t(u) = f(min(u, 1 − t))、h_t = f_t · \bar f_t。
- `V_REGION(s, t)` — V 形把 I×I 分成三塊："left"（H = f(2s)，與 t 無關）、"right"（f(2 − 2s)）、"top"（f(1 − t)，與 s 無關）。
- `line_homotopy(f0, f1)` — 
- `A102_F(s)` — A102 的例子道路：(3s, sin πs)（從 (0, 0) 到 (3, 0)）。
- `parse(word: str)` — "b^4a^5b^2a^{-3}" → "bbbbaaaaabbAAA"（約化）；也收 (ab)^2、a'。
- `reduce(w: str)` — 
- `reduce_steps(w: str)` — 自由約化時被消掉的位置對 (i, j)（原字的編號），依消去的先後；給「字的方塊列」動畫。
- `is_reduced(w: str)` — 
- `inv(w: str)` — 
- `mul(*ws)` — 
- `exp_sum(w: str, g: str)` — 
- `syllables(w: str)` — "bbbbaaaaabbAAA" → [("b", 4), ("a", 5), ("b", 2), ("a", -3)]。
- `word_tex(w: str)` — TeX：b^{4}a^{5}b^{2}a^{-3}（指數 1 省略）；空字是 e。
- `sanov(w: str)` — F(a, b) → SL(2, ℤ) 的忠實表示（Sanov）：a ↦ [[1,2],[0,1]]、b ↦ [[1,0],[2,1]]；回傳 4 元組。
- `left_action(g: str, w: str)` — 書上證結合律用的 L_g：約化字的集合 W 上的左乘（一個字母一個字母地乘上去再約化）。
- `fp_reduce(w, orders: dict)` — 自由積的約化：w = [(生成元, 指數)]；同一個因子相鄰就合併、指數模 order、0 就刪掉。回傳約化後的 tuple。
- `fp_elements(orders: dict, L: int)` — 長度（音節數）≤ L 的約化字（ℤ₂*ℤ₂：e, a, b, ab, ba, aba, bab, abab, baba）。
- `d_inf_matrix(w)` — 
- `relation_matrix(relators, gens)` — 
- `abelianize(relators, gens: str)` — ⟨gens | relators⟩ 的交換化 ≅ ℤ^rank ⊕ ⊕ℤ_{d_i}（sympy Smith 標準形；對角元取絕對值）。回傳 (rank, [d_i > 1])。
- `hom_count(relators, gens: str, k: int)` — |Hom(G, ℤ_k)|：暴力數 x ∈ (ℤ_k)^{gens} 使每個關係子的指數和 ≡ 0。
- `hom_count_predicted(rank, torsion, k)` — 
- `ab_tex(rank, torsion)` — 
- `coset_enumerate(relators, gens: str, subgroup=(), limit=200000)` — Todd–Coxeter（HLT 法＋重合處理）：⟨gens | relators⟩ 中子群 ⟨subgroup⟩ 的陪集。回傳 (指數, {字母: 置換})。
- `matrix_group_order(mats, mod=None, limit=10000)` — 矩陣生成的群的階（閉包；mod 給了就模 mod）。第二種算法，與 Todd–Coxeter 對照。
- `surface_relator(g: int)` — 
- `surface_gens(g: int)` — 
- `nonorientable_relator(g: int)` — 
- `torus_knot_relator(m: int, n: int)` — 
- `trefoil_wirtinger()` — 三葉結的 Wirtinger 表示（習題 1.2.22）：生成元 x, y, z，關係 xyx⁻¹ = z、yzy⁻¹ = x、zxz⁻¹ = y。
- `cube_graph()` — 
- `suspension_three()` — 三點 a, b, c 的懸垂（θ 圖：兩個錐點、三條弧）。A_x = X − {x} ≃ S¹；兩兩交集可縮；三個交集＝兩個錐點，不連通。
- `lines_complement_rank(n: int, method='chi')` — 習題 1.2.4：ℝ³ 去掉 n 條過原點的直線 ≃ S² 去掉 2n 點。chi：1 − χ（χ = 2 − 2n）；graph：平面去 2n − 1 點 ≃ 2n − 1 個圓的楔和。
- `torus_knot_invariants(m: int, n: int)` — G_{m,n} = ⟨a, b | a^m = b^n⟩：交換化；G/C ≅ ℤ_m*ℤ_n 的交換化（階 mn）與最大撓階 max(m, n) ⇒ 讀回 {m, n}。
- `mat_word(w: str, rep: dict)` — 
- `vk_grid(m: int=4, n: int=3, stagger: bool=True)` — van Kampen 證明的 I×I 切法（p. 45）：n 列（由下而上），每列切成長方形 R_1, R_2, …（由左而右）；stagger 時奇數列的直線錯開半格，
- `vk_gamma(rects, r: int)` — γ_r：把 R_1…R_r 與其餘隔開的折線，從左邊 (0, y) 走到右邊 (1, y')（F 限制在 γ_r 上是基點的迴圈）。
- `vk_max_overlap(rects, method='corners')` — 一點最多落在幾個（閉）長方形裡。corners：只看長方形的角；grid：所有直線座標的交點（超集合）。
- **class `Cover`** — 有限葉的覆疊 ⇔ 生成元的置換（書 p. 68）。v 沿 g 邊走到 perms[g][v]；沿 G（反向）走到逆置換。字 w 從 v 出發的提升終點 = act(v, w)。
  - `.step(v, x)` — 
  - `.act(v, w)` — 
  - `.closes(w, v=None)` — 
  - `.edges()` — 
  - `.spanning_tree(root=None)` — BFS 極大樹：{頂點: 從基點沿樹走到它的字}；字母順序 a, A, b, B, …
  - `.tree_edges()` — 
  - `.schreier_basis()` — 極大樹 T 以外的每條邊 v —g→ u 給一個基元素 γ_v g γ_u⁻¹（P1A.2；個數 = E − V + 1 = 1 + n(r − 1)）。
  - `.rank()` — 
  - `.canonical(v=None)` — 以 v 為基點、BFS 重新編號後的置換：兩個有基點的覆疊同構 ⇔ canonical 相等。
  - `.components()` — 
  - `.is_connected()` — 
  - `.deck_group()` — deck 變換（保持標號與方向的自同構）：把基點送到 v、canonical 相同的 v 各給一個；回傳置換的串列。
  - `.is_normal()` — 
  - `.monodromy()` — ⟨perms⟩ 產生的置換群（右作用的閉包）。
  - `.centralizer()` — 與每個生成元置換可交換的置換（暴力；n ≤ 7）＝deck 群（第二種算法）。
- `perm_order(p)` — 
- `perm_cycles(p)` — 置換的循環個數（含不動點）。
- `group_type(perms)` — 小群的名字（由階與元素的階）：1、Z2、Z3、Z4、Z2xZ2、…
- `stallings(words, gens='ab')` — Stallings 摺疊：把每個字畫成基點上的花瓣，再把同一點出發、同標號的邊合併。結果是子群 ⟨words⟩ 的核心圖；
- `stallings_rank(C: Cover)` — 
- `book_basis(k, N=2)` — BOOK_BASES[k] 的字（(10)、(11) 取 |n| ≤ N）。
- `infinite_cover(k)` — (10)–(14) 的規則 step(v, 字母)、基點。(10)(11)：頂點是整數、b 往右一格；(12)–(14)：核心圖＋往外長的樹（頂點 = (核心頂點, 約化字)）。
- `ball(step, base, radius, letters='aAbB')` — 從基點沿 step 走 ≤ radius 步能到的頂點與邊 (v, u, 標號)（截斷的無限覆疊）。
- `closes_inf(step, base, w)` — 
- `ball_schreier(step, base, radius)` — 截斷的覆疊上的 Schreier 生成元：BFS 樹以外、兩端都在球內的邊。
- `line_schreier(k, verts)` — (10)、(11)：極大樹取 b 那條線（γ_v = b^v），每條 a 邊 v → a(v)（v ∈ verts）給 b^v a b^{−a(v)}。
- `normal_in_window(step, base, radius=2, L=4)` — 球內每個頂點 v：長度 ≤ L 的字在 v 閉合 ⇔ 在基點閉合（H_v = H）。
- `cover_layout(k, radius=3)` — 畫 p. 58 第 k 個覆疊用的資料：pos（頂點座標，約在 [−1.6, 1.6]×[−1, 1]）、edges [(v, u, 標號)]、base（頂點編號）、
- `transitive_pairs(n: int)` — Σ_n × Σ_n 中生成可遞子群的置換對 (a, b)。
- `count_covers(n: int)` — S¹∨S¹ 的連通 n 葉覆疊。pointed：有基點（＝指數 n 的子群）；unpointed：無基點（＝共軛類）。暴力：canonical 形式去重。
- `cover_representatives(n: int)` — S¹∨S¹ 的連通 n 葉覆疊，每個同構類（無基點）取一個代表：[(Cover, 有基點的個數＝不同的 canonical 數)]。
- `cover_ring_layout(n: int, radius: float=0.8)` — n 個頂點放在圓上（0 號在最下面）。
- `hall_count(n: int, r: int=2)` — F_r 的指數 n 子群個數（M. Hall 1949 遞迴）：a_n = n(n!)^{r−1} − Σ_{k<n} ((n−k)!)^{r−1} a_k。
- `circle_covers(n: int)` — S¹ 的 n 葉覆疊 ↔ Σ_n 的共軛類（循環型）：[(循環型, 分支數)]。
- `schreier_rank(n: int, r: int=2)` — 
- `fractal_tree(levels: int, lam: float=1 / 3)` — p. 59：字 w（約化）的頂點在 Σ_k dir(w_k)·(1 − λ)λ^{k−1}；第 k 層的頂點往外的半段長 λ^k。
- `tree_counts(levels: int)` — 第 n 層的新頂點數：列舉約化字 vs 公式 4·3^{n−1}（回傳列舉的結果）。
- `segments_cross(segs)` — 線段（(p, q)）兩兩真相交（不共端點）的對數。
- `bipartite_tree(m: int, n: int, depth: int, root_degree=None)` — T_{m,n}（E1.35）：根是 A 型（度 m），A 型與 B 型（度 n）交替。回傳 layers（各層頂點數）、parent、kind、pos（放射狀）。
- `bipartite_layers_formula(m, n, depth)` — 
- `lattice_cover(N: int)` — F₂' 的覆疊＝ℤ² 格子（a 往右、b 往上）；極大樹＝x 軸 ∪ 所有直線（習題 1.A.6）。回傳 (step, base)。
- `commutator_basis(M: int, N: int)` — {a^m b^n a b^{−n} a^{−m−1} : |m| ≤ M, 1 ≤ |n| ≤ N}（書的答案）。
- `lattice_schreier(M: int, N: int)` — 格子 [−M, M]×[−N, N] 上，用「x 軸＋直線」的樹算 Schreier 生成元（不在樹上的 a 邊）。
- `sinf_contract(x, t)` — E1B.3：t ∈ [0, 1]：f_t = (1 − t)x + t·(0, x1, x2, …)；t ∈ [1, 2]：g = (2 − t)·shift(x) + (t − 1)e₁（未正規化；x 的最後一格必須是 0）。
- `sinf_min_norm(x, n=2001)` — 
- `sinf_lower_bound(x)` — 第一段 |f_t|² ≥ (1−t)² + t² − 2t(1−t)|⟨x, Sx⟩| 的最小值（|⟨x, Sx⟩| < 1 ⇒ > 0）；第二段 ≥ min((2−t)², …) 的下界 1/2。
- `bar_simplices(m: int, n: int)` — Bℤ_m 的 n 維單形 [g1|…|gn]（g_i ∈ ℤ_m）：共 m^n 個。
- `bar_face(s, i, m)` — d_i[g1|…|gn]：i = 0 去掉 g1；i = n 去掉 gn；其他把 g_i、g_{i+1} 相乘（ℤ_m 裡相加）。
- `bar_boundary(chain: dict, m: int)` — 
- `eg_simplices_count(m: int, n: int)` — EG 的 n 維單形 [g0, …, gn] 的個數 m^{n+1}；G 自由作用 ⇒ BG 有 m^{n+1}/m 個。
- `bs_affine(w: str)` — BS(1,2) = ⟨a, b | bab⁻¹a⁻²⟩ → 仿射映射（作用在 x 上，左邊的字母最後作用）：a: x ↦ x + 1、b: x ↦ 2x。回傳 (斜率, 截距)（Fraction）。
- `graph_of_groups_degree(indices)` — Bass–Serre 樹的頂點度數＝Σ 邊群在頂點群裡的指數（BS(1,2)：1 + 2 = 3）。
- `cover_chi(n: int, chi: int)` — 
- `screen_numbers()` — A101–A117 畫面上的每一個數字（場景的 check_math() 只 assert 自己用到的那些）。
- `check()` — 

## `combkit.at_stable`

at_stable.py —— Hatcher《Algebraic Topology》第 4 章第二批（附加主題 4.A–4.L）的數學（純 Python＋numpy＋sympy，不 import manim）

常數：`Z`、`O`、`LETTERS`、`S3`、`OCTA_MODEL`、`HOPF_MAPS`、`ADAMS`、`PC3_EXAMPLES`、`TETRA_V`、`DUALITY_TABLE`、`SPLIT_EXAMPLES`、`A1_WORDS`、`A1_NAMES`、`A1_POS`

- `htex(Gs)` — 
- `reduced_count(L: int)` — F_2 裡長 L 的約化字（＝基點類 ⟨S¹, S¹∨S¹⟩ = π_1 中長 L 的元素）：窮舉（AP.is_reduced）vs 4·3^{L−1}。
- `cyc_reduced_count(L: int)` — 
- `conj_classes(L: int)` — 自由類 [S¹, S¹∨S¹] = F_2 的共軛類；每類有唯一的循環約化字（差一個旋轉）。窮舉：最小旋轉的個數；公式：項鍊 (1/L)Σ_{e|L} φ(L/e) c_e。
- `s3_classes(k: int)` — [⋁_k S¹, K(S_3,1)] = Hom(F_k, S_3)/共軛（4.A X2）：Hom 的個數 6^k；軌道數：窮舉 vs Burnside (1/6)Σ_g |C(g)|^k。
- `z_complex()` — 4.A X5(a)（n = 3）：Z = (S¹∨S¹)³ ∩ {Σθ = 0}。8 個 3-環面 v = (s0,s1,s2) ∈ {a,b}³（↔ 立方體頂點）各切出一個 2-環面＝兩片三角形
- `z_homology()` — 
- `slab_volumes(m: int=3)` — 立方體 [0,1]^m 被 L = Σx_i 的整數平面切成 m 片（p. 424 的圖：m = 3 被 L = 1, 2 切成 3 片）；第 k 片的體積：Euler 數 A(m, k−1)/m! vs Irwin–Hall。
- `hopf_table()` — H(f)：常值映射 0（C_f = Sⁿ∨S^{2n}，α 只在 Sⁿ 上）、三個 Hopf 映射 1（C_f 的環 ℤ[α]/(α³)）、[ι_n,ι_n] 的 H = 2（n 偶）、0（n 奇）。
- `pre_curve(k: int, w: complex=1.0, N: int=400)` — {(z0, z1) ∈ S³ : z0^k = w·z1}（度數 k 的 S³ → S³，(z0,z1) ↦ (z0^k, z1)/‖·‖，再接 Hopf 映射後，w 的原像）的立體投影（N+1 點）。
- `x1_composition(k: int, N: int=120)` — 4.B X1：H(η∘f) = deg f·H(η) = k；H(g∘η) = (deg g)²·H(η) = k²（g(z) = z^k）。算法二：原像的 Gauss 環繞數（書外：H = 環繞數）。
- `z_summands(nmax: int=6)` — C4B.2：n 偶 ⇒ π_{2n−1}(Sⁿ) 有 ℤ 直和項（H 或 H/2 映成 ℤ）；n 奇 ⇒ H = 0，表裡 π_{2n−1}(Sⁿ) 有限（Serre）。表 p. 339 只到 i ≤ 12。
- `minimal_cells(H)` — P4C.1：H = [H_0, H_1, …]（單連通，H_0 = ℤ、H_1 = 0）。回傳 [(維數, 種類, 說明)]：e⁰（"base"）、每個循環直和項一個生成胞腔（"gen"）、
- `minimal_complex(H)` — 
- `pc3_matrix(eta, wh=None, m=None)` — P4C.3：φ = Σ a_j η_j + Σ_{j<k} a_{jk}[i_j, i_k] ↦ 杯積矩陣 b（b_jj = a_j、b_jk = b_kj = a_jk）。eta = [a_j]、wh = {(j, k): a_jk}。
- `pc3_examples()` — 三個例子：矩陣、ACo.form_invariants（det、奇偶、簽名）；對照：ℂP² 的 α² = β（ACo）、S²×S² 的杯積矩陣（ACo.product_forms）、連通和＝區塊直和。
- `series_mul(a, b, D: int)` — 
- `ext_series(degs, D: int)` — 
- `poly_series(degs, D: int)` — 
- `subset_series(degs, D: int)` — 外代數的基＝生成元的子集：窮舉子集、依次數計數（與 ext_series 的乘積公式獨立）。
- `lie_degs(G: str, n: int)` — 
- `lie_series(G: str, n: int, D: int=None)` — 
- `sphere_product_ranks(degs)` — H_*(S^{d1}×…×S^{dk})：AH 胞腔鏈複形的張量積（Smith）——與外代數的級數獨立（C4D.3 之後的那句：同調和球面乘積一樣）。
- `grassmann_ranks(n: int, D: int)` — T4D.4：H^{2d}(G_n(ℂ^∞)) 的秩：級數 ∏_{i≤n}(1−t^i)^{−1} vs 部分 ≤ n 的分割數 vs n 個變數、d 次對稱多項式的維數（排序的指數向量個數）。
- `flag_ranks(n: int)` — F_n(ℂⁿ)：H^{2d} 的秩。算法一：級數 ∏_{i=1}^n (1+t+…+t^{i−1})；算法二：4.D X4 的 ℤ[x_1..x_n]/(σ_1..σ_n)，用 sympy 的 Gröbner 基數標準單項式。
- `flag_total(n: int, k: int)` — F_n(ℂ^k)：H* 自由、基 x_1^{i_1}⋯x_n^{i_n}，i_j ≤ k−j（p. 436）：數基 vs k!/(k−n)!。
- `klein_vs_torus()` — L–H 只是模同構：Klein 瓶（S¹ 上的 S¹ 叢）與 T² 的 ℤ_2 上同調維數都是 1, 2, 1，但 Klein 瓶有平方不為 0 的一維類（ACo 的杯積矩陣）。
- `gysin(rB, n: int, e_mat, D: int=None)` — Gysin 序列（p. 438）：S^{n−1} → E → B 可定向，H*(B) 自由（秩 rB[i]），∪e：H^i(B) → H^{i+n}(B) 的矩陣 e_mat(i)（rB[i+n] × rB[i]）。
- `gysin_e2(rB, n: int, pmax: int)` — 兩列的 E_2 表（書外的預告：最簡單的譜序列）：列 q = n−1、0；行 p = 0..pmax；格子 H^p(B)⊗H^q(S^{n−1})；d：(p, n−1) → (p+n, 0) 就是 ∪e。
- `v2_cells(n: int)` — V_2(ℝ^{n+1})（Sⁿ 的單位切叢）的胞腔結構（3.D）：胞腔 0, n−1, n, 2n−1；∂e^n = (1+(−1)^n) e^{n−1}、其餘 0。
- `unit_tangent(n: int)` — Sⁿ 的單位切叢 S^{n−1} → V_2(ℝ^{n+1}) → Sⁿ：e = χ(Sⁿ)（Gysin 的 ∪e：H⁰ → Hⁿ 乘 χ）；H*(V_2) 由 Gysin vs 胞腔上同調（ACo）。
- `circle_bundles(nmax: int=4)` — S¹ → S^{2n+1} → ℂPⁿ：e = 生成元，∪e 在 ℂPⁿ 上是同構（直到頂維）⇒ Gysin 給 H*(S^{2n+1})；對照 AH 的 S^{2n+1}。E4D.5：ℂP^∞ 時 ∪e 全是同構 ⇒ ℤ[e]。
- `thom_mobius()` — Thom 空間：平凡 D¹ 叢 S¹×D¹ 的 T(E) = Σ(S¹₊) ≃ S¹∨S²（4.D X8），Möbius 叢的 T(E) = ℝP²。
- `brown_cp(imax: int=8)` — h = H̃²(−;ℤ)：h(S^i)（ACo 上同調）只在 i = 2 是 ℤ ⇒ L4E.3 從 S² 起，π_i(K) → h(S^i) 的核要一路殺掉（i ≥ 3）：
- `sphere_spectrum(kmax: int=4)` — 球譜：π_k = lim π_{n+k}(Sⁿ)（表 p. 339 的對角線）從 n = k+2 起固定 ＝ π^s_k（表 p. 384）。
- `em_shift(nmax: int=4, imax: int=6)` — Ω K(ℤ, n+1) ≃ K(ℤ, n)：π_i(ΩK(ℤ,n+1)) = π_{i+1}(K(ℤ,n+1)) 逐格等於 π_i(K(ℤ,n))（Ω 譜的位移表）。
- `subcomplex(C, sub: dict)` — 
- `pair_les(C, sub: dict)` — 偶對 (X, A) 的長正合序列 ⋯ → H_n(A) → H_n(X) → H_n(X,A) → H_{n−1}(A) → ⋯ → H_0(X,A) → 0（同調理論的正合公理）：AHt.les_check。
- `wedge_complex(C, D)` — 兩個只有一個 0 胞腔的 CW 的楔和（0 胞腔合併；其餘胞腔並排，邊界分塊對角）。
- `susp_complex(C)` — 約化懸垂 ΣX（X 只有一個 0 胞腔）：e⁰ ＋ 每個 n 胞腔（n ≥ 1）一個 (n+1) 胞腔，∂ 照搬（差正負號不影響同調）。
- `axioms_check()` — 同調理論的公理在小 CW 上：(ii) 正合：(D², S¹)、(ℝP², ℝP¹)、(T², S¹∨S¹)；(iii) 楔和：H̃(X∨Y) = H̃(X)⊕H̃(Y)；懸垂：H̃_{n+1}(ΣX) = H̃_n(X)。
- `nerve(sets)` — 覆蓋的神經：頂點 = 集合的編號，單形 = 交集非空的編號子集。回傳所有單形（排序的元組）。
- `nerve_homology(sets)` — 
- `circle_cover(centers_deg, half_deg: float, N: int=720)` — S¹ 上 N 個取樣點；弧 U_i = 與中心角距 < half 的點。回傳集合、神經、神經的同調、兩兩交集的分支數。
- `tetra_cover(c: float=0.1, N: int=4000)` — S² 用內接正四面體 4 個面的鄰域覆蓋：U_i = {x : ⟨x, n_i⟩ > c}，n_i = 面 i 的外法向 = −（對面頂點）。
- `cover_examples()` — 
- `open_star_nerve(facets)` — 4.G X3：單純複形 K 用頂點的開星形覆蓋，神經 = K 自己。算法一：開星形 = 含該頂點的單形集合，求交；算法二：K 的單形表。
- `ext_cyclic(m: int, A)` — Ext(ℤ_m, A) = A/mA（公式）。
- `hom_cyclic(m: int, A)` — Hom(ℤ_m, A) = A 的 m-撓部分 A[m]（公式）。
- `ext_cyclic_alt(m: int, A)` — 第二種：A = ℤ^r ⊕ ⊕ℤ_t 的表示矩陣 [diag(t) | m·I]（A/mA 的表示）用 AH.cokernel（Smith）。
- `hom_cyclic_alt(m: int, A)` — 第二種：窮舉撓部分 ⊕ℤ_t 裡 m·x = 0 的元素個數（自由部分沒有撓元素），再由個數與指數還原（循環分解：每個 ℤ_t 貢獻 ℤ_gcd）。
- `pi_coeff(m: int, pin, pinm1)` — P4H.2（指標換成 π_n(X;ℤ_m) = μ_{n−1}(X;ℤ_m)）：0 → Ext(ℤ_m, π_n X) → π_n(X;ℤ_m) → Hom(ℤ_m, π_{n−1} X) → 0。
- `coeff_examples()` — π_n(Sⁿ;ℤ_m) = ℤ_m（n ≥ 2）；μ_n(Sⁿ;ℤ_m) = π_{n+1}(Sⁿ;ℤ_m)：n = 2 時 Ext(ℤ_m, ℤ) = ℤ_m，n ≥ 3 時 Ext(ℤ_m, ℤ_2) = ℤ_{(m,2)}；
- `homology_decomposition(G)` — T4H.3：給 G_1, G_2, …（單連通：G_1 = 0），X_n 的 H_i = G_i（i ≤ n）、0（i > n）。算法二：每層用 minimal_complex（錐掉 Moore 空間，h_* = 0）算同調。
- `reduced_complex(C)` — 只有一個 0 胞腔的 CW 的約化鏈複形（拿掉 0 胞腔）。
- `smash_split(X, Y)` — P4I.1：Σ(X×Y) ≃ ΣX ∨ ΣY ∨ Σ(X∧Y)。算法一：X×Y 的胞腔張量積（AH，Smith）的 H̃ 往上移一格；
- `primitive_root(p: int)` — 
- `lens_split(p: int, e: int=1, imax: int=5)` — P4I.3：ΣK(ℤ_{p^e}, 1) ≃ X_1 ∨ ⋯ ∨ X_{p−1}；H̃_{2i}(ΣK) = ℤ_{p^e}（i ≥ 1）。h_j = Σf − r^j·𝟙 在 H_{2i} 上乘 r^i − r^j；
- `tensor_ranks(gen_degs, D: int)` — Bott–Samelson（T4J.1 的證明）：H_*(ΩΣX; F) = T H̃_*(X; F)。算法一：級數 1/(1 − Σ t^d)；算法二：J(X) 的胞腔＝生成元的字（有序），依總次數計數。
- `c4j3_vs_c424(nmax: int=8)` — C4J.3（X n-連通：i ≤ 2n 同構、i = 2n+1 映成）對 Sᵐ（(m−1)-連通）＝ C4.24（i < 2m−1 同構、i = 2m−1 映成）。
- `first_unstable(n: int)` — 第一個不穩定的懸垂 π_{2n−1}(Sⁿ) → π_{2n}(S^{n+1}) 的核 = ⟨[ι,ι]⟩（p. 473）。
- `ehp_n2()` — EHP（n = 2，p. 474）：π_4(S²) →Σ π_5(S³) →H π_4(S⁴) →P π_3(S²) →Σ π_4(S³) → 0，P = ×2（像 = 2ℤ = Σ 的核）。
- `sp_to_cp(points)` — E4K.4：SP_n(S²) → ℂPⁿ，{a_1, …, a_n}（None = ∞）↦ (z+a_1)⋯(z+a_n)（略去 ∞ 的因子），係數由高次到低次、長 n+1（∞ 讓次數降 1：最高次係數補 0）。
- `cp_to_sp(coeffs)` — 反過來：首項是 0 的個數 = ∞ 的點數；其餘由 numpy 求根 r，點 a = −r。
- `sp_path(t: float, pts=(-1.0, 2.0), far: float=1.0)` — 一點沿實軸跑向 ∞：{−1, 2, s}，s = far·t/(1−t)；係數除以 (1+|s|) 正規化（t → 1 時趨向 [0:1:1:−2]）。
- `sp2_homology(n: int)` — E4K.5：H_*(SP_2(Sⁿ)) ≅ H_*(Sⁿ) ⊕ H̃_{*−n−1}(ℝP^{n−1})。算法二（書外）：有理 Betti 數 = (H(Sⁿ)^{⊗2}) 的 S_2 不變量（xⁿ⊗xⁿ 上交換作用 (−1)^{n²}），
- `dold_thom(name: str)` — C4K.7：SP(X) ≃_w ∏_n K(H_n(X), n)（X 連通 CW）；H_n 由 AH 算，回傳 TeX。
- `binom(m: int, n: int)` — 書 p. 496 的慣例：m < 0、n < 0 或 m < n 時為 0；C(m, 0) = 1。
- `lucas(m: int, n: int, p: int)` — Lucas：C(m, n) ≡ ∏ C(m_i, n_i) (mod p)（p 進位數字，L3C.6）。
- `op_closed(e: tuple, i: int, p: int=2, s: int=1)` — 算法 A（乘積公式）：一維類 x（p = 2，s = 1：Sq^t(x^a) = C(a,t) x^{a+t}）或二維類 α（p 奇，s = p−1：P^t(α^a) = C(a,t) α^{a+t(p−1)}）的單項式 x^e 上，
- `op_rec(e: tuple, i: int, p: int=2, s: int=1)` — 算法 B（Cartan 遞迴；與 A 獨立）：Sq(x) = x + x²（P(α) = α + α^p），Sq^i(x·m) = x·Sq^i(m) + x^{1+s}·Sq^{i−1}(m)。
- `apply_word(I, poly: dict, p: int=2, s: int=1, method: str='closed')` — Sq^{i_1} Sq^{i_2} ⋯（最右邊的先作用）作用在多項式 poly = {指數元組: 係數} 上。
- `sq_rp(n: int)` — ℝP^∞：Sq(xⁿ) = xⁿ(1+x)ⁿ 的非零項的指數（mod 2 Pascal 的第 n 列）。
- `sq_cp(n: int)` — ℂP^∞（y 二維）：Sq^{2i}(yⁿ) = C(n,i) y^{n+i}、奇數的 Sq 為 0。算法二：ℝP^∞ → ℂP^∞ 把 y 拉回 x²（單射），Sq(x^{2n}) 的項全在偶數次。
- `sq_hp(n: int)` — ℍP^∞（z 四維）：Sq^{4i}(zⁿ) = C(n,i) z^{n+i}。算法二：z ↦ x⁴（ℝP^∞ → ℍP^∞）。
- `pascal_mod(p: int, rows: int)` — 
- `adem(a: int, b: int)` — Adem（a < 2b）：Sq^a Sq^b = Σ_j C(b−j−1, a−2j) Sq^{a+b−j} Sq^j（mod 2；Sq⁰ 省略）。回傳 {單項式元組: 1}。
- `reduce_adm(I: tuple)` — Adem 化簡器：任意單項式 Sq^I → 容許單項式（i_j ≥ 2 i_{j+1}）的和（mod 2；空元組 = 1）。
- `is_admissible(I)` — 
- `excess(I)` — 
- `admissible(d: int, cap: int=None)` — 
- `milnor_dims(D: int)` — dim 𝒜_2 的生成函數 ∏_{k≥1} (1 − t^{2^k−1})^{−1}（Milnor 基；書外的第二種計數）。
- `eval_dims(D: int)` — dim 𝒜_2^d 的第三種算法（不用 Adem）：所有單項式 Sq^I（I 是 d 的合成）作用在 x_1⋯x_d ∈ H*((ℝP^∞)^d) 上張成的空間的維數（此求值在 d 次是單射）。
- `adem_check(D: int=10)` — 每條 Adem 關係（a < 2b、a+b ≤ D）：左邊 Sq^aSq^b 與右邊的和作用在 x_1⋯x_{a+b} 上相等（算法 A）；另抽查算法 B（Cartan 遞迴）與 A 在單項式上一致；
- `p4l8(imax: int=16)` — P4L.8：i 不是 2 的冪 ⇒ Sq^i 可分解：b = 不超過 i 的最大 2 的冪、a = i − b；Adem 的 j = 0 係數 C(b−1, a) 奇（Lucas）⇒
- `indecomposable_check(kmax: int=4)` — Sq^{2^k} 不可分解：在 ℝP^∞ 的 x^{2^k} 上，0 < i < 2^k 的 Sq^i 全為 0（C(2^k, i) 偶），Sq^{2^k} 給 x^{2^{k+1}} ≠ 0（兩種算法 A、B）。
- `p4l11()` — P4L.11 用的三條 Adem：Sq²Sq² = Sq³Sq¹、Sq⁴Sq⁴ = Sq⁷Sq¹ + Sq⁶Sq²、Sq⁸Sq⁸ = Sq¹⁵Sq¹ + Sq¹⁴Sq² + Sq¹²Sq⁴（化簡器）；η²、ν²、σ² ≠ 0。
- `sq74_relations()` — p. 501：Σ_j C(k, j) Sq^{2n−k+j−1} Sq^{n−j} = 0（n = 4：由 Sq⁷Sq⁴ = 0 出發，k = 0..7）。每條用化簡器核對 = 0，再在 x_1⋯x_d 上求值核對。
- `a1_basis(maxlen: int=9)` — 4.L X5：⟨Sq¹, Sq²⟩ 的維數 8。算法一：所有長 ≤ maxlen 的 Sq¹、Sq² 字化簡成容許基後張成的維數（依度數）；
- `a1_diagram()` — p. 518 的圖：8 個點（A1_POS）；邊 = 左乘 Sq¹（斜線）、Sq²（橫線）恰好落在另一個基元素上。由化簡器算出。
- `kz2_generators(n: int, D: int)` — H*(K(ℤ_2, n); ℤ_2) = 多項式環，生成元 Sq^I ι_n，I 容許且 e(I) < n（p. 500 的定理）。回傳 [(度數, I)]（度數 ≤ D）。
- `kz_generators(n: int, D: int)` — （書外，Serre）H*(K(ℤ, n); ℤ_2)：同上但末項 ≠ 1。n = 3 的度數 3, 5, 9, 17 對照第一批 AHt.poincare_mod2_kz3。
- `split_graph_rp(N: int=32)` — E4L.3：ℝP^∞ 的 x¹..x^N，Sq^i（i > 0）不為 0 的地方連一條邊；連通 ⇒ Σ^kℝP^∞ 不能穩定分裂。算法一：BFS；算法二：鏈 x → x² → x⁴ → ⋯ 與 Sq(x^{2^k−1}) 碰到所有冪。
- `radon_hurwitz(n: int)` — （書外）Sⁿ⁻¹ 上獨立向量場的最大個數 = ρ(n) − 1，n = 2^{c+4d}·奇，ρ = 2^c + 8d。
- `vector_fields(n: int)` — E4L.5：n = 2^r(2s+1) ⇒ S^{n−1} 沒有 2^r 個獨立的向量場：k = 2^r + 1，Sq^{k−1}(α^{n−k}) = C(n−k, k−1) α^{n−1}，係數奇（Lucas vs math.comb）。
- **class `SqModule`** — 小的 𝒜_2-模：basis = {名稱: 度數}，act = {(i, 名稱): (名稱, …)}（mod 2；Sq⁰ = 𝟙，沒列的 = 0）。
  - `.sq(i: int, x: str)` — 
- `tensor_sq(M, N, k: int, x: str, y: str)` — Cartan：Sq^k(x × y) = Σ_j Sq^j x × Sq^{k−j} y（mod 2）。
- `e4l7()` — E4L.7：若 2·𝟙 ≃ 0，則它的錐 C ≃ M ∨ ΣM 的 Sq²：Hⁿ → H^{n+2} 為 0（每一塊只有兩個相鄰的度數）；
- `x2_4l(kmax: int=4)` — 4.L X2：(S¹×ℂP^∞)/(S¹×x0) 與 S³×ℂP^∞ 的環一樣，但 Sq²：H³ → H⁵ 前者 ≠ 0（Sq²(ε×α) = ε×α²）、後者 = 0。
- `t4l9_degrees(nmax: int=64)` — T4L.9／C4L.10：H*(X;ℤ) = ℤ[α]（截斷次數 > 3）⇒ |α| 偶、p = 2 時是 2 的冪、p = 3 時 = 3^k·ℓ，ℓ 是 4 的偶因數 ⇒ 只剩 2、4（沒有 𝕆P³：|α| = 8）。
- `p_alpha_power(n: int, p: int=3)` — ℂP^∞（或 K(ℤ_p,1) 的偶部分）的 α（二維）：P(αⁿ) = αⁿ(1+α^{p−1})ⁿ：P^i(αⁿ) = C(n,i) α^{n+i(p−1)}。算法一：二項式；算法二：乘積公式／Cartan 遞迴。
- `p_adem(a: int, b: int, p: int)` — Adem（a < pb）：P^aP^b = Σ_j (−1)^{a+j} C((p−1)(b−j)−1, a−pj) P^{a+b−j}P^j（mod p）。
- `p_adem_check(p: int=3, D: int=5)` — P^aP^b 的 Adem 關係（a < pb、a+b ≤ D）在 ℤ_p[α_1..α_k]（k = a+b，|α_i| = 2）上兩邊求值相等；含 P¹P¹ = 2P²。
- `adm_p_count(p: int, D: int)` — 𝒜_p 的容許單項式 β^{ε0}P^{s1}β^{ε1}⋯P^{sk}β^{εk}（s_j ≥ p·s_{j+1} + ε_j、s_j ≥ 1）依度數計數（度數 = Σε + 2(p−1)Σs）。
- `milnor_p_dims(p: int, D: int)` — （書外）∏_{k≥0}(1 + t^{2p^k−1}) ∏_{k≥1}(1 − t^{2(p^k−1)})^{−1}。
- `split_graph_k3(N: int=40)` — E4L.3（K(ℤ_3,1) 的偶部分 ℤ_3[α]，|α| = 2）：P^i(αⁿ) ≠ 0 時連 αⁿ — α^{n+2i}；連通分支 = 奇冪、偶冪兩塊（＝ P4I.3 的 X_1、X_2）。算法二：奇偶規則。
- `zero_free_rows(N: int=100, p: int=3)` — p. 492：「n = 3^k m − 1 的列（算 P(αⁿ) 的那一列）沒有 0」。實際：沒有 0 ⟺ n 的 3 進位除了首位全是 2 ⟺ n = 3^k m − 1 且 m ∈ {1, 2}；
- `p_relations(p: int, n: int)` — p. 501（奇質數，「推導留給讀者」）：Σ_j C(k, j) P^{pn−k+j−1} P^{n−j} = 0（k = 0..pn−1）。在 ℤ_p[α_1..α_d] 上求值核對每一條。
- `hp_degree(d: int, pmax: int=97)` — E4L.4：ℍP^∞ 的自映射度數 d 要對所有奇質數 p 滿足 d^{(p+1)/2} ≡ d（mod p）。算法一：直接冪；算法二：d ≡ 0 或 d 是平方剩餘（平方表）。
- `half_factorial(p: int)` — ((p−1)/2)!² ≡ (−1)^{(p+1)/2}（mod p）（p. 513）。算法一：直接算；算法二：Wilson（(p−1)! ≡ −1）＋配對 i ↔ −i。
- `a_normalization(p: int, imax: int=5)` — θ_0 = a_n·𝟙，a_n = (−1)^{p(p−1)n(n−1)/4} a_1^n、a_1 = ±m!（L4L.15）⇒ a_{2i} ≡ (−1)^i（mod p），所以 P^i α = α^p（|α| = 2i）。
- `x3_4l()` — 4.L X3：ℍP⁵ 的 γ（四維）：P^i(γⁿ) = C(2n, i) γ^{n+i(p−1)/2}；p = 3：P¹(γ²) = C(4,1)γ³ = 4γ³ ≡ γ³ ≠ 0。算法二：ℂP^∞ → ℍP^∞，γ ↦ α²，P¹(α⁴) = 4α⁶。
- `lefschetz_hp(d: int, n: int)` — ℍPⁿ 的自映射（度數 d：γ ↦ dγ）的 Lefschetz 數 1 + d + ⋯ + dⁿ。
- `screen_numbers()` — 
- `check()` — 

## `combkit.attractor3d`

attractor3d.py —— 三維奇異吸引子（Halvorsen、Thomas，可再加）的模擬、Lyapunov 指數與「發光」點雲渲染（numpy + scipy，不需要 manim）。

常數：`SYSTEMS`

- `halvorsen(X, a=1.4)` — 
- `halvorsen_jac(X, a=1.4)` — 
- `thomas(X, b=0.208186)` — 
- `thomas_jac(X, b=0.208186)` — 
- `rk4_step(f, X, h, **p)` — 
- `rk4(f, X, h, n, every=1, **p)` — 
- `on_attractor(name, n_part=1, t_trans=200.0, seed=0, spread=0.5, **p)` — n_part 個已經落在吸引子上的點（起點附近隨機撒，再走 t_trans）。
- `cloud(name, n_part=4000, t_trans=200.0, t_keep=60.0, every=2, seed=0, **p)` — 吸引子的點雲 (M, 3)：n_part 條軌道各取 t_keep 時間、每 every 步一點。
- `symmetrize(P, inversion=False)` — 補上循環置換 (x,y,z) → (y,z,x) 的兩個像（Thomas 可再加 -P）：點雲在繞 (1,1,1) 轉 120° 下嚴格不變，旋轉動畫首尾逐像素相接。
- `lyapunov(name, T=400.0, n_traj=8, renorm=10, t_trans=200.0, seed=1, per=False, **p)` — Benettin–QR：切向量與狀態用同一個 RK4 一起走，每 renorm 步做一次 QR。回傳由大到小的 (λ1, λ2, λ3)。
- `rot(axis, ang)` — 繞 axis 轉 ang（弧度）的旋轉矩陣（Rodrigues）。
- **class `Camera`** — 物體先繞 axis 轉 phi 度；觀察方向 = axis 往 side 方向傾 tilt 度；axis 在畫面上朝上。
  - `.project(P, center)` — (N, 3) → (N, 3)：(u 往右, v 往上, depth 越大越靠近觀察者)。
- `palette(name='ember')` — 把 t ∈ [0, 1] 映到 RGB 的分段線性色帶。
- `speed_t(name, P, lo=2.0, hi=98.0, **p)` — 每點的速度 |f| 依百分位數壓到 [0, 1]（循環置換下不變，所以 120° 轉一圈的動畫首尾相接）。
- `render(P, cam, W=640, H=640, center=None, radius=None, colors=None, weights=None, gain=2.2, glow=(0.55, 0.35), sigmas=(2.0, 9.0), depth_cue=0.55, ss=2, ref=None, fill=0.88)` — 點雲 → (H, W, 3) 浮點影像 ∈ [0, 1]（不含背景）。ss = 超取樣倍數；ref 固定亮度尺度（動畫逐格一致）。
- `background(W, H, inner='#141a33', outer='#05060c')` — 
- `screen(bg, img)` — 螢幕混合：1 - (1-a)(1-b)，亮處不會爆掉。
- `to_gif(frames, out, fps=25, n_sample=8, colors=255)` — frames：uint8 (H, W, 3) 串列。取 n_sample 格建全域調色盤，再逐格 Floyd–Steinberg。
- `to_gif_small(frames, out, fps=25, max_mb=5.0)` — 同樣的格數，邊長依 0.8、0.7、… 縮到檔案 < max_mb，存成 <名稱>_small.gif；回傳 (路徑, 縮放比)。
- `circ_eigs(c0, c1, c2)` — 
- `equilibria(name, box=None, n=4000, seed=0, tol=1e-10, **p)` — 在 [-box, box]³ 撒 n 個起點用 fsolve 找 f = 0 的解（去重）。Thomas 預設 box = 1/b（吸收立方體）。
- `halvorsen_diag(a=1.4)` — 對角線 x = y = z = s：ṡ = -s(a + 8 + s) ⇒ s = 0、s* = -(a+8)。Jacobian 是循環矩陣 circ(-a, -4-2s, -4)。
- `thomas_hopf()` — 對角線平衡點 (s,s,s)：sin s = b s，Jacobian = circ(-b, cos s, 0)，複特徵值實部 -b - cos(s)/2 = 0
- `kaplan_yorke(lam)` — 
- `thomas_scan(bs, h=0.04, t_trans=1500.0, t_keep=600.0, seed=5)` — 一整批 b 同時走 RK4（含切向量）。回傳 (pb, px, lam1)：每個 x 的局部極大值 (b, x) 與 λ1(b)。
- `check(verbose=True)` — 

## `combkit.automa_forms`

automa_forms.py —— 細胞自動機（automaart）的數學：初等細胞自動機（256 條規則、Rule 30／90／110／184）、

常數：`DATA`、`ATLAS`、`R30`、`R90`、`PASCAL_P`、`R110`、`R184`、`ANTS`、`CYCLIC`、`PATTERNS`、`OSCILLATORS`、`SHIPS`

- `rle(s)` — RLE（b = 死、o = 活、$ = 換列、! = 結束）→ 活細胞 (列, 行)。
- `parse(rows)` — 
- `eca(rule, init, steps, periodic=False)` — 
- `eca_seed(rule, W, T, periodic=False)` — 
- `pascal_mod(n, p)` — 
- `rule110_random(W=R110[0], T=R110[1], seed=R110[2])` — 
- `shift_match(A, dx, dt)` — S(t, x) = S(t + dt, x + dx) 成立的比例。
- `rule110_ether(S=None, burn=400)` — 在 |dx| ≤ 16、1 ≤ dt ≤ 16 裡找讓 S(x, t) = S(x + dx, t + dt) 最常成立的平移（背景占多數時就是 ether 的對稱）。
- `rule110_particles(S, dx, dt)` — 格子 (t, x) 和 (t + dt, x + dx) 不同、而且和 (t − dt, x − dx) 也不同 → 不在 ether 裡。
- `rule184_flux(rho, W=1000, T=2000, seed=0)` — 
- `life_step(G)` — 
- `life_step_set(S)` — 
- `place(cells, shape, off)` — 
- `normal(S)` — 
- `oscillation(cells, maxp=60)` — 回傳 (週期, 位移)：第一個 p 使圖樣平移後回到自己（集合寫法，無邊界）。
- `life_history(cells, n, pad=300)` — 在 (h + 2pad) × (w + 2pad) 的環面上跑 n 代；回傳 first、last（第一次、最後一次活的代數，從沒活過是 −1）、族群數、最後的格子。
- `ant(rule='RL', n=11000, size=256)` — 格子顏色 k 時依 rule[k] 轉（R 右轉、L 左轉），把格子改成 k + 1，再前進一格。起點朝上。
- `highway(path, start=10500, period=104)` — 從 start 起，path(t + period) − path(t) 是否都等於同一個對角位移；回傳那個位移（不是就回傳 None）。
- `cyclic(N=CYCLIC[0], H=CYCLIC[1], W=CYCLIC[2], steps=CYCLIC[3], seed=CYCLIC[4], r=CYCLIC[5], thr=CYCLIC[6])` — Griffeath 的循環細胞自動機（環面）。預設 r = 3、thr = 5、N = 8 是會長出螺旋的「Cyclic Spirals」。
- `sage_input(path)` — 
- `hexrows(S)` — 
- `check()` — 

## `combkit.back_film`

back_film.py —— 後室 Level 0–9 合成影片（720p、30 fps、約 3 分 47 秒）：使用者給的兩首背景音樂＋taira-komori.net 的音效，和 Level 0–9 的循環動畫逐格對齊。

常數：`HERE`、`VIDEO`、`BUILD`、`STILLS`、`SFX`、`MUSIC`、`FW`、`PX`、`RES`、`SCR`、`TAU`、`BEIGE_AT`、`D0`、`HALL_BEAT0`、`HALL_LEN`、`GRID`、`HALL_AT`、`T_TITLE`、`T_TITLE_OFF`、`CUT`、`TOTAL`、`NFRAMES`、`PERIOD`、`LV`、`GIF_LV`、`MORE_LV`、`TRANS`、`FLUOR1_ON`、`FLUOR2_ON`、`LIGHTSOUT`、`LIGHTSOUT_OFF`、`_INIT`、`L0P`、`BUBBLES`、`TR_FN`、`CREDITS`、`SR`

- `set_res(name='720p')` — 切換解析度：720p（場景 1600×900 → 1280×720）或 4k（場景 4800×2700 → 3840×2160）。要在 init() 之前呼叫。
- `P(v)` — 
- `bar(k)` — 
- `tl(lv, T)` — level lv 在影片時刻 T 的循環位置 t（傳給畫面函式的值）；這一圈不要事件時回傳 t + 1。
- `window(lv)` — level lv 在影片裡出現的時段（含前後轉場）。
- `event_times(lv, key)` — 逐格掃過 level lv 出現的時段，回傳事件 key 每次開始、結束的影片時刻 [(開始, 結束)]。
- `shown_events(lv, key)` — 只留這一關「看得到」的事件：從它的起點到下一個轉場開始之前（轉場裡的小窗不算）。
- `grad(pal, cx=0.5, cy=0.45, seed=7)` — 和 back_more.Canvas(flat=False) 一樣的徑向漸層底（雜訊固定，不會每格跳）。
- `init()` — 
- `cap(lv)` — 
- `pal(lv)` — 
- `scene(lv, T)` — level lv 在影片時刻 T 的整張場景（1600×900 PIL 圖）。
- `cam(lv, T)` — 
- `view(src, z, cx, cy, fill=(0, 0, 0))` — 場景圖 src（SW×SH）在縮放 z、中心 (cx, cy)（畫面單位）下的 OW×OH 畫面。z < 1 時四周補 fill。
- `shot(lv, T, src=None)` — 
- `to_screen(lv, T, x, y)` — 
- `pan_of(lv, T, x)` — 
- `wall_rect()` — Level 0 走廊盡頭那面牆（字格的外緣）在場景裡的範圍：半寬、半高（中心在消失點 (0, HY)）。
- `tr_noclip(T, t0, t1)` — Level 0 → 1：衝進走廊的消失點。盡頭那面牆變成 Level 1 的窗，越衝越快，牆撐滿畫面時正好是 Beige 進拍。
- `tr_descend(T, t0, t1)` — Level 1 → 2：一層層往下沉；兩關之間隔一塊樓板，帶垂直動態模糊。
- `tr_glitch(T, t0, t1)` — Level 2 → 3：訊號干擾。水平條紋各自錯位、RGB 分離，條紋一條條換成下一關；每 2 格換一次亂數。
- `tr_burn(T, t0, t1)` — Level 3 → 4：電弧燒穿。門檻掃過一張雜訊場，燒到的地方露出下一關，邊緣是電的顏色。
- `tr_door(T, t0, t1)` — Level 4 → 5（Beige 的第一次抽空）：閃電一亮（Level 4 這一圈的閃光正好在 t0）→ 黑 → 門縫透光 → 音樂回來時門打開，門後是 1930 年代的旅館。
- `tr_lightsout(T, t0, t1)` — Level 5 → 6（第二次抽空）：吊燈斷斷續續（每次斷都配一聲燈管喀滋）→ 跳電 → 全黑一拍 → Level 6 在黑暗裡亮起那條調亮帶。
- `tr_flood(T, t0, t1)` — Level 6 → 7：水從畫面下方漲上來，水面以下是 Level 7（有水波折射），水面一道亮線；最後一拍整個沒入水中。
- `ripple(img, T, amp)` — 
- `bubbles()` — 
- `tr_sink(T, t0, t1)` — Level 7 → 8：往下沉。水波越來越大、整個畫面往上漂，下一關從下方的黑暗浮出來，一串氣泡往上冒。
- `tr_iris(T, t0, t1)` — Level 8 → 9：飛蛾繞著的那盞唯一的光撐開成一個圓，圓裡是 Level 9 的鈉燈夜色，圓周是暖光。
- `text_mask(s, series, w, px, spacing=0.0, fira=False)` — 一行字的灰階遮罩（numpy 0–1）。px、spacing 以 720p 的像素計，這裡乘上 PX。
- `level_label(lv, T, out)` — 左下的標題＋英文副標（進場時往上滑、淡入，一條細線從左邊長出來），右上的 LEVEL / CLASS，右下的出處。
- `corner_tags(T, out)` — 右上 BACKROOMS · LEVEL n · CLASS k：轉場時新舊交叉淡入淡出。
- `title_frame(T)` — 
- `credits_frame(T)` — 
- `frame(i)` — 
- `render_video(workers=10, fresh=False, step=90)` — 
- `load(name)` — 音效（類別/檔名）或音樂（beige、hall）→ 48 kHz 立體聲 float32。
- `onset_grains(name, onsets, pre=0.02, post=0.3)` — 
- `spark_events()` — Level 3（back_more.l3_circuit）的火花：照同一串亂數重算 14 個火花的位置、頻率、相位 → 每次閃到最亮的影片時刻。
- `word_events()` — Level 6 的幻聽：26 個詞各自 sin² 起伏，最亮的時刻配上那種聲音。只留彼此間隔 ≥ 0.55 秒的。
- `moth_paths(n=5)` — Level 8 的飛蛾：照 l8_moths 的亂數，取軌道最大的 n 隻（飛過整個畫面，左右聲道跟著牠走）。
- `build_mix()` — 
- `master(mx, out_wav)` — 
- `section_levels(mx)` — 每一段裡背景音樂與音效的平均音量（dBFS），調配比用。
- `make_audio()` — 
- `mux(stem='Backrooms_L00-09')` — 畫面用目前解析度的 silent.mp4；聲音一律用 720p 那次混好的 _build/mix.wav（和解析度無關）。
- `check()` — 
- `sheet()` — 

## `combkit.back_forms`

back_forms.py —— backroomart（後室桌布）的程序生成：純 Python＋numpy，不需要 manimlib。

常數：`HERE`、`SAGE_IN`、`SAGE_OUT`、`PLAN`、`BR_PAL`、`BOX`、`DBL`

- `divide(nx, ny, seed=0, max_w=9, max_h=6, through_row=None, doors=1)` — 遞迴切分 nx×ny 的格子。回傳 (rooms, walls)：
- `plan_chars(nx, ny, walls)` — (2nx+1)×(2ny+1) 的字元格（列 r 由上往下、欄 c 由左往右；格 (x, y) 的中心在 (2x+1, 2y+1)，y 由上往下）。
- `cell_graph(nx, ny, walls, wrap=True)` — 格子 → 編號 x + nx·y；沒有牆就相連。wrap：最右接回最左、最下接回最上（外框沒有牆）。
- `components(n, edges)` — 
- `room_ids(rooms, seed=0)` — 
- `pipe_mask(rows, cols, n, seed)` — n 條管線（隨機轉彎的走線）。起點偏向上方（北邊）：北邊越走越密。回傳 mask[r, c]（上 1、右 2、下 4、左 8）。
- `skyline(n=34, seed=11, x0=-7.3, x1=7.3, cell=0.16)` — (x 左緣, 寬（字數）, 高（字數）, 多樣度 0–1)。多樣度＝(x−x0)/(x1−x0)：越往右越亂。
- `lens(P, masses, soft=0.35)` — 引力位移：p → p + Σ m (c − p)/(|c − p|² + soft²)。回傳 (新位置, 放大率 1/|det J|)。P：(n, 2)。
- `ripples(X, Y, sources, k=7.0, decay=0.25)` — Σ cos(k r_i − φ_i)/(1 + decay r_i)，再除以源數。
- `ink_order(chars, path, idx=0, px=128)` — 依墨量由少到多排序（combkit.font_forms 的點陣）。回傳 [(字, 墨量)]。
- `plan_graph()` — 
- `write_sage_input()` — 
- `check()` — 

## `combkit.back_gif`

back_gif.py —— 後室三個 level 各一段 5 秒、無縫循環的 GIF（1280×720），一樣只用字：Pillow 直接用同樣的字型檔畫字，不經 manimlib。

常數：`HERE`、`FW`、`U`、`OUT`、`SOURCE`、`L0`、`L11`、`MASSES`、`L37`、`SOURCES`、`BEAMS`、`RAMP_CANDIDATES`、`_HOT`、`LEVELS`

- `hexrgb(h)` — 
- `lerp(a, b, t)` — 
- `font(series, var, w, px)` — 
- `fira(px)` — 
- `background(pal, cx=0.5, cy=0.45)` — GIF 用單色底（中心色與邊緣色 7:3 混合）：256 色的調色盤畫漸層會出現一圈圈色階。cx、cy 保留給桌布版的參數，這裡不用。
- **class `AlphaDraw`** — 代替 AlphaDraw(img)：Pillow 的 text() 畫在 RGB 圖上會忽略 fill 的透明度（一律不透明），
  - `.text(xy, s, font, fill, anchor='la')` — 
- `px(x, y)` — 
- `put(d, ch, x, y, size, rgb, alpha=1.0, series='Yo', var='TW', w='R')` — 一個漢字（em 方框中心在畫面座標 (x, y)，大小 size 個畫面單位）。
- `put_math(d, s, x, y, size, rgb, alpha=1.0)` — 
- `caption(d, pal, title, sub, level, klass)` — 
- `dim(x, y)` — 
- `level0(t)` — 
- `city_cells()` — 
- `level11(t)` — 
- `ramp()` — 
- `level37(t)` — 
- `put_rot(img, ch, x, y, size, ang, rgb, alpha=1.0, series='Yo', w='R')` — 
- `frac(v)` — 
- `stack_items()` — Level 1 的疊置層（和第 7 張同樣的幾何，另用一個亂數）：[(種類, 字, x, y, 大小, 深度 t)]。
- `level1(t)` — 
- `level2(t)` — 
- `level4(t)` — 
- `tundra_items()` — 
- `level6(t)` — 
- `level7(t)` — 
- `wheat_items()` — 
- `level10(t)` — 
- `frames(level, n=100)` — 
- `save_gif(fr, out, fps=20, scale=1.0, colors=256)` — 
- `make(level, n=100, fps=20, out_dir=None, suffix='_v2')` — suffix：2026-11-17 修正透明度後的版本另存成 <名稱>_v2.gif（原本沒有後綴的檔案是透明度被忽略的舊版，保留不動）。
- `check()` — 

## `combkit.back_more`

back_more.py —— 後室 Level 0–19 裡還沒做的 12 個 level（3、5、8、9、12、13、14、15、16、17、18、19），

常數：`HERE`、`FW`、`TAU`、`OUT`、`PREV`、`SGL`、`PORTRAITS`、`HOUSES`、`LAMPS`、`GEARS`、`P_TOOTH`、`MEM`、`CARPET`、`HVY`、`PLATES`、`GIFS`、`SAGE_IN`、`SAGE_OUT`

- `hexrgb(h)` — 
- `C(c)` — 
- `mix(a, b, t)` — 
- `frac(v)` — 
- `font(series, w, px)` — 
- `fira(px)` — 
- `ext_b()` — 
- **class `Field`** — 平滑的雜訊場：幾個方向、頻率、相位隨機的餘弦相加，值大約在 −2…2。可以吃 numpy 陣列。
- **class `Canvas`** — 
  - `.col(c)` — 
  - `.fog(c, t)` — 
  - `.px(x, y)` — 
  - `.put(ch, x, y, size, c, a=1.0, w='R', ang=0.0, series='Yo', nodim=False)` — 
  - `.text(X, Y, s, fnt, rgb, a=1.0, anchor='mm')` — 一串字（像素座標、Pillow 的 anchor），透明度照算。
  - `.word(s, x, y, size, c, a=1.0, gap=1.0, **kw)` — 
  - `.latin(s, x, y, size, c, a=1.0, anchor='mm', nodim=False)` — 
  - `.caption(title, sub, level, klass)` — 
- `corridor(cv, cell, F=4.2, Wd=1.6, Hd=1.1, Z0=1.6, Z1=17.0, S=0.22, HY=0.25, shift=0.0, bend=0.0, fogk=0.85, end=True, w='M')` — 一點透視的走廊。cell(面, k, j, x, y, z) → (字, 顏色, 透明度[, 字重]) 或 None；面是 L、R（牆）、F（地）、C（天花板）、E（盡頭）。
- `ring(cv, cx, cy, r, n, ch, size, c, a=1.0, ang0=0.0, tangent=True, sy=1.0, **kw)` — 
- `segment(cv, p, q, ch, step, size, c, a=1.0, rot=True, **kw)` — 
- `box(cv, x0, y0, x1, y1, f, c, a=0.95, heavy=True, w='H')` — 方框字元畫的框（左下 x0,y0、右上 x1,y1，格子 f）。
- `fill_shape(cv, inside, g, pick, x0=-7.15, x1=7.15, y0=-4.0, y1=4.0)` — 格子 g 掃過矩形，inside(x, y) 為真的格子交給 pick(x, y) → (字, 顏色, 透明度[, 大小]) 或 None。
- `l3_station(cv, t=0.0)` — 
- `boundary_loops(M)` — 格子集合 M（bool R×C）的邊界 → 封閉迴路的串列（每條是格點 (i, j) 的序列，首尾相同）＋鄰接表。
- `circuits()` — 
- `l3_circuit(cv, t=0.0)` — 
- `face(cv, cx, cy, look, a=1.0, sc=1.0)` — 
- `l5_hall(cv, t=0.0)` — 
- `l5_boiler(cv, t=0.0)` — 
- `cave_grid()` — 
- `l8_cave(cv, t=0.0)` — 
- `l8_moths(cv, t=0.0)` — 
- `illum(x, y, t, lamp_y=1.95)` — 
- `l9_street(cv, t=0.0)` — 
- `l9_map(cv, t=0.0)` — 
- `l12_flesh(cv, t=0.0)` — 
- `l12_tv(cv, t=0.0)` — 
- `arch(x)` — 
- `l13_glass(cv, t=0.0)` — 
- `island(cv, cx, cy, rad, ch, c, rng, ground='沙', size=0.13)` — 
- `l13_islands(cv, t=0.0)` — 
- `l14_corridor(cv, t=0.0)` — 
- `poly(cv, pts, ch, step, size, c, a=1.0, rot=False, close=True)` — 
- `l14_plan(cv, t=0.0)` — 
- `l15_tunnel(cv, t=0.0)` — 
- `gear_layout()` — 齒輪鏈：齒距相同，所以相嚙合的齒輪齒尖速度一樣；5 秒每個齒輪正好轉過 12 齒，畫面接回原樣。
- `gear(cv, g, t)` — 
- `l15_machines(cv, t=0.0)` — 
- `l16_corridor(cv, t=0.0)` — 
- `l16_zones(cv, t=0.0)` — 
- `l17_ship(cv, t=0.0)` — 
- `l17_imprint(cv, t=0.0)` — 
- `memory(cv, cx, cy, kind, dark=0.0, glitch=None, sc=1.0)` — 
- `l18_memories(cv, t=0.0)` — 
- `l18_paranoia(cv, t=0.0)` — 
- `l19_corridor(cv, t=0.0)` — 
- `braid_maze(R=14, Cn=31, seed=19, extra=24)` — 生成樹（隨機深度優先）＋ extra 條額外的邊：有環也有死路。回傳 (邊集合, 一條長度最接近 28 的環)。
- `l19_plan(cv, t=0.0)` — 
- `draw(n, t=0.0, W=1280, H=720, flat=True)` — 
- `plate_name(n)` — 
- `gif_stem(level)` — 
- `make_gif(level, n=100, fps=20, out_dir=None)` — 
- `sheet(files, out, cols=4, w=480)` — 
- `graph_stats()` — 本模組自己算的圖數據（和 Sage 對照的那幾項）：迷宮、選出的環、兩個邊界圖（測試格子、第 14 張的第一層電路）。
- `write_sage_input()` — 給 sage_check/back_more_sage.py 的圖（邊用頂點編號）。
- `check()` — 

## `combkit.back_srt`

back_srt.py —— 後室 Level 0–9 合成影片的字幕檔（SRT，繁體中文），給 YouTube 用。

常數：`HERE`、`STEM`

- `cues()` — 
- `srt()` — 

## `combkit.basic_compact`

basic_compact.py（由 armstrong_bt 的 codes\utils\bt_compact.py 同步）—— Armstrong《Basic Topology》第 3 章 Compactness and connectedness 的數學（純 Python＋numpy，不 import manim）

常數：`SAGE_DIR`、`BOOK_COVER`、`BOOK_SUB`、`INT_BALLS`、`CREEP_COVER`、`BOUND_EX`、`BIJ_NOT_HOMEO`、`COMPACT_Q`、`TUBE_COVER`、`IVT_F`、`INTERVAL_EX`、`NOT_LOCALLY_CONN`

- `iv(lo, hi, lc=False, hc=False)` — 
- `contains(i, x)` — 
- `covers(intervals, lo=F(0), hi=F(1))` — [lo, hi] 是否被這些區間蓋住：檢查所有端點與相鄰端點的中點。
- `is_minimal(intervals, lo=F(0), hi=F(1))` — 
- `must_keep(intervals, lo=F(0), hi=F(1))` — 每一段一個「只有它蓋得到」的點（端點或中點中找），找不到就 None。
- `open_01_cover(N)` — 
- `ball_center_uncovered(c, balls=INT_BALLS)` — 
- `creep(cover, a=F(0), b=F(1))` — 從 a 出發：在含目前位置 x 的段裡挑右端最遠的，跳到它的右端（右端是開的，下一段要含它）。
- `bisect_bad(k)` — (0,1] 的覆蓋 {(1/n, 2)}：左半 (0, 1/2^m] 總是需要無限多段 → 每次選左半。回傳各 Iₙ 的右端 1/2^{n−1}。
- `bound_cover(f, a, b, centres, grid=4001)` — 
- `lebesgue_number(intervals, lo=0.0, hi=1.0, n=20001)` — 
- `far_points(k)` — 
- `tube(cover=TUBE_COVER, xs=None)` — 
- `check_cover_2d(rects, n=101)` — 
- `components_minus(points)` — 
- `sphere_complement(n)` — 
- `irrational_between(p, q)` — 
- `bisect_root(f, a, b, steps)` — 
- `sine_zeros(eps)` — 
- `sine_curve(n=4000, x0=0.01)` — 
- `concat_path(alpha, beta)` — 
- `grid_path_components(cells)` — 
- `to_sphere(R)` — 
- `component_of_zero(eps)` — {0} ∪ {1/n} 在 (−eps, eps) 裡：每個 1/n 都是孤立點，0 所在的連通塊只有 {0}（0 的任何鄰域裡都沒有連通的鄰域）。
- `check()` — 
- `sage_input()` — 

## `combkit.basic_cont`

basic_cont.py（由 armstrong_bt 的 codes\utils\bt_cont.py 同步）—— Armstrong《Basic Topology》第 2 章 Continuity 的數學（純 Python＋numpy，不 import manim）

常數：`SAGE_DIR`、`EX3`、`NOT_TOP`、`SIERPINSKI`、`BALL_SHRINK`、`PEANO_ORDER`、`METRIC_AREAS`、`TIETZE_EX`、`THIRDS`

- `is_topology(n, opens)` — 
- `all_topologies(n)` — n ≤ 4：拓撲由最小開集 U_x 決定（U_x 必含 x、y ∈ U_x ⇒ U_y ⊆ U_x），從預序生成以免暴力列舉 2^(2^n)。
- `count_topologies(n)` — 
- `count_preorders(n)` — 
- `count_t0(n)` — 
- `count_t0_iso(n)` — 
- `is_closed(n, opens, A)` — 
- `closure(n, opens, A)` — 
- `interior(n, opens, A)` — 
- `frontier(n, opens, A)` — 
- `limit_points(n, opens, A)` — 
- `is_dense(n, opens, A)` — 
- `seq_set(k)` — 
- `double_set(k)` — 
- `sin_set(k)` — 
- `near_count(points, p, eps)` — 
- `is_continuous(n, opens_X, m, opens_Y, f)` — 
- `count_continuous(n, opens_X, m, opens_Y)` — 
- `wrap(x)` — 
- `wrap_preimage(a_deg, b_deg)` — 圓上的開弧：從角度 a 逆時針到 b（0 ≤ a, b < 360；a > b 表示跨過 0°）。回傳 [0,1) 裡的區間 (lo, hi, lo_closed)。
- `stereo(x)` — 
- `stereo_inv(y)` — 
- `CIRCLE_G(theta)` — 
- `cone_extend(g, x)` — 
- `ball_to_cube(x)` — 
- `cube_to_ball(y)` — 
- `logistic(x)` — 
- `logit(y)` — 
- `peano_points(n, side=0.5)` — 
- `peano_f(n, t, side=0.5, pts=None)` — 
- `sup_gap(m, n, side=0.5, samples=4097)` — 
- `cover_gap(n, side=0.5, grid=40)` — 
- `d1(x, y)` — 
- `d2(x, y)` — 
- `d3(x, y)` — 
- `dist_to_set(x, A)` — 
- `urysohn(x, A, B)` — 
- `tietze(xs, on_C, fvals, M, steps)` — 
- `tietze_example(steps=6)` — 
- `geom_sum(k)` — 
- `hyperbola_gap(x)` — 
- `check()` — 

## `combkit.basic_fund`

basic_fund.py（由 armstrong_bt 的 codes\utils\bt_fund.py 同步）—— Armstrong《Basic Topology》第 5 章 The fundamental group 的數學（純 Python＋numpy，不 import manim）

常數：`SAGE_DIR`、`TAU`、`PROB21`、`KLEIN_T`、`KLEIN_U`、`PI1_TABLE`、`DUNCE`、`BROUWER_F`、`POLY`、`P_OUT`、`POLY_TESTS`、`FTA_P`、`FTA_RADII`、`PROB26`

- `e(theta)` — e^{2πiθ}（θ 以圈為單位）。
- `straight_line(fx, gx, t)` — 
- `sphere_homotopy(fx, gx, t)` — 
- `EX3_ALPHA(s)` — [0,1/2] 逆時針一圈、[1/2,3/4] 逆時針一圈、[3/4,1] 順時針一圈（p. 89）。
- `EX3_BETA(s)` — 
- `ex3_F(s, t)` — p. 89 的同倫（相對 {0,1}）：exp 4πis/(t+1)、exp 4πi(2s − 1 − t)、exp 8πi(1 − s)。
- `disc_twist(r, theta, t=1.0)` — 問題 3：h(r, θ) = (r, θ + 2πr)；F_t = (r, θ + 2πrt)（θ 以弧度）。
- `loop_mul(a, b)` — 
- `loop_inv(a)` — 
- `const_loop(p)` — 
- `REPARAM_ASSOC(s)` — (α.β).γ = (α.(β.γ))∘f（p. 92）：f = 2s、s + 1/4、(s + 1)/2。
- `REPARAM_E(s)` — e.α = α∘f：f = 0（s ≤ 1/2）、2s − 1（p. 93）。
- `REPARAM_INV(s)` — α.α⁻¹ = α∘f：f = 2s、2 − 2s；f(0) = f(1) = 0 ⇒ 和常數 0 相對 {0,1} 同倫。
- `thm517_H(s, t, F, alpha, p)` — 定理 5.17 的 H：γ(1 − 4s)、G((4s + t − 1)/(3t + 1), t)、γ(2s − 1)，其中 γ(s) = F(p, s)、G(s, t) = F(α(s), t)。
- `lift_uv(zs, start=None, delta=0.05)` — 書上的做法：把樣本切成幾段，每段整個在 U（離 −1 至少 delta）或 V（離 1 至少 delta）裡，
- `lift_unwrap(zs, start=0.0)` — 
- `degree(loop, n=4001)` — 
- `lift_homotopy(F, m=200)` — 問題 20：每個 t 把 s ↦ F(s, t) 從 0 提升；回傳右邊 F̃(1, t) 的值（應該是常數整數）。
- `prob21(which, n=3)` — 
- `aff(a, b, c, d, e_, f_)` — (x, y) ↦ (a x + b y + e, c x + d y + f) 的 3 × 3 矩陣（Fraction）。
- `amul(A, B)` — 
- `ainv(A)` — 
- `klein_relations()` — 
- `lens_free(p, q, trials=200, seed=3)` — g(z₀, z₁) = (ζ z₀, ζ^q z₁)，ζ = e^{2πi/p}；gᵏ（0 < k < p）沒有固定點 ⇒ 最小位移 > 0。
- `sphere_pieces(loop, n=2001)` — 定理 5.12：S² = U ∪ V（U = 去北極、V = 去南極），把迴圈切成每段落在 U 或 V 的段數（貪婪）。
- `retract_G(x, t)` — 
- `dunce_homology()` — 
- `strip_boundary_components(N=6, M=2, twist=False)` — [0, N] × [0, M] 的方格帶，x = N 粘回 x = 0（twist 時 y ↦ M − y）。邊界 = y = 0 與 y = M 的水平邊；回傳邊界的連通塊數。
- `cos_fixed(tol=1e-13)` — [0,1] 上 f = cos 的不動點（二分 cos x − x）。
- `brouwer_f(x)` — 
- `brouwer_fixed()` — 
- `retraction_point(fx, x)` — 從 f(x) 往 x 的方向延伸，碰到單位圓的點（x ≠ f(x)）：x + λ(x − f(x))，λ ≥ 0。
- `crossings(poly, p, x)` — 
- `winding_poly(poly, x)` — 
- `fta_winding(R, n=4001)` — 
- `mobius_boundary_degree(n=4001)` — Möbius 帶 = [0,1] × [−1,1] 粘 (0, y) ~ (1, −y)，形變收縮到中心圓 y = 0；邊界圓 y = ±1 繞中心圓 2 次。
- `annulus_twist_loop(n=4001)` — 問題 23：A = {1 ≤ r ≤ 2}，h(r, θ) = (r, θ + 2π(r − 1))；α(s) = (s + 1, 0)、β = hα；α⁻¹β 繞原點的圈數。
- `check()` — 

## `combkit.basic_homol`

basic_homol.py（由 armstrong_bt 的 codes\utils\bt_homol.py 同步）—— Armstrong《Basic Topology》第 8 章 Simplicial homology 的數學（純 Python＋numpy，不 import manim）

常數：`SAGE_DIR`、`FIG82_TRIS`、`FIG82_B`、`FIG85`、`HEX`、`TRI3`、`HEX_TO_TRI`、`FIG88`、`TORUS_Z1`、`TORUS_Z2`、`TORUS_ZD`、`TORUS_ROW1`、`EXPECT`、`HOMOLOGOUS_TESTS`

- `perm_sign(seq)` — 
- `osimp(seq)` — 有向單形 → (排序後的 tuple, ±1)；有重複的頂點回傳 None。
- `chain(*terms)` — chain((係數, (v₀, …, v_q)), …)。
- `add(*cs)` — 
- `scale(a, c)` — 
- `sub(c1, c2)` — 
- `bd_simplex(key)` — 
- `bd(c)` — 
- `cycle_of(vs)` — 頂點的圈 v₀ v₁ … v_k v₀ → 1 鏈 (v₀,v₁) + … + (v_k,v₀)。
- `chain_str(c, names=None)` — 
- `fig82()` — 
- `smith_full(A)` — 整數矩陣 A（m × n）→ (D, U, V)，U A V = D 對角、dᵢ | dᵢ₊₁、U、V 可逆。
- `solve_int(A, b)` — A x = b 的整數解（沒有就回傳 None）。
- `is_boundary(K, z)` — z（q 鏈）是不是 K 的某個 (q+1) 鏈的邊界；是就回傳那個鏈。
- `homologous(K, z1, z2)` — 
- `cycle_rank(K)` — Z₁ 的秩 = E − V + (連通塊數)。
- `fundamental_cycle(K)` — 可定向閉曲面：所有三角形相容定向的和（例 3）。
- `cone_d(apex, c)` — 例 4 的 d：σ 不含頂點 apex 時 d(σ) = (apex, σ)，否則 0。
- `cone_identity_ok(L, apex)` — 在 CL 上檢查 ∂d(σ) + d∂(σ) = σ（每個正維單形）。
- `ab_vs_H1(K)` — 
- `mobius_problem3()` — 問題 3：Möbius 帶（圖 6.2 的 5 格長條）的三角形照順序一個接一個相容定向，回傳總和的邊界：
- `dual_bipartite(K)` — 
- `torus_problem4_5()` — 問題 4：每對相鄰三角形都不相容——對偶圖是二部圖才做得到（3 × 3 格子是：上、下三角形兩色）；
- `dunce_hat(m=3)` — 三角形的三條邊照 a a a⁻¹ 粘（圖 5.11）：每邊分 m 段（標 a₀…a_{m−1}），內圈 3m 個新點、一個中心點；
- `mobius_center(n=3)` — 問題 9：中線是子複形的 Möbius 帶：上 t、中 m、下 b 三排各 n 點，第 n 欄粘回第 0 欄時上下對調。
- `problem9(n=3)` — 
- `holed(K, k)` — 挖掉 k 個頂點互不相交的三角形（回溯找第一組）→ 有 k 個邊界圓的曲面。
- `problem10(K)` — 三個洞的邊界圓 z₁、z₂、z₃：找 λ, μ ∈ {±1} 使 z₃ ~ λz₁ + μz₂。
- `cross_polytope(n)` — ∂(n+1 維正交多面體) ≅ Sⁿ：頂點 ±eᵢ（i < n + 1），每個坐標選一個號的頂點張成一個 n 單形。
- `projective(n)` — Pⁿ = Sⁿ／對蹠：正交多面體重分一次再取商（問題 8；條件 (a)(b) 檢查過）。
- `betti(K)` — 有理係數的 Betti 數（numpy 秩；大複形用，不含撓）。
- `two_tetra()` — 問題 11(b)：兩個空心四面體沿一條邊粘。
- `chain_map(s, c)` — 單純映射 s（頂點 → 頂點）誘導的 s_q。
- `lemma84_ok(K, s)` — 
- `degree_examples()` — (圓 z ↦ z²：s(六邊形的圈) = 2 × 三角形的圈, 八面體對蹠：s(基本圈) = −基本圈)。
- `stellar(K, A, v)` — K'：不含 A 的單形不動；A < B 的 B 換成錐 v * (B 邊界上不含 A 的單形)。
- `chi_map(A, v, c)` — 重分鏈映射 χ：σ 含 A 時把 σ 寫成 (v₀…v_k = A 的頂點, 其餘)，χ(σ) = Σ(−1)ⁱ(v, v₀…v̂ᵢ…v_k, 其餘)；否則 χ(σ) = σ。
- `theta_map(K1, A, v)` — θ：K' → K，v ↦ A 的第一個頂點，其他不動。
- `stellar_checks(K, A, v=None)` — 回傳 (χ 是鏈映射, θχ = 1, 同調相同, χ 相同)。
- `bary_by_stellar(K)` — 依維數由大到小，把 K 的每個單形都做一次星形重分 → 重心重分（f 向量相同）。
- `fig88()` — χ(v₀, v₁, v₂) = (v, v₁, v₂) − (v, v₀, v₂)；∂χ = χ∂。
- `chain_homotopy(K, L, s, t)` — 接近的單純映射 s, t：K → L（每個 σ 的 s(σ) ∪ t(σ) 是 L 的單形 = carrier）。
- `chain_homotopy_ok(K, L, s, t)` — 
- `close_pair(K)` — K¹ → K 的兩個單純逼近（恆等映射）：重心 Â ↦ A 的最小／最大頂點。
- `sd_chain(lab, c)` — 1 鏈的重分：(a, b) ↦ (a, ab) + (ab, b)（用 K¹ 的編號）。
- `named()` — 
- `homologous_tests()` — Sage 對照用：(複形, z, 預期是不是邊界)。
- `check()` — 
- `sage_input()` — 

## `combkit.basic_ident`

basic_ident.py（由 armstrong_bt 的 codes\utils\bt_ident.py 同步）—— Armstrong《Basic Topology》第 4 章 Identification spaces 的數學（純 Python＋numpy，不 import manim）

常數：`SAGE_DIR`、`TAU`、`FINITE_EX`、`GLUE_BAD`、`ID2`、`N_T`、`TORUS_ACTIONS`、`SPACES`、`EXPECT`、`QUATS`、`SQ2`、`CRYST`、`P_DIR`、`HAWAII`

- `mobius_partner(x, y)` — R = [0,3] × [0,1]；垂直邊上的點 (0, y) 和 (3, 1 − y) 粘在一起，其他點自成一類。
- `mobius_point(x, y, R=1.6, w=1.0)` — R 的點 (x, y) 在 𝔼³ 裡的 Möbius 帶上的位置：繞一圈 u = 2πx/3，寬度方向轉半圈。
- `quotient_topology(X, opens, classes)` — 有限空間 X（opens：開集的 frozenset 列表）依 classes（分割）粘合；回傳商空間的開集（以類別編號的 frozenset 表示）。
- `torus_classes(n)` — 格點 (i/n, j/n)（0 ≤ i, j ≤ n）依 (i mod n, j mod n) 分類 → {類的大小: 個數}。
- `cone_point(x, t, v=None)` — 幾何錐：t v + (1 − t) x，v = (0, …, 0, 1)；x 是 𝔼ⁿ 的點（放進 𝔼ⁿ⁺¹ 的 xₙ₊₁ = 0）。
- `ball_to_sphere(p)` — Bⁿ → Sⁿ：半徑 r 的點送到「離南極 πr 弧度」的地方；r = 1（整個邊界）全部到北極。
- `glue_bad(x)` — 
- `fig42_arc(n)` — 
- `first_arc_within(eps)` — p = 角度 0（= 2π）；第 n 段弧的右端離 p 2π·2^{−n}；回傳第一個 < eps 的 n。
- `coset_meets(alpha, lo, hi)` — 取 (lo + hi)/2 − alpha 的小數第 d 位四捨五入（d = 1, 2, …），第一個讓 alpha + r 落進 (lo, hi) 的 r。
- `cube_complex(shape, periodic)` — 方格複形：週期的軸是圓、不週期的軸是線段 [0, L]。胞腔 = (左下角, 方向軸)。
- `cube_surface(m)` — 立方體 [−m, m]³ 的表面（= S²），每面 (2m)² 個小方格。
- `act(g, cell, norm)` — g = (A, t)：A[a] = (σ(a), ±1) 表示 A e_a = ±e_σ(a)，x ↦ A x + t。回傳 (像胞腔, 定向的正負號)。
- `quotient(cx, g)` — 被 Z₂ = {1, g} 作用的商複形；要求：被 g 映到自己的胞腔是逐點固定的（否則不是胞腔作用）。
- `collapse(cx, parts)` — 把每個子複形 parts[i]（判斷胞腔的函式）各自捏成一點 ('*', i)。
- `matrices(cx)` — 
- `smith_diag(M)` — 整數矩陣的 Smith 標準形對角元（非零的，絕對值）。
- `homology(cx)` — 回傳每一維的不變量（Sage 的寫法：0 代表 ℤ，d > 1 代表 ℤ/d；排序過）。
- `euler(cx)` — 
- `name_of(inv)` — 不變量 → 文字，例如 [2, 0] → 'ℤ ⊕ ℤ/2'。
- `lens_complex(p, q)` — 問題 33 的雙角錐粘成 L(p, q)：頂點 a（所有 aᵢ）、b（b₀ = b_q）；邊 E = [aᵢ, aᵢ₊₁]、Fᵢ = [aᵢ, b₀]；三角形 Tᵢ；一個 3 胞腔。
- `problem7_table()` — 問題 7 (a)–(c) 與問題 2、Bⁿ/Sⁿ⁻¹ 的同調（(d) 是無限的，見導讀）。
- `quat_mul(p, q)` — 
- `quat_to_rot(q)` — v ↦ q v q⁻¹ 在純四元數 (i, j, k) 上的矩陣；q 不必是單位的（除以 |q|²）。可用 Fraction。
- `rot_path(t)` — 繞 z 軸轉 t：四元數 (cos(t/2), 0, 0, sin(t/2))；t = 2π 時四元數是 −1，旋轉是 I。
- `steps_to_reach(theta, eps)` — 定理 4.11：每步最多轉 eps（開弧 (−eps, eps)），到 theta 至少要幾步。
- `gl_path_det(t)` — I 到 diag(1, −1) 的直線路徑 (1 − t)I + t·diag(1, −1) 的行列式 = 1 − 2t：t = 1/2 時掉出 GL(2)。
- `rot2(a)` — 
- `refl2(a)` — 對角度 a/2 的直線反射（行列式 −1）。
- `o2_relations(a=0.7, b=1.9)` — 
- `o2_not_product()` — 
- `stabilizer_check(n=3, trials=20, seed=4)` — A e₁ = B e₁ ⇒ A⁻¹B 固定 e₁ ⇒ A⁻¹B = diag(1, C)，C ∈ O(n − 1)。
- `flow_segments(slope, k)` — 從 (0, 0) 出發、斜率 slope 的直線在單位正方形裡的前 k 段（碰到邊就從對邊進來）。
- `bottom_hits(N, slope=SQ2)` — 直線 y = slope·x 碰到 y = k（k = 0..N−1）時的 x mod 1：環面上軌道和「底邊圓」的交點。
- `gap_lengths(N, slope=SQ2)` — 
- `closest_returns(K, slope=SQ2)` — k = 1..K 裡，k/slope 離整數的距離創新低的 k（回到出發點附近最近的時刻）。
- `segments_until_closed(p, q)` — 斜率 q/p（最簡）的直線從 (0,0) 出發，在正方形裡走幾段回到原點（= p + q − 1）。
- `cryst_orbit(key, p=P_DIR, R=3)` — 
- `dirichlet(key, p=P_DIR)` — {x : |x − p| ≤ |x − g(p)|，所有 g} 的多邊形（精確有理數）→ (頂點, 面積)。
- `p2_embed(p)` — 
- `p2_recover(j)` — 從 j(p) 算回 ±p：x² + y² = √((x² − y²)² + 4(xy)²) 是實數才成立的關鍵一步。
- `kb_e5(x, y)` — 
- `kb_e4(x, y)` — 
- `kb_class(i, j, N, M)` — [0, 2π] × [0, π] 的格點 (2πi/N, πj/M)：(0, y) ~ (2π, y)、(x, 0) ~ (2π − x, π)；回傳代表元。
- `kb_injective(f, N=24, M=12)` — 
- `check()` — 
- `sage_input()` — 

## `combkit.basic_surf`

basic_surf.py（由 armstrong_bt 的 codes\utils\bt_surf.py 同步）—— Armstrong《Basic Topology》第 7 章 Surfaces 的數學（純 Python＋numpy，不 import manim）

常數：`SAGE_DIR`、`KLEIN_CURVES`、`TORUS_SWAP`、`TORUS_SHIFT`、`CLASS`

- `tris(K)` — 
- `edges(K)` — 
- `verts(K)` — 
- `facets(K)` — O(N) 版的極大單形。
- `edge_tris(K)` — 
- **class `_UF`** — 
  - `.find(x)` — 
  - `.union(a, b)` — 
  - `.classes()` — 
- `components(K)` — 
- `curve_complex(cyc)` — 
- `surface_report(K, boundary=False)` — 回傳 (是不是, 理由)。boundary=False：閉組合曲面（§7.2 的四個條件）；True：允許邊界（問題 5）。
- `induced(order)` — 三角形 (v₀, v₁, v₂) 誘導的邊方向：刪 vᵢ，i 偶數照順序、i 奇數反過來 ⇒ v₀→v₁、v₁→v₂、v₂→v₀。
- `orient(K)` — (True, {三角形: 有序三元組}) 或 (False, [A₁, …, A_k])：相鄰的 Aᵢ、Aᵢ₊₁ 相容，A_k、A₁ 不相容。
- `orientable(K)` — 
- `orientation_signs(K, h)` — 單純同胚 h（頂點的置換）對每個三角形的定向是保持 (+1) 還是反轉 (−1)；K 要可定向。
- `dual_graph(K, tree=None)` — 
- `graph_connected(nodes, gedges)` — 
- `dual_numbers(K)` — (χ(T), χ(Γ), Γ 的秩 1 − χ(Γ), Γ 連通, Γ 是樹)。
- `sd(K)` — 快速重心重分：(K¹, lab)，lab[frozenset(K 的單形)] = K¹ 的頂點編號。
- `push(L, lab)` — 子複形 L ⊂ K 推到 K¹ 裡（L¹，用 K¹ 的編號）。
- `sd2(K)` — 
- `thicken(K, L)` — N = K² 裡碰到 |L| 的單形（加上面），M = 不碰 |L| 的單形（加上面）。L² 在 K² 裡是滿子複形，所以「碰到」= 有頂點在 L² 裡。
- `boundary_circles(C)` — 
- `piece_type(C)` — 有邊界的曲面塊：disc（χ = 1、1 個邊界圓）、cylinder（χ = 0、2 個）、mobius（χ = 0、1 個）。
- `thicken_type(K, cyc_or_L)` — 
- `star_chain(K, cyc)` — 引理 7.10：沿 L¹ 走（頂點、邊中點交替），每次加一個閉星形 star(w, K²)：
- `separates(K, edge_list)` — |K| − |L| 有幾塊：三角形之間只能穿過不在 L 裡的邊。
- `cyc_edges(cyc)` — 
- `fundamental_cycles(K)` — 極大樹 + 一條非樹邊 → 一個簡單閉折線（頂點的圈）。
- `surgery(K, curves)` — 沿幾條互不相交的簡單閉折線做手術：K* = M ∪ (M 的每個邊界圓的錐)。
- `classify(K)` — 閉組合曲面 → ("S2", 0)、("H", p)、("M", q)。
- `first_nonseparating(K)` — 
- `reduce_to_sphere(name)` — 推論 7.12：一直沿不分割的曲線做手術直到 χ = 2；回傳每一步 (χ 前, 加厚的種類, χ 後, 三角形數)。
- `klein_curves()` — 
- `TN_split(K)` — §7.3：N(T)、N(Γ) 都在 K² 裡；檢查 (a) 聯集是全部三角形、(b) 交集是一個圈（= N(T) 的邊界圓）、N(T) 是圓盤。
- `mobius_witness(K)` — 圖 7.12：定向卡住時的三角形圈 → K¹ 裡穿過重心與邊中點的折線，加厚（在 K³ 裡）是 Möbius 帶。
- `word_H(p)` — 
- `word_M(q)` — 
- `word_holes(r)` — 
- `word_Hr(p, r)` — 
- `word_Mr(q, s)` — 
- `word_str(w)` — 
- `word_info(w)` — 多邊形的邊依序讀；成對的字母要粘起來，單獨的是邊界。回傳 V、E、χ、可定向、邊界圓數、種類 (H/M, 屬, 邊界)。
- `pi1_ab(w)` — 閉曲面、多邊形的頂點全部粘成一點時 π₁ = ⟨字母 | w⟩；回傳交換化的不變量（0 = ℤ）。
- `free_rank(w)` — 有邊界的曲面 ≃ 圖：π₁ 是秩 1 − χ 的自由群（問題 27、30）。
- `polygon_model(K)` — 問題 6：沿對偶圖的生成樹一個個加三角形，得到 n + 2 邊的多邊形；回傳 (三角形順序, 有向邊 [(u, v)])。
- `polygon_word(K)` — 
- `polygon_numbers(K)` — (三角形數 n, 多邊形邊數, 粘成的圖 Γ 的點數、邊數, χ(Γ) + 1)。
- `connected_sum(K1, K2)` — 各挖一個三角形，把三個頂點對齊粘起來（K2 的編號平移到 K1 之後）。
- `H_complex(p)` — 
- `M_complex(q)` — 
- `center_grid(nx, ny)` — nx × ny 的方格環面，每格加中心點切成 4 個三角形（對反射對稱，作用才會是單純的）。
- `center_action(nx, ny, flip)` — (x, y) ↦ (x + nx/2, −y)（flip，反轉定向）或 (x + nx/2, y)（平移，保持定向），都沒有固定點、g² = 1。
- `free_quotient(nx=6, ny=3, flip=True)` — 
- `named()` — 
- `surgery_samples()` — Sage 對照用：一次手術的結果（和加厚的 N）。
- `check()` — 
- `sage_input()` — 

## `combkit.basic_topo`

basic_topo.py（由 armstrong_bt 的 codes\utils\bt_intro.py 同步）—— Armstrong《Basic Topology》書前＋第 1 章（Introduction）的數學（純 Python，不 import manim）

常數：`PHI`、`SAGE_DIR`、`POLYS`、`CUBE_SCHLEGEL`、`HOM_TABLE`、`WRAP_DELTA`、`SUP_EXAMPLE`、`SURFACE_LIST`、`KLEIN`、`ANNULUS_LOOPS`、`CHAPTER_MAP`、`SAGE_POLYS`

- **class `Poly`** — 
  - `.euler()` — 
  - `.edge_faces()` — 
  - `.components()` — 
  - `.is_polyhedron()` — 書 p. 2 的條件：兩個多邊形相交就交在一條公共邊、每條邊恰在兩個面上、每個頂點周圍的面接成一圈。
- `vef(name)` — 
- `graph_components(n, edges)` — 
- `cycle_rank(n, edges)` — 
- `spanning_tree(p, root=0)` — 
- `dual_graph(p, tree)` — 
- `find_cycle(n, edges)` — 回傳一個圈（頂點序列，首尾不重複）；森林回 None。重邊算一個長度 2 的圈。
- `staudt(name)` — 
- `face_angles(p, k)` — 
- `sph_area_girard(p, k)` — 
- `sph_area_solid(p, k)` — 第二種算法：從第一個頂點扇形三角化，各三角形用 Van Oosterom–Strackee 的立體角公式。
- `legendre(name)` — 
- `hom_f(x)` — 
- `hom_f_inv(y)` — 
- `hyperboloid_to_annulus(r, theta, z)` — 
- `stereo(x, y, z)` — 
- `stereo_inv(X, Y)` — 
- `wrap(x)` — 
- `sup_dist(f, g, n=2001, a=0.0, b=1.0)` — 
- `surface(handles=0, mobius=0)` — 
- `mobius_cut(k, c)` — k 個半扭的帶子 [0,1)×[−1,1]，(1, t) ~ (0, (−1)^k t)；沿 |t| = c 剪開（c = 0：沿中線）。
- `line_graph(n)` — 
- `grid_graph(n)` — 
- `circle_graph(n)` — 
- `spike_graph(n, m)` — 圓（n 個點）在頂點 0 接一根 m 段的刺。
- `cut_components(graph, v)` — 
- `cut_points(graph)` — 
- `winding(loop, n=4000)` — 
- `regular_solutions()` — 
- `sage_input()` — 
- `check()` — 

## `combkit.basic_tri`

basic_tri.py（由 armstrong_bt 的 codes\utils\bt_tri.py 同步）—— Armstrong《Basic Topology》第 6 章 Triangulations 的數學（純 Python＋numpy，不 import manim）

常數：`SAGE_DIR`、`TETRA`、`MOBIUS`、`CYL`、`TORUS9`、`KLEIN9`、`BAD_TORUS1_TRIS`、`TRI_PTS`、`EX68`、`OCTA_PTS`、`OCTA`、`ANTIPODE`、`EXPECT`

- `closure(facets)` — 
- `by_dim(K)` — 
- `f_vector(K)` — 
- `euler(K)` — 
- `facets_of(K)` — 
- `boundary_edges(K)` — 
- `is_surface(K)` — 每條邊在 1 或 2 個三角形裡；每點的 link（對面的邊）是一條路徑或一個圈。
- `strip_complex(n=5, twist=True)` — n 個方格的長條（上排 a₀…a_n、下排 b₀…b_n，每格一條對角線）；最後一欄粘回第一欄（twist 時上下對調）。
- `grid_surface(twist=False, n=3)` — n × n 格子（每格一條對角線），左右粘、上下粘（twist 時上下粘反向）→ 環面或 Klein 瓶。
- `cone(K, apex)` — 
- `p2_from_mobius()` — 
- `double_torus()` — 兩個 TORUS9：第二個的頂點 +9；把第二個的三角形 (9, 10, 13) 粘到第一個的 (0, 1, 4)，再把兩個三角形都拿掉。
- `boundary_matrix(K, k)` — 
- `homology(K)` — 每一維的不變量（Sage 的寫法：0 = ℤ，d > 1 = ℤ/d；排序過）。
- `barycentric(K)` — K¹：頂點是 K 的單形（frozenset），單形是嚴格遞增的鏈 A₀ < A₁ < … < A_k。
- `sd_counts(n, m)` — n 維單形（含所有面）做 m 次重心重分後的 f 向量。
- `sd_geometric(m)` — 正三角形（邊長 1）做 m 次重心重分：回傳 (三角形列表（座標）, mesh)。
- `subdivide_1d(vs, m)` — 
- `approx_ok(Kv, s, L, f, samples=60)` — s：Kv 的頂點 → L 的頂點；檢查單純（相鄰頂點的像相鄰或相同）且 s(x) ∈ carrier(f(x))（每段取樣＋f 的像碰到 L 頂點的點）。
- `approx_list(m, monotone=False)` — Kᵐ → L 的所有單純逼近（頂點對應）；monotone=True 只留不遞減的（K² 上：全部 32 個，其中不遞減的 6 個）。
- `approx_count(m, monotone=False)` — 
- `ex68_witness()` — K 本身（不重分）：s(0) = 0、s(1) = 1、s(1/3) 被逼成 2/3；書上的破綻（p. 129）：x = 1/2 時 f = 1/4 的 carrier 是 [0, 2/3]，但 s(1/2) = 3/4。
- `circle_star_m(deg=2, nK=3, nL=3, max_m=6)` — 圓 = 正 nK 邊形（頂點在 k/nK 圈）；L 同理 nL。f(θ) = deg·θ。找最小的 m 使得 Kᵐ 的每個頂點 u 都有 L 的頂點 v，
- `maximal_tree(K, root=None)` — 
- `presentation(K, L_edges=None)` — G(K, L)：生成元 = K − L 的邊 (i, j)、i < j；關係 = K 的每個三角形 (i, j, k)：g_ij g_jk g_ik⁻¹ = 1（L 的邊當成 1）。
- `abelianize(gens, rels)` — 
- `bouquet(n)` — n 個三角形共用頂點 0（圖 6.13）。
- `simplex_boundary(n)` — 
- `act_sd(K, g, relabel)` — 把頂點上的作用 g 推到重心重分：K¹ 的頂點是 K 的單形（frozenset），g 作用在每個元素上。
- `orbit_scheme(K, g)` — G = {1, g}：頂點的軌道（取最小代表）、K/G 的單形（頂點換成軌道後的集合）。
- `prob28_ok(K, g)` — (a) 1 單形的兩個頂點不在同一軌道；(b) 若 v₀…v_k a、v₀…v_k b 都是單形且 a、b 同一軌道，則有 h ∈ G 固定 vᵢ 且 h(a) = b。
- `octa_quotients()` — K、K¹、K² 的商：(f 向量, χ, 條件 (a)(b))。
- `moment_curve(k, m)` — x_i = (i, i², …, i^{2m+1})，i = 1..k；任 2m + 2 個點（齊次座標補 1）的行列式都 ≠ 0。
- `aerial_count(n)` — F₂ = ⟨x, y⟩ 的 Cayley 樹：字長 ≤ n 的元素個數 1 + 4(3ⁿ − 1)/2。
- `schreier_rank(k)` — F₂ → ℤ_k（x ↦ 1、y ↦ 0）的核：陪集圖有 k 點、2k 邊 ⇒ 秩 = 2k − k + 1 = k + 1。
- `line_circles_rank(N)` — 實數線 [0, N] 上每個整數 1..N 掛一個三角形（圖 6.19）：生成元數 = 邊 − 點 + 1 = N。
- `named()` — 
- `check()` — 
- `sage_input()` — 

## `combkit.billi_forms`

billi_forms.py —— 撞球軌跡（billiart）的數學：多邊形撞球（展開法、Fagnano 軌道）、橢圓撞球（焦散線、

常數：`DATA`、`SLOPES`、`TRIANGLES`、`ELL`、`ELL_Q`、`PONCELET_N`、`PORISM`、`STADIUM_L`、`LYAP_L`、`LORENTZ_R`、`_S`、`PENT`、`PENT_AFF`、`SQUARE`、`OUTER_START`

- `cross(a, b)` — 
- `reflect(v, n)` — 
- `poly_hit(V, p, v, skip=-1)` — 
- `poly_orbit(V, p, v, n)` — 
- `fold(u)` — 
- `square_fold(p, q, x0=0.2, y0=0.0)` — 單位正方形裡方向 (q, p) 的軌道：展開成直線 (x0 + q t, y0 + p t)，t ∈ [0, 2]，在每個整數線上摺回來。
- `feet(T)` — 
- `fagnano(T)` — 垂足三角形（頂點依序在邊 BC、CA、AB 上）。
- `ell_next(p, v, a, b)` — 
- `ell_orbit(p, v, n, a=ELL[0], b=ELL[1])` — 
- `joachimsthal(q, v, a=ELL[0], b=ELL[1])` — 
- `caustic_dir(P, lam, a=ELL[0], b=ELL[1])` — 切共焦曲線 x²/(a² − λ) + y²/(b² − λ) = 1 的方向：vᵀ (D P Pᵀ D − g D) v = 0，取向內且逆時針轉的那個。
- `winding(P)` — 
- `poncelet_polygon(lam, phi, n, a=ELL[0], b=ELL[1])` — 
- `poncelet_lambda(m, n, a=ELL[0], b=ELL[1])` — 橢圓焦散線（0 < λ < b²）中撞 n 次剛好轉 m 圈的 λ。
- `ellipse_map(a, b, s, pc)` — Birkhoff 座標：s = 角參數（點 (a cos s, b sin s)），pc = cos(出射方向與逆時針切線的夾角)。
- `stadium_hit(L, p, v)` — 
- `stadium_orbit(L, p, v, n)` — 
- `stadium_point(L, s)` — 弧長 s（從 (−L, −1) 逆時針）→ (點, 單位逆時針切線)。
- `stadium_s(L, q)` — 
- `stadium_map(L, s, pc)` — 
- `lyapunov(map_, x0, n=4000, d0=1e-07, period=None, burn=50)` — Benettin：沿軌道把小擾動往前推、每步重新歸一化，平均 log 伸長率。period：s 的週期（相減時取最近的）。
- `lattice_pt(i, j)` — 
- `lorentz_orbit(r, p, v, n)` — 
- `outer_map(V, P)` — T(p) = 2v − p：v 是使整個多邊形落在射線 p → v 右邊的頂點（P 可以是 (N, 2)）。
- `outer_periods(V, P, nmax=600, tol=1e-09)` — 
- `outer_periods_grid(V, X, Y, nmax=400, tol=1e-08)` — 整張格點的週期（快速版：T 的頂點只看相鄰兩條邊的直線，W_k = {E_k ≤ 0, E_(k−1) ≥ 0}，E_j(p) = (V_(j+1) − V_j) × (p − V_j)）。
- `pent_to_regular(P)` — 
- `sage_input(path)` — 
- `ell_exact_start()` — 
- `check()` — 

## `combkit.bounded_variation`

bounded_variation.py（由 apostol_ma 的 codes\utils\ma_bv.py 同步）—— Apostol《Mathematical Analysis》第 6 章 Functions of Bounded Variation and Rectifiable Curves 的數學（場景記作 BV：from combkit import bounded_variation as BV）

常數：`SAGE_DIR`、`PI`、`R601`、`RATS`、`SIN_PARTS`、`SIN_SUMS`、`HARM_N`、`R602`、`BV_ROWS`、`BV_COLS`、`BV_BOARD`、`BV_STAGES`、`R603`、`QUARTERS`、`R604`、`CIRCLE_N`、`R605`、`LOOP`、`CUSP_L`、`R606`

- `var_sum(f, P)` — 
- `poly_len(X, Y, ts)` — 
- `var_by_crit(f, a, b, crit)` — 
- `jump_points(K=12)` — 
- `jumpy(x)` — f(x) = x + Σ_{1 − 2^{−k} ≤ x} 2^{−k}（右連續、遞增；x 是 Fraction 時回傳精確值）。
- `jumpy_left(x)` — 左極限 f(x−)。
- `jump_at(x)` — 
- `rat_stair(x, N=9)` — 
- `xcos(x)` — 書上例 1：x cos(π/(2x))、f(0) = 0（連續，但在 [0, 1] 不是有界變差）。
- `xcos_exact(k)` — f(1/k) = (1/k)·cos(kπ/2) 的精確值（Fraction）。
- `harmonic_partition(n)` — 
- `harmonic_sum(n)` — 分割 {0, 1/(2n), …, 1/2, 1} 上的 Σ|Δf|（精確）。
- `H(n)` — 
- `x2cos(x)` — 
- `x2cos_d(x)` — 
- `x2cos_variation(U=20000.0)` — x² cos(1/x) 在 [0, 1] 的總變差（非書上的數值）。兩法：(1) 在 f' 的零點 x = 1/u（u ≤ U）分割的 Σ|Δf|；
- `sqrtsin(x)` — 
- `sqrtsin_partition(n)` — 習題 6.1(b)：0, 1/(π/2 + (n−1)π), …, 1/(π/2), 1；值交替 ±√x。
- `p603(x)` — 
- `sin_V(x)` — sin 在 [0, x] 的總變差（0 ≤ x ≤ 2π）。
- `sin_D(x)` — 
- `sin_p(x)` — 
- `sin_n(x)` — 
- `jump_sin(x)` — 
- `jump_sin_V(x)` — 
- `loop_X(t)` — 
- `loop_Y(t)` — 
- `loop_speed(t)` — 
- `pause_phase(t)` — 停頓的路徑 e^{iπ·φ(t)}，t ∈ [0, 3]：φ = t（[0, 1]）、1（[1, 2]）、t − 1（[2, 3]）。
- `pause_s(t)` — 
- `cusp_s(t)` — 
- `cusp_s_inv(s)` — 
- `card_values(code)` — 
- `check()` — 

## `combkit.braid_forms`

braid_forms.py —— 辮與結（braidart）的數學：辮子字詞、閉合、Burau 表示、Alexander 與 Jones 多項式、

常數：`DATA`、`WEAVE`、`GCD_P`、`GCD_Q`、`TORUS3D`、`TABLE_MAX`、`ROOTS_MAX`、`TAPESTRY_MAX`、`FOX`、`LISSAJOUS`、`SEIFERT`

- `lp_clean(p)` — 
- `lp_add(*ps)` — 
- `lp_mul(p, q)` — 
- `lp_eval(p, x)` — 
- `lp_list(p)` — 
- `lp_from(lst)` — 
- `lp_mirror(p)` — 
- `lp_div_exact(p, q)` — p / q（整數係數、整除），否則 ValueError。
- `alex_normalize(p)` — Alexander 多項式的標準形：對稱（Δ(t) = Δ(1/t)）、Δ(1) > 0；p 只確定到 ±tᵏ。
- `knot_table(max_c=ROOTS_MAX, min_c=3)` — 
- `knot(name)` — 
- `strands(w)` — 
- `perm(w, n=None)` — 
- `cycles(w, n=None)` — 
- `components(w, n=None)` — 
- `pm_mul(P, Q)` — 
- `pm_trim(P)` — 
- `burau(w, n=None, reduced=False)` — 
- `pm_entry(P, i, j)` — 
- `alexander(w, n=None)` — 
- `bracket_A(w, n=None)` — 閉合辮子的 Kauffman 括號（⟨圈⟩ = 1），A 的 Laurent 多項式 {次方: 係數}。
- `jones_from_bracket(br, writhe)` — V(t) = (−A³)^(−w) ⟨L⟩，A = t^(−1/4) → {2 × (t 的次方): 係數}。
- `jones_2(w, n=None)` — 
- `jones_eval(J2, t)` — 
- `torus_alexander(p, q)` — 
- `torus_jones_2(p, q)` — V = t^((p−1)(q−1)/2) (1 − t^(p+1) − t^(q+1) + t^(p+q)) / (1 − t²)（正的 T(p, q)，gcd = 1）。
- `braid_pd(w, n=None)` — 閉合辮子的 PD 碼與各分量的邊（依定向）：(pd, comps)。
- `pd_signs(pd, comps)` — 每個交叉的正負號：上股由 d → b 是正（KnotTheory：X[a, b, c, d] 正 ⇔ b 是 d 的下一條）。
- `pd_writhe(pd, comps)` — 
- `pd_bracket_A(pd)` — Kauffman 括號（⟨圈⟩ = 1）：X[a, b, c, d] = A⟨(a b)(c d)⟩ + A⁻¹⟨(a d)(b c)⟩，邊界收縮法。
- `pd_jones_2(pd, comps)` — 
- `arcs(pd)` — 每條邊所屬的弧：上股經過的交叉不切斷，所以 b、d 同一條弧。回傳 {邊: 弧的編號 0…}。
- `pd_alexander(pd, comps)` — Alexander 多項式（結）：Wirtinger 表現的 Fox 導數取交換化，刪一列一欄取行列式（單位根上數值求值）。
- `fox(pd, p)` — p 著色：每個交叉 2·(上股的弧) − (下股進) − (下股出) ≡ 0 (mod p)。回傳 (零空間維數, 著色 {邊: 顏色})。
- `nullspace_mod(rows, m, p)` — 
- `columns(w, pack=True)` — 每個交叉放在第幾欄。pack：不共用位置的交叉（|i − j| ≥ 2，可交換）可以放同一欄。
- `smoothstep(s)` — 
- `braid_layout(w, n=None, pack=True, m=48, h=1.0)` — 畫閉合辮子的片段。座標 (x, y, z)：x 是欄（0…T），y 是位置（1…n），z 是上下（+h 在上、−h 在下）。
- `braid_curves(w, n=None, pack=True, m=48, h=1.0, frac=1.0)` — 閉合辮子每個分量的閉曲線（版面座標 (x, y, z)，x ∈ [0, T)，每欄 m 點；分量的順序和 braid_pd 相同）。
- `open_strands(w, n=None, pack=True, m=48, h=1.0)` — 不閉合的辮子：每一股（依起點 1…n）的折線（版面座標 (x, y, z)，x ∈ [0, T]）。回傳 (list, T)。
- `annulus(P, T, r_out, dr, c=(0.0, 0.0), dtheta=0.02)` — (x, y, z) → 環形：θ = 2πx/T（逆時針），r = r_out − (y − 1)·dr；位置 1 在最外圈（保持定向，不鏡像）。
- `curve_pd(curves, R=None)` — 閉曲線（list of (m, 3)，最後一點不重複第一點）投影到 R 的前兩列，第三列是深度（大的在前）。
- `linking_numbers(cp)` — curve_pd 的結果 → L[i, j] = 分量 i 在上、j 在下的交叉的正負號總和（i ≠ j 時就是連結數，L 對稱）。
- `gauss_linking(C1, C2)` — Gauss 連結積分（數值）：(1/4π) ∮∮ (r1 − r2)·(dr1 × dr2) / |r1 − r2|³。
- `lissajous(nx, ny, nz, px, py, pz=0.0, m=3000)` — 
- `torus_curve(p, q, m=3000, R=1.0, r=0.42)` — T(p, q)：繞中心軸 p 圈、繞管子 q 圈（p 股的閉合辮子 (σ1…σ_(p−1))^q）。
- `borromean(m=2000, a=2.0, b=1.0)` — 
- `view(az, el)` — 繞 z 轉 az、再往前傾 el（和 geo_art.view 相同）：列 = 畫面的 x、y、深度。
- `identify(J2, A, max_c=ROOTS_MAX)` — 結表裡 Jones（或其鏡像）與 Alexander 都相同的結 → [(名字, 是否鏡像)]。
- `lissajous_name(J2, A)` — Lissajous 結的名字：結表裡唯一的那一個；不在表裡但 Jones、Alexander 等於 3_1 # 3_1* 的叫 '3_1#3_1*'。
- `sage_data()` — 
- `lucas(n)` — 
- `check()` — 

## `combkit.bv_forms`

bv_forms.py —— apostolart 第五批（Apostol《Mathematical Analysis》2e 第 6 章「有界變差函數與可求長曲線」）10 張平面作品（41–50）的數學。

常數：`SAGE_JSON`、`PI`、`LEV41`、`S41_M`、`K42`、`CRIT42`、`V42`、`HARM43`、`X2COS_V`、`_X2C`、`M44`、`V44_TOTAL`、`CRIT44`、`Q44`、`JUMPS45`、`C45`、`V45_TOTAL`、`M46`、`L46`、`_CX46`、`_CY46`、`VX46`、`VY46`、`K47`、`LEN47`、`L48`、`N48`、`T_EQ48`、`T_ARC48`、`A49`、`CRIT49`、`V49`、`BOUND49`、`X49`、`P49`、`MIDS50`、`PERIM0`、`SAGE_TOL`

- `var_sum(f, P)` — 
- `dense_var(f, a, b, n=200001)` — 細格點上的 Σ|Δf|（第二法；分段單調時隨 n 增加趨近 V）。
- `lev41(d)` — 
- `jump41(d)` — 
- `dyadics41(L)` — 
- `J41(x, depth=90)` — x 是二進分數（Fraction）時給精確值：前 L 層逐層數，第 L 層以後的尾巴 = x (2/3)^L；其他 x 給浮點（加到第 depth 層）。
- `f41(x)` — 
- `f41_left(d)` — 
- `s41_count(m)` — |S_m|：3ʲ < m 的層的點數和（公式）。
- `graph41(L=10)` — 畫圖用：第 L 層的二進分數切成小段，每段 (a, f(a)) → (b, f(b−))（段內更細的跳都小於 3^{−L−1}）。
- `T6(x)` — 
- `dT6(x)` — 
- `part42(k)` — 
- `sigma42(k)` — 
- `harm43(n)` — 
- `x2cos_V_from(eps)` — x² cos(1/x) 在 [eps, 1] 的總變差（在 f′ 的零點切開）；eps ≥ 1/1100。
- `f44(x)` — 
- `V44(x)` — 
- `D44(x)` — 
- `p44(x)` — 
- `n44(x)` — 
- `f45(x)` — 
- `f45_left(x)` — 
- `V45(a, b)` — f 在每個 [k, k+1] 上單調（跳躍的方向和 cos πx 一致），所以 V(a, b) = 在整數點切開的 Σ|Δf|。
- `V45_left(x)` — V(x−)：左極限（在跳點等於 V(x) − |跳|）。
- `hypo46(t)` — 
- `poly46(m)` — 
- `koch47(k)` — 第 k 層的頂點（複數，閉合：最後一點 = 第一點）。邊長 1 的正三角形、中心在原點、往外長。
- `card48(t)` — 
- `s48(t)` — 
- `s48_inv(s)` — 
- `f49(x)` — 
- `df49(x)` — 
- `V49_crit()` — 
- `sigma49()` — 
- `W50(x)` — 
- `shape50(i, n=400)` — 第 i 個區域的 (x, f, g)。
- `perim50(i)` — Γ 的長度 = ∫√(1 + f′²) + ∫√(1 + g′²)（f、g 光滑，習題 7.21 的公式）。
- `sage_values()` — 和 sage_check/bv_forms_sage.py 同樣的數字，由本模組算。
- `check_sage()` — 
- `check()` — 

## `combkit.cartpole`

cartpole.py —— 推車上的倒單擺（質點擺錘、無質量桿）：能不能用推車的運動讓擺不倒、甚至指定 θ(t)？

常數：`Q_DEFAULT`、`R_DEFAULT`、`H9`

- **class `CartPole`** — 
  - `.accel(s, F)` — 
  - `.force_for_accel(s, a)` — 
  - `.linear()` — 
  - `.ctrb_rank()` — 
  - `.lqr(Q=Q_DEFAULT, R=R_DEFAULT)` — 
  - `.simulate(ctrl, s0, T, dt=0.001, kicks=())` — 
  - `.track(th, thd, thdd, kp=100.0, kd=20.0)` — 
  - `.hold_tilt(th0)` — 
  - `.flat_plan(D=1.0, T=2.0)` — 
- `check()` — 

## `combkit.catalan_forms`

catalan_forms.py —— 卡塔蘭物件的「形狀資料」（catart 平面藝術用；純 Python，不 import manim）。

- `triangle_faces(m: int, diagonals)` — 由對角線與邊界邊找出全部三角形（三個頂點兩兩相連、且內部沒有別的對角線穿過）。
- `face_type(m: int, face)` — 
- `face_types(m: int)` — 
- `segner_counts(n: int)` — 
- `narayana(n: int, k: int)` — 
- `dyck_heights(word: str)` — 
- `peaks(word: str)` — 
- `cell_counts(n: int)` — 把路徑下方切成單位菱形（中心 (x, y)，x+y 為奇，y ≥ 1）；回傳每格被幾條路徑蓋住（h(x) ≥ y+1）。
- `arc_depths(word: str)` — (i, j, 深度)：深度 0 是最外層；依 (深度, i) 排序，畫的時候外層先畫。
- `noncrossing_partitions(n: int)` — 
- `tamari_covers(n: int)` — 
- `tamari_ranks(n: int)` — 
- `tamari_layers(n: int, sweeps: int=12)` — Hasse 圖的分層：每層是樹的編號，用重心法來回排序以減少交叉。
- `tree_flip(t, u, m: int)` — 
- `mondrian(tree, x=0.0, y=0.0, w=1.0, h=1.0, depth=0)` — 每個內部節點切一刀，深度偶數直切、奇數橫切；兩邊的面積比＝左右子樹的葉子數比。回傳每個葉子的矩形。
- `polyominoes(n: int)` — 半周長 n+1：上下兩條格路從 (0,0) 走到 (a,b)（a+b=n+1），只在兩端相遇。回傳 [(a, frozenset 方格 (x, y))]，依寬 a 排序。
- `block_layout(counts, W: float, H: float, aspect: float=1.0, gap: float=0.8)` — 把幾群格子各排成直欄，群與群之間空 gap 格寬；挑格子最大的列數 r。每群由上往下、由左往右填，格子中心對齊原點。
- `check()` — 

## `combkit.chaos_forms`

chaos_forms.py —— 混沌與碎形的平面藝術（chaosart）用的點集、格點與數字（numpy；計算都交給 ds_maps、ds_chaos）。

常數：`SAGE_JSON`、`LOGI`、`WINDOW`、`JULIA_R`、`CASCADE`、`SFR`、`ATTR`

- `hist2d(P, box, W, H, weights=None)` — 
- `bif_density(kind, prange, xrange, W, H, per=4, skip=2000, keep=600, x0=0.2)` — 
- `lyap_columns(kind, prange, W, n=6000, skip=1000)` — 
- `julia_c(q, r=JULIA_R)` — 
- `bulb_centre(q, p=1, steps=60)` — 心臟線上 p/q 泡泡的中心（f_c^q(0) = 0 的根）：從附著點沿外法線走 sin(πp/q)/q² 當初值，再用 Newton（dz/dc 跟著迭代）。
- `julia_phase(c, q, Z, n=None)` — Z（複數陣列，Julia 集內部的點）迭代 n 步（q 的倍數）後最靠近超吸引週期 0 → c → … 的第幾個點 → 0..q−1。
- `koch_island(k)` — 
- `levy(k)` — 
- `attractor(name, n=2000000, t_end=None)` — 
- `plane(name)` — 
- `henon_fix(a=1.2, b=0.4)` — 例 17.3 的映射 x' = a + by − x²、y' = x 的不動點 x = y > 0。
- `henon_hist(box, W, H, n, chunk=20000000)` — 例 17.3 的 Hénon 映射走 n 步（分批接著走，放大圖要上億點）→ box 裡的計數格。
- `henon_multi(frames, n, chunk=20000000)` — 同一條軌道同時數好幾個框：frames = [(box, W, H), …] → [計數格, …]。
- `ifs_hist(maps, probs, box, W, H, n, chunk=20000000, seed=17)` — IFS 的混沌遊戲分批走 n 點（每批換種子、接著上一批的終點）→ 計數格。
- `sier_maps()` — 
- `numbers()` — 
- `check()` — 

## `combkit.chladni_forms`

chladni_forms.py —— 對稱的節線（chladniart）的數學：方板、圓板、正六邊形與正三角形的振動模態（膜的 Laplace 特徵函數），

常數：`DATA`、`SQUARE_GALLERY`、`MIX`、`CIRCLE_GALLERY`、`HERO`、`R2_MAX`、`E1`、`E2`、`NB`、`CLASSES_D6`、`SIZES_D6`、`CHAR_D6`、`CLASSES_D3`、`SIZES_D3`、`CHAR_D3`、`CLASSES_D4`、`SIZES_D4`、`CHAR_D4`

- `square_mode(m, n, X, Y)` — 
- `chladni(m, n, sign, X, Y)` — 
- `circle_mode(m, k, X, Y)` — 
- `bessel_zero(m, k)` — 
- `tri_lattice_domain(shape, L)` — 內點（邊界上的點是 Dirichlet 的 0，不算未知數）。回傳 (axial 座標 list, xy 陣列, 鄰接 list)。
- `lattice_modes(shape, L, k)` — 
- `group_action(shape, L)` — 格點的排列：旋轉 60°（axial (a, b) → (−b, a + b)）與鏡射 (a, b) → (b, a)。三角形用 D₃（旋轉 120°）。
- `classify(V, action, shape)` — V：(n, d) 的特徵空間基底。回傳 {不可約表示: 投影後的維數}。
- `eigenspaces(w, tol=1e-07)` — 
- `lattice_classified(shape, L, k)` — 每個特徵空間：(特徵值, 指標 list, {不可約表示: 維數})；最後一個特徵空間可能不完整，丟掉。
- `symmetric_member(V, action, shape)` — 特徵空間裡對鏡射 (a, b) → (b, a) 對稱的那個向量（看起來比較整齊）；沒有就回傳第一個。
- `d4_classify(F)` — F：方形網格（中心對稱）上的函數。D₄ 的元素：旋轉 90°（np.rot90）、鏡射（左右）。
- `chain_modes(N)` — 
- `ring_modes(N)` — 
- `nodal_domains(F)` — 
- `r2(n)` — 
- `check()` — 

## `combkit.chroma`

chroma.py —— 色差（chromatic aberration）的合成（numpy＋scipy，不 import manim）。

常數：`BLENDS`

- `channel_shift(mask, amount, angle=0.0)` — 
- **class `Canvas`** — 一層一層疊：add() 之後遮罩就可以丟掉，所以層數不受記憶體限制。
  - `.add(mask, color, amount=0.0, angle=0.0, opacity=1.0, blend='normal')` — 
- `composite(bg, layers, shape)` — layers 的每一項是 (mask, color, amount, angle) 或再加 (opacity, blend)。
- `radial(img, amount)` — 
- `to_uint8(img)` — 
- `check()` — 

## `combkit.class_forms`

class_forms.py —— 類數與二次型（classart）的數學：正定二元二次型的約化、類數、類群（Gauss 合成）、種、

常數：`DATA`、`CLASS_N`、`CM_N`、`SMALL_H`、`WATKINS`、`GROUPS`、`TOPO`、`PERIOD_N`、`R3_N`、`ORBIT_D`、`DUKE_D`、`PRIME_D`、`PRIME_N`、`CL_P`

- `class_numbers(N=CLASS_N)` — h[D]（int32，長度 N + 1）。對每個 a ≤ √(N/3) 一次處理全部 b ∈ [−a, a] 與 c ∈ [a, (N + b²)/(4a)]。
- `squarefree(N=CLASS_N)` — 
- `fundamental(N=CLASS_N)` — 
- `omega(N=CLASS_N)` — 
- `primes(N)` — 
- `disc(f)` — 
- `reduce_form(f)` — 正定型 → 約化型（Gauss 的約化：b 移到 (−a, a]，a > c 時交換）。
- `compose(f1, f2)` — Cohen《A Course in Computational Algebraic Number Theory》演算法 5.4.7（同判別式的原始型）。
- `inverse(f)` — 
- `reduced_forms(D)` — 
- `class_group(D)` — 
- `invariants(D)` — 不變因子 n1 | n2 | …（只列 > 1 的）。
- `element_order(T, i)` — 
- `cayley_layout(D)` — 把類群寫成 ℤ/n1 × ℤ/n2 × …：找到一組生成元 g_j（階 n_j），每個元素的座標 (k1, k2, …)。
- `small_class_lists(H=SMALL_H, N=CLASS_N)` — 
- `idoneal(N=CLASS_N)` — n 使 −4n 的（原始型）類群每個元素的平方都是單位元：判準 = 所有約化型都是 ambiguous（b = 0、b = a 或 a = c）。
- `topograph(f, depth=6)` — Farey 樹：區域 = 原始向量 ±(p, q)，頂點 = 超基 {u, v, u + v}。從 (1, 0)、(0, 1)、(1, 1) 開始。
- `river_edges(f, depth=6)` — 不定型：跨過的兩個向量值異號的樹邊（河）。
- `cf_period(d)` — 
- `periods(N=PERIOD_N)` — 
- `r3(N=R3_N)` — 
- `hurwitz12(N=4 * R3_N)` — 12·H(n)，n ≤ N：H(n) = Σ_{f² | n, −n/f² ≡ 0,1 mod 4} h(−n/f²)/u，u = 3（D = 3）、2（D = 4）、否則 1。
- `heegner_orbit(D, rmax=0.985)` — −D 的全部（原始）型對應的 τ 落在 |w| < rmax（w = (τ − i)/(τ + i)）裡的，與它的類（約化型的編號）。
- `duke_points(D)` — 
- `duke_cells(D, k=4)` — 把 F（在 (x, u) 平面）依 x 分成 k 條等面積的帶，數每條裡的點：均勻時每條約 h/k。
- `kronecker(D, p)` — (−D/p)，p 是奇質數。
- `prime_classes(D, N=PRIME_N)` — {p: 類的編號}；類與反類算同一個（取兩者中編號小的）。p | D 的質數略過。
- `splits_x3_x_1(p)` — x³ − x − 1 在 F_p 有根（−23 的 Hilbert 類域）。
- `cohen_lenstra(p, K=200)` — 
- `divisibility_curve(p, N=CLASS_N, pts=60)` — X ↦ 基本判別式 D ≤ X 中 p | h(−D) 的比例（X 取對數等距）。
- `euler_rows(P, n_max)` — 每個質數 p：n²+n+p 在 n = 0…n_max−1 是不是質數；回傳 (P, 布林矩陣)。
- `lucky_run(p)` — 
- `sage_input(path)` — 
- `check(full=False)` — 

## `combkit.clifford_torus`

clifford_torus.py —— Clifford 環面（math_proj/clifford_torus 專案，1.225.0）：S³ ⊂ ℝ⁴ 的平環面、四維旋轉、

常數：`S2`、`PSI_STAR`、`TABLE`

- `X4(t1, t2, eta=np.pi / 4)` — 
- `R4(alpha, beta=None)` — (x, w) 平面轉 alpha，(y, z) 平面轉 beta（預設 = alpha）。作用在列向量：X @ R4(...).T。
- `stereo(X)` — 
- `fiber(c, t, eta=np.pi / 4)` — Hopf 纖維 θ1 = t + c、θ2 = t（S³ 的大圓）。
- `curvatures(P)` — P：(N, N, 3) 在 [0, 2π)² 等距格點上的週期曲面。回傳 (H, K, dA)（H = (k1 + k2)/2，dA 已含 (2π/N)²）。
- `willmore(P)` — 
- `grid(N)` — 
- `projected(alpha=0.0, beta=None, N=256, eta=np.pi / 4)` — 
- `circle_fit(P)` — 空間點 → (平面殘差, 圓殘差, 半徑, 圓心)。
- `linking(A, B)` — 兩條封閉曲線（(n, 3)，首尾相接）的 Gauss 環繞積分。
- `check_torus(out=None)` — 
- `geo(t, p, q, th0=(0.0, 0.0), eta=np.pi / 4)` — 
- `kappa_tau(p, q)` — 
- `length(p, q)` — 
- `shift(p, q)` — 和 (p, q) 測地線平行、距離最遠（半個間距）的那條的起點。
- `frenet_s3(p, q, n=512, th0=(0.3, 1.1))` — 頻譜微分：速率 v、S³ 裡的曲率 κ、撓率 τ（κ = 0 時 τ 回傳 None）。
- `windings(P)` — 
- `rho(th2)` — 
- `to3(th1, th2)` — 
- `lox(psi, S, th0=(0.0, np.pi / 2), n=6000)` — S³ 測地線（平面上的直線，方向角 ψ）投影後走三維弧長 S 的那段 → (θ1, θ2)。
- `r3_geodesic(psi, S, th0=(0.0, np.pi / 2), n=6000, dense=False)` — 三維環面的測地線（三維弧長參數 s）。度量 e^{2f}(dx² + dy²)，f = ln ρ(y)：
- `tangential_accel(P_of_s, s, h=0.001, d=1e-06)` — 曲線 P(s)（三維弧長參數）在環面切平面上的加速度分量（測地曲率）。P_of_s(s) → (θ1, θ2)。
- `check_geodesics(out=None)` — 
- `check()` — 

## `combkit.cover_forms`

cover_forms.py —— 覆疊空間的花窗（coverart）的數學：8 字形（兩個圓的楔和，基本群 F₂ = ⟨a, b⟩）的有限覆疊、

常數：`DATA`、`PSL_PRIMES`、`PSL_HERO`、`STALLINGS`、`COSET_PAIR`、`FAREY_DEPTH`、`CONG_N`、`LATTICE_N`、`GENS`、`INVL`

- `inv(p)` — 
- `canon(a, b, base=0)` — 
- `covers(n)` — 
- `covers_unbased(n)` — 
- `hall(n)` — 
- `tree_points(depth=TREE_DEPTH, t=TREE_T)` — 回傳 dict：既約字 → 圓盤上的點 w(0)；字由左往右作用（w = g1 g2 …，點 = g1(g2(…(0)))）。
- `tree_layout(depth=TREE_DEPTH, step=TREE_STEP)` — Cayley 樹的組合式畫法（不是群作用的等距嵌入）：第 k 層在半徑 tanh(k·step)，
- `geodesic(z1, z2, m=24)` — Poincaré 圓盤內 z1 到 z2 的測地線（m 點）：把 z1 移到 0，直線段，再移回去。
- `psl_schreier(p)` — 
- `fold(words)` — 字母 a、b，大寫是反元素。花束：每個生成元一圈，從基點 0 出發回到 0。
- `index_of(words)` — 
- `farey_triangles(depth=FAREY_DEPTH)` — 上半平面的理想三角形（頂點是 ℚ ∪ {∞} 的分數 (p, q)，∞ = (1, 0)）：
- `to_disk(z)` — 
- `to_half(w)` — 
- `reduce_modular(z, maxit=200)` — 向量化：z 化到 F = {|Re z| ≤ ½, |z| ≥ 1}。回傳 (z', (a, b, c, d) 使 z' = (az + b)/(cz + d), 反演的次數)。
- `cusp_class(ab_cd, N)` — γ = (a b; c d) 把點送進 F；γ⁻¹(∞) = −d/c 的分數 (−d, c)，在 ±(ℤ/N)² 的原始向量中的類別編號。
- `cusp_classes(N)` — ±(ℤ/N)² 中原始向量的類別（Γ(N) 的尖點）。
- `sublattices(n)` — 
- `sigma(n)` — 
- `check()` — 

## `combkit.cs_core`

cs_core.py —— freed_cs 的數學模組（SU(2) Chern–Simons 的小計算；依據 Freed 1992 與 ref\ai\freed_reader.md 的 E01–E28）

常數：`PI`、`I2`、`SIGMA`、`E`、`EPS`、`SURFACES`、`CLOSED`、`PILLOW_CORNERS`

- `bracket(a, b)` — 
- `inner(a, b, k=1.0)` — (6.2)：⟨a⊗b⟩ = −k/(8π²) Tr(ab)（k > 0 時在 su(2) 上正定）。
- `su2(x)` — 3 維係數 → su(2) 矩陣 Σ x_a e_a。
- `coeffs(a)` — su(2) 矩陣 → 係數（Tr(e_a e_b) = −2δ_ab）。
- `exp_su2(x)` — exp(Σ x_a e_a) = cos|x| + sin|x| x̂·(iσ)。
- `random_su2(rng)` — 
- `conj_angle(h)` — SU(2) 元素的共軛類：h ~ diag(e^{iϑ}, e^{−iϑ})，ϑ = arccos(½ tr h) ∈ [0, π]。
- `Ad(g)` — Ad_g 在基底 e_a 下的 3×3 矩陣：X ↦ g X g⁻¹。
- `sphere_to_su2(q)` — S³ ⊂ ℝ⁴ → SU(2)：(x0, x1, x2, x3) ↦ x0 + i(x1σ1 + x2σ2 + x3σ3)（讀本 E03 的定向）。
- `su2_to_sphere(g)` — 
- `wedge12_top(a, b)` — 1-形式 a（a[i] 為 dx^i 的係數）∧ 2-形式 b（b[i][j] 為 dx^i∧dx^j 的反對稱係數）的 dx∧dy∧dz 係數；矩陣次序 a 在前。
- `wedge11(a, b)` — 兩個矩陣值 1-形式的楔積 a∧b（2-形式，反對稱係數）。
- `jac(Afun, x, h=1e-05)` — ∂_j A_i 在 x 的中心差分：回傳 D[i][j]。
- `d1(Afun, x, h=1e-05)` — 1-形式的外微分 (dA)_ij = ∂_i A_j − ∂_j A_i。
- `curvature(Afun, x, h=1e-05)` — F = dA + A∧A。
- `tr3(A)` — Tr(A∧A∧A) 的 dx∧dy∧dz 係數 = 3 Tr(A_1 [A_2, A_3])。
- `cs_density(Afun, x, h=1e-05)` — Tr(A∧dA + ⅔ A∧A∧A) 的 dx∧dy∧dz 係數；作用量密度 = −k/(8π²) × 這個值。
- `alpha_126(A, dA, k=1.0)` — 直接照 (1.26)：α = ⟨Θ∧Ω⟩ − ⅙⟨Θ∧[Θ∧Θ]⟩，[Θ∧Θ] = 2Θ∧Θ（矩陣群），Ω = dA + ½[A∧A]。回傳 dx∧dy∧dz 係數。
- `mc_form(gfun, x, h=1e-05)` — θ = g⁻¹dg 的係數 L_i = g⁻¹ ∂_i g。
- `gauge(Afun, gfun)` — A^g = g⁻¹ A g + g⁻¹ dg（回傳新的 Afun）。
- `hedgehog(f)` — g(x) = cos f(r) + i sin f(r) x̂·σ（f 為徑向函數）。
- `winding_density(gfun, x, h=1e-05)` — (1/24π²) Tr(θ∧θ∧θ) 的 dx∧dy∧dz 係數；積分 = 映射度（號誌依 ℝ³ 定向 dx∧dy∧dz）。
- `radial_integral(dens, R, direction=(0.36, 0.48, 0.8), n=160)` — 球對稱密度在半徑 R 的球上積分：∫ 4πr² ρ(r·d̂) dr（Gauss–Legendre）。
- `hedgehog_f(n, R=1.0, f0=None, f1=0.0)` — 徑向角函數：f 從 f0（中心，預設 nπ）線性變到 f1（r = R）。
- `hedgehog_degree(n, R=1.0, direction=(0.36, 0.48, 0.8))` — E06：f = nπ(1 − r/R) 的 (1/24π²)∫Tr θ³；理論值 −n（dx∧dy∧dz 定向）。
- `hedgehog_degree_analytic(f0, f1)` — 徑向公式：(1/24π²)∫Tr θ³ = (2/π)∫ sin²f df（f 由 f0 到 f1）= (1/π)[f − sin f cos f]_{f0}^{f1}。
- `filling_degree(f_center, f_boundary=PI / 2, R=0.5)` — E08：半徑 R 的球、邊界值 g|S² = cos f_b + i sin f_b x̂·σ；兩種填法的 (1/24π²)∫Tr θ³。
- `path_action(t, k=1.0, deg=1)` — E07：A_t = t g⁻¹dg 的作用量 S(A_t) = k(3t² − 2t³)·deg（F_t = (t² − t)θ∧θ；t = 0、1 兩端都平坦）。
- `path_action_slope(t, k=1.0, deg=1)` — dS/dt = 6k t(1−t)·deg = 2∫⟨F_t∧Ȧ_t⟩（(3.2)）。
- `path_action_numeric(t, k=1.0, n=1)` — 直接數值積分 −k/(8π²)∫Tr(A dA + ⅔A³)，A_t = t g⁻¹dg（刺蝟 n）。用 Tr(A dA + ⅔A³) = (−t² + ⅔t³) Tr θ³ 在射線上抽查。
- `helical_A(lam)` — E09：A = λ e_3 (cos 2πz dx + sin 2πz dy)（阿貝爾，A∧A = 0）。
- `helical_action(lam, k=1.0)` — S = −kλ²/(2π)（mod 1）。
- `constant_A(lam)` — E10：A = λ(e_1 dx + e_2 dy + e_3 dz)（dA = 0，F = A∧A）。
- `constant_action(lam, k=1.0)` — S = −kλ³/π²；唯一臨界點 λ = 0（也是唯一平坦者）。
- `torus_action_numeric(Afun, k=1.0, nz=64)` — T³ = (ℝ/ℤ)³ 上的作用量：密度只依賴 z 時對 z 取中點和（其他兩個方向長度 1）。
- `variation_numeric(Afun, dAfun, k=1.0, nz=64)` — (3.2) 右邊：2∫⟨F∧Ȧ⟩ = 2·(−k/8π²)∫Tr(F∧Ȧ)。
- `cylinder_action(u, v, k=1.0, n=2000)` — η_t = 2π e_3 (u(t) dx + v(t) dy) 在時間規範下：S = −∫dt∫⟨η∧η̇⟩ = −k∫(u v̇ − v u̇) dt（(3.21)）。
- `cylinder_gauge_shift(v0, v1, n_wind, k=1.0)` — 換截面 g = exp(2πn x e_3)：作用量的改變 = 邊界項 ∫_∂⟨Ad a∧φ_g⟩ = −kn(v1 − v0)（(2.11)，W 項為 0）。
- `holonomy(Afun, n=2000)` — 圓 S¹ = [0,1]/0~1 上 A = a(s) ds：水平截面 g' = −a g，h = g(1) = P exp(−∫a)（RK4，n 步）。
- `holonomy_variation(X, zeta0, dA, k=1.0, eps=1e-05, n=2000)` — E15（引理 4.18(iv)，(4.21)）：左邊 ⟨ζ0, h⁻¹δh⟩，右邊 −∫⟨ζ(s), Ȧ(s)⟩，ζ(s) = e^{−sX} ζ0 e^{sX}。
- `basepoint_derivative(h, bdot, eps=1e-06)` — E14（(4.19)）：h⁻¹ d/dt (g_t⁻¹ h g_t)|₀，g_t = exp(t ḃ)；回傳 (數值, (1 − Ad_{h⁻¹}) ḃ)。
- `rank_one_minus_Ad(h, tol=1e-09)` — rank(1 − Ad_{h⁻¹})：一般 h 為 2，h = ±1 為 0（像空間 = 共軛類的切空間）。
- `cutoff_integral(rho, n=4000)` — E16：∫₀¹ ρ'(ρ² − ρ) ds = −1/6（與 ρ 的形狀無關，只要 ρ(0) = 0、ρ(1) = 1）。
- `time_gauge(xi, T=3.0, n=3000)` — E17（引理 1.21）：∂_t g = −ξ_t g、g_0 = 1；回傳 (ts, gs)。g⁻¹ξg + g⁻¹∂_t g = 0（dt 分量被梳掉）。
- `dim_closed(chi, dimZ_eta, dimG=3)` — (3.9)：閉曲面 dim M_Y = −dim G·χ(Y) + 2 dim Z_η。
- `dim_based(chi, dimZ_eta, dimG=3)` — (4.43)：帶邊界、帶基點 dim M' = −dim G·χ(Y) + dim Z_η。
- `dim_boundary(chi, dimZ_h, dimZ_eta, dimG=3)` — (4.44)：dim M_{Y; h̄} = −dim G·χ(Y) − Σ dim Z_{h_i} + 2 dim Z_η。
- `dim_boundary_closed_form(chi, dimZ_h, dimZ_eta, dimG=3)` — (4.44) 第二式：−dim G·χ(Ȳ) + Σ (dim G − dim Z_{h_i}) + 2 dim Z_η，χ(Ȳ) = χ(Y) + 洞數。
- `pillow_point(u, v)` — (u, v) ∈ (ℝ/ℤ)² 在 W = ℤ/2（(u,v) ↦ (−u,−v)）下的代表：u ∈ [0, ½]；u = 0 或 ½ 的邊上再把 v 折到 [0, ½]。
- `torus_holonomies(u, v)` — η_{u,v} = 2π e_3 (u dx + v dy) 沿 x、y 兩個圈的和樂 = (exp(−2πu e_3), exp(−2πv e_3))。
- `torus_omega(k=1.0)` — E20（(3.18)）：ω(∂_u, ∂_v) = −2∫⟨2πe_3 dx ∧ 2πe_3 dy⟩ = −2k。
- `loop_phase(area, k=1.0)` — E21：(u,v) 平面上有號面積 𝒜 的閉迴路，CS 線叢的和樂 e^{2πi∫ω} = exp(−4πik𝒜)；回傳相位（弧度）。
- `loop_phase_numeric(radius=0.2, k=1.0, n=4000)` — 沿圓迴路積分聯絡 θ = 2πik(u dv − v du)，和樂 = exp(−∮θ)；回傳相位。
- `moment_map_identity(seed=7, n=64, k=1.0)` — ω(d_η ξ, η̇) 與 dμ_ξ(η̇) = 2∫⟨(d_η η̇)_{xy}, ξ⟩（(3.18)(3.19)）；su(2) 用 3 維係數，[x, y] = −2 x×y。
- `pants_range(t1, t2)` — E24（背景補充）：h1、h2 共軛角固定，ϑ(h1 h2) 的範圍 [|ϑ1 − ϑ2|, min(ϑ1 + ϑ2, 2π − ϑ1 − ϑ2)]。
- `pants_sample(t1, t2, n=20000, seed=3)` — 
- `fricke(A, B)` — E25（背景補充）：tr[A,B] 與 x² + y² + z² − xyz − 2（x = tr A、y = tr B、z = tr AB）。
- `fricke_level(theta)` — 1 洞環面、邊界和樂角 ϑ：x² + y² + z² − xyz − 2 = 2cos ϑ；ϑ → 0 時是 Cayley 三次曲面（4 個奇點 = 枕頭 4 角）。
- `loop_curvature(k=1.0)` — E27（附錄 A (A.15)）：γ(s) = exp(2πs e_3)、ξ1 = e_1、ξ2 = e_2：τ = −∫⟨[ξ1, ξ2]∧φ⟩ = k/π。
- `lens_cs_set(p)` — （背景補充，號誌依定向約定）L(p,1) 的可約平坦聯絡 ρ_n（n = 0..⌊p/2⌋）的 CS 值集合 {n²/p mod 1} = {−n²/p mod 1}。
- `screen_numbers()` — 
- `check()` — 
- `screen_numbers_dims_closed()` — 

## `combkit.cycle_forms`

cycle_forms.py —— 極限環套娃的平面藝術（cycleart）用的曲線、格點與數字（numpy＋numba；計算都交給 ds_lcbif、ds_hilbert：Lynch 第 10、11 章）。

常數：`SAGE_JSON`、`CACHE`、`TAU`、`NEST_R`、`NEST_SCALES`、`FOLD_L`、`EYES_IN`、`EYES_OUT`、`DISP_A`、`DISP_C`、`DISP_EPS`、`REL_MU`、`WAVE_MU`、`EX2_T`、`EX2_H`

- `nest_coeffs(radii=NEST_R)` — 
- `nest_eps(radii=NEST_R, scale=0.2)` — 
- `nest(scale, radii=NEST_R)` — 
- `polar_r(pts, th)` — 
- `star_ok(pts)` — 閉曲線繞原點的角度單調（星形），polar_r 才有意義。
- `ring_index(x, y, curves)` — 
- `hilbert_cells(mmax=9, nmax=9)` — 
- `formula_ok(mmax=9, nmax=9)` — 
- `relax()` — 
- `waves(mus=WAVE_MU, n=2400)` — 
- `sphere_flow(S, P, t=60.0, h=0.02)` — 
- `ex2_fate(Q)` — 流完之後的點 Q (m,3) -> (類別, 角度)：類別 0 是原點的穩定焦點（角度繞原點），1 是穩定環 A（角度繞 A 裡面的 (0, 1)）。
- `ex2_disk(n=1800)` — 圓盤 [-1, 1]² 的 n×n 格（第 0 列是 v = 1）：K 類別（圓外 −1）、A 角度。快取。
- `ex2_curves()` — 例 11.2：環 A、O（平面座標）、分界線與螺線（圓盤座標）、無窮遠的鞍點角 θ。
- `ex2_extra(n=10, t=40.0)` — 圓盤上幾條補充的軌跡（從單位圓旁邊均勻取 n 點，往前流）：球面座標 (N,3) 的 list。
- `quad3()` — 
- `quad3_cycles()` — 
- `quad3_d(cs)` — 
- `homoclinic()` — 
- `fold_point(L=FOLD_L)` — 
- `fold_rings(L0s, L=FOLD_L)` — 
- `eyes()` — dict(lam, kind (1 穩定), pts (m,720,2))：EYES_IN 的內環（左右眼）與外環、EYES_OUT 的外環對。快取。
- `eyes_melnikov()` — Hopf（焦點 (±1, 0) 的跡 ε(λ + 1) = 0）與同宿（λ = −R(0)，R = ∮x²y dx / ∮y dx 沿 8 字的一半）的 λ；R_MIN 是外環的鞍結點。
- `divergence(a=H.THM4_A)` — 
- `disp_sys(a3, eps=DISP_EPS)` — 
- `disp_map(W=240, Hn=180)` — 
- `disp_cycles(a3)` — 
- `disp_thresh()` — 
- `numbers()` — 
- `check()` — 

## `combkit.dde_core`

dde_core.py —— milling_dde 第 D 章（時滯微分方程）的數學模組（純 Python＋numpy／scipy；檔尾 check() 是自我測試）

常數：`LEFT_HISTORY`

- `legacy_interpolation(on=True)` — 切回 2026-11-15 以前的插值（[-h, 0] 用 x0 與右導數）。只給 milling_dde 第 D 章的場景與導讀用：
- `dde_rk4(f, tau, T, phi, x0=None, M=200, left_history=None)` — 解 x'(t) = f(t, x(t), x(t - tau))，t ∈ [0, T]，步長 h = tau / M。
- `dde_rk4_varlag(f, lag, T, phi, h=0.01, t_hist=5.0)` — 解 x'(t) = f(t, x(t), x(t - lag(t, x(t))))，純量。
- `malthus_steps_exact(t, r, tau)` — N'(t) = r N(t - tau)，歷史 N ≡ 1 的精確解（講義式 (5)）。
- `malthus_roots(r, tau, branches=range(-6, 6))` — λ - r e^{-λτ} = 0 ⇔ (λτ) e^{λτ} = rτ ⇒ λ = W_k(rτ) / τ。
- `rightmost_root_retarded(b, c, tau)` — λ + b + c e^{-λτ} = 0（a = 0）的最右根：μ = λ + b 滿足 μτe^{μτ} = -cτe^{bτ}。
- `freedman_kuang_tau0(a, b, c)` — x' + a x'(t-τ) + b x + c x(t-τ) = 0，|a| < 1、c² > b²、b + c > 0 時的臨界時滯。
- `neutral_char(lam, a, b, c, tau)` — 
- `neutral_solve(a, b, c, tau, T, phi, dphi, M=400)` — x'(t) + a x'(t-τ) + b x(t) + c x(t-τ) = 0，歷史 φ 在 [-τ, 0]。
- `last_period(t, x, level)` — 用最後幾次往上穿越 level 的時間估計週期。
- `hutchinson(tau, T, phi=lambda s: 0.5, r=1.0, K=1.0, M=100)` — N' = r N (1 - N(t - tau)/K)，歷史 phi；回傳 (t, N)（N 是一維陣列）。與 dde_gifs.py 的 hutchinson 相同。
- `hutchinson_cycle(rtau, T=400.0, tail=300.0, M=200)` — r = K = 1、歷史 0.5：長時間後的振幅（max − min）與週期／τ。
- `malthus_model2_rate(b, p, mu, tau)` — 模型 2：N' = b p N(t - tau) - mu N 的成長率 λ = W0(b p τ e^{μτ})/τ − μ（實數主根）。
- `sirs_char_rightmost(R0, gam, tau)` — 暫時免疫 SIRS（Brauer–Castillo-Chavez）在地方病平衡的特徵方程
- `sirs_tau_c(R0=5.0, gam=1.0, lo=3.0, hi=6.0)` — 最右根實部由負轉正的免疫期 τ_c（GIF 10：R0 = 5 時 ≈ 4.62）。
- `si_tau_star(Lam=0.1, d=0.1, beta=0.5)` — 帶生命動態的時滯 SI：R0 = Λβ/d²；乘上存活因子 e^{−dτ} 後 τ > ln R0 / d 疾病消失（GIF 18：≈ 16.1）。
- `screen_numbers()` — 場景字幕與導讀要用的數字（全部由本模組算出；check() 逐一核對）。
- `check()` — 

## `combkit.delay_forms`

delay_forms.py —— delayart（記憶的方程；etudiant／dde_delay 的 16 張 4K 桌布）的數學。

常數：`HERE`、`DATA`、`SAGE_JSON`、`TOPIC`、`PI`、`NONUNIQ`、`WINDOW`、`KINDS`、`SEI`、`HUTCH_RT`、`SIR`、`SIR_MODELS`、`SIRS`、`SURV`、`EPSD`、`NEUTRAL`

- `cached(name, build)` — data/<name>.npz 存在就讀，否則 build() → dict of arrays，存檔後回傳。
- `steps_ivp(f, lag, T, phi, x0=None, chunk=None, rtol=1e-11, atol=1e-13)` — x'(t) = f(t, x, x(t − lag(t, x)))，t ∈ [0, T]；lag 是數或函數（≥ chunk）。回傳 ev(t) → (len(t), dim)。
- `nonunique_exact(t, s)` — 
- `nonunique_family(M=100)` — 每個 s：從歷史 x_s|[−1, 0] 用 DC.dde_rk4 積分到 T。回傳 (t, X)，X 形狀 (len(S), len(t))。
- `window_phi(s)` — 
- `window_solution()` — 
- `step_piece(t, n, r, tau=1.0)` — P_n(t) = Σ_{k=0}^{n} r^k (t − (k−1)τ)^k / k!（不截斷，給「延伸」用）。
- `steps_fraction(t, r)` — N' = rN(t − 1)、N ≡ 1 的精確解，用分數算（t、r 是 Fraction 或整數）。
- `step_derivative(t, j, r, tau=1.0)` — N^{(j)}(t)（右極限）：Σ_{k ≥ j, t > (k−1)τ} r^k (t − (k−1)τ)^{k−j} / (k−j)!；j = 0 再加 1。
- `neutral_solution(a, T=6.0, M=400)` — x' + a x'(t − 1) + x(t − 1) = 0（b = 0、c = 1、τ = 1），歷史 x ≡ 1。
- `neutral_jumps(a, K=6, M=400)` — x' 在 t = 0, 1, …, K−1 的跳躍（右極限 − 左極限；左極限用前兩格線性外插）。
- `lag_t(t, x)` — 
- `lag_x(t, x)` — 
- `chain_solve(n, mean, T, ts, rtol=1e-10)` — x' = −∫ k_n(s) x(t − s) ds（Erlang(n) 平均 mean）、歷史 1：線性鏈 y₁' = a(x − y₁)、y_j' = a(y_{j−1} − y_j)、x' = −y_n。
- `four_kinds()` — 回傳 {鍵: (t, x, 實際用的時滯 d 或 None)}，鍵 = "const"、"time"、"state"、"dist"。
- `erlang_pdf(s, n, tau=1.0)` — 
- `erlang_cdf(s, n, tau=1.0)` — 
- `distributed_quadrature(n, mean, T, h=0.002)` — x'(t) = −[∫₀ᵗ k(s)x(t − s)ds + (1 − F(t))]（歷史 1 那一段積出來是 1 − F），梯形法＋顯式 Euler 的預測校正。
- `delayed_si()` — S' = −βSI、I' = βS(t − τ)I(t − τ) − γI；t < 0 沒有感染者，I(0) = ε。回傳 (t ≥ 0, S, I)。
- `sei_chain(n, npts=1801)` — E 拆成 n 段（每段速率 n/τ）：潛伏期 Erlang(n)、平均 τ。回傳 (t, I)。
- `branch_index(x, y)` — w = x + iy（可為陣列）是 W_k(w e^w) 的第幾個分支 k。y > 0：分界曲線 B_k = {x = −y cot y, y ∈ (2kπ, (2k+1)π)}；
- `cut_curve(k, n=2000, ymax=None)` — 分界 B_k（y > 0 的那一支）：y ∈ (2kπ, (2k+1)π)，x = −y cot y。
- `root_loci(ks, taus)` — λ_k(τ) = W_k(−τ)/τ（r = −1）。回傳 (len(ks), len(taus)) 的複數陣列。
- `crossing(k)` — 第 k 對根（W_k，k ≥ 0）在 τ_k = π/2 + 2kπ 穿過虛軸於 λ = i，Re 的穿越速度 1/(τ_k² + 1)。
- `hutch_cycles()` — 
- `sir_placements(M=None)` — {式號: (t, S, I, 總人口)}；R 由 γI 的梯形積分算；(14) 的總人口再加上看不見的 E = ∫_{t−τ}^t βSI。
- `sirs_run(tau, T=None, h=0.05)` — 
- `sirs_field()` — 
- `sirs_re()` — 
- `sirs_tau_c()` — 
- `survival_R0(tau, factor=True)` — 
- `survival_equilibrium(tau)` — 地方病平衡：e^{−dτ}βS* = d、Λ = βS*I* + dS*。R0(τ) ≤ 1 時回傳無病平衡 (Λ/d, 0)。
- `survival_run(tau, T=None, h=0.1)` — 
- `survival_runs()` — 
- `survival_tau_star()` — 
- `eps_hist(u, tau, delta)` — 研究生 GIF 17 的歷史：三個正弦的和，sup|φ − 1| = δ·amp。
- `eps_delta()` — 
- `window_sup(t, x, tau, K=1.0)` — 狀態的範數 ‖x_t − K‖ = max_{θ∈[−τ,0]} |x(t + θ) − K|（格點上的滑動最大值）。回傳 (t ≥ 0 的格點, 範數)；x 從 t = −τ 開始。
- `newton_neutral(z, a, b, c, tau, it=100)` — 
- `neutral_guess(a, tau, k)` — e^{−λτ} = −1/a 的第 k 個解（Im ≥ 0）：a > 0 時 λ = (ln a + i(2k+1)π)/τ，a < 0 時 (ln|a| + 2kπi)/τ。
- `neutral_roots(a, b, c, tau, K)` — 從 k = 0 … K 的漸近位置出發的 Newton 根（Im > 0），去掉重複後依虛部排序。
- `fk_tau0(a, b, c)` — 向量化的 DC.freedman_kuang_tau0：回傳 (τ₀, ω)；|a| ≥ 1、c² ≤ b² 或 b + c ≤ 0 時 nan。
- `check_sage(path=SAGE_JSON)` — 讀 sage_check\delay_forms_sage.json（WSL 的 SageMath 10.9 算的）逐項比對；回傳 {項目: 最大差}。
- `check()` — 
- `sei_peaks()` — 時滯 SI 與各 n 的 I 高峰（值、時間）。

## `combkit.deriv_forms`

deriv_forms.py —— apostolart 第四批（Apostol《Mathematical Analysis》2e 第 5 章「導數」）10 張平面作品（31–40）的數學。

常數：`SAGE_JSON`、`C31`、`H31`、`ZOOM_W`、`DH33_X`、`LEVEL33`、`K33`、`THIRD`、`TAKAGI_N`、`TAKAGI_LAYERS`、`ROOTS35`、`THETA_FUNS`、`THETA_H`、`T_CUSP`、`EX513`、`LOG_N`、`LOG_X`、`SQ_Z0`、`QUOT_CENTER`、`QUOT_RADIUS`、`EX_PARTIALS`、`GRID40`

- `cube(x)` — 
- `sec31(h)` — x³ 在 c = 1 的差商（Fraction 直接相減相除）。
- `fstar31(x)` — 定理 5.2 的 f*：x ≠ 1 時等於差商，x = 1 時補 f′(1) = 3；f*(x) = x² + x + 1。
- `gap_sq(w)` — x² 在 [−w, w] 上離切線 y = 0 最遠 w²；除以窗的半寬 w。
- `gap_cbrt(w)` — y = x^{1/3} 在窗 [−w, w]² 裡的部分是 x = y³（|y| ≤ w）：離鉛直切線 x = 0 最遠 w³；除以 w。
- `xsin(x)` — 
- `xsin_peaks(w)` — (0, w) 裡差商 sin(1/h) = +1 的最大 h 與 = −1 的最大 h：h = 1/(π/2 + 2kπ)、1/(3π/2 + 2kπ)。
- `h33(x)` — 
- `dh33(x)` — h′(x) = 2x sin(1/x) − cos(1/x)（x ≠ 0），h′(0) = 0。
- `level_solutions(c=LEVEL33, k0=K33[0], k1=K33[1])` — h′(x) = c 在 [1/(k1 π), 1/(k0 π)] 的解（由大到小）：t = 1/x 在每段 [kπ, (k+1)π] 用細格點找變號再 brentq。
- `tri(x)` — 到最近整數的距離 s(x)。
- `takagi(x, m=40)` — T_m(x) = Σ_{n<m} s(2ⁿ x)/2ⁿ（m = 40：與 T 相差 ≤ 2⁻⁴¹）。
- `takagi_q(q, m)` — 有理數 q 的 T_m(q)，Fraction 精確。
- `takagi_dyadic(n)` — T(2⁻ⁿ) = n/2ⁿ（k ≥ n 的項都是 0），所以 [T(2⁻ⁿ) − T(0)]/2⁻ⁿ = n。
- `poly35()` — p(x) = Π(x − r) 的係數（高次在前，Fraction）。
- `dpoly(c)` — 
- `droots35(k)` — p⁽ᵏ⁾ 的實根（numpy.roots，由小到大）。
- `theta(name, h)` — a = 0、b = h：f′(c) = [f(h) − f(0)]/h 的 c 除以 h。
- `f512(t)` — 
- `g512(t)` — 
- `df512(t)` — 
- `dg512(t)` — 
- `cusp37()` — 
- `log_taylor(x, n)` — 次數 n 的 Taylor 多項式 Σ_{k=1}^n (−1)^{k+1} x^k/k（定理 5.19 的 n 換成 n + 1）。
- `log_err(x, n)` — 
- `log_bound(x, n)` — 0 < x ≤ 1：|R| = |f⁽ⁿ⁺¹⁾(x₁)| xⁿ⁺¹/(n + 1)! = xⁿ⁺¹/[(n + 1)(1 + x₁)ⁿ⁺¹] ≤ xⁿ⁺¹/(n + 1)。
- `circle_p(t)` — 
- `circle_v(t)` — 
- `cycloid(t)` — 
- `cycloid_v(t)` — 
- `mean_velocity(pos, a=0.0, b=2 * math.pi)` — 
- `sq_partials(x, y)` — f = z²：u = x² − y²、v = 2xy。回傳 (D1u, D2u, D1v, D2v)。
- `ex_u(x, y)` — 
- `ex_v(x, y)` — 
- `ex_quot(theta)` — 書上例子在 0 沿方向 θ 的差商 f(z)/z（與 r 無關）：(cos³θ − sin³θ + i(cos³θ + sin³θ)) e^{−iθ}。
- `quot_abs_range()` — |Q(θ)|² = 2(cos⁶θ + sin⁶θ) = 2 − (3/2) sin²2θ：最小 1/√2（θ = π/4），最大 √2（θ = 0, π/2）。
- `sage_values()` — 和 sage_check/deriv_forms_sage.py 同樣的數字，由本模組算。
- `check_sage()` — 
- `check()` — 

## `combkit.derivatives`

derivatives.py（由 apostol_ma 的 codes\utils\ma_deriv.py 同步）—— Apostol《Mathematical Analysis》第 5 章 Derivatives 的數學（場景記作 DV：from combkit import derivatives as DV）

常數：`SAGE_DIR`、`R501`、`R502`、`R503`、`FIG52`、`R504`、`MVT_C`、`R505`、`R506`、`DIFF_ROWS`、`DIFF_COLS`、`DIFF_BOARD`、`DIFF_STAGES`、`E`、`TAYLOR_E`、`TAYLOR_X1`、`SIN_DEGS`、`R507`、`R508`

- `sec_slope(f, c, x)` — 
- `wiggle(x)` — w(x) = x + 2x² sin(1/x)、w(0) = 0：w'(0) = 1，但 0 的任何鄰域裡 w' 都取到 −1（非書上）。
- `wiggle_d(x)` — 
- `theta_exp(h)` — 
- `ex512_f(x)` — 
- `ex512_g(x)` — 
- `h2(x)` — 
- `h2_d(x)` — 
- `sin_taylor(x, deg)` — 
- `flat(x)` — 
- `f514(x, y)` — 
- `u_ex(x, y)` — 
- `v_ex(x, y)` — 
- `ex_quot(z)` — 書上例子 f = u + iv 在 0 的差商 f(z)/z。
- `card_values(code)` — 
- `check()` — 

## `combkit.design_forms`

design_forms.py —— 有限幾何與組合設計（designart）的數學：有限體 GF(p^k)、Singer 差集與循環射影平面 PG(2, q)、

常數：`DATA`、`PLANES`、`GRAECO`、`STS`、`HADAMARD`、`PALEY`、`WALSH_N`、`GOLAY_G`

- **class `GF`** — 
  - `.add(a, b)` — 
  - `.mul(a, b)` — 
  - `.chi(a)` — 二次特徵：0 → 0，非零平方 → 1，非平方 → −1。
- `field(q)` — 
- `singer(q)` — 
- `plane_blocks(q)` — 
- `is_difference_set(D, v, lam=1)` — 
- `mols(q)` — 
- `mols_product(A, B)` — 
- `graeco(n)` — 
- `is_latin(L)` — 
- `orthogonal(A, B)` — 
- `pg32_lines()` — 
- `sts(v)` — 
- `is_sts(B, v)` — 
- `kirkman()` — 
- `hadamard(kind, n)` — 
- `is_hadamard(H)` — 
- `walsh(n=WALSH_N)` — 
- `golay_octads()` — 
- `doily()` — 
- `gq_ok()` — 
- `paley_graph(q)` — 
- `write_sage_input(path)` — 
- `check()` — 
- `is_sts_like(B, v, k)` — 射影平面：v 條線、每條 k 點、任兩點恰在一條線上。

## `combkit.dg_core`

dg_core.py —— Tu《Differential Geometry》第 1–2 章（§1–§12）共用的數學（純 numpy／sympy，不 import manim）

常數：`TAU`、`E11`、`E12`、`E21`、`J2`、`HH`、`_OCTA`、`PI_HALF`、`S2STD`、`CHAR_NUMBERS`

- `near(a, b, tol=6e-05)` — 
- `gauss(f, a, b, n=240)` — 
- `gauss2(f, ur, vr, n=120)` — 
- `ev(expr, coords, at)` — 
- `inner(A, a, b)` — 
- `angle(A, a, b)` — 
- `pr(N, X)` — 
- `gram_schmidt(vs)` — 
- `bump(s, a=1.0, b=1.4)` — 
- `diquet(C, rho)` — 
- **class `Curve`** — 
  - `.speed(s)` — 
  - `.kappa(s)` — 
  - `.tau(s)` — 
  - `.frame(s)` — 
  - `.arclen(a, b, w=None)` — 
  - `.turning(a, b)` — 
  - `.angle(ts)` — 
- **class `Surface`** — 
  - `.flipped()` — 
  - `.N(a, b)` — 
  - `.first(a, b)` — 
  - `.second(a, b)` — 
  - `.I(a, b)` — 
  - `.II(a, b)` — 
  - `.L(a, b)` — 
  - `.K(a, b)` — 
  - `.H(a, b)` — 
  - `.principal(a, b)` — 
  - `.principal_dirs(a, b)` — 
  - `.dA(a, b)` — 
  - `.kappa_dir(a, b, p, q)` — 
  - `.area(ur, vr, n=120)` — 
  - `.total_K(ur, vr, n=120)` — 
  - `.metric_sym()` — 
  - `.section(a, b, p, q, ds=0.02, n=60)` — 
- `torus(R=2, r=1)` — 
- `sphere(a=1)` — 
- `cylinder(a=2)` — 
- `plane()` — 
- `graph(h)` — 
- `saddle()` — 
- `monkey()` — 
- `hyperboloid()` — 
- `ellipsoid(c=2)` — 
- `paraboloid_polar()` — 
- `revolution(f, g)` — 
- `pseudosphere()` — 
- `catenoid()` — 
- `helicoid()` — 
- `X_alpha(a, b, alpha)` — X_α(u, θ) = cos α·懸鏈面 + sin α·(sinh u sin θ, −sinh u cos θ, θ)；第二項是書上螺旋面繞 z 轉 −90°（E26）。
- `alpha_surface(alpha)` — 
- `christoffel(g, coords)` — 
- `bracket(X, Y, coords)` — 
- `deriv(X, f, coords)` — 
- `dot(g, X, Y)` — 
- **class `Conn`** — 
  - `.levi_civita(cls, g, coords)` — 
  - `.flat(cls, coords)` — 
  - `.nabla(X, Y)` — 
  - `.torsion(X, Y)` — 
  - `.curvature(X, Y, Z)` — 
  - `.omega_coord()` — 
- `K_intrinsic(g, coords)` — 
- `sectional(g, coords, X, Y, at)` — 
- `gauss_sectional(L, X, Y)` — 
- `graph_shape(h, coords, at)` — 
- `d1(a, coords)` — 
- `wedge(a, b)` — 
- `on(a, X)` — 
- `omega12(th1, th2, coords)` — 解 dθ¹ = −ω∧θ²、dθ² = ω∧θ¹（(11.9) 取 ω²₁ = −ω¹₂），傳回 ω¹₂ = (p, q)。
- `K_coframe(th1, th2, coords)` — 
- `curvature_forms(om, coords)` — 
- `frame_forms(S)` — §12.1：S.sym 做 Gram–Schmidt 得 e1、e2，e3 = e1×e2。ω^i_j(∂k) = ⟨∂k e_j, e_i⟩。
- `check()` — 
- `christoffel_fn(g, coords)` — sympy 度量 → 數值 Gam(p)，傳回 (n,n,n) 陣列 G[k,i,j] = Γ^k_ij（用上面的 christoffel）。
- `christoffel_num(gfun, p, h=1e-05)` — 度量函式 gfun(p) → p 點的 Γ[k,i,j]（中心差分）：Γ^k_ij = ½ g^{km}(∂_i g_mj + ∂_j g_mi − ∂_m g_ij)。
- `GAM_HP(p)` — 半平面 (dx²+dy²)/y² 的 Γ（Ex 13.7）：Γ²₁₁ = 1/y，Γ¹₁₂ = Γ¹₂₁ = −1/y，Γ²₂₂ = −1/y。
- `GAM_SPHERE(p)` — 單位球 (φ, θ)：Γ^φ_θθ = −sin φ cos φ，Γ^θ_φθ = Γ^θ_θφ = cot φ（半徑 a 也一樣）。
- `GAM_POLAR(p)` — 平面極座標 (r, θ)：Γ^r_θθ = −r，Γ^θ_rθ = Γ^θ_θr = 1/r（F1）。
- `g_hp(p)` — 
- `g_sphere(p, a=1.0)` — 
- `g_polar(p)` — 
- `g_disk(p)` — 
- `fd1(c, t, h=1e-05)` — 
- `fd2(c, t, h=0.0001)` — 
- `cov_along(Gam, c, V, t, h=1e-05)` — 沿 c 的協變導數 DV/dt = v̇ᵏ + Γᵏ_ij ċⁱ vʲ（(13.1) 寫成座標框架）；c(t)、V(t) 傳回座標分量。
- `cov_accel(Gam, c, t, h=0.0001)` — D c'/dt = c̈ + Γ ċ ċ：測地方程 (14.3) 的殘差（0 ⇔ 測地線）。
- `rk4(f, y0, t0, t1, n=400)` — 
- `geodesic(Gam, p, v, t1, n=400, t0=0.0)` — 測地方程 (14.3) ÿᵏ + Γᵏ_ij ẏⁱ ẏʲ = 0，初值 (p, v)；傳回 ts、位置 P (n+1, dim)、速度 V (n+1, dim)。
- `parallel_coord(Gam, c, v0, t0, t1, n=400, h=1e-05)` — 沿 c 平行移動（座標形式）：v̇ᵏ = −Γᵏ_ij ċⁱ vʲ；傳回 ts、V (n+1, dim)。
- `parallel_frame(W, v0, t0, t1, n=400)` — (14.11) 框架形式：v̇ⁱ + Σ_j ω^i_j(c'(t)) vʲ = 0；W(t) 傳回矩陣 [ω^i_j(c'(t))]（列 i、行 j）。
- `parallel_angle2(w12, t0, t1, alpha0=0.0, n=400)` — 2 維么正框架：V = cos α e₁ + sin α e₂ 平行 ⇔ α' = ω¹₂(c'(t))；w12(t) 傳回 ω¹₂(c'(t))；傳回 ts、α (n+1,)。
- `parallel_R3(c, Nfun, V0, t0, t1, n=400, h=1e-05)` — ℝ³ 中曲面上的平行移動：DV/dt = pr(V') = 0 ⇔ V' = −⟨V, (N∘c)'⟩N。c(t) ∈ ℝ³，Nfun(p) 單位法向。
- `sph(phi, theta, a=1.0)` — 
- `e_phi(phi, theta)` — 
- `e_theta(phi, theta)` — 
- `latitude(phi0, n=121, a=1.0)` — 
- `exp_sphere(p, v)` — 單位球 Exp_p(v) = cos|v| p + sin|v| v/|v|（v ⊥ p；v 可以是 (...,3) 陣列）。
- `exp_N(w)` — 北極 N = (0,0,1) 的 Exp：w = (w₁, w₂) ∈ T_N S² ≅ ℝ²（吃 (...,2)）。
- `exp_N_jac(w, h=1e-06)` — (Exp_N)_* 在 w 的 3×2 Jacobian（中心差分；行 0 = ∂/∂w₁）。
- `normal_metric_N(X)` — 北極法座標 X = (X₁, X₂) 的度量 g = JᵀJ（F16：g₁₁ 徑向 1，切向 (sin r / r)²）。
- `great_arc(a, b, n=61)` — 兩單位向量 a、b 間的劣弧點列 (n,3)。
- `hat(w)` — 
- `vee(W)` — 
- `expm(A)` — 矩陣指數（scipy 有就用；沒有就縮放平方＋級數）。
- `rot_axis(n, ang)` — 
- `comm(A, B)` — 
- `Ad(g, X)` — 
- `so3_inner(X, Y)` — 𝔰𝔬(3) 的雙不變內積 ⟨X, Y⟩ = −½ tr(XY)（＝軸向量內積，F21）。
- `affine(b, a)` — ax+b 群的元素 [[a, b], [0, 1]]（a > 0）；畫成半平面的點 (x, y) = (b, a)。
- `affine_ba(g)` — 
- `hp_geodesic_through(p, q)` — 過 p、q 的半平面測地線：(d, R) 是圓心 (d, 0)、半徑 R 的半圓；垂直線傳回 (x0, inf)。
- `hp_unit_geodesic(d, R, t, y0=1.0)` — 單位速率參數化：(d + R tanh t, R sech t)；垂直線 R = inf 時 (d, y0 eᵗ)。吃陣列 t，傳回 (...,2)。
- `hp_arc(p, q, n=81)` — p 到 q 的測地線段點列 (n,2)（半圓用圓心角等分，垂直線用 log y 等分）。
- `hp_tangent(p, q)` — p 點上、朝 q 走的測地線單位切向（歐氏長度 1；共形，角度與雙曲相同）。
- `hp_dist(p, q)` — cosh d = 1 + |p − q|² / (2 p_y q_y)。
- `hp_circle(c, rho)` — 以 c 為心、雙曲半徑 ρ 的圓：歐氏圓心 (c_x, c_y cosh ρ)、歐氏半徑 c_y sinh ρ。
- `hp_triangle(A, B, C)` — 雙曲（測地）三角形 → (β_A, β_B, β_C), 面積 π − Σβ（Cor 17.8）。
- `hp_area_poly(verts, n=401)` — 測地多邊形的雙曲面積 |∮ dx / y|（Green：∫∫ dx dy / y² = ∮ dx / y，逆時針）。
- `hp_area_rect(xr, yr)` — 
- `kg_coord(Gam, gfun, c, t, h=0.0001)` — 座標中的測地曲率 → (κ̃_g ≥ 0, 有號 κ_g)。DT/ds = (A − ⟨A,ċ⟩ċ/|ċ|²)/|ċ|²，A = cov_accel；
- `kg_R3(c, Nfun, t, h=0.0001)` — ℝ³ 曲面上的測地曲率 → (κ̃_g, κ_g)，κ_g = ⟨c'', N×c'⟩/|c'|³（n = N×T，外法向 N 時與 kg_coord 同號）。
- `angle_fn(c1, c2)` — 角度函數（§17.2，FR9）：切向在 e₁、e₂ 上的分量陣列 → atan2 再 unwrap 的連續提升。
- `secant_angles(p, L, n=400, h=1e-06)` — 17.A：閉曲線 p(t)（t ∈ [0, L]，p(0) = p(L) = O）的割線角。OA 段 t₁ = 0、t₂: 0 → L；AL 段 t₂ = L、t₁: 0 → L。
- `K_torus(u_, R=2.0, r=1.0)` — 
- `K_ellipsoid(P, abc=(1.0, 1.0, 2.0))` — x²/a² + y²/b² + z²/c² = 1 上的 K = 1 / (a²b²c² (x²/a⁴ + y²/b⁴ + z²/c⁴)²)；P 是 (...,3)。
- `K_revolution(f, g, u_, h=0.0001)` — 旋轉面 (f(u) cos v, f(u) sin v, g(u))：K = g'(f'g'' − f''g') / (f (f'² + g'²)²)；f、g 是吃 float 的函式。
- `total_K_param(P, ur, vr, n=120, h=0.0001)` — 參數曲面 P(U, V) → (...,3)（吃陣列）的 ∫K dA（中心差分算 E,F,G、e,f,g；與法向號無關）。
- `gb_hp_rect(x0, x1, y0, y1)` — 半平面矩形 [x0,x1]×[y0,y1]（逆時針）的 Thm 17.5 三項：∫κ_g ds = 2π − Σε − ∫K vol。
- `gb_cap(phi0)` — 單位球北冠 φ ≤ φ0：∫κ_g = 2π sin φ0 cot φ0、∫K = 2π(1 − cos φ0)；FR8 用 (e_φ, e_θ) 時 ∫ω¹₂ = −2π cos φ0。
- `curve_length(gfun, c, t0, t1, n=200, h=1e-06)` — ℓ(c) = ∫ √(ċᵀ g ċ) dt（Gauss–Legendre；c(t) 傳回座標）。
- `detour_length(eps)` — 挖洞平面 (−1,−1) → (1,1)：沿對角線走、繞原點半徑 ε 的半圓；長度 2(√2 − ε) + π ε ↓ 2√2（Ex 16.3）。
- `polar_frame_change(r, th)` — (∂_r, ∂_θ) = (∂_x, ∂_y) A：A = [[cos θ, −r sin θ], [sin θ, r cos θ]]；傳回 (A, A⁻¹)，θ̄ = A⁻¹θ（Prop 16.7）。
- `sqrt_det_g(gfun, p)` — 
- `vol_sphere(n)` — |Sⁿ| = 2π^{(n+1)/2} / Γ((n+1)/2)：|S¹| = 2π、|S²| = 4π、|S³| = 2π²、|S⁴| = 8π²/3。
- `check_ch3()` — 
- `tensor_mat(v, w)` — 
- `kron_vec(*vs)` — 
- `mat_rank(M, tol=1e-09)` — 
- `is_decomposable(M)` — 
- `bilin(A, v, w)` — 
- `template_sum(A, X)` — 
- `swap_matrix(n, m)` — 
- `swap_fixed(n, m)` — 
- `swap_cycles(n, m)` — kron 指標的置換 i·m+j ↦ j·n+i 的循環（每個元素是 0 起算的 (i, j) 在 n×m 格的位置序列）。
- `tensor_basis(n, m)` — 
- `coeff_readout(X, k, l)` — 
- `dual_basis(*es)` — 
- `hom_from(alpha, w)` — 
- `pair_tensor(alpha, beta, v, w)` — 
- `smith_diag(A)` — 整數矩陣的 Smith 標準形對角（非零的不變因子，由小到大，各個整除下一個）。純 Python 整數運算。
- `zmod_tensor(m, n)` — 照 Def 18.2：Free(Z/m × Z/n) 以 mn 個序對為生成元，關係＝(18.1) 的加法關係（純量關係由加法推得）。
- `bezout(m, n)` — (g, x, y)：g = gcd(m, n) = m·x + n·y（擴充歐幾里得；4, 6 → (2, −1, 1)）。
- `kron_map(f, g)` — 
- `mat_form_map(f, g, X)` — 
- `levi_civita3()` — 
- `trilinear(T, u, v, w)` — 
- `kron3(u, v, w)` — 
- `tower_dims(n, kmax)` — 
- `ideal_dim(n, k)` — dim Iᵏ(ℝⁿ)：Iᵏ = Σ_pos T^a ⊗ I² ⊗ T^b，I² = span{v⊗v}（對稱張量）；數值秩。
- `ext_dims(n)` — 
- `perm_sign(seq)` — 
- `wedge_index(n, k)` — 
- `wedge_coords(*vs)` — k 個 ℝⁿ 向量的楔積在 e_I（字典序）下的座標＝各 k×k 子式。
- `wedge_area(u, v)` — 
- `alt_tilde(A, u, v)` — 
- `plucker_rel(p)` — 
- `wedge_sq(p)` — 
- `complement_sign(J, n)` — e_J ∧ e_J′ = ± e_{1…n}（J′ 是 J 的補集、遞增；0 起算）。
- `pairing_info(B)` — 
- `pair_det(alphas, vs)` — 
- `form_image(alphas, v)` — 
- `shuffles(k, l)` — 
- `kform(coeffs)` — 常係數 k-形式 Σ c_I e^I（coeffs {(i, j, …): c}，0 起算）→ 吃 k 個向量的函數。
- `shuffle_terms(alpha, k, beta, l, vs)` — 
- `alt_full(alpha, k, beta, l, vs)` — 
- `frame_extension(p)` — 
- `tangent_proj(p)` — 
- `normal_quotient(v, p)` — 
- `mobius_line(theta)` — 
- `mobius_perp(theta)` — 
- `mobius_pullback(k, t_)` — 
- `mobius_monodromy(k)` — 
- `fig8(t_)` — 
- `fig8_vel(t_)` — 
- `lat_speed(phi0)` — 
- `tn_sum(u_, lam, p)` — 
- `tn_split(v_, p)` — 
- `ll_frame(theta)` — L⊕L ⊂ ℝ²⊕ℝ² 的全域框架（H25）：F₁ = (cos(θ/2)u, sin(θ/2)u)、F₂ = (−sin(θ/2)u, cos(θ/2)u)，u = (cos θ/2, sin θ/2)。
- `dual_transition(g)` — 
- `hom_transition(g, h, A)` — 
- `metric_transition(g, G)` — 
- `vv1_example(p, u_)` — 
- `cross3(a, b)` — 
- `dot3(a, b)` — 
- `vv_product(alpha, k, beta, l, mu, ts)` — 
- `vv_product_full(alpha, k, beta, l, mu, ts)` — 
- `vform_wedge(a, b, mu=None)` — (Σ a_I dx^I)·(Σ b_J dx^J) = Σ ±(dx^I∧dx^J) μ(a_I, b_J)（Prop 21.1）。mu 預設普通乘法；矩陣值 wedge 傳 matmul。
- `matmul(p, q)` — 
- `lie(p, q)` — 
- `vform_bracket(a, b)` — 
- `vform_add(a, b, s=1)` — 
- `vform_is_zero(a, tol=1e-09)` — 
- `vform_d(a, coords)` — sympy：d(Σ a_I dx^I) = Σ_k ∂_k a_I dx^k∧dx^I（(21.7) 逐分量）。
- `vform_pullback(a, F, old_coords, new_coords)` — sympy：f*(Σ a_I dx^I)，F[i] = 舊座標 xⁱ 用新座標表示（Prop 21.8 (i)）。
- `jacobian(f, p, h=1e-06)` — 
- `dir_deriv(f, p, X, h=1e-06)` — 
- `lie_bracket_num(X, Y, p, h=1e-05)` — [X,Y] = (DY)X − (DX)Y（X、Y 是吃點、吐分量的函數）。
- `d_vv1(P, Q, p, h=1e-05)` — ω = P dx + Q dy（P、Q 吃點、吐 V 中向量）→ dω 的 dx∧dy 係數 ∂ₓQ − ∂ᵧP。
- `eval_vv1(P, Q, p, X)` — 
- `d_formula(P, Q, X, Y, p, h=1e-05)` — 
- `mc_axb()` — ax+b 群 g = [[a, b], [0, 1]]（a > 0）：θ = g⁻¹dg 與 dθ、θ∧θ、[θ,θ]（座標序 (a, b)；dict 的 (0, 1) 是 da∧db 係數）。
- `axb_exp(t_, X)` — 
- `R_const(K, X, Y)` — R(X,Y)Z = K(⟨Y,Z⟩X − ⟨X,Z⟩Y)；回傳 2×2 矩陣（第 j 行＝R(X,Y)eⱼ）。
- `polar_jac(r, th)` — 
- `polar_metric(r)` — 
- `nabla_const(Gam, X, Y, p, h=1e-05)` — 常數 Christoffel Γ[k, i, j] 的 ∇_X Y = (DY)X + Γ^k_ij Xⁱ Yʲ。
- `torsion_num(Gam, X, Y, p, h=1e-05)` — 
- `sign_table(kmax=2)` — 
- `check_ch4()` — 
- **class `XForm`** — 微分形式 {遞增多重指標 tuple（0 起算）: sympy 係數}；+、−、*（楔積）；數字自動當 0-形式。
  - `.of(q)` — 
  - `.coef(key=(), at=None)` — 
  - `.is_zero()` — 
  - `.deg()` — 
  - `.subs(d)` — 
- `xdx(i)` — 
- `xd(a, X)` — 
- `fm(rows)` — 
- `fm_fun(M)` — 
- `fm_mul(A, B)` — 
- `fm_add(A, B)` — 
- `fm_sub(A, B)` — 
- `fm_scale(s, A)` — 
- `fm_pow(A, k)` — 
- `fm_d(A, X)` — 
- `fm_tr(A)` — 
- `fm_is_zero(A)` — 
- `fm_curv(w, X)` — 
- `fm_gauge(a, w, X)` — 
- `fm_conj(a, M)` — 
- `fm_coef(M, key, at=None)` — 
- `conj(a, X)` — 
- `J1_A(y_)` — 
- `j1_curv(x_, y_, bar=False)` — Ω（bar=True 時 Ω̄ = a⁻¹Ωa）在 (x, y) 的 dx∧dy 係數。
- `j1_gauge()` — 規範項 a⁻¹da 的 dy 係數（dx 係數為 0）。
- `j2_dinv(x_, y_)` — 
- `j2_naive(x_, y_)` — 
- `j3_bianchi(p=(0, 0, 0))` — 
- `j3_curv(p=(0, 0, 0))` — 
- `j4_bianchi1(p=(0, 0, 0))` — 
- `R_const_vec(K, X, Y, Z)` — 
- `bianchi_cycle(K, X, Y, Z)` — 
- `Rm_h(h, X, Y, Z, W)` — 
- `sec_h(h)` — 
- `rand_rm(seed=5, n=4)` — 隨機 4 階張量，只滿足 (i) R(X,Y)=−R(Y,X) 與 (ii) 後兩變元斜對稱（不滿足 Bianchi）；回傳 callable Rm(a,b,c,d)（指標 0 起算）。
- `octa_terms(Rm, X=0, Y=1, Z=2, W=3, book=False)` — 四條 Bianchi (22.5)–(22.8)：[(式號, [(標籤, 值)×3])]；Rm 吃四個 X/Y/Z/W 的值（指標或向量）。book=True 用書印的 (22.6)。
- `octa_vertices(Rm, X=0, Y=1, Z=2, W=3)` — 八面體六頂點：T = Rm(X,Y,Z,W)（上）、Bot = Rm(Z,W,X,Y)（下）、A = Rm(Y,Z,X,W)、B = Rm(Z,X,Y,W)、C = Rm(W,Y,X,Z)、D = Rm(X,W,Y,Z)。
- `polar_nabla_dtheta(r)` — 
- `polar_prod(r)` — 
- `dtheta_norm(r)` — 
- `metric_curv(g, X)` — sympy：dict(G = Γ[k][i][j], R[l][i][j][k]（R(∂i,∂j)∂k 的 ∂l 分量）, Rm[i][j][k][l] = ⟨R(∂i,∂j)∂k, ∂l⟩, Ric, S)。
- `j8_cyclic(i, j, k, l, at=(1, 1, 0))` — J8 度量的第二 Bianchi 三個循環項：(i, j, k) = X, Y, Z 的座標指標，l = (V, W) 的指標對；
- `j8_terms()` — (X, Y, Z) = (∂x, ∂y, ∂z)、V = ∂y、W = ∂z、點 (1, 1, 0)：三個循環項 (−0.5, 0.25, 0.25)。
- `j8_sec(x_, y_)` — g = dx² + (1+x²)dy² + (1+y²)dz² 的截面曲率 (K(∂x,∂y), K(∂y,∂z))。
- `ricci_h(h)` — 
- `scalar_h(h)` — 
- `sphere_ricci(n, r=1.0)` — 
- `sphere_scalar(n, r=1.0)` — 
- `sphere_omega_coord(phi_)` — ω_e 的 (dφ 係數, dθ 係數)。
- `sphere_gauge(phi_)` — a⁻¹da 的 (dφ 係數, dθ 係數)：dφ 部 = diag(0, −cot φ)。
- `sphere_conj(phi_)` — a⁻¹ω_e a 的 (dφ 係數, dθ 係數)。
- `sphere_omega_on(phi_)` — 
- `cap_area(phi0)` — 
- `holonomy(phi0)` — 
- `lat_transport(phi0, t_, v0=(1.0, 0.0), n=None)` — 沿緯線 c(t) = (φ0, t) 平行移動：v' = −ω(c')v，ω(c') = [[0, −cos φ0], [cos φ0, 0]]；回傳 v(t) 的 (e₁, e₂) 分量（RK4）。
- `sph_frame(phi_, theta_)` — 單位球：p、e₁ = ∂φ（向南）、e₂ = ∂θ/sin φ（向東）、n = e₁ × e₂（外法向）。
- `lat_vector3(phi0, t_, v0=(1.0, 0.0))` — 
- `char_coeffs(X)` — det(λI + X) = λ^r + f₁λ^{r−1} + … + f_r：回傳 [f₁, …, f_r]。
- `power_sums(X, k=None)` — 
- `newton_residuals(X)` — Σ_k − f₁Σ_{k−1} + … + (−1)^{k−1}f_{k−1}Σ₁ + (−1)^k k f_k，k = 1..r（應全為 0）。
- `j16_entries(a=None)` — Ω（或 a⁻¹Ωa）的 2×2 元素，每格 {(i, j): 係數}（0 起算，dxⁱ∧dxʲ）。
- `j16_invariants(a=None)` — 
- `j17_info()` — 
- `j18_coeffs(t_, x_)` — 
- `j18_integral(x_)` — 
- `j19_info()` — 
- `sphere_density(zc)` — 
- `z2_pull_density(zc)` — 
- `radial_euler(dens, R=None, n=400)` — (1/2π)∫_{|z|<R} dens dA（dens 只依 |z|）；R=None 為整個 ℂ（ρ = tan s 換變數）。
- `radial_euler_running(dens, n=60)` — 計數器用：ρ = tan(s)，s 從 0 到 π/2 等分 n 段的累積 (1/2π)∫dens dA（最後一個 = 總和）。
- `j21_pull_curv(u_, v_)` — 
- `j21_check()` — 
- `skew_powers(A, kmax=3)` — 
- `is_sym(M)` — 
- `is_skew(M)` — 
- `skew4(a, b, c, d, e, f)` — 
- `skew_from_upper(vals, n)` — 上三角依列填 vals（(0,1), (0,2), …, (n−2, n−1)），補成斜對稱。
- `pf(A)` — Pfaffian：沿第一列遞迴展開（數字矩陣或 sympy／XForm 的 list of lists 都可以）；奇數階回傳 0。
- `crossings(pairs)` — 圓上依序排的點，配對 pairs 的弦交叉數。
- `perfect_matchings(n)` — {0, …, n−1} 的全部完美配對（字典序）：[(pairs, sign)]，sign = (−1)^{交叉數} = 配對排列的號。
- `pf_terms(X)` — 
- `pont_std(X)` — 通行慣例 det(I + X/2π) 依次數展開：[1, f₂(X/2π), f₄(X/2π), …]（斜對稱 X 的奇次為 0）。
- `pont_tu(X)` — 書 (24.1)：f_{2k}(iX/2π) = (−1)^k f_{2k}(X/2π)。
- `gauss_eq(h)` — h 是 4×4（形狀算子）：回傳 dict(f2, trO2, pf)＝f₂(Ω)、tr Ω²、Pf(Ω) 的 vol 係數，以及 Om（XForm 矩陣）。
- `whitney_blocks(x_, y_)` — 
- `whitney_blocks_tu(x_, y_)` — 
- `sphere_frame_conn(phi_)` — Ẽ = EᵀdE（E = [e₁ e₂ n]）的 (dφ 係數, dθ 係數)：θ¹ = dφ、θ² = sin φ dθ。
- `j27_flat()` — 
- `orient_det(A)` — 
- `rot2(th)` — 
- `random_SO(n=4, seed=31)` — 
- `random_O_minus(n=4, seed=31)` — 
- `sphere_point(u_, v_, R=1.0)` — 
- `spheroid_point(u_, v_, a=1.0, c=2.0)` — 
- `spheroid_K(u_, a=1.0, c=2.0)` — (a sin u cos v, a sin u sin v, c cos u)：K = c²/(c² sin²u + a² cos²u)²。
- `spheroid_dA(u_, a=1.0, c=2.0)` — 
- `spheroid_area(a=1.0, c=2.0)` — 
- `torus_point(u_, v_, R=2.0, r=1.0)` — u 是管子上的角（u = 0 外赤道）、v 繞 z 軸。
- `torus_dA(u_, R=2.0, r=1.0)` — 
- `gb_total(kind, **kw)` — (1/2π)∫K dA（K dA 不依 v，所以 = ∫ K dA du 的 u 積分）：sphere → 2、spheroid → 2、torus → 0。
- `gb_running(kind, n=60, **kw)` — 計數器用：u 從起點掃到終點（球、長橢球：北極→南極；環面：內赤道 −π → 外赤道 0 → 內赤道 π）的累積 (1/2π)∫K dA，長 n+1。
- `genus_chi(g)` — 
- `genus_tori(g, R=1.0, r=0.42, overlap=0.6)` — 虧格 g 示意＝g 個環面（大半徑 R、管半徑 r）沿 x 軸排開並融合：回傳中心 x 座標（間距 2R + overlap·r，總寬置中）。
- `genus_K(px, py, pz, g, R=1.0, r=0.42)` — 虧格 g 示意曲面上一點的「示意 K」：所屬環面的 K（外正內負），在兩環接縫處加一團負曲率（鞍形頸）。
- `herm(zv, wv)` — 
- `cp1_h(zc)` — 
- `cp1_omega(zc)` — 
- `cp1_curv(zc)` — 
- `cp1_c1(zc)` — c₁ 形式 (i/2π)Ω 的 dx∧dy 係數 = −1/(π(1+|z|²)²)。
- `cp1_c1_total()` — ∫_ℂ c₁ 形式 = 2π ∫₀^∞ cp1_c1(ρ) ρ dρ = −1。
- `chern_cpn(n)` — c(Tℂℙⁿ) = (1+h)^{n+1}：[1, c₁, …, c_n]。
- `p1_from_chern(c1sq, c2)` — 
- `realified_cp2()` — c(T ⊗ ℂ) = (1+h)³(1−h)³ 的係數 [1, 0, −3]（截到 h²）。
- `todd_genus(c1sq, c2)` — 
- `signature(Q)` — 
- `hyperbolic_H()` — 
- `e8_cartan()` — E₈ 的 Cartan 矩陣（正定、det 1）。鏈 1-2-3-4-5-6-7，第 8 點接在 5 上（0 起算：7 接 4）。
- `k3_form()` — 
- `series_sqrt_tanh(n=4)` — √t/tanh√t = 1 + t/3 − t²/45 + 2t³/945 − …：前 n 個係數。
- `L1(p1)` — 
- `L2(p1, p2)` — 
- `todd_series(n=4)` — 
- `rr_curve(d, g)` — 
- `chi_cp2(d)` — 
- `check_ch5()` — 

## `combkit.ds_apps`

ds_apps.py —— Lynch《Dynamical Systems with Applications using Python》應用章（第 16、20、21 章共用；第 16 章的場景別名 D16）

常數：`EPS0`、`MU0`、`C_LIGHT`、`FIBER`、`KAPPA`、`B_BOOK`、`_CARD`、`_BUILD`

- `kerr_coef(r2=FIBER['r2'], L=FIBER['L'], lam0=FIBER['lam0'], Aeff=FIBER['Aeff'])` — p. 413：φ_NL = 2π r2 L /(λ0 A_eff) · |E1|²（|E1|² 以瓦計）的係數。
- `round_trip(L=FIBER['L'], r0=1.45)` — t_R = r0 L / c（p. 413）；r0 是纖芯的折射率（書上沒給數值）。
- `loss_factor(db_per_km=0.2, L=FIBER['L'])` — 一圈之後剩下的功率比例（p. 412 的 0.2 dB/km）。
- `coupler(kappa=KAPPA)` — (16.5)、(16.6)：(E1, Eout) = M (E2, Ein)。
- `maxwell_sympy()` — sympy 驗證 16.1 的推導 -> dict（每一項都應為 True）。
- `sfr(E, A, B, phi=0.0)` — (16.11)：A + B E exp(i(|E|² − φ))；numpy 向量化。
- `sfr_real(x, y, A, B)` — (16.10)（φ = 0，A 實數）-> (x′, y′)。
- `orbit(A, B, E0, n, phi=0.0)` — 直接迭代 [E_0, …, E_n]（純 Python）。
- `round_trip_path(E, A, B, phi=0.0, n=60)` — 一圈的幾何（非書上）：先沿對數螺線 E·B^s·e^{is(|E|²−φ)}（s: 0→1），再直線加上 A。-> complex (2n,)。
- `inverse(E, A, B, phi=0.0)` — 習題 16.3：E_n = ((E_{n+1} − A)/B) exp(−i(|E_{n+1} − A|²/B² − φ))。
- `steady_A2(I, B, phi=0.0)` — 式 (16.12)：|A|² = I(1 + B² − 2B cos(I − φ))。
- `slope_D(I, B, phi=0.0)` — 式 (16.13)：D = d|A|²/dI = 1 + B² + 2B(I sin(I − φ) − cos(I − φ))。
- `fix_of_I(I, A, B, phi=0.0)` — 穩態強度 I 對應的不動點 E = A/(1 − B e^{i(I−φ)})（非書上）。
- `fixed_points(A, B, phi=0.0, I_max=None)` — 一維求根：|A|² = steady_A2(I) 的每一個根 I > 0 給一個不動點（依 I 排序）。I ≤ |A|²/(1−B)²。
- `fixed_points_2d(A, B, phi=0.0, seeds=40)` — 二維 fsolve（第二法）：起點鋪滿定理 16.1 的圓盤 |E − A| ≤ |A|B/(1−B)，去重後依 |E|² 排序。
- `jac(E, B, phi=0.0)` — (16.10) 的解析 Jacobian（φ 一般化）。
- `jac_fd(E, A, B, phi=0.0, h=1e-06)` — 中心差分 Jacobian（第二法）。
- `wirtinger(E, B, phi=0.0)` — ξ′ = aξ + b ξ̄（式 16.16 一般化）：a = B e^{iθ}(1 + iI)、b = iB E² e^{iθ}，θ = I − φ。
- `mults(E, B, phi=0.0)` — 倍率（實 Jacobian 的特徵值）：μ² − 2Re(a)μ + |a|² − |b|² = 0。
- `mults_of_I(I, B, phi=0.0)` — 式 (16.18)：μ² − (1 + B² − D)μ + B² = 0 -> (N,2) complex（給 MultiplierDisk.track）。
- `regions(B, phi=0.0, I_max=40.0)` — D < 0（雙穩定）與 D > 2(1+B²)（不穩定）的 I 區間與對應的 A² 範圍 -> dict(bis, uns)。
- `table_row(B)` — 表 16.1 的一列（A² 的單位，前兩個雙穩定區、前兩個不穩定區）。
- `ramp(B, a2_max, N, phi=0.0, E0=0j, shape='tri', width=None, coef=1.0, ascale=1.0, a_phase=0.0)` — 第二迭代法（見檔頭）。回傳的 P 是「輸入」（A² 或功率），I 是 |E|²。
- `jumps(P, I, thr=0.5)` — 相鄰兩步 |ΔI| > thr 的地方 -> [(P, I_before, I_after)]。
- `first_method(B, a2s, burn=600, keep=48, phi=0.0, E0=0j)` — 第一迭代法：每個 A² 從同一個起點走 burn 步，記下之後 keep 步的 |E|²。
- `prog16c(phi=math.pi, half_N=1999, kappa=0.0225, C=0.345913, Pmax=120.0, printed_down=False)` — Program 16c 照抄（上升那行補括號）。printed_down=True：照印的排版，下降時 E1 沒有 + √κ E2。-> (up (n,2), down (n,2))。
- `line_break_syntax()` — 非書上的最小例子：行尾是二元運算子、沒有括號 -> SyntaxError；下一行以 + 開頭 -> 合法但是單獨的一句。-> (第一種是否 SyntaxError, 第二種的值)。
- `prog16a(A=2.2, B=0.15, n=100)` — Program 16a 的格點：mgrid[0:4:n j, -4:4:n j]。
- `fix_curves(A, B, n=400, xlim=(0.0, 4.0), ylim=(-4.0, 4.0))` — 圖 16.10 的兩條曲線（z1 = 0、z2 = 0）-> (runs1, runs2)，每條是 (m,2) 折線串列。
- `disc_radius(A, B)` — 定理 16.1：|A|B/(1−B)。
- `attractor(A, B, n=5000, burn=500, E0=None, phi=0.0)` — 丟掉 burn 步暫態之後的 n 點。
- `prog16b(A=10.0, B=0.15, n=10000)` — Program 16b：起點 (A, 0)，記下全部 n 點（不丟暫態）。
- `lyap(A, B, n=60000, burn=1000, phi=0.0)` — 兩個 Lyapunov 指數（切向量＋Gram–Schmidt）。
- `lyap_fd(A, B, n=60000, burn=1000, d0=1e-09, phi=0.0)` — 最大 Lyapunov 指數：兩條鄰近軌道每步拉回距離 d0（Benettin，第二法）。
- `ikeda_C(E, A, B, C, phi)` — 習題 16.4、式 (14.8)：A + B E exp(i(φ − C/(1 + |E|²)))。
- `ex4_lhs_rhs(E_S, A, B, C, phi)` — 習題 16.4：(cos(C/(1+|E_S|²) − φ), (1 + B² − A²/|E_S|²)/(2B))。
- `ex5_residual(seed=5, trials=200)` — 習題 16.5（雙耦合器環）：照題目的關係一步一步算 E_T(t)，與要證的式子比 -> 最大誤差。
- `ch12_link(A, B, theta)` — |A + BAe^{iθ}|² 與 A²(1 + 2B cos θ)（第 12 章 Ikeda 時滯方程的非線性項）-> (精確, 一階)。
- `card_values(part=None)` — 畫面數字：part 是 wave、ring、fixed、mult、ramp、chaos 之一 -> {part: dict}；None -> 全部。
- `card16(part)` — 
- `check16()` — 
- `check()` — 

## `combkit.ds_bifur`

ds_bifur.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 7 章 Bifurcation Theory 的數學

常數：`PI`、`SQ2`、`EXER1_TEX`、`EXER1_TYPE`、`M_LABELS`、`M3_LABELS`、`_HYST`、`_CARD`、`_PARTS`

- `saddle_node(mu)` — 
- `transcritical(mu)` — 
- `pitchfork(mu)` — 
- `imperfect(mu, h)` — 
- `polar_model(G, key, zh, page, tex, box=((-2.0, 2.0), (-2.0, 2.0)), thdot=-1.0, params=None, eqs=None)` — ṙ = r G(r)、θ̇ = thdot（常數）。G 要能吃陣列；原點的 Jacobian 是 [[G(0), −thdot], [thdot, G(0)]]。
- `hopf(mu)` — 
- `sub(mu)` — 
- `model15(mu)` — 
- `model16(mu, c=0.28)` — 
- `exer8a(mu)` — 
- `exer8b(mu)` — 
- `exer5a(mu)` — 
- `exer9(mu)` — 
- `snic(gamma)` — 
- `sn_eqs(mu)` — 
- `tc_eqs(mu)` — 
- `pf_eqs(mu)` — 
- `imperfect_roots(mu, h)` — 
- `imperfect_fold(h)` — 27h² = 4μ³；折點只在一邊（h > 0 時 x_f < 0）。
- `imperfect_branches(h, mu_range=(-1.0, 1.0), n=400)` — (μ, x) 點列：upper 連續的枝；stable、unstable 是鞍結對。用 x 參數化：μ = x² − h/x。
- `exer1_rhs(which, x, mu)` — 
- `exer1_value(which)` — 
- `exer1_branches(which, mu_range=(-4.0, 4.0), n=400)` — list[(pts (N,2)：(μ, x), stable)]。
- `passage_time(mu, L=50.0)` — 
- `passage_quad(mu, L=50.0)` — 
- `ghost_x(t, mu, x0)` — 
- `hopf_eig(mu)` — 
- `hopf_radius(mu)` — 
- `sub_blowup(mu, r0)` — 
- `sub_r(t, mu, r0)` — ṡ = 2s(μ + s)：s/(s + μ) = s₀/(s₀ + μ) e^{2μt}；μ ≠ 0。
- `sup_r(t, mu, r0)` — ṡ = 2s(μ − s)：s = μ/(1 + (μ/s₀ − 1) e^{−2μt})；μ ≠ 0。
- `exer9_w(theta, mu)` — r⁻² 在環上的精確值。推導：ṙ = r(μ − r² sin²θ)、θ̇ = −1 ⇒ dw/dθ = 2μw − 1 + cos 2θ；代 w = a + b cos 2θ + c sin 2θ：
- `exer9_r(theta, mu)` — 
- `exer9_cycle(mu, n=400)` — 
- `exer9_range(mu)` — 
- `exer9_angles(mu)` — 
- `ex2_forward(u)` — 
- `ex2_w_map(w)` — 
- `ex2_rhs_u(u)` — 
- `ex2_series(order=5)` — 
- `ex2_exact(t, x0)` — 
- `M_diag(l1, l2)` — 
- `M_diag3(l1, l2)` — 
- `resonant(l1, l2, order=2)` — 
- `resonance_solution(t, x0, y0)` — 
- `resonance_model()` — 
- `ex3_form(b, v0, t)` — 例 7.3 正規形中心方向的解：v̇ = bv²（有限時間爆炸在 t = 1/(b v0)）。
- `rdot15(r, mu)` — 
- `rdot16(r, mu, c=0.28)` — 
- `mu_of_s15(s)` — 
- `mu_of_s16(s, c=0.28)` — 
- `branches15(mu)` — 
- `fold15()` — 
- `cycles16(mu, c=0.28)` — 
- `folds(c)` — c < ⅓ 時 μ(s) = cs³ − s² + s 的兩個折點：小 s 的是 μ_high（小環消失）、大 s 的是 μ_low（大環消失）。
- `curve16(c, s_max=4.0, n=600)` — 
- `curve15(mu_max=0.5, n=400)` — 
- `fish(x, h)` — 
- `fish_roots(h)` — 
- `fish_eqs(h)` — x ≥ 0 的平衡點 [(x, kind)]。h < 0.2：O 不穩定、只有 A；0.2 < h < 1.352：O 穩定、B 不穩定、A 穩定；h > 1.352：只有 O 穩定。
- `fish_time(h, x0=2.4, x1=0.01)` — 
- `sweep(g, values, x0, floor=0.001, hold=400.0, jump=None)` — 準靜態：每格積分 hold，起點與終點都不低於 floor；回傳 dict(values, x, jumps, path)。
- `hyst15()` — 
- `hyst16(c=0.28, mu_range=(-0.8, 0.5))` — 
- `hyst_fish(h_max=1.6)` — 
- `theta_dot(th, gamma, r=1.0)` — 
- `snic_thetas(gamma)` — 
- `snic_points(gamma)` — 
- `snic_J(gamma, which)` — 
- `snic_J_xy(gamma, which)` — 
- `snic_trace_det(gamma, which)` — 
- `snic_period(gamma)` — 
- `snic_period_ode(gamma)` — 圓上 θ̇ = 1 + γ + cos θ：積分到 |θ| 增加 2π。
- `snic_fraction(gamma, w=0.5)` — θ 落在 π ± w 的時間比例（γ > 0）：1 − ∫_{−π+w}^{π−w} dθ/θ̇ ÷ T。
- `snic_theta(t, gamma, th0=0.0)` — 
- `snic_branches(n=300)` — 
- `card_values(*parts)` — 
- `verify_book_text(md_dir=None)` — 書上錯誤的原文核對（找不到 md 就回傳 None）。
- `check()` — 

## `combkit.ds_chaos`

ds_chaos.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 8 章 Three-Dimensional Autonomous Systems and Chaos 的數學

常數：`CACHE`、`EX2_M0`、`EX2_P`、`EX2_J`、`CHUA_FIG`、`CHUA_08D`、`_MEMO`、`_LY_DEFAULT`、`OD_GRID`、`PREDICT_EPS`、`LIFE_RS`、`CHUA_AS`、`_PARTS`、`_CARD`

- **class `Model3`** — 
  - `.f(u)` — 
  - `.jac(u)` — 
  - `.eig(name)` — 
- `ex1()` — 
- `ex1_flow(C, t)` — 
- `ex2()` — 
- `ex2_flow(C, t)` — 
- `ex3()` — 
- `ex3_solution(t)` — 
- `ex3_ellipse(n=240)` — 
- `ex4()` — 
- `ex4_solution(t, C)` — 
- `ex4_center(x, K)` — 例 8.4 的中心流形族（書上錯誤 2）：x < 0 接 y = Ke^{1/x}，x ≥ 0 接 y = 0。
- `ex5()` — 
- `ex5_solution(t, C)` — 
- `ex5_ws(x)` — 
- `ex5_ws_xy(x, y)` — 給 Surface3D：z = −x²/3（與 y 無關）。
- `ex6()` — 
- `ex6_solution(t, r0, th0, z0)` — 
- `ex7()` — 
- `ex7_V(u, a=1.0, b=2.0, c=1.0)` — 
- `ex8()` — 
- `ex8_V(u)` — 
- `rossler_eqs(c, a=0.2, b=0.2)` — 
- `rossler(c, a=0.2, b=0.2)` — 
- `lorenz_C(r, b=8 / 3)` — 
- `lorenz(r=28.0, sigma=10.0, b=8 / 3)` — 
- `lorenz_eig(r, sigma=10.0, b=8 / 3)` — 
- `lorenz_rO(sigma=10.0, b=8 / 3)` — 
- `chen(sigma=35.0, r=28.0, b=3.0)` — 
- `chua_g(x, c=-5 / 7, d=-8 / 7)` — 
- `chua_slope(x, c=-5 / 7, d=-8 / 7)` — 
- `chua(a=15.0, b=25.58, c=-5 / 7, d=-8 / 7)` — 
- `bz2_A(q=0.01)` — 
- `bz2(e1=0.05, q=0.01, C=1.0)` — 
- `bz3(e1=0.0099, e2=2.4802e-05, q=3.1746e-05, C=1.0)` — 
- `trajectory(m, z0, t_end, n=4000, skip=0, h=None)` — 長軌跡。(t, X)：t 從 skip 算起；RK4 取樣間隔是 h 的整數倍，所以最後一點不一定剛好在 skip + t_end。
- `pair(m, z0, dz, t_end, n=4000, h=None)` — 
- `peaks(x, t=None)` — 
- `seq_period(pk, tol=0.001, nmax=64)` — 
- `clusters(pk, tol=0.005)` — 
- `cycle_orbit(m, T, skip=4000.0, n=1746, z0=(1.0, 1.0, 1.0))` — 
- `projection_crossings(X, step=4)` — 閉軌的 (x, y) 投影哪裡自我交叉、兩層的 z 差多少（向量化；相鄰段略過）。
- `rossler_stats(c)` — 
- `lyapunov(m, z0=(1.0, 1.0, 1.0), T=None, h=None, trans=None, renorm=10)` — 
- `benettin(m, z0, T, h=None, trans=500.0, d0=1e-08, renorm=20)` — 
- `blob(m, center, n=300, ts=None, radius=0.1, seed=3, h=None)` — center 附近半徑 radius 的小球內 n 個點一起積分。ts 等距（預設 0–60，241 個）。
- `on_attractor(m, skip=2000.0, z0=(1.0, 1.0, 1.0))` — 
- `blob_size(P)` — 
- `orbit_diagram(cs=None, n_pk=150)` — 
- `rossler_route()` — 
- `lorenz_map(T=4000.0)` — 
- `attractor_points(m, n, skip=200.0, gap=2.0, z0=(1.0, 1.0, 1.0))` — 吸引子上 n 個互相隔 gap 時間單位的點。
- `predict_table(n=500, thresh=5.0)` — 
- `transient_life(r)` — 
- `intermittent(r)` — 
- `chua_sweep(a)` — 
- `chua_route()` — 
- `chua_jump()` — Program 08d：單渦卷跳成雙渦卷的 a（間隔 0.02 掃 9.00–9.24，積 1000 單位內有沒有 x < −1）。回傳 (最後一個單渦卷的 a, 第一個雙渦卷的 a)。
- `bz_fractions()` — 
- `bz_spikes()` — 
- `lorenz_node_focus()` — C 的特徵值由三實根變一實兩複的 r（判別式二分）。
- `lorenz_rH()` — 第一次同宿分岔：O 的不穩定流形（x > 0 那支）第一次回到 z 軸附近時，由 r 小時留在 x > 0、r 大時穿到 x < 0。
- `solve_V_orbit(m, z0, t_end, n=2000)` — 
- `card_values(*parts)` — 
- `verify_book_text(md_dir=None)` — 
- `check()` — 

## `combkit.ds_control`

ds_control.py —— Lynch《Dynamical Systems with Applications using Python》第 19 章「Chaos Control and Synchronization」（場景別名 D19）

常數：`CACHE`、`_MEMO`、`FIG193`、`BOOK_K`、`PROG_K`、`XSTAR_BOOK`、`ESC_A`、`WAIT_EPS`、`PC`、`ROSS_MU`、`GS_G`、`BASIN_G`、`_CARD`、`_PARTS`

- `f(x, mu=4.0)` — 
- `fp(x, mu, p)` — (f^p(x), (f^p)'(x))。
- `upo_mu4(p)` — μ = 4：f^p(x) = x 的 2^p 個點（θ = j/(2^p − 1)、j/(2^p + 1)，x = sin²(πθ)）。
- `mult_mu4(x, p)` — 
- `Cp(x, mu, p)` — 
- `Cp_mu4(x, p)` — 
- `ranges(mu, p, n=2000001)` — |C^p(x)| < 1 的連通區間（0 < x < 1）。
- `cp_runs(p, mu=4.0, lim=1.0, n=40001)` — 畫圖 19.2 用：C^p 在 |C| ≤ lim 的各段 -> list[(m, 2)]（極點處斷開；每段含插到 ±lim 的端點）。
- `poles_mu4(p)` — 
- `zeros_mu4(p)` — 
- `k_of(xS, mu, p)` — 
- `prog19a(mu=4, k=0.217, num=60, x0=0.6)` — Program 19a 照抄。
- `pulse_series(p, k, mu=4.0, x0=0.6, n_free=60, n_total=150)` — x[0] = x0；n < n_free 自由迭代；之後每 p 步的第一步乘 k（Program 19a 的作法）-> (n, x)。
- `pulse_capture(p, xS, k, mu=4.0, n_ic=1000, seed=19, tol=1e-08, nmax=2000)` — 控制從第 0 步就開著：G(x) = k f^p(x)；幾次 G 之後 |x − x_S| < tol（非書上）。
- `hen(x, y, a=A0, b=BETA)` — 
- `hen_orbit(a=A0, b=BETA, x0=0.5, y0=0.6, n=3000, skip=0)` — 
- `hen_from_X(alpha=A0, beta=BETA, n=3000, skip=0, X0=0.1, Y0=0.0)` — 式 (19.9) 的軌道（ds_maps.henon_orbit）換成式 (19.10)：x = αX、y = αY/β（習題 19.1）。
- `hen_fixed(a=A0, b=BETA)` — 
- `hen_J(x, b=BETA)` — 
- `hen_eig(x, b=BETA)` — 
- `escape_scan(b=BETA, n_ic=2000, n=10 ** 5, seed=0)` — [−2, 2]² 的隨機起點：每個 a 有幾成 n 步內不逃（有界）、逃走步數的中位數（習題 19.4、19.5；快取 ch19_escape.npz）。
- `hen_cycle2(a=1.4, b=BETA)` — 週期 2：x1 + x2 = 1 − b、x² − (1−b)x + ((1−b)² − a) = 0（非書上的推導；解答 19.3 的數字）。
- `cycle2_eig(a=1.4, b=BETA)` — 
- `closed_loop(K, a=A0, b=BETA)` — 
- `poles(K, a=A0, b=BETA)` — 
- `triangle(a=A0, b=BETA)` — Jury 條件：k2 < 1 + b、k2 > −k1 − (2x* + 1 − b)、k2 > k1 + (2x* − 1 + b) -> 三個頂點 (k1, k2)。
- `in_triangle(K, a=A0, b=BETA)` — 
- `K_ogy(a=A0, b=BETA)` — 
- `K_deadbeat(a=A0, b=BETA)` — 
- `prog19b(k1=-1.8, k2=1.2, num=199, x0=0.5, y0=0.6, xstar=0.8358)` — Program 19b 照抄（a, b = 1.2, 0.4）。
- `ogy_series(K, x0=0.5, y0=0.6, on=199, off=None, n=400, xstar=None, eps=None, a=A0, b=BETA)` — Z_0 = (x0, y0)；Z_{j+1} 由 Z_j 算：j ≥ on（且 j < off）時 α = α0 − K(Z_j − Z*)（eps 給了只在 |Z_j − Z*| < eps 時推）。
- `switch_ok(K, start, xstar=XSTAR_BOOK, x0=0.5, y0=0.6)` — 
- `attractor_pts(n=2000, every=97, burn=1000)` — 
- `wait_run(K, eps, x0, y0, nmax=10 ** 7)` — 
- `wait_stats(K, eps, n_ic=2000)` — 
- `wait_table(K=BOOK_K)` — 
- `prog19c()` — Program 19c 照抄。
- `pc_rk4(u0=(15, 20, 30, 10, 20), T=100.0, h=0.001, dt=0.1)` — 
- `pc_error(X)` — 
- `pc_bound(t, e0)` — 
- `cle_pc(drive, T=1000.0, h=0.005, burn=50.0)` — 
- `prog19d(g=8)` — Program 19d 照抄（g = 8；g = 4 不同步）。
- `gs_rk4(u0=(2, -10, 44, 30, 10, 20, 31, 11, 22), g=8.0, T=100.0, h=0.002, dt=0.1)` — 
- `gs_cle(g, T=300.0, h=0.002, burn=100.0)` — 
- `lyap_bound(y2, y3, c)` — 
- `gs_sweep()` — 
- `gs_basins(g)` — 
- `ex1_sympy()` — 
- `ikeda_fixed(A, B=0.15)` — 
- `card_values(part=None)` — 
- `card19(part)` — 
- `check19()` — 
- `check()` — 

## `combkit.ds_core`

ds_core.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）全書共用的數值核心

常數：`KIND_ZH`

- `rk4(f, x0, t_end, dt=0.01)` — 固定步長 RK4；t_end < 0 時往回積。步數 = ceil(|t_end|/dt)，步長微調成剛好停在 t_end。回傳 (步數+1, n)。
- `solve(f, x0, t_span, n=1000, rtol=1e-10, atol=1e-12, events=None, method='DOP853')` — solve_ivp 包裝：回傳 (t, X)，X 是 (N, n)。有 terminal 事件時 N 可能少於 n。
- `solve_in_box(f, x0, t_span, box, n=1000, margin=0.2, rtol=1e-10, atol=1e-12)` — 和 solve 一樣，但離開（每邊放大 margin 倍寬度的）box 就停——有限時間爆掉的非線性系統、反向積分都用這個。
- `backward(f, x0, t_end, n=1000)` — 負時間積分：(t, X)，t 從 0 到 −t_end。
- `linear_flow(A, x0, t)` — e^{At} x0；t 可以是純量或陣列。
- `saddle_manifolds(f, x0, J=None, eps=0.0001, t_end=10.0, box=None, n=1500)` — 鞍點 x0 的不穩定流形 Wu（正向積分）與穩定流形 Ws（反向積分），各兩支（沿 +v、−v）。
- `field_samples(f, xlim, ylim, n=12)` — n×n 個格子中心的向量：(P, U, M)。
- `nullcline_points(f, which, xlim, ylim, n=401)` — which = 0：ẋ = 0；which = 1：ẏ = 0。回傳每一支等高線的 (N, 2) 點列。
- `clip_box(pts, xlim, ylim, pad=0.0)` — 把點列切成落在 [xlim]×[ylim]（各向外放寬 pad）內的幾段。
- `thin(pts, nmax=2000)` — 均勻抽樣到 ≤ nmax 點（保留第一點與最後一點）。
- `equilibria(f, box, seeds=9, tol=1e-10, merge=1e-06)` — box = ((x0, x1), (y0, y1))；fsolve 從 seeds×seeds 個起點出發，留下 |f| < tol 且在 box 內的解，去重後排序。
- `jacobian(f, x, h=1e-06)` — 中心差分 Jacobian。
- `char_poly(A)` — 2×2 矩陣的特徵多項式係數 [1, −T, D]。
- `eig_charpoly(A)` — 特徵多項式求根（和 numpy.linalg.eig 獨立），依實部、再依虛部排序。
- `nice_vec(v, tol=1e-06, maxden=12)` — 把方向寫成小整數：第一個非零分量取正；做不到就回傳單位向量（浮點）。
- `classify(J, tol=1e-09)` — 平面線性化 ẋ = Jx 的原點分類（見檔頭）。
- `check()` — 

## `combkit.ds_delay`

ds_delay.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 12 章 Delay Differential Equations 的數學（別名 D12）

常數：`CACHE`、`_MEMO`、`DIM`、`BOOK_POLYS`、`HISTS`、`PP_P`、`PP_EQ`、`PP_J`、`MG2_P`、`MG2_T`、`ANG_P`、`LK_P`、`EN_R`、`NN_CASES`、`OSC_P`、`_CARD`、`_PARTS`

- `solve(model, p, taus, T, h=None, hist=None, t0=0.0, x0=None, M=100)` — 解 DDE，t ∈ [−τmax, T]。hist：常數（數或序列）或函數 hist(t) -> 序列。回傳 (t, X)，t 等距。
- `lyapunov(model, p, taus, T, h=None, hist=None, skip=200.0, ren=None, eps=1e-07, M=100, seed=1)` — 最大 Lyapunov 指數（兩條軌跡，函數空間）。先跑 skip 當暖身。
- `maxima(t, x, tmin=None)` — 局部極大值 (t_k, x_k)：拋物線內插。t 等距。
- `period(t, x, tmin=None)` — 週期：上穿平均值（線性內插）之間隔的中位數；回傳 (T, 相對差異)。
- `char_roots(J0, Js, taus, N=64)` — 線性 DDE δ' = J0 δ + Σ J_j δ(t − τ_j) 的特徵根：Chebyshev 擬譜（無窮小生成元）。回傳依實部遞減的根。
- `refine_root(J0, Js, taus, lam, it=30)` — Newton：det(λI − J0 − Σ J_j e^{−λτ_j}) = 0（第二法，數值微分）。
- `mol(model, p, taus, hist, T, N=48, h=0.005, every=4)` — 第二法：方法線。把 [−τmax, 0] 上的函數放在 Chebyshev 節點上（無窮維 → N+1 維 ODE），RK4。
- `lyap_tangent_mg(de, tau=2.0, beta=2.0, n=10.0, T=4000.0, skip=300.0, M=100, hist=0.5)` — Mackey–Glass 的最大 Lyapunov 指數：沿參考解積分切線方程 v' = −δ v + g(x_τ) v_τ（第二法，和 lyapunov 的兩條軌跡比）。
- `ramp(model, p, taus, which, vals, per=300.0, skip=200.0, h=0.02, hist=0.5, comp=0, tau_max=None, cap=2000000, kick=1e-06)` — 慢慢掃參數：vals 依序、每個值跑 per 時間（接著上一段），略過前 skip，記錄 x_comp 的局部極大值。
- `thin(t, X, dt)` — 固定步長抽樣（結果仍然等距）。
- `delayed(t, x, tau)` — (x(t), x(t − τ)) 點列（畫延遲座標相圖；t 等距、起點 t[0] 之後 τ 才有值）。
- `spectrum(t, x, fmax=None)` — 功率譜：(f, S)，f 是每單位時間的週數（ω = 2πf），Hann 窗，S 的最大值正規化成 1。t 要等距。
- `spectral_peaks(f, S, k=8)` — 
- `distinct(v, dec=2)` — 
- `poly_eval(c, x)` — 
- `steps_polys(kmax=10)` — 例 12.1 的 x(t)（x(t) = 1 on [−1,0]）的精確多項式：P[k] 是 [k−1, k] 上的係數（Fraction，常數項在前）；P[0] = [1]。
- `steps_x(t)` — 例 12.1 的精確解（可向量化）。
- `ex2_curve(name, T=10.0, h=0.01)` — 例 12.2：x' = −x(t−1) 的解，name = "e"、"t2"、"t"、"sin"、"one"。回傳 (t, x)，t 等距。
- `linear_run(tau, T=20.0, h=None)` — x' = −x(t − τ)，歷史 x = 1。回傳 (t, x)，t 等距。
- `exer1_exact(t)` — 習題 12.1：[−1, 2] 上的解。
- `exer2_exact(t)` — 習題 12.2：[−1, 2] 上的解。
- `lambert_roots(mu, tau=1.0, K=5)` — x' = −μ x(t−τ) 的特徵根 λ_k = W_k(−μτ)/τ，k = −K … K−1（第 0、−1 支最右）。
- `root_frames(mus, K=4)` — 每個 μ 的上半平面前 K 個根：(len(mus), K) 複數陣列（給 EigenPlane.pair；μ 掃描時根連續）。
- `logi_run(mu, T=100.0, h=0.01, hist=0.1)` — 式 (12.6)，τ = 1。回傳 (t, x)，t 等距。
- `hopf_amp(mu)` — Hutchinson 方程 Hopf 附近的振幅（文獻公式，本檔用數值核對）：A² ≈ 40(μ − π/2)/(3π − 2)。
- `logi2_mu_c(t1, t2)` — 習題 12.4（更正符號）：x' = +μ x (1 − x_{τ1} − x_{τ2}) 在 x* = 1/2 的臨界 μ。
- `growth_star(sw, sc, alpha, n)` — 習題 12.10：(s, k*, τ_Hopf)。
- `pp_run(tau, T=2000.0, tail=None, dt=0.05)` — 式 (12.8)，歷史 x = y = τ（圖 12.4）。回傳 (t, X)；tail 給了就只留最後 tail 時間；步長 τ/200，dt 抽樣後等距。
- `pp_hopf()` — Hopf：J 的特徵值 μ = −1/2 ± i√(5/12)，λ = μ e^{−λτ}；λ = iω：ω = |μ|、ωτ = arg μ − π/2。回傳 (τ_H, ω)。
- `pp_maxima(tau, T=6000.0, tail=1000.0)` — 
- `pp_diagram()` — τ 由 0.8 掃到 1.6 的峰值圖（y 的極大值；非書上）。dict(tau, y)：散點。快取。
- `mg_B(de, beta=2.0, n=10.0)` — x* 與線性化係數：x*ⁿ = β/δ − 1，B = δ(nδ/β + 1 − n)（β = 2、n = 10：δ(5δ − 9)）。回傳 (x*, B)。
- `mg_hopf_tau(de, beta=2.0, n=10.0)` — 固定 δ 的 Hopf 時滯：ω = √(B²−δ²)，τ = arccos(δ/B)/ω（要 |B| > δ）。回傳 (τ_H, ω)。
- `mg_hopf_delta(tau=2.0, beta=2.0, n=10.0)` — 固定 τ = 2：兩個 Hopf 的 δ（低、高）。
- `mg_run(de, T=3000.0, tail=None, h=0.01, hist=0.5, tau=2.0, beta=2.0, n=10.0, dt=0.02)` — 
- `mg_diagram()` — δ 由 0.02 掃到 1.8 再掃回來的峰值圖（圖 12.7；τ = 2）。dict(up=(δ, xmax), down=(δ, xmax))：散點，不等距。快取。
- `mg_tau_diagram()` — δ = 1，τ 由 0.3 掃到 2.6 的峰值圖（非書上；τ 尺）。dict(tau, x)：散點。快取。
- `mg2_star(kappa=1.0, beta=2.4, n=10.0, de=2.0)` — 平衡點與對兩個時滯的線性係數：(x*, B1, B2)。kappa = 1 是更正版；kappa = β 是書上印的分母。
- `mg2_run(kappa=1.0, T=3000.0, tail=None, h=0.01, hist=0.5, t2=6.2, dt=0.02)` — 
- `mg2_ramp()` — 習題 12.5（更正版分母）：τ2 由 0.1 掃到 10 再掃回來的峰值圖。散點。快取。
- `mg2_section(n=1500)` — 圖 12.8 的環面：x 的極大值對應下一個極大值的散點（等 T；閉曲線＝擬週期）。(N,2)。
- `ang_p(n=2.0, fix=True, m=(1.05, 0.1, 1.0 / 120.0))` — 
- `ang_run(t1, t2, T=3000.0, h=0.01, n=2.0, fix=True, hist=(1.0, 1.0, 1.0), dt=1.0)` — 回傳 (t, X)，X 三欄 N, P, E；t 等距。fix=False 是書上印的第三式（會發散）。
- `lk_run(T=10000.0, h=0.05, tail=500.0, dt=0.5, nu=0.0, seed=7)` — 式 (12.13)；歷史 E = 1、N = −0.2（Program 12d）。回傳 (t, |E|)，t 等距。nu > 0 時加 Program 12d 的噪音（式 (12.13) 沒寫）。
- `ikeda_f(phi, A=2.0, B=0.4, phi0=0.0)` — 
- `ikeda_fixed(A=2.0, B=0.4, phi0=0.0)` — 平衡點（φ = f(φ) 的根）與 K = f'(φ*)。回傳 [(φ*, K), …]。
- `ikeda_hopf(K, tau=0.8, k=0)` — K < −1 時第 k 個 Hopf 時滯：ω = √(K²−1)/τ，τ_C = ((2k+1)π − arctan(ωτ))/ω。回傳 (τ_C, ω)。
- `ikeda_run(tc, T=500.0, h=None, hist=1.0, tau=0.8, dt=0.1)` — 式 (12.14)，A = 2、B = 0.4、φ0 = 0。回傳 (t, φ)，t 等距。歷史書上沒給；hist = 1 重現圖 12.11(b) 的平台高度。
- `ikeda_map_cycle(n=800000)` — 映射 φ_{k+1} = f(φ_k)（τ_C 很大時平台的高度）的吸引週期軌道（週期 8，收斂很慢）與 Lyapunov 指數。回傳 dict(orbit, lam, closes)。
- `bistab_y(x, th, de, C)` — 式 (12.15) 第一式的穩態（τ0 任意）：|y| = x |1 + iθ + 2C(1 − iδ)/(1 + δ² + x²)|，x = |x0|。
- `bistab_folds(th, de, C, xmax=40.0)` — S 形曲線的兩個折點：[(x, y), …]（|y| 的局部極大、極小）。
- `bistab_roots(x0, th, de, C, t0, N=48)` — 穩態 |x0| = x0 的線性化：x' = −(1+iθ) x_τ0 − N(x) + 常數，N(x) = 2C x(1−iδ)/(1+δ²+|x|²)。x 取實數不失一般性（方程對相位協變）。回傳特徵根（實部遞減）。
- `bistab_tau_c(x0, th, de, C, lo=0.02, hi=0.6)` — 穩態失去穩定的最小時滯 τ0（二分法，±0.001）。
- `enso_hopf(r=EN_R)` — T* = √(1−r) 的 Hopf：a = 3r − 2，ω = √(r²−a²)，τ = arccos(a/r)/ω。回傳 (τ_H, ω, T*)。
- `enso_run(tw, T=500.0, hist=0.1, W=0.0, r=EN_R, dt=0.02, h=None)` — 回傳 (t, T(t))，t 等距；h 預設 τ_w/200。
- `enso_threshold(c)` — 常數歷史 T = c 開始，會振盪的最小 τ_w（二分法，±0.001）。
- `enso_branch()` — 環的分支：由 τ_w = 3 往下延拓（每一步拿上一個解的最後一段當歷史）。dict(tau, amp, per, fold, th)：fold ＝環消失的 τ；th ＝常數歷史的門檻表。快取。
- `enso_wc(tw=5.0)` — 習題 12.7：歷史 T = 0.1、τ_w = 5 時振盪消失的 W（二分法）。
- `nn_run(case, hist=(0.5, 0.5), T=60.0, tau=1.0, h=0.01, dt=0.02)` — 回傳 (t, X)，X 兩欄 x, y；t 等距。
- `nn_roots(case, tau=1.0)` — 
- `nn_equilibria(case='d')` — x = a11 tanh x + a12 tanh y、y = a21 tanh x + a22 tanh y 的非零平衡點。
- `nn_hopf_scale(alpha)` — x' = −x + α tanh x_τ（α < −1）的 Hopf 時滯：τ = arccos(1/α)/√(α²−1)。
- `osc_growth(tau, T=3.0, h=1e-05, hist=(0.0, 0.0))` — 習題 12.8 照印的參數：回傳 |ẋ| 到 t ≤ T 的最大值（會無界成長）。步長要小（三次項很硬）。
- `pend_root(c1, c2, tau)` — 習題 12.9 的線性化：θ'' = θ − c1 θ_τ − c2 θ'_τ 最右根的實部。
- `pp_lam(tau)` — 
- `mg_lam(de)` — 
- `mg_tau_max(tau, T=3000.0, tail=800.0)` — δ = 1、給定 τ 的 x 極大值（穩態部分）。
- `mg2_lam()` — 
- `lk_lam()` — 
- `ikeda_lam()` — 
- `card_values(*parts)` — 
- `verify_book_text()` — 對 ref\md 的文字核對 §5 裡「看字面」的幾條（書的 md 不在時回傳 None，例如 combkit 裡）。
- `check()` — 

## `combkit.ds_hamilton`

ds_hamilton.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 6 章 Hamiltonian Systems, Lyapunov Functions, and Stability 的數學

常數：`SQ3`、`PI`、`PEND_GL`、`_DAMP`、`EX1A_TIP`、`DW_EQS`、`DW_TEX`、`EX3_BETA`、`_EX5`、`_EX6`、`EXER6_T`、`_CARD`、`_PARTS`

- **class `EnergyModel`** — 由一個函數 E 產生的流：hamilton 沿等高線走、gradient 沿 −∇E 往下走。
  - `.H(x, y)` — 
  - `.V(x, y)` — 
  - `.hess(p)` — 
  - `.morse(p)` — 
  - `.table()` — 
- `hamiltonian(key, zh, page, tex, E, dE, d2E, eqs, box, **kw)` — 
- `gradient(key, zh, page, tex, E, dE, d2E, eqs, box, **kw)` — 
- `pendulum(g_l=PEND_GL)` — 
- `pendulum_period(A, g_l=PEND_GL)` — 
- `pendulum_period_ode(A, g_l=PEND_GL)` — 
- `pendulum_rotation_period(phi0, g_l=PEND_GL)` — 
- `pendulum_rotation_ode(phi0, g_l=PEND_GL)` — 
- `pendulum_separatrix(g_l=PEND_GL, n=400)` — 
- `pendulum_sep_motion(t, g_l=PEND_GL)` — 
- `damped_pendulum(c=0.15, g_l=1.0)` — 
- `damped_final(phi0, theta0=0.0, c=0.15, g_l=1.0, t_max=4000.0)` — 從 (θ0, φ0) 出發，能量掉到 0.9 g/l 以下就困在井裡（H < g/l 的等高線是閉的）：回傳 k（停在 θ = 2kπ）。
- `damped_thresholds(c=0.15, k_max=5, g_l=1.0, tol=1e-06)` — θ = 0 起跳、φ₀ 增大時最後的井 k 一格格增加；回傳 [φ_1, …, φ_kmax]：停在 2kπ 的最小 φ₀（二分法）。
- `damped_ws(k, c=0.15, lim=45.0, n=1600, g_l=1.0)` — 
- `damped_stripes(box=None, n=(240, 120), c=0.15, g_l=1.0)` — 
- `ex1a()` — 
- `ex1a_homoclinic(n=400)` — 
- `ex1b()` — 
- `ex1b_factor(x, y)` — 
- `ex1b_triangle()` — 
- `DW_E(x, y)` — 
- `exer1()` — 
- `ex2()` — 
- `exer4()` — 
- `exer4_E2(x, y)` — 
- `ex3()` — 
- `ex3_period(r)` — 
- `ex3_period_ode(r)` — 
- `ex3_curve(r, n=400)` — 
- `ex4()` — 
- `ex4_cycle()` — 例 6.4＝時間反向的 van der Pol（ε = 1）：環是 ds_limit 的環對 x 軸鏡射（(x, y) → (x, −y)）。
- `ex4_boundary(lo=1.9, hi=2.2, tol=1e-05)` — 
- `ex5()` — 
- `ex5_ellipse(n=240)` — 
- `ex5_upper(xmax=8.0, n=800)` — 吸引域的上緣：鞍點 Q = (−2, 2) 的兩支穩定流形，由左到右（x ∈ [−xmax, xmax]，x 很大時 y → 0⁺）。
- `ex5_basin(xmax=8.0, n=800)` — 閉多邊形（上緣由左到右，再接對原點對稱的下緣）。
- `center_manifold_ex5(t, y0=1.0)` — 
- `ex5_cm(y)` — 
- `ex6()` — 
- `ex6_circle(n=240)` — 
- `ex6_ws()` — 鞍點 (½, 0) 的穩定流形：[上支, 下支]；上支往左貼近 y = 1⁻，下支往左下無界。
- `ex6_basin(box=((-4.0, 1.5), (-4.0, 1.5)), n=800)` — 框內真正的吸引域（閉多邊形）：上支由左走到鞍點、下支走到框邊，再沿框的左下角回去。
- `exer6_W(x, y)` — 
- `exer6()` — 
- `exer6_cycle(n=400)` — 
- `exer8()` — 
- **class `_Budget`** — 
- `safe_orbit(m, z0, t_end, lim=50.0, n=1500, box=None, budget=400000, rtol=1e-09, atol=1e-11)` — LSODA＋終止事件：離開 |x|,|y| ≤ lim（或 box）就停；右邊呼叫超過 budget 次也停。回傳 (t, X, status)；t 等距。
- `stable_manifold(m, saddle, eps=1e-06, t_max=60.0, lim=30.0, n=1200)` — 
- `unstable_manifold(m, saddle, eps=1e-06, t_max=60.0, lim=30.0, n=1200)` — 
- `basin_grid(m, box, n, targets, t_end=60.0, dt=0.01, lim=50.0, tol=0.3, settle=None, label=None)` — 向量化 RK4 的吸引域格點。n 或 (nx, ny)；L[j, i] 是 (xs[i], ys[j]) 的結果。
- `flow_patch(m, center, r, t_end, n_ring=72, n_t=241, dt=0.005)` — 一個小圓（半徑 r）的邊界隨流走：(ts, P)，P (n_t, n_ring, 2)。向量化 RK4。
- `patch_area(P)` — 
- `in_polygon(px, py, poly)` — 
- `lie(dV, m, x, y)` — 
- `lie_num(V, m, x, y, h=1e-05)` — 
- `hopfield_g(x, gamma=0.7)` — 
- `hopfield_one(x, gamma=0.7)` — 
- `hopfield_xstar(gamma=0.7)` — 
- `hopfield_V(a1, a2, gamma=0.7)` — 
- `hopfield(gamma=0.7)` — 
- `hopfield_fixed(gamma=0.7)` — 
- `hopfield_recall(z0, gamma=0.7, t_end=20.0, n=600)` — 
- `card_values(*parts)` — 
- `verify_book_text(md_dir=None)` — 書上錯誤的原文核對（找不到 md 就回傳 None）。
- `check()` — 

## `combkit.ds_hilbert`

ds_hilbert.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 11 章 The Second Part of Hilbert's Sixteenth Problem 的數學（別名 D11）

常數：`CACHE`、`TAU`、`SQ3`、`FM`、`EXER`、`EXER_PRINTED`、`RAY_A`、`RAY_O`、`REL_MU`、`_T1`、`TABLE`、`BOUNDS`、`THM4_A`、`EX10_A`、`EX10_B`、`_PARTS`、`_CARD`

- `degree(S)` — 
- `EX1A()` — 
- `EX1B()` — 
- `EX2()` — 
- `thm4_sys(a1, a2, a3)` — 
- `rel_sys(mu)` — 
- `F_cubic(x)` — 
- `dF_cubic(x)` — 
- `lien5(a1, a3, a5, eps=1.0)` — 
- `lien_counter_sys()` — 
- `sphere(x, y)` — 
- `disk(x, y)` — 
- `undisk(u, v)` — 
- `PQ_hat(S, u, v, w)` — 
- `sphere_traj(S, z0, t_end, h=0.01, nmax=1500, on_sphere=False)` — 
- `g_theta(S, th)` — 
- `f_theta(S, th)` — 
- `inf_roots(S, tol=1e-09)` — 
- `chart_X(S, y, z)` — 
- `chart_Y(S, x, z)` — 
- `chart_sys(S, which='X')` — 定理 11.2 的右邊（取 − 號）當成多項式系統 (y, z) 或 (x, z) -> Sys（畫圖用）。
- `inf_points(S)` — 
- `great_line(p, v, n=400)` — 過 p、方向 v 的直線 → 圓盤上的弧（t 用 tan 均勻取，端點落在單位圓）。
- `line_L1(n=400)` — 
- `hemi_runs(nlat=4, nlon=12, n=61)` — 
- `ex1_orbits()` — 例 11.1 的圓盤軌跡：a = dict(lines=[y=2x, y=−x/2], arcs=[…])、b = 一條由原點旋出去的螺線（(N,3) 球面點，給 Curve3D；圓盤取前兩欄）。
- `div_loop(S, c, ray=RAY_Y, n=4000)` — 
- `hprime(S, c, ray=RAY_Y, dc=1e-05)` — 
- `ex2_cycles()` — 
- `ex2_arcs()` — 
- `kap_sys(l1, l2, l3, l4, l5, l6)` — 
- `quad3(cs=(0.1, 0.2, 0.3))` — 
- `quad3_sys()` — 
- `quad3_d(cs)` — 
- `quad3_cycles()` — 
- `bautin_etas()` — 用 D10.focal 算二次系統的前三個焦點量；ẋ = y + P、ẏ = −x + Q 是 Kapteyn 形式做 y → −y。
- `lyap_V(x, y, a2)` — 
- `lyap_dV(x, y, a1, a2, a3)` — 
- `x_book(a1, a3)` — 
- `x_fix(a1, a3)` — 
- `thm4_tangent(a1, a2, a3)` — 與 x = ±x1 相切的等高線：最大寬度發生在 y0 = a2 x1²。
- `thm4_cycle(a1, a2, a3)` — 
- `arcs4(S, c, x0, a1, a3, n=20000)` — 
- `div_accum(a1, a2, a3)` — 環上累加的 ∫div dt：dict(pts (720,2)（等時間）, I (720,) 由 0 累加到 ∮div, t)。給 Readout／flow_dots（同一條 k 公式）。
- `div_runs(a1, a2, a3)` — 
- `rel_cycle(mu, n=400)` — 
- `jordan(n=400)` — 閉曲線 J：右支（x 由 2/√3 到 1/√3，y = F）、下面的水平線到 x = −2/√3、左支、上面的水平線。起點在 (2/√3, F(2/√3))。
- `haus(P, Q)` — 
- `T_lead(mu)` — 
- `relax_family(mus=REL_MU, n=400)` — 
- `annulus(mu=20.0, h=0.12, d1=0.08, n=240)` — 圖 11.14：右半平面的外、內邊界（1→5、6→10），再用 (x, y) → (−x, −y) 補左半。回傳閉折線 outer、inner（都順時針）。
- `Hhat_formula(m, n)` — 
- `hat_cells(mmax=9, nmax=9)` — 
- `u_of(m)` — 
- `mel_lien(r, a)` — ẋ = y − εF(x)，ẏ = −x，x = r cos t：∮xF dt / (π r²) = Σ_{k 奇} a_k c_k r^{k−1}，c_k = 2·(k!!/(k+1)!!)。
- `mel_roots(a)` — 
- `ex10_cycles(a1, a3, a5, eps=1.0, cmax=4.0)` — 
- `ex10_gap(a3, eps=1.0)` — 
- `ex10_thresh(eps=1.0)` — 
- `config_fig(kind)` — 
- `card_values(*parts)` — 
- `check()` — 

## `combkit.ds_image`

ds_image.py —— Lynch《Dynamical Systems with Applications using Python》第 18 章「Image Processing with Python」（場景別名 D18）

常數：`_IMG`、`BOOK_P`、`EX1_P`、`EX2_P`、`EX_MAPS`、`ROBERTS`、`SOBEL`、`_CARD`、`_PARTS`

- `face()` — scipy.misc.face()：(768, 1024, 3) uint8（書上圖 18.2(a) 的浣熊）。
- `camera()` — skimage.data.camera()：(512, 512) uint8（CC0；代替 lena.jpg）。
- `hubble()` — skimage.data.hubble_deep_field()：(872, 1000, 3) uint8（NASA，public domain；代替 Microbes.png）。
- `downsample(A, f)` — f×f 區塊平均（裁掉除不盡的邊）。
- `nearest(A, size)` — 最近鄰放大成 size×size（size 是 A 邊長的整數倍）。
- `prog18a(p=BOOK_P, loops=8)` — Program 18a 照抄（for k in range(1, 9)：8 圈；M.tolist() 的結果沒用到）。
- `lattice(P, levels)` — P ⊗ P ⊗ … ⊗ P（levels 個）。
- `lattice_entry(P, i, j, levels)` — 不建矩陣：第 t 層（由粗到細）用 P[i 的第 t 位, j 的第 t 位]（s 進位，s = P 的邊長）。
- `book_gray(M, gamma=0.2)` — Program 18a 畫面上的灰階：M^γ 再線性拉到 0–1（imshow 的自動範圍）。
- `motif_tau(q, P)` — τ(q) = ln Σ p^q / ln s（s = 母圖邊長，每格縮成 1/s；第 17 章 (17.3)）。
- `motif_alpha(q, P)` — α = −τ′(q)、f = qα + τ -> (α, f)。
- `motif_ends(P)` — (α_min, α_max) = (−ln p_max/ln s, −ln p_min/ln s)。
- `prog18b(img, threshold=180)` — Program 18b 照抄（逐像素）。-> (個數, 0/1 陣列)。注意書上 width, height, _ = face.shape 其實是 (高, 寬)。
- `white_mask(img, th=180, strict=True)` — 
- `green_mask(img, margin=0)` — 
- `prog18c(img, thr=80)` — Program 18c 照抄（逐像素 pixel[0] > thr；沒有 rgb2gray）。canny 那行照書寫會 ValueError（skimage 0.19.3），記下訊息。
- `label_bfs(binary, conn=4)` — 自己寫的連通區塊標號（廣度優先；列優先掃描的順序和 ndimage.label 相同）。
- `cluster_stats(labels, n)` — 面積、重心（列, 行）、面積由大到小的順序。
- `canny_edges(binary, sigma=2)` — 
- `dft_matrix(N)` — 
- `dft_book(x)` — 定義 3 照字面：X_k = Σ_{n=1}^{N} x_n ω_N^{(n−1)(k−1)}（雙重迴圈）。
- `idft_book(X)` — 
- `fft_r2(x)` — Cooley–Tukey radix-2（遞迴，N = 2^m）-> (X, 複數乘法次數)。每一層 N/2 個蝴蝶，每個一次乘法。
- `dft_mults(N)` — 
- `fft_mults(N)` — 
- `ft_numeric(f, omega, T=10.0, n=20001)` — 定義 1：∫ f(t) e^{−2πiωt} dt 的數值積分（[−T, T]，梯形）。
- `prog18d(seed=18, Ns=1000, Fs=800, noise=0.5, fix_t=False)` — Program 18d 照抄（雜訊用固定 seed；fix_t=True：t = arange(Ns)·T）。
- `tone_amp(f0, amp, k, Ns, dt)` — A sin(2π f0 n dt) 在第 k 格的 2/N·|X_k|（閉式）：sin = (e^{iθn} − e^{−iθn})/(2i)，Σ e^{iφn} = (1 − e^{iNφ})/(1 − e^{iφ})。
- `peak(xf, A, f0, w=5.0)` — 
- `scallop(delta)` — 
- `map181(beta, n=50000, alpha=1.0, X0=None)` — 
- `prog18e(beta, n=50000)` — Program 18e 照抄（a = 1；X = X + [xn] 的串列；f = linspace(−1, 1, n)、log(|fft(X)²|)）。
- `spectrum(X)` — 正確的單邊功率譜：ν = k/n（每步幾圈），k = 1…n/2（不含直流）-> (ν, ln P)。
- `book_f_to_nu(f)` — 
- `rotation_number(X, Y)` — 繞重心每步轉幾圈（準週期的封閉曲線；不用 FFT 的第二法）。
- `fold(v)` — 頻率折回 [0, 1/2]（實數訊號的 ν 與 1 − ν、−ν 看起來一樣）。
- `lyap181(beta, n=50000, burn=1000, alpha=1.0)` — 
- `lyap181_fd(beta, n=50000, burn=1000, d0=1e-09, alpha=1.0)` — 
- `period_of(X, tol=1e-09, pmax=60)` — 
- `ex_orbit(name, n=10000)` — 
- `ex_lyap(name, n=10000, burn=0)` — 
- `neuro_fixed18()` — 習題 18.8 的參數：不動點（fsolve）與特徵值（模由大到小）。
- `acf(X, k)` — 
- `fft_image(G)` — 
- `log_mag(F)` — 
- `radius_grid(N)` — 
- `lowpass(G, r, kind='ideal')` — 
- `highpass(G, r)` — 
- `overshoot(r, N=512, kind='ideal')` — 
- `kernel_minmax(r, N=512, kind='ideal')` — 
- `gauss2d(x, y, sigma)` — 
- `edges_own(G, kind='sobel')` — 自己做：√((a² + b²)/2)，a、b 是兩個核的卷積（Roberts：convolve；Sobel：reflect 邊界）。skimage 0.19.3 的 roberts／sobel 也是除以 √2。
- `card_values(part=None)` — 
- `card18(part)` — 
- `check18()` — 
- `check()` — 

## `combkit.ds_lcbif`

ds_lcbif.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 10 章 Local and Global Bifurcations 的數學（別名 D10）

常數：`CACHE`、`TAU`、`_MEMO`、`RAY_Y`、`RAY_X_CW`、`RAY_X_CCW`、`TOY`、`ORDERS`、`_TOK`、`XYZ`、`XY`、`EX4_F`、`EX4_I`、`EX4_II`、`EX5`、`CIRCLE_LINE`、`EX6`、`EXER3`、`EX7_NAMES`、`EX2_MONS`、`EX9_A`、`LOBE_G`、`FIG101`、`_CARD`、`_PARTS`

- **class `Sys`** — 多項式向量場。
  - `.fs(x, y)` — 
  - `.f(p)` — 
  - `.jac(z, h=1e-06)` — 
  - `.trace(z)` — 
  - `.det(z)` — 
- `lienard(a, b=None)` — 
- `sys1010(C)` — 
- `ex10(lam)` — 
- `exer8()` — 
- `exer10(lam, eps=0.1)` — 
- `ex8(eps)` — 
- `ex9(eps, a1, a3, a5)` — 
- **class `Ray`** — 截面：過 p、方向 u 的射線；軌跡要沿 n 的方向穿過。n 只決定方向，不必和 u 垂直以外的條件。
  - `.point(c)` — 
  - `.rev()` — 
- `ret(S, c, ray=RAY_Y, h=0.002, tmax=300.0, big=50.0)` — 
- `disp(S, cs, ray=RAY_Y, h=0.002, tmax=300.0, big=50.0)` — 
- `zeros(S, cs, ray=RAY_Y, h=0.002, tmax=300.0, big=50.0)` — 
- `traj(S, z0, t_end, h=0.002, nmax=2000, big=50.0)` — 
- `cycle(S, c, ray=RAY_Y, h=0.001, n=720)` — 
- `stable_cycle(S, ray, c0=0.05, h=0.001, tmax=200.0, nmax=20000, tol=1e-11)` — 穩定環：從環內的 c0 一直迭代返回映射到收斂（同宿環附近收縮極強，brentq 的格子會漏掉）。回傳 c。
- `resample(pts, n=256)` — 閉曲線依弧長取 n 點（首尾不重複）；pts 的第一點當 s = 0。
- `toy_rdot(r, L0, L1, L2)` — 
- `toy_d(cs, L0, L1, L2, n=64)` — 
- `toy_cycles(L0, L1, L2)` — 
- `toy_sys(L0, L1, L2)` — 
- `stage(t)` — 
- `focal(P, Q, R, N)` — 
- `lien_PQ(Fc, gc)` — 
- `lemma1()` — 
- `sort_monomials(mons, order='lex')` — 
- `parse(s, names)` — 把 "x^2 + y - 1/2*z" 變成 {指數: Fraction}；names 是變數順序。
- `lead(p, order='lex')` — 
- `divide(f, G, order='lex')` — 書上 p. 255：最小的 i 使 LT(p_i) 整除 p 的某一項；該項取最大的；一直到沒有項可以除。
- `s_poly(f, g, order='lex')` — 
- `buchberger(F, order='lex')` — 
- `terms_tex(p, names, order='lex')` — 
- `tex_poly(p, names, order='lex')` — 
- `M_ex8(r)` — 
- `dM_ex8(r)` — 
- `M_ex9(r, a1, a3, a5)` — 
- `M_exer9(r, a1, a2, a3)` — 習題 10.9：ẋ = y − ε(a1 x + a2 x² + a3 x³)、ẏ = −x。f = (y, −x)，g = (−F, 0)，f∧g = −x·F；γ = (r cos t, −r sin t)。a2 那一項積分為 0。
- `M_num(f, g, gamma, T, div=None, limit=400)` — 定義 10.13：∫₀^T exp(−∫₀^t ∇·f ds) f∧g dt。f、g、gamma 是函式；div 給 ∇·f(γ(s))（None＝0）。
- `budget(r, t)` — 
- `R_in(h)` — 
- `R_out(h)` — 
- `R_min()` — 
- `H_duff(x, y)` — 
- `exer10_table(lams=(-1.0, -0.98, -0.95, -0.9, -0.85, -0.82, -0.8, -0.79, -0.78, -0.77, -0.76, -0.75, -0.74, -0.7, -0.6, -0.5), eps=0.1)` — 
- `sad1010(C)` — 
- `C_star()` — 
- `cycle_C0()` — 
- `lam0()` — 
- `family1010(m=31, n=256)` — C 由 0 到 C*：穩定環一條一條（最後一條貼著鞍點）。
- `family_ex10(m=31, n=256)` — λ 由 −0.995 到 λ0：穩定環由焦點長大到撞上鞍點。
- `exer8_loop(n=400)` — 
- `I_om(om=OM0)` — 
- `Gamma_c(k=K0, om=OM0)` — 
- `M_duffing(t0, G, k=K0, om=OM0)` — 
- `Gamma_c_quad(k=K0, om=OM0)` — 第二法：直接積分 ∫y₀²dt、∫y₀ sin ωt dt。
- `gap_k(G, k=K0, om=OM0, dmax=0.002, nsub=200, s_win=(0.3, 2.2), L_s=7.0)` — 
- `tangency_table(ks=(0.3, 0.15, 0.075, 0.0375))` — 
- `f_at_peak(om=OM0)` — Melnikov 的最大值在 ωt₀ = π/2：同宿軌道上 t = t₀ 那一點的 |f|。
- `lobes(G, L=6.0)` — 右支 W^U、W^S（畫圖用）。
- `lobe_frames(Gs=LOBE_G, n=800, L=6.0)` — 
- `fig101_cycles(a1=0.02, b3=2.0)` — 
- `center_orbits()` — 
- `prog10f(C, t_end=60.0, n=2000)` — 
- `manifold_arcs(S, z, t_end=14.0, eps=0.0001, n=900)` — 
- `exer10_cycles(lam, eps=0.1)` — 
- `ex6_sys()` — 
- `fig101_sys(a1=0.01, b3=0.0)` — 
- `card_values(*parts)` — 
- `verify_book_text()` — 書上文字還在 md 裡（確認我們引用的錯誤）；md 不存在（combkit 副本）就略過。
- `check()` — 

## `combkit.ds_limit`

ds_limit.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 5 章 Limit Cycles 的數學

常數：`TOL`、`FHN_BOOK`、`FHN_START`、`LIENARD_A`、`_LIEN_C`、`EX1_P`、`EX1_Q`、`EX2_RECT`、`EX2_C`、`EX6_BOOK`、`EX6_FIX`、`_CYCLE_CACHE`、`LIENARD_SEEDS`、`LIENARD_GAPS`、`_LIEN`、`INDEX_FIELDS`、`INDEX_ZH`、`_CARD`、`_PARTS`

- `rayleigh(eps=1.0)` — 
- `vdp(eps=1.0)` — 
- `vdp_printed(eps=0.01)` — 式 (5.13) 照書上印的符號（書上錯誤 1）：ẍ + x = ε(x² − 1)ẋ。
- `fhn(gamma=2.54, theta=0.14, omega=0.112, eps=0.01)` — 
- `fhn_nullclines(m, u)` — 
- `lienard_f(x)` — 例 5.4 的阻尼 f(x) = a₂x² + … + a₁₄x¹⁴（Horner）。
- `lienard14()` — 
- `rdot_ex1(r)` — 
- `rdot_semi(r)` — 
- `rdot_slope(rdot, r, h=1e-06)` — 
- `polar_cycles()` — 
- `semistable()` — 
- `ex2()` — 
- `ex2_poly(x)` — 
- `ex2_poly_min()` — p′ = −8x + 2048x⁷ = 0 ⇒ x⁶ = 1/256 ⇒ x = 2^{−4/3}；最小值 1 − 3·2^{−8/3}。
- `ex2_sides(n=401)` — 
- `ex2_V(x, y)` — 
- `ex2_Vdot(x, y)` — V̇ = ∂V/∂x ẋ + ∂V/∂y ẏ = 4x² + 3y² − 80x⁴ + 8x³y + 2xy³ − 4y⁴。
- `ex2_ellipse(c=EX2_C, n=240)` — 
- `ex3()` — 
- `ex3_rdot(r, th)` — 
- `ex3_div_ellipse(n=240)` — div X = 0 的橢圓 4x² + 6y² = 1（在極限環裡面）：內部 div X > 0、外部 < 0。
- `ex5(k)` — 
- `ex6()` — 
- `ex6_div(x, y, m_, n_)` — div(ψX)，ψ = x^m y^n（x、y > 0）的正確公式（第一個係數是 m+2n+3，書上印 m+2n+2）。
- `exer1()` — 
- `orbit(m, z0, t_end, n=2000, rtol=1e-09, atol=1e-11, method='LSODA', t_eval=None)` — (t, X)：X 是 (N,2)。stiff 系統（vdp ε=5、FHN、Liénard）都安全。t_end < 0 往回積。
- `cycle_stats(m, z0, t_settle=300.0, t_more=None, col=0, n_cycle=1600)` — 穩定化之後的週期（截面事件法 vs FFT）、範圍與一整圈的點列。
- `first_return(m, x0, sign=1, t_max=400.0, ybound=40.0, rtol=1e-09, atol=1e-11, method='LSODA')` — 從 (x0, 0)（x0 > 0）出發，順時針繞一圈回到正 x 軸（sign = −1：反向時間）-> (x1, T)；逃走或超時回傳 (None, None)。
- `floquet_exponent(m, pts, T)` — 沿一圈的 ∮ div X dt（pts 是等時間間隔的一圈，首尾相接）：< 0 穩定、> 0 不穩定（特徵乘數 = e^{這個值}）。
- `find_cycles_lienard()` — 穩定環：正向回返映射迭代；不穩定環：反向回返映射迭代（反向時它們才是吸引的）。
- `div(m, p, h=1e-05)` — 
- `weighted_div(m, psi, p, h=1e-05)` — 
- `angles_along(F, curve)` — 沿 curve 的向量方向角，累加（去 2π 跳躍）、由 0 起算。curve 要夠密（相鄰點的方向差 < π）。
- `index_along(F, curve)` — 
- `circle(c=(0.0, 0.0), r=1.0, n=720)` — 
- `closed_flux(m, pts)` — ∮ P dy − Q dx（梯形）；pts 首尾相接。
- `div_area(m, pts, nr=400, nth=720)` — ∬ div X（區域對原點星形，邊界 pts）-> (total, pos, neg)；極座標中點法，散度用中心差分。
- `ex7_terms(t)` — 
- `ex7_approx(t, eps=0.3, order=2)` — 
- `ex7_exact(t, eps=0.3)` — 
- `duffing_x0(t)` — 
- `duffing_x1(t)` — 
- `duffing_xP(t, eps=0.01)` — 
- `duffing_tau(t, eps=0.01)` — 
- `duffing_xLP(t, eps=0.01)` — 
- `duffing_period_lp(eps=0.01)` — 
- `duffing_numeric(t, eps=0.01, x0=1.0)` — 
- `ex10_resonance(a, w1)` — x₀ = a cos τ 代入 O(ε) 的右邊 (1 − x₀²)x₀′ − 2ω₁x₀″：sin τ、cos τ 的係數。
- `R_slow(tau1, a)` — 
- `Rdot(R)` — 
- `vdp_ms(t, eps=0.01, a=1.0)` — 
- `vdp_numeric(t, eps=0.01, a=1.0)` — (x, ẋ)（(N,) 兩條）：ẍ + x = ε(1 − x²)ẋ，x(0) = a、ẋ(0) = 0，t 是等距的取樣點（t[0] = 0）。
- `ms_cross(level, a=0.1, eps=0.05)` — 公式 R(εt) = level 的時刻：t = ln[(4/a² − 1)/(4/level² − 1)]/ε。
- `amp_cross(t, X, level)` — 振幅 √(x² + ẋ²) 第一次超過 level 的時刻（線性內插）。
- `card_values(*parts)` — 
- `verify_book_text(md_dir=None)` — 書上錯誤的原文核對（找不到 md 就回傳 None）。
- `check()` — 

## `combkit.ds_maps`

ds_maps.py —— Lynch《Dynamical Systems with Applications using Python》離散動力系統（第 13、14、15、17 章共用；別名 D13）

常數：`PHI`、`BIRD`、`HUMAN`、`BEETLE`、`HUMAN5`、`FISH`、`INSECT`、`FISH9`、`KINDS`、`BLOOD`、`DAY`、`IKEDA`、`NEURO`、`INFL`、`_FEIG`、`_C14`、`_CARD14`、`BOX_J`、`BOX_M`、`FIG15_1`、`FIG15_2`、`COEF_Z3`、`COEF_EX10`、`ROOTS_Z3`、`ESC_MODES`、`MINI_C`、`_CARD15`、`_C15`、`MOTIFS`、`CANTOR_KEEP`、`SIER_V`、`FERN_BOOK`、`FERN_STD`、`FERN_P`、`TABLE171`、`TABLE172`、`FIG1717`、`EX4`、`EX7`、`EX8`、`EX9`、`DIM_ROWS`、`_CARD17`、`_C17`

- `iterate(f, x0, n)` — 
- `rec1(m, c, x0, n)` — 
- `rec1_closed(m, c, x0, n)` — 定理 1：m ≠ 1 時 m^n x0 + (m^n − 1)/(m − 1) c；m = 1 時 x0 + nc。
- `rec1_fixed(m, c)` — 
- `rec2(p, q, x0, x1, n, g=None)` — 
- `char2(a, b, c)` — 
- `solve2(a, b, c, x0, x1)` — 定理 2。解 a x_{n+2} = b x_{n+1} + c x_n。
- `fib(n)` — 
- `binet(n)` — 
- `income(alpha, beta, G, I0, I1, n)` — 例 13.3 的假設直接走：回傳 [I_0, …, I_n]。
- `forced3(n)` — x_{n+2} = x_{n+1} + 2x_n − e^n，x_0 = 2、x_1 = 3 的正確解。
- `book_forced3(n)` — 解答 13.2(e)(iii) 印的式子：等於齊次解＋e^n·h(n)，h 解 f = 1、h(0) = h(1) = 0：把 e^n 當常數了。
- `leslie(b, c)` — 
- `leslie_frac(b, c)` — 
- `pop_run(L, X0, K)` — 
- `pop_exact(L, X0, K)` — 
- `shares(X)` — 
- `leslie_poly(b, c)` — 
- `poly_eval(coef, x)` — 
- `euler_p(b, c, lam)` — 
- `net_rate(b, c)` — 
- `dominant(M)` — 
- `power_lam(M, X0=None, steps=4000)` — 
- `stable_vec(b, c, lam)` — 
- `positive_root(b, c, tol=1e-13)` — 
- `cycle_gcd(b, c=None)` — 
- `harvest(L, d)` — 
- `sustain_lhs(b, c, d)` — 式 (13.7) 的正確左邊（等於 1 − det(I − M)）。Fraction 進、Fraction 出。
- `sustain_printed(b, c, d)` — 書上 p. 339 印的左邊：b_2 項是 (1−d_1)、最後一項是 (1−d_1)…(1−d_n)；中間的項是對的。n ≥ 4 才看得到最後一項的差別。
- `sustain_vec(b, c, d)` — 
- `policy_d(b, c, kind)` — 解 (13.7)。kind = "uniform"：d = 1 − 1/λ1（Fraction 算不出時用浮點）；kind = i（1 起）：只捕第 i 類 -> d（list）或 None。
- `catch(L, d, X)` — 
- `run_policy(L, d, X0, K)` — 
- `card_values(part=None)` — 每幕要的數字。part=None 回傳第 13 章全部；第 14 章的 part 見 _CARD14（一次只算一個 part，算完記住）。
- `check13()` — 
- `orbit1(kind, p, x0, n, skip=0, q=0.0)` — 一維映射的軌道 [x_skip, …, x_{skip+n}]（長度 n+1，等間隔的迭代次數）。
- `bif_points(kind, ps, x0=0.1, skip=500, keep=50, q=0.0)` — 分岔圖：每個參數都從 x0 重新開始（書上的 first iterative method），丟 skip、留 keep -> (P, X) 扁平陣列。
- `lyap1(kind, p, x0=0.1, n=50000, skip=0, q=0.0)` — 切線法（定義 14.3）：丟 skip 步後 n 步的 ln|f'(x_i)| 平均。
- `lyap1_fd(kind, p, x0=0.1, n=2000000, skip=1000, q=0.0, d0=1e-09, every=5)` — 有限差分（第二法）：兩條軌道每 every 步量距離、拉回 d0。
- `lyap_curve(mus, x0=0.1, n=20000, skip=1000, kind='logistic', q=0.0)` — 
- `period_of(o, tol=1e-06, nmax=64)` — o 是一維序列（已過暫態）：最小週期；nmax 內不週期回傳 0。
- `tent(x, mu=2)` — 式 (14.1)。Fraction 進就是精確的；x < 1/2 用比較，不轉浮點。
- `tent_orbit(x0, mu, n)` — 
- `tent_cycle(x0, mu, nmax=100000)` — 精確迭代：回傳 (前段長度, 週期)；nmax 內沒有重複回傳 (None, None)。
- `tent_kinks(mu, N)` — T^N 的折點：-> (xs, ys) 都是 Fraction 串列（含 0、1），相鄰兩點之間 T^N 是直線。
- `tent_fixed(mu, N)` — T^N(x) = x 的全部解（Fraction，由小到大）；μ = 1 那種整段不動的情形不用這支。
- `tent_period(mu, N)` — 最小週期恰為 N 的點（Fraction，由小到大）。
- `prime_count(N)` — μ = 2 帳篷、μ = 4 logistic：最小週期恰為 N 的點數（書上的遞迴：2^N 減去真因數的個數；第二法 moebius_count）。
- `moebius_count(N)` — 
- `float_collapse(x0, mu=2.0, nmax=5000)` — 浮點迭代第幾步變成 0（二進位左移，53 位用完）；沒有回傳 None。
- `prog14a(x0, n)` — Program 14a 的分支（x < 1/2、x > 1/2；x = 1/2 兩支都不走）照原樣 -> list[Fraction]。
- `tent_bands(mu)` — 吸引區間的端點：c1 = μ/2、c2 = T(c1)、c3、c4；1 < μ < √2 時兩段 [c2, c4]、[c3, c1]；√2 ≤ μ ≤ 2 時一段 [c2, c1]（非書上）。
- `fold_frames(K=4, n=1200, per=12)` — 拉開、摺回的點列（FoldBar 用）：u 在 [0,1) 均勻 n 點；第 k 步先拉長成 2 倍、再以 x = 1 為軸把右半翻過來 -> (F, n, 2)，F = K·per + 1，座標 x ∈ [0,2]、y ≥ 0。
- `logistic(x, mu)` — 
- `log_cycle2(mu)` — 式 (14.4) 之後的兩個週期 2 點 (x_{2,1}, x_{2,2})（x_{2,1} 大）；μ < 3 回傳 None。
- `mult_fix(mu)` — x_{1,2} 的倍率 2 − μ。
- `mult_2(mu)` — 週期 2 的倍率 (f²)′ = 4 + 2μ − μ²（非書上的閉式；第二法 cycle_mult）。
- `cycle_mult(kind, p, x0, per, skip=200000, q=0.0)` — 穩定週期 per 的倍率：先迭代到軌道上，再連乘 f′。
- `log_path(n=60)` — logistic 的倍率路徑 -> dict(mu, mult)：μ 從 1 走到 b3，依序是 x_{1,2}、週期 2、週期 4 的倍率；每次出 −1 就換下一條軌道（從 +1 開始）。
- `feig_bk(kmax=8)` — b_1, b_2, …, b_kmax（週期 2^{k−1} 失穩）：牛頓法同時解 f^n(x) = x、(f^n)′(x) = −1，50 位 -> list[mpf]。
- `feig_sk(kmax=12)` — 
- `ratios(seq)` — (a_k − a_{k−1})/(a_{k+1} − a_k) -> list[float]；第 1 個是 (a_2 − a_1)/(a_3 − a_2)。
- `feig_limit(seq)` — Aitken 外插：序列的極限。
- `period3(target=1)` — 週期 3 的 μ：(f³)′ = target 的解（target = 1：切分岔，窗的開始 1 + √8；−1：窗裡的倍週期；0：超穩定）-> (μ, x)。
- `intermit(mu, x0=0.2, n=4000000, skip=1000, tol=0.01)` — 間歇性的統計：|f³(x) − x| < tol 算層流 -> dict(lam 平均層流長度, burst 平均爆發長度, frac 層流占的比例, n_lam)。
- `intermit_series(mu, x0=0.2, n=240, skip=100, tol=0.01)` — -> dict(x (n+1,)、spans list[(n0, n1)] 爆發的區段)。n 是迭代次數（等間隔）。
- `gauss(x, alpha, beta)` — 
- `gauss_fixed(alpha, beta)` — G(x) = x 的全部實根（由小到大）。
- `gauss_slope(x, alpha)` — 
- `gauss_pd(alpha)` — x 上的主枝（最右邊的不動點）倍率等於 −1 的兩個 β：2αx e^{−αx²} = 1 的兩根 -> (β_1, β_2)（α > e/2 才有）。
- `gauss_path(alpha, betas)` — 主枝的倍率 (N,2)（兩欄相同），給 MultiplierDisk.track；betas 等間隔。
- `blood(c, a)` — 式 (14.6)。
- `blood_fixed(a)` — 不動點與倍率 -> list[(c, f′(c))]（含 c = 0）。
- `day_fixed(B)` — 式 (14.7) 非零的不動點與倍率 -> (k, F′(k))（第二法：直接迭代只對穩定的成立）。
- `neuro_f(p)` — 式 (14.10)，參數 NEURO。
- `neuro_fixed()` — 一維化：y = θ2 + w21 σ(x) 代入，h(x) = 0 的全部根；-> list[(x, y)]。
- `neuro_eig(p)` — 
- `ikeda(E, A=1.0, B=0.9, C=6.0, phi=0.4)` — 式 (14.8)（複數）。
- `ikeda_inv(E, A=1.0, B=0.9, C=6.0, phi=0.4)` — 習題 14.9(c) 的反映射。
- `ikeda_orbit(n=20000, skip=1000, z0=(0.1, 0.1))` — -> (out (n+1,2), h1, h2)：QR 的兩個 Lyapunov 指數（和應等於 2 ln B）。參數 IKEDA（非書上）。
- `infl_map(U, I, b, c=0.18, m=2.0, beta1=-2.5, beta2=20.0)` — 
- `infl_fixed(beta1=-2.5, beta2=20.0, m=2.0)` — 
- `infl_eig(b, c=0.18)` — 習題 14.10 的閉式 1 − 5b/4 ± √(25b² − 40bc)/4 -> (λ1, λ2)。
- `henon_orbit(alpha, beta, x0=0.1, y0=0.0, n=10000, skip=0)` — (n+1, 2)；逃到無窮就回傳全 nan。
- `henon_fixed(alpha, beta)` — (x_-, y_-), (x_+, y_+)（p. 372）。
- `henon_J(alpha, beta, x)` — 
- `henon_eig(alpha, beta, x)` — −αx ± √(α²x² + β)（解答 14.8(a)）-> (λ1, λ2)，λ1 較大。
- `henon_a1(beta)` — 週期 1 → 2 的 α：3(1 − β)²/4（習題 14.8(a)）。
- `henon_a2(beta)` — 週期 2 → 4 的 α：5(1 − β)²/4 + β（非書上）。
- `henon_cycle2(alpha, beta)` — 週期 2 的兩個 x：((1 − β) ± √(4α − 3(1 − β)²))/(2α)（非書上）。
- `henon_qr(alpha, beta, x0=0.1, y0=0.0, n=2000000, skip=1000)` — QR 法 -> (h1, h2)；h1 + h2 = ln|β|。
- `henon_fd(alpha, beta, x0=0.1, y0=0.0, n=2000000, skip=1000, d0=1e-09, every=5)` — 有限差分的最大指數（第二法）。
- `prog14e(steps=490)` — Program 14e 照原樣（i 從 0 起，除以最後一個 i）-> (h1, h2)。
- `henon_square(alpha=1.2, beta=0.4, k=2, n=801)` — 邊長 2 的正方形邊界 -> frames (k+1, 4n, 2)：第 j 幀是迭代 j 次（給 FrameCurve）；閉合。
- `polygon_area(q)` — 
- `ex7_map(x, y)` — 習題 14.7（用 Fraction 就是精確的）。
- `ex7_inv(x, y)` — 
- `ex7_cycle()` — 更正版：週期 2 的兩點 (x, 0.1 − x)，x = u/2，5u² − u − 1 = 0；-> ((x1, y1), (x2, y2))。
- `henon_bif_points(alphas, beta=0.4, x0=0.1, y0=0.0, skip=2000, keep=64)` — Hénon 的分岔圖（習題 14.8(b)）-> (P, X)，逃走的欄位略過。
- `card14(part)` — 第 14 章的畫面數字（算一次就記住）。
- `check14()` — 第 14 章：每個例子、表、解答、書上錯誤都重算；第二法寫在各段。
- `fc(z, c)` — 
- `fix_points(c)` — (z_{1,1}, z_{1,2}) = (1 ± √(1−4c))/2，主值根號（Re √ ≥ 0），所以 Re z_{1,1} ≥ 1/2：z_{1,1} 的倍率 |2z_{1,1}| ≥ 1，永遠不是吸引的。
- `fix_mult(c)` — 
- `stable_mult(c)` — 較小的那個倍率 1 − √(1−4c)（＝2z_{1,2}）。|·| < 1 ⇔ c 在心臟線內。
- `c_of_mu(mu)` — 倍率 μ 的不動點 z = μ/2 對應的 c = μ/2 − μ²/4（式 15.6）。同一條公式把 logistic 的 μ 換成 c。
- `in_cardioid(c)` — 
- `in_cardioid_q(x, y)` — 第二法：q(q + x − ¼) < y²/4，q = (x − ¼)² + y²；x、y 可以是陣列。
- `cycle2(c)` — (z_{2,1}, z_{2,2}) = (−1 ± √(−3−4c))/2（式 15.8 的根）。
- `mult2(c)` — 
- `c2_of_mu(mu)` — 
- `mult3_coef(c)` — 週期 3 的倍率方程（非書上，sympy 消去法）：m² − 8(c + 2)m + 64(c³ + 2c² + c + 1) = 0 -> (1, b, c0)。兩根對應 z² + c 的兩條 3-週期軌道。
- `mult3(c)` — 
- `c3_of_mu(mu)` — 倍率 m 的 3-週期軌道的 c：64c³ + 128c² + (64 − 8m)c + (64 − 16m + m²) = 0 的三根。
- `p3_centers()` — 超穩定（m = 0）：c³ + 2c² + c + 1 = 0：實根（飛機）、上半、下半。
- `cardioid(n=721)` — 週期 1 區的邊界 (n,2)：c(e^{iθ})，θ 從 0 到 2π（書上的參數式）。
- `disc2(n=361)` — 
- `p3_curves(n=361)` — 三塊週期 3 區的邊界（非書上）：m = e^{iθ} 代入 c3_of_mu，逐點接續 -> [飛機, 上, 下]，各 (n,2)。
- `shape_area(P)` — 閉折線的面積（鞋帶公式）。
- `esc_time(c, z0=0j, N=200000, R=2.0)` — z_{n+1} = z_n² + c：第一個 |z_n| > R 的 n；N 步內沒有 -> −1。
- `orbit(c, z0, n)` — [z_0, …, z_n] -> complex ndarray；太大就停在 inf 之前（超過 1e150 後面補 nan）。
- `orbit_mp(c, z0, n, dps=400)` — 高精度 [z_0, …, z_n]（mpmath）；c、z0 可以是字串對 ("-0.5", "0.3")。
- `esc_mp(c, N=2000, dps=400)` — z0 = 0 的逃逸步數（高精度，第二法）；c 是字串對。
- `attract_period(c, burn=200000, tol=1e-10, pmax=64)` — c 的吸引週期（z0 = 0 跑 burn 步）-> (週期, 軌道上一點, 倍率)；逃走或沒找到 -> (0, nan, None)。
- `pi_count(eps)` — c = ¼ + ε、z0 = 0、R = 2 的逃逸步數（非書上）：N√ε → π。
- `esc_grid(mode, box=BOX_M, W=700, H=600, N=200, R=8.0, c=0j, d=2)` — 逃逸時間：mode 見 ESC_MODES -> (E, S)。E (H,W) int32：第一個 |z_n| > R 的 n，沒逃是 −1；S：平滑步數（上色用）。第 0 列是 y 的上界。
- `frac_spec(kind, box, W, H, N, R=8.0, c=0j, d=2, upto=None, coef=None)` — 一張碎形圖的完整描述（dict，可以 json）：DD.FracImage 依它算一次、存 PNG（檔名是它的雜湊），第二次直接讀檔。
- `frac_data(spec)` — frac_spec 的 dict -> (E, S)：newton 時 E 是根的編號（−1 沒收斂）、S 是步數。
- `k_components(c, n, box=BOX_J, W=900, R=2.0)` — K_n（n 步內 |z_k| ≤ R 的點）在 W×W 格點上的連通塊數（數值佐證，不是證明）。
- `book_inverse(w, c)` — 書上 15.1 節的演算法：w = z_{n+1} -> (根 1, 根 2)，根 1 的實部 ≥ 0。
- `inverse_points(c, n=2 ** 15, seed=15, z0=None)` — Program 15a 的迭代（每步隨機取一個根，從不穩定的 z_{1,1} 出發）-> (n,2)。
- `inverse_tree(c, depth)` — 從 z_{1,1} 往回走，每一層取全部的根 -> [第 0 層 (1,), 第 1 層 (2,), …, 第 depth 層 (2^depth,)]（complex）。
- `near_counts(c, P, delta=0.005, m=24, N=3000, R=4.0)` — 每個點周圍半徑 delta 的 m 個點：(n, 2) 陣列：逃走幾個、沒逃幾個。J 上的點兩邊都不是 0（K 沒有內部時第二欄可以是 0）。
- `j_coverage(c, P, W=1200, box=BOX_J, N=800)` — escape 圖上 K 的邊界像素，有多少比例被點列 P 打到（量反向迭代的疏密）。
- `periodic_points(c, per, seeds=None, steps=40)` — f^per(z) = z 在 J 附近的解（向量化牛頓法，種子是反向迭代的點）-> complex ndarray（去重後依幅角排序）。
- `qcycle_mult(c, z0, per)` — 從 z0 走 per 步的倍率 Π 2z_k。
- `prog15c(h=1000, w=1000, max_iter=50)` — 
- `prog15b(c=-0.1 + 0.65j, im_w=120, im_h=120, max_abs_z=10, max_iter=1000)` — 
- `prog15d(width=128)` — Program 15d：回傳 (步數 i, 最後的 z)；著色 (i%4·64, i%8·32, i%16·16) 只看步數，看不出是哪個根。
- `newton_map(z, coef=COEF_Z3)` — N(z) = z − p(z)/p′(z)；z 可以是陣列。
- `newton_slope(z, coef=COEF_Z3)` — N′(z) = p p″ / p′²（在單根上是 0：根是超穩定的）。
- `newton_grid(coef=COEF_Z3, box=((-1.5, 1.5), (-1.5, 1.5)), W=512, H=512, N=60, tol=1e-06)` — -> (R, T)：R (H,W) 收斂到 np.roots(coef)（依幅角排序）的第幾個根，−1 沒收斂；T 步數。
- `newton_roots(coef=COEF_Z3)` — 
- `n3_preimages(z)` — N(w) = z 的三個根（N 是 z³ − 1 的牛頓映射）：令 t = 1/w，得 t³ − 3zt + 2 = 0；t = u + z/u，u³ = −1 ± √(1 − z³)。z (…) -> (…, 3)。
- `n3_tree(depth)` — 從 z = 0（N 的極點）往回走，每層全部的根 -> [第 1 層 (3,), …, 第 depth 層 (3^depth,)]。這些點都在 J(N) 上。
- `n3_near_roots(P, delta=0.0001, m=48)` — 每個點周圍半徑 delta 的 m 個點：牛頓法走到幾個不同的根 -> (n,) int。
- `ex4_fixed()` — 習題 15.4：z = 2 + z e^{i|z|²}/10。令 θ = |z|²，則 z = 2/(1 − e^{iθ}/10)，θ = 4/|1 − e^{iθ}/10|²；右邊在 [3.31, 4.94] 內，掃描這一段的變號點 -> list[z]。
- `ex4_map(z)` — 
- `shift_fix(c)` — 習題 15.7：z² − 2z + c 的週期 1 點 (3 ± √(9−4c))/2。
- `shift_cyc(c)` — 習題 15.7：週期 2 點 (1 ± √(5−4c))/2。
- `shift_orbit(c, z0, n)` — 
- `mset_area(W=1600, H=740, N=2000)` — 上半平面數像素再乘 2 -> 面積（往大偏：沒逃的像素都算進去）。
- `card15(part)` — 第 15 章的畫面數字（算一次就記住）。
- `check15()` — 第 15 章：每個數字、書上錯誤都重算；第二法寫在各段（ref\md\ch15_formulas.md §5）。
- `cantor_intervals(k, keep='cantor')` — 第 k 階留下的區間 [(a, b), …]（Fraction，由左到右）；keep 是 CANTOR_KEEP 的鍵或 ((a,b), …)（[0,1] 裡留下的子區間）。
- `ternary_book(x, n)` — p. 435 的演算法（分子乘 3，≥ 分母就減掉、記下商）：x 是真分數 Fraction -> (前 n 位數字, 每一步乘 3 之後的分子)。
- `ternary_period(x)` — 有理數的三進位展開 -> (前段, 循環節)（數字串列）；有限小數的循環節是 [0]。
- `in_cantor(x, keep='cantor')` — 精確判斷有理數 x 在不在極限集合裡：沿反函數走（每一步落在哪一段就放大回 [0,1]），走到重複就是在裡面；落在縫裡就不在。
- `cantor_fn(x)` — Cantor 函數（三進位只有 0、2 的數 -> 把 2 換成 1 讀成二進位）：x 在 Cantor 集裡的有理數 -> Fraction（非書上）。
- `ex6_sets(n)` — 習題 17.6：f(x) = 1 − 4x（x ≤ 1/2）、4x − 3（x > 1/2）；S_n = 走 n 步都還在 [0,1] 的點（Fraction 區間，由左到右）。
- `ex6_f(x)` — 
- `motif_curve(k, motif='koch', z0=0j, z1=1 + 0j)` — 第 k 階的折線（每段換成 motif）-> complex (段數^k + 1,)。motif 是 MOTIFS 的鍵或複數步（和為 1）；角度向左（逆時針）為正。
- `prog17a(k=6)` — Program 17a 照原樣（第 i 段的方向＝i 的四進位數字對應的角加起來）-> (x, y) 陣列。
- `island(k, motif='square', sides=4, inward=False)` — 單位正方形（sides=4）或邊長 1 的正三角形（sides=3）的每一邊換成第 k 階的 motif 曲線 -> 閉折線 complex（不重複起點，逆時針）。
- `shoelace(z)` — 閉折線的有號面積（逆時針為正）。
- `winding(z, X, Y, chunk=200000)` — 閉折線 z 在點 (X, Y)（同形陣列）的繞數（射線往右）-> int 陣列。
- `lattice_cells(k, box=(-1.0, 2.0))` — 邊長 3^{-k} 的格子中心 (X, Y)（Koch 方形的邊都在這組格線上，所以每個格子整個在裡面或整個在外面）。
- `koch_square_area(k)` — Koch 方形第 k 階的面積（Fraction）：書上的級數 1 + 4·3^{-2} + 4·5·3^{-4} + … + 4·5^{k−1}·3^{-2k}。閉式 2 − (5/9)^k（非書上）。
- `snow_area(k)` — Koch 雪花第 k 階的面積 ÷ (√3/4)（Fraction）：1 + Σ 3·4^{j−1}/9^j。閉式 8/5 − (3/5)(4/9)^k（非書上）。
- `prog17b(iterates=50000, seed=17)` — Program 17b 照原樣（random 模組，種子 seed）-> (x, y) 陣列。起點在單位正方形裡隨機，可能不在三角形裡；全部的點都畫（沒有丟掉前幾點）。
- `ifs_points(maps, probs, n, seed=17, z0=(0.0, 0.0), skip=0)` — IFS 的混沌遊戲（定義 17.2）：maps = ((矩陣, 平移), …)，依 probs 隨機選 -> (n, 2)（丟掉前 skip 點）。
- `sier_maps(V=SIER_V)` — 混沌遊戲的三個映射 x -> (x + V_k)/2（IFS 的寫法）。
- `chaos_game(n, seed=17, z0=None, V=SIER_V)` — 混沌遊戲（三個頂點機率各 1/3）-> (n+1, 2)，第 0 點是起點（不丟暫態）。
- `sier_depth(P, m, V=SIER_V, tol=1e-09)` — 點 P (n,2) 是否在第 m 階的 3^m 個三角形裡（重心座標：λ_k ≥ 1/2 就在第 k 個角，放大 2 倍再看；第二法）-> bool (n,)。
- `sier_triangles(k, V=SIER_V)` — 挖掉中間三角形的第 k 階：(3^k, 3) complex 頂點（圖 17.8 的作法；習題 17.3）。
- `pascal(rows)` — Pascal 三角形前 rows 列（整數）。
- `carpet_squares(k)` — Sierpiński 地毯第 k 階留下的 8^k 個正方形：(x0, y0, 邊長)（Fraction；習題 17.4）。
- `ifs_norms(maps)` — 每個仿射映射的線性部分的奇異值（大的在前）與行列式 -> [(σ1, σ2, det), …]：σ1 < 1 就是壓縮（hyperbolic IFS）。
- `prog17c(num_points=60000, seed=17)` — Program 17c 照原樣（np.random.choice 選映射，300×300 的格子）-> (fern 陣列, 最小/最大的 cx, cy)。
- `sim_dim(N, l)` — 定義 17.3：D = ln N / (−ln l)。
- `moran_dim(ratios, lo=0.0, hi=10.0)` — Σ r_i^D = 1 的根（二分法；比例都相等時就是 ln N/(−ln r)；第二法，非書上）。
- `box_counts(P, inv, origin=(0.0, 0.0), unit=1.0)` — 點集 P (n,2) 的盒計數：格子邊長 l = unit/inv（inv 是 1/l 的串列），格線過 origin -> 每個 l 的非空格子數（np.array）。
- `box_cells(P, l, origin=(0.0, 0.0))` — 非空格子的左下角 (m, 2)（資料座標；畫格子用）。
- `densify(z, h)` — 折線（complex）每段補點，間距 ≤ h -> (m, 2)：讓曲線經過的格子都有點（盒計數用）。
- `loglog_fit(inv, N)` — 最小平方法：ln N 對 −ln l = ln(inv) -> (斜率, 截距, 相關係數)。
- `henon17(n=5000, skip=100, x0=0.1, y0=0.1, a=1.2, b=0.4)` — 例 17.3：x' = 1.2 + 0.4y − x²、y' = x -> (n, 2)（丟掉 skip 步）。和第 14 章 x' = 1 − αx² + y、y' = βx 共軛：(x, y) = (αX, αY/β)（非書上）。
- `sfr_attractor(A=10.0, B=0.15, n=200000, skip=1000)` — 第 16 章的 SFR 映射 E' = A + B E e^{i|E|²}（φ_L = 0）：(點 (n,2), h1, h2)（切向量＋Gram–Schmidt）。面積每步乘 B²（det J = B²）。
- `ky_dim(h1, h2)` — Kaplan–Yorke 維數 1 + h1/|h2|（h1 > 0 > h2；非書上，數值佐證）。
- `tau_c(q, p, r=1 / 3)` — 自相似測度、比例都是 r：τ(q) = ln Σ p_i^q / ln(1/r)（式 17.3 的解；例 17.4 的 ln(p1^q + p2^q)/ln 3）。q 可以是陣列。
- `tau_eq(q, p, r, lo=-200.0, hi=200.0)` — 式 (17.3)：Σ p_i^q r_i^τ = 1 的根（二分法；比例可以不等；第二法）。
- `Dq_c(q, p, r=1 / 3)` — D_q = τ(q)/(1 − q)；q = 1 時是 D_1 = Σ p ln p / Σ p ln r（資訊維數；正確的號，非書上 p. 449 的寫法）。
- `alpha_c(q, p, r=1 / 3)` — α(q) = −τ′(q) = −Σ p^q ln p / (Σ p^q · ln(1/r))；f(q) = qα + τ（式 17.6）-> (α, f)。
- `legendre(alphas, qs, taus)` — 數值 Legendre：f(α) = min_q (τ(q) + αq)（p. 450；第二法）。
- `cascade_1d(k, p)` — 多重碎形 Cantor：第 k 階 len(p)^k 段的重量（由左到右；圖 17.14 的排法 p1 在左）。
- `partition(k, p, q)` — 直接加：Z_q(3^{-k}) = Σ μ_i^q（式 17.2）；第二法對照 (p1^q + p2^q)^k。
- `binom_spectrum(k, groups, r=1 / 3)` — 書上 (α_s, f_s)（例 17.4、解答 17.8、17.9）：groups = ((p1, m1), (p2, m2))（權重, 每階幾段）。
- `spec_ends(groups, r=1 / 3)` — α_min、α_max 與端點的 f（非書上：端點的 f 是「重量最大（最小）的那幾段」自己的維數 ln m/ln(1/r)，不一定是 0）
- `multinom_count(k, n)` — 第 k 階裡 n = (n1, n2, n3, n4)（n1+…+n4 = k）那一型的段數 k!/(n1! n2! n3! n4!)（解答 17.10 寫 4!，應為 k!）。
- `cascade_2d(level, p4)` — 圖 17.17 的影像：2^level × 2^level 的測度（第 0 列在上；p4 = (左上, 右上, 左下, 右下)）。
- `coarse(M, j)` — 把 2^L × 2^L 的測度併成 2^j × 2^j 的格子（盒子的測度）。
- `chhabra(M, qs, levels)` — 式 (17.7)、(17.8)（Chhabra 等人的直接法）：在每個 levels（盒子邊長 2^{-j}）算 Σ μ_i(q) ln μ_i(q) 與 Σ μ_i(q) ln p_i，對 ln l 取斜率 -> (α (len(qs),), f)。
- `prog17d(p1=1 / 9, p2=8 / 9, k=500)` — Program 17d 照原樣（scipy.misc.comb 在新版 SciPy 已移除，改 scipy.special.comb，同一個函數）-> dict(q, tau, q1, Dq1, q2, Dq2, alpha, f)。
- `split_runs(P, nmax=2000)` — 長點列切成每段 ≤ nmax 點（相鄰兩段共用端點），給 DD.poly_lines。
- `c2xy(z)` — complex -> (n, 2)。
- `tri_dist(z, V=SIER_V)` — 點 z 到實心三角形 V 的距離（在裡面是 0）。
- `pascal_cells(rows)` — Pascal 三角形前 rows 列的奇數位置 -> (m, 2)：第 n 列第 k 個放在 (k − n/2, −n)（畫面上一格一個小方塊）。
- `local_slopes(inv, N)` — 相鄰兩個格子大小之間的斜率 ln(N_{j+1}/N_j)/ln(inv_{j+1}/inv_j)。
- `card17(part)` — 第 17 章的畫面數字（算一次就記住）。part：cantor、koch、chaos、dim、box、tau、falpha。
- `check17()` — 第 17 章：每個數字、書上錯誤都重算，第二法寫在各段（ref\md\ch17_formulas.md §5）。
- `check()` — 

## `combkit.ds_neural`

ds_neural.py —— Lynch《Dynamical Systems with Applications using Python》第 20 章「Neural Networks」（場景別名 D20）

常數：`CACHE`、`SAGE_JSON`、`_MEMO`、`_CARD`、`FIG202_A`、`LOGIC`、`BOSTON_COLS`、`W_EX3`、`W_EX4`、`W_EX5`、`MEM5`、`W5`、`_NAMES`、`DIGITS`、`DIGIT_KEYS`、`NM_CHAOS`、`NM_BIST`、`X_BOUND`、`_PARTS`

- `sig(x)` — 
- `phi_a(v)` — 
- `phi_b(v)` — 
- `phi_b_book(v)` — 
- `phi_c(v, a=FIG202_A['c'])` — 
- `phi_d(v, a=FIG202_A['d'])` — 
- `dphi_sig(v, a=1.0)` — 
- `dphi_atanh(v, a=1.0, b=1.0)` — 
- `dphi_d(v, a=FIG202_A['d'])` — 
- `perceptron(X, t, eta=1.0, epochs=50)` — Rosenblatt：y = φ_a(w·x + b)；答錯時 w ← w + η(t − y)x、b ← b + η(t − y)。依序走過資料，w0 = 0。
- `xor_infeasible()` — XOR 沒有一條直線分得開：w·x+b > 0 在 (−1,1)、(1,−1)，< 0 在 (−1,−1)、(1,1)；前兩式相加 2b > 0、後兩式相加 2b < 0，矛盾（證明）。
- `boston()` — 
- `boston_xt(cols=(5, 8, 12))` — 
- `prog20a(seed=0, epochs=10, eta=0.001)` — 照抄 Program 20a（逐筆更新，tanh）；回傳每一次更新後的 (b, w1, w2, w3)。
- `tanh_opt()` — 
- `tanh_gd(eta=1.0, n=20000)` — 第二法：批次梯度下降（同一個損失）。
- `lin_system()` — 
- `lin_gd(eta, n=40)` — 
- `boston_all()` — 
- `mlp_forward(Xb, W1, W2, out='lin')` — 
- `mlp_loss(Xb, t, W1, W2, out='lin')` — 
- `mlp_grad(Xb, t, W1, W2, out='lin')` — (20.4)：輸出層 δ_k = (y_k − t_k)φ′(v_k)；隱藏層 g_ji = Σ_k δ_k w_kj φ′(v_j) u_i（批次平均）。
- `mlp_grad_fd(Xb, t, W1, W2, out='lin', h=1e-06)` — 
- `mlp_batch(nh, seed=0, eta=0.05, epochs=2000, out='lin', tgt='std', scale=0.1)` — 
- `xor_mlp(seeds=100, eta=0.1, epochs=5000, scale=0.5)` — 2-2-1 tanh 網路學 XOR（批次、所有 seed 一起算；seed s 用 RandomState(s)）。
- `hop_a(x, g)` — 
- `hop_ainv(a, g)` — 
- `hop_int(a, g)` — 
- `hop_V(a, W, g, b=None)` — 
- `hop_V_quad(a, W, g)` — 
- `hop_rhs(W, g, b=None)` — 
- `hop_jac(W, g, z)` — 
- `hop_eq(W, g, box=3.0, seeds=13)` — 
- `ex3_c(g)` — 
- `ex4_c(g)` — 
- `hop_traj(W, g, z0, T=12.0, n=600)` — 
- `hebb(X)` — 
- `hsgn(v, x)` — 
- `energy(s, Wn=W5, N=5)` — 
- `async_run(x, order, Wn=W5, N=5)` — 
- `converge(x, order, Wn=W5, N=5, maxsweep=50)` — 
- `sync_step(x, Wn=W5)` — 
- `fixed_states(Wn=W5)` — 
- `name_of(s)` — 
- `order_outcomes(x, Wn=W5)` — 
- `prog20b(perm, x=(1, -1, -1, 1, 1))` — 照抄 Program 20b：W = XᵀX/5 − 3I/5、hsgn，**for j in range(4)**（只更新 n[0..3]）。
- `prog20b_counts(full=False)` — 
- `digits_X()` — 
- `recall81(noise=1 / 3, trials=200, seed=20)` — 
- `recall_demo(key='2', seed=3, noise=1 / 3)` — 一次回憶（非同步、隨機順序）：回傳每改一個神經元之後的狀態（states (k+1, 81)）與能量。
- `nm_step(x, y, p)` — 
- `nm_orbit(p, x0, y0, n)` — 
- `nm_jac(p, z)` — 
- `nm_jac_fd(p, z, h=1e-06)` — 
- `nm_fixed(p, lo=-25.0, hi=25.0, n=50001)` — 
- `nm_fixed_2d(p, box=((-15, 15), (-10, 10)), seeds=9)` — 
- `nm_cycle2(p, seed=0, tries=300, box=((-15, 6), (-4, 4)))` — 
- `nm_lyap(p, z0=(0.0, 2.0), n=200000, burn=1000)` — 
- `nm_lyap_benettin(p, z0=(0.0, 2.0), n=200000, burn=1000, d0=1e-08)` — 
- `nm_logdet(p, Z)` — 
- `nm_K_ogy(p=NM_CHAOS)` — 
- `nm_ogy(eps, n_ic=200, seed=10, nmax=6000, hold=200)` — 習題 20.10（非書上）：只在 |Z − P11| < ε 時把 b1 改成 b1 − K(Z − P11)。回傳每個起點第一次推的那一步（抓不到是 −1）與最大推力。
- `ogy_series(eps=0.2, x0=0.0, y0=2.0, n=300)` — 
- `ex188()` — 
- `nm_ramp(p, par, values, x0, y0, order='sim')` — 
- `hysteresis(par, lo, hi, n_half, x0, y0, p=None, order='sim')` — 往上掃再往下掃（同一條軌道接著走）；回傳 (up, x_up, down, x_down)。
- `jump_at(vals, xs, level)` — 第一次越過 level 的參數值（線性內插）。
- `prog20d()` — 照抄 Program 20d（σ、a = 1、y 用剛算好的 x；b1 從 −5 掃到 5 再掃回來）。
- `bist_fixed(**kw)` — 
- `fold_b1()` — h(x; b1) = b1 + 7 tanh x − 4 tanh(0.3(3 + 5 tanh x)) − x：h′ = 0 和 b1 無關（7s − 6s sech²(0.3y) = 1，s = sech²x），
- `fold_w11()` — w11 的折點：W s − 6 s sech²(0.3y) = 1 且 x = 2 + W tanh x − 4 tanh(0.3y)（消去 W，一維求根）。
- `loss_lower(par, lo, hi)` — 最下面（x 最小）那支不動點的譜半徑 = 1 的參數值。
- `ex209()` — 
- `pas_step(a, gamma, theta, w)` — 
- `pas_curves(a, gamma=0.0)` — 
- `pas_bistable(theta=-2.4, gamma=0.0)` — 
- `pas_ramp(theta=-2.4, gamma=0.0, lo=3.0, hi=7.0, n=4000, a0=-3.0)` — 
- `pas_bif(theta=4.0, w=-16.0, n_g=400, keep=60, burn=600)` — 
- `card_values(part=None)` — 
- `card20(part)` — 
- `check20()` — 
- `check()` — 

## `combkit.ds_ode`

ds_ode.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 2 章 Differential Equations 的數學

常數：`_MEMO`、`_CARD`、`EX1`、`KF`、`EX10`、`EX14`、`EX15`、`_PARTS`

- `slopes(f, tlim, xlim, nt=21, nx=13)` — 
- `integrate(f, t, x0)` — 
- `integrate2(g, t, x0, v0)` — 
- `euler(f, x0, t_end, h)` — 
- `rk4(f, x0, t_end, h)` — 
- `euler_table()` — 
- `cumint(t, y)` — 
- `near_one(f, t0, x0, t1)` — 
- `ex1_sigma(t, m=EX1['m'], v=EX1['v'], V=EX1['V'])` — 
- `ex2_f(t, x)` — 
- `ex2_arcs(r, n=401)` — 
- `ex3_f(t, x)` — 
- `ex3_x(t, C)` — 
- `ex3_curves(C, tlim=(-3.0, 3.0), n=401)` — 
- `ex4_P(t, N=800.0, beta=1.0, delta=0.001)` — 
- `ex4_inflection(N, beta=1.0, delta=0.001)` — 
- `ex5_f(t, x)` — 
- `ex5_F(t, x)` — 
- `ex5_curves(C, tlim=(-2.0, 6.0), xlim=(-10.0, 8.0), n=801)` — 
- `ex6_f(t, x)` — 
- `ex6_F(t, x)` — 
- `ex6_curves(C, tlim=(-4.0, 4.0), xlim=(-4.0, 4.0), n=801)` — 
- `ex7_exact(t)` — 
- `ex7_coeff(k)` — x = Σ a_k t^k；ȧ 的遞迴：(n+1)a_{n+1} + a_{n−1} = [n = 3]。
- `ex7_partial(t, n)` — 
- `ex8_coeffs(n, a0=1, a1=0)` — 
- `ex8_series(t, order, kind='true')` — 
- `ex8_true(t_end=30.0, n=3001)` — 
- `ex8_prog(t_end=4.0, n=801)` — 
- `ex8_limit()` — 
- `ex9_rate(kf, kr, b)` — 
- `ex9_c(t, kf, kr, a0, b, c0, c_init=0.0)` — 
- `ex9_book(t, kf, kr, a0, b, c0, A)` — 
- `ex10_f(c)` — 
- `ex10_c(t)` — 
- `ex10_implicit(c)` — 
- `abc_c(t, k=1.0, a0=1.0, b0=1.0)` — 
- `gillespie(n0, k=1.0, seed=1, t_end=None)` — 
- `molecule_box(na=30, nb=30, frames=600, seed=2, radius=0.01, speed=0.3, dt=1.0 / 30.0)` — 
- `stiff_euler(h, T=2.0)` — 
- `stiff_exact(t)` — 
- `stiff_table()` — 
- `ex11_steady(t)` — 
- `ex11_transient(t)` — 
- `ex11_I(t)` — 
- `ex11_book(t)` — 
- `ex12_steady(t)` — 
- `ex12_transient(t)` — 
- `ex12_I(t)` — 
- `memristor(T=20.0, eta=1.0, Roff=70.0, Ron=1.0, p=10, w0=0.5, n=4001)` — 
- `mem_flux(w, eta=1.0, Roff=70.0, Ron=1.0, p=10, w0=0.5)` — 
- `loop_area(m)` — 
- `ex13_x2(t, x0=1.0)` — 
- `blowup(x0, xmax=20.0, n=801)` — 
- `cbrt_family(C, t)` — 
- `lipschitz_table()` — 
- `exer10()` — 
- `exer_table()` — 
- `phase_line(f, roots)` — 
- `potential(f, x)` — 
- `ex14c_tanh(t, x0)` — 
- `card_values(*parts)` — 
- `verify_book_text()` — 書上錯誤 1(c)、7 的文字（ref\md 有的時候才查；ref 不進 git）。
- `check()` — 

## `combkit.ds_oscill`

ds_oscill.py —— Lynch《Dynamical Systems with Applications using Python》第 21 章「Binary Oscillator Computing」（場景別名 D21）

常數：`CACHE`、`SAGE_JSON`、`_MEMO`、`_CARD`、`AMP_ON`、`HH`、`HH_Y0`、`HH_FI_I`、`FHN_TH`、`FHN_GA`、`FHN_EP`、`FHN_AMP_C`、`EX2_BOOK`、`W_HALF`、`W_FULL`、`FULL_SEQ`、`W_MULT`、`COUNT7_W`、`PROG21B_Y0`、`TRANS_C`、`BOOK_MULT`、`FLIP`、`FLIP_Y0`、`FLIP_WIN`、`FLIP_SIGMAS`、`_PARTS`

- `thin_trace(t, u, n=1500)` — 每格保留最小、最大值（照時間先後），點數 ≤ 2n。
- `hh_rates(V)` — 
- `hh_inf(V)` — 
- `hh_rhs(X, t, I)` — 
- `hh_rest(I=0.0)` — 
- `hh_jac(X, I, h=1e-06)` — 
- `hh_hopf()` — 
- `hh_trace(I, T=150.0, dt=0.05)` — 常數電流 I 從靜止態開始的 V(t)（給畫面：2.0 不放電、2.5 放一次、8 一直放）。
- `hh_input(t)` — 
- `prog21a(dt=0.1)` — 
- `hh_spikes(I, T=1000.0, dt=0.02, method='odeint', y0=HH_Y0)` — 
- `hh_freq(I, method='odeint')` — 
- `hh_thresholds()` — 
- `hh_fI()` — 
- `fhn_f(u, th=FHN_TH)` — 
- `fhn_fp(u, th=FHN_TH)` — 
- `fhn_eq(C)` — 
- `fhn_jac(u)` — 
- `fhn_hopf()` — tr J = 0：3u² − 2(1+θ)u + θ + εγ = 0；C = u/γ − f(u)。回傳 (C_H1, C_H2, u_H1, u_H2)。
- `fhn_rhs(C)` — 
- `fhn_field(C)` — 給 PhasePlane.field 的 f(p)：p = (u, v)（Program 21b 的寫法；(21.6) 的 (v, w)）。
- `fhn_run(C, T=1500.0, u0=None, n=15001)` — 
- `fhn_amp(C, T=3000.0, u0=None)` — 
- `fhn_period(C, T=1500.0)` — 
- `fhn_amp_curve()` — 
- `ex2_rhs(cst=EX2_BOOK)` — 
- `ex2_field(cst=EX2_BOOK)` — 
- `ex2_cycle(cst=EX2_BOOK, T=3000.0)` — 
- `s_couple(v, m=-100.0, c=60.0)` — Program 21b 的 1/(1 + exp(m v + c))；m = −100、c = 60 ⇔ (21.10) 的 1/(1 + e^{100(−v + 0.6)})。
- `s_book(x, m=100.0, c=0.6)` — (21.10)：1/(1 + e^{m(−x + c)})；S(c) = 1/2（c 是中點）。
- `circuit(n_in, W, drives, bias=None)` — 
- `circuit_run(rhs, N, T, y0=None, dt=0.1, method='odeint')` — 
- `seg_bits(t, X, k, seg, nseg, amp=AMP_ON)` — 
- `HALF_DRIVE(t)` — 
- `FULL_DRIVE(t)` — 
- `MULT_DRIVE(t)` — 
- `COUNT7_DRIVE(t)` — 
- `prog21b(fixed=True, method='odeint')` — 
- `half_sim()` — 
- `full_sim()` — 
- `mult_sim()` — 
- `count7_sim()` — 
- `transmission()` — 
- `gate(total, T)` — 
- `t_window(on, off)` — 要開的總輸入都 > T、要關的都 < T：T ∈ (max off, min on)。
- `half_window(w1=0.8, w2=0.45, x1=1.5)` — 
- `full_window(w1=0.8, w2=0.45, x1=1.5)` — 
- `half_table(T, w1=0.8, w2=0.45, x1=1.5)` — 
- `full_table(T, w1=0.8, w2=0.45, x1=1.5)` — 
- `half_ineq_ok(w1, T, x1)` — (21.9) 第三列 ΣIw1 − Ô2x1 < T（ΣI = 2、Ô2 = 1）是否成立；正確的條件 x1 > 2w1 − T。
- `book_suppress(w1, T, x1)` — 書上 p. 566 的條件 Ô2x1 > T/2 + w1（Ô2 = 1）。
- `count7_logic(w=None, b=None, x=None)` — 
- `count7_nobias_infeasible()` — 沒有偏差時 O3（7 個輸入裡 ≥ 4 個才開）：3w ≤ 0.45 且 4w ≥ 0.8 ⇒ w ≤ 0.15 且 w ≥ 0.2，矛盾（證明）。
- `mult_table()` — 
- `mult_logic()` — 圖 21.16 的閾值電路（W_MULT 的權重，T 取 (0.45, 0.8) 裡的 0.6）逐列精確求值 -> 16 個 "O1O5O7O8"。
- `flip_states(IC=1.0, w1=1.0, x1=1.0)` — 邏輯層：自洽的 (Ô1, Ô2)（總輸入 IC − x1·對方 ≥ 0.8 ⇔ 開、≤ 0.45 ⇔ 關）。
- `flip_run(IC=1.0, w1=1.0, x1=1.0, p1=(950, 1000), p2=(1950, 2000), T=3000.0, method='odeint')` — 
- `flip_min_pulse()` — 置位脈衝（950 起）最短要多長才切換（二分搜尋，數值）；輸入振子在 C = 1 的週期 ≈ 22.9。
- `flip_noise(seeds=20)` — 
- `degrade()` — 半加器的權重全部乘 s：模擬上真值表還對的 s 區間（二分，數值）；logic_lo/hi 是只用振盪閾值 C_H1 的預測（0.8s > C_H1、0.45s < C_H1）。
- `jj_rhs(k, b)` — 
- `jj_field(k, b)` — 
- `jj_eq(k, b=1.2)` — 平衡點 (φ, 0)：sin φ = κ。J = [[0, 1], [−cos φ, −β]]，det = cos φ：φ = arcsin κ 穩定（det > 0）、π − arcsin κ 鞍點；κ = 1 兩個合併（鞍結）。
- `jj_H(phi, Om)` — 
- `prog21c(kappa=1.4, b=1.2)` — 
- `jj_omega_range(k, b=1.2, T=300.0)` — 
- `jj_period(k, b=1.2)` — 跑動態的週期：φ 每增加 2π 的時間（從後段量）。
- `jj_retrap(b)` — 往下掃時跑動態消失的 κ_r（鞍點不穩定流形往右那一支：翻過下一個鞍點 ⇔ 跑動態存在）。
- `jj_beta_star(delta=0.01)` — κ = 1 時：從鞍結點 (π/2 + δ, 0) 往右的軌道回到 π/2 + 2π + δ ⇔ 跑動態還在（β < β*）。
- `jj_beta_for(kc=0.6965)` — 哪個 β 的回捕電流 κ_r(β) = kc（書上的 κ_c ≈ 0.6965 → β ≈ 0.600；推論圖 21.10 的 β_J）。
- `jj_sweep(b=0.6, dk=0.01, tau=150.0)` — 
- `jump_k(ks, rots, up=True)` — 往上掃：第一個在後半段轉滿一圈的 κ；往下掃：第一個轉不滿一圈的 κ。
- `mem_loop(w0=0.5, T=20.0, t_end=40.0, eta=1.0, Roff=70.0, Ron=1.0, p=10.0, dt=0.01)` — Program 21e 照抄（odeint、rtol 1e-12）。
- `card_values(part=None)` — 
- `card21(part)` — 
- `check21()` — 
- `check()` — 

## `combkit.ds_planar`

ds_planar.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 3 章 Planar Systems 的數學

常數：`EX1`、`EX2`、`EX4`、`EX3`、`EX5`、`EX6`、`EX7`、`EX8`、`EX9`、`EX10`、`EX11`、`CHEM`、`EX12`、`RABBIT`、`EX13`、`RABBIT_P`、`RABBIT_BOOK_STARTS`、`RABBIT_EXTINCT_START`、`EXAMPLES`、`SPRING_MUS`、`TD_ZH`、`SIR_STARTS`

- **class `System`** — 
- `spring(mu)` — 習題 3.3：ẍ + μẋ + 25x = 0（ẋ = y）。
- `spring_table()` — 
- `trace_det_region(T, D, tol=1e-09)` — 跡–行列式平面上的區域（圖 3.5）。
- `canonical(A)` — J = P⁻¹AP 的標準型（J1–J4），回傳 (P, J, kind)，kind ∈ {"J1","J2","J3","J4"}。
- `diag_orbit(l1, l2, x0, y0, t)` — 
- `polar_orbit(alpha, beta, r0, th0, t)` — 
- `nullcline_lines_ex2()` — 例 3.2：ẋ = 2x + y = 0 是 y = −2x；ẏ = x + 2y = 0 是 y = −x/2。
- `ex8_manifold_slopes()` — 
- `cusp_y(x, C0)` — 
- `sir_threshold(tau=SIR_TAU, r=SIR_R)` — 
- `sir_conserved(S, I, rho=None)` — 
- `sir_peak(S0, I0, rho=None)` — 
- `sir_final(S0, I0, rho=None)` — 
- `sir_orbit(S0, I0, t_end=60.0, n=3000)` — 
- `rabbit_fate(H0, I0, t_end=80.0)` — ('P', 終點) 或 ('extinct', H 降到 0 的時刻)。
- `rabbit_separatrix(t_end=4.0, box=((0, 30), (0, 20)))` — 原點鞍點的穩定流形，第一象限那一支（沿 (3,5) 反向積分）。
- `rabbit_boundary(H0, hi=100.0, iters=36, t_end=30.0)` — 二分法：會滅絕的最小 I0（精度 hi/2^iters；t_end 內 H 沒有降到 0 就算收斂到 P）。
- `card_values()` — 
- `verify_book_text(md_dir=None)` — 書上錯誤 2–4 的原文核對；md_dir 預設是本檔往上兩層的 ref\md（combkit 裡沒有就回傳 None）。
- `check()` — 

## `combkit.ds_poincare`

ds_poincare.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 9 章 Poincaré Maps and Nonautonomous Systems in the Plane 的數學

常數：`CACHE`、`TAU`、`T0`、`AREA`、`NSUB`、`CHAOS_LAM`、`SECTION_LAM`、`_MEMO`、`_S3`、`HH_ES`、`TODA_ES`、`COIN_TOPS`、`_HS_RHO`、`_HS_LEG`、`HS_L`、`HS_B`、`_CARD`、`_PARTS`

- `ex1_P(r)` — 
- `ex1_rn(n, r0=1.0)` — 
- `ex2_P(r)` — 
- `mu_P(r, mu)` — 
- `ex4_P(r)` — 
- `rdot_P(rdot, r, T=TAU, n=2000)` — RK4 積 ṙ = rdot(r)，時間 T。第二種算法。
- `returns(P, r0, n)` — 
- `cobweb(P, r0, n)` — (r0, r0) → (r0, P(r0)) → (P(r0), P(r0)) → …，共 2n+1 點。
- `spiral(kind, r0, turns, n=1200)` — kind "ex1"：ṙ = −r²；"ex2"：ṙ = r(1−r)；θ̇ = 1。解析解。
- `semi_rdot(r)` — 
- `semi_P(r)` — 
- `semistable()` — ṙ = r(1−r)²、θ̇ = 1：P(1) = 1、M = P'(1) = 1、P''(1) = 4π：裡面吸、外面推。
- `semi_P_fast(r)` — semi_P 的查表版（r ∈ [0.3, 1.11]，給蛛網每格重算用；r 大於約 1.115 時一圈內會爆掉）。
- `polar_div(rdot, r, e=1e-05)` — θ̇ 是常數時 div = (1/r) d(r ṙ)/dr（中央差分）。
- `mult_div(div, r=1.0, T=TAU)` — 圓環上 div 是常數：M = exp(div·T)。
- `circle_phase(q, n)` — 
- `circle_map(q, n)` — 
- `gaps(alpha, n)` — 
- `rational_approx()` — 
- `ex5_H(w1, w2, q10)` — 
- `ex5_flow(w1, w2, q10, t)` — 
- `ex5_section(w1, w2, q10, n)` — 
- `ex5_count(w1, w2, q10, n=2000)` — 
- `torus_curve(w1, w2, turns, n=2400, R=2.0, a=0.8, phase=0.0)` — 
- `torus_wire(R=2.0, a=0.8, nu=24, nv=12, n=60)` — 
- `hh_V(q1, q2)` — 
- `toda_V(q1, q2)` — 
- `ham_H(u, kind='hh')` — 
- `henon_heiles()` — 
- `toda()` — 
- `section_q2_range(E, kind='hh')` — 截面 q1 = 0 上 V(0, q2) ≤ E 的內部區間（含 q2 = 0 的那一塊）。
- `section_start(E, q2, p2, kind='hh')` — 
- `section_area(E, kind='hh')` — 
- `hh_section(E, n_orbits=24, n_pts=300, kind='hh')` — 截面的點：n_orbits 條，起點一半在 p2 = 0 的線上、一半在 q2 = 0 的線上。
- `section_split(E, kind='hh', lam=SECTION_LAM)` — hh_section 的點依每條的指數分成規則、混沌兩組 -> (p2, q2, p2, q2)。
- `chaos_fraction(E, kind='hh', n=400)` — 
- `chaos_table()` — 
- `duffing(k=K0, omega=OM0)` — 
- `duffing_f(z, t, G, k=K0, om=OM0)` — 
- `orbit(z0, G, t_end, n=2000, t0=0.0, k=K0, om=OM0)` — 
- `strobe(z0, G, n, skip=1000, phase=0.0, k=K0, om=OM0, nsub=NSUB)` — 
- `P(z, G, m=1, phase=0.0, k=K0, om=OM0, nsub=NSUB)` — 
- `P_many(U, G, sign=1, phase=0.0, k=K0, om=OM0, nsub=NSUB)` — 
- `jac_P(z, G, m=1, phase=0.0, k=K0, om=OM0, nsub=NSUB)` — 
- `fixed_point(z0, G, m=1, phase=0.0, k=K0, om=OM0, nsub=NSUB, iters=40)` — 
- `multipliers(z, G, m=1, phase=0.0, k=K0, om=OM0, nsub=NSUB)` — 
- `period(P_, tol=1e-05, nmax=64)` — 
- `cycle_x(G, z0=(1.0, 0.0), skip=8000, m=256, k=K0, om=OM0, nsub=NSUB)` — 
- `cycle_orbit(G, z0=(1.0, 0.0), skip=8000, n_per=240, k=K0, om=OM0)` — 穩定週期環：回傳 dict(period, z (p,2) 截面點, t, X (n_per·p+1, 2) 閉軌)。
- `mu_path()` — N 側週期 1 環：Γ 由 0.02 走到 0.296，兩個乘數。G_real：判別式變號；G_flip：μ₁ = −1。
- `pd_points()` — 週期 2 環（從 Γ = 0.30 延拓）的 P² 乘數；過 −1 的 Γ。
- `first_method(Gs=None, z0=(1.0, 0.0), skip=300, n=64, nsub=200)` — 
- `sweep(top=0.4, N=4000, nsub=200, z0=(1.0, 0.0), k=K0, om=OM0)` — 第二法：Γ_j = top·j/N（j = 0…N−1）上掃，再 Γ = top·(N−j)/N 掃回；和 coin_flips 同一支積分器。top 落在 COIN_TOPS 的格點上就用那個浮點數（結果和 coin_flips 一致）。
- `coin_flips()` — 
- `twin(G=0.1)` — 
- `exer10()` — 習題 9.10：k = 0.1：上掃 Γ 由 0 到 0.1、下掃回來的跳點；Γ = 0.07 的兩個環。
- `crossings(A, B)` — 
- `crossing_demo(G=0.3)` — 週期 2 環的 (x, y) 投影的一個自交點：兩個時刻相位不同、ẏ 不同。
- `lyapunov_map(G, n=40000, skip=500, nsub=300, z0=(1.0, 0.0))` — 
- `lyapunov_qr(G, n=20000, nsub=300)` — 
- `attractor(G=0.5, n=4000, phases=8)` — 
- `attractor_loop(G=0.5, n=4000, phases=60)` — (n−1, phases+1, 2)：第 phases 欄是下一次返回，所以第 0 欄到最後一欄是同一批點連續走完一整週（θ 由 0 到 2π）。
- `attractor_box(G=0.5, n=4000, phases=8)` — 
- `saddle(G, k=K0, om=OM0, phase=0.0)` — 
- `manifold(z, v, G, sign, L=9.0, lam=None, dmax=0.02, nsub=200, k=K0, om=OM0, phase=0.0, r0=0.0001, nmaxpts=60000)` — 基本段 [z+r0 v, z+r0 lam v] 細分後迭代（sign = −1 用反向週期映射）。lam > 1 是 P^{sign} 沿 v 的放大倍率。
- `manifolds(G, L=9.0, dmax=0.02, nsub=200)` — 四支流形。r：沿 +v（x > 0，往 N 那一側），l：沿 −v。
- `melnikov(k=K0, omega=OM0)` — 
- `gap(G, phase=0.0, branch=1, dmax=0.002, nsub=200, s_win=(0.3, 2.2), L_s=7.0)` — W^U 第一個弧（弧長 s ∈ s_win）到 W^S 同一支的帶號距離。min < 0 表示已經穿過去。branch ±1：沿 ±v（+1 往 N）。
- `melnikov_quad(k=K0, omega=OM0)` — 第二法：直接數值積分 Melnikov 函數的兩個積分（x₀ = √2 sech t）。
- `first_tangency()` — Γ_c：W^U、W^S 第一次相切。brentq 求 gap(Γ).min = 0。第二種算法：相切是流的性質，和截面相位無關，所以另外三個相位各求一次
- `ladder()` — Γ 由 0.270 每次加 0.002 到 0.340，上一個的終點當下一個的起點（延拓）：回傳週期表。
- `pd_more()` — P⁴ 過 −1（週期 4 → 8）、P⁵ 過 −1（週期 5 → 10）。
- `pendulum_section()` — 
- `program09d()` — 書上錯誤 6：取 xs[100]：t = 100/199 · 4π/ω = 1.00503 T；r(Γ = 0.1)：字面版 vs. 嚴格 t = nT。
- `horseshoe_shape(s, n=160, urange=(0.0, 1.0))` — 單位正方形（u 只取 urange 那一段）的邊界，長邊 n 點，在形變 s 的樣子 -> (2n+12, 2)。
- `horseshoe_map(p)` — 
- `horseshoe_stage(n)` — 第 n 代：V 直條（前 n 次映射都留在方塊裡的 x 區間）、H 橫條（前 n 次反映射都留在方塊裡的 y 區間）；cells 交集的矩形。
- `card_values(*parts)` — 
- `verify_book_text(md_dir=None)` — 
- `check()` — 

## `combkit.ds_species`

ds_species.py —— Lynch《Dynamical Systems with Applications using Python》（Birkhäuser 2018）第 4 章 Interacting Species 的數學

常數：`COMP_A`、`COMP_B`、`EXER1`、`XWIN`、`YWIN`、`ARRANGE`、`OUTCOME_ZH`、`LV`、`LV_STARTS`、`LV_BOOK_EXTRA`、`HT25`、`HT05`、`HP_BOOK`、`HP_EXTINCT`、`HP_NOPARA`

- **class `Model`** — 
  - `.f(p)` — 
  - `.jac(p)` — 
  - `.kind(name)` — 
- `rk4(m, x0, t_end, dt=0.01, every=1, stop=None)` — 固定步長 RK4（純 float）；回傳 (t, X)。stop(x, y) 為真時記下該點就停。every = 每幾步存一點。
- `hausdorff(A, B, chunk=2000)` — 
- `section_times(t, X, x_star, col=0)` — X[:, col] 由下往上穿過 x_star 的時刻（線性內插）。
- `fft_period(t, X, col=0, pad=16)` — 等距取樣的 X[:, col] 的主頻週期：去平均、Hann 窗、補零 pad 倍、主峰拋物線內插。
- `competing(beta, delta, gamma, b, d, c, key='4.1', zh='競爭物種', box=None)` — 
- `comp_k(k)` — ẋ = x(1 − 2x − ky)、ẏ = y(1 − 2y − kx)：別人對我的競爭 k vs 自己對自己的限制 2。
- `comp_b(b)` — ẋ = x(1 − 2x − y)、ẏ = y(b − 2y − x)：推 ẏ = 0 那條直線 x + 2y = b 的截距。
- `outcome(m, tol=1e-12)` — 零斜線截距判斷：ẋ=0 的直線在 x 軸截距 β/δ、y 軸截距 β/γ；ẏ=0 的直線 b/c、b/d。
- `outcome_numeric(m, n=5, t_end=150.0, dt=0.05)` — 第二種算法：第一象限 n×n 個起點（避開對角線）積分，終點落在哪些平衡點。
- `separatrix(m, t_end=30.0, eps=1e-06, dt=0.005)` — 鞍點 R 的穩定流形：沿穩定特徵向量 ±eps 出發、反向積分，出第一象限的框就停；接成一條（第一點在 v 的負方向那端）。
- `lotka_volterra(alpha, c, gamma, delta, key='4.2', box=((0.0, 8.0), (0.0, 4.5)))` — 
- `lv_logK(x, y, m=LV)` — 
- `lv_K(x, y, m=LV)` — 
- `lv_extent(x0, m=LV)` — 
- `lv_small_period(m=LV)` — 
- `lv_period(x0, m=LV, method='event', dt=0.002, nodes=400)` — 
- `lv_orbit(x0, m=LV, n_periods=1, dt=0.002)` — 
- `lv_perturbed(eps, m=LV)` — ẋ = x(α − cy − εx)、ẏ = y(γx − δ)：P 移到 (δ/γ, (α − εδ/γ)/c)，ε > 0 變穩定焦點、ε < 0 變不穩定焦點。
- `ht_equilibrium(N)` — 
- `holling_tanner(N, box=((0.0, 8.0), (0.0, 5.0)))` — 
- `ht_nullclines(N, xs)` — 
- `ht_trace(N)` — 
- `ht_hopf_N()` — 
- `ht_orbit(N, x0=(7.0, 0.1), t_end=200.0, dt=0.01, every=1)` — 
- `ht_limit_cycle(N=0.5, x0=(7.0, 0.1), t_transient=600.0, dt=0.01)` — 
- `host_parasite(b=0.4, c=0.05, theta=5.0, alpha=0.05, beta=0.05, d=0.05, P=1.0, gamma=1.0, hS=1.0, key='4.4', box=((0.0, 20.0), (0.0, 6.0)))` — 
- `hp_parasite_free(m)` — I = 0：b(1 − cS) − d − P/(h_S + S) = 0 ⇔ bc S² − (b − d − bc h_S) S + (P − (b − d) h_S) = 0 的正根。
- `hp_cycle(m=None, x0=(10.0, 1.0), t_transient=2000.0, dt=0.05)` — 
- `hp_interior(m, guess=None, it=50)` — 內部平衡點（S*, I* > 0）：Newton 法（解析 Jacobian），起點預設 (6, 2)；找不到回傳 None。
- `hp_extinction_time(m, x0=(10.0, 1.0), thresh=0.01, t_end=1000.0, dt=0.02)` — 
- `card_values()` — 
- `verify_book_text(md_dir=None)` — 書上錯誤的原文核對（讀 ref\md 的 4.1.md、4.2.md；md_dir 預設是本檔往上兩層的 ref\md，combkit 裡沒有就回傳 None）。
- `check()` — 

## `combkit.ell_forms`

ell_forms.py —— 有限域上的橢圓曲線（ellipart）的數學：E: y² = x³ + ax + b 在 F_p 上的點、點數與群結構、

常數：`DATA`、`HERO`、`GALLERY_P`、`GALLERY`、`ALL_P`、`CM_CURVE`、`STRIPS`、`STRIP_N`、`ORBIT`、`HURWITZ_P`、`ISO_P`、`ISO_PS`、`REAL`、`PHI2`

- `primes(n)` — 
- `legendre_table(p)` — 
- `count(a, b, p)` — 
- `count_all(p)` — 
- `points(a, b, p)` — 
- `add(P, Q, a, p)` — 
- `mul(k, P, a, p)` — 
- `order(P, N, a, p)` — 
- `structure(a, b, p)` — 
- `generator(a, b, p)` — 
- `ap_list(a, b, P)` — 
- `hurwitz(N)` — 
- `trace_hist(p)` — 
- `cyclic_walk(a, b, p)` — 
- `add_Q(P, Q, a)` — 
- `multiples_Q(a, b, P, k)` — 
- `add_R(P, Q, a)` — 實數上的加法（float）；同 add_Q。
- `real_curve(a, b, xlim=(-3.0, 3.0), m=2000)` — 實數點：f(x) = x³ + ax + b ≥ 0 的區間上 y = ±√f。回傳折線的 list（每個分支一條閉合或開放的曲線）。
- **class `Fp2`** — F_p[i]/(i² + 1)（p ≡ 3 mod 4）；元素是 (u, v) = u + v i，向量化用 numpy 陣列。
  - `.mul(x, y)` — 
  - `.add(x, y)` — 
  - `.const(c)` — 
- `supersingular_graph(p)` — 
- `supersingular_count(p)` — Eichler：p ≡ 3 (mod 4) 時超奇異 j 的個數 = ⌊p/12⌋ + {0, 1, 1, 2}[p mod 12 ∈ {1, 5, 7, 11}]。
- `check()` — 

## `combkit.film_kit`

film_kit.py —— 用 numpy + Pillow + ffmpeg 做「逐格算圖、和音樂對拍」的短片的通用零件（從 back_film 的後室 Level 0–9 影片拆出來）。

常數：`TAU`、`SR`

- `smooth(x)` — smootherstep（Perlin）：0→1，兩端一、二階導數都是 0。x 超出 [0, 1] 會先截斷。
- `ease_out(x)` — 
- `hump(p, k=0.6)` — 0 → 1 → 0 的包絡（sin(πp)^k），轉場中間最強。
- `hexrgb(h)` — 
- **class `Beats`** — 音樂的時間格：bpm、第一個強拍在影片裡的時刻 downbeat、每小節幾拍。bar(k) 四捨五入到 0.1 毫秒。
  - `.bar(k)` — 
  - `.on_frame(t)` — 
  - `.on_beat(t)` — 
  - `.snap_downbeat(approx, music_at=0.0)` — 把音樂的起點 music_at 挪最少的量（不到半格），讓 approx（強拍在檔案裡的時刻）+ 起點落在整格上。回傳新的 music_at。
- `loop_pos(T, start, period, phase=0.0, on=None)` — 循環動畫在影片時刻 T 的位置 t ∈ [0, 1)。on：只有這幾圈（0 起算）保留事件，其餘圈回傳 t + 1
- `scan_events(flag, a, b, fps=30)` — 逐格掃過 [a, b]，flag(T) 為真的每一段 → ((開始, 結束), …)；畫面、音效、字幕都照這張表就會同一格。
- **class `Screen`** — 輸出畫面：ow×oh、fps；P(v) 把「720p 的像素數」換成這個解析度（ref_w=1280）。fw：畫面寬幾個單位（高 = fw·oh/ow）。
  - `.P(v)` — 
  - `.grid()` — 
  - `.xx()` — 
  - `.yy()` — 
  - `.black()` — 
- **class `KeyCam`** — 攝影機關鍵格 [(時刻, 縮放, 中心 x, 中心 y), …]（畫面單位）；兩格之間縮放走對數、位置走 smootherstep。
  - `.at(T)` — 
- `clamp_cam(z, cx, cy, half_w, half_h)` — 中心限制在場景內（z ≥ 1 時看不到場景外面）。half_w、half_h：場景的半寬、半高（畫面單位）。
- `shake(T, t0, amp, tau, seed, fps=30)` — 從 t0 起指數衰減的震動 (dx, dy)；每格換一次亂數（同一格永遠一樣）。
- `view(src, z, cx, cy, ow, oh, us, fill=(0, 0, 0))` — 場景圖 src 在縮放 z、中心 (cx, cy)（畫面單位；us＝場景每單位幾像素）下的 ow×oh 畫面（PIL）。
- `arr(im)` — 
- `to_screen(z, cx, cy, x, y, scr)` — 場景座標 (x, y) 在攝影機 (z, cx, cy) 下的畫面像素位置。
- `pan_of(z, cx, cy, x, scr, lim=0.9)` — 場景 x 在畫面上的左右位置 → 聲像 −lim…+lim（音效跟著東西走）。
- `rect_mask(scr, x0, y0, x1, y1, f=1.5)` — 矩形遮罩（邊緣 f 個 720p 像素的柔邊），(高, 寬, 1)。
- `flash(out, a)` — 往白色推 a（0–1）。
- `chroma_split(out, s)` — 紅往右、藍往左各 s 像素（原地改）。
- `ripple(img, T, amp, scr, l1=64, l2=23, w1=6.0, w2=-4.0)` — 水波折射：每一列左右錯開（兩個正弦，波長 l1、l2 個 720p 像素），整數像素的 gather。amp < 0.3 時原樣回傳。
- `vignette(scr, k=0.3, ax=0.8, ay=0.6, pw=1.3, cap=1.6)` — 暗角乘數 (高, 寬, 1)。
- `bottom_scrim(scr, y0=470, h=190, x_fade=640)` — 字幕的底（0–1）：從 y0 往下 h 漸濃，右半邊淡一半。乘上不透明度後用 out·(1−s) + 顏色·s 疊。
- `grain(scr, i, sigma=2.2, seed=99)` — 第 i 格的底片顆粒（每格固定）。
- `portal_zoom(view_a, view_b, p, dur, scr, hx, hy, z0, R, kB, shutter=0.6, samples=8, fade=0.3)` — 衝進 A 畫面裡的一扇窗（中心在畫面中央、半寬 hx、半高 hy 個「單位」，在縮放 1 時）：
- `floor_slab(scr, c0, c1, line, gap=110, dim=0.55, line_k=0.8, line_w=1)` — slide 用的「樓板」：高 gap 個 720p 像素，c0 → c1 的漸層（調暗 dim），中間一條 line 色的細線。
- `slide(A, B, p, dur, scr, slab, shutter=0.5, blur_px=3, max_samples=9)` — A 在上、slab、B 在下，整疊往上捲（smootherstep）；按半格快門裡移動的像素數取樣做垂直動態模糊。
- `glitch(A, B, p, scr, seed)` — 訊號干擾：水平條紋各自錯位、RGB 分離、方塊錯位、掃描線、雜訊；條紋一條條換成 B。
- `burn_field(scr, seeds=(34, 35), coarse=(27, 48), fine=(90, 160), k_fine=0.45)` — burn 用的雜訊場：兩層放大的亂數 → 排名 → [0, 1) 均勻分布（門檻等速走過）。每個解析度算一次就好。
- `burn(A, B, p, field, glow, w=0.035, core=(255, 250, 235))` — 門檻掃過雜訊場 field，燒到的地方露出 B；燒的邊緣是 glow 色、最中心接近白。
- `door(shot_a, shot_b, T, t_flash, t_open, t_end, scr, warm, crack=0.5)` — 閃光（t_flash）→ A 暗掉 → t_open − crack 起門縫透光 → t_open 門往兩邊打開到 t_end，門後是 B；門框一圈 warm 色的光。
- `lights_out(shot_a, shot_b, T, t0, off, t_on, t_end, scr, pattern, low=0.12, kick=1.12, kick_len=0.05)` — 燈斷斷續續：pattern = [(相對 t0 的開始, 長度), …] 每段亮度 × low，恢復時多亮一下（× kick）→ t0 + off 跳電全黑
- `flood(A, B, T, p, scr, deep, amp=7.0)` — 水面從畫面下方漲上來（兩個正弦的波面），水面以下是折射過的 B（帶一點 deep 色），水面一道白線；A 跟著變暗 25%。
- `make_bubbles(scr, n=46, seed=78, glyphs='○◦○泡')` — sink 用的氣泡（字）：(x, 出發的進度, 字級, 速度, 相位, 字)。
- `sink(A, B, T, p, dur, scr, bubbles, font, amp=(4, 14), shift=260, color=(225, 240, 245))` — 往下沉：A 的水波越來越大、往上漂走並變暗，B 從下方的黑暗浮上來，一串氣泡字往上冒。font(px) → PIL 字型。
- `iris(A, B, p, center, scr, warm, ring=14.0)` — 以 center（畫面像素）為圓心撐開一個圓，圓裡是 B，圓周一圈 warm 色的光；p = 1 時圓蓋過最遠的角。
- `text_mask(s, font, px, spacing=0.0, pad=4.0)` — 一行字的灰階遮罩（0–1 的 numpy）：逐字排（可加字距 spacing），基線在 pad + 1.1·px。px、spacing、pad 都是輸出像素。
- `stamp(out, mask, x, y, rgb, a, anchor='l')` — 把遮罩以不透明度 a、顏色 rgb 貼到 out 的 (x, y)（anchor：l 左、m 中、r 右；y 是上緣）。原地改。
- `replace_retry(tmp, path, tries=40, wait=0.5)` — 改名；Windows 上剛寫完的檔偶爾被防毒短暫鎖住，等一下再試。
- `encode(frames, path, ow, oh, fps, crf=17, preset='medium', gop=60)` — frames（uint8 的 (高, 寬, 3) 的 iterable）→ libx264 yuv420p 的 mp4（先寫 .part.mp4 再改名）。
- `concat(files, out, list_path=None)` — ffmpeg concat demuxer（不重新編碼）。
- `render_chunks(frame_fn, nframes, ow, oh, fps, build, workers=8, step=90, crf=17, fresh=False, initializer=None, initargs=())` — 把第 0…nframes−1 格分成每 step 格一段，用 workers 個行程平行算（frame_fn(i) → uint8 陣列，要是模組層級的函式才能 pickle），
- `next_version(folder, stem, suffix='.mp4')` — folder/stem_vN.suffix，N 取下一個沒用過的（絕不覆寫）。
- `mux(video, audio, out, abr='256k')` — 畫面直接複製、聲音轉 AAC，-shortest、faststart（網路上邊下載邊播）。
- `load_audio(path, sr=SR)` — 任何 ffmpeg 讀得到的檔（mp3、mp4 的音軌…）→ sr Hz 立體聲 float32（快取；回傳的是複本）。
- `seg(x, a=0.0, b=None, sr=SR)` — 
- `fades(x, fi=0.005, fo=0.005, sr=SR)` — 
- `loop_to(x, dur, xf=0.4, sr=SR)` — 接成 dur 秒（每次接縫交叉淡化 xf 秒）。
- `filt(x, lo=None, hi=None, sr=SR, order=2)` — Butterworth：只給 hi → 低通，只給 lo → 高通，兩個都給 → 帶通。
- `reverb(x, rt=1.2, wet=0.45, seed=3, sr=SR)` — 指數衰減的白雜訊脈衝響應（RT60 ≈ rt）做卷積；輸出比輸入長 rt 秒。
- `db(g)` — 
- `noise(dur, seed, sr=SR, sigma=0.25)` — 
- `env_arr(dur, f, sr=SR)` — 包絡 f(秒) 取樣成 dur 秒的 float32 陣列。
- `onset_grains(x, onsets, pre=0.02, post=0.3, sr=SR)` — 從 x 切出每個起音前後的一小段（腳步、鐘聲的一下一下）。
- **class `Mix`** — 多軌混音台：每軌 (n, 2)；add(x, t, gain dB, pan, bus, env, note)。pan −1 左、+1 右（等功率），可以是和 x 等長的陣列。
  - `.add(x, t, gain=0.0, pan=0.0, bus='sfx', env=None, note='')` — 
  - `.hard_cut(t, ramp=0.006)` — 所有軌在 t 一起斷掉（ramp 秒的極短淡出防爆音）；之後再 add 的聲音不受影響。
  - `.total(dur=None)` — 
  - `.level_db(bus, a, b)` — 
- `level_db(x, a, b, sr=SR)` — [a, b] 秒的 RMS（dBFS）。
- `loudness(x, sr=SR, tmp=None)` — ffmpeg ebur128 量整合響度（LUFS）。tmp：暫存 wav 的路徑。
- `master(x, out_wav, sr=SR, target=-16.0, ceiling=-1.0, tmp=None)` — 整體增益到 target LUFS（YouTube 約 −14～−16），超過 ceiling dBFS 的 80% 之後用 tanh 軟限幅。回傳 (原響度, 增益)。
- `file_onsets(x, sr=SR, hop=0.02, rise=8.0, floor=30.0)` — 音檔裡的起音時刻（秒）：20 ms 一格的 RMS（dB），比 3 格前高 rise dB、離峰值不到 floor dB、又是近 6 格最大的那些。
- `srt_time(t)` — 
- `srt(cues)` — [(開始, 結束, 文字), …] → SRT 文字；檢查每一則開始 < 結束、不和下一則重疊。存檔用 utf-8-sig（YouTube、播放器都認得）。
- `check()` — 

## `combkit.font_forms`

font_forms.py —— fontart（新字型測試桌布）的資料與數學：純 Python，不需要 manimlib。

常數：`HERE`、`FONT_DIR`、`WEIGHTS`、`VARIANT`、`_FIRA_CAND`、`FIRA`、`SAGE_JSON`、`BLOCKS`、`VERT_PUNCT`、`CENTER_PUNCT`、`IROHA`、`KATA`、`GENKI_BREAKS`、`BOPOMOFO`、`TONES`、`MOON_CINNABAR`、`ZEV_VARIANTS`、`ZEV_SAMPLE_STEP`、`ZEV_TEXT`、`ZEV_COMMON`、`ZEV_LATIN`

- `font_path(series='Yo', w='R')` — 
- `has_glyph(path, idx, ch)` — 
- `glyph_outline(path, idx, ch)` — (d, upm, advance, (descender, ascender))；d 是字型座標（y 向上）的 SVG path 字串。
- `glyph_outline_name(path, idx, name)` — 同 glyph_outline，但直接給字形名稱（例如直排替換後的 uniFE41）。
- `weight_class(series='Yo', w='R')` — 
- `ink_fraction(series='Yo', w='R', ch='永', px=256)` — 字的墨量 = 點陣灰階總和 / em 方框面積（px²）。
- `glyph_diff(ch, a=('Yo', 'TW'), b=('Yo', 'TC'), w='R', px=128)` — 兩個字面同一字的點陣差（L1）除以 a 的墨量；0 = 完全相同。
- `coverage(path, idx, lo, hi)` — 字型在 [lo, hi] 碼位範圍裡有幾個字。
- `block_chars(path, idx, lo, hi)` — 
- `vert_map(path, idx)` — GSUB 'vert'（直排替換）：{橫排字形名稱: 直排字形名稱}。
- `vert_name(ch, series='Yo', var='TW', w='R')` — 直排時用的字形名稱（沒有替換就是原字形）。
- `run_advance(s, series='Yo', var='TW', w='R')` — 一串字的前進寬總和（em）。
- `diff_rgba(ch, a=('Yo', 'TW'), b=('Ki', 'TW'), w='R', px=1200, cols=((0, 0, 0), (200, 0, 0), (0, 0, 200)))` — 兩個字面同一字疊在一起的 RGBA 點陣：兩邊都有 = cols[0]、只有 a = cols[1]、只有 b = cols[2]，其餘透明。
- `pi_digits(n)` — π 的前 n 位數字（含開頭的 3），字串。多算 10 位再截斷，避免最後一位被四捨五入。
- `catalan(n)` — 
- `dyck_paths(n)` — 半長 n 的所有 Dyck 路徑（+1 上、−1 下，不低於 0），字典序。
- `pascal_rows(n)` — 
- `check()` — 
- `zev_path(v='N')` — 
- `zev_installed()` — 
- `zev_sample()` — N／F 差異排名用的抽樣字（CJK 基本區等距抽樣），也一起放進子集。
- `zev_subset_path(v='N')` — 可變字型子集化成 ZEV_TEXT＋ZEV_LATIN＋抽樣字（保留三個軸），存在 cache/zev_<v>_sub.ttf。
- `zev_font(v='N', wght=400, wdth=100, idsp=0)` — 可變字型在 (wght, wdth, IDSP) 的靜態實例（fontTools TTFont）。
- `zev_outline(ch, v='N', wght=400, wdth=100, idsp=0)` — (d, upm, 前進寬, (descender, ascender))，和 glyph_outline 同格式。
- `zev_advance(ch, v='N', wght=400, wdth=100, idsp=0)` — 前進寬（em 的倍數）。
- `zev_run_advance(s, v='N', wght=400, wdth=100, idsp=0)` — 
- `zev_bitmap(ch, v='N', wght=400, wdth=100, idsp=0, px=256)` — PIL（FreeType 直接讀可變字型、設定三個軸）畫出的灰階點陣，0–1。
- `zev_location(v='N', wght=400, wdth=100, idsp=0)` — 使用者座標 → 正規化座標：(值 − 預設)/(端點 − 預設)，夾在 [−1, 1]，再經 avar 的分段線性對應。
- `zev_coords(ch, v='N', wght=400, wdth=100, idsp=0)` — gvar 插值後的輪廓點（不經 instancer）：P = P₀ + Σ_k s_k(L)·Δ_k。
- `zev_shape(ch, v='N', wght=400, wdth=100, idsp=0)` — 插值後的輪廓，用 skia-pathops 聯集（重疊的筆畫合成一塊）。回傳 pathops.Path（單位 = 字型單位）。
- `zev_nf_xor(ch, wght=400)` — N 版與 F 版輪廓（各自聯集後）的對稱差面積，字型單位²；0 = 字形完全相同。
- `zev_nf_same(ch, wghts=(200, 400, 900))` — N、F 在這幾個字重的輪廓都完全相同（對稱差面積 0）。
- `zev_ink(ch='永', v='N', wght=400, wdth=100, px=256)` — 墨量 = 點陣灰階總和 / em 方框面積。
- `zev_nf_diff(ch, wght=400, px=128)` — N 版與 F 版同一字的點陣差（L1）除以 N 的墨量；0 = 完全相同。
- `zev_nf_ranking(chars=None, wght=400, px=128)` — 依 N／F 差異由大到小排序：[(字, 差異)]。chars=None 用等距抽樣（統計用）；給字串就排那些字（畫面用常用字）。
- `zev_nf_rgba(ch, wght=400, px=600, cols=((0, 0, 0), (200, 0, 0), (0, 0, 200)))` — N、F 疊圖：共同的部分 cols[0]、只有 N cols[1]、只有 F cols[2]。回傳 (PIL RGBA, 只有 N 的像素數, 只有 F 的像素數)。
- `zev_check()` — 宙黑體：軸、寬度、字距、字重、N／F 差異、字集；回傳摘要。
- `fonts_installed()` — 

## `combkit.fourier_series`

fourier_series.py（由 apostol_ma 的 codes\utils\ma_fourier.py 同步）—— Apostol《Mathematical Analysis》第 11 章 Fourier Series and Fourier Integrals 的數學（場景記作 FO：from combkit import fourier_series as FO）

常數：`SAGE_DIR`、`PI`、`R1101`、`R1102`、`R1103`、`R1104`、`R1105`、`R1106`、`R1107`、`R1108`、`R1109`、`R1110`、`FO_ROWS`、`FO_COLS`、`FO_BOARD`、`FO_STAGES`

- `quad(f, a, b, points=None, weight=None, wvar=None)` — 
- `si(x)` — 
- `saw(x)` — 
- `square(x)` — 
- `saw_b(n)` — 
- `square_b(n)` — 
- `partial(bfun, n)` — 
- `fejer(bfun, n)` — 
- `dirichlet_kernel(n)` — 
- `fejer_kernel(n)` — 
- `gibbs_max(n, x1=1.0, m=4001)` — 
- `weier_g(f, a, b)` — 
- `cos_coeffs(g, N)` — g 在 [0, 2π] 對 t = π 對稱（偶函數 g(2π − t) = g(t)）：只有 cos 項。a_k = (1/π)∫_0^{2π} g cos kt。
- `tri(x)` — 
- `theta(x, N=60)` — 
- `card_values(code)` — 
- `check()` — 

## `combkit.fulton_appendix`

fulton_appendix.py —— Fulton《Young Tableaux》附錄 A（組合變形）與附錄 B（代數簇的拓撲）的計算（純 Python，場景 F56–F65）

- `dual_word(w, N)` — 
- `evacuation_steps(T, N)` — [(ΔT, 空出的格子, 放進去的 x*), …]：每步拿掉左上角 x、把剩下的斜表滑成一般表，空出的格子放 N+1−x。
- `evacuation(T, N)` — 
- `column_insert(T, x)` — 行插入 x → T：在第一行擠掉最上面（最小）的 ≥ x 的數，被擠的數去下一行；沒有就放在該行底部。
- `column_insert_word(w, T=())` — 
- `matrix_to_pairs(A)` — 
- `lex_sort(u, v)` — 
- `antilex_sort(u, v)` — 
- `rsk_array(u, v)` — 
- `burge(A)` — 作法 (1b)：反字典序陣列 (u_1..u_r; v_1..v_r)，依序行插入 v_r, v_{r-1}, …, v_1，並依序把 u_r, …, u_1 放進新格子。
- `corners(A)` — §A.4.2 定理 1 的四個（弱序）配對，由轉換過的陣列用 R-S-K 重算；自我測試核對它們等於 (P,Q)、(P*,Q*)、(R,S*)、(R*,S)。
- `dual_rsk(A)` — 0-1 矩陣（§A.4.3）：字典序陣列，依序行插入 v_1, …, v_r，並把 u_i 放在新格子的共軛（轉置）位置。回傳 (P, Q)。
- `zero_one_matrices(rows, cols)` — 
- `gale_ryser(lam, mu)` — 練習 20：列和 λ、行和 μ 的 0-1 矩陣存在 ⇔ μ 被 λ 的共軛支配（μ ⊴ λ~）。
- `compact_skew(col_lengths)` — 回傳每一行的 (頂端列, 長度)：相鄰兩行左邊較長則頂端對齊，右邊較長則底端對齊；最後整體平移使最上面是第 0 列。
- `frank_tableau(T, col_lengths)` — 形狀 compact_skew(col_lengths)、rectify 成 T 的斜表（唯一）；回傳各行的內容（由上而下）。
- `keys(T)` — 左鑰匙 K_-(T)：長度 c 的行換成「最左行長度為 c 的 frank 斜表」的最左行；右鑰匙 K_+(T) 同理取最右行。
- `betti_from_cells(counts)` — counts[k] = 複維數 k 的胞腔個數 ⇒ b_{2k} = counts[k]、奇數 Betti 數為 0；χ = Σ counts。
- `chern_projective(n)` — 
- `plucker_degree(r, m)` — 
- `check()` — 

## `combkit.function_sequences`

function_sequences.py（由 apostol_ma 的 codes\utils\ma_funcseq.py 同步）—— Apostol《Mathematical Analysis》第 9 章 Sequences of Functions 的數學（場景記作 FS：from combkit import function_sequences as FS）

常數：`SAGE_DIR`、`PI`、`E`、`LOG2`、`R901`、`R902`、`R903`、`R904`、`R905`、`R906`、`R907`、`R908`、`R909`、`R910`、`FS_ROWS`、`FS_COLS`、`FS_BOARD`、`FS_STAGES`

- `quad(f, a, b, points=None)` — 
- `sup_gap(fn, f, a, b, n=4001)` — 
- `ex1(n)` — 
- `ex1_lim(x)` — 
- `ex2(n)` — 
- `ex3(n)` — 
- `phi(t)` — Schoenberg 的 φ：週期 2；Fraction 進、Fraction 出（精確）。
- `f12(t, N)` — f_1、f_2 的前 N 項部分和。
- `curve_points(N, samples=4000)` — 
- `c_of(a_bits, b_bits)` — 
- `e910(n, c)` — 
- `e914(n)` — 
- `e914_d(n)` — 
- `sawtooth_partial(N)` — 
- `typewriter(n)` — I_n：n = 2^m + k（0 ≤ k < 2^m）時 [k/2^m, (k + 1)/2^m]。
- `osc_coef(n)` — 
- `bernoulli_list(N)` — 
- `exp_remainder(n, x=1.0)` — 
- `binom(a, n)` — 
- `card_values(code)` — 
- `check()` — 

## `combkit.fy_shuffle`

fy_shuffle.py —— Fisher–Yates 洗牌、Sattolo、常見的偏差（純 Python，不 import manim；記作 FY）

常數：`SAGE_JSON`、`LETTERS`、`WIKI_ORIG_ROLLS`、`WIKI_DUR_ROLLS`、`WIKI_BITS_TABLE`、`WIKI_SATTOLO`

- `original_steps(items, rolls)` — 
- `durstenfeld_steps(items, rolls)` — 
- `shuffle_dist(n: int, variant: str='down')` — 
- `cycle_count(p)` — 
- `is_cycle(p)` — 
- `fixed_points(p)` — 
- `position_matrix(n: int, variant: str='naive')` — P[a][b]：原本在位置 a 的元素（值 a+1）最後落在位置 b 的機率。
- `sattolo_chain(cyc: str)` — 維基表格的鏈：ABCD 反覆套用「cyc 的反排列」，第 3 步得到 cyc、第 4 步回到 ABCD。
- `modulo_counts(source: int, m: int)` — 
- `reject_expected_tries(source: int, m: int)` — 
- `log2_factorial(n: int)` — 
- `max_list_len(bits: int)` — 
- `pivot_position_dist(n: int)` — 
- `coin_flip_possible(n: int)` — 
- `check()` — 

## `combkit.galton_watson`

galton_watson.py —— Galton–Watson 分支過程（純 Python＋numpy，不 import manim）

常數：`SAGE_JSON`、`TOY`

- `mean(p)` — 
- `var(p)` — 
- `pgf(p, s)` — 
- `dpgf(p, s, order=1)` — f 的第 order 階導數在 s 的值。
- `poly_mul(a, b)` — 
- `poly_compose(a, b)` — a(b(s)) 的係數。
- `pgf_iter(p, n)` — f_n 的係數：第 k 項是 P(Z_n = k)。
- `fn0(p, n)` — 
- `ext_prob(p, it=100000, tol=1e-15)` — 
- `ext_prob_quadratic(p)` — 
- `mean_zn(m, n)` — 
- `var_zn(m, s2, n)` — 
- `moments_of(coeffs)` — 
- `var_wn(m, s2, n)` — 
- `var_w(m, s2)` — 
- `pois_f(m, s)` — 
- `pois_q(m, it=4000)` — 
- `pois_fn0(m, n)` — 
- `near_critical(m, f2)` — 
- `geo_f(s)` — 
- `geo_fn(n, s)` — 
- `sub_f(s)` — 
- `sub_fn(n, s)` — 
- `phi(f, s)` — 
- `conv_power(p, k)` — 
- `dwass_pmf(p, k)` — 
- `progeny_series(p, K)` — h(s) = s f(h(s))：回傳 [P(T=0)=0, P(T=1), …, P(T=K)]。
- `borel_pmf(m, k)` — 
- `lukasiewicz(xi)` — 
- `cycle_shifts(x)` — 每個循環移位（從第 r+1 個開始，r = 1..k；r = k 是不動）是不是「好的」：所有真部分和 ≥ 0。
- `good_shift(x)` — 循環引理的證明給的那一個 r：部分和第一次達到最小值的位置。
- `tree_from_counts(xi)` — 廣度優先的兒子數 → 每一代的父親編號（同 make_gifs 的 par）。xi 要剛好描述一棵完整的樹。
- `gif_data(cache=None)` — 
- `check(sim=False)` — 

## `combkit.gasket_forms`

gasket_forms.py —— Apollonius 墊片與 Ford 圓（gasketart）的數學：曲率－中心座標 (k, kx, ky) 的 Apollonius 群生成、

常數：`DATA`、`DELTA`、`ROOT`、`HERO_K`、`GALLERY`、`COUNT_K`、`RES_K`、`ARBELOS_R`、`FORD_Q`、`PI_CF`、`ROOTS_N`

- `root_config(q)` — 
- `gasket(Q, K, skip=())` — Q：4 × 3 的 (k, kx, ky)。回傳 (N, 3) 的圓（含原本的四個）與每個圓的代數（0 是原本的）。
- `curvatures(q, K)` — 
- `tree(q, depth)` — 
- `descartes(q)` — 
- `root_quadruples(n)` — (−n, n + p, n + q, n + p + q − 2r)，pq = n² + r²、0 ≤ 2r ≤ p ≤ q，四數互質。
- `reduced_forms_pm(D)` — 
- `pappus(r=ARBELOS_R, n=40)` — 
- `arbelos_gasket(K, r=ARBELOS_R)` — 
- `sphere_caps(K)` — 
- `invert(C)` — (k, kx, ky) 對單位圓反演：k' = (|kz|² − 1)/k，k'z' = kz/k ·k'/(|z|² − r²)…；過原點的圓（|kz| = 1）去掉。
- `ford(Q=FORD_Q, lo=0.0, hi=1.0)` — 
- `farey_parents(p, q)` — p/q（0 < p/q < 1、互質）的兩個 Stern–Brocot 父母 (p₁/q₁, p₂/q₂)：p₁q − pq₁ = −1、p₂ = p − p₁。
- `cf(x, n)` — 
- `convergents(terms)` — 
- `pi_fraction()` — 
- `check()` — 

## `combkit.geo_forms`

geo_forms.py —— 測地線之花（geoart）的 12 張平面作品用到的數學：曲面上從一點射出的測地線、波前、共軛點、

常數：`TAU`、`DATA`、`PHI`、`TORUS`、`ELL`、`ELL_P`、`ZOLL_A`、`ZOLL_R0`、`PSEUDO_P`、`HP_P`

- `rk4_batch(f, y0, t1, n)` — y 是 (m, k) 陣列（m 個分量、k 條同時積）；傳回 ts (n+1,)、Y (n+1, m, k)。
- **class `Rev`** — 
  - `.acc(s)` — 
  - `.init(u0, v0, psis)` — 
  - `.fan(u0, v0, psis, L, n)` — 
  - `.speed2(U, dU, dV)` — 
  - `.clairaut(U, dV)` — 
  - `.embed(U, V)` — 
  - `.normal(U, V)` — 
  - `.velocity3(U, V, dU, dV, h=1e-06)` — ℝ³ 速度 X_u u' + X_v v'（差分）。
- `torus(R=2.0, r=1.0)` — 
- `sphere()` — 
- `pseudo_g(u)` — 
- `pseudosphere()` — dg_core.pseudosphere()：(e^{-u} cos v, e^{-u} sin v, acosh(eᵘ) − √(1 − e^{−2u}))，u ≥ 0；度量 du² + e^{−2u} dv²。
- `catenoid()` — 
- `zoll_h(x, a)` — 
- `zoll_dh(x, a)` — 
- `zoll_embed_margin(a, n=20001)` — min over r of (1 + h(cos r))² − cos² r（≥ 0 才能嵌入 ℝ³ 成旋轉面）。
- `zoll(a=0.45)` — (1 + h(cos r))² dr² + sin² r dθ²，h(x) = a x (1 − x²)；嵌入成 (sin r cos θ, sin r sin θ, z₀ − z(r))，z' = √((1+h)² − cos² r)。
- `zoll_period(c, a=0.45, n=240)` — Clairaut 常數 c = sin r · cos ψ 的測地線，r 走一個來回：(Δθ, 長度)。h 是奇函數 ⇒ 與圓球相同：(2π, 2π)。
- **class `Ellipsoid`** — 
  - `.point(u, v)` — 
  - `.grad(X)` — 
  - `.normal(X)` — 
  - `.K(X)` — 
  - `.frame(p)` — 
  - `.fan(p, psis, L, n)` — 
- `conj_neighbors(P, Vel, Nrm, ts, tmin=0.2)` — P、Vel、Nrm：(k, n+1, 3)，k 條在 ψ 上等距、首尾相接的扇形。第 i 條的 J ≈ P[i+1] − P[i−1]；
- `jacobi_t1(Kt, ts)` — 沿測地線取樣的 K(t)（ts 等距）：J'' = −K J、J(0) = 0、J'(0) = 1，第一個零點（RK4 步長 2Δt，中點用樣本）。
- `cusp_count(t1, rel=1e-06)` — t₁(ψ)（週期、等距）的局部極值個數。
- `hp_ray(p, psi, t)` — 上半平面：從 p = (x₀, y₀) 沿歐氏方向角 ψ 出發的單位速率測地線在時間 t（吃陣列）的點 (…, 2)。
- `pseudo_ray(u0, v0, psi, t)` — 偽球面 (u, v)：x = v、y = eᵘ 之後就是半平面的測地線；ψ 的量法同 Rev（∂v 方向是 +x、∂u 是 +y）。
- `hyp_triangle(p=7, q=2, r=3)` — 角 π/p 在 A = 0、π/q 在實軸上的 B、π/r 在射線 arg = π/p 上的 C；第三邊 BC 是與單位圓正交的圓 (o, ρ)。
- `disk_fold(z, T, maxit=600)` — 把圓盤裡的點 z（複數陣列）用三面鏡（實軸、arg = π/p 的直線、圓 BC）摺回基本三角形。
- `sphere_fan(p, psis, ts, e1=None)` — 單位球從 p 射出的大圓：(k, len(ts), 3)。e1 是 p 點的切向基準（預設與 z 軸垂直的方向）。
- `holonomy(phi0)` — 
- `transport_angle(phi0, n=2000)` — ℝ³ 數值平行移動（dg_core.parallel_R3）沿緯線 φ₀ 一圈：從 e_φ 出發，回到原處時相對 e_φ 轉過的角（逆 e_φ→e_θ 量，模 2π）。
- `transport_frame_angle(phi0, theta)` — 沿緯線走到經度 θ 時，平行向量在 (e_φ, e_θ) 框架裡的角：α(θ) = −θ cos φ₀。
- `ico_vertices()` — 
- `h3_walls()` — (2,3,5) 基本三角形：5 次軸 P5（頂點）、3 次軸 P3（相鄰面的中心）、2 次軸 P2（邊的中點）；三面牆的單位法向朝內。
- `sphere_fold(X, W, maxit=60)` — 把單位向量 X (…, 3) 反覆鏡射到三面牆的正側；傳回 (摺好的點, 鏡射次數)。
- `h3_order()` — 三面牆的鏡射生成的矩陣群：(階, 鏡射個數)。
- `h3_mirrors()` — 15 面鏡子的單位法向（群裡每個鏡射 I − 2nnᵀ 的 n，取 n 的正負號固定）。
- `ico_coloring()` — 12 個頂點的 4 著色（相鄰頂點不同色；回溯法）。
- `torus_conj(k=720, L=9.3, n=4650)` — 環面外赤道上一點的扇形：沿赤道那條（ψ = 0）的第一共軛時間（應為 π√3，因為赤道上 K = 1/3）。
- `ellipsoid_conj(k=720, L=4.2, n=2100)` — 
- `numbers()` — 
- `check()` — 

## `combkit.gifsite`

combkit.gifsite —— 短片 → GIF → 離線網頁（純 Python＋ffmpeg，不需要 manim；場景的寫法見 combkit.draw.gif_base）。

常數：`CSS`、`JS`、`UI`

- `make_gif(mp4, gif, width=640, fps=15, colors=160)` — 
- `contact_sheet(mp4s, png, frac=0.45, tile='6x7', cell=320)` — 每段短片取 frac 處的一格，拼成總覽圖。
- `page(title, intro, sections, out, foot='', gif_dir='gifs', links=(), lang='zh')` — links = [(文字, 網址), ...]：導覽列最前面的外部連結（例如其他章、另一種語言）。
- `home(title, intro, chapters, out, lang='zh')` — 總目錄：chapters = [(標題, 相對網址, 一句話), ...]；intro 裡的字串可含 (文字, 網址) 變成連結。

## `combkit.gillis_bias`

gillis_bias.py（由 gillis_walk 的 codes\utils\gillis56.py 同步） —— Gillis (1956)〈Centrally biased discrete random walk〉的數學模組

常數：`SAGE_JSON`

- `gamma_exact(eps, N)` — γ_0..γ_N，精確分數（eps 給 Fraction）。對稱：只存 m≥0 的機率。
- `gamma_dp(eps, N)` — 浮點版 γ_0..γ_N（numpy，O(N^2)）。
- `gamma_hyper(eps, N)` — 式 (1.5)：F(ε/2+1, ε/2+1/2; 1; u) / F(ε/2, ε/2+1/2; 1; u) 的 u^n 係數。
- `gamma_riccati(eps, N, exact=True)` — 式 (4.6)。γ_0=1 時兩邊的 2εγ_N 抵銷：2Nγ_N=(1+2ε)S_{N−1}−ε−εΣ_{i=1}^{N−1}γ_iγ_{N−i}。
- `gamma_riccati_full(eps, N)` — 照印的 (4.6)（γ_N 兩邊都有）解出 γ_N，確認和簡化版相同。
- `B_integral(eps, z)` — 式 (2.20)。
- `B_series(eps, z, N=400)` — 
- `c_const(eps)` — γ_N ~ c(ε) N^{ε−1/2}（−1/2<ε<1/2）。由 (1.5) 在 u→1 的奇點（Gauss 公式）推得。
- `c2_coef(eps)` — 第二項：γ_N ≈ c N^{ε−1/2} [1 − κ N^{−(1/2−ε)}]，κ = (D1/D0) Γ(ε+1/2)/Γ(2ε)。
- `gamma_asym(eps, N, terms=2)` — 
- `c_const_raw(eps)` — 同上，未用倍元公式化簡的形式（第二種寫法）。
- `eps_crit(d)` — 
- `gamma_d(eps, d, N, g1=None)` — γ^{(d)}_0..N。把第 k 軸分出去：2N 步中有 2n 步落在第 k 軸（機率 C(2N,2n)(1/k)^{2n}((k−1)/k)^{2N−2n}）。
- `gamma_d_asym(eps, d, N, terms=2)` — d 維漸近：各軸約 N/d 對步；terms=2 時每軸乘上一維的第二項修正 (1 − κ (N/d)^{ε−1/2})。
- `gamma_d_exact(eps, d, N)` — 式 (4.23) 照字面：d^{−2N} Σ (2N)!/Π(2n_i)! Π γ_{n_i}（含 n_i=0）。
- `gamma_d_brute(eps, d, N)` — d 維格點上直接 DP（精確分數），用來核對 (4.23)。
- `Kd_const(eps, d)` — γ^{(d)}_N ~ 2^{1−d} c(ε)^d (N/d)^{−d(1/2−ε)}：各軸分到約 N/d 對步，且 d 個步數都要是偶數（機率 2^{1−d}）。
- `U_sum(eps, d, N=4000, g=None)` — U = Σ γ^{(d)}_n：前 N 項＋尾巴 Σ_{n>N} K n^{−s}（s = d(1/2−ε) > 1，用 Euler–Maclaurin 前兩項）。返回 (U, 返回機率 1−1/U)。
- `thm2_seq(lam, N)` — 
- `simulate(eps, d, pairs, walkers=200000, seed=1)` — 蒙地卡羅：回傳第 2n 步（n=1..pairs）在原點的比例。
- `path1d(eps, steps, seed=1)` — 一條一維 Gillis 路徑（位置 list，長 steps+1，從 0 出發），固定 seed。
- `dist_abs(eps, steps)` — 第 steps 步 |X| 的分布 q[0..steps]（eps 給 Fraction 則精確，否則浮點 numpy）。
- `bessel_abs_density(delta, t, r)` — δ 維布朗運動半徑在時間 t 的密度 f(r) = 2 r^{δ−1} e^{−r²/2t} / ((2t)^{δ/2} Γ(δ/2))。
- `axis_split(d, N)` — d=2：2N 步中第 1 軸分到 2n 步（且第 2 軸也是偶數）的條件機率 w[n] = C(2N,2n)/2^{2N−1}。d 只支援 2。
- `check(verbose=True)` — 

## `combkit.gillis_turn`

gillis_turn.py（由 gillis_walk 的 codes\utils\gillis.py 同步） —— Gillis (1960)〈A random walk problem〉的數學模組（純 Python：fractions、numpy、mpmath）。

常數：`DIRS`、`PAPER`、`SAGE_JSON`、`DIRS3`、`TURN3_C`、`TURN3_U`、`SRW3_U`

- `exact_A(a, rmax)` — 
- `first_return(a, rmax)` — F_r：前 r−1 步都沒回原點、第 r 步回原點的機率（回到原點的那些狀態每一步都拿掉）。
- `renewal_F(A)` — U = 1 + F U（U_r = A_r）⇒ F_r = A_r − Σ_{j<r} F_j A_{r−j}。
- `float_A(a, rmax)` — 回傳 (A, M2)：A[r] = 第 r 步在原點的機率，M2[r] = E[X_r² + Y_r²]。
- `legendre(n, x)` — 
- `q_poly(n, a)` — a^n P_n(β)，β = (a + 1/a)/2。遞迴：q_{k+1} = [(2k+1)(1+a²)/2 · q_k − k a² q_{k−1}]/(k+1)。
- `eq1(a, n)` — 
- `eq1_float(a, n)` — 浮點版（用 a^n P_n 的比例避免溢位）。
- `A4(a)` — 
- `a0_formula(n)` — 
- `kappa(a)` — 
- `signs_corr(a, kmax=4)` — 第 j 步與第 j+2k 步（同軸）的符號乘積期望值：精確列舉（從第 1 步起）vs (−a²)^k。
- `G_solve(t1, t2, z, a)` — 
- `G1_eq9(t1, t2, z, a, as_printed=False)` — 式 (9) 的 G_1。原文 e^{-iθ1} 那一項少了因子 cos θ2（as_printed=True 照原文印的算，會和解出來的不同）。
- `H_eq10(t1, t2, z, a)` — 
- `R_quad(z, a, M=256)` — 
- `R_lines(z, a, M=512, nmax=400)` — 式 (11) 的 7 行（等號連起來的 7 個式子），逐行數值。
- `R_series(z, a, nmax=400)` — 
- `R_ellipk(z, a)` — 
- `nicholson(n, nu)` — 
- `addition(n, th)` — 
- `darboux(n, a)` — 
- `asym13(n, a)` — 
- `monte_carlo(a, nwalk=200000, r=8, seed=1960)` — 
- `dist(a, r, tol=1e-12)` — 第 r 步的位置分布 {(x, y): 機率}（浮點 DP；r ≤ 200；小於 tol 的格點不列）。
- `turn_path(a, r, seed=1960, d0=None)` — 一條 r 步的路徑：(points, turns, dirs)。points 有 r+1 個格點（從原點起），
- `return_paths(r, d0=0)` — 第 1 步往 DIRS[d0]、第 r 步剛好在原點的所有轉彎序列：list of (turns, points)。
- `return_prob(a, r)` — 由 return_paths 加總的 A_r（精確分數；第三種算法）。
- `srw_dist(m)` — 二維簡單隨機走路（四方向各 1/4）m 步的位置分布 {(x, y): 機率}（精確分數）。
- `srw_A(n)` — 醉漢第 2n 步在原點：Σ_k (2n)!/(k!² (n−k)!²) / 16^n（k = 往東的步數）。
- `rot45(cell)` — (x, y) ↦ ((x+y)/2, (x−y)/2)：把 α=0 轉彎走路偶數步的格點（x+y 偶數）轉 45°、縮 1/√2，變成醉漢的格點。
- `cos_moment(j, M=64)` — ⟨cos^{2j} θ⟩（θ 在一圈上平均）：(梯形法數值, 精確 C(2j,j)/4^j)。M > 2j 時梯形法對三角多項式是精確的。
- `geom_avg(A, B, jmax=400)` — ⟨1/(A − B cos θ)⟩ 三種算法：(幾何級數 Σ_j A^{-1}(B/A)^{2j}⟨cos^{2j}⟩, 閉式 1/√(A²−B²), 梯形法數值)。
- `U_series(a, N)` — A_4n（n=0..N）的 numpy 陣列：q_n = a^n P_n(β) 一路遞迴，不重算；a=0 也可以（原在 notes/make_figs.py）。
- `renewal4(U)` — 只看 4 的倍數的續生方程式：U_n = Σ_{j=1..n} F_j U_{n−j}（U_0 = 1）⇒ F_4j（原在 notes/make_figs.py）。
- `survival(a, rs)` — Pr(T > r) = 1 − Σ_{r' ≤ r} F_{r'}，r 取 rs 裡每一個（浮點；式 (1) ＋ 續生反解，r ≤ 4·25000 約 1 秒）。
- `trunc_mean(a, R)` — E[min(T, R)] = Σ_{r<R} Pr(T > r)。R → ∞ 時約 R·π(1−a²)/((1+a²) log R)（續生＋Tauberian），所以 E T = ∞。
- `nbw_float(rmax)` — 不可回頭、可直走（3 個方向各 1/3）的走路：(A, M2)，A[r] = 第 r 步在原點的機率、M2[r] = E|X_r|²（浮點 DP）。
- `nbw_M2(rmax)` — E|X_r|²（原在 notes/make_figs.py）；閉式 2r − 1.5(1 − 3^{−r})：斜率 (1+1/3)/(1−1/3) = 2。
- `nbw_A(rmax)` — 第 r 步在原點的機率（r = 2 是 0：不能回頭；r ≥ 4 的偶數都 > 0）；πrA_r → 1（局部 CLT，醉漢是 2）。
- `nbw_exact(rmax)` — 同一個走法的精確分數 A_r（狀態＝位置＋方向的字典 DP；第二種算法，r ≤ 16 用）。
- `turn3_exact(rmax)` — 精確分數 A_r（狀態＝位置＋6 個方向的字典 DP；第一種算法，r ≤ 10 用）。
- `turn3_M2(rmax)` — 三維格子上的浮點 DP（狀態＝位置＋6 個方向）：(A, M2)。M2[r] = E|X_r|² 應恰好 = r（相鄰步的方向不相關）。rmax ≤ 40。
- `turn3_A(rmax)` — A_r，r = 0..rmax（numpy 陣列）。下一步的軸在另外兩軸中任選、正負號各半，正負號和軸的序列無關 ⇒
- `turn3_U_integral(z=1.0, dps=20)` — U(z) = Σ A_r z^r 用傅立葉（預解式）算。6×6 → 3×3：只看各軸的 cos θ_j，轉移 Q = (J − I)/2，
- `turn3_U_grid(z, M=32, full=False)` — U(z)（z < 1）在 M³ 個等距 θ 格點上平均（週期函數，梯形法指數收斂）。
- `turn3_return(rmax=1000, A=None)` — 回家機率 1 − 1/U(1)，U(1) = Σ_r A_r：部分和（turn3_A 到 rmax）＋ 尾巴。
- `srw3_return(dps=20)` — Pólya 三維醉漢的回家機率 1 − 1/U(1)，兩種算法：(Bessel 積分 ∫_0^∞ e^{−t} I_0(t/3)³ dt,
- `crossover_limit(x)` — 𝒜(x) = e^{−x} I_0(x/2)[I_0(x/2) + I_1(x/2)] = lim A_4n，α → 1、n(1−α²) = x 固定。
- `crossover_table(alphas, xs)` — {(a, x): (n, A_4n)}，n = round(x/(1−a²))，A_4n 用 eq1_float（n 到幾萬都行）。
- `eq1_mp(a, n, dps=40)` — 式 (1) 的 mpmath 高精度版（a 可為字串，例 "0.9999"）。
- `crossover_err(a, x, dps=40)` — α = a（字串）、n = round(x/(1−a²))：回傳 (n, x_實際 = n(1−a²), [A_4n − 𝒜(x_實際)]/(1−a²))。
- `slow_check()` — 三維常數的慢速核對（約 3 分鐘；check() 不跑）：TURN3_U 用兩種方法、SRW3_U 用兩種方法。
- `summary()` — 
- `check(verbose=True)` — 

## `combkit.graph_forms`

graph_forms.py —— 有名的圖（graphart）的數學：Petersen 圖、三次籠、Hoffman–Singleton 圖、廣義 Petersen 圖、

常數：`DATA`、`PHI`、`LCF`、`GP_GALLERY`、`CAGES`、`SPECTRA`、`SYMMETRY`、`SRG`、`RAMSEY`、`KNESER`、`SNARKS`、`WANT_AUT`

- `graph(n, E)` — 
- `adjacency(G)` — 
- `neighbors(G)` — 
- `degrees(G)` — 
- `complement(G)` — 
- `cycle(n)` — 
- `complete(n)` — 
- `circulant(n, S)` — 
- `lcf(n, code)` — 
- `gp(n, k)` — 
- `kneser_sets(n, k)` — 
- `kneser(n, k)` — 
- `petersen()` — 
- `coxeter()` — 
- `tietze()` — 把 Petersen 圖的一個頂點換成三角形。
- `hoffman_singleton()` — 
- `clebsch()` — 
- `shrikhande()` — 
- `rook(m, n)` — 
- `paley(p)` — 
- `schlafli()` — 27 條線：a_i、b_i（i = 0…5）、c_ij；交於一點的圖是 srg(27,10,1,5)，它的補圖是 Schläfli 圖。
- `flower_snark(n)` — 
- `golay()` — 擴張二元 QR 碼（長度 24，位置 0…22 與 ∞ = 23）。回傳 12 列的生成矩陣（GF(2) 的 int 位元）。
- `octads()` — 
- `s3622()` — 含 ∞（23）和 0 的 77 個 octad 去掉這兩點：點集 {1, …, 22} 上的 S(3,6,22)。x ↦ 2x mod 23 是它的 11 階自同構。
- `higman_sims()` — 頂點：0 = 新的點 ∗、1…22 = 點、23…99 = 77 個 hexad。∗ ~ 點；點 ~ 含它的 hexad；hexad ~ 不相交的 hexad。
- `gf16_log()` — 
- `gf16_ramsey()` — K16 的邊 {a, b} 著第 log(a ⊕ b) mod 3 色（a − b = a ⊕ b）。回傳三個色類的圖。
- `named_data()` — 
- `named(key)` — 
- `named_pos(key)` — 
- `distances(G)` — 
- `diameter(G)` — 
- `girth(G)` — 
- `spectrum(G, dec=6)` — 
- `srg_params(G)` — 
- `local_graph(G, v)` — v 的鄰域導出的子圖：(頂點數, 邊數, 連通分量數)。
- `aut_order(G)` — 
- `aut_orbits(G)` — 
- `chromatic_poly(G)` — 係數（由低次到高次）。a_j：把頂點分成 j 個非空獨立集的方法數（子集 DP，n ≤ 12）。
- `atlas7()` — 
- `chromatic_roots7()` — 853 個圖的色多項式的根（每個圖 7 個，含 0）。
- `clique_number(G)` — 
- `independence_number(G)` — 
- `colorable(G, k)` — k 著色（DSATUR 順序的回溯）；回傳顏色或 None。
- `chromatic_number(G)` — 
- `lovasz_coloring(n, k)` — 顏色 = min(S)（若 min(S) ≤ n − 2k），否則第 n − 2k + 1 色（剩下的集合都在 2k − 1 個元素裡，兩兩相交）。
- `edge_color_search(G, budget=0)` — 三次（或子三次）圖的邊著色：顏色 0、1、2，第 4 色（3）最多用 budget 次。每步挑選擇最少的邊（fail-first）。
- `edge3_colorable(G)` — 
- `edge_coloring(G, kmax=4)` — 回傳 (邊色, 第 4 色的邊數)：第 4 色用得最少的 4 邊著色。
- `ring(m, r=1.0, phase=math.pi / 2)` — 
- `layout_lcf(n)` — 
- `layout_gp(n, k, r2=0.55)` — 
- `layout_petersen_star()` — Kneser 標號的經典畫法：外圈 {a, a+1} 放在第 3a 個位置（相鄰的位置不相交），內圈 {i, i+2} 在 3(i−2) 的位置畫成五角星。
- `layout_petersen3()` — 以頂點 0 為中心的 3 重對稱畫法：3 個鄰居在內圈（間隔 120°）；距離 2 的 6 個點本身連成一個 6 圈，排成外圈六邊形；
- `layout_around(G, v, radii=(0.0, 0.45, 1.0))` — 以 v 為中心：鄰居在第一圈、距離 2 的在第二圈（排在它的鄰居旁邊）。
- `layout_hs(rq=0.56)` — Hoffman–Singleton：τ：P_{h,j} → P_{h,j+1}、Q_{i,j} → Q_{i,j+1} 是沒有不動點的 5 階自同構。
- `layout_coxeter()` — a_i 外圈、d_i 在 a_i 內側，b_i（{7/2} 星）、c_i（{7/3} 星）左右錯開。
- `layout_kneser(n, k)` — Kneser 圖 K(n, k) 的 n 重對稱畫法：集合 S 放在 Σ_{x∈S} e^{2πix/n} 的方向，半徑依軌道（x ↦ x+1）排成同心圓，
- `layout_hs100()` — Higman–Sims：∗ 在中心；22 點依 x ↦ 2x mod 23 的兩個軌道排兩圈；77 個 hexad 依同一個 11 階作用排 7 圈。
- `all_named()` — 
- `sage_input(path)` — 寫出 Sage 對照要用的圖（邊表）。
- `check(full=True)` — 

## `combkit.group_forms`

group_forms.py —— 小群的肖像（groupart）的數學：用乘法表表示有限群（階 ≤ 27）：循環群、二面體群、dicyclic 群、

常數：`DATA`、`ORDER8`、`ORDER12`、`ORDER16`、`ORDER27`、`CHARS`、`QUOTIENTS`

- **class `Group`** — 
  - `.mul(a, b)` — 
- `closure(gens, mul, e)` — 
- `cyclic(n, sid=None)` — 
- `metacyclic(m, n, r, c=0, name=None, sid=None, tex=None)` — ⟨a, x | a^m, x^n = a^c, x a x⁻¹ = a^r⟩，元素 a^k x^j。
- `dihedral(n, sid=None)` — 
- `dicyclic(n, sid=None)` — Dic_n（階 4n）：a^{2n} = 1、x² = a^n、x a x⁻¹ = a⁻¹。
- `semidirect(mods, A, n, name, sid=None, tex=None)` — (ℤ_{m1} × …) ⋊ C_n，C_n 的生成元以整數矩陣 A 作用。
- `direct(G, H, name, sid=None, tex=None)` — 
- `from_perms(gens, name, sid=None, tex=None)` — 
- `from_matrices(gens, mod, name, sid=None, tex=None)` — 
- `catalog()` — 
- `orders(G)` — 
- `classes(G)` — 
- `center(G)` — 
- `generated(G, S)` — 
- `subgroups(G)` — 
- `is_normal(G, H)` — 
- `subgroup_classes(G)` — 
- `maximal_cyclic(G)` — 
- `square_map(G)` — 
- `coset_order(G, N)` — 
- `character_table(G, seed=0)` — 
- `regular_gens(G)` — 
- `write_gap_input(path)` — 
- `check()` — 

## `combkit.hamilton`

hamilton.py —— Hamilton 路徑與 Hamilton 圈的數學（純 Python＋numpy，不 import manim；記作 HM）

常數：`SAGE_JSON`、`PHI`、`DODECA_HAMILTON`、`MOVES`

- `adj(n: int, edges)` — 
- `ham_cycles(n: int, edges, limit=None)` — 
- `ham_cycle(n: int, edges)` — 
- `ham_path(n: int, edges)` — 
- `is_hamiltonian(n: int, edges)` — 
- `is_traceable(n: int, edges)` — 
- `count_ham_cycles(n: int, edges)` — 
- `count_ham_paths_digraph(n: int, arcs)` — 
- `complete(n: int)` — 
- `cycle_graph(n: int)` — 
- `platonic(name: str)` — 
- `dodeca_hamilton()` — 
- `herschel()` — 
- `petersen()` — 
- `bipartition(n: int, edges)` — 
- `knight_graph(r: int, c: int)` — 
- `knight_tour(r: int, c: int, closed: bool=False, start: int=0, seed: int=1, tries: int=5000)` — Warnsdorff（每步走「還能走的格子最少」的那格，一樣多時隨機挑），不回溯、失敗就換亂數重來（固定種子，結果每次相同）。
- `cayley_s4()` — 頂點 = S₄ 的排列（SJ.sjt 的順序之外另編號），邊 = 相鄰對換。回傳 (n, edges, perms)。
- `line_graph(n: int, edges)` — 
- `connected(n: int, edges, removed=())` — 
- `is_eulerian(n: int, edges)` — 
- `is_biconnected(n: int, edges)` — 
- `degrees(n: int, edges)` — 
- `dirac(n: int, edges)` — 
- `ore(n: int, edges)` — 
- `closure(n: int, edges)` — 
- `rahman_kaykobad(n: int, edges)` — 
- `all_graphs(n: int)` — 
- `tournaments(n: int)` — 
- `is_strongly_connected(n: int, arcs)` — 
- `is_ham_digraph(n: int, arcs)` — 
- `ham_cycle_polynomial(W)` — 
- `check()` — 

## `combkit.harter_demos_selftest`

harter_demos_selftest.py —— 跑 combkit.harter_demos（Harter《PSDS》全書演示庫，第 1–8 章）每一個演示的核對


## `combkit.hatcher_demos_selftest`

hatcher_demos_selftest.py —— 跑 combkit.hatcher_demos（Hatcher《Algebraic Topology》演示庫）每一個演示的核對


## `combkit.hatcher_forms`

hatcher_forms.py —— hatcherart（etudiant／hatcher_ch01：Hatcher《Algebraic Topology》第 0–1 章，研究生 58 支演示）16 張桌布的數學。

常數：`HERE`、`SAGE_JSON`、`PI`、`HOPF_SPEC`、`HOMOTOPY`、`RHO`、`WORD_F7`

- `N()` — 
- `annulus_points(n=900, seed=1)` — 
- `annulus_flow(P, m=9)` — 
- `square_points(n=900, seed=2, hole=0.035)` — 
- `square_flow(P, m=9)` — 
- `square_edge(P)` — f₁(p) 落在上、下邊（a）→ 0，左、右邊（b）→ 1。
- `tooth_count(Q, method='fraction')` — 
- `comb_ball(eps, Q, p=(0.0, 0.5))` — 
- `word_info(kind, g)` — 
- `inv_stereo(P)` — 
- `sphere_cells(k, s=2.6)` — 
- `hopf_fibres(spec=HOPF_SPEC, n=220)` — 
- `pair_links(F)` — 
- `torus(u, v, R=2.0, r=0.8)` — 
- `bead_centres(n=5, R=2.0)` — 
- `lift(n, coeffs, m=1200)` — 
- `fta_image(r, m=2400)` — 
- `fta_radii()` — 
- `squash(w, s=0.35)` — 
- `globe_basis(azim, elev)` — 
- `limb_view(x, tilt=0.0)` — 視線方向 d ⟂ x（x 與 −x 在輪廓上）：回傳 (azim, elev) 讓 d 是 x 的某個垂直方向（tilt 轉動）。
- `mob(m, z)` — 
- `to_disc(z)` — 
- `psl2_edges(L=12)` — [(音節數, 最後一個音節 'S'|'U'|'V'（V = U²）, 矩陣 (a, b, c, d), 父的編號)]，從單位元開始。
- `psl2_points(E)` — 每條邊的兩端（圓盤座標）：γ(i)（ℤ₂ 的點，Farey 邊的中點）與 γ(ρ)（ℤ₃ 的點，三角形的中心）。
- `link_ab(name)` — 
- `knot_ab(m, n)` — 
- `earring_lengths(nmax=11, method='reduce')` — 
- `exp_sums(n)` — 
- `tree_path(w=WORD_F7, lam=0.47)` — 
- `trace(perms, w, v=0)` — 
- `schreier_words(perms=H.SCHREIER_PERMS)` — 
- `braid(M=None)` — 
- `plate_field(kind, X, Y)` — 
- `bs_layout(radius=7)` — 
- `bs_count_intervals(radius=7)` — 第二種算法：頂點 = 二進區間 [β, β + 2^{−L})（父 = 長度加倍的那個，子 = 兩半），從 [0, 1) 出發 BFS。
- `to_disc_at(z, z0)` — 
- `sage_input()` — 
- `check(verbose=True)` — 

## `combkit.hcore`

hcore.py —— Hatcher《Algebraic Topology》第 0–1 章：研究生 58 支演示選出的 H01–H08 的數學（純 Python，不 import manim）

常數：`PI`、`SUP`、`IRREPS`、`GROUPS`、`HOPF_PAIR`、`V_ALPHA_MAX`、`LIFT_COEFFS`、`FTA_COEFFS`、`_BU`、`TETRA`、`_LS`、`_S`、`_U`、`PRESENT`、`_T180`、`TREE_DIRS`、`SCHREIER_PERMS`

- `inv(w)` — 
- `reduce(w)` — 
- `cyclic_reduce(w)` — 
- `power(w, k)` — 
- `comm(x, y)` — 
- `word_tex(w, letters='abcdefghijklmnopqrstuvwxyz')` — 
- `word_str(w, letters='abcdefghijklmnopqrstuvwxyz')` — 
- `smith(M)` — Smith 標準形的對角線（整除鏈，含 1，0 在最後）。
- `exp_matrix(n, rels)` — 
- `abelianize(n, rels)` — 
- `ab_tex(n, rels)` — 
- `simplify(n, rels, max_len=600)` — Tietze 化簡：某生成元在某關係式裡只出現一次就解出來代掉（挑長度增加最少的）。
- `count_homs(n, rels, G)` — |Hom(⟨x₁…x_n | rels⟩, G)|：小的向量化窮舉，大的回溯＋傳播。
- `sym(n)` — 
- `alt(n)` — 
- `cyclic(n)` — 
- `perm_group(gens)` — 
- `dihedral(n)` — 
- `q8()` — 
- `frobenius_orientable(name, g)` — |Hom(π₁M_g, G)| = |G|^{2g−1} Σ_χ χ(1)^{2−2g}。
- `frobenius_nonorientable(name, h)` — |Hom(π₁N_h, G)| = |G|^{h−1} Σ_χ ν(χ)^h χ(1)^{2−h}。
- `wirtinger(curves, seed=0)` — 閉合 3D 折線（不重複首點）→ (弧數, Wirtinger 關係式, 交叉點)。隨機旋轉（種子 seed）後往 xy 平面投影。
- `chi(cells)` — 
- `surface_word(g)` — 
- `nonorientable_word(h)` — 
- `polygon_surface(word, method='uf')` — 多邊形依邊字黏合（e02）：角 i = 第 i 條邊的起點。method "uf"＝聯集–查找（研究生），"bfs"＝角的認同圖做廣度優先。
- `polygon_corners(n, radius=1.0)` — 正 n 邊形頂點（逆時針；第 0 條邊在正上方，和 e02 的畫法一樣）。
- `homology(cells, bd)` — 胞腔同調 H_k（整係數）：Betti 數與撓係數。bd[k] = ∂_k 的矩陣（C_k → C_{k−1}，形狀 c_{k−1} × c_k）。
- `betti_Q(cells, bd)` — 
- `cw_X_with_disks(n)` — 例 0.9 的 X：環面＋n 個經向圓盤（d12 的胞腔結構）：n 個 0-胞、n 條經線弧＋n 個經圓、n 塊環面＋n 個圓盤。
- `cw_necklace(n)` — Y：n 顆珠子，相鄰相切。n 個切點、每顆珠子一條弧（點 i → i+1）、每顆珠子一個 2-胞（沿弧來回黏，邊界 0）。
- `cw_wedge(circles, spheres)` — 
- `cw_S2_mod_S0()` — S²/S⁰：一個 0-胞（兩極黏起來）、經線 B 變成迴圈、一個 2-胞沿 B·B⁻¹ 黏。
- `cw_S2_plus_arc()` — X = S² ∪ 外面的弧 A：0-胞 N、S；1-胞 B（球面上的經線）、A；2-胞沿 B·B⁻¹。
- `cw_beads_on_circle(n)` — d12：圓上 n 個點各黏一個 S²（黏貼映射是常值）：n 個 0-胞、n 段弧、n 個 2-胞。
- `annulus_retract(P, t)` — d01：f_t(p) = p[(1−t) + t/|p|]，粗 O（1 ≤ r ≤ 2）收縮到細 O（r = 1）。
- `punct_square_retract(P, t)` — e01：單位正方形挖掉中心 c，從 c 往邊界徑向推（sup 範數）：f_t(p) = (1−t)p + t·b(p)。
- `comb_teeth(Q)` — 
- `comb_state(x, y, t1, t2)` — e09：先把齒壓下（t1），再把底邊滑到 0（t2）。(0, 0) 全程不動。
- `comb_pieces(eps, Q, method='fraction', p=(0.0, 0.5))` — 梳子空間 X（齒的分母 ≤ Q）與 B(p, ε) 的交有幾段（e09）。
- `delaunay(k, seed=15)` — 
- `delaunay_vef(k, method='count', seed=15)` — 
- `hopf_fibre(eta, phi, n=160)` — e03：S³ 上 h⁻¹(η, φ) = {e^{iψ}(cos η/2, e^{iφ} sin η/2)}，立體投影（從 z₂ = i）到 ℝ³。
- `hopf_map(z1, z2)` — 
- `linking_gauss(A, B)` — 閉合折線（不重複首點）的 Gauss 環繞積分（中點法）。
- `linking_crossings(A, B, seed=3)` — 第二種算法：隨機方向投影，兩條曲線之間交叉點的符號和的一半（符號照 wirtinger 的 sg；2026-11-16 起和 linking_gauss 同號，之前多了一個負號）。
- `v_alpha(t)` — 
- `v_angle(t, u)` — Prop 0.19 證明中 k_tu 的轉角：V 下方（u ≤ |2t−1|）與 u 無關，上方與 t 無關。
- `loop_angle(n, coeffs, s)` — 
- `lift_unwrap(theta)` — 
- `winding_integral(z)` — (1/2πi)∮dz/z（梯形法）。
- `fta_roots()` — 
- `fta_winding(r, method='unwrap', n=4000)` — 
- `bu_f(x)` — f05 的 f: S² → ℝ²（「溫度、氣壓」，研究生的 make_f(3)）。
- `sph(th, ph)` — 
- `bu_equator_winding(method='unwrap')` — 
- `bu_pair()` — f(x) = f(−x) 的點：格點找 |g| 最小，再用 Newton（scipy fsolve）收斂。回傳 (x*, f(x*))。
- `bu_pair_nelder()` — 第二種算法（研究生的做法）：Nelder–Mead 從多個起點最小化 |f(x) − f(−x)|²，取最好的。
- `tetra_label(x)` — 
- `ls_field(x)` — 
- `ls_labels(x)` — g03 的三個閉集 A₀, A₁, A₂：x 屬於 A_k ⇔ 第 k 個函數最大（種子 2）。
- `ls_pair(Nt=120, Np=240)` — Borsuk–Ulam 用在 f = (d₁, d₂)（到 A₁、A₂ 的距離）：找 f(x) = f(−x) 的格點，回傳 (x*, 同在的集合)。
- `view(P, azim, elev)` — 3D → (x, y, 深度)：azim、elev 用度（同 matplotlib view_init），深度 > 0 朝向觀者。
- `psl2_word_count(L=12, method='matrix')` — ℤ₂*ℤ₃ ≅ PSL₂(ℤ) 的約化字（≤ L 個音節）。matrix：實際乘出來數不同矩陣（g05）；formula：Σ(2^⌊k/2⌋ + 2^⌈k/2⌉)。
- `farey_triangles(depth=8)` — Farey 鑲嵌：從 (0, 1, ∞) 出發，跨過每條邊得到新三角形（新頂點 = 中位數 (a+c)/(b+d)）。
- `farey_count(depth=8, method='tree')` — 
- `to_disk(v)` — (p, q) ∈ P¹(ℚ) → 單位圓上的點（Cayley 變換 z ↦ (z − i)/(z + i)），回傳 (x, y)。
- `link_curves(name)` — g07 的四組曲線（閉合折線，180 點）。
- `link_homs(name, G, seed=0)` — 
- `torus_knot(m, n, N=None, R=2.0, r=0.85)` — g08：K(m, n) 在半徑 R、r 的環面上，經度方向 m 圈、經圓方向 n 圈（N×3，不重複首點）。
- `knot_hom_counts(m, n, G, method='presentation')` — 
- `earring_word(n)` — 
- `tree_words(depth)` — 
- `tree_pos(w, lam=0.47)` — 
- `reduced_word_count(n, method='enum')` — 
- `transitive_pairs(n)` — 
- `subgroup_count(n, method='enum', k=2)` — F_k 中指數 n 的子群數。enum：可遞置換對 / (n−1)!（f09）；hall：M. Hall 遞迴 a_n = n(n!)^{k−1} − Σ ((n−j)!)^{k−1} a_j。
- `cover_reps(n)` — 連通 n 葉覆蓋的同構類代表（置換對，同時共軛下取最小）。
- `class_count(n, method='canon')` — 
- `is_normal_pair(pair)` — 
- `monodromy(method='newton')` — g16：p(z) = z³ − 3z，分歧值 w = ±2；繞 +2、−2 的迴圈在纖維 p⁻¹(0) = {−√3, 0, √3} 上的置換。
- `schreier_tree(perms=SCHREIER_PERMS)` — BFS 極大樹（樹邊 (v, 生成元)）與剩下的邊（Schreier 生成元）。邊 (v, g) 從 v 走到 perms[g][v]。
- `plate_sdf(x, y, kind='M11')` — g17 的平板（負值 = 板內）：M11 = 中心圓環＋5 條手臂各 2 個洞；M3 = 一排 3 個洞。
- `plate_holes(kind='M11', n=701)` — 
- `plate_outlines(kind='M11', n=401)` — 平板邊界的等高線（折線串列，每條 (N, 2)），給畫圖用。
- `commuting_pairs(G)` — 
- `free_classes(G, method='orbits')` — T² → K(G,1) 的自由同倫類 = 交換對在共軛下的軌道數（g21）。
- `bs_tree(radius=7)` — BS(1,2) 的 Bass–Serre 樹：頂點 = 陪集 (x ↦ 2^level·x + c)⟨a⟩（g22），從根出發半徑 radius 的球。回傳 (V, E)。
- `bs_spot(level, r)` — 畫圖用：第 level 層、餘數 r 的頂點位置（位元反轉排列，g22）。
- `screen_numbers()` — 
- `check(verbose=True)` — 

## `combkit.heap_perm`

heap_perm.py —— Heap 演算法（1963）的數學（純 Python，不 import manim；記作 HP）

常數：`SAGE_JSON`、`WIKI_EXTRA`、`WIKI_N4_TRACE`、`WIKI_N5_TRACE`

- `heap_recursive(n: int)` — 
- `heap_iterative(n: int)` — 
- `heap_swaps(n: int)` — 
- `nonadjacent_swaps(n: int)` — 
- `is_prefix(n: int)` — 
- `heap_loopk(A: list, k: int, log=None)` — 
- `final_state(n: int)` — 
- `loopk_swaps(n: int)` — 
- `parity_alternates(seq)` — 
- `wheel_rows(n: int)` — 
- `check()` — 

## `combkit.hedge_forms`

hedge_forms.py —— Chern–Simons 刺蝟（hedgeart）用的幾何與數字（numpy；不 import manim）。

常數：`SAGE_JSON`、`PI`、`SPEC_PAIR`、`SPEC_TRIAD`、`ADD_N`、`ADD_C`、`HOL_A`、`E3`、`HOL_LAM`

- `qmul(a, b)` — 
- `qconj(a)` — 
- `qmat(q)` — 
- `profile(rho, prof='smooth')` — 1 − f/(nπ) 的形狀：lin = ρ（cs_core 的 f = nπ(1 − ρ)）；smooth = 3ρ² − 2ρ³（兩端斜率為 0，乘積的密度才連續）。
- `profile_d(rho, prof='smooth')` — 
- `profile_inv(u, prof='smooth')` — profile 的反函數（u ∈ [0, 1]）：smooth 用三次方程的三角解 ρ = ½ + cos((arccos(1 − 2u) − 2π)/3)。
- `hedge_q(X, n, c=(0.0, 0.0, 0.0), R=1.0, prof='smooth')` — 
- `field_q(X, spec, prof='smooth')` — 
- `spines(X, n, c=(0.0, 0.0, 0.0), R=1.0, prof='smooth')` — 
- `density(X, spec, h=0.0001, prof='smooth')` — 
- `density_radial(r, n, R=1.0, prof='smooth')` — 單一刺蝟：ρ(r) = f'(r) sin² f / (2π² r²)，f = nπ(1 − P(r/R))。
- `degree3d(spec, N=160, L=None, prof='smooth')` — 
- `adj(q, v)` — 
- `hopf(X, spec, prof='smooth')` — 
- `fiber_base(p)` — 
- `fiber_curves(p, n, m=1200, R=1.0, prof='smooth')` — 
- `linking(C1, C2)` — 閉曲線 C1、C2（(m,3)）的 Gauss 環繞數 (1/4π)∮∮ (r1 − r2)·(dr1 × dr2)/|r1 − r2|³（中點法）。
- `fiber_points(lat=(0.55, 1.15, 1.7, 2.35), nlon=8)` — S² 上 len(lat) 圈緯度（極角，弧度）× nlon 個經度的點；回傳 [(極角編號, 經度編號, p)]。
- `lens_values(p)` — 
- `fricke(x, y, z)` — 
- `pants_density(t1, t2, th)` — 
- `hol_path(lam, m=2000)` — 回傳 (m + 1, 4) 的 g(s)，s = 0..1；g' = −λ a(s) g（四元數 RK4）。
- `stereo(q)` — 
- `numbers()` — 
- `check()` — 

## `combkit.hopf`

hopf.py —— hopf_alg 的數學模組（不需要 manim）：有限維 Hopf 代數的結構常數、檢查公理、解出對極，以及維基條目裡的每一個例子。

常數：`TOL`、`S3_ELEMENTS`、`SWEEDLER_MUL`、`POINCARE`、`LIE_DIM`、`REP_C`、`REP_X`

- `close(a, b)` — 
- `nice(z)` — 複數 → 印出來好看的數（整數、實數或複數）。
- **class `FinHopf`** — 
  - `.vec(i)` — 
  - `.el(name)` — 
  - `.mul(a, b)` — 
  - `.comul(a)` — 
  - `.mul2(T, U)` — 
  - `.counit(a)` — 
  - `.antipode(a)` — 
  - `.etaeps()` — 
  - `.conv(F, G)` — (F⋆G)(e_i) = Σ delta[i,j,k] F(e_j) G(e_k)。
  - `.axioms()` — 
  - `.is_hopf()` — 
  - `.is_comm()` — 
  - `.is_cocomm()` — 
  - `.solve_antipode()` — id⋆S = η∘ε 與 S⋆id = η∘ε 對 S 是線性的：寫成 (2d², d²) 的方程組。回傳 (S, rank)。
  - `.antihom_S()` — S(ab) = S(b)S(a) 對所有基底。
  - `.S_order(kmax=24)` — 
  - `.dual()` — H*：乘法來自 Δ 的轉置、餘乘法來自 ∇ 的轉置；單位 = ε、餘單位 = 1、對極 = Sᵀ。
  - `.group_likes(values=(0, 1, -1))` — 
  - `.primitives()` — 
  - `.is_hopf_sub(vectors)` — 
  - `.terms(T)` — 
  - `.name_of(v)` — 
- `cyclic(n)` — Z_n：元素 0…n−1、名字 g^k。回傳 (元素, 乘法, 名字)。
- `S3()` — S3：元素是 (0,1,2) 的排列，(p∘q)(i) = p(q(i))；名字 e、(12)、(13)、(23)、(123)、(132)。
- `group_algebra(G, name='KG')` — 
- `function_algebra(G, name='K^G')` — 基底 δ_g（在 g 是 1、其他是 0 的函數）：δ_gδ_h = [g=h]δ_g，Δδ_g = Σ_{ab=g} δ_a⊗δ_b，ε(δ_g) = [g=e]，S(δ_g) = δ_{g⁻¹}。
- `set_group_check(G)` — 集合版：Δ(x) = (x, x)，再 (S×id)、再相乘 → x⁻¹x = e（每一個 x 都一樣），另一邊 xx⁻¹ = e。
- `taft(n, names=None)` — g^a x^b 的指標 a + n·b。q = e^{2πi/n}；n = 2 時 q = −1，就是 Sweedler 的四維 Hopf 代數。
- `sweedler()` — 
- `wiki_connecting_axiom(H, S)` — 維基寫的 ν_k^{ij} τ_j^m μ^n_{im} = ν_k^{jm} τ_j^i μ^n_{im}：只說 id⋆S = S⋆id，沒說兩邊都等於 η∘ε。
- `binom_coproduct(n)` — 
- `antipode_poly_check(n)` — Σ_k C(n,k) S(x^k) x^{n−k} = Σ_k C(n,k)(−1)^k x^n = 0（n ≥ 1）。
- `exp_grouplike(N)` — e^{tx} = Σ t^n x^n / n!：Δ(e^{tx}) 的 x^i⊗x^j 係數 = C(i+j,i)/(i+j)! = (1/i!)(1/j!)，所以 Δ(e^{tx}) = e^{tx}⊗e^{tx}。
- `char_p_frobenius(p)` — 
- `shuffle_delta(w)` — Δ(字) = Σ_{位置子集 I} w_I ⊗ w_{I^c}（字母是本原元素：Δa = a⊗1 + 1⊗a）。回傳 {(左, 右): 係數}。
- `T_antipode(w)` — 
- `words_check(alphabet=('a', 'b'), L=4)` — 長度 ≤ L 的字：Δ(uv) = Δ(u)Δ(v)、餘結合、對極公理 Σ S(w₁)w₂ = ε(w)；交換 ⟺ 只有一個字母。
- `commutator_primitive()` — [a,b] = ab − ba 也是本原的：Δ(ab − ba) = (ab − ba)⊗1 + 1⊗(ab − ba)。
- `e_list(xs, K)` — e_0 … e_K：∏(1 + x t) 的係數。
- `h_list(xs, K)` — h_0 … h_K：∏ 1/(1 − x t) 的係數。
- `p_list(xs, K)` — 
- `alphabet_split_check(xs, ys, K)` — 把變數分成兩堆 x、y：h_k(x∪y) = Σ h_i(x)h_{k−i}(y)；e 一樣；p_k(x∪y) = p_k(x) + p_k(y)（本原）。
- `eh_identity(xs, K)` — Σ_{i=0}^{k} (−1)^i e_i h_{k−i} = 0（k ≥ 1）：這正是對極公理 Σ S(h_i) h_{k−i} = 0。
- `antipode_h(K=6)` — 在 Q[h_1, h_2, …] 裡由對極公理遞迴解 S(h_k)，再和 (−1)^k e_k（用 h 表示）比較。回傳 S(h_1..h_K) 的 sympy 式子。
- `poincare(name)` — ∏(1 + t^d) 的係數串列（第 k 個 = dim H^k）。
- `graded_square_coeff(deg)` — (x⊗1 + 1⊗x)² 裡 x⊗x 的係數：(x⊗1)(1⊗x) + (1⊗x)(x⊗1) = (1 + (−1)^{deg·deg}) x⊗x。奇數次 → 0（和 x² = 0 相容）。
- `power_cross_coeff(k, p=0)` — y 是偶數次本原元：Δ(y^k) 裡 y^{k−1}⊗y 的係數 = k（特徵 p 時取 mod p）。不為 0 ⇒ y^{k−1} ≠ 0 推得 y^k ≠ 0。
- `hopf_theorem_check()` — 
- `connected_counterexample()` — 維基的 Hopf 定理少了「連通（A⁰ = K）」：KZ₂ 放在 0 次是有限維、交換、餘交換，卻不是外代數（1 − g 不冪零）。
- `sweedler_rep(H=None)` — ρ(c^a x^b) = ρ(c)^a ρ(x)^b；回傳 [ρ(1), ρ(c), ρ(x), ρ(cx)]。
- `is_rep(H, rho)` — 
- `tensor_rep(H, r1, r2)` — a·(m⊗n) = Δ(a)(m⊗n) = Σ a₁m ⊗ a₂n。
- `dual_rep(H, r)` — (a·f)(m) = f(S(a)m)：矩陣是 ρ(S a) 的轉置。
- `evaluation_checks()` — M*⊗M → K（f⊗m ↦ f(m)）是模同態；M⊗M* → K（m⊗f ↦ f(m)）不是。回傳 (左邊成立, 右邊成立, 反例 a 的名字)。
- `matrix_groupoid(n)` — 基底 e_ij（指標 i·n + j）：e_ij e_kl = δ_jk e_il；Δe_ij = e_ij⊗e_ij；ε(e_ij) = 1；S(e_ij) = e_ji。
- `weak_checks(n=2)` — 
- `self_test()` — 

## `combkit.impact_pendulum`

impact_pendulum.py —— 彈簧磚塊（質量 m）下面掛單擺 m2，被天花板上的另一個單擺 m1 撞擊：混合（hybrid）系統

常數：`PAR`、`S0`

- **class `ImpactPendulum`** — 
  - `.mass_matrix(q)` — 
  - `.forces(q, qd)` — 
  - `.gap(q)` — 
  - `.gap_grad(q)` — 
  - `.rhs(t, s, K=0.0)` — 
  - `.energy(s)` — 
  - `.impact(s)` — 
  - `.simulate(s0=S0, T=12.0, dt_out=0.01)` — 
  - `.simulate_penalty(s0=S0, T=4.0, K=200000.0, dt_out=0.01)` — 
  - `.positions(s)` — 
- `check()` — 

## `combkit.implicit_extremum`

implicit_extremum.py（由 apostol_ma 的 codes\utils\ma_implicit.py 同步）—— Apostol《Mathematical Analysis》第 13 章 Implicit Functions and Extremum Problems 的數學（場景記作 IM：from combkit import implicit_extremum as IM）

常數：`SAGE_DIR`、`PI`、`S2`、`S3`、`R1301`、`R1302`、`R1303`、`R1304`、`R1305`、`R1306`、`R1307`

- `det2(A)` — 
- `det3(A)` — 
- `cramer(A, b)` — 
- `jac(F, p, h=1e-06)` — 
- `jdet(F, p)` — 
- `newton(F, x0, y, steps=40)` — 
- `hess(f, p, h=0.0001)` — 
- `classify(A, B, C)` — 
- `minors(M)` — 
- `poly_area(pts)` — 
- `f_sq(x, y)` — 
- `f_exp(x, y)` — 
- `f_fold(x, y)` — 
- `f_polar(r, t)` — 
- `g_polar(x, y)` — 
- `F_circle(x, y)` — 
- `F_quint(x, y)` — 
- `g_quint(x)` — 
- `f_book(x, y)` — 
- `f_cubic(x, y)` — 
- `e8a(x, y)` — 
- `e8b(x, y)` — 
- `e8c(x, y)` — 
- `e8d(x, y)` — 
- `q_ell(x, y)` — 
- `card_values(code)` — 
- `check()` — 

## `combkit.infinite_series`

infinite_series.py（由 apostol_ma 的 codes\utils\ma_series.py 同步）—— Apostol《Mathematical Analysis》第 8 章 Infinite Series and Infinite Products 的數學（場景記作 SE：from combkit import infinite_series as SE）

常數：`SAGE_DIR`、`PI`、`GAMMA`、`LOG2`、`ZETA2`、`ZETA_HALF`、`PHI`、`R801_N`、`R801`、`R802`、`R803`、`D_N`、`R804`、`R805`、`R806`、`R807`、`EX828`、`R808`、`R809`、`PRIMES`、`R810`、`SE_ROWS`、`SE_COLS`、`SE_BOARD`、`SE_STAGES`

- `partial(terms)` — 
- `H(n)` — 
- `Hf(n)` — 調和數（浮點，大的 n 用 mpmath.harmonic）。
- `cesaro(sums)` — 
- `floor_(x)` — 
- `ex1(n)` — 
- `tail_sup(f, n, horizon=400)` — 
- `tail_inf(f, n, horizon=400)` — 
- `ex4(n)` — n² sin²(nπ/2)：奇數 n² 、偶數 0（精確）。
- `ex87f(n)` — 
- `ex813(n_terms)` — 
- `fib(n_terms)` — 
- `altharm_terms(n)` — 
- `d_n(n)` — 
- `kempner_block(k)` — 
- `nfact_ratio(n)` — 
- `odd2(n)` — 非書上：a_n = 2^{(−1)^n − n}。
- `abel_identity(a, b, n)` — (9)：Σ_{k≤n} a_k b_k 與 A_n b_{n+1} − Σ A_k(b_{k+1} − b_k)（a、b 是 1 起算的函數）。
- `unit_walk(x, n)` — 
- `walk_circle(x)` — 
- `alt_sq(n)` — 
- `rearr_pq(p, q, blocks)` — 交錯調和：p 個正項接 q 個負項，重複 blocks 次的部分和。
- `riemann_greedy(lo, hi, n_terms)` — Riemann 重排（交錯調和）：部分和超過 hi 就改加負項、低於 lo 就改加正項。回傳 (項的串列, 部分和, 每輪的 (正項數, 負項數))。
- `f_pq(p, q)` — 
- `f_iter(m, n)` — 
- `f_geo(m, n)` — 
- `arrangement_sums(f, order, checkpoints)` — 
- `diag_order(K)` — 
- `square_order(P)` — 
- `cauchy(a, b, n)` — Cauchy 乘積的 c_0..c_n（a、b 是 0 起算的串列或函數）。
- `d_div(n)` — 
- `prod_partial(factors)` — 
- `card_values(code)` — 
- `check()` — 

## `combkit.ising_forms`

ising_forms.py —— 二維 Ising 模型（isingart）的數學：Swendsen–Wang 叢集演算法、棋盤式 Metropolis（淬火）、

常數：`DATA`、`CACHE`、`TC`、`KC`、`FK_L`、`TRIO`、`TRIO_L`、`QUENCH`、`PEIERLS`、`DOS_LS`、`LY_L`、`LY_TS`、`BINDER_LS`、`BINDER_TS`、`CORR_L`

- `sw_step(S, beta, rng)` — 
- `sw_run(L, T, sweeps, seed=0, start=None)` — 
- `cached_sw(name, L, T, sweeps, seed)` — 
- `quench(L, T, sweeps, seed=0)` — 
- `dos(L, with_m=False)` — 環面 L × L 的 g(B)（with_m 時是 g(B, n↓)）。逐點加入自旋的轉移矩陣：第 0 列 s0 固定，狀態是最後 L 個自旋。
- `dos_list(L)` — 
- `logZ_from_dos(L, K)` — 
- `kaufman_logZ(L, K)` — Kaufman (1949)：m = n = L 的環面。Z = ½(2 sinh 2K)^{N/2} Σ_{i=1}^4 Z_i。
- `onsager_f(K)` — −βf = ½ ln 2 + (1/2π)∫₀^π ln[cosh²2K + (1/k)√(1 + k² − 2k cos 2θ)] dθ，k = 1/sinh²2K。
- `onsager_u(T)` — 
- `onsager_c(T, h=0.0001)` — 
- `onsager_m(T)` — 
- `exact_c(L, T)` — 由 g(B) 算比熱（每個格點）：c = (⟨E²⟩ − ⟨E⟩²)/(N T²)。
- `fisher_zeros(L)` — 
- `lee_yang_zeros(L, T)` — 
- `mccoy_wu(N)` — 
- `diag_corr(S, nmax)` — 
- `binder(L, Ts=BINDER_TS, sweeps=3000, burn=300, seed=0)` — 
- `check()` — 

## `combkit.kac`

kac.py —— Kac (1974)「A stochastic model related to the telegrapher's equation」的數學（純 Python，不 import manim）

常數：`_K`

- `discrete_walk(n_paths, n_steps, a=A0, dt=0.1, v=V0, rng=None, both=True)` — 位置（以格點數為單位）陣列 (n_paths, n_steps+1)。第一步往初始方向；both=True 時一半往左出發。
- `recursion(phi_vals, n_steps, p)` — (8)(9)：F_n^+(x) = (1−p)F_{n−1}^+(x+vΔt) + p F_{n−1}^−(x+vΔt)，F^- 對稱。回傳 (Fp, Fm)，形狀 (n+1, len)。
- `forward_probs(n, p)` — 從原點往右出發、走 n 步後（位置 k, 目前方向 ±）的機率：前向機率流（和後向遞迴獨立的算法）。
- `mean_disp(n, p)` — E[S_n]/(vΔt) = Σ_{k=0}^{n−1} (1−2p)^k（從右出發）。
- `telegraph_multiplier(xi, t, a=A0, v=V0)` — 
- `Fpm_multiplier(xi, t, a=A0, v=V0)` — (11)(12) 的模態 e^{−iξx}：d/dt (u⁺,u⁻) = M (u⁺,u⁻)，M = [[−iξv−a, a],[a, iξv−a]]，初值 (1,1)。
- `solve_fourier(phi, x, t, a=A0, v=V0)` — 
- `heat_kernel(x, t, D)` — 
- `heat_mass_outside(v, t, D)` — 熱方程（點源）跑到光錐 |x| > vt 外的質量。
- `green(x, t, a=A0, v=V0)` — 連續部分 p(x,t) = (a e^{−at}/2v)[I₀(aρ) + (t/ρ) I₁(aρ)]，ρ = √(t² − x²/v²)，|x| < vt。
- `atom_weight(a, t)` — 
- `green_mass(t, a=A0, v=V0)` — 連續部分的總質量（數值積分）＋兩個原子：應為 1。
- `poisson_pmf(k, a, t)` — 
- `parity_mean(a, t)` — 
- `randomized_time(a=A0, t=1.0, n=10000, rng=None)` — 
- `kac_mc(phi, x, t, a=A0, v=V0, n=200000, rng=None)` — Kac 公式 (26) 的蒙地卡羅：½⟨φ(x+vT)⟩ + ½⟨φ(x−vT)⟩。回傳 (估計, 標準誤)。
- `mu1(t, a=A0)` — 
- `mu2(t, a=A0)` — 
- `msd(t, a=A0, v=V0)` — 
- `mu_n_exact(n)` — μ_n(t) = n!·L⁻¹[S^{−p}(S+2a)^{−q}]（(43)）：sympy 部分分式後逐項反變換。回傳 sympy 式子（符號 t、a）。
- `mu_n(n, t, a=A0)` — 
- `laplace_g(S, xi, a=A0, v=V0)` — 
- `tele2d_radial(r, t, s2=0.02, a=A0, v=V0)` — 二維電報方程、高斯初值（每方向變異數 s2）、零初速：F(r) = ∫ k J₀(kr) Φ(k) m(k,t) dk / 2π。
- `wave2d_radial(r, T, s2=0.02, v=V0)` — 
- `screen_numbers()` — 每一個上畫面或進導讀的數字（a = v = 1 除非另註）。
- `check()` — 

## `combkit.kac_forms`

kac_forms.py —— kacart（醉漢與電報，etudiant／kac_telegraph）的數學。純 Python，不 import manim。

常數：`HERE`、`SAGE_JSON`、`GRID_P`、`BF_T`、`STRIP_A`、`RIDGE_A`、`RIDGE_XI`、`WAKE_T`、`MSD_A`、`SUM_Q`、`_LX`、`_CX`、`_HX`、`DISC_R`

- `walks(n_paths, n_steps, p, seed)` — 
- `runs(path)` — 
- `keep_prob(p, n)` — 
- `fpm_hat(xi, t, a=A, v=V)` — 
- `fpm_solve(phi, x, t, a=A, v=V)` — F⁺、F⁻（實數）。t 是一串時刻時回傳 (len(t), len(x))。
- `lat_phi(x)` — 
- `lattice_vs_pde(dt)` — 回傳 (格點 x, 遞迴 F⁺, 遞迴 F⁻, 精確 F⁺, 精確 F⁻, 最大誤差)。
- `comb_phi(x)` — 
- `fg_rows(ts, xs, chunk=200)` — F = (F⁺+F⁻)/2、G = (F⁺−F⁻)/2 在時刻 ts、位置 xs 的值 (len(ts), len(xs))。
- `right_start(x, t, a=A, v=V)` — 全部往右出發：ρ⁻ = (a e^{−at}/2v) I₀(ar)，ρ⁺ 的連續部分 = (a e^{−at}/2v) (vt + x)/(vr) I₁(ar)，r = √(t² − x²/v²)。
- `backward_F(x, t, a=A, v=V)` — φ = δ：F⁺(x, t) = p_R(−x)、F⁻(x, t) = p_R(x)（連續部分；F⁺ 的原子在 x = −vt、F⁻ 的在 +vt，各重 e^{−at}）。
- `G_point(x, t, a=A, v=V)` — 
- `hill_phi(x)` — 
- `strip_rows(a, ts, xs, chunk=300)` — 
- `mult_rows(xis, ts, a=RIDGE_A)` — 
- `mult_real(xi, t, a=A, v=V)` — 第二種算法：過阻尼 cosh/sinh、臨界 (1 + at)、振盪 cos/sin，全用實數。
- `poisson_rows(M=CLOCK_M, a=A, t=CLOCK_T, seed=9, kmax=9)` — {k: [每列的碰撞時刻（排序）]}；列數 round(M·P(N(t) = k))。給定 N = k 時碰撞時刻是 k 個均勻次序統計量。
- `dice_exact(x, lo=1.0, hi=2.0)` — F(x, 2) = P(x + vT ∈ [lo, hi])（T 對稱）：連續部分的累積積分＋落在區間裡的原子（閉區間）。
- `dice_mc(n, seed=None)` — 同一批隨機化時間算所有 x（共用亂數）：回傳 (xs, 估計, 標準誤)。
- `swarm(n=2400, seed=77)` — 
- `coin_rows(n=14, seed=11, a=A, dt=COST_DT, t=COST_T)` — 離散法：每列 t/Δt 個亂數 u_k，u_k < aΔt 就掉頭。回傳 [(方向序列 (steps,), 掉頭的位置)]。
- `clock_rows(n=14, seed=12, a=A, t=COST_T)` — Poisson 法：每列一串指數分布的等待時間，加到超過 t 為止。回傳 [(碰撞時刻, 最後一個（超過 t 的）時刻)]。
- `draws_per_path(n=40000, seed=5, a=A, t=COST_T)` — Poisson 法每條路徑用掉的亂數個數（= N(t) + 1）的蒙地卡羅平均與標準誤。
- `heat_out(t, a=A, v=V)` — 
- `msd_cross(a, v=V)` — 
- `partial_sums(q, n=40, S=1.0)` — 
- `cobweb(q, n=60, bound=3.0)` — s_{n+1} = 1 − q s_n（S = 1）的蛛網圖：(s₀, s₀) → (s₀, s₁) → (s₁, s₁) → …；|s| > bound 就停。
- `disc_profiles()` — 
- `fft2_min(kind, t=0.5, s2=0.02, n=1024, L=6.0)` — 第二種算法：二維 FFT（格子 n×n、[−L, L)²）直接解，回傳 (最小值, 最小值所在的半徑)。
- `NUM()` — 
- `fmt3(v)` — 三位有效數字（畫面用）。
- `check()` — 

## `combkit.kin_boltz`

kin_boltz.py —— Tong《Kinetic Theory》第 2 章前半（§2.1–2.3：Liouville、BBGKY、Boltzmann 方程、H 定理）的數學（純 Python，不 import manim）。

常數：`KB`、`AR`、`DB_EXAMPLE`、`PENDULUM_DEMO`

- `summary_a()` — 
- `fn_norm(N, n)` — 
- `square(center=(0.0, 0.0), side=0.5, n=400)` — 
- `flow(system, pts, t, gamma=0.5)` — 
- `blob_frames(system, center, side, npts, ts, gamma=0.5)` — 一團點（正方形邊界 npts 點）在各時刻 ts（tuple）的位置：list of (npts, 2)。畫動畫用，一次積分。
- `shoelace_area(pts)` — 
- `divergence(system, gamma=0.5)` — 
- `jacobian_det(system, x0, t, gamma=0.5)` — 
- `elastic_collision(v1, v2, nhat)` — 
- `invariants(v1, v2, w1, w2)` — 
- `db_ratio(logf, v1, v2, w1, w2)` — 
- `b_of_theta(theta, R=1.0)` — 
- `dsigma_domega(R=1.0)` — 
- `dsigma_numeric(theta, R=1.0, h=1e-06)` — |d(b^2)/d cos(theta)| / 2，數值微分。
- `scatter_mc(n, R=1.0, seed=0)` — 
- `broadwell_rate(n, k=1.0)` — 
- `broadwell_exact(a0, t, k=1.0)` — 
- `broadwell_ode(a0, ts, k=1.0)` — 
- `H_broadwell(a, b)` — 
- `H_coarse(speeds, dv=0.1, vmax=4.0)` — 
- `md_relax(n_seeds=20, tmax=3.0, dt=0.05)` — 
- `md_reverse(tstar, seed=1, dt=0.05, record=True)` — 
- `kac_ring(N=500, m=50, steps=1000, seed=0, reverse_at=None)` — 
- `kac_stosszahl(mu, t)` — 
- `check(fast=False)` — 

## `combkit.kin_bump`

kin_bump.py —— Tong《Kinetic Theory》第 1 章 Things Bumping Into Other Things 的數學（純 Python，不 import manim）。

常數：`KB`、`AMU`、`ATM`、`N2`、`AR`、`COS2_INTEGRAL`、`REAL`

- `maxwell(v, T, m)` — 
- `mean_speed(T, m)` — 
- `rms_speed(T, m)` — 
- `rel_speed_rms(T, m)` — 
- `mean_rel_speed(T, m)` — 
- `moment_quad(k, T, m)` — 
- `sample_speeds(n, T, m, rng=None)` — 
- `number_density(P, T)` — 
- `mean_free_path(n, d, dim=3, moving=False)` — 
- `relaxation_time(l, vrel)` — 
- `survival(t, w)` — 
- `tau_at_T(T, n=None, d=N2['d'], m=N2['m'])` — 
- `walk_exact(N, m)` — 
- `walk_gauss(N, m)` — 
- `diffusion_kernel(x, t, D, dim=1)` — 
- `D_random_walk(l, tau, dim=3)` — 
- `rms_displacement(D, t, dim=3)` — 
- `eta_kinetic(m, n, l, vbar)` — 
- `eta_angle_quad(m, n, l, T)` — 第二法：動量流 = n ∫d^3v f(v) (v cos th) · m (l cos th)（每單位速度梯度），對 v 與 th 直接積分。
- `kappa_kinetic(cV, l, vbar)` — 
- `diffusion_estimates(m, n, l, vbar)` — 
- `summary()` — 
- `maxwell2d(v, v2=1.0)` — 
- `disk_theory(N=50, L=1.0, d=0.03, v2=1.0)` — 
- **class `HardDisks`** — 二維等質量硬球、週期邊界、事件驅動（每步全對算碰撞時間，設預測上限避免漏掉別的映像）。
  - `.run(tmax, t_skip=0.0, dt_grid=0.05, record_events_until=None)` — 
  - `.positions_at(t)` — 
  - `.tagged_segments(i, t0=0.0, t1=None)` — 第 i 顆的轉折點（未折疊座標，含起訖）：[(t, xy), ...]；只在 record_events_until 之內。
  - `.msd(lags)` — 
  - `.vacf(lags)` — 
- `disk_sim(name='anim')` — 
- `disk_stats()` — 統計模擬的摘要（給場景與講義）：平均自由路徑、自由時間、速率二次動差、D 的兩種估計。
- `check(fast=False)` — 

## `combkit.kin_hydro`

kin_hydro.py —— Tong《Kinetic Theory》第 2 章後半（§2.4–2.6：守恆律、理想流體與聲波、鬆弛時間近似、輸運係數、Navier–Stokes）的數學（純 Python，不 import manim）。

常數：`KB`、`AR`、`REAL_AR`

- `maxwell_moment(k)` — 
- `maxwell_moment_quad(k)` — 
- `maxwell_moment_mc(k, nsamp=400000, seed=0)` — 
- `mixed_moment_quad()` — 
- `heat_moment(quad=False)` — 
- `pressure_tensor(nsamp=200000, seed=0)` — 
- `invariant_table()` — 
- `euler_matrix()` — 
- `sound_speed(T, m, gamma=5.0 / 3.0)` — 
- `newton_sound(T, m)` — 
- `adiabatic_T(rho_ratio, T0)` — 
- `bgk_decay(t, tau)` — 
- `rta_eta(n, T, tau)` — 
- `rta_kappa(n, T, tau, m)` — 
- `rta_eta_quad(n, T, tau)` — 第二法：Π_xz = -m n τ (∂_z u_x)(m/k_BT)<v_x^2 v_z^2>_0 ⇒ η = n k_B T τ · <u_x^2 u_z^2>（數值積分）。
- `rta_kappa_quad(n, T, tau, m)` — 第二法：q_z = -(1/2) m n τ (∂_zT/T)(1/3)<v^4 (m v^2/2k_BT - 5/2)>_0 ⇒ κ = (1/6) n τ k_B^2 T/m · heat_moment（數值積分）。
- `ce_hard_sphere(T, m, d)` — 
- `prandtl(eta, kappa, m)` — 
- `compare_ch1()` — 
- `ns_matrix(k, eta=REAL_AR['eta'], kappa=REAL_AR['kappa'])` — 
- `ns_modes(k, eta=REAL_AR['eta'], kappa=REAL_AR['kappa'])` — 
- `ns_modes_pert(k, eta=REAL_AR['eta'], kappa=REAL_AR['kappa'])` — 
- `k_of_f(f)` — 
- `attenuation_length(f, eta=REAL_AR['eta'], kappa=REAL_AR['kappa'])` — 
- `shear_decay(t, k, nu)` — 
- `shear_fd(k_index=1, nz=64, nu=1.0, tmax=0.05)` — 第二法：∂_t u = ν ∂_z^2 u 在 [0, 2π) 週期格點上顯式差分（初值 sin(k z)）；回傳 t = tmax 的振幅比（對 e^{-ν k^2 tmax}）。
- `summary_b()` — 
- `check(fast=False)` — 

## `combkit.kin_resp`

kin_resp.py —— Tong《Kinetic Theory》第 4 章（Linear Response）的數學（純 Python，不 import manim）。

常數：`KB`、`HBAR`、`E_CH`、`M_E`、`TONG`、`CU`

- `chi_osc(w, w0=1.0, gamma=0.5)` — 
- `poles(w0=1.0, gamma=0.5)` — 
- `pole_track(w0=1.0, gammas=None)` — 
- `chi_t(t, w0=1.0, gamma=0.5)` — 
- `chi_t_fourier(t, w0=1.0, gamma=0.5)` — 
- `chi_t_residue(t, w0=1.0, gamma=0.5)` — 
- `osc_extrema(w0=1.0, gamma=0.5)` — 
- `lorentz_parts(x, eps)` — 
- `kk_re_from_im(w, w0=1.0, gamma=0.5, cut=None, L=400.0)` — 
- `kk_im_from_re(w, w0=1.0, gamma=0.5, L=400.0)` — 
- `kk_fft(w0=1.0, gamma=0.5, L=400.0, n=2 ** 20)` — 第二法：Re χ = H[Im χ]（離散 Hilbert，FFT）。回傳 (ω, Re 重建)。
- `sum_rule(w0=1.0, gamma=0.5)` — 
- `f_sum(w0=1.0, gamma=0.5)` — 
- `chi_debye(w, chi0=1.0, tau=1.0)` — 
- `chi_trap(w, kappa=None, m=None, gam=None)` — 
- `trap_response()` — 
- `power_formula(W, F0=1.0, w0=1.0, gamma=0.5)` — 
- `power_ode(W, F0=1.0, w0=1.0, gamma=0.5, n_settle=60, n_avg=10)` — 
- `power_trap(f_hz=10.0, F0=1e-12)` — 
- `chi_JJ(w, k, D=1.0)` — 
- `chi_rhoJ(w, k, D=1.0)` — 
- `nB(w, beta=1.0)` — 
- `kubo_spectral(E, O, beta, w, eps)` — 
- `kubo_time(E, O, beta, w, eps, tmax=None, n=20001)` — 第二法：C(t) = i<[O(t), O(0)]>，再 ∫_0^∞ e^{iωt - εt} C(t) dt（梯形）。
- `kubo_osc(w, w0=1.0, beta=1.0, eps=0.05, N=40)` — 
- `random_system(n=6, seed=2)` — 
- `spectral_lines(E, O, beta)` — 每一對 (m, n)：躍遷頻率 ω = E_n - E_m、χ'' 的權重 π|O_mn|²(p_m - p_n)、S 的權重 2π p_m|O_mn|²。
- `psd_trap(f)` — 
- `psd_exact(w)` — 含質量的雙邊譜 (2k_BT/ω) Im χ = 2k_BTγ/|κ - mω² - iγω|²。
- `psd_sim(seed=0, dt=0.0001, nseg=128, nper=4096)` — 
- `fit_corner(f, S, fmax=1000.0)` — 對數空間擬合 S = A/(f_c² + f²)（f < fmax）⇒ f_c；平台 A = k_BT/(π²γ) ⇒ γ、κ = 2πγf_c、D = k_BT/γ。
- `quantum_table(T=300.0)` — 
- `green_kubo_D()` — 
- `drude(w, sigma0=1.0, tau=1.0)` — 
- `drude_numbers()` — 
- `drude_fsum(sigma0=1.0, tau=1.0)` — 
- `summary()` — 
- `check(fast=False)` — 

## `combkit.kin_stoch`

kin_stoch.py —— Tong《Kinetic Theory》第 3 章（Stochastic Processes）的數學（純 Python，不 import manim）。

常數：`KB`、`R_GAS`、`G`、`NA_TRUE`、`BEAD_WATER`、`BEAD_AR`、`PERRIN`、`TRAP_KAPPA`

- `bead(p)` — 
- `summary_a()` — 
- `msd_ou(t, D, tau, v0=None)` — 
- `msd_ou_quad(t, D, tau)` — 
- `vel_corr(t1, t2, D, tau, v0=0.0)` — 
- `ou_paths(n, nsteps, dt, D, tau, seed=0, v0=None)` — 
- `brownian_paths(n, nsteps, dt, D, seed=0)` — 
- `msd_sim(x)` — 
- `white_noise(n, dt, D=1.0, gam=1.0, seed=0)` — 
- `gauss_moment(k)` — 
- `wick_pairings(k)` — 
- `noise_moments(N=1000000, seed=0)` — 
- `Z_discrete(J, dt, D=1.0, gam=1.0)` — 
- `Z_mc(J, dt, D=1.0, gam=1.0, N=200000, seed=0)` — 
- `ew_sim(L=128, nsteps=4000, dt=0.05, seed=0, n_rep=200, keep=0)` — 
- `ew_width2(L, t, dt=None)` — 
- `tracer_sim(seed=1, N=40, M=25.0, tmax=60.0, L=1.0, d=0.03, Dbig=0.16, dt_grid=0.1, snap_until=20.0)` — 
- `tracer_predicted(N=40, M=25.0)` — 
- `tracer_equipartition(n_seeds=10)` — 
- `heat_kernel(x, t, D=1.0, dim=1)` — 
- `heat_moments(t, D=1.0)` — 熱核 (3.18) 的動差：每分量 <x^2> = 2Dt、<x^4> = 12 D^2 t^2（= 3<x^2>^2）；三維 <|x|^4>/<|x|^2>^2 = 5/3。第二法 quad。
- `km_moments(Vp, dt, gamma=1.0, D=1.0)` — 一步 δx ~ N(-V' dt/γ, 2D dt) 的前四個原點動差（解析）：<δx>/dt、<δx^2>/(2D dt)、<δx^4>/dt（→ 0）。
- `km_sample(Vp, dt, gamma=1.0, D=1.0, n=10 ** 6, seed=0)` — 第二法：抽 n 個一步位移（Langevin 的 Euler 一步）。
- `fp_operator(Vp, x_edges, gamma=1.0, D=1.0)` — (3.28) 一維的有限體積離散（Scharfetter–Gummel 通量，零流量邊界）：dP/dt = A P（P 是格點機率，Σ P = 1）。
- `fp_evolve(Vp, x_edges, P0, t, gamma=1.0, D=1.0)` — 
- `fp_spectrum_fd(kappa=1.0, gamma=1.0, D=1.0, L=8.0, n=800, k=4)` — 第二法：FP 算子（諧振位能）的前 k 個特徵值 → 0、λ、2λ…（λ = κ/γ）。
- `mehler_trap(x, t, x0, kappa=1.0, gamma=1.0, D=1.0)` — (3.28) 在 V = κx^2/2 的解：平均 x0 e^{-λt}、變異數 (D/λ)(1 - e^{-2λt})，λ = κ/γ。
- `trap_numbers(x0_nm=200.0)` — 主例光鑷 κ = 1 pN/μm：長度單位 63.6 nm、時間單位 9.44 ms；x0 = 200 nm 在 t = γ/κ 時的平均與標準差（nm）。
- `sediment(p=None)` — 沉降大氣：穩態 e^{-z/l}，l = k_BT/(Δm g)；平衡時間尺度 l^2/D（秒）。
- `V_cubic(x)` — 
- `kramers_rate(kT, gamma=1.0)` — V = x^2/2 - x^3/3：谷 0、峰 1、障高 1/6、V''(0) = 1、|V''(1)| = 1 ⇒ r = ω_min ω_max/(2πγ) e^{-ΔV/kT}。
- `mfpt_exact(kT, x_star=2.0, x0=0.0, gamma=1.0)` — 平均首達時間（從 x0 到吸收點 x_star，左邊反射）：(γ/kT) ∫_{x0}^{x*} dy e^{V(y)/kT} ∫_{-∞}^{y} e^{-V(z)/kT} dz。
- `mfpt_mp(kT, x_star=2.0, x0=0.0)` — 第二法：mpmath 的二重積分。
- `escape_sim(kT=0.1, n=2000, dt=0.01, seed=0, x_star=2.0, tmax=600.0)` — 第三法：n 條過阻尼 Langevin（γ = 1）從谷底出發，首次到 x_star 的時間（秒數無因次）。
- `escape_paths(kT=0.1, n=12, dt=0.02, seed=3, x_star=2.0, tmax=150.0, every=5)` — 畫圖用：n 條過阻尼 Langevin 軌跡（每 every 步存一點），到 x_star 之後為 NaN。回傳 (t, X)，X 形狀 (格數, n)。
- `escape_table()` — 
- `velocity_kernel(v, t, v0)` — (3.35) 的解（一維，單位 sqrt(k_BT/m)、τ_v）：平均 v0 e^{-t}、變異數 1 - e^{-2t}。
- `underdamped_cloud(gamma, n=2000, dt=0.005, tmax=20.0, x0=2.0, v0=0.0, seed=0, every=40)` — Kramers 方程 (3.36) 的粒子法（m = k_BT = κ = 1）：x'' = -γx' - x + sqrt(2γ) ξ。
- `mean_x_exact(t, gamma, x0=2.0, kappa=1.0)` — <x(t)>：x'' + γx' + κx = 0、x(0) = x0、x'(0) = 0 的解（欠阻尼或過阻尼）。
- `mean_x_smol(t, gamma, x0=2.0, kappa=1.0)` — Smoluchowski（γ 大、積掉速度）：x0 e^{-κt/γ}。
- `U_harm(x, kappa=1.0, gamma=1.0, D=1.0)` — (3.43)：U = -(1/2γ)V'' + (1/4Dγ^2)(V')^2，V = κx^2/2 ⇒ κ^2x^2/(4Dγ^2) - κ/(2γ)。
- `schrod_spectrum_fd(kappa=1.0, gamma=1.0, D=1.0, L=10.0, n=1000, k=4)` — 第二法：-D ∂^2 + U 的前 k 個能階（有限差分）→ 0、λ、2λ…（零點能被 -κ/2γ 抵消）。
- `osc_kernel(x, x0, t, kappa=1.0, gamma=1.0, D=1.0)` — 虛時間傳播子 <x|e^{-tH}|x0>，H = -D∂^2 + U（質量 1/2D 的諧振子，Ω = λ = κ/γ，含常數 -λ/2）。
- `path_prefactor_check(x, x0, t, sign=-1, kappa=1.0, gamma=1.0, D=1.0)` — P = e^{sign·[V(x) - V(x0)]/2γD} × osc_kernel；sign = -1（正確）應等於 mehler_trap，sign = +1（書 77 印的）不等。回傳比值。
- `jacobian_slices(N, theta0, a=1.0)` — 離散化的 det(1 + A^{-1}B)：N 格、下三角（對角 θ0、下方 1）乘 a/N（a = κT/γ）。第一法 numpy det；解析 (1 + θ0 a/N)^N → e^{θ0 a}。
- `b_mult(x)` — 
- `stationary_is(kind, x, gamma=1.0, kappa=1.0, D=0.25)` — γx' = -κx + b(x) f，b = sqrt(1+x^2)：穩態（未歸一）。
- `stationary_stats(kind, gamma=1.0, kappa=1.0, D=0.25)` — <x^2> 與 P(|x|<1)（數值積分）。
- `ito_strat_sim(n=20000, dt=0.004, tmax=12.0, seed=0, D=0.25)` — 同一組亂數：Euler–Maruyama（Itô）對 Heun（Stratonovich），dx = -x dt + b(x) sqrt(2D) dW，從 0 出發跑到 tmax。回傳 (x_ito, x_strat)。
- `summary_b()` — 
- `check_b(fast=False)` — 第二輪（§3.2）的檢查：每個數字至少兩種算法。
- `check(fast=False)` — 

## `combkit.klein_forms`

klein_forms.py —— Indra 的珍珠（kleinart）的數學：Möbius 變換、Schottky 群、Klein 群的極限集、

常數：`DATA`、`DUST`、`GALLERY`、`HERO`、`SIX`、`MASKIT_Q`、`CUSP_GALLERY`、`RILEY_Q`、`CUSP_FILE`

- `mobius(M, z)` — 
- `mat(a, b, c, d)` — 
- `inv(M)` — 
- `tr(M)` — 
- `circle_image(M, c, r)` — Mumford–Series–Wright 的公式：新圓心 = M(c − r²/conj(d/c' + c))（c' 是矩陣的 c），半徑 = |M(c + r) − 新圓心|。
- `fixed_points(M)` — 
- `pair_circles(c1, r1, c2, r2)` — z ↦ c2 + r1 r2/(z − c1) 把 |z − c1| = r1 送到 |w − c2| = r2，外部到內部。
- `schottky(circles)` — circles：[(c, r)]，順序 a 的源（C_A）、b 的源（C_B）、a 的像（C_a）、b 的像（C_b）。
- `tiles(gens, circ, depth=7, rmin=0.001)` — 圓 circ[k] 是生成元 k 的像圓（2m 個生成元，k 的反元素是 (k + m) % 2m）。字 w = g_{i1} … g_{in}（約化），
- `schottky_n(pairs)` — pairs：[((c, r)（源）, (c', r')（像）)]，m 對 → gens = [g_1 … g_m, g_1⁻¹ … g_m⁻¹]，circ 依同樣順序（像圓、源圓）。
- `fuchsian_kissing()` — 四個和單位圓正交、依序相切的圓（圓心 ±√2、±i√2，半徑 1）；a 是沿實軸的雙曲平移 [[cosh t, sinh t], [sinh t, cosh t]]，
- `loxodromic_chain(k, n=40, c=0.35 + 0j, r=0.18)` — 斜駛變換 g（不動點 ±1，乘數 k）作用在一個圓上：g^j(C)，j = −n … n。
- `grandma(ta, tb)` — 《Indra's Pearls》方框 21：tab = (ta tb − √(ta² tb² − 4(ta² + tb²)))/2，
- `gens_of(a, b)` — 
- `word_matrix(gens, w)` — 
- `limit_curve(gens, eps=0.002, maxlev=60, maxseg=4000000, window=None, margin=0.5)` — 書第 7 章的 DFS（Algorithm 7.3）：每個生成元 k 有三個「端點」——
- `maskit(mu)` — 
- `riley(rho)` — 
- `riley_word(p, q)` — Keen–Series 的 Farey 字：W_{p/q} = X Y^{ε₁} X^{ε₂} Y^{ε₃} ⋯ Y^{ε_{2q−1}}，ε_k = (−1)^⌊kp/q⌋。
- `riley_poly(p, q)` — Farey 多項式 Φ_{p/q}(ρ) = tr W_{p/q}（X = [[1, 1], [0, 1]]、Y = [[1, 0], [ρ, 1]]），整數係數，常數項在前。
- `farey_list(Q)` — 0/1 … 1/1 之間分母 ≤ Q 的分數，連同它在 Stern–Brocot 樹上的兩個父母 (左, 右)。
- `farey_traces(ta, tb, tab, Q)` — 跡用 numpy 多項式（係數陣列，常數項在前）或複數都可以。W_{0/1} = a、W_{1/1} = ab，
- `maskit_trace_polys(Q=MASKIT_Q)` — Maskit：tr a = −iμ、tr b = 2、tr ab = −iμ − 2i（由矩陣直接算）。回傳 {(p, q): 係數}（μ 的多項式）。
- `farey_words(Q)` — Farey 字（生成元編號 0 = a、1 = b）：W_{0/1} = a、W_{1/0} = b、W_{1/1} = ab，W_m = W_l W_r。
- `maskit_cusps(Q=MASKIT_Q)` — Q = MASKIT_Q 時讀 data/klein_cusps.json（算一次要 2–3 分鐘；check() 逐一驗證存的尖點），沒有檔案就算；其他 Q 直接算。
- `compute_cusps(Q)` — 尖點 μ_{p/q}：tr W_{p/q}(μ) = ±2 的根中虛部最大的（邊界上的那個）。依分母由小到大算，起點有兩種：
- `riley_roots(Q=RILEY_Q)` — Riley 切片（Keen–Series）：全部 0 ≤ p/q ≤ 1、q ≤ Q 的 Farey 多項式 Φ_{p/q}(ρ) = −2 的根（Φ_{0/1} = 2 + ρ 給 −4、
- `flow(kind, n_lines=24, steps=220)` — 四種 Möbius 變換的流線（不動點在 ±1）：橢圓（繞不動點轉）、雙曲（沿圓弧從 −1 流到 1）、
- `sage_input(path)` — 
- `check()` — 

## `combkit.landau`

landau.py —— Tong《Solid State Physics》第 1 章「磁場裡的量子粒子」的數學（純 Python，不 import manim）

常數：`DATA`、`TWO_PI`、`E_CH`、`H_PL`、`HBAR`、`M_E`、`ALPHA`、`RYD_EV`、`G_P`、`G_N`、`AE_EXP`、`AE_SIG`、`MU_B`、`MU_B_EV`、`GAAS`、`R_K`、`SX`、`SY`、`SZ`、`G_COEF`

- `si_numbers()` — 
- `cyclotron(t, v, B=1.0, start=(0.0, 0.0), heading=0.0)` — 解析圓周（q = m = 1、B 沿 +z、順時針）。回傳 (x, y, vx, vy)。
- `tong_orbit(t, X=0.8, Y=0.3, R=1.0, B=1.0, t0=0.0)` — Tong (1.4)：x = X + R sin ω(t−t₀)、y = Y + R cos ω(t−t₀)（順時針）。回傳 (x, y, vx, vy)。
- `strip_demo(m, B=1.0)` — L03 的長條疊加：m 個 ks = linspace(−4, 4, m)（m = 1 時只有 k = 0），權重 e^{−k²/2}Δk。回傳 (ks, w)。
- `cyclotron_center(v, B=1.0, start=(0.0, 0.0), heading=0.0)` — 
- `lorentz_ode(t, v, B=1.0, start=(0.0, 0.0), heading=0.0)` — 數值積分 ẍ = B ẏ、ÿ = −B ẋ（DOP853）。回傳 (x, y, vx, vy)。
- `canonical_p(x, y, vx, vy, B=1.0, gauge='landau')` — 
- `gauge_alpha(x, y, B=1.0)` — 
- `euler_lagrange_sympy()` — L = ½(ẋ²+ẏ²) + q(ẋA_x + ẏA_y)，A = (0, Bx)：回傳 (EL_x, EL_y) 減去 (1.3) 後的式子（應化簡為 0）。
- `lattice_H(n=111, h=0.1, B=1.0, gauge='sym')` — Peierls 哈密頓量 (Hψ)(r) = Σ_e −t[e^{−iθ_{r→r+e}} ψ(r+e) − ψ(r)]，t = 1/2h²，θ = ∫A·dl（直線段，精確積分）。
- `A_field(x, y, B=1.0, gauge='sym')` — 
- `packet0(X, Y, B=1.0, r0=(0.0, 1.5), k=(1.5, 0.0), gauge='sym')` — 迴旋相干態：對稱規範下 e^{−|r−r0|²/4l²} e^{iA_sym(r0)·r} e^{ik·r}（機械速度 k）；landau 規範再乘 e^{−iα}。
- `packet_run(n_frames=25, n=111, h=0.1, B=1.0, R=1.5, use_cache=True)` — 
- `landau_energy(n, B=1.0)` — 
- `center(k, B=1.0)` — 
- `potential_k(x, k, B=1.0)` — 
- `landau_psi(n, k, x, B=1.0)` — 歸一的 Hermite 函數 φ_n(x − k l²)（l = 1/√B）。
- `fd_levels(k=0.0, B=1.0, n_levels=4, L=10.0, N=1200)` — 
- `strip_sum(x, y, ks, w, B=1.0)` — 
- `strip_gauss_closed(x, y, s=1.0, B=1.0)` — ∫ dk e^{−k²/2s²} e^{iky} φ₀(x − k/B)（B = 1 時的閉式；一般 B 先換成 l 單位）。
- `degeneracy_SI(B, area)` — 
- `ky_count(Lx, Ly, B=1.0)` — 
- `torus_H(L, n_phi, t=1.0)` — L×L 環面（格距 1），每個小方格通量 α = n_phi/L²（以 Φ₀ 計）；Landau 規範＋接縫相位，所有方格（含接縫）都是 α。
- `torus_levels(n_phi, L=48, n_levels=3, t=1.0)` — 
- `torus_scan(n_list=tuple(range(2, 15)), L=48, use_cache=True)` — 
- `lll_state(M, x, y, B=1.0)` — 
- `sym_state(n, M, x, y, B=1.0)` — 第 n 個 Landau 能階、L_z = M ≥ 0 的態：r^M e^{iMθ} L_n^M(r²/2l²) e^{−r²/4l²}（歸一）。
- `ring_radius(M, B=1.0)` — 
- `radial_peak(M, B=1.0)` — 
- `radial_prob(M, r, B=1.0)` — 
- `density_partial(M_max, r, B=1.0)` — 2πl² Σ_{M=0}^{M_max} |ψ_M(r)|² = Q(M_max+1, r²/2l²)（正規化不完全 Gamma）。
- `density_partial_sum(M_max, r, B=1.0)` — 同上，逐項相加（第二種算法）。
- `states_in_disc(R, B=1.0)` — 
- `lll_poly(roots, x, y, B=1.0)` — 
- `roots_path(s)` — L04 的三個根：s ∈ [0, 1] 各自沿小圓移動。回傳三個複數。
- `lattice_energy(psi, h, B=1.0, gauge='sym')` — 
- `lz_numeric(psi, X, Y, h)` — ⟨L_z⟩ = ⟨−i(x∂_y − y∂_x)⟩（中央差分）。
- `hbar_wc_meV(B, m_eff=GAAS['m_eff'])` — 
- `filling(B, n=GAAS['n'])` — 
- `B_at_nu(nu, n=GAAS['n'])` — 
- `landau_fan_meV(B, n_levels=6, m_eff=GAAS['m_eff'])` — 
- `EF0_meV(n=GAAS['n'], m_eff=GAAS['m_eff'])` — B = 0 的費米能（不計自旋）：2πħ²n/m*。
- `fermi_meV(B, n=GAAS['n'], m_eff=GAAS['m_eff'])` — T = 0、能階沒有寬度：最高的（部分填滿的）能階 = floor(ν)。ν 剛好是整數時取右極限（B 稍大）。
- `fermi_meV_numeric(B, n=GAAS['n'], m_eff=GAAS['m_eff'], width=0.004)` — 第二種算法：每個能階是寬 width·ħω_c 的高斯，裝 eB/h 個態；二分法找 E_F 使總數 = n。
- `qhe_toy(B, gamma=0.15, ext=0.08, n=GAAS['n'], sxx_scale=0.5)` — 示意模型（不是講義內容）：每個 Landau 能階展寬成高斯（寬 γħω_c），只有中心 ±ext·ħω_c 的態「延展」能導電。
- `qhe_plateaus(B_lo=1.0, B_hi=14.0, n_pts=2601, **kw)` — 示意模型的平台範圍：{ν: (B_min, B_max)}（ρ_xx = 0 且 ρ_xy = h/νe² 的 B 區間，T）。
- `ab_energy(n, Phi, r=1.0)` — 
- `ab_ground(Phi)` — 
- `ab_lattice(N, Phi, r=1.0)` — N 點環（格距 a = 2πr/N，t = 1/2a²），每條鍵 Peierls 相位 Φ/N；回傳排序後的特徵值。
- `ab_lattice_closed(N, Phi, n, r=1.0)` — 
- `flux_tube_A(x, y, Phi=1.0, R0=0.3)` — 
- `loop_integral(xs, ys, Phi=1.0, R0=0.3)` — 
- `winding(xs, ys)` — 
- `enclosed_flux(xs, ys, Phi=1.0, R0=0.3, n=801)` — Green 定理的另一種算法：B × (曲線內部 ∩ 通量管) 的面積（格點計數，正向＝逆時針）。
- `loop_path(s, kind='around', n=1200)` — 場景用的封閉曲線（逆時針）：around 圈住原點的歪圓；outside 不圈住；double 繞兩圈；cut 切過通量管（R0 = 0.3）。
- `slit_geometry()` — 雙狹縫（畫面座標的參考值）：源在 (−4, 0)、狹縫 (0, ±0.6)、螢幕 x = 4、螺線管在 (0.6, 0)（牆後、兩條路徑之間）。
- `two_path_phase(Phi, y_screen=0.0)` — 兩條路徑（源 → 上／下狹縫 → 螢幕點）的 q∫A·dx 之差（上減下；ħ = q = 1）。等於 −Φ（上路徑在螺線管上方往右走＝順時針）。
- `slit_intensity(y, Phi, spacing=1.0)` — 遠場：上路徑減下路徑的相位 = −k d y/L + q∫_上A − q∫_下A = −2πy/Δy − Φ（two_path_phase = −Φ），
- `fringe_shift(Phi)` — 條紋滑動的間距數（大小；方向往 −y）。
- `cap_flux(theta_c, g=1.0)` — 
- `cap_flux_numeric(theta_c, g=1.0)` — 
- `dirac_phases(theta_c, qg)` — 路徑 C（緯度 θ_c）用北邊曲面 S 與南邊曲面 S′ 算的相位（ħ = 1）。差 = qg。
- `A_north(theta, r=1.0, g=1.0)` — 
- `A_south(theta, r=1.0, g=1.0)` — 
- `alpha_NS(phi, g=1.0)` — 
- `curl_r(Aphi, theta, r=1.0, d=1e-05)` — B_r = (1/r sinθ) ∂_θ(sinθ A_φ)（中央差分）。
- `cone_sweep(T, b, v, chi)` — 
- `monopole_traj(kappa=-2 * math.sqrt(2), b=1.0, v=1.0, T=40.0, n=2001)` — ẍ = κ ẋ × x / r³（κ = qg/4π，m = 1；F = q ẋ × B、B = g x/4πr³）。t = 0 在最近點 x = (b, 0, 0)、ẋ = (0, v, 0)。
- `bloch(theta, phi)` — 
- `precess(theta, phi, omega, t)` — 電子（q = −e、g = 2）在 B ẑ：H = (ω/2)σ_z，Bloch 向量方位角 φ + ωt、傾角不變。回傳 (n, 3)。
- `precess_expm(theta, phi, omega, t)` — 
- `C2_exact()` — 
- `C3_exact()` — Laporta–Remiddi (1996) 的解析式。
- `g_partial(k, alpha=ALPHA)` — 到第 k 階的 g = 2(1 + Σ_{j≤k} C_j (α/π)^j)；k = 0 是 Dirac 的 2。
- `g_gaps(kmax=3)` — 
- `zeeman_n2(B)` — 
- `zeeman_mult()` — 
- `screen_numbers()` — 
- `build()` — 
- `check()` — 

## `combkit.landau_forms`

landau_forms.py —— landauart（磁場裡的量子，etudiant／landau_qhe 的 16 張桌布）的數學。

常數：`HERE`、`DATA`、`SAGE_JSON`、`TWO_PI`、`FAN_SPEEDS`、`FAN_HEADINGS`、`FAN_TIMES`、`TONG_XYR`、`EXB`、`HERM_NS`、`HERM_KS`、`STRIP_M`、`BUTTERFLY_Q`、`RING_MMAX`、`HEX_A`、`ZERO_SHELLS`、`GOLDEN`、`HALL_GAMMAS`、`HALL_B`、`FLUX_LOOPS`、`AB_NS`、`KAPPA`、`CONE_BS`、`CONE_RS`、`SPIN_BETAS`、`SPIN_THETAS`、`ZEEMAN_NS`、`ZEEMAN_BMAX`

- `fan_orbit(v, heading, n=721)` — 
- `fan_points(t)` — 
- `isochrone_angle(heading, t)` — 同一時刻、同一出發方向的粒子都在從原點出發、角度 heading − t/2 的射線上（圓周角定理）。
- `momentum_arrows(n=24)` — Tong (1.4) 的軌道上 n 個等時點：回傳 (P, mẋ, p_Landau, p_sym)，各 (n, 2)。
- `exb_orbit(rho, y0, t, E=EXB['E'], B=EXB['B'])` — ẍ = Bẏ、ÿ = E − Bẋ（E 沿 +y、B 出紙面），起點 (0, y0)、初速 (v_d(1 − ρ), 0)，v_d = E/B。
- `exb_ode(rho, y0, t, E=EXB['E'], B=EXB['B'])` — 
- `exb_guiding(rho, y0, E=EXB['E'], B=EXB['B'])` — 
- `exb_rows()` — 03 的列：由下往上，每列 (ρ, y0)；列高 2ρ v_d/B，列間距 gap。
- `strip_field(m, x, y)` — Σ_k w_k e^{iky} φ₀(x − k)：x (nx,)、y (ny,) → (nx, ny) 的 |ψ|²（外積＋矩陣乘法）。
- `harper(p, q, kx=0.0, ky=0.0)` — ψ_{m+1} + ψ_{m−1} + 2cos(2π α m + k_y) ψ_m = E ψ_m，α = p/q，ψ_{m+q} = e^{i q k_x} ψ_m（q×q）。
- `harper_bands(p, q)` — Chambers：det(E − H(k)) = P(E) − 2(cos q k_x + cos q k_y)（差一個號），所以能帶的兩端在 k = (0, 0) 與 (π/q, π/q)。
- `gap_chern(p, q)` — 能隙 r（下面有 r 個能帶）的 t_r：r ≡ p t (mod q)、|t| ≤ q/2（q 偶數、r = q/2 的能隙閉合，回傳 0）。
- `butterfly(Q=BUTTERFLY_Q)` — 回傳 (lo, hi, t)：(Q+1, Q) 的能帶兩端（列 j 是 α = j/Q；列 0、Q 不用）與 (Q+1, Q+1) 的能隙標記 t。
- `landau_fan_lattice(alpha, n)` — α → 0 的 Landau 極限：E ≈ −4 + 4πα(n + ½)（ω_c = 4πα，有效質量 1/2）。
- `ring_of(r)` — |ψ_M(r)|² ∝ u^M e^{−u}/M!（u = r²/2）在 u ∈ [M, M+1) 時以 M 最大：圓環 M 是 √(2M) ≤ r < √(2M+2)，面積 2π l_B²。
- `hex_zeros(shells=ZERO_SHELLS, a=HEX_A)` — 三角格點 i a₁ + j a₂（a₁ = (a, 0)、a₂ = (a/2, a√3/2)）裡六角距離 max(|i|, |j|, |i + j|) ≤ shells 的點（「晶體」）。
- `sunflower_zeros(N=37)` — 向日葵螺旋 r_k = √(2k + 1) l_B、θ_k = k × 黃金角（「液體」）：半徑 r 以內約 r²/2 個零點，密度也是 1/2π l_B²。
- `lll_log_amp_phase(zeros, X, Y, B=1.0)` — f(w) = Π(w − a_j) e^{−|w|²/4l²}：回傳 (log|ψ|, arg ψ)。
- `hall_curves()` — 
- `hall_plateaus(gamma)` — 
- `cone_chi(b, v=1.0, kappa=KAPPA)` — 
- `cone_turns(b, v=1.0, kappa=KAPPA)` — t ∈ (−∞, ∞) 繞 Ĵ 轉過 π/sin χ 弧度 = √(b²v² + κ²)/(2bv) 圈。
- `cone_traj(b)` — 
- `axis(beta_deg)` — 
- `precess_axis(nvec, s0, w, t)` — ds/dt = ω n × s 的解（Rodrigues）：s cos ωt + (n × s) sin ωt + n (n·s)(1 − cos ωt)。回傳 (len(t), 3)。
- `precess_axis_expm(nvec, s0, w, t)` — H = (ω/2) n·σ，ψ(t) = e^{−iHt} ψ₀，Bloch 向量 ⟨σ⟩（第二種算法）。
- `spin_start(theta_deg)` — 
- `zeeman_mult_n(n)` — 
- `zeeman_mult_poly(n)` — 生成多項式 Σ_l (x^{−l} + … + x^{l})(x^{−1} + x)：係數 = 重數（numpy 卷積）。
- `check(verbose=True)` — 
- `sage_input()` — Sage 腳本用的參數（寫進 sage_check/landau_forms_in.json）。

## `combkit.lattice_forms`

lattice_forms.py —— 格與球堆積（latticeart）的數學：二維格的約化、Voronoi 胞、θ 級數、根格與 Leech 格、

常數：`DATA`、`REDUCE_BASES`、`LLL_DIM`、`LLL_BITS`、`ROOT`、`THETA`、`GAUSS_R`、`VIS_R`、`LAT3`、`KISS`

- `gauss_reduce(b1, b2)` — 
- `tau_of(b1, b2)` — 
- `voronoi_2d(b1, b2)` — 以 ±b1、±b2、±(b1+b2)、±(b1−b2) 為鄰居的半平面交（約化基底時這些已經足夠）。
- `gso(B)` — 
- `gso_log2(B)` — log₂‖b_i*‖，用整數 Gram 行列式 d_i 精確算（log₂ d_i − log₂ d_{i−1}）/2。
- `gso_log2_fast(d)` — 由 lll() 回傳的 d 算 log₂‖b_i*‖。
- `lll(B, delta=Fraction(99, 100))` — 整數版 LLL（Cohen《A Course in Computational Algebraic Number Theory》演算法 2.6.7，de Weger）：
- `is_lll_reduced(B, delta=Fraction(99, 100))` — 
- `hnf(B)` — 列空間的 Hermite 標準形（上三角、主元為正、主元上方的元素在 [0, 主元)）。
- `knapsack_basis(n=LLL_DIM, seed=29, bits=None)` — Goldstein–Mayer 型的隨機格：第一列 (q, 0, …, 0)、其他列 (x_i, e_i)，q 是大質數（LLL 的典型測試）。
- `cartan(name)` — 
- `short_vectors(G, bound)` — Fincke–Pohst：xᵀGx ≤ bound 的全部整數向量（含 0 與 ±），回傳 (向量, 範數)。
- `theta(name, N)` — 
- `sigma(k, n)` — 
- `leech_theta(N=6)` — θ_Leech(q) = Σ_n a_n q^n（q^n ↔ 範數 2n）= E12 − (65520/691)Δ；E12 = 1 + (65520/691)Σσ11(n)q^n。
- `leech_min_vectors()` — Leech 格（座標乘 √8）：形狀 (±2⁸, 0¹⁶)（八元組上偶數個負號）、(∓3, ±1²³)、(±4, ±4, 0²²)。
- `leech_pair_table()` — 取兩個正交的最短向量 a、b（⟨a, b⟩ = 0），數 196 560 個最短向量 x 的 (⟨x, a⟩, ⟨x, b⟩)（座標 ×√8，內積 ∈ {0, ±8, ±16, ±32}）。
- `center_density(G, mu=None)` — 
- `kissing(G)` — 
- `r2_counts(M)` — r₂(n)，n ≤ M：x² + y² = n 的整數解個數（直接數）。
- `gauss_circle(R=GAUSS_R, samples=4000)` — 
- `visible(R=VIS_R)` — 
- `voronoi_3d(name)` — Voronoi 胞 = ∩ {x : x·v ≤ |v|²/2}，v 取所有係數在 [−2, 2] 的非零格向量；用 scipy 的半空間交。
- `f_vector3(U, faces)` — 
- `stacking(seq='ABC', rows=7, cols=9)` — 六角層 A、B、C 的球心（單位：球直徑 1）；B 移 (½, √3/6)，C 移 (1, √3/3)。
- `sage_input(path)` — 
- `check()` — 

## `combkit.lattice_levy`

combkit.lattice_levy —— 整數晶格上的長程跳躍（Lévy flight）：常返與暫留、首次回返、更新方程（1.224.0）。

常數：`HERE`、`CACHE`、`SAGE_JSON`、`SEED`、`STORY_ALPHA`、`STORY_T`、`ALPHAS`、`EXAMPLE_STEPS`

- `zeta1(alpha)` — ζ(1+α)：歸一化常數。
- `pmf(n, alpha)` — P(ξ = n)；n = 0 時為 0。
- `rel_prob(n, alpha)` — P(ξ = n) / P(ξ = 1) = |n|^{−(1+α)}（通知２ 第 1 節的滑桿）。
- `c_alpha(alpha)` — 1 − φ_α(k) ~ c_α |k|^α，0 < α < 2。
- `A_alpha(alpha)` — u_t ~ A_α t^{−1/α}，0 < α < 2。
- `one_minus_phi(k, alpha)` — 1 − φ_α(k)，0 ≤ |k| ≤ π（以 2π 為週期折回）。小 k 也保有相對精度。
- `phi(k, alpha)` — 
- `kgrid(kmin=1e-18, per_decade=3, order=24)` — [kmin, π] 的幾何分段 Gauss–Legendre 節點與權重。
- `return_probs(alpha, T, chunk=4096)` — u_0 … u_T。大 T 存快取（cache/u_<α>_<T>.npy）。
- `green_at_one(alpha)` — U(1) = Σ u_t = E[N_0]（造訪原點的期望次數，含起點）。α < 1 才有限。
- `return_probability(alpha)` — 最終回到原點的機率 F(1) = 1 − 1/U(1)。α ≥ 1 為 1（常返）。
- `first_return_direct(u)` — u_t = Σ_{j=1}^t f_j u_{t−j} 逐項解出 f（O(T²)，T 幾千以內）。
- `series_inverse(a, n)` — 冪級數 1/a(z) 的前 n 項（FFT＋Newton 疊代）。
- `renewal(u)` — 由 u 求 f（首次回返）與 Q（存活）：F = 1 − 1/U，Q = 1/((1−z)U)。
- `exact_alpha1(tmax)` — α = 1：φ = 1 − 3x + 3x²/2（x = k/π），u_t = ∫_0^1 φ^t dx 是有理數。回傳 Fraction 的 u、f、Q。
- `sample_steps(rng, alpha, size)` — P(ξ = ±n) = 1/(2ζ n^{1+α})：zipf 的 |n| 乘上隨機正負號。
- `mc_first_return(alpha, M=20000, T=1000, seed=SEED, chunk=2000)` — M 名漫步者各走 T 步：回傳首次回返時間（沒回來記 0）與 X_2 = 0 的比例。α ≥ 0.5（再小 int64 會溢位）。
- `spacetime_demo(T=40, alpha=1.0, seed=SEED)` — 「兩種隨機漫步的差別」：同一組種子下，±1 漫步與 Lévy 漫步的 X_0 … X_T。
- `example_path()` — 
- `propagator(alpha, t, N=1 << 14)` — p_t(x)，x = −N/2 … N/2−1（在 Z_N 上做 DFT，等於把 X_t 對 N 取模；畫面範圍內誤差可忽略）。
- `stable_density(alpha, x)` — 標準化對稱 α-穩定密度（特徵函數 exp(−|k|^α)）：(1/π)∫_0^∞ cos(kx) e^{−k^α} dk。
- `riemann_terms(alpha, h, nmax=40)` — 第 3 節的 Riemann sum：u_n = nh 與 (1 − cos u)/u^{1+α}。
- `story()` — 片尾的數字：第 20000 號漫步者（α = 1.2）重新收容後第一百萬步還沒回家的機率等。
- `check(full=False)` — 
- `plot(out='preview_sim.png')` — 

## `combkit.lebesgue_integral`

lebesgue_integral.py（由 apostol_ma 的 codes\utils\ma_lebesgue.py 同步）—— Apostol《Mathematical Analysis》第 10 章 The Lebesgue Integral 的數學（場景記作 LB：from combkit import lebesgue_integral as LB）

常數：`SAGE_DIR`、`PI`、`GAMMA_E`、`LOG2`、`R1001`、`R1002`、`R1003`、`R1004`、`R1005`、`R1006`、`R1007`、`R1008`、`R1009`、`R1010`、`LB_ROWS`、`LB_COLS`、`LB_BOARD`、`LB_STAGES`、`R1010_ZL2`

- `quad(f, a, b, points=None)` — 
- `step_lower(f, a, b, N, decreasing=False)` — [a, b] 的 N 等分；每段取下方的值（遞增函數取左端、遞減函數取右端）。回傳 (每段的值, 積分)。
- `trunc_int(s, n)` — 
- `dct_seq(n)` — 
- `altstep(x)` — 
- `altstep_int(b)` — 
- `si(x)` — 
- `abs_sinc_int(n)` — ∫_0^{nπ} |sin x / x| dx（一段一段 [kπ, (k + 1)π] 積）。
- `F_sinc(y)` — 
- `saw_partial(n)` — 
- `card_values(code)` — 
- `check()` — 

## `combkit.lever_spring`

lever_spring.py —— 槓桿＋彈簧（彈簧端點走圓周）的精確非線性模型與它的理論（numpy + scipy，不需要 manim）。

- **class `Lever`** — 
  - `.l0()` — 
  - `.omega_lin()` — 
  - `.P(th)` — 
  - `.Q()` — 
  - `.ell(th)` — 
  - `.dell(th)` — 
  - `.tilt(th)` — 彈簧偏離鉛直的角度 φ（P 在 Q 的右邊為正）。
  - `.V(th)` — 
  - `.dV(th)` — 
  - `.E(th, w)` — 
  - `.rhs(t, y)` — 
  - `.torque_vector(th)` — 由 r × F 直接算的力矩（彈簧力作用在 P，重力 −Mg 作用在質心）。
  - `.simulate(th0, w0=0.0, t_end=40.0, n=4001, rtol=1e-12, atol=1e-12)` — 
  - `.linear(th0, t)` — 
  - `.turning_points(th0)` — 由靜止於 th0 釋放：回傳 (θ_min, θ_max)，其中 V(θ) = V(th0)。靠近分界線時步進會跳過窄縫，改用 period(tp=…)。
  - `.period(th0, tp=None)` — T = √(2I) ∫ dθ / √(V(θ0) − V(θ))，以 θ = c + r sin u 去掉端點奇異性。tp = (θ_min, θ_max) 可直接給定。
  - `.landmarks()` — 
- `V_gen(L, th, l0, tau)` — 
- `dV_gen(L, th, l0, tau)` — 
- `d2ell(L, th)` — 
- `theta_min_closed(L, th0)` — τg = 0、θ0 在 θ = 0 的井裡（θ0 > θ_b）：另一個轉折點。V = ½k(ℓ − ℓ0)² ⇒ ℓ(θ_min) = 2ℓ0 − ℓ(θ0)。
- `genus2_roots(L, th0)` — y² = (ℓ² − ℓmin²)(ℓmax² − ℓ²)(A² − (ℓ − ℓ0)²) 的 6 個根（A = |ℓ(θ0) − ℓ0|）。
- `period_ell(L, th0)` — τg = 0：週期寫成 genus-2 超橢圓曲線上全純微分 ℓ dℓ/y 的週期，用 ℓ = ℓ0 + A sin s 去端點奇異。
- `crit_amplitude(L)` — τg = 0：θ0 > θ_c 時由靜止釋放會越過位壘 θ_b（V(θ_c) = V(θ_b)）。
- `saddle_rate(L)` — τg = 0：位壘 θ_b 的不穩定特徵值。V''(θ_b) = −k(ℓ0 − ℓmin)xR/ℓmin。
- `bifurcation_set(L, n=20001)` — V'(θ) = V''(θ) = 0 解出 (ℓ0, τg)。回傳 (θ, ℓ0(θ), τg(θ))；分母為 0 的地方是 nan。ℓ0、τg 用 L 的 x、k、H，不用 L.tau_g。
- `cusps(L, n=20001)` — 分岔集合的尖點（參數速度 |d(ℓ0, τg)/dθ| 的局部極小且接近 0）。回傳 [(θ, ℓ0, τg), ...]。
- `n_equilibria(L, l0, tau, n=1441)` — V'(θ) = 0 在圓上的解數（l0、tau 可為同形狀陣列）。
- `homoclinic(L, side=+1, eps=1e-08)` — 從位壘鞍點沿不穩定流形 (1, λ_s) 往 side 那一井出發，積到 θ' = 0。
- `melnikov_Fc(L, gam, Om, loop=None, side=+1)` — I = 1 的 θ'' = −V' − γθ' + F cos Ωt：Melnikov 函數有簡單零點 ⇔ F > F_c = γK / |2∫θ̇ sin Ωt dt|。
- `forced_lyap(L, Fs, Om, gam, n_per=400, n_trans=150, steps=200, th0=0.2)` — θ'' = −V'(θ)/I − γθ' + F cos Ωt，一整批 F 同時走固定步長 RK4（每週期 steps 步）＋變分方程。
- `check(verbose=True)` — 

## `combkit.limit_forms`

limit_forms.py —— apostolart 第三批（Apostol《Mathematical Analysis》2e 第 4 章「極限與連續」）10 張平面作品（21–30）的數學。

常數：`SAGE_JSON`、`SQRT2`、`PELL`、`SQ_RHO`、`SQ_ROWS`、`EPS22`、`LINE_M`、`THOMAE_N`、`THOMAE_X0`、`THOMAE_DELTAS`、`CASS_LEVELS`、`CASS_BOX`、`CASS_BALL`、`WRAP_T`、`P27_COEF`、`K27`、`SINE_N`、`DOTTIE`、`COS_ALPHA`、`NEWTON_SEEDS`、`COS_SEEDS`、`JUMP_Q`

- `pell(n)` — (aₙ, bₙ)：aₙ + bₙ√2 = (1 + √2)ⁿ（整數乘法）。
- `ratios(n=8)` — 
- `cauchy_N(eps, n=30)` — 最小的 N 使 m > k ≥ N ⇒ |r_m − r_k| < eps（暴力比 m, k ≤ n）。
- `sqrt2_err(n)` — |aₙ/bₙ − √2| = 1/(bₙ(aₙ + bₙ√2))（因為 aₙ² − 2bₙ² = ±1）。
- `sqrt2_ticks(h, Q)` — (√2 − h, √2 + h) 裡分母 ≤ Q 的最簡分數 [(p, q)]（整數比較，不經過浮點）。
- `best_delta(eps)` — |x − 2| < δ ⇒ |x² − 4| < ε 的最大 δ：右邊 (2 + δ)² = 4 + ε 比左邊 (2 − δ)² = 4 − ε 緊。
- `rule_delta(eps)` — 課本式的推導 |x² − 4| = |x − 2||x + 2| < 5|x − 2|（當 |x − 2| < 1）⇒ δ = min(1, ε/5)。
- `f_xy(x, y)` — 
- `line_limit(m)` — xy/(x² + y²) 沿 y = mx（x ≠ 0）是常數 m/(1 + m²)。
- `f_411b(x, y)` — 習題 4.11(b)：(xy)² / ((xy)² + (x − y)²)。
- `line_limit_411b(m, xs=(0.001, 1e-05, 1e-07))` — 沿 y = mx 走向原點的值（數值）：m ≠ 1 → 0，m = 1 → 1。
- `thomae_points(N=THOMAE_N)` — [0,1] 裡分母 ≤ N 的最簡分數 m/n 與 h = 1/n：[(x, h, n)]（0 = 0/1、1 = 1/1 的 h 都是 1）。
- `count_above(eps)` — {x ∈ [0,1] : h(x) ≥ eps} 的個數 = 分母 ≤ 1/eps 的最簡分數（Farey 數列 F_N 的長度）——有限個。
- `simplest_open(lo, hi)` — 開區間 (lo, hi)（0 ≤ lo < hi，Fraction）裡分母最小的有理數：Stern–Brocot 遞迴（同 topo_forms.simplest_between）。
- `qmin_near(delta)` — (x₀ − δ, x₀ + δ)，x₀ = 1/√2，裡分母最小的有理數 m/n；這個窗裡 h ≤ 1/n。
- `cassini(X, Y)` — |z² − 1| = |z − 1|·|z + 1|（Cassini 卵形線的「高度」）。
- `band_components(a, b)` — 理論：f⁻¹((a, b)) 的連通成分數。b ≤ 1：兩塊（各圍住 ±1）；否則一塊（含 a < 1 < b：經過原點附近接起來）。
- `cassini_oval(c, m=1200)` — 等高線 |z² − 1| = c 的折線（極座標 r² = cos 2θ ± √(c² − sin² 2θ)）：c < 1 兩個卵形、c = 1 雙紐線、c > 1 一圈。
- `cassini_ball_image()` — f 在開圓盤 |z| < 6/5 上的值域：最小 0（在 ±1 取到）、上確界 (6/5)² + 1 = 61/25（在 ±(6/5)i，不在開圓盤裡，取不到）。
- `wrap_arc(t, s)` — 長 2π 的線段 [0, 2π)（弧長 s = 2πx）彎成曲率 t 的圓弧：起點 (0,0)、起點切線朝右。
- `circ_gap(n)` — xₙ = 1 − 1/n：|e^{2πixₙ} − e^{0}| = 2 sin(π/n)。
- `p27(x)` — (T₅(x) + x)/2 = 8x⁵ − 10x³ + 3x：p(−1) = −1、p(1) = 1，中間有 4 個極值。
- `crossings(k)` — p(x) = k 在 [−1, 1] 的根（numpy.roots，取實根）。
- `last_crossing(k)` — Apostol 證明裡的 c = sup{x ∈ [−1,1] : p(x) ≤ k}：就是最大的根。
- `p27_extrema()` — p′(x) = 40x⁴ − 30x² + 3 = 0 ⇒ x² = (15 ± √105)/40；回傳 [(x, p(x))]（由左到右）。
- `sine_zeros(k)` — y = sin(1/x) 的零點 x = 1/(kπ) → 0：(0, 0) 是曲線的聚點，又在線段上，所以集合連通。
- `sine_length(n)` — 曲線在 [1/(nπ), 1/π] 上的弧長：u = 1/x 代換後 ∫_π^{nπ} √(1 + u⁴cos²u)/u² du（mpmath 分段積分）。
- `newton_iter(x0, n)` — 習題 4.68(b)：f(x) = (x + 2/x)/2（Fraction 精確）。
- `cos_iter(x0, n)` — 
- `cos_steps(tol=1e-06, x0=1.0)` — 實際要幾步 |xₙ − p| < tol；以及定理 4.48 證明的界 c αⁿ/(1 − α) < tol 保證的步數（c = |x₁ − x₀|）。
- `jump_rationals(N=10)` — (0,1) 的有理數依分母、再依分子排：1/2, 1/3, 2/3, 1/4, 3/4, 1/5, …（分母 ≤ N）。第 k 個跳 2⁻ᵏ。
- `jump_F(x, K=None)` — F(x) = Σ_{q_k < x} 2⁻ᵏ（嚴格小於：左連續，F(c) = F(c−)）。
- `jump_F_right(x, K=None)` — F(x+) = Σ_{q_k ≤ x} 2⁻ᵏ。
- `jumps_at_least(eps, K=None)` — 跳 ≥ eps 的點數（實際）；習題 4.63 的上界是 (F(1) − F(0))/eps。
- `sage_values()` — 和 sage_check/limit_forms_sage.py 同樣的數字，由本模組算。
- `check_sage()` — 
- `check()` — 

## `combkit.limits_continuity`

limits_continuity.py（由 apostol_ma 的 codes\utils\ma_limits.py 同步）—— Apostol《Mathematical Analysis》第 4 章 Limits and Continuity 的數學（場景記作 ML：from combkit import limits_continuity as ML）

常數：`SAGE_DIR`、`SQRT2`、`R401`、`SQRT2_NS`、`SQRT2_Q`、`PELL`、`RATIOS`、`R402`、`R403`、`CUBE_MAX_X`、`CUBE_MAX`、`R404`、`KEEP_ROWS`、`KEEP_COLS`、`KEEP_BOARD`、`KEEP_STAGES`、`ROOT_TRACK`、`CUBIC_ROOT`、`R405`、`R406`、`NEWTON`、`COS_ITER`、`DOTTIE`、`ALPHA_COS`、`R407`、`FIVE`、`FIVE_F`、`JUMP_Q`、`R408`

- `seq401(n)` — 
- `n_for_eps(eps)` — 
- `sqrt2_q(n)` — B(√2; 1/n) 裡分母最小的有理數（定理 4.4 的 xₙ）。
- `pell(n)` — 
- `cauchy_N(eps, terms=RATIOS)` — 
- `delta_rule_sq(eps)` — 
- `best_delta_sq(eps, p=2)` — 
- `along_line(m)` — 
- `ex417_gap(x)` — 
- `preimage_sq(lo, hi, lc=False, rc=False)` — f(x) = x² 對區間 (lo, hi)（0 ≤ lo < hi，Fraction 的平方數）的逆像。
- `image_sq_sym(r)` — f(x) = x² 對 (−r, r) 的正像 [0, r²)。
- `cubic(x)` — 
- `bisect_root(f, a, b, depth)` — 
- `topo_sine(n=2000, x0=0.004)` — 拓撲學家的正弦曲線（圖 4.5）：線段 [−1, 0]×{0} 與 (x, sin(1/x))，x ∈ [x0, 1]（x 用 1/x 等距取點，免得振盪處太稀）。
- `local_delta(p, eps)` — 
- `newton_iter(n, x0=Fr(1))` — 
- `cos_bound(n)` — 
- `one_sided(f, c=0.0, side=1, tol=0.001)` — 數值單側極限：在 c + side·h（h = 10⁻³..10⁻⁹ 的幾何序列，每個尺度取 40 點）看值是否收斂；不存在回傳 None。
- `jump_F(x, strict=True)` — 
- `card_values(code)` — 
- `check()` — 

## `combkit.little_forms`

little_forms.py —— 多項式的根與特徵值（littleart）的數學：大量多項式的根、矩陣特徵值的點雲與隨機矩陣的分布。

常數：`DATA`、`LW_DEG`、`LW_BOX`、`DRAGON_Z`、`ZO_DEG`、`UNITY`、`BOH_N`、`GIN`、`GUE_N`、`MP_C`、`KAC_N`、`SZEGO_N`、`ALG`、`SURMISE`

- `poly_roots(C)` — 
- `coef_batches(alphabet, n, lead=1, batch=1 << 16, const=None)` — 首項 lead、其餘 n 個係數（a_{n−1} … a_0）取自 alphabet；const 給定時常數項固定。依字典序分批產生。
- `hist_add(H, Z, box)` — 
- `root_hist(alphabet, degs, box, W, H, lead=1, const=None)` — 
- `dragon(z, depth=20)` — Σ_{k<depth} a_k z^k，a_k = ±1：逐位加倍（2^depth 個點）。
- `bohemian(kind, n=None, M=400000, seed=34)` — 
- `ginibre(N, M, real=False, seed=1)` — 
- `eks_real(N)` — Edelman–Kostlan–Shub（1994）系理 5.2：N 偶數 E = √2 Σ_{k=0}^{N/2−1} (4k−1)!!/(4k)!!；
- `hermite_functions(N, x)` — φ_0 … φ_{N−1}（∫ φ_j φ_k = δ_jk）：φ_{k+1} = √(2/(k+1)) x φ_k − √(k/(k+1)) φ_{k−1}。
- `gue_density(N, x)` — 
- `semicircle(t)` — 
- `mp_density(c, x)` — 
- `narayana_moment(c, k)` — 
- `wishart(N, c, M, seed=2)` — 
- `random_poly_roots(kind, n=KAC_N, M=2000, seed=3)` — 
- `real_root_count(A)` — 每個多項式（a_0 … a_n）的實根個數：Sturm 序列太慢，用 companion 特徵值的虛部 < 1e−9·|根|。
- `kac_expected_real(n, m=200001)` — Kac 密度在 [−1, 1] 上積分，再乘 2（t ↦ 1/t 對稱）；端點附近用 t = tanh(s) 換變數。
- `surmise(beta, s)` — 
- `spacings(beta, N=240, M=300, seed=5, bulk=0.5)` — GOE（β=1）、GUE（2）、GSE（4）矩陣，或 Poisson（β=0）。用半圓律的累積分布展開，取中間 bulk 的最近鄰間距。
- `szego_roots(n, dps=None)` — 
- `szego_curve(m=2000)` — |z e^{1−z}| = 1、|z| ≤ 1：極座標 z = r e^{iθ}：log r + 1 − r cos θ = 0，對每個 θ 解 r ∈ (0, 1]。
- `erfc_zeros(k=4)` — erfc(w) = 0 的零點在第二、三象限（−1.35 ± 1.99i, …）；起點 √(2πm)·e^{i(135° − 10°/m)}，再用 findroot（Newton）。
- `has_rational_root(coeffs)` — 有理根 p/q：p | a_0、q | a_n，用整數精確代入 Σ a_i p^(n−i) q^i = 0。
- `is_irreducible_numeric(coeffs, roots, tol=1e-06)` — 整係數 coeffs（最高次在前、原始）：可約 ⇔ 有有理根，或（n = 4）有大小 2 的根子集 S 與 b | a_n，
- `algebraic_numbers(dmax=ALG[0], H=ALG[1])` — 回傳 (根, 次數, 高度) 的陣列，與每個 (次數, 高度) 的不可約多項式個數（首項 > 0、原始、高度恰為 h）。
- `sample_polys(alphabet, n, k, seed)` — 
- `sage_input(path)` — 
- `match_roots(a, b)` — 兩組根的最大配對距離（貪心：逐一找最近的）。
- `match_mult(mine, exact, tol=1e-07)` — 依精確根的重數比對：重數 m 的根 r 取我的最近 m 個值，它們的平均要在 tol 內（重根的平均是穩定的），
- `check()` — 

## `combkit.lobe_forms`

lobe_forms.py —— 切削穩定葉的平面藝術（lobeart）用的格點、曲線與數字（numpy；計算都交給 milling_core、dde_core：milling_dde 專案）。

常數：`SAGE_JSON`、`OM`、`K_SD`、`RIDGE_AD`、`HOPF`、`FLIP`、`STABLE`

- `lobe_map(aD=0.05, mode='down', nO=480, nw=240, w_hi=0.006, Om=OM)` — 第 0 列是 w 最小（w_hi/nw）。
- `ridge_whi(aD)` — 02 每條稜線的切深上限：淺浸入的臨界切深深，上限跟著放大；至少 3 mm（深浸入時瓣之間的峰很高）。
- `ridge(aD, nO=360, nw=96)` — 
- `k1_full()` — 
- `turning_lobes(n_lobes=12)` — 
- `chatter_freq(argmu, Omega)` — 
- `sims()` — 三個點的時域模擬（MC.simulate，400 齒、每齒 100 步）。快取。
- `mult_loci(Omega, ws, aD=0.05, mode='down')` — 
- `mathieu_grid(A, E, steps=3000)` — x'' + (a + ε cos t) x = 0 從 t = 0 到 2π，兩組初值一起積（RK4）：回傳 tr Φ（形狀同 A）。
- `mathieu_map(na=640, ne=360, a_rng=(-1.0, 6.5), e_rng=(0.0, 6.0))` — 
- `dmathieu_map(eps, nd=480, nb=400, d_rng=(-1.0, 5.0), b_rng=(-1.5, 1.0))` — 
- `lambert_loci(taus, branches=range(-6, 6))` — 
- `hutch_loop(rtau)` — 
- `numbers()` — 
- `check()` — 

## `combkit.milling_core`

milling_core.py —— milling_dde 第 M 章（銑削顫振）的數學模組（純 Python＋numpy／scipy；檔尾 check() 是自我測試）

常數：`PAR`

- `expm_batch(M, order=18)` — Matrix exponential of a stack of small matrices (scaling & squaring).
- `step_maps(a0bar, bbar, a1, dt)` — Exact solution over one step of y' = A_i y + c_i xhat with xhat const.
- `monodromy(P, R)` — Approximate monodromy matrix Phi = G_{k-1} ... G_0 acting on
- `step_average(f, T, k, sub=24)` — Average of f(t) over each of the k steps of [0, T] (midpoint rule).
- `multipliers(a0bar, bbar, a1, T)` — 
- `mathieu_trace(a, eps)` — Trace of the 2pi-monodromy matrix of x'' + (a + eps cos t) x = 0.
- `mathieu_transitions(eps, a_lo=-2.0, a_hi=6.5, n=900)` — Values a where x''+(a+eps cos t)x=0 has a 2pi-periodic (tr=2) or
- `delayed_mathieu_count(delta, b, eps, k=40)` — x'' + (δ + ε cos t) x = b x(t − 2π)：半離散化的不穩定乘子個數（0 = 穩定）。
- `specific_force(t, Omega, aD, mode, p=PAR)` — h(t) = sum_j g_j sin(phi_j) (Kt cos(phi_j) + Kn sin(phi_j))  [N/m^2].
- `mean_specific_force(aD, mode, p=PAR)` — 
- `max_mu_milling(Omega, w, hbar_steps, p=PAR)` — 
- `analytic_turning_lobes(k1, p=PAR, lobes=12, n=4000)` — Stability lobes of x''+2 zeta wn x'+wn^2 x = -(w k1/m)(x - x(t-tau)).
- `analytic_wcrit(Omega, k1, p=PAR)` — Lower envelope of the analytic lobes at given spindle speeds.
- `sd_wcrit(Omega, hfun, k, w_hi, p=PAR, tol=0.0001)` — Critical depth by bisection on max|mu| = 1 (lowest unstable w).
- `stability_map(aD, mode, Om, ws, k=40)` — 
- `cut_angles(aD, mode)` — 
- `simulate(Omega, w, aD=0.05, mode='down', fz=0.0001, n_teeth=400, M=200, p=PAR)` — m x'' + c x' + k x = Σ_j g_j F_x,j，h_j = max(0, (f_z + x(t) − x(t − τ)) sin φ_j)；RK4，步長 τ/M，零歷史。
- `ode_monodromy(w, Omega, aD, mode, mu, p=PAR)` — Monodromy over tau of xi'' + 2 zeta wn xi' + (wn^2 + (1-1/mu) w h/m) xi = 0.
- `pd_depth_hill(Omega, aD=0.05, mode='down', w_lo=0.0002, w_hi=0.006, n=117)` — μ = −1 邊界：det(Φ_ode(τ) + I) = 0 的最小切深 w [m]（找不到回傳 nan）。
- `tooth_period(Omega, p=PAR)` — τ = T = 60/(N Ω) [s]（報告式 (1)）。
- `turning_wmin_formula(k1, p=PAR)` — 車削解析穩定瓣的最小值 w_min = 2ζ(1+ζ) k / k1，k = m ω_n²（報告 §4）[m]。
- `chatter_frequencies(mu, Omega, p=PAR, ells=range(-3, 4))` — 乘子 μ = |μ| e^{iθ} 對應的顫振頻率 (±θ/2π + ℓ) f_T [Hz]，f_T = 1/τ（報告命題 3.4）。
- `hbar_of(Omega, aD, mode, k=40, p=PAR)` — 
- `dominant_multiplier(Omega, w, aD=0.05, mode='down', k=40, p=PAR)` — 
- `screen_numbers()` — 場景字幕與導讀要用的數字（全部由本模組算出；check() 逐一核對）。
- `check()` — 

## `combkit.mobius_angel`

mobius_angel —— 用數學公式做的莫比烏斯帶（「莫比烏斯天使」：米白金邊、金葉、眼睛、紫色的扭轉處），體素化成假 3D 像素圖（numpy＋Pillow，不需要 manim）

常數：`NAVY`、`CREAM`、`PURPLE`、`TAU`

- `twist_angle(u: np.ndarray, k: float | None=0.45)` — θ(u)：帶子寬度方向和外法向的夾角。k=None 平均扭轉；k>0 扭轉集中在 u = 0（＝2π）附近。θ(2π) − θ(0) = π。
- `mobius_frame(u: np.ndarray, rx: float=30.0, rz: float=40.0, k: float | None=0.45, twist_at: float=0.55)` — 中心線 C(u)、寬度方向 b(u)、曲面法向 n(u)（沿中心線），都是 (N, 3)。座標 x 右、y 深度、z 上。
- `mobius_point(u, v, w: float=12.0, **frame_kw)` — P(u, v) = C(u) + v·w·b(u)。u、v 同形狀的陣列。
- `voxelize(points: np.ndarray, colours: np.ndarray, depth_key: np.ndarray | None=None)` — 曲面取樣點 (N, 3)（x 右、y 深度、z 上，單位＝體素）＋顏色 (N, 3) → 體積 [z, y, x, rgba]（z = 0 是地面）。
- `angel_variation(variant: int=0)` — 花紋的細節參數。variant = 0 是原本的花紋；其他整數照同一套規則、細節微妙不同：
- `angel_texture(s, v, front, L, s_bottom, w, var: dict | None=None)` — 帶子上的花紋。s：沿中心線的弧長（體素，s = 0 是扭轉中心），v ∈ [−1, 1]，front：這一層是不是朝正面的那面。
- `mobius_angel_volume(k: float | None=0.45, twist_at: float=0.55, rx: float=30.0, rz: float=40.0, w: float=12.0, thickness: float=1.0, nu: int=3600, nv: int=96, nt: int=9, light: float=0.18, variant: int=0)` — 莫比烏斯天使的體積 [z, y, x, rgba]。k=None：扭轉平均；k>0：扭轉集中（越小越集中）。
- `ortho_views(vol: np.ndarray)` — 體積的四個正投影（RGBA，原生像素）：TOP（從上往下）、SIDE（沿 +x 看）、FRONT（從 −y 看）、BACK（從 +y 看，左右鏡射）。
- `view_sheet(views, path=None, labels=('TOP', 'SIDE', 'FRONT', 'BACK'), scale: int=5, bg=NAVY, label_colour=CREAM)` — 四視圖排成一列（深藍底、分隔線、底下標字），像素用最近鄰放大。path 給了就存檔。

## `combkit.mod_forms`

mod_forms.py —— 模形式的色相圖（modart）的數學：Eisenstein 級數 E_k、判別式 Δ、j 不變量、模 λ 函數的 q 展開與求值，

常數：`DATA`、`NTERMS`、`TAU_N`、`PART_N`、`J_N`、`EK`、`CM_D`、`CM_J`

- `sigma(k, n)` — 
- `eisenstein(k, N=NTERMS)` — 
- `delta(N=TAU_N)` — τ(n), n = 1…N：Δ = q · (∏(1 − qⁿ)³)^8，∏(1 − qⁿ)³ = Σ (−1)^k (2k + 1) q^{k(k+1)/2}（Jacobi）。
- `j_coeffs(N=J_N)` — j = E4³/Δ。Δ = q·D(q)，D = Σ τ(n+1) qⁿ；j = q⁻¹ E4³/D。
- `partitions(N=PART_N)` — 
- `reduce(tau, maxit=400)` — 
- `weight(name)` — 
- `evaluate(name, tau)` — 
- `invariant(name, tau)` — 
- `to_disk(t)` — 
- `to_half(w)` — 
- `domain_rgb(F, cols, nb=12, step=1.0, light=0.35, bg=None, mask=None)` — 相位分 nb 個色相帶（沿 cols 循環），log|F| 每 step 一條明暗交替的帶。
- `cm_points()` — 
- `check()` — 

## `combkit.multivariable_calculus`

multivariable_calculus.py（由 apostol_ma 的 codes\utils\ma_multivar.py 同步）—— Apostol《Mathematical Analysis》第 12 章 Multivariable Differential Calculus 的數學（場景記作 MV：from combkit import multivariable_calculus as MV）

常數：`SAGE_DIR`、`PI`、`S3`、`R1201`、`R1202`、`R1203`、`R1204`、`R1205`、`R1206`、`R1207`、`R1208`、`MV_ROWS`、`MV_COLS`、`MV_BOARD`、`MV_STAGES`

- `grad(f, p, h=1e-06)` — 
- `jac(F, p, h=1e-06)` — 
- `dirq(f, c, u, h)` — 
- `matmul(A, B)` — 
- `matvec(A, v)` — 
- `f_axes(x, y)` — 
- `f_parab(x, y)` — 
- `f_wiggle(x, y)` — 
- `f_mixed(x, y)` — 
- `f_norm2(x, y)` — 
- `f_xe(x, y)` — 
- `f_sq(x, y)` — 
- `si(x)` — 
- `card_values(code)` — 
- `check()` — 

## `combkit.neuro_forms`

neuro_forms.py —— 神經的節拍（neuroart）用的格點、曲線與數字（numpy／scipy；計算都交給 ds_oscill、ds_neural：Lynch 第 20、21 章）。

常數：`SAGE_JSON`、`HH_I`、`HH_T`、`LOOP_I`、`JJ`、`MEM_T`、`HOP_G`

- `hh_runs(Is=HH_I, T=HH_T, dt=0.025)` — 
- `hh_loops(Is=LOOP_I)` — 
- `fhn_hopf()` — 
- `fhn_field(C)` — 
- `fhn_C()` — 
- `fhn_cycles(Cs=None)` — 
- `adder()` — 
- `multiplier()` — 
- `jj_run(k, b, T=200.0, z0=(0.0, 0.0), n=20001)` — 
- `mem_loops(Ts=MEM_T, w0=0.5)` — 
- `recall_seed(key, start=0)` — 從 start 往上找第一個「1/3 的格子翻面之後，非同步回憶回到原數字」的種子。
- `recall_frames(keys=D20.DIGIT_KEYS, n_frames=8)` — 
- `hop_landscape(g=HOP_G, n=400, lim=0.985)` — 
- `hop_paths(g=HOP_G, starts=None, T=14.0)` — 
- `nm_bif(b_rng=(-6.0, 1.5), nb=1600, n=2000, burn=600)` — 
- `numbers()` — 
- `check()` — 

## `combkit.nv_core`

nv_core.py —— Saiphet & Braun, PRA 111, 022604 (2025) 的數學：自旋 1 NV 鏈的精確小系統計算（純 numpy／scipy）。

常數：`TWO_PI`、`HERE`、`DATA`、`MU0`、`MU_B`、`H_PLANCK`、`G_S`、`D_ZFS`、`B_SPLIT`、`B_Z`、`OMEGA`、`J0_PAPER`、`DT`、`PRESETS`、`R_LIST`、`I3`、`TRUNC_CHIS`、`_CACHE`

- `spin1()` — 
- `site_op(op, i, N, d=3)` — 
- `j0_mhz_nm3(g=G_S)` — J_0/2π = μ0 (g μ_B)² / (4π h)，單位 MHz·nm³（論文寫 2π×52）。
- `q_factor(axis=(1, 1, 1), direction=(1, 1, 0))` — q = 3 (r̂·ẑ)² − 1（同一組 NV）。論文的鏈方向 (1,1,0)、主軸 [111] → q = 1。
- `c_dip(r, q=1.0, j0=J0_PAPER)` — 最近鄰（或間距 r）偶極強度 C/2π（MHz）= J_0 q / r³。
- `magic_angle()` — q = 0 的角度 arccos(1/√3)（度）。
- `levels_lab(b)` — 實驗室座標單顆 NV 的能階（不加驅動）：D S_z² + b S_z → (|+1⟩, |0⟩, |−1⟩) 的能量（rad/μs）。
- `nv_axes()` — 鑽石的 4 種 NV 主軸（單位向量）。
- `odmr_lines(B_vec_mT)` — 弱場（長軸近似）下 4 組 NV 的 ODMR 共振頻率（MHz）：D/2π ± γ_e |B·ẑ|，γ_e = g μ_B / h。回傳 shape (4, 2)。
- `b_field_mT()` — 2 g μ_B B_z = 2π×407 MHz 對應的 B_z（mT）。
- `single_h(preset='eq', omega_mult=1.0)` — 
- `hamiltonian(N, r, preset='eq', omega_mult=1.0, full_dip=False)` — N 顆 NV 的鏈（旋轉座標）：Σ 單顆 (3) ＋ 全對全偶極 (5)。間距 r（nm），鏈方向 (1,1,0)、主軸 [111]（q = 1）。
- `pair_op(A, i, B, j, N)` — A 作用在第 i 顆、B 作用在第 j 顆的算符（直接做 Kronecker 積，不做矩陣乘法）。
- `psi0(N)` — 
- `jz_total(N)` — 
- `evolve_pure(H, psi, ts)` — 對角化 H，回傳 ts 各時刻的態（列）。
- `dephasing_matrix(N, gamma)` — L_i = S_z^{(i)} 的去相位在計算基底是逐元素乘：dρ_ab/dt = −(γ/2) Σ_i (m_a^i − m_b^i)² ρ_ab。
- `evolve_rho(H, N, gamma, ts, dt=DT, rho0=None)` — 主方程 (9)(10)，L_i = S_z：Strang 分裂（半步去相位 → 精確么正一步 → 半步去相位），每步 dt。
- `evolve_rho_rk4(H, N, gamma, T, h=0.0001)` — 第二法：直接 RK4 積分主方程（慢，只給 check 用）。
- `rabi_curve(ts, preset='eq', omega_mult=1.0)` — 單顆 NV 從 |0⟩ 出發的 ⟨S_z⟩(t) 與三個布居。
- `rabi_transfer_time(preset='eq', omega_mult=1.0)` — 二能階近似下完全翻到 |−1⟩ 的時間 π/Ω_R，Ω_R = 2 · c Ω / √2 = √2 c Ω。
- `lab_frame_check(T=0.5, h=4e-06)` — 式 (1)（實驗室座標，含 cos ωt 驅動）直接積分，比較 (3)（c = 1/2）的 |−1⟩ 布居。
- `vectorize_rho(rho, N, d=3)` — |ρ⟩⟩：每個位置的 (i, i') 合併成一個 d² 維指標（式 (8)），回傳長度 d^(2N) 的向量。
- `unvectorize_rho(v, N, d=3)` — 
- `bond_svals(x, N, d, cut)` — 
- `mps_svals(psi, N, d=3)` — 純態每條鍵的 Schmidt 係數（奇異值），list 長度 N−1。
- `mpdo_svals(rho, N, d=3)` — 
- `opee(rho, N, d=3, cut=None, normalize=True)` — 式 (12)：S_op = −Σ λ² log₂ λ²，λ 是 |ρ⟩⟩ 在中間鍵的奇異值。normalize=True 時先除以 Σλ² = Tr ρ²（混態才有差）。
- `ent_entropy(psi, N, d=3, cut=None)` — 純態的糾纏熵（log₂），式 (A1)。
- `to_mps(x, N, d, chi=None)` — 左正交 MPS（逐步 SVD）；chi 給定時每條鍵只留 chi 個奇異值。回傳 (張量 list, 每條鍵被截掉的奇異值 list)。
- `from_mps(tensors)` — 
- `truncate_chain(x, N, d, chi)` — 每條鍵只留 chi 個奇異值後重建的向量，與 (11) 的 ε = √(Σ 被截掉的 s²)（所有鍵合計）。
- `truncation_error(rho, N, chi, d=3)` — MPDO 每條鍵截到 chi：回傳 (相對 Frobenius 誤差 ‖ρ−ρ_χ‖/‖ρ‖, ⟨S_z⟩/N 的誤差, ε 式 (11) 除以 ‖ρ‖)。
- `max_bond(N, d)` — 中間鍵的最大可能維度 d^(N//2)。
- `qfi(rho, J)` — 式 (13)：F_Q = 2 Σ_{kl} (p_k − p_l)² / (p_k + p_l) |⟨k|J|l⟩|²（ρ 對生成元 J 的 QFI）。
- `qfi_pure(psi, J)` — 
- `sld(rho, J)` — 式 (14) 的 SLD：∂ρ = −i[J, ρ]，在 ρ 的本徵基底 L_kl = 2 (∂ρ)_kl / (p_k + p_l)。
- `qfi_variational(rho, J, L)` — 式 (15) 方括號裡的量：2 Tr(ρ' L) − Tr(ρ L²)；L = SLD 時等於 F_Q，其他 L 都比較小。
- `ghz_qfi(N)` — (|0…0⟩ + |−1…−1⟩)/√2 對 J_z 的 QFI（= N²，Heisenberg 極限）與每顆等量疊加的乘積態（= N，SQL）。
- `compute_data(verbose=True)` — 產生場景要用的全部曲線（約 1–2 分鐘）。
- `compute_truncation()` — 截斷誤差（t = 0.2 μs、N = 4 的 MPDO 每條鍵截到 χ）：
- `update_data(path=DATA)` — 只重算 compute_truncation() 的部分，併進現有的 npz（不重跑 N = 7）。
- `save_data(path=DATA)` — 
- `load_data(path=DATA)` — 
- `summary()` — 
- `check(verbose=True)` — 

## `combkit.orbit_forms`

orbit_forms.py —— 多體舞蹈（orbitart）的數學：平面 n 體問題（G = 1）、8 字形編舞與 Šuvakov–Dmitrašinović 的週期三體軌道

常數：`DATA`、`FIG8`、`ZOO`、`MASSES`、`ALPHAS`、`MU`、`MU_EM`、`MU_J`、`KEPLER_E`、`POWERS`、`PYTHAG`、`ZOO_FILE`

- `nbody_rhs(m)` — 
- `nbody(m, X0, V0, T, n_out=2000, rtol=1e-12, atol=1e-12)` — 
- `flow_end(m, y0, T, rtol=1e-12)` — 
- `energy(m, X, V)` — 
- `angmom(m, X, V)` — 
- `fig8_state()` — 
- `suvakov_state(p1, p2)` — 
- `refine_periodic(p1, p2, T, it=12, tol=1e-10, rtol=1e-12)` — Gauss–Newton（有限差分的 Jacobian，12 × 3）。回傳 (p1, p2, T, 最後的殘差範數)。
- `zoo_refined(compute=False)` — {名字: (p1, p2, T, 殘差)}：ZOO 的初值經 refine_periodic 修正後收斂（殘差 < 1e-8）的。存在 data/orbit_zoo.json（算一次約半小時）。
- `circular_velocities(m, X)` — 中心構形 X 的剛體旋轉速度：加速度 a_i = −ω² (x_i − c)，速度 ω J (x_i − c)。
- `lagrange_state(m=MASSES, s=1.0, alpha=1.0)` — 
- `euler_ratio(m=MASSES)` — x₁ = 0、x₂ = 1、x₃ = 1 + λ：(a₃ − a₁)/(x₃ − x₁) = (a₂ − a₁)/(x₂ − x₁)（加速度和到質心的距離成正比）。
- `euler_quintic(m=MASSES)` — Moulton 的五次方程（第二種算法）：(m₁+m₂)λ⁵ + (3m₁+2m₂)λ⁴ + (3m₁+m₂)λ³ − (m₂+3m₃)λ² − (2m₂+3m₃)λ − (m₂+m₃) = 0。
- `euler_state(m=MASSES, alpha=1.0, s=1.0)` — 
- `cr3bp_rhs(mu)` — 
- `omega(mu, x, y)` — 
- `jacobi(mu, x, y, vx=0.0, vy=0.0)` — 
- `lagrange_points(mu)` — 
- `cr3bp(mu, s0, T, n_out=4000, rtol=1e-11, events=None)` — 
- `lyapunov_orbit(mu, x0, guess)` — 對 x 軸對稱：從 (x₀, 0) 以 (0, ẏ₀) 出發，第一次再穿過 x 軸時 ẋ = 0 → 週期 2t。回傳 (ẏ₀, 週期)。
- `lyapunov_family(mu, L='L1', n=10, step=0.004, first=0.003)` — 
- `kepler(e, a=1.0, n=600)` — 
- `hodograph(e, a=1.0, n=600)` — GM = 1：速度向量的端點。圓心 (0, e/√p)、半徑 1/√p（p = a(1 − e²)）。
- `kepler_numeric(e, a=1.0, n=2000)` — 數值積分一圈（第二種算法），從近日點出發。
- `power_rhs(k)` — 
- `power_orbit(k, r0=1.0, vt=None, T=60.0, n_out=6000)` — vt：初始切向速度（預設是圓軌道速度的 0.8 倍：r0^{k/2}）。
- `apsidal(k)` — 
- `apsidal_numeric(k, eps=0.001)` — 近圓軌道（速度 = 圓軌道速度 × (1 + eps)）：從近心點到遠心點的轉角。
- `pythag(T=PYTHAG['T'], n_out=14000, rtol=1e-13)` — 
- `binary_energy(m, X, V, i, j)` — 
- `sage_input(path)` — 
- `check()` — 

## `combkit.perm_forms`

perm_forms.py —— 排列多面體的平面藝術（permart）用的幾何與數字（numpy＋scipy；不 import manim）。

常數：`SAGE_JSON`、`ZONO_ORDER`

- `proj(V)` — 
- `hull_faces(P)` — 
- `fvector(P)` — 
- `rot(az, el)` — 
- `solid()` — 
- `facet_subset(face)` — 這一面的頂點有共同的「位置子集 S 拿最小的 |S| 個值」；回傳 S（位置 1..4）。
- `axis_class(S)` — 
- `hex_tiles(r)` — 
- `honeycomb(r, R)` — 
- `covolume(n)` — 
- `walk(kind, n)` — 
- `steps(seq, closed=False)` — 
- `barcode(kind, n)` — 
- `coxeter(n)` — 
- `mahonian(n)` — 
- `weak_order(n, spread=None)` — 回傳 pos{w: (x, y)}（y = 逆序數，x ∈ [−½, ½]·同層寬度）與邊 [(w, w', k)]（交換位置 k, k+1，k 從 1 起）。
- `fubini_grid()` — 75 個有序分割依塊數 1, 2, 3, 4 排（1 + 14 + 36 + 24）；每個給 (塊數, 各位置所在的塊 0..k−1)。
- `zonotope_steps(order=ZONO_ORDER, n=4)` — 
- `unfold(seed)` — 隨機 DFS 生成樹展開；回傳 {面編號: 2 維多邊形} 與樹的邊，或重疊時回傳 None。
- `net(tries=400, w=13.2, h=6.3)` — 
- `staircase(n)` — 
- `syt_all(shape)` — 形狀 shape 的全部標準楊表（list of list of rows）；由最大的數放在角落遞迴。
- `hook_walk(shape, rng)` — Greene–Nijenhuis–Wilf：均勻抽一個標準楊表。
- `edelman_greene(T, n)` — T：階梯形 δ_n 的標準楊表。每次取最大數所在的角落 (i, j)（i + j = n − 2）記下 s_{j+1}，
- `is_reduced_w0(word, n)` — 
- `reduced_word_count(n)` — 
- `stanley(n)` — 
- `sorting_network(n, seed)` — 
- `wiring(n, word)` — pos[v][t]：值 v（0..n−1）在第 t 步之後的位置（t = 0..N）。
- `numbers()` — 
- `check()` — 

## `combkit.perm_hedron`

perm_hedron.py —— 排列多面體（permutohedron）的數學（純 Python＋numpy，不 import manim；記作 PH）

常數：`SAGE_JSON`、`PLACE_COLORS`

- `vertices(n: int)` — 
- `edges(n: int)` — 
- `degree(n: int)` — 
- `edge_count(n: int)` — 
- `coord_sum(n: int)` — 
- `edge_length2(a, b)` — 
- `edge_places(a, b)` — 
- `ordered_partitions(n: int)` — {1..n} 的所有有序分割，每塊是 frozenset（元素是「位置」1..n）。
- `face_vertices(blocks)` — 
- `face_dim(blocks)` — 
- `stirling2(n: int, k: int)` — 
- `T(n: int, k: int)` — 
- `ordered_bell(n: int)` — 
- `face_counts(n: int)` — [f_0, f_1, …, f_{n−1}]：由有序分割數出來。
- `facets(n: int)` — 
- `facet_vertex_count(n: int, s: int)` — 
- `rado_inside(x, tol: float=1e-09)` — 
- `zonotope_vertices(n: int)` — Σ_{i<j} [e_i, e_j] 的所有「頂點候選」：每條線段取一端（i 或 j 得 1 分）→ 得分向量，再加 (1, …, 1)。
- `lattice_gens(n: int)` — 
- `tile_index(x, n: int)` — x 在哪一塊（平移向量 L ∈ A*_{n−1} 的整數組合）：試 −5..5 的係數，嚴格在內部才算。
- `act(g, v)` — g 是位置的排列（0 起算）：新頂點的第 i 個坐標 = v[g[i]]。
- `check()` — 

## `combkit.permuto_ham`

permuto_ham.py —— 排列多面體 P_n（S_n 對相鄰換位 s_1 … s_{n−1} 的 Cayley 圖）的 Hamilton 圈：全部列舉，按圖的自同構分類

- `permutohedron(n)` — 
- `ham_cycles(G)` — 
- `edgeset(c)` — 
- `word(G, c)` — 
- `automorphisms(G)` — 
- `canon_word(w)` — 
- `doubly_adjacent(w)` — 
- `classify(n=4)` — 
- `tutte_layout(perms, G)` — 
- `draw(ax, perms, G, pos, c, title='', labels=False, color='crimson')` — 
- `check()` — 

## `combkit.pers_forms`

pers_forms.py —— 持續同調的條碼（persart）的數學：點雲（圓、8 字形、環面、Klein 瓶、球面、三個圓）、

常數：`DATA`、`CIRCLE`、`FIG8`、`TORUS`、`KLEIN`、`SPHERE`、`THREE`、`NOISES`、`LOOM`

- `lcg(seed, k)` — 
- `circle(n, noise=0.0, seed=1, r=1.0, c=(0.0, 0.0))` — 
- `figure8(n, noise=0.0, seed=2)` — 
- `torus(n, seed=3, R=2.0, r=1.0)` — 均勻（依面積）取樣：拒絕法用 (R + r cos v)/(R + r) 的接受率。
- `klein(n, seed=4, R=2.0, r=1.0)` — ℝ⁴ 裡的 Klein 瓶：((R + r cos v) cos u, (R + r cos v) sin u, r sin v cos(u/2), r sin v sin(u/2))。
- `sphere(n, seed=5)` — 
- `three_circles(n, seed=6)` — 
- `maxmin(P, k)` — 
- `rips(P, rmax, maxdim=2)` — 
- `persistence(P, rmax, maxdim=2)` — 
- `betti(bars, r)` — 
- `sublevel(f)` — 一維 H0 sublevel 持續：依值由小到大加入點，合併時較年輕（最小值較高）的分量死亡（elder rule）。
- `random_walk(n=WALK_N, seed=WALK_SEED)` — 11 的函數：14 個隨機相位的正弦波（振幅 k^−0.6）之和，取 n 點（名字沿用，不是漫步）。
- `clouds()` — 
- `check()` — 

## `combkit.point_topology`

point_topology.py（由 apostol_ma 的 codes\utils\ma_topo.py 同步）—— Apostol《Mathematical Analysis》第 3 章 Elements of Point Set Topology 的數學（場景記作 MT：from combkit import point_topology as MT）

常數：`SAGE_DIR`、`TOL`、`INF`、`X34`、`Y12`、`R301`、`DISK_PT`、`R302`、`S303_SMALL`、`S303_BIG`、`R303_FIRST`、`R304`、`EX32`、`EX32_IN_S`、`SIN_TRACK`、`LISS_TRACK`、`CANTOR_PT`、`RB_X`、`RB_R`、`R306`、`COVER_01`、`GREEDY`、`R307`、`BALL_AREA`、`METRIC_TEX`、`R308`、`TOPO_ROWS`、`TOPO_COLS`、`TOPO_BOARD`、`_R8`、`TOPO_STAGES`

- `dot(x, y)` — 
- `norm(x)` — 
- `norm1(x)` — 
- `norminf(x)` — 
- `vadd(x, y)` — 
- `vsub(x, y)` — 
- **class `Interval`** — 
  - `.empty()` — 
  - `.contains(x)` — 
  - `.key()` — 
  - `.tex()` — 
- **class `IntervalSet`** — 
  - `.of(ivs)` — 
  - `.contains(x)` — 
  - `.is_empty()` — 
  - `.union(other)` — 
  - `.complement()` — 
  - `.inter(other)` — 
  - `.minus(other)` — 
  - `.interior()` — 
  - `.closure()` — 
  - `.boundary()` — 
  - `.is_open()` — 
  - `.is_closed()` — 
  - `.is_bounded()` — 
  - `.components()` — 
  - `.component_of(x)` — 
  - `.max_radius(x)` — 
  - `.tex()` — 
- `iv(s)` — '(0,1)'、'[0,1)'、'{2}'、'(-inf,0]'、'(1/3,1/2)' → Interval。
- `ivset(*strs)` — 
- `kick_out_n(x)` — ⋂(−1/n, 1/n)：x > 0 第一次不在 (−1/n, 1/n) 裡的 n（1/n ≤ x）。
- `first_rational(comp, N=400)` — ℚ⁺ 的蛇形清單（第 2 章 A207：1, 1/2, 2, 1/3, 3, …）裡第一個落在開區間 comp = (a, b) 的有理數 → (有理數, 號碼)。
- `inv_n(N)` — 
- `ball_count(points, x, r, exclude_center=False)` — 
- `sin_points(N=2000)` — 
- `bisect_track_1d(points, a=1, depth=8)` — 
- `lissajous_points(N=2000)` — 
- `bisect_track_2d(points, a=1, depth=6)` — J₁ = [−a,a]²（第 0 項，邊長 2a），之後每次切成 4 塊取點最多的（同樣多依左下、右下、左上、右上）。
- `cantor_level(k)` — 
- `ternary(x, k)` — 
- `simplest_between(lo, hi)` — 開區間 (lo, hi)（0 ≤ lo < hi，Fraction 或 hi = INF）裡分母最小的有理數（Stern–Brocot 遞迴）。
- `rational_ball(x=RB_X, r=RB_R)` — 
- `disk_t_range(a, b)` — 
- `cover_15(N)` — 
- `greedy_subcover(intervals, a, b)` — 用開區間蓋住 [a, b]：從 a 開始，每次在蓋住目前這一點的區間裡挑右端最遠的。
- `heine_borel_Q(used, A=None)` — 
- `metric(kind, p=None)` — 
- `ball_outline(kind, r=1.0, center=(0.0, 0.0), n=200, p=None)` — 球 B(center; r) 的邊界（list of (x, y)，逆時針，n 點）。
- `sqrt2_ceils(K=5)` — √2 的小數無條件進位到 k 位（k = 1..K）：都在 (√2, √3) 裡、都是有理數、往 √2 擠。
- `card_values(code)` — 
- `check()` — 

## `combkit.poly_forms`

poly_forms.py —— 多面體與四維正多胞體（polyart）的數學：六個四維正多胞體、單純形／超立方體／正軸體、

常數：`DATA`、`PHI`、`REGULAR`、`FAMILY_N`、`SCHLEGEL_DELTA`、`RINGS`、`ZONO`、`SLICES`、`SLICE_S`、`NAMES`、`PLATONIC`、`ARCHIMEDEAN`、`EVEN4`、`NETS_FILE`

- `unit(v)` — 
- `dedupe(P, dec=6)` — 
- `affine_coords(V)` — V 在仿射包裡的座標：以重心為原點的正交基（列是基向量）。
- `hull(V)` — 刻面：(頂點指標的 frozenset, 單位外法向量 n（原座標）, h)，n·x = h。用所有點判斷共面，不靠三角化。
- `extreme_points(V)` — 凸包的頂點（指標，由小到大）。
- `face_levels(V, facets=None)` — 各維的面（頂點集合）：k 維面 = (k+1) 維面與刻面的交集中維數是 k 的。
- `f_vector(V, facets=None)` — 
- `min_edges(V, rtol=1e-06)` — 
- `simplex(n)` — 
- `cube(n)` — 
- `cross(n)` — 
- `cell24()` — 
- `cell600()` — 
- `cell120()` — 600 胞體的 600 個四面體胞的重心（對偶）。
- `duoprism(p, q)` — 
- `regular(key)` — 
- `simple_roots_A(n)` — 
- `simple_roots_B(n)` — 
- `simple_roots_F4()` — 
- `simple_roots_of(R, v=None)` — 非晶體的根系也適用：正根中不能寫成其他正根的非負組合的就是單根。
- `simple_roots(t)` — 
- `refl(a)` — 
- `coxeter_plane(S)` — 
- `rings_of(P2, dec=4)` — 
- `petrie(key)` — 
- `family_petrie(kind, n)` — 
- `family_f(kind, n)` — 公式：f_k(Δ_n) = C(n+1, k+1)，f_k(□_n) = 2^{n−k} C(n, k)，f_k(◇_n) = 2^{k+1} C(n, k+1)。
- `schlegel(V, k=0, delta=0.3, facets=None)` — 從刻面 k 外面一點 p = c + δ·R·n 做中心投影到刻面所在的超平面。回傳 3D 座標、4D 深度（離刻面的距離）、刻面。
- `schlegel_limit(V, k=0)` — 視點 p = c + δ·R·n 要在刻面 k 的外側、其他刻面的內側（只看得到這一個刻面）：δ 的上限。
- `qmul(a, b)` — 
- `qconj(a)` — 
- `hopf_map(q, u)` — h(q) = q u q̄（u 是純四元數），在右陪集 q⟨ζ⟩ 上是常數。
- `hopf_decagons()` — 
- `hopf_pole()` — S² 上 12 個底點（正二十面體）的一個面心 b，取 h(p) = b 的 p 當投影極點：沒有十邊形經過它，圖形有 3 重對稱。
- `stereo(Q, p)` — S³ → ℝ³：從 p 投影到 p 的正交補空間（基是 B 的列）。
- `mirrors(g)` — 單位鏡面法向量，排成鏈 0 —p— 1 —q— 2（p ≥ q）；基本腔室是 {x : a_i·x ≥ 0}。
- `orbit(v, gens, limit=200)` — 
- `wythoff_point(g, rings)` — 
- `wythoff(g, rings)` — 
- `snub_point(g)` — 
- `snub(g)` — 
- `order_face(V, idx, n)` — 
- `solid(V)` — 3D 凸多面體：只留凸包的頂點（重新編號），面從外面看逆時針。
- `solid_f(S)` — 
- `vertex_config(S, v=0)` — 
- `kaleidoscope()` — {(g, rings 或 'snub'): 頂點}，g = T、O、I。
- `uniform(cfg)` — 
- `face_counts(S)` — 
- `edge_over_radius(S)` — 
- `any_overlap(polys, eps=1e-06)` — 
- `unfold_search(S, seed=0, tries=400, aspect=1.25)` — 找不重疊、最緊湊的展開圖：回傳 (根, [(父, 子)], 旋轉角, 得分)，面用重心的字串表示（和面的編號無關）。
- `place_tree(S, root_key, pairs, th=0.0)` — 依存下來的樹把面攤平；回傳每個面（依 S["F"] 的順序）的 2D 多邊形，置中、轉 th。
- `make_nets(tries=500)` — 搜尋 13 個 Archimedes 多面體的展開圖，存到 data/poly_nets.json（只在檔案不存在時用）。
- `nets()` — {頂點組態: (每個面的 2D 多邊形, 樹的邊數)}。
- `generators(name)` — 
- `zonohedron(G)` — 面：對每個法向 ±m（兩個生成元的外積），面中心 Σ sign(g·m) g/2，面是共面生成元的 zonogon。
- `face_shape(S, fi)` — 四邊形：兩邊夾角（銳角，度，取到 0.1）；多邊形：邊數。
- `prism(n)` — 
- `antiprism(n)` — 
- `lattice_polys()` — {0,…,4}³ 中隨機取 6–14 個格點的凸包（共面的多，f-向量落在 Steinitz 區域內部）。
- `steinitz_points()` — 
- `slice_setup(key)` — (頂點, 邊, 方向 d, h_max)。8、600：頂點先（d 是一個頂點）；24、120：胞先（d 是一個刻面的法向量）。
- `slice4(V, E, d, t, tol=1e-09)` — 
- `slices()` — 
- `sage_input(path)` — 寫出 Sage 對照要用的輸入：隨機格點多面體的點、兩個極帶狀多面體的生成元（有理近似；一般位置，組合型不變）、截面的高度。
- `check()` — 

## `combkit.poster_layout`

poster_layout.py —— 海報的隨機版面（numpy，不 import manim）。座標是設計稿像素：左上角為原點、y 向下。

常數：`LAYOUTS`

- `stream(seed: int, k: int)` — 
- `pick(rng, v)` — 
- `inside(box, W, H)` — 
- `disc_inside(c, r, W, H, n=64)` — 
- `overlap(a, b)` — 
- `letters(word, aspect, W, H, rng, height=(280, 420), layout='zigzag', bleed=0.35, max_overlap=0.12, tries=300)` — 
- `circles(W, H, rng, count=(3, 5), radius=(250, 520), bleed=0.6, tries=300)` — 
- `check()` — 

## `combkit.prime_forms`

prime_forms.py —— 素數的星空（primeart）的數學：Gauss 質數與 Eisenstein 質數、Ulam 與 Sacks 螺旋、

常數：`DATA`、`GAUSS_R`、`EIS_R`、`ULAM_N`、`SACKS_N`、`RACE_X`、`GOLD_N`、`BIG_X`、`ZERO_T`、`CHECKS`、`DIGITS`

- `sieve(n=BIG_X)` — 
- `is_prime_table(n)` — 
- `primes(n=BIG_X)` — 
- `prime_pi(x)` — 
- `li(x)` — 
- `gaussian_primes(R=GAUSS_R)` — 
- `eisenstein_primes(R=EIS_R)` — 
- `ulam(N=ULAM_N)` — 
- `race(X=RACE_X, q=4, A=(3,), B=(1,))` — 
- `goldbach(N=GOLD_N)` — 
- `singular_series(N=GOLD_N)` — 
- `gaps()` — 
- `record_gaps()` — 
- `last_digits()` — 
- `zeta_zeros(T=ZERO_T)` — 
- `psi(x)` — ψ(x) = Σ_{p^k ≤ x} log p（x 是陣列）。
- `psi_explicit(x, K)` — ψ₀(x) ≈ x − Σ_{前 K 對 ρ} 2 Re(x^ρ/ρ) − log 2π − ½ log(1 − x⁻²)。
- `unfolded_spacings()` — 
- `check()` — 

## `combkit.pulsating`

pulsating.py（由 pulsating_am 的 codes\utils\pam.py 同步）—— pulsating_am 的數學模組（Zhang & Fodor, PRL 131, 238302, 2023）

- **class `Params`** — 全部自訂（論文沒給；階段 0 於 2026-11-17 定案）。長度單位：讓 ρ0 π σ0² = 0.9 落在 ρ0 ≈ 1.4。
  - `.with_(**kw)` — 
- `params(rho0, eps=10.0, **kw)` — 依密度選 dt：ρ0 ≥ 1.65 時重疊深、排斥硬，用 1e-3（2e-3 會發散）。
- `sigma(theta, p)` — 式 (2)：σ(θ) = σ0 (1 + λ sin θ)/(1 + λ)。
- `U(a, U0=1.0)` — 排斥位能 U(a) = U0 (a^-12 − 2 a^-6)（a < 1），否則 0。
- `dU(a, U0=1.0)` — U'(a) = 12 U0 (a^-7 − a^-13)（a < 1；在 a = 1 連續地降到 0）。
- **class `State`** — 
  - `.N()` — 
  - `.copy()` — 
- `rates(p, st)` — 確定性速度（vx, vy, vθ）。
- `rates_brute(p, st)` — 暴力 O(N²)（numpy）：核對用。
- `init_state(p, N, seed=0, theta=None, relax_steps=3000)` — 隨機位置 → 只用排斥、限制步幅地鬆弛（去掉大重疊）；相位預設隨機（或給 theta(x, y) 函數）。
- `min_gap(p, st)` — 最近一對的 a = r/(σi+σj)（鬆弛後應該 > 0.8，否則一開始的力太大）。
- `run(p, st, t_end, sample_dt=0.5, obs_dt=0.05, seed=1, keep_frames=True, progress=False)` — 從 st 積分到 st.t + t_end（st 會被更新）。回傳 dict：
- `kuramoto_pair(delta0, eps, t)` — 只看同步項的兩顆：Δ' = −2ε sin Δ，Δ(t) = 2 arctan[tan(Δ0/2) e^{−2εt}]。
- `adler_period(omega, K)` — θ' = ω − K cos θ 的週期 2π/√(ω² − K²)（K < ω）；K ≥ ω 時卡住，回傳 inf。
- `hydro_homog(eb, rho0, D_th, omega)` — 式 (7) 的均勻解（c = 0）：回傳 (R², Ω)；無序時 R² = 0、Ω = ω。
- **class `Hydro`** — 式 (7) 的參數（本系列自訂；D_th = 1 讓有序線 ε̄ρ0 = 2、CW/CCW 線 ε̄ρ0 = 6 和 Fig. 4(a) 的位置相近）。
  - `.c(rho0)` — 
  - `.with_(**kw)` — 
- `hydro_F(psi, R, eb, h)` — 均勻解的 ψ 方程 ψ' = Ω − c F(ψ) 裡的 F。
- `hydro_state(eb, rho0, h, npsi=721)` — 均勻態的分類：'D'（無序）、'A'（arrested）、'CW'、'CCW'；回傳 (類別, R, 平均轉速)。
- `hydro_rhs_homog(t, y, eb, rho0, h)` — 均勻（無梯度、無噪音）的式 (7)，給 solve_ivp 核對 hydro_state。
- `hydro_run(eb, rho0, h, n=128, size=100.0, t_end=200.0, dt=0.01, noise=True, seed=0, frame_dt=0.5, A0=None, progress=False)` — 二維週期盒子上的式 (7)：擬譜法，線性部分（α + iω − D k²）用積分因子精確處理，非線性與噪音用 Euler。
- `defects(A)` — 相位場的缺陷：每個格點方塊繞一圈的相位變化 / 2π（+1、−1、0）。週期邊界。
- `particle_field(x, y, theta, L, cell=2.0)` — 粒子 → 粗粒化相位場 A = 每格 Σ e^{iθ}（格寬約 cell，週期邊界）。空格補 0（defects 會當成相位 0）。
- `particle_defects(x, y, theta, L, cell=2.0)` — 粒子畫面裡的缺陷：粗粒化後 defects() 的 +1、−1 個數（低密度、無序時雜訊也會算成缺陷，只在有序背景裡可靠）。
- `check()` — 

## `combkit.pulsating_raster`

pulsating_raster.py（由 pulsating_am 的 codes\utils\pam_raster.py 同步）—— 把粒子畫成點陣圖（numpy＋Pillow，不用 manim）；之後場景用 combkit ds_draw.FrameFlip 換幀。

常數：`BG`、`ANCHORS`、`_M1`、`_M2`、`_LAB`

- `phase_rgb(theta)` — θ（任意實數）→ sRGB（0–1），形狀 (..., 3)。
- `particles(x, y, theta, L, sigma, size=720, ss=2, bg=BG, alpha_bg=255, crop=None)` — 畫粒子：每顆一個實心圓（半徑 = σ(θ)），顏色 = 相位。ss 倍超取樣後縮小（反鋸齒）。
- `color_wheel(size=200)` — 相位色輪（圖例）。

## `combkit.pulsating_sound`

pulsating_sound.py（由 pulsating_am 的 codes\utils\pam_sound.py 同步）—— pulsating_am 的音效（在 codes\ 底下 import：from combkit import pulsating_sound as PS）

常數：`SRC`、`CACHE`、`RATE`、`PROC_VERSION`、`BED`、`SFX`

- `enabled()` — 
- `prepare(key)` — 回傳處理好的 wav 路徑（有快取就直接用；SFX 改了會自動重做）。
- `length(key)` — 處理後的長度（秒），給場景估算留白用。
- `at_progress(run_time, rate_func, s)` — 一個 run_time 秒、用 rate_func 的動畫，進度到達 s（0–1）的時刻（秒）。
- `cue(scene, key, at=0.0, gain=0.0)` — 在「場景現在的時間 + at 秒」放一個音效。要在 self.play 之前呼叫（at 是這次 play 裡的秒數）。
- `cue_series(scene, key, times, gain=0.0, min_gap=0.15, max_n=16)` — 一串事件（例如相圖上的點陸續出現）：相鄰太近的省略，最多 max_n 聲，越後面越輕一點。
- `beats(scene, t0, period, n, key='beat', gain=0.0)` — 脈動對齊：從 at = t0 起每 period 秒一聲，共 n 聲。
- `phase_hits(ts, theta, level=1.5707963267948966)` — 相位 θ(t)（未取模、遞增為主）每次越過 level + 2πk 的時刻（線性內插）。
- `bed(scene, key, duration, at=0.0, fade_in=1.0, fade_out=1.5, gain=0.0)` — 鋪底：剪成剛好 duration 秒（不夠就循環），頭尾淡入淡出；聲音不會超出這段時間。
- `play(scene, *anims, sfx=None, at=0.0, **kw)` — cue 加 play：PS.play(self, FadeIn(x), sfx="question")。
- `check(verbose=True)` — 
- `preview()` — 

## `combkit.pulsating_subs`

pulsating_subs.py（由 pulsating_am 的 codes\utils\pam_subs.py 同步）—— 從場景做字幕檔（.srt）：空跑場景記下每句 PV.say 的時間，數學式 $...$ 轉成 Unicode 文字

常數：`PAD`、`GAP`、`GREEK`、`SYM`、`SUP`、`SUB`、`ACCENT`

- `dry_run(scene_cls, **scene_kw)` — 空跑 scene_cls：時間和真的 render 一樣（每次 play／wait 都是 1/fps 一格往前，最後一格會超過一點），
- `tex2text(s)` — 
- `caption_text(parts)` — 
- `stamp(t)` — 
- `wrap(text, width=42)` — 英文等有空白的字幕：超過 width 個字就在空白處折成兩行，兩行長度盡量平均（字幕最多兩行；很長的句子每行會超過 width）。
- `srt(lines, pad=PAD, gap=GAP, texts=None)` — PV.LOG 的每句 → SRT 文字。每段從開始念到念完後 pad 秒，不超過下一句開始前 gap 秒。
- `voice_offsets(video, lines, voice_dir=None, sr=8000, step=1)` — 每句配音（前 1.5 秒）在成品聲音裡、字幕開始前後 1–2 秒內做互相關 → [實際位置 − 字幕開始]（秒）。
- `check()` — 

## `combkit.pulsating_voice`

pulsating_voice.py（由 pulsating_am 的 codes\utils\pam_voice.py 同步）—— pulsating_am 的配音（edge-tts；在 codes\ 底下 import：from combkit import pulsating_voice as PV）

常數：`EDGE_TTS`、`CACHE`、`RATE`、`VOICE`、`SPEED`、`PEAK`、`PAD`、`LOG`、`READ`、`SYMBOL`、`DEMO_LINES`、`VOICES`

- `enabled()` — 
- `read_math(tex)` — 一段 LaTeX（不含 $）→ 中文念法。
- `speakable(*parts)` — 字幕的各段（中文、"$數學$"）→ 一句要念的話。
- `synth(text, voice=None, speed=None)` — 合成（有快取就直接用）→ 處理好的 wav 路徑。
- `duration(path)` — 
- `wait_voice(scene, extra=0.0)` — 等到目前這句念完（加 PAD 留白）。
- `say(scene, *parts, speak=None, wait=True, run_time=0.6, voice=None, **kw)` — 字幕＋配音。先等上一句念完，再換字幕、同時開始念。wait=True 時念完才回來；回傳這句的長度（秒）。
- `say_len(*parts, speak=None, voice=None)` — 不放進場景，只回傳念這句要幾秒（安排動畫長度用）。
- `check()` — 
- `demo()` — 

## `combkit.quasi_forms`

quasi_forms.py —— 準晶與非週期鋪磚（quasiart）的數學：de Bruijn 的多重網格（五重網格 → Penrose 菱形鋪磚，

常數：`DATA`、`PHI`、`PENROSE_GAMMA`、`PENROSE_R`、`AMMANN_GAMMA`、`AMMANN_R`、`GALLERY`、`WORDS`、`RULES`、`WORD_N`

- `directions(n)` — 
- `multigrid(n, gamma, R)` — 
- `penrose(R=PENROSE_R)` — 
- `ammann(R=AMMANN_R)` — 
- `tile_kind(n, rs)` — 菱形的形狀編號 1, 2, …：奇數 n 時兩個方向的夾角是 2πd/n，偶數 n（n/2 個方向）時是 πd/(n/2)·…；
- `vertices(tiles)` — 頂點（以整數提升 K 為鍵）：位置、K、以及每個相鄰菱形在這個頂點的角（弧度）。
- `vertex_types(tiles, rmax, unit=math.pi / 5)` — 
- `perp(K)` — Penrose：垂直空間 Σ K_j e_j^⊥（e_j^⊥ 的角是 4πj/5）與指標 Σ K_j。
- `diffraction(P, kmax, m=301)` — 
- `robinson(gen)` — Robinson 三角形（0：細的半菱形、1：粗的半菱形），由 10 個 0 型三角形的輪子開始。
- `substitution(rules, start, n)` — 
- `rudin_shapiro(n)` — 
- `word(name, n=WORD_N)` — 
- `floor_k_alpha(k)` — ⌊kα⌋，α = 2 − φ = 1/φ²：用 ⌊kφ⌋ = (k + ⌊√(5k²)⌋)//2 精確計算（整數運算）。
- `fibonacci_cp(n)` — 切割投影：ℤ² 中沿斜率 1/φ 的直線、寬度 |e₁·v| + |e₂·v| 的帶裡的格點路徑。
- `complexity(w, n)` — 
- `waves(X, Y, n=5, k=2 * np.pi)` — 
- `fib(n)` — 
- `check()` — 

## `combkit.raney_examples`

raney_examples.py —— 用程式「製造」Raney (1960) 的例子（純 Python，不需要 manim）

常數：`OPS`、`ARGS`、`SECTIONS`

- `multiset(n: int, a)` — 組成 (n; a) 的所有符號：a_0 個 0、a_1 個 1、……
- `random_string(n: int, a, rng: random.Random)` — 
- `random_list(n: int, a, rng: random.Random, trace: bool=False)` — 均勻隨機的 n 字列：隨機字串 → 隨機挑一個好的起點轉過去。trace=True 時一併回傳 (字串, 起點)。
- `random_word(a, rng: random.Random, trace: bool=False)` — 
- `random_composition(rng: random.Random, max_size: int=7, max_arity: int=3)` — 隨機的 (a_1, …, a_K)：Σ i·a_i ≤ max_size，至少一個非零。
- `random_sum_one(M: int, rng: random.Random, lo: int=-4, hi: int=3)` — 總和為 1 的隨機整數序列（Raney 引理用）。
- `random_noncrossing(n_vec, v_vec, rng: random.Random)` — 均勻隨機的不交叉分法（Chu 的 (n⃗, v⃗)）：均勻隨機的字 → 「固定一個點」的一一對應。
- `word_to_expression(word)` — 把字寫成運算式：(前序寫法, 一般寫法)。一元用 f,g,h、二元 F,G,H,…、三元 T,U,V,…；引數 a,b,c,…
- `plain(s)` — 
- `ex_expression(rng)` — 
- `ex_cycle(rng)` — 
- `ex_count(rng)` — 
- `ex_chu(rng)` — 
- `ex_lagrange(rng)` — 
- `ex_convolution(rng)` — 
- `ex_sum_one(rng)` — 
- `ex_cards(rng)` — 
- `examples_markdown(seed: int=7, count: int=3)` — 

## `combkit.real_complex`

real_complex.py（由 apostol_ma 的 codes\utils\ma_numbers.py 同步）—— Apostol《Mathematical Analysis》2e 書前＋第 1 章（The Real and Complex Number Systems）的數學（純 Python，不 import manim）

常數：`SAGE_DIR`、`PI`、`TOL`、`STRUCTS`、`STRUCT_TEX`、`AXIOM_NAMES`、`BOARD`、`BOARD_STAGES`、`INF`、`PRIMES_6`、`EUCLID_NUMBERS`、`EX119A_SUP`、`I_PAIR`、`PSEUDO`、`EX127`、`EX128B`、`EXT_TABLE`、`CSTAR_TABLE`、`CHAPTERS`、`DEPS`、`COURSES`

- `zmod_orders(p)` — 窮舉 Z_p 上的全序（p! 種排法；公理 6、9 自動成立），數滿足公理 7、8 的個數。
- `z5_chain()` — 假設 0 < 1；公理 7（兩邊加 1）一直用：0<1、1<2、2<3、3<4、4<0（模 5），遞移得 0 < 0。
- `ext_add(a, b)` — 
- `ext_mul(a, b)` — 
- `ext_div(a, b)` — 
- `sub_gcd(a, b)` — 定理 1.6 的證明：(a, b) → (a − b, b)（大的減小的），追蹤係數；回 (steps, d, x, y)，d = a·x + b·y。
- `ext_gcd(a, b)` — 輾轉相除（第二法）：回 (d, x, y, divisions)。
- `euclid_rect(a, b)` — a×b 長方形（寬 a、高 b）一直切下最大的正方形：回 [(x, y, 邊長)]（左下角座標）。
- `factor(n)` — 
- `is_prime(n)` — 
- `fib(n)` — 
- `binet(n)` — 
- `e_trap(k)` — 
- `pell_step(r)` — 
- `pell_seq(n)` — 
- `q_hole(r, n)` — 
- `v2(n)` — 
- `approx_witness(a)` — 
- `ex119a(N)` — 
- `ex119b()` — 
- `archimedes_n(x, y)` — 
- `digits(x, n, base=10, rule='floor')` — 
- `digits_greedy(x, n, base=10)` — 照定理 1.20 的文字：a_0 是 ≤ x 的最大整數；a_k 是使 r_{k−1} + a_k/base^k ≤ x 的最大整數。
- `nested(x, n, base=10)` — 
- `repeating_to_fraction(prefix, rep)` — 
- `terminates(x)` — 
- `factorial_base(x)` — 
- `cs_parts(a, b)` — 
- `minkowski(a, b)` — 
- `chebyshev(a, b)` — 
- **class `Pair`** — 定義 1.26：複數＝實數的有序對。座標用 Fraction 時運算是精確的。
  - `.inv()` — 
  - `.conj()` — 
  - `.abs2()` — 
  - `.abs()` — 
  - `.to_complex()` — 
- `arg(z)` — 
- `arg_tan(z)` — 習題 1.35 的分段公式（第二法）。
- `n12(z1, z2)` — 
- `cexp(z)` — 
- `Log(z)` — 
- `cpow(z, w)` — 
- `roots(z, n)` — 
- `ccos(z)` — 
- `csin(z)` — 
- `ccos_xy(z)` — 
- `csin_xy(z)` — 
- `acos_two(w)` — 
- `pseudo_order(kind, r=2)` — 在 |a|,|b| ≤ r 的 Gauss 整數上測公理 6–9；回 {k: (成立?, 第一個反例)}。
- `stereo(z)` — 
- `stereo_inv(P)` — 
- `cap_height(r)` — 
- `demoivre(n)` — 
- `P_coeffs(m)` — 
- `P_roots(m)` — 
- `cot_sums(m)` — 
- `basel_bounds(m)` — 
- `sine_product(n)` — 
- `prerequisites(n)` — 
- `longest_chains()` — 
- `card_values(code)` — 
- `check()` — 

## `combkit.riemann_stieltjes`

riemann_stieltjes.py（由 apostol_ma 的 codes\utils\ma_rs.py 同步）—— Apostol《Mathematical Analysis》第 7 章 The Riemann–Stieltjes Integral 的數學（場景記作 RS：from combkit import riemann_stieltjes as RS）

常數：`SAGE_DIR`、`PI`、`GAMMA`、`R701_N`、`R701`、`R702`、`R703_N`、`R703`、`HARM_N`、`STIR_N`、`PRIME_X`、`R704`、`R705_N`、`R705`、`R706`、`R707`、`R708`、`GAUSS_X`、`R709`、`THOMAE_N`、`R710`、`RS_ROWS`、`RS_COLS`、`RS_BOARD`、`RS_STAGES`

- `uniform(a, b, n)` — 
- `tags(P, mode='mid')` — 
- `rs_sum(f, alpha, P, ts)` — 
- `darboux(bounds, alpha, P)` — 
- `bounds_mono(f)` — 
- `bounds_crit(f, crit=())` — 
- `floor_(x)` — 
- `saw(x)` — 
- `sq(x)` — 
- `cube(x)` — 
- `ident(x)` — 
- `step3(x)` — α：0（x < 1）、1（x = 1）、3（x > 1）在 [0, 2]（非書上）。
- `f703(x)` — 
- `alpha0(x)` — 書上 §7.8 的例子：α_0(x) = 0（x ≠ 0）、α_0(0) = −1。
- `f_book2(x)` — f(0) = 2、其餘 1。
- `floor_plus(x)` — 
- `H(n)` — 
- `euler_I(N)` — I_N = ∫_1^N ((x))/x² dx = Σ_{j=1}^{N−1} [log((j+1)/j) − 1/(j+1)]（逐段積分）。
- `primes_upto(n)` — 
- `prime_pi(x)` — 
- `theta(x)` — 
- `pi_over_t(x)` — ∫_2^x π(t)/t dt（π 是階梯函數，逐段 log）。
- `sinpi(x)` — 
- `stair26(x)` — 習題 7.26：f(0) = 0；2^{−n−1} < x ≤ 2^{−n} 時 f(x) = 2^{−n}。
- `F26(x)` — F(x) = xA(x) − A(x)²/3，A(x) = 2^{−[−log x/log 2]}（習題 7.26(b)）。
- `heav(x, c=0.5, at=0)` — 
- `F708(x)` — F(x) = ∫_0^x t d(t + [t]) 在 [0, 2]。
- `F_floor2(x)` — F(x) = ∫_0^x [2t] dt 在 [0, 1]。
- `g734(x)` — 
- `g734_d(x)` — 
- `gauss_f(x)` — 
- `gauss_g(x)` — 
- `thomae(x)` — Fraction 或 float；x = p/q（最簡）→ 1/q，f(0) = 1；無理（float 視為不是有理）→ 0。
- `thomae_sup(a, b)` — [a, b]（Fraction）裡分母最小的有理數 p/q 的 1/q。
- `thomae_upper(n)` — 
- `farey_len(q)` — 
- `card_values(code)` — 
- `check()` — 

## `combkit.ring_barcode`

ring_barcode.py —— 環形道路塞車的時空「條碼」（jamcode 專案的數學層；純 numpy，不用 manim）

常數：`KMH`、`MAIN`、`BIG`、`COARSE`、`SWEEP_N`、`MORNING_SEEDS`、`PLATES`

- `sim(cfg: RO.Config=MAIN, t_end: float=540.0, output_dt: float=0.15)` — 
- `speed_field(s, W, H, t0=0.0, t1=None, frame=0.0, value=None, times=None)` — (H, W) 陣列；value(i) 回傳第 i 個輸出時刻每輛車的值（預設 = 車速）。車與車之間沿環線性內插。
- `deviation_field(s, W, H, t0=0.0, t1=None, frame=0.0)` — 
- `world_lines(s, t0=0.0, t1=None, frame=0.0, every=1)` — 
- `phase_path(s, car=0, t0=0.0, t1=None)` — 
- `jam_count(s, times)` — 
- `density_sweep(ns=SWEEP_N, t_end=300.0)` — 
- `morning(seed)` — 
- `numbers()` — 畫面上用到的數字。c 都是實驗室座標的塞車波速（負 = 往後退），km/h。
- `check()` — 

## `combkit.ring_numerals`

ring_numerals.py —— 同心環數字（ringnum 專案；純 Python，不 import manim）。

常數：`R0`、`THICK`、`THIN`

- `digits(n: int)` — 
- `rings(n: int)` — 
- `unrings(R)` — 
- `ring_radii(k: int, u: float)` — 
- `glyph_radius(n: int, u: float)` — 
- `circle_width(d: int, u: float)` — 
- `circle_digit(t: float, u: float)` — 
- `pi_digits(m: int)` — 
- `pi_digits_spigot(m: int)` — 
- `pi_prefixes(t: int)` — 
- `fibonacci(t: int)` — 
- `catalans(t: int)` — 
- `fill_rows(terms, u: float, W: float, H: float, gap: float)` — 每列左右撐滿、高度的留白平均分到列與列之間和上下兩端；最後一列也要排滿 W，放不下的項就捨去。框的中心是原點。
- `check()` — 

## `combkit.ring_ovm`

ring_ovm.py —— sugiyama_ring 的數學模組（純 Python，不用 manim；檔尾 check() 是自我測試）

常數：`KMH`、`BASELINE`

- **class `Config`** — 
- `optimal_velocity(headway, cfg: Config)` — OV law of the front-to-front headway; V=0 for net gap <= standstill_gap.
- `optimal_velocity_derivative(headway, cfg: Config)` — 
- `get_headway(x, length)` — 
- **class `Simulation`** — 
  - `.headway()` — 
  - `.net_gap()` — Bumper-to-bumper distance [m]; negative means a collision.
  - `.density()` — 
- `simulate(cfg: Config, initial_x: Optional[np.ndarray]=None, initial_v: Optional[np.ndarray]=None)` — Fourth-order Runge-Kutta integration with periodic boundary conditions.
- `local_density(sim: Simulation, grid: np.ndarray, sigma=5.0, time_stride=3)` — Gaussian smoothed number density [vehicles/km] on a periodic ring.
- `jam_wave_position(sim: Simulation, cutoff=5.0)` — Circular weighted centroid of low-speed cars, unwrapped in space.
- `estimate_wave_speed(sim: Simulation, start=260.0, end=500.0)` — 
- `wave_diagnostics(sim: Simulation, tail=300.0)` — Speed and shape of the saturated stop-and-go pattern over the last `tail` s.
- `linear_growth_rates(cfg: Config, k=None)` — Exact linear eigenvalues about the uniformly moving OV state.
- `stability_margin(cfg: Config)` — Long-wavelength instability if 2*(tau + tau_r)*V'(s0) > 1.
- `validate(sim: Simulation)` — 
- `s0(cfg: Config=Config())` — 均勻車頭距 L/N [m]。
- `v0(cfg: Config=Config())` — 均勻流車速 V(L/N) [m/s]。
- `slope(cfg: Config=Config())` — A = V'(s0) [1/s]。
- `finite_n_threshold(n=22)` — 無延遲時第 m = 1 模態的中性穩定門檻：tau*A > 1/(1 + cos(2 pi / N))（筆記式 (9)）。
- `c_lin(cfg: Config=Config())` — 長波線性相速度 v0 - s0 V'(s0) [m/s]（筆記式 (10)；與 tau、tau_r 無關）。
- `growth_longwave(cfg: Config, q)` — 長波展開 sigma_+(q) ≈ i A q + A[(tau + tau_r) A - 1/2] q^2（筆記式 (6)、(22)）。
- `d_eff(cfg: Config=Config())` — 長波有效擴散係數 s0^2 A (1/2 - (tau + tau_r) A) [m^2/s]（筆記式 (16)；負值 = 負擴散）。
- `flow_uniform(rho_per_km, cfg: Config=Config())` — 均勻流分支的流量 Q(rho) = rho V(1/rho) [輛/h]；rho 單位 輛/km。
- `kinematic_speed(rho_per_km, cfg: Config=Config())` — dQ/drho = V(s) - s V'(s)，s = 1/rho [m/s]（筆記式 (14)）。
- `rankine_hugoniot(rho1, q1, rho2, q2)` — c = (Q2 - Q1)/(rho2 - rho1)；rho 輛/km、Q 輛/h → km/h（筆記式 (18)）。
- `fastest_mode(cfg: Config=Config())` — 最快成長的線性模態 (m*, Re sigma, 實驗室相速度 m/s)，m 取 1..N/2。
- `mode_table(cfg: Config=Config())` — 各模態 m = 1..N/2：(m, Re sigma, Im sigma, 相速度 km/h)。
- `run(cfg: Config=Config(), output_dt: float=0.15, t_end: float=540.0)` — 有快取的模擬（場景重複呼叫不重算）。output_dt 預設 = dt，畫動畫才順。
- `jam_speed_threshold(sim: Simulation)` — 
- `jam_centers(sim: Simulation, i, vth=None)` — 第 i 個輸出時刻每個塞車團（連續的慢車）的中心位置 [m, mod L]。單一圓周重心在兩團時會落在中間，所以逐團算。
- `onset_time(sim: Simulation, threshold=1.0)` — 車速標準差第一次超過 threshold [m/s] 的時刻。
- `screen_numbers()` — 場景字幕與導讀要用的數字（全部由本模組算出；check() 逐一核對）。
- `check()` — 

## `combkit.rmt_moments`

rmt_moments.py —— 隨機矩陣的動差與卡塔蘭數（純 Python，不需要 manim）

- `double_factorial_odd(k: int)` — (2k-1)!! = 1·3·5···(2k-1) = 2k 個點的配對數 = 標準高斯的 E X^{2k}。
- `pairing_counts(k: int)` — (全部配對數, 不交叉配對數) = ((2k-1)!!, C_k)，用暴力列舉。
- `goe_moment_poly(k: int)` — GOE 的 E Tr J^{2k}，表示成 {N 的冪次: 係數}。k=2：2N + 5 + 5/N；k=3：5N + 22 + 52/N + 41/N^2。
- `gue_moment_poly(k: int)` — GUE 的 E Tr H^{2k}（Harer–Zagier 展開）：N^{1-2g} 的係數是黏成虧格 g 曲面的方法數。k=2：2N + 1/N。
- `normalized_moment(poly: dict[int, int], N)` — (1/N) E Tr M^{2k} 在給定 N 的精確值（Fraction）。
- `tree_walks(k: int)` — 長度 2k 的「樹形閉路徑」（深度優先走一棵 k 條邊的平面樹再回到根），頂點按第一次到訪編號。共 C_k 條。
- `walk_to_dyck(walk: list[int])` — 樹形閉路徑 → Dyck 字：走到新頂點記 U，回到已到訪的頂點記 D。
- `walk_pairing(walk: list[int])` — 樹形閉路徑裡同一條邊的兩次經過配成一對（第 t 步是邊 walk[t]–walk[t+1]）。

## `combkit.rnt`

rnt.py —— 延伸篇：Garcia-Millan & Pruessner《Run-and-tumble motion: field theory and entropy production》（arXiv:2012.02900v1）的數學

常數：`PI`、`BASE`、`FIG3`、`FIG3_AD`、`MC_SPECS`、`TELE_T`、`G1_WK`、`PARTIAL_N`、`NMAX_TEST`、`TT`、`LR_XY`、`MEHLER_XYS`

- `ou_kernel(y, x, tau, k, D)` — 
- `heat_kernel(y, x, tau, D)` — 
- `prop_24b(y, x, tau, **p)` — 
- `prop_24e(y, x, tau, **p)` — 
- `prop_24c(y, x, tau, fixed=False, **p)` — (24c)：照印的＝熱核 ×(1 + w(y−x)/2D + (−α/2 + w(k(x+y) − α(y−x))/4D)τ)；
- `prop_24f(y, x, tau, **p)` — 
- `u_fun(n, x, L)` — (8) Hermite 函數 u_n(x) = e^{−x²/2L²} He_n(x/L)。
- `ut_fun(n, x, L)` — (9) ũ_n(x) = He_n(x/L)/(√(2π) n!)。
- `bprop(kind, dt, m, printed=False, **p)` — 附錄 B 的 (B.1)–(B.6)（係數，不含 δ）；dt = t − t'。printed=True：(B.3)(B.4) 照印的 (t'−t')（＝ 0）。
- `bprop_numeric(kind, dt, m, **p)` — 時間序積分（獨立算法）：裸線 e^{−rate·(時間長)}（(15) 的極點 → 衰減率 nk 或 nk + α），每個頂點在 (t', t) 內任一時刻，
- `prop1_hermite(y, x, tau, printed=False, nmax=80, **p)` — (B.7)：(1/L²)Σ_m u_{m+1}(y) ũ_m(x)[B3 + B4]_m(τ) × ½ ＝ (24b) 的 w 項。
- `prop1_closed(y, x, tau, **p)` — (24b) 裡正比於 w 的那一項。
- `m0_phi(t, alpha)` — 
- `mean_sx(t, x0, sigma0=1, **p)` — ⟨σx⟩(t) = σ0 x0 e^{−(k+α)t} + w(1 − e^{−(k+α)t})/(k+α)。
- `mean_x(t, x0, sigma0=1, **p)` — (C.2)：x0e^{−kt} + σ0 w(e^{−αt} − e^{−kt})/(k − α)。
- `mean_x2(t, x0, sigma0=1, **p)` — (C.3) 的穩定寫法：x0²e^{−2kt} + 2Dφ(2k) + 2σ0x0w·[e^{−(k+α)t} − e^{−2kt}]/(k−α) + (2w²/(k+α))[φ(2k) − [e^{−(k+α)t} − e^{−2kt}]/(k−α)]。
- `mean_x2_printed(t, x0, **p)` — 照印的 (C.3)（k ≠ α、k > 0）。
- `m1_phi(t, x0, **p)` — (26b) = (⟨x⟩ + ⟨σx⟩)/2。
- `m0_phi_stat()` — 
- `m1_phi_stat(**p)` — 
- `m2_phi_stat(**p)` — 
- `x2_stat(**p)` — 
- `msd(t, x0, **p)` — R²(t) = ⟨x²⟩ − 2x0⟨x⟩ + x0²（右行出發）。
- `msd_stat(x0, **p)` — (C.4)。
- `msd_tele(t, w=1.0, alpha=2.0)` — 第 5 章電報方程（walk_var.tele_var，換向率 γ = α/2）＝ 本篇 k = D = 0、x0 = 0。
- `vel_phi(t, x0, **p)` — (D.2)：[w⟨x⁰_φ⟩ − k⟨x_φ⟩]/⟨x⁰_φ⟩。
- `vel_phi_stat(**p)` — 
- `two_time_factor(delta, k, alpha, printed=False)` — 
- `xx_two_time(t, tp, x0, printed=False, **p)` — (F.3)：e^{−k(t−t')}⟨x²(t')⟩ + w·factor(t−t')·⟨σx⟩(t')；printed=True 用照印的時間因子。
- `moments_ode(t, x0, sigma0=1, **p)` — 第二法：y = (⟨σ⟩, ⟨x⟩, ⟨σx⟩, ⟨x²⟩) 的線性 ODE（σ² = 1）。
- `xx_ode(t, tp, x0, **p)` — 第二法：z(s) = ⟨x(s)x(t')⟩，dz/ds = −kz + w v，v = ⟨σ(s)x(t')⟩，dv/ds = −αv；初值 z = ⟨x²⟩(t')、v = ⟨σx⟩(t')（都由 ODE 算）。
- `stat_coeff(n, **p)` — (w/√(kD))ⁿ Π_{j=1}^{n} 1/(j + p_j/k)，p_j = α（j 奇）、0（j 偶）。
- `p_stat(x, species='all', printed=False, nmax=None, **p)` — (G.3)（'all'）、(G.7)（'phi'；printed=True 不乘 ½）、'psi' = P_φ(−x)。mpmath 求和。
- `p_stat_partial(x, N, species='all', **p)` — 部分和：只加 n ≤ N（numpy He_n）。
- `p_stat_d0(x, w, k, alpha)` — (G.4)：D = 0 的穩態 P(x) = kΓ(½ + α/2k)/(√π wΓ(α/2k)) [1 − (kx/w)²]^{α/2k − 1}，|x| < ξ。
- `p_phi_d0(x, w, k, alpha)` — 
- `fp_stationary(n=2000, X=None, **p)` — 兩種粒子的穩態 FP：有限體積、Scharfetter–Gummel 通量（零通量邊界、守恆）；歸一化取代一列。→ (x, P_φ, P_ψ)。
- `fp_cached(n=2000, **p)` — 
- `sigma_phi(x, w, k, D)` — (37)：σ_φ(x) = (w − kx)²/D − k。
- `sigma_psi(x, w, k, D)` — 
- `sigma_neg_interval(**p)` — 
- `epr_total(**p)` — (38)：αw²/(D(k+α))。
- `epr_from_moments(**p)` — (36) 用 (27)：2[(w²m0 − 2wk m1 + k²m2)/D − k m0]。
- `epr_free(w, D)` — 
- `epr_fp(n=2000, **p)` — 穩態 FP 數值解的兩種積分：(Σ_s ∫P_s σ_s dx（局部 (37) 形）, 擴散部分＋轉向部分（Schnakenberg 形）)。
- `epr_parts(n=2000, **p)` — Schnakenberg 的分解：(擴散 Σ_s ∫J_s²/(D P_s) dx, 轉向 (α/2)∫(P_φ − P_ψ) ln(P_φ/P_ψ) dx)；和 = (38)。
- `logratio_34(x, y, w, k, D)` — (34)：(y − x)(w − k(x+y)/2)/D。
- `logratio_24b(x, y, tau, **p)` — 
- `logratio_33(x, y, tau, **p)` — (24e) 的正反比 W(x→y, φ→ψ)/W(y→x, ψ→φ)，W(y→x, ψ→φ) = W(−y→−x, φ→ψ)（鏡射）。
- `gen_test(f, x, version='exact', tau=1e-05, **p)` — (35) 的核 Ẇ 作用在測試函數 f（要能吃 numpy 陣列）：∫dy Ẇ(x→y) f(y)。
- `epr_from_24c(**p)` — 假如照印的 (24c) 求 Ẇ：σ 變成 w(w − kx)/D − k，總和 2[(w²m0 − wk m1)/D − k m0] = αw²/(D(k+α)) − k（多減一個 k）。
- `simulate(N, T, dt, seed, rec_dt=0.1, x0=0.0, sigma0=1, epr=False, burn=0.0, **p)` — N 個粒子，固定種子。每步：以機率 1 − e^{−α dt/2} 在步內均勻時刻轉向一次（拆兩段精確 OU 步進）。
- `trajectory(T=8.0, dt=0.01, seed=3, x0=0.0, sigma0=1, **p)` — 一條軌跡（畫圖用）：t、x、σ、累加的 log 似然比 S(t)（每 dt 一點；畫圖時自己抽 ≤ 60 點）。
- `mc(name)` — 
- `mc_epr_rates(name='epr')` — (中點 log 似然比 S/T 的平均, 標準誤, 轉向估計 (2w/D)·flips/T 的平均)。
- `mc_at(name, t)` — 
- `mc_hist(name, t, edges)` — 
- `he(n, x)` — 
- `hermite_orth(nmax=6, nodes=40)` — (A.2)：∫e^{−x²/2}He_n He_m dx /(√(2π) n!) → 單位矩陣。
- `hermite_eigen_resid(n)` — (A.3)：H'' − xH' + nH 的係數（應全為 0）。
- `hermite_recur_resid(n)` — (A.4)：He_{n+1} − (xHe_n − He_n') 的係數。
- `u_eigen_resid(n, L, xs=(-0.7, 0.2, 1.1))` — (7)(8)：u'' + (xu)'/L² + (n/L²)u（差分），相對大小。
- `mehler_sum(x, y, s, nmax=60)` — (A.5) 左邊：e^{−x²/2}Σ sⁿ/n! He_n(x)He_n(y)。
- `mehler_closed(x, y, s)` — 
- `summary()` — 場景卡與講義用的全部數字（字串；check() 逐一用第二法核對）。
- `check()` — 

## `combkit.root_forms`

root_forms.py —— 根系與 Weyl 群（rootart）的數學：A–G 型與 H₃、H₄ 的根系（由單根做反射閉包）、Cartan 矩陣與逆矩陣、

常數：`DATA`、`PHI`、`HERO`、`GALLERY`、`RANK2`、`SPHERE`、`BRUHAT`、`A2_WEIGHTS`、`G2_WEIGHTS`、`CRYSTALS`、`YOUNG`、`INVERSE`、`ALCOVE_K`、`ALL_TYPES`

- `simple_roots(t)` — 
- `reflect(x, a)` — 
- `roots(t)` — 
- `coefficients(t, R=None)` — 
- `positive(t)` — 
- `heights(t)` — 
- `cartan(t)` — 
- `cartan_inverse(t)` — 
- `reflection_matrix(a)` — 
- `coxeter_plane(t)` — 
- `exponents(t)` — 
- `height_exponents(t)` — 
- `weyl_order(t)` — 
- `weyl_group(t)` — 全部元素（矩陣）與長度（BFS 距離）。
- `bruhat_covers(t)` — 
- `sphere_length(t, X)` — 
- `alcove_length(t, X)` — 
- `chamber_index(t, X)` — 點 x 所在的有限 Weyl 腔室：以正根的符號向量編號（0…|W|−1，依長度排序）。
- `alcove_counts(t, K=ALCOVE_K)` — 
- `bott_counts(t, K=ALCOVE_K)` — 
- `fundamental_weights(t)` — 
- `freudenthal(t, lam)` — V(λ) 的權與重數；λ 是基本權座標。回傳 dict：_wkey(權) → (權向量, 重數)。
- `weyl_dimension(t, lam)` — 
- `plane2(t)` — A₂、G₂ 的 ℝ³（和為 0）平面的正交基。
- `tableaux(shape, n)` — 形狀 shape、元素 1…n 的半標準 Young 表（列遞增、行嚴格遞增），每個是 tuple of rows。
- `f_op(T, i)` — Kashiwara 的 f_i：讀字（由下到上逐列、左到右），括號規則（i+1 是「(」、i 是「)」），把最右邊沒配對的 i 改成 i+1。
- `crystal_edges(shape, n)` — 
- `tableau_weight(T, n)` — 
- `tname(t)` — 
- `check()` — 

## `combkit.rps`

rps.py —— n 種猜拳＋環境回饋（arXiv:1710.11249）與研究生的延遲延伸（純 Python，不 import manim）

常數：`X_MID`、`X_NEAR`、`X_EDGE`、`W_UNI`、`TAU_GRID`、`DATA`、`VARIANTS`、`X4`、`W_EX`、`X_MUI`、`BUILDERS`

- `payoff(n=N3, a=1.0)` — n 元猜拳：每個物種克制前一個（P_{i,i−1} = +a）、被下一個克制（P_{i,i+1} = −a）。0 起算、指標循環。
- `payoff_w(P, w, mu)` — P^w_ij = P_ij + μ_i w_i − μ_j w_j（μ 純量時就是論文的 P_ij + μ(w_i − w_j)）。
- `rhs_xw(x, w, mu=MU0, a=1.0)` — 式 (1)：回傳 (x', w')（原座標，單一狀態）。
- `D(x)` — 
- `H(x, w, mu=MU0)` — 
- `H_log(lx, lw, mu=MU0)` — 用 log x、log w 算 H（陣列，最後一軸是物種）。
- `Pi(x)` — 
- `log_simplex(y)` — Π⁻¹ 的對數：log x，x = (e^{y_1}, …, e^{y_{n−1}}, 1)/(1 + S)。
- `Pi_inv(y)` — 
- `g_field(Y, n=N3, mu=MU0, a=1.0)` — 式 (3)：y_i' = (Px)_i − (Px)_n + μ_i w_i − μ_n w_n、z_i' = x_n − x_i。Y = (y, z)，形狀 (..., 2(n−1))。
- `g_jacobian(Y, n=N3, mu=MU0, a=1.0)` — g 的解析 Jacobian（單一狀態）。∂x_j/∂y_l = x_j(δ_jl − x_l)。
- `divergence_numeric(Y, n=N3, mu=MU0, h=1e-06)` — 中心差分的 ∇·g（和解析 Jacobian 的跡獨立）。
- `divergence_sympy(n)` — ∇·g 的精確化簡（sympy；X_j = e^{y_j}，∂/∂y_j = X_j ∂/∂X_j）。回傳化簡後的式子（應為 0）。
- `yprime_sympy(n)` — 核對式 (3)：s_i − s_n（由 P^w 直接算）＝ x_1 + x_{i−1} − x_{n−1} − x_{i+1} + μ(w_i − w_n)，z_i' = x_n − x_i。回傳是否全部成立。
- `make_field(variant, n, muv, tau, beta=BETA0, a=1.0)` — 對數座標的向量場 f(Y, Yd)（批次，Y 形狀 (B, d)；Yd 是延遲狀態）。共同項在 y_i' = (…)_i − (…)_n 裡抵消，所以省略。
- `simulate(variant='V0', n=N3, mu=MU0, tau=0.0, x0=None, w0=None, T=100.0, dt=0.05, beta=BETA0, a=1.0, every=None, tail_from=None, hook=None, m0=None)` — 批次固定步長 RK4。tau、x0、w0、mu 可以是批次陣列（B 由它們的形狀決定）。延遲項 Y(t−τ) 用三次 Hermite
- `solve(x0=X_MID, w0=None, mu=MU0, T=100.0, t_eval=None, rtol=1e-12, atol=1e-12, n=None)` — 原模型 (y, z) 座標的高精度解（scipy DOP853，和 simulate 的 RK4 獨立）。回傳 (t, lx, lw)。
- `solve_dde_steps(variant, x0=X_MID, w0=None, mu=MU0, tau=1.0, T=10.0, beta=BETA0, rtol=1e-11)` — 逐段法（method of steps）：每段長 τ，延遲項取上一段的 DOP853 稠密輸出。和 simulate 的 Hermite-RK4 獨立。回傳 (lx, lw) 在 T。
- `x_traj(x0=X_MID, w0=None, mu=MU0, T=60.0, num=600, variant='V0', tau=0.0, dt=0.02)` — 給場景：原座標的軌道 (t, x, w)，形狀 (num, n)。
- `static_rps(x0, T=40.0, num=400, n=None)` — μ = 0、只有 x 的猜拳（圖 01）：x_i' = x_i (Px)_i。回傳 (t, x)。
- `var_w(x, w)` — Var_w(x) = Σ w_i x_i² − (Σ w_i x_i)²（w 加權的變異數，≥ 0）。
- `Hdot_formula(variant, x, w, xd=None, wd=None, m=None, mu=MU0)` — 命題一：H' 的精確式（V1、V2、V3、V5；V0 是 0）。
- `volume_ratio(x0=X_MID, w0=None, mu=MU0, ts=(0, 5, 10, 20, 40), rtol=1e-12)` — Liouville（圖 06）：變分方程 M' = Dg·M 的 det M（(y,z) 座標，應恆為 1），以及 (x,w) 座標的體積比
- `ensemble_volume(x0=X_MID, w0=None, mu=MU0, T=10.0, eps=0.0001, coords='yz')` — 獨立方法：起點周圍 2(n−1) 維小單體（d+1 個頂點）跟著流走，體積比 = |det(邊向量)|_T / |det|_0。
- `recurrence_records(x0=X_MID, w0=None, mu=MU0, T=2000.0, dt=0.05, t_min=5.0, variant='V0', tau=0.0)` — 圖 07／16：在 (x, w) ∈ R^{2n} 裡和起點的距離，每次刷新最小值就記一筆（取相鄰兩步線段上的最近點，避免取樣漏掉）。
- `diversity_bound(Hval, n=N3, mu=MU0)` — 由 H 推出的保證下限：log(1/x_i) ≤ H − (n−1)log(n−1) − μ n log n。回傳 x_i 的下限。
- `mode_s(n, k)` — 
- `mode_freqs(n=N3, mu=MU0)` — 原模型在中心的特徵值 λ（每個模態 k = 1..n−1 兩個）：nλ = i(−s ± √(s² + μ))。
- `periods(n=N3, mu=MU0)` — 兩個週期（快、慢）：2π/|λ|，k = 1 模態。n = 3、μ = 0.1：10.54、337.0。
- `center_jacobian(n=N3, mu=MU0, h=1e-07)` — 式 (1) 在中心的 Jacobian（座標 x_1..x_{n−1}, w_1..w_{n−1}；中心差分，和閉式獨立）。
- `char_F(L, n=N3, k=1, mu=MU0, tau=1.0, variant='V1', beta=BETA0)` — 第 k 模態的特徵函數 F(Λ) 與 F'(Λ)（Λ = nλ，e = e^{−Λτ/n}，p = −2i sin(2πk/n)）：
- `char_roots(n=N3, k=1, mu=MU0, tau=1.0, variant='V1', beta=BETA0, re=(-1.0, 2.0), im=(-4.0, 4.0), grid=(31, 61))` — 盒子裡的特徵根 Λ（依實部由大到小）。V1–V4：格點起點的向量化 Newton；V0、V5 是多項式（np.roots）。
- `rightmost(n=N3, mu=MU0, tau=1.0, variant='V1', beta=BETA0)` — 所有模態 k = 1..n−1 的最右根：回傳 (Re λ = Re Λ/n（成長率）, Λ, k)。
- `track_root(n=N3, k=1, mu=MU0, taus=(1.0,), branch=-1, variant='V1', beta=BETA0)` — τ → 0 延拓：從 Λ(0) = i(−s + branch·R) 出發，沿 taus（遞增）用 Newton 追蹤同一個根。回傳 Λ 陣列。
- `rhp_bound(n, k, mu, variant='V1', beta=BETA0, tau=1.0)` — 右半平面根的模上界（|e^{−Λτ/n}| ≤ 1）再加一點餘裕。
- `rhp_count_winding(n=N3, k=1, mu=MU0, tau=1.0, variant='V1', beta=BETA0)` — 輻角原理：右半圓盤 {Re Λ ≥ 0, |Λ| ≤ ρ} 邊界上 F 的繞數 = 右半平面的根數（和穿越公式、Newton 獨立）。
- `rhp_count_formula(n=N3, mu=MU0, tau=1.0)` — 穿越計數公式（V1/V2，模態 k = 1..n−1 加總）。每個 s ≠ 0 的模態（R = √(s²+μ)，r = √(s²−μ)）：
- `tau_c(n=N3, mu=MU0, k=1)` — 第一次向左穿越 τc = πn/(s + r)，r = √(s² − μ)（μ ≥ s² 時沒有向左穿越，回傳 None）。
- `crossings(n=N3, k=1, mu=MU0, tau_max=40.0)` — k 模態（V1/V2）的根穿過虛軸的所有 τ ≤ tau_max：Λ = iν、sin(ντ/n) = 0。
- `dLdtau_small(n=N3, k=1, mu=MU0)` — τ → 0⁺ 時 Λ± = i(−s ± R) 的 Re dΛ±/dτ = μ(R ∓ s)/(2nR)（兩個都 > 0）。回傳 (Λ₊ 的, Λ₋ 的)。
- `fate_B_equilibrium(n=N3, mu=MU0, k=0)` — 環境停在頂點 k（w = e_k）時，P^{e_k} x = 0、Σx = 1 的內部平衡（n = 3、k = 0：(1, 1+μ, 1−μ)/3）。
- `fate(minlx_tail, thresh=-5.0)` — 命運分類：後段 min log x > thresh 為 B（物種留在中間），否則 A（衝向邊界）。
- `prop1_check(variant, tau=1.0, T=30.0, dt=0.01, x0=X_MID, mu=MU0)` — 命題一：沿數值解用 Simpson 積分 H' 公式，和 H(T) − H(0) 比。回傳 (ΔH, ∫公式 dt)。
- `small_delay(taus=(0.05, 0.1, 0.2, 0.4), T=1000.0, dt=0.01, variant='V2', x0=X_MID, mu=MU0, every=1.0)` — 命題二：沿延遲解比較實際 ΔH 與定律 ∫ μnτ Var_w(x) dt（V1 用 G = H − μnτ w·x）。
- `growth_fit(tau=3.0, variant='V1', eps=1e-09, T=700.0, window=(200.0, 700.0), mu=MU0, n=N3, dt=0.05)` — 中心附近的非線性延遲解：log‖(x,w) − 中心‖ 在 window 內的最小平方斜率（和最右根 Re λ 比）。
- `n4_counterexample(T=4000.0, dt=0.05)` — n = 4、μ = 0、x₀ = (.4,.15,.3,.15)、w₀ 均勻：D(x) 守恆，但 w 衝向邊界。回傳 (t, 累積 min log w, D(x) 的變動幅度)。
- `n4_drift_rate()` — 獨立方法：x 的軌道是週期的（x₁x₃、x₂x₄ 守恆），log(w₁/w₂) 每週期漂移 ⟨x₂⟩ − ⟨x₁⟩。回傳 (週期, ⟨x₁⟩ − ⟨x₂⟩)。
- `v3_raw_drift(tau=1.0, T=6.0, x0=X_MID, mu=MU0, method='steps')` — V3 若不扣平均（x_i' = x_i s_i，s = P^w x^τ）：Σx 會離開 1。原座標積分，回傳 max_{t≤T} |Σx − 1|。
- `count_param_sets()` — 穿越計數公式的 270 組參數：n ∈ {3,4,5} × μ ∈ 9 個 × τ ∈ 10 個（避開剛好在穿越點的 τ）。
- `count_check(sets=None)` — 穿越計數公式 vs 輻角原理（全部模態加總）。回傳 (組數, 不相等的組數, 與穿越點的最小距離)。
- `build(names=None)` — 
- `load(name)` — 讀 data\rps_<name>.npz（phase、ode、mui、delay、horizon、spectrum）；不存在時請先 python utils/rps.py --build。
- `screen_numbers()` — 每一個上畫面或進導讀的數字（n = 3、μ = 0.1、起點 X_MID、w₀ 均勻，除非 key 另註）。需要 data\rps_*.npz。
- `check()` — 

## `combkit.rps_forms`

rps_forms.py —— 猜拳的裁判（rpsart）的數學：16 張桌布用到的計算。

常數：`HERE`、`DATA`、`SAGE_JSON`、`SAGE_IN`、`MU`、`C3`、`V_UNIT`、`_BINV`、`_TET`、`STATIC_A`、`T_LIN0`、`FIG_STARTS`、`T_FIG`、`T_FENCE`、`T_N4`、`N4_STARTS`、`EPS`、`FIL`、`T_DIV5`、`MUS9`、`X_C`、`T_MUI`、`T_V11`、`CLOUD_TAUS`、`CLOUD_BOX`、`SAGE_TAUS`、`SAGE_BOX`

- `bary(X)` — 
- `inv_bary(px, py)` — 平面點 → 重心座標 (..., 3)（三角形外會有負的分量）。
- `polygon(n, r=1.0)` — 
- `poly_proj(X)` — 
- `tetra_proj(X, yaw=0.62, pitch=0.42)` — 正四面體的頂點（立方體的四個角）繞 z 轉 yaw、再繞 x 傾 pitch，正交投影到 (x, z)。
- `static_start(a)` — 
- `static_period(x0, T=80.0, num=80001)` — 兩種算法：(1) 單體平面上繞中心的轉角累積到 2π；(2) 第一次回到起點附近（距離的局部極小）。
- `static_orbits()` — 
- `fig_orbits()` — 
- `fence()` — 
- `D_field(px, py)` — 
- `fence_numbers()` — 
- `fence_curve()` — 圍欄 D(x) = cap：D 的等高線就是 μ = 0 的閉軌（x₁x₂x₃ 守恆），起點在中心到 X_EDGE 的線段上（brentq）。
- `n4_orbit()` — 
- `first_return(t, x, t_min=3.0, tol=0.015)` — 第一次回到起點附近（距離的局部極小且 < tol）的時間與索引。
- `n4_family()` — 10 個起點（第一個是 X4）、μ = 0、T = 600：回傳 [(t, lx, lw, 一個週期的索引)]。
- `clr_disc(lx, s=2.0)` — 單體內部 → 單位圓盤：中心化對數比 u_i = log x_i − 平均，投影到 120° 的三個方向（頂點 1 朝上），
- `eps_triangle(eps, m=400)` — {x_i ≥ ε} 的邊界（閉合，3m 點）。
- `flatten_orbit()` — 
- `filament()` — 
- `filament_guides(k=5)` — 圓盤徑向直徑上 k 個起點的軌道（各走 T = 12，約一圈），畫成底下的導引線。回傳 (y 的 list)。
- `div5_orbits()` — 
- `div5_H_at(level=1e-06, n=5, mu=MU)` — 下限 log(1/x) ≤ H − (n−1)log(n−1) − μ n log n 等於 log(1/level) 的 H（閉式）與 brentq（第二種算法）。
- `petal(mu)` — 
- `mui_orbits()` — 
- `delay_orbits()` — 
- `root_cloud()` — k = 1 模態的根 Λ（k = 2 是共軛），λ = Λ/3。回傳 (τ, λ) 兩欄的陣列（含共軛）。
- `count_grid(taus, mus, n=3)` — R.rhp_count_formula 的向量化版本（V1/V2，模態 k = 1..n−1 加總）。
- `tau_c_curve(mus)` — 
- `fate_points()` — 
- `fate_B_eqs(mu=MU)` — 
- `sqrt_fit()` — H² = a + b t 的最小平方：(1) np.polyfit；(2) 閉式（共變異／變異）。回傳 b₁、b₂、R²₁（1 − SS_res/SS_tot）、R²₂（相關係數平方）。
- `sage_input()` — 寫 sage_check\rps_in.json（只有參數，Sage 不 import 本專案）。
- `sage()` — 
- `check()` — 

## `combkit.rt_trap`

rt_trap.py —— 延伸篇三：陷阱環境中的跑-轉運動（L. Angelani, arXiv:2303.03078v2）的數學（純 Python，不 import manim）。

常數：`ERRATA`

- `lam(alpha=1.0, v=1.0, gamma=1.0)` — 
- `lam_diff(D, gamma)` — 
- `ballistic_weight(t, alpha=1.0, gamma=1.0)` — (17) 兩根 delta（從沒翻滾、也沒被捕）各自的重量。
- `p_active(x, t, alpha=1.0, v=1.0, gamma=1.0)` — (17) 的連續部分：|x| < vt 時 e^{-(γ+α/2)t}/2 · [α/(2v) I0(αΔ/2v) + αt/(2Δ) I1(αΔ/2v)]。
- `p_blocked(x, t, alpha=1.0, v=1.0, gamma=1.0)` — 原文 (19)。
- `p_blocked_quad(x, t, alpha=1.0, v=1.0, gamma=1.0)` — 第二法：(18) P_B = γ ∫_0^t P(x,t') dt'（含 delta 的貢獻 γ/(2v) e^{-(γ+α/2)|x|/v}）。
- `pb_st_inf(x, alpha=1.0, v=1.0, gamma=1.0)` — 
- `survival_inf(t, gamma=1.0)` — 
- `tau_inf(gamma=1.0)` — 
- `msd_inf_laplace(s, alpha=1.0, v=1.0, gamma=1.0)` — 
- `msd_inf(t, alpha=1.0, v=1.0, gamma=1.0)` — (32)。gamma = 0 時改用 (33)。
- `msd_free(t, alpha=1.0, v=1.0)` — 
- `msd_inf_limit(alpha=1.0, v=1.0, gamma=1.0)` — 
- `msd_diff(t, D, gamma)` — 
- `laplace_solve(s, alpha=1.0, v=1.0, gamma=1.0, a=0.0, b=None)` — x > 0 的分段解（對稱，J(0+) = 1/2）。區段：[0,a) γ=0、[a,b) γ、[b,∞) γ=0；a=0 略去第一段；b=None 陷阱到無窮。
- `profile(x, sol)` — laplace_solve 的解在 x（可為陣列，用 |x|）的 P~ 值。
- `coeff_semi_paper(s, alpha=1.0, v=1.0, gamma=1.0, a=1.0)` — 原文 (47)(48)：(A+^(I), A-^(I), A-^(II))。
- `coeff_finite_paper(s, alpha=1.0, v=1.0, gamma=1.0, a=1.0, b=4.0)` — 原文 (65)–(69)：(A+^(I), A-^(I), A+^(II), A-^(II), A-^(III))。
- `phi_semi(s, alpha=1.0, v=1.0, gamma=1.0, a=1.0)` — 原文 (52)；s 可為 mpmath 複數。
- `phi_finite(s, alpha=1.0, v=1.0, gamma=1.0, a=1.0, b=4.0)` — 原文 (72)；為避免 e^{2cL} 溢位，分子分母同除 e^{2cL}（代數相同）。
- `phi_diff_semi(s, D=1.0, gamma=1.0, a=1.0)` — (55)。
- `phi_fp(s, alpha=1.0, v=1.0, a=1.0)` — (57)：[-a, a] 兩端完全吸收的首達時間 LT。
- `phi_fp_diff(s, D=1.0, a=1.0)` — 
- `tau_semi(alpha=1.0, v=1.0, gamma=1.0, a=1.0)` — (53)。
- `tau_wave(v=1.0, gamma=1.0, a=1.0)` — 
- `tau_diff(D=1.0, gamma=1.0, a=1.0)` — 
- `tau_fp(alpha=1.0, v=1.0, a=1.0)` — 
- `tau_fp_diff(D=1.0, a=1.0)` — 
- `pb_st_semi(x, alpha=1.0, v=1.0, gamma=1.0, a=1.0)` — 
- `pb_st_finite(x, alpha=1.0, v=1.0, gamma=1.0, a=1.0, b=4.0)` — 
- `small_s_AB(alpha=1.0, v=1.0, gamma=1.0, a=1.0, b=4.0)` — 原文 (74)(75)。
- `phi_time(t, kind='semi', alpha=1.0, v=1.0, gamma=1.0, a=None, b=None, dps=30, method='dehoog')` — 捕獲時間分佈 φ(t)，數值反 Laplace（mpmath de Hoog）。t 必須避開 a/v、b/v 的跳躍點附近。
- `survival_time(t, kind='finite', alpha=1.0, v=1.0, gamma=1.0, a=None, b=None, dps=30)` — 存活機率 S(t)（還沒被捕）：反 Laplace (1 − φ~(s))/s（de Hoog）。有限區時 ≈ A/√(πt)。
- `mean_capped(tm, kind='finite', alpha=1.0, v=1.0, gamma=1.0, a=None, b=None, dps=30)` — E[min(T, tm)] = ∫_0^tm 存活 dt：反 Laplace (1 − φ~(s))/s²。有限陷阱區時隨 √tm 長大（平均發散）。
- `phi_curve(kind='finite', T=10.0, dt=0.002, alpha=1.0, v=1.0, gamma=1.0, a=None, b=None)` — 畫圖用的 φ(t)：精確輸運格點（跳躍乾淨，不像 Talbot 在跳躍後有波紋）。回傳 (t_mid, phi)。
- `trajectory_at(traj, t)` — trajectory() 的結果在時間 t 的 (x, sigma, stuck)；stuck = 已被捕（t ≥ 最後一點且 trapped）。
- `swarm(n, tmax, alpha=1.0, v=1.0, gamma=1.0, a=0.0, b=None, seed=0)` — n 條 trajectory（畫粒子群用；第 i 條用種子 seed+i，可重現）。
- `lattice_solve(alpha=1.0, v=1.0, gamma_fn=None, T=10.0, dt=0.005, X=None, snap_times=())` — dx = v dt 的格點：每步 P_R 右移一格、P_L 左移一格（精確輸運），再做 dt 內的翻滾混合與捕獲（精確指數）。
- `simulate(n, alpha=1.0, v=1.0, gamma=1.0, a=0.0, b=None, tmax=50.0, rng=None)` — n 個粒子同時跑，回傳 (捕獲時間, 捕獲位置)；到 tmax 還沒被捕的時間記 inf、位置記當時位置。
- `trajectory(alpha=1.0, v=1.0, gamma=1.0, a=0.0, b=None, tmax=20.0, rng=None)` — 單一粒子：回傳 (ts, xs, sigs, trapped) —— 段端點（每次翻滾、碰邊界都記一點）。
- `msd_frac_laplace(s, alpha=1.0, v=1.0, gamma=1.0, D=1.0, nu=0.2)` — (87)。
- `msd_frac_B(t, gamma=1.0, D=1.0, nu=0.2)` — (90) 第二式：2γD t^{1+ν}/Γ(2+ν) · 1F1(1; ν+2; −γt)。
- `msd_frac_B_first(t, gamma=1.0, D=1.0, nu=0.2)` — (90) 第一式：2γD t^{1+ν} e^{-γt}/Γ(2+ν) · 1F1(ν+1; ν+2; γt)（Kummer 轉換的另一邊）。
- `msd_frac_B_quad(t, gamma=1.0, D=1.0, nu=0.2)` — (95)：2γD t^ν/Γ(ν+1) ∫_0^t e^{-γτ}(1−τ/t)^ν dτ（第二法）。
- `msd_frac(t, alpha=1.0, v=1.0, gamma=1.0, D=1.0, nu=0.2)` — 
- `msd_frac_long(t, alpha=1.0, v=1.0, gamma=1.0, D=1.0, nu=0.2)` — (94) 的前兩項。
- `msd_frac_short(t, gamma=1.0, D=1.0, nu=0.2, v=1.0)` — (97) 的兩項。
- `stable_S(nu, size, rng=None)` — 單邊 ν-穩定變數，E[e^{-kS}] = e^{-k^ν}（Kanter 表示）。
- `simulate_frac_msd(ts, n=200000, alpha=1.0, v=1.0, gamma=1.0, D=1.0, nu=0.2, rng=None)` — 蒙地卡羅 MSD：跑-轉到被捕（無限陷阱區，捕獲時間 Exp(γ)），之後從被捕時刻起做次擴散：
- `summary()` — 場景與講義用到的數字（預設參數 α=v=γ=1，a=λ，b=4λ）。
- `check(verbose=False, mc=True)` — 

## `combkit.rt_vicsek`

跑-轉（run-and-tumble）＋ Vicsek 對齊的混合模型。

- **class `RTVicsek`** — 
  - `.displacement()` — 
  - `.adjacency(only_swimming=True)` — 
  - `.step()` — 
  - `.run(n)` — 
  - `.order()` — 
  - `.tumbling_fraction()` — 
  - `.clusters()` — 距離 < r 連起來的群集大小（大到小）。
- `msd_persistent(n, v0, p, eta)` — w = 0、瞬間翻滾的離散持續隨機行走：MSD(n) 的精確式。
- `simulate(w, n_steps=1500, n_avg=500, seed=0, **kw)` — 回傳 (φ 時間序列, 末段平均 φ, 平均翻滾比例, 最大群集比例的末段平均)。
- `check()` — 

## `combkit.sa_levy`

combkit.sa_levy —— 一維自避 Lévy flight（長程自避行走）的 Monte Carlo（1.228.0，整理自 math_proj/sa_levy）。

常數：`CAP`、`EMPTY`、`SCAN_ALPHAS`、`SCAN_NS`、`SCAN2`

- `zeta1(alpha)` — 
- `pmf(n, alpha)` — 
- `run(alpha, N, n_meas=20000, thin=None, burn=None, seed=1)` — 
- `reject_sample(alpha, N, M=2000000, seed=5)` — 
- `batch_err(x, nb=50)` — 分批平均的標準誤差（處理自相關）。
- `run2(alpha, N, n_meas=20000, thin=20, burn=None, seed=1)` — 兩條獨立鏈：D[:, k] = 內部 ⟨log|ω_{i+m}−ω_i|⟩（m = ms[k] = 1, 2, 4, …, N），J = Z_{2N}/Z_N² 的估計。
- `exact_Z23(alpha)` — Z_2 = 1 − u_2，Z_3 = 1 − 2u_2 − u_3 + Σ_n p(n)³（u_t = 自由走路 t 步回原點的機率）。
- `nu_int(R)` — run2 的輸出 → (m, ν_int(m) = [D(2m) − D(m)]/log 2)，m 取兩者的幾何平均 √2·m。
- `scan(alphas=SCAN_ALPHAS, Ns=SCAN_NS, n_meas=300000, thin=50, nb=30, processes=18, save=None, verbose=True)` — α × N 掃描（大 N 先跑）。預設值就是正式掃描：最大一格（N = 16384）單核約 9 小時。回傳 dict（同 scan2.npz）。
- `theory_nu(a)` — 平均場 1/α（α < 1/2）、短程 1（α > 1）；中間沒有精確值（nan）。
- `analyze(S, m_ref=1024, n_fit=512)` — scan 的結果（或 np.load('scan2.npz')）→ {α: dict(N, ms, nui, enui, nue, enue, ge, ege, g, eg, nu, enu, J, acc)}。
- `plot(S, out='salevy.png', m_ref=1024)` — 四格圖：(a) ν_int(m) 平台 (b) ν(α) 對理論、Flory、ε 展開 (c) γ_eff(N) (d) γ(α) 對 αν。
- `check()` — 

## `combkit.sand_forms`

sand_forms.py —— 沙堆的恆等元（sandart）用的 Abelian sandpile 計算（numpy；不 import manim）。

常數：`SAGE_JSON`、`HERO_N`、`FAMILY_N`、`RECT`、`INV_N`、`BURN_N`、`PILE_K`、`DOUBLING_K`、`LAT_N`、`GROUP_N`、`SQ`、`TRI`

- `stabilize(z, odo=False)` — 
- `add(a, b)` — 
- `c_max(m, n=None)` — 
- `identity(m, n=None, k=6)` — 
- `burning(m, n=None)` — 
- `burn(c)` — 燃燒演算法：c + β，一輪一輪地倒（每格 ≥ 4 就倒一次）。回傳 (遞迴?, 每格在第幾輪倒（1 起算；沒倒是 0）)。
- `inverse(c)` — 
- `center_pile(N, lattice='sq')` — 無限格子上中心放 N 粒。回傳 (穩定組態, odometer)（蜂巢格回傳 ((A, B), (uA, uB))）。
- `tri_stabilize(z, odo=False)` — 三角格（軸座標 (a, b)：鄰居 (±1, 0)、(0, ±1)、(1, −1)、(−1, 1)），門檻 6。
- `hex_stabilize(A, B, odo=False)` — 蜂巢格：A(a, b) 的鄰居是 B(a, b)、B(a − 1, b)、B(a, b − 1)；B(a, b) 的鄰居是 A(a, b)、A(a + 1, b)、A(a, b + 1)。門檻 3。
- `lattice_xy(kind, shape)` — 格點 [i, j] 的平面座標（最近鄰距離 1）。sq：x = j、y = −i；tri：x = a + b/2、y = b√3/2（a = i、b = j）；
- `lcg_sites(V, count, seed)` — 
- `avalanches(m, n, count, warm, seed, keep)` — 從 c_max 開始一次加一粒（位置用 lcg_sites），每次倒完再加下一粒。前 warm 粒不記。
- `log_hist(x, per_decade=4)` — 正值的 log 分箱（每十倍 per_decade 箱，邊界取整數）：回傳 (箱的邊界（比箱數多一個）, 每箱的密度 = 個數 / 箱寬 / 總數, 個數)。
- `laplacian(m, n=None)` — 
- `det_exact(M)` — Bareiss 演算法（整數，精確）。
- `order_formula(m, n=None)` — 
- `group_orders(ns=GROUP_N)` — 
- `numbers()` — 
- `check()` — 
- `invariant_factors()` — Sage 算的 n × n 方格沙堆群的不變因子（從 data/sand_forms_sage.json 讀；沒有 json 時回傳 None）。

## `combkit.schubert`

schubert.py —— Fulton《Young Tableaux》第 9–10 章（場景 F46–F55）的計算（純 Python，不依賴 manim）

- `length(w)` — 
- `inversions(w)` — 
- `descents(w)` — 
- `act_right(w, i)` — w·s_i：交換第 i、i+1 個位置的值（1 起算）。
- `w0(m)` — 
- `perms(m)` — 
- `lehmer_code(w)` — 
- `perm_str(w)` — 
- `rank_matrix(w)` — 
- `bruhat_leq(u, v)` — 
- `bruhat_leq_tableau(u, v)` — 練習 8：每個 p，把 u(1..p)、v(1..p) 各自排序後，u 的每一項 ≤ v 的對應項。
- `bruhat_chain(u, v)` — Lemma 11 的演算法：從 v 一步步往下（每步交換一對、長度減 1）；到得了 u 就回傳整條鏈，否則 None。
- `bruhat_levels(m)` — 
- `bruhat_covers(m)` — 
- `flag_cell_pattern(w)` — 第 p 列在第 w(p) 行放 1，1 的右邊是 0，每個 1 的下方是 0，其餘是 *（Fulton p.157）。
- `grass_cell_pattern(lam, r, n)` — Gr_r(C^{r+n}) 的胞腔 Ω°_λ（Fulton p.147）：第 i 列的 1 在第 n+i−λ_i 行。
- `q_factorial(m)` — 
- `gaussian_binomial(m, r)` — [m choose r]_q 的係數 = 各維數的 Schubert 胞腔個數（方框 r×(m−r) 裡 |λ| = k 的 λ 個數）。
- `count_subspaces_F2(m, r)` — F_2^m 裡 r 維子空間的個數（暴力：所有 r 個向量張成的空間去重）。
- `count_flags_F2(m)` — F_2^m 裡完全旗 0 ⊂ V_1 ⊂ … ⊂ V_{m-1} ⊂ F_2^m 的個數（暴力）。
- `plucker(A)` — 
- `plucker_from_coords(x, d, m)` — Fulton p.133 式 (2)：取 x_I ≠ 0 的 I（正規化成 1），a_{s,t} = x_{I 的第 s 個換成 t}。
- `flag_ring_dim(a, b)` — S(3;1,2) = Sym(E ⊕ ∧²E)/(關聯關係) 在雙次數 (a,b) 的維數；關係是非零因子，所以扣掉 (a−1,b−1) 的維數。
- `box_product(lam, mu, r, n)` — 
- `rectangle_count(r, m)` — 練習 17：與 r(m−r) 個一般的 (m−r) 維子空間都相交的 r 維子空間個數。
- `swap_vars(f, i)` — 
- `divided_difference(f, i)` — ∂_i：x_i^a x_{i+1}^b ↦ Σ_{k=0}^{a−b−1} x_i^{a−1−k} x_{i+1}^{b+k}（a > b），a < b 時取負號，a = b 時為 0。
- `schubert_poly(w)` — 𝔖_w，用 len(w) 個變數（Lemma 10 與命題 5：𝔖_{w·s_i} = ∂_i 𝔖_w 當 w(i) > w(i+1)）。
- `schubert_path(m, steps)` — 從 w0 出發依序做 ∂_i（i 在 steps 裡）；每步都要求目前 w(i) > w(i+1)。回傳 [(w, 𝔖_w), …]。
- `pipe_dreams(w)` — 縮減 pipe dream：階梯 {(i,j): i+j ≤ m} 中的十字集合 D，逐列由上而下、每列由右而左讀，
- `pipe_exits(D, m)` — 每條 pipe 從第 i 列的左邊進來、往右或往上走（十字直走；彎管：從左進→往上出，從下進→往右出），
- `pipe_weight(D, m)` — 
- `grassmannian_partition(w)` — w 只在 r 有下降 ⇒ λ = (w(r)−r, …, w(1)−1)（命題 8）；回傳 (λ, r)。
- `grassmannian_perm(lam, r, m)` — 
- `staircase_monomials(m)` — 
- `poly_str(f, var='x')` — {(2,1,0): 1, (1,1,1): 2} → 'x_1^{2}x_2+2x_1x_2x_3'（字典序由大到小）。
- `check()` — 

## `combkit.set_notions`

set_notions.py（由 apostol_ma 的 codes\utils\ma_sets.py 同步）—— Apostol《Mathematical Analysis》第 2 章 Some Basic Notions of Set Theory 的數學（場景記作 MS：from combkit import set_notions as MS）

常數：`SAGE_DIR`、`TOL`、`EVENS10`、`SUB4`、`E`、`PAIR_DEFS`、`PAIR_TEX`、`PAIR_TABLE`、`FIG21`、`INF`、`SMALL_F`、`REL22`、`REL22_PRED`、`REL22_TABLE`、`REL22_NOTE`、`WRAP`、`EX23`、`ASSOC`、`SMALL_A`、`SMALL_B`、`VENN_REGIONS`、`EX25`、`DEMORGAN_INF`、`MULT235`、`EX221`、`ALG_NEW`、`_ALG_TEX5`、`ALG_NEW_TEX`、`ALG_NPOLYS`、`DIAG_NAMES`、`FLIP_NAMES`、`CANTOR_F`、`DEF_LADDER`、`LADDER_STAGES`、`COUNT_BOARD`、`COUNT_STAGES`

- `hf_universe(k)` — 
- `pair_distinct(key, k)` — 
- `kur_parts(a, b)` — 
- `cart(A, B)` — 
- `vline_hits(key, x)` — 
- `dom(pairs)` — 
- `rng(pairs)` — 
- `is_function(pairs)` — 
- `converse(pairs)` — 
- `sector_image(alpha)` — 
- `cubic_converse(y=0.0)` — 
- `ex23(key, x)` — 
- `ex25_regions(key, side=0)` — 
- `ex25g_ok()` — 習題 2.5(g)：(A−B)∪B = A ⇔ B ⊆ A。在所有 {0,1,2} 的子集合上窮舉。
- `img_sq(a, b)` — 
- `pre_sq(c, d)` — 
- `ex223()` — 
- `subseq(n)` — 
- `injections(n, m)` — 
- `Z_list(n)` — 
- `Z_index(z)` — 
- `powers2(n)` — 
- `squares(n)` — 
- `hilbert(n)` — 
- `is_prime(n)` — 
- `thm216_k(n, in_A=is_prime)` — 
- `f23(m, n)` — 
- `f23_inv(v)` — 
- `f23_range(N)` — 
- `snake(m, n)` — 
- `snake_inv(k)` — 
- `disjointify(sets)` — 
- `phi(n)` — 
- `qplus_list(n)` — 
- `qplus_index(p, q)` — 
- `alg_heights(hmax=5)` — 
- `diag_rows(n=8)` — 
- `diag_y(rows)` — 
- `flip01_rows(n=8)` — 
- `flip01_diag()` — 
- `cantor_D()` — 
- `ex217(a)` — 
- `card_values(code)` — 
- `check()` — 

## `combkit.shuffle_forms`

shuffle_forms.py —— 洗牌的偏差（shuffleart）用的機率表與排列（numpy；不 import manim）。

常數：`SAGE_JSON`、`DECK`、`SORT_N`、`RIFFLE_K`、`RIDGE_K`、`TV_NS`、`TV_KS`、`OVER_K`、`MOD_S`

- `mpow(M, k)` — 
- `naive_step(n, i, num=float)` — 
- `naive_matrix(n, num=float)` — 
- `fy_matrix(n, num=float)` — 
- `naive_counts(n)` — 字典序的 n! 個排列（值 1..n 的序列），各自出現的次數。
- `mod_rows(S=MOD_S, ms=None)` — 
- `bubble_matrix(n, num=float)` — 
- `insertion_matrix(n, num=float)` — 
- `merge_matrix(n, num=float)` — 
- `quick_matrix(n, num=float)` — 第一張當基準點；其餘每張以 1/2 進左疊（保持原順序），左右兩疊遞迴。
- `coin_sort(kind, a, coin)` — 
- **class `_More`** — 
- `coin_sort_enum(kind, n)` — 走遍所有硬幣序列（深度優先、重播前綴），精確的位置表（Fraction）與排列分布。
- `riffle_matrix(n, num=float)` — GSR：切在 c 的機率 C(n, c)/2^n；上疊第 a 張落在 b 的機率 C(b, a)·C(n−1−b, c−1−a)/C(n, c)。
- `riffle_enum(n)` — 走遍 2^n 個「上疊佔的位置」集合 S（每個機率 1/2^n）：精確的位置表與一次 riffle 的排列分布。
- `eulerian(n)` — A(n, r)，r = 1..n（r 個上升序列 = 逆排列有 r − 1 個下降）。
- `rising(p)` — 上升序列個數：值 v + 1 出現在 v 的左邊就要多開一條（p 是 0..n−1 的排列，p[位置] = 牌）。
- `rising_exact(n, k)` — 
- `rising_dist(n, k)` — 
- `riffle_tv(n, k)` — 
- `tv_map(ns=TV_NS, ks=TV_KS)` — 
- `riffle_perm_dist(n, k)` — k 次 riffle 的排列分布（一次的分布自己卷積 k 次；p[位置] = 牌）。
- `overhand_matrix(n, p=0.5, num=float)` — 位置 a 的牌所在的那一疊是 [s, e]：洗完位置 = (n − 1 − e) + (a − s)。
- `overhand_enum(n, p=Fraction(1, 2))` — 
- `faro_out(n=DECK)` — out-shuffle：上半 0..n/2−1 到偶數位、下半到奇數位；位置 i → 2i mod (n − 1)，最後一張不動。
- `faro_in(n=DECK)` — in-shuffle：下半的第一張變成最上面；位置 i → 2(i + 1) mod (n + 1) − 1。
- `cycles(p)` — 
- `order(p)` — 
- `weave(p, K)` — W[c, k] = 牌 c（原位置 c）洗 k 次後的位置，k = 0..K。
- `crossings(path)` — path 是圓上點的閉合走法（點編號 = 圓上的順序）；兩條弦（沒有共同端點）交叉 ⇔ 端點交錯。
- `sattolo_cycles(n=6)` — 回傳 [(排列, 走法, 交叉數)]；排列 p[位置] = 牌（0 起算），走法從 0 出發沿 i → p[i]。
- `numbers()` — 
- `check()` — 

## `combkit.sil_bare`

sil_bare.py —— 文字剪影 GIF 的「去背版」：只留人物主體，透明背景、沒有任何介紹文字；關鍵字約兩倍、字更小。

常數：`HERE`、`OUT`、`VERSIONS`、`KW2`

- `words_for(member)` — 
- `scene(member, outfit)` — 
- `put(img, tok, x, y, s, rgb, level, pal, ang=0.0, w='B')` — level 0–1：不改透明度，而是把顏色往深底色調暗（GIF 沒有半透明）。
- `frame(version, member, outfit, t)` — 
- `save_tgif(frames, out, fps=20, scale=1.0, colors=255)` — RGBA 畫格 → 透明 GIF：全部畫格共用一個調色盤（索引 255 保留給透明），覆蓋 < 50% 的像素算透明。
- `make(version, member, outfit, n=100, fps=20)` — 
- `check()` — 

## `combkit.sil_gif`

sil_gif.py —— 24 套立繪的文字剪影，各做 3 種 5 秒無縫循環 GIF（1280×720，Pillow，只用字）：

常數：`HERE`、`BOX`、`OUT`、`VERSIONS`

- `put(img, tok, x, y, s, rgb, alpha=1.0, ang=0.0, w='B')` — 
- `scene(member, outfit)` — (人物格子, 輪廓點, 字塊, 詞序, 調色盤, 整張畫布的覆蓋率格子)。
- `backdrop(member, outfit)` — 底色漸層＋右邊的文字（每格都一樣，先畫好）。
- `colour(pal, k)` — 
- `frame(version, member, outfit, t)` — 
- `name(member, outfit)` — 
- `make(version, member, outfit, n=100, fps=20)` — 
- `check()` — 

## `combkit.sil_text`

sil_text.py —— MyGO!!!!!／Ave Mujica 十位團員的「文字剪影」與「文字邊緣」：每張立繪的剪影用該團員的關鍵字填滿，外輪廓用關鍵字沿線排一圈。

常數：`HERE`、`ROOT`、`SRC`、`OUT`、`PALETTES`、`MEMBERS`、`KEYWORDS`

- `hexrgb(h)` — 
- `lum(rgb)` — 
- `contrast(a, b)` — 
- `palettes()` — 
- `palette_for(member, outfit)` — 
- `font(series, w, px)` — 
- `keywords()` — 
- `available()` — 素材（使用者的剪影資料夾）和字型都在才能畫；別台電腦沒有時 check() 略過。
- `outfits()` — [(團員, 服裝, 剪影檔)]，依樂團、團員、服裝排序。
- `load_alpha(path)` — 
- `fit_box(alpha, box)` — 人物外框（透明度 > 0.5）等比縮放放進 box=(x0, y0, x1, y1)：回傳 (scale, ox, oy, 外框)。
- `fill_cells(alpha, box, cell)` — 格子（畫面像素）：回傳 [(x, y)]（覆蓋率 ≥ 0.5 的格子中心，由上而下、由左而右）。
- `contour_path(alpha, box, step)` — 外輪廓 → [(x, y, 切線角)]，依弧長每 step 像素一點；只留長度 > 8 step 的輪廓，最長的先。
- `stream(words)` — 關鍵字 → 一格一格的「字塊」：漢字、假名一格一個；英數字兩個一格（不然拉丁字母會排得很稀）；空白略過；詞與詞之間一個「・」。
- `glyph_ok(ch)` — 
- `put(img, ch, x, y, px_size, rgb, angle=0.0, series='Yo', w='R')` — 一個字塊以 em 方框中心放在 (x, y)；兩個拉丁字母的字塊並排置中。angle 為畫面上的旋轉（弧度，逆時針）。
- `plate(member, outfit, sil_path, out)` — 
- `name(member, outfit)` — 
- `check()` — 

## `combkit.six_circles`

six_circles.py —— 六圓定理（Evelyn、Money-Coutts、Tyrrell 1974）：三角形 ABC，在 A 角放一個切兩邊的圓，

常數：`ORDER`、`EXAMPLE`

- `triangle(P)` — 
- `side_between(i, j)` — 頂點 i、j 之間那條邊的編號（= 第三個頂點的編號：邊 a 對 A）。
- `corner_circle(T, k, d)` — 
- `chain_alpha(T, a1, n=7)` — 
- `d_of_alpha(T, al)` — 
- `chain_geo(T, d1, n=7)` — 
- `alpha_range(T, n=6)` — α₁ 使得 α_i ∈ [0, π/2 − β_對邊]（切線長 d_i ≤ s − 對邊：圓不越過第三邊）。α_i = ±α₁ + 常數，所以是區間。
- `malfatti(T)` — 
- `fake_chain(T, d1, w=1.5, n=7)` — 「假」鏈：每條邊上改用 L = d₁ + w·d₂ + 2√(r₁r₂)（w = 1 才是真的相切）。
- `random_triangle(rng)` — 
- `numbers()` — 
- `check()` — 

## `combkit.sjt`

sjt.py —— Steinhaus–Johnson–Trotter 演算法（plain changes）的數學（純 Python，不 import manim）

常數：`WIKI_N3`、`WIKI_EVEN`

- `sjt_recursive(n: int)` — 
- `sjt(n: int)` — 
- `sjt_greedy(n: int)` — 
- `parity(p)` — 
- `inversions(p)` — 
- `johnson_next(p)` — 
- `sjt_johnson(n: int)` — 
- `even_states(n: int)` — 
- `sjt_even(n: int)` — 
- `swap_index(p, q)` — 
- `moved_value(p, q)` — 
- `moves_by_value(n: int)` — 
- `is_hamiltonian_cycle(seq)` — 
- `rank(p)` — 
- `unrank(n: int, r: int)` — 
- `inversion_vector(p)` — 
- `factorial_number(c)` — 
- `reflected_gray(n: int)` — (c_1, …, c_n)，c_i ∈ [0, i−1]；c_n 走得最快，方向由 c_2 + … + c_{n−1} 的奇偶決定。
- `same_parity_list(n: int, par: int=0)` — 
- `even_scan_cost(n: int)` — 每一步把要動的數 m 找出來要看 n − m + 1 個數（由 n 往下）。回傳 (總代價, 步數, 平均)。
- `inverse(p)` — 
- `permutohedron_vertices(n: int)` — 
- `permutohedron_edges(n: int)` — 
- `project(v)` — 
- `bell_violations(seq)` — 
- `particle_orders(xs, vs)` — 粒子 i（值 i+1）在 x_i + v_i t（t ≥ 0）；依時間列出由左到右的順序（只在有人超車時改變）。
- `max_particle_orders(n: int)` — 
- `heap(n: int)` — 
- `check()` — 

## `combkit.smash`

smash.py —— 粉碎積（smash product）X∧Y 的數學（純 Python＋numpy，不 import manim）

- `pset(n: int)` — 
- `smash_class(x, y)` — 
- `smash_set(nx: int, ny: int)` — 
- `smash_size(nx: int, ny: int)` — 
- `wedge_size(nx: int, ny: int)` — 
- `product_size(nx: int, ny: int)` — 
- `swap_map(nx: int, ny: int)` — 
- `assoc_map(nx: int, ny: int, nz: int)` — ((x, y), z) ↦ (x, (y, z))；基點 ↦ 基點。在 (X∧Y)∧Z 的類上定義，檢查它是良定義的雙射。
- `unit_map(nx: int)` — X∧S⁰ → X：(x, 1) ↦ x，基點 ↦ 0。
- `maps_star(na: int, ny: int)` — 
- `curry(f: dict, nx: int, na: int, ny: int)` — 
- `uncurry(g: tuple, nx: int, na: int)` — 
- `smash_maps(nx: int, na: int, ny: int)` — 所有保基點的映射 X∧A → Y（dict：類 → 值）。
- `adjunction_counts(nx: int, na: int, ny: int)` — 
- `flat_domain_smash(k1: int, k2: int)` — 
- `sq_to_disk(x: float, y: float)` — 
- `sq_to_sphere(x: float, y: float)` — 
- `torus_uv_to_square(u: float, v: float)` — u, v ∈ [0, 2π)：u = 0（一條經線）與 v = 0（最內圈的緯線）是楔和 S¹∨S¹，送到正方形的邊 x = ±1、y = ±1。
- `torus_to_sphere(u: float, v: float)` — 
- `injectivity_gap(f, N: int=24)` — 
- `collapse_point(x: float, y: float, t: float, bx: float=0.0, by: float=0.0, width: float=1.6)` — I×I 的點在「壓掉 X∨Y」動畫的時刻 t ∈ [0, 1] 的位置（平面座標，正方形是 [0,1]²）。
- `collapse_components(bx: float, by: float, N: int=60)` — I×I（[0,1]²）的格點，去掉 x = bx 或 y = by 那兩條線（壓成基點的 X∨Y），數剩下的連通塊。
- `smash_cells(X, Y)` — 
- `reduced_chi(X)` — 
- `sphere_smash(m: int, n: int)` — 
- `smash_chain(C, D)` — 
- `smash_groups(C, D)` — 
- `reduced_kunneth(C, D)` — 約化 Künneth：H̃_n(X∧Y) = ⊕_{p+q=n} H̃_p⊗H̃_q ⊕ ⊕_{p+q=n−1} Tor(H̃_p, H̃_q)。
- `check()` — 

## `combkit.soft_photon`

soft_photon.py —— 軟光子因子分解恆等式（Peskin–Schroeder §6.5）與它的置換群計數證明

- `soft_sum(a)` — 
- `rhs(a)` — 
- `cycle_orders(a)` — 
- `tail_formula(order)` — 
- `prefix_formula(order)` — 
- `integral_check(a, n_mc=200000, seed=0)` — t_i ~ Exp(a_i) 獨立：P(t_{σ(n)} < … < t_{σ(1)}) = ∏a · ∏_k 1/(a_{σ(1)}+…+a_{σ(k)})（最後發生的是 σ(1)）。
- `check()` — 

## `combkit.spin_forms`

spin_forms.py —— 自旋玻璃的超度量樹（spinart）的數學：Sherrington–Kirkpatrick 模型

常數：`DATA`、`TREE_K`、`RMT_N`、`GAP_BETAS`、`PARISI_E0`

- `lcg_uniform(seed, k)` — x ← (1103515245 x + 12345) mod 2^31，u = (x + ½)/2^31；回傳 k 個。
- `sk_couplings(N, seed)` — 
- `spins(n)` — 2^n × n 的 ±1：第 x 列的第 i 個是 1 − 2·(x 的第 i 個位元)。
- `energies(J)` — (E_a + E_b − a J_ab b) 的矩陣：列 = 前 N1 個自旋的組態、欄 = 後 N2 個；組態 x = a + 2^N1·b。
- `flat(E)` — 矩陣 → 依組態編號 x = a + 2^N1·b 排的一維陣列。
- `gray(n)` — 
- `fields(J)` — 全部組態的局部場 h = J σ（2^N × N）。
- `local_minima(J, Ef=None, chunk=1 << 20)` — 單一自旋翻轉下的局部極小值（σ_i h_i ≥ 0），分塊算（N = 24 也不會吃光記憶體）。
- `descent(J, Ef)` — 最陡下降：每個組態翻轉讓能量下降最多的自旋（ΔE_i = 2σ_i h_i），直到局部極小。回傳 (終點, 盆地大小 dict)。
- `barrier_tree(J, Ef, K, fold=False)` — 最低的 K 個局部極小值之間的能障。組態依能量由低到高加入；加入 v 時和已加入的鄰居合併。
- `fwht(a)` — 
- `popcount(x)` — 
- `overlap_dist(Ef, beta, N)` — P_J(q)：q = 1 − 2d/N，d = 兩個獨立 Gibbs 複本的 Hamming 距離。回傳 (q, P)。
- `thermo(Ef, betas, N)` — 
- `glauber_gap(J, beta)` — 
- `gauss(f, a=1.0, b=0.0)` — E_z f(a z + b)：在 x = a z + b 上用細格點的梯形法（低溫時 f 在寬約 1 的區間內變化，a 可以很大）。
- `rs_q(T, h=0.0)` — RS 方程 q = E tanh²(β(√q z + h)) 的非零解（h = 0、T ≥ 1 時是 0）。brentq。
- `at_line(h)` — AT 線：給 h，找 T 使 β² E sech⁴(β(√q z + h)) = 1（q 是 RS 的解）。brentq。
- `rs_thermo(T)` — 
- `rsb1(T)` — 1RSB（h = 0、q0 = 0）：固定 m 時 q1 = E[cosh^m tanh²]/E[cosh^m]（不動點），再對 m 解 ∂Φ/∂m = 0（brentq）。
- `rsb1_eq(T, q1, m)` — 1RSB 的兩條方程的殘差（積分形式）：q1 = E[cosh^m tanh²]/E[cosh^m]；
- `ground_energy(J)` — 窮舉的基態能量（分塊算，不存整個矩陣）。
- `ground_states(Ns=GS_NS, samples=GS_SAMPLES)` — 
- `brute(J)` — 直接的雙重迴圈（第二種算法）：全部組態的能量，依編號 x。
- `check()` — 

## `combkit.sprite_dance`

combkit.sprite_dance —— 「短片當舞者」的合成器（harterart《萬花筒之舞》的做法；純 Python＋numpy＋Pillow＋ffmpeg，不需要 manim）。

常數：`FONT`、`INK`

- `F(v)` — 
- `ease(x)` — 
- `ease_out(x)` — 
- `hue_mat(deg, sat=1.0)` — RGB 繞灰軸 (1,1,1) 轉 deg 度＝色相旋轉；sat 調飽和度。回傳 3×3（用法：rgb @ M.T）。
- **class `Sprite`** — 一個舞者：短片編號 clip、出場 t0、退場 t1；pos/size/ang（度）/hue（度）/alpha/shake（像素）是 τ 的函數或常數。
- **class `ClipCache`** — meta(clip) → (路徑, 生成結束秒數, 運動結束秒數)；crop 是先裁的正方形 ffmpeg 濾鏡（None 不裁）。依 (clip, 解析度) 快取，上限 cap 位元組。
  - `.get(i, R)` — 
- `frame_index(sp, tau, nA, nB, fps=30)` — 
- `draw_sprite(canvas, sp, t, k, clips)` — 把舞者 sp 在時刻 t 的樣子濾色疊到 canvas（H×W×3 float32，0–1）上。
- `background(W, H, c0='#1E0C40', c1='#020108', stars=260, seed=3)` — 中心 c0、四周 c1 的放射漸層，加淡淡的星。
- `text_img(s, size, color=INK, glow=(125, 249, 255), font=FONT)` — 發光文字 → RGBA float 陣列（0–1）。
- `paste_text(canvas, ti, cx, cy, a, k, anchor='c')` — 把 text_img 的結果以透明度 a 疊上；anchor="c" 置中、"l" 靠左。
- `render_video(out, sprites, total, clips, k=1.0, fps=30, bg=None, overlay=None, t_from=0.0, t_to=None, fade=0.8)` — 逐格合成並用 ffmpeg 寫成 mp4（libx264、crf 18）。overlay(canvas, t) 可以再畫字幕之類的東西。

## `combkit.sprite_stack`

sprite_stack —— sprite stacking（疊切片的假 3D 像素圖）：四視圖 → 切片條 → 任意角度的轉盤圖（numpy＋Pillow，不需要 manim）

常數：`OUTLINE`、`DEMOS`

- `remove_background(rgba: np.ndarray, tol: int=28)` — Return RGBA array with transparent background.
- `find_views(sheet: np.ndarray, order: str='auto')` — Locate the four views [top, side, front, back], dropping tiny specks and text labels.
- `strip_outline(v: np.ndarray, dark: int=70)` — Replace 1px dark outer contour pixels with their interior neighbor's color.
- `one_palette(views: list[np.ndarray], n: int)` — Quantize all four views onto one shared palette of n colors without dithering.
- `fit(v: np.ndarray, w: int, h: int)` — 
- `edge_colour(view: np.ndarray, row: int, i: int)` — 
- `match_top(top: np.ndarray, side: np.ndarray)` — Return 'down' or 'up' so dark cabin/window pixels sit over the tallest span of the side view.
- `carve(top: np.ndarray, side: np.ndarray, front: np.ndarray, back: np.ndarray, shade: float=0.0, round_: bool=False)` — Visual-hull carve into slices [z, y, x, rgba], z=0 on the ground.
- `views_to_slices(sheet: np.ndarray, *, slices: int | None=None, top_nose: str='auto', side_nose: str='left', order: str='auto', colours: int=24, shade: float=0.2, dark_thresh: int=70, bg_tol: int=28, round_: bool=False)` — 
- `render_stack_image(vol: np.ndarray, angle_deg: float, squash: float=0.75, spacing: float=1.0, shadow: bool=True, outline: bool=True)` — Render one crisp 1x art-pixel frame of the stacked volume for visual verification.
- `thin_runs(vol: np.ndarray, min_run: int=3)` — Slice ranges holding a part with no 2x2 block (a 1px post, rope, antenna or rail) for at
- `build_preview(vol: np.ndarray, views: list[np.ndarray], out_path: Path)` — Save a crisp visual check sheet: 4 views + 4 turntable angles + exploded stack.
- `compute_normals(vol: np.ndarray)` — Estimate outward 3D unit normals per occupied voxel, packed as RGBA uint8.
- `detect_emissive(vol: np.ndarray)` — Detect small bright/vivid surface accents (headlights, windows, neon) as an RGBA emissive volume.
- `to_data_uri(arr: np.ndarray)` — 
- `build_html_viewer(vol: np.ndarray, views: list[np.ndarray], out_path: Path, title: str)` — 
- `main()` — 
- `outlined(v: np.ndarray, colour=OUTLINE)` — 原生像素的 RGBA 視圖外面加 1px 深色外框（四周各多 1 px）。
- `make_sheet(views, scale: int=8, gap: int=48, outline: bool=True)` — 四個原生像素的 RGBA 視圖（TOP、SIDE、FRONT、BACK）→ 一列、白底、放大 scale 倍的 4 視圖圖（RGBA 陣列）。
- `save_strip(vol: np.ndarray, path)` — 體積 [z, y, x, rgba] → 一條橫向切片 PNG（地面在最左）。
- `load_strip(path, count: int)` — 讀回切片條；寬度必須是 count 的整數倍（原作的提醒：換切片數時不會悄悄切錯）。
- `turntable_frames(vol: np.ndarray, frames: int=48, scale: int=6, bg=None, start_deg: float=0.0, squash: float=0.75, spacing: float=1.0, shadow: bool=True, outline: bool=True)` — 轉一圈的 frames 張圖（PIL RGBA；bg 給 RGB 就鋪底色變 RGB）。每張同樣大小，放大用最近鄰，像素保持銳利。
- `save_turntable_gif(vol: np.ndarray, path, frames: int=48, scale: int=6, bg=(232, 238, 246), ms: int=70, small_limit: int=5 * 2 ** 20, **render)` — 轉盤 GIF。超過 small_limit（5 MB）時另存 <名稱>_small.gif（降尺寸），照 combkit 的 GIF 慣例。回傳寫出的路徑。
- `lighthouse_views(d: int=18, h: int=44)` — 紅白條紋燈塔（圓的，雕刻時用 round_=True）。回傳 [top, side, front, back]，切片數用 h + 2。
- `dutch_rabbit_views(L: int=32, W: int=16, H: int=24)` — 荷蘭兔（前半白、後半深色、白鼻樑、深色臉頰）。雕刻時用 round_=True。回傳 [top, side, front, back]，切片數 H + 2。
- `demo_volume(name: str='lighthouse')` — 示範物件的體積（已雕好）：'lighthouse' 或 'dutch_rabbit'。

## `combkit.sym_abel`

sym_abel.py —— Harter《Principles of Symmetry, Dynamics, and Spectroscopy》（Wiley 1993）第 2 章

常數：`I`、`R_`、`HBAR`、`ROT3`、`D2_NAMES`、`D2_TABLE_BOOK`、`C6_NAMES`、`C6_BOOK`、`NOT_GROUP_NAMES`、`NOT_GROUP_BOOK`、`C2_TABLE`、`C3_TABLE`、`GROUP_COUNTS`、`GROUP_COUNT_64_BOOK`、`ABELIAN_COUNTS`、`R2`、`PEND2`、`DETUNED`、`LISSA`、`PHASOR_NU`、`PHASOR_TIMES`、`C2_CHARS`、`O_R3`、`O_REP3`、`T3`、`PEND3`、`RING3`、`C3_STANDING`、`C3_MOVING`、`ALIAS`、`BROKEN`、`GALLOP`、`SWR_LIST`、`D2_TABLE`、`D2_REP4`、`_D2_BOOK_ACTION`、`D2_REP4_BOOK`、`D2_CHARS`、`D2_ABC`、`ABELIAN8`、`POINT3`、`C2H`、`C2V`、`C2V_BOOK`、`ROTOR_N`、`KP_W`、`KP_B`、`KP_CROSSINGS`、`NH3`、`NH3_NU`、`H_PLANCK_EV`、`LZ_BETAS`、`WELL`

- `to_np(M)` — 
- `table_from_rows(names, rows)` — 照抄的表 → {(g, h): gh}。rows[i][j] 是第 i 列（g = names[i]）、第 j 行（h = names[j]）的格子。
- `table_from_matrices(mats: dict)` — 由表示矩陣算乘法表：gh = 與 mats[g]·mats[h] 相等的那個名字。
- `table_rows(table: dict, names)` — 
- `assoc_failures(table: dict)` — 所有 (x, y, z) 使 (xy)z ≠ x(yz)。
- `axioms(table: dict)` — Table 2.2.1 的四條公理（外加「每列每行每個元素恰好一次」）。
- `is_abelian(table: dict)` — 
- `cyclic_names(n: int)` — 
- `cyclic_table(n: int)` — C_n = {1, r, …, r^{n−1}}：r^i r^j = r^{(i+j) mod n}（(2.2.12)、(2.6.2)）。
- `element_order(table: dict, g)` — 
- `order_counts(table: dict)` — 
- `abelian_count(n: int)` — 有限 Abel 群的個數 = Π_p p(e_p)（n = Π p^{e_p}，p(e) 是 e 的分割數）——§2.10 的定理。
- `abelian_types(n: int)` — n 階 Abel 群的全部結構（質數冪循環群的外積，大到小）。
- `accel2(a=PEND2['a'], b=PEND2['b'])` — (2.2.1c)：[[a+b, −a], [−a, a+b]]。
- `commutator(A, B)` — 
- `c2_projectors(R=R2)` — 最小方程 R² − 1 = 0 的 Hamilton–Cayley 投影算符（第 1 章的同一招，sym_mat.projectors）：{1: 𝒫⁺, −1: 𝒫⁻}。
- `c2_projectors_char(R=R2)` — 由特徵標：𝒫^± = (1 ± R)/2（(2.3.2)_x）。
- `normal2(a=PEND2['a'], b=PEND2['b'])` — (α₊, α₋) = (b, 2a + b)（p. 71）。
- `beat_times2(a=PEND2['a'], b=PEND2['b'])` — 完全轉移 π/Δω、拍的週期 2π/Δω（精確 sympy）。
- **class `Modal`** — ẍ = −𝒜x 的解析解：x(t) = Σ_j e_j (c_j cos ω_j t + s_j sin ω_j t/ω_j)（ω_j = 0 時 c_j + s_j t）。給 updater 用（純 numpy）。
  - `.velocity(t)` — 
- `ode_solve(A, x0, v0, ts)` — 數值積分 ẍ = −𝒜x（solve_ivp, DOP853）→ 陣列 (len(ts), n)。
- `detuned_matrix(a=DETUNED[0], b1=DETUNED[1], b2=DETUNED[2])` — 
- `detuned_max_transfer(a=DETUNED[0], b1=DETUNED[1], b2=DETUNED[2])` — x(0) = (1, 0)：x₂(t) = (sin 2θ/2)(cos ω₁t − cos ω₂t)，最大振幅 sin 2θ，tan 2θ = 2a/(b₂ − b₁)。
- `a_for_ratio(rho, b=1)` — ω₋/ω₊ = ρ ⇔ 2a + b = ρ²b ⇒ a = (ρ² − 1)b/2。
- `lissajous(t, rho)` — 從 x = (1, 0) 靜止放手：x₁ = (cos t + cos ρt)/2、x₂ = (cos t − cos ρt)/2（ω₊ = 1）。
- `lissajous_numeric(ts, rho)` — 
- `closure(rho)` — (2.3.11)–(2.3.13)：ω₊/ω₋ = n₊/n₋（互質）⇒ t_LJ = 2πn₊/ω₊ = 2πn₋/ω₋ = (n₋ − n₊)·t_beat（拍數 n₋ − n₊）。
- `quad_potential(a=PEND2['a'], b=PEND2['b'])` — (2.3.9) 的力常數矩陣 𝓕（m = ℓ = 1 時 = 加速度矩陣）；V = ½ xᵀ𝓕x。
- `ellipse_axes(a, b=1, V0=R_(1, 2))` — V = V0 的等高線：沿 (1,1) 的半軸 √(2V0/α₊)、沿 (1,−1) 的半軸 √(2V0/α₋)。
- `phasors(t, nu=PHASOR_NU)` — 𝒞 = Ce^{−iωt}：z₁ = (e^{−iω₊t} + e^{−iω₋t})/2、z₂ = (e^{−iω₊t} − e^{−iω₋t})/2（t = 0：等量的 (+)、(−)，x = (1, 0)）。
- `rep_projectors(reps: dict, chars: dict)` — 𝒪(𝒫^α) = (1/°G) Σ_g D^α(g)* 𝒪(g)。
- `multiplicities(reps: dict, chars: dict)` — 重複頻率 f^α = (1/°G) Σ_g D^α(g)* χ(g)，χ(g) = tr 𝒪(g)。
- `accel3(m=1, M=2, k=1, l=1, g=1)` — (2.5.1c)：a = k/mℓ²、A = k/Mℓ²、b = g/ℓ。
- `reduce3(**kw)` — (2.5.3)：T3†𝒜T3（部分約化：2×2 ⊕ 1×1）。
- `omega2_3(**kw)` — 三擺的 ω²（精確，由小到大）。
- `eps(n: int, k: int=1)` — e^{2πik/n}（精確，展成 cos + i sin）。
- `cyclic_rep(n: int)` — 𝓡(r)：r|p⟩ = |p+1⟩（(2.6.7)：𝓡(r)x = (x_n, x_1, x_2, …)）。
- `cn_char_table(n: int)` — D^{k_n}(r^p) = e^{2πikp/n}：列 k = 0..n−1、行 p = 0..n−1（(2.6.5)、Fig. 2.7.2）。
- `cn_projectors_char(n: int)` — (2.6.6b)：𝒫^{k_n} = (1/n) Σ_m e^{−2πikm/n} r^m。
- `cn_projectors_minimal(n: int)` — (2.3.2)：𝒫^{ε_k} = Π_{l≠k}(r − ε_l)/Π_{l≠k}(ε_k − ε_l)，r^n − 1 = Π(r − ε_l)。
- `cn_projectors_np(n: int, method: str='char')` — 浮點版（大 n 用）：method = "char"（(2.6.6b)）或 "minimal"（(2.3.2) 的連乘）。
- `ring_matrix(n: int, a=1, b=0)` — (2.6.1)、(2.7.1)：對角 2a + b、最近鄰 −a（環）。n = 2 時兩根彈簧並聯：[[2a+b, −2a], [−2a, 2a+b]]。
- `ring_omega2(n: int, a=1, b=0)` — (2.7.4)：ω²(k_n) = b + 2a(1 − cos 2πk/n)，k = 0..n−1（精確）。
- `wave_vector(n: int, k: int)` — (2.7.3)：|k_n⟩ 的分量 e^{−ik_n p}/√n。
- `cos_wave(n: int, k: int)` — (2.7.5a)：√(2/n) cos(k_n p)（k = 0 或 n/2 時再除以 √2 才歸一）。
- `sin_wave(n: int, k: int)` — (2.7.5b)：√(2/n) sin(k_n p)。
- `dispersion(k, a=1, b=0)` — (2.7.6)：ω(k) = √(2a(1 − cos k) + b)。
- `dispersion_series(k, a=1)` — 
- `brillouin(n: int)` — 第一 Brillouin 區的 n 個整數 k：−n/2 < k ≤ n/2（n 偶）、−(n−1)/2 ≤ k ≤ (n−1)/2（n 奇）。
- `alias(n: int, k: int)` — 把 k 換成第一 Brillouin 區裡等價的整數（(2.7.7)）。
- `alias_values(n: int=5, k: int=2)` — 
- `broken_ring_matrix(n=24, abar=R_(3, 2), alow=R_(1, 2), b=0)` — (2.7.8)：彈簧 p ↔ p+1 的常數 a̲（p 偶）或 ā（p 奇）。
- `broken_block(k, abar=R_(3, 2), alow=R_(1, 2), b=0)` — (2.7.9)（對角加回 b）：基底 |k⟩（偶數格點）、|k'⟩（奇數格點）。
- `broken_bands(k, abar=R_(3, 2), alow=R_(1, 2), b=0)` — (2.7.10)（加回 b）：ω² = b + ā + a̲ ∓ √(ā² + a̲² + 2āa̲ cos k)。回傳（聲學, 光學）。
- `broken_standing(n: int=24)` — k = π（C_{n/2} 的 6₁₂）的兩個駐波：(1, −1, −1, 1, …) 只拉軟彈簧（ω² = 2a̲ + b）、(1, 1, −1, −1, …) 只拉硬彈簧（2ā + b）；
- `swr(I_, R_amp)` — (2.7.13)：Δ = (I − R)/(I + R) = |ψ| 的極小/極大。
- `gallop_psi(x, t, I_, R_amp, k=1.0, w=1.0)` — (2.7.12)：ψ = (Ie^{ikx} + Re^{−ikx})e^{−iωt}。
- `gallop_envelope(x, I_, R_amp, k=1.0)` — (2.7.14)：|ψ| = [I² + R² + 2IR cos 2kx]^{1/2}。
- `gallop_zeros(t, delta, k=1.0, w=1.0, span=2 * math.pi)` — Re ψ = 0 的位置（I = (1+Δ)/2、R = (1−Δ)/2）：tan kx = −cot(ωt)/Δ；在 [0, span) 內。
- `zero_velocity(t, delta, c=1.0, w=1.0)` — 零點的速度 v = cΔ/(Δ² sin²ωt + cos²ωt)：在 cΔ（ωt = 0）與 c/Δ（ωt = π/2）之間（習題 2.7.2）。
- `regular_rep(table: dict, names)` — 正則表示：g|h⟩ = |gh⟩（基底順序 names）。
- `d2_projectors_product()` — (2.8.3)–(2.8.5b)：𝒫¹ = 𝒫^{x+}𝒫^{y+}、𝒫² = 𝒫^{x−}𝒫^{y+}、𝒫³ = 𝒫^{x+}𝒫^{y−}、𝒫⁴ = 𝒫^{x−}𝒫^{y−}（以 A1、B2、B1、A2 命名）。
- `d2_projectors_char()` — 
- `d2_matrix(A=D2_ABC[0], a=D2_ABC[1], b=D2_ABC[2], c=D2_ABC[3])` — (2.8.1a)（ẍ = −𝒜x）：[[A, a, b, c], [a, A, c, b], [b, c, A, a], [c, b, a, A]]。
- `d2_omega2(A=D2_ABC[0], a=D2_ABC[1], b=D2_ABC[2], c=D2_ABC[3])` — Fig. 2.8.2：ω²(α) = Σ_g D^α(g)·(第一列的係數)。
- `abelian_group(orders)` — C_{n1} × C_{n2} × …：元素是指數組 (e1, e2, …)，乘法＝逐分量加（mod n_i）。回傳 (elements, table)。
- `abelian_char_table(orders)` — 外積的特徵標表：χ_k(g) = Π_i ε_{n_i}^{k_i g_i}。回傳 (elements, irreps, sympy Matrix[列 irrep, 行 元素])。
- `outer_char_table(T1: sp.Matrix, T2: sp.Matrix)` — (2.10)：H × K 的特徵標表 = 兩張表的 Kronecker 積（列 (α, β)、行 (h, k)）。
- `is_cyclic(orders)` — 有一個元素的階 = 群的階 ⇔ 循環（⇔ 各 n_i 兩兩互質）。
- `is_group(names)` — 
- `generated_order(M: sp.Matrix)` — 
- `point_table(names)` — 點群的乘法表（由 POINT3 的矩陣）。
- `free_levels(mmax: int=12)` — (2.12.5)：ε_m = m²E。
- `rotor_matrix(V=WEAK_V, mmax: int=60, n: int=ROTOR_N)` — (2.12.12)：⟨m'|H|m⟩ = δ m² + G(m' − m)，G(±n) = −V/2。回傳 (ms, H)。
- `rotor_block(kappa: int, V=WEAK_V, N: int=8, n: int=ROTOR_N)` — (2.12.16)：只含 m = κ + nN'（|N'| ≤ N）的子矩陣（C_n 的 irrep κ）。回傳 (ms, H)。
- `rotor_bands(V=WEAK_V, nb: int=3, n: int=ROTOR_N, N: int=8)` — {κ: 最低 nb 個本徵值}，κ 走第一 Brillouin 區（−5..6）。
- `pair_exact(m: int=5, G=-1, n: int=ROTOR_N)` — (2.12.17)：|m⟩、|m−n⟩ 的 2×2：(m² + (m−n)²)/2 ∓ √(((m−n)² − m²)²/4 + G²)。
- `pair_pert(m: int=5, G=-1, n: int=ROTOR_N)` — (2.12.17) 的近似：m² − G²/((m−n)² − m²)、(m−n)² + G²/(…)。
- `tb_matrix(n: int, H=sp.Symbol('H'), S=sp.Symbol('S'))` — (2.12.23) 第二式：對角 H、最近鄰 −S（環）。
- `tb_levels(n: int, H=sp.Symbol('H'), S=sp.Symbol('S'))` — (2.12.25)：ε_k = H − 2S cos(2πk/n)，k = 0..n−1。
- `tight_fit(V=STRONG_V, n: int=ROTOR_N)` — 最低帶的 n 個能階（每個 irrep κ 一個）→ H = 平均、S = (ε(π) − ε(0))/4、與 H − 2S cos k 的最大偏差。
- `mathieu_edges(Vp: float, nb: int=3, N: int=30)` — 縮放的 Mathieu 方程 ψ'' + (ε + V' cos 2t)ψ = 0 的帶邊：A（週期 π，基底 e^{2ijt}）與 B（反週期，e^{i(2j+1)t}），
- `mathieu_edges_scipy(Vp: float, nb: int=3)` — 同上，用 scipy.special.mathieu_a/b（q = V'/2，帶 j = [a_j, b_{j+1}]）。
- `rotor_edges(V: float, nb: int=3, n: int=ROTOR_N)` — C_n 轉子（E = 1）的帶邊 = (n/2)²·Mathieu 帶邊（V' = V/(n/2)²）：n = 12 時乘 36（Fig. 2.12.5 的縱軸）。
- `square_well_G(m: int, U=1, n: int=ROTOR_N)` — n 方井位能 V(φ) = U(nφ)（|θ| < π/2 為 0、其餘 U）的 Fourier 係數 G(m) = (1/2π)∫e^{−imφ}V dφ（精確）。
- `square_well_G_fft(m: int, U=1.0, n: int=ROTOR_N, M: int=4096 * 3)` — 
- `seg_matrix(E: float, U: float, L: float)` — 常數位能區段的 (ψ, ψ') 傳遞矩陣（ψ'' = (U − E)ψ）。
- `kp_half_trace(E: float, U: float, w: float=KP_W, b: float=KP_B)` — ½ tr(M_位障 M_井) = cos(qL)（Kronig–Penney 方程；|·| ≤ 1 是能帶）。
- `kp_half_trace_ode(E: float, U: float, w: float=KP_W, b: float=KP_B)` — 同上，用 solve_ivp 積分一個週期（單擺式的 monodromy）。
- `kp_edges(U: float, Emax: float=60.0, n: int=6000)` — ½ tr = ±1 的所有根（E < Emax），由小到大。
- `kp_gap_near(U: float, E0: float, half: float=1.5)` — E0 附近最窄的「帶外」區間寬度（偶然簡併處 → 0）：在 [E0 − half, E0 + half] 內 |½tr| > 1 的最長連續段長度。
- `two_level(pE, H=0, S=1)` — (2.12.34)：ε = H ∓ √(S² + (pE)²)。
- `two_level_matrix(pE, H=0, S=1)` — (2.12.33)：[[H − pE, −S], [−S, H + pE]]（基底 up、dn）。
- `tunnel_populations(t, S=1)` — 從 |up⟩ 出發：P_up = cos²(St/ħ)、P_dn = sin²(St/ħ)（拍頻 2S/ħ）。
- `tunnel_numeric(ts, H=0, S=1)` — |ψ(t)⟩ = expm(−i𝓗t)|up⟩ 的 P_dn。
- `nh3_numbers()` — 
- `lz_formula(beta: float, S: float=1.0)` — Landau–Zener（書外）：pE = βt，對角差 2βt ⇒ 跳到另一支的機率 e^{−πS²/β}。
- `lz_numeric(beta: float, S: float=1.0, T: float | None=None)` — 數值積分 iψ' = 𝓗(t)ψ，pE = βt，t ∈ [−T, T]；從下面那支的本徵態出發，最後在上面那支的機率。
- `wavenumbers(e, V=WELL['V'])` — (2.12.37)（更正為 /ħ）：l = √(2mE)/ħ = √(e + V)（井內）、k = √(2m(E − V))/ħ = √e（井外）。
- `s_matrix(e, V=WELL['V'], a=WELL['a'], book: bool=False)` — (2.12.38)：S = [[i(l² − k²) sin 2la, 2lk], [2lk, i(l² − k²) sin 2la]]/D，
- `s_matrix_direct(e, V=WELL['V'], a=WELL['a'])` — 直接解 x = ±a 的四個邊界條件（ψ₁ = I₁e^{ikx} + O₁e^{−ikx}、ψ_w = Ae^{ilx} + Be^{−ilx}、ψ₂ = I₂e^{−ikx} + O₂e^{ikx}）。
- `phase_shifts(e, V=WELL['V'], a=WELL['a'])` — 偶：井內 cos lx、井外 cos(kx + δ₊) ⇒ tan(ka + δ₊) = (l/k) tan la；奇：sin lx、−cos(kx + δ₋) ⇒ tan(ka + δ₋) = −(l/k) cot la。
- `transmission(e, V=WELL['V'], a=WELL['a'])` — |S₂₁|² = 1/(1 + V² sin²(2la)/(4e(e + V)))。
- `resonances(V=WELL['V'], a=WELL['a'], emax: float=70)` — 2la = nπ ⇒ e = (nπ/2a)² − V（T = 1，Ramsauer–Townsend）。
- `crossing_step(g1, g2, x)` — (2.12.50b)：(R₁, L₁) = C (R₂, L₂)，ψ_j = R_j e^{g_j x} + L_j e^{−g_j x}，g_j = [2m(V_j − E)/ħ²]^{1/2}（更正 ħ²）。
- `crossing_well(e, V=WELL['V'], a=WELL['a'])` — (2.12.51)：(I₁, O₁) = C (O₂, I₂)。
- `crossing_well_steps(e, V=WELL['V'], a=WELL['a'])` — 兩個 (2.12.50b) 的乘積：外 → 井（x = −a）、井 → 外（x = a）；g = ik（外）、il（井）。
- `s_from_c(C)` — (2.12.52a)（更正 S₁₁ = C₂₁/C₁₁）。
- `c_from_s(S)` — (2.12.52b)。
- `bound_geometric(V=25.0, w=2.0)` — 習題 2.12.2（ħ = 1、m = ½）：井內 sin(kx + δ)，sin δ = k/√V，k = (nπ − 2δ)/w。回傳 [(k, δ, E = k²)]。
- `bound_fd(V=25.0, w=2.0, pad: float=10.0, N: int=4000)` — 有限差分（Richardson 外插）：−ψ'' + U ψ = Eψ，井 [0, w] 內 U = 0、外面 U = V；回傳 E < V 的本徵值。
- `c_barrier(theta)` — (2.12.54a)。
- `c_valley(alpha)` — (2.12.55a)。
- `wkb_cluster(Ej, hw, theta, n, j=0)` — (2.12.60)：E = E_j − (−1)^j (ħω/π)[1 + θ²]^{−1/2} cos(2πm/n)，m = 0..n−1。
- `wkb_vs_exact(Vp: float=10.0)` — Mathieu（縮放）位能 U(t) = −V' cos 2t（ħ = 1、2m = 1）的最低帶：
- `problem_233(A=1.0, B=0.3, D=1.0)` — H = A/2(p₁² + q₁²) + D/2(p₂² + q₂²) + B(q₁q₂ + p₁p₂)（C = 0）：𝒜 = [[A² + B², B(A + D)], [B(A + D), D² + B²]]；
- `response_234(w, a=3.0, b=1.0, d=0.1, e=0.1, f=(1.0, 0.0))` — 習題 2.3.4 的穩態複振幅 x = (𝒂 − ω² + iω𝒅)⁻¹ f（x(t) = Re[x e^{iωt}]）。
- `response_234_modal(w, a=3.0, b=1.0, d=0.1, e=0.1, f=(1.0, 0.0))` — 同上，用 C₂ 模：x± = f±/(a ± b − ω² + iω(d ± e))，f± = (f₁ ± f₂)/√2。
- `problem_261()` — C₂：[[a, b], [c, d]] 與 R 對易 ⇔ a = d、b = c；C₃：與 r 對易 ⇔ 循環矩陣 [[A, B, C], [C, A, B], [B, C, A]]
- `problem_262(m1=10, m2=1, k1=20, k12=1)` — 座標換尺度 y_i = √m_i x_i 後要求對角相等：(k₁ + k₁₂)/m₁ = (k₂ + k₁₂)/m₂ ⇒ k₂ = (k₁ + k₁₂)m₂/m₁ − k₁₂。
- `problem_271(n: int, a=1, b=0)` — 習題 2.7.1(e)：ω_k = √(b + 2a(1 − cos 2πk/n))，k = 0..n−1。n = 4：0、√2、√2、2；n = 5：0、1.1756、1.9021（各二重）；
- `problem_273(abar=R_(6, 5), alow=R_(4, 5))` — C₈ → C₄（ā = 1.2、a̲ = 0.8、b = 0）：k = 0：ω² = 0、4；k = ±π/2：2 ∓ √2.08 = 0.5578、3.4422（二重）；k = π：2a̲ = 1.6、2ā = 2.4。
- `problem_274(m: int=4, a=1.0, b=0.0)` — 兩牆之間 m 個擺 ＝ C_{2(m+1)} 環中「牆是節點」的那些正弦駐波：ω_j² = b + 4a sin²(jπ/(2(m+1)))，j = 1..m。
- `problem_275(a=-3.0, s=1.2, t=0.8)` — ẍ = 𝓜x，𝓜 = [[a, s, t], [t, a, s], [s, t, a]]（循環 ⇒ 有 C₃ 對稱，但沒有反射對稱）：
- `problem_281(j=1.0, k=2.0, alpha_deg=45.0, m=1.0)` — 「Double Trouble」（模型假設：上下各一條繩子繞過定滑輪，兩根 j 串聯成 j/2）：
- `problem_282()` — n = 8：3（C8、C4×C2、C2×C2×C2）；9：2；12：2；16：5；24：3。
- `problem_283()` — 12 質量環的方形駐波 s_p = −S(2π(p + ½)/12)（前 3 個在下、中間 6 個在上、後 3 個在下）：
- `problem_2121(Emax: float=75.0)` — Kronig–Penney（a = b = π/2）的偶然簡併：E = (2n_w)²、U = E − (2n_p)²（1 ≤ n_p < n_w）。
- `problem_2122(V: float=25.0, w: float=2.0)` — 
- `line_nodes(E, U, nw=4, w=KP_W, b=KP_B)` — 直線上 nw 個方井（外面無限長的 U）：從左邊衰減的解的節點數 ＝ 低於 E 的本徵值個數（Sturm 振盪定理）。
- `line_levels(U: float=60.0, nw: int=4, count: int=16)` — 二分法：第 i 個本徵值 = 使 line_nodes(E) 由 i 變 i+1 的 E（到 1e-12）。
- `problem_2123(U: float=60.0, Emax: float=80.0)` — (a) 圓上 4 個方井（C₄ 環，週期 π）：½tr = cos(2πm/4) = 1、0、−1；(b) 直線上 4 個方井（外面是無限長的 U）：節點計數＋二分。
- `ring4_fd(U: float=60.0, N: int=4000)` — 問題 2.12.3(a) 的有限差分（週期邊界，Richardson）：最低 8 個本徵值。
- `line4_fd(U: float=60.0, pad: float=2.5, N: int=6000)` — 
- `summary()` — 
- `check()` — 每個上卡片／講義的數字用兩種以上算法核對。

## `combkit.sym_coup`

sym_coup.py —— Harter《Principles of Symmetry, Dynamics, and Spectroscopy》（Wiley 1993）第 7 章

常數：`R_`、`IU`、`HALF`、`SPEC`、`_FACT`、`CG_717_BOOK`、`CG_7119_BOOK`、`HF_C716`、`HF_CONST`、`SLATER_P2`、`ALPHA`、`HARTREE_EV`、`HARTREE_CM`、`CM_TO_GHZ`、`T727_COLS`、`T727_ROWS`、`T727_BOOK`、`BOOK_7292`、`_SAMPLE_J`、`T733_BOOK`、`PAULI_S`、`EXPECT_CARD`、`T7312_BOOK`、`V_TABLES_BOOK`、`V74_DP_BOOK`、`_X40`、`_X44`、`CRYSTAL_COMBO`、`_O_REPS`、`FIG742`、`_D2_FIG743`、`CLUSTER_PATTERNS`、`_DIMS`、`HAM_CARD`、`SIG_C`、`U_RL`、`ELLIPSE_CARD`、`EULER_GAMMA`、`CARD_EXPECTED`

- `S_(x)` — int／float／Fraction／str／sympy → sympy Rational（半整數）。
- `ms(j)` — m = j, j−1, …, −j（sympy Rational）。
- `cg(j1, j2, j, m1, m2, m)` — C^{j1 j2 j}_{m1 m2 m}（sympy 精確，快取；Condon–Shortley）。
- `cg_racah(j1, j2, j3, m1, m2, m3)` — 書上的 Racah 式 (7.2.57)（Schwinger 振子推出；照印，負階乘的項略去）。
- `cg_float(j1, j2, j3, m1, m2, m3)` — 標準 Racah 式（Python 大整數＋Fraction，最後才開根號）；大 J（J = 30 的張量）用。
- `cg_lowering(j1, j2)` — (7.1.8)–(7.1.11)：從 |j1 j1⟩|j2 j2⟩ 用 J− = J−⊗1 + 1⊗J− 降下來；較低的 j 先在 M = j 子空間與已得的態正交化
- `cg_table(j1, j2, method: str='sympy')` — 耦合係數表：(Matrix, rows=[(m1, m2)], cols=[(j, m)])；method = "sympy"、"racah"（(7.2.57)）、"lowering"。
- `stretched_cg(j1, j2, m1, m2, book: bool=False)` — (7.1.17)：J = j1 + j2 的耦合係數（更正：分母 (j2+m2)!）；book=True 照印 (j1+m2)!（j1 − j2 非整數時沒有意義）。
- `d_half_product(beta=None)` — (7.1.6a)：C†(𝒟^½(0β0) ⊗ 𝒟^½(0β0))C（sympy；beta=None 用符號 β）→ 應為 𝒟¹(0β0) ⊕ [1]。
- `hyperfine_matrix()` — J^proton·J^electron 在 |m_p⟩|m_e⟩（(½½),(½,−½),(−½,½),(−½,−½)）的 4×4（精確）。
- `hyperfine_levels()` — (7.1.13)–(7.1.14)：a J^p·J^e 的本徵值（單位 a）→ {1/4: 3, −3/4: 1}。
- `hyperfine_states()` — 三重態 |1 1⟩, |1 0⟩, |1 −1⟩ 與單重態 |0 0⟩（(7.1.10ₓ)、(7.1.11)）＝ (7.1.7) 的四行。
- `hyperfine_numbers()` — (7.1.12)、(7.1.15) 與 21 cm 線：a = (8π/3)g_eβ_e g_pβ_p|ψ(0)|²，|ψ_1s(0)|² = 1/πa0³。
- `two_electron_terms(l1: int=1, l2: int=1, equivalent: bool=True)` — 數值：(反對稱化的) 兩電子空間裡 L²、S² 同時對角化 → {"^{2S+1}L": 態數}（(7.1.20)–(7.1.21)）。
- `terms_by_symmetry(l1: int=1, l2: int=1, equivalent: bool=True)` — (7.2.34)：C^{l l L}_{m2 m1 M} = (−1)^{2l−L}C^{l l L}_{m1 m2 M} ⇒ 軌道偶 L 對稱、奇 L 反對稱；自旋 S = 1 對稱、S = 0 反對稱；
- `hund_order(terms)` — Hund 規則：先比 S（大者低）、再比 L（大者低）→ 由低到高。
- `spin_orbit(l: int, book: bool=False)` — ⟨S·l⟩ 的本徵值（數值對角化 S·l 於 (2l+1)·2 維）→ {j: (值, 簡併)}；book=True 照印 (7.1.26)（沒有 ½）。
- `dirac_level(n: int, j, Z: int=1)` — (7.1.27)：ε_{n,j} = −Z²/2n² − (α²Z⁴/2n³)(1/(j+½) − 3/4n)（hartree）。
- `a_so(n: int, l: int, Z: int=1)` — (7.1.25b)：a_so = Z⁴α²/(2n³ l(l+½)(l+1))（hartree）。
- `fine_structure()` — 1s 的相對論位移、2p_{3/2} − 2p_{1/2}：Dirac (7.1.27) ＝ a_so·(⟨S·l⟩ 的差)（更正的 (7.1.26)）。
- `couple(j1, j2)` — 三角條件：j1 ⊗ j2 = |j1−j2| ⊕ … ⊕ (j1+j2)（Fraction）。
- `ls_jj_counts()` — (2p)² 的 Pauli 允許能階：LS（¹S0、³P0,1,2、¹D2）與 jj（(3/2)²：0、2；(3/2,1/2)：1、2；(1/2)²：0）的 J 值；
- `p2_levels(x: float, F2: float=1.0, zeta: float=4.0)` — 本系列的 (2p)² LS→jj 相關（Fig. 7.1.4 的數值版）：H = (1−x)H_C + xζ(l1·s1 + l2·s2)，H_C 依 (L, S) 取 SLATER_P2×F2。
- `cg_curve(j1, j2, J, M)` — Fig. 7.1.7：C^{j1 j2 J}_{m, M−m, M} 對 m（只取 |M − m| ≤ j2）→ (ms, 值)。
- `classical_range(j1, j2, J, M)` — 向量錐（Fig. 7.1.6）：|J| = √(J(J+1)) 與 z 軸夾 Θ（cos Θ = M/|J|），j1 繞 J 轉、與 J 夾 θ13（餘弦定律）
- `sign_changes(vals, tol: float=1e-12)` — 
- `spherical(v)` — (7.2.3)：A¹₁ = −(A_x + iA_y)/√2、A¹₀ = A_z、A¹₋₁ = (A_x − iA_y)/√2。
- `coupled_product(A, B, k: int, q: int)` — [A¹ × B¹]^k_q = Σ C^{1 1 k}_{m1 m2 q} A¹_{m1} B¹_{m2}（(7.2.4a)、(7.2.5a)、(7.2.6a)）。
- `table_727()` — (7.2.7)：列 A_iB_j（xx, xy, …, zz），行 [ ]^k_q；元素 = [A¹×B¹]^k_q 中 A_iB_j 的係數。
- `check_724()` — (7.2.4b)、(7.2.5b)、(7.2.6b)：[A×B]⁰₀ = −A·B/√3、[A×B]¹₀ = i(A×B)_z/√2、[A×B]²₀ = (−A_xB_x − A_yB_y + 2A_zB_z)/√6。
- `multipole_X(k: int, q: int)` — X^k_q = r^k √(4π/(2k+1)) Y^k_q 寫成 x, y, z 的多項式（Condon–Shortley 號）：
- `rr_tensor()` — (7.2.9)：[r¹r¹]²_q（A = B = r）與 X²_q；比值都是 √(2/3)。BOOK_7292 照印的 [rr]²₁ = −(x − iy)z。
- `ck_formula(k: int, q: int)` — (7.2.11)：C^{k−1 1 k}_{q−1 1 q}、C^{k−1 1 k}_{q 0 q}、C^{k−1 1 k}_{q+1 −1 q}。
- `scalar_cg(j, m)` — (7.2.12)：C^{j j 0}_{m, −m, 0} = (−1)^{j−m}/√(2j+1)。
- `threej(j1, j2, j3, m1, m2, m3)` — (7.2.30a)：(j1 j2 j3; m1 m2 m3) = (−1)^{j1−j2−m3}C^{j1 j2 j3}_{m1 m2 −m3}/√(2j3+1)。
- `threej_symmetries()` — (7.2.31)–(7.2.35) 在 _SAMPLE_J 的所有 m 上逐一核對；也與 sympy 的 wigner_3j 比較。
- `orthogonality_check(pairs=((1, HALF), (1, 1), (R_(3, 2), 1)))` — (7.2.21)、(7.2.22)：耦合係數表是正交矩陣（C^T C = 1 = C C^T）。
- `factorization_check(cases=((1, 1, 2, (1, 0, 1), (0, 1, 1)), (1, HALF, R_(3, 2), (0, HALF, HALF), (1, -HALF, HALF)), (2, 1, 2, (1, -1, 0), (2, 0, 2)), (1, 1, 1, (1, 0, 1), (1, -1, 0))))` — (7.2.25)：∫d(αβγ) 𝒟^{j3*}_{m3 m3'} 𝒟^{j1}_{m1 m1'} 𝒟^{j2}_{m2 m2'} = C^{j1 j2 j3}_{m1 m2 m3}C^{j1 j2 j3}_{m1' m2' m3'}/(2j3+1)
- `su2_irrep_formula(j, u)` — (7.2.38)：𝒟^j_{mn}(u)（u ∈ SU(2) 的 2×2）。
- `boson_coupled(j, m, n, N, half: bool=True)` — (7.2.54)：|j m n N⟩（Fock 佔據數 (n¹₁ n¹₂, n²₁ n²₂) → 係數）；half=False 照印（方括號沒有 ½ 次方）。
- `boson_cg(j1, j2, j3, m1, m2, m3, half: bool=True)` — C^{j1 j2 j3}_{m1 m2 m3} ＝ ⟨(7.2.36)|(7.2.54)⟩（n = j1 − j2、N = 2(j1 + j2)）。
- `boson_norm(j, m, n, N, half: bool=True)` — 
- `det_scalar_state(d: int)` — (7.2.50)：[(2d)!(2d+1)!]^{−½}(a¹₁a²₂ − a¹₂a²₁)^{2d}|00,00⟩ → {佔據數: 係數}；結果 = (2d+1)^{−½}Σ(−1)^r|r 2d−r, 2d−r r⟩。
- `sixj(a, b, c, d, e, f)` — 
- `sixj_from_3j(j1, j2, j3, j4, j5, j6)` — {j1 j2 j3; j4 j5 j6} = Σ (−1)^{Σ(j−m)} (j1 j2 j3; −m1 −m2 −m3)(j1 j5 j6; m1 −m5 m6)(j4 j2 j6; m4 m2 −m6)(j4 j5 j3; −m4 m5 m3)。
- `sixj_from_cg(j1, j2, j3, J, j12, j23, M=None)` — (7.3.49)：Σ C^{j1 j2 j12}C^{j12 j3 J}C^{j1 j23 J}C^{j2 j3 j23}（固定 M）
- `tensor_T(j1, j2, k, q)` — (7.3.1a)／(7.3.2)：T(j1 j2)^k_q = Σ C^{j1 j2 k}_{m1 m2 q}|j1 m1⟩⟨j2 −m2|(−1)^{j2−m2}（列 m1、行 m'）。
- `unit_v(j1, j2, k, q)` — (7.3.17a)：v(j1 j2)^k_q = (−1)^{2j1}Σ C^{j1 j2 k}_{m1 −m2 q}(−1)^{j2+m2}|j1 m1⟩⟨j2 m2|。
- `spin_half_T()` — (7.3.3)：自旋 ½ 的 T^k_q（k = 0, 1）。
- `spin_half_cart()` — (7.3.4)：T_x = −(T¹₋₁ − T¹₁)/√2、T_y = −i(T¹₋₁ + T¹₁)/√2、T_z = −T¹₀ → σ/√2。
- `rotated_Jz_check(beta: float=37.0)` — (7.3.7)–(7.3.8)：R(0β0)J_zR† = sin β J_x + cos β J_z，且 R T¹₀ R† = Σ𝒟¹_{q0}T¹_q（自旋 ½）。→ 最大誤差。
- `expectation_rotation(beta0: float=60.0, beta: float=45.0)` — Fig. 7.3.1、(7.3.9)–(7.3.11)：⟨J_z(轉過)⟩ = sin β⟨J_x⟩ + cos β⟨J_z⟩ ＝ ½(p↑ − p↓)（(7.3.10a) 的機率式）。
- `tensor_j1()` — 
- `j1_relations()` — (7.3.13)：T¹₋₁ = J₋/2、T¹₀ = J_z/√2、T¹₁ = −J₊/2（j = 1）。
- `v_table(j, k)` — Table 7.1–7.2 的濃縮形式：v^k_q（q = −k…k）疊在同一個 (2j+1)² 陣列；每條對角線（q 與 −q 同一個）寫成「分子 / √分母²」。
- `v_tables_check()` — Table 7.1–7.2 的 j ≤ 2 格子：分子與分母都和書上相同（True）；也核對每條對角線正交歸一。
- `elementary_expansion(j, a: int, b: int)` — E_ab（1 起算的列 a、行 b）＝ Σ c^k_q v^k_q，c^k_q = conj(v^k_q[a, b])（v 在跡內積下正交歸一）。→ {(k, q): c}（非零者）。
- `mixed_examples()` — (7.3.17)–(7.3.19) 的例子：√10 V¹₁(pd)（3×5）與 √10 V¹₋₁(dp)（5×3）；Table 7.4 (d)(p) 的 v¹、v²、v³ 分母。
- `mixed_table(j1, j2, k)` — Table 7.4 的長方形 v(j1 j2)^k：(分子, {q: 分母²})（q = m1 − m2；q 與 −q 同分母）。
- `fpoly_check()` — (7.3.30)–(7.3.32) 的多項式（Condon–Shortley 的 X³_q）：xyz = −i(X³₂ − X³₋₂)/√30（書印 −i(X³₋₂ − X³₂)/√30，差整體號）、
- `py_check(theta: float=0.7, phi: float=1.1)` — (7.6.51)：p_x = (−Y¹₁ + Y¹₋₁)r√(4π/3)/√2 = x、p_y = i(Y¹₁ + Y¹₋₁)r√(4π/3)/√2 = y（書印 i(Y¹₁ − Y¹₋₁)，給 −ix）。
- `handedness_check()` — Fig. 7.5.4：|r⟩ = (|x⟩ + i|y⟩)/√2 的 E(Φ) = Re⟨·|r⟩e^{−iΦ} 隨 Φ 逆時針轉（右旋，正文）；圖說把 |l⟩、|r⟩ 說反了。
- `we_v_check(cases=((1, 1, 1), (2, 2, 4), (2, 1, 1), (R_(3, 2), HALF, 1), (3, 3, 6)))` — (7.3.21)–(7.3.22)：⟨j1 m1|v^k_q|j2 m2⟩ = C^{k j2 j1}_{q m2 m1}(−1)^{k+j1−j2}√((2k+1)/(2j1+1))，
- `we_operator_check(j=2, euler=(30.0, 50.0, 70.0))` — 由 J 做成的張量算子：T¹_q = J 的球分量、T²_q = Σ C^{1 1 2}_{q1 q2 q}J_{q1}J_{q2}。核對 (7.3.1b) 的轉動、
- `v4_poly_check()` — (7.3.25)：x⁴ + y⁴ + z⁴ − (3/5)r⁴ = 2(X⁴₄ + X⁴₋₄)/√70 + (2/5)X⁴₀；X⁴_q 也與 multipole_X(4, q) 相同。
- `crystal_matrix(j, k: int)` — ⟨V^{(k)}⟩_j（單位 D⟨j‖X^k‖j⟩；k = 6 時是 E⟨j‖X⁶‖j⟩）＝ Σ c_q v^k_q × (−1)^k√((2j+1)/(2k+1))（(7.3.23)–(7.3.24)）。
- `o_label(P, J)` — 把本徵子空間（投影 P）依 O 的特徵標分解成標記（"T_2"、"A_1+E"…；整數 J）。
- `crystal_levels(j, k: int)` — crystal_matrix 的本徵值（精確，sympy）＋ O 標記（數值投影）→ [(值, 標記, 簡併)]（由低到高）。
- `crystal_direct(j: int, k: int, n_th: int=24, n_ph: int=48)` — 第二種算法：⟨j m'|V^{(k)}(θφ)|j m⟩ = ∫Y*_{jm'} V Y_{jm} dΩ（r = 1，所以單位是 D⟨r^k⟩；Gauss–Legendre × 等分）→ 本徵值（由低到高）。
- `reduced_X(lp, k, l)` — (7.3.40b)：⟨l'‖X^k‖l⟩/⟨r^k⟩ = √((2l+1)/(2l'+1)) C^{k l l'}_{000} = √(2l+1)(−1)^{k−l}(k l l'; 0 0 0)。→ (兩式)。
- `r4_hydrogen(n: int, l: int)` — 氫原子 ⟨r⁴⟩（單位 a0⁴，Bockasten 的式子）。
- `r_power_numeric(n: int, l: int, p: int)` — 第二種算法：用 sympy.physics.hydrogen.R_nl 直接積分 ∫r^{2+p}|R_nl|²dr（精確）。
- `d2_factor(L: int, k: int=4, l: int=2)` — (7.3.50)：兩個電子（l² 組態，總 L）的 ⟨[ll]L‖X^k‖[ll]L⟩/⟨l‖X^k‖l⟩ ＝ 兩項之和
- `d2_factor_numeric(L: int, k: int=4, l: int=2)` — 第二種算法：單電子 X^k_0 的矩陣（約化矩陣元 1：⟨l m'|X|l m⟩ = C^{k l l}_{0 m m'}），X⊗1 + 1⊗X 在耦合態 |[ll]L M=L⟩ 的期望值
- `re_rigid(n, J: int=10, A: float=0.2, B: float=0.4, C: float=0.6)` — (7.4.5)：E = J(J+1)(A n_x² + B n_y² + C n_z²)（n 是 J 方向的單位向量；可為 (…,3) 陣列）。
- `re_rigid_euler(beta, gamma, J: int=10, A: float=0.2, B: float=0.4, C: float=0.6)` — (7.4.4a)＋(7.4.5)：J_x = −|J|sin β cos γ、J_y = |J|sin β sin γ、J_z = |J|cos β。
- `re_rigid_tensor(beta, gamma, J: int=10, A: float=0.2, B: float=0.4, C: float=0.6)` — (7.4.10)：張量形式 J(J+1)[(A+B+C)/3 + (2C−A−B)/6·(3cos²β − 1) + (A−B)/2·sin²β cos 2γ]。
- `rigid_levels(J: int=10, A: float=0.2, B: float=0.4, C: float=0.6)` — H = A J_x² + B J_y² + C J_z²（(7.4.3)，2J+1 維）→ [(E, D2 標記)]（由低到高；標記由 180° 轉動 C2(x)、C2(y)、C2(z) 的期望值，Fig. 7.4.3）。
- `fig742()` — Fig. 7.4.2（J = 10、A, B, C = 0.2, 0.4, 0.6 cm⁻¹）：分隔線 BJ(J+1)、C2(x) 叢（低）與 C2(z) 叢（高）的成對能階與超精細分裂。
- `symmetric_top_check(J: int=10, B: float=0.2, C: float=0.6)` — (7.4.15)：E = BJ(J+1) + (C − B)K²（A = B）＝ 數值對角化。→ 最大誤差。
- `reduced_T2(J: int)` — (7.4.11)–(7.4.13)：⟨J‖T²‖J⟩ = √((2J+3)(2J+2)2J(2J−1))/4 ＝ ⟨J J|T²₀|J J⟩/C^{2 J J}_{0 J J}，T²₀ = (3J_z² − J²)/2。
- `d2_induced()` — (7.4.16)：C2(axis) 的 0₂、1₂ 誘導到 D2（阿貝爾群：χ↑(g) = [G:H]χ(g)（g ∈ H）、否則 0），用 Fig. 7.4.3 的標記分解。
- `rigid_correlation(J: int, Bs, A: float=0.2, C: float=0.6)` — Fig. 7.4.4：每個 B 的 2J+1 個能階（由低到高）→ (len(Bs), 2J+1)。
- `cone_angles(J: int, Ks)` — (7.4.2b)：Θ_{JK} = arccos(K/√(J(J+1)))（度）。
- `octa_re(n)` — (7.4.18)：n_x⁴ + n_y⁴ + n_z⁴ − 3/5（RE 曲面的形狀；t > 0 時 C4 軸是山、C3 軸是谷、C2 是鞍）。
- `octa_re_euler(beta, gamma)` — (7.4.19) 的角函數：(35cos⁴β − 30cos²β + 3 + 5sin⁴β cos 4γ)/20 ＝ octa_re。
- `octa_levels(J: int=30, t: float=1.0, B: float=0.0)` — 
- `octa_clusters(J: int=30, t: float=1.0, n_c4: int=6, n_c3: int=2)` — J 大時的能階叢：由高往下取 n_c4 個 6 態的 C4 叢（K4 = J, J−1, …；標記＝ (K4 mod 4)↑O），由低往上取 n_c3 個 8 態的 C3 叢
- `octa_model_04()` — 0₄↑O 的穿隧模型：六個 C4 方向（SO.SITES）之間的近鄰（夾 90°）穿隧 S = 1 → 本徵值 4（A1）、0（T1）、−2（E）。
- `bottom_sequence(J: int=30, n: int=10)` — (7.4.22)：由最低往上的 n 個標記（J = 30：A1 T1 T2 A2 T2 E T1 T2 E T1 ＝ 0₁↑O 的 24 維）。
- `separatrix_angles()` — 分隔線（過 C2 鞍點的等能量線）與 C4、C3 軸的夾角：沿 γ = 45° 的子午線解 E(β) = E(C2)。數值 ＝ arccos√(2/3) 與 54.7356° − 35.2644°。
- `cluster_cutoffs(J: int=30)` — K4 = √(J(J+1)) cos 35.26°、K3 = √(J(J+1)) cos 19.47°（J = 30：24.90、28.75）。
- `t46_operator(J: int, nu: float, sign4: int=1)` — (7.4.23)–(7.4.25)：T^{4,6}(ν) = √(9/4π)T^{[4]}cos ν + √(13/4π)T^{[6]}sin ν（球諧歸一因子照 (7.4.26)–(7.4.27)），
- `t46_sign_check(J: int=8)` — 與 C3（繞 (1,1,1) 120°）的對易子：T^{[4]} 用 + 號為 0、用 − 號不為 0；T^{[6]} 用書上的 − 號為 0。
- `t46_levels(J: int, nu: float)` — 
- `t46_clusters(J: int=30, nu_units: float=2.0)` — ν = nu_units·π/6 時由最低往上的兩個 12 態叢的標記（C2 叢：0₂↑O、1₂↑O）。
- `re46(n, nu: float)` — (7.4.26)–(7.4.27)：E^{[4]}cos ν + E^{[6]}sin ν（n 為單位向量，可為陣列）。
- `sphere_contours(f, levels, nb: int=91, ng: int=180)` — f(n)（n 是 (…,3) 單位向量）在球面上的等高線 → {level: [n×3 折線, …]}（β ∈ [0, π] 含兩極、γ 週期；閉曲線首尾相同）。
- `resample(path, n: int=60)` — 折線依弧長重取 n 點（場景每條曲線 ≤ 60 點）。
- `rigid_paths(J: int=10, A: float=0.2, B: float=0.4, C: float=0.6, n: int=60)` — J = 10 不對稱陀螺的「量子化路徑」：RE 曲面 (7.4.5) 在每個本徵能量的等高線 → [(E, 標記, [折線…])]。
- `octa_paths(levels, n: int=60)` — 
- `re46_paths(nu: float, levels, n: int=60)` — 
- `spinor_euler(alpha: float, beta: float, gamma: float)` — (7.5.2)：(e^{−iα/2}cos(β/2), e^{iα/2}sin(β/2))e^{−iγ/2}（度）。
- `spin_vector(psi)` — Fig. 7.5.2：(⟨J_x⟩, ⟨J_y⟩, ⟨J_z⟩) = (Re ψ1*ψ2, Im ψ1*ψ2, (|ψ1|² − |ψ2|²)/2)。
- `h_to_omega(H)` — (7.5.5e,f)：ω0 = (H11 + H22)/2（書印 H12）、ω_x = 2Re H21、ω_y = 2Im H21、ω_z = H11 − H22；ω、θ、φ（度）。
- `evolve(H, psi0, t: float)` — 
- `crank_evolve(H, psi0, t: float)` — (7.5.7)：|ψ(t)⟩ = e^{−iω0 t}R[φ θ ωt]|ψ(0)⟩（R 是 RT.su2_darboux）。
- `osc_hamiltonian(A: float, B: float, C: float, D: float)` — (7.5.8)：[[A, B − iC], [B + iC, D]]。
- `jvars(x1, p1, x2, p2)` — (7.5.13)（更正 J_z 的減號）：J_x = x1x2 + p1p2、J_y = x1p2 − x2p1、J_z = (x1² − x2² + p1² − p2²)/2、J_0 = I/2。
- `hc_value(A, B, C, D, x1, p1, x2, p2)` — (7.5.10b) 的 H_c。
- `hc_check(n: int=5, seed: int=7)` — (7.5.14a) ＝ (7.5.10b) ＝ ⟨ψ|H|ψ⟩/2（隨機的 A…D 與相空間點；古典 H_c 是量子期望值的一半）。→ 最大誤差。
- `lissajous(A, B, C, D, psi0, ts)` — 解析解：ψ(t) = e^{−iHt}ψ0 → 陣列 (len(ts), 4)：x1, p1, x2, p2（x = Re ψ、p = Im ψ）。
- `lissajous_numeric(A, B, C, D, psi0, ts)` — (7.5.10a) 的 Hamilton 方程用 solve_ivp 積分（第二種算法）。
- `pauli_bases()` — (7.5.21)–(7.5.22)：C(σ_A,B,C) = σx、σy、σz（圓基底），L(σ) = U C(σ) U†（線基底）→ σz、σx、σy。
- `stokes_of(psi_xy)` — 線基底的態 → Stokes 向量 (S_A, S_B, S_C) = (⟨σz⟩, ⟨σx⟩, ⟨σy⟩)（(7.5.24)）。
- `state_circular(R: float, L: float, phi: float, Phi: float=0.0)` — (7.5.19)：(R e^{−iφ}|r⟩ + L e^{iφ}|l⟩)e^{−iΦ} → 線基底的兩分量（度）。
- `state_linear(X: float, Y: float, vt: float, theta: float=0.0)` — (7.5.17)：(X e^{−iϑ}|x⟩ + Y e^{iϑ}|y⟩)e^{−iθ}（度）。
- `stokes_circular(R: float, L: float, phi: float)` — (7.5.25) 左欄：I(cos 2ψ cos 2φ, cos 2ψ sin 2φ, sin 2ψ)，a = (R+L)/√2 = √I cos ψ、b = (R−L)/√2 = √I sin ψ。
- `stokes_linear(X: float, Y: float, vt: float)` — (7.5.25) 右欄：I(cos 2ν, sin 2ν cos 2ϑ, sin 2ν sin 2ϑ)，X = √I cos ν、Y = √I sin ν。
- `ellipse_field(psi_xy, Phis)` — (7.5.15)：E_x = Re⟨x|Ψ⟩e^{−iΦ}、E_y = Re⟨y|Ψ⟩e^{−iΦ}（Φ 是度；畫偏振橢圓用）→ (len, 2)。
- `ellipse_circular_formula(R: float, L: float, phi: float, Phis)` — (7.5.20a,b)：E_x = a cos Φ cos φ − b sin Φ sin φ、E_y = a cos Φ sin φ + b sin Φ cos φ。
- `ellipse_card()` — 本系列的橢圓：φ = 20°、ψ = 15°、I = 1 → R、L、a、b、Stokes、線基底的 ν、ϑ、X、Y、Euler 角 (7.5.26)、(7.5.27)。
- `faraday_check(C: float=0.3, A: float=1.0, t: float=2.0)` — (7.5.29)：A = D、B = 0、C ≠ 0 ⇒ ω 沿 C 軸，S 繞 C 轉 2Ct：橢圓的 ψ 不變、長軸 φ 轉 Ct。
- `birefringence_check(A: float=1.5, D: float=1.0, t: float=2.0)` — (7.5.30)：B = C = 0、A ≠ D ⇒ ω 沿 A 軸，S 繞 A 轉 (A − D)t：盒角 ν 不變、ϑ 變 (A − D)t/2。
- `beat(A, B, C, D)` — (7.5.31)–(7.5.32)：|ω| = √((A−D)² + 4B² + 4C²)（半拍頻 ＝ 兩本徵頻率差）、ω0 = (A+D)/2；本徵值 ω0 ± |ω|/2。
- `closure(NH: int, NL: int)` — (7.5.33)–(7.5.34)：ω_H/ω_L = N_H/N_L ⇒ ω0/Ω = (N_H + N_L)/(N_H − N_L)（Ω = |ω|/2）、復現時 ω0Υ = π(N_H + N_L)（玫瑰瓣數）、ωΥ = 2π。
- `closure_numeric(NH: int=2, NL: int=1, phi: float=75.0, theta: float=90.0)` — 數值：本徵頻率 ω_H = N_H、ω_L = N_L、曲柄方向 (φ, θ)（Fig. 7.5.10 的 75°、90°）的 Hamilton 量，積分到 Υ = 2π/|ω_L| 回到原點、Υ/2 不回。
- `anharmonic_fixed_points(Omega: float=1.0, ax: float=2.0, I: float=1.0)` — (7.5.39a)–(7.5.40)：H = (I/2)Ω cos β + a_x(I²/4)cos²α sin²β（減去 J0ω0）。α = 0 上 dH/dβ = 0 ⇒ β = 0、π、arccos(Ω/(a_x I))。
- `osc_re(n, omega=(2.0, 0.0, 0.0), ax: float=0.0, I: float=1.0)` — 準自旋 RE 曲面（Fig. 7.5.11–7.5.13）：H = (I/4)(ω_A n_A + ω_B n_B + ω_C n_C) + a_x(I²/4)n_B²（n = (n_A, n_B, n_C)，畫圖時 A→x、B→y、C→z）。
- `local_mode_levels(j=5, Omega: float=1.0, ax: float=0.5)` — 量子版：H = Ω J_A + a_x J_B²（自旋 j = I/2；(7.5.35)–(7.5.38)）的本徵值（由高到低）；a_x I ≫ Ω 時最高的能階成對（局域模雙重態）。
- `h2p_integrals(R: float, Z: float=1.0)` — (7.6.21b)–(7.6.23)（原子單位，更正版）：S = (1 + ZR + Z²R²/3)e^{−ZR}、A = (a|1/r_b|a) = 1/R − (1/R + Z)e^{−2ZR}、
- `h2p_quadrature(R: float, book: bool=False)` — 球體座標 (μ, ν) 的數值積分（(7.6.21a)：d³x = (R³/8)(μ² − ν²)dμ dν dφ）。book=True 用 (7.6.22) 照印的被積函數
- `h2p_V(R: float)` — (7.6.24)：V^± − ε_1s = (1/R)[(1+R)e^{−2R} ± (1 − 2R²/3)e^{−R}]/[1 ± (R²/3 + R + 1)e^{−R}]。
- `h2p_V_generalized(R: float)` — 第二種算法：廣義本徵值問題 (7.6.10b) det|H − ES| = 0（h = ε − A、s = εS − B，ε = −½）＋ 1/R，再減 ε。
- `h2p_matrix_check(R: float=2.0)` — (7.6.12)–(7.6.13)：S⁻¹H 的元素 (h − Ss)/(1−S²)、(s − Sh)/(1−S²)（更正：左因子是 [[1, −S], [−S, 1]]）；照印的 [[1, S], [S, 1]] 不對。
- `h2p_min()` — V⁺(R) − ε_1s 的極小（LCAO）：R = 2.4928 a.u.、−0.0648 a.u.（書：≈ 2.5、−0.065；精確解 2.00、−0.1026）。
- `two_center(f1, f2, R: float, L: int=40, nmu: int=300)` — ∫∫ρ1(1)ρ2(2)/r12（兩個軸對稱電荷，原點在核間中點、核 a 在 +z）：ρ_i = Σ_l ρ_il(r)P_l(cos θ)，
- `h2_integrals(R: float, book: bool=False)` — (7.6.37) 的七個積分（原子單位，Z = 1）：A、B 同 H₂⁺；C = 5/8；D（(7.6.32a)，更正 R³/6；book=True 照印 R³/3）；
- `h2_integrals_numeric(R: float)` — 第二種算法：C、D、E、F 用 two_center（多極展開的數值積分）。
- `hl_energy(R: float, book: bool=False, triplet: bool=False)` — (7.6.30b)／(7.6.31b) 減 2ε_1s 再加 1/R：[−2A + D ∓ 2BS ± E]/(1 ± S²) + 1/R。
- `hl_min(book: bool=False)` — Heitler–London ¹Σg 的極小：R = 1.6425、−0.1160 a.u.（書 1.6、−0.115）；照印 R³/3：1.6220、−0.1275。
- `h2_generalized(R: float)` — 
- `vb_matrix(R: float, book: bool=False)` — (7.6.40)（非 Hermite；列＝行 ¹Σg ion、¹Σg cov、¹Σu ion、³Σu cov）；book=True 用照印的對角分母 (1 − S)²。
- `mo_matrix(R: float, book: bool=False)` — (7.6.47)（列＝行 ¹Σg(σg)²、¹Σg(σu)²、¹Σu σgσu、³Σu σgσu）；book=True 用照印的非對角分母 (1 − S)²（應 1 − S²）。
- `mo_min()` — (σg)² 單一組態（MO）的極小：M[0,0] + 1/R + 1。
- `ci_min()` — 兩個 ¹Σg 組態交互作用（＝ 1s 基底的完整 CI）的極小：最低廣義本徵值 + 1/R + 1。
- `limit_check(R: float=1.4)` — (7.6.48)–(7.6.49)：只留 C、G 時 MO 與 VB 的 ¹Σg 子矩陣本徵值都是 0 與 (1+S²)(C+G)/(1−S²)²（更正；書印 (1+S²)²）。
- `fig763_levels(s: float, R: float=1.4)` — Fig. 7.6.3 的數值版（本系列）：單電子積分 A、B 乘 s、兩電子積分 C D E F G 乘 (1 − s)；4×4 廣義本徵值減 2ε。
- `hybrid_angle(name: str)` — 等價混成的鍵角：s 成分 λ² = 1/(n+1)（sp^n），cos θ = −λ²/(1 − λ²)。sp 180°、sp² 120°、sp³ 109.4712°。
- `sp3_vectors_angle()` — 第二種算法：(7.6.53) 的 C1、C2 的 p 部分 (1,1,1)、(1,−1,−1) 的夾角，且 ⟨C_i|C_j⟩ = δ。
- `xy2_hybrids(two_phi: float, book_sign: bool=False)` — (7.6.54)–(7.6.56)：X1, X2 = λs + a cos φ p_x ± a sin φ p_y、X3 = λ's − a'p_x；a² = 1/(1 − cos 2φ)、λ² = cos 2φ/(cos 2φ − 1)、
- `xy2_config(two_phi: float)` — (7.6.60)–(7.6.61)：x1x2x3²p_z² = s^{2/(1−cos 2φ)} p^{(4−6cos 2φ)/(1−cos 2φ)}（指數由 (7.6.55)–(7.6.56) 加總 ＝ 公式）。
- `huckel_ring(n: int, H: float=0.0, Sx: float=1.0)` — 
- `huckel_chain(n: int, H: float=0.0, Sx: float=1.0)` — 
- `benzene()` — Hückel 苯：ε_k = H − 2S cos(2πk/6) → H − 2S、H − S(2)、H + S(2)、H + 2S；6 個 π 電子 6H − 8S（書印 H − 8S），局域 6H − 6S，共軛 2S。
- `butadiene()` — 丁二烯：C10 環中間四個能階 H − 2S cos(kπ/5)（k = 1…4）＝ 4 原子鏈；4 個電子 4H − 2√5 S，局域 4H − 4S，共軛 (2√5 − 4)S = 0.4721S（書印 0.047）。
- `octa_sigma()` — (7.6.62)–(7.6.63)：Frobenius（SO.frobenius）：0₄↑O、A'↑O_h（C4v）、E↑O_h。
- `ligand_states()` — (7.6.65)：六個 σ 配位基 |1⟩…|6⟩（+z, −z, +x, −x, +y, −y）用對稱化的 |A1⟩、|E,1⟩、|E,2⟩、|T1,x⟩、|T1,y⟩、|T1,z⟩ 展開；
- `card_values()` — plan_ch07.md §6 每張卡上的數字與導讀第 7 章的數字（字串；小數照卡上位數）。
- `summary()` — 
- `check()` — 每個上卡片／講義的數字用兩種以上獨立算法核對（約 20 秒）。

## `combkit.sym_dyn`

sym_dyn.py —— Harter《Principles of Symmetry, Dynamics, and Spectroscopy》（Wiley 1993）第 8 章

常數：`PI`、`LINE_CARD`、`LAGR_CARD`、`FALL`、`FIG816_LEVELS`、`NBASIS`、`COH_CARD`、`ROTOR`、`QE`、`ME`、`HBAR`、`EPS0`、`CLIGHT`、`A0`、`EH`、`TAU_AU`、`TL_CARD`、`FIG853`、`FIG854_DELTAS`、`BLOCH_CARD`、`ADIAB`、`JC_CARD`、`RECAP`、`CARD_EXPECTED`

- `legendre_numeric(f, Xs, xs)` — (8.1.2c)：Y(X) = max_x [xX − f(x)]（凸的 f；xs 是細格點）。
- `line_family(f, xjs)` — Fig. 8.1.2：每點 (x_j, y_j) 生成直線 Y = x_j X − y_j → [(斜率, 截距)]。
- `line_envelope(f, fp, xjs)` — (8.1.2a,b)：切點 X_j = f'(x_j)、Y_j = x_j X_j − f(x_j)（f(x) = x²/2 時 X = x）。
- `circle_envelope(f, fp, R: float, xs)` — 一般接觸轉換 S(x,y:X,Y) = (X−x)² + (Y−y)² = R²（每點生成半徑 R 的圓）的包絡＝平行曲線（取上側）。
- `lagrange_card()` — 
- `fall_v0()` — 
- `fall_state(theta_deg: float, t, v0=None)` — 從原點以仰角 θ（度）、速率 v0 射出：(x, y, ẋ, ẏ)（(8.1.26)）。
- `SP_closed(r0, r1, T: float)` — (8.1.28)：S_P = m(Δx)²/2T + m(Δy)²/2T + (fT/2)(y1 + y0) − f²T³/24m。
- `SP_initial(v0vec, y0: float, T: float)` — (8.1.29)：S_P = mẋ0²T/2 + mẏ0²T/2 + fTy0 + fT²ẏ0 + f²T³/3m。
- `SP_numeric(theta_deg: float, T: float)` — 
- `SH_closed(theta_deg: float, T: float)` — (8.1.24)：s_x = mẋ0(x1 − x0)、s_y = (m²/3f)(ẏ1³ − ẏ0³)。
- `SH_numeric(theta_deg: float, T: float)` — ∫ p·dr = ∫ m v² dt。
- `trajectory(theta_deg: float, n: int=60, tmax: float=8.0)` — 
- `caustic(x)` — 拋物線焦散（安全拋物線）y = ε/|F| − |F|x²/4ε = 32 − x²/128。
- `wavefront(Sval: float, thetas)` — S_H(0:r) = Sval 的點（Fig. 8.1.6(b)）：沿每條仰角 θ 的軌跡解 S_H(t) = Sval。→ (n, 2)。
- `orthogonality(Sval: float, thetas, h: float=0.0001)` — 波前切線（對仰角的中心差分）與動量的夾角餘弦的最大絕對值（(8.1.19)：p·dr = 0 ⇒ 0）。
- `fig816_curves(levels=FIG816_LEVELS, n: int=60, ymin: float=-8.0)` — 畫圖用：{S_H: [段…]}，每段是 (k, 2) 的波前折線（仰角 −90°…270° 取 n 個；y < ymin 的部分切掉，所以一個 level 可能有好幾段）。
- `fall_checks()` — (8.1.28) ＝ (8.1.29) ＝ ∫L dt；(8.1.24) ＝ ∫p·dr；∂S_P/∂T = −H、dS_P/dT = L、∂S_H/∂ε = T；書上 (8.1.27)、(8.1.30b)ₓ 的錯。
- `fall_card()` — 
- `semiclassical_check()` — ψ = ψ0 e^{iS/ħ} 代入 iħψ_t = −ħ²ψ_xx/2m + Vψ：(1/ψ)(…) = −S_t − S_x²/2m − V + iħS_xx/2m（(8.1.38)）；ħ → 0 得 HJ (8.1.17)。
- `wkb_ratio(n: int, x: float)` — ħ|dp/dx|/p²（(8.1.39)）：諧振子 p = √(2(n+½) − x²)（ħ = μ = ω = 1）。
- `huygens_card()` — Fig. 8.1.7 的數字版（自由空間 S_H = p|r|、p = 1）：r_10 = (10, 0)、r_20 = (20, 0)；r'_10 在 10 號圓上偏 θ 使 |r'_10 − r_20| = 20。
- `ladder(N: int=NBASIS)` — 截斷的 a：a[n−1, n] = √n（(8.2.4b)）。
- `xp_ops(N: int=NBASIS)` — 
- `disp_D(x0: float, N: int=NBASIS)` — (8.2.8)：D(x0) = e^{−ix0 p}。
- `boost_B(p0: float, N: int=NBASIS)` — (8.2.10)：B(p0) = e^{ip0 x}。
- `Q_op(x0: float, p0: float, N: int=NBASIS)` — (8.2.11)：Q = e^{i(p0 x − x0 p)}。
- `alpha_of(x0: float, p0: float)` — (8.2.15b)：α = (x0 + ip0)/√2。
- `bch_check(x0: float=1.3, p0: float=-0.7, N: int=NBASIS, k: int=25)` — (8.2.12)–(8.2.15)：Q ＝ e^{−ix0p0/2}BD ＝ e^{ix0p0/2}DB ＝ e^{αa† − α*a} ＝ e^{−|α|²/2}e^{αa†}e^{−α*a}（比左上 k×k，避開截斷邊緣）；
- `coherent_cn(alpha: complex, nmax: int)` — (8.3.1b)：c_n = e^{−|α|²/2} αⁿ/√n!。
- `coherent_numeric(x0: float, p0: float, N: int=NBASIS)` — 
- `coherent_stats(alpha: complex, N: int=NBASIS)` — 
- `ho_eigfun(n: int, x)` — (8.2.7)：ψ_n(x)（μ = ω = ħ = 1），用穩定的遞迴 ψ_{k+1} = √(2/(k+1)) x ψ_k − √(k/(k+1)) ψ_{k−1}。
- `packet_moments(t: float, x0: float, p0: float=0.0)` — (8.2.22)：x_t = x0 cos t + p0 sin t、p_t = p0 cos t − x0 sin t。
- `packet_closed(x, t: float, x0: float, p0: float=0.0, sign: int=1)` — (8.2.28)：χ = e^{ix_tp_t/2 − it/2} N0 e^{−(x−x_t)²/2 + i·sign·p_t(x−x_t)}（sign = −1 是書上 (8.3.3) 的號）。
- `packet_sum(x, t: float, x0: float, p0: float=0.0, nmax: int=60)` — (8.3.1a)：Σ c_n ψ_n(x) e^{−i(n+½)t}。
- `packet_split_operator(t: float, x0: float, p0: float=0.0, L: float=24.0, n: int=1024, steps: int=400)` — FFT 分裂算子數值演化（獨立方法）：從 χ(x, 0) 出發 → (x, χ(x, t))。
- `packet_uncertainty(t: float, x0: float, p0: float=0.0)` — 數值 ΔxΔp（在 x 格點上直接積分）＝ ½。
- `energies(alpha: complex)` — (8.2.25)–(8.2.26)：E_c = |α|²、E_q = E_c + ½（書印 E_0 + ħω/2）。
- `SH_ho(t: float, x0: float, p0: float=0.0)` — (8.2.31)：∫p_t dx_t = (x_tp_t − x0p0)/2 + E_c t。
- `SH_ho_numeric(t: float, x0: float, p0: float=0.0)` — 
- `coh_x0()` — 
- `snapshot_sum(x, x0: float, m: int, N: int, sign: int=1)` — (8.3.3)–(8.3.4)：(1/N) Σ_p χ(x, t_p) e^{i(m+½)t_p}，t_p = 2πp/N（sign = −1 用書上 (8.3.3) 的 −ip_t 號）。
- `snapshot_error(x0: float, m: int, N: int, sign: int=1)` — L2 相對誤差 ‖Σ − c_mψ_m‖/‖c_mψ_m‖（格點積分）與 (8.3.8) 的預測 √(Σ_k c²_{m+kN})/c_m、最大誤差／峰值。
- `ac_ho(t, alpha: complex)` — ⟨α|e^{−iHt}|α⟩ = e^{−it/2} exp(|α|²(e^{−it} − 1))。
- `ac_ho_sum(t, alpha: complex, nmax: int=60)` — 
- `ftac(ts, ac, Es)` — (8.3.15)：(1/2T)∫_{−T}^{T} e^{iEt} AC(t) dt，AC(−t) = AC(t)*；ts 從 0 到 T 等間隔（梯形）。
- `ho_ftac_card(T: float=20 * PI)` — 
- `ho_maslov(T: float=20 * PI)` — 半古典 AC：|MU(t)⟩ = 平移的 Gauss（(8.2.28) 的大括號）× e^{iS_p}、S_p = ∫(p ẋ − E_c)dt ⇒ AC_sc = AC·e^{it/2}，
- `rotor_H(J: int | None=None)` — 
- `rotor_packet0()` — (8.3.24)：R(0, β0, 0)|J J⟩（RT.wigner_D 的第一行，β0 = −30°）。
- `rotor_exact()` — K = 8 叢的兩個量子能量、初始波包 ⟨H⟩、J² 約定的古典能量（書 E_classical = 50.000）、精確 AC 的 FTAC 峰（叢的加權中心）。
- `rotor_localized(K: int=8)` — (8.3.32)：K = 8 叢兩個本徵態中 ⟨J_z⟩ 最大的組合（局域在 +z 的 C 軸）在 K' = 10, 8, …, 0 的分量。
- `rotor_sc(T: float=40.0, nt: int=4001)` — 自旋相干態的時間相依變分（TDVP）半古典傳播（(8.3.25)–(8.3.30) 的做法）：
- `rotor_ebk(K: int=8, Jeff: float | None=None)` — EBK（轉動型軌道沒有轉折點，α = 0）：(1/2π)∮ J_z dφ = K，|J| = J + ½；E(n) = |J|²(A n_x² + B n_y² + C n_z²)。
- `gauge_check()` — 一維偶極近似：ψ^α = e^{iqA(t)x/ħ}ψ^β；若 iħψ^β_t = −ħ²ψ^β_xx/2μ + Vψ^β − qE xψ^β（E = −dA/dt，(8.4.15)），
- `hamiltonian_check()` — (8.4.4)–(8.4.5)：L = μv²/2 − qΦ + q v·A ⇒ p = μv + qA、H = v·p − L = (p − qA)²/2μ + qΦ ＝ (8.4.5c) 的展開。
- `boost_shift(E0: float=1000000.0, omega: float=1e+16, q: float=1.6e-19, mu: float=9.1e-31)` — (8.4.22)：E 座標相對 A 座標的古典平移振幅 qE0/μω²（書上的數：1.758e−15 m，書寫約 2e−15；q 印成 1.6e19）。
- `ap_er_ratio(w_nb: float, w: float)` — (8.4.51) 對 (8.4.35a)：天真的 A·p 矩陣元與 E·r 矩陣元的大小比 = ω_NB/ω（只在共振時相等）。
- `S_amp(Delta, tau)` — (8.4.38a)：∫_0^τ e^{iΔt}dt = (2/Δ)e^{iτΔ/2} sin(τΔ/2)（Δ = 0 時 τ）。
- `S2(Delta, tau)` — 
- `spectral_card(tau: float=4.0)` — |S|² 的峰 τ²（(8.4.41)）、零點 ±2π/τ（(8.4.42)）、面積 2πτ（(8.4.40)）、第一旁帶（u = Δτ/2 解 tan u = u）。
- `first_order_check()` — 弱驅動兩能階（ω_NB = 1、ω = 0.9、E·r 的實餘弦）：數值 |c_N(t)|² ＝ (8.4.37) 兩項（c ≈ (q r E0/2ħ)·i·[e^{iφ}S(Δ⁻) + e^{−iφ}S(Δ⁺)]）；
- `golden_rule_check(V: float=0.001, dD: float=0.01, t: float=30.0)` — 準連續帶（Δ_k = k·dΔ）：P(t) = Σ|V|²|S(Δ_k, t)|² ≈ 2π|V|²t/dΔ（ρ = 1/dΔ）→ 回傳比值。
- `ho_strengths(N: int=30)` — (8.4.47b)：f_{n0} = 2ω_{n0}|x_{n0}|²（μ = ħ = ω = 1）＝ δ_{n1}（(8.4.48)）。
- `h_fn(n: int)` — 氫 1s → np 的振子強度 f_n = 2⁸n⁵(n−1)^{2n−4}/3(n+1)^{2n+4}。
- `h_strengths(nmax: int=20000)` — 
- `h_box_strengths(Rmax: float=80.0, n: int=8000)` — 徑向方程 −½u'' + [l(l+1)/2r² − 1/r]u = Eu 的有限差分（盒 Rmax）：1s → 所有 l = 1 態，f = (2/3)ΔE|∫u_1s r u_p dr|²。
- `classical_factor_check()` — §8.4B(b) 的古典振子：|e^{−ia} − e^{−ib}|² = 4 sin²((a−b)/2) ⇒ |x|² 的係數是 4|(q/μ)E0|²（書印 |4(q/μ)E0|²，大 4 倍）。
- `crank(t, r: float, Om: float, eps: float)` — (8.5.6)：ω = (r cos Ωt, r sin Ωt, ε)。
- `h_lab(t: float, r: float, Om: float, eps: float, rwa: bool=True)` — (8.5.5)（rwa = True）或 (8.5.4a)（實的餘弦曲柄）。
- `evolve_lab(ts, r: float, Om: float, eps: float, psi0=(1, 0), rwa: bool=True)` — 
- `spin_precession(ts, r: float, Om: float, eps: float, S0=(0, 0, 0.5))` — dS/dt = ω(t) × S（數值）。
- `rotating_check(r: float=0.2, Om: float=0.9, eps: float=1.0, t: float=7.3)` — (8.5.11)：轉動座標的 H 常數；(8.5.13a) 的曲柄 (r, 0, Δ)；(8.5.15a) ＝ 數值；SC.h_to_omega 給 (8.5.6)。
- `rabi(Delta, r: float, t)` — (8.5.17)：|c2|² = r²/(Δ² + r²) sin²(√(Δ² + r²) t/2)。
- `rabi_numeric(Delta: float, r: float, ts, eps: float=1.0)` — 
- `rabi_card()` — 
- `floquet_population(Om: float, eps: float, r: float, nst: int=400)` — 全 Hamilton 量 (8.5.4a) 的一週期傳播子（中點、每步閉式指數）→ Floquet 模在一週期內 |1⟩ 布居的時間平均（兩模的較大者）。
- `bloch_siegert(eps: float=1.0, r: float=0.2)` — Floquet 共振（兩個 Floquet 模的時間平均布居都是 ½：|1⟩、|2⟩ 完全混合）→ Ω_res − ε（數值）；
- `bs_sign_check(r: float=0.2, Om: float=0.95, eps: float=1.0, t: float=0.4)` — (8.5.20)：轉動座標中全 H 的 H21 = ½(re^{−2iΩt} + r) ⇒ ω_y = 2Im H21 = −r sin 2Ωt（書 (8.5.21) 印 +）。
- `bloch_rhs(t, S, Delta, r, g1, g2, Sz0)` — (8.5.35a)（轉動座標、ω = (r, 0, Δ)）：dS/dt = ω × S − [γ2 S_x, γ2 S_y, γ1(S_z − S_z0)]。
- `bloch_steady(Delta, r, g1, g2, Sz0)` — 解析穩態：S_z = S_z0/(1 + r²γ2/γ1(γ2² + Δ²))、S_y = −rγ2S_z/(γ2² + Δ²)、S_x = −ΔS_y/γ2。
- `bloch_numeric(Delta, r, g1, g2, Sz0, T: float=600.0)` — 
- `thermal_sz(beta_eps: float)` — ρ = e^{−βH}/Z、H = (ε/2)σ_z（|1⟩ 在上）：⟨S_z⟩ = ½Tr(ρσ_z) = −½ tanh(βε/2)（書 (8.5.36) 後的式子把下能階叫 1：+½ tanh）。
- `dressed(Delta: float, r: float)` — (8.5.39)–(8.5.44)：θ = atan2(r, Δ)、R_D 對角化 H^{R'} 成 diag(ω/2, −ω/2)；|1⟩^D = (cos θ/2, sin θ/2) 的本徵值是 +ω/2。
- `ac_stark(Om, eps: float, r: float)` — (8.5.45)：上 ε + δ/2、下 Ω − δ/2，δ = √(Δ² + r²) − Δ、Δ = ε − Ω（＝ [[ε, r/2], [r/2, Ω]] 的本徵值）。
- `ac_stark_card()` — 
- `circle_geometry(Delta: float, r: float)` — Fig. 8.5.4：δ = ω − Δ、δ' = ω + Δ（δδ' = r²）、δ² + r² = 2ωδ（(8.5.46b)）、tan(θ/2) = δ/r、|1⟩^D 振幅 r/√(2δω)、δ/√(2δω)。
- `adiabatic(r: float=0.5, D0: float=20.0, T: float=400.0)` — 轉動座標 H = Δ(t)σ_z/2 + rσ_x/2，Δ 從 +D0 線性掃到 −D0：數值反轉 ＝ 1 − e^{−πr²/2v}（Landau–Zener，v = 2D0/T）。
- `photon_elements(n: int, N: int=40)` — 
- `mode_energy_check()` — (8.6.3)：⟨ε0E²/2 + B²/2μ0⟩ = 2ε0ω²|a|²（E0 = 2|a|ω、B0 = 2|a|k、k² = ω²ε0μ0）；照印的磁場項 4|a|²/2μ0 少 k²（因次不對）。
- `angular_sum()` — ∫dΩ_k Σ_α |e_α·r̂|² = ∫dΩ (1 − cos²θ) = 8π/3（Σ_α|e_α·r|² = |r|² − |k̂·r|²）。
- `angular_sum_mc(n: int=200000, seed: int=3)` — 同上，用隨機 k̂ 與兩個正交偏振向量直接相加（獨立方法）。
- `einstein_A(omega: float, r2: float, q: float=QE)` — (8.6.32b)（SI）：A = 4ω³q²|r|²/(3ħc³·4πε0)。
- `einstein_A_gauss(omega: float, r2_cm2: float)` — Gauss 單位：A = 4ω³e²|r|²/3ħc³（e = 4.80320e−10 esu、ħ 與 c 用 cgs）。
- `h2p_A()` — 氫 2p → 1s：|⟨1s|z|2p0⟩|² = 2¹⁵/3¹⁰ a0²（閉式 ＝ 徑向數值積分 × 角因子 1/3）、ω = (3/8)E_h/ħ。
- `golden_A_numeric(t_au: float=4000.0)` — (8.6.28)：P(t) = Σ_α∫dΩ∫dω ρ(ω)|⟨H_I⟩|²|S|²/ħ²（原子單位，偶極沿 z）→ P/t ＝ A（t 大時）。
- `number_vs_coherent(n: int=5, N: int=60)` — §8.6B(c)–(d)：數態 ⟨n|a|n⟩ = 0（「無能」）、⟨n|x²|n⟩ = n + ½；相干態 ⟨α|a|α⟩ = α（(8.6.35)）。
- `jc_matrix(Nmax: int, Om: float, eps: float, g: float, book_phase: bool=False)` — H'_JCM（(8.7.10) 的實版本；book_phase = True 用 (8.7.5) 的 i(g/2)(a†σ− − aσ+)）；基底序號 2n + s（s = 0 ↓、1 ↑）。
- `jc_block(N: int, Om: float, eps: float, g: float)` — (8.7.10)：{|N−1⟩|↑⟩, |N⟩|↓⟩}：[[(N−1)Ω + ε, g√N/2], [g√N/2, NΩ]]。
- `jc_block_eig(N: int, Om: float, eps: float, g: float)` — 
- `jc_levels(Nmax: int, Om: float, eps: float, g: float)` — 完整截斷矩陣的數值本徵值 ＝ 各 2×2 塊公式（＋基態 0）；book_phase 的 i 不改本徵值。
- `jc_splitting(N: int, g: float, Om: float=1.0)` — 共振（Δ = 0）時第 N 塊的分裂 g√N（數值 2×2 對角化）。
- `mollow(Om: float, Delta: float, r: float)` — (8.7.11)、(8.7.13)：Ω_F = Ω + ω、Ω_3 = Ω − ω（ω = √(Δ² + r²)）；遠離共振 Ω_F → ε = Ω + Δ、Ω_3 → 2Ω − ε；照印 CSRS 的 −δ/2 給 Ω − Δ。
- `mollow_jc(N: int=100, g: float=0.04)` — JC 本身（r = g√N 隨 N 變）：螢光 ＝ 第 N 塊上能階 − 第 N−1 塊下能階、CSRS ＝ 第 N 塊下能階 − 第 N−1 塊上能階（用 (8.7.10) 的 NΩ1 + … 形式）。
- `jc_ladder(Delta: float, g: float=0.1, Nmax: int=3, Om: float=1.0)` — Fig. 8.7.1：[(N, 下穿衣能量, 上穿衣能量, 裸 |N⟩|↓⟩ 能量, 裸 |N−1⟩|↑⟩ 能量)]（N = 1…Nmax；N = 0 是基態 0）。
- `recap_check()` — 回顧表裡能便宜重算的數：第 1 章 [[4,1],[3,2]] 的本徵值、第 5 章 (50,60,70) 的 Darboux 角、第 7 章 21 cm 的 a、第 2 章拍的時間、第 8 章 c5 與 A。
- `card_values()` — plan_ch08 §6 每張卡上的數字與導讀第 8 章的數字（字串；小數照卡上位數）。
- `summary()` — 
- `check()` — 每個上卡片／講義的數字用兩種以上獨立算法核對（約 20 秒）。

## `combkit.sym_mat`

sym_mat.py —— Harter《Principles of Symmetry, Dynamics, and Spectroscopy》（Wiley 1993）第 1 章

常數：`I`、`EPS`、`LAM`、`HBAR`、`PASS_ANGLES`、`E11`、`E22`、`SERIES`、`SX`、`SY`、`SZ`、`BEAT_AB`、`MB`、`NB`、`DEG4`、`JORDAN`、`RIGHT_VEC`、`LEFT_VEC`、`S_EX`、`OSC`、`DELTA_SIGMAS`、`P121`、`P122`、`P124`、`P125_DATA`、`P126_M`、`P126_N`、`P127_H`、`P127_A`、`P127_U`、`SUMMARY_EXPECT`

- `to_np(M)` — sympy 矩陣 → numpy complex 陣列。
- `dag(M)` — 轉置共軛 M†（(1.1.7)）；sympy 或 numpy 都可以。
- `is_unitary(M, tol: float=1e-12)` — (1.1.8c)：M†M = 1 = MM†。
- `U(theta)` — (1.1.3)：U(θ) = [[cos θ/2, −i sin θ/2], [−i sin θ/2, cos θ/2]]，θ 以度計（精確）。U(a)U(b) = U(a+b)。
- `U_num(theta: float)` — 
- `T(beta, alpha)` — T(β←α)_{ij} = ⟨i_β|j_α⟩：從角度 α 的分析器基底換到角度 β 的（書上 T(b'←b) = U(θ)，θ = α_b − α_b'）。
- `T_real(theta)` — 實的特例（正交矩陣，(1.1.10)）：[[cos θ/2, −sin θ/2], [sin θ/2, cos θ/2]]（繞另一個軸轉；通過率相同）。
- `pass_fraction(theta)` — |⟨1'|1⟩|² = cos²(θ/2)（精確）。
- `analyzer_chain(stages, start=(0, 1))` — 一串分析器。start = (角度, 通道)：入射束全在該分析器的態 |通道⟩。stages = [(角度, mode), …]，最後一個是計數用的分析器。
- `axiom4(theta_in, theta_mid, theta_out, k: int=1)` — Axiom 4：⟨k''|1'⟩ = Σ_j ⟨k''|j⟩⟨j|1'⟩。回傳 (|Σ 振幅|², Σ|振幅|²) = (相干, 不相干)；兩者之差＝干涉項。
- `series_table()` — 0° 的 |1⟩ 進 90° 分析器、再進 180° 分析器：四種情形的 (p1, p2)。
- `problem_111(theta=60)` — 習題 1.1.1：先分成 right/left（90°）、再合併、最後 up/dn（0°）計數；stopper 擋 2''。回傳 {入射態: (無 stopper, 有 stopper)}。
- `problem_111_closed(theta)` — 
- `zeno(n: int)` — 習題 1.1.2：n 個分析器依次轉 (k/n)·90°，每個只留通道 1：最後是 right 的比例 cos^{2n}(π/4n)（n → ∞ 趨於 1）。
- `analyzer_chain_num(stages, start=(0.0, 1))` — analyzer_chain 的浮點版（numpy，角度可為任意浮點；給場景的動畫用）。
- `zeno_chain(n: int)` — 
- `basis(k: int, n: int=2)` — 
- `elementary(i: int, j: int, n: int=2)` — (1.1.21) e_ij = |i⟩⟨j|。
- `ket_primed(theta, j: int=1)` — (1.1.13)：|j⟩ 在 θ 轉過的（primed）基底下的分量 = U(θ) 的第 j 行；j = 1：(cos θ/2, −i sin θ/2)。
- `change_basis(H, Tm)` — (1.1.23c) H' = T H T†。
- `outer(psi, phi)` — (1.1.22) |Ψ⟩⟨Φ| 的矩陣 = Ψ ⊗ Φ†。
- `H2(A=3, B=1)` — 
- `populations(t: float, A: float=3, B: float=1)` — |Ψ(0)⟩ = |1⟩：P₁(t) = cos²(Bt/ħ)、P₂ = sin²(Bt/ħ)（閉式）。
- `psi_t(t: float, A: float=3, B: float=1, psi0=(1, 0))` — e^{−iHt/ħ} 用投影算符：e^{−i(A+B)t}P₊ + e^{−i(A−B)t}P₋，P± = (1 ± σx)/2（(1.2.2)：本徵態只轉相位）。
- `populations_numeric(ts, A: float=3, B: float=1)` — 數值積分 (1.1.17) iħ dΨ/dt = HΨ（solve_ivp，實部虛部分開）。回傳 (P₁ 陣列, P₂ 陣列)。
- `secular(M)` — 久期多項式（首一）S(ε) = det(ε1 − M)；MB：ε² − 6ε + 5。
- `eigen_mult(M)` — {本徵值: 重數}（由久期多項式的根）。
- `distinct_eigs(M)` — 
- `hc_factors(M)` — (1.2.9) 未歸一化的 𝔭_j = Π_{l≠j}(M − ε_l 1)（相異本徵值）；MB：𝔭₁ = [[−1, 1], [3, −3]]、𝔭₅ = [[3, 1], [3, 1]]。
- `projectors(M)` — (1.2.12)/(1.2.15) 𝒫_j = Π_{l≠j}(M − ε_l)/Π_{l≠j}(ε_j − ε_l)（對可對角化的矩陣；重根時就是用最小方程）。
- `minimal_poly(M)` — 最小方程（MEq）：每個本徵值的冪次＝使 nullity((M − ε)^k) 等於代數重數的最小 k。
- `poly_at(poly: sp.Poly, M)` — 把多項式的 ε 換成矩陣（常數項乘 1）——Hamilton–Cayley (1.2.6)。
- `mat_func(M, f)` — 譜分解 f(M) = Σ f(ε_j) 𝒫_j（f 吃 sympy 數）。
- `eig_book(M)` — (1.2.13)：從 𝒫_j 取第一個非零對角元 N_j 所在的列與行，bra = 列/√N_j、ket = 行/√N_j。回傳 {ε: (bra 1×n, ket n×1)}。
- `adj_vectors(M, e)` — (1.2.25)：adj(M − ε_j 1) 的行是 ket、列是 bra 本徵向量；一般 adj(ε_j 1 − M) = 𝔭_j。
- `joint_projectors(A, B)` — (1.2.24)：對易的 A、B：𝒫^{α,β} = 𝒫_α(A)𝒫_β(B)，只回傳非零的 {(α, β): 矩陣}。
- `lagrange_basis(xs, x)` — Lagrange 內插的係數 ℓ_j(x) = Π_{k≠j}(x − x_k)/(x_j − x_k)（(1.2.12) 的「數」版本）。
- `ellipse_points(M, n: int=60)` — 單位圓經 M 變成的橢圓（n 點，2×n 實陣列）。
- `singular_values(M)` — 
- `iterate_angles(M, v=(1, 0), k: int=4)` — M^m v 的方向角（度），m = 0..k：MB、v = (1,0)：0、36.87、43.45、44.69、44.94 → 45°（ε = 5 的方向）。
- `angle_of(v)` — 
- `flux_in_out(S, A_in)` — (1.3.2)：Σ|A^I|² 與 Σ|A^o|²（A^o = S A^I）。
- `rho_pure(psi)` — (1.3.6) ρ = |Ψ⟩⟨Ψ|。
- `purity(rho)` — tr ρ²：純態 1、混合態 < 1。
- `force_matrix(k1, k2, k12)` — (1.4.2) 力矩陣 𝓕（F = −𝓕χ）。
- `mass_matrix(m1, m2)` — (1.4.3) 質量矩陣 m。
- `accel_matrix(m1, m2, k1, k2, k12)` — (1.4.4) 加速度矩陣 a = m⁻¹𝓕（χ̈ = −aχ；書上內文寫 a = −m⁻¹𝓕 是筆誤）。
- `omega2(case: str='equal')` — a 的本徵值 ω²（由小到大，精確）。
- `omega2_generalized(case: str='equal')` — 廣義本徵問題 (1.4.8b)–(1.4.13)：𝓕e = ω² m e，scipy.linalg.eigh(F, m) → (ω², E)，E 的行 m-歸一化（EᵀmE = 1）。
- `osc_analytic(t, case: str='beat', x0=(1.0, 0.0), v0=(0.0, 0.0))` — 用簡正模解 χ(t)：q_j = ⟨e_j|m|x⟩（(1.4.19b)），每個模態以 ω_j 振盪。t 可為陣列；回傳 2×len(t)。
- `osc_numeric(ts, case: str='beat', x0=(1.0, 0.0), v0=(0.0, 0.0))` — 直接數值積分 χ̈ = −aχ（solve_ivp）。
- `osc_energy(x, v, case: str='beat')` — H = T + V = ½⟨ẋ|m|ẋ⟩ + ½⟨x|𝓕|x⟩（(1.4.16)、(1.4.19)）。
- `beat_times(case: str='beat')` — (能量全部到 m₂ 的時間 π/(ω₂ − ω₁), 拍的週期 2π/(ω₂ − ω₁))。
- `modes_symbolic()` — 書上的一般例子：m₁、m₂、k₁、k₂、k₁₂ 符號。回傳 (a 矩陣, [ω²₋, ω²₊])。
- `spring_force_matrix(springs, n: int)` — Fig. 1.4.2 的「目視」規則：⟨i|F|j⟩ = Σ_彈簧 k·c_i·c_j（c_i = 彈簧方向在座標軸 i 上的投影，有正負）。
- `d1_matrix(N: int, L: float=2 * math.pi)` — 週期邊界的中央差分 d/dx（N×N）：反對稱 ⇒ 反 Hermitian；本徵向量是平面波，本徵值 i·sin(kh)/h。
- `d2_matrix(N: int, L: float=2 * math.pi)` — 
- `fourier_matrix(N: int)` — ⟨x_j|k⟩ = e^{2πijk/N}/√N（(1.5.6) 的離散版）：么正，Fourier 就是換基底。
- `d1_eigen(N: int, k: int=1, L: float=2 * math.pi)` — 
- `delta_gauss(x, s: float)` — δ 的高斯序列 δ_σ(x) = e^{−x²/2σ²}/(√(2π)σ)。
- `delta_integral(s: float)` — ∫δ_σ(x) cos x dx：(數值積分, 閉式 e^{−σ²/2}) → σ → 0 時趨於 cos 0 = 1（(1.5.3b)）。
- `delta_deriv_integrals(s: float)` — (1.5.10) 的符號：f = sin、x = 0。回傳 (∫dy f(y) ∂_y δ_σ(x − y), ∫dy f(y) ∂_x δ_σ(x − y))
- `adjoint_fd(mu, nu, lam, N: int=64, L: float=2 * math.pi)` — (1.5.7)、(1.5.12) 的有限差分版：M = diag(μ)D₂ + diag(ν)D₁ + diag(λ)；
- `resolvent(M, lam)` — (1.5.13) Q_λ(M) = (λ1 − M)⁻¹（精確）。
- `resolvent_adj(M)` — (1.5.16) Q_λ = adj(λ1 − M)/S(λ)：回傳 (adj(λ1 − M), S(λ))（λ 是符號 LAM）。
- `contour(M, center: complex, radius: float, f=None, n: int=64)` — (1.5.15)/(1.5.18) 數值圍道積分 (1/2πi)∮ f(λ)(λ1 − M)⁻¹ dλ，圓心 center、半徑 radius、n 點梯形法（對解析函數指數收斂）。
- `contour_PN(M, center: float, radius: float=0.5, n: int=64)` — (1.5.18)、(1.5.20)：(P_a, N_a) = ((1/2πi)∮dλ/(λ − M), (1/2πi)∮(λ − λ_a)dλ/(λ − M))。
- `inverse2(M, book: bool=False)` — 2×2 反矩陣；book=True 照書上左下分母印成 M₁₁M₂₂ − M₂₂M₂₁ 的寫法。
- `cramer(M, y)` — (B.10)：x_j = det(M 的第 j 行換成 y)/det M。
- `sqrt_all(M)` — 相異本徵值時的全部平方根 Σ ±√ε_j 𝒫_j（2ⁿ 個）。
- `secular_coeffs(M)` — 習題 1.2.3：S(ε) = εⁿ + a₁εⁿ⁻¹ + … + a_n。回傳三種算法：(多項式係數, (−1)^k e_k(本徵值), (−1)^k Σ k 階主子式)。
- `problem_125()` — 由本徵解倒推 M = Σ λ |v⟩⟨v|/⟨v|v⟩（Hermitian，向量互相正交）。
- `shift_matrix(n: int)` — 習題 1.2.8：截斷到 n 維的「升階移位」V = Σ|k+1⟩⟨k|（a† 的方向部分）。無限維時 V†V = 1 但 VV† = 1 − |0⟩⟨0|。
- `summary()` — 卡片與講義上的數字（字串）。
- `check()` — 

## `combkit.sym_nonabel`

sym_nonabel.py —— Harter《Principles of Symmetry, Dynamics, and Spectroscopy》（Wiley 1993）第 3 章

常數：`R_`、`I`、`SQ3`、`EPS3`、`C3V_NAMES`、`C3V_TEX`、`MIRROR_DEG`、`C3V`、`C3V_TABLE_BOOK`、`C3V_CLASS_ALG_BOOK`、`C3V_CHARS_BOOK`、`C3V_IRREP_NAMES`、`D3_AXIS_DEG`、`D3`、`D3_TO_C3V`、`INV3`、`D4_NAMES`、`D4_TEX`、`D4`、`D4_TABLE_BOOK`、`D4_CLASS_TEX`、`D4_CHARS_BOOK`、`D4_IRREP_NAMES`、`D4_2D`、`C4V`、`D4_TO_C4V`、`D6`、`D3_CHARS`、`C2_CHARS`、`D6_CHARS_BOOK`、`D6_IRREP_NAMES`、`SIGMA_H`、`D3H`、`D3D`、`D4H`、`D2`、`D2H`、`D3H_CHARS_BOOK`、`D3H_IRREP_NAMES`、`D3D_IRREP_NAMES`、`D2_CHARS_BOOK`、`D2_LABELS_BOOK`、`D2_LABELS`、`D2H_IRREP_NAMES`、`D4H_IRREP_NAMES`、`QUAT`、`D2D`、`D2D_TO_D4`、`BOB_START`、`C3V_CLASS_IDEMP_BOOK`、`T_CIRC`、`GROUP_VECTORS_BOOK`、`PEND3`、`SIX`、`SIX_ANGLES`、`SIX_MASS`、`ROTOR`、`NH3`、`NH3_NU`、`NH3_OMEGA_BOOK`、`C_LIGHT`、`M_H_BOOK`、`NH3_KJ`、`P341`

- `cosd(deg)` — 
- `sind(deg)` — 
- `rot2(deg)` — xy 平面逆時針轉 deg 度：[[cos, −sin], [sin, cos]]（(3.1.4) 的 ⟨R[2φ]⟩、(3.6.19)）。
- `refl2(deg)` — 對「與 x 軸夾 deg 度的直線」（3D：含 z 軸的 φz 面）反射：[[cos 2φ, sin 2φ], [sin 2φ, −cos 2φ]]（Fig. 3.1.4(b)）。
- `rot3(axis, deg)` — 繞 axis（不必歸一）轉 deg 度的 3×3 精確矩陣（Rodrigues）。
- `e2(deg)` — 平面單位向量 (cos, sin)（浮點）。
- `block3(M2)` — 2×2 → diag(M2, 1)（鉛直軸不動）。
- **class `FiniteGroup`** — 由矩陣（精確 sympy）定義的有限群。乘積 ab = 先 b 後 a（書上的約定，p. 152）。
  - `.from_generators(cls, gens: dict, tex: dict | None=None, label: str='', identity: str='1')` — 由生成元（精確矩陣）做封閉：元素名是最短的字（"r s" 寫成 "rs"，連續相同字母寫成冪 "r^2"；ab = 先 b）。
  - `.mul(*gs)` — g1·g2·…·gk（最右邊的最先作用）。
  - `.inv(g: str)` — 
  - `.conj(h: str, g: str)` — h g h⁻¹（(3.2.4)、Definition p. 159）。
  - `.order_of(g: str)` — 
  - `.table_rows(order=None)` — 乘法表（列 a、行 b、格子 ab）。
  - `.is_abelian()` — 
  - `.is_subgroup(H)` — 
  - `.subgroup_of(g: str)` — g 生成的循環子群 [1, g, g², …]（依冪次）。
  - `.cosets(H, side: str='left')` — 左陪集 gH（side="left"）或右陪集 Hg（"right"），依 names 順序找代表元。
  - `.double_cosets(H, K)` — 雙陪集 HgK（習題 3.1.1(e)(f)）。
  - `.is_normal(H)` — 
  - `.commutator_subgroup()` — 所有 a⁻¹b⁻¹ab 生成的子群（習題 3.5.4）。
  - `.classes()` — 共軛類（依 names 中第一次出現的順序；類內也依 names 順序）。
  - `.class_of(g: str)` — 
  - `.normalizer(g: str)` — N_g = 與 g 對易的元素（p. 160）；Lagrange：°c_g = °G / °N_g（(3.2.7)）。
  - `.class_sizes()` — 
  - `.struct()` — 結構常數 (3.2.11)：struct[i, j][k] = γ^k_{ij}，c_i c_j = Σ_k γ^k_{ij} c_k。
  - `.class_mul(x, y)` — 類代數裡兩個元素（係數向量）相乘。
  - `.class_matrix(i: int)` — 類代數的正則表示（習題 3.5.1）：(C_i)_{kj} = γ^k_{ij}。
  - `.class_alg_rows(symbols=None)` — 類代數表 (3.2.1b)、(3.6.1b)：rows[i][j] = c_i c_j（sympy 式，用 symbols 或 c_1..c_n）。
  - `.min_poly_class(i: int, x=sp.Symbol('c'))` — 類算子 c_i 的最小方程 (3.2.12)–(3.2.13)（首一 Poly）：由 c_i 的冪在類代數中第一次線性相依求得。
  - `.class_idempotents_of(i: int)` — c_i 的最小方程的每個根 λ → 冪等元 Π(c_i − λ')/(λ − λ')（(3.2.14)，類係數向量）。
  - `.class_idempotents()` — 全對易冪等元 ℙ^α（類係數向量）：逐一用各類算子的最小方程分裂、兩兩相乘（§3.2B；D₄ 要兩個方程，p. 191）。
  - `.char_table_class_algebra()` — (維度 ℓ 的列表, 特徵標表 Matrix[α, 類])：只用類代數（§3.5A）。
  - `.ga(d: dict)` — 
  - `.ga_mul(x: dict, y: dict)` — 
  - `.ga_add(*xs, coeffs=None)` — 
  - `.ga_scale(x: dict, c)` — 
  - `.ga_dag(x: dict)` — x† = Σ x_g* g⁻¹（么正表示）。
  - `.ga_eq(x: dict, y: dict)` — 
  - `.el(g: str)` — 
  - `.class_op(i: int)` — 類算子 c_i = 類中元素之和（(3.2.1a)）。
  - `.from_class_vec(v)` — 
  - `.central_idempotents()` — ℙ^α 寫成群代數元素（與 class_idempotents 同順序）。
  - `.regular(g: str)` — 正則表示 (3.4.3)：𝓡_{hf}(g) = δ_{g, h f⁻¹}（列 ⟨h|、行 |f⟩，依 names 順序）；g|f⟩ = |gf⟩。
  - `.regular_of(x: dict)` — 
  - `.vec_of(x: dict)` — |x⟩ = x|1⟩ 的分量（(3.4.6a)：⟨g|x⟩ = x 裡 g 的係數）。
  - `.cyclic_projectors(gen: str)` — 循環子群 {1, g, g², …} 的投影算子 P^{k_n} = (1/n) Σ_p ε_n^{−kp} g^p（g P^{k} = ε_n^k P^{k}，ε_n = e^{2πi/n}）。
  - `.split(P: dict, projs: list)` — ℙ^α 乘上子群的投影算子，留下不為零的（(3.3.2)、(3.3.18)、(3.6.4)、(3.6.6)）。
  - `.elementary(Ps: list, ref: str | None=None)` — 由互相正交的不可約冪等元 [P_1, …, P_ℓ] 做基本算子 P_{ij}（(3.3.11)）：P_{1j} = P_1 g P_j / D_{1j}(g)，
  - `.irrep_from_elementary(Pij: dict)` — P_i g P_j = D_{ij}(g) P_{ij}（(3.3.11)）⇒ {g: D(g)}。
  - `.irreps(sub_gen: str | None=None, ref: str | None=None)` — 全部不可約表示（依 class_idempotents 的順序）：一維的由 gℙ = D(g)ℙ，多維的用 sub_gen 生成的循環子群分裂。
  - `.is_rep(D: dict)` — D(g)D(h) = D(gh) 對所有 g、h（(3.3.13)）。
  - `.char_table_traces(irreps: list)` — χ^α_k = Tr D^α(類 k 的代表元)（(3.5.1)）。
  - `.frequencies(chars, table: sp.Matrix | None=None)` — (3.5.11)：f^α = (1/°G) Σ_k °c_k χ^α_k* χ_k（chars：表示在每個類的跡）。
  - `.correlation(sub: list, sub_chars: sp.Matrix, table: sp.Matrix | None=None)` — 相關（subduction）表 (3.6.15)、(3.6.27)：n_{αβ} = (1/°H) Σ_{h∈H} χ^α(h) χ^β(h)*（sub_chars 的行依 sub 的順序）。
  - `.iso_to(other: 'FiniteGroup', mapping: dict)` — mapping（名稱 → 名稱）是同構：保持乘法表。
- `ga_tex(G: FiniteGroup, x: dict, factor=None, named: dict | None=None)` — 群代數元素 → TeX，提出公因數：{1: 1/3, r: −1/6, r²: −1/6} → \tfrac{1}{6}(2\mathbf 1-r-r^2)（依 names 順序）。
- `reorder(T: sp.Matrix, ref_rows)` — 把特徵標表 T 的列換成 ref_rows 的順序：回傳 perm，T[perm[a], :] = ref_rows[a]。
- `outer_table(T1: sp.Matrix, T2: sp.Matrix)` — 外積的特徵標表 (3.6.17)：kron(T1, T2)（列 (α, β)、行 (類 1, 類 2)，T1 的指標在外）。
- `cn_chars(n: int)` — C_n：χ^{k_n}(g^p) = ε_n^{kp}（列 k、行 p；本系列的約定 𝒟^{k_n}(r) = e^{2πik/n}）。
- `direct_product(G: FiniteGroup, extra: str, M, tex_extra: str, label: str)` — G × {1, X}（X 與 G 全部對易，例如 σ_h、I）：名稱 g、X.g（(3.6.28)–(3.6.30)）。
- `config_after(g: str, pts: dict | None=None, G: FiniteGroup | None=None)` — 群元素 g（鏡面固定在紙上）作用在擺錘的位置上：{名字: g·p}（浮點 2D）。
- `fig312()` — Fig. 3.1.2 的兩列：σ₂σ₁（先 σ₁）、σ₁σ₂（先 σ₂）的中間與最後位置；最後一格＝ r²、r 作用的結果。
- `book_order(G: FiniteGroup, ref_rows)` — (ℓ 列表, 特徵標表) 依書上的列順序（ref_rows）。
- `reflection3(N)` — 法向量 N 的鏡面反射 1 − 2NNᵀ（浮點）。
- `quat(axis, deg)` — 繞 axis 轉 deg 度的單位四元數 (cos θ/2, sin θ/2 n̂)。
- `qmul(p, q)` — Hamilton 乘積 pq（先 q 後 p 的轉動）。
- `quat_to_rot(q)` — 單位四元數 → 3×3 轉動矩陣。
- `su2(q)` — 四元數 → SU(2)：U = q₀1 − i(q₁σ_x + q₂σ_y + q₃σ_z)（第 1 章 (1.1.3) 的半角）。
- `axis_angle(Rm)` — 3×3 轉動 → (單位軸, 角度 0–180°)。
- `rotate_vec(v, axis, deg)` — 
- `hamilton_arc(axis, deg, start)` — Hamilton 轉向量（Fig. 3.1.5）：從 N1 = start（⊥ 軸、單位）沿大圓轉 deg/2 到 N2；R[ω] = σ_{N2} σ_{N1}。
- `arc_points(N1, N2, n: int=30, radius: float=1.0)` — N1 → N2 的大圓弧上 n 點（短弧，球半徑 radius）。
- `arc_quat(N1, N2)` — 弧 N1 → N2 所代表的轉動的四元數 (N1·N2, N1×N2)（轉 2∠(N1, N2)，軸 N1×N2）。
- `hamilton_product(axis1, deg1, axis2, deg2)` — R[ω'']= R[ω']R[ω]（先 R[ω] = (axis1, deg1)，Fig. 3.1.6）：兩段半角弧在兩個大圓的交點 P 頭尾相接，
- `conjugate_rotation(T_axis, T_deg, R_axis, R_deg)` — R' = T R T⁻¹（(3.2.4)、Fig. 3.2.1）：同一個轉角，軸換成 T·n̂。回傳 (四元數算的軸, 角, T·n̂)。
- `body_product(G: FiniteGroup, first: str, second: str)` — 本體座標（§3.1C、Fig. 3.1.8）：先做 first，鏡面跟著物體走；再做「跟著走過的」second，即 T·M₂·T⁻¹（T = first）。
- `d3_arcs()` — Fig. 3.1.7(a)：D₃ 的 Hamilton 弧（單位球）：r：赤道上 60° 弧；ρ_j：過極點、90° 弧（⊥ 轉軸的大圓）。
- `c3v_class_spectral()` — (3.2.17)：c_j = Σ_α c_j^{(α)} ℙ^α 的係數 c_j^{(α)}（列 α、行 j）＝ °c_j χ^α_j / ℓ^α。
- `c3v_split_cv()` — (3.3.1)–(3.3.3)：用 C_v'' = {1, σ₃} 的 P^± = (1 ± σ₃)/2 分裂 ℙ³ ⇒ (P³₁, P³₂)。
- `c3v_elementary(kind: str='cv')` — C3v 的 E 型基本算子 {(i, j): 群代數}（0 起算）：kind="cv" 用 {1, σ₃}、參考元素 σ₂（(3.3.7)、(3.4.8)）；
- `c3v_irreps(kind: str='cv')` — [D^{A1}, D^{A2}, D^E]（{g: Matrix}）：E 由基本算子求得（kind 見 c3v_elementary）。
- `c3v_regular_T()` — (3.4.7)–(3.4.8)、(3.4.16)：行 = |P̂¹⟩、|P̂²⟩、|P̂³₁₁⟩、|P̂³₂₁⟩、|P̂³₁₂⟩、|P̂³₂₂⟩（N^α = ℓ^α/°G，(3.4.20)）。
- `pendulum_rep(g: str)` — 三擺（擺錘在 0°、120°、240°，徑向擺動）的 3×3 置換表示：σ₃|1⟩ = |1⟩、σ₂|1⟩ = |r⟩、σ₁|1⟩ = |r²⟩（p. 189）。
- `pendulum_frequencies()` — (3.5.11)ₓ：三擺座標的 f^{A1}, f^{A2}, f^E（跡 3、0、1）。
- `pendulum_trace_eigs(a=PEND3['a'], b=PEND3['b'])` — (3.5.13)–(3.5.14)：a^α = (1/°G) Σ_類 °c_g χ^α_g* Tr⟨a g⟩（只用第一列）：A1 → b、E → 3a + b（A2 頻率 0，回傳 None）。
- `six_dof_first_row(k1=SIX['k1'], k2=SIX['k2'], alpha=SIX['alpha'], m=SIX['m'])` — (3.4.21b)：⟨1|a|g⟩，g = 1, r, r², σ₁, σ₂, σ₃（精確）。
- `six_dof_matrix(k1=SIX['k1'], k2=SIX['k2'], alpha=SIX['alpha'], m=SIX['m'])` — 6×6 加速度矩陣：⟨g|a|h⟩ = ⟨1|a|g⁻¹h⟩（a 與所有 g 對易，只要第一列）。
- `six_dof_geometric(k1=SIX['k1'], k2=SIX['k2'], alpha=SIX['alpha'], m=SIX['m'])` — 同一個矩陣，直接由彈簧幾何算（浮點）：k₁ 沿三邊、k₂ 從每個質點往外牆，與徑向夾 45° − α；座標方向 SIX_ANGLES。
- `six_dof_blocks(k1=SIX['k1'], k2=SIX['k2'], alpha=SIX['alpha'], m=SIX['m'])` — (3.4.22)：a^(1) = Σ_g ⟨1|a|g⟩、a^(2) = Σ χ^{A2}(g)⟨1|a|g⟩、a^(3)_{jl} = Σ_g D³_{jl}(g)*⟨1|a|g⟩（2×2，兩份相同）。
- `six_dof_blocks_book(k1=SIX['k1'], k2=SIX['k2'], alpha=SIX['alpha'], m=SIX['m'])` — (3.4.23b) 照抄。
- `six_dof_omega2(k1=SIX['k1'], k2=SIX['k2'], alpha=SIX['alpha'], m=SIX['m'])` — {"A1": ω², "A2": ω², "E": (ω²₊, ω²₋)}（精確）。
- `six_dof_mode(k1=SIX['k1'], k2=SIX['k2'], alpha=SIX['alpha'], m=SIX['m'], which: int=0)` — E 模（which = 0：高頻 ω₊、1：低頻 ω₋）的兩個夥伴 (|x⟩, |y⟩, ω)（浮點 6 維，正則座標）：
- `six_dof_displacements(x6)` — 6 個正則座標 → 三個質點的 2D 位移（列：0°、120°、240° 的質點）。
- `six_dof_circular(k1=SIX['k1'], k2=SIX['k2'], alpha=SIX['alpha'], m=SIX['m'], which: int=0, n: int=24)` — (3.4.24)–(3.4.25)、Fig. 3.4.5：x(t) = Re[e^{−iωt}(|x⟩ + i|y⟩)] = cos ωt|x⟩ + sin ωt|y⟩。
- `fig344_vectors(which: str='fixed')` — Fig. 3.4.4（k₂ = 0）的六個駐波向量（分量依 1, r, r², σ₁, σ₂, σ₃）：which="book" 照印、"fixed" 更正（型 2 兩欄）。
- `dn_label_free(n: int, m: int, kind: str)` — 自由轉子的駐波 cos mφ（kind="c"）／sin mφ（"s"）的 D_n 標記（由 m mod n）：
- `dn_free_levels(n: int, count: int)` — 自由轉子由低到高的前 count 個態 [(能量 m², 標記)]（E 二重算兩個）。
- `rotor_dn(n: int, V, mmax: int=40)` — D_n 位能 −V cos nφ 的轉子：(本徵值, 本徵向量(行), ms)（平面波基底，借 sym_abel.rotor_matrix）。
- `dn_label_vector(n: int, c, ms)` — 由數值本徵向量的對稱定標記：κ = m mod n（R：φ → φ + 2π/n）；κ ≡ 0、n/2 時看 φ → −φ（谷的 ρ）的宇稱。
- `dn_levels(n: int, V, count: int=8, mmax: int=40)` — 最低 count 個能階 [(能量, 由本徵向量定的標記)]。
- `dn_level_paths(n: int, Vs, count: int=8, mmax: int=40)` — 能階隨 V 變化（給「弱 → 強」的連線）：array[len(Vs), count]（第 i 條＝由低到高第 i 個），標記 labels[len(Vs)][count]。
- `dn_gap_2x2(n: int, V)` — 弱位能：m = ±n/2 的 2×2 [[(n/2)², G], [G, (n/2)²]]，G = −V/2 ⇒ (B1, B2) = ((n/2)² + G, (n/2)² − G)，能隙 2|G| = V。
- `dn_density(n: int, V, label: str, phis)` — 標記為 label 的（最低的那個）態的 |ψ(φ)|²（給「B1 波腹在谷、B2 在山頂」）。
- `dn_zeeman(n: int, V, b, count: int=4)` — 加磁場：H = (m − b)² + 位能（C_n 對稱，ρ 不再是對稱）；每個 C_n 不可約表示 κ = m mod n 各自對角化。
- `nh3_geometry(D=NH3['D'])` — 鍵長 1：H_p = (cos D cos 120p°, cos D sin 120p°, 0)、N = (0, 0, sin D)。
- `nh3_force(k, j, D=NH3['D'])` — 12×12 力常數矩陣（H–H 彈簧 k、N–H 彈簧 j，無預應力：Σ k n nᵀ）＝ (3.7.13a)。
- `nh3_mass(m=NH3['m'], M=NH3['M'])` — 
- `nh3_rep(g: str, D=NH3['D'])` — C3v 在 12 個座標上的表示（正交 12×12）：g 作用在原子位置與向量上（σ_j 是含 z 軸、鏡線 MIRROR_DEG 的鉛直面）。
- `nh3_projector(alpha: int, i: int, j: int, D=NH3['D'])` — P^α_{ij} = (ℓ^α/°G) Σ_g D^α_{ij}(g)* 𝓡(g)（(3.4.19)；α = 0, 1, 2 ↔ A1, A2, E；i, j 0 起算）。
- `nh3_cvectors(m=NH3['m'], M=NH3['M'], D=NH3['D'])` — (3.7.8)–(3.7.11) 的 |c¹⟩、|c¹'⟩、|c³₁⟩（圖上的歸一化：(3.7.11) 再除 √2）、|c³'₁⟩（12 維浮點）。
- `nh3_constraints(v, m=NH3['m'], M=NH3['M'], D=NH3['D'])` — (3.7.12)：T = Σ m c、A = Σ m r × c（v：12 維位移）。
- `nh3_reduced(k, j, m=NH3['m'], M=NH3['M'], D=NH3['D'])` — {"A1": (F, m, a), "E": (F, m, a)}：在 {|c¹⟩, |c¹'⟩}、{|c³₁⟩, |c³'₁⟩} 基底的 2×2（數值，由 12×12 直接投影）。
- `nh3_reduced_formulas(k, j, m=NH3['m'], M=NH3['M'], D=NH3['D'], book: bool=False)` — (3.7.20)–(3.7.24)、(3.7.27) 的 2×2：book=True 照印，False 更正後。回傳同 nh3_reduced 的格式。
- `nh3_secular(k, j, m=NH3['m'], M=NH3['M'], D=NH3['D'])` — (3.7.25)、(3.7.29)：S₃ = (3k/2 + Hj)/m、P₃ = (3kj/2m²)(H − cos²D/2)、S₁ = (3k + Kj)/m、P₁ = 3kj(1/m² + 3/mM) sin²D；
- `nh3_numeric(k, j, m=NH3['m'], M=NH3['M'], D=NH3['D'])` — 12×12 的 ω²（由小到大；前 6 個是平移與轉動的 0）。
- `nh3_omega_obs(nu=None)` — ω = 2πcν（10¹⁴ rad/s 為單位前的 rad/s）。
- `nh3_fit(m=NH3['m'], M=NH3['M'], D_assumed=NH3['D'], m_kg=M_H_BOOK, book_k: bool=False)` — (3.7.30)–(3.7.31) 與 p. 216：R = (ω₁₊ω₁₋/ω₃₊ω₃₋)²、D = arcsin √[R(1+3m/M)/(4(1+3m/M) − R(1−3m/M))]；
- `nh3_scan(kj, D=NH3['D'], m=NH3['m'], M=NH3['M'])` — Fig. 3.7.4：ω（以 √(j/m) 為單位）對 k/j：(ω₁₊, ω₁₋, ω₃₊, ω₃₋)。
- `nh3_ratio_fit(D=NH3['D'])` — 在 k/j 上找 ω₃₋/ω₁₋ = 實測比（書：「k/j = 0.3 附近」）；用兩個低頻定尺度，預測 ω₁₊、ω₃₊（10¹⁴ rad/s）。
- `nh3_crossing(D=NH3['D'])` — ω₁₊ = ω₃₊ 的偶然簡併（書：k/j = 0.035）。
- `nh3_modes(kj=NH3_KJ, D=NH3['D'], m=NH3['m'], M=NH3['M'])` — 四種真振動（給動畫）：[(名稱, ω（√(j/m) 單位）, 12 維位移（最大分量 1）)]，名稱 "1+"、"1-"、"3+"、"3-"（E 取型 1 夥伴）。
- `problem_311()` — 3.1.1：C_v = {1, σ₃} 的右／左陪集、C₃ 的右／左陪集；{1,σ₁}、{1,σ₂} 的雙陪集；{1,σ₁}、C₃ 的雙陪集。
- `problem_312()` — 3.1.2：{1, σ₃} 不是正規子群；C₃ 是（左陪集 ＝ 右陪集）。
- `problem_322()` — 3.2.2：°N(g)·°C_g = °G（D₂、D₃、D₄ 每個元素）。回傳 {群: [(g, °N, °C)]}。
- `problem_331()` — 3.3.1：D₄ 的類代數 (3.6.1b)、冪等元 (3.6.2)、譜分解係數 c_j^{(α)}、用 D₂ 與 C₄ 分裂 ℙ^E。
- `problem_332()` — 3.3.2、3.4.2：四元數群：類、類代數、特徵標表（＝ D₄ 的），E 用 {1, k, −1, −k} 分裂（複數）；Q ≇ D₄（2 階元素 1 個 vs 5 個）。
- `d4_square_matrix(e, s, d, m=1)` — 習題 3.4.1：正方形四角的質點（右上 = e(45°)），邊彈簧 s、對角彈簧 d、外接彈簧 e（沿對角線向外）。
- `problem_341(e, s, d, m=1)` — 3.4.1：塊對角約化（(3.4.22)：a^α_{jl} = Σ_g D^α_{jl}(g)* ⟨1|a|g⟩，E 用駐波 (3.6.7)）與 8×8 數值對角化。
- `problem_351()` — 3.5.1：C3v 類代數的 3×3 正則表示 R(c_j)；本徵值 c_j^α ⇒ χ^α_j = ℓ^α c_j^α / °c_j。
- `problem_352()` — 3.5.2：Σ_g D^α_{ij}(g)* D^β_{kl}(g) = (°G/ℓ^α) δδδ；Σ_α χ^α_j* χ^α_k = (°G/°c_j) δ_{jk}；Σ_j °c_j χ^α_j* χ^β_j = °G δ。
- `problem_355()` — 3.5.5：忠實表示的最低維數（群：最小的忠實不可約表示；群代數：Σ ℓ^α）、互相對易的群元素最多幾個、群代數的秩 Σ ℓ^α。
- `problem_356()` — 3.5.6：°G 被子群的階、類的大小、不可約表示的維數整除（C3v、D₄、D₆、Q 逐一核對）。
- `summary()` — {名稱: 字串}：場景卡與導讀上的主要數字。
- `summary_numbers()` — check() 用：轉子能階的 4 位小數字串。
- `check()` — 每個上卡片／講義的數字用兩種以上獨立算法核對（約 5 秒）。

## `combkit.sym_oct`

sym_oct.py —— Harter《Principles of Symmetry, Dynamics, and Spectroscopy》（Wiley 1993）第 4 章

常數：`R_`、`IU`、`EPS3`、`O_NAMES`、`R_AXES`、`X_AXES`、`I_AXES`、`O_TURNS`、`O_TEX`、`O`、`INV3`、`OH`、`O_CLASS_TEX`、`O_CLASS_SIZES`、`O_PRODUCTS_BOOK`、`COSETS_439_BOOK`、`DIAGONALS`、`O_PERM_BOOK`、`O_CLASS_ALG_BOOK`、`CI_POWERS`、`CI5_BOOK`、`CI_ROOTS`、`O_IRREP_NAMES`、`O_IRREP_ALT`、`O_CHARS_BOOK`、`O_CHARS`、`O_DIMS`、`O_CLASS_IDEMP_BOOK`、`O_CLASS_EIG`、`OH_IRREP_NAMES`、`OH_CHARS`、`OH_CLASS_TEX`、`TD_NAMES`、`TD`、`O_TO_TD`、`T_NAMES`、`TGRP`、`TH`、`T_IRREP_NAMES`、`T_CHARS`、`TH_IRREP_NAMES`、`TH_CHARS`、`GOLDEN`、`S_KOSHER`、`E_BASIS_Q`、`TETRA`、`TETRA_LABELS`、`T2_BOOK`、`T1_BOOK_REPS`、`E_BOOK_REPS`、`E_COSET_CLASSES`、`C4Z`、`D4Z`、`D2N`、`D2P`、`D3T`、`C3T`、`C2T`、`C2Z`、`C1`、`C4V`、`C3V`、`C2V`、`C2V_B`、`D4H`、`D3D`、`D2H`、`SUB`、`D4H_NAMES`、`D3D_NAMES`、`CORR_BOOK`、`P410_BOOK`、`T43`、`TMOV4`、`TMOV2`、`TRIG_U_T1`、`TRIG_U_T2`、`TRIG`、`TRIG_LABELS`、`TRIG_T1_BOOK`、`TRIG_T1_BOOK_TYPOS`、`MOV4`、`MOV4_LABELS`、`MOV4_T1_BOOK`、`D436_BOOK`、`TMOV3`、`_P3_T2`、`MOV3`、`MOV3_LABELS`、`BASES`、`SITES`、`SITE_LEADERS`、`SIX_LEVELS`、`SIX_VECTORS_BOOK`、`SIX_INDUCED_I4_BOOK`、`SIX_INDUCED_1_4_I4_BOOK`、`SIX_E_BOOK_446X`、`VQ_BASIS`、`VQ_LABELS`、`VQ_REDUCED_BOOK`、`VQ_SLOPES`、`VQ_HIGHQ`、`VQ_460_BOOK`、`SCAN`、`VD_BASIS`、`VD_T1U_BOOK`、`VD_LABELS`、`VD_REDUCED`、`VD_469`、`VD_469_RESULT`、`VD_SECOND_ORDER`、`V111_BASIS`、`V111_A`、`V111_E`、`T485_BOOK`、`F_SITES`、`A_LEADERS`、`B_LEADERS`、`XF6_NAMES`、`XF6_TEX`、`XF6_COORDS_LIST`、`XF6`、`UF6_NU`、`SF6_NU`、`SF6_ISO_EXP`、`XF6_DEG`、`PASCAL_464`、`SF6_NU_FIG`、`TD_IRREP_NAMES`、`PROBLEM_421_LABELS`、`CUBE_VERTS`、`CAGES`、`CAGE_GROUPS`、`CUBOCT`、`Y_CHARS`、`Y_CLASS_SIZES`、`Y_IRREP_NAMES`、`D5_CHARS`、`AMU`、`ATOM_MASS`、`XY4_NU`

- `diag_perm(g: str)` — g 對四條體對角線的置換 {k: k'}（g·d_k = ±d_k'）。
- `cycle_str(perm: dict)` — {1: 3, 3: 2, 2: 1, 4: 4} → "[132]"（每個循環從最小的數字寫起，長度 1 的省略）。
- `o_turn(g: str)` — (單位軸 np, 角度, Hamilton 弧長 = 角度/2)。
- `o_quat(g: str)` — 
- `element_of(Rm)` — 3×3 轉動（或 O_h 的矩陣）→ 名稱（O 或 OH）。
- `nomogram_product(a: str, b: str)` — ab（先 b 後 a）的 Hamilton 弧相接（Fig. 4.1.4）：SN.hamilton_product 的結果＋ 'name'（乘積的名稱）＋ 'sign'（四元數的號，自旋 ½）。
- `class_alg_rows()` — 類代數表（列、行依 O_CLASS_TEX）：rows[i][j] = c_i c_j 的類係數向量。
- `ci_powers(n: int=5)` — c_i^0 … c_i^n 的類係數向量（(4.1.7) 的正確版）。
- `o_class_idempotents()` — {irrep: ℙ^α 的類係數向量}（由 c_i 的最小方程 (4.1.8)–(4.1.9) 算，依 CI_ROOTS 命名）。
- `o_char_table_class_algebra()` — 只用類代數（§3.5A）算的特徵標表，列依書 (A1, A2, E, T1, T2)。
- `oh_split(g: str)` — O_h 的元素名 → (轉動部分名稱, 是否帶反演)。
- `chi_A2(g: str)` — 
- `signed_perm(code)` — 
- `sub_chars(key: str)` — 子群的特徵標表（列依 SUB[key][2] 的標記、行依 SUB[key][1] 的元素）。
- `correlation(key: str)` — 相關表 𝒟^α↓H（列 O 或 O_h 的 irrep（書上順序）、行 H 的 irrep，SUB[key][2]）。
- `conjugates(H: list)` — H 的共軛子群 tHt⁻¹（相異的，依出現順序）。
- `ga_proj(G, el: list, chars: list, ell: int=1)` — 子群（或群）的投影算子 (ℓ/°H)Σ χ(h)* h（群代數元素）。
- `o_central(alpha: str)` — ℙ^α（O 的群代數元素，(4.1.10)）。
- `d4_idempotents()` — D4 ⊃ D2 的六個不可約冪等元 (4.2.8)：P^E_1 = P^E p^{B1}、P^E_2 = P^E p^{B2}、P^{A1}、P^{A2}、P^{B1}、P^{B2}。
- `d3_idempotents()` — D3 ⊃ C2 的四個不可約冪等元 (4.2.24)：P^E P^A、P^E P^B、P^{A2}P^B、P^{A1}P^A（C2 = {1, i4}）。
- `chain_split(alpha: str, chain: str='tetragonal')` — ℙ^α 乘上子群鏈的不可約冪等元，留下不為零的（(4.2.9)、(4.2.18a)、(4.2.25)）。
- `elementary_from_irrep(D: dict, ell: int)` — P^α_{jk} = (ℓ/°G) Σ 𝒟_{jk}(g)* g（(3.4.19)、(4.4.1)），{(j, k): 群代數元素}。
- `p418(which: str='A1', prefactor=R_(2, 3))` — (4.2.18b,c)：prefactor·(P^{a}(D4) − ½ r1 P^{a} − ½ r1² P^{a})（書上印 3/4，正確 2/3）。
- `irrep(alpha: str, g: str, basis: str='tetragonal')` — O 的不可約表示矩陣 𝒟^α(g)（basis：tetragonal（O⊃D4⊃D2）、trigonal（O⊃D3⊃C2）、c4（O⊃D4⊃C4）、c3（O⊃D3⊃C3））；
- `site_perm(g: str, G=None)` — g 在六個頂點上的置換矩陣（⟨i|g|j⟩ = 1 若 g·site_j = site_i；O 或 O_h 的元素）。
- `site_of(g: str)` — 
- `induced(G, sub: list, Dsub: dict, leaders: list | None=None)` — 誘導表示 (4.3.34)：ℐ_{ij}(g) = D^a(l_i⁻¹ g l_j)（若在 H 內）否則 0；Dsub = {h: d×d 矩陣}；leaders 預設取每個左陪集
- `induced_char(G, sub: list, chi: dict)` — 誘導特徵標（公式）：χ(g) = (1/°H) Σ_{x∈G, x⁻¹gx∈H} χ_a(x⁻¹gx)，每個類一個值（依 G.classes）。
- `sub_irreps(key: str)` — 子群的不可約表示矩陣 {標記: {h: Matrix}}（一維由特徵標；D4 的 E ＝ T1 的 xy 塊；D3 的 E ＝ 三方 T1 的 E 塊；
- `frobenius(key: str)` — Frobenius 互反 (4.3.29)：對 H 的每個 irrep a，用誘導矩陣的跡與誘導特徵標公式各算一次 f^α(a↑G)，
- `six_H(H=Hs, T=Ts, S=Ss)` — (4.3.3)：對角 H、對面（1-2、3-4、5-6）T、其餘 S。
- `six_accel(k=sp.Symbol('k'), t=sp.Symbol('t'))` — (4.3.2)：古典版 −⟨a⟩ = (h, t, s)，h = 2k + t、s = k/2。
- `six_induced(label: str='0_4')` — D^{label}(C4)↑O，陪集代表 SITE_LEADERS（(4.3.9)–(4.3.12)、(4.3.34ₓ)）。
- `six_projected(alpha: str, j: int)` — P^α_{j,0_4}|1⟩ 歸一化（(4.3.19)、(3.4.19)：(ℓ/24) Σ_g 𝒟_{j a}(g)* g|1⟩；a = 0_4；T1 用行進波 (4.2.35)、E 用四方）。
- `six_coset_vector(alpha: str, j: int)` — 陪集分解 (4.3.44)：(ℓ°H/°G)^{1/2} Σ_l 𝒟_{ja}(l)* |l⟩（只對六個陪集代表求和）。
- `six_coset_energy(alpha: str, H=Hs, T=Ts, S=Ss)` — (4.3.46)：⟨ja|H|ja⟩ = Σ_l ⟨1|H|l⟩ 𝒟_{aa}(l)*（只用 (4.3.3) 的第一列）。
- `six_numeric(H: float=0.0, T: float=0.0, S: float=-1.0)` — 
- `d6_induced_examples()` — (4.3.49)–(4.3.51) 與正則表示：{名: 由誘導特徵標公式算的頻率（D6 依 SN.D6_IRREP_NAMES；O 依書）}。
- `vq_matrix(Q=Qs, H=Hs, S=Ss, T=0)` — (4.3.52)：⟨H + V_Q⟩（|1⟩、|2⟩ 加 Q；書上取 T = 0）。
- `vq_reduced(Q=Qs, H=Hs, S=Ss)` — 
- `vq_levels(Q: float, H: float=SCAN['H'], S: float=SCAN['S'])` — [(能量, 標記)]（由小到大）：E_u 二重、A_{2u}、兩個 A_{1g}（2×2）、B_{1g}。
- `vq_scan(Qs_=None, H: float=SCAN['H'], S: float=SCAN['S'])` — Fig. 4.3.5：{標記: array}（"A1g-"、"A1g+" 是 2×2 的低、高根；"Eu"、"A2u"、"B1g"）。
- `vq_avoided(S=Ss)` — 兩個 A_{1g} 的迴避交叉：最小間距在 Q = 2S，間距 4√2|S|（由 (4.3.60)）。
- `vd_matrix(D=Ds, H=Hs, S=Ss, T=0)` — (4.3.61)：|1⟩ 降 D、|2⟩ 升 D。
- `vd_reduced(D=Ds, H=Hs, S=Ss)` — 
- `vd_scan(Ds_=None, H: float=SCAN['H'], S: float=SCAN['S'])` — Fig. 4.3.7：{"D", "A'1", "A'2", "A'3"（3×3 由小到大）, "E", "B'"}。
- `vb_matrix(beta: float, H: float=SCAN['H'], S: float=SCAN['S'], T: float=SCAN['T'])` — 磁場 C4（本系列的模型，書上只給相關表 (4.3.73)）：赤道環 +x→+y→−x→−y（逆時針看 +z）的穿隧加 Peierls 相位：
- `vb_levels(beta: float, H: float=SCAN['H'], S: float=SCAN['S'], T: float=SCAN['T'])` — {C4 標記: 能量}：1_4 = H + 2S sin β、3_4 = H − 2S sin β、2_4 = H − 2S cos β、T1(0_4) = H − T、
- `v111_matrix(d=ds, H=Hs, S=Ss, T=0)` — (4.3.74)：沿 (111) 的電場，|1⟩|3⟩|5⟩（+z +x +y）降 d、|2⟩|4⟩|6⟩ 升 d。
- `v111_levels(d: float, H: float=SCAN['H'], S: float=SCAN['S'])` — 
- `v111_tunnel(Sp=sp.Symbol("S'"), S=Ss, H=Hs)` — (4.3.87)–(4.3.88)：順場—逆場的鄰居穿隧 S'、同側的鄰居 S（D3d）。{標記: 能量}（sympy）。
- `xf6_coords()` — 由群作用產生的 21 個座標 [(名稱, 原子, 向量)]：|lA⟩ = l·（+z 上的 ẑ）、|lB⟩ = l·（+z 上的 x̂）（＝ XF6_COORDS_LIST）。
- `xf6_force(k: float, j: float, b: float=0.0)` — 由彈簧幾何算 21×21 力矩陣（座標依 XF6_NAMES）：F–F 最近鄰彈簧 k（12 根）、X–F 徑向 j（6 根）、
- `xf6_mass(m: float=19, M: float=240)` — 
- `xf6_rep(g: str)` — O_h 元素 g 在 21 個座標上的表示 Γ(g)（Γ e_c = Σ_c' (g v_c)·v_c' e_c'；有快取，不要改回傳的陣列）。
- `xf6_rows(k, j, b, book: bool=False)` — (4.4.22) 的三列（⟨A|、⟨B|、⟨C1|；只有書上印的部分，其餘 None）。book=True 照印：⟨B|F|C1⟩ = −b/2、⟨C1|F|C1⟩ = 2(j+b)。
- `xf6_force_from_rows(k, j, b, book: bool=False)` — 只用 (4.4.22) 的三列＋對稱 F = Γ(g) F Γ(g)ᵀ ＋ Hermitian 重建整個 21×21（(4.4.2) 的想法）。
- `xf6_translation(axis: int=0)` — 沿 x_{axis+1} 的剛體平移（21 維）：(4.4.20) 的 |t⟩。
- `xf6_numeric(k: float, j: float=1.0, b: float=0.0, m: float=19, M: float=240)` — 21 個 ω²（由小到大；6 個 0）。
- `xf6_secular(k, j=1, b=0, m=19, M=240)` — (4.4.34)：S、P、λ± = ω²（更正後的 (4.4.33)）。sympy 或浮點都可以。
- `xf6_formulas(k, j=1, b=0, m=19, M=240)` — ω²：A1g (j+4k)/m、Eg (j+k)/m、T2g 2(k+b)/m、T2u (k+b)/m、T1u± ((4.4.23)–(4.4.26)、(4.4.34))。
- `xf6_t1u_matrix(k, j=1, b=0, m=19, M=240, book: bool=False)` — (4.4.33) 的 2×2 加速度矩陣（基底 |c⟩、|c'⟩）；book=True 照印右上 2(j+b)(M+6m)/3m。
- `xf6_c_vectors(m=19, M=240)` — (4.4.18)–(4.4.20) 的 x 夥伴（21 維）：|c⟩（軸向 F 1、赤道 F −½、中心 0）、|c'⟩（F 全部 M、中心 −6m）、|t⟩。
- `xf6_t1u_reduced(k, j=1.0, b=0.0, m=19, M=240)` — 用 21 維的 |c⟩、|c'⟩ 直接算 ⟨F⟩、⟨m⟩ 的 2×2（(4.4.29)–(4.4.32)）與 ⟨m⁻¹F⟩。
- `xf6_t1u_vectors(k=0.18, j=1.0, b=0.2, m=19, M=32)` — (4.4.37)–(4.4.41)、Fig. 4.4.7：{'+'/'-': dict(lam, eps, eps_p, center, axial, equatorial)}（m 歸一化 (4.4.40)）。
- `xf6_isotope(k=0.18, j=1.0, b=0.2, m=19, M1=32, M2=34)` — (4.4.36a)：ω±(M1)/ω±(M2)。
- `xf6_scan(kjs=None, m=19, M=240, b=0.0)` — Fig. 4.4.5（UF6：m = 19、M = 240、b = 0）／4.4.6（SF6：M = 32、b = 0.2）：ω 以 √(j/m) 為單位，k/j ∈ [0, 1]。
- `uf6_fit(m=19, M=240)` — 用 UF6 的 ω(T1u+)/ω(A1g) = 624/667 定 k/j（b = 0）；再用 A1g 定 j 的尺度，預測其他頻率（cm⁻¹）。
- `sf6_predict(kj=0.18, b=0.2, m=19, M=32)` — k/j = 0.18、b = 0.2 的 SF6：ω（單位 √(j/m)）與「用 A1g = 775 cm⁻¹ 定尺度」的預測。
- `xf6_isotypic(alpha: str)` — O_h irrep α 的同型投影 P^α = (ℓ/48) Σ χ^α(g) Γ(g)（21×21）。
- `xf6_classify()` — (4.4.3)–(4.4.9)：{軌道: O_h irrep 的頻率}（用 Γ 的跡）。
- `xf6_projected(alpha: str, j: int, k: int, orbit: str='A')` — P^α_{jk}|A⟩ 或 |B⟩（(4.4.10)–(4.4.17)，四方基底的 O_h irreps），歸一化的 21 維向量。
- `xf6_modes(k=0.18, j=1.0, b=0.2, m=19, M=32)` — 動畫用的簡正模（每種取第一個夥伴，座標依 XF6_NAMES）：[(標記, ω, 21 維位移)]；
- `ladder(nmax: int)` — 截斷的 a、a†（(nmax+1)×(nmax+1)，基底 |0⟩…|nmax⟩）：a|n⟩ = √n|n−1⟩（(4.4.62)）。
- `ladder_commutator(nmax: int)` — [a, a†] 在截斷空間：diag(1, …, 1, −nmax)（最後一格是截斷造成的）。
- `osc_levels(nmax: int, omega: float=1.0)` — H = ħω(a†a + ½) 的本徵值 (4.4.52)、(4.4.63)。
- `degeneracy(ell: int, n: int)` — (4.4.65)：d(n) = (ℓ+n−1)!/(n!(ℓ−1)!)。
- `degeneracy_count(ell: int, n: int)` — 數 ℓ 個非負整數和為 n 的組數（(4.4.64) 的另一種算法）。
- `harmonic_states(ell: int, n: int)` — ℓ 重簡併模的第 n 諧波的佔據數組（例：ℓ = 3、n = 2 → 6 組）。
- `state_count(Emax: float, modes: dict | None=None)` — 能量 ≤ Emax（cm⁻¹，零點能不計）的振動態數（含簡併，(4.4.66)）。
- `turning_point(n: int, ell: int, omega: float, hbar: float=1.0)` — (4.4.71)：q(TP) = [(2n + ℓ)ħ/ω]^{1/2}。
- `min_generators(G)` — 最少幾個生成元（習題 4.1.1；暴力搜尋 1、2、3 個）。
- `problem_411()` — 
- `problem_412()` — 
- `subgroups_of_order(G, order: int)` — G 中所有 order 階的子群（由兩個元素生成的；O 的 D2、D3、D4 都是）。
- `problem_413()` — D2（四階、三個 180° 轉）、D3、D4 子群與是否正規。
- `problem_421()` — 習題 4.2.1 的相關表（列：大群的 irrep；行：子群的 irrep；標記見 PROBLEM_421_LABELS）。
- `cage_symmetry(extra: list, field=None)` — 立方體八頂點（都有電荷）再加 extra 上的額外電荷（頂點的 ±1 座標），field = 磁場（軸向量）：
- `split_t1u(el: list)` — p 軌域（O_h 的 T1u）在子群 el 下分成幾個能階：回傳不可約成分的維度（由子群自己的類代數特徵標表）。
- `problem_423()` — {小題: (對稱群的階, 群名, T1u 分裂後的維度)}。
- `problem_431()` — 主 C3 誘導 0_3↑O（8 維）與 A1(D4)↑O（3 維）：{名: (在 1, r1, R1², R1, i1 的跡, 頻率)}。
- `problem_432()` — E(C3v)↑O_h（16 維）與 E_g(D4h)↑O_h（6 維）：{名: (在 1, r1, IR1², IR1, Ii1 的跡, 頻率)}。
- `problem_433()` — 立方體八井（局部 C3v）：{O_h irrep: (重數, 能量)}，最近鄰 −S（稜長 2）、次近鄰 −T（面對角 2√2）。
- `problem_434()` — 立方八面體 12 井（局部 C2v）：最近鄰 −S（距離 √2）、次近鄰 −T（距離 2）。
- `problem_435()` — Y ↓ D5、C5、D3、C3 的相關表（列 A, T1, T3, G, H）。
- `problem_436(F: float, axis=(0, 0, 1), kind: str='dipole', S: float=1.0, T: float=0.0)` — 立方八井加外場的能階（H = 0、穿隧 −S、−T）：dipole 位能 −F (n·r)/|r|、quadrupole −F (n·r)²/|r|²。
- `xy4_omega2(j: float, k: float, mX: float, mY: float)` — 四面體 XY4 的中心力模型（X–Y 鍵 j、Y–Y 稜 k）：{ν1 (A1), ν2 (E), ν3 (T2 高), ν4 (T2 低): ω²}（數值 15×15）。
- `xy4_fit(mol: str='CF4')` — 習題 4.4.1：兩個彈簧常數（j、k，單位 N/m）用最小平方擬合四個基頻（log ω）；回傳 j、k、預測與誤差。
- `problem_442()` — 立方 X8（每個頂點局部 C3v、3 個位移）與立方烷 C8H8 的模分類：{名: O_h irrep 的頻率（扣掉平移 T1u 與轉動 T1g）}。
- `xf6_coset_omega2(k, j=1.0, b=0.0, m=19)` — 陪集和 (4.3.46)、(4.4.23)–(4.4.29)：只用 ⟨A|F|·⟩、⟨B|F|·⟩ 兩列與四方 irreps 的一個分量求 ω²，以及 Q_AA、Q_AB、Q_BB。
- `summary()` — 
- `TRIG_T1_BOOK_R12()` — 
- `check()` — 每個上卡片／講義的數字用兩種以上獨立算法核對（約 10 秒）。

## `combkit.sym_prod`

sym_prod.py —— Harter《Principles of Symmetry, Dynamics, and Spectroscopy》（Wiley 1993）第 6 章

常數：`R_`、`EPS3N`、`_S_KOSHER`、`_S_TRIG`、`GROUP_OF`、`SITES`、`PAIRS`、`KRON_617X_BOOK`、`SIX_STATES`、`TWO_CARD`、`CG_619C_BOOK`、`CG_630_BOOK`、`CG_623_BOOK`、`CG_626_BOOK`、`CG_635A_BOOK`、`CG_635B_BOOK`、`CG_636_BOOK`、`CG_617_N_BOOK`、`PAIR_V`、`D2_TABLE_BOOK`、`TENSOR_COLS`、`TENSOR_KEYS`、`XS`、`POLY_639`、`MANDEL`、`MODULI_CARD`、`CUBIC_KITTEL`、`FIG639_A_BOOK`、`SIX_INV_ROWS_BOOK`、`SIX_CARD`、`WE_617_BOOK`、`FIG651`、`FIG651_RHO_BOOK`、`BOOK_CONST`、`RAYLEIGH_CARD`、`XF6_NU_LABELS`、`JT_CARD`、`D6H_IRREPS`、`LORENTZ_A`、`CARD_EXPECTED`、`KRON_617X_FULL_BOOK`

- `exact(x, maxden: int=96)` — 浮點（或複數）→ sympy：每個實、虛部寫成 ±√(p/q)（q ≤ maxden）；表格上的耦合係數都是這種數。
- `exact_mat(M)` — 
- **class `IrrepSet`** — 有限群 G 的一組不可約表示：elems（元素名）、D[α][g]（ℓ×ℓ complex）、names（irrep 的順序）。
  - `.dim(a)` — 
  - `.stack(a)` — 
  - `.chi(a)` — 
  - `.freq(chi)` — 
  - `.decompose(chi)` — 
  - `.product_chi(a, b)` — 
- `is_rep(G, D: dict)` — D[g]（數值）是否為 SN.FiniteGroup G 的表示（D(a)D(b) = D(ab)）。
- `oset(basis: str='tetragonal')` — O 的五個 irrep（A_1 A_2 E T_1 T_2）：basis = "tetragonal"（O⊃D4⊃D2，kosher T2 (4.2.16)＝ sym_oct 的 TETRA）、
- `ohset(basis: str='tetragonal')` — O_h 的十個 irrep（OH_IRREP_NAMES）；basis 同 oset。
- `d4set()` — D4 = {1, R3², R3, R3³, R1², R2², i3, i4}（O ⊃ D4 ⊃ D2 的中間一環）：A1、B1（x²−y²）、A2（z）、B2（xy）、E（x, y）（書上 (6.1.21) 的順序）。
- `d2set()` — D2 = {1, R1², R2², R3²}：A1、A2（R3² 為 +1，像 z）、B1（R1² 為 +1，像 x）、B2（R2² 為 +1，像 y）（(4.2.10)）。
- `d3set()` — D3 = {1, r1, r1², i2, i4, i5}（O ⊃ D3 ⊃ C2，C2 = {1, i4}）：A1、A2、E（三方基底 (v1, v2) 的塊，𝒟^E(r1) = rot(120°)）。
- `c3set()` — C3 = {1, r1, r1²}：0_3、1_3、2_3，𝒟^{k_3}(r1) = ε^k、ε = e^{2πi/3}（第 2–3 章的約定）。
- `tset()` — T = {1, r_k, r_k², R_k²}（12 個）：A、¹E、²E（ε、ε* 一對複共軛）、T（三維）。
- `qset()` — 四元數群 Q = {±1, ±i, ±j, ±k} 的二維 irrep（第三型的例子）。
- `c3vset()` — C3v（第 3 章的平面幾何 SN.C3V：σ₃ 沿 x 軸、σ₂ 在 60°、σ₁ 在 120°）：A1、A2（行列式）、E（2×2 本身＝ (3.3.7)）。
- `site_perm(g: str)` — O_h 元素 g 在六個頂點上的置換矩陣（⟨i|g|j⟩ = 1 若 g·site_j = site_i；＝ SO.site_perm 的數值版）。
- `outer_op(a: str, b: str)` — (6.1.4)：(a, b)|k, l⟩ = a|k⟩ b|l⟩ → 36×36 = kron(P(a), P(b))（列、行都依 PAIRS）。
- `kron_example()` — (6.1.7ₓ)：𝒟^{T1g}(r2) ⊗ 𝒟^{Eu}(i5)（四方基底；i5 是正常轉動，𝒟^{Eu}(i5) = 𝒟^E(i5)）。
- `outer_frequencies()` — 36 個兩粒子態在外積群 O_h^A × O_h^B（2304 個元素）下的分解：用 (6.1.9) 的 χ^{αβ}(a,b) = χ^α(a)χ^β(b)
- `outer_trace_check(n: int=60, seed: int=6)` — (6.1.9) 的直接驗證：隨機 n 對 (a, b)，Tr kron(𝒟^α(a), 𝒟^β(b)) = χ^α(a)χ^β(b)，且 (a,b)(a',b') = (aa', bb')（(6.1.6)）。
- `six_hamiltonian(H: float=0.0, S: float=1.0, T: float=0.0)` — (6.4.9)／Fig. 6.1.2 的六井 Hamilton 量：第一列 [H, −T, −S, −S, −S, −S]（對谷 −T、近鄰 −S）＝ SO.six_H(H, −T, −S)。
- `six_levels(H: float=0.0, S: float=1.0, T: float=0.0)` — 六井的三個能階（Fig. 6.1.2：T = 0 時 A1g = H − 4S、T1u = H、Eg = H + 2S）。
- `two_particle_levels(SA: float=1.0, SB: float=0.25, H: float=0.0)` — (6.1.10)–(6.1.11)：不相互作用時 ε^{αβ} = ε^α_A + ε^β_B，簡併 ℓ^αℓ^β → [(E, α, β, 簡併)]（由高到低，Fig. 6.1.2(a)）。
- `two_particle_numeric(SA: float=1.0, SB: float=0.25, H: float=0.0)` — 36×36 的 H_A ⊗ 1 + 1 ⊗ H_B 直接對角化（第二種算法）。
- `diag_frequencies(a: str, b: str, S: IrrepSet | None=None)` — (6.1.14)：f^γ(𝒟^{αβ}) = (1/°G)Σ χ^{γ*}χ^αχ^β（對角子群 O_h^{AB}）。
- `char_product_rows()` — (6.1.14) 下面的特徵標乘積表（O_h 十個類 1 r R² R i I Ir IR² IR Ii）：A1g、Eg、T1g、T2g 與 χ^{T1u}χ^{T1u}。
- `cg(S: IrrepSet, a: str, b: str, gammas=None)` — 耦合係數（(6.1.16)–(6.1.18b) 的投影法）→ (C, cols)：C 是 (ℓ^aℓ^b)×(Σℓ^γ) 的么正矩陣，列 = 乘積基底 |a i⟩|b j⟩
- `cg_norms(S: IrrepSet, a: str, b: str, gamma: str)` — (6.1.16c) 的歸一化常數 N^{γab}_{nkl}（依 (n, k, l) 字典序），= (ℓ^γ/°G)Σ 𝒟^{γ*}_{nn}𝒟^a_{kk}𝒟^b_{ll}。
- `cg_reduces(S: IrrepSet, a: str, b: str, C, cols)` — (6.1.19a)／(6.2.13)：對所有 g，C†(𝒟^a ⊗ 𝒟^b)(g)C = ⊕𝒟^γ(g)（依 cols 的塊）。
- `factorization_lemma(S: IrrepSet, a: str, b: str, gamma: str)` — (6.2.15)：(ℓ^γ/°G)Σ_g 𝒟^a_{ik}𝒟^b_{jl}𝒟^{γ*}_{mn} = Σ_ω C^{abγ_ω}_{ijm} C^{abγ_ω *}_{kln}（對所有 i j k l m n）。
- `cg_book(name: str)` — 依書上的鏈算出的表 → (C, cols)。name：
- `compare_table(C, cols, book)` — 把算出的 C 與書上的表逐格比：{"equal": 全同, "flips": 需要整體變號的 γ 份（書上的相位約定不同）, "max": 最大差}。
- `pair_V(v0: float=1.0, v1: float=0.5, v2: float=0.25, K: float=0.0, W: float=0.0)` — 兩粒子相互作用（36×36，列行依 PAIRS）：直接項（對角，依兩井距離 0、√2、2 取 v0、v1、v2）＋ K·近鄰交換 ＋ W·近鄰成對穿隧。
- `t1u_split(v=None)` — V 對 (T1u, T1u) 能階的一階分裂：用 (6.1.19c) 的耦合係數做出 |γ m⟩ = Σ C_{ij,m}|T1u i⟩|T1u j⟩，⟨γ m|V|γ m⟩ → {γ: 位移}。
- `t1u_split_numeric(v=None, lam: float=0.0)` — 第二種算法：V 限制到 9 維 (T1u)⊗(T1u) 子空間後直接對角化（不用耦合係數）；lam > 0 時改為整個 36×36 的
- `pair_V_invariant()` — V 與所有 (a, a) 對易（48 個），但不與 (1, R1) 對易（(6.1.12)：⟨1,1|V|1,1⟩ ≠ ⟨1,3|V|1,3⟩）。
- `d2_table()` — (6.1.20)：D2 一維 irreps 的乘法表 {(α, β): γ}（由特徵標相乘）。
- `solve_6129(book_d: bool=False)` — (6.1.27b)–(6.1.29)：把 T1⊗T1 耦合矩陣的結構（未知數 a…k）代入 (𝒟^{T1}⊗𝒟^{T1})(R1)·C = C·(A1⊕E⊕T1⊕T2)(R1)（kosher）
- `fs_indicator(S: IrrepSet, a: str)` — Frobenius–Schur 指標 (1/°G)Σχ(g²)（用 𝒟(g)² 的跡）：+1 第一型（實）、0 第二型（複共軛成對）、−1 第三型（必複但與共軛等價）。
- `irrep_type(S: IrrepSet, a: str)` — 第二種算法（共軛檢查）：χ 不全為實 → 第二型；否則解不變雙線性型 𝒟(g)ᵀJ𝒟(g) = J，J 對稱 → 第一型、反對稱 → 第三型。
- `sym_squares(S: IrrepSet, a: str)` — 對稱化與反對稱化平方 (6.2.7)：χ_±(g) = (χ(g)² ± χ(g²))/2 → (對稱的分解, 反對稱的分解)。
- `cg_symmetry(S: IrrepSet, a: str)` — 第二種算法：由 C^{aaγ} 的行看 C_{ij,m} = ±C_{ji,m}（(6.2.7a,b)）→ {γ: +1 對稱 / −1 反對稱}。
- `scalar_cg_check(S: IrrepSet)` — (6.2.2)、(6.2.5)–(6.2.6)：C^{α α* 0}_{ij·} = δ_ij/√ℓ（第一型 α* = α；第二型取共軛的那個 irrep）。
- `unitarity_check(S: IrrepSet, a: str, b: str)` — (6.2.12a,b)：C†C = 1（正交歸一）、CC† = 1（完備）；(6.2.14) 的反關係 𝒟^a⊗𝒟^b = C(⊕𝒟^γ)C†。
- `unit_tensors()` — (6.3.6)：𝐓^γ_m = Σ C^{T1uT1uγ}_{ij,m} x̂_i x̂_j（(6.1.19c) 的書上相位，非 kosher T2）→ {(γ, m): 3×3}。
- `tensor_components(Mt)` — (6.3.13a)：𝒯^γ_m = Σ C_{ij,m}𝒯_{ij}（任何 3×3 張量 → 九個對稱化分量）。
- `tensor_from_components(comp: dict)` — (6.3.13b)：𝒯_{ij} = Σ C_{ij,m}𝒯^γ_m。
- `tensor_transform_check()` — (6.3.5)：𝒱(g)𝐓^γ_m𝒱(g)ᵀ = Σ_{m'}𝒟^γ_{m'm}(g)𝐓^γ_{m'}（48 個 g；非 kosher 的 O_h irreps）。
- `poly_from_tensors()` — 把 (6.3.6) 的 x̂_i 換成座標 x_i：p^γ_m = Σ C_{ij,m}x_ix_j（(6.3.7)–(6.3.9)；T1g 的反對稱積為零）。
- `poly_transform_check()` — (6.3.8)：座標跟基向量一樣變：p_m(𝒱ᵀx) = Σ_{m'}𝒟_{m'm}(g)p_{m'}(x)（在隨機點上比，48 個 g）。
- `o3_labels()` — 1 ⊗ 1 = 0 ⊕ 1 ⊕ 2（O3）↓ O_h：0⁺ → A1g、1⁺ → T1g、2⁺ → Eg ⊕ T2g（RT.o3_to_o）；並用 χ¹(ω)² = χ⁰ + χ¹ + χ² 驗證。
- `stress_examples()` — Fig. 6.3.2(b)／(6.3.33) 的例子 → 每個例子的九個對稱化分量（只列非零的）：
- `face_forces(Tm)` — (6.3.12)：𝐅(j) = 𝒯·x̂_j（立方體第 j 面（+x_j 側）每單位面積受的力；相對的面是 −𝐅(j)）。
- `strain_of_displacement(s_func, h: float=1e-06)` — (6.3.14a)：𝒮_{ij} = ∂s_i/∂x_j（數值微分；均勻應變時與點無關）。
- `sym2_rep(Rm)` — 對稱二階張量（應力、應變）上的 6×6 表示：ρ(g)_{ab} = ⟨e_a, 𝒱 e_b 𝒱ᵀ⟩（Mandel 基底）。
- `SN_rot3(axis, deg)` — 
- `elastic_counts()` — 彈性常數的個數（暴力法）：沒有對稱 81 → 36 → 21；O_h：81 個分量裡 4 個不變量、36 → 3、21 → 3；
- `elastic_counts_chars()` — 第二種算法（張量定理）：Sym²(向量) 的頻率 f^γ → 36 個常數變 Σ(f^γ)²、21 個（互易）變 Σf^γ(f^γ+1)/2。
- `elastic_tensor(kA: float, kE: float, kT2: float, kT1: float=0.0)` — (6.3.26)：k_{hi,jk} = Σ_γΣ_m C_{hi,m}C_{jk,m}k^γ（(6.1.19c) 的係數）→ 3×3×3×3。
- `elastic_from_cartesian(K4)` — (6.3.28)（更正的 (6.3.28)ₓ）：k^γ = Σ C_{hi,m}C_{jk,m}k_{hi,jk}（取 m = 第一個）→ {A1, E, T2}；並回傳 Cartesian 的三個數。
- `moduli(kA, kE, kT2)` — (6.3.30)、(6.3.32)、(6.3.36)、(6.3.43)（精確值可給 Fraction）：B = k^{A1}/3、μ = k^{T2}/2、Y = 3k^Ek^{A1}/(2k^{A1}+k^E)、
- `moduli_numeric(kA: float, kE: float, kT2: float)` — 第二種算法：用 Cartesian 張量直接「做實驗」——等向應變 ε·1 → B = 𝒯_11/(ΔV/V)；剪應變 𝒮_12 = 𝒮_21 = ε → μ = 𝒯_12/(2ε)；
- `spring_model(j, k, l_)` — (6.3.41a–c)：SrTiO₃ 的剛性離子彈簧模型（單位 1/4a）：k^{A1} = j + 4k + 4l、k^E = j + k + l、k^{T2} = 2k + 2l。
- `spring_model_bonds(j: float, k: float, l_: float, a: float=1.0)` — 第二種算法（暴力法）：鈣鈦礦晶格（Ti 在原點、O 在 a·x̂_i、Sr 在 (a,a,a)，晶格常數 2a）每根中心力彈簧的能量 ½κ(d̂·𝒮·d)²
- `anisotropy(c11, c12, c44)` — (6.3.43)：A = (k_{11,11} − k_{11,22} − 2k_{12,12})/k_{12,12}（k_{11,11} = C11、k_{11,22} = C12、k_{12,12} = C44）。
- `c3v_field(g: str, kind: str='E')` — C3v 操作對場的 3×3 作用（SN.C3V 的平面幾何＋z 軸）：極向量 E → 𝒱(g)；軸向量 B（電流環）→ det(𝒱)·𝒱(g)。
- `c3v_field_irreps()` — E → A1 ⊕ E（(6.3.46)）、B → A2 ⊕ E（(6.3.48)）：用 3×3 的跡分解。
- `p3_12(kind: str='B', vec=(1, 0, 0))` — (6.3.47)：P^3_{12} = (2/6)Σ𝒟^E_{12}(g)* g 作用在場上；P^3_{12}B̂₁ = −B̂₂、P^3_{22}B̂₁ = B̂₁（更正的 √3/2）。
- `p3_12_book(s=sp.Rational(3, 2))` — 照印 (6.3.47)（把每個 √3/2 印成 3/2）逐項算 → B̂₂ 的係數（s = 3/2 → −3；s = √3/2 → −1）與 B̂₁ 的係數。
- `fig6311()` — Fig. 6.3.11 的四個式子（更正後）：rE₁ = −½E₁ + (√3/2)E₂、σ₃E₁ = E₁、σ₃E₂ = −E₂；rB₁ = −½B₁ + (√3/2)B₂、σ₃B₁ = −B₁、σ₃B₂ = B₂ …
- `striction_counts()` — (6.3.50)–(6.3.52) 的線性電致／磁致伸縮常數個數（暴力法：對稱 ij 的三階張量 ε_{ij,k} 在群下不變；軸向量多乘 det）：
- `striction_counts_chars()` — 第二種算法：Hom(場, 應變) 的維數 Σ_γ f^γ(Sym²V) f^γ(場)（C3v：Sym²V = 2A1 + 2E）。
- `six_invariants()` — (6.4.8)：V^{(A1g)_1} = |A1g⟩⟨A1g|、V^{(A1g)_2} = Σ|T1u j⟩⟨T1u j|/√3、V^{(A1g)_3} = Σ|Eg j⟩⟨Eg j|/√2（6×6）。
- `six_from_levels(eA, eT, eE)` — (6.4.10)：H = ε^{A1g}V₁ + √3ε^{T1u}V₂ + √2ε^{Eg}V₃ 的第一列 ⇒ H = (εA + 3εT + 2εE)/6、T = −(εA − 3εT + 2εE)/6、S = −(εA − εE)/6。
- `param_count(freqs: dict)` — 參數定理 (6.4.11a)：n = Σ f^α(f^α + 1)/2（Hermitian）。
- `commutant_count(mats, hermitian: bool=True)` — 第二種算法：與所有 Γ(g) 對易的（實對稱）矩陣個數 ＝ 解 Γ(g)XΓ(g)ᵀ = X 的線性方程（暴力法）。
- `xf6_param_counts()` — SF6 型 21 個座標：全部 Σf(f+1)/2 = 11（T1u 三次）；去掉平移、轉動後的 15 維振動空間 = 7（書 p. 496）；兩法。
- `six_dipole_elements()` — 六井的電偶極矩陣元 ⟨γ k|x_i|β j⟩（位置算子對角，井在單位距離、q = 1）：{(γ, k, i, β, j): 值}，只列非零。
- `we_check()` — Wigner–Eckart (6.4.15)–(6.4.17)：六井的數值偶極矩陣元 ＝ 耦合係數 × 約化矩陣元（四方基底，投影法的 C）。
- `we_intensities()` — Fig. 6.4.1 的強度比：極化 1（或 2）時 (T1u → Eg 1):(T1u → Eg 2) = 1:3、極化 3 時 1:0；(6.4.19) 的比 (R_A/R_E)²（本模型 = 1/2）。
- `we_complex_check()` — 〔注〕複數耦合係數時共軛在哪裡：T 群（12 個轉動）裡六井的 T1u → T、Eg → ¹E ⊕ ²E（複的一維）；偶極 T ⊗ T → ¹E 的 C 是複數。
- `lorentz_steady(ws: float, w0: float, gamma: float, A: float=1.0)` — (6.5.5e,f)：穩態 x_S = R cos(ω_s t − ρ)（刺激 A cos ω_s t）→ (R, ρ 度，0–180)。
- `lorentz_transient(ws, w0, gamma, A=1.0, x0=0.0, v0=0.0)` — (6.5.7)–(6.5.8)：暫態 x_T = a e^{−Γt}cos(ω_Γ t − α)，ω_Γ = √(ω0² − Γ²)。用 a cos α、a sin α 兩式（共振時書上的 tan 式是 0/0）；
- `lorentz_closed(t, ws, w0, gamma, A=1.0, x0=0.0, v0=0.0)` — (6.5.6) 的實部：x(t) = R cos(ω_s t − ρ) + a e^{−Γt}cos(ω_Γ t − α)。
- `lorentz_numeric(t, ws, w0, gamma, A=1.0, x0=0.0, v0=0.0)` — 第二種算法：scipy 直接積分 ẍ + 2Γẋ + ω0²x = A cos ω_s t（(6.5.1) 更正的 ẍ）。
- `fig651_panels()` — Fig. 6.5.1 的六幅：[(f_s, R, ρ 度, 最大 |x|（0–10 s）)]。
- `lorentz_trace(fs: float, tmax: float=10.0, n: int=801)` — 畫 Fig. 6.5.1 一幅用的取樣：(ts, 刺激 A cos ω_s t, 響應 x(t))（解析式；n 點）。
- `response(w, w0: float=1.0, gamma: float=0.1, A: float=2.0)` — (6.5.5c)：R e^{iρ} = A/(ω0² − ω² − 2iΓω)（Fig. 6.5.2：ω0 = 1、Γ = 0.1、A = 2 ⇒ S = A/2ω0 = 1）。
- `smith(delta: float, S: float=1.0, gamma: float=0.1)` — (6.5.9a)：近共振 R e^{iρ} ≈ S/(Δ − iΓ)。
- `smith_check(S: float=1.0, gamma: float=0.1)` — Smith 圓 (6.5.10)–(6.5.11)：Δ 變動時 S/(Δ−iΓ) 落在直徑 S/Γ（沿虛軸）的圓上；Γ 變動時落在直徑 S/Δ（沿實軸）的圓上；
- `fig652()` — Fig. 6.5.2（ω0 = 1、Γ = 0.1、A = 2）：Im R 的最大（≈ A/2Γω0 = 10）與 Re R 的極大、極小（在 ω0 ∓ Γ 附近，≈ ±5）、DC 響應 A/ω0² = 2。
- `epsilon(w, w0: float=1.0, wp: float=1.0, gamma: float=0.1, book: bool=False)` — (6.5.21)：ε(ω) = 1 + ω_p²/(ω0² − ω² − 2iΓω)；book=True 照印（虛部分子少了 2）。
- `fig654()` — Fig. 6.5.4（ω0 = ω_p = 1）：ε(0) = 2、截止 ω_c = √(ω0² + ω_p²) = √2；Γ = 0 時 Re ε < 0 恰在 (ω0, ω_c)；幾個點的值。
- `book_examples(eps0: float | None=None)` — §6.5B 的數值例（書上的常數）：α_e（氫，ω0 = 2×10¹⁶）、α_v（30 amu、ω0 = 9.4×10¹³＝500 cm⁻¹）與光頻時的 α_v、
- `rayleigh(blue=4.5e-07, red=7e-07, w0=2e+16)` — Rayleigh 散射 (6.5.32)–(6.5.33)：藍／紅的功率比 = (λ_r/λ_b)⁴（ω ≪ ω0）；含共振因子 |ω0² − ω²|⁻² 的完整 Lorentz 比；
- `radiation_integral()` — (6.5.28)：∫₀^π sin³θ dθ = 4/3（數值）⇒ P = q²ω⁴x²/(6πc³ε0)·cos²。
- `phasor_points(eps: float=0.2)` — Fig. 6.5.8 的響應羅盤（e^{−iωt} 約定：複振幅乘 e^{+iδ} 是落後 δ）：振子落後 ρ、下游響應場再落後 π/2：
- `xf6_selection()` — XF6 的選擇規則（特徵標法）：振動 = 全部 21 − 平移 T1u − 轉動 T1g = A1g + Eg + T2g + T2u + 2T1u；
- `xf6_selection_numeric(qF: float=-1.0, qX: float=6.0, d_bond: float=0.0001)` — 第二種算法（數值）：每個 O_h 同型子空間（SO.xf6_isotypic）裡，剛性離子偶極 𝐩 = Σq_a𝐮_a 的導數、
- `sym_power_chi(S: IrrepSet, a: str, n: int)` — Sym^n(𝒟^a) 的特徵標：Newton 遞迴 n·h_n = Σ_{k=1}^n p_k h_{n−k}，p_k(g) = Tr 𝒟(g)^k。
- `sym_power_chi_monomial(S: IrrepSet, a: str, n: int, seed: int=1)` — 第二種算法：在 n 次單項式基底上直接求 𝒟(g) 的作用矩陣（隨機點上最小平方），取跡。
- `overtone(alpha: str, n: int, S: IrrepSet | None=None)` — α 模的 n 次泛音（Sym^n）的 O_h 分解；u 的 irrep 時宇稱 = u^n（如 T2u：n = 2 → A1g + Eg + T2g、n = 3 → A1u + T1u + 2T2u）。
- `pascal(ell: int, n: int)` — (4.4.64)：ℓ 維 irrep 的 n 次泛音簡併度 C(ℓ + n − 1, n)（ℓ = 2：2, 3, 4…；ℓ = 3：3, 6, 10, 15…）。
- `combination(alpha: str, beta: str)` — 組合頻 α ⊗ β（α ≠ β，沒有對易對稱的刪減）：Fig. 6.6.1(b) 的 Eg ⊗ T1u = T1u ⊕ T2u。
- `henon_heiles_check()` — Hénon–Heiles V = x³ − 3xy²（＝ ρ³cos3φ）在 C3v（σ₃ 沿 x）下不變；3x²y − y³（ρ³ sin 3φ）屬 A2（鏡面變號）。
- `jt_matrix(x1: float, x2: float, j: float=1.0, k: float=1.0, r: float=0.0)` — (6.7.6a)：E⊗e 的 2×2 振電位能矩陣（電子基底 |E1⟩、|E2⟩）。
- `jt_sheets(rho, phi_deg, j: float=1.0, k: float=1.0, r: float=0.0)` — (6.7.8)：ε± = kρ² ± (j²ρ² + 2jrρ³cos3φ + r²ρ⁴)^{1/2}（r = 0 時 kρ² ± |j|ρ）。
- `jt_min(j: float=1.0, k: float=1.0)` — 墨西哥帽（r = 0）的谷底：ρ0 = |j|/2k、深度 ε−(ρ0) = −j²/4k。
- `renner_extrema(j: float=1.0, k: float=1.0, r: float=0.2)` — Renner 項（r ≠ 0）：jr > 0 時下層的三個極小在 φ = 0°, 120°, 240°（ρ = j/2(k−r)、ε = −j²/4(k−r)），鞍點在 60°, 180°, 300°
- `jt_eigvec_track(j: float=1.0, phis=None)` — (6.7.9)：r = 0 時沿谷底繞一圈追蹤下層電子態（數值本徵向量，連續選號）→ (φ 陣列, 向量陣列, 繞完的號 −1)；
- `jt_vibronic_levels(j: float=1.0, k: float=1.0, r: float=0.0, nmax: int=26, count: int=12)` — 振電能階（數值對角化）：H = ½(p₁² + p₂²) + kρ² + j(x₁σ_z − x₂σ_x) + r[(x₁² − x₂²)σ_z + 2x₁x₂σ_x]（ħ = 質量 = 1，
- `jt_radial_levels(l_: float=0.5, j: float=1.0, k: float=1.0, count: int=4, L: float=8.0, N: int=2400, book: bool=False)` — 第二種算法：r = 0 時固定半整數 l 的耦合徑向方程（更正的 (6.7.15)：位能在 ½[⋯] 外；交叉項 ∓il/2ρ²，號不影響能譜）有限差分 →
- `jt_effective(rho, l_: float, sheet: int=-1, j: float=1.0, k: float=1.0, book_fig: bool=False)` — Born–Oppenheimer 的有效位能：(l² + ¼)/2ρ² + kρ² ± jρ（更正後，ħ = 質量 = 1）；book_fig=True 是 Fig. 6.7.5 畫的
- `jt_effective_min(l_: float, sheet: int=-1, j: float=1.0, k: float=1.0, book_fig: bool=False)` — 
- `problem_61()` — 習題 6.1：子群鏈標記的 E⊗E 耦合係數表（投影法、書上的相位約定）：
- `problem_62()` — 習題 6.2（x 沿 C2 軸指向頂點、z 垂直平面的 D3）：(a)(b) 一次：(x, y) ∈ E、z ∈ A2；二次：x² + y²、z² ∈ A1，
- `problem_63()` — 習題 6.3（第 3 章 X3 模型，C3v，四個能階 A1、A2、E、E，六個態；ω 由 SN.six_dof_omega2）：從基態 A1 出發，
- `problem_64()` — 習題 6.4（X4 正方形模型，C4v ≅ D4，質點在 x、y 軸上，σ_v 過質點）：8 個平面座標 = A1 + A2 + B1 + B2 + 2E；
- `problem_65()` — 習題 6.5（Fig. 6.4.1 改成三方 O_h ↓ D3d）：T1u → A2u（沿 v3 = (111)/√3）⊕ Eu（v1, v2），A1g → A1g、Eg → Eg（不分裂）。
- `d6h_group()` — D6h 的 24 個元素：(k, s, i) ＝ I^i·R_z(60k)·C2x^s（s = 1 的是繞方位角 30k° 的 C2：k 偶 C2'（過原子）、k 奇 C2''）→ (名, 3×3)。
- `d6h_chi(ir: str, key: tuple)` — D6h 的特徵標（慣例：B1 對 C2'（過原子）為 +1）：key = (k, s, i)。
- `problem_66()` — 習題 6.6（D6h）：(a) 極向量 z ∈ A2u、(x, y) ∈ E1u；(b) 軸向量 R_z ∈ A2g、(R_x, R_y) ∈ E1g；
- `card_values()` — plan_ch06.md §6 每張卡上的數字與導讀第 6 章的數字（字串；小數照卡上位數）。
- `summary()` — 
- `check()` — 每個上卡片／講義的數字用兩種以上獨立算法核對（約 15 秒）。

## `combkit.sym_rot`

sym_rot.py —— Harter《Principles of Symmetry, Dynamics, and Spectroscopy》（Wiley 1993）第 5 章

常數：`R_`、`IU`、`INV3`、`SIGMA_XY`、`I_Z`、`N_PARAMS`、`O2_LABELS`、`O2_MOVING_SIGMA_MINUS_BOOK`、`DINFH_CLASSES`、`DINFH_IRREPS`、`PAULI`、`EX538`、`EX539`、`FIG535_BOOK`、`_AX`、`GX`、`GY`、`GZ`、`GZ_PROJ_BOOK`、`SMALL_EPS`、`J2_JX_BOOK`、`D1_SYM`、`D32_SYM`、`D2_SYM`、`D2_BOOK`、`D2_TYPOS`、`ROTOR_CARD`、`O_CLASS_ANGLES`、`O_IRREPS`、`O3_O_BOOK`、`SPEC_LABELS`、`COSET_EULER`、`D2_COL_BOOK`、`T2_SUM_BOOK3`、`D_ORBITALS_BOOK`、`D_ORBITAL_POLY`、`X4`、`V4`、`D6_CLASS_ANGLES`、`D6_CLASS_SIZES`、`D6_IRREPS`、`O3_D6_BOOK`、`WHEEL_D6_EVEN`、`WHEEL_D6_ODD`、`WHEEL_O`、`WHEEL_O_START`、`DIMS`、`D6S_AXES`、`D6S`、`D6S_COLS`、`D6S_ROWS`、`_T574`、`D6S_TABLE_BOOK`、`D6S_CHARS`、`D6S_REPS`、`_FULL_CACHE`、`D6S_FREQ_BOOK`、`D6S_TRACE60_BOOK`、`D2S`、`D2S_TABLE_BOOK`、`D2S_DE_BOOK`、`Q_UNITS`、`OS`、`OS_TABLE_522_BOOK`、`OS_CHARS`、`OS_REPS`、`OS_FREQ_BOOK`、`WHEEL_D6_HALF`、`WHEEL_O_HALF`、`WHEEL_O_HALF_START`、`R4_BASIS`、`R4_REG_LZ_BOOK`、`R4_REG_KZ_BOOK`、`U3_G`、`U3_K`、`COULOMB_SHELLS`、`COULOMB_CLOSURES`、`OSC_SHELLS`、`OSC_CLOSURES`、`MAGIC_ATOMIC_BOOK`、`MAGIC_NUCLEAR_BOOK`、`CIRC_T`、`Y_CLASS_ANGLES`、`CARD_EXPECTED`

- `n_params(n: int)` — (5.1.12)：O_n 的參數個數 n(n−1)/2 = n² − n(n+1)/2。
- `o2_rot(phi_deg)` — (5.1.10a)：det = +1 的轉動。
- `o2_refl(phi_deg)` — (5.1.10b)：det = −1；＝ o2_rot(φ)·diag(1, −1) ＝ 對斜角 φ/2 的直線反射。
- `is_orthogonal(M)` — 
- `o2_standing(m: int)` — (5.2.3)：T·diag(e^{imφ}, e^{−imφ})·T† ＝ [[cos mφ, −sin mφ], [sin mφ, cos mφ]]（φ = PHI 符號）。
- `dinfh_chars(gamma_deg)` — Fig. 5.2.2 的 D∞h 特徵標（行 = DINFH_CLASSES）。Σ^± 的 ± 是對鏡面 IR(−γπγ) 的號；橫向 π 轉 R(−γπγ) 的號 ＝ (±)×宇稱
- `dinfh_trace_check(gamma_deg: float=40.0)` — 第二種算法：向量 (x, y, z) ＝ Σ⁺_u ⊕ Π_u、二次式 (x²+y², z², xz, yz, x²−y², xy) ＝ 2Σ⁺_g ⊕ Π_g ⊕ Δ_g 的跡。
- `rz(a)` — 
- `ry(b)` — 
- `rx(a)` — 
- `euler_matrix(a, b, c)` — (5.3.3)、(5.5.76)：R(αβγ) = R(α00)R(0β0)R(00γ) = R_z(α)R_y(β)R_z(γ)（度；最右邊先做）。
- `euler_matrix_sym()` — (5.5.76) 的 3×3（符號 α, β, γ）。
- `euler_from_matrix(Rm)` — 3×3 → (α, β, γ)（度），0 ≤ β ≤ 180（(5.3.2)）；β = 0 或 180 時只有 α ± γ 有意義，取 γ = 0。
- `euler_alt(a, b, c, sign: int=1)` — (5.3.1)：同一個位置的另一組 Euler 角 (α ± 180, −β, γ ± 180)（sign = ±1 選 ±）。
- `axis_vec(phi, theta)` — (5.5.5c)：Darboux 軸 (cos φ sin θ, sin φ sin θ, cos θ)。
- `darboux_matrix(phi, theta, omega)` — R[φθω]（軸角，Rodrigues ＝ 四元數 SN.quat）。
- `darboux_matrix_cranks(phi, theta, omega)` — §5.5A 的五個曲柄：R(φ00)R(0θ0)R(ω00)R(0−θ0)R(−φ00)。
- `darboux_from_matrix(Rm)` — 3×3 → [φ, θ, ω]（0 ≤ ω ≤ 180）。
- `su2_euler(a, b, c)` — (5.4.30)：𝒟^{1/2}(αβγ)（度）。
- `su2_darboux(phi, theta, omega)` — (5.5.1)／(5.5.4)：𝒟^{1/2}[φθω] = cos(ω/2)1 − i sin(ω/2) ω̂·σ。
- `quat_euler(a, b, c)` — Euler 角的四元數 q(z, α)·q(y, β)·q(z, γ)（SN.qmul）；SN.su2(q) ＝ su2_euler。
- `euler_to_darboux(a, b, c)` — (5.5.2) 的閉式：(α,β,γ) → [φ, θ, ω]（0 ≤ ω < 360）。
- `darboux_to_euler(phi, theta, omega)` — (5.5.2) 的反算（取 cos(β/2) ≥ 0、β 可為負：書上 Fig. 5.3.5 的分支）：γ − α = 180 − 2φ。
- `darboux_sequence(phi, theta, omegas)` — Fig. 5.3.5：R[φθω]|000⟩ 隨 ω 連續變化的 Euler 角（SU(2) 分支：β 在 360° < ω < 720° 為負，720° 才回到原狀）。
- `lab_frame_product(steps)` — 依序繞「實驗室」的軸轉：steps = [(軸, 度), …]，先做第一個 ⇒ R = R_n ⋯ R_1。
- `body_frame_product(steps)` — 依序繞「本體」（跟著轉的）軸轉 ⇒ R = R_1 ⋯ R_n（順序反過來，(5.3.5)）。
- `lab_op(Rm)` — 實驗室算符作用在位置態 |S⟩（S = 3×3）：|S⟩ → |R S⟩。
- `body_op(Rm)` — 本體算符 R̄：|S⟩ → |S R⁻¹⟩（＝ 把宇宙反轉，(5.3.7)）。
- `hamilton_example()` — H507 的例子：先 R_x(90°) 再 R_y(90°) ＝ 繞 (1, 1, −1)/√3 轉 120°（(5.5.10) ＝ 四元數 ＝ 半角弧，SN.hamilton_product）。
- `su2_product(t1, t2)` — (5.5.6)–(5.5.10)：R[t2]R[t1]（t = (φ, θ, ω)）→ (cos(ω''/2), ω̂'' sin(ω''/2))（先 t1）。
- `comm(A, B)` — 
- `gen_exp(axis, w_deg)` — e^{ω n̂·𝒢}（(5.4.6)；scipy expm）＝ 繞 n̂ 逆時針轉 ω。
- `gz_projectors()` — (5.4.7)：𝒢_z 的譜分解 {i: 𝒫₊, −i: 𝒫₋, 0: 𝒫₀}（SM.projectors）；e^{ω𝒢_z} = e^{iω}𝒫₊ + e^{−iω}𝒫₋ + 𝒫₀。
- `small_commutator(eps: float=SMALL_EPS)` — (5.4.8)–(5.4.10)、Fig. 5.4.2：R = e^{−ε𝒢y}e^{−ε𝒢x}e^{ε𝒢y}e^{ε𝒢x}（最右先做）。
- `jmat(j, exact: bool=False)` — (5.4.21)–(5.4.25)：基底 m = j, j−1, …, −j（列＝行同序），ħ = 1。→ {Jx, Jy, Jz, Jp, Jm, J2}（numpy 或 sympy）。
- `wigner_d(j, beta_deg)` — (5.4.45)（α = γ = 0）：d^j_{mn}(β)，列 m、行 n（都從 j 到 −j）。Wigner 的公式（整數運算：j + m 等都是整數）。
- `wigner_D(j, a, b, c)` — (5.4.45)：𝒟^j_{mn}(αβγ) = e^{−imα} d^j_{mn}(β) e^{−inγ}（度）。
- `D_expm(j, a, b, c)` — (5.4.28)：e^{−iαJz}e^{−iβJy}e^{−iγJz}（scipy expm）。
- `D_axis(j, axis, w_deg)` — 繞任意軸轉 ω 的 𝒟^j：e^{−iω n̂·J}。
- `D_schwinger(j, beta_deg)` — (5.4.36)–(5.4.44)：Schwinger 的兩個振子。把 (c a↑ + s a↓)^{j+n}(−s a↑ + c a↓)^{j−n} 展開成 a↑、a↓ 的多項式
- `d_sym(j)` — d^j(β) 的符號矩陣（Wigner 公式，cos(β/2)、sin(β/2)）。
- `d2_book_orthogonality(beta: float=0.7)` — 照印的 (5.4.35)：β = 0.7 rad 時 𝒟𝒟ᵀ 的 (1,1) 元（應為 1）。
- `d_symmetry_checks(j, b: float=37.0)` — 習題 5.4.6 的相位對稱（全部數值核對）。
- `sg_probs(j, n, beta_deg)` — |𝒟^j_{mn}(0β0)|²，m = j…−j（Fig. 5.5.2–5.5.5）。
- `sg_amps(j, n, beta_deg)` — 
- `mean_jz(j, n, beta_deg)` — (5.5.18)：Σ m |𝒟^j_{mn}|² ＝ n cos β。
- `cone_angle(j)` — (5.5.17)：(2 arccos(j/√(j(j+1))), 更正的近似 2 arccos(j/(j+½)), 照印的 arccos(j/(j+½)))（度）。
- `cone_theta(j, m)` — Fig. 5.4.4 的不確定角：cos θ^j_m = m/√(j(j+1))（度）。
- `rotor_ops(J)` — |J m n⟩ 空間（(2J+1)² 維，kron(m, n)）的實驗室 J_x,J_y,J_z 與本體（Jahn 反轉）J_x̄,J_ȳ,J_z̄ ＝ 1 ⊗ J_i*（(5.5.45)）。
- `rotor_levels(kind: str, J, **k)` — 數值對角化（(2J+1)² 維）→ [(能量, 簡併度)]。kind：
- `rotor_formula(kind: str, J, **k)` — (5.5.49)、(5.5.52)、(5.5.56)、(5.5.58) 的公式（含簡併度）。
- `asym_matrix_formula(J, A, B, C)` — (5.5.54)：H_asym 在 |J n⟩（n = J…−J）的矩陣（三對角跳 2）。
- `ylm(l, m, theta, phi)` — (5.5.71)：Y^l_m(θφ)（弧度；含 Condon–Shortley 號，與 (5.6.14) 相同）。
- `ylm_from_D(l, m, theta, phi)` — (5.5.65)：Y^l_m(θφ) = √((2l+1)/4π)·𝒟^{l*}_{m0}(φ, θ, ·)（Euler 角 α = φ、β = θ）。
- `legendre(l, x)` — 
- `addition_theorem(l, b_deg, a_deg, th_deg, ph_deg)` — (5.5.75)：(P_l(cos Θ), (4π/(2l+1)) Σ Y*_m(βα) Y_m(θφ))。
- `rotated_ylm(l, m, euler, th, ph)` — (5.5.70a)：Σ_{m'} 𝒟^l_{m'm}(αβγ) Y_{m'}(θφ) ＝ Y_m 在轉回去的點 R⁻¹r̂ 的值（弧度輸入 θ, φ）。
- `chi(j, w_deg)` — (5.6.4)：χ^j(ω) = sin((j+½)ω)/sin(ω/2)（ω = 0 → 2j+1）。
- `chi_exact(j, w_deg)` — Σ_m e^{−imω}（sympy 精確）。
- `o3_to_o(l)` — (5.6.1)、(5.6.5b)：𝒟^ℓ↓O 的頻率 (f^{A1}, f^{A2}, f^E, f^{T1}, f^{T2})（特徵標公式，精確）。
- `o3_to_o_matrices(l)` — 第二種算法：24 個 O 元素的 𝒟^ℓ(g) ＝ e^{−iω n̂·J}（軸角 SO.O_TURNS），P 算子的跡。
- `o3_label(l, parity=None)` — 𝒟^ℓ↓O_h 的 TeX（宇稱 g/u 預設跟 ℓ 的奇偶，如單電子軌域）。
- `invariant_count(k: int)` — (5.6.20)–(5.6.21)：2k 次立方不變多項式的個數，三種算法：
- `d_orbital_states()` — (5.6.9)–(5.6.13)：只對六個陪集代表求和（係數 E：1/3，T₂：1/2），再歸一化。→ {"E1","E2","T2_1","T2_2","T2_3": 5 維向量（m = 2…−2）}
- `d_orbital_projector_full(label: str)` — 第二種算法：對 24 個元素求和 P = (ℓ/24)Σ 𝒟^α_{tt}(g)* 𝒟²(g)，作用在 |2 2⟩。
- `v4_identities()` — (5.6.28) 方括號的兩種寫法、(5.6.29) 的球座標寫法（sympy 化簡為 0）。
- `oct_potential(r, Q: float=1.0, R: float=1.0)` — (5.6.23)：Σ Q/|R r̂_j − r|（六個電荷在 ±x, ±y, ±z）。
- `oct_multipole(r, Q: float=1.0, R: float=1.0)` — (5.6.28)：6Q/R + (35Q/4R⁵)(x⁴ + y⁴ + z⁴ − 3r⁴/5)。
- `multipole_coeffs(Q: float=1.0, R: float=1.0)` — (5.6.25b)：x^ℓ_m = Σ_j (q_j / r_j^{2ℓ+1}) X^{ℓ*}_m(r_j)（ℓ ≤ 4，用 Y^ℓ_m 數值算）。
- `sf6_levels(J, t: float=1.0, B: float=0.0)` — B J² + t(J_x̄⁴ + J_ȳ⁴ + J_z̄⁴ − (3/5)J⁴) 在 |J n⟩（2J+1 維）的能階 → [(能量, O 標記, 簡併度)]，由低到高
- `sf6_clusters(J: int, gap_ratio: float=0.01)` — 大 J 的能階叢（相鄰能階差 < gap_ratio × 總寬度就算同一叢）→ [[標記…], …]（由高到低）。J = 20：
- `o3_to_d6(l, parity: int=1)` — (5.6.37)：𝒟^ℓ↓D6 的頻率（欄 A1 A2 E2 B1 B2 E1）。
- `o3_to_d6_mrule(l)` — 第二種算法（(5.6.37) 的註）：m = 0 → A1（ℓ 偶）或 A2（ℓ 奇）；±m 對依 |m| mod 6：±1,±5 → E1、±2,±4 → E2、3 → B1+B2、0 → A1+A2。
- `d180(N)` — (5.6.39)–(5.6.40)：𝒟^N(0 180° 0) = δ_{n,−m}(−1)^{N+m}。
- `wheel_read(slots, start: int, step: int, dim: int)` — 從 slots[start] 起，每次走 step 格，讀到維度和 = dim 為止（不剛好就 AssertionError）。
- `wheel_d6(J: int)` — 
- `wheel_o(J: int)` — 
- **class `SpinAlgebra`** — 有限轉動群的自旋 ½「射線代數」：元素用 SU(2) 矩陣代表（名稱 → 2×2），乘積 ab = ±c（先 b 後 a）。
  - `.find(M)` — 
  - `.mul(a, b)` — 
  - `.inv(a)` — 
  - `.signed_tex(sg, g)` — 
  - `.table(rows, cols)` — 
  - `.ga_mul(x: dict, y: dict)` — 
  - `.conj_sum(h)` — 
  - `.class_ops()` — 全對易算子：每個 h 的 Σ g h g⁻¹ 除以 °N_h（＝ 每個不同的共軛元素出現一次），去掉 0 與重複。
  - `.trace_char(j)` — χ^j(g) ＝ 𝒟^j(g) 的跡（g 的 SU(2) 代表 → 轉角 ω ∈ [0, 720)）。
- `d6s_table_check()` — (5.7.4) 的 121 個格子逐一和 SU(2) 乘積比對 → 相符的個數。
- `d6s_class_algebra()` — (5.7.8)–(5.7.13)：c2 = h² − h⁴、c3 = h − h⁵；c2² = 2 − c2、c3² = 2 + c2、c2c3 = c3；c3³ = 3c3；冪等元與特徵標。
- `ray_freq(alg: SpinAlgebra, chars_full: dict, j)` — f^α(𝒟^j↓G) = (1/°G)Σ_g χ^α(g)* χ^j(g)（g 的 SU(2) 代表；乘積與號無關）。
- `cn_spin_chars(n: int)` — Fig. 5.7.5：C_n 的自旋表示 χ(h) = −1 的 n 次方根 e^{iπ(2k+1)/n}（h = 繞 z 轉 360°/n 的 SU(2) 代表，hⁿ = −1）。
- `dn_spin_algebra(n: int)` — 
- `dn_ray_irreps(n: int)` — D_n 射線不可約表示的維度：由類代數的維數（非零的全對易算子個數）與 Σℓ² = 2n 定出；書上：n 偶 n/2 個二維，
- `os_table_check()` — 
- `os_class_algebra()` — (5.7.21)、(5.7.23)：c_r = Σr_k − Σr_k²、c_R = ΣR_k − ΣR_k³；c_r² = 8 + 2c_r、c_rc_R = 4c_R、c_R² = 6 + 3c_r、c_R³ = 18c_R。
- `half_correlation(group: str, j)` — 𝒟^j↓D6（E1, E2, E3）或 ↓O（E1, E2, G）的頻率（半整數 j，SU(2) 跡）。
- `half_d6_mrule(j)` — 半整數 j 的 D6：±m 對依 m mod 6：±½ → E1、±3/2 → E3、±5/2 → E2（Fig. 5.7.3 的輪；圖上 E2、E3 的名字對調了）。
- `wheel_d6_half(j)` — 
- `wheel_o_half(j)` — 
- `r4_generators()` — (5.8.15)：4×4 的 L_x, L_y, L_z（前三維）與 K_x, K_y, K_z（第四維）。
- `r4_regular(name: str)` — (5.8.17b)、(5.8.18)：Lie 代數的正則表示 [X, e_b] = Σ_a 𝓡_ab e_a（基底 L_x, K_x, L_y, K_y, L_z, K_z）。
- `r4_ladders()` — (5.8.20a) 更正：M± = L± + K±、N± = L± − K±（L± = L_x ± iL_y）。
- `coulomb_shell(n: int)` — n 殼層（n² 維）：M = J^{(j)} ⊗ 1、N = 1 ⊗ J^{(j)}，j = (n−1)/2；L = M + N、K = M − N（(5.8.21)）。
- `coulomb_energy(n: int, k: float=-1.0, m: float=1.0)` — (5.8.33)–(5.8.34)：−(k²m/2)/(2M² + 2N² + 1) ＝ −(k²m/2)/n²（本系列取 k = −1、m = 1：−1/(2n²)）。
- `coulomb_weights(jm, jn)` — Fig. 5.8.3：𝒟^{j_m j_n} 的權 (L_z, K_z) = (m + n, m − n)。
- `kepler_check(r0=(1.0, 0.0, 0.0), v0=(0.0, 1.2, 0.3), k: float=-1.0, m: float=1.0)` — 古典 Kepler 軌道（數值積分）：ε = r/r − L×p/km 守恆、ε² = 1 + (2H/k²m)L²（(5.8.3)–(5.8.5)）。
- `runge_lenz_poisson()` — 古典 Poisson 括號（sympy）：{ε₁, ε₂} = −(2H/k²m)L₃ ⇒ 量子 [ε₁, ε₂] = iħ{ , } = −i(2H/k²m)L₃（(5.8.10) 第二行）；
- `quantum_xr_p(point=(0.3, -0.4, 0.5))` — (5.8.8) 更正：[x_i/r, p_j]ψ = i(δ_ij − x_i x_j/r²)ψ/r（p = −i∂；用試驗函數 ψ 在一點數值核對 i = 1、j = 1, 2）。
- `quantum_eps_denominator(point=(0.3, -0.4, 0.5))` — (5.8.6a)（對稱化）＝ (5.8.6b) 的分母 km 版；照印的 2km 不相等。→ (km 版誤差, 2km 版誤差)。
- `E3(i: int, j: int)` — (5.8.39)：基本矩陣 𝓔_ij（1 起算）。
- `su3_cartan(N: int=6)` — (5.8.41)–(5.8.42)：H1 = (E11 − E33)/√(2N)、H2 = (E11 − 2E22 + E33)/√(6N)、E_{±1} = E12/√6, E21/√6 …（N = 6）。
- `su3_weights(n1: int, n2: int)` — 𝒟^{n1 n2} 的權重數：列舉形狀 (n1+n2, n2) 的半標準 Young 表（數字 1–3），權 (a1 − a3, (a1 − 2a2 + a3)/√3)
- `su3_dim(n1: int, n2: int)` — 
- `osc_shell(N: int)` — 三維振子第 N 殼層：(n1, n2, n3) 的個數 ＝ (N+1)(N+2)/2、ℓ = N, N−2, …（Σ(2ℓ+1) 相同）、能量 N + 3/2（ħω = 1）。
- `osc_fock_levels(nmax: int=3)` — (5.8.35a)：截斷的 Fock 空間裡 Σa†a + 3/2 的本徵值與重數（ω = 1）。
- `appendix_e_check(j=Fraction(5, 2))` — (E.2)–(E.6)、(E.17)：[J3, J±] = ±J±、[J+, J−] = 2J3、J² = J+J− + J3² − J3 = J−J+ + J3² + J3、⟨m+1|J+|m⟩ = √(j(j+1) − m(m+1))。
- `problem_511(n: int=4, seed: int=5)` — 習題 5.1.1：正交矩陣的列也正交歸一；φ₁·Ψ₁ = (R²)₁₁、φ₁·Ψ₂ = (R²)₁₂；么正矩陣：⟨φ₁|φ₂⟩ = 0、⟨φ₁|Ψ_k⟩ = (R̄R)₁ₖ。
- `problem_512(phi: float=120.0)` — 習題 5.1.2：跡 = 1 + 2cos φ（任何軸）、非正常 −(1 + 2cos φ)；非正交基底 a = e1+e2、b = e1+e3、c = e2+e3 的
- `problem_513()` — 習題 5.1.3：晶格基底裡的跡是整數 ⇒ 1 + 2cos ω ∈ ℤ ⇒ ω = 0, 60, 90, 120, 180°（非正常 −(1 + 2cos ω) 同理）。
- `dn_chars(n: int)` — D_n 的特徵標表（類：E、C_n^p（p = 1…⌊n/2⌋）、C2'、[C2'']）→ (類 [(種類, 角度或撇, 大小)], {標記: 特徵標})。
- `dinfh_to_dnh(n: int)` — 習題 5.2.1：D∞h ↓ D_nh（n 偶：D_n × C_i，標記加 g/u；n 奇：D_n × σ_h，標記加 ′/″）。特徵標算法：D_n 部分用轉角與
- `dinfh_to_dnh_mrule(n: int)` — 第二種算法：Λ = |m|：m ≡ 0 (mod n) → A1+A2（m = 0：Σ⁺ → A1、Σ⁻ → A2，依 C2' 的號 ±·宇稱）；m ≡ n/2 → B1+B2；其他 → E_{min(m, n−m)}；
- `problem_533()` — 習題 5.3.3：(b) 給定矩陣的 Euler 角；(c) 軸角（兩種算法：矩陣的軸角、(5.5.2) 的閉式）。
- `problem_542(a=20, b=50, c=70)` — 習題 5.4.2：𝒟¹(αβγ) ＝ T†R(αβγ)T（T 的行是圓向量 CIRC_T）；跡相等 1 + 2cos ω。
- `D_from_u(j, u)` — 習題 5.4.5：由 𝒟^{1/2}(u) = [[u11, u12], [u21, u22]] 得
- `problem_553()` — 習題 5.5.3(b)：R1²、r1、i1、R1 的 Euler 角 (α, β, γ) 與軸角 [φ, θ, ω]（度；β = 180° 時只有 α − γ 有意義，取 γ = 0）。
- `problem_554()` — 習題 5.5.4：A = 1/2I₁、B = 1/2I₂、C = 1/2I₃；J = 1、2 的能階（(5.5.54) 的矩陣；rotor_levels 數值核對）。
- `problem_555()` — 習題 5.5.5：B(J_x̄² + J_ȳ²) + C J_z̄² 用 (5.5.83b) 換成 B[(J_α − cos β J_γ)²/sin²β + J_β²] + C J_γ²（sympy：差為 0）。
- `problem_561(lmax: int=12)` — 習題 5.6.1：O(3) ↓ D6 到 ℓ = 12（欄 A1 A2 E2 B1 B2 E1）。
- `o3_to_y(l)` — 習題 5.6.2(b)：𝒟^ℓ ↓ I（欄 A, T1, T3, G, H；SO.Y_CHARS）；I_h 的宇稱照 ℓ±。
- `o3_to_y_mats(l)` — 第二種算法：60 個轉動的 𝒟^ℓ 跡（數值，軸角公式 χ^ℓ(ω)）配 Y 的類（轉角 → 類；72° 與 144° 分開）。
- `o3_to_td(l, parity: int)` — 習題 5.6.2(a)：𝒟^{ℓ±} ↓ T_d（欄 A1 A2 E T1 T2）：+ 與 ↓O 相同；− 時 A1↔A2、T1↔T2（T_d 的 IR、Ii 類變號）。
- `o3_to_td_chars(l, parity: int)` — 第二種算法：直接用 T_d 的元素（SO.TD：I·R_k、I·i_k）與 χ^{ℓ±}(IR) = ±χ^ℓ(R)，配 O 的特徵標（T_d ≅ O）。
- `card_values()` — plan_ch05.md §6 每張卡上的數字（字串；小數照卡上位數）。
- `summary()` — 
- `check()` — 每個上卡片／講義的數字用兩種以上獨立算法核對（約 15 秒）。

## `combkit.symosc`

symosc.py —— 對稱群與耦合振盪子：D3、破缺到 C3／C2、四元群 Q8 的數學（numpy；不 import manim）

常數：`OMEGA`、`D3_NAMES`、`_D3_PERM`、`D3_CLASSES`、`D3_CHARS`、`D3_SIZES`、`P_CYC`、`Q8_NAMES`、`_U`、`Q8_REP2`、`Q8_CLASSES`、`Q8_SIZES`、`Q8_CHARS`

- `perm_matrix(p)` — p[j] = 擺 j 被送到的位置：D[p[j], j] = 1。
- `d3_matrix(name: str)` — 
- `K_d3(k0: float, k: float)` — 
- `d3_chars_of(D)` — 
- `decompose(chars, table: dict, sizes)` — 
- `class_of_d3(name: str)` — 
- `projector_d3(irrep: str)` — 
- `class_sum_values(table: dict, sizes)` — 
- `d3_freqs(k0: float, k: float)` — 
- `beat(t: float, k0: float, k: float)` — 
- `v_m(m: int)` — 
- `H_flux(a: float, b: float, phi: float)` — 
- `flux_levels(a: float, b: float, phi: float)` — 
- `gyro_freqs(k0: float, k: float, g: float)` — m = 1：ω² + 2g sinθ_m ω − κ_m = 0 的正根（x ∝ v_m e^{iωt}）。
- `gyro_freqs_numeric(k0: float, k: float, g: float)` — 一階化 [x, v]' = [[0, I], [−K, −G]] [x, v] 的本徵值 iω → 排序後的正 ω。
- `precession(t: float, delta: float)` — cos(θ_j + ω₊t) + cos(θ_j − ω₋t) = 2cos(ω̄t)·cos(θ_j − δt/2)：m = +1 是 v₁e^{iω₊t}、m = −1 是 v₋₁e^{iω₋t}。
- `K_c2(k0: float, k: float, delta: float)` — 
- `c2_levels(k0: float, k: float, delta: float)` — 
- `q8_mul(a: str, b: str)` — 
- `q8_inv(a: str)` — 
- `L(g: str)` — (L(g)x)_h = x_{g⁻¹h}：把擺 h 送到 g·h。
- `R(g: str)` — (R(g)x)_h = x_{h g}。
- `K_q8(k0: float, ki: float, kj: float, kk: float)` — 
- `q8_class(n: str)` — 
- `q8_levels(k0: float, ki: float, kj: float, kk: float)` — 
- `q8_irrep_vector(irrep: str)` — 一維表示：x_h = χ_α(h)。
- `q8_E_basis()` — [(名稱, 向量, m = L(i) 的本徵值, n = R(i) 的本徵值)]；v3 = L(j)v1、v4 = L(j)v2。
- `frobenius_schur(chars, classes: dict, sizes, square)` — (1/|G|) Σ_g χ(g²)。
- `check()` — 
- `main()` — `python utils/symosc.py`、`python -m symosc` 與安裝後的 `symosc-check` 都跑這裡。

## `combkit.threshold_sde`

threshold_sde.py —— 門檻擴散（分段線性 drift、冪次擴散）與近似最大概似估計 AMLE

常數：`TRUE_R`、`TRUE_B`、`TRUE_S`、`GAMMA`、`DT`、`X0`、`N_OBS`、`SAGE_JSON`

- `regime(x, r)` — 第幾段（從 0 算）；門檻本身屬於下面那一段。
- `centres(B=TRUE_B)` — 
- `drift(x, r=TRUE_R, B=TRUE_B)` — 
- `diffusion(x, r=TRUE_R, S=TRUE_S, gamma=GAMMA)` — 
- `simulate(n=N_OBS, r=TRUE_R, B=TRUE_B, S=TRUE_S, gamma=GAMMA, dt=DT, x0=X0, seed=0, substeps=1, floor=1e-10)` — Euler–Maruyama。substeps > 1：每個觀測間隔裡走 substeps 小步（資料比較接近真正的 SDE）。回傳長度 n+1 的陣列。
- `simulate_ensemble(npath, nstep, r=TRUE_R, B=TRUE_B, S=TRUE_S, gamma=GAMMA, dt=DT, x0=X0, seed=0, floor=1e-10)` — 
- `riemann_sums(W)` — 同一條路徑的兩種黎曼和：(Itô＝左端點, Stratonovich＝中點)。極限是 ½(W_T²−T) 與 ½W_T²。
- `phi(k, x, B=TRUE_B, S=TRUE_S, gamma=GAMMA)` — Φ_k(x)＝∫2(β_k0+β_k1 x)/(σ_k² x^{2γ}) dx＝(2/σ_k²)[β_k0 L_{1−2γ}(x)+β_k1 L_{2−2γ}(x)]，L_p＝x^p/p（p＝0 時是 log x）。
- `log_kappa(r=TRUE_R, B=TRUE_B, S=TRUE_S, gamma=GAMMA)` — log κ_k（κ_1＝1）：在每個門檻要求 σ²π 連續。
- `log_stationary(x, r=TRUE_R, B=TRUE_B, S=TRUE_S, gamma=GAMMA)` — 
- `stationary(x, r=TRUE_R, B=TRUE_B, S=TRUE_S, gamma=GAMMA)` — 歸一化前的 π(x)（κ_1＝1）。指數可能很大，要歸一化的請用 stationary_density。
- `stationary_density(r=TRUE_R, B=TRUE_B, S=TRUE_S, gamma=GAMMA, lo=0.05, hi=4.5, n=89001)` — → (x, π, 各段質量)。格點包含每個門檻的兩側（門檻本身算下面那一段，上面那一段從 r+1e-12 開始）。
- `jump_ratios(S=TRUE_S)` — π(r_k⁺)/π(r_k⁻)＝σ_k²/σ_{k+1}²（因為 σ²π 連續，而 x^{2γ} 在門檻兩側相同）。
- `gamma_params(b0, b1, s)` — γ＝1/2：π ∝ x^{a−1} e^{−λx}，a＝2β0/σ²，λ＝−2β1/σ²。回傳 (a, λ)。
- `masses_gamma(r=TRUE_R, B=TRUE_B, S=TRUE_S)` — γ＝1/2 的各段質量（和為 1），用正則化不完全 Gamma 函數 P(a, x)；不做數值積分。
- `two_sigma_ou(s1=1.0, s2=2.0)` — μ＝−x、σ＝s1（x≤0）｜s2（x>0）：π＝A e^{−x²/s1²}（左）、A (s1²/s2²) e^{−x²/s2²}（右）。回傳 (A, 左質量, 右質量)。
- `increments(X, gamma=GAMMA)` — 
- `fit_fixed(X, r, dt=DT, gamma=GAMMA, min_count=50, _pre=None)` — 固定門檻的最大概似。每一段是加權最小平方（權重 w＝X^{−2γ}）：
- `neg2loglik(X, r, B, S, dt=DT, gamma=GAMMA)` — 任意參數的 −2ℓ（Euler 核）。fit_fixed 的解應該讓它最小。
- `candidates(X, grid=30, trim=(0.05, 0.95))` — 門檻候選：把 X_0…X_{q−1} 排序，在第 5% 到第 95% 之間等間隔（照名次）取 grid 個。和 Fortran 的 GridIndex 相同。
- `search(X, K=3, dt=DT, gamma=GAMMA, grid=30, min_count=50, trim=(0.05, 0.95), surface=False)` — 窮舉門檻（照 Fortran 的迴圈順序，嚴格變小才換）。回傳 dict(r, b0, b1, sig, m2ll, n_eval[, surface＝[(r, m2ll 或 nan)]])。
- `search_fast(X, K=3, dt=DT, gamma=GAMMA, grid=30, min_count=50, trim=(0.05, 0.95))` — 和 search 同樣的窮舉，但每組門檻只花 O(K)：把增量照 X_{j−1} 排序後做前綴和，
- `n_params(K)` — K 個門檻：K+1 段各 (β0, β1, σ)，加上 K 個門檻 ＝ 4K+3。
- `aic(m2ll, K)` — 
- `bic(m2ll, K, n)` — 
- `hqic(m2ll, K, n)` — 
- `euler_kernel(x, dt, b0, b1, s, gamma=GAMMA)` — 一步的 Euler 核 N(平均, 變異數)。
- `cross_prob(a)` — 反射原理：布朗運動在一步之內到過 a 個標準差以外的機率＝2(1−Φ(a))＝erfc(a/√2)。
- `mfpt(x, lo, hi, mu, sig2, n=40001)` — 從 x 出發、第一次離開 (lo, hi) 的平均時間（兩端吸收）。mu、sig2 是可以分段的向量化函數。
- `mehler(x, tau)` — 簡諧振子（ħ＝m＝ω＝1）從 ψ0≡1 出發的虛時間演化：(cosh τ)^{−1/2} exp(−x² tanh τ/2)。
- `check(verbose=True)` — 
- `search_count(grid=30, K=3)` — 窮舉要試幾組門檻：C(grid, K)。
- `two_threshold_ou()` — 習題：μ＝−x，|x|>1 時 σ＝1、|x|≤1 時 σ＝2。外段 A e^{−x²}、中段 B e^{−x²/4}，σ²π 連續。回傳 (A, 外段質量, 中段質量)。

## `combkit.tikz_trees`

tikz_trees.py —— 平面樹（有根、子樹有順序）的 TikZ 畫法（純 Python，不需要 manim）

- `plane_tree_layout(pt, dx: float=0.42, dy: float=0.5, center: bool=True)` — 回傳 (preorder, pos)：preorder[v] = (父節點, 深度)，pos[v] = (x, y)；頂點按前序（第一次到訪）編號。
- `plane_tree_prims(pt, dx: float=0.42, dy: float=0.5, labels=True, color: str='cA', label_style: str='font=\\tiny,gray!70!black')` — 平面樹的圖元。labels=True 標前序編號 0,1,2,…；也可以給一個字串或串列（例如 "ijk"）當頂點名稱；False 不標。

## `combkit.tiling_forms`

tiling_forms.py —— 北極圈（tilingart）的數學：Aztec 鑽石的均勻隨機骨牌鋪磚（domino shuffling，Elkies–Kuperberg–Larsen–Propp）、

常數：`DATA`、`GROWTH`、`BOX`、`BOXES`、`KAST_N`、`RECT_MAX`、`DIRS`

- `aztec(n, seed=0)` — 
- `aztec_grid(tiling, n)` — 
- `frozen(G)` — 四個角的凍結區：從鑽石的頂端（N）、底端（S）、右端（E）、左端（W）開始，同方向的格子 flood fill。
- `aztec_count(n)` — 
- `kasteleyn_aztec(n)` — 黑格（x + y 偶數）× 白格；鄰格是橫的給 1、直的給 i。
- `rect_count(m, n)` — 
- `arctic(t)` — 
- `plane_partition(a, b, c, seed=0)` — 均勻隨機（coupling from the past）：從全 c 與全 0 兩個極端同時跑，用同一串亂數，直到相遇。
- `macmahon(a, b, c)` — 
- `lozenges(H, c)` — 平面分割 H（a × b）的立方體堆疊，在等角投影下的三種菱形（頂面、左面、右面）。
- `check()` — 

## `combkit.topo_forms`

topo_forms.py —— apostolart 第二批（Apostol《Mathematical Analysis》2e 第 3 章「點集拓撲」）10 張平面作品（11–20）的數學。純 Python＋numpy、mpmath，附 check()。

常數：`SAGE_JSON`、`INF`、`LP_P`、`SVC_K`、`SVC_LABEL_LEVELS`、`HARM_N`、`ALPHA`、`ORBIT_N`、`CANTOR_K`、`CANTOR_PT`、`LIN_K`、`LIN_HOLE`、`HB_N`、`HB_COVER`、`MET_A`、`MET_R`、`METRICS`、`MET_AREA1`、`PADIC_TRI`

- `lp_norm(v, p)` — 
- `lp_outline(p, m=1600)` — |x|ᵖ + |y|ᵖ = 1 的封閉曲線（超橢圓參數式），p = INF 是正方形。
- `lp_area(p)` — 面積 4 Γ(1 + 1/p)² / Γ(1 + 2/p)（p = INF 時是 4）。
- `lp_area_num(p)` — 第二法：4 ∫₀¹ (1 − xᵖ)^{1/p} dx（mpmath 數值積分）。
- `lp_e1e2(p)` — ‖e₁ + e₂‖_p = 2^{1/p}；p < 1 時 > 2 = ‖e₁‖ + ‖e₂‖，三角不等式不成立。
- `svc_remaining(k)` — 第 k 步之後剩下的 2ᵏ 個閉區間（第 j 步從每段挖掉正中間長 4^{−j} 的開區間）。
- `svc_components(K=SVC_K)` — 前 K 步挖掉的開區間 [(a, b, j)]：第 j 步 2^{j−1} 個，長 4^{−j}。它們就是開集 U = [0,1] − C 的成分區間。
- `simplest_between(lo, hi)` — 開區間 (lo, hi)（0 ≤ lo < hi，Fraction）裡分母最小（同分母取分子最小）的有理數：Stern–Brocot 遞迴。
- `harm_isolation(m, n, N=2000)` — (1/m, 1/n) 到 P 的其他點（m′, n′ ≤ N）的最近距離（暴力），證明它是孤立點。
- `harm_isolation_formula(m, n)` — 最近的鄰居在同一行或同一列：min(1/m − 1/(m+1), 1/n − 1/(n+1))。
- `orbit_gaps(N, alpha=ALPHA)` — n = 1..N 的 nα mod 1 放在圓周（長 1）上，相鄰兩點之間的弧長（依位置排序，從最小的點開始）。
- `gap_exponents(N)` — 每段間隔都是 αʲ：回傳整數 j 的陣列（mpmath 50 位驗證誤差 < 1e−40）。
- `orbit_ngaps(N)` — 
- `bw_points(N=BW_N)` — (cos n, sin 2n)，n = 1..N（落在 8 字形 y = ±2x√(1 − x²) 上）。
- `bw_track(P, depth=BW_DEPTH)` — J₁ = [−1,1]²，之後每次切成 4 塊（閉方塊），取點最多的（同樣多依左下、右下、左上、右上）。
- `cantor_bars(k)` — Cantor 三分集第 k 層的 2ᵏ 個閉區間。
- `cantor_squares(k)` — C_k × C_k：4ᵏ 個邊長 3^{−k} 的閉方塊（左下角）。
- `base3(x, k)` — x ∈ [0,1) 的三進位前 k 位（字串）。
- `in_cantor_level(x, k)` — 
- `lindelof_balls(K=LIN_K)` — 回傳 [(k, 中心 x, 中心 y, 半徑)]（Fraction）：第 k 層的球 B(p; 2^{−k})，p ∈ 2^{−k}ℤ²，
- `lindelof_counts(K=LIN_K)` — 
- `lin_margin(K=LIN_K)` — 證明裡的界：到 U 的邊界距離 d ≥ (1 + 1/√2)·2^{−K} 的點 x，一定被第 K 層以前的某個球蓋住。
- `lin_covered(X, Y, K=LIN_K)` — X, Y 的每一點是否落在某個留下的（開）球裡。
- `lin_dist_boundary(X, Y)` — 
- `union_cover(N)` — (1/n, 2/n)，n = 2..N 的聯集：回傳互斥開區間的串列（應該只有 (1/N, 1) 一段）。
- `greedy_subcover(intervals, a, b)` — 用開區間蓋住 [a, b]：從 a 開始，每次在蓋住目前這一點的區間裡挑右端最遠的。
- `min_subcover(intervals, a, b)` — 第二法：BFS（每一層是「目前蓋到的最右端」，所有區間都試），最少要幾個。
- `covers_closed(intervals, a, b)` — 這些開區間是否蓋住 [a, b]（端點全部檢查：在所有端點與中點上測）。
- `metric_dist(kind, X, Y, a=MET_A)` — 
- `ball_area(kind, r, a=MET_A)` — B(a; r) 的面積（公式）。
- `ball_area_grid(kind, r, n=2000, a=MET_A)` — 第二法：在 [−2, 2]² 的 n×n 格點中心數落在球裡的。
- `vp(n, p=PADIC_P)` — 
- `padic_dist(x, y, p=PADIC_P)` — 
- `padic_digits(n, p=PADIC_P, d=PADIC_D)` — 
- `padic_pos(n, p=PADIC_P, d=PADIC_D, R=1.0)` — 第 k 位數字決定第 k 層往哪個子圓走（最低位最先）：n 落在半徑 R t^d 的小圓中心。
- `padic_discs(p=PADIC_P, d=PADIC_D, R=1.0)` — [(層 k, 餘數 n mod pᵏ, 圓心, 半徑)]：球 {y : |y − n|_p ≤ p^{−k}} = n + pᵏℤ_p。
- `sage_values()` — 和 sage_check/topo_forms_sage.py 同樣的數字，由本模組算。
- `check_sage()` — 
- `check()` — 

## `combkit.topo_letters`

topo_letters.py —— 拓撲字體（topofont）：52 個字母的細骨架，以及粗字母到骨架的形變收縮（numpy＋scipy＋contourpy，不 import manim）。

常數：`W`、`LETTERS`、`GRID`、`_ONE`、`HOMOTOPY`、`BETTI`、`STROKES`

- `graph_betti(ch)` — 
- `degrees(ch)` — 
- `crossings(ch)` — 不同筆畫在端點以外相交的次數；要是 0，字母才是嵌入平面的圖。
- `tube_betti(ch, w=W)` — 只看點陣：粗字母的連通分支數、補集的連通分支數減 1。
- `tube_rings(ch, w=W)` — 粗字母的邊界（封閉折線）；外框逆時針或順時針不拘，後面只用順序。
- `fibres(ch, w=W, ds=0.012, reach=0.9)` — 每條邊界回傳 (B, T)。最近點跳動的地方，往兩邊留一段窗，窗內的目標改沿骨架走過交點。
- `best_fibres(ch, w=W, ds=0.012)` — 試幾個窗長，回傳纖維兩兩不交叉、跳動最小的那組。
- `at_time(B, T, t)` — 
- `check_fibres(ch, w=W, F=None)` — 量測：T 相鄰兩點的最大距離、纖維兩兩交叉的數目、纖維離開粗字母的最大量、T 離骨架的最大距離。
- `extent(ch, w=W)` — 
- `word_layout(word, gap=0.34, space=1.0)` — 回傳 ([(ch, dx)], 總寬)：把字母局部座標加上 dx 就排成一行，左端在 0。
- `letters_dict(w=W)` — 
- `check()` — 

## `combkit.tree_forms`

tree_forms.py —— Butcher 樹林（treeart）的數學：有根樹、樹的階乘 γ(t)、對稱因子 σ(t)、α(t) = n!/(σγ)、

常數：`DATA`、`FOREST_N`、`BIG_N`、`MOSAIC_N`、`COUNT_N`、`CUT_TREE`、`CIRCLE_N`、`METHODS`、`EXPLICIT`

- `key(t)` — 
- `normal(t)` — 
- `trees(n)` — 
- `depth(t)` — 
- `count_trees(n)` — a(n+1) = (1/n) Σ_{k=1}^{n} (Σ_{d|k} d·a(d)) a(n−k+1)。
- `order(t)` — 
- `gamma(t)` — 
- `sigma(t)` — 
- `alpha(t)` — 
- `psi(t, A)` — 
- `phi(t, A, b)` — 
- `method_order(A, b, pmax=7)` — 
- `cuts(t)` — 可容許切法：一組邊（以子節點的路徑表示），任兩條不在同一條從根出發的路徑上。
- `stability(A, b)` — 
- `r_eval(num, den, z)` — 
- `layout(t)` — 根在 (0, 0)，往上長；葉子之間間距 1，父節點在子節點的中間。回傳 (點 list, 邊 list, 寬)。
- `check()` — 

## `combkit.tu_appx`

tu_appx.py —— Tu《An Introduction to Manifolds》附錄 §A–§E 用到的數學（純 Python，不 import manim，也不 import 別的 tu_ 模組）

常數：`PI`、`CENSUS`、`OPEN_HIST3`、`BAD_UNION`、`BAD_INTER`、`GOOD_T`、`SIERP_S`、`SIERP`、`CHAIN_S`、`CHAIN`、`FOUR_S`、`FOUR`、`SEP_S`、`SEP_T`、`TYPES3`、`B353`、`P354`、`Q354`、`HB_TABLE`、`COVER2`、`COVER3`、`ROOT367`、`ANTIPODE`、`COMP_TABLE`、`CL_TABLE`、`COS_STAR`、`COS_L`、`ROOT377`、`A378_INV`、`SQRT378`、`JINV378`、`SPHERE381`、`C381`、`R381`、`T381`、`DEG381`、`M383`、`SV383`、`D1_B4`、`TH388`、`C388`、`A393`、`KER393`、`A394`、`RREF394`、`PIVOT394`、`NULL394`、`TIMES395`、`UNITS`、`Q8`、`SIDE_RIGHT`、`SIDE_P`、`HOPF_BASES`、`A409`、`W409`、`W409R2`

- `subsets(S)` — 
- `is_topology(S, T)` — 
- `all_topologies(n)` — {0..n−1} 上的全部拓撲（n = 4 約 1 秒；場景用 CENSUS 就好）。
- `homeo_classes(n)` — 同胚型的代表（每型取最先遇到的）。
- `closed_sets(S, T)` — 
- `cl(S, T, A)` — 
- `interior(S, T, A)` — 
- `ac(S, T, A)` — 
- `hausdorff(S, T)` — 
- `connected(S, T)` — 
- `components(S, T)` — 分量（Prop A.44：含 x 的所有連通子集之並）。
- `diag_closed(S, T)` — 
- `continuous(f, TX_, TY)` — f：dict；開集的原像都開（Prop A.23）。
- `hasse3()` — (TYPES3, 覆蓋邊 [(i, j)])：i 型某個重排 ⊊ j 型，且中間沒有別的型；由粗到細。場景依開集數分層排。
- `ball_radius(p)` — 橢圓 x²/4 + y² < 1 內的點 p 到邊界的距離（最大內切圓半徑）。
- `path347(s)` — s = 0 在 (1, ¼)；走一圈並往外，s = 1 時離邊界很近（ball_radius → 小）。
- `half_radius(p)` — 
- `in_shrink(x, n)` — 
- `shrink_stop(x)` — x ≠ 0 還在 ]−1/n, 1/n[ 裡的最大 n。
- `enter_n(x)` — x > 0 進入 [1/n, 1] 的最小 n。
- `cof_inter(F, G)` — 
- `cof_union(F, G)` — 
- `zset(fns, R=3)` — 格點 [−R, R]² 上 fns 的公共零點。
- `fq_vanish(f, q)` — f 在 𝔽_q 上處處為 0？（E351：非零多項式也可能處處為 0，Example A.18 要 K 無窮）
- `fq_points(q, n)` — 
- `A_seq(N)` — 
- `isolate(n, e, N=400)` — A = {0} ∪ {1/k} 落在 ]1/n − e, 1/n + e[ 裡的點。
- `cond2(B)` — Prop A.8 (ii)。
- `generated(B)` — 
- `cube_side(n)` — 
- `d354()` — 
- `rat_grid(p, half, den)` — p 周圍 half 內、座標為 k/den 的點（E354 的有理點）。
- `decreasing(Vs)` — U_i = V_1 ∩ … ∩ V_i（區間 (lo, hi)）。
- `is_basis(B, S)` — B 是離散空間 S 的基？（E355）
- `rat_balls(N)` — ℝ¹ 上分子分母絕對值 ≤ N 的有理球數：有理心數 × 正有理徑數。
- `conv(seq, p, T, tail=50)` — 尾巴落在 p 的每個鄰域裡（有限空間、週期序列用）。
- `two_origin_n(eps)` — 雙原點直線：1/n 進入 ε 鄰域的第一個 n。
- `cof_tail(F)` — 余有限 ℝ：x_n = n 從這個 N 起避開有限集 F。
- `rect_inter(U1, V1, U2, V2)` — (U1×V1) ∩ (U2×V2) 與面積。
- `square_half(p)` — 
- `floor_map(x)` — 
- `sierp_maps()` — Sierpiński 到自身的 4 個映射：(f(a), f(b), 是否連續)。
- `delta_x2(p, eps)` — x² 在 p > 0 的 δ = min(1, ε/(2p+1))：|x − p| < δ ⇒ |x² − p²| ≤ 2pδ + δ² < ε。
- `worst_x2(p, d)` — 
- `bend_pt(t, s)` — E360：t ∈ [0, 2π] 的線段（s = 0，水平，t 向右，中點在 (−1, 0)）彎成單位圓（s = 1，f(t) = (cos t, sin t)）。弧長保持。
- `circle_gap(n)` — 
- `r361(c)` — 
- `greedy_cover()` — E361：中心取 1/100 格點，r(x) = (1+x)/10，貪婪往右蓋 [0, 1]。回傳 [(中心, 左端, 右端)]。
- `miss_361(N)` — ]1/2,1[ ∪ … ∪ ]1/N,1[ = ]1/N, 1[ 漏掉的點。
- `d_n(n)` — E362：1/n 的孤立區間半徑。
- `sep_pair(x, p=2)` — E363：K 的點 x 與 p 的分離球：(U_x, V_x)，半徑 (p − x)/2。
- `tube_bound(y)` — 
- `cantor(k)` — 第 k 步的區間 [(a, b)]（Fraction）。
- `L_fun(x, cover)` — L(x) = max_i dist(x, 補集)（E373，覆蓋成員是 (a, b)）。
- `fits(lo, hi, cover)` — [lo, hi] 整段落在某一個成員裡？
- `bisect(f, a, b, n)` — 二分 n 步：回傳 [(a, b, 中點)]（Fraction）。
- `cubic367(q)` — 
- `T367(th)` — 
- `g367(th)` — T(θ) − T(θ+π) = 2cos θ + 0.6 sin θ。
- `sine_pts(x0, x1, per_osc=14)` — sin(1/x) 在 [x0, x1] 的取樣（1/x 等距，所以每個震盪點數相同）。點數 ≈ per_osc × (1/x0 − 1/x1)/2π；x 遞增。
- `x_plus(n)` — 
- `x_minus(n)` — 
- `extrema(eps)` — [ε, 1] 上 sin(1/x) 的極值個數。
- `in_A370(q)` — 
- `in_cl370(q)` — 
- `in_ac370(q)` — 
- `in_int370(q)` — 
- `in_bd370(q)` — 
- `trunc_sqrt2(i)` — √2 截到小數 i 位（Fraction）：a₁ = 1.4、a₂ = 1.41、…
- `iterates(T, x0, n)` — 
- `cobweb(T, x0, n)` — 蛛網折線的頂點：(x0, 0)、(x0, T x0)、(T x0, T x0)、(T x0, T² x0)、…
- `apriori_n(eps)` — 先驗界 Lⁿ/(1−L)·|x₁−x₀| < eps 的最小 n（x₀ = 1）。
- `actual_n(eps)` — 
- `f377(q)` — 
- `frozen377(y, n, a=1.0, A=3.0)` — x ↦ x + (y − f(x))/A：斜率固定 3 的割線台階。
- `newton377(y, n, a=1.0)` — 
- `f378(v)` — 
- `J378(v)` — 
- `frozen378(n)` — 
- `f379(p)` — 
- `slope379(px, py)` — h′ = −f_x/f_y（f_y ≠ 0）。
- `F379(p)` — 
- `g379(u, v)` — 上半部的 F⁻¹ = (u, g(u, v))。
- `blend(s, p, q)` — 畫 F 把圖形拉直時用的線性內插：(1−s)p + s q。
- `patch379(t, w=0.35, mode='y')` — 圓上 (cos t, sin t) 附近的局部圖形：mode "y"：y = h(x)（寬度被 |x| = 1 夾住，趨近 (±1,0) 時寬度 → 0）；mode "x"：x = h(y)，同理。回傳 n×2 陣列或 None。
- `h380(q)` — y³ + y = x 的實根（Cardano）。
- `circle381(t)` — 球面 x²+y²+z²=6 與平面 x+y+z=4 的交圓。t381 給出 (1, 1, 2) 的參數。
- `h381(q)` — 含 (1, 1, 2) 的那支：(y, z) = h(x)，y < z。
- `J381(p)` — 對 (y, z) 的 Jacobian 行列式 2y − 2z。
- `f382(p)` — 
- `G382(p)` — 
- `Ginv382(p)` — 
- `fG382(p)` — 
- `F382(p)` — 
- `rank382(px, py)` — 
- `g382(p)` — 
- `rank_g382(px, py)` — 
- `minors(A, k)` — 
- `rk(A)` — 
- `F_B4(q)` — 
- `compact_closure(a, b)` — M = ]0, 1[：]a, b[ 在 M 中的閉包緊 ⇔ 0 < a 且 b < 1。
- `B385(i)` — ℝ 的基：B₁ = ]−1,1[，B₂ₖ = ]k−1,k+1[，B₂ₖ₊₁ = ]−k−1,−k+1[。
- `prop_c2(m)` — Prop C.2 的演算法跑 m 步：回傳 (i_1..i_m, V_1..V_{m+1})。
- `in_K(q, i)` — M = ℝ，V_i = ]−i, i[：緊環帶 K_i = cl(V_{i+1}) − V_i（i = 0：cl V₁，修正版才有）。
- `in_O(q, l)` — 開環帶 O_ℓ = V_{ℓ+2} − cl(V_{ℓ−1})，V₋₁ = V₀ = ∅。
- `f_tu(u)` — 
- `g_tu(u)` — 
- `bump(u, a=0.5, b=0.9)` — 書 §13 的 ρ（畫面寫 β）：|u| ≤ a 為 1，|u| ≥ b 為 0。
- `psi(q, n)` — 
- `sum_psi(q)` — 
- `phi(q, n)` — 
- `psi_norm(q, n, s)` — 由 ψ_n（s = 0）到 φ_n = ψ_n/Σψ（s = 1）的連續內插；分母 (1−s) + sΣψ 恆正。
- `psi388(th, k)` — 
- `rho388(th, k)` — 
- `rho_A(q)` — 
- `rho_B(q)` — 
- `V390(i)` — M = ]0, 1[：V_i = ]1/(i+2), 1 − 1/(i+2)[（i ≥ 1），否則空。回傳 (a, b) 或 None。
- `O390(q, l)` — q ∈ O_ℓ = V_{ℓ+2} − cl(V_{ℓ−1})？
- `mult390(q, L=None)` — 
- `count133(q, N)` — Example 13.3 風味：r = a/n ∈ [0, 2]、n ≤ N 的 ]r − 1/n, r + 1/n[ 含 q 的個數。
- `c391(v)` — W = span(1, 2) 的不變量 c(x, y) = y − 2x。
- `comp_point(d, c)` — span(d) 與 coset c(x, y) = c 的交點：(點, 參數 t)。
- `mat_vec(A, v)` — 
- `rowops394()` — [(說明, 矩陣)]：R₂−2R₁、R₃−R₁、R₄−3R₁，再 R₃−R₂、R₄−R₂。
- `coords395(q)` — ℝ⁴ 在基 w₁ = (1,1,0,0)、w₂ = (0,1,1,0)、v₁ = e₃、v₂ = e₄ 下的座標。
- `mod395(p)` — p(t) 除以 t²+1：(商, 餘)。
- `decomp397(v)` — ℝ³ = xy 平面 ⊕ span(1,1,1)：v = a + s(1,1,1)，回傳 (a, s)。
- `perp_decomp(v, w)` — v = t·w + (v − t·w)，正交分解（有限維）。
- `phi398(q)` — φ(x) = Σ xᵢ 2^{−i}（i 從 1 起）。
- `witness398(v)` — 有限支撐 v ≠ 0：i 是最後非零位（0 起算），e_i − 2e_{i+1} ∈ W 且與 v 內積 = v_i ≠ 0。回傳 (w, 內積)。
- **class `Quat`** — q = a + i b + j c + k d；係數可以是 int、Fraction、float、sympy。
  - `.conj(s)` — 
  - `.n2(s)` — 
  - `.inv(s)` — 
  - `.t(s)` — 
  - `.close(s, o, tol=1e-09)` — 
- `left_mul_cycle(g, start=ONE)` — start, g·start, g²·start, …（回到 start 為止）：Q₈ 上左乘 g 的循環。
- `uv(q)` — q = u + j v：u = a + i b，v = c − i d（p. 356）。
- `from_uv(u, v)` — 
- `mat_q(q)` — ℓ_q 在基 1、j 下的矩陣 M_q = [[u, −v̄], [v, ū]]（第一直行 (u, v)ᵀ）。
- `qmat_mul(A, B)` — 
- `qmat_conjT(A)` — 
- `qinner(x, y)` — ⟨x, y⟩ = Σ x̄ⁱ yⁱ：共軛第一變數（§E.3）。
- `from_axis(n, theta)` — cos(θ/2) + sin(θ/2)(n₁ i + n₂ j + n₃ k)，n 自動單位化。θ 是弧度。
- `rot(q, v)` — q v q⁻¹，v = (x, y, z) 當純四元數。
- `rot_matrix(q)` — v ↦ q v q⁻¹ 的 3×3 矩陣（q 單位）。
- `axis_angle(q)` — 單位 q 的 (軸, 角 θ)：q = cos(θ/2) + sin(θ/2)n，θ ∈ [0, 2π]。
- `seq_rotation(s, steps)` — 依序做 steps = [(軸, 角), …]（空間固定軸）；s ∈ [0, 1] 均分給各步。回傳到 s 為止的 3×3 矩陣與當時的四元數。
- `slice_quat(p)` — S³ 的截面 S²：p = (x, y, z) ↦ z + i x + j y。北極 (0, 0, 1) 是 q = 1，南極是 q = −1。
- `shrink_loop(s, n=81)` — T3403 第 5 段：截面 S² 上過北極的圈（n×3 陣列，由北極出發回到北極）。s = 0 是大圓 cos φ + j sin φ，也就是繞 j 轉 720°（經過 −1）；
- `stereo(q)` — S³ − {−1} → ℝ³，由 −1 投影：(b, c, d)/(1 + a)；q = 1 ↦ 原點。
- `hopf_fiber(q0, n=64)` — {q₀ e^{it}} 的球極投影（n 個點；右乘 e^{it} 沿這些圓走）。q₀ 的圓不可過 −1。
- `r_j(q)` — q ↦ q j：(u, v) ↦ (−v̄, ū)。
- `inner_parts(x1, x2, y1, y2)` — E.5：⟨x, y⟩₁ = x̄₁ᵀy₁ + x̄₂ᵀy₂、⟨x, y⟩₂ = x₁ᵀy₂ − x₂ᵀy₁（複向量）。
- `h_to_c(A)` — ℍ^{n×n} → ℂ^{2n×2n}：A = U + jV ↦ [[U, −V̄], [V, Ū]]（Problem E.2）。
- `J_n(n)` — 
- `random_sp2(seed=0)` — Gram–Schmidt 造一個 Sp(2) 元素（Quat 的 2×2）。
- `dim_sp(n)` — {X ∈ ℍ^{n×n}：X̄ᵀ = −X} 的實維數（線性代數算的）。
- `dim_u_cap(n)` — 𝔲(2n) ∩ 𝔰𝔭(2n, ℂ) 的實維數（Thm E.3 的另一邊）。
- `A_JA_detJ(A)` — AᵀJA − (det A)J（2×2）；Problem E.3(a) 說它恆為 0。
- `check()` — 

## `combkit.tu_ch3`

tu_ch3.py —— Tu《An Introduction to Manifolds》第 3 章（§8–§14）用到的數學（純 Python，不 import manim）

- `pushforward(F, p, v)` — 
- `pushforward_curve(F, p, v, h=1e-06)` — 
- `polar_jacobian(r, th)` — 
- `polar_basis(r, th)` — 
- `change_of_basis(J, a)` — 
- `velocity(c, t, h=1e-06)` — 
- `expm_taylor(X, n=30)` — 
- `det_differential(A, X)` — 
- `det_along_curve(A, X, t)` — 
- `left_mult_differential(g, X)` — 
- `rank_at(F, p, tol=1e-06)` — 
- `classify_map(F, p)` — 
- `grad_num(f, p, h=1e-06)` — 
- `is_regular_point(f, p, tol=1e-06)` — 
- `level_tangent_basis(grad)` — ℝ³：與 grad 垂直的一組單位正交基。
- `sphere_adapted(p)` — 在 z ≠ 0 處：(x, y, z) ↦ (x, y, x²+y²+z²−1)。S² 對應第三座標 = 0。
- `sl_regular(A)` — det: GL(n) → ℝ 在 A 的 Jacobian（n²×1）的秩：cofactor 矩陣不全 0 即 1。
- `figure_eight(t)` — 
- `cusp(t)` — 
- `rank_curve(c, t, tol=1e-06)` — 
- `constant_rank_example(u, v)` — 
- `tm_transition(trans, x, a)` — 
- `circle_chart_transition(t, a)` — 
- `stereo_tm_transition(u, a)` — 
- `mobius_transition(s)` — 兩塊 U_1、U_2 的交集有兩段：一段 g = +1、另一段 g = −1；s > 0 表前者。
- `g_step(t)` — 
- `h_ab(x, a, b)` — 
- `rho_ab(x, a, b)` — 
- `sigma_nd(x, a, b)` — 
- `pou_circle(th)` — S¹ 上：ρ_1 支撐避開 θ = π，ρ_2 支撐避開 θ = 0：ρ_1 = h(1/2 + (cos θ)·2)…用 smooth_step 做。
- `integral_curve(X, p, T, n=400)` — 
- `flow(X, p, t, n=400)` — 
- `rotation_flow(p, t)` — 
- `scale_flow(p, t)` — 
- `x2_flow(x, t)` — dx/dt = x²：x(t) = x_0/(1 − t x_0)；x_0 > 0 時在 t = 1/x_0 爆掉。
- `lie_bracket(Xc, Yc, variables)` — 
- `jacobi_check(X, Y, Z, variables)` — 
- `flow_commutator(X, Y, p, t, n=200)` — 
- `pushforward_field(F, Finv, X)` — 
- `screen_numbers()` — 
- `check()` — 

## `combkit.tu_ch4`

tu_ch4.py —— Tu《An Introduction to Manifolds》第 4 章（§15–§16）用到的數學（純 Python，不 import manim）

常數：`I2`、`J`、`N`、`S`、`X0`、`H`、`E`、`F`

- `R(t)` — 
- `mat_tex(A, nd=4)` — 實矩陣 → LaTeX pmatrix 字串（整數不帶小數點）。
- `mat_tex_frac(A, den=1000)` — 實矩陣 → LaTeX pmatrix 字串（有理數用 \tfrac）。
- `frob(X)` — 
- `left_mult_vec(g)` — 
- `circle_mult(z1, z2)` — 
- `M(z)` — 
- `torus_add(p, q)` — 
- `on_differential(A, X)` — 
- `on_differential_rank(A)` — 
- `on_solve(A, B)` — 
- `dim_sym(n)` — 
- `dim_o(n)` — 
- `dim_table(ns=(1, 2, 3, 4))` — 
- `torus_segments(m, n)` — t ∈ [0,1] 的 (mt, nt) 摺回單位方格：回傳 [((x0,y0),(x1,y1)), ...]，端點用 0/1 表示邊界。
- `frac_gap(alpha, N_pts)` — 
- `near_returns(alpha, qs)` — 
- `expm(X)` — 
- `exp_partials(X, m)` — 
- `exp_partial(X, m)` — 
- `term_norms(X, k_max)` — 
- `tail_bound(X, m, l)` — 
- `exp_rotation_spiral(t, m)` — 
- `bch_error(A, B, t, corrected=False)` — 
- `det_exp_trace(X)` — 
- `det_diff_identity(X, h)` — 
- `det_diff_at(A, Y, h=1e-05)` — 
- `eigs_sum(X)` — 
- `det_poly(X)` — 
- `mu_diff(a, b, X, Y)` — 
- `iota_diff(a, Y)` — 
- `hyperboloid_point(u, v)` — 
- `sym_slice(Mx)` — 
- `left_field(g, A)` — 
- `right_field(g, A)` — 
- `bracket(A, B)` — 
- `jacobi_sum(A, B, C)` — 
- `field_bracket_symbolic(A, B, right=False)` — GL(2) 上左（right=True 時右）不變場 Ã、B̃ 的括號：回傳 sympy 矩陣 [[C^{ij}(x)]]，即 [Ã, B̃]x_ij。
- `group_commutator(A, B, t)` — 
- `comm_limit(A, B, t)` — 
- `hat(v)` — 
- `vee(A)` — 
- `cross(v, w)` — 
- `book_so3(a)` — 書 p. 179 的形式：第一列 0, a1, a2；第二列 −a1, 0, a3。
- `phi_book(A)` — Problem 16.12：φ(A) = (a1, −a2, a3)。
- `sl2_coords(X)` — 
- `ad_matrix(X)` — 
- `Ad(a, Y)` — 
- `su2_basis()` — 
- `su2_to_so3(U)` — Ad(U) 在基 e_1, e_2, e_3 下的矩陣（𝔰𝔲(2) 的內積 ⟨X, Y⟩ = −2 tr(XY)，e_k 是么正基）。
- `su2_rotation(theta)` — 
- `quat_mult(p, q)` — 
- `screen_numbers()` — 
- `check()` — 

## `combkit.tu_ch5`

tu_ch5.py —— Tu《An Introduction to Manifolds》第 5 章（§17–§20）用到的數學（純 Python，不 import manim）

常數：`XY`、`XYZ`

- `clean(a)` — 
- `add(a, b, cb=1)` — 
- `scale(f, a)` — 
- `fn(f)` — 
- `dx(i)` — 
- `wedge(a, b)` — 
- `d(a, xs=XYZ)` — 
- `iota(X, a)` — 
- `lie(X, a, xs=XYZ)` — 
- `vf(X, f, xs=XYZ)` — 
- `bracket(X, Y, xs=XYZ)` — 
- `ev(a, vecs)` — 
- `pull(a, F, ys, us)` — 
- `same(a, b)` — 
- `at(a, xs, p)` — 
- `tex(a, names=('x', 'y', 'z'))` — 
- `circle_table(t)` — 
- `line_integral(P, Q, c, a, b, h=1e-06)` — 
- `winding(c, a=0.0, b=2 * math.pi)` — 
- `area_ratio(F, p, h=0.0001)` — 
- `stereo_inv(u, v)` — 
- `sphere_coeff(u, v)` — 
- `psi(s)` — 
- `rot(t, p)` — 
- `dil(t, p)` — 
- `nl(t, p)` — 
- `pushback(flow, Y, p, t, h=1e-06)` — 
- `lie_quotient(flow, Y, p, t)` — 
- `fig201(flow, Y, p, ts=(1.0, 0.5, 0.1, 0.01))` — 
- `true_jac(t)` — 
- `book_jac(t)` — 
- `pendulum(T, q0=1.0, p0=0.5)` — 
- `energy(q, p)` — 
- `global_lie(X, Ys, a, xs, p)` — 
- `global_d1(a, X, Y, xs, p)` — 
- `global_d2(a, Ys, xs, p)` — 
- `homotopy(a, xs)` — 
- `screen_numbers()` — 
- `check()` — 

## `combkit.tu_ch6`

tu_ch6.py —— Tu《An Introduction to Manifolds》第 6 章（§21–§23）用到的數學（純 Python，不 import manim）

常數：`S1`、`OMEGA`、`VOL`

- `det(*vs)` — 
- `change_basis(v, u)` — 
- `line_det(v, u, t)` — 
- `reverse_sign(n)` — 
- `mobius(t, s=0.0)` — 
- `mobius_frame(t)` — 
- `s1_jac(i, j, t, flip=(1, 1, 1, 1))` — 
- `stereo_det(u, v)` — 
- `atlas_signs(a1, a2)` — 
- `rp_det(n, u)` — 
- `rp_orientable(n, samples=60, seed=1)` — 
- `B(t)` — 
- `sigma(q)` — 
- `classify(A, p, S=lambda *a: True, r=0.001)` — 
- `disk_ds(X, p)` — 
- `bdry_sign(n)` — 
- `bdry_sign2(n)` — 
- `sphere_form(n)` — 
- `lower_upper(f, n, xr=(0.0, 1.0), yr=(0.0, 2.0))` — f 兩個變數都遞增：每格的 inf、sup 在左下、右上角。
- `thomae_upper(n)` — 
- `disk_cells(N)` — 閉圓盤的下和、上和：L 數含於圓盤的閉格，U 數碰到圓盤的閉格（用整數算，0.6² + 0.8² = 1 這種恰好碰圓的格子才準）。
- `chart_integrals()` — 
- `pou_s1(a_, b_, coef=lambda th: 1.0)` — 
- `param_int(a, F, ys, us, box)` — ∫_box F^*a：a 是 k-形式（k = len(us)），box 是 [(下, 上), …]，順序同 us；回傳 sympy 值。
- `hill_stokes()` — 
- `mobius_edge_winding()` — 
- `loop_table()` — 
- `check()` — 

## `combkit.tu_ch7`

tu_ch7.py —— Tu《An Introduction to Manifolds》第 7 章（§24–§29）用到的數學（純 Python，不 import manim）

常數：`PI`、`OM0`、`TAU0`、`OMEGA`、`OM269`、`PATHS`、`TAU1`、`WINDING`、`C273`、`MAPS`、`T2_CRIT`、`TRI_D0`、`DB`、`DA`、`SN_I`、`SN_J`、`SN_BETA`、`MV_I`、`MV_J`、`MV_D`、`CHI_TABLE`、`PLATONIC`、`SEVEN_TORUS`、`RP2_TRIS`、`BETTI`、`BETA_T`、`BETA_K`、`BOOK_OCTAGON`、`WORDS`、`WORD_EXPECT`

- `Q(f, a, b, **kw)` — 
- `line(a, c, lo=0, hi=1)` — 
- `path_pt(i, s)` — 
- `run269(i, s)` — 到參數 s 為止的 (∫ω, ∫ω₀)：恰當的那個只看端點 x²y，ω₀ 的三條是 0、2s³/3、2s⁵/5。
- `tau_form(p=(0, 0))` — 
- `f270(px, py)` — 
- `tau_vec(q)` — 
- `grad270(q)` — 
- `period(P, Q_, g, T=2 * PI, h=1e-06, N=20000)` — ∮_g P dx + Q dy；g:[0, T] → ℝ² 閉曲線（週期梯形法，對光滑閉曲線指數收斂）。P、Q 接受 numpy 陣列。
- `period_tau(g, c=(0.0, 0.0), T=2 * PI)` — 
- `winding(g, p=(0.0, 0.0), T=2 * PI)` — 
- `run_winding(g, p, ts)` — g(ts) 相對於 p 的累計轉角 / 2π（ts 要夠密，相鄰兩點的轉角 < π）；箭頭追曲線的計數器用它。
- `limacon(s)` — 
- `eight(s)` — 
- `eight2(s)` — 
- `loop276(s)` — 
- `circle_at(c, r)` — 
- `dzz_ellipse(N=4000)` — 
- `f273(s)` — 
- `g273(s)` — 
- `primitive(f, s)` — 
- `gap(f)` — 
- `theta1(px, py)` — 
- `theta2(px, py)` — 
- `pull_degree(F)` — F*τ₀ = mτ₀ 的 m（不是倍數就 None）。
- `e280()` — E280：α∧(β + dg)、g = sin2πx cos2πy/2π。回傳 (dg 的修正項 α∧dg, d(gα), [0,1]² 上的積分)。
- `f282(s)` — 
- `df282(s)` — 
- `components_xy1()` — ℝ² − {xy = 1} 的分量數：加粗的雙曲線拿掉後數格點連通塊（E271）。
- `rank(M)` — 
- `exact_at(f, g)` — A –f→ B –g→ C 在 B 正合：gf = 0 且 rank f + rank g = dim B。f 的行數 = dim B。
- `alt_sum(dims)` — 
- `rank_chain(dims)` — E299：正合列 r_k = dim A_k − r_{k−1}；最後一個必為 0。
- `H_dims(ds, dims)` — dims[k] = dim C^k，ds[k]: C^k → C^{k+1}（長度 len(dims) − 1）。
- `closure(maxsimp)` — 
- `coboundary(lo, hi)` — 
- `betti(tris)` — 
- `poly_complex(N)` — 
- `a_of_t(s)` — E288：c = (0, 1)，b_t = (0, 1, t)，a_t = db_t = (1, t−1, −t)。
- `dpsi(q)` — 
- `dsigma(q)` — 
- `rho_U(a, w=PI / 8)` — 
- `rho_V(a, w=PI / 8)` — 
- `drho_U(a, w=PI / 8)` — 
- `in_arc(a, arc)` — a 在弧 arc = (lo, hi) 內（mod 2π）。
- `fV_s1(a)` — E294：f = (1 於 A, 0 於 B) 的 f_V：A 上是 ρ_U，V 其餘是 0。只在 V 上有定義（否則 None）。
- `fU_s1(a)` — f_U：A 上是 ρ_V，U 其餘是 0。只在 U 上有定義（否則 None）。
- `dstar_form(p, q, a, w=PI / 8)` — d*(p, q) 的代表 α = c(θ)dθ 的係數：p ρ_U' 於 A、q ρ_U' 於 B。
- `dstar_period(p, q)` — 
- `dstar_num(p, q, w=PI / 8)` — 
- `gbar295(T)` — E295：ḡ(T) = ∫₀ᵀ (鼓包 − 1/2π)：鼓包只在 A，積到 T 是 ρ_U(T)（T ≤ 13π/8 前）；T 之後保持 1。
- `theta_U(a)` — 
- `theta_V(a)` — 
- `zeta296(a)` — 
- `h_U(a)` — 
- `h_V(a)` — 
- `theta_slit_U(px, py)` — 
- `theta_slit_V(px, py)` — 
- `rho_V_line(q, c=0.0)` — 
- `rho_U_line(q, c=0.0)` — 
- `f290(q)` — 
- `fV290(q, c=0.0)` — V = (−1, ∞)：ρ_U f 零延拓；x ≥ ½ + c 全 0。
- `fU290(q, c=0.0)` — U = (−∞, 1)：ρ_V f 零延拓；x ≤ −½ + c 全 0。
- `wrong291(q)` — 
- `dstar_s2()` — 
- `dstar_torus()` — 
- `dstar_punct()` — 
- `chi(h)` — 
- `seven_label(m, n)` — 三角格子 (m, n) 的標號 m + 3n mod 7：(m,n), (m+1,n), (m,n+1) 與 (m+1,n), (m,n+1), (m+1,n+1) 正好是 SEVEN_TORUS 的三角形。
- `naive303(q, s)` — E303 直接接：F₁(x, 2t) 再 F₂(x, 2t−1)，接點折角。
- `G303(q, s)` — 
- `dG303(q, s)` — G 對 t 的導數（畫速度曲線用；x = 3 時峰值 12、24）。
- `H304(p, s)` — 
- `H_zero(r)` — 
- `scale305(r, s)` — 
- `F305(p, s)` — 
- `tstar305(r)` — 
- `F_a(p, s)` — 
- `F_b(p, s)` — 
- `F308(q, s, p)` — 
- `flux(c, R, c0=(0, 0, 0), n=120)` — Φ（心在 c0 的立體角形式）在心 c、半徑 R 的球面上的通量（E310、E330）。
- `g312(s, phi=0.5)` — E312：cos²(t+φ) − cos²t = g'，g = ¼(sin(2t+2φ) − sin 2t)。
- `f313(a, s)` — 
- `mv_torus(beta)` — E314、E316：回傳 (h¹, h²)；α 恆為 BETA_T。
- `h_torus(n)` — 
- `period_pq(p, q)` — E318：ω = 2α − β + dg 在 (p, q)-環上的週期，= 2p − q（dg 沒有貢獻）。
- `edge_periods(p, q)` — 方形 a, b, a⁻¹, b⁻¹ 四邊的週期讀數；閉形式週期 (p, q)，和為 0（Lemma 28.3 在環面上的樣子，本系列的例子）。
- `cat(px, py)` — 
- `residues321()` — E321：ω = τ_a − τ_b，a = (−1, 0)，b = (1, 0)：繞 a、繞 b、半徑 5 大圓的週期。
- `punct_periods(pts, loops)` — E328、E329：週期矩陣 ∮τ_p/2π：列 = 迴路，行 = 孔。
- `genus(g)` — 
- `punct_genus(g)` — 
- `hs(n)` — 
- `rn_minus(n, k)` — 
- `word(s)` — 'c-b a b- a- d c d-' → [('c', −1), ('b', 1), …]。
- `splice(w, lb, v)` — 把 w 裡的邊 lb 換成一串邊 v（E325：沿 e 貼回）。
- `word_vertices(w, upto=None)` — 多邊形第 i 個頂點（邊 i 的讀序起點）所屬的類別編號；類別數就是目前的 V。upto：動畫逐對黏合時用。
- `word_complex(w)` — 回傳 ((V, E, F), [h⁰, h¹, h²])。d⁰ = 邊端點差，d¹ = 字中各字母指數和。
- `K_op(a, n, tv=t)` — Tu 的 K：a 的座標是 x₀…x_{n−1}, t（t 的指標 = n，排序後 dt 在最後）。dx^J∧dt = (−1)^{|J|} dt∧dx^J 先換到左邊。
- `restrict(a, n, tv, val)` — i_val^*：丟掉含 dt 的項，代 t = val。
- `K_iota(a, n, tv=t)` — 內蘊公式 ∫₀¹ i_t^* ι_{∂t}（E336；ι 塞第一格，所以與「dt 在左」同一約定）。
- `hP(a, xs, p=None)` — Poincaré 算子 P = K∘F*，F(x, t) = p + t(x − p)；dP + Pd = 1 − c_p^*（E337–E340）。
- `cone_ops()` — E333：實心三角形的 d⁰、d¹、K¹、K²、ε。Kd = 1 − ε（C⁰）；dK + Kd = 1（C¹）；dK = 1（C²）。
- `g344(a)` — 
- `Theta344(a)` — 
- `dg344(a)` — 
- `ellipse344(a, s)` — 
- `g_U(a)` — E345：= 1 於 supp ρ_U = [3π/8, 13π/8]，支撐 [5π/16, 27π/16] ⊂ U。
- `g_V(a)` — 
- `P337(q)` — E337：Pω(q) = q₁²q₂ + q₁q₂²，等於 ω 沿線段 0 → q 的線積分。
- `Ptau(q, c=(1.0, 0.0))` — E341–E342：τ₀ 沿線段 c → q 的積分（線段不過原點時）。
- `flow_K(p)` — E346：K Φ*(x dy) = ∫₀¹ (x cos t − y sin t)² dt。
- `check()` — 

## `combkit.tu_core`

tu_core.py —— Tu《An Introduction to Manifolds》第 1、2 章（§1–§7）用到的數學（純 Python，不 import manim）

常數：`XYZ`

- `flat(x)` — 
- `flat_poly(k)` — f^{(k)}(x) = p_k(t) e^{-t}，t = 1/x。遞迴：p_{k+1}(t) = t²(p_k(t) − p_k'(t))。回傳係數 list（t^0 起）。
- `flat_deriv(x, k)` — 
- `smooth_step(x, a=0.0, b=1.0)` — C^∞ 階梯：f(s)/(f(s)+f(1−s))，s = (x−a)/(b−a)；這是 Tu §13 的 bump 函數做法的一維版本。
- `bump(x, a, b, c, d)` — 
- `cbrt_examples()` — x^{1/3}：在 0 的差商 h^{1/3}/h = h^{-2/3} → ∞；g = (3/4)x^{4/3}，g' = x^{1/3} 連續、g'' = (1/3)x^{-2/3} 在 0 爆掉。
- `taylor_g(f_grad, p, x)` — Lemma 1.4：g_i(x) = ∫_0^1 ∂_i f(p + t(x − p)) dt；f_grad(pt) 回傳梯度（長度 n 的 array）。40 點 Gauss–Legendre。
- `directional(grad, p, v)` — 
- `apply_field(coeffs, f, variables)` — X = Σ a^i ∂/∂x^i；coeffs 是 sympy 運算式的 list。回傳化簡後的 Xf。
- `sign(perm)` — 
- `inversions(perm)` — 
- `cycles(perm)` — 不含不動點的循環分解（1 起算，方便上畫面）：(0,2,1,3)→[(2,3)]。
- `tensor(f, n, k)` — 把 k 個 ℝⁿ 向量的多重線性函數 f(e_{i1},…,e_{ik}) 存成陣列。
- `evaluate(T, *vectors)` — 
- `tensor_product(T, S)` — 
- `sym_op(T)` — 
- `alt_op(T)` — 
- `wedge(T, S)` — 
- `shuffles(k, l)` — (k,l)-洗牌：σ(0)<…<σ(k−1) 且 σ(k)<…<σ(k+l−1)；共 C(k+l, k) 個。
- `wedge_shuffle(T, S)` — (f∧g)(v) = Σ_{(k,l)-洗牌 σ} sgn σ · f(v_{σ(1..k)}) g(v_{σ(k+1..k+l)})〔(3.6)〕。
- `covector_basis(n, I)` — 
- `dual_coords(T)` — A_k(V) 的元素在基底 e^I 下的座標：c_I = T(e_{i1},…,e_{ik})〔命題 3.29 的證明〕。
- `alt_dim(n, k)` — 
- `form(data, n=3)` — data：{遞增指標 tuple（0 起算）: 運算式}；指標不遞增也行，會依置換號誌整理。
- `wedge_forms(a, b)` — 
- `d(a, variables=XYZ)` — 
- `form_str(a, names=('x', 'y', 'z'))` — 
- `vec_to_1form(P, Q, R)` — 
- `vec_to_2form(P, Q, R)` — (P,Q,R) ↔ P dy∧dz + Q dz∧dx + R dx∧dy（Tu §4.6 的對應）。
- `grad(f)` — 
- `curl(P, Q, R)` — 
- `div(P, Q, R)` — 
- `check_vector_calculus(f, F)` — df ↔ grad f；d(F 的 1-形式) ↔ curl F 的 2-形式；d(F 的 2-形式) ↔ (div F) dx∧dy∧dz。
- `form_equal(a, b)` — 
- `circle_angle_charts()` — 書的 Example 5.7：U_1 = {e^{it} : −π < t < π}、φ_1(e^{it}) = t；U_2 = {e^{it} : 0 < t < 2π}、φ_2(e^{it}) = t。
- `circle_graph_charts()` — Example 5.16：上、下、右、左半圓 U_1..U_4，φ_1 = φ_2 = x、φ_3 = φ_4 = y。
- `coord_test_627(x, y)` — Corollary 6.27 後的例子：F = (x² + y² − 1, y) 的 Jacobian 行列式 = 2x；x ≠ 0 處可當座標。
- `sphere_hemisphere_charts(n=2)` — S^n ⊂ ℝ^{n+1} 的半球座標卡 U_i^± = {±x_i > 0}，φ 把第 i 座標拿掉。chart k = (i, s)。
- `stereo_N(x)` — 從北極 (0,…,0,1) 投影到 x_{n+1} = 0：u = x'/(1 − x_{n+1})。
- `stereo_S(x)` — 
- `stereo_inv_N(u)` — 
- `stereo_transition(u)` — σ_S ∘ σ_N^{-1}(u) = u/|u|²（u ≠ 0）。
- `jacobian(f, u, h=1e-06)` — 
- `rp_chart(i, x)` — U_i = {[a_0:…:a_n] : a_i ≠ 0}，φ_i([a]) = (a_0/a_i, …, \hat{a_i/a_i}, …, a_n/a_i)。
- `rp_chart_inv(i, u, n=None)` — 
- `rp_transition(i, j, u)` — φ_j ∘ φ_i^{-1}：在 φ_i(U_i ∩ U_j) = {u : 第 j 個齊次座標 ≠ 0} 上。
- `rp_cover_check(x)` — 
- `screen_numbers()` — 
- `check()` — 

## `combkit.voice`

voice.py —— ManimGL 自動配音：旁白文字 → 語音（快取）→ 動畫配合語音長度 → 同名 .srt 字幕檔

常數：`EDGE_TTS`、`RATE_HZ`、`PEAK`、`PAD`、`SEC_PER_CHAR`

- `cache_dir()` — 
- `enabled()` — 
- `speakable(text)` — 含 $...$ 的句子 → 要念的話。
- `caption(text)` — 含 $...$ 的句子 → 字幕文字（數學轉 Unicode）。
- `synth(text, voice='zh-TW-HsiaoChenNeural', rate='-5%', engine='auto')` — 要念的話 → 處理好的 wav（有快取就直接用）。回傳 (wav 路徑, 實際用的引擎)。
- `duration(path)` — 
- `stamp(t)` — 
- `srt(lines, pad=PAD, gap=0.05)` — [dict(t=開始, d=長度, text=字幕)] → SRT 文字。每段到念完後 pad 秒，不超過下一句開始前 gap 秒。
- **class `Line`** — 一句旁白：start＝開始的場景時間，duration＝語音長度（秒）。
  - `.end()` — 
  - `.left(minimum=0.1)` — 這句還剩幾秒（給接下來的動畫當 run_time；至少 minimum）。
- **class `VoiceMixin`** — 放在 Scene 前面：class S(VoiceMixin, Scene)。也可直接用 VoiceScene。
  - `.wait_voice(extra=0.0)` — 等到上一句念完（加 PAD 留白）。
  - `.start_voice(text, speak=None, voice=None, rate=None, subtitle=None)` — 先等上一句念完，再開始念這句（不等它念完）。回傳 Line。
  - `.voice(text, speak=None, voice=None, rate=None, subtitle=None)` — with self.voice("...") as v: 這段動畫配著這句；離開時等到念完。
  - `.say(text, **kw)` — 念一句、念完才往下（沒有動畫）。回傳 Line。
  - `.voice_lines()` — 
  - `.tear_down()` — 
- **class `_FakeScene`** — 不用 ManimGL 的假場景：只有時間、wait、add_sound。
  - `.get_time()` — 
  - `.wait(d)` — 
  - `.play(run_time=1.0)` — 
  - `.add_sound(path, time_offset=0.0)` — 
- `check(net=False)` — 

## `combkit.walk1d`

walk1d.py —— 《Elements of the Random Walk》第 1 章的數學（純 Python，不 import manim）

常數：`MAIN_COINS`、`MAIN_STEPS`、`MAIN_POS`、`BOOK_LN10`

- `coins_to_steps(coins: str)` — 
- `positions(steps)` — 
- `walk_count(N: int, d: int)` — 
- `walk_prob(N: int, d: int)` — 
- `distribution(N: int)` — 
- `biased_prob(N: int, n: int, p)` — 
- `all_walks(N: int)` — 
- `sequences_with_heads(N: int, n: int)` — 
- `ensemble(M: int, N: int, seed: int)` — 
- `finals(walks)` — 
- `mean(xs)` — 
- `mean_square(xs)` — 
- `histogram(xs)` — 
- `moment_exact(N: int, k: int)` — 
- `moment_formula(N: int, k: int)` — 
- `moment_via_cosh(N: int, k: int)` — (1.24)：(−2)^k · k! · [y^k] cosh(y/2)^N，冪級數一次一次相乘（不經過分布加總）。
- `mean_heads(N: int)` — 
- `pair_grid_counts(N: int)` — 
- `fourth_moment_pairings(N: int)` — Δ_iΔ_jΔ_kΔ_l 的平均不為 0：四個指標全相同（N 組）或兩兩成對（3·N(N−1) 組）。
- `ln_factorial(n: int)` — 
- `stirling(n: float)` — 
- `ln_stirling(n: float)` — 
- `stirling_ratio(n: int)` — 
- `gamma_integrand(w: float, N: int)` — 
- `gamma_gauss(w: float, N: int)` — 
- `gauss_density(u: float, N: int)` — 
- `gauss_prob(N: int, d: int)` — 
- `ln_binom_approx(N: int, m: float)` — 
- `pascal_rows(Nmax: int)` — 
- `diffusion_step(P: dict)` — 一步：每個人各以 ½ 往左右走。P 的值用 Fraction（或 int）就是精確的。
- `second_difference(f, y)` — 
- `heat_kernel(y: float, N: float, l: float=1.0)` — 
- `chi(q: float)` — 
- `chi_power_coeffs(N: int)` — 把 (e^{iq}+e^{−iq})^N 一次一次乘開，記錄 e^{iqd} 的係數。
- `fourier_count(N: int, d: int, M: int | None=None)` — 
- `saddle_q0(N: int, d: float)` — 
- `saddle_both(N: int, d: int)` — 
- `gz0_coeffs(n: int)` — 
- `d2_gen_coeffs(n: int)` — 
- `d4_gen_coeffs(n: int)` — 
- `cauchy_coeff(f, N: int, r: float, M: int=256)` — 
- `walk_saddle_z(N: int, q: float)` — 
- `sd_exact(N: int, a: float, zc: float=1.0)` — 
- `sd_approx(N: int, a: float, zc: float=1.0)` — 
- `sd_book(N: int, a: float, zc: float=1.0)` — 
- `sd_saddle_exact(N: int, a: float, zc: float=1.0)` — 
- `sd_saddle_book(N: int, a: float, zc: float=1.0)` — 
- `sd_p(z, N: int, a: float, zc: float=1.0)` — 
- `sd_p2(z, N: int, a: float, zc: float=1.0)` — 
- `sd_full(N: int, a: float, zc: float=1.0)` — 
- `check()` — 

## `combkit.walk_bc`

walk_bc.py —— 《Elements of the Random Walk》第 4 章 Boundary conditions, steady state, and the electrostatic analogy 的數學

常數：`PI`、`PREFACTOR`、`CELL_EXAMPLE`、`BP_EXAMPLE`

- `walks(N: int, x0: int)` — 從 x0 出發的全部 2^N 條一維走法（位置 list，長 N+1）。
- `touches_wall(path)` — 這條路線有沒有踩到牆（位置 ≤ 0）。
- `survivors_brute(N: int, x0: int)` — {終點 x: 從 x0 走 N 步、從沒踩到 0 的走法數}（暴力列舉）。
- `survivors_image(N: int, x0: int)` — (4.1) 的一維格子版：C(N; x−x0) − C(N; x+x0)（鏡像點 −x0），x ≥ 1。
- `survivors_dp(N: int, x0: int)` — 逐步遞迴（每步把踩到 0 的刪掉；第三種算法）。
- `reflect_first(path: list[int])` — 把第一次踩到 0 之前的那一段對 0 鏡射（Fig. 4.1）：碰過牆的路線 ↔ 從 −x0 出發的路線。
- `reflection_pairs(N: int, x0: int)` — [(碰過牆、終點 > 0 的路線, 它的鏡像路線)]：鏡像路線從 −x0 出發、終點相同。
- `survival_prob(N: int, x0: int)` — N 步都沒踩到 0 的機率（精確）= P(1−x0 ≤ S_N ≤ x0)，S_N 是無限制的位移。
- `survival_asym(N: float, x0: float)` — 一維 (4.5) 的類比：x0·√(2/(πN))（= 2x0 × 高斯密度 (2πN)^{−1/2}）。
- `survival_3d(N: int, x0: int)` — sc 格子、吸收平面 x = 0、從 (x0, 0, 0) 出發：N 步都沒踩到平面的機率。
- `survival_3d_dp(N: int, x0: int)` — 同上，用「懶惰的一維漫步」逐步遞迴（每步 2/3 不動、1/6 向左、1/6 向右；第二種算法）。
- `survival_3d_asym(N: float, x0: float)` — 書上 (4.5) 之後：√(6x0²/(πN))。
- `wall_reduction_1d(N: int)` — 一維 (4.6)–(4.8)：Σ_{x0≥1} (1 − 存活機率)＝因為牆而少掉的走法數 ÷ 2^N（精確）。
- `wall_reduction_brute(N: int)` — 同上的第二種算法：等於 N 步漫步的最大值的期望值 E[max_k S_k]（暴力列舉）。
- `wall_reduction_asym(N: float, d: int=1)` — (4.8)：一維 √(2N/π)；三維（sc，x 方向的變異數 N/3）√(2N/(3π))。
- `box_dp(N: int, L: int, x0: int)` — {x: 從 x0 走 N 步到 x、從沒碰到 0 或 L 的走法數}（轉移矩陣＝逐步遞迴）。
- `box_images(N: int, L: int, x0: int, x: int)` — Ex. 4.3：無窮多個鏡像點 2kL + x0（正）與 2kL − x0（負）。
- `box_eigs(L: int)` — 內點 1..L−1 的轉移矩陣（鄰居的和）的特徵值 2cos(mπ/L)，m = 1..L−1。
- `box_mode(L: int, m: int)` — 正規化的正弦模態 √(2/L)·sin(mπx/L)，x = 1..L−1（(4.9)(4.10) 的格子版）。
- `box_eig_residual(L: int)` — max |T v_m − λ_m v_m|（核對特徵向量；Ex. 4.4 的格子版）。
- `box_gf(z: float, L: int)` — 兩牆之間的生成函數矩陣 G(z; x1, x2) = [(I − zT)^{−1}]，x1, x2 = 1..L−1（高斯消去；索引 0 ↔ x = 1）。
- `box_amplitude(z: float, L: int, m: int, x2: int)` — (4.12)(4.13) 的 g(z; q)：把 G(z; x1, x2) 對 x1 投影到 √(2/L) sin(qx1)，q = mπ/L（數值）。
- `box_amplitude_formula(z: float, L: int, m: int, x2: int)` — 更正後的 (4.13)：√(2/L) sin(q x2)/(1 − 2z cos q)（書上印成 sin q x1）。
- `box_image_points(L: int, x0: int, K: int=1)` — Ex. 4.3 的鏡像點（k = −K..K）：(正的 2kL + x0 們, 負的 2kL − x0 們)。
- `box_modes(N: int, L: int, x0: int, x: int)` — (4.15) 的格子精確版：Σ_m (2/L) sin(mπx0/L) sin(mπx/L) (2cos(mπ/L))^N。
- `box_total(N: int, L: int)` — 從 1..L−1 任一點出發、終點不限、N 步都沒碰牆的走法總數（逐步遞迴，精確整數）。
- `box_total_modes(N: int, L: int)` — 同上 ÷ 2^N，用格子模態：Σ_{m 奇} (2/L) cot²(mπ/2L) cos^N(mπ/L)（第二種算法）。
- `box_total_cont(N: float, L: float, mmax: int=2000)` — (4.19) ÷ 2^N：(8L/π²) Σ_m e^{−N((2m+1)π/L)²/2}/(2m+1)²（連續極限，Δ = 1）。
- `box_long(N: float, L: float, book: bool=False)` — (4.24) ÷ 2^N：(8L/π²)e^{−π²N/(2L²)}；book=True 用書上印的 e^{−π²N/L²}。
- `box_survival(N: int, L: int)` — 存活比例：box_total ÷ (2^N·(L−1))（起點在 L−1 個內點上平均）。
- `box_survival_long(N: float, L: int, kind: str='lattice')` — 存活比例的長時間直線（對數圖用）：'lattice' 格子最低模態 (2/L)cot²(π/2L)cos^N(π/L)/(L−1)；
- `decay_rate(L: float, kind: str='lattice')` — 長時間每步的衰減率（存活比例 ∝ e^{−rate·N}）：'lattice' −ln cos(π/L)、'cont' π²/(2L²)、'book' π²/L²。
- `odd_inv_squares(M: int)` — Σ_{m<M} 1/(2m+1)² ＋ Euler–Maclaurin 尾巴（→ π²/8，(4.22)）。
- `zeta2(M: int)` — Σ_{n≥1} 1/n²（部分和＋Euler–Maclaurin 尾巴；(4.21)）。
- `j0(x: float)` — (4.32) sin x / x。
- `j0_zero(n: int)` — j0 的第 n 個零點（二分法；應等於 nπ，(4.33)）。
- `sphere_weight(n: int, R: float)` — (4.34) 的係數 8R³/(πn²)：第 n 個 l = 0 模態對「走法總數」的權重。
- `sphere_weight_numeric(n: int, R: float)` — 同上，數值積分：ψ = c·j0(kr)，c² = 1/∫|j0|²d³r；權重 (∫ψ d³r)²（第二種算法；更正後的 (4.31)）。
- `sphere_weight_book(n: int, R: float)` — 書上 (4.31) 印的前因子 (8π/R)·(2/R)·(∫r²j0 dr)²（和 (4.34) 對不上）。
- `sphere_total_cont(N: float, R: float, book: bool=False, nmax: int=4000)` — (4.35) ÷ 6^N：(8R³/π) Σ e^{−π²n²N/(6R²)}/n²（更正）；book=True 用書上的 e^{−π²N/R²}（沒有 n²、沒有 1/6）。
- `sphere_rate(R: float, book: bool=False)` — 球的長時間衰減率（每步）：π²/(6R²)（更正後的 (4.37)）；書上 π²/R²。
- `ball_sites(R: float)` — sc 格點裡 x²+y²+z² < R² 的點（踩到球外就被吸收）。
- `ball_totals(R: float, Nmax: int)` — 格子球：起點在球內任一點、N 步都沒出球的走法數 ÷ 6^N，N = 0..Nmax。
- `ball_rate(R: float, Nmax: int=120)` — 格子球的長時間衰減率：−½ ln(T_{N+2}/T_N)（偶數 N，夠大；第二種算法，核對 1/6）。
- `cube_total(N: int, L: int)` — Ex. 4.5：立方體 0 < x, y, z < L（邊長 L、牆在 0 與 L）裡 N 步都沒碰牆的走法總數（逐步遞迴，精確）。
- `cube_total_modes(N: int, L: int)` — 同上 ÷ 6^N，用格子模態：Σ_{三個奇數 m} Π (2/L)cot²(m_iπ/2L) · ((Σ cos(m_iπ/L))/3)^N。
- `cube_total_cont(N: float, L: float, mmax: int=60)` — Ex. 4.5 的連續極限 ÷ 6^N：(8L/π²)³ Σ_{奇 n1,n2,n3} e^{−π²N(n1²+n2²+n3²)/(6L²)}/(n1n2n3)²。
- `cube_long(N: float, L: float)` — 立方體長時間 ÷ 6^N：(512L³/π⁶) e^{−π²N/(2L²)}。
- `same_volume_rate_ratio()` — 同體積的立方體與球：衰減率之比 (π²/2L²)/(π²/6R²) = 3(R/L)² = 3(3/(4π))^{2/3}。
- `laplacian_coeff(a: float=0.001)` — (4.40) 的係數：[(1/6)Σ_i f(r+a ê_i) − f(r)] / (a²∇²f) → 1/6（書上印 1/3）。測試函數 f = e^{−(x²+2y²+3z²)/2}。
- `tent_lattice(L: int, x0: int)` — 一維格子的穩定態：每步在 x0 放 1 個走路人，(4.39) 的一維版 w(x) = ½(w(x−1)+w(x+1)) + δ_{x,x0}，牆在 0、L。w(0..L)。
- `tent_formula(L: int, x0: int, x, s0=1, beta=Fraction(1, 2))` — (4.49)：(s0/β)·x(L−x0)/L（x < x0）、(s0/β)·x0(L−x)/L（x > x0）。格子上 β = a²/(2τ) = ½。
- `absorb_left(L: int, x0: int)` — Ex. 4.6：從 x0 出發、先被左牆 0 吸收的機率 (L − x0)/L（賭徒破產）。
- `absorb_left_solve(L: int, x0: int)` — 同上，解調和方程 h(x) = ½(h(x−1)+h(x+1))，h(0) = 1、h(L) = 0（第二種算法；Fraction）。
- `absorb_left_dp(L: int, x0: int, tol: float=1e-14)` — 同上，逐步遞迴到幾乎全被吸收（第三種算法；float）。
- `wall_fluxes(L: int, x0: int)` — 穩定態流進左、右牆的走路人數（每步）：w(1)/2、w(L−1)/2（Fraction；和 = 1）。
- `heat_kernel(r: float, t: float, D: float=1.0)` — 三維高斯 (4πDt)^{−3/2} e^{−r²/(4Dt)}（(4.54) 的正規化版本）。
- `time_integral(r: float, D: float=1.0)` — ∫_0^∞ heat_kernel dt（數值；t = e^v）→ 1/(4πDr)（(4.52)(4.55)(4.56)）。
- `K_const(a: float)` — (4.56) 的 K = ∫_0^∞ T^{−3/2} e^{−1/(aT)} dT = √(πa)。
- `K_const_numeric(a: float)` — 
- `ine_list(nmax: int, y: float)` — [e^{−y} I_n(y)]，n = 0..nmax（y < 1 用級數；否則 Miller 逆向遞迴，用 e^{y} = I_0 + 2Σ I_k 正規化）。
- `sc_green(n1: int, n2: int, n3: int)` — sc 格子的 Green 函數 G(z_c; r)：從原點出發、到訪 r = (n1, n2, n3) 的平均次數
- `sc_green_asym(r: float)` — 遠處 G ≈ 3/(2πr)：更正後的 (4.41) −∇²w = (6/a²)S 的解 6/(4πr)·(a = 1)。
- `sc_green_book(r: float)` — 照書上 (4.41) 的 3/a² 會得到 3/(4πr)（差 2 倍）。
- `sc_laplace_residual(n1: int, n2: int, n3: int)` — 離散 (4.39)：G(r) − (1/6)Σ G(鄰居) − δ_{r,0}（應為 0；核對 sc_green 的數值）。
- `conc_wall(x: float, y: float, z: float, l: float)` — (4.57)(4.58)：點源在 (l,0,0)、鏡像源在 (−l,0,0)、吸收牆 x = 0；β = s0 = 1：(1/4π)(1/|r−r_s| − 1/|r−r_i|)。
- `conc_dipole(x: float, y: float, z: float, l: float)` — (4.58) 末行（r ≫ l）：(1/4π)·2lx/r³。
- `plane_flux(X: float, l: float)` — 穿過平面 x = X（往 +x）的總流量 ∫∫ j_x dy dz（j = −∇c，精確的 (4.58) 第一行；數值積分，ρ = X·tan u）。
- `plane_flux_exact(X: float, l: float)` — 同上的閉式：每個點源穿過無限大平面的流量是 ±½（立體角 2π）。X > l：½ − ½ = 0；0 < X < l：−½ − ½ = −1（全部流向牆）。
- `dipole_flux_integral(x: float)` — (4.60)：∫_0^∞ [3x²/(x²+R²)^{5/2} − 1/(x²+R²)^{3/2}] R dR（數值；應為 0）。
- `conc_sphere(r: float, r0: float, cinf: float=1.0)` — (4.61) c∞(1 − r0/r)。
- `sphere_flux(r0: float, D: float=1.0, cinf: float=1.0)` — (4.63)/(4.65)(4.66)：吸收球每單位時間吃掉 4πDr0c∞（D 就是書上的 β）。
- `sphere_flux_numeric(r: float, r0: float, D: float=1.0, cinf: float=1.0)` — 在半徑 r 的球面上算 4πr²·D·dc/dr（數值微分；任何 r 都相同）。
- `kelvin_image(R_: float, r0: float)` — 吸收球外的點源（距球心 R）：鏡像源在 ρ = r0²/R、強度 −r0/R（Fig. 4.6）。
- `hit_prob(R_: float, r0: float)` — 從距球心 R 處出發，終究撞到半徑 r0 吸收球的機率 r0/R（逃脫 (R − r0)/R）。
- `sphere_surface_max(R_: float, r0: float)` — 點源＋鏡像源在球面上的濃度最大絕對值（應為 0：球面是吸收邊界）。
- `hit_prob_numeric(R_: float, r0: float)` — 點源（每單位時間 1 個）＋鏡像源：球面上的流入量 ∮ ∂c/∂r dS（數值積分；第二種算法，→ r0/R）。
- `cell_rmax(D: float, cinf: float, q: float)` — 營養流入 4πDr0c∞ ＝ 需求 (4/3)πr0³q → 最大半徑 √(3Dc∞/q)。
- `capacitance_sphere(r0: float)` — (4.66) C = r0（高斯單位）。
- `disk_capacitance(a: float)` — （書外）半徑 a 的導體圓盤 C = 2a/π；嵌在不吸收表面上的受器只有一面，等效 a/π，流量 4Dac∞。
- `disk_capacitance_numeric(a: float)` — 同上，數值：面電荷 σ ∝ 1/√(a²−ρ²)，總電荷 Q 與圓心電位 φ(0) 都用數值積分（ρ = a sin u），C = Q/φ(0)。
- `disk_potential_offcenter(a: float, p: float)` — 同一個電荷分布（σ = 1/√(a²−ρ²)）在圓盤上距圓心 p 處的電位（數值；等於 φ(0) = π²，導體是等電位）。
- `berg_purcell(n: float, a: float, r0: float)` — J/J_max = na/(na + πr0)：n 個半徑 a 的圓盤受器（Berg & Purcell 1977）。
- `berg_purcell_series(n: float, a: float, r0: float)` — 同上，用「電容串聯」：1/C_eff = 1/r0 + 1/(n·a/π)，J/J_max = C_eff/r0（第二種算法）。
- `bp_half(a: float, r0: float)` — 半飽和的受器數 n = πr0/a。
- `bp_area_fraction(n: float, a: float, r0: float)` — 受器占球面的比例 n·πa²/(4πr0²) = na²/(4r0²)。
- `half_counts(N: int, x: int, y: int)` — 書上 §4.3 的約定：格點 n ≥ 0，牆緊鄰在 −1 的左邊；從 x 走 N 步到 y、從沒踩到 −1 的走法數（逐步遞迴）。
- `half_counts_image(N: int, x: int, y: int)` — 同上，鏡像點在 −x − 2（對 −1 鏡射）：C(N; y−x) − C(N; y+x+2)。
- `half_gf(z: float, x: int, y: int)` — Ex. 4.1 的格子版（同一約定）：G'(z; x, y) = (λ^{|x−y|} − λ^{x+y+2})/√(1−4z²)，λ = (1−√(1−4z²))/(2z)。
- `half_gf_residual(z: float, x: int, ymax: int=6)` — (4:S-1)–(4:S-3)：在 y ≥ 0 都滿足 G(x,y) = z(G(x,y−1)+G(x,y+1)) + δ_{x,y}，且 G(x,−1) = 0（回傳最大誤差）。
- `catalan(k: int)` — 
- `half_visits_critical(x: int, y: int)` — z → z_c = ½：從 x 出發、到訪 y 的平均次數 2(min(x, y) + 1)（帳篷在 L → ∞ 的極限）。
- `check()` — 

## `combkit.walk_cond`

walk_cond.py —— 《Elements of the Random Walk》第 10 章 Walks and the O(n) model: mean field theory and spin waves 的數學

常數：`F`、`TORI`、`STEP_DIRS`、`STEP_CHARS`、`SAW_INF`、`GRAY_Q4`、`TORUS_SEED`、`TORUS_START`、`TORUS_EXAMPLE_N`、`TORUS_EXAMPLE_WRAPS`、`MF_U`、`MF_N0`、`MF_R`、`MF_N0S`、`MF_NS`、`MF_NS_NEG`、`WALL_X`、`SW_M`、`SEED_SW`、`GAUSS_M`、`GAUSS_H`、`HOLE_L`、`HOLE_R`、`HOLE_D`、`SC_EWALD`、`CONT_RHO`、`VIS_N`、`VIS_R`、`RHO_Z`、`MEAN_N_Z`、`MF_RHO_N0`、`MF_RHO_R`、`RR_CASES`

- `torus_neighbors(L)` — 
- `torus_counts(L)` — 8 重對稱：第一步向東、第一次轉彎向北的 ×8；一路直走的 ×4。
- `torus_counts_plain(L, Nmax=None, sym=1)` — sym=1：完全不用對稱；sym=4：只固定第一步向東（×4）。Nmax 限制深度。
- `torus_counts_brute(L, N)` — 
- `torus_vs_inf(L)` — 
- `torus_first_diff(L)` — 
- `torus_walks(L, N)` — 
- `torus_steps(path, L)` — 
- `torus_lift(path, L, start=(0, 0))` — 
- `torus_segments(path, L, start=(0, 0))` — 
- `torus_wraps(path, L, start=(0, 0))` — 
- `torus_example(name, L=4, start=TORUS_START, seed=TORUS_SEED)` — 
- `torus_moments(L, z)` — 
- `torus_mean_N(L, z)` — 
- `book101_mean_N(L, z, n_comp=0)` — 照書上 (10.1) 的 z^n：G = Σ_N c_N z^n 與 N 無關，⟨N⟩ = z ∂ln G/∂z 只剩 n = 0。
- `mf_f(lam, r, u=MF_U, N0=MF_N0)` — 
- `mf_I(r, u=MF_U, N0=MF_N0, method='erfcx')` — 
- `mf_lnI(r, u=MF_U, N0=MF_N0)` — 
- `gamma_mf(r, u=MF_U, N0=MF_N0, book=False)` — 
- `ln_gamma_mf(r, u=MF_U, N0=MF_N0)` — 
- `gamma_n(n, r=MF_R, u=MF_U, N0=MF_N0, method='quad')` — 有限 n：N0⟨M1²⟩ = (N0/n)·∫λ^{n/2} f / ∫λ^{n/2−1} f（徑向座標 d^nM ∝ λ^{n/2−1}dλ）。
- `gamma_n1_direct(r=MF_R, u=MF_U, N0=MF_N0)` — 
- `gamma_gauss_check(r=MF_R, N0=MF_N0, ns=(3, 1, 0.01))` — u → 0（高斯）：任何 n 都是 1/r；更正的 (10.15) 給 1/r、書上 1/(2r)。
- `s_integral(lam, eps=0.1)` — 
- `mf_asym_I(r, u=MF_U, N0=MF_N0)` — 
- `gamma_mf_asym(r, u=MF_U, N0=MF_N0)` — 
- `ln_gamma_mf_asym(r, u=MF_U, N0=MF_N0)` — 
- `fn3_check(r=MF_R, u=MF_U, N0=MF_N0)` — 
- `wall_M(x, r=WALL_R, u=WALL_U)` — 
- `wall_bvp(r=WALL_R, u=WALL_U, X=20.0, n=2001)` — 
- `wall_errors(r=WALL_R, u=WALL_U)` — 
- `ex101_grad_check(seed=SEED_SW, n=2, sites=12, r=-0.8, u=1.3, hstep=0.5)` — 一維週期鏈、n 分量：ℋ = Σ hstep[(r/2)|M|² + (u/4)|M|⁴ − h·M + ½|ΔM/hstep|²]；數值梯度 vs (10.17) 的離散版。
- `ex102_coeffs(seed=SEED_SW, n=3, r=-0.7, u=1.3)` — g(ε) = (r/2)|M+εσ|² + (u/4)|M+εσ|⁴ − h·(M+εσ) 的 ε^k 係數：數值（5 點內插）vs 公式；回傳最大誤差。
- `sw_lambdas(r=SW_R, q2=SW_Q2, u=SW_U, M2=None)` — 
- `sw_X(M=SW_M, r=SW_R, q2=SW_Q2, u=SW_U)` — 
- `sw_Xinv(M=SW_M, r=SW_R, q2=SW_Q2, u=SW_U)` — 
- `sw_check(ns=(1, 2, 3, 4, 5, 6), seed=SEED_SW, trials=4)` — 
- `mode_table(ns=(3, 2, 1, 0))` — 
- `gauss_n2_check(npts=1201, lim=12.0)` — 
- `D_box(L=HOLE_L, r=HOLE_R, u=1.0)` — 
- `D_axis(L=HOLE_L, r=HOLE_R)` — 
- `D_direct(L, r, delta, u=1.0)` — 
- `D_book46(L=HOLE_L, r=HOLE_R)` — 照書上 (10.46)：Σψψ'/(q²(2|r|+q²))（少了分子的 2|r|）＝ D/(2|r|)。
- `D_inf(delta, r=HOLE_R, u=1.0)` — 
- `box_shift(L, r, delta)` — 
- `coulomb_fit(L=HOLE_L, r=HOLE_R, dmin=4, dmax=16)` — 
- `D_cont(rho, r=HOLE_R)` — 
- `D_cont_quad(rho, r=HOLE_R)` — 
- `case1_check(L=32, r=1.0, dmax=4)` — 
- `sc_prob(n, R)` — 
- `sc_visits(N, R)` — 
- `sc_visits_dp(N, R)` — 
- `erfc_form(R, N)` — 
- `erfc_form_book(R, N)` — 
- `eq1080_check(k2=0.7, zc=6.0, N=12)` — (10.80)：z^N 的係數（級數摺積）＝ z_c^{−N} ×（書上的左邊）＝ z_c^{−N}·[1 − (1+k²/z_c)^{−(N+1)}]/(z_c k²)。
- `eq1083_check(R=3.0, a=2.0)` — (10.82)→(10.83) 的 Fourier 積分：∫d³k/(2π)³ e^{ik·R}(1 − e^{−ak²})/k² ＝ erfc(R/(2√a))/(4πR)（QAWF 數值 vs 閉式）。
- `book45_argmax(r=HOLE_R, u=1.0)` — (10.45) 的指數：照書上 −(rλ + uλ²) 的極大在 |r|/(2u)；(10.15) 的 f 在 |r|/u（數值極值）。
- `green_sc(R)` — 
- `green_sc_series(R, N=400)` — 第二種算法：精確的 Σ_{n≤N} P_n(R) ＋ 連續極限的尾巴 (3/(2πR)) erf(R√(3/(2(N+1))))。
- `torus_rho(L, z)` — 
- `torus_rho_fd(L, z, h=1e-05)` — ⟨N⟩ = −∂lnΓ/∂r，e^{−r} = z/z_c（中央差分）。
- `torus_var_fd(L, z, h=0.0001)` — 
- `torus_peak(L)` — 
- `torus_curve(L, n=60, zmax=1.2)` — 
- `mf_rho(r, u=MF_U, N0=MF_RHO_N0)` — 
- `mf_chi(r, u=MF_U, N0=MF_RHO_N0)` — 
- `mf_rho_fd(r, u=MF_U, N0=MF_RHO_N0, h=None)` — 
- `mf_chi_fd(r, u=MF_U, N0=MF_RHO_N0, h=None)` — 
- `mf_rho_quad(r, u=MF_U, N0=10 ** 4)` — 
- `book55_rho(r, u=MF_U)` — 書上 (10.55)：Ω = (1/V){ln V − V r²/(4u) + …} → ρ = −∂Ω/∂r = r/(2u)（r < 0 時是負的）。
- `lnG53(r, N0, u=MF_U, sign=+1)` — (10.53) r < 0（照書上的 N0/4 正規化，Γ 多乘一個 N0）：ln[(1/2)(π/u)^{1/2} N0^{3/2} e^{±N0r²/4u}]。
- `rr_exponents(nu, d)` — 
- `table101(alpha, nu)` — 
- `rr_laws(e, d)` — 
- `dc_mean_field()` — 
- `summary()` — 
- `check()` — 

## `combkit.walk_crit`

walk_crit.py —— 《Elements of the Random Walk》第 9 章 Scaling of walks and critical phenomena 的數學

常數：`F`、`NU_KNOWN`、`TC_2D`、`MS_X`、`BETA_CITED`、`PAIR`、`RING4`、`TORUS4`、`TINY_K`、`FIELD_H`、`MC_SEED`、`MC_SWEEPS`、`MC_REPLICAS`、`MC_M0`、`MC_T`、`MC_L`、`MC_TRACES`、`SNAP_T`、`K1D`、`FISHER1D_K`、`EXPONENTS`、`BOOK_3D`、`CITED_3D`、`WIDOM_CASE`、`LANDAU_R`、`LANDAU_H`、`EX94_U`、`ZMF_V`、`ZMF_H`、`ZC_2D`、`SAW_Z`、`S_GAMMA`、`S_GAMMA2NU`、`COEF_N`、`SAW_N`、`WEAK_N`、`WEAK_U`、`GAUSS_T`、`GAUSS_H`、`TROTTER_EPS`、`TROTTER_M`、`LADDER`、`LADDER_K`、`LADDER_PAIRS`

- `flory_p(d)` — (9.2) p = 6/(d+2)（Fraction）＝ 2ν_Flory。
- `flory_gap_3d(nu3=0.588)` — 三維 Flory 3/5 比已知 ν 大多少（相對）。
- `mf_m(T)` — 平均場 m = tanh(m/T) 的正根（T_c = 1；brentq）。
- `mf_m_newton(T, n=500)` — 同上，用牛頓法從 m = 1 往下（g(m) = m − tanh(m/T) 在 m > 0 是凸的，單調收斂；第二種算法）。
- `mf_m_asym(T)` — T → 1⁻ 的領頭項 √(3(1−T))（β = 1/2）。
- `onsager_M(T)` — 二維 Ising（正方格子，J = 1）的自發磁化 (1 − sinh^{−4}(2/T))^{1/8}。
- `onsager_lowT(T)` — 低溫團簇展開：翻一個自旋（能量 8，磁化少 2）＋相鄰兩個（能量 12、兩種方向、少 4）：1 − 2u² − 8u³，u = e^{−4/T}。
- `beta_slope(fn, Tc, eps=0.0001)` — ln M 對 ln(1 − T/T_c) 的局部斜率（取 1 − T/T_c = eps 與 eps/10）。
- `ms_table()` — 
- `ring_edges(Ns)` — 
- `torus_edges(L)` — L×L 週期正方格子（L ≥ 3）的 2L² 條鍵；格點 (x, y) 的編號 x + L·y。
- `on_energy(S, edges)` — (9.4) H = −Σ_{鍵} S_i·S_j（J = 1）。
- `rotation_spins(n=ROT_N, Ns=ROT_NS, seed=902, spread=ROT_SPREAD)` — Ns 個單位 n 維向量排成一圈（大致朝 x 方向、亂度 spread）與「全部一起轉」之後的樣子 → (S, S')，各 (Ns, n)。
- `rotation_check(n=ROT_N, Ns=ROT_NS, seed=902, spread=ROT_SPREAD)` — (E, E', M⃗, M⃗')：能量 (9.4) 不變、|M⃗| 不變、方向轉了。
- `angle_deg(v)` — 二維向量的方向角（度，−180..180）。
- `ising_exact(graph, K, H=0.0)` — 逐一列舉 2^Ns 個 ±1 組態（Ns ≤ 16），權重 e^{K Σ_鍵 s s + H Σ s}。
- `ring4_closed(K)` — 4 個自旋一圈（H = 0）的閉式：(Z, ⟨|m|⟩, P(M=4), P(M=2), P(M=0))。
- `pair_closed(K)` — 2 個自旋（一條鍵）：(Z, ⟨|m|⟩) = (2e^K + 2e^{−K}, e^K/(e^K + e^{−K}))。
- `mc_run(L, T, sweeps=MC_SWEEPS, replicas=MC_REPLICAS, seed=MC_SEED)` — 二維 Ising L×L 週期、棋盤式 Metropolis（全部從 +1 開始）→ (m, e)：各 (sweeps, replicas)，每個 sweep 之後記一次。
- `mc_snapshot(L=8, T=MC_T, sweeps=400, seed=MC_SEED)` — 單一系統（從 +1 開始）跑 sweeps 次之後的自旋 (L, L)（±1；畫箭頭用）。
- `flip_count(ms, m0=MC_M0)` — m 在「> m0」與「< −m0」兩個狀態之間換邊的次數（從 + 開始；0 附近的抖動不算）。
- `flip_tau(L, T=MC_T, sweeps=MC_SWEEPS, replicas=MC_REPLICAS)` — 平均翻轉等待時間（sweep）＝ 總 sweep 數 × 複本數 ÷ 翻轉次數。
- `trace_replica(L, T)` — 畫哪一個複本：T < T_c 時取第一個「翻轉次數 = 50 個複本的平均（四捨五入）」的複本（典型的一條），否則第 0 個。
- `mc_trace(L, T, n_pts=400)` — 畫圖用：trace_replica 那一條的 m(t)，均勻取 n_pts 點 → (sweep 陣列, m 陣列)。
- `trace_flips(L, T)` — 
- `mc_check_L4(T=MC_T)` — L = 4 的 Metropolis 平均 vs 精確列舉 → ((⟨|m|⟩_MC, 精確), (e_MC, 精確))。
- `ising1d_G(r, K)` — 
- `ising1d_xi(K)` — 
- `ising1d_chi(K)` — 
- `ising1d_chi_partial(K, R)` — 
- `ising1d_transfer_G(r, K)` — 轉移矩陣 [[e^K, e^{−K}], [e^{−K}, e^K]] 的兩個本徵值之比的 r 次方（無窮長鏈）。
- `ising1d_ring_closed(N, K)` — N 個自旋的環：G(r) = (t^r + t^{N−r})/(1 + t^N)（r = 0..N−1）、χ_N = Σ_r G(r)。
- `ising1d_xi2_moment(K)` — Σ r² G / Σ G（r 從 −∞ 到 ∞）＝ 2t/(1−t)²（Table 9.1 的比值是長度的平方）。
- `ising1d_xi2_moment_sum(K, R=4000)` — 
- `laws(e)` — 
- `from_nu_eta(nu, eta, d)` — 由 ν、η、d 推出 (α, β, γ, δ)：hyperscaling、Fisher、β = ν(d−2+η)/2。
- `book3d_alpha()` — 
- `widom_exponents(alpha, Delta)` — Ex. 9.1–9.2：β = 2 − α − Δ、γ = Δ − β、δ = Δ/β。
- `widom_G(r, h, alpha, Delta)` — 一個具體的 Widom 形式 (9.23)：G = |r|^{2−α} f(h/|r|^Δ)（r < 0；f 見 _wf，q = (2−α)/Δ）；r = 0 取極限 −(|h|^q + h|h|^{q−1})。
- `widom_slopes(alpha, Delta, method='exact')` — 數值斜率 (β, γ, 1/δ)：M(r, 0) ∝ |r|^β、χ(r, 0) ∝ |r|^{−γ}、M(0, h) ∝ h^{1/δ}（r = −1e-2 與 −1e-4、h = 1e-3 與 1e-5）。
- `fourier_check(N=8, seed=904)` — (9.30)–(9.32) 的離散版（一維 N 點環，S(q) = (1/N)Σ S_i e^{iqr_i}）→ 三個相對誤差。
- `landau_F(m, r, u=1.0, h=0.0)` — 
- `landau_min(r, u=1.0, h=0.0)` — ∂F/∂m = u m³ + r m − h = 0 的實根中 F 最小者（h = 0、r < 0 時取正根）。
- `landau_closed(r, u=1.0)` — h = 0 的閉式：(m*, F_min) = (√(−r/u), −r²/4u)（r < 0），r ≥ 0 為 (0, 0)。
- `ex94_m(r, h)` — 
- `ex94_closed(r)` — (9.35) h = 0、r < 0：(m*, F_min) = (√(−3r), −3r²/4)。
- `ex94_scaling(x, r)` — m/|r|^{1/2}，h = x|r|^{3/2}（r < 0）→ ℳ(x)（與 r 無關）。
- `ex94_slopes()` — 數值：(β, Δ, α, 1/δ, γ)。β 由 m*(r)、Δ 由「固定 m/|r|^β 所需的 h」、α 由 F_min(r)、1/δ 由 m(0, h)、γ 由 χ = 1/F''(m*)。
- `zmf_avg(V, r=-1.0, u=1.0, h=0.0, what='m', method='quad')` — (9.34) n = 1 的有限體積積分 ∫ dm e^{−V F(m)}：what = 'm'（⟨m⟩）、'absm'（⟨|m|⟩）、'f'（−ln Z/V）。
- `saw_gf(z, Nmax=14)` — (9.37)：χ = Σ c_N z^N、分子 Σ c_N⟨R²⟩_N z^N、ξ² = 分子/χ（walk_saw 的精確列舉）。
- `saw_gf_realspace(z, Nmax=8)` — 由終點：G(z; r⃗) = Σ_N (N 步到 r⃗ 的自迴避條數) z^N，再算 Σ r²G / Σ G（全部 4^N 條暴力篩選；第二種算法）。
- `saw_table(Nmax=6)` — 
- `coef_log(N, s, zc)` — (z_c − z)^{−s} 的 z^N 係數的對數：ln[z_c^{−N−s} Γ(N+s)/(Γ(s) N!)]（lgamma）。
- `coef_log_rec(N, s, zc)` — 同上，由遞迴 a_0 = z_c^{−s}、a_k = a_{k−1}(k−1+s)/(k z_c) 的對數和（第二種算法）。
- `coef_exact(N, s, zc)` — 
- `coef_rec(N, s, zc)` — 
- `coef_asym(N, s, zc)` — 
- `coef_ratio(N, s)` — exact ÷ N^{s−1} z_c^{−N−s}/Γ(s)（z_c 消掉）。
- `coef_ratio_book(N, s, delta)` — 照書上 N^{δ−1}（而不是 N^{s−1}）的比值。
- `r2_prefactor(gamma, nu, zc, K1=1.0, book=False)` — (9.41) 的前因子 K₁Γ(γ)/(z_c^{2ν} Γ(γ+2ν))；book=True 照書上 z_c^γ。
- `r2_ratio(N, gamma, nu, zc, rec=False)` — [z^N]K₁K₂(z_c−z)^{−γ−2ν} ÷ [z^N]K₂(z_c−z)^{−γ} ÷ (前因子·N^{2ν})（K₁ = K₂ = 1；→ 1）；rec=True 用遞迴的係數。
- `zc_pow()` — (z_c^{−2ν}, z_c^{−γ}) = (μ^{3/2}, μ^{43/32})（二維）。
- `saw_amp(N)` — 
- `hs_lhs(s, u=1.0)` — 
- `hs_rhs(s, u=1.0)` — (9.46) 右邊：(1/√(πu))∫_{−∞}^{∞} dφ e^{−φ²/u} cos(φs)（虛部是奇函數，積分為 0）。
- `hs_book72(u=1.0, method='quad')` — 照書上 (9.72) 從 0 積到 ∞：(1/√(πu))∫_0^∞ e^{−φ²/u − iφ} dφ（複數）。閉式 ½e^{−u/4}(1 − i·erfi(√u/2))。
- `visit_weight(k, u=1.0)` — 一個格點被走過 k 次：(1/√(πu))∫dφ e^{−φ²/u − ikφ} = e^{−uk²/4}（(9.72) k = 1、(9.73) k = 2）。
- `intersection_factor(u=1.0)` — 
- `pair_sum(k)` — 同一格點走過 k 次時 Σ_{l,l'} δ（有序對、含 l = l'）＝ k²＝ k ＋ 2·C(k,2)。
- `weak_saw_count(N, u, sign=-1)` — Σ_w e^{sign·(u/2)·n_w}（N 步、全部 4^N 條；u = inf 時只剩 n_w = 0 的自迴避）。
- `heat_kernel(x, eps)` — e^{½∇²ε} 的核（一維）：(2πε)^{−1/2} e^{−x²/2ε}。
- `heat_kernel_fourier(x, eps)` — (1/2π)∫dk e^{ikx} e^{−εk²/2}（數值；第二種算法）。
- `heat_kernel_book(x, eps, d=1)` — 照書上 (9.70)：(2π)^{−d/2} exp(−(d/2)x²/ε)（一個方向的因子）。
- `kernel_mass_book(eps, d=1)` — 書上的核對 d 維空間積分 = (ε/d)^{d/2}（數值，d = 1 的一維積分取 d 次方）。
- `gauss_I(T=GAUSS_T, h=GAUSS_H)` — (9:S-11)：(2π)^{N/2}/√det T · exp(½ hᵀT^{−1}h)。
- `gauss_I_quad(T=GAUSS_T, h=GAUSS_H)` — 同上，2×2 直接數值積分（dblquad）。
- `gauss_moment(T, a, b, n=20, h=(0.0, 0.0))` — ρ ∝ exp(−½xᵀTx + h·x) 下的 ⟨x₁^a x₂^b⟩（2×2；Gauss–Hermite 張量求積，對多項式精確）。
- `wick4(C, r, s, t, u)` — (9:S-20)：⟨x_r x_s x_t x_u⟩ = C_rs C_tu + C_rt C_su + C_ru C_ts。
- `wick4_book(C, r, s, t, u)` — 照書上 (9:S-19) 第三行括號裡的 ⟨x_r x_s⟩（應為 ⟨x_t x_u⟩）再微分得到的結果。
- `wick_count(m)` — 
- `wick_count_enum(m)` — 
- `trotter_mats(N=6, seed=906)` — X = −iφ（對角，φ ~ N(0,1) 固定種子）、Y = ½∇²（N 點環的離散 Laplacian）。
- `trotter_err(eps, order=1)` — ‖e^{(X+Y)ε} − e^{Xε}e^{Yε}‖（order=1）；order=2 再乘 e^{−(ε²/2)[X,Y]}（Ex. 9.6 的下一項）。
- `trotter_lead(eps)` — 一階誤差的領頭項 (ε²/2)‖[X,Y]‖。
- `trotter_global(M, t=1.0)` — 
- `ex95_check(r=1.0)` — Ex. 9.5：V = (r/2 − ½∇²)I + iφ（6 點環、φ 同 trotter_mats）；V⁻¹ = ∫_0^∞ e^{−tV}dt（quad_vec）
- `ladder_G(n, K, pair)` — 閉式（|S|² = n、權重 Π(1 + K S·S)）：只有「端點度數 1、其他度數 0 或 2」的鍵集合存活；每個閉圈乘 n。
- `ladder_G_ising(K, pair)` — n = 1：64 個 ±1 組態暴力加總，權重 Π(1 + K s_i s_j)。
- `ladder_G_xy(K, pair, m=8)` — n = 2：S = √2(cos θ, sin θ)，6 個角度各取 m 個等距點（被積函數是低次三角多項式，梯形法精確）。
- `ladder_saws(a, b)` — 梯子上從 a 到 b 的自迴避路徑長度（DFS）。
- `ladder_saw_sum(K, pair)` — 
- `summary()` — 
- `check()` — 

## `combkit.walk_eps`

walk_eps.py —— 《Elements of the Random Walk》第 12 章 More on the renormalization group 的數學（全書最後一章）

常數：`F`、`TOY`、`SHELL_CASES`、`LC`、`LC_MAT`、`NU_3D_CITED`、`NU_EPS`、`FLOW_U0`、`U_CASES`、`BOOK_RECAP`、`BOOK_SCENES`、`RECAP_EXPECT`

- `toy_H(s, Sp, r, u)` — 一個「內區」變數 s、一個「殼層」變數 S'：ℋ = r s²/2 + u s⁴ + (r+1) S'²/2 + 6u s² S'²（只留 (12.11) 的 6u 頂點）。
- `toy_A(r)` — (12.7) 的 A：S' 的 Gaussian 正規化 √(2π/(r+1))。
- `toy_Heff(s, r, u)` — 閉式：ℋ'(s) = −ln[∫dS' e^{−ℋ} / A] = r s²/2 + u s⁴ + ½ ln(1 + 12u s²/(r+1))。
- `toy_Heff_numeric(s, r, u)` — 同上，對 S' 做數值積分（第二種算法）。
- `toy_coeffs(r, u)` — ℋ' 的 Taylor 係數 → (r', u', c6)：r' = r + 12u/(1+r)、u' = u − 36u²/(1+r)²、s⁶ 的新項 c6 = (12u/(1+r))³/6。
- `toy_coeffs_numeric(r, u)` — 數值 ℋ'(s) 對 s² 做多項式擬合（第二種算法）→ (r', u')。
- `toy_Z(r, u)` — (12.8)(12.9)：Z = ∫∫ e^{−ℋ} ds dS'（二重積分）與 A·∫ e^{−ℋ'(s)} ds（先積 S'）。
- `shell_fraction(d, dl)` — 殼層 e^{−ℓ−δℓ} < |q| < e^{−ℓ} 佔布里淵區的比例 1 − e^{−dδℓ}（(12.20)–(12.25)）。
- `shell_linear(d, dl)` — 
- `ball_count(d, R)` — |x| ≤ R 的整數格點數（d = 2、3；d = 3 對 z 用解析計數）。
- `shell_fraction_lattice(d, dl, L=200)` — 布里淵區裡「正好 N 個 q」：用半徑 L 的球內格點數數殼層的比例（第二種算法）。
- `shell_dq(ell, dl)` — (12.24)：dq = e^{−ℓ} − e^{−ℓ−δℓ} ≈ e^{−ℓ}δℓ → (精確, 一階)。
- `rescale_factors(d, dl, book=False)` — (12.32)–(12.34) 之後各項的乘數：q² 項、r 項、u 項。正確：q → q'e^{−δℓ}、S → S''e^{δℓ}、N → N'e^{dδℓ}
- `matchings(n)` — n 個四次片段（每個 2 條殼層腳：片段 i 的腳是 2i、2i+1）的全部配對：(2n−1)!! 個。
- `ring_sizes(m, n)` — 一個配對把片段連成的環（每個片段剛好 2 條腳 ⇒ 每個連通塊都是環）的大小，由大到小；
- `type_census(n)` — {環的大小 tuple: 配對數}（腳的層次）；總和 = (2n−1)!!。
- `diagram_census(n)` — {環的大小: 不同的「片段圖」數}（只看哪些片段相連、不管用哪一條腳；第二種數法）。
- `sizes_of(n1, n2=0, n3=0)` — 
- `pair_factor(n1, n2)` — (12:S-4)：n!/(n1! n2! (2!)^{n2})，n = n1 + 2n2。
- `ring_aut(k)` — f_k：k 個頂點排成環的「換頂點但配對不變」的方法數（列舉 k! 個排列）：1、2、6、8、10（k ≥ 3 是 2k）。
- `general_factor(counts)` — (12:S-6)：n!/Π(n_k! f_k^{n_k})，counts = {k: n_k}。
- `ring_weight(k)` — 一組 k 個（標了號的）片段連成一個環的腳配對數 w_k = 2^{k−1}(k−1)!：1、2、8、48。
- `egf_check(x, nmax=40)` — 連結叢集的最簡形：Σ_n (2n−1)!! xⁿ/n! = exp(Σ_k w_k x^k/k!) = (1−2x)^{−1/2} → (左, 右, 閉式)。
- `lc_moments(a, sig2, nmax)` — ⟨Xⁿ⟩ = (−a)ⁿ (2n−1)!! σ^{2n}（全部的圖，含不連通的），n = 0..nmax。
- `lc_cumulants_rings(a, sig2, kmax)` — 連通的圖＝k 個片段連成一個環：κ_k = (−aσ²)^k · 2^{k−1}(k−1)!（k = 1..kmax）。
- `lc_cumulants_moments(a, sig2, kmax)` — 由動差遞迴求累積量（第二種算法）：κ_n = m_n − Σ_{j<n} C(n−1, j−1) κ_j m_{n−j}。
- `lc_average(a, sig2, method='closed')` — ⟨e^X⟩：'closed' (1+2aσ²)^{−1/2}、'quad'（Gauss–Hermite）、'series'（Σ⟨Xⁿ⟩/n!）、'linked'（exp Σ κ_k/k!）。
- `lc_order(a, sig2, n)` — 第 n 階：(全部 ⟨Xⁿ⟩/n!, 連通 κ_n/n!, 不連通 = 差)。
- `lc_multi(A=LC_MAT, method='det')` — 三個殼層變數（σ² = 1）：⟨e^{−sᵀAs}⟩：'det' det(1+2A)^{−1/2}、'quad'（三維 Gauss–Hermite）、'linked'（環的和 Σ(−1)^k 2^{k−1} tr A^k / k）。
- `on_counts(n)` — O(n) 頂點 (S·S)(S·S) 的縮併（Ex. 12.5–12.7，numpy einsum）→ (2n+4, 4(n+8))：
- `AB(n=1)` — (12.66)(12.67) 的係數 A = 4(n+2)、B = 4(n+8)；Ising（n = 1）12、36。
- `beta(r, u, eps, n=1)` — dr/dℓ = 2r + A u/(1+r)、du/dℓ = εu − B u²/(1+r)²（本系列：書上 (12.37) 的 d 吸收進 u）。
- `beta_book(r, u, eps)` — 書上 (12.37)＋更正後的 (12.38)：d = 4 − ε 留在式子裡：2r + 12ud/(1+r)、εu − 36d u²/(1+r)²。
- `fixed_point(eps, n=1)` — Wilson–Fisher 不動點（精確，eps 可用 Fraction）：r* = −Aε/(2B+Aε)、u* = 4Bε/(2B+Aε)²；
- `fixed_point_numeric(eps, n=1)` — 
- `fixed_point_lowest(eps, n=1)` — 一階：r* ≈ −Aε/(2B)、u* ≈ ε/B（Ising −ε/6、ε/36；書上 u* → ε/36d）。
- `jacobian(r, u, eps, n=1)` — 
- `jacobian_fd(r, u, eps, n=1, h=1e-06)` — 
- `eigen(eps, n=1, which='wf')` — 線性化矩陣的特徵值（由大到小）：'gauss' 在 (0, 0) 是 (2, ε)；'wf' 在 Wilson–Fisher 點。
- `lambda_r_closed(eps, n=1)` — WF 點的相關特徵值（閉式）：矩陣 [[2 − Aε/B, ·], [·, −ε]]、非對角乘積 2Aε²/B。Ising ε = 1：(1+√22)/3 = 1.8968。
- `nu_first(eps, n=1)` — (12.59)(12.68)：ν = ½ + (n+2)ε/(4(n+8))（Fraction）。
- `nu_unexpanded(eps, n=1)` — 書上 (12.52)–(12.54) 不展開：ν = 1/(2 − Aε/B)（Ising 1/(2 − ε/3) = 3/(6−ε)，剛好是 Flory 3/(d+2)）。
- `nu_eigen(eps, n=1)` — 完整的一迴圈線性化：ν = 1/λ_r（數值特徵值）。
- `nu_from_flow(eps, n=1, deltas=(1e-05, 1e-07), Dist=0.05)` — (12.53)–(12.58) 的數值版：從 WF 點沿相關方向偏 δ 出發，量到 |r − r*| = Dist 的 ℓ*；ν = −Δℓ*/Δln δ（第三種算法）。
- `flow_line(r0, u0, eps=1.0, n=1, lmax=10.0, npts=40, box=(-0.45, 0.45, -0.001, 0.06))` — (r, u) 平面的一條流線（solve_ivp），跑出 box = (rmin, rmax, umin, umax) 就停 → (k, 2) 陣列（≤ npts 點）。
- `flow_end(r0, u0, eps=1.0, n=1, lmax=40.0)` — 往上（+1）或往下（−1）跑出去，或停在 WF 附近（0）。
- `r_critical(u0, eps=1.0, n=1)` — Ex. 12.4：臨界的 r(0)（二分法：再大就流向 +∞、再小就流向 −）。
- `r_critical_linear(u0, eps=1.0, n=1)` — Gaussian 點的 ε 特徵向量 (A, ε − 2)：r_c ≈ −A u0/(2 − ε)；ε → 0 為 −(A/2)u0（Ising −6u0，書上 r = t − 6ud）。
- `flow_starts(eps=1.0, n=1)` — 
- `u_analytic(ell, u0, eps, B=36)` — (12.41)（d 吸收進 u）：u(ℓ) = εu0 e^{εℓ}/(ε + B u0(e^{εℓ} − 1))（r = 0）。
- `u_numeric(ell, u0, eps, B=36)` — 
- `u_from_1240(u0, u1, eps, B=36)` — (12.40) 左邊的積分 ∫_{u0}^{u1} du/(εu − Bu²)（數值積分；應等於 ℓ）。
- `int_1248(u0, u1, eps, d, book=False)` — (12.47)–(12.49)：12d∫u dℓ = 12d∫ u du/(εu − 36du²) = −⅓ ln(ε − 36ud)|；book=True 照 (12.48) 少了分子的 u'。
- `int_1249(u0, u1, eps, d)` — 
- `t_closed(ell, t0, u0, eps, n=1)` — (12.51)（O(n)：指數 A/B）：t = t0 e^{2ℓ}[ε/(ε + B u0(e^{εℓ} − 1))]^{A/B}；大 ℓ ∝ e^{(2 − Aε/B)ℓ}。
- `t_numeric(ell, t0, u0, eps, n=1)` — (12.45) dt/dℓ = 2t − A u(ℓ) t 與 du/dℓ = εu − Bu² 一起數值積分。
- `flory_nu(d)` — 
- `flory_series(k)` — 3/(6 − ε) = ½ Σ (ε/6)^k 的第 k 個係數：½、1/12、1/72、1/432。
- `g_numeric(q0, g0, eps, B=36, eta=0.0)` — (12.86) q0 dg/dq0 = (−4 + d − 2η)g + B g²（−4 + d = −ε），從 q0 = 1 積到 q0。
- `pc_exponent(d, book=False)` — (12.89) 的冪次：u² r^{d−3}（＝ r·(u r^{−(4−d)/2})²）；book=True 照書上 u² r^{2d−3}。
- `pc_rhs(d, book=False)` — 右邊的組合：r^{+1}·(u r^{−(4−d)/2})² 的 r 冪次 d − 3；書上 r^{−1}·(…)² 是 d − 5。
- `watermelon(d, r)` — Fig. 12.27 的二迴圈（外動量 0）＝ ∫ dᵈx G(x)³（實空間；d < 3 時收斂）。
- `pc_numeric(d, r1=1.0, r2=4.0)` — 數值冪次：ln(I(r2)/I(r1))/ln(r2/r1) → d − 3（d = 2：−1、d = 2.5：−0.5）。
- `recap_numbers()` — 全書回顧表每一列的數字（字串）；check() 用兩種算法核對。
- `scene_range(ch)` — 第 ch 章的場景代號範圍，例如 'W101–W112'、'W1201–W1206'。
- `saw_size(N, nu)` — R ∝ N^ν 的例子：N = 1000 → √N = 31.62、N^{0.5625} = 48.70、N^{0.588} = 58.08。
- `summary()` — 場景卡與講義用的全部數字（字串已照卡上的小數位格式化）。
- `check()` — 

## `combkit.walk_gf`

walk_gf.py —— 《Elements of the Random Walk》第 2 章 Generating functions I 的數學（純 Python，不 import manim）

常數：`SQ_STEPS`、`SQ_NAMES`、`SC_STEPS`、`BCC_STEPS`、`FCC_STEPS`、`STEPS`、`UV_STEP`、`CHI_SMALL_Q`、`DIM`、`CELL_VOLUME`、`BIPARTITE`、`STEP_SCALE`、`CHI3_MEDIAN`、`SC_BASIS`、`BCC_BASIS`、`FCC_BASIS`、`MORTAL_MEAN`、`MORTAL_AT_ORIGIN`、`MORTAL_TRAIL_SEED`、`MORTAL_TRAIL_LEN`、`SQ_RATIOS`、`UNIV_TABLE`、`UNIV_SCALED10`、`CAUCHY_MEDIAN`、`MEDIANS`

- `exp_coeffs(n: int)` — 
- `half_binom_series(n: int)` — (1 − t)^{−1/2} = Σ C(2k,k)/4^k t^k。
- `legendre_gf(nmax: int)` — 把 (1 − t)^{−1/2}、t = 2xz − z² 展開，收集 z^n 的係數（x 的多項式）。
- `poly_mul(p, q)` — 
- `poly_eval(p, x)` — 
- `poly_int11(p)` — ∫_{−1}^{1} p(x) dx（精確）。
- `legendre_bonnet(nmax: int)` — 
- `ex22_integral(z: float)` — ∫_{−1}^{1} dx/sqrt(1 − 2xz + z²)，閉式：[−sqrt(1−2xz+z²)/z]_{−1}^{1} = (1 + z − |1 − z|)/z。
- `ex23_closed(y: float, z: float)` — 
- `ex23_coeffs(n: int)` — ex23_closed = Σ_k 2/(2k+1) (yz)^k → ∫P_n P_m dx = 2δ_{nm}/(2n+1)。
- `bessel_series(n: int, rho: float, terms: int=40)` — 
- `bessel_integral(n: int, rho: float)` — Ex. 2.4：J_n(ρ) = (1/2π)∫_{−π}^{π} e^{i(ρ sinθ − nθ)} dθ（取實部；虛部為 0）。
- `ideal_gas_Z(N: int, x)` — 
- `grand_Q(z: float, x: float)` — 
- `grand_probs(x: float, z: float, Nmax: int)` — 巨正則系綜裡粒子數 N 的機率 Z(N) z^N / Q（理想氣體 → Poisson(zx)）。
- `survival_prob(n: int, z)` — 
- `survival_mean(z)` — 
- `mortal_walkers(M: int, z: float, seed: int)` — 
- `mortal_trail(z: float, seed: int, nmax: int=10 ** 6)` — 
- `ellipk(k: float)` — K(k) = π / (2·AGM(1, sqrt(1−k²)))。
- `mortal_origin_exact(z: float)` — Σ_N z^N(1−z) C(N;0)/4^N = (1−z)·Σ_n C(2n,n)² (z/4)^{2n} = (1−z)(2/π)K(z)。
- `mortal_origin_series(z: float, nmax: int=4000)` — 
- `count1(N: int, d: int)` — 
- `count_grid(N: int, steps=SQ_STEPS)` — (2.7)：C(N; y) = Σ_i C(N−1; y − s_i)（最後一步來自鄰居），C(0; y) = δ_{y,0}。
- `count_grids(Nmax: int, steps=SQ_STEPS)` — 
- `count_sq(N: int, x: int, y: int)` — 
- `returns_sq(N: int)` — 
- `returns_sc(N: int)` — 
- `returns_bcc(N: int)` — 
- `returns_fcc(N: int)` — 
- `uv_walk(ucoins: str, vcoins: str)` — 
- `trail_sq(n: int, seed: int)` — 
- `chi_1d(q: float)` — 
- `chi_sq(qx: float, qy: float)` — 
- `chi_sc(qx: float, qy: float, qz: float)` — 
- `chi_bcc(qx: float, qy: float, qz: float)` — 
- `chi_fcc(qx: float, qy: float, qz: float)` — 
- `chi_from_steps(q, steps, scale: float=1.0)` — Σ_i e^{iq·w_i}，w_i = scale·steps[i]（對稱的鄰居 → 實數）。
- `g_fourier(z: float, chi: float)` — 
- `plane_wave_check(q: float, xs=range(-3, 4))` — max |cos(q(x−1)) + cos(q(x+1)) − 2cos q·cos(qx)|。
- `fourier_count_sq(N: int, x: int, y: int, M: int | None=None)` — (2.17)（二維、a = 1）：均分 M×M 點求積；M > N + |x| + |y| 時精確（三角多項式）。
- `fourier_count_sc(N: int, r=(0, 0, 0), M: int | None=None)` — 
- `chi2_terms()` — χ² = (Σ_i e^{iq·w_i})² 的 16 項：(第一步, 第二步, 是否為常數項＝回到原點)。
- `gauss_sc(N: float, r2: float=0.0)` — (2.20)，a = 1（書上版）。
- `gauss_sq(N: float, r2: float=0.0)` — 
- `gauss_lattice(N: int, kind: str, r2: float=0.0, parity: int=0)` — Z^N Ω (d/(2πN))^{d/2} e^{−d r²/(2N)} × 奇偶因子。r2 用最近鄰距離 1 的單位；
- `asym_returns_sq(N: int)` — 
- `asym_returns_1d(N: int)` — 
- `eq222(N: float, r: float, a: float, b: float)` — (2.22) 右邊（指數 −3r²/(2a²N)；書上印成 2aN）。
- `eq221_first_order(N: float, r: float, a: float, b: float)` — ∫ e^{−iqr − a²Nq²/6}(1 − bNq⁴) dq 的數值積分（核對 (2.22)）。
- `coin_quartic(N: int, d: int)` — 一維擲幣：cos^N q = e^{−Nq²/2 − Nq⁴/12 − …}，即 (2.21) 的 a² = 3、b = 1/12；兩個鞍點 → 乘 2/(2π)。
- `p_gauss_book(r: float, r0: float=1.0)` — 
- `p_gauss(r: float, r0: float=1.0)` — 
- `radial_integral(p, r0: float=1.0, R: float=60.0, n: int=20000)` — 
- `p_cauchy(r: float, r0: float=1.0)` — 
- `chi_cauchy(q: float, r0: float=1.0)` — 
- `chi_cauchy_numeric(q: float, r0: float=1.0, R: float=400.0, n: int=200000)` — (2.27) 第二行：(4/π)∫_0^∞ sin(qr) r r0 / (q (r²+r0²)²) dr。
- `P_cauchy_N(r: float, N: int, r0: float=1.0)` — 
- `P_cauchy_N_numeric(r: float, N: int, r0: float=1.0)` — (2.31) 第一行：(4π/(2π)³)∫_0^∞ e^{−Nqr0} q sin(qr)/r dq。
- `cauchy_radial_cdf(R: float, r0: float=1.0)` — 
- `cauchy_radial_median(r0: float=1.0)` — 
- `steps_gauss_3d(n: int, r0: float, rng: random.Random)` — 
- `steps_cauchy_3d(n: int, r0: float, rng: random.Random)` — 三維各向同性 Cauchy（多變量 t，自由度 1）：r0·Z/|W|，Z ~ N(0, I₃)、W ~ N(0,1)；密度正是 (2.26)。
- `trail_3d(steps)` — 
- `median_distance(kind: str, N: int, M: int, seed: int, r0: float=1.0)` — 
- `prob_grid_sq(N: int)` — 
- `diffuse_sq(P: dict)` — (2.32)，d = 2：P(N; y) = ¼ Σ_nn P(N−1; y − w_i)。
- `variance(P: dict)` — 
- `ex28_sides(N: float, r: float)` — P = (3/(2πN))^{3/2} e^{−3r²/(2N)}（a = 1）：∂P/∂N 與 (1/6)∇²P（徑向拉普拉斯 P'' + 2P'/r）。
- `g_cont(z: float, q: float, d: int=1)` — 
- `g_cont_book(z: float, q: float, d: int=1)` — 
- `G1_exact(z: float, x: int)` — 
- `G1_fourier(z: float, x: int, n: int=4000)` — 
- `G1_continuum(z: float, x: float)` — 
- `gauss_moment(n: int, a: float=1.0)` — 
- `gauss_moment_frac(n: int, a=1)` — (2:S1-6) 去掉 sqrt(π/a) 的有理部分 n!/((n/2)!(4a)^{n/2})。
- `gauss_moment_numeric(n: int, a: float=1.0)` — 
- `gauss_gen(a: float, b: float)` — 
- `square_complete(a: float, b: float, x: float, book: bool=False)` — 
- `dot(u, v)` — 
- `cross(u, v)` — 
- `triple(a1, a2, a3)` — 
- `reciprocal(a1, a2, a3)` — 
- `roots_sum(m: int, n: int)` — 
- `series_coeffs_power(alpha: float, zc: float, nmax: int)` — (zc − z)^{−α} = zc^{−α} Σ_n [α(α+1)…(α+n−1)/n!] (z/zc)^n。
- `coeff_power_exact(N: int, alpha: float, zc: float)` — 
- `coeff_power_asym(N: int, alpha: float, zc: float)` — 
- `coeff_two_poles(N: int, a: float, b: float, zc: float, zd: float)` — 
- `coeff_log_exact(N: int, alpha: float, zc: float)` — −(zc − z)^{−α} ln(zc − z)；ln(zc − z) = ln zc − Σ_{k≥1} (z/zc)^k / k。
- `digamma(x: float)` — 
- `coeff_log_asym(N: int, alpha: float, zc: float, book: bool=False, terms: int=3)` — (2:S3-11)：d/dα [zc^{−N−α} N^{α−1}/Γ(α)] = [−ln zc − ψ(α) + ln N]·zc^{−N−α}N^{α−1}/Γ(α)；
- `check()` — 

## `combkit.walk_rec`

walk_rec.py —— 《Elements of the Random Walk》第 3 章 Generating functions II（回家、維度、走過幾個點）的數學

常數：`EULER_GAMMA`、`Z`、`BIPARTITE`、`STEPS`、`_I0_ASYM`、`B1_SC`、`G_C`、`SIM_SEED`、`SIM_RETURNED`、`SIM_RETURNED_100`、`SIM_COUNTS_SEED`、`SIM_COUNTS_SC`、`SIM_DISTINCT_SEED`、`SIM_DISTINCT`

- `CT(m: int)` — 一維 m 步回到原點的走法數 C(m, m/2)（m 奇數為 0）。
- `walks_1d(N: int, x: int=0)` — 
- `visit_counts_1d(N: int, w: int, x: int=0)` — 
- `visit_counts_gf_1d(N: int, w: int, x: int=0)` — 
- `visit_poly(counts: dict)` — 
- `counts_from_poly(p)` — 
- `virial_terms_1d(N: int, w: int, x: int=0)` — 
- `never_return_1d(N: int)` — 
- `never_return_1d_brute(N: int)` — 
- `never_return_1d_gf(nmax: int)` — 
- `escape_1d(N: int)` — 
- `escape_1d_asym(N: float)` — 
- `escape_1d_book(N: float)` — 
- `escape_biased(p: float)` — 
- `escape_biased_series(p: float, N: int)` — [z^N] (1/(1−z))/G_p(z; 0)，G_p = Σ C(2k,k)(pq)^k z^{2k}（機率的生成函數，z_c = 1）。
- `escape_biased_dp(p: float, N: int)` — 
- `returns_count(kind: str, N: int)` — 
- `return_probs(kind: str, nmax: int)` — 
- `first_return_probs(kind: str, nmax: int)` — f_0..f_nmax：第一次回家在第 n 步的機率（更新方程 u_n = Σ_{k≤n} f_k u_{n−k}，f_0 = 0）。
- `no_return_probs(kind: str, nmax: int)` — 
- `return_count_dist(kind: str, N: int, mmax: int)` — N 步內剛好回家 m 次的機率（m = 0..mmax）：P(≥ m) = Σ_{t≤N} f^{*m}(t)。
- `never_return_dp(kind: str, N: int)` — 
- `no_return_sq_book(N: float)` — 
- `no_return_sq_refined(N: float)` — 
- `log10_steps_for(p: float)` — 
- `K_d(d: int)` — 
- `K_d_gauss(d: int)` — 
- `tail_integral(d: int, eps: float)` — 
- `tail_integral_numeric(d: int, eps: float)` — 
- `i0e(y: float)` — e^{−y} I_0(y)（y ≥ 0）：小 y 用級數、大 y 用漸近展開。
- `G0(kind: str, x: float)` — 
- `G0_series(kind: str, x: float, nmax: int=4000)` — 
- `sc_correction_coeff()` — 
- `watson_gamma(kind: str)` — 
- `watson_sc_bessel()` — 
- `hurwitz_zeta(s: float, a: float, M: int=12)` — ζ(s, a) = Σ_{j≥0} (a+j)^{−s}（Euler–Maclaurin）。
- `watson_bcc_series(K: int=200)` — Σ_{k≤K} c_k³ + 尾巴；c_k = C(2k,k)/4^k ≈ (πk)^{−1/2}(1 − 1/8k + 1/128k² + 5/1024k³)，
- `watson_fcc_series(nmax: int=60)` — Σ_{n≤nmax} u_n + (1/√2)(3/2π)^{3/2} ζ(3/2, nmax+1)（高斯尾巴；fcc 單胞體積 2、每座標變異數 2/3）。
- `escape(kind: str)` — 
- `f_m(kind: str, m: int)` — 
- `new_site_probs_brute(kind: str, n: int)` — 
- `distinct_sites_brute(kind: str, n: int)` — 
- `distinct_sites_1d(n: int)` — 
- `distinct_sites(kind: str, nmax: int)` — 
- `footprint_1d_asym(n: float)` — 
- `footprint_2d_book(n: float)` — 
- `footprint_2d_mw(n: float)` — 
- `simulate_first_returns(kind: str, M: int, N: int, seed: int)` — 
- `simulate_return_counts(kind: str, M: int, N: int, seed: int)` — 
- `simulate_distinct(kind: str, M: int, n: int, seed: int)` — 
- `trail(kind: str, n: int, seed: int)` — 
- `check()` — 

## `combkit.walk_rg`

walk_rg.py —— 《Elements of the Random Walk》第 11 章 Scaling, fractals, and renormalization 的數學

常數：`F`、`LN4_LN3`、`LN2_LN3`、`_ROT60`、`MASS_GEN`、`MASS_K`、`BOX_OFFSET`、`BOX_K`、`BOX_K_CANTOR`、`REPLICAS`、`RW_SEED`、`RW_NS`、`RW_M`、`SAW_NEFF`、`COLLAPSE_R`、`COLLAPSE_HMAX`、`COLLAPSE_POINTS`、`A_BOOK`、`COBWEB_R0`、`COBWEB_N`、`SMALL_R`、`SMALL_H`、`ISING_K0`、`ISING_FIELD`、`RING_NS`、`XI_K`、`FREE_K`、`ALPHA_N`、`FLOW_R0`、`FLOW_H0`、`FLOW_ELL`、`TOY_A`、`TOY_STARTS`、`RG_CASES`、`XI_R`

- `koch_points(gen, p0=(0.0, 0.0), p1=(1.0, 0.0))` — 第 gen 代 Koch 曲線的頂點 (4^gen + 1, 2)，從 p0 到 p1（突起在前進方向的左邊）。
- `koch_counts(gen)` — (段數 4^gen, 總長 (4/3)^gen, 每段長 3^−gen)（Fraction）。
- `cantor_intervals(gen)` — 第 gen 代 Cantor 集的區間 [(a, b)]（Fraction，2^gen 個）。
- `cantor_counts(gen)` — (段數 2^gen, 總長 (2/3)^gen, 每段長 3^−gen)（Fraction）。
- `koch_mass(R, gen=MASS_GEN)` — 以起點 (0, 0) 為圓心、半徑 R 的圓內 Koch 曲線的份量（第 gen 代，以段中點判斷；全長 = 1）。
- `cantor_mass(R, gen=12)` — 以左端點 0 為中心、半徑 R 的區間內 Cantor 集的份量（第 gen 代；全部 = 1）。
- `mass_table(kind='koch')` — [(k, R = 3^−k, n(R))]：Koch n = 4^−k、Cantor n = 2^−k（(11.1)：n(R/3) = n(R)/4）。
- `mass_radius_dim(kind='koch', Rs=None)` — ln n(R) 對 ln R 的最小平方斜率。Rs 預設 3^−k（k = 0..4，正好 ln4/ln3、ln2/ln3）；
- `box_counts(kind='koch', ks=BOX_K, base=3)` — [(ε, 盒子數)]：邊長 ε = base^−k 的方格（Cantor 用線段）裡有曲線的個數（格線位移 BOX_OFFSET）。
- `box_dim(kind='koch', ks=None, base=None)` — 盒子計數的維度：ln N(ε) 對 ln(1/ε) 的斜率（第二種算法；Koch 1.2619、Cantor 0.6309 附近）。
- `replica_dim(nrep, mag)` — (11.6)：p = ln ℛ / ln ℳ（ℛ 個複本，每個放大 ℳ 倍變回原物）。
- `rw_paths(Nmax=RW_NS[-1], M=RW_M, seed=RW_SEED)` — M 條二維正方格子普通漫步（每步 E N W S 各 1/4），形狀 (M, Nmax+1, 2)。
- `rw_rg2(N, M=RW_M, seed=RW_SEED)` — 前 N 步（N+1 個點）的迴轉半徑平方 R_g² 的 M 條平均（固定種子）。
- `rg2_exact(N)` — ⟨R_g²⟩ = N(N+2)/(6(N+1))（每步長 1，任何維度；Σ_{i<j}|i−j| / (N+1)²）。
- `rw_df(Ns=RW_NS, exact=False)` — 普通漫步的質量－半徑：ln N 對 ln R_g 的斜率（→ 2）。exact=True 用 rg2_exact。
- `rw_trail(N=1500, seed=RW_SEED)` — 畫圖用的一條普通漫步（N+1 個格點座標）。
- `saw_df(d)` — 自迴避漫步的碎形維度 1/ν（d = 1、2、4 是 Fraction；三維 ν = 0.588 只引用）。
- `saw_df_eff(N)` — 有限 N 的有效維度 2/(2ν_eff)（walk_saw.two_nu_eff，二維精確列舉）。
- `landau_m(r, h, u=1.0)` — F/V = r m²/2 + u m⁴/4 − h m 的平衡磁化（h ≥ 0；u m³ + r m = h 的實根中 F 最小者）。
- `landau_m_bisect(r, h, u=1.0)` — 同上，用二分法（第二種算法；h > 0 時根唯一的正根，或 r < 0、h = 0 時的正根）。
- `landau_scaled(x, sign=1)` — 標度函數 f(x)：y = m/|r|^{1/2}、x = h/|r|^{3/2}（u = 1）滿足 sign·y + y³ = x（(11.16)）。
- `landau_curve(r, n=40, hmax=COLLAPSE_HMAX)` — 畫圖用 (h, m(r, h))，n 點。
- `collapse_curve(r, n=40, hmax=COLLAPSE_HMAX)` — 同上換成 (h/r^{3/2}, m/r^{1/2})（r > 0）。
- `mf_rescale_check(r=0.3, h=0.2, d=3, bs=(0.5, 2.0, 3.0))` — (11.10)–(11.11)：m(r, h) = b^{−d/4} m(r b^{d/2}, h b^{3d/4})（u 不變）的最大誤差。
- `book1116_limit(r, h)` — p. 263：書上說 f(h/r^{3/2}) → h^{1/3} r；應為 → h^{1/3} r^{−1/2}（即 f(x) ≈ x^{1/3}）。
- `gauss_m(r, h)` — Gaussian 模型（只有 q = 0 的模態受外場）：m = h/r（r > 0）。
- `gauss_rescale_check(d, r=0.3, h=0.2, bs=(0.5, 2.0, 3.0))` — (11.22)：m = b^{(2−d)/2} m(r b², h b^{(d+2)/2}) 的最大誤差（m = h/r）；(11.24) 的形狀 r^{(d−2)/4}F(h/r^{(d+2)/4}) 也核對。
- `gauss_exponents(d)` — Ex. 11.4：由 (11.24) 讀出 β = (d−2)/4、γ = 1、δ = (d+2)/(d−2)、α = 2 − d/2、ν = 1/2（Fraction）。
- `scaling_combos(d)` — (Landau 的 h/r^{3/2} 指數, Gaussian 的 h/r^{(d+2)/4} 指數, Landau 前因子 1/2, Gaussian 前因子 (d−2)/4)：d = 4 時兩兩相同。
- `square_check(r=0.5, a=1.0, S2=0.3, S4=-0.7, h=0.0)` — (11.28)→(11.30)：∫dS3 exp(−r/2 S3² − a/2(S3−S2)² − a/2(S3−S4)² + h S3) 的 (數值積分, 完成平方的閉式)。
- `square_book_form(r=0.5, a=1.0, S2=0.3, S4=-0.7)` — (11.30) 照書上的寫法：√(2π/(r+2a)) exp[−a²(S2−S4)²/(2(r+2a)) − ar(S2²+S4²)/(2(r+2a))]（對的）。
- `decimate_gauss(r, a=A_BOOK, h=0.0)` — 抽掉奇數格點、還沒重新標度：(r', a', h')＝(r(r+4a)/(r+2a), a²/(r+2a), h(r+4a)/(r+2a))（(11.32)(11.33)）。
- `spin_factor(r, a=A_BOOK)` — (11.34) 的自旋因子 √((r+2a)/a)（舊自旋 = 因子 × 新自旋；小 r → √2）。
- `rr_gauss(r, a=A_BOOK)` — (11.36)：r'' = r(r+4a)/a（a'' = a）。
- `hh_gauss(r, h, a=A_BOOK)` — (11.38)：h'' = h(r+4a)/√(a(r+2a))（小 r → 2^{3/2} h）。
- `gauss_rescaled(r, a=A_BOOK, h=0.0)` — decimate_gauss 再乘自旋因子的平方 / 一次方（第二種算法）→ (r'', a'', h'')。
- `ring_matrix(N, r, a=A_BOOK)` — 
- `ring_lnZ(N, r, a=A_BOOK, h=0.0)` — N 個自旋的 Gaussian 環（週期，N ≥ 3）：ln Z = (N/2)ln 2π − ½ ln det M + ½ h²·1ᵀM⁻¹1。
- `ring_decimation_check(N=16, r=0.5, a=A_BOOK, h=0.2, book=False)` — ln Z_N(r, a, h) ＝ (N/2)[½ ln(2π/(r+2a)) + h²/(2(r+2a))] + ln Z_{N/2}(r', a', h') 的誤差（精確，不必小 r）。
- `gauss_m_invariance(r, h, a=A_BOOK)` — m = h/r 與「自旋因子 × h''/r''」（一次抽格＋重新標度）相同：回傳差。
- `book1147_m(r, h, n)` — 照書上 (11.47) m = 2^{−n/2} f(r 2^{2n}, h 2^{3n/2})（f 用精確的 h/r）；正確是 2^{+n/2}。回傳 (書上, 更正, 精確 h/r)。
- `gauss_iterate(r0, n, a=A_BOOK)` — [r^(0), …, r^(n)]（(11.39)）。
- `cobweb_points(r0=COBWEB_R0, n=COBWEB_N, a=A_BOOK)` — Fig. 11.7 的蛛網折線：(r0, 0) → (r0, r1) → (r1, r1) → (r1, r2) → …（2n 個轉角＋起點）。
- `rr_curve(n=40, xmax=None, a=A_BOOK, ymax=10.0)` — Fig. 11.6 的曲線 (r, r'')，r 從 0 到 r''= ymax 的地方（a = 1：r = −2 + √14 = 1.7417）。
- `small_r_table(n=5, r=SMALL_R, h=SMALL_H, a=A_BOOK)` — [(k, r^(k)/(4^k r), h^(k)/(2^{3k/2} h), 自旋總因子/2^{k/2})]（(11.41)–(11.45)；小 r 時都 ≈ 1）。
- `gauss_fixed_points(a=A_BOOK)` — r'' = r 的根：0（不穩定，斜率 4 = 2^{Λ_r}）與 −3a（r + 2a < 0，積分發散，不物理）。
- `chain_lambdas()` — 抽格 b = 2 的特徵值 → Λ = ln(特徵值)/ln b：r 的 4 → 2、h 的 2^{3/2} → 3/2、自旋 √2 → 1/2 = (2−d)/2（d = 1）。
- `ising_A(K)` — (11.54)：A = 2√cosh 2K。
- `ising_Kp(K)` — (11.55)：K' = ½ ln cosh 2K。
- `ising_pair_check(K)` — (11.52)–(11.57)：Σ_{S3} e^{K S3(S2+S4)} 與 A e^{K' S2 S4} 在四種 (S2, S4) 的最大差。
- `book1153(K)` — (11.53) 照書上：左邊 cosh K(S2+S4)（同號時 cosh 2K），右邊 2cosh 2K → (左邊, 書上的右邊, 正確左邊 2cosh K(S2+S4))。
- `ex118(K, H)` — Ex. 11.8：Σ_{S3} e^{S3(K(S2+S4)+H)} = A e^{K1' S2S4 + K2'(S2+S4)}
- `ex118_check(K, H)` — Ex. 11.8 的四種 (S2, S4) 直接加總 vs 公式的最大差。
- `ising_iterate(K0=ISING_K0, n=5)` — (11.62)：K_{n+1} = ½ ln cosh 2K_n 的 [K_1 = K0, K_2, …]（→ 0）。
- `ring_Z_brute(N, K, H=0.0)` — N 個 ±1 自旋的環：逐一列舉 2^N 個組態（N ≤ 16）。
- `ring_Z_transfer(N, K)` — 轉移矩陣：Z = (2cosh K)^N + (2sinh K)^N。
- `ring_Z_decimation(N, K, book=False)` — (11.63)：N = 2^k 的環一直抽格到剩 1 個自旋：Z = Π_{j=1}^{k} A(K_j)^{N/2^j} · 2e^{K_{k+1}}
- `x_of_K(K)` — x = e^{−2K}（Ex. 11.9）。
- `x_map(x)` — Ex. 11.9：x' = 2x/(1+x²)（由 e^{2K'} = cosh 2K）。
- `x_iterate(x0, n)` — 
- `x_fixed_points()` — x' = x 的根：x = 0（T = 0，不穩定，斜率 2）與 x = 1（T = ∞，穩定，斜率 0）（x = −1 不物理）。
- `x_slope(x)` — dx'/dx = 2(1−x²)/(1+x²)²：x = 0 → 2、x = 1 → 0。
- `xi_exact(K)` — 一維 Ising 的關聯長度 ξ = −1/ln tanh K（＝ walk_crit.ising1d_xi）。
- `xi_ratio(K)` — ξ / e^{2K}（→ ½；Ex. 11.9(b)：ξ ∝ 1/x = e^{2J/k_BT}）。
- `tanh_rg_check(K)` — tanh K' = tanh² K（精確）⇒ ξ(K') = ξ(K)/2：回傳 (|tanhK' − tanh²K|, ξ(K)/ξ(K') − 2)。
- `free_energy_ratio(K, N=None)` — −F/(NJ) = ln Z/(NK)：N = None 用無限長 ln(2cosh K)/K；N = 2^k 用抽格的連乘（→ 1：F → −NJ）。
- `free_energy_series(K, jmax=60)` — 無限長鏈：ln Z/N = Σ_j 2^{−j} ln A(K_j)（(11.63) 取 N → ∞；第二種算法）。
- `alpha_q(q, a=A_BOOK, c=1.0)` — 一維 Gaussian 鏈的 Fourier 係數：(a/2)Σ(S_i − S_{i+1})² = Σ_q a(1 − cos qc)|S(q)|²；小 q：a c² q²/2。
- `alpha_q_book(q, a=A_BOOK, c=1.0)` — p. 273 書上 α(q) = −2a(1 − cos qc)（負號與 2 倍都不對）。
- `alpha_table(N=ALPHA_N, a=A_BOOK)` — [(k, q = 2πk/N, a(1−cos q), aq²/2, 書上)]，k = 0..N/2。
- `fourier_check(N=ALPHA_N, r=0.5, a=A_BOOK, seed=1105)` — 隨機實數自旋：Σ_i [r/2 S_i² + a/2(S_i−S_{i+1})²] ＝ Σ_q [r/2 + a(1−cos q)]|S(q)|²（S(q) = N^{−1/2}Σ S_i e^{−iqi}）的相對誤差；
- `shell_fraction(d, b=2)` — 布里淵區每邊縮成 1/b：拿掉的模態比例 1 − b^{−d}（d = 2：3/4）。
- `shell_rg(r, h, d, b=2)` — (11.71)(11.72) 與 b 的推廣：(b² r, b^{(d+2)/2} h)。
- `shell_rg_steps(r, h, d, b=2)` — 一步一步：q → q/b（Jq² → Jq²/b²）、N → b^d N、S → bS（保持 J）→ (r', h')（第二種算法）。
- `flow(r0, h0, d, ell)` — (11.82)(11.83) 的解：r(ℓ) = r0 e^{2ℓ}、h(ℓ) = h0 e^{(d+2)ℓ/2}。
- `flow_numeric(r0, h0, d, ell)` — 同上，solve_ivp（RK45）數值積分（第二種算法）。
- `flow_line(r0, h0, d, ell_max, n=40)` — 畫圖用流線 [(r(ℓ), h(ℓ))]，ℓ ∈ [0, ell_max]，n 點（h ∝ |r|^{(d+2)/4}）。
- `m24(r, h, d, Ffn=None)` — (11.24)：m = r^{(d−2)/4} F(h/r^{(d+2)/4})（預設 F(x) = x/(1+x²)，任意可微的 F 都行）。
- `pde_residual(d, r=0.4, h=0.3, eps=1e-05, Ffn=None)` — (11.87)：[−(d−2)/2 + 2r ∂_r + (d+2)/2 h ∂_h] m 用中央差分（m = (11.24)）；回傳殘差 ÷ |m|。
- `char_check(d, r=0.4, h=0.3, ells=(0.5, 1.0, 2.0), Ffn=None)` — 特徵線：e^{(2−d)ℓ/2} m(r(ℓ), h(ℓ)) 與 ℓ 無關（(11.86)）：最大相對差。
- `toy_eigen(A=TOY_A)` — 2×2 Fraction 矩陣的特徵值與特徵向量（特徵多項式 λ² − tr λ + det，判別式要是完全平方）：
- `toy_flow(c1, c2, ell)` — (11.95)：δκ(ℓ) = c1 e^{2ℓ}(2, 1) + c2 e^{−3ℓ}(1, −2)。
- `toy_flow_expm(c1, c2, ell)` — 同上，用矩陣指數 e^{Aℓ} δκ(0)（第二種算法）。
- `toy_flow_line(c1, c2, ell_max=1.0, n=30)` — 畫圖用流線（n 點）；c1 = 0 的線留在臨界線（無關方向）上流進不動點。
- `rg_exponents(Lr, Lh, d)` — (11.105)–(11.108)＋ν = 1/Λ_r → dict(alpha, beta, gamma, delta, nu)（Fraction）。
- `rg_exponents_widom(Lr, Lh, d)` — 第二種算法：α = 2 − d/Λ_r、能隙 Δ = Λ_h/Λ_r 代入 walk_crit.widom_exponents（第 9 章 Ex. 9.1–9.2）。
- `lambdas_from(nu, beta, d)` — 反過來：Λ_r = 1/ν、Λ_h = d − β/ν（第三種核對）。
- `gauss_lambdas(d)` — (11.109)(11.110)：Λ_r = 2、Λ_h = (d+2)/2。
- `xi_from_flow(r, Lr, D=1.0, Kc=1.0)` — (11.99)–(11.103)：K r e^{Λ_r ℓ*} = D ⇒ ξ = e^{ℓ*} = (K r/D)^{−1/Λ_r} → (ℓ*, ξ)。
- `xi_from_flow_numeric(r, Lr, D=1.0, Kc=1.0)` — 同上，數值積分 dδ/dℓ = Λ_r δ（δ(0) = K r）直到 δ = D（事件）（第二種算法）。
- `summary()` — 
- `check()` — 

## `combkit.walk_saw`

walk_saw.py —— 《Elements of the Random Walk》第 7 章 Path integrals and self-avoidance 的數學

常數：`F`、`STEPS2`、`EX_SPLIT`、`EX71`、`SAW_KNOWN_C`、`SAMPLE_SEEDS`、`SECOND_ORDER`、`EX_CONV`、`DYSON_TOY`、`MF_CASES`、`NU_QUOTED`

- `count1(N, x)` — 一維 N 步從 0 到 x 的走法數。
- `count2(N, x, y)` — 二維正方格子 N 步從原點到 (x, y) 的走法數（u = x+y、v = x−y 兩個獨立的一維）。
- `count_brute(N, end, dim)` — 暴力列舉 (2·dim)^N 條路線，數終點 = end 的條數。
- `split_terms(N, M, end, dim)` — (7.3) 的每一項：(中間點 r, C(M; 0→r), C(N−M; r→end))，只列乘積非零者。
- `split_sum(N, M, end, dim)` — 
- `multi_split(N, Ms, end, dim)` — (7.5)：依序走 Ms[0], Ms[1], … 步，對每個中間點求和（逐段摺積的分布）。
- `gauss1(M, x, d=3, a=1.0, book=False, book711=False)` — (7.6) 一段高斯的一個直角分量。
- `gauss_conv(M1, M2, x, **kw)` — 
- `conv_ratio(M1, M2, x=0.7, book=False)` — 
- `lattice_var(M, d=3)` — 簡單立方格子 M 步後 x 分量的變異數：x 分量每步以 1/d 的機率 ±1。
- `saw_enum(Nmax=14)` — 二維自迴避漫步：c_N 與 Σ R²（N = 0..Nmax）。對稱：第一步向東（×4），第一次轉彎向北（×2）。
- `saw_c(N)` — 
- `saw_R2(N)` — 
- `saw_frac(N)` — 
- `all_walks_xy(N)` — 
- `n_coinc(N)` — 
- `saw_brute(N)` — 
- `rw_R2_brute(N)` — 
- `saw_list(N)` — 
- `sample_rw(N, seed=702)` — 
- `sample_saw(N, seed=702)` — 
- `two_nu_eff(N)` — 
- `mu_eff(N)` — 
- `ie_terms(N)` — 
- `ie_terms_subsets(N)` — 
- `order1_formula(N)` — 
- `ie_partial(N, terms=None)` — 
- `weighted_count(N, f)` — 
- `order2_types(N)` — 
- `matchings(k)` — 
- `chord_count(k)` — 
- `is_irreducible(m)` — 
- `irreducible_count(k)` — 
- `reversal_classes(k)` — 
- `dyson_counts(kmax=4)` — 
- `convolve(a, b)` — 
- `gf_value(coeffs, z)` — 
- `gf_check(z=0.1, n=80)` — 
- `fourier_conv_error(n=16, seed=7)` — 
- `dyson_partial(g0, sigma, n)` — 
- `dyson_closed(g0, sigma)` — 
- `dyson_book35(g0, sigma)` — 
- `dyson_book33(g0, sigma)` — 
- `g0_1d(z, q)` — 
- `sigma1_1d(z)` — 
- `sigma1_1d_quad(z)` — 
- `g_dyson_1d(z, q, f, n=None)` — 
- `power_exp(l, d)` — 
- `power_exp_count(l, d)` — 
- `power_table(dmax=5, lmax=4)` — 
- `loop_slope(case, e1=1e-06, e2=1e-08)` — 
- `G_MF(x, Ns, f)` — 
- `G_MF_quad(x, Ns, f)` — 
- `cmf_ratio(m, Ns, f, method='quad')` — Ns z_c^m C_MF(m) = (1/m!) ∫_0^∞ t^m e^{−t − f t²/Ns} dt（t = Ns λ）。
- `cmf_asym(m, Ns, f)` — 
- `cmf_book59(m, Ns, f)` — 照書上 (7.59)：指數 −Ns(fλ² + Ns λ) + m ln λ，乘 Ns^{m+1}/m!（對數空間數值積分）。
- `ex75(Ns, x=0.5, f=1.0)` — 
- `ex75_big(Ns, x=1.5, f=1.0)` — 
- `gmf_series(x, Ns, f, mmax=400)` — 
- `eq755(z0, z, zc)` — 
- `G1_lattice(z, x)` — 
- `eq747_residual(z, x, book=False)` — 一維、a = 1、z_c = 1/2、δ 換成 δ_{x,0}：更正版 (1−z/z_c)G − zΔG − δ；書上 zΔG − (z/z_c − 1)G − δ。
- `eq748_eigen(q, book=False, x=0.3, h=0.001)` — 
- `flory_F(R, m, d, u=1.0, c=1.0)` — (7.63) 的指數；c = 熵那一項的係數（書上 1；高斯的正確係數 d/2 不改變指數）。
- `flory_Rstar(m, d, u=1.0, c=1.0)` — 
- `flory_Rstar_num(m, d, u=1.0, c=1.0)` — 
- `flory_nu(d)` — 
- `flory_slope(d, m1=1000.0, m2=1000000.0, c=1.0)` — 
- `summary()` — 
- `check()` — 

## `combkit.walk_scale`

walk_scale.py —— 《Elements of the Random Walk》第 8 章 Properties of the random walk: introduction to scaling 的數學

常數：`WIDTH_N`、`WIDTH_M`、`WIDTH_SEED`、`TRAIL_SEED`、`SUBST_Y`、`SUBST_EPS`、`COLLAPSE_EPS`、`COLLAPSE_X`、`XI_CASES`、`SD_N`、`SD_X`、`FISHER_NU`、`ETA_2D`、`NU_2D`、`MU_QUOTED`、`GAMMA_QUOTED`、`RATIO_N`、`SA_N`、`UPPER_CRITICAL_D`

- `pareto_alpha(y, d=3)` — 
- `delta_of(y)` — 
- `moment2_trunc(y, R)` — (8.2)：⟨r²⟩_R = ∫_1^R y r^{−1−y} r² dr。
- `moment2_trunc_quad(y, R)` — 
- `chi_pareto(q, y, d=3)` — χ(q) = ⟨e^{iq⃗·r⃗}⟩：d = 3 平均 sin(qr)/(qr)、d = 1 平均 cos(qr)（QAWF 振盪積分）。
- `B_pareto(y, d=3)` — 
- `B_pareto_quad(y, d=3)` — B = y ∫_0^∞ u^{−1−y}(1 − sin u/u) du（d = 3）或 y ∫_0^∞ u^{−1−y}(1 − cos u) du（d = 1）。
- `chi_small(q, y, d=3)` — 
- `chi_ratio(q, y, d=3)` — 
- `chi_slope(y, d=3, q=0.001)` — 
- `sample_steps(rng, M, y, d=3)` — 
- `median_width(N, y, M=WIDTH_M, seed=WIDTH_SEED)` — 
- `width_pred(N, y)` — 
- `width_slope(y)` — 
- `trail(N, y, seed=TRAIL_SEED)` — 
- `levy_density(r, s, y)` — 
- `levy_tail(r, s, y)` — 
- `levy_slope(r, s, y, h=1.05)` — 
- `tail_exponent(delta, d=3)` — 
- `subst_integral(r, y, eps)` — 
- `subst_closed(r, y, eps)` — 
- `subst_book(r, y, eps)` — 照書上 w = k/r（k = rw、dk = r dw）：r^{y+1}∫ e^{i r² w} w^y e^{−ε r w} dw——r 仍留在指數裡。
- `zc(d)` — 
- `AB(d)` — 
- `chi_axis(q, d)` — 
- `g_lattice(z, q, d=1)` — 
- `g_88b(z, q, d=1)` — 
- `g_88c(z, q, d=1)` — 
- `collapse(eps, x, d=1)` — 
- `collapse_limit(x, d=1)` — 
- `g_general(tau, q, nu, eta)` — 
- `gamma_numeric(nu, eta, q=1e-12)` — 
- `G_lattice_sc(z, n)` — ∫_0^∞ e^{−t} I_n(2zt) I_0(2zt)² dt（1/(1 − zχ) = ∫ e^{−t(1−zχ)} dt，每個方向 ∫ e^{2zt cos q} e^{iqn} dq/2π = I_n(2zt)）。
- `xi_88c(x)` — 
- `xi_lattice(x)` — 
- `F3(u)` — 
- `G_yukawa(x, r)` — 
- `G_ratio(x, n)` — 
- `G_yukawa_ft(x, r)` — (8.8c) 的數值逆 Fourier：(1/(2π²r))∫ q sin(qr) (a/b)/(q² + m²) dq（第二種算法；m = 1/ξ）。
- `ratio_exact(N, x)` — 
- `sd_K(nu, B, zc_, book=False)` — 
- `sd_ratio(N, r, nu, B, zc_, book=False)` — 
- `sd_delta(N, r, nu, B, zc_)` — 
- `sd_delta_num(N, r, nu, B, zc_)` — 
- `sd_phi_num(N, r, nu, B, zc_)` — 
- `sd_K_dim(d)` — 
- `fisher(nu)` — 
- `fisher_num(nu, N=10 ** 6, r=1000.0)` — 
- `gamma_exp(eta, nu)` — 
- `growth(gamma, zc_)` — 
- `log_coeff_zN(N, gamma, zc_)` — ln[z_c^N × (z^N 在 (z_c − z)^{−γ} 的係數)] = ln Γ(N+γ) − ln Γ(γ) − ln N! − γ ln z_c。
- `p_numeric(gamma, zc_, N=1000)` — 
- `ratio_method(N, mu=MU_QUOTED)` — 
- `theta(gamma, nu)` — 
- `ex85_s(d, nu)` — 
- `return_slope(d, N)` — 
- `kin_factor(l1, l2)` — 
- `int_factor(l1, l2, d)` — 
- `int_factor_book86(l1, l2, d)` — 
- `rescale_check(l1, l2, d, n=200, w=0.5, seed=804)` — 離散高斯鏈 r_i（s_i = iΔs）；K = Σ|Δr|²/Δs、V = Σ_{i≠j} Δs² g_w(r_i − r_j)（g_w 是寬 w 的歸一高斯＝δ 的近似）。
- `sa_amplitude(N, d)` — 
- `flory_l1(l2, d)` — 
- `flory_l1_num(l2, d)` — 
- `nu_rescale(d)` — 
- `ex88_factor(l1, l2, q)` — 
- `ex88_amplitude(N, q)` — 
- `ex88_relevant(d, q)` — 
- `ex88_nu(q)` — 
- `summary()` — 
- `check()` — 

## `combkit.walk_shape`

walk_shape.py —— 《Elements of the Random Walk》第 6 章 The shape of a random walk 的數學

常數：`SEED_CLOUD`、`SEED_FIG63`、`SEED_FIG64`、`SEED_FIG65`、`SEED_GAUSS`、`SEED_D`、`N_D`、`M_D`、`ZETA3`、`SMALL_STEPS`

- `sites(steps)` — 
- `center_of_mass(pts)` — 
- `tensor(pts)` — 
- `tensor_pairs(pts)` — (6:S2-2b)：T = (1/(2n²)) Σ_i Σ_j (r_i − r_j)(r_i − r_j)ᵀ，n = 點數。
- `com_frac(pts)` — 
- `tensor_frac(pts)` — 
- `kramers(N)` — 
- `kramers_np(N)` — 
- `kramers_book(N, kind='nodiag')` — 照書上：'nodiag' (6.22) 只寫 α<β 與 α>β（對角線 0）；'noscale' (6.23) x<(N+1−x>)（少 1/(N+1)²）。
- `kramers_count(N)` — 補充 3：(r_k − r_j)² 展開後含 η_m η_n（m ≤ n）的點對 j < k 個數（點編號 0..N）；回傳 N×N 整數矩陣。
- `tensor_kramers(steps)` — 
- `tensor_kramers_frac(steps)` — 
- `principal(T)` — 
- `rotate(pts, theta)` — 
- `extent(T, phi)` — 
- `small_example()` — 
- `lattice_steps(M, N, d, seed)` — 
- `batch_tensor(steps)` — 
- `batch_eigs(T)` — 
- `cloud(M=1000, N=100, seed=SEED_CLOUD)` — 
- `cloud_stats()` — 
- `fig63(n=6, N=1000, seed=SEED_FIG63)` — 
- `fig63_ratios()` — 
- `fig64(N=1000, seed=SEED_FIG64)` — 
- `fig64_stats(theta=math.pi / 6)` — 
- `invariants(T)` — 
- `det_from_traces(T)` — 
- `asph(vals)` — 
- `asph_book16(vals, N)` — 書上 (6.16) 括號內照字面：分母 (d−1) Σ_{k=1}^{N} R_k²（沒平方；k > d 的 R_k 當 0）。
- `A_d(d)` — 
- `A_from_moments(d, t11sq, t1122, t12sq)` — 
- `A_S21(d, book=False)` — (6:S2-1) 用補充 2 的比值 ⟨T11²⟩/⟨T11T22⟩ = 9/5、⟨T11²⟩/⟨T12²⟩ = 9/2。book=True 照書上（分母少乘 ⟨T11T22⟩/⟨T12²⟩）。
- `trace_a(N)` — 
- `trace_a2(N)` — 
- `diag_a2(N)` — 
- `moments_exact(N, d, kind='gauss')` — 
- `moments_enum(N, d)` — 暴力列舉全部 (2d)^N 條格子漫步（精確 Fraction）：(⟨T11²⟩, ⟨T11T22⟩, ⟨T12²⟩)。
- `A_exact(N, d, kind='gauss')` — 
- `M_p(p)` — 
- `Aprime(d)` — 
- `Aprime_laplace(d)` — ⟨TrT²/(TrT)²⟩ = ∫_0^∞ t⟨TrT² e^{−t TrT}⟩dt；高斯：傾斜後每個模態的變異數變小，Z = (y/sinh y)^{d/2}，y = √(2t/d)。
- `Aprime_closed(d)` — 
- `sim3d(M=20000, N=100, seed=SEED_FIG65)` — 
- `sim3d_stats()` — 
- `asph_hist(a, bins=20)` — 
- `staircase(N)` — 
- `staircase_com(N)` — 
- `eigs_exact(N)` — 
- `eigs_asym(N, k)` — 
- `sine_mode(N, k)` — 
- `staircase_asph(N)` — 
- `orth_fraction(N, d)` — 
- `orth_approx(N, d)` — 
- `gauss_moment(m)` — 
- `wick_pairings(m)` — 
- `wick_count(m)` — 
- `closed_cov(N)` — 
- `sim_gauss_moments(N=100, d=3, M=20000, seed=SEED_GAUSS)` — 
- `resolvent_weight(eps=0.001)` — 
- `sum_identity(n, M=200000)` — 
- `shift_sum_exact(i, N=4000)` — 
- `shift_1d(d)` — 
- `mean_1d(k, d, N=N_D)` — 
- `var_1d(k, d, N=N_D)` — 
- `eig_sim(d, N=N_D, M=None, seed=None)` — 
- `xi_identity_error(N=12, d=5, seed=1)` — 
- `onedee_table(d)` — 
- `gamma_density(x, alpha, d)` — 
- `fixman_K(s, d, book=False)` — 
- `fixman_K_product(s, d, n_max=200000, book=False)` — 
- `fixman_density(x, d, book=False, h=0.002)` — (6.74)：P(x) = (1/2π)∫e^{isx}K(s)ds = (1/π)Re∫_0^∞ e^{isx}K(s)ds，s = u²。
- `fixman_mean_var(d, N=None)` — 
- `fixman_moments_numeric(d, xmax=1.6, n=801)` — 
- `A_saw(d)` — 
- `f4(x)` — 
- `summary()` — 
- `check()` — 

## `combkit.walk_var`

walk_var.py —— 《Elements of the Random Walk》第 5 章 Variations on the random walk 的數學

常數：`PI`、`_XP`、`P0`

- `talbot(F, t: float, M: int=32)` — 數值 Laplace 反轉 f(t)（Abate–Valkó 固定 Talbot；F 在圍道內只要奇點都在左邊、λ 大時解析）。
- `biased_pmf(N: int, p)` — (5.1)：{x = 2n − N: C(N,n) p^n (1−p)^{N−n}}。
- `biased_dp(N: int, p)` — (5.2) 逐步遞迴：P(N+1; y) = p P(N; y−1) + (1−p) P(N; y+1)。
- `moments(P: dict)` — 
- `biased_mean(N, p, l=1)` — 
- `biased_var(N, p, l=1)` — 
- `biased_gauss(x, N, p, l=1.0)` — (5.7)：exp[−(x − (2p−1)Nl)²/(8Nl²p(1−p))]/√(8πNp(1−p)l²)。
- `taylor_residual(p: float, book: bool=False, l: float=1.0, s: float=30.0, y: float=7.0)` — (5.3)：|pP(y−l) + (1−p)P(y+l) − P(y) − [c ∂P + (l²/2)∂²P]|，P = e^{−y²/2s²}；c = l(1−2p)（更正）或 l(2p−1)（書上）。
- `diffusion_D(p, l=1.0, kind='careful')` — Ex. 5.1：'naive' l²/2（直接把 P(N+1) − P(N) 換成 ∂P/∂N）；'careful' 加上 −½∂²P/∂N² ≈ −(v²/2)∂²P/∂y² → 2p(1−p)l²。
- `width_ratio(p)` — 
- `shift_pmf(N: int, b: float)` — (5.10) 一維：每步先走 b、再 ±1（公正）→ [(x, P)]，x = k + Nb，P = C(N,(k+N)/2)/2^N。
- `shift_dp(N: int, b: float)` — 
- `shift_fourier(N: int, b: int, x: int)` — (5.10)：(1/2π)∫_{−π}^{π} χ(q)^N e^{iqx} dq，χ = e^{−iqb} cos q（(5.9)；b 整數，均分求積精確）。
- `persistent_dp(N: int, Q)` — (5.11)(5.12)：{x: (L, R)}，L/R = 最後一步向左／向右；N = 0 時 L = R = ½ 在 0。
- `persistent_pmf(N: int, Q)` — 
- `persistent_np(N: int, Q: float)` — numpy 版：(xs, L, R)，xs = −N..N。
- `persistent_var(N: int, Q)` — 
- `persistent_var_formula(N: int, Q)` — 
- `persistent_var_asym(N, Q)` — 
- `persistence_length(Q)` — 
- `T_matrix(q: float, Q: float)` — 
- `T_total(N: int, q: float, Q: float)` — 
- `eigs(q: float, Q: float)` — 
- `eig_residual(lam, q, Q, book=False)` — 
- `lambda1_small(q, Q)` — 
- `total_fourier(N: int, q: float, Q: float, part: str='LR')` — 
- `total_eig(N: int, q: float, Q: float)` — 
- `recursion2_residual(N: int, q: float, Q: float, book: bool=False)` — 
- `gauss_persistent(x, N, Q)` — 
- `tele_cont(x, t, v=1.0, gam=1.0)` — (5.61) 更正後的連續部分（向量）：(γe^{−γt}/2v)[I0(γs) + t I1(γs)/s]，s = √(t² − x²/v²)。
- `tele_book(x, t, v=1.0, gam=1.0)` — 照書上 (5.60)(5.61)：前面是 ½ 而不是 1/(2v)。
- `tele_spike(t, gam=1.0)` — 
- `tele_mass(t, v=1.0, gam=1.0, book=False, n=2000)` — 
- `tele_var(t, v=1.0, gam=1.0)` — 
- `tele_var_numeric(t, v=1.0, gam=1.0, n=2000)` — 
- `tele_fourier(q, t, v=1.0, gam=1.0)` — σ(q, t) = e^{−γt}[cosh ωt + γ sinh(ωt)/ω]，ω² = γ² − q²v²（(5.52) 的 Laplace 反轉）。
- `tele_fourier_numeric(q, t, v=1.0, gam=1.0, n=4000)` — 
- `tele_laplace(q, lam, v=1.0, gam=1.0)` — 
- `tele_D(v=1.0, gam=1.0)` — 
- `tele_lp(v=1.0, gam=1.0)` — 
- `tele_gauss(x, t, v=1.0, gam=1.0)` — 
- `tele_lattice(t, dt, v=1.0, gam=1.0)` — Ex. 5.3 的格子版：步長 l = vδt、Q = 1 − γδt、N = t/δt 步 → (xs, P)（xs 是實際座標）。
- `angle_avg_2d(lam, q, v=1.0, gam=1.0, n=512)` — 
- `angle_avg_2d_closed(lam, q, v=1.0, gam=1.0)` — 
- `angle_avg_3d(lam, q, v=1.0, gam=1.0, n=2000)` — 
- `angle_avg_3d_closed(lam, q, v=1.0, gam=1.0)` — 
- `sm_residual(n=64, lam=0.7, q=1.3, v=1.0, gam=1.0)` — Ex. 5.7：A = diag(λ+γ+ivq cos θ_k)，|0⟩ = (1,…,1)/√n；(5.75) 乘 (5.73) 與單位矩陣的最大差。
- `rt2_cont(r, t, v=1.0, gam=1.0)` — 二維密度的連續部分（更正）：(γ/2πv) e^{−γt + γs/v}/s，s = √(v²t² − r²)（向量；r ≥ vt 為 0）。
- `rt2_pole(r, t, v=1.0, gam=1.0)` — 
- `rt2_cut(r, t, v=1.0, gam=1.0)` — 
- `rt2_book_pole(r, t, v=1.0, gam=1.0)` — 照書上 (5.84)：2γ√(π/2) e^{−γt} cosh(γ√(v²t²−r²))/(v√(v²t²−r²))（書上的歸一化是 2πρ）。
- `rt2_book_cut(r, t, v=1.0, gam=1.0)` — 照書上 (5.89) 的連續部分：−2π γ e^{−γt} e^{−γs/v}/(v s)。
- `rt2_radial(r, t, v=1.0, gam=1.0)` — 
- `rt2_mass(t, v=1.0, gam=1.0, n=400, book=False)` — ∫ 2πrρ dr ＋ 尖峰（r = vt sin φ）。book=True：用書上 (5.84)+(5.89)（2πρ 的歸一化：∫ r(…) dr）。
- `rt2_hankel(q, t, v=1.0, gam=1.0, n=400)` — 
- `rt2_laplace(q, lam, v=1.0, gam=1.0)` — (5.78)：1/(√((λ+γ)²+q²v²) − γ)。
- `hankel_pair(r, n=3000, qmax=14.0)` — (5.88) 的核對：f(r') = e^{−r'²/2} → F(q) = ∫ r'J0(qr')f dr'（數值）→ ∫ q J0(qr) F(q) dq（數值）；應回到 f(r)。
- `rt3_pole_book(r, t, v=1.0, gam=1.0)` — (5.101)（書上歸一化 2π²ρ）：(γ/v)² ∫_0^{π/2} x³/(r sin²x) e^{−γt} e^{γxt cot x} sin(γxr/v) dx。
- `rt3_5106(r, t, v=1.0, gam=1.0, book=True)` — (5.106)：−e^{−γt}∫du/sin²u (γ/v)² u³ sin(γur/v)/r e^{∓γut cot u}（書上 −；更正 +，即 −(5.101)）。
- `rt3_cut_book(r, t, v=1.0, gam=1.0, n=600)` — (5.103) 第一項（x = tanh y）：e^{−γt}(1/r)(γ/v)² Re∫ sech²y (π/2 − iy)³ exp[−i(r − vt tanh y)(γ/v)(π/2 − iy)] dy。
- `rt3_once_book(r, t, v=1.0, gam=1.0)` — (5.103) 第三項：e^{−γt}(γ/v)(1/(rvt))(π/2) ln((1+r/vt)/(1−r/vt))（只轉一次彎的人；書上歸一化）。
- `rt3_density(r, t, v=1.0, gam=1.0)` — 三維密度的連續部分（標準歸一化）＝ [(5.101) + (5.103)]/(2π²)；r ≥ vt 為 0。
- `rt3_radial(r, t, v=1.0, gam=1.0)` — 徑向機率密度 4πr²ρ（∫_0^{vt} dr ＝ 1 − e^{−γt}）；陣列逐點算。
- `rt3_r2sigma_book(r, t, v=1.0, gam=1.0)` — 書上 Fig. 5.6 的縱軸 r²Σ（Σ = 2π²ρ）＝ (π/2)·4πr²ρ。
- `rt3_once_radial(r, t, v=1.0, gam=1.0)` — 
- `rt3_mass(t, v=1.0, gam=1.0, n=300)` — 
- `rt3_fourier(q, t, v=1.0, gam=1.0, n=300)` — 
- `rt3_laplace(q, lam, v=1.0, gam=1.0)` — (5.91)–(5.93)：g/(1 − γg)，g = arctan(vq/(λ+γ))/(vq)。
- `rt_mc(dim: int, t: float, M: int=100000, seed: int=5, v: float=1.0, gam: float=1.0)` — 固定種子的粒子模擬：一維＝電報過程（以速率 γ 反轉）；二三維＝以速率 γ 換成隨機新方向。回傳一維位置或二三維距離。
- `mc_fraction(vals, a, b, absval=True)` — 
- `radial_fraction(dim: int, a: float, b: float, t: float, v=1.0, gam=1.0, n=400)` — 公式：a ≤ r < b 的比例（連續部分；一維是 |x|）。
- `hazard(t, kind='poisson', p0=P0)` — 
- `survival(t, kind='poisson', p0=P0)` — 
- `survival_numeric(t, kind='poisson', p0=P0, n=400)` — 
- `wait_density(t, kind='poisson', p0=P0)` — 
- `mean_wait(kind='poisson', p0=P0)` — B(0) = ∫a dt = 平均等待時間。
- `AB(lam, kind='poisson', p0=P0)` — 
- `AB_numeric(lam, kind='poisson', p0=P0, T=60.0, n=6000)` — 
- `steps_prob(m: int, t: float, kind='poisson', p0=P0)` — 
- `steps_prob_laplace(m: int, t: float, kind='poisson', p0=P0)` — 
- `steps_prob_conv(m: int, t: float, kind='poisson', p0=P0, n=3000)` — (5.110)(5.111)：f_0 = a，f_{k+1}(τ) = ∫_0^τ a(s)q(s) f_k(τ−s) ds（梯形法數值卷積）。
- `mean_steps(t, kind='poisson', p0=P0)` — 
- `ctrw_lattice(x: int, t: float, kind='poisson', p0=P0, mmax: int=120)` — 
- `ctrw_bessel(x: int, t: float, p0=P0)` — Ex. 5.8：1/(λ + p0(1−cos q)) 的反轉 = e^{−p0t} I_|x|(p0 t)（walk_bc.ine_list）。
- `ctrw_var(t, kind='poisson', p0=P0)` — 
- `ctrw_var_numeric(t, kind='poisson', p0=P0, X=40)` — 
- `ctrw_gauss(x, t, kind='poisson', p0=P0, C=0.5)` — (5.131)–(5.133) ÷ (2π)（一維）：√(B0/4πCt) e^{−B0x²/4Ct}，B0 = B(0)。
- `ctrw_transform(lam, q, kind='poisson', p0=P0)` — 
- `ex58(lam, q, p0=P0)` — 
- `mortal_total(t, p0=1.0, p1=0.1)` — 
- `mortal_series(t, p0=1.0, p1=0.1, mmax=200)` — Σ_m (還活著且走了 m 步) = Σ_m (p0t)^m e^{−(p0+p1)t}/m!（Ex. 5.9，第二種）。
- `mortal_laplace(t, p0=1.0, p1=0.1)` — Talbot 反轉 Σ A^m B = B/(1 − A)，A = p0/(p0+p1+λ)、B = 1/(p0+p1+λ)（第三種）。
- `check()` — 

## `combkit.wedge_sum`

wedge_sum.py（由 wedge_sum 的 codes\utils\wedge.py 同步）—— 楔和（wedge sum）X∨Y 的數學（純 Python＋numpy，不 import manim）

常數：`SAGE_JSON`、`MODELS`、`LETTERS`、`DIRS`、`SANOV_AB`、`SANOV_BA`、`SANOV_COMM`、`INDEX2`、`INDEX3`

- `glue_segments(how: str)` — X = 0–1–2，Y = 3–4–5；end：2 ~ 3；mid：1 ~ 3（Y 的端點黏到 X 的中點）。
- `cut_pieces(G: AC.Graph)` — 
- `wedge_facets(F, G)` — F 的頂點 0 與 G 的頂點 0 黏起來；G 的其他頂點改成 max(F)+1 起。
- `wedge_many(*Fs)` — 
- `f_vector(F)` — 
- `chi(F)` — 
- `groups(F)` — 
- `rose_chi(n: int)` — 
- `surface_minus_point_chi(g: int)` — 
- `reduced_words(r: int, n: int)` — 
- `count_reduced(r: int, n: int)` — 
- `ball_size(n: int)` — 
- `tree_pos(w: str, L: float=1.0, lam: float=0.44)` — 
- `tree_words(depth: int)` — 
- `lift_path(w: str)` — 
- `hall_counts(r: int, K: int)` — 
- `subgroup_counts(K: int)` — 
- `schreier_rank(k: int, n: int)` — 
- `grid(m: int)` — 
- `grid_tree(m: int)` — 
- `non_tree(m: int)` — 
- `square_edges(m: int, r: int, c: int)` — 
- `bad_square(m: int)` — 
- `fundamental_cycles(m: int)` — 每條非樹邊 + 樹上連接兩端的路徑（邊編號的集合）。
- `simple_cycles(m: int)` — 
- `spanning_tree_count(m: int)` — 
- `loop_k(k: int, wiggle: float=0.3, n: int=801)` — 
- `sum_loop(f, g)` — 
- `winding(z)` — 
- `s2_degree(k: int, m: int, N: int=400)` — ∫∫ sinΘ · det ∂(Θ, Φ)/∂(θ, φ) dθ dφ / 4π（中點法）；Φ 的偏導與 φ 無關，φ 的積分 = 2π。
- `equator_complex(n: int)` — 
- `equator_relative(n: int)` — (Sⁿ, 赤道) 的相對同調：去掉 n−1 維以下的胞腔，只剩第 n 維的兩個胞腔、微分零。
- `torus_cw()` — 
- `wedge_s1s1s2_cw()` — 
- `smash_reduced(C, D)` — 
- `reduced_chi(cells)` — 
- `missed_circles(eps: float)` — 
- `missed_brute(eps: float, nmax: int=100000)` — 
- `earring_circle(n: int, N: int=120)` — 
- `comm_word(N: int)` — 
- `kill(w: str, x: str)` — 
- `torus_wedge_torus()` — 
- `torus_sum_torus()` — 
- `G(rank, *tors)` — 
- `check(verbose: bool=False)` — 

## `combkit.weird_beamer`

weird_beamer.py —— 把任何一份 beamer 投影片變成怪核（weirdcore）風格（1.241.0；純 Python＋LaTeX，不需要 ManimGL）

常數：`THEME_NAME`、`THEME`、`PALS`、`MARK`、`JUNK`、`_USE`、`_OWN`、`_WEIRD`、`DEMO`

- `install(folder)` — 把主題檔複製到 folder（已經有而且內容一樣就不動）。傳回它的路徑。
- `theme_options(pal='cycle', seed=0, compact=False, eyes=None, clouds=None, opacity=None, cjkfont=None, keepfonts=False, nodeco=False, nozh=False)` — → \usetheme[…]{weirdcore} 方括號裡的字串（預設值不寫出來）。
- `convert_text(src, options='', keepfonts=None)` — beamer 原始碼 → (套上怪核主題的原始碼, 要人看的提醒)。只動 \begin{document} 之前的部分。
- `guess_engine(src)` — 看導言區用了什麼套件，猜該用哪個編譯器。
- `compile_tex(tex, engine='xelatex', runs=2, clean=True)` — 在 tex 所在的資料夾編譯 runs 次。→ dict(pdf, pages, kb, overfull, missing)；失敗就丟 RuntimeError（.log 留著）。
- `convert(tex, out=None, compile=True, engine=None, runs=2, **opts)` — 把 tex（beamer 主檔）轉成怪核版：寫 <檔名>_weird.tex、把主題檔放到旁邊、編譯。原檔不動。
- `demo(folder, compile=True)` — 在 folder 寫一份最小的範例 weird_demo.tex（四頁，各種元件各一次）並編譯。
- `check(with_tex=False)` — 
- `main(argv=None)` — 

## `combkit.wigner_forms`

wigner_forms.py —— 角動量的織錦（wignerart）的數學：Wigner 3j、6j、9j 符號、Clebsch–Gordan 係數、Wigner 小 d 矩陣、

常數：`DATA`、`HERO3J`、`FAMILY3J`、`SLICE3J`、`PR_SETS`、`MAP6J`、`CG_J`、`DWAVE_J`、`LSJJ_L`、`RACAH`、`DSMALL`

- `fact(n)` — 
- `w3j_exact2(a, b, c, x, y, z)` — 兩倍整數的 3j：(sign, Fraction)。
- `w3j_exact(j1, j2, j3, m1, m2, m3)` — 
- `w3j(*args)` — 
- `w6j_exact2(a, b, c, d, e, f)` — 
- `w6j_exact(*js)` — 
- `w6j(*js)` — 
- `cg_exact(j1, m1, j2, m2, J, M)` — 
- `cg(*args)` — 
- `w9j(a, b, c, d, e, f, g, h, i)` — 
- `map3j(j1, j2, j3)` — 
- `map3j_j(j1, j2)` — 列 = j3 從 j1 + j2 往下到 |j1 − j2|，欄 = m1 從 −min 到 min：(j1 j2 j3; m1 −m1 0)。
- `map6j(j1, j2, j4, j5)` — 列 = j6 由大到小、欄 = j3 由小到大；不允許（三角條件不成立）的是 NaN。
- `cg_matrix(j1, j2)` — 
- `racah_matrix(a, b, c, J)` — 重耦合 ((a b)x, c) J ↔ (a, (b c)y) J 的正交矩陣：
- `ls_jj(l, J)` — 兩個 (l, s = ½) 粒子：LS 基底 |(l l)L, (½ ½)S; J⟩ ↔ jj 基底 |(l ½)j1, (l ½)j2; J⟩ 的矩陣
- `jy(j)` — 
- `wigner_d(j, beta)` — d^j_{m'm}(β) = ⟨j m'| exp(−iβJ_y) |j m⟩，列 m' = j…−j、欄 m = j…−j。
- `wigner_d_racah(j, mp, m, beta, dps=50)` — 
- `tetra(*js)` — 邊長 ℓ = j + ½ 的四面體（AB=j1、AC=j2、BC=j3、CD=j4、BD=j5、AD=j6）：(V, 內二面角 dict 邊→角)。V² ≤ 0 時回傳 (0, None)。
- `ponzano_regge(*js)` — 
- `pr_curve(j1, j2, j3, j4, j5, j6_range)` — 6j 和 Ponzano–Regge 沿著 j6 變化。
- `check()` — 

## `combkit.young_extras`

young_extras.py —— youngart（Fulton《Young Tableaux》全書 60 張 4K 藝術桌布）用到、可以重複使用的計算（Python＋numpy）

常數：`TAU`

- `patience(w)` — 
- `slide_path(T)` — 洞從 (0,0) 出發往右或往下（取較小者，相等取下面），走到外角為止。
- `bump_routes(w)` — 
- `shadow_lines(w)` — 回傳折線串列，每條是 (列, 行) 座標的陣列；邊界用 0.5 與 n+0.5。
- `four_corners(w)` — 
- `rsk_rows(w)` — 
- `spectral_xy(n, edges)` — 
- `pipe_route(D, m, i, cs)` — 
- `ruling(fam, th, t)` — 
- `line_meets_hyperboloid(p0, d)` — 
- `ellipse_curve(a, b, phi, c=(0.0, 0.0))` — 
- `line_curve(p0, ang)` — 
- `cubic_curve(c=(0.0, 0.0), s=1.6, k=0.9)` — 
- `meet(A, B, N=60000)` — 
- `check()` — 

## `combkit.draw.styles`

styles.py —— 全專案共用的視覺規則

常數：`CJK_FONT`、`POINT_COLOR`、`CIRCLE_COLOR`、`TEXT_COLOR`、`MUTED_COLOR`、`TYPE1_COLOR`、`TYPE2_COLOR`、`TYPE3_COLOR`、`TYPE4_COLOR`、`GENERIC_COLOR`、`CROSSING_COLOR`、`HIGHLIGHT_COLOR`、`ROOT_COLOR`、`OK_COLOR`、`D_COLOR`、`REGION_COLORS`、`SIZE_TO_COLOR`、`DOT_RADIUS`、`BLOCK_STROKE`、`BLOCK_FILL_OPACITY`、`CIRCLE_STROKE`

- `block_color(size: int)` — 依群組的點數回傳顏色。
- `zh(text: str, font_size: float=32, color=TEXT_COLOR, **kwargs)` — 中文（或中英混合）文字。
- `mixed(*parts, font_size: float=32, color=TEXT_COLOR, buff: float=0.12, t2c=None)` — 把中文與數學式排成一行。
- `boxed(mob: Mobject, color=YELLOW, buff: float=0.25, stroke_width: float=3)` — 在物件外面加一個框，回傳 VGroup(框, 物件)。

## `combkit.draw.scene_base`

scene_base.py —— 所有場景共用的基底類別

- **class `ChuScene`** — 
  - `.setup()` — 
  - `.show_header(text: str, animate: bool=True)` — 
  - `.make_caption(*parts, color=WHITE, t2c=None)` — 
  - `.say(*parts, wait: float=0.0, run_time: float=0.6, color=WHITE, t2c=None)` — 在底部顯示字幕；已有字幕時會換掉舊的。
  - `.clear_caption(run_time: float=0.4)` — 
  - `.clear_stage(run_time: float=0.7)` — 淡出標題以外的所有東西（字幕也會淡出）。
  - `.fade_all(run_time: float=0.8)` — 把畫面上所有東西淡出。

## `combkit.draw.circle_points`

circle_points.py —— 圓、圓周上的點、弦

- `point_angle(i: int, n: int, start_angle: float=PI / 2, clockwise: bool=True)` — 第 i 個點（共 n 個）在圓上的角度。
- `circle_coords(n: int, radius: float=2.5, center=ORIGIN, start_angle: float=PI / 2, clockwise: bool=True)` — 回傳 n 個等距圓周點的座標，shape = (n, 3)。
- `make_circle_points(n: int, radius: float=2.5, center=ORIGIN, dot_radius: float=DOT_RADIUS, circle_color=CIRCLE_COLOR, circle_stroke: float=CIRCLE_STROKE, point_color=POINT_COLOR)` — 建立一個圓與圓周上的 n 個點。
- `chord_between(coords, i: int, j: int, color=TYPE1_COLOR, stroke_width: float=BLOCK_STROKE)` — 連接第 i 與第 j 個點的弦。
- `label_points(coords, center=ORIGIN, labels=None, buff: float=0.32, font_size: float=26, color=GREY_A, start: int=1)` — 在每個點的外側放上標籤（預設 1, 2, 3, ...）。
- `chords_intersection(coords, chord_a, chord_b)` — 兩條弦（各為一對點編號）在圓內的交點；不相交則回傳 None。

## `combkit.draw.polygon_groups`

polygon_groups.py —— 群組（block）的畫法，以及「一整個分法」的組裝

- `make_block(indices, coords, color=None, fill_opacity: float=BLOCK_FILL_OPACITY, stroke_width: float=BLOCK_STROKE)` — 依點編號畫出一個群組。
- `make_blocks(blocks, coords, **kwargs)` — 一次畫出多個群組。blocks 是「點編號串列」的串列。
- **class `Configuration`** — 一個完整的分法：圓 + 群組 + 圓周點。
- `make_configuration(n_points: int, blocks, **kwargs)` — 建立一個分法（圓 + 群組 + 點）。blocks 例如 [(0, 1, 2), (3, 4)]。
- `dot_color_anims(dots, indices, color)` — 把指定的點變成某個顏色（回傳動畫串列，放進 self.play）。
- `mark_crossing(block: VMobject)` — 把一個群組塗成「交叉」的紅色。
- `highlight_block(block: VMobject, scale_factor: float=1.08, color=None, **kwargs)` — 讓一個群組閃一下（放大再縮回）。回傳動畫。
- `circular_segment(i: int, j: int, n: int, radius: float, center=ORIGIN, color=TEAL, opacity: float=0.22, n_samples: int=48)` — 弓形區域：從第 i 個點沿圓周順時針走到第 j 個點的圓弧，加上弦 i-j 圍成的區域。
- `root_regions(root_block, n: int, radius: float, center=ORIGIN, colors=None, opacity: float=0.22)` — 根群組（依順時針排序的點編號）切出的各個區域。

## `combkit.draw.root_figure`

root_figure.py —— Scene 05 之後反覆用到的「根分解」示意圖，以及群組小圖示

常數：`ROOT_N_POINTS`、`ROOT_BLOCK`、`ROOT_SUB_BLOCKS`、`ROOT_ALT_R2`、`ROOT_R_VECTORS`、`ROOT_N_VEC`、`ROOT_V_VEC`

- **class `RootFigure`** — 屬性：
- `block_icon(size: int, radius: float=0.28, color=None, stroke_width: float=4, dot_radius: float=None)` — 不放在圓上的「群組圖示」：正 size 邊形（size=2 時是一條線段）加上頂點。

## `combkit.draw.lattice_paths`

lattice_paths.py —— Raney 公式證明用的「路徑」圖形

常數：`UP_STEP_COLOR`

- `letter_color(letter: int, v_vec)` — 
- `weight_tex(w: int)` — 
- `word_tiles(word, v_vec, size: float=0.5, buff: float=0.08, font_size: float=26)` — 把一串步畫成一排方塊，方塊上寫高度變化（+1、-1、-2）。
- **class `PathMob`** — 一條路徑。origin 是「第 0 個點」的位置，start_height 是它的高度（只影響 .heights）。
  - `.vertex(j: int)` — 
  - `.y_of(h: float)` — 
  - `.x_of(j: float)` — 
- `level_line(path: PathMob, h: float, j0: float, j1: float, color=GREY_B, stroke_width: float=2, dashed: bool=True)` — 在路徑的座標系裡，從第 j0 格到第 j1 格、高度 h 的水平線。
- `path_thumbnail(word, v_vec, unit: float=0.17, origin=ORIGIN, mark_bad: bool=True, stroke_width: float=3.2, dot_radius: float=0.03)` — 小圖：路徑 + 高度 0 的虛線；壞路徑在第一個高度 <= 0 的點畫紅點。

## `combkit.draw.catalan_draw`

catalan_draw.py —— 卡塔蘭基礎模組（場景 00a–00m）的圖形

常數：`CATALAN_COLOR`、`LEFT_COLOR`、`RIGHT_COLOR`、`EDGE_COLOR`、`LEAF_COLOR`、`PART_COLORS`、`DYCK_STEPS`、`LATTICE_STEPS`、`FAMILIES`、`FAMILY_NAMES`

- `part_color(part, default=CATALAN_COLOR)` — 
- `polygon_vertices(m: int, radius: float=1.0, center=ORIGIN)` — 正 m 邊形的頂點。底邊（第 0 與第 m-1 點）水平放在最下面；
- **class `TriangulationMob`** — 凸 m 邊形 + 對角線 + 頂點。子物件順序：[fills, outline, diagonals, dots]。
  - `.vertex(k: int)` — 
  - `.region(indices, color, opacity: float=0.35)` — 
  - `.edge(a: int, b: int, color=ROOT_COLOR, width: float=7)` — 
- `triangulation_split(tree, m: int)` — 回傳 (k, left_indices, right_indices)：含底邊的三角形是 (0, k, m-1)。
- `triangulation_item(tree, radius: float=1.0, center=ORIGIN, colored: bool=False, **kwargs)` — 由樹畫出凸 (n+2) 邊形的三角剖分；colored=True 時把根三角形、左右子多邊形上色。
- **class `BinaryTreeMob`** — 滿二元樹：內部節點（實心點）、葉子（小方塊或字母）、邊。
  - `.color_parts()` — 
- `tree_item(tree, scale: float=1.0, colored: bool=False, **kwargs)` — 
- `paren_mob(tree, factors='abcdefghij', font_size: float=40, colored: bool=False, color=WHITE)` — 回傳 Tex，附加屬性：
- `catalan_product_tex(k: int, j: int, tail: str='', font_size: float=34)` — 「C_k C_j」＋ tail（例如 "=2"），C_k 用左邊的青色、C_j 用右邊的粉紅。
- `paren_item(tree, scale: float=1.0, colored: bool=False, factors='abcd')` — 
- `paren_depth_stages(tokens)` — 把括號依「由內而外」分批：回傳 [[(開括號位置, 閉括號位置), ...], ...]，
- `non_paren_glyphs(mob: Tex)` — 括號以外的符號（因子與乘號），依閱讀順序。
- `paren_build_animations(plain: Tex, target: Tex, run_time: float=0.7)` — 從沒有括號的「a·b·c·d」長出某一種括號法：
- **class `StepPathMob`** — 一條由「步」組成的路徑。子物件：[steps, dots]。
  - `.vertex(j: int)` — 
- `dyck_path_mob(word: str, unit: float=0.5, origin=ORIGIN, **kwargs)` — 
- `lattice_path_mob(word: str, unit: float=0.5, origin=ORIGIN, **kwargs)` — 
- `lattice_grid(nx: int, ny: int, unit: float=0.5, origin=ORIGIN, color=GREY_D, stroke_width: float=1.5)` — 格子線：x = 0..nx、y = 0..ny。
- `lattice_diagonal(n: int, unit: float=0.5, origin=ORIGIN, color=GREY_A, stroke_width: float=2, offset: float=0.0)` — 對角線 y = x + offset（從 x=0 畫到 y=n 或 x=n）。
- `lattice_thumbnail(word: str, n: int, unit: float=0.25, origin=ORIGIN, valid=None, stroke_width: float=3.5)` — 小圖：格子 + 對角線 + 路徑。valid=None 時路徑用一般藍色。屬性 .path、.grid、.diag。
- `dyck_item(tree, scale: float=1.0, colored: bool=False, **kwargs)` — 
- `lattice_item(tree, scale: float=1.0, colored: bool=False)` — 
- `matching_item(tree, radius: float=0.4, center=ORIGIN, colored: bool=False, **kwargs)` — 由樹畫出圓周 2n 點的不交叉完美配對；colored=True 時含第 0 點的弦是根。
- `catalan_item(family: str, tree, scale: float=1.0, colored: bool=False)` — 畫出同一棵樹在某一種物件下的樣子，中心放在原點（大小約 0.9 × scale）。

## `combkit.draw.mit_draw`

mit_draw.py —— MIT 18.212 L1–4 補充場景（M01–M14）的共用圖形

常數：`NEST_COLOR`、`HOOK_COLOR`、`CORNER_COLOR`、`CELL_STROKE`

- `arc_curve(p, q, color=CATALAN_COLOR, stroke_width: float=4, height_ratio: float=1.0, below: bool=False)` — p、q（同一條水平線上）之間的半圓弧，從 p 畫到 q（ShowCreation 的方向）。
- **class `ArcDiagramMob`** — 直線上 n_points 個點（0 起算，由左到右，間距 gap，整體中心 center）與上方的弧。
  - `.pairs()` — 目前每條弧的端點（由 .arcs 算出，所以 .copy() 之後仍正確）。
  - `.point(i: int)` — 
  - `.make_arc(i: int, j: int, color=None, stroke_width=None, height_ratio=None)` — 
  - `.add_arc(i: int, j: int, color=None)` — 
  - `.color_arcs(colors)` — 
- **class `YoungDiagramMob`** — Young 圖（英式）：格子 (i, j) = 第 i 列、第 j 行（0 起算），第 0 列在最上面、每列靠左。
  - `.cell(i: int, j: int)` — 
  - `.cell_center(i: int, j: int)` — 
  - `.cell_group(cells)` — 
  - `.fill_cells(cells, color, opacity: float=0.5)` — 
  - `.set_entries(table, font_size=None, color=WHITE)` — table[i][j] 是數字、字串或 Mobject；None 表示空白。會換掉原本的 entries。
  - `.entry(i: int, j: int)` — 
  - `.hook_highlight(i: int, j: int, color=HOOK_COLOR, opacity: float=0.35, cell_color=None, cell_opacity: float=0.7)` — 鉤（自己、同列右邊、同行下面）的覆蓋方塊；第 0 個是格子本身（顏色 cell_color，預設同 color）。
- **class `PlaneTreeMob`** — 平面樹（counting 第 6 節的 tuple 形式）。根在 root_pos、往下長；同一個頂點的小孩由左到右。
  - `.labels()` — {頂點: 文字 Mobject}（由 .label_group 算出，所以 .copy() 之後仍正確）。
  - `.vertex(v: int)` — 
  - `.edge_to(v: int)` — 
- `box_row(values, size: float=0.55, buff: float=0.08, direction=RIGHT, colors=None, color=GREY_A, fill_opacity: float=0.15, font_size=None, text_color=WHITE, stroke_width: float=2.5, center=ORIGIN)` — 一排方塊，每個方塊 = VGroup(方框, 文字)，有 .value、.square、.label。
- `perm_row(perm, highlight=(), highlight_color=YELLOW, **kwargs)` — 排列（或任何數列）的方塊列；highlight 裡的位置（0 起算）用 highlight_color 標出。

## `combkit.draw.fulton_draw`

fulton_draw.py —— Fulton《Young Tableaux》第 2–4 章場景（F09–F19）共用的畫圖工具（ManimGL）

常數：`HOLE_COLOR`、`MU_COLOR`、`RULE_COLORS`、`RULE_TEX`

- `assert_in_frame(*mobs)` — 物件都在畫面的安全範圍內（不碰到標題與字幕）。
- `assert_apart(a, b, gap=0.05)` — 兩個物件的外框不重疊（至少一個方向分開 gap）。
- `tuple_str(lam)` — 
- `labeled(tex: str, mob: Mobject, font_size=36, buff=0.25)` — VGroup(公式, 物件)，左右排好；公式的 Tex 用 tex。
- `tableau_mob(T, cs: float=0.55, fs=None, top_left=None, center=ORIGIN, **kwargs)` — 填好數字的 Young 圖；每個數字物件記下 .tab_value。空表傳回只有一個點的 VGroup 不適用，請自行處理。
- **class `SkewMob`** — 斜表或有洞的表：S 的每一列可以有 None。列首連續的 None 是 μ 的格子（灰色，show_mu=False 時不畫），
  - `.cell(i, j)` — 
  - `.entry(i, j)` — 
  - `.cell_center(i, j)` — 
- `word_tex(w, colors=None, font_size=36, gap='\\ ')` — 字的文字版（例如 5\,6\,4…）；colors = {位置: 顏色}。字母依序是 tex[k]（每個字母都是一位數時）。
- **class `WordMob`** — 一排字母方塊（同 mit_draw.box_row 的樣式）。位置（slot）固定，方塊會移動：
  - `.letters()` — 
  - `.slot(k)` — 
  - `.bracket(i, n=3, label=None, color=YELLOW, font_size=26)` — 
  - `.swap_anims(a, b, run_time=0.6)` — 
  - `.apply_move(scene, i, rule, run_time=0.6, hold=0.25, show_label=True)` — 一步基本 Knuth 變換：K'／K'⁻¹ 交換三個字母中的後兩個，K''／K''⁻¹ 交換前兩個。回傳新字。
  - `.color_slots(colors: dict, opacity=0.3)` — 
- **class `TwoRowArray`** — 雙列陣列（上列 top、下列 bottom），左右有圓括號。.col(k) = VGroup(上, 下)，.cols。
  - `.col(k)` — 
- **class `BallMatrixMob`** — 矩陣球圖：m×n 的格子，(i, j) 裡畫 a(i,j) 個球（由西北往東南斜排），numbering = tableaux.ball_numbering(A)
  - `.ball(i, j, t=0)` — 
  - `.cell_square(i, j)` — 
  - `.cell_center(i, j)` — 

## `combkit.draw.rep_draw`

rep_draw.py —— Fulton 第 7 章場景（F28–F41）共用的畫圖元件（ManimGL）

常數：`ROW_COLOR`、`COL_COLOR`、`OP_COLOR`、`POS_COLOR`、`NEG_COLOR`

- `perm_tex(p)` — 
- `oneline_tex(p)` — 
- **class `TabloidMob`** — 列 tabloid {T}：數字排成列，每列上下各一條橫線（Fulton p.85 的畫法）。
  - `.entry(i, j)` — 
- **class `ColumnTabloidMob`** — 帶方向的行 tabloid [T]（Fulton p.95）：每行左右各一條直線；sign = ±1 畫在前面。
- `signed_sum(terms, font_size=40, buff=0.2, dot=False)` — terms = [(係數, Mobject), ...]；回傳 VGroup，.terms[k] = VGroup(係數記號, 物件)。
- **class `MatrixMob`** — 整數矩陣（rows）；括號依高度拉長。.entry(i, j)、.col(j)、.row(i)。
  - `.entry(i, j)` — 
  - `.col(j)` — 
  - `.row(i)` — 

## `combkit.draw.formulas`

formulas.py —— 常用公式的 Tex 物件

常數：`GF_T2C`

- `catalan_formula(font_size: float=48)` — C_n = 1/(n+1) * binom(2n, n)
- `vec_str(values)` — 
- `create_vector_formula(n_values, v_values, font_size: float=44)` — 例如 \vec n=(1,1), \vec v=(2,3)。
- `create_total_points_formula(n_values, v_values, font_size: float=44)` — N = n_1 x v_1 + ... = 總點數（帶入數字）。
- `create_multinomial_formula(n_values, v_values, font_size: float=44, steps: bool=True)` — 把數字代入論文式 (2)：
- `general_formula(font_size: float=44)` — 論文式 (2) 的一般形式。
- `gf_definition(font_size: float=44)` — 論文式 (3)：生成函數 D 的定義。
- `gf_equation(font_size: float=48)` — 論文式 (6)：D = 1 + x_1 D^{v_1} + ... + x_k D^{v_k}。
- `recurrence_formula(font_size: float=40)` — 論文式 (5)：遞迴關係。
- `size_colored(text: str, size: int, font_size: float=40)` — 用「size 點群組」的顏色畫一段 Tex。

## `combkit.draw.amoe_art`

amoe_art.py —— 變形蟲與熱帶曲線（amoeart）的畫法：純色底、無光暈。

常數：`_NEW`

- `density_rgb(cnt, stops, gamma=1.0, eq=True)` — 
- `trop_items(curve, col, width=2.4, R=80.0)` — 
- **class `AmoePlate`** — 

## `combkit.draw.apostol_art`

apostol_art.py —— apostolart（Apostol 第 2 章：集合論的基本概念）的畫法：純色底、無光暈。

常數：`_NEW`、`_NEW3`、`_NEW4`、`_NEW5`、`_NEW6`

- `box_frame(xr, yr, c=(0.0, 0.0), w=13.2, h=6.3)` — xr = (x0, x1)、yr = (y0, y1) 一定放得下；多出來的方向兩邊平均放寬，保持等比例。c 是 at() 的座標。
- `bubble_circles(n, c=(0.0, 0.0), R=1.0, depth=0)` — n 的二進位第 i 位是 1 ⇔ 編號 i 的集合是元素。元素排在一圈上（一個元素時放中間），一樣大、互不重疊。
- `quad_curve(p, q, bend=0.2, m=40)` — 
- `arrow_head(p, q, size=0.06, width=0.75)` — 
- `clip_disc(P, R)` — 
- `digit_ramp(plate)` — 
- **class `ApostolPlate`** — 
- `semi_arch(a, b, h, y0=0.0, m=120)` — 
- `band_image(fr, dist, radii, cols, bg, ss=2)` — 回傳 base(W, H) 函數（給 paths 的 base=）：每個像素取 ss×ss 個樣本平均。
- `cobweb_path(xs)` — 
- `ramp_items(P, stops, k=60, w=2.0)` — 
- `level_image(fr, F, edges, cols, bg, ss=2)` — 回傳 base(W, H)（給 paths 的 base=）：F(X, Y) 落在 [edges[i], edges[i+1]) 的像素塗 cols[i]，其餘（含 nan）塗 bg；ss×ss 取樣平均。
- `clip_rect(P, box)` — 
- `seg_in_box(p, slope, box)` — 
- `rect(x0, x1, y0, y1)` — 
- `bow_tie(p, slope, h)` — 
- `polyline_len(P)` — 

## `combkit.draw.art_kit`

藝術桌布共用工具（walkart；combkit 的 combkit/draw/art_kit.py 是同一份）：

常數：`BG_DIR`、`PAL`、`ROMAN`、`SERIF`、`SANS`、`STEPS4`、`D4`、`GROW`、`CAP`

- `rng(seed)` — 
- `hexrgb(h)` — 
- `lerp_hex(a, b, t)` — 
- `ramp(colors, n)` — n 個沿 colors 漸變的顏色。
- `background(pal, center=(0.5, 0.5), spread=1.0, grain=0.005, seed=0, w=3840, h=2160)` — 徑向漸層＋暗角＋細微顆粒的 4K PNG（快取在 _bg/），回傳鋪滿畫面的 ImageMobject。
- `separator()` — 
- `to3(pts)` — 
- `path(pts, color=WHITE, width=2.0, opacity=1.0, smooth=False)` — 
- `gradient_path(pts, colors, width=2.0, opacity=1.0, smooth=False)` — 
- `glow(mob, color=None, width=None, layers=((7.0, 0.05), (3.5, 0.12), (1.0, 1.0)))` — 同一個形狀疊三層：粗而淡 → 細而亮。
- `dots(pts, color=WHITE, radius=0.03, opacity=1.0, glow_factor=0.0)` — 
- `glow_dots(pts, color=WHITE, radius=0.12, opacity=1.0, glow_factor=2.0)` — 
- `fit(pts, width=None, height=None, center=ORIGIN)` — 把點縮放進 width×height 的框並置中（保持比例）。
- `contours(F, xs, ys, levels)` — F[iy, ix] 在格點 (xs, ys) 上的等高線：回傳 [(level, (n,2) 陣列), ...]。
- `grid(f, xr, yr, n=400)` — 
- `lattice_walk(n, seed)` — 
- `gauss_walk(n, seed, dim=2)` — 
- `walk1d(n, seed, k=1)` — 
- `pivot_saw(n, seed, attempts=None)` — 方格上的自迴避漫步（樞軸法，從直棒開始）。
- **class `Plate`** — 
  - `.P()` — 
  - `.C(i)` — 
  - `.add(*mobs)` — 這台 wgpu 渲染器的毛病：DotCloud 緊接在 VMobject 後面畫會出錯，中間夾一張透明小圖就好。
  - `.on_add(m)` — 每加入一個物件（不含夾在中間的透明小圖）就呼叫一次；動畫版用它記下加入順序。
  - `.construct()` — 
  - `.art()` — 
  - `.caption()` — 
- `render_png(cls, res, out)` — 建構 Plate（或任何 Scene）並把最後畫面存成 RGB PNG。
- `contact_sheet(files, out, cols=4, tw=480, th=270)` — 把多張圖縮小拼成一張，左上角標檔名前兩個字（編號）。
- `win(t0, t1, T, f=smooth)` — 把整段動畫的 alpha（0–1，對應 T 秒）換成只在 [t0, t1] 秒之間走完的 rate function。
- `reveal(m, rf, T)` — 
- `grow_points(m, keys, op, rf, T, w=0.03)` — 點雲依 keys（0–1）一顆顆亮起。
- `along(P, u)` — 
- `travelers(scene, polys, color, T, t0=0.0, dur=None, stagger=0.0, rf=None, radius=0.14, glow_factor=2.5)` — 幾顆光點各沿一條折線走（依點的編號均勻走，和 ShowCreation 同步）；還沒出發或已到的點隱藏。
- `keep(m, fn, T)` — 記下 m 一家每個物件的點，之後每格用 fn(原點, alpha) 重設。
- `spin(items, angle=None, T=T_B)` — 
- `mirror(items, axis, T=T_B)` — 每個 (物件, 中心) 沿平面上的 axis 方向翻 180° 再翻回來（3D 翻轉＝鏡射；youngart 20、30）。
- `twinkle(m, seed=0, amp=0.75, T=T_B)` — 點雲逐點閃爍；頭尾不變，接在「長出來」後面不會跳。
- `pulse(m, seed=0, amp=0.45, T=T_B)` — 點雲逐點呼吸（半徑）。
- `keyed_reveal(m, keys, w=0.03)` — 把 m 的「長出來」換成依 key（0–1）一個個出現：keys 是陣列時對 m 的子物件，純量時對 m 本身。
- `animate_plate(base, cfg=None)` — 把 Plate 子類別包成動畫版（最後一格＝桌布）。cfg：together、A(scene)、B(scene)、drift、
- `render_video(cls, res, fps, outdir, stem, crf=16)` — 一個行程裡直接渲染成 mp4（不用 manimgl 指令）；呼叫前同樣要讓 manimlib 以「寫檔」初始化。

## `combkit.draw.artkit`

artkit.py —— 第 4 章起的美術底層（使用者 2026-11-03：「越漂亮越好」）

常數：`ASSETS`、`BG_PATH`、`ART`、`ROLE`、`SLATE`、`KPOS`、`KNEG`、`NIGHT`、`OCT_POS`、`OCT_FACES`

- `make_backdrop(path=BG_PATH, w=1920, h=1080, seed=7)` — 生成背景圖（決定性：同一 seed 同一張）。
- `backdrop()` — 
- `glow(mob, color=None, layers=5, spread=7.0, peak=0.22)` — 回傳 VGroup(halo, mob)。halo 是 layers 層加粗描邊，越外越淡；mob 本身不變。
- `panel(mob, color=ART['foam'], buff=0.22, radius=0.18, fill=0.07, stroke=0.35)` — 
- `chip(text, color=ART['gold'], font_size=20)` — 
- `gradient_line(a, b, c1=ART['teal'], c2=ART['iris'], width=4)` — 
- `begin(scene, code, number, title_zh, title_en, pages, hold=1.4)` — 背景＋開場標題卡（約 3.6 秒），結束時標題縮成左上角的標準標題（代號＋§小節＋中文＋頁碼）。
- `heat(val, vmax=1.0)` — 雙色熱度：負＝玫瑰、0＝深石板、正＝青；|val| ≥ vmax 飽和。張量係數格子、矩陣色塊用。
- `clear_stage(scene, run_time=0.7)` — 
- **class `ArtScene`** — 第 4 章場景基底：say_pad 同 DGScene；clear_stage 保留背景與標題。不要再加別的方法（連續播放借不到）。
  - `.clear_stage(run_time=0.7)` — 
- `garrow(a, b, color=ART['gold'], width=4.0, halo=True, tip=0.25)` — 發光箭頭：VGroup(光暈, Arrow)；[-1] 是箭頭本身。長度 0 時回傳不可見的點。
- `frame_around(mob, color=ART['gold'], buff=0.12, radius=0.12, width=2.0, halo=True)` — 圍住 mob 的圓角框（加光暈）：分組、框起來用。
- `tile_card(tex, color=ART['rose'], w=0.62, h=0.86, font_size=30)` — 小牌（洗牌、插槽積木）：圓角牌面＋Tex；VGroup(牌, 字)。
- **class `TensorGrid`** — m×n 色塊格：TensorGrid(M, center, cell=0.62, gap=0.08, vmax=None, places=0, numbers=True, v=None, w=None)。
  - `.cell(i, j)` — 
  - `.num(i, j)` — 
  - `.pos(i, j)` — 
  - `.set_values(M, vmax=None)` — 
  - `.weave(lag=0.12)` — 格紋布織出來：兩條色條滑入 → 經緯線依序穿過 → 色塊一格格長出（先 self.add(grid)）。
- **class `WedgePara`** — 有向平行四邊形 u∧v（2D 座標，畫面點 = origin + scale·(x, y)）：WedgePara(u, v, origin, scale=1.0)。
  - `.set_vectors(u, v)` — 
- **class `WedgePara3D`** — ℝ³ 的平行四邊形 u∧v 投影：WedgePara3D(view, u, v, origin3=(0,0,0), scale=1.0, color=POS)。
  - `.set_vectors(u, v)` — 
- **class `ParaBox3D`** — 平行六面體線框（投影）：ParaBox3D(view, u, v, w, origin3=(0,0,0), scale=1.0, color=POS, fill=0.06)；
  - `.set_vectors(u, v, w)` — 
- **class `ArtDiagram`** — 交換圖底層：.add_node(key, tex, pos)、.add_arrow(key, a, b, label, side, unique=False)；.node(key)、.arrow(key)、.label(key)；
  - `.add_node(key, tex, pos)` — 
  - `.add_arrow(key, a, b, label=None, side=UP, unique=False, buff=0.16, color=ART['muted'])` — 
  - `.node(key)` — 
  - `.arrow(key)` — 
  - `.label(key)` — 
  - `.ignite(key, color=POS)` — 
- **class `CommTriangle`** — 萬有性質三角形：CommTriangle(a, b, c, top, diag, right, center, w=3.6, h=2.2)：a →top→ b（上）、a →diag→ c（斜）、
- **class `CommSquareArt`** — 交換方塊：CommSquareArt(tl, tr, bl, br, top, bottom, left, right, center, dx=3.4, dy=2.0, unique=None)；
- `loop_arrow(mob, direction=UP, radius=0.32, color=ART['foam'], label=None, font_size=24)` — 節點上的迴圈箭頭（自映射）：VGroup(弧＋箭頭, 標籤)。
- **class `Tower`** — 分次塔 Tᵏ(ℝⁿ)：Tower(n, kmax, center, cell=0.3, gap=0.06, layer_gap=0.3, max_cols=16, labels=True)。
  - `.layer(k)` — 
  - `.cell(k, idx)` — 
  - `.tag(k)` — 
  - `.dim(k)` — 
  - `.increasing(n, k)` — 
- `ash(cells, drop=1.6, color='#4A4F5C', lag=0.03, seed=3)` — 灰燼落下：每格先變灰、再邊落邊淡出（建好就馬上 play；起點在建立時記下）。回傳 LaggedStart。
- **class `CubeLattice`** — 等角投影小方塊／小球格：CubeLattice(view, dims=(3,3,3), size=0.42, gap=0.14, style="cube"|"ball", color=ART["muted"], opacity=0.12)。
  - `.center3(i, j, k)` — 
  - `.cell(i, j, k)` — 
  - `.paint(i, j, k, color, opacity=0.9, stroke=None)` — 
  - `.box(ir, jr, kr, color=ART['gold'], pad=0.08, width=2.5)` — 
- **class `ClockDial`** — ℤ/m 鐘面：ClockDial(m, center, radius=1.0, color=ART["teal"], labels=True)；0 在正上方、順時針。
  - `.point(k)` — 
  - `.dot(k)` — 
  - `.set_value(k)` — 
  - `.collapse()` — 
- **class `MobiusWire`** — Möbius 帶 2D 投影線框＋雙色面：MobiusWire(view, R=1.6, half=0.5, twist=1.0, n_fib=24, nt=120)。
  - `.dirn(t)` — 
  - `.point3(t, s=0.0)` — 
  - `.point(t, s=0.0)` — 
  - `.set_twist(tw)` — 
  - `.fiber(t, color=ART['gold'], width=4.0)` — 
  - `.section(sfun, color=ART['gold'], width=3.5, n=161)` — s(t) ∈ [−1, 1]（纖維上的位置）的截面曲線；s(0) ≠ s(2π) 時在 t = 2π 斷開（看得出不連續）。
- **class `MatTile`** — 矩陣磚：MatTile(M, center, cell=0.46, vmax=None, places=0, label=None, color=ART["foam"])；熱度色格＋圓角外框＋數字＋下方 Tex 標籤。
  - `.cell(i, j)` — 
  - `.set_values(M, vmax=None)` — 
- **class `SignTable`** — (k, ℓ) 號表：SignTable(kmax=2, center, cell=0.78)：格 (k, ℓ) 是 (−1)^{kℓ+1}；+ 金色、− 紫色暗。
  - `.cell(k, l)` — 
  - `.sign(k, l)` — 
  - `.value(k, l)` — 
  - `.light(k, l, color=POS)` — 
- `covector_stripes(a, center=ORIGIN, scale=1.0, half=2.0, levels=range(-3, 4), color=ART['lime'], band=0.08, width=2.0)` — 餘向量 a 的等值線族 a·x = c（c ∈ levels）剪在正方形 [−half, half]² 裡；相鄰兩線之間交錯淡色帶。VGroup(帶, 線)。
- `glass_plane(view, p, t1, t2, half=0.7, color=ART['lime'], opacity=0.22, width=1.6)` — 投影的切平面卡片（毛玻璃）：p ± half·t1 ± half·t2 四角，漸層填色＋亮邊。p、t1、t2 是 3D 世界座標。
- `sphere_art(view, R=2.0, n_lon=6, lats=(-60, -30, 0, 30, 60), color=ART['foam'])` — 球面底圖：發光輪廓＋淡經緯線（TD.sphere_outline、TD.sphere_wire 的美術版）。VGroup(輪廓光暈組, 經緯線)。
- `half_plane(xr=(-3, 3), yr=(0, 4), center=ORIGIN, width=6.0, step=1.0, labels=True, color=ART['foam'])` — ax+b 群／雙曲半平面的畫布：回傳 VGroup(淡底, TD.HalfPlane)，.H 是 HalfPlane（用 .H.p、.H.arrow、.H.curve）。
- `ink_on(col)` — 在 col 色塊上寫字用的顏色：亮底用夜藍、暗底用墨白。
- `kheat(val, vmax=1.0)` — 曲率熱度色：正＝暖（酒紅→桃→金→淡金）、0＝深石板、負＝冷（藍→松→青→泡沫）；|val| ≥ vmax 飽和。（AK.heat 是張量格子用的另一套。）
- **class `CurvMatrix`** — 母題 A 曲率色塊矩陣：CurvMatrix(M, center, cell=0.7, gap=0.1, vmax=None, places=0, glyph="num"|"para"|"both"|"none", skew=False, texts=None,
  - `.pos(i, j)` — 格 (i, j) 目前的中心（物件移動、copy 之後也對）。
  - `.cell(i, j)` — 
  - `.num(i, j)` — 
  - `.glyph(i, j)` — 
  - `.color_of(i, j, v)` — 
  - `.set_values(M)` — 
  - `.morph_to(M2, **kw)` — 
  - `.ripple(color=ART['gold'], lag=0.12)` — 
  - `.plate(i, j, tex, color=ART['muted'], font_size=None)` — 規範項薄層：格子下緣一條半透明灰帶＋小 Tex（自己 self.add／FadeIn）。
- **class `CoeffBars`** — 係數條（f₁…f_r、Σ_k、Pf）：CoeffBars(values, labels, center, width=3.0, height=1.6, vmax=None, colors=None, places=0, log=False)。
  - `.bar(k)` — 
  - `.num(k)` — 
  - `.label(k)` — 
  - `.set_values(vals)` — 
  - `.lock(ks=None, color=ART['gold'])` — 
  - `.dim(ks)` — 
  - `.add_bar(label, value, color=NEG)` — 
  - `.pulse(k, color=ART['gold'])` — 
- **class `BianchiTriangle`** — 母題 B 循環三角：BianchiTriangle(vectors, center, radius=1.0, labels=("X","Y","Z"), vec_center=None, scale=0.8, vec_labels=None,
  - `.vpos(k, shift=0.0)` — 
  - `.rotate_labels()` — 
  - `.close_up(lag=0.7)` — 三向量依序接成閉合三角（標籤跟著移到各邊外側），最後閉合光環亮起。
- **class `BianchiOctahedron`** — 母題 B 八面體（Milnor）：BianchiOctahedron(view, center3=(0,0,0), size=1.3, labels=None, values=None, places=2)。
  - `.point(k)` — 
  - `.set_view(view)` — 
  - `.chip(k)` — 
  - `.face(name)` — 
  - `.light_face(name, color=None)` — 
  - `.break_face(name)` — 
  - `.cancel(k, color=ART['muted'])` — 
- **class `HomotopyCylinder`** — 母題 C 同倫柱 M×[0,1]：HomotopyCylinder(center, radius=1.3, height=2.6, tilt=0.3, base=f0, top=f1, vmax=1.0, n_ring=5, n_sec=28, n_flow=7)。
  - `.y(t)` — 
  - `.disc(t, f, opacity=0.92, rim=True)` — 
  - `.slices(n, f, opacity=0.4)` — 
  - `.flow(lag=0.08)` — 
- **class `PantsCobordism`** — 配邊褲管（母題 C 的拓撲兄弟）：PantsCobordism(center, width=3.0, height=2.6, legs=2, color=ART["iris"], ring_color=ART["gold"], tilt=0.28)。
  - `.glow_ring(k, color=None)` — 
- **class `PullbackTower`** — 母題 D 拉回三層塔：PullbackTower(center, width=4.0, depth=1.2, gap=1.45, labels=("N","M","E"), colors=(泡沫, 桃, 紫), skew=0.6)。
  - `.p(k, s, t)` — 
  - `.sheet(k)` — 
  - `.tag(k)` — 
  - `.beam(k_from, k_to, s=0.0, t=0.0, color=ART['gold'])` — 
  - `.drop(mob, k_from, k_to, color=ART['gold'])` — 
- `glow_paths(sq, path_a=('top', 'right'), path_b=('left', 'bottom'), ca=ART['gold'], cb=ART['teal'], meet='br')` — 交換方塊兩路發光匯合（CommSquareArt）：兩條路徑的箭頭依序亮成發光色，終點節點閃光。回傳 Succession；光暈留在畫面（存 sq.path_glows）。
- **class `HeatSurface`** — 曲率熱圖曲面（不用 Surface／Sphere；小面片＋畫家演算法＋Lambert 明暗）：
  - `.project(p3)` — 
  - `.set_view(view)` — 
  - `.set_surface(P=None, K=None)` — 
  - `.sphere(cls, view, R=1.0, nu=24, nv=36, vmax=1.5, **kw)` — 
  - `.spheroid(cls, view, a=1.0, c=2.0, nu=30, nv=36, vmax=2.0, **kw)` — 
  - `.torus(cls, view, R=2.0, r=1.0, nu=30, nv=48, vmax=1.0, **kw)` — 
  - `.genus(cls, view, g=2, R=1.0, r=0.42, nu=22, nv=44, vmax=2.0, **kw)` — 虧格 g 示意：g = 0 球（半徑 R + r）、g = 1 環面、g ≥ 2 為 g 個環面融合（接縫處挖掉在別的環裡面的面片，K 用 DG.genus_K）。
  - `.graph(cls, view, f, xr=(-1, 1), yr=(-1, 1), val=None, nu=24, nv=24, vmax=1.0, **kw)` — 
- **class `HeightField`** — 複直線的長度高度場：HeightField(view, h, R=1.6, n_r=14, n_t=40, zscale=0.35, val=None, vmax=None, vmin=None, rings=(0.5, 1.0, 1.5),
  - `.point(zc)` — 
  - `.base(zc)` — 
  - `.set_view(view)` — 
- **class `Counter`** — 計數器（Gauss–Bonnet）：Counter(center, label=r"\frac{1}{2\pi}\int K\,dA", places=4, color=ART["gold"], width=2.6, font_size=54, value=0)。
  - `.set_value(x)` — 
  - `.roll(values, **kw)` — 
  - `.roll_to(x, **kw)` — 
  - `.settle(tex=None, color=None)` — 
- **class `CharGrid`** — 示性數格子（母題 E）：CharGrid(rows, cols, values, center, cell_w=1.0, cell_h=0.56, gap=0.07, row_w=1.6, font_size=28, head_size=26)。
  - `.pos(i, j)` — 
  - `.cell(i, j)` — 
  - `.num(i, j)` — 
  - `.light(i, j, color=None)` — 
  - `.light_row(i, lag=0.2)` — 
  - `.light_col(j, lag=0.2)` — 
- **class `ChordDiagram`** — 完美配對弦圖（Pfaffian）：ChordDiagram(n, center, radius=1.0, labels=True, font_size=24, color=ART["foam"])。圓上 n 點（1 在左上、順時針）。
  - `.point(k)` — 
  - `.chords(pairs, sign=None, width=4.0)` — 
  - `.grid(cls, n, center=ORIGIN, cols=5, radius=0.36, dx=1.05, dy=1.05, width=2.6)` — 
- **class `EvenTower`** — 偶數次形式塔（23.2，第 4 章分次塔只留偶數層）：EvenTower(n=4, center, cell=0.4, gap=0.08, layer_gap=0.42, show_odd=True, font_size=20)。
  - `.layer(k)` — 
  - `.cell(k, I)` — 
  - `.tag(k)` — 
  - `.dim(k)` — 
  - `.multiply(I, J, color=ART['gold'])` — 
- `check()` — 

## `combkit.draw.at_draw`

at_draw.py —— Hatcher《Algebraic Topology》系列的 ManimGL 畫圖元件（第 0 章建立；之後各章擴充）

常數：`BG_COLOR`、`LETTER_COLORS`、`CLASS_COLORS`、`WIRE_COLOR`、`GRAPH_COLOR`、`FIBRE_COLOR`、`THICK_FILL`、`THICK_EDGE`、`BEAD_COLOR`、`DISK_COLOR`、`CHI_COLOR`、`T_MAX`、`CUBE_FACES`、`_KEEP`、`C_COLOR`、`CELL_COLOR`、`PRISM_COLORS`、`TETRA_FACES`、`AXIS_COLORS`、`HEIGHT_COLOR`、`TREE_COLOR`、`MISS_COLOR`、`GAMMA_COLOR`、`FIBER_COLORS`、`SLAB_COLORS`、`TORUS_FILL`、`COVER_COLORS`、`RESIDUE_COLORS`、`BETA_COLOR`、`INV_COLOR`、`APP_HI`、`APP_K`、`LEVEL_COLORS`

- `surface_curve(view, f, us, vs, normal=None, front=None, color=WHITE, width=3.0, back_opacity=0.25, front_opacity=1.0)` — 參數曲面 f(u, v) 上的曲線 (us[i], vs[i])。前後：front(u, v) → bool；或 normal(u, v) 的 depth > 0；都沒給就全實線。
- `surface_wireframe(view, f, normal=None, u_lines=(), v_lines=(), u_range=(0, TAU), v_range=(0, TAU), samples: int=73, color=WIRE_COLOR, width=1.2, back_opacity=0.1, front=None)` — u = 常數的曲線（v 走 v_range）與 v = 常數的曲線（u 走 u_range）。
- `torus_wireframe(view, R=1.6, r=0.6, n_u=16, n_v=10, color=WIRE_COLOR, width=1.2, back_opacity=0.08)` — 
- `curve_on_torus(view, us, vs, color, width=4.0, back_opacity=0.25, R=1.6, r=0.6)` — 
- `sphere_wireframe(view, radius=1.0, lats=(-60, -30, 0, 30, 60), n_lon=6, color=WIRE_COLOR, width=1.2, back_opacity=0.1, outline_color=GREY_A, outline_width=2.0)` — 經線（大圓）、緯線與輪廓圓；法向量就是位置。
- `mobius_wireframe(view, w=0.5, R=1.6, n_rulings=24, color=WIRE_COLOR, edge_color=WHITE, core_color=YELLOW, width=1.5, edge_width=3.0, core_width=4.5, back_opacity=0.4, show_core=True)` — Möbius 帶（AC.mobius_point，v ∈ [−w, w]）：橫線、邊界（一條閉曲線，u 走兩圈）、中心圓。近半圈實、遠半圈淡。
- `rolled_square(view, s, R=1.4, r=0.55, L=4.0, n_u=10, n_v=8, samples=41, color=WIRE_COLOR, width=1.2, back_opacity=0.12, a_color=A_COLOR, b_color=B_COLOR, edge_width=4.0)` — 正方形捲成環面的中間狀態（AC.roll_point）。a：v = ±π 的兩條邊（s = 1 時黏成一個圓）；b：u = ±π 的兩條邊（s = 2 時黏起來）。
- `disk_sphere_wireframe(view, s, L=1.6, n_circles=4, n_radii=12, samples=41, color=WIRE_COLOR, width=1.2, back_opacity=0.12, boundary_color=YELLOW, boundary_width=4.0)` — D²（半徑 L）往下包住一顆球（AC.disk_to_sphere）：同心圓、半徑線、邊界圓（s 接近 1 時換成一個點）。
- `cylinder_wireframe(view, radius=1.0, height=1.5, n_side=12, color=WIRE_COLOR, width=1.5, back_opacity=0.15, top_color=WHITE, bottom_color=WHITE, rim_width=3.0)` — 實心圓柱 D²×I：側面的直線、頂圓（從上面看全部看得到）、底圓（後半被側面擋住）。
- `polyhedron(view, verts, faces, color=WHITE, width=2.5, back_opacity=0.25, fill_color=None, fill_opacity=0.15, edge_colors=None)` — 凸多面體：一條稜只要有一個相鄰面朝觀眾就畫實線。faces 是頂點編號的元組（三角形或四邊形，四邊形用對角線算法向量）。
- `cube_tetra_wireframe(view, s, color=WHITE, width=2.5, back_opacity=0.25, x_color=A_COLOR, y_color=B_COLOR)` — 立方體 I×I×I（s = 0）→ 聯 I*I = 四面體（s = 1）：底面（t = 0）壓成線段 X（藍），頂面（t = 1）壓成 Y（紅）。
- `cone_wireframe(view, radius=1.0, height=1.0, double=True, n_lines=12, color=WIRE_COLOR, width=1.5, back_opacity=0.15, base_color=YELLOW, base_width=4.0)` — X = S¹ 上的錐 CX（double=False：頂點在 (0, 0, height)）或懸垂 SX（double=True：上下兩個頂點，SS¹ = S²）：
- `house_two_rooms(view, W=3.0, D=1.8, H=1.0, s=0.5, color=GREY_A, width=1.8, slab_color=GREY_B, slab_opacity=0.15, tunnel_color=WHITE)` — 例 0.2「兩房屋子」的示意線框（p. 4 的圖）：盒子 [−W/2, W/2]×[−D/2, D/2]×[0, 2H] 被中板隔成兩間；上隧道（左，z ∈ [H, 2H]）
- `torus_with_disks(view, n=4, R=1.6, r=0.6, phase=PI / 4, long_v=PI / 2, n_u=16, n_v=10, disk_color=DISK_COLOR, disk_opacity=0.55, long_color=YELLOW, dot_color=WHITE)` — 例 0.9 的 X：環面線框、n 個經圓盤（填色）、一條經線（v = long_v）與它和圓盤的交點（0 胞腔）。
- **class `GluingPolygon`** — 依邊字黏合的多邊形：角 i 在 start_angle + 2πi/k（逆時針），第 i 條邊從角 i 到角 i+1，箭頭指黏合方向（a⁻¹ 反向）；
  - `.edge_mid(i: int)` — 
- `hue_hex(h: float, s: float=0.55, v: float=1.0)` — 色相 h ∈ [0, 1) → "#RRGGBB"（色環上色用）。
- `antipodal_circle(center=ORIGIN, radius=1.0, n_seg=36, width=6.0, chords=3, chord_color=GREY_B, fill_opacity=0.12)` — ℝP² ＝ D²／（∂D² 的對蹠點黏起來）：圓盤（淡色）＋邊界圓分成 n_seg 段、顏色以 π 為週期（對蹠的兩段同色）＋chords 條連接
- **class `GraphDiagram`** — 圖（可有圈、重邊）：pos 是頂點座標（局部），畫在 center + scale·pos。重邊依序彎 0、+bend、−bend…；
  - `.highlight(edge_ids, color=ORANGE, width=None)` — 
  - `.collapse_to(tree, root=None, loop_base=90.0)` — 準備壓掉 tree（邊的編號）：每個樹的分支縮到它最小編號的頂點（或 root）；其他邊在終點變成均勻散開的圈。
  - `.set_collapse(t: float)` — 
- **class `ThickStrokes`** — 粗筆畫 → 細筆畫的形變收縮（A001）：時刻 t 的粗筆畫是到細筆畫距離 ≤ (1−t)w 的區域（每一小段畫一個跑道形，先畫外框色、
  - `.set_t(t: float)` — 
  - `.set_contract(tau: float, point=(0.0, 0.0))` — 第二段（A001：粗 X → 細 X → 一點）：set_t(1) 之後，細筆畫沿直線縮到 point（局部座標）。
  - `.point_at(x_local, t: float)` — 局部座標的點 x 在 f_t 下的畫面位置（f_t(x) = (1−t)x + tπ(x)）。
- **class `TwoHoleRetraction`** — 兩洞圓盤沿纖維縮到 θ 圖／8 字／眼鏡（AC.two_hole_fibres(kind)）：外框多邊形填色、兩個洞用背景色蓋掉、纖維、圖。
  - `.set_t(t: float)` — 
- `bead(center=ORIGIN, r=0.35, color=BEAD_COLOR, width=2.5, fill_opacity=0.18, equator=True)` — 一顆球（S²）：圓＋赤道（前半實線、後半虛線）。
- `necklace(n=4, radius=0.9, center=ORIGIN, color=BEAD_COLOR, dot_color=WHITE, **kw)` — 例 0.9 的 Y：n 顆球排成一圈、各與左右相切（球半徑 radius·sin(π/n)）。子物件 [0] 球、[1] 切點（0 胞腔）。
- `bead_string(n=4, r=0.35, center=ORIGIN, color=BEAD_COLOR, string_color=WHITE, sag=None, dot_color=WHITE, **kw)` — 例 0.9 的 Z：一排 n 顆相切的球＋一條繩子從最左端繞到下方再接到最右端。子物件 [0] 球、[1] 繩子、[2] 0 胞腔（切點與繩子兩端）。
- `balloon(O, ang, size=0.5, color=BEAD_COLOR, width=2.5, fill_opacity=0.18, spread=0.42)` — 在 O 點黏住的一顆球（水滴形＋赤道）；ang 是弧度。[0] 外形、[1] 赤道。
- `bouquet(n_circles=1, n_spheres=4, center=ORIGIN, loop_size=0.9, size=0.5, color=BEAD_COLOR, loop_color=WHITE, sphere_dirs=None, loop_dirs=None)` — 楔和 ⋁S¹ ∨ ⋁S²（例 0.9 的 W）：圓畫成往下的水滴圈、球畫成在楔點黏住的水滴形（方向預設 15°–165° 均分，度）。
- **class `BeadsOnCircle`** — 例 0.12：圓 S¹ 上 n 個點各黏一顆球（水滴形，朝外）；.set_slide(t) 讓黏貼點沿圓滑到同一點 meet（AC.slide_angles），
  - `.set_slide(t: float)` — 
- `attach_degree_figure(k: int, center=ORIGIN, radius=0.7, gap=2.2, n_dots=12, slide=0.0, circle_color=WHITE, dot_radius=0.065)` — 黏貼映射 ∂D² → S¹，e^{iθ} ↦ e^{i(kθ + slide)}（AC.attach_map）：左邊是 D²（邊界上的點依 θ 上色），右邊是 S¹，
- **class `ChiCounter`** — 右上角的 χ 計數器：（中文標籤）／χ = 值／（TeX 細目）。self.play(FadeIn(chi))；self.play(chi.change(…))。
  - `.change(value=_KEEP, label=_KEEP, detail=_KEEP, run_time: float=0.8)` — 換成新的值／標籤／細目（沒給的保留；給 None 表示拿掉）；回傳動畫。
- `knot_diagram(view, curves, colors=None, width=4.0, gap=0.16, opacity=1.0)` — 3D 閉曲線（N×3，首尾相同）投影成紐結圖：每個交叉點上，depth 較小（離觀眾較遠）的那一股留缺口。
- `space_curve(view, pts3, color=WHITE, width=3.0, opacity=1.0)` — 
- `helix_point(view, s, radius=1.0, pitch=0.5, z0=0.0)` — 螺旋線上參數 s 的點（投影後）：(r cos 2πs, r sin 2πs, z0 + pitch·s)。往下投影到 z0 的圓就是 p: ℝ → S¹。
- `helix_curve(view, s0, s1, radius=1.0, pitch=0.5, z0=0.0, color=GREY_A, width=2.5, back_opacity=0.3, per_turn=40)` — 
- `base_circle(view, radius=1.0, z=0.0, color=WHITE, width=3.0, back_opacity=0.35, n=73)` — 
- `helicoid_wireframe(view, s_max=1.2, t0=-1.0, t1=1.0, pitch=0.6, n_rulings=24, n_helices=3, color=WIRE_COLOR, width=1.2, back_opacity=0.15, helix_color=GREY_A)` — 螺旋面 {(s cos 2πt, s sin 2πt, pitch·t) : 0 < s ≤ s_max}（覆疊 ℝ² − {0}，往下投影）：徑向直線＋幾條螺旋線。
- `petal_points(center=ORIGIN, label='a', size=0.8, n=28)` — 8 字的一瓣（a 在左、b 在右），從基點出發繞一圈回到基點；方向＝覆疊圖上邊的方向。
- `figure_eight(center=ORIGIN, size=0.8, a_color=A_COLOR, b_color=B_COLOR, width=4.0, arrow_size=0.16, dot_radius=0.08, labels=True, label_size=30)` — S¹∨S¹：a 瓣（左、藍）、b 瓣（右、紅），各一個箭頭，基點白點；labels 在瓣外標 a、b。
- **class `CoverGraph`** — S¹∨S¹ 的覆疊圖（2-定向圖，p. 57–58）：pos（局部座標）畫在 center + scale·pos；edges = [(v, u, "a"|"b")] 是 v → u 的有向邊；
  - `.edge_points(i: int)` — 
  - `.set_project(t: float)` — 
- `fractal_tree_mob(levels=4, lam=1 / 3, center=ORIGIN, scale=2.0, grow=None, a_color=A_COLOR, b_color=B_COLOR, width=3.0, stubs=True, dot_radius=0.0)` — p. 59 的樹：AP.fractal_tree 的邊（第 k 層線寬遞減）；grow 給了就只畫到第 grow 層（小數部分＝最後一層的邊長出一部分）。
- `bipartite_tree_mob(m=2, n=3, depth=3, center=ORIGIN, scale=0.6, a_color=YELLOW, b_color=WHITE, edge_color=GREY_B, width=2.5, dot_radius=0.07)` — T_{m,n}（E1.35）：根是 A 型（度 m），放射狀排開；A 型黃點、B 型白點。
- `perm_arrows(perm, points, color=YELLOW, width=3.0, bend=0.6, loop_size=0.25, tip=0.14)` — 纖維上的置換：從 points[i] 到 points[perm[i]] 的彎箭頭（不動點畫小圈＋箭頭）。
- `lattice_mob(nx=3, ny=2, center=ORIGIN, spacing=0.8, a_color=A_COLOR, b_color=B_COLOR, width=2.5, arrows=True, tree=False, tree_width=6.0, dot_radius=0.05, arrow_size=0.12)` — ℤ² 的 Cayley 圖（[−nx, nx]×[−ny, ny]）：a 邊往右（藍）、b 邊往上（紅）。tree：把極大樹「x 軸 ∪ 所有直線」加粗（習題 1.A.6）。
- `circle_chain(n=4, center=ORIGIN, r=0.45, a_color=A_COLOR, b_color=B_COLOR, width=3.0, dot_radius=0.05)` — ℤ₂*ℤ₂ 的 Cayley 圖：一串相切的圓（每個圓上半 a、下半 b 交替；切點是群元素）。
- **class `VSquare`** — f·f̄ ≃ c 的同倫 H(s, t) = f(min(2s, 2 − 2s, 1 − t)) 的定義域 I×I：V 從 (0, 1) 到 (½, 0) 到 (1, 1)；
  - `.P(s, t)` — 
  - `.t_line(t, color=ORANGE, width=4.0)` — 
- `v_square(center=ORIGIN, size=2.4, **kw)` — 
- `assoc_graph(center=ORIGIN, size=2.0, color=YELLOW, width=3.5, grid_color=GREY_C, labels=True)` — 結合律的重新參數化 φ 的圖形（AP.assoc_phi）：過 (0,0)、(½,¼)、(¾,½)、(1,1)，斜率 ½、1、2。
- `rect_grid(rects, center=ORIGIN, size=3.0, r=None, color=GREY_B, width=1.5, gamma_color=ORANGE, gamma_width=5.0, fill_color=TEAL, fill_opacity=0.25, numbers=False, number_size=20)` — van Kampen 證明的長方形網格（rects = AP.vk_grid(m, n)）畫在邊長 size 的正方形；r 給了就把 R_1…R_r 塗色並畫 γ_r（AP.vk_gamma）。
- **class `WordBlocks`** — 字（AP 的字串：a、b 小寫是生成元，大寫是反元素）畫成一列方塊：a 藍、b 紅；反元素填深色、白字 a^{-1}。.blocks[i] 對應 word[i]。
- **class `Pi1Badge`** — 右上角的「π₁ 計數器」（位置、大小同 ChiCounter）：（中文標籤）／π₁ = TeX。self.play(badge.change(r"\mathbb{Z}", "圓"))。
  - `.change(tex=_KEEP, label=_KEEP, run_time: float=0.8)` — 
- **class `ChainGraph`** — 頂點＋有向邊＋標籤（2.0 的 X_1 等）。edges = [(名稱, 起點, 終點, bend)]；pos = {頂點: (x, y)}。
  - `.edge_points(name)` — 
  - `.set_chain(coeffs: dict, run_time: float=0.8)` — 係數 {名稱: 整數}（沒列的當 0）→ 動畫串列：邊與箭頭上色、邊旁顯示係數（±1 只顯示正負號）。
  - `.cell_between(e1, e2=None, color=CELL_COLOR, opacity=0.35, bend=None)` — e1、e2 兩條同端點的邊圍出的區域（2 胞腔）；e2 = None 時另一側用同端點、彎度 bend 的曲線。
- **class `DeltaSquare`** — p. 102 的正方形與兩個三角形（AH.SQUARE_DELTA[kind]）：邊 a 藍單箭頭、b 紅雙箭頭、對角線 c 綠；U 左上、L 右下。
- **class `OrientedSimplex`** — 單形 [v_0, …, v_n]（n ≤ 3；pts 是畫面座標）：每條邊 v_i → v_j（i < j）中點一個箭頭；頂點標籤 labels（TeX）。
  - `.face(*idx, color=YELLOW, opacity=0.3)` — 
- **class `MatrixMob`** — 整數矩陣：方括號、列名（左）、行名（上）。.cells[i][j]；.set_values(M2) → 動畫串列。
  - `.set_values(M2, color=YELLOW, run_time: float=0.8)` — 
  - `.row_box(i, color=YELLOW)` — 
  - `.col_box(j, color=YELLOW)` — 
- **class `CDGrid`** — TeX 格子圖：entries[r][c]（None 空格）；同列相鄰非空格之間畫 →；h_labels {(r, c): TeX}；v_arrows [(r, c, TeX, "down"|"up")]。
  - `.node(r, c)` — 
  - `.harrow(r, c)` — 
  - `.varrow(r, c)` — 
  - `.zigzag(path, color=YELLOW, width=5.0)` — 
- `exact_row(texs, labels=None, center=ORIGIN, h_buff=1.5, **kw)` — 一列正合序列：texs = ["0", r"\mathbb{Z}", …]；labels = [第 0 支箭頭的標籤, …]（None 不標）。
- `five_lemma(center=ORIGIN, h_buff=1.5, v_buff=1.5, **kw)` — 
- `ses_grid(center=ORIGIN, n='n', h_buff=1.5, v_buff=1.4, **kw)` — 鏈複形的短正合序列：兩列 0 → A_n → B_n → C_n → 0、0 → A_{n−1} → B_{n−1} → C_{n−1} → 0，中間的 ∂ 往下。
- `prism_mob(view, n=2, explode=0.0, colors=None, width=2.5, fill_opacity=0.18, back_opacity=0.25)` — Δⁿ×I 切成 n+1 塊 [v_0..v_i, w_i..w_n]（AH.prism_tetra）；n = 1 平面（x, 高度），n = 2 立體（x, y, 高度）。explode：各塊往外推的比例。
- `subdivision_mob(level=1, center=ORIGIN, size=3.0, color=GREY_B, width=1.5, outline_color=WHITE, outline_width=3.0)` — 等邊三角形（邊長 size，重心在 center）重心細分 level 次；所有小三角形的邊合成一個 VMobject。
- `cube_gluing(view, kind='T3', size=2.0, color=WHITE, width=2.5, back_opacity=0.25, marker_width=5.0, marker=0.55)` — 立方體 [−1, 1]³（邊長 size）＋三對面的 L 形記號：−面上的記號經黏貼映射到 +面上的記號（AH.cube_marker）。
- **class `LensMob`** — 透鏡 L_{ℓ/m}：兩片球冠 z = ±h(1 − ρ²)（邊緣半徑 radius），邊緣圓上 m 個點；上面 (rho, theta0) 的點黏到下面 (rho, theta0 + 2πℓ/m)。
  - `.point(rho, theta, sign)` — 
- `horned_sphere(levels=2, center=ORIGIN, size=1.0, color=WHITE, width=3.0, ball_color=GREY_B)` — 角球面示意：下方的球、兩支往上彎的角、角尖互扣的環（levels 代，每代變小）。
- **class `GenusSurface`** — 虧格 g 曲面的平面示意（外框＋g 個洞）；迴圈用方法產生：alpha(i) 洞下方的經圓、alpha_top(i) 洞上方、beta(i) 繞洞、gamma(i) 洞 i 與 i+1 之間的分隔圓。
  - `.alpha(i, color=A_COLOR, width=4.0)` — 
  - `.alpha_top(i, color=A_COLOR, width=4.0)` — 
  - `.beta(i, color=B_COLOR, width=4.0)` — 
  - `.gamma(i, color=YELLOW, width=4.0)` — 
- `circle_map_figure(F, y, center=ORIGIN, radius=1.1, gap=3.4, color=WHITE, width=3.0, pos_color=GREEN, neg_color=RED, y_color=YELLOW, dot_radius=0.09, label_size=26)` — S¹ → S¹（F：角度的提升）：左圓是定義域、原像點依局部度數上色並標 ±1；右圓是值域、y 點黃；中間一支箭頭。
- **class `CircleComplex`** — S¹ 的 N 邊形單純結構：頂點（角度 offset + 2πk/N）與弧。.vertex(k)、.star(k, color)。
  - `.angle(k)` — 
  - `.vertex(k)` — 
  - `.star(k, color=ORANGE, width=8.0, open_star=False)` — 
- **class `HBadge`** — 右上角的「H_* 牌子」（位置、大小同 Pi1Badge）：（中文標籤）／H_* = TeX。self.play(badge.change(新 TeX, 新標籤))。
  - `.change(tex=_KEEP, label=_KEEP, run_time: float=0.8)` — 
- **class `CochainGraph`** — ChainGraph（參數相同）＋上鏈：頂點上的高度（0 上鏈）、邊上的值（1 上鏈 ψ），樹邊加粗、樹外的邊閃紅。
  - `.set_heights(values: dict, color=HEIGHT_COLOR, run_time: float=0.8)` — 
  - `.set_values(values: dict, run_time: float=0.8)` — 
  - `.tree_edges(names, color=TREE_COLOR)` — 
  - `.flash_edges(names, color=MISS_COLOR)` — 
- **class `ValuedTriangle`** — p. 189：三角形 [v_0, v_1, v_2] 的邊值 (ψ01, ψ12, ψ02) 與橫截弧（|值| 條弧穿過那條邊；兩條邊之間的弧數 (|x_a|+|x_b|−|x_c|)/2，繞著共同頂點）。
- **class `TriGrid`** — n×m 格子，每格沿 (i,j)–(i+1,j+1) 切成兩個三角形（與 ACo.torus_grid 同一個剖分）。torus=True：邊界畫環面的黏合記號，
  - `.vertex(i, j)` — 
  - `.key(i, j)` — 
  - `.triangles()` — 
  - `.heights(f: dict, color=HEIGHT_COLOR, font_size=22, offset=(-0.15, 0.15))` — 
  - `.level_curves(f: dict, color=ORANGE, width=4.0)` — 高度 f（頂點鍵 → 整數）的等高線：在每個三角形裡，半整數 c + 1/2 穿過的兩條邊上的點連起來。
  - `.cocycle_curve(edges, color=YELLOW, width=5.0)` — ℤ₂ 上閉鏈的橫截曲線：edges = 穿過的邊（頂點鍵的 frozenset，ACo.grid_curve_edges）；每個三角形裡連兩條被穿過的邊的中點。
- **class `ArrowRow`** — 一列 TeX 與箭頭（reverse=True 時箭頭向左）。.flip() → [動畫]：箭頭原地轉 π（鏈複形 → 上鏈複形），標籤換成 flip_labels。
  - `.flip(run_time: float=1.0)` — 
- `front_back(simplex, k, front_color=FRONT_COLOR, back_color=BACK_COLOR, width=8.0, opacity=0.3)` — OrientedSimplex 的前面 [v_0..v_k]（front_color）與後面 [v_k..v_n]（back_color）：回傳 VGroup(前, 後)。
- **class `CupTable`** — 杯積表：row_labels × col_labels，entries[i][j] 是 TeX（"0"、r"\gamma" …）；左上角放 corner（預設 ⌣）。.cell(i, j)、.box(i, j)。
  - `.cell(i, j)` — 
  - `.box(i, j, color=YELLOW)` — 
- **class `RingLadder`** — 環的梯子：labels[i]（TeX）放在高度 degrees[i]·unit，相鄰兩格之間一支往上的箭頭（標 arrow_label）；左邊維數刻度。
- **class `PascalMod2`** — Pascal 三角形 mod 2 的第 0..rows 列：每列兩個 VMobject（奇數格實心 odd_color、偶數格淡色）；.row(n)、.row_box(n)。
  - `.row(n)` — 
  - `.row_box(n, color=GREEN, buff=0.04)` — 
- **class `ConedPolygon`** — 多邊形錐到中心（E3.7、E3.9、E3.31 的 Δ 結構，資料取 ACo.PolygonComplex(word)）：GluingPolygon＋徑向邊（中心 → 角，箭頭）＋
  - `.corner(j)` — 
  - `.edge_mid(k)` — 
  - `.radial_mid(j, t=0.6)` — 
  - `.arc(support, k_from, k_to, color=YELLOW, width=3.5, t=0.62, dashed=True)` — 從第 k_from 條邊的中點，依逆時針經過 support 裡的角（徑向邊上離中心 t 的點），到第 k_to 條邊的中點。
- **class `OrientationMark`** — 局部定向的小圓箭頭：sign = +1 逆時針、−1 順時針。.mirrored() 回傳同位置、反方向的新物件（配 Transform）。
  - `.mirrored()` — 
- **class `FlatBand`** — 平攤的帶子（ACo.band_geometry(n, twist) 的格子與對角線）：左右兩端是黏合邊（橘箭頭；圓柱同向、Möbius 反向）。
  - `.point(x, y)` — 
  - `.tri(name, color=CELL_COLOR, opacity=0.35)` — 
- `cube_octa(view, size=2.0, cube_color=WHITE, octa_color=YELLOW, width=2.5, back_opacity=0.25, octa_fill=None)` — 立方體（邊長 size，中心在原點）與對偶的八面體（頂點在面心）：p. 232 的對偶胞腔結構。
- `dual_grid(center=ORIGIN, n=3, size=3.0, color=WHITE, dual_color=YELLOW, width=2.5, dual_width=2.5, dashes=10)` — n×n 正方形格子（實線）與平移半格的對偶格子（虛線）：環面的對偶胞腔（p. 232）。回傳 VGroup(格子, 對偶)。
- `projective_disk(center=ORIGIN, radius=1.4, color=WHITE, i_color=A_COLOR, j_color=B_COLOR, angle_i=0.0, angle_j=PI / 2, label_size=28, width=3.0)` — T3.19 的 Pⁿ：圓盤（邊界上對蹠點黏合 = P^{n−1}）、直徑 P^i、P^j 交於中心 p。.p、.Pi、.Pj、.boundary、.labels。
- `block_boxes(matrix_mob, blocks, color=YELLOW, buff=0.1)` — MatrixMob 上的方塊框：blocks = [(起始列, 起始行, 大小)]（相交形式的 2×2 塊）。
- **class `CohBadge`** — 右上角的「H^* 牌子」（HBadge，前綴 H^*=）：CohBadge(r"(\mathbb{Z},0,\mathbb{Z}_{2})", "RP2")；也可放環 r"\mathbb{Z}[\alpha]/(\alpha^{3})"。
- **class `PiBadge`** — 右上角的「π 牌子」（HBadge 的子類別）：顯示 lhs=值，例 PiBadge(r"\mathbb{Z}", "S2", lhs=r"\pi_3(S^2)") → π_3(S²)=ℤ；
  - `.change(tex=_KEEP, label=_KEEP, lhs=_KEEP, run_time: float=0.8)` — 
- **class `PiTable`** — 書 p. 339 的表：列 n = 1..nmax、行 i = 1..imax；格子是 AHt.pi_tex(i, n)（不變因子 TeX；0 用淡色）。欄寬依內容自動。
  - `.cell(i, n)` — 
  - `.center_of(i, n)` — 格子的中心（不受格子內容影響：用行標籤的 x、列標籤的 y）。
  - `.box(i, n, color=YELLOW, width=3.0)` — 
  - `.row_box(n, color=YELLOW, i0=1, i1=None, width=3.0)` — 
  - `.col_box(i, color=YELLOW, n0=1, n1=None, width=3.0)` — 
  - `.diagonal(k, color=YELLOW, width=4.0, opacity=0.8)` — 
  - `.below_region(color=GREY_D, opacity=0.35)` — 
  - `.susp_arrow(i, n, color=ISO_COLOR, buff=0.12)` — 
  - `.cells_of(pred)` — 
- **class `SumSquare`** — π_n 的和與交換（p. 340）：方塊 I²（邊界 → x_0），f 在左半、g 在右半。.set_t(t)，t ∈ [0, 3]：
  - `.set_t(t)` — 
- `shell_square(center=ORIGIN, size=2.4, inner=0.45, n_rays=20, f_label='f', gamma_label='\\gamma', f_color=F_COLOR, gamma_color=GAMMA_COLOR, label_size=34)` — 換基點 γf（p. 341）：內方塊（邊長 inner·size）上是 f、外面的殼沿每條徑向線段走 γ（外框 = x_0、內框 = x_1）。
- `swept_cup(view, s, radius=1.0, height=1.6, n_side=16, color=YELLOW, width=2.5, fill_opacity=0.25, back_opacity=0.3)` — 壓縮判準（p. 343）：Dⁿ×I 裡的「杯子」Dⁿ×{s} ∪ S^{n−1}×[0, s]（s = 0 底面、s = 1 頂面加側面）。配 cylinder_wireframe(view, radius, height)。
- **class `CellGrid`** — L4.10 的網格（p. 350）：Iⁿ = I² 的 N×N 方格；K_2 淡色、K_1 深色；f⁻¹(∂B_1)、f⁻¹(∂B_2) 的曲線（AHt.grid_preimage_curve）。
  - `.square(i, j)` — 
- `pl_image_mob(center=ORIGIN, scale=0.9, N=18, color=YELLOW, width=1.0, fill_opacity=0.25, ball_colors=(RED, BLUE_B))` — L4.10 的右圖：e^k ≅ ℝ² 裡的球 B_1 ⊂ B_2（半徑 1、2）與 PL 化後 f(K_1) 的三角形（AHt.grid_pl_image）。[0] 兩個圓、[1] 三角形。
- **class `LESLadder`** — 纖維化 F → E → B 的長正合序列，一列一個 i：π_i(F) → π_i(E) → π_i(B)，列尾的 ∂ 斜著接到下一列的 π_{i−1}(F)。
  - `.cell(r, c)` — 
  - `.harrow(r, c)` — 
  - `.darrow(r)` — 
  - `.reveal(r, c, tex, color=YELLOW, run_time=0.6)` — 
  - `.box(r, c, color=YELLOW)` — 
  - `.row(r)` — 
- `fiber_seq(F, E, B, center=ORIGIN, h_buff=1.6, p_label='p', font_size=34)` — 一列纖維化 F → E →p B（CDGrid；.node(0, k)、.harrow(0, k)）。
- **class `BundleSketch`** — 纖維叢示意：底空間 B（下面一條線段）上方一排纖維（直線段）；twist = 1 時纖維一路轉半圈（Möbius 帶的側影），0 是乘積。
  - `.fiber_at(x)` — 
  - `.chart(a, b, color=YELLOW, label='U\\times F', label_size=26)` — 
- `hopf_fibers(view, ws, colors=None, N=120, width=4.0, gap=0.14)` — S³ 的 Hopf 纖維 p⁻¹(w)（AHt.hopf_fiber_r3，立體投影到 ℝ³）投影成紐結圖（後面那一股在交叉處留缺口）；每條一個子群組。
- `nested_tori(view, rhos=None, k=6, N=96, colors=None, width=2.5, gap=0.1, phase=0.0, opacities=(0.35, 0.65, 1.0))` — E4.45 的巢狀環面（p. 378）：每個 ρ（AHt.HOPF_RHOS，由外往內：ρ 小＝大而胖的外層、ρ 大＝貼著單位圓的內層）取 k 條斜率 1 的纖維
- `s2_with_points(view, ws, colors=None, radius=1.0, dot_radius=0.07, back_opacity=0.35)` — 底空間 S²（sphere_wireframe）＋各個 w 在 S² 上的點（AHt.w_to_s2；後面的點淡）。[0] 球、[1] 點。
- **class `PostnikovTower`** — Postnikov／Whitehead 塔：stages = [TeX]（由下往上，例 [r"X_1", r"X_2", r"X_3"]），相鄰之間往下的箭頭；
  - `.stage(i)` — 
  - `.down(i)` — 
  - `.kmap(i)` — 
  - `.fiber(i)` — 
  - `.layer(i)` — 
- **class `ConeStack`** — 上纖維化序列的巢狀錐（p. 397）：X 是一條水平線段、A 是中間一段（亮色）；CA 往上的錐、CX 往下的錐（再錐一次）。
- `path_fan(center=ORIGIN, n=7, t=0.0, size=1.6, color=YELLOW, blob_color=GREY_B, width=3.0, seed_bend=0.35)` — 路徑空間 PB（p. 408）：B（橢圓）裡從基點 b_0 出發的 n 條路徑；t ∈ [0, 1]：每條路徑截成 [0, 1 − t]（PB 縮到常值路徑，可縮）。
- **class `SphereLine`** — E4.27：S¹ ∨ Sⁿ 的萬有覆疊＝實數線，每個整數掛一顆 Sⁿ（窗口 [−N, N]，共 AHt.cover_window(N) 顆）。
  - `.sphere(k)` — 
- `attach_cell_figure(center=ORIGIN, r=0.7, lift=1.3, loop_color=YELLOW, disk_color=ORANGE, sphere_color=BEAD_COLOR)` — 貼胞腔（E4.16、P4.13）：球（bead）＋球面上一條迴圈（亮色）＋上方一個圓盤（邊界同色）＋虛線箭頭（邊界 → 迴圈）。
- **class `StemChart`** — ₂π^s_i 的點圖（p. 385，只到 i ≤ 11）：每欄的鏈（AHt.two_primary_columns：一個 ℤ_{2^h} = h 個點串成直鏈；ℤ = 4 個點＋往上的箭頭）；
  - `.dot(i, k)` — 注意：move_to 之後用 self.dots 的位置（.pos 是建立時的座標）：回傳第 (i, k) 個點目前的中心。
- **class `BottClock`** — Bott 週期性（E4.55）：圓上 8 格（i mod 8 = 0..7，從上方順時針），每格一個群（TeX，AHt.BOTT）；.slot(i)、.highlight(i, color)。
  - `.slot(i)` — 
  - `.highlight(i, color=YELLOW)` — 
- **class `SlabCube`** — p. 424 的圖：單位立方體（邊長 size，中心在 view.center）被 L = x+y+z = 1, 2 兩個平面切成 3 片（ASt.slab_volumes(3)）。
  - `.plane(k)` — 
- **class `CubeTori`** — 4.A 的 n = 3（p. 425）：立方體 8 個頂點 v ∈ {0,1}³（＝每個因子 S¹∨S¹ 選 a 或 b）各放一個小環面；相鄰的兩個交成一圈 ↔ 立方體的 12 條邊。
  - `.edge(i, j)` — 
- **class `MappingConeSketch`** — C_f = Sⁿ ∪_f e^{2n} 的示意：下面一顆球（Sⁿ，bead）、上面一個圓盤（e^{2n}），圓盤下半邊界的點用箭頭送到球的上緣（f）。
- **class `EquatorCollapse`** — P4B.1 的 q：C_{f+g} → C_{f∨g}，把 e^{2n} 的赤道圓盤壓成一點（p. 428）。.set_t(t)：t = 0 圓盤，t → 1 赤道縮成一點、圓盤變兩瓣。
  - `.set_t(t)` — 
  - `.lobe_centers()` — 
- **class `CellLadder`** — 最小胞腔結構（P4C.1）／同調分解的胞腔：cells = ASt.minimal_cells(H)（[(維數, "base"|"gen"|"rel", 說明)]）。
  - `.row(d)` — 
- **class `ThomCollapse`** — 圓盤叢（D¹ 叢，側影）→ Thom 空間 T(E) = E/E′（p. 441）：底空間一條線段上 n 條纖維（線段），兩端點（球叢 E′）。
  - `.set_t(t)` — 
- `flag_figure(view, size=1.6, plane_color=A_COLOR, line_color=YELLOW, width=4.0, fill_opacity=0.22)` — 旗 V_1 ⊂ V_2（4.D 的 F_n）：一個平面（平行四邊形）與其中一條線、原點。回傳 VGroup(平面, 線, 原點)；.plane、.line、.origin。
- `table_arrow(table, a, b, label=None, color=YELLOW, buff=0.12, label_size=24, side=UP)` — CupTable 上從格子 a = (i, j) 到格子 b 的箭頭（Gysin 的 d、E_2 頁的微分）；label 是 TeX。回傳 VGroup(箭頭[, 標籤])。
- **class `CircleCover`** — S¹ 的弧覆蓋（ASt.circle_cover 的參數）：arcs = [(中心角度, 半寬角度)]；每段弧畫在不同半徑（radius + (i+1)·gap）上的粗弧，看得到重疊。
  - `.overlap(i, j, color=YELLOW, width=9.0, N=720)` — 
- **class `NerveMob`** — 神經（單純複形；ASt.nerve 的輸出）：pos = {頂點: (x, y)}（相對 center、乘 scale）；simplices = [(頂點…)]（3 維以上不畫）。
  - `.dot(v)` — 
  - `.edge(a, b)` — 
  - `.tri(a, b, c)` — 
- **class `IteratedCylinder`** — 迭代映射柱 M(f_1, f_2) 坐在 Δ² 上（p. 457）：三個頂點上的空間 X_0、X_1、X_2（小橢圓），每條邊上一個映射柱（兩條側線＋淡色），
- **class `DualityTable`** — Eckmann–Hilton 對照表（rows = ASt.DUALITY_TABLE：[(左, 右)]，「中文 $TeX$」的字串，用 mixed 排）：左欄「纖維化這一邊」、右欄「上纖維化這一邊」、中間 ↔。
  - `.row(i)` — 
- **class `JoinCones`** — P4I.1 的圖（p. 467）：聯 X*Y（左邊直線段 X、右邊 Y，中間連線），兩端加錐 CX（左頂點）、CY（右頂點）。
- **class `SuspensionLoops`** — ΣS¹（畫成球面，View3D 投影）裡的迴圈 λ(x)（p. 470）：經過赤道上 x（角度 θ）的經線，從北極到南極（兩極與 x_0 的經線都壓成基點）。
- `loop_time_bar(ds, colors=None, center=ORIGIN, width=4.0, height=0.3, min_w=0.02)` — 迴圈的乘積 λ(x_1)⋯λ(x_k) 的時間分配（p. 471）：長度依 d(x_i) 正規化成總長 width 的一列長方形（d → 0 的那段變窄，最窄 min_w）。
- `riemann_xyz(w)` — 黎曼球面：w ∈ ℂ 的反立體投影（從北極），None／∞ → 北極 (0, 0, 1)。
- `riemann_points(view, ws, colors=None, radius=1.2, dot_radius=0.08, back_opacity=0.35)` — E4K.4：黎曼球面（sphere_wireframe）與點 w（None = ∞，北極）。回傳 VGroup(球, 點群)；.sphere、.dots。點會動時配 always_redraw。
- **class `PascalModP`** — Pascal 三角形 mod p 的第 0..rows 列（p. 491–492）：每列每個餘數一個 VMobject（0 淡色，1 黃、2 橘、…）；.row(n)、.row_box(n)、.cell_center(n, k)。rows ≤ 32。
  - `.row(n)` — 
  - `.row_box(n, color=GREEN, buff=0.04)` — 
  - `.cell_center(n, k)` — 
- **class `PowerLinks`** — 冪之間的連線（E4L.3）：一列 base^1 … base^N，links = [(a, b)] 每對畫一條往上拱的弧（≤ 64 條；a < b）。
  - `.label(n)` — 
  - `.arc_of(a, b)` — 
- **class `A1Diagram`** — p. 518：𝒜(1) = ⟨Sq¹, Sq²⟩ 的 8 個基（ASt.a1_diagram()：位置 (度數, 列)）；斜線 = 左乘 Sq¹（藍）、橫弧 = 左乘 Sq²（紅）。
  - `.node(i)` — 
- **class `ShellSpheres`** — Γ¹S¹ 的殼（p. 505 邊圖）：兩個同心球面（內、外）、各自的赤道（虛線），幾支箭頭把內球赤道上方的點接到外球赤道下方的鏡像點（以赤道反射黏起來）。
- **class `TwoCones`** — P4L.11 的圖（p. 498）：S^{n+3} = 兩個錐 C S^{n+2} 沿赤道 S^{n+2} 黏起來；上錐 → C(S^{n+1})（Ση 的錐）、下錐 → Sⁿ（(Ση)η 的零倫）。
- **class `CrossCellGrid`** — E3B.4（p. 272）：X×Y 的胞腔 e^a×e^b 排成點陣（a 往右、b 往上；a = 0..na−1、b = 0..nb−1）。
  - `.dot(a, b)` — 
  - `.label(a, b)` — 
  - `.ring(cells, color=INV_COLOR, pad=0.22)` — 
- **class `ShuffleSimplices`** — 單純叉積的格路徑（p. 278）：Δ^m×Δ^n 的每條格路徑 σ（ACx.shuffles）畫成一個 m×n 小格子：路徑（黃）、路徑下方的格子（|σ| 個，淡填色）、
- **class `CoeffConvolution`** — ℂP^∞ 的乘法（p. 282）：兩列係數 a、b 與乘積 c = a*b（ACx.cp_inf_mult），同次方對齊；上面標 z^k。
  - `.links(k, color=GREY_B)` — 
- **class `CoproductRow`** — Δ(α^n) = Σ C(n,i) α^i⊗α^{n−i}（E3C.1）排成一列；p > 0 時係數 ≡ 0 mod p 的項記在 .zero（E3C.3）。
  - `.fade_zero(opacity=0.2)` — 
  - `.box_alive(color=INV_COLOR)` — 
- **class `RotationBall`** — SO(3) ≈ ℝP³（p. 293）：半徑 π 的球（線框，畫面半徑 radius）裡的旋轉向量 x（繞 x 轉 |x|π）；邊界上一對對蹠點（同一個旋轉）。
  - `.vector_arrow(x, color=INV_COLOR)` — 
  - `.boundary_pair(u, color=ORANGE)` — 
- **class `ReflectionPair`** — ρ(v) = r(v) r(e_1)（p. 294）：兩面鏡子（e_1^⊥ 與 v^⊥，v 與 e_1 夾 theta 度）合成旋轉 2θ。單位圓（畫面半徑 radius）、
- **class `MeridianDoubling`** — p. 295 的邊圖：一條經線（圓，南極在下）；下半條上與南極夾 ψ 的點 → r(v)(e_n) 與南極夾 2ψ（ACx.meridian_double）。
- **class `SubsetCells`** — P3D.1：SO(n) 的胞腔 e^I ↔ 容許序列 n > i_1 > ⋯ > i_m > 0（ACx.so_cells(n)；共 2^{n−1} 個），依維數排成欄（x = 維數·unit_x），
  - `.node(I)` — 
  - `.column(d)` — 
- **class `BeltRibbon`** — （書外）皮帶把戲：一條帶子沿 x 方向，扭轉角 θ(x) 從 0 線性到 t·turns·2π（.set_t(t)）；每小段的寬度 ∝ |cos θ|、顏色依正反面（藍／紅）。
  - `.set_t(t)` — 
- **class `BetaLadder`** — 透鏡空間的 β 梯子（E3E.2）：labels[i]（TeX）放在高度 degrees[i]·unit，奇數維在左欄、偶數維在右欄；arrows = [(i, j, 標籤)] 畫 i → j 的 β 箭頭。
- **class `BetaLattice`** — p. 306 的圖：x^a y^b 的格點（0..N；ACx.lattice_beta_edges(N)）與 β 的線段（a 奇 → (a+1, b)、b 奇 → (a, b+1)）。
  - `.point(a, b)` — 
  - `.square(i, j, color=INV_COLOR, opacity=0.3)` — 
- **class `BetaGraph`** — p. 309 的 SO(7) 圖（示意）：nodes = {標籤: 維數}（ACx.so7_graph()["nodes"]，標籤 "135" = β_1β_3β_5、"∅" = 單位元，畫成 ∅），依維數排成欄（x = 維數·unit_x），
  - `.node(lab)` — 
- **class `TelescopeMob`** — 映射望遠鏡（p. 312）：X_0, X_1, …, X_{n} 的橢圓（空間）與相鄰之間的映射柱（管子）首尾相接，最後「⋯」。
- **class `ResidueTree`** — p 進整數的餘數樹（E3F.6）：第 k 層＝ℤ/p^k 的 p^k 個餘數（ACx.padic_tree），連到 mod p^{k−1} 的父節點；最下層可標餘數。
  - `.path(residues, color=INV_COLOR)` — 
- `digit_row(digits, center=ORIGIN, cell=0.5, font_size=30, color=WHITE, box_color=GREY_B, lead='\\cdots')` — 里程表式的位數列（最高位在左）：digits = [b_0, b_1, …]（低位在前，ACx.padic_digits）→ VGroup(⋯, 框+數字…)。[1:] 依高位到低位。
- **class `WeightStrip`** — E3G.3／E3G.4：H^*(K(ℤ_p,1);ℤ_p) 每個度數一個單項式 α^ε β^k（度數 ε+2k = 0..D）；格子裡寫度數、下面寫權重 k+ε mod d（d = p−1 或 d | p−1）；
  - `.cell(deg)` — 
- **class `GroupBundleCircle`** — S¹ 上的群叢（3.H 習題 1）：n 根徑向的數線纖維（每根中點＝0、小點＝+1 的位置）；twist=True 時 +1 的位置隨角度 θ 轉成 cos(θ/2)，
- **class `DoubleCoverCells`** — E3H.3：S² 的胞腔（上下半球 e²_±、赤道兩半 e¹_±、兩點 e⁰_±；T＝對蹠映射交換 ±），畫成並排的兩個圓盤（上半球、下半球從上方看）。
  - `.combo(sign=1, opacity=0.35)` — 
- **class `CellLine`** — ℝ 的胞腔結構畫 lo..hi：.dots[n]（0 胞腔）、.segs[n]（1 胞腔 (n, n+1)）、.labels；.met(a, b) → 新物件；.interval(a, b) → 新物件。
  - `.x(v)` — 
  - `.met(a, b, color=APP_HI)` — 
  - `.interval(a, b, color=APP_K, h=0.24, lift=0.28)` — 
- **class `EarringWedge`** — 左＝夏威夷耳環（C_k 圓心 base+(r/k, 0)、半徑 r/k；p_k = base+(2r/k, 0) → 楔點）、右＝楔和（n 片花瓣，p_k 在花瓣最遠處）。
- **class `CellDisk`** — D² 的胞腔（AApp.DiskCW(zeros)）：.zero_dots、.arcs（第 i 個 1 胞腔，依序 A_COLOR、B_COLOR…）、.face、.labels；
  - `.point(phi)` — 
  - `.at(q)` — 
  - `.collar(a0, a1, depth=0.25, color=APP_HI, opacity=0.4)` — 
  - `.ball(q, r=0.25, color=APP_HI, opacity=0.4)` — 
- **class `DowkerGrid`** — 閉胞腔 I_s × I_j（列 r＝seqs[r]，欄 c＝j = c+1）：每格一點 (1/s_j, 1/s_j)（格內座標，左下角＝楔點 (x₀, y₀)）。
  - `.corner(r, c)` — 
  - `.square(r, c)` — 
  - `.dot(r, c)` — 
  - `.box(r, c, a, b, color=APP_HI, opacity=0.3)` — 
- **class `DyadicSquares`** — TA.7：方框 [−R, R]² 裡不碰 K（單位圓）的極大二進方塊（AApp.dyadic_cells），第 k 層用 LEVEL_COLORS[k]；.level(k)、.K、.frame。
  - `.level(k)` — 
- **class `ConeEmbedding`** — CA.10：X = S¹ ∪_deg e²，D² 放在 ℝ²×0×0、A = S¹ 放在 0×ℝ²×1，∂D² 的點 x 用線段連到 f(x)（AApp.cone_embed；投影 AApp.cone_project）。
- **class `HasseDiagram`** — 有限空間的 Hasse 圖：x < y（y ∈ U_x、x ≠ y）畫成往上的線，開點（U_p = {p}）在最上層。pos 省略時依層排。.node(p)、.edges、.labels。
  - `.node(p)` — 
- **class `PathBoxes`** — PA.13：t ∈ [0, 1] 畫成寬 width、值 y_range 畫成高 height；boxes = AApp.path_boxes(...)["boxes"]（(a, b, lo, hi)）。
  - `.to(t, y)` — 
  - `.curve(g, color=A_COLOR, width=3.0)` — 
- **class `StromSquare`** — X×I = [0,1]²（x 往右、t 往上）：.Y（(0,1]×I 淡填＋底邊）、.left（x = 0 的虛線：不在 Y 裡，除了 (0,0)）、.O（t < x 的三角形＋底邊，黃）、.origin；
  - `.to(x, t)` — 
  - `.witness(n, color=APP_K)` — 
  - `.closure(n, color=APP_K)` — 
- **class `CylinderRetract`** — 映射柱座標 (u, s) ∈ [0, 1]×I（X 在右邊 u = 1、Y 在左邊 u = 0），目標 M_f×0 ∪ X×I＝底邊＋右邊（.target）；
  - `.to(u, s)` — 
  - `.set_t(t)` — 
- **class `GridPoset`** — [p]×[q] 的點格（積序）：.node(i, j)、.edges、.labels（v_i w_j）；.chain(verts, color) → 新物件（粗折線＋點：一個非退化單形）。
  - `.at(i, j)` — 
  - `.node(i, j)` — 
  - `.chain(verts, color=APP_HI)` — 
- **class `SurjInj`** — PA.19：simplex（頂點序列，例 ((0,0),(1,0),(1,0),(1,1))）＝ g*(τ)：上列 k+1 個頂點（標籤）、下列 τ 的 j+1 個、g 的箭頭（滿射）。
- **class `RotationTriangle`** — p. 534：Δ² 的三條邊以 1/3 旋轉黏起來（[v0,v1] → [v1,v2] → [v2,v0]）：每條邊標 a、箭頭沿 v0 → v1 → v2 → v0 同向；三個頂點同色（同一點）。

## `combkit.draw.automa_art`

automa_art.py —— 細胞自動機（automaart）的畫法：純色底、無光暈，格子清楚。

常數：`_NEW`

- `cell_frame(c, shape, h, box=None)` — 
- **class `AutomaPlate`** — 
  - `.bitmap(fr, name, A, cols, gap=0.0)` — 

## `combkit.draw.back_art`

back_art.py —— backroomart（後室桌布）的畫法：畫面上除了底色漸層，全部是字。

常數：`_NEW`、`SOURCE`

- `stamp(ch, x, y, size, color, opacity=1.0, **font)` — 
- `stamp_rot(ch, x, y, size, angle, color, opacity=1.0, **font)` — 同 stamp，但字繞自己的 em 方框中心轉 angle（弧度）。
- `dim_caption(x, y)` — 左下標題區、右下出處區的字淡化（0.2–1）。
- **class `BackPlate`** — 
  - `.construct()` — 
  - `.caption()` — 

## `combkit.draw.bang_dream_pal`

bang_dream_pal.py —— BanG Dream!（MyGO!!!!!、Ave Mujica）的 40 個調色盤，登記進 art_kit.PAL：

常數：`_NEW`、`BD`、`_MIXP`、`BD_MIX`、`_WHO`、`BD_OUTFITS`、`BD_MIXES`

- `check(verbose=True)` — 
- `swatch_sheet(out, names=None, w=1920, h=1600)` — 每個調色盤一列：左邊是底色漸層與角色、衣服，右邊是主色方塊（下面小格是立繪取到的原色，依 hair、eye、cloth 順序）。

## `combkit.draw.billi_art`

billi_art.py —— 撞球軌跡（billiart）的畫法：純色底、無光暈。

常數：`_NEW`

- `trail_counts(P, box, W, H, step=0.5)` — P：(n, 2) 折線；step：取樣間距（像素）。回傳 (H, W) 的計數。
- **class `BilliPlate`** — 
  - `.paths(fr, name, items=(), polys=(), rings=(), dots=(), base=None, top=())` — 同一個畫框的東西一次畫進同一張點陣圖（分開畫的話，後畫的不透明底會蓋掉先畫的）。順序：
  - `.field(fr, name, make)` — make(W, H) → (H, W, 3) 的 0–255 陣列（W、H 是畫框的 4K 像素大小）。

## `combkit.draw.bm_pal`

bm_pal.py —— 以《Black Mesa》（黑山）19 個主線章節的地圖截圖為靈感的 19 個調色盤，登記進 art_kit.PAL。

常數：`_NEW`、`BM`、`BM_CHAPTERS`

- `check(verbose=True)` — 
- `swatch_sheet(out, names=None, w=1920, h=1440)` — 每個調色盤一列色票（names 預設全部 19 個）：左邊是底色漸層與章名，右邊 7 個顏色方塊（下面是截圖統計到的 6 個顏色，小格）。

## `combkit.draw.bounded_variation_draw`

bounded_variation_draw.py（由 apostol_ma 的 codes\utils\ma_bv_draw.py 同步）—— Apostol 第 6 章的畫圖元件（ManimGL 1.7.2；場景記作 BD：from combkit.draw import bounded_variation_draw as BD）

常數：`GRAPH_COLOR`、`PART_COLORS`、`V_COLOR`、`D_COLOR`、`P_COLOR`、`N_COLOR`、`POLY_COLOR`、`OK_COLOR`、`BAD_COLOR`、`NA_COLOR`、`GRID_COLOR`、`CHORD_COLOR`

- `tex(s, size=30, color=WHITE)` — 
- **class `VariationMeter`** — 
  - `.fit_meter(v_max, top=2.5)` — 
  - `.partition(P, colors=None)` — 
  - `.meter(P, x=None, colors=None, width=0.32, font_size=24)` — 
  - `.meter_line(value, text=None, color=V_COLOR, x=None, half=0.45, font_size=22)` — 
- `jump_graph(axes, f, jumps, x0, x1, f_left=None, color=GRAPH_COLOR, width=4, n=200, radius=0.06)` — 
- **class `BVBoard`** — 
  - `.fill_now(cells)` — 
  - `.fill_anim(cells, lag_ratio=0.06)` — 
  - `.cell_box(row, col, color=YELLOW)` — 
  - `.row_box(row, color=YELLOW)` — 
  - `.col_box(col, color=YELLOW)` — 
  - `.reason(row, col, font_size=24)` — 
- **class `PathPlot`** — 
  - `.point(t)` — 
  - `.dot(t, color=WHITE, radius=0.06)` — 
  - `.polygon(ts, color=POLY_COLOR, width=3, radius=0.055)` — 
- `time_line(a, b, ts, width=5, labels=None, color=POLY_COLOR, font_size=22)` — 參數區間 [a, b]（a、b 是 float）與分割點 ts；labels = 端點標籤（TeX 字串兩個，預設 a、b 的數值）。

## `combkit.draw.braid_art`

braid_art.py —— 辮與結（braidart）的畫法：辮子與結畫成有缺口的平面緞帶（上股的外圈是底色，切開下股）、

常數：`_I3`

- `tube(ras, P3, R, s, c, rgb, w=5.0, rim=2.5, rim_rgb=(0, 0, 0), shade=0.35, closed=True, rim_drop=0.12)` — hedge_art.tube_splat 的改版：外圈（rim）的深度再降 rim_drop（場景單位），
- `ribbon(ras, P, rgb, w=5.0, rim=3.0, rim_rgb=(0, 0, 0), shade=0.0, closed=False, rim_drop=0.03)` — 平面緞帶：交叉處上下差 2h（h 約 0.06），所以 rim_drop 取小一點。
- `dots(ras, x, y, z, rgbs, rad=3.0)` — 
- `seifert_rgb(X, Y, w, c, r_out, dr, tones, front, back, bg, frac=1.0)` — X、Y：像素中心的場景座標。w：辮子字詞（不壓縮欄，每個交叉一欄）。frac：交叉只占欄的中間這一段
- **class `BraidPlate`** — 
  - `.ras_panel(name, box, build, ss=2)` — 

## `combkit.draw.bubble_droste`

bubble_droste.py —— 兩張「想事情」的圖互相塞進對方的對話氣泡，無限嵌套（德羅斯特效應）的靜止圖與無縫循環 GIF。

- **class `Pic`** — 一張圖：mipmap 金字塔（premultiplied RGBA，float32）與氣泡重心。
  - `.alpha(xy)` — 原圖座標 xy（N×2）的 alpha（最近鄰；圖外 = 1）。
  - `.sample(x, y, spacing)` — 在原圖座標 (x, y) 取樣；spacing = 每個輸出像素對應幾個原圖像素（選 mipmap 層）。圖外當白色不透明。
- `bubble_center(alpha, bbox=False)` — 透明區（alpha < 0.5）裡最大的連通塊 = 氣泡內部；回傳它的重心 (x, y)（bbox=True 時再加外框 (x0, x1, y0, y1)）。
- **class `Droste`** — pics = [A, B]：A 的氣泡放 B、B 的氣泡放 A。scale = S，anchor = P（客圖上對準氣泡中心的點，原圖座標）。
  - `.auto(cls, pics, scale=0.38, min_loop=0.55, step=10.0)` — 自動選 anchor P（任意兩張「氣泡內透明」的圖都能用）：
  - `.to_guest(host, xy)` — 
  - `.to_host(host, xy)` — 
  - `.fixed_point(start=0)` — A→B→A 兩層合成的相似變換的固定點（在 start 圖的座標）。
  - `.render(window, size, start=0)` — window = (x0, y0, side)：start 圖座標裡的正方形視窗；輸出 size×size 的 RGB uint8。
  - `.see_through(start, xy)` — xy（start 圖座標）是否透過兩層氣泡看到第 2 層：start 透明，而且換到客圖後也透明。
  - `.loop_window(start=0, samples=64)` — 可以無縫循環的最大視窗 W*（固定點在視窗裡的相對位置和整張圖一樣）：
  - `.frame(t, size, start=0, window=None)` — 循環的第 t 幀（0 ≤ t < 1）：視窗從 W*（loop_window）往固定點縮 S^(2t) 倍；t = 0 與 t = 1 相同。
- `save_gif(frames, out, fps=25, colors=256)` — 
- `save_gif_small(frames, out, fps=25, limit_mb=5.0, side=640)` — 同 save_gif，但把幀縮小到檔案小於 limit_mb（MB）：從邊長 side 起，每次縮 12%，直到夠小。幀數不變，循環照樣無縫。
- `make(a_path, b_path, out, scale=0.38, anchor=None, still=2000, size=800, frames=72, fps=24, gif=True, stills=True, big=True, small=True, limit_mb=5.0)` — 一次做完：out/still_a.png、still_b.png（整張圖）、loop.gif（往裡放大）、loop_out.gif（往外拉遠），
- `demo_pics(n=400)` — 兩張合成的測試圖：白底、左上透明橢圓氣泡（深色外框）、右下一個彩色圓臉。
- `check(verbose=True)` — 

## `combkit.draw.bunny`

球形兔子（荷蘭兔花色），給 ManimGL 用的假 3D。做法和 combkit/draw/manta.py 一樣：

常數：`TAU`、`BUNNY_COLORS`、`HEAD_C`、`HEAD_R`、`EYE_DIR`、`NOSE_DIR`、`BAT_BASE`、`BAT_RIBS`、`TRAGUS`、`QUAD_POLY`、`BODY_C`、`BODY_R`

- `body_pattern(d, C)` — 身體：胸前白，從正面看兩側一圈灰、頭後面那一圈也灰。d：(N, 3) 單位方向。
- `body_field(d)` — 身體花紋的有號場：> 0 灰、< 0 白（白色區：|x| < 0.56、z > 0.07、y < 0.58）。
- `head_field(d)` — 頭花紋的有號場：> 0 灰（眼罩、後腦）、< 0 白（鼻樑上窄下寬、下巴）。
- `head_pattern(d, C)` — 頭：白鼻樑（上窄下寬）、兩眼周圍灰色眼罩、下巴白、後腦灰。
- `bat_width(u, W=BAT_W)` — 耳朵的半寬：耳根寬、圓圓的，往上收成尖的耳尖；耳根最底下收攏（埋在頭裡）。
- `bat_field(D)` — 蝙蝠耳朵花紋的有號場：> 0 灰（外側、邊緣、耳尖）、< 0 膜（內側，越往上越窄）。
- `bat_pattern(d, C)` — 
- `bat_frame(side, lift=0.0, swivel=0.0)` — 耳朵的座標架（頭的局部座標）：耳根點 base、往外的寬度軸 e1、往上的軸 up、內側朝向 e3。
- `bat_ear_points(D, frame, tragus=False)` — 單位球網格點 D → 耳朵表面（頭的局部座標）。外側的邊比內側寬、耳根外側有一個缺口（對耳屏），
- `bat_rib_dirs(u0, n=7)` — 一條橫紋（膜上的皺褶）在單位球上的方向：高度 u0、兩端往下垂一點，只在膜的範圍內。
- `default_parts(ears='bunny')` — 部位清單。parent：'body' 或 'head'（頭的局部座標以頭中心為原點）；cull：要躲在哪些實心部位後面不畫。
- `split_quad(f)` — 四個角的場值 f（> 0 一邊、<= 0 另一邊）→ (正的多邊形清單, 負的多邊形清單)。
- `clip_outside(pts, g)` — Sutherland–Hodgman：只留多邊形裡 g <= 0（露在外面）的部分，邊上用線性內插找 g = 0 的點。
- **class `Room`** — 牆、踢腳板、地板。地平線（牆腳）跟著兔子的相機算，所以要把 Room 傳給 Bunny。
  - `.place(y_base, y_top)` — 
- **class `Bunny`** — 
  - `.add_driver(fn)` — 
  - `.cam_rot()` — 
  - `.project(W)` — 
  - `.body_to_world(P)` — 
  - `.head_rot()` — 
  - `.part_faces(p)` — 一個部位目前的面：(身體座標的四角 (F,4,3)、身體座標的法向量 (F,3)、要畫的面 mask、
  - `.bat_frame(side)` — 目前的耳朵座標架：ears 追蹤器豎起耳朵；auto 時兩耳各自慢慢左右轉（swivel 倍數）。
  - `.bat_ribs(p, vis)` — 膜上的橫紋：頭的局部座標的短線段清單，只留落在「看得到的面」上的段。
  - `.mouth_lines()` — 嘴：鼻子下面一條短線，再分成左右兩撇（頭的局部座標，貼在頭表面）。
  - `.refresh()` — 
- `check(verbose=True)` — 

## `combkit.draw.catalan_art`

catalan_art.py —— 卡塔蘭物件的平面藝術（catart）：純色底、無光暈，畫面只有色塊與細線。

常數：`BOX_Y`

- `at(x, y=0.0)` — 作品框的座標（中心在原點）→ 畫面座標。
- **class `FlatPlate`** — 純色底、底部一行字；不用 background() 的漸層與雜訊。
  - `.construct()` — 
  - `.caption()` — 
- `poly(pts, color, stroke=None, sw=0.0, opacity=1.0)` — 
- `polygon_xy(m, c, r, start=np.pi / 2)` — 逆時針由頂端開始的 m 邊形頂點。
- `tri_tile(m, D, c, r, cols, bg)` — 
- `mountain_tile(word, c, cw, ch, color)` — 
- `arc_tile(word, c, cw, ch, cols, k=56)` — 半圓由外到內畫，後畫的蓋住前畫的，就成了套疊的色帶。
- `nc_tile(n, B, c, r, cols, ring)` — 
- `mondrian_tile(tree, c, cw, ch, cols, line, sw=1.6)` — 
- `poly_tile(cells, c, u, color, bg)` — 
- `loom_image(n, stops, path, sx=3, sy=100)` — stops[h] 是高度 h 的顏色；輸出 RGB PNG。字依字典序排，U 在 D 前。

## `combkit.draw.cdraw`

cdraw.py —— freed_cs 專用的畫圖小件（ManimGL 1.7.2；通用的座標圖在 utils\mdraw.py）

常數：`COLORS`

- **class `PhaseDial`** — ℝ/ℤ（= 單位複數 e^{2πiS}）的刻度盤。
  - `.point(S, scale=1.0)` — 
  - `.dot(S, color=COLORS['action'], radius=0.08)` — 
  - `.needle(S, color=COLORS['action'], width=4)` — 
  - `.spiral(S0, S1, color=COLORS['action'], width=3, gap=0.1, n=200)` — 
- **class `SurfaceSketch`** — 曲面簡圖：膠囊形本體、genus 個洞、tubes 根往上的管子（管口橢圓是邊界圓）。
- `surface_sketch(genus=0, tubes=0, **kwargs)` — 
- `check()` — 

## `combkit.draw.chaos_art`

chaos_art.py —— 混沌與碎形的平面藝術（chaosart）：密度圖、逃逸時間圖畫成平面色階；純色底、無光暈。

- `tone(H, gamma=1.0)` — 
- `equalize(v, mask=None)` — 直方圖等化：v 在 mask 裡的排名 → [0, 1]（色階分階時每一階的面積差不多）；mask 外是 0。
- `density_png(H, stops, path, bands=0, gamma=1.0, eq=False)` — eq=True：非空的格子改用直方圖等化（再取 gamma 次方），稀疏與稠密的地方都分得出好幾階。
- `tinted_png(H, col, bg, path, gamma=1.0, bands=0)` — col：(W, 3) 每欄一色，或 (H, W, 3) 每格一色。
- `rgb_png(rgb, path)` — 
- `curve(z, c, s, color, width=1.0, closed=False)` — 
- **class `ChaosPlate`** — 

## `combkit.draw.chladni_art`

chladni_art.py —— 對稱的節線（chladniart）的畫法：Chladni 板上的沙（節線附近的亮度 ∝ exp(−(F/σ)²)）、三角格上的模態內插；

- `sand_rgb(F, plate, sand, sigma, bg)` — 
- `lattice_field(xy, v, X, Y, inside)` — 
- **class `ChladniPlate`** — 

## `combkit.draw.class_art`

class_art.py —— 類數與二次型（classart）的畫法：純色底、無光暈。

常數：`_NEW`、`PX`

- `dots_png(fr, path, layers, bg, ss=2)` — 
- `splat_png(fr, path, layers, bg, ss=2, base=None)` — base：可以是函數 base(W, H) → (H, W, 3) 的底圖（超取樣的大小），點蓋在它上面。
- `density_rgb(fr, P, W, H, col, bg, gamma=0.7)` — 點的個數（每個超取樣像素）取 log 後正規化，由底色往 col 混：(H, W, 3)。
- `disk_lines(X, Y, fill, line, bg, eps=0.022, rmax=0.999)` — 圓盤：模群基本區域複本的邊（雙曲距離 < eps 的像素畫成 line），內部 fill，圓外 bg。
- **class `ClassPlate`** — 
  - `.dots(fr, name, layers, ss=2)` — 
  - `.splat(fr, name, layers, ss=2, base=None)` — 

## `combkit.draw.cover_art`

cover_art.py —— 覆疊空間的花窗（coverart）的畫法：大量的線段用 Pillow 在超取樣的畫布上畫（Cayley 樹、測地線、弦），

常數：`PX`

- `pil_canvas(fr, ss=2, bg=(0, 0, 0))` — 
- `pil_save(img, path, ss=2)` — 
- `disk_geodesic(z1, z2, m=32)` — 圓盤裡 z1 到 z2 的測地線。端點在圓上時（|z| = 1）用和單位圓正交的圓弧；兩點和原點共線時是直線。
- `schreier_mob(plate, perms, cols, c, r, width=3.0, vr=0.07, head=0.09)` — perms：每個字母的排列（tuple）；cols：對應的顏色。
- **class `CoverPlate`** — 
  - `.pil(fr, name, draw_fn, ss=2)` — 

## `combkit.draw.cycle_art`

cycle_art.py —— 極限環套娃（cycleart）的畫法：相平面的色帶點陣（2 倍超取樣）＋向量細線；純色底、無光暈。

- **class `Frame`** — 
  - `.scale()` — 
  - `.to(P)` — 
  - `.pix()` — 
  - `.grid(ss=2)` — 
  - `.png(rgb, path, ss=2)` — 
- `fit_frame(P, c, w, h, pad=0.05)` — 
- `region_rgb(idx, cols, bg)` — 
- `band_field(F, cols, lo=None, hi=None, bands=0)` — 
- `smooth_up(F, shape, order=3)` — 
- `dashed(P, color, width=2.0, dash=0.09, gap=0.07, closed=False, opacity=1.0)` — 
- `ring_mob(c, r, color, width=1.5, opacity=1.0)` — 
- **class `CyclePlate`** — 

## `combkit.draw.delay_art`

delay_art.py —— delayart（記憶的方程）的畫法：純色底、細線、無光暈。

常數：`_NEW`

- `dashes(fr, P, col, w=1.0, on=0.08, off=0.06)` — 折線 P（資料座標）→ 虛線段 items；on/off 用畫面單位。
- `clip_box(P, box)` — 回傳 P 在 box = (x0, x1, y0, y1) 裡的連續段（各段至少 2 點）。
- `ticks_x(xs, y, h, col, w=1.0)` — 
- `ticks_y(ys, x, h, col, w=1.0)` — 
- **class `DelayPlate`** — 
  - `.label(s, xy, color=None, size=20, opacity=0.9)` — 
  - `.ridges(fr, name, curves, fill, w=1.4)` — curves = [(點 (n, 2), 線色)]，由先到後畫：每條先把它下方（到畫框底）用 fill 填滿，再描線，所以後畫的蓋住先畫的。

## `combkit.draw.derivatives_draw`

derivatives_draw.py（由 apostol_ma 的 codes\utils\ma_deriv_draw.py 同步）—— Apostol 第 5 章的畫圖元件（ManimGL 1.7.2；場景記作 DD：from combkit.draw import derivatives_draw as DD）

常數：`GRAPH_COLOR`、`SECANT_COLOR`、`TANGENT_COLOR`、`POINT_COLOR`、`OK_COLOR`、`BAD_COLOR`、`INF_COLOR`、`NA_COLOR`、`GRID_COLOR`、`TAYLOR_COLORS`

- `tex(s, size=30, color=WHITE)` — 
- `line_through(axes, x0, y0, slope, x_lo, x_hi, color=SECANT_COLOR, width=3)` — 
- **class `SecantLens`** — 
  - `.secant(x, x_lo=None, x_hi=None, color=SECANT_COLOR)` — 
  - `.tangent(slope=None, half=None, color=TANGENT_COLOR)` — 
  - `.zoom_box(half, size=2.2, color=GRAPH_COLOR)` — 
- `zoom_box(f, c, half, size=2.2, color=GRAPH_COLOR, unit=1.0, n=600)` — 
- `tangent_at_param(axes, X, Y, dX, dY, t, half=0.6, color=TANGENT_COLOR, width=4)` — 
- **class `DiffBoard`** — 
  - `.fill_now(cells)` — 
  - `.fill_anim(cells, lag_ratio=0.06)` — 
  - `.cell_box(row, col, color=YELLOW)` — 
  - `.row_box(row, color=YELLOW)` — 
  - `.col_box(col, color=YELLOW)` — 
  - `.reason(row, col, font_size=24)` — 

## `combkit.draw.design_art`

design_art.py —— 有限幾何與組合設計（designart）的畫法：純色底、無光暈。

常數：`_NEW`

- `circle_points(n, c, r, start=math.pi / 2)` — 
- `arc3(p, q, r, m=48)` — 
- **class `DesignPlate`** — 
  - `.tri(P, color, opacity=0.3, stroke=None, width=1.2)` — 

## `combkit.draw.ds_draw`

ds_draw.py —— Lynch《Dynamical Systems with Applications using Python》全書共用的畫圖元件（ManimGL 1.7.2）。

常數：`STABLE_COLOR`、`UNSTABLE_COLOR`、`SADDLE_COLOR`、`CENTER_COLOR`、`FIELD_COLOR`、`NULL_X_COLOR`、`NULL_Y_COLOR`、`ORBIT_COLORS`、`ORBIT3D_COLORS`、`REGION_COLORS`、`PREY_COLOR`、`PRED_COLOR`、`FLUX_IN_COLOR`、`FLUX_OUT_COLOR`、`SURF_COLORS`、`FISH_COLORS`、`RULER_COLOR`、`_ORIGIN_OWNER`、`STRIKE_COLOR`、`STEEL_COLOR`、`MAGNET_COLORS`、`COIN_COLORS`、`PUMP_COLOR`、`DRAIN_COLOR`、`LAKE_COLORS`、`SPECIES_COLORS`、`CURRENT_COLOR`、`SCOPE_COLOR`、`HISTORY_COLOR`、`PAST_COLOR`、`NOW_COLOR`、`BIRTH_COLOR`、`SURVIVE_COLOR`、`HARVEST_COLOR`、`AGE_COLORS`、`FOLD_COLORS`、`FRAC_VERSION`、`FRAC_CACHE`、`INSIDE_COLOR`、`BASIN_COLORS`、`_FRAC_STOPS`、`UP_COLOR`、`DOWN_COLOR`、`FRACTAL_COLOR`、`WEIGHT_COLOR`、`CELL_COLOR`、`SIGNAL_COLOR`、`SPEC_COLOR`、`MASK_COLOR`、`EDGE_COLOR`、`CONTROL_COLOR`、`KICK_COLOR`、`DRIVE_COLOR`、`RESPONSE_COLOR`、`AUX_COLOR`、`NEURON_COLOR`、`POS_COLOR`、`NEG_COLOR`、`TARGET_COLOR`、`ON_COLOR`、`OFF_COLOR`、`IN_COLOR`、`OUT_COLOR`、`IDLE_COLOR`

- **class `PhasePlane`** — 
  - `.c2p(x, y)` — 
  - `.field(f, n=12, color=FIELD_COLOR, length=0.7, opacity=(0.25, 0.75))` — 
  - `.orbit(pts, color=ORBIT_COLORS[0], width=3, k0=0, nmax=2000)` — 
  - `.orbit_from(f, x0, t_end, color=ORBIT_COLORS[0], back=0.0, n=1500, width=3)` — 
  - `.nullcline(f, which, color=None, dashed=True, width=2.5)` — 
  - `.line_through(p, v, color=WHITE, width=2.5)` — 
  - `.equilibrium(p, kind, radius=0.09)` — 
  - `.eigenline(p, v, outward, color=None, n_arrows=2, width=3)` — 
  - `.short_eig(p, v, outward, L=0.6, width=3)` — 
  - `.matrix_anim(M, mob, **kwargs)` — 把 mob 照數學座標的線性映射 M（2×2）變形、以本平面的原點為中心 -> ApplyPointwiseFunction 動畫
  - `.flow_dots(trajs, color=WHITE, radius=0.05)` — 
  - `.flow_grid(f, n=6, t_end=3.0, color=WHITE, radius=0.045, back=0.0, npts=400)` — 「流動感」：n×n 個格點（格子中心）各自沿預先算好的軌跡移動 -> (dots, tracker)；
- **class `TraceDetMap`** — 
  - `.c2p(T, D)` — 
  - `.dot(T, D, color=YELLOW, radius=0.09)` — 
  - `.move_dot(dot, T, D)` — 
- **class `TimeSeries`** — 
  - `.c2p(t, x)` — 
  - `.curve(ts, xs, color=YELLOW, width=2.5, clip='break', minmax=False)` — clip="break"：超出 x 範圍就斷開（邊界上補內插點）；clip="clamp"：舊行為，壓在邊界上。t > t_max 的部分丟掉。
- `movable_line(plane, a, b, c, color=WHITE, width=3, dashed=False, num_dashes=None)` — 直線 ax + by = c（截在框內）；a、b、c 是 ValueTracker／函式時加 updater，每格重算端點。
- `tracked_dot(plane, func, color=YELLOW, radius=0.08)` — 跟著 func() = (x, y) 走的點（例：兩條可移動零斜線的交點）；出框時隱形。
- `contour(plane, F, levels, color=WHITE, width=2.5, n=301)` — F(X, Y) 在 plane 框內的等高線（contourpy）；每個 level 一個 VGroup（.level 記下值）。非有限值（例 ln 0）遮掉。
- **class `PopulationPlot`** — 族群的時間圖：兩條曲線（獵物綠、掠食者紅）＋右上角圖例。縱軸從 0 開始。
  - `.c2p(t, y)` — 
  - `.curve(ts, ys, which=0, width=2.5, color=None)` — 
  - `.curves(ts, X, width=2.5)` — 
  - `.grow(ts, X, tracker, width=2.5, radius=0.06)` — 隨 tracker（0→1）長出來的兩條曲線＋曲線頭上的兩個點；第 k 點 = round(tracker·(N−1))（和 flow_dots 相同）。
- `inbox_run(pts, k0, lim)` — 含第 k0 點、連續落在 [−lim, lim]²（lim 是數字）或 lim = ((x0,x1),(y0,y1)) 內的那一段點列（給 flow_dots）。
- `short_eig(plane, p, v, outward, L=0.6, width=3)` — 特徵向量的一小段（±L，數學座標）＋兩個方向箭頭；eigenline 畫滿整個框太長時用。
- `fix_xlabel(plane)` — 橫軸名稱改放在軸的右端外側（不壓到最後一個刻度數字）。
- `stack_label(tdm, key, pos, split=3, font_size=20)` — 把 TraceDetMap 的一個中文標籤換成兩行（小地圖裡一行放不下時），放在數學座標 pos。
- `check_labels(tdm, avoid_D=None, gap=0.08)` — assert：每個中文標籤的四個角都在自己的區與範圍內、離開軸名 T、D，且（給了 avoid_D 時）不碰 D = avoid_D 的水平線。
- `sci_tex(v, digits=2)` — 數字 -> LaTeX：0.001 ≤ |v| < 1000 用一般小數（最多 digits+1 位有效數字），其餘 a×10^k。
- `nice_max(v)` — ≥ v 的好看的數：{1, 1.5, 2, 3, 4, 5, 6, 8, 10} × 10^k。
- `minmax_thin(ts, xs, nmax=1500)` — 長時間序列降頻：切成 nmax/2 格，每格留最小值與最大值（依時間順序），振盪的包絡線不會被均勻抽樣吃掉。
- **class `PhaseLine`** — 一維相線：ṙ 對 r 的圖＋軸上的箭頭與平衡點記號（所有零件都是子物件，見檔頭）。
  - `.c2p(r, y)` — 
  - `.slope_line(r, L=0.5, color=WHITE, width=3)` — 
  - `.bead(X, tracker, color=YELLOW, radius=0.09)` — 第 2 章：相線上的珠子。X (N,) 是 r 的陣列（先算好），tracker 0→1 走完；超出 r_range 的部分停在邊上。淡出前 clear_updaters。
- `flux_box(plane, rect, F, n=5, length=0.34, width=3)` — 矩形四邊的向量箭頭（依序 top、right、bottom、left），向內綠、向外紅。每一邊 .inward、.normal（向內為負）。
- `flux_curve(plane, pts, F, n=16, length=0.3, width=3)` — 閉曲線上的向量箭頭：VGroup(曲線, 箭頭們)，.normal（向內為負）、.inward、.outward。
- `ring_region(plane, outer, inner, color=YELLOW, opacity=0.2, stroke=2.5)` — 外圈 outer、內圈 inner 之間的區域：VGroup(填色, 外邊, 內邊)。填色是一個多邊形，外圈走完經一條零寬度的縫走內圈（反方向）。
- `annulus(plane, r1, r2, color=YELLOW, opacity=0.2, center=(0.0, 0.0), stroke=2.5, n=180)` — 
- **class `Compass`** — 沿閉曲線走的指南針（定義 5.9）：指針＝向量場方向，累加的轉角 ΔΘ / 2π 就是指標。
  - `.delta()` — 
  - `.turns()` — 
  - `.readout(font_size=30, color=YELLOW, num_decimal_places=2)` — 
  - `.dial(center, radius=0.75, ring_color=WHITE, needle_color=YELLOW)` — 固定在畫面上的大指南針（和小的同步）：VGroup(圓, 四個刻度, 指針)。
- **class `ErrorPlot`** — 誤差的時間圖：縱軸 ±y_max，刻度用 sci_tex（小到 10⁻⁶ 也能看）。
  - `.curve(ts, xs, color=YELLOW, width=2, clip='break', minmax=True)` — 
  - `.mark_max(ts, e, color=YELLOW, font_size=20, name='\\max|e|')` — 最大誤差的位置（點）＋標籤（框的右上方外側，不壓曲線）。
- `envelope(plot, ts, R, color=YELLOW, width=2.5, dashed=False)` — 時間圖上的 ±R(t)：VGroup(上, 下)。
- `grow_curve(plot, ts, xs, tracker, color=YELLOW, width=2.5, dot=True, nmax=1500)` — 隨 tracker 長出來的曲線（可選曲線頭上的點）；只有 VMobject 的點在變，長時間圖也不慢。出範圍的值壓在邊界上（只用在畫得下的資料）。
- **class `Pendulum`** — 
  - `.bob_point(theta)` — 
  - `.set_theta(theta)` — 
- **class `SurfacePlot`** — 
  - `.set_view(theta=None, phi=None)` — 
  - `.spin(theta_tracker, phi_tracker=None)` — 
  - `.z_of(x, y)` — 
  - `.point(x, y, z=None)` — 
  - `.curve(pts, color=YELLOW, width=3)` — 
  - `.floor(levels, color=GREY_B, width=1.5)` — 
  - `.box_axes(labels=('x', 'y', 'z'), font_size=24, color=GREY_B)` — 
- `surface_ball(surf, x=None, y=None, X=None, tracker=None, radius=0.1, color=YELLOW)` — 
- `level_set(plane, F, c, color=WHITE, width=2.5, n=301, dashed=False)` — 
- `region(plane, pts, color=YELLOW, opacity=0.2, stroke=2.5)` — 
- `basin_stripes(plane, xs, ys, L, colors=None, opacity=0.35, labels=None)` — 
- `epsilon_delta(plane, p, eps, delta, eps_color=UNSTABLE_COLOR, delta_color=STABLE_COLOR, font_size=26)` — 
- **class `AreaPatch`** — 
  - `.area()` — 
- **class `Readout`** — 
- `track_value(X, F, tracker)` — 
- **class `LiveMarks`** — 隨參數移動、出現、消失的平衡點記號。func() -> [((x, y), kind), …]；kind 開頭 stable 實心、unstable 空心、saddle／semistable 半填。
  - `.refresh_marks()` — 
- **class `BifurcationDiagram`** — 分岔圖（PhasePlane 的子類別，所以 .c2p、.orbit、.line_through、.equilibrium 都能用）。橫軸是參數。
  - `.curve(pts, stable=True, color=None, width=3.5, tracker=None, direction=1)` — (μ, x) 點列 -> 一條 VMobject：穩定實線、不穩定虛線。給 tracker 就隨 tracker 畫出來（direction = 1：μ ≤ 走過的最大值才顯示；−1：μ ≥ 走過的最小值），
  - `.branch(fn, domain, stable=True, n=240, **kw)` — fn(μ) -> x（向量化）在 domain 上的一支 -> VMobject（其餘參數同 .curve）。
  - `.cursor(tracker, color=YELLOW, width=2)` — 跟著 tracker 的鉛直線。
  - `.marks(eqs, tracker, n=3, radius=0.08)` — eqs(μ) -> [(x, kind), …]（ds_bifur.sn_eqs 之類）：分岔圖上跟著游標走的記號 -> LiveMarks。
  - `.band(mu0, mu1, y0=None, y1=None, color=STABLE_COLOR, opacity=0.2)` — 一塊矩形（SNIC 的環用）。
- **class `ParamSlider`** — 一條參數軸＋游標＋讀數：.tracker（ValueTracker）驅動別的物件；.line（NumberLine）、.knob、.label、.number。
  - `.to(v)` — 
- **class `MovingGraph`** — Program 07a：ẋ 對 x 的曲線隨 tracker 重畫，零點的實心空心記號、軸上的箭頭跟著動（PhaseLine 的子類別，.axes、.axis_labels、.c2p、.graph、.marks、.arrows 同名）。
  - `.current_roots()` — 
- **class `LiveField`** — 隨 tracker 變的向量場：整個場只有一條 VMobject（每支箭頭 3 段直線），每格只重算點陣列，不建 Arrow 物件。
  - `.refresh_field()` — 
- **class `FlowStreaks`** — 在隨 tracker 變的向量場裡流動的短線（給相圖「活」的感覺；只有一條 VMobject，n ≤ 80）。f 同 LiveField；每條短線活 life 秒後在框內隨機重生。
  - `.advance(dt)` — 
- `live_curve(plane, func, color=YELLOW, width=3)` — func() -> (N,2) 數學座標點列或 None（隱形），每格重畫的曲線（隨 μ 變的環）。
- **class `EigenPlane`** — 複數平面：.im_axis 是標亮的虛軸。.pair(func) 畫一對共軛特徵值（func() -> 上半的複數），Re < 0 藍、Re > 0 紅；回傳 VGroup(上, 下)，有 updater。
  - `.pair(func, radius=0.09)` — 
- **class `GridWarp`** — 一張格線依映射變形：phi(U, V) -> (X, Y)（向量化）；畫面位置＝(1 − t)(u, v) + t·phi(u, v)，t 是 tracker。超出 plane 框的部分不畫。
  - `.refresh_grid()` — 
- **class `CircleFlow`** — 圓上的一維流。thdot(th, p) 向量化；p 是 tracker 的值（或固定數字）；thetas(p) -> [(θ, kind), …]（平衡點）。θ 由右方量起、逆時針為正。
  - `.value()` — 
  - `.c2p(th, r=1.0)` — 
  - `.dot(Theta, tracker, radius=0.1, color=YELLOW)` — 
- **class `HysteresisPath`** — 點沿 ds_bifur.sweep 的 path (N,2) 走（tracker 0→1）：.trail 走過的線、.dot、.arrows（每個跳點一支箭頭，走到才出現）。一跳佔 jump_steps 格，看得清楚。
- **class `BentRuler`** — 壓直尺（乾草叉的故事）：中心線 y = a cos(πs/L)，a 是撓度（正＝往上）。給 tracker 就用 amp(值) -> a 更新（例：lambda m: 0.5*np.sqrt(max(m, 0.0))）；否則 .set_amp(a)。
  - `.set_amp(a)` — 
- **class `FishIcon`** — 湖裡的魚（自己畫的）：func() -> 族群 x，顯示 round(n·x/x_max) 條（x > 0.0005 時至少 min_fish 條）。width×height 的橢圓湖（center 畫面座標）；魚自己游（updater，dt）。
  - `.swim(dt)` — 
- `time_color(values, colors=ORBIT3D_COLORS, opacity=1.0)` — values (N,) -> (N,4) 的 rgba：線性對應到 colors 的漸層（給 Curve3D 的 values）。
- **class `Space3D`** — 三維視窗：見檔頭 docstring。內部座標：資料 → 各軸縮放到 size、以框的中心為原點；再由 View3D 的矩陣投影。
  - `.to3(P)` — (N,3) 資料 -> (N,3) 內部座標。
  - `.c2p(x, y, z)` — 
  - `.set_center(center)` — 
  - `.spin(rate=6.0)` — 每秒轉 rate 度（繞 z 軸）。pause、play 期間都會轉；spin(0) 停。
  - `.follow(theta_tracker=None, phi_tracker=None)` — 
  - `.set_view(theta=None, phi=None)` — 
  - `.attach(m)` — 
  - `.curve(pts, color=YELLOW, width=2.5, **kw)` — 
  - `.dots(P, color=YELLOW, radius=0.03, **kw)` — 
  - `.line(a, b, color=WHITE, width=2.5, opacity=1.0)` — 
  - `.label(p, tex, font_size=22, color=WHITE, raw=False, shift=ORIGIN, fade=None)` — Tex 跟著資料點 p 走（字本身不轉）。raw=True 時 p 已是內部座標。
  - `.point(p, color=YELLOW, radius=0.07, fade=None)` — 
  - `.mark(p, kind, radius=0.08, fade=None)` — 平衡點記號（kind 同 PhasePlane.equilibrium）。不做遮擋：永遠畫在曲線上面（要 mark 在 curve 之後建立）。
  - `.mover(X, tracker, color=YELLOW, radius=0.08)` — 沿 (N,3) 點列走的點；進度公式和 flow_dots 相同：第 round(tr·(N−1)) 點。
- **class `_OriginOwner`** — 
  - `.c2p(x, y)` — 
- **class `_Raw3D`** — 一條 VMobject 裝全部點：raw (M,3) 是內部座標的貝茲點陣列，sync 時整批投影。
  - `.reproject()` — 
  - `.sync(moved)` — 
- **class `_Lines3D`** — 
- **class `_Follow3D`** — 畫面上的小物件（字、點）跟著一個 3D 點。
  - `.sync(moved)` — 
- **class `_Mover3D`** — 
  - `.sync(moved)` — 
- **class `Curve3D`** — 三維折線（全部點在同一條 VMobject）。見檔頭 docstring。
  - `.grow(value=1.0)` — tracker 的動畫：self.play(curve.grow(), run_time=8, rate_func=linear)。
  - `.sync(moved)` — 
- **class `Dots3D`** — 一團點（全部在同一條 VMobject；每點三條短線疊成一個小圓）。見檔頭 docstring。
  - `.sync(moved)` — 
- **class `Surface3D`** — 曲面 z = F(x, y)，畫在 Space3D 裡（重用 SurfacePlot 的深度排序四邊形）。n 建議 ≤ 20×20（§7 的成本）。
  - `.sync(moved)` — 
- **class `Wire3D`** — 線框：runs 是資料座標的折線串列 [(N,3), …]，全部放在一條 VMobject。Wire3D.ellipsoid、Wire3D.cylinder、Wire3D.circle 是常用的形狀。
  - `.ellipsoid(cls, space, a, b, c, center=(0, 0, 0), n_lat=7, n_lon=8, n=48, **kw)` — 
  - `.cylinder(cls, space, r, z0, z1, center=(0, 0), n_lev=5, n_lon=12, n=60, **kw)` — 
  - `.circle(cls, space, r, z=0.0, center=(0, 0), n=120, **kw)` — 
- **class `RAxis`** — ParamSlider 的變形：一條參數軸，加上標記與色帶（L0805 的 r 軸）。
  - `.band(a, b, color=STABLE_COLOR, opacity=0.45, height=0.12)` — 
- **class `DataBox`** — 範圍不含 0 的座標框（Rössler 峰值圖、Lorenz 地圖）。見檔頭 docstring。
  - `.c2p(x, y)` — 
  - `.curve(pts, color=YELLOW, width=2.5)` — 
  - `.cursor(tracker, color=YELLOW, width=2)` — 
  - `.dots(pts, color=YELLOW, radius=0.05)` — 
- **class `ScatterImage`** — 大量的點畫成一張 PNG（numpy 直方圖）貼在 owner 的框上；可由左往右揭開。見檔頭 docstring。
  - `.reveal(s)` — 只顯示左邊 s（0–1）的部分：改四個角的位置與貼圖座標。
- **class `Beaker`** — 燒杯：顏色隨數值變。func() -> 0–1（或 tracker），0→colors[0]…1→colors[-1]。.liquid、.glass；.color_at(v)。淡出前 clear_updaters。
  - `.color_at(v)` — 
  - `.refresh_liquid()` — 
- **class `ChuaCircuit`** — Chua 電路（圖 8.13，自己畫）：由左到右 L、C₂、R（上邊）、C₁、N_R。.parts dict（"L"、"C2"、"R"、"C1"、"NR"，每個一條 VMobject，可 set_stroke 高亮）、.wires、.names、.nodes dict（"v1"、"v2" 畫面點）；.meter(func, label, node) -> Readout。
  - `.meter(func, label='v_1=', node='v1', font_size=26, color=YELLOW, offset=0.75 * UP)` — 
- **class `PiecewiseG`** — 三段折線 g(x) = cx + ½(d − c)(|x + 1| − |x − 1|)（式 (8.9)），畫在 PhasePlane 上。.curve、.kinks（x = ±1 的兩點）；.line_minus_x() 虛線 y = −x；.roots(color) 三個交點（x + g(x) = 0）；.g(x)。先放好 plane 再建。
  - `.g(x)` — 
  - `.line_minus_x(color=GREY_B, width=2.0)` — 
  - `.roots(color=WHITE, radius=0.08)` — 
- `to_screen(owner, P)` — 資料座標 (…, 2) -> 畫面點 (…, 3)；owner 有 c2p（PhasePlane、DataBox、BifurcationDiagram）。
- **class `PointCloud2D`** — 一大團點放在一條 VMobject（不是 DotCloud：這台不能用）。見檔頭 docstring。
  - `.from_points(cls, owner, P, tracker=None, color=STRIKE_COLOR, radius=0.012, sticks=1, **kw)` — P (n, F, 2) 或 (n, 2)：資料座標（D9.attractor 的形狀），放在 owner（PhasePlane、DataBox）的框上；tracker 0→1 走過 F 幀。先放好 owner 再呼叫。
- **class `SectionLine`** — 截面 Σ：一段亮線；軌跡隨 tracker 走，每穿過一次亮一個點，舊線變淡。見檔頭 docstring。
  - `.count()` — 
- **class `_Web`** — 
- **class `CobwebPlot`** — 返回映射 r_{n+1} = P(r_n)、對角線、蛛網；見檔頭 docstring。
  - `.P_now(r)` — 
  - `.map_curve(color=STRIKE_COLOR, width=3.5, n=300)` — 
  - `.diagonal(color=GREY_B, width=2)` — 
  - `.web(r0, n=8, tracker=None, color=WHITE, width=2.2)` — 蛛網：r0 是數字或無參數函式；tracker（0→1）一階一階畫出來；不給就全畫。P 隨參數 tracker 變時每格重算。
  - `.web_dot(web, color=YELLOW, radius=0.07)` — 
  - `.slope_value(r, e=1e-05)` — 
  - `.slope(r, L=0.5, color=UNSTABLE_COLOR, width=3.5)` — P 在 r 的切線小段（r 是數字或無參數函式；隨參數 tracker 更新）。
- **class `CircleMapDial`** — 單位圓上的點，一個一個落下。見檔頭 docstring。
  - `.c2p(turns)` — turns：圈數（0 在正右方、逆時針）。
- **class `TorusWire`** — 環面線框（資料座標：大圓在 xy 平面、半徑 R，小圓半徑 a）。見檔頭 docstring。
  - `.xyz(th, ph)` — 
  - `.winding(w1, w2, turns, n=2400, phase=0.0, **kw)` — 纏繞線：θ₁ = w1 t + phase、θ₂ = w2 t（t 由 0 到 2π·turns）-> Curve3D。kw 給 space.curve（color、width、tracker、dot…）。
  - `.cut(angle=0.0, color=STRIKE_COLOR, width=3.0, opacity=1.0, fade=None)` — 截面：環面在 θ₁ = angle 的切口（一個圓）-> Wire3D。
  - `.cut_points(w1, w2, n, angle=0.0, phi0=0.0)` — 纏繞線第 1…n 次穿過 θ₁ = angle（走 2π/w1 一次）的三維點 (n,3)；餵給 space.dots。
- **class `FrameFlip`** — 一串圖隨 tracker 換幀。images：ImageMobject（或路徑）的串列，都疊在同一個位置；tracker 0→1 走完。見檔頭 docstring。
  - `.from_points(cls, owner, P, tracker, color=STRIKE_COLOR, crossfade=True, fade=None, **kw)` — P (n, F, 2)：F 幀；每幀用 ScatterImage 畫成透明 PNG 貼在 owner 的框上（放暫存資料夾、檔名是內容雜湊，第二次不重畫）。
- **class `SectionPlot`** — 截面散點圖：sets 是 [(x, y), …] 或 [(x, y, 顏色), …]，每組一張圖；tracker 0→1 依序換（只有一組時 tracker 給 None）。
- `potential_contour(plane, V, levels, saddles=(), colors=None, E=None, E_color=STRIKE_COLOR, width=1.8, n=401)` — 位能等高線：V(X, Y) 向量化；levels 由小到大；colors 不給就由藍到黃。saddles 標成鞍點記號；E 給了就把那一層畫粗亮。-> VGroup，.lines、.saddles、.top。
- **class `SteelBeam`** — 圖 9.8(a)：懸臂鋼片在兩塊磁鐵之間，尖端的水平位移 = x·unit。見檔頭 docstring。
  - `.set_x(x)` — 
  - `.ghost(x, color=STRIKE_COLOR, width=3, opacity=0.9)` — 定格：x 那一瞬間的鋼片（一條靜止的線）。
- **class `StrobeLamp`** — 頻閃燈：tracker 0→1 之間閃 n 次。.level() 是目前的亮度 0–1。見檔頭 docstring。
  - `.level()` — 
- **class `MultiplierDisk`** — 複數平面、單位圓、半徑 inner 的圓（|μ| = √(e^{−kT})）與兩個會走的乘數。見檔頭 docstring。
  - `.circle_at(r, color=WHITE, width=2.5)` — 
  - `.track(mu, tracker, radius=0.09, trail=True, trail_width=1.8)` — mu (N,2) 複數：tracker 0→1 走（線性內插），裡面藍、外面紅。-> VGroup(點, 點[, 軌跡, 軌跡])。共軛時上半的是第一個。先放好再呼叫。
- **class `CoinStrip`** — 一排 n 格的正負色條（一條 VMobject 一色）。見檔頭 docstring。
  - `.cell(i)` — 第 i 格的中心（畫面點）。
- **class `Horseshoe`** — 方塊拉長、壓扁、摺成 U。見檔頭 docstring。
  - `.c2p(x, y)` — 
  - `.strips(intervals, axis='x', color=STRIKE_COLOR, opacity=0.6)` — 區間 (a, b) 的串列 -> 直條（axis="x"）或橫條（"y"）的 VGroup，畫在單位方塊裡。
  - `.cells(cells, color=STRIKE_COLOR, opacity=0.9)` — horseshoe_stage(n)["cells"] 的矩形 -> VGroup（≤ 256 個）。
- **class `FrameCurve`** — 一族曲線依 tracker 內插。見檔頭 docstring。
  - `.curve_now()` — 
- **class `CycleRings`** — 圓形的環隨 tracker 變化。見檔頭 docstring。
- **class `BudgetRing`** — 沿圓的能量收支。見檔頭 docstring。
  - `.totals()` — 
- **class `BudgetBar`** — 收支長條。見檔頭 docstring。
- **class `PolyRow`** — 多項式一項一個 Tex。見檔頭 docstring。
  - `.mark(i, color=YELLOW)` — 
  - `.box(i, color=YELLOW, buff=0.06)` — 
- **class `LedgerRows`** — 一列列多項式由上往下。見檔頭 docstring。
- **class `SlopeField`** — 斜率場：整個場只有一條 VMobject（每格一小段直線，比箭頭便宜；解沒有方向之分時用它）。見檔頭 docstring。
- **class `ArrowWalker`** — 全章主線：順著解走、拖出線的小箭頭。見檔頭 docstring。
  - `.k()` — 
  - `.p()` — 
- **class `LakeTank`** — 湖（例 2.1）：工廠的管子進、另一頭流出，水色隨 func 變深。見檔頭 docstring。
  - `.refresh_lake(dt)` — 
- **class `ReactionBox`** — A + B → C 的分子盒：data = ds_ode.molecule_box() 的回傳（事先算好），tracker 0→1 走完。見檔頭 docstring。
  - `.k()` — 
  - `.count()` — 
- **class `CircuitRLC`** — RLC 串聯電路（圖 2.8，自己畫）：左 E(t)、上 R、右 L、下 C。見檔頭 docstring。
  - `.current_dots(q, n=14, scale=0.25, color=CURRENT_COLOR, radius=0.055)` — 電流小點：位置 ＝ 起始位置 ＋ scale·q()（圈）；q 無參數函式或 tracker（電荷：I 的積分，先算好），點的速度就是 I。淡出前 clear_updaters。
- **class `Scope`** — 示波器：TimeSeries 加上深色底、格線；.trace(ts, xs, tracker, color) 掃描線（grow_curve）。見檔頭 docstring。
  - `.trace(ts, xs, tracker, color=SCOPE_COLOR, width=2.5, dot=True)` — 
- **class `ElementTable`** — 四個量 v、i、q、φ 與六條邊（圖 2.9，自己排）：上 R、右 L、左 1/C、下（缺的）M，兩條對角線 i = dq/dt、v = dφ/dt。見檔頭 docstring。
  - `.reveal_anim(run_time=1.5)` — 問號換成 M = dφ/dq，缺的一條亮起來：回傳動畫串列（self.play(*t.reveal_anim())）。
- **class `PotentialValley`** — 地形：V(x) 的曲線＋平衡點記號＋滾動的珠子（ẋ = −V'(x)）。見檔頭 docstring。
  - `.ball(X, tracker, color=YELLOW, radius=0.11)` — 珠子：X 是 (N,) 的 x 陣列（ds_ode 算好），tracker 0→1 走完；貼在曲線上方。淡出前 clear_updaters。
- **class `LipschitzCone`** — Lipschitz 的錐：f 對 x 的圖上，頂點 p、斜率 ±L 的領結（允許區）。L 可以是數字、ValueTracker 或函式。見檔頭 docstring。
  - `.L()` — 
  - `.refresh_cone(m)` — 
  - `.contains(f, xs)` — f 的圖在 xs 上都落在領結裡？（L 夠大才對；x^{1/3} 在 0 附近，L 再大也不行。）
- `exp_wedge(plane, ts, xs, gap, L, t0=None, color=STABLE_COLOR, opacity=0.2, stroke=0)` — (t, x) 平面上解的管子：xs(t) ± gap·e^{L|t−t0|}（Gronwall：兩條解的距離最多這樣長）。L 可以是 tracker；回傳 VMobject（有 updater，淡出前 clear_updaters）。
- `live_runs(plane, runs_of, tracker, color=YELLOW, width=3)` — 隨 tracker 變的曲線族：runs_of(值) -> list[(N,2)]（資料座標，如 ds_ode.ex5_curves）；一條 VMobject，每格重算點陣列。框外的段落略過。淡出前 clear_updaters。
- **class `PoincareDisk`** — Poincaré 圓盤。見檔頭 docstring。
  - `.plane_orbit(pts, color=YELLOW, width=3, nmax=2000)` — 
  - `.rim_arc(th0, th1, color=YELLOW, width=6)` — 
  - `.rim_arrows(g, n=16, color=YELLOW, length=0.3, width=2.5, skip=0.08)` — 
  - `.inf_mark(th, kind, radius=0.09)` — 
- **class `BoundBar`** — 環的個數的尺：下界（藍）、上界（紅）。見檔頭 docstring。
- **class `HatTable`** — Ĥ(m, n) 的表（第 1 列在最下面，照書上）。見檔頭 docstring。
  - `.corner(ix, iy)` — 
  - `.pos(m, n)` — 
  - `.box(m, n, color=YELLOW, width=3)` — 
  - `.row(m, color=YELLOW, width=3)` — 
  - `.col(n, color=YELLOW, width=3)` — 
- **class `HistoryPlot`** — 時間軸可以含負的（歷史函數那一段）的時間圖：DataBox ＋ TimeSeries 的介面。見檔頭 docstring。
  - `.line(ts, xs, color=YELLOW, width=2.5)` — 
  - `.band(a, b, color=YELLOW, opacity=0.18)` — 
- `step_bands(plot, edges, colors=(STABLE_COLOR, GREEN_D), opacity=0.16)` — 步進法的區間：相鄰 edges 之間一塊淡色帶，顏色輪流。-> VGroup（第 k 塊是 [edges[k], edges[k+1]]；放好 plot 再呼叫）。
- **class `DelayWindow`** — 時間圖上滑動的窗 [t − τ, t]：窗內塗色、兩端各一個點、中間一支弧形箭頭（x(t−τ) 決定現在的 x'）。見檔頭 docstring。
  - `.values()` — (t, x(t), x(t − τ))
- **class `DelayBelt`** — 輸送帶：左邊放上去的是現在的 x(t)，走 τ 才到右邊。帶上的曲線就是整段 [t − τ, t]：時滯系統的「狀態」。見檔頭 docstring。
- **class `RingCavity`** — 環形共振腔（示意）：四面鏡子、光點繞圈；繞一圈的時間就是腔的時滯。見檔頭 docstring。
  - `.at(s)` — 沿周長走到比例 s（0–1，由左下角逆時針）的畫面點。
- **class `TickStrip`** — 時間的格子：0…n 的刻度＋一個一格一格跳的點。見檔頭 docstring。
  - `.c2p(k)` — 
  - `.k()` — 
- **class `Stems`** — StemPlot.stems 回傳的物件：.lines、.dots、.link；tracker 0→1 一根一根出現。
  - `.k()` — 
- **class `StemPlot`** — 離散時間圖：橫軸 n、每個整數一根針。y_range 要含 0。見檔頭 docstring。
  - `.stems(ns, xs, color=YELLOW, tracker=None, radius=0.05, width=2.5, link=False, link_width=1.2)` — 
- **class `AgeBars`** — 年齡長條：frames (K+1, n)，tracker 0→1 走完 K 期（相鄰兩期之間平滑內插）。見檔頭 docstring。
  - `.c2p(i, y)` — 第 i 類（0 起）長條的中線上、高度 y 的畫面點。
  - `.s()` — 
  - `.k()` — 
  - `.value()` — 
  - `.set_frame(x)` — 
  - `.slab(i, y0, y1, color=HARVEST_COLOR, opacity=0.8)` — 第 i 類長條上 y0 到 y1 的一塊（捕走的部分）；靜態 Rectangle，自己 add。
- **class `LifeCycle`** — 生命週期圖：每個年齡類一個圈，往右的箭頭是存活、往左的弧是生育。見檔頭 docstring。
  - `.pulse(tracker, which='bc', radius=0.07)` — 沿箭頭跑的小點（tracker 0→1 跑一趟、頭尾淡）：which "b" 生育、"c" 存活、"bc" 全部 -> VGroup，自己 add；淡出前 clear_updaters。
- **class `PowerPair`** — 一對共軛的 kλ^t、k̄λ̄^t 在複數平面上轉：兩隻手的和永遠在實軸上，整數 t 就是 x_n。見檔頭 docstring。
  - `.t()` — 
  - `.z(t)` — 
  - `.x_now()` — 
- `cmath_phase(z)` — 
- `root_marks(disk, roots, labels=None, font_size=20, radius=0.085, tol=1e-09, side=None)` — 倍率盤上的根：|λ| < 1 藍、> 1 紅、= 1 黃。labels 是 Tex 字串（或 None）；side 是標籤方向串列（預設上半 UP、下半 DOWN、實軸 UP）。-> VGroup(.dots, .labels)。先放好 disk。
- `disk_shade(disk, color=STABLE_COLOR, opacity=0.14)` — 把單位圓內塗淡色（穩定區）-> VMobject，自己 add。先放好 disk。
- **class `FoldBar`** — 一條線段拉長再摺回來（帳篷、μ = 2）：P 是 D14.fold_frames() 的 (F, n, 2) 資料座標，tracker 0→1 走完。見檔頭 docstring。
- **class `NumTable`** — 小表：rows 是字串的二維串列；含中文的格子用 zh，其餘用 Tex（raw string）。見檔頭 docstring。
  - `.row(i)` — 第 i 列（不含表頭，0 起）。
  - `.cell(i, j)` — 
  - `.mark(i, color=YELLOW)` — 
- `kink_curve(owner, xs, ys, color=STRIKE_COLOR, width=3)` — 折線（D14.tent_kinks 的折點）-> VMobject：折點精確，不靠取樣；owner 有 c2p。先放好 owner。
- `hist_bars(owner, edges, heights, color=STABLE_COLOR, opacity=0.6, y0=0.0, width=1.0)` — 直方圖：edges 長度 n+1、heights 長度 n（資料座標）-> VGroup 的 Polygon，自己 add；超出框的高度要自己先截。
- `span_bands(owner, spans, y0, y1, color=UNSTABLE_COLOR, opacity=0.18)` — 時間序列上的色帶：spans = [(n0, n1), …]（資料座標的橫軸區段）-> VGroup，自己 add；owner 有 c2p（TimeSeries、StemPlot、DataBox）。
- `frac_rgba(E, S, spec=None, palette='disk')` — (E, S) -> (H, W, 4) uint8。palette：disk（沒逃藍、外面由暗到紅到黃）、newton（E 是根的編號，越慢越暗，−1 黑）、bookiter（Program 15d 的 (i%4·64, i%8·32, i%16·16)）。spec 有 upto 時畫 K_n（裡面藍、外面透明）。
- `frac_png(spec, palette='disk')` — D15.frac_spec 的 dict -> PNG 路徑（檔名是 spec＋palette 的雜湊，放 FRAC_CACHE；已存在就不算）。
- **class `FracImage`** — 一張碎形（像素圖）貼在 owner 的框上；ScatterImage 的子類別（.reveal、tracker 由左往右揭開都一樣）。見檔頭 docstring。
- `frac_flip(owner, specs, tracker, palette='disk', crossfade=True, fade=None, check_box=True)` — 一串 frac_spec -> FrameFlip（tracker 0→1 換幀）：c 沿路走、放大、K_n。幀數 ≤ 90（每幀一張貼圖）。check_box=False：放大（每幀的 box 不同，owner 只是個框）。
- `track_dot(owner, z, tracker, color=YELLOW, radius=0.08, trail=True, trail_width=1.8, trail_color=GREY_A)` — z (N,) complex，owner 的資料座標：tracker 0→1 走（線性內插）-> VGroup(.trail, .dot)。先放好 owner；淡出前 clear_updaters。MultiplierDisk 也可以當 owner（一個點用這個，不用 track 的兩欄）。
- **class `OrbitPath`** — 複數平面上一步一步走的軌道：點＋折線，走出 owner 的框就停。見檔頭 docstring。
  - `.k()` — 
- `poly_lines(owner, runs, color=GREY_B, width=1.2, opacity=0.8)` — 很多條折線一條 VMobject：runs 是 (n,2) 或 complex (n,) 的串列（心臟線上的環與射線）。先放好 owner。
- `box_rect(owner, xlim, ylim, color=YELLOW, width=2)` — 資料座標的矩形框（要放大的地方）。
- **class `PhasorWave`** — 轉的複數箭頭＋往右走的波（波＝箭頭的虛部）。見檔頭 docstring。
  - `.theta()` — 
- **class `FiberRing`** — 圖 16.9 的光纖環（示意）。見檔頭 docstring。
  - `.at(s)` — 環上周長比例 s（0 在耦合器（最下面），逆時針）的畫面點。
- `branch_curves(owner, pts, stable, color=STABLE_COLOR, unstable_color=UNSTABLE_COLOR, width=3.0)` — 一條曲線：stable 為真的段實線、假的段虛線 -> VGroup(.solid, .dashed)。先放好 owner；超出框的點截掉。
- `fill_poly(owner, pts, color=FRACTAL_COLOR, opacity=0.5, stroke=1.5, stroke_color=None)` — 一個閉多邊形（資料座標 (n,2) 或 complex，不抽樣，n ≤ 2600）-> VMobject（填色＋邊線）。先放好 owner。
- `poly_fill(owner, polys, color=FRACTAL_COLOR, opacity=0.7, stroke=0.0, merge=True)` — 很多個閉多邊形（Sierpiński 的三角形、地毯的方塊、數到的格子）。merge=True：一條 VMobject 裝全部（多條子路徑，便宜）；
- `squares(corners, l)` — 左下角 (m,2) ＋邊長 l -> (m, 4, 2) 方塊（給 poly_fill）。
- `box_grid(owner, l, origin=(0.0, 0.0), color=GREY_C, width=0.8, opacity=0.7)` — owner 的框裡、間距 l、過 origin 的格線 -> 一條 VMobject（盒計數的格子）。
- `interval_bars(owner, intervals, heights, color=WEIGHT_COLOR, opacity=0.7, y0=0.0, width=1.0)` — 不相連的區間上的長條（多重碎形 Cantor 的重量，圖 17.14）：intervals [(a,b), …]、heights 同長 -> VGroup（Polygon）。
- `interval_lines(owner, intervals, y, color=FRACTAL_COLOR, width=4.0)` — Cantor 集一階：高度 y 的一排線段 -> 一條 VMobject。
- `measure_rgba(M, color=WEIGHT_COLOR, log=True, gamma=2.0, bg=(10, 10, 16))` — 測度矩陣（第 0 列在上，D17.cascade_2d）-> (H,W,4) uint8，給 FracImage(owner, rgba=…)。
- `image_rgba(A, lo=None, hi=None, color=None, bg=(10, 10, 16), gamma=1.0)` — 影像陣列 -> (H,W,4) uint8，給 FracImage(owner, rgba=…)。(H,W,3) 的 uint8 照原色；2-D：線性拉到 [lo, hi]（預設最小、最大）再 ^gamma，
- `mask_rgba(M, color=MASK_COLOR, opacity=1.0)` — 0–1 的遮罩（布林或區塊平均後的比例）-> 透明底的 (H,W,4)：值 0 全透明、1 是 color（疊在影像上）。
- **class `ImageFrame`** — 放影像的框：資料座標是像素（x = 行 0…W、y = 0…H 往上），寬 width、高 width·H/W（和影像同比例，FracImage 不會變形）。
  - `.rc2p(i, j)` — 
  - `.image(A, **kw)` — 
  - `.overlay(M, color=MASK_COLOR, opacity=1.0)` — 
- **class `NumGrid`** — 數字方格（影像的一小塊、濾波核、DFT 矩陣）：A (m,n)，每格一個方塊（灰階或 colors）＋數字。
  - `.cell(i, j)` — 
  - `.num(i, j)` — 
  - `.highlight(i, j, color=YELLOW)` — 
- `spec_curve(owner, x, y, color=SPEC_COLOR, width=1.5, nmax=1500)` — 長的頻譜（2.5 萬點）-> 一條 VMobject：只留 owner 的 x 範圍、y 夾在框內（log 功率很負的地方貼在底邊）、minmax_thin 到 ≤ nmax 點（尖峰不會被抽樣吃掉）。
- **class `Butterfly`** — radix-2 FFT 的蝴蝶圖（N = 2^m，示意）：左邊輸入照位元反轉的順序 x_0, x_4, x_2, …，m 層、每層 N/2 個蝴蝶（每個一次乘法），右邊 X_0…X_{N−1}。
- `ray_line(owner, p, v, color=GREY_B, width=2.0, opacity=1.0, dashed=False)` — 過資料點 p、方向 v 的直線，截在 owner.box 裡 -> Line（或 DashedLine）。owner：DataBox、PhasePlane（有 .box 與 c2p）。先放好 owner。
- **class `LogBox`** — 縱軸是 log10 的 DataBox：ylim = (k0, k1) 是 10 的次方；刻度寫成 10^k。.lcurve(x, y) 先取 log10（低於 10^k0 的貼底）。見檔頭 docstring。
  - `.lcurve(x, y, color=YELLOW, width=2.5, nmax=2000)` — 
- **class `FlowBlocks`** — 方塊圖（驅動 → 回應、回授迴路）。blocks = [(key, 文字, (x, y)), …]：文字以 "$" 開頭是 Tex，否則 zh；edges = [(k1, k2, 標籤或 None), …] 直箭頭。
- `kick_arrows(owner, ns, frm, to, color=KICK_COLOR, width=3.0, tip=0.12)` — 時間序列上的脈衝：第 i 支從 (ns[i], frm[i]) 指到 (ns[i], to[i])（資料座標）-> VGroup（≤ 60 支）。先放好 owner。
- **class `NeuronUnit`** — 圖 20.1 的一個神經元：左邊 n 個輸入圓（inputs 的 Tex 標籤），箭頭進 Σ（wlabels 標在箭頭上方），偏差從下方進 Σ（bias），Σ → φ 方塊 → 輸出箭頭（out）。
  - `.set_weights(w, wmin=1.0, wmax=5.0)` — 
- **class `NetDiagram`** — 前饋網路（圖 20.3、20.4、20.6）：layers = (3, 3, 2) 每層的神經元數，每層一欄（由左到右，間距 width/(L−1)），相鄰兩層全連接（直線）。
  - `.edge(l, i, j)` — 
  - `.set_weights(l, W, wmin=0.8, wmax=4.0)` — 
  - `.set_activity(l, a)` — 
- **class `RecurrentNet`** — 全連接的回饋網路（圖 20.5、20.9；Hopfield）：n 個神經元平均放在半徑 R 的圓上（第 0 個在最上面，順時針），每一對之間一條線（雙向，不畫箭頭）。
  - `.edge(i, j)` — 
  - `.set_state(s)` — 
  - `.set_weights(W, wmin=0.6, wmax=4.0)` — 
  - `.ring(i, color=YELLOW, width=4)` — 
- **class `PatternGrid`** — ±1 的圖樣（Hopfield 的狀態、記憶）：s 長度 rows·cols（列優先），+1 ON_COLOR、−1 OFF_COLOR、0 灰；shape=(rows, cols)（預設一列）。
  - `.cell(k)` — 
  - `.set_state(s)` — 
  - `.highlight(k, color=YELLOW, width=3)` — 
- **class `SpikeStrips`** — 一排疊起來的時間序列（圖 21.6(b)、21.7(b)、21.8(b)、23.3(b)）。見檔頭 docstring「第 21 章加的元件」。
  - `.c2p(k, t, y)` — 
  - `.trace(k, t, u, color=None, width=1.4, nmax=1500)` — 
  - `.seg_lines(edges, color=GREY_B, width=1.0)` — 
  - `.bands(k, edges, bits, color=None, opacity=0.16)` — 
  - `.bit_texts(k, edges, bits, font_size=18)` — 
  - `.cursor(tracker, color=YELLOW, width=2)` — 
- **class `OscCircuit`** — 振子電路圖（圖 21.6(a)、21.7(a)、21.8(a)、21.15、21.16）。見檔頭 docstring「第 21 章加的元件」。
  - `.set_on(key, on=True)` — 
  - `.set_edges_opacity(op)` — 

## `combkit.draw.ell_art`

ell_art.py —— 有限域上的橢圓曲線（ellipart）的畫法：純色底、無光暈。

- `ramp_rgb(t, cols)` — 
- `ramp_hex(cols, t)` — 
- `bezier(p, q, bend=0.0, m=24)` — 
- `spring_layout(A, seed=0, it=800)` — 
- **class `EllPlate`** — 
  - `.dots(fr, name, P, cols, r=5.0)` — P：資料座標 (n, 2)；cols：hex 的 list；r：4K 的像素半徑。
  - `.segs(fr, name, S, cols, width=2.0, P=None, pcols=None, r=4.0)` — S：線段 [(p, q)]（資料座標）；可另外在上面畫點 P。

## `combkit.draw.etu_art`

etu_art.py —— etudiant 五個子計畫的藝術桌布（kacart、delayart、hatcherart、landauart、rpsart）共用的基底：純色底、無光暈。

常數：`TITLE_H`、`CAP_Y`

- `tex(s, xy, color, size=22, opacity=0.9)` — 
- `fit(P, c, w, h, pad=0.08)` — 
- `plakat_text(s, xy, color, height=0.5, opacity=0.95)` — 
- **class `EtuPlate`** — 標題用 BD Plakatbau（左下），sub_tex 公式在右下。title 只能有英數字與空白。
  - `.caption()` — 

## `combkit.draw.flag_pal`

flag_pal.py —— 6 個亞洲國家國旗配色做成的演示用調色盤，登記進 art_kit.PAL（2026-11-10）。

常數：`_NEW`、`FLAG`、`FLAG_CARDS`

- `check(verbose=True)` — 
- `swatch_sheet(out, names=None, w=1920, h=960)` — 每個調色盤一列：左邊是底色漸層與國名（英文；PIL 字型沒有中文字），右邊是主色方塊（下面小格是官方色）。

## `combkit.draw.font_art`

font_art.py —— fontart（新字型測試桌布）的畫法：源樣明體、源起明體、Fira Math 畫進 ManimGL。

常數：`PANGO_W`、`FIRA_PRE`、`CREDIT`、`CJK_PRE`、`ZEV_CREDIT`、`ZEV_PANGO_W`

- `glyph(ch, size=1.0, series='Yo', var='TW', w='R', font=None, anchor='em', color=WHITE, opacity=1.0, stroke=0.0, gname=None)` — 一個字的輪廓。font 給路徑就用該檔（字面 0），否則用 Gen{series}Min2-{w}.ttc 的 var 字面。
- `advance(ch, size=1.0, series='Yo', var='TW', w='R', font=None)` — 
- `fira(ch, size=1.0, anchor='bbox', **kw)` — 
- `glyph_row(s, size=1.0, track=0.0, **kw)` — 一串字排成一行（基線在 y=0，從 x=0 開始），回傳 VGroup；track 是每字額外間距（em 的倍數）。
- `hz(s, font_size=24, series='Yo', var='TW', w='R', color=WHITE, opacity=1.0)` — 
- `ftex(s, font_size=30, color=WHITE, opacity=1.0)` — 
- `vglyph(ch, size=1.0, series='Yo', var='TW', w='R', **kw)` — 直排用的字形：有 GSUB 'vert' 替換字形就用替換後的（「」（）《》… 轉成直式）。
- `ftex_cjk(s, font_size=30, color=WHITE, opacity=1.0)` — Fira Math 公式裡可以有中文（     ext{…} 用源樣明體 TW R）。
- `image_mob(pil_image, height, name)` — PIL 圖存到暫存資料夾再做成 ImageMobject（高度 height 個畫面單位）。
- `lerp_rgb(a, b, t)` — 
- **class `FontPlate`** — 左下：中文標題（源起明體 B）＋英文副標（源樣明體 L）；右下：Fira Math 公式（可省）＋字型出處；右上：編號。
  - `.faint(t)` — 
  - `.caption()` — 
- `zglyph(ch, size=1.0, v='N', wght=400, wdth=100, idsp=0, anchor='em', color=WHITE, opacity=1.0, stroke=0.0)` — 宙黑體一個字在 (wght, wdth, IDSP) 的輪廓（fontTools 子集＋instancer）；參數意思同 glyph()。
- `zrow(s, size=1.0, track=0.0, **kw)` — 宙黑體一行（基線 y=0、從 x=0 起）；半形空白照字型的前進寬，全形空白「　」算 1 em。
- `zt(s, font_size=24, wght=400, v='N', color=WHITE, opacity=1.0)` — 宙黑體的 Pango Text（說明文字用）。
- **class `ZevPlate`** — 第三批：標題、說明、編號、出處全部改用宙黑體。
  - `.caption(ink=None)` — 
- **class `ZevCanvas`** — 鋪滿畫面的 RGBA 點陣（3840 × 2160），一次蓋上千個宙黑體字（PIL 直接設定可變字型的 wght／wdth／IDSP，任何字都行，
  - `.px(x, y)` — 
  - `.text(s, x, y, h, color, alpha=1.0, wght=400, wdth=100, idsp=0, v='N', angle=0.0)` — 字串 s 的中心（anchor "mm"）放在 (x, y)；angle 是逆時針的角度（度）。
  - `.shapes(fn, alpha=1.0, ss=2)` — fn(draw, P, k)：在 ss 倍大的透明圖層上用不透明的顏色畫（P(x, y) 把場景座標變成圖層像素，k = 每單位幾像素），
  - `.mob(name)` — 

## `combkit.draw.fourier_series_draw`

fourier_series_draw.py（由 apostol_ma 的 codes\utils\ma_fourier_draw.py 同步）—— Apostol 第 11 章的畫圖元件（ManimGL 1.7.2；場景記作 FOD：from combkit.draw import fourier_series_draw as FOD）

常數：`F_COLOR`、`S_COLOR`、`SIG_COLOR`、`D_COLOR`、`K_COLOR`、`SPEC_COLOR`、`TR_COLOR`、`OK_COLOR`、`BAD_COLOR`、`NA_COLOR`、`GRID_COLOR`、`PI`

- `tex(s, size=30, color=WHITE)` — 
- **class `SynthPlot`** — 
  - `.pt(x, y)` — 
  - `.graph(f, x0=-PI, x1=PI, color=F_COLOR, width=4, ylim=None)` — 
  - `.partial(bfun, n, x0=-PI, x1=PI, color=S_COLOR, width=3)` — 
  - `.fejer(bfun, n, x0=-PI, x1=PI, color=SIG_COLOR, width=3)` — 
- **class `Spectrum`** — 
- **class `KernelPlot`** — 
  - `.dirichlet(n, color=D_COLOR, width=3)` — 
  - `.fejer(n, color=K_COLOR, width=3)` — 
  - `.area(f, x0, x1, color=K_COLOR, opacity=0.3, n=400)` — 
- **class `FOBoard`** — 
  - `.fill_now(cells)` — 
  - `.fill_anim(cells, lag_ratio=0.06)` — 
  - `.cell_box(row, col, color=YELLOW)` — 
  - `.row_box(row, color=YELLOW)` — 
  - `.col_box(col, color=YELLOW)` — 
  - `.reason(row, col, font_size=24)` — 
- **class `TransformPair`** — 
  - `.lgraph(f, x0, x1, color=F_COLOR, width=4)` — 
  - `.rgraph(F, v0, v1, color=TR_COLOR, width=4)` — 

## `combkit.draw.function_sequences_draw`

function_sequences_draw.py（由 apostol_ma 的 codes\utils\ma_funcseq_draw.py 同步）—— Apostol 第 9 章的畫圖元件（ManimGL 1.7.2；場景記作 FD：from combkit.draw import function_sequences_draw as FD）

常數：`FN_COLOR`、`LIM_COLOR`、`TUBE_COLOR`、`GAP_COLOR`、`SUM_COLOR`、`DISK_COLOR`、`OK_COLOR`、`BAD_COLOR`、`NA_COLOR`、`GRID_COLOR`、`STATE_COLOR`

- `tex(s, size=30, color=WHITE)` — 
- **class `Tube`** — 
  - `.pt(x, y)` — 
  - `.graph(f, x0=None, x1=None, color=FN_COLOR, width=3, ylim=None)` — 
  - `.band(f, eps, x0=None, x1=None, color=TUBE_COLOR, opacity=0.2, n=300)` — 
  - `.sup_gap(fn, f, x0=None, x1=None, text=None, color=GAP_COLOR, font_size=22)` — 
- **class `SwapBoard`** — 
  - `.fill_now(cells)` — 
  - `.fill_anim(cells, lag_ratio=0.06)` — 
  - `.cell_box(row, col, color=YELLOW)` — 
  - `.row_box(row, color=YELLOW)` — 
  - `.col_box(col, color=YELLOW)` — 
  - `.reason(row, col, font_size=24)` — 
- **class `DiskView`** — 
  - `.pt(z)` — 
  - `.boundary_marks(states, radius=0.07)` — 
  - `.partial_path(coef, z, N, color=SUM_COLOR, width=2.5)` — 
- `schoenberg(side=3.0, N=5, samples=4000, color=SUM_COLOR, width=1.5)` — 
- `typewriter_mark(nl, n, color=YELLOW, width=8)` — 
- `spike_bar(axes, n, color=FN_COLOR, opacity=0.6)` — 

## `combkit.draw.gasket_art`

gasket_art.py —— Apollonius 墊片與 Ford 圓（gasketart）的畫法：純色底、無光暈。

常數：`_NEW`

- `pil_circles(fr, path, X, Y, R, fills, bg, outline=None, width=1.0, ss=2)` — 
- **class `GasketPlate`** — 
  - `.circles(fr, name, X, Y, R, fills, outline=None, width=1.0)` — 

## `combkit.draw.geo_art`

geo_art.py —— 測地線之花（geoart）的畫法：曲面畫成 z-buffer 點陣（4K、超取樣、依朝向分階變淡），

常數：`PPU`

- `rgbs(hexes)` — 
- `mix(a, b, t)` — 
- `shade_rgb(base, nz, toward, k=4, depth=0.5)` — 
- `view(az, el)` — 先繞 z 軸轉 −az，再繞 x 軸轉 −(π/2 − el)：el = 0 從側面看、el = π/2 從正上方看。列是畫面的 x、y、深度（朝觀者為正）。
- **class `Raster`** — 
  - `.index(sx, sy)` — 
  - `.splat(sx, sy, z, color_of)` — 
  - `.centers()` — 
  - `.paint(mask, rgb, z=None)` — 
  - `.zbuf()` — 
  - `.visible(sx, sy, z, tol)` — 
  - `.image()` — 
  - `.save(path, key='')` — 
  - `.load(path, key='')` — 快取：path 與 z-buffer 都在、而且 key 相同 → 讀回（不再算點陣），傳回 True。
  - `.mob(plate, path)` — 
- `project(P3, R, s, c)` — 
- `splat_surface(ras, X, ur, vr, R, s, c, color_of, dens=1.05, chunk=1200000, h=1e-05)` — 參數曲面 X(U, V)（吃陣列、傳回 (…, 3)）在 ur × vr 上取樣、投影、寫進 z-buffer。法向量用前向差分。
- `sphere_hits(ras, R, s, c, r=1.0)` — 
- `disk_points(ras, c, s)` — 
- `runs(ras, P3, R, s, c, tol=0.03, jump=0.4, minpts=2, minlen=0.1)` — ℝ³ 曲線（(m, 3)）沒被擋住的段：依 z-buffer 判斷，畫面上跳太遠（> jump）也斷開；
- `chart_runs(P2, box, jump=1.0)` — 平面折線（場景座標）在 box 裡的段；跳太遠就斷開（座標取模之後）。
- `mask_outside(plate, x0, y0, x1, y1)` — 
- **class `GeoPlate`** — 

## `combkit.draw.gif_base`

combkit.draw.gif_base —— 短循環動畫的底座（ManimGL）：一個概念一段，頭尾相接，轉成 GIF 放進網頁（combkit.gifsite）。

- `ramp(u, a, b)` — 
- `tent(u, rise=(0.08, 0.42), fall=(0.6, 0.94))` — 
- `win(u, a, b, edge=0.04)` — 
- **class `GifScene`** — 
  - `.construct()` — 
  - `.build()` — 
  - `.U()` — 
  - `.draw(f)` — f(u) 回傳這一格的物件（每格重畫）。
  - `.track(mob, f)` — f(mob, u) 改現有的物件（比重畫省）。
  - `.label(s, pos, size=26, color=WHITE)` — 
  - `.tex(s, pos, size=36, color=WHITE)` — 
  - `.show_in(mob, a, b, edge=0.03)` — mob 只在 u ∈ [a, b] 出現（頭尾用縮放進出，不動原本各部分的不透明度）。
  - `.visible_when(mob, cond)` — cond(u) 為真時 mob 在原位，否則移到畫面外（不改各部分的不透明度，空心、半透明的填色都保留）。
  - `.readout(f, pos, name='t', size=32, places=2)` — 畫面上的數字：name = f(u)。

## `combkit.draw.gillis_bias_draw`

gillis_bias_draw.py（由 gillis_walk 的 codes\utils\gillis56_draw.py 同步） -- ManimGL drawing parts for the Gillis (1956) "Centrally biased discrete random walk" videos

常數：`IN_C`、`OUT_C`、`AX1`、`AX2`、`PUSH_C`

- `site_line(M, unit=0.6, font_size=22, labels=True)` — 
- `site_pt(sl, m)` — 
- `hop(sl, m, k, label_tex, color, up=True, font_size=22, buff=0.1)` — 
- `rule_arrows(sl, m, out_tex, in_tex, font_size=22)` — 
- `zero_arrows(sl, font_size=22)` — 
- `log_axes(xd, yd, width=6.0, height=4.0, x_label=None, y_label=None, font_size=20)` — 
- `log_curve(ax, xs, ys, color, width=3)` — 
- `phase_axes(width=6.0, height=4.0, font_size=20)` — 
- `eps_c(d)` — 
- `phase_fill(ax, dmax=8)` — 

## `combkit.draw.gillis_turn_draw`

gillis_turn_draw.py（由 gillis_walk 的 codes\utils\gillis_draw.py 同步） —— Gillis (1960)〈A random walk problem〉動畫（G01–G08）的 ManimGL 畫圖元件（ManimGL 1.7.2）。

常數：`WALKER`、`RIGHT_C`、`LEFT_C`、`HOME`、`H_STEP`、`V_STEP`、`MUTED`、`_UNIT`

- `walker(point, d, size=0.22, color=WALKER)` — 
- `home_marker(point, r=0.13)` — 
- `hv_path(points, cell=0.3, origin=ORIGIN, width=4)` — 
- `turn_path_mob(points, turns, cell=0.3, origin=ORIGIN, width=4, r=0.045)` — 
- `turn_flash(point, right, r=0.18)` — 
- `four_starts(cell=0.8, origin=ORIGIN, font_size=26)` — 
- `arrival_star(cell=1.0, origin=ORIGIN, labels=True, font_size=30)` — 
- `sign_tiles(signs, size=0.42, font_size=28)` — 
- `cloud(dist, cell=None, origin=ORIGIN, vmax=None, size=2.4, fill_gaps=True)` — 
- `route_thumb(points, cell=0.18, origin=ORIGIN, width=3)` — 
- `meter(value, vmax, label=None, width=3.0, height=0.22, color=WALKER, num_decimals=4, font_size=30)` — 
- `legendre_curve(axes, n, nu, color=YELLOW, width=3)` — 
- `hline(axes, y, x0, x1, color=RED, width=2.5)` — 
- `mirror_line(cell=0.5, origin=ORIGIN, half=3)` — 
- `erratum_box(where, wrong_tex, right_tex, width=5.6, font_size=30, kind='原文印錯')` — 同 WD.erratum_box 的樣子，但標題是「原文印錯」（這是論文，不是書）；漏寫條件之類用 kind="原文漏寫"。wrong_tex／right_tex 只放數學，不放中文。

## `combkit.draw.graph_art`

graph_art.py —— 有名的圖（graphart）的畫法：純色底、無光暈。

常數：`_NEW`

- `normalize(P, R=1.0)` — 
- `arc_points(p, q, bend, m=24)` — 
- **class `GraphPlate`** — 
  - `.graph(fr, name, P, E, ecol, ew, vcol=None, vr=0.0, halo=None, halo_w=2.0, curves=None, extra=())` — P：頂點座標（資料座標）；E：邊 [(u, v)]；ecol、ew：每條邊的顏色與寬（4K 像素），或單一值；

## `combkit.draw.group_art`

group_art.py —— 小群的肖像（groupart）的畫法：純色底、無光暈。

常數：`_NEW`

- `stress_layout(A, it=400, dim=2)` — 應力最小化（SMACOF）：讓距離接近圖上的最短路徑長；由古典 MDS 起始，對稱的圖會畫得對稱。dim = 3 時回傳空間座標。
- `best_projection(X3, tries=600, seed=0)` — 在隨機旋轉中挑一個投影到平面後，頂點兩兩最近距離最大的。
- `cycle_layout(T, cycles)` — 循環圖的版面。cycles：極大循環子群的序列（由單位元 0 開始）。
- `table_colors(T, order, colors)` — 
- `radial_tree(parent, root)` — 
- `cyclo_label(z, tol=1e-07)` — 
- **class `GroupPlate`** — 
  - `.donut(c, r0, r1, sizes, cols, gap=0.02)` — 

## `combkit.draw.hachimen`

hachimen.py —— 吉祥物「八面君」（Hachimen）：身體是排列多面體 Π₄（截角八面體，permart 的那顆），

常數：`CJK`、`VIEW`、`_R0`

- `ease_out_back(t, s=1.70158)` — 
- **class `Hachimen`** — 
  - `.add_driver(fn)` — 
  - `.remove_driver(fn)` — 
  - `.body_pts()` — 目前各面的畫面座標（(面編號, (k, 2) 點, nz)），以及縮放後的大小 s 與中心 c。
  - `.refresh()` — 
  - `.head_top()` — 
  - `.visible_faces()` — 
- `bubble(text, at, pal='RW_CORAL', font_size=30, tail=(-0.6, -0.5), pad=0.28)` — 對話泡泡：文字置中於 at，尾巴往 tail（相對於框左下角）伸。回傳 VGroup(框, 尾巴, 文字)。
- `check(verbose=True)` — 

## `combkit.draw.harter_art`

combkit.draw.harter_art —— Harter 演示庫的萬花筒畫法（harterart 專案《對稱的萬花筒》的 hart.py）：

常數：`IMG`、`ART`、`RAD`、`CH_PAL`、`ROMAN`、`CJK`、`MONO`、`DRAW`

- `safe(s)` — JhengHei 缺 U+2212 與 en dash：換成 ASCII 連字號。
- `pal(ch)` — 
- `cols(ch, k)` — 
- `pts3(xy)` — 
- `line(xy, color, width=2.0, opacity=1.0, smooth=False, colors=None)` — 
- `glowing(mobs, width=None)` — 
- `spark(p, color, r=0.055)` — 光點：亮核＋淡暈（都是 VMobject）。
- `breathe(m, amp=0.06, about=ART, T=2.0)` — 放大再縮回（sin 包絡）；about=None 時以物件自己的中心。
- `rot2(a)` — 
- `norm01(arrs)` — 
- `fit_union(lines, w, h)` — 
- `rosette(p, ch)` — 
- `polar(p, ch)` — 
- `curves(p, ch)` — 
- `trail(p, ch)` — 
- `project(P3, az=np.radians(35), el=np.radians(22))` — 
- `proj3d(p, ch)` — 
- `mosaic(p, ch)` — 
- `mosaics(p, ch)` — 
- `levels_old(p, ch)` — 
- `levels(p, ch)` — 能階曼陀羅：每一欄是一個扇區裡的同心圓弧（半徑＝能量），相鄰扇區依序用弧線相連。
- `field(p, ch)` — 
- `points(p, ch)` — 
- `intro_anim(body, kind)` — 生成動畫：線條用 ShowCreation，色塊與光點用 LaggedStart。

## `combkit.draw.hatcher_art`

hatcher_art.py —— hatcherart（etudiant／hatcher_ch01：Hatcher 第 0–1 章）的畫法：純色底、細線、無光暈。

常數：`_NEW`

- `shade(col, bg, u, lo=0.35)` — 
- `over_under(curves, bg, halo=3.0, chunk=5, lo=0.0, dmin=None, dmax=None)` — curves = [(Q (n, 3)＝(x, y, 深度), 顏色, 線寬[, 閉合=True])] → paths() 的 items（遠的先畫）。
- `disk_geo(z1, z2, m=40)` — 
- `arrow_head(p, d, size)` — 
- `cycle_tex(perm)` — 
- **class `HatcherPlate`** — 

## `combkit.draw.hcore_draw`

hcore_draw.py —— Hatcher 第 0–1 章系列（H01–H08）的調色盤與畫圖元件（ManimGL 1.7.2）

常數：`CHALK`、`A_COL`、`B_COL`、`C_COL`、`D_COL`、`MOVE`、`SHEET`、`GOOD`、`TRAP`、`GRID`、`FACE`、`BG`、`LETTER_COLORS`、`PALETTE`

- `project(P, azim=-60.0, elev=25.0, scale=1.0, center=ORIGIN)` — 
- `curve2d(pts, color=CHALK, width=3.0, closed=False)` — 
- `curve3d(P, azim=-60.0, elev=25.0, scale=1.0, center=ORIGIN, color=CHALK, width=4.0, closed=True, colors=None, chunk=6, halo=True, back_opacity=0.35)` — depth-sorted 2D 線段：先畫遠的；每段（近的那一半）先畫一條背景色的粗暗邊，交叉處看得出誰在上。
- `torus_point(u, v, R=2.0, r=0.8)` — 
- `torus_wire(R=2.0, r=0.8, azim=-60.0, elev=35.0, scale=1.0, center=ORIGIN, n_u=16, n_v=8, color=GRID, width=1.4)` — 
- `torus_loop(p, q, R=2.0, r=0.8, azim=-60.0, elev=35.0, scale=1.0, center=ORIGIN, color=MOVE, width=4.5, n=600)` — 
- `arrowhead(point, direction, color=CHALK, size=0.16)` — 
- `polygon_word(word, radius=1.8, center=ORIGIN, colors=None, fill=FACE, width=5.0, label_scale=0.7)` — 
- `square_word(side=3.0, center=ORIGIN, **kw)` — 
- `wedge_circles(k, radius=0.7, center=ORIGIN, colors=None, width=4.0, start=PI / 2)` — 
- `graph_mob(pos, edges, vertex_color=CHALK, width=3.0, radius=0.07)` — 
- `cover_graph(perms, radius=1.2, center=ORIGIN, colors=(A_COL, B_COL), width=3.0, vertex_color=CHALK, labels=False)` — perms[g][v] = v 沿第 g 個生成元的邊走到的點。
- `tree_mob(depth=5, lam=0.47, scale=2.4, center=ORIGIN, width=4.0)` — 
- `helix_cover(turns=3, radius=1.0, height=3.0, azim=-60.0, elev=15.0, center=ORIGIN, scale=1.0, color=SHEET, width=3.0)` — 
- `cover_stack(n=3, width=3.0, gap=0.55, center=ORIGIN, color=SHEET, base_color=CHALK)` — 
- `geodesic(p, q, radius=3.0, center=ORIGIN, n=48)` — 單位圓上兩點 p、q（(x, y)）之間的測地線，放大 radius 倍。
- `farey_mob(tris, radius=3.0, center=ORIGIN, color=CHALK, width=1.5, min_len=0.02)` — 
- `cycle_tex(p)` — 
- `label_box(*parts, font_size=28, color=CHALK, frame=GRID)` — 

## `combkit.draw.hedge_art`

hedge_art.py —— Chern–Simons 刺蝟（hedgeart）的畫法：有正負號的密度色階、刺（箭頭）、會互相遮住的管子；純色底、無光暈。

- `signed_bands(F, scale, L, gamma=0.5)` — 
- `arrow(tail, vec, color, width=2.0, head=0.07, opacity=1.0)` — 
- `tube_splat(ras, P3, R, s, c, rgb, w=5.0, rim=2.5, rim_rgb=(0, 0, 0), shade=0.35, closed=True)` — w、rim：4K 像素（Raster 的超取樣會自動換算）。P3：(m, 3)；rgb：核心顏色（3,）。
- **class `HedgePlate`** — 

## `combkit.draw.hk_pal`

hk_pal.py —— 以《Hollow Knight》（空洞騎士）各區域地圖為靈感的 19 個調色盤，登記進 art_kit.PAL。

常數：`_NEW`、`HK`、`HK_AREAS`

- `check(verbose=True)` — 
- `swatch_sheet(out, names=None, w=1920, h=1080)` — 每個調色盤一列色票（names 預設全部 19 個）：左邊是底色漸層與區域名稱，右邊 7 個顏色方塊（下面是地圖上統計到的 6 個顏色，小格）。

## `combkit.draw.hopf_draw`

hopf_draw.py —— hopf_alg 的 ManimGL 畫圖元件（數學在 utils/hopf.py）。

常數：`ALG`、`COALG`、`ANTI`、`UNITC`、`LEFT_C`、`RIGHT_C`、`WIRE_W`

- `P(x, y)` — 
- `wire(p, q, color=WHITE, width=WIRE_W)` — 
- `merge(c, w=1.0, h=1.0, color=ALG)` — 
- `split(c, w=1.0, h=1.0, color=COALG)` — 
- `unit_node(c, h=0.6, color=UNITC)` — 
- `counit_node(c, h=0.6, color=UNITC)` — 
- `sbox(c, label='S', color=ANTI, h=0.9, size=0.5)` — 
- `straight(c, h=1.0, color=WHITE)` — 
- `crossing(c, w=1.0, h=1.0, color=WHITE)` — 
- `eq_sign(c, s='=', font_size=48)` — 
- `diagram_assoc(w=0.9, h=0.9)` — (ab)c = a(bc)：[左圖, 等號, 右圖]。左圖 = 先合左邊兩條、再合第三條。
- `diagram_coassoc(w=0.9, h=0.9)` — (Δ⊗id)Δ = (id⊗Δ)Δ：[左圖, 等號, 右圖]（diagram_assoc 上下顛倒、換顏色）。
- `diagram_unit(w=0.9, h=0.9)` — η 從旁邊併入 = 什麼都沒做：[η 在左, 等號, 直線, 等號, η 在右]。
- `diagram_bialgebra(w=0.9, h=0.9)` — Δ∘∇ = (∇⊗∇)∘(id⊗τ⊗id)∘(Δ⊗Δ)：[左圖（先乘再拆）, 等號, 右圖（先拆、交叉、再乘）]。
- `diagram_antipode(w=0.9, h=0.9)` — ∇∘(S⊗id)∘Δ = η∘ε = ∇∘(id⊗S)∘Δ：[左圖, 等號, 中圖（ε 接 η：斷開）, 等號, 右圖]。
- `diagram_convolution(f='f', g='g', w=0.9, h=0.9, color=WHITE)` — f⋆g = ∇∘(f⊗g)∘Δ：[Δ, f 方框, g 方框, ∇]。
- `el_tex_str(H, v)` — 
- `tensor_tex_str(H, T)` — 
- `el_tex(H, v, font_size=36)` — 
- `tensor_tex(H, T, font_size=36)` — 
- `mult_table(H, font_size=28, cell=0.8, names=None)` — 乘法表：第 i 列第 j 行 = e_i e_j。左上角空白；第一列、第一行是基底（藍）。
- `coeff_grid(T, labels, cell=0.5, font_size=22, color=COALG)` — T[j,k] 的係數格：列 = 左腳 e_j、行 = 右腳 e_k；非零格塗色並寫係數。
- `pascal(n, font_size=28, dx=0.55, dy=0.5)` — 
- `poincare_bars(coeffs, w=0.35, unit=0.45, color=ALG)` — 
- `check()` — 

## `combkit.draw.implicit_extremum_draw`

implicit_extremum_draw.py（由 apostol_ma 的 codes\utils\ma_implicit_draw.py 同步）—— Apostol 第 13 章的畫圖元件（ManimGL 1.7.2；場景記作 IMD：from combkit.draw import implicit_extremum_draw as IMD）

常數：`F_COLOR`、`GRAD_COLOR`、`DIR_COLOR`、`LIN_COLOR`、`IMG_COLOR`、`ERR_COLOR`、`CONS_COLOR`、`BALL_COLOR`、`MIN_COLOR`、`MAX_COLOR`、`SADDLE_COLOR`、`GRID_COLOR`、`KIND`

- `tex(s, size=30, color=WHITE)` — 
- `rect_lines(x0, x1, y0, y1, nx, ny, m=60)` — 
- `circle_pts(c, r, n=200)` — 
- `map_lines(plane, F, lines, color=IMG_COLOR, width=2)` — 
- `ball_image(wp, F, a, r, m_radius)` — 
- `kind_mark(kind, size=24)` — 
- **class `InfoTable`** — 
  - `.cell(i, j)` — 
  - `.rows_mob(i)` — 
  - `.row_box(i, color=YELLOW)` — 
  - `.col_box(j, color=YELLOW)` — 
  - `.cell_box(i, j, color=YELLOW)` — 
- `block_lines(mb, row_split, col_split, color=GREY_B)` — 
- `lagrange_pic(plane, f, g, f_levels, pts, grad_f, grad_g, scale=0.15)` — 
- `quad_levels(plane, A, B, C, levels, color=F_COLOR)` — 
- `graph_panel(x_range, y_range, width, height, f, x0=None, x1=None, color=F_COLOR, font_size=18)` — 

## `combkit.draw.infinite_series_draw`

infinite_series_draw.py（由 apostol_ma 的 codes\utils\ma_series_draw.py 同步）—— Apostol 第 8 章的畫圖元件（ManimGL 1.7.2；場景記作 ED：from combkit.draw import infinite_series_draw as ED）

常數：`TERM_COLOR`、`SUM_COLOR`、`LIMIT_COLOR`、`POS_COLOR`、`NEG_COLOR`、`UP_COLOR`、`LO_COLOR`、`MEAN_COLOR`、`OK_COLOR`、`BAD_COLOR`、`NA_COLOR`、`GRID_COLOR`

- `tex(s, size=30, color=WHITE)` — 
- **class `SumWalk`** — 
  - `.pt(n, v)` — 
  - `.dots(vals, start=1, color=SUM_COLOR, radius=0.05)` — 
  - `.hops(vals, start=1, color=SUM_COLOR, width=2)` — 
  - `.stems(vals, start=1, colors=(POS_COLOR, NEG_COLOR), width=4)` — 
  - `.level(v, text=None, color=LIMIT_COLOR, font_size=24)` — 
  - `.band(center, eps, color=TEAL, opacity=0.18)` — 
  - `.envelope(vals, start=1, color=UP_COLOR, width=3)` — 
  - `.n_mark(N, text=None, color=YELLOW, font_size=22)` — 
- **class `SeriesBoard`** — 
  - `.fill_now(cells)` — 
  - `.fill_anim(cells, lag_ratio=0.06)` — 
  - `.cell_box(row, col, color=YELLOW)` — 
  - `.row_box(row, color=YELLOW)` — 
  - `.col_box(col, color=YELLOW)` — 
  - `.reason(row, col, font_size=24)` — 
- **class `DoubleGrid`** — 
  - `.center_of(m, n)` — 
  - `.fill(f, colors=None, opacity=0.55)` — 
  - `.values(f, fmt=str, font_size=None, color=WHITE)` — 
  - `.path(order, color=YELLOW, width=3)` — 
  - `.highlight(cells, color=YELLOW, width=3)` — 
  - `.diagonal(d, color=YELLOW)` — 
  - `.square(p, color=YELLOW)` — 
  - `.shell(p, color=YELLOW)` — 
  - `.hyperbola(N, color=YELLOW)` — 
- `unit_walk(plane, x, n, color=SUM_COLOR, width=2.5)` — 
- `walk_circle(plane, x, color=TEAL)` — 
- `staircase(axes, f, k0, k1, side='left', color=SUM_COLOR, opacity=0.35)` — 
- `pos_neg_line(nl, terms, start_value=0.0, y=0.25, dy=0.0, width=4)` — 數線 nl（MD.real_line 或 NumberLine）上，從 start_value 起依序加 terms：每一項畫一段弧形箭頭（正綠負紅）。

## `combkit.draw.ising_art`

ising_art.py —— 二維 Ising 模型（isingart）的畫法：純色底、無光暈。

常數：`_NEW`

- `spin_rgb(S, up, down)` — 
- `cluster_rgb(lab, S, cols, bg, small=4)` — 
- `dual_walls(S)` — 回傳疇壁的線段（格點座標，格子 (i, j) 佔 [j, j+1] × [L−1−i, L−i]）與每條線段所屬的連通輪廓編號、輪廓長度。
- **class `IsingPlate`** — 

## `combkit.draw.kac_art`

kac_art.py —— kacart（醉漢與電報）的畫法：純色底、無光暈。

常數：`_NEW`

- `dir_items(xy, signs, cR, cL, w)` — xy：(n + 1, 2) 的路徑；signs：(n,) 每一段的方向 ±1。相同方向的連續段合成一條。
- `dashed(P, on=0.25, off=0.18)` — 
- `seq_rgb(F, stops, lim=None, gamma=1.0)` — 
- `signed_rgb(F, lim, neg, pos, mid, gamma=0.6)` — neg、pos：色標串（從 mid 往外），mid：0 的顏色。
- **class `KacPlate`** — 
  - `.ink()` — 
  - `.bg()` — 
  - `.faint(t)` — 
  - `.ridges(fr, name, rows, depth=10.0, under=())` — rows（後 → 前）= [(點 (n, 2), 線色, 線寬, 底線 y)]；每條先把它和 底線 − depth 之間填成底色。

## `combkit.draw.kac_draw`

kac_draw.py —— Kac 電報方程系列的調色盤與畫圖元件（ManimGL 1.7.2）

常數：`RIGHT_C`、`LEFT_C`、`TELE`、`HEAT`、`WAVE`、`CONE`、`GRID`、`GOOD`、`PALETTE`

- `line_axes(x_range=(-3, 3, 1), y_range=(0, 1, 0.5), width=9.0, height=4.0)` — 
- `cone_axes(x_max=3.0, t_max=3.0, width=7.0, height=4.5)` — 
- `cone_lines(axes, t_max, v=1.0, color=CONE)` — 
- `curve(axes, xs, ys, color=TELE, width=3.5)` — 
- `particle(color=RIGHT_C, direction=1, radius=0.11)` — 
- `walker_track(n=10, length=10.0, color=GRID)` — 
- `clock_ticks(xs_scene, y=0.0, color=CONE, h=0.18)` — 在畫面座標 x（已換算好）處畫短豎線。
- `label_box(*parts, font_size=28, color=WHITE, frame=GRID)` — 

## `combkit.draw.kin_draw`

kin_draw.py —— Tong《Kinetic Theory》第 1 章的 ManimGL 畫圖元件（ManimGL 1.7.2，`from manimlib import *`）。

常數：`DISK_COLOR`、`TAG_COLOR`、`FLASH_COLOR`、`MOMENTUM_COLOR`、`ENERGY_COLOR`、`PARTICLE_COLOR`、`THEORY_COLOR`、`SIM_COLOR`、`MUTED`

- **class `Box`** — 
  - `.p(xy)` — 
  - `.r(d)` — 
- `disks_group(box, xy, d, tagged=(), tag_color=TAG_COLOR)` — 
- `disks_updater(box, sim, t_tracker)` — 
- `flash_at(point, radius=0.18)` — 
- `collisions_between(sim, t0, t1, i=None)` — 
- `wrapped_path(box, pts, color=TAG_COLOR, stroke_width=3)` — 
- `unwrapped_path(origin, scale, pts, color=TAG_COLOR, stroke_width=2)` — 
- `sweep_strip(p0, p1, half_width, color=TAG_COLOR, opacity=0.18)` — 
- `cylinder_sketch(length=4.0, radius=0.5, origin=ORIGIN, color=TAG_COLOR)` — 
- `plates(width=8.0, gap=3.5, origin=ORIGIN)` — 
- `velocity_profile(width=8.0, gap=3.5, origin=ORIGIN, u_top=2.0, n=7, color=MOMENTUM_COLOR)` — 
- `flying_molecule(target, theta, length, color=MOMENTUM_COLOR, radius=0.1)` — 
- `layer_line(width, z, origin=ORIGIN, color=GREY_B, label_tex=None, font_size=26)` — 
- `temperature_band(width=8.0, height=3.5, origin=ORIGIN, n=24, cold=BLUE_E, hot=RED_E)` — 
- `arrow_between(p, q, color=WHITE, buff=0.0, stroke_width=4)` — 

## `combkit.draw.kin_draw2`

kin_draw2.py —— Tong《Kinetic Theory》第 2 章前半（K201–K207）的 ManimGL 畫圖元件（ManimGL 1.7.2）。第 1 章的元件在 kin_draw（不改它）。

常數：`BLOB_COLOR`、`IN_COLOR`、`OUT_COLOR`、`BEFORE_COLOR`、`AFTER_COLOR`、`WHITE_BALL`、`BLACK_BALL`、`MARK_COLOR`、`MUTED`

- `phase_axes(xr=(-4, 4), yr=(-3, 3), width=6.0, height=4.5, origin=ORIGIN, labels=True)` — 
- `blob(ax, pts, color=BLOB_COLOR, opacity=0.35, max_pts=1500)` — 
- `separatrix(ax, qmax=4.0, color=GREY_B)` — 
- `ladder(n=4, origin=ORIGIN, w=1.3, h=0.8, gap=0.7)` — 
- `scissors(point, size=0.5, color=YELLOW)` — 
- `velocity_arrow(origin, v, scale=1.5, color=BEFORE_COLOR, label_tex=None, font_size=28)` — 
- `collision_diagram(v1, v2, w1, w2, origin=ORIGIN, scale=1.5)` — 
- `in_out(origin=ORIGIN, size=1.2)` — 
- `broadwell_cross(origin=ORIGIN, a=0.9, b=0.1, scale=1.6)` — 
- `broadwell_update(group, origin, a, b, scale=1.6)` — 
- `scatter_geometry(b, R=1.0, origin=ORIGIN, length=3.0, color=YELLOW)` — 
- `kac_ring_mob(colors, marks, radius=1.8, origin=ORIGIN, ball_r=0.07)` — 
- `kac_recolor(mob, colors)` — 

## `combkit.draw.kin_draw3`

kin_draw3.py —— Tong《Kinetic Theory》第 2 章後半（K208–K212：守恆律、聲波、鬆弛時間近似、輸運、Navier–Stokes）的 ManimGL 畫圖元件（ManimGL 1.7.2）。

常數：`RHO_COLOR`、`U_COLOR`、`T_COLOR`、`KEPT`、`DROPPED`、`MUTED`

- `sieve(origin=ORIGIN, width=3.2, height=1.6, n_holes=7)` — 
- `fall_off(mob, side=RIGHT, dist=1.6)` — 
- `parcel(center, size=0.6, color=U_COLOR, v=None, scale=1.0)` — 
- `stripes(values, origin=ORIGIN, width=8.0, height=0.7, color=RHO_COLOR, vmax=1.0)` — 
- `stripes_update(group, values, color=RHO_COLOR, vmax=1.0)` — 
- `wave_values(n, k_cycles, phase=0.0, amp=1.0)` — 
- `decay_wave(ax, k, gamma, tt, x_max, vs=1.0, color=U_COLOR, n=240)` — 
- `skew_curve(ax, eps, x_max=4.0, color=T_COLOR, n=160)` — 
- `staircase(items, origin=ORIGIN, w=3.1, h=0.75, dx=0.55, dy=0.95, colors=None)` — 
- `drop_note(box, mob, buff=0.25)` — 

## `combkit.draw.kin_draw4`

kin_draw4.py —— Tong《Kinetic Theory》第 3 章（K301–K310：Langevin、Fokker–Planck）的 ManimGL 畫圖元件（ManimGL 1.7.2）。

常數：`BEAD_COLOR`、`MOL_COLOR`、`KICK_COLOR`、`PATH_COLORS`、`THEORY`、`SIM`、`MUTED`

- `kicked_bead(center=ORIGIN, r=0.9, n_mol=28, seed=0, mol_r=0.07)` — 
- `kick_arrows(bead, n=6, seed=0, length=0.45)` — 
- `tracer_disks(box, snap, diam)` — 
- `tracer_move(group, box, snap)` — 
- `path_bundle(ax, t, X, idx, max_pts=60, stroke_width=1.5, opacity=0.6)` — 
- `envelope(ax, t_max, amp, color=THEORY, n=60)` — 
- `cloud(origin, xy, scale=1.0, color=BEAD_COLOR, radius=0.03)` — 
- `noise_bars(ax, values, dt, color=KICK_COLOR)` — 
- `pairing_arcs(k=4, origin=ORIGIN, dx=0.8, color=YELLOW)` — 
- `interface(ax, h, color=BLUE_C, fill=0.25)` — 
- `tau_marker(frame, x, y0, y1, label=None, color=GREY_A)` — 
- `curve_on(ax, xs, ys, color=WHITE, stroke_width=3, max_pts=120)` — 超出 ax 的 y 範圍的點會被剪掉（只剪兩端；中間不要有斷開）。
- `density_fill(ax, xs, ys, color=SIM, opacity=0.35, max_pts=120)` — 
- `ck_fan(ax, x0, x1, t1, n_slices, n_paths=12, seed=0, spread=1.0, color=TEAL_C)` — 
- `sediment_column(origin=ORIGIN, width=1.6, height=3.6, n=160, l_frac=0.25, seed=0)` — 
- `phase_cloud(ax, X, V, max_pts=400, color=BEAD_COLOR, radius=0.025)` — 
- `phase_cloud_update(group, ax, X, V)` — 
- `level_ladder(levels, origin=ORIGIN, width=1.6, dy=0.55, color=YELLOW, labels=None)` — 
- `tri_matrix(n=5, origin=ORIGIN, cell=0.42, diag_tex='\\theta_0', color=YELLOW)` — 
- `step_rule(origin, kind, length=2.2, color=KICK_COLOR)` — 

## `combkit.draw.kin_draw5`

kin_draw5.py —— Tong《Kinetic Theory》第 4 章（K401–K409：Linear Response）的 ManimGL 畫圖元件（ManimGL 1.7.2）。

常數：`RE_COLOR`、`IM_COLOR`、`POLE_COLOR`、`UHP_COLOR`、`KICK`、`MUTED`

- `complex_plane(x_range=(-2, 2, 1), y_range=(-1.5, 1.5, 0.5), width=4.0, height=3.0, shade_uhp=True)` — 
- `pole_mark(ax, z, size=0.13, color=POLE_COLOR)` — 
- `contour(ax, R, upper=True, color=YELLOW, n=60)` — 
- `chi_panels(origin, w_range, re_vals, im_vals, ws, width=5.0, height=1.7, gap=0.35, y_re=(-1, 1.5, 0.5), y_im=(-2.5, 2.5, 1))` — 
- `kick_train(ax, times, heights, color=KICK)` — 
- `spikes(ax, xs, hs, color=IM_COLOR, stroke_width=4)` — 
- `chapter_map(items, origin=ORIGIN, w=2.6, h=1.0, gap=0.55, colors=None)` — 

## `combkit.draw.kitsch_fx`

combkit.draw.kitsch_fx —— 「糟糕設計」模板：文字藝術師立體字、過多的描邊與發光、星星邊框、泡泡、閃光（1.234.0）。

常數：`_SYS`、`_USER`、`FONTS`、`TEMPLATES`

- `font(name, size)` — FONTS 裡的名稱（或字型檔路徑）→ PIL 字型；都找不到就用 Pillow 內建字型（沒有中文）。
- `rgb(h)` — 
- `word(text, size=220, font_name='hei', sx=1.0, sy=1.0, shear=0.0, vertical=False, gap=0.0)` — 字 → 緊貼邊界的遮罩（PIL "L"）。sx、sy：寬高各拉幾倍；shear > 0 往右斜；vertical：直排；gap：字距（字高的倍數）。
- `extrude_index(sil, n, dx, dy)` — 剪影 sil（0..1）沿 (dx, dy) 一格一格平移 n 次。回傳 (側面的透明度, 每個像素最靠前的是第幾層 1..n，沒有就是 0)。
- `style(mask, fill='#FFFFFF', grad=None, bevel=0.0, outline=(), extrude=None, glow=None, shadow=None)` — 遮罩 → 彩色 RGBA 圖（四周自動留邊）。由下往上疊：發光、陰影、立體側面、描邊（外到內）、字。
- `rotate(img, deg)` — 
- `arch(img, bend=0.25)` — 拱形字：每一直行往下移 bend·高·(x 到中心的距離)²；bend < 0 往上拱。
- `glitch(img, rng, bands=4, shift=0.18)` — 把圖切成幾條橫帶，各自左右錯開（最多 shift·寬）。
- `strike(img, color='#E01010', note='-100', note_size=None)` — 在圖上劃一條斜線，右上角寫一行手寫的改正（note）。回傳加大後的圖。
- `halftone_bg(size, c1='#F7C62F', c2='#F2A81D', pitch=22, r=0.3, glow='#FFF3A0')` — 網點背景：底色 c1、交錯排列的點 c2（半徑 r·pitch），中間用 glow 打亮。
- `moire_bg(size, c1='#F58A1F', c2='#FFD24A', ring=11.0, grid=7.0, centers=((0.5, 0.5),))` — 同心圓網紋：幾組同心圓和一張斜格子相乘再取正負，看起來像指紋又像舊印刷的網紋。
- `panel_bg(size, bars=((0.0, 0.5, 1.0, 0.5), (0.52, 0.0, 0.52, 0.5)), width=0.03, bg='#FFFFFF', ink='#000000')` — 白底、黑色粗線分格。bars 是 (x0, y0, x1, y1)（0..1）的線段；width 是線寬（畫面寬的倍數）。
- `star(d=80, fill='#FFFFFF', edge='#F59A1B', points=5, inner=0.42)` — d×d 的星星，白色加外框。
- `sphere(d=200, color='#E8101C', spec=0.9)` — 打了光的球（1990 年代 3D 軟體的那種）。
- `molecule(d=260, big='#E8101C', small='#F2F2F2', angle=104.5, turn=0.0)` — 水分子：一顆大球加兩顆小球，夾角 angle 度；turn 是整個轉幾度。
- `bubble(d=200, tint='#FFFFFF')` — 半透明的肥皂泡：邊緣亮、中間幾乎透明、左上一個亮點。
- `sparkle(d=160, color='#FFFFFF')` — 四角的閃光。
- `cylinder(w=200, h=260, color='#F07818', ink='#7A3C08')` — 橘色圓柱（向量畫法：橢圓頂、矩形身、粗外框）。
- `scatter(size, rng, make, n, smin, smax, margin=0.0, alpha=1.0)` — 透明底的一層：n 個 make(邊長) 的小圖隨機撒在 size 的畫面上，邊長在 smin..smax（像素）。
- `star_border(size, d=70, fill='#FFFFFF', edge='#F59A1B', inset=0.035, wobble=0.012, seed=0)` — 沿四邊排一圈星星（位置和角度各抖一點）。
- `lace_border(size, band=0.05, color='#DDE6F2', ink='#9FB0C8')` — 蕾絲花邊：四邊一條淺色帶，內緣是一排半圓，帶子上打一排小洞。
- `chain(size, a, b, link=46, color='#C9CDD4', ink='#5B6068')` — 從 a 到 b（像素座標）的一條鐵鍊：橢圓環一正一側交替。
- **class `Kitsch`** — 一張圖＝背景＋一層一層的圖。put 的 (cx, cy) 是中心位置，用畫面寬高的倍數（0..1，可以超出一點）。
  - `.put(name, img, cx=0.5, cy=0.5, deg=0.0)` — 
  - `.full(name, layer)` — 整張畫面大小的一層（裝飾）。
  - `.names()` — 
  - `.flatten()` — 
  - `.mobs(height=8.0, folder=None, prefix='kitsch_', center=(0.0, 0.0, 0.0))` — → (背景的 ImageMobject, {名稱: ImageMobject})；整張圖高 height，中心在 center。每一層存成 folder 裡的一張 PNG。
- `tpl_star(lines=('今天也要', '好好微分'), size=1440, seed=1)` — 黃色網點、星星邊框、泡泡；上面一行藍色立體黑體，下面一行銅色浮雕明體。
- `tpl_lace(lines=('我是', '交換環的', '理想', '（真子集）', 'Q.E.D.'), size=1440, seed=2)` — 藍底網紋、蕾絲花邊、四角鐵鍊；綠色深立體字、紅色斜體加黃邊加發光、藍色大字、括號小字、拱形英文。
- `tpl_molecule(lines=('你不要', '再', '除以零了', '在'), size=1440, seed=3, note='-100')` — 橘色網紋、水分子、閃光；白字黑邊、紅色浮雕大字、冰藍浮雕字，旁邊一個被劃掉的錯字（lines[3]）和手寫的扣分。
- `tpl_balls(lines=('就因為你們這些人都不寫單位', '答案才會', '差一千倍', '期末了才發現'), size=1440, seed=4)` — 紫色網點、彩色大球、泡泡；硬壓扁的紅邊黑字、螢光綠斜體立體字、桃紅深立體字、白色發光直排字。
- `tpl_rollcall(face, lines=('集合 S', '屬於', '不屬於', '我也算嗎'), size=(1440, 1280), seed=5, n_crowd=9)` — 白底黑粗線分三格：左上一張臉加一個詞，右上四張臉，下面一群臉各喊一聲（字大小不一、有的橫條錯位），角落一個不是臉的東西。
- `check()` — 

## `combkit.draw.klein_art`

klein_art.py —— Indra 的珍珠（kleinart）的畫法：純色底、無光暈。

常數：`_NEW`

- **class `KleinPlate`** — 
  - `.segments(fr, name, S, cols, width=1.6, maxlen=None)` — maxlen：比這長的線段不畫（端點在 ∞ 附近的線段會橫過整個畫面）；預設是畫框寬度的 5%。
  - `.rings(fr, name, items, mask=None)` — mask = R：畫完後把 |z| > R 的地方塗回底色（例如只看單位圓盤裡面）。
  - `.cpoints(fr, name, Z, cols, r=3.0)` — 

## `combkit.draw.landau_art`

landau_art.py —— landauart（磁場裡的量子）的畫法：純色底、細線、無光暈。

常數：`_NEW`

- `arrow(P, Q, col, w, head, ang=26.0)` — 
- `dashed(P, on, off, col, w)` — 
- `proj(P3, elev=18.0, azim=0.0)` — 先繞 z 轉 azim（度），再從仰角 elev 看：右 = x'，上 = z cos e + (−y') sin e ⋯；深度 > 0 朝向觀者。
- `depth_items(XY, depth, col, bg, w, back=0.35, w_back=None)` — 深度 ≥ 0 的段用 col，< 0 的用 col 與 bg 的混色（比例 back）。
- `cyc_rgb(u, cols)` — 
- `axis_items(box, col, w=2.0)` — 
- **class `LanPlate`** — 

## `combkit.draw.landau_draw`

landau_draw.py —— 「磁場裡的量子粒子」系列的調色盤與畫圖元件（ManimGL；場景代理人讀這段）

常數：`BG`、`CLASSIC`、`PSI`、`AFIELD`、`SYMG`、`BFLUX`、`LEVEL`、`FERMI`、`GRID`、`GOOD`、`DIM`、`AURORA`、`GOLDS`、`PHASE_WHEEL`、`PALETTE`、`IMG_DIR`、`_WHEEL`

- `line_axes(x_range=(-3, 3, 1), y_range=(0, 1, 0.5), width=9.0, height=4.0)` — 
- `plane_axes(half=3.0, side=5.0, step=1.0)` — 
- `curve(axes, xs, ys, color=LEVEL, width=3.0)` — 
- `dashed(vmob, n=40)` — 
- `vec_arrow(axes, base, vec, color=CLASSIC, scale=1.0, thickness=3.0)` — 
- `arrow_field(axes, f, box, n=11, color=AFIELD, max_len=0.45, r_skip=0.0, opacity=0.85)` — box = (x0, x1, y0, y1)；長度 ∝ √|f|，最長 max_len（畫面單位）；r_skip 內不畫。
- `b_marks(axes, box, n=5, kind='out', color=BFLUX, r=0.09, opacity=0.6)` — 
- `level_ladder(axes, energies, x0, x1, colors=None, width=3.0)` — 
- `bars(axes, xs, hs, width=0.6, color=PSI, opacity=0.85)` — 
- `heat_image(axes, Z, box, vmax=None, color=PSI, gamma=0.7)` — Z[i, j]：x_i（橫）、y_j（縱）。透明→color→近白。回傳 ImageMobject（不能進 VGroup，用 Group）。
- `phase_rgb(phase)` — 
- `phase_color(phase)` — 
- `phase_rgba(amp, phase, gamma=0.6)` — 
- `phase_image(axes, psi, box, gamma=0.6)` — 
- `phase_wheel(radius=0.35, n=42)` — 
- `density_bands(axes, center, edges, values, color=PSI, max_opacity=0.9)` — edges：半徑的邊界（數學單位，長度 len(values)+1）；values：每一帶的密度（自動歸一到最大）。
- `flux_tube(radius=0.18, color=BFLUX)` — 
- `solenoid(height=1.6, width=0.5, turns=7, color=BFLUX)` — 
- `project(v3, elev=20.0, azim=-60.0, scale=1.0, center=ORIGIN)` — 方位角 azim、仰角 elev（度）；回傳畫面點（numpy 3 維，z = 0）。
- `depth(v3, elev=20.0, azim=-60.0)` — 
- `polyline3d(points, elev=20.0, azim=-60.0, scale=1.0, center=ORIGIN, color=PSI, width=3.0)` — 
- `arrow3d(a, b, elev=20.0, azim=-60.0, scale=1.0, center=ORIGIN, color=FERMI, thickness=3.0)` — 
- `latitude(theta, radius=1.0, elev=20.0, azim=-60.0, center=ORIGIN, color=GRID, width=2.0, n=120)` — 緯度圈 θ（從 +z 量），前半實線、後半虛線。
- `sphere_outline(radius=1.5, elev=20.0, azim=-60.0, center=ORIGIN, color=GRID, width=2.0)` — 
- `bloch_sphere(radius=1.4, elev=20.0, azim=-60.0, center=ORIGIN, color=GRID)` — 
- `bloch_arrow(n3, radius=1.4, elev=20.0, azim=-60.0, center=ORIGIN, color=PSI)` — 
- `cone(half_angle, length=2.0, elev=20.0, azim=-60.0, center=ORIGIN, scale=1.0, n=10, color=GRID, opacity=0.5)` — 以 +z 為軸、頂點在原點的圓錐：n 條母線＋口緣（緯度圈）。
- `dial(center=ORIGIN, radius=0.5, color=GRID)` — 
- `dial_dot(d, phase, color=AFIELD, radius=0.07)` — 
- `label_box(*parts, font_size=26, color=WHITE, frame=GRID)` — 

## `combkit.draw.lattice_art`

lattice_art.py —— 格與球堆積（latticeart）的畫法：純色底、無光暈。

常數：`_NEW`

- **class `LatticePlate`** — 
  - `.discs(fr, name, layers)` — 

## `combkit.draw.lattice_draw`

lattice_draw.py —— 《Elements of the Random Walk》第 2 章（格子上的生成函數）的畫圖元件（ManimGL）。數學在 walk_gf.py（先算、再畫）。

常數：`SITE_COLOR`、`NEIGHBOR_COLOR`、`TRAIL_COLOR`、`POS_COLOR`、`NEG_COLOR`、`ZERO_COLOR`、`GRID_COLOR`、`START_COLOR`、`END_COLOR`、`DEPTH`

- `lat_point(x: float, y: float, cell: float=0.5, origin=ORIGIN)` — 
- `lattice_lines(n: int, cell: float=0.5, origin=ORIGIN, color=GRID_COLOR, stroke_width: float=1.5)` — 
- `lattice_dots(n: int, cell: float=0.5, origin=ORIGIN, radius: float=0.035, color=GREY_C)` — 
- `count_grid(values: dict, cell: float=0.5, origin=ORIGIN, font_size: float=22, color=WHITE, zero_dots: bool=False, n: int | None=None)` — values：{(x, y): 整數}。數字的自訂屬性 .lat_xy = (x, y)。zero_dots=True 時，−n..n 裡值為 0 的格點畫小灰點。
- `grid_number(g: VGroup, x: int, y: int)` — 
- `neighbor_star(cell: float=0.9, origin=ORIGIN, labels: bool=True, font_size: float=26)` — 
- `trail(points, cell: float=0.2, origin=ORIGIN, color=TRAIL_COLOR, stroke_width: float=3, ends: bool=True, end_radius: float=0.07)` — 
- `heat_color(v: float, vmax: float=1.0)` — 
- `heatmap(fn, x_range=(-PI, PI), y_range=(-PI, PI), n: int=30, width: float=4.0, height: float | None=None, origin=ORIGIN, vmax: float=1.0, opacity: float=1.0)` — 色塊 (i, j)：i 是列（由上往下）、j 是行（由左往右）；中心值 fn(x_j, y_i)。
- `heat_cells(values: dict, cell: float=0.2, origin=ORIGIN, vmax: float=1.0)` — 
- `bz_frame(width: float=4.0, origin=ORIGIN, labels: bool=True, color=GREY_B, font_size: float=24)` — 
- `roots_of_unity(n: int, radius: float=1.2, origin=ORIGIN, m: int=1, color=TEAL)` — 
- `root_chain(n: int, m: int=1, length: float=0.8, origin=ORIGIN, color=TEAL)` — 
- `iso_point(x: float, y: float, z: float, unit: float=1.0, origin=ORIGIN)` — 
- `lattice3d(kind: str='sc', unit: float=1.0, origin=ORIGIN, color=TEAL, cube_color=GREY_D)` — 
- `branch_cut(axes: Axes, x0: float, x1: float, color=RED, amp: float=0.06, teeth: int=14, stroke_width: float=3)` — 

## `combkit.draw.lebesgue_integral_draw`

lebesgue_integral_draw.py（由 apostol_ma 的 codes\utils\ma_lebesgue_draw.py 同步）—— Apostol 第 10 章的畫圖元件（ManimGL 1.7.2；場景記作 LBD：from combkit.draw import lebesgue_integral_draw as LBD）

常數：`F_COLOR`、`STEP_COLOR`、`DOM_COLOR`、`SEQ_COLOR`、`POS_COLOR`、`NEG_COLOR`、`OK_COLOR`、`BAD_COLOR`、`NA_COLOR`、`GRID_COLOR`

- `tex(s, size=30, color=WHITE)` — 
- **class `_Plot`** — 
  - `.pt(x, y)` — 
- **class `StepLadder`** — 
  - `.curve(f, x0=None, x1=None, color=F_COLOR, width=4, ylim=None)` — 
  - `.steps(f, a, b, N, decreasing=False, color=STEP_COLOR, opacity=0.45)` — 
- **class `IntBoard`** — 
  - `.fill_now(cells)` — 
  - `.fill_anim(cells, lag_ratio=0.06)` — 
  - `.cell_box(row, col, color=YELLOW)` — 
  - `.row_box(row, color=YELLOW)` — 
  - `.col_box(col, color=YELLOW)` — 
  - `.reason(row, col, font_size=24)` — 
- **class `DomPlot`** — 
  - `.band(g, x0=None, x1=None, color=DOM_COLOR, opacity=0.2, lower=True, n=300)` — 
  - `.graph(f, x0=None, x1=None, color=SEQ_COLOR, width=3, ylim=None)` — 
- `pos_neg(axes, f, x0, x1, n=300)` — 
- `cantor_line(nl, levels, fat=False, color=YELLOW, width=7)` — 
- `cover_bars(nl, centers, lengths, color=TEAL, height=0.18, opacity=0.6)` — 

## `combkit.draw.limits_continuity_draw`

limits_continuity_draw.py（由 apostol_ma 的 codes\utils\ma_limits_draw.py 同步）—— Apostol 第 4 章的畫圖元件（ManimGL 1.7.2；場景記作 LD：from combkit.draw import limits_continuity_draw as LD）

常數：`EPS_COLOR`、`DELTA_COLOR`、`OK_COLOR`、`BAD_COLOR`、`GRAPH_COLOR`、`LIMIT_COLOR`、`GRID_COLOR`

- `plot_axes(x_range, y_range, width=6, height=4, labels=True, font_size=20)` — x_range、y_range = (min, max, step)；ManimGL 的刻度從 min 起每 step 一個，所以 min 必須是 step 的整數倍（assert）。
- `curve(axes, f, x0, x1, n=400, color=GRAPH_COLOR, width=4, ylim=None)` — 
- `hole(axes, x, y, color=GRAPH_COLOR, radius=0.07)` — 
- `solid(axes, x, y, color=GRAPH_COLOR, radius=0.07)` — 
- **class `EpsDeltaStage`** — 
  - `.band(eps, L=None)` — 
  - `.window(delta, center=None)` — 
  - `.verdict(delta, eps, center=None, n=300, L=None)` — 
- **class `SeqTail`** — 
  - `.band(eps, L=None)` — 
  - `.N_mark(N)` — 
  - `.tail(N, color=OK_COLOR)` — 
- **class `KeepBoard`** — 
  - `.fill_now(cells)` — 
  - `.fill_anim(cells, lag_ratio=0.06)` — 
  - `.cell_box(row, col, color=YELLOW)` — 
  - `.row_box(row, color=YELLOW)` — 
  - `.col_box(col, color=YELLOW)` — 
  - `.reason(row, col, font_size=24)` — 
- `pullback(axes, f, ylo, yhi, x0, x1, color=YELLOW, n=800)` — 
- `cobweb(axes, f, x0, n, color=YELLOW, width=2.5)` — 
- `sine_curve(axes, x0=0.004, color=GRAPH_COLOR, n=3000)` — 
- `step_graph(axes, x0=0, x1=1, color=GRAPH_COLOR, jumps=None)` — ML.jump_F 的圖：在每個 ML.JUMP_Q 跳 2⁻ᵏ；跳點下面實心（F(q) = F(q−)，左連續）、上面空心（F(q+)）。.dots[q]、.segs

## `combkit.draw.little_art`

little_art.py —— 多項式的根與特徵值（littleart）的畫法：純色底、無光暈。

常數：`_NEW`

- `count_png(cnt, stops, path, gamma=1.0, eq=True, bands=0)` — 
- `ridge(xs, ys, base, fill, line, width=1.6, opacity=1.0)` — xs、ys：場景座標的曲線；base：底線的 y。回傳 (填色的多邊形, 描邊)。
- **class `LittlePlate`** — 
  - `.counts(fr, name, make, stops, gamma=1.0, eq=True, bands=0)` — 

## `combkit.draw.lobe_art`

lobe_art.py —— 切削穩定葉（lobeart）的畫法：(Ω, w) 平面的分階點陣（等高線版畫）＋向量細線；純色底、無光暈。

- `smooth_bands(F, shape, levels, order=3)` — 
- `nearest_up(K, shape)` — 
- `soft_up(K, shape, classes=None)` — 
- `stack_rgb(idx, cols, bg)` — 
- `ridge_poly(x, y, base)` — 
- **class `LobePlate`** — 

## `combkit.draw.manta`

會拍翅的魟魚（manta ray），給 ManimGL 用的假 3D。

常數：`TAU`、`MANTA_COLORS`、`FIN_POINTS`

- `rot_x(t)` — 
- `rot_y(t)` — 
- `rot_z(t)` — 
- `manta_rings(nu=40, m=12)` — 靜止的身體網格。回傳 (P, u)：P 形狀 (nu+1, m, 3)，u 形狀 (nu+1,)。
- `tail_points(n=8)` — 尾巴中心線（模型座標），n+1 個點，往 −z 延伸。
- `flap_dy(u, t, omega=2.6, phase=0.0, amp=0.36, lag=1.2)` — 翼展座標 u 的斷面在時間 t 的上下位移。
- `flapped(P, u, t, **kw)` — 把拍翅位移加到靜止網格上（整圈一起移動）。
- **class `Manta`** — 會拍翅的魟魚。每格依 ValueTracker 重算網格、投影、排序、著色。
  - `.add_driver(fn)` — 
  - `.model_rot()` — 
  - `.cam_rot()` — 
  - `.project(W)` — 世界座標 (…, 3) → 畫面座標 (…, 2) 與到相機的距離 (…)。
  - `.to_world(X)` — 
  - `.current_mesh()` — 
  - `.refresh()` — 
  - `.screen_bbox()` — 目前魟魚在畫面上的範圍 (xmin, xmax, ymin, ymax)（只算看得到的面）。
- `water_image(path=None, w=1280, h=720, top='#3FA3B5', mid='#0F5A78', bottom='#04182B', seed=0)` — 畫一張水下漸層圖（上亮下暗，頂端中間有一團光），存成 PNG 並回傳路徑。
- **class `Seawater`** — 背景：漸層圖、幾道會晃的光束、往上漂的小粒子。用 self.add(*sea) 或 self.add(sea)。
- `check(verbose=True)` — 

## `combkit.draw.mdraw`

mdraw.py —— milling_dde 的畫圖模組（ManimGL 1.7.2；數學由 utils\dde_core.py（DC）與 utils\milling_core.py（MC）算）

常數：`HERE`、`COLORS`

- `source_tag(text='依據講義的數值計算', font_size=18)` — 
- `polyline(points, color=WHITE, width=3.0)` — 
- **class `Plot`** — 有刻度的座標圖。x_range=(x0, x1)、y_range=(y0, y1) 可以不含 0（內部平移成 0..(x1−x0)）。
  - `.c2p(x, y)` — 
  - `.clip_y(y)` — 
  - `.curve(xs, ys, color=COLORS['curve'], width=3.0, max_points=200, clip=True)` — 
  - `.vline(x, color=GREY_B, width=1.5, dashed=True)` — 
  - `.hline(y, color=GREY_B, width=1.5, dashed=True)` — 
  - `.history_band(t, tau, color=COLORS['history'], opacity=0.35)` — 
  - `.dot(x, y, color=COLORS['now'], radius=0.06)` — 
- **class `ComplexPlane`** — 複數平面：Re、Im 軸＋單位圓（unit_circle=False 可關掉）。scale = 每單位幾個畫面單位。
  - `.n2p(z)` — 
- **class `Cutter`** — 端銑刀俯視圖：圓形刀身＋n_teeth 個三角形刀齒。角度 φ 從 +y 軸量起、順時針為正（報告圖 1 的慣例：φ_j = Ω t + 2πj/N）。
  - `.tooth_angle(j)` — 
  - `.tooth_tip(j)` — 
  - `.set_angle(phi0)` — 
  - `.in_cut(j, phi_en, phi_ex)` — 
- `workpiece(cutter, aD, mode='down', length=2.2, thickness=0.6, color='#6B5B4A')` — 工件（俯視，報告圖 1(b)(c)）：沿 x 進給，徑向切寬 a = aD·D。
- `check()` — 

## `combkit.draw.mod_art`

mod_art.py —— 模形式的色相圖（modart）的畫法：Poincaré 圓盤與上半平面上的相位圖（domain coloring）；純色底、無光暈。

- `disk_build(f, cols, nb=12, step=1.0, light=0.35, bg='#000000')` — 
- `half_build(f, cols, nb=12, step=1.0, light=0.35, bg='#000000', ymin=0.01)` — 
- **class `ModPlate`** — 

## `combkit.draw.motion_fx`

motion_fx —— Motion Prompt 動態效果的 ManimGL 版（「搬數字」移植：時間、緩動、幅度照原規格，畫法換成 ManimGL 物件）。

常數：`PX`、`GLYPHS`、`STEP`、`GLITCH_TABLE`

- `back_in(t, s=1.70158)` — 
- **class `Scramble`** — 亂碼 → 由左到右鎖定成 word。原規格：第 i 格在 0.45+0.18i 秒鎖定；亂碼每 4.7/76 秒換一次；
  - `.begin()` — 
  - `.interpolate_mobject(alpha)` — 
- **class `CountUp`** — DecimalNumber 從 0 衝到 target：值 = target(1−(1−p)^4)，p 在 0.05–2.5 秒（原規格 0.45–2.9 去掉淡入）；
  - `.interpolate_mobject(alpha)` — 
- **class `ImpactDrop`** — mob 從畫面上方落到它目前的位置：0–0.32 秒三次加速（落下時縱向拉長 1.12 倍），落地後 0.3 秒內
  - `.interpolate_mobject(alpha)` — 
  - `.finish()` — 
- `heart(size=1.0, color='#FF6B6B')` — 心形（參數式 16sin³t、13cos t − 5cos2t − 2cos3t − cos4t），寬約 size。
- **class `Pulse`** — 心跳：每拍 1.175 秒，「撲通」雙拍：scale = 1 + 0.26·G(0.2 s, 0.065) + 0.15·G(0.44 s, 0.07)，
  - `.interpolate_mobject(alpha)` — 
- `glitch_frames(rgba, steps=5, start=0, scale=None)` — 點陣圖（H×W×4 uint8）→ steps 張故障畫面（#023：紅青錯位＋橫切片位移＋三條色條；不改變亮度）。
- `rgba_gif(frames, path, ms=140)` — RGBA 陣列串列 → 透明底 GIF（第 0 號色是透明），給 ManimGL 的 Sprite 用。
- **class `Glitch`** — 向量物件（文字、公式）的 #023：每 0.14 秒換一種干擾——紅（左下）／青（右上）錯位的影子、
  - `.begin()` — 
  - `.interpolate_mobject(alpha)` — 
  - `.finish()` — 
- `ease_in_out_cubic(t)` — 
- **class `LineDraw`** — #004：筆畫以「修剪路徑」畫出（三次緩入緩出，原規格 1.55 秒），筆尖帶一顆黃點（白心）。
  - `.interpolate_mobject(alpha)` — 
  - `.finish()` — 
- `back_out(t, s=1.70158)` — 
- **class `Stagger`** — #002：一排長條依序從底線長出來。第 i 條在 0.15 + 0.12i 秒開始，0.5 秒內以 backOut（s = 2.6）長到全高
  - `.interpolate_mobject(alpha)` — 
- `ease_in_out_quad(t)` — 
- **class `Blinds`** — #138 的「搬數字」版：畫面切成 7 條橫帶，每一條同時從上緣往下打開（二次緩入緩出，1.25 秒）。
  - `.interpolate_mobject(alpha)` — 
- `boil(vmob, amp_px=3.5, fps=10.0, seed=0)` — #136：線條畫不動，但每 0.1 秒（4.7 秒 47 次）每個點都重新加上固定雜湊的偏移（±3.5 px），
- `stop_boil(vmob)` — 
- `check()` — 不開視窗：數值規格與原作一致（鎖定時間、計數曲線、搖晃包絡、心跳峰值）。

## `combkit.draw.multivariable_calculus_draw`

multivariable_calculus_draw.py（由 apostol_ma 的 codes\utils\ma_multivar_draw.py 同步）—— Apostol 第 12 章的畫圖元件（ManimGL 1.7.2；場景記作 MVD：from combkit.draw import multivariable_calculus_draw as MVD）

常數：`F_COLOR`、`GRAD_COLOR`、`DIR_COLOR`、`LIN_COLOR`、`IMG_COLOR`、`ERR_COLOR`、`OK_COLOR`、`BAD_COLOR`、`NA_COLOR`、`GRID_COLOR`、`NEG_COLOR`、`ZERO_COLOR`、`POS_COLOR`

- `tex(s, size=30, color=WHITE)` — 
- `heat_color(v, vmin, vmax)` — 
- **class `FieldPlane`** — 
  - `.pt(x, y)` — 
  - `.heat(f, n=40, vmin=-1.0, vmax=1.0, opacity=0.85)` — 
  - `.contours(f, levels, color=F_COLOR, n=161, width=2)` — 
  - `.arrow(p, v, color=GRAD_COLOR, scale=1.0, width=5)` — 
  - `.ray(c, u, t0, t1, color=DIR_COLOR, width=3)` — 
  - `.param(fx, fy, t0, t1, color=F_COLOR, n=200, width=3)` — 
  - `.dot(p, color=YELLOW, radius=0.06)` — 
- **class `SliceGraph`** — 
  - `.pt(t, y)` — 
  - `.graph(F, t0=None, t1=None, color=F_COLOR, width=4, ylim=None)` — 
  - `.tangent(t0, y0, slope, half=0.8, color=LIN_COLOR, width=3)` — 
- **class `WarpPair`** — 
  - `.src_grid(c, r, n=6, color=F_COLOR, width=2)` — 
  - `.img_grid(F, c, r, n=6, color=IMG_COLOR, width=2)` — 
  - `.lin_grid(J, c, Fc, r, n=6, color=LIN_COLOR, width=2)` — 
  - `.vec_pair(c, v, F, J)` — 
- **class `MatBox`** — 
  - `.cell(i, j)` — 
  - `.row(i)` — 
  - `.col(j)` — 
  - `.row_box(i, color=YELLOW)` — 
  - `.col_box(j, color=YELLOW)` — 
  - `.cell_box(i, j, color=YELLOW)` — 
- **class `MVBoard`** — 
  - `.fill_now(cells)` — 
  - `.fill_anim(cells, lag_ratio=0.06)` — 
  - `.cell_box(row, col, color=YELLOW)` — 
  - `.row_box(row, color=YELLOW)` — 
  - `.col_box(col, color=YELLOW)` — 
  - `.reason(row, col, font_size=24)` — 
- `stair_path(plane, c, v, color=DIR_COLOR)` — 
- `delta_rect(plane, c, h, k, color=YELLOW, font_size=26)` — 

## `combkit.draw.neuro_art`

neuro_art.py —— 神經的節拍（neuroart）的畫法：放電條碼、膜電位色條、相平面的方向色帶、像素數字；純色底、無光暈。

- `direction_bands(f, X, Y, k=8, sx=1.0, sy=1.0)` — 
- `strip_rgb(F, cols, lo, hi, bands=0)` — 
- `hist_bands(P, box, shape, levels)` — 
- `pixel_digit(plate, s, c, size, on, off, gap=0.12)` — 
- **class `NeuroPlate`** — 

## `combkit.draw.numeral_art`

numeral_art.py —— 同心環數字的畫法（ringnum）。數學在 combkit.ring_numerals。

常數：`SEG_GAP`、`KEY_Y`、`ART_Y`、`GAP`、`ARC_LINE`

- `lerp_hexes(a, b, t)` — 
- `place_colors(stops, n)` — 
- `sector(c, r0, r1, a0, a1, color)` — 環上的一格；角度由正上方順時針量，單位是弧度。
- `glyph(n, c, u, cols, slot)` — 
- `glyph_layout(terms, u)` — 
- `key_layout(u)` — 0–20 的中心座標，排在底部一行。
- **class `NumeralPlate`** — 
  - `.caption()` — 
  - `.art()` — 
- `arc_radius(k, u)` — 第 k 環中心線的半徑，和格子版的環同心。
- `arc_stroke(c, r, theta, t, color)` — 從正上方順時針走 theta 弧度的圓頭粗線；theta = 0 就是一個圓點。
- `arc_glyph(n, c, u, color)` — 
- **class `ArcPlate`** — 
  - `.art()` — 
- `circle_glyph(n, c, u, color)` — 
- **class `CirclePlate`** — 
  - `.art()` — 

## `combkit.draw.nv_draw`

nv_draw.py —— atom_zen（Saiphet & Braun, PRA 2025）共用的 ManimGL 畫圖元件。

常數：`R_COLORS`、`G_STYLES`、`CARBON`、`NITROGEN`、`VACANCY`、`SPIN_COLOR`

- `level_diagram(levels, labels, width=1.6, scale=1.0, colors=None, label_size=24, x=0.0, y0=0.0)` — levels：能量（任意單位）；scale：單位→畫面高度。標籤放在線的右邊。
- `nv_center(scale=1.0, show_axis=True)` — 二維投影的 NV 示意：中心是空位，三個碳＋一個氮在四面體頂點；主軸（N–V 連線）畫成箭頭。
- `nv_chain(N, r_vis=0.9, origin=ORIGIN, radius=0.14, arrow_len=0.45, color=NITROGEN, direction=None)` — N 顆 NV 沿 direction（預設畫面上的 (1, 0.55) 斜線）等距排列；每顆附一個向上的自旋箭頭（主軸同向）。
- `tn_chain(N, kind='mps', spacing=1.0, radius=0.22, origin=ORIGIN, color=BLUE, leg=0.55, thick=10)` — 張量圖。mps：一條向上的物理腿；mpo：上下各一條；mpdo：一條粗腿（維度 d²）。
- `plot_frame(x_range, y_range, width=6.0, height=3.6, x_label=None, y_label=None, font_size=20, x_decimals=2, y_decimals=1, label_size=24, with_numbers=True)` — 
- `curve(axes, xs, ys, color=WHITE, width=3, dash=None)` — 
- `sv_bars(values, width=5.0, height=2.5, log=True, floor=-8, color=BLUE, gap=0.15)` — 奇異值長條圖：log=True 時高度 ∝ (log10 v − floor)。
- `dim_bar(value, max_log=12.0, length=6.0, height=0.32, color=BLUE)` — 以 log10(value) 為長度的橫條（左端對齊原點）。
- `legend(items, font_size=20, line_len=0.5, buff=0.12)` — 

## `combkit.draw.orbit_art`

orbit_art.py —— 多體舞蹈（orbitart）的畫法：純色底、無光暈。

常數：`_NEW`

- `fade_items(P, col, bg, k=24, w0=0.8, w1=2.6, lo=0.15)` — 
- **class `OrbitPlate`** — 

## `combkit.draw.osc_draw`

osc_draw.py —— 對稱群與耦合振盪子的畫圖元件（ManimGL）。數學在 symosc.py（先算、再畫）。

常數：`C_I`、`C_J`、`C_K`、`MASS_COLOR`、`SPRING_COLOR`

- `tri_points(radius: float=1.5, center=ORIGIN)` — 
- `spring(p, q, coils: int=7, amp: float=0.08, color=SPRING_COLOR, stroke_width: float=2.5)` — 
- `osc_triangle(radius: float=1.5, center=ORIGIN, labels: bool=True, font_size: float=26)` — 
- `masses_updater(tracker_fn, radius: float=1.5, center=ORIGIN, amp: float=0.45, color=MASS_COLOR)` — 
- `radial_bars(values, radius: float=1.5, center=ORIGIN, scale: float=0.35, color=MASS_COLOR, width: float=7)` — 
- `phasor(z: complex, at, scale: float=0.45, color=YELLOW, zero_dot: bool=True)` — 
- `phasors(zs, points, scale: float=0.45, color=YELLOW, zero_dot: bool=True)` — 
- `level_diagram(levels, x: float=0.0, y0: float=-2.0, yscale: float=1.0, width: float=1.2, color=WHITE, font_size: float=26, label_side=RIGHT)` — 
- `q8_positions(r_in: float=0.9, r_out: float=1.9, center=ORIGIN)` — 
- `q8_graph(pos: dict, mul, font_size: float=26, node_radius: float=0.22)` — mul(a, b) 是 Q8 的乘法（symosc.q8_mul）。

## `combkit.draw.p2_pal`

p2_pal.py —— 以《Portal 2》8 張風格各不相同的代表地圖為靈感的 8 個調色盤，登記進 art_kit.PAL。

常數：`_NEW`、`P2`、`P2_MAPS`

- `check(verbose=True)` — 
- `swatch_sheet(out, names=None, w=1920, h=1080)` — 每個調色盤一列色票（names 預設全部 8 個）：左邊是底色漸層與地圖名，右邊 7 個顏色方塊（下面是截圖統計到的 6 個顏色，小格）。

## `combkit.draw.perm2_draw`

perm2_draw.py —— sjt_perm 第二輯（排列多面體、Heap、Fisher–Yates、Hamilton）的 ManimGL 畫圖元件

常數：`LETTER_COLORS`、`PLACE_MANIM`

- `letter_color(ch: str)` — 
- **class `LetterRow`** — 
- `letter_swap_anim(row, i: int, j: int, arc: float=PI / 2, **kwargs)` — 
- `hedron_edges_by_place(n: int, pts: dict, width: float=3.0, view=None)` — 
- `hexagon_tiles(R: int=2, cell: float=1.0, center=ORIGIN)` — A*_2 的格點 L = a·(1,1,−2) + b·(1,−2,1)，每塊是 SD.hedron_points(3) 平移 L 後的六邊形。
- **class `GraphView`** — 
- `cycle_overlay(view: GraphView, cyc, color=YELLOW, width: float=7.0, closed: bool=True)` — 
- `solid_edges(view, name: str, cycle=None, scale: float=1.0, width: float=2.5, cycle_color=YELLOW)` — 
- **class `Board`** — 
  - `.center_of(k: int)` — 
- `knight_path(board: Board, tour, color=YELLOW, width: float=3.0, closed: bool=False)` — 
- `bars(values, labels, width: float=5.0, height: float=2.2, color=TEAL, font_size: float=20)` — 
- `heatmap(M, cell: float=0.42)` — 
- `check()` — 

## `combkit.draw.perm_art`

perm_art.py —— 排列多面體的平面藝術（permart）：凸多面體、鋪磚、走法畫成平面色塊與細線；純色底、無光暈。

- `flat2(P3, R, c=(0.0, 0.0), s=1.0)` — 
- `shade(col, nz, bg, k=4, depth=0.55)` — nz = 1 正對觀者（原色），nz → 0 斜到看不見（往 bg 混 depth）；分 k 階。
- `solid_faces(P3, faces, R, c, s, color_of, line=None, sw=0.0, back=False, opacity=1.0)` — faces：perm_forms.hull_faces 的輸出。back=True 時只畫背面（給線框的後半用）。回傳 [(面編號, Polygon)]，由遠到近。
- `seg(a, b, color, width=2.0, opacity=1.0)` — 
- `polyline(P, color, width=2.0, closed=False, opacity=1.0)` — 
- **class `PermPlate`** — 

## `combkit.draw.pers_art`

pers_art.py —— 持續同調的條碼（persart）的畫法：點雲、條碼（每一維一塊，依長度排序）、持續圖；純色底、無光暈。

- `cloud_mob(P, c, s, color, r=0.03)` — 
- `barcode_mob(bars, x0, x1, y0, y1, rmax, cols, gap=0.25, minlen=0.0, thick=None, maxbars=None, max_thick=0.12)` — bars：{維數: [(出生, 死亡)]}（依長度由長到短排好）。maxbars：{維數: 最多畫幾條}。回傳 VGroup。
- **class `PersPlate`** — 

## `combkit.draw.plakat`

plakat.py —— etudiant 共用：BD Plakatbau 標題字型（ManimGL 1.7.2）

常數：`FONT_PATH`、`FAMILY`、`CREDIT`、`CREDIT_EN`、`ALLOWED`

- `register()` — 把字型註冊給 Pango（只對本行程有效，不安裝到系統）。字型檔不在時回傳 False（呼叫端退回正黑體）。
- `check_text(text: str)` — 
- `fix_handles(mob, ratio: float=1.5)` — 修正 ManimGL 1.7.2 把這款「粗糙質感」字型的三次曲線轉成二次曲線時算出的離群控制點
- `plakat(text: str, font_size: float=48, color='#FFFFFF', height: float | None=None, **kw)` — BD Plakatbau 的 Text（已修正離群控制點）；字型檔不在時自動退回微軟正黑體（畫面仍正確，只是字體不同）。
- `code_badge(code: str, color='#F2A541', height: float=0.36, corner=None, buff: float=0.32)` — 右上角的場景代號（例如 'L01'），固定在畫面上。height＝字高（單位）。
- `credit_line(font_size: float=18, color='#8A93A3')` — 片尾小字：字型出處（授權要求）。

## `combkit.draw.plate_mix`

combkit.draw.plate_mix —— 把現成圖片（頭像、線稿）塞進數學物件裡的零件（1.233.0；Pillow＋numpy，畫向量的部分用 ManimGL）。

常數：`PERM4_BASIS`

- `disc_face(img, d, bg, fit=1.12, top=0.07)` — 直徑 d 像素的圓形頭像：底色 bg，圖放大到 fit·d（比圓略大）、頂端在 top·d，胸口的平底讓圓切掉。回傳 d×d 的 RGBA。
- `mosaic(tile_at, rows, cols, cell, gap=0, bg='#121214')` — rows×cols 的拼貼：tile_at(i, j) 回傳 cell×cell 的 PIL 圖（例如 sprite_kit.face_tile）。格子之間與外圈留 gap 像素。
- `packed_discs(C, kind, faces, cols, size=2160, min_r=13, outer='#17171B', margin=0.985)` — C：(N, 3) 的圓 (k, kx, ky)（曲率與曲率乘圓心，gasket_forms.gasket 的格式；k < 0 的是外圓）。kind[i] 決定第 i 個圓
- `cells_image(rgb, cell=24, line=None, width=2)` — (H, W, 3) 的格子顏色 → 每格 cell 像素的圖（最近鄰放大）；line 給顏色就畫格線。
- `glow_rgba(img, a_gain=1.6, v_gain=1.8)` — 黑底的發光圖（浮點 (H, W, 3)，0–1，例如 attractor3d.render 的第一個回傳值）→ 透明底的 RGBA：亮的地方不透明。
- `lineart_points(img, n=240, dark=90, pool=6000, seed=0)` — 線稿上的 n 個點：不透明而且亮度 < dark 的像素隨機取 pool 個，再做最遠點取樣（pers_forms.maxmin）。
- `tone_grid(img, cols, rows, frac=0.92, shift=0, min_filter=5)` — 線稿 → rows×cols 的 (深淺 D ∈ [0, 1]，覆蓋率 M ∈ [0, 1])。人物高度佔 frac·rows 格、貼底、水平置中再右移 shift 格。
- `word_fill(canvas, img, words, box, cell=22, dark='#111111', light='#BBBBBB', thresh=150, min_filter=11)` — 在 canvas（PIL RGB）的 box=(x0, y0, x1, y1) 裡，用 words 的字填滿 img 的剪影：線稿深的地方用粗體 dark，其他用 light。
- `word_outline(canvas, img, words, box, step=25, size=24, color='#AA1122')` — 在 canvas 的 box 裡，把 words 的字沿 img 的外輪廓一個接一個排（字跟著切線轉）。回傳蓋了幾個字。
- `weight_portrait(D, M, line, ink, out_alpha=0.13, gamma=0.5)` — 字重畫像：每格一個宙黑體字（line 循環），字重 100–900 與不透明度跟著深淺 D；人物外面（M ≤ 0.5）用最細、很淡的字。
- `pil_mob(name, make, height, *deps, folder=None, prefix='')` — make() 回傳 PIL 圖 → 用 sprite_kit.cached 存檔 → ImageMobject（高度 height）。deps 變了才重做。
- `braid_pieces(word, cut=3, m=48)` — 辮子 word（±i 表示 σᵢ^±1）每一股每一欄的折線片段：回傳 ([(第幾股, (k, 2) 的版面座標 (x, y))…], 欄數 T, 排列)。
- `braid_mob(word, X, Y, colors, width=15.0, cut=3, m=48)` — 辮子的 VGroup：X(x)、Y(y) 把版面座標（x ∈ [0, T]、y = 1…n）換成畫面座標；第 k 股用 colors[k]。回傳 (VGroup, 欄數 T, 排列)。
- `ring_segments(x, L)` — 週期座標的一條軌跡 x（已取模到 [0, L)）：在繞回起點的地方（相鄰兩點差超過 L/2）斷開，回傳每一段的索引陣列。
- `ring_tracks(t, x, L, TX, PX, colors, width=1.5, opacity=0.85)` — 環上的時空圖：t (T,)、x (T, n)（會自己取模）；TX(t)、PX(s) 換成畫面座標。回傳 VGroup（每段一條折線）。
- `perm_layout(yaw=34.0, pitch=-25.0, c=(0.0, 0.0), s=1.0)` — 4 階排列多面體（24 個頂點在 ℝ⁴ 的超平面 Σx = 10 上）投影到平面。回傳 dict：V（24 個排列）、xy（(24, 2) 畫面座標）、
- `simplex(c=(0.0, 0.0), s=1.0)` — 正三角形單體的三個頂點（上、右下、左下），(3, 2)。重心座標 x（Σ = 1）的畫面位置是 x @ V。
- `check()` — 

## `combkit.draw.point_topology_draw`

point_topology_draw.py（由 apostol_ma 的 codes\utils\ma_topo_draw.py 同步）—— Apostol 第 3 章的畫圖元件（ManimGL 1.7.2；場景記作 TD：from combkit.draw import point_topology_draw as TD）

常數：`PROBE_COLOR`、`PT_COLOR`、`SET_COLOR`、`UMB_COLORS`、`METRIC_COLOR`、`GRID_COLOR`

- **class `TopoBoard`** — 
  - `.fill_now(cells)` — 
  - `.fill_anim(cells, lag_ratio=0.05)` — 
  - `.cell_box(row, col, color=YELLOW)` — 
  - `.row_box(row, color=YELLOW)` — 
  - `.col_box(col, color=YELLOW)` — 
- `draw_ivset(line, S, color=SET_COLOR, width=7)` — 
- `point_set(line, xs, color=SET_COLOR, radius=0.05)` — 
- `probe1d(line, x, r, color=PROBE_COLOR, height=0.55)` — 
- `probe2d(plane, center, r, kind='l2', color=PROBE_COLOR, p=None, opacity=0.18)` — 
- `color_by_ball(dots, pts, x, r, inside=None, outside=None)` — 
- `bisect_bars(line, track, gap=0.32, color=YELLOW, labels=True, font_size=20)` — 
- `nested_squares(plane, track2d, color=YELLOW)` — 
- `umbrella(line, a, b, color, h=0.6, opacity=0.25)` — 
- `umbrellas(line, intervals, h0=0.45, dh=0.12, colors=None)` — 
- `cantor_bars(line, k_max=4, gap=0.3, color=TEAL)` — 
- `nested_intervals(line, ivs, gap=0.28, color=TEAL)` — 
- `rational_ball_fig(plane, x, r, y, q, font_size=30)` — 
- `metric_balls(plane, kinds=('l2', 'l1', 'linf'), r=1, center=(0, 0), opacity=0.08)` — 
- `metric_label(kind, font_size=24)` — 

## `combkit.draw.poly_art`

poly_art.py —— 多面體與四維正多胞體（polyart）的畫法：純色底、無光暈。

常數：`_NEW`

- `rot3(a, b, c=0.0)` — 
- `shrink(P, f)` — 
- `shaded_faces(S, R, colfn, shadow, light=(-0.45, 0.55, 0.7), levels=4, gap=0.04, hi='#FFFFFF', amp=(0.55, 0.22))` — 回傳 [(2D 多邊形, 顏色)]：法向量朝外、朝向看的人（+z）的面；明暗 = 法向量與光的夾角，分 levels 階。
- **class `PolyPlate`** — 
  - `.solids(fr, name, items, shadow=None, gap=0.04, levels=4, light=(-0.45, 0.55, 0.7), amp=(0.55, 0.22), under=())` — items：[(S, R, 中心 (x, y)（資料座標）, 縮放, colfn)]，全部畫進同一張點陣圖；under：先畫的 [(多邊形, 顏色)]。
  - `.wires(fr, name, segs, dots=())` — segs：[(p, q, 顏色, 寬（4K 像素）, 深度)]，由遠（深度小）到近畫；dots：[(p, 顏色, 半徑, 深度)] 一起排序。
  - `.tubes(fr, name, curves, gapcol, gap=3.0, beads=())` — curves：[(點 (n, 2), 深度 (n,), 顏色們 (n,), 寬們 (n,), 是否封閉)]。每段先畫底色的寬線（做出遮擋的縫）再畫顏色。

## `combkit.draw.poster_kit`

poster_kit.py —— 現代主義海報：直式畫面、純色塊、大字母。座標一律用設計稿的像素（左上角為原點、y 向下）。

常數：`FONT_DIR`

- `outline(fontfile, ch)` — 字形的輪廓：(每條輪廓的二次貝茲點列 (a, h, b, h, b, …), …)，字型座標、y 向上。快取了，別改回傳的陣列。
- `aspect(fontfile, ch)` — 字形墨跡的寬 ÷ 高（給 combkit.poster_layout 排版用）。
- **class `PosterPlate`** — 
  - `.construct()` — 
  - `.px(x, y)` — 
  - `.disc(c, r, color)` — 
  - `.shape(pts, color)` — 
  - `.font_glyph(fontfile, ch, box, color)` — 
  - `.item(it, color)` — 一個版面物件：{"circle": [cx, cy, r]}、{"polygon": [[x, y], …]}、{"glyph": "a", "font": "ariblk.ttf", "box": [x, y, w, h]}。
- `mask_plate(items, W, H)` — 一層的遮罩：黑底、物件全白。給 render_png 用。

## `combkit.draw.prime_art`

prime_art.py —— 素數的星空（primeart）的畫法：純色底、無光暈。

常數：`_NEW`

- `hexagon(c, r, rot=np.pi / 6)` — 
- `pil_area(fr, path, x, y, pos, neg, bg, ss=2)` — y 是在 x[i] 跳到 y[i] 的階梯函數（x 遞增）；每個像素欄畫出 0 到該欄最大值（pos 色）與最小值（neg 色）。
- **class `PrimePlate`** — 
  - `.area(fr, name, x, y, pos, neg)` — 
  - `.text(s, xy, color, size=12, opacity=0.9)` — 

## `combkit.draw.pulsating_draw`

pulsating_draw.py（由 pulsating_am 的 codes\utils\pam_draw.py 同步）—— pulsating_am 的畫圖工具：調色盤、相位色、粒子／流體影片片段、色輪、單顆會呼吸的粒子。

常數：`DATA`、`CLIPS`、`TWO_PI`、`BG`、`DRIVE`、`REPEL`、`SYNC`、`NOISE`、`HYDRO`、`GOOD`、`WAVE`、`REGION`、`_CACHE`

- `phase_hex(theta)` — 
- `why()` — sims\why_diff.py 小測試的結果（codes\data\why\why.json）：和論文不同的原因。
- `clip_info(name)` — dense 段的範圍（圈）、幀數、N、L 等。
- `clip(name, p0, p1, period_sec=1.4286, fps=30, size=720, crop=None, defects=False, ss=2, lam=0.05)` — 粒子 mp4（快取）。p0、p1：圈數（必須在 dense 段）；crop=(x0, y0, w) 拉近；回傳路徑（str）。
- `still(name, frame=-1, size=720, crop=None, defects=False, lam=0.05)` — 單一幀 PNG（快取）。
- `hydro_clip(name, t0, t1, sec_per_unit=0.25, fps=30, size=720, kind='phase', defects=True)` — 流體場 A 的 mp4（快取）：kind="phase" 用相位色環、"amp" 用 |A|。t0、t1：模擬時間；sec_per_unit：畫面秒／模擬時間。
- `video(path, height=6.0)` — 
- `phase_wheel(radius=1.0, width=0.18, n=72)` — 
- `wheel_pointer(wheel, theta_tracker, color=HYDRO, stroke_width=4)` — 
- `breathing_disc(theta_tracker, r0=1.0, lam=0.2, center=None)` — 半徑 r0(1+λ sinθ)/(1+λ)（最大是 r0）、顏色 = phase_hex(θ)。
- `check()` — 

## `combkit.draw.punk_pal`

punk_pal.py —— 6 種「○○龐克」美學的演示用調色盤，登記進 art_kit.PAL（2026-11-10）。

常數：`PUNK_CARDS`、`_NEW`、`PUNK`

- `check(verbose=True)` — 
- `swatch_sheet(out, names=None, w=1920, h=960)` — 每個調色盤一列：左邊是底色漸層與風格名（英文；PIL 字型沒有中文字），右邊是主色方塊（下面小格是每個顏色的出處表 colors，含底與字色）。

## `combkit.draw.quasi_art`

quasi_art.py —— 準晶與非週期鋪磚（quasiart）的畫法：純色底、無光暈。

常數：`_NEW`

- `band_rgb_cyclic(F, cols, nb, lo, hi)` — 
- **class `QuasiPlate`** — 

## `combkit.draw.rain_pal`

rain_pal.py —— 以《Rain World》（雨世界）各區域地圖為靈感的 10 個調色盤，登記進 art_kit.PAL。

常數：`_NEW`、`RAIN`、`RAIN_REGIONS`

- `contrast(a, b)` — 
- `check(verbose=True)` — 
- `swatch_sheet(out, names=None, w=1920, h=1080)` — 每個調色盤一列色票（names 預設全部 20 個）：左邊是底色漸層與名稱，右邊 7 個顏色方塊（下面是地圖上統計到的 6 個顏色，小格）。
- `region_map(seed, n=46, extra=5, W=26, H=12, pad=0.14)` — 程序產生的區域地圖（只用來展示調色盤，不是遊戲裡的地圖）。

## `combkit.draw.raney_draw`

raney_draw.py —— 整數序列的 Raney 引理（動畫 R01–R06）用到的圖形

常數：`UP_COLOR`、`BIG_UP_COLOR`、`WIN_COLOR`、`USELESS_COLOR`、`LEAF_COLOR`、`UNARY_COLOR`

- `step_color(x: int)` — 
- **class `IntPathMob`** — 一條路徑。origin 是第 0 點的位置（高度 start_height）。
  - `.vertex(j: int)` — 第 j 點目前的座標（整條路徑移動或縮放後也正確）。
  - `.get_unit()` — 
  - `.y_of(h: float)` — 
- `level_line(path: IntPathMob, h: float, j0: float, j1: float, color=GREY_C, stroke_width: float=2, dashed: bool=True)` — 
- `step_tiles(seq, size: float=0.55, buff: float=0.08, font_size: float=30)` — 一排方塊，每格寫一個步的值（Tex），邊框依值上色。
- **class `CardMob`** — 摸牌遊戲的牌。w ≥ 1：特殊牌（寫 +w，顏色同 w 點群組）；w = 0：無用牌；w = None：勝利牌（星號）。
- `draws_badge(k: int, radius: float=0.24, font_size: float=26)` — 「還能摸 k 張」的小圓牌：k ≥ 1 綠、k = 0 紅。
- `symbol_color(j: int)` — 
- `word_tiles(word, size: float=0.5, buff: float=0.06, font_size: float=28, sep_after=())` — 字（或字串）的方塊列；sep_after：在這些位置之後多空一點（用來把字列切開）。
- **class `WordTreeMob`** — 把字（前序記法）畫成平面樹：葉子依序等距，內部節點在第一個與最後一個小孩的中間；節點依元數上色。
  - `.node(k: int)` — 
- `forest_mob(words, gap: float=0.6, **kwargs)` — 字列（一串字）畫成森林，由左到右。
- `rank_walk(word, unit: float=0.35, origin=ORIGIN, **kwargs)` — Raney 的秩路徑：由左往右讀，符號 j 走 j − 1；線段依符號上色。
- `chu_walk(word, unit: float=0.35, origin=ORIGIN, **kwargs)` — Chu 講義的路徑：把字串倒過來讀，符號 j 走 1 − j；線段依符號上色。
- `caption_zh(text: str, font_size: float=26, color=GREY_A)` — 
- `readings_row(seq, starts, center=ORIGIN, spacing: float=2.5, unit: float=0.22, label_gap: float=0.25, mark: str='good', font_size: float=26)` — 把「從第 i 點開始讀」的路徑排成一列（i 取自 starts），各條路徑的第 0 點在同一高度，基線（高度 0）畫虛線。

## `combkit.draw.real_complex_draw`

real_complex_draw.py（由 apostol_ma 的 codes\utils\ma_draw.py 同步）—— Apostol 第 1 章（與書前）的畫圖元件（ManimGL 1.7.2；場景記作 MD：from combkit.draw import real_complex_draw as MD）

常數：`SQRT2_COLOR`、`ONEI_COLOR`、`YES_COLOR`、`NO_COLOR`、`NA_COLOR`、`BOUND_COLOR`、`GRID_COLOR`、`BG_COLOR`、`STATE_COLOR`、`SQUARE_COLORS`、`_C`

- `tex(s, size=36, color=WHITE)` — 
- `check_mark(state, size=30)` — 
- `nonbook_tag(font_size=20)` — 
- `preview_tag(text, font_size=20)` — 
- **class `AxiomBoard`** — 
  - `.mark_now(cells)` — 
  - `.mark_anim(cells, lag_ratio=0.08)` — 
  - `.row_box(s, color=YELLOW)` — 
  - `.col_box(k, color=YELLOW)` — 
  - `.reason(s, k, font_size=24)` — 
- **class `RealLine`** — 
  - `.n2p(x)` — 
  - `.dot(x, color=WHITE, radius=0.07)` — 
  - `.hollow(x, color=WHITE, radius=0.08)` — 
  - `.interval(a, b, left_closed=True, right_closed=True, color=YELLOW, width=7)` — 
  - `.marker(x, label_tex, color=BOUND_COLOR, up=True, size=30, length=0.55)` — 
- `real_line(x_min, x_max, width=11.0, ticks=None, labels=None, font_size=24)` — 
- **class `ZoomLadder`** — 
- **class `EuclidRect`** — 
- `cs_parabola(A, B, C, x_range=(-4, 1, 1), y_range=(0, 80, 20), width=5.0, height=3.2, color=YELLOW)` — 
- `cplane(x_range=(-3, 3, 1), y_range=(-2, 2, 1), unit=1.0, labels=True, font_size=22)` — 
- `cvec(plane, z, color=ONEI_COLOR, label_tex=None, direction=UR, size=30)` — 
- `angle_arc(plane, z, radius=0.5, color=YELLOW, start=0.0)` — 
- `roots_circle(plane, z, n, color=TEAL)` — 
- `log_ladder(plane, z, ks=(-2, -1, 0, 1, 2), color=YELLOW)` — 
- **class `ExpStrip`** — 
- **class `RiemannSphere`** — 
  - `.p3(z)` — 
  - `.proj_line(z, color=YELLOW)` — 
  - `.plane_circle(r, color=ORANGE)` — 
  - `.cap_circle(r, color=ORANGE)` — 
- **class `DepGraph`** — 
  - `.color_nodes(ns, color)` — 
  - `.chain_anim(chain, color=YELLOW)` — 

## `combkit.draw.retro_slide`

retro_slide.py —— 1980 年代教學錄影帶、字幕機（character generator）畫面的風格，在 ManimGL 裡重現，任何 art_kit.PAL 調色盤都能套。

常數：`FONT`、`_GREYS`、`_CACHE`、`_HUE_OUT`、`FONT_FILES`、`_CMAPS`

- `soften(col, bg, desat=0.2, mix=0.08)` — 錄影帶化：飽和度降 desat，再往底色混 mix。亮的顏色會稍微變暗變灰，像映像管的螢光。
- `retro_style(pal='CONGRUENT_SLIDE', desat=0.2, mix=0.08)` — 把 art_kit.PAL 的調色盤對應到幻燈片的各個角色。淺色調色盤會自動反轉成深底（這種風格一定是暗底亮字）。
- `project(x, z, horizon=1.2, cam_h=1.6, f=3.0)` — 地板上一點 (x, 0, z)（z 是到攝影機的深度）投影到畫面：X = f·x/z，Y = horizon − f·cam_h/z。
- `cg_text(text, st, font=FONT, size=40, track=0.45, leading=2.0, color=None)` — 字幕機字：等寬字，每個字往右多推 track 個字寬，行距 leading 倍。回傳 VGroup（每行一個 VGroup，字在裡面）。
- `glow(mob, color, width=10.0, layers=4, opacity=0.1)` — 光暈：layers 層越來越粗、越來越淡的描邊，放在 mob 後面。回傳 VGroup(光暈…, mob)。
- `scanlines(st, n=180, opacity=0.22)` — 掃描線：n 條半透明暗色細條，固定在畫面上，放在最上層。
- `vignette(st, strength=0.75, res=(320, 180))` — 四角暗：用 numpy 畫一張徑向漸層的 RGBA 圖（顏色是 edge），當 ImageMobject 蓋在最上層。
- `perspective_grid(st, offset=0.0, xs=range(-6, 7), z_near=1.0, z_far=40.0, dz=1.0, horizon=1.2, cam_h=1.6, f=3.0, width=2.0)` — 片頭的地板格線：縱線 x = 常數收向消失點，橫線 z = 常數（offset 讓橫線往鏡頭移動），越遠越淡。
- `grid_sun(st, radius=2.2, horizon=1.2, n=7)` — 地平線上的紅日：半圓平塗，裡面有格線（橫線往地平線越密），外面一圈光暈。
- `depth_numerals(st, labels=('1', '2', '3', '4', '5', '6', '7', '8', '9'), z0=1.3, dz=0.9, offset=0.0, horizon=1.2, cam_h=1.6, f=3.0, size=120, font='Times New Roman')` — 斜體數字沿中線由近到遠排在地板上：大小 ∝ 1/z，顏色由 text 往 bg 漸暗（距離霧）。offset 讓整排往鏡頭移。
- `hue_nearest(h, st)` — 飽和色 → 調色盤主色裡色相最近的那個，明暗按原色的亮度縮放（3D 曲面的明暗、程式算出來的漸層用得到）。
- `retro_recolor(mob, st, cmap=None, hue=False, mute=None)` — 把 mob 整個家族的填色與描邊換成幻燈片配色：白／灰 → 底色與字色之間（按原來的亮度），cmap 指定的顏色照 cmap 換；
- `track(text_mob, s, extra, max_grow=None)` — 把已排好的 Text 每個字往右多推 extra（第 k 欄推 k·extra），做出字幕機的寬字距；中文、比例字都可以。
- `patch_text(*modules, name='zh', tracking=0.28, font=None, max_grow=None)` — 把各模組裡的中文字函數（預設 styles.zh 這種 zh(text, font_size=…)）換成加寬字距的版本（字距 = tracking 個字高）。
- `patch_colors(st, *modules, cmap=None, names=None, hue=False, mute=None)` — 把各模組命名空間裡的顏色常數（from manimlib import * 帶進來的 WHITE、GREY_B、YELLOW…，和 names 裡的自訂常數）
- `bokeh(st, n=18, seed=3, res=(640, 360), strength=0.1)` — 散景背景：幾顆很淡、很模糊的圓光（顏色取調色盤主色），當 ImageMobject 放在底色上、內容下面。
- **class `RetroSlide`** — 混進 Scene：class S(RetroSlide, Scene)。setup 時設底色、加掃描線與暗角；self.retro_st（簡寫 self.st）是 retro_style 的結果。
  - `.setup()` — 
  - `.add(*mobs, **kw)` — 
  - `.play(*anims, **kw)` — 動畫開始前先換色：FadeIn、Write 這類動畫在開始時複製目標，只在 add 換色會被複製品蓋回原色。
  - `.cg_text(text, **kw)` — 
  - `.type_in(rows, cps=14, cursor=True, glow_it=True)` — 打字機：一行一行、一個字一個字出現，後面跟著一個方塊游標；打完游標閃兩下消失。
- `caption_lines(parts, color, font='DFKai-SB', size=44, tex_scale=1.15, track_em=0.08, max_width=12.4, max_lines=3)` — 字幕：parts 的寫法同 styles.mixed（'$' 開頭是 LaTeX，其餘是中文），中文用 font（預設標楷體），稍微加寬字距；
- **class `RetroCaptions`** — 混進 ChuScene 系的場景（放在 RetroSlide 前面）：底部字幕改成大字（預設標楷體 44 號）、自動斷行、
  - `.setup()` — 
  - `.make_caption(*parts, color=None, t2c=None)` — 
  - `.say(*parts, wait: float=0.0, run_time: float=0.6, color=None, t2c=None)` — 
- `font_has(font)` — 回傳 font 有的字（Unicode 碼點集合）；不認得的字型回傳 None（不檢查）。
- `glyph_fallback(text, font, fallback='Cambria')` — text 裡 font 沒有的字 → {字: fallback}（給 Text 的 t2f）。標楷體沒有 ≤ ⇒ ℝ ∈ ①，芫荽沒有 ≤ ℝ ⟨⟩ 等。
- `install_glyph_fallback(fallback='Cambria')` — 讓之後所有的 Text 自動把缺字換成 fallback 字型（Cambria 有全部的數學符號）。重複呼叫沒關係。
- `vhs_filter(strength=1.0, w=1280, h=720, lift=1.0)` — ffmpeg 濾鏡串：縮到 3/8 再放大（模糊）、色度右移（色滲）、高斯模糊、時間雜訊、抬黑位壓飽和、暗角。
- `bloom_filter(glow=1.0, w=1280, h=720, threshold=(0.14, 0.14, 0.14))` — 發光（bloom）：每個色版先扣掉門檻（底色以下壓成黑，底色不會跟著發光），再放大 1.5–4 倍（不會全部變白、保留顏色），
- `bg_threshold(src, margin=0.1, ffmpeg='ffmpeg')` — 從影片（或圖）估計發光門檻：抽幾格，每個色版取第 90 百分位（大部分是底色與散景）再加 margin。
- `vhs_post(src, dst=None, strength=1.0, ffmpeg='ffmpeg', crf=26, glow=0.0)` — 把渲染好的影片（或 png）加上錄影帶質感，寫成 <名字>_vhs.<副檔名>。不覆蓋已存在的檔案。
- `check(verbose=True)` — 

## `combkit.draw.riemann_stieltjes_draw`

riemann_stieltjes_draw.py（由 apostol_ma 的 codes\utils\ma_rs_draw.py 同步）—— Apostol 第 7 章的畫圖元件（ManimGL 1.7.2；場景記作 RD：from combkit.draw import riemann_stieltjes_draw as RD）

常數：`GRAPH_COLOR`、`ALPHA_COLOR`、`STRIP_COLORS`、`U_COLOR`、`L_COLOR`、`S_COLOR`、`I_COLOR`、`OK_COLOR`、`BAD_COLOR`、`NA_COLOR`、`GRID_COLOR`

- `tex(s, size=30, color=WHITE)` — 
- **class `StieltjesStrips`** — 
  - `.u_pt(x, y=0)` — 
  - `.r_pt(x)` — 
  - `.strips(P, ts=None, mode='tag', bounds=None, colors=None, opacity=0.5)` — 
  - `.marks(P, ts=None, links=True, color=WHITE, tag_color=S_COLOR)` — 
  - `.area_under(x0, x1, color=S_COLOR, opacity=0.35)` — 
  - `.area_left(x0, x1, color=ALPHA_COLOR, opacity=0.35)` — 
- **class `SumMeter`** — 
  - `.y_of(v)` — 
  - `.mark(v, text=None, color=S_COLOR, side=RIGHT, font_size=22)` — 
  - `.bar(v, color=S_COLOR, dx=0.3, width=0.28)` — 
  - `.target_line(v, text=None, color=I_COLOR, half=0.5, font_size=22)` — 
- **class `RSBoard`** — 
  - `.fill_now(cells)` — 
  - `.fill_anim(cells, lag_ratio=0.06)` — 
  - `.cell_box(row, col, color=YELLOW)` — 
  - `.row_box(row, color=YELLOW)` — 
  - `.col_box(col, color=YELLOW)` — 
  - `.reason(row, col, font_size=24)` — 
- `step_graph(axes, f, jumps, x0, x1, f_left=None, f_right=None, color=ALPHA_COLOR, width=4, n=200, radius=0.06)` — 跳躍函數的圖。每一段在跳點兩邊都是開的；跳點上：左極限（f_left）、右極限（f_right）
- `saw_graph(axes, x0, x1, color=ALPHA_COLOR)` — 
- `rational_dots(axes, x0, x1, max_den, y=1, color=GRAPH_COLOR, radius=0.04)` — 
- `cover_intervals(axes, centers, lengths, colors=None, height=0.22, opacity=0.55)` — 
- `cantor_bars(x0, x1, levels, y0=0.0, dy=0.42, height=0.16, color=GRAPH_COLOR)` — 

## `combkit.draw.ring_art`

ring_art.py —— 環形道路塞車的平面藝術（jamcode）：時空圖畫成色帶與條碼；純色底、無光暈。

- `px(w, h)` — 
- `colorize(F, stops, lo=None, hi=None, bands=0)` — 
- `field_png(F, stops, path, lo=None, hi=None, bands=0)` — 
- `polar_png(F, stops, path, size, r_in=0.2, lo=None, hi=None, bands=0, bg='#000000', theta0=0.0)` — 方形 size×size。半徑 r_in..1 對應 F 的第 0..W−1 欄（時間往外）；角度逆時針從 theta0 起，對應位置 0..L
- **class `RingPlate`** — 
  - `.image(path, w, h=None, c=(0.0, 0.0))` — 
  - `.cache(name)` — 

## `combkit.draw.ring_draw`

ring_draw.py —— sugiyama_ring 的畫圖模組（ManimGL 1.7.2；數學一律由 utils\ring_ovm.py 算）

常數：`HERE`、`ASSETS`、`DORO`、`ROAD_COLOR`、`LANE_COLOR`、`WORLDLINE_COLOR`、`JAM_COLOR`、`V_TOP`

- `speed_color(v, vmax=V_TOP)` — 車速 [m/s] → 顏色：0 紅、中間黃、vmax 藍。
- `speed_legend(width=2.4, height=0.16, n=12, font_size=20)` — 色條＋兩端標籤（0、39 km/h）。
- `source_tag(text='模型模擬，非論文實測', font_size=18)` — 右上角的小字：提醒畫面上的是模擬。
- `polyline(points, color=WHITE, width=3.0)` — 
- **class `RingRoad`** — 圓環路面。路座標 x ∈ [0, L) 從正下方開始、逆時針（＝車子前進方向）。
  - `.angle(x)` — 
  - `.point(x, dr=0.0)` — 
- **class `CarSet`** — n 台車沿著 RingRoad。style="car"：小車（車頭朝前進方向、填色＝車速）；style="doro"：Doro 小圖＋速度色環。
  - `.set_state(x, v)` — x：路座標 [m]（可以是未取模的展開座標），v：車速 [m/s]。
  - `.highlight(k, color=WHITE, radius=0.28)` — 跟著第 k 台車的圓圈（回傳的 Mobject 要另外 add；用 follow_updater 綁定）。
- **class `SimClock`** — 用 ValueTracker 播放模擬：cars（以及之後 add_listener 的函式）跟著 self.t 更新。
  - `.index(t=None)` — 
  - `.attach(cars)` — 
  - `.play(scene, t_end, run_time=4.0, **kwargs)` — 
- **class `SpaceTime`** — x（路座標 0–L，往右＝往前）× t（往上）的時空圖：灰色世界線、紅點＝每團塞車的中心。
  - `.c2p(x, t)` — 路座標 x [m]、真實時間 t [s] → 畫面點。
- `check()` — 

## `combkit.draw.rnt_draw`

rnt_draw.py —— 延伸篇（跑-轉粒子，arXiv:2012.02900）的畫圖元件（ManimGL）。數學在 rnt.py（先算、再畫）；座標軸、表格、筆誤框用 walk_draw。

常數：`R_COLOR`、`L_COLOR`、`SUM_COLOR`、`POT_COLOR`、`RHO_COLOR`、`NU_COLOR`、`EPR_COLOR`、`NEG_COLOR`

- `erratum_box(where: str, wrong_tex: str, right_tex: str, width: float=5.6, font_size: float=30)` — 「原文筆誤」框（walk_draw.erratum_box 的論文版，標題寫「原文筆誤」不是「書上筆誤」）。
- `bowl_point(x: float, k: float=1.0, ux: float=2.0, uy: float=1.2, origin=ORIGIN)` — 
- `bowl(k: float=1.0, xmax: float=1.6, ux: float=2.0, uy: float=1.2, origin=ORIGIN, color=POT_COLOR, stroke_width: float=4)` — 
- `particle(sigma: int=1, radius: float=0.13)` — 
- `particle_on_bowl(x: float, sigma: int=1, k: float=1.0, ux: float=2.0, uy: float=1.2, origin=ORIGIN, radius: float=0.13)` — 
- `strip_axes(T: float, xmax: float, ut: float=0.8, ux: float=1.0, origin=ORIGIN, color=GREY_B)` — 
- `spacetime_strip(t, x, s, ut: float=0.8, ux: float=1.0, origin=ORIGIN, max_pts: int=120, stroke_width: float=3)` — t、x、s 是等長陣列（rnt.trajectory 的 t、x、s）。每段同號的「跑」一條折線。
- `wavy_line(start, end, amp: float=0.07, waves: int=5, color=NU_COLOR, stroke_width: float=3)` — 
- `prop_line(kind: str, start, end, stroke_width: float=3)` — 
- `hermite_ladder(nmax: int=6, dx: float=1.0, origin=ORIGIN, labels: bool=True, font_size: float=26, radius: float=0.16)` — 
- `ladder_node(lad: VGroup, n: int)` — 
- `ladder_arrow(lad: VGroup, n: int)` — 
- `poly(ax: Axes, xs, ys, color=WHITE, stroke_width: float=3, max_pts: int=60)` — 
- `hist_bars(ax: Axes, edges, heights, color=BLUE_C, opacity: float=0.45)` — 
- `hist_vs_curve(ax: Axes, edges, heights, xs, ys, bar_color=BLUE_C, curve_color=ORANGE)` — 
- `density_epr_panel(x, p_phi, p_psi, sig_phi, sig_psi, width: float=6.0, h_top: float=2.2, h_bot: float=2.2, origin=ORIGIN, p_max: float=1.0, s_min: float=-2.0, s_max: float=10.0, gap: float=0.35)` — x 與四條陣列等長。s_min／s_max：下圖縱軸範圍（σ 很大的地方會被裁掉，畫前先 np.clip）。

## `combkit.draw.root_art`

root_art.py —— 根系與 Weyl 群（rootart）的畫法：純色底、無光暈。

常數：`_NEW`

- `hasse_layout(levels, edges, sweeps=8)` — levels：每個節點的層號；edges：(i, j)。回傳每個節點在層內的位置（0…k−1，置中後的座標）。
- **class `RootPlate`** — 
  - `.young(rows, c, box, cols, gap=0.1)` — rows：每列的格數（由上往下）；c：左上角；cols(r, k) 給顏色。
  - `.glyph(T, c, box, fill, ink, size=10)` — 小 Young 表 T（tuple of rows），中心在 c。

## `combkit.draw.rps_art`

rps_art.py —— 猜拳的裁判（rpsart）的畫法：純色底、細線、無光暈。

常數：`_NEW`

- `ramp_cols(cols, n)` — 
- `grad_items(P, cols, k=24, w=2.0, w1=None)` — 
- `dashes(P, col, w=1.4, on=0.05, off=0.04)` — P 的單位是畫框的數學座標；on、off 也是。
- `tri_frame(c, w, h, pad=0.04)` — 
- `tri_outline(col, w=1.6)` — 
- `vertex_labels(fr, V, names, col, size=22, push=0.28)` — 頂點 V（畫框數學座標）往外推 push（畫面單位）放字。
- `axis_items(xr, yr, col, w=1.2, xt=(), yt=(), tick=0.0)` — 畫框數學座標的軸：xr = (x0, x1, y 位置)、yr = (y0, y1, x 位置)；xt、yt：刻度位置；tick：刻度長（數學座標）。
- **class `RpsPlate`** — 

## `combkit.draw.rps_draw`

rps_draw.py —— 猜拳＋環境＋延遲系列的調色盤與畫圖元件（ManimGL 1.7.2）

常數：`BG`、`SPECIES`、`ENV`、`HCON`、`DELAY`、`UNSTABLE`、`STABLE`、`GRID`、`MUTED`、`BOX_FILL`、`PALETTE`、`NAMES3`

- `simplex(side=3.0, labels=True, names=None, n=3, stroke=GRID, label_size=22)` — 三角形單體。頂點 1 在上、2 右下、3 左下（物種 i 的頂點 = 只剩物種 i）。回傳 VGroup(poly, dots, labels)；.poly。
- `bary(tri, x)` — 重心座標 → 畫面點（跟著三角形的平移、縮放走）。
- `bary_many(tri, X)` — 
- `simplex_path(tri, X, color=HCON, width=2.5, max_pts=600)` — 單體上的軌道折線。X 形狀 (m, 3)。
- `nested_triangles(tri, eps_list=(0.02, 0.08, 0.16, 0.24), colors=None, width=2.0)` — x_i ≥ ε 的同心三角形（ε 越小越貼邊）。回傳 VGroup。
- `nested_triangle_points(eps, m=120)` — x_i ≥ ε 三角形邊上的 3m 個重心座標點（給 Π 的像用）。
- `line_axes(x_range=(-3, 3, 1), y_range=(0, 1, 0.5), width=9.0, height=4.0)` — 
- `curve(axes, xs, ys, color=HCON, width=3.0, max_pts=500)` — 
- `plane_path(axes, P2, color=HCON, width=2.5, max_pts=600)` — 
- `log_axes(x_range=(0, 1, 0.25), y_range=(-4, 0, 1), width=6.0, height=3.5, logx=False, logy=True, label_size=20, decades=True)` — 對數座標軸。對數那一軸的 range 用 log10（例如 y_range=(-4, 0, 1) 表示 10⁻⁴..1）。
- `payoff_grid(M, cell=1.0, fmt='{:+.2f}', names=None, font_size=22, vmax=1.2)` — 收益矩陣熱格：正值 POS（列物種佔優勢）、負值 NEG，透明度隨 |值|/vmax；格中數字。
- `wall_profile(u, n=3)` — x_1 = u 時 D(x) = Σ log(1/x_i) 的最小值（其餘均分）：−log u − (n−1) log((1−u)/(n−1))。
- `wall_plot(axes, n=3, u_min=0.004, u_max=0.97, color=HCON, width=3.0)` — 
- `root_axes(re_range=(-0.6, 0.6, 0.2), im_range=(-2.0, 2.0, 1.0), width=5.0, height=4.5)` — 複數平面：虛軸（穩定界線）加粗、玫紅虛線右側是不穩定區。回傳 Axes（.imag_line）。
- `root_dots(ax, roots, radius=0.07, clip=True)` — 依實部著色的根（UNSTABLE：Re > 0；STABLE：Re < 0）。roots 是複數陣列（畫的座標就是 (Re, Im)）。
- `history_tape(length=8.0, tau_len=2.5, n_cells=32, height=0.42, color=DELAY)` — 歷史紙帶：橫向一格一格的「記憶」，右端是現在 t，往左 tau_len 是 t − τ；兩個標記用弧線連起來。
- `species_legend(names=NAMES3, n=3, font_size=22)` — 
- `label_box(*parts, font_size=28, color=WHITE, frame=GRID)` — 

## `combkit.draw.rt_trap_draw`

rt_trap_draw.py —— 延伸篇三（陷阱環境中的跑-轉運動，Angelani arXiv:2303.03078）的畫圖元件（ManimGL）。

常數：`STUCK_COLOR`、`TRAP_COLOR`、`SAFE_COLOR`、`PB_COLOR`、`P_COLOR`

- `line_pt(origin, ux: float, x: float)` — 
- `trap_line(kind: str='inf', a: float=0.0, b: float | None=None, xmax: float=4.0, ux: float=1.0, origin=ORIGIN, band: float=0.5, color=GREY_B)` — 
- `trap_ticks(values, labels, origin=ORIGIN, ux: float=1.0, font_size: float=24, band: float=0.5, color=GREY_B)` — 
- `stuck_dot(radius: float=0.11)` — 
- `swarm_group(trajs, t: float, origin=ORIGIN, ux: float=1.0, rows: int=1, dy: float=0.28, radius: float=0.11)` — 
- `swarm_update(group: VGroup, trajs, t: float, origin=ORIGIN, ux: float=1.0, rows: int=1, dy: float=0.28, radius: float=0.11)` — 
- **class `LogFrame`** — 雙對數座標框。c2p(x, y) 的 x、y 是真實值（> 0）。
  - `.c2p(x, y)` — 
  - `.curve(xs, ys, color=WHITE, stroke_width: float=3, dashed: bool=False, max_pts: int=80)` — 
  - `.guide(slope: float, x0: float, y0: float, x1: float, color=GREY_A, stroke_width: float=2)` — 過 (x0, y0) 斜率 slope 的參考線（虛線），畫到 x1；超出框的部分自動剪掉。
- `piece_curve(ax: Axes, xs, ys, color=WHITE, stroke_width: float=3, max_pts: int=80)` — 遇到 NaN 斷開成幾段（每段 ≤ max_pts 點）。
- `delta_spike(ax: Axes, x: float, h: float, color=P_COLOR, stroke_width: float=4)` — 

## `combkit.draw.sand_art`

sand_art.py —— 沙堆的恆等元（sandart）的畫法：格子上的高度點陣（方格、三角格、蜂巢格）；純色底、無光暈。

- `height_rgb(Z, cols)` — 
- `nearest_site(X, Y, e1, e2, offsets, shape)` — 
- `lattice_png(fr, path, kind, vals, cols, bg, ss=2)` — 
- **class `SandPlate`** — 
  - `.grid(fr, name, Z, cols, gap=0.0)` — 方格的高度點陣：fr 的 box 要是 (0, 欄數, 0, 列數)，Z[0] 畫在最上面。

## `combkit.draw.schubert_draw`

schubert_draw.py —— Fulton 第 9–10 章（場景 F46–F55）的圖形（ManimGL）

常數：`STAR_COLOR`、`ONE_COLOR`、`ZERO_COLOR`、`BOX_COLOR`

- **class `CellMatrixMob`** — 
  - `.cell(i, j)` — 
  - `.stars()` — 
  - `.ones()` — 
- **class `BoxDiagramMob`** — 
- **class `HasseMob`** — 
- **class `PipeDreamMob`** — 格子 (i, j)（1 起算，i 列 j 行，i+j ≤ m）。十字畫兩條線，其餘畫一對彎管（左上、右下的四分之一圓）。
- `poly_tex(f, **kwargs)` — 
- `word_tex(w)` — 

## `combkit.draw.set_notions_draw`

set_notions_draw.py（由 apostol_ma 的 codes\utils\ma_sets_draw.py 同步）—— Apostol 第 2 章的畫圖元件（ManimGL 1.7.2；場景記作 SD：from combkit.draw import set_notions_draw as SD）

常數：`SQ_COLOR`、`POW2_COLOR`、`YES_COLOR`、`NO_COLOR`、`STATE_COLOR`、`STATE_ZH`、`REGION_COLOR`、`BOX_COLOR`、`GRID_COLOR`

- `set_box(spec, font_size=32, color=BOX_COLOR, depth=0)` — 
- **class `DefLadder`** — 
  - `.full_size()` — 
  - `.place(corner=UL, scale=0.6, buff=0.4)` — 
  - `.show_now(keys)` — 
  - `.add_anim(keys, lag_ratio=0.35)` — 
  - `.box(key, color=YELLOW)` — 
- **class `CountBoard`** — 
  - `.mark_now(keys)` — 
  - `.mark_anim(keys, lag_ratio=0.15)` — 
  - `.row_box(key, color=YELLOW)` — 
- **class `ArrowMap`** — 
  - `.add_arrow(x, y, color=NO_COLOR)` — 
  - `.color_bad()` — 
- **class `RelationPlot`** — 
- `vline(plot, x, color=YELLOW)` — 
- `vline_hits(plot, x, color=YELLOW)` — 
- **class `MirrorPlot`** — 
  - `.mirror_mob(num_dashes=60)` — 鏡射（虛線），依目前的位置現算；移動或縮放 MirrorPlot 之後再呼叫。
  - `.flip(mob, run_time=2.0)` — 
- `sector(plane, a0, a1, r, color=SQ_COLOR, opacity=0.45, n=60)` — 
- `sector_pair(alpha, radius=1.2, color=SQ_COLOR)` — 
- **class `_Venn`** — 
  - `.region(bits, color=REGION_COLOR, opacity=0.6)` — 
  - `.fill(bits_list, color=REGION_COLOR, opacity=0.6)` — 
- **class `Venn2`** — 
- **class `Venn3`** — 
- **class `CheckTable`** — 
  - `.mark_now(cols)` — 
  - `.mark_col_anim(j, lag_ratio=0.15)` — 
  - `.row_box(i, color=YELLOW)` — 
- **class `PairGrid`** — 
  - `.snake_order(k, skip_unreduced=False)` — 
  - `.snake_path(k, skip_unreduced=False, color=POW2_COLOR, width=3)` — 
  - `.grey_unreduced(color=GREY_D)` — 
- **class `DigitTable`** — 
  - `.diag_box(i, color=YELLOW)` — 
  - `.y_row(digits, label='y', color=YELLOW, gap=0.35)` — 

## `combkit.draw.shuffle_art`

shuffle_art.py —— 洗牌的偏差（shuffleart）的畫法：機率表的拼布、格子點陣、弦圖與編織線；純色底、無光暈。

- `log_bands(R, step=0.25, lim=8)` — 
- `diverging(lo, mid, hi, L)` — 
- `cell_rgb(X, Y, C, gap=0.08, bg='#000000')` — 
- `smooth_step(p, q, m=24)` — 
- `circle_pts(m, c, r, start=np.pi / 2)` — 
- **class `ShufflePlate`** — 
  - `.raster(fr, name, build, ss=2)` — 
  - `.cells(fr, name, C, gap=0.08)` — 
  - `.curve(fr, P, color, width=2.0, closed=False, dash=False, opacity=1.0, d=0.08, g=0.06)` — 

## `combkit.draw.sjt_draw`

sjt_draw.py —— sjt_perm 的 ManimGL 畫圖元件（數學在 utils/sjt.py）

常數：`DIGIT_FONT`、`VALUE_COLORS`

- `value_color(v: int)` — 
- **class `PermRow`** — 
  - `.slot(k: int)` — 第 k 格的中心（以目前方塊位置推算；交換後各格的中心不變）。
- `swap_anim(row: PermRow, k: int, arc: float=PI / 2, **kwargs)` — 
- `tile_of(row: PermRow, v: int)` — 
- `dir_arrow(tile, d: int, color=WHITE)` — 
- `arrows_for(row: PermRow, dirs, color=WHITE)` — 
- `perm_mob(p, font_size: float=30, buff: float=0.06, mark=None)` — 
- `perm_column(seq, font_size: float=26, row_buff: float=0.12, mark=None)` — 
- `perm_grid(seq, ncols: int, font_size: float=24, col_buff: float=0.6, row_buff: float=0.12, mark=None)` — 
- `ringing_lines(seq, value: int, dx: float=0.42, dy: float=0.32, color=None, width: float=4)` — 
- `perm_wheel(seq, r_in: float=0.9, r_out: float=3.0, gap: float=0.0)` — 
- `hedron_points(n: int, scale: float=1.0)` — 
- `hedron_edges(n: int, points: dict, color=GREY_B, width: float=2.0)` — 
- `hedron_path(seq, points: dict, color=YELLOW, width: float=6.0, closed: bool=True)` — 
- `hedron_labels(points: dict, font_size: float=22, label: str='inverse', push: float=0.38)` — 
- `digit_boxes(digits, radices=None, size: float=0.6, color=TEAL)` — 
- `check()` — 

## `combkit.draw.smash_draw`

smash_draw.py —— smash_prod 的 ManimGL 畫圖元件（數學在 utils/smash.py，記作 SM；3D 沿用 combkit.draw.at_draw，記作 AD）

- **class `PointGrid`** — 
  - `.base_pos()` — 
- `collapse_dots_anim(grid: PointGrid, run_time: float=1.2)` — 
- `collapse_square(t: float, base=(0.0, 0.0), side: float=3.0, center=ORIGIN, n: int=8, samples: int=41, width: float=1.5, wedge_width: float=5.0)` — 
- `torus_stage(view, show_wedge: bool=True, R: float=1.4, r: float=0.55)` — 
- `unroll_stage(view, s: float)` — 
- `square_disk_stage(center, t: float, L: float=3.2, n: int=8, samples: int=49)` — 
- `wrap_stage(view, s: float, L: float=1.6)` — 
- `space_label(tex: str, color=WHITE, at=ORIGIN, font_size: float=40)` — 
- `wedge_badge(text: str, font_size: float=24)` — 
- `check()` — 

## `combkit.draw.spin_art`

spin_art.py —— 自旋玻璃的超度量樹（spinart）的畫法：能量地景的分階點陣、點雲的密度底圖、能障樹；純色底、無光暈。

- `band_rgb(F, cols, lo, hi, bands, bg)` — 
- **class `SpinPlate`** — 
  - `.data(name, fn)` — 

## `combkit.draw.sprite_kit`

combkit.draw.sprite_kit —— 現成圖片當角色：圖片加工、每格重擺的 Sprite、一個 pose(t) 管全片的 TimelineScene、交件檢查

- `rgba(path)` — 讀圖並轉成 RGBA（調色盤 PNG、LA、webp 都先過這一關）。
- `cached(name, make, *deps, folder=None, prefix='')` — make() 回傳 PIL 圖；存成 <folder>\<prefix><name>_<雜湊>.png，回傳路徑字串。deps 變了就重做。folder 預設是執行資料夾的 _artcache。
- `duotone(img, dark, light, gamma=1.2)` — 線稿 → 雙色：暗的像素變 dark、亮的變 light（十六進位色碼），透明度不變。
- `face_tile(img, size, bg)` — 把一張透明底的圖縮到 size×size 的色塊上，貼齊底部（拼貼用的一格）。bg 是 PIL 認得的顏色。
- `dye(layer, color, margin=50, gain=1.15)` — 把洋紅色的記號像素（紅、藍都比綠高 margin 以上）換成 color，明暗照原來的。
- `stack_layers(layers, scale=1)` — 同尺寸的 RGBA 圖由下往上疊；scale > 1 時用最近鄰放大（像素畫）。大小不合的圖層略過。
- `pic(path, height, folder=None, prefix='')` — 圖檔 → ImageMobject（先轉 RGBA 存到快取，再讀快取的檔）。
- `sprite_points(pts0, center, angle=0.0, sx=1.0, sy=1.0)` — pts0（中心在原點的點）先各軸縮放、再轉 angle、再移到 center。
- **class `Sprite`** — 一張圖，每一格從原始的四個角重新擺：位置、角度、壓扁、透明度。src 是圖檔路徑或現成的 ImageMobject。
  - `.put(center, angle=0.0, sx=1.0, sy=1.0, op=1.0)` — 
  - `.squash(x, floor, s)` — 站在 floor 上、高度變成 s 倍、寬度變成 1/√s 倍（落地的壓扁回彈）。
- `bounce(tau, depth=0.45, decay=6.0, freq=18.0)` — 落地後 tau 秒的高度倍率：1 − depth·e^(−decay·tau)·cos(freq·tau)。tau = 0 時最扁。
- `lagged(f, t, window=0.12, n=5)` — f 在過去 window 秒的平均（鏡頭跟拍用，不存狀態）。f 要能吃陣列。
- **class `TimelineScene`** — 整支片由一個時間變數決定。子類別寫：
  - `.build()` — 
  - `.pose(t)` — 
  - `.construct()` — 
- `write_wav(path, x, sr=44100, peak=0.7)` — x 是 (n,) 或 (n, 2) 的浮點陣列；正規化到峰值 peak（0.70 ≈ −3 dBFS），存成 16 位元 wav。
- `deliver(silent, wav, out, dur, abr='192k')` — 無聲影片＋wav → 成品 mp4（畫面直接複製、聲音轉 AAC、長度切到 dur 秒）。
- `verify(path)` — 量成品檔：尺寸、格數、影音長度、解碼有沒有錯、響度（LUFS）與峰值（dBFS）。沒有聲音軌時後面三項是 None。
- `frame_sheet(path, out, frames=None, fps=3, cols=6, rows=5, width=426)` — 抽格拼成一張圖。frames 給格號的串列就只抽那幾格（3 欄）；不給就每秒抽 fps 格、排成 cols×rows。
- `check()` — 

## `combkit.draw.sprite_stack_draw`

sprite_stack_draw —— 把 combkit.sprite_stack 雕好的假 3D 像素物件放進 ManimGL，可以轉、可以 animate。

常數：`CACHE`

- `turntable_gif(vol: np.ndarray, frames: int=72, squash: float=0.75, spacing: float=1.0, shadow: bool=True, outline: bool=True, fps: int=24)` — 體積 → 透明底、1 倍像素的轉盤 GIF 路徑（有快取）。第 k 格是 360·k/frames 度。
- **class `StackSprite`** — 假 3D 像素物件（sprite stacking）的 ManimGL 物件。set_angle(度) 換角度；可以 .animate.set_angle(…)。
  - `.set_angle(degrees: float)` — 
  - `.get_angle()` — 
  - `.spin(degrees_per_second: float=90.0)` — 一直轉（加一個 updater）；停止用 clear_updaters()。
- `check()` — 不開視窗的檢查：GIF 有透明、格數對、解回來的第 k 格就是 render_stack_image 的第 k 個角度。

## `combkit.draw.storm_fx`

combkit.draw.storm_fx —— 「閃電＋發光眼睛」的哏圖合成（1.232.0；numpy＋Pillow，不需要 ManimGL）。

常數：`IMPACT`、`LOOKS`、`DEMO_EYES`

- `blur(a, r)` — a 是 0..1 的二維陣列；回傳高斯模糊後的陣列。
- `screen(img, add)` — screen 混色：把 add 的光疊到 img 上。
- `bloom(layer, col, gains=((4, 1.2), (14, 1.5), (45, 1.6)), core=1.0)` — 灰階亮線 → 有顏色的光：gains 是 (模糊半徑, 增益)，染上 col；core 是中心留白的強度。
- `clouds(rng, w, h, cells=((270, 0.5), (135, 0.25), (60, 0.15), (25, 0.1)))` — 多層雜訊的雲，0..1。cells 是 (格子大小, 權重)。
- `polyline(rng, a, b, rough=0.2, n=7)` — 從 a 到 b 的折線：每次把每一段的中點往垂直方向推（中點位移法），做 n 次，共 2**n + 1 個點。
- `bolt(rng, a, b, level=0, out=None, max_level=3)` — 一道閃電：主幹加分岔。回傳 [(點列, 層級), ...]，層級越大越細越暗。座標單位不限（像素或 ManimGL 單位都可以）。
- `bolt_layer(bolts, w, h, width=7.0)` — 把 bolt() 的結果畫成 0..1 的灰階圖（之後交給 bloom）。
- `text_masks(text, size, y, w, h, font=None, shear=0.18)` — 一行置中的字，中心在畫面高度的 y（0..1）。回傳 (字, 外框) 兩張 0..1 的遮罩；shear > 0 往右斜。
- `measure_grid(img, out=None, height=760, bg=(90, 120, 90))` — 在圖上每 5% 畫一條座標線並標數字，用來讀出眼睛的位置（比例）。回傳 PIL 圖；給 out 就存檔。
- `demo_face(size=600)` — 示範用的一顆頭（白底黑線、透明背景）；眼睛在 DEMO_EYES。
- `storm_portrait(img, eyes, size=(1080, 1350), height=None, cx=0.5, seed=0, look='violet', sky=None, bolt_col=None, rim=None, tint=None, eye_col=None, eye_r=(0.04, 0.025), lasers=None, ember=None, text=None, text_y=0.845, text_size=310, font=None, n_back=6, n_front=2, shade=0.8)` — 一張透明底的人像 → 閃電背景、發光眼睛的哏圖（PIL 圖，RGB）。
- `finish(img, rng, chroma=3, vignette=0.3, grain=0.018)` — 收尾：紅藍錯開 chroma 像素、暗角、顆粒。img 是 0..1 的 (h, w, 3)；回傳 PIL 圖。
- `check()` — 

## `combkit.draw.swatch_pal`

swatch_pal.py —— 使用者 2026-11-10 給的 12 張配色卡與 5 張圖、2026-11-22 與 11-23 各 5 張圖、11-23 的 3 張教學片截圖做成的 30 個調色盤，登記進 art_kit.PAL。

常數：`_NEW`、`SW`、`_AW`、`SW_CARDS`

- `check(verbose=True)` — 
- `swatch_sheet(out, names=None, w=1920, h=1700)` — 每個調色盤一列：左邊是底色漸層與卡名，右邊是主色方塊（下面小格是配色卡上的原色，自己補的顏色不列）。

## `combkit.draw.sym_draw`

sym_draw.py —— Harter PSDS 第 1–8 章共用的畫圖元件（ManimGL，`from manimlib import *`）。數學在 sym_mat.py（先算、再畫）。

常數：`KET_COLOR`、`BRA_COLOR`、`P1_COLOR`、`P2_COLOR`、`BEAM_COLOR`、`BOX_COLOR`、`MASS_COLOR`、`SPRING_COLOR`、`BOB_COLOR`、`ROD_COLOR`、`WEAK_COLOR`、`STRONG_COLOR`、`PHASOR_COLOR`、`MIRROR_COLOR`、`N_COLOR`、`H_COLOR`、`LABEL_COLORS`、`SIX_ORDER`、`SIX_COORD_DEG`、`SIX_COORD_MASS`、`SIX_COORD_TEX`、`DIAG_COLORS`、`POS_COLOR`、`NEG_COLOR`、`IPOS_COLOR`、`INEG_COLOR`、`X_COLOR`、`F_COLOR`、`OCT_COLORS`、`OCT_SITES`、`OCT_DIAGONALS`、`XF6_COORDS`、`BODY_COLORS`、`LAB_COLOR`、`CRANK_COLOR`、`PROB_COLOR`、`A_COLOR`、`B_COLOR`、`STRESS_COLOR`、`STRAIN_COLOR`、`EFIELD_COLOR`、`BFIELD_COLOR`、`STIM_COLOR`、`RESP_COLOR`、`P_COLOR`、`E_COLOR`、`J1_COLOR`、`J2_COLOR`、`J3_COLOR`、`POL_COLOR`、`STOKES_COLOR`、`POT_G_COLOR`、`POT_U_COLOR`、`TRAJ_COLOR`、`FRONT_COLOR`、`ENV_COLOR`、`PACKET_COLOR`、`PACKET_ENV_COLOR`、`SPIN_COLOR`、`DRESSED_COLOR`、`BARE_COLOR`

- `entry_tex(x)` — 
- `mat_tex(rows, colors=None, font_size: float=34, h_buff: float=0.45, v_buff: float=0.28, paren_color=WHITE)` — 
- `mat_entry(m: VGroup, i: int, j: int)` — 
- `mat_row(m: VGroup, i: int)` — 
- `mat_col(m: VGroup, j: int)` — 
- `labeled_mat(lhs_tex: str, rows, font_size: float=34, **kw)` — 
- `analyzer(angle: float=0, width: float=1.6, height: float=1.0, label: str | None=None, recombine: bool=False, color=BOX_COLOR, font_size: float=26)` — 
- `port(an: VGroup, side: str, k: int=0)` — 
- `beam(start, end, intensity: float=1.0, color=BEAM_COLOR, max_width: float=14)` — 
- `split_beams(an: VGroup, p1: float, length: float=1.4, spread: float=0.35, **kw)` — 
- `vec_plane(unit: float=1.0, xr: float=3, yr: float=3)` — 
- `vec_arrow(plane, v, color=KET_COLOR, label_tex: str | None=None, font_size: float=30)` — 
- `eigen_line(plane, v, color=GREY_B, extent: float=3.0)` — 
- `circle_image(plane, M, n: int=72, alpha: float=1.0, color=WHITE, stroke_width: float=3)` — 
- `contour_around(axes, center: float, r: float, color=TEAL, stroke_width: float=3)` — 
- **class `SpringChain`** — 
  - `.wall_pts()` — 兩面牆的中點（隨整條鏈移動）。
  - `.eq()` — 各質量的平衡位置（隨整條鏈移動）。
  - `.set_displacements(xs)` — 
- `spring(a, b, coils: int=6, amp: float=0.1, color=SPRING_COLOR, width: float=2.5)` — a → b 的一根彈簧（任意方向）；要動就在 updater 裡 .set_points_as_corners(spring_points(a, b, …))。
- `spring_points(a, b, coils: int=6, amp: float=0.1)` — 
- **class `PendulumRow`** — 一排單擺（側視）。第 i 擺的偏角 = unit·x_i（弧度）；相鄰擺桿在 spring_height（擺長的比例）處以彈簧相連。
  - `.pivots()` — 各支點座標（隨整排移動）。
  - `.bob_position(i: int, x: float)` — 
  - `.set_displacements(xs)` — 
- **class `PendulumRing`** — 俯視的單擺環。第 p 個錘在角度 start_angle + s·2πp/n（clockwise=True 時 s = −1）；位移沿切向或徑向。
  - `.rest()` — 各錘的平衡位置（隨整個環移動）。
  - `.set_displacements(xs)` — 
- **class `PhasorClock`** — 相量鐘面：指針指到 center + radius·(Re z, Im z)。e^{−iωt} 的相量順時針轉。
  - `.set_value(z)` — 
- `band_dots(axes, ks, values, color=YELLOW, radius: float=0.05)` — 能帶／色散的點 (k, 值)（≤ 60 個）。
- `band_curve(axes, f, k0: float=-PI, k1: float=PI, n: int=60, color=YELLOW, stroke_width: float=3)` — y = f(k) 的曲線（n 點，一條 VMobject）。
- `level_lines(axes, values, x0: float, x1: float, color=YELLOW, stroke_width: float=3)` — 能階的水平短線（y = 各值，x 從 x0 到 x1）。
- `quad_contours(plane, F, levels=(0.5, 1.0, 2.0), n: int=60, color=TEAL, stroke_width: float=2.5)` — ½xᵀ𝓕x = level 的等位橢圓（𝓕 對稱正定 2×2，可給 sympy Matrix）。
- `mirror_lines(radius: float=2.0, angles=(120, 60, 0), labels=('\\sigma_1', '\\sigma_2', '\\sigma_3'), color=MIRROR_COLOR, font_size: float=26, center=ORIGIN)` — 固定在紙上的鏡線（Fig. 3.1.2；角度＝ sym_nonabel.MIRROR_DEG）：過 center 的虛線＋標籤（放在右半邊那一端）。
- **class `BobTriangle`** — 俯視的三個擺錘（Fig. 3.1.2）：名字 a、b、c，平衡位置在 0°、120°、240°（虛線小圓）；
  - `.point(p)` — state 座標 → 畫面座標（隨整組移動）。
  - `.set_state(state)` — 
  - `.anim_to(state)` — 移到新的 state 的動畫列表（直線移動；標籤字母不翻轉）。
- **class `SpringTriangle`** — Fig. 3.4.1 的六自由度彈簧質量模型（俯視）：三個質點在 0°、120°、240°（半徑 radius），三邊彈簧 k₁，
  - `.rest()` — 
  - `.disp(x6)` — 6 個正則座標 → 三個質點的位移向量（已乘 unit）。
  - `.set_displacements(x6)` — 
  - `.coord_arrows(length: float=0.55, font_size: float=18, color=KET_COLOR)` — 六個座標箭頭 |g⟩ 與標籤 ⟨g|x⟩（Fig. 3.4.1）。
  - `.displacement_arrows(x6, scale: float=1.0, color=KET_COLOR)` — 每個質點的位移箭頭（長度 = scale·unit·|位移|；太短的略過）。
- `sym_table(col_labels, row_labels, rows, cell_w: float=0.62, row_h: float=0.42, font_size: float=24, corner: str='', first_w: float | None=None, label_color=YELLOW)` — 群乘法表、類代數表、特徵標表、相關表：表頭列＝ col_labels、第一行＝ row_labels（TeX），格子是 TeX 字串／int／sympy（entry_tex）。
- `perm_grid(M, cell: float=0.3, on_color=YELLOW, off_color=GREY_E, row_labels=None, col_labels=None, font_size: float=18, show_values: bool=False)` — 矩陣的格子圖（正則表示 𝓡(g)、塊對角的 T†𝓡T）：非零格填 on_color。→ VGroup(cells, labels, values)，
- **class `View3D`** — 2D 畫面上的 3D 正交投影（不用 3D 相機：這台 wgpu 渲染器的 Surface／DotCloud 緊接在 VMobject 後面畫會出錯）。
  - `.matrix()` — 
  - `.project(v)` — 
  - `.depth(v)` — 
- **class `SphereView`** — Hamilton 轉的球（Fig. 3.1.5–3.1.7、3.2.1）：經緯線（前面亮、後面淡）＋可加的大圓弧、轉軸、點，全部用 View3D 投影。
  - `.project(v)` — 
  - `.add_arc(N1, N2, color=YELLOW, width: float=6, tip: bool=True)` — 
  - `.add_axis(axis, color=GREY_B, length: float=1.3)` — 
  - `.add_point(v, color=WHITE, radius: float=0.06)` — 
  - `.set_view(theta: float | None=None, phi: float | None=None)` — 
- `polar_curve(f, radius: float=1.5, amp: float=0.3, center=ORIGIN, n: int=60, color=YELLOW, width: float=3)` — 環上的波（Fig. 3.6.2、3.6.5）：r(φ) = radius + amp·f(φ) 的閉曲線（n 點）。
- **class `NH3Model`** — 球棍 NH₃（Fig. 3.7.1），用 View3D 投影到畫面（不用 3D 相機）：N 在上（N_COLOR）、三個 H 在下（H_COLOR），
  - `.positions3(x12)` — [H1, H2, H3, N] 的 3D 位置（分子座標）。
  - `.set_displacements(x12)` — 
  - `.set_view(theta: float | None=None, phi: float | None=None)` — 
- `irrep_color(label: str)` — 不可約表示標記 → 顏色（"T_{1u}"、"E_g"、"A_1" 都可以；g/u 不分）。
- `rot_matrix(axis, deg)` — 繞 axis 逆時針轉 deg 度的 3×3 矩陣（Rodrigues，浮點；動畫用 rot_matrix(axis, t·deg)）。
- **class `CubeView`** — 投影的立方體（Fig. 4.1.1–4.1.2、4.2.1–4.2.2）：12 條稜、四條上色的體對角線（DIAG_COLORS，端點標 1–4，編號＝ sym_oct.DIAGONALS）、
  - `.redraw()` — 
  - `.set_rotation(Rm)` — 
  - `.set_view(theta: float | None=None, phi: float | None=None)` — 
  - `.add_axis(axis, color=GREY_B, length: float=1.6, label_tex: str | None=None, font_size: float=22)` — 
  - `.add_arrow(v, color=KET_COLOR, label_tex: str | None=None, body: bool=False, font_size: float=22)` — 
- **class `OctaSites`** — 八面體的六個頂點（Fig. 4.3.1–4.3.2、4.3.4–4.3.7）：|1⟩…|6⟩ 在 +z, −z, +x, −x, +y, −y（＝ sym_oct.SITES），用 View3D 投影。
  - `.point(i: int)` — 
  - `.redraw()` — 
  - `.set_amplitudes(v, min_frac: float=0.25, value_texs=None)` — 
  - `.set_view(theta: float | None=None, phi: float | None=None)` — 
- `level_diagram(columns, links=(), col_w: float=1.0, gap: float=1.4, unit: float=0.5, font_size: float=22, deg_gap: float=0.07, colors=None, headers=None, header_size: float=20, stroke_width: float=4)` — 能階分裂／相關圖（Fig. 4.2.3、4.3.2、4.3.5、4.4.3）：columns ＝ 每一欄的 [(能量, 標記 TeX, 簡併度), …]；簡併度 d 畫成 d 條間隔 deg_gap
- **class `XF6Model`** — 球棍 XF6（Fig. 4.4.1–4.4.4、4.4.7），用 View3D 投影：中心 X（X_COLOR）、六個 F（F_COLOR，原子 0–5 在 OCT_SITES·bond）、
  - `.positions3(x21)` — [F0, …, F5, X] 的 3D 位置。
  - `.set_displacements(x21)` — 
  - `.arrows(x21, scale: float=1.0, color=KET_COLOR, min_len: float=0.04)` — 
  - `.set_view(theta: float | None=None, phi: float | None=None)` — 
- **class `TriadBall`** — 投影的球＋本體三腳架（Fig. 5.1.1、5.3.1–5.3.5、5.5.10–5.5.11）：外輪廓（正交投影下永遠是圓）、跟著物體轉的赤道與本初子午線
  - `.project(v)` — 
  - `.redraw()` — 
  - `.set_rotation(Rm)` — 
  - `.set_view(theta: float | None=None, phi: float | None=None)` — 
  - `.add_crank(axis, color=CRANK_COLOR, label_tex: str | None=None, length: float=1.6)` — 
  - `.tip(k: int)` — 
  - `.trail(k: int, Rs, color=None, width: float=3)` — 
- **class `VectorCone`** — 角動量向量錐（Fig. 5.4.4、5.5.3、5.5.6）：頂點在原點、軸沿 R_y(β)ẑ、斜高 √(j(j+1))·unit、軸上的高 m·unit（cos θ = m/√(j(j+1))）。
  - `.set_beta(beta: float)` — 
- `cone_family(j, unit: float=0.5, view: View3D | None=None, colors=None)` — Fig. 5.4.4：m = j…−j 的一整族圓錐（同一個頂點）＋ z 軸虛線。colors：{m: 顏色}；預設由暖到冷。→ VGroup，.cones[k] 對應 m = j − k。
- **class `ProbBars`** — 機率／振幅長條（Fig. 5.5.2–5.5.5）：n 根長條、底線、下面的標記。ProbBars(values, labels=None, width=0.32, gap=0.1,
  - `.set_values(values)` — 
  - `.top(i: int)` — 
- `ladder_column(levels, width: float=1.0, unit: float=0.5, font_size: float=20, stroke_width: float=3, left_buff: float=0.1, right_buff: float=0.1)` — 轉子／殼層能階梯（Fig. 5.5.7、5.6.7、5.8.6）：levels = [(能量, 左邊 TeX 或 None, 右邊 TeX 或 None, 顏色), …]；
- `weight_diagram(weights, unit: float=0.6, roots=None, axes: bool=True, axis_labels=('H_1', 'H_2'), extent: float=2.2, dot_radius: float=0.07, color=YELLOW, root_color=TEAL, font_size: float=20, ring_gap: float=0.07)` — 根圖／權圖（Fig. 5.8.2–5.8.5）：weights = {(x, y): 重數} 或 [(x, y), …]（重數 > 1 加同心圓圈）；roots = [(x, y, 標記 TeX 或 None), …]
- `mnemonic_wheel(labels, radius: float=1.5, start_deg: float=180, direction: int=-1, font_size: float=24, colors=None, ring_color=GREY_B, angles=None)` — 助記輪（Fig. 5.6.8、5.6.9、5.7.3、5.7.6）：圓環＋沿圓周的 irrep 標記（TeX）。第 k 個標記在角度 start_deg + direction·k·360/n
- `wheel_marker(wheel, k: int, text: str | None=None, inner: bool=True, color=YELLOW, font_size: float=18)` — 助記輪上第 k 格的箭頭標（inner=True 在圈內指向該格、False 在圈外）；text 以 $ 開頭結尾的當 TeX，其餘用 zh。
- **class `PairOcta`** — 兩個粒子在八面體上（Fig. 6.1.1）：OctaSites 加上粒子 A（大的空心光暈，A_COLOR）與 B（小實心點，B_COLOR）。
  - `.set_pair(i: int, j: int)` — 
  - `.redraw()` — 
- **class `PairGrid`** — 6×6 的兩粒子格子（(6.1.1)、(6.1.8) 的字典序；列 = 粒子 A 的 i、行 = 粒子 B 的 j）：PairGrid(n=6, cell=0.42, font_size=16,
  - `.color_cells(M, palette: dict, opacity: float=0.75)` — 
- **class `StrainCube`** — 投影的立方體（Fig. 6.3.2、6.3.4、6.3.6）：StrainCube(size=1.0, view=None, color=GREY_A, show_ref=True)。
  - `.vertex(v)` — 
  - `.face_center(f: int)` — 
  - `.redraw()` — 
  - `.set_strain(S)` — 
  - `.face_arrows(T, scale: float=0.5, color=STRESS_COLOR, faces=(0, 1, 2, 3, 4, 5), thickness: float=3)` — 
- `field_glyph(kind: str='out', radius: float=0.12, color=BFIELD_COLOR)` — 場與電荷的小記號（Fig. 6.3.10–6.3.11）：kind = "out"（⊙，指出紙面）、"in"（⊗）、"+"、"-"（帶號的電荷圓）。
- `current_loop(center=ORIGIN, rx: float=0.5, ry: float=0.18, sense: int=1, color=BFIELD_COLOR, width: float=3)` — 斜看的電流環（橢圓＋前緣一個箭頭；sense = +1 前緣向右＝從上往下看逆時針，B 向上；−1 反向）→ VGroup(環, 箭頭)。
- `trace_curve(axes, ts, ys, color=RESP_COLOR, stroke_width: float=2.5)` — 時間曲線（Fig. 6.5.1）：plot_axes 上的折線（一條 VMobject；n ≤ 1000 點，靜態畫、ShowCreation，不放進 updater）。
- **class `SmithChart`** — Smith 圖（Fig. 6.5.3）：SmithChart(S=1, gamma=0.1, unit=0.25, deltas=(), extent=None)：實軸、虛軸、Γ 圓（直徑 S/Γ 沿虛軸）、
  - `.point(delta: float)` — 
  - `.get_origin()` — 
  - `.phasor(delta: float, color=YELLOW)` — 
- `hat_contours(center=ORIGIN, unit: float=2.0, j: float=1.0, k: float=1.0, r: float=0.0, levels=(-0.2, -0.1, 0.0, 0.2), n: int=60, colors=None, stroke_width: float=2.5)` — 墨西哥帽（Fig. 6.7.1）下層 ε−(x1, x2) = kρ² − (j²ρ² + 2jrρ³cos3φ + r²ρ⁴)^{1/2} 的等高線（(6.7.8)；自己算，不 import sym_prod）：
- `hat_profile(axes, j: float=1.0, k: float=1.0, r: float=0.0, phi_deg: float=0.0, rho_max: float=1.4, n: int=60, colors=(GREY_A, TEAL), stroke_width: float=3)` — Fig. 6.7.3 的截面：沿 φ（右半，x > 0）與 φ + 180°（左半，x < 0）的 ε+（上層）、ε−（下層）→ VGroup(上層, 下層)（各一條 2n 點的線）。
- **class `SpinTop`** — 小陀螺（Fig. 7.1.1）：球、自旋箭頭（與向上夾 angle 度）、繞箭頭的進動虛線橢圓、可選的標籤（球下方）。
  - `.set_angle(angle: float)` — 
- **class `SpinPair`** — 兩個 SpinTop（質子大、電子小；Fig. 7.1.1 與 H701 的四個乘積態）。.set_ms(m1, m2)：+½ ↑、−½ ↓、0 → 水平（疊加態的示意）。
  - `.set_ms(m1: float, m2: float)` — 
- `vector_triangle(j1, j2, j3, unit: float=0.5, start=ORIGIN, angle: float=0.0, colors=(J1_COLOR, J2_COLOR, J3_COLOR), labels: bool=True, font_size: float=24)` — Fig. 7.1.5：|j1| + |j2| ＝ |j3| 的三角形（邊長 √(j(j+1))·unit）；j3 沿 angle 度，j1 在 j3 的左側（逆時針）。
- **class `CouplingCone`** — Fig. 7.1.6：總角動量 J（長 √(J(J+1))，與 z 軸夾 Θ，cos Θ = M/|J|，在 xz 平面）、j1 繞 J 的錐（夾角 θ13 由餘弦定律）、
  - `.j1_vector(phase: float)` — 
  - `.set_phase(phase: float)` — 
- **class `RESurface`** — RE 曲面的投影（不用真 3D）：每個能量一組等高線（單位向量折線 × 該組半徑），前面亮、後面淡；可加淡色經緯網與本體三軸。
  - `.mesh_lines(radius_fn, n_lat: int=5, n_lon: int=8, n: int=48)` — 淡色經緯網：radius_fn(n×3 單位向量) → 半徑陣列；回傳 [n×3 點]（已乘半徑）。
  - `.set_view(theta: float | None=None, phi: float | None=None)` — 
- **class `PoincareSphere`** — Poincaré–Stokes 球（Fig. 7.5.1(b2)）：SphereView ＋ A、B、C 三軸（A→x、B→y、C→z）與標籤；
  - `.add_stokes(S, color=STOKES_COLOR)` — 
  - `.set_stokes(g: VGroup, S)` — 
- `polarization_ellipse(a: float, b: float, phi: float=0.0, center=ORIGIN, unit: float=1.0, color=POL_COLOR, n: int=60, arrow: bool=True, width: float=3)` — (7.5.20a,b)：E(Φ) = (a cos Φ cos φ − b sin Φ sin φ, a cos Φ sin φ + b sin Φ cos φ)·unit；b > 0 時 Φ 增加是逆時針（右旋）。
- `ellipse_from_stokes(S, center=ORIGIN, unit: float=1.0, color=POL_COLOR, **kw)` — Stokes (S_A, S_B, S_C)（(7.5.25) 圓欄）→ ψ = ½asin(S_C/I)、φ = ½atan2(S_B, S_A)、a = √I cos ψ、b = √I sin ψ。
- `projected_curve(points3, view: View3D, color=TEAL, width: float=2.5, front: float=1.0, back: float=0.3)` — 3D 折線（例如振子相空間 (x1, x2, p1) 的軌跡，Fig. 7.5.9–7.5.10）投影；前（depth ≥ 0）亮、後淡。
- `box_frame(X: float, Y: float, center=ORIGIN, unit: float=1.0, angle: float=0.0, color=GREY_B, width: float=1.6)` — 2X×2Y 的虛線盒（Fig. 7.5.5 的線偏振盒；Fig. 7.5.6 的傾斜盒用 angle，度）。
- `potential_curves(axes, xs, ys_list, colors=(POT_G_COLOR, POT_U_COLOR), labels=None, label_x=None, font_size: float=22, width: float=3)` — plot_axes 上的位能曲線（Fig. 7.6.2）：每條一個 VMobject（建議 ≤ 60 點），標籤放在 x = label_x（預設最右）。→ VGroup(curves, labels)。
- `min_marker(axes, x: float, y: float, color=YELLOW, label_tex: str | None=None, font_size: float=20, drop: bool=True)` — 極小點：點＋（可選）落到 y = 0 的虛線＋標籤（點的右下方）。
- `polyline(axes, pts, color=TRAJ_COLOR, width: float=2.5, dashed: bool=False, num_dashes: int=40)` — plot_axes 上的一條折線（pts：(n, 2) 資料座標；建議 ≤ 60 點、靜態）；dashed=True 畫成虛線。
- `line_family(axes, lines, x0: float, x1: float, color=GREY_B, width: float=1.6, highlight=None, hcolor=YELLOW)` — 直線族 Y = sX + b（lines = [(s, b)]，sym_dyn.line_family 的輸出；Fig. 8.1.2）在 x ∈ [x0, x1] 的線段；highlight = 要標亮的序號。
- `trajectory_fronts(axes, trajs, fronts, traj_color=TRAJ_COLOR, front_color=FRONT_COLOR, traj_width: float=1.6, front_width: float=2.5)` — Fig. 8.1.6：軌跡族（trajs：[(n, 2)]，sym_dyn.trajectory）＋ 等 S_H 波前（fronts：[(n, 2)] 或 {level: [段…]}，sym_dyn.fig816_curves）。
- **class `PhasePhasor`** — 相空間的相量（Fig. 8.2.1）：圓心 center、半徑 radius 的虛線軌道（|α| = amp 對到 radius）、兩軸、從圓心到 α 的箭頭、
  - `.point(z)` — 
  - `.set_alpha(z)` — 
- `snapshot_stack(xs, rows, unit_x: float=0.45, unit_y: float=0.5, gap: float=0.45, top=ORIGIN, re_color=PACKET_COLOR, env_color=PACKET_ENV_COLOR, width: float=2.0, envelope: bool=True, baseline: bool=True)` — 波包快照列（Fig. 8.2.2、8.3.2(a)）：rows = [複數陣列（在 xs 上）]，第 k 列畫在 y = top_y − k·gap：實線 Re χ、虛線 |χ|（envelope）、
- **class `CrankSphere`** — 曲柄向量 ω 與自旋向量 S 的 3D 圖（Fig. 8.5.1、7.5.3）：SphereView（球面代表 |v| = ½，即自旋向量的長度）＋ 三軸與標籤；
  - `.vec_point(v)` — 
  - `.add_vector(v, color=SPIN_COLOR, label_tex: str | None=None, font_size: float=22)` — 
  - `.set_vector(g: VGroup, v)` — 
  - `.add_trail(points3, color=SPIN_COLOR, width: float=2.0, front: float=1.0, back: float=0.3)` — 
  - `.cone_rim(axis, half_angle: float, length: float=0.5, n: int=48)` — 
- `dressed_ladder(blocks, unit: float=1.0, base=ORIGIN, bare_w: float=0.7, dressed_w: float=0.8, gap: float=0.55, font_size: float=18, labels: bool=True)` — Jaynes–Cummings 穿衣能階梯（Fig. 8.7.1）：blocks = [(N, 下穿衣, 上穿衣, 裸 |N⟩|↓⟩, 裸 |N−1⟩|↑⟩)]（sym_dyn.jc_ladder 的輸出；

## `combkit.draw.tdraw`

tdraw.py —— tu_dg 的畫圖元件（ManimGL 1.7.2；數學由 utils\dg_core.py 算；由 tu_manifolds 複製，類別都還在，場景代理人看 notes\tdraw_cheatsheet.md 就夠）

常數：`COLORS`、`BG`

- `eq_tag(text, mob, direction=RIGHT, buff=0.3, font_size=20)` — 
- `page_tag(text, font_size=18)` — 
- `sphere_wire(view, radius=1.6, lats=(-60, -30, 0, 30, 60), n_lon=8, color=GREY_B, width=1.2, back=0.25)` — 
- `torus_wire(view, R=1.6, r=0.6, n_u=12, n_v=8, color=GREY_B, width=1.2, back=0.25)` — 
- `grid(xr=(-2, 2), yr=(-2, 2), step=0.5, center=ORIGIN, scale=1.0, color=COLORS['grid'], width=1.0)` — 
- `mapped_grid(f, xr=(-1, 1), yr=(-1, 1), step=0.25, center=ORIGIN, scale=1.0, n=40, color=COLORS['chart'], width=1.5)` — f 回傳 None 的點會切斷那條線（例如不在定義域裡）。
- `perm_strings(perm, width=3.0, height=1.6, center=ORIGIN, color=COLORS['chart'], font_size=28)` — 上排 i 連到下排 σ(i)（perm 0 起算）。回傳 VGroup(上排數字, 下排數字, 繩子)；繩子用 smooth 曲線。
- `parallelogram(v, w, origin=ORIGIN, scale=1.0, width=3.0)` — 
- `covector_lines(a, c_values=(-2, -1, 0, 1, 2), center=ORIGIN, scale=1.0, half=2.5, color=COLORS['form'], width=2.0)` — a = (a_1, a_2) ≠ 0：等值線 a_1 x + a_2 y = c 夾在 [−half, half]² 裡（座標單位）。
- `arrow(p, v, center=ORIGIN, scale=1.0, color=COLORS['vector'], width=4.0)` — 
- `field_arrows(X, xr=(-2, 2), yr=(-2, 2), step=0.5, center=ORIGIN, scale=1.0, length=0.4, color=COLORS['vector'], width=2.5)` — 
- `curve2d(pts, center=ORIGIN, scale=1.0, color=COLORS['chart'], width=3.0, max_points=200)` — 
- `plane_patch(view, p, t1, t2, half=0.6, color=COLORS['form'], opacity=0.25, width=2.0)` — 
- `surface_wire(view, P, ur=(0, 1), vr=(0, 1), nu=12, nv=8, color=GREY_B, width=1.2, back=0.25, n=61)` — 
- `surface_patch(view, P, ur=(0, 1), vr=(0, 1), color=COLORS['form'], opacity=0.3, width=1.5, n=12)` — 
- `mobius_wire(view, half=0.5, nu=48, nv=4, color=GREY_B, width=1.2, back=0.25)` — 
- **class `WireSurface`** — 參數曲面線框。S：DG.Surface 或吃陣列的 P(U, V) → (...,3)。u = 常數 nu+1 條、v = 常數 nv+1 條，每條 n 點。
  - `.redraw(P=None)` — 
- `wire_surface(view, S, ur=(0, TAU), vr=(0, TAU), nu=16, nv=24, n=61, color=GREY_B, width=1.2, back=0.25, facing=True)` — 
- `k_color(val, vmax=1.0)` — K 的色階：負 COLORS["neg"]、0 灰、正 COLORS["pos"]；|val| ≥ vmax 飽和。
- **class `KMesh`** — 依 K 上色的網格。S：DG.Surface（用 S.r、S.K、S.N）；或給 K=函數(U, V) 換成別的量（例如主曲率）。每格一個多邊形，遠的先畫。
  - `.redraw()` — 
- `k_mesh(view, S, ur=(0, TAU), vr=(0, TAU), nu=48, nv=24, vmax=1.0, opacity=0.9, stroke=0.0, K=None, cull=True)` — 
- `orient_loop(center=ORIGIN, radius=0.3, ccw=True, color=COLORS['vector'], width=3.0)` — 
- **class `SpaceBox`** — 向量空間 = dim 個小格直排（編號由下往上 0..dim−1）；center 是格子欄的中心，label 放在正下方。dim = 0 時畫一條灰線（.cells 是空的）。
  - `.part(i, j)` — 
- **class `ComplexBoxes`** — cochain 複形（或正合列）的方塊圖：dims[k] = dim Cᵏ，ranks[k] = rank d_k（長 len(dims) − 1；None = 正合，r_k = d_k − r_{k−1}）。
  - `.im(k)` — 
  - `.hom(k)` — 
  - `.fwd(k)` — 
  - `.band(k)` — 
- **class `CDGrid`** — 交換圖格子。rows：列由上到下，元素是 Tex 字串、Mobject 或 None（空格）。
  - `.node(r, k)` — 
  - `.h(r, k)` — 
  - `.v(r, k)` — 
  - `.tag_h(r, k)` — 
  - `.tag_v(r, k)` — 
  - `.route(cells)` — 
- **class `SnakeLES`** — 長正合列的蛇形排版：rows 由上到下（最低次放最下面）；每一列尾端用 S 形線接到上一列的開頭，標 d^*。
  - `.link(r)` — 
  - `.tag_link(r)` — 
- **class `TexTable`** — 簡單表格。rows：字串（Tex；"zh:中文" 用 Text）、Mobject 或 None；欄寬自動，總寬超過 max_width 就整張縮小。
  - `.cell(r, c)` — 
  - `.row(r)` — 
  - `.col(c)` — 
- `arc(a0, a1, radius=1.5, center=ORIGIN, color=COLORS['chart'], width=4.0, n=61)` — 角度 a0 → a1 的圓弧（折線；a1 < a0 就順時針）。
- `circle_graph(fn, center=ORIGIN, radius=1.5, gain=0.5, a_range=(0.0, TAU), color=COLORS['form'], width=3.0, n=241, fill=0.0)` — 圓周上的函數圖：r = radius + gain·fn(θ)，外凸＝正（本系列的畫法，讀本 §5）。
- **class `CircleCover`** — Fig. 26.2 的覆蓋：.base 單位圓、.U 左弧 (π/4, 7π/4)、.V 右弧 (−3π/4, 3π/4)、.A 上 (π/4, 3π/4)、.B 下 (5π/4, 7π/4)。
- `torus_point(u, v, R=1.6, r=0.6, upright=False)` — 環面的點。upright=True：環立起來（中心圓在 xz 平面，Fig. 28.1），u = 0 在右、u = π/2 在頂。v 是繞管子的角。
- `tube_circle(view, u, R=1.6, r=0.6, upright=True, color=COLORS['vector'], width=3.0, back=0.3)` — 繞管子的小圓（u 固定）：Fig. 28.1 的生成元 ω_U、ω_V 方向。
- `long_circle(view, v, R=1.6, r=0.6, upright=True, color=COLORS['form'], width=3.0, back=0.3)` — 繞大圈的圓（v 固定）。
- **class `TorusCut`** — Fig. 28.1：立著的環面切成上下兩拱。.U（上拱，u ∈ (−δ, π+δ)）、.V（下拱）、.A（右短圓柱，u ∈ (−δ, δ)）、.B（左短圓柱）。
- **class `GenusOutline`** — 虧格 g 曲面的平面示意（Fig. 28.3–28.4）：外輪廓是 g 個橢圓的平滑聯集，每個洞是一隻眼。
  - `.h(q)` — 
  - `.loop(q, color=COLORS['vector'], width=3.0, thick=0.16)` — 
- **class `PolygonWord`** — 多邊形字（Fig. 28.5、28.7–28.9）：word = [(字母, ±1), …]（tu_ch7.word("c- b a b- …")）。邊 0 在頂，clockwise=True 順時針讀；
  - `.edge(i)` — 
  - `.tag(i)` — 
  - `.vert(i)` — 
  - `.corner_dots(classes, radius=0.08)` — 
- **class `RealLine`** — 實數線：.p(x, lift) 真實座標 → 畫面點（lift 往上抬，多個區間分層放）；.interval 畫區間（Tu 的 ]a, b[：開端空心、閉端實心；a、b 是 None 就延伸到線的盡頭、不畫端點）；.point 畫點。
  - `.p(x, lift=0.0)` — 
  - `.point(x, lift=0.0, color=COLORS['point'], radius=0.075, hollow=False)` — 
  - `.interval(a, b, lift=0.0, left_open=True, right_open=True, color=COLORS['chart'], width=6.0, radius=0.075)` — 
- **class `FiniteSpace`** — 有限拓撲空間：名字 names（字串或串列）的點排成一圈（第一點在頂、順時針；2 點左右、4 點方形）。.pts[x]、.dot(x)、.tag(x)。
  - `.dot(x)` — 
  - `.tag(x)` — 
  - `.blob(subset, color=COLORS['chart'], pad=None, opacity=0.2, width=2.0)` — 
  - `.blobs(family, colors=None, opacity=0.14, width=2.0)` — 
- `line3d(view, a, b, color=COLORS['chart'], width=3.0)` — 
- `arrow3d(view, a, b, color=COLORS['vector'], width=4.0)` — 
- **class `Frame3D`** — 右手座標架（三支箭頭 + 三個字）。R 的直行是 e₁、e₂、e₃ 的像；.set_rotation(R) 就地更新，動畫用
  - `.set_frame(p, R)` — 把標架整個搬到 p、換成 R（直行 = T、N、B）：沿曲線滑動的 Frenet 標架用。
  - `.set_rotation(R)` — 
- **class `Brick3D`** — 六面異色的實心磚（size = 三邊長）。凸體，只畫朝向鏡頭的面，所以遮擋正確；不用 Surface。.set_rotation(R) 就地更新。
  - `.set_rotation(R)` — 
- `shell(rin, rout, center=ORIGIN, color=COLORS['chart'], opacity=0.3, wobble=0.0, n=120, width=1.5)` — 環帶 rin < r < rout（rin = 0 是圓盤）；wobble > 0 時半徑乘 1 + wobble·cos 3θ，看起來不是正圓（Fig. C.1）。兩條邊都畫。
- `check()` — 
- **class `DGScene`** — 第 3 章場景的基底：類別屬性 say_pad（秒）＝每句 wait ≥ 1 的字幕多停多久；場景不要再覆寫 say。
  - `.say(*parts, wait=0.0, **kw)` — 
- **class `HalfPlane`** — 半平面座標框：視窗 x ∈ xr、y ∈ yr（yr[0] 通常 0），整個框的中心放在畫面點 center、框寬 width（等比例）。
  - `.p(xx, yy=None)` — 
  - `.contains(q, pad=1e-09)` — 
  - `.curve(pts, color=COLORS['chart'], width=3.0, step=0.04)` — 
  - `.geodesic(p, q, color=COLORS['chart'], width=3.0, n=81)` — 
  - `.full_geodesic(d, R, color=COLORS['chart'], width=3.0, n=181)` — 
  - `.arrow(p, v, color=COLORS['vector'], k=1.0, width=4.0)` — 
  - `.dot(p, color=COLORS['point'], radius=0.07)` — 
- `sphere_outline(view, radius=1.6, color=GREY_B, width=2.0)` — 正交投影下球的輪廓圓（畫面半徑 radius·view.scale）。
- `sph_curve(view, P, radius=1.6, color=COLORS['chart'], width=3.0, back=0.25)` — 單位球上的點列 P (n,3) 放大 radius 倍再投影（前亮後淡）。
- `lat_circle(view, phi0, radius=1.6, color=COLORS['chart2'], width=3.0, back=0.25, n=121)` — 餘緯度 φ0（弧度，從北極量）的緯線。
- `sph_arrow(view, p, v, radius=1.6, length=0.6, color=COLORS['vector'], width=4.0, back=0.35)` — 球面點 p（單位向量）上的切向箭頭：3D 從 radius·p 到 radius·p + length·v；在背面時變淡。
- `sph_dot(view, p, radius=1.6, color=COLORS['point'], size=0.07, back=0.35)` — 
- **class `AngleDial`** — 角度轉盤（§17.2、17.A、14.5–14.6 共用）：圓、參考方向刻度（a = 0 的方向＝畫面 +x）、指針、累加弧、讀數。
  - `.set_angle(a)` — 
- **class `MatGrid`** — 矩陣的即時數字顯示（§15.5–15.7）：方括號＋每格一個 DecimalNumber。
  - `.set_values(M)` — 
  - `.entry(i, j)` — 
- **class `CommSquare`** — 交換方塊（§15.6、15.9）：tl → tr（上，top）、bl → br（下，bottom）、tl ↓ bl（左，left）、tr ↓ br（右，right）。
- `check_ch3()` — 

## `combkit.draw.tiling_art`

tiling_art.py —— 北極圈（tilingart）的畫法：骨牌鋪磚的方格點陣、菱形鋪磚（等角投影的立方體堆疊）；純色底、無光暈。

- `pil_polys(fr, path, polys, cols, bg, outline=None, ss=2, width=1)` — 
- **class `TilingPlate`** — 
  - `.polys(fr, name, polys, cols, outline=None, width=1)` — 

## `combkit.draw.topo_font`

topo_font.py —— 拓撲字體的畫法（topofont）。數學在 combkit.topo_letters。

- `fibres_of(ch)` — 
- **class `Placed`** — 
  - `.xy(p)` — 
- `segments(A, C, color, width, opacity=1.0)` — 一個 VMobject 裝很多條互不相連的線段；比一條線一個物件快得多。
- `fibre_bundle(pl, stops, width=1.0, opacity=1.0, every=1, bins=36)` — 沿邊界分成 bins 段，每段一個顏色；stops 是沿邊界走一圈的色標（頭尾最好相同）。
- `solid(pl, t, color, bg)` — 外框先塗滿，洞再用底色蓋回去；外框和洞的走向相反，用帶號面積分辨。
- `skeleton(pl, color, width=2.0)` — 
- `line_of(word, cx, cy, height, gap=0.34)` — cy 是大寫中線，height 是大寫的高度（y = −1…1 對應 height）。
- `line_fit(word, cx, cy, width, gap=0.34)` — 
- **class `FontPlate`** — 
  - `.caption()` — 

## `combkit.draw.topo_gif`

topo_gif.py —— 拓撲字體的收縮動畫（GIF）：粗字母沿纖維收縮回細骨架，停一下，再長回來。數學在 combkit.topo_letters。

常數：`SWEEP`

- `ring_colors(stops, n)` — 
- **class `RetractFrames`** — 
  - `.frame(t)` — 
- `loop_times(fps=25, hold0=0.6, move=1.6, hold1=0.6)` — 
- `save_gif(frames, path, fps=25)` — 相同的連續格 PIL 會自動合併成較長的一格，總長不變。

## `combkit.draw.transitions`

transitions —— 100 種轉場（ManimGL 1.7.2），任何計畫都能用（combkit 1.243.0）。

常數：`DIAG`、`ACCENTS`、`Z`、`SCREEN`、`TRANSITIONS`、`_BY`、`FAMILIES`、`KEYS`

- `seg(a, t0, t1)` — a 在 [t0, t1] 之間對應到 [0, 1]（外面截斷）。
- `eio(t)` — 
- `eout(t)` — 
- `ein(t)` — 
- `back_out(t, s=1.70158)` — 
- `elastic_out(t)` — 
- `bounce_out(t)` — 
- `hash01(*k)` — 固定的偽隨機數 [0,1)：同樣的引數永遠得到同樣的值。
- `signed_area(pts)` — 
- `ccw(pts)` — 讓多邊形逆時針（面積為正）。
- `inradius(pts, per_edge=24)` — 原點到多邊形邊界的最短距離（取樣）：形狀要放大幾倍才蓋滿畫面。
- `regular(k, r=1.0, rot=PI / 2)` — 
- `star(k=5, r=1.0, ratio=0.45, rot=PI / 2)` — 
- `heart(n=72)` — 
- `circle_pts(r=1.0, n=72, c=(0, 0))` — 
- `unit_shape(pts)` — 縮放到內切半徑 = 1、逆時針。
- `clip_half(poly, n, k)` — Sutherland–Hodgman：留下 dot(p, n) <= k 的部分。
- `set_poly(vm, pts, holes=())` — 把 vm 的形狀設成多邊形 pts（可加洞；洞會自動改成順時針）。點太少就藏起來。
- `shape(pts=None, color='#000000', opacity=1.0, stroke=None, width=0.0)` — 
- `rect_pts(x0, y0, x1, y1)` — 
- `rot_rect(c, length, thick, ang)` — 
- `rotate_pts(P, c, ang)` — 
- `aff(P, c, s=1.0, ang=0.0, d=(0, 0, 0), sx=1.0, sy=1.0)` — 以 c 為中心：先 sx、sy、s 縮放，再轉 ang，再平移 d。P 是 (N,3) 陣列。
- **class `Snap`** — 記下 mob 每個有點的子物件的原始點與不透明度；map / each 從原始值重算，fade 用乘法。
  - `.map(f)` — 
  - `.each(f)` — 
  - `.reset()` — 
  - `.fade(k)` — 
  - `.order(key='x')` — 碎片的排序值（0–1）：x 由左到右、y 由下到上、r 由中心往外。
- **class `_Run`** — 
  - `.a(i)` — 
  - `.play(fn, rt=None)` — 
  - `.add_fx(*mobs, fixed=True)` — 
  - `.rm_fx(*mobs)` — 
  - `.swap()` — 
  - `.both()` — 
  - `.done()` — 
- `find(how)` — 編號（1–100）或名稱 → (編號, 名稱, 中文, 類別, 函數, 預設秒數)。
- `pick(seed=None, family=None, exclude=())` — 隨機抽一種（可限定類別，例如 family="光圈"）。
- `play_transition(scene, old, new, how='crossfade', run_time=None, color=None, accents=None, seed=0, family=None)` — 播一個轉場：old（可為 None）→ new。回傳用到的轉場名稱。
- **class `TransitionMixin`** — 場景混入：self.go(new, how) 會從「目前畫面」轉到 new，並記住 new 是目前畫面。
  - `.go(new, how='random', **kw)` — 
  - `.set_current(mob)` — 
- `catalogue()` — [(編號, 名稱, 中文, 類別, 預設秒數)]。
- `check()` — 

## `combkit.draw.tree_art`

tree_art.py —— Butcher 樹林（treeart）的畫法：有根樹（根在下）、巢狀圓、方法 × 樹的拼布、穩定區域與階星的點陣；純色底、無光暈。

- `tree_size(t, unit)` — 
- `tree_mob(t, c, unit, color, width=2.0, dot=0.03, root_dot=None)` — 
- `circles_mob(t, c, r, cols, width=2.0, depth=0)` — 
- **class `TreePlate`** — 

## `combkit.draw.vhs_fx`

vhs_fx —— VHS 錄影帶／analog horror 的外觀（ManimGL 1.7.2）。從 walk017 LecNew「離格通知」影片（analog_rw）整理出來。

常數：`VHSBLUE`、`OSDBOX`、`VHSRED`、`VHSWHITE`、`VHSCYAN`、`OSD_FONT`、`CJK_FONT`、`BARS`、`SR`、`CACHE`、`_VARIANT`、`MORSE`

- `noise_gif(n_dash: int=70, frames: int=12, band: tuple | None=None, seed: int=5)` — 白色雜訊短線（透明底，480×270，frames 張循環）。band=(y0, y1)（0–1，從上算）時另加追蹤帶與紅線。
- `tone_wav(seconds: float=3.0, freq: float=1000.0)` — 測試音（彩條用），頭尾 20 ms 淡入淡出。
- `static_wav(seconds: float=0.5, seed: int=3)` — 靜電聲：白雜訊＋隨機斷續，頭尾淡入淡出。
- `radio_voice(src: str, out: str | None=None)` — 任何旁白 wav → 舊電視／收音機聲（300–3400 Hz 帶通、壓縮、軟削波）。out 預設是 src 旁邊的 <名>_radio.wav。
- `vtxt(s: str, size: float=30, color=VHSWHITE, font: str | None=None, bold: bool=False)` — 
- `ghost(s: str, size: float=34, color=VHSWHITE, font: str | None=None)` — 疊影字：三層暗藍殘影往右下、一層紅色錯位、主字在最上（最後一個子物件是主字）。
- `osd(s: str, size: float=30)` — OSD 方框字：每個字一個深藍方框；| 分段（段與段之間空一格）。
- `osd_number(n: int, digits: int, size: float=40, prefix: str='第', suffix: str='步')` — OSD 方框數字，例如 osd_number(1000, 6) → 「第 001000 步」。prefix／suffix 給空字串就不加。
- `count_osd(scene: Scene, mob: VGroup, n0: int, n1: int, digits: int, run_time: float=2.0, size: float=40, prefix: str='第', suffix: str='步')` — OSD 計數器：mob（osd_number 做的）從 n0 跳到 n1，速度照 Motion Prompt #007 的 1 − (1 − t)^4。
- `next_variant()` — 下一個花紋變體。VHSScene 每一幕從自己的編號起算，所以不同幕不重複、同一幕重新渲染結果相同。
- `angel_sprite(height: float=6.0, variant: int | None=None, angle: float=0.0, frames: int=72)` — 莫比烏斯天使（combkit.mobius_angel）的 StackSprite。variant=None：每次換一個花紋變體（細節微妙不同）；
- `vhs_photo(path, height: float=8.0, fade: float=0.78, blue: float=0.14, shift_px: int=4, keep_alpha: bool=False)` — 照片 → VHS 版本：彩度乘 fade、和 VHS 藍混 blue、紅色通道往右錯 shift_px 像素。快取在 cache/vhs/ph_*.png。
- `img_point(px: float, py: float, W: int, H: int, height: float=8.0, center=ORIGIN)` — 原圖（W×H 像素）的像素座標 → 畫面座標；圖放在 center、高 height（和 vhs_photo 相同的放法）。
- `morse_seconds(word: str, unit: float=0.09, lead: float=0.35)` — morse_wav 打完 word 需要的秒數（點 1 單位、劃 3 單位、符號間 1、字母間 3、字間 7）。
- `morse_wav(word: str, seconds: float | None=None, unit: float=0.09, freq: float=1000.0)` — 測試音（freq Hz）打出 word 的摩斯電碼；seconds 不足時自動加長，多的補靜音。
- `decode_morse(wav: str, unit: float=0.09)` — 把 morse_wav 的聲音解回字（給檢查用）。
- `write_clock_json(path, scenes, video_dir, start: int=150, upto: str | None=None)` — scenes 依序播放；每一幕的起始時間碼 = start + 前面各幕影片（video_dir/<幕>.mp4，用 ffprobe 量）的長度。
- **class `VHSScene`** — VHS 錄影帶外觀的場景。子類別照常寫 construct()。
  - `.setup()` — 
  - `.clock_text(sec: int)` — 
  - `.set_noise(n_dash: int)` — 換雜訊密度（故障段落加大，例如 320、1400）。
  - `.tracking(on: bool=True, y=(0.72, 0.8), dashes: int=260)` — 追蹤帶（雜訊帶＋紅線，y 是從上算的比例）；on=False 拿掉。
  - `.roll(n: int=6, amp: float=0.35)` — 訊號不穩：整個畫面上下跳 n 格（OSD 疊層固定不動）。
  - `.intrude(mob=None, frames: int=2, height: float=11.0, at=ORIGIN)` — 訊號入侵：mob（預設是莫比烏斯天使，每次花紋微妙不同）閃現 frames 格（30 fps），配靜電。
  - `.flash(mob, frames: int=2, gain: float=-8)` — mob 閃現 frames 格（30 fps）就消失，配一點靜電。潛意識畫面：逐格播放才看得清楚。
  - `.color_bars(hold: float=3.0, tone: bool=True, title: str='請稍候', source: str | None=None, morse: str | None=None)` — SMPTE 彩條（上 70% 七色、下 30% PLUGE），中間黑底白字；tone=True 加 1 kHz 測試音；
- `check()` — 不開視窗的檢查：雜訊 GIF 的格數與透明、追蹤帶的紅線、OSD 的字數、疊影字的層數、聲音檔長度、收音機濾波。

## `combkit.draw.walk_draw`

walk_draw.py —— 《Elements of the Random Walk》第 1 章的畫圖元件（ManimGL）。數學在 walk1d.py（先算、再畫）。

常數：`HEAD_COLOR`、`TAIL_COLOR`、`WALK_COLOR`、`BAR_COLOR`、`GAUSS_COLOR`、`EXACT_COLOR`、`WRONG_COLOR`、`RIGHT_COLOR`、`MUTED`

- `coin(face: str='H', radius: float=0.3)` — 
- `coin_row(coins: str, radius: float=0.3, buff: float=0.12)` — 
- `number_line(N: int, unit: float=0.5, label_every: int=2, font_size: float=22, color=MUTED, labels: bool=True)` — 
- `line_point(nl: VGroup, x: float)` — 數線 nl 上座標 x 的點（nl 可以移動）。
- `walker_dot(color=WALK_COLOR, radius: float=0.12)` — 
- `path_point(k: float, x: float, ux: float, uy: float, origin=ORIGIN)` — 
- `walk_axes(N: int, ymax: int, ux: float=0.5, uy: float=0.4, origin=ORIGIN, x_every: int | None=None, y_every: int | None=None, font_size: float=20, x_label: str='步數', y_label: str='位置', color=MUTED)` — 
- `walk_path(pos, ux: float=0.5, uy: float=0.4, origin=ORIGIN, color=WALK_COLOR, stroke_width: float=4, dots: bool=True, dot_radius: float=0.05)` — 
- `fan(pos_list, ux: float=0.05, uy: float=0.2, origin=ORIGIN, color=BLUE_B, stroke_width: float=1.0, opacity: float=0.35)` — 
- `sqrt_envelope(Nmax: int, ux: float, uy: float, origin=ORIGIN, c: float=1.0, color=GAUSS_COLOR, stroke_width: float=3, samples: int=120)` — 
- `bar_chart(values: dict, ux: float=0.4, uy: float=1.0, origin=ORIGIN, color=BAR_COLOR, width: float=0.8, fill_opacity: float=0.75, labels: bool=False, label_fmt=str, font_size: float=20, label_color=WHITE)` — 
- `bar_of(chart: VGroup, x)` — 
- `curve(fn, x0: float, x1: float, ux: float=0.4, uy: float=1.0, origin=ORIGIN, color=GAUSS_COLOR, stroke_width: float=3, samples: int=200, dashed: bool=False, num_dashes: int=40)` — 
- `plot_axes(x_range, y_range, width: float=6.0, height: float=3.5, x_ticks=(), y_ticks=(), x_tick_labels=None, y_tick_labels=None, font_size: float=20, color=MUTED, x_label: str | None=None, y_label: str | None=None)` — x_range=(a, b, step)。刻度數字用 Tex 字串（x_tick_labels 可給對應的 TeX，否則用 str(值)）。
- `pascal_triangle(rows, dx: float=0.32, dy: float=0.5, origin=ORIGIN, font_size: float=24, color=WHITE)` — 
- `pascal_entry(tri: VGroup, N: int, y: int)` — 
- `delta_grid(N: int, cell: float=0.55, origin=ORIGIN, diag_color=HEAD_COLOR, off_color=GREY_D)` — 
- `grid_cell(g: VGroup, j: int, k: int)` — 
- `tex_table(rows, col_widths, row_h: float=0.5, font_size: float=26, header_color=YELLOW, line_color=GREY_C)` — rows：list of list，元素是 TeX 字串或 Mobject（中文表頭用 zh(...)）。回傳 VGroup(格子們, 橫線)，左上角在 ORIGIN。
- `table_cell(t: VGroup, i: int, j: int, ncols: int)` — 
- `erratum_box(where: str, wrong_tex: str, right_tex: str, width: float=5.6, font_size: float=30)` — 
- `contour_circle(axes: Axes, r: float, color=TEAL, stroke_width: float=3)` — 
- `pole_marker(axes: Axes, z: complex, label_tex: str='', color=RED, font_size: float=26)` — 

## `combkit.draw.wedge_sum_draw`

wedge_sum_draw.py（由 wedge_sum 的 codes\utils\wedge_draw.py 同步）—— wedge_sum 的畫圖元件（ManimGL）。數學在 utils/wedge.py（W），這裡只畫。

- `pointed_circle(center=ORIGIN, radius=1.0, base_dir=RIGHT, color=A_C, width=4.0, dot_radius=0.08)` — 
- `petal_pts(center, ang, size, n=40, spread=0.55)` — 
- `rose(n, center=ORIGIN, size=0.9, colors=None, arrows=True, width=4.0, dot_radius=0.08)` — 
- `tree_point(w, center=ORIGIN, L=2.2, lam=0.44)` — 
- `cayley_tree(depth=4, center=ORIGIN, L=2.2, lam=0.44, width=3.0, dot_radius=0.0)` — 
- `lift_mob(word, center=ORIGIN, L=2.2, lam=0.44, color=HI_C, width=6.0)` — 
- **class `grid_mob`** — 
  - `.pos(v)` — 
- `color_tree(gm, tree, nontree, width=5.0)` — 
- `pinch_pts(t, center=ORIGIN, R=1.4, n=161)` — 
- `sphere2d(center=ORIGIN, R=1.4, t=0.0, color=A_C, eq_color=HI_C, width=4.0)` — 
- `earring(n_max=12, center=ORIGIN, scale=2.5, colors=None, width=3.0)` — 
- `matrix_tex(t4)` — 
- `torus_square(center=ORIGIN, side=2.4, width=5.0, labels=True)` — 

## `combkit.draw.weird_film`

weird_film.py —— 有旁白、音效與隨機背景的怪核教學影片基底（ManimGL）

常數：`VOICE_ON`、`EN_ON`、`SEC_PER_CHAR`、`MIX_PROPS`

- `tag(height, fps)` — 輸出檔名的尾巴：720p 30 fps 不加；其餘例如 _1080p、_720p6。
- `plain(key)` — 把 $...$ 拿掉。
- `speak_text(key)` — 字幕 → 要念的話：$...$ 轉成中文念法；轉不了就把數學式略過。回傳 (話, "auto" 或 "plain")。
- `load_subs(folder, pattern='*.json')` — 讀英文字幕 → {中文字幕（say 的各段接起來）: 英文}。folder 裡每個 json 是一串 {"zh": …, "en": …}（多的欄位不管），
- `look_rng(film_seed, cls_name, seg)` — rand_backdrop 的亂數：由影片的種子、類別名稱、第幾段決定，所以每次輸出抽到的都一樣。
- `pick_look(rng, pal='random', kind='random', last_pal=None, recent=(), pal_pool=('original',) + tuple(Wf.WEIRD_PALS), tpl_share=0.5)` — 抽這一段的樣子 → (調色盤, "template" 或 "mix", 模板或場景的名稱, 構圖的種子)。
- **class `FilmScene`** — 
  - `.setup()` — 
  - `.cue(kind, name, **kw)` — 
  - `.sfx(name, **kw)` — 
  - `.tear_down()` — 
  - `.make_caption(*parts, color=PAPER)` — 字幕；self.subs 裡查得到英文時，在下面加一行小字（黑底一起包住）。
  - `.say(*parts, wait=None, color=PAPER, speak=None)` — 
  - `.clear_say()` — 
  - `.set_backdrop(bg, cut=True)` — 把一張現成的圖（self.img 做的 ImageMobject）換成背景。
  - `.backdrop(*args, **kw)` — 
  - `.rand_backdrop(text=None, lines=None, seed=None, pal='random', kind='random', dark=0.0, cut=True)` — 隨機背景：調色盤與構圖都抽籤。
  - `.title(*args, **kw)` — 
  - `.pop(*mobs, **kw)` — 
  - `.play(*anims, **kw)` — 
  - `.cutaway(*mobs)` — 
  - `.clear_stage(keep=(), glitch=0)` — 
  - `.glitch(frames=4)` — 
  - `.flash_text(text, frames=5, **kw)` — 
  - `.card(*rows, title=None, buff=0.22, align=LEFT, pad=0.3, fill=PAPER)` — 幾列（Mobject，或字串＝一行中文）由上往下排在一張白紙上；title 給了就改用 Windows 95 視窗。.rows 是各列。
  - `.reveal(card, says=(), gap=0.5, **kw)` — 先出紙，再一列一列出內容。says[i] 是第 i 列出現時的字幕（字串、tuple＝幾段、dict＝say 的參數，None＝不說）。
  - `.table(rows, col_buff=0.45, row_buff=0.2, align=None)` — rows：二維的 Mobject。每一欄照自己最寬的那格對齊（align[j]＝LEFT／RIGHT／ORIGIN）。回傳 VGroup（.cells[i][j]）。
  - `.plot(xr, yr, size=(6.0, 4.0), pos=ORIGIN, xs=(), ys=(), title=None, tick=22, fmt='{:g}', margin=(0.7, 0.4, 0.3, 0.55))` — 一張放在 Windows 95 視窗（給 title）或白紙（title=None）上的圖：左軸與下軸交在 (xr[0], yr[0])。
  - `.area(ax, x, y, color=PBLUE, opacity=0.3, base=None)` — 曲線底下的面積（填色，沒有邊線）；base＝底線的高度（預設是 y 軸的下端）。
  - `.curve(ax, x, y, color=INK, width=3.0)` — 資料點連成的折線（一個 VMobject）。
  - `.hist(ax, mids, h, color=PBLUE, opacity=0.45, width=1.5)` — 直方圖：一個填色的階梯形（mids 是每格的中點、等寬）。
  - `.dots(ax, x, y, r=0.05, color=PRED)` — 
  - `.vline(ax, x, color=PRED, width=3.0, dash=0.1)` — 
- `check()` — 

## `combkit.draw.weird_fx`

combkit.draw.weird_fx —— 怪核（weirdcore）／夢核風的模板：空中的眼睛、棋盤地板、紅門、長眼睛的蘑菇、通往天空的樓梯、

常數：`ROLE_ANCHORS`、`GREY_ROLES`、`HUE_ROLES`、`ART_PAL_MODULES`、`_M1`、`_M2`、`_ANCHOR_LAB`、`WEIRD_PALS`、`_PAL`、`IRISES`、`LAYOUTS`、`TEMPLATES`、`PAINT_COLORS`、`PAINT_FONTS`、`WEIRD_TEXTS`、`WEIRD_MUSIC_PROMPTS`、`LOOKS`、`SCENES`、`PROPS`

- `lab(h)` — 色碼 → OKLab (L, a, b)。L 是明度（0 黑、1 白），(a, b) 的長度是彩度、角度是色相。
- `unlab(v)` — OKLab → 色碼。超出 sRGB 的顏色：明度與色相不動，彩度縮到剛好裝得下。
- `mix_hex(h1, h2, t)` — 兩個色碼在 OKLab 裡混（t = 0 是 h1，1 是 h2）。
- `role_of(h)` — 這個色碼在原來的怪核配色裡算哪個角色：HUE_ROLES 之一，或 "grey"（彩度很低的：黑、灰、白、米白）。
- **class `WeirdPal`** — 解析好的調色盤：角色 → 色碼（只放有換的角色；沒放的角色照原色）。.name 是名稱（也當快取的鍵）。
  - `.col(h, role=None)` — 原配色的色碼 h → 這個調色盤裡的色碼。role 明講角色（None：用 role_of 判斷）。
- `pal_from_colors(colors, bg=None, ink=None, name=None)` — 隨便一組顏色 → 完整的怪核調色盤（每個角色都有顏色）。colors：色碼的串列（至少一個）。
- `as_pal(p)` — 各種寫法 → WeirdPal（None → None，表示「不換」）：
- `set_palette(p)` — 把目前的調色盤設成 p（寫法見 as_pal；None 或 "original"＝原色）。回傳之前的那一個。
- `use_palette(p)` — with use_palette("night"): ... —— 這段程式裡畫的東西都用這個調色盤。p＝None：不換（外面是什麼就是什麼）。
- `current_palette()` — 
- `pcol(h, role=None, pal=None)` — 原配色的色碼 → 目前調色盤（或指定的 pal）裡的色碼。沒有調色盤時原樣回傳。
- `rgb(h, role=None)` — 色碼 →（經過目前的調色盤）→ RGB 陣列（0..255）。這個模組裡所有顏色都走這裡。
- `palette_card(pal, w=1200, h=150)` — 一張色票：這個調色盤每個角色的顏色（由左到右照 ROLE_ANCHORS 的順序；沒換的角色顯示原色）。
- `fbm(shape, rng, octaves=5, base=(4, 4))` — 分形雜訊（0..1）：幾層隨機格點各放大到 shape 再相加，每層頻率加倍、振幅減半。base＝第一層的格數（列, 行）。
- `sky(size, top='#2F6FD0', bottom='#A8CCF0', cover=0.42, cloud='#FFFFFF', seed=0, base=3, soft=0.1)` — 天空：上下漸層＋雜訊做的雲。cover＝雲佔的比例（0 沒有雲）。
- `floor_uv(size, horizon=0.5, cam_h=1.0, f=1.0, vanish=0.5)` — 地平面的透視座標。相機高 cam_h、焦距 f（畫面高的倍數）、地平線在畫面高的 horizon 處、消失點的 x 在畫面寬的 vanish 處。
- `grass_tex(n=512, seed=0, dark='#2A7A1C', light='#86CF3C')` — 草地花紋（n×n×3）。
- `concrete_tex(n=512, seed=0, grey=150.0)` — 
- `plane_tex(size, tex, horizon=0.5, scale=0.5, cam_h=1.0, f=1.0, vanish=0.5, fade=None, fade_z=20.0)` — 把花紋鋪在地平面上（地平線以上透明）。fade＝遠處慢慢變成的顏色（None 就不變）。
- `checker_floor(size, horizon=0.5, tile=0.6, c1='#F4F4F4', c2='#0A0A0A', cam_h=1.0, f=1.0, vanish=0.5, fade=None, fade_z=20.0)` — 棋盤地板（地平線以上透明）。tile＝一格的邊長（相機高是 cam_h）。遠處一個像素超過半格時往兩色的平均混，不會閃。
- `path_layer(size, horizon=0.52, x_far=0.36, x_near=0.25, width=0.42, wiggle=0.1, seed=0, c1='#7E5C3C', c2='#B8956A')` — 彎彎的泥土路：從地平線上的 x_far 走到畫面底的 x_near（畫面寬的倍數），越近越寬，邊緣不整齊。
- `render_boxes(size, boxes, f=1.0, centre=(0.5, 0.5), light=(-0.4, 0.8, -0.45), ambient=0.5, ss=2)` — 一堆長方體的透視圖（透明底）。相機在原點、看 +z、y 向上；畫面座標 X = cx + f·H·x/z、Y = cy − f·H·y/z。
- `stairs_boxes(n=30, start=(0.9, -1.25, 3.0), width=2.0, run=0.62, rise=0.2, yaw0=0.0, turn=-0.05, color='#D8D8D8')` — 往上走、慢慢轉彎的樓梯：n 階，每階是一塊板子。turn＝每階轉幾弧度（負的往左彎）。
- `chair_boxes(origin=(0.0, 0.0, 6.0), yaw=0.5, scale=1.0, wood='#A8672E')` — 一張木椅（椅腳底部的中心在 origin）。
- `tunnel_hit(dx, dy, oy=0.0, a=1.0, c=0.6)` — 拱形水道（兩面牆 x = ±a，牆高到 y = c，上面是半徑 a 的半圓拱）被視線 (dx, dy, 1) 打到的地方；視線從 (0, oy, 0) 出發。
- `tunnel(size, f=0.85, vanish=(0.5, 0.56), a=1.0, c=0.55, water=0.75, tile=0.16, rib=2.6, z_end=17.0, seed=0, palette=('#F4B6D6', '#F7C3DC', '#F3E3A8', '#B9D7E8', '#3F5F8F', '#05070C'), water_tint='#63C9B0', ripple=0.006)` — 貼磁磚的拱形水道，往遠處一段一段變色，底下是水（水面在相機下方 water 處，會倒映）。回傳 RGB 陣列的圖（RGBA）。
- `corridor(size, f=0.85, vanish=(0.62, 0.46), left=1.5, right=0.75, floor=1.0, ceil=1.05, z_end=16.0, bay=3.2, seed=0, sky_top='#6F9FD6', sky_bottom='#F7C9A2', fog='#E9E2D6')` — 水泥走廊：左牆整排開窗（每隔 bay 一根柱子），看得到傍晚的天空和雲海；地上長草。回傳 RGBA 圖。
- `eye(d=400, iris='#5B8FB0', look=(0.0, 0.0), lid=1.0, seed=0, pupil=0.42)` — 一隻眼睛（透明底，寬 d、高 0.62·d）：杏仁形的眼白、有放射紋的虹膜、瞳孔、亮點。
- `house(w=600, color='#EC6FA6', trim='#F3F1EA', dark='#0A0A0A')` — 粉紅色的小木屋（透明底，寬 w、高約 1.02·w）：三角屋頂、扇貝邊、一扇門、兩扇黑窗、閣樓小窗。
- `door(h=400, color='#C8141E', swing=0.0, inside=None, frame='#7A0C12')` — 一扇門（透明底）。swing = 0：關著，寬 0.46·h；swing > 0（到 1）：開著，門板往左甩開，門框裡是 inside（PIL 圖；None 是全黑）。
- `mushroom(d=500, cap='#D8402E', n_eyes=6, seed=0, iris='#1A1410')` — 長眼睛的紅蘑菇（透明底，寬 d、高 1.3·d）：白色的柄、打了光的圓傘、白色碎點、傘上 n_eyes 隻眼睛。
- `figure_star(h=600, cloak='#0B0B0D', head='#F4F4F4', seed=0)` — 披黑斗篷的人，頭是一顆白色的尖星，中間一隻小眼睛（透明底，寬 0.62·h）。
- `tv_figure(h=800, seed=0, tv='#F3A6C4', iris='#6F7F3A')` — 電視頭的小孩（透明底，寬 0.5·h）：粉紅色映像管電視（雜訊畫面裡一隻眼睛）、蝴蝶結、開襟毛衣、裙子、襪套。
- `flower_eye(d=300, petal='#E0607A', n=13, seed=0, iris='#4A5A2C', stem=1.1)` — 花心是眼睛的花（透明底，寬 d、高 (1+stem)·d）。
- `rainbow(size, centre=(0.18, 1.15), radius=0.95, width=0.13, alpha=0.5)` — 一道彩虹（透明底的整層）。centre、radius、width 都以畫面高為單位（centre 的 x 以畫面寬為單位）。
- `mist(size, seed=0, band=(0.72, 1.0), color='#D9D2C2', strength=0.85)` — 一團一團的霧（透明底的整層），集中在畫面高的 band 範圍裡。
- `ghost_text(text, size=90, font_name='hei', color='#D0242B', n=3, dx=-0.05, dy=0.1, fade=0.55, sx=1.0, sy=1.0)` — 重影字：本尊加 n 個往 (dx, dy)·size 方向錯開的殘影，一個比一個淡。
- `grain_layer(size, amount=0.16, seed=0, cell=1)` — 雜訊層（透明底的整層）：每個點隨機偏白或偏黑，透明度平均約 0.8·amount。cell＝雜訊顆粒的邊長（像素）。
- `pillarbox(size, bar=0.05, color='#000000')` — 左右兩條黑邊（各佔畫面寬的 bar）。
- `degrade(img, scale=0.5, quality=28, blur=0.0)` — 弄髒：縮小到 scale 倍、用低品質 JPEG 壓一次、再放大回原來的大小。
- `fresh_seed()` — 一個新的 seed（模板的 seed=None 時用；記在 k.meta["seed"]，傳回去就能重現那一張）。
- `scatter(rng, n, box=(0.05, 0.05, 0.95, 0.5), r=(0.05, 0.12), aspect=1.0, gap=1.0, avoid=(), tries=60, power=1.0)` — 在 box＝(x0, y0, x1, y1)（畫面比例座標）裡隨機擺 n 個圓，盡量不重疊。回傳 [(cx, cy, r), ...]（照擺的順序）。
- `tpl_watchers(size=(1440, 1440), seed=1, n_eyes=None, text=None, horizon=0.53, pal=None, layout='random')` — 藍天、草地、一條彎路、粉紅色小屋；天上飄著大大小小的眼睛。text：畫面下方的一行紅色重影字（None 不放）。
- `tpl_corridor(size=(960, 1440), seed=2, text=None, pal=None, layout='random', n_figures=None)` — 水泥走廊，左邊整排開窗看得到傍晚的雲海，地上長草；走廊裡站著披黑斗篷、星星頭的人，腳邊有霧。
- `tpl_mushroom(lines=('沒有東西收斂', '醒醒', '全部都是反例', '你不是良定義的'), size=(1440, 1440), seed=3, rows=None, horizon=0.56, pal=None, layout='random')` — 黑底、棋盤地板通到遠處一扇紅門，兩邊各一排長眼睛的紅蘑菇；幾行紅色重影字。
- `tpl_dream(size=(1620, 1080), seed=4, text=None, horizon=0.6, pal=None, layout='random', n_eyes=None, n_flowers=None)` — 粉紫色的天空、彩虹、雲裡淡淡的眼睛；草地上一條小路，站著電視頭的小孩；旁邊飄著一扇開著的紅門（門裡是棋盤地），前景幾朵眼睛花。
- `tpl_stairs(text='要不要吃塊餅乾？ :)', size=(1440, 1080), seed=5, horizon=0.67, pal=None, layout='random', n_chairs=None)` — 藍天白雲、一片平平的草地；天上飄著木椅，一道樓梯彎彎地通到天上；一行紅色襯線字；雜訊很重，左右有黑邊。
- `tpl_pool(lines=('我們會再見面的', '在某個可積的日子……'), size=(1200, 1440), seed=6, pal=None, layout='random')` — 粉紅色磁磚的拱形水道，一段一段往深處變黃、變藍、變黑，底下的水倒映著牆；下方幾行打字機似的字。
- `lowres(img, factor=0.3, mode='blur', colors=0)` — 低解析度：縮到 factor 倍再放大回原來的大小。
- `rough_pad(fringe)` — rough_cutout 在四周多留的邊（像素）。
- `rough_cutout(img, seed=0, fringe=4, fringe_color='#FFFFFF', jag=0.6, pixel=1.0, chop=0)` — 粗糙的去背：像用套索隨手圈出來的。回傳的圖四周比原圖多 rough_pad(fringe) 像素，透明度只有 0 和 255（沒有柔邊）。
- `paint_font(text, rng=None)` — 替這段字挑一個「系統預設字型」：有中文就從 PAINT_FONTS["cjk"] 挑，否則從 "latin" 挑；只挑這台電腦有的。
- `paint_text(text, size=60, font_name=None, color='#FF0000', box=None, sx=1.0, sy=1.0, aa=False, seed=None)` — 小畫家的字：系統預設字型、純色、沒有反鋸齒（aa=False），拉長壓扁用最近點（字的邊緣變成階梯）。
- `scribble(d=300, kind='circle', color='#FF0000', width=None, seed=0)` — 用滑鼠隨手畫的記號（d×d，沒有反鋸齒）。kind："circle" 沒對準的圈、"arrow" 箭頭、"cross" 叉、"line" 抖抖的底線。
- `pick_text(rng, kind=None)` — 從 WEIRD_TEXTS 抽一句。kind＝分類名稱（None：隨機分類）。
- `apply_look(img, look='jpeg', seed=0)` — 整張圖最後的「髒法」（回傳 RGB 圖）：
- `roughen(k, seed=0, bg_res=0.35, rough=0.6, skip=('grain', 'bars', 'floor', 'path', 'rainbow', 'mist', 'stairs'), pal=None)` — 把一張現成的 Kitsch（例如六個模板）套上怪核的美術風格：背景變低解析度、每個物件變成粗糙的去背。回傳新的 Kitsch。
- `place_ground(meta, size, lat=0.5, depth=0.0)` — 物件站在地上的位置。lat：左右（0..1）；depth：遠近（0 最近，1 到地平線）。回傳 (中心 x, 腳底 y, 大小倍數)，x、y 是畫面寬高的倍數。
- `chair(h=300, yaw=0.55, wood='#A8672E')` — 一張木椅（透明底，高 h）。
- `window(h=300, seed=0, frame='#F3F1EA', top='#0A1030', bottom='#30407A')` — 飄在空中的一扇窗（透明底，寬 0.8·h）：白窗框、十字窗格，窗裡是另一個時間的天空。
- `exit_sign(h=120, text='出口')` — 綠底白字的出口燈（透明底，高 h）。
- `tv(h=240, seed=0)` — 只有電視（tv_figure 的頭；透明底，高約 h）。
- `compose(scene='meadow', props=(('eye', 5), ('house', 1)), text=None, size=(1440, 1080), seed=0, bg_res=0.35, rough=0.6, stairs=False, marks=0, grain=0.12, pal=None)` — 混搭：一個場景＋任意幾種物件＋幾行字，照怪核的美術風格拼起來。回傳 Kitsch（.meta 裡有場景資料與每個物件放在哪）。
- `mix(seed=0, size=(1440, 1080), pal=None)` — 隨機混搭一張：場景、兩三種物件、一到三句話都由 seed 決定。回傳 Kitsch；配方在 .meta["recipe"]（可以直接丟回 compose）。
- `check()` — 

## `combkit.draw.weird_lesson`

weird_lesson.py —— 怪核（weirdcore）風格的教學影片基底（ManimGL）

常數：`U`、`LESSON_FONT`

- `px(x, y)` — 
- `family_tree(par, width=6.0, height=3.5, r=0.13, radial=False, fill=PAPER, stroke=INK, stroke_width=3)` — par[g][i] ＝ 第 g 代第 i 個人的父親在第 g−1 代的編號（par[0] = [-1]）。照「子孫多的佔比較寬」排版。
- **class `GifPlayer`** — 視窗裡的 GIF：.frames（ImageMobject）、.durations（秒）、.window。用 WeirdLesson.play_gif 播。
  - `.show(i)` — 
- **class `WeirdLesson`** — 
  - `.setup()` — 
  - `.img(make, *key, height=None)` — make() → PIL 圖；照 key 存檔（已有就不重做）。回傳 ImageMobject，預設一個像素 ＝ U。
  - `.set_palette(pal)` — 換調色盤（寫法見 weird_fx.as_pal；None 或 "original" ＝ 原色）。之後做的背景、裝飾字、眼睛才用新的，已經在畫面上的不變。
  - `.c(color, role=None)` — 原配色的色碼 → 目前調色盤裡的色碼（給自己畫的向量圖用；沒有調色盤時原樣回傳）。
  - `.backdrop(scene='meadow', props=(), seed=0, text=None, dark=0.0, stairs=False, marks=0, cut=True, bg_res=0.3, rough=0.6)` — 
  - `.title(text, color=INK, box=PYELLOW, size=40, deg=-2.0)` — 
  - `.deco(text, x, y, size=44, color=PRED, blur=1.6, ghost=False, deg=0.0, box=None, opacity=0.9, sx=1.0, sy=1.0, add=True)` — 裝飾字：小畫家的字或重影字，預設糊一點。x、y 是畫面比例座標。
  - `.eye(x, y, h=0.9, iris=None, seed=0, look=(0.0, 0.0), add=True)` — 會眨眼的眼睛。h 是場景單位的高度。
  - `.eyes(n=None, seed=0, box=(0.05, 0.08, 0.95, 0.55), h=(0.35, 1.1), avoid=(), add=True)` — 隨機擺幾隻會眨眼的眼睛：數量、大小、位置、虹膜、看的方向都由 seed 決定（同一個 seed 每次相同）。
  - `.person(h=0.9, seed=0)` — 
  - `.tex(s, size=44, color=INK, t2c=None)` — 
  - `.text(s, size=30, color=INK, font=None, **kw)` — 
  - `.line(*parts, size=30, color=INK, buff=0.12, t2c=None)` — 中文與公式排成一行：'$' 開頭的是 LaTeX。
  - `.paper(mob, pad=0.28, fill=PAPER, stroke=INK, stroke_width=3, shadow=0.09)` — 把 mob 放在一張白紙上（紙跟著 mob 的位置與大小）。回傳 VGroup(影子, 紙, mob)，.body ＝ mob。
  - `.formula(s, size=46, color=INK, t2c=None, pad=0.28, fill=PAPER)` — 
  - `.win95(mob=None, title='untitled', size=None, pad=0.18, bar=0.34)` — Windows 95 視窗。給 mob 就包住它；給 size=(寬, 高) 就是空的視窗（.inner 是白色區域）。
  - `.axes(x_range, y_range, width=5.0, height=4.0, stroke_width=2.5, tip=False)` — 
  - `.ticks(ax, xs=(), ys=(), size=22, fmt='{:g}')` — 
  - `.make_caption(*parts, color=PAPER)` — 
  - `.say(*parts, wait=None, color=PAPER)` — 底部字幕（黑底白字，硬切換）。wait=None：照字數自動停（0.9 + 0.16 秒 × 字數，最多 6 秒）；wait=0 不停。
  - `.clear_say()` — 
  - `.pop(*mobs, run_time=0.3, lag=0.0)` — 快速出現（稍微縮一下）。lag > 0 時一個接一個。
  - `.cutaway(*mobs)` — 
  - `.clear_stage(keep=(), glitch=0)` — 硬切：背景、雜訊、標題和 keep 以外的東西全部拿掉（字幕也拿掉）。
  - `.glitch(frames=4)` — 
  - `.flash_text(text, frames=5, color=PRED, size=110)` — 幾格黑底大字（一閃而過的訊息）。
  - `.gif(path, height=3.6, title=None, step=1)` — 把一支 GIF 放進 Windows 95 視窗。step > 1 時每 step 格取一格（省記憶體）。回傳 GifPlayer（還沒 add）。
  - `.play_gif(player, speed=1.0, hold=1.0, loops=1, start=0, end=None, min_dt=1 / 30)` — 一格一格播（每格照 GIF 自己的時間 ÷ speed）。播完停在最後一格 hold 秒。
- `check()` — 

## `combkit.draw.weird_sound`

weird_sound.py —— 怪核教學影片的聲音：旁白軌、音效、白雜訊、配樂、混音（不需要 ManimGL；要 ffmpeg／ffprobe）

常數：`SR`、`HISS`、`GAIN`、`MIN_GAP`、`XF`、`MUSIC_LUFS`、`DUCK`、`MORSE`、`MORSE_GAP`、`MORSE_LEVEL`、`_TEX`、`_SUP`

- `sfx(name, dur, rng)` — 回傳峰值 1 的單聲道音效（之後乘 GAIN）。
- `weird_voice(x, amount=0.6, seed=0)` — 把旁白弄得機械、怪一點；長度與峰值不變，字還聽得懂（amount＝0 原樣，1 最重）。
- `read_wav(path)` — wav → 44.1 kHz 單聲道 float32。
- `morse_units(text)` — 
- `morse(text, unit=0.07, freq=700.0)` — 把 text 打成摩斯密碼的聲音（峰值 1）。unit：一個點的秒數（1.2 ÷ 每分鐘字數）；freq：音高。按鍵的邊緣磨掉 5 毫秒，不會喀喀響。
- `morse_decode(x, unit=0.07)` — 把 morse() 的聲音解回字（檢查用；雜訊小的時候才解得出來）。
- `morse_plan(total, words, seed=0, gap=MORSE_GAP, level=MORSE_LEVEL, wpm=(13.0, 20.0), freq=(480.0, 960.0))` — 在 total 秒裡隨機排背景摩斯密碼 → [dict(t, word, unit, freq, level, dur)]（照時間排）。
- `wav_seconds(path)` — 
- `scene_tracks(cues, seconds, voice_dir, seed=0, weird=0.6, hiss=HISS)` — 
- **class `WavOut`** — 一段一段寫的單聲道 16 位元 wav。close() 回傳 (峰值 dBFS, 平均 dB)。
  - `.write(x)` — 
  - `.close()` — 
- `stamp(t)` — 
- `srt(lines)` — 
- `duration(p)` — 
- `make_music(path, music_dir, playlist, finale, total, loud=MUSIC_LUFS)` — 把 playlist 輪流接到夠長、交叉淡化 XF 秒，最後接 finale 並讓它在 total 秒結束。回傳 [(開始秒, 曲名)]。
- `frame_rate(p)` — 
- `scale_cues(cues, speed)` — 時刻表的每個時刻除以 speed（給加速播放用；音效自己的長度 dur 不變，旁白的 dur 跟著縮）。
- `make_film(files, out, music_dir, playlist, finale, voice_dir, names=None, weird=0.6, hiss=HISS, pitch=1.0, caption=None, log=print, morse_words=(), morse_seed=0, morse_gap=MORSE_GAP, morse_level=MORSE_LEVEL, speed=1.0, height=None, crf=20)` — files：每一幕的 mp4（旁邊要有同名的 .cues.json）。out：成品 mp4 的路徑。
- `plain_tex(s)` — 字幕裡的 TeX → 給 .srt 用的純文字：\ell → ℓ、\sqrt{\tau} → √τ、\frac{a}{b} → a/b、x^2 → x²；不認得的指令只拿掉反斜線。
- `check()` — 

## `combkit.draw.wigner_art`

wigner_art.py —— 角動量的織錦（wignerart）的畫法：有號的係數地圖（分階的雙色）、山脊線（後面的被前面的蓋住）；純色底、無光暈。

- `signed_rgb(M, scale, L, gamma, neg, pos, mid, bg)` — 
- **class `WignerPlate`** — 
  - `.signed(fr, name, M, scale, neg, pos, L=8, gamma=0.5, gap=0.0, mid=None)` — 

## `combkit.draw.young_art`

young_art.py —— Young 表的藝術桌布工具（來自 youngart：Fulton《Young Tableaux》全書 60 張 4K 桌布，codes/art/ykit.py）

常數：`PARTS`

- **class `YPlate`** — 與 art_kit.Plate 相同，只有右上角的標籤用 PARTS（章或附錄）。
  - `.caption()` — 
- `shape_of(T)` — 
- `cell_center(i, j, cs, origin)` — 
- `cell_squares(cells, cs=0.3, origin=(0, 0), colors=WHITE, opacity=0.85, stroke=None, sw=1.0, gap=0.08, stroke_opacity=0.9)` — 
- `tab_squares(T, cs=0.3, origin=(0, 0), cmap=None, vmax=None, vmin=1, **kw)` — 
- `outline_pts(lam, cs=0.3, origin=(0, 0))` — 
- `perm_pts(w, size=1.0, center=ORIGIN)` — 
- `rot3(P, yaw=0.6, pitch=0.35)` — 
- `proj(P, yaw=0.6, pitch=0.35, scale=1.0, center=ORIGIN)` — 
- `turn3d(items, view, angle=0.7, T=T_B)` — 動畫：items = [(物件, 3D 折線), …]（物件是用 proj 畫出的 path／glow 群組或點雲），view = (yaw, pitch, scale, center)；
