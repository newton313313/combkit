"""
combkit —— 組合數學＋ManimGL 的工具包（由 catalan930 專案整理出來，之後各計畫的共用程式都收進這裡）

    combkit.counting   卡塔蘭家族的列舉與對應（Dyck 路徑、二元樹、三角剖分、Raney、MIT 18.212 補充）（純 Python）
    combkit.tableaux   Young 表：插入、乘積、jeu de taquin、Schur 多項式、Knuth 等價、L(w,k)、R-S-K、矩陣球、LR 規則、對稱函數（純 Python）
    combkit.rep_data   對稱群表示的資料與計算（tabloid、polytabloid、表示矩陣、特徵標）（純 Python）
    combkit.raney      Raney (1960)：循環引理、字與樹的計數 L(n;a)、Lagrange 反演、整數序列的 Raney 引理（純 Python）
    combkit.raney_examples 例題產生器：均勻隨機的字／樹／不交叉分法、Markdown 例題集（純 Python）
    combkit.rmt_moments 隨機矩陣的動差：Wick 配對、GOE／GUE 精確值、1/N 展開、樹形閉路徑（純 Python）
    combkit.schubert   Fulton 第 9–10 章：Bruhat 序、Schubert 胞腔、Schubert 多項式、pipe dream（純 Python）
    combkit.fulton_appendix Fulton 附錄 A–B：evacuation、鑰匙、charge、−1 現象（純 Python）
    combkit.walk1d     一維隨機漫步（Rudnick & Gaspari 第 1 章）：走法數、二項分布、Stirling、高斯近似（純 Python）
    combkit.walk_gf    格子上的漫步與生成函數（第 2 章）：走法數、結構函數、布里淵區積分、Cauchy 步伐（純 Python）
    combkit.walk_rec   回家與維度（第 3 章）：回原點的生成函數、Watson 積分、逃脫機率（純 Python）
    combkit.walk_bc    邊界條件與穩定態（第 4 章）：鏡像走路人、吸收牆、存活機率、1/r 與 Berg–Purcell（純 Python）
    combkit.walk_var   漫步的變形（第 5 章）：持續漫步、電報方程、Laplace 變換（Python＋numpy／scipy.special）
    combkit.walk_shape 漫步的形狀（第 6 章）：迴轉半徑張量、Kramers 恆等式、非球度、1/d 展開、Fixman（Python＋numpy／scipy.integrate）
    combkit.walk_saw   路徑積分與自迴避（第 7 章）：二維自迴避漫步的精確列舉、1−f 展開、Dyson 方程、Flory（Python＋numpy／scipy）
    combkit.walk_scale 標度入門（第 8 章）：長尾巴步伐、標度塌縮、Fisher 指數、比值法、上臨界維度（Python＋numpy／scipy）
    combkit.walk_crit  臨界現象（第 9 章）：平均場與 Onsager、小 Ising 的列舉、臨界指數、Widom、Landau、n → 0（Python＋numpy／scipy）
    combkit.walk_cond  O(n) 模型的平均場與自旋波（第 10 章）：環面上的自迴避漫步、自旋波矩陣、牆邊的 tanh（Python＋numpy／scipy）
    combkit.walk_rg    標度、碎形與重整化（第 11 章）：Koch／Cantor 的維度、Gaussian 與 Ising 鏈的抽格、動量殼的流（Python＋numpy／scipy）
    combkit.walk_eps   重整化群的 ε 展開（第 12 章）：積掉自由度、連結叢集、O(n) 縮併、Wilson–Fisher 不動點、ν（Python＋numpy／scipy）
    combkit.young_extras youngart 桌布的計算：patience、滑動路徑、擠壓路徑、影子線、快速 R-S-K、pipe 水管（Python＋numpy）
    combkit.sym_mat    Harter《Principles of Symmetry, Dynamics, and Spectroscopy》第 1 章：分析器與 Axiom 4、么正性、換基底、
                       Hamilton–Cayley 投影算符與譜分解、最小方程、對易矩陣、散射與密度矩陣、耦合振子、預解式的圍道積分（Python＋numpy／scipy／sympy）
    combkit.sym_abel   Harter PSDS 第 2 章：Abel 對稱群、投影算符（最小方程＝特徵標）、耦合擺與單擺環、能帶與對稱破缺、奔馳波、
                       點群、C₁₂ 轉子與 Bloch 波、Kronig–Penney、兩能階、方井 S 矩陣與穿越矩陣（Python＋numpy／scipy／sympy）
    combkit.sym_nonabel Harter PSDS 第 3 章：有限群工具（類代數、冪等元、基本算子、不可約表示、特徵標表、正則表示、相關表）、
                       C3v／D4／D6／D_nh、Hamilton 轉（四元數）、彈簧質量的簡正模、D_n 轉子能帶、氨的振動（Python＋numpy／scipy／sympy）
    combkit.sym_oct    Harter PSDS 第 4 章：八面體群 O／Oh／Td／T／Th、四條子群鏈的不可約表示、相關表、誘導表示與 Frobenius 互反、
                       六點穿隧模型與外場、XF6 的簡正模與同位素位移、升降算子與簡併度（Python＋numpy／scipy／sympy）
    combkit.sym_rot    Harter PSDS 第 5 章：O3／O2 與 D∞h、Euler ↔ Darboux ↔ 四元數、生成元、任意 j 的 J 與 Wigner 𝒟^j（三種算法）、
                       Stern–Gerlach、量子轉子、球諧、O3↓Oh／D6 相關與助記輪、SF6 能階叢、射線表示、R4 與 U3（Python＋numpy／scipy／sympy）
    combkit.sym_prod   Harter PSDS 第 6 章：外積群與對角子群、投影法 Clebsch–Gordan 係數（書上的相位、各子群鏈）、irrep 三型、張量與彈性常數、
                       C3v 的場、參數定理與 Wigner–Eckart、Lorentz 振子與介電函數、XF6 紅外／Raman、泛音、E⊗e Jahn–Teller（Python＋numpy／scipy／sympy）
    combkit.sym_coup   Harter PSDS 第 7 章：R3 耦合係數（降算子、Racah、Schwinger 玻色子）、3j／6j、超精細與 (2p)²、張量算子與單位張量、R3 Wigner–Eckart 與晶體場、
                       剛體與八面體轉子的 RE 曲面與能階叢、旋量與 Stokes 向量、Lissajous 與局域模、H2+／H2、混成與 Hückel（Python＋numpy／scipy／sympy）
    combkit.sym_dyn    Harter PSDS 第 8 章：接觸轉換與作用量、拋射體的波前、相干態與 BCH、快照合成本徵函數、自相關與 EBK、A·p／E·r、譜函數與 TRK、
                       Rabi、Bloch–Siegert（Floquet）、Bloch 方程與穿衣態、Einstein A、Jaynes–Cummings 與 Mollow（Python＋numpy／scipy／sympy）
    combkit.harter_demos  Harter PSDS 全書（第 1–8 章）演示庫：每一小節至少一個演示函式（236 個），回傳數字、中文說明、雙重核對與 matplotlib 圖
    combkit.symosc     對稱群與耦合振盪子（symosc 專案）：D3 約化與拍、破缺到 C3（帶相位耦合、陀螺項、進動）／C2、Q8 的左右標籤與四元數型（Python＋numpy）
    combkit.ring_ovm   Sugiyama 2008 環形道路塞車（sugiyama_ring 專案）：含車長與反應延遲的 OVM、延遲微分方程的 RK4、線性根的延續、行進波診斷（Newell 關係）（Python＋numpy）
    combkit.ds_core、combkit.ds_ode、combkit.ds_planar、combkit.ds_species、combkit.ds_limit、combkit.ds_hamilton、combkit.ds_bifur、combkit.ds_chaos、combkit.ds_poincare、combkit.ds_lcbif、combkit.ds_hilbert、combkit.ds_delay、combkit.ds_maps  Lynch《Dynamical Systems with Applications using Python》（lynch_ds 專案）：全書共用的數值核心（RK4、solve_ivp、平衡點、Jacobian、分類、零斜線、e^{At}）、第 3 章平面系統（例 3.1–3.13、跡–行列式、標準型、SIR、兔子）與第 4 章物種交互作用（競爭、Lotka–Volterra 守恆量與週期、Holling–Tanner 極限環、宿主–寄生–掠食者）與第 5 章極限環（van der Pol、FitzHugh–Nagumo、回返映射、Dulac、指標、攝動）（Python＋numpy／scipy／sympy）；畫圖在 combkit.draw.ds_draw
    combkit.dde_core   時滯微分方程（milling_dde 第 D 章）：RK4＋Hermite、變動時滯、步進法精確解、Lambert W 特徵根、Freedman–Kuang、中立型、Hutchinson、SIRS／SI 的臨界時滯（Python＋numpy／scipy）
    combkit.milling_core 銑削顫振（milling_dde 第 M 章，Insperger 2002）：半離散化、時滯 Mathieu、比切削力、車削解析穩定瓣、非線性時域模擬、倍週期的 Hill 化簡（Python＋numpy／scipy）
    combkit.cs_core    古典 Chern–Simons 理論（freed_cs 專案，Freed 1992）：su(2) 與 level k 的內積、矩陣值微分形式（有限差分）、CS 密度、刺蝟映射度、路徑作用量 k(3t²−2t³)deg、T³ 與柱面上的作用量、和樂與 (4.21)、截斷函數、模空間維數 (3.9)(4.43)(4.44)、枕頭、矩映射恆等式、褲子、Fricke（Python＋numpy）；畫圖在 combkit.draw.cdraw
    combkit.tu_core    Tu《An Introduction to Manifolds》第 1、2 章（tu_manifolds 專案）：平坦函數 e^{-1/x}、光滑階梯與 bump、Lemma 1.4 的 g_i、方向導數、向量場、置換號誌、k-張量的 S、A 與楔積（定義式＝洗牌公式）、e^I 基底、ℝ³ 微分形式的 d 與 grad/curl/div、圓與球面的座標卡、立體投影、ℝPⁿ 標準圖冊（Python＋numpy／sympy）；畫圖在 combkit.draw.tdraw
    combkit.tu_ch3     Tu 第 3 章 The Tangent Space（tu_manifolds 專案）：微分、曲線、極座標轉移、det 的微分、秩、水平集、切叢轉移、bump（g、h、ρ、σ）、積分曲線與流、Lie 括號、流的交換子、推前（Python＋numpy／sympy）；畫圖在 combkit.draw.tdraw
    combkit.tu_ch4     Tu 第 4 章 Lie Groups and Lie Algebras（tu_manifolds 專案）：矩陣指數、部分和與範數、O(n) 的微分、環面上的直線、det 與跡、gl(n) 的括號、群交換子、叉積矩陣、sl(2)、Ad、SU(2) → SO(3)
    combkit.tu_ch5     Tu 第 5 章 Differential Forms（tu_manifolds 專案）：符號微分形式（wedge、d、ι、Lie 導數、拉回）、繞數與線積分、流與 pushback、單擺、d 與 L_X 的全域公式、徑向同倫算子
    combkit.tu_ch6     Tu 第 6 章 Integration（tu_manifolds 專案）：定向與換基、Möbius 帶、ℝPⁿ 的定向、內部／邊界分類、邊界定向的號、Riemann 上下和、圖上積分、單位分解、參數積分、Stokes 的小山、Möbius 邊界的繞數
    combkit.tu_ch7     Tu 第 7 章 De Rham Theory（tu_manifolds 專案）：週期與捲繞數、正合列與秩、單純 cochain 複形、圓的 Mayer–Vietoris 與鼓包形式、Euler 示性數、同倫與形變收縮、環面與曲面的 Betti 數、多邊形字、算子 K、Poincaré 算子
    combkit.tu_appx    Tu 附錄 A–E（tu_manifolds 專案）：小集合上的拓撲、緊緻與 Lebesgue 數、連通、壓縮迭代、隱函數、環帶窮竭與單位分解、商空間、四元數與 Sp(n)
    combkit.dg_core    Tu《Differential Geometry》第 1–2 章（tu_dg 專案）：曲線的 κ、τ、Frenet，曲面的基本形式、形狀算子、主曲率、K、H，懸鏈面↔螺旋面形變，Christoffel、截面曲率，餘標架解 ω 與 K
    combkit.sprite_dance  短片當舞者的合成器（harterart《萬花筒之舞》）：舞者的位置／大小／角度／色相／震動時間函數、仿射變換、濾色疊加、ffmpeg 輸出（numpy＋Pillow）
    combkit.catalan_forms  卡塔蘭物件的形狀資料（catart 平面藝術）：三角形形狀、Segner 分群、Narayana、不交叉分割、Tamari 格、Mondrian 矩形分割、平行四邊形多連方、分欄版面
    combkit.ring_numerals  同心環數字（ringnum）：編碼與解碼、π 兩種算法、Fibonacci、Catalan、字形排版
    combkit.tikz       用 Python 產生 TikZ 圖（純 Python）
    combkit.tikz_trees 平面樹的 TikZ 畫法（純 Python）
    combkit.draw.*     ManimGL 的畫圖元件（需要 ManimGL；sym_draw 是 Harter PSDS 的矩陣、分析器、彈簧鏈、單擺環、相量鐘、群表、Hamilton 球、氨分子、立方體、八面體振幅、能階圖、XF6、Euler 球、向量錐、機率長條、權圖、助記輪、兩粒子八面體、應變立方體、Smith 圖、墨西哥帽、自旋陀螺、耦合錐、RE 曲面、Poincaré 球、偏振橢圓、位能曲線、軌跡與波前、相空間相量、波包快照、曲柄球、穿衣能階梯；harter_art 是演示庫的萬花筒畫法：花窗、環狀色塊、能階曼陀羅）

匯入 combkit 本身不會載入 manim；只有 import combkit.draw 底下的模組才需要。
（1.27.0：這段說明之前存檔時被轉碼弄壞，已重寫。）
"""
__version__ = "1.76.0"
