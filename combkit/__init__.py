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
    combkit.galton_watson  Galton–Watson 分支過程：f_n 的精確係數（pgf_iter）、滅絕機率、平均與變異數、Poisson、臨界／次臨界幾何的封閉形式、Otter–Dwass、Borel、循環引理、gif_data（Sage 對照）
    combkit.threshold_sde  門檻擴散 dX＝(β_k0+β_k1X)dt+σ_kX^γdW 與近似最大概似 AMLE：模擬、平穩密度（κ 遞迴、σ²π 在門檻連續、各段質量）、固定門檻的閉式解 fit_fixed、門檻搜尋 search／search_fast、aic／bic／hqic、Euler 核、反射原理、平均首達時間 mfpt、Mehler 核（numpy＋scipy；Sage 對照 20 項）
    combkit.lattice_levy  整數晶格上的長程跳躍 P(ξ=n) ∝ |n|^(−1−α)：特徵函數、u_t、更新方程（FFT 求倒數）、首次回返、存活機率、回家機率 1 − 1/U(1)、Monte Carlo（numpy＋mpmath；Sage 對照）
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
    combkit.ds_core、combkit.ds_ode、combkit.ds_planar、combkit.ds_species、combkit.ds_limit、combkit.ds_hamilton、combkit.ds_bifur、combkit.ds_chaos、combkit.ds_poincare、combkit.ds_lcbif、combkit.ds_hilbert、combkit.ds_delay、combkit.ds_maps、combkit.ds_apps、combkit.ds_image、combkit.ds_control、combkit.ds_neural、combkit.ds_oscill  Lynch《Dynamical Systems with Applications using Python》（lynch_ds 專案）：全書共用的數值核心（RK4、solve_ivp、平衡點、Jacobian、分類、零斜線、e^{At}）、第 3 章平面系統（例 3.1–3.13、跡–行列式、標準型、SIR、兔子）與第 4 章物種交互作用（競爭、Lotka–Volterra 守恆量與週期、Holling–Tanner 極限環、宿主–寄生–掠食者）與第 5 章極限環（van der Pol、FitzHugh–Nagumo、回返映射、Dulac、指標、攝動）（Python＋numpy／scipy／sympy）；畫圖在 combkit.draw.ds_draw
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
    combkit.sprite_stack  sprite stacking 假 3D 像素圖（取自 danielwh2/sprite-stacking，MIT）：四視圖雕刻成切片、轉盤幀、GIF、HTML 檢視器、燈塔與荷蘭兔示範（numpy＋Pillow）；ManimGL 物件 StackSprite 在 combkit.draw.sprite_stack_draw
    combkit.draw.vhs_fx  VHS 錄影帶／analog horror 外觀（ManimGL）：VHSScene（藍底、掃描線、雜訊、PLAY、頻道、OSD 時間碼）、疊影字 ghost、OSD 方框字 osd／count_osd、追蹤帶、畫面跳動、訊號入侵（莫比烏斯天使，每次花紋微妙不同）、彩條＋測試音（可打摩斯電碼）、收音機聲 radio_voice、照片 VHS 化 vhs_photo／img_point、潛意識閃現 flash、多幕時間碼 write_clock_json
    combkit.draw.storm_fx  閃電＋發光眼睛的哏圖合成（numpy＋Pillow，不需要 ManimGL）：blur／screen／bloom、多層雜訊的雲、中點位移法的閃電 bolt、斜體大字遮罩、讀眼睛位置的 measure_grid、一張透明底人像 → 整張哏圖 storm_portrait（四組配色 LOOKS）
    combkit.draw.sprite_kit  現成圖片當角色（Pillow＋ManimGL＋ffmpeg）：rgba／cached／duotone／face_tile／dye／stack_layers、pic、每格重擺的 Sprite、一個 pose(t) 管全片的 TimelineScene、bounce、lagged、write_wav、deliver、verify（量成品檔）、frame_sheet
    combkit.draw.plate_mix  把現成圖片塞進數學物件（Pillow＋numpy＋ManimGL）：disc_face、mosaic、packed_discs、cells_image、glow_rgba、lineart_points、tone_grid、word_fill／word_outline／weight_portrait、pil_mob、braid_mob、ring_tracks、perm_layout、simplex（範例 ex211）
    combkit.draw.kitsch_fx  「糟糕設計」模板（numpy＋scipy＋Pillow；Kitsch.mobs() 進 ManimGL）：word／style（立體字、描邊、浮雕、發光）、halftone_bg／moire_bg／panel_bg、star／sphere／molecule／bubble／sparkle、star_border／lace_border／chain、Kitsch 與 tpl_star／tpl_lace／tpl_molecule／tpl_balls／tpl_rollcall（範例 ex212）
    combkit.draw.weird_fx   怪核（weirdcore）模板，全部程式畫（numpy＋scipy＋Pillow；用 kitsch_fx 的 Kitsch）：floor_uv／checker_floor／tunnel／corridor／render_boxes、eye／house／door／mushroom／figure_star／tv_figure／flower_eye、ghost_text／grain_layer／degrade、tpl_watchers／tpl_corridor／tpl_mushroom／tpl_dream／tpl_stairs／tpl_pool；美術風格 lowres／rough_cutout／paint_text／scribble／WEIRD_TEXTS／apply_look／roughen；混搭 SCENES × PROPS：compose、mix（範例 ex213）；調色盤 pal=／use_palette／WEIRD_PALS／pal_from_colors／as_pal（1.237.0，範例 ex216）；隨機擺放 layout="random"／seed=None／n_eyes=…、scatter（1.238.0，範例 ex217）
    combkit.draw.weird_lesson  怪核風格的教學影片基底（ManimGL）：WeirdLesson（backdrop／title／deco／eye、白紙 paper／formula、win95 視窗、say 字幕、gif 播放、glitch；palette 屬性換調色盤；eyes 隨機擺眼睛）、family_tree（範例 ex215）
    combkit.draw.weird_film  有旁白、音效與隨機背景的怪核教學影片基底（ManimGL）：FilmScene（rand_backdrop 抽調色盤與模板、say 合成旁白並照旁白的長度走、sfx、cues.json、card／reveal／table／curve／hist／dots／vline）、look_rng／pick_look
    combkit.draw.weird_sound  怪核教學影片的聲音（numpy＋scipy＋ffmpeg，不需要 ManimGL）：14 種合成音效 sfx、白雜訊、weird_voice（把旁白弄得機械）、make_music（曲目串接）、make_film（接片＋混音＋.srt＋章節表；沒有配樂也可以）；1.240.0：背景的隨機摩斯密碼 morse／morse_plan（make_film 的 morse_words）；FilmScene.subs＋load_subs＝字幕下面的小字英文
    combkit.draw.transitions  100 種轉場（ManimGL）：play_transition(scene, old, new, how)，how 是編號 1–100、名稱或 "random"；十類各十種（擦除、遮板、光圈、推移、縮放、翻轉、溶解、粒子、扭曲、故障）；TransitionMixin.go(new, how)、TRANSITIONS／find／pick／catalogue（範例 ex220，總覽圖 TRANSITIONS.png）
    combkit.weird_beamer  把任何 beamer 投影片變成怪核風格（純 Python＋LaTeX，不需要 ManimGL）：主題檔 data/weird_beamer/beamerthemeweirdcore.sty（每頁換調色盤、棋盤地板、眼睛、Win95 標題列、白紙方塊，全向量）、install、convert／convert_text（自動轉檔）、theme_options、demo、compile_tex
    combkit.draw.motion_fx  Motion Prompt 動態效果的 ManimGL 版（MIT）：Scramble（#129 解碼字）、CountUp（#007）、ImpactDrop（#024 落下＋鏡頭震動）、Pulse（#125 心跳）、Glitch／glitch_frames（#023）、LineDraw（#004）、Stagger（#002）、Blinds（#138）、boil（#136）；規格照原作
    combkit.mobius_angel  莫比烏斯天使：公式做的莫比烏斯帶（扭轉平均或集中在一處）、眼睛與金葉花紋、通用的曲面 → 體素 voxelize、正投影四視圖 ortho_views／view_sheet（numpy＋Pillow）；轉盤用 combkit.sprite_stack 或 StackSprite；variant=n 是花紋微妙不同的變體（形狀不變）
    combkit.catalan_forms  卡塔蘭物件的形狀資料（catart 平面藝術）：三角形形狀、Segner 分群、Narayana、不交叉分割、Tamari 格、Mondrian 矩形分割、平行四邊形多連方、分欄版面
    combkit.kin_resp      Tong《Kinetic Theory》第 4 章（tong_kinetic 專案）：回應函數與因果（極點、圍道）、Kramers–Kronig 與和則、吸收功率、量子 Kubo 譜表示、漲落–耗散（光鑷週期圖）、Drude、Green–Kubo（numpy、scipy）
    combkit.kin_stoch     Tong《Kinetic Theory》第 3 章（tong_kinetic 專案）：Langevin、OU 均方位移、Einstein 關係、白雜訊與 Wick、Edwards–Wilkinson、硬球重粒子；Fokker–Planck（有限體積）、Kramers 逃逸對 MFPT、Kramers 方程、FP／Schrödinger 頻譜、路徑積分前因子與 Jacobian、Itô／Stratonovich（numpy、scipy）
    combkit.kin_hydro     Tong《Kinetic Theory》第 2 章後半（tong_kinetic 專案）：Maxwell 動差、碰撞不變量、Euler 矩陣與聲速、鬆弛時間近似的 η κ、Chapman–Enskog 硬球、Prandtl 數四欄表、Navier–Stokes 模態與聲波衰減長度（numpy、scipy）
    combkit.kin_boltz     Tong《Kinetic Theory》第 2 章前半（tong_kinetic 專案）：Liouville 相流與面積（鞋帶＝Jacobian）、BBGKY 尺度、細節平衡、硬球散射截面、Broadwell 模型的 H、二維硬球的 H(t) 與 Loschmidt 反演、Kac 環（numpy、scipy）
    combkit.kin_bump      Tong《Kinetic Theory》第 1 章（tong_kinetic 專案）：Maxwell–Boltzmann 的平均、平均自由路徑（含 √2 與二維版）、鬆弛時間、隨機行走→高斯、輸運係數 η、κ、D、室溫氮氣主例、二維事件驅動硬球 HardDisks（週期邊界；對 Enskog 理論）、SageMath 對照的數字（numpy、scipy）
    combkit.draw.hachimen 吉祥物「八面君」：身體是排列多面體 Π₄（截角八面體），會轉身、眨眼、看東西、笑、張嘴、蹲下彈跳（全部是 ValueTracker）；對話泡泡
    combkit.draw.bunny    球形兔子（荷蘭兔花色，假 3D：11 顆橢球＋花紋函數＋地板倒影；呼吸、眨眼、轉頭、蹲下彈跳）與房間 Room；ears="bat" 換成蝙蝠耳朵
    combkit.draw.manta    會拍翅的魟魚（假 3D：斷面網格、拍翅波、背面剔除＋深度排序＋平面著色＋水霧）與水下背景 Seawater
    combkit.draw.bubble_droste  兩張圖互相塞進對方的對話氣泡、無限嵌套（德羅斯特效應）：靜止圖與無縫循環放大 GIF（numpy＋Pillow，不需要 manimgl）
    combkit.draw.punk_pal  6 種龐克美學（cyber、steam、atom、diesel、tao、bronze）的演示用調色盤、對比度自我測試、色票表
    combkit.draw.flag_pal  6 個亞洲國家國旗配色（日、韓、台、印、泰、蒙）做成的演示用調色盤（官方色＋調整＋輔助色）、對比度自我測試、色票表
    combkit.draw.bang_dream_pal  BanG Dream!（MyGO!!!!!、Ave Mujica）10 位角色便服與舞台服 20 個＋同樂團兩人便服混色 20 個調色盤（色碼取自使用者從立繪取的色）、對比度自我測試、色票表
    combkit.draw.swatch_pal  使用者給的 12 張配色卡（AWSMCOLOR、color-hex 式配色頁）與 18 張圖做成的 30 個調色盤，卡上色碼照用、圖是取樣、對比度自我測試、色票表
    combkit.draw.retro_slide  1980 年代教學錄影帶／字幕機幻燈片風格（寬字距等寬字、光暈、掃描線、暗角、透視格線片頭、打字機；ffmpeg 錄影帶後製），任何調色盤都能套
    combkit.draw.p2_pal   Portal 2 八張風格不同的代表地圖的調色盤（顏色取自 Valve 開發者 wiki 地圖截圖的像素統計）、對比度自我測試、色票表
    combkit.draw.bm_pal   黑山（Black Mesa）19 個主線章節的調色盤（顏色取自 Steam 指南裡各章地圖截圖的像素統計）、對比度自我測試、色票表
    combkit.draw.hk_pal   空洞騎士（Hollow Knight）19 個區域的調色盤（顏色取自 wiki 各區域地圖的像素統計；Godhome、White Palace 取自截圖）、對比度自我測試、色票表
    combkit.draw.rain_pal 雨世界（Rain World）區域地圖的 20 個調色盤（RAIN1 原作 10 區、RAIN2 原作 2 區＋Downpour 3 區＋Watcher 5 區）（顏色取自 wiki 各區域地圖的像素統計）、對比度自我測試、色票表、程序產生的區域地圖
    combkit.orbit_forms   多體舞蹈的平面藝術（orbitart）：平面 n 體積分（DOP853）、守恆量、8 字形編舞、Šuvakov–Dmitrašinović 週期三體軌道的 Newton 打靶修正、Lagrange 與 Euler 的中心構形與同形解、圓形限制三體問題（Lagrange 點、Jacobi 常數、Lyapunov 週期軌道族）、Kepler 軌道與速度圖、冪次力的玫瑰線、Pythagorean 三體問題、SageMath 對照的數字（numpy、scipy）
    combkit.amoe_forms    變形蟲與熱帶曲線的平面藝術（amoeart）：變形蟲與 coamoeba 的取樣（批次伴隨矩陣）、Ronkin 函數（Jensen 公式，含整張格點版）、Newton 多邊形與格點、正則細分與熱帶曲線（上凸包的對偶）、平衡條件、patchworking 與 Harnack 曲線、spine、熱帶穩定交點、SageMath 對照的數字（numpy、scipy）
    combkit.automa_forms  細胞自動機的平面藝術（automaart）：初等規則（256 條，邊界 0 或環狀）、Pascal mod p、Rule 110 的 ether 平移與粒子、Rule 184 的流量、生命遊戲（numpy 與集合兩種寫法、振盪器與太空船的週期、滑翔機槍、長命型）、多色 Langton 螞蟻與高速公路、Griffeath 的循環細胞自動機、SageMath 對照的數字（numpy）
    combkit.billi_forms   撞球軌跡的平面藝術（billiart）：多邊形撞球與展開法、Fagnano 軌道、橢圓撞球的焦散線與 Joachimsthal 不變量、Poncelet 多邊形（轉數 m/n 的 λ）、體育場撞球與 Birkhoff 映射、Lyapunov 指數（Benettin）、Lorentz 氣體、外撞球的週期、SageMath 對照的數字（numpy、scipy）
    combkit.klein_forms   Indra 的珍珠的平面藝術（kleinart）：Möbius 變換與圓的像、Schottky 群（任意對數）、祖母的配方、極限集的 DFS（《Indra's Pearls》第 7 章）、Maskit 切片的尖點、Keen–Series 的 Farey 多項式與 Riley 切片、Fuchs 群、斜駛項鍊、SageMath 對照的數字（numpy、mpmath）
    combkit.lattice_forms 格與球堆積的平面藝術（latticeart）：二維約化與 Voronoi 胞、整數版 LLL（Cohen 2.6.7）、Hermite 標準形、根格的 Gram 矩陣、Fincke–Pohst 列舉與 θ 級數、由 Golay 碼構造的 Leech 格最短向量、中心密度與 kissing 數、Gauss 圓、可見格點、三維 Voronoi 胞、FCC／HCP 疊層、SageMath 對照的數字（numpy、scipy）
    combkit.little_forms  多項式的根與特徵值的平面藝術（littleart）：成批的 companion 特徵值、±1／0-1／單位根係數多項式的根的計數格、Littlewood 的「龍」、Bohemian 矩陣、Ginibre 與 Edelman–Kostlan–Shub、GUE 的 Hermite 函數、Marchenko–Pastur 與 Narayana、Kac／Kostlan／Weyl 隨機多項式、Wigner 猜測式與能階間距、Szegő 曲線與 erfc 零點、代數數、SageMath 對照的數字（numpy、mpmath）
    combkit.class_forms   類數與二次型的平面藝術（classart）：D ≤ 10⁶ 的類數（向量化數約化型）、約化與 Gauss 合成、類群的不變因子、idoneal 數、Conway topograph、√d 的連分數週期、r₃ 與 Hurwitz 類數、Heegner 點與軌道、表示質數的類、Cohen–Lenstra、SageMath／PARI 對照的數字（numpy）
    combkit.graph_forms   有名的圖的平面藝術（graphart）：LCF、廣義 Petersen、Kneser、Hoffman–Singleton、Golay 碼 → S(3,6,22) → Higman–Sims、譜、自同構群的階與軌道（穩定子鏈＋回溯）、色多項式（子集 DP）、邊著色與 snark、Ramsey 著色、SageMath 對照的數字（numpy、networkx）
    combkit.poly_forms    多面體與四維正多胞體的平面藝術（polyart）：凸包與面格、六個正多胞體、Coxeter 平面的投影、Schlegel 圖、600 胞體的 Hopf 十邊形、Wythoff 構造（含扭稜）、展開圖、帶狀多面體、Steinitz、四維截面、SageMath 對照的數字（numpy、scipy）
    combkit.quasi_forms   準晶與非週期鋪磚的平面藝術（quasiart）：de Bruijn 多重網格（Penrose、Ammann–Beenker、n 族）、頂點與垂直空間、頂點排列、繞射、Robinson 三角形、切割投影的 Fibonacci 鏈、代換字與因子複雜度、波干涉、SageMath 對照的數字（numpy）
    combkit.ising_forms   二維 Ising 模型的平面藝術（isingart）：Swendsen–Wang、棋盤式 Metropolis、L ≤ 8 環面的精確態密度（整數轉移矩陣）、Kaufman 的有限環面公式、Onsager 的 f、u、c、m、Fisher 與 Lee–Yang 零點、McCoy–Wu 相關、Binder 累積量、SageMath 對照的數字（numpy、scipy、mpmath）
    combkit.design_forms  有限幾何與組合設計的平面藝術（designart）：有限體 GF(p^k)、Singer 差集與 PG(2,q)、互相正交拉丁方、Steiner 三元系、Kirkman（PG(3,2) 的 packing）、Hadamard（Sylvester、Paley I/II）、Golay 的 759 個 octad、GQ(2,2)、Paley 圖、Walsh 函數、SageMath 對照的數字（numpy）
    combkit.group_forms   小群的肖像的平面藝術（groupart）：乘法表表示的有限群（循環、二面體、dicyclic、半直積、直積、置換群、矩陣群）、31 個階 ≤ 27 的群與 SmallGroup 編號、元素的階、共軛類、中心、全部子群、極大循環子群、陪集排序、Burnside–Dixon 特徵標表、GAP 對照的數字（numpy）
    combkit.gasket_forms  Apollonius 墊片與 Ford 圓的平面藝術（gasketart）：曲率－中心座標的 Apollonius 群、整數墊片、根四元組與類數 h^±(−4n²)、曲率的計數與 mod 24、Pappus 鏈、球面墊片、反演、Ford 圓、Farey 父母、連分數、SageMath 對照的數字（numpy）
    combkit.root_forms    根系與 Weyl 群的平面藝術（rootart）：A–G 與 H₃、H₄ 的根系（反射閉包）、Cartan 矩陣與逆、Coxeter 平面、指數與 |W|、高度、Bruhat 序、球面上的腔室長度、仿射 alcove 的長度與 Bott 公式、Freudenthal 的權重數、A_n 的晶體（半標準 Young 表）、SageMath 對照的數字（numpy）
    combkit.prime_forms   素數的星空的平面藝術（primeart）：10⁸ 的篩法、Gauss 與 Eisenstein 質數、Ulam 螺旋、mod q 的質數賽跑、Goldbach 表法數（FFT）、間隔與紀錄間隔、末位數轉移、li(x)、ζ 的零點（mpmath，快取）與顯式公式、SageMath 對照的數字（numpy）
    combkit.ell_forms     有限域上的橢圓曲線的平面藝術（ellipart）：點、群結構、全部 (a, b) 的點數、Hurwitz 類數、a_p 與 Sato–Tate、ℚ 上的倍數（分數）、超奇異 2-同源圖（F_{p²}、Φ₂）、SageMath 對照的數字（numpy）
    combkit.mod_forms     模形式的色相圖的平面藝術（modart）：E_k、Δ、j 的 q 展開（整數）、τ(n)、分割數、模群化約後的求值（含 λ 的非調和追蹤）、Γ 不變的 |f| y^{k/2}、相位圖的上色、CM 點的 j 值、SageMath 對照的數字（numpy）
    combkit.tiling_forms  北極圈的平面藝術（tilingart）：Aztec 鑽石的均勻隨機骨牌鋪磚（domino shuffling）、凍結區、Kasteleyn 矩陣、矩形的鋪磚數、盒子裡的均勻隨機平面分割（coupling from the past）與菱形、MacMahon 公式、SageMath 對照的數字（numpy）
    combkit.pers_forms    持續同調的條碼的平面藝術（persart）：點雲（圓、8 字形、環面、Klein 瓶、球面、三個圓，固定的 LCG）、最遠點取樣、Vietoris–Rips 過濾、Z/2 係數的持續同調（位元集合的邊界約化與 clearing）、Betti 曲線、一維 sublevel 持續、SageMath 對照的數字（numpy）
    combkit.chladni_forms 對稱的節線的平面藝術（chladniart）：方板（Neumann）與圓板（Bessel）的模態、三角格上的正六邊形與正三角形板的 Laplacian、D₄／D₆／D₃ 的特徵標表與投影算子分類、振子鏈與振子環、節域個數、兩平方和的表示數、SageMath 對照的數字（numpy／scipy）
    combkit.tree_forms    Butcher 樹林的平面藝術（treeart）：有根樹的列舉與計數、γ(t)、σ(t)、α(t)、Runge–Kutta 法的 Butcher 表與基本權重 Φ(t)、階條件、Connes–Kreimer 的可容許切法、穩定函數 R(z)（精確分數）、畫樹的版面、SageMath 對照的數字
    combkit.cover_forms   覆疊空間的花窗的平面藝術（coverart）：8 字形的有限連通覆疊（可遞排列對的標準形、Hall 遞迴）、F₂ 的 Cayley 樹（Poincaré 圓盤）、PSL(2, ℤ) 在 P¹(F_p) 上的 Schreier 圖、Stallings 摺疊、Farey 鑲嵌、模群的約化與 Γ(N) 的尖點、ℤ² 的子格子、SageMath／GAP 對照的數字（numpy）
    combkit.spin_forms    自旋玻璃的超度量樹的平面藝術（spinart）：SK 模型的耦合（固定的 LCG + Box–Muller）、全部 2^N 個組態的能量、局部極小值與最陡下降的盆地、能障樹（union-find，可折疊 σ ≡ −σ）、重疊分佈 P_J(q)（Walsh–Hadamard）、熱力學量、Glauber 動力學的譜隙、RS 方程與 AT 線、1RSB、窮舉的基態能量、SageMath 對照的數字（numpy／scipy）
    combkit.wigner_forms  角動量的織錦的平面藝術（wignerart）：Wigner 3j、6j、9j 符號與 Clebsch–Gordan 係數（Racah 公式的精確整數運算）、3j 與 6j 的地圖、CG 正交矩陣、Racah 重耦合矩陣、LS–jj 重耦合（9j）、Wigner 小 d 矩陣（exp(−iβJ_y) 與 Racah 和）、6j 的 Ponzano–Regge 漸近公式（四面體）、SageMath 對照的數字（numpy）
    combkit.braid_forms   辮與結的平面藝術（braidart）：辮子字詞與閉合、排列與分量數、Burau 表示（精確）、Alexander（Burau、單位根上 FFT）與 Jones（Temperley–Lieb 展開）多項式、PD 碼（閉合辮子、空間曲線的投影）與其 Jones（括號的邊界收縮）、Alexander（Fox 矩陣）、Fox 著色、Seifert 圓、環面結與 Lissajous 結與 Borromean 環、KnotInfo 的 2977 個結（data/knot_table.json）、SageMath 對照的數字（numpy）
    combkit.sand_forms    沙堆的恆等元的平面藝術（sandart）：Abelian sandpile 的穩定化與 odometer（窗口內的整批倒塌）、沙堆群的恆等元與反元素、燃燒演算法、中心沙堆（方格、三角格、蜂巢格）、崩塌的足跡與大小分布、群的階與不變因子、SageMath 對照的數字（numpy）
    combkit.hedge_forms   Chern–Simons 刺蝟的平面藝術（hedgeart）：SU(2) 刺蝟與乘積的纏繞密度（四元數、向量化）、Hopf 纖維的原像與環繞數、透鏡空間的 CS 值、Fricke 三次曲面、褲子的平坦聯絡、圓上聯絡的和樂路徑、SageMath 對照的數字（numpy）
    combkit.shuffle_forms 洗牌的偏差的平面藝術（shuffleart）：天真洗牌、硬幣排序、riffle、overhand 的位置表（一張牌的馬可夫鏈，精確分數）、取模的偏差、Bayer–Diaconis 的上升序列與全變差距離、完美洗牌、Sattolo 的 6 循環、SageMath 對照的數字（numpy）
    combkit.neuro_forms   神經的節拍的平面藝術（neuroart）：HH 的放電條碼與膜電位、HH 與 FitzHugh–Nagumo 的極限環、振子邏輯（全加器、乘法器）、Josephson 結、憶阻器、Hopfield 回憶與能量地形、神經模組的分岔圖、SageMath 對照的數字（numpy／scipy）
    combkit.lobe_forms    切削穩定葉的平面藝術（lobeart）：銑削的 (Ω, w) 主導乘子地圖（半離散化）、18 個浸入比的臨界切深、車削解析瓣、時域模擬、乘子軌跡、Mathieu 與時滯 Mathieu 的穩定圖、Lambert W 特徵根、Hutchinson 環、SageMath 對照的數字（numpy）
    combkit.cycle_forms   極限環套娃的平面藝術（cycleart）：Melnikov 根在 1…5 的五層 Liénard 環、Hilbert 表、鬆弛振盪、Poincaré 圓盤與球面的去向格、三個小環、同宿、環的摺疊、Duffing 的眼睛、散度、位移地圖、SageMath 對照的數字（numpy＋numba）
    combkit.geo_forms     測地線之花的平面藝術（geoart）：旋轉面上一把測地線（向量化 RK4）、Clairaut、橢球的共軛點與 4 個尖點、半平面與偽球面的精確測地線、(2,3,7) 圓盤鋪磚、平行移動、Zoll 曲面、(2,3,5) 群、SageMath 對照的數字（numpy）
    combkit.perm_forms    排列多面體的平面藝術（permart）：截角八面體的面與子集、鋪磚、SJT／Heap 走法、Coxeter 投影、弱序、75 個面、Minkowski 和、展開圖、隨機排序網路（Edelman–Greene）、SageMath 對照的數字（numpy＋scipy）
    combkit.attractor3d   三維奇異吸引子的發光 GIF：Halvorsen 與 Thomas（循環對稱）的向量場與 Jacobian、整批粒子 RK4、Benettin–QR 的 Lyapunov 譜、繞 (1,1,1) 的相機、點雲 → 發光影像（加權直方圖＋光暈＋景深）、對稱化的無縫旋轉、全域調色盤 GIF；理論：平衡點、循環矩陣特徵值、Halvorsen 平板界、Thomas 的 Hopf 點與 λ1(b) 掃描（numpy／scipy）
    combkit.lever_spring  槓桿＋彈簧（端點走圓周）的精確模型：精確週期、OQ 對稱軸、ℓ 空間的轉折點封閉式、genus-2 超橢圓週期、分界線 λ_s、分岔集合封閉參數式與尖點、平衡點計數、同宿軌道與 Melnikov 臨界 F_c、受迫系統的 λ1（numpy／scipy）
    combkit.chaos_forms   混沌與碎形的平面藝術（chaosart）：分岔圖密度、Lyapunov 上色、Hénon 放大、Julia 兔子的相位、IFS 與吸引子的計數格、SageMath 對照的數字（numpy）
    combkit.ring_barcode  環形道路塞車的時空條碼（jamcode 平面藝術）：位置×時間的車速陣列、世界線、相平面軌跡、密度掃描、12 張作品的設定與數字（numpy；模擬用 combkit.ring_ovm）
    combkit.ring_numerals  同心環數字（ringnum）：編碼與解碼、π 兩種算法、Fibonacci、Catalan、字形排版
    combkit.topo_letters  拓撲字體（topofont）：52 個字母的骨架、連續的形變收縮纖維、同倫型的驗證、排版（numpy＋scipy＋contourpy）
    combkit.gifsite    循環 GIF 學習頁：短片 → GIF → 離線 index.html（純 Python＋ffmpeg；場景底座 combkit.draw.gif_base）
    combkit.chroma     色差（chromatic aberration）：每層遮罩的 R、B 通道錯開後疊色、整張圖的放射狀色差（numpy＋scipy）
    combkit.poster_layout  海報的隨機版面：字母（兩欄交錯、亂撒、一行）與圓，種子可重現、出血與重疊的限制（numpy）
    combkit.smash      粉碎積 X∧Y：有基點的有限集合、I²/∂I² → S²、基點的影響、胞腔與 Künneth（Python＋numpy；smash_prod 專案）
    combkit.perm_hedron／heap_perm／fy_shuffle／hamilton  排列多面體、Heap 演算法、Fisher–Yates 洗牌、Hamilton 圈（sjt_perm 第二輯；已和 SageMath 對照）
    combkit.sjt        Steinhaus–Johnson–Trotter 演算法（plain changes）：遞迴、貪心、Johnson、Even 四種產生法、逆序向量與 Gray 碼、排列多面體（純 Python；sjt_perm 專案）
    combkit.hopf       Hopf 代數：有限維結構常數（KG、K^G、Sweedler、Taft）、公理檢查、解出唯一的對極、張量代數、對稱函數、Lie 群上同調、表示、弱 Hopf（numpy＋sympy；hopf_alg 專案）
    combkit.basic_topo Armstrong《Basic Topology》第 1 章：多面體與歐拉數、von Staudt 的樹與對偶樹、Legendre 的球面面積、曲面分類、剪 Möbius 帶、正多面體（純 Python；armstrong_bt 專案；已和 SageMath 對照）
    combkit.basic_cont Armstrong《Basic Topology》第 2 章：有限拓撲的計數、閉包與連續、Peano 三角形曲線、三種距離、Tietze 的逐步逼近（numpy；armstrong_bt 專案；已和 SageMath 對照）
    combkit.basic_compact Armstrong《Basic Topology》第 3 章：開覆蓋與極小子覆蓋、Heine–Borel 的爬行與二分、Lebesgue 數、管子引理、連通塊、正弦曲線（numpy；armstrong_bt 專案；已和 SageMath 對照）
    combkit.basic_ident Armstrong《Basic Topology》第 4 章：粘合空間、錐、粘合引理、方格胞腔複形的商與同調、拓撲群、軌道空間、無理流、晶體群（numpy；armstrong_bt 專案；已和 SageMath 對照）
    combkit.basic_fund Armstrong《Basic Topology》第 5 章：同倫、基本群、圓的路徑與同倫提升、軌道空間的 π₁、同倫型、Brouwer、平面分割（numpy；armstrong_bt 專案；已和 SageMath 對照）
    combkit.basic_tri Armstrong《Basic Topology》第 6 章：單純複形、重心重分、單純逼近、邊群 G(K, L)、軌道空間的三角剖分、無限複形（numpy；armstrong_bt 專案；已和 SageMath 對照）
    combkit.basic_surf Armstrong《Basic Topology》第 7 章：組合曲面、定向、Euler 示性數與對偶圖、加厚與手術、曲面符號、標準曲面的三角剖分（armstrong_bt 專案；已和 SageMath 對照）
    combkit.basic_homol Armstrong《Basic Topology》第 8 章：鏈與邊界、整數解的邊界判定、同調群的例子、鏈映射、星形重分、鏈同倫（armstrong_bt 專案；已和 SageMath 對照）
    combkit.kac_forms、delay_forms、hatcher_forms、landau_forms、rps_forms   etudiant 五個子計畫的藝術桌布（art/kacart 等，各 16 張 4K；已和 SageMath 對照；畫圖 draw/*_art.py，共同基底 draw/etu_art.py＋draw/plakat.py）
    combkit.font_forms   新字型測試桌布（art/fontart，27 張 4K）：源樣明體、源起明體、Fira Math 的字形資料、π、卡塔蘭、巴斯卡（已和 SageMath 對照；畫圖 draw/font_art.py）；宙黑體可變字型 zev_*（任意 wght／wdth／IDSP 的輪廓、墨量、N／F 差異）
    combkit.back_forms   後室桌布（art/backroomart，6 張 4K）：遞迴切分的平面圖、方框字元、天際線、引力位移、波紋、墨量排序（平面圖已和 SageMath 對照；畫圖 draw/back_art.py）
    combkit.back_gif     後室三段 5 秒無縫循環 GIF（Pillow，1280×720；art/backroomart）
    combkit.back_more    後室第三批：Level 3、5、8、9、12–19 各兩張 4K＋一段 5 秒循環 GIF（Pillow；邊界迴路、辮狀迷宮已和 SageMath 對照；art/backroomart）
    combkit.back_film    後室 Level 0–9 合成影片：攝影機、9 種轉場、和音樂小節線對齊的時間表、逐格掃出事件時刻再放音效（art/backroomart；通用零件在 film_kit）
    combkit.film_kit     逐格算圖、和音樂對拍的短片零件（從 back_film 拆出，和任何場景無關）：Beats、loop_pos、scan_events、Screen、KeyCam、view、
                         9 種轉場（portal_zoom、slide、glitch、burn、door、lights_out、flood、sink、iris）、text_mask／stamp、render_chunks、Mix、master、srt
    combkit.sil_text、sil_gif、sil_bare   團員剪影的關鍵字文字畫：4K 剪影＋邊緣、三版 5 秒循環 GIF、只留人物的去背版（Pillow；art/bandsilart）
    combkit.landau       Tong《Solid State Physics》第 1 章：迴旋、Landau 能階、簡併、LLL、QHE、AB、磁單極、Zeeman（etudiant／landau_qhe；已和 SageMath 對照；畫圖 draw/landau_draw.py）
    combkit.rps          猜拳＋環境回饋（arXiv:1710.11249）與延遲 V1–V5、特徵根、τc（etudiant／rps_delay；已和 SageMath 對照；畫圖 draw/rps_draw.py）
    combkit.hcore        研究生的 Hatcher 第 0–1 章演示：χ、多邊形曲面、阿貝爾化、F₂ 子群計數、覆蓋＝置換對（etudiant／hatcher_ch01；已和 SageMath 對照；畫圖 draw/hcore_draw.py）
    combkit.kac          Kac (1974) 電報方程：離散遞迴、電報乘數、點源解、Kac 公式蒙地卡羅、動差與 Laplace、二維負值（etudiant／kac_telegraph；已和 SageMath 對照；畫圖 draw/kac_draw.py）
    combkit.real_complex Apostol《Mathematical Analysis》書前＋第 1 章：公理記分板、減法 gcd、e 與 √2 的無理、ℚ 的洞、小數展開、Cauchy–Schwarz、數對與主輻角、Log 與複數次方、Riemann 球、π²/6 的夾擠（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/real_complex_draw.py）
    combkit.set_notions  Apostol《Mathematical Analysis》第 2 章：有序對的寫法比較、關係與函數、合成、Venn 8 塊、可數（2^m3^n、蛇形、ℚ⁺、代數數按高度）與對角線（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/set_notions_draw.py）
    combkit.point_topology Apostol《Mathematical Analysis》第 3 章：範數、區間的有限聯集（內部、閉包、邊界）、開集結構、聚點、二分法、Cantor 集、有理球、7 把傘的 Heine–Borel、度量的單位球、拓撲記分板（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/point_topology_draw.py）
    combkit.limits_continuity Apostol《Mathematical Analysis》第 4 章：數列與 Cauchy（Pell 比）、ε–δ、逆像、緊集上的極值、Bolzano 勘根、連通、均勻連續的 δ(p)、收縮的迭代、五種不連續與跳躍函數、保持記分板（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/limits_continuity_draw.py）
    combkit.derivatives  Apostol《Mathematical Analysis》第 5 章：差商與 f*、四則與連鎖律、單側與無窮導數、x + 2x² sin(1/x)、極值與 Rolle、均值定理與 θ、習題 5.12 的陷阱、x² sin(1/x) 與 Darboux、Taylor 的 x₁、e^{−1/x²}、偏導與 Cauchy–Riemann 的反例、可微記分板（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/derivatives_draw.py）
    combkit.bounded_variation  Apostol《Mathematical Analysis》第 6 章：單調函數的跳躍與 S_m、分割的變差和、x cos(π/(2x)) 的調和數、x² cos(1/x) 的總變差、習題 6.3 的臨界點法、和差積與倒數、V(x)、Jordan 分解與正負變差、可求長曲線（正 n 邊形、自交曲線）、弧長參數、對稱化、有界變差記分板（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/bounded_variation_draw.py）
    combkit.riemann_stieltjes  Apostol《Mathematical Analysis》第 7 章：Riemann–Stieltjes 和（左／右／中點）、對 f 與 α 的線性與可加性、分部積分與換變數、階梯積分子與 Euler 求和（調和數、Stirling、質數的 ϑ 與 π）、Darboux 上下和、Riemann 條件、有界變差積分子、存在性、第一／第二均值定理與 Bonnet、基本定理、帶參數的積分（Gauss）、Fubini、測度零與 Cantor 集、Thomae 函數、Lebesgue 準則、複數值積分、「積分存在嗎」記分板（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/riemann_stieltjes_draw.py）
    combkit.infinite_series  Apostol《Mathematical Analysis》第 8 章：上下極限與尾端的 sup／inf、單調數列（習題 8.13、費氏比）、伸縮級數、調和級數的段和、Grandi 與括號、交錯級數的誤差、正部負部、比較與積分判別法（H_n − log n → γ、C(s)、Kempner）、比值與根值（2^{(−1)^n−n}）、Abel 分部求和、單位圓上的部分和、Σ sin n/n、重排（p 正 q 負、Riemann 的貪婪重排）、二重極限與累次和的反例、Cauchy 乘積與 Mertens、Dirichlet 乘積、Cesàro、無窮乘積（習題 8.39、Viète）、Euler 乘積、「收斂嗎」記分板（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/infinite_series_draw.py）
    combkit.function_sequences  Apostol《Mathematical Analysis》第 9 章：三個反例（連續 → 跳躍、∫ 不能交換、導數發散）、sup 距離與均勻收斂、M 判別法、Schoenberg 的空間填充曲線（φ、三進位的 c）、逐項積分（習題 9.10 的 c 表、Arzelà）、逐項微分（x/(1 + nx²)）、Σ e^{inx}/n 與 Gibbs、均方收斂（打字機、尖峰）、收斂半徑與邊界、重新展開、Bernoulli 數、Taylor 餘項、Bernstein、二項級數、Abel 與 Tauber、「交換極限嗎」記分板（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/function_sequences_draw.py）
    combkit.lebesgue_integral  Apostol《Mathematical Analysis》第 10 章：x² 與 1/√x 的下方階梯（上函數）、f⁺ 與 f⁻、Dirichlet 函數 = 0 a.e.、Levi（x^s 的截斷、∫(−log x)/(1 − x) = π²/6）、控制收斂（(1 − x/n)ⁿ、尖峰與滑動方塊）、瑕積分（(−1)ⁿ/n 階梯、sin x/x 的對數增長）、Γ 與 ζ(s)Γ(s) = ∫x^{s−1}/(eˣ − 1)、Γ'(1) = −γ、∫e^{−xy} sin x/x = π/2 − arctan y、交換次序的 log 2、Cantor 與胖 Cantor 集、L 與 L²、鋸齒波的 L² Cauchy 數列、「可積嗎」記分板（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/lebesgue_integral_draw.py）
    combkit.fourier_series  Apostol《Mathematical Analysis》第 11 章：鋸齒波與方波的係數、最佳逼近的誤差、Parseval ⇒ ζ(2) = π²/6、Riemann–Lebesgue、Dirichlet 核與 Fejér 核、跳躍點收斂到中點、Gibbs 峰值 (2/π)Si(π)、Fejér 平均沒有尖角、|x| 的 Weierstrass 逼近、e^{−|x|} 與方波脈衝的 Fourier 積分、χ*χ 三角形與 Beta 函數、θ(x) = θ(1/x)/√x、coth 的部分分式、「收斂嗎」記分板（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/fourier_series_draw.py）
    combkit.multivariable_calculus  Apostol《Mathematical Analysis》第 12 章：‖x‖² 的方向導數 2c·u、偏導都存在卻斜方向不存在、xy²/(x² + y⁴) 方向導數都存在卻不連續（拋物線上 1/2）、x e^y 的梯度與一階 Taylor 誤差、矩陣乘積、z² 的 Jacobian 與 Cauchy–Riemann、極座標連鎖律、Si(y³) − Si(y²) 的積分號下微分、圓上均值定理失敗與內積版、伸縮和、x² sin(1/x) + y² sin(1/y)、D₁,₂f = 1 ≠ D₂,₁f = −1、e^x cos y 的 Taylor 多項式、「可微嗎」記分板（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/multivariable_calculus_draw.py）
    combkit.implicit_extremum  Apostol《Mathematical Analysis》第 13 章：Cramer 法則、z² 的 Jacobian 行列式 8 = |f'|² 與面積倍率、Thm 13.2 的 m = √2 − 1/4 與 Newton 找原像、e^z 局部一對一而非整體、摺疊 (x², y)、極座標的反函數 Df·Dg = I、x³ 的反函數不可微、圓與 y⁵ + y = x 的隱函數、兩方程一參數的 J_F 分塊、Thm 13.8 的四例、(y − x²)(y − 2x²) 沿每條直線極小卻是鞍點、x³ − 3x + y³ − 3y 的駐點分類、習題 13.8、Δ_k 判準、橢圓半軸的 Lagrange 乘數、習題 13.9（apostol_ma 專案；已和 SageMath 對照；畫圖 draw/implicit_extremum_draw.py）
    combkit.topo_forms   Apostol 第 3 章的 10 張 4K 桌布（apostolart 第二批）：ℓᵖ 單位球面積、胖 Cantor 集的成分區間、{(1/m,1/n)} 的導集、{nα} 的三間隔、二分法、Cantor 塵、Lindelöf 有理球、Heine–Borel 的 7 個區間、六種度量的球、3 進度量（已和 SageMath 對照；畫法 draw/apostol_art.py）
    combkit.limit_forms  Apostol 第 4 章的 10 張 4K 桌布（apostolart 第三批）：√2 的 Pell 漸近分數、x² 的 ε–δ 盒子、沿直線的極限、Thomae（習題 4.16）、|z² − 1| 的逆像分層、e^{2πix} 捲成圓、介值的水平線、拓撲學家的正弦曲線、兩組蛛網圖、可數跳躍（已和 SageMath 對照；畫法 draw/apostol_art.py）
    combkit.bv_forms     Apostol 第 6 章的 10 張 4K 桌布（apostolart 第五批）：二進分數上的跳躍與 S_m、T₆ 的二分分割和、x cos(π/(2x)) 的調和數、sin x + ½ sin 3x 的 Jordan 分解、可加性與跳躍、五尖點內擺線的內接折線、Koch 雪花、心臟線的弧長參數、斜率 ≤ 3 的雙錐、對稱化（已和 SageMath 對照；借用 bounded_variation；畫法 draw/apostol_art.py）
    combkit.apostol_forms Apostol 第 2 章的 10 張 4K 桌布（apostolart）：Ackermann 編號、等價關係、函數、逆關係交點、五集合 Venn 圖、冪集 Hasse 圖、最小質因數分層、代數數按高度、√k 對角線（已和 SageMath 對照；畫圖 draw/apostol_art.py）
    combkit.gillis_turn  Gillis 1960 每步必轉彎的方格走路：精確列舉、式 (1) 的 A_4n、R(z) 的橢圓積分閉式、擴散減慢 κ(a)、三維必轉 90° 的走路（gillis_walk 專案；已和 SageMath 對照；畫圖 draw/gillis_turn_draw.py）
    combkit.gillis_bias  Gillis 1956 向心偏置走路：γ_N 的精確 DP＝超幾何級數＝Riccati 遞迴、漸近常數 c(ε)、d 維與臨界 ε = (d−2)/(2d)（gillis_walk 專案；已和 SageMath 對照；畫圖 draw/gillis_bias_draw.py）
    combkit.clifford_torus  Clifford 環面：S³ 的平環面、四維旋轉、球極投影（√2 : 1）、Willmore 能量 2π²、Hopf 纖維；測地線（S³ 的螺線 κ² + τ² = 1、環面結 T(p,q)、三距離、N(L)、等角螺線 vs Clairaut）（clifford_torus 專案）
    combkit.six_circles  六圓定理：切線長 d = s sin²α 讓每一步變成鏡射 α ↦ β − α ⇒ 週期 6；Malfatti 圓是週期 3；「單調＋有界」的假證明的反例（six_circles 專案）
    combkit.sa_levy  一維自避 Lévy flight（長程自避行走）：pivot＋重抽一步的 MC、內部距離求 ν、兩鏈接合 Z_2N/Z_N² 求 γ；平均場 ν = 1/α（α < 1/2）、ε 展開、γ = αν 的檢驗（sa_levy 專案）
    combkit.cartpole  推車倒單擺：可控性（秩 4 ⇔ g ≠ 0）、LQR、部分回授線性化指定 θ(t)、固定傾角 a = g tan θ0、平坦輸出 y = x + lθ 的靜止到靜止搬運（math_qa 專案）
    combkit.permuto_ham  排列多面體 P_n 的 Hamilton 圈：P_4 共 44 個，在 |Aut| = 48 下分 4 類（24、12、4、4），SJT、doubly adjacent、Tutte 平面畫法（math_qa 專案）
    combkit.soft_photon  軟光子恆等式 Σ_σ ∏ 1/(部分和) = 1/∏a：精確驗證、S_N 循環型的計數證明（尾端和 N!/∏R_k）、時間排序的積分證明（soft_photon 專案）
    combkit.impact_pendulum  彈簧磚塊＋下掛單擺被另一單擺撞擊的混合系統：Lagrange 方程＋衝量碰撞映射（恢復係數 e）、等效質量 m + m2 sin²φ、罰函數模型 K^{−1/2} 收斂（pendulum_block 專案）
    combkit.voice        ManimGL 自動配音：旁白 → 語音（edge-tts／Windows 內建，快取）→ 動畫配合語音長度、底部字幕、同名 .srt
    combkit.pulsating    Pulsating Active Matter（PRL 2023）：粒子模擬（numba）、φ／r／ν、Kuramoto、Adler、流體式 (7) 的均勻解與擬譜解、缺陷（pulsating_am 專案；Sage 未對照；另有 pulsating_raster、pulsating_sound、pulsating_voice，畫圖 draw/pulsating_draw.py）
    combkit.nv_core     Saiphet & Braun, PRA 111, 022604 (2025)：自旋 1 NV 鏈（旋轉座標＋全對全偶極 (3)(5)）、精確演化與去相位主方程、MPS／MPDO 的 SVD 與截斷 (11)、算符糾纏熵 (12)、QFI、SLD 與變分式 (13)–(15)、GHZ 與 SQL、論文圖校準 PRESETS（atom_zen 專案；已和 SageMath 對照；畫圖 draw/nv_draw.py，曲線資料 data/nv_data.npz）
    combkit.tikz       用 Python 產生 TikZ 圖（純 Python）
    combkit.tikz_trees 平面樹的 TikZ 畫法（純 Python）
    combkit.draw.*     ManimGL 的畫圖元件（需要 ManimGL；sym_draw 是 Harter PSDS 的矩陣、分析器、彈簧鏈、單擺環、相量鐘、群表、Hamilton 球、氨分子、立方體、八面體振幅、能階圖、XF6、Euler 球、向量錐、機率長條、權圖、助記輪、兩粒子八面體、應變立方體、Smith 圖、墨西哥帽、自旋陀螺、耦合錐、RE 曲面、Poincaré 球、偏振橢圓、位能曲線、軌跡與波前、相空間相量、波包快照、曲柄球、穿衣能階梯；harter_art 是演示庫的萬花筒畫法：花窗、環狀色塊、能階曼陀羅）

匯入 combkit 本身不會載入 manim；只有 import combkit.draw 底下的模組才需要。
（1.27.0：這段說明之前存檔時被轉碼弄壞，已重寫。）
"""
__version__ = "1.243.0"
