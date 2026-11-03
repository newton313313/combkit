# 由 combkit/tools/sync_from_hatcher_at.py 從 hatcher_at 專案的 codes/utils/at_draw.py 複製；請改 hatcher_at 那份再同步。
"""
at_draw.py —— Hatcher《Algebraic Topology》系列的 ManimGL 畫圖元件（第 0 章建立；之後各章擴充）

（相對路徑以 C:\\mypython\\manim\\projects\\hatcher_at\\codes\\ 為基準。場景照 notes\\plan_book.md §6 的骨架 import：
  本模組記作 AD，數學模組 utils/at_cells.py 記作 AC；這裡的幾何都用 AC 的參數式，畫面上的數字由 AC 算。）
這台的 wgpu 渲染器碰到 Surface、Sphere、TrueDot、GlowDot、frame.reorient 會 GPU validation error：
3D 一律用 combkit 的 View3D 投影成 2D 線框（前面實線、後面淡線：法向量朝觀眾的算前面）。
會整個重畫的線框用 always_redraw(lambda: AD.xxx(view, 參數=tracker.get_value()))；
結構固定的元件（粗筆畫、兩洞圓盤、圖的收縮、珠子）有 .set_t(t)／.set_collapse(t)／.set_slide(t)，配 add_updater 使用。
退化的瞬間（寬度 0、邊長 0）會讓著色器出錯，所以 set_t 一律把 t 夾在 0.995 以內，最後的樣子由細筆畫／圖本身呈現。

一、投影曲面
    surface_curve(view, f, us, vs, normal=None, front=None, color, width, back_opacity, front_opacity)  參數曲面上的一條曲線
    surface_wireframe(view, f, normal, u_lines, v_lines, u_range, v_range, samples, …)                 參數曲面的經緯線框
    torus_wireframe(view, R, r, n_u, n_v)、curve_on_torus(view, us, vs, color, width, R, r)（a000_smoke 的兩個函式）
    sphere_wireframe(view, radius, lats, n_lon)（含輪廓圓）
    mobius_wireframe(view, w, R, n_rulings)：w → 0 就是 Möbius 帶縮到中心圓（A001）；.core 不另給，中心圓在最後一個子物件
    rolled_square(view, s, R, r, L)：s ∈ [0, 2] 正方形 → 圓柱 → 環面；a 邊（v = ±π）藍、b 邊（u = ±π）紅（A003）
    disk_sphere_wireframe(view, s, L)：D² 往下包住一顆球，s = 1 時邊界收成一點（A004）
    cylinder_wireframe(view, radius, height)：D²×I（A008）
    polyhedron(view, verts, faces, …)：凸多面體（AC.OCTA_VERTS/OCTA_FACES、AC.TETRA_VERTS/TETRA_FACES）
    cube_tetra_wireframe(view, s)：立方體相對兩面壓成線段 X、Y → 四面體 I*I（A005）
    torus_with_disks(view, n, …)：例 0.9 的 X（環面＋n 個經圓盤＋經線上的 0 胞腔）
    cone_wireframe(view, radius, height, double)（錐 CS¹／懸垂 SS¹ = S²）、house_two_rooms(view, W, D, H, s)（例 0.2 的示意線框）
二、GluingPolygon(word, radius, center, start_angle, curved, …)：多邊形黏合圖（邊上字母與箭頭、頂點依黏合類上色）。
    .corners、.edges、.arrows、.labels、.dots、.classes、.letter_color、.edge_mid(i)；兩條邊（aa、aa⁻¹）自動畫成圓上的兩段弧
    antipodal_circle(center, radius)：ℝP² 的圓盤，邊界依 θ mod π 上色（對蹠點同色）；hue_hex(h) 色環的顏色
三、GraphDiagram(pos, edges, center, scale, …)：頂點＋邊（重邊畫成弧、圈畫成水滴）。
    .collapse_to(tree)（樹邊的編號，AC.Graph.spanning_tree）後 .set_collapse(t)：樹邊縮成點、其他邊變成同一點上的圈；
    .highlight(edge_ids, color)、.edge_mobs、.dots
四、形變收縮
    ThickStrokes(strokes, w, center, scale, …).set_t(t)、.set_contract(τ, point)（再縮到一點）：粗筆畫（到細筆畫距離 ≤ (1−t)w 的區域，外框＋填色）、
      纖維（外緣的點沿直線段滑到細筆畫上）、細筆畫。strokes 用 AC.LETTER_STROKES["A"] 等（A001、A008）
    TwoHoleRetraction(kind, center, scale, …).set_t(t)：同一個兩洞圓盤沿纖維縮到 θ 圖／8 字／眼鏡（kind 同 AC.two_hole_fibres）
五、楔和、項鍊、珠串（A006、A007）
    bead(center, r)（球：圓＋前實後虛的赤道）、necklace(n, radius, center)（Y）、bead_string(n, r, center)（Z）、
    balloon(O, ang, size)（在一點黏住的球：水滴形＋赤道）、bouquet(n_circles, n_spheres, center)（W = S¹ ∨ ⋁S²）、
    BeadsOnCircle(n, radius, size, center).set_slide(t)（例 0.12：黏貼點沿圓滑到同一點，球散成花束）
    attach_degree_figure(k, center, slide)：黏貼映射 z ↦ z^k 的示意（∂D² 上依 θ 上色的點 → S¹ 上的像，A007）
六、ChiCounter(value, label, detail)：右上角的「χ 計數器」小框（value=None 顯示 χ=?；label 中文、detail 是 TeX，例 "29-51+23"）。
    self.play(chi.change(-1, "8 字", "1-2"))：用 Transform 換內容（物件本身不換，可以一直改下去）。ChuScene.clear_stage 會把它一起淡出。

—— 第 1 章（基本群）新增；數學在 utils/at_pi1.py（記作 AP）——
七、空間曲線與紐結
    knot_diagram(view, curves, colors, width, gap)：幾條 3D 閉曲線（AP.circle_A、AP.b_loop、AP.BORROMEAN、AP.torus_knot …，N×3、首尾相同）
      投影成紐結圖，下面那一股在交叉處留缺口（缺口寬 gap，畫面單位）；回傳 VGroup（每條曲線一個 VGroup）
    space_curve(view, pts3, color, width)：不留缺口的投影折線
    helix_point(view, s, radius, pitch, z0)、helix_curve(view, s0, s1, radius, pitch, …)：螺旋線 (r cos 2πs, r sin 2πs, z0 + pitch·s)，背面淡；
      base_circle(view, radius, z, …)：底下的 S¹（背面淡）；helicoid_wireframe(view, s_max, t0, t1, pitch, …)：螺旋面 → ℝ² − {0}
八、覆疊圖與 8 字
    figure_eight(center, size, …)：S¹∨S¹（a 瓣在左、藍；b 瓣在右、紅；各一個箭頭）；petal_points(center, label, size, n)
    CoverGraph(pos, edges, base, center, scale, …)：覆疊圖（頂點、a／b 兩色有向邊、箭頭、基點大黑點；重邊自動彎開、圈畫成水滴）。
      pos/edges/base 用 AP.cover_layout(k)；.set_project(t)：t = 1 時每條邊疊到 8 字（eight_center、eight_size）對應的瓣上、頂點落到基點；
      .edge_mobs、.arrows、.dots、.edge_points(i)
    fractal_tree_mob(levels, lam, center, scale, grow)：p. 59 的萬有覆疊（a 水平藍、b 垂直紅）；grow ∈ [0, levels]：長到第幾層（小數＝最後一層長一部分）
    bipartite_tree_mob(m, n, depth, center, scale)：T_{m,n}（A 型黃點、B 型白點）
    perm_arrows(perm, points, color, …)：纖維上的置換 i → perm[i] 的彎箭頭（不動點畫小圈）
    lattice_mob(nx, ny, center, spacing, …)：ℤ² 的 Cayley 圖（a 往右、b 往上；可選極大樹「x 軸＋直線」加粗）；circle_chain(n, center, r)：ℤ₂*ℤ₂ 的 Cayley 圖
九、道路與正方形
    v_square(center, size, …)：f·f̄ ≃ c 的 V 形正方形（V 外是直線、V 內是橫線；s 往右、t 往上）；.t_line(t)
    assoc_graph(center, size, …)：結合律的 φ（過 (1/2, 1/4)、(3/4, 1/2)）
    rect_grid(rects, center, size, r, …)：van Kampen 證明的長方形網格（AP.vk_grid）與路徑 γ_r（AP.vk_gamma）；編號 R_i 可選
十、字與群
    WordBlocks(word, center, size, …)：字（AP 的字串，大寫是反元素）畫成一列方塊（a 藍、b 紅；反元素深色＋指數 −1）；.blocks[i]
    Pi1Badge(tex, label)：右上角的「π₁ 計數器」（同 ChiCounter 的位置與用法）：self.play(badge.change(r"\mathbb{Z}*\mathbb{Z}", "8 字"))

—— 第 2 章（同調）新增；數學在 utils/at_homology.py（記作 AH）——
十一、鏈與邊界
    ChainGraph(pos, edges, center, scale, …)：頂點＋有向邊（edges = [(名稱, 起點, 終點, bend)]，二次曲線、中點箭頭、名稱標籤）。
      .set_chain({名稱: 係數}) → [動畫]：正係數黃、負係數橘、0 灰，邊旁出現係數；.cell_between(e1, e2=None, color, opacity, bend)：兩條邊圍出的 2 胞腔
      （e2 = None 時用同端點、彎度 bend 的虛擬曲線）；.edge_mobs[名]、.arrows[名]、.labels[名]、.dots[頂點]、.edge_points(名)
    DeltaSquare(kind, center, size, …)：p. 102 的正方形（kind = "T" | "RP2" | "K"，資料取 AH.SQUARE_DELTA）：a 單箭頭藍、b 雙箭頭紅、對角線 c 綠；
      三角形 .U、.L（填色 0，可 animate.set_fill）、.tri_labels、頂點 v 黃／w 橘；.edge_mobs[字母] = [VGroup(線, 箭頭)…]
    OrientedSimplex(pts, labels, …)：單形（n ≤ 3，pts 已是畫面座標，例如 View3D.project 的結果）：邊依頂點順序加箭頭；.edges[(i, j)]、.dots[i]、.face(i, j, k)
十二、矩陣
    MatrixMob(M, row_labels, col_labels, center, font_size, col_gap, row_gap)：整數矩陣（方括號、列名在左、行名在上）；.cells[i][j]；
      .set_values(M2, color) → [動畫]（改了的元素換成新數字並上色）；.row_box(i)、.col_box(j)（框）；配 AH.smith(A, steps=True) 與 AH.op_tex 做 Smith 動畫
十三、正合序列與交換圖
    CDGrid(entries, h_labels, v_arrows, center, h_buff, v_buff, …)：TeX 格子圖。entries 是列的串列（None 表示空格）；同一列相鄰的非空格之間自動畫 →；
      h_labels = {(r, c): TeX}（(r, c) 往右那支箭頭的標籤）；v_arrows = [(r, c, TeX, "down" | "up")]（(r, c) 與 (r+1, c) 之間）。
      .node(r, c)、.harrow(r, c)、.varrow(r, c)、.zigzag([(r, c), …], color)（穿過格點中心的折線，連接同態的「之」字）
    exact_row(texs, labels, center, h_buff)、five_lemma(center, …)（A..E / A'..E'、α..ε）、ses_grid(center, …)（0 → A_n → B_n → C_n → 0 兩列＋∂）
十四、稜柱與重心細分
    prism_mob(view, n, explode, colors, …)：Δ¹×I 的兩塊三角形（n = 1）、Δ²×I 的三塊四面體（n = 2），塊 = AH.prism_tetra(n)；explode 把各塊往外推
    subdivision_mob(level, center, size, …)：等邊三角形重心細分 level 次（AH.subdivide；level ≤ 3，216 塊）
十五、立方體、透鏡、角球面、曲面、圓上的映射
    cube_gluing(view, kind, size, …)：立方體線框＋三對面的 L 形記號（AH.cube_marker；kind = "T3" | "KxS1" | "quarter"）；.markers[軸] = VGroup(−面, +面)
    LensMob(view, m, l, radius, height, rho, theta0, …)：透鏡 L_{ℓ/m}：邊緣圓上 m 個點、上半（實）下半（淡）的經線、黏在一起的一對點 .top_dot、.bottom_dot
    horned_sphere(levels, center, size, …)：Alexander 角球面示意（球、兩支角、互扣的環一代一代變小；levels ≤ 3）
    GenusSurface(g, center, width, height)：虧格 g 曲面的平面示意；.alpha(i)（洞下方的經圓）、.alpha_top(i)（洞上方的 α_i'）、.beta(i)（繞洞）、.gamma(i)（第 i、i+1 個洞之間的分隔圓）
    circle_map_figure(F, y, center, radius, gap)：左邊定義域圓（原像點：局部度數 +1 綠、−1 紅）、右邊值域圓（y 點黃）；F 是角度的提升（AH.zk(k)、AH.WIGGLE）
    CircleComplex(N, radius, center)：圓上的 N 邊形單純結構（點＋弧）；.vertex(k)、.star(k, color)（閉星的粗弧）
十六、HBadge(tex, label)：右上角的「H_* 牌子」（取代 π₁ 計數器；位置、用法同 Pi1Badge）：HBadge(r"(\mathbb{Z},\mathbb{Z}\oplus\mathbb{Z}_{2},0)", "Klein 瓶")；
      tex = None 顯示 H_*=?；prefix 可改（例 r"H_1="）。self.play(badge.change(新 TeX, 新標籤))。TeX 由 AH.hstar_tex／AH.group_tex 產生

—— 第 3 章（上同調）新增；數學在 utils/at_cohomology.py（記作 ACo）——
十七、上鏈（3.0）
    CochainGraph(pos, edges, …)：ChainGraph 的子類別（建構參數相同）。.set_heights({頂點: 值}) → [動畫]（頂點旁的高度，黃）；
      .set_values({邊: 值}) → [動畫]（邊名右邊顯示整數值：正黃、負橘、0 灰）；.flash_edges([邊], color) → [動畫]（樹外的邊閃紅）；.tree_edges([邊]) → [動畫]（樹邊加粗綠）
    ValuedTriangle(pts, values, …)：三角形 [v_0, v_1, v_2]（OrientedSimplex）＋邊值 (ψ01, ψ12, ψ02)（p. 189）；.arcs：橫截弧（|值| 條，兩邊之間的條數
      m_ab = (|x_a|+|x_b|−|x_c|)/2，弧繞著共同頂點）；.value_labels
    TriGrid(n, m, size, center, torus=False, …)：n×m 格子、每格沿 (i,j)–(i+1,j+1) 切成兩個三角形（= ACo.torus_grid 的剖分）；.vertex(i, j)；
      .heights(f, offset) → VGroup（頂點左上的數字，f = {(i, j): 值}）；.level_curves(f, color=ORANGE)：高度 f 的等高線（半整數，逐三角形）；
      .cocycle_curve(edges, color)：ℤ₂ 上閉鏈的橫截曲線（edges 是穿過的邊 = ACo.grid_curve_edges(n, kind, at)，每個三角形連兩個中點）；
      torus=True 時邊界畫 a（藍單箭頭）／b（紅雙箭頭）的黏合記號
十八、對偶鏈複形
    ArrowRow(texs, labels, center, h_buff, reverse=False, …)：一列 TeX 與箭頭（reverse：←）；.nodes[i]、.arrows[i]、.labels[i]；
      .flip() → [動畫]（每支箭頭原地轉 π，標籤換成 flip_labels）：鏈複形 → 上鏈複形「箭頭反轉」
十九、杯積、環
    front_back(simplex, k, front_color, back_color, width)：OrientedSimplex 的前面 [v_0..v_k]（藍）與後面 [v_k..v_n]（紅）：邊加粗、2 維面填色；回傳 VGroup(前, 後)
    CupTable(row_labels, col_labels, entries, center, cell_w, cell_h, font_size, corner)：杯積表（TeX 格子、表頭、格線）；.cell(i, j)、.box(i, j, color)
    RingLadder(labels, degrees, center, unit, arrow_label, …)：環的「梯子」：每個基元素依維數往上排、相鄰之間一支箭頭（標 ⌣α）、左邊維數刻度；.rungs[i]、.arrows[i]、.ticks
    PascalMod2(rows, center, cell, odd_color, even_color)：Pascal 三角形 mod 2（每列兩個 VMobject：奇數格實心、偶數格淡）；.row(n)、.row_box(n, color)；rows ≤ 32
    ConedPolygon(word, radius, center, …)：多邊形錐到中心（ACo.PolygonComplex 的 Δ 結構；word = [(字母, ±1)]，同一字母可出現多次，例 S¹∪_m e² 的 [("e", 1)]*m）：
      外邊（同字母同色、箭頭、標籤；角依頂點類上色，同 GluingPolygon 的擺法）＋徑向邊（中心 → 角，箭頭）＋三角形 .tris[k]（填色 0）；
      .sign_labels（ε_k 的 ±，show_signs=True 才加進來）、.arc(support, k_from, k_to, color)：從第 k_from 條邊的中點經過 support 裡角的徑向邊到第 k_to 條邊的中點
      （E3.7 的弧 α_i、β_i；support = ACo.PolygonComplex.radial_support(上閉鏈)）；.corner(j)、.edge_mid(k)、.radial_mid(j, t)、.edges、.arrows、.labels、.dots
二十、定向、對偶胞腔、其他
    OrientationMark(center, radius, sign, color)：局部定向的小圓箭頭（+1 逆時針）；.mirrored() 回傳翻面的新物件（配 Transform）
    FlatBand(n, width, height, center, twist)：平攤的帶子（ACo.band_geometry 的格子與對角線；兩端的黏合箭頭：圓柱同向、Möbius 反向）；.point(x, y)（x ∈ [0, n]、y ∈ [0, 1]）、.tri(名稱, color)
    cube_octa(view, size, …)：立方體與對偶的八面體（頂點在立方體的面心）；回傳 VGroup(立方體, 八面體)
    dual_grid(center, n, size, …)：n×n 正方形格子＋平移半格的對偶格子（虛線）
    projective_disk(center, radius, …)：T3.19 的圓盤模型（邊界對蹠黏合的 Pⁿ）：兩條直徑 P^i、P^j 交於中心 p；.p、.Pi、.Pj、.boundary
    block_boxes(matrix_mob, blocks, color)：MatrixMob 上的方塊框（blocks = [(列, 行, 大小)]），相交形式的 2×2 塊
二十一、CohBadge(tex, label)：右上角的「H^* 牌子」（HBadge，前綴 H^*=；用法同 HBadge）；環也可以：CohBadge(r"\\mathbb{Z}[\\alpha]/(\\alpha^{3})", "CP2")

—— 第 4 章（同倫論）第一批新增；數學在 utils/at_homotopy.py（記作 AHt）；試渲染 scenes/a400_draw_test.py ——
二十二、PiBadge(tex, label, lhs=r"\\pi_*")：右上角的「π 牌子」（HBadge 子類別）：顯示 lhs=tex，tex = None 顯示 =?；
      self.play(badge.change(r"\\mathbb{Z}_{2}", "S3", lhs=r"\\pi_4(S^3)"))（lhs 省略＝沿用）
二十三、PiTable(imax=12, nmax=8, center, font_size=20, entries=None, hidden=())：書 p. 339 的 π_i(Sⁿ) 表（格子 = AHt.pi_tex，0 淡色，欄寬自動，約 11 × 4 單位）；
      .cell(i, n)、.center_of(i, n)、.box(i, n, color)、.row_box(n)、.col_box(i)、.diagonal(k, color)（π_{n+k}(Sⁿ) 的折線）、.below_region(color)、
      .susp_arrow(i, n, color)（Freudenthal 的 (i, n) → (i+1, n+1)；ISO_COLOR 綠／ONTO_COLOR 橘）、.cells_of(pred)
二十四、方塊與網格
    SumSquare(center, size, small).set_t(t)（t ∈ [0, 3]：縮小、繞過彼此、長回來；p. 340 的 f+g ≃ g+f）；.f、.g、.f_label、.g_label、.frame
    shell_square(center, size, inner)（γf：內方塊 f、殼上徑向的 γ；.rays）
    swept_cup(view, s, radius, height)（壓縮判準：Dⁿ×{s} ∪ S^{n−1}×[0, s]；配 cylinder_wireframe）
    CellGrid(data=AHt.cellular_grid(), center, size)（L4.10：K_1 黃、K_2 橘、f⁻¹(∂B_1) 紅、f⁻¹(∂B_2) 藍；.K1、.K2、.curves、.lines、.square(i, j)）
    pl_image_mob(center, scale)（e^k 裡的 B_1 ⊂ B_2 與 PL 化的 f(K_1) 三角形：[0] 圓、[1] 三角形）
二十五、長正合序列與纖維叢
    LESLadder(rows, headers, row_labels, center, h_buff, v_buff)：每列 π_i(F) → π_i(E) → π_i(B)、∂ 斜接下一列；.cell(r, c)、.harrow(r, c)、.darrow(r)、
      .reveal(r, c, tex, color) → Transform、.box(r, c)、.row(r)
    fiber_seq(F, E, B, center)（一列 F → E →p B 的 CDGrid）
    BundleSketch(n, width, height, twist, center)：底空間上一排纖維（twist = 1：Möbius 的側影）；.base、.fibers、.dots、.outline、.chart(a, b)（U×F 框）、.fiber_at(x)
二十六、Hopf 纖維化
    hopf_fibers(view, ws, colors, N, width, gap)：p⁻¹(w) 的立體投影（AHt.hopf_fiber_r3）畫成紐結圖（交叉處留缺口；每條一個子群組）
    nested_tori(view, rhos=AHt.HOPF_RHOS, k)：p. 378 的巢狀環面（每層 k 條纖維、同層同色；回傳每層一個子群組）
    s2_with_points(view, ws, colors, radius)：底空間 S² 與 w 的位置（AHt.w_to_s2）；[0] 球、[1] 點
二十七、塔、錐、路徑、一串球、貼胞腔
    PostnikovTower(stages, kmaps, fibers, center, v_buff)：由下往上的塔、往下的箭頭、往右的 k-映射、往左的纖維；.stage(i)、.down(i)、.kmap(i)、.fiber(i)、.layer(i)
    ConeStack(center, width, a_width)：X、A、CA（上）、CX（下）；.X、.A、.CA、.CX、.labels、.apex_up、.apex_down
    path_fan(center, n, t, size)：B 裡從 b_0 出發的路徑，t → 1 時縮回 b_0（always_redraw）
    SphereLine(N, spacing, r, center)：E4.27 的實數線上一串球；.spheres、.sphere(k)、.labels
    attach_cell_figure(center, r, lift)：球、球面上的迴圈、上方的圓盤（.sphere、.loop、.disk、.arrows）
二十八、穩定莖與 Bott
    StemChart(imax=11, center, unit_x, unit_y)：₂π^s 點圖（鏈、η 斜線、ν 弧、名字 η ν σ ε μ ζ）；.dot(i, k)、.eta_lines、.nu_lines、.chains、.axis
    BottClock(group="O"|"U"|"Sp", center, radius)：8 格的鐘（i mod 8）；.slot(i)、.highlight(i)

—— 第 4 章第二批（附加主題 4.A–4.L）新增；數學在 utils/at_stable.py（記作 ASt）；試渲染 scenes/a400b_draw_test.py ——
二十九、4.A：立方體薄片、8 個環面
    SlabCube(view, size, colors, labels=True)：p. 424 的立方體被 L = 1, 2 切成 3 片；.cube、.planes、.plane(k)、.labels
    CubeTori(view, size)：立方體 8 個頂點各一個小環面、相鄰的交一圈（12 條邊）；.tori[i]（i = 4v0+2v1+v2）、.edges、.edge(i, j)（八面體模型照用 cube_octa）
三十、4.B：映射錐、壓扁赤道
    MappingConeSketch(center, r_sphere, r_disk, sphere_label, disk_label, map_label)：Sⁿ（bead）上貼 e^{2n}（圓盤）、f 的箭頭；.sphere、.disk、.arrows、.labels
    EquatorCollapse(center, radius).set_t(t)：P4B.1 把 e^{2n} 的赤道壓成一點（圓盤 → 兩瓣）；.shape、.equator、.lobe_centers()
三十一、4.C／4.H：CellLadder(cells, center, unit, x_gap)：最小胞腔（cells = ASt.minimal_cells(H)）：每維一列、生成胞腔藍、關係胞腔橘＋往下的 ×k 箭頭；
    .nodes[k]、.rel_arrows、.ticks、.row(d)
三十二、4.D：Thom 空間、旗、表上的箭頭
    ThomCollapse(n, width, height, center, twist).set_t(t)：D¹ 叢的纖維 → 端點縮到一點、纖維變成過該點的圈（T(E) = E/E′）；twist = 1 端點顏色沿底對調（Möbius）；
      .base、.fibers、.ends、.point
    flag_figure(view, size)：旗 V_1 ⊂ V_2（平面＋線＋原點）；table_arrow(table, (i, j), (k, l), label)：CupTable 上兩格之間的箭頭（Gysin 的 ∪e）
三十三、4.G：CircleCover(arcs, center, radius)：S¹ 的弧覆蓋（[(中心角, 半寬)]，各弧在不同半徑）；.arcs[i]、.overlap(i, j)（交集的粗弧）
    NerveMob(pos, simplices, center, scale)：神經（ASt.nerve 的單形）；.dot(v)、.edge(a, b)、.tri(a, b, c)
    IteratedCylinder(center, size)：Δ² 上的 M(f_1, f_2)：頂點 X_0..X_2、邊 M(f_1)、M(f_2)、M(f_2f_1)
三十四、4.H／4.I：DualityTable(rows=ASt.DUALITY_TABLE, center)：對偶表（「中文 $TeX$」用 mixed 排）；.rows[i] = (左, ↔, 右)、.headers
    JoinCones(center, width, height, labels=True)：P4I.1 的聯 X*Y 兩端加錐；.X、.Y、.join、.CX、.CY、.x0Y、.Xy0（填色 0，animate.set_fill 亮起）
三十五、4.J／4.K：SuspensionLoops(center, radius, angles)：ΣS¹ 裡的迴圈 λ(x)（經線）；.loops[k]、.base_meridian、.equator、.poles
    loop_time_bar(ds, colors, center, width)：λ(x_1)⋯λ(x_k) 的時間分配（依 d(x_i)；always_redraw）
    riemann_xyz(w)、riemann_points(view, ws, colors, radius)：E4K.4 黎曼球面上的點（None = ∞ = 北極）；.sphere、.dots
三十六、4.L：PascalModP(rows, p, center, cell)：Pascal mod p（0 淡、1 黃、2 橘…）；.row(n)、.row_box(n)、.cell_center(n, k)
    PowerLinks(N, links, center, spacing, base)：冪 base^1..base^N 一列＋上拱的弧（≤ 64 條）；.label(n)、.arc_of(a, b)
    A1Diagram(center, unit_x, unit_y)：p. 518 的 𝒜(1) 8 點圖（ASt.a1_diagram）；.dots、.labels、.node(i)、.sq1（斜線）、.sq2（橫弧）
    ShellSpheres(center, r_in, r_out)：Γ¹S¹ 的殼（兩個同心球面、赤道虛線、反射黏合的箭頭）；TwoCones(center, width, height)：P4L.11 的 S^{n+3} = 兩個錐

—— 第 3 章附加主題 3.A–3.H 新增；數學在 utils/at_cohomology_x.py（記作 ACx）；試渲染 scenes/a300b_draw_test.py ——
三十七、3.A／3.B：CrossCellGrid(na, nb, arrows, m, n, center, spacing)：E3B.4 的 e^a×e^b 點陣（給 m、n 自動畫 Moore×Moore 的邊界箭頭 ×m、±n）；
      .dot(a, b)、.label(a, b)、.arrow_mobs[k] = VGroup(箭頭, 標籤)、.axes、.ring(cells, color) → 新物件
    ShuffleSimplices(m, n, center, cell, square=True)：格路徑小格子（路徑、下方 |σ| 格、號；ACx.shuffles）；(1,1) 另畫正方形切兩個三角形 .simplices；.paths[k]、.shuffle_data
三十八、3.C：CoeffConvolution(a, b, center, cell)：ℂP^∞ 的乘法＝係數卷積（.row_a/.row_b/.row_c[k]、.headers、.links(k) → 新物件）；
    CoproductRow(n, p, center, font_size)：Δ(α^n) 的 n+1 項（.terms[i]、.zero、.fade_zero() → [動畫]、.box_alive() → 新物件）
三十九、3.D：RotationBall(view, radius)：半徑 π 的球（.vector_arrow(x)、.boundary_pair(u) → 新物件；配 always_redraw）；
    ReflectionPair(center, radius, theta)：兩面鏡子合成 2θ（.mirror1、.mirror2、.vecs、.arc、.labels）；MeridianDoubling(center, radius, psis)：p. 295 經線角度加倍（.lower、.src、.dst、.arrows）；
    SubsetCells(n, center, unit_x, unit_y)：容許序列的胞腔依維數排欄（.node(I)、.column(d)、.ticks）；BeltRibbon(length, width, center, turns).set_t(t)：（書外）皮帶把戲
四十、3.E：BetaLadder(labels, degrees, arrows, n, center)：透鏡的 β 梯子（預設 1, x, y, xy, …）；BetaLattice(N, center, unit)：p. 306 的 x^a y^b 格子（.point、.edge_mobs、.square(i, j) → 新物件）；
    BetaGraph(nodes, edges, center, unit_x, unit_y)：p. 309 的 SO(7) 圖示意（ACx.so7_graph；.node(標籤)、.edge_mobs、.ticks）
四十一、3.F：TelescopeMob(n_blocks, center, block_w, height)：映射望遠鏡（.spaces、.blocks、.odd_blocks、.even_blocks、.labels、.dots）；
    ResidueTree(p, depth, center, width, height)：p 進餘數樹（.nodes[k]、.edges、.leaf_labels、.path(residues) → 新物件）；digit_row(digits, center)：里程表的位數列
四十二、3.G：WeightStrip(p, D, d, center, cell)：α^ε β^k 的度數格子＋權重，不變的填黃（.cell(deg)、.invariant、.weights、.monos）
四十三、3.H：GroupBundleCircle(n, radius, center, twist)：S¹ 上的數線纖維，+1 的位置繞一圈翻面（.base、.fibers、.markers、.seam）；
    DoubleCoverCells(center, radius, gap)：S² 的 e^i_± 畫成兩個圓盤（.disk_plus、.disk_minus、.arcs、.pts、.labels、.combo(±1) → 新物件）

—— 附錄（Appendix，pp. 519–539）新增；數學在 utils/at_appendix.py（記作 AApp）；試渲染 scenes/a900_draw_test.py ——
四十四、A901：CellLine(lo, hi, center, unit)：ℝ 的胞腔（0 胞腔＝整數點、1 胞腔＝線段）；.dots[n]、.segs[n]、.labels、.met(a, b) → 新物件（AApp.line_cells_met 碰到的胞腔加亮）、
      .interval(a, b) → 新物件（緊緻集 [a, b] 的方括號）
    EarringWedge(n, center, radius, gap, petal)：左＝夏威夷耳環（C_k 半徑 radius/k，切於楔點）、右＝楔和 ⋁S¹（n 片同大小花瓣）；.earring、.wedge、.e_pts、.w_pts（p_k）、.e_base、.w_base
四十五、A902：CellDisk(zeros, center, radius)：D² 的胞腔（AApp.DiskCW：邊界 0 胞腔點、1 胞腔弧依序上色、開圓盤淡填色）；.point(φ)、.at(q)（圓盤座標 → 畫面）、
      .collar(a0, a1, depth, color) → 新物件（角度 a0..a1 弧度、厚 depth·半徑的環扇形：N_ε 的領口）、.ball(q, r) → 新物件、.zero_dots、.arcs、.labels
四十六、A903：DowkerGrid(seqs, J, center, cell, gap)：閉胞腔 I_s × I_j 排成格子（列＝序列 s、欄＝j），每格一點 (1/s_j, 1/s_j)、左下角＝楔點；
      .square(r, c)、.dot(r, c)、.corner(r, c)、.row_labels、.col_labels、.box(r, c, a, b) → 新物件（U×V 在這格的部分 [0, a)×[0, b)）
四十七、A904：DyadicSquares(levels, R, center, size)：TA.7 的二進方塊（AApp.dyadic_cells，依層上色）＋ K = 單位圓；.level(k)、.K、.frame
    ConeEmbedding(view, deg, n_seg, c, H)：CA.10 的 S¹ ∪_deg e² ⊂ ℝ⁵ 投影到 ℝ³（下面圓盤 D²、上面的 A、連接的線段）；.disk、.A、.segments、.cross（t = 3/4 投影交叉的兩條線段與交點）
四十八、A905：HasseDiagram(space, pos, center, unit, names)：有限空間（AApp.FiniteSpace；開點在上，邊＝覆蓋關係）；.node(p)、.edges、.labels
    PathBoxes(f, boxes, center, width, height, y_range)：PA.13 的盒子 K_i × U_i（AApp.path_boxes）與 f 的圖形；.graph、.boxes、.axes、.curve(g, color) → 新物件
四十九、A906：StromSquare(center, size)：X×I = [0,1]²、Y = X×0 ∪ (0,1]×I（淡填、左邊虛線＝不在 Y）、O = {t < x 或 t = 0}（黃）；
      .Y、.O、.left、.origin、.witness(n) → 新物件（(0,0) 的 1/n 圓與不在 O 的點）、.closure(n) → 新物件（(1/n, 1) 與空心的 (0, 1)）
    CylinderRetract(center, width, height, n).set_t(t)：映射柱座標 (u, s) 的正方形（X 在右邊 u = 1），點沿 AC.radial_retract 滑到 M_f×0 ∪ X×I（底＋右邊）；.target、.pts、.rays、.source（(0, 2) 的投影點）
五十、A907：GridPoset(p, q, center, unit)：[p]×[q] 的點格（往右、往上的邊）；.node(i, j)、.chain(verts, color) → 新物件（嚴格遞增鏈＝非退化單形）
    SurjInj(simplex, center, h_gap, v_gap)：PA.19 的分解 σ = g*(τ)（AApp.ez_factor）：上列 k+1 個頂點、下列 τ 的 j+1 個、g 的箭頭；.top、.mid、.arrows、.labels
    RotationTriangle(center, size)：p. 534 的 Δ² 三邊以 1/3 旋轉黏起來（三條邊都標 a、箭頭同向繞）；.edges、.arrows、.labels、.dots、
      .subdivision（重心細分的內部 6 條邊＋中點、重心）、.halves（6 段半邊，依兩類 h1 藍、h2 紅上色）
"""
from __future__ import annotations

import itertools
import math

import numpy as np
from manimlib import *  # noqa: F401,F403

from combkit.draw.styles import zh
from combkit.draw.sym_draw import View3D  # noqa: F401  （場景可以 AD.View3D 取用）

try:                                    # hatcher_at：codes/utils/at_cells.py
    from . import at_cells as AC
except ImportError:                     # combkit：combkit/at_cells.py（本檔在 combkit/draw/）
    from .. import at_cells as AC
try:                                    # 第 1 章的數學模組（同上）
    from . import at_pi1 as AP
except ImportError:
    from .. import at_pi1 as AP
try:                                    # 第 2 章的數學模組（同上）
    from . import at_homology as AH
except ImportError:
    from .. import at_homology as AH
try:                                    # 第 3 章的數學模組（同上）
    from . import at_cohomology as ACo
except ImportError:
    from .. import at_cohomology as ACo

BG_COLOR = "#1C1C1E"                    # custom_config.yml 的背景色（洞用它填）
A_COLOR, B_COLOR = "#58C4DD", "#FC6255"
LETTER_COLORS = ["#58C4DD", "#FC6255", "#83C167", "#F0AC5F", "#B189C6", "#5CD0B3", "#E07A9B", "#C8B560"]
CLASS_COLORS = [YELLOW, "#FF8C69", "#7FDBFF", "#C39BD3", "#A3E4A0", WHITE]
WIRE_COLOR = GREY_B
GRAPH_COLOR = YELLOW
FIBRE_COLOR = GREY_B
THICK_FILL = "#27455C"
THICK_EDGE = GREY_A
BEAD_COLOR = BLUE_B
DISK_COLOR = GREY_B
CHI_COLOR = YELLOW
T_MAX = 0.995                           # set_t 的上限（見檔頭）


def _p3(p) -> np.ndarray:
    p = np.asarray(p, float)
    return np.array([p[0], p[1], 0.0]) if p.shape[-1] == 2 else p


# =============================================================================
# 一、投影曲面
# =============================================================================
def _runs(view, pts3, flags, color, width, front_opacity, back_opacity) -> VGroup:
    """3D 折線投影到畫面，依 flags 分成前段（實）與後段（淡）。"""
    pts = [view.project(p) for p in pts3]
    g, start = VGroup(), 0
    for i in range(1, len(pts) + 1):
        if i == len(pts) or flags[i] != flags[start]:
            seg = pts[max(start - 1, 0):i]
            if len(seg) >= 2:
                g.add(VMobject().set_points_as_corners(seg).set_stroke(color, width, opacity=front_opacity if flags[start] else back_opacity))
            start = i
    return g


def surface_curve(view, f, us, vs, normal=None, front=None, color=WHITE, width=3.0, back_opacity=0.25,
                  front_opacity=1.0) -> VGroup:
    """參數曲面 f(u, v) 上的曲線 (us[i], vs[i])。前後：front(u, v) → bool；或 normal(u, v) 的 depth > 0；都沒給就全實線。"""
    us, vs = np.broadcast_arrays(np.asarray(us, float), np.asarray(vs, float))
    pts3 = [np.asarray(f(u, v), float) for u, v in zip(us, vs)]
    if front is not None:
        flags = [bool(front(u, v)) for u, v in zip(us, vs)]
    elif normal is not None:
        flags = [view.depth(normal(u, v)) > 0 for u, v in zip(us, vs)]
    else:
        flags = [True] * len(pts3)
    return _runs(view, pts3, flags, color, width, front_opacity, back_opacity)


def surface_wireframe(view, f, normal=None, u_lines=(), v_lines=(), u_range=(0, TAU), v_range=(0, TAU), samples: int = 73,
                      color=WIRE_COLOR, width=1.2, back_opacity=0.1, front=None) -> VGroup:
    """u = 常數的曲線（v 走 v_range）與 v = 常數的曲線（u 走 u_range）。"""
    su, sv = np.linspace(*u_range, samples), np.linspace(*v_range, samples)
    g = VGroup()
    for u in u_lines:
        g.add(surface_curve(view, f, np.full_like(sv, u), sv, normal, front, color, width, back_opacity))
    for v in v_lines:
        g.add(surface_curve(view, f, su, np.full_like(su, v), normal, front, color, width, back_opacity))
    return g


def torus_wireframe(view, R=1.6, r=0.6, n_u=16, n_v=10, color=WIRE_COLOR, width=1.2, back_opacity=0.08) -> VGroup:
    return surface_wireframe(view, lambda u, v: AC.torus_point(u, v, R, r), AC.torus_normal,
                             np.linspace(0, TAU, n_u, endpoint=False), np.linspace(0, TAU, n_v, endpoint=False),
                             color=color, width=width, back_opacity=back_opacity)


def curve_on_torus(view, us, vs, color, width=4.0, back_opacity=0.25, R=1.6, r=0.6) -> VGroup:
    return surface_curve(view, lambda u, v: AC.torus_point(u, v, R, r), us, vs, AC.torus_normal, color=color, width=width,
                         back_opacity=back_opacity)


def sphere_wireframe(view, radius=1.0, lats=(-60, -30, 0, 30, 60), n_lon=6, color=WIRE_COLOR, width=1.2, back_opacity=0.1,
                     outline_color=GREY_A, outline_width=2.0) -> VGroup:
    """經線（大圓）、緯線與輪廓圓；法向量就是位置。"""
    f = lambda u, v: AC.sphere_point(u, v, radius)              # noqa: E731
    nrm = lambda u, v: AC.sphere_point(u, v, 1.0)               # noqa: E731
    s = np.linspace(-PI, PI, 97)
    g = VGroup()
    for u in np.linspace(0, PI, n_lon, endpoint=False):
        g.add(surface_curve(view, f, np.full_like(s, u), s, nrm, color=color, width=width, back_opacity=back_opacity))
    for lat in lats:
        g.add(surface_curve(view, f, s, np.full_like(s, math.radians(lat)), nrm, color=color, width=width, back_opacity=back_opacity))
    g.add(Circle(radius=radius * view.scale, arc_center=view.project(ORIGIN)).set_stroke(outline_color, outline_width))
    return g


def mobius_wireframe(view, w=0.5, R=1.6, n_rulings=24, color=WIRE_COLOR, edge_color=WHITE, core_color=YELLOW, width=1.5,
                     edge_width=3.0, core_width=4.5, back_opacity=0.4, show_core=True) -> VGroup:
    """Möbius 帶（AC.mobius_point，v ∈ [−w, w]）：橫線、邊界（一條閉曲線，u 走兩圈）、中心圓。近半圈實、遠半圈淡。"""
    f = lambda u, v: AC.mobius_point(u, v, R)                    # noqa: E731
    front = lambda u, v: view.depth(np.array([math.cos(u), math.sin(u), 0.0])) > 0   # noqa: E731
    g = VGroup()
    if w > 1e-3:
        for u in np.linspace(0, TAU, n_rulings, endpoint=False):
            g.add(surface_curve(view, f, np.full(5, u), np.linspace(-w, w, 5), front=front, color=color, width=width,
                                back_opacity=back_opacity))
        s = np.linspace(0, 2 * TAU, 193)
        g.add(surface_curve(view, f, s, np.full_like(s, w), front=front, color=edge_color, width=edge_width,
                            back_opacity=back_opacity))
    if show_core:
        s = np.linspace(0, TAU, 97)
        g.add(surface_curve(view, f, s, np.zeros_like(s), front=front, color=core_color, width=core_width,
                            back_opacity=max(back_opacity, 0.5)))
    return g


def rolled_square(view, s, R=1.4, r=0.55, L=4.0, n_u=10, n_v=8, samples=41, color=WIRE_COLOR, width=1.2, back_opacity=0.12,
                  a_color=A_COLOR, b_color=B_COLOR, edge_width=4.0) -> VGroup:
    """正方形捲成環面的中間狀態（AC.roll_point）。a：v = ±π 的兩條邊（s = 1 時黏成一個圓）；b：u = ±π 的兩條邊（s = 2 時黏起來）。"""
    f = lambda u, v: AC.roll_point(u, v, s, R, r, L)             # noqa: E731
    nrm = lambda u, v: AC.surface_normal(f, u, v)                # noqa: E731
    inner_u = np.linspace(-PI, PI, n_u + 1)[1:-1]
    inner_v = np.linspace(-PI, PI, n_v + 1)[1:-1]
    g = surface_wireframe(view, f, nrm, inner_u, inner_v, (-PI, PI), (-PI, PI), samples, color, width, back_opacity)
    t = np.linspace(-PI, PI, samples)
    for v in (-PI, PI):
        g.add(surface_curve(view, f, t, np.full_like(t, v), nrm, color=a_color, width=edge_width, back_opacity=0.35))
    for u in (-PI, PI):
        g.add(surface_curve(view, f, np.full_like(t, u), t, nrm, color=b_color, width=edge_width, back_opacity=0.35))
    return g


def disk_sphere_wireframe(view, s, L=1.6, n_circles=4, n_radii=12, samples=41, color=WIRE_COLOR, width=1.2, back_opacity=0.12,
                          boundary_color=YELLOW, boundary_width=4.0) -> VGroup:
    """D²（半徑 L）往下包住一顆球（AC.disk_to_sphere）：同心圓、半徑線、邊界圓（s 接近 1 時換成一個點）。"""
    f = lambda rho, phi: AC.disk_to_sphere(rho, phi, s, L)                  # noqa: E731
    nrm = lambda rho, phi: AC.disk_to_sphere_normal(rho, phi, s, L)         # noqa: E731
    phis = np.linspace(0, TAU, 97)
    rhos = np.linspace(0, L, samples)
    g = VGroup()
    for k in range(1, n_circles):
        g.add(surface_curve(view, f, np.full_like(phis, L * k / n_circles), phis, nrm, color=color, width=width,
                            back_opacity=back_opacity))
    for ph in np.linspace(0, TAU, n_radii, endpoint=False):
        g.add(surface_curve(view, f, rhos, np.full_like(rhos, ph), nrm, color=color, width=width, back_opacity=back_opacity))
    if s < T_MAX:
        g.add(surface_curve(view, f, np.full_like(phis, L), phis, nrm, color=boundary_color, width=boundary_width,
                            back_opacity=0.4))
    else:
        g.add(Dot(view.project(f(L, 0.0)), radius=0.07, fill_color=boundary_color))
    return g


def cylinder_wireframe(view, radius=1.0, height=1.5, n_side=12, color=WIRE_COLOR, width=1.5, back_opacity=0.15,
                       top_color=WHITE, bottom_color=WHITE, rim_width=3.0) -> VGroup:
    """實心圓柱 D²×I：側面的直線、頂圓（從上面看全部看得到）、底圓（後半被側面擋住）。"""
    side = lambda u, z: AC.cylinder_point(u, z, radius)                     # noqa: E731
    nrm = lambda u, z: np.array([math.cos(u), math.sin(u), 0.0])            # noqa: E731
    up = view.depth(np.array([0.0, 0.0, 1.0])) > 0
    g = VGroup()
    for u in np.linspace(0, TAU, n_side, endpoint=False):
        g.add(surface_curve(view, side, np.full(2, u), np.array([0.0, height]), nrm, color=color, width=width,
                            back_opacity=back_opacity))
    s = np.linspace(0, TAU, 97)
    g.add(surface_curve(view, side, s, np.zeros_like(s), nrm if up else None, color=bottom_color, width=rim_width,
                        back_opacity=back_opacity + 0.15))
    g.add(surface_curve(view, side, s, np.full_like(s, height), None if up else nrm, color=top_color, width=rim_width,
                        back_opacity=back_opacity + 0.15))
    return g


def polyhedron(view, verts, faces, color=WHITE, width=2.5, back_opacity=0.25, fill_color=None, fill_opacity=0.15,
               edge_colors=None) -> VGroup:
    """凸多面體：一條稜只要有一個相鄰面朝觀眾就畫實線。faces 是頂點編號的元組（三角形或四邊形，四邊形用對角線算法向量）。
    edge_colors：{(i, j): 顏色}（i < j）。"""
    V = [np.asarray(v, float) for v in verts]
    c = np.mean(V, axis=0)
    front = []
    for fc in faces:
        P = [V[i] for i in fc]
        n = np.cross(P[1] - P[0], P[2] - P[0]) if len(P) == 3 else np.cross(P[2] - P[0], P[3] - P[1])
        if np.linalg.norm(n) < 1e-9:
            front.append(False)
            continue
        if np.dot(n, np.mean(P, axis=0) - c) < 0:
            n = -n
        front.append(view.depth(n) > 1e-9)
    edges: dict[tuple[int, int], list[int]] = {}
    for k, fc in enumerate(faces):
        for i, j in zip(fc, fc[1:] + fc[:1]):
            if i != j:
                edges.setdefault((min(i, j), max(i, j)), []).append(k)
    fills, lines = VGroup(), VGroup()
    if fill_color is not None:
        for k, fc in enumerate(faces):
            if front[k]:
                fills.add(Polygon(*[view.project(V[i]) for i in fc]).set_fill(fill_color, fill_opacity).set_stroke(width=0))
    for (i, j), fs in edges.items():
        if np.linalg.norm(V[i] - V[j]) < 1e-9:
            continue
        vis = any(front[k] for k in fs)
        col = (edge_colors or {}).get((i, j), color)
        lines.add(Line(view.project(V[i]), view.project(V[j])).set_stroke(col, width, opacity=1.0 if vis else back_opacity))
    return VGroup(fills, lines)


CUBE_FACES = [(0, 1, 3, 2), (4, 5, 7, 6), (0, 1, 5, 4), (2, 3, 7, 6), (0, 2, 6, 4), (1, 3, 7, 5)]   # AC.CUBE_VERTS 的編號 x+2y+4t


def cube_tetra_wireframe(view, s, color=WHITE, width=2.5, back_opacity=0.25, x_color=A_COLOR, y_color=B_COLOR) -> VGroup:
    """立方體 I×I×I（s = 0）→ 聯 I*I = 四面體（s = 1）：底面（t = 0）壓成線段 X（藍），頂面（t = 1）壓成 Y（紅）。"""
    P = [AC.cube_to_tetra(*v, s) for v in AC.CUBE_VERTS]
    ec = {}
    for i, j in AC.CUBE_EDGES:
        ti, tj = AC.CUBE_VERTS[i][2], AC.CUBE_VERTS[j][2]
        ec[(i, j)] = x_color if ti == tj == 0 else (y_color if ti == tj == 1 else color)
    if s > T_MAX:                                     # 完全壓扁時改畫四面體（避免長度 0 的稜）
        T = AC.TETRA_VERTS
        return polyhedron(view, T, AC.TETRA_FACES, color, width, back_opacity, edge_colors={(0, 1): x_color, (2, 3): y_color})
    return polyhedron(view, P, CUBE_FACES, color, width, back_opacity, edge_colors=ec)


def cone_wireframe(view, radius=1.0, height=1.0, double=True, n_lines=12, color=WIRE_COLOR, width=1.5, back_opacity=0.15,
                   base_color=YELLOW, base_width=4.0) -> VGroup:
    """X = S¹ 上的錐 CX（double=False：頂點在 (0, 0, height)）或懸垂 SX（double=True：上下兩個頂點，SS¹ = S²）：
    母線（前實後淡）＋底圓 X（顏色 base_color）。"""
    g = VGroup()
    apexes = [1.0, -1.0] if double else [1.0]
    for sgn in apexes:
        f = lambda u, z, sgn=sgn: np.array([radius * (1 - z) * math.cos(u), radius * (1 - z) * math.sin(u), sgn * height * z])  # noqa: E731
        nrm = lambda u, z, sgn=sgn: np.array([height * math.cos(u), height * math.sin(u), sgn * radius])                       # noqa: E731
        for u in np.linspace(0, TAU, n_lines, endpoint=False):
            g.add(surface_curve(view, f, np.full(2, u), np.array([0.0, 1.0]), nrm, color=color, width=width,
                                back_opacity=back_opacity))
    s = np.linspace(0, TAU, 97)
    base = lambda u, z: np.array([radius * math.cos(u), radius * math.sin(u), 0.0])                            # noqa: E731
    bn = (lambda u, z: np.array([math.cos(u), math.sin(u), 0.0])) if double else (lambda u, z: np.array([height * math.cos(u), height * math.sin(u), radius]))  # noqa: E731
    g.add(surface_curve(view, base, s, np.zeros_like(s), bn, color=base_color, width=base_width, back_opacity=0.35))
    return g


def house_two_rooms(view, W=3.0, D=1.8, H=1.0, s=0.5, color=GREY_A, width=1.8, slab_color=GREY_B, slab_opacity=0.15,
                    tunnel_color=WHITE) -> VGroup:
    """例 0.2「兩房屋子」的示意線框（p. 4 的圖）：盒子 [−W/2, W/2]×[−D/2, D/2]×[0, 2H] 被中板隔成兩間；上隧道（左，z ∈ [H, 2H]）
    從頂板的方洞通到中板的方洞（從外面進下層），下隧道（右，z ∈ [0, H]）從底板通到中板（進上層）；兩面支撐牆在 y = 0 平面，
    把隧道接到側牆。只是示意（胞腔數用書上的 29、51、23）。子物件 [0] 板的填色、[1] 稜線、[2] 隧道。"""
    xl, xr = -W / 4, W / 4
    P = lambda x, y, z: np.array([x, y, z], float)                                                            # noqa: E731

    def rect(z):
        return [P(-W / 2, -D / 2, z), P(W / 2, -D / 2, z), P(W / 2, D / 2, z), P(-W / 2, D / 2, z)]

    def sq(x0, z):
        return [P(x0 - s / 2, -s / 2, z), P(x0 + s / 2, -s / 2, z), P(x0 + s / 2, s / 2, z), P(x0 - s / 2, s / 2, z)]

    fills = VGroup()
    holes = {0.0: [xr], H: [xl, xr], 2 * H: [xl]}
    for z in (0.0, H, 2 * H):
        fills.add(Polygon(*[view.project(p) for p in rect(z)]).set_fill(slab_color, slab_opacity).set_stroke(width=0))
        for x0 in holes[z]:
            fills.add(Polygon(*[view.project(p) for p in sq(x0, z)]).set_fill(BG_COLOR, 1.0).set_stroke(width=0))
    segs = []
    for z in (0.0, H, 2 * H):
        r = rect(z)
        segs += [(r[i], r[(i + 1) % 4]) for i in range(4)]
        for x0 in holes[z]:
            q = sq(x0, z)
            segs += [(q[i], q[(i + 1) % 4]) for i in range(4)]
    for c in rect(0.0):
        segs.append((c, c + P(0, 0, 2 * H)))
    segs += [(P(-W / 2, 0, H), P(xl - s / 2, 0, H)), (P(-W / 2, 0, 2 * H), P(xl - s / 2, 0, 2 * H)), (P(-W / 2, 0, H), P(-W / 2, 0, 2 * H)),
             (P(W / 2, 0, 0), P(xr + s / 2, 0, 0)), (P(W / 2, 0, H), P(xr + s / 2, 0, H)), (P(W / 2, 0, 0), P(W / 2, 0, H))]
    edges = VGroup(*[Line(view.project(a), view.project(b)).set_stroke(color, width) for a, b in segs])
    tunnels = VGroup()
    for x0, z0 in ((xl, H), (xr, 0.0)):
        for c in sq(x0, z0):
            tunnels.add(Line(view.project(c), view.project(c + P(0, 0, H))).set_stroke(tunnel_color, width + 0.6))
    return VGroup(fills, edges, tunnels)


def torus_with_disks(view, n=4, R=1.6, r=0.6, phase=PI / 4, long_v=PI / 2, n_u=16, n_v=10, disk_color=DISK_COLOR,
                     disk_opacity=0.55, long_color=YELLOW, dot_color=WHITE) -> VGroup:
    """例 0.9 的 X：環面線框、n 個經圓盤（填色）、一條經線（v = long_v）與它和圓盤的交點（0 胞腔）。
    子物件：[0] 線框、[1] 圓盤、[2] 經線、[3] 交點。"""
    wire = torus_wireframe(view, R, r, n_u, n_v)
    disks, dots = VGroup(), VGroup()
    vv = np.linspace(0, TAU, 41)
    for k in range(n):
        u = phase + TAU * k / n
        disks.add(Polygon(*[view.project(AC.torus_point(u, v, R, r)) for v in vv[:-1]])
                  .set_fill(disk_color, disk_opacity).set_stroke(GREY_A, 2.0))
        dots.add(Dot(view.project(AC.torus_point(u, long_v, R, r)), radius=0.06, fill_color=dot_color))
    s = np.linspace(0, TAU, 121)
    longitude = curve_on_torus(view, s, np.full_like(s, long_v), long_color, 4.0, 0.3, R, r)
    return VGroup(wire, disks, longitude, dots)


# =============================================================================
# 二、多邊形黏合圖
# =============================================================================
def _arrow_tri(mid, d, size, color) -> Polygon:
    d = np.asarray(d, float)
    d = d / np.linalg.norm(d)
    n = np.array([-d[1], d[0], 0.0])
    tip, base = mid + 0.55 * size * d, mid - 0.45 * size * d
    return Polygon(tip, base + 0.42 * size * n, base - 0.42 * size * n).set_fill(color, 1).set_stroke(color, 1)


class GluingPolygon(VGroup):
    """依邊字黏合的多邊形：角 i 在 start_angle + 2πi/k（逆時針），第 i 條邊從角 i 到角 i+1，箭頭指黏合方向（a⁻¹ 反向）；
    同字母同色；頂點依 AC.vertex_classes 的類上色。start_angle 預設讓最下面的邊水平。"""

    def __init__(self, word, radius=1.6, center=ORIGIN, start_angle=None, curved=None, letter_colors=None,
                 class_colors=None, edge_width=4.0, label_size=30, arrow_size=0.26, dot_radius=0.075, labels=True,
                 label_buff=0.3, **kwargs):
        super().__init__(**kwargs)
        self.word = AC.parse_word(word)
        k = len(self.word)
        self.center_pt = _p3(center)
        if start_angle is None:
            start_angle = -PI / 2 - PI / k
        curved = (k <= 2) if curved is None else curved
        ang = start_angle + TAU * np.arange(k) / k
        self.corners = [self.center_pt + radius * np.array([math.cos(a), math.sin(a), 0.0]) for a in ang]
        palette = letter_colors or LETTER_COLORS
        letters = list(dict.fromkeys(x for x, _ in self.word))
        self.letter_color = {x: palette[i % len(palette)] for i, x in enumerate(letters)}
        self.classes = AC.vertex_classes(self.word)
        cls_of = {c: n for n, cl in enumerate(self.classes) for c in cl}
        ccols = class_colors or CLASS_COLORS
        self.edges, self.arrows, self.labels, self.dots = VGroup(), VGroup(), VGroup(), VGroup()
        self._mids = []
        for i, (x, e) in enumerate(self.word):
            col = self.letter_color[x]
            p, q = self.corners[i], self.corners[(i + 1) % k]
            if curved:
                aa = np.linspace(ang[i], ang[i] + TAU / k, 33)
                pts = [self.center_pt + radius * np.array([math.cos(a), math.sin(a), 0.0]) for a in aa]
                am = ang[i] + PI / k
                mid = self.center_pt + radius * np.array([math.cos(am), math.sin(am), 0.0])
                tan = np.array([-math.sin(am), math.cos(am), 0.0])
                self.edges.add(VMobject().set_points_as_corners(pts).set_stroke(col, edge_width))
            else:
                mid, tan = (p + q) / 2, (q - p)
                self.edges.add(Line(p, q).set_stroke(col, edge_width))
            self._mids.append(mid)
            self.arrows.add(_arrow_tri(mid, tan if e > 0 else -tan, arrow_size, col))
            if labels:
                out = mid - self.center_pt
                out = out / np.linalg.norm(out)
                self.labels.add(Tex(AC.letter_tex(x), font_size=label_size).set_color(col).move_to(mid + label_buff * out))
        for i, c in enumerate(self.corners):
            self.dots.add(Dot(c, radius=dot_radius, fill_color=ccols[cls_of[i] % len(ccols)]).set_stroke(BLACK, 1.0))
        self.add(self.edges, self.arrows, self.labels, self.dots)

    def edge_mid(self, i: int) -> np.ndarray:
        return self._mids[i].copy()


def hue_hex(h: float, s: float = 0.55, v: float = 1.0) -> str:
    """色相 h ∈ [0, 1) → "#RRGGBB"（色環上色用）。"""
    import colorsys
    r, g, b = colorsys.hsv_to_rgb(h % 1.0, s, v)
    return "#%02X%02X%02X" % (round(r * 255), round(g * 255), round(b * 255))


def antipodal_circle(center=ORIGIN, radius=1.0, n_seg=36, width=6.0, chords=3, chord_color=GREY_B, fill_opacity=0.12) -> VGroup:
    """ℝP² ＝ D²／（∂D² 的對蹠點黏起來）：圓盤（淡色）＋邊界圓分成 n_seg 段、顏色以 π 為週期（對蹠的兩段同色）＋chords 條連接
    對蹠點的虛線。子物件 [0] 圓盤、[1] 邊界的色段、[2] 虛線。"""
    c = _p3(center)
    disk = Circle(radius=radius, arc_center=c).set_stroke(width=0).set_fill(BEAD_COLOR, fill_opacity)
    segs = VGroup()
    for j in range(n_seg):
        a0, a1 = TAU * j / n_seg, TAU * (j + 1) / n_seg
        col = hue_hex(((a0 + a1) / 2 % PI) / PI)
        segs.add(VMobject().set_points_as_corners([c + radius * np.array([math.cos(a), math.sin(a), 0.0])
                                                   for a in np.linspace(a0, a1, 6)]).set_stroke(col, width))
    ch = VGroup()
    for j in range(chords):
        a = PI * (j + 0.5) / chords
        d = radius * np.array([math.cos(a), math.sin(a), 0.0])
        ch.add(DashedLine(c + d, c - d, dash_length=0.08).set_stroke(chord_color, 1.5))
    return VGroup(disk, segs, ch)


# =============================================================================
# 三、圖
# =============================================================================
def _cubic(c, n=28) -> list:
    t = np.linspace(0, 1, n)[:, None]
    p0, p1, p2, p3 = (np.asarray(x, float) for x in c)
    return list((1 - t) ** 3 * p0 + 3 * (1 - t) ** 2 * t * p1 + 3 * (1 - t) * t ** 2 * p2 + t ** 3 * p3)


def _loop_ctrl(p, ang, size, spread=0.55) -> list:
    d1 = np.array([math.cos(ang + spread), math.sin(ang + spread), 0.0])
    d2 = np.array([math.cos(ang - spread), math.sin(ang - spread), 0.0])
    return [p, p + 1.3 * size * d1, p + 1.3 * size * d2, p]


def _edge_ctrl(p, q, off) -> list:
    d = q - p
    L = np.linalg.norm(d)
    n = np.array([-d[1], d[0], 0.0]) / max(L, 1e-9)
    return [p, p + d / 3 + off * L * n, p + 2 * d / 3 + off * L * n, q]


class GraphDiagram(VGroup):
    """圖（可有圈、重邊）：pos 是頂點座標（局部），畫在 center + scale·pos。重邊依序彎 0、+bend、−bend…；
    圈畫成水滴，方向 loop_dirs[i]（度；沒給就朝離開圖心的方向，同一點的多個圈錯開）。"""

    def __init__(self, pos, edges, center=ORIGIN, scale=1.0, color=GRAPH_COLOR, width=4.0, vertex_color=WHITE,
                 dot_radius=0.07, loop_size=0.45, loop_dirs=None, bend=0.35, samples=28, **kwargs):
        super().__init__(**kwargs)
        P = np.asarray(pos, float)
        self.P = np.array([_p3(center) + scale * np.array([x, y, 0.0]) for x, y in P])
        self.E = [tuple(e) for e in edges]
        self.samples, self.loop_size = samples, loop_size * scale
        cen = self.P.mean(axis=0)
        seen: dict = {}
        loops_at: dict = {}
        self.C0 = []
        for i, (a, b) in enumerate(self.E):
            if a == b:
                j = loops_at.get(a, 0)
                loops_at[a] = j + 1
                if loop_dirs is not None and loop_dirs[i] is not None:
                    ang = math.radians(loop_dirs[i])
                else:
                    d = self.P[a] - cen
                    base = math.atan2(d[1], d[0]) if np.linalg.norm(d) > 1e-9 else PI / 2
                    ang = base + (j - 0.5 * (sum(1 for x, y in self.E if x == y == a) - 1)) * 1.1
                self.C0.append(_loop_ctrl(self.P[a], ang, self.loop_size))
            else:
                key = (min(a, b), max(a, b))
                j = seen.get(key, 0)
                seen[key] = j + 1
                off = [0, 1, -1, 2, -2][j % 5] * bend * (1 if a < b else -1)
                self.C0.append(_edge_ctrl(self.P[a], self.P[b], off))
        self.edge_mobs = VGroup(*[VMobject().set_points_as_corners(_cubic(c, samples)).set_stroke(color, width) for c in self.C0])
        self.dots = VGroup(*[Dot(p, radius=dot_radius, fill_color=vertex_color) for p in self.P])
        self.add(self.edge_mobs, self.dots)
        self.C1, self.T, self.tree = None, None, []

    def highlight(self, edge_ids, color=ORANGE, width=None):
        for i in edge_ids:
            self.edge_mobs[i].set_stroke(color, width)
        return self

    def collapse_to(self, tree, root=None, loop_base=90.0):
        """準備壓掉 tree（邊的編號）：每個樹的分支縮到它最小編號的頂點（或 root）；其他邊在終點變成均勻散開的圈。"""
        n = len(self.P)
        parent = list(range(n))

        def find(a):
            while parent[a] != a:
                a = parent[a]
            return a

        for i in tree:
            a, b = self.E[i]
            parent[find(a)] = find(b)
        rep = {}
        for v in range(n):
            r = find(v)
            rep[r] = min(rep.get(r, v), v) if root is None or find(root) != r else root
        self.T = np.array([self.P[rep[find(v)]] for v in range(n)])
        self.tree = list(tree)
        rest = [i for i in range(len(self.E)) if i not in set(tree)]
        groups: dict = {}
        for i in rest:
            groups.setdefault(find(self.E[i][0]), []).append(i)
        self.C1 = [None] * len(self.E)
        for g in groups.values():
            for j, i in enumerate(g):
                ang = math.radians(loop_base + 360.0 * j / len(g))
                self.C1[i] = _loop_ctrl(self.T[self.E[i][0]], ang, self.loop_size)
        for i in tree:
            p = self.T[self.E[i][0]]
            self.C1[i] = [p, p, p, p]
        return self

    def set_collapse(self, t: float):
        t = min(max(t, 0.0), T_MAX)
        for i, mob in enumerate(self.edge_mobs):
            c = [(1 - t) * np.asarray(a) + t * np.asarray(b) for a, b in zip(self.C0[i], self.C1[i])]
            if i in self.tree:
                c = [c[0], c[0] + (c[3] - c[0]) / 3, c[0] + 2 * (c[3] - c[0]) / 3, c[3]]
                mob.set_stroke(opacity=min(1.0, 4 * (1 - t)))
            mob.set_points_as_corners(_cubic(c, self.samples))
        for v, d in enumerate(self.dots):
            d.move_to((1 - t) * self.P[v] + t * self.T[v])
        return self


# =============================================================================
# 四、形變收縮
# =============================================================================
class ThickStrokes(VGroup):
    """粗筆畫 → 細筆畫的形變收縮（A001）：時刻 t 的粗筆畫是到細筆畫距離 ≤ (1−t)w 的區域（每一小段畫一個跑道形，先畫外框色、
    再畫填色，聯集的外緣就是外框）；纖維：外緣上的點 B 沿直線滑到 π(B)，時刻 t 從 (1−t)B + tπ(B) 畫到 π(B)。
    子物件：.outline、.body、.fibres、.thin。strokes、w 用局部座標；center、scale 決定畫面位置。"""

    def __init__(self, strokes, w=None, center=ORIGIN, scale=1.0, fill_color=THICK_FILL, edge_color=THICK_EDGE,
                 thin_color=GRAPH_COLOR, fibre_color=FIBRE_COLOR, edge=0.035, thin_width=4.0, fibre_width=1.0, fibres=True,
                 spacing=0.11, cap_pts=7, **kwargs):
        super().__init__(**kwargs)
        self.strokes = [np.asarray(s, float) for s in strokes]
        self.w = AC.LETTER_W if w is None else float(w)
        self.c, self.k, self.edge, self.cap = _p3(center), float(scale), float(edge) / float(scale), int(cap_pts)
        self.segs = [(p, q) for s in self.strokes for p, q in zip(s[:-1], s[1:])]
        self.outline = VGroup(*[VMobject().set_fill(edge_color, 1).set_stroke(width=0) for _ in self.segs])
        self.body = VGroup(*[VMobject().set_fill(fill_color, 1).set_stroke(width=0) for _ in self.segs])
        if fibres:
            self.B, self.Pi = AC.letter_fibres(self.strokes, self.w, spacing)
        else:
            self.B, self.Pi = np.zeros((0, 2)), np.zeros((0, 2))
        self.fibres = VGroup(*[VMobject().set_stroke(fibre_color, fibre_width) for _ in self.B])
        self.thin = VGroup(*[VMobject().set_points_as_corners([self._sc(p) for p in s]).set_stroke(thin_color, thin_width)
                             for s in self.strokes])
        self.add(self.outline, self.body, self.fibres, self.thin)
        self.t = 0.0
        self.set_t(0.0)

    def _sc(self, p) -> np.ndarray:
        return self.c + self.k * np.array([p[0], p[1], 0.0])

    def _stadium(self, p, q, r) -> list:
        d = q - p
        a = math.atan2(d[1], d[0])
        arc1 = [q + r * np.array([math.cos(x), math.sin(x)]) for x in np.linspace(a - PI / 2, a + PI / 2, self.cap)]
        arc2 = [p + r * np.array([math.cos(x), math.sin(x)]) for x in np.linspace(a + PI / 2, a + 1.5 * PI, self.cap)]
        pts = arc1 + arc2
        return [self._sc(x) for x in pts + pts[:1]]

    def set_t(self, t: float):
        self.t = t
        gone = t >= T_MAX                           # 到底了：粗筆畫與纖維只剩看不見的殘影，直接隱藏
        t = min(max(t, 0.0), T_MAX)
        r = (1 - t) * self.w
        for mo, mb, (p, q) in zip(self.outline, self.body, self.segs):
            mo.set_points_as_corners(self._stadium(p, q, r + (1 - t) * self.edge)).set_fill(opacity=0.0 if gone else 1.0)
            mb.set_points_as_corners(self._stadium(p, q, r)).set_fill(opacity=0.0 if gone else 1.0)
        for f, b, pi in zip(self.fibres, self.B, self.Pi):
            f.set_points_as_corners([self._sc((1 - t) * b + t * pi), self._sc(pi)]).set_stroke(opacity=0.0 if gone else 1.0)
        return self

    def set_contract(self, tau: float, point=(0.0, 0.0)):
        """第二段（A001：粗 X → 細 X → 一點）：set_t(1) 之後，細筆畫沿直線縮到 point（局部座標）。
        同一條纖維上的點在第一段結束時已經走到同一點，這一段一起走——路徑會合流，所以不是映射柱的收縮。"""
        tau = min(max(tau, 0.0), T_MAX)
        q = np.asarray(point, float)
        for m, s in zip(self.thin, self.strokes):
            m.set_points_as_corners([self._sc((1 - tau) * p + tau * q) for p in s])
        return self

    def point_at(self, x_local, t: float) -> np.ndarray:
        """局部座標的點 x 在 f_t 下的畫面位置（f_t(x) = (1−t)x + tπ(x)）。"""
        return self._sc(AC.retract(self.strokes, x_local, t))


class TwoHoleRetraction(VGroup):
    """兩洞圓盤沿纖維縮到 θ 圖／8 字／眼鏡（AC.two_hole_fibres(kind)）：外框多邊形填色、兩個洞用背景色蓋掉、纖維、圖。
    .set_t(t)；子物件 .outer、.fibres、.holes、.graph（含頂點 .verts）。"""

    def __init__(self, kind, center=ORIGIN, scale=1.0, fill_color=THICK_FILL, edge_color=THICK_EDGE, hole_color=BG_COLOR,
                 graph_color=GRAPH_COLOR, fibre_color=FIBRE_COLOR, every=2, edge_width=2.5, graph_width=4.5, fibre_width=1.0,
                 dot_radius=0.07, **kwargs):
        super().__init__(**kwargs)
        self.D = D = AC.two_hole_fibres(kind)
        self.c, self.k = _p3(center), float(scale)
        self.outer = VMobject().set_fill(fill_color, 1).set_stroke(edge_color, edge_width)
        self.holes = VGroup(*[VMobject().set_fill(hole_color, 1).set_stroke(edge_color, edge_width) for _ in D["holes"]])
        src = [(D["outer"][i], D["outer_img"][i]) for i in range(0, len(D["outer"]), every)]
        for H, Hi in zip(D["holes"], D["holes_img"]):
            src += [(H[i], Hi[i]) for i in range(0, len(H), every)]
        self.src = src
        self.fibres = VGroup(*[VMobject().set_stroke(fibre_color, fibre_width) for _ in src])
        self.graph = VGroup(*[VMobject().set_points_as_corners([self._sc(p) for p in g]).set_stroke(graph_color, graph_width)
                              for g in D["graph"]])
        self.verts = VGroup(*[Dot(self._sc(v), radius=dot_radius, fill_color=WHITE) for v in D["verts"]])
        self.add(self.outer, self.fibres, self.holes, self.graph, self.verts)
        self.t = 0.0
        self.set_t(0.0)

    def _sc(self, p) -> np.ndarray:
        return self.c + self.k * np.array([p[0], p[1], 0.0])

    def _poly(self, A, B, t) -> list:
        pts = [self._sc((1 - t) * a + t * b) for a, b in zip(A, B)]
        return pts + pts[:1]

    def set_t(self, t: float):
        self.t = t
        t = min(max(t, 0.0), T_MAX)
        self.outer.set_points_as_corners(self._poly(self.D["outer"], self.D["outer_img"], t))
        for m, H, Hi in zip(self.holes, self.D["holes"], self.D["holes_img"]):
            m.set_points_as_corners(self._poly(H, Hi, t))
        for f, (b, p) in zip(self.fibres, self.src):
            f.set_points_as_corners([self._sc((1 - t) * b + t * p), self._sc(p)])
        return self


# =============================================================================
# 五、楔和、項鍊、珠串
# =============================================================================
def bead(center=ORIGIN, r=0.35, color=BEAD_COLOR, width=2.5, fill_opacity=0.18, equator=True) -> VGroup:
    """一顆球（S²）：圓＋赤道（前半實線、後半虛線）。"""
    c = _p3(center)
    g = VGroup(Circle(radius=r, arc_center=c).set_stroke(color, width).set_fill(color, fill_opacity))
    if equator:
        front = [c + np.array([r * math.cos(a), 0.3 * r * math.sin(a), 0.0]) for a in np.linspace(PI, TAU, 25)]
        back = [c + np.array([r * math.cos(a), 0.3 * r * math.sin(a), 0.0]) for a in np.linspace(0, PI, 25)]
        g.add(VMobject().set_points_as_corners(front).set_stroke(color, 0.6 * width))
        g.add(DashedVMobject(VMobject().set_points_as_corners(back), num_dashes=7).set_stroke(color, 0.5 * width, opacity=0.6))
    return g


def necklace(n=4, radius=0.9, center=ORIGIN, color=BEAD_COLOR, dot_color=WHITE, **kw) -> VGroup:
    """例 0.9 的 Y：n 顆球排成一圈、各與左右相切（球半徑 radius·sin(π/n)）。子物件 [0] 球、[1] 切點（0 胞腔）。"""
    c = _p3(center)
    rb = radius * math.sin(PI / n)
    beads, dots = VGroup(), VGroup()
    for k in range(n):
        a = PI / 2 + TAU * k / n
        beads.add(bead(c + radius * np.array([math.cos(a), math.sin(a), 0.0]), rb, color, **kw))
        a2 = a + PI / n
        dots.add(Dot(c + radius * math.cos(PI / n) * np.array([math.cos(a2), math.sin(a2), 0.0]), radius=0.05, fill_color=dot_color))
    return VGroup(beads, dots)


def bead_string(n=4, r=0.35, center=ORIGIN, color=BEAD_COLOR, string_color=WHITE, sag=None, dot_color=WHITE, **kw) -> VGroup:
    """例 0.9 的 Z：一排 n 顆相切的球＋一條繩子從最左端繞到下方再接到最右端。子物件 [0] 球、[1] 繩子、[2] 0 胞腔（切點與繩子兩端）。"""
    c = _p3(center)
    sag = r + 0.4 if sag is None else sag
    xs = (2 * np.arange(n) - (n - 1)) * r
    beads = VGroup(*[bead(c + np.array([x, 0.0, 0.0]), r, color, **kw) for x in xs])
    th = np.linspace(PI, TAU, 49)
    string = VMobject().set_points_as_corners([c + np.array([n * r * math.cos(a), sag * math.sin(a), 0.0]) for a in th])
    string.set_stroke(string_color, 3.0)
    pts = [c + np.array([-n * r, 0.0, 0.0]), c + np.array([n * r, 0.0, 0.0])] + [c + np.array([x + r, 0.0, 0.0]) for x in xs[:-1]]
    dots = VGroup(*[Dot(p, radius=0.05, fill_color=dot_color) for p in pts])
    return VGroup(beads, string, dots)


def _balloon_geom(O, ang, size, spread=0.42):
    """尖端在 O、朝 ang 方向的水滴形（球 S² 在一點黏住的畫法）：外形的點與赤道（靠 O 那一半的扁橢圓弧）的點。"""
    O = _p3(O)
    pts = np.array(_cubic(_loop_ctrl(O, ang, size, spread), 40))
    d = np.array([math.cos(ang), math.sin(ang), 0.0])
    n = np.array([-d[1], d[0], 0.0])
    ax, w = float(((pts - O) @ d).max()), float(np.abs((pts - O) @ n).max())
    c = O + 0.6 * ax * d
    eq = [c + 0.93 * w * math.cos(t) * n + 0.22 * w * math.sin(t) * d for t in np.linspace(PI, TAU, 17)]
    return list(pts), eq


def balloon(O, ang, size=0.5, color=BEAD_COLOR, width=2.5, fill_opacity=0.18, spread=0.42) -> VGroup:
    """在 O 點黏住的一顆球（水滴形＋赤道）；ang 是弧度。[0] 外形、[1] 赤道。"""
    pts, eq = _balloon_geom(O, ang, size, spread)
    return VGroup(VMobject().set_points_as_corners(pts).set_stroke(color, width).set_fill(color, fill_opacity),
                  VMobject().set_points_as_corners(eq).set_stroke(color, 0.6 * width, opacity=0.8))


def bouquet(n_circles=1, n_spheres=4, center=ORIGIN, loop_size=0.9, size=0.5, color=BEAD_COLOR, loop_color=WHITE,
            sphere_dirs=None, loop_dirs=None) -> VGroup:
    """楔和 ⋁S¹ ∨ ⋁S²（例 0.9 的 W）：圓畫成往下的水滴圈、球畫成在楔點黏住的水滴形（方向預設 15°–165° 均分，度）。
    子物件 [0] 圈、[1] 球、[2] 楔點。"""
    O = _p3(center)
    ld = loop_dirs or list(np.linspace(-90 - 25 * (n_circles - 1), -90 + 25 * (n_circles - 1), n_circles))
    sd = sphere_dirs or (list(np.linspace(15, 165, n_spheres)) if n_spheres > 1 else [90])
    loops = VGroup(*[VMobject().set_points_as_corners(_cubic(_loop_ctrl(O, math.radians(a), loop_size, 0.5), 40))
                     .set_stroke(loop_color, 3.5) for a in ld[:n_circles]])
    spheres = VGroup(*[balloon(O, math.radians(a), size, color) for a in sd[:n_spheres]])
    return VGroup(loops, spheres, Dot(O, radius=0.06, fill_color=WHITE))


class BeadsOnCircle(VGroup):
    """例 0.12：圓 S¹ 上 n 個點各黏一顆球（水滴形，朝外）；.set_slide(t) 讓黏貼點沿圓滑到同一點 meet（AC.slide_angles），
    球同時散開成楔和的花束（fan：t = 1 時各球偏離徑向的角度，度）。子物件 .circle、.beads、.dots（黏貼點）。"""

    def __init__(self, n=4, radius=1.0, size=0.5, center=ORIGIN, meet=PI / 2, fan=(-70, 70), circle_color=WHITE,
                 color=BEAD_COLOR, **kwargs):
        super().__init__(**kwargs)
        self.n, self.R, self.size, self.c, self.meet = n, radius, size, _p3(center), meet
        self.fan = np.radians(np.linspace(fan[0], fan[1], n)) if n > 1 else np.zeros(1)
        self.circle = Circle(radius=radius, arc_center=self.c).set_stroke(circle_color, 3.5)
        self.beads = VGroup(*[balloon(self.c, 0.0, size, color) for _ in range(n)])
        self.dots = VGroup(*[Dot(self.c, radius=0.05, fill_color=WHITE) for _ in range(n)])
        self.add(self.circle, self.beads, self.dots)
        self.set_slide(0.0)

    def set_slide(self, t: float):
        t = min(max(t, 0.0), 1.0)
        ang = AC.slide_angles(self.n, t, self.meet)
        order = np.argsort(np.mod(AC.slide_angles(self.n, 0.0, self.meet) - self.meet + PI, TAU))
        spread = np.zeros(self.n)
        spread[order] = t * self.fan
        for b, d, a, s in zip(self.beads, self.dots, ang, spread):
            A = self.c + self.R * np.array([math.cos(a), math.sin(a), 0.0])
            pts, eq = _balloon_geom(A, a + s, self.size)
            b[0].set_points_as_corners(pts)
            b[1].set_points_as_corners(eq)
            d.move_to(A)
        return self


def attach_degree_figure(k: int, center=ORIGIN, radius=0.7, gap=2.2, n_dots=12, slide=0.0, circle_color=WHITE,
                         dot_radius=0.065) -> VGroup:
    """黏貼映射 ∂D² → S¹，e^{iθ} ↦ e^{i(kθ + slide)}（AC.attach_map）：左邊是 D²（邊界上的點依 θ 上色），右邊是 S¹，
    同色的點落在像的位置（k = 0 全擠在一點、k = 2 每個像點有兩個原像）。會動就 always_redraw 改 slide。
    子物件 [0] 圓盤、[1] 圓 S¹、[2] 左邊的點、[3] 右邊的點、[4] 箭頭。"""
    c = _p3(center)
    L, R = c + np.array([-gap / 2, 0.0, 0.0]), c + np.array([gap / 2, 0.0, 0.0])
    disk = Circle(radius=radius, arc_center=L).set_stroke(circle_color, 3.0).set_fill(BEAD_COLOR, 0.15)
    circ = Circle(radius=radius, arc_center=R).set_stroke(circle_color, 3.0)
    th = TAU * np.arange(n_dots) / n_dots
    z = AC.attach_map(k, th, slide)
    cols = [hue_hex(j / n_dots) for j in range(n_dots)]
    ld = VGroup(*[Dot(L + radius * np.array([math.cos(a), math.sin(a), 0.0]), radius=dot_radius, fill_color=col)
                  for a, col in zip(th, cols)])
    rd = VGroup(*[Dot(R + radius * np.array([w.real, w.imag, 0.0]), radius=dot_radius, fill_color=col) for w, col in zip(z, cols)])
    arrow = Arrow(L + np.array([radius + 0.12, 0.0, 0.0]), R - np.array([radius + 0.12, 0.0, 0.0]), buff=0)
    return VGroup(disk, circ, ld, rd, arrow)


# =============================================================================
# 六、χ 計數器
# =============================================================================
_KEEP = object()


class ChiCounter(VGroup):
    """右上角的 χ 計數器：（中文標籤）／χ = 值／（TeX 細目）。self.play(FadeIn(chi))；self.play(chi.change(…))。"""

    def __init__(self, value=None, label=None, detail=None, font_size=34, color=CHI_COLOR, label_size=20, detail_size=26,
                 corner=(6.8, 3.2), min_width=1.8, box_color=GREY_B, **kwargs):
        super().__init__(**kwargs)
        self.cfg = dict(font_size=font_size, color=color, label_size=label_size, detail_size=detail_size,
                        corner=np.array([corner[0], corner[1], 0.0]), min_width=min_width, box_color=box_color)
        self.value, self.label, self.detail = value, label, detail
        self.box, self.label_mob, self.value_mob, self.detail_mob = self._build(value, label, detail)
        self.add(self.box, self.label_mob, self.value_mob, self.detail_mob)

    def _build(self, value, label, detail):
        c = self.cfg
        val = Tex(r"\chi=" + ("?" if value is None else str(value)), font_size=c["font_size"]).set_color(c["color"])
        lab = zh(label, font_size=c["label_size"], color=GREY_A) if label else None
        det = Tex(detail, font_size=c["detail_size"]).set_color(GREY_A) if detail else None
        col = VGroup(*[m for m in (lab, val, det) if m is not None]).arrange(DOWN, buff=0.1)
        w, h = max(col.get_width() + 0.4, c["min_width"]), col.get_height() + 0.3
        box = RoundedRectangle(width=w, height=h, corner_radius=0.12).set_stroke(c["box_color"], 1.5).set_fill(BG_COLOR, 0.85)
        box.move_to(c["corner"] - np.array([w / 2, h / 2, 0.0]))
        col.move_to(box)
        lab = lab if lab is not None else VectorizedPoint(box.get_top())
        det = det if det is not None else VectorizedPoint(box.get_bottom())
        return box, lab, val, det

    def change(self, value=_KEEP, label=_KEEP, detail=_KEEP, run_time: float = 0.8) -> AnimationGroup:
        """換成新的值／標籤／細目（沒給的保留；給 None 表示拿掉）；回傳動畫。"""
        v = self.value if value is _KEEP else value
        lb = self.label if label is _KEEP else label
        dt = self.detail if detail is _KEEP else detail
        box, lab, val, det = self._build(v, lb, dt)
        self.value, self.label, self.detail = v, lb, dt
        return AnimationGroup(Transform(self.box, box), Transform(self.label_mob, lab), Transform(self.value_mob, val),
                              Transform(self.detail_mob, det), run_time=run_time)


# =============================================================================
# 七、空間曲線與紐結（第 1 章）
# =============================================================================
def _seg_cross_2d(P, Q, same):
    """折線 P、Q（2D，M×2、N×2）的交叉點：[(i, t, j, u)]，P[i] + t(P[i+1] − P[i]) = Q[j] + u(…)。same：自交叉（略過相鄰段）。"""
    out = []
    q, s = Q[:-1], Q[1:] - Q[:-1]
    m = len(P) - 1
    for i in range(m):
        p, r = P[i], P[i + 1] - P[i]
        den = r[0] * s[:, 1] - r[1] * s[:, 0]
        ok = np.abs(den) > 1e-14
        qp = q - p
        with np.errstate(divide="ignore", invalid="ignore"):
            t = (qp[:, 0] * s[:, 1] - qp[:, 1] * s[:, 0]) / den
            u = (qp[:, 0] * r[1] - qp[:, 1] * r[0]) / den
        hit = ok & (t >= 0) & (t < 1) & (u >= 0) & (u < 1)
        for j in np.nonzero(hit)[0]:
            if same and (j <= i + 1 or (i == 0 and j == m - 1)):
                continue
            out.append((i, float(t[j]), int(j), float(u[j])))
    return out


def _cut_runs(P2, cuts, gap):
    """沿 2D 折線（閉）的弧長，把 cuts（段號 + t）兩側各 gap/2 拿掉，回傳剩下的幾段點列。"""
    seg = np.linalg.norm(np.diff(P2, axis=0), axis=1)
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    L = cum[-1]
    if not cuts:
        return [P2]
    cs = sorted(cum[int(c)] + (c - int(c)) * seg[int(c)] for c in cuts)
    keep = []
    for k in range(len(cs)):
        a = cs[k] + gap / 2
        b = (cs[k + 1] if k + 1 < len(cs) else cs[0] + L) - gap / 2
        if b > a:
            keep.append((a, b))

    def at(l):
        l = l % L
        i = min(int(np.searchsorted(cum, l, side="right")) - 1, len(seg) - 1)
        f = (l - cum[i]) / max(seg[i], 1e-12)
        return P2[i] + f * (P2[i + 1] - P2[i])

    runs = []
    for a, b in keep:
        pts = [at(a)]
        for l in np.concatenate([cum[1:-1], cum[1:-1] + L]):
            if a < l < b:
                pts.append(at(l))
        pts.append(at(b))
        runs.append(np.array(pts))
    return runs


def knot_diagram(view, curves, colors=None, width=4.0, gap=0.16, opacity=1.0) -> VGroup:
    """3D 閉曲線（N×3，首尾相同）投影成紐結圖：每個交叉點上，depth 較小（離觀眾較遠）的那一股留缺口。"""
    colors = colors or [A_COLOR, B_COLOR, YELLOW, GREEN, WHITE]
    P2 = [np.array([view.project(p)[:2] for p in c]) for c in curves]
    D = [np.array([view.depth(p) for p in c]) for c in curves]
    cuts = [[] for _ in curves]
    for i in range(len(curves)):
        for j in range(i, len(curves)):
            for si, ti, sj, tj in _seg_cross_2d(P2[i], P2[j], i == j):
                di = D[i][si] + ti * (D[i][si + 1] - D[i][si])
                dj = D[j][sj] + tj * (D[j][sj + 1] - D[j][sj])
                if di < dj:
                    cuts[i].append(si + ti)
                else:
                    cuts[j].append(sj + tj)
    out = VGroup()
    for k, P in enumerate(P2):
        g = VGroup()
        for run in _cut_runs(P, cuts[k], gap):
            g.add(VMobject().set_points_as_corners([np.array([x, y, 0.0]) for x, y in run]).set_stroke(colors[k % len(colors)], width, opacity=opacity))
        out.add(g)
    return out


def space_curve(view, pts3, color=WHITE, width=3.0, opacity=1.0) -> VMobject:
    return VMobject().set_points_as_corners([view.project(p) for p in pts3]).set_stroke(color, width, opacity=opacity)


def helix_point(view, s, radius=1.0, pitch=0.5, z0=0.0) -> np.ndarray:
    """螺旋線上參數 s 的點（投影後）：(r cos 2πs, r sin 2πs, z0 + pitch·s)。往下投影到 z0 的圓就是 p: ℝ → S¹。"""
    return view.project(np.array([radius * math.cos(TAU * s), radius * math.sin(TAU * s), z0 + pitch * s]))


def helix_curve(view, s0, s1, radius=1.0, pitch=0.5, z0=0.0, color=GREY_A, width=2.5, back_opacity=0.3,
                per_turn=40) -> VGroup:
    n = max(int(abs(s1 - s0) * per_turn) + 1, 2)
    ss = np.linspace(s0, s1, n)
    pts3 = [np.array([radius * math.cos(TAU * x), radius * math.sin(TAU * x), z0 + pitch * x]) for x in ss]
    flags = [view.depth(np.array([math.cos(TAU * x), math.sin(TAU * x), 0.0])) > 0 for x in ss]
    return _runs(view, pts3, flags, color, width, 1.0, back_opacity)


def base_circle(view, radius=1.0, z=0.0, color=WHITE, width=3.0, back_opacity=0.35, n=73) -> VGroup:
    ss = np.linspace(0, 1, n)
    pts3 = [np.array([radius * math.cos(TAU * x), radius * math.sin(TAU * x), z]) for x in ss]
    flags = [view.depth(np.array([math.cos(TAU * x), math.sin(TAU * x), 0.0])) > 0 for x in ss]
    return _runs(view, pts3, flags, color, width, 1.0, back_opacity)


def helicoid_wireframe(view, s_max=1.2, t0=-1.0, t1=1.0, pitch=0.6, n_rulings=24, n_helices=3, color=WIRE_COLOR, width=1.2,
                       back_opacity=0.15, helix_color=GREY_A) -> VGroup:
    """螺旋面 {(s cos 2πt, s sin 2πt, pitch·t) : 0 < s ≤ s_max}（覆疊 ℝ² − {0}，往下投影）：徑向直線＋幾條螺旋線。"""
    g = VGroup()
    for t in np.linspace(t0, t1, n_rulings + 1):
        a = np.array([0.0, 0.0, pitch * t])
        b = np.array([s_max * math.cos(TAU * t), s_max * math.sin(TAU * t), pitch * t])
        front = view.depth(np.array([math.cos(TAU * t), math.sin(TAU * t), 0.0])) > 0
        g.add(VMobject().set_points_as_corners([view.project(a), view.project(b)]).set_stroke(color, width, opacity=1.0 if front else back_opacity))
    for k in range(1, n_helices + 1):
        g.add(helix_curve(view, t0, t1, s_max * k / n_helices, pitch, 0.0, helix_color, width + 0.4, back_opacity))
    g.add(VMobject().set_points_as_corners([view.project(np.array([0, 0, pitch * t0])), view.project(np.array([0, 0, pitch * t1]))])
          .set_stroke(GREY_B, 1.5, opacity=0.6))
    return g


# =============================================================================
# 八、覆疊圖與 8 字
# =============================================================================
def petal_points(center=ORIGIN, label="a", size=0.8, n=28) -> np.ndarray:
    """8 字的一瓣（a 在左、b 在右），從基點出發繞一圈回到基點；方向＝覆疊圖上邊的方向。"""
    ang = PI if label == "a" else 0.0
    return np.array(_cubic(_loop_ctrl(_p3(center), ang, size, 0.75), n))


def _arrow_mid(pts, size, color) -> Polygon:
    k = len(pts) // 2
    d = np.asarray(pts[k + 1]) - np.asarray(pts[k - 1])
    if np.linalg.norm(d) < 1e-9:
        d = np.array([1.0, 0.0, 0.0])
    return _arrow_tri(np.asarray(pts[k]), d, size, color)


def figure_eight(center=ORIGIN, size=0.8, a_color=A_COLOR, b_color=B_COLOR, width=4.0, arrow_size=0.16, dot_radius=0.08,
                 labels=True, label_size=30) -> VGroup:
    """S¹∨S¹：a 瓣（左、藍）、b 瓣（右、紅），各一個箭頭，基點白點；labels 在瓣外標 a、b。"""
    g = VGroup()
    for lab, col in (("a", a_color), ("b", b_color)):
        pts = petal_points(center, lab, size)
        g.add(VMobject().set_points_as_corners(pts).set_stroke(col, width), _arrow_mid(pts, arrow_size, col))
        if labels:
            far = pts[len(pts) // 2]
            g.add(Tex(lab, font_size=label_size).set_color(col).move_to(far + (LEFT if lab == "a" else RIGHT) * 0.28))
    g.add(Dot(_p3(center), radius=dot_radius, fill_color=WHITE))
    return g


class CoverGraph(VGroup):
    """S¹∨S¹ 的覆疊圖（2-定向圖，p. 57–58）：pos（局部座標）畫在 center + scale·pos；edges = [(v, u, "a"|"b")] 是 v → u 的有向邊；
    基點 base 畫成大黑點（白框）。同一對頂點之間的 k 條邊對稱地彎開；圈畫成水滴（方向 loop_dirs {邊編號: 度}，沒給就朝外）。
    .set_project(t)：t = 1 時每條邊疊到 8 字（eight_center、eight_size）的同名瓣上、頂點都落到 8 字的基點。"""

    def __init__(self, pos, edges, base=0, center=ORIGIN, scale=1.0, a_color=A_COLOR, b_color=B_COLOR, width=3.5,
                 dot_radius=0.06, base_radius=0.1, loop_size=0.38, loop_dirs=None, bend=0.3, arrow_size=0.15, samples=28,
                 eight_center=None, eight_size=0.6, labels=False, label_size=22, **kwargs):
        super().__init__(**kwargs)
        P = np.asarray(pos, float)
        self.P = np.array([_p3(center) + scale * np.array([x, y, 0.0]) for x, y in P])
        self.E = [tuple(e) for e in edges]
        self.colors = {"a": a_color, "b": b_color}
        self.arrow_size, self.samples = arrow_size, samples
        cen = self.P.mean(axis=0)
        mult: dict = {}
        for v, u, _ in self.E:
            if v != u:
                key = (min(v, u), max(v, u))
                mult[key] = mult.get(key, 0) + 1
        seen: dict = {}
        loops_at: dict = {}
        self.C0 = []
        for i, (v, u, lab) in enumerate(self.E):
            if v == u:
                j = loops_at.get(v, 0)
                loops_at[v] = j + 1
                if loop_dirs and i in loop_dirs:
                    ang = math.radians(loop_dirs[i])
                else:
                    d = self.P[v] - cen
                    base_ang = math.atan2(d[1], d[0]) if np.linalg.norm(d) > 1e-9 else PI / 2
                    ang = base_ang + (j - 0.5 * (sum(1 for x, y, _ in self.E if x == y == v) - 1)) * 1.2
                self.C0.append(np.array(_cubic(_loop_ctrl(self.P[v], ang, loop_size * scale), samples)))
            else:
                key = (min(v, u), max(v, u))
                j = seen.get(key, 0)
                seen[key] = j + 1
                k = mult[key]
                offs = [(jj - (k - 1) / 2) * bend for jj in range(k)] if k > 1 else [0.0]
                off = offs[j] * (1 if v < u else -1)
                self.C0.append(np.array(_cubic(_edge_ctrl(self.P[v], self.P[u], off), samples)))
        self.edge_mobs = VGroup(*[VMobject().set_points_as_corners(c).set_stroke(self.colors[e[2]], width) for c, e in zip(self.C0, self.E)])
        self.arrows = VGroup(*[_arrow_mid(c, arrow_size, self.colors[e[2]]) for c, e in zip(self.C0, self.E)])
        self.dots = VGroup(*[Dot(p, radius=base_radius if v == base else dot_radius,
                                 fill_color=WHITE if v != base else BLACK).set_stroke(WHITE, 2.5 if v == base else 0)
                             for v, p in enumerate(self.P)])
        self.labels = VGroup()
        if labels:
            for c, e in zip(self.C0, self.E):
                m = c[len(c) // 2]
                d = c[len(c) // 2 + 1] - c[len(c) // 2 - 1]
                nrm = np.array([-d[1], d[0], 0.0]) / max(np.linalg.norm(d), 1e-9)
                self.labels.add(Tex(e[2], font_size=label_size).set_color(self.colors[e[2]]).move_to(m + 0.2 * nrm))
        self.add(self.edge_mobs, self.arrows, self.dots, self.labels)
        ec = _p3(eight_center) if eight_center is not None else _p3(center)
        self.C1 = [petal_points(ec, e[2], eight_size, samples) for e in self.E]
        self.eight_center = ec

    def edge_points(self, i: int) -> np.ndarray:
        return self.C0[i]

    def set_project(self, t: float):
        t = min(max(t, 0.0), 1.0)
        for i, mob in enumerate(self.edge_mobs):
            pts = (1 - t) * self.C0[i] + t * self.C1[i]
            mob.set_points_as_corners(pts)
            new = _arrow_mid(pts, self.arrow_size, self.colors[self.E[i][2]])
            self.arrows[i].set_points(new.get_points())
        for v, d in enumerate(self.dots):
            d.move_to((1 - t) * self.P[v] + t * self.eight_center)
        if len(self.labels):
            self.labels.set_opacity(1 - t)
        return self


def fractal_tree_mob(levels=4, lam=1 / 3, center=ORIGIN, scale=2.0, grow=None, a_color=A_COLOR, b_color=B_COLOR, width=3.0,
                     stubs=True, dot_radius=0.0) -> VGroup:
    """p. 59 的樹：AP.fractal_tree 的邊（第 k 層線寬遞減）；grow 給了就只畫到第 grow 層（小數部分＝最後一層的邊長出一部分）。"""
    T = AP.fractal_tree(levels, lam)
    grow = levels if grow is None else float(grow)
    c = _p3(center)
    pt = lambda q: c + scale * np.array([q[0], q[1], 0.0])       # noqa: E731
    g = VGroup()
    for u, v, lab, k in T["edges"]:
        if k > grow + 1e-9 and k - 1 >= grow:
            continue
        f = min(1.0, max(0.0, grow - (k - 1)))
        if f <= 0:
            continue
        p, q = pt(T["pos"][u]), pt(T["pos"][v])
        g.add(Line(p, p + f * (q - p)).set_stroke(a_color if lab == "a" else b_color, max(width * (0.78 ** (k - 1)), 0.8)))
        if dot_radius and f >= 1:
            g.add(Dot(q, radius=dot_radius * 0.8 ** k, fill_color=WHITE))
    if stubs and grow >= levels:
        for p, q, lab in T["stubs"]:
            g.add(Line(pt(p), pt(q)).set_stroke(a_color if lab == "a" else b_color, max(width * (0.78 ** levels), 0.8), opacity=0.6))
    if dot_radius:
        g.add(Dot(c, radius=dot_radius, fill_color=WHITE))
    return g


def bipartite_tree_mob(m=2, n=3, depth=3, center=ORIGIN, scale=0.6, a_color=YELLOW, b_color=WHITE, edge_color=GREY_B,
                       width=2.5, dot_radius=0.07) -> VGroup:
    """T_{m,n}（E1.35）：根是 A 型（度 m），放射狀排開；A 型黃點、B 型白點。"""
    T = AP.bipartite_tree(m, n, depth)
    c = _p3(center)
    P = [c + scale * np.array([x, y, 0.0]) for x, y in T["pos"]]
    g = VGroup(VGroup(*[Line(P[T["parent"][v]], P[v]).set_stroke(edge_color, width) for v in range(1, len(P))]),
               VGroup(*[Dot(P[v], radius=dot_radius, fill_color=a_color if T["kind"][v] == "A" else b_color) for v in range(len(P))]))
    return g


def perm_arrows(perm, points, color=YELLOW, width=3.0, bend=0.6, loop_size=0.25, tip=0.14) -> VGroup:
    """纖維上的置換：從 points[i] 到 points[perm[i]] 的彎箭頭（不動點畫小圈＋箭頭）。"""
    g = VGroup()
    P = [_p3(p) for p in points]
    for i, j in enumerate(perm):
        if i == j:
            pts = np.array(_cubic(_loop_ctrl(P[i], 0.0, loop_size), 24))
        else:
            pts = np.array(_cubic(_edge_ctrl(P[i], P[j], bend * (0.5 if abs(i - j) == 1 else 0.35)), 24))
        g.add(VGroup(VMobject().set_points_as_corners(pts).set_stroke(color, width),
                     _arrow_tri(pts[-3], pts[-1] - pts[-4], tip, color).move_to(pts[-3])))
    return g


def lattice_mob(nx=3, ny=2, center=ORIGIN, spacing=0.8, a_color=A_COLOR, b_color=B_COLOR, width=2.5, arrows=True, tree=False,
                tree_width=6.0, dot_radius=0.05, arrow_size=0.12) -> VGroup:
    """ℤ² 的 Cayley 圖（[−nx, nx]×[−ny, ny]）：a 邊往右（藍）、b 邊往上（紅）。tree：把極大樹「x 軸 ∪ 所有直線」加粗（習題 1.A.6）。"""
    c = _p3(center)
    pt = lambda i, j: c + spacing * np.array([i, j, 0.0])        # noqa: E731
    edges, arrs, dots = VGroup(), VGroup(), VGroup()
    for i in range(-nx, nx + 1):
        for j in range(-ny, ny + 1):
            dots.add(Dot(pt(i, j), radius=dot_radius * (2 if i == j == 0 else 1), fill_color=WHITE))
            if i < nx:
                on_tree = tree and j == 0
                edges.add(Line(pt(i, j), pt(i + 1, j)).set_stroke(a_color, tree_width if on_tree else width))
                if arrows:
                    arrs.add(_arrow_tri(0.5 * (pt(i, j) + pt(i + 1, j)), RIGHT, arrow_size, a_color))
            if j < ny:
                edges.add(Line(pt(i, j), pt(i, j + 1)).set_stroke(b_color, tree_width if tree else width))
                if arrows:
                    arrs.add(_arrow_tri(0.5 * (pt(i, j) + pt(i, j + 1)), UP, arrow_size, b_color))
    return VGroup(edges, arrs, dots)


def circle_chain(n=4, center=ORIGIN, r=0.45, a_color=A_COLOR, b_color=B_COLOR, width=3.0, dot_radius=0.05) -> VGroup:
    """ℤ₂*ℤ₂ 的 Cayley 圖：一串相切的圓（每個圓上半 a、下半 b 交替；切點是群元素）。"""
    c = _p3(center)
    g = VGroup()
    x0 = -n * r
    for k in range(n):
        cc = c + np.array([x0 + (2 * k + 1) * r, 0.0, 0.0])
        top = Arc(0, PI, radius=r, arc_center=cc).set_stroke(a_color if k % 2 == 0 else b_color, width)
        bot = Arc(PI, PI, radius=r, arc_center=cc).set_stroke(b_color if k % 2 == 0 else a_color, width)
        g.add(top, bot)
    for k in range(n + 1):
        g.add(Dot(c + np.array([x0 + 2 * k * r, 0.0, 0.0]), radius=dot_radius, fill_color=WHITE))
    return g


# =============================================================================
# 九、道路與正方形
# =============================================================================
class VSquare(VGroup):
    """f·f̄ ≃ c 的同倫 H(s, t) = f(min(2s, 2 − 2s, 1 − t)) 的定義域 I×I：V 從 (0, 1) 到 (½, 0) 到 (1, 1)；
    V 外（左右兩塊）畫直線（H 與 t 無關），V 內畫橫線（H 與 s 無關）。.t_line(t)：高度 t 的水平線（目前這一刻的 h_t）。"""

    def __init__(self, center=ORIGIN, size=2.4, color=WHITE, v_color=YELLOW, hatch_color=GREY_B, n_hatch=7, labels=True, **kwargs):
        super().__init__(**kwargs)
        self._c, self._size = _p3(center), size
        P = self.P
        self.box = Polygon(P(0, 0), P(1, 0), P(1, 1), P(0, 1)).set_stroke(color, 2.5)
        self.v = VMobject().set_points_as_corners([P(0, 1), P(0.5, 0), P(1, 1)]).set_stroke(v_color, 3.5)
        hatch = VGroup()
        for k in range(1, n_hatch):
            s = 0.5 * k / n_hatch
            hatch.add(Line(P(s, 0), P(s, 1 - 2 * s)).set_stroke(hatch_color, 1.5))
            hatch.add(Line(P(1 - s, 0), P(1 - s, 1 - 2 * s)).set_stroke(hatch_color, 1.5))
            t = k / n_hatch
            hatch.add(Line(P((1 - t) / 2, t), P((1 + t) / 2, t)).set_stroke(hatch_color, 1.5, opacity=0.7))
        self.hatch = hatch
        self.add(self.hatch, self.box, self.v)
        if labels:
            self.add(Tex("s", font_size=26).next_to(P(0.5, 0), DOWN, buff=0.12), Tex("t", font_size=26).next_to(P(0, 0.5), LEFT, buff=0.12),
                     Tex(r"f\cdot\bar f", font_size=24).next_to(P(0.5, 0), DOWN, buff=0.45),
                     Tex("c", font_size=26).next_to(P(0.5, 1), UP, buff=0.1))

    def P(self, s, t) -> np.ndarray:
        return self._c + self._size * np.array([s - 0.5, t - 0.5, 0.0])

    def t_line(self, t, color=ORANGE, width=4.0) -> Line:
        t = min(max(t, 0.0), 1.0)
        return Line(self.P(0, t), self.P(1, t)).set_stroke(color, width)


def v_square(center=ORIGIN, size=2.4, **kw) -> VSquare:
    return VSquare(center, size, **kw)


def assoc_graph(center=ORIGIN, size=2.0, color=YELLOW, width=3.5, grid_color=GREY_C, labels=True) -> VGroup:
    """結合律的重新參數化 φ 的圖形（AP.assoc_phi）：過 (0,0)、(½,¼)、(¾,½)、(1,1)，斜率 ½、1、2。"""
    c = _p3(center)
    P = lambda s, t: c + size * np.array([s - 0.5, t - 0.5, 0.0])   # noqa: E731
    g = VGroup(Polygon(P(0, 0), P(1, 0), P(1, 1), P(0, 1)).set_stroke(grid_color, 1.5),
               DashedLine(P(0, 0), P(1, 1)).set_stroke(grid_color, 1.5),
               VMobject().set_points_as_corners([P(x, AP.assoc_phi(x)) for x in (0, 0.5, 0.75, 1)]).set_stroke(color, width))
    for x in (0.5, 0.75):
        g.add(Dot(P(x, AP.assoc_phi(x)), radius=0.05, fill_color=color))
    if labels:
        g.add(Tex(r"\tfrac12", font_size=22).next_to(P(0.5, 0), DOWN, buff=0.1),
              Tex(r"\tfrac34", font_size=22).next_to(P(0.75, 0), DOWN, buff=0.1),
              Tex(r"\tfrac14", font_size=22).next_to(P(0, 0.25), LEFT, buff=0.1),
              Tex(r"\tfrac12", font_size=22).next_to(P(0, 0.5), LEFT, buff=0.1),
              Tex(r"\varphi", font_size=28).set_color(color).move_to(P(0.88, 0.62)))
    return g


def rect_grid(rects, center=ORIGIN, size=3.0, r=None, color=GREY_B, width=1.5, gamma_color=ORANGE, gamma_width=5.0,
              fill_color=TEAL, fill_opacity=0.25, numbers=False, number_size=20) -> VGroup:
    """van Kampen 證明的長方形網格（rects = AP.vk_grid(m, n)）畫在邊長 size 的正方形；r 給了就把 R_1…R_r 塗色並畫 γ_r（AP.vk_gamma）。"""
    c = _p3(center)
    P = lambda s, t: c + size * np.array([s - 0.5, t - 0.5, 0.0])   # noqa: E731
    g = VGroup()
    fills, lines, nums = VGroup(), VGroup(), VGroup()
    for k, (x0, x1, y0, y1) in enumerate(rects):
        rect = Polygon(P(x0, y0), P(x1, y0), P(x1, y1), P(x0, y1)).set_stroke(color, width)
        if r is not None and k < r:
            rect.set_fill(fill_color, fill_opacity)
        lines.add(rect)
        if numbers:
            nums.add(Tex(f"R_{{{k + 1}}}", font_size=number_size).set_color(GREY_A).move_to(P((x0 + x1) / 2, (y0 + y1) / 2)))
    g.add(lines, nums)
    if r is not None:
        g.add(VMobject().set_points_as_corners([P(x, y) for x, y in AP.vk_gamma(rects, r)]).set_stroke(gamma_color, gamma_width))
    return g


# =============================================================================
# 十、字與群
# =============================================================================
class WordBlocks(VGroup):
    """字（AP 的字串：a、b 小寫是生成元，大寫是反元素）畫成一列方塊：a 藍、b 紅；反元素填深色、白字 a^{-1}。.blocks[i] 對應 word[i]。
    消去動畫：AP.reduce_steps(word) 給被消掉的位置對；先 FadeOut 那些方塊，再把剩下的 VGroup(...).animate.arrange(RIGHT, buff=gap)。"""

    def __init__(self, word, center=ORIGIN, size=0.42, gap=0.06, colors=None, font_size=24, **kwargs):
        super().__init__(**kwargs)
        colors = colors or {"a": A_COLOR, "b": B_COLOR, "c": "#83C167", "d": "#F0AC5F"}
        self.word = word
        self.blocks = VGroup()
        for x in word:
            col = colors.get(x.lower(), WHITE)
            sq = Square(size).set_stroke(col, 2.5).set_fill(col, 0.85 if x.islower() else 0.25)
            lab = Tex(x.lower() if x.islower() else x.lower() + r"^{-1}", font_size=font_size if x.islower() else font_size - 4)
            lab.set_color(BLACK if x.islower() else WHITE).move_to(sq)
            self.blocks.add(VGroup(sq, lab))
        if len(word):
            self.blocks.arrange(RIGHT, buff=gap).move_to(_p3(center))
        self.add(self.blocks)


class Pi1Badge(VGroup):
    """右上角的「π₁ 計數器」（位置、大小同 ChiCounter）：（中文標籤）／π₁ = TeX。self.play(badge.change(r"\\mathbb{Z}", "圓"))。"""

    def __init__(self, tex=None, label=None, font_size=32, color=CHI_COLOR, label_size=20, corner=(6.8, 3.2), min_width=1.8,
                 box_color=GREY_B, **kwargs):
        super().__init__(**kwargs)
        self.cfg = dict(font_size=font_size, color=color, label_size=label_size, corner=np.array([corner[0], corner[1], 0.0]),
                        min_width=min_width, box_color=box_color)
        self.tex, self.label = tex, label
        self.box, self.label_mob, self.value_mob = self._build(tex, label)
        self.add(self.box, self.label_mob, self.value_mob)

    def _build(self, tex, label):
        c = self.cfg
        val = Tex(r"\pi_1=" + ("?" if tex is None else tex), font_size=c["font_size"]).set_color(c["color"])
        lab = zh(label, font_size=c["label_size"], color=GREY_A) if label else None
        col = VGroup(*[m for m in (lab, val) if m is not None]).arrange(DOWN, buff=0.1)
        w, h = max(col.get_width() + 0.4, c["min_width"]), col.get_height() + 0.3
        box = RoundedRectangle(width=w, height=h, corner_radius=0.12).set_stroke(c["box_color"], 1.5).set_fill(BG_COLOR, 0.85)
        box.move_to(c["corner"] - np.array([w / 2, h / 2, 0.0]))
        col.move_to(box)
        lab = lab if lab is not None else VectorizedPoint(box.get_top())
        return box, lab, val

    def change(self, tex=_KEEP, label=_KEEP, run_time: float = 0.8) -> AnimationGroup:
        t = self.tex if tex is _KEEP else tex
        lb = self.label if label is _KEEP else label
        box, lab, val = self._build(t, lb)
        self.tex, self.label = t, lb
        return AnimationGroup(Transform(self.box, box), Transform(self.label_mob, lab), Transform(self.value_mob, val), run_time=run_time)


# =============================================================================
# 十一、鏈與邊界（第 2 章）
# =============================================================================
POS_COLOR, NEG_COLOR, ZERO_COLOR = YELLOW, "#FF8C69", GREY_C
C_COLOR = "#83C167"                     # 對角線 c、第三軸
CELL_COLOR = "#3A6EA5"
V_COLOR, W_COLOR = YELLOW, ORANGE       # 頂點 v、w


def _quad_pts(p, q, bend, n=25) -> np.ndarray:
    """p → q 的二次 Bézier（控制點＝中點＋bend·|pq|·左法向量）。"""
    p, q = _p3(p), _p3(q)
    d = q - p
    nrm = np.array([-d[1], d[0], 0.0])
    c = (p + q) / 2 + bend * nrm
    t = np.linspace(0, 1, n)[:, None]
    return (1 - t) ** 2 * p + 2 * (1 - t) * t * c + t ** 2 * q


def _poly(pts, color, width, opacity=1.0) -> VMobject:
    return VMobject().set_points_as_corners([_p3(p) for p in pts]).set_stroke(color, width, opacity=opacity)


class ChainGraph(VGroup):
    """頂點＋有向邊＋標籤（2.0 的 X_1 等）。edges = [(名稱, 起點, 終點, bend)]；pos = {頂點: (x, y)}。"""

    def __init__(self, pos, edges, center=ORIGIN, scale=1.0, color=WHITE, width=4.0, label_size=30, dot_radius=0.08,
                 vertex_labels=True, arrow_size=0.22, label_buff=0.28, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        self.pos = {k: c + scale * _p3(v) for k, v in pos.items()}
        self.color, self.width, self.label_size = color, width, label_size
        self.edge_mobs, self.arrows, self.labels, self.dots, self.coef = {}, {}, {}, {}, {}
        self._pts, self._ends, self._out = {}, {}, {}
        eg, ag, lg, dg, cg = VGroup(), VGroup(), VGroup(), VGroup(), VGroup()
        for (nm, a, b, bend) in edges:
            pts = _quad_pts(self.pos[a], self.pos[b], bend)
            self._pts[nm], self._ends[nm] = pts, (a, b, bend)
            e = _poly(pts, color, width)
            mid = pts[len(pts) // 2]
            tan = pts[len(pts) // 2 + 1] - pts[len(pts) // 2 - 1]
            nrm = np.array([-tan[1], tan[0], 0.0])
            nrm = nrm / (np.linalg.norm(nrm) + 1e-12) * (1 if bend >= 0 else -1)
            self._out[nm] = (mid, nrm)
            arr = _arrow_tri(mid, tan, arrow_size, color)
            lab = Tex(nm, font_size=label_size).set_color(color).move_to(mid + label_buff * nrm)
            self.edge_mobs[nm], self.arrows[nm], self.labels[nm] = e, arr, lab
            self.coef[nm] = VectorizedPoint(mid + 2.0 * label_buff * nrm)
            eg.add(e)
            ag.add(arr)
            lg.add(lab)
            cg.add(self.coef[nm])
        for k, p in self.pos.items():
            d = Dot(p, radius=dot_radius, fill_color=WHITE).set_stroke(BLACK, 1.0)
            self.dots[k] = d
            dg.add(d)
            if vertex_labels:
                side = LEFT if p[0] <= c[0] else RIGHT
                lg.add(Tex(k, font_size=label_size).set_color(GREY_A).next_to(d, side, buff=0.12))
        self.add(eg, ag, dg, lg, cg)

    def edge_points(self, name) -> np.ndarray:
        return self._pts[name].copy()

    def set_chain(self, coeffs: dict, run_time: float = 0.8) -> list:
        """係數 {名稱: 整數}（沒列的當 0）→ 動畫串列：邊與箭頭上色、邊旁顯示係數（±1 只顯示正負號）。"""
        anims = []
        for nm, e in self.edge_mobs.items():
            k = int(coeffs.get(nm, 0))
            col = POS_COLOR if k > 0 else NEG_COLOR if k < 0 else self.color
            anims += [e.animate.set_stroke(col), self.arrows[nm].animate.set_fill(col).set_stroke(col),
                      self.labels[nm].animate.set_color(col)]
            mid, nrm = self._out[nm]
            if k == 0:
                new = VectorizedPoint(self.coef[nm].get_center())
            else:
                txt = ("+" if k > 0 else "-") + ("" if abs(k) == 1 else str(abs(k)))
                new = Tex(txt, font_size=self.label_size - 4).set_color(col).next_to(self.labels[nm], nrm, buff=0.06)
            anims.append(Transform(self.coef[nm], new))
        return anims

    def cell_between(self, e1, e2=None, color=CELL_COLOR, opacity=0.35, bend=None) -> VMobject:
        """e1、e2 兩條同端點的邊圍出的區域（2 胞腔）；e2 = None 時另一側用同端點、彎度 bend 的曲線。"""
        p1 = self._pts[e1]
        if e2 is not None:
            p2 = self._pts[e2]
        else:
            a, b, _ = self._ends[e1]
            p2 = _quad_pts(self.pos[a], self.pos[b], bend)
        return Polygon(*list(p1), *list(p2[::-1])).set_fill(color, opacity).set_stroke(color, 1.5, opacity=0.6)


class DeltaSquare(VGroup):
    """p. 102 的正方形與兩個三角形（AH.SQUARE_DELTA[kind]）：邊 a 藍單箭頭、b 紅雙箭頭、對角線 c 綠；U 左上、L 右下。"""

    def __init__(self, kind="T", center=ORIGIN, size=2.6, width=4.0, arrow_size=0.22, label_size=30, dot_radius=0.08,
                 tri_labels=True, vertex_labels=True, **kwargs):
        super().__init__(**kwargs)
        S = AH.SQUARE_DELTA[kind]
        c = _p3(center)
        P = {k: c + size * (np.array([x, y, 0.0]) - np.array([0.5, 0.5, 0.0])) for k, (x, y) in AH.SQUARE_CORNERS.items()}
        self.corner = P
        cols = {"a": A_COLOR, "b": B_COLOR, "c": C_COLOR}
        self.U = Polygon(*[P[k] for k in S["U"]]).set_fill(A_COLOR, 0.0).set_stroke(width=0)
        self.L = Polygon(*[P[k] for k in S["L"]]).set_fill(B_COLOR, 0.0).set_stroke(width=0)
        self.edge_mobs = {}
        edges, labels = VGroup(), VGroup()
        for (x, p, q) in S["edges"]:
            col = cols[x]
            line = Line(P[p], P[q]).set_stroke(col, width)
            d = P[q] - P[p]
            mid = (P[p] + P[q]) / 2
            u = d / np.linalg.norm(d)
            heads = [_arrow_tri(mid, d, arrow_size, col)]
            if x == "b":
                heads = [_arrow_tri(mid - 0.12 * u, d, arrow_size, col), _arrow_tri(mid + 0.12 * u, d, arrow_size, col)]
            g = VGroup(line, *heads)
            self.edge_mobs.setdefault(x, []).append(g)
            edges.add(g)
            if x == "c":
                spot = 0.72 * P[p] + 0.28 * P[q] + 0.2 * np.array([1.0, -1.0, 0.0]) / math.sqrt(2)
            else:
                out = (mid - c) / np.linalg.norm(mid - c)
                spot = mid + 0.3 * out
            labels.add(Tex(x, font_size=label_size).set_color(col).move_to(spot))
        self.labels = labels
        self.tri_labels = VGroup()
        if tri_labels:
            for nm, T in (("U", S["U"]), ("L", S["L"])):
                self.tri_labels.add(Tex(nm, font_size=label_size).set_color(GREY_A).move_to(np.mean([P[k] for k in T], axis=0)))
        self.dots, vl = VGroup(), VGroup()
        for k, p in P.items():
            vn = S["vnames"][k]
            col = V_COLOR if vn == "v" else W_COLOR
            dot = Dot(p, radius=dot_radius, fill_color=col).set_stroke(BLACK, 1.0)
            self.dots.add(dot)
            if vertex_labels:
                vl.add(Tex(vn, font_size=label_size - 6).set_color(col).move_to(p + 0.28 * (p - c) / np.linalg.norm(p - c)))
        self.add(self.U, self.L, edges, labels, self.tri_labels, self.dots, vl)


class OrientedSimplex(VGroup):
    """單形 [v_0, …, v_n]（n ≤ 3；pts 是畫面座標）：每條邊 v_i → v_j（i < j）中點一個箭頭；頂點標籤 labels（TeX）。"""

    def __init__(self, pts, labels=None, color=WHITE, width=3.5, arrow_size=0.2, label_size=28, dot_radius=0.07,
                 label_buff=0.3, back_edges=(), back_opacity=0.35, **kwargs):
        super().__init__(**kwargs)
        self.pts = [_p3(p) for p in pts]
        n = len(self.pts) - 1
        c = np.mean(self.pts, axis=0)
        self.edges, self.dots, self.vlabels = {}, VGroup(), VGroup()
        eg = VGroup()
        for i in range(n + 1):
            for j in range(i + 1, n + 1):
                op = back_opacity if (i, j) in back_edges else 1.0
                p, q = self.pts[i], self.pts[j]
                g = VGroup(Line(p, q).set_stroke(color, width, opacity=op), _arrow_tri((p + q) / 2, q - p, arrow_size, color).set_opacity(op))
                self.edges[(i, j)] = g
                eg.add(g)
        labels = labels if labels is not None else [f"v_{i}" for i in range(n + 1)]
        for p, lab in zip(self.pts, labels):
            self.dots.add(Dot(p, radius=dot_radius, fill_color=WHITE).set_stroke(BLACK, 1.0))
            d = p - c
            d = d / (np.linalg.norm(d) + 1e-9)
            self.vlabels.add(Tex(lab, font_size=label_size).set_color(GREY_A).move_to(p + label_buff * d))
        self.add(eg, self.dots, self.vlabels)

    def face(self, *idx, color=YELLOW, opacity=0.3) -> Polygon:
        return Polygon(*[self.pts[i] for i in idx]).set_fill(color, opacity).set_stroke(color, 2.0)


# =============================================================================
# 十二、矩陣
# =============================================================================
class MatrixMob(VGroup):
    """整數矩陣：方括號、列名（左）、行名（上）。.cells[i][j]；.set_values(M2) → 動畫串列。"""

    def __init__(self, M, row_labels=None, col_labels=None, center=ORIGIN, font_size=34, col_gap=0.75, row_gap=0.55,
                 color=WHITE, label_color=GREY_A, bracket_color=GREY_A, label_size=None, **kwargs):
        super().__init__(**kwargs)
        M = [list(r) for r in M]
        self.nr, self.nc = len(M), len(M[0])
        self.font_size, self.color = font_size, color
        self.xy = [[np.array([(j - (self.nc - 1) / 2) * col_gap, ((self.nr - 1) / 2 - i) * row_gap, 0.0]) for j in range(self.nc)]
                   for i in range(self.nr)]
        self.cells = [[Tex(str(M[i][j]), font_size=font_size).set_color(color).move_to(self.xy[i][j]) for j in range(self.nc)]
                      for i in range(self.nr)]
        self.values = M
        xl, xr = -self.nc / 2 * col_gap, self.nc / 2 * col_gap
        yt, yb = self.nr / 2 * row_gap, -self.nr / 2 * row_gap
        hook = 0.12
        self.brackets = VGroup(_poly([(xl + hook, yt), (xl, yt), (xl, yb), (xl + hook, yb)], bracket_color, 2.5),
                               _poly([(xr - hook, yt), (xr, yt), (xr, yb), (xr - hook, yb)], bracket_color, 2.5))
        ls = label_size or font_size - 6
        self.row_labels = VGroup(*[Tex(t, font_size=ls).set_color(label_color).move_to(np.array([xl - 0.38, self.xy[i][0][1], 0.0]))
                                   for i, t in enumerate(row_labels or [])])
        self.col_labels = VGroup(*[Tex(t, font_size=ls).set_color(label_color).move_to(np.array([self.xy[0][j][0], yt + 0.3, 0.0]))
                                   for j, t in enumerate(col_labels or [])])
        self.add(self.brackets, *[c for row in self.cells for c in row], self.row_labels, self.col_labels)
        self.shift(_p3(center))

    def set_values(self, M2, color=YELLOW, run_time: float = 0.8) -> list:
        anims = []
        for i in range(self.nr):
            for j in range(self.nc):
                v = M2[i][j]
                if v != self.values[i][j]:
                    new = Tex(str(v), font_size=self.font_size).set_color(color).move_to(self.cells[i][j].get_center())
                    anims.append(Transform(self.cells[i][j], new, run_time=run_time))
                else:
                    anims.append(self.cells[i][j].animate.set_color(self.color))
        self.values = [list(r) for r in M2]
        return anims

    def row_box(self, i, color=YELLOW) -> Mobject:
        return SurroundingRectangle(VGroup(*self.cells[i]), buff=0.1).set_stroke(color, 2.5)

    def col_box(self, j, color=YELLOW) -> Mobject:
        return SurroundingRectangle(VGroup(*[r[j] for r in self.cells]), buff=0.1).set_stroke(color, 2.5)


# =============================================================================
# 十三、正合序列與交換圖
# =============================================================================
class CDGrid(VGroup):
    """TeX 格子圖：entries[r][c]（None 空格）；同列相鄰非空格之間畫 →；h_labels {(r, c): TeX}；v_arrows [(r, c, TeX, "down"|"up")]。"""

    def __init__(self, entries, h_labels=None, v_arrows=(), center=ORIGIN, h_buff=1.5, v_buff=1.2, font_size=32,
                 label_size=24, color=WHITE, arrow_color=GREY_A, thickness=2.5, **kwargs):
        super().__init__(**kwargs)
        nr, nc = len(entries), max(len(r) for r in entries)
        self.nodes, self.h, self.v = {}, {}, {}
        nodes, arrows, labels = VGroup(), VGroup(), VGroup()
        for r, row in enumerate(entries):
            for c, t in enumerate(row):
                if t is None:
                    continue
                p = np.array([(c - (nc - 1) / 2) * h_buff, ((nr - 1) / 2 - r) * v_buff, 0.0])
                m = Tex(t, font_size=font_size).set_color(color).move_to(p)
                self.nodes[(r, c)] = m
                nodes.add(m)
        for r, row in enumerate(entries):
            cs = [c for c, t in enumerate(row) if t is not None]
            for a, b in zip(cs, cs[1:]):
                A, B = self.nodes[(r, a)], self.nodes[(r, b)]
                ar = Arrow(A.get_right(), B.get_left(), buff=0.12, thickness=thickness, fill_color=arrow_color)
                self.h[(r, a)] = ar
                arrows.add(ar)
                if h_labels and (r, a) in h_labels and h_labels[(r, a)]:
                    labels.add(Tex(h_labels[(r, a)], font_size=label_size).set_color(arrow_color).next_to(ar, UP, buff=0.05))
        for (r, c, t, d) in v_arrows:
            A, B = self.nodes[(r, c)], self.nodes[(r + 1, c)]
            s, e = (A.get_bottom(), B.get_top()) if d == "down" else (B.get_top(), A.get_bottom())
            ar = Arrow(s, e, buff=0.1, thickness=thickness, fill_color=arrow_color)
            self.v[(r, c)] = ar
            arrows.add(ar)
            if t:
                labels.add(Tex(t, font_size=label_size).set_color(arrow_color).next_to(ar, RIGHT, buff=0.05))
        self.node_group, self.arrow_group, self.label_group = nodes, arrows, labels
        self.add(nodes, arrows, labels)
        self.shift(_p3(center))

    def node(self, r, c) -> Mobject:
        return self.nodes[(r, c)]

    def harrow(self, r, c) -> Mobject:
        return self.h[(r, c)]

    def varrow(self, r, c) -> Mobject:
        return self.v[(r, c)]

    def zigzag(self, path, color=YELLOW, width=5.0) -> VMobject:
        return _poly([self.nodes[rc].get_center() for rc in path], color, width)


def exact_row(texs, labels=None, center=ORIGIN, h_buff=1.5, **kw) -> CDGrid:
    """一列正合序列：texs = ["0", r"\\mathbb{Z}", …]；labels = [第 0 支箭頭的標籤, …]（None 不標）。"""
    hl = {(0, i): l for i, l in enumerate(labels or []) if l}
    return CDGrid([list(texs)], hl, (), center, h_buff, **kw)


def five_lemma(center=ORIGIN, h_buff=1.5, v_buff=1.5, **kw) -> CDGrid:
    top = ["A", "B", "C", "D", "E"]
    bot = ["A'", "B'", "C'", "D'", "E'"]
    hl = {(0, 0): "i", (0, 1): "j", (0, 2): "k", (0, 3): r"\ell", (1, 0): "i'", (1, 1): "j'", (1, 2): "k'", (1, 3): r"\ell'"}
    va = [(0, c, g, "down") for c, g in enumerate([r"\alpha", r"\beta", r"\gamma", r"\delta", r"\varepsilon"])]
    return CDGrid([top, bot], hl, va, center, h_buff, v_buff, **kw)


def ses_grid(center=ORIGIN, n="n", h_buff=1.5, v_buff=1.4, **kw) -> CDGrid:
    """鏈複形的短正合序列：兩列 0 → A_n → B_n → C_n → 0、0 → A_{n−1} → B_{n−1} → C_{n−1} → 0，中間的 ∂ 往下。
    連接同態的之字：grid.zigzag([(0, 3), (0, 2), (1, 2), (1, 1)])（c → b → ∂b → a）。"""
    m = f"{n}-1"
    rows = [["0", f"A_{{{n}}}", f"B_{{{n}}}", f"C_{{{n}}}", "0"], ["0", f"A_{{{m}}}", f"B_{{{m}}}", f"C_{{{m}}}", "0"]]
    hl = {(0, 1): "i", (0, 2): "j", (1, 1): "i", (1, 2): "j"}
    va = [(0, c, r"\partial", "down") for c in (1, 2, 3)]
    return CDGrid(rows, hl, va, center, h_buff, v_buff, **kw)


# =============================================================================
# 十四、稜柱與重心細分
# =============================================================================
PRISM_COLORS = [A_COLOR, B_COLOR, C_COLOR, ORANGE]
TETRA_FACES = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]


def prism_mob(view, n=2, explode=0.0, colors=None, width=2.5, fill_opacity=0.18, back_opacity=0.25) -> VGroup:
    """Δⁿ×I 切成 n+1 塊 [v_0..v_i, w_i..w_n]（AH.prism_tetra）；n = 1 平面（x, 高度），n = 2 立體（x, y, 高度）。explode：各塊往外推的比例。"""
    cols = colors or PRISM_COLORS
    T = AH.prism_tetra(n)
    allc = np.mean(np.vstack(T), axis=0)
    out = VGroup()
    for i, S in enumerate(T):
        off = explode * (S.mean(axis=0) - allc)
        P = S + off
        if n == 1:
            pts = [view.project(np.array([p[0], 0.0, p[1]])) for p in P]
            out.add(VGroup(Polygon(*pts).set_fill(cols[i], fill_opacity + 0.1).set_stroke(cols[i], width)))
        else:
            out.add(polyhedron(view, [np.array([p[0], p[1], p[2]]) for p in P], TETRA_FACES, color=cols[i], width=width,
                               back_opacity=back_opacity, fill_color=cols[i], fill_opacity=fill_opacity))
    out.pieces = list(out)
    return out


def subdivision_mob(level=1, center=ORIGIN, size=3.0, color=GREY_B, width=1.5, outline_color=WHITE, outline_width=3.0) -> VGroup:
    """等邊三角形（邊長 size，重心在 center）重心細分 level 次；所有小三角形的邊合成一個 VMobject。"""
    base = AH.EQ_TRIANGLE - np.array([0.5, math.sqrt(3) / 6])
    c = _p3(center)
    segs = set()
    for S in AH.subdivide([base], level):
        for i in range(3):
            p, q = tuple(np.round(S[i], 9)), tuple(np.round(S[(i + 1) % 3], 9))
            segs.add((min(p, q), max(p, q)))
    inner = VMobject()
    for p, q in sorted(segs):
        inner.start_new_path(c + size * _p3(p))
        inner.add_line_to(c + size * _p3(q))
    inner.set_stroke(color, width)
    outline = Polygon(*[c + size * _p3(p) for p in base]).set_stroke(outline_color, outline_width).set_fill(opacity=0)
    return VGroup(inner, outline)


# =============================================================================
# 十五、立方體、透鏡、角球面、曲面、圓上的映射
# =============================================================================
AXIS_COLORS = [A_COLOR, C_COLOR, B_COLOR]          # 垂直於 x（A）、y（C）、z（B）的面


def cube_gluing(view, kind="T3", size=2.0, color=WHITE, width=2.5, back_opacity=0.25, marker_width=5.0, marker=0.55) -> VGroup:
    """立方體 [−1, 1]³（邊長 size）＋三對面的 L 形記號：−面上的記號經黏貼映射到 +面上的記號（AH.cube_marker）。"""
    s = size / 2
    V = [s * np.array([(i & 1) * 2 - 1, ((i >> 1) & 1) * 2 - 1, ((i >> 2) & 1) * 2 - 1], float) for i in range(8)]
    box = polyhedron(view, V, CUBE_FACES, color=color, width=width, back_opacity=back_opacity)
    out = VGroup(box)
    out.markers = []
    for ax in range(3):
        g = VGroup()
        for pts, sgn in zip(AH.cube_marker(kind, ax, marker), (-1, 1)):
            nrm = np.zeros(3)
            nrm[ax] = sgn
            op = 1.0 if view.depth(nrm) > 1e-9 else back_opacity + 0.1
            P = [view.project(s * p) for p in pts]
            g.add(VGroup(_poly(P, AXIS_COLORS[ax], marker_width, op), _arrow_tri(P[-1], P[-1] - P[-2], 0.22, AXIS_COLORS[ax]).set_opacity(op)))
        out.markers.append(g)
        out.add(g)
    return out


class LensMob(VGroup):
    """透鏡 L_{ℓ/m}：兩片球冠 z = ±h(1 − ρ²)（邊緣半徑 radius），邊緣圓上 m 個點；上面 (rho, theta0) 的點黏到下面 (rho, theta0 + 2πℓ/m)。"""

    def __init__(self, view, m=7, l=2, radius=1.6, height=0.7, rho=0.55, theta0=0.3, color=WIRE_COLOR, width=1.5,
                 dot_color=YELLOW, pair_color=ORANGE, **kwargs):
        super().__init__(**kwargs)
        self.view, self.m, self.l, self.R, self.H = view, m, l, radius, height

        def f(sign):
            return lambda r, t: np.array([radius * r * math.cos(t), radius * r * math.sin(t), sign * height * (1 - r * r)])

        def nrm(sign):
            return lambda r, t: np.array([2 * height * r * math.cos(t) / radius, 2 * height * r * math.sin(t) / radius, sign * 1.0])

        rs = np.linspace(0, 1, 25)
        caps = VGroup()
        for k in range(m):
            t = TAU * k / m
            caps.add(surface_curve(view, f(1), rs, np.full_like(rs, t), normal=nrm(1), color=color, width=width, back_opacity=0.25))
            caps.add(surface_curve(view, f(-1), rs, np.full_like(rs, t), normal=nrm(-1), color=color, width=width, back_opacity=0.15,
                                   front_opacity=0.55))
        ts = np.linspace(0, TAU, 97)
        rim = VMobject().set_points_as_corners([view.project(np.array([radius * math.cos(t), radius * math.sin(t), 0.0])) for t in ts])
        rim.set_stroke(WHITE, 2.5)
        self.rim_dots = VGroup(*[Dot(view.project(np.array([radius * math.cos(TAU * k / m), radius * math.sin(TAU * k / m), 0.0])),
                                     radius=0.05, fill_color=dot_color) for k in range(m)])
        self.top_dot = Dot(self.point(rho, theta0, 1), radius=0.08, fill_color=pair_color)
        self.bottom_dot = Dot(self.point(rho, AH.lens_partner(m, l, theta0), -1), radius=0.08, fill_color=pair_color).set_opacity(0.8)
        self.caps, self.rim = caps, rim
        self.add(caps, rim, self.rim_dots, self.top_dot, self.bottom_dot)

    def point(self, rho, theta, sign) -> np.ndarray:
        return self.view.project(np.array([self.R * rho * math.cos(theta), self.R * rho * math.sin(theta), sign * self.H * (1 - rho * rho)]))


def _ellipse_pts(c, rx, ry, a0=0.0, a1=TAU, n=49, rot=0.0) -> list:
    out = []
    for t in np.linspace(a0, a1, n):
        x, y = rx * math.cos(t), ry * math.sin(t)
        out.append(_p3(c) + np.array([x * math.cos(rot) - y * math.sin(rot), x * math.sin(rot) + y * math.cos(rot), 0.0]))
    return out


def _clasp(c, s, ang, depth, color, width) -> VGroup:
    """兩個互扣的環（大小 s、方向 ang）；depth > 1 時每個環的外端再長一對更小的環。"""
    u = np.array([math.cos(ang), math.sin(ang), 0.0])
    c = _p3(c)
    g = VGroup()
    c1, c2 = c - 0.32 * s * u, c + 0.32 * s * u
    g.add(_poly(_ellipse_pts(c1, 0.45 * s, 0.22 * s, rot=ang), color, width))
    # 第二個環垂直方向，前半畫實、穿過第一個環的地方留缺口
    pts = _ellipse_pts(c2, 0.45 * s, 0.22 * s, rot=ang + PI / 2)
    g.add(_poly(pts[:20], color, width), _poly(pts[26:], color, width))
    if depth > 1:
        for cc, a in ((c1 - 0.45 * s * u, ang + PI * 0.75), (c2 + 0.45 * s * np.array([-u[1], u[0], 0.0]), ang + PI * 0.25)):
            g.add(_clasp(cc + 0.3 * s * np.array([math.cos(a), math.sin(a), 0.0]), 0.5 * s, a, depth - 1, color, 0.8 * width))
    return g


def horned_sphere(levels=2, center=ORIGIN, size=1.0, color=WHITE, width=3.0, ball_color=GREY_B) -> VGroup:
    """角球面示意：下方的球、兩支往上彎的角、角尖互扣的環（levels 代，每代變小）。"""
    c = _p3(center)
    ball = Circle(radius=1.1 * size).move_to(c + DOWN * 0.6 * size).set_stroke(ball_color, width)
    eq = _poly(_ellipse_pts(c + DOWN * 0.6 * size, 1.1 * size, 0.25 * size, PI, TAU), ball_color, 1.2, 0.6)
    horns = VGroup()
    for sgn in (-1, 1):
        base = c + np.array([sgn * 0.7 * size, 0.2 * size, 0.0])
        tip = c + np.array([sgn * 0.42 * size, 1.55 * size, 0.0])
        ctrl = c + np.array([sgn * 1.4 * size, 1.3 * size, 0.0])
        t = np.linspace(0, 1, 30)[:, None]
        horns.add(_poly((1 - t) ** 2 * base + 2 * (1 - t) * t * ctrl + t ** 2 * tip, color, width))
        base2 = c + np.array([sgn * 0.3 * size, 0.45 * size, 0.0])
        ctrl2 = c + np.array([sgn * 0.75 * size, 1.15 * size, 0.0])
        tip2 = c + np.array([sgn * 0.3 * size, 1.25 * size, 0.0])
        horns.add(_poly((1 - t) ** 2 * base2 + 2 * (1 - t) * t * ctrl2 + t ** 2 * tip2, color, width))
    clasp = _clasp(c + UP * 1.45 * size, 0.7 * size, 0.0, levels, YELLOW, width) if levels > 0 else VGroup()
    return VGroup(ball, eq, horns, clasp)


class GenusSurface(VGroup):
    """虧格 g 曲面的平面示意（外框＋g 個洞）；迴圈用方法產生：alpha(i) 洞下方的經圓、alpha_top(i) 洞上方、beta(i) 繞洞、gamma(i) 洞 i 與 i+1 之間的分隔圓。"""

    def __init__(self, g=3, center=ORIGIN, width=7.0, height=2.4, color=WHITE, stroke=3.0, **kwargs):
        super().__init__(**kwargs)
        self.g, self.c, self.W, self.Hh = g, _p3(center), width, height
        self.xs = [self.c[0] + (i - (g - 1) / 2) * width / g for i in range(g)]
        outline = RoundedRectangle(width=width, height=height, corner_radius=height / 2).move_to(self.c).set_stroke(color, stroke)
        holes = VGroup()
        for x in self.xs:
            hc = np.array([x, self.c[1], 0.0])
            r = 0.22 * width / g
            holes.add(_poly(_ellipse_pts(hc + 0.08 * height * UP, r, 0.16 * height, PI * 1.12, PI * 1.88, 25), color, stroke))
            holes.add(_poly(_ellipse_pts(hc - 0.02 * height * UP, 0.7 * r, 0.09 * height, PI * 0.15, PI * 0.85, 21), color, stroke))
        self.outline, self.holes = outline, holes
        self.add(outline, holes)

    def _merid(self, x, y0, y1, color, width):
        c = np.array([x, (y0 + y1) / 2, 0.0])
        ry = abs(y1 - y0) / 2
        front = _poly(_ellipse_pts(c, 0.09 * self.W / self.g, ry, -PI / 2, PI / 2, 25), color, width)
        back = DashedVMobject(_poly(_ellipse_pts(c, 0.09 * self.W / self.g, ry, PI / 2, 1.5 * PI, 25), color, width), num_dashes=8)
        return VGroup(front, back.set_stroke(color, 0.6 * width, opacity=0.7))

    def alpha(self, i, color=A_COLOR, width=4.0) -> VGroup:
        return self._merid(self.xs[i], self.c[1] - self.Hh / 2, self.c[1] - 0.12 * self.Hh, color, width)

    def alpha_top(self, i, color=A_COLOR, width=4.0) -> VGroup:
        return self._merid(self.xs[i], self.c[1] + 0.2 * self.Hh, self.c[1] + self.Hh / 2, color, width)

    def beta(self, i, color=B_COLOR, width=4.0) -> VMobject:
        return _poly(_ellipse_pts(np.array([self.xs[i], self.c[1] + 0.02 * self.Hh, 0.0]), 0.36 * self.W / self.g, 0.3 * self.Hh), color, width)

    def gamma(self, i, color=YELLOW, width=4.0) -> VGroup:
        x = (self.xs[i] + self.xs[i + 1]) / 2
        return self._merid(x, self.c[1] - self.Hh / 2, self.c[1] + self.Hh / 2, color, width)


def circle_map_figure(F, y, center=ORIGIN, radius=1.1, gap=3.4, color=WHITE, width=3.0, pos_color=GREEN, neg_color=RED,
                      y_color=YELLOW, dot_radius=0.09, label_size=26) -> VGroup:
    """S¹ → S¹（F：角度的提升）：左圓是定義域、原像點依局部度數上色並標 ±1；右圓是值域、y 點黃；中間一支箭頭。"""
    c = _p3(center)
    L, R = c + LEFT * gap / 2, c + RIGHT * gap / 2
    dom = Circle(radius=radius).move_to(L).set_stroke(color, width)
    tgt = Circle(radius=radius).move_to(R).set_stroke(color, width)
    pre = AH.preimages(F, y)
    dots, signs = VGroup(), VGroup()
    for th, s in pre:
        u = np.array([math.cos(th), math.sin(th), 0.0])
        col = pos_color if s > 0 else neg_color
        dots.add(Dot(L + radius * u, radius=dot_radius, fill_color=col))
        signs.add(Tex("+1" if s > 0 else "-1", font_size=label_size).set_color(col).move_to(L + (radius + 0.35) * u))
    yd = Dot(R + radius * np.array([math.cos(y), math.sin(y), 0.0]), radius=dot_radius + 0.02, fill_color=y_color)
    arrow = Arrow(L + RIGHT * (radius + 0.25), R - RIGHT * (radius + 0.25), buff=0, thickness=2.5)
    g = VGroup(dom, tgt, arrow, dots, signs, yd)
    g.domain, g.target, g.pre_dots, g.signs, g.y_dot, g.preimages = dom, tgt, dots, signs, yd, pre
    return g


class CircleComplex(VGroup):
    """S¹ 的 N 邊形單純結構：頂點（角度 offset + 2πk/N）與弧。.vertex(k)、.star(k, color)。"""

    def __init__(self, N=6, radius=1.2, center=ORIGIN, color=WHITE, width=3.0, dot_color=YELLOW, dot_radius=0.06, offset=PI / 2,
                 **kwargs):
        super().__init__(**kwargs)
        self.N, self.R, self.c, self.offset = N, radius, _p3(center), offset
        self.arc = Circle(radius=radius).move_to(self.c).set_stroke(color, width)
        self.dots = VGroup(*[Dot(self.vertex(k), radius=dot_radius, fill_color=dot_color) for k in range(N)])
        self.add(self.arc, self.dots)

    def angle(self, k) -> float:
        return self.offset + TAU * k / self.N

    def vertex(self, k) -> np.ndarray:
        a = self.angle(k)
        return self.c + self.R * np.array([math.cos(a), math.sin(a), 0.0])

    def star(self, k, color=ORANGE, width=8.0, open_star=False) -> VMobject:
        a0, a1 = self.angle(k - 1), self.angle(k + 1)
        if open_star:
            e = 0.02
            a0, a1 = a0 + e, a1 - e
        return _poly([self.c + self.R * np.array([math.cos(t), math.sin(t), 0.0]) for t in np.linspace(a0, a1, 25)], color, width, 0.8)


# =============================================================================
# 十六、H_* 牌子
# =============================================================================
class HBadge(VGroup):
    """右上角的「H_* 牌子」（位置、大小同 Pi1Badge）：（中文標籤）／H_* = TeX。self.play(badge.change(新 TeX, 新標籤))。"""

    def __init__(self, tex=None, label=None, prefix=r"H_*=", font_size=30, color=CHI_COLOR, label_size=20, corner=(6.8, 3.2),
                 min_width=1.8, box_color=GREY_B, **kwargs):
        super().__init__(**kwargs)
        self.cfg = dict(font_size=font_size, color=color, label_size=label_size, corner=np.array([corner[0], corner[1], 0.0]),
                        min_width=min_width, box_color=box_color, prefix=prefix)
        self.tex, self.label = tex, label
        self.box, self.label_mob, self.value_mob = self._build(tex, label)
        self.add(self.box, self.label_mob, self.value_mob)

    def _build(self, tex, label):
        c = self.cfg
        val = Tex(c["prefix"] + ("?" if tex is None else tex), font_size=c["font_size"]).set_color(c["color"])
        lab = zh(label, font_size=c["label_size"], color=GREY_A) if label else None
        col = VGroup(*[m for m in (lab, val) if m is not None]).arrange(DOWN, buff=0.1)
        w, h = max(col.get_width() + 0.4, c["min_width"]), col.get_height() + 0.3
        box = RoundedRectangle(width=w, height=h, corner_radius=0.12).set_stroke(c["box_color"], 1.5).set_fill(BG_COLOR, 0.85)
        box.move_to(c["corner"] - np.array([w / 2, h / 2, 0.0]))
        col.move_to(box)
        lab = lab if lab is not None else VectorizedPoint(box.get_top())
        return box, lab, val

    def change(self, tex=_KEEP, label=_KEEP, run_time: float = 0.8) -> AnimationGroup:
        t = self.tex if tex is _KEEP else tex
        lb = self.label if label is _KEEP else label
        box, lab, val = self._build(t, lb)
        self.tex, self.label = t, lb
        return AnimationGroup(Transform(self.box, box), Transform(self.label_mob, lab), Transform(self.value_mob, val), run_time=run_time)


# =============================================================================
# 十七、上鏈（第 3 章；數學在 utils/at_cohomology.py，記作 ACo）
# =============================================================================
HEIGHT_COLOR = YELLOW
TREE_COLOR = "#83C167"
MISS_COLOR = RED
FRONT_COLOR, BACK_COLOR = A_COLOR, B_COLOR


def _val_color(k):
    return POS_COLOR if k > 0 else NEG_COLOR if k < 0 else ZERO_COLOR


def _unit(v) -> np.ndarray:
    v = np.asarray(v, float)
    return v / (np.linalg.norm(v) + 1e-12)


class CochainGraph(ChainGraph):
    """ChainGraph（參數相同）＋上鏈：頂點上的高度（0 上鏈）、邊上的值（1 上鏈 ψ），樹邊加粗、樹外的邊閃紅。"""

    def __init__(self, pos, edges, **kwargs):
        super().__init__(pos, edges, **kwargs)
        self.hmob = {}
        hg = VGroup()
        for k, d in self.dots.items():
            ph = VectorizedPoint(d.get_center() + UP * 0.34)
            self.hmob[k] = ph
            hg.add(ph)
        self.add(hg)

    def set_heights(self, values: dict, color=HEIGHT_COLOR, run_time: float = 0.8) -> list:
        anims = []
        for k, v in values.items():
            new = Tex(str(int(v)), font_size=self.label_size).set_color(color).move_to(self.dots[k].get_center() + UP * 0.36)
            anims.append(Transform(self.hmob[k], new, run_time=run_time))
        return anims

    def set_values(self, values: dict, run_time: float = 0.8) -> list:
        anims = []
        for nm, e in self.edge_mobs.items():
            if nm not in values:
                continue
            k = int(values[nm])
            col = _val_color(k)
            anims += [e.animate.set_stroke(col), self.arrows[nm].animate.set_fill(col).set_stroke(col),
                      self.labels[nm].animate.set_color(col)]
            new = Tex(str(k), font_size=self.label_size - 4).set_color(col).next_to(self.labels[nm], RIGHT, buff=0.1)
            anims.append(Transform(self.coef[nm], new, run_time=run_time))
        return anims

    def tree_edges(self, names, color=TREE_COLOR) -> list:
        return [self.edge_mobs[nm].animate.set_stroke(color, self.width * 1.7) for nm in names]

    def flash_edges(self, names, color=MISS_COLOR) -> list:
        return [a for nm in names for a in (self.edge_mobs[nm].animate.set_stroke(color, self.width * 1.7),
                                             self.arrows[nm].animate.set_fill(color).set_stroke(color))]


class ValuedTriangle(VGroup):
    """p. 189：三角形 [v_0, v_1, v_2] 的邊值 (ψ01, ψ12, ψ02) 與橫截弧（|值| 條弧穿過那條邊；兩條邊之間的弧數 (|x_a|+|x_b|−|x_c|)/2，繞著共同頂點）。"""

    def __init__(self, pts, values, labels=None, color=WHITE, arc_color=YELLOW, value_size=28, arc_width=2.5, label_size=26,
                 **kwargs):
        super().__init__(**kwargs)
        self.simplex = OrientedSimplex(pts, labels, color=color, label_size=label_size)
        P = self.simplex.pts
        xs = {"01": int(values[0]), "12": int(values[1]), "02": int(values[2])}
        ends = {"01": (0, 1), "12": (1, 2), "02": (0, 2)}
        c = np.mean(P, axis=0)
        self.value_labels = VGroup()
        for key, (i, j) in ends.items():
            mid = (P[i] + P[j]) / 2
            self.value_labels.add(Tex(str(xs[key]), font_size=value_size).set_color(_val_color(xs[key]))
                                  .move_to(mid + 0.34 * _unit(mid - c)))
        ab = {k: abs(v) for k, v in xs.items()}
        pairs = {("01", "12"): 1, ("01", "02"): 0, ("12", "02"): 2}          # 共同頂點
        self.arcs = VGroup()
        for (e1, e2), v in pairs.items():
            e3 = ({"01", "12", "02"} - {e1, e2}).pop()
            cnt = (ab[e1] + ab[e2] - ab[e3]) // 2
            for r in range(1, cnt + 1):
                pts2 = []
                for e in (e1, e2):
                    i, j = ends[e]
                    other = j if i == v else i
                    pts2.append(P[v] + r / (ab[e] + 1) * (P[other] - P[v]))
                A, B = pts2
                M = (A + B) / 2
                C = P[v] + 1.4 * (M - P[v])
                t = np.linspace(0, 1, 21)[:, None]
                curve = (1 - t) ** 2 * A + 2 * (1 - t) * t * C + t ** 2 * B
                self.arcs.add(_poly(curve, arc_color, arc_width))
        self.add(self.simplex, self.value_labels, self.arcs)


class TriGrid(VGroup):
    """n×m 格子，每格沿 (i,j)–(i+1,j+1) 切成兩個三角形（與 ACo.torus_grid 同一個剖分）。torus=True：邊界畫環面的黏合記號，
    頂點 (i, j) 的鍵取 mod (n, m)。.vertex(i, j)、.heights(f)、.level_curves(f)、.cocycle_curve(edges)。"""

    def __init__(self, n=3, m=None, size=3.0, center=ORIGIN, torus=False, color=GREY_B, width=2.0, dot_radius=0.05,
                 outline_color=WHITE, arrow_size=0.2, **kwargs):
        super().__init__(**kwargs)
        m = m or n
        self.n, self.m, self.torus = n, m, torus
        self.h = size / max(n, m)
        c = _p3(center)
        self.origin = c - np.array([n * self.h / 2, m * self.h / 2, 0.0])
        lines = VGroup()
        for i in range(n + 1):
            lines.add(Line(self.vertex(i, 0), self.vertex(i, m)).set_stroke(color, width))
        for j in range(m + 1):
            lines.add(Line(self.vertex(0, j), self.vertex(n, j)).set_stroke(color, width))
        for i in range(n):
            for j in range(m):
                lines.add(Line(self.vertex(i, j), self.vertex(i + 1, j + 1)).set_stroke(color, width * 0.8))
        self.lines = lines
        self.dots = VGroup(*[Dot(self.vertex(i, j), radius=dot_radius, fill_color=WHITE) for i in range(n + 1) for j in range(m + 1)])
        self.marks = VGroup()
        if torus:
            for x in (0, n):
                p, q = self.vertex(x, 0), self.vertex(x, m)
                self.marks.add(Line(p, q).set_stroke(A_COLOR, width * 2), _arrow_tri((p + q) / 2, q - p, arrow_size, A_COLOR))
            for y in (0, m):
                p, q = self.vertex(0, y), self.vertex(n, y)
                u = _unit(q - p)
                mid = (p + q) / 2
                self.marks.add(Line(p, q).set_stroke(B_COLOR, width * 2),
                               _arrow_tri(mid - 0.1 * u, q - p, arrow_size, B_COLOR), _arrow_tri(mid + 0.1 * u, q - p, arrow_size, B_COLOR))
        else:
            self.marks.add(Rectangle(width=n * self.h, height=m * self.h).move_to(c).set_stroke(outline_color, width * 1.5))
        self.add(lines, self.marks, self.dots)

    def vertex(self, i, j) -> np.ndarray:
        return self.origin + np.array([i * self.h, j * self.h, 0.0])

    def key(self, i, j):
        return (i % self.n, j % self.m) if self.torus else (i, j)

    def triangles(self):
        for i in range(self.n):
            for j in range(self.m):
                yield ((i, j), (i + 1, j), (i + 1, j + 1))
                yield ((i, j), (i, j + 1), (i + 1, j + 1))

    def heights(self, f: dict, color=HEIGHT_COLOR, font_size=22, offset=(-0.15, 0.15)) -> VGroup:
        g = VGroup()
        off = np.array([offset[0], offset[1], 0.0])
        for i in range(self.n + 1):
            for j in range(self.m + 1):
                k = self.key(i, j)
                if k in f:
                    g.add(Tex(str(int(f[k])), font_size=font_size).set_color(color).move_to(self.vertex(i, j) + off))
        return g

    def level_curves(self, f: dict, color=ORANGE, width=4.0) -> VGroup:
        """高度 f（頂點鍵 → 整數）的等高線：在每個三角形裡，半整數 c + 1/2 穿過的兩條邊上的點連起來。"""
        g = VGroup()
        for tri in self.triangles():
            vals = [f[self.key(*v)] for v in tri]
            P = [self.vertex(*v) for v in tri]
            for c in range(int(min(vals)), int(max(vals))):
                lev = c + 0.5
                pts = []
                for a, b in ((0, 1), (1, 2), (0, 2)):
                    if (vals[a] - lev) * (vals[b] - lev) < 0:
                        t = (lev - vals[a]) / (vals[b] - vals[a])
                        pts.append(P[a] + t * (P[b] - P[a]))
                if len(pts) == 2:
                    g.add(Line(pts[0], pts[1]).set_stroke(color, width))
        return g

    def cocycle_curve(self, edges, color=YELLOW, width=5.0) -> VGroup:
        """ℤ₂ 上閉鏈的橫截曲線：edges = 穿過的邊（頂點鍵的 frozenset，ACo.grid_curve_edges）；每個三角形裡連兩條被穿過的邊的中點。"""
        g = VGroup()
        for tri in self.triangles():
            mids = []
            for a, b in ((0, 1), (1, 2), (0, 2)):
                if frozenset({self.key(*tri[a]), self.key(*tri[b])}) in edges:
                    mids.append((self.vertex(*tri[a]) + self.vertex(*tri[b])) / 2)
            if len(mids) == 2:
                g.add(Line(mids[0], mids[1]).set_stroke(color, width))
        return g


# =============================================================================
# 十八、對偶鏈複形
# =============================================================================
class ArrowRow(VGroup):
    """一列 TeX 與箭頭（reverse=True 時箭頭向左）。.flip() → [動畫]：箭頭原地轉 π（鏈複形 → 上鏈複形），標籤換成 flip_labels。"""

    def __init__(self, texs, labels=None, center=ORIGIN, h_buff=1.5, reverse=False, font_size=32, label_size=24, color=WHITE,
                 arrow_color=GREY_A, thickness=2.5, flip_labels=None, **kwargs):
        super().__init__(**kwargs)
        N = len(texs)
        self.label_size, self.arrow_color, self.flip_labels = label_size, arrow_color, flip_labels
        self.nodes = [Tex(t, font_size=font_size).set_color(color).move_to(np.array([(i - (N - 1) / 2) * h_buff, 0.0, 0.0]))
                      for i, t in enumerate(texs)]
        self.arrows, self.labels = [], []
        for i in range(N - 1):
            A, B = self.nodes[i], self.nodes[i + 1]
            s, e = (B.get_left(), A.get_right()) if reverse else (A.get_right(), B.get_left())
            ar = Arrow(s, e, buff=0.12, thickness=thickness, fill_color=arrow_color)
            self.arrows.append(ar)
            lt = (labels or [None] * (N - 1))[i]
            lab = Tex(lt, font_size=label_size).set_color(arrow_color).next_to(ar, UP, buff=0.05) if lt else VectorizedPoint(ar.get_top())
            self.labels.append(lab)
        self.add(*self.nodes, *self.arrows, *self.labels)
        self.shift(_p3(center))

    def flip(self, run_time: float = 1.0) -> list:
        anims = [Rotate(a, PI, about_point=a.get_center(), run_time=run_time) for a in self.arrows]
        if self.flip_labels:
            for lab, ar, t in zip(self.labels, self.arrows, self.flip_labels):
                if t:
                    anims.append(Transform(lab, Tex(t, font_size=self.label_size).set_color(self.arrow_color).next_to(ar, UP, buff=0.05),
                                           run_time=run_time))
        return anims


# =============================================================================
# 十九、杯積、環
# =============================================================================
def _face_mob(pts, idx, color, width, opacity):
    if len(idx) == 1:
        return Dot(pts[idx[0]], radius=0.11, fill_color=color)
    g = VGroup()
    if len(idx) >= 3:
        for tri in itertools.combinations(idx, 3):
            g.add(Polygon(*[pts[i] for i in tri]).set_fill(color, opacity).set_stroke(width=0))
    for a, b in itertools.combinations(idx, 2):
        g.add(Line(pts[a], pts[b]).set_stroke(color, width))
    return g


def front_back(simplex, k, front_color=FRONT_COLOR, back_color=BACK_COLOR, width=8.0, opacity=0.3) -> VGroup:
    """OrientedSimplex 的前面 [v_0..v_k]（front_color）與後面 [v_k..v_n]（back_color）：回傳 VGroup(前, 後)。"""
    P = simplex.pts
    n = len(P) - 1
    return VGroup(_face_mob(P, list(range(k + 1)), front_color, width, opacity), _face_mob(P, list(range(k, n + 1)), back_color, width, opacity))


class CupTable(VGroup):
    """杯積表：row_labels × col_labels，entries[i][j] 是 TeX（"0"、r"\\gamma" …）；左上角放 corner（預設 ⌣）。.cell(i, j)、.box(i, j)。"""

    def __init__(self, row_labels, col_labels, entries, center=ORIGIN, cell_w=1.1, cell_h=0.6, font_size=30, corner=r"\smile",
                 color=WHITE, label_color=GREY_A, line_color=GREY_B, **kwargs):
        super().__init__(**kwargs)
        R, C = len(row_labels), len(col_labels)
        self.cell_w, self.cell_h = cell_w, cell_h
        self.xs = [(c - C / 2) * cell_w for c in range(C + 1)]
        self.ys = [(R / 2 - r) * cell_h for r in range(R + 1)]
        self.cells = [[Tex(entries[i][j], font_size=font_size).set_color(color).move_to(np.array([self.xs[j + 1], self.ys[i + 1], 0.0]))
                       for j in range(C)] for i in range(R)]
        self.rows = VGroup(*[Tex(t, font_size=font_size).set_color(label_color).move_to(np.array([self.xs[0], self.ys[i + 1], 0.0]))
                             for i, t in enumerate(row_labels)])
        self.cols = VGroup(*[Tex(t, font_size=font_size).set_color(label_color).move_to(np.array([self.xs[j + 1], self.ys[0], 0.0]))
                             for j, t in enumerate(col_labels)])
        self.corner = Tex(corner, font_size=font_size).set_color(label_color).move_to(np.array([self.xs[0], self.ys[0], 0.0]))
        x0, x1 = self.xs[0] - cell_w / 2, self.xs[-1] + cell_w / 2
        y0, y1 = self.ys[-1] - cell_h / 2, self.ys[0] + cell_h / 2
        xm, ym = self.xs[0] + cell_w / 2, self.ys[0] - cell_h / 2
        self.grid = VGroup(Line([x0, ym, 0], [x1, ym, 0]).set_stroke(line_color, 2), Line([xm, y0, 0], [xm, y1, 0]).set_stroke(line_color, 2))
        self.add(self.grid, self.corner, self.rows, self.cols, *[c for r in self.cells for c in r])
        self.shift(_p3(center))

    def cell(self, i, j) -> Mobject:
        return self.cells[i][j]

    def box(self, i, j, color=YELLOW) -> Mobject:
        return Rectangle(width=self.cell_w * 0.92, height=self.cell_h * 0.88).move_to(self.cells[i][j].get_center()).set_stroke(color, 3)


class RingLadder(VGroup):
    """環的梯子：labels[i]（TeX）放在高度 degrees[i]·unit，相鄰兩格之間一支往上的箭頭（標 arrow_label）；左邊維數刻度。"""

    def __init__(self, labels, degrees, center=ORIGIN, unit=0.5, arrow_label=r"\smile\alpha", font_size=32, color=WHITE,
                 arrow_color=GREY_A, tick_color=GREY_B, tick_size=22, x_tick=-1.1, label_size=22, **kwargs):
        super().__init__(**kwargs)
        self.rungs = [Tex(t, font_size=font_size).set_color(color).move_to(np.array([0.0, d * unit, 0.0])) for t, d in zip(labels, degrees)]
        self.arrows, self.arrow_labels = [], []
        for a, b in zip(self.rungs, self.rungs[1:]):
            ar = Arrow(a.get_top(), b.get_bottom(), buff=0.08, thickness=2.0, fill_color=arrow_color)
            self.arrows.append(ar)
            lab = Tex(arrow_label, font_size=label_size).set_color(arrow_color).next_to(ar, RIGHT, buff=0.08) if arrow_label else VectorizedPoint(ar.get_center())
            self.arrow_labels.append(lab)
        self.ticks = VGroup(*[Tex(str(d), font_size=tick_size).set_color(tick_color).move_to(np.array([x_tick, d * unit, 0.0])) for d in degrees])
        lo, hi = min(degrees) * unit, max(degrees) * unit
        self.axis = Line([x_tick + 0.3, lo - 0.2, 0], [x_tick + 0.3, hi + 0.2, 0]).set_stroke(tick_color, 1.5)
        self.add(self.axis, self.ticks, *self.rungs, *self.arrows, *self.arrow_labels)
        self.move_to(_p3(center))


class PascalMod2(VGroup):
    """Pascal 三角形 mod 2 的第 0..rows 列：每列兩個 VMobject（奇數格實心 odd_color、偶數格淡色）；.row(n)、.row_box(n)。"""

    def __init__(self, rows=16, center=ORIGIN, cell=0.18, odd_color=YELLOW, even_color=GREY_C, even_opacity=0.3, gap=0.14, **kwargs):
        super().__init__(**kwargs)
        self.cell, self.nrows = cell, rows
        self._rows = []
        s = cell * (1 - gap) / 2
        for n in range(rows + 1):
            odd, even = VMobject(), VMobject()
            has = {True: False, False: False}
            for k in range(n + 1):
                x, y = (k - n / 2) * cell, -n * cell
                tgt = odd if math.comb(n, k) % 2 else even
                has[tgt is odd] = True
                tgt.start_new_path(np.array([x - s, y - s, 0.0]))
                for px, py in ((x + s, y - s), (x + s, y + s), (x - s, y + s), (x - s, y - s)):
                    tgt.add_line_to(np.array([px, py, 0.0]))
            odd.set_fill(odd_color, 1.0).set_stroke(width=0)
            even.set_fill(even_color, even_opacity).set_stroke(width=0)
            row = VGroup(*[m for m, ok in ((odd, has[True]), (even, has[False])) if ok])
            self._rows.append(row)
        self.add(*self._rows)
        self.move_to(_p3(center))

    def row(self, n) -> VGroup:
        return self._rows[n]

    def row_box(self, n, color=GREEN, buff=0.04) -> Mobject:
        return SurroundingRectangle(self._rows[n], buff=buff).set_stroke(color, 2.5)


class ConedPolygon(VGroup):
    """多邊形錐到中心（E3.7、E3.9、E3.31 的 Δ 結構，資料取 ACo.PolygonComplex(word)）：GluingPolygon＋徑向邊（中心 → 角，箭頭）＋
    三角形 .tris[k]（填色 0，可 animate.set_fill）＋ .sign_labels（ε_k = ±）。.arc(support, k_from, k_to)：E3.7 的弧（虛線）。"""

    def __init__(self, word, radius=1.8, center=ORIGIN, radial_color=GREY_B, radial_width=2.0, sign_size=26, label_size=28,
                 arrow_size=0.22, radial_arrow=0.14, show_signs=False, **kwargs):
        super().__init__(**kwargs)
        self.word = [(str(x), int(e)) for x, e in word]
        self.P = ACo.PolygonComplex(self.word)
        K = len(self.word)
        self.c = _p3(center)
        self.K = K
        ang = -PI / 2 - PI / K + TAU * np.arange(K) / K                 # 同 GluingPolygon：最下面的邊水平
        cs = [self.c + radius * np.array([math.cos(a), math.sin(a), 0.0]) for a in ang]
        self.corners = cs
        letters = list(dict.fromkeys(x for x, _ in self.word))
        self.letter_color = {x: LETTER_COLORS[i % len(LETTER_COLORS)] for i, x in enumerate(letters)}
        edges, arrows, labels, dots = VGroup(), VGroup(), VGroup(), VGroup()
        self._mids = []
        for k, (x, e) in enumerate(self.word):
            col = self.letter_color[x]
            p, q = cs[k], cs[(k + 1) % K]
            mid = (p + q) / 2
            self._mids.append(mid)
            edges.add(Line(p, q).set_stroke(col, 4.0))
            arrows.add(_arrow_tri(mid, (q - p) if e > 0 else (p - q), arrow_size, col))
            labels.add(Tex(AC.letter_tex(x), font_size=label_size).set_color(col).move_to(mid + 0.3 * _unit(mid - self.c)))
        for j in range(K):
            cc = CLASS_COLORS[(self.P.corner_class[j] - 1) % len(CLASS_COLORS)]
            dots.add(Dot(cs[j], radius=0.075, fill_color=cc).set_stroke(BLACK, 1.0))
        self.poly = VGroup(edges, arrows, labels, dots)
        self.edges, self.arrows, self.labels, self.dots = edges, arrows, labels, dots
        self.tris = VGroup(*[Polygon(self.c, cs[k], cs[(k + 1) % K]).set_fill(CELL_COLOR, 0.0).set_stroke(width=0) for k in range(K)])
        self.radials = VGroup()
        for j in range(K):
            self.radials.add(VGroup(Line(self.c, cs[j]).set_stroke(radial_color, radial_width),
                                    _arrow_tri(self.c + 0.55 * (cs[j] - self.c), cs[j] - self.c, radial_arrow, radial_color)))
        self.sign_labels = VGroup()
        for k in range(K):
            mid = (cs[k] + cs[(k + 1) % K]) / 2
            sgn = "+" if self.P.signs[k] > 0 else "-"
            self.sign_labels.add(Tex(sgn, font_size=sign_size).set_color(POS_COLOR if self.P.signs[k] > 0 else NEG_COLOR)
                                 .move_to(self.c + 0.42 * (mid - self.c)))
        self.center_dot = Dot(self.c, radius=0.07, fill_color=WHITE).set_stroke(BLACK, 1.0)
        self.add(self.tris, self.radials, self.poly, self.center_dot)
        if show_signs:
            self.add(self.sign_labels)

    def corner(self, j) -> np.ndarray:
        return self.corners[j % self.K].copy()

    def edge_mid(self, k) -> np.ndarray:
        return self._mids[k % self.K].copy()

    def radial_mid(self, j, t=0.6) -> np.ndarray:
        return self.c + t * (self.corner(j) - self.c)

    def arc(self, support, k_from, k_to, color=YELLOW, width=3.5, t=0.62, dashed=True) -> VMobject:
        """從第 k_from 條邊的中點，依逆時針經過 support 裡的角（徑向邊上離中心 t 的點），到第 k_to 條邊的中點。"""
        order = sorted(support, key=lambda j: (j - k_from) % self.K)
        pts = [self.edge_mid(k_from)] + [self.radial_mid(j, t) for j in order] + [self.edge_mid(k_to)]
        pts = [self.c + 0.98 * (p - self.c) for p in pts]
        curve = VMobject().set_points_smoothly([_p3(p) for p in pts]).set_stroke(color, width)
        return DashedVMobject(curve, num_dashes=18).set_stroke(color, width) if dashed else curve


# =============================================================================
# 二十、定向、對偶胞腔、其他
# =============================================================================
class OrientationMark(VGroup):
    """局部定向的小圓箭頭：sign = +1 逆時針、−1 順時針。.mirrored() 回傳同位置、反方向的新物件（配 Transform）。"""

    def __init__(self, center=ORIGIN, radius=0.25, sign=1, color=YELLOW, width=3.0, tip=0.14, **kwargs):
        super().__init__(**kwargs)
        self.cfg = dict(radius=radius, color=color, width=width, tip=tip)
        self.sign = 1 if sign > 0 else -1
        c = _p3(center)
        a0 = PI / 2 - self.sign * 0.35
        span = self.sign * 1.6 * PI
        arc = Arc(start_angle=a0, angle=span, radius=radius, arc_center=c).set_stroke(color, width)
        a1 = a0 + span
        end = c + radius * np.array([math.cos(a1), math.sin(a1), 0.0])
        tan = self.sign * np.array([-math.sin(a1), math.cos(a1), 0.0])
        self.add(arc, _arrow_tri(end, tan, tip, color))
        self.center_pt = c

    def mirrored(self) -> "OrientationMark":
        return OrientationMark(self.get_center(), sign=-self.sign, **self.cfg)


class FlatBand(VGroup):
    """平攤的帶子（ACo.band_geometry(n, twist) 的格子與對角線）：左右兩端是黏合邊（橘箭頭；圓柱同向、Möbius 反向）。
    .point(x, y)：帶子座標 x ∈ [0, n]、y ∈ [0, 1] → 畫面；.tri(名稱, color)：三角形 U_i／L_i 的填色多邊形。"""

    def __init__(self, n=4, width=6.0, height=1.4, center=ORIGIN, twist=True, color=GREY_B, line_width=2.0, edge_color=WHITE,
                 glue_color=ORANGE, arrow_size=0.24, **kwargs):
        super().__init__(**kwargs)
        self.n, self.W, self.H, self.twist = n, width, height, twist
        self.origin = _p3(center) - np.array([width / 2, height / 2, 0.0])
        self.geo = ACo.band_geometry(n, twist)
        g = VGroup()
        g.add(Line(self.point(0, 0), self.point(n, 0)).set_stroke(edge_color, line_width * 1.5),
              Line(self.point(0, 1), self.point(n, 1)).set_stroke(edge_color, line_width * 1.5))
        for i in range(1, n):
            g.add(Line(self.point(i, 0), self.point(i, 1)).set_stroke(color, line_width))
        for nm, (p, q, r) in self.geo.items():
            for a, b in ((p, q), (q, r), (p, r)):
                if a[0] != b[0] and a[1] != b[1]:                    # 對角線
                    g.add(Line(self.point(*a), self.point(*b)).set_stroke(color, line_width * 0.8))
        self.grid = g
        L0, L1 = self.point(0, 0), self.point(0, 1)
        R0, R1 = self.point(n, 0), self.point(n, 1)
        self.glue = VGroup(Line(L0, L1).set_stroke(glue_color, line_width * 2), _arrow_tri((L0 + L1) / 2, L1 - L0, arrow_size, glue_color),
                           Line(R0, R1).set_stroke(glue_color, line_width * 2),
                           _arrow_tri((R0 + R1) / 2, (R0 - R1) if twist else (R1 - R0), arrow_size, glue_color))
        self.add(self.grid, self.glue)

    def point(self, x, y) -> np.ndarray:
        return self.origin + np.array([x * self.W / self.n, y * self.H, 0.0])

    def tri(self, name, color=CELL_COLOR, opacity=0.35) -> Polygon:
        return Polygon(*[self.point(*v) for v in self.geo[name]]).set_fill(color, opacity).set_stroke(width=0)


def cube_octa(view, size=2.0, cube_color=WHITE, octa_color=YELLOW, width=2.5, back_opacity=0.25, octa_fill=None) -> VGroup:
    """立方體（邊長 size，中心在原點）與對偶的八面體（頂點在面心）：p. 232 的對偶胞腔結構。"""
    V = [(np.array(v, float) - 0.5) * size for v in AC.CUBE_VERTS]
    cube = polyhedron(view, V, CUBE_FACES, color=cube_color, width=width, back_opacity=back_opacity)
    O = [np.asarray(v, float) * size / 2 for v in AC.OCTA_VERTS]
    octa = polyhedron(view, O, AC.OCTA_FACES, color=octa_color, width=width, back_opacity=back_opacity, fill_color=octa_fill)
    return VGroup(cube, octa)


def dual_grid(center=ORIGIN, n=3, size=3.0, color=WHITE, dual_color=YELLOW, width=2.5, dual_width=2.5, dashes=10) -> VGroup:
    """n×n 正方形格子（實線）與平移半格的對偶格子（虛線）：環面的對偶胞腔（p. 232）。回傳 VGroup(格子, 對偶)。"""
    c = _p3(center)
    h = size / n
    o = c - np.array([size / 2, size / 2, 0.0])
    grid, dual = VGroup(), VGroup()
    for k in range(n + 1):
        grid.add(Line(o + [k * h, 0, 0], o + [k * h, size, 0]).set_stroke(color, width),
                 Line(o + [0, k * h, 0], o + [size, k * h, 0]).set_stroke(color, width))
    for k in range(n):
        x = (k + 0.5) * h
        dual.add(DashedVMobject(Line(o + [x, 0, 0], o + [x, size, 0]), num_dashes=dashes).set_stroke(dual_color, dual_width),
                 DashedVMobject(Line(o + [0, x, 0], o + [size, x, 0]), num_dashes=dashes).set_stroke(dual_color, dual_width))
    return VGroup(grid, dual)


def projective_disk(center=ORIGIN, radius=1.4, color=WHITE, i_color=A_COLOR, j_color=B_COLOR, angle_i=0.0, angle_j=PI / 2,
                    label_size=28, width=3.0) -> VGroup:
    """T3.19 的 Pⁿ：圓盤（邊界上對蹠點黏合 = P^{n−1}）、直徑 P^i、P^j 交於中心 p。.p、.Pi、.Pj、.boundary、.labels。"""
    c = _p3(center)
    bd = DashedVMobject(Circle(radius=radius).move_to(c), num_dashes=36).set_stroke(color, width)

    def diam(a, col):
        u = np.array([math.cos(a), math.sin(a), 0.0])
        return Line(c - radius * u, c + radius * u).set_stroke(col, width + 1)

    Pi, Pj = diam(angle_i, i_color), diam(angle_j, j_color)
    p = Dot(c, radius=0.08, fill_color=YELLOW)
    ui = np.array([math.cos(angle_i), math.sin(angle_i), 0.0])
    uj = np.array([math.cos(angle_j), math.sin(angle_j), 0.0])
    labels = VGroup(Tex("P^i", font_size=label_size).set_color(i_color).move_to(c + (radius + 0.35) * ui),
                    Tex("P^j", font_size=label_size).set_color(j_color).move_to(c + (radius + 0.35) * uj),
                    Tex("p", font_size=label_size).set_color(YELLOW).move_to(c + 0.25 * (ui + uj) / math.sqrt(2) * 1.4))
    g = VGroup(bd, Pi, Pj, p, labels)
    g.p, g.Pi, g.Pj, g.boundary, g.labels = p, Pi, Pj, bd, labels
    return g


def block_boxes(matrix_mob, blocks, color=YELLOW, buff=0.1) -> VGroup:
    """MatrixMob 上的方塊框：blocks = [(起始列, 起始行, 大小)]（相交形式的 2×2 塊）。"""
    g = VGroup()
    for r, c, s in blocks:
        cells = [matrix_mob.cells[i][j] for i in range(r, r + s) for j in range(c, c + s)]
        g.add(SurroundingRectangle(VGroup(*cells), buff=buff).set_stroke(color, 2.5))
    return g


# =============================================================================
# 二十一、H^* 牌子
# =============================================================================
class CohBadge(HBadge):
    """右上角的「H^* 牌子」（HBadge，前綴 H^*=）：CohBadge(r"(\\mathbb{Z},0,\\mathbb{Z}_{2})", "RP2")；也可放環 r"\\mathbb{Z}[\\alpha]/(\\alpha^{3})"。"""

    def __init__(self, tex=None, label=None, prefix=r"H^*=", **kwargs):
        super().__init__(tex, label, prefix=prefix, **kwargs)


# =============================================================================
# 二十二–二十八：第 4 章（同倫論）第一批；數學在 utils/at_homotopy.py，記作 AHt
# =============================================================================
try:                                    # 第 4 章的數學模組（同上）
    from . import at_homotopy as AHt
except ImportError:
    from .. import at_homotopy as AHt

F_COLOR, G_COLOR = A_COLOR, B_COLOR     # 方塊裡的 f、g
GAMMA_COLOR = ORANGE                    # 換基點的道路 γ
ISO_COLOR, ONTO_COLOR = GREEN, ORANGE   # Freudenthal：同構、映成
FIBER_COLORS = ["#58C4DD", "#FC6255", "#83C167", "#F0AC5F", "#B189C6", "#5CD0B3", "#E07A9B", "#C8B560"]


# —— 二十二、π 牌子 ——
class PiBadge(HBadge):
    """右上角的「π 牌子」（HBadge 的子類別）：顯示 lhs=值，例 PiBadge(r"\\mathbb{Z}", "S2", lhs=r"\\pi_3(S^2)") → π_3(S²)=ℤ；
    值 None 顯示 =?（先猜再揭曉）。self.play(badge.change(r"\\mathbb{Z}_{2}", "S3", lhs=r"\\pi_4(S^3)"))（lhs 可省略＝沿用）。"""

    def __init__(self, tex=None, label=None, lhs=r"\pi_*", **kwargs):
        self.lhs = lhs
        super().__init__(tex, label, prefix=lhs + "=", **kwargs)

    def change(self, tex=_KEEP, label=_KEEP, lhs=_KEEP, run_time: float = 0.8) -> AnimationGroup:
        if lhs is not _KEEP:
            self.lhs = lhs
            self.cfg["prefix"] = lhs + "="
        return super().change(tex, label, run_time)


# —— 二十三、π_i(Sⁿ) 的表 ——
class PiTable(VGroup):
    """書 p. 339 的表：列 n = 1..nmax、行 i = 1..imax；格子是 AHt.pi_tex(i, n)（不變因子 TeX；0 用淡色）。欄寬依內容自動。
    .cell(i, n)、.center_of(i, n)、.box(i, n, color)、.diagonal(k, color)（穿過 π_{n+k}(Sⁿ) 各格中心的折線）、.below_region(color)（i < n 的格子塗色）、
    .row_box(n, color)、.col_box(i, color)、.susp_arrow(i, n, color)（(i, n) → (i+1, n+1) 的小箭頭）、.cells_of(pred) → [格子]。
    entries 可給 {(i, n): TeX} 蓋掉預設值；hidden = {(i, n)} 的格子先不加進群組（之後 FadeIn(table.cell(i, n))）。"""

    def __init__(self, imax=12, nmax=8, center=ORIGIN, font_size=24, cell_h=0.46, pad=0.16, min_w=0.42, entries=None, hidden=(),
                 color=WHITE, zero_color=GREY_C, label_color=GREY_A, line_color=GREY_B, label_size=None, **kwargs):
        super().__init__(**kwargs)
        self.imax, self.nmax, self.cell_h = imax, nmax, cell_h
        label_size = label_size or font_size
        ent = {(i, n): AHt.pi_tex(i, n) for n in range(1, nmax + 1) for i in range(1, imax + 1)}
        ent.update(entries or {})
        self.cells = {}
        for k, t in ent.items():
            m = Tex(t, font_size=font_size)
            m.set_color(zero_color if t == "0" else color)
            self.cells[k] = m
        hw = max(Tex("n", font_size=label_size).get_width(), Tex(str(nmax), font_size=label_size).get_width()) + 2 * pad
        self.col_w = {i: max(min_w, max(self.cells[(i, n)].get_width() for n in range(1, nmax + 1)) + 2 * pad) for i in range(1, imax + 1)}
        xs, x = {}, hw
        for i in range(1, imax + 1):
            xs[i] = x + self.col_w[i] / 2
            x += self.col_w[i]
        self.total_w, self.head_w = x, hw
        self.xs = xs
        self.ys = {n: -n * cell_h for n in range(0, nmax + 1)}
        for (i, n), m in self.cells.items():
            m.move_to(np.array([xs[i], self.ys[n], 0.0]))
        self.col_labels = VGroup(*[Tex(str(i), font_size=label_size).set_color(label_color).move_to(np.array([xs[i], 0.0, 0.0]))
                                   for i in range(1, imax + 1)])
        self.row_labels = VGroup(*[Tex(str(n), font_size=label_size).set_color(label_color).move_to(np.array([hw / 2, self.ys[n], 0.0]))
                                   for n in range(1, nmax + 1)])
        self.corner = Tex(r"n\backslash i", font_size=label_size * 0.8).set_color(label_color).move_to(np.array([hw / 2, 0.0, 0.0]))
        y_line = -cell_h / 2
        self.grid = VGroup(Line([0, y_line, 0], [x, y_line, 0]).set_stroke(line_color, 2),
                           Line([hw, cell_h / 2, 0], [hw, self.ys[nmax] - cell_h / 2, 0]).set_stroke(line_color, 2))
        self.add(self.grid, self.corner, self.col_labels, self.row_labels)
        self.add(*[m for k, m in self.cells.items() if k not in set(hidden)])
        self.shift(_p3(center) - np.array([x / 2, self.ys[nmax] / 2, 0.0]))

    def cell(self, i, n) -> Mobject:
        return self.cells[(i, n)]

    def center_of(self, i, n) -> np.ndarray:
        """格子的中心（不受格子內容影響：用行標籤的 x、列標籤的 y）。"""
        return np.array([self.col_labels[i - 1].get_x(), self.row_labels[n - 1].get_y(), 0.0])

    def box(self, i, n, color=YELLOW, width=3.0) -> Rectangle:
        return Rectangle(width=self.col_w[i] * 0.96, height=self.cell_h * 0.92).move_to(self.center_of(i, n)).set_stroke(color, width)

    def row_box(self, n, color=YELLOW, i0=1, i1=None, width=3.0) -> Rectangle:
        i1 = i1 or self.imax
        a = self.center_of(i0, n)[0] - self.col_w[i0] / 2
        b = self.center_of(i1, n)[0] + self.col_w[i1] / 2
        return Rectangle(width=b - a, height=self.cell_h * 0.92).move_to(np.array([(a + b) / 2, self.center_of(i0, n)[1], 0.0])).set_stroke(color, width)

    def col_box(self, i, color=YELLOW, n0=1, n1=None, width=3.0) -> Rectangle:
        n1 = n1 or self.nmax
        a, b = self.center_of(i, n0)[1] + self.cell_h / 2, self.center_of(i, n1)[1] - self.cell_h / 2
        return Rectangle(width=self.col_w[i] * 0.96, height=a - b).move_to(np.array([self.center_of(i, n0)[0], (a + b) / 2, 0.0])).set_stroke(color, width)

    def diagonal(self, k, color=YELLOW, width=4.0, opacity=0.8) -> VMobject:
        pts = [self.center_of(n + k, n) for n in range(1, self.nmax + 1) if 1 <= n + k <= self.imax]
        return VMobject().set_points_as_corners(pts).set_stroke(color, width, opacity=opacity)

    def below_region(self, color=GREY_D, opacity=0.35) -> VGroup:
        g = VGroup()
        for n in range(2, self.nmax + 1):
            a = self.center_of(1, n)[0] - self.col_w[1] / 2
            b = self.center_of(min(n - 1, self.imax), n)[0] + self.col_w[min(n - 1, self.imax)] / 2
            g.add(Rectangle(width=b - a, height=self.cell_h).move_to(np.array([(a + b) / 2, self.center_of(1, n)[1], 0.0]))
                  .set_stroke(width=0).set_fill(color, opacity))
        return g

    def susp_arrow(self, i, n, color=ISO_COLOR, buff=0.12) -> Arrow:
        return Arrow(self.center_of(i, n), self.center_of(i + 1, n + 1), buff=buff, thickness=2.0, fill_color=color)

    def cells_of(self, pred) -> list:
        return [m for (i, n), m in self.cells.items() if pred(i, n)]


# —— 二十四、方塊 Iⁿ、殼、壓縮、網格 ——
def _rect_pts(x0, y0, x1, y1):
    return [np.array([x0, y0, 0.0]), np.array([x1, y0, 0.0]), np.array([x1, y1, 0.0]), np.array([x0, y1, 0.0]), np.array([x0, y0, 0.0])]


class SumSquare(VGroup):
    """π_n 的和與交換（p. 340）：方塊 I²（邊界 → x_0），f 在左半、g 在右半。.set_t(t)，t ∈ [0, 3]：
    [0,1] 兩塊縮成小方塊（其餘 ↦ x_0）、[1,2] 繞中心轉半圈互換位置（在 (s_1,s_2) 平面裡繞過彼此）、[2,3] 長回來成 g|f。
    .f、.g（填色方塊）、.f_label、.g_label、.frame、.base_label；配 ValueTracker：sq.add_updater(lambda m: m.set_t(tr.get_value()))。"""

    def __init__(self, center=ORIGIN, size=2.4, small=0.28, f_label="f", g_label="g", f_color=F_COLOR, g_color=G_COLOR,
                 label_size=36, opacity=0.55, show_axes=True, **kwargs):
        super().__init__(**kwargs)
        self.c, self.size, self.small = _p3(center), size, small
        h = size / 2
        self.frame = Square(side_length=size).move_to(self.c).set_stroke(WHITE, 3).set_fill(GREY_E, 0.4)
        self.f = VMobject().set_stroke(f_color, 2).set_fill(f_color, opacity)
        self.g = VMobject().set_stroke(g_color, 2).set_fill(g_color, opacity)
        self.f_label = Tex(f_label, font_size=label_size)
        self.g_label = Tex(g_label, font_size=label_size)
        self.base_label = Tex("x_0", font_size=24).set_color(GREY_B).next_to(self.frame, DR, buff=0.05)
        parts = [self.frame, self.f, self.g, self.f_label, self.g_label, self.base_label]
        if show_axes:
            parts += [Tex("s_1", font_size=24).set_color(GREY_B).next_to(self.frame, DOWN, buff=0.08),
                      Tex("s_2", font_size=24).set_color(GREY_B).next_to(self.frame, LEFT, buff=0.08)]
        self.add(*parts)
        self.t = 0.0
        self.set_t(0.0)

    def _rects(self, t):
        """單位座標裡 f、g 的矩形 (x0, y0, x1, y1)。"""
        s = self.small
        F0, G0 = (0.0, 0.0, 0.5, 1.0), (0.5, 0.0, 1.0, 1.0)
        Fs = (0.25 - s / 2, 0.5 - s / 2, 0.25 + s / 2, 0.5 + s / 2)
        Gs = (0.75 - s / 2, 0.5 - s / 2, 0.75 + s / 2, 0.5 + s / 2)
        lerp = lambda A, B, u: tuple(a + (b - a) * u for a, b in zip(A, B))
        if t <= 1:
            u = smooth(max(0.0, t))
            return lerp(F0, Fs, u), lerp(G0, Gs, u)
        if t <= 2:
            ang = PI * smooth(t - 1)
            def rot(R):
                cx, cy = (R[0] + R[2]) / 2 - 0.5, (R[1] + R[3]) / 2 - 0.5
                nx, ny = 0.5 + cx * math.cos(ang) - cy * math.sin(ang), 0.5 + cx * math.sin(ang) + cy * math.cos(ang)
                return (nx - s / 2, ny - s / 2, nx + s / 2, ny + s / 2)
            return rot(Fs), rot(Gs)
        u = smooth(min(1.0, t - 2))
        return lerp(Gs, G0, u), lerp(Fs, F0, u)

    def set_t(self, t):
        self.t = t
        Fr, Gr = self._rects(t)
        o = self.c - np.array([self.size / 2, self.size / 2, 0.0])
        for mob, R, lab in ((self.f, Fr, self.f_label), (self.g, Gr, self.g_label)):
            pts = [o + self.size * p for p in _rect_pts(*R)]
            mob.set_points_as_corners(pts)
            lab.move_to(o + self.size * np.array([(R[0] + R[2]) / 2, (R[1] + R[3]) / 2, 0.0]))
        return self


def shell_square(center=ORIGIN, size=2.4, inner=0.45, n_rays=20, f_label="f", gamma_label=r"\gamma", f_color=F_COLOR,
                 gamma_color=GAMMA_COLOR, label_size=34) -> VGroup:
    """換基點 γf（p. 341）：內方塊（邊長 inner·size）上是 f、外面的殼沿每條徑向線段走 γ（外框 = x_0、內框 = x_1）。
    回傳 VGroup(外框, 內方塊, 徑向線, f 標籤, γ 標籤, x_0、x_1 標籤)；.rays = 徑向線。"""
    c = _p3(center)
    outer = Square(side_length=size).move_to(c).set_stroke(WHITE, 3)
    inn = Square(side_length=size * inner).move_to(c).set_stroke(f_color, 2.5).set_fill(f_color, 0.45)
    rays = VGroup()
    for k in range(n_rays):
        a = TAU * (k + 0.5) / n_rays
        d = np.array([math.cos(a), math.sin(a), 0.0])
        m = max(abs(d[0]), abs(d[1]))
        p0, p1 = c + d / m * size * inner / 2, c + d / m * size / 2
        rays.add(Line(p1, p0).set_stroke([gamma_color, YELLOW], 2.5))
    fl = Tex(f_label, font_size=label_size).move_to(c)
    gl = Tex(gamma_label, font_size=label_size).set_color(gamma_color).move_to(c + np.array([0.0, size * (inner + 1) / 4, 0.0]))
    gl.set_stroke(BG_COLOR, 4, behind=True)
    x0 = Tex("x_0", font_size=24).set_color(GREY_B).next_to(outer, DR, buff=0.05)
    x1 = Tex("x_1", font_size=24).set_color(YELLOW).next_to(inn, DR, buff=0.02)
    g = VGroup(outer, rays, inn, fl, gl, x0, x1)
    g.rays = rays
    return g


def swept_cup(view, s, radius=1.0, height=1.6, n_side=16, color=YELLOW, width=2.5, fill_opacity=0.25, back_opacity=0.3) -> VGroup:
    """壓縮判準（p. 343）：Dⁿ×I 裡的「杯子」Dⁿ×{s} ∪ S^{n−1}×[0, s]（s = 0 底面、s = 1 頂面加側面）。配 cylinder_wireframe(view, radius, height)。
    z 軸向上（View3D 的 phi 約 70）；底面在 z = 0。"""
    z = s * height
    th = np.linspace(0, TAU, 73)
    rim = [np.array([radius * math.cos(a), radius * math.sin(a), z]) for a in th]
    flags = [view.depth(np.array([math.cos(a), math.sin(a), 0.0])) > 0 for a in th]
    g = VGroup()
    disk = Polygon(*[view.project(p) for p in rim[:-1]]).set_stroke(width=0).set_fill(color, fill_opacity)
    g.add(disk, _runs(view, rim, flags, color, width, 1.0, back_opacity))
    if z > 1e-6:
        for k in range(n_side):
            a = TAU * k / n_side
            d = np.array([math.cos(a), math.sin(a), 0.0])
            op = 1.0 if view.depth(d) > 0 else back_opacity
            g.add(Line(view.project(radius * d), view.project(radius * d + np.array([0, 0, z]))).set_stroke(color, width * 0.6, opacity=op * 0.8))
    return g


class CellGrid(VGroup):
    """L4.10 的網格（p. 350）：Iⁿ = I² 的 N×N 方格；K_2 淡色、K_1 深色；f⁻¹(∂B_1)、f⁻¹(∂B_2) 的曲線（AHt.grid_preimage_curve）。
    data = AHt.cellular_grid(N)。.square(i, j)（方格中心）、.K1、.K2（填色方格的群組）、.curves = VGroup(B_1 曲線, B_2 曲線)、.lines（格線）。"""

    def __init__(self, data=None, center=ORIGIN, size=3.2, k1_color=YELLOW, k2_color=ORANGE, curve_colors=(RED, BLUE_B), grid_color=GREY_C,
                 **kwargs):
        super().__init__(**kwargs)
        data = data or AHt.cellular_grid()
        N = data["N"]
        self.N, self.size = N, size
        o = _p3(center) - np.array([size / 2, size / 2, 0.0])
        self.o = o
        h = size / N
        self.lines = VGroup(*[Line(o + np.array([k * h, 0, 0]), o + np.array([k * h, size, 0])).set_stroke(grid_color, 0.8) for k in range(N + 1)],
                            *[Line(o + np.array([0, k * h, 0]), o + np.array([size, k * h, 0])).set_stroke(grid_color, 0.8) for k in range(N + 1)])
        self.K2 = VGroup(*[Square(side_length=h).move_to(self.square(i, j)).set_stroke(width=0).set_fill(k2_color, 0.35) for i, j in data["K2"]
                           if (i, j) not in set(data["K1"])])
        self.K1 = VGroup(*[Square(side_length=h).move_to(self.square(i, j)).set_stroke(width=0).set_fill(k1_color, 0.55) for i, j in data["K1"]])
        self.curves = VGroup(*[VMobject().set_points_as_corners([o + size * np.array([x, y, 0.0]) for x, y in AHt.grid_preimage_curve(r)])
                               .set_stroke(col, 3) for r, col in zip((1.0, 2.0), curve_colors)])
        self.frame = Square(side_length=size).move_to(_p3(center)).set_stroke(WHITE, 2.5)
        self.add(self.K2, self.K1, self.lines, self.curves, self.frame)

    def square(self, i, j) -> np.ndarray:
        h = self.size / self.N
        return self.o + np.array([(i + 0.5) * h, (j + 0.5) * h, 0.0])


def pl_image_mob(center=ORIGIN, scale=0.9, N=18, color=YELLOW, width=1.0, fill_opacity=0.25, ball_colors=(RED, BLUE_B)) -> VGroup:
    """L4.10 的右圖：e^k ≅ ℝ² 裡的球 B_1 ⊂ B_2（半徑 1、2）與 PL 化後 f(K_1) 的三角形（AHt.grid_pl_image）。[0] 兩個圓、[1] 三角形。"""
    c = _p3(center)
    balls = VGroup(*[Circle(radius=r * scale, arc_center=c).set_stroke(col, 3) for r, col in zip((1, 2), ball_colors)])
    tris = VGroup(*[Polygon(*[c + scale * np.array([p[0], p[1], 0.0]) for p in T]).set_stroke(color, width).set_fill(color, fill_opacity)
                    for T in AHt.grid_pl_image(N)])
    return VGroup(balls, tris)


# —— 二十五、長正合序列的梯子、纖維化 ——
class LESLadder(VGroup):
    """纖維化 F → E → B 的長正合序列，一列一個 i：π_i(F) → π_i(E) → π_i(B)，列尾的 ∂ 斜著接到下一列的 π_{i−1}(F)。
    rows = [[TeX, TeX, TeX], …]（由上往下；None 空格）；headers = 三個欄名 TeX（例 r"\\pi_i(S^1)"）放在最上面；
    row_labels = 每列左邊的 TeX（例 "i=3"）。.cell(r, c)、.harrow(r, c)（(r, c) → (r, c+1)）、.darrow(r)（第 r 列的 ∂）、
    .reveal(r, c, tex, color) → Transform 動畫、.box(r, c, color)、.row(r)（整列的群組）。"""

    def __init__(self, rows, headers=None, row_labels=None, center=ORIGIN, h_buff=2.0, v_buff=0.82, font_size=28, label_size=22,
                 color=WHITE, arrow_color=GREY_A, d_color=ORANGE, d_label=r"\partial", **kwargs):
        super().__init__(**kwargs)
        self.h_buff, self.v_buff, self.font_size = h_buff, v_buff, font_size
        self.cells, self.h, self.d, self.rows_g = {}, {}, {}, []
        nodes, arrows = VGroup(), VGroup()
        for r, row in enumerate(rows):
            for c, t in enumerate(row):
                if t is None:
                    continue
                m = Tex(t, font_size=font_size).set_color(color).move_to(self._pos(r, c))
                self.cells[(r, c)] = m
                nodes.add(m)
        for r, row in enumerate(rows):
            for c in range(2):
                if (r, c) in self.cells and (r, c + 1) in self.cells:
                    ar = Arrow(self._pos(r, c) + 0.42 * h_buff * RIGHT, self._pos(r, c + 1) + 0.42 * h_buff * LEFT, buff=0.0,
                               thickness=2.0, fill_color=arrow_color)
                    self.h[(r, c)] = ar
                    arrows.add(ar)
            if (r, 2) in self.cells and (r + 1, 0) in self.cells:
                a, b = self._pos(r, 2) + np.array([-0.25, -0.24, 0]), self._pos(r + 1, 0) + np.array([0.42, 0.24, 0])
                ar = Arrow(a, b, buff=0.05, thickness=2.0, fill_color=d_color)
                self.d[r] = ar
                arrows.add(ar)
                if r == 0 and d_label:
                    arrows.add(Tex(d_label, font_size=label_size).set_color(d_color).move_to(ar.get_start() + np.array([0.2, -0.26, 0.0])))
        heads = VGroup()
        if headers:
            heads = VGroup(*[Tex(t, font_size=label_size).set_color(GREY_A).move_to(self._pos(-1, c) + 0.15 * DOWN) for c, t in enumerate(headers)])
        rl = VGroup()
        if row_labels:
            rl = VGroup(*[Tex(t, font_size=label_size).set_color(GREY_B).move_to(self._pos(r, 0) + (0.95 * h_buff) * LEFT)
                          for r, t in enumerate(row_labels)])
        self.headers, self.row_label_group, self.node_group, self.arrow_group = heads, rl, nodes, arrows
        self.add(heads, rl, nodes, arrows)
        self.move_to(_p3(center))

    def _pos(self, r, c):
        return np.array([(c - 1) * self.h_buff, -r * self.v_buff, 0.0])

    def cell(self, r, c) -> Mobject:
        return self.cells[(r, c)]

    def harrow(self, r, c) -> Mobject:
        return self.h[(r, c)]

    def darrow(self, r) -> Mobject:
        return self.d[r]

    def reveal(self, r, c, tex, color=YELLOW, run_time=0.6):
        old = self.cells[(r, c)]
        new = Tex(tex, font_size=self.font_size).set_color(color).move_to(old)
        return Transform(old, new, run_time=run_time)

    def box(self, r, c, color=YELLOW) -> Mobject:
        return SurroundingRectangle(self.cells[(r, c)], buff=0.08).set_stroke(color, 2.5)

    def row(self, r) -> VGroup:
        return VGroup(*[self.cells[(r, c)] for c in range(3) if (r, c) in self.cells])


def fiber_seq(F, E, B, center=ORIGIN, h_buff=1.6, p_label="p", font_size=34) -> CDGrid:
    """一列纖維化 F → E →p B（CDGrid；.node(0, k)、.harrow(0, k)）。"""
    return CDGrid([[F, E, B]], {(0, 1): p_label}, (), center, h_buff, font_size=font_size)


class BundleSketch(VGroup):
    """纖維叢示意：底空間 B（下面一條線段）上方一排纖維（直線段）；twist = 1 時纖維一路轉半圈（Möbius 帶的側影），0 是乘積。
    .base、.fibers、.dots（底點）、.outline（全空間的邊）、.chart(a, b, color)（a, b ∈ [0, 1]：U 上的局部平凡化框 U×F 與 U 的括號）、
    .fiber_at(x)（x ∈ [0, 1] 的纖維線段兩端點）。"""

    def __init__(self, n=11, width=5.0, height=1.6, gap=0.7, twist=0, center=ORIGIN, fiber_color=GREY_A, base_color=WHITE,
                 edge_colors=(A_COLOR, B_COLOR), **kwargs):
        super().__init__(**kwargs)
        self.c, self.width, self.height, self.gap, self.twist = _p3(center), width, height, gap, twist
        x0 = self.c[0] - width / 2
        yb = self.c[1] - (height + gap) / 2
        self.yb = yb
        self.base = Line([x0, yb, 0], [x0 + width, yb, 0]).set_stroke(base_color, 4)
        self.fibers, self.dots = VGroup(), VGroup()
        for k in range(n):
            x = (k + 0.5) / n
            a, b = self.fiber_at(x)
            self.fibers.add(Line(a, b).set_stroke(fiber_color, 2.5))
            self.dots.add(Dot(np.array([x0 + x * width, yb, 0.0]), radius=0.05, fill_color=base_color))
        xs = np.linspace(0, 1, 49)
        top = [self.fiber_at(x)[1] for x in xs]
        bot = [self.fiber_at(x)[0] for x in xs]
        self.outline = VGroup(VMobject().set_points_as_corners(top).set_stroke(edge_colors[0], 3),
                              VMobject().set_points_as_corners(bot).set_stroke(edge_colors[1], 3))
        self.add(self.base, self.dots, self.fibers, self.outline)

    def fiber_at(self, x):
        xm = self.c[0] - self.width / 2 + x * self.width
        ym = self.yb + self.gap + self.height / 2
        h = self.height / 2 * (math.cos(PI * x) if self.twist else 1.0)
        return np.array([xm, ym - h, 0.0]), np.array([xm, ym + h, 0.0])

    def chart(self, a, b, color=YELLOW, label=r"U\times F", label_size=26) -> VGroup:
        x0 = self.c[0] - self.width / 2
        ym = self.yb + self.gap + self.height / 2
        box = Rectangle(width=(b - a) * self.width, height=self.height + 0.2).move_to(np.array([x0 + (a + b) / 2 * self.width, ym, 0.0]))
        box.set_stroke(color, 2.5)
        br = Line([x0 + a * self.width, self.yb - 0.15, 0], [x0 + b * self.width, self.yb - 0.15, 0]).set_stroke(color, 4)
        lab = Tex(label, font_size=label_size).set_color(color).next_to(box, UP, buff=0.08)
        ul = Tex("U", font_size=label_size).set_color(color).next_to(br, DOWN, buff=0.06)
        return VGroup(box, br, lab, ul)


# —— 二十六、Hopf 纖維化 ——
def hopf_fibers(view, ws, colors=None, N=120, width=4.0, gap=0.14) -> VGroup:
    """S³ 的 Hopf 纖維 p⁻¹(w)（AHt.hopf_fiber_r3，立體投影到 ℝ³）投影成紐結圖（後面那一股在交叉處留缺口）；每條一個子群組。
    ws：複數（w = z0/z1；不要用 0：那條纖維是 z 軸）。"""
    colors = colors or FIBER_COLORS
    return knot_diagram(view, [AHt.hopf_fiber_r3(complex(w), N) for w in ws], colors, width, gap)


def nested_tori(view, rhos=None, k=6, N=96, colors=None, width=2.5, gap=0.1, phase=0.0, opacities=(0.35, 0.65, 1.0)) -> VGroup:
    """E4.45 的巢狀環面（p. 378）：每個 ρ（AHt.HOPF_RHOS，由外往內：ρ 小＝大而胖的外層、ρ 大＝貼著單位圓的內層）取 k 條斜率 1 的纖維
    （AHt.torus_fibers）；同一個環面同色，外層淡、內層亮（opacities 依 rhos 的順序）。回傳 VGroup（每個環面一個子群組，裡面 k 條纖維）。
    一次全畫很亂：場景裡一層一層 FadeIn，或只留一層＋兩條相扣的 hopf_fibers。"""
    rhos = rhos or AHt.HOPF_RHOS
    colors = colors or [A_COLOR, YELLOW, B_COLOR, GREEN]
    curves, cols = [], []
    for m, rho in enumerate(rhos):
        for c in AHt.torus_fibers(rho, k, N, phase + 0.37 * m):
            curves.append(c)
            cols.append(colors[m % len(colors)])
    kd = knot_diagram(view, curves, cols, width, gap)
    out = VGroup(*[VGroup(*kd[m * k:(m + 1) * k]) for m in range(len(rhos))])
    for m, layer in enumerate(out):
        layer.set_stroke(opacity=opacities[m % len(opacities)])
    return out


def s2_with_points(view, ws, colors=None, radius=1.0, dot_radius=0.07, back_opacity=0.35) -> VGroup:
    """底空間 S²（sphere_wireframe）＋各個 w 在 S² 上的點（AHt.w_to_s2；後面的點淡）。[0] 球、[1] 點。"""
    colors = colors or FIBER_COLORS
    sph = sphere_wireframe(view, radius)
    dots = VGroup()
    for k, w in enumerate(ws):
        p = radius * AHt.w_to_s2(complex(w))
        op = 1.0 if view.depth(p) >= 0 else back_opacity
        dots.add(Dot(view.project(p), radius=dot_radius, fill_color=colors[k % len(colors)]).set_opacity(op))
    return VGroup(sph, dots)


# —— 二十七、塔、錐、路徑、一串球、貼胞腔 ——
class PostnikovTower(VGroup):
    """Postnikov／Whitehead 塔：stages = [TeX]（由下往上，例 [r"X_1", r"X_2", r"X_3"]），相鄰之間往下的箭頭；
    kmaps = [TeX 或 None]（第 i 層往右的 k-映射的終點，例 r"K(\\pi_3,4)"）；fibers = [TeX 或 None]（第 i 層左邊、箭頭指進來的纖維 K(π_n,n)）；
    top = 最上面加一個 r"\\vdots"。.stage(i)、.down(i)（第 i+1 層 → 第 i 層）、.kmap(i)（VGroup(箭頭, 終點)）、.fiber(i)、.layer(i)（逐層揭曉）。"""

    def __init__(self, stages, kmaps=None, fibers=None, center=ORIGIN, v_buff=1.0, k_buff=2.4, f_buff=2.2, font_size=32,
                 color=WHITE, arrow_color=GREY_A, k_color=ORANGE, f_color=GREY_B, top=True, **kwargs):
        super().__init__(**kwargs)
        n = len(stages)
        self._stages = [Tex(t, font_size=font_size).set_color(color).move_to(np.array([0.0, i * v_buff, 0.0])) for i, t in enumerate(stages)]
        self._down = {}
        for i in range(n - 1):
            self._down[i] = Arrow(self._stages[i + 1].get_bottom(), self._stages[i].get_top(), buff=0.1, thickness=2.0, fill_color=arrow_color)
        self._k, self._f = {}, {}
        for i, t in enumerate(kmaps or []):
            if t:
                tgt = Tex(t, font_size=font_size * 0.85).set_color(k_color).move_to(self._stages[i].get_center() + k_buff * RIGHT)
                ar = Arrow(self._stages[i].get_right(), tgt.get_left(), buff=0.12, thickness=2.0, fill_color=k_color)
                self._k[i] = VGroup(ar, tgt)
        for i, t in enumerate(fibers or []):
            if t:
                src = Tex(t, font_size=font_size * 0.85).set_color(f_color).move_to(self._stages[i].get_center() + f_buff * LEFT)
                ar = Arrow(src.get_right(), self._stages[i].get_left(), buff=0.12, thickness=2.0, fill_color=f_color)
                self._f[i] = VGroup(src, ar)
        self.dots = VGroup()                                       # 最上面的 ⋮ 與它往下的箭頭（.dots 一起淡入）
        if top:
            vd = Tex(r"\vdots", font_size=font_size).set_color(color).move_to(np.array([0.0, n * v_buff - 0.15, 0.0]))
            self.dots.add(vd, Arrow(vd.get_bottom(), self._stages[-1].get_top(), buff=0.08, thickness=2.0, fill_color=arrow_color))
        self.add(*self._stages, *self._down.values(), *self._k.values(), *self._f.values(), self.dots)
        self.move_to(_p3(center))

    def stage(self, i) -> Mobject:
        return self._stages[i]

    def down(self, i) -> Mobject:
        return self._down[i]

    def kmap(self, i) -> VGroup:
        return self._k[i]

    def fiber(self, i) -> VGroup:
        return self._f[i]

    def layer(self, i) -> VGroup:
        g = VGroup(self._stages[i])
        if i - 1 in self._down:
            g.add(self._down[i - 1])
        for d in (self._k, self._f):
            if i in d:
                g.add(d[i])
        return g


class ConeStack(VGroup):
    """上纖維化序列的巢狀錐（p. 397）：X 是一條水平線段、A 是中間一段（亮色）；CA 往上的錐、CX 往下的錐（再錐一次）。
    .X、.A、.CA、.CX、.labels（"X"、"A"、"CA"、"CX" 的 TeX 標籤）、.apex_up、.apex_down（錐頂）。
    畫面：X ∪ CA ≃ X/A（把 CA 壓成一點）；(X ∪ CA) ∪ CX ≃ ΣA（再把 X ∪ CX 壓掉）。"""

    def __init__(self, center=ORIGIN, width=4.0, a_width=1.6, h_up=1.2, h_down=1.4, x_color=WHITE, a_color=YELLOW, ca_color=A_COLOR,
                 cx_color=B_COLOR, label_size=28, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        L, R = c + np.array([-width / 2, 0, 0]), c + np.array([width / 2, 0, 0])
        a0, a1 = c + np.array([-a_width / 2, 0, 0]), c + np.array([a_width / 2, 0, 0])
        self.apex_up, self.apex_down = c + np.array([0, h_up, 0]), c + np.array([0, -h_down, 0])
        self.X = Line(L, R).set_stroke(x_color, 4)
        self.A = Line(a0, a1).set_stroke(a_color, 7)
        self.CA = Polygon(a0, a1, self.apex_up).set_stroke(ca_color, 2.5).set_fill(ca_color, 0.3)
        self.CX = Polygon(L, R, self.apex_down).set_stroke(cx_color, 2.5).set_fill(cx_color, 0.22)
        self.labels = VGroup(Tex("X", font_size=label_size).next_to(R, RIGHT, buff=0.1),
                             Tex("A", font_size=label_size).set_color(a_color).next_to(a1, DR, buff=0.05),
                             Tex("CA", font_size=label_size).set_color(ca_color).next_to(self.apex_up, UP, buff=0.08),
                             Tex("CX", font_size=label_size).set_color(cx_color).next_to(self.apex_down, DOWN, buff=0.08))
        self.add(self.CX, self.CA, self.X, self.A, self.labels)


def path_fan(center=ORIGIN, n=7, t=0.0, size=1.6, color=YELLOW, blob_color=GREY_B, width=3.0, seed_bend=0.35) -> VGroup:
    """路徑空間 PB（p. 408）：B（橢圓）裡從基點 b_0 出發的 n 條路徑；t ∈ [0, 1]：每條路徑截成 [0, 1 − t]（PB 縮到常值路徑，可縮）。
    配 always_redraw(lambda: AD.path_fan(…, t=tr.get_value()))。[0] B、[1] b_0、[2] 路徑、[3] 終點。"""
    c = _p3(center)
    blob = Ellipse(width=2 * size, height=1.3 * size).move_to(c).set_stroke(blob_color, 2).set_fill(blob_color, 0.1)
    b0 = c + np.array([-0.62 * size, -0.2 * size, 0.0])
    paths, ends = VGroup(), VGroup()
    T = max(0.0, 1.0 - min(t, T_MAX))
    for k in range(n):
        a = -0.9 + 1.8 * k / max(n - 1, 1)
        end = c + np.array([0.55 * size * math.cos(a) + 0.2 * size, 0.5 * size * math.sin(a), 0.0])
        mid = (b0 + end) / 2 + seed_bend * size * np.array([-(end - b0)[1], (end - b0)[0], 0.0]) / max(np.linalg.norm(end - b0), 1e-9) * (1 if k % 2 else -1)
        ss = np.linspace(0, T, 25)
        pts = [(1 - s) ** 2 * b0 + 2 * (1 - s) * s * mid + s * s * end for s in ss]
        paths.add(VMobject().set_points_as_corners(pts).set_stroke(color, width))
        ends.add(Dot(pts[-1], radius=0.045, fill_color=color))
    return VGroup(blob, Dot(b0, radius=0.07, fill_color=WHITE), paths, ends)


class SphereLine(VGroup):
    """E4.27：S¹ ∨ Sⁿ 的萬有覆疊＝實數線，每個整數掛一顆 Sⁿ（窗口 [−N, N]，共 AHt.cover_window(N) 顆）。
    .line、.ticks、.labels（整數）、.spheres（每顆一個 balloon）、.sphere(k)；t 作用＝整串往右平移 spacing：spheres.animate.shift(spacing·RIGHT)。"""

    def __init__(self, N=3, spacing=1.0, r=0.32, center=ORIGIN, color=BEAD_COLOR, label_size=24, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        self.N, self.spacing = N, spacing
        self.line = Line(c + (N + 0.7) * spacing * LEFT, c + (N + 0.7) * spacing * RIGHT).set_stroke(WHITE, 3)
        self.ticks, self.labels, self.spheres = VGroup(), VGroup(), VGroup()
        for k in range(-N, N + 1):
            p = c + k * spacing * RIGHT
            self.ticks.add(Dot(p, radius=0.05, fill_color=WHITE))
            self.labels.add(Tex(str(k), font_size=label_size).set_color(GREY_A).next_to(p, DOWN, buff=0.12))
            self.spheres.add(balloon(p, PI / 2, size=r * 2.2, color=color))
        self.add(self.line, self.spheres, self.ticks, self.labels)

    def sphere(self, k) -> Mobject:
        return self.spheres[k + self.N]


def attach_cell_figure(center=ORIGIN, r=0.7, lift=1.3, loop_color=YELLOW, disk_color=ORANGE, sphere_color=BEAD_COLOR) -> VGroup:
    """貼胞腔（E4.16、P4.13）：球（bead）＋球面上一條迴圈（亮色）＋上方一個圓盤（邊界同色）＋虛線箭頭（邊界 → 迴圈）。
    .sphere、.loop、.disk、.arrows；動畫：disk.animate.move_to(loop) 再 FadeOut 表示「殺掉這個元素」。"""
    c = _p3(center)
    sph = bead(c, r, sphere_color)
    lc = c + np.array([0.0, 0.35 * r, 0.0])
    loop = Ellipse(width=1.3 * r, height=0.35 * r).move_to(lc).set_stroke(loop_color, 4)
    dc = c + np.array([0.0, r + lift, 0.0])
    disk = Ellipse(width=1.3 * r, height=0.35 * r).move_to(dc).set_stroke(loop_color, 4).set_fill(disk_color, 0.45)
    arrows = VGroup(*[DashedLine(dc + s * np.array([0.65 * r, 0, 0]), lc + s * np.array([0.65 * r, 0.05, 0])).set_stroke(GREY_B, 2)
                      for s in (-1, 1)])
    g = VGroup(sph, loop, arrows, disk)
    g.sphere, g.loop, g.disk, g.arrows = sph, loop, disk, arrows
    return g


# —— 二十八、穩定莖點圖、Bott 鐘 ——
class StemChart(VGroup):
    """₂π^s_i 的點圖（p. 385，只到 i ≤ 11）：每欄的鏈（AHt.two_primary_columns：一個 ℤ_{2^h} = h 個點串成直鏈；ℤ = 4 個點＋往上的箭頭）；
    η 連線（往右 1、斜上，AHt.TWO_PRIMARY_ETA）、ν 連線（往右 3，AHt.TWO_PRIMARY_NU）；名字 AHt.TWO_PRIMARY_NAMES。
    .dot(i, k)（第 i 欄第 k 個點：先第一條鏈由下往上、再第二條…）、.eta_lines、.nu_lines、.chains、.axis、.names。"""

    def __init__(self, imax=11, center=ORIGIN, unit_x=0.62, unit_y=0.36, dot_r=0.065, color=WHITE, eta_color=A_COLOR, nu_color=B_COLOR,
                 label_size=22, show_names=True, **kwargs):
        super().__init__(**kwargs)
        cols = AHt.two_primary_columns(imax)
        self.pos = {}
        dots, chains = VGroup(), VGroup()
        for i, ch in cols.items():
            k = 0
            for m, h in enumerate(ch):
                x = i * unit_x + (m - (len(ch) - 1) / 2) * 0.18
                hh = 4 if h is None else h
                pts = [np.array([x, j * unit_y, 0.0]) for j in range(hh)]
                for p in pts:
                    self.pos[(i, k)] = p
                    dots.add(Dot(p, radius=dot_r, fill_color=color))
                    k += 1
                if hh > 1:
                    chains.add(VMobject().set_points_as_corners(pts).set_stroke(color, 2.5))
                if h is None:
                    chains.add(Arrow(pts[-1], pts[-1] + 0.5 * unit_y * UP + 0.25 * UP, buff=0.05, thickness=2.0, fill_color=color))
        self.eta_lines = VGroup(*[Line(self.pos[(i, a)], self.pos[(j, b)]).set_stroke(eta_color, 3) for i, a, j, b in AHt.TWO_PRIMARY_ETA
                                  if i <= imax and j <= imax])
        self.nu_lines = VGroup(*[ArcBetweenPoints(self.pos[(i, a)], self.pos[(j, b)], angle=-1.0).set_stroke(nu_color, 3)
                                 for i, a, j, b in AHt.TWO_PRIMARY_NU if j <= imax])
        self.axis = VGroup(*[Tex(str(i), font_size=label_size).set_color(GREY_A).move_to(np.array([i * unit_x, -0.45, 0.0]))
                             for i in range(imax + 1)])
        self.names = VGroup()
        if show_names:
            for (i, k), t in AHt.TWO_PRIMARY_NAMES.items():
                if i <= imax:
                    self.names.add(Tex(t, font_size=label_size).set_color(YELLOW).next_to(self.pos[(i, k)], UP + 0.8 * RIGHT, buff=0.02))
        self.dots, self.chains = dots, chains
        self.add(self.axis, chains, self.eta_lines, self.nu_lines, dots, self.names)
        self.move_to(_p3(center))

    def dot(self, i, k) -> np.ndarray:
        """注意：move_to 之後用 self.dots 的位置（.pos 是建立時的座標）：回傳第 (i, k) 個點目前的中心。"""
        keys = list(self.pos.keys())
        return self.dots[keys.index((i, k))].get_center()


class BottClock(VGroup):
    """Bott 週期性（E4.55）：圓上 8 格（i mod 8 = 0..7，從上方順時針），每格一個群（TeX，AHt.BOTT）；.slot(i)、.highlight(i, color)。"""

    def __init__(self, group="O", center=ORIGIN, radius=1.5, font_size=28, label_size=20, color=WHITE, tick_color=GREY_B, title=None, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        self.c, self.radius = c, radius
        self.ring = Circle(radius=radius, arc_center=c).set_stroke(GREY_C, 2)
        self.slots, self.idx = VGroup(), VGroup()
        for i in range(8):
            a = PI / 2 - TAU * i / 8
            d = np.array([math.cos(a), math.sin(a), 0.0])
            g = AHt.gtex(AHt.BOTT[(group, i)])
            self.slots.add(Tex(g, font_size=font_size).set_color(GREY_C if g == "0" else color).move_to(c + radius * d))
            self.idx.add(Tex(str(i), font_size=label_size).set_color(tick_color).move_to(c + (radius - 0.42) * d))
        self.title = Tex(title or (r"\pi_i" + {"O": "O", "U": "U", "Sp": "Sp"}[group]), font_size=font_size).move_to(c)
        for s in self.slots:
            s.set_stroke(BG_COLOR, 5, behind=True)
        self.add(self.ring, self.idx, self.slots, self.title)

    def slot(self, i) -> Mobject:
        return self.slots[i % 8]

    def highlight(self, i, color=YELLOW) -> Mobject:
        return SurroundingRectangle(self.slots[i % 8], buff=0.08).set_stroke(color, 3)


# =============================================================================
# 二十九–三十六：第 4 章第二批（附加主題 4.A–4.L）；數學在 utils/at_stable.py，記作 ASt；試渲染 scenes/a400b_draw_test.py
# =============================================================================
try:                                    # 第 4 章第二批的數學模組（同上）
    from . import at_stable as ASt
except ImportError:
    from .. import at_stable as ASt
from combkit.draw.styles import mixed as _mixed  # noqa: E402

SLAB_COLORS = (YELLOW, ORANGE)
TORUS_FILL = "#27455C"
GEN_COLOR, REL_COLOR = A_COLOR, ORANGE              # 最小胞腔：生成胞腔、關係胞腔
COVER_COLORS = [A_COLOR, B_COLOR, "#83C167", "#F0AC5F", "#B189C6", "#5CD0B3"]
RESIDUE_COLORS = {1: YELLOW, 2: ORANGE, 3: "#83C167", 4: "#58C4DD", 5: "#B189C6", 6: "#E07A9B"}
SQ1_COLOR, SQ2_COLOR = A_COLOR, B_COLOR


def _mixed_str(s: str, font_size=26, color=WHITE) -> VGroup:
    """「中文 $數學$ 中文」的字串 → combkit 的 mixed（以 $ 開頭的段落是 TeX）。"""
    parts, buf, inmath = [], "", False
    for ch in s:
        if ch == "$":
            if inmath:
                parts.append("$" + buf + "$")
            elif buf:
                parts.append(buf)
            buf, inmath = "", not inmath
        else:
            buf += ch
    if buf:
        parts.append(buf)
    return _mixed(*parts, font_size=font_size, color=color)


# —— 二十九、4.A：立方體的薄片、8 個環面 ——
class SlabCube(VGroup):
    """p. 424 的圖：單位立方體（邊長 size，中心在 view.center）被 L = x+y+z = 1, 2 兩個平面切成 3 片（ASt.slab_volumes(3)）。
    .cube（polyhedron）、.planes（[L=1 的三角形, L=2 的三角形]，填色）、.labels（L=1、L=2；labels=False 不建）、.plane(k)。"""

    def __init__(self, view, size=2.0, colors=SLAB_COLORS, width=2.5, fill_opacity=0.35, labels=True, label_size=24, **kwargs):
        super().__init__(**kwargs)
        V = [(np.array(v, float) - 0.5) * size for v in AC.CUBE_VERTS]
        self.cube = polyhedron(view, V, CUBE_FACES, color=WHITE, width=width)
        self.planes, self.labels = VGroup(), VGroup()
        for k, col in zip((1, 2), colors):
            tri = [np.array(p, float) for p in itertools.product((0, 1), repeat=3) if sum(p) == k]
            pts = [view.project((p - 0.5) * size) for p in tri]
            self.planes.add(Polygon(*pts).set_fill(col, fill_opacity).set_stroke(col, width))
        if labels:
            for k, pl in zip((1, 2), self.planes):
                t = Tex(f"L={k}", font_size=label_size).set_color(colors[k - 1]).move_to(pl.get_center())
                t.set_stroke(BG_COLOR, 4, behind=True)
                self.labels.add(t)
        self.add(self.cube, self.planes, self.labels)

    def plane(self, k) -> Mobject:
        return self.planes[k - 1]


class CubeTori(VGroup):
    """4.A 的 n = 3（p. 425）：立方體 8 個頂點 v ∈ {0,1}³（＝每個因子 S¹∨S¹ 選 a 或 b）各放一個小環面；相鄰的兩個交成一圈 ↔ 立方體的 12 條邊。
    .tori[i]（i = 4v0 + 2v1 + v2，每個 = VGroup(外橢圓, 內洞)）、.edges（12 條線）、.edge_keys（[(i, j)]）、.edge(i, j)。"""

    def __init__(self, view, size=2.0, torus_w=0.52, torus_h=0.3, color=A_COLOR, edge_color=YELLOW, width=3.0, **kwargs):
        super().__init__(**kwargs)
        verts = list(itertools.product((0, 1), repeat=3))
        P = [view.project((np.array(v, float) - 0.5) * size) for v in verts]
        self.edges, self.edge_keys = VGroup(), []
        for i, j in itertools.combinations(range(8), 2):
            if sum(a != b for a, b in zip(verts[i], verts[j])) == 1:
                self.edges.add(Line(P[i], P[j]).set_stroke(edge_color, width))
                self.edge_keys.append((i, j))
        self.tori = VGroup()
        for p in P:
            outer = Ellipse(width=torus_w, height=torus_h).move_to(p).set_fill(TORUS_FILL, 1.0).set_stroke(color, 2.5)
            hole = Ellipse(width=0.42 * torus_w, height=0.28 * torus_h).move_to(p).set_fill(BG_COLOR, 1.0).set_stroke(color, 1.5)
            self.tori.add(VGroup(outer, hole))
        self.add(self.edges, self.tori)

    def edge(self, i, j) -> Mobject:
        return self.edges[self.edge_keys.index((min(i, j), max(i, j)))]


# —— 三十、4.B：映射錐、壓扁赤道 ——
class MappingConeSketch(VGroup):
    """C_f = Sⁿ ∪_f e^{2n} 的示意：下面一顆球（Sⁿ，bead）、上面一個圓盤（e^{2n}），圓盤下半邊界的點用箭頭送到球的上緣（f）。
    .sphere、.disk、.arrows、.labels（[Sⁿ, e^{2n}, f]）。"""

    def __init__(self, center=ORIGIN, r_sphere=0.45, r_disk=1.0, gap=0.8, sphere_label=r"S^n", disk_label=r"e^{2n}", map_label="f",
                 n_arrows=5, disk_color=ORANGE, sphere_color=BEAD_COLOR, arrow_color=GREY_B, font_size=30, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        dc = c + UP * (r_sphere + gap / 2)
        sc = c + DOWN * (r_disk + gap / 2) + UP * (r_disk - r_sphere) * 0.5
        self.disk = Circle(radius=r_disk, arc_center=dc).set_stroke(disk_color, 3).set_fill(disk_color, 0.22)
        self.sphere = bead(sc, r_sphere, color=sphere_color)
        self.arrows = VGroup()
        for k in range(n_arrows):
            a = PI + PI * (k + 1) / (n_arrows + 1)
            b = PI - PI * (k + 1) / (n_arrows + 1)
            s = dc + r_disk * np.array([math.cos(a), math.sin(a), 0.0])
            e = sc + r_sphere * np.array([math.cos(b), math.sin(b), 0.0])
            self.arrows.add(Arrow(s, e, buff=0.06, thickness=1.6, fill_color=arrow_color))
        self.labels = VGroup(Tex(sphere_label, font_size=font_size).next_to(self.sphere, RIGHT, buff=0.15),
                             Tex(disk_label, font_size=font_size).move_to(dc),
                             Tex(map_label, font_size=font_size).set_color(arrow_color).next_to(self.arrows, RIGHT, buff=0.1))
        self.add(self.disk, self.sphere, self.arrows, self.labels)


class EquatorCollapse(VGroup):
    """P4B.1 的 q：C_{f+g} → C_{f∨g}，把 e^{2n} 的赤道圓盤壓成一點（p. 428）。.set_t(t)：t = 0 圓盤，t → 1 赤道縮成一點、圓盤變兩瓣。
    .shape（填色的外形）、.equator（赤道線段）；.lobe_centers() → 兩瓣中心（放 β_f、β_g）。配 ValueTracker＋add_updater。"""

    def __init__(self, center=ORIGIN, radius=1.2, color=ORANGE, fill_opacity=0.28, width=3.0, eq_color=YELLOW, n=120, **kwargs):
        super().__init__(**kwargs)
        self.c, self.r, self.n = _p3(center), radius, n
        self.shape = VMobject().set_stroke(color, width).set_fill(color, fill_opacity)
        self.equator = Line(self.c + LEFT * radius, self.c + RIGHT * radius).set_stroke(eq_color, width + 1)
        self.add(self.shape, self.equator)
        self.set_t(0.0)

    def set_t(self, t):
        t = min(max(float(t), 0.0), T_MAX)
        th = np.linspace(0, TAU, self.n + 1)
        x, y = np.cos(th), np.sin(th)
        g = (1 - np.abs(y)) ** 2
        pts = [self.c + self.r * np.array([xi * (1 - t * gi), yi, 0.0]) for xi, yi, gi in zip(x, y, g)]
        self.shape.set_points_as_corners(pts)
        h = self.r * (1 - t)
        self.equator.put_start_and_end_on(self.c + LEFT * h, self.c + RIGHT * h)
        return self

    def lobe_centers(self):
        return self.c + UP * self.r * 0.5, self.c + DOWN * self.r * 0.5


# —— 三十一、4.C／4.H：胞腔的梯子 ——
class CellLadder(VGroup):
    """最小胞腔結構（P4C.1）／同調分解的胞腔：cells = ASt.minimal_cells(H)（[(維數, "base"|"gen"|"rel", 說明)]）。
    每個維數一列（y = 維數 × unit）、左邊刻度；生成胞腔藍、關係胞腔橘，關係胞腔有一支往下的箭頭到它的生成胞腔（標 ×k）。
    .nodes[k]（與 cells 同順序；每個 = VGroup(點, 標籤)）、.rel_arrows、.ticks、.row(d)。"""

    def __init__(self, cells, center=ORIGIN, unit=0.85, x_gap=1.2, font_size=30, gen_color=GEN_COLOR, rel_color=REL_COLOR,
                 base_color=WHITE, axis_color=GREY_B, tick_size=24, **kwargs):
        super().__init__(**kwargs)
        dims = sorted({c[0] for c in cells})
        self.nodes = [None] * len(cells)
        self._rows = {}
        count = {}
        for k, (d, kind, info) in enumerate(cells):
            same_row = [j for j, c in enumerate(cells) if c[0] == d]
            pos = same_row.index(k)
            x = (pos - (len(same_row) - 1) / 2) * x_gap
            p = np.array([x, d * unit, 0.0])
            count[d] = count.get(d, 0) + 1
            col = {"base": base_color, "gen": gen_color, "rel": rel_color}[kind]
            lab = "e^{0}" if kind == "base" else (f"e^{{{d}}}_{{{count[d]}}}" if len(same_row) > 1 else f"e^{{{d}}}")
            node = VGroup(Dot(p, radius=0.07).set_color(col), Tex(lab, font_size=font_size).set_color(col).next_to(p, RIGHT, buff=0.08))
            self.nodes[k] = node
            self._rows.setdefault(d, VGroup()).add(node)
        self.rel_arrows = VGroup()
        for d in dims:
            rels = [k for k, c in enumerate(cells) if c[0] == d and c[1] == "rel"]
            gens = [k for k, c in enumerate(cells) if c[0] == d - 1 and c[1] == "gen" and str(c[2]).startswith("Z") and c[2] != "Z"]
            for r, g in zip(rels, gens):
                a, b = self.nodes[r][0].get_center(), self.nodes[g][0].get_center()
                ar = Arrow(a, b, buff=0.1, thickness=2.0, fill_color=rel_color)
                lab = Tex(rf"\times {cells[r][2]}", font_size=int(font_size * 0.8)).set_color(rel_color).next_to(ar, LEFT, buff=0.06)
                self.rel_arrows.add(VGroup(ar, lab))
        xs = [n[0].get_center()[0] for n in self.nodes]
        x0 = min(xs) - 0.9
        self.ticks = VGroup(*[Tex(str(d), font_size=tick_size).set_color(axis_color).move_to(np.array([x0, d * unit, 0.0]))
                              for d in range(dims[0], dims[-1] + 1)])
        self.axis = Line(np.array([x0 + 0.3, dims[0] * unit - 0.3, 0]), np.array([x0 + 0.3, dims[-1] * unit + 0.3, 0])).set_stroke(axis_color, 1.5)
        self.add(self.axis, self.ticks, self.rel_arrows, *self.nodes)
        self.move_to(_p3(center))

    def row(self, d) -> VGroup:
        return self._rows[d]


# —— 三十二、4.D：Thom 空間、旗、表上的箭頭 ——
class ThomCollapse(VGroup):
    """圓盤叢（D¹ 叢，側影）→ Thom 空間 T(E) = E/E′（p. 441）：底空間一條線段上 n 條纖維（線段），兩端點（球叢 E′）。
    .set_t(t)：t → 1 時所有端點一起縮到上方一點 P，每條纖維變成過 P 的一個圈（Sⁿ 在 P 黏在一起）。twist = 1：端點的顏色沿底空間對調（Möbius：不可定向）。
    .base、.fibers、.ends（[上端點群, 下端點群]）、.point（P）。配 ValueTracker＋add_updater。"""

    def __init__(self, n=9, width=4.0, height=1.6, center=ORIGIN, twist=0, lift=1.0, fiber_color=GREY_A, base_color=WHITE,
                 top_color=A_COLOR, bottom_color=B_COLOR, loop_w=0.22, width_px=2.5, samples=25, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        self.c, self.h, self.samples, self.loop_w = c, height, samples, loop_w
        self.xs = [c + RIGHT * (-width / 2 + width * (k + 0.5) / n) for k in range(n)]
        self.P = c + UP * (height / 2 + lift)
        self.base = Line(c + LEFT * width / 2, c + RIGHT * width / 2).set_stroke(base_color, 4)
        self.fibers = VGroup(*[VMobject().set_stroke(fiber_color, width_px) for _ in range(n)])
        tops, bots = VGroup(), VGroup()
        for k in range(n):
            s = k / max(n - 1, 1) if twist else 0.0
            tc = interpolate_color(top_color, bottom_color, s) if twist else top_color
            bc = interpolate_color(bottom_color, top_color, s) if twist else bottom_color
            tops.add(Dot(radius=0.06).set_color(tc))
            bots.add(Dot(radius=0.06).set_color(bc))
        self.ends = VGroup(tops, bots)
        self.point = Dot(self.P, radius=0.07).set_color(YELLOW).set_opacity(0.0)
        self.add(self.base, self.fibers, self.ends, self.point)
        self.set_t(0.0)

    def _curve(self, x, t):
        s = np.linspace(-1, 1, self.samples)
        straight = [x + UP * (si * self.h / 2) for si in s]
        d = self.P - x
        L = np.linalg.norm(d)
        u = d / L
        nrm = np.array([-u[1], u[0], 0.0])
        loop = [x + (1 - math.cos(PI * si)) / 2 * d + math.sin(PI * si) * self.loop_w * L * nrm for si in s]
        return [(1 - t) * a + t * b for a, b in zip(straight, loop)]

    def set_t(self, t):
        t = min(max(float(t), 0.0), T_MAX)
        for k, x in enumerate(self.xs):
            pts = self._curve(x, t)
            self.fibers[k].set_points_as_corners(pts)
            self.ends[0][k].move_to(pts[-1])
            self.ends[1][k].move_to(pts[0])
        self.point.set_opacity(1.0 if t > 0.9 else 0.0)
        return self


def flag_figure(view, size=1.6, plane_color=A_COLOR, line_color=YELLOW, width=4.0, fill_opacity=0.22) -> VGroup:
    """旗 V_1 ⊂ V_2（4.D 的 F_n）：一個平面（平行四邊形）與其中一條線、原點。回傳 VGroup(平面, 線, 原點)；.plane、.line、.origin。"""
    e1, e2 = np.array([1.0, 0, 0]), np.array([0, 1.0, 0])
    corners = [view.project(size * (a * e1 + b * e2)) for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    plane = Polygon(*corners).set_fill(plane_color, fill_opacity).set_stroke(plane_color, 2.0)
    d = np.array([1.0, 0.45, 0])
    d = d / np.linalg.norm(d)
    line = Line(view.project(-1.2 * size * d), view.project(1.2 * size * d)).set_stroke(line_color, width)
    origin = Dot(view.project(np.zeros(3)), radius=0.06).set_color(WHITE)
    g = VGroup(plane, line, origin)
    g.plane, g.line, g.origin = plane, line, origin
    return g


def table_arrow(table, a, b, label=None, color=YELLOW, buff=0.12, label_size=24, side=UP) -> VGroup:
    """CupTable 上從格子 a = (i, j) 到格子 b 的箭頭（Gysin 的 d、E_2 頁的微分）；label 是 TeX。回傳 VGroup(箭頭[, 標籤])。"""
    A, B = table.cell(*a).get_center(), table.cell(*b).get_center()
    ar = Arrow(A, B, buff=max(buff, 0.25), thickness=2.5, fill_color=color)
    g = VGroup(ar)
    if label:
        g.add(Tex(label, font_size=label_size).set_color(color).next_to(ar.get_center(), side, buff=0.08))
    return g


# —— 三十三、4.G：覆蓋、神經、迭代映射柱 ——
class CircleCover(VGroup):
    """S¹ 的弧覆蓋（ASt.circle_cover 的參數）：arcs = [(中心角度, 半寬角度)]；每段弧畫在不同半徑（radius + (i+1)·gap）上的粗弧，看得到重疊。
    .circle（底下的圓）、.arcs[i]、.overlap(i, j, color) → 底圓上兩弧交集的粗弧（可能兩段）。"""

    def __init__(self, arcs, center=ORIGIN, radius=1.2, colors=None, gap=0.17, width=8.0, base_color=GREY_B, **kwargs):
        super().__init__(**kwargs)
        self.c, self.radius, self.spec = _p3(center), radius, list(arcs)
        colors = colors or COVER_COLORS
        self.colors = colors
        self.circle = Circle(radius=radius, arc_center=self.c).set_stroke(base_color, 2.5)
        self.arcs = VGroup()
        for i, (cdeg, hdeg) in enumerate(arcs):
            a = Arc(start_angle=math.radians(cdeg - hdeg), angle=math.radians(2 * hdeg), radius=radius + (i + 1) * gap, arc_center=self.c)
            self.arcs.add(a.set_stroke(colors[i % len(colors)], width))
        self.add(self.circle, self.arcs)

    def overlap(self, i, j, color=YELLOW, width=9.0, N=720) -> VGroup:
        dist = lambda a, c: abs((a - c + 180.0) % 360.0 - 180.0)   # noqa: E731
        (ci, hi), (cj, hj) = self.spec[i], self.spec[j]
        ins = [dist(360.0 * k / N, ci) < hi and dist(360.0 * k / N, cj) < hj for k in range(N)]
        g = VGroup()
        k = 0
        start = next((s for s in range(N) if not ins[s]), None)
        if start is None:
            return VGroup(Circle(radius=self.radius, arc_center=self.c).set_stroke(color, width))
        runs, cur = [], None
        for m in range(N):
            idx = (start + m) % N
            if ins[idx]:
                cur = [idx, idx] if cur is None else [cur[0], idx]
            elif cur is not None:
                runs.append(cur)
                cur = None
        if cur is not None:
            runs.append(cur)
        for a, b in runs:
            span = ((b - a) % N + 1) * 360.0 / N
            g.add(Arc(start_angle=math.radians(360.0 * a / N), angle=math.radians(span), radius=self.radius, arc_center=self.c).set_stroke(color, width))
            k += 1
        return g


class NerveMob(VGroup):
    """神經（單純複形；ASt.nerve 的輸出）：pos = {頂點: (x, y)}（相對 center、乘 scale）；simplices = [(頂點…)]（3 維以上不畫）。
    三角形填色、邊、頂點（顏色 colors[v]）。.dot(v)、.edge(a, b)、.tri(a, b, c)。"""

    def __init__(self, pos, simplices, colors=None, center=ORIGIN, scale=1.0, dot_radius=0.1, width=4.0, fill_color=GREY_B,
                 fill_opacity=0.3, edge_color=WHITE, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        colors = colors or COVER_COLORS
        P = {v: c + scale * _p3(np.array(p, float)) for v, p in pos.items()}
        self._dots, self._edges, self._tris = {}, {}, {}
        tris, edges, dots = VGroup(), VGroup(), VGroup()
        for s in simplices:
            s = tuple(sorted(s))
            if len(s) == 3:
                m = Polygon(*[P[v] for v in s]).set_fill(fill_color, fill_opacity).set_stroke(width=0)
                self._tris[s] = m
                tris.add(m)
            elif len(s) == 2:
                m = Line(P[s[0]], P[s[1]]).set_stroke(edge_color, width)
                self._edges[s] = m
                edges.add(m)
        for s in simplices:
            if len(s) == 1:
                v = s[0]
                m = Dot(P[v], radius=dot_radius).set_color(colors[v % len(colors)])
                self._dots[v] = m
                dots.add(m)
        self.add(tris, edges, dots)

    def dot(self, v) -> Mobject:
        return self._dots[v]

    def edge(self, a, b) -> Mobject:
        return self._edges[tuple(sorted((a, b)))]

    def tri(self, a, b, c) -> Mobject:
        return self._tris[tuple(sorted((a, b, c)))]


class IteratedCylinder(VGroup):
    """迭代映射柱 M(f_1, f_2) 坐在 Δ² 上（p. 457）：三個頂點上的空間 X_0、X_1、X_2（小橢圓），每條邊上一個映射柱（兩條側線＋淡色），
    邊上標 M(f_1)（X_0–X_1）、M(f_2)（X_1–X_2）、M(f_2f_1)（X_0–X_2），內部淡色。.tri、.blobs、.tubes、.vertex_labels、.edge_labels。"""

    def __init__(self, center=ORIGIN, size=2.6, colors=(A_COLOR, B_COLOR, "#83C167"), font_size=28, blob_w=0.55, blob_h=0.32, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        V = [c + size * np.array(p) for p in ((-0.5, -0.36, 0.0), (0.5, -0.36, 0.0), (0.0, 0.5, 0.0))]
        self.tri = Polygon(*V).set_fill(GREY_D, 0.35).set_stroke(GREY_B, 1.5)
        self.blobs = VGroup(*[Ellipse(width=blob_w, height=blob_h).move_to(v).set_fill(col, 0.5).set_stroke(col, 2.5)
                              for v, col in zip(V, colors)])
        self.tubes = VGroup()
        for i, j in ((0, 1), (1, 2), (0, 2)):
            d = V[j] - V[i]
            n = np.array([-d[1], d[0], 0.0]) / np.linalg.norm(d)
            w = 0.5 * blob_h
            quad = Polygon(V[i] + w * n, V[j] + 0.4 * w * n, V[j] - 0.4 * w * n, V[i] - w * n).set_fill(GREY_B, 0.25).set_stroke(GREY_A, 1.5)
            self.tubes.add(quad)
        names = [r"X_0", r"X_1", r"X_2"]
        offs = [DL, DR, UP]
        self.vertex_labels = VGroup(*[Tex(t, font_size=font_size).next_to(b, o, buff=0.08) for t, b, o in zip(names, self.blobs, offs)])
        mids = [((V[0] + V[1]) / 2, DOWN), ((V[1] + V[2]) / 2, RIGHT + 0.4 * UP), ((V[0] + V[2]) / 2, LEFT + 0.4 * UP)]
        self.edge_labels = VGroup(*[Tex(t, font_size=font_size).next_to(m, o, buff=0.3)
                                    for t, (m, o) in zip((r"M(f_1)", r"M(f_2)", r"M(f_2f_1)"), mids)])
        self.add(self.tri, self.tubes, self.blobs, self.vertex_labels, self.edge_labels)


# —— 三十四、4.H／4.I：對偶表、聯兩端加錐 ——
class DualityTable(VGroup):
    """Eckmann–Hilton 對照表（rows = ASt.DUALITY_TABLE：[(左, 右)]，「中文 $TeX$」的字串，用 mixed 排）：左欄「纖維化這一邊」、右欄「上纖維化這一邊」、中間 ↔。
    .rows[i] = VGroup(左, ↔, 右)、.row(i)、.headers、.rule。"""

    def __init__(self, rows, center=ORIGIN, font_size=24, col_x=2.3, row_h=0.52, headers=("纖維化這一邊", "上纖維化這一邊"),
                 color=WHITE, header_color=GREY_A, arrow_color=YELLOW, **kwargs):
        super().__init__(**kwargs)
        self.headers = VGroup(zh(headers[0], font_size=font_size, color=header_color).move_to(LEFT * col_x),
                              zh(headers[1], font_size=font_size, color=header_color).move_to(RIGHT * col_x))
        self.rule = Line(LEFT * (col_x + 2.0) + DOWN * row_h * 0.55, RIGHT * (col_x + 2.0) + DOWN * row_h * 0.55).set_stroke(GREY_B, 1.5)
        self.rows = VGroup()
        for i, (a, b) in enumerate(rows):
            y = -(i + 1) * row_h - 0.1
            L = _mixed_str(a, font_size, color).move_to(np.array([-col_x, y, 0.0]))
            R = _mixed_str(b, font_size, color).move_to(np.array([col_x, y, 0.0]))
            M = Tex(r"\leftrightarrow", font_size=font_size * 1.2).set_color(arrow_color).move_to(np.array([0.0, y, 0.0]))
            self.rows.add(VGroup(L, M, R))
        self.add(self.headers, self.rule, self.rows)
        self.move_to(_p3(center))

    def row(self, i) -> VGroup:
        return self.rows[i]


class JoinCones(VGroup):
    """P4I.1 的圖（p. 467）：聯 X*Y（左邊直線段 X、右邊 Y，中間連線），兩端加錐 CX（左頂點）、CY（右頂點）。
    壓掉 CX、CY ⇒ Σ(X×Y)；改壓 x_0*Y（.x0Y，三角形：x_0 = X 的下端）與 X*y_0（.Xy0）⇒ ΣX ∨ ΣY ∨ Σ(X∧Y)。
    .X、.Y、.join（連線）、.CX、.CY、.x0Y、.Xy0（填色 0，用 animate.set_fill 亮起）、.labels（labels=False 不建）。"""

    def __init__(self, center=ORIGIN, width=4.2, height=2.0, cone_w=0.9, n_lines=5, x_color=A_COLOR, y_color=B_COLOR,
                 cone_color=GREY_B, hi_color=YELLOW, labels=True, font_size=28, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        xl, xr = c[0] - width / 2 + cone_w, c[0] + width / 2 - cone_w
        top, bot = c[1] + height / 2, c[1] - height / 2
        Xt, Xb = np.array([xl, top, 0.0]), np.array([xl, bot, 0.0])
        Yt, Yb = np.array([xr, top, 0.0]), np.array([xr, bot, 0.0])
        aL, aR = np.array([c[0] - width / 2, c[1], 0.0]), np.array([c[0] + width / 2, c[1], 0.0])
        self.CX = Polygon(aL, Xt, Xb).set_fill(cone_color, 0.25).set_stroke(cone_color, 2)
        self.CY = Polygon(aR, Yt, Yb).set_fill(cone_color, 0.25).set_stroke(cone_color, 2)
        self.join = VGroup()
        for s in np.linspace(0, 1, n_lines):
            for u in np.linspace(0, 1, n_lines):
                self.join.add(Line(Xb + s * (Xt - Xb), Yb + u * (Yt - Yb)).set_stroke(GREY_C, 1.0, opacity=0.6))
        self.x0Y = Polygon(Xb, Yt, Yb).set_fill(hi_color, 0.0).set_stroke(hi_color, 0)
        self.Xy0 = Polygon(Xt, Xb, Yb).set_fill(ORANGE, 0.0).set_stroke(ORANGE, 0)
        self.X = Line(Xb, Xt).set_stroke(x_color, 5)
        self.Y = Line(Yb, Yt).set_stroke(y_color, 5)
        self.labels = VGroup()
        if labels:
            self.labels = VGroup(Tex("X", font_size=font_size).set_color(x_color).next_to(self.X, UP, buff=0.1),
                                 Tex("Y", font_size=font_size).set_color(y_color).next_to(self.Y, UP, buff=0.1),
                                 Tex("CX", font_size=font_size).next_to(aL, LEFT, buff=0.08),
                                 Tex("CY", font_size=font_size).next_to(aR, RIGHT, buff=0.08),
                                 Tex("x_0", font_size=int(font_size * 0.8)).next_to(Xb, DOWN, buff=0.06),
                                 Tex("y_0", font_size=int(font_size * 0.8)).next_to(Yb, DOWN, buff=0.06))
        self.add(self.CX, self.CY, self.join, self.x0Y, self.Xy0, self.X, self.Y, self.labels)


# —— 三十五、4.J／4.K：懸垂裡的迴圈、時間條、黎曼球面上的點 ——
def _sphere_pt(theta, phi):
    return np.array([math.sin(phi) * math.cos(theta), math.sin(phi) * math.sin(theta), math.cos(phi)])


class SuspensionLoops(VGroup):
    """ΣS¹（畫成球面，View3D 投影）裡的迴圈 λ(x)（p. 470）：經過赤道上 x（角度 θ）的經線，從北極到南極（兩極與 x_0 的經線都壓成基點）。
    .outline、.equator、.base_meridian（x_0 的經線，虛）、.loops[k]（第 k 個 θ 的經線，前實後淡）、.poles。"""

    def __init__(self, center=ORIGIN, radius=1.3, angles=None, colors=None, theta=-25, phi=72, width=4.0,
                 back_opacity=0.3, n=49, **kwargs):
        super().__init__(**kwargs)
        view = View3D(theta=theta, phi=phi, scale=radius, center=_p3(center))
        self.view = view
        if angles is None:                       # 預設：正對觀眾的經線兩側各一條（看得清楚）
            ts0 = np.linspace(0, TAU, 360, endpoint=False)
            t0 = float(ts0[int(np.argmax([view.depth(_sphere_pt(t, PI / 2)) for t in ts0]))])
            angles = (t0 - 0.9, t0, t0 + 0.9)
            x0_angle = t0 + PI
        else:
            x0_angle = PI
        colors = colors or [YELLOW, ORANGE, "#83C167", A_COLOR, B_COLOR]
        self.outline = Circle(radius=radius, arc_center=_p3(center)).set_stroke(GREY_A, 2.0)
        ts = np.linspace(0, TAU, 97)
        eq = [_sphere_pt(t, PI / 2) for t in ts]
        self.equator = _runs(view, eq, [view.depth(p) >= 0 for p in eq], GREY_B, 2.0, 1.0, 0.3)

        def meridian(th, col, w, opa):
            ps = [_sphere_pt(th, f) for f in np.linspace(0, PI, n)]
            return _runs(view, ps, [view.depth(p) >= 0 for p in ps], col, w, opa, back_opacity * opa)
        self.base_meridian = meridian(x0_angle, GREY_B, 2.5, 0.7)
        self.loops = VGroup(*[meridian(th, colors[k % len(colors)], width, 1.0) for k, th in enumerate(angles)])
        self.poles = VGroup(Dot(view.project(np.array([0, 0, 1.0])), radius=0.07), Dot(view.project(np.array([0, 0, -1.0])), radius=0.07))
        self.add(self.outline, self.equator, self.base_meridian, self.loops, self.poles)


def loop_time_bar(ds, colors=None, center=ORIGIN, width=4.0, height=0.3, min_w=0.02) -> VGroup:
    """迴圈的乘積 λ(x_1)⋯λ(x_k) 的時間分配（p. 471）：長度依 d(x_i) 正規化成總長 width 的一列長方形（d → 0 的那段變窄，最窄 min_w）。"""
    colors = colors or [YELLOW, ORANGE, "#83C167", A_COLOR, B_COLOR]
    tot = sum(max(d, 0.0) for d in ds) or 1.0
    ws = [max(width * max(d, 0.0) / tot, min_w) for d in ds]
    x = -sum(ws) / 2
    g = VGroup()
    for k, w in enumerate(ws):
        g.add(Rectangle(width=w, height=height).move_to(np.array([x + w / 2, 0.0, 0.0])).set_fill(colors[k % len(colors)], 0.8).set_stroke(WHITE, 1.0))
        x += w
    return g.move_to(_p3(center))


def riemann_xyz(w) -> np.ndarray:
    """黎曼球面：w ∈ ℂ 的反立體投影（從北極），None／∞ → 北極 (0, 0, 1)。"""
    if w is None or (isinstance(w, complex) and math.isinf(abs(w))) or (isinstance(w, float) and math.isinf(w)):
        return np.array([0.0, 0.0, 1.0])
    w = complex(w)
    d = 1 + abs(w) ** 2
    return np.array([2 * w.real / d, 2 * w.imag / d, (abs(w) ** 2 - 1) / d])


def riemann_points(view, ws, colors=None, radius=1.2, dot_radius=0.08, back_opacity=0.35) -> VGroup:
    """E4K.4：黎曼球面（sphere_wireframe）與點 w（None = ∞，北極）。回傳 VGroup(球, 點群)；.sphere、.dots。點會動時配 always_redraw。"""
    colors = colors or [YELLOW, ORANGE, "#83C167", A_COLOR, B_COLOR]
    sph = sphere_wireframe(view, radius=radius)
    dots = VGroup()
    for k, w in enumerate(ws):
        p = radius * riemann_xyz(w)
        d = Dot(view.project(p), radius=dot_radius).set_color(colors[k % len(colors)])
        if view.depth(p) < 0:
            d.set_opacity(back_opacity)
        dots.add(d)
    g = VGroup(sph, dots)
    g.sphere, g.dots = sph, dots
    return g


# —— 三十六、4.L：Pascal mod p、冪之間的連線、𝒜(1)、殼、兩錐 ——
class PascalModP(VGroup):
    """Pascal 三角形 mod p 的第 0..rows 列（p. 491–492）：每列每個餘數一個 VMobject（0 淡色，1 黃、2 橘、…）；.row(n)、.row_box(n)、.cell_center(n, k)。rows ≤ 32。"""

    def __init__(self, rows=18, p=3, center=ORIGIN, cell=0.2, colors=None, zero_color=GREY_C, zero_opacity=0.3, gap=0.14, **kwargs):
        super().__init__(**kwargs)
        colors = colors or RESIDUE_COLORS
        self.cell, self.nrows, self.p = cell, rows, p
        s = cell * (1 - gap) / 2
        self._rows = []
        for n in range(rows + 1):
            groups = {}
            for k in range(n + 1):
                x, y = (k - n / 2) * cell, -n * cell
                r = math.comb(n, k) % p
                m = groups.setdefault(r, VMobject())
                m.start_new_path(np.array([x - s, y - s, 0.0]))
                for px, py in ((x + s, y - s), (x + s, y + s), (x - s, y + s), (x - s, y - s)):
                    m.add_line_to(np.array([px, py, 0.0]))
            row = VGroup()
            for r in sorted(groups):
                m = groups[r].set_stroke(width=0)
                m.set_fill(zero_color, zero_opacity) if r == 0 else m.set_fill(colors.get(r, WHITE), 1.0)
                row.add(m)
            self._rows.append(row)
        self.add(*self._rows)
        self.move_to(_p3(center))
        self._shift = self.get_center() - np.array([0.0, -rows * cell / 2, 0.0])

    def row(self, n) -> VGroup:
        return self._rows[n]

    def row_box(self, n, color=GREEN, buff=0.04) -> Mobject:
        return SurroundingRectangle(self._rows[n], buff=buff).set_stroke(color, 2.5)

    def cell_center(self, n, k) -> np.ndarray:
        return self._shift + np.array([(k - n / 2) * self.cell, -n * self.cell, 0.0])


class PowerLinks(VGroup):
    """冪之間的連線（E4L.3）：一列 base^1 … base^N，links = [(a, b)] 每對畫一條往上拱的弧（≤ 64 條；a < b）。
    .labels[n−1]、.label(n)、.arcs、.arc_of(a, b)。links 由 ASt.sq_rp(n)（mod 2）或 P^i 的二項式（mod 3）算。"""

    def __init__(self, N, links, center=ORIGIN, spacing=0.42, font_size=20, base="x", color=WHITE, arc_color=YELLOW,
                 arc_width=1.6, height=0.55, **kwargs):
        super().__init__(**kwargs)
        assert len(links) <= 64, "弧太多（> 64）：把 N 調小"
        self.labels = VGroup(*[Tex(f"{base}^{{{n}}}", font_size=font_size).set_color(color).move_to(np.array([(n - (N + 1) / 2) * spacing, 0.0, 0.0]))
                               for n in range(1, N + 1)])
        self.arcs, self._keys = VGroup(), []
        top = max(m.get_top()[1] for m in self.labels) + 0.05
        for a, b in links:
            pa = np.array([self.labels[a - 1].get_x(), top, 0.0])
            pb = np.array([self.labels[b - 1].get_x(), top, 0.0])
            ang = -min(2.6, 1.6 + 0.06 * (b - a))
            self.arcs.add(ArcBetweenPoints(pa, pb, angle=ang).set_stroke(arc_color, arc_width, opacity=0.85))
            self._keys.append((a, b))
        self.add(self.arcs, self.labels)
        self.move_to(_p3(center))

    def label(self, n) -> Mobject:
        return self.labels[n - 1]

    def arc_of(self, a, b) -> Mobject:
        return self.arcs[self._keys.index((a, b))]


class A1Diagram(VGroup):
    """p. 518：𝒜(1) = ⟨Sq¹, Sq²⟩ 的 8 個基（ASt.a1_diagram()：位置 (度數, 列)）；斜線 = 左乘 Sq¹（藍）、橫弧 = 左乘 Sq²（紅）。
    .dots[i]、.labels[i]、.node(i) = VGroup(點, 標籤)、.sq1、.sq2（邊的群組，與 ASt.a1_diagram()["edges"] 同順序）。"""

    def __init__(self, center=ORIGIN, unit_x=1.0, unit_y=0.95, font_size=22, dot_radius=0.07, sq1_color=SQ1_COLOR, sq2_color=SQ2_COLOR,
                 width=3.0, **kwargs):
        super().__init__(**kwargs)
        data = ASt.a1_diagram()
        P = [np.array([d * unit_x, r * unit_y, 0.0]) for d, r in data["pos"]]
        self.dots = VGroup(*[Dot(p, radius=dot_radius).set_color(WHITE) for p in P])
        self.labels = VGroup()
        for (d, r), p, name in zip(data["pos"], P, data["names"]):
            t = Tex(name, font_size=font_size).set_color(GREY_A)
            t.next_to(p, DOWN if r < 0 else UP, buff=0.12)
            self.labels.add(t)
        self.sq1 = VGroup(*[Line(P[a], P[b]).set_stroke(sq1_color, width) for a, b in data["edges"][1]])
        self.sq2 = VGroup(*[ArcBetweenPoints(P[a], P[b], angle=-0.45).set_stroke(sq2_color, width) for a, b in data["edges"][2]])
        self.add(self.sq1, self.sq2, self.dots, self.labels)
        self.move_to(_p3(center))

    def node(self, i) -> VGroup:
        return VGroup(self.dots[i], self.labels[i])


class ShellSpheres(VGroup):
    """Γ¹S¹ 的殼（p. 505 邊圖）：兩個同心球面（內、外）、各自的赤道（虛線），幾支箭頭把內球赤道上方的點接到外球赤道下方的鏡像點（以赤道反射黏起來）。
    .inner、.outer、.equators、.glue。"""

    def __init__(self, center=ORIGIN, r_in=0.75, r_out=1.45, color=A_COLOR, glue_color=YELLOW, n_glue=3, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        self.inner = Circle(radius=r_in, arc_center=c).set_stroke(color, 2.5).set_fill(color, 0.12)
        self.outer = Circle(radius=r_out, arc_center=c).set_stroke(color, 2.5)
        self.equators = VGroup(*[DashedVMobject(Ellipse(width=2 * r, height=0.5 * r).move_to(c), num_dashes=18).set_stroke(GREY_A, 1.5)
                                 for r in (r_in, r_out)])
        self.glue = VGroup()
        for k in range(n_glue):
            a = PI * (0.25 + 0.5 * k / max(n_glue - 1, 1))
            p = c + r_in * np.array([math.cos(a), math.sin(a), 0.0])
            q = c + r_out * np.array([math.cos(a), -math.sin(a), 0.0])
            self.glue.add(Arrow(p, q, buff=0.06, thickness=1.6, fill_color=glue_color))
        self.add(self.outer, self.inner, self.equators, self.glue)


class TwoCones(VGroup):
    """P4L.11 的圖（p. 498）：S^{n+3} = 兩個錐 C S^{n+2} 沿赤道 S^{n+2} 黏起來；上錐 → C(S^{n+1})（Ση 的錐）、下錐 → Sⁿ（(Ση)η 的零倫）。
    .upper、.lower（填色三角形）、.equator（橢圓）、.apex_up、.apex_down。"""

    def __init__(self, center=ORIGIN, width=2.4, height=2.6, up_color=A_COLOR, down_color=B_COLOR, eq_color=YELLOW, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        L, R = c + LEFT * width / 2, c + RIGHT * width / 2
        self.apex_up, self.apex_down = c + UP * height / 2, c + DOWN * height / 2
        self.upper = Polygon(self.apex_up, L, R).set_fill(up_color, 0.25).set_stroke(up_color, 2.5)
        self.lower = Polygon(self.apex_down, L, R).set_fill(down_color, 0.25).set_stroke(down_color, 2.5)
        self.equator = Ellipse(width=width, height=0.32 * width).move_to(c).set_stroke(eq_color, 3)
        self.add(self.upper, self.lower, self.equator)


# =============================================================================
# 三十七–四十三：第 3 章附加主題 3.A–3.H；數學在 utils/at_cohomology_x.py，記作 ACx；試渲染 scenes/a300b_draw_test.py
# =============================================================================
try:                                    # 第 3 章附加主題的數學模組（同上）
    from . import at_cohomology_x as ACx
except ImportError:
    from .. import at_cohomology_x as ACx

PLUS_COLOR, MINUS_COLOR = A_COLOR, B_COLOR          # σ+Tσ／σ−Tσ、正面／反面
BETA_COLOR = "#83C167"                              # Bockstein 的箭頭與線段
INV_COLOR = YELLOW                                  # 不變量、Tor 類、留下來的項


def _mono_tex(base: str, k: int) -> str:
    return "1" if k == 0 else (base if k == 1 else rf"{base}^{{{k}}}")


# —— 三十七、3.A／3.B：叉積的胞腔點陣、洗牌 ——
class CrossCellGrid(VGroup):
    """E3B.4（p. 272）：X×Y 的胞腔 e^a×e^b 排成點陣（a 往右、b 往上；a = 0..na−1、b = 0..nb−1）。
    arrows = [((a, b), (a′, b′), 標籤 TeX)]（非零的胞腔邊界）；arrows = None 且給 m、n 時用 Moore 空間 S¹∪_m e² × S¹∪_n e² 的邊界：
    e²×e^b → e¹×e^b 標 m（橫）、e^a×e² → e^a×e¹ 標 ±n（縱，號 (−1)^a）。
    .dot(a, b)、.label(a, b)、.arrow_mobs（VGroup(箭頭, 標籤)，與 arrows 同順序）、.axes（X、Y 字）、.ring(cells, color) → 新物件（圈住幾個點）。"""

    def __init__(self, na=3, nb=3, arrows=None, m=None, n=None, center=ORIGIN, spacing=1.35, font_size=22, dot_color=WHITE,
                 arrow_color=ORANGE, labels=True, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        self.sp = spacing
        self._pos = {(a, b): c + np.array([(a - (na - 1) / 2) * spacing, (b - (nb - 1) / 2) * spacing, 0.0]) for a in range(na) for b in range(nb)}
        if arrows is None and m is not None:
            arrows = [((2, b), (1, b), str(m)) for b in range(nb) if na > 2]
            arrows += [((a, 2), (a, 1), (str(n) if a % 2 == 0 else f"-{n}")) for a in range(na) if nb > 2]
        self.arrow_list = arrows or []
        self.dots = VGroup(*[Dot(p, radius=0.07).set_color(dot_color) for p in self._pos.values()])
        self._dot = dict(zip(self._pos.keys(), self.dots))
        self.labels = VGroup()
        self._lab = {}
        if labels:
            for (a, b), p in self._pos.items():
                t = Tex(rf"e^{{{a}}}\times e^{{{b}}}", font_size=font_size).set_color(GREY_A).next_to(p, DR, buff=0.12)
                self._lab[(a, b)] = t
                self.labels.add(t)
        self.arrow_mobs = VGroup()
        for (s, t, lab) in self.arrow_list:
            ar = Arrow(self._pos[s], self._pos[t], buff=0.12, thickness=2.0, fill_color=arrow_color)
            side = UP if s[1] == t[1] else LEFT
            lt = Tex(lab, font_size=font_size + 4).set_color(arrow_color).next_to(ar, side, buff=0.04)
            self.arrow_mobs.add(VGroup(ar, lt))
        lo = min(p[1] for p in self._pos.values()) - 0.55
        le = min(p[0] for p in self._pos.values()) - 0.55
        self.axes = VGroup(Tex("X", font_size=font_size + 6).set_color(GREY_B).move_to(np.array([c[0], lo, 0.0])),
                           Tex("Y", font_size=font_size + 6).set_color(GREY_B).move_to(np.array([le, c[1], 0.0])))
        self.add(self.arrow_mobs, self.dots, self.labels, self.axes)

    def dot(self, a, b) -> Mobject:
        return self._dot[(a, b)]

    def label(self, a, b) -> Mobject:
        return self._lab[(a, b)]

    def ring(self, cells, color=INV_COLOR, pad=0.22) -> VGroup:
        return VGroup(*[Circle(radius=pad, arc_center=self._pos[c]).set_stroke(color, 3) for c in cells])


class ShuffleSimplices(VGroup):
    """單純叉積的格路徑（p. 278）：Δ^m×Δ^n 的每條格路徑 σ（ACx.shuffles）畫成一個 m×n 小格子：路徑（黃）、路徑下方的格子（|σ| 個，淡填色）、
    下面標 |σ| 與號。(m, n) = (1, 1) 且 square=True 時另畫正方形 Δ¹×Δ¹ 切成兩個三角形（.simplices[k] 對應 .paths[k]）。
    .paths[k] = VGroup(格子, 填色, 路徑, 標籤)、.shuffle_data（ACx.shuffles 的結果；不能叫 .data：會蓋掉 Mobject.data）、.square。Δ²×Δ¹ 的三個四面體用 AD.prism_mob(view, 2)。"""

    def __init__(self, m=1, n=1, center=ORIGIN, cell=0.42, gap=0.55, square=True, square_size=1.6, font_size=22,
                 path_color=INV_COLOR, fill_color=A_COLOR, colors=None, **kwargs):
        super().__init__(**kwargs)
        self.shuffle_data = ACx.shuffles(m, n)
        cols = colors or PRISM_COLORS
        self.paths = VGroup()
        for k, (steps, area, sgn, verts) in enumerate(self.shuffle_data):
            grid = VGroup()
            for i in range(m + 1):
                grid.add(Line([i * cell, 0, 0], [i * cell, n * cell, 0]).set_stroke(GREY_B, 1.2))
            for j in range(n + 1):
                grid.add(Line([0, j * cell, 0], [m * cell, j * cell, 0]).set_stroke(GREY_B, 1.2))
            fills = VGroup()
            for (i0, j0), (i1, j1) in zip(verts, verts[1:]):
                if i1 > i0:
                    for j in range(j0):
                        fills.add(Square(side_length=cell * 0.9).move_to([(i0 + 0.5) * cell, (j + 0.5) * cell, 0])
                                  .set_fill(fill_color, 0.35).set_stroke(width=0))
            path = VMobject().set_points_as_corners([[i * cell, j * cell, 0] for i, j in verts]).set_stroke(cols[k % len(cols)] if square and (m, n) == (1, 1) else path_color, 4)
            lab = Tex(rf"|\sigma|={area},\ {'+' if sgn > 0 else '-'}", font_size=font_size).set_color(GREY_A)
            lab.next_to(grid, DOWN, buff=0.12)
            self.paths.add(VGroup(grid, fills, path, lab))
        self.paths.arrange(RIGHT, buff=gap, aligned_edge=DOWN)
        self.square = VGroup()
        self.simplices = VGroup()
        if square and (m, n) == (1, 1):
            s = square_size
            box = Square(side_length=s).set_stroke(WHITE, 2.5)
            o = box.get_corner(DL)
            for k, (_, _, _, verts) in enumerate(self.shuffle_data):
                self.simplices.add(Polygon(*[o + np.array([i * s, j * s, 0.0]) for i, j in verts])
                                   .set_fill(cols[k % len(cols)], 0.3).set_stroke(cols[k % len(cols)], 2.5))
            diag = Line(o, o + np.array([s, s, 0.0])).set_stroke(WHITE, 2.5)
            self.square = VGroup(box, diag)
            whole = VGroup(VGroup(self.simplices, self.square), self.paths).arrange(RIGHT, buff=0.9)
            self.add(whole)
        else:
            self.add(self.paths)
        self.move_to(_p3(center))


# —— 三十八、3.C：多項式的卷積、餘乘法的一列 ——
class CoeffConvolution(VGroup):
    """ℂP^∞ 的乘法（p. 282）：兩列係數 a、b 與乘積 c = a*b（ACx.cp_inf_mult），同次方對齊；上面標 z^k。
    .row_a[i]、.row_b[j]、.row_c[k]（每個 = VGroup(框, 數字)）、.headers；.links(k) → 新物件（a_i、b_{k−i} 到 c_k 的連線）。"""

    def __init__(self, a, b, center=ORIGIN, cell=0.62, font_size=30, var="z", names=(r"a", r"b", r"a\cdot b"),
                 colors=(A_COLOR, B_COLOR, INV_COLOR), **kwargs):
        super().__init__(**kwargs)
        c = ACx.cp_inf_mult(list(a), list(b))["conv"]
        self.a, self.b, self.c = list(a), list(b), c
        K = len(c)
        self.cell = cell

        def row(vals, y, col):
            g = VGroup()
            for k, v in enumerate(vals):
                box = Square(side_length=cell * 0.9).move_to([k * cell, y, 0]).set_stroke(col, 2)
                g.add(VGroup(box, Tex(str(v), font_size=font_size).move_to(box)))
            return g
        self.row_a = row(self.a, 1.25 * cell, colors[0])
        self.row_b = row(self.b, 0.0, colors[1])
        self.row_c = row(c, -1.7 * cell, colors[2])
        self.headers = VGroup(*[Tex(_mono_tex(var, k), font_size=font_size - 4).set_color(GREY_A).move_to([k * cell, 2.3 * cell, 0])
                                for k in range(K)])
        self.names = VGroup(*[Tex(t, font_size=font_size - 2).set_color(col).next_to(r[0], LEFT, buff=0.25)
                              for t, r, col in zip(names, (self.row_a, self.row_b, self.row_c), colors)])
        self.add(self.headers, self.row_a, self.row_b, self.row_c, self.names)
        self.move_to(_p3(center))

    def links(self, k, color=GREY_B) -> VGroup:
        g = VGroup()
        for i in range(len(self.a)):
            j = k - i
            if 0 <= j < len(self.b) and self.a[i] and self.b[j]:
                g.add(Line(self.row_a[i][0].get_bottom(), self.row_c[k][0].get_top()).set_stroke(A_COLOR, 2, opacity=0.8))
                g.add(Line(self.row_b[j][0].get_bottom(), self.row_c[k][0].get_top()).set_stroke(B_COLOR, 2, opacity=0.8))
        return g


class CoproductRow(VGroup):
    """Δ(α^n) = Σ C(n,i) α^i⊗α^{n−i}（E3C.1）排成一列；p > 0 時係數 ≡ 0 mod p 的項記在 .zero（E3C.3）。
    .terms[i]（i = 0..n）、.plus、.zero（索引）、.fade_zero(opacity) → [動畫]、.box_alive(color) → 新物件（框住留下來的中間項）。"""

    def __init__(self, n=6, p=0, center=ORIGIN, font_size=28, base=r"\alpha", max_width=12.5, show_coef=True, **kwargs):
        super().__init__(**kwargs)
        self.n, self.p = n, p
        self.terms, self.plus = VGroup(), VGroup()
        row = VGroup()
        for i in range(n + 1):
            cnum = math.comb(n, i)
            coef = "" if (cnum == 1 or not show_coef) else rf"{cnum}\,"
            t = Tex(coef + _mono_tex(base, i) + r"\otimes " + _mono_tex(base, n - i), font_size=font_size)
            self.terms.add(t)
            row.add(t)
            if i < n:
                pl = Tex("+", font_size=font_size)
                self.plus.add(pl)
                row.add(pl)
        row.arrange(RIGHT, buff=0.14)
        if row.get_width() > max_width:
            row.set_width(max_width)
        self.zero = [i for i in range(n + 1) if p and math.comb(n, i) % p == 0]
        self.add(row)
        self.move_to(_p3(center))

    def fade_zero(self, opacity=0.2) -> list:
        return [self.terms[i].animate.set_opacity(opacity) for i in self.zero]

    def box_alive(self, color=INV_COLOR) -> VGroup:
        return VGroup(*[SurroundingRectangle(self.terms[i], buff=0.06).set_stroke(color, 2.5)
                        for i in range(1, self.n) if i not in self.zero])


# —— 三十九、3.D：旋轉球、兩面鏡子、經線加倍、子集胞腔、皮帶 ——
class RotationBall(VGroup):
    """SO(3) ≈ ℝP³（p. 293）：半徑 π 的球（線框，畫面半徑 radius）裡的旋轉向量 x（繞 x 轉 |x|π）；邊界上一對對蹠點（同一個旋轉）。
    view 決定位置（View3D(center=…)）。.ball、.boundary_pair(u) → 新物件（兩點＋虛線）、.vector_arrow(x) → 新箭頭（|x| ≤ 1；配 always_redraw）。"""

    def __init__(self, view, radius=1.4, lats=(0,), n_lon=4, color=WIRE_COLOR, **kwargs):
        super().__init__(**kwargs)
        self.view, self.r = view, radius
        self.ball = sphere_wireframe(view, radius=radius, lats=lats, n_lon=n_lon, color=color)
        self.origin = Dot(view.project(ORIGIN), radius=0.05).set_color(WHITE)
        self.add(self.ball, self.origin)

    def _pt(self, x):
        return self.view.project(self.r * np.asarray(x, float))

    def vector_arrow(self, x, color=INV_COLOR) -> Mobject:
        x = np.asarray(x, float)
        if np.linalg.norm(x) < 0.03:
            return Dot(self._pt(ORIGIN), radius=0.06).set_color(color)
        return Arrow(self._pt(ORIGIN), self._pt(x), buff=0.0, thickness=2.5, fill_color=color)

    def boundary_pair(self, u, color=ORANGE) -> VGroup:
        u = np.asarray(u, float) / np.linalg.norm(u)
        p, q = self._pt(u), self._pt(-u)
        return VGroup(Dot(p, radius=0.08).set_color(color), Dot(q, radius=0.08).set_color(color),
                      DashedLine(p, q, dash_length=0.1).set_stroke(color, 1.5))


class ReflectionPair(VGroup):
    """ρ(v) = r(v) r(e_1)（p. 294）：兩面鏡子（e_1^⊥ 與 v^⊥，v 與 e_1 夾 theta 度）合成旋轉 2θ。單位圓（畫面半徑 radius）、
    w（白）→ r(e_1)w（藍）→ r(v)r(e_1)w（黃）、從 w 到最後的弧（標 2θ）。.mirror1、.mirror2、.vecs、.arc、.labels。"""

    def __init__(self, center=ORIGIN, radius=1.3, theta=30, w_angle=20, font_size=26, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        th = math.radians(theta)
        v = np.array([math.cos(th), math.sin(th)])
        e1 = np.array([1.0, 0.0])
        w = np.array([math.cos(math.radians(w_angle)), math.sin(math.radians(w_angle))])
        w1 = ACx.reflection(e1) @ w
        w2 = ACx.reflection(v) @ w1

        def P(x):
            return c + radius * np.array([x[0], x[1], 0.0])
        self.circle = Circle(radius=radius, arc_center=c).set_stroke(GREY_B, 1.5)
        m1 = np.array([0.0, 1.0])
        m2 = np.array([-math.sin(th), math.cos(th)])
        self.mirror1 = DashedLine(P(-1.15 * m1), P(1.15 * m1), dash_length=0.1).set_stroke(A_COLOR, 2.5)
        self.mirror2 = DashedLine(P(-1.15 * m2), P(1.15 * m2), dash_length=0.1).set_stroke(B_COLOR, 2.5)
        self.vecs = VGroup(*[Arrow(c, P(x), buff=0.0, thickness=2.2, fill_color=col) for x, col in ((w, WHITE), (w1, A_COLOR), (w2, INV_COLOR))])
        a0 = math.atan2(w[1], w[0])
        self.arc = Arc(start_angle=a0, angle=2 * th, radius=radius * 0.45, arc_center=c).set_stroke(INV_COLOR, 3)
        self.labels = VGroup(Tex(r"e_1^{\perp}", font_size=font_size).set_color(A_COLOR).next_to(P(1.15 * m1), UP, buff=0.05),
                             Tex(r"v^{\perp}", font_size=font_size).set_color(B_COLOR).next_to(P(1.15 * m2), UL, buff=0.05),
                             Tex(r"2\theta", font_size=font_size).set_color(INV_COLOR)
                             .move_to(c + radius * 0.68 * np.array([math.cos(a0 + th), math.sin(a0 + th), 0.0])))
        self.add(self.circle, self.mirror1, self.mirror2, self.vecs, self.arc, self.labels)


class MeridianDoubling(VGroup):
    """p. 295 的邊圖：一條經線（圓，南極在下）；下半條上與南極夾 ψ 的點 → r(v)(e_n) 與南極夾 2ψ（ACx.meridian_double）。
    .circle、.lower（下半條，橘）、.src[k]、.dst[k]、.arrows[k]、.poles（S、N 的字）。"""

    def __init__(self, center=ORIGIN, radius=1.2, psis=(20, 45, 70), font_size=24, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)

        def P(ang):                                     # 與南極夾 ang（弧度），往右繞
            return c + radius * np.array([math.sin(ang), -math.cos(ang), 0.0])
        self.circle = Circle(radius=radius, arc_center=c).set_stroke(GREY_B, 2)
        self.lower = VMobject().set_points_as_corners([P(a) for a in np.linspace(0, PI / 2, 30)]).set_stroke(ORANGE, 5)
        self.src, self.dst, self.arrows = VGroup(), VGroup(), VGroup()
        for d in psis:
            a = math.radians(d)
            b = ACx.meridian_double(a)
            self.src.add(Dot(P(a), radius=0.07).set_color(ORANGE))
            self.dst.add(Dot(P(b), radius=0.07).set_color(INV_COLOR))
            self.arrows.add(Arrow(P(a), P(b), buff=0.1, thickness=1.8, fill_color=GREY_A))
        self.poles = VGroup(Tex("S", font_size=font_size).next_to(P(0), DOWN, buff=0.08),
                            Tex("N", font_size=font_size).next_to(P(PI), UP, buff=0.08))
        self.add(self.circle, self.lower, self.arrows, self.src, self.dst, self.poles)


class SubsetCells(VGroup):
    """P3D.1：SO(n) 的胞腔 e^I ↔ 容許序列 n > i_1 > ⋯ > i_m > 0（ACx.so_cells(n)；共 2^{n−1} 個），依維數排成欄（x = 維數·unit_x），
    同維上下疊；下面維數刻度。.node(I)、.column(d)、.ticks。"""

    def __init__(self, n=4, center=ORIGIN, unit_x=0.8, unit_y=0.5, font_size=24, color=WHITE, tick_color=GREY_B, **kwargs):
        super().__init__(**kwargs)
        cells = ACx.so_cells(n)
        self._node, self._col = {}, {}
        dims = sorted({sum(c) for c in cells})
        for d in dims:
            same = [c for c in cells if sum(c) == d]
            col = VGroup()
            for k, I in enumerate(same):
                tex = "e^{0}" if not I else "".join(rf"e^{{{i}}}" for i in I)
                t = Tex(tex, font_size=font_size).set_color(color).move_to([d * unit_x, ((len(same) - 1) / 2 - k) * unit_y, 0])
                self._node[I] = t
                col.add(t)
            self._col[d] = col
        top = max(c.get_bottom()[1] for c in self._col.values())
        bottom = min(c.get_bottom()[1] for c in self._col.values()) - 0.35
        self.ticks = VGroup(*[Tex(str(d), font_size=font_size - 4).set_color(tick_color).move_to([d * unit_x, bottom, 0]) for d in dims])
        self.add(*self._col.values(), self.ticks)
        self.move_to(_p3(center))

    def node(self, I) -> Mobject:
        return self._node[tuple(I)]

    def column(self, d) -> VGroup:
        return self._col[d]


class BeltRibbon(VGroup):
    """（書外）皮帶把戲：一條帶子沿 x 方向，扭轉角 θ(x) 從 0 線性到 t·turns·2π（.set_t(t)）；每小段的寬度 ∝ |cos θ|、顏色依正反面（藍／紅）。
    兩端：左邊固定的牆、右邊的「手」（小方塊）。.strips（n 段）、.ends。配 ValueTracker＋add_updater。"""

    def __init__(self, length=4.0, width=0.6, center=ORIGIN, turns=1.0, n=60, **kwargs):
        super().__init__(**kwargs)
        self.c, self.L, self.w, self.turns, self.n = _p3(center), length, width, turns, n
        self.strips = VGroup(*[VMobject().set_stroke(width=0.5) for _ in range(n)])
        x0, x1 = self.c[0] - length / 2, self.c[0] + length / 2
        self.ends = VGroup(Line([x0, self.c[1] - width, 0], [x0, self.c[1] + width, 0]).set_stroke(GREY_A, 6),
                           Square(side_length=0.3).move_to([x1 + 0.15, self.c[1], 0]).set_fill(GREY_A, 0.6).set_stroke(GREY_A, 2))
        self.add(self.strips, self.ends)
        self.set_t(0.0)

    def set_t(self, t):
        t = float(t)
        xs = np.linspace(-self.L / 2, self.L / 2, self.n + 1)
        for k in range(self.n):
            hs = []
            for x in (xs[k], xs[k + 1]):
                th = t * self.turns * TAU * (x + self.L / 2) / self.L
                hs.append(max(abs(math.cos(th)), 0.04) * self.w / 2)
            thm = t * self.turns * TAU * ((xs[k] + xs[k + 1]) / 2 + self.L / 2) / self.L
            col = PLUS_COLOR if math.cos(thm) >= 0 else MINUS_COLOR
            pts = [self.c + np.array([xs[k], -hs[0], 0]), self.c + np.array([xs[k + 1], -hs[1], 0]),
                   self.c + np.array([xs[k + 1], hs[1], 0]), self.c + np.array([xs[k], hs[0], 0]), self.c + np.array([xs[k], -hs[0], 0])]
            self.strips[k].set_points_as_corners(pts).set_fill(col, 0.75).set_stroke(col, 0.5)
        return self


# —— 四十、3.E：β 的梯子、格子、圖 ——
class BetaLadder(VGroup):
    """透鏡空間的 β 梯子（E3E.2）：labels[i]（TeX）放在高度 degrees[i]·unit，奇數維在左欄、偶數維在右欄；arrows = [(i, j, 標籤)] 畫 i → j 的 β 箭頭。
    預設 lens(n)：1, x, y, xy, y², …（度數 0..2n+1）與 x→y、xy^k→y^{k+1}。.nodes[i]、.arrows、.ticks。"""

    def __init__(self, labels=None, degrees=None, arrows=None, n=2, center=ORIGIN, unit=0.55, col_gap=1.6, font_size=28,
                 arrow_color=BETA_COLOR, **kwargs):
        super().__init__(**kwargs)
        if labels is None:
            labels, degrees, arrows = [], [], []
            for d in range(2 * n + 2):
                k, e = divmod(d, 2)
                labels.append(("x" if e else "") + (_mono_tex("y", k) if (k or not e) else ""))
                degrees.append(d)
            labels[0] = "1"
            arrows = [(d, d + 1, r"\beta") for d in range(1, 2 * n + 1, 2)]
        self.nodes = VGroup()
        for lab, d in zip(labels, degrees):
            x = -col_gap / 2 if d % 2 else col_gap / 2
            self.nodes.add(Tex(lab, font_size=font_size).move_to([x, d * unit, 0]))
        self.arrows = VGroup()
        for i, j, lab in (arrows or []):
            ar = Arrow(self.nodes[i].get_right(), self.nodes[j].get_left(), buff=0.12, thickness=2.0, fill_color=arrow_color)
            self.arrows.add(VGroup(ar, Tex(lab, font_size=font_size - 6).set_color(arrow_color).next_to(ar.get_center(), UP, buff=0.04)))
        x0 = -col_gap / 2 - 1.0
        self.ticks = VGroup(*[Tex(str(d), font_size=font_size - 8).set_color(GREY_B).move_to([x0, d * unit, 0]) for d in sorted(set(degrees))])
        self.add(self.ticks, self.arrows, self.nodes)
        self.move_to(_p3(center))


class BetaLattice(VGroup):
    """p. 306 的圖：x^a y^b 的格點（0..N；ACx.lattice_beta_edges(N)）與 β 的線段（a 奇 → (a+1, b)、b 奇 → (a, b+1)）。
    點型："oo"（兩個指數都奇）實心點、"mixed" 菱形、"ee"（都偶）空心圓（全部在 .marks；不叫 .points）。.point(a, b)、.edge_mobs、.square(i, j, color) → 新物件（方塊 [i,i+1]×[j,j+1] 的填色）、
    .axis_labels（x^a、y^b）。"""

    def __init__(self, N=6, center=ORIGIN, unit=0.55, edge_color=BETA_COLOR, font_size=20, axis_labels=True, **kwargs):
        super().__init__(**kwargs)
        data = ACx.lattice_beta_edges(N)
        self.unit = unit
        self._p = {k: np.array([k[0] * unit, k[1] * unit, 0.0]) for k in data["kinds"]}
        self.edge_mobs = VGroup(*[Line(self._p[a], self._p[b]).set_stroke(edge_color, 3) for a, b in data["edges"]])
        self.marks = VGroup()
        self._pt = {}
        for k, kind in data["kinds"].items():
            if kind == "oo":
                m = Dot(self._p[k], radius=0.065).set_color(WHITE)
            elif kind == "mixed":
                m = Square(side_length=0.11).rotate(PI / 4).move_to(self._p[k]).set_fill(BG_COLOR, 1).set_stroke(WHITE, 1.8)
            else:
                m = Circle(radius=0.065, arc_center=self._p[k]).set_fill(BG_COLOR, 1).set_stroke(WHITE, 1.8)
            self._pt[k] = m
            self.marks.add(m)
        self.axis_labels = VGroup()
        if axis_labels:
            for a in range(N + 1):
                self.axis_labels.add(Tex(_mono_tex("x", a), font_size=font_size).set_color(GREY_A).move_to([a * unit, -0.4, 0]))
            for b in range(1, N + 1):
                self.axis_labels.add(Tex(_mono_tex("y", b), font_size=font_size).set_color(GREY_A).move_to([-0.45, b * unit, 0]))
        self.add(self.edge_mobs, self.marks, self.axis_labels)
        self.move_to(_p3(center))

    def point(self, a, b) -> Mobject:
        return self._pt[(a, b)]

    def square(self, i, j, color=INV_COLOR, opacity=0.3) -> Mobject:
        o = self._pt[(i, j)].get_center()
        return Square(side_length=self.unit).move_to(o + self.unit * np.array([0.5, 0.5, 0])).set_fill(color, opacity).set_stroke(color, 2)


class BetaGraph(VGroup):
    """p. 309 的 SO(7) 圖（示意）：nodes = {標籤: 維數}（ACx.so7_graph()["nodes"]，標籤 "135" = β_1β_3β_5、"∅" = 單位元，畫成 ∅），依維數排成欄（x = 維數·unit_x），
    同維上下疊；edges = [(標籤, 標籤)]（β 的像）畫成細線。.node(標籤)、.edge_mobs、.ticks（0..最高維）。"""

    def __init__(self, nodes=None, edges=None, center=ORIGIN, unit_x=0.56, unit_y=0.3, font_size=14, edge_color=BETA_COLOR, **kwargs):
        super().__init__(**kwargs)
        if nodes is None:
            g = ACx.so7_graph()
            nodes, edges = g["nodes"], g["edges"]
        self._n = {}
        dims = sorted(set(nodes.values()))
        for d in dims:
            same = sorted([k for k, v in nodes.items() if v == d])
            for k, lab in enumerate(same):
                tex = r"\varnothing" if lab == "∅" else lab          # 單位元（不寫 1：會和 β_1 的標籤 "1" 混）
                self._n[lab] = Tex(tex, font_size=font_size).move_to([d * unit_x, ((len(same) - 1) / 2 - k) * unit_y, 0])
        self.edge_mobs = VGroup(*[Line(self._n[a].get_center(), self._n[b].get_center(), buff=0.12).set_stroke(edge_color, 1.4, opacity=0.7)
                                  for a, b in (edges or [])])
        low = min(m.get_bottom()[1] for m in self._n.values()) - 0.3
        self.ticks = VGroup(*[Tex(str(d), font_size=font_size).set_color(GREY_B).move_to([d * unit_x, low, 0]) for d in range(0, max(dims) + 1, 3)])
        self.nodes = VGroup(*self._n.values())
        self.add(self.edge_mobs, self.nodes, self.ticks)
        self.move_to(_p3(center))

    def node(self, lab) -> Mobject:
        return self._n[lab]


# —— 四十一、3.F：望遠鏡、p 進餘數樹、位數列 ——
class TelescopeMob(VGroup):
    """映射望遠鏡（p. 312）：X_0, X_1, …, X_{n} 的橢圓（空間）與相鄰之間的映射柱（管子）首尾相接，最後「⋯」。
    .spaces[i]、.blocks[i]（第 i 個映射柱 X_i×[i, i+1]）、.odd_blocks、.even_blocks（T3F.8 的 T_1、T_2）、.labels（X_i）、.dots。"""

    def __init__(self, n_blocks=4, center=ORIGIN, block_w=1.3, height=1.0, font_size=26, color=GREY_A, fill=GREY_B, **kwargs):
        super().__init__(**kwargs)
        self.spaces, self.blocks, self.labels = VGroup(), VGroup(), VGroup()
        ew = 0.3 * height
        for i in range(n_blocks + 1):
            x = i * block_w
            self.spaces.add(Ellipse(width=ew, height=height).move_to([x, 0, 0]).set_stroke(color, 2.5))
            self.labels.add(Tex(rf"X_{{{i}}}", font_size=font_size).move_to([x, -height / 2 - 0.3, 0]))
        for i in range(n_blocks):
            x0, x1 = i * block_w, (i + 1) * block_w
            body = Polygon([x0, height / 2, 0], [x1, height / 2, 0], [x1, -height / 2, 0], [x0, -height / 2, 0]).set_fill(fill, 0.12).set_stroke(width=0)
            edges = VGroup(Line([x0, height / 2, 0], [x1, height / 2, 0]), Line([x0, -height / 2, 0], [x1, -height / 2, 0])).set_stroke(color, 2)
            self.blocks.add(VGroup(body, edges))
        self.odd_blocks = VGroup(*[self.blocks[i] for i in range(1, n_blocks, 2)])
        self.even_blocks = VGroup(*[self.blocks[i] for i in range(0, n_blocks, 2)])
        self.dots = Tex(r"\cdots", font_size=font_size + 6).move_to([n_blocks * block_w + 0.55, 0, 0])
        self.add(self.blocks, self.spaces, self.labels, self.dots)
        self.move_to(_p3(center))


class ResidueTree(VGroup):
    """p 進整數的餘數樹（E3F.6）：第 k 層＝ℤ/p^k 的 p^k 個餘數（ACx.padic_tree），連到 mod p^{k−1} 的父節點；最下層可標餘數。
    .nodes[k][r]（點）、.edges、.leaf_labels、.path(residues, color) → 新物件（沿 x 的餘數 r_1, r_2, … 往下的粗線）。"""

    def __init__(self, p=3, depth=3, center=ORIGIN, width=6.0, height=2.6, font_size=16, labels=True, color=GREY_A, **kwargs):
        super().__init__(**kwargs)
        T = ACx.padic_tree(p, depth)
        self.p, self.depth = p, depth
        self._pos = {}
        for k, L in enumerate(T["levels"]):
            # 同一個父節點的孩子排在一起：位置依「反轉的 p 進位」排序
            order = sorted(L, key=lambda r: [(r // p ** i) % p for i in range(k)])
            for idx, r in enumerate(order):
                x = (idx - (len(order) - 1) / 2) * (width / max(len(order), 1)) if k else 0.0
                self._pos[(k, r)] = np.array([x, height / 2 - k * height / max(depth, 1), 0.0])
        self.nodes = [VGroup(*[Dot(self._pos[(k, r)], radius=0.05 if k == depth else 0.06).set_color(color) for r in L])
                      for k, L in enumerate(T["levels"])]
        self._dot = {(k, r): self.nodes[k][i] for k, L in enumerate(T["levels"]) for i, r in enumerate(L)}
        self.edges = VGroup(*[Line(self._pos[(k, r)], self._pos[par]).set_stroke(GREY_B, 1.2) for (k, r), par in T["parent"].items()])
        self.leaf_labels = VGroup()
        if labels:
            for r in T["levels"][-1]:
                self.leaf_labels.add(Tex(str(r), font_size=font_size).set_color(GREY_A).next_to(self._pos[(depth, r)], DOWN, buff=0.06))
        self.add(self.edges, *self.nodes, self.leaf_labels)
        self.move_to(_p3(center))

    def path(self, residues, color=INV_COLOR) -> VGroup:
        pts = [self._dot[(0, 0)].get_center()] + [self._dot[(k + 1, r)].get_center() for k, r in enumerate(residues[:self.depth])]
        return VGroup(*[Line(a, b).set_stroke(color, 5) for a, b in zip(pts, pts[1:])])


def digit_row(digits, center=ORIGIN, cell=0.5, font_size=30, color=WHITE, box_color=GREY_B, lead=r"\cdots") -> VGroup:
    """里程表式的位數列（最高位在左）：digits = [b_0, b_1, …]（低位在前，ACx.padic_digits）→ VGroup(⋯, 框+數字…)。[1:] 依高位到低位。"""
    g = VGroup(Tex(lead, font_size=font_size).set_color(GREY_A))
    for d in reversed(list(digits)):
        box = Square(side_length=cell).set_stroke(box_color, 1.5)
        g.add(VGroup(box, Tex(str(d), font_size=font_size).set_color(color).move_to(box)))
    g.arrange(RIGHT, buff=0.06)
    return g.move_to(_p3(center))


# —— 四十二、3.G：權重條 ——
class WeightStrip(VGroup):
    """E3G.3／E3G.4：H^*(K(ℤ_p,1);ℤ_p) 每個度數一個單項式 α^ε β^k（度數 ε+2k = 0..D）；格子裡寫度數、下面寫權重 k+ε mod d（d = p−1 或 d | p−1）；
    不變的（權重 ≡ 0）格子 .invariant 填黃（ACx.invariants_cyclic）。.cell(deg)、.weights、.monos（上面的單項式，只標不變的）。"""

    def __init__(self, p=5, D=16, d=None, center=ORIGIN, cell=0.62, font_size=22, **kwargs):
        super().__init__(**kwargs)
        d = d or p - 1
        inv = {x[2] for x in ACx.invariants_cyclic(p, d, D)["invariants"]}
        self.cells, self.weights, self.monos, self.invariant = VGroup(), VGroup(), VGroup(), VGroup()
        for deg in range(D + 1):
            k, e = divmod(deg, 2)
            box = Square(side_length=cell * 0.92).move_to([deg * cell, 0, 0]).set_stroke(GREY_B, 1.5)
            if deg in inv:
                box.set_fill(INV_COLOR, 0.35)
                self.invariant.add(box)
                mono = (r"\alpha " if e else "") + (_mono_tex(r"\beta", k) if (k or not e) else "")
                self.monos.add(Tex(mono, font_size=font_size).set_color(INV_COLOR).next_to(box, UP, buff=0.08))
            self.cells.add(VGroup(box, Tex(str(deg), font_size=font_size).move_to(box)))
            self.weights.add(Tex(str((k + e) % d), font_size=font_size - 4).set_color(GREY_A).next_to(box, DOWN, buff=0.08))
        self.add(self.cells, self.weights, self.monos)
        self.move_to(_p3(center))

    def cell(self, deg) -> VGroup:
        return self.cells[deg]


# —— 四十三、3.H：群叢、雙葉覆疊的胞腔 ——
class GroupBundleCircle(VGroup):
    """S¹ 上的群叢（3.H 習題 1）：n 根徑向的數線纖維（每根中點＝0、小點＝+1 的位置）；twist=True 時 +1 的位置隨角度 θ 轉成 cos(θ/2)，
    繞一圈回來翻成 −1（接縫在 θ = 0，虛線）。.base、.fibers、.markers、.seam。"""

    def __init__(self, n=16, radius=1.4, center=ORIGIN, fiber_len=0.7, twist=True, color=GREY_A, marker_color=INV_COLOR, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        self.base = Circle(radius=radius, arc_center=c).set_stroke(WHITE, 3)
        self.fibers, self.markers = VGroup(), VGroup()
        for k in range(n):
            th = TAU * k / n
            u = np.array([math.cos(th), math.sin(th), 0.0])
            p = c + radius * u
            self.fibers.add(Line(p - u * fiber_len / 2, p + u * fiber_len / 2).set_stroke(color, 2))
            s = math.cos(th / 2) if twist else 1.0
            self.markers.add(Dot(p + u * s * fiber_len * 0.4, radius=0.055).set_color(marker_color if s >= 0 else MINUS_COLOR))
        self.seam = DashedLine(c + RIGHT * (radius - fiber_len * 0.75), c + RIGHT * (radius + fiber_len * 0.75), dash_length=0.06).set_stroke(ORANGE, 2.5)
        self.add(self.base, self.fibers, self.markers, self.seam)


class DoubleCoverCells(VGroup):
    """E3H.3：S² 的胞腔（上下半球 e²_±、赤道兩半 e¹_±、兩點 e⁰_±；T＝對蹠映射交換 ±），畫成並排的兩個圓盤（上半球、下半球從上方看）。
    .disk_plus、.disk_minus、.arcs（每個圓盤的上半弧 e¹_+、下半弧 e¹_−）、.pts、.labels；.combo(sign) → 新物件：sign = +1 兩個圓盤同色（σ+Tσ）、−1 一藍一紅（σ−Tσ）。"""

    def __init__(self, center=ORIGIN, radius=0.9, gap=0.8, font_size=24, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        self.r = radius
        self.cs = [c + LEFT * (radius + gap / 2), c + RIGHT * (radius + gap / 2)]
        self.disk_plus = Circle(radius=radius, arc_center=self.cs[0]).set_fill(PLUS_COLOR, 0.12).set_stroke(width=0)
        self.disk_minus = Circle(radius=radius, arc_center=self.cs[1]).set_fill(MINUS_COLOR, 0.12).set_stroke(width=0)
        self.arcs, self.pts, self.labels = VGroup(), VGroup(), VGroup()
        for cc in self.cs:
            self.arcs.add(Arc(start_angle=0, angle=PI, radius=radius, arc_center=cc).set_stroke(PLUS_COLOR, 4),
                          Arc(start_angle=PI, angle=PI, radius=radius, arc_center=cc).set_stroke(MINUS_COLOR, 4))
            self.pts.add(Dot(cc + RIGHT * radius, radius=0.07).set_color(PLUS_COLOR), Dot(cc + LEFT * radius, radius=0.07).set_color(MINUS_COLOR))
        self.labels.add(Tex(r"e^2_+", font_size=font_size).move_to(self.cs[0]), Tex(r"e^2_-", font_size=font_size).move_to(self.cs[1]),
                        Tex(r"e^1_+", font_size=font_size - 2).set_color(PLUS_COLOR).next_to(self.cs[0] + UP * radius, UP, buff=0.06),
                        Tex(r"e^1_-", font_size=font_size - 2).set_color(MINUS_COLOR).next_to(self.cs[0] + DOWN * radius, DOWN, buff=0.06))
        self.add(self.disk_plus, self.disk_minus, self.arcs, self.pts, self.labels)

    def combo(self, sign=1, opacity=0.35) -> VGroup:
        a = Circle(radius=self.r, arc_center=self.cs[0]).set_fill(PLUS_COLOR, opacity).set_stroke(width=0)
        b = Circle(radius=self.r, arc_center=self.cs[1]).set_fill(PLUS_COLOR if sign > 0 else MINUS_COLOR, opacity).set_stroke(width=0)
        return VGroup(a, b)


# =============================================================================
# 附錄（Appendix）新增：四十四–五十
# =============================================================================
try:                                    # 附錄的數學模組（同上）
    from . import at_appendix as AApp
except ImportError:
    from .. import at_appendix as AApp

APP_HI = YELLOW                         # 碰到的胞腔、N_ε、留下來的部分
APP_K = "#FC6255"                       # 緊緻集、反例的點
LEVEL_COLORS = ["#3A6EA5", "#58C4DD", "#83C167", "#F0AC5F", "#B189C6", "#E07A9B"]


# —— 四十四、A901：ℝ 的胞腔、耳環與楔和 ——
class CellLine(VGroup):
    """ℝ 的胞腔結構畫 lo..hi：.dots[n]（0 胞腔）、.segs[n]（1 胞腔 (n, n+1)）、.labels；.met(a, b) → 新物件；.interval(a, b) → 新物件。"""

    def __init__(self, lo=-4, hi=5, center=ORIGIN, unit=0.9, font_size=22, color=GREY_B, **kwargs):
        super().__init__(**kwargs)
        self.unit = unit
        self._o = _p3(center) - RIGHT * unit * (lo + hi) / 2
        self.dots, self.segs, self.labels = {}, {}, VGroup()
        segs, dots = VGroup(), VGroup()
        for n in range(lo, hi):
            self.segs[n] = Line(self.x(n) + RIGHT * 0.09, self.x(n + 1) + LEFT * 0.09).set_stroke(color, 3)
            segs.add(self.segs[n])
        for n in range(lo, hi + 1):
            self.dots[n] = Dot(self.x(n), radius=0.06).set_color(WHITE)
            dots.add(self.dots[n])
            self.labels.add(Tex(str(n), font_size=font_size).set_color(GREY_A).next_to(self.dots[n], DOWN, buff=0.12))
        self.add(segs, dots, self.labels)

    def x(self, v) -> np.ndarray:
        return self._o + RIGHT * self.unit * float(v)

    def met(self, a, b, color=APP_HI) -> VGroup:
        z, o = AApp.line_cells_met(a, b)
        return VGroup(*[self.segs[n].copy().set_stroke(color, 7) for n in o if n in self.segs],
                      *[Dot(self.x(n), radius=0.09).set_color(color) for n in z if n in self.dots])

    def interval(self, a, b, color=APP_K, h=0.24, lift=0.28) -> VGroup:
        A, B = self.x(a) + UP * lift, self.x(b) + UP * lift
        return VGroup(Line(A, B).set_stroke(color, 4), Line(A + DOWN * h / 2, A + UP * h / 2).set_stroke(color, 4),
                      Line(B + DOWN * h / 2, B + UP * h / 2).set_stroke(color, 4))


class EarringWedge(VGroup):
    """左＝夏威夷耳環（C_k 圓心 base+(r/k, 0)、半徑 r/k；p_k = base+(2r/k, 0) → 楔點）、右＝楔和（n 片花瓣，p_k 在花瓣最遠處）。"""

    def __init__(self, n=6, center=ORIGIN, radius=1.2, gap=1.4, petal=1.0, color=WHITE, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        eb = c + LEFT * (gap / 2 + 2 * radius)
        wb = c + RIGHT * (gap / 2 + petal)
        self.earring, self.wedge, self.e_pts, self.w_pts = VGroup(), VGroup(), VGroup(), VGroup()
        for k in range(1, n + 1):
            self.earring.add(Circle(radius=radius / k, arc_center=eb + RIGHT * radius / k).set_stroke(color, 2.5 if k < 4 else 1.8))
            self.e_pts.add(Dot(eb + RIGHT * 2 * radius / k, radius=0.055).set_color(APP_K))
            ph = TAU * (k - 1) / n
            u = np.array([math.cos(ph), math.sin(ph), 0.0])
            self.wedge.add(Circle(radius=petal / 2, arc_center=wb + u * petal / 2).set_stroke(color, 2.5))
            self.w_pts.add(Dot(wb + u * petal, radius=0.055).set_color(APP_K))
        self.e_base = Dot(eb, radius=0.07).set_color(APP_HI)
        self.w_base = Dot(wb, radius=0.07).set_color(APP_HI)
        self.add(self.earring, self.wedge, self.e_pts, self.w_pts, self.e_base, self.w_base)


# —— 四十五、A902：D² 的胞腔與 N_ε ——
class CellDisk(VGroup):
    """D² 的胞腔（AApp.DiskCW(zeros)）：.zero_dots、.arcs（第 i 個 1 胞腔，依序 A_COLOR、B_COLOR…）、.face、.labels；
    .point(φ)、.at(q)；.collar(a0, a1, depth) → 新物件（環扇形 r ∈ [1 − depth, 1]、角度 a0..a1，弧度）；.ball(q, r) → 新物件。"""

    def __init__(self, zeros=(0.0, PI), center=ORIGIN, radius=1.5, font_size=26, labels=True, **kwargs):
        super().__init__(**kwargs)
        self.cw = AApp.DiskCW(zeros)
        self._c, self.r = _p3(center), radius
        self.face = Circle(radius=radius, arc_center=self._c).set_fill(GREY_E, 0.6).set_stroke(width=0)
        self.arcs, self.zero_dots, self.labels = VGroup(), VGroup(), VGroup()
        cols = [A_COLOR, B_COLOR, C_COLOR, ORANGE]
        for i in range(self.cw.m):
            a, b = self.cw._end(i)
            self.arcs.add(Arc(start_angle=a, angle=b - a, radius=radius, arc_center=self._c).set_stroke(cols[i % 4], 5))
            if labels:
                m = (a + b) / 2
                self.labels.add(Tex(rf"e^1_{{{i + 1}}}", font_size=font_size).set_color(cols[i % 4])
                                .move_to(self.point(m) + 0.38 * np.array([math.cos(m), math.sin(m), 0.0])))
        for j, z in enumerate(self.cw.zeros):
            self.zero_dots.add(Dot(self.point(z), radius=0.08).set_color(WHITE))
            if labels:
                self.labels.add(Tex(rf"e^0_{{{j + 1}}}", font_size=font_size - 2).set_color(GREY_A)
                                .move_to(self.point(z) + 0.42 * np.array([math.cos(z), math.sin(z), 0.0])))
        if labels:
            self.labels.add(Tex(r"e^2", font_size=font_size).set_color(GREY_A).move_to(self._c + DOWN * 0.15 * radius))
        self.add(self.face, self.arcs, self.zero_dots, self.labels)

    def point(self, phi) -> np.ndarray:
        return self._c + self.r * np.array([math.cos(phi), math.sin(phi), 0.0])

    def at(self, q) -> np.ndarray:
        return self._c + self.r * np.array([q[0], q[1], 0.0])

    def collar(self, a0, a1, depth=0.25, color=APP_HI, opacity=0.4) -> VGroup:
        sec = AnnularSector(angle=a1 - a0, start_angle=a0, inner_radius=self.r * (1 - depth), outer_radius=self.r,
                            arc_center=self._c, fill_color=color, fill_opacity=opacity)
        rim = Arc(start_angle=a0, angle=a1 - a0, radius=self.r, arc_center=self._c).set_stroke(color, 7)
        return VGroup(sec, rim)

    def ball(self, q, r=0.25, color=APP_HI, opacity=0.4) -> Circle:
        return Circle(radius=r * self.r, arc_center=self.at(q)).set_fill(color, opacity).set_stroke(color, 2)


# —— 四十六、A903：Dowker 的格子 ——
class DowkerGrid(VGroup):
    """閉胞腔 I_s × I_j（列 r＝seqs[r]，欄 c＝j = c+1）：每格一點 (1/s_j, 1/s_j)（格內座標，左下角＝楔點 (x₀, y₀)）。
    seqs = [(s_1, …, s_J), …]（序列的前 J 項）。.square、.dot、.corner、.box(r, c, a, b) → 新物件。"""

    def __init__(self, seqs=((1, 2, 3, 4, 5), (2, 2, 2, 2, 2), (2, 5, 10, 17, 26)), J=5, center=ORIGIN, cell=0.9, gap=0.22,
                 font_size=22, **kwargs):
        super().__init__(**kwargs)
        self.cell, self.gap = cell, gap
        self.R, self.J = len(seqs), J
        self._c = _p3(center)
        self.squares, self.dots, self.corners = VGroup(), VGroup(), VGroup()
        self._sq, self._dot = {}, {}
        for r, s in enumerate(seqs):
            for c in range(J):
                ll = self.corner(r, c)
                sq = Square(side_length=cell).move_to(ll + (RIGHT + UP) * cell / 2).set_stroke(GREY_B, 1.5)
                d = Dot(ll + (RIGHT + UP) * cell / s[c], radius=0.05).set_color(APP_K)
                self._sq[(r, c)], self._dot[(r, c)] = sq, d
                self.squares.add(sq)
                self.dots.add(d)
                self.corners.add(Dot(ll, radius=0.04).set_color(APP_HI))
        self.col_labels = VGroup(*[Tex(rf"I_{{{c + 1}}}", font_size=font_size).set_color(GREY_A)
                                   .next_to(self.corner(0, c) + RIGHT * cell / 2 + UP * cell, UP, buff=0.1) for c in range(J)])
        self.row_labels = VGroup(*[Tex(r"I_s,\ s=(" + ",".join(str(x) for x in s[:3]) + r",\dots)", font_size=font_size - 2)
                                   .set_color(GREY_A).next_to(self.corner(r, 0) + UP * cell / 2, LEFT, buff=0.15) for r, s in enumerate(seqs)])
        self.add(self.squares, self.corners, self.dots, self.col_labels, self.row_labels)

    def corner(self, r, c) -> np.ndarray:
        w = self.J * self.cell + (self.J - 1) * self.gap
        h = self.R * self.cell + (self.R - 1) * self.gap
        return self._c + np.array([-w / 2 + c * (self.cell + self.gap), h / 2 - self.cell - r * (self.cell + self.gap), 0.0])

    def square(self, r, c) -> Square:
        return self._sq[(r, c)]

    def dot(self, r, c) -> Dot:
        return self._dot[(r, c)]

    def box(self, r, c, a, b, color=APP_HI, opacity=0.3) -> Rectangle:
        ll = self.corner(r, c)
        a, b = min(float(a), 1.0), min(float(b), 1.0)
        return Rectangle(width=a * self.cell, height=b * self.cell).move_to(ll + RIGHT * a * self.cell / 2 + UP * b * self.cell / 2) \
            .set_fill(color, opacity).set_stroke(color, 1.5)


# —— 四十七、A904：二進方塊、CA.10 的嵌入 ——
class DyadicSquares(VGroup):
    """TA.7：方框 [−R, R]² 裡不碰 K（單位圓）的極大二進方塊（AApp.dyadic_cells），第 k 層用 LEVEL_COLORS[k]；.level(k)、.K、.frame。"""

    def __init__(self, levels=3, R=2, center=ORIGIN, size=4.0, opacity=0.35, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        s = size / (2 * R)
        cells = AApp.dyadic_cells(levels, R)
        self.levels = VGroup()
        for k in range(levels + 1):
            h = s / 2 ** k
            g = VGroup(*[Square(side_length=h).move_to(c + np.array([float(x) * s + h / 2, float(y) * s + h / 2, 0.0]))
                         .set_fill(LEVEL_COLORS[k % 6], opacity).set_stroke(LEVEL_COLORS[k % 6], 1.0) for x, y in cells[k]])
            self.levels.add(g)
        self.K = Circle(radius=s, arc_center=c).set_stroke(APP_K, 4)
        self.frame = Square(side_length=size).move_to(c).set_stroke(GREY_B, 1.5)
        self.add(self.levels, self.frame, self.K)

    def level(self, k) -> VGroup:
        return self.levels[k]


class ConeEmbedding(VGroup):
    """CA.10：X = S¹ ∪_deg e²，D² 放在 ℝ²×0×0、A = S¹ 放在 0×ℝ²×1，∂D² 的點 x 用線段連到 f(x)（AApp.cone_embed；投影 AApp.cone_project）。
    .disk（圓盤邊界＋淡填）、.A、.segments、.cross（t = 3/4 時投影交叉的兩條線段＋交點；在 ℝ⁵ 裡不交）。"""

    def __init__(self, view, deg=2, n_seg=16, c=0.45, H=1.6, color=GREY_B, **kwargs):
        super().__init__(**kwargs)

        def P(th, t):
            return view.project(AApp.cone_project(AApp.cone_embed(th, t, deg), c, H))

        ths = np.linspace(0, TAU, 97)
        self.disk = VGroup(Polygon(*[P(t, 0.0) for t in ths[:-1]]).set_fill(GREY_E, 0.5).set_stroke(WHITE, 2.5))
        self.A = VMobject().set_points_as_corners([P(t, 1.0) for t in ths]).set_stroke(A_COLOR, 3.5)
        self.segments = VGroup(*[Line(P(t, 0.0), P(t, 1.0)).set_stroke(color, 1.6, opacity=0.8)
                                 for t in np.linspace(0, TAU, n_seg, endpoint=False)])
        cr = AApp.cone_crossing(0.75, c)
        al = cr["alpha"]
        self.cross = VGroup(Line(P(al, 0.0), P(al, 1.0)).set_stroke(APP_HI, 3), Line(P(-al, 0.0), P(-al, 1.0)).set_stroke(APP_K, 3),
                            Dot(P(al, 0.75), radius=0.07).set_color(WHITE))
        self.add(self.disk, self.segments, self.A)


# —— 四十八、A905：有限空間、PA.13 的盒子 ——
class HasseDiagram(VGroup):
    """有限空間的 Hasse 圖：x < y（y ∈ U_x、x ≠ y）畫成往上的線，開點（U_p = {p}）在最上層。pos 省略時依層排。.node(p)、.edges、.labels。"""

    def __init__(self, space, pos=None, center=ORIGIN, unit=0.9, names=None, font_size=26, **kwargs):
        super().__init__(**kwargs)
        pts = space.points
        below = {p: [q for q in pts if q != p and space.leq(q, p)] for p in pts}
        rank = {}
        for p in sorted(pts, key=lambda p: len(below[p])):
            rank[p] = 1 + max((rank[q] for q in below[p] if q in rank), default=-1)
        if pos is None:
            rows = {}
            for p in pts:
                rows.setdefault(rank[p], []).append(p)
            pos = {p: ((i - (len(L) - 1) / 2), r) for r, L in rows.items() for i, p in enumerate(L)}
        c = _p3(center)
        top = max(v[1] for v in pos.values())
        self._pos = {p: c + unit * np.array([pos[p][0], pos[p][1] - top / 2, 0.0]) for p in pts}
        self.edges = VGroup()
        for p in pts:
            for q in below[p]:
                if not any(r != p and r != q and space.leq(q, r) and space.leq(r, p) for r in pts):
                    self.edges.add(Line(self._pos[q], self._pos[p]).set_stroke(GREY_B, 2.5))
        self.nodes = VGroup(*[Dot(self._pos[p], radius=0.08).set_color(APP_HI if len(space.U[p]) == 1 else WHITE) for p in pts])
        self._node = dict(zip(pts, self.nodes))
        names = names or {p: str(p) for p in pts}
        self.labels = VGroup(*[Tex(names[p], font_size=font_size).next_to(self._pos[p], RIGHT, buff=0.12) for p in pts])
        self.add(self.edges, self.nodes, self.labels)

    def node(self, p) -> Dot:
        return self._node[p]


class PathBoxes(VGroup):
    """PA.13：t ∈ [0, 1] 畫成寬 width、值 y_range 畫成高 height；boxes = AApp.path_boxes(...)["boxes"]（(a, b, lo, hi)）。
    .graph（f 的圖形）、.boxes（K_i × U_i）、.axes、.curve(g, color) → 新物件。"""

    def __init__(self, f, boxes, center=ORIGIN, width=5.0, height=2.6, y_range=(-1.8, 1.8), color=WHITE, **kwargs):
        super().__init__(**kwargs)
        self._c, self.w, self.h, self.yr = _p3(center), width, height, y_range
        self.axes = VGroup(Line(self.to(0, y_range[0]), self.to(1, y_range[0])).set_stroke(GREY_B, 1.5),
                           Line(self.to(0, y_range[0]), self.to(0, y_range[1])).set_stroke(GREY_B, 1.5))
        self.boxes = VGroup(*[Polygon(self.to(a, lo), self.to(b, lo), self.to(b, hi), self.to(a, hi))
                              .set_fill(APP_HI, 0.12).set_stroke(APP_HI, 1.5) for a, b, lo, hi in boxes])
        self.graph = self.curve(f, color)
        self.add(self.axes, self.boxes, self.graph)

    def to(self, t, y) -> np.ndarray:
        y0, y1 = self.yr
        return self._c + np.array([(t - 0.5) * self.w, ((y - y0) / (y1 - y0) - 0.5) * self.h, 0.0])

    def curve(self, g, color=A_COLOR, width=3.0) -> VMobject:
        return VMobject().set_points_as_corners([self.to(t, g(t)) for t in np.linspace(0, 1, 110)]).set_stroke(color, width)


# —— 四十九、A906：Strøm 的反例、映射柱的收縮 ——
class StromSquare(VGroup):
    """X×I = [0,1]²（x 往右、t 往上）：.Y（(0,1]×I 淡填＋底邊）、.left（x = 0 的虛線：不在 Y 裡，除了 (0,0)）、.O（t < x 的三角形＋底邊，黃）、.origin；
    .witness(n) → 新物件（(0,0) 半徑 1/n 的圓＋點 (1/(3n), 2/(3n))）、.closure(n) → 新物件（(1/n, 1) 實心、(0, 1) 空心）。"""

    def __init__(self, center=ORIGIN, size=3.0, **kwargs):
        super().__init__(**kwargs)
        self._c, self.s = _p3(center), size
        sq = Square(side_length=size).move_to(self._c).set_stroke(GREY_B, 1.5)
        self.Y = VGroup(Polygon(self.to(0, 0), self.to(1, 0), self.to(1, 1), self.to(0, 1)).set_fill(A_COLOR, 0.18).set_stroke(width=0),
                        Line(self.to(0, 0), self.to(1, 0)).set_stroke(A_COLOR, 5))
        self.left = DashedLine(self.to(0, 0.03), self.to(0, 1), dash_length=0.08).set_stroke(APP_K, 3)
        self.O = VGroup(Polygon(self.to(0, 0), self.to(1, 0), self.to(1, 1)).set_fill(APP_HI, 0.3).set_stroke(APP_HI, 1.5),
                        Line(self.to(0, 0), self.to(1, 0)).set_stroke(APP_HI, 5))
        self.origin = Dot(self.to(0, 0), radius=0.07).set_color(WHITE)
        self.add(sq, self.Y, self.left, self.origin)

    def to(self, x, t) -> np.ndarray:
        return self._c + self.s * np.array([float(x) - 0.5, float(t) - 0.5, 0.0])

    def witness(self, n, color=APP_K) -> VGroup:
        p, _, _, _ = AApp.strom_witness(n)
        return VGroup(Arc(start_angle=0, angle=PI / 2, radius=self.s / n, arc_center=self.to(0, 0)).set_stroke(WHITE, 2),
                      Dot(self.to(*p), radius=0.06).set_color(color))

    def closure(self, n, color=APP_K) -> VGroup:
        (x, t), _, _ = AApp.closure_witness(n)
        return VGroup(Dot(self.to(x, t), radius=0.06).set_color(color),
                      Circle(radius=0.08, arc_center=self.to(0, 1)).set_stroke(color, 2.5).set_fill(BG_COLOR, 1))


class CylinderRetract(VGroup):
    """映射柱座標 (u, s) ∈ [0, 1]×I（X 在右邊 u = 1、Y 在左邊 u = 0），目標 M_f×0 ∪ X×I＝底邊＋右邊（.target）；
    .pts（n×n 個樣本點）、.rays（從 (0, 2) 的投影點 .source 出發的虛線）；.set_t(t)：點從原位滑到 AC.radial_retract 的像。"""

    def __init__(self, center=ORIGIN, width=3.0, height=2.4, n=5, **kwargs):
        super().__init__(**kwargs)
        self._c, self.w, self.h = _p3(center), width, height
        frame = Rectangle(width=width, height=height).move_to(self._c).set_stroke(GREY_B, 1.5)
        self.target = VGroup(Line(self.to(0, 0), self.to(1, 0)), Line(self.to(1, 0), self.to(1, 1))).set_stroke(APP_HI, 6)
        self.source = Dot(self.to(0, 2), radius=0.07).set_color(GREY_A)
        self._src, self._dst = [], []
        for i in range(n):
            for j in range(n):
                u, s = (i + 0.5) / n, (j + 0.5) / n
                x2, s2 = AC.radial_retract(u, s)
                self._src.append(self.to(u, s))
                self._dst.append(self.to(float(np.atleast_1d(x2)[0]), s2))
        self.pts = VGroup(*[Dot(p, radius=0.05).set_color(A_COLOR) for p in self._src])
        self.rays = VGroup(*[DashedLine(self.source.get_center(), q, dash_length=0.06).set_stroke(GREY_C, 1)
                             for k, q in enumerate(self._dst) if k % n == n - 1])
        self.add(frame, self.target, self.pts)

    def to(self, u, s) -> np.ndarray:
        return self._c + np.array([(float(u) - 0.5) * self.w, (float(s) - 0.5) * self.h, 0.0])

    def set_t(self, t):
        t = min(max(t, 0.0), 1.0)
        for d, a, b in zip(self.pts, self._src, self._dst):
            d.move_to((1 - t) * a + t * b)
        return self


# —— 五十、A907：點格、Eilenberg–Zilber 的分解、旋轉三角形 ——
class GridPoset(VGroup):
    """[p]×[q] 的點格（積序）：.node(i, j)、.edges、.labels（v_i w_j）；.chain(verts, color) → 新物件（粗折線＋點：一個非退化單形）。"""

    def __init__(self, p=1, q=1, center=ORIGIN, unit=1.4, font_size=22, labels=True, **kwargs):
        super().__init__(**kwargs)
        self._c, self.u = _p3(center) - unit * np.array([p / 2, q / 2, 0.0]), unit
        self.edges = VGroup()
        for i in range(p + 1):
            for j in range(q + 1):
                if i < p:
                    self.edges.add(Arrow(self.at(i, j), self.at(i + 1, j), buff=0.12).set_stroke(GREY_B, 2))
                if j < q:
                    self.edges.add(Arrow(self.at(i, j), self.at(i, j + 1), buff=0.12).set_stroke(GREY_B, 2))
        self._n = {(i, j): Dot(self.at(i, j), radius=0.07).set_color(WHITE) for i in range(p + 1) for j in range(q + 1)}
        self.nodes = VGroup(*self._n.values())
        self.labels = VGroup()
        if labels:
            for (i, j), d in self._n.items():
                self.labels.add(Tex(rf"v_{i}w_{j}", font_size=font_size).set_color(GREY_A).next_to(d, DL, buff=0.06))
        self.add(self.edges, self.nodes, self.labels)

    def at(self, i, j) -> np.ndarray:
        return self._c + self.u * np.array([i, j, 0.0])

    def node(self, i, j) -> Dot:
        return self._n[(i, j)]

    def chain(self, verts, color=APP_HI) -> VGroup:
        pts = [self.at(i, j) for i, j in verts]
        g = VGroup(*[Dot(p, radius=0.09).set_color(color) for p in pts])
        if len(pts) > 1:
            g.add(VMobject().set_points_as_corners(pts).set_stroke(color, 6))
        return g


class SurjInj(VGroup):
    """PA.19：simplex（頂點序列，例 ((0,0),(1,0),(1,0),(1,1))）＝ g*(τ)：上列 k+1 個頂點（標籤）、下列 τ 的 j+1 個、g 的箭頭（滿射）。"""

    def __init__(self, simplex, center=ORIGIN, h_gap=1.0, v_gap=1.4, font_size=24, **kwargs):
        super().__init__(**kwargs)
        g, tau = AApp.ez_factor(tuple(simplex))
        c = _p3(center)

        def lab(v):
            return rf"v_{v[0]}w_{v[1]}" if isinstance(v, tuple) else str(v)

        def row(n, y):
            return [c + np.array([(i - (n - 1) / 2) * h_gap, y, 0.0]) for i in range(n)]

        P, Q = row(len(simplex), v_gap / 2), row(len(tau), -v_gap / 2)
        self.top = VGroup(*[Dot(p, radius=0.07) for p in P])
        self.mid = VGroup(*[Dot(q, radius=0.07).set_color(APP_HI) for q in Q])
        self.arrows = VGroup(*[Arrow(P[i], Q[g[i]], buff=0.12).set_stroke(GREY_B, 2) for i in range(len(simplex))])
        self.labels = VGroup(*[Tex(lab(v), font_size=font_size).next_to(P[i], UP, buff=0.1) for i, v in enumerate(simplex)],
                             *[Tex(lab(v), font_size=font_size).set_color(APP_HI).next_to(Q[i], DOWN, buff=0.1) for i, v in enumerate(tau)])
        self.g, self.tau = g, tau
        self.add(self.arrows, self.top, self.mid, self.labels)


class RotationTriangle(VGroup):
    """p. 534：Δ² 的三條邊以 1/3 旋轉黏起來（[v0,v1] → [v1,v2] → [v2,v0]）：每條邊標 a、箭頭沿 v0 → v1 → v2 → v0 同向；三個頂點同色（同一點）。
    .subdivision（重心 C、三個中點、內部 6 條邊）、.halves（6 段半邊：[v_i, m] 藍＝h1、[v_{i+1}, m] 紅＝h2）。"""

    def __init__(self, center=ORIGIN, size=2.6, font_size=30, **kwargs):
        super().__init__(**kwargs)
        c = _p3(center)
        R = size / math.sqrt(3)
        V = [c + R * np.array([math.cos(a), math.sin(a), 0.0]) for a in (7 * PI / 6, -PI / 6, PI / 2)]
        self.V = V
        self.edges, self.arrows, self.labels = VGroup(), VGroup(), VGroup()
        for i in range(3):
            a, b = V[i], V[(i + 1) % 3]
            self.edges.add(Line(a, b).set_stroke(WHITE, 3))
            self.arrows.add(_arrow_tri((a + b) / 2, b - a, 0.26, A_COLOR))
            out = (a + b) / 2 - c
            self.labels.add(Tex("a", font_size=font_size).set_color(A_COLOR).move_to((a + b) / 2 + 0.32 * out / np.linalg.norm(out)))
        self.dots = VGroup(*[Dot(v, radius=0.08).set_color(APP_HI) for v in V])
        M = [(V[i] + V[(i + 1) % 3]) / 2 for i in range(3)]
        self.subdivision = VGroup(*[Line(c, v).set_stroke(GREY_B, 1.8) for v in V + M],
                                  *[Dot(m, radius=0.06).set_color(C_COLOR) for m in M], Dot(c, radius=0.06).set_color(ORANGE))
        self.halves = VGroup()
        for i in range(3):
            self.halves.add(Line(V[i], M[i]).set_stroke(A_COLOR, 6), Line(V[(i + 1) % 3], M[i]).set_stroke(B_COLOR, 6))
        self.add(self.edges, self.arrows, self.labels, self.dots)
