# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/utils/ds_draw.py 複製；請改 lynch_ds 那份再同步。
r"""
ds_draw.py —— Lynch《Dynamical Systems with Applications using Python》全書共用的畫圖元件（ManimGL 1.7.2）。
數學在 ds_core／ds_planar（先算、再畫）；本檔只把點列變成 Mobject。注意：Tex 的 color= 無效，一律 .set_color()。

顏色（全書統一）
    STABLE_COLOR 藍（穩定、E^S、W^S）、UNSTABLE_COLOR 紅（不穩定、E^U、W^U）、SADDLE_COLOR 黃、CENTER_COLOR 綠、
    FIELD_COLOR 灰（向量場）、NULL_X_COLOR 綠（ẋ = 0）、NULL_Y_COLOR 紫（ẏ = 0）、ORBIT_COLORS（軌跡輪流用的 6 色）、
    REGION_COLORS（跡–行列式五區：saddle、stable node、unstable node、stable focus、unstable focus）

PhasePlane(xlim=(-2,2), ylim=(-2,2), width=5.0, height=5.0, step=(1,1), numbers=False, labels=("x","y"), font_size=20)   VGroup
    .axes（Axes）、.labels；.box = (xlim, ylim)。**先放好位置（.move_to／.to_edge）再產生元件**：
    field／orbit／nullcline… 只「回傳」Mobject、不會加進平面；之後要整組移動就自己 VGroup(plane, 元件…) 一起移
    .c2p(x, y)                          座標 → 畫面點
    .field(f, n=12, color, length=0.7, opacity=(0.25, 0.75))   n×n（≤ 144）支等長小箭頭；透明度依 log|f| 由淡到濃 -> VGroup
    .orbit(pts, color, width=3, k0=0, nmax=2000)   點列 → 一條 VMobject：只留含第 k0 點、連續落在框內的那一段，抽樣到 ≤ nmax 點
    .orbit_from(f, x0, t_end, color, back=0.0, n=1500, width=3)
                                        從 x0 正向積分 t_end（back > 0 時也反向積分 back，接成一條）-> VMobject（.pts 存原始點列）
    .nullcline(f, which, color=None, dashed=True)   which 0：ẋ = 0（綠）、1：ẏ = 0（紫）-> VGroup（每一支一條）
    .line_through(p, v, color, width=2.5)   過 p、方向 v 的直線，截在框內 -> Line
    .equilibrium(p, kind, radius=0.09)  kind 用 ds_core.classify 的字串："stable…" 實心、"unstable…" 空心、"saddle" 半填（左半）、
                                        "center"／"nonhyperbolic" 空心＋中心小點 -> VGroup
    .eigenline(p, v, outward, color=None, n_arrows=2)   特徵向量直線＋箭頭（outward=True 表示離開 p＝不穩定，紅；False＝穩定，藍）
    .matrix_anim(M, mob, run_time=…)    以平面原點為中心、照數學座標的 2×2 矩陣 M 變形 mob 的動畫（ApplyMatrix 的平面版）
    .flow_dots(trajs, color, radius=0.05) -> (VGroup of Dot, ValueTracker)
                                        沿預先算好的點列移動的點群；tracker 從 0 播到 1（例：self.play(tr.animate.set_value(1), run_time=4, rate_func=linear)）
    .flow_grid(f, n=6, t_end=3.0, color=WHITE, back=0.0) -> (dots, tracker)
                                        n×n 個點沿預先算好的軌跡流動（取代 AnimatedStreamLines：這台 ManimGL 1.7.2 會 TypeError，不要用）

TraceDetMap(t_range=(-6, 6), d_range=(-4, 10), width=5.0, height=4.0, label_pos=None, font_size=22, fill_opacity=0.22)  VGroup
    .axes、.parabola（T² = 4D，白）、.regions（dict key -> Polygon，鍵同 ds_planar.trace_det_region）、.region_labels（dict key -> Text）
    .c2p(T, D)；.dot(T, D, color=YELLOW) -> Dot；.move_dot(dot, T, D)（直接移，不動畫）
TimeSeries(t_max=6, x_range=(-1, 1), width=4.0, height=1.6, label="x")   VGroup
    .axes、.curve(ts, xs, color, width=2.5, clip="break") -> VMobject
        clip="break"（預設，第 4 章起）：超出 x 範圍的部分**斷開**（在邊界上補內插點，回到範圍內再接上；一條 VMobject 多段子路徑）；
        clip="clamp"：舊行為，超出的值壓在邊界上（會把發散的解畫成有界的方波，不要用）。t > t_max 的部分一律丟掉。

第 4 章加的元件（數學在 ds_species）
    PREY_COLOR 綠（獵物、x）、PRED_COLOR 紅（掠食者、y）：全章固定
    movable_line(plane, a, b, c, color=WHITE, width=3, dashed=False) -> VMobject
        直線 ax + by = c 截在 plane 的框內；a、b、c 可以是數字、ValueTracker 或無參數函式（每格重算端點，純浮點）；
        整條線離開框時隱形。.math_ends() -> ((x0,y0),(x1,y1)) 或 None
    tracked_dot(plane, func, color=YELLOW, radius=0.08) -> Dot   func() -> (x, y)（例：零斜線交點 R 隨 ValueTracker 移動）；出框時隱形
    contour(plane, F, levels, color=WHITE, width=2.5, n=301) -> VGroup   F(X, Y)（向量化，非有限值會被遮掉）的等高線，
        每個 level 一個 VGroup（可能多支）；color 可以是一個顏色或與 levels 等長的串列（守恆量 K 的等高線＝ Lotka–Volterra 的閉軌）
    PopulationPlot(t_max=20, y_max=8, width=6.0, height=2.6, t_step=5, y_step=2, names=("獵物 x", "掠食者 y"),
                   colors=(PREY_COLOR, PRED_COLOR), numbers=True, font_size=18)   VGroup
        .axes、.legend（框的右上方外側：短線＋中文，一列）、.axis_labels（t）
        .curve(ts, ys, which=0) -> VMobject（which 0 獵物、1 掠食者；超出範圍斷開）；.curves(ts, X) -> VGroup(獵物, 掠食者)
        .grow(ts, X, tracker) -> VGroup(獵物曲線, 掠食者曲線, 獵物點, 掠食者點)：隨 tracker（0→1）畫到第 k 點，
            k 和 PhasePlane.flow_dots([X]) 用同一條公式，所以相平面上的點和右邊的曲線同步
第 3 章場景裡收進來的輔助函式
    inbox_run(pts, k0, lim)        含第 k0 點、連續落在 [−lim, lim]²（或 lim = ((x0,x1),(y0,y1))）內的那一段點列
    short_eig(plane, p, v, outward, L=0.6, width=3)   特徵向量的一小段（±L）＋兩個方向箭頭（也是 PhasePlane 的方法）
    fix_xlabel(plane)              橫軸名改放軸的右端外側（numbers=True 時 PhasePlane 已自動這樣做；保留給舊場景）
    stack_label(tdm, key, pos, split=3, font_size=20)   把 TraceDetMap 的中文標籤換成兩行
    check_labels(tdm, avoid_D=None)   assert 每個中文標籤四角都在自己的區、離開軸名（與 D = avoid_D 的水平線）

第 5 章加的元件（數學在 ds_limit；用法範例 codes\scenes\l0500_draw_test.py）
    PhaseLine(f, r_range=(0,4), y_range=(-2,2), width=5, height=2.6, step=(1,1), roots=None, labels=("r", "\dot r"), numbers=True, font_size=20, color=YELLOW)   VGroup
        一維相線：ṙ 對 r 的圖＋軸上的箭頭與平衡點記號。.axes、.axis_labels、.graph、.arrows（軸上）、.marks（平衡點：stable 實心、unstable 空心、semistable 半填）都是子物件，
        要逐步出現就分別 add／play（放好位置之後）；.kinds = [(r, "stable"|"unstable"|"semistable"), …]；.c2p(r, y)；.slope_line(r, L=0.5, color) 切線小段。
        roots 不給就用變號自動找；ṙ 不變號的重根（半穩定）要自己給 roots。r_range 的左端若是根（r = 0）只看右側判斷。
    flux_box(plane, rect, F, n=5, length=0.34, width=3) -> VGroup（四邊，依序 top、right、bottom、left）
        rect = ((x0,x1),(y0,y1))；每一邊 = VGroup(邊線, 箭頭們)，.name、.inward（全部向內？）、.normal（法向分量：向內為負）；g.sides dict 名稱 -> 邊。向內綠、向外紅。F(p) -> (u, v)
    flux_curve(plane, pts, F, n=16, length=0.3, width=3) -> VGroup(曲線, 箭頭們)   閉曲線（圓、橢圓）上的同一件事；.inward＝全部向內、.outward＝全部向外
    ring_region(plane, outer, inner, color=YELLOW, opacity=0.2, stroke=2.5) -> VGroup(填色, 外邊, 內邊)   outer、inner 是閉曲線點列（數學座標）；中間挖洞
    annulus(plane, r1, r2, color=YELLOW, opacity=0.2, center=(0,0), stroke=2.5) -> 同上（圓環；x、y 單位長不同時也對）
    Compass(plane, pts, F, radius=0.2, tracker=None)   VGroup：沿閉曲線 pts（逆時針）走的指南針；指針＝向量場方向。tracker 0→1 走一圈
        .trail（走過的路）、.delta() 累加角度（弧度）、.turns()＝.delta()/2π；.readout(font_size=30) -> DecimalNumber（圈數，隨 tracker 更新）；
        .dial(center, radius=0.75) -> 固定在畫面上的大指南針（和小的同步；center 是畫面座標 (x, y)）。pts 自動抽樣到 ≤ 360 點。淡出前 clear_updaters
    ErrorPlot(t_max=100, y_max=None, data=None, width=4.6, height=2.0, t_step=None, label="e", font_size=16)   TimeSeries 的子類別
        縱軸 ±y_max（不給就由 data=(ts, e) 取 1、1.5、2、3、4、5、6、8、10 × 10^k）；刻度 ±y_max、±y_max/2 自動用 sci_tex 排版（10⁻⁶ 也行）
        .curve(ts, e, color) 同 TimeSeries（預設 minmax 抽樣）；.mark_max(ts, e, color, font_size=20, name="\max|e|") -> VGroup(點, 標籤)（標籤在框的右上方外側）
    minmax_thin(ts, xs, nmax=1500) -> (ts, xs)   長時間序列降頻：每格留最小、最大值（包絡線不會被抽樣吃掉）
    TimeSeries.curve(..., minmax=True) 用 minmax_thin 畫長時間圖（t ≤ 800 也可以）；TimeSeries(numbers=True) 加刻度數字；.c2p(t, x)
    envelope(plot, ts, R, color=YELLOW, width=2.5, dashed=False) -> VGroup(上, 下)   時間圖上的 ±R(t)；plot 是 TimeSeries／ErrorPlot
    grow_curve(plot, ts, xs, tracker, color=YELLOW, width=2.5, dot=True, nmax=1500) -> VGroup(曲線[, 點])
        隨 tracker（0→1）長出來；進度和 flow_dots 用同一條公式（第 round(tr·(N−1)) 點），ts 要等距才和別的 tracker 同步；**先放好 plot 再呼叫**（畫面點只算一次）。淡出前 clear_updaters
    sci_tex(v, digits=2) -> str、nice_max(v) -> float

第 6 章加的元件（數學在 ds_hamilton；用法範例 codes\scenes\l0600_draw_test.py；SurfacePlot 的網格與成本見 notes\plan_ch06.md §7）
    Pendulum(pivot=(0,1.5,0), length=2.0, theta=0.0, X=None, tracker=None, rod_color=GREY_A, bob_color=YELLOW, bob_radius=0.15, rod_width=4, ceiling=True, ref=True)   VGroup
        畫面上的單擺：θ 由鉛直向下量起、逆時針為正。.rod、.bob、.ceiling、.ref（鉛直虛線）。.set_theta(th)；給 X（(N,) 的 θ 或 (N,2) 的 (θ, φ)）與 tracker 時用 flow_dots 同一條公式同步（第 round(tr·(N−1)) 點）。淡出前 clear_updaters
    SurfacePlot(F, xlim, ylim, n=(26,26), view=None, zlim=None, size=(4.0,4.0,1.8), colors=SURF_COLORS, opacity=1.0, stroke_color="#101014", stroke_width=0.5, shade=0.45)   VGroup
        曲面 z = F(x, y)：用 View3D 投影、深度排序的四邊形（每格一個 VMobject；這台 wgpu 渲染器不能用 Surface／3D 相機）。view 是 combkit.draw.sym_draw.View3D（center 決定畫面位置，scale 決定大小）。
        size＝(x 邊長, y 邊長, z 高度) 的 3D 單位；zlim 不給就取 Z 的範圍，超出 zlim 的值壓平在 zlim。
        .point(x, y, z=None) -> 畫面點（z 預設 F(x,y)）；.curve(pts, color, width=3) -> VMobject：沿曲面的曲線（pts (N,2)，或 (N,3) 自帶 z）；.floor(levels, color, width=1.5) -> VGroup：地板上的等高線（圖 6.5(b) 的樣子）；
        .box_axes(labels=("x","y","z"), font_size=24) -> VGroup：三條邊與軸名；.set_view(theta=None, phi=None)：改視角（.curve、.floor、box_axes 的線、surface_ball 都會跟著重投影，軸名不會）；
        .spin(theta_tracker, phi_tracker=None)：加 updater，tracker 轉動視角。
    surface_ball(surf, x=None, y=None, X=None, tracker=None, radius=0.1, color=YELLOW) -> Dot    曲面上的小球（永遠畫在最上面，不做遮擋）：固定在 (x, y)，或沿 X (N,2) 隨 tracker 走；要在 surf 之後 add
    level_set(plane, F, c, color=WHITE, width=2.5, n=301, dashed=False) -> VGroup    單一條等高線 F = c（contour 的一層）；dashed=True 畫虛線
    region(plane, pts, color=YELLOW, opacity=0.2, stroke=2.5) -> VMobject            閉多邊形區域（數學座標；例 6.5、6.6 的吸引域）
    basin_stripes(plane, xs, ys, L, colors=None, opacity=0.35, labels=None) -> VGroup    吸引域格點（ds_hamilton.basin_grid／damped_stripes 的 L）→ 每個標籤一個 VGroup（可能多塊），.regions dict 標籤 -> VGroup；colors 依 labels 排序後循環使用；
        用 contourpy 描邊界，所以物件數 ≈ 標籤數，不是格子數。不處理有洞的區域
    epsilon_delta(plane, p, eps, delta, eps_color=UNSTABLE_COLOR, delta_color=STABLE_COLOR, font_size=26) -> VGroup(ε 圓, δ 圓, ε 標籤, δ 標籤)    .eps_circle、.delta_circle（數學座標的圓，x、y 單位長不同時也對）
    AreaPatch(plane, P, tracker, color=YELLOW, opacity=0.4, stroke=2)   VMobject：P (n_t, n_ring, 2)（ds_hamilton.flow_patch）的閉曲線隨 tracker 變形；.area() 目前面積（鞋帶公式）
    Readout(func, label="H=", num_decimal_places=3, font_size=30, color=YELLOW, include_sign=True)   VGroup(Tex, DecimalNumber)：func() -> float 每格更新；.number、.label。淡出前 clear_updaters
    track_value(X, F, tracker) -> func                 給 Readout 用：回傳 F(*X[第 k 點])，k 和 flow_dots 同一條公式

第 7 章加的元件（數學在 ds_bifur；用法範例 codes\scenes\l0700_draw_test.py；成本與決定見 notes\plan_ch07.md §7）。這些元件都用「一條 VMobject 裝很多子路徑」，每格只改點陣列，所以很便宜
    BifurcationDiagram(mu_range=(-1,1), x_range=(-1.5,1.5), width=5.0, height=4.0, step=(0.5,0.5), labels=(r"\mu","x"), numbers=True, font_size=16)   PhasePlane 的子類別（.c2p、.orbit、.line_through、region 都能用）。**先放好再呼叫下面的方法**；回傳的都要自己 add
        .curve(pts, stable=True, color=None, width=3.5, tracker=None, direction=1) -> VMobject   (μ, x) 點列：穩定實線藍、不穩定虛線紅。給 tracker 就跟著畫出來（direction 1：μ ≤ 走過的最大值；−1：μ ≥ 走過的最小值），tracker 往回走不會擦掉
        .branch(fn, domain, stable=True, n=240, **kw)   fn(μ) 向量化；.cursor(tracker, color=YELLOW) 鉛直游標；.marks(eqs, tracker, n=3) eqs(μ) -> [(x, kind)]（DB.sn_eqs 之類）的記號；.band(mu0, mu1, y0, y1, color, opacity)
    ParamSlider(tracker=None, value_range=(-1,1), width=4.0, label=r"\mu", step=0.5, value=None, num_decimal_places=2, font_size=22, color=YELLOW)   VGroup：參數軸＋游標＋讀數（讀數在軸的右邊，總寬約 width + 1.7）；.tracker、.line、.knob、.label、.number、.to(v)
    MovingGraph(f, tracker, x_range, y_range, width=5.0, height=3.0, step=(1,1), roots=None, labels=("x", r"\dot x"), numbers=True, font_size=20, color=YELLOW, n=300, n_marks=3)   PhaseLine 的子類別：f(x, mu) 向量化，曲線、零點記號、軸上箭頭每格重算；roots(mu) -> [(x, kind)]，不給就看變號；add 整個即可
    LiveMarks(owner, func, n=3, radius=0.09)   func() -> [((x, y), kind), …] 的記號（stable 實心、unstable 空心、saddle／semistable 半填），數量可變，n 是上限
    LiveField(plane, f, tracker, nx=13, ny=9, length=0.7, color=FIELD_COLOR, width=1.6, opacity=0.75, ref=0.3)   f(X, Y, mu) -> (U, V)：隨 tracker 變的向量場；長度隨 |f| 飽和
    FlowStreaks(plane, f, tracker, n=60, speed=1.0, tail=0.25, life=(1.5,3.5), seed=7, color=WHITE, width=2.2, opacity=0.8)   場裡流動的短線（畫面效果，不是軌跡）
    live_curve(plane, func, color=YELLOW, width=3) -> VMobject   func() -> (N,2) 點列或 None，每格重畫（隨 μ 變的環：lambda: DB.exer9_cycle(tr.get_value())）
    EigenPlane(re_range=(-1,1), im_range=(-2,2), width=3.4, height=3.4, step=(0.5,1), numbers=True, font_size=14)   PhasePlane 的子類別；.im_axis；.pair(func) func() -> 上半的複數 -> VGroup(上, 下)，Re < 0 藍、> 0 紅
    GridWarp(plane, phi, tracker, ulim=(-1,1), vlim=(-1,1), nu=11, nv=11, n=60, colors, width=1.6)   phi(U, V) -> (X, Y)：(1 − t)(u, v) + t·phi(u, v)，tracker = t；.u_lines、.v_lines
    CircleFlow(thdot, tracker, center=ORIGIN, radius=1.6, thetas=None, n_arrows=24, max_len=0.4, ref=1.0, color=GREY_B, n_marks=2)   thdot(th, p)；tracker 可以是 ValueTracker 或數字；thetas(p) -> [(θ, kind)]；.circle、.arrows、.marks、.c2p(θ, r=1)、.dot(Theta, tr, radius, color)
    HysteresisPath(diagram, path, tracker, color=YELLOW, width=3.5, radius=0.09, jump_steps=14)   點沿 ds_bifur.sweep 的 path 走；.trail、.dot、.arrows（跳點箭頭，走到才出現）
    BentRuler(center=ORIGIN, length=4.0, tracker=None, amp=None, thickness=0.16, color=RULER_COLOR, n=48, n_ticks=20, press=True)   壓直尺：amp(值) -> 撓度；.set_amp(a)、.body、.ticks、.press
    FishIcon(func, center=ORIGIN, width=3.6, height=1.8, x_max=5.0, n=16, min_fish=1, seed=3, length=0.34)   湖與魚：func() -> x；x > 0.0005 時至少 min_fish 條；.lake、.fish
    **有 updater 的元件淡出前** m.clear_updaters()（1.7.2 預設遞迴，子物件一起清）。

第 8 章加的元件（數學在 ds_chaos；用法範例 codes\scenes\l0800_draw_test.py；成本與決定見 notes\plan_ch08.md §7）。**全部 3D 都用 View3D 投影到 2D**（這台 wgpu 渲染器的 3D 相機、Surface、DotCloud、TrueDot 不能用）
    Space3D(xlim, ylim, zlim, size=(3.6,3.6,3.0), center=ORIGIN, theta=-50, phi=72, scale=1.0, labels=("x","y","z"), box=True, ticks=None, font_size=22, color=GREY_B, width=1.5, box_opacity=0.25, axes=True)   VGroup（第 9 章加 axes=False：不畫三軸）
        三軸＋淡淡的框。**一個 updater 驅動全部子元件**（一次矩陣乘法，子元件各自 numpy 投影）；子元件都建立在 space 底下，FadeOut(space) 一起走；淡出前 space.clear_updaters()。
        .spin(rate=6.0) 每秒轉 rate 度（pause、wait、play 都會轉）；.spin(0) 停；.follow(theta_tracker, phi_tracker)；.set_view(theta, phi)；.view（View3D）；.c2p(x, y, z) -> 畫面點；.to3(P)；.set_center(p)
        .curve(pts, color, width, **kw) -> Curve3D；.dots(P, color, radius, **kw) -> Dots3D；.line(a, b, color, width, opacity)；.label(p, tex, font_size, color)（跟著點走的字）；.point(p, color, radius)；.mark(p, kind)（平衡點記號）；.mover(X, tracker, color, radius)（沿 (N,3) 走的點）
        **子元件不能單獨 FadeIn／FadeOut／ShowCreation**（ManimGL 會把 Space3D 從場景拆開，updater 就停了）：子元件一建立就看得見；要漸漸出現就給 fade=ValueTracker(0)（Curve3D、Dots3D、Wire3D、label、point、mark 都收），self.play(tr.animate.set_value(1))；要長出來用 Curve3D 的 tracker；整組換畫面用 FadeOut(space)／FadeIn(另一個 space)（動畫期間不轉）。
        **深度**：不做逐段遮擋（一條 VMobject 沒辦法排序；曲線照點的順序畫，後畫的在上）。要前後感就給 Curve3D(depth=0.5)：離觀眾遠的段落較淡。mark、label、point 永遠在最上面（要在曲線之後建立）。
    Curve3D(space, pts, color=YELLOW, width=2.5, tracker=None, values=None, colors=None, depth=0.0, opacity=1.0, nmax=6000, dot=None)   VMobject：三維折線
        pts (N,3) 資料座標，超過 nmax 就抽樣。tracker（ValueTracker，0→1）給了就邊畫邊長：self.play(c.grow(), run_time=8, rate_func=linear)，**不要 ShowCreation**（動畫會和投影打架）；dot=顏色 時頭上帶一個點。
        values (N,) 給了就依 values 上色（colors 漸層，預設 ORBIT3D_COLORS；用 z 或時間：values=X[:,2]）；depth 0–1：後面變淡（每格多寫一次 rgba）。
    Dots3D(space, P, color=YELLOW, radius=0.03, tracker=None, opacity=1.0)   VMobject：一團點。P (n,3)，或 (m,n,3) ＋ tracker（0→1，frames 之間線性內插，blob 的陣列直接給）
    Surface3D(space, F, xlim, ylim, n=(16,16), zlim=None, colors=SURF_COLORS, opacity=0.8)   SurfacePlot 的子類別：z = F(x, y)，深度排序的四邊形；資料座標跟 Space3D 一樣
    Wire3D(space, runs, color=GREY_B, width=1.2, opacity=0.6)   折線串列 -> 一條 VMobject；Wire3D.ellipsoid(space, a, b, c, center=(0,0,0))、Wire3D.cylinder(space, r, z0, z1)、Wire3D.circle(space, r, z=0, n=120, color=…)
    time_color(values, colors=ORBIT3D_COLORS, opacity=1.0) -> (N,4)
    RAxis(tracker=None, value_range=(0,30), width=9.0, label="r", step=5, marks=((值, tex), …), num_decimal_places=2, font_size=22, mark_font=20, heights=(0.42,0.72))   ParamSlider 的子類別：標記上下交錯兩層；.band(a, b, color) 色帶
    DataBox(xlim, ylim, width=8.0, height=4.0, xticks=None, yticks=None, labels=("x","y"), font_size=14, color=GREY_B)   範圍不含 0 的圖（PhasePlane 的 y 軸會跑到 x = 0 去）：左、下兩條軸＋刻度數字；.box、.c2p(x, y)、.curve(pts, color, width)、.cursor(tracker, color)（鉛直游標）、.dots(pts, color, radius)（≤ 60 個真的 Dot）。ScatterImage 的 owner 可以是它；**先放好位置再建元件**（.move_to、.shift、.to_edge 都會更新座標）
    ScatterImage(owner, x, y, color=WHITE, px=2.0, gamma=0.45, dilate=3, floor=0.3, tracker=None)   ImageMobject 的子類別：大量的點用 numpy 畫成透明 PNG（放暫存資料夾）貼在 owner（PhasePlane／BifurcationDiagram）的框上；tracker（0→1）由左往右揭開（改四角的位置與貼圖座標，不是遮罩）；.reveal(s)。它不是 VMobject，不能進 VGroup（用 Group）
    Beaker(func=None, tracker=None, center=ORIGIN, width=1.6, height=2.0, level=0.68, colors=(藍, 綠, 粉))   func() -> 0–1；.liquid、.glass；淡出前 clear_updaters
    ChuaCircuit(center=ORIGIN, width=6.4, height=2.6, color=GREY_A, stroke=2.5, font_size=24)   圖 8.13：.parts["L"／"C2"／"R"／"C1"／"NR"]、.wires、.names、.dots、.nodes["v1"／"v2"]；.meter(func, label=r"v_1=", node="v1") -> Readout（要自己 add）
    PiecewiseG(plane, c=-5/7, d=-8/7, color=YELLOW, width=3.5)   g(x) 三段折線：.curve、.kinks、.g(x)；.line_minus_x() 虛線 y = −x；.roots(color) 三個交點（平衡點的 x）

第 9 章加的元件（數學在 ds_poincare；用法範例 codes\scenes\l0900_draw_test.py；成本與決定見 notes\plan_ch09.md §7）。第 3–8 章的元件沒有動
    STRIKE_COLOR（截面上的點，亮黃）、STEEL_COLOR、MAGNET_COLORS、COIN_COLORS（回到 N 藍、回到 M 紅）
    to_screen(owner, P) -> 畫面點   資料座標 (…, 2) 轉 (…, 3)
    PointCloud2D(P, color=STRIKE_COLOR, radius=0.03, sticks=3, tracker=None, reveal=None, opacity=1.0, fade=None)   VMobject：一大團點放一條 VMobject。P 是畫面點 (n,2)／(n,3)，或 (F,n,2) ＋ tracker（0→1，幀間線性內插）；reveal（ValueTracker 0→1）依序顯示前面的點；sticks 是每點幾條短線（1：小方塊）；.k_shown 目前顯示幾點；淡出前 clear_updaters
        PointCloud2D.from_points(owner, P, tracker=None, color, radius=.012, sticks=1, **kw)：P (n,F,2) 或 (n,2) 資料座標（D9.attractor_loop 的形狀）；**吸引子隨相位轉用這個**（§7：比 FrameFlip 便宜 3 倍，點是連續移動的）
    SectionLine(plane, a, b, pts, tracker, color=None, line_color=STRIKE_COLOR, dot_color=STRIKE_COLOR, tail=0.1, width=2.5, dot_radius=0.05, old_opacity=0.25, nmax=2000, fade=None, direction=0)   VGroup：截面 Σ 是 plane 上 a 到 b 的亮線；pts (N,2) 軌跡隨 tracker（0→1）走，前 tail 比例亮、其餘淡，每穿過 Σ 亮一個點（外圈閃一下）。fade（ValueTracker 1→0）把線淡掉、只留下點。
        .hits (h,2) 全部交點、.count() 目前亮了幾個；.line、.old、.new、.dots、.ring、.head。direction ±1 只算一個方向穿過
    CobwebPlot(P, r_range=(0,2), y_range=None, width=4.4, height=4.4, step=(.5,.5), labels=("r_n","r_{n+1}"), numbers=True, font_size=16, tracker=None)   PhasePlane 的子類別：返回映射。P(r)，或給 tracker 時 P(r, 參數)。**先放好再呼叫下面的方法**；回傳的都要自己 add
        .map_curve(color, width, n=300)、.diagonal()、.web(r0, n=8, tracker=None, color=WHITE, width=2.2)（蛛網，tracker 0→1 一階一階畫；r0 可以是函式；參數 tracker 變時整個重算）、.web_dot(web)（蛛網的尖端）、.slope(r, L=.5, color)（切線小段，隨參數更新）、.slope_value(r)、.P_now(r)
    CircleMapDial(Theta, center=ORIGIN, radius=1.5, tracker=None, color=STRIKE_COLOR, dot_radius=.05, circle_color=GREY_B, head=True)   VGroup：Theta (n,) 圈數（D9.circle_phase）；tracker 0→1 一個一個落下；.c2p(turns)、.dots（.k_shown）、.head、.circle
    TorusWire(space, R=2, a=.8, nu=24, nv=12, n=60, color=GREY_B, width=1, opacity=.35, fade=None)   Wire3D 的子類別（子元件規則同第 8 章）：.xyz(th, ph)；.winding(w1, w2, turns, n=2400, phase=0, color=…, width=…, tracker=…, dot=…) -> Curve3D 纏繞線；.cut(angle=0, …) -> 切口的圓；.cut_points(w1, w2, n, angle=0) -> (n,3) 第 k 次穿過切口的點（給 space.dots）
    FrameFlip(images, tracker, crossfade=True, fade=None)   Group：一串 ImageMobject 疊在同一處，tracker 0→1 換幀（crossfade：相鄰兩幀交叉淡入）；.ims。FrameFlip.from_points(owner, P, tracker, color, crossfade, fade, **ScatterImage 參數)：P (n,F,2) 每幀一張透明 PNG。不是 VMobject，不能進 VGroup；淡出：.clear_updaters() 再 FadeOut，或給 fade tracker
    SectionPlot(owner, sets, tracker=None, color=STRIKE_COLOR, crossfade=True, fade=None, **ScatterImage 參數)   FrameFlip 的子類別：sets = [(x, y) 或 (x, y, 顏色), …]；tracker 0→1 依序換（E 由小到大的截面）；點數不限
    potential_contour(plane, V, levels, saddles=(), colors=None, E=None, E_color=STRIKE_COLOR, width=1.8, n=401) -> VGroup（.lines、.top、.saddles）   V(X, Y) 向量化；E 給了就把那一層畫粗
    SteelBeam(center=ORIGIN, length=3, unit=.75, X=None, tracker=None, x=1.0, color=STEEL_COLOR, width=7, font_size=20, n=32)   VGroup：圖 9.8(a)：懸臂鋼片＋兩塊磁鐵，尖端水平位移 x·unit。X (N,) 與 tracker（第 round(tr·(N−1)) 點，和 flow_dots 同一條公式）。.set_x(x)、.ghost(x, color, width, opacity) -> 靜止的一條線（定格）、.magnets、.clamp、.beam、.tip；淡出前 clear_updaters
    StrobeLamp(tracker, n, center=ORIGIN, radius=.2, color=STRIKE_COLOR, rays=12, ray_len=.28, glow=1.2, decay=7)   VGroup：tracker 0→1 之間閃 n 次（tracker·n 過整數時亮，再衰減）；.level() 0–1；淡出前 clear_updaters
    MultiplierDisk(inner=None, lim=1.5, width=4.2, step=(.5,.5), font_size=14)   EigenPlane 的子類別：單位圓（白）＋半徑 inner 的圓（藍）；.track(mu, tracker, radius=.09, trail=True) -> VGroup(點, 點[, 軌跡, 軌跡])：mu (N,2) 複數（D9.mu_path()["mu"]），裡面藍、外面紅；.circle_at(r, color, width)。先放好再呼叫
    CoinStrip(signs, center=ORIGIN, width=11, height=.5, rows=1, gap=.1, colors=COIN_COLORS, tracker=None)   VGroup：一排（或 rows 列）正負色格；tracker 0→1 依序出現；.cell(i) 第 i 格中心（標 0.4、0.4002 用）
    Horseshoe(shape, tracker, center=ORIGIN, unit=1.6, colors=(藍, 紅), opacity=.55, n=70)   VGroup：shape 是 D9.horseshoe_shape；tracker s：0 方塊、1 拉長壓扁、2 摺成 U；左半藍、右半紅；.square（原方塊）、.left、.right、.c2p(x, y)（方塊座標）；.strips(intervals, axis="x"／"y", color, opacity) -> VGroup；.cells(cells, color, opacity) -> VGroup（≤ 256）；淡出前 clear_updaters

第 2 章加的元件（數學在 ds_ode；用法範例 codes\scenes\l0200_draw_test.py）
    LAKE_COLORS（清水→染料）、SPECIES_COLORS（A 藍、B 紅、C 黃）、CURRENT_COLOR、SCOPE_COLOR；第 1 維的軸是 t 時 PhasePlane(labels=("t","x")) 直接用
    SlopeField(plane, f, nt=21, nx=13, length=.26, color=FIELD_COLOR, width=1.6, opacity=.7, fade=None)   VMobject：斜率場，一條 VMobject（小線段）。f(T, X) 向量化；nan、inf（奇點）略過；格點在格子中央。
        線段長度是畫面長度，x、t 單位長不同時方向也對。fade=ValueTracker(0) 時隨 tracker 淡入（不用 FadeIn，比較便宜）；**先放好 plane 再建**
    ArrowWalker(owner, X, tracker, color=YELLOW, width=3, length=.42, head=.13, head_color=WHITE, head_width=3.5, nmax=1500)   VGroup：全章主線：順著解走、拖出線的小箭頭。
        owner 有 c2p（PhasePlane、TimeSeries、Scope、DataBox）；X (N,2) 資料座標（先算好，不在 updater 裡積分）；tracker 0→1 走完。.trail、.head；.k()、.p() 目前的點。箭尾在目前的點上。淡出前 clear_updaters
    LakeTank(func=None, tracker=None, center=ORIGIN, width=3.6, height=1.5, colors=LAKE_COLORS, n_drops=5, rate=.5, font_size=22)   VGroup：func() -> 0–1 水色；.water、.pipes、.factory、.drops_in、.drops_out、.names（v、v、V）。整體約寬 width+2.8、高 height+1.5。淡出前 clear_updaters
    ReactionBox(data, tracker, center=ORIGIN, size=3.2, colors=SPECIES_COLORS, radius=.06)   VGroup：data = ds_ode.molecule_box()；.frame、.dots（真 Dot，≤ 60 個）；.count() 目前 C 的個數。淡出前 clear_updaters
    CircuitRLC(center=ORIGIN, width=4.4, height=2.6, capacitor=True, color=GREY_A, stroke=2.5, font_size=24)   VGroup：.parts（"R"、"L"、"C"，可 set_stroke 高亮）、.source、.wires、.names；capacitor=False 是例 2.11 的 RL 電路
        .current_dots(q, n=14, scale=.25, color=CURRENT_COLOR, radius=.055)：q 是電荷（tracker 或函式，先算好的 ∫I dt）；點的位置 ＝ 起點 ＋ scale·q 圈，所以點的速度就是電流。回傳的物件自己 add
    Scope(t_max=6, x_range=(-1,1), width=5, height=2.6, t_step=1, x_step=1, label="I", font_size=18, numbers=True, grid=(10,6))   TimeSeries 的子類別：深色底＋格線；.curve 照舊；.trace(ts, xs, tracker, color=SCOPE_COLOR, width=2.5, dot=True) 掃描線
    ElementTable(center=ORIGIN, size=3.2, font_size=30, edge_font=22)   VGroup：v、i、q、φ 四角；.edges、.labels（鍵 R、L、C、M、dq、dphi）、.nodes、.question。.reveal_anim() -> 動畫串列：問號換成 M = dφ/dq，下邊的虛線亮成實線
    PhaseLine.bead(X, tracker, color=YELLOW, radius=.09)：相線上的珠子（第 5 章的 PhaseLine 就是一維相線；labels=("x", r"\dot x") 給第 2 章用）
    PotentialValley(V, xlim=(-2,2), ylim=(-1.5,1.5), width=5, height=2.6, roots=(), color=綠, stroke=3, labels=("x","V"), font_size=14, xticks=None, yticks=None)   DataBox 的子類別：V 向量化；roots = [(x, "stable"|"unstable"|"semistable"), …]；.graph、.marks；.ball(X, tracker, color=YELLOW, radius=.11) 貼著曲線滾的珠子（X (N,) 算好的 x）
    LipschitzCone(plane, p, L, color=STABLE_COLOR, opacity=.2, stroke=2.5)   VGroup：f 對 x 的圖上，頂點 p、斜率 ±L 的領結（f 的圖要落在裡面）；L 是數字、tracker 或函式；.L()；.contains(f, xs)。淡出前 clear_updaters
    exp_wedge(plane, ts, xs, gap, L, t0=None, color=STABLE_COLOR, opacity=.2, stroke=0) -> VMobject   (t, x) 平面上的管子 xs ± gap·e^{L|t−t0|}（Gronwall）；L 可以是 tracker。淡出前 clear_updaters
    live_runs(plane, runs_of, tracker, color=YELLOW, width=3) -> VMobject   隨 tracker 變的曲線族：runs_of(值) -> [(N,2), …] 資料座標（例：D2.ex5_curves）；框外略過。淡出前 clear_updaters

第 10 章加的元件（數學在 ds_lcbif；用法範例 codes\scenes\l1000_draw_test.py）。第 2–9 章的元件沒有動；MovingGraph 多一個關鍵字 show_arrows=True（False：軸上不畫箭頭，給不是一維流的函數圖，例如 Melnikov 函數）
    位移函數 d(c) 的圖＝PhaseLine（靜態，f 用 np.interp 查表）或 MovingGraph（隨 tracker 變）；零點記號就是環：實心＝穩定、空心＝不穩定
    PUMP_COLOR（紅，能量進來）、DRAIN_COLOR（藍，能量出去）
    FrameCurve(owner, frames, tracker, color=YELLOW, width=3, closed=True, clip=False)   VMobject：一族點數相同的曲線 frames (F,n,2) 資料座標，tracker 0→1 在幀間線性內插（環一路長大、流形變形）；closed=True 接回起點；clip=True 框外的點斷開。.curve_now() 目前的 (n,2)。淡出前 clear_updaters
    CycleRings(owner, cycles_of, tracker, n=3, width=3.5, center=(0,0))   VGroup：圓形的環，隨 tracker 出現、移動、消失。cycles_of(值) -> [(r, kind), …]；stable 藍實線、unstable 紅虛線。淡出前 clear_updaters
    BudgetRing(owner, r, rate, center=(0,0), n=360, width=6, pump=PUMP_COLOR, drain=DRAIN_COLOR)   VGroup：半徑 r（數字或 tracker）的圓，rate(r, t) > 0 的弧畫紅、< 0 的畫藍（t 是陣列，圓周參數 0→2π，x = r cos t）；.pump、.drain 兩條 VMobject；.totals() -> (紅的積分, 藍的積分絕對值)。淡出前 clear_updaters
    BudgetBar(totals, center=ORIGIN, width=4.0, height=0.26, scale=None, font_size=20)   VGroup：兩條水平長條（上紅下藍），長度跟著 totals() -> (pump, drain)；scale 是 1 單位的畫面長；.bars、.labels。淡出前 clear_updaters
    PolyRow(terms, font_size=30, color=WHITE, buff=0.12)   VGroup：多項式一項一個 Tex（terms 是 D10.terms_tex 的字串）；.terms；.mark(i, color=YELLOW) 回傳那一項的 set_color 動畫；.box(i) 回傳框住那一項的 SurroundingRectangle
    LedgerRows(rows, font_size=28, buff=0.22, left=True)   VGroup：一列列 PolyRow 由上往下靠左對齊（rows 是 list[list[str]]）；.rows

第 11 章加的元件（數學在 ds_hilbert；用法範例 codes\scenes\l1100_draw_test.py）
    PoincareDisk(radius=2.3, rim_color=WHITE, rim_width=2.5, axes_opacity=0.3)   PhasePlane 的子類別：單位圓盤（數學座標就是 D11.disk 的座標，框 ±1.04），.rim、.radius；.c2p、.orbit、.equilibrium 都能用。**先放好再產生元件**
        .plane_orbit(pts, color, width=3, nmax=2000)  平面座標的點列 → 圓盤上的曲線；.rim_arc(th0, th1, color, width=6)；.inf_mark(th, kind, radius=0.09) 赤道上的平衡點記號；
        .rim_arrows(g, n=16, color=YELLOW, length=0.3, width=2.5, skip=0.08) -> VGroup：沿圓周的箭頭，g(θ) > 0 逆時針、< 0 順時針，|g| 小於最大值的 skip 倍就不畫
    BoundBar(name, lo=0, hi=None, vmax=15, width=5.6, height=0.2, font_size=22, step=5, center=ORIGIN)   VGroup：環的個數的尺。藍塊 0→lo（下界，造得出來）、紅塊 hi→右端（上界，證得出來）；hi=None 表示沒有上界；兩者之間有「?」，碰在一起 ? 消失。
        .lo_tr、.hi_tr（ValueTracker，play(bar.lo_tr.animate.set_value(4))）；.name、.lo_num、.hi_num。名字在尺的左邊，∞ 在右端外側，總寬約 width + 名字寬 + 0.5。淡出前 clear_updaters（只有最外層有 updater）
    HatTable(cells, mmax=9, nmax=9, cw=0.5, ch=0.4, font_size=20, line_color=GREY_D, labels=("n","m"))   VGroup：表 11.1 的格子（第 1 列在最下面，第 0 行、第 0 列是表頭）。cells = D11.hat_cells()；
        .numbers[(m, n)] 那一格的 Tex；.pos(m, n) 格子中心；.box(m, n, color)、.row(m, color)、.col(n, color) 回傳框（Rectangle，自己 ShowCreation）；.lines、.heads、.nums。整個表約 (nmax+1)·cw × (mmax+1)·ch 大。**先放好再呼叫 box／row／col**

第 12 章加的元件（數學在 ds_delay；用法範例 codes\scenes\l1200_draw_test.py）。第 2–11 章的元件沒有動
    HISTORY_COLOR 淡藍（歷史函數）、PAST_COLOR 橘（x(t−τ)）、NOW_COLOR 黃（x(t)）：全章固定
    HistoryPlot(xlim, ylim, width=8.0, height=3.0, xticks=None, yticks=None, labels=("t","x"), font_size=14)   DataBox 的子類別：時間軸可以含負的；有 .t_max、.x_range，所以 grow_curve、DelayWindow 都能用。
        .line(ts, xs, color, width=2.5) 靜態曲線（超出範圍夾在邊上）；.band(a, b, color, opacity=0.18) 鉛直色帶；.zero_line t = 0 的線；.c2p(t, x)。**先放好再呼叫**
    step_bands(plot, edges, colors=(藍, 綠), opacity=0.16) -> VGroup   步進法的區間，第 k 塊是 [edges[k], edges[k+1]]；要一塊一塊亮就逐塊 FadeIn
    DelayWindow(plot, ts, xs, tau, tracker, color=YELLOW, opacity=0.14, radius=0.07, link=True)   VGroup：時間圖（HistoryPlot 或 TimeSeries）上滑動的窗 [t−τ, t]：.band、.now（黃）、.past（橘）、.link（兩點間的弧）；.values() -> (t, x(t), x(t−τ))。
        時間＝和 flow_dots／grow_curve 同一條公式（第 round(tr·(N−1)) 點），**ts 要等距**；ts 要從歷史函數開始才看得到窗的左端。淡出前 clear_updaters
    DelayBelt(ts, xs, tau, tracker, width=5.0, height=1.2, ylim=None, center=ORIGIN, color=YELLOW, n=60, names=(r"x(t)", r"x(t-\tau)"), font_size=22, tex=True)   VGroup：輸送帶。左端放上去的是現在的值、走 τ 才到右端；
        帶上的曲線＝整段 [t−τ, t]（時滯系統的狀態）。tracker 同上。tex=False 時 names 是中文（"骨髓"、"血液"）。center 在建立時決定，**不要事後 move_to**（updater 會照 origin_dot；要移動就移整組，整組會跟著走）。
        總高約 height + 0.9（含下方名字）。.rollers、.belt、.ticks、.graph、.in_dot、.out_dot、.names。淡出前 clear_updaters
    RingCavity(center=ORIGIN, width=3.6, height=2.2, tracker=None, turns=3.0, color=YELLOW, n_pulse=5, medium=True, font_size=20)   VGroup：環形腔（示意）：四面鏡子、.medium（下邊的介質塊）、.input（左下入射箭頭，往左多佔 1.1）、.pulses（光點，tracker 0→1 繞 turns 圈）；.at(s) 周長比例 s 的畫面點。淡出前 clear_updaters
    時滯尺：用第 8 章的 RAxis（marks、band；全章每幕結尾一次，見 notes\plan_ch12.md §6）。多對根：EigenPlane.pair 呼叫好幾次（D12.root_frames）。功率譜：DataBox.curve。峰值圖：ScatterImage。

第 13 章加的元件（數學在 ds_maps；用法範例 codes\scenes\l1300_draw_test.py）。第 2–12 章的元件沒有動
    BIRTH_COLOR 綠（生育）、SURVIVE_COLOR 藍（存活）、HARVEST_COLOR 紅（捕走）、AGE_COLORS（年齡類，輪流用的 5 色）
    TickStrip(n=10, width=10.0, center=ORIGIN, tracker=None, label="n", step=1, font_size=18, color=YELLOW, hop=0.3, continuous=False)   VGroup：時間的格子：刻度 0…n＋一個一格一格跳的點（tracker 0→1 走完；continuous=True 改成連續滑動、沒有刻度）。.c2p(k)、.k()、.dot、.line、.ticks、.numbers、.name。淡出前 clear_updaters
    StemPlot(n_max=10, y_range=(0,10), width=6.0, height=3.0, n_step=1, y_step=2, label="x_n", font_size=18, numbers=True)   TimeSeries 的子類別（y_range 要含 0，上下界是 y_step 的整數倍）：橫軸 n，縱軸名在軸的上端（多佔約 .3）。.curve 照舊（連續曲線疊上去對照）。
        .stems(ns, xs, color=YELLOW, tracker=None, radius=.05, width=2.5, link=False, link_width=1.2) -> Stems（VGroup）：一根一根的針；tracker 0→1（第 round(tr·(N−1)) 根，和 flow_dots 同一條公式）；超出 y_range 的針頂在邊上、圓點不畫；link=True 加細折線。.lines、.dots、.link、.k()。真 Dot，N ≤ 60。**先放好 plot 再呼叫**。淡出前 clear_updaters
    AgeBars(frames, tracker=None, y_max=None, names=None, colors=AGE_COLORS, width=5.0, height=2.6, share=False, number=True, decimals=0, font_size=20, center=ORIGIN, bar_frac=0.62)   VGroup：年齡長條（高 height，下方類名多佔約 .4，上方數字多佔約 .3）。frames (K+1, n) 或 (n,)；tracker 0→1 走完 K 期，相鄰兩期平滑內插；share=True 每列先除以總和（比例，配 decimals=3）；超過 y_max 的頂在邊上。
        .c2p(i, y) 第 i 類（0 起）高度 y 的畫面點；.value() 目前的向量；.k() 目前第幾期；.set_frame(x) 直接設；.slab(i, y0, y1, color=HARVEST_COLOR, opacity=.8) -> Rectangle：長條上的一塊（捕走的部分，自己 add）。.bars、.base、.numbers、.names。移動整組可以（位置都由 .base 算）。淡出前 clear_updaters
    LifeCycle(b, c, center=ORIGIN, gap=2.2, radius=.4, names=None, b_tex=None, c_tex=None, font_size=22, colors=AGE_COLORS, bend=1.1)   VGroup：生命週期圖：每類一個圈（names 中文，預設 1, 2, …），往右的直箭頭是存活 c_i（標籤在下）、往左的弧是生育 b_i（b_i = 0 不畫，標籤在上；b_1 是自己繞一圈）。b_tex、c_tex 是 Tex 字串串列，覆蓋數字標籤。
        .nodes、.names、.survive、.c_labels、.births、.b_labels；.pulse(tracker, which="bc", radius=.07) -> VGroup：沿箭頭跑的小點（tracker 0→1 跑一趟，要再跑一趟就 set_value(0)；which "b"、"c"、"bc"）。總高約 radius·2＋弧高（≈ 0.45·最長跨度）＋標籤；**center 在建立時給，不要事後 move_to**（.pulse 的路徑是絕對座標）。淡出前 clear_updaters
    PowerPair(plane, k, lam, n_max, tracker, colors=(藍, 紅), sum_color=YELLOW, width=3.5, radius=.07, marks=True)   VGroup：一對共軛的 kλ^t、k̄λ̄^t 在複數平面上轉（tracker 0→1 ＝ t 從 0 到 n_max，連續轉）：兩隻手的和 2Re(kλ^t) 永遠在實軸上（.sum_dot），整數 t 落一個點（.marks，就是 x_n）。.arms、.heads、.t()、.x_now()、.vals。plane 用 MultiplierDisk；**先放好再建**。淡出前 clear_updaters
    root_marks(disk, roots, labels=None, font_size=20, radius=.085, tol=1e-9, side=None) -> VGroup(.dots, .labels)   倍率盤上的根：|λ| < 1 藍、> 1 紅、= 1 黃；labels 是 Tex 字串串列（None 不標），side 是方向串列（預設上半 UP、下半 DOWN）
    disk_shade(disk, color=STABLE_COLOR, opacity=.14) -> VMobject   把單位圓內塗淡色
    倍率盤：第 9 章的 MultiplierDisk(lim=…, width=…, step=…)（**lim 要是 step 的整數倍**，否則刻度數字會標錯）；全章每幕結尾一次（notes\plan_ch13.md §6）。蛛網：第 9 章的 CobwebPlot（P 就是線性函數 lambda r: m*r+c）。長條比例：AgeBars(share=True)。

第 14 章加的元件（數學在 ds_maps；用法範例 codes\scenes\l1400_draw_test.py）。第 2–13 章的元件沒有動
    FOLD_COLORS（藍、綠、黃、橘）
    FoldBar(owner, P, tracker, colors=FOLD_COLORS, radius=.016, sticks=1, gap=.05)   VGroup：一條線段拉長再摺回來（帳篷、μ = 2）：P = D14.fold_frames(K, n, per)；owner 的資料座標 x ∈ [0,2]、y ≥ 0（PhasePlane 或 DataBox）；tracker 0→1 走完 K 次；每色一個 PointCloud2D（.clouds），每色往上錯開 gap（資料座標），摺完每一色都攤滿整段。先放好 owner。淡出前 clear_updaters
    NumTable(rows, head=None, font_size=24, col_w=None, row_h=.44, center=ORIGIN, head_color=GREY_B, color=WHITE)   VGroup：小表：格子是字串，含中文用 zh、其餘用 Tex；.row(i)、.cell(i, j)（不含表頭，0 起）、.mark(i, color)；欄寬自動。一列一列 FadeIn：FadeIn(t.row(i))，先 self.add 表頭與 .rule
    kink_curve(owner, xs, ys, color=STRIKE_COLOR, width=3)   折線 -> VMobject（D14.tent_kinks 的折點，T^N 用這個，不用 map_curve 取樣）
    hist_bars(owner, edges, heights, color=STABLE_COLOR, opacity=.6, y0=0.0, width=1.0)   直方圖 -> VGroup
    span_bands(owner, spans, y0, y1, color=UNSTABLE_COLOR, opacity=.18)   時間序列上的色帶 -> VGroup（間歇性的爆發段；D14.intermit_series 的 spans）
    倍率盤：MultiplierDisk.track(mu (N,2), tracker)（第 9 章）：一維映射兩欄給同一個值（D14.log_path、D14.gauss_path）；Hénon 給兩個特徵值。分岔圖：BifurcationDiagram（範圍含 0）或 DataBox ＋ ScatterImage。Hénon 正方形：FrameCurve(owner, D14.henon_square(), tracker)。

第 15 章加的元件（數學在 ds_maps；用法範例 codes\scenes\l1500_draw_test.py）。第 2–14 章的元件沒有動。碎形一律是**像素圖**（numpy／numba 算成 PNG，FRAC_CACHE 裡的檔名是內容雜湊，第二次直接讀）；畫面上的圖不是證明
    INSIDE_COLOR（沒逃的點）、BASIN_COLORS（牛頓法三個根）；frac_rgba(E, S, spec, palette)、frac_png(spec, palette="disk") -> 路徑
    FracImage(owner, spec=None, palette="disk", tracker=None, rgba=None, check_box=True)   ScatterImage 的子類別：spec 是 D15.frac_spec 的 dict（或直接給 rgba (H,W,4)）；貼在 owner 的框上，spec 的 box 要等於 owner.box（check_box=False 不查）；**DataBox 的 width/height 要等於 Δx/Δy**，複數平面才是等比例；tracker 0→1 由左往右揭開；不能進 VGroup（用 Group）。palette：disk、newton、bookiter；spec 有 upto（K_n）時裡面藍、外面透明
    frac_flip(owner, specs, tracker, palette="disk", crossfade=True, fade=None, check_box=True) -> FrameFlip   一串 spec，tracker 0→1 換幀（≤ 90 幀）；K_n 用 crossfade=False；放大用 check_box=False。淡出：.clear_updaters() 再 FadeOut
    track_dot(owner, z, tracker, color=YELLOW, radius=.08, trail=True, trail_width=1.8, trail_color=GREY_A) -> VGroup（.trail、.dot）   一個點沿 complex 陣列 z 走，帶軌跡；owner 可以是 DataBox 或 MultiplierDisk。心臟線用 trail 畫出來。淡出前 clear_updaters
    OrbitPath(owner, z, tracker=None, color=WHITE, radius=.05, width=1.8, head=YELLOW)   VGroup：一步一步走的軌道（.line、.dots、.k()）；走出框就停（會發散的軌道放心給）；點數 ≤ 60；第一點是 head 色。淡出前 clear_updaters
    poly_lines(owner, runs, color=GREY_B, width=1.2, opacity=.8) -> VMobject   很多條折線（(n,2) 或 complex）；box_rect(owner, xlim, ylim, color=YELLOW, width=2) -> Polygon   資料座標的框
    倍率盤：第 9 章的 MultiplierDisk；一個倍率走一圈用 track_dot(disk, μ, tm)，兩個同時走用 disk.track。反向迭代的點：DataBox ＋ ScatterImage 或 PointCloud2D.from_points(box, P, color, radius, sticks=1, reveal=rv)。

第 16 章加的元件（數學在 ds_apps；用法範例 codes\scenes\l1600_draw_test.py）。第 2–15 章的元件沒有動
    UP_COLOR 紅（往上掃）、DOWN_COLOR 藍（往下掃）：書上圖 16.16 的配色
    PhasorWave(center=ORIGIN, radius=1.0, length=6.0, tracker=None, turns=2.0, waves=2.0, color=YELLOW, wave_color=STABLE_COLOR, gap=0.6, n=240)   VGroup：左邊複數平面上轉的箭頭 E0e^{iωt}（半徑 radius），
        右邊一段長 length 的波 radius·sin(ωt − kx)（一段裡 waves 個波長）：箭頭尖的高度＝波在左端的高度（細線連起來），所以畫的是**虛部**；tracker 0→1 轉 turns 圈，波往右走。
        .circle、.arm、.tip、.link、.wave、.axis、.theta()（目前的 ωt）。總寬 2·radius + gap + length。**center 是圓心，建立時給**；淡出前 clear_updaters
    FiberRing(center=ORIGIN, radius=1.2, tracker=None, turns=3.0, color=YELLOW, n_pulse=5, level=None, labels=True, font_size=22, bus=2.2)   VGroup：圖 16.9 的光纖環（示意）：圓環＋下方的直光纖（bus，左右各伸出 bus）＋耦合器方塊（κ:1−κ）；
        .ring、.fiber、.coupler、.ratio、.inp、.out（左右箭頭）、.names（E_in、E_out、E_1、E_2 的 Tex，labels=False 不畫）、.pulses（tracker 0→1 沿環逆時針繞 turns 圈）；
        level() -> 0–1（可選）：每格把環的亮度設成 0.25 + 0.75·level（環內強度）。.at(s) 周長比例 s（0 在耦合器，逆時針）的畫面點。**center 是環心，建立時給**；總高約 2·radius + 0.9；淡出前 clear_updaters
    branch_curves(owner, pts, stable, color=STABLE_COLOR, unstable_color=UNSTABLE_COLOR, width=3.0) -> VGroup(.solid, .dashed)   (N,2) 資料座標的一條曲線：stable (N,) 布林為真的段實線、假的段虛線（S 形穩態曲線：D16.card16("ramp")["branch"]、["stable"]）
    Argand 平面上「繞一圈」的動畫：DD.track_dot(box, D16.round_trip_path(E, A, B), tr)；倍率一對：MultiplierDisk(inner=B).track(D16.mults_of_I(I, B), tr)（共軛時在半徑 B 的圓上）；
    穩定圖（圖 16.12）：DataBox.curve ＋ span_bands；遲滯迴圈、分岔圖、吸引子：DataBox ＋ ScatterImage（往上 UP_COLOR、往下 DOWN_COLOR，tracker 揭開）。

第 17 章加的元件（數學在 ds_maps；用法範例 codes\scenes\l1700_draw_test.py）。第 2–16 章的元件沒有動。曲線一律是向量折線（DataBox.curve 或 poly_lines，每條 ≤ 2000 點，長的用 D17.split_runs 切）；大量點用 ScatterImage；影像用 FracImage(owner, rgba=…)
    FRACTAL_COLOR 黃（碎形本身）、WEIGHT_COLOR 橘（重量）、CELL_COLOR 藍（數到的格子）
    fill_poly(owner, pts, color, opacity=.5, stroke=1.5, stroke_color=None) -> VMobject   一個閉多邊形（(n,2) 或 complex，不抽樣，n ≤ 2600；Koch 方形、雪花）
    poly_fill(owner, polys, color, opacity=.7, stroke=0, merge=True)   很多個閉多邊形：merge=True 一條 VMobject（多條子路徑）、False 是 VGroup（≤ 600 個）；Sierpiński 三角形 D17.sier_triangles、地毯、格子
    squares(corners, l) -> (m,4,2)   左下角＋邊長的方塊（D17.box_cells、pascal_cells − l/2 都可以直接給）
    box_grid(owner, l, origin=(0,0), color=GREY_C, width=.8, opacity=.7) -> VMobject   框裡間距 l 的格線
    interval_bars(owner, intervals, heights, color=WEIGHT_COLOR, opacity=.7, y0=0, width=1) -> VGroup   不相連區間上的長條（圖 17.14 的重量）
    interval_lines(owner, intervals, y, color=FRACTAL_COLOR, width=4) -> VMobject   Cantor 集的一階（一排線段）
    measure_rgba(M, color=WEIGHT_COLOR, log=True, gamma=2) -> (H,W,4)   測度矩陣（D17.cascade_2d）轉影像（log：對數亮度；False：線性 (M/max)^gamma），給 FracImage(owner, rgba=…)；**owner 的框要和影像同比例**
    τ(q)、D_q、f(α)：DataBox.curve；f(α) 上走的點：track_dot(box, α + i f, tr)；Legendre 的切線：live_curve(box, func)；log–log 圖：DataBox.dots ＋ DataBox.curve。

第 18 章加的元件（數學在 ds_image；用法範例 codes\scenes\l1800_draw_test.py）。第 2–17 章的元件沒有動。影像一律由套件在執行時讀出（D18.card18），轉成 PNG 放 FRAC_CACHE（檔名是內容雜湊，git 不追蹤）
    SIGNAL_COLOR 淡藍（時間訊號）、SPEC_COLOR 黃（頻譜）、MASK_COLOR 青（0/1 影像、叢集）、EDGE_COLOR 橘（邊緣、高頻）
    image_rgba(A, lo=None, hi=None, color=None, bg=(10,10,16), gamma=1.0) -> (H,W,4)   (H,W,3) uint8 照原色；2-D 線性拉到 [lo, hi]（再 ^gamma）成灰階，給 color 就是 bg→color 的單色
    mask_rgba(M, color=MASK_COLOR, opacity=1.0) -> (H,W,4)   0–1 遮罩 → 透明底（疊在影像上）
    ImageFrame(shape, width=4.0, color=GREY_B, stroke=1.5)   DataBox 的子類別：資料座標是像素（x 0…W、y 0…H 往上），高 = width·H/W；.border；.rc2p(i, j)（第 i 列由上往下、第 j 行的像素中心）；
        .image(A, **image_rgba 參數) -> FracImage、.overlay(M, color, opacity) -> FracImage（先放好框）。FracImage 不能進 VGroup（用 Group）
    NumGrid(A, cell=0.5, fmt="{:d}", font_size=20, shade=True, lo=None, hi=None, color=GREY_B, fill=None, center=ORIGIN)   VGroup：數字方格（像素一小塊、Roberts／Sobel 核、DFT 矩陣）；
        shade=True 方塊是灰階（亮的格子字變黑），False 只畫邊（fill 給顏色就淡淡填）；.squares、.nums、.cell(i, j)、.num(i, j)、.highlight(i, j, color) -> 框（自己 add）。格子數 × Tex 的成本：≤ 64 格
    spec_curve(owner, x, y, color=SPEC_COLOR, width=1.5, nmax=1500) -> VMobject   長頻譜：留框內的 x、y 夾在框內（很負的 log 功率貼底）、minmax_thin（尖峰不會被抽樣吃掉）
    Butterfly(N=8, width=4.4, height=3.0, color=GREY_B, font_size=18, center=ORIGIN)   VGroup：radix-2 FFT 的蝴蝶圖；.dots[s]、.stages[s]（一層一層 ShowCreation）、.in_labels（位元反轉的 x）、.out_labels；.n_butterflies = (N/2)log₂N
    時間訊號、振幅譜：DataBox.curve（≤ 2000 點）；長的功率譜：spec_curve；直方圖：hist_bars；格子上的點：DataBox.dots（≤ 60）；頻域的圓：DataBox.curve 畫圓。

第 19 章加的元件（數學在 ds_control；用法範例 codes\scenes\l1900_draw_test.py）。第 2–18 章的元件沒有動
    CONTROL_COLOR 綠（控制開著）、KICK_COLOR 金（脈衝、推力）、DRIVE_COLOR 淡藍（驅動）、RESPONSE_COLOR 橘（回應）、AUX_COLOR 紫（輔助系統）
    ray_line(owner, p, v, color=GREY_B, width=2, opacity=1, dashed=False) -> Line   過資料點 p、方向 v 的直線截在框裡（鞍點的穩定／不穩定方向；owner 是 DataBox 或 PhasePlane）
    LogBox(xlim, dec=(-14, 2), width=6, height=3, xticks=None, ystep=2, labels=("t", r"\lVert e\rVert"), font_size=14)   DataBox 的子類別：縱軸是 log10，刻度寫 10^k；
        .lcurve(x, y, color, width, nmax=2000)：先取 log10（低於 10^dec[0] 的貼底）；c2p 的 y 是次方（c2p(t, -5) 是 10^{-5}）
    FlowBlocks(blocks, edges=(), width=2.2, height=0.8, font_size=22, color=GREY_B, fill=None, label_size=20)   VGroup：方塊圖；blocks = [(key, 文字, (x, y))]（"$…$" 是 Tex，否則中文）、
        edges = [(k1, k2, 標籤)] 直箭頭（水平或鉛直，看兩塊的相對位置）；fill = {key: 顏色}；.box、.text、.arrow、.elabel（dict）
    kick_arrows(owner, ns, frm, to, color=KICK_COLOR, width=3, tip=.12) -> VGroup   時間序列上的脈衝箭頭（(n, frm) → (n, to)，≤ 60 支）
    圖 19.2 的 C^p：poly_lines(box, D19.cp_runs(p))（極點處斷開）＋span_bands(box, ranges, -1, 1)；三角形：fill_poly；極點：MultiplierDisk ＋ root_marks；
    吸引子：ScatterImage（點少的用 DataBox.dots）；時間序列：DataBox.curve ＋ span_bands（控制開著的時段）；Lorenz：Space3D ＋ Curve3D；長條：hist_bars；表：NumTable。

第 20 章加的元件（數學在 ds_neural；用法範例 codes\scenes\l2000_draw_test.py）。第 2–19 章的元件沒有動
    NEURON_COLOR 青綠（神經元）、POS_COLOR 紅橘（正權重、+1）、NEG_COLOR 藍（負權重、−1）、TARGET_COLOR 黃綠（目標 t）、ON_COLOR／OFF_COLOR（圖樣的黑格／白格）
    NeuronUnit(inputs=("$x_1$","$x_2$","$x_3$"), wlabels=None, bias="$b_k$", out="$y_k$", phi=r"$\varphi(\cdot)$", center=ORIGIN, width=5.0, height=2.6, font_size=24, color=GREY_B, radius=.28)   VGroup：圖 20.1 的一個神經元；
        .inputs、.in_text、.edges（輸入箭頭）、.wtext、.sum（Σ 圓）、.phi（φ 方塊）、.out、.out_text、.bias、.bias_text；.set_weights(w) 顏色 POS／NEG、粗細 ∝ |w|
    NetDiagram(layers=(3,3,2), labels=None, bias=False, center=ORIGIN, width=5.0, height=3.0, radius=.26, font_size=22, color=GREY_B, edge_width=1.4)   VGroup：前饋網路（圖 20.3、20.4、20.6）；
        .nodes[l][i]、.edges[l]（l → l+1 的線，順序 i·n_{l+1}+j，偏差的邊排最後）、.edge(l, i, j)、.texts、.bias_nodes[l]；.set_weights(l, W)、.set_activity(l, a)（a ∈ [−1, 1] 填色）
    RecurrentNet(n=5, R=1.4, labels=None, self_loops=False, center=ORIGIN, radius=.28, font_size=22, color=GREY_B, edge_width=1.6)   VGroup：全連接的回饋網路（圖 20.5、20.9、Hopfield）：神經元在圓上（第 0 個在最上面、順時針）；
        .nodes[i]、.edge(i, j)、.edge_group、.loops（self_loops=True 時）、.texts；.set_state(s)（±1 → POS／NEG）、.set_weights(W)、.ring(i, color) -> 外框（自己 add）
    PatternGrid(s, shape=None, cell=.2, center=ORIGIN, signs=False, stroke=GREY_D, font_size=22)   VGroup：±1 圖樣（81 格＝81 個 Square，沒有 Tex）；shape=(列, 行)，預設一列；signs=True（≤ 12 格）格子裡寫 ±；
        .squares、.cell(k)、.set_state(s)（就地改顏色：非同步更新一格一格改）、.highlight(k, color) -> 框（自己 add）
    激活函數、權重的軌跡、MSE：DataBox.curve；向量場：PhasePlane.field（D20.hop_rhs(W, g)）；V 的等高線：contour(plane, F, levels)；平衡點：PhasePlane.equilibrium；
    吸引子（圖 20.13）：ScatterImage；遲滯（圖 20.14–20.16）：DataBox ＋ ScatterImage 或 DataBox.curve（往上 UP_COLOR、往下 DOWN_COLOR）；倍率：MultiplierDisk ＋ root_marks；表：NumTable；方塊圖：FlowBlocks。

第 21 章加的元件（數學在 ds_oscill；用法範例 codes\scenes\l2100_draw_test.py）。第 2–20 章的元件沒有動
    IN_COLOR 藍（輸入振子的時間序列）、OUT_COLOR 綠（計算振子、開著＝振盪＝1）、IDLE_COLOR 深灰（關著的振子）；興奮的連線 POS_COLOR、抑制的 NEG_COLOR（第 20 章的顏色）
    SpikeStrips(labels, t_max, width=6.4, row_h=.5, gap=.14, ylim=(-1, 1.5), xticks=None, center=ORIGIN, font_size=16, color=GREY_C)   VGroup：一排疊起來的時間序列（圖 21.6(b)、21.7(b)、21.8(b)、23.3(b)）：
        labels 由上到下（"$I_1$"…）、共用時間軸 [0, t_max]，只有最下面有刻度 xticks；.c2p(k, t, y)、.trace(k, t, u, color=OUT_COLOR, width=1.4, nmax=1500) -> VMobject（minmax_thin，尖峰不會被吃掉）；
        .rows[k]（框）、.texts[k]；.seg_lines(edges) 每段的鉛直虛線（穿過全部列）；.bands(k, edges, bits, color=OUT_COLOR, opacity=.16) 開著的段塗色；.bit_texts(k, edges, bits, font_size=18) 每段中央的 1／0；
        .cursor(tracker) 穿過全部列的游標（淡出前 clear_updaters）。**center 建立時給**；總高 = n·row_h + (n−1)·gap，左邊的標籤再占約 0.5
    OscCircuit(nodes, edges=(), center=ORIGIN, radius=.36, in_radius=.13, font_size=22, label_size=18, color=GREY_B, edge_width=2.4)   VGroup：振子電路圖（圖 21.6(a)、21.7(a)、21.8(a)、21.15、21.16）：
        nodes = [(key, 標籤, (x, y), kind)]（(x, y) 相對 center）：kind "osc" 大圓（計算振子，標籤在圓裡）、"in" 小圓（輸入，標籤在左）、"out" 只有標籤（輸出 Ô）、"bias" 小方塊（常數輸入 I_C，標籤在上或下）；
        edges = [(k1, k2, 標籤或 None, sign[, bend])]：sign > 0 興奮（三角箭頭，POS_COLOR）、< 0 抑制（線尾短橫槓 ⊣，NEG_COLOR）、0 灰色的線（輸出）；bend 是弧角（弧度，0 直線；O3 → O1 的繞線用 ±0.8）；
        .node[key]、.text[key]、.edge[(k1, k2)]（VGroup：線＋頭）、.elabel[(k1, k2)]；.set_on(key, on) 振子填 OUT_COLOR／IDLE_COLOR（輸入填 IN_COLOR）；.set_edges_opacity(op)
    HH 的電壓、閘門變數、f–I 曲線、FHN 的時間序列與振幅、JJ 的 I–V 遲滯：DataBox.curve（往上 UP_COLOR、往下 DOWN_COLOR）；FHN 與 JJ 的相平面：PhasePlane（.field、.equilibrium、.orbit）；
    真值表：NumTable（≤ 10 列，16 列的乘法器分兩張）；權重矩陣：NumGrid（fmt="{:.2f}"）；閾值的數線：DataBox ＋ span_bands；擺（JJ 的類比）：Pendulum。

慣例：版面檢查用 combkit.draw.fulton_draw.assert_in_frame；元件都用參數決定大小，不要事後 .scale()（箭頭會變形）。
PhasePlane(numbers=True) 的橫軸名放在軸的右端外側（第 4 章起；第 3 章 L0308 用 fix_xlabel 做同一件事）。
"""
import math
from pathlib import Path

import numpy as np
from manimlib import *

from manimlib.utils.iterables import resize_preserving_order as _keep_order

from combkit.draw.styles import zh

try:                                    # lynch_ds：codes/utils/ds_draw.py
    from . import ds_core as DC
except ImportError:                     # combkit：combkit/draw/ds_draw.py
    from .. import ds_core as DC  # type: ignore

STABLE_COLOR = "#58C4DD"
UNSTABLE_COLOR = "#FC6255"
SADDLE_COLOR = "#FFFF00"
CENTER_COLOR = "#83C167"
FIELD_COLOR = GREY_B
NULL_X_COLOR = "#A6CF8C"
NULL_Y_COLOR = "#C59DF0"
ORBIT_COLORS = ["#FFD166", "#58C4DD", "#FC6255", "#83C167", "#C59DF0", "#F0AC5F"]
ORBIT3D_COLORS = ("#58C4DD", "#83C167", "#FFD166", "#FC6255")   # 三維軌跡依 z 或時間上色的漸層
REGION_COLORS = {
    "saddle": "#FC6255",
    "stable node": "#58C4DD",
    "unstable node": "#F0AC5F",
    "stable focus": "#5CD0B3",
    "unstable focus": "#E07A9F",
}


def _decimals(step):
    """刻度間距需要幾位小數：1 → 0、0.5 → 1、0.25 → 2。"""
    for nd in range(4):
        if abs(step * 10 ** nd - round(step * 10 ** nd)) < 1e-9:
            return nd
    return 3


def _add_numbers(axes, step, font_size):
    """刻度數字（不含 0）；間距是整數時和 Axes.add_coordinate_labels 完全相同，否則每軸各自用夠的小數位數（0.5 不會印成 0）。"""
    if all(_decimals(s) == 0 for s in step):
        return axes.add_coordinate_labels(font_size=font_size)
    axes.coordinate_labels = VGroup(*[ax.add_numbers(excluding=[0], font_size=font_size, num_decimal_places=_decimals(s))
                                      for ax, s in zip((axes.x_axis, axes.y_axis), step)])
    return axes.coordinate_labels


def _first_run(pts, box, k0=0):
    """含第 k0 點、連續落在 box 內的那一段。"""
    (x0, x1), (y0, y1) = box
    ok = (pts[:, 0] >= x0) & (pts[:, 0] <= x1) & (pts[:, 1] >= y0) & (pts[:, 1] <= y1)
    if not ok[k0]:
        return pts[:0]
    a = k0
    while a > 0 and ok[a - 1]:
        a -= 1
    b = k0
    while b < len(pts) - 1 and ok[b + 1]:
        b += 1
    return pts[a:b + 1]


class PhasePlane(VGroup):
    def __init__(self, xlim=(-2, 2), ylim=(-2, 2), width=5.0, height=5.0, step=(1, 1), numbers=False,
                 labels=("x", "y"), font_size=20, **kwargs):
        super().__init__(**kwargs)
        self.box = (tuple(xlim), tuple(ylim))
        self.axes = Axes(x_range=(xlim[0], xlim[1], step[0]), y_range=(ylim[0], ylim[1], step[1]),
                         width=width, height=height,
                         axis_config=dict(stroke_color=GREY_C, include_tip=False, tick_size=0.05))
        self.add(self.axes)
        if numbers:
            _add_numbers(self.axes, step, font_size)
        self.labels = VGroup()
        if labels:
            lx = Tex(labels[0], font_size=font_size + 6).next_to(self.axes.c2p(xlim[1], 0), DOWN, 0.12).shift(0.12 * LEFT)
            ly = Tex(labels[1], font_size=font_size + 6).next_to(self.axes.c2p(0, ylim[1]), RIGHT, 0.12).shift(0.1 * DOWN)
            if not (xlim[0] <= 0 <= xlim[1]):
                ly.next_to(self.axes.c2p(xlim[0], ylim[1]), RIGHT, 0.12)
            if not (ylim[0] <= 0 <= ylim[1]):
                lx.next_to(self.axes.c2p(xlim[1], ylim[0]), UP, 0.12)
            elif numbers:                                   # 有刻度數字：放軸的右端外側，不壓到最後一個數字
                lx.next_to(self.axes.c2p(xlim[1], 0), RIGHT, buff=0.15)
            self.labels = VGroup(lx, ly).set_color(GREY_A)
            self.add(self.labels)

    # ------------------------------------------------------------ 換算
    def c2p(self, x, y):
        return self.axes.c2p(x, y)

    def _screen_dir(self, p, v):
        p, v = np.asarray(p, float), np.asarray(v, float)
        d = self.c2p(*(p + 1e-3 * v)) - self.c2p(*p)
        return d / np.linalg.norm(d)

    # ------------------------------------------------------------ 元件
    def field(self, f, n=12, color=FIELD_COLOR, length=0.7, opacity=(0.25, 0.75)):
        n = min(n, 12)
        (x0, x1), (y0, y1) = self.box
        P, U, M = DC.field_samples(f, (x0, x1), (y0, y1), n)
        cell = min(self.axes.x_axis.get_unit_size() * (x1 - x0), self.axes.y_axis.get_unit_size() * (y1 - y0)) / n
        L = length * cell
        lm = np.log(M + 1e-9)
        a = (lm - lm.min()) / (np.ptp(lm) + 1e-9)
        arrows = VGroup()
        for p, u, al in zip(P, U, a):
            c = self.c2p(*p)
            d = self._screen_dir(p, u) * L / 2
            arrows.add(Arrow(c - d, c + d, buff=0, thickness=1.6, max_tip_length_to_length_ratio=0.4)
                       .set_color(color).set_opacity(opacity[0] + (opacity[1] - opacity[0]) * al))
        return arrows

    def orbit(self, pts, color=ORBIT_COLORS[0], width=3, k0=0, nmax=2000):
        pts = np.asarray(pts, dtype=float)
        seg = DC.thin(_first_run(pts, self.box, k0), nmax)
        path = VMobject()
        if len(seg) >= 2:
            path.set_points_as_corners([self.c2p(x, y) for x, y in seg])
        path.pts = seg
        return path.set_stroke(color, width)

    def orbit_from(self, f, x0, t_end, color=ORBIT_COLORS[0], back=0.0, n=1500, width=3):
        _, F = DC.solve_in_box(f, x0, (0.0, t_end), self.box, n=n)
        k0 = 0
        if back > 0:
            _, B = DC.solve_in_box(f, x0, (0.0, -back), self.box, n=n)
            F = np.vstack([B[::-1], F[1:]])
            k0 = len(B) - 1
        return self.orbit(F, color, width, k0=k0)

    def nullcline(self, f, which, color=None, dashed=True, width=2.5):
        color = color or (NULL_X_COLOR if which == 0 else NULL_Y_COLOR)
        out = VGroup()
        for L in DC.nullcline_points(f, which, *self.box):
            for seg in DC.clip_box(L, *self.box):
                m = VMobject().set_points_as_corners([self.c2p(x, y) for x, y in DC.thin(seg, 600)])
                m.set_stroke(color, width)
                if dashed:
                    m = DashedVMobject(m, num_dashes=max(8, int(m.get_arc_length() / 0.12)))
                    m.set_stroke(color, width)
                out.add(m)
        return out

    def _clip_line(self, p, v):
        (x0, x1), (y0, y1) = self.box
        p, v = np.asarray(p, float), np.asarray(v, float)
        ts = []
        for k, (lo, hi) in enumerate(((x0, x1), (y0, y1))):
            if abs(v[k]) > 1e-12:
                ts += [(lo - p[k]) / v[k], (hi - p[k]) / v[k]]
        ts = sorted(ts)
        cand = [t for t in ts if all(self._inside(p + t * v, 1e-9))]
        return p + min(cand) * v, p + max(cand) * v

    def _inside(self, q, eps=0.0):
        (x0, x1), (y0, y1) = self.box
        return (x0 - eps <= q[0] <= x1 + eps, y0 - eps <= q[1] <= y1 + eps)

    def line_through(self, p, v, color=WHITE, width=2.5):
        a, b = self._clip_line(p, v)
        return Line(self.c2p(*a), self.c2p(*b)).set_stroke(color, width)

    def equilibrium(self, p, kind, radius=0.09):
        c = self.c2p(*p)
        if kind == "saddle":
            ring = Circle(radius=radius).move_to(c).set_stroke(SADDLE_COLOR, 2.5).set_fill(BLACK, 1)
            half = Sector(angle=PI, radius=radius, start_angle=PI / 2, arc_center=c)   # 左半填滿
            half.set_fill(SADDLE_COLOR, 1).set_stroke(width=0)
            return VGroup(ring, half)
        if kind.startswith("stable"):
            return VGroup(Dot(c, radius=radius).set_fill(STABLE_COLOR, 1).set_stroke(WHITE, 1.5))
        if kind.startswith("unstable"):
            return VGroup(Circle(radius=radius).move_to(c).set_stroke(UNSTABLE_COLOR, 3).set_fill(BLACK, 1))
        return VGroup(Circle(radius=radius).move_to(c).set_stroke(CENTER_COLOR, 3).set_fill(BLACK, 1),
                      Dot(c, radius=radius * 0.35).set_fill(CENTER_COLOR, 1))

    def eigenline(self, p, v, outward, color=None, n_arrows=2, width=3):
        color = color or (UNSTABLE_COLOR if outward else STABLE_COLOR)
        a, b = self._clip_line(p, v)
        line = Line(self.c2p(*a), self.c2p(*b)).set_stroke(color, width)
        tips = VGroup()
        p = np.asarray(p, float)
        for end in (a, b):
            for k in range(1, n_arrows + 1):
                q = p + (end - p) * k / (n_arrows + 1)
                d = self._screen_dir(p, end - p) * (1 if outward else -1)
                tips.add(ArrowTip(angle=np.arctan2(d[1], d[0]), width=0.16, length=0.18)
                         .set_fill(color, 1).move_to(self.c2p(*q)))
        return VGroup(line, tips)

    def short_eig(self, p, v, outward, L=0.6, width=3):
        return short_eig(self, p, v, outward, L, width)

    def matrix_anim(self, M, mob, **kwargs):
        """把 mob 照數學座標的線性映射 M（2×2）變形、以本平面的原點為中心 -> ApplyPointwiseFunction 動畫
        （ManimGL 的 ApplyMatrix 是繞畫面原點；這裡換成繞 c2p(0, 0)，並考慮 x、y 單位長不同）。"""
        o = self.c2p(0, 0)
        ux, uy = self.axes.x_axis.get_unit_size(), self.axes.y_axis.get_unit_size()
        S = np.diag([ux, uy])
        Ms = S @ np.asarray(M, float) @ np.linalg.inv(S)
        full = np.identity(3)
        full[:2, :2] = Ms
        return ApplyPointwiseFunction(lambda p: o + (p - o) @ full.T, mob, **kwargs)

    def flow_dots(self, trajs, color=WHITE, radius=0.05):
        tracker = ValueTracker(0.0)
        dots = VGroup()
        for X in trajs:
            X = np.asarray(X, float)
            d = Dot(self.c2p(*X[0]), radius=radius).set_fill(color, 1)
            d.add_updater(_dot_updater(self, X, tracker))
            dots.add(d)
        return dots, tracker

    def flow_grid(self, f, n=6, t_end=3.0, color=WHITE, radius=0.045, back=0.0, npts=400):
        """「流動感」：n×n 個格點（格子中心）各自沿預先算好的軌跡移動 -> (dots, tracker)；
        取代 ManimGL 的 AnimatedStreamLines（這台 ManimGL 1.7.2 的 AnimatedStreamLines.update 和 Mobject.update 的參數不合，
        scene.wait 時 TypeError）。back > 0 時先倒退 back 再出發（點會從框邊流進來）。"""
        (x0, x1), (y0, y1) = self.box
        xs = x0 + (np.arange(n) + 0.5) * (x1 - x0) / n
        ys = y0 + (np.arange(n) + 0.5) * (y1 - y0) / n
        trajs = []
        for x in xs:
            for y in ys:
                p = np.array([x, y])
                if back > 0:
                    _, B = DC.solve_in_box(f, p, (0.0, -back), self.box, n=npts)
                    p = B[-1]
                _, X = DC.solve_in_box(f, p, (0.0, t_end + back), self.box, n=npts)
                if len(X) < npts:                                   # 提早出框：重複最後一點（在框外，所以隱形）
                    X = np.vstack([X, np.repeat(X[-1:], npts - len(X), axis=0)])
                trajs.append(X)
        return self.flow_dots(trajs, color=color, radius=radius)


def _dot_updater(plane, X, tracker):
    n = len(X) - 1

    def upd(m):
        k = int(round(np.clip(tracker.get_value(), 0, 1) * n))
        q = X[k]
        (x0, x1), (y0, y1) = plane.box
        m.move_to(plane.c2p(*q))
        m.set_opacity(1.0 if (x0 <= q[0] <= x1 and y0 <= q[1] <= y1) else 0.0)
    return upd


class TraceDetMap(VGroup):
    LABEL_ZH = {"saddle": "鞍點", "stable node": "穩定節點", "unstable node": "不穩定節點",
                "stable focus": "穩定焦點", "unstable focus": "不穩定焦點"}

    def __init__(self, t_range=(-6, 6), d_range=(-4, 10), width=5.0, height=4.0, step=(2, 2), label_pos=None,
                 font_size=22, fill_opacity=0.22, labels=True, **kwargs):
        super().__init__(**kwargs)
        t0, t1 = t_range
        d0, d1 = d_range
        self.t_range, self.d_range = t_range, d_range
        self.axes = Axes(x_range=(t0, t1, step[0]), y_range=(d0, d1, step[1]), width=width, height=height,
                         axis_config=dict(stroke_color=GREY_C, include_tip=False, tick_size=0.05))
        c2p = self.axes.c2p
        T = np.linspace(t0, t1, 241)
        Dp = np.clip(T * T / 4, d0, d1)
        tl = -2 * np.sqrt(d1)                       # 拋物線碰到上緣的 T
        tl, tr = max(tl, t0), min(-tl, t1)
        Tl, Tr = np.linspace(t0, 0, 121), np.linspace(0, t1, 121)
        par = lambda ts: [c2p(t, min(t * t / 4, d1)) for t in ts]  # noqa: E731
        polys = {
            "saddle": [c2p(t0, 0), c2p(t1, 0), c2p(t1, d0), c2p(t0, d0)],
            "stable node": [c2p(t0, 0), c2p(0, 0)] + par(Tl[::-1]),
            "unstable node": [c2p(0, 0), c2p(t1, 0)] + par(Tr[::-1]),
            "stable focus": [c2p(0, 0), c2p(0, d1)] + [c2p(t, d1) for t in (tl,)] + par(np.linspace(tl, 0, 81)),
            "unstable focus": [c2p(0, 0), c2p(0, d1)] + [c2p(tr, d1)] + par(np.linspace(tr, 0, 81)),
        }
        self.regions = {}
        for key, pts in polys.items():
            poly = Polygon(*pts).set_fill(REGION_COLORS[key], fill_opacity).set_stroke(width=0)
            self.regions[key] = poly
        self.add(*self.regions.values(), self.axes)
        self.parabola = VMobject().set_points_smoothly([c2p(t, d) for t, d in zip(T, Dp) if t * t / 4 <= d1 + 1e-9])
        self.parabola.set_stroke(WHITE, 2.5)
        self.center_line = Line(c2p(0, 0), c2p(0, d1)).set_stroke(CENTER_COLOR, 3)
        self.add(self.parabola, self.center_line)
        lt = Tex("T", font_size=font_size + 4).next_to(c2p(t1, 0), DOWN, 0.12).shift(0.1 * LEFT)
        ld = Tex("D", font_size=font_size + 4).next_to(c2p(0, d1), RIGHT, 0.12).shift(0.12 * DOWN)
        self.axis_labels = VGroup(lt, ld).set_color(GREY_A)
        self.add(self.axis_labels)
        self.region_labels = {}
        if labels:
            pos = {"saddle": (t0 + 0.25 * (t1 - t0), d0 / 2),
                   "stable node": (0.72 * t0, min(t0 * t0 / 4, d1) * 0.3),
                   "unstable node": (0.72 * t1, min(t1 * t1 / 4, d1) * 0.3),
                   "stable focus": (0.45 * tl, 0.88 * d1),
                   "unstable focus": (0.45 * tr, 0.88 * d1)}
            pos.update(label_pos or {})
            for key, (t, d) in pos.items():
                lab = zh(self.LABEL_ZH[key], font_size=font_size).move_to(c2p(t, d))
                lab.set_color(REGION_COLORS[key])
                self.region_labels[key] = lab
                self.add(lab)

    def c2p(self, T, D):
        return self.axes.c2p(T, D)

    def dot(self, T, D, color=YELLOW, radius=0.09):
        return Dot(self.c2p(T, D), radius=radius).set_fill(color, 1).set_stroke(BLACK, 1.5)

    def move_dot(self, dot, T, D):
        dot.move_to(self.c2p(T, D))
        return dot


class TimeSeries(VGroup):
    def __init__(self, t_max=6.0, x_range=(-1, 1), width=4.0, height=1.6, t_step=1.0, x_step=1.0, label="x",
                 font_size=20, numbers=False, **kwargs):
        super().__init__(**kwargs)
        self.t_max, self.x_range = t_max, x_range
        self.axes = Axes(x_range=(0, t_max, t_step), y_range=(x_range[0], x_range[1], x_step), width=width, height=height,
                         axis_config=dict(stroke_color=GREY_C, include_tip=False, tick_size=0.04))
        if numbers:
            _add_numbers(self.axes, (t_step, x_step), font_size - 2)
        lt = Tex("t", font_size=font_size + 2).next_to(self.axes.c2p(t_max, 0), RIGHT if numbers else DOWN, 0.1)
        lx = Tex(label, font_size=font_size + 2).next_to(self.axes.c2p(0, x_range[1]), LEFT, 0.1)
        self.axis_labels = VGroup(lt, lx).set_color(GREY_A)
        self.add(self.axes, self.axis_labels)

    def c2p(self, t, x):
        return self.axes.c2p(t, x)

    def curve(self, ts, xs, color=YELLOW, width=2.5, clip="break", minmax=False):
        """clip="break"：超出 x 範圍就斷開（邊界上補內插點）；clip="clamp"：舊行為，壓在邊界上。t > t_max 的部分丟掉。
        minmax=True：長時間圖先用 minmax_thin 降頻（保留每格的最大最小值）。"""
        ts, xs = np.asarray(ts, float), np.asarray(xs, float)
        keep = ts <= self.t_max + 1e-9
        ts, xs = ts[keep], xs[keep]
        if minmax:
            ts, xs = minmax_thin(ts, xs)
        if clip == "clamp":
            pts = np.column_stack([ts, np.clip(xs, *self.x_range)])
            m = VMobject().set_points_as_corners([self.axes.c2p(t, x) for t, x in DC.thin(pts, 1500)])
            return m.set_stroke(color, width)
        return _broken_curve(self.axes, ts, xs, self.x_range, color, width)


def _range_runs(ts, xs, lo, hi):
    """把 (t, x) 切成落在 [lo, hi] 內的幾段；每段的頭尾在邊界上補一個線性內插點 -> list[(N,2)]。"""
    ok = (xs >= lo) & (xs <= hi)
    runs, k, n = [], 0, len(xs)
    while k < n:
        if not ok[k]:
            k += 1
            continue
        a = k
        while k < n and ok[k]:
            k += 1
        seg = [(ts[i], xs[i]) for i in range(a, k)]
        for j, j_in, front in ((a - 1, a, True), (k, k - 1, False)):
            if 0 <= j < n:                                       # 鄰點在範圍外：補邊界上的交點
                edge = hi if xs[j] > hi else lo
                s = (edge - xs[j_in]) / (xs[j] - xs[j_in])
                q = (ts[j_in] + s * (ts[j] - ts[j_in]), edge)
                seg = [q] + seg if front else seg + [q]
        if len(seg) >= 2:
            runs.append(np.array(seg))
    return runs


def _broken_curve(axes, ts, xs, x_range, color, width, nmax=1500):
    """一條 VMobject、每一段在範圍內的資料是一條子路徑；全部出界時回傳長度 0 的曲線（仍可加進場景、做 ShowCreation）。"""
    runs = _range_runs(np.asarray(ts, float), np.asarray(xs, float), *x_range)
    m = VMobject()
    total = sum(len(r) for r in runs)
    if not runs:
        p = axes.c2p(ts[0] if len(ts) else 0, x_range[0])
        m.set_points_as_corners([p, p])
        return m.set_stroke(color, width, opacity=0)
    for i, r in enumerate(runs):
        r = DC.thin(r, max(2, int(nmax * len(r) / total)))
        pts = [axes.c2p(t, x) for t, x in r]
        if i == 0:
            m.set_points_as_corners(pts)
        else:
            m.start_new_path(pts[0])
            m.add_points_as_corners(pts[1:])
    return m.set_stroke(color, width)


# ====================================================================== 第 4 章：族群、可移動的直線、等高線
PREY_COLOR = "#8BD17C"
PRED_COLOR = "#F2766B"


def _val(v):
    """數字、ValueTracker 或無參數函式 -> float。"""
    if isinstance(v, ValueTracker):
        return float(v.get_value())
    if callable(v):
        return float(v())
    return float(v)


def _line_in_box(a, b, c, box):
    """直線 ax + by = c 與框的交線段 -> ((x0,y0),(x1,y1)) 或 None（Liang–Barsky）。"""
    n2 = a * a + b * b
    if n2 < 1e-24:
        return None
    p0 = np.array([a, b]) * c / n2
    v = np.array([-b, a]) / np.sqrt(n2)
    (x0, x1), (y0, y1) = box
    lo, hi = -1e9, 1e9
    for k, (mn, mx) in enumerate(((x0, x1), (y0, y1))):
        if abs(v[k]) < 1e-15:
            if not (mn - 1e-12 <= p0[k] <= mx + 1e-12):
                return None
            continue
        t0, t1 = sorted(((mn - p0[k]) / v[k], (mx - p0[k]) / v[k]))
        lo, hi = max(lo, t0), min(hi, t1)
    if hi - lo < 1e-9:
        return None
    return tuple(p0 + lo * v), tuple(p0 + hi * v)


def movable_line(plane, a, b, c, color=WHITE, width=3, dashed=False, num_dashes=None):
    """直線 ax + by = c（截在框內）；a、b、c 是 ValueTracker／函式時加 updater，每格重算端點。"""
    def ends():
        return _line_in_box(_val(a), _val(b), _val(c), plane.box)

    diag = np.linalg.norm(plane.c2p(plane.box[0][1], plane.box[1][1]) - plane.c2p(plane.box[0][0], plane.box[1][0]))
    nd = num_dashes or max(8, int(diag / 0.14))

    def build():
        e = ends()
        if e is None:                                   # 整條線在框外：隱形
            p = plane.c2p(plane.box[0][0], plane.box[1][0])
            A, B, op = p, p + 1e-3 * RIGHT, 0.0
        else:
            A, B, op = plane.c2p(*e[0]), plane.c2p(*e[1]), 1.0
        if dashed:
            return DashedVMobject(Line(A, B), num_dashes=nd).set_stroke(color, width, opacity=op)
        return VMobject().set_points_as_corners([A, B]).set_stroke(color, width, opacity=op)

    line = build()
    line.math_ends = ends
    if any(isinstance(v, ValueTracker) or callable(v) for v in (a, b, c)):
        line.add_updater(lambda m: m.become(build()))
    return line


def tracked_dot(plane, func, color=YELLOW, radius=0.08):
    """跟著 func() = (x, y) 走的點（例：兩條可移動零斜線的交點）；出框時隱形。"""
    dot = Dot(plane.c2p(0, 0), radius=radius).set_fill(color, 1).set_stroke(BLACK, 1.5)

    def upd(m):
        x, y = func()
        (x0, x1), (y0, y1) = plane.box
        inside = bool(np.isfinite(x) and np.isfinite(y) and x0 - 1e-9 <= x <= x1 + 1e-9 and y0 - 1e-9 <= y <= y1 + 1e-9)
        if inside:
            m.move_to(plane.c2p(x, y))
        m.set_fill(opacity=1.0 if inside else 0.0).set_stroke(opacity=1.0 if inside else 0.0)
    upd(dot)
    dot.add_updater(upd)
    return dot


def contour(plane, F, levels, color=WHITE, width=2.5, n=301):
    """F(X, Y) 在 plane 框內的等高線（contourpy）；每個 level 一個 VGroup（.level 記下值）。非有限值（例 ln 0）遮掉。"""
    import contourpy

    (x0, x1), (y0, y1) = plane.box
    X, Y = np.meshgrid(np.linspace(x0, x1, n), np.linspace(y0, y1, n))
    with np.errstate(divide="ignore", invalid="ignore"):
        Z = np.asarray(F(X, Y), dtype=float) * np.ones_like(X)
    Z = np.ma.masked_invalid(Z)
    gen = contourpy.contour_generator(X, Y, Z)
    colors = list(color) if isinstance(color, (list, tuple)) else [color] * len(levels)
    out = VGroup()
    for lev, col in zip(levels, colors):
        g = VGroup()
        for L in gen.lines(float(lev)):
            for seg in DC.clip_box(np.asarray(L), *plane.box):
                g.add(VMobject().set_points_as_corners([plane.c2p(x, y) for x, y in DC.thin(seg, 800)]).set_stroke(col, width))
        g.level = lev
        out.add(g)
    return out


class PopulationPlot(VGroup):
    """族群的時間圖：兩條曲線（獵物綠、掠食者紅）＋右上角圖例。縱軸從 0 開始。"""

    def __init__(self, t_max=20.0, y_max=8.0, width=6.0, height=2.6, t_step=5.0, y_step=2.0,
                 names=("獵物 x", "掠食者 y"), colors=(PREY_COLOR, PRED_COLOR), numbers=True, font_size=18, **kwargs):
        super().__init__(**kwargs)
        self.t_max, self.y_max, self.colors = t_max, y_max, colors
        self.axes = Axes(x_range=(0, t_max, t_step), y_range=(0, y_max, y_step), width=width, height=height,
                         axis_config=dict(stroke_color=GREY_C, include_tip=False, tick_size=0.04))
        self.add(self.axes)
        if numbers:
            _add_numbers(self.axes, (t_step, y_step), font_size)
        lt = Tex("t", font_size=font_size + 4).next_to(self.axes.c2p(t_max, 0), RIGHT, 0.15)
        self.axis_labels = VGroup(lt).set_color(GREY_A)
        rows = VGroup()
        for name, col in zip(names, colors):
            rows.add(VGroup(Line(ORIGIN, 0.4 * RIGHT).set_stroke(col, 4), zh(name, font_size=font_size).set_color(col))
                     .arrange(RIGHT, buff=0.12))
        rows.arrange(RIGHT, buff=0.35)
        rows.next_to(self.axes, UP, buff=0.08).align_to(self.axes, RIGHT)     # 圖例在框的右上方外側，不壓曲線
        self.legend = rows
        self.add(self.axis_labels, self.legend)

    def c2p(self, t, y):
        return self.axes.c2p(t, y)

    def curve(self, ts, ys, which=0, width=2.5, color=None):
        ts, ys = np.asarray(ts, float), np.asarray(ys, float)
        keep = ts <= self.t_max + 1e-9
        return _broken_curve(self.axes, ts[keep], ys[keep], (0.0, self.y_max), color or self.colors[which], width)

    def curves(self, ts, X, width=2.5):
        X = np.asarray(X, float)
        return VGroup(self.curve(ts, X[:, 0], 0, width), self.curve(ts, X[:, 1], 1, width))

    def grow(self, ts, X, tracker, width=2.5, radius=0.06):
        """隨 tracker（0→1）長出來的兩條曲線＋曲線頭上的兩個點；第 k 點 = round(tracker·(N−1))（和 flow_dots 相同）。"""
        ts, X = np.asarray(ts, float), np.asarray(X, float)
        n = len(ts) - 1

        def k_now():
            return int(round(np.clip(tracker.get_value(), 0, 1) * n))

        def mk(which):
            def build():
                k = max(k_now(), 1)
                return self.curve(ts[:k + 1], X[:k + 1, which], which, width)
            m = build()
            m.add_updater(lambda mob: mob.become(build()))
            return m

        def dot(which):
            d = Dot(radius=radius).set_fill(self.colors[which], 1).set_stroke(BLACK, 1)

            def upd(m):
                k = k_now()
                t, y = ts[k], X[k, which]
                ok = bool(t <= self.t_max + 1e-9 and 0 <= y <= self.y_max)
                m.move_to(self.c2p(min(t, self.t_max), float(np.clip(y, 0, self.y_max))))
                m.set_fill(opacity=1.0 if ok else 0.0).set_stroke(opacity=1.0 if ok else 0.0)
            upd(d)
            d.add_updater(upd)
            return d
        return VGroup(mk(0), mk(1), dot(0), dot(1))


# ====================================================================== 第 3 章場景裡的輔助函式（收進來）
def inbox_run(pts, k0, lim):
    """含第 k0 點、連續落在 [−lim, lim]²（lim 是數字）或 lim = ((x0,x1),(y0,y1)) 內的那一段點列（給 flow_dots）。"""
    pts = np.asarray(pts, float)
    box = ((-lim, lim), (-lim, lim)) if np.ndim(lim) == 0 else lim
    return _first_run(pts, box, k0)


def short_eig(plane, p, v, outward, L=0.6, width=3):
    """特徵向量的一小段（±L，數學座標）＋兩個方向箭頭；eigenline 畫滿整個框太長時用。"""
    p, v = np.asarray(p, float), np.asarray(v, float) / np.linalg.norm(v)
    color = UNSTABLE_COLOR if outward else STABLE_COLOR
    line = Line(plane.c2p(*(p - L * v)), plane.c2p(*(p + L * v))).set_stroke(color, width)
    tips = VGroup()
    for s in (1, -1):
        d = plane._screen_dir(p, s * v) * (1 if outward else -1)
        tips.add(ArrowTip(angle=np.arctan2(d[1], d[0]), width=0.14, length=0.16).set_fill(color, 1)
                 .move_to(plane.c2p(*(p + 0.6 * L * s * v))))
    return VGroup(line, tips)


def fix_xlabel(plane):
    """橫軸名稱改放在軸的右端外側（不壓到最後一個刻度數字）。"""
    plane.labels[0].next_to(plane.c2p(plane.box[0][1], 0), RIGHT, buff=0.15)
    return plane


def stack_label(tdm, key, pos, split=3, font_size=20):
    """把 TraceDetMap 的一個中文標籤換成兩行（小地圖裡一行放不下時），放在數學座標 pos。"""
    old = tdm.region_labels[key]
    text = TraceDetMap.LABEL_ZH[key]
    new = VGroup(zh(text[:split], font_size=font_size), zh(text[split:], font_size=font_size)).arrange(DOWN, buff=0.06)
    new.set_color(REGION_COLORS[key]).move_to(tdm.c2p(*pos))
    tdm.remove(old)
    tdm.add(new)
    tdm.region_labels[key] = new
    return new


def _td_region(T, D, tol=1e-9):
    """和 ds_planar.trace_det_region 相同的五區判斷（只回傳 key；邊界回傳 None）。"""
    if D < -tol:
        return "saddle"
    if abs(D) <= tol:
        return None
    disc = T * T - 4 * D
    if abs(T) <= tol or abs(disc) <= tol:
        return None
    if disc > 0:
        return "stable node" if T < 0 else "unstable node"
    return "stable focus" if T < 0 else "unstable focus"


def check_labels(tdm, avoid_D=None, gap=0.08):
    """assert：每個中文標籤的四個角都在自己的區與範圍內、離開軸名 T、D，且（給了 avoid_D 時）不碰 D = avoid_D 的水平線。"""
    from combkit.draw.fulton_draw import assert_apart
    (t0, t1), (d0, d1) = tdm.t_range, tdm.d_range
    for key, lab in tdm.region_labels.items():
        Ds = []
        for corner in (UL, UR, DL, DR):
            T, D = tdm.axes.p2c(lab.get_corner(corner))[:2]
            assert t0 <= T <= t1 and d0 <= D <= d1 and _td_region(T, D) == key, (key, corner, T, D)
            Ds.append(D)
        for al in tdm.axis_labels:
            assert_apart(lab, al, gap)
        if avoid_D is not None:
            pad = 0.15 * (d1 - d0) / tdm.axes.get_height()
            assert not (min(Ds) - pad < avoid_D < max(Ds) + pad), (key, Ds)


# ====================================================================== 第 5 章：相線、通量、環形區域、指南針、誤差圖
FLUX_IN_COLOR = "#83C167"
FLUX_OUT_COLOR = "#FC6255"


def sci_tex(v, digits=2):
    """數字 -> LaTeX：0.001 ≤ |v| < 1000 用一般小數（最多 digits+1 位有效數字），其餘 a×10^k。"""
    if v == 0:
        return "0"
    a = abs(v)
    if 1e-3 <= a < 1000:
        return f"{v:.{digits + 1}g}"
    k = int(np.floor(np.log10(a)))
    return f"{v / 10.0 ** k:.{digits}g}" + r"\times 10^{" + str(k) + "}"


def nice_max(v):
    """≥ v 的好看的數：{1, 1.5, 2, 3, 4, 5, 6, 8, 10} × 10^k。"""
    k = int(np.floor(np.log10(v)))
    f = v / 10.0 ** k
    for c in (1, 1.5, 2, 3, 4, 5, 6, 8, 10):
        if f <= c + 1e-12:
            return c * 10.0 ** k
    return 10.0 ** (k + 1)


def minmax_thin(ts, xs, nmax=1500):
    """長時間序列降頻：切成 nmax/2 格，每格留最小值與最大值（依時間順序），振盪的包絡線不會被均勻抽樣吃掉。"""
    ts, xs = np.asarray(ts, float), np.asarray(xs, float)
    n = len(ts)
    if n <= nmax:
        return ts, xs
    edges = np.linspace(0, n, nmax // 2 + 1).astype(int)
    keep = [0, n - 1]
    for a, b in zip(edges[:-1], edges[1:]):
        if b > a:
            seg = xs[a:b]
            keep += [a + int(np.argmin(seg)), a + int(np.argmax(seg))]
    keep = np.unique(keep)
    return ts[keep], xs[keep]


class PhaseLine(VGroup):
    """一維相線：ṙ 對 r 的圖＋軸上的箭頭與平衡點記號（所有零件都是子物件，見檔頭）。"""
    SIDE_EPS = 1e-3

    def __init__(self, f, r_range=(0, 4), y_range=(-2, 2), width=5.0, height=2.6, step=(1, 1), roots=None,
                 labels=("r", r"\dot r"), numbers=True, font_size=20, color=YELLOW, **kwargs):
        super().__init__(**kwargs)
        self.f, self.r_range, self.y_range = f, r_range, y_range
        r0, r1 = r_range
        self.axes = Axes(x_range=(r0, r1, step[0]), y_range=(y_range[0], y_range[1], step[1]), width=width, height=height,
                         axis_config=dict(stroke_color=GREY_C, include_tip=False, tick_size=0.05))
        self.add(self.axes)
        if numbers:
            _add_numbers(self.axes, step, font_size - 2)
        lr = Tex(labels[0], font_size=font_size + 4).next_to(self.axes.c2p(r1, 0), RIGHT, buff=0.15)
        lf = Tex(labels[1], font_size=font_size + 4).next_to(self.axes.c2p(0, y_range[1]), RIGHT, 0.12).shift(0.1 * DOWN)
        self.axis_labels = VGroup(lr, lf).set_color(GREY_A)
        rs = np.linspace(r0, r1, 801)
        ys = np.asarray(f(rs), float)
        self.graph = _broken_curve(self.axes, rs, ys, y_range, color, 3)
        if roots is None:
            roots = self._find_roots(rs, ys)
        self.roots = sorted(float(r) for r in roots)
        self.kinds = [(r, self._kind(r)) for r in self.roots]
        self.marks = VGroup(*[PhasePlane.equilibrium(self, (r, 0), "saddle" if k == "semistable" else k) for r, k in self.kinds])
        self.arrows = self._make_arrows()
        self.add(self.axis_labels, self.graph, self.arrows, self.marks)

    def c2p(self, r, y):
        return self.axes.c2p(r, y)

    def _find_roots(self, rs, ys):
        out = []
        for a, b, fa, fb in zip(rs[:-1], rs[1:], ys[:-1], ys[1:]):
            if abs(fa) < 1e-12:
                out.append(a)
            elif fa * fb < 0:
                for _ in range(60):
                    m = 0.5 * (a + b)
                    fm = float(self.f(m))
                    if fa * fm <= 0:
                        b = m
                    else:
                        a, fa = m, fm
                out.append(0.5 * (a + b))
        return out

    def _kind(self, r):
        e = self.SIDE_EPS
        left = float(self.f(r - e)) if r - e >= self.r_range[0] else None
        right = float(self.f(r + e)) if r + e <= self.r_range[1] else None
        if left is None:
            return "stable" if right < 0 else "unstable"
        if right is None:
            return "stable" if left > 0 else "unstable"
        if left > 0 > right:
            return "stable"
        if left < 0 < right:
            return "unstable"
        return "semistable"

    def _make_arrows(self, length=0.42):
        pts = [self.r_range[0]] + [r for r in self.roots if self.r_range[0] < r < self.r_range[1]] + [self.r_range[1]]
        out = VGroup()
        for a, b in zip(pts[:-1], pts[1:]):
            m = 0.5 * (a + b)
            v = float(self.f(m))
            if abs(v) < 1e-12:
                continue
            c = self.c2p(m, 0)
            d = (RIGHT if v > 0 else LEFT) * length / 2
            out.add(Arrow(c - d, c + d, buff=0, thickness=3, max_tip_length_to_length_ratio=0.5).set_color(WHITE))
        return out

    def slope_line(self, r, L=0.5, color=WHITE, width=3):
        s = (float(self.f(r + 1e-6)) - float(self.f(r - 1e-6))) / 2e-6
        return Line(self.c2p(r - L, -s * L), self.c2p(r + L, s * L)).set_stroke(color, width)

    def bead(self, X, tracker, color=YELLOW, radius=0.09):
        """第 2 章：相線上的珠子。X (N,) 是 r 的陣列（先算好），tracker 0→1 走完；超出 r_range 的部分停在邊上。淡出前 clear_updaters。"""
        X = np.clip(np.asarray(X, float), *self.r_range)
        n = len(X) - 1
        d = Dot(self.c2p(X[0], 0), radius=radius).set_fill(color, 1).set_stroke(BLACK, 1)
        d.add_updater(lambda m: m.move_to(self.c2p(X[int(round(min(max(float(tracker.get_value()), 0.0), 1.0) * n))], 0)))
        return d


def _arrow_at(plane, p, v, length, width, color):
    """從數學座標 p 出發、方向 v、畫面長度 length 的箭頭。"""
    a = plane.c2p(*p)
    return Arrow(a, a + plane._screen_dir(p, v) * length, buff=0, thickness=width, max_tip_length_to_length_ratio=0.45).set_color(color)


def flux_box(plane, rect, F, n=5, length=0.34, width=3):
    """矩形四邊的向量箭頭（依序 top、right、bottom、left），向內綠、向外紅。每一邊 .inward、.normal（向內為負）。"""
    (x0, x1), (y0, y1) = rect
    s = (np.arange(n) + 0.5) / n
    sides = (("top", (x0, y1), (x1, y1), (0, 1)), ("right", (x1, y1), (x1, y0), (1, 0)),
             ("bottom", (x1, y0), (x0, y0), (0, -1)), ("left", (x0, y0), (x0, y1), (-1, 0)))
    out = VGroup()
    out.sides = {}
    for name, a, b, nv in sides:
        a, b, nv = np.array(a, float), np.array(b, float), np.array(nv, float)
        arrows, normal = VGroup(), []
        for t in s:
            p = a + t * (b - a)
            v = np.array(F(p), float)
            nc = float(v @ nv)
            normal.append(nc)
            arrows.add(_arrow_at(plane, p, v, length, width, FLUX_IN_COLOR if nc < 0 else FLUX_OUT_COLOR))
        g = VGroup(Line(plane.c2p(*a), plane.c2p(*b)).set_stroke(WHITE, 3), arrows)
        g.name, g.normal, g.inward = name, np.array(normal), bool(max(normal) < 0)
        out.add(g)
        out.sides[name] = g
    return out


def _signed_area(pts):
    x, y = pts[:, 0], pts[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def _closed_open(pts):
    """閉曲線點列 -> 不重複最後一點的 (N,2)。"""
    pts = np.asarray(pts, float)
    return pts[:-1] if np.linalg.norm(pts[0] - pts[-1]) < 1e-12 else pts


def flux_curve(plane, pts, F, n=16, length=0.3, width=3):
    """閉曲線上的向量箭頭：VGroup(曲線, 箭頭們)，.normal（向內為負）、.inward、.outward。"""
    P = _closed_open(pts)
    ori = 1.0 if _signed_area(P) > 0 else -1.0
    idx = (np.arange(n) * len(P) / n).astype(int)
    arrows, normal = VGroup(), []
    for i in idx:
        tang = P[(i + 1) % len(P)] - P[i - 1]
        nv = ori * np.array([tang[1], -tang[0]])
        nv /= np.linalg.norm(nv)
        v = np.array(F(P[i]), float)
        nc = float(v @ nv)
        normal.append(nc)
        arrows.add(_arrow_at(plane, P[i], v, length, width, FLUX_IN_COLOR if nc < 0 else FLUX_OUT_COLOR))
    loop = VMobject().set_points_as_corners([plane.c2p(x, y) for x, y in np.vstack([P, P[:1]])]).set_stroke(WHITE, 3)
    g = VGroup(loop, arrows)
    g.normal, g.inward, g.outward = np.array(normal), bool(max(normal) < 0), bool(min(normal) > 0)
    return g


def ring_region(plane, outer, inner, color=YELLOW, opacity=0.2, stroke=2.5):
    """外圈 outer、內圈 inner 之間的區域：VGroup(填色, 外邊, 內邊)。填色是一個多邊形，外圈走完經一條零寬度的縫走內圈（反方向）。"""
    O, I = _closed_open(outer), _closed_open(inner)
    if _signed_area(O) < 0:
        O = O[::-1]
    if _signed_area(I) > 0:
        I = I[::-1]
    k = int(np.argmin(np.sum((I - O[0]) ** 2, axis=1)))
    I = np.roll(I, -k, axis=0)
    loop = np.vstack([O, O[:1], I, I[:1], O[:1]])
    fill = VMobject().set_points_as_corners([plane.c2p(x, y) for x, y in loop]).set_fill(color, opacity).set_stroke(width=0)
    edges = [VMobject().set_points_as_corners([plane.c2p(x, y) for x, y in np.vstack([Q, Q[:1]])]).set_stroke(color, stroke).set_fill(opacity=0)
             for Q in (O, I)]
    return VGroup(fill, *edges)


def annulus(plane, r1, r2, color=YELLOW, opacity=0.2, center=(0.0, 0.0), stroke=2.5, n=180):
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    ring = lambda r: np.column_stack([center[0] + r * np.cos(th), center[1] + r * np.sin(th)])   # noqa: E731
    return ring_region(plane, ring(r2), ring(r1), color, opacity, stroke)


def _needle_pts(angle, radius):
    """指針（細長菱形）在原點、指向 angle 的頂點。"""
    u = np.array([np.cos(angle), np.sin(angle), 0.0])
    w = np.array([-u[1], u[0], 0.0])
    return np.array([u * radius, w * radius * 0.16, -u * radius * 0.55, -w * radius * 0.16, u * radius])


class Compass(VGroup):
    """沿閉曲線走的指南針（定義 5.9）：指針＝向量場方向，累加的轉角 ΔΘ / 2π 就是指標。"""

    def __init__(self, plane, pts, F, radius=0.2, tracker=None, ring_color=WHITE, needle_color=YELLOW, trail_color=YELLOW, **kwargs):
        super().__init__(**kwargs)
        P = DC.thin(np.vstack([_closed_open(pts), np.asarray(pts, float)[:1]]), 360)
        self.plane, self.P = plane, P
        V = np.array([F(p) for p in P], float)
        th = np.unwrap(np.arctan2(V[:, 1], V[:, 0]))
        self.angles = th - th[0]                                      # 累加角度（數學座標）
        dirs = np.array([plane._screen_dir(p, v) for p, v in zip(P, V)])
        self.screen = np.arctan2(dirs[:, 1], dirs[:, 0])              # 畫面上的方向
        self.scr_pts = np.array([plane.c2p(x, y) for x, y in P])
        self.tracker = tracker if tracker is not None else ValueTracker(0.0)
        self.radius = radius
        self.ring = Circle(radius=radius).set_stroke(ring_color, 2).set_fill(BLACK, 0.75)
        self.needle = VMobject().set_points_as_corners(_needle_pts(self.screen[0], radius)).set_fill(needle_color, 1).set_stroke(width=0)
        self.trail = VMobject().set_points_as_corners(self.scr_pts[:2]).set_stroke(trail_color, 3)
        self.add(self.trail, self.ring, self.needle)
        self.add_updater(lambda m: m._sync())
        self._sync()

    def _k(self):
        return int(round(np.clip(self.tracker.get_value(), 0, 1) * (len(self.P) - 1)))

    def _sync(self):
        k = self._k()
        c = self.scr_pts[k]
        self.ring.move_to(c)
        self.needle.set_points_as_corners(_needle_pts(self.screen[k], self.radius) + c)
        self.trail.set_points_as_corners(self.scr_pts[:max(k, 1) + 1])

    def delta(self):
        return float(self.angles[self._k()])

    def turns(self):
        return self.delta() / (2 * np.pi)

    def readout(self, font_size=30, color=YELLOW, num_decimal_places=2):
        d = DecimalNumber(0.0, num_decimal_places=num_decimal_places, include_sign=True, font_size=font_size).set_color(color)
        d.add_updater(lambda m: m.set_value(self.turns()))
        return d

    def dial(self, center, radius=0.75, ring_color=WHITE, needle_color=YELLOW):
        """固定在畫面上的大指南針（和小的同步）：VGroup(圓, 四個刻度, 指針)。"""
        c = np.array([center[0], center[1], 0.0])
        ring = Circle(radius=radius).move_to(c).set_stroke(ring_color, 2.5)
        ticks = VGroup(*[Line(c + radius * 0.88 * d, c + radius * d).set_stroke(GREY_B, 2) for d in (RIGHT, UP, LEFT, DOWN)])
        needle = VMobject().set_points_as_corners(_needle_pts(self.screen[0], radius * 0.92) + c).set_fill(needle_color, 1).set_stroke(width=0)
        needle.add_updater(lambda m: m.set_points_as_corners(_needle_pts(self.screen[self._k()], radius * 0.92) + c))
        return VGroup(ring, ticks, needle)


class ErrorPlot(TimeSeries):
    """誤差的時間圖：縱軸 ±y_max，刻度用 sci_tex（小到 10⁻⁶ 也能看）。"""

    def __init__(self, t_max=100.0, y_max=None, data=None, width=4.6, height=2.0, t_step=None, label="e", font_size=16, **kwargs):
        if y_max is None:
            y_max = nice_max(float(np.abs(np.asarray(data[1], float)).max()))
        self.y_max = y_max
        t_step = t_step or t_max / 5
        super().__init__(t_max=t_max, x_range=(-y_max, y_max), width=width, height=height, t_step=t_step, x_step=y_max / 2,
                         label=label, font_size=font_size, **kwargs)
        self.remove(self.axis_labels)
        lt = Tex("t", font_size=font_size + 4).next_to(self.axes.c2p(t_max, 0), RIGHT, 0.1)
        lx = Tex(label, font_size=font_size + 4).next_to(self.axes.c2p(0, y_max), UP, 0.08)
        self.axis_labels = VGroup(lt, lx).set_color(GREY_A)
        ticks = VGroup()
        for v in (y_max, y_max / 2, -y_max / 2, -y_max):
            ticks.add(Tex(sci_tex(v), font_size=font_size).next_to(self.axes.c2p(0, v), LEFT, 0.08))
        nums = self.axes.x_axis.add_numbers(excluding=[0], font_size=font_size, num_decimal_places=_decimals(t_step))
        self.tick_labels = VGroup(ticks, nums)
        self.add(self.axis_labels, ticks)

    def curve(self, ts, xs, color=YELLOW, width=2, clip="break", minmax=True):
        return super().curve(ts, xs, color, width, clip, minmax)

    def mark_max(self, ts, e, color=YELLOW, font_size=20, name=r"\max|e|"):
        """最大誤差的位置（點）＋標籤（框的右上方外側，不壓曲線）。"""
        ts, e = np.asarray(ts, float), np.asarray(e, float)
        keep = ts <= self.t_max + 1e-9
        k = int(np.argmax(np.abs(e[keep])))
        dot = Dot(self.c2p(ts[keep][k], e[keep][k]), radius=0.05).set_fill(color, 1).set_stroke(BLACK, 1)
        lab = Tex(name + "=" + sci_tex(float(abs(e[keep][k]))), font_size=font_size).set_color(color)
        lab.next_to(self.axes, UP, buff=0.06).align_to(self.axes, RIGHT)
        return VGroup(dot, lab)


def envelope(plot, ts, R, color=YELLOW, width=2.5, dashed=False):
    """時間圖上的 ±R(t)：VGroup(上, 下)。"""
    ts, R = np.asarray(ts, float), np.asarray(R, float) * np.ones_like(np.asarray(ts, float))
    keep = ts <= plot.t_max + 1e-9
    out = VGroup()
    for s in (1, -1):
        m = _broken_curve(plot.axes, ts[keep], s * R[keep], plot.x_range, color, width)
        if dashed:
            m = DashedVMobject(m, num_dashes=max(10, int(m.get_arc_length() / 0.14))).set_stroke(color, width)
        out.add(m)
    return out


def grow_curve(plot, ts, xs, tracker, color=YELLOW, width=2.5, dot=True, nmax=1500):
    """隨 tracker 長出來的曲線（可選曲線頭上的點）；只有 VMobject 的點在變，長時間圖也不慢。出範圍的值壓在邊界上（只用在畫得下的資料）。"""
    ts, xs = np.asarray(ts, float), np.asarray(xs, float)
    keep = ts <= plot.t_max + 1e-9
    ts, xs = ts[keep], xs[keep]
    N = len(ts) - 1
    tt, xx = minmax_thin(ts, xs, nmax)
    lo, hi = plot.x_range
    S = np.array([plot.c2p(t, x) for t, x in zip(tt, np.clip(xx, lo, hi))])

    def k_now():
        t = ts[int(round(np.clip(tracker.get_value(), 0, 1) * N))]
        return int(np.searchsorted(tt, t + 1e-12))

    curve = VMobject().set_points_as_corners(S[:2]).set_stroke(color, width)
    curve.add_updater(lambda m: m.set_points_as_corners(S[:max(k_now(), 2)]))
    out = VGroup(curve)
    if dot:
        d = Dot(S[0], radius=0.05).set_fill(color, 1).set_stroke(BLACK, 1)
        d.add_updater(lambda m: m.move_to(S[max(k_now() - 1, 0)]))
        out.add(d)
    return out


# ============================================================ 第 6 章：能量、曲面、吸引域
SURF_COLORS = ("#2B3A7E", "#2C7FB8", "#41B6A6", "#A6D96A", "#FEE08B", "#F46D43")


def _tr_k(tracker, n):
    """flow_dots 的公式：tracker 0→1 對應第 0…n 點。"""
    return int(round(float(np.clip(tracker.get_value(), 0, 1)) * n))


class Pendulum(VGroup):
    def __init__(self, pivot=(0.0, 1.5, 0.0), length=2.0, theta=0.0, X=None, tracker=None, rod_color=GREY_A, bob_color=YELLOW,
                 bob_radius=0.15, rod_width=4, ceiling=True, ref=True, **kwargs):
        super().__init__(**kwargs)
        self.pivot, self.length = np.array(pivot, dtype=float), float(length)
        self.ref = DashedLine(self.pivot, self.pivot + self.length * 1.1 * DOWN, dash_length=0.08).set_stroke(GREY_B, 1.5)
        self.ceiling = VGroup(Line(self.pivot + 0.45 * LEFT, self.pivot + 0.45 * RIGHT).set_stroke(GREY_B, 3))
        for dx in np.linspace(-0.4, 0.4, 7):
            q = self.pivot + dx * RIGHT
            self.ceiling.add(Line(q, q + 0.1 * UP + 0.1 * RIGHT).set_stroke(GREY_B, 1.5))
        self.rod = VMobject().set_stroke(rod_color, rod_width)
        self.bob = Dot(radius=bob_radius).set_fill(bob_color, 1).set_stroke(BLACK, 1)
        self.joint = Dot(self.pivot, radius=0.05).set_fill(WHITE, 1)
        if ref:
            self.add(self.ref)
        if ceiling:
            self.add(self.ceiling)
        self.add(self.rod, self.bob, self.joint)
        self.set_theta(theta)
        if X is not None:
            X = np.asarray(X, float)
            th = X if X.ndim == 1 else X[:, 0]
            n = len(th) - 1
            self.add_updater(lambda m: m.set_theta(th[_tr_k(tracker, n)]))

    def bob_point(self, theta):
        return self.pivot + self.length * np.array([np.sin(theta), -np.cos(theta), 0.0])

    def set_theta(self, theta):
        q = self.bob_point(float(theta))
        self.rod.set_points_as_corners([self.pivot, q])
        self.bob.move_to(q)
        return self


class SurfacePlot(VGroup):
    def __init__(self, F, xlim, ylim, n=(26, 26), view=None, zlim=None, size=(4.0, 4.0, 1.8), colors=SURF_COLORS, opacity=1.0,
                 stroke_color="#101014", stroke_width=0.5, shade=0.45, **kwargs):
        from combkit.draw.sym_draw import View3D

        super().__init__(**kwargs)
        self.F, self.size = F, np.array(size, dtype=float)
        self.xlim, self.ylim = tuple(map(float, xlim)), tuple(map(float, ylim))
        self.view = view if view is not None else View3D()
        nx, ny = (n, n) if np.isscalar(n) else n
        xs, ys = np.linspace(*self.xlim, nx + 1), np.linspace(*self.ylim, ny + 1)
        X, Y = np.meshgrid(xs, ys)
        with np.errstate(divide="ignore", invalid="ignore"):
            Z = np.asarray(F(X, Y), dtype=float) * np.ones_like(X)
        finite = Z[np.isfinite(Z)]
        self.zlim = tuple(map(float, zlim)) if zlim is not None else (float(finite.min()), float(finite.max()))
        Z = np.clip(np.nan_to_num(Z, nan=self.zlim[1], posinf=self.zlim[1], neginf=self.zlim[0]), *self.zlim)
        self.P3 = self._p3(X.ravel(), Y.ravel(), Z.ravel())
        idx = np.arange((nx + 1) * (ny + 1)).reshape(ny + 1, nx + 1)
        self.quads = np.column_stack([idx[:-1, :-1].ravel(), idx[:-1, 1:].ravel(), idx[1:, 1:].ravel(), idx[1:, :-1].ravel()])
        Pq = self.P3[self.quads]
        nrm = np.cross(Pq[:, 2] - Pq[:, 0], Pq[:, 3] - Pq[:, 1])
        nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-12)
        lit = np.abs(nrm @ np.array([-0.45, -0.35, 0.82]))
        zmid = (Pq[:, :, 2].mean(axis=1) / self.size[2] + 0.5).clip(0, 1)
        rgbs = np.array([color_to_rgb(c) for c in colors])
        pos = zmid * (len(rgbs) - 1)
        i0 = np.minimum(pos.astype(int), len(rgbs) - 2)
        fr = (pos - i0)[:, None]
        col = (rgbs[i0] * (1 - fr) + rgbs[i0 + 1] * fr) * ((1 - shade) + shade * lit[:, None])
        self.cells = [VMobject().set_fill(rgb_to_color(rgb), opacity).set_stroke(stroke_color, stroke_width) for rgb in col.clip(0, 1)]
        self.add(*self.cells)
        self._attached = []          # (mobject, (N,3) 內部 3D 座標)
        self._balls = []
        self._reproject()

    def _p3(self, x, y, z):
        (x0, x1), (y0, y1), (z0, z1) = self.xlim, self.ylim, self.zlim
        return np.column_stack([(np.asarray(x) - (x0 + x1) / 2) / (x1 - x0) * self.size[0], (np.asarray(y) - (y0 + y1) / 2) / (y1 - y0) * self.size[1],
                                (np.asarray(z) - (z0 + z1) / 2) / (z1 - z0) * self.size[2]])

    def _screen(self, P):
        v = self.view
        Q = P @ v.matrix().T
        S = v.center + v.scale * np.column_stack([Q[:, 0], Q[:, 1], np.zeros(len(Q))])
        return S, Q[:, 2]

    def _reproject(self):
        S, D = self._screen(self.P3)
        order = np.argsort(D[self.quads].mean(axis=1))
        C4 = S[self.quads[order]]                                           # (m, 4, 3)
        a, b, c, d = C4[:, 0], C4[:, 1], C4[:, 2], C4[:, 3]
        pts = np.stack([a, (a + b) / 2, b, (b + c) / 2, c, (c + d) / 2, d, (d + a) / 2, a], axis=1)
        new = []
        for k, q in enumerate(order):
            m = self.cells[q]
            m.set_points(pts[k])
            new.append(m)
        self.submobjects = new
        self.note_changed_family(only_changed_order=True)
        for mob, P in self._attached:
            mob.set_points_as_corners(self._screen(P)[0])
        for b_, func in self._balls:
            b_.move_to(self.point(*func()))
        return self

    def set_view(self, theta=None, phi=None):
        if theta is not None:
            self.view.theta = float(theta)
        if phi is not None:
            self.view.phi = float(phi)
        return self._reproject()

    def spin(self, theta_tracker, phi_tracker=None):
        self.add_updater(lambda m: m.set_view(theta_tracker.get_value(), None if phi_tracker is None else phi_tracker.get_value()))
        return self

    def z_of(self, x, y):
        return np.clip(np.asarray(self.F(x, y), dtype=float), *self.zlim)

    def point(self, x, y, z=None):
        z = self.z_of(x, y) if z is None else z
        return self._screen(self._p3([x], [y], [float(z)]))[0][0]

    def curve(self, pts, color=YELLOW, width=3):
        pts = np.asarray(pts, float)
        z = pts[:, 2] if pts.shape[1] == 3 else self.z_of(pts[:, 0], pts[:, 1])
        P = self._p3(pts[:, 0], pts[:, 1], z)
        m = VMobject().set_stroke(color, width).set_fill(opacity=0)
        m.set_points_as_corners(self._screen(P)[0])
        self._attached.append((m, P))
        return m

    def floor(self, levels, color=GREY_B, width=1.5):
        import contourpy

        X, Y = np.meshgrid(np.linspace(*self.xlim, 121), np.linspace(*self.ylim, 121))
        with np.errstate(divide="ignore", invalid="ignore"):
            Z = np.asarray(self.F(X, Y), dtype=float) * np.ones_like(X)
        gen = contourpy.contour_generator(X, Y, np.ma.masked_invalid(Z))
        out = VGroup()
        for lev in levels:
            for L in gen.lines(float(lev)):
                L = np.asarray(L)
                out.add(self.curve(np.column_stack([L[:, 0], L[:, 1], np.full(len(L), self.zlim[0])]), color, width))
        return out

    def box_axes(self, labels=("x", "y", "z"), font_size=24, color=GREY_B):
        (x0, x1), (y0, y1), (z0, z1) = self.xlim, self.ylim, self.zlim
        out = VGroup()
        ends = [((x0, y0, z0), (x1, y0, z0)), ((x1, y0, z0), (x1, y1, z0)), ((x0, y0, z0), (x0, y0, z1))]
        cen = self.view.center
        for k, ((a, b), lab) in enumerate(zip(ends, labels)):
            out.add(self.curve(np.array([a, b], float), color, 1.5))
            q = np.array(b, float) if k == 2 else (np.array(a, float) + np.array(b, float)) / 2
            s = self._screen(self._p3([q[0]], [q[1]], [q[2]]))[0][0]
            off = (s - cen) / max(float(np.linalg.norm(s - cen)), 1e-9)
            out.add(Tex(lab, font_size=font_size).set_color(color).move_to(s + 0.3 * off))
        return out


def surface_ball(surf, x=None, y=None, X=None, tracker=None, radius=0.1, color=YELLOW):
    if X is not None:
        X = np.asarray(X, float)
        n = len(X) - 1

        def now():
            return tuple(X[_tr_k(tracker, n)][:2])
    else:
        def now():
            return (x, y)
    d = Dot(surf.point(*now()), radius=radius).set_fill(color, 1).set_stroke(BLACK, 1.5)
    d.add_updater(lambda m: m.move_to(surf.point(*now())))
    surf._balls.append((d, now))
    return d


def level_set(plane, F, c, color=WHITE, width=2.5, n=301, dashed=False):
    g = contour(plane, F, [c], color=color, width=width, n=n)[0]
    if dashed:
        out = VGroup(*[DashedVMobject(m, num_dashes=max(8, int(m.get_arc_length() / 0.12))) for m in g])
        out.level = c
        return out
    return g


def region(plane, pts, color=YELLOW, opacity=0.2, stroke=2.5):
    Q = DC.thin(_closed_open(pts), 900)
    return VMobject().set_points_as_corners([plane.c2p(x, y) for x, y in np.vstack([Q, Q[:1]])]).set_fill(color, opacity).set_stroke(color, stroke)


def basin_stripes(plane, xs, ys, L, colors=None, opacity=0.35, labels=None):
    import contourpy

    xs, ys, L = np.asarray(xs, float), np.asarray(ys, float), np.asarray(L)
    labs = sorted(int(v) for v in np.unique(L) if v > -1000) if labels is None else list(labels)     # −1000、−1001：未收斂、逃逸
    colors = colors or ORBIT_COLORS
    dx, dy = xs[1] - xs[0], ys[1] - ys[0]
    Xp, Yp = np.meshgrid(np.r_[xs[0] - dx, xs, xs[-1] + dx], np.r_[ys[0] - dy, ys, ys[-1] + dy])
    (x0, x1), (y0, y1) = plane.box
    out = VGroup()
    out.regions = {}
    for i, lab in enumerate(labs):
        M = np.zeros_like(Xp)
        M[1:-1, 1:-1] = (L == lab).astype(float)
        g = VGroup()
        for loop in contourpy.contour_generator(Xp, Yp, M).lines(0.5):
            loop = np.asarray(loop)
            if len(loop) < 6:
                continue
            loop = DC.thin(np.column_stack([loop[:, 0].clip(x0, x1), loop[:, 1].clip(y0, y1)]), 700)
            g.add(VMobject().set_points_as_corners([plane.c2p(x, y) for x, y in loop]).set_fill(colors[i % len(colors)], opacity).set_stroke(width=0))
        out.regions[lab] = g
        out.add(g)
    return out


def epsilon_delta(plane, p, eps, delta, eps_color=UNSTABLE_COLOR, delta_color=STABLE_COLOR, font_size=26):
    th = np.linspace(0, 2 * np.pi, 121)

    def ring(r, col):
        return VMobject().set_points_as_corners([plane.c2p(p[0] + r * np.cos(t), p[1] + r * np.sin(t)) for t in th]).set_stroke(col, 2.5).set_fill(opacity=0)
    a, b = ring(eps, eps_color), ring(delta, delta_color)
    la = Tex(r"\varepsilon", font_size=font_size).set_color(eps_color).next_to(plane.c2p(p[0] + eps * 0.71, p[1] + eps * 0.71), UR, buff=0.04)
    lb = Tex(r"\delta", font_size=font_size).set_color(delta_color).next_to(plane.c2p(p[0] + delta * 0.71, p[1] + delta * 0.71), UR, buff=0.04)
    out = VGroup(a, b, la, lb)
    out.eps_circle, out.delta_circle = a, b
    return out


class AreaPatch(VMobject):
    def __init__(self, plane, P, tracker, color=YELLOW, opacity=0.4, stroke=2, **kwargs):
        super().__init__(**kwargs)
        self.P, self.tracker, self.plane = np.asarray(P, float), tracker, plane
        self.set_fill(color, opacity).set_stroke(color, stroke)
        self._sync()
        self.add_updater(lambda m: m._sync())

    def _now(self):
        return self.P[_tr_k(self.tracker, len(self.P) - 1)]

    def _sync(self):
        Q = self._now()
        self.set_points_as_corners([self.plane.c2p(x, y) for x, y in np.vstack([Q, Q[:1]])])

    def area(self):
        Q = self._now()
        return 0.5 * abs(float(np.sum(Q[:, 0] * np.roll(Q[:, 1], -1) - np.roll(Q[:, 0], -1) * Q[:, 1])))


class Readout(VGroup):
    def __init__(self, func, label="H=", num_decimal_places=3, font_size=30, color=YELLOW, include_sign=True, **kwargs):
        super().__init__(**kwargs)
        self.label = Tex(label, font_size=font_size)
        self.number = DecimalNumber(func(), num_decimal_places=num_decimal_places, include_sign=include_sign, font_size=font_size).set_color(color)
        self.number.next_to(self.label, RIGHT, buff=0.12)
        self.add(self.label, self.number)
        self.number.add_updater(lambda m: m.set_value(func()))


def track_value(X, F, tracker):
    X = np.asarray(X, float)
    n = len(X) - 1
    return lambda: float(F(*X[_tr_k(tracker, n)]))


# ====================================================================== 第 7 章：分岔（數學在 ds_bifur；用法範例 codes\scenes\l0700_draw_test.py）
FISH_COLORS = ("#F0AC5F", "#FFD166", "#F2766B", "#C59DF0")
RULER_COLOR = "#D9B26F"


def _affine(plane):
    """plane.c2p 的向量化版本（座標軸是線性的）：回傳 (X, Y) -> (…, 3) 畫面點。"""
    o = np.array(plane.c2p(0, 0), float)
    a = np.array(plane.c2p(1, 0), float) - o
    b = np.array(plane.c2p(0, 1), float) - o
    return lambda X, Y: o + np.multiply.outer(np.asarray(X, float), a) + np.multiply.outer(np.asarray(Y, float), b)


def _raw_polylines(runs):
    """許多條折線 -> VMobject 的點陣列（ManimGL 的子路徑格式：折線之間插一個「控制點壓在上一個端點上」）。"""
    parts = []
    for i, r in enumerate(runs):
        q = np.empty((2 * len(r) - 1, 3))
        q[0::2] = r
        q[1::2] = 0.5 * (r[:-1] + r[1:])
        parts.append(q)
        if i < len(runs) - 1:
            parts.append(r[-1:])
    return np.vstack(parts)


def _raw_segments(A, B):
    """K 條獨立的直線段 -> 點陣列（完全向量化；一支箭頭＝3 段，所以 117 支箭頭只要一次 set_points）。"""
    K = len(A)
    q = np.empty((4 * K - 1, 3))
    q[0::4] = A
    q[1::4] = 0.5 * (A + B)
    q[2::4] = B
    q[3::4] = B[:-1]
    return q


def _set_raw(m, q, opacity):
    if q is None or len(q) < 3:
        m.set_points(np.zeros((3, 3)))
        m.set_stroke(opacity=0)
        return m
    m.set_points(q)
    m.set_stroke(opacity=opacity)
    return m


def _mask_runs(P, ok):
    """畫面點 P 裡 ok 為真的連續段 -> list[(N,3)]（長度 ≥ 2）。"""
    idx = np.flatnonzero(np.diff(np.concatenate(([0], ok.astype(np.int8), [0]))))
    return [P[a:b] for a, b in zip(idx[0::2], idx[1::2]) if b - a >= 2]


def _arrow_segs(c, u, L, head=0.09):
    """中心 c、單位方向 u（都是 (N,3)）、長度 L 的箭頭 -> (A, B)：每支 3 段（桿＋兩片翼）。"""
    c, u = np.asarray(c, float), np.asarray(u, float)
    L = np.asarray(L, float).reshape(-1, 1)
    tip, tail = c + 0.5 * L * u, c - 0.5 * L * u
    n = np.column_stack([-u[:, 1], u[:, 0], 0 * u[:, 0]])
    w = np.minimum(head, 0.6 * L)
    a = tip - w * (0.9 * u + 0.45 * n)
    b = tip - w * (0.9 * u - 0.45 * n)
    return np.vstack([tail, a, b]), np.vstack([tip, tip, tip])


def _dash_runs(P, on=0.11, off=0.08):
    """畫面折線 P -> (每一小段的起點, 終點, 在 P 上的索引)：虛線的每一小段是一條直線段。"""
    d = np.linalg.norm(np.diff(P, axis=0), axis=1)
    s = np.concatenate(([0.0], np.cumsum(d)))
    if s[-1] <= 0:
        return np.zeros((0, 3)), np.zeros((0, 3)), np.zeros(0, int)
    n = max(1, int(s[-1] / (on + off)))
    per = s[-1] / n
    a = np.arange(n) * per + 0.5 * off * per / (on + off)
    b = a + on * per / (on + off)
    pa = np.column_stack([np.interp(a, s, P[:, k]) for k in range(3)])
    pb = np.column_stack([np.interp(b, s, P[:, k]) for k in range(3)])
    return pa, pb, np.searchsorted(s, a).clip(0, len(P) - 1)


class LiveMarks(VGroup):
    """隨參數移動、出現、消失的平衡點記號。func() -> [((x, y), kind), …]；kind 開頭 stable 實心、unstable 空心、saddle／semistable 半填。
    owner 要有 c2p（PhasePlane、PhaseLine、CircleFlow…）。n 是同時最多幾個記號。淡出前 clear_updaters。"""

    def __init__(self, owner, func, n=3, radius=0.09, **kwargs):
        super().__init__(**kwargs)
        self.owner, self.func = owner, func
        self.slots = []
        p = owner.c2p(0, 0)
        for _ in range(n):
            gl = {k: PhasePlane.equilibrium(owner, (0, 0), k, radius=radius).move_to(p).set_opacity(0) for k in ("stable", "unstable", "saddle")}
            self.slots.append(dict(gl=gl, on=None))
            self.add(*gl.values())
        self.add_updater(lambda m: m.refresh_marks())
        self.refresh_marks()

    def refresh_marks(self):
        items = list(self.func())
        assert len(items) <= len(self.slots), (len(items), len(self.slots))
        for k, s in enumerate(self.slots):
            if k < len(items):
                p, kind = items[k]
                key = "stable" if kind.startswith("stable") else "unstable" if kind.startswith("unstable") else "saddle"
            else:
                p, key = None, None
            if key != s["on"]:
                if s["on"] is not None:
                    s["gl"][s["on"]].set_opacity(0)
                if key is not None:
                    s["gl"][key].set_opacity(1)
                s["on"] = key
            if key is not None:
                s["gl"][key].move_to(self.owner.c2p(*p))
        return self


class BifurcationDiagram(PhasePlane):
    """分岔圖（PhasePlane 的子類別，所以 .c2p、.orbit、.line_through、.equilibrium 都能用）。橫軸是參數。"""

    def __init__(self, mu_range=(-1, 1), x_range=(-1.5, 1.5), width=5.0, height=4.0, step=(0.5, 0.5), labels=(r"\mu", "x"), numbers=True, font_size=16, **kwargs):
        super().__init__(mu_range, x_range, width=width, height=height, step=step, numbers=numbers, labels=labels, font_size=font_size, **kwargs)

    def curve(self, pts, stable=True, color=None, width=3.5, tracker=None, direction=1):
        """(μ, x) 點列 -> 一條 VMobject：穩定實線、不穩定虛線。給 tracker 就隨 tracker 畫出來（direction = 1：μ ≤ 走過的最大值才顯示；−1：μ ≥ 走過的最小值），
        tracker 往回走時已畫的部分不會消失。**先放好分岔圖再呼叫**；點列超出軸的範圍會被截掉。"""
        pts = np.asarray(pts, float)
        (x0, x1), (y0, y1) = self.box
        keep = (pts[:, 0] >= x0 - 1e-9) & (pts[:, 0] <= x1 + 1e-9) & (pts[:, 1] >= y0 - 1e-9) & (pts[:, 1] <= y1 + 1e-9)
        pts = pts[keep]
        P = _affine(self)(pts[:, 0], pts[:, 1])
        m = VMobject().set_stroke(color or (STABLE_COLOR if stable else UNSTABLE_COLOR), width)
        if len(P) < 2:
            return _set_raw(m, None, 1.0)
        mu = pts[:, 0]
        if stable:
            def build(ok):
                runs = _mask_runs(P, ok)
                return _raw_polylines(runs) if runs else None
        else:
            A, B, idx = _dash_runs(P)

            def build(ok):
                k = ok[idx]
                return _raw_segments(A[k], B[k]) if k.any() else None
        if tracker is None:
            return _set_raw(m, build(np.ones(len(P), bool)), 1.0)
        high = [float(tracker.get_value())]

        def upd(mob):
            v = float(tracker.get_value())
            high[0] = max(high[0], v) if direction > 0 else min(high[0], v)
            _set_raw(mob, build(mu <= high[0] + 1e-9 if direction > 0 else mu >= high[0] - 1e-9), 1.0)

        m.add_updater(upd)
        upd(m)
        return m

    def branch(self, fn, domain, stable=True, n=240, **kw):
        """fn(μ) -> x（向量化）在 domain 上的一支 -> VMobject（其餘參數同 .curve）。"""
        mu = np.linspace(domain[0], domain[1], n)
        return self.curve(np.column_stack([mu, np.broadcast_to(fn(mu), mu.shape)]), stable, **kw)

    def cursor(self, tracker, color=YELLOW, width=2):
        """跟著 tracker 的鉛直線。"""
        (_, _), (y0, y1) = self.box
        m = Line(self.c2p(0, y0), self.c2p(0, y1)).set_stroke(color, width, opacity=0.8)
        m.add_updater(lambda l: l.put_start_and_end_on(self.c2p(float(tracker.get_value()), y0), self.c2p(float(tracker.get_value()), y1)))
        return m

    def marks(self, eqs, tracker, n=3, radius=0.08):
        """eqs(μ) -> [(x, kind), …]（ds_bifur.sn_eqs 之類）：分岔圖上跟著游標走的記號 -> LiveMarks。"""
        return LiveMarks(self, lambda: [((float(tracker.get_value()), x), k) for x, k in eqs(float(tracker.get_value()))], n=n, radius=radius)

    def band(self, mu0, mu1, y0=None, y1=None, color=STABLE_COLOR, opacity=0.2):
        """一塊矩形（SNIC 的環用）。"""
        (_, _), (a, b) = self.box
        y0, y1 = a if y0 is None else y0, b if y1 is None else y1
        return Polygon(self.c2p(mu0, y0), self.c2p(mu1, y0), self.c2p(mu1, y1), self.c2p(mu0, y1)).set_stroke(width=0).set_fill(color, opacity)


class ParamSlider(VGroup):
    """一條參數軸＋游標＋讀數：.tracker（ValueTracker）驅動別的物件；.line（NumberLine）、.knob、.label、.number。
    tracker 可以共用（給現成的）。.to(v) 回傳動畫物件 self.tracker.animate.set_value(v)。"""

    def __init__(self, tracker=None, value_range=(-1, 1), width=4.0, label=r"\mu", step=0.5, value=None, num_decimal_places=2, font_size=22, color=YELLOW, **kwargs):
        super().__init__(**kwargs)
        v0 = value_range[0] if value is None else value
        self.tracker = ValueTracker(v0) if tracker is None else tracker
        self.line = NumberLine(x_range=(value_range[0], value_range[1], step), width=width, include_tip=False, tick_size=0.06, stroke_color=GREY_B)
        self.line.add_numbers(font_size=font_size - 6, num_decimal_places=_decimals(step), buff=0.14)
        self.knob = Triangle(start_angle=-PI / 2).set_fill(color, 1).set_stroke(width=0).set_height(0.16)
        self.label = Tex(label + "=", font_size=font_size + 2)
        self.number = DecimalNumber(self.tracker.get_value(), num_decimal_places=num_decimal_places, include_sign=True, font_size=font_size + 2).set_color(color)
        self.label.next_to(self.line, RIGHT, buff=0.3)
        self.number.next_to(self.label, RIGHT, buff=0.1)
        self.add(self.line, self.label, self.number, self.knob)
        self.knob.add_updater(lambda m: m.next_to(self.line.n2p(float(self.tracker.get_value())), UP, buff=0.02))
        self.number.add_updater(lambda m: m.set_value(float(self.tracker.get_value())))
        self.update()

    def to(self, v):
        return self.tracker.animate.set_value(v)


class MovingGraph(PhaseLine):
    """Program 07a：ẋ 對 x 的曲線隨 tracker 重畫，零點的實心空心記號、軸上的箭頭跟著動（PhaseLine 的子類別，.axes、.axis_labels、.c2p、.graph、.marks、.arrows 同名）。
    f(x, mu) 向量化；roots(mu) -> [(x, kind)]（ds_bifur.sn_eqs 之類），不給就用變號自動找；n 是取樣點數。
    零件都有 updater，放好位置後 add 整個 VGroup 即可，不要再分別 add。淡出前 clear_updaters。"""

    def __init__(self, f, tracker, x_range=(-2, 2), y_range=(-2, 2), width=5.0, height=3.0, step=(1, 1), roots=None, labels=("x", r"\dot x"), numbers=True,
                 font_size=20, color=YELLOW, n=300, n_marks=3, show_arrows=True, **kwargs):
        self.f2, self.tr = f, tracker
        self.show_arrows = show_arrows
        self.roots_f = roots
        self.xs = np.linspace(x_range[0], x_range[1], n)
        self.y_lim = y_range
        super().__init__(lambda r: f(r, float(tracker.get_value())), x_range, y_range, width=width, height=height, step=step, roots=[],
                         labels=labels, numbers=numbers, font_size=font_size, color=color, **kwargs)
        self.remove(self.arrows, self.marks, self.graph)
        self.graph = VMobject().set_stroke(color, 3)
        self.arrows = VMobject().set_stroke(WHITE, 3)
        self.marks = LiveMarks(self, lambda: [((x, 0.0), k) for x, k in self.current_roots()], n=n_marks)
        self.add(self.graph, self.arrows, self.marks)
        self.graph.add_updater(lambda m: self._redraw())
        self._redraw()

    def current_roots(self):
        mu = float(self.tr.get_value())
        if self.roots_f is not None:
            return list(self.roots_f(mu))
        ys = np.asarray(self.f2(self.xs, mu), float)
        k = np.flatnonzero(ys[:-1] * ys[1:] < 0)
        return [(float(self.xs[i] - ys[i] * (self.xs[i + 1] - self.xs[i]) / (ys[i + 1] - ys[i])), "stable" if ys[i] > 0 else "unstable") for i in k]

    def _redraw(self):
        mu = float(self.tr.get_value())
        ys = np.asarray(self.f2(self.xs, mu), float)
        P = _affine(self)(self.xs, ys)
        runs = _mask_runs(P, (ys >= self.y_lim[0]) & (ys <= self.y_lim[1]))
        _set_raw(self.graph, _raw_polylines(runs) if runs else None, 1.0)
        if not self.show_arrows:
            _set_raw(self.arrows, None, 1.0)
            return
        x0, x1 = self.xs[0], self.xs[-1]
        rts = [x for x, _ in self.current_roots() if x0 < x < x1]
        ends = [x0] + sorted(rts) + [x1]
        mids = 0.5 * (np.array(ends[:-1]) + np.array(ends[1:]))
        sg = np.sign(np.asarray(self.f2(mids, mu), float))
        ok = sg != 0
        c = _affine(self)(mids[ok], 0 * mids[ok])
        u = np.zeros((int(ok.sum()), 3))
        u[:, 0] = sg[ok]
        if len(c):
            A, B = _arrow_segs(c, u, np.full(len(c), 0.34), head=0.13)
            _set_raw(self.arrows, _raw_segments(A, B), 1.0)
        else:
            _set_raw(self.arrows, None, 1.0)


class LiveField(VMobject):
    """隨 tracker 變的向量場：整個場只有一條 VMobject（每支箭頭 3 段直線），每格只重算點陣列，不建 Arrow 物件。
    f(X, Y, mu) -> (U, V) 向量化；nx×ny 支（13×9＝117 支，成本見 notes\\plan_ch07.md §7）。箭頭長度隨 |f| 飽和（|f| ≥ ref 時全長），f≈0 的地方自然變短，
    不用逐支改透明度。先放好 plane 再呼叫。"""

    def __init__(self, plane, f, tracker, nx=13, ny=9, length=0.7, color=FIELD_COLOR, width=1.6, opacity=0.75, ref=0.3, **kwargs):
        super().__init__(**kwargs)
        self.plane, self.f, self.tracker, self.op, self.ref = plane, f, tracker, opacity, ref
        (x0, x1), (y0, y1) = plane.box
        xs = x0 + (np.arange(nx) + 0.5) * (x1 - x0) / nx
        ys = y0 + (np.arange(ny) + 0.5) * (y1 - y0) / ny
        self.X, self.Y = [a.ravel() for a in np.meshgrid(xs, ys)]
        aff = _affine(plane)
        o = aff(0.0, 0.0)
        self.ex, self.ey = aff(1.0, 0.0) - o, aff(0.0, 1.0) - o
        self.C = aff(self.X, self.Y)
        cell = min(np.linalg.norm(self.ex) * (x1 - x0) / nx, np.linalg.norm(self.ey) * (y1 - y0) / ny)
        self.L = length * cell
        self.set_stroke(color, width, opacity=opacity)
        self.add_updater(lambda m: m.refresh_field())
        self.refresh_field()

    def refresh_field(self):
        U, V = self.f(self.X, self.Y, float(self.tracker.get_value()))
        U, V = np.broadcast_to(U, self.X.shape), np.broadcast_to(V, self.X.shape)
        D = np.multiply.outer(U, self.ex) + np.multiply.outer(V, self.ey)
        N = np.linalg.norm(D, axis=1)
        M = np.hypot(U, V)
        k = N > 1e-12
        s = np.minimum(1.0, np.sqrt(M[k] / self.ref))
        A, B = _arrow_segs(self.C[k], D[k] / N[k, None], self.L * s, head=0.1)
        _set_raw(self, _raw_segments(A, B), self.op)
        return self


class FlowStreaks(VMobject):
    """在隨 tracker 變的向量場裡流動的短線（給相圖「活」的感覺；只有一條 VMobject，n ≤ 80）。f 同 LiveField；每條短線活 life 秒後在框內隨機重生。
    這是畫面效果，**不是**軌跡：要算數的軌跡一律先用 safe_orbit 算好。"""

    def __init__(self, plane, f, tracker, n=60, speed=1.0, tail=0.25, life=(1.5, 3.5), seed=7, color=WHITE, width=2.2, opacity=0.8, **kwargs):
        super().__init__(**kwargs)
        self.plane, self.f, self.tracker, self.speed, self.tail, self.life, self.op = plane, f, tracker, speed, tail, life, opacity
        self.rng = np.random.default_rng(seed)
        (self.x0, self.x1), (self.y0, self.y1) = plane.box
        self.P = np.column_stack([self.rng.uniform(self.x0, self.x1, n), self.rng.uniform(self.y0, self.y1, n)])
        self.T = self.rng.uniform(*life, n)
        self.set_stroke(color, width, opacity=opacity)
        self.add_updater(lambda m, dt: m.advance(dt))
        self.advance(0.0)

    def advance(self, dt):
        mu = float(self.tracker.get_value())
        U, V = self.f(self.P[:, 0], self.P[:, 1], mu)
        U, V = np.broadcast_to(U, self.T.shape), np.broadcast_to(V, self.T.shape)
        Q = self.P - self.tail * np.column_stack([U, V]) / np.maximum(1.0, np.hypot(U, V))[:, None]
        self.P = self.P + dt * self.speed * np.column_stack([U, V])
        self.T = self.T - dt
        out = (self.P[:, 0] < self.x0) | (self.P[:, 0] > self.x1) | (self.P[:, 1] < self.y0) | (self.P[:, 1] > self.y1) | (self.T < 0)
        n = int(out.sum())
        if n:
            self.P[out, 0] = self.rng.uniform(self.x0, self.x1, n)
            self.P[out, 1] = self.rng.uniform(self.y0, self.y1, n)
            self.T[out] = self.rng.uniform(*self.life, n)
            Q[out] = self.P[out]
        aff = _affine(self.plane)
        _set_raw(self, _raw_segments(aff(Q[:, 0], Q[:, 1]), aff(self.P[:, 0], self.P[:, 1])), self.op)
        return self


def live_curve(plane, func, color=YELLOW, width=3):
    """func() -> (N,2) 數學座標點列或 None（隱形），每格重畫的曲線（隨 μ 變的環）。"""
    m = VMobject().set_stroke(color, width)

    def upd(mob):
        pts = func()
        if pts is None or len(pts) < 2:
            return _set_raw(mob, None, 1.0)
        pts = np.asarray(pts, float)
        (x0, x1), (y0, y1) = plane.box
        ok = (pts[:, 0] >= x0) & (pts[:, 0] <= x1) & (pts[:, 1] >= y0) & (pts[:, 1] <= y1)
        runs = _mask_runs(_affine(plane)(pts[:, 0], pts[:, 1]), ok)
        return _set_raw(mob, _raw_polylines(runs) if runs else None, 1.0)

    m.add_updater(upd)
    upd(m)
    return m


class EigenPlane(PhasePlane):
    """複數平面：.im_axis 是標亮的虛軸。.pair(func) 畫一對共軛特徵值（func() -> 上半的複數），Re < 0 藍、Re > 0 紅；回傳 VGroup(上, 下)，有 updater。"""

    def __init__(self, re_range=(-1, 1), im_range=(-2, 2), width=3.4, height=3.4, step=(0.5, 1), numbers=True, font_size=14, **kwargs):
        super().__init__(re_range, im_range, width=width, height=height, step=step, numbers=numbers, labels=(r"\mathrm{Re}", r"\mathrm{Im}"), font_size=font_size, **kwargs)
        self.im_axis = Line(self.c2p(0, im_range[0]), self.c2p(0, im_range[1])).set_stroke(YELLOW, 2.5, opacity=0.7)
        self.add(self.im_axis)

    def pair(self, func, radius=0.09):
        def mover(sign):
            def upd(m):
                z = complex(func())
                m.move_to(self.c2p(z.real, sign * z.imag))
                m.set_fill(STABLE_COLOR if z.real < 0 else UNSTABLE_COLOR, 1)
            return upd

        out = VGroup()
        for sg in (1, -1):
            d = Dot(self.c2p(0, 0), radius=radius).set_stroke(WHITE, 1.5)
            d.add_updater(mover(sg))
            out.add(d)
        out.update()
        return out


class GridWarp(VGroup):
    """一張格線依映射變形：phi(U, V) -> (X, Y)（向量化）；畫面位置＝(1 − t)(u, v) + t·phi(u, v)，t 是 tracker。超出 plane 框的部分不畫。
    .u_lines（u 為常數，藍）、.v_lines（v 為常數，綠），各是一條 VMobject。先放好 plane。ulim、vlim 是原來格線的範圍，nu、nv 條數。淡出前 clear_updaters。"""

    def __init__(self, plane, phi, tracker, ulim=(-1, 1), vlim=(-1, 1), nu=11, nv=11, n=60, colors=(STABLE_COLOR, CENTER_COLOR), width=1.6, **kwargs):
        super().__init__(**kwargs)
        self.plane, self.phi, self.tracker = plane, phi, tracker
        us, vs = np.linspace(ulim[0], ulim[1], nu), np.linspace(vlim[0], vlim[1], nv)
        ss, tt = np.linspace(ulim[0], ulim[1], n), np.linspace(vlim[0], vlim[1], n)
        self.grids = (np.meshgrid(us, tt, indexing="ij"), np.meshgrid(ss, vs, indexing="xy"))
        self.u_lines = VMobject().set_stroke(colors[0], width)
        self.v_lines = VMobject().set_stroke(colors[1], width)
        self.add(self.u_lines, self.v_lines)
        self.add_updater(lambda m: m.refresh_grid())
        self.refresh_grid()

    def _lines(self, G):
        t = float(self.tracker.get_value())
        U, V = G
        X, Y = self.phi(U, V)
        X, Y = (1 - t) * U + t * np.asarray(X, float), (1 - t) * V + t * np.asarray(Y, float)
        (x0, x1), (y0, y1) = self.plane.box
        ok = (X >= x0) & (X <= x1) & (Y >= y0) & (Y <= y1)
        aff = _affine(self.plane)
        runs = []
        for k in range(X.shape[0]):
            runs += _mask_runs(aff(X[k], Y[k]), ok[k])
        return _raw_polylines(runs) if runs else None

    def refresh_grid(self):
        _set_raw(self.u_lines, self._lines(self.grids[0]), 1.0)
        _set_raw(self.v_lines, self._lines(self.grids[1]), 1.0)
        return self


class CircleFlow(VGroup):
    """圓上的一維流。thdot(th, p) 向量化；p 是 tracker 的值（或固定數字）；thetas(p) -> [(θ, kind), …]（平衡點）。θ 由右方量起、逆時針為正。
    .circle、.arrows（切向箭頭，一條 VMobject，長度隨 |θ̇| 飽和）、.marks（LiveMarks）；.c2p(θ, r=1)；.dot(Theta, tr, radius=0.1, color=YELLOW) -> Dot 沿 (N,) 的 θ 走（flow_dots 同一條公式）。"""

    def __init__(self, thdot, tracker, center=ORIGIN, radius=1.6, thetas=None, n_arrows=24, max_len=0.4, ref=1.0, color=GREY_B, n_marks=2, **kwargs):
        super().__init__(**kwargs)
        self.thdot, self.tracker, self.center_pt, self.radius, self.ref, self.max_len = thdot, tracker, np.array(center, float), radius, ref, max_len
        self.circle = Circle(radius=radius).move_to(center).set_stroke(color, 2.5)
        self.arrows = VMobject().set_stroke(WHITE, 2.5)
        self.th = 2 * PI * (np.arange(n_arrows) + 0.5) / n_arrows
        self.add(self.circle, self.arrows)
        self.arrows.add_updater(lambda m: self._redraw())
        self._redraw()
        self.marks = LiveMarks(self, (lambda: [((t, 1.0), k) for t, k in thetas(self.value())]) if thetas else (lambda: []), n=n_marks)
        self.add(self.marks)

    def value(self):
        v = self.tracker
        return float(v.get_value()) if hasattr(v, "get_value") else float(v)

    def c2p(self, th, r=1.0):
        return self.center_pt + self.radius * r * np.array([math.cos(th), math.sin(th), 0.0])

    def _redraw(self):
        v = np.broadcast_to(np.asarray(self.thdot(self.th, self.value()), float), self.th.shape)
        k = np.abs(v) > 1e-6
        if not k.any():
            return _set_raw(self.arrows, None, 1.0)
        th, sg = self.th[k], np.sign(v[k])
        c = self.center_pt + self.radius * 1.14 * np.column_stack([np.cos(th), np.sin(th), 0 * th])
        u = np.column_stack([-np.sin(th) * sg, np.cos(th) * sg, 0 * th])
        A, B = _arrow_segs(c, u, self.max_len * np.minimum(1.0, np.sqrt(np.abs(v[k]) / self.ref)), head=0.1)
        return _set_raw(self.arrows, _raw_segments(A, B), 1.0)

    def dot(self, Theta, tracker, radius=0.1, color=YELLOW):
        Theta = np.asarray(Theta, float)
        n = len(Theta) - 1
        d = Dot(self.c2p(Theta[0]), radius=radius).set_fill(color, 1).set_stroke(WHITE, 1.5)
        d.add_updater(lambda m: m.move_to(self.c2p(Theta[_tr_k(tracker, n)])))
        return d


class HysteresisPath(VGroup):
    """點沿 ds_bifur.sweep 的 path (N,2) 走（tracker 0→1）：.trail 走過的線、.dot、.arrows（每個跳點一支箭頭，走到才出現）。一跳佔 jump_steps 格，看得清楚。
    回程再建一個（color 用 ORBIT_COLORS 另一色）。diagram 是 BifurcationDiagram（放好才建）；超出軸範圍的點會被夾在邊上。淡出前 clear_updaters。"""

    def __init__(self, diagram, path, tracker, color=YELLOW, width=3.5, radius=0.09, jump_steps=14, **kwargs):
        super().__init__(**kwargs)
        (x0, x1), (y0, y1) = diagram.box
        path = np.column_stack([np.clip(path[:, 0], x0, x1), np.clip(path[:, 1], y0, y1)])
        out, jumps = [path[0]], []
        for a, b in zip(path[:-1], path[1:]):
            if abs(a[0] - b[0]) < 1e-12 and abs(a[1] - b[1]) > 1e-12:                  # 跳的那一段，細分
                for s in np.linspace(0, 1, jump_steps + 1)[1:]:
                    out.append(a + s * (b - a))
                jumps.append((len(out) - 1, a, b))
            else:
                out.append(b)
        out = np.array(out)
        self.tracker = tracker
        self.P = _affine(diagram)(out[:, 0], out[:, 1])
        self.n = len(self.P) - 1
        self.trail = VMobject().set_stroke(color, width)
        self.dot = Dot(self.P[0], radius=radius).set_fill(color, 1).set_stroke(WHITE, 1.5)
        self.arrows = VGroup()
        self.jump_k = []
        for k1, a, b in jumps:
            self.arrows.add(Arrow(diagram.c2p(*a), diagram.c2p(*b), buff=0.08, thickness=3, max_tip_length_to_length_ratio=0.2).set_color(color).set_opacity(0))
            self.jump_k.append(k1)
        self.add(self.trail, self.arrows, self.dot)
        self.trail.add_updater(lambda m: self._advance())
        self._advance()

    def _advance(self):
        k = _tr_k(self.tracker, self.n)
        _set_raw(self.trail, _raw_polylines([self.P[:k + 1]]) if k >= 1 else None, 1.0)
        self.dot.move_to(self.P[k])
        for a, kj in zip(self.arrows, self.jump_k):
            a.set_opacity(1.0 if k >= kj else 0.0)


class BentRuler(VGroup):
    """壓直尺（乾草叉的故事）：中心線 y = a cos(πs/L)，a 是撓度（正＝往上）。給 tracker 就用 amp(值) -> a 更新（例：lambda m: 0.5*np.sqrt(max(m, 0.0))）；否則 .set_amp(a)。
    長度保持（兩端隨 a 往內收，一階近似）。.body、.ticks、.press（兩端的壓力箭頭）。"""

    def __init__(self, center=ORIGIN, length=4.0, tracker=None, amp=None, thickness=0.16, color=RULER_COLOR, n=48, n_ticks=20, press=True, **kwargs):
        super().__init__(**kwargs)
        self.c, self.L, self.th = np.array(center, float), length, thickness
        self.s = np.linspace(-length / 2, length / 2, n)
        self.ts = np.linspace(-length / 2, length / 2, n_ticks + 2)[1:-1]
        self.body = VMobject().set_fill(color, 1).set_stroke(WHITE, 1)
        self.ticks = VMobject().set_stroke("#3B3F55", 1.6)
        self.press = VGroup()
        self.add(self.body, self.ticks)
        if press:
            for sg in (1, -1):
                tip = self.c + sg * (length / 2 + 0.12) * RIGHT
                self.press.add(Arrow(tip + sg * 0.75 * RIGHT, tip, buff=0, thickness=4).set_color(UNSTABLE_COLOR))
            self.add(self.press)
        self.set_amp(0.0)
        if tracker is not None:
            self.add_updater(lambda m: m.set_amp(float(amp(float(tracker.get_value())))))

    def _center(self, s, a):
        k = PI * PI * a * a / (4 * self.L * self.L)        # 弧長保持的一階修正
        return s * (1.0 - k), a * np.cos(PI * s / self.L)

    def set_amp(self, a):
        x, y = self._center(self.s, a)
        dy = -a * PI / self.L * np.sin(PI * self.s / self.L)
        nn = np.hypot(1.0, dy)
        nx, ny = -dy / nn, 1.0 / nn
        h = self.th / 2
        up = np.column_stack([x + h * nx, y + h * ny, 0 * x])
        dn = np.column_stack([x - h * nx, y - h * ny, 0 * x])
        self.body.set_points_as_corners(self.c + np.vstack([up, dn[::-1], up[:1]]))
        x2, y2 = self._center(self.ts, a)
        d2 = -a * PI / self.L * np.sin(PI * self.ts / self.L)
        n2 = np.hypot(1.0, d2)
        P = np.column_stack([x2, y2, 0 * x2])
        N = np.column_stack([-d2 / n2, 1.0 / n2, 0 * x2])
        L_ = ((np.arange(len(x2)) % 5 == 4) * 0.05 + 0.04).reshape(-1, 1)
        _set_raw(self.ticks, _raw_segments(self.c + P + N * h, self.c + P + N * (h - L_)), 1.0)
        if len(self.press):
            xe = float(self._center(np.array([self.L / 2]), a)[0][0])
            for sg, ar in zip((1, -1), self.press):
                ar.move_to(self.c + sg * (xe + 0.12 + 0.375) * RIGHT)
        return self


def _fish_shape(color, length=0.34):
    body = Ellipse(width=length, height=length * 0.48).set_fill(color, 1).set_stroke(width=0)
    tail = Polygon(np.array([-length * 0.42, 0, 0]), np.array([-length * 0.72, length * 0.2, 0]), np.array([-length * 0.72, -length * 0.2, 0])).set_fill(color, 1).set_stroke(width=0)
    eye = Dot(np.array([length * 0.27, length * 0.05, 0]), radius=length * 0.045).set_fill(BLACK, 1)
    return VGroup(tail, body, eye)


class FishIcon(VGroup):
    """湖裡的魚（自己畫的）：func() -> 族群 x，顯示 round(n·x/x_max) 條（x > 0.0005 時至少 min_fish 條）。width×height 的橢圓湖（center 畫面座標）；魚自己游（updater，dt）。
    .lake、.fish（VGroup）。淡出前 clear_updaters。"""

    def __init__(self, func, center=ORIGIN, width=3.6, height=1.8, x_max=5.0, n=16, min_fish=1, seed=3, length=0.34, **kwargs):
        super().__init__(**kwargs)
        self.func, self.x_max, self.n_all, self.min_fish = func, x_max, n, min_fish
        c = np.array(center, float)
        self.lake = Ellipse(width=width, height=height).move_to(c).set_fill("#1F4E79", 0.55).set_stroke(STABLE_COLOR, 2)
        rng = np.random.default_rng(seed)
        self.fish = VGroup()
        self.c = c
        self.v = rng.uniform(0.15, 0.4, n) * rng.choice((-1.0, 1.0), n)
        self.Y = rng.uniform(-0.32, 0.32, n) * height
        self.lim = 0.42 * width * np.sqrt(1.0 - (2.0 * self.Y / height) ** 2)
        self.X = rng.uniform(-1.0, 1.0, n) * self.lim
        for k in range(n):
            f = _fish_shape(FISH_COLORS[k % len(FISH_COLORS)], length)
            if self.v[k] < 0:
                f.flip(UP)
            self.fish.add(f)
        self.shown = n
        self.add(self.lake, self.fish)
        self.add_updater(lambda m, dt: m.swim(dt))
        self.swim(0.0)

    def swim(self, dt):
        x = float(self.func())
        k = int(round(self.n_all * float(np.clip(x / self.x_max, 0, 1))))
        if x > 5e-4:                                    # sweep 的地板 1e-3：還留著幾條魚
            k = max(k, self.min_fish)
        for j, f in enumerate(self.fish):
            self.X[j] += self.v[j] * dt
            if abs(self.X[j]) > self.lim[j]:
                self.v[j] = -self.v[j]
                self.X[j] = math.copysign(self.lim[j], self.X[j])
                f.flip(UP)
            f.move_to(self.c + np.array([self.X[j], self.Y[j], 0.0]))
        if k != self.shown:
            for j, f in enumerate(self.fish):
                f.set_opacity(1.0 if j < k else 0.0)
            self.shown = k
        return self


# ---------------------------------------------------------------- 第 8 章：三維（全部用 View3D 投影，一個 updater 驅動）
def time_color(values, colors=ORBIT3D_COLORS, opacity=1.0):
    """values (N,) -> (N,4) 的 rgba：線性對應到 colors 的漸層（給 Curve3D 的 values）。"""
    v = np.asarray(values, float)
    lo, hi = float(v.min()), float(v.max())
    s = (v - lo) / max(hi - lo, 1e-12)
    rgbs = np.array([color_to_rgb(c) for c in colors])
    pos = s * (len(rgbs) - 1)
    i0 = np.minimum(pos.astype(int), len(rgbs) - 2)
    fr = (pos - i0)[:, None]
    return np.column_stack([rgbs[i0] * (1 - fr) + rgbs[i0 + 1] * fr, np.full(len(v), float(opacity))])


class Space3D(VGroup):
    """三維視窗：見檔頭 docstring。內部座標：資料 → 各軸縮放到 size、以框的中心為原點；再由 View3D 的矩陣投影。
    一個 updater（_tick）驅動全部子元件，每格只做一次矩陣乘法；子元件都註冊在 self.items，sync(moved) 自己決定要不要重算。"""

    def __init__(self, xlim=(-1, 1), ylim=(-1, 1), zlim=(-1, 1), size=(3.6, 3.6, 3.0), center=ORIGIN, theta=-50.0, phi=72.0, scale=1.0, labels=("x", "y", "z"), box=True,
                 ticks=None, font_size=22, color=GREY_B, width=1.5, box_opacity=0.25, axes=True, **kwargs):
        from combkit.draw.sym_draw import View3D

        super().__init__(**kwargs)
        self.lims = np.array([xlim, ylim, zlim], float)
        self.size = np.array(size, float)
        self.view = View3D(theta, phi, scale, center)
        self.rate = 0.0
        self.th_tr = self.ph_tr = None
        self.items = []
        self._M = self.view.matrix()
        self._key = (self.view.theta, self.view.phi)
        a = np.array([[-0.5, -0.5, -0.5], [0.5, -0.5, -0.5], [-0.5, -0.5, -0.5], [-0.5, 0.5, -0.5], [-0.5, -0.5, -0.5], [-0.5, -0.5, 0.5]]) * self.size
        self.axes3 = _Lines3D(self, a[0::2], a[1::2], color, width, 1.0 if axes else 0.0)
        self.box3 = None
        if box:
            s = np.array([[x, y, z] for x in (-0.5, 0.5) for y in (-0.5, 0.5) for z in (-0.5, 0.5)]) * self.size
            e = [(i, j) for i in range(8) for j in range(i + 1, 8) if bin(i ^ j).count("1") == 1 and i != 0]
            self.box3 = _Lines3D(self, s[[i for i, _ in e]], s[[j for _, j in e]], color, max(width - 0.5, 0.5), box_opacity)
        self.labels3 = VGroup()
        for k, name in enumerate(labels):
            if name:
                self.labels3.add(self.label(self._axis_end(k), name, font_size, color, raw=True))
        if ticks is not None:
            for k, vals in enumerate(ticks):
                for v in vals:
                    p = np.array([self.lims[0, 0], self.lims[1, 0], self.lims[2, 0]], float)
                    p[k] = v
                    q = self.to3(p[None])[0]
                    self.labels3.add(self.label(q, f"{v:g}", font_size - 6, color, raw=True, shift=-0.16 * self._out(q)))
        self.add_updater(self._tick)

    def _axis_end(self, k):
        e = -0.5 * self.size.copy()
        e[k] = 0.5 * self.size[k] + 0.3
        return e

    def _out(self, q):
        v = self._screen(q[None])[0] - self.view.center
        return v / max(float(np.linalg.norm(v)), 1e-9)

    # ---- 座標
    def to3(self, P):
        """(N,3) 資料 -> (N,3) 內部座標。"""
        P = np.asarray(P, float)
        return (P - self.lims.mean(axis=1)) / (self.lims[:, 1] - self.lims[:, 0]) * self.size

    def _screen(self, R):
        Q = R @ self._M.T
        S = np.empty_like(Q)
        S[..., 0] = self.view.center[0] + self.view.scale * Q[..., 0]
        S[..., 1] = self.view.center[1] + self.view.scale * Q[..., 1]
        S[..., 2] = 0.0
        return S

    def c2p(self, x, y, z):
        return self._screen(self.to3(np.array([[x, y, z]], float)))[0]

    def set_center(self, center):
        self.view.center = np.array(center, float)
        self._key = None
        return self

    # ---- 轉動
    def spin(self, rate=6.0):
        """每秒轉 rate 度（繞 z 軸）。pause、play 期間都會轉；spin(0) 停。"""
        self.rate = float(rate)
        return self

    def follow(self, theta_tracker=None, phi_tracker=None):
        self.th_tr, self.ph_tr = theta_tracker, phi_tracker
        return self

    def set_view(self, theta=None, phi=None):
        if theta is not None:
            self.view.theta = float(theta)
        if phi is not None:
            self.view.phi = float(phi)
        return self._tick(self, 0.0)

    def _tick(self, m, dt):
        if self.rate:
            self.view.theta += self.rate * dt
        if self.th_tr is not None:
            self.view.theta = float(self.th_tr.get_value())
        if self.ph_tr is not None:
            self.view.phi = float(self.ph_tr.get_value())
        key = (self.view.theta, self.view.phi)
        moved = key != self._key
        if moved:
            self._key = key
            self._M = self.view.matrix()
        for c in self.items:
            c.sync(moved)
        return self

    def attach(self, m):
        self.items.append(m)
        self.add(m)
        return m

    # ---- 便利元件
    def curve(self, pts, color=YELLOW, width=2.5, **kw):
        return Curve3D(self, pts, color, width, **kw)

    def dots(self, P, color=YELLOW, radius=0.03, **kw):
        return Dots3D(self, P, color, radius, **kw)

    def line(self, a, b, color=WHITE, width=2.5, opacity=1.0):
        return _Lines3D(self, self.to3([a]), self.to3([b]), color, width, opacity)

    def label(self, p, tex, font_size=22, color=WHITE, raw=False, shift=ORIGIN, fade=None):
        """Tex 跟著資料點 p 走（字本身不轉）。raw=True 時 p 已是內部座標。"""
        m = Tex(tex, font_size=font_size).set_color(color)
        return self.attach(_Follow3D(self, m, self.to3([p])[0] if not raw else np.array(p, float), shift, fade))

    def point(self, p, color=YELLOW, radius=0.07, fade=None):
        return self.attach(_Follow3D(self, Dot(ORIGIN, radius=radius).set_fill(color, 1).set_stroke(width=0), self.to3([p])[0], fade=fade))

    def mark(self, p, kind, radius=0.08, fade=None):
        """平衡點記號（kind 同 PhasePlane.equilibrium）。不做遮擋：永遠畫在曲線上面（要 mark 在 curve 之後建立）。"""
        return self.attach(_Follow3D(self, PhasePlane.equilibrium(_ORIGIN_OWNER, (0, 0), kind, radius=radius), self.to3([p])[0], fade=fade))

    def mover(self, X, tracker, color=YELLOW, radius=0.08):
        """沿 (N,3) 點列走的點；進度公式和 flow_dots 相同：第 round(tr·(N−1)) 點。"""
        return self.attach(_Mover3D(self, np.asarray(X, float), tracker, color, radius))


class _OriginOwner:
    def c2p(self, x, y):
        return ORIGIN


_ORIGIN_OWNER = _OriginOwner()


class _Raw3D(VMobject):
    """一條 VMobject 裝全部點：raw (M,3) 是內部座標的貝茲點陣列，sync 時整批投影。"""

    def __init__(self, space, raw, color, width, opacity=1.0, attach=True, fade=None, **kwargs):
        super().__init__(**kwargs)
        self.space, self.raw = space, np.asarray(raw, float)
        self.k = len(self.raw)
        self.fade_tr, self.base_opacity, self._fade_shown = fade, float(opacity), None
        self.set_stroke(color, width, opacity)
        self.set_fill(opacity=0)
        self.set_points(space._screen(self.raw))
        if attach:
            space.attach(self)

    def reproject(self):
        self.set_points(self.space._screen(self.raw[: self.k]))

    def _fade_now(self):
        return 1.0 if self.fade_tr is None else min(max(float(self.fade_tr.get_value()), 0.0), 1.0)

    def _apply_fade(self):
        f = self._fade_now()
        if f != self._fade_shown:
            self._fade_shown = f
            self.set_stroke(opacity=self.base_opacity * f)

    def sync(self, moved):
        if moved:
            self.reproject()
        self._apply_fade()


class _Lines3D(_Raw3D):
    def __init__(self, space, A, B, color=GREY_B, width=1.5, opacity=1.0):
        super().__init__(space, _raw_segments(np.asarray(A, float), np.asarray(B, float)) if len(A) > 1 else np.array([A[0], 0.5 * (np.asarray(A[0]) + np.asarray(B[0])), B[0]], float), color, width, opacity)


class _Follow3D(VGroup):
    """畫面上的小物件（字、點）跟著一個 3D 點。"""

    def __init__(self, space, mob, q, shift=ORIGIN, fade=None):
        super().__init__(mob)
        self.space, self.q, self.shift_by, self.fade_tr, self._fade_shown = space, np.array(q, float), np.array(shift, float), fade, None
        self.move_to(space._screen(self.q[None])[0] + self.shift_by)
        self.sync(False)

    def sync(self, moved):
        if moved:
            self.move_to(self.space._screen(self.q[None])[0] + self.shift_by)
        if self.fade_tr is not None:
            f = min(max(float(self.fade_tr.get_value()), 0.0), 1.0)
            if f != self._fade_shown:
                self._fade_shown = f
                self.set_opacity(f)


class _Mover3D(VGroup):
    def __init__(self, space, X, tracker, color, radius):
        super().__init__(Dot(ORIGIN, radius=radius).set_fill(color, 1).set_stroke(width=0))
        self.space, self.R, self.tr = space, space.to3(X), tracker
        self.sync(True)

    def sync(self, moved):
        k = int(round(float(self.tr.get_value()) * (len(self.R) - 1)))
        self.move_to(self.space._screen(self.R[min(max(k, 0), len(self.R) - 1)][None])[0])


class Curve3D(_Raw3D):
    """三維折線（全部點在同一條 VMobject）。見檔頭 docstring。"""

    def __init__(self, space, pts, color=YELLOW, width=2.5, tracker=None, values=None, colors=None, depth=0.0, opacity=1.0, nmax=6000, dot=None, fade=None, **kwargs):
        pts = np.asarray(pts, float)
        if len(pts) > nmax:                                # 超過上限就均勻抽樣（保留最後一點）
            idx = np.unique(np.linspace(0, len(pts) - 1, nmax).round().astype(int))
            pts, values = pts[idx], None if values is None else np.asarray(values, float)[idx]
        R = space.to3(pts)
        raw = np.empty((2 * len(R) - 1, 3))
        raw[0::2] = R
        raw[1::2] = 0.5 * (R[:-1] + R[1:])
        self.tr, self.depth, self.n = tracker, float(depth), len(R)
        self._rgba = None
        super().__init__(space, raw, color, width, opacity, attach=False, fade=fade, **kwargs)
        if values is not None:
            c = time_color(values, colors if colors is not None else ORBIT3D_COLORS, opacity)
            q = np.empty((len(raw), 4))
            q[0::2] = c
            q[1::2] = 0.5 * (c[:-1] + c[1:])
            self._rgba = q.astype(np.float32)
            with self.data.being_written() as data:
                data["stroke_rgba"] = self._rgba
        elif self.depth:
            self._rgba = np.array(self.data["stroke_rgba"], np.float32)
        self.head = None
        self._k_shown = None
        space.attach(self)
        if dot is not None and tracker is not None:
            self.head = space.mover(pts, tracker, dot, 0.07)
        self.sync(True)

    def _k_now(self):
        if self.tr is None:
            return self.n
        return max(2, 1 + int(round(min(max(float(self.tr.get_value()), 0.0), 1.0) * (self.n - 1))))

    def grow(self, value=1.0):
        """tracker 的動畫：self.play(curve.grow(), run_time=8, rate_func=linear)。"""
        return self.tr.animate.set_value(value)

    def sync(self, moved):
        k = self._k_now()
        f = self._fade_now()
        if not moved and k == self._k_shown and f == self._fade_shown:
            return
        self._k_shown = k
        m = 2 * k - 1
        Q = self.raw[:m] @ self.space._M.T
        S = self.space._screen(self.raw[:m])
        if self.get_num_points() != m:
            self.resize_points(m, resize_func=_keep_order)
        with self.data.being_written() as data:
            data["point"] = S
            if self._rgba is not None:
                data["stroke_rgba"] = self._rgba[:m]
                a = self._rgba[:m, 3] * f
                if self.depth:
                    rad = 0.5 * float(np.linalg.norm(self.space.size))
                    a = a * (1.0 - self.depth * (0.5 - 0.5 * Q[:, 2] / rad))
                data["stroke_rgba"][:, 3] = a
            elif f != self._fade_shown:
                data["stroke_rgba"][:, 3] = self.base_opacity * f
        self._fade_shown = f
        self.refresh_bounding_box()


class Dots3D(_Raw3D):
    """一團點（全部在同一條 VMobject；每點三條短線疊成一個小圓）。見檔頭 docstring。"""

    def __init__(self, space, P, color=YELLOW, radius=0.03, tracker=None, opacity=1.0, fade=None, **kwargs):
        P = np.asarray(P, float)
        self.space = space
        self.frames = (space.to3(P.reshape(-1, 3)).reshape(P.shape) if P.ndim == 3 else space.to3(P)[None]).astype(np.float32)
        self.tr, self.radius = tracker, float(radius)
        self.n = self.frames.shape[1]
        a = np.array([0.0, PI / 3, 2 * PI / 3])
        self.sticks = self.radius * np.column_stack([np.cos(a), np.sin(a), 0 * a])
        self._key = None
        super().__init__(space, self._raw_now(), color, 100.0 * self.radius * 1.6, opacity, attach=False, fade=fade, **kwargs)
        space.attach(self)

    def _pos(self):
        if self.tr is None or len(self.frames) == 1:
            return self.frames[0]
        s = min(max(float(self.tr.get_value()), 0.0), 1.0) * (len(self.frames) - 1)
        i = min(int(s), len(self.frames) - 2)
        f = s - i
        return (1 - f) * self.frames[i] + f * self.frames[i + 1]

    def _raw_now(self):
        c = self.space._screen(self._pos().astype(float))
        A = (c[:, None, :] - self.sticks).reshape(-1, 3)
        B = (c[:, None, :] + self.sticks).reshape(-1, 3)
        return _raw_segments(A, B)

    def sync(self, moved):
        key = None if self.tr is None else float(self.tr.get_value())
        if moved or key != self._key:
            self._key = key
            self.set_points(self._raw_now())
        self._apply_fade()


class Surface3D(SurfacePlot):
    """曲面 z = F(x, y)，畫在 Space3D 裡（重用 SurfacePlot 的深度排序四邊形）。n 建議 ≤ 20×20（§7 的成本）。"""

    def __init__(self, space, F, xlim, ylim, n=(16, 16), zlim=None, colors=SURF_COLORS, opacity=0.8, **kwargs):
        self.space = space
        z = tuple(space.lims[2]) if zlim is None else zlim
        super().__init__(F, xlim, ylim, n=n, view=space.view, zlim=z, size=tuple(space.size), colors=colors, opacity=opacity, **kwargs)
        space.attach(self)

    def _p3(self, x, y, z):
        x, y, z = np.asarray(x, float), np.asarray(y, float), np.asarray(z, float)
        return self.space.to3(np.column_stack([x, y, z]))

    def _screen(self, P):
        return self.space._screen(P), P @ self.space._M[2]

    def sync(self, moved):
        if moved:
            self._reproject()


class Wire3D(_Raw3D):
    """線框：runs 是資料座標的折線串列 [(N,3), …]，全部放在一條 VMobject。Wire3D.ellipsoid、Wire3D.cylinder、Wire3D.circle 是常用的形狀。"""

    def __init__(self, space, runs, color=GREY_B, width=1.2, opacity=0.6, fade=None, **kwargs):
        super().__init__(space, _raw_polylines([space.to3(r) for r in runs]), color, width, opacity, fade=fade, **kwargs)

    @classmethod
    def ellipsoid(cls, space, a, b, c, center=(0, 0, 0), n_lat=7, n_lon=8, n=48, **kw):
        c0 = np.array(center, float)
        u = np.linspace(0, 2 * PI, n)
        runs = [c0 + np.column_stack([a * np.cos(la) * np.cos(u), b * np.cos(la) * np.sin(u), c * np.sin(la) + 0 * u]) for la in np.linspace(-PI / 2, PI / 2, n_lat + 2)[1:-1]]
        v = np.linspace(-PI / 2, PI / 2, n // 2)
        runs += [c0 + np.column_stack([a * np.cos(v) * np.cos(lo), b * np.cos(v) * np.sin(lo), c * np.sin(v)]) for lo in np.linspace(0, 2 * PI, n_lon, endpoint=False)]
        return cls(space, runs, **kw)

    @classmethod
    def cylinder(cls, space, r, z0, z1, center=(0, 0), n_lev=5, n_lon=12, n=60, **kw):
        u = np.linspace(0, 2 * PI, n)
        runs = [np.column_stack([center[0] + r * np.cos(u), center[1] + r * np.sin(u), np.full(n, z)]) for z in np.linspace(z0, z1, n_lev)]
        runs += [np.array([(center[0] + r * np.cos(t), center[1] + r * np.sin(t), z0), (center[0] + r * np.cos(t), center[1] + r * np.sin(t), z1)]) for t in np.linspace(0, 2 * PI, n_lon, endpoint=False)]
        return cls(space, runs, **kw)

    @classmethod
    def circle(cls, space, r, z=0.0, center=(0, 0), n=120, **kw):
        u = np.linspace(0, 2 * PI, n)
        return cls(space, [np.column_stack([center[0] + r * np.cos(u), center[1] + r * np.sin(u), np.full(n, float(z))])], **kw)


class RAxis(ParamSlider):
    """ParamSlider 的變形：一條參數軸，加上標記與色帶（L0805 的 r 軸）。"""

    def __init__(self, tracker=None, value_range=(0, 30), width=9.0, label="r", step=5, marks=(), num_decimal_places=2, font_size=22, mark_font=20, color=YELLOW, heights=(0.42, 0.72), **kwargs):
        super().__init__(tracker=tracker, value_range=value_range, width=width, label=label, step=step, num_decimal_places=num_decimal_places, font_size=font_size, color=color, **kwargs)
        self.bands, self.tags = VGroup(), VGroup()
        self.add(self.bands, self.tags)
        for k, (v, tex) in enumerate(marks):
            p = self.line.n2p(v)
            h = heights[k % len(heights)]
            self.tags.add(Line(p, p + h * UP).set_stroke(GREY_A, 1.5), Tex(tex, font_size=mark_font).set_color(WHITE).next_to(p + h * UP, UP, buff=0.05))

    def band(self, a, b, color=STABLE_COLOR, opacity=0.45, height=0.12):
        p, q = self.line.n2p(a), self.line.n2p(b)
        r = Rectangle(width=float(np.linalg.norm(q - p)), height=height).move_to((p + q) / 2).set_fill(color, opacity).set_stroke(width=0)
        self.bands.add(r)
        return r


class DataBox(VGroup):
    """範圍不含 0 的座標框（Rössler 峰值圖、Lorenz 地圖）。見檔頭 docstring。"""

    def __init__(self, xlim, ylim, width=8.0, height=4.0, xticks=None, yticks=None, labels=("x", "y"), font_size=14, color=GREY_B, **kwargs):
        super().__init__(**kwargs)
        self.box = (tuple(map(float, xlim)), tuple(map(float, ylim)))
        self.w, self.h = float(width), float(height)
        (x0, x1), (y0, y1) = self.box
        xticks = np.linspace(x0, x1, 5) if xticks is None else xticks
        yticks = np.linspace(y0, y1, 5) if yticks is None else yticks
        self.origin_dot = Dot(np.array([-self.w / 2, -self.h / 2, 0.0]), radius=0.01).set_opacity(0)   # 跟著 VGroup 移動的基準點
        self.frame_lines = VGroup(Line(self.c2p(x0, y0), self.c2p(x1, y0)).set_stroke(color, 2), Line(self.c2p(x0, y0), self.c2p(x0, y1)).set_stroke(color, 2))
        self.tick_marks, self.numbers = VGroup(), VGroup()

        def num(v, step):
            return Tex(f"{v:.{_decimals(step)}f}", font_size=font_size).set_color(color)
        xs = np.diff(xticks).min() if len(xticks) > 1 else 1.0
        ys = np.diff(yticks).min() if len(yticks) > 1 else 1.0
        for v in xticks:
            p = self.c2p(v, y0)
            self.tick_marks.add(Line(p, p + 0.07 * DOWN).set_stroke(color, 1.5))
            self.numbers.add(num(v, xs).next_to(p, DOWN, buff=0.11))
        for v in yticks:
            p = self.c2p(x0, v)
            self.tick_marks.add(Line(p, p + 0.07 * LEFT).set_stroke(color, 1.5))
            self.numbers.add(num(v, ys).next_to(p, LEFT, buff=0.11))
        self.labels = VGroup(Tex(labels[0], font_size=font_size + 8).set_color(color).next_to(self.c2p(x1, y0), RIGHT, buff=0.14),
                             Tex(labels[1], font_size=font_size + 8).set_color(color).next_to(self.c2p(x0, y1), UP, buff=0.12))
        self.add(self.origin_dot, self.frame_lines, self.tick_marks, self.numbers, self.labels)

    def c2p(self, x, y):
        (x0, x1), (y0, y1) = self.box
        return self.origin_dot.get_center() + np.array([(x - x0) / (x1 - x0) * self.w, (y - y0) / (y1 - y0) * self.h, 0.0])

    def curve(self, pts, color=YELLOW, width=2.5):
        pts = np.asarray(pts, float)
        (x0, x1), (y0, y1) = self.box
        m = VMobject().set_stroke(color, width).set_fill(opacity=0)
        m.set_points_as_corners(self.origin_dot.get_center() + np.column_stack([(pts[:, 0] - x0) / (x1 - x0) * self.w, (pts[:, 1] - y0) / (y1 - y0) * self.h, 0 * pts[:, 0]]))
        return m

    def cursor(self, tracker, color=YELLOW, width=2):
        (x0, x1), (y0, y1) = self.box
        ln = Line(self.c2p(x0, y0), self.c2p(x0, y1)).set_stroke(color, width)
        ln.add_updater(lambda m: m.put_start_and_end_on(self.c2p(float(tracker.get_value()), y0), self.c2p(float(tracker.get_value()), y1)))
        return ln

    def dots(self, pts, color=YELLOW, radius=0.05):
        pts = np.asarray(pts, float)
        assert len(pts) <= 60, len(pts)
        return VGroup(*[Dot(self.c2p(*p), radius=radius).set_fill(color, 1).set_stroke(width=0) for p in pts])


class ScatterImage(ImageMobject):
    """大量的點畫成一張 PNG（numpy 直方圖）貼在 owner 的框上；可由左往右揭開。見檔頭 docstring。"""

    def __init__(self, owner, x, y, color=WHITE, px=2.0, gamma=0.45, dilate=3, floor=0.3, tracker=None, **kwargs):
        import hashlib
        import tempfile
        from pathlib import Path
        from PIL import Image
        from scipy.ndimage import maximum_filter

        (x0, x1), (y0, y1) = owner.box
        p0, p1 = np.array(owner.c2p(x0, y0), float), np.array(owner.c2p(x1, y1), float)
        w, h = p1[0] - p0[0], p1[1] - p0[1]
        W, H = int(round(w * 90 * px)), int(round(h * 90 * px))
        x, y = np.asarray(x, float), np.asarray(y, float)
        ok = (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1)
        ix = np.minimum(((x[ok] - x0) / (x1 - x0) * W).astype(int), W - 1)
        iy = np.minimum(((y1 - y[ok]) / (y1 - y0) * H).astype(int), H - 1)
        G = np.zeros((H, W), np.float32)
        np.add.at(G, (iy, ix), 1.0)
        G = maximum_filter(G, size=dilate)
        q = float(np.percentile(G[G > 0], 99)) if (G > 0).any() else 1.0
        A = np.where(G > 0, floor + (1 - floor) * np.clip(G / q, 0, 1) ** gamma, 0.0)
        rgb = np.array(color_to_rgb(color))
        img = np.zeros((H, W, 4), np.uint8)
        img[..., :3] = (255 * rgb).astype(np.uint8)
        img[..., 3] = (255 * A).astype(np.uint8)
        folder = Path(tempfile.gettempdir()) / "lynch_ds_scatter"
        folder.mkdir(exist_ok=True)
        path = folder / (hashlib.sha1(img.tobytes()).hexdigest()[:16] + ".png")
        if not path.exists():
            Image.fromarray(img, "RGBA").save(path)
        super().__init__(str(path), **kwargs)
        self.set_width(float(w), stretch=True)
        self.set_height(float(h), stretch=True)
        self.move_to((p0 + p1) / 2)
        self.left_x, self.full_w, self.tr = float(p0[0]), float(w), tracker
        self.n_points = int(ok.sum())
        if tracker is not None:
            self.add_updater(lambda m: m.reveal(float(tracker.get_value())))
            self.reveal(float(tracker.get_value()))

    def reveal(self, s):
        """只顯示左邊 s（0–1）的部分：改四個角的位置與貼圖座標。"""
        s = min(max(float(s), 0.0), 1.0)
        pts = self.data["point"].copy()
        xr = self.left_x + max(s, 1e-4) * self.full_w
        pts[2, 0] = pts[3, 0] = xr
        with self.data.being_written() as data:
            data["point"] = pts
            data["im_coords"] = [(0, 0), (0, 1), (max(s, 1e-4), 0), (max(s, 1e-4), 1)]
        return self


class Beaker(VGroup):
    """燒杯：顏色隨數值變。func() -> 0–1（或 tracker），0→colors[0]…1→colors[-1]。.liquid、.glass；.color_at(v)。淡出前 clear_updaters。"""

    def __init__(self, func=None, tracker=None, center=ORIGIN, width=1.6, height=2.0, level=0.68, colors=("#3B7DD8", "#3FAE7A", "#E58FB1"), **kwargs):
        super().__init__(**kwargs)
        self.func = (lambda: float(tracker.get_value())) if func is None and tracker is not None else func
        self.cols = [color_to_rgb(c) for c in colors]
        c = np.array(center, float)
        w, h = width / 2, height / 2
        rim = 0.12 * width
        out = np.array([(-w - rim, h, 0), (-w, h - 0.12, 0), (-w, -h + 0.1, 0), (-w + 0.1, -h, 0), (w - 0.1, -h, 0), (w, -h + 0.1, 0), (w, h - 0.12, 0), (w + rim, h, 0)]) + c
        self.glass = VMobject().set_points_as_corners(out).set_stroke(GREY_A, 3.5).set_fill(opacity=0)
        top = -h + level * height
        self.liquid = Polygon(*(np.array(p) + c for p in [(-w + 0.03, top, 0), (-w + 0.03, -h + 0.1, 0), (-w + 0.12, -h + 0.03, 0), (w - 0.12, -h + 0.03, 0), (w - 0.03, -h + 0.1, 0), (w - 0.03, top, 0)]))
        self.liquid.set_stroke(width=0)
        ticks = [Line(c + np.array([-w, y, 0]), c + np.array([-w + 0.14, y, 0])).set_stroke(GREY_B, 1.5) for y in np.linspace(-h + 0.3, h - 0.45, 4)]
        self.ticks = VGroup(*ticks)
        self.add(self.liquid, self.glass, self.ticks)
        self.refresh_liquid()
        if self.func is not None:
            self.liquid.add_updater(lambda m: self.refresh_liquid())

    def color_at(self, v):
        s = min(max(float(v), 0.0), 1.0) * (len(self.cols) - 1)
        i = min(int(s), len(self.cols) - 2)
        return rgb_to_color((1 - (s - i)) * np.array(self.cols[i]) + (s - i) * np.array(self.cols[i + 1]))

    def refresh_liquid(self):
        self.liquid.set_fill(self.color_at(self.func() if self.func is not None else 0.0), 0.9)
        return self


def _zigzag(a, b, n=6, amp=0.1):
    a, b = np.array(a, float), np.array(b, float)
    u = (b - a) / np.linalg.norm(b - a)
    v = np.array([-u[1], u[0], 0.0])
    L = float(np.linalg.norm(b - a))
    pts = [a]
    for k in range(n):
        pts.append(a + u * L * (k + 0.5) / n + v * amp * (1 if k % 2 == 0 else -1))
    pts.append(b)
    return np.array(pts)


def _coil(a, b, n=4, amp=0.12, m=10):
    a, b = np.array(a, float), np.array(b, float)
    u = (b - a) / np.linalg.norm(b - a)
    v = np.array([-u[1], u[0], 0.0])
    L = float(np.linalg.norm(b - a)) / n
    out = []
    for k in range(n):
        th = np.linspace(PI, 0, m)
        s = a + u * L * (k + 0.5)
        out.append(s[None, :] + np.outer(np.cos(th), u) * L / 2 + np.outer(np.sin(th), v) * amp)
    return np.vstack(out)


def _polys(runs):
    m = VMobject().set_fill(opacity=0)
    m.set_points(_raw_polylines([np.asarray(r, float) for r in runs]))
    return m


class ChuaCircuit(VGroup):
    """Chua 電路（圖 8.13，自己畫）：由左到右 L、C₂、R（上邊）、C₁、N_R。.parts dict（"L"、"C2"、"R"、"C1"、"NR"，每個一條 VMobject，可 set_stroke 高亮）、.wires、.names、.nodes dict（"v1"、"v2" 畫面點）；.meter(func, label, node) -> Readout。"""

    def __init__(self, center=ORIGIN, width=6.4, height=2.6, color=GREY_A, stroke=2.5, font_size=24, **kwargs):
        super().__init__(**kwargs)
        c = np.array(center, float)
        W, H = width / 2, height / 2
        xL, xC2, xC1, xN = -W, -W + 0.3 * width, W - 0.3 * width, W
        P = lambda x, y: c + np.array([x, y, 0.0])  # noqa: E731
        gap = 0.09
        plate = 0.26
        self.parts = {}
        self.parts["L"] = _polys([np.vstack([P(xL, 0.55 * H)[None], _coil(P(xL, 0.55 * H), P(xL, -0.55 * H), n=4, amp=0.13)[1:-1], P(xL, -0.55 * H)[None]])])
        self.parts["R"] = _polys([_zigzag(P(-0.32 * W, H), P(0.32 * W, H), n=6, amp=0.13)])

        def cap(x):
            return _polys([np.array([P(x - plate, gap), P(x + plate, gap)]), np.array([P(x - plate, -gap), P(x + plate, -gap)])])
        self.parts["C2"], self.parts["C1"] = cap(xC2), cap(xC1)
        bw, bh = 0.3, 0.42
        self.parts["NR"] = _polys([np.array([P(xN - bw, bh), P(xN + bw, bh), P(xN + bw, -bh), P(xN - bw, -bh), P(xN - bw, bh)]), np.array([P(xN - 0.2, -0.28), P(xN - 0.06, -0.28), P(xN + 0.06, 0.28), P(xN + 0.2, 0.28)])])
        wires = [np.array([P(xL, 0.55 * H), P(xL, H), P(-0.32 * W, H)]), np.array([P(0.32 * W, H), P(xN, H), P(xN, bh)]), np.array([P(xN, -bh), P(xN, -H), P(xL, -H), P(xL, -0.55 * H)]),
                 np.array([P(xC2, H), P(xC2, gap)]), np.array([P(xC2, -gap), P(xC2, -H)]), np.array([P(xC1, H), P(xC1, gap)]), np.array([P(xC1, -gap), P(xC1, -H)])]
        self.wires = _polys(wires).set_stroke(color, stroke)
        for m in self.parts.values():
            m.set_stroke(color, stroke + 0.5)
        self.nodes = {"v2": P(xC2, H), "v1": P(xC1, H)}
        self.dots = VGroup(*[Dot(p, radius=0.06).set_fill(color, 1).set_stroke(width=0) for p in self.nodes.values()], Dot(P(xC2, -H), radius=0.06).set_fill(color, 1).set_stroke(width=0), Dot(P(xC1, -H), radius=0.06).set_fill(color, 1).set_stroke(width=0))
        T = lambda s: Tex(s, font_size=font_size).set_color(WHITE)  # noqa: E731
        self.names = VGroup(T("L").next_to(P(xL, 0), LEFT, buff=0.22), T("C_2").next_to(P(xC2 + plate, 0), RIGHT, buff=0.1), T("R").next_to(P(0, H), UP, buff=0.18), T("C_1").next_to(P(xC1 + plate, 0), RIGHT, buff=0.1),
                            T("N_R").next_to(P(xN + bw, 0), RIGHT, buff=0.1), T("v_2").scale(0.9).next_to(self.nodes["v2"], UP, buff=0.1), T("v_1").scale(0.9).next_to(self.nodes["v1"], UP, buff=0.1), T("i").scale(0.9).next_to(P(xL, H), UP + RIGHT, buff=0.05))
        self.add(self.wires, *self.parts.values(), self.dots, self.names)

    def meter(self, func, label=r"v_1=", node="v1", font_size=26, color=YELLOW, offset=0.75 * UP):
        r = Readout(func, label=label, font_size=font_size, color=color, num_decimal_places=2)
        r.move_to(self.nodes[node] + offset)
        return r


class PiecewiseG(VGroup):
    """三段折線 g(x) = cx + ½(d − c)(|x + 1| − |x − 1|)（式 (8.9)），畫在 PhasePlane 上。.curve、.kinks（x = ±1 的兩點）；.line_minus_x() 虛線 y = −x；.roots(color) 三個交點（x + g(x) = 0）；.g(x)。先放好 plane 再建。"""

    def __init__(self, plane, c=-5 / 7, d=-8 / 7, color=YELLOW, width=3.5, **kwargs):
        super().__init__(**kwargs)
        self.plane, self.c_, self.d_ = plane, float(c), float(d)
        (x0, x1), _ = plane.box
        xs = np.array([x0, -1.0, 1.0, x1])
        self.curve = plane.orbit(np.column_stack([xs, self.g(xs)]), color, width)
        self.kinks = VGroup(*[Dot(plane.c2p(s, float(self.g(s))), radius=0.06).set_fill(color, 1).set_stroke(width=0) for s in (-1.0, 1.0)])
        self.add(self.curve, self.kinks)

    def g(self, x):
        x = np.asarray(x, float)
        return self.c_ * x + 0.5 * (self.d_ - self.c_) * (np.abs(x + 1) - np.abs(x - 1))

    def line_minus_x(self, color=GREY_B, width=2.0):
        (x0, x1), (y0, y1) = self.plane.box
        s = min(abs(x0), abs(x1), abs(y0), abs(y1))
        return DashedLine(self.plane.c2p(-s, s), self.plane.c2p(s, -s)).set_stroke(color, width)

    def roots(self, color=WHITE, radius=0.08):
        xs = (self.c_ - self.d_) / (1 + self.c_)
        return VGroup(*[Dot(self.plane.c2p(x, -x), radius=radius).set_fill(color, 1).set_stroke(width=0) for x in (-xs, 0.0, xs)])


# ---------------------------------------------------------------- 第 9 章：Poincaré 截面、頻閃、吸引子
STRIKE_COLOR = "#FFE66D"        # 截面上的點（閃光）
STEEL_COLOR = "#C9D1D9"
MAGNET_COLORS = ("#FC6255", "#58C4DD")
COIN_COLORS = ("#58C4DD", "#FC6255")       # 回到 N、回到 M


def to_screen(owner, P):
    """資料座標 (…, 2) -> 畫面點 (…, 3)；owner 有 c2p（PhasePlane、DataBox、BifurcationDiagram）。"""
    P = np.asarray(P, float)
    return _affine(owner)(P[..., 0], P[..., 1])


class PointCloud2D(VMobject):
    """一大團點放在一條 VMobject（不是 DotCloud：這台不能用）。見檔頭 docstring。"""

    def __init__(self, P, color=STRIKE_COLOR, radius=0.03, sticks=3, tracker=None, reveal=None, opacity=1.0, fade=None, **kwargs):
        super().__init__(**kwargs)
        P = np.asarray(P, float)
        if P.shape[-1] == 2:
            P = np.concatenate([P, np.zeros(P.shape[:-1] + (1,))], axis=-1)
        self.frames = (P if P.ndim == 3 else P[None]).astype(np.float32)
        self.tr, self.rev, self.fade_tr = tracker, reveal, fade
        self.n, self.radius = self.frames.shape[1], float(radius)
        a = PI * np.arange(sticks) / sticks
        self.sticks = self.radius * np.column_stack([np.cos(a), np.sin(a), 0 * a])
        self.base_opacity = float(opacity)
        self._key = None
        self.set_stroke(color, 100.0 * self.radius * (1.6 if sticks > 1 else 2.0), opacity)
        self.set_fill(opacity=0)
        self.k_shown = self.n
        self._tick(self)
        self.add_updater(lambda m: m._tick(m))

    @classmethod
    def from_points(cls, owner, P, tracker=None, color=STRIKE_COLOR, radius=0.012, sticks=1, **kw):
        """P (n, F, 2) 或 (n, 2)：資料座標（D9.attractor 的形狀），放在 owner（PhasePlane、DataBox）的框上；tracker 0→1 走過 F 幀。先放好 owner 再呼叫。"""
        P = np.asarray(P, float)
        S = to_screen(owner, P)
        return cls(np.transpose(S, (1, 0, 2)) if P.ndim == 3 else S, color, radius, sticks, tracker, **kw)

    def _pos(self):
        if self.tr is None or len(self.frames) == 1:
            return self.frames[0]
        s = min(max(float(self.tr.get_value()), 0.0), 1.0) * (len(self.frames) - 1)
        i = min(int(s), len(self.frames) - 2)
        f = s - i
        return (1 - f) * self.frames[i] + f * self.frames[i + 1]

    def _tick(self, m):
        k = self.n if self.rev is None else int(math.ceil(min(max(float(self.rev.get_value()), 0.0), 1.0) * self.n))
        key = (None if self.tr is None else float(self.tr.get_value()), k)
        if key != self._key:
            self._key = key
            self.k_shown = k
            if k == 0:
                _set_raw(self, None, 0.0)
                self._opa = None
            else:
                c = self._pos()[:k].astype(float)
                A = (c[:, None, :] - self.sticks).reshape(-1, 3)
                B = (c[:, None, :] + self.sticks).reshape(-1, 3)
                self.set_points(_raw_segments(A, B))
                self._opa = None
        f = 1.0 if self.fade_tr is None else min(max(float(self.fade_tr.get_value()), 0.0), 1.0)
        o = (self.base_opacity * f, k > 0)
        if o != getattr(self, "_opa", None):
            self._opa = o
            self.set_stroke(opacity=o[0] if k > 0 else 0.0)
        return self


class SectionLine(VGroup):
    """截面 Σ：一段亮線；軌跡隨 tracker 走，每穿過一次亮一個點，舊線變淡。見檔頭 docstring。"""

    def __init__(self, plane, a, b, pts, tracker, color=None, line_color=STRIKE_COLOR, dot_color=STRIKE_COLOR, tail=0.1, width=2.5, dot_radius=0.05, old_opacity=0.25, nmax=2000, fade=None, direction=0, **kwargs):
        super().__init__(**kwargs)
        pts = np.asarray(pts, float)
        a, b = np.array(a, float), np.array(b, float)
        F = _affine(plane)
        self.tr, self.fade_tr, self.plane = tracker, fade, plane
        u = b - a
        side = u[0] * (pts[:, 1] - a[1]) - u[1] * (pts[:, 0] - a[0])
        i = np.flatnonzero(side[:-1] * side[1:] < 0)
        q = pts[i] + (side[i] / (side[i] - side[i + 1]))[:, None] * (pts[i + 1] - pts[i])
        s = (q - a) @ u / (u @ u)
        ok = (s >= 0) & (s <= 1)
        if direction:
            ok &= np.sign(side[i + 1] - side[i]) == direction
        self.hits, self.hit_k = q[ok], i[ok]
        self.line = Line(F(*a), F(*b)).set_stroke(line_color, 4)
        step = max(1, int(math.ceil(len(pts) / nmax)))
        self.idx = np.r_[np.arange(0, len(pts), step), len(pts) - 1]
        self.P = F(pts[self.idx, 0], pts[self.idx, 1])
        self.n_tail = max(4, int(tail * len(self.P)))
        self.old_opacity, self.width = float(old_opacity), float(width)
        color = ORBIT_COLORS[1] if color is None else color
        self.old = VMobject().set_stroke(color, width, old_opacity).set_fill(opacity=0)
        self.new = VMobject().set_stroke(color, width, 1.0).set_fill(opacity=0)
        self.head = Dot(self.P[0], radius=0.06).set_fill(WHITE, 1).set_stroke(width=0)
        self.seen = ValueTracker(0.0)
        self.dots = PointCloud2D(F(self.hits[:, 0], self.hits[:, 1]) if len(self.hits) else np.zeros((1, 3)), dot_color, dot_radius, reveal=self.seen)
        self.ring = Circle(radius=dot_radius * 2.6).set_stroke(dot_color, 3, 0.0).set_fill(opacity=0)
        self.add(self.line, self.old, self.new, self.dots, self.ring, self.head)
        self._hit = -1
        self._tick(self, 0.0)
        self.add_updater(self._tick)

    def count(self):
        return int(self.dots.k_shown)

    def _tick(self, m, dt):
        s = min(max(float(self.tr.get_value()), 0.0), 1.0)
        k = int(round(s * (len(self.P) - 1)))
        k0 = max(0, k - self.n_tail)
        f = 1.0 if self.fade_tr is None else min(max(float(self.fade_tr.get_value()), 0.0), 1.0)
        for v, seg, op in ((self.old, self.P[: k0 + 1], self.old_opacity * f), (self.new, self.P[k0: k + 1], f)):
            if len(seg) >= 2:
                v.set_points(_raw_polylines([seg]))
                v.set_stroke(opacity=op)
            else:
                _set_raw(v, None, 0.0)
        self.head.move_to(self.P[k])
        self.head.set_fill(opacity=f)
        nh = int(np.searchsorted(self.hit_k, self.idx[k], side="right"))
        self.seen.set_value(nh / max(len(self.hits), 1))
        self.dots._tick(self.dots)
        if nh != self._hit:
            self._hit = nh
            self._ring = 1.0
            if nh > 0:
                self.ring.move_to(self.dots.frames[0, nh - 1])
        self._ring = max(getattr(self, "_ring", 0.0) - 3.0 * dt, 0.0)
        self.ring.set_stroke(opacity=self._ring if nh > 0 else 0.0)
        return self


class _Web(VMobject):
    def __init__(self, owner, r0, n, tracker, color, width):
        super().__init__()
        self.owner, self.r0, self.n, self.tr = owner, r0, n, tracker
        self.set_stroke(color, width).set_fill(opacity=0)
        self.tip_math = (float(r0), float(r0))
        self._tick(self)
        self.add_updater(lambda m: m._tick(m))

    def _tick(self, m):
        o = self.owner
        (x0, x1), (y0, y1) = o.box
        r = float(self.r0() if callable(self.r0) else self.r0)
        pts = [(r, r)]
        for _ in range(self.n):
            q = float(o.P_now(r))
            pts += [(r, q), (q, q)]
            r = q
        pts = np.clip(np.array(pts), [x0, y0], [x1, y1])
        s = (2 * self.n if self.tr is None else min(max(float(self.tr.get_value()), 0.0), 1.0) * 2 * self.n)
        i = min(int(s), 2 * self.n - 1)
        f = s - i
        vis = np.vstack([pts[: i + 1], pts[i] + f * (pts[i + 1] - pts[i])])
        self.tip_math = tuple(vis[-1])
        self.set_points_as_corners(_affine(o)(vis[:, 0], vis[:, 1]))
        return self


class CobwebPlot(PhasePlane):
    """返回映射 r_{n+1} = P(r_n)、對角線、蛛網；見檔頭 docstring。"""

    def __init__(self, P, r_range=(0, 2), y_range=None, width=4.4, height=4.4, step=(0.5, 0.5), labels=("r_n", "r_{n+1}"), numbers=True, font_size=16, tracker=None, **kwargs):
        super().__init__(r_range, r_range if y_range is None else y_range, width=width, height=height, step=step, numbers=numbers, labels=labels, font_size=font_size, **kwargs)
        self.P, self.tr = P, tracker

    def P_now(self, r):
        return self.P(r) if self.tr is None else self.P(r, float(self.tr.get_value()))

    def _curve_pts(self, n):
        (x0, x1), (y0, y1) = self.box
        r = np.linspace(x0, x1, n)
        with np.errstate(all="ignore"):
            y = np.array([float(self.P_now(q)) for q in r])
        ok = np.isfinite(y) & (y >= y0) & (y <= y1)
        runs = _mask_runs(_affine(self)(r, np.where(ok, y, 0.0)), ok)
        return max(runs, key=len) if runs else None

    def map_curve(self, color=STRIKE_COLOR, width=3.5, n=300):
        m = VMobject().set_stroke(color, width).set_fill(opacity=0)

        def upd(mob):
            q = self._curve_pts(n)
            if q is not None:
                mob.set_points_as_corners(q)
        upd(m)
        if self.tr is not None:
            m.add_updater(upd)
        return m

    def diagonal(self, color=GREY_B, width=2):
        (x0, x1), (y0, y1) = self.box
        a, b = max(x0, y0), min(x1, y1)
        return DashedLine(self.c2p(a, a), self.c2p(b, b), dash_length=0.1).set_stroke(color, width)

    def web(self, r0, n=8, tracker=None, color=WHITE, width=2.2):
        """蛛網：r0 是數字或無參數函式；tracker（0→1）一階一階畫出來；不給就全畫。P 隨參數 tracker 變時每格重算。"""
        return _Web(self, r0, n, tracker, color, width)

    def web_dot(self, web, color=YELLOW, radius=0.07):
        d = Dot(radius=radius).set_fill(color, 1).set_stroke(BLACK, 1)
        d.add_updater(lambda m: m.move_to(self.c2p(*web.tip_math)))
        return d.update()

    def slope_value(self, r, e=1e-5):
        return (float(self.P_now(r + e)) - float(self.P_now(r - e))) / (2 * e)

    def slope(self, r, L=0.5, color=UNSTABLE_COLOR, width=3.5):
        """P 在 r 的切線小段（r 是數字或無參數函式；隨參數 tracker 更新）。"""
        ln = Line(self.c2p(0, 0), self.c2p(0, 0)).set_stroke(color, width)

        def upd(m):
            q = float(r() if callable(r) else r)
            k, y = self.slope_value(q), float(self.P_now(q))
            d = L / (1 + k * k) ** 0.5
            m.put_start_and_end_on(self.c2p(q - d, y - k * d), self.c2p(q + d, y + k * d))
        upd(ln)
        ln.add_updater(upd)
        return ln


class CircleMapDial(VGroup):
    """單位圓上的點，一個一個落下。見檔頭 docstring。"""

    def __init__(self, Theta, center=ORIGIN, radius=1.5, tracker=None, color=STRIKE_COLOR, dot_radius=0.05, circle_color=GREY_B, head=True, **kwargs):
        super().__init__(**kwargs)
        self.c0, self.radius = np.array(center, float), float(radius)
        self.theta = np.asarray(Theta, float)
        self.circle = Circle(radius=radius).move_to(self.c0).set_stroke(circle_color, 2)
        pts = self.c2p(self.theta)
        self.tr = tracker
        self.dots = PointCloud2D(pts, color, dot_radius, reveal=tracker)
        self.add(self.circle, self.dots)
        if head and tracker is not None:
            self.head = Dot(radius=dot_radius * 1.9).set_fill(WHITE, 1).set_stroke(BLACK, 1)
            self.head.add_updater(lambda m: m.move_to(pts[max(self.dots.k_shown - 1, 0)]))
            self.add(self.head)
            self.update()

    def c2p(self, turns):
        """turns：圈數（0 在正右方、逆時針）。"""
        a = TAU * np.asarray(turns, float)
        return self.c0 + self.radius * np.stack([np.cos(a), np.sin(a), 0 * a], axis=-1)


class TorusWire(Wire3D):
    """環面線框（資料座標：大圓在 xy 平面、半徑 R，小圓半徑 a）。見檔頭 docstring。"""

    def __init__(self, space, R=2.0, a=0.8, nu=24, nv=12, n=60, color=GREY_B, width=1.0, opacity=0.35, fade=None, **kwargs):
        self.R, self.a = float(R), float(a)
        runs = []
        s = np.linspace(0, TAU, n)
        for th in np.linspace(0, TAU, nu, endpoint=False):
            runs.append(self.xyz(th, s))
        s = np.linspace(0, TAU, 2 * n)
        for ph in np.linspace(0, TAU, nv, endpoint=False):
            runs.append(self.xyz(s, ph))
        super().__init__(space, runs, color, width, opacity, fade=fade, **kwargs)

    def xyz(self, th, ph):
        th, ph = np.broadcast_arrays(np.asarray(th, float), np.asarray(ph, float))
        return np.stack([(self.R + self.a * np.cos(ph)) * np.cos(th), (self.R + self.a * np.cos(ph)) * np.sin(th), self.a * np.sin(ph)], axis=-1)

    def winding(self, w1, w2, turns, n=2400, phase=0.0, **kw):
        """纏繞線：θ₁ = w1 t + phase、θ₂ = w2 t（t 由 0 到 2π·turns）-> Curve3D。kw 給 space.curve（color、width、tracker、dot…）。"""
        t = np.linspace(0.0, TAU * turns, n)
        color = kw.pop("color", YELLOW)
        width = kw.pop("width", 2.0)
        return self.space.curve(self.xyz(w1 * t + phase, w2 * t), color, width, nmax=max(n, 6000), **kw)

    def cut(self, angle=0.0, color=STRIKE_COLOR, width=3.0, opacity=1.0, fade=None):
        """截面：環面在 θ₁ = angle 的切口（一個圓）-> Wire3D。"""
        return Wire3D(self.space, [self.xyz(angle, np.linspace(0, TAU, 120))], color, width, opacity, fade=fade)

    def cut_points(self, w1, w2, n, angle=0.0, phi0=0.0):
        """纏繞線第 1…n 次穿過 θ₁ = angle（走 2π/w1 一次）的三維點 (n,3)；餵給 space.dots。"""
        ph = phi0 + w2 / w1 * TAU * np.arange(n)
        return self.xyz(angle + 0 * ph, ph)


class FrameFlip(Group):
    """一串圖隨 tracker 換幀。images：ImageMobject（或路徑）的串列，都疊在同一個位置；tracker 0→1 走完。見檔頭 docstring。"""

    def __init__(self, images, tracker, crossfade=True, fade=None, **kwargs):
        ims = [ImageMobject(m) if isinstance(m, (str, Path)) else m for m in images]
        super().__init__(*ims, **kwargs)
        self.ims, self.tr, self.crossfade, self.fade_tr = ims, tracker, crossfade, fade
        self._shown = {}
        self._key = None
        self._tick(self)
        self.add_updater(lambda m: m._tick(m))

    def _weights(self):
        F = len(self.ims)
        s = min(max(float(self.tr.get_value()), 0.0), 1.0) * (F - 1)
        if not self.crossfade:
            return {int(round(s)): 1.0}
        i = min(int(s), F - 2)
        f = s - i
        return {i: 1 - f, i + 1: f}

    def _tick(self, m):
        f = 1.0 if self.fade_tr is None else min(max(float(self.fade_tr.get_value()), 0.0), 1.0)
        key = (float(self.tr.get_value()), f)
        if key == self._key:
            return self
        self._key = key
        w = self._weights()
        for i, im in enumerate(self.ims):
            o = w.get(i, 0.0) * f
            if self._shown.get(i, None) != o:
                self._shown[i] = o
                im.set_opacity(o)
        return self

    @classmethod
    def from_points(cls, owner, P, tracker, color=STRIKE_COLOR, crossfade=True, fade=None, **kw):
        """P (n, F, 2)：F 幀；每幀用 ScatterImage 畫成透明 PNG 貼在 owner 的框上（放暫存資料夾、檔名是內容雜湊，第二次不重畫）。"""
        P = np.asarray(P)
        return cls([ScatterImage(owner, P[:, j, 0], P[:, j, 1], color, **kw) for j in range(P.shape[1])], tracker, crossfade, fade)


class SectionPlot(FrameFlip):
    """截面散點圖：sets 是 [(x, y), …] 或 [(x, y, 顏色), …]，每組一張圖；tracker 0→1 依序換（只有一組時 tracker 給 None）。"""

    def __init__(self, owner, sets, tracker=None, color=STRIKE_COLOR, crossfade=True, fade=None, **kw):
        ims = [ScatterImage(owner, s[0], s[1], s[2] if len(s) > 2 else color, **kw) for s in sets]
        if tracker is None:
            tracker = ValueTracker(0.0)
        if len(ims) == 1:
            ims = ims + ims[:1]
        super().__init__(ims, tracker, crossfade, fade)


def potential_contour(plane, V, levels, saddles=(), colors=None, E=None, E_color=STRIKE_COLOR, width=1.8, n=401):
    """位能等高線：V(X, Y) 向量化；levels 由小到大；colors 不給就由藍到黃。saddles 標成鞍點記號；E 給了就把那一層畫粗亮。-> VGroup，.lines、.saddles、.top。"""
    levels = list(levels)
    if colors is None:
        cs = color_gradient([STABLE_COLOR, CENTER_COLOR, "#FFD166"], max(len(levels), 2))
        colors = [cs[i] for i in range(len(levels))]
    g = VGroup()
    g.lines = contour(plane, V, levels, colors, width, n)
    g.add(g.lines)
    g.top = VGroup()
    if E is not None:
        g.top = level_set(plane, V, E, E_color, width + 1.2, n)
        g.add(g.top)
    g.saddles = VGroup(*[PhasePlane.equilibrium(plane, p, "saddle") for p in saddles])
    g.add(g.saddles)
    return g


class SteelBeam(VGroup):
    """圖 9.8(a)：懸臂鋼片在兩塊磁鐵之間，尖端的水平位移 = x·unit。見檔頭 docstring。"""

    def __init__(self, center=ORIGIN, length=3.0, unit=0.75, X=None, tracker=None, x=1.0, color=STEEL_COLOR, width=7, font_size=20, n=32, **kwargs):
        super().__init__(**kwargs)
        self.top = np.array(center, float) + 0.5 * length * UP
        self.length, self.unit, self.n = float(length), float(unit), int(n)
        self.clamp = Rectangle(width=1.9 * unit + 0.9, height=0.22).move_to(self.top + 0.11 * UP).set_fill(GREY_D, 1).set_stroke(GREY_B, 1.5)
        self.beam = VMobject().set_stroke(color, width).set_fill(opacity=0)
        self.magnets = VGroup()
        for sg, c, nm in ((-1, MAGNET_COLORS[0], "M"), (1, MAGNET_COLORS[1], "N")):
            box = Rectangle(width=0.7, height=0.62).set_fill(c, 0.75).set_stroke(WHITE, 1.2)
            box.move_to(self.top + (length + 0.12) * DOWN + sg * (unit * 1.0 + 0.62) * RIGHT)
            self.magnets.add(VGroup(box, Tex(nm, font_size=font_size).set_color(WHITE).move_to(box)))
        self.rest = DashedLine(self.top, self.top + (length + 0.32) * DOWN, dash_length=0.08).set_stroke(GREY_B, 1.2)
        self.tip = Dot(radius=0.075).set_fill(YELLOW, 1).set_stroke(BLACK, 1)
        self.add(self.rest, self.magnets, self.clamp, self.beam, self.tip)
        self.set_x(x)
        if X is not None:
            X = np.asarray(X, float)
            N = len(X) - 1
            self.add_updater(lambda m: m.set_x(X[_tr_k(tracker, N)]))

    def _pts(self, x):
        s = np.linspace(0, 1, self.n)
        d = 0.5 * (3 * s * s - s ** 3) * self.unit * float(x)
        return self.top + np.column_stack([d, -s * self.length, 0 * s])

    def set_x(self, x):
        q = self._pts(x)
        self.beam.set_points_as_corners(q)
        self.tip.move_to(q[-1])
        return self

    def ghost(self, x, color=STRIKE_COLOR, width=3, opacity=0.9):
        """定格：x 那一瞬間的鋼片（一條靜止的線）。"""
        return VMobject().set_points_as_corners(self._pts(x)).set_stroke(color, width, opacity).set_fill(opacity=0)


class StrobeLamp(VGroup):
    """頻閃燈：tracker 0→1 之間閃 n 次。.level() 是目前的亮度 0–1。見檔頭 docstring。"""

    def __init__(self, tracker, n, center=ORIGIN, radius=0.2, color=STRIKE_COLOR, rays=12, ray_len=0.28, glow=1.2, decay=7.0, font_size=None, **kwargs):
        super().__init__(**kwargs)
        self.tr, self.nf, self.decay = tracker, int(n), float(decay)
        c = np.array(center, float)
        self.glow = Circle(radius=glow).move_to(c).set_fill(color, 0.0).set_stroke(width=0)
        self.bulb = Circle(radius=radius).move_to(c).set_fill(GREY_D, 1).set_stroke(color, 2)
        a = TAU * np.arange(rays) / rays
        u = np.column_stack([np.cos(a), np.sin(a), 0 * a])
        self.rays = VMobject().set_points(_raw_segments(c + (radius + 0.06) * u, c + (radius + 0.06 + ray_len) * u)).set_stroke(color, 3.5, 0.0).set_fill(opacity=0)
        self.color0, self._l = color, None
        self.add(self.glow, self.rays, self.bulb)
        self.add_updater(lambda m: m._tick())
        self._tick()

    def level(self):
        s = min(max(float(self.tr.get_value()), 0.0), 1.0) * self.nf
        if s <= 0 or s >= self.nf + 1:
            return 0.0
        return max(1.0 - self.decay * (s - int(s)), 0.0)

    def _tick(self):
        v = round(self.level(), 3)
        if v != self._l:
            self._l = v
            self.rays.set_stroke(opacity=v)
            self.glow.set_fill(opacity=0.28 * v)
            self.bulb.set_fill(interpolate_color(GREY_D, self.color0, v), 1)
        return self


class MultiplierDisk(EigenPlane):
    """複數平面、單位圓、半徑 inner 的圓（|μ| = √(e^{−kT})）與兩個會走的乘數。見檔頭 docstring。"""

    def __init__(self, inner=None, lim=1.5, width=4.2, step=(0.5, 0.5), font_size=14, **kwargs):
        super().__init__((-lim, lim), (-lim, lim), width=width, height=width, step=step, font_size=font_size, **kwargs)
        self.remove(self.im_axis)
        self.unit = self.circle_at(1.0, WHITE, 2.5)
        self.add(self.unit)
        self.inner = None
        if inner:
            self.inner = self.circle_at(inner, STABLE_COLOR, 2).set_stroke(opacity=0.7)
            self.add(self.inner)

    def circle_at(self, r, color=WHITE, width=2.5):
        u = np.linspace(0, TAU, 181)
        return VMobject().set_points_as_corners(_affine(self)(r * np.cos(u), r * np.sin(u))).set_stroke(color, width).set_fill(opacity=0)

    def track(self, mu, tracker, radius=0.09, trail=True, trail_width=1.8):
        """mu (N,2) 複數：tracker 0→1 走（線性內插），裡面藍、外面紅。-> VGroup(點, 點[, 軌跡, 軌跡])。共軛時上半的是第一個。先放好再呼叫。"""
        mu = np.array(mu, complex)
        flip = (mu[:, 0].imag < mu[:, 1].imag) & (np.abs(mu[:, 0].imag) > 1e-12)
        mu[flip] = mu[flip][:, ::-1]
        N = len(mu) - 1
        F = _affine(self)
        S = [F(mu[:, j].real, mu[:, j].imag) for j in (0, 1)]
        out = VGroup()

        def z_now(j):
            s = min(max(float(tracker.get_value()), 0.0), 1.0) * N
            i = min(int(s), N - 1)
            return mu[i, j] + (s - i) * (mu[i + 1, j] - mu[i, j]), i

        tr_m = []
        if trail:
            for j in (0, 1):
                v = VMobject().set_stroke(GREY_A, trail_width, 0.7).set_fill(opacity=0)

                def up(m, j=j):
                    i = z_now(j)[1]
                    if i >= 1:
                        m.set_points(_raw_polylines([S[j][: i + 1]]))
                        m.set_stroke(opacity=0.7)
                    else:
                        _set_raw(m, None, 0.0)
                up(v)
                v.add_updater(_trail_upd(up, j))
                tr_m.append(v)

        for j in (0, 1):
            d = Dot(F(mu[0, j].real, mu[0, j].imag), radius=radius).set_stroke(WHITE, 1.5)

            def mover(j_):
                def upd(m):
                    z = z_now(j_)[0]
                    m.move_to(F(z.real, z.imag))
                    m.set_fill(STABLE_COLOR if abs(z) <= 1.0 else UNSTABLE_COLOR, 1)
                return upd
            d.add_updater(mover(j))
            out.add(d)
        out.update()
        for v in tr_m:
            out.add(v)
        return out


def _trail_upd(up, j):
    return lambda m: up(m, j)


class CoinStrip(VGroup):
    """一排 n 格的正負色條（一條 VMobject 一色）。見檔頭 docstring。"""

    def __init__(self, signs, center=ORIGIN, width=11.0, height=0.5, rows=1, gap=0.1, colors=COIN_COLORS, tracker=None, **kwargs):
        super().__init__(**kwargs)
        self.s = np.asarray(signs)
        self.n, self.rows = len(self.s), int(rows)
        per = int(math.ceil(self.n / self.rows))
        self.per, self.tr = per, tracker
        c = np.array(center, float)
        self.w, self.h, self.gap = float(width), float(height), float(gap)
        self.dx = self.w / per
        total = rows * height + (rows - 1) * gap
        self.ul = c + np.array([-self.w / 2, total / 2, 0.0])
        idx = np.arange(self.n)
        row, col = idx // per, idx % per
        self.xc = self.ul[0] + (col + 0.5) * self.dx
        self.ytop = self.ul[1] - row * (height + gap)
        self.frames = VGroup(*[Rectangle(width=self.w, height=height).move_to(np.array([c[0], self.ul[1] - r * (height + gap) - height / 2, 0.0])).set_stroke(GREY_B, 1) for r in range(rows)])
        wid = 100.0 * self.dx * 0.86
        self.pos = VMobject().set_stroke(colors[0], wid).set_fill(opacity=0)
        self.neg = VMobject().set_stroke(colors[1], wid).set_fill(opacity=0)
        self.add(self.frames, self.pos, self.neg)
        self._k = None
        self._tick()
        if tracker is not None:
            self.add_updater(lambda m: m._tick())

    def cell(self, i):
        """第 i 格的中心（畫面點）。"""
        return np.array([self.xc[i], self.ytop[i] - self.h / 2, 0.0])

    def _tick(self):
        k = self.n if self.tr is None else int(math.ceil(min(max(float(self.tr.get_value()), 0.0), 1.0) * self.n))
        if k == self._k:
            return self
        self._k = k
        for m, want in ((self.pos, True), (self.neg, False)):
            i = np.flatnonzero((self.s[:k] > 0) == want)
            if len(i) == 0:
                _set_raw(m, None, 0.0)
            else:
                a = np.column_stack([self.xc[i], self.ytop[i], 0 * self.xc[i]])
                b = a + self.h * DOWN
                m.set_points(_raw_segments(a, b))
                m.set_stroke(opacity=1.0)
        return self


class Horseshoe(VGroup):
    """方塊拉長、壓扁、摺成 U。見檔頭 docstring。"""

    def __init__(self, shape, tracker, center=ORIGIN, unit=1.6, colors=(STABLE_COLOR, UNSTABLE_COLOR), opacity=0.55, n=70, **kwargs):
        super().__init__(**kwargs)
        self.shape, self.tr, self.unit, self.n = shape, tracker, float(unit), int(n)
        self.c0 = np.array(center, float)
        self.square = Polygon(self.c2p(0, 0), self.c2p(1, 0), self.c2p(1, 1), self.c2p(0, 1)).set_stroke(WHITE, 2.5).set_fill(opacity=0)
        self.left = VMobject().set_fill(colors[0], opacity).set_stroke(colors[0], 1.5)
        self.right = VMobject().set_fill(colors[1], opacity).set_stroke(colors[1], 1.5)
        self.add(self.left, self.right, self.square)
        self._s = None
        self._tick()
        self.add_updater(lambda m: m._tick())

    def c2p(self, x, y):
        return self.c0 + self.unit * np.array([float(x) - 0.5, float(y) - 0.5, 0.0])

    def _tick(self):
        s = float(self.tr.get_value())
        if s == self._s:
            return self
        self._s = s
        for m, ur in ((self.left, (0.0, 0.5)), (self.right, (0.5, 1.0))):
            Q = self.shape(s, self.n, ur)
            m.set_points_as_corners(self.c0 + self.unit * np.column_stack([Q[:, 0] - 0.5, Q[:, 1] - 0.5, 0 * Q[:, 0]]))
            m.close_path()
        return self

    def strips(self, intervals, axis="x", color=STRIKE_COLOR, opacity=0.6):
        """區間 (a, b) 的串列 -> 直條（axis="x"）或橫條（"y"）的 VGroup，畫在單位方塊裡。"""
        g = VGroup()
        for a, b in intervals:
            P = ((a, 0), (b, 0), (b, 1), (a, 1)) if axis == "x" else ((0, a), (1, a), (1, b), (0, b))
            g.add(Polygon(*[self.c2p(*p) for p in P]).set_fill(color, opacity).set_stroke(color, 0.8))
        return g

    def cells(self, cells, color=STRIKE_COLOR, opacity=0.9):
        """horseshoe_stage(n)["cells"] 的矩形 -> VGroup（≤ 256 個）。"""
        assert len(cells) <= 256
        return VGroup(*[Polygon(self.c2p(a, c), self.c2p(b, c), self.c2p(b, d), self.c2p(a, d)).set_fill(color, opacity).set_stroke(width=0) for a, b, c, d in cells])


# ---------------------------------------------------------------- 第 10 章：位移函數、環的一生、能量收支、多項式（數學在 ds_lcbif）
PUMP_COLOR = "#FC6255"
DRAIN_COLOR = "#58C4DD"


class FrameCurve(VMobject):
    """一族曲線依 tracker 內插。見檔頭 docstring。"""

    def __init__(self, owner, frames, tracker, color=YELLOW, width=3, closed=True, clip=False, **kwargs):
        super().__init__(**kwargs)
        self.owner, self.tr, self.closed, self.clip = owner, tracker, closed, clip
        self.frames = np.asarray(frames, float)
        self.set_stroke(color, width).set_fill(opacity=0)
        self._tick()
        self.add_updater(lambda m: m._tick())

    def curve_now(self):
        F = self.frames
        if len(F) == 1:
            return F[0]
        u = float(np.clip(_val(self.tr), 0.0, 1.0)) * (len(F) - 1)
        i = min(int(u), len(F) - 2)
        w = u - i
        return (1 - w) * F[i] + w * F[i + 1]

    def _tick(self):
        c = self.curve_now()
        if self.closed:
            c = np.vstack([c, c[:1]])
        P = np.array(to_screen(self.owner, c))
        if self.clip:
            (x0, x1), (y0, y1) = self.owner.box
            ok = (c[:, 0] >= x0) & (c[:, 0] <= x1) & (c[:, 1] >= y0) & (c[:, 1] <= y1)
            runs = _mask_runs(P, ok)
        else:
            runs = [P]
        _set_raw(self, _raw_polylines(runs) if runs else None, 1.0)


class CycleRings(VGroup):
    """圓形的環隨 tracker 變化。見檔頭 docstring。"""

    def __init__(self, owner, cycles_of, tracker, n=3, width=3.5, center=(0, 0), **kwargs):
        super().__init__(**kwargs)
        self.owner, self.of, self.tr, self.c0 = owner, cycles_of, tracker, tuple(map(float, center))
        self.slots = [VMobject().set_stroke(STABLE_COLOR, width).set_fill(opacity=0) for _ in range(n)]
        self.add(*self.slots)
        self.add_updater(lambda m: m._tick())
        self._tick()

    def _tick(self):
        items = list(self.of(float(_val(self.tr))))
        assert len(items) <= len(self.slots)
        t = np.linspace(0, 2 * np.pi, 121)
        for k, m in enumerate(self.slots):
            if k >= len(items):
                _set_raw(m, None, 1.0)
                continue
            r, kind = items[k]
            P = np.array(to_screen(self.owner, np.column_stack([self.c0[0] + r * np.cos(t), self.c0[1] + r * np.sin(t)])))
            if kind.startswith("stable"):
                m.set_stroke(STABLE_COLOR)
                _set_raw(m, _raw_polylines([P]), 1.0)
            else:
                m.set_stroke(UNSTABLE_COLOR)
                runs = [P[i:i + 3] for i in range(0, len(P) - 2, 4)]
                _set_raw(m, _raw_polylines(runs), 1.0)


class BudgetRing(VGroup):
    """沿圓的能量收支。見檔頭 docstring。"""

    def __init__(self, owner, r, rate, center=(0, 0), n=360, width=6, pump=None, drain=None, **kwargs):
        super().__init__(**kwargs)
        self.owner, self.r, self.rate, self.c0 = owner, r, rate, tuple(map(float, center))
        self.ts = np.linspace(0, 2 * np.pi, n + 1)
        self.pump = VMobject().set_stroke(pump or PUMP_COLOR, width).set_fill(opacity=0)
        self.drain = VMobject().set_stroke(drain or DRAIN_COLOR, width).set_fill(opacity=0)
        self.add(self.drain, self.pump)
        self.add_updater(lambda m: m._tick())
        self._tick()

    def _rates(self):
        return np.asarray(self.rate(float(_val(self.r)), self.ts), float)

    def totals(self):
        v, dt = self._rates(), self.ts[1] - self.ts[0]
        return float(np.sum(v[v > 0]) * dt), float(-np.sum(v[v < 0]) * dt)

    def _tick(self):
        rr = float(_val(self.r))
        v = self._rates()
        P = np.array(to_screen(self.owner, np.column_stack([self.c0[0] + rr * np.cos(self.ts), self.c0[1] + rr * np.sin(self.ts)])))
        for m, ok in ((self.pump, v > 0), (self.drain, v <= 0)):
            ok2 = ok | np.r_[False, ok[:-1]]            # 兩段接起來，不留縫
            runs = _mask_runs(P, ok2)
            _set_raw(m, _raw_polylines(runs) if runs else None, 1.0)


class BudgetBar(VGroup):
    """收支長條。見檔頭 docstring。"""

    def __init__(self, totals, center=ORIGIN, width=4.0, height=0.26, scale=None, font_size=20, **kwargs):
        super().__init__(**kwargs)
        self.totals, self.w = totals, float(width)
        p0, d0 = totals()
        self.k = float(scale) if scale is not None else 0.45 * width / max(p0, d0, 1e-9)
        self.left = np.array(center, float) + 0.5 * width * LEFT
        self.pump = Rectangle(width=0.01, height=height).set_fill(PUMP_COLOR, 0.9).set_stroke(width=0)
        self.drain = Rectangle(width=0.01, height=height).set_fill(DRAIN_COLOR, 0.9).set_stroke(width=0)
        self.bars = VGroup(self.pump, self.drain)
        self.labels = VGroup(zh("進來", font_size=font_size).set_color(PUMP_COLOR).next_to(self.left + 0.2 * UP, LEFT, buff=0.12),
                             zh("出去", font_size=font_size).set_color(DRAIN_COLOR).next_to(self.left + 0.2 * DOWN, LEFT, buff=0.12))
        self.add(self.bars, self.labels)
        self.add_updater(lambda m: m._tick())
        self._tick()

    def _tick(self):
        p, d = self.totals()
        for m, v, dy in ((self.pump, p, 0.2), (self.drain, d, -0.2)):
            L = min(max(v * self.k, 0.01), self.w)
            m.stretch_to_fit_width(L)
            m.move_to(self.left + 0.5 * L * RIGHT + dy * UP)


class PolyRow(VGroup):
    """多項式一項一個 Tex。見檔頭 docstring。"""

    def __init__(self, terms, font_size=30, color=WHITE, buff=0.12, **kwargs):
        super().__init__(**kwargs)
        self.terms = VGroup(*[Tex(t, font_size=font_size).set_color(color) for t in terms])
        self.terms.arrange(RIGHT, buff=buff, aligned_edge=DOWN)
        self.add(self.terms)

    def mark(self, i, color=YELLOW):
        return self.terms[i].animate.set_color(color)

    def box(self, i, color=YELLOW, buff=0.06):
        return SurroundingRectangle(self.terms[i], buff=buff).set_stroke(color, 2)


class LedgerRows(VGroup):
    """一列列多項式由上往下。見檔頭 docstring。"""

    def __init__(self, rows, font_size=28, buff=0.22, left=True, **kwargs):
        super().__init__(**kwargs)
        self.rows = [PolyRow(r, font_size=font_size) for r in rows]
        self.add(*self.rows)
        self.arrange(DOWN, buff=buff, aligned_edge=LEFT if left else ORIGIN)


# ---------------------------------------------------------------- 第 2 章：解方程（數學在 ds_ode；用法範例 codes\scenes\l0200_draw_test.py）
LAKE_COLORS = ("#1F5F99", "#7B2D8E")                  # 清水 → 染料
SPECIES_COLORS = ("#58C4DD", "#FC6255", "#FFD166")    # A、B、C
CURRENT_COLOR = "#FFD166"
SCOPE_COLOR = "#7CFC9A"


class SlopeField(VMobject):
    """斜率場：整個場只有一條 VMobject（每格一小段直線，比箭頭便宜；解沒有方向之分時用它）。見檔頭 docstring。"""

    def __init__(self, plane, f, nt=21, nx=13, length=0.26, color=FIELD_COLOR, width=1.6, opacity=0.7, fade=None, **kwargs):
        super().__init__(**kwargs)
        (t0, t1), (x0, x1) = plane.box
        T, X = np.meshgrid(t0 + (np.arange(nt) + 0.5) * (t1 - t0) / nt, x0 + (np.arange(nx) + 0.5) * (x1 - x0) / nx)
        T, X = T.ravel(), X.ravel()
        with np.errstate(all="ignore"):
            S = np.asarray(f(T, X), float) * np.ones_like(T)
        k = np.isfinite(S)
        self.T, self.X, self.S = T[k], X[k], S[k]
        aff = _affine(plane)
        o = aff(0.0, 0.0)
        ex, ey = aff(1.0, 0.0) - o, aff(0.0, 1.0) - o
        C = aff(self.T, self.X)
        D = ex[None] + np.multiply.outer(self.S, ey)
        U = D / np.linalg.norm(D, axis=1, keepdims=True)
        self.op, self.fade_tr = float(opacity), fade
        self.set_stroke(color, width, opacity=opacity)
        self.set_fill(opacity=0)
        _set_raw(self, _raw_segments(C - 0.5 * length * U, C + 0.5 * length * U), opacity)
        if fade is not None:
            self.add_updater(lambda m: m.set_stroke(opacity=self.op * min(max(float(fade.get_value()), 0.0), 1.0)))
            self.update()


class ArrowWalker(VGroup):
    """全章主線：順著解走、拖出線的小箭頭。見檔頭 docstring。"""

    def __init__(self, owner, X, tracker, color=YELLOW, width=3, length=0.42, head=0.13, head_color=WHITE, head_width=3.5, nmax=1500, **kwargs):
        super().__init__(**kwargs)
        self.X, self.tr = np.asarray(X, float), tracker
        self.N = len(self.X) - 1
        self.L, self.head_size = float(length), float(head)
        self.S = np.array(to_screen(owner, self.X))
        idx = np.unique(np.linspace(0, self.N, min(self.N + 1, nmax)).round().astype(int))
        self.idx, self.thin = idx, self.S[idx]
        self.trail = VMobject().set_stroke(color, width).set_fill(opacity=0)
        self.head = VMobject().set_stroke(head_color, head_width).set_fill(opacity=0)
        self.u = np.array([1.0, 0.0, 0.0])
        self.add(self.trail, self.head)
        self._tick()
        self.trail.add_updater(lambda m: self._tick())

    def k(self):
        return int(round(min(max(float(self.tr.get_value()), 0.0), 1.0) * self.N))

    def p(self):
        return self.X[self.k()]

    def _tick(self):
        k = self.k()
        j = max(int(np.searchsorted(self.idx, k, side="right")), 2)
        self.trail.set_points_as_corners(self.thin[:j])
        d = self.S[min(k + 1, self.N)] - self.S[max(k - 1, 0)]
        n = float(np.linalg.norm(d))
        if n > 1e-9:
            self.u = d / n
        c = self.S[k] + 0.5 * self.L * self.u
        A, B = _arrow_segs(c[None], self.u[None], self.L, head=self.head_size)
        self.head.set_points(_raw_segments(A, B))


class LakeTank(VGroup):
    """湖（例 2.1）：工廠的管子進、另一頭流出，水色隨 func 變深。見檔頭 docstring。"""
    color_at = Beaker.color_at

    def __init__(self, func=None, tracker=None, center=ORIGIN, width=3.6, height=1.5, colors=LAKE_COLORS, n_drops=5, rate=0.5, font_size=22, **kwargs):
        super().__init__(**kwargs)
        self.func = (lambda: float(tracker.get_value())) if func is None and tracker is not None else func
        self.cols = [color_to_rgb(c) for c in colors]
        c = np.array(center, float)
        w, h = width / 2, height / 2
        u = np.linspace(-1.0, 1.0, 61)
        bowl = np.column_stack([w * u, h - 2 * h * (1 - u ** 2) ** 0.5, 0 * u]) + c
        self.water = VMobject().set_points_as_corners(np.vstack([bowl, bowl[:1]])).set_stroke(GREY_A, 2.5)
        pipe_in = np.array([(-w - 1.0, h + 0.5, 0), (-w + 0.45, h + 0.5, 0), (-w + 0.45, h + 0.08, 0)]) + c
        pipe_out = np.array([(w - 0.1, h - 0.02, 0), (w + 1.0, h - 0.02, 0)]) + c
        self.pipes = VGroup(VMobject().set_points_as_corners(pipe_in), VMobject().set_points_as_corners(pipe_out)).set_stroke(GREY_B, 6).set_fill(opacity=0)
        fx = c + np.array([-w - 1.25, h + 0.55, 0])
        self.factory = VGroup(Rectangle(width=0.7, height=0.55).move_to(fx), Rectangle(width=0.14, height=0.4).move_to(fx + np.array([-0.18, 0.42, 0]))).set_fill(GREY_D, 1).set_stroke(GREY_B, 1.5)
        self.path_in, self.path_out = pipe_in, pipe_out
        self.phase, self.rate = 0.0, float(rate)
        self.drops_in = VGroup(*[Dot(pipe_in[0], radius=0.05).set_fill(colors[1], 1).set_stroke(WHITE, 0.5) for _ in range(n_drops)])
        self.drops_out = VGroup(*[Dot(pipe_out[0], radius=0.05).set_stroke(WHITE, 0.5) for _ in range(n_drops)])
        self.names = VGroup(Tex("v", font_size=font_size).next_to(pipe_in[0] + RIGHT * 0.9, UP, buff=0.1), Tex("v", font_size=font_size).next_to(pipe_out[1], UP, buff=0.1), Tex("V", font_size=font_size).move_to(c + 0.1 * DOWN))
        self.add(self.water, self.pipes, self.factory, self.drops_in, self.drops_out, self.names)
        self.refresh_lake(0.0)
        self.water.add_updater(lambda m, dt: self.refresh_lake(dt))

    @staticmethod
    def _along(P, s):
        d = np.linalg.norm(np.diff(P, axis=0), axis=1)
        q = np.concatenate(([0.0], np.cumsum(d))) / d.sum()
        return np.array([np.interp(s, q, P[:, k]) for k in range(3)])

    def refresh_lake(self, dt):
        self.phase = (self.phase + self.rate * dt) % 1.0
        col = self.color_at(self.func() if self.func is not None else 0.0)
        self.water.set_fill(col, 0.92)
        n = len(self.drops_in)
        for i in range(n):
            s = (self.phase + i / n) % 1.0
            self.drops_in[i].move_to(self._along(self.path_in, s))
            self.drops_out[i].move_to(self._along(self.path_out, s)).set_fill(col, 1)
        return self


class ReactionBox(VGroup):
    """A + B → C 的分子盒：data = ds_ode.molecule_box() 的回傳（事先算好），tracker 0→1 走完。見檔頭 docstring。"""

    def __init__(self, data, tracker, center=ORIGIN, size=3.2, colors=SPECIES_COLORS, radius=0.06, frame_color=GREY_B, **kwargs):
        super().__init__(**kwargs)
        P, self.state = np.asarray(data["P"], float), np.asarray(data["S"])
        self.c = np.asarray(data["c"])
        self.F, N = P.shape[:2]
        assert N <= 60, N
        self.tr, self.colors, self.radius = tracker, colors, float(radius)
        o = np.array(center, float) - np.array([size / 2, size / 2, 0.0])
        self.Q = np.concatenate([o[:2] + size * P, np.zeros(P.shape[:2] + (1,))], axis=2)
        self.frame = Square(side_length=size).move_to(center).set_stroke(frame_color, 2.5).set_fill(opacity=0)
        self.dots = VGroup(*[Dot(self.Q[0, i], radius=radius).set_stroke(width=0) for i in range(N)])
        self.shown = -np.ones(N, int)
        self.add(self.frame, self.dots)
        self._tick(self.dots)
        self.dots.add_updater(self._tick)

    def k(self):
        return int(round(min(max(float(self.tr.get_value()), 0.0), 1.0) * (self.F - 1)))

    def count(self):
        return int(self.c[self.k()])

    def _tick(self, m):
        k = self.k()
        for i, d in enumerate(m.submobjects):
            s = int(self.state[k, i])
            if s != self.shown[i]:
                self.shown[i] = s
                if s == 3:
                    d.set_fill(opacity=0)
                else:
                    d.set_fill(self.colors[s], 1)
                    if s == 2:
                        d.set_width(2.7 * self.radius)
            d.move_to(self.Q[k, i])


class CircuitRLC(VGroup):
    """RLC 串聯電路（圖 2.8，自己畫）：左 E(t)、上 R、右 L、下 C。見檔頭 docstring。"""

    def __init__(self, center=ORIGIN, width=4.4, height=2.6, capacitor=True, color=GREY_A, stroke=2.5, font_size=24, **kwargs):
        super().__init__(**kwargs)
        c = np.array(center, float)
        W, H = width / 2, height / 2
        P = lambda x, y: c + np.array([x, y, 0.0])  # noqa: E731
        self.loop = np.array([P(-W, -H), P(-W, H), P(W, H), P(W, -H), P(-W, -H)])
        self.parts = {}
        r_src, gap, plate = 0.32, 0.09, 0.3
        self.parts["R"] = _polys([_zigzag(P(-0.55 * W, H), P(0.55 * W, H), n=6, amp=0.14)])
        self.parts["L"] = _polys([np.vstack([P(W, 0.55 * H)[None], _coil(P(W, 0.55 * H), P(W, -0.55 * H), n=4, amp=0.14)[1:-1], P(W, -0.55 * H)[None]])])
        s = np.linspace(-1.0, 1.0, 40)
        self.source = VGroup(Circle(radius=r_src).move_to(P(-W, 0)).set_stroke(color, stroke + 0.5).set_fill(BLACK, 0),
                             VMobject().set_points_as_corners(np.column_stack([s * 0.2, 0.11 * np.sin(s * np.pi), 0 * s]) + P(-W, 0)).set_stroke(color, stroke))
        wires = [np.array([P(-W, r_src), P(-W, H), P(-0.55 * W, H)]), np.array([P(0.55 * W, H), P(W, H), P(W, 0.55 * H)])]
        if capacitor:
            self.parts["C"] = _polys([np.array([P(-gap, plate), P(-gap, -plate)]) + np.array([0, -H, 0]), np.array([P(gap, plate), P(gap, -plate)]) + np.array([0, -H, 0])])
            wires += [np.array([P(W, -0.55 * H), P(W, -H), P(gap, -H)]), np.array([P(-gap, -H), P(-W, -H), P(-W, -r_src)])]
        else:
            wires += [np.array([P(W, -0.55 * H), P(W, -H), P(-W, -H), P(-W, -r_src)])]
        self.wires = _polys(wires).set_stroke(color, stroke)
        for m in self.parts.values():
            m.set_stroke(color, stroke + 0.5)
        T = lambda t: Tex(t, font_size=font_size).set_color(WHITE)  # noqa: E731
        self.names = VGroup(T("R").next_to(P(0, H), UP, buff=0.22), T("L").next_to(P(W, 0), RIGHT, buff=0.22), T("E(t)").next_to(P(-W, 0), LEFT, buff=0.42 - 0.3 + r_src))
        if capacitor:
            self.names.add(T("C").next_to(P(0, -H), DOWN, buff=0.36))
        self.add(self.wires, *self.parts.values(), self.source, self.names)

    def _along(self, s):
        return LakeTank._along(self.loop, s)

    def current_dots(self, q, n=14, scale=0.25, color=CURRENT_COLOR, radius=0.055):
        """電流小點：位置 ＝ 起始位置 ＋ scale·q()（圈）；q 無參數函式或 tracker（電荷：I 的積分，先算好），點的速度就是 I。淡出前 clear_updaters。"""
        fq = q if callable(q) else (lambda: float(q.get_value()))
        dots = VGroup(*[Dot(self._along(k / n), radius=radius).set_fill(color, 1).set_stroke(BLACK, 0.5) for k in range(n)])

        def tick(g):
            s = scale * float(fq())
            for k, d in enumerate(g.submobjects):
                d.move_to(self._along((k / n + s) % 1.0))
        dots.add_updater(tick)
        return dots


class Scope(TimeSeries):
    """示波器：TimeSeries 加上深色底、格線；.trace(ts, xs, tracker, color) 掃描線（grow_curve）。見檔頭 docstring。"""

    def __init__(self, t_max=6.0, x_range=(-1, 1), width=5.0, height=2.6, t_step=1.0, x_step=1.0, label="I", font_size=18, numbers=True, grid=(10, 6), bg="#0E1A14", grid_color="#2E5E48", **kwargs):
        super().__init__(t_max=t_max, x_range=x_range, width=width, height=height, t_step=t_step, x_step=x_step, label=label, font_size=font_size, numbers=numbers, **kwargs)
        a, b = np.array(self.c2p(0, x_range[0])), np.array(self.c2p(t_max, x_range[1]))
        self.screen = Rectangle(width=float(b[0] - a[0]), height=float(b[1] - a[1])).move_to((a + b) / 2).set_fill(bg, 1).set_stroke(grid_color, 1.5)
        segs = []
        for i in range(1, grid[0]):
            x = a[0] + i * (b[0] - a[0]) / grid[0]
            segs.append(np.array([(x, a[1], 0), (x, b[1], 0)]))
        for j in range(1, grid[1]):
            y = a[1] + j * (b[1] - a[1]) / grid[1]
            segs.append(np.array([(a[0], y, 0), (b[0], y, 0)]))
        self.grid = _polys(segs).set_stroke(grid_color, 0.8)
        self.add_to_back(self.screen, self.grid)

    def trace(self, ts, xs, tracker, color=SCOPE_COLOR, width=2.5, dot=True):
        return grow_curve(self, ts, xs, tracker, color=color, width=width, dot=dot)


class ElementTable(VGroup):
    """四個量 v、i、q、φ 與六條邊（圖 2.9，自己排）：上 R、右 L、左 1/C、下（缺的）M，兩條對角線 i = dq/dt、v = dφ/dt。見檔頭 docstring。"""

    def __init__(self, center=ORIGIN, size=3.2, color=GREY_B, font_size=30, edge_font=22, **kwargs):
        super().__init__(**kwargs)
        c = np.array(center, float)
        s = size / 2
        self.corners = {"v": c + s * (LEFT + UP), "i": c + s * (RIGHT + UP), "q": c + s * (LEFT + DOWN), "phi": c + s * (RIGHT + DOWN)}
        self.nodes = VGroup()
        for k, t in (("v", "v"), ("i", "i"), ("q", "q"), ("phi", r"\phi")):
            tx = Tex(t, font_size=font_size).set_color(WHITE).move_to(self.corners[k])
            self.nodes.add(VGroup(Circle(radius=0.3).move_to(self.corners[k]).set_stroke(color, 2).set_fill(BLACK, 0.6), tx))

        def line(a, b):
            p, q = self.corners[a], self.corners[b]
            u = (q - p) / np.linalg.norm(q - p)
            return Line(p + 0.32 * u, q - 0.32 * u).set_stroke(color, 2.5)
        self.edges = {"R": line("v", "i"), "L": line("i", "phi"), "C": line("q", "v"), "M": DashedLine(self.corners["q"] + 0.32 * RIGHT, self.corners["phi"] + 0.32 * LEFT).set_stroke(GREY_C, 2.5),
                      "dq": line("q", "i"), "dphi": line("phi", "v")}
        E = lambda t: Tex(t, font_size=edge_font).set_color(GREY_A)  # noqa: E731
        self.labels = {"R": E("R=dv/di").next_to(self.edges["R"], UP, buff=0.12), "L": E("L=d\\phi/di").next_to(self.edges["L"], RIGHT, buff=0.12), "C": E("1/C=dv/dq").next_to(self.edges["C"], LEFT, buff=0.12),
                       "M": E("M=d\\phi/dq").set_color(YELLOW).next_to(self.edges["M"], DOWN, buff=0.14),
                       "dq": E("i=dq/dt").rotate(PI / 4).move_to(c + 0.42 * s * (RIGHT + UP) + 0.17 * (LEFT + UP)), "dphi": E("v=d\\phi/dt").rotate(-PI / 4).move_to(c + 0.42 * s * (LEFT + UP) + 0.17 * (RIGHT + UP))}
        self.question = Tex("?", font_size=font_size).set_color(YELLOW).next_to(self.edges["M"], DOWN, buff=0.14)
        self.known = VGroup(*[self.edges[k] for k in ("R", "L", "C", "dq", "dphi")], *[self.labels[k] for k in ("R", "L", "C", "dq", "dphi")])
        self.add(*[self.edges[k] for k in ("R", "L", "C", "dq", "dphi", "M")], self.nodes, *[self.labels[k] for k in ("R", "L", "C", "dq", "dphi")], self.question)

    def reveal_anim(self, run_time=1.5):
        """問號換成 M = dφ/dq，缺的一條亮起來：回傳動畫串列（self.play(*t.reveal_anim())）。"""
        m = self.edges["M"]
        solid = Line(m.get_start(), m.get_end()).set_stroke(YELLOW, 4)
        return [Transform(m, solid, run_time=run_time), Transform(self.question, self.labels["M"], run_time=run_time)]


class PotentialValley(DataBox):
    """地形：V(x) 的曲線＋平衡點記號＋滾動的珠子（ẋ = −V'(x)）。見檔頭 docstring。"""

    def __init__(self, V, xlim=(-2, 2), ylim=(-1.5, 1.5), width=5.0, height=2.6, roots=(), color=ORBIT_COLORS[3], stroke=3, labels=("x", "V"), font_size=14, xticks=None, yticks=None, n=601, **kwargs):
        super().__init__(xlim, ylim, width=width, height=height, xticks=xticks, yticks=yticks, labels=labels, font_size=font_size, **kwargs)
        self.V = V
        xs = np.linspace(xlim[0], xlim[1], n)
        ys = np.asarray(V(xs), float)
        ok = (ys >= ylim[0]) & (ys <= ylim[1])
        self.graph = _polys(_mask_runs(np.array(to_screen(self, np.column_stack([xs, ys]))), ok)).set_stroke(color, stroke)
        self.marks = VGroup(*[PhasePlane.equilibrium(self, (r, float(V(r))), "saddle" if k == "semistable" else k) for r, k in roots])
        self.add(self.graph, self.marks)

    def ball(self, X, tracker, color=YELLOW, radius=0.11):
        """珠子：X 是 (N,) 的 x 陣列（ds_ode 算好），tracker 0→1 走完；貼在曲線上方。淡出前 clear_updaters。"""
        X = np.asarray(X, float)
        n = len(X) - 1
        d = Dot(radius=radius).set_fill(color, 1).set_stroke(BLACK, 1)

        def tick(m):
            x = X[int(round(min(max(float(tracker.get_value()), 0.0), 1.0) * n))]
            e = 1e-3 * (self.box[0][1] - self.box[0][0])
            p, a, b = [np.array(self.c2p(u, float(self.V(u))), float) for u in (x, x - e, x + e)]
            t = (b - a) / np.linalg.norm(b - a)
            m.move_to(p + radius * np.array([-t[1], t[0], 0.0]))
        d.add_updater(tick)
        tick(d)
        return d


class LipschitzCone(VGroup):
    """Lipschitz 的錐：f 對 x 的圖上，頂點 p、斜率 ±L 的領結（允許區）。L 可以是數字、ValueTracker 或函式。見檔頭 docstring。"""

    def __init__(self, plane, p, L, color=STABLE_COLOR, opacity=0.2, stroke=2.5, n=41, **kwargs):
        super().__init__(**kwargs)
        self.plane, self.p0, self.L_ = plane, (float(p[0]), float(p[1])), L
        self.n = n
        self.wedges = VGroup(VMobject(), VMobject()).set_fill(color, opacity).set_stroke(width=0)
        self.lines = VGroup(VMobject(), VMobject()).set_stroke(color, stroke).set_fill(opacity=0)
        self.add(self.wedges, self.lines)
        self.refresh_cone(self)
        self.add_updater(self.refresh_cone)

    def L(self):
        return float(_val(self.L_))

    def refresh_cone(self, m):
        (x0, x1), (y0, y1) = self.plane.box
        a, b = self.p0
        L = self.L()
        for i, end in enumerate((x1, x0)):
            u = np.linspace(a, end, self.n)
            up, lo = np.minimum(b + L * np.abs(u - a), y1), np.maximum(b - L * np.abs(u - a), y0)
            P = np.array(to_screen(self.plane, np.column_stack([np.concatenate([u, u[::-1], u[:1]]), np.concatenate([up, lo[::-1], up[:1]])])))
            self.wedges[i].set_points_as_corners(P)
            k = (np.abs(u - a) * L <= max(y1 - b, b - y0) + 1e-9)
            self.lines[i].set_points(_raw_polylines([np.array(to_screen(self.plane, np.column_stack([u[k], np.minimum(b + L * np.abs(u[k] - a), y1)]))),
                                                     np.array(to_screen(self.plane, np.column_stack([u[k], np.maximum(b - L * np.abs(u[k] - a), y0)])))]))
        return self

    def contains(self, f, xs):
        """f 的圖在 xs 上都落在領結裡？（L 夠大才對；x^{1/3} 在 0 附近，L 再大也不行。）"""
        a, b = self.p0
        xs = np.asarray(xs, float)
        return bool(np.all(np.abs(np.asarray(f(xs), float) - b) <= self.L() * np.abs(xs - a) + 1e-12))


def exp_wedge(plane, ts, xs, gap, L, t0=None, color=STABLE_COLOR, opacity=0.2, stroke=0):
    """(t, x) 平面上解的管子：xs(t) ± gap·e^{L|t−t0|}（Gronwall：兩條解的距離最多這樣長）。L 可以是 tracker；回傳 VMobject（有 updater，淡出前 clear_updaters）。"""
    ts, xs = np.asarray(ts, float), np.asarray(xs, float)
    t0 = float(ts[0]) if t0 is None else float(t0)
    (_, _), (y0, y1) = plane.box
    m = VMobject().set_fill(color, opacity).set_stroke(color, stroke)

    def tick(mob):
        w = float(gap) * np.exp(float(_val(L)) * np.abs(ts - t0))
        up, lo = np.minimum(xs + w, y1), np.maximum(xs - w, y0)
        mob.set_points_as_corners(np.array(to_screen(plane, np.column_stack([np.concatenate([ts, ts[::-1], ts[:1]]), np.concatenate([up, lo[::-1], up[:1]])]))))
    tick(m)
    m.add_updater(tick)
    return m


def live_runs(plane, runs_of, tracker, color=YELLOW, width=3):
    """隨 tracker 變的曲線族：runs_of(值) -> list[(N,2)]（資料座標，如 ds_ode.ex5_curves）；一條 VMobject，每格重算點陣列。框外的段落略過。淡出前 clear_updaters。"""
    m = VMobject().set_stroke(color, width).set_fill(opacity=0)
    (x0, x1), (y0, y1) = plane.box

    def tick(mob):
        runs = []
        for r in runs_of(float(_val(tracker))):
            r = np.asarray(r, float)
            ok = (r[:, 0] >= x0) & (r[:, 0] <= x1) & (r[:, 1] >= y0) & (r[:, 1] <= y1)
            runs += _mask_runs(np.array(to_screen(plane, r)), ok)
        _set_raw(mob, _raw_polylines(runs) if runs else None, 1.0)
    tick(m)
    m.add_updater(tick)
    return m


# ---------------------------------------------------------------- 第 11 章：無窮遠與環的個數（數學在 ds_hilbert；用法範例 codes\scenes\l1100_draw_test.py）
class PoincareDisk(PhasePlane):
    """Poincaré 圓盤。見檔頭 docstring。"""

    def __init__(self, radius=2.3, rim_color=WHITE, rim_width=2.5, axes_opacity=0.3, **kwargs):
        s = 1.04
        super().__init__((-s, s), (-s, s), width=2 * radius * s, height=2 * radius * s, step=(2 * s, 2 * s), labels=None, **kwargs)
        self.radius = float(radius)
        self.axes.set_stroke(opacity=axes_opacity)
        t = np.linspace(0, 2 * np.pi, 181)
        self.rim = VMobject().set_points_as_corners([self.c2p(math.cos(a), math.sin(a)) for a in t])
        self.rim.set_stroke(rim_color, rim_width).set_fill(opacity=0)
        self.add(self.rim)

    def plane_orbit(self, pts, color=YELLOW, width=3, nmax=2000):
        P = np.asarray(pts, float)
        w = 1.0 / np.sqrt(1.0 + P[:, 0] ** 2 + P[:, 1] ** 2)
        return self.orbit(np.column_stack([P[:, 0] * w, P[:, 1] * w]), color=color, width=width, nmax=nmax)

    def rim_arc(self, th0, th1, color=YELLOW, width=6):
        t = np.linspace(th0, th1, max(int(abs(th1 - th0) * 30), 3))
        m = VMobject().set_points_as_corners([self.c2p(math.cos(a), math.sin(a)) for a in t])
        return m.set_stroke(color, width).set_fill(opacity=0)

    def rim_arrows(self, g, n=16, color=YELLOW, length=0.3, width=2.5, skip=0.08):
        th = (np.arange(n) + 0.5) * 2 * np.pi / n
        v = np.array([float(g(a)) for a in th])
        vmax = np.max(np.abs(v)) if len(v) else 1.0
        out = VGroup()
        for a, s in zip(th, v):
            if abs(s) >= skip * vmax:
                d = (-math.sin(a) * np.sign(s), math.cos(a) * np.sign(s))
                out.add(_arrow_at(self, (math.cos(a), math.sin(a)), d, length, width, color))
        return out

    def inf_mark(self, th, kind, radius=0.09):
        return self.equilibrium((math.cos(th), math.sin(th)), kind, radius)


class BoundBar(VGroup):
    """環的個數的尺：下界（藍）、上界（紅）。見檔頭 docstring。"""

    def __init__(self, name, lo=0, hi=None, vmax=15, width=5.6, height=0.2, font_size=22, step=5, center=ORIGIN, **kwargs):
        super().__init__(**kwargs)
        self.vmax, self.w, self.h = float(vmax), float(width), float(height)
        self.lo_tr = ValueTracker(float(lo))
        self.hi_tr = ValueTracker(float(vmax if hi is None else hi))
        self.left = np.array(center, float) + 0.5 * width * LEFT
        self.base = Rectangle(width=width, height=height).move_to(center).set_fill(GREY_D, 1).set_stroke(GREY_B, 1)
        self.blue = Rectangle(width=0.01, height=height).set_fill(STABLE_COLOR, 0.95).set_stroke(width=0)
        self.red = Rectangle(width=0.01, height=height).set_fill(UNSTABLE_COLOR, 0.95).set_stroke(width=0)
        self.ticks = VGroup()
        for v in range(0, int(vmax) + 1, step):
            p = self.left + width * v / vmax * RIGHT + 0.5 * height * DOWN
            self.ticks.add(Line(p, p + 0.08 * DOWN).set_stroke(GREY_B, 1.5))
            self.ticks.add(Tex(str(v), font_size=font_size - 4).set_color(GREY_B).next_to(p + 0.08 * DOWN, DOWN, 0.05))
        self.tip = Tex(r"\infty", font_size=font_size + 4).set_color(GREY_B).next_to(self.left + width * RIGHT, RIGHT, 0.12)
        self.name = zh(name, font_size=font_size).next_to(self.left, LEFT, 0.18)
        self.lo_num = DecimalNumber(float(lo), num_decimal_places=0, font_size=font_size + 2).set_color(STABLE_COLOR)
        self.hi_num = DecimalNumber(self.hi_tr.get_value(), num_decimal_places=0, font_size=font_size + 2).set_color(UNSTABLE_COLOR)
        self.q = Tex("?", font_size=font_size + 2).set_color(YELLOW)
        self.add(self.base, self.blue, self.red, self.ticks, self.tip, self.name, self.lo_num, self.hi_num, self.q)
        self.add_updater(lambda m: m._tick())
        self._tick()

    def _x(self, v):
        return self.left + self.w * min(max(float(v), 0.0), self.vmax) / self.vmax * RIGHT

    def _tick(self):
        lo, hi = self.lo_tr.get_value(), self.hi_tr.get_value()
        L = max(self.w * min(lo, self.vmax) / self.vmax, 0.01)
        self.blue.stretch_to_fit_width(L).move_to(self.left + 0.5 * L * RIGHT)
        R = max(self.w * (self.vmax - min(hi, self.vmax)) / self.vmax, 0.01)
        self.red.stretch_to_fit_width(R).move_to(self.left + (self.w - 0.5 * R) * RIGHT)
        self.red.set_fill(opacity=0.95 if hi < self.vmax else 0.0)
        self.lo_num.set_value(lo)
        self.lo_num.move_to(self._x(lo) + (0.5 * self.h + 0.2) * UP + 0.12 * LEFT)
        self.hi_num.set_value(hi)
        self.hi_num.move_to(self._x(hi) + (0.5 * self.h + 0.2) * UP + 0.12 * RIGHT)
        self.hi_num.set_opacity(1.0 if hi < self.vmax else 0.0)
        self.q.move_to(self._x(0.5 * (lo + hi)))
        self.q.set_opacity(1.0 if hi - lo > 0.5 else 0.0)


class HatTable(VGroup):
    """Ĥ(m, n) 的表（第 1 列在最下面，照書上）。見檔頭 docstring。"""

    def __init__(self, cells, mmax=9, nmax=9, cw=0.5, ch=0.4, font_size=20, line_color=GREY_D, labels=("n", "m"), **kwargs):
        super().__init__(**kwargs)
        self.mmax, self.nmax, self.cw, self.ch = mmax, nmax, float(cw), float(ch)
        self.o = VectorizedPoint(ORIGIN)
        self.add(self.o)
        lines = VGroup()
        for k in range(mmax + 2):
            lines.add(Line(self.corner(0, k), self.corner(nmax + 1, k)).set_stroke(line_color, 1))
        for k in range(nmax + 2):
            lines.add(Line(self.corner(k, 0), self.corner(k, mmax + 1)).set_stroke(line_color, 1))
        self.lines = lines
        self.heads = VGroup()
        for n in range(1, nmax + 1):
            self.heads.add(Tex(str(n), font_size=font_size).set_color(GREY_A).move_to(self.pos(0, n)))
        for m in range(1, mmax + 1):
            self.heads.add(Tex(str(m), font_size=font_size).set_color(GREY_A).move_to(self.pos(m, 0)))
        self.axis_labels = VGroup(Tex(labels[0], font_size=font_size + 2).set_color(GREY_A).next_to(self.corner(nmax + 1, 0), RIGHT, 0.1).shift(0.5 * ch * UP),
                                  Tex(labels[1], font_size=font_size + 2).set_color(GREY_A).next_to(self.corner(0, mmax + 1), UP, 0.08).shift(0.5 * cw * RIGHT))
        self.numbers = {}
        nums = VGroup()
        for (m, n), v in cells.items():
            t = Tex(str(v), font_size=font_size).move_to(self.pos(m, n))
            self.numbers[(m, n)] = t
            nums.add(t)
        self.nums = nums
        self.add(lines, self.heads, self.axis_labels, nums)

    def corner(self, ix, iy):
        return self.o.get_center() + ix * self.cw * RIGHT + iy * self.ch * UP

    def pos(self, m, n):
        return self.o.get_center() + (n + 0.5) * self.cw * RIGHT + (m + 0.5) * self.ch * UP

    def box(self, m, n, color=YELLOW, width=3):
        return Rectangle(width=self.cw, height=self.ch).move_to(self.pos(m, n)).set_stroke(color, width).set_fill(opacity=0)

    def row(self, m, color=YELLOW, width=3):
        p = 0.5 * (self.pos(m, 1) + self.pos(m, self.nmax))
        return Rectangle(width=self.cw * self.nmax, height=self.ch).move_to(p).set_stroke(color, width).set_fill(opacity=0)

    def col(self, n, color=YELLOW, width=3):
        p = 0.5 * (self.pos(1, n) + self.pos(self.mmax, n))
        return Rectangle(width=self.cw, height=self.ch * self.mmax).move_to(p).set_stroke(color, width).set_fill(opacity=0)


# ============================================================ 第 12 章：時滯（見檔頭 docstring）
HISTORY_COLOR = "#7FB3D5"          # 歷史函數（t ≤ 0）
PAST_COLOR = "#FF9F68"             # x(t − τ)，τ 之前的值
NOW_COLOR = YELLOW                 # x(t)，現在


def _t_now(ts, tracker):
    """和 flow_dots／grow_curve 同一條公式：第 round(tr·(N−1)) 點的時間。"""
    return float(ts[int(round(float(np.clip(tracker.get_value(), 0.0, 1.0)) * (len(ts) - 1)))])


class HistoryPlot(DataBox):
    """時間軸可以含負的（歷史函數那一段）的時間圖：DataBox ＋ TimeSeries 的介面。見檔頭 docstring。"""

    def __init__(self, xlim, ylim, width=8.0, height=3.0, xticks=None, yticks=None, labels=("t", "x"), font_size=14, **kwargs):
        super().__init__(xlim, ylim, width=width, height=height, xticks=xticks, yticks=yticks, labels=labels, font_size=font_size, **kwargs)
        self.t_max = float(xlim[1])
        self.x_range = tuple(map(float, ylim))
        (x0, _), (y0, y1) = self.box
        self.zero_line = Line(self.c2p(0, y0), self.c2p(0, y1)).set_stroke(GREY_C, 1.5, opacity=0.8) if x0 < 0 else VMobject()
        self.add(self.zero_line)

    def line(self, ts, xs, color=YELLOW, width=2.5):
        ts, xs = np.asarray(ts, float), np.asarray(xs, float)
        (x0, x1), (y0, y1) = self.box
        k = (ts >= x0) & (ts <= x1)
        return self.curve(np.column_stack([ts[k], np.clip(xs[k], y0, y1)]), color=color, width=width)

    def band(self, a, b, color=YELLOW, opacity=0.18):
        (_, _), (y0, y1) = self.box
        p, q = self.c2p(a, y0), self.c2p(b, y1)
        r = Rectangle(width=float(q[0] - p[0]), height=float(q[1] - p[1])).set_fill(color, opacity).set_stroke(width=0)
        return r.move_to((p + q) / 2)


def step_bands(plot, edges, colors=(STABLE_COLOR, GREEN_D), opacity=0.16):
    """步進法的區間：相鄰 edges 之間一塊淡色帶，顏色輪流。-> VGroup（第 k 塊是 [edges[k], edges[k+1]]；放好 plot 再呼叫）。"""
    out = VGroup()
    for k, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        out.add(plot.band(a, b, color=colors[k % len(colors)], opacity=opacity))
    return out


class DelayWindow(VGroup):
    """時間圖上滑動的窗 [t − τ, t]：窗內塗色、兩端各一個點、中間一支弧形箭頭（x(t−τ) 決定現在的 x'）。見檔頭 docstring。"""

    def __init__(self, plot, ts, xs, tau, tracker, color=YELLOW, opacity=0.14, radius=0.07, link=True, **kwargs):
        super().__init__(**kwargs)
        self.plot, self.ts, self.xs, self.tau, self.tr = plot, np.asarray(ts, float), np.asarray(xs, float), float(tau), tracker
        xlim = plot.box[0] if isinstance(plot, DataBox) else (0.0, plot.t_max)
        ylim = plot.box[1] if isinstance(plot, DataBox) else plot.x_range
        self.t0, self.y0, self.y1 = float(xlim[0]), float(ylim[0]), float(ylim[1])
        self.band = Rectangle(width=0.1, height=0.1).set_fill(color, opacity).set_stroke(width=0)
        self.band_edge = Line(ORIGIN, UP).set_stroke(color, 1.5, opacity=0.7)
        self.now = Dot(radius=radius).set_fill(NOW_COLOR, 1).set_stroke(BLACK, 1)
        self.past = Dot(radius=radius).set_fill(PAST_COLOR, 1).set_stroke(BLACK, 1)
        self.add(self.band, self.band_edge, self.past, self.now)
        self.link = None
        if link:
            self.link = VMobject().set_stroke(PAST_COLOR, 2, opacity=0.8).set_fill(opacity=0)
            self.add(self.link)
        self._tick()
        self.add_updater(lambda m: m._tick())

    def values(self):
        """(t, x(t), x(t − τ))"""
        t = _t_now(self.ts, self.tr)
        return t, float(np.interp(t, self.ts, self.xs)), float(np.interp(t - self.tau, self.ts, self.xs))

    def _tick(self):
        p = self.plot
        t, x, xd = self.values()
        a = max(t - self.tau, self.t0)
        c0, c1 = p.c2p(a, self.y0), p.c2p(t, self.y1)
        w, h = max(float(c1[0] - c0[0]), 0.01), float(c1[1] - c0[1])
        self.band.set_width(w, stretch=True).set_height(h, stretch=True).move_to((c0 + c1) / 2)
        self.band_edge.put_start_and_end_on(p.c2p(t, self.y0), p.c2p(t, self.y1))
        y = float(np.clip(x, self.y0, self.y1))
        yd = float(np.clip(xd, self.y0, self.y1))
        q0, q1 = p.c2p(max(t - self.tau, self.t0), yd), p.c2p(t, y)
        self.past.move_to(q0)
        self.now.move_to(q1)
        if self.link is not None:
            mid = (q0 + q1) / 2 + 0.35 * UP
            self.link.set_points_smoothly([q0, mid, q1])


class DelayBelt(VGroup):
    """輸送帶：左邊放上去的是現在的 x(t)，走 τ 才到右邊。帶上的曲線就是整段 [t − τ, t]：時滯系統的「狀態」。見檔頭 docstring。"""

    def __init__(self, ts, xs, tau, tracker, width=5.0, height=1.2, ylim=None, center=ORIGIN, color=YELLOW, n=60,
                 names=(r"x(t)", r"x(t-\tau)"), font_size=22, tex=True, **kwargs):
        super().__init__(**kwargs)
        self.ts, self.xs, self.tau, self.tr = np.asarray(ts, float), np.asarray(xs, float), float(tau), tracker
        lo, hi = ylim if ylim is not None else (float(np.min(xs)), float(np.max(xs)))
        self.lo, self.hi = float(lo), float(hi)
        self.w, self.h = float(width), float(height)
        self.origin_dot = Dot(np.array(center, float) if not isinstance(center, np.ndarray) else center, radius=0.01).set_opacity(0)
        c = self.origin_dot.get_center()
        r = 0.16
        L, R = c + self.w / 2 * LEFT, c + self.w / 2 * RIGHT
        y_belt = 0.5 * self.h * DOWN + r * DOWN
        self.rollers = VGroup(*[Circle(radius=r).set_stroke(GREY_A, 2).move_to(p + y_belt) for p in (L, R)])
        self.belt = VGroup(Line(L + y_belt + r * UP, R + y_belt + r * UP), Line(L + y_belt + r * DOWN, R + y_belt + r * DOWN)).set_stroke(GREY_A, 2)
        self.ticks = VGroup()              # 帶子上的刻痕，會跟著走（看得出方向）
        self.n_ticks = 8
        for _ in range(self.n_ticks):
            self.ticks.add(Line(ORIGIN, 0.13 * UP).set_stroke(GREY_B, 1.5))
        self.graph = VMobject().set_stroke(color, 2.5).set_fill(color, 0.22)
        self.n = int(n)
        self.in_dot = Dot(radius=0.08).set_fill(NOW_COLOR, 1).set_stroke(BLACK, 1)
        self.out_dot = Dot(radius=0.08).set_fill(PAST_COLOR, 1).set_stroke(BLACK, 1)
        mk = (lambda s: Tex(s, font_size=font_size)) if tex else (lambda s: zh(s, font_size=font_size))
        self.names = VGroup(mk(names[0]).set_color(NOW_COLOR), mk(names[1]).set_color(PAST_COLOR))
        self.names[0].next_to(L + y_belt, DOWN, buff=0.3)
        self.names[1].next_to(R + y_belt, DOWN, buff=0.3)
        self.add(self.origin_dot, self.rollers, self.belt, self.ticks, self.graph, self.in_dot, self.out_dot, self.names)
        self._y_belt = y_belt
        self._tick()
        self.add_updater(lambda m: m._tick())

    def _y(self, v):
        c = self.origin_dot.get_center()
        s = (np.clip(v, self.lo, self.hi) - self.lo) / max(self.hi - self.lo, 1e-9)
        return c[1] - 0.5 * self.h + s * self.h

    def _tick(self):
        t = _t_now(self.ts, self.tr)
        c = self.origin_dot.get_center()
        s = np.linspace(0.0, 1.0, self.n)
        xv = np.interp(t - s * self.tau, self.ts, self.xs)
        X = c[0] - self.w / 2 + s * self.w
        Y = self._y(xv)
        base = c[1] - 0.5 * self.h
        P = np.column_stack([X, Y, np.zeros(self.n)])
        poly = np.vstack([[X[0], base, 0.0], P, [X[-1], base, 0.0], [X[0], base, 0.0]])
        self.graph.set_points_as_corners(poly)
        self.in_dot.move_to(P[0])
        self.out_dot.move_to(P[-1])
        y = c[1] + self._y_belt[1] + 0.16
        for k, m in enumerate(self.ticks):
            u = (k / self.n_ticks + t / self.tau / 2.0) % 1.0
            m.put_start_and_end_on(np.array([c[0] - self.w / 2 + u * self.w, y, 0.0]), np.array([c[0] - self.w / 2 + u * self.w, y + 0.13, 0.0]))


class RingCavity(VGroup):
    """環形共振腔（示意）：四面鏡子、光點繞圈；繞一圈的時間就是腔的時滯。見檔頭 docstring。"""

    def __init__(self, center=ORIGIN, width=3.6, height=2.2, tracker=None, turns=3.0, color=YELLOW, n_pulse=5, medium=True, font_size=20, **kwargs):
        super().__init__(**kwargs)
        self.origin_dot = Dot(np.array(center, float), radius=0.01).set_opacity(0)
        self.w, self.h, self.turns = float(width), float(height), float(turns)
        c = self.origin_dot.get_center()
        P = [c + np.array([sx * self.w / 2, sy * self.h / 2, 0.0]) for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        self.corners = P
        self.path = VGroup(*[Line(P[i], P[(i + 1) % 4]).set_stroke(GREY_B, 1.5) for i in range(4)])
        self.mirrors = VGroup()
        for p, a in zip(P, (PI / 4, -PI / 4, PI / 4, -PI / 4)):
            self.mirrors.add(Line(p - 0.26 * np.array([math.cos(a), math.sin(a), 0]), p + 0.26 * np.array([math.cos(a), math.sin(a), 0])).set_stroke(WHITE, 4))
        self.medium = VMobject()
        if medium:
            q = (P[0] + P[1]) / 2
            self.medium = Rectangle(width=0.9, height=0.42).move_to(q).set_fill(GREEN_D, 0.5).set_stroke(GREEN_B, 1.5)
        self.input = Arrow(P[0] + 1.1 * LEFT + 0.0 * DOWN, P[0] + 0.12 * LEFT, buff=0, thickness=2.0).set_color(YELLOW)
        self.pulses = VGroup(*[Dot(radius=0.07).set_fill(color, 1 - 0.14 * k).set_stroke(width=0) for k in range(n_pulse)])
        self.add(self.origin_dot, self.path, self.mirrors, self.medium, self.input, self.pulses)
        self.tr = tracker
        self.perim = 2 * (self.w + self.h)
        self._tick()
        if tracker is not None:
            self.add_updater(lambda m: m._tick())

    def at(self, s):
        """沿周長走到比例 s（0–1，由左下角逆時針）的畫面點。"""
        c = self.origin_dot.get_center()
        P = [c + np.array([sx * self.w / 2, sy * self.h / 2, 0.0]) for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        d = (s % 1.0) * self.perim
        for i, L in enumerate((self.w, self.h, self.w, self.h)):
            if d <= L:
                return P[i] + (P[(i + 1) % 4] - P[i]) * d / L
            d -= L
        return P[0]

    def _tick(self):
        v = float(self.tr.get_value()) * self.turns if self.tr is not None else 0.0
        for k, m in enumerate(self.pulses):
            m.move_to(self.at(v - 0.03 * k))


# ====================================================================== 第 13 章：線性離散系統（數學在 ds_maps；用法範例 codes\scenes\l1300_draw_test.py）
BIRTH_COLOR = "#83C167"
SURVIVE_COLOR = "#58C4DD"
HARVEST_COLOR = "#FC6255"
AGE_COLORS = ("#83C167", "#58C4DD", "#C59DF0", "#F0AC5F", "#E07A9F")


class TickStrip(VGroup):
    """時間的格子：0…n 的刻度＋一個一格一格跳的點。見檔頭 docstring。"""

    def __init__(self, n=10, width=10.0, center=ORIGIN, tracker=None, label="n", step=1, font_size=18, color=YELLOW, hop=0.3, continuous=False, **kwargs):
        super().__init__(**kwargs)
        self.n, self.tr, self.hop, self.continuous, self.du = n, tracker, hop, continuous, width / n
        c = np.array(center, float)
        self.line = Line(c + 0.5 * width * LEFT, c + 0.5 * width * RIGHT).set_stroke(GREY_B, 2.5)
        self.ticks = VGroup(*[Line(self.c2p(k) + 0.07 * DOWN, self.c2p(k) + 0.07 * UP).set_stroke(GREY_B, 2) for k in range(0, n + 1)])
        if continuous:
            self.ticks.set_opacity(0)
        self.numbers = VGroup(*[Tex(str(k), font_size=font_size).next_to(self.c2p(k), DOWN, 0.14).set_color(GREY_A) for k in range(0, n + 1, step)])
        self.name = Tex(label, font_size=font_size + 4).next_to(self.c2p(n), RIGHT, 0.2).set_color(GREY_A)
        self.dot = Dot(self.c2p(0), radius=0.09).set_fill(color, 1).set_stroke(WHITE, 1)
        self.add(self.line, self.ticks, self.numbers, self.name, self.dot)
        self._tick()
        if tracker is not None:
            self.add_updater(lambda m: m._tick())

    def c2p(self, k):
        return self.line.get_start() + float(k) * self.du * RIGHT

    def k(self):
        return int(round(float(self.tr.get_value()) * self.n)) if self.tr is not None else 0

    def _tick(self):
        s = float(np.clip(self.tr.get_value(), 0, 1)) * self.n if self.tr is not None else 0.0
        if self.continuous:
            self.dot.move_to(self.c2p(s))
            return
        i = min(int(s), self.n - 1)
        u = s - i
        self.dot.move_to(self.c2p(i + smooth(u)) + self.hop * 4 * u * (1 - u) * UP)


class Stems(VGroup):
    """StemPlot.stems 回傳的物件：.lines、.dots、.link；tracker 0→1 一根一根出現。"""

    def __init__(self, plot, ns, xs, color=YELLOW, tracker=None, radius=0.05, width=2.5, link=False, link_width=1.2, **kwargs):
        super().__init__(**kwargs)
        ns, xs = np.asarray(ns, float), np.asarray(xs, float)
        self.tr, self.N = tracker, len(ns)
        lo, hi = plot.x_range
        self.ok = (xs >= lo) & (xs <= hi)
        F = _affine(plot)
        self.base = F(ns, 0 * ns)
        self.tip = F(ns, np.clip(xs, lo, hi))
        self.lines = VMobject().set_stroke(color, width).set_fill(opacity=0)
        self.link = VMobject().set_stroke(color, link_width, 0.55 if link else 0).set_fill(opacity=0)
        self.has_link = link
        self.dots = VGroup(*[Dot(q, radius=radius).set_fill(color, 1).set_stroke(width=0) for q in self.tip])
        self.add(self.link, self.lines, self.dots)
        self.k_now = -1
        self._tick()
        if tracker is not None:
            self.add_updater(lambda m: m._tick())

    def k(self):
        return max(self.k_now, 0)

    def _tick(self):
        k = self.N - 1 if self.tr is None else _tr_k(self.tr, self.N - 1)
        if k == self.k_now:
            return
        self.k_now = k
        self.lines.set_points(_raw_segments(self.base[: k + 1], self.tip[: k + 1]))
        if self.has_link and k >= 1:
            self.link.set_points(_raw_polylines([self.tip[: k + 1]]))
        for j, d in enumerate(self.dots):
            d.set_fill(opacity=1.0 if (j <= k and self.ok[j]) else 0.0)


class StemPlot(TimeSeries):
    """離散時間圖：橫軸 n、每個整數一根針。y_range 要含 0。見檔頭 docstring。"""

    def __init__(self, n_max=10, y_range=(0, 10), width=6.0, height=3.0, n_step=1, y_step=2, label="x_n", font_size=18, numbers=True, **kwargs):
        super().__init__(t_max=n_max, x_range=y_range, width=width, height=height, t_step=n_step, x_step=y_step, label=label, font_size=font_size, numbers=numbers, **kwargs)
        self.axis_labels[0].become(Tex("n", font_size=font_size + 2).move_to(self.axis_labels[0]).set_color(GREY_A))
        self.axis_labels[1].next_to(self.c2p(0, y_range[1]), UP, 0.1)

    def stems(self, ns, xs, color=YELLOW, tracker=None, radius=0.05, width=2.5, link=False, link_width=1.2):
        return Stems(self, ns, xs, color=color, tracker=tracker, radius=radius, width=width, link=link, link_width=link_width)


class AgeBars(VGroup):
    """年齡長條：frames (K+1, n)，tracker 0→1 走完 K 期（相鄰兩期之間平滑內插）。見檔頭 docstring。"""

    def __init__(self, frames, tracker=None, y_max=None, names=None, colors=AGE_COLORS, width=5.0, height=2.6, share=False, number=True, decimals=0,
                 font_size=20, center=ORIGIN, bar_frac=0.62, **kwargs):
        super().__init__(**kwargs)
        A = np.atleast_2d(np.asarray(frames, float))
        if share:
            A = A / A.sum(axis=1, keepdims=True)
        self.A, self.K, self.n, self.tr = A, len(A) - 1, A.shape[1], tracker
        self.y_max = float(y_max) if y_max else nice_max(float(A.max()))
        self.h, self.slot, self.bw = height, width / self.n, bar_frac * width / self.n
        c = np.array(center, float)
        self.base = Line(c + 0.5 * width * LEFT + 0.5 * height * DOWN, c + 0.5 * width * RIGHT + 0.5 * height * DOWN).set_stroke(GREY_B, 2.5)
        self.bars = VGroup(*[VMobject().set_fill(colors[i % len(colors)], 0.85).set_stroke(WHITE, 1) for i in range(self.n)])
        self.number = number
        self.numbers = VGroup()
        if number:
            self.numbers = VGroup(*[DecimalNumber(0, num_decimal_places=decimals, font_size=font_size, group_with_commas=False).set_color(WHITE) for _ in range(self.n)])
        names = names if names is not None else [f"{i + 1}" for i in range(self.n)]
        self.names = VGroup(*[zh(str(s), font_size=font_size).next_to(self.c2p(i, 0), DOWN, 0.12).set_color(GREY_A) for i, s in enumerate(names)])
        self.add(self.bars, self.base, self.numbers, self.names)
        self._tick()
        if tracker is not None:
            self.add_updater(lambda m: m._tick())

    def c2p(self, i, y):
        """第 i 類（0 起）長條的中線上、高度 y 的畫面點。"""
        return self.base.get_start() + (i + 0.5) * self.slot * RIGHT + min(float(y), self.y_max) / self.y_max * self.h * UP

    def s(self):
        return float(np.clip(self.tr.get_value(), 0, 1)) * self.K if self.tr is not None else 0.0

    def k(self):
        return int(round(self.s()))

    def value(self):
        s = self.s()
        if self.K == 0:
            return self.A[0].copy()
        i = min(int(s), self.K - 1)
        return self.A[i] + (self.A[i + 1] - self.A[i]) * smooth(s - i)

    def set_frame(self, x):
        for i, (b, v) in enumerate(zip(self.bars, x)):
            p, q = self.c2p(i, 0), self.c2p(i, max(float(v), 1e-4 * self.y_max))
            w = 0.5 * self.bw * RIGHT
            b.set_points_as_corners([p - w, q - w, q + w, p + w, p - w])
            if self.number:
                self.numbers[i].set_value(float(v))
                self.numbers[i].next_to(q, UP, 0.07)
        return self

    def _tick(self):
        self.set_frame(self.value())

    def slab(self, i, y0, y1, color=HARVEST_COLOR, opacity=0.8):
        """第 i 類長條上 y0 到 y1 的一塊（捕走的部分）；靜態 Rectangle，自己 add。"""
        p, q = self.c2p(i, y0), self.c2p(i, y1)
        return Rectangle(width=self.bw, height=max(q[1] - p[1], 1e-3)).move_to(0.5 * (p + q)).set_fill(color, opacity).set_stroke(WHITE, 1)


def _num_tex(v):
    """1 → "1"、0.25 → "0.25"、Fraction(1, 3) → r"\\frac13"。"""
    if hasattr(v, "denominator") and getattr(v, "denominator") != 1 and not isinstance(v, float):
        return rf"\frac{{{v.numerator}}}{{{v.denominator}}}"
    return f"{float(v):g}"


class LifeCycle(VGroup):
    """生命週期圖：每個年齡類一個圈，往右的箭頭是存活、往左的弧是生育。見檔頭 docstring。"""

    def __init__(self, b, c, center=ORIGIN, gap=2.2, radius=0.4, names=None, b_tex=None, c_tex=None, font_size=22, colors=AGE_COLORS, bend=1.1, **kwargs):
        super().__init__(**kwargs)
        n = len(b)
        cen = np.array(center, float)
        self.nodes = VGroup()
        self.P = [cen + (k - (n - 1) / 2) * gap * RIGHT for k in range(n)]
        names = names if names is not None else [f"{k + 1}" for k in range(n)]
        for k, p in enumerate(self.P):
            self.nodes.add(Circle(radius=radius).move_to(p).set_stroke(colors[k % len(colors)], 3).set_fill(colors[k % len(colors)], 0.25))
        self.names = VGroup(*[zh(str(s), font_size=font_size).move_to(p) for s, p in zip(names, self.P)])
        self.survive, self.c_labels, self.births, self.b_labels = VGroup(), VGroup(), VGroup(), VGroup()
        self.paths = []
        for k, ci in enumerate(c):
            A, B = self.P[k] + radius * RIGHT, self.P[k + 1] + radius * LEFT
            self.survive.add(Arrow(A, B, buff=0.04, thickness=2.5).set_color(SURVIVE_COLOR))
            s = c_tex[k] if c_tex else _num_tex(ci)
            self.c_labels.add(Tex(s, font_size=font_size).next_to(0.5 * (A + B), DOWN, 0.1).set_color(SURVIVE_COLOR))
            self.paths.append(("c", np.array([A + t * (B - A) for t in np.linspace(0, 1, 30)])))
        for k, bi in enumerate(b):
            if bi == 0:
                continue
            if k == 0:
                A, B = self.P[0] + radius * (0.5 * RIGHT + 0.85 * UP), self.P[0] + radius * (0.5 * LEFT + 0.85 * UP)
                ang = 1.5 * PI
            else:
                A, B = self.P[k] + radius * UP, self.P[0] + radius * UP
                ang = bend
            arc = ArcBetweenPoints(A, B, angle=ang)
            self.paths.append(("b", np.array([arc.pfp(t) for t in np.linspace(0, 1, 40)])))
            self.births.add(ArcBetweenPoints(A, B, angle=ang, stroke_color=BIRTH_COLOR, stroke_width=3).add_tip(width=0.17, length=0.2))
            s = b_tex[k] if b_tex else _num_tex(bi)
            self.b_labels.add(Tex(s, font_size=font_size).next_to(arc.pfp(0.5), UP, 0.08).set_color(BIRTH_COLOR))
        self.add(self.nodes, self.names, self.survive, self.c_labels, self.births, self.b_labels)

    def pulse(self, tracker, which="bc", radius=0.07):
        """沿箭頭跑的小點（tracker 0→1 跑一趟、頭尾淡）：which "b" 生育、"c" 存活、"bc" 全部 -> VGroup，自己 add；淡出前 clear_updaters。"""
        out = VGroup()
        for kind, P in self.paths:
            if kind not in which:
                continue
            d = Dot(P[0], radius=radius).set_fill(BIRTH_COLOR if kind == "b" else SURVIVE_COLOR, 0).set_stroke(WHITE, 0.5, 0)

            def mover(P):
                def up(m):
                    s = float(np.clip(tracker.get_value(), 0, 1))
                    m.move_to(P[int(round(s * (len(P) - 1)))])
                    a = min(1.0, 8 * s, 8 * (1 - s))
                    m.set_fill(opacity=a).set_stroke(opacity=a)
                return up
            d.add_updater(mover(P))
            out.add(d)
        return out


class PowerPair(VGroup):
    """一對共軛的 kλ^t、k̄λ̄^t 在複數平面上轉：兩隻手的和永遠在實軸上，整數 t 就是 x_n。見檔頭 docstring。"""

    def __init__(self, plane, k, lam, n_max, tracker, colors=(STABLE_COLOR, UNSTABLE_COLOR), sum_color=YELLOW, width=3.5, radius=0.07, marks=True, **kwargs):
        super().__init__(**kwargs)
        self.plane, self.tr, self.n_max = plane, tracker, n_max
        self.k_c, self.r, self.th = complex(k), abs(lam), cmath_phase(lam)
        self.arms = VGroup(*[Line(plane.c2p(0, 0), plane.c2p(1, 0)).set_stroke(col, width) for col in colors])
        self.heads = VGroup(*[Dot(radius=radius).set_fill(col, 1).set_stroke(WHITE, 1) for col in colors])
        self.sum_dot = Dot(radius=radius + 0.02).set_fill(sum_color, 1).set_stroke(WHITE, 1)
        self.marks = VGroup()
        self.vals = [self.z(float(n)).real * 2 for n in range(n_max + 1)]
        if marks:
            self.marks = VGroup(*[Dot(plane.c2p(v, 0), radius=0.045).set_fill(sum_color, 0).set_stroke(width=0) for v in self.vals])
        self.add(self.arms, self.marks, self.heads, self.sum_dot)
        self._tick()
        self.add_updater(lambda m: m._tick())

    def t(self):
        return float(np.clip(self.tr.get_value(), 0, 1)) * self.n_max

    def z(self, t):
        return self.k_c * self.r ** t * complex(math.cos(self.th * t), math.sin(self.th * t))

    def x_now(self):
        return 2 * self.z(self.t()).real

    def _tick(self):
        t = self.t()
        z = self.z(t)
        o = self.plane.c2p(0, 0)
        for j, w in enumerate((z, z.conjugate())):
            q = self.plane.c2p(w.real, w.imag)
            self.arms[j].put_start_and_end_on(o, q) if abs(w) > 1e-6 else None
            self.heads[j].move_to(q)
        self.sum_dot.move_to(self.plane.c2p(2 * z.real, 0))
        k = int(t + 1e-9)
        for j, d in enumerate(self.marks):
            d.set_fill(opacity=1.0 if j <= k else 0.0)


def cmath_phase(z):
    z = complex(z)
    return math.atan2(z.imag, z.real)


def root_marks(disk, roots, labels=None, font_size=20, radius=0.085, tol=1e-9, side=None):
    """倍率盤上的根：|λ| < 1 藍、> 1 紅、= 1 黃。labels 是 Tex 字串（或 None）；side 是標籤方向串列（預設上半 UP、下半 DOWN、實軸 UP）。-> VGroup(.dots, .labels)。先放好 disk。"""
    out = VGroup()
    out.dots, out.labels = VGroup(), VGroup()
    for j, z in enumerate(roots):
        z = complex(z)
        a = abs(z)
        col = SADDLE_COLOR if abs(a - 1) < tol else (STABLE_COLOR if a < 1 else UNSTABLE_COLOR)
        d = Dot(disk.c2p(z.real, z.imag), radius=radius).set_fill(col, 1).set_stroke(WHITE, 1.5)
        out.dots.add(d)
        if labels is not None and labels[j]:
            direc = side[j] if side is not None else (DOWN if z.imag < -1e-9 else UP)
            out.labels.add(Tex(labels[j], font_size=font_size).next_to(d, direc, 0.08).set_color(col))
    out.add(out.dots, out.labels)
    return out


def disk_shade(disk, color=STABLE_COLOR, opacity=0.14):
    """把單位圓內塗淡色（穩定區）-> VMobject，自己 add。先放好 disk。"""
    return disk.circle_at(1.0, color, 0).set_fill(color, opacity).set_stroke(width=0)


FOLD_COLORS = ("#58C4DD", "#83C167", "#FFD54F", "#FF8A65")      # 第 14 章：FoldBar 的分色（藍、綠、黃、橘）


class FoldBar(VGroup):
    """一條線段拉長再摺回來（帳篷、μ = 2）：P 是 D14.fold_frames() 的 (F, n, 2) 資料座標，tracker 0→1 走完。見檔頭 docstring。"""

    def __init__(self, owner, P, tracker, colors=FOLD_COLORS, radius=0.016, sticks=1, gap=0.05, **kwargs):
        super().__init__(**kwargs)
        P = np.array(P, float)
        self.clouds = VGroup()
        n, m = P.shape[1], len(colors)
        for j, c in enumerate(colors):
            a, b = j * n // m, (j + 1) * n // m
            Q = P[:, a:b].copy()
            Q[..., 1] += j * gap                        # 每色一層，摺完看得到每一色都攤到整段上
            self.clouds.add(PointCloud2D.from_points(owner, np.transpose(Q, (1, 0, 2)), tracker=tracker, color=c, radius=radius, sticks=sticks))
        self.add(self.clouds)


class NumTable(VGroup):
    """小表：rows 是字串的二維串列；含中文的格子用 zh，其餘用 Tex（raw string）。見檔頭 docstring。"""

    def __init__(self, rows, head=None, font_size=24, col_w=None, row_h=0.44, center=ORIGIN, head_color=GREY_B, color=WHITE, **kwargs):
        super().__init__(**kwargs)

        def cell(s, c):
            s = str(s)
            m = zh(s, font_size=font_size) if any(ord(ch) > 0x2E7F for ch in s) else Tex(s, font_size=font_size)
            return m.set_color(c)
        table = ([list(head)] if head else []) + [list(r) for r in rows]
        self.has_head = bool(head)
        grid = [[cell(s, head_color if (head and i == 0) else color) for s in r] for i, r in enumerate(table)]
        nc = max(len(r) for r in table)
        w = [max([r[j].get_width() for r in grid if j < len(r)] + [0.1]) + 0.36 for j in range(nc)] if col_w is None else list(col_w)
        x0 = -sum(w) / 2
        for i, r in enumerate(grid):
            x = x0
            for j, m in enumerate(r):
                m.move_to(np.array([x + w[j] / 2, -i * row_h, 0.0]))
                x += w[j]
        self.grid = grid
        self.rows_g = VGroup(*[VGroup(*r) for r in grid])
        self.add(self.rows_g)
        self.rule = None
        if head:
            y = -0.5 * row_h
            self.rule = Line(np.array([x0, y, 0.0]), np.array([x0 + sum(w), y, 0.0])).set_stroke(GREY_C, 1.5)
            self.add(self.rule)
        self.move_to(center)

    def row(self, i):
        """第 i 列（不含表頭，0 起）。"""
        return self.rows_g[i + (1 if self.has_head else 0)]

    def cell(self, i, j):
        return self.grid[i + (1 if self.has_head else 0)][j]

    def mark(self, i, color=YELLOW):
        return self.row(i).set_color(color)


def kink_curve(owner, xs, ys, color=STRIKE_COLOR, width=3):
    """折線（D14.tent_kinks 的折點）-> VMobject：折點精確，不靠取樣；owner 有 c2p。先放好 owner。"""
    m = VMobject().set_stroke(color, width).set_fill(opacity=0)
    m.set_points_as_corners(_affine(owner)(np.asarray(xs, float), np.asarray(ys, float)))
    return m


def hist_bars(owner, edges, heights, color=STABLE_COLOR, opacity=0.6, y0=0.0, width=1.0):
    """直方圖：edges 長度 n+1、heights 長度 n（資料座標）-> VGroup 的 Polygon，自己 add；超出框的高度要自己先截。"""
    F = _affine(owner)
    out = VGroup()
    for i in range(len(heights)):
        a, b, h = float(edges[i]), float(edges[i + 1]), float(heights[i])
        p = F(np.array([a, b, b, a]), np.array([y0, y0, h, h]))
        out.add(Polygon(*p).set_fill(color, opacity).set_stroke(color, width))
    return out


def span_bands(owner, spans, y0, y1, color=UNSTABLE_COLOR, opacity=0.18):
    """時間序列上的色帶：spans = [(n0, n1), …]（資料座標的橫軸區段）-> VGroup，自己 add；owner 有 c2p（TimeSeries、StemPlot、DataBox）。"""
    F = _affine(owner)
    out = VGroup()
    for a, b in spans:
        p = F(np.array([a, b, b, a], float), np.array([y0, y0, y1, y1], float))
        out.add(Polygon(*p).set_fill(color, opacity).set_stroke(width=0))
    return out


# ---------------------------------------------------------------- 第 15 章：碎形（像素圖，不是證明）
FRAC_VERSION = 2
FRAC_CACHE = Path(__file__).resolve().parent / "cache" / "frac"     # git 不追蹤（lynch_ds：codes/utils/cache/）
INSIDE_COLOR = "#2B5F8E"                                            # 沒逃的點（和倍率盤的「裡面」同一族藍）
BASIN_COLORS = ("#58C4DD", "#FC6255", "#FFE66D")                    # 牛頓法三個根的吸引域
_FRAC_STOPS = ((0.0, "#1C1C1E"), (0.22, "#2E1A22"), (0.48, "#7A2533"), (0.72, "#FC6255"), (0.88, "#FFB35C"), (1.0, "#FFE66D"))


def _maps():
    try:                                # lynch_ds：codes/utils/
        from . import ds_maps as M
    except ImportError:                 # combkit：combkit/draw/
        from .. import ds_maps as M  # type: ignore
    return M


def _hex_rgb(c):
    return np.array([int(c[i:i + 2], 16) for i in (1, 3, 5)], float)


def frac_rgba(E, S, spec=None, palette="disk"):
    """(E, S) -> (H, W, 4) uint8。palette：disk（沒逃藍、外面由暗到紅到黃）、newton（E 是根的編號，越慢越暗，−1 黑）、bookiter（Program 15d 的 (i%4·64, i%8·32, i%16·16)）。spec 有 upto 時畫 K_n（裡面藍、外面透明）。"""
    H, W = E.shape
    out = np.zeros((H, W, 4), np.uint8)
    out[..., 3] = 255
    if spec is not None and spec.get("upto") is not None:
        K = (E < 0) | (E > spec["upto"])
        out[..., :3] = _hex_rgb(INSIDE_COLOR).astype(np.uint8)
        out[..., 3] = 255 * K
        return out
    if palette == "bookiter":
        I = E.astype(int)
        out[..., 0], out[..., 1], out[..., 2] = I % 4 * 64, I % 8 * 32, I % 16 * 16
        return out
    if palette == "newton":
        base = np.array([_hex_rgb(c) for c in BASIN_COLORS])[np.maximum(E, 0)]
        rgb = base * (0.34 + 0.66 * np.exp(-np.asarray(S, float) / 12))[..., None]
        rgb[E < 0] = 0
        out[..., :3] = rgb.astype(np.uint8)
        return out
    s0 = float(S[E >= 0].min()) if (E >= 0).any() else 0.0        # 減掉這張圖最小的步數：放大時外面不會整片變亮
    t = np.clip(np.log1p(np.maximum(S - s0, 0)) / np.log1p(60.0), 0, 1) ** 1.25
    xs = [q[0] for q in _FRAC_STOPS]
    rgb = np.stack([np.interp(t, xs, [_hex_rgb(q[1])[k] for q in _FRAC_STOPS]) for k in range(3)], axis=-1)
    rgb[E < 0] = _hex_rgb(INSIDE_COLOR)
    out[..., :3] = rgb.astype(np.uint8)
    return out


def _save_png(path, rgba):
    """先寫暫存檔再換名：幾個場景同時算同一張圖不會互相蓋到一半。"""
    import os
    from PIL import Image
    FRAC_CACHE.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.stem}_{os.getpid()}.tmp.png")
    Image.fromarray(rgba, "RGBA").save(tmp)
    try:
        os.replace(tmp, path)
    except PermissionError:
        if not path.exists():
            raise
        tmp.unlink(missing_ok=True)


def frac_png(spec, palette="disk"):
    """D15.frac_spec 的 dict -> PNG 路徑（檔名是 spec＋palette 的雜湊，放 FRAC_CACHE；已存在就不算）。"""
    import hashlib
    import json
    key = hashlib.sha1(json.dumps([FRAC_VERSION, palette, spec], sort_keys=True).encode()).hexdigest()[:20]
    path = FRAC_CACHE / f"{key}.png"
    if not path.exists():
        E, S = _maps().frac_data(spec)
        _save_png(path, frac_rgba(E, S, spec, palette))
    return str(path)


class FracImage(ScatterImage):
    """一張碎形（像素圖）貼在 owner 的框上；ScatterImage 的子類別（.reveal、tracker 由左往右揭開都一樣）。見檔頭 docstring。"""

    def __init__(self, owner, spec=None, palette="disk", tracker=None, rgba=None, check_box=True, **kwargs):
        import hashlib
        (x0, x1), (y0, y1) = owner.box
        p0, p1 = np.array(owner.c2p(x0, y0), float), np.array(owner.c2p(x1, y1), float)
        w, h = p1[0] - p0[0], p1[1] - p0[1]
        if spec is not None and check_box:
            b = spec["box"]
            assert max(abs(b[0][0] - x0), abs(b[0][1] - x1), abs(b[1][0] - y0), abs(b[1][1] - y1)) < 1e-9, (b, owner.box)
        if spec is not None:
            path = frac_png(spec, palette)
        else:
            rgba = np.asarray(rgba, np.uint8)
            path = FRAC_CACHE / (hashlib.sha1(rgba.tobytes()).hexdigest()[:20] + ".png")
            if not path.exists():
                _save_png(path, rgba)
        ImageMobject.__init__(self, str(path), **kwargs)
        self.set_width(float(w), stretch=True)
        self.set_height(float(h), stretch=True)
        self.move_to((p0 + p1) / 2)
        self.left_x, self.full_w, self.tr = float(p0[0]), float(w), tracker
        self.n_points = 0
        if tracker is not None:
            self.add_updater(lambda m: m.reveal(float(tracker.get_value())))
            self.reveal(float(tracker.get_value()))


def frac_flip(owner, specs, tracker, palette="disk", crossfade=True, fade=None, check_box=True):
    """一串 frac_spec -> FrameFlip（tracker 0→1 換幀）：c 沿路走、放大、K_n。幀數 ≤ 90（每幀一張貼圖）。check_box=False：放大（每幀的 box 不同，owner 只是個框）。"""
    assert len(specs) <= 90, len(specs)
    return FrameFlip([FracImage(owner, s, palette, check_box=check_box) for s in specs], tracker, crossfade, fade)


def track_dot(owner, z, tracker, color=YELLOW, radius=0.08, trail=True, trail_width=1.8, trail_color=GREY_A):
    """z (N,) complex，owner 的資料座標：tracker 0→1 走（線性內插）-> VGroup(.trail, .dot)。先放好 owner；淡出前 clear_updaters。MultiplierDisk 也可以當 owner（一個點用這個，不用 track 的兩欄）。"""
    z = np.asarray(z, complex)
    N = len(z) - 1
    S = _affine(owner)(z.real, z.imag)

    def where():
        s = min(max(float(tracker.get_value()), 0.0), 1.0) * N
        i = min(int(s), N - 1)
        return S[i] + (s - i) * (S[i + 1] - S[i]), i

    out = VGroup()
    if trail:
        v = VMobject().set_stroke(trail_color, trail_width, 0.8).set_fill(opacity=0)

        def up(m):
            p, i = where()
            if i >= 1:
                m.set_points(_raw_polylines([np.vstack([S[: i + 1], p])]))
                m.set_stroke(opacity=0.8)
            else:
                _set_raw(m, None, 0.0)
        up(v)
        v.add_updater(up)
        out.add(v)
        out.trail = v
    d = Dot(S[0], radius=radius).set_fill(color, 1).set_stroke(WHITE, 1.5)
    d.add_updater(lambda m: m.move_to(where()[0]))
    d.update()
    out.add(d)
    out.dot = d
    return out


class OrbitPath(VGroup):
    """複數平面上一步一步走的軌道：點＋折線，走出 owner 的框就停。見檔頭 docstring。"""

    def __init__(self, owner, z, tracker=None, color=WHITE, radius=0.05, width=1.8, head=YELLOW, **kwargs):
        super().__init__(**kwargs)
        z = np.asarray(z, complex)
        (x0, x1), (y0, y1) = owner.box
        ok = np.isfinite(z) & (z.real >= x0) & (z.real <= x1) & (z.imag >= y0) & (z.imag <= y1)
        n = int(np.argmin(ok)) if not ok.all() else len(z)
        assert 1 <= n <= 60, n
        self.z, self.tr, self._k = z[:n], tracker, None
        self.P = _affine(owner)(self.z.real, self.z.imag)
        self.line = VMobject().set_stroke(color, width, 0.8).set_fill(opacity=0)
        self.dots = VGroup(*[Dot(p, radius=radius).set_fill(color, 1).set_stroke(width=0) for p in self.P])
        self.dots[0].set_fill(head, 1)
        self.add(self.line, self.dots)
        self._tick(self)
        if tracker is not None:
            self.add_updater(lambda m: m._tick(m))

    def k(self):
        return len(self.P) - 1 if self.tr is None else int(round(min(max(float(self.tr.get_value()), 0.0), 1.0) * (len(self.P) - 1)))

    def _tick(self, m):
        k = self.k()
        if k == self._k:
            return self
        self._k = k
        for i, d in enumerate(self.dots):
            d.set_opacity(1.0 if i <= k else 0.0)
        if k >= 1:
            self.line.set_points(_raw_polylines([self.P[: k + 1]]))
            self.line.set_stroke(opacity=0.8)
        else:
            _set_raw(self.line, None, 0.0)
        return self


def poly_lines(owner, runs, color=GREY_B, width=1.2, opacity=0.8):
    """很多條折線一條 VMobject：runs 是 (n,2) 或 complex (n,) 的串列（心臟線上的環與射線）。先放好 owner。"""
    F = _affine(owner)
    rr = []
    for r in runs:
        r = np.asarray(r)
        rr.append(F(r.real, r.imag) if np.iscomplexobj(r) else F(r[:, 0], r[:, 1]))
    m = VMobject().set_stroke(color, width, opacity).set_fill(opacity=0)
    m.set_points(_raw_polylines(rr))
    return m


def box_rect(owner, xlim, ylim, color=YELLOW, width=2):
    """資料座標的矩形框（要放大的地方）。"""
    F = _affine(owner)
    p = F(np.array([xlim[0], xlim[1], xlim[1], xlim[0]], float), np.array([ylim[0], ylim[0], ylim[1], ylim[1]], float))
    return Polygon(*p).set_fill(opacity=0).set_stroke(color, width)


# ====================================================================== 第 16 章：電磁波與光學共振腔（數學在 ds_apps；用法範例 codes\scenes\l1600_draw_test.py）
UP_COLOR = "#FC6255"
DOWN_COLOR = "#58C4DD"


class PhasorWave(VGroup):
    """轉的複數箭頭＋往右走的波（波＝箭頭的虛部）。見檔頭 docstring。"""

    def __init__(self, center=ORIGIN, radius=1.0, length=6.0, tracker=None, turns=2.0, waves=2.0, color=YELLOW, wave_color=STABLE_COLOR, gap=0.6, n=240, **kwargs):
        super().__init__(**kwargs)
        self.origin_dot = Dot(np.array(center, float), radius=0.01).set_opacity(0)
        self.r, self.L, self.gap, self.tr, self.turns = float(radius), float(length), float(gap), tracker, float(turns)
        self.k = TAU * float(waves) / self.L
        self.xs = np.linspace(0, self.L, n)
        c = self.origin_dot.get_center()
        x0 = c + (self.r + self.gap) * RIGHT
        self.circle = Circle(radius=self.r).move_to(c).set_stroke(GREY_B, 2)
        self.cross = VGroup(Line(c + (self.r + 0.15) * LEFT, c + (self.r + 0.15) * RIGHT), Line(c + (self.r + 0.15) * DOWN, c + (self.r + 0.15) * UP)).set_stroke(GREY_C, 1.2)
        self.axis = Line(x0, x0 + self.L * RIGHT).set_stroke(GREY_C, 1.5)
        self.arm = Line(c, c + self.r * RIGHT).set_stroke(color, 4)
        self.tip = Dot(c + self.r * RIGHT, radius=0.07).set_fill(color, 1).set_stroke(WHITE, 1)
        self.link = Line(c + self.r * RIGHT, x0).set_stroke(GREY_A, 1.5, 0.6)
        self.wave = VMobject().set_stroke(wave_color, 3).set_fill(opacity=0)
        self.add(self.origin_dot, self.cross, self.circle, self.axis, self.wave, self.link, self.arm, self.tip)
        self._tick()
        if tracker is not None:
            self.add_updater(lambda m: m._tick())

    def theta(self):
        return TAU * self.turns * (float(self.tr.get_value()) if self.tr is not None else 0.0)

    def _tick(self):
        th = self.theta()
        c = self.origin_dot.get_center()
        x0 = c + (self.r + self.gap) * RIGHT
        p = c + self.r * np.array([math.cos(th), math.sin(th), 0.0])
        self.arm.put_start_and_end_on(c, p)
        self.tip.move_to(p)
        self.link.put_start_and_end_on(p, x0 + self.r * math.sin(th) * UP)
        ys = self.r * np.sin(th - self.k * self.xs)
        self.wave.set_points_as_corners(np.column_stack([x0[0] + self.xs, x0[1] + ys, 0 * ys]))
        return self


class FiberRing(VGroup):
    """圖 16.9 的光纖環（示意）。見檔頭 docstring。"""

    def __init__(self, center=ORIGIN, radius=1.2, tracker=None, turns=3.0, color=YELLOW, n_pulse=5, level=None, labels=True, font_size=22, bus=2.2, **kwargs):
        super().__init__(**kwargs)
        self.origin_dot = Dot(np.array(center, float), radius=0.01).set_opacity(0)
        self.R, self.tr, self.turns, self.level = float(radius), tracker, float(turns), level
        c = self.origin_dot.get_center()
        yb = c[1] - self.R - 0.16
        self.ring = Circle(radius=self.R).move_to(c).set_stroke(color, 4, 0.9)
        self.fiber = Line(np.array([c[0] - self.R - bus, yb, 0]), np.array([c[0] + self.R + bus, yb, 0])).set_stroke(GREY_A, 4)
        self.coupler = Rectangle(width=1.0, height=0.5).move_to(np.array([c[0], yb + 0.06, 0])).set_fill(GREY_E, 0.85).set_stroke(GREY_B, 1.5)
        self.ratio = Tex(r"\kappa:1-\kappa", font_size=font_size - 4).set_color(GREY_A).next_to(self.coupler, DOWN, 0.1)
        self.inp = Arrow(np.array([c[0] - self.R - bus, yb + 0.28, 0]), np.array([c[0] - self.R - bus + 1.0, yb + 0.28, 0]), buff=0, thickness=2.0).set_color(YELLOW)
        self.out = Arrow(np.array([c[0] + self.R + bus - 1.0, yb + 0.28, 0]), np.array([c[0] + self.R + bus, yb + 0.28, 0]), buff=0, thickness=2.0).set_color(GREY_A)
        self.names = VGroup()
        if labels:
            for tex, where, d in ((r"E_{\mathrm{in}}", self.inp.get_center(), UP), (r"E_{\mathrm{out}}", self.out.get_center(), UP),
                                  (r"E_1", self.at(0.15), RIGHT), (r"E_2", self.at(0.85), LEFT)):
                self.names.add(Tex(tex, font_size=font_size).set_color(WHITE).next_to(where, d, 0.12))
        self.pulses = VGroup(*[Dot(radius=0.07).set_fill(color, 1 - 0.15 * k).set_stroke(width=0) for k in range(n_pulse)])
        self.add(self.origin_dot, self.fiber, self.ring, self.coupler, self.ratio, self.inp, self.out, self.names, self.pulses)
        self._tick()
        if tracker is not None or level is not None:
            self.add_updater(lambda m: m._tick())

    def at(self, s):
        """環上周長比例 s（0 在耦合器（最下面），逆時針）的畫面點。"""
        c = self.origin_dot.get_center()
        a = -PI / 2 + TAU * s
        return c + self.R * np.array([math.cos(a), math.sin(a), 0.0])

    def _tick(self):
        v = float(self.tr.get_value()) * self.turns if self.tr is not None else 0.0
        for k, m in enumerate(self.pulses):
            m.move_to(self.at(v - 0.035 * k))
        if self.level is not None:
            lv = min(max(float(self.level()), 0.0), 1.0)
            self.ring.set_stroke(opacity=0.25 + 0.75 * lv)
        return self


def branch_curves(owner, pts, stable, color=STABLE_COLOR, unstable_color=UNSTABLE_COLOR, width=3.0):
    """一條曲線：stable 為真的段實線、假的段虛線 -> VGroup(.solid, .dashed)。先放好 owner；超出框的點截掉。"""
    pts = np.asarray(pts, float)
    stable = np.asarray(stable, bool)
    (x0, x1), (y0, y1) = owner.box
    inb = (pts[:, 0] >= x0 - 1e-9) & (pts[:, 0] <= x1 + 1e-9) & (pts[:, 1] >= y0 - 1e-9) & (pts[:, 1] <= y1 + 1e-9)
    P = _affine(owner)(pts[:, 0], pts[:, 1])
    solid = VMobject().set_stroke(color, width).set_fill(opacity=0)
    runs = _mask_runs(P, stable & inb)
    _set_raw(solid, _raw_polylines(runs) if runs else None, 1.0)
    dashed = VMobject().set_stroke(unstable_color, width * 0.8).set_fill(opacity=0)
    segs_a, segs_b = [], []
    for r in _mask_runs(P, (~stable) & inb):
        A, B, _ = _dash_runs(r)
        segs_a.append(A)
        segs_b.append(B)
    if segs_a and sum(len(a) for a in segs_a):
        _set_raw(dashed, _raw_segments(np.vstack(segs_a), np.vstack(segs_b)), 1.0)
    else:
        _set_raw(dashed, None, 0.0)
    out = VGroup(solid, dashed)
    out.solid, out.dashed = solid, dashed
    return out


# ====================================================================== 第 17 章：碎形與多重碎形（數學在 ds_maps；用法範例 codes\scenes\l1700_draw_test.py）
FRACTAL_COLOR = "#FFD166"       # 碎形本身（線、點）
WEIGHT_COLOR = "#F0AC5F"        # 多重碎形的重量（長條、影像）
CELL_COLOR = "#58C4DD"          # 盒計數數到的格子


def _xy(pts):
    pts = np.asarray(pts)
    if np.iscomplexobj(pts):
        return pts.real.astype(float), pts.imag.astype(float)
    return pts[:, 0].astype(float), pts[:, 1].astype(float)


def fill_poly(owner, pts, color=FRACTAL_COLOR, opacity=0.5, stroke=1.5, stroke_color=None):
    """一個閉多邊形（資料座標 (n,2) 或 complex，不抽樣，n ≤ 2600）-> VMobject（填色＋邊線）。先放好 owner。"""
    x, y = _xy(pts)
    assert len(x) <= 2600, len(x)
    P = _affine(owner)(np.append(x, x[0]), np.append(y, y[0]))
    m = VMobject().set_points_as_corners(P)
    return m.set_fill(color, opacity).set_stroke(stroke_color or color, stroke)


def poly_fill(owner, polys, color=FRACTAL_COLOR, opacity=0.7, stroke=0.0, merge=True):
    """很多個閉多邊形（Sierpiński 的三角形、地毯的方塊、數到的格子）。merge=True：一條 VMobject 裝全部（多條子路徑，便宜）；
    False：VGroup，一個多邊形一個 VMobject（≤ 600 個）。polys 是 (k,n,2)、(k,n) complex 或串列。"""
    runs = []
    for p in polys:
        x, y = _xy(p)
        runs.append(np.column_stack([np.append(x, x[0]), np.append(y, y[0])]))
    if not merge:
        assert len(runs) <= 600, len(runs)
        return VGroup(*[fill_poly(owner, r[:-1], color, opacity, stroke) for r in runs])
    F = _affine(owner)
    m = VMobject().set_fill(color, opacity).set_stroke(color, stroke, 1.0 if stroke > 0 else 0.0)
    m.set_points(_raw_polylines([F(r[:, 0], r[:, 1]) for r in runs]))
    return m


def squares(corners, l):
    """左下角 (m,2) ＋邊長 l -> (m, 4, 2) 方塊（給 poly_fill）。"""
    c = np.asarray(corners, float)
    d = np.array([[0, 0], [l, 0], [l, l], [0, l]], float)
    return c[:, None, :] + d[None, :, :]


def box_grid(owner, l, origin=(0.0, 0.0), color=GREY_C, width=0.8, opacity=0.7):
    """owner 的框裡、間距 l、過 origin 的格線 -> 一條 VMobject（盒計數的格子）。"""
    (x0, x1), (y0, y1) = owner.box
    xs = origin[0] + l * np.arange(math.ceil((x0 - origin[0]) / l - 1e-9), math.floor((x1 - origin[0]) / l + 1e-9) + 1)
    ys = origin[1] + l * np.arange(math.ceil((y0 - origin[1]) / l - 1e-9), math.floor((y1 - origin[1]) / l + 1e-9) + 1)
    runs = [np.array([[x, y0], [x, y1]]) for x in xs] + [np.array([[x0, y], [x1, y]]) for y in ys]
    return poly_lines(owner, runs, color, width, opacity)


def interval_bars(owner, intervals, heights, color=WEIGHT_COLOR, opacity=0.7, y0=0.0, width=1.0):
    """不相連的區間上的長條（多重碎形 Cantor 的重量，圖 17.14）：intervals [(a,b), …]、heights 同長 -> VGroup（Polygon）。"""
    F = _affine(owner)
    out = VGroup()
    for (a, b), h in zip(intervals, heights):
        p = F(np.array([a, b, b, a], float), np.array([y0, y0, h, h], float))
        out.add(Polygon(*p).set_fill(color, opacity).set_stroke(color, width))
    return out


def interval_lines(owner, intervals, y, color=FRACTAL_COLOR, width=4.0):
    """Cantor 集一階：高度 y 的一排線段 -> 一條 VMobject。"""
    return poly_lines(owner, [np.array([[a, y], [b, y]], float) for a, b in intervals], color, width, 1.0)


def measure_rgba(M, color=WEIGHT_COLOR, log=True, gamma=2.0, bg=(10, 10, 16)):
    """測度矩陣（第 0 列在上，D17.cascade_2d）-> (H,W,4) uint8，給 FracImage(owner, rgba=…)。
    log=True（預設）：亮度 = ((ln M − ln 最小)/(ln 最大 − ln 最小))^gamma（重量差好幾個數量級也看得到結構；gamma=2 試過對比最好）；False：(M/最大)^gamma（圖 17.17 的線性灰階，配 gamma=0.5）。"""
    M = np.asarray(M, float)
    if log:
        L = np.log(np.maximum(M, M[M > 0].min()))
        t = (L - L.min()) / max(L.max() - L.min(), 1e-300)
    else:
        t = np.clip(M / M.max(), 0, 1) ** gamma
    t = t ** (gamma if log else 1.0)
    rgb = np.array(color_to_rgb(color)) * 255
    out = np.zeros(M.shape + (4,), np.uint8)
    out[..., :3] = (np.array(bg)[None, None, :] * (1 - t[..., None]) + rgb[None, None, :] * t[..., None]).astype(np.uint8)
    out[..., 3] = 255
    return out


# ---------------------------------------------------------------- 第 18 章：影像與頻譜（影像一律由套件在執行時讀出，PNG 放 FRAC_CACHE，不進 git）
SIGNAL_COLOR = "#8FB8DE"      # 時間訊號
SPEC_COLOR = "#FFD166"        # 頻譜
MASK_COLOR = "#4ECDC4"        # 0/1 影像、叢集
EDGE_COLOR = "#FF8C42"        # 邊緣、高頻


def image_rgba(A, lo=None, hi=None, color=None, bg=(10, 10, 16), gamma=1.0):
    """影像陣列 -> (H,W,4) uint8，給 FracImage(owner, rgba=…)。(H,W,3) 的 uint8 照原色；2-D：線性拉到 [lo, hi]（預設最小、最大）再 ^gamma，
    color=None 是灰階，給 color 就從 bg 漸變到 color。"""
    A = np.asarray(A)
    out = np.zeros(A.shape[:2] + (4,), np.uint8)
    out[..., 3] = 255
    if A.ndim == 3:
        out[..., :3] = np.clip(A[..., :3], 0, 255).astype(np.uint8)
        return out
    A = A.astype(float)
    lo = float(A.min()) if lo is None else float(lo)
    hi = float(A.max()) if hi is None else float(hi)
    t = np.clip((A - lo) / max(hi - lo, 1e-300), 0, 1) ** gamma
    if color is None:
        out[..., :3] = (255 * t[..., None]).astype(np.uint8)
    else:
        rgb = np.array(color_to_rgb(color)) * 255
        out[..., :3] = (np.array(bg)[None, None, :] * (1 - t[..., None]) + rgb[None, None, :] * t[..., None]).astype(np.uint8)
    return out


def mask_rgba(M, color=MASK_COLOR, opacity=1.0):
    """0–1 的遮罩（布林或區塊平均後的比例）-> 透明底的 (H,W,4)：值 0 全透明、1 是 color（疊在影像上）。"""
    M = np.clip(np.asarray(M, float), 0, 1)
    out = np.zeros(M.shape + (4,), np.uint8)
    out[..., :3] = (np.array(color_to_rgb(color)) * 255).astype(np.uint8)
    out[..., 3] = (255 * opacity * M).astype(np.uint8)
    return out


class ImageFrame(DataBox):
    """放影像的框：資料座標是像素（x = 行 0…W、y = 0…H 往上），寬 width、高 width·H/W（和影像同比例，FracImage 不會變形）。
    .border 四邊框；.rc2p(i, j) 第 i 列（由上往下）第 j 行的像素中心；.image(A, **image_rgba 參數) / .overlay(M, color, opacity) -> FracImage（先放好位置）。"""

    def __init__(self, shape, width=4.0, color=GREY_B, stroke=1.5, **kwargs):
        H, W = int(shape[0]), int(shape[1])
        super().__init__((0, W), (0, H), width=width, height=width * H / W, xticks=(), yticks=(), labels=("", ""), color=color, **kwargs)
        self.shape = (H, W)
        self.border = Polygon(self.c2p(0, 0), self.c2p(W, 0), self.c2p(W, H), self.c2p(0, H)).set_stroke(color, stroke).set_fill(opacity=0)
        self.add(self.border)

    def rc2p(self, i, j):
        return self.c2p(float(j) + 0.5, self.shape[0] - float(i) - 0.5)

    def image(self, A, **kw):
        return FracImage(self, rgba=image_rgba(A, **kw), check_box=False)

    def overlay(self, M, color=MASK_COLOR, opacity=1.0):
        return FracImage(self, rgba=mask_rgba(M, color, opacity), check_box=False)


class NumGrid(VGroup):
    """數字方格（影像的一小塊、濾波核、DFT 矩陣）：A (m,n)，每格一個方塊（灰階或 colors）＋數字。
    shade=True：方塊亮度 = (A − lo)/(hi − lo)（像素）；False：方塊只畫邊（核）。fmt 是數字格式（Tex）；亮的格子字自動變黑。
    .squares、.nums（VGroup，列優先）、.cell(i, j)、.num(i, j)、.highlight(i, j, color)。center 建立時給。"""

    def __init__(self, A, cell=0.5, fmt="{:d}", font_size=20, shade=True, lo=None, hi=None, color=GREY_B, fill=None, center=ORIGIN, **kwargs):
        super().__init__(**kwargs)
        A = np.asarray(A)
        m, n = A.shape
        V = A.astype(float)
        lo = float(V.min()) if lo is None else float(lo)
        hi = float(V.max()) if hi is None else float(hi)
        self.m, self.n = m, n
        self.squares, self.nums = VGroup(), VGroup()
        c = np.array(center, float)
        for i in range(m):
            for j in range(n):
                p = c + np.array([(j - (n - 1) / 2) * cell, ((m - 1) / 2 - i) * cell, 0.0])
                sq = Square(side_length=cell).move_to(p).set_stroke(color, 1.2)
                t = float(np.clip((V[i, j] - lo) / max(hi - lo, 1e-300), 0, 1)) if shade else 0.0
                if shade:
                    sq.set_fill(rgb_to_color(np.array([t, t, t])), 1.0)
                elif fill is not None:
                    sq.set_fill(fill, 0.25)
                v = A[i, j]
                s = fmt.format(int(v) if fmt.endswith("d}") else v)
                num = Tex(s, font_size=font_size).move_to(p).set_color(BLACK if (shade and t > 0.55) else WHITE)
                self.squares.add(sq)
                self.nums.add(num)
        self.add(self.squares, self.nums)

    def cell(self, i, j):
        return self.squares[i * self.n + j]

    def num(self, i, j):
        return self.nums[i * self.n + j]

    def highlight(self, i, j, color=YELLOW):
        return self.cell(i, j).copy().set_fill(opacity=0).set_stroke(color, 4)


def spec_curve(owner, x, y, color=SPEC_COLOR, width=1.5, nmax=1500):
    """長的頻譜（2.5 萬點）-> 一條 VMobject：只留 owner 的 x 範圍、y 夾在框內（log 功率很負的地方貼在底邊）、minmax_thin 到 ≤ nmax 點（尖峰不會被抽樣吃掉）。"""
    (x0, x1), (y0, y1) = owner.box
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = (x >= x0) & (x <= x1)
    xs, ys = minmax_thin(x[m], np.clip(np.nan_to_num(y[m], neginf=y0, posinf=y1), y0, y1), nmax)
    return owner.curve(np.column_stack([xs, ys]), color, width)


class Butterfly(VGroup):
    """radix-2 FFT 的蝴蝶圖（N = 2^m，示意）：左邊輸入照位元反轉的順序 x_0, x_4, x_2, …，m 層、每層 N/2 個蝴蝶（每個一次乘法），右邊 X_0…X_{N−1}。
    .dots[s]（第 s 欄的 N 個點，s = 0…m）、.stages[s]（第 s 層的線，VGroup，一層一層 ShowCreation）、.in_labels、.out_labels。
    .n_butterflies ＝ (N/2)·m。center 建立時給。"""

    def __init__(self, N=8, width=4.4, height=3.0, color=GREY_B, font_size=18, center=ORIGIN, **kwargs):
        super().__init__(**kwargs)
        m = int(round(math.log2(N)))
        assert 2 ** m == N, N
        c = np.array(center, float)
        X = [c[0] - width / 2 + s * width / m for s in range(m + 1)]
        Y = [c[1] + height / 2 - i * height / (N - 1) for i in range(N)]
        rev = [int(format(i, f"0{m}b")[::-1], 2) for i in range(N)]
        self.dots = VGroup(*[VGroup(*[Dot(np.array([X[s], Y[i], 0.0]), radius=0.045).set_fill(color, 1) for i in range(N)]) for s in range(m + 1)])
        self.stages = VGroup()
        for s in range(m):
            h = 2 ** s
            g = VGroup()
            for b in range(0, N, 2 * h):
                for i in range(b, b + h):
                    for a_, b_ in ((i, i), (i, i + h), (i + h, i), (i + h, i + h)):
                        g.add(Line(np.array([X[s], Y[a_], 0.0]), np.array([X[s + 1], Y[b_], 0.0])).set_stroke(color, 1.3))
            self.stages.add(g)
        self.in_labels = VGroup(*[Tex(f"x_{{{rev[i]}}}", font_size=font_size).next_to(self.dots[0][i], LEFT, buff=0.1) for i in range(N)])
        self.out_labels = VGroup(*[Tex(f"X_{{{i}}}", font_size=font_size).next_to(self.dots[m][i], RIGHT, buff=0.1) for i in range(N)])
        self.n_butterflies = N // 2 * m
        self.add(self.stages, self.dots, self.in_labels, self.out_labels)


# ---------------------------------------------------------------- 第 19 章：混沌控制與同步
CONTROL_COLOR = "#83C167"     # 控制開著（綠）
KICK_COLOR = "#F7D96F"        # 脈衝、推力（金）
DRIVE_COLOR = "#9CDCEB"       # 驅動系統（淡藍）
RESPONSE_COLOR = "#FF862F"    # 回應系統（橘）
AUX_COLOR = "#C59DF0"         # 輔助系統（紫）


def ray_line(owner, p, v, color=GREY_B, width=2.0, opacity=1.0, dashed=False):
    """過資料點 p、方向 v 的直線，截在 owner.box 裡 -> Line（或 DashedLine）。owner：DataBox、PhasePlane（有 .box 與 c2p）。先放好 owner。"""
    (x0, x1), (y0, y1) = owner.box
    p = np.asarray(p, float)
    v = np.asarray(v, float)
    lo, hi = -np.inf, np.inf
    for c, d, a, b in ((p[0], v[0], x0, x1), (p[1], v[1], y0, y1)):
        if abs(d) < 1e-15:
            if not (a <= c <= b):
                raise ValueError("ray_line：直線不經過框")
            continue
        t1, t2 = (a - c) / d, (b - c) / d
        lo, hi = max(lo, min(t1, t2)), min(hi, max(t1, t2))
    assert lo < hi, "ray_line：直線不經過框"
    a, b = owner.c2p(*(p + lo * v)), owner.c2p(*(p + hi * v))
    m = DashedLine(a, b, dash_length=0.08) if dashed else Line(a, b)
    return m.set_stroke(color, width, opacity)


class LogBox(DataBox):
    """縱軸是 log10 的 DataBox：ylim = (k0, k1) 是 10 的次方；刻度寫成 10^k。.lcurve(x, y) 先取 log10（低於 10^k0 的貼底）。見檔頭 docstring。"""

    def __init__(self, xlim, dec=(-14, 2), width=6.0, height=3.0, xticks=None, ystep=2, labels=("t", r"\lVert e\rVert"), font_size=14, color=GREY_B, **kwargs):
        k0, k1 = int(dec[0]), int(dec[1])
        yt = list(range(k0, k1 + 1, int(ystep)))
        super().__init__(xlim, (k0, k1), width=width, height=height, xticks=xticks, yticks=yt, labels=labels, font_size=font_size, color=color, **kwargs)
        ny = len(yt)
        old = list(self.numbers)[-ny:]
        for m, k in zip(old, yt):
            t = Tex(f"10^{{{k}}}", font_size=font_size).set_color(color)
            t.next_to(self.c2p(xlim[0], k), LEFT, buff=0.11)
            self.numbers.remove(m)
            self.numbers.add(t)
        self.dec = (k0, k1)

    def lcurve(self, x, y, color=YELLOW, width=2.5, nmax=2000):
        x = np.asarray(x, float)
        ly = np.log10(np.maximum(np.asarray(y, float), 10.0 ** self.dec[0]))
        ly = np.minimum(ly, self.dec[1])
        if len(x) > nmax:
            idx = np.unique(np.linspace(0, len(x) - 1, nmax).astype(int))
            x, ly = x[idx], ly[idx]
        return self.curve(np.column_stack([x, ly]), color, width)


class FlowBlocks(VGroup):
    """方塊圖（驅動 → 回應、回授迴路）。blocks = [(key, 文字, (x, y)), …]：文字以 "$" 開頭是 Tex，否則 zh；edges = [(k1, k2, 標籤或 None), …] 直箭頭。
    .box[key]、.text[key]、.arrow[(k1, k2)]、.elabel[(k1, k2)]。見檔頭 docstring。"""

    def __init__(self, blocks, edges=(), width=2.2, height=0.8, font_size=22, color=GREY_B, fill=None, label_size=20, **kwargs):
        super().__init__(**kwargs)
        self.box, self.text, self.arrow, self.elabel = {}, {}, {}, {}
        for key, txt, (x, y) in blocks:
            c = np.array([x, y, 0.0])
            col = fill.get(key, color) if isinstance(fill, dict) else color
            r = RoundedRectangle(width=width, height=height, corner_radius=0.12).move_to(c).set_stroke(col, 2.5)
            r.set_fill(col, 0.12)
            t = (Tex(txt.strip("$"), font_size=font_size) if txt.startswith("$") else zh(txt, font_size=font_size)).move_to(c)
            self.box[key], self.text[key] = r, t
            self.add(r, t)
        for k1, k2, lab in edges:
            a, b = self.box[k1], self.box[k2]
            ca, cb = a.get_center(), b.get_center()
            d = cb - ca
            if abs(d[0]) * height >= abs(d[1]) * width:
                s = np.sign(d[0])
                p, q = ca + s * width / 2 * RIGHT, cb - s * width / 2 * RIGHT
            else:
                s = np.sign(d[1])
                p, q = ca + s * height / 2 * UP, cb - s * height / 2 * UP
            ar = Arrow(p, q, buff=0.06, thickness=3, max_tip_length_to_length_ratio=0.25).set_color(color)
            self.arrow[(k1, k2)] = ar
            self.add(ar)
            if lab:
                lt = Tex(lab.strip("$"), font_size=label_size) if lab.startswith("$") else zh(lab, font_size=label_size)
                mid = (p + q) / 2
                n = np.array([-(q - p)[1], (q - p)[0], 0.0])
                n = n / (np.linalg.norm(n) + 1e-12)
                if n[1] < 0 or (abs(n[1]) < 1e-9 and n[0] < 0):
                    n = -n
                lt.move_to(mid + (0.28 + 0.5 * lt.get_height()) * n)
                self.elabel[(k1, k2)] = lt
                self.add(lt)


def kick_arrows(owner, ns, frm, to, color=KICK_COLOR, width=3.0, tip=0.12):
    """時間序列上的脈衝：第 i 支從 (ns[i], frm[i]) 指到 (ns[i], to[i])（資料座標）-> VGroup（≤ 60 支）。先放好 owner。"""
    assert len(ns) <= 60, len(ns)
    out = VGroup()
    for n, a, b in zip(ns, frm, to):
        p, q = owner.c2p(float(n), float(a)), owner.c2p(float(n), float(b))
        if np.linalg.norm(q - p) < 1e-3:
            continue
        out.add(Arrow(p, q, buff=0, thickness=width, max_tip_length_to_length_ratio=min(0.5, tip / max(np.linalg.norm(q - p), 1e-6))).set_color(color))
    return out


# ---------------------------------------------------------------- 第 20 章：神經網路（數學在 ds_neural；用法範例 codes\scenes\l2000_draw_test.py）
NEURON_COLOR = "#7FD1B9"      # 神經元（青綠）
POS_COLOR = "#FF7F66"         # 正權重、興奮、狀態 +1（紅橘）
NEG_COLOR = "#5DA9E9"         # 負權重、抑制、狀態 −1（藍）
TARGET_COLOR = "#B6E36B"      # 目標值 t（黃綠）
ON_COLOR = "#F2F2F2"          # 圖樣的黑格（+1；畫面上用亮色）
OFF_COLOR = "#2B2B36"         # 圖樣的白格（−1）


def _label_mob(txt, font_size):
    if txt is None:
        return None
    return Tex(txt.strip("$"), font_size=font_size) if txt.startswith("$") else zh(txt, font_size=font_size)


def _weight_style(edges, W, wmin=0.8, wmax=4.0):
    W = np.asarray(W, float).ravel()
    m = max(float(np.abs(W).max()), 1e-12)
    for e, w in zip(edges, W):
        e.set_stroke(POS_COLOR if w > 0 else (NEG_COLOR if w < 0 else GREY_C), wmin + (wmax - wmin) * abs(w) / m)


class NeuronUnit(VGroup):
    """圖 20.1 的一個神經元：左邊 n 個輸入圓（inputs 的 Tex 標籤），箭頭進 Σ（wlabels 標在箭頭上方），偏差從下方進 Σ（bias），Σ → φ 方塊 → 輸出箭頭（out）。
    .inputs（VGroup of Circle）、.in_text、.edges（Arrow）、.wtext、.sum、.phi、.out、.out_text、.bias、.bias_text；.set_weights(w)：邊的顏色（正 POS、負 NEG）、粗細 ∝ |w|。
    center 建立時給；總寬 width、總高約 height＋0.1（偏差箭頭從框的下緣進來）。"""

    def __init__(self, inputs=("$x_1$", "$x_2$", "$x_3$"), wlabels=None, bias="$b_k$", out="$y_k$", phi=r"$\varphi(\cdot)$", center=ORIGIN,
                 width=5.0, height=2.6, font_size=24, color=GREY_B, radius=0.28, **kwargs):
        super().__init__(**kwargs)
        c = np.array(center, float)
        n = len(inputs)
        x0, xs, xp, x1 = c[0] - width / 2 + radius, c[0] - 0.02 * width, c[0] + 0.24 * width, c[0] + width / 2
        ys = [c[1] + height / 2 - radius - k * (height - 2 * radius) / max(n - 1, 1) for k in range(n)] if n > 1 else [c[1]]
        self.inputs, self.in_text, self.edges, self.wtext = VGroup(), VGroup(), VGroup(), VGroup()
        self.sum = Circle(radius=0.36).move_to([xs, c[1], 0]).set_stroke(NEURON_COLOR, 2.5).set_fill(NEURON_COLOR, 0.15)
        st = Tex(r"\Sigma", font_size=font_size + 4).move_to(self.sum.get_center())
        self.phi = RoundedRectangle(width=1.05, height=0.62, corner_radius=0.1).move_to([xp, c[1], 0]).set_stroke(NEURON_COLOR, 2.5).set_fill(NEURON_COLOR, 0.15)
        pt = Tex(phi.strip("$"), font_size=font_size).move_to(self.phi.get_center())
        for k, (lab, y) in enumerate(zip(inputs, ys)):
            ci = Circle(radius=radius).move_to([x0, y, 0]).set_stroke(color, 2).set_fill(GREY_E, 0.6)
            self.inputs.add(ci)
            self.in_text.add(_label_mob(lab, font_size).move_to(ci.get_center()))
            p = ci.get_center() + radius * RIGHT
            q = self.sum.get_center()
            d = (q - p) / np.linalg.norm(q - p)
            ar = Arrow(p, q - 0.36 * d, buff=0.04, thickness=2.5, max_tip_length_to_length_ratio=0.12).set_color(color)
            self.edges.add(ar)
            if wlabels is not None and wlabels[k] is not None:
                wt = _label_mob(wlabels[k], font_size - 4)
                m = p + 0.38 * (q - p)
                nrm = np.array([-d[1], d[0], 0.0])
                if nrm[1] < 0:
                    nrm = -nrm
                wt.move_to(m + (0.22 + 0.5 * wt.get_height()) * nrm)
                self.wtext.add(wt)
        self.out = Arrow(self.phi.get_right(), [x1, c[1], 0], buff=0.04, thickness=2.5, max_tip_length_to_length_ratio=0.2).set_color(color)
        self.out_text = _label_mob(out, font_size)
        if self.out_text is not None:
            self.out_text.next_to(self.out.get_end(), UP, buff=0.12)
        link = Arrow(self.sum.get_right(), self.phi.get_left(), buff=0.04, thickness=2.5, max_tip_length_to_length_ratio=0.3).set_color(color)
        self.bias = Arrow([xs, c[1] - height / 2 - 0.1, 0], self.sum.get_bottom(), buff=0.04, thickness=2.5, max_tip_length_to_length_ratio=0.25).set_color(color)
        self.bias_text = _label_mob(bias, font_size)
        if self.bias_text is not None:
            self.bias_text.next_to(self.bias.get_start(), RIGHT, buff=0.12)
        self.add(self.edges, self.wtext, self.inputs, self.in_text, self.sum, st, link, self.phi, pt, self.out, self.bias)
        for m in (self.out_text, self.bias_text):
            if m is not None:
                self.add(m)

    def set_weights(self, w, wmin=1.0, wmax=5.0):
        _weight_style(self.edges, w, wmin, wmax)
        return self


class NetDiagram(VGroup):
    """前饋網路（圖 20.3、20.4、20.6）：layers = (3, 3, 2) 每層的神經元數，每層一欄（由左到右，間距 width/(L−1)），相鄰兩層全連接（直線）。
    labels：每層一個 list（Tex 字串，"$x_1$"…；None 不畫）。bias=True：除了輸出層，每層下面多一個方塊「1」（偏差），連到下一層。
    .nodes[l][i]（Circle）、.edges[l]（VGroup，l → l+1，順序 i·n_{l+1} + j；有偏差時偏差的邊排最後）、.edge(l, i, j)、.texts、.bias_nodes；
    .set_weights(l, W)（W 是 (n_l(+1), n_{l+1})）：顏色 POS／NEG、粗細 ∝ |w|；.set_activity(l, a)：節點填色（a ∈ [−1, 1]）。center 建立時給。"""

    def __init__(self, layers=(3, 3, 2), labels=None, bias=False, center=ORIGIN, width=5.0, height=3.0, radius=0.26, font_size=22, color=GREY_B, edge_width=1.4, **kwargs):
        super().__init__(**kwargs)
        c = np.array(center, float)
        L = len(layers)
        self.layers = tuple(layers)
        self.nodes, self.edges, self.texts, self.bias_nodes = [], [], VGroup(), []
        nmax = max(layers) + (1 if bias else 0)
        gap = (height - 2 * radius) / max(nmax - 1, 1)
        for l, n in enumerate(layers):
            x = c[0] - width / 2 + l * width / max(L - 1, 1)
            tot = n + (1 if bias and l < L - 1 else 0)
            col = VGroup()
            for i in range(n):
                y = c[1] + (tot - 1) / 2 * gap - i * gap
                ci = Circle(radius=radius).move_to([x, y, 0]).set_stroke(NEURON_COLOR if 0 < l else color, 2).set_fill(GREY_E, 0.7)
                col.add(ci)
            self.nodes.append(col)
            if bias and l < L - 1:
                y = c[1] + (tot - 1) / 2 * gap - n * gap
                bq = Square(side_length=1.5 * radius).move_to([x, y, 0]).set_stroke(GREY_B, 1.5).set_fill(GREY_E, 0.7)
                self.bias_nodes.append(VGroup(bq, Tex("1", font_size=font_size - 4).move_to(bq.get_center())))
            else:
                self.bias_nodes.append(None)
        for l in range(L - 1):
            eg = VGroup()
            srcs = list(self.nodes[l]) + ([self.bias_nodes[l][0]] if self.bias_nodes[l] is not None else [])
            for s in srcs:
                for t in self.nodes[l + 1]:
                    p, q = s.get_center(), t.get_center()
                    d = (q - p) / np.linalg.norm(q - p)
                    eg.add(Line(p + radius * d, q - radius * d).set_stroke(color, edge_width, 0.8))
            self.edges.append(eg)
        self.add(*self.edges)
        for l in range(L):
            self.add(self.nodes[l])
            if self.bias_nodes[l] is not None:
                self.add(self.bias_nodes[l])
        if labels is not None:
            for l, labs in enumerate(labels):
                if labs is None:
                    continue
                for i, lab in enumerate(labs):
                    if lab is None:
                        continue
                    t = _label_mob(lab, font_size).move_to(self.nodes[l][i].get_center())
                    self.texts.add(t)
            self.add(self.texts)

    def edge(self, l, i, j):
        return self.edges[l][i * self.layers[l + 1] + j]

    def set_weights(self, l, W, wmin=0.8, wmax=4.0):
        _weight_style(self.edges[l], np.asarray(W, float).reshape(-1, self.layers[l + 1]), wmin, wmax)
        return self

    def set_activity(self, l, a):
        for ci, v in zip(self.nodes[l], a):
            v = float(np.clip(v, -1, 1))
            ci.set_fill(POS_COLOR if v > 0 else NEG_COLOR, 0.15 + 0.75 * abs(v))
        return self


class RecurrentNet(VGroup):
    """全連接的回饋網路（圖 20.5、20.9；Hopfield）：n 個神經元平均放在半徑 R 的圓上（第 0 個在最上面，順時針），每一對之間一條線（雙向，不畫箭頭）。
    self_loops=True 每個神經元外面加一個小圈（自回饋；圖 20.9 的 w11、w22）。labels：Tex 字串的 list。
    .nodes[i]、.edge(i, j)、.edge_group、.loops[i]、.texts；.set_state(s)：s_i = +1 填 POS_COLOR、−1 填 NEG_COLOR、0 灰；.set_weights(W)：邊的顏色與粗細（取 W[i, j]，i < j）；
    .ring(i, color=YELLOW) -> 外框 Circle（自己 add，標「正在更新的神經元」）。center 建立時給。"""

    def __init__(self, n=5, R=1.4, labels=None, self_loops=False, center=ORIGIN, radius=0.28, font_size=22, color=GREY_B, edge_width=1.6, **kwargs):
        super().__init__(**kwargs)
        c = np.array(center, float)
        self.n, self.radius = n, radius
        self.nodes, self.texts, self.loops = VGroup(), VGroup(), VGroup()
        self._edges = {}
        pos = [c + R * np.array([math.sin(2 * math.pi * k / n), math.cos(2 * math.pi * k / n), 0.0]) for k in range(n)]
        eg = VGroup()
        for i in range(n):
            for j in range(i + 1, n):
                p, q = pos[i], pos[j]
                d = (q - p) / np.linalg.norm(q - p)
                ln = Line(p + radius * d, q - radius * d).set_stroke(color, edge_width, 0.8)
                self._edges[(i, j)] = ln
                eg.add(ln)
        self.edge_group = eg
        self.add(eg)
        for k, p in enumerate(pos):
            ci = Circle(radius=radius).move_to(p).set_stroke(NEURON_COLOR, 2).set_fill(GREY_E, 0.8)
            self.nodes.add(ci)
            if self_loops:
                out = (p - c) / max(np.linalg.norm(p - c), 1e-9)
                lp = Circle(radius=0.6 * radius).move_to(p + 1.45 * radius * out).set_stroke(color, edge_width, 0.8)
                self.loops.add(lp)
        self.add(self.loops, self.nodes)
        if labels is not None:
            for k, lab in enumerate(labels):
                self.texts.add(_label_mob(lab, font_size).move_to(pos[k]))
            self.add(self.texts)

    def edge(self, i, j):
        return self._edges[(min(i, j), max(i, j))]

    def set_state(self, s):
        for ci, v in zip(self.nodes, s):
            ci.set_fill(POS_COLOR if v > 0 else (NEG_COLOR if v < 0 else GREY_C), 0.85)
        return self

    def set_weights(self, W, wmin=0.6, wmax=4.0):
        W = np.asarray(W, float)
        keys = sorted(self._edges)
        _weight_style([self._edges[k] for k in keys], [W[i, j] for i, j in keys], wmin, wmax)
        return self

    def ring(self, i, color=YELLOW, width=4):
        return Circle(radius=self.radius + 0.07).move_to(self.nodes[i].get_center()).set_stroke(color, width)


class PatternGrid(VGroup):
    """±1 的圖樣（Hopfield 的狀態、記憶）：s 長度 rows·cols（列優先），+1 ON_COLOR、−1 OFF_COLOR、0 灰；shape=(rows, cols)（預設一列）。
    signs=True（≤ 12 格）：格子裡寫 + 或 −（Tex；set_state 時跟著換）。.squares、.cell(k)、.set_state(s)（就地改顏色）、.highlight(k, color) -> 框（自己 add）。
    81 格就是 81 個 Square（沒有 Tex），很便宜。center 建立時給。"""

    def __init__(self, s, shape=None, cell=0.2, center=ORIGIN, signs=False, stroke=GREY_D, font_size=22, **kwargs):
        super().__init__(**kwargs)
        s = np.asarray(s).ravel()
        rows, cols = (1, len(s)) if shape is None else shape
        assert rows * cols == len(s)
        assert not signs or len(s) <= 12, "signs=True 只給 ≤ 12 格"
        self.rows, self.cols, self.cell_size = rows, cols, cell
        c = np.array(center, float)
        self.squares = VGroup()
        for k in range(rows * cols):
            i, j = divmod(k, cols)
            p = c + np.array([(j - (cols - 1) / 2) * cell, ((rows - 1) / 2 - i) * cell, 0.0])
            self.squares.add(Square(side_length=cell).move_to(p).set_stroke(stroke, 1.0 if cell < 0.3 else 1.6))
        self.add(self.squares)
        self.signs = None
        if signs:
            self.signs = VGroup()
            for sq in self.squares:
                pl = Tex("+", font_size=font_size).move_to(sq.get_center()).set_color(BLACK)
                mi = Tex("-", font_size=font_size).move_to(sq.get_center()).set_color(WHITE)
                self.signs.add(VGroup(pl, mi))
            self.add(self.signs)
        self.set_state(s)

    def cell(self, k):
        return self.squares[k]

    def set_state(self, s):
        s = np.asarray(s).ravel()
        for k, (sq, v) in enumerate(zip(self.squares, s)):
            sq.set_fill(ON_COLOR if v > 0 else (OFF_COLOR if v < 0 else GREY_C), 1.0)
            if self.signs is not None:
                self.signs[k][0].set_opacity(1.0 if v > 0 else 0.0)
                self.signs[k][1].set_opacity(1.0 if v < 0 else 0.0)
        return self

    def highlight(self, k, color=YELLOW, width=3):
        return self.squares[k].copy().set_fill(opacity=0).set_stroke(color, width)


# ---------------------------------------------------------------- 第 21 章：二元振子計算（數學在 ds_oscill；用法範例 codes\scenes\l2100_draw_test.py）
IN_COLOR = "#4FA3E0"          # 輸入振子的時間序列（書上的藍）
OUT_COLOR = "#5CC47A"         # 計算振子的時間序列、開著（振盪＝1）的振子（書上的綠）
IDLE_COLOR = "#3A3A46"        # 關著的振子的填色


class SpikeStrips(VGroup):
    """一排疊起來的時間序列（圖 21.6(b)、21.7(b)、21.8(b)、23.3(b)）。見檔頭 docstring「第 21 章加的元件」。"""

    def __init__(self, labels, t_max, width=6.4, row_h=0.5, gap=0.14, ylim=(-1.0, 1.5), xticks=None, center=ORIGIN, font_size=16, color=GREY_C, **kwargs):
        super().__init__(**kwargs)
        self.n, self.t_max, self.w, self.row_h, self.gap, self.ylim = len(labels), float(t_max), float(width), float(row_h), float(gap), tuple(map(float, ylim))
        H = self.n * row_h + (self.n - 1) * gap
        c = np.array(center, float)
        self.x0, self.ytop, self.ybot = c[0] - width / 2, c[1] + H / 2, c[1] - H / 2
        self.rows, self.texts = VGroup(), VGroup()
        for k, lab in enumerate(labels):
            y1 = self.ytop - k * (row_h + gap)
            r = Rectangle(width=width, height=row_h).move_to([c[0], y1 - row_h / 2, 0]).set_stroke(color, 1.0).set_fill(opacity=0)
            self.rows.add(r)
            self.texts.add(_label_mob(lab, font_size + 6).next_to(r, LEFT, buff=0.12))
        self.add(self.rows, self.texts)
        self.ticks = VGroup()
        for v in (xticks or ()):
            p = np.array([self._x(v), self.ybot, 0])
            self.ticks.add(Line(p, p + 0.06 * DOWN).set_stroke(color, 1.2), Tex(f"{v:g}", font_size=font_size).set_color(GREY_B).next_to(p, DOWN, buff=0.1))
        self.add(self.ticks)

    def _x(self, t):
        return self.x0 + float(t) / self.t_max * self.w

    def _top(self, k):
        return self.ytop - k * (self.row_h + self.gap)

    def c2p(self, k, t, y):
        y0, y1 = self.ylim
        yy = min(max((float(y) - y0) / (y1 - y0), 0.0), 1.0)
        return np.array([self._x(t), self._top(k) - self.row_h + yy * self.row_h, 0.0])

    def trace(self, k, t, u, color=None, width=1.4, nmax=1500):
        t, u = minmax_thin(t, u, nmax)
        y0, y1 = self.ylim
        yy = np.clip((u - y0) / (y1 - y0), 0.0, 1.0)
        P = np.column_stack([self.x0 + t / self.t_max * self.w, self._top(k) - self.row_h + yy * self.row_h, 0 * t])
        return VMobject().set_points_as_corners(P).set_stroke(OUT_COLOR if color is None else color, width).set_fill(opacity=0)

    def seg_lines(self, edges, color=GREY_B, width=1.0):
        return VGroup(*[DashedLine([self._x(e), self.ytop, 0], [self._x(e), self.ybot, 0], dash_length=0.06).set_stroke(color, width) for e in edges])

    def bands(self, k, edges, bits, color=None, opacity=0.16):
        out = VGroup()
        for a, b, on in zip(edges[:-1], edges[1:], bits):
            if on:
                out.add(Rectangle(width=self._x(b) - self._x(a), height=self.row_h).move_to([(self._x(a) + self._x(b)) / 2, self._top(k) - self.row_h / 2, 0])
                        .set_stroke(width=0).set_fill(OUT_COLOR if color is None else color, opacity))
        return out

    def bit_texts(self, k, edges, bits, font_size=18):
        out = VGroup()
        for a, b, on in zip(edges[:-1], edges[1:], bits):
            out.add(Tex(str(int(on)), font_size=font_size).set_color(OUT_COLOR if on else GREY_B).move_to([(self._x(a) + self._x(b)) / 2, self._top(k) - self.row_h / 2, 0]))
        return out

    def cursor(self, tracker, color=YELLOW, width=2):
        ln = Line([self.x0, self.ytop, 0], [self.x0, self.ybot, 0]).set_stroke(color, width)
        ln.add_updater(lambda m: m.put_start_and_end_on(np.array([self._x(tracker.get_value()), self.ytop, 0.0]), np.array([self._x(tracker.get_value()), self.ybot, 0.0])))
        return ln


def _rot2(v, th):
    return np.array([v[0] * math.cos(th) - v[1] * math.sin(th), v[0] * math.sin(th) + v[1] * math.cos(th), 0.0])


def _tip_at(q, d, color, L=0.16):
    perp = np.array([-d[1], d[0], 0.0])
    return Polygon(q, q - L * d + 0.55 * L * perp, q - L * d - 0.55 * L * perp).set_stroke(width=0).set_fill(color, 1)


class OscCircuit(VGroup):
    """振子電路圖（圖 21.6(a)、21.7(a)、21.8(a)、21.15、21.16）。見檔頭 docstring「第 21 章加的元件」。"""

    def __init__(self, nodes, edges=(), center=ORIGIN, radius=0.36, in_radius=0.13, font_size=22, label_size=18, color=GREY_B, edge_width=2.4, **kwargs):
        super().__init__(**kwargs)
        c = np.array(center, float)
        self.node, self.text, self.edge, self.elabel, self.kind, self.rad = {}, {}, {}, {}, {}, {}
        for key, lab, (x, y), kind in nodes:
            p = c + np.array([x, y, 0.0])
            self.kind[key] = kind
            if kind == "osc":
                m = Circle(radius=radius).move_to(p).set_stroke(color, 2.5).set_fill(IDLE_COLOR, 0.9)
                t = _label_mob(lab, font_size).move_to(p)
                self.rad[key] = radius
            elif kind == "in":
                m = Circle(radius=in_radius).move_to(p).set_stroke(IN_COLOR, 2).set_fill(IDLE_COLOR, 0.9)
                t = _label_mob(lab, font_size).next_to(m, LEFT, buff=0.1)
                self.rad[key] = in_radius
            elif kind == "bias":
                m = Square(side_length=2 * in_radius).move_to(p).set_stroke(GREY_B, 1.6).set_fill(IDLE_COLOR, 0.9)
                t = _label_mob(lab, font_size - 2).next_to(m, UP if y >= 0 else DOWN, buff=0.08)
                self.rad[key] = in_radius * 1.2
            else:
                t = _label_mob(lab, font_size).move_to(p)
                m = Dot(p, radius=0.01).set_opacity(0)
                self.rad[key] = 0.5 * max(t.get_width(), t.get_height()) + 0.05
            self.node[key], self.text[key] = m, t
            self.add(m, t)
        for e in edges:
            k1, k2, lab, sign = e[:4]
            self._add_edge(k1, k2, lab, sign, float(e[4]) if len(e) > 4 else 0.0, edge_width, label_size)

    def _add_edge(self, k1, k2, lab, sign, bend, width, label_size):
        a, b = self.node[k1].get_center(), self.node[k2].get_center()
        d = (b - a) / (np.linalg.norm(b - a) + 1e-12)
        p = a + self.rad[k1] * _rot2(d, bend / 2)
        n_end = _rot2(d, -bend / 2)
        q = b - self.rad[k2] * n_end
        col = POS_COLOR if sign > 0 else (NEG_COLOR if sign < 0 else GREY_B)
        line = (Line(p, q) if bend == 0 else ArcBetweenPoints(p, q, angle=bend)).set_stroke(col, width)
        m = VGroup(line)
        if sign > 0:
            m.add(_tip_at(q, n_end, col))
        elif sign < 0:
            perp = np.array([-n_end[1], n_end[0], 0.0])
            m.add(Line(q - 0.12 * perp, q + 0.12 * perp).set_stroke(col, width + 1.2))
        self.edge[(k1, k2)] = m
        self.add(m)
        if lab:
            lt = _label_mob(lab, label_size)
            mid = line.point_from_proportion(0.5)
            nrm = np.array([-d[1], d[0], 0.0])
            if nrm[1] < 0 or (abs(nrm[1]) < 1e-9 and nrm[0] < 0):
                nrm = -nrm
            lt.move_to(mid + (0.16 + 0.5 * abs(np.dot([lt.get_width(), lt.get_height(), 0], np.abs(nrm)))) * nrm)
            self.elabel[(k1, k2)] = lt
            self.add(lt)

    def set_on(self, key, on=True):
        m = self.node[key]
        if self.kind[key] == "osc":
            m.set_fill(OUT_COLOR if on else IDLE_COLOR, 0.75 if on else 0.9)
        elif self.kind[key] in ("in", "bias"):
            m.set_fill(IN_COLOR if on else IDLE_COLOR, 0.9)
        return self

    def set_edges_opacity(self, op):
        for e in self.edge.values():
            e.set_opacity(op)
        return self
