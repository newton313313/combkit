"""
sync_from_lynch_ds.py —— 把 lynch_ds 專案（Lynch《Dynamical Systems with Applications using Python》的動畫）的共用模組複製進 combkit

    python tools/sync_from_lynch_ds.py        （在 combkit 資料夾執行）

lynch_ds 的 codes/utils/ 是正本（場景 import 的是 utils.ds_xxx）；這裡的複本給其他計畫用：
    codes/utils/ds_*.py（數學模組：ds_core 全書共用的數值核心、ds_ode 第 2 章解方程、ds_planar 第 3 章平面系統、ds_species 第 4 章物種交互作用、ds_limit 第 5 章極限環、ds_hamilton 第 6 章 Hamilton 系統與 Lyapunov 函數、ds_bifur 第 7 章分岔、ds_chaos 第 8 章三維與混沌（可選 numba）、ds_poincare 第 9 章 Poincaré 映射與受迫系統（可選 numba）、ds_lcbif 第 10 章局部與全域分岔（可選 numba；依賴同目錄的 ds_poincare）、ds_hilbert 第 11 章 Hilbert 第 16 問題、Poincaré 緊化與 Liénard 系統（可選 numba；依賴同目錄的 ds_lcbif、ds_core）、ds_delay 第 12 章時滯微分方程（可選 numba）、ds_maps 第 13、14、15、17 章的離散系統、複數迭代與碎形、多重碎形（可選 numba；check17 會試著 import 同目錄的 ds_apps 做第二法）、ds_apps 第 16 章電磁波與光學共振腔（第 20、21 章往下加）、ds_image 第 18 章影像處理與 FFT（影像只從 scipy／skimage 內附的資料讀；check18 會試著 import 同目錄的 ds_maps 做第二法）、ds_control 第 19 章混沌控制與同步（可選 numba；check19 會 import 同目錄的 ds_maps、ds_apps、ds_chaos 做第二法；長計算存 combkit/cache/ch19_*.npz）、ds_neural 第 20 章神經網路（感知器、delta 律、反向傳播、Hopfield、神經模組；波士頓房價讀 sklearn 內附的 CSV；check20 讀 combkit/sage_check/ds_neural_sage.json 的 Sage 對照值；長計算存 combkit/cache/ch20_*.npz）、ds_oscill 第 21 章二元振子計算（Hodgkin–Huxley、FitzHugh–Nagumo 閾值振子、振子的半加器／全加器／7 輸入計數器／乘法器／SR 正反器、Josephson 結、憶阻器；check21 讀 combkit/sage_check/ds_oscill_sage.json 的 Sage 對照值、import 同目錄的 ds_ode 做第二法；長計算存 combkit/cache/ch21_*.npz）…，只依賴 numpy／scipy／sympy／contourpy；
                       之後各章也一樣）→ combkit/ds_*.py
    codes/utils/ds_draw.py（畫圖模組：PhasePlane、TraceDetMap、TimeSeries；第 4 章加 movable_line、tracked_dot、contour、PopulationPlot；第 5 章加 PhaseLine、flux_box、flux_curve、ring_region、annulus、Compass、ErrorPlot、envelope、grow_curve；第 6 章加 Pendulum、SurfacePlot、surface_ball、level_set、region、basin_stripes、epsilon_delta、AreaPatch、Readout；第 7 章加 BifurcationDiagram、ParamSlider、MovingGraph、LiveMarks、LiveField、FlowStreaks、live_curve、EigenPlane、GridWarp、CircleFlow、HysteresisPath、BentRuler、FishIcon；第 8 章加 Space3D、Curve3D、Dots3D、Surface3D、Wire3D、RAxis、DataBox、ScatterImage、Beaker、ChuaCircuit、PiecewiseG；第 9 章加 PointCloud2D、SectionLine、CobwebPlot、CircleMapDial、TorusWire、FrameFlip、SectionPlot、potential_contour、SteelBeam、StrobeLamp、MultiplierDisk、CoinStrip、Horseshoe；第 2 章加 SlopeField、ArrowWalker、LakeTank、ReactionBox、CircuitRLC、Scope、ElementTable、PotentialValley、LipschitzCone、exp_wedge、live_runs、PhaseLine.bead；第 10 章加 FrameCurve、CycleRings、BudgetRing、BudgetBar、PolyRow、LedgerRows、MovingGraph(show_arrows=)；第 11 章加 PoincareDisk、BoundBar、HatTable；第 12 章加 HistoryPlot、step_bands、DelayWindow、DelayBelt、RingCavity；第 13 章加 TickStrip、StemPlot、Stems、AgeBars、LifeCycle、PowerPair、root_marks、disk_shade；第 14 章加 FoldBar、NumTable、kink_curve、hist_bars、span_bands；第 15 章加 FracImage、frac_flip、frac_png、frac_rgba、track_dot、OrbitPath、poly_lines、box_rect；第 16 章加 PhasorWave、FiberRing、branch_curves、UP_COLOR、DOWN_COLOR；第 17 章加 fill_poly、poly_fill、squares、box_grid、interval_bars、interval_lines、measure_rgba、FRACTAL_COLOR、WEIGHT_COLOR、CELL_COLOR；第 18 章加 image_rgba、mask_rgba、ImageFrame、NumGrid、spec_curve、Butterfly、SIGNAL_COLOR、SPEC_COLOR、MASK_COLOR、EDGE_COLOR；第 19 章加 ray_line、LogBox、FlowBlocks、kick_arrows、CONTROL_COLOR、KICK_COLOR、DRIVE_COLOR、RESPONSE_COLOR、AUX_COLOR；第 20 章加 NeuronUnit、NetDiagram、RecurrentNet、PatternGrid、NEURON_COLOR、POS_COLOR、NEG_COLOR、TARGET_COLOR、ON_COLOR、OFF_COLOR；第 21 章加 SpikeStrips、OscCircuit、IN_COLOR、OUT_COLOR、IDLE_COLOR）→ combkit/draw/ds_draw.py
    codes/sage_check/*_sage.json（SageMath 對照值，2026-11-05 起的模組；check() 讀它）→ combkit/sage_check/
數學模組之間用 `from . import ds_core`（兩邊都是套件），ds_draw 用 `from . import ds_core`、失敗時退回 `from .. import ds_core`（combkit 套件），
所以內容原樣複製，只在檔頭加一行來源註記。檔案裡不能有頂層的 `from utils …`／`import utils …`（會依賴 lynch_ds 的 utils）。
新加的 ds_*.py 自動跟著同步，不用改這支程式。最後重新產生 API.md。版本號與 make_zip 由主控者另外處理。
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(__file__).resolve().parents[2] / "lynch_ds" / "codes" / "utils"
NOTE = "# 由 combkit/tools/sync_from_lynch_ds.py 從 lynch_ds 專案的 codes/{rel} 複製；請改 lynch_ds 那份再同步。\n"
TOP_LEVEL_UTILS = re.compile(r"^(from utils\b|import utils\b)", re.M)


def targets():
    """(lynch_ds 的檔案, combkit 裡的位置)：ds_draw.py 進 combkit/draw/，其餘 ds_*.py 進 combkit/。"""
    out = []
    for f in sorted(SRC.glob("ds_*.py")):
        dst = ROOT / "combkit" / ("draw" if f.name == "ds_draw.py" else "") / f.name
        out.append((f, dst))
    return out


def copy(src: Path, dst: Path, rel: str):
    text = src.read_text(encoding="utf-8")
    assert not TOP_LEVEL_UTILS.search(text), f"{rel} 有頂層的 from utils／import utils，依賴 lynch_ds 的 utils，不能直接複製"
    dst.write_text(NOTE.format(rel=rel) + text, encoding="utf-8", newline="\n")


def main():
    for src, dst in targets():
        copy(src, dst, f"utils/{src.name}")
        print(f"{src.name} → {dst.relative_to(ROOT)}")
    sj = sorted((SRC.parent / "sage_check").glob("*_sage.json"))
    if sj:
        (ROOT / "combkit" / "sage_check").mkdir(exist_ok=True)
    for f in sj:                                   # Sage 對照值（資料，原樣複製）
        dst = ROOT / "combkit" / "sage_check" / f.name
        dst.write_bytes(f.read_bytes())
        print(f"sage_check/{f.name} → {dst.relative_to(ROOT)}")
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    main()
