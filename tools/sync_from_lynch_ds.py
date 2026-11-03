"""
sync_from_lynch_ds.py —— 把 lynch_ds 專案（Lynch《Dynamical Systems with Applications using Python》的動畫）的共用模組複製進 combkit

    python tools/sync_from_lynch_ds.py        （在 combkit 資料夾執行）

lynch_ds 的 codes/utils/ 是正本（場景 import 的是 utils.ds_xxx）；這裡的複本給其他計畫用：
    codes/utils/ds_*.py（數學模組：ds_core 全書共用的數值核心、ds_ode 第 2 章解方程、ds_planar 第 3 章平面系統、ds_species 第 4 章物種交互作用、ds_limit 第 5 章極限環、ds_hamilton 第 6 章 Hamilton 系統與 Lyapunov 函數、ds_bifur 第 7 章分岔、ds_chaos 第 8 章三維與混沌（可選 numba）、ds_poincare 第 9 章 Poincaré 映射與受迫系統（可選 numba）、ds_lcbif 第 10 章局部與全域分岔（可選 numba；依賴同目錄的 ds_poincare）、ds_hilbert 第 11 章 Hilbert 第 16 問題、Poincaré 緊化與 Liénard 系統（可選 numba；依賴同目錄的 ds_lcbif、ds_core）、ds_delay 第 12 章時滯微分方程（可選 numba）、ds_maps 第 13、14、15 章的離散系統與複數迭代（可選 numba；第 17 章往下加）…，只依賴 numpy／scipy／sympy／contourpy；
                       之後各章也一樣）→ combkit/ds_*.py
    codes/utils/ds_draw.py（畫圖模組：PhasePlane、TraceDetMap、TimeSeries；第 4 章加 movable_line、tracked_dot、contour、PopulationPlot；第 5 章加 PhaseLine、flux_box、flux_curve、ring_region、annulus、Compass、ErrorPlot、envelope、grow_curve；第 6 章加 Pendulum、SurfacePlot、surface_ball、level_set、region、basin_stripes、epsilon_delta、AreaPatch、Readout；第 7 章加 BifurcationDiagram、ParamSlider、MovingGraph、LiveMarks、LiveField、FlowStreaks、live_curve、EigenPlane、GridWarp、CircleFlow、HysteresisPath、BentRuler、FishIcon；第 8 章加 Space3D、Curve3D、Dots3D、Surface3D、Wire3D、RAxis、DataBox、ScatterImage、Beaker、ChuaCircuit、PiecewiseG；第 9 章加 PointCloud2D、SectionLine、CobwebPlot、CircleMapDial、TorusWire、FrameFlip、SectionPlot、potential_contour、SteelBeam、StrobeLamp、MultiplierDisk、CoinStrip、Horseshoe；第 2 章加 SlopeField、ArrowWalker、LakeTank、ReactionBox、CircuitRLC、Scope、ElementTable、PotentialValley、LipschitzCone、exp_wedge、live_runs、PhaseLine.bead；第 10 章加 FrameCurve、CycleRings、BudgetRing、BudgetBar、PolyRow、LedgerRows、MovingGraph(show_arrows=)；第 11 章加 PoincareDisk、BoundBar、HatTable；第 12 章加 HistoryPlot、step_bands、DelayWindow、DelayBelt、RingCavity；第 13 章加 TickStrip、StemPlot、Stems、AgeBars、LifeCycle、PowerPair、root_marks、disk_shade；第 14 章加 FoldBar、NumTable、kink_curve、hist_bars、span_bands；第 15 章加 FracImage、frac_flip、frac_png、frac_rgba、track_dot、OrbitPath、poly_lines、box_rect）→ combkit/draw/ds_draw.py
數學模組之間用 `from . import ds_core`（兩邊都是套件），ds_draw 用 `from . import ds_core`、失敗時退回 `from .. import ds_core`（combkit 套件），
所以內容原樣複製，只在檔頭加一行來源註記。檔案裡不能有頂層的 `from utils …`／`import utils …`（會依賴 lynch_ds 的 utils）。
新加的 ds_*.py 自動跟著同步，不用改這支程式。最後重新產生 API.md。版本號與 make_zip 由主控者另外處理。
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(r"C:\mypython\manim\projects\lynch_ds\codes\utils")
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
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_api.py")], check=True)


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    main()
