"""準備並執行一次 SWAT+ 模擬。原始 TxtInOut 只讀不改，每次模擬複製到 run_root 下的獨立資料夾。"""
from __future__ import annotations

import os
import shutil
import subprocess
import time
from pathlib import Path

import pandas as pd

from . import assign
from . import swat_io as io

OK_MSG = "Execution successfully completed"


def prepare(txtinout: Path, run_dir: Path, *, retained: list[str] | None = None,
            all_gauges: list[str] | None = None, method: str = "nearest",
            idw_power: float = 2.0, plaps: float | None = None,
            daily_objects: tuple[str, ...] = ("channel_sd", "basin_wb"),
            pcp_override: dict[str, "pd.Series"] | None = None) -> Path:
    """複製 TxtInOut 並套用修改。

    retained：保留的雨量檔（None 代表不改雨量分配）。
    method：'nearest'（Editor 規則）或 'idw'。
    plaps：設定 parameters.bsn 的 plaps（None 代表不改）。
    pcp_override：{雨量檔名: 日雨量序列}，用來替換某些雨量檔內容（例如 TReAD 測試）。
    """
    txtinout, run_dir = Path(txtinout), Path(run_dir)
    if run_dir.exists():
        shutil.rmtree(run_dir)
    shutil.copytree(txtinout, run_dir)

    if plaps is not None:
        io.set_bsn_param(run_dir / "parameters.bsn", "plaps", plaps)
    if daily_objects:
        io.set_print_daily(run_dir / "print.prt", list(daily_objects))
    if pcp_override:
        for fname, s in pcp_override.items():
            cf = io.read_climate(run_dir / fname)
            io.write_pcp(run_dir / fname, cf.title, cf.lat, cf.lon, cf.elev, s)

    if retained is not None:
        title, sta = io.read_weather_sta(run_dir / "weather-sta.cli")
        wst = assign.weather_station_coords(run_dir)
        gauges = assign.gauge_coords(run_dir, all_gauges or retained)
        if method == "nearest":
            sta["pcp"] = assign.nearest(wst, gauges, retained).reindex(sta["name"]).to_numpy()
        elif method == "idw":
            rain = pd.concat({g: io.read_climate(run_dir / g).series.replace(io.MISSING, float("nan"))
                              for g in retained}, axis=1)
            w = assign.idw_weights(wst, gauges, retained, power=idw_power)
            est = assign.idw_series(w, rain)
            files = []
            for i, name in enumerate(sta["name"]):
                f = f"idw{i + 1:04d}.pcp"
                io.write_pcp(run_dir / f, f"{f}: IDW p={idw_power} from {','.join(retained)}",
                             wst.at[name, "lat"], wst.at[name, "lon"], wst.at[name, "elev"], est[name])
                files.append(f)
            sta["pcp"] = files
            pcp_title, _ = io.read_cli_list(run_dir / "pcp.cli")
            io.write_cli_list(run_dir / "pcp.cli", pcp_title, files)
        else:
            raise ValueError(method)
        io.write_weather_sta(run_dir / "weather-sta.cli", title, sta)
    return run_dir


def execute(run_dir: Path, exe: Path, timeout: int | None = None) -> float:
    """執行 SWAT+，回傳秒數；失敗時丟出例外並保留 run.log。"""
    exe = Path(exe).expanduser()
    if not exe.exists() and Path(str(exe) + ".exe").exists():  # Windows
        exe = Path(str(exe) + ".exe")
    t0 = time.time()
    with open(Path(run_dir) / "run.log", "w") as log:
        p = subprocess.run([str(exe.resolve())], cwd=run_dir,
                           stdout=log, stderr=subprocess.STDOUT, timeout=timeout)
    text = (Path(run_dir) / "run.log").read_text(errors="ignore")
    if p.returncode != 0 or OK_MSG not in text:
        raise RuntimeError(f"SWAT+ 執行失敗：{run_dir}/run.log")
    return time.time() - t0


def collect(run_dir: Path, outlet: str, out_csv: Path | None = None,
            cleanup: bool = False) -> pd.DataFrame:
    """取出出口河段逐日流量（以及流域水平衡），可選擇刪除模擬資料夾。"""
    run_dir = Path(run_dir)
    q = io.read_daily_output(run_dir / "channel_sd_day.txt", names=[outlet], cols=["flo_out"])
    q = q.set_index("date")["flo_out"].rename("q")
    if out_csv:
        q.to_csv(out_csv)
    if cleanup:
        shutil.rmtree(run_dir, ignore_errors=True)
    return q.to_frame()


def run_root(cfg_value: str) -> Path:
    p = Path(os.path.expanduser(cfg_value))
    p.mkdir(parents=True, exist_ok=True)
    return p
