"""Reproduce nearest-neighbor annual basin precipitation and ET for all 383 unique masks."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import math
from pathlib import Path
import re
import shutil
import statistics
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile


def load_table(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def basin_output(path):
    lines = path.read_text().splitlines()
    version = lines[0]
    if not re.search(r"\b61\.0\.2\b", version) or len(lines) != 4:
        raise ValueError(f"{path}: expected SWAT+ 61.0.2 and one average annual record")
    fields = dict(zip(lines[1].split(), lines[3].split()))
    return {name: float(fields[name]) for name in ("precip", "et", "wateryld")}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", required=True, type=Path)
    ap.add_argument("--exe", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--jobs", type=int, default=6)
    args = ap.parse_args()
    raw, out = args.raw, args.out
    case_dir = out / "basin_wb_aa"
    case_dir.mkdir(parents=True, exist_ok=True)
    results = raw / "results"
    model = raw / "model"
    combinations = load_table(results / "01_組合對照表_511組.csv")
    masks = sorted(int(row["mask"]) for row in combinations if not row["最近站法_結果與此組完全相同"])
    assert len(masks) == len(set(masks)) == 383 and 511 not in masks
    assignment = {row["氣象點"]: row for row in load_table(
        results / "06_雨量分配_442氣象點/最近站_442氣象點分配_511組.csv")}
    official = basin_output(model / "04_基準水平衡輸出_basin_wb/basin_wb_aa.txt")
    with TemporaryDirectory(prefix="rgns_et_") as scratch:
        root = Path(scratch)
        master = root / "master"
        with ZipFile(model / "01_SWATplus模型_9站基準_TxtInOut.zip") as archive:
            archive.extractall(master)
        settings = master / "print.prt"
        lines = settings.read_text().splitlines()
        for i, line in enumerate(lines):
            flags = line.split()
            if len(flags) == 5 and set(flags[1:]) <= {"y", "n"}:
                lines[i] = flags[0].ljust(29) + "".join(x.ljust(14) for x in (
                    "n", "n", "n", "y" if flags[0] == "basin_wb" else "n"))
        assert sum(bool(re.fullmatch(r"basin_wb\s+n\s+n\s+n\s+y\s*", line)) for line in lines) == 1
        settings.write_text("\n".join(lines) + "\n")
        weather = (master / "weather-sta.cli").read_text().splitlines(keepends=True)

        def run(mask):
            stem = f"m{mask:03d}"
            saved = case_dir / f"{stem}.txt"
            if saved.exists():
                return mask, basin_output(saved)
            with TemporaryDirectory(dir=root, prefix=stem + "_") as work:
                sim = Path(work) / "TxtInOut"
                shutil.copytree(master, sim)
                lines = weather[:2]
                seen = set()
                for line in weather[2:]:
                    words = list(re.finditer(r"\S+", line))
                    if not words:
                        lines.append(line)
                        continue
                    name, wgn, old_pcp = words[:3]
                    new_pcp = assignment[name[0]][stem] + ".pcp"
                    assert (master / new_pcp).is_file()
                    if mask == 511:
                        assert new_pcp == old_pcp[0]
                    seen.add(name[0])
                    lines.append(line[:wgn.end()] + new_pcp.rjust(old_pcp.end()-wgn.end()) + line[old_pcp.end():])
                assert seen == set(assignment) and len(seen) == 442
                (sim / "weather-sta.cli").write_text("".join(lines))
                output = sim / "basin_wb_aa.txt"
                output.unlink(missing_ok=True)
                log = sim / "swat.log"
                with log.open("w") as stream:
                    code = subprocess.run([str(args.exe)], cwd=sim, stdin=subprocess.DEVNULL,
                                          stdout=stream, stderr=subprocess.STDOUT, timeout=600).returncode
                if code or "execution successfully completed" not in log.read_text(errors="replace").lower():
                    shutil.copy2(log, out / f"{stem}_failed.log")
                    raise RuntimeError(f"{stem}: SWAT+ error {code}")
                row = basin_output(output)
                shutil.copy2(output, saved.with_suffix(".tmp"))
                saved.with_suffix(".tmp").replace(saved)
                return mask, row

        _, base = run(511)
        if base != official:
            sys_result = f"m511 does not reproduce stored P/ET/WY: {base} vs {official}"
            raise ValueError(sys_result)
        print(f"m511 verified: {base}; starting 383 unique reduced-network masks.", flush=True)
        rows = {511: base}
        with ThreadPoolExecutor(args.jobs) as pool:
            futures = [pool.submit(run, mask) for mask in masks if mask != 511]
            for future in as_completed(futures):
                mask, row = future.result()
                rows[mask] = row
                completed = len(rows) - 1
                if completed % 10 == 0 or completed == len(masks):
                    print(f"{completed}/{len(masks)} completed", flush=True)
    with (out / "ET_383_逐組年均水平衡.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["mask", "precip_mm_yr", "et_mm_yr", "water_yield_mm_yr", "precip_bias_pct", "et_bias_pct"])
        pairs = []
        for mask in masks:
            row = rows[mask]
            p, e = ((row[key]/base[key]-1)*100 for key in ("precip", "et"))
            writer.writerow([mask, row["precip"], row["et"], row["wateryld"], p, e])
            pairs.append((p, e))
    p, e = zip(*pairs)
    beta, intercept = statistics.linear_regression(p, e)
    r = statistics.correlation(p, e)
    frac = base["et"] / base["precip"]
    factor = (1-frac*beta) / (1-frac)
    with (out / "ET_383_迴歸摘要.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["n", "slope", "intercept_pct", "pearson_r", "r_squared", "baseline_et_over_precip", "water_balance_factor"])
        writer.writerow([len(pairs), beta, intercept, r, r*r, frac, factor])
    print(f"ET: n={len(pairs)}, beta={beta:.7f}, intercept={intercept:.7f}, r={r:.7f}, P-ET factor={factor:.7f}", flush=True)


if __name__ == "__main__":
    main()
