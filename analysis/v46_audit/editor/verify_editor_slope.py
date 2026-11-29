"""Compare the function in Editor v3.2.3 to the exported model and its GIS database."""
from argparse import ArgumentParser
import ast
from collections import Counter
import csv
import io
from pathlib import Path
import re
import sqlite3
from zipfile import ZipFile

PARAMETERS = ("perco", "cn3_swf", "latq_co")


def read_txt(bundle, name):
    with bundle.open(name) as binary:
        with io.TextIOWrapper(binary) as f:
            heading = next(f).strip()
            assert "SWAT+ editor v3.2.3" in heading
            header = next(f).split()
            return heading, {row["name"]: row for line in f if (tokens := line.split())
                             and (row := dict(zip(header, tokens)))}


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--editor", type=Path, required=True)
    cli.add_argument("--database", type=Path, required=True)
    cli.add_argument("--model-archive", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    a = cli.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    ref = a.editor / "src/api"
    source = ref / "database/project/hydrology.py"
    tree = ast.parse(source.read_text())
    hydro = next(node for node in tree.body if isinstance(node, ast.ClassDef) and node.name == "Hydrology_hyd")
    function = next(node for node in hydro.body if isinstance(node, ast.FunctionDef) and node.name == "get_perco_cn3_swf_latq_co")
    function.decorator_list.clear()
    ns = {}
    exec(compile(ast.Module(body=[function], type_ignores=[]), str(source), "exec"), ns)
    calc = ns[function.name]
    call = f"{function.name}(soil.hyd_grp, row.slope / 100)"
    assert all(call in (ref / f"actions/{module}.py").read_text() for module in ("import_gis", "import_gis_legacy"))

    with ZipFile(a.model_archive) as z:
        _, hru = read_txt(z, "hru-data.hru")
        header, hyd = read_txt(z, "hydrology.hyd")
        _, topo = read_txt(z, "topography.hyd")
    with sqlite3.connect(a.database.resolve().as_uri() + "?mode=ro", uri=True) as db:
        query = """SELECT g.id, h.name, g.slope, t.slp, s.hyd_grp, y.perco, y.cn3_swf, y.latq_co
                    FROM gis_hrus g JOIN hru_data_hru h ON h.name=printf('hru%03d',g.id)
                    JOIN topography_hyd t ON t.id=h.topo_id
                    JOIN soils_sol s ON s.id=h.soil_id AND s.name=g.soil
                    JOIN hydrology_hyd y ON y.id=h.hydro_id ORDER BY g.id"""
        all_rows = db.execute(query).fetchall()
    assert len(hru) == len(all_rows) == 295
    results = []
    for record in all_rows:
        hru_id, name, slope, slope_m_per_m, group, *db_params = record
        model = hyd[hru[name]["hydro"]]
        observed = tuple(float(model[param]) for param in PARAMETERS)
        assert abs(slope / 100 - slope_m_per_m) < 1e-12
        assert abs(float(topo[hru[name]["topo"]]["slp"]) - slope_m_per_m) <= .000005001
        assert tuple(db_params) == observed
        actual = calc(group, slope / 100)
        alternative = calc(group, slope)
        row = dict(hru_id=hru_id, name=name, slope_pct=slope, slope_m_per_m=slope_m_per_m, hydrologic_soil_group=group)
        for key, value in zip(PARAMETERS, observed):
            row[f"{key}_exported"] = value
            row[f"{key}_v3_2_3_call"] = actual[key]
            row[f"{key}_percent_input"] = alternative[key]
        row["all_three_match_original_call"] = tuple(actual[k] for k in PARAMETERS) == observed
        row["any_parameter_changes_with_percent_input"] = tuple(alternative[k] for k in PARAMETERS) != observed
        results.append(row)
    assert all(r["all_three_match_original_call"] for r in results)
    with (a.out / "Editor323_295HRU坡度核對.csv").open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    counts = {k: sum(r[f"{k}_percent_input"] != r[f"{k}_exported"] for r in results) for k in PARAMETERS}
    any_change = sum(r["any_parameter_changes_with_percent_input"] for r in results)
    steep = sum(r["slope_pct"] >= 6 for r in results)
    original = Counter(tuple(r[f"{k}_exported"] for k in PARAMETERS) for r in results)
    corrected = Counter(tuple(r[f"{k}_percent_input"] for k in PARAMETERS) for r in results)
    result = f"{header}\n295/295 match. Slope >= 6%: {steep}. Alternate percent input changes {any_change}/295 HRUs. Per field: {counts}.\nOriginal {original}\nPercent input {corrected}\n"
    (a.out / "Editor323_驗證摘要.txt").write_text(result)
    print(result)


if __name__ == "__main__":
    main()
