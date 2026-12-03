"""Audit explicit 291..329 nm input records. No reads from, or writes to, a running solver."""
import argparse
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np

TARGET = np.arange(291, 330)


def digest(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for data in iter(lambda: f.read(1048576), b""):
            h.update(data)
    return h.hexdigest()


def axis_summary(x):
    x = np.round(np.asarray(x, dtype=float), 8)
    if not np.isfinite(x).all() or not np.all(np.diff(x) > 0):
        raise ValueError("Invalid spectral coordinates")
    indices = np.flatnonzero(np.isin(x, TARGET))
    inside = (TARGET >= x[0]) & (TARGET <= x[-1])
    return dict(first_nm=x[0], last_nm=x[-1], explicit_UV_nodes=len(indices),
                in_coordinate_range_UV_nodes=int(inside.sum())), indices


def read_table(path):
    rows = []
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        if not re.match(r"^\s*\d", line):
            continue
        rows.append([float(word) for word in re.split(r"[,\s]+", line.strip())])
    return np.asarray(rows)


def table_record(path):
    table = read_table(path)
    record, ix = axis_summary(table[:, 0])
    if not np.isfinite(table[ix, 1:]).all():
        raise ValueError(f"Nonfinite UV coefficient in {path}")
    if ix.size:
        record["UV_coefficient_min"] = table[ix, 1:].min(axis=0).tolist()
        record["UV_coefficient_max"] = table[ix, 1:].max(axis=0).tolist()
    return record


def mie_record(path, reader):
    data = reader(path)
    bulk, ix = axis_summary(data.wavelengths*1000.)
    phase, jx = axis_summary(data.phase_wavelengths*1000.)
    if not np.isfinite(data.spectral[ix]).all() or any(
            not np.isfinite(p[:, jx]).all() for p in (data.P11, data.P12, data.P33)):
        raise ValueError(f"Nonfinite bulk/phase UV record in {path}")
    return dict(bulk=bulk, phase=phase, angles=int(data.n_ang),
                finite_phase_components=["P11","P12","P33"])


def aerosol_axes(path):
    bulk = []
    with path.open(encoding="utf-8-sig") as f:
        for line in f:
            if "Phase Function" in line:
                break
            tokens = line.split()
            if len(tokens) == 7 and tokens[0][0].isdigit():
                bulk.append(float(tokens[0])*1000.)
        for line in f:
            if "TETA" in line:
                phase = np.array([float(v) for v in line.split()[1:]])*1000.
                break
        else:
            raise ValueError(f"Missing Mie phase axis in {path}")
    return axis_summary(bulk)[0], axis_summary(phase)[0]


def audit(repo):
    canonical = repo/"code/OCRT_C/inputs"
    mirrors = {"python":repo/"code/OCRT_Python/data",
               "workbench":repo/"OCRT-Workbench/code/OCRT_C/inputs"}
    sys.path.insert(0,str(repo/"code/OCRT_Python"))
    from ocrt_py.aerosol import read_mie

    files = {}
    water = canonical/"water_iop"
    minerals = canonical/"tsm_ahn"
    tables = [water/name for name in ("water_coef_z09_1nm.txt","psi_T_rottgers2014_OCRT.txt",
              "phyto_absorption_default.csv","aph_ccrr_morel1988_mm01.txt")]
    for path in sorted(tables + list(minerals.glob("*starmin_*.txt"))):
        files[path.relative_to(canonical).as_posix()] = table_record(path)
    for path in sorted([water/"Detritus_Stramski2001.mie", *minerals.glob("*.mie")]):
        files[path.relative_to(canonical).as_posix()] = mie_record(path, read_mie)
    for path in sorted((canonical/"xsec").glob("xsec_*.dat")):
        table = read_table(path)
        record, ix = axis_summary(table[0])
        if not np.isfinite(table[1:,ix]).all():
            raise ValueError(f"Nonfinite UV gas cross section in {path}")
        files[path.relative_to(canonical).as_posix()] = dict(
            **record, vertical_levels=int(table.shape[0]-1))
    for relative, entry in files.items():
        checksum = digest(canonical/relative)
        entry["sha256"] = checksum
        entry["mirrors_match_sha256"] = {name:digest(root/relative)==checksum
            if (root/relative).is_file() else None for name,root in mirrors.items()}

    aerosols = {}
    for folder in (canonical, canonical/"aerosol_ahmad2010_accurt_mie", canonical/"aerosol_ahmad2010_paper_mie"):
        groups = Counter()
        for path in sorted(folder.glob("*.mie")):
            bulk, phase = aerosol_axes(path)
            key = (bulk["first_nm"], bulk["last_nm"], phase["first_nm"], phase["last_nm"],
                   bulk["explicit_UV_nodes"], phase["explicit_UV_nodes"])
            groups[key] += 1
        aerosols[folder.relative_to(canonical).as_posix()] = [
            dict(tables=count, bulk_limits_nm=list(key[:2]), phase_limits_nm=list(key[2:4]),
                 bulk_explicit_UV_nodes=key[4], phase_explicit_UV_nodes=key[5])
            for key,count in sorted(groups.items())]

    # Search the three actual input trees, where a runtime data file would live.
    names = re.compile(r"solar|irradiance|thuillier|kurucz|tsis|extraterr|sun[_-]?spec|^f0[._]", re.I)
    inputs = {"direct_c":canonical, **mirrors}
    solar_candidates = {name:sorted(p.relative_to(root).as_posix() for p in root.rglob("*")
                                    if p.is_file() and names.search(p.name)) for name,root in inputs.items()}
    code_refs = {
        "OCRT_solar_normalization":"code/OCRT_C/src/main.c:2979",
        "water_temperature_reader":"code/OCRT_C/src/rt_water_iop.c:230",
        "water_table_outside_grid":"code/OCRT_C/src/rt_water_iop.c:199",
        "phyto_Chl_dependence":"code/OCRT_C/src/rt_iop_organic.c:419",
        "CDOM_absorption_law":"code/OCRT_C/src/rt_water_iop.c:401",
        "detritus_absorption_law":"code/OCRT_C/src/rt_iop_organic.c:457",
        "public_elastic_range":"code/OCRT_C/src/rt_spectral_contract.h:15",
        "mineral_runtime_range":"code/OCRT_C/src/rt_iop_ahn_mineral.c:421"}
    return dict(target_nm=[291,329], count=len(TARGET), data_root=str(canonical),
                note="Counts are explicit spectral nodes. Value tests refer only to target nodes. "
                     "Coordinate coverage is distinct from physical validation and runtime support.",
                tables=files, aerosol_axis_inventory=aerosols, solar_input_filename_hits=solar_candidates,
                reader_references=code_refs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    report = audit(args.repo.resolve(strict=True))
    args.output.write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf-8")
    print(f"{len(report['tables'])} water, mineral and gas files audited, plus all three aerosol families.")

