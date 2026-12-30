"""Traceable load cases and coincident design vectors. Run python -m flaap.load_cases DIR ... --out target.csv."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

COMPONENTS = ("Fx","Fy","Fz","Mx","My","Mz","Mb","Mt")


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load_records(data, stem):
    meta = data.get("meta", {})
    methods = meta.get("methods", [])
    basis = data.get("incremental") or meta.get("note") or data.get("case",stem)
    for p in data.get("peaks", []):
        if not all(k in p for k in ("component","extreme","value","t","method","station")):
            continue
        row = dict(p, source=stem+".txt", basis=basis, net=meta.get("net"),
                   mass_source=meta.get("mass_source"),load_scope=meta.get("excluded"),
                   axes=meta.get("station_axes",{}).get(p["station"],""),
                   symmetry=meta.get("half_model",""), H=data.get("H"), V=data.get("V"))
        if methods:
            for card in data.get("critical_sets", []):
                if p["method"] != card.get("method", methods[0]):
                    continue
                if all(p[k]==card.get(k) for k in ("component","extreme","station","t")):
                    row["deck"] = card["file"]
                    row["deck_basis"] = "external aero + inertia at history time"
                    row["nodal_resultant"] = card.get("value_from_nodal_set")
                    break
        yield row


def write_manifest(out, values, base, status):
    inputs = {}
    for key in ("structure_file","aero_deck","spline_bulk","gaf_file","qhh_file","tsd_thickness",
                "tsd_camber","tsd_mean_file","tsd_mean_grid","gust_psd_file","aic_correction_file","gust_profile_file","initial_trim"):
        if not values.get(key):
            continue
        path = (Path(base)/str(values[key])).resolve()
        if path.is_file():
            inputs[key] = dict(file=str(path),sha256=digest(path))
    for i,name in enumerate(str(values.get("tsd_sections") or "").replace(",", " ").split()[1::2]):
        path = (Path(base)/str(name)).resolve()
        if path.is_file():
            inputs[f"section_{i}"] = dict(file=str(path),sha256=digest(path))
    for row in out.load_records:
        if row.get("deck"):
            row["deck_sha256"] = digest(out.dir/row["deck"])
    case = getattr(out,"case",None)
    deck = getattr(case,"extra",{}).get("nastran_fe")
    flags = {k:v for k,v in out.summary.items() if k.endswith("_converged") and isinstance(v,bool)}
    manifest = dict(schema=1,status=status,model=values["model"],mode=values["mode"],inputs=inputs,
                    config_sha256=digest(out.dir/"config_resolved.txt"),
                    convergence=flags, conditions={k:values[k] for k in
                    ("mach","velocity","density","altitude","speed_of_sound","aero_method","nmodes","symmetry")
                    if k in values}, records=out.load_records)
    if getattr(out, "load_histories", None):
        manifest["histories"] = {}
        for source, info in out.load_histories.items():
            manifest["histories"][source] = dict(info, sha256=digest(out.dir/info["file"]),
                                                   source_sha256=digest(out.dir/source))
        manifest["structure"] = values.get("structure")
    boundary = out.summary.get("flutter_pk_boundary") or {}
    pk = out.summary.get("flutter_pk") or {}
    manifest["quality"] = dict(analysis_status=status,
        tsd_mean=flags.get("tsd_mean_converged"),tsd_linear_residual=out.summary.get("tsd_max_linear_residual"),
        pk_sweep=flags.get("flutter_pk_converged"),
        pk_root=boundary.get("converged") if isinstance(boundary,dict) else None,
        mach_matched=pk.get("mach_matched") if isinstance(pk,dict) else None,
        experiment="not assessed by launcher")
    modal = getattr(case,"modal",None)
    if getattr(modal,"freq_hz",None) is not None:
        manifest["mode_frequencies_hz"] = [float(x) for x in modal.freq_hz if math.isfinite(x)]
    if deck is not None:
        from .io.nastran_fe import classify_cards, scan_card_names
        counts,_,missing = scan_card_names(deck.deck.path)
        manifest["structural_cards"] = classify_cards(counts)
        manifest["missing_includes"] = missing
        manifest["fe"] = dict(skipped_by_fe=deck.deck.skipped,unsupported=deck.deck.unsupported)
    aero = getattr(case,"extra",{}).get("aero_deck")
    if aero is not None:
        if getattr(aero, "zaero", False):
            from .io.zaero_deck import READ_CARDS
        else:
            from .io.nastran_aero import READ_CARDS
        from .io.nastran_aero import APPROX_SPLINES
        from .io.nastran_fe import scan_card_names
        counts,_,_ = scan_card_names(str(Path(base)/str(values["aero_deck"])))
        manifest["aero"] = dict(recognized={k:n for k,n in counts.items() if k in READ_CARDS},
                                approximate={k:n for k,n in counts.items() if k in APPROX_SPLINES},
                                skipped=getattr(aero,"skipped",{}),unsupported=getattr(aero,"unsupported",{}))
    filename = out.dir/"case_manifest.json"
    filename.write_text(json.dumps(manifest,indent=2,ensure_ascii=False,default=str,allow_nan=False),encoding="utf8")
    out.file(filename.name,"data","Input hashes, convergence and coincident station loads")


def envelope(directories):
    """Keep complete vectors at governing times. Never mix incompatible axes, methods or baselines."""
    winners = {}
    for d in map(Path,directories):
        data = json.loads((d/"case_manifest.json").read_text(encoding="utf8"))
        if data["schema"]!=1 or data["status"]!="ok" or not all(data["convergence"].values()):
            raise ValueError(f"{d}: failed or inconclusive calculation")
        if data["config_sha256"] != digest(d/"config_resolved.txt"):
            raise ValueError(f"{d}: config changed")
        if not data["records"]:
            raise ValueError(f"{d}: no deterministic load histories with peaks")
        for source, info in data.get("histories", {}).items():
            if digest(d/source) != info["source_sha256"] or digest(d/info["file"]) != info["sha256"]:
                raise ValueError(f"{d}: load history changed")
        for row in data["records"]:
            key = tuple(row[k] for k in ("station","axes","symmetry","net","basis","method","component","extreme"))
            key += (row.get("mass_source"), row.get("load_scope"))
            if not row["axes"] or row["net"] is None or row["extreme"] not in ("max","min"):
                raise ValueError(f"{d}: unknown load basis or axes")
            if not all(math.isfinite(row[k]) for k in ("value","t",*set(row).intersection(COMPONENTS))):
                raise ValueError(f"{d}: non-finite peak")
            if row["component"] not in COMPONENTS or row.get(row["component"]) != row["value"]:
                raise ValueError(f"{d}: inconsistent peak vector")
            if row.get("deck") and digest(d/row["deck"]) != row["deck_sha256"]:
                raise ValueError(f"{d}: nodal load set changed")
            sign = 1 if row["extreme"]=="max" else -1
            if key not in winners or sign*row["value"] > sign*winners[key]["value"]:
                winners[key] = dict(row,directory=str(d.resolve()),config_sha256=data["config_sha256"],
                                    conditions=json.dumps(data["conditions"],sort_keys=True))
    return list(winners.values())


def write_envelope(dirs, target):
    rows = envelope(dirs)
    if not rows:
        raise ValueError("no comparable load records")
    columns = list(dict.fromkeys(k for row in rows for k in row))
    with Path(target).open("w",newline="",encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f,fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories",nargs="+")
    parser.add_argument("--out",required=True)
    args = parser.parse_args()
    print(len(write_envelope(args.directories,args.out)), "governing vectors")
