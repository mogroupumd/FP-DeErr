#!/usr/bin/env python3
"""Export per-element force performance (species enrichment factor, EF) for the force leaderboards.

Writes docs/data/force_species_ef_<dataset>.json for MatPES-PBE, MatPES-r2SCAN and OMat24 rattled-1000.
docs/force-species-ef.js reads these files and draws, for each FP, four periodic tables:

    acc      highly accurate force predictions     |D|F|| < 0.01 eV/A
    lfe      large-force-error atoms               |D|F|| > 1 eV/A
    joint1   joint force magnitude-angle accuracy  |D|F|| < 0.01 eV/A and Dtheta < 1 deg
    joint20  joint force magnitude-angle accuracy  |D|F|| < 0.01 eV/A and Dtheta < 20 deg

Population: each FP's own evaluated atoms, i.e. the atoms behind its leaderboard row: finite DFT force
magnitude, force-magnitude error and angle error, and |F_DFT| > 0.01 eV/A. The files hold integer counts
only; the page computes EF_{s,m} = (x_{s,m} / n_s) / (X_m / N) from them.

    n                 evaluated atoms of the element
    <crit>            of those, atoms that meet the criterion
    <crit>_parents    distinct parent materials with at least one such atom
                      (MatPES: the Materials Project ID; OMat24: the Alexandria ID that opens each sid)

Atom identity. Every FP array follows its dataset's atom order with some atoms dropped. Each array is placed
on the full atom list either by its stored structure_id/atom_index (when the source file has them) or by
matching its dft_force_magnitude values, in order and by exact equality, against the dataset's
reference population (as large_force_error_atoms/lfe_atoms.greedy_subsequence_index). The script stops if
a value cannot be placed.

Inputs (private working copy, not in this repository):
    --fpbench   codes/FPBench                      per-atom caches (data/cache/...), standardized JSON files,
                                                   large_force_error_atoms/cache*/ (elements, structures)
    --chunks    codes/Matpes/datasetchunks         MatPES-r2SCAN input chunks chunkNN/r2scan_NN.json.gz

Usage:
    python Force_error/scripts/export_species_ef.py --fpbench <...>/codes/FPBench \\
        --chunks <...>/codes/Matpes/datasetchunks --out docs/data [--datasets matpes_pbe,omat24_rattled_1000]

A new FP: add it to BOARD (leaderboard order) and SOURCES below, then rerun.
"""
import argparse
import datetime
import gzip
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

FDFT_MIN = 0.01
MIN_ATOMS = 2000
MIN_PARENTS = 10
CRITERIA = ["acc", "lfe", "joint1", "joint20"]
CRITERIA_TEXT = {
    "acc": "|\u0394|F|| < 0.01 eV/\u00c5",
    "lfe": "|\u0394|F|| > 1 eV/\u00c5",
    "joint1": "|\u0394|F|| < 0.01 eV/\u00c5 and \u0394\u03b8 < 1\u00b0",
    "joint20": "|\u0394|F|| < 0.01 eV/\u00c5 and \u0394\u03b8 < 20\u00b0",
}
FIELDS = ["n"] + [f for c in CRITERIA for f in (c, c + "_parents")]

# Display names in leaderboard order (docs/force-error.html).
BOARD = {
    "matpes_pbe": [
        "Orb", "SevenNet", "SevenNet-0", "SevenNet-Nano", "MatterSim", "MatterSim-1M", "Nequix", "MACE", "CHGNet",
        "GPTFF", "M3GNet", "UMA", "ALIGNN", "M3GNet-MatPES", "TensorNet-MatPES", "MACE-MatPES", "MACE-OMAT", "NEP89",
        "DPA4", "DPA4-Air", "GRACE", "GRACE-1L", "GRACE-2L", "GRACE-2L-large", "eqV2", "eSEN", "NequIP-OAM-S",
        "NequIP-OAM-M", "NequIP-OAM-L", "PET-OMat-XS", "PET-OMat-S", "DPA-4.1C-Air", "MACE-MH-1"],
    "matpes_r2scan": ["M3GNet-MatPES-r2SCAN", "TensorNet-MatPES-r2SCAN", "MACE-MatPES-r2SCAN"],
    "omat24_rattled_1000": [
        "MACE", "CHGNet", "M3GNet", "UMA", "M3GNet-MatPES", "TensorNet-MatPES", "MACE-MatPES", "MACE-OMAT", "Orb",
        "SevenNet", "SevenNet-0", "SevenNet-Nano", "MatterSim", "MatterSim-1M", "Nequix", "GPTFF", "NEP89", "DPA4",
        "DPA4-Air", "GRACE", "GRACE-1L", "GRACE-2L", "GRACE-2L-large", "eqV2", "eSEN", "NequIP-OAM-S",
        "NequIP-OAM-M", "NequIP-OAM-L", "PET-OMat-XS", "PET-OMat-S", "DPA-4.1C-Air", "MACE-MH-1"],
}
LABEL = {"matpes_pbe": "MatPES-PBE", "matpes_r2scan": "MatPES-r2SCAN", "omat24_rattled_1000": "OMat24 rattled-1000"}

# Per-atom caches (data/cache/<dataset>[_suffix]/<key>.npz), by display name: (suffix, key).
_CACHE = {
    "Orb": "Orb_v3_conservative_inf_omat", "SevenNet": "SevenNet_mf_ompa", "SevenNet-0": "SevenNet_0",
    "SevenNet-Nano": "SevenNet_nano_6p0", "MatterSim": "MatterSim_v1_5M", "MatterSim-1M": "MatterSim_v1_1M",
    "MACE": "Mace-MP0_medium", "CHGNet": "chgnet", "GPTFF": "GPTFF_v2", "M3GNet": "m3gnet_pes", "UMA": "UMA_s1_p1",
    "ALIGNN": "ALIGNN_FF_wt10", "M3GNet-MatPES": "m3gnet_matpes_pbe", "TensorNet-MatPES": "TensorNET_matpes_PBE",
    "MACE-MatPES": "mace_matpes_pbe", "DPA4": "DPA4_Plus_OMat24", "DPA4-Air": "DPA4_Air_OMat24",
    "GRACE": "GRACE_3L_OMAT_large_ft_AM", "GRACE-1L": "GRACE_1L_OAM", "GRACE-2L": "GRACE_2L_OAM",
    "GRACE-2L-large": "GRACE_2L_OMAT_large_ft_AM"}
CACHE = {k: ("", v) for k, v in _CACHE.items()}
CACHE["MACE-OMAT"] = ("maceomat", "MACE_OMAT_0_medium")
CACHE.update({k: ("newfps202611", v) for k, v in {
    "NequIP-OAM-S": "NequIP_OAM_S", "NequIP-OAM-M": "NequIP_OAM_M", "NequIP-OAM-L": "NequIP_OAM_L",
    "PET-OMat-XS": "PET_OMat_XS_v1_0_0", "PET-OMat-S": "PET_OMat_S_v1_0_0", "DPA-4.1C-Air": "DPA_4_1C_Air_OAM",
    "MACE-MH-1": "MACE_MH_1_omat_pbe"}.items()})

# FPs with no per-atom cache: read from a standardized results file (data/<file>), model key, stored ids?
STANDARDIZED = {
    "matpes_pbe": {
        "Nequix": ("matpes_pbe_sevennet_mattersim_nequix_gptff_orb_alignn_force_results_standardized.json", "Nequix_oam_1", True),
        "NEP89": ("matpes_pbe_nep89_dpa4plus_grace_eqv2_esen_force_results_standardized.json", "NEP89", True),
        "eqV2": ("matpes_pbe_nep89_dpa4plus_grace_eqv2_esen_force_results_standardized.json", "eqV2_31M_OMat_MP_sAlex", True),
        "eSEN": ("matpes_pbe_nep89_dpa4plus_grace_eqv2_esen_force_results_standardized.json", "eSEN_30M_OAM", True)},
    "omat24_rattled_1000": {fp: ("omat24_rattled_1000_newFP11_20260915_force_results_standardized.json", key, True)
                            for fp, key in [("Nequix", "Nequix_oam_1"), ("NEP89", "NEP89"),
                                            ("eqV2", "eqV2_31M_OMat_MP_sAlex"), ("eSEN", "eSEN_30M_OAM")]},
    "matpes_r2scan": {fp: ("matpes_r2scan_force_results_standardized.json", key, False)
                      for fp, key in [("M3GNet-MatPES-r2SCAN", "m3gnet_matpes_r2scan"),
                                      ("TensorNet-MatPES-r2SCAN", "TensorNET_matpes_R2SCAN"),
                                      ("MACE-MatPES-r2SCAN", "mace_matpes_r2scan")]},
}
ARRAYS = ("dft_force_magnitude", "force_magnitude_error", "force_angle_error")


# ----------------------------------------------------------------------------- reading standardized files
def scan_offsets(path, wanted, chunk=64 << 20):
    """{(model key, field): byte offset}. Any '"key": {' opens a block; '"field": [' belongs to it."""
    fields = set(ARRAYS) | {"structure_id", "atom_index"}
    hits = set()
    with open(path, "rb") as f:
        off, tail = 0, b""
        while True:
            b = f.read(chunk)
            if not b:
                break
            buf, base = tail + b, off - len(tail)
            for m in re.finditer(rb'"([A-Za-z0-9_\-\.]+)":\s*([\[\{])', buf):
                hits.add((base + m.start(), m.group(1).decode(), m.group(2)))
            tail, off = buf[-200:], off + len(b)
    out, block = {}, None
    for o, k, br in sorted(hits):
        if br == b"{":
            block = k
        elif k in fields and block in wanted:
            if (block, k) in out:
                raise RuntimeError(f"{path.name}: {block}/{k} appears twice")
            out[(block, k)] = o
    return out


def read_array(path, offset, integer=False, chunk=64 << 20):
    """Parse one JSON number array starting at `offset`."""
    with open(path, "rb") as f:
        f.seek(offset)
        head = f.read(200)
        f.seek(offset + head.index(b"[") + 1)
        parts = []
        while True:
            b = f.read(chunk)
            j = b.find(b"]")
            if j >= 0:
                parts.append(b[:j])
                break
            parts.append(b)
    return np.array(b"".join(parts).split(b","), dtype=np.int64 if integer else np.float64)


def greedy_index(sub, reflist):
    """Position in ref of each value of sub, matched in order by exact equality."""
    sl, n = sub.tolist(), len(reflist)
    idx = np.empty(len(sl), dtype=np.int64)
    j = 0
    for i, v in enumerate(sl):
        while j < n and reflist[j] != v:
            j += 1
        if j == n:
            raise ValueError(f"value {i} not found in the reference population in order")
        idx[i] = j
        j += 1
    return idx


# ----------------------------------------------------------------------------- datasets
def load_dataset(name, fpbench, chunks):
    """Element, parent-material code and DFT force magnitude for every atom, in dataset order."""
    lfe = fpbench / "large_force_error_atoms"
    if name in ("matpes_pbe", "omat24_rattled_1000"):
        sub = "cache" if name == "matpes_pbe" else "cache_omat24"
        atoms = np.load(lfe / sub / "atoms.npz")
        st = pd.read_csv(lfe / sub / "structures.csv")
        ref = np.load(fpbench / "data/cache" / name / "reference_population.npz")["dft_force_magnitude"]
        el, nsites = atoms["element"], atoms["nsites"]
        if not (np.allclose(atoms["abs_forces"], ref, rtol=1e-12, atol=0) and nsites.sum() == len(ref)):
            raise RuntimeError(f"{name}: atoms.npz does not follow the reference population")
        parent = st["mp_id"] if name == "matpes_pbe" else st["sid"].str.split("_").str[0]
        parent_label = ("Materials Project ID" if name == "matpes_pbe"
                        else "Alexandria ID at the start of each OMat24 sid")
    else:
        # The r2SCAN results file stores no ids. Its dft_force_magnitude was computed as
        # np.linalg.norm(forces, axis=1), which can differ from the dataset's abs_forces in the last bit,
        # so the reference is rebuilt the same way and matched exactly.
        ref, el, nsites, parent = [], [], [], []
        for i in range(20):
            raw = json.load(gzip.open(chunks / f"chunk{i:02d}" / f"r2scan_{i:02d}.json.gz", "rt"))
            for e in (raw.get("data", raw) if isinstance(raw, dict) else raw):
                sites = e["structure"]["sites"]
                if len(e["forces"]) != len(sites):
                    raise RuntimeError("r2SCAN: forces and sites differ in length")
                ref.append(np.linalg.norm(np.array(e["forces"], float), axis=1))
                el.extend(s["species"][0]["element"] for s in sites)
                nsites.append(len(sites))
                parent.append(e["provenance"]["original_mp_id"])
            del raw
        ref, el, nsites, parent = np.concatenate(ref), np.array(el), np.array(nsites), pd.Series(parent)
        parent_label = "Materials Project ID"
    pcode = pd.factorize(parent)[0].astype(np.int64)
    return dict(ref=ref, el=el, parent=np.repeat(pcode, nsites), nsites=nsites, parent_label=parent_label,
                start=np.concatenate([[0], np.cumsum(nsites)[:-1]]))


def outcome_bits(n_ref, pos, F, dF, dth):
    """uint8 per atom: bit0 evaluated, bit1 acc, bit2 lfe, bit3 joint1, bit4 joint20."""
    adF = np.abs(dF)
    ev = np.isfinite(F) & np.isfinite(dF) & np.isfinite(dth) & (np.abs(F) > FDFT_MIN)
    b = ev.astype(np.uint8)
    b |= (ev & (adF < 0.01)).astype(np.uint8) << 1
    b |= (ev & (adF > 1.0)).astype(np.uint8) << 2
    b |= (ev & (adF < 0.01) & (dth < 1)).astype(np.uint8) << 3
    b |= (ev & (adF < 0.01) & (dth < 20)).astype(np.uint8) << 4
    out = np.zeros(n_ref, np.uint8)
    out[pos] = b
    return out


def place_fp(name, fp, d, fpbench, reflist):
    """Outcome bits on the dataset atom list, and a short description of the source."""
    if fp in STANDARDIZED.get(name, {}):
        fname, key, has_ids = STANDARDIZED[name][fp]
        path = fpbench / "data" / fname
        offs = scan_offsets(path, {key})
        need = list(ARRAYS) + (["structure_id", "atom_index"] if has_ids else [])
        missing = [f for f in need if (key, f) not in offs]
        if missing:
            raise RuntimeError(f"{fname}: {key} lacks {missing}")
        arr = {f: read_array(path, offs[(key, f)], integer=f in ("structure_id", "atom_index")) for f in need}
        if has_ids:
            pos = d["start"][arr["structure_id"]] + arr["atom_index"]
            if not np.allclose(arr["dft_force_magnitude"], d["ref"][pos], rtol=1e-12, atol=0):
                raise RuntimeError(f"{fp}: stored ids do not match the reference forces")
        else:
            pos = greedy_index(arr["dft_force_magnitude"], reflist)
        src = f"data/{fname} [{key}]" + (" by stored ids" if has_ids else " by in-order matching")
    else:
        sfx, key = CACHE[fp]
        path = fpbench / "data/cache" / (name + ("_" + sfx if sfx else "")) / (key + ".npz")
        z = np.load(path)
        arr = {f: z[f] for f in ARRAYS}
        pos = greedy_index(arr["dft_force_magnitude"], reflist)
        src = f"{path.relative_to(fpbench)} by in-order matching"
    return outcome_bits(len(d["ref"]), pos, *[arr[f] for f in ARRAYS]), src


def element_table(bits, d):
    """{element: [n, acc, acc_parents, lfe, ...]} over evaluated atoms, and the all-element totals."""
    ev = (bits & 1).astype(bool)
    codes, names = pd.factorize(d["el"][ev])
    par = d["parent"][ev]
    k = len(names)
    cols = [np.bincount(codes, minlength=k)]
    totals = {}
    for i, c in enumerate(CRITERIA):
        hit = ((bits[ev] >> (i + 1)) & 1).astype(bool)
        cols.append(np.bincount(codes[hit], minlength=k))
        pairs = np.unique(codes[hit] * (int(par.max()) + 1) + par[hit])
        cols.append(np.bincount(pairs // (int(par.max()) + 1), minlength=k))
        totals[c] = int(hit.sum())
    table = {str(names[j]): [int(col[j]) for col in cols] for j in range(k)}
    return table, int(ev.sum()), totals


def export(name, fpbench, chunks, out):
    d = load_dataset(name, fpbench, chunks)
    reflist = d["ref"].tolist()
    fps = {}
    for fp in BOARD[name]:
        bits, src = place_fp(name, fp, d, fpbench, reflist)
        table, n, totals = element_table(bits, d)
        fps[fp] = {"source": src, "n": n, "x": totals,
                   "el": dict(sorted(table.items(), key=lambda kv: kv[0]))}
        print(f"  {name:20s} {fp:24s} n={n:,}  acc={100 * totals['acc'] / n:.2f} %  lfe={100 * totals['lfe'] / n:.3f} %",
              flush=True)
    doc = {
        "schema": "fp-deerr/force-species-ef/1",
        "dataset": LABEL[name],
        "generated": datetime.date.today().isoformat(),
        "generated_by": "Force_error/scripts/export_species_ef.py",
        "population": "each FP's evaluated atoms: |F_DFT| > 0.01 eV/\u00c5 (the atoms behind its leaderboard row)",
        "criteria": CRITERIA_TEXT,
        "min_atoms": MIN_ATOMS,
        "min_parents": MIN_PARENTS,
        "parent_label": d["parent_label"],
        "fields": FIELDS,
        "fps": fps,
    }
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"force_species_ef_{name}.json"
    path.write_text(json.dumps(doc, separators=(",", ":"), ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"wrote {path} ({path.stat().st_size / 1e3:.0f} kB)", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fpbench", type=Path, required=True, help="codes/FPBench (private working copy)")
    ap.add_argument("--chunks", type=Path, help="codes/Matpes/datasetchunks (needed for matpes_r2scan)")
    ap.add_argument("--out", type=Path, default=Path("docs/data"))
    ap.add_argument("--datasets", default=",".join(BOARD), help="comma-separated subset of " + ", ".join(BOARD))
    a = ap.parse_args()
    for name in a.datasets.split(","):
        if name == "matpes_r2scan" and a.chunks is None:
            ap.error("--chunks is required for matpes_r2scan")
        export(name.strip(), a.fpbench, a.chunks, a.out)


if __name__ == "__main__":
    main()
