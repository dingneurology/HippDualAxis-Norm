#!/usr/bin/env python3
"""
Step 13a: Download Official Allen Human Brain Atlas (AHBA) 6-Donor Microarray Archives
and extract complete genome-wide expression strictly for all human hippocampal formation
tissue samples (with exact MNI coordinates, subfield labels, and PACall presence flags).

Official Allen Institute for Brain Science public open-access endpoints:
  https://human.brain-map.org/api/v2/well_known_file_download/{FILE_ID}
"""

import io
import json
import os
import pathlib
import zipfile
import pandas as pd
import requests

OUT_DIR = pathlib.Path(os.environ.get("HIPPDUALAXIS_ANALYSIS_DIR", ".")) / "data_ahba"
OUT_DIR.mkdir(parents=True, exist_ok=True)

DONORS = [
    ("H0351.2001", "9861",  "178238387"),
    ("H0351.2002", "10021", "178238373"),
    ("H0351.1009", "12876", "178238359"),
    ("H0351.1012", "14380", "178238316"),
    ("H0351.1015", "15496", "178238266"),
    ("H0351.1016", "15697", "178236545"),
]

# Official AHBA hippocampal formation structure acronyms & name keywords
HIPP_ACRONYMS = {"CA1", "CA2", "CA3", "CA4", "DG", "S", "PrS", "PaS", "HiF", "HiH", "HiB", "HiT"}


def is_hipp_sample(row) -> bool:
    acr = str(row.get("structure_acronym", "")).strip()
    nm = str(row.get("structure_name", "")).lower()
    if acr in HIPP_ACRONYMS:
        return True
    if any(k in nm for k in ["ca1 field", "ca2 field", "ca3 field", "ca4 field", "dentate gyrus", "subiculum", "hippocamp"]):
        # Exclude parahippocampal gyrus cortex outside hippocampal formation proper unless subiculum/presubiculum
        if "parahippocampal gyrus" in nm and "subiculum" not in nm:
            return False
        return True
    return False


def main():
    all_samples = []
    probes_saved = False
    summary = []

    for uid, did, fid in DONORS:
        out_expr = OUT_DIR / f"hipp_expr_{did}.csv"
        out_pa = OUT_DIR / f"hipp_pacall_{did}.csv"
        out_ann = OUT_DIR / f"hipp_annot_{did}.csv"

        if out_expr.exists() and out_pa.exists() and out_ann.exists() and (OUT_DIR / "Probes.csv").exists():
            ann = pd.read_csv(out_ann)
            all_samples.append(ann)
            print(f"[CACHE] Donor {uid} ({did}): {len(ann)} hippocampal samples already extracted.")
            continue

        url = f"https://human.brain-map.org/api/v2/well_known_file_download/{fid}"
        print(f"Downloading AHBA Donor {uid} (donor={did}, file_id={fid}) from {url} ...")
        r = requests.get(url, stream=True, timeout=180)
        r.raise_for_status()
        buf = io.BytesIO(r.content)
        print(f"  Downloaded {len(r.content) / (1024*1024):.1f} MB; extracting hippocampal samples...")

        with zipfile.ZipFile(buf) as zf:
            names = zf.namelist()
            def find_member(target):
                for n in names:
                    if n.endswith(target):
                        return n
                raise FileNotFoundError(f"{target} not in zip: {names}")

            # 1. Read SampleAnnot.csv
            with zf.open(find_member("SampleAnnot.csv")) as f:
                annot = pd.read_csv(f)
            annot["sample_idx_1based"] = range(1, len(annot) + 1)
            annot["donor_uid"] = uid
            annot["donor_id"] = did

            hipp_mask = annot.apply(is_hipp_sample, axis=1)
            hipp_ann = annot.loc[hipp_mask].copy().reset_index(drop=True)
            hipp_cols = [0] + hipp_ann["sample_idx_1based"].tolist()  # col 0 = probe_id
            print(f"  Total samples={len(annot)} | Hippocampal samples={len(hipp_ann)} | Structures={hipp_ann['structure_acronym'].value_counts().to_dict()}")

            # 2. Save Probes.csv once (identical across all 6 AHBA donors)
            if not probes_saved and not (OUT_DIR / "Probes.csv").exists():
                with zf.open(find_member("Probes.csv")) as f:
                    (OUT_DIR / "Probes.csv").write_bytes(f.read())
                probes_saved = True

            # 3. Read strictly probe_id + hippocampal sample columns from MicroarrayExpression.csv & PACall.csv
            with zf.open(find_member("MicroarrayExpression.csv")) as f:
                expr = pd.read_csv(f, header=None, usecols=hipp_cols)
            col_names = ["probe_id"] + [f"{did}_S{idx}" for idx in hipp_ann["sample_idx_1based"].tolist()]
            expr.columns = col_names
            hipp_ann["sample_key"] = col_names[1:]

            with zf.open(find_member("PACall.csv")) as f:
                pa = pd.read_csv(f, header=None, usecols=hipp_cols)
            pa.columns = col_names

            hipp_ann.to_csv(out_ann, index=False)
            expr.to_csv(out_expr, index=False)
            pa.to_csv(out_pa, index=False)
            all_samples.append(hipp_ann)
            summary.append({"donor_uid": uid, "donor_id": did, "n_hipp_samples": len(hipp_ann)})

    combined_ann = pd.concat(all_samples, ignore_index=True)
    combined_ann.to_csv(OUT_DIR / "all6_hipp_sample_annot.csv", index=False)
    print(f"\nDONE! Combined AHBA Hippocampal Samples: N = {len(combined_ann)} across {combined_ann['donor_id'].nunique()} donors")
    print(combined_ann["structure_acronym"].value_counts())
    print("\nMNI y-coordinate range (Anterior [+] to Posterior [-]):")
    print(combined_ann.groupby("structure_acronym")["mni_y"].agg(["count", "mean", "min", "max"]).round(2))


if __name__ == "__main__":
    main()
