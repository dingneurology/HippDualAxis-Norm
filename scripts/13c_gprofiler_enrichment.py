#!/usr/bin/env python3
"""
Step 13c: Official g:Profiler (University of Tartu) Whole-Genome Pathway Enrichment
Using domain-specific background (all ~15,000 hippocampal-expressed AHBA genes)
for Posterior Tau-Axis vs Anterior Non-AD-Axis and CA1/Sub vs CA4/DG genes.
"""

import csv
import os
import pathlib
import requests

OUT_DIR = pathlib.Path(os.environ.get("HIPPDUALAXIS_ANALYSIS_DIR", ".")) / "results_step13_ahba"
URL = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"


def run_gprofiler(name: str, query_file: pathlib.Path, bg_genes: list[str]):
    genes = [g.strip() for g in query_file.read_text(encoding="utf-8").splitlines() if g.strip()]
    if len(genes) < 5:
        print(f"[SKIP] {name}: only {len(genes)} genes")
        return []
    payload = {
        "organism": "hsapiens",
        "query": genes,
        "sources": ["GO:BP", "GO:CC", "GO:MF", "REAC", "KEGG"],
        "user_threshold": 0.05,
        "significance_threshold_method": "fdr",
        "domain_scope": "custom",
        "background": bg_genes,
        "no_evidences": False,
    }
    print(f"Querying g:Profiler [{name}] ({len(genes)} query genes vs {len(bg_genes)} hippocampal background)...")
    r = requests.post(URL, json=payload, timeout=90)
    r.raise_for_status()
    res = r.json().get("result", [])
    rows = []
    for item in res:
        rows.append({
            "axis_set": name,
            "source": item.get("source"),
            "term_id": item.get("native"),
            "term_name": item.get("name"),
            "p_adj_fdr": item.get("p_value"),
            "term_size": item.get("term_size"),
            "query_size": item.get("query_size"),
            "intersection_size": item.get("intersection_size"),
            "precision": round(item.get("precision", 0.0), 4),
            "recall": round(item.get("recall", 0.0), 4),
            "fold_enrichment": round((item.get("intersection_size", 0) / max(item.get("query_size", 1), 1)) /
                                     max(item.get("term_size", 1) / max(len(bg_genes), 1), 1e-9), 2),
        })
    rows.sort(key=lambda x: x["p_adj_fdr"])
    print(f"  -> {len(rows)} significant pathways (BH-FDR < 0.05)")
    for top in rows[:6]:
        print(f"     [{top['source']}] {top['term_name']} (q={top['p_adj_fdr']:.2e}, k={top['intersection_size']}/{top['term_size']}, FE={top['fold_enrichment']}x)")
    return rows


def main():
    bg = [g.strip() for g in (OUT_DIR / "gprof_background_all_hipp_genes.txt").read_text(encoding="utf-8").splitlines() if g.strip()]
    all_rows = []
    for nm, fn in [
        ("Posterior_Tau_Axis", "gprof_posterior_tau_axis_genes.txt"),
        ("Anterior_NonAD_Axis", "gprof_anterior_nonad_axis_genes.txt"),
        ("CA1_Subiculum_Axis", "gprof_ca1sub_axis_genes.txt"),
        ("CA4_DG_Axis", "gprof_ca4dg_axis_genes.txt"),
    ]:
        all_rows.extend(run_gprofiler(nm, OUT_DIR / fn, bg))

    out_csv = OUT_DIR / "step13_ahba_gprofiler_pathways.csv"
    if all_rows:
        with open(out_csv, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
            w.writeheader()
            w.writerows(all_rows)
        print(f"\nSAVED: {out_csv} ({len(all_rows)} rows)")
    else:
        print("\nWARNING: 0 enriched pathways returned.")


if __name__ == "__main__":
    main()
