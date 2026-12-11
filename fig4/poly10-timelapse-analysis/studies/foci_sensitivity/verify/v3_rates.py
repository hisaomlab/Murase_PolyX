"""Held-out rates (fields not used in tuning) vs the report: FP-control, Vector, agg-prone wells."""
import os
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "scripts"))  # repository scripts/
import common  # noqa: E402
import analysis_common as ac  # noqa: E402
B = common.load_config()["output_dir"]  # analysis output root (config output_dir)
V = B + "/05_aggregation/sensitivity_2026-10/verify"
SEL = B + "/05_aggregation/sensitivity_2026-10/selection"
cfg = common.load_config()
edges = ac.expression_bins(cfg)
h = pd.read_parquet(V + "/heldout_cells.parquet")
h["el"] = h.call_eligible.fillna(False).astype(bool)
h["ag"] = h.analysis_grade.fillna(False).astype(bool)
h["cur"], h["new"] = h.n_prev > 0, h.n_new > 0
print("cells", len(h), "frames", h.groupby(["dataset", "well", "field", "timepoint"]).ngroups)
print("n_prev != production n_foci:", int((h.n_prev != h.n_prod).sum()), "| n_prod NaN:", int(h.n_prod.isna().sum()))
print("n_new != independent selection:", int((h.n_new != h.n_indep).sum()))
print("response rel err (max over checked frames):", h.resp_rel_err.max())
out = []


def rate(m, col):
    return float(h.loc[m, col].mean()) if m.any() else np.nan


for ds in ("GFP", "RFP"):
    for kind in ("fp_control", "vector", "agg_prone"):
        base = (h.dataset == ds) & (h.kind == kind)
        for sub, m in (("call_eligible", base & h.el), ("analysis_grade", base & h.ag)):
            out.append(dict(dataset=ds, kind=kind, cells=sub, n=int(m.sum()), cur=rate(m, "cur"), new=rate(m, "new"),
                            new_only=int((m & h.new & ~h.cur).sum()), lost=int((m & h.cur & ~h.new).sum())))
r = pd.DataFrame(out)
print(r.to_string())
r.to_csv(V + "/heldout_rates.csv", index=False)

# FP-control expression bins (call-eligible, >= 100 cells), same edges as the sweep
tb = pd.read_csv(SEL + "/fp_bins_current_vs_chosen.csv")
rows = []
for ds in ("GFP", "RFP"):
    m = (h.dataset == ds) & (h.kind == "fp_control") & h.el
    g = h[m]
    b = np.clip(np.digitize(g.log10_mean_bc.to_numpy(float), edges) - 1, 0, len(edges) - 2)
    for bi in np.unique(b):
        s = g[b == bi]
        rows.append(dict(dataset=ds, bin_log10_lo=float(edges[bi]), n=len(s), cur=s.cur.mean(), new=s.new.mean()))
fb = pd.DataFrame(rows).merge(tb.rename(columns={"n_cells": "n_tune", "current": "cur_tune", "chosen": "new_tune"}),
                              on=["dataset", "bin_log10_lo"], how="outer").sort_values(["dataset", "bin_log10_lo"])
fb.to_csv(V + "/heldout_fp_bins.csv", index=False)
print(fb.round(4).to_string())
for ds in ("GFP", "RFP"):
    q = fb[(fb.dataset == ds) & (fb.n >= 100)]
    print(ds, "held-out worst bin cur %.3f (%s)  new %.3f (%s)" % (q.cur.max(), q.bin_log10_lo[q.cur.idxmax()],
                                                                 q.new.max(), q.bin_log10_lo[q.new.idxmax()]))

# Vector by expression (all analysis-grade: autofluorescence cells)
for ds in ("GFP", "RFP"):
    g = h[(h.dataset == ds) & (h.kind == "vector") & h.ag]
    print(ds, "Vector analysis-grade by log10 bin:\n",
          g.assign(b=(g.log10_mean_bc // 0.5) * 0.5).groupby("b").agg(n=("cur", "size"), cur=("cur", "mean"),
                                                                     new=("new", "mean")).round(4).to_string())
# agg-prone wells
wr = pd.read_csv(SEL + "/well_rates_current_vs_chosen.csv").drop_duplicates()
g = h[(h.kind == "agg_prone") & h.el].groupby(["dataset", "well"]).agg(n=("cur", "size"), cur=("cur", "mean"),
                                                                        new=("new", "mean")).reset_index()
g["dataset_well"] = g.dataset + "_" + g.well
g = g.merge(wr.rename(columns={"n_cells": "n_tune", "current": "cur_tune", "chosen": "new_tune"}), on="dataset_well",
            how="left")
print(g.drop(columns="dataset_well").round(3).to_string())
g.to_csv(V + "/heldout_well_rates.csv", index=False)
