# -*- coding: utf-8 -*-
"""Build Supplementary Data 1: the 217 per-cancer Cox model estimates.

Inputs (all already in the repository / results): 
  results/specB/per_cancer_three.csv   (B2 rows, 217)
  data/cancer_meta.csv                 (eligible n, deaths, covariates)
  results/specB/ph_check_review.csv    (Schoenfeld PH p values, n = 217)

Output:
  results/supplementary_data/Supplementary_Data_1.xlsx

Usage: python scripts/make_supplementary_data1.py  (from the project root)
"""
import os, sys
sys.stdout.reconfigure(encoding="utf-8")
import csv
import math
from collections import OrderedDict

from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter

# same mapping / order as scripts/figs/00_tokens.R
SIG_ORDER = ["CD8_Tcell", "TLS", "IFNg_path", "cDC2", "CAF", "TAN", "Prolifer"]
SIG_MAP = {"CD8_cyto": "CD8_Tcell", "TLS": "TLS", "CAF": "CAF", "TAN": "TAN",
           "cDC2": "cDC2", "IFNg_path": "IFNg_path", "Prolifer": "Prolifer"}

def read_csv(path):
    return list(csv.DictReader(open(path, encoding="utf-8-sig")))

def main():
    outdir = os.path.join("results", "supplementary_data")
    os.makedirs(outdir, exist_ok=True)

    per = read_csv(os.path.join("results", "specB", "per_cancer_three.csv"))
    per = [r for r in per if r["version"] == "B2"]
    assert len(per) == 217, len(per)

    cm = read_csv(os.path.join("data", "cancer_meta.csv"))
    assert len(cm) == 31, len(cm)
    cm_by = {r["cancer"]: r for r in cm}

    ph = read_csv(os.path.join("results", "specB", "ph_check_review.csv"))
    assert len(ph) == 217, len(ph)
    ph_by = {(r["cancer"], r["sig"]): r for r in ph}

    cancer_order = [r["cancer"] for r in cm]           # germ-layer order (14/10/7)
    sig_rank = {s: i for i, s in enumerate(SIG_ORDER)}

    rows = []
    for r in per:
        cancer = r["cancer"]; sig = r["signature"]; pname = SIG_MAP[sig]
        meta = cm_by[cancer]
        phrow = ph_by[(cancer, sig)]
        beta = float(r["beta"]); se = float(r["se"]); n = int(r["n"])
        hr = math.exp(beta); lo = math.exp(beta - 1.96 * se); hi = math.exp(beta + 1.96 * se)
        rows.append(OrderedDict([
            ("cancer", cancer),
            ("signature", pname),
            ("germ_layer", meta["germ_layer"]),
            ("eligible_n", int(meta["eligible_n"])),
            ("deaths", int(meta["deaths"])),
            ("modeled_n", n),
            ("covariates", meta["covariates"]),
            ("HR_per_SD", hr),
            ("CI_lower", lo),
            ("CI_upper", hi),
            ("p_value", float(r["p"])),
            ("PH_signature_p", float(phrow["score_zph_p"])),
            ("PH_global_p", float(phrow["global_zph_p"])),
            ("PH_signature_violation", "yes" if float(phrow["score_zph_p"]) < 0.05 else "no"),
        ]))

    rows.sort(key=lambda d: (cancer_order.index(d["cancer"]), sig_rank[d["signature"]]))
    assert len(rows) == 217
    # consistency checks
    assert sum(1 for d in rows if d["PH_signature_violation"] == "yes") == 21

    wb = Workbook()
    ws = wb.active
    ws.title = "217 per-cancer Cox models"
    cols = list(rows[0].keys())
    ws.append(cols)
    for c in range(1, len(cols) + 1):
        cell = ws.cell(row=1, column=c)
        cell.font = Font(bold=True)
        cell.alignment = Alignment(horizontal="center", wrap_text=True)
    for d in rows:
        ws.append([d[c] for c in cols])

    fmt = {"HR_per_SD": "0.00", "CI_lower": "0.00", "CI_upper": "0.00",
           "p_value": "0.000E+00", "PH_signature_p": "0.0000", "PH_global_p": "0.0000"}
    for j, c in enumerate(cols, start=1):
        if c in fmt:
            for i in range(2, ws.max_row + 1):
                ws.cell(row=i, column=j).number_format = fmt[c]
        ws.column_dimensions[get_column_letter(j)].width = max(12, min(40, len(c) + 4))
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions

    # read-me sheet
    ws2 = wb.create_sheet("Read me")
    readme = [
        ("Supplementary Data 1. Per-cancer effect estimates for the 217 Cox models", ""),
        ("", ""),
        ("Content", "One row per cancer type x signature Cox model (31 cancer types x 7 signatures = 217)."),
        ("Signatures", "CD8_Tcell (CD8 T-cell activation/exhaustion), TLS, IFNg_path, cDC2, CAF, TAN, Prolifer."),
        ("Hazard ratio", "HR_per_SD is the hazard ratio per 1 within-cancer standard deviation of the signature score (B2 scoring), with 95% confidence interval (Wald). Multivariable Cox model adjusted for age, sex and, where available, stage (covariates column; covariates with a single level were omitted)."),
        ("p_value", "Two-sided Wald p value for the signature term."),
        ("PH_signature_p", "Schoenfeld-residual proportional-hazards test p value for the signature term (cox.zph)."),
        ("PH_global_p", "Schoenfeld-residual global test p value for the model."),
        ("PH_signature_violation", "yes when PH_signature_p < 0.05 (21 of 217 models; Table S2)."),
        ("", ""),
        ("Sources", "results/specB/per_cancer_three.csv (version B2), data/cancer_meta.csv, results/specB/ph_check_review.csv"),
        ("Generator", "scripts/make_supplementary_data1.py"),
    ]
    for i, (a, b) in enumerate(readme, start=1):
        ws2.cell(row=i, column=1, value=a)
        ws2.cell(row=i, column=2, value=b)
    ws2.cell(row=1, column=1).font = Font(bold=True, size=12)
    ws2.column_dimensions["A"].width = 28
    ws2.column_dimensions["B"].width = 110
    for i in range(1, ws2.max_row + 1):
        ws2.cell(row=i, column=2).alignment = Alignment(wrap_text=True, vertical="top")

    out = os.path.join(outdir, "Supplementary_Data_1.xlsx")
    wb.save(out)
    print("wrote", out, "rows:", len(rows))

if __name__ == "__main__":
    main()
