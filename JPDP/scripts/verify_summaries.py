"""Run python JPDP/scripts/verify_summaries.py from a checkout.
Uses only the Python standard library and derived aggregate tables.
The historical TableS4 heading filename corresponds to final Appendix Table S2.
WSU EXP162 2026 has conflicting inoculation annotations. Treat its status as unresolved.
No plot-level data are required or reconstructed by this check.
"""
import csv
import hashlib
from math import isclose
from pathlib import Path

root = Path(__file__).resolve().parents[1] / "summaries"
digests = {
    "Table1_Descriptive_Overview.csv": "e82e12b3f1c1cf89f70f689136a54f79a93dd8c52b5b71b19c92f3e58da10299",
    "TableS1_SiteYear_Summary.csv": "435802df9edf486c3a02de5feccec44495ab9eabb2f2e97c750dc76799d651fd",
    "TableS4_Matched_Heading_Ridge_and_CatBoost.csv": "cf13d1a0c3551695d7bd968895f362328d3e769d470496b18ff541c99a036a68",
    "Bootstrap_CI_Summary.csv": "02bac90499df2f41b406418e48690c257ea8528945344aff449e7ead4ace8270",
    "Error_Decomposition_All.csv": "742d92069a02484b037a3d079ada7117b719326a0bd328b07cb1717fd668965b",
    "Table3_Relative_Yield_Sensitivity.csv": "e4143e0b13ac56eed9a124abb58c47243227f841a5195a887ede02f51893e861",
    "Failure_Case_Diagnostics.csv": "b48d0656a73208d796a05627b31f695b37674207ad26ab435bcc632fde872a00",
    "Heading_Increments.csv": "07c47b8bb100d2b261ee10422ef106a8df55a032d0d71021966a7322b8208555",
    "NestedCV_Sensitivity.csv": "4ed8f702fe331cee20202340aa2c5ba83a1bd20418ce8c571452570893843970",
    "WSU_AUDPC_Annual_QA.csv": "94f7b2d3a6ee25693b89e71ec59f07d9f163ffd44632712972ad091571cac54d",

}
tables = {}
for filename, expected in digests.items():
    file = root / filename
    if hashlib.sha256(file.read_bytes()).hexdigest() != expected:
        raise ValueError(filename)
    with file.open(encoding="utf-8-sig", newline="") as source:
        tables[file.stem] = list(csv.DictReader(source))


def check(a, b):
    if not isclose(a, b, abs_tol=1e-9, rel_tol=0):
        raise ValueError((a, b))


series = tables["Error_Decomposition_All"]
for row in series:
    check(float(row["delta_mse"]), float(row["delta_mbe_squared"]) + float(row["delta_variance"]))
    check(float(row["gain_mae"]), float(row["base_mae"]) - float(row["disease_mae"]))

heading = {(r["design"], r["algorithm"], r["model"]): r
           for r in tables["TableS4_Matched_Heading_Ridge_and_CatBoost"]}
for r in tables["Heading_Increments"]:
    key = r["design"], r["algorithm"]
    for weight in ("pooled", "macro"):
        check(float(heading[key + (r["baseline"],)][weight]) -
              float(heading[key + (r["added"],)][weight]), float(r[weight]))
check(float(heading["Later", "CatBoost", "M0"]["pooled"]) -
      float(heading["Later", "CatBoost", "M2"]["pooled"]), 6.462370219897)
key_fields = ("design", "algorithm", "representation", "env")
fixed = {tuple(r[c] for c in key_fields): r for r in tables["Bootstrap_CI_Summary"]}
for name in ("NestedCV_Sensitivity", "Table3_Relative_Yield_Sensitivity"):
    check(len(tables[name]), 34)
    for r in tables[name]:
        original = fixed[tuple(r[c] for c in key_fields)]
        for weight in ("pooled", "macro"):
            check(float(original[weight]), float(r[weight + "_gain_mae_fixed"]))
print("PASS: 10 summary digests, error components, paired gains and heading contrasts")
