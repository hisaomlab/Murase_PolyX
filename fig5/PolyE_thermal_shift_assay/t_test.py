from pathlib import Path

import pandas as pd
from scipy.stats import ttest_ind

# ========= 入力 =========
# GFP_thermal_shift_analysis.py の出力（このファイルと同じフォルダの thermal_shift_analysis/ 内）
FILE = Path(__file__).resolve().parent / "thermal_shift_analysis" / "thermal_shift_results.xlsx"
SHEET = "Well_Tm"

# ========= データ読み込み =========
df = pd.read_excel(FILE, sheet_name=SHEET)

# Blank・除外データを除く
df = df[(~df["Is_blank"]) & (~df["Excluded"])]

# ========= 比較したい組み合わせ =========
comparisons = [
    ("EGFP", "PolyE")
]

# ========= 検定 =========
for sample1, sample2 in comparisons:

    x = df.loc[df["Sample"] == sample1, "Tm_fit_C"]
    y = df.loc[df["Sample"] == sample2, "Tm_fit_C"]

    t, p = ttest_ind(x, y, equal_var=False)

    print("--------------------------------")
    print(f"{sample1} vs {sample2}")
    print(f"{sample1}: {x.mean():.2f} ± {x.std(ddof=1):.2f} (n={len(x)})")
    print(f"{sample2}: {y.mean():.2f} ± {y.std(ddof=1):.2f} (n={len(y)})")
    print(f"t = {t:.3f}")
    print(f"p = {p:.4f}")