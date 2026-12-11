"""
GFP thermal shift assay 解析スクリプト（Agilent Mx3000P / MxPro）

処理フロー
1) MxPro出力データとSample Sheetを読み込む
2) 各温度で複数回取得されたendpoint値を平均する
3) Sample SheetのWell情報を結合する
4) ブランクを温度ごとに差し引く
5) 低温側・高温側の蛍光を用いて0-1に正規化する
6) 下降型シグモイド曲線をフィットし、見かけのTmを求める
7) Excel、Raw plot、Normalized plot、Tm plotを出力する

"""

from __future__ import annotations

import copy
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter

plt.rcParams["font.family"] = "Arial"


# ========================= ユーザー設定（入出力） =========================

# --- 入力ファイル ---
# 下の3行を自分のファイルパスに書き換えてください。
# ファイルをこの.pyファイルと同じフォルダに置く場合は、そのまま使えます。
script_dir = Path(__file__).resolve().parent
thermal_shift_file = script_dir / "20260720_Vector_EGFP_PolyE.xlsx"             # MxProから出力したデータ
sample_sheet_file = script_dir / "Sample_Sheet.xlsx"       # サンプル情報

# 例：絶対パスを直接指定する場合
# thermal_shift_file = Path("/path/to/data.xlsx")
# sample_sheet_file = Path("/path/to/Sample_Sheet.xlsx")

# --- 出力先 ---
path = script_dir / "thermal_shift_analysis"
result_file = path / "thermal_shift_results.xlsx"
rawplot_file = path / "Raw_plot.png"
normalizedplot_file = path / "Normalized_plot.png"
tmplot_file = path / "Tm_plot.png"

# ========================= ユーザー設定（サンプル） =========================

# 蛍光ブランクとして差し引くSample名
blank_sample = ["Vector"]

# 解析・図から除外するSample名
# 外れ値のWellもSample SheetでSampleをEmptyにすれば除外できます。
exclude_sample = ["Empty"]

# 図と結果の表示順。 [] の場合はSample Sheetに最初に出てきた順を自動使用します。
sample_name = ["EGFP", "PolyE"]

# MxProデータに複数のDyeが含まれる場合に解析するDye名。NoneにするとDyeで絞り込みません。
DYE_NAME = "SYBR"

# ========================= ユーザー設定（解析） =========================

# 正規化に使う温度範囲 [°C]
# native：変性前の低温側、unfolded：変性後の高温側
NATIVE_BASELINE_RANGE = (25.0, 30.0)
UNFOLDED_BASELINE_RANGE = (85.0, 90.0)

# 検出器の飽和判定
SATURATION_THRESHOLD = 65500.0

# True：飽和点をシグモイドフィットから除外
# False：飽和点も含めてフィットし、QC欄で警告する
EXCLUDE_SATURATED_POINTS_FROM_FIT = False

# フィット品質の警告基準
FIT_R2_THRESHOLD = 0.95

# ========================= ユーザー設定（描画） =========================

FIGSIZE_CURVE = (8, 4)
FIGSIZE_TM = (4, 4)
DPI = 350
LINEWIDTH = 2.0
ALPHA_SD = 0.18
TITLE = "GFP thermal shift assay"

# 軸範囲。Noneなら自動設定
RAW_YLIM = None
NORMALIZED_YLIM = (-0.1, 1.2)
TM_YLIM = (70, 85)

# Raw plotにブランク試料も表示するか
PLOT_BLANK_IN_RAW = True


# ========================= 共通関数 =========================

def normalize_column_name(name: object) -> str:
    """列名を比較しやすい形式に変換する。"""
    text = str(name).strip().lower()
    text = re.sub(r"[^a-z0-9]+", "_", text).strip("_")
    return text


def load_first_sheet(file_path: Path) -> pd.DataFrame:
    """Excelの先頭シートを読み込む。"""
    if not file_path.exists():
        raise FileNotFoundError(f"ファイルが見つかりません: {file_path}")
    return pd.read_excel(file_path, sheet_name=0)


def well_number_to_name(number: int) -> str:
    """MxProのWell番号 1–96 を A1–H12 に変換する。"""
    if not 1 <= number <= 96:
        raise ValueError(f"Well番号は1–96である必要があります: {number}")
    row = (number - 1) // 12
    column = (number - 1) % 12 + 1
    return f"{chr(ord('A') + row)}{column}"


def normalize_well(value: object) -> str:
    """Well表記をA1–H12に統一する。"""
    if pd.isna(value):
        return ""

    text = str(value).strip().upper()
    try:
        number = int(float(text))
        return well_number_to_name(number)
    except ValueError:
        pass

    match = re.fullmatch(r"([A-H])\s*0*([1-9]|1[0-2])", text)
    if match is None:
        raise ValueError(f"認識できないWell表記です: {value}")
    return f"{match.group(1)}{int(match.group(2))}"


def get_sample_order(sample_sheet_df: pd.DataFrame) -> list[str]:
    """Sample Sheet順またはユーザー指定順を返す。"""
    excluded = {str(x).casefold() for x in exclude_sample}
    blanks = {str(x).casefold() for x in blank_sample}

    if sample_name:
        return [
            str(x)
            for x in sample_name
            if str(x).casefold() not in excluded and str(x).casefold() not in blanks
        ]

    order: list[str] = []
    for value in sample_sheet_df["Sample"]:
        value = str(value)
        key = value.casefold()
        if key in excluded or key in blanks:
            continue
        if value not in order:
            order.append(value)
    return order


# ========================= データ読み込み・整形 =========================

def read_thermal_shift_data(file_path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """MxProデータを読み込み、必要な列を整形する。"""
    raw_df = load_first_sheet(file_path)
    rename = {column: normalize_column_name(column) for column in raw_df.columns}
    df = raw_df.rename(columns=rename).copy()

    aliases = {
        "Well_raw": ["well"],
        "Cycle": ["cycle", "cycle_number"],
        "Fluorescence": ["fluorescence", "fluorescence_r", "r"],
        "Temperature": ["temperature", "temperature_c"],
    }

    resolved: dict[str, str] = {}
    for new_name, candidates in aliases.items():
        found = next((column for column in candidates if column in df.columns), None)
        if found is None:
            raise ValueError(
                f"必要な列 '{new_name}' が見つかりません。\n"
                f"読み込んだ列: {list(raw_df.columns)}"
            )
        resolved[new_name] = found

    df = df.rename(columns={old: new for new, old in resolved.items()})

    # 複数Dyeを含む場合は指定Dyeだけを残す
    if DYE_NAME is not None and "dye" in df.columns:
        dye_mask = df["dye"].astype(str).str.casefold() == str(DYE_NAME).casefold()
        if not dye_mask.any():
            available = sorted(df["dye"].dropna().astype(str).unique())
            raise ValueError(f"Dye '{DYE_NAME}' が見つかりません。利用可能: {available}")
        df = df.loc[dye_mask].copy()

    for column in ["Cycle", "Fluorescence", "Temperature"]:
        df[column] = pd.to_numeric(df[column], errors="coerce")

    df = df.dropna(subset=["Well_raw", "Cycle", "Fluorescence", "Temperature"]).copy()
    df["Well"] = df["Well_raw"].map(normalize_well)
    df["Cycle"] = df["Cycle"].astype(int)

    keep_columns = ["Well", "Cycle", "Temperature", "Fluorescence"]
    if "dye" in df.columns:
        keep_columns.append("dye")
    return raw_df, df[keep_columns]


def read_sample_sheet(file_path: Path) -> pd.DataFrame:
    """Sample Sheetを読み込み、WellとSample情報を整形する。"""
    raw_df = load_first_sheet(file_path)
    rename = {column: normalize_column_name(column) for column in raw_df.columns}
    df = raw_df.rename(columns=rename).copy()

    if "well" not in df.columns or "sample" not in df.columns:
        raise ValueError(
            "Sample Sheetには少なくとも 'Well' と 'Sample' 列が必要です。\n"
            f"読み込んだ列: {list(raw_df.columns)}"
        )

    df = df.dropna(subset=["well", "sample"]).copy()
    df["Well"] = df["well"].map(normalize_well)
    df["Sample"] = df["sample"].astype(str).str.strip()

    if "number" in df.columns:
        df["number"] = df["number"].fillna("").astype(str).str.strip()
    else:
        df["number"] = "_" + df.groupby("Sample").cumcount().add(1).astype(str)

    if "sample_number" in df.columns:
        df["Sample_number"] = df["sample_number"].fillna("").astype(str).str.strip()
        missing = df["Sample_number"].eq("")
        df.loc[missing, "Sample_number"] = (
            df.loc[missing, "Sample"] + df.loc[missing, "number"]
        )
    else:
        df["Sample_number"] = df["Sample"] + df["number"]

    # 同一Sample内の反復番号
    replicate = df["number"].str.extract(r"(\d+)", expand=False)
    fallback = df.groupby("Sample").cumcount().add(1).astype(str)
    df["Replicate"] = replicate.fillna(fallback)

    if df["Well"].duplicated().any():
        duplicated = df.loc[df["Well"].duplicated(keep=False), "Well"].tolist()
        raise ValueError(f"Sample Sheet内でWellが重複しています: {duplicated}")

    if df["Sample_number"].duplicated().any():
        duplicated = df.loc[
            df["Sample_number"].duplicated(keep=False), "Sample_number"
        ].tolist()
        raise ValueError(f"Sample_numberが重複しています: {duplicated}")

    return df[["Well", "Sample", "number", "Sample_number", "Replicate"]]


def average_endpoint_reads(measurement_df: pd.DataFrame) -> pd.DataFrame:
    """各Well・各Cycleで複数回取得されたendpoint値を平均する。"""
    averaged = (
        measurement_df.groupby(["Well", "Cycle"], as_index=False, sort=False)
        .agg(
            Temperature=("Temperature", "mean"),
            Temperature_SD=("Temperature", "std"),
            Fluorescence_raw=("Fluorescence", "mean"),
            Fluorescence_raw_SD=("Fluorescence", "std"),
            Fluorescence_raw_min=("Fluorescence", "min"),
            Fluorescence_raw_max=("Fluorescence", "max"),
            Endpoint_reads=("Fluorescence", "size"),
        )
    )
    return averaged


def merge_sample_information(
    averaged_df: pd.DataFrame, sample_sheet_df: pd.DataFrame
) -> pd.DataFrame:
    """測定値にSample Sheetの情報を結合する。"""
    merged = averaged_df.merge(
        sample_sheet_df,
        on="Well",
        how="left",
        validate="many_to_one",
    )

    if merged["Sample"].isna().any():
        missing_wells = sorted(merged.loc[merged["Sample"].isna(), "Well"].unique())
        raise ValueError(f"Sample Sheetに存在しないWellがあります: {missing_wells}")

    blank_set = {str(x).casefold() for x in blank_sample}
    exclude_set = {str(x).casefold() for x in exclude_sample}
    merged["Is_blank"] = merged["Sample"].str.casefold().isin(blank_set)
    merged["Excluded"] = merged["Sample"].str.casefold().isin(exclude_set)
    return merged


# ========================= ブランク補正 =========================

def subtract_blank(merged_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """ブランク試料の平均蛍光をCycleごとに差し引く。"""
    df = merged_df.copy()
    blank_df = df.loc[df["Is_blank"]].copy()

    if blank_df.empty:
        print(
            "警告: blank_sampleに一致するサンプルが見つからないため、"
            "ブランク補正を0として続行します。",
            file=sys.stderr,
        )
        blank_curve = pd.DataFrame(
            {
                "Cycle": sorted(df["Cycle"].unique()),
                "Blank_fluorescence": 0.0,
                "Blank_fluorescence_SD": np.nan,
                "Blank_n": 0,
            }
        )
    else:
        blank_curve = (
            blank_df.groupby("Cycle", as_index=False)
            .agg(
                Blank_temperature=("Temperature", "mean"),
                Blank_fluorescence=("Fluorescence_raw", "mean"),
                Blank_fluorescence_SD=("Fluorescence_raw", "std"),
                Blank_n=("Fluorescence_raw", "count"),
            )
        )

    df = df.merge(blank_curve, on="Cycle", how="left", validate="many_to_one")
    df["Blank_fluorescence"] = df["Blank_fluorescence"].fillna(0.0)
    df["Fluorescence_corrected"] = (
        df["Fluorescence_raw"] - df["Blank_fluorescence"]
    )
    return df, blank_curve


# ========================= 正規化・Tm計算 =========================

def decreasing_sigmoid(
    temperature: np.ndarray,
    bottom: float,
    top: float,
    tm: float,
    width: float,
) -> np.ndarray:
    """下降型4-parameter sigmoid。Tmは曲線の中点。"""
    width = max(float(width), 1e-6)
    exponent = np.clip((temperature - tm) / width, -700, 700)
    return bottom + (top - bottom) / (1.0 + np.exp(exponent))


def select_baseline(
    temperature: np.ndarray,
    values: np.ndarray,
    temperature_range: tuple[float, float],
    fallback_side: str,
) -> float:
    """指定温度範囲の中央値を返し、点が少ない場合は端の点を使う。"""
    low, high = temperature_range
    mask = (
        np.isfinite(temperature)
        & np.isfinite(values)
        & (temperature >= low)
        & (temperature <= high)
    )

    if mask.sum() >= 3:
        return float(np.nanmedian(values[mask]))

    valid = np.isfinite(temperature) & np.isfinite(values)
    ordered = values[valid][np.argsort(temperature[valid])]
    if len(ordered) == 0:
        return np.nan

    n = min(8, len(ordered))
    if fallback_side == "low":
        return float(np.nanmedian(ordered[:n]))
    return float(np.nanmedian(ordered[-n:]))


def interpolate_half_tm(
    temperature: np.ndarray, normalized: np.ndarray
) -> float:
    """正規化蛍光が0.5を下向きに横切る温度を線形補間する。"""
    valid = np.isfinite(temperature) & np.isfinite(normalized)
    temperature = temperature[valid]
    normalized = normalized[valid]
    if len(temperature) < 2:
        return np.nan

    order = np.argsort(temperature)
    temperature = temperature[order]
    normalized = normalized[order]

    crossings = np.where(
        (normalized[:-1] >= 0.5) & (normalized[1:] < 0.5)
    )[0]
    if len(crossings) == 0:
        return np.nan

    i = crossings[0]
    y1, y2 = normalized[i], normalized[i + 1]
    x1, x2 = temperature[i], temperature[i + 1]
    if y1 == y2:
        return float((x1 + x2) / 2.0)
    return float(x1 + (0.5 - y1) * (x2 - x1) / (y2 - y1))


def derivative_tm(
    temperature: np.ndarray, normalized: np.ndarray
) -> tuple[float, np.ndarray, np.ndarray]:
    """正規化曲線の最急減少点からTmを求める。"""
    valid = np.isfinite(temperature) & np.isfinite(normalized)
    if valid.sum() < 5:
        return np.nan, np.full_like(normalized, np.nan), np.full_like(normalized, np.nan)

    temp_valid = temperature[valid]
    norm_valid = normalized[valid]
    order = np.argsort(temp_valid)
    temp_valid = temp_valid[order]
    norm_valid = norm_valid[order]

    # 欠損を補間し、Savitzky–Golayで軽く平滑化
    norm_valid = pd.Series(norm_valid).interpolate(limit_direction="both").to_numpy()
    window = min(11, len(norm_valid) if len(norm_valid) % 2 == 1 else len(norm_valid) - 1)
    if window >= 5:
        smoothed_valid = savgol_filter(
            norm_valid,
            window_length=window,
            polyorder=min(3, window - 2),
        )
    else:
        smoothed_valid = norm_valid

    derivative_valid = np.gradient(smoothed_valid, temp_valid)
    tm = float(temp_valid[np.nanargmin(derivative_valid)])

    smoothed_all = np.full_like(normalized, np.nan, dtype=float)
    derivative_all = np.full_like(normalized, np.nan, dtype=float)
    valid_indices = np.where(valid)[0][order]
    smoothed_all[valid_indices] = smoothed_valid
    derivative_all[valid_indices] = derivative_valid
    return tm, smoothed_all, derivative_all


def normalize_and_fit_curve(
    curve_df: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, object]]:
    """1 Wellの曲線を正規化し、シグモイドフィットとTm計算を行う。"""
    curve = curve_df.sort_values("Temperature").copy()
    temperature = curve["Temperature"].to_numpy(dtype=float)
    fluorescence = curve["Fluorescence_corrected"].to_numpy(dtype=float)

    native_baseline = select_baseline(
        temperature,
        fluorescence,
        NATIVE_BASELINE_RANGE,
        fallback_side="low",
    )
    unfolded_baseline = select_baseline(
        temperature,
        fluorescence,
        UNFOLDED_BASELINE_RANGE,
        fallback_side="high",
    )
    amplitude = native_baseline - unfolded_baseline

    if not np.isfinite(amplitude) or amplitude <= 0:
        normalized = np.full_like(fluorescence, np.nan, dtype=float)
    else:
        normalized = (fluorescence - unfolded_baseline) / amplitude

    curve["Native_baseline"] = native_baseline
    curve["Unfolded_baseline"] = unfolded_baseline
    curve["Normalized_fluorescence"] = normalized

    tm_half = interpolate_half_tm(temperature, normalized)
    tm_derivative, smoothed, derivative = derivative_tm(temperature, normalized)
    curve["Smoothed_normalized"] = smoothed
    curve["dNormalized_dT"] = derivative

    # 4-parameter sigmoid fit
    fit_mask = np.isfinite(temperature) & np.isfinite(normalized)
    if EXCLUDE_SATURATED_POINTS_FROM_FIT:
        fit_mask &= curve["Fluorescence_raw_max"].to_numpy() < SATURATION_THRESHOLD

    tm_fit = np.nan
    fit_width = np.nan
    fit_bottom = np.nan
    fit_top = np.nan
    fit_r2 = np.nan
    fit_status = "not fitted"
    fitted_normalized = np.full_like(normalized, np.nan, dtype=float)

    if fit_mask.sum() >= 8 and np.isfinite(amplitude) and amplitude > 0:
        fit_temperature = temperature[fit_mask]
        fit_values = normalized[fit_mask]

        initial_tm = tm_half
        if not np.isfinite(initial_tm):
            initial_tm = tm_derivative
        if not np.isfinite(initial_tm):
            initial_tm = float(np.nanmedian(fit_temperature))

        p0 = [0.0, 1.0, initial_tm, 1.5]
        lower_bounds = [-1.0, 0.2, float(np.nanmin(fit_temperature)), 0.05]
        upper_bounds = [0.8, 2.0, float(np.nanmax(fit_temperature)), 20.0]

        try:
            parameters, _ = curve_fit(
                decreasing_sigmoid,
                fit_temperature,
                fit_values,
                p0=p0,
                bounds=(lower_bounds, upper_bounds),
                maxfev=50000,
            )
            fit_bottom, fit_top, tm_fit, fit_width = map(float, parameters)
            fitted_normalized = decreasing_sigmoid(temperature, *parameters)

            predicted_for_fit = decreasing_sigmoid(fit_temperature, *parameters)
            residual_ss = float(np.sum((fit_values - predicted_for_fit) ** 2))
            total_ss = float(np.sum((fit_values - np.mean(fit_values)) ** 2))
            fit_r2 = 1.0 - residual_ss / total_ss if total_ss > 0 else np.nan
            fit_status = "ok"
        except Exception as error:
            fit_status = f"failed: {type(error).__name__}"

    curve["Fitted_normalized"] = fitted_normalized

    saturated_points = int(
        (curve["Fluorescence_raw_max"] >= SATURATION_THRESHOLD).sum()
    )
    saturation_fraction = saturated_points / len(curve) if len(curve) > 0 else np.nan

    metrics = {
        "Tm_fit_C": tm_fit,
        "Tm_half_C": tm_half,
        "Tm_derivative_C": tm_derivative,
        "Fit_width_C": fit_width,
        "Fit_bottom": fit_bottom,
        "Fit_top": fit_top,
        "Fit_R2": fit_r2,
        "Native_baseline": native_baseline,
        "Unfolded_baseline": unfolded_baseline,
        "Amplitude": amplitude,
        "Saturated_temperature_points": saturated_points,
        "Saturation_fraction": saturation_fraction,
        "Saturation_flag": saturated_points > 0,
        "Fit_status": fit_status,
    }
    return curve, metrics


def analyze_all_wells(
    corrected_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """全Wellを解析し、Well別・Sample別のTm表を作る。"""
    processed_parts: list[pd.DataFrame] = []
    well_rows: list[dict[str, object]] = []

    for sample_number, curve in corrected_df.groupby("Sample_number", sort=False):
        is_blank = bool(curve["Is_blank"].iloc[0])
        is_excluded = bool(curve["Excluded"].iloc[0])

        if is_blank or is_excluded:
            processed = curve.sort_values("Temperature").copy()
            processed["Native_baseline"] = np.nan
            processed["Unfolded_baseline"] = np.nan
            processed["Normalized_fluorescence"] = np.nan
            processed["Smoothed_normalized"] = np.nan
            processed["dNormalized_dT"] = np.nan
            processed["Fitted_normalized"] = np.nan

            saturated_points = int(
                (processed["Fluorescence_raw_max"] >= SATURATION_THRESHOLD).sum()
            )
            metrics = {
                "Tm_fit_C": np.nan,
                "Tm_half_C": np.nan,
                "Tm_derivative_C": np.nan,
                "Fit_width_C": np.nan,
                "Fit_bottom": np.nan,
                "Fit_top": np.nan,
                "Fit_R2": np.nan,
                "Native_baseline": np.nan,
                "Unfolded_baseline": np.nan,
                "Amplitude": np.nan,
                "Saturated_temperature_points": saturated_points,
                "Saturation_fraction": saturated_points / len(processed),
                "Saturation_flag": saturated_points > 0,
                "Fit_status": "skipped blank/excluded",
            }
        else:
            processed, metrics = normalize_and_fit_curve(curve)

        processed_parts.append(processed)

        row: dict[str, object] = {
            "Well": curve["Well"].iloc[0],
            "Sample": curve["Sample"].iloc[0],
            "number": curve["number"].iloc[0],
            "Sample_number": sample_number,
            "Replicate": curve["Replicate"].iloc[0],
            "Is_blank": is_blank,
            "Excluded": is_excluded,
            **metrics,
        }

        qc_flags: list[str] = []
        if is_blank or is_excluded:
            qc_flags.append("SKIPPED")
        else:
            if bool(row["Saturation_flag"]):
                qc_flags.append("SATURATED")
            if row["Fit_status"] != "ok":
                qc_flags.append("FIT_FAILED")
            if np.isfinite(row["Fit_R2"]) and float(row["Fit_R2"]) < FIT_R2_THRESHOLD:
                qc_flags.append("LOW_FIT_R2")
            if not np.isfinite(row["Amplitude"]) or float(row["Amplitude"]) <= 0:
                qc_flags.append("NONPOSITIVE_AMPLITUDE")

        row["QC_flag"] = "; ".join(qc_flags) if qc_flags else "OK"
        well_rows.append(row)

    processed_df = pd.concat(processed_parts, ignore_index=True)
    well_summary_df = pd.DataFrame(well_rows)

    usable = well_summary_df.loc[
        (~well_summary_df["Is_blank"])
        & (~well_summary_df["Excluded"])
    ].copy()

    sample_summary_df = (
        usable.groupby("Sample", as_index=False)
        .agg(
            n_wells=("Sample_number", "count"),
            n_saturated=("Saturation_flag", "sum"),
            Tm_fit_mean_C=("Tm_fit_C", "mean"),
            Tm_fit_SD_C=("Tm_fit_C", "std"),
            Tm_half_mean_C=("Tm_half_C", "mean"),
            Tm_half_SD_C=("Tm_half_C", "std"),
            Tm_derivative_mean_C=("Tm_derivative_C", "mean"),
            Tm_derivative_SD_C=("Tm_derivative_C", "std"),
            Fit_R2_mean=("Fit_R2", "mean"),
        )
    )

    order = get_sample_order(
        corrected_df[["Sample"]].drop_duplicates().reset_index(drop=True)
    )
    order_map = {sample: index for index, sample in enumerate(order)}
    sample_summary_df["_order"] = sample_summary_df["Sample"].map(order_map).fillna(10**6)
    sample_summary_df = (
        sample_summary_df.sort_values(["_order", "Sample"])
        .drop(columns="_order")
        .reset_index(drop=True)
    )

    return processed_df, well_summary_df, sample_summary_df


# ========================= 可視化 =========================

def curve_statistics(
    processed_df: pd.DataFrame,
    value_column: str,
    include_blank: bool,
) -> pd.DataFrame:
    """Sampleごとの平均・SDをCycle単位で集計する。"""
    data = processed_df.loc[~processed_df["Excluded"]].copy()
    if not include_blank:
        data = data.loc[~data["Is_blank"]]

    return (
        data.groupby(["Sample", "Cycle"], as_index=False)
        .agg(
            Temperature=("Temperature", "mean"),
            Mean=(value_column, "mean"),
            SD=(value_column, "std"),
            n=(value_column, "count"),
        )
    )


def create_rawplot(processed_df: pd.DataFrame, order: list[str]) -> None:
    """Raw fluorescenceの平均±SD曲線を保存する。"""
    stats = curve_statistics(
        processed_df,
        value_column="Fluorescence_raw",
        include_blank=PLOT_BLANK_IN_RAW,
    )

    raw_order = order.copy()
    if PLOT_BLANK_IN_RAW:
        for blank in blank_sample:
            if blank in stats["Sample"].values and blank not in raw_order:
                raw_order.insert(0, blank)

    fig, ax = plt.subplots(figsize=FIGSIZE_CURVE)
    for sample in raw_order:
        group = stats.loc[stats["Sample"] == sample].sort_values("Temperature")
        if group.empty:
            continue
        x = group["Temperature"].to_numpy(dtype=float)
        mean = group["Mean"].to_numpy(dtype=float)
        sd = group["SD"].fillna(0).to_numpy(dtype=float)
        line = ax.plot(x, mean, linewidth=LINEWIDTH, label=sample)[0]
        ax.fill_between(
            x,
            mean - sd,
            mean + sd,
            alpha=ALPHA_SD,
            color=line.get_color(),
        )

    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel("Raw GFP fluorescence")
    ax.set_title(f"Raw fluorescence: {TITLE}")
    if RAW_YLIM is not None:
        ax.set_ylim(RAW_YLIM)
    ax.legend(frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(rawplot_file, dpi=DPI)
    plt.close(fig)


def create_normalizedplot(processed_df: pd.DataFrame, order: list[str]) -> None:
    """正規化蛍光の平均±SD曲線を保存する。"""
    stats = curve_statistics(
        processed_df,
        value_column="Normalized_fluorescence",
        include_blank=False,
    )

    fig, ax = plt.subplots(figsize=FIGSIZE_CURVE)
    for sample in order:
        group = stats.loc[stats["Sample"] == sample].sort_values("Temperature")
        if group.empty:
            continue
        x = group["Temperature"].to_numpy(dtype=float)
        mean = group["Mean"].to_numpy(dtype=float)
        sd = group["SD"].fillna(0).to_numpy(dtype=float)
        line = ax.plot(x, mean, linewidth=LINEWIDTH, label=sample)[0]
        ax.fill_between(
            x,
            mean - sd,
            mean + sd,
            alpha=ALPHA_SD,
            color=line.get_color(),
        )

    ax.axhline(0.5, linestyle="--", linewidth=1, color="black")
    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel("Normalized GFP fluorescence")
    ax.set_title(f"Normalized fluorescence: {TITLE}")
    if NORMALIZED_YLIM is not None:
        ax.set_ylim(NORMALIZED_YLIM)
    ax.legend(frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(normalizedplot_file, dpi=DPI)
    plt.close(fig)


def create_tmplot(
    well_summary_df: pd.DataFrame,
    sample_summary_df: pd.DataFrame,
    order: list[str],
) -> None:
    """Tm平均±SDを棒グラフで表示し、各反復値を重ねて保存する。"""
    # Sampleの表示順を指定
    summary = (sample_summary_df.set_index("Sample").reindex(order).dropna(how="all").reset_index())
    # Tmを算出できなかったSampleを除外
    summary = summary.dropna(subset=["Tm_fit_mean_C"])
    if summary.empty:
        print("警告: Tmが算出できなかったためTm plotを作成しません。", file=sys.stderr)
        return

    # x軸位置
    x = np.arange(len(summary))

    # 平均TmとSD
    means = summary["Tm_fit_mean_C"].to_numpy(dtype=float)
    sd = summary["Tm_fit_SD_C"].fillna(0).to_numpy(dtype=float)

    fig, ax = plt.subplots(figsize=FIGSIZE_TM)

    # ===================== 棒グラフ =====================
    ax.bar(
        x,
        means,
        yerr=sd,
        width=0.5,
        capsize=4,
        linewidth=1.0,
        edgecolor="black",
        alpha=0.75,
        zorder=1,
        error_kw={
            "elinewidth": 1.2,
            "capthick": 1.2,
            "ecolor": "black",
        },
    )

    # Blankと除外Sample以外のWellを取得
    usable = well_summary_df.loc[
        (~well_summary_df["Is_blank"])
        & (~well_summary_df["Excluded"])
    ]

    # ===================== 各反復のTmを重ねる =====================
    for index, sample in enumerate(summary["Sample"]):

        values = (
            usable.loc[
                usable["Sample"] == sample,
                "Tm_fit_C",
            ]
            .dropna()
            .to_numpy(dtype=float)
        )

        if len(values) == 0:
            continue

        # 点が重ならないように横方向へ少しずらす
        if len(values) == 1:
            jitter = np.array([0.0])
        else:
            jitter = np.linspace(-0.12, 0.12, len(values))

        ax.scatter(
            np.full(len(values), index) + jitter,
            values,
            color="black",
            s=25,
            linewidth=0.5,
            edgecolor="white",
            zorder=3,
        )

    # ===================== 軸・タイトル設定 =====================
    ax.set_xticks(x)
    ax.set_xticklabels(
        summary["Sample"],
        rotation=35,
        ha="right",
    )

    ax.set_ylabel("Apparent Tm (°C)")
    ax.set_title(f"Tm: {TITLE}")

    # y軸範囲
    if TM_YLIM is not None:
        ax.set_ylim(TM_YLIM)
    else:
        all_values = usable.loc[
            usable["Sample"].isin(summary["Sample"]),
            "Tm_fit_C",
        ].dropna()

        if not all_values.empty:
            minimum = float(all_values.min())
            maximum = float(all_values.max())
            data_range = maximum - minimum

            margin = max(1.0, data_range * 0.35)

            # 棒グラフでは0から開始するとTm差が見えにくいため、
            # データ周辺だけを表示する
            ax.set_ylim(
                minimum - margin,
                maximum + margin,
            )

    # グラフの外観
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.2)
    ax.spines["bottom"].set_linewidth(1.2)

    ax.tick_params(
        axis="both",
        width=1.2,
    )

    fig.tight_layout()
    fig.savefig(
        tmplot_file,
        dpi=DPI,
        bbox_inches="tight",
    )
    plt.close(fig)


# ========================= Excel出力 =========================

def format_excel(writer: pd.ExcelWriter) -> None:
    """出力Excelを読みやすく整える。"""
    for worksheet in writer.book.worksheets:
        worksheet.freeze_panes = "A2"
        worksheet.auto_filter.ref = worksheet.dimensions

        for cell in worksheet[1]:
            font = copy.copy(cell.font)
            font.bold = True
            cell.font = font

        for column_cells in worksheet.columns:
            values = list(column_cells)[:300]
            max_length = max(
                len(str(cell.value)) if cell.value is not None else 0
                for cell in values
            )
            worksheet.column_dimensions[column_cells[0].column_letter].width = min(
                max(max_length + 2, 10),
                30,
            )


def save_excel(
    raw_measurement_df: pd.DataFrame,
    sample_sheet_df: pd.DataFrame,
    averaged_df: pd.DataFrame,
    processed_df: pd.DataFrame,
    blank_curve_df: pd.DataFrame,
    well_summary_df: pd.DataFrame,
    sample_summary_df: pd.DataFrame,
) -> None:
    """解析結果を複数シートのExcelに保存する。"""
    parameter_df = pd.DataFrame(
        {
            "Parameter": [
                "thermal_shift_file",
                "sample_sheet_file",
                "blank_sample",
                "exclude_sample",
                "DYE_NAME",
                "NATIVE_BASELINE_RANGE_C",
                "UNFOLDED_BASELINE_RANGE_C",
                "SATURATION_THRESHOLD",
                "EXCLUDE_SATURATED_POINTS_FROM_FIT",
                "FIT_R2_THRESHOLD",
            ],
            "Value": [
                thermal_shift_file.name,
                sample_sheet_file.name,
                ", ".join(blank_sample),
                ", ".join(exclude_sample),
                str(DYE_NAME),
                str(NATIVE_BASELINE_RANGE),
                str(UNFOLDED_BASELINE_RANGE),
                SATURATION_THRESHOLD,
                EXCLUDE_SATURATED_POINTS_FROM_FIT,
                FIT_R2_THRESHOLD,
            ],
        }
    )

    # 目的別に見やすい列だけを抽出した表
    blank_corrected_columns = [
        "Well",
        "Sample",
        "number",
        "Sample_number",
        "Cycle",
        "Temperature",
        "Fluorescence_raw",
        "Blank_fluorescence",
        "Fluorescence_corrected",
        "Fluorescence_raw_max",
        "Endpoint_reads",
    ]
    normalized_columns = [
        "Well",
        "Sample",
        "number",
        "Sample_number",
        "Cycle",
        "Temperature",
        "Fluorescence_corrected",
        "Native_baseline",
        "Unfolded_baseline",
        "Normalized_fluorescence",
        "Smoothed_normalized",
        "Fitted_normalized",
        "dNormalized_dT",
    ]

    with pd.ExcelWriter(result_file, engine="openpyxl") as writer:
        raw_measurement_df.to_excel(writer, sheet_name="Raw_Data", index=False)
        sample_sheet_df.to_excel(writer, sheet_name="Sample_Sheet", index=False)
        averaged_df.to_excel(writer, sheet_name="Endpoint_Average", index=False)
        processed_df[blank_corrected_columns].to_excel(
            writer,
            sheet_name="Blank_Corrected",
            index=False,
        )
        processed_df[normalized_columns].to_excel(
            writer,
            sheet_name="Normalized_and_Fit",
            index=False,
        )
        well_summary_df.to_excel(writer, sheet_name="Well_Tm", index=False)
        sample_summary_df.to_excel(writer, sheet_name="Sample_Tm", index=False)
        blank_curve_df.to_excel(writer, sheet_name="Blank_Curve", index=False)
        parameter_df.to_excel(writer, sheet_name="Parameters", index=False)
        format_excel(writer)


# ========================= Main =========================

def main() -> None:
    path.mkdir(parents=True, exist_ok=True)

    # データ読込
    raw_measurement_df, measurement_df = read_thermal_shift_data(thermal_shift_file)

    # Sample Sheet読込
    sample_sheet_df = read_sample_sheet(sample_sheet_file)

    # 各温度で3回など複数回測定された値を平均
    averaged_df = average_endpoint_reads(measurement_df)

    # Sample Sheetと結合
    merged_df = merge_sample_information(averaged_df, sample_sheet_df)

    # ブランク補正
    corrected_df, blank_curve_df = subtract_blank(merged_df)

    # 正規化、シグモイドフィット、Tm算出
    processed_df, well_summary_df, sample_summary_df = analyze_all_wells(corrected_df)

    # 表示順
    order = get_sample_order(sample_sheet_df)

    # Excel出力
    save_excel(
        raw_measurement_df,
        sample_sheet_df,
        merged_df,
        processed_df,
        blank_curve_df,
        well_summary_df,
        sample_summary_df,
    )

    # Plot出力
    create_rawplot(processed_df, order)
    create_normalizedplot(processed_df, order)
    create_tmplot(well_summary_df, sample_summary_df, order)

    print("解析が完了しました。")
    print(f"Excel: {result_file}")
    print(f"Raw plot: {rawplot_file}")
    print(f"Normalized plot: {normalizedplot_file}")
    print(f"Tm plot: {tmplot_file}")

    saturated = well_summary_df.loc[
        (~well_summary_df["Is_blank"])
        & (~well_summary_df["Excluded"])
        & (well_summary_df["Saturation_flag"]),
        "Sample_number",
    ].tolist()
    if saturated:
        print(
            "警告: 検出器の飽和が検出されました: " + ", ".join(saturated),
            file=sys.stderr,
        )
        print(
            "Tmは参考値として出力していますが、定量比較では試料を希釈した再測定を推奨します。",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
