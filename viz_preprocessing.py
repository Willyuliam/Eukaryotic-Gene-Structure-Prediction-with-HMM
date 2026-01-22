import argparse
import os
import glob
import math
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# -------------------------
# Utils
# -------------------------
def ensure_dir(p: str):
    os.makedirs(p, exist_ok=True)

def find_file(analysis_dir: str, filename: str):
    p = os.path.join(analysis_dir, filename)
    return p if os.path.exists(p) else None

def safe_read_table(path: str):
    # 自动适配 tsv/csv
    if path is None:
        return None
    _, ext = os.path.splitext(path.lower())
    if ext in [".tsv", ".txt"]:
        return pd.read_csv(path, sep="\t")
    return pd.read_csv(path)

def save_fig(out_dir: str, name: str):
    png = os.path.join(out_dir, f"{name}.png")
    pdf = os.path.join(out_dir, f"{name}.pdf")
    plt.tight_layout()
    plt.savefig(png, dpi=300)
    plt.savefig(pdf)
    plt.close()

def fmt_comma(x: float):
    try:
        return f"{int(x):,}"
    except Exception:
        return str(x)

def pick_col(df, candidates):
    for c in candidates:
        if c in df.columns:
            return c
    return None


# -------------------------
# Plot 1: Global QC compare
# -------------------------
def plot_global_qc(global_df: pd.DataFrame, out_dir: str):
    """
    期望列：
    chrom, version, length, gc_excl_n, n_fraction, lowercase_fraction
    你的 comparison_global_summary.tsv 若列名不同，会做一定兼容。
    """
    if global_df is None or global_df.empty:
        return

    # 尝试兼容列名
    chrom_col = pick_col(global_df, ["chrom", "Chrom", "chromosome"])
    ver_col = pick_col(global_df, ["version", "Version"])
    length_col = pick_col(global_df, ["length", "Length"])
    gc_col = pick_col(global_df, ["gc_excl_n", "GC_excl_N", "gc_excluding_n", "gc_exclN"])
    n_col = pick_col(global_df, ["n_fraction", "N_fraction", "N"])
    lc_col = pick_col(global_df, ["lowercase_fraction", "lowercase", "lowercase_frac"])

    if not all([chrom_col, ver_col, length_col, gc_col, n_col, lc_col]):
        # 不强行画，避免误画
        return

    df = global_df.copy()
    df["chrom"] = df[chrom_col].astype(str)
    df["version"] = df[ver_col].astype(str)
    df["key"] = df["chrom"] + "_" + df["version"]

    # 1) N_fraction bar
    plt.figure(figsize=(12, 4))
    plt.title("Global QC: N_fraction (chr × version)")
    plt.bar(df["key"], df[n_col].astype(float))
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("N_fraction")
    save_fig(out_dir, "global_qc_n_fraction")

    # 2) lowercase_fraction bar
    plt.figure(figsize=(12, 4))
    plt.title("Global QC: lowercase_fraction (soft-masked repeats)")
    plt.bar(df["key"], df[lc_col].astype(float))
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("lowercase_fraction")
    save_fig(out_dir, "global_qc_lowercase_fraction")

    # 3) GC_excl_N bar
    plt.figure(figsize=(12, 4))
    plt.title("Global QC: GC_excl_N (chr × version)")
    plt.bar(df["key"], df[gc_col].astype(float))
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("GC_excl_N")
    save_fig(out_dir, "global_qc_gc_excl_n")

    # 4) Length bar（用于报告中“数据规模一致性”）
    plt.figure(figsize=(12, 4))
    plt.title("Global QC: length (bp)")
    plt.bar(df["key"], df[length_col].astype(float))
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("bp")
    save_fig(out_dir, "global_qc_length")


# -------------------------
# Plot 2/3: Windows tracks + distributions
# -------------------------
def plot_windows(windows_df: pd.DataFrame, chrom: str, version: str, out_dir: str):
    if windows_df is None or windows_df.empty:
        return

    # 兼容列名
    start_col = pick_col(windows_df, ["window_start", "start", "win_start"])
    end_col = pick_col(windows_df, ["window_end", "end", "win_end"])
    gc_col = pick_col(windows_df, ["gc_excl_n", "GC_excl_N", "gc", "gc_excluding_n"])
    n_col = pick_col(windows_df, ["n_fraction", "N_fraction", "n", "N"])
    lc_col = pick_col(windows_df, ["lowercase_fraction", "lowercase", "lowercase_frac"])

    if start_col is None:
        # 若无 start，则用行号当作位置索引
        x = list(range(1, len(windows_df) + 1))
        xlab = "Window index"
    else:
        # 取窗口中心坐标
        s = windows_df[start_col].astype(float)
        e = windows_df[end_col].astype(float) if end_col in windows_df.columns else s
        x = (s + e) / 2.0
        xlab = "Genomic position (window center, bp)"

    prefix = f"chr{chrom}_{version}"

    # Track: N_fraction
    if n_col:
        plt.figure(figsize=(12, 4))
        plt.title(f"{prefix}: Window track of N_fraction")
        plt.plot(x, windows_df[n_col].astype(float))
        plt.xlabel(xlab)
        plt.ylabel("N_fraction")
        save_fig(out_dir, f"{prefix}_track_n_fraction")

        plt.figure(figsize=(6, 4))
        plt.title(f"{prefix}: Distribution of N_fraction")
        plt.hist(windows_df[n_col].astype(float), bins=50)
        plt.xlabel("N_fraction")
        plt.ylabel("count")
        save_fig(out_dir, f"{prefix}_hist_n_fraction")

    # Track: lowercase_fraction
    if lc_col:
        plt.figure(figsize=(12, 4))
        plt.title(f"{prefix}: Window track of lowercase_fraction (repeats)")
        plt.plot(x, windows_df[lc_col].astype(float))
        plt.xlabel(xlab)
        plt.ylabel("lowercase_fraction")
        save_fig(out_dir, f"{prefix}_track_lowercase_fraction")

        plt.figure(figsize=(6, 4))
        plt.title(f"{prefix}: Distribution of lowercase_fraction")
        plt.hist(windows_df[lc_col].astype(float), bins=50)
        plt.xlabel("lowercase_fraction")
        plt.ylabel("count")
        save_fig(out_dir, f"{prefix}_hist_lowercase_fraction")

    # Track: GC_excl_N
    if gc_col:
        plt.figure(figsize=(12, 4))
        plt.title(f"{prefix}: Window track of GC_excl_N")
        plt.plot(x, windows_df[gc_col].astype(float))
        plt.xlabel(xlab)
        plt.ylabel("GC_excl_N")
        save_fig(out_dir, f"{prefix}_track_gc_excl_n")

        plt.figure(figsize=(6, 4))
        plt.title(f"{prefix}: Distribution of GC_excl_N")
        plt.hist(windows_df[gc_col].astype(float), bins=50)
        plt.xlabel("GC_excl_N")
        plt.ylabel("count")
        save_fig(out_dir, f"{prefix}_hist_gc_excl_n")

    # Scatter: GC vs N（如果两者都有）
    if gc_col and n_col:
        plt.figure(figsize=(6, 5))
        plt.title(f"{prefix}: GC_excl_N vs N_fraction (windows)")
        plt.scatter(windows_df[gc_col].astype(float), windows_df[n_col].astype(float), s=8)
        plt.xlabel("GC_excl_N")
        plt.ylabel("N_fraction")
        save_fig(out_dir, f"{prefix}_scatter_gc_vs_n")


# -------------------------
# Plot 4: N-runs
# -------------------------
def plot_n_runs(nruns_df: pd.DataFrame, chrom: str, version: str, out_dir: str):
    if nruns_df is None or nruns_df.empty:
        return

    # 兼容列名
    len_col = pick_col(nruns_df, ["run_len", "length", "len", "n_run_len"])
    start_col = pick_col(nruns_df, ["start", "run_start", "pos_start"])
    if len_col is None:
        return

    prefix = f"chr{chrom}_{version}"

    # histogram of run lengths (log-scale x 更稳，但这里用原始 + 可选 log10)
    lens = nruns_df[len_col].astype(float)

    plt.figure(figsize=(6, 4))
    plt.title(f"{prefix}: N-run length distribution")
    plt.hist(lens, bins=60)
    plt.xlabel("N-run length (bp)")
    plt.ylabel("count")
    save_fig(out_dir, f"{prefix}_hist_n_run_length")

    # log10 length distribution（看极端长 run）
    plt.figure(figsize=(6, 4))
    plt.title(f"{prefix}: log10(N-run length) distribution")
    plt.hist(lens.apply(lambda x: math.log10(max(1.0, x))), bins=60)
    plt.xlabel("log10(length)")
    plt.ylabel("count")
    save_fig(out_dir, f"{prefix}_hist_log10_n_run_length")

    # Top 10 table（做成简单条形图）
    top = nruns_df.sort_values(by=len_col, ascending=False).head(10).copy()
    labels = []
    if start_col and start_col in top.columns:
        for _, r in top.iterrows():
            labels.append(f"start={fmt_comma(r[start_col])}")
    else:
        labels = [f"run{i+1}" for i in range(len(top))]

    plt.figure(figsize=(10, 4))
    plt.title(f"{prefix}: Top 10 longest N-runs")
    plt.bar(labels, top[len_col].astype(float))
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("length (bp)")
    save_fig(out_dir, f"{prefix}_top10_n_runs")


# -------------------------
# Plot 5/6/7: Segment state summaries
# -------------------------
def plot_segment_states(seg_df: pd.DataFrame, overall_df: pd.DataFrame, chrom: str, version: str, out_dir: str):
    if seg_df is None or seg_df.empty:
        return

    prefix = f"chr{chrom}_{version}"

    # 需要的列
    # union_*_frac, rep_*_frac
    union_cols = ["union_CDS_frac", "union_UTR5_frac", "union_UTR3_frac", "union_IN_frac", "union_IG_frac"]
    rep_cols = ["rep_CDS_frac", "rep_UTR5_frac", "rep_UTR3_frac", "rep_IN_frac", "rep_IG_frac"]
    conflict_col = "union_conflict_frac"
    pc_col = "pc_genic_fraction"
    len_col = "segment_len"
    id_col = "segment_id"

    if id_col not in seg_df.columns:
        seg_df = seg_df.copy()
        seg_df[id_col] = list(range(1, len(seg_df) + 1))

    # 逐 segment：union 堆叠柱
    if all(c in seg_df.columns for c in union_cols):
        plt.figure(figsize=(12, 5))
        plt.title(f"{prefix}: 5-state composition per segment (union)")
        x = seg_df[id_col].astype(int).tolist()
        bottom = [0.0] * len(x)
        for c in union_cols:
            vals = seg_df[c].astype(float).tolist()
            plt.bar(x, vals, bottom=bottom, label=c.replace("union_", "").replace("_frac", ""))
            bottom = [b + v for b, v in zip(bottom, vals)]
        plt.xlabel("segment_id")
        plt.ylabel("fraction")
        plt.legend(ncol=5, fontsize=9, loc="upper right")
        save_fig(out_dir, f"{prefix}_segments_union_stacked")

    # 逐 segment：rep_tx 堆叠柱
    if all(c in seg_df.columns for c in rep_cols):
        plt.figure(figsize=(12, 5))
        plt.title(f"{prefix}: 5-state composition per segment (rep_tx)")
        x = seg_df[id_col].astype(int).tolist()
        bottom = [0.0] * len(x)
        for c in rep_cols:
            vals = seg_df[c].astype(float).tolist()
            plt.bar(x, vals, bottom=bottom, label=c.replace("rep_", "").replace("_frac", ""))
            bottom = [b + v for b, v in zip(bottom, vals)]
        plt.xlabel("segment_id")
        plt.ylabel("fraction")
        plt.legend(ncol=5, fontsize=9, loc="upper right")
        save_fig(out_dir, f"{prefix}_segments_rep_stacked")

    # Overall：union vs rep 两根堆叠柱
    if overall_df is not None and not overall_df.empty:
        # 你 overall 文件中是 union_*_frac / rep_*_frac
        need_overall = ["union_CDS_frac", "union_UTR5_frac", "union_UTR3_frac", "union_IN_frac", "union_IG_frac",
                        "rep_CDS_frac", "rep_UTR5_frac", "rep_UTR3_frac", "rep_IN_frac", "rep_IG_frac"]
        if all(c in overall_df.columns for c in need_overall):
            row = overall_df.iloc[0]
            plt.figure(figsize=(8, 5))
            plt.title(f"{prefix}: Overall 5-state composition (union vs rep_tx)")
            labels = ["union", "rep_tx"]
            bottoms = [0.0, 0.0]

            order = [("CDS", "UTR5", "UTR3", "IN", "IG")]
            # 按状态堆叠
            for state in ["CDS", "UTR5", "UTR3", "IN", "IG"]:
                u = float(row[f"union_{state}_frac"])
                r = float(row[f"rep_{state}_frac"])
                plt.bar([0, 1], [u, r], bottom=bottoms, label=state)
                bottoms = [bottoms[0] + u, bottoms[1] + r]

            plt.xticks([0, 1], labels)
            plt.ylabel("fraction")
            plt.legend(ncol=5, fontsize=9, loc="upper right")
            save_fig(out_dir, f"{prefix}_overall_union_vs_rep_stacked")

    # 难度分层：pc_genic_fraction vs union_conflict_frac（点大小=segment_len）
    if pc_col in seg_df.columns and conflict_col in seg_df.columns and len_col in seg_df.columns:
        plt.figure(figsize=(6, 5))
        plt.title(f"{prefix}: Difficulty stratification (pc_genic vs conflict)")
        sizes = seg_df[len_col].astype(float)
        sizes = (sizes / sizes.max()) * 200 + 20  # scale for visibility
        plt.scatter(seg_df[pc_col].astype(float), seg_df[conflict_col].astype(float), s=sizes)
        for _, r in seg_df.iterrows():
            plt.text(float(r[pc_col]), float(r[conflict_col]), str(int(r[id_col])), fontsize=9)
        plt.xlabel("pc_genic_fraction")
        plt.ylabel("union_conflict_frac")
        save_fig(out_dir, f"{prefix}_scatter_pc_genic_vs_conflict")

    # 冲突条形图（逐 segment）
    if conflict_col in seg_df.columns:
        plt.figure(figsize=(10, 4))
        plt.title(f"{prefix}: union_conflict_frac per segment")
        x = seg_df[id_col].astype(int).tolist()
        plt.bar(x, seg_df[conflict_col].astype(float))
        plt.xlabel("segment_id")
        plt.ylabel("union_conflict_frac")
        save_fig(out_dir, f"{prefix}_bar_conflict_per_segment")


# -------------------------
# Main
# -------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analysis_dir", required=True, help="例如 analysis_out")
    ap.add_argument("--out_dir", required=True, help="输出图目录，例如 figures")
    ap.add_argument("--chroms", nargs="+", default=["20", "21"], help="例如 20 21")
    ap.add_argument("--versions", nargs="+", default=["dna_sm"], help="例如 dna dna_sm dna_rm")
    args = ap.parse_args()

    ensure_dir(args.out_dir)

    # Global summary
    global_path = find_file(args.analysis_dir, "comparison_global_summary.tsv")
    global_df = safe_read_table(global_path)
    if global_df is not None:
        plot_global_qc(global_df, args.out_dir)

    # Per chrom/version plots
    for chrom in args.chroms:
        for ver in args.versions:
            # windows
            w_path = find_file(args.analysis_dir, f"chr{chrom}_{ver}_windows.csv")
            w_df = safe_read_table(w_path)
            if w_df is not None:
                plot_windows(w_df, chrom, ver, args.out_dir)

            # n_runs
            nr_path = find_file(args.analysis_dir, f"chr{chrom}_{ver}_n_runs.tsv")
            nr_df = safe_read_table(nr_path)
            if nr_df is not None:
                plot_n_runs(nr_df, chrom, ver, args.out_dir)

            # segment state summaries
            seg_path = find_file(args.analysis_dir, f"chr{chrom}_{ver}_segment_state_summary.tsv")
            seg_df = safe_read_table(seg_path)
            overall_path = find_file(args.analysis_dir, f"chr{chrom}_{ver}_segment_state_summary_overall.tsv")
            overall_df = safe_read_table(overall_path)

            if seg_df is not None:
                plot_segment_states(seg_df, overall_df, chrom, ver, args.out_dir)

    print(f"[OK] Figures written to: {args.out_dir}")

if __name__ == "__main__":
    main()
