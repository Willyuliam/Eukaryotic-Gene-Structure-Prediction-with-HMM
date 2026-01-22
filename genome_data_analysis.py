import argparse
import csv
import os
import glob
from typing import Dict, List, Tuple, Optional
from pathlib import Path


# -----------------------------
# 工具：文件定位
# -----------------------------
def find_one_file(base_dir: str, pattern: str) -> str:
    hits = glob.glob(os.path.join(base_dir, "**", pattern), recursive=True)
    if not hits:
        raise FileNotFoundError(f"未找到文件: pattern={pattern} (base_dir={base_dir})")
    hits = sorted(hits, key=lambda p: (len(p), p))
    return hits[0]


def ensure_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)


# -----------------------------
# FASTA：全局统计 + 最长 N-run（修复跨行问题）
# -----------------------------
def fasta_global_stats_and_longest_nrun(path: str) -> Dict[str, object]:
    total = 0
    gc = 0
    n = 0
    lower = 0

    longest = 0
    longest_start = None  # 1-based

    cur_len = 0
    cur_start = None  # 1-based

    with open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                continue
            seq = line.strip()
            if not seq:
                continue
            for ch in seq:
                total += 1
                if ch.islower():
                    lower += 1

                uch = ch.upper()
                if uch == "N":
                    n += 1
                    if cur_len == 0:
                        cur_start = total
                    cur_len += 1
                else:
                    if uch == "G" or uch == "C":
                        gc += 1
                    if cur_len > longest:
                        longest = cur_len
                        longest_start = cur_start
                    cur_len = 0
                    cur_start = None

    # 文件末尾如果以 N 结束
    if cur_len > longest:
        longest = cur_len
        longest_start = cur_start

    gc_incl = gc / total if total else 0.0
    eff = total - n
    gc_excl = gc / eff if eff else 0.0
    n_frac = n / total if total else 0.0
    lower_frac = lower / total if total else 0.0

    return {
        "length": total,
        "GC_content_including_N": gc_incl,
        "GC_content_excluding_N": gc_excl,
        "N_fraction": n_frac,
        "lowercase_fraction": lower_frac,
        "longest_N_run_len": longest,
        "longest_N_run_start_1based": longest_start,
    }


# -----------------------------
# FASTA：窗口统计（流式）
# -----------------------------
def fasta_window_stats(path: str, window_size: int) -> List[Dict[str, object]]:
    # 每个窗口累计：len, gc, n, lower
    win_len: List[int] = []
    win_gc: List[int] = []
    win_n: List[int] = []
    win_lower: List[int] = []

    def ensure(idx: int) -> None:
        while len(win_len) <= idx:
            win_len.append(0)
            win_gc.append(0)
            win_n.append(0)
            win_lower.append(0)

    pos = 0  # 0-based stream position for window routing (but output start/end is 1-based)
    with open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                continue
            seq = line.strip()
            if not seq:
                continue
            i = 0
            L = len(seq)
            while i < L:
                idx = pos // window_size
                ensure(idx)
                end = (idx + 1) * window_size
                take = min(L - i, end - pos)
                seg = seq[i:i + take]

                seg_len = len(seg)
                win_len[idx] += seg_len
                # 计数
                n_count = 0
                gc_count = 0
                lower_count = 0
                for ch in seg:
                    if ch.islower():
                        lower_count += 1
                    uch = ch.upper()
                    if uch == "N":
                        n_count += 1
                    elif uch == "G" or uch == "C":
                        gc_count += 1

                win_n[idx] += n_count
                win_gc[idx] += gc_count
                win_lower[idx] += lower_count

                pos += seg_len
                i += seg_len

    total_len = pos
    rows: List[Dict[str, object]] = []
    for idx in range(len(win_len)):
        ws = idx * window_size + 1
        we = min((idx + 1) * window_size, total_len)
        Lw = win_len[idx]
        Nw = win_n[idx]
        GCw = win_gc[idx]
        low = win_lower[idx]

        gc_incl = GCw / Lw if Lw else 0.0
        eff = Lw - Nw
        gc_excl = GCw / eff if eff else 0.0
        n_frac = Nw / Lw if Lw else 0.0
        low_frac = low / Lw if Lw else 0.0

        rows.append({
            "window_start": ws,
            "window_end": we,
            "window_len": Lw,
            "GC_content_including_N": gc_incl,
            "GC_content_excluding_N": gc_excl,
            "N_content": n_frac,
            "lowercase_content": low_frac,
        })
    return rows


# -----------------------------
# GFF3：解析 attributes
# -----------------------------
def parse_gff3_attributes(attr: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    parts = attr.split(";")
    for kv in parts:
        if not kv:
            continue
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
    return out


# -----------------------------
# GFF3：收集区间（all & protein_coding）
# -----------------------------
def load_gff3_intervals(gff3_path: str) -> Dict[str, object]:
    gene_biotype: Dict[str, str] = {}
    tx_biotype: Dict[str, str] = {}

    # intervals: list of (start,end) 1-based inclusive
    all_exons: List[Tuple[int, int]] = []
    all_cdss: List[Tuple[int, int]] = []
    all_utrs: List[Tuple[int, int]] = []

    pc_exons: List[Tuple[int, int]] = []
    pc_cdss: List[Tuple[int, int]] = []
    pc_utrs: List[Tuple[int, int]] = []

    all_genes: List[Tuple[int, int]] = []
    pc_genes: List[Tuple[int, int]] = []
    all_txs: List[Tuple[int, int]] = []
    pc_txs: List[Tuple[int, int]] = []

    # 用于窗口 feature count（gene/transcript）
    gene_features: List[Tuple[int, int, bool]] = []      # (s,e,is_pc)
    transcript_features: List[Tuple[int, int, bool]] = []# (s,e,is_pc)

    def is_pc_parents(parents: List[str]) -> bool:
        for pid in parents:
            if tx_biotype.get(pid, "") == "protein_coding":
                return True
        return False

    with open(gff3_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            ftype = cols[2]
            try:
                s = int(cols[3])
                e = int(cols[4])
            except Exception:
                continue
            attrs = parse_gff3_attributes(cols[8])
            fid = attrs.get("ID")
            parent = attrs.get("Parent", "")
            biotype = attrs.get("biotype") or attrs.get("gene_biotype") or attrs.get("transcript_biotype") or ""

            if ftype == "gene":
                if fid:
                    gene_biotype[fid] = biotype
                all_genes.append((s, e))
                is_pc = (biotype == "protein_coding")
                if is_pc:
                    pc_genes.append((s, e))
                gene_features.append((s, e, is_pc))

            elif ftype in ("mRNA", "transcript"):
                # 推断 transcript 是否 protein_coding：优先用自身字段，否则继承 parent gene
                bt = biotype
                if parent:
                    for pg in parent.split(","):
                        if gene_biotype.get(pg) == "protein_coding":
                            bt = "protein_coding"
                            break
                        if bt == "":
                            bt = gene_biotype.get(pg, bt)
                if fid:
                    tx_biotype[fid] = bt

                all_txs.append((s, e))
                is_pc = (bt == "protein_coding")
                if is_pc:
                    pc_txs.append((s, e))
                transcript_features.append((s, e, is_pc))

            elif ftype == "exon":
                all_exons.append((s, e))
                parents = parent.split(",") if parent else []
                if parents and is_pc_parents(parents):
                    pc_exons.append((s, e))

            elif ftype == "CDS":
                all_cdss.append((s, e))
                parents = parent.split(",") if parent else []
                if parents and is_pc_parents(parents):
                    pc_cdss.append((s, e))

            elif ftype in ("five_prime_UTR", "three_prime_UTR"):
                all_utrs.append((s, e))
                parents = parent.split(",") if parent else []
                if parents and is_pc_parents(parents):
                    pc_utrs.append((s, e))

    return {
        "all_exons": all_exons,
        "all_cdss": all_cdss,
        "all_utrs": all_utrs,
        "pc_exons": pc_exons,
        "pc_cdss": pc_cdss,
        "pc_utrs": pc_utrs,
        "gene_features": gene_features,
        "transcript_features": transcript_features,
    }


def merge_intervals(intervals: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [list(intervals[0])]
    for s, e in intervals[1:]:
        ls, le = merged[-1]
        if s <= le + 1:
            if e > le:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    return [(a, b) for a, b in merged]


# -----------------------------
# 覆盖度：把 merged intervals 投影到窗口
# -----------------------------
def add_coverage_from_merged(merged: List[Tuple[int, int]], cov: List[int], seq_len: int, window_size: int) -> None:
    num_windows = len(cov)
    for s, e in merged:
        w0 = (s - 1) // window_size
        w1 = (e - 1) // window_size
        if w0 < 0:
            w0 = 0
        if w1 >= num_windows:
            w1 = num_windows - 1
        for w in range(w0, w1 + 1):
            ws = w * window_size + 1
            we = min((w + 1) * window_size, seq_len)
            os_ = max(s, ws)
            oe_ = min(e, we)
            if os_ <= oe_:
                cov[w] += (oe_ - os_ + 1)


def add_feature_count(features: List[Tuple[int, int, bool]], counts_all: List[int], counts_pc: List[int],
                      seq_len: int, window_size: int) -> None:
    num_windows = len(counts_all)
    for s, e, is_pc in features:
        w0 = (s - 1) // window_size
        w1 = (e - 1) // window_size
        if w0 < 0:
            w0 = 0
        if w1 >= num_windows:
            w1 = num_windows - 1
        for w in range(w0, w1 + 1):
            counts_all[w] += 1
            if is_pc:
                counts_pc[w] += 1


def compute_gff3_window_table(gff3_path: str, seq_len: int, window_size: int) -> List[Dict[str, object]]:
    num_windows = (seq_len + window_size - 1) // window_size

    # coverage in bp
    all_exon_cov = [0] * num_windows
    all_cds_cov = [0] * num_windows
    all_utr_cov = [0] * num_windows
    pc_exon_cov = [0] * num_windows
    pc_cds_cov = [0] * num_windows
    pc_utr_cov = [0] * num_windows

    gene_all = [0] * num_windows
    gene_pc = [0] * num_windows
    tx_all = [0] * num_windows
    tx_pc = [0] * num_windows

    data = load_gff3_intervals(gff3_path)

    all_exons_m = merge_intervals(data["all_exons"])
    all_cdss_m = merge_intervals(data["all_cdss"])
    all_utrs_m = merge_intervals(data["all_utrs"])
    pc_exons_m = merge_intervals(data["pc_exons"])
    pc_cdss_m = merge_intervals(data["pc_cdss"])
    pc_utrs_m = merge_intervals(data["pc_utrs"])

    add_coverage_from_merged(all_exons_m, all_exon_cov, seq_len, window_size)
    add_coverage_from_merged(all_cdss_m, all_cds_cov, seq_len, window_size)
    add_coverage_from_merged(all_utrs_m, all_utr_cov, seq_len, window_size)
    add_coverage_from_merged(pc_exons_m, pc_exon_cov, seq_len, window_size)
    add_coverage_from_merged(pc_cdss_m, pc_cds_cov, seq_len, window_size)
    add_coverage_from_merged(pc_utrs_m, pc_utr_cov, seq_len, window_size)

    add_feature_count(data["gene_features"], gene_all, gene_pc, seq_len, window_size)
    add_feature_count(data["transcript_features"], tx_all, tx_pc, seq_len, window_size)

    rows: List[Dict[str, object]] = []
    for w in range(num_windows):
        ws = w * window_size + 1
        we = min((w + 1) * window_size, seq_len)
        L = we - ws + 1

        rows.append({
            "window_start": ws,
            "window_end": we,
            "window_len": L,

            "all_exon_coverage": all_exon_cov[w] / L,
            "all_CDS_coverage": all_cds_cov[w] / L,
            "all_UTR_coverage": all_utr_cov[w] / L,

            "pc_exon_coverage": pc_exon_cov[w] / L,
            "pc_CDS_coverage": pc_cds_cov[w] / L,
            "pc_UTR_coverage": pc_utr_cov[w] / L,

            "all_gene_feature_count": gene_all[w],
            "pc_gene_feature_count": gene_pc[w],
            "all_transcript_feature_count": tx_all[w],
            "pc_transcript_feature_count": tx_pc[w],
        })
    return rows


# -----------------------------
# N-run & segments（按长 N-run 切段）
# -----------------------------
def find_n_runs(path: str, min_len: int) -> Tuple[List[Tuple[int, int, int]], int]:
    runs: List[Tuple[int, int, int]] = []
    pos = 0
    cur = 0
    start = None

    with open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                continue
            seq = line.strip()
            if not seq:
                continue
            for ch in seq:
                pos += 1  # 1-based position
                if ch == "N" or ch == "n":
                    if cur == 0:
                        start = pos
                    cur += 1
                else:
                    if cur >= min_len and start is not None:
                        runs.append((start, pos - 1, cur))
                    cur = 0
                    start = None

    if cur >= min_len and start is not None:
        runs.append((start, pos, cur))

    return runs, pos


def segments_from_runs(total_len: int, runs: List[Tuple[int, int, int]]) -> List[Tuple[int, int, int]]:
    runs = sorted(runs, key=lambda x: x[0])
    segs: List[Tuple[int, int, int]] = []
    cur = 1
    for s, e, L in runs:
        if s > cur:
            segs.append((cur, s - 1, (s - cur)))
        cur = e + 1
    if cur <= total_len:
        segs.append((cur, total_len, (total_len - cur + 1)))
    return segs


def overlap_bp_with_merged(seg_s: int, seg_e: int, merged: List[Tuple[int, int]]) -> int:
    # merged 已排序且不重叠
    if not merged or seg_s > seg_e:
        return 0
    ov = 0
    # 线性扫描（chr20/21规模足够用）
    for s, e in merged:
        if e < seg_s:
            continue
        if s > seg_e:
            break
        os_ = max(seg_s, s)
        oe_ = min(seg_e, e)
        if os_ <= oe_:
            ov += (oe_ - os_ + 1)
    return ov


# -----------------------------
# CSV/TSV 输出
# -----------------------------
def write_tsv(path: str, rows: List[Dict[str, object]]) -> None:
    if not rows:
        with open(path, "wt", encoding="utf-8", newline="") as f:
            f.write("")
        return
    cols = list(rows[0].keys())
    with open(path, "wt", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def write_csv(path: str, rows: List[Dict[str, object]]) -> None:
    if not rows:
        with open(path, "wt", encoding="utf-8", newline="") as f:
            f.write("")
        return
    cols = list(rows[0].keys())
    with open(path, "wt", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def merge_by_window_start_end(a_rows: List[Dict[str, object]], b_rows: List[Dict[str, object]]) -> List[Dict[str, object]]:
    idx: Dict[Tuple[int, int], Dict[str, object]] = {}
    for r in a_rows:
        idx[(int(r["window_start"]), int(r["window_end"]))] = dict(r)
    out: List[Dict[str, object]] = []
    for r in b_rows:
        k = (int(r["window_start"]), int(r["window_end"]))
        base = idx.get(k, {"window_start": k[0], "window_end": k[1]})
        # b 覆盖 a 同名字段（一般不会）
        merged = dict(base)
        merged.update(r)
        out.append(merged)
    return out


# -----------------------------
# FASTA 片段导出（可选）
# -----------------------------
def export_fasta_segments(fasta_path: str, out_fa_path: str, segments: List[Tuple[int, int, int]], chrom: str, ver: str) -> None:
    # 逐字符流式输出（避免整条染色体读入内存）
    # 输出：每个 segment 一个条目
    seg_iter = iter(segments)
    try:
        cur_seg = next(seg_iter)
    except StopIteration:
        return

    seg_s, seg_e, seg_len = cur_seg
    pos = 0
    buf: List[str] = []

    def flush_record(s: int, e: int, seq_chars: List[str]) -> None:
        header = f">{chrom}|{ver}|{s}-{e}|len={e-s+1}"
        seq = "".join(seq_chars)
        with open(out_fa_path, "at", encoding="utf-8", newline="\n") as fo:
            fo.write(header + "\n")
            # wrap 60
            for i in range(0, len(seq), 60):
                fo.write(seq[i:i+60] + "\n")

    # 清空输出
    with open(out_fa_path, "wt", encoding="utf-8") as fo:
        fo.write("")

    with open(fasta_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                continue
            seq = line.strip()
            if not seq:
                continue
            for ch in seq:
                pos += 1
                # 跳到当前 segment 起点
                if pos < seg_s:
                    continue
                if pos > seg_e:
                    # 完成当前记录
                    flush_record(seg_s, seg_e, buf)
                    buf = []
                    # 取下一个 segment
                    try:
                        cur_seg = next(seg_iter)
                        seg_s, seg_e, seg_len = cur_seg
                    except StopIteration:
                        return
                    # 这个字符是否属于新 segment
                    if pos < seg_s:
                        continue
                # 收集字符（建议输出大写，避免混淆；如需保留大小写可去掉 upper）
                buf.append(ch.upper())

    # 文件末尾补 flush
    if buf:
        flush_record(seg_s, seg_e, buf)


# -----------------------------
# 主流程
# -----------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base_dir", required=False, help="数据根目录，可省略，默认使用脚本同级的Data目录")
    ap.add_argument("--out_dir", required=False, help="输出目录，默认analysis_out")
    ap.add_argument("--chroms", nargs="+", required=False, default=["20"], help="如: 20 21")
    ap.add_argument("--versions", nargs="+", required=False, default=["dna_sm"], help="如: dna dna_sm dna_rm")
    ap.add_argument("--window_size", type=int, default=1_000_000, help="窗口大小（默认 1,000,000）")

    ap.add_argument("--n_run_cutoff", type=int, default=1000, help="分片用的长 N-run 阈值（默认 1000）")
    ap.add_argument("--do_segments", action="store_true", help="是否输出 N-run 与 segments")
    ap.add_argument("--min_seg_len", type=int, default=100_000, help="候选片段最短长度（默认 100,000）")
    ap.add_argument("--require_pc_overlap", action="store_true", help="候选片段必须与 protein_coding 注释重叠")
    ap.add_argument("--export_segments_fasta", action="store_true", help="导出候选片段 FASTA（大写）")

    args = ap.parse_args()

    script_dir = Path(__file__).resolve().parent
    data_root = Path(args.base_dir).resolve() if args.base_dir else (script_dir / "Data")
    fa_dir = data_root / "fa"
    gff_dir = data_root / "gtf gff3"
    if not fa_dir.exists():
        raise FileNotFoundError(f"FASTA目录不存在: {fa_dir}")
    if not gff_dir.exists():
        raise FileNotFoundError(f"GFF3目录不存在: {gff_dir}")

    out_root = Path(args.out_dir).resolve() if args.out_dir else (script_dir / "analysis_out")
    ensure_dir(str(out_root))

    global_rows: List[Dict[str, object]] = []

    for chrom in args.chroms:
        gff_name = f"Homo_sapiens.GRCh38.109.chromosome.{chrom}.gff3"
        gff_path = gff_dir / gff_name
        if not gff_path.exists():
            raise FileNotFoundError(f"未找到GFF3: {gff_path}")

        seq_len = None
        fasta_for_len = None
        for pref in ["dna_sm", "dna", "dna_rm"]:
            if pref in args.versions:
                fasta_name = f"Homo_sapiens.GRCh38.{pref}.chromosome.{chrom}.fa"
                fasta_for_len = fa_dir / fasta_name
                if not fasta_for_len.exists():
                    raise FileNotFoundError(f"未找到FASTA: {fasta_for_len}")
                st = fasta_global_stats_and_longest_nrun(str(fasta_for_len))
                seq_len = int(st["length"])
                break
        if seq_len is None:
            fasta_name = f"Homo_sapiens.GRCh38.{args.versions[0]}.chromosome.{chrom}.fa"
            fasta_for_len = fa_dir / fasta_name
            if not fasta_for_len.exists():
                raise FileNotFoundError(f"未找到FASTA: {fasta_for_len}")
            st = fasta_global_stats_and_longest_nrun(str(fasta_for_len))
            seq_len = int(st["length"])

        gff_win_rows = compute_gff3_window_table(str(gff_path), seq_len, args.window_size)
        gff_win_out = os.path.join(out_root, f"chr{chrom}_gff_windows.tsv")
        write_tsv(gff_win_out, gff_win_rows)

        gff_data = load_gff3_intervals(str(gff_path))
        pc_exons_m = merge_intervals(gff_data["pc_exons"])
        pc_cdss_m = merge_intervals(gff_data["pc_cdss"])
        pc_utrs_m = merge_intervals(gff_data["pc_utrs"])
        pc_any_m = merge_intervals(gff_data["pc_exons"] + gff_data["pc_cdss"] + gff_data["pc_utrs"])

        for ver in args.versions:
            fasta_name = f"Homo_sapiens.GRCh38.{ver}.chromosome.{chrom}.fa"
            fasta_path = fa_dir / fasta_name
            if not fasta_path.exists():
                raise FileNotFoundError(f"未找到FASTA: {fasta_path}")

            st = fasta_global_stats_and_longest_nrun(str(fasta_path))
            global_rows.append({
                "chromosome": int(chrom),
                "version": ver,
                "length": int(st["length"]),
                "GC_content_including_N": float(st["GC_content_including_N"]),
                "GC_content_excluding_N": float(st["GC_content_excluding_N"]),
                "N_fraction": float(st["N_fraction"]),
                "lowercase_fraction": float(st["lowercase_fraction"]),
                "longest_N_run_len": int(st["longest_N_run_len"]),
                "longest_N_run_start_1based": st["longest_N_run_start_1based"] if st["longest_N_run_start_1based"] else "",
            })

            print(f"[chr{chrom} {ver}] "
                  f"Length={st['length']:,}, "
                  f"GC(incl N)={st['GC_content_including_N']:.4f}, "
                  f"GC(excl N)={st['GC_content_excluding_N']:.4f}, "
                  f"N={st['N_fraction']:.4f}, "
                  f"lowercase={st['lowercase_fraction']:.4f}, "
                  f"Longest N-run len={st['longest_N_run_len']:,}, "
                  f"start={st['longest_N_run_start_1based']}")

            win_rows = fasta_window_stats(str(fasta_path), args.window_size)
            win_out = os.path.join(out_root, f"chr{chrom}_{ver}_windows.csv")
            write_csv(win_out, win_rows)

            merged_rows = merge_by_window_start_end(win_rows, gff_win_rows)
            merged_out = os.path.join(out_root, f"chr{chrom}_{ver}_windows_annot.csv")
            write_csv(merged_out, merged_rows)

            if args.do_segments:
                runs, total_len = find_n_runs(str(fasta_path), args.n_run_cutoff)
                runs_out = os.path.join(out_root, f"chr{chrom}_{ver}_n_runs.tsv")
                run_rows = [{
                    "n_run_start": s,
                    "n_run_end": e,
                    "n_run_len": L
                } for (s, e, L) in runs]
                write_tsv(runs_out, run_rows)

                segs = segments_from_runs(total_len, runs)
                seg_rows = []
                for (s, e, L) in segs:
                    pc_ov = overlap_bp_with_merged(s, e, pc_any_m)
                    seg_rows.append({
                        "segment_start": s,
                        "segment_end": e,
                        "segment_len": L,
                        "pc_overlap_bp": pc_ov,
                        "pc_has_overlap": 1 if pc_ov > 0 else 0
                    })
                seg_out = os.path.join(out_root, f"chr{chrom}_{ver}_segments.tsv")
                write_tsv(seg_out, seg_rows)

                cand = []
                for r in seg_rows:
                    if int(r["segment_len"]) < args.min_seg_len:
                        continue
                    if args.require_pc_overlap and int(r["pc_has_overlap"]) == 0:
                        continue
                    cand.append(r)
                cand_out = os.path.join(out_root, f"chr{chrom}_{ver}_validation_segments.tsv")
                write_tsv(cand_out, cand)

                if args.export_segments_fasta and cand:
                    out_fa_dir = os.path.join(out_root, "segments_fasta")
                    ensure_dir(out_fa_dir)
                    out_fa_path = os.path.join(out_fa_dir, f"chr{chrom}_{ver}_validation_segments.fa")
                    segments_list = [(int(r["segment_start"]), int(r["segment_end"]), int(r["segment_len"])) for r in cand]
                    export_fasta_segments(str(fasta_path), out_fa_path, segments_list, str(chrom), ver)

    global_out = os.path.join(out_root, "comparison_global_summary.tsv")
    write_tsv(global_out, global_rows)


if __name__ == "__main__":
    main()
