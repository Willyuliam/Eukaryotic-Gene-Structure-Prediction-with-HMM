import argparse
import bisect
import csv
import glob
import os
from typing import Dict, List, Tuple, Optional, Iterable

Interval = Tuple[int, int]


# -------------------------
# 通用：文件定位/IO
# -------------------------
def find_one_file(base_dir: str, pattern: str) -> str:
    hits = glob.glob(os.path.join(base_dir, "**", pattern), recursive=True)
    if not hits:
        raise FileNotFoundError(f"未找到文件: pattern={pattern} (base_dir={base_dir})")
    hits = sorted(hits, key=lambda p: (len(p), p))
    return hits[0]


def ensure_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)


def read_tsv(path: str) -> List[Dict[str, str]]:
    with open(path, "rt", encoding="utf-8", errors="replace", newline="") as f:
        sample = f.read(4096)
        f.seek(0)
        dialect = csv.Sniffer().sniff(sample, delimiters="\t,")
        reader = csv.DictReader(f, dialect=dialect)
        return [row for row in reader]


def write_tsv(path: str, rows: List[Dict[str, object]]) -> None:
    ensure_dir(os.path.dirname(path) or ".")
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


# -------------------------
# 区间运算
# -------------------------
def merge_intervals(iv: List[Interval]) -> List[Interval]:
    if not iv:
        return []
    iv = sorted(iv)
    out = [list(iv[0])]
    for s, e in iv[1:]:
        ls, le = out[-1]
        if s <= le + 1:
            if e > le:
                out[-1][1] = e
        else:
            out.append([s, e])
    return [(a, b) for a, b in out]


def union_intervals(*lists: List[Interval]) -> List[Interval]:
    all_iv: List[Interval] = []
    for L in lists:
        all_iv.extend(L)
    return merge_intervals(all_iv)


def intersect_intervals(a: List[Interval], b: List[Interval]) -> List[Interval]:
    # a,b should be merged and sorted
    i = j = 0
    out: List[Interval] = []
    while i < len(a) and j < len(b):
        s1, e1 = a[i]
        s2, e2 = b[j]
        s = max(s1, s2)
        e = min(e1, e2)
        if s <= e:
            out.append((s, e))
        if e1 < e2:
            i += 1
        else:
            j += 1
    return merge_intervals(out)


def subtract_intervals(a: List[Interval], b: List[Interval]) -> List[Interval]:
    # returns a \ b, both merged
    out: List[Interval] = []
    j = 0
    for s, e in a:
        cur = s
        while j < len(b) and b[j][1] < cur:
            j += 1
        k = j
        while k < len(b) and b[k][0] <= e:
            bs, be = b[k]
            if bs > cur:
                out.append((cur, min(e, bs - 1)))
            cur = max(cur, be + 1)
            if cur > e:
                break
            k += 1
        if cur <= e:
            out.append((cur, e))
    return merge_intervals(out)


class IntervalIndex:
    """对 merged intervals 做快速 overlap_len"""
    def __init__(self, merged: List[Interval]):
        self.merged = merged
        self.ends = [e for _, e in merged]

    def overlap_len(self, seg_s: int, seg_e: int) -> int:
        if seg_s > seg_e or not self.merged:
            return 0
        idx = bisect.bisect_left(self.ends, seg_s)
        ov = 0
        for s, e in self.merged[idx:]:
            if s > seg_e:
                break
            os_ = max(seg_s, s)
            oe_ = min(seg_e, e)
            if os_ <= oe_:
                ov += (oe_ - os_ + 1)
        return ov


def count_raw_overlaps(seg_s: int, seg_e: int, intervals_sorted_by_start: List[Interval]) -> int:
    """计数：与 [seg_s, seg_e] 有任意重叠的 raw interval 数量"""
    if not intervals_sorted_by_start or seg_s > seg_e:
        return 0
    starts = [s for s, _ in intervals_sorted_by_start]
    # 所有 start <= seg_e 的区间都可能与 seg 重叠
    hi = bisect.bisect_right(starts, seg_e)
    cnt = 0
    for s, e in intervals_sorted_by_start[:hi]:
        if e >= seg_s:
            cnt += 1
    return cnt


# -------------------------
# GFF3 解析
# -------------------------
def parse_attrs(attr: str) -> Dict[str, str]:
    d: Dict[str, str] = {}
    for part in attr.strip().split(";"):
        if not part:
            continue
        if "=" in part:
            k, v = part.split("=", 1)
            d[k] = v
    return d


class GFF3Data:
    def __init__(self):
        self.gene_biotype: Dict[str, str] = {}
        self.gene_span: Dict[str, Interval] = {}
        self.tx_biotype: Dict[str, str] = {}
        self.tx_span: Dict[str, Interval] = {}
        self.tx_to_genes: Dict[str, List[str]] = {}
        self.tx_strand: Dict[str, str] = {}

        self.exons_by_tx: Dict[str, List[Interval]] = {}
        self.cds_by_tx: Dict[str, List[Interval]] = {}
        self.utr5_by_tx: Dict[str, List[Interval]] = {}
        self.utr3_by_tx: Dict[str, List[Interval]] = {}

        # 便于 per-segment 计数的 gene/tx raw spans（pc/all）
        self.gene_features: List[Tuple[int, int, bool]] = []
        self.tx_features: List[Tuple[int, int, bool]] = []

    def add_interval(self, table: Dict[str, List[Interval]], txid: str, s: int, e: int):
        table.setdefault(txid, []).append((s, e))


def load_gff3(gff3_path: str) -> GFF3Data:
    data = GFF3Data()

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
            strand = cols[6]
            attrs = parse_attrs(cols[8])

            fid = attrs.get("ID", "")
            parent = attrs.get("Parent", "")
            biotype = attrs.get("biotype") or attrs.get("gene_biotype") or attrs.get("transcript_biotype") or ""

            if ftype == "gene":
                if not fid:
                    continue
                data.gene_biotype[fid] = biotype
                data.gene_span[fid] = (s, e)
                is_pc = (biotype == "protein_coding")
                data.gene_features.append((s, e, is_pc))

            elif ftype in ("mRNA", "transcript"):
                if not fid:
                    continue
                genes = [p for p in parent.split(",") if p] if parent else []
                data.tx_to_genes[fid] = genes
                # 优先使用自身 biotype；否则继承 parent gene
                bt = biotype
                if not bt and genes:
                    for gid in genes:
                        if gid in data.gene_biotype and data.gene_biotype[gid]:
                            bt = data.gene_biotype[gid]
                            break
                data.tx_biotype[fid] = bt
                data.tx_span[fid] = (s, e)
                data.tx_strand[fid] = strand
                is_pc = (bt == "protein_coding")
                data.tx_features.append((s, e, is_pc))

            elif ftype == "exon":
                if not parent:
                    continue
                for txid in parent.split(","):
                    if txid:
                        data.add_interval(data.exons_by_tx, txid, s, e)

            elif ftype == "CDS":
                if not parent:
                    continue
                for txid in parent.split(","):
                    if txid:
                        data.add_interval(data.cds_by_tx, txid, s, e)

            elif ftype == "five_prime_UTR":
                if not parent:
                    continue
                for txid in parent.split(","):
                    if txid:
                        data.add_interval(data.utr5_by_tx, txid, s, e)

            elif ftype == "three_prime_UTR":
                if not parent:
                    continue
                for txid in parent.split(","):
                    if txid:
                        data.add_interval(data.utr3_by_tx, txid, s, e)

            # 如遇到其他 UTR 表达形式，可在此扩展

    # 对每条 transcript 的 feature 做排序
    for table in (data.exons_by_tx, data.cds_by_tx, data.utr5_by_tx, data.utr3_by_tx):
        for txid, iv in table.items():
            table[txid] = sorted(iv)

    return data


def transcript_is_pc(data: GFF3Data, txid: str) -> bool:
    return data.tx_biotype.get(txid, "") == "protein_coding"


def pick_representative_transcripts(data: GFF3Data) -> Dict[str, str]:
    """
    每个 gene 选一个代表 transcript：CDS 总长度最大（仅在 protein_coding transcript 中选）
    返回：gene_id -> tx_id
    """
    gene_best: Dict[str, Tuple[str, int]] = {}  # gene -> (tx, cds_len)
    for txid, genes in data.tx_to_genes.items():
        if not transcript_is_pc(data, txid):
            continue
        cds_iv = data.cds_by_tx.get(txid, [])
        cds_len = sum((e - s + 1) for s, e in cds_iv)
        for gid in genes:
            if not gid:
                continue
            if gid not in gene_best or cds_len > gene_best[gid][1]:
                gene_best[gid] = (txid, cds_len)
    return {g: tx for g, (tx, _) in gene_best.items()}


def build_intervals_for_tx_set(data: GFF3Data, tx_set: Iterable[str]) -> Dict[str, object]:
    tx_set = set(tx_set)

    exons_raw: List[Interval] = []
    cds_raw: List[Interval] = []
    utr5_raw: List[Interval] = []
    utr3_raw: List[Interval] = []
    introns_raw: List[Interval] = []

    for txid in tx_set:
        ex = data.exons_by_tx.get(txid, [])
        cd = data.cds_by_tx.get(txid, [])
        u5 = data.utr5_by_tx.get(txid, [])
        u3 = data.utr3_by_tx.get(txid, [])

        exons_raw.extend(ex)
        cds_raw.extend(cd)
        utr5_raw.extend(u5)
        utr3_raw.extend(u3)

        # intron: 由 exon 推导（同一 transcript 内）
        if len(ex) >= 2:
            ex_sorted = sorted(ex)
            for (s1, e1), (s2, e2) in zip(ex_sorted, ex_sorted[1:]):
                is_ = e1 + 1
                ie_ = s2 - 1
                if is_ <= ie_:
                    introns_raw.append((is_, ie_))

    # merged（并集）
    exons_m = merge_intervals(exons_raw)
    cds_m = merge_intervals(cds_raw)
    utr5_m = merge_intervals(utr5_raw)
    utr3_m = merge_intervals(utr3_raw)
    introns_m = merge_intervals(introns_raw)

    utr_m = union_intervals(utr5_m, utr3_m)

    # 生成“优先级消歧”的 5 状态区间（避免 double-count）
    # priority: CDS > UTR5 > UTR3 > INTRON > IG
    utr5_clean = subtract_intervals(utr5_m, cds_m)
    utr3_clean = subtract_intervals(utr3_m, union_intervals(cds_m, utr5_clean))
    intron_clean = subtract_intervals(introns_m, union_intervals(cds_m, utr5_clean, utr3_clean))

    return {
        "exons_raw": sorted(exons_raw),
        "cds_raw": sorted(cds_raw),
        "utr5_raw": sorted(utr5_raw),
        "utr3_raw": sorted(utr3_raw),
        "introns_raw": sorted(introns_raw),

        "exons_m": exons_m,
        "cds_m": cds_m,
        "utr5_m": utr5_m,
        "utr3_m": utr3_m,
        "utr_m": utr_m,
        "introns_m": introns_m,

        "utr5_clean": utr5_clean,
        "utr3_clean": utr3_clean,
        "intron_clean": intron_clean,
    }


def merged_pc_gene_spans(data: GFF3Data) -> List[Interval]:
    pc = []
    for gid, bt in data.gene_biotype.items():
        if bt == "protein_coding":
            pc.append(data.gene_span[gid])
    return merge_intervals(pc)


# -------------------------
# segments 读取
# -------------------------
def load_segments(segments_tsv: str) -> List[Dict[str, object]]:
    rows = read_tsv(segments_tsv)
    out = []
    for r in rows:
        # 兼容 segment_start/segment_end 或 n_run 等不同命名
        if "segment_start" in r and "segment_end" in r:
            s = int(float(r["segment_start"]))
            e = int(float(r["segment_end"]))
        elif "start" in r and "end" in r:
            s = int(float(r["start"]))
            e = int(float(r["end"]))
        else:
            raise ValueError(f"无法识别 segments 列名：{list(r.keys())[:10]}")
        if s > e:
            s, e = e, s
        out.append({
            "segment_start": s,
            "segment_end": e,
            "segment_len": e - s + 1
        })
    out.sort(key=lambda x: x["segment_start"])
    return out


def auto_pick_segments_file(analysis_dir: str, chrom: str, version: str) -> str:
    cand1 = os.path.join(analysis_dir, f"chr{chrom}_{version}_validation_segments.tsv")
    cand2 = os.path.join(analysis_dir, f"chr{chrom}_{version}_segments.tsv")
    if os.path.exists(cand1):
        return cand1
    if os.path.exists(cand2):
        return cand2
    raise FileNotFoundError(f"analysis_dir 中未找到 segments 文件：{cand1} 或 {cand2}")


# -------------------------
# 统计主函数
# -------------------------
def analyze_segments(
    segments: List[Dict[str, object]],
    pc_gene_spans_m: List[Interval],
    union_pack: Dict[str, object],
    rep_pack: Dict[str, object],
    data: GFF3Data
) -> Tuple[List[Dict[str, object]], Dict[str, object]]:

    # indexes for fast overlap
    pc_gene_idx = IntervalIndex(pc_gene_spans_m)

    # union strategy indices
    u_cds_idx = IntervalIndex(union_pack["cds_m"])
    u_u5_idx = IntervalIndex(union_pack["utr5_clean"])
    u_u3_idx = IntervalIndex(union_pack["utr3_clean"])
    u_in_idx = IntervalIndex(union_pack["intron_clean"])

    u_cds_raw_idx = IntervalIndex(union_pack["cds_m"])
    u_utr_raw_idx = IntervalIndex(union_pack["utr_m"])
    u_exon_raw_idx = IntervalIndex(union_pack["exons_m"])
    u_intron_raw_idx = IntervalIndex(union_pack["introns_m"])
    u_u5_raw_idx = IntervalIndex(union_pack["utr5_m"])
    u_u3_raw_idx = IntervalIndex(union_pack["utr3_m"])

    # rep_tx strategy indices
    r_cds_idx = IntervalIndex(rep_pack["cds_m"])
    r_u5_idx = IntervalIndex(rep_pack["utr5_clean"])
    r_u3_idx = IntervalIndex(rep_pack["utr3_clean"])
    r_in_idx = IntervalIndex(rep_pack["intron_clean"])

    # conflict intervals (union only)
    conflict_cds_utr = intersect_intervals(union_pack["cds_m"], union_pack["utr_m"])
    conflict_exon_intron = intersect_intervals(union_pack["exons_m"], union_pack["introns_m"])
    conflict_u5_u3 = intersect_intervals(union_pack["utr5_m"], union_pack["utr3_m"])
    conflict_all = union_intervals(conflict_cds_utr, conflict_exon_intron, conflict_u5_u3)
    conflict_idx = IntervalIndex(conflict_all)

    # raw feature lists for counting overlaps
    u_exons_raw = union_pack["exons_raw"]
    u_cds_raw = union_pack["cds_raw"]
    u_u5_raw = union_pack["utr5_raw"]
    u_u3_raw = union_pack["utr3_raw"]
    u_introns_raw = union_pack["introns_raw"]

    r_exons_raw = rep_pack["exons_raw"]
    r_cds_raw = rep_pack["cds_raw"]
    r_u5_raw = rep_pack["utr5_raw"]
    r_u3_raw = rep_pack["utr3_raw"]
    r_introns_raw = rep_pack["introns_raw"]

    # gene/transcript feature counts（pc/all）
    gene_pc = sorted([(s, e) for s, e, is_pc in data.gene_features if is_pc])
    tx_pc = sorted([(s, e) for s, e, is_pc in data.tx_features if is_pc])

    rows_out: List[Dict[str, object]] = []

    # overall aggregation
    agg = {
        "total_len": 0,
        "union_CDS": 0,
        "union_UTR5": 0,
        "union_UTR3": 0,
        "union_IN": 0,
        "union_IG": 0,
        "union_conflict_bp": 0,

        "rep_CDS": 0,
        "rep_UTR5": 0,
        "rep_UTR3": 0,
        "rep_IN": 0,
        "rep_IG": 0,
    }

    for i, seg in enumerate(segments, start=1):
        s = int(seg["segment_start"])
        e = int(seg["segment_end"])
        L = int(seg["segment_len"])

        # pc gene body overlap (用于拆分 IG/genic_unlabeled)
        pc_genic_bp = pc_gene_idx.overlap_len(s, e)

        # UNION：5 状态（clean，确保不重叠）
        u_cds = u_cds_idx.overlap_len(s, e)
        u_u5 = u_u5_idx.overlap_len(s, e)
        u_u3 = u_u3_idx.overlap_len(s, e)
        u_in = u_in_idx.overlap_len(s, e)
        u_ig = max(0, L - (u_cds + u_u5 + u_u3 + u_in))

        # UNION：冲突
        u_conf = conflict_idx.overlap_len(s, e)

        # UNION：genic 未标注（protein_coding gene body 内，但不在 CDS/UTR/IN 中）
        u_labeled_genic = min(pc_genic_bp, (u_cds + u_u5 + u_u3 + u_in))
        u_genic_unlabeled = max(0, pc_genic_bp - u_labeled_genic)

        # UNION：边界复杂度计数
        u_exon_cnt = count_raw_overlaps(s, e, u_exons_raw)
        u_cds_cnt = count_raw_overlaps(s, e, u_cds_raw)
        u_u5_cnt = count_raw_overlaps(s, e, u_u5_raw)
        u_u3_cnt = count_raw_overlaps(s, e, u_u3_raw)
        u_intron_cnt_raw = count_raw_overlaps(s, e, u_introns_raw)
        u_splice_sites_est = u_intron_cnt_raw * 2  # donor+acceptor 估计

        # 代表转录本策略：5 状态
        r_cds = r_cds_idx.overlap_len(s, e)
        r_u5 = r_u5_idx.overlap_len(s, e)
        r_u3 = r_u3_idx.overlap_len(s, e)
        r_in = r_in_idx.overlap_len(s, e)
        r_ig = max(0, L - (r_cds + r_u5 + r_u3 + r_in))

        # rep：边界复杂度计数
        r_exon_cnt = count_raw_overlaps(s, e, r_exons_raw)
        r_cds_cnt = count_raw_overlaps(s, e, r_cds_raw)
        r_u5_cnt = count_raw_overlaps(s, e, r_u5_raw)
        r_u3_cnt = count_raw_overlaps(s, e, r_u3_raw)
        r_intron_cnt_raw = count_raw_overlaps(s, e, r_introns_raw)
        r_splice_sites_est = r_intron_cnt_raw * 2

        # pc gene/tx 覆盖计数（与 segment 重叠的 feature 数）
        pc_gene_cnt = count_raw_overlaps(s, e, gene_pc)
        pc_tx_cnt = count_raw_overlaps(s, e, tx_pc)

        row = {
            "segment_id": i,
            "segment_start": s,
            "segment_end": e,
            "segment_len": L,

            "pc_genic_bp": pc_genic_bp,
            "pc_genic_fraction": round(pc_genic_bp / L, 6) if L else 0.0,

            # union 5-state
            "union_CDS_bp": u_cds,
            "union_UTR5_bp": u_u5,
            "union_UTR3_bp": u_u3,
            "union_IN_bp": u_in,
            "union_IG_bp": u_ig,

            "union_CDS_frac": round(u_cds / L, 6) if L else 0.0,
            "union_UTR5_frac": round(u_u5 / L, 6) if L else 0.0,
            "union_UTR3_frac": round(u_u3 / L, 6) if L else 0.0,
            "union_IN_frac": round(u_in / L, 6) if L else 0.0,
            "union_IG_frac": round(u_ig / L, 6) if L else 0.0,

            "union_conflict_bp": u_conf,
            "union_conflict_frac": round(u_conf / L, 6) if L else 0.0,
            "union_pc_genic_unlabeled_bp": u_genic_unlabeled,
            "union_pc_genic_unlabeled_frac": round(u_genic_unlabeled / L, 6) if L else 0.0,

            # union complexity
            "union_pc_gene_feature_count": pc_gene_cnt,
            "union_pc_transcript_feature_count": pc_tx_cnt,
            "union_exon_feature_count": u_exon_cnt,
            "union_CDS_feature_count": u_cds_cnt,
            "union_UTR5_feature_count": u_u5_cnt,
            "union_UTR3_feature_count": u_u3_cnt,
            "union_intron_raw_count": u_intron_cnt_raw,
            "union_splice_sites_est": u_splice_sites_est,

            # rep_tx 5-state
            "rep_CDS_bp": r_cds,
            "rep_UTR5_bp": r_u5,
            "rep_UTR3_bp": r_u3,
            "rep_IN_bp": r_in,
            "rep_IG_bp": r_ig,

            "rep_CDS_frac": round(r_cds / L, 6) if L else 0.0,
            "rep_UTR5_frac": round(r_u5 / L, 6) if L else 0.0,
            "rep_UTR3_frac": round(r_u3 / L, 6) if L else 0.0,
            "rep_IN_frac": round(r_in / L, 6) if L else 0.0,
            "rep_IG_frac": round(r_ig / L, 6) if L else 0.0,

            # rep complexity
            "rep_exon_feature_count": r_exon_cnt,
            "rep_CDS_feature_count": r_cds_cnt,
            "rep_UTR5_feature_count": r_u5_cnt,
            "rep_UTR3_feature_count": r_u3_cnt,
            "rep_intron_raw_count": r_intron_cnt_raw,
            "rep_splice_sites_est": r_splice_sites_est,
        }
        rows_out.append(row)

        # aggregate
        agg["total_len"] += L
        agg["union_CDS"] += u_cds
        agg["union_UTR5"] += u_u5
        agg["union_UTR3"] += u_u3
        agg["union_IN"] += u_in
        agg["union_IG"] += u_ig
        agg["union_conflict_bp"] += u_conf

        agg["rep_CDS"] += r_cds
        agg["rep_UTR5"] += r_u5
        agg["rep_UTR3"] += r_u3
        agg["rep_IN"] += r_in
        agg["rep_IG"] += r_ig

    return rows_out, agg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base_dir", required=True, help="数据根目录（递归搜索）")
    ap.add_argument("--analysis_dir", required=True, help="你已有 genome_data_analysis 输出所在目录（如 analysis_out）")
    ap.add_argument("--out_dir", required=True, help="输出目录（可与 analysis_dir 相同）")
    ap.add_argument("--chrom", required=True, help="染色体编号，如 20 或 21")
    ap.add_argument("--version", default="dna_sm", help="FASTA 版本，如 dna_sm/dna/dna_rm（默认 dna_sm）")
    ap.add_argument("--segments_tsv", default="", help="显式指定 segments TSV（可选）")

    args = ap.parse_args()
    ensure_dir(args.out_dir)

    chrom = str(args.chrom)
    version = str(args.version)

    # locate files
    gff_name = f"Homo_sapiens.GRCh38.109.chromosome.{chrom}.gff3"
    gff_path = find_one_file(args.base_dir, gff_name)

    fa_name = f"Homo_sapiens.GRCh38.{version}.chromosome.{chrom}.fa"
    fa_path = find_one_file(args.base_dir, fa_name)  # 当前脚本不强制读取 fasta，仅做一致性定位

    if args.segments_tsv:
        seg_path = args.segments_tsv
        if not os.path.exists(seg_path):
            raise FileNotFoundError(f"segments_tsv 不存在：{seg_path}")
    else:
        seg_path = auto_pick_segments_file(args.analysis_dir, chrom, version)

    print(f"[INFO] GFF3: {gff_path}")
    print(f"[INFO] FASTA: {fa_path}")
    print(f"[INFO] SEGMENTS: {seg_path}")

    # load data
    gff = load_gff3(gff_path)

    # transcript sets
    pc_tx_all = [txid for txid in gff.tx_biotype.keys() if transcript_is_pc(gff, txid)]

    rep_map = pick_representative_transcripts(gff)  # gene->tx
    rep_tx_set = set(rep_map.values())

    # build interval packs
    union_pack = build_intervals_for_tx_set(gff, pc_tx_all)
    rep_pack = build_intervals_for_tx_set(gff, rep_tx_set)

    pc_gene_spans_m = merged_pc_gene_spans(gff)

    # load segments
    segs = load_segments(seg_path)

    # analyze
    rows, agg = analyze_segments(segs, pc_gene_spans_m, union_pack, rep_pack, gff)

    out_sum = os.path.join(args.out_dir, f"chr{chrom}_{version}_segment_state_summary.tsv")
    write_tsv(out_sum, rows)

    # overall summary (length-weighted)
    total_len = agg["total_len"] if agg["total_len"] else 1
    overall = [{
        "chrom": chrom,
        "version": version,
        "segments_n": len(segs),
        "total_len": agg["total_len"],

        "union_CDS_frac": round(agg["union_CDS"] / total_len, 6),
        "union_UTR5_frac": round(agg["union_UTR5"] / total_len, 6),
        "union_UTR3_frac": round(agg["union_UTR3"] / total_len, 6),
        "union_IN_frac": round(agg["union_IN"] / total_len, 6),
        "union_IG_frac": round(agg["union_IG"] / total_len, 6),
        "union_conflict_frac": round(agg["union_conflict_bp"] / total_len, 6),

        "rep_CDS_frac": round(agg["rep_CDS"] / total_len, 6),
        "rep_UTR5_frac": round(agg["rep_UTR5"] / total_len, 6),
        "rep_UTR3_frac": round(agg["rep_UTR3"] / total_len, 6),
        "rep_IN_frac": round(agg["rep_IN"] / total_len, 6),
        "rep_IG_frac": round(agg["rep_IG"] / total_len, 6),
    }]
    out_overall = os.path.join(args.out_dir, f"chr{chrom}_{version}_segment_state_summary_overall.tsv")
    write_tsv(out_overall, overall)

    print(f"[OK] wrote: {out_sum}")
    print(f"[OK] wrote: {out_overall}")


if __name__ == "__main__":
    main()
