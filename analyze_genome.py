import sys, csv
from pathlib import Path


def analyze_chromosome(chromosome: str, version: str, window_size: int = 1000000):
    """
    分析指定染色体序列版本的统计信息，并按给定窗口大小输出各窗口统计。
    chromosome: 染色体编号（如 "20" 或 "21"）
    version: 序列版本类型（"dna", "dna_sm", 或 "dna_rm"）
    window_size: 窗口大小，默认1,000,000 bp
    """
    base_dir = Path(__file__).resolve().parent  # 使用脚本所在目录作为路径基准
    # 构造文件名并尝试打开FASTA序列文件
    fa_filename = f"Homo_sapiens.GRCh38.{version}.chromosome.{chromosome}.fa"
    fa_path = base_dir / "Data" / "fa" / fa_filename
    try:
        f_seq = fa_path.open('r')
    except FileNotFoundError:
        raise FileNotFoundError(f"FASTA file not found: {fa_path}")

    # 读取FASTA序列并统计全局特征
    seq_length = 0
    gc_count = 0
    n_count = 0
    lower_count = 0
    sequence = []  # 我们将序列读取进列表再join成字符串，避免逐字符拼接低效
    for line in f_seq:
        if line.startswith(">"):
            # 跳过FASTA头行
            continue
        line = line.strip()
        if not line:
            continue
        seq_length += len(line)
        # 统计当前行的GC、N、小写计数
        # 注意：这里不区分大小写统计GC，因此软屏蔽区域的小写g/c也计入GC含量
        gc_count += sum(1 for ch in line if ch == 'G' or ch == 'C' or ch == 'g' or ch == 'c')
        n_count += sum(1 for ch in line if ch == 'N' or ch == 'n')
        # 小写碱基统计（软屏蔽序列的低复杂度/重复区域）
        lower_count += sum(1 for ch in line if ch.isalpha() and ch.islower())
        sequence.append(line)
    f_seq.close()
    sequence = "".join(sequence)  # 完整序列字符串

    # 打印全局统计信息
    gc_content = gc_count / seq_length if seq_length > 0 else 0
    n_ratio = n_count / seq_length if seq_length > 0 else 0
    lower_ratio = lower_count / seq_length if seq_length > 0 else 0
    print(f"Chromosome {chromosome} ({version}) - Length: {seq_length}, GC含量: {gc_content:.4f}, "
          f"N比例: {n_ratio:.4f}, 小写比例: {lower_ratio:.4f}")

    # 找出最长连续N串的长度和起始位置
    longest_n_run = 0
    longest_n_start = None
    current_run = 0
    current_start = None
    for i, base in enumerate(sequence, start=1):  # 用1-based索引遍历
        if base == 'N' or base == 'n':
            # 连续N串计数
            if current_run == 0:
                current_start = i
            current_run += 1
        else:
            if current_run > longest_n_run:
                longest_n_run = current_run
                longest_n_start = current_start
            current_run = 0
            current_start = None
    # 序列末尾是N串的情况也要更新
    if current_run > longest_n_run:
        longest_n_run = current_run
        longest_n_start = current_start
    if longest_n_run > 0:
        print(f"Longest N-run: length {longest_n_run}, starts at position {longest_n_start}")
    else:
        print("No N-run (no 'N' in sequence).")

    # 解析GFF3注释文件，提取所需特征区间
    gff_filename = f"Homo_sapiens.GRCh38.109.chromosome.{chromosome}.gff3"
    gff_path = base_dir / "Data" / "gtf gff3" / gff_filename
    try:
        f_gff = gff_path.open('r')
    except FileNotFoundError:
        raise FileNotFoundError(f"GFF3 file not found: {gff_path}")

    # 使用列表存储各类特征的区间（1-based闭区间表示）
    gene_intervals = []
    transcript_intervals = []
    exon_intervals = []
    cds_intervals = []
    utr_intervals = []  # 包括five_prime_UTR和three_prime_UTR
    for line in f_gff:
        if line.startswith("#"):
            continue  # 跳过注释和分隔符
        parts = line.strip().split("\t")
        if len(parts) < 5:
            continue
        # 提取字段
        seqid, source, feature_type, start_str, end_str = parts[0], parts[1], parts[2], parts[3], parts[4]
        try:
            start = int(start_str)
            end = int(end_str)
        except ValueError:
            continue  # 非法坐标行跳过
        # 仅处理我们关心的feature类型
        if feature_type == "gene":
            gene_intervals.append((start, end))
        elif feature_type in ("mRNA", "transcript"):
            transcript_intervals.append((start, end))
        elif feature_type == "exon":
            exon_intervals.append((start, end))
        elif feature_type == "CDS":
            cds_intervals.append((start, end))
        elif feature_type in ("five_prime_UTR", "three_prime_UTR"):
            utr_intervals.append((start, end))
    f_gff.close()

    # 工具函数：合并区间列表（假定输入区间为闭区间且已排序）
    def merge_intervals(intervals):
        merged = []
        if not intervals:
            return merged
        intervals.sort(key=lambda x: x[0])
        curr_start, curr_end = intervals[0]
        for (s, e) in intervals[1:]:
            if s <= curr_end + 1:  # 当前区间与前一合并（重叠或紧邻）
                if e > curr_end:
                    curr_end = e
            else:
                merged.append((curr_start, curr_end))
                curr_start, curr_end = s, e
        # 添加最后一个
        merged.append((curr_start, curr_end))
        return merged

    # 将exon, CDS, UTR区间进行合并，得到覆盖区域的并集，以便准确计算覆盖长度
    exon_merged = merge_intervals(exon_intervals)
    cds_merged = merge_intervals(cds_intervals)
    utr_merged = merge_intervals(utr_intervals)

    # 为输出CSV做准备
    output_dir = base_dir / "Data" / "output"
    output_dir.mkdir(exist_ok=True)
    output_file = output_dir / f"chr{chromosome}_{version}_analysis_windows.csv"
    csvfile = output_file.open('w', newline='')
    writer = csv.writer(csvfile)
    # 表头：窗口起始、结束、GC%、N%、小写%、exon覆盖%、CDS覆盖%、UTR覆盖%、gene数、transcript数、exon数、CDS数、UTR数
    headers = ["window_start", "window_end", "GC_content", "N_content", "lowercase_content",
               "exon_coverage", "CDS_coverage", "UTR_coverage",
               "gene_count", "transcript_count", "exon_count", "CDS_count", "UTR_count"]
    writer.writerow(headers)

    # 预处理注释特征列表以便计数：我们不合并gene和transcript区间，因为计数需要区分重叠的不同基因/转录本
    gene_intervals.sort(key=lambda x: x[0])
    transcript_intervals.sort(key=lambda x: x[0])
    exon_intervals.sort(key=lambda x: x[0])
    cds_intervals.sort(key=lambda x: x[0])
    utr_intervals.sort(key=lambda x: x[0])

    # 遍历每个窗口，计算指标
    for win_start in range(1, seq_length + 1, window_size):
        win_end = min(win_start + window_size - 1, seq_length)
        window_seq = sequence[win_start - 1: win_end]  # 提取该窗口的序列片段（注意Python切片0-based）
        win_len = len(window_seq)
        if win_len == 0:
            continue
        # 计算窗口GC、N、小写比例
        win_gc = sum(1 for b in window_seq if b == 'G' or b == 'C' or b == 'g' or b == 'c')
        win_n = sum(1 for b in window_seq if b == 'N' or b == 'n')
        win_lower = sum(1 for b in window_seq if b.isalpha() and b.islower())
        gc_pct = win_gc / win_len
        n_pct = win_n / win_len
        lower_pct = win_lower / win_len

        # 计算窗口内exon/CDS/UTR覆盖率（基于合并后的区间）
        def coverage_fraction(intervals_merged):
            if not intervals_merged:
                return 0.0
            covered = 0
            # 找到在窗口范围内的覆盖
            for (s, e) in intervals_merged:
                if e < win_start or s > win_end:
                    # 区间在窗口左侧或右侧完全之外
                    continue
                # 计算与窗口交集的长度（使用1-based闭区间）
                overlap_start = max(s, win_start)
                overlap_end = min(e, win_end)
                if overlap_start <= overlap_end:
                    covered += (overlap_end - overlap_start + 1)
            return covered / win_len

        exon_cov = coverage_fraction(exon_merged)
        cds_cov = coverage_fraction(cds_merged)
        utr_cov = coverage_fraction(utr_merged)

        # 计算窗口内特征计数（任何与窗口有重叠的特征均计入）
        def count_in_window(intervals_list):
            count = 0
            # 使用二分或滑动窗口可优化性能，但此处列表较小直接遍历
            for (s, e) in intervals_list:
                if e < win_start:
                    continue  # 特征结束于窗口左侧之前
                if s > win_end:
                    break  # 特征开始在窗口右侧之后，后续也无需检查
                # 重叠判断：如果特征区间和窗口区间有交集
                if not (e < win_start or s > win_end):
                    count += 1
            return count

        gene_cnt = count_in_window(gene_intervals)
        trans_cnt = count_in_window(transcript_intervals)
        exon_cnt = count_in_window(exon_intervals)
        cds_cnt = count_in_window(cds_intervals)
        utr_cnt = count_in_window(utr_intervals)

        # 写入CSV行
        writer.writerow([win_start, win_end, f"{gc_pct:.4f}", f"{n_pct:.4f}",
                         f"{lower_pct:.4f}", f"{exon_cov:.4f}", f"{cds_cov:.4f}", f"{utr_cov:.4f}",
                         gene_cnt, trans_cnt, exon_cnt, cds_cnt, utr_cnt])
    csvfile.close()
    print(f"Saved window analysis to {output_file}")


# ===== 主程序入口 =====
if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("用法: python analyze_genome.py [chromosome] [version]\n"
              "例如: python analyze_genome.py 20 dna_sm")
        sys.exit(1)
    chrom = sys.argv[1]
    version = sys.argv[2]
    analyze_chromosome(chrom, version)
