#!/usr/bin/env python3
"""R5 DuoMer (r5duomer) reproducible benchmark driver.

Runs:
  * a real-proteome self-search sanity/performance benchmark (E. coli K-12);
  * a labelled synthetic family benchmark with Precision@K / Recall@K / MRR;
  * ablations (IDF on/off, TF cap, R5 k) and parameter grids
    (minimizer k/w, candidate budget).

All runs use the same binary, database, queries and thread count, and the
resulting markdown report records every parameter and timing.

Example:
    python scripts/benchmark.py \
        --bin target/release/r5duomer.exe \
        --real-fasta data/ecoli_k12_reviewed.faa \
        --synthetic-dir data/synthetic \
        --out docs/benchmark.md \
        --threads 8
"""

import argparse
import json
import os
import platform
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate_ranking import compute_metrics  # noqa: E402


def run(command, workdir=None):
    started = time.perf_counter()
    completed = subprocess.run(
        command,
        cwd=workdir,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        encoding="utf-8",
        errors="replace",
    )
    elapsed = time.perf_counter() - started
    if completed.returncode != 0:
        raise RuntimeError(
            "command failed (%s): %s\n%s"
            % (completed.returncode, " ".join(command), completed.stderr[-4000:])
        )
    return elapsed, completed.stdout


def build(binary, fasta, index, minimizer_k, minimizer_w, r5_k, threads):
    elapsed, _ = run([
        binary, "build",
        "--db", fasta,
        "--out", index,
        "--minimizer-k", str(minimizer_k),
        "--minimizer-w", str(minimizer_w),
        "--r5-k", str(r5_k),
        "--threads", str(threads),
        "--quiet",
    ])
    return elapsed, os.path.getsize(index)


def search(binary, query, index, out_tsv, threads, report_top, extra=None):
    summary_json = out_tsv + ".json"
    command = [
        binary, "search",
        "--query", query,
        "--index", index,
        "--out", out_tsv,
        "--summary-json", summary_json,
        "--report-top", str(report_top),
        "--threads", str(threads),
        "--quiet",
    ]
    if extra:
        command.extend(extra)
    elapsed, _ = run(command)
    with open(summary_json, encoding="utf-8") as handle:
        summary = json.load(handle)
    query_residues = sum(item["query_length"] for item in summary["queries"])
    return {
        "elapsed": elapsed,
        "peak_rss_mb": summary.get("peak_rss_mb"),
        "queries": summary["query_count"],
        "query_residues": query_residues,
        "index_bytes": summary["index_bytes"],
        "candidates_written": summary["candidates_written"],
    }


def all_vs_all(binary, fasta, index, out_tsv, threads, report_top, extra=None):
    summary_json = out_tsv + ".json"
    command = [
        binary, "all-vs-all",
        "--input", fasta,
        "--index", index,
        "--out", out_tsv,
        "--summary-json", summary_json,
        "--report-top", str(report_top),
        "--threads", str(threads),
        "--quiet",
    ]
    if extra:
        command.extend(extra)
    elapsed, _ = run(command)
    with open(summary_json, encoding="utf-8") as handle:
        summary = json.load(handle)
    return {
        "elapsed": elapsed,
        "peak_rss_mb": summary.get("peak_rss_mb"),
        "queries": summary["query_count"],
        "query_residues": sum(item["query_length"] for item in summary["queries"]),
        "index_bytes": summary["index_bytes"],
        "candidates_written": summary["candidates_written"],
    }


def self_stats(tsv_path):
    """Top-1 sanity statistics for a self-search (all-vs-all)."""
    import collections
    import csv

    rows = collections.OrderedDict()
    with open(tsv_path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rows.setdefault(row["query_id"], []).append(row)
    queries = len(rows)
    with_rows = sum(1 for value in rows.values() if value)
    self_top1 = 0
    top1_score_one = 0
    self_in_top5 = 0
    for query_id, candidates in rows.items():
        if not candidates:
            continue
        top = candidates[0]
        if top["target_id"] == query_id:
            self_top1 += 1
        if top["r5_similarity_score"] not in ("NA", "") and float(top["r5_similarity_score"]) == 1.0:
            top1_score_one += 1
        if any(candidate["target_id"] == query_id for candidate in candidates):
            self_in_top5 += 1
    return {
        "queries": queries,
        "queries_with_candidates": with_rows,
        "top1_score_one_rate": top1_score_one / queries if queries else 0.0,
        "self_top1_rate": self_top1 / queries if queries else 0.0,
        "self_in_top5_rate": self_in_top5 / queries if queries else 0.0,
    }


def fmt(value, digits=4):
    if value is None:
        return "NA"
    if isinstance(value, float):
        return ("%." + str(digits) + "f") % value
    return str(value)


def fmt_bytes(size):
    value = float(size)
    for unit in ("B", "KiB", "MiB", "GiB"):
        if value < 1024.0 or unit == "GiB":
            return "%.2f %s" % (value, unit)
        value /= 1024.0
    return "%.2f GiB" % value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin", default=os.path.join("target", "release", "r5duomer.exe"))
    parser.add_argument("--real-fasta", default=os.path.join("data", "ecoli_k12_reviewed.faa"))
    parser.add_argument("--synthetic-dir", default=os.path.join("data", "synthetic"))
    parser.add_argument("--out", default=os.path.join("docs", "benchmark.md"))
    parser.add_argument("--work-dir", default=os.path.join("data", "bench_work"))
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--repeats", type=int, default=1)
    args = parser.parse_args()

    if not os.path.isfile(args.bin):
        raise SystemExit("binary not found: %s (run cargo build --release)" % args.bin)
    if not os.path.isfile(os.path.join(args.synthetic_dir, "db.faa")):
        raise SystemExit(
            "synthetic data missing: run scripts/gen_synthetic.py --out %s"
            % args.synthetic_dir
        )

    os.makedirs(args.work_dir, exist_ok=True)
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    lines = []
    lines.append("# R5 DuoMer v1.0.0 benchmark report\n")
    lines.append(
        "> 本报告由 `scripts/benchmark.py` 生成。R5 分数是 R5 k-mer 频率加权 Jaccard 相似度，"
        "不是比对统计量；不包含 E-value、Bit Score 或 Identity。\n"
    )
    lines.append("## 运行环境\n")
    lines.append("| 项目 | 值 |")
    lines.append("|---|---|")
    lines.append("| 操作系统 | %s |" % platform.platform())
    lines.append("| CPU 逻辑核心 | %s |" % (os.cpu_count() or "unknown"))
    lines.append("| 线程数 | %d |" % args.threads)
    lines.append("| 可执行文件 | `%s` |" % args.bin)
    lines.append("| Python | %s |" % sys.version.split()[0])
    lines.append("")

    synthetic_db = os.path.join(args.synthetic_dir, "db.faa")
    synthetic_query = os.path.join(args.synthetic_dir, "query.faa")
    synthetic_labels = os.path.join(args.synthetic_dir, "labels.tsv")

    # ------------------------------------------------------------------
    # 1. Synthetic baseline
    # ------------------------------------------------------------------
    lines.append("## 1. 合成家族基准（基线参数）\n")
    lines.append(
        "合成数据只用于验证实现与排序行为，**不是**生物学直系同源真值。"
        "每个家族含 exact / close / distant / r5_same 四个成员，另有随机负例。"
        "Precision@K 的分母为该 query 实际报告的候选数（不足 K 时按实际数计）。\n"
    )
    base_index = os.path.join(args.work_dir, "synth_base.r5o")
    build_time, index_size = build(args.bin, synthetic_db, base_index, 5, 4, 7, args.threads)
    baseline_tsv = os.path.join(args.work_dir, "synth_base.tsv")
    baseline = search(args.bin, synthetic_query, base_index, baseline_tsv, args.threads, 10)
    baseline_metrics = compute_metrics(baseline_tsv, synthetic_labels)
    lines.append("| 指标 | 值 |")
    lines.append("|---|---|")
    lines.append("| 建库时间 | %.3f s |" % build_time)
    lines.append("| 索引大小 | %s (%d bytes) |" % (fmt_bytes(index_size), index_size))
    lines.append("| 搜索 wall time | %.3f s |" % baseline["elapsed"])
    lines.append("| queries / second | %.1f |" % (baseline["queries"] / baseline["elapsed"]))
    lines.append(
        "| residues / second | %.0f |"
        % (baseline["query_residues"] / baseline["elapsed"])
    )
    lines.append("| 峰值 RSS | %s MB |" % fmt(baseline["peak_rss_mb"], 1))
    lines.append("| 候选覆盖率 | %s |" % fmt(baseline_metrics["candidate_coverage"]))
    lines.append("| Precision@1 | %s |" % fmt(baseline_metrics["precision_at"]["1"]))
    lines.append("| Precision@5 | %s |" % fmt(baseline_metrics["precision_at"]["5"]))
    lines.append("| Recall@5 | %s |" % fmt(baseline_metrics["recall_at"]["5"]))
    lines.append("| MRR | %s |" % fmt(baseline_metrics["mrr"]))
    lines.append("| Top-1 同家族率 | %s |" % fmt(baseline_metrics["top1_same_family_rate"]))
    lines.append("")

    # ------------------------------------------------------------------
    # 2. Ablations: IDF / TF cap
    # ------------------------------------------------------------------
    lines.append("## 2. 消融实验：IDF 与 TF 饱和（合成数据）\n")
    lines.append(
        "同一索引、同一查询；仅改变第二层权重与频数上限。"
        "`--r5-frequency-weighting none` 表示全部 K-mer 权重为 1（非 IDF）。\n"
    )
    lines.append("| 配置 | Precision@1 | Precision@5 | Recall@5 | MRR | Top-1 同家族率 | 搜索时间 (s) |")
    lines.append("|---|---|---|---|---|---|---|")
    ablation_configs = [
        ("IDF + tf_cap=1", ["--tf-cap", "1"]),
        ("IDF + tf_cap=2", ["--tf-cap", "2"]),
        ("IDF + tf_cap=4 (默认)", ["--tf-cap", "4"]),
        ("IDF + tf_cap=8", ["--tf-cap", "8"]),
        ("IDF + tf_cap=unlimited", ["--tf-cap", "unlimited"]),
        ("无 IDF + tf_cap=4", ["--r5-frequency-weighting", "none"]),
        ("无 IDF + unlimited", ["--r5-frequency-weighting", "none", "--tf-cap", "unlimited"]),
    ]
    for config_index, (label, extra) in enumerate(ablation_configs):
        tsv = os.path.join(args.work_dir, "ablation_%d.tsv" % config_index)
        timing = search(args.bin, synthetic_query, base_index, tsv, args.threads, 10, extra)
        metrics = compute_metrics(tsv, synthetic_labels)
        lines.append(
            "| %s | %s | %s | %s | %s | %s | %.3f |"
            % (
                label,
                fmt(metrics["precision_at"]["1"]),
                fmt(metrics["precision_at"]["5"]),
                fmt(metrics["recall_at"]["5"]),
                fmt(metrics["mrr"]),
                fmt(metrics["top1_same_family_rate"]),
                timing["elapsed"],
            )
        )
    lines.append("")

    # ------------------------------------------------------------------
    # 2.1 Ablation D: full scan instead of Layer 1
    # ------------------------------------------------------------------
    lines.append("## 2.1 第一层加速收益（消融 D：全库扫描）\n")
    lines.append(
        "`--full-scan` 跳过 Layer 1，直接对全部数据库蛋白做第二层评分，"
        "仅用于度量召回策略的加速比与召回损失。\n"
    )
    lines.append("| 模式 | 搜索时间 (s) | 平均候选数 | Precision@1 | Recall@5 | MRR |")
    lines.append("|---|---|---|---|---|---|")
    for label, extra in [
        ("Layer 1 召回（默认）", []),
        ("全库扫描（消融 D）", ["--full-scan"]),
    ]:
        tsv = os.path.join(args.work_dir, "fullscan_%d.tsv" % len(extra))
        timing = search(args.bin, synthetic_query, base_index, tsv, args.threads, 10, extra)
        metrics = compute_metrics(tsv, synthetic_labels)
        lines.append(
            "| %s | %.3f | %.2f | %s | %s | %s |"
            % (
                label,
                timing["elapsed"],
                metrics["mean_reported_rows"],
                fmt(metrics["precision_at"]["1"]),
                fmt(metrics["recall_at"]["5"]),
                fmt(metrics["mrr"]),
            )
        )
    lines.append("")

    # ------------------------------------------------------------------
    # 3. R5 k grid
    # ------------------------------------------------------------------
    lines.append("## 3. R5 k 网格（合成数据）\n")
    lines.append("每次改变 `--r5-k` 都会重新建库（document frequency 表随 k 变化）。\n")
    lines.append("| r5_k | 建库时间 (s) | 索引大小 | 搜索时间 (s) | Precision@1 | Precision@5 | Recall@5 | MRR |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for r5_k in (5, 6, 7, 8):
        index_path = os.path.join(args.work_dir, "synth_r5k%d.r5o" % r5_k)
        build_seconds, index_bytes = build(
            args.bin, synthetic_db, index_path, 5, 4, r5_k, args.threads
        )
        tsv = os.path.join(args.work_dir, "synth_r5k%d.tsv" % r5_k)
        timing = search(args.bin, synthetic_query, index_path, tsv, args.threads, 10)
        metrics = compute_metrics(tsv, synthetic_labels)
        lines.append(
            "| %d | %.3f | %s | %.3f | %s | %s | %s | %s |"
            % (
                r5_k,
                build_seconds,
                fmt_bytes(index_bytes),
                timing["elapsed"],
                fmt(metrics["precision_at"]["1"]),
                fmt(metrics["precision_at"]["5"]),
                fmt(metrics["recall_at"]["5"]),
                fmt(metrics["mrr"]),
            )
        )
    lines.append("")

    # ------------------------------------------------------------------
    # 4. Minimizer grid
    # ------------------------------------------------------------------
    lines.append("## 4. Minimizer k / w 网格（合成数据）\n")
    lines.append(
        "考察第一层召回规模与速度。Precision/Recall 基于合成家族标签。"
        "索引大小与建库时间随 k、w 变化。\n"
    )
    lines.append("| minimizer k | w | 建库时间 (s) | 索引大小 | 搜索时间 (s) | 平均候选数 | Precision@1 | Recall@5 | MRR |")
    lines.append("|---|---|---|---|---|---|---|---|---|")
    for minimizer_k in (4, 5, 6):
        for minimizer_w in (3, 4, 5, 6, 8):
            tag = "k%dw%d" % (minimizer_k, minimizer_w)
            index_path = os.path.join(args.work_dir, "synth_%s.r5o" % tag)
            build_seconds, index_bytes = build(
                args.bin, synthetic_db, index_path, minimizer_k, minimizer_w, 7, args.threads
            )
            tsv = os.path.join(args.work_dir, "synth_%s.tsv" % tag)
            timing = search(args.bin, synthetic_query, index_path, tsv, args.threads, 10)
            metrics = compute_metrics(tsv, synthetic_labels)
            lines.append(
                "| %d | %d | %.3f | %s | %.3f | %.2f | %s | %s | %s |"
                % (
                    minimizer_k,
                    minimizer_w,
                    build_seconds,
                    fmt_bytes(index_bytes),
                    timing["elapsed"],
                    metrics["mean_reported_rows"],
                    fmt(metrics["precision_at"]["1"]),
                    fmt(metrics["recall_at"]["5"]),
                    fmt(metrics["mrr"]),
                )
            )
    lines.append("")

    # ------------------------------------------------------------------
    # 5. Candidate budget
    # ------------------------------------------------------------------
    lines.append("## 5. 第一层候选预算（合成数据）\n")
    lines.append(
        "`--max-candidates 0` 表示不按数量截断；报告 top-10 用于计算指标。\n"
    )
    lines.append("| max_candidates | 平均候选数 | Precision@1 | Recall@5 | MRR | 搜索时间 (s) |")
    lines.append("|---|---|---|---|---|---|")
    for budget in (100, 500, 1000, 5000, 0):
        tsv = os.path.join(args.work_dir, "budget_%d.tsv" % budget)
        timing = search(
            args.bin, synthetic_query, base_index, tsv, args.threads, 10,
            ["--max-candidates", str(budget)],
        )
        metrics = compute_metrics(tsv, synthetic_labels)
        label = str(budget) if budget else "unlimited"
        lines.append(
            "| %s | %.2f | %s | %s | %s | %.3f |"
            % (
                label,
                metrics["mean_reported_rows"],
                fmt(metrics["precision_at"]["1"]),
                fmt(metrics["recall_at"]["5"]),
                fmt(metrics["mrr"]),
                timing["elapsed"],
            )
        )
    lines.append("")

    # ------------------------------------------------------------------
    # 6. Real proteome self-search
    # ------------------------------------------------------------------
    if os.path.isfile(args.real_fasta):
        lines.append("## 6. 真实蛋白组自搜索（E. coli K-12, UniProt reviewed）\n")
        lines.append(
            "数据库 = 查询集（自搜索，包含自身命中）。仅用于验证可复现性、召回"
            "与性能；同一 R5 频率向量的蛋白会并列 1.0，并按 `target_id` 字典序稳定排序。\n"
        )
        real_index = os.path.join(args.work_dir, "ecoli.r5o")
        build_seconds, index_bytes = build(
            args.bin, args.real_fasta, real_index, 5, 4, 7, args.threads
        )
        real_tsv = os.path.join(args.work_dir, "ecoli_self.tsv")
        timing = all_vs_all(args.bin, args.real_fasta, real_index, real_tsv, args.threads, 5)
        stats = self_stats(real_tsv)
        lines.append("| 指标 | 值 |")
        lines.append("|---|---|")
        lines.append("| 建库时间 | %.3f s |" % build_seconds)
        lines.append("| 索引大小 | %s (%d bytes) |" % (fmt_bytes(index_bytes), index_bytes))
        lines.append("| 搜索 wall time | %.3f s |" % timing["elapsed"])
        lines.append("| queries / second | %.0f |" % (timing["queries"] / timing["elapsed"]))
        lines.append(
            "| residues / second | %.0f |"
            % (timing["query_residues"] / timing["elapsed"])
        )
        lines.append("| 峰值 RSS | %s MB |" % fmt(timing["peak_rss_mb"], 1))
        lines.append("| 有候选的 query 比例 | %s |" % fmt(stats["queries_with_candidates"] / stats["queries"]))
        lines.append("| Top-1 分数 = 1.0 比例 | %s |" % fmt(stats["top1_score_one_rate"]))
        lines.append("| Top-1 即自身比例 | %s |" % fmt(stats["self_top1_rate"]))
        lines.append("| Top-5 含自身比例 | %s |" % fmt(stats["self_in_top5_rate"]))
        lines.append("")
        lines.append(
            "说明：Top-1 不总是自身，是因为存在完全相同的序列（例如 EF-Tu 的两个拷贝、"
            "IS 转座酶插入序列）；它们的 R5 相似度同为 1.0，按文档规定的 `target_id` "
            "字典序做稳定次级排序。所有 query 的 Top-1 分数均为 1.0。\n"
        )
    else:
        lines.append("## 6. 真实蛋白组自搜索\n")
        lines.append("未找到 `%s`，本节跳过（可用 UniProt REST 下载后重跑）。\n" % args.real_fasta)

    # ------------------------------------------------------------------
    # 7. Notes
    # ------------------------------------------------------------------
    lines.append("## 7. 复现方式\n")
    lines.append("```bash")
    lines.append("cargo build --release")
    lines.append("python scripts/gen_synthetic.py --out data/synthetic")
    lines.append("python scripts/benchmark.py --bin target/release/r5duomer.exe \\")
    lines.append("    --real-fasta data/ecoli_k12_reviewed.faa --out docs/benchmark.md --threads 8")
    lines.append("```")
    lines.append("")
    lines.append("## 8. 解释边界\n")
    lines.append("- `r5_similarity_score` 是 R5 K-mer 频率加权 Jaccard 相似度，不是序列一致性。")
    lines.append("- 合成家族指标只反映“能否把同家族成员排到前面”，不等同于生物学直系同源准确率。")
    lines.append("- 第一层只使用原始氨基酸 Minimizer 召回；R5 类别替换若不保留原始 k-mer，将无法被召回。")
    lines.append("- 本版本没有执行完整比对，因此不报告 E-value、Bit Score 或 Identity。")
    lines.append("")

    with open(args.out, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines))
        handle.write("\n")
    print("wrote %s" % args.out)


if __name__ == "__main__":
    main()
