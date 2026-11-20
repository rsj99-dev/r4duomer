#!/usr/bin/env python3
"""Ranking metrics for R5 DuoMer (r5duomer) result TSVs.

Given a result TSV produced by `r5duomer search` and a labels TSV of the form

    target_id<TAB>family<TAB>role

this script reports candidate coverage, Precision@K, Recall@K and MRR of the
R5 ranking.  Labels from the synthetic generator encode a *synthetic* family
membership; these metrics are not biological ortholog accuracy.

Example:
    python scripts/evaluate_ranking.py results.tsv data/synthetic/labels.tsv \
        --query-prefix q_ --k 1,3,5,10
"""

import argparse
import collections
import csv
import json
import sys


def load_labels(path):
    labels = {}
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            labels[row["target_id"]] = row["family"]
    return labels


def load_results(path):
    results = collections.OrderedDict()
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            results.setdefault(row["query_id"], []).append(row)
    return results


def query_family(query_id, labels, prefix):
    if prefix and query_id.startswith(prefix):
        return query_id[len(prefix):]
    return labels.get(query_id, query_id)


def compute_metrics(results_path, labels_path, query_prefix="q_", ks=(1, 3, 5, 10)):
    """Compute ranking metrics for one result TSV."""
    labels = load_labels(labels_path)
    results = load_results(results_path)

    members = collections.defaultdict(set)
    for target_id, family in labels.items():
        members[family].add(target_id)

    total_queries = len(results)
    covered = sum(1 for rows in results.values() if rows)
    precision_hits = {k: 0 for k in ks}
    count_slots = {k: 0 for k in ks}
    recall_hits = {k: 0 for k in ks}
    recall_denom = {k: 0 for k in ks}
    reciprocal_rank = 0.0
    rank_one_same_family = 0
    rows_total = 0
    self_top1 = 0
    self_top1_checked = 0

    for query_id, rows in results.items():
        family = query_family(query_id, labels, query_prefix)
        family_members = members.get(family, set())
        first_hit = None
        top_score = None
        for index, row in enumerate(rows):
            rows_total += 1
            same_family = labels.get(row["target_id"], row["target_id"]) == family
            if same_family and first_hit is None:
                first_hit = index + 1
            if index == 0:
                top_score = row["r5_similarity_score"]
                if same_family:
                    rank_one_same_family += 1
                if row["target_id"] in labels or row["target_id"] == query_id:
                    self_top1_checked += 1
                    if row["target_id"] == query_id:
                        self_top1 += 1
            for k in ks:
                if index < k:
                    count_slots[k] += 1
                    if same_family:
                        precision_hits[k] += 1
        if first_hit is not None:
            reciprocal_rank += 1.0 / first_hit
        for k in ks:
            recall_denom[k] += len(family_members)
            recall_hits[k] += sum(
                1 for row in rows[:k] if row["target_id"] in family_members
            )

    metrics = {
        "queries": total_queries,
        "queries_with_candidates": covered,
        "candidate_coverage": covered / total_queries if total_queries else 0.0,
        "reported_rows": rows_total,
        "mean_reported_rows": rows_total / total_queries if total_queries else 0.0,
        "self_top1_rate": self_top1 / self_top1_checked if self_top1_checked else None,
        "mrr": reciprocal_rank / total_queries if total_queries else 0.0,
        "top1_same_family_rate": rank_one_same_family / total_queries if total_queries else 0.0,
        "precision_at": {},
        "recall_at": {},
        "top1_score": top_score,
    }
    for k in ks:
        metrics["precision_at"][str(k)] = (
            precision_hits[k] / count_slots[k] if count_slots[k] else 0.0
        )
        metrics["recall_at"][str(k)] = (
            recall_hits[k] / recall_denom[k] if recall_denom[k] else 0.0
        )
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results")
    parser.add_argument("labels")
    parser.add_argument("--query-prefix", default="q_")
    parser.add_argument("--k", default="1,3,5,10")
    parser.add_argument("--json-out")
    args = parser.parse_args()

    ks = tuple(int(value) for value in args.k.split(",") if value.strip())
    metrics = compute_metrics(args.results, args.labels, args.query_prefix, ks)
    print(json.dumps(metrics, indent=2))
    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8", newline="\n") as handle:
            json.dump(metrics, handle, indent=2)
            handle.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
