#!/usr/bin/env python3
"""Compare two Lyrebird versions benchmarked side by side (output_<tool>/ dirs).

Run from the repository root:
    pixi run python bin/compare_lyrebird_versions.py --baseline lyrebird --new lyrebird_weebill --output-dir comparison

Writes TSVs to --output-dir and prints a summary.
"""
import argparse
import glob
import os
import re

import polars as pl

OPAL_BENCHMARKS = ["1_sanity_10x", "2_known_strains_toy", "3_known_strains_marine", "4_known_species_marine", "5_sanity_microbial"]
ALL_BENCHMARKS = OPAL_BENCHMARKS + ["6_novel_species_1_component"]
RANKS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]
OPAL_METRICS = ["Bray-Curtis distance", "L1 norm error", "F1 score", "Purity", "Completeness", "False positives", "False negatives"]
LOWER_IS_BETTER = {"Bray-Curtis distance", "L1 norm error", "False positives", "False negatives"}


def read_opal(bench, tool):
    files = sorted(glob.glob(f"{bench}/output_{tool}/opal/*.opal_report"))
    frames = []
    for f in files:
        sample = os.path.basename(f).removesuffix(".opal_report")
        frames.append(
            pl.read_csv(f, separator="\t", infer_schema_length=0)
            .filter(pl.col("tool") != "Gold standard")
            .select("rank", "metric", pl.col("value").cast(pl.Float64))
            .with_columns(sample=pl.lit(sample))
        )
    if not frames:
        return None
    return pl.concat(frames).with_columns(benchmark=pl.lit(bench), tool=pl.lit(tool))


def opal_comparison(baseline, new):
    per_sample = []
    for bench in OPAL_BENCHMARKS:
        b, n = read_opal(bench, baseline), read_opal(bench, new)
        if b is None or n is None:
            print(f"WARNING: missing OPAL reports for {bench}, skipping")
            continue
        j = b.drop("tool").join(n.drop("tool"), on=["benchmark", "sample", "rank", "metric"], suffix="_new", how="inner")
        per_sample.append(j.rename({"value": "baseline", "value_new": "new"}))
    per_sample = pl.concat(per_sample).filter(pl.col("metric").is_in(OPAL_METRICS) & pl.col("rank").is_in(RANKS))
    lower = pl.col("metric").is_in(list(LOWER_IS_BETTER))
    per_sample = per_sample.with_columns(
        better=pl.when(lower).then(pl.col("new") < pl.col("baseline")).otherwise(pl.col("new") > pl.col("baseline")),
        worse=pl.when(lower).then(pl.col("new") > pl.col("baseline")).otherwise(pl.col("new") < pl.col("baseline")),
    )
    summary = (
        per_sample.group_by("benchmark", "rank", "metric")
        .agg(
            n=pl.len(),
            baseline_mean=pl.col("baseline").mean(),
            new_mean=pl.col("new").mean(),
            n_better=pl.col("better").sum(),
            n_worse=pl.col("worse").sum(),
        )
        .with_columns(delta=pl.col("new_mean") - pl.col("baseline_mean"))
        .with_columns(rank_order=pl.col("rank").replace_strict({r: i for i, r in enumerate(RANKS)}))
        .sort("benchmark", "metric", "rank_order")
        .drop("rank_order")
    )
    return per_sample, summary


def fpr_comparison(baseline, new):
    rows = []
    for tool in (baseline, new):
        f = f"5_sanity_microbial/output_{tool}/{tool}_fpr.tsv"
        if not os.path.exists(f):
            print(f"WARNING: missing {f}")
            continue
        d = pl.read_csv(f, separator="\t")
        sums = d.select(pl.exclude("OTU_table").sum())
        rows.append(sums.with_columns(
            tool=pl.lit(tool),
            n_samples=pl.lit(d.height),
            n_samples_with_false_viral=pl.lit(d.filter(pl.col("false_viral") > 0).height),
        ))
    if not rows:
        return None
    out = pl.concat(rows, how="diagonal")
    return out.with_columns(
        false_viral_fraction_of_viral_calls=pl.col("false_viral") / (pl.col("false_viral") + pl.col("true_viral")),
    ).select("tool", "n_samples", "n_samples_with_false_viral", "true_viral", "false_viral",
             "false_viral_fraction_of_viral_calls", "true_microbial", "false_microbial", "root_viral", "root_microbial")


def deepest_rank(taxonomy):
    parts = [p.strip() for p in taxonomy.split(";")]
    prefixes = {"d": "kingdom", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus", "s": "species"}
    rank = "root"
    for p in parts:
        m = re.match(r"^([dpcofgs])__", p)
        if m:
            rank = prefixes[m.group(1)]
    return rank


def novel_species_comparison(baseline, new):
    bench = "6_novel_species_1_component"
    truth_tax = pl.read_csv(f"{bench}/genome_rep_tax.csv", separator="\t", has_header=False, new_columns=["sample", "truth_taxonomy"])
    rows = []
    for sample, truth in truth_tax.iter_rows():
        tcov = pl.read_csv(f"{bench}/truths/{sample}.relabund_condensed", separator="\t")["coverage"].sum()
        truth_genus = re.search(r"g__([^;]+)", truth).group(1).strip()
        for tool in (baseline, new):
            f = f"{bench}/output_{tool}/{sample}.profile"
            if not os.path.exists(f):
                continue
            p = pl.read_csv(f, separator="\t", schema_overrides={"coverage": pl.Float64, "taxonomy": pl.String})
            cov = p["coverage"].sum()
            top = p.sort("coverage", descending=True).row(0, named=True) if p.height else None
            rows.append(dict(
                sample=sample, tool=tool, truth_coverage=tcov, coverage=cov,
                n_taxa=p.height,
                top_taxonomy=top["taxonomy"] if top else "",
                top_rank=deepest_rank(top["taxonomy"]) if top else "none",
                top_fraction=(top["coverage"] / cov) if top and cov > 0 else 0.0,
                genus_name_in_top=bool(top) and truth_genus in top["taxonomy"],
            ))
    d = pl.DataFrame(rows).with_columns(abs_rel_coverage_error=((pl.col("coverage") - pl.col("truth_coverage")).abs() / pl.col("truth_coverage")))
    summary = d.group_by("tool").agg(
        n_samples=pl.len(),
        n_detected=(pl.col("coverage") > 0).sum(),
        mean_abs_rel_coverage_error=pl.col("abs_rel_coverage_error").mean(),
        mean_n_taxa=pl.col("n_taxa").mean(),
        mean_top_fraction=pl.col("top_fraction").mean(),
        n_top_at_species=(pl.col("top_rank") == "species").sum(),
        n_top_at_genus=(pl.col("top_rank") == "genus").sum(),
        n_top_above_genus=(~pl.col("top_rank").is_in(["species", "genus"])).sum(),
        n_truth_genus_name_in_top=pl.col("genus_name_in_top").sum(),
    ).sort("tool")
    wide = d.select("sample", "tool", "top_taxonomy").pivot(on="tool", index="sample", values="top_taxonomy")
    agree = wide.filter(pl.col(baseline) == pl.col(new)).height if baseline in wide.columns and new in wide.columns else None
    return d, summary, agree, wide.height


def runtime_comparison(baseline, new):
    rows = []
    for bench in ALL_BENCHMARKS:
        for tool in (baseline, new):
            for f in glob.glob(f"{bench}/benchmarks/{tool}/*.benchmark"):
                r = pl.read_csv(f, separator="\t", infer_schema_length=0).row(0, named=True)
                rows.append(dict(benchmark=bench, tool=tool, sample=os.path.basename(f).split("-")[0] if "-" in os.path.basename(f) else os.path.basename(f),
                                 s=float(r["s"]), max_rss_mb=float(r["max_rss"]), cpu_time=float(r["cpu_time"])))
    d = pl.DataFrame(rows)
    summary = d.group_by("benchmark", "tool").agg(
        n=pl.len(), mean_s=pl.col("s").mean(), median_s=pl.col("s").median(),
        mean_max_rss_mb=pl.col("max_rss_mb").mean(), max_max_rss_mb=pl.col("max_rss_mb").max(),
    ).sort("benchmark", "tool")
    return d, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--baseline", default="lyrebird")
    parser.add_argument("--new", default="lyrebird_weebill")
    parser.add_argument("--output-dir", default="comparison")
    args = parser.parse_args()
    if args.baseline == args.new:
        parser.error("--baseline and --new must differ")
    os.makedirs(args.output_dir, exist_ok=True)
    pl.Config.set_tbl_rows(200)
    pl.Config.set_tbl_cols(20)
    pl.Config.set_fmt_str_lengths(60)
    pl.Config.set_tbl_width_chars(250)

    per_sample, summary = opal_comparison(args.baseline, args.new)
    per_sample.write_csv(f"{args.output_dir}/opal_per_sample.tsv", separator="\t")
    summary.write_csv(f"{args.output_dir}/opal_summary.tsv", separator="\t")
    print("## OPAL (benchmarks 1-5), mean over samples")
    for metric in ["Bray-Curtis distance", "F1 score", "L1 norm error"]:
        print(f"\n### {metric}")
        print(summary.filter(pl.col("metric") == metric).drop("metric"))

    fpr = fpr_comparison(args.baseline, args.new)
    if fpr is not None:
        fpr.write_csv(f"{args.output_dir}/sanity_microbial_fpr.tsv", separator="\t")
        print("\n## Benchmark 5 (viral vs microbial false positives), summed over samples")
        print(fpr)

    d6, s6, agree, n6 = novel_species_comparison(args.baseline, args.new)
    d6.write_csv(f"{args.output_dir}/novel_species_per_sample.tsv", separator="\t")
    s6.write_csv(f"{args.output_dir}/novel_species_summary.tsv", separator="\t")
    print("\n## Benchmark 6 (single novel-species genome at 10x)")
    print(s6)
    print(f"Top taxon identical between versions in {agree}/{n6} samples")

    rt, rts = runtime_comparison(args.baseline, args.new)
    rt.write_csv(f"{args.output_dir}/runtime_per_sample.tsv", separator="\t")
    rts.write_csv(f"{args.output_dir}/runtime_summary.tsv", separator="\t")
    print("\n## Runtime / memory (1 thread per sample)")
    print(rts)


if __name__ == "__main__":
    main()
