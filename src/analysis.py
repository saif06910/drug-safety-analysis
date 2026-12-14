"""Compare adverse effects across two treatment arms in a teaching dataset."""
import argparse
from collections import Counter
import csv
import math
from pathlib import Path
from random import Random

from scipy.stats import chi2_contingency, mannwhitneyu, norm


GROUPS = ("Drug", "Placebo")


def example():
    rng = Random(2026)
    groups = {}
    for group, size, effect_chance in (("Drug", 240, 0.35), ("Placebo", 120, 0.20)):
        rows = []
        for _ in range(size):
            age = round(rng.uniform(25, 75), 1)
            count = 1 + int(rng.random() < 0.30) if rng.random() < effect_chance else 0
            rows.append((age, count))
        groups[group] = rows
    return groups


def load_csv(path):
    groups = {group: [] for group in GROUPS}
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        if not {"trx", "age", "adverse_effects", "num_effects"}.issubset(reader.fieldnames or []):
            raise ValueError("Expected trx, age, adverse_effects and num_effects columns")
        for row in reader:
            try:
                group = row["trx"].strip().title()
                age = float(row["age"])
                count = int(row["num_effects"])
                flag = row["adverse_effects"].strip().lower()
                explicit = {"yes": True, "true": True, "1": True, "no": False, "false": False, "0": False}[flag]
                if group not in groups or not math.isfinite(age) or age < 0 or count < 0 or explicit != (count > 0):
                    raise ValueError
            except (KeyError, TypeError, AttributeError, ValueError) as error:
                raise ValueError(f"Invalid or inconsistent treatment record at CSV line {reader.line_num}") from error
            groups[group].append((age, count))
    return groups


def analyze(groups):
    counts = {group: Counter(count for _, count in groups[group]) for group in GROUPS}
    n_drug, n_placebo = (len(groups[group]) for group in GROUPS)
    if not n_drug or not n_placebo:
        raise ValueError("Both treatment arms must have observations")
    yes_drug, yes_placebo = (len(groups[group]) - counts[group][0] for group in GROUPS)
    drug, placebo = yes_drug / n_drug, yes_placebo / n_placebo
    pooled = (yes_drug + yes_placebo) / (n_drug + n_placebo)
    expected = [n * p for n in (n_drug, n_placebo) for p in (pooled, 1 - pooled)]
    p_rate = None
    if min(expected) >= 5:
        error = math.sqrt(pooled * (1 - pooled) * (1 / n_drug + 1 / n_placebo))
        p_rate = float(2 * norm.sf(abs(drug - placebo) / error))

    levels = sorted(set(counts["Drug"]) | set(counts["Placebo"]))
    p_counts = None
    if len(levels) > 1:
        contingency = [[counts[group][level] for level in levels] for group in GROUPS]
        result = chi2_contingency(contingency, correction=False)
        if (result.expected_freq >= 5).all():
            p_counts = float(result.pvalue)

    ages = [[age for age, _ in groups[group]] for group in GROUPS]
    p_ages = float(mannwhitneyu(*ages, alternative="two-sided").pvalue)
    return drug, placebo, yes_drug, yes_placebo, n_drug, n_placebo, p_rate, p_counts, p_ages


def pvalue(value):
    return "skipped (sparse expected counts)" if value is None else f"{value:.4g}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--demo", action="store_true", help="Generate synthetic observations")
    inputs.add_argument("--csv", type=Path, help="Use a locally supplied participant-level CSV")
    args = parser.parse_args()
    try:
        data = example() if args.demo else load_csv(args.csv)
        drug, placebo, yd, yp, nd, np, rate, count, age = analyze(data)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print("Synthetic demo" if args.demo else "Locally supplied data")
    print(f"Any adverse effect: Drug {yd}/{nd} ({drug:.1%}); Placebo {yp}/{np} ({placebo:.1%})")
    print(f"Drug minus placebo: {(drug - placebo) * 100:+.1f} percentage points")
    print(f"Two-proportion z-test p: {pvalue(rate)}")
    print(f"Effect count vs. treatment (Pearson chi-square) p: {pvalue(count)}")
    print(f"Age distributions (Mann–Whitney U) p: {age:.4g}")


if __name__ == "__main__":
    main()
