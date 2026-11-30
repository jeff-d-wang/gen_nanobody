#!/usr/bin/env python3
"""Cluster-bootstrap recomputation of the two statistics that pool dependent units.

Both figures the report quotes were first computed over observations that are
not independent: the 84 generated candidates come from 21 targets, and the 49
affinity comparisons come from 24 groups. This recomputes each with the
dependent unit as the resampling unit, and for the candidate correlation also
reports the within-target correlation, which is the direction screening would
actually use.

  RQ3  python3 rq_cluster_bootstrap.py --b5 results/b5_failures.csv ...
  RQ2  ... --comparisons <informative_pair_comparisons.csv>

Either input may be omitted; the corresponding block is then skipped.
stdlib only.
"""
import argparse
import csv
import itertools
import math
import random
import statistics as st
from collections import defaultdict

CONFIDENCE = ["plddt_cdr", "plddt_framework", "iptm"]
PRIMARY_TIER = "structure_paper_proxy_EXPLORATORY"
OUTCOME = {"correct": 1.0, "incorrect": 0.0, "tie": 0.5}


def spearman(xs, ys):
    n = len(xs)
    if n < 3:
        return float("nan")

    def ranks(v):
        order = sorted(range(n), key=lambda i: v[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r

    rx, ry = ranks(xs), ranks(ys)
    mx, my = st.mean(rx), st.mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den else float("nan")


def concordance(rows, metric):
    agree = total = 0.0
    for a, b in itertools.combinations(rows, 2):
        dy = float(a["epitope_recovery"]) - float(b["epitope_recovery"])
        if dy == 0:
            continue
        dx = float(a[metric]) - float(b[metric])
        total += 1
        agree += 1.0 if dx * dy > 0 else (0.5 if dx == 0 else 0.0)
    return agree / total if total else float("nan")


def rq3(path, rng, draws, writer):
    rows = [r for r in csv.DictReader(open(path)) if r["epitope_recovery"]]
    by_target = defaultdict(list)
    for r in rows:
        by_target[r["target"]].append(r)
    targets = sorted(by_target)

    print("RQ3  confidence against epitope contact, %d candidates from %d targets"
          % (len(rows), len(targets)))
    print("%-18s %10s %22s %22s" %
          ("metric", "pooled", "95% CI over targets", "mean within target"))
    for metric in CONFIDENCE:
        y_all = [float(r["epitope_recovery"]) for r in rows]
        x_all = [float(r[metric]) for r in rows]
        pooled = spearman(x_all, y_all)

        boot = []
        for _ in range(draws):
            sample = []
            for _ in range(len(targets)):
                sample += by_target[rng.choice(targets)]
            boot.append(spearman([float(r[metric]) for r in sample],
                                 [float(r["epitope_recovery"]) for r in sample]))
        boot.sort()
        lo, hi = boot[int(0.025 * draws)], boot[int(0.975 * draws)]

        within = {}
        for t in targets:
            rs = by_target[t]
            if len(rs) >= 4 and len({r["epitope_recovery"] for r in rs}) > 1:
                within[t] = spearman([float(r[metric]) for r in rs],
                                     [float(r["epitope_recovery"]) for r in rs])
        varying = sorted(within)
        wmean = st.mean(within[t] for t in varying)

        wboot = []
        for _ in range(draws):
            wboot.append(st.mean(within[rng.choice(varying)] for _ in varying))
        wboot.sort()
        wlo, whi = wboot[int(0.025 * draws)], wboot[int(0.975 * draws)]
        conc = st.mean(concordance(by_target[t], metric) for t in varying)

        print("%-18s %10.3f     [%+.3f, %+.3f]   %+.3f over %d targets" %
              (metric, pooled, lo, hi, wmean, len(varying)))
        print("%-18s %10s     %-22s   [%+.3f, %+.3f], concordance %.3f" %
              ("", "", "", wlo, whi, conc))
        writer.writerow({
            "analysis": "rq3_confidence_vs_contact", "quantity": metric,
            "estimate": round(pooled, 4), "ci_low": round(lo, 4), "ci_high": round(hi, 4),
            "p_bootstrap": "", "n_units": len(targets), "unit": "target",
            "within_unit_mean": round(wmean, 4),
        })
        writer.writerow({
            "analysis": "rq3_confidence_vs_contact_within_target", "quantity": metric,
            "estimate": round(wmean, 4), "ci_low": round(wlo, 4), "ci_high": round(whi, 4),
            "p_bootstrap": "", "n_units": len(varying), "unit": "target",
            "within_unit_mean": round(conc, 4),
        })


def rq2(path, rng, draws, writer):
    rows = [r for r in csv.DictReader(open(path)) if r["tier"] == PRIMARY_TIER]
    nb, ag = defaultdict(dict), defaultdict(dict)
    for r in rows:
        g = (r["antigen_id"], r["structure_study_proxy"])
        k = (r["pair_i"], r["pair_j"])
        if r["metric"] == "vhh_residues":
            nb[g][k] = OUTCOME[r["outcome"]]
        elif r["metric"] == "ag_residues":
            ag[g][k] = OUTCOME[r["outcome"]]
    groups = [g for g in nb if g in ag and set(nb[g]) & set(ag[g])]

    def difference(gs):
        per = []
        for g in gs:
            keys = sorted(set(nb[g]) & set(ag[g]))
            per.append(st.mean(nb[g][k] for k in keys) - st.mean(ag[g][k] for k in keys))
        return st.mean(per)

    obs = difference(groups)
    boot = sorted(difference([rng.choice(groups) for _ in groups]) for _ in range(draws))
    lo, hi = boot[int(0.025 * draws)], boot[int(0.975 * draws)]
    centred = [d - obs for d in boot]
    p = (sum(1 for d in centred if abs(d) >= abs(obs)) + 1) / (len(centred) + 1)

    print("\nRQ2  nanobody-side minus antigen-side agreement, %d groups" % len(groups))
    print("   %+.3f   95%% CI [%+.3f, %+.3f]   bootstrap p = %.4f" % (obs, lo, hi, p))
    writer.writerow({
        "analysis": "rq2_contact_count_difference", "quantity": "vhh_minus_ag_agreement",
        "estimate": round(obs, 4), "ci_low": round(lo, 4), "ci_high": round(hi, 4),
        "p_bootstrap": round(p, 4), "n_units": len(groups), "unit": "group",
        "within_unit_mean": "",
    })


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--b5", help="results/b5_failures.csv")
    ap.add_argument("--comparisons", help="informative_pair_comparisons.csv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--draws", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=37)
    a = ap.parse_args()

    cols = ["analysis", "quantity", "estimate", "ci_low", "ci_high",
            "p_bootstrap", "n_units", "unit", "within_unit_mean"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        if a.b5:
            rq3(a.b5, random.Random(a.seed), a.draws, w)
        if a.comparisons:
            rq2(a.comparisons, random.Random(a.seed), a.draws, w)
    print("\nwrote %s" % a.out)


if __name__ == "__main__":
    main()
