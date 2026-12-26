"""Recompute the numbers of the report from the tables in this folder, next to the values that it prints.

usage: python tables.py          Python 3.10 or later, standard library only. Exits with 1 if a number differs.
"""
import csv
import math
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ML, LT, TH = "ML and AI", "learning theory", "theoretical computer science"
differ = []


def load(name, *whole_numbers):
    with (HERE / name).open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return [{k: int(v) if k in whole_numbers else v for k, v in r.items()} for r in rows]


PRINTED, NO_REPAIR = LEVELS = ("false_as_printed", "no_repair_found")  # a main result is false as printed; no natural repair keeps the claim
P = load("papers.tsv")
S = load("strata.tsv", "rank_quarter", "proof_quarter", "theorem_quarter", "papers", *LEVELS)
V = load("venues.tsv", *(x + after for x in ("papers", *LEVELS) for after in ("", "_round_2")))
R2 = [r for r in P if r["round"] == "2"]


def show(what, got, report):
    """Print one number; `report` is the value that stands in the report."""
    same = str(got) == str(report)
    if not same:
        differ.append(what)
    print(f"  {what}: {got}" + ("" if same else f"   <-- the report says {report}"))


def section(title):
    print(f"\n{title}")


def wilson(k, n, z=1.959964):
    """95% Wilson score interval for k out of n."""
    p, d = k / n, 1 + z * z / n
    mid, half = (p + z * z / (2 * n)) / d, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(mid - half, 0), mid + half


def pct(k, n):
    return f"{100 * k / n:.1f}"


def rate(k, n):
    lo, hi = wilson(k, n)
    return f"{k:,}/{n:,} = {100 * k / n:.1f}% ({100 * lo:.1f} to {100 * hi:.1f})"


def kept(r):
    """The external review kept the paper in Main."""
    return r["external_class"] == "Main"


def refuted(r, level):
    """The rates of the report count a paper that the external review kept in Main if the recheck confirmed it at this level."""
    no_repair = r["recheck_class"] == "Main"
    return kept(r) and (no_repair or level == PRINTED and r["recheck_class"] == "Secondary" and r["recheck_main_result"] == "yes")


def final(r):
    """The class after the recheck, or "no verdict" for a paper that the recheck left out or could not decide."""
    return "no verdict" if kept(r) and r["recheck_class"] in ("", "Undecided") else r["final_class"]


def fisher(a, b, c, d, digits=2):
    """Two-sided p-value of Fisher's exact test for the table a, b / c, d."""
    n, r, k = a + b + c + d, a + b, a + c
    p = [math.comb(r, x) * math.comb(n - r, k - x) / math.comb(n, k) for x in range(min(r, k) + 1) if k - x <= n - r]
    seen = math.comb(r, a) * math.comb(n - r, k - a) / math.comb(n, k)
    return f"{sum(x for x in p if x <= seen * (1 + 1e-9)):.{digits}f}"


def of(rows, level):
    return rate(sum(refuted(r, level) for r in rows), len(rows))


def total(rows, *keys):
    return tuple(sum(r[k] for r in rows) for k in keys)


def mantel_haenszel(stratum, level):
    """Pooled odds ratio of a refuted main result, ML against theory, over the strata, with a 95% interval
    (Robins-Breslow-Greenland variance of the logarithm)."""
    cells = defaultdict(lambda: [0, 0, 0, 0])  # ML refuted, ML not, theory refuted, theory not
    for r in S:
        if r["field"] in (ML, TH):
            i = 0 if r["field"] == ML else 2
            cells[stratum(r)][i] += r[level]
            cells[stratum(r)][i + 1] += r["papers"] - r[level]
    R = T = pr = mixed = qs = 0.0
    for a, b, c, d in cells.values():
        n = a + b + c + d
        rr, ss, p, q = a * d / n, b * c / n, (a + d) / n, (b + c) / n
        R, T, pr, mixed, qs = R + rr, T + ss, pr + p * rr, mixed + p * ss + q * rr, qs + q * ss
    se = math.sqrt(pr / (2 * R * R) + mixed / (2 * R * T) + qs / (2 * T * T))
    return f"{R / T:.1f} ({R / T * math.exp(-1.96 * se):.1f} to {R / T * math.exp(1.96 * se):.1f})"


section("Section 2: papers, search and judging")
show("papers", f"{len(P):,}", "10,956")
show("papers by round", [Counter(r["round"] for r in P)[x] for x in "1234"], [287, 9712, 890, 67])
show("papers by field", [total([v for v in V if v["field"] == f], "papers")[0] for f in (ML, LT, TH, "combinatorics")], [7039, 404, 2623, 890])
show("round 2, read by A, B, C, E", [sum(x in r["read_by"] for r in R2) for x in "ABCE"], [2031, 1033, 6790, 375])
top_a = total([s for s in S if "A" in s["read_by"] and s["rank_quarter"] == 4], "papers")[0]
show("share of A's papers from the top quarter of the ranking", f"{top_a / 2031:.0%}", "92%")
readers = Counter(len(r["read_by"]) for r in R2)
show("round 2, papers read by one agent, by two, and without a recorded reading", [readers[k] for k in (1, 2, 0)], [9173, 528, 11])
show("round 3, read by D and not read", [sum(r["round"] == "3" and r["read_by"] == x for r in P) for x in ("D", "")], [593, 297])
show("claims judged by a model of another provider", f"{sum(r['second_reader'] == 'model of another provider' for r in P):,}", "2,110")
show("claims without a second reader, of E and of round 4", [sum(r["second_reader"] == "none" and x for r in P for x in [r["round"] == y]) for y in "24"], [90, 43])
again = [r for r in P if r["judged_again"]]
stayed = [r for r in again if r["judged_again"] == "stayed in Main"]
show("judged again under the sharper rule, stayed in Main, kept by the external review", [len(again), len(stayed), sum(map(kept, stayed))], [112, 21, 16])
sent, sample = [r for r in P if r["external_class"]], [r for r in P if r["sample_class"]]
show("flagged by an agent", f"{sum(bool(r['flagged_by']) for r in P):,}", "8,875")
show("sent to the external review, kept", [len(sent), sum(map(kept, sent))], [592, 472])
show("recheck: a main result false as printed, no repair found, no verdict", [*(sum(refuted(r, x) for r in P) for x in LEVELS), sum(kept(r) and r["recheck_class"] in ("", "Undecided") for r in P)], [456, 273, 6])
spared = [r for r in P if (r["said_to_break_main"] or r["judged_again"]) and r["class_before_external"] == "Secondary"]
moved = [r for r in sent if r["external_class"] == "Secondary"]
show("said to break a main result, then put in Secondary before the external review, and by it", [len(spared), len(moved)], [452, 68])
in_field = {f: total([v for v in V if v["field"] == f], "papers", PRINTED) for f in (ML, TH)}
show("first level if these and the papers without a verdict counted, ML and theory (per cent)",
     [f"{100 * (hits + sum(r['field'] == f for r in spared + moved)) / n:.0f} {pct(hits + sum(kept(r) and r['recheck_class'] in ('', 'Undecided') and r['field'] == f for r in P), n)}"
      for f, (n, hits) in in_field.items()], ["12 5.9", "3 1.3"])
show("theory papers read as arXiv versions", f"{total([v for v in V if v['venue'] in ('STOC', 'FOCS', 'EC')], 'papers')[0] / in_field[TH][0]:.0%}", "32%")

section("Section 3: how often a main result fails")
for f, reports in ((ML, ("411/7,039 = 5.8% (5.3 to 6.4)", "253/7,039 = 3.6% (3.2 to 4.1)")), (LT, ("13/404 = 3.2% (1.9 to 5.4)", "4/404 = 1.0% (0.4 to 2.5)")),
                   (TH, ("31/2,623 = 1.2% (0.8 to 1.7)", "15/2,623 = 0.6% (0.3 to 0.9)"))):
    papers, *hits = total([v for v in V if v["field"] == f], "papers", *LEVELS)
    for level, k, report in zip(LEVELS, hits, reports):
        show(f"{level}, {f}", rate(k, papers), report)
print("  Classes of the papers of rounds 1 to 3 after the recheck, in per cent: Main, Secondary, Gap, Typo, other, nothing found")
early = {f: [r for r in P if r["round"] != "4" and r["field"] == f] for f in (ML, LT, TH)}
for f, report, more in ((ML, "3.6 66.7 10.1 7.8 2.2 9.5", ["70", "8.3", "90"]), (LT, "1.0 68.2 12.0 9.5 1.8 7.5", None), (TH, "0.6 45.0 19.4 10.2 1.7 23.1", ["46", "2.6", "77"])):
    ends = Counter(final(r) or ("not reviewed" if r["flagged_by"] else "nothing found") for r in early[f])
    n, named = len(early[f]), ("Main", "Secondary", "Gap", "Typo", "nothing found")
    show(f"{f}, {n:,} papers", " ".join(pct(x, n) for x in (*(ends[k] for k in named[:4]), n - sum(ends[k] for k in named), ends[named[4]])), report)
    false = ends["Main"] + ends["Secondary"]
    if more:
        show(f"{f}: some numbered claim false as printed, of these with a main result, flagged by an agent (per cent)",
             [f"{100 * false / n:.0f}", pct(sum(refuted(r, PRINTED) for r in early[f]), false), f"{100 * sum(bool(r['flagged_by']) for r in early[f]) / n:.0f}"], more)
lighter = [r for r in P if r["class_before_external"] in ("Secondary", "Gap", "Typo")]
show("papers in a lighter class before the external review that it saw", sum(bool(r["external_class"]) for r in lighter), 0)
second = [r for r in early[ML] if r["final_class"] == "Secondary"]
show("ML papers in Secondary with claim and only check from runs of C", f"{sum(r['flagged_by'] == 'C' and r['second_reader'] == 'run of C' and not r['external_class'] for r in second) / len(second):.0%}", "62%")
broken = [[r for r in P if refuted(r, PRINTED) and r["field"] == f] for f in (ML, TH)]
repaired = [sum(not refuted(r, NO_REPAIR) for r in rows) for rows in broken]
show("a repair keeps the claim, of the main results false as printed, ML and theory", [f"{k / len(rows):.0%}" for k, rows in zip(repaired, broken)], ["38%", "52%"])
show("p-value of the difference (Fisher)", fisher(repaired[0], len(broken[0]) - repaired[0], repaired[1], len(broken[1]) - repaired[1]), "0.18")
rate_th = len(broken[1]) / in_field[TH][0]
show("chance of 5 or more in 94 papers at our theory rate", f"{1 - sum(math.comb(94, k) * rate_th ** k * (1 - rate_th) ** (94 - k) for k in range(5)):.3f}", "0.005")
show("found 7 of 11 against 1 of 5, p-value (Fisher)", fisher(7, 4, 1, 4), "0.28")
UNMATCHED, MATCHED = "odds ratio of ML against theory, no matching", "odds ratio, matched on the three quarters and on whether A and B read the paper"
REPORT = {  # the values that stand in the report; a number without one is only printed
    NO_REPAIR: {UNMATCHED: "6.6", MATCHED: "6.3 (3.4 to 11.8)",
        "ML papers of the top quarter read by A only": "40/930 = 4.3% (3.2 to 5.8)",
        "ML papers of the top quarter read by B only": "21/333 = 6.3% (4.2 to 9.4)",
        "ML papers of the top quarter read by A and B": "13/239 = 5.4% (3.2 to 9.1)"},
    PRINTED: {
        UNMATCHED: "5.2", MATCHED: "5.4 (3.4 to 8.5)",
        "judged by a model of another provider, ML and theory": ["10.7", "3.0"],
        "judged by a run of C, ML and theory": ["5.2", "1.3"],
        f"lowest and highest rate of a venue with 100 papers or more, {ML}": "4.7 to 8.1",
        f"lowest and highest rate of a venue with 100 papers or more, {TH}": "0.0 to 2.2",
        "by quarter of the ranking, ML rate over theory rate, smallest of the four": "3.6",
        f"rate in 2025 and 2026, {ML}": ["236/3,788 = 6.2%", "175/3,251 = 5.4%"],
        f"rate in 2025 and 2026, {TH}": ["13/1,193 = 1.1%", "18/1,430 = 1.3%"],
        f"two-sided p-value of the difference, {ML}": "0.13",
        "round 2, theory read as arXiv versions and as published": ["1.0", "1.3"],
        "STOC 2025 and 2026": ["2 of 167", "0 of 161"],
        "round 1": "17/287 = 5.9% (3.7 to 9.3)",
        f"rate with the corrected papers, {ML}": "6.0",
        f"rate with the corrected papers, {TH}": "1.3",
        "ML papers of the top quarter read by A only": "66/930 = 7.1% (5.6 to 8.9)",
        "ML papers of the top quarter read by B only": "32/333 = 9.6% (6.9 to 13.3)",
        "ML papers of the top quarter read by A and B": "31/239 = 13.0% (9.3 to 17.8)"}}
for level in LEVELS:
    said = REPORT[level]

    def at_level(what, got):
        show(f"{level}, {what}", got, said.pop(what, got))
    for x in ("", "A", "B", "C", "E"):
        for f in (ML, TH):
            at_level(f"round 2, {'read by ' + x if x else 'all'}, {f}", of([r for r in R2 if x in r["read_by"] and r["field"] == f], level))
    for judge in ("model of another provider", "run of C"):
        rows = [r for r in P if r["round"] in "12" and r["second_reader"] == judge]
        at_level(f"judged by a {judge}, ML and theory", [pct(sum(refuted(r, level) for r in rows if r["field"] == f), sum(r["field"] == f for r in rows)) for f in (ML, TH)])
    for f in (ML, TH):
        names = {v["venue"] for v in V if v["field"] == f}
        each = [total([v for v in V if v["field"] == f and v["venue"] == name], "papers", level) for name in names]
        each = [100 * hits / papers for papers, hits in each if papers >= 100]
        at_level(f"lowest and highest rate of a venue with 100 papers or more, {f}", f"{min(each):.1f} to {max(each):.1f}")
    for col, name in (("rank_quarter", "the ranking"), ("proof_quarter", "proof length"), ("theorem_quarter", "the number of theorems")):
        cells = [[total([s for s in S if s["field"] == f and s[col] == q], level, "papers") for q in (1, 2, 3, 4)] for f in (ML, TH)]
        for f, row in zip((ML, TH), cells):
            at_level(f"by quarter of {name}, lowest first, {f}", [f"{k:,}/{n:,}" for k, n in row])
        ratios = [(a / b) / (c / d) if c else math.inf for (a, b), (c, d) in zip(*cells)]
        at_level(f"by quarter of {name}, ML rate over theory rate, smallest of the four", f"{math.floor(10 * min(ratios)) / 10:.1f}")  # rounded down: the report says "at least"
    at_level(UNMATCHED, mantel_haenszel(lambda r: 0, level).split()[0])
    at_level(MATCHED, mantel_haenszel(
        lambda r: (r["rank_quarter"], r["proof_quarter"], r["theorem_quarter"], "A" in r["read_by"], "B" in r["read_by"]), level))
    for f in (ML, TH):
        (a, m), (b, n) = years = [total([v for v in V if v["field"] == f and v["year"] == y], level, "papers") for y in ("2025", "2026")]
        at_level(f"rate in 2025 and 2026, {f}", [f"{k}/{of_n:,} = {pct(k, of_n)}%" for k, of_n in years])
        p = (a + b) / (m + n)
        at_level(f"two-sided p-value of the difference, {f}", f"{math.erfc(abs(a / m - b / n) / math.sqrt(2 * p * (1 - p) * (1 / m + 1 / n))):.2f}")
    arxiv = [v for v in V if v["venue"] in ("STOC", "FOCS", "EC")]
    at_level("round 2, theory read as arXiv versions and as published", [pct(*total(rows, level + "_round_2", "papers_round_2")) for rows in
             (arxiv, [v for v in V if v["field"] == TH and v not in arxiv])])
    at_level("STOC 2025 and 2026", [f"{v[level]} of {v['papers']}" for v in V if v["venue"] == "STOC"])
    at_level("round 1", of([r for r in P if r["round"] == "1"], level))
    known = Counter(r["field"] for r in P if r["external_class"] == "Known")
    for f in (ML, TH):  # the papers whose authors had corrected the claim before our review
        papers, hits = total([v for v in V if v["field"] == f], "papers", level)
        at_level(f"rate with the corrected papers, {f}", pct(hits + known[f], papers))
    top = [s for s in S if s["field"] == ML and s["rank_quarter"] == 4]
    for x in ("A", "B", "AB"):
        at_level(f"ML papers of the top quarter read by {' and '.join(x)}{'' if len(x) > 1 else ' only'}", rate(*total([s for s in top if s["read_by"] == x], level, "papers")))
assert not any(REPORT.values()), f"no number for {REPORT}"
show("round 2, in Main before the external review, ML and theory", [pct(sum(r["class_before_external"] == "Main" for r in R2 if r["field"] == f),
     sum(r["field"] == f for r in R2)) for f in (ML, TH)], ["7.6", "1.5"])



def labels(what, name, kinds, report, agreement):
    """Counts of the first labeller, and how often the second one gave the same label."""
    rows = load(name)
    a, b = Counter(r["labeller_1"] for r in rows), Counter(r["labeller_2"] for r in rows)
    same, chance = sum(r["labeller_1"] == r["labeller_2"] for r in rows), sum(a[k] * b[k] for k in a) / len(rows) ** 2
    show(f"{what}: {', '.join(kinds)}", [a[k] for k in kinds], report)
    show("same label from both, of all, Cohen's kappa", f"{same} of {len(rows)}, {(same / len(rows) - chance) / (1 - chance):.2f}", agreement)


labels("the step that breaks", "kinds.tsv", ("FACT", "OBJECT", "ALGEBRA", "UNIFORM", "PARTS", "NOPROOF"), [14, 14, 11, 10, 8, 1], "52 of 58, 0.87")

section("Section 4: how far the numbers can be trusted")
for x, n, report in (("A", "2,123", "3 73 13 8 2"), ("B", "1,049", "4 78 7 8 2"), ("C", "5,788", "3 69 16 10 2"), ("D", "108", "1 74 0 19 3"), ("E", "279", "3 65 10 22 1")):
    rows = [final(r) for r in P if x in r["flagged_by"] and r["final_class"]]
    show(f"flagged by {x} with a class; per cent in Main, Secondary, Gap, Typo, Invalid", f"{len(rows):,}: " + " ".join(
        f"{100 * rows.count(k) / len(rows):.0f}" for k in ("Main", "Secondary", "Gap", "Typo", "Invalid")), f"{n}: {report}")
for who, report in (("top tier of A", [408, 27, 329]), ("direct hit by C", [56, 2, 52])):
    rows = [final(r) for r in P if r["said_to_break_main"] == who]
    show(f"{who}: papers, ended in Main, in Secondary", [len(rows), rows.count("Main"), rows.count("Secondary")], report)
show("write-ups that C graded", sum(bool(r["graded_by_c"]) for r in P), 195)
r4 = [r for r in P if r["said_to_break_main"] == "round 4"]
show("round 4: said to break the main result, after the rebuttal, after the external review, false as printed, no repair found",
     [len(r4), sum(r["class_before_external"] == "Main" for r in r4), sum(map(kept, r4)), *(sum(refuted(r, x) for r in r4) for x in LEVELS)], [24, 5, 4, 3, 0])
said = [r for r in P if r["said_to_break_main"]]
show("the three together: a main result false as printed, no repair found", [f"{sum(refuted(r, x) for r in said)} of {len(said)}" for x in LEVELS], ["51 of 488", "29 of 488"])
ends = Counter(r["final_class"] for r in said)
show("the three together: a numbered claim false as printed, invalid, never seen by the external review",
     [ends["Main"] + ends["Secondary"], ends["Invalid"], sum(not r["external_class"] for r in said)], [433, 2, 419])
checked = [r for r in P if r["recheck_statement"]]  # with the papers of the second look
show("recheck: papers with a verdict, the printed statement fails, on a new example", [len(checked), sum(r["recheck_statement"].startswith("fails") for r in checked),
     sum(r["recheck_statement"] == "fails on a new example" for r in checked)], [468, 468, 6])
show("recheck: a natural repair keeps the claim, repair keeps less but not a main result, no repair found, typo", [sum(r["recheck_class"] == "Secondary" and r["recheck_repair"] == "keeps the claim" for r in checked),
     sum(r["recheck_class"] == "Secondary" and r["recheck_repair"] != "keeps the claim" for r in checked), sum(r["recheck_class"] == "Main" for r in checked),
     sum(r["recheck_class"] == "Typo" for r in checked)], [188, 6, 273, 1])
show("recheck: the statement is not a main result, papers of the first search", sum(r["recheck_main_result"] == "no" for r in checked if kept(r)), 9)
labels("recheck: what a repair that keeps the claim changes", "repairs.tsv", ("METHOD", "CONDITION", "BOUND", "WORDING"), [71, 73, 37, 7], "182 of 188, 0.95")
show("recheck: confidence high, medium, low", [sum(r["recheck_confidence"] == x for r in checked) for x in ("high", "medium", "low")], [362, 106, 0])
for f, report in ((ML, [421, 411, 253]), (LT, [13, 13, 4]), (TH, [31, 31, 15])):
    rows = [r for r in checked if r["field"] == f and kept(r)]
    show(f"recheck, {f}: with a verdict, a main result false as printed, no repair found", [len(rows), *(sum(refuted(r, x) for r in rows) for x in LEVELS)], report)
fails, holds = sum(r["sample_statement"].startswith("fails") for r in sample), [r for r in sample if r["sample_class"] == "Main"]
show("sample: the printed statement fails", rate(fails, len(sample)), "58/60 = 96.7% (88.6 to 99.1)")
show("sample: no repair found", rate(len(holds), len(sample)), "54/60 = 90.0% (79.9 to 95.3)")
frame = [r["public_id"] for r in P if kept(r) and "E" not in r["flagged_by"]]  # the claims of E came in after the draw
show("sample: fails only on a new example; flagged by B or C", [sum(r["sample_statement"] == "fails on a new example" for r in sample), sum("B" in r["flagged_by"] or "C" in r["flagged_by"] for r in sample)], [3, 48])
show("second level by the sample's share, ML and theory (per cent)", [pct(len(holds) / len(sample) * sum(kept(r) and r["field"] == f for r in P), in_field[f][0]) for f in (ML, TH)], ["5.4", "1.2"])
show("the draw, repeated with its seed, gives the same papers", sorted(random.Random(20261221).sample(sorted(frame), 60)) == sorted(r["public_id"] for r in sample), True)
show("the list at the time of the draw", len(frame), 463)
both = Counter((r["sample_class"] == "Main", r["recheck_class"] == "Main") for r in sample if r["recheck_statement"])
show("sample and recheck: both found no repair, only the sample, only the recheck, neither", [both[k] for k in ((True, True), (True, False), (False, True), (False, False))], [38, 15, 2, 4])
known = Counter(r["field"] for r in P if r["external_class"] == "Known")
show("corrected by the authors before our review, ML, learning theory, theory", [known[f] for f in (ML, LT, TH)], [8, 0, 3])
look = [r for r in P if r["second_look"]]
reviewed = [r["second_look"] for r in look if r["public_id"]]
show("second look: sent to external review, Main, Secondary", [len(reviewed), reviewed.count("Main"), reviewed.count("Secondary")], [4, 2, 2])
for f, report in (("all", "406 (63.9%), 205 (32.3%), 2/635 = 0.3% (0.1 to 1.1)"),
                  (ML, "179 (64.2%), 107 (38.4%), 2/279 = 0.7% (0.2 to 2.6)"),
                  (TH, "213 (63.8%), 95 (28.4%), 0/334 = 0.0% (0.0 to 1.1)")):
    counts = Counter(r["second_look"] for r in look if f == "all" or r["field"] == f)
    n = sum(counts.values())
    found, false = n - counts["nothing found"], counts["Main"] + counts["Secondary"]
    show(f"second look, {f}: any finding, numbered claim false as printed, main result refuted",
         f"{found} ({pct(found, n)}%), {false} ({pct(false, n)}%), {rate(counts['Main'], n)}", report)
show("second look, learning theory", sum(r["field"] == LT for r in look), 22)
for reader, report in (("model of another provider", "185 of 240, 77%; 103, 56%"), ("run of C", "274 of 337, 81%; 163, 59%")):
    rows = [r for r in sent if r["second_reader"] == reader]
    good = [r for r in rows if kept(r)]
    show(f"second reader a {reader}: kept by the external review; no repair found, of the kept", f"{len(good)} of {len(rows)}, {len(good) / len(rows):.0%}; "
         f"{sum(refuted(r, NO_REPAIR) for r in good)}, {sum(refuted(r, NO_REPAIR) for r in good) / len(good):.0%}", report)
c = [r for r in P if "C" in r["flagged_by"]]
show("claims of C whose second reader was a run of C", f"{sum(r['second_reader'] == 'run of C' for r in c) / len(c):.0%}", "97%")

section("Section 4.5: tests with a known answer")
N = {r["field"]: r for r in load("newer_versions.tsv", "compared", "differ", "marked", "read", "false_main_result")}
show("papers compared with a newer version, with a different theorem", [f"{sum(r[k] for r in N.values()):,}" for k in ("compared", "differ")], ["1,312", "765"])
for column, report in (("compared", [1004, 41, 267]), ("marked", [96, 10, 56]), ("read", [58, 10, 56]), ("false_main_result", [40, 7, 30])):
    show(f"{column}: ML, learning theory, theory", [N[f][column] for f in (ML, LT, TH)], report)
share = {f: r["false_main_result"] / r["read"] * r["marked"] / r["compared"] for f, r in N.items()}
show("share of the compared papers (per cent)", [f"{100 * share[ML]:.1f}", f"{100 * share[LT]:.0f}", f"{100 * share[TH]:.1f}"], ["6.6", "17", "11.2"])
papers_in = {f: total([v for v in V if v["field"] == f], "papers", PRINTED) for f in (ML, LT, TH)}
show("compared papers of all, ML and theory", [f"{N[f]['compared'] / papers_in[f][0]:.0%}" for f in (ML, TH)], ["14%", "10%"])
corrected = load("corrected.tsv")
show("false main results that the authors corrected, known to us before", [len(corrected), sum(r["known"] == "yes" for r in corrected)], [77, 4])
new = {f: [r for r in corrected if r["known"] == "no" and r["field"] == f] for f in (ML, LT, TH)}
hits = {f: sum(r["reported"] in ("yes", "another false statement that they corrected") for r in rows) for f, rows in new.items()}
show("not known before; the search had reported the same error", [f"{hits[f]} of {len(rows)} ({hits[f] / len(rows):.0%})" for f, rows in new.items()], ["20 of 38 (53%)", "6 of 7 (86%)", "3 of 28 (11%)"])
show("95% intervals, ML and theory", ["{:.0%} to {:.0%}".format(*wilson(hits[f], len(new[f]))) for f in (ML, TH)], ["37% to 68%", "4% to 27%"])
show("p-value of the difference, ML and theory (Fisher)", fisher(hits[ML], len(new[ML]) - hits[ML], hits[TH], len(new[TH]) - hits[TH], 3), "0.001")
alone = {f: [r["reported"] in ("yes", "another false statement that they corrected") for r in new[f] if r["read_by_c_alone"] == "yes"] for f in (ML, TH)}
show("the same for papers read by C alone", [f"{sum(alone[f])} of {len(alone[f])}" for f in (ML, TH)] + [fisher(*(x for f in (ML, TH) for x in (sum(alone[f]), len(alone[f]) - sum(alone[f]))))], ["7 of 18", "2 of 25", "0.02"])
for column in ("in_main_before_external", "false_as_printed"):
    show(f"{column}: ML, learning theory, theory", [sum(r[column] == "yes" for r in new[f]) for f in (ML, LT, TH)], [1, 0, 0])
seen = [r for rows in new.values() for r in rows if r["reported"] in ("yes", "another false statement that they corrected")]
lighter = [r for r in seen if r["false_as_printed"] == "no"]
show("reported, then counted for this error, for another one, in Secondary, Gap, Typo", [len(seen), *(sum(r["false_as_printed"] == x for r in seen) for x in ("yes", "for another error")),
     *(sum(r["class"] == x for r in lighter) for x in ("Secondary", "Gap", "Typo"))], [29, 1, 1, 23, 3, 1])
same = [r for r in lighter if r["class"] == "Secondary" and r["reported"] == "yes"]
show("in Secondary for the very statement that the second agent examined; the best repair gives up part of the claim", [len(same), sum(r["repair"] != "keeps the claim" for r in same)], [20, 13])
missing = {f: sum(r["false_as_printed"] == "no" for r in corrected if r["field"] == f) / N[f]["read"] * N[f]["marked"] for f in N}
show("first level with these errors (per cent)", [pct(papers_in[f][1] + missing[f], papers_in[f][0]) for f in (ML, LT, TH)], ["6.8", "5.0", "2.3"])


def limit(k, n):
    """Exact one-sided 95% limit for a rate, k cases out of n."""
    low, high = k / n, 1.0
    for _ in range(60):
        mid = (low + high) / 2
        low, high = (mid, high) if sum(math.comb(n, i) * mid ** i * (1 - mid) ** (n - i) for i in range(k + 1)) > 0.05 else (low, mid)
    return f"{100 * high:.1f}"


T = defaultdict(list)
for r in load("tests.tsv"):
    T[r["test"]].append(r)
wrong = T["wrong refutation"]
show("wrong refutations, for ML papers, for theory papers", [len(wrong), *(sum(r["field"] == f for r in wrong) for f in (ML, TH))], [33, 19, 14])
show("kinds of mistakes", [sum(r["mistake"] == x for r in wrong) for x in ("assumption or convention", "misread symbol", "wrong step")], [17, 11, 5])
decided = [r for r in wrong if r["class"] != "Undecided"]
accepted = sum(r["statement"].startswith("fails") for r in decided)
show("rejected, accepted, no verdict, limit for the accepted ones (per cent)", [len(decided) - accepted, accepted, len(wrong) - len(decided), limit(accepted, len(decided))], [31, 0, 2, "9.2"])
again = Counter((r["first_class"], r["class"], r["statement"]) for r in T["listed entry"])
show("listed entries checked again: Main twice, Secondary twice, Secondary and then Main", [again[(*x, "fails")] for x in (("Main", "Main"), ("Secondary", "Secondary"), ("Secondary", "Main"))], [12, 6, 2])
show("wrong claims of the search agents, rejected", [len(T["wrong claim"]), sum(r["class"] == "Invalid" for r in T["wrong claim"])], [8, 8])
population = {(ML, "second reader"): sum(r["field"] == ML for r in spared) + 17,  # 17 of the 19 papers of round 4 in `spared`, which have no field here
              (ML, "external review"): sum(r["field"] == ML for r in moved), (TH, "either"): sum(r["field"] == TH for r in spared + moved)}
show("once said to break a main result, now in Secondary: ML by the readers, ML by the external review, theory", list(population.values()), [363, 65, 56])
drawn = {k: [r for r in T["taken out of Main"] if (r["field"], r["taken_out_by"]) == k and r["class"] != "Undecided"] for k in population}
show("in the sample, with a verdict", [len(rows) for rows in drawn.values()], [30, 10, 27])
AT = {PRINTED: lambda r: r["class"] in ("Main", "Secondary") and r["main_result"] == "yes", NO_REPAIR: lambda r: r["class"] == "Main"}
for level, report, rates, ratio in ((PRINTED, [23, 6, 20], ["10.3", "2.8"], "3.7"), (NO_REPAIR, [3, 2, 5], ["4.3", "1.0"], None)):
    show(level, [sum(map(AT[level], rows)) for rows in drawn.values()], report)
    new_rate = {}
    for f in (ML, TH):
        papers, hits = total([v for v in V if v["field"] == f], "papers", level)
        new_rate[f] = (hits + sum(n * sum(map(AT[level], drawn[k])) / len(drawn[k]) for k, n in population.items() if k[0] == f)) / papers
    show(f"{level}, with these shares, ML and theory (per cent)", [f"{100 * x:.1f}" for x in new_rate.values()], rates)
    if ratio:
        show("ratio between the fields", f"{new_rate[ML] / new_rate[TH]:.1f}", ratio)
drawn = [r for rows in drawn.values() for r in rows]
show("false as printed, a slip, not a main result, refutation wrong", [sum(map(AT[PRINTED], drawn)), *(sum(r["class"] == x and not AT[PRINTED](r) for r in drawn) for x in ("Typo", "Secondary", "Invalid"))], [49, 11, 6, 1])
show("of those false as printed, a repair keeps the claim, none found, in doubt", [sum(r["repair"] == "keeps the claim" for r in drawn if AT[PRINTED](r)), sum(map(AT[NO_REPAIR], drawn)),
     sum(r["class"] == "Secondary" and r["repair"] != "keeps the claim" for r in drawn if AT[PRINTED](r))], [38, 10, 1])

section("Section 8: data and code")
main = [r for r in P if kept(r) or r["second_look"] == "Main"]  # all that the external review kept in Main
show("public list: no repair found, repairable, no verdict in the recheck, smaller errors", [sum(r["recheck_class"] == "Main" for r in main),
     sum(r["recheck_class"] not in ("Main", "", "Undecided") for r in main), sum(r["recheck_class"] in ("", "Undecided") for r in main),
     sum(bool(r["public_id"]) for r in P) - len(main)], [273, 195, 6, 95])
show("all of them are on the public list", all(r["public_id"] for r in main), True)

print("\n" + (f"{len(differ)} numbers differ from the report: {differ}" if differ else "All numbers agree with the report."))
sys.exit(bool(differ))
