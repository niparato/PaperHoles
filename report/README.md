# Data behind "How often do published theorems break?"

These files hold the counts of the report without the names of papers that are not on its public list.

- `python tables.py` recomputes the numbers of the report from the tables, prints them, and says where one differs.
- `python example_checks.py` recomputes the worked examples of the report.

Both need Python 3.10 or later and no packages.

- `instructions.md` holds the instructions of the agents that decided the counts.
- `controls.md` holds the protocol of the tests with a known answer (Section 4.5 of the report), with the changes made on the way, and the instructions of the agents that prepared them.

| file | rows | one row is |
|---|---:|---|
| `papers.tsv` | 10,956 | one paper, with its class at each stage |
| `strata.tsv` | 353 | the papers of round 2 with the same field, place in the ranking, size and readers |
| `venues.tsv` | 100 | one venue in one year |
| `kinds.tsv` | 58 | one paper of the random sample whose printed statement fails, with the step that breaks |
| `repairs.tsv` | 188 | one paper with a repair that keeps the claim, with the kind of repair |
| `newer_versions.tsv` | 3 | one field, with the number of papers that we compared with a newer arXiv version |
| `corrected.tsv` | 77 | one paper whose authors corrected a false main result |
| `tests.tsv` | 130 | one run of the recheck in the tests with a known answer |

The agents A to E, the rounds and the classes are those of the report.

## papers.tsv

The papers, the search and the external review are those of 22 December 2026. The columns that start with `recheck_` hold the recheck of 24 and 25 December, `second_look` the second look of 24 December.

| column | meaning |
|---|---|
| `public_id` | the number of the paper in the public list, https://github.com/niparato/PaperHoles; empty for all other papers |
| `round` | 1 to 4 |
| `field` | field of the venue; empty for the papers of round 4 that are not on the public list |
| `read_by` | agents that read the paper; for C only if it recorded a result |
| `flagged_by` | agents that claimed a false result or a false step, with or without reservations. One paper without a flag was reviewed all the same and has the class Invalid; the report counts it under "Other" |
| `said_to_break_main` | where an agent's own grading said that the main result is false: the top tier of A, a direct hit by C, or a claim about a main result in round 4 |
| `graded_by_c` | C graded its own write-up of this paper |
| `second_reader` | who judged the claim after the agent that made it. For the ten papers of the test of 16 December that first questioned the class Main, this is the model that judged them again; before that a run of C had |
| `judged_again` | the paper stood in Main when the rule for that class was sharpened on 16 December 2026, and what the second judgement said |
| `class_before_external` | class before the external review, after the cross-examination |
| `external_class`, `external_confidence` | class and confidence of the external review |
| `sample_statement`, `sample_class`, `sample_repair` | the check of 60 random entries on 21 December: whether the printed statement fails, the class, and whether a repair keeps what the paper promises |
| `recheck_class` | class after the recheck. `Undecided`: the agent reached no verdict. Empty: the paper was not rechecked |
| `recheck_statement` | the printed statement fails on our example or on a new one |
| `recheck_main_result` | whether the statement is a main result: the abstract or introduction presents it as a contribution, or such a contribution directly relies on it |
| `recheck_repair` | whether the best repair that the agent found keeps what the paper announces |
| `recheck_confidence` | confidence of the recheck in its class |
| `final_class` | class after all reviews, the recheck included and the second look left out. Empty: nothing was found in the first search, or the claim was not reviewed. Six papers have the class Main from the external review but no verdict in the recheck; the report counts them as not refuted |
| `second_look` | result of the second look at 635 papers: `nothing found`, `Typo`, `Gap`, `Secondary` or `Main`. Empty for all other papers |

The rates start from the 472 papers with `external_class` Main. A main result counts as *false as printed* if `recheck_class` is Main, or if it is Secondary and `recheck_main_result` is `yes`. *No repair found* means that `recheck_class` is Main: the statement fails and the agent found no natural repair that keeps what the paper announces.

For one paper (PH2_8345) the agent of the recheck called the statement a main result and still chose the class Secondary, because the paper mentions it only as an aside. We entered `no` for it.

The rates leave out the second look, because it covered only papers where C, the sole reader, had found nothing. The model behind agent E put four papers in Main. For these four, `second_look` gives the verdict of the external review after cross-examination. The external review kept two of them in Main, and these two also went through the recheck. The lighter findings had no second reader.

The public list has the 474 papers that the external review kept in Main, 472 from the first search and two from the second look. For 273 of them no natural repair was found. In 195 the statement is false as printed, but a repair keeps the claim, the statement is not a main result, or the error is a slip. Six have no verdict in the recheck. A further 95 papers have a smaller error, two of them from the second look. All these papers have a `public_id`.

The 60 papers of the sample were drawn from the 463 papers that were on the list on 21 December 2026. In this table these are the rows with `external_class` Main and no E in `flagged_by`. With their numbers in `ids`, `sorted(random.Random(20261221).sample(sorted(ids), 60))` in Python gives the same 60 papers; `tables.py` repeats the draw.

## The other tables

- `strata.tsv`: `rank_quarter`, `proof_quarter` and `theorem_quarter` run from 1 (lowest score, shortest proofs, fewest theorems) to 4. The quarters were cut over all papers of round 2, all three fields together. Quarters 2, 3 and 4 start at 6, 13 and 26 thousand characters of proof and at 3, 7 and 16 theorems; many papers tie, so these quarters are not of equal size. `papers`, `false_as_printed` and `no_repair_found` are counts.
- `venues.tsv`: the same counts over all rounds, and in the columns that end in `_round_2` over round 2 alone.
- `kinds.tsv`: the step of the proof that breaks, as labelled by two agents that worked separately. FACT: a known inequality or fact is used in the wrong form or direction, or outside its hypotheses. OBJECT: the object in the proof is not the one the claim needs. ALGEBRA: a dropped term, a wrong sign, exponent or derivative. UNIFORM: dependent treated as independent, or "for each" as "for all at once". PARTS: parts are checked separately and then combined. NOPROOF: the text has no proof.
- `repairs.tsv`: what the repair changes, also from two agents that worked separately. METHOD: something that the paper builds or defines, such as a step of the algorithm, an estimator or a construction. CONDITION: an assumption is added or made stronger, a case is excluded, or a free parameter is chosen in another range. BOUND: a constant, an exponent, a logarithm or an additional term in the statement. WORDING: only the claim is said differently, for example with uniform convergence on compact subsets instead of the whole set. If a repair changes several things, the first of these labels counts.
- `newer_versions.tsv`: papers `compared` with a newer arXiv version; those with a change in a numbered theorem, corollary or proposition, or with a comment about a correction (`differ`); those in which a first agent saw a change whose reason could be an error (`marked`); those of the marked papers that a second agent read (`read`, in ML a random sample); and those in which it found a main result of the older version false as printed (`false_main_result`).
- `corrected.tsv`: the 77 papers of that last column. `read_by_c_alone`: no agent but C read the paper. `known`: the external review had already taken the paper off the list because of the correction. `repair`: what the second agent said about the best repair. `reported`: whether our search had reported the same error. The report counts `yes` and `another false statement that they corrected`, but not `a smaller error that they corrected`. `class` is the `final_class` of `papers.tsv`. The last three columns say whether the paper was in Main before the external review, and whether it counts as false as printed and as no repair found: `yes`, `no`, or `for another error`.
- `tests.tsv`: the recheck with a known answer. In the column `test`, `wrong refutation` is a refutation with a hidden mistake, written for a statement with a machine-checked proof, and `mistake` is its kind. `wrong claim` is a claim of our search agents that is really wrong. `listed entry` is an entry of the public list that was checked a second time, with its first class in `first_class`. `taken out of Main` is a paper in which a main result was once said to be false and which a reader or the external review put in Secondary (`taken_out_by`; `either` for theory, where both were sampled together). The last five columns are the verdict, as in `papers.tsv`.

## What is left out

A row without a public number stands for a paper in which nothing was found, or in which an AI agent found a flaw, or thought so. No person has confirmed these flaws and we do not publish the details, so the papers are not named here. (The report cites two papers of class Known, because their authors have published the corrections.) Their venue, year and size are left out for the same reason: together they would often point to one paper. The two tables that contain venues or sizes give only the number of papers and of main results that fail, and the papers with such a result are public. The papers of `corrected.tsv` and the unlisted ones of `tests.tsv` are not named either.

Some figures of the report cannot be recomputed from these tables: the medians of proof length, places in the ranking, the size of the second-look queue and the reasons for exclusions, the papers that are in two rounds, the papers whose cross-examination is unfinished, the papers that name large language models near the start, the comparisons with other projects, the comparison of the eleven papers of class Known with their later versions, the 40 findings of agent C that another model examined, the 35 claims that were settled before the test with wrong claims, the 48 papers of the sample in `tests.tsv` that an agent had graded as a refuted main result, the intervals of rates that are scaled up from a sample and the ratios that combine two tests (these come from random draws), the counts about the public explanations, and the counts of the answers to open questions.

The tables were made by AI agents, like the report. No human expert has checked the classes.

## License

MIT, as for the public list.
