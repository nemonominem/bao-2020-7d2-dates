# Scoring rubric — 7D2 dating hypotheses

Version 1, 18 Dec 2026. Fixed before any hypothesis was written, so that scoring is not fitted to the answers.

## The anchors

Every hypothesis is scored on how it accounts for these five, and only these five. They are the datable facts a hypothesis has to live with.

| id | anchor | evidence |
|---|---|---|
| A1 | Hybridoma-derived 7D2 data were public on 11 February 2020. | E01 |
| A2 | The manuscript is stated to have reached Nature on 2 February 2020. | E03 (grade C, rests on Relman's footnote 2) |
| A3 | Sino Biological states its first recombinant spike shipped 22 January 2020. | E07 (grade C, company claim) |
| A4 | A hybridoma run takes about 42–45 days from antigen in hand to screened supernatant. | E08, E09 |
| A5 | 7D2 has no published epitope or cross-reactivity data and was never distributed. | E12 (check incomplete) |

A hypothesis that explains A1 and A4 but ignores A3 is not a better hypothesis than one that explains all three. It is an incomplete one.

## Dimensions

**1. Explanatory coverage — 0 to 5.**
One point per anchor accounted for without special pleading. "Special pleading" means an unevidenced step invented solely to absorb that anchor. Saying "the schedule was compressed" with no protocol named is special pleading; naming RIMMS and citing a paper that benchmarks it is not.

**2. Evidential support — 0 to 5.**
Graded on the evidence that *positively* supports the hypothesis, not on the evidence it merely survives.
- 5: two or more independent grade-A items point to it.
- 4: one grade-A item.
- 3: two or more independent grade-B items.
- 2: one grade-B item.
- 1: grade-C only.
- 0: no cited evidence; derived purely from the arithmetic.

**3. Parsimony — 0 to 3.**
Count the additional actors, events or concealments the hypothesis must posit beyond what the evidence already establishes.
- 3: none.
- 2: one.
- 1: two or three.
- 0: four or more, or a coordinated concealment across institutions with no named mechanism.

**4. Falsifiability — 0 to 3.**
- 3: names a specific document or datum that exists and could be obtained, and states which way the hypothesis falls on each outcome.
- 2: names a specific document whose existence is uncertain.
- 1: names only a class of evidence.
- 0: no stated falsifier, or framed so that any outcome fits.

**5. Survival — 0 to 5. Awarded by the prover thread only.**
Explorers must leave this null. The prover takes each hypothesis's own falsifier plus any better one it can devise, goes and looks, and scores:
- 5: the falsifier was sought and the hypothesis survived on evidence found.
- 3: the falsifier could not be obtained; the hypothesis is untested either way.
- 1: contrary evidence found but not decisive.
- 0: falsified.

Maximum 21.

## Penalties

Applied by the judge, subtracted from the total.

- **−2** for using A2 as a hard anchor without stating that it depends on Relman's own assumption (footnote 2) that the 11 February preprint and the 2 February submission are the same manuscript.
- **−2** for treating E08, a 2026 email, as a contemporaneous laboratory record.
- **−2** for any anchor declared "explained" with no source at all.
- **−3** for a hypothesis that cannot be distinguished by any available evidence from another hypothesis in the archive, where the author has not said so.
- **−3** for importing parked speculative material as evidence about 7D2: the unsourced October 2019 WIV passage, or anything else under `project-files:speculative/`. These were evidence items E14, E15 and E16 in pack versions 1 and 2 and were removed on 19 December 2026 (NZ); a hypothesis written against those versions is not penalised for having cited them, only for leaning on them.

## Rules of the competition

1. The three reporting threads do not see each other's archives until all three have written.
2. Explorers derive their own hypothesis set from `evidence.json`. They are not given a list to rank, and they are not given this thread's reading.
3. No hypothesis enters the ranking without a `falsifier` field. A hypothesis with no falsifier is a position, not a hypothesis.
4. A hypothesis may be marked `supersedes` another. The superseded one stays in the archive with its score. Nothing is deleted; the archive is the record of what was tried.
5. The judge scores from `hypotheses/*.json` with the `author` field withheld.
6. Prose goes in the `reasoning` field. Anything not in the archive is not scored, however well argued.
