# A paper and its own dates (Bao et al. 2020)

Data, code and page for one question. The monoclonal antibody 7D2 is used in Bao et al.,
"The pathogenicity of SARS-CoV-2 in hACE2 transgenic mice", *Nature* 583:830 (2020),
[10.1038/s41586-020-2312-y](https://doi.org/10.1038/s41586-020-2312-y). Its first preprint
is [bioRxiv 2020.02.07.939389](https://doi.org/10.1101/2020.02.07.939389). Working back
from those documents, does the antibody require the SARS-CoV-2 spike sequence to have been
in hand earlier than the official timeline allows?

David Relman argued that it does, in the
[Bulletin of the Atomic Scientists](https://thebulletin.org/2026/12/overlooked-clues-in-a-2020-chinese-study-suggest-the-covid-virus-was-discovered-earlier-than-said/)
on 18 December 2026. The page tests that timing claim against the published record and
scores competing explanations. Its finding, in its own words: "The 7D2 antibody does not
force a sequence before 27 December."

The percentages on the page are conditional on assumed task durations. They are not
probabilities for the date on which anyone held a sequence.

## Read the page

- **Double-click `board_standalone.html`.** The data is inside the file.
- Or serve the folder and open <http://localhost:8000>:

      python3 -m http.server 8000

  `index.html` loads its data with `fetch()`, which browsers refuse on a page opened
  straight from disk. That is why the standalone file exists.

Both request web fonts from Google Fonts. Offline they fall back to system fonts.

## Rebuild it

Python 3.10 to 3.13 (what numpy 2.1.3 supports). Verified with Python 3.13.5 and numpy 2.1.3.

    python3 -m venv .venv && . .venv/bin/activate
    pip install -r requirements.txt

    python3 -I montecarlo.py --check   # recompute the model, compare, write nothing (about 40 s)
    python3 -I montecarlo.py           # write feasibility.json
    python3 -I build.py                # write ranked.json
    python3 -I bundle.py               # write board_standalone.html

    evidence.json, hypotheses/, questions.json,
    bands.json, archive_notes.json ──> build.py ──────> ranked.json ──────┐
    constants in montecarlo.py ──────> montecarlo.py ─> feasibility.json ─┼─> index.html
                                                                          └─> bundle.py ─> board_standalone.html

The random seed is fixed, so a rerun gives the same numbers. Only the `built` and
`generated` timestamps change.

## Files

| file | what it is |
|---|---|
| `index.html` | the page. Computes and draws from the two generated files |
| `board_standalone.html` | generated: the same page with its data embedded |
| `ranked.json` | generated: evidence, questions and ranked hypotheses |
| `feasibility.json` | generated: the duration model's results |
| `build.py`, `montecarlo.py`, `bundle.py` | the code that generates them |
| `evidence.json` | the evidence pack: 33 graded items, each with its source |
| `hypotheses/*.json` | the archive: 22 hypotheses as filed, with their scores |
| `rubric.md` | the scoring rubric, fixed before any hypothesis was written |
| `hypothesis.schema.json` | what an archive file must contain |
| `questions.json`, `bands.json`, `archive_notes.json` | open questions, the judge's grouping, later corrections |
| `DATA.md` | data dictionary: every field, and where each input came from |

## Which code produces which figure

Functions are in `index.html` unless another file is named.

| on the page | drawn by | numbers from |
|---|---|---|
| **Finding tab** | | |
| Verdict percentages | `renderFinding`, `activeProb` | `feasibility.json` `cdf`, from `montecarlo.py` |
| Table "Which starts reach the deadline" | `renderChoices`, `poolAt` | percentages: `cdf` and `bought.cdf`. Margins: arithmetic on the days typed in the function |
| Figure and table "Does this setting finish by the deadline?" | `renderQuestionFigure`, `deterministicRows` | arithmetic on the control settings. Nothing sampled |
| Figure "The workings" | `renderWorkingsFigure` | durations typed in the function, sources named in the caption. Follows no control |
| Figure "Sensitivity" (the curve) | `renderCurveSvg`, `bandSpanKeys` | `cdf`, or `bought.cdf` on the protein clock |
| Tiles under the curve, "Crossing under a half" | `renderFinding`, `activeProb`, `evenBetDate` | same |
| "Who held a sequence, and when" | `renderFinding` | text typed in the page, each line citing an item of `evidence.json` |
| **Open questions tab** | `renderQuestions` | `questions.json` |
| **Hypothesis archive tab** | `renderArchive` | `hypotheses/*.json`, totalled and ranked by `total` and `main` in `build.py` |
| **Sources & method tab** | `renderSources` | `evidence.json`, and `STAGES` in `montecarlo.py` |

## The model

Four stages run in series: make the antigen, immunise and fuse, screen, write up. Where the
protein is taken as already in hand, the first is left out. Each stage has a fastest value
`lo`, treated as a hard floor, and a slow end `hi`. With `w = hi - lo` and `q` uniform on
(0, 1), its duration is `lo + G(q)`:

| family | `G(q)` | settings |
|---|---|---|
| Weibull | `w · (−ln(1−q) / ln 10)^(1/k)` | k = 1.2, 1.5, 2, 2.5, 3, 4 |
| lognormal | `w · exp(σ · (z(q) − z(0.9)))` | σ = 0.2, 0.3, 0.45, 0.6, 0.8 |
| Beta(3,3) | `w · B(q)`, B its quantile function | none |
| uniform | `w · q` | none |

In the first two, `hi` is the 90th percentile, so a stage can overrun it. The stages share
one factor: `z_i = √ρ·u + √(1−ρ)·e_i` with `u`, `e_i` standard normal, and `q_i = Φ(z_i)`,
for ρ from 0 to 1 in tenths. That gives 143 configurations of 400,000 draws each. The
page's lead figure is the plain mean over the eleven Weibull and lognormal settings at ρ = 0.5.

**Assumptions to argue with**

- The antigen range (7 to 12 days) and the write-up range (1 to 5 days) are the author's own
  estimates. The other two come from published protocols (`E19`, `E22`, `E26`).
- No source fixes the family, its parameter, ρ, or the equal weights of the average. The
  parameter matters most: at ρ = 0.5, taking the Weibull k from 1.2 to 4 moves the
  11 January start from 15.8% to 0.01% against 7 February. The page lets a reader change each.
- Sampling error is at most 0.08 percentage points (one standard error), small beside the
  spread between assumptions.
- The infected-animal experiment is a separate clock and is not modelled.

The full reasoning is in the header of `montecarlo.py`.

## How the archive was made

Three analysis threads, run with Claude, filed hypotheses under a rule that none saw
another's archive until all had written. Two proposed. The third, the prover, filed its own
and then attacked them all. It had worked on the question before, so it was not starting
fresh as the other two were. A fourth scored all 22 against the rubric with the authors withheld.
Entries are kept as filed, including those that failed. Later corrections are in
`archive_notes.json` and appear beside the entry, never in it.

## What this copy leaves out

- The evidence pack's internal change log.
- Two notes in `hypotheses/explorer-chinese.json` under `sources_added`, each a record of a
  language-model search. They are marked "Withheld" in place, so that references by position
  still hold.
- The judge's prose reasoning, which `bands.json` names as its source.

None of these is read by the page, and no published number depends on them.

## Licence and citation

Code is under the MIT License; text, figures and data are under CC BY 4.0. Quoted passages
remain their owners'. See `LICENSE`. To cite: Gilles Demaneuf, "A paper and its
own dates (Bao et al. 2020)", 2026, with the commit you used.
