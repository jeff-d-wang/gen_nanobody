# Poster content

What to put on the conference poster, written for a general scientific audience.
Every number here comes from `report/main.tex`. Figures are in `results/poster/`,
regenerate with `python3 src/evaluate/make_poster_figures.py`.

## The one sentence

Everything on the poster supports this:

> Telling the design software which part of the target to aim at makes the designs
> land closer to that spot (0.140 to 0.203, 21 targets, p = 0.034, judged by a model
> that took no part in making them). The confidence scores never noticed the
> difference. The designs fold the way they were drawn and bind in the wrong place.

Put it under the title in large type.

## Layout, A0 landscape, four columns

| Column | Blocks |
|---|---|
| 1 | What we set out to do, the pipeline, the test set |
| 2 | Main result: does aiming help, and does it survive an outside check |
| 3 | Can confidence pick the good ones, and what goes wrong |
| 4 | Two side studies, what we left undone, conclusion |

Columns 2 and 3 are both the main experiment. That is the right balance: it is the
only part of the project with a controlled comparison and an independent check.

## Column 1

### What we were trying to do

Nanobodies are small antibody fragments from camels and llamas. They are easy to
produce and small enough to reach places a full antibody cannot, which makes them
attractive for diagnostics and therapeutics.

We wanted to design new ones from scratch against a chosen patch on a target protein.
Two sentences of setup, no more:

> Software can now propose a protein shape that fits a target, and separately propose
> an amino acid sequence that should fold into that shape. Neither step guarantees the
> other. We built the full chain and asked a simple question: when we check the result
> with a model that had nothing to do with making it, does the design still reach the
> patch we aimed at?

### The pipeline

Redraw the flow as five boxes:

1. Target structure plus a chosen patch (the epitope) and four highlighted residues on it (the hotspots)
2. RFantibody: generate loop shapes and a binding pose
3. ProteinMPNN: write sequences for those loops
4. Re-prediction inside the pipeline
5. Boltz: fold the sequence on its own and measure what it touches

Two things must be visible in the drawing.

Mark the Boltz box clearly. It never saw a designed shape, a pose, or any prediction
from inside the pipeline. It only ever received sequences. That is what makes it an
honest check rather than the pipeline grading its own work.

Grey out two boxes that were planned and never ran: energy scoring of the interfaces,
and the ranked shortlist at the end. Label them "planned, not run". A reviewer who sees
them greyed out will trust the rest more than one who finds out later.

### The test set

- 21 targets, each a known nanobody bound to a known protein, all deposited after the
  models' training data was collected
- One structure per family, so no family is represented twice
- The binding patch is the set of target residues within 5 Å of the real nanobody,
  21 residues on average, ranging from 11 to 35

Use panel C of `results/midterm_figures/Figure1_benchmark.pdf`. It shows that in real
complexes the three loops do nearly all the binding (0.373, 0.504 and 0.540 of their
residues touch the target) and the rigid scaffold does almost none (0.048). That is why
we redesign only the loops. Panels A and B can go.

## Column 2, the main result

### Does aiming help

Figure: `results/poster/poster_fig1_hotspot_paired.pdf`

One line per target, each connecting what that target achieved without hotspots to what
it achieved with them. Averages 0.140 and 0.203, p = 0.034 from a paired test.

Suggested caption:

> Each line is one target. "Share of the intended site contacted" is the fraction of the
> real binding patch that the design actually touches once an independent model folds it.
> Real nanobodies score 0.503 under the same model, so the aimed designs reach about two
> fifths of what the scorer manages on a complex that genuinely works.

### Does the benefit survive an outside check

Figure: `results/poster/poster_fig2_where_the_signal_survives.pdf`

Three pairs of bars. The benefit is large in the shape the generator drew (0.190 against
0.058), invisible when a model inside the pipeline re-checks it (0.539 against 0.594),
and present again under the held-out model (0.203 against 0.140).

Say plainly why the middle pair is shaded out: that model is part of the pipeline, so it
is not independent evidence either way.

If you narrow the question to just the four highlighted residues rather than the whole
patch, aiming still wins on the generated shape, 0.268 against 0.071, and the difference
under the independent model is not clear, 0.232 against 0.155.

### How good is the referee

This belongs here rather than in a footnote. We folded all 21 real complexes with the
same independent model. It reproduced the known interface on 8 of them. On that smaller,
more trustworthy set the result points the same way, 0.183 against 0.125, though with
less certainty (p = 0.063).

That is itself worth saying out loud:

> Current structure predictors reproduce a known nanobody interface about a third of the
> time in our hands. Anyone scoring designs this way should check their referee first.

## Column 3, can confidence pick the good ones

### The short answer

Figure: `results/poster/poster_fig4_confidence_is_not_placement.pdf`

Prediction software reports confidence scores, and it is tempting to use them to pick
which designs to make in the lab. Across targets, confidence does line up with hitting
the intended site (0.37, 0.32 and 0.27 for the three scores). Within a single target,
where the choice actually gets made, it does not (-0.05, 0.09 and 0.05, all intervals
straddling zero).

Plain version for the poster:

> Confidence tells you which targets are easy. It does not tell you which of your designs
> for one target is the good one, and that is the question you need answered.

Back it with the count: 28 of the 84 designs look confident while touching little or none
of the intended patch. 19 of those touch none of it at all.

Aiming also leaves confidence untouched. No confidence score separates the two conditions
on any set of structures.

### What goes wrong

Figure: `results/poster/poster_fig5_what_goes_wrong.pdf`

Then the geometry, which explains the whole picture in two numbers:

| What we measured | Result |
|---|---|
| Does the rigid scaffold come out as drawn | Yes, 0.41 and 0.42 Å off |
| Do the designed loops come out as drawn | Mostly, 1.59 and 1.43 Å off |
| Does the nanobody sit where it was designed to sit | No, 38.0 and 46.3 Å off |

One sentence covers it:

> The sequences encode the fold we designed. They do not encode the position we designed.

Two of the 84 avoid every problem on this list. Say in the same breath that they passed a
check we wrote after the fact, not a standard we set in advance, so neither is a success
in the sense we originally defined.

## Column 4

### Side study one, telling binders from non-binders

We used a public dataset of roughly 574,000 lab-measured nanobody and antigen pairs,
split so that similar sequences never appear on both sides of the split.

A sequence-only model reached an AUROC of 0.709, which sounds respectable, and an average
precision of 0.00875 against a background rate of 0.00355, which does not. None of its top
100 picks was a real binder. The headline is the gap between those two numbers, and it is
worth one line on the poster:

> A score can look good on a summary statistic and still put nothing useful at the top of
> the list, which is the only part of the list anyone screens.

We intended to add structural scores to this comparison and stopped: a small pilot produced
geometry we did not trust. The structural version of this question is unanswered.

### Side study two, ranking by strength

Using 407 published nanobody and antigen structures with measured binding strengths, we
asked whether simple shape measurements of the interface rank the stronger binder above
the weaker one.

Figure: `results/poster/poster_fig3_affinity_agreement.pdf`

Of five measurements, one beats chance: the number of nanobody residues touching the
antigen, correct on 0.690 of 49 comparisons. Counting the same interface from the antigen
side instead does worse than chance at 0.455. The difference between the two, compared
within each group, is 0.235 with an interval of [0.077, 0.410].

Keep it honest in the same block: these are database labels we did not check against the
original papers, and 49 comparisons is a small basis. It points at where to look next
rather than settling anything.

### What we did not do

Give this its own box. It reads as rigor, not weakness.

- We never set pass or fail thresholds on a development set, so no design was ever
  classified as a computational success, and we report no pass rates
- We computed no interface energy scores anywhere, so the planned comparison of scoring
  methods was never completed on any part of the project
- We produced no ranked shortlist, because it needed those thresholds
- We wrote one sequence per generated shape and never varied that, so we cannot say
  whether the budget is better spent on more shapes or more sequences each
- Reported cost is wall clock time, not GPU hours

### Conclusion

> Aiming the generator at a chosen patch measurably improves where its designs land, and
> an independent model agrees. Confidence scores do not improve with it and cannot tell
> you which design reached its target. The designs reproduce the fold we drew and not the
> position we drew it in, which is where the next round of work has to go.
>
> None of these sequences has been tested in a laboratory. Nothing here shows that any of
> them binds anything.

Two next steps, no more: set pass or fail thresholds on a development set so designs can
actually be ranked, and check the measured binding strengths behind the ranking study
against their original publications.

## Things to keep off the poster

Do not write "binders", "hits", "successes", "validated", or "candidates against target X"
for anything generated here. Everything measured is contact with an intended patch in a
predicted structure, which is not binding.

Do not quote "2 of 84 passed" without the qualifier in the same sentence. It is the most
quotable number on the poster and the easiest to misread.

Do not call the contact numbers a success rate. There is no threshold behind them.

Do not describe the independent model's agreement as validation. It agrees with the
direction of one comparison on 21 targets.

## Figure files

| File | Goes in | Shows |
|---|---|---|
| `results/poster/poster_fig1_hotspot_paired.pdf` | Column 2 | Per-target paired result, 0.140 to 0.203 |
| `results/poster/poster_fig2_where_the_signal_survives.pdf` | Column 2 | Where the benefit appears and where it does not |
| `results/poster/poster_fig3_affinity_agreement.pdf` | Column 4 | Which shape measure ranks binding strength |
| `results/poster/poster_fig4_confidence_is_not_placement.pdf` | Column 3 | Confidence across targets against within one |
| `results/poster/poster_fig5_what_goes_wrong.pdf` | Column 3 | Failure counts across the 84 designs |
| `results/midterm_figures/Figure1_benchmark.pdf` | Column 1 | Panel C only: the loops do the binding |

Each has a matching `.png` for drafting.
