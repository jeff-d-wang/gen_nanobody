# Poster content and layout

Use three columns, read top to bottom and then left to right. The poster presents an evaluation of targeted nanobody design: whether hotspot guidance improves predicted epitope contacts, and whether computational scores support candidate selection. RQ1 and RQ2 test selection against experimental labels; RQ3 tests generation computationally. These are separate sources of evidence.

All scientific claims and numbers below follow `report/main.tex`. Layout and figure instructions are preparation notes, not poster copy.

## Title and authors

Targeted de novo nanobody design through backbone generation and sequence optimization

Aidan Jan, Charlie Yang, Jeffery Wang · Carnegie Mellon University

## Three-column layout

| Left column | Middle column | Right column |
|---|---|---|
| Introduction and research questions | Results: hotspot-conditioned generation (RQ3) | Results: binder recognition (RQ1) |
| Methods and pipeline diagram | Paired epitope-recovery plot | Results: affinity ranking (RQ2) |
| Experimental design | Confidence-correlation plot and native controls | Discussion, limitations and conclusion |

Use one pipeline diagram and two data plots. Give the paired generation comparison the most space. Put references and a link to the report in a narrow footer. A separate abstract would repeat the introduction and conclusion.

## Left column: introduction and methods

### Introduction

Nanobody design requires a sequence that retains the antibody fold and forms an interface at the intended epitope. We evaluated an existing structure-based design pipeline and asked whether its computational scores provide evidence for selecting candidates.

### Research questions

- RQ1: Can scores distinguish experimentally labeled binders from nonbinders in AVIDa-hIL6?
- RQ2: Do interface geometry scores reproduce measured affinity rankings?
- RQ3: Does hotspot conditioning improve recovery of the intended epitope after independent structure prediction?

### Design pipeline

Draw the completed workflow with these labels:

Target structure + epitope hotspots → RFantibody backbone generation → ProteinMPNN CDR sequence design → RF2 reprediction within the pipeline → independent Boltz prediction → geometry and confidence evaluation.

Keep the framework fixed and redesign the complementarity-determining regions (CDRs). Boltz predicts complexes without the generated backbone or docking pose as a template. It was never used during generation or candidate selection.

In the diagram, separate Boltz evaluation visually from the RFantibody pipeline. Show only executed stages; describe omitted work under limitations.

### Experimental design

For RQ3, we used 21 SAbDab2 targets, one representative per held-out cluster, with a 2023 deposition-date cutoff. A recent deposition date alone does not establish that a target was unseen during model training.

Each target received hotspot-conditioned and unguided generation with matched seeds and settings: two backbones per condition and one sequence per backbone, producing 84 candidates. Both conditions used the same antigen cropped around the native epitope. The unguided condition omitted the four hotspot residues; it did not search the intact antigen surface.

Epitope recovery is the fraction of native epitope residues contacted within 5 Å in the predicted complex. We averaged candidates within each target and condition, then compared the conditions as paired target-level outcomes. Native complexes were predicted under the same settings as controls.

## Middle column: generation results (RQ3)

### Hotspot conditioning increased predicted epitope recovery

Under independent Boltz prediction, mean epitope recovery was 0.203 with hotspots and 0.140 without them (21 paired targets; two-sided signed-rank p = 0.034). No confidence measure differed detectably between conditions.

Use `results/poster/poster_fig1_hotspot_paired.pdf` as the basis for the main plot. Replace its title with "Epitope recovery after Boltz prediction" and its vertical-axis label with "Fraction of native epitope residues contacted". Label the conditions "Unguided" and "Hotspot-conditioned". Keep individual target pairs and the condition means; avoid a large headline or oversized p-value inside the plot.

Caption:

> Each line connects target-level means under the two generation conditions. Boltz was excluded from generation and selection. The dashed reference marks mean native-complex recovery (0.503), not a success threshold. Both conditions used antigen crops centered on the native epitope.

### Confidence showed no clear ranking signal within targets

Pooled confidence-contact associations weakened when evaluated within individual targets. With only four candidates per target, we found no clear evidence that confidence ranked candidates by epitope recovery.

Use `results/poster/poster_fig4_confidence_is_not_placement.pdf` as the basis for the second plot. Title it "Confidence and epitope recovery". Label the horizontal axis "Spearman correlation" and the series "Pooled candidates" and "Mean within-target correlation". Retain all three measures and their target-bootstrap intervals, using the report's precision:

| Confidence measure | Pooled estimate [95% interval] | Within-target mean [95% interval] |
|---|---|---|
| CDR pLDDT | 0.373 [0.12, 0.55] | -0.05 [-0.32, 0.22] |
| Framework pLDDT | 0.320 [0.07, 0.52] | 0.09 [-0.17, 0.36] |
| ipTM | 0.266 [-0.06, 0.54] | 0.05 [-0.23, 0.33] |

This table supplies figure labels; do not also place it beside the plot.

Caption:

> Intervals resample whole targets. Pooled estimates use 21 targets; within-target estimates use 18 with variation in epitope recovery. All within-target intervals include zero. These results do not establish that confidence has no ranking value in larger samples.

### Native controls and geometry

Boltz recovered 0.503 of the native epitope on average and met the native-interface stability criterion on 8 of 21 targets. On those 8 targets, conditioned and unguided recovery was 0.183 and 0.125 (p = 0.063). This limits how strongly design quality can be inferred from the predictor.

Framework and CDR geometry were reproduced more closely than the designed docking pose. Post hoc diagnostics flagged displaced poses in 81 of 84 candidates. These diagnostics were not calibrated success criteria.

## Right column: experimental-label results and discussion

### Binder recognition (RQ1)

We evaluated a sequence-only classifier on AVIDa-hIL6, containing 573,891 experimental pairs. Related VHH sequences and all their antigen-variant measurements stayed in the same split. This tests new VHH clusters against known antigen variants.

| Test metric | Estimate | 95% component-bootstrap interval |
|---|---|---|
| Average precision | 0.008754 | [0.004503, 0.015501] |
| AUROC | 0.708768 | [0.647894, 0.780808] |
| Prevalence | 0.003555 | [0.001610, 0.006348] |

None of the top 100 experimental pairs had a positive label. A four-pair RF2 pilot produced problematic interchain contacts, so the structural-score comparison was not completed. The sequence baseline does not establish the performance of the design pipeline on binding labels.

### Affinity ranking (RQ2)

We evaluated five interface geometry scores on 407 deposited complexes from ANDD. Comparisons required at least threefold separation in database K_D values, giving 49 comparisons across 24 antigen/citation groups, weighted equally.

Only contacting nanobody residues had an agreement interval above chance: 0.690 [0.537, 0.826]. Contacting antigen residues gave 0.455 [0.269, 0.648]. These are 95% intervals from 10,000 whole-group bootstrap draws. The antigen-side result does not establish below-chance performance.

This analysis is exploratory. Affinity labels were not verified against the measuring publications, and citation groups do not establish comparable assay conditions. Results from deposited complexes do not establish ranking performance on generated candidates.

### Limitations

No threshold calibration, Rosetta scoring, sampling-depth sweep or ranked shortlist was completed. No candidate was classified as a computational pass. RQ3 cost is recorded model-process wall time, not GPU-hours. The cropped-antigen comparison does not establish performance on intact targets.

### Conclusion

Hotspot conditioning improved predicted epitope recovery in the cropped-target comparison. Independent reprediction frequently displaced the designed pose, and confidence showed no clear within-target ranking signal at this sample size. Experimental-label analyses did not establish a calibrated selection method for generated candidates.

Generated sequences were not tested experimentally. Predicted contacts and in-silico success do not demonstrate binding. Further selection work requires development-set calibration and verification of the affinity labels; claims of binding require experiments on the generated sequences.

## Figure preparation and omissions

The existing figure files need the title and label revisions above before poster use. This document specifies those changes; it does not modify the images.

Use plain scientific labels, a white background, consistent type sizes and restrained color. Keep uncertainty visible. Put interpretation in adjacent text rather than embedding slogans in each chart. Use conventional boxes and arrows for the pipeline, without decorative protein images or generated molecular illustrations.

Keep the paired plot and correlation plot. The RQ1 table and RQ2 paragraph provide their essential results without additional charts. Leave the following in the report or supporting material:

- `results/poster/poster_fig2_where_the_signal_survives.pdf`: the comparison across structure sets requires additional explanation of predictor roles and atom definitions.
- `results/poster/poster_fig3_affinity_agreement.pdf`: the full score comparison is useful supporting material; the poster reports the principal result and its uncertainty in text.
- `results/poster/poster_fig5_what_goes_wrong.pdf`: the failure categories overlap and require post hoc definitions. One sentence on displaced poses is sufficient here.
- `results/midterm_figures/Figure1_benchmark.pdf` and CDR sequence-recovery plots: benchmark composition and implementation checks are secondary to the research questions.
- Compute-yield and cropping plots: describe the crop in methods and the accounting boundary in limitations.

Copy bibliographic details from the final report for RFantibody, ProteinMPNN, Boltz, AVIDa-hIL6, SAbDab2 and ANDD. Link the full report for complete methods and results.
