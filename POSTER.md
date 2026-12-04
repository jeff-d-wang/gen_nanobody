# Poster walkthrough

Companion to `poster.pdf`: *Targeted De Novo Nanobody Design Through Backbone Generation and Sequence Optimization*, with the subtitle *A Controlled Evaluation of Hotspot Conditioning And Confidence-based Selection*.

## 1. What we wanted to design

We wanted to design nanobodies, small antibody fragments, against a chosen patch on a protein. That patch is called an epitope. A design needs an amino acid sequence that folds into the intended shape and places the nanobody against that patch.

We ask whether specifying target residues helps generation, and whether computational scores help select candidates. Separate experimental datasets test binder recognition and affinity ranking; they do not measure binding for our generated sequences.

## 2. Follow a candidate through the pipeline

We start with a target structure, a crop around its known epitope, and a fixed nanobody framework. The framework is the supporting structure; we redesign the flexible regions called CDR loops.

RFdiffusion proposes loop backbones and a position against the target. ProteinMPNN then chooses amino acids for those loops while keeping the framework sequence fixed. RF2 predicts the resulting complex within the RFantibody pipeline.

The sequence also goes to Boltz for a separate prediction. Boltz receives the nanobody and antigen sequences, plus an antigen sequence alignment, but no designed backbone or docking pose as a template. It was never used to generate or select candidates.

We then measure epitope contacts, deviations from the design, clashes and prediction confidence. These computational measurements do not establish experimental binding.

## 3. Test whether hotspot guidance helps

We repeat this process on 21 targets, with and without four specified hotspot residues. Everything else is matched, including the antigen crop and sampling settings. We generate two backbones per condition and one sequence per backbone, giving 84 candidates.

Our main outcome is epitope recovery: how much of the known target patch the predicted nanobody contacts. Higher recovery means more of that patch is contacted, not a higher measured binding rate.

In the paired plot, each line represents a target. The blue line connects the overall means: 0.140 without hotspots and 0.203 with hotspots. The paired test gives p = 0.034. The dashed line is the native-complex reference, not a pass threshold.

The bar chart shows that the answer depends on the structure being scored. Hotspot guidance improves recovery in the generated geometry and under Boltz, but RF2 shows no detectable benefit. The predictors place the same sequences differently. Also, the generated structures lack side chains, so compare the two conditions within each structure set rather than treating the bar heights as directly comparable across sets.

## 4. Ask whether confidence helps us choose

Confidence is the predictor's assessment of its structure. To choose candidates, we need to compare designs for the same target, rather than mix easier and harder targets.

At this sample size, we found no clear within-target ranking signal. Confidence also did not differ detectably between the hotspot and unguided conditions.

We checked the evaluator itself by predicting known native complexes. Boltz met our native-interface stability criterion on only 8 of the 21 targets. Within those 8, the hotspot comparison still points in the same direction, but the uncertainty is substantial. This limits how strongly we can interpret the generated structures.

## 5. Compare scores with experimental labels

For binder recognition, we used AVIDa-hIL6. Related nanobody sequences stayed together in the data split, so the test asks about new sequence clusters against familiar antigen variants.

The sequence-only classifier has some overall ranking signal, but none of its top 100 pairs had a positive label. The table reports average precision and AUROC with uncertainty. A structural pilot produced problematic geometry, preventing the structural-score comparison.

The affinity study asks a different question: among nanobodies with recorded binding strengths, can interface geometry rank the stronger one above the weaker one? We scored 407 deposited complexes. Requiring a threefold affinity difference left 49 comparisons across 24 equally weighted groups.

In the plot, each dot is a score's ranking agreement, and the horizontal line shows its uncertainty. The dashed line marks chance. Only the number of contacting nanobody residues has an interval entirely above chance: 0.690, with a 95% interval of [0.537, 0.826]. This is exploratory because we did not verify the database affinity labels against the original measurement papers.

## 6. What the completed run tells us

Hotspot guidance improved predicted epitope recovery within a crop around a known epitope. Independent prediction often displaced the designed pose, and confidence did not show a clear ability to rank candidates for the same target.

We did not calibrate success thresholds, run Rosetta scoring, vary sampling depth, or produce a ranked shortlist. No candidate was classified as a computational pass. Our generation cost accounting measures wall time, not GPU-hours.

The next steps are to verify the affinity labels and establish selection criteria on development data. Binding claims would require experiments on the generated sequences. What we have here is an evaluation of design behavior and the limits of its computational scores.

## Optional deeper explanations

### Pipeline: what information does each model receive?

RFantibody is the overall pipeline; antibody-adapted RFdiffusion is its backbone-generation stage. ProteinMPNN supplies the designed sequences to the subsequent predictors. RF2 structures do not become Boltz templates. Boltz uses the cropped antigen sequence and a cached antigen multiple sequence alignment (MSA); the designed nanobody is supplied as a single sequence.

The flowchart's final box says "Confidence Analysis," but the implemented analysis also measures geometry. Generated structures, RF2 predictions and Boltz predictions all contribute. A fuller label would be "Geometry and confidence analysis."

### Generation figures: how to read the comparison

The paired plot connects each target's condition means, averaging the two candidates within each condition. Targets, rather than individual candidates, are the paired comparison units. Dark lines identify the 8 targets meeting the native-interface stability criterion. Blue shows the overall mean. The native reference is 0.503.

| Structure scored | Hotspot-conditioned | Unguided | Two-sided signed-rank p |
|---|---|---|---|
| Generated backbone | 0.190 | 0.058 | <0.001 |
| RF2 prediction | 0.539 | 0.594 | 0.076 |
| Boltz prediction | 0.203 | 0.140 | 0.034 |

The generated geometry uses backbone atoms; the RF2 and Boltz values use heavy atoms. Neither a higher contact count nor agreement between predictors proves binding. These results also do not identify the cause of predictor disagreement. One comparison meeting a significance threshold while another does not is not itself a statistical test of the difference between predictors.

Both conditions receive an epitope-centered antigen crop. "Unguided" therefore means no hotspot list, not a search over the full target surface. The 2023 deposition-date filter does not by itself prove that targets were unseen during model training.

### Confidence: pooled versus within-target results

Pooling all candidates mixes differences between targets with differences between candidates. Choosing a candidate for a particular target requires the second kind of comparison. The report gives:

| Measure | Pooled correlation [95% interval] | Mean within-target correlation [95% interval] |
|---|---|---|
| CDR pLDDT | 0.373 [0.12, 0.55] | -0.05 [-0.32, 0.22] |
| Framework pLDDT | 0.320 [0.07, 0.52] | 0.09 [-0.17, 0.36] |
| ipTM | 0.266 [-0.06, 0.54] | 0.05 [-0.23, 0.33] |

pLDDT describes local structural confidence; ipTM describes confidence in the relative arrangement of chains. Intervals resample whole targets: 21 for pooled estimates and 18 for within-target estimates. The other targets have no variation in recovery, so their within-target correlations are undefined. Intervals crossing zero mean no clear signal was detected, not proof that confidence can never help.

The poster's pairwise-ranking percentages correspond, in order, to CDR pLDDT, framework pLDDT and ipTM. The report expresses these as 0.48, 0.56 and 0.53 against chance agreement of 0.5.

On the 8 native-stable targets, recovery is 0.183 versus 0.125, p = 0.063. Describe this as the same direction with substantial uncertainty, not a confirmed effect in the subset.

### Binder recognition: what the table does and does not show

AVIDa-hIL6 contains 573,891 pairs in total; the test split contains 86,084. Related VHH sequences and their antigen-variant measurements stay together. Labels reflect the released screening assay, not affinity measurements or universal nonbinding.

| Test metric | Estimate | 95% component-bootstrap interval |
|---|---|---|
| Average precision | 0.008754 | [0.004503, 0.015501] |
| AUROC | 0.708768 | [0.647894, 0.780808] |
| Prevalence | 0.003555 | [0.001610, 0.006348] |

These intervals resample whole sequence components, preserving related measurements. Use these table values rather than the rounded prose in the PDF. The baseline uses sequence features, not the generated structures. Its performance cannot establish whether combined structural filters would recognize experimental binders.

### Affinity figure: agreement and uncertainty

Each group contributes equally, and a tied score receives half credit. Agreement is therefore not simply the fraction correct across all 49 comparisons. Intervals come from 10,000 bootstrap draws of the 24 whole groups.

Contacting antigen residues gives 0.455 [0.269, 0.648]; its interval includes chance, so it does not establish below-chance performance. The clash score ties on 46 of 49 comparisons and offers little ranking information. Citation grouping is only a proxy for comparable experiments. Geometry measured on deposited complexes does not establish performance on predicted structures of generated candidates.

## Notes on the final PDF

- The figure under "Confidence and Epitope Recovery" is actually "Interface geometry and affinity ranking." Explain it with RQ2. If revising the poster, move it to Affinity Ranking or replace it with `results/poster/poster_fig4_confidence_is_not_placement.pdf`.
- The PDF includes the pipeline, paired recovery plot, structure-set bar chart and affinity forest plot. It does not display the confidence-correlation or failure-count plot. This walkthrough follows that actual figure set.
- The full dataset size should not be described as the number of test pairs. The binder-recognition table retains the report's exact estimates and intervals.
- The PDF's phrase "the conditioning effect holds" on native-stable targets is stronger than the subset result supports. Use the qualified wording in the walkthrough.
- The omitted work and wall-time accounting are stated in this walkthrough even though the PDF does not list every descope. The poster PDF itself has not been edited.
