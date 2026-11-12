# Design card: pebblemap (readmapping)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pbmm2 | 0.000 | 0.000 |
| winnowmap | 0.583 | 0.639 |
| strobealign | 0.686 | 0.833 |
| minimap2 | 0.545 | 0.639 |
| snap-aligner | 0.278 | 0.278 |
| bwa-mem2 | 0.392 | 0.500 |
| lra | 0.620 | 0.528 |
| nextgenmap | 0.494 | 0.444 |
| dragmap | 0.481 | 0.500 |
| ngmlr | 0.471 | 0.444 |
| bowtie2 | 0.333 | 0.361 |

strobealign explains the largest share of this tool's components alone (0.833).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 6 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.321.

The reference tools score 0.000 to 1.000 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pbmm2 1.000, winnowmap 0.036, strobealign 0.250, minimap2 0.062, snap-aligner 0.222, bwa-mem2 0.125, lra 0.062, nextgenmap 0.000, dragmap 0.143, ngmlr 0.222, bowtie2 0.119. Each reference is scored against the other 10 references and this tool against all 11, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| candidate_selection | Reject a query seed when the entire hash-prefix bucket exceeds an occupancy limit, before checking which entries match the seed's stored hash suffix. | No method fits literally: high_occurrence_seed_filter counts occurrences of the seed, whereas this test counts entries for potentially different seed keys sharing a prefix and can reject a rare seed. This changes examined candidates, so scope rule 4 prevents dismissing it as index layout. No dropped-seed rescue occurs. |
| base_level_alignment | Construct a long-read alignment path from successive anchor-end increments, assigning aligned and insertion/deletion runs without comparing intervening bases or optimizing a base-level score. | No family/method fits this anchor-coordinate interpolation. gap_filling_between_anchors requires banded global alignment of the intervening sequence; ungapped_extension requires base comparisons and a Hamming test. This is how the alignment path is inferred, not merely output formatting, and supplies neither an affine base-level objective nor split-read alignment. |
| paired_end_handling | Estimate insert-window bounds from empirical tail quantiles of high-confidence proper pairs in the first batch, use fallback bounds when evidence is insufficient, and remap that batch with the resulting window. | The insert_size_model family fits, but its only method literally requires estimating the mean and spread. The extraction instead estimates quantile endpoints and no mean. unlisted cannot relax a method definition, so this is an unmapped empirical insert-window model. Calibration and replay are parts of this single choice. |
| paired_end_handling | Choose the highest sum of mate alignment scores after subtracting a fixed penalty for violating same-contig, opposite-strand, ordering or insert-window consistency, retaining the first encountered tied pair. | No method fits the complete literal definition. additive_pair_score is the nearest because it allows an insert-size penalty, but also requires comparing the best pair with the best single placements, which this extraction does not describe when both mates have candidates. concordance_rules requires acceptance within a user-set range, whereas inconsistent pairs remain eligible and the range is calibrated from data. Pair combinations are assessed after independent alignment, excluding joint_candidate_intersection; this is one integrated scoring choice, not separate scoring and concordance components. |
| alignment_selection | Greedily discard a lower-scoring candidate when its reference span substantially overlaps a retained candidate on the same contig and strand. | No method fits: overlap_based_primary_marking uses overlap on the read and marks candidates secondary, whereas this rule suppresses candidates according to reference-span overlap. It affects which completed candidates remain available for selection and confidence, so it belongs in alignment_selection rather than pre-alignment candidate screening. |
| alignment_selection | For a lone mapped mate or a long read, select only the first score-ranked retained candidate, with unspecified ordering of equal individual scores and no secondary output. | No method represents best-only score selection with unspecified tie order. This is not read-seeded random_tie_break, all_hits_reporting or overlap_based_primary_marking. Joint pair selection is already recorded under paired_end_handling and is not duplicated here. |

Slots in which the mapping found no component: split_and_structural_alignment, alignment_selection.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 219 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ce899c85f2ec.
- Reference library: readmapping_sota_v1 (pbmm2, winnowmap, strobealign, minimap2, snap-aligner, bwa-mem2, lra, nextgenmap, dragmap, ngmlr, bowtie2).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
