# Design card: latticemap-terra (readmapping)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pbmm2 | 0.000 | 0.000 |
| winnowmap | 0.475 | 0.533 |
| strobealign | 0.471 | 0.633 |
| minimap2 | 0.440 | 0.533 |
| snap-aligner | 0.347 | 0.333 |
| bwa-mem2 | 0.385 | 0.500 |
| lra | 0.623 | 0.533 |
| nextgenmap | 0.570 | 0.533 |
| dragmap | 0.492 | 0.600 |
| ngmlr | 0.544 | 0.533 |
| bowtie2 | 0.370 | 0.417 |

strobealign explains the largest share of this tool's components alone (0.633).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 5 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.398.

The reference tools score 0.000 to 1.000 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pbmm2 1.000, winnowmap 0.036, strobealign 0.250, minimap2 0.062, snap-aligner 0.222, bwa-mem2 0.125, lra 0.062, nextgenmap 0.000, dragmap 0.143, ngmlr 0.222, bowtie2 0.119. Each reference is scored against the other 10 references and this tool against all 11, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| reference_index | A sorted vector of seed-hash/position entries answers equal-hash occurrence queries through two binary searches. | no family/method fits: it functionally stores seed keys and positions, but kmer_position_table explicitly requires a hash or direct-address table, whereas this is a sorted array searched by binary search; it is also not a suffix array or whole-text index. The sorted seed dictionary is recorded once, with packing and contig-lookup accelerators excluded. |
| candidate_selection | Short-read refinement uses the union of vote-leading and raw ungapped mismatch-leading candidates, suppresses nearby starts, then retains spatially distinct edit-cost leaders. | no family/method fits: the Hamming screen uses original bases rather than randomized embeddings, the shortlist is not a fraction-of-best cutoff, and all shortlisted candidates are refined without an improvement-based early stop required by prioritised_extension_order. It does not skip gapped refinement when an ungapped result is good enough, so ungapped_extension also does not fit. |
| base_level_alignment | Long-read inter-anchor global alignment uses a linear insertion/deletion cost of one per base without a gap-open term or edit-distance acceptance bound. | no family/method fits: the gap_cost_model family has no unit linear-gap method, and the extraction explicitly distinguishes these unit-edit recurrences from affine scoring. Unlike short-read acceptance, long-read gap alignment is not accepted or rejected by a bound on edits, so bounded_edit_distance does not fit this objective; its anchored DP strategy is mapped separately. |
| alignment_selection | Independent short reads select one lowest-edit-cost candidate, while long reads select the first strict maximum chain score; alternatives are not retained as reported alignments and short-read ties lack a stable read-seeded rule. | no family/method fits: the ontology has no single-best selection method; these decisions neither mark overlapping alternatives secondary, break ties pseudo-randomly from the read, nor enumerate all hits. Joint pair override is already represented in paired_end_handling. |
| mapping_quality | Long-read MAPQ is the normalized best-to-competing-chain score margin, with competitors selected by contig, strand or endpoint separation and no anchor-count factor. | no family/method fits: chain_margin fits the role, but its sole method chain_score_ratio_with_anchor_count explicitly requires anchor count, which this formula omits. The score_margin methods require alignment scores, whereas this confidence is computed before base-level work; unlisted cannot repair a method-level mismatch. |

Slots in which the mapping found no component: reference_index, split_and_structural_alignment, alignment_selection.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 202 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ce899c85f2ec.
- Reference library: readmapping_sota_v1 (pbmm2, winnowmap, strobealign, minimap2, snap-aligner, bwa-mem2, lra, nextgenmap, dragmap, ngmlr, bowtie2).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
