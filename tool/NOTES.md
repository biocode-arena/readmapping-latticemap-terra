# Mapper notes

This is an original CPU seed-and-extend mapper. It uses no GPU or external mapping software. `build.sh` compiles the C++17 source into the tool directory; `run.sh` reads the manifest, constructs a fresh reference index, and writes SAM. Gzip input is decompressed by Python's standard library through a pipe. The mapper uses at most six mapping workers for an eight-thread paired-end run, leaving two slots for the decompression processes (seven workers and one decompressor for single-end data).

## Method

* The reference index stores canonical, two-bit k-mer minimizers, a 32-bit mixed hash, position, and orientation in a sorted array. Reference contigs are separated in the coordinate space. Illumina uses k=17 and a window of 7 k-mers; long reads use k=15 and a window of 10. Minimizers occurring more than 400 times (Illumina) or 80 times (long reads) are omitted at query time. The reference is indexed on each invocation.
* Illumina seed hits vote for strand and approximate start position, with a small diagonal tolerance for indels. The strongest vote and ungapped-mismatch candidates undergo banded edit-distance extension with free reference ends. For each selected alignment a second banded global traceback produces an M/I/D CIGAR. Very poor extensions are marked unmapped.
* Candidate mates are jointly scored when their strands and positions are consistent with an inward-facing fragment of at most 1,300 bases. Early high-confidence pairs estimate the start-to-start insert-distance distribution; a bounded normal-distance penalty helps resolve candidate pairs. When a mate is missing or ambiguous, exact 12-base seeds also search a window around the other mate before banded extension. The SAM includes mate positions, template length and proper-pair flags.
* Long-read hits are ordered by contig, strand and reference coordinate. A sparse dynamic program links anchors that advance in both read and reference while tolerating gaps and diagonal drift. The best chain determines the placement and the best distant chain provides a competing score. If the chain covers at least 70% of the read, matching anchors and banded gap alignments produce a CIGAR with terminal soft clips. Gaps over 512 bases or with a length difference over 80 are represented approximately. For shorter chains, the read's interval is extrapolated from the chain and the CIGAR is approximate; this allows a placement to span a read even when the chain covers only a portion. Sequence and quality are omitted from SAM records.
* Illumina MAPQ reflects the score gap to alternative single-read and concordant-pair placements, including the insert-distance penalty; it is capped at 60. Long-read MAPQ is based on the relative score gap between the best chain and the strongest chain at a distant locus. Equal-scoring alternatives get MAPQ 0. These values are heuristic rankings rather than calibrated probabilities.

## Development commands

Commands below were run from the writable work directory, with the supplied development set and scorer in its parent. Synthetic input generators and their output were kept outside `mapper/`; they are local tests, not runtime dependencies.

```sh
mapper/build.sh
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev.sam 8 > dev.log 2>&1
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('../dev/mini', 'dev.sam', '../dev/mini', 0))"
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev2.sam 8 > dev2.log 2>&1
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('../dev/mini', 'dev2.sam', '../dev/mini', 0))"
python3 repeats/generate.py
/usr/bin/time -v mapper/run.sh repeats/ref.fa repeats/manifest.tsv repeats2.sam 8 > repeats2.log 2>&1
python3 synthetic_hard/generate.py
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa synthetic_hard/manifest.tsv synthetic_hard.sam 8 > synthetic_hard.log 2>&1
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv final_dev.sam 8 > final_dev.log 2>&1
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('../dev/mini', 'final_dev.sam', '../dev/mini', 0))"
```

The other long-read check used a separately generated 500-read simulated set with substitution and indel errors:

```sh
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa synthetic/manifest.tsv synthetic2.sam 8 > synthetic2.log 2>&1
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('synthetic', 'synthetic2.sam', 'synthetic', 0))"
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('synthetic_hard', 'synthetic_hard.sam', 'synthetic_hard', 0))"
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('repeats', 'repeats2.sam', 'repeats', 0))"
```

No external research sources or third-party mapping implementations were used.

A clean-copy build and execution were checked with:

```sh
mkdir -p fresh_mapper
cp mapper/mapper.cpp mapper/build.sh mapper/run.sh mapper/NOTES.md fresh_mapper/
fresh_mapper/build.sh
fresh_mapper/run.sh ../dev/mini/ref.fa synthetic_hard/manifest.tsv fresh_check.sam 8 > fresh_check.log 2>&1
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('synthetic_hard', 'fresh_check.sam', 'synthetic_hard', 0))"
```

The final yeast run scored F1 0.97865 (precision 0.99926, recall 0.95888 at the best threshold), with all 600,000 records present; wall time was 48.10 seconds. The harder synthetic long-read test scored F1 0.992 across 500 reads, and the synthetic repeat-rich paired test scored F1 0.99989 across 40,000 reads. These synthetic checks are not a substitute for the hidden benchmark, especially its larger genomes and repeat composition.
