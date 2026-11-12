# nbmap: notes

One C++ program (`src/nbmap.cpp`, no external libraries, no GPU) maps Illumina
read pairs and single-end long reads to a reference. `build.sh` compiles it to
`bin/nbmap`; `run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>` calls it (and
builds first if the binary is missing). The `tech` column of the manifest picks
the parameters: `illumina` (pairs), `ont` or `hifi` (single-end long reads).

## Pipeline

1. **Reference.** `ref.fa` is read into one array of 2-bit codes (N = 4). Contigs
   are joined with 1000 N bases, so no seed or alignment window spans two contigs.
2. **Index.** Minimizers of the forward reference (no canonical k-mers; the read's
   reverse complement is queried instead). Minimizers are kept with the window
   deque method. Entries are bucketed by the top B bits of a murmur finalizer
   hash (B chosen so that buckets hold about one minimizer), using a two-pass
   counting sort (no comparison sort). Each entry stores the low 32 hash bits and
   the end position. Parameters:
   - Illumina: k = 17, w = 7, buckets with more than 200 entries are skipped (repeats).
   - ONT: k = 15, w = 10, cap 500.
   - HiFi: k = 19, w = 10, cap 500.
3. **Seeds.** Each read's minimizers are looked up in both orientations (the read
   and its reverse complement) to give anchors (reference end, read end).
4. **Chaining.** Anchors are sorted by reference position and a minimap2-style DP
   chains them: predecessors within H anchors, gap length and diagonal drift
   limited (`maxgap`, `bw`), gain = min(dr, dq, k), cost = 0.01·k·|dr−dq| +
   0.5·log2|dr−dq|. Chains are taken best first, each anchor used once. Chains
   below the minimum score or anchor count are dropped.
5. **Short reads (Illumina).** Up to 16 chains per strand are kept. Each chain
   with score at least half the best (at most 16 in total) gets a banded local
   affine-gap Smith-Waterman (match +1, mismatch −4, gap open 6, extend 1) on
   the diagonals of the chain, widened by 16 (at most ±100). The traceback gives
   the CIGAR with soft clips. Duplicate placements (same contig and strand,
   overlap above half the shorter span) are merged. The cap of 16 matters for
   repeats: with a cap of 6, the true copy of a multi-copy repeat was often not
   aligned, and its mate looked unique (dev F1 0.9744 → 0.9780 when raised).
6. **Pairs.** A pair is consistent when the mates are on the same contig, on
   opposite strands, with the forward mate starting before the reverse mate ends
   and an outer fragment length inside the insert window. The window is
   calibrated on the first batch (0.05% to 99.95% quantiles of proper pairs with
   MAPQ ≥ 30, widened by 10 bases). Pair score = AS₁ + AS₂ − 17 for inconsistent
   pairs. The best pair is chosen. If no consistent pair exists, the top placement
   of each mate is used as an anchor for a rescue: Smith-Waterman of the other mate
   over the window the anchor predicts (on the opposite strand). The rescued
   placement joins the candidates and pairs are re-scored.
7. **MAPQ (short reads).** For a mate, diff = (best pair score) − (best pair
   score that does not use this mate's chosen placement), then
   MAPQ = min(60, 3·diff, 60·AS/L). No alternative gives diff = best pair score.
8. **Long reads.** No DP. The CIGAR comes from the chain anchors: each anchor
   contributes k bases of M, and between anchors min(dq, dr) M plus an I or D for
   the difference. Ends are soft-clipped. Candidate chains are deduplicated, and
   MAPQ = 60·(1 − S₂/S₁) scaled down by min(1, anchors/10), where S₁ and S₂ are
   the best two chain scores.
9. **SAM output.** Records carry `QNAME` (`r<N>`, no `/1` suffix), FLAG with the
   pair bits, RNAME, POS, MAPQ, CIGAR, mate fields and TLEN. SEQ and QUAL are
   written as `*` to keep output small (valid SAM; the scorer does not read them).
   Header: `@SQ` per contig.

## Threads and memory

Reads are read in batches (20,000 pairs, 4,000 long reads). Each batch is mapped
by `threads` workers taking chunks of 64 items from an atomic counter; each
worker writes into its own string buffer, and the buffers are written to the
output file after the batch. The index is built on one thread. Memory is about
the reference (1 byte per base), the index (4 bytes per bucket plus 8 bytes per
minimizer), and one batch of reads.

Reads are streamed, not loaded whole. `.gz` files are decompressed through a
`popen` pipe: `gzip -dc` when a `gzip` binary is on PATH, otherwise
`python3 -I` with Python's gzip module (checked at run time, both tested).

## Development checks (dev/mini, Illumina, 300k pairs)

Command (from the sandbox root): `run.sh dev/mini/ref.fa dev/mini/manifest.tsv out.sam 8`,
then `score.score_run('dev/mini', 'out.sam', 'dev/mini', 0)`.

Result of the final build (fresh copy, built by `build.sh` through `run.sh`):
f1 0.9780, precision 0.9980, recall 0.9588, wrong at MAPQ ≥ 30 0.0009, mapped
0.99999, pairs correct 0.9686, best MAPQ threshold 3. Wall time 10.1 s at 8
threads, of which the index build is part.

The residual errors are almost all in repeats. Reads whose MAPQ is 0–4 are 23.7k
of 600k records and only 28% of them are correct. Most high-MAPQ errors are reads
whose copies in two contigs are near-identical (4–6 mismatches each), which no
mapper can separate.

Other local checks (all from simulations, not benchmark data):
- Simulated ONT-like long reads (1,500 reads, mean 12 kb, 1.5% substitutions,
  1.2% insertions, 1.3% deletions, from the dev reference): f1 0.9967, 1.1 s.
- Simulated HiFi-like long reads (600 reads, mean 13 kb, 0.2% substitutions,
  0.1% insertions, 0.1% deletions): f1 0.9983.
- A synthetic 144 Mb genome (1,900 contigs, repeat families at 10% divergence
  covering about half the sequence), 300k pairs of 150 bp from a donor 3% away:
  f1 0.999999, 16.6 s wall at 8 threads, 722 MB peak RSS (index included).

## Commands run

    sh mapper/build.sh
    sh mapper/run.sh dev/mini/ref.fa dev/mini/manifest.tsv work/test/out.sam 8
    python3 -c "import sys; sys.path.insert(0,'.'); import score; print(score.score_run('dev/mini','work/test/out.sam','dev/mini',0))"
    python3 work/sim/simlong.py dev/mini/ref.fa work/sim/ont 1500 12000 0.015 0.012 0.013 7
    python3 work/sim/simlong.py dev/mini/ref.fa work/sim/hifi 600 13000 0.002 0.001 0.001 11
    python3 work/sim/simbig.py work/sim/big 144 300000 0.03 3      # synthetic 144 Mb set
    sh mapper/run.sh work/sim/big/ref.fa work/sim/big/manifest.tsv work/test/big.sam 8
    python3 work/exp/analyze.py work/test/out.sam dev/mini/truth.tsv   # MAPQ-bin accuracy
    python3 work/exp/wrong.py   work/test/out.sam dev/mini/truth.tsv   # wrong placements, MAPQ >= 30

The simulators and analysis scripts live outside `mapper/` (in `work/sim` and
`work/exp`). The local sets used only the dev reference and dev truth for
analysis.

## References

The design follows the public descriptions of minimizer seeding and chaining
(Roberts et al. 2004 for the seed idea; Li 2016 and Li 2018, minimap2) and of
banded affine-gap local alignment (Gotoh 1982; Smith-Waterman 1981). No mapper
source was read or reused.
