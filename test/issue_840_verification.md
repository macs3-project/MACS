# Lowest p-score q-score verification

Issue: [#840](https://github.com/macs3-project/MACS/issues/840).
Branch: `fix/macs/qvalue-lowest-pscore`.
Baseline: upstream `main` at
`1479c3c17eb2b4b0594f390d819395a0930c0bab`.

## Compiled baseline

Built the unchanged source in place with
`python setup.py build_ext --inplace` (Cython 3.0.12, NumPy 2.5.5,
pytest 9.2.0, Linux x86-64; Python 3.12.14 for the first three rows,
and 3.12.16 for the last two and for the branch at its present commit).

| Command | Baseline |
| --- | --- |
| `bdgcmp -m qpois`, pileup 5 on chr1:0-1000 and 3 on chr1:1000-2000, control 0.5 | q-scores 1.54776 and 0.00000 |
| `callpeak -f BEDPE -g 2.91e9 --nolambda -q 0.05`, 2,000 islands of 10 fragments | 2,000 peaks |
| `callpeak --nomodel --extsize 100 -g 10000000 --keep-dup all --nolambda -q 0.05`, two blocks of 20 reads | 2 peaks; 1 peak with `--cutoff-analysis` |
| `callpeak -f BEDPE --keep-dup all --nolambda -g 6000 -q 0.9`, 30 fragments on chr1:1-201 | chr1:1-201, with `--cutoff-analysis` too |
| `callpeak -f BEDPE --keep-dup all --nolambda -g 1000 -q 0.05`, 20 fragments on chr1:0-200 | no peak; chr1:0-200 with `--cutoff-analysis` |

The p-score to q-score table is filled from the highest p-score down,
and the loop stops at the first q-score that is 0 or less. A second loop
gives q-score 0 to every p-score from the loop index on. When no q-score
falls to 0 the first loop runs to its end, the index stays on the last
entry, and the second loop overwrites the q-score of the lowest p-score.
With `--cutoff-analysis` the table also holds the cutoffs 0.3 to 9.9.
Its last entry is then the cutoff 0.3, and the p-scores of the data are
not reached, unless the data have a p-score below 0.3.

## Changes and coverage

- Where the first loop ends without `break`, the index is set past the
  last entry (`for ... else`), in `ScoreTrackII.make_pq_table` and in
  `__cal_pvalue_qvalue_table` and `__pre_computes` of
  `CallerFromAlignments`.
- `test_ScoreTrack.py`, `test_bdgcmp_cmd.py` and `test_callpeak_cmd.py`
  gain six tests. Five fail on the baseline. Two of them are the 30
  fragments of the table above, without and with `--cutoff-analysis`.
  The sixth pins that `--cutoff-analysis` gives the same peaks on the
  two blocks of reads, and passes on both.
- `_ref_qscores`, the reference of the `callpeak` tests, had the same
  loop and is changed in the same way.

## Validation

- The five commands above give, on the branch, q-scores 1.54776 and 1.54776 (the formula), 1 peak, 1 peak with and without `--cutoff-analysis`, chr1:0-201 with and without it, and chr1:0-200 with and without it.
- First 200,000 read ends of chr1 of a public PBMC ATAC-seq sample,
  `-g 2700000000 --nomodel --nolambda --shift -75 --extsize 150
  --keep-dup all --call-summits`: with `-q 0.1` the baseline calls 618
  intervals, and the branch calls one, chr1:0-1,909,186;
  with `-q 0.01` both call 618.
- `python -m pytest -q test`: 5,903 passed, 74 skipped (baseline: 5,897 passed,
  74 skipped).
- `test/cmdlinetest`: 96 of 96.
- `git diff --check`: passed.
