# call-summits smoothed slope verification

Issue: [#842](https://github.com/macs3-project/MACS/issues/842).
Branch: `fix/macs/call-summits-zero-slope`.
Baseline: upstream `main` at
`1479c3c17eb2b4b0594f390d819395a0930c0bab`.

## Compiled baseline

Built the unchanged source in place with
`python setup.py build_ext --inplace` (Python 3.12.16, Cython 3.0.12,
NumPy 2.5.5, pytest 9.2.0, Linux x86-64, Debian 12 in Docker, Intel
Core i9-13900KF). `OPENBLAS_CORETYPE` selects the kernels of another
CPU.

| Check | Haswell | Zen | Sandybridge | Prescott |
| --- | --- | --- | --- | --- |
| `pytest test/test_CallPeakUnit.py`, failed | 0 | 0 | 6 | 6 |
| `pytest test/test_ScoreTrack.py`, failed | 0 | 0 | 1 | 1 |
| Rows of the summit file, 40 islands with two symmetric summits each, `--call-summits` | 55 | 55 | 40 | 52 |

`maxima` marks a maximum wherever the sign of the smoothed slope falls.
The slope at a summit that is symmetric within the window is exactly 0,
and the value computed there is a rounding error of `np.linalg.pinv` and
`np.convolve`, near 1e-17 at ordinary depths. With some kernels it
rounds to 0, the signs run + 0 -, two neighbouring positions are marked,
and `enforce_peakyness` rejects both, because the minimum between them
is the summit itself. A peak with no mark left gets one summit, chosen
as without `--call-summits`. With other kernels the value does not round
to 0, and one position is marked.

## Changes and coverage

- `savitzky_golay_order2_deriv1` adds k x (y[+k] - y[-k]) for k from 1
  to half the window in a loop of the compiled module and divides by
  sum(k^2). `np.linalg.pinv` is no longer called, and `np.convolve` only
  for input of two dimensions or of fewer values than the window.
  Opposite values are subtracted before anything is added, so a window
  that is symmetric about its centre gives exactly 0, and no library
  takes part in the sum. On a window that is not symmetric the sum is
  exact within the bound given in the pull request. Beyond it, rounding
  can still decide the sign of a slope whose exact value is 0.
- `maxima` and `enforce_peakyness` are not changed. What is done with a
  slope of exactly 0 stays as it is.
- `test_SignalProcessing.py` gains 18 tests of the slope: at two
  symmetric summits for 15 windows, on a flat top, and at the centre of
  two symmetric profiles scaled by 0.1 with windows of 2,001 and 3,201.
  On the baseline 17 of them fail with the Haswell and Zen kernels and
  all 18 with Sandybridge and Prescott.
- In the two tests named `test_call_summits_keeps_right_edge_candidate`
  (`test_CallPeakUnit.py`, `test_ScoreTrack.py`) one value of the
  profile is lowered, so that the top of the first summit is two
  positions wide and no position of it has a slope of exactly 0. Their
  assertions are unchanged.

## Validation

- The 40 islands give 40 rows with each of the four kernels, one summit
  an island.
- A symmetric pileup scaled by 0.1 with `--min-length 3200`: the summit
  is at 11,600 with each of the four kernels. The baseline gives 11,599
  with each. Integer weights with the sum left to `np.convolve` give
  11,600 with three kernels and 11,599 with Prescott.
- A window of 3,201 values that is not symmetric and has an exact
  slope of 0 at its centre (opposite values differ by a factor of
  5,860): the branch gives -4.8e-15 with each of the four kernels and
  reports the summit at 11,599, where the exact value gives 11,600. The
  baseline gives -9.5e-17 with three kernels and 2.1e-16 with Prescott.
- `test_SignalProcessing.py`, `test_CallPeakUnit.py`,
  `test_ScoreTrack.py` and `test_callpeak_cmd.py`: 618 passed and 1
  skipped with each of the four kernels (baseline: 600 passed with
  Haswell and Zen, 7 failed with Sandybridge and Prescott).
- The two adjusted tests pass on the baseline with each of the four
  kernels. With the source change of 1622eb8 (#747) taken out, both
  fail; the one in `test_CallPeakUnit.py` fails for the start positions
  9, 10 and 1000, as the original does with the Haswell kernels.
- chr1 to chr3 of a public PBMC multiome sample, 11.9 million fragments,
  three `--call-summits` commands. Baseline: against its run with the
  Haswell kernels, 2 to 27 rows of the narrowPeak file are gone and 2 to
  24 are new with the Sandybridge and Prescott kernels. Branch: the same
  narrowPeak and summit files with the three kernels; peak intervals
  unchanged; against the baseline with the Haswell kernels, 6 of
  550,639, 14 of 331,192 and 6 of 24,179 peaks have one sub-peak fewer,
  and 1, 4 and 7 peaks with one summit move it.
- `python -m pytest -q test`: 5,915 passed, 74 skipped (baseline: 5,897 passed,
  74 skipped).
- `test/cmdlinetest`: 96 of 96; no stored result changes.
- `git diff --check`: passed.
