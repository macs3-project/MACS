# FRAG barcode selection and the sample to scale verification

Issue: [#843](https://github.com/macs3-project/MACS/issues/843).
Branch: `fix/macs/frag-barcodes-control-scaling`.
Baseline: upstream `main` at
`1479c3c17eb2b4b0594f390d819395a0930c0bab`.

## Compiled baseline

Built the unchanged source in place with
`python setup.py build_ext --inplace` (Python 3.12.16, Cython 3.0.12,
NumPy 2.5.5, pytest 9.2.0, Linux x86-64).

The issue's reproducer: 3,105 fragments of barcode A and 9,000 of
barcode B in the treatment, 5,000 fragments in the control, all 200 bp,
`callpeak -f FRAG -g 600000 -p 0.01 --min-length 200 --max-gap 30 -B`
with `--barcodes` listing A, and the same call on the fragments of
barcode A alone:

| | Peaks, with the list | Peaks, alone | Pileup at chr1:30,100, with the list | Alone |
| --- | --- | --- | --- | --- |
| Baseline | 20 | 10 | 6.44122 | 2.00000 |
| Baseline, `--scale-to large` | 10 | 20 | 2.00000 | 6.44122 |

`_run` in `MACS3/Commands/callpeak_cmd.py` reads the treatment's total
before the barcode selection (`t0`), and `t1 = t0` where no duplicate
filter runs. `if t1 > c1` then chooses the sample to scale with a total
that no longer holds. Here twice the control's total, 10,000, lies
between 3,105 and 12,105, so the direction is the opposite of the one
asked for. With `--down-sample` the same `t1` decides which sample is
reduced, and it is the sampling target when the control is reduced
(`control.sample_num(t1)`): MACS3 turns it into a fraction and rounds
the number to keep on each chromosome.

With 7,000 control fragments, where 14,000 is above both treatment
totals, and `--down-sample --seed 17`:

| | Control fragments kept, with the list | Alone | Peaks, with the list | Alone |
| --- | --- | --- | --- | --- |
| Baseline | 7,000 | 3,105 | 10 | 9 |

## Changes and coverage

- Without a duplicate filter, `t1` takes the track's total at that
  point, after the selection. `t0` is unchanged, so `_peaks.xls` and the
  log still give the total before the selection. `test_frag_barcodes`
  expects that total in `_peaks.xls`.
- `test_callpeak_cmd.py` gains one test with three cases: the
  reproducer with `--scale-to small` and with `--scale-to large`, and
  the control of 7,000 fragments with `--down-sample --seed 17`. In each
  the call with the list must write the files of the call on barcode A
  alone, and all four files must exist. The first two also expect 10 and
  20 peaks, and the third the log line that 3,105 fragments of the
  control are kept. All three fail on the baseline.
- Not changed: the fragment size is still that of the whole file.

## Validation

- On the reproducer the branch gives 10 and 10 peaks, and 20 and 20
  with `--scale-to large`. In both directions the call with the list
  writes the narrowPeak, summits and both bedGraph files of the call on
  barcode A alone, byte for byte, and these are the files of the
  baseline on barcode A alone.
- With a control of 1,000 fragments, where 2,000 is below both
  treatment totals, the baseline and the branch write the same four
  files.
- With the control of 7,000 fragments and `--down-sample --seed 17` the
  branch keeps 3,105 control fragments in both calls and writes the same
  four files in both, with 9 peaks. They are the files of the baseline
  on barcode A alone. Without `--down-sample` the baseline and the
  branch write the same files with this control. With the control of
  5,000 fragments, `--down-sample --seed 17` gives 10 and 7 peaks on the
  baseline and 7 and 7 on the branch.
- `python -m pytest -q test`: 5,900 passed, 74 skipped (baseline: 5,897 passed,
  74 skipped).
- `test/cmdlinetest`: 96 of 96.
- `git diff --check`: passed.
