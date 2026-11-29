# Pileup running-sum verification

Issue: [#834](https://github.com/macs3-project/MACS/issues/834).
Branch: `fix/macs/834-pileup-running-sum`.
Baseline: upstream `main` at
`1479c3c17eb2b4b0594f390d819395a0930c0bab`.

## Compiled baseline

Built the unchanged source in place with
`python setup.py build_ext --inplace` (Python 3.12.14, Cython 3.0.12,
NumPy 2.5.5, pytest 9.2.0, Linux x86-64) and called the public pileup
functions of `MACS3/Signal/PileupV2.py` on small arrays.

| Function | Input | Baseline values | Exact values |
| --- | --- | --- | --- |
| `pileup_from_LRC`, `pileup_from_LRC_as_list` | 300 ranges of count 65,535 on [100, 200), one range of count 1 downstream | 19660544, then 1 between the ranges and 2 on the last one | 19660500, then 0 and 1 |
| `pileup_from_LRC_centers_as_list`, `d` = 1000 | 129 ranges of count 65,535, one of count 1 downstream | 16908032 where the windows overlap, then 1 and 2 | 16908030, then 0 and 1 |
| `pileup_from_LRC_centers_as_list`, `d` = 10000 | 128 ranges of count 65,535 and 129 of count 1 at one locus (2^24 + 2 window weights), 1,000 of count 1 a megabase downstream | 16777216 where all windows overlap, then 1998 where the windows of the last 1,000 overlap | 16777218, then 2000 |
| `pileup_from_LR` | 17,000,000 ranges on [100, 200), one downstream | 16777216, then -222784 and -222783 | 17000000, then 0 and 1 |
| `pileup_from_PN`, extension 100 | 8,500,000 tags on each strand covering [100, 200), one pair downstream | 16777216, then -222784 and -222782 | 17000000, then 0 and 2 |

Each sweep keeps its running sum in a `float`. Above 2^24 = 16,777,216 a
float32 no longer holds every integer: unit additions stop changing the
sum, larger weights are rounded, and the subtractions at the range ends
can then leave a sum that is not zero for the rest of the chromosome. At
one coordinate the sweep adds the starts before it removes the ends, so
ranges that only touch are in the sum together. A residual is negative
where unit additions were lost (-2 in the third row) and can have either
sign where larger weights were rounded (+1 in the first two rows). How
far the values after such a locus are off depends on its size and on the
coverage there.

The issue's reproducer shows the effect on `callpeak -f FRAG`
(`-g hs -p 1e-5 --min-length 200 --max-gap 30 -B`); N is the number of
identical fragments at one locus.

| N | Tree | Peaks | Largest `treat_pileup` | Largest `control_lambda` | `control_lambda` at chr1:3,000,000 |
| --- | --- | --- | --- | --- | --- |
| 8,000,000 | baseline | 21 | 8000000 | 160000 | 20 |
| 9,000,000 | baseline | 2 | 9000000 | 167772.15625 | 0.63206 |
| 17,000,000 | baseline | 1 | 16777216 | 167772.15625 | 1.18132 |

With N = 9,000,000 and 17,000,000 the residual is large and the local
lambda falls to the genome-wide value for the rest of the chromosome.
Just above 2^24 it is small. Two files from the issue, same options,
`control_lambda` at chr1:2,000,100:

| File | Baseline | Exact |
| --- | --- | --- |
| 128 fragments of count 65,535 and 129 of count 1 at one locus, then 1,000 of count 1 (the third row above) | 19.98000 | 20 |
| 258 fragments of count 65,535 at one locus, then 20 of count 65,535 | 26214.00977 | 26214 |

## Changes and coverage

`_pileup_sorted_unit`, `_pileup_sorted_weighted` and
`_pileup_sorted_weighted_as_list` keep the running sum in a `double` and
round it to float32 only where a value is stored or scaled. Counts and
unit weights are integers, so a double sum is exact up to 2^53. The
returned arrays keep their dtypes. Where no sum passes 2^24, the values
between the additions and the removals at one coordinate included, every
float32 sum the old code made was already exact, so the output is
unchanged there.

`pileup_PV` is not changed. Its running sum is also a `float`, but
`hmmratac` reaches it with fractional weights, and a double sum changes
that output from about the seventh digit. It can be changed separately if
wanted.

The integer sweeps for ranges of one count
(`pileup_LRC_as_list_equal`, `pileup_LRC_centers_as_list_equal`) are not
changed either. They already count in integers and hand over to the
sweeps above when the total weight passes 2^24.

`test_PileupV2.py` gains 16 tests. Thirteen use at most 301 ranges of
count 65,535 and compare `pileup_from_LRC`, `pileup_from_LRC_as_list`
(sorted and unsorted starts, with and without a scale factor and
baseline) and `pileup_from_LRC_centers_as_list` (three window widths)
with the module's float64 reference. One puts 2^24 + 2 window weights on
one stretch (the third row of the first table) and also checks the value
a megabase downstream, 2000 against the baseline's 1998. Two put unit
ranges just above 2^24 on one stretch: 2^24 + 5 ranges for
`pileup_from_LR` (134 MB of input) and 2^24 + 6 tags on the two strands
for `pileup_from_PN` (67 MB). All 16 fail on the baseline and pass on
the branch.

## Validation

- In-place build: passed.
- `python -m pytest -q test/test_PileupV2.py`: baseline with the new
  tests **52 passed, 16 failed**; branch **68 passed**.
- Full `python -m pytest -q test`: baseline **5,897 passed, 74 skipped**;
  branch **5,913 passed, 74 skipped**.
- `test/cmdlinetest`: 96 of 96 on both trees. Of 169 output files, 164
  are identical between the trees. The other five (`filterdup` output
  order, `randsample`, and the three `hmmratac` model files) also differ
  between two runs of the baseline.
- The issue's reproducer on the branch:

  | N | Peaks | Largest `treat_pileup` | Largest `control_lambda` | `control_lambda` at chr1:3,000,000 |
  | --- | --- | --- | --- | --- |
  | 8,000,000 | 21 | 8000000 | 160000 | 20 |
  | 9,000,000 | 21 | 9000000 | 180000 | 20 |
  | 17,000,000 | 21 | 17000000 | 340000 | 20 |

  With N = 8,000,000 the narrowPeak, summits and both bedGraph files are
  byte-identical to the baseline's.
- The two small files on the branch: `control_lambda` at chr1:2,000,100
  is 20.00000 and 26214.00000.
- ENCODE file ENCFF986YSP (759,183,925 fragments), same options: the
  baseline calls 155,223 peaks and the branch 146,810. The difference is
  on chr1, where 58.4 million fragments start within 20 kb.
- The first 5 Mb of chr1 of that file with every eighth fragment of the
  pile kept (7.3 million, under the limit): 1,491 peaks in both trees,
  byte-identical output. With every fourth kept (14.6 million): 229 peaks
  on the baseline, 1,734 on the branch.
- RapidMACS v1.1.0, an independent implementation that counts in
  integers, run with the summit rule of MACS3 3.0.5 and later, gives
  narrowPeak and summits byte-identical to the branch's on every input
  above.
- Time, three runs each on chr1 of ENCFF986YSP without the pile
  (60.7 million fragments, same output in both trees): baseline 22.9 to
  29.0 seconds, branch 23.1 to 24.8 seconds.
- `git diff --check`: passed.
