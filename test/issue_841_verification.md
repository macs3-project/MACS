# FRAG background windows at the chromosome start verification

Issue: [#841](https://github.com/macs3-project/MACS/issues/841).
Branch: `fix/macs/frag-window-before-chromosome-start`.
Baseline: upstream `main` at
`1479c3c17eb2b4b0594f390d819395a0930c0bab`.

## Compiled baseline

Built the unchanged source in place with
`python setup.py build_ext --inplace` (Python 3.12.14, Cython 3.0.12,
NumPy 2.5.5, pytest 9.2.0, Linux x86-64).

620 fragments of count 1 on chr1, 21 of them from position 0 (the
issue's reproducer), `callpeak -f FRAG -g 1000000 --min-length 150
--max-gap 30 -B`:

| | Baseline | Same fragments, `-f BEDPE --keep-dup all` |
| --- | --- | --- |
| Peak, `-q 0.05` | chr1:-100-100 | chr1:0-215 |
| Peak and q-score, `-p 1e-5` | chr1:0-213, `nan` | |
| First line of `control_lambda` | `chr1 0 -5000 0.12419` | `chr1 0 100 1.40215` |

`pileup_LRC_centers_as_list_equal` and `pileup_from_LRC_centers_as_list`
centre the background windows on the fragment ends and do not clip them
at 0. A window that begins before 0 has a negative start. Where it
rises above the genome-wide background, the negative position reaches
the pileup, and the stretch before it enters the q-score table with a
negative length.

## Changes and coverage

- Both functions clip the window starts at 0 after the window ends have
  been computed from them, as `fix_coordinates` does for BAMPE and
  BEDPE.
- `test_PairedEndTrack.py` gains a test that the control pileup of
  `PETrackII` has no position before 0 and equals that of `PETrackI`
  for the same fragments, with equal and with unequal counts.
- `test_callpeak_cmd.py` gains the reproducer: no line and no peak
  before 0, no `nan`, and the files of the BEDPE call.
- `test_control_pileup_matches_legacy_temp_arrays` and
  `test_lrc_center_helper_handles_unsorted_right_endpoints` built their
  expected values from unclipped windows; their reference is clipped in
  the same way.

## Validation

- On the reproducer the branch gives chr1:0-215 with `-q 0.05`,
  chr1:0-213 with q-score 14.7069 with `-p 1e-5`, and the narrowPeak,
  summits and both bedGraph files of the BEDPE call, byte for byte
  (`--llocal` at its default, an even width).
- The public 10x PBMC 3k fragment file (53.0 million lines,
  `callpeak -f FRAG -g hs -B`): nine contigs have fragments within
  5,000 bp of their start, and the narrowPeak, summits and both bedGraph
  files are the same on the baseline and on the branch, with no line
  before 0. There the windows before 0 stay under the genome-wide
  background.
- `python -m pytest -q test`: 5,899 passed, 74 skipped (baseline: 5,897 passed,
  74 skipped).
- `test/cmdlinetest`: 96 of 96.
- `git diff --check`: passed.
