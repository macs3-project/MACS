#!/usr/bin/env python
"""Module Description: Test PEStream, the stand-in for a paired-end track
that takes its input one chromosome at a time.

A ``PEStream`` must give ``callpeak`` what the track it stands in for
gives: the same totals and, for every chromosome, the same pileup arrays
for any scale factor and baseline. The first half feeds the same
fragments to a ``PETrackI`` or ``PETrackII`` and to a ``PEStream`` and
compares the two. The second half runs ``callpeak`` in this process
twice, once with ``load_frag_streams`` and once with it switched off, and
compares every output file, on small synthetic inputs of three
chromosomes in each format and on the yeast and CTCF subsets in
``test/``. The last part runs ``callpeak`` so that it fails, or succeeds,
and looks at what it left in the temporary directory.

This code is free software; you can redistribute it and/or modify it
under the terms of the BSD License (see the file LICENSE included with
the distribution).
"""

import os
import tempfile
from contextlib import ExitStack

import numpy as np
import pytest

from MACS3.Commands import callpeak_cmd
from MACS3.Signal.PairedEndStream import PEStream, NotGroupedError, rescale
from MACS3.Signal.PairedEndTrack import PETrackI, PETrackII
from MACS3.Utilities.OptValidator import opt_validate_callpeak

CHROMS = [b"chr1", b"chr2", b"chrM"]
RLENGTHS = {b"chr1": 60000, b"chr2": 30000, b"chrM": 16000}
SCALES = [(1.0, 0.0), (0.37, 0.0), (0.37, 1.5), (2.5, 0.2)]


# ------------------------------------
# the same fragments into a track and into a stream
# ------------------------------------

def make_fragments(seed, n, counted, equal_counts=False):
    """``n`` fragments per chromosome in file order: sorted by start
    within a chromosome, with many repeated (start, end) pairs."""
    rng = np.random.default_rng(seed)
    frags = []
    for chrom in CHROMS:
        size = RLENGTHS[chrom]
        starts = rng.integers(0, size - 500, n // 3)
        ends = starts + rng.integers(40, 400, n // 3)
        pick = np.sort(rng.integers(0, n // 3, n))
        order = np.argsort(starts[pick], kind="stable")
        l = starts[pick][order].astype("i4")
        r = ends[pick][order].astype("i4")
        if not counted:
            frags.append((chrom, l, r))
            continue
        c = np.ones(n) if equal_counts else rng.integers(1, 5, n)
        c = c.astype("u2")
        b = rng.integers(0, 7, n)
        frags.append((chrom, l, r, c, b))
    return frags


def feed(target, frags, block=97):
    """Hand the fragments over in blocks, as the parsers do."""
    for chrom, l, r, *more in frags:
        if more:
            c, b = more
            ids = np.array([target.barcode_id(b"BC%d" % i) for i in range(7)],
                           dtype="i4")
        for i in range(0, l.shape[0], block):
            if more:
                target.add_loc_arrays(chrom, l[i:i + block], r[i:i + block],
                                      c[i:i + block], ids[b[i:i + block]])
            else:
                target.add_loc_arrays(chrom, l[i:i + block], r[i:i + block])


def totals(track):
    return (track.total, track.length, track.average_template_length)


def assert_same_list(result, expected):
    assert result[0].dtype == expected[0].dtype == np.int32
    assert result[1].dtype == expected[1].dtype == np.float32
    np.testing.assert_array_equal(result[0], expected[0])
    np.testing.assert_array_equal(result[1], expected[1])


def track_and_stream(counted, windows, max_dup, threads, seed=1, n=3000,
                     equal_counts=False, treatment=True):
    frags = make_fragments(seed, n, counted, equal_counts)
    track = (PETrackII if counted else PETrackI)(buffer_size=1000, threads=1)
    feed(track, frags)
    track.set_rlengths(RLENGTHS)
    track.finalize()
    stream = PEStream(counted, windows, max_dup, buffer_size=1000,
                      reference_lengths=RLENGTHS, treatment=treatment,
                      threads=threads)
    feed(stream, frags)
    stream.finalize()
    return track, stream


# PETrackI with and without a duplicate cap; PETrackII (no cap) with
# mixed counts, which takes the weighted sweep, and with one count, which
# takes the integer sweep
@pytest.mark.parametrize("counted, equal_counts, max_dup",
                         [(False, False, -1), (False, False, 1),
                          (False, False, 2), (True, False, -1),
                          (True, True, -1)])
# callpeak asks a treatment for its fragment pileup and for no window
# (with a control or --nolambda) or --llocal, and a control for windows
# only: the mean fragment length, --slocal and --llocal, or fewer
@pytest.mark.parametrize("treatment, windows",
                         [(True, []), (True, [10000]),
                          (False, [147.25, 1000, 10000]),
                          (False, [147.25, 10000]), (False, [])])
@pytest.mark.parametrize("threads", [1, 4])
def test_stream_gives_the_pileups_of_the_track(counted, equal_counts, max_dup,
                                               treatment, windows, threads):
    track, stream = track_and_stream(counted, windows, max_dup, threads,
                                     equal_counts=equal_counts,
                                     treatment=treatment)
    try:
        assert totals(stream) == totals(track)
        if max_dup >= 0:
            track.filter_dup(max_dup)
            assert stream.kept_average_template_length == \
                track.average_template_length
            stream.filter_dup(max_dup)
            assert totals(stream) == totals(track)
            assert stream.total < stream.read_total
        assert stream.get_chr_names() == track.get_chr_names()
        for chrom in CHROMS:
            assert stream.n_locations(chrom) == \
                track.get_locations_by_chr(chrom).shape[0]
            for scale, baseline in SCALES:
                if treatment:
                    assert_same_list(
                        stream.pileup_a_chromosome(chrom, scale, baseline),
                        track.pileup_a_chromosome(chrom, scale, baseline))
                if not windows:
                    continue
                scales = [scale / (i + 1) for i in range(len(windows))]
                assert_same_list(
                    stream.pileup_a_chromosome_c(chrom, windows, scales,
                                                 baseline),
                    track.pileup_a_chromosome_c(chrom, windows, scales,
                                                baseline))
    finally:
        stream.destroy()


def test_stream_of_a_control_gives_only_the_windows_it_kept():
    track, stream = track_and_stream(False, [150, 1000], -1, 1, n=900,
                                     treatment=False)
    try:
        asked = (b"chr2", [150, 1000], [0.5, 0.1], 0.3)
        assert_same_list(stream.pileup_a_chromosome_c(*asked),
                         track.pileup_a_chromosome_c(*asked))
        with pytest.raises(ValueError, match="keeps no fragment pileup"):
            stream.pileup_a_chromosome(b"chr2")
        with pytest.raises(ValueError, match="kept the windows"):
            stream.pileup_a_chromosome_c(b"chr2", [150, 2000], [0.5, 0.1])
    finally:
        stream.destroy()


def test_stream_takes_single_fragments_as_add_loc_does():
    track = PETrackI(threads=1)
    stream = PEStream(False, [1000], threads=1)
    for target in (track, stream):
        for i in range(40):
            target.add_loc(b"chr1", 100 + 3 * i, 300 + 5 * i)
        for i in range(25):
            target.add_loc(b"chr2", 50 + i % 4, 250 + i % 4)
    track.finalize()
    stream.finalize()
    try:
        assert totals(stream) == totals(track)
        for chrom in (b"chr1", b"chr2"):
            assert_same_list(stream.pileup_a_chromosome(chrom, 0.5, 0.1),
                             track.pileup_a_chromosome(chrom, 0.5, 0.1))
            assert_same_list(
                stream.pileup_a_chromosome_c(chrom, [1000], [0.2], 0.1),
                track.pileup_a_chromosome_c(chrom, [1000], [0.2], 0.1))
    finally:
        stream.destroy()


@pytest.mark.parametrize("threads", [1, 4])
def test_chromosome_that_comes_back_is_refused(threads):
    stream = PEStream(False, [], threads=threads)
    l = np.array([10, 20], dtype="i4")
    try:
        stream.add_loc_arrays(b"chr1", l, l + 100)
        stream.add_loc_arrays(b"chr2", l, l + 100)
        stream.add_loc_arrays(b"chr2", l + 5, l + 105)
        with pytest.raises(NotGroupedError, match="chr1"):
            stream.add_loc_arrays(b"chr1", l, l + 100)
    finally:
        stream.destroy()


def test_filter_dup_must_name_the_cap_the_stream_was_read_with():
    track, stream = track_and_stream(False, [], 1, 1, n=300)
    try:
        with pytest.raises(ValueError, match="duplicate cap of 1, not 2"):
            stream.filter_dup(2)
        before = totals(stream)
        stream.filter_dup(-1)
        assert totals(stream) == before
    finally:
        stream.destroy()


def test_destroy_removes_the_kept_pileups(tmp_path, monkeypatch):
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    track, stream = track_and_stream(True, [10000], -1, 4, n=300)
    kept = [os.path.join(d, f) for d, _, files in os.walk(tmp_path)
            for f in files]
    assert len(kept) == 2 * len(CHROMS)
    stream.destroy()
    assert os.listdir(tmp_path) == []
    stream.destroy()


def test_rescale_scales_floors_and_merges():
    p = np.array([10, 20, 30, 40], dtype="i4")
    v = np.array([0, 1, 2, 5], dtype="f4")
    q, w = rescale([p, v], 1.0, 0.0, True)
    assert q is p and w is v
    q, w = rescale([p, v], 0.5, 1.0, True)
    assert q.tolist() == [30, 40] and w.tolist() == [1.0, 2.5]
    q, w = rescale([p, v], 0.5, 1.0, False)
    assert q.tolist() == [10, 20, 30, 40]
    assert w.tolist() == [1.0, 1.0, 1.0, 2.5]
    assert v.tolist() == [0, 1, 2, 5]


# ------------------------------------
# callpeak with and without the stream
# ------------------------------------

def run_callpeak(macs3_argparser, outdir, args, monkeypatch, stream):
    """Run ``callpeak`` in this process, as the ``macs3`` command does;
    returns what ``load_frag_streams`` returned (None without the stream).

    The peak caller runs serially: the test process may hold threads of
    libraries other tests loaded, and should not fork."""
    outdir.mkdir(exist_ok=True)
    ns = macs3_argparser.parse_args(
        ["callpeak"] + [str(a) for a in args] + ["--outdir", str(outdir),
                                                 "-n", "t", "--verbose", "0",
                                                 "--process-backend",
                                                 "serial"])
    loaded = []
    load = callpeak_cmd.load_frag_streams

    def record(options, cleanup):
        loaded.append(load(options, cleanup) if stream else None)
        return loaded[0]

    with monkeypatch.context() as m:
        m.setattr(callpeak_cmd, "load_frag_streams", record)
        # callpeak sets the module's temporary directory
        m.setattr(tempfile, "tempdir", tempfile.tempdir)
        callpeak_cmd.run(ns)
    return loaded[0]


def read_output(path):
    with open(path, "rb") as f:
        data = f.read()
    if path.endswith(".xls"):
        # the header holds the command line, with the output directory
        data = b"\n".join([line for line in data.split(b"\n")
                           if not line.startswith(b"# Command line")])
    return data


def assert_same_outputs(a, b):
    names = sorted(os.listdir(a))
    assert names == sorted(os.listdir(b))
    assert any(name.endswith("Peak") for name in names)
    for name in names:
        assert read_output(os.path.join(a, name)) == \
            read_output(os.path.join(b, name)), name


REFS = (("chr1", 100000), ("chr2", 100000), ("chr3", 100000))


def synthetic_fragments(seed):
    """Fragments of three chromosomes, sorted by start: an even
    background, two clusters and some exact duplicates on each."""
    rng = np.random.default_rng(seed)
    frags = []
    for k, (chrom, size) in enumerate(REFS):
        starts = np.concatenate((rng.integers(1000, size - 1000, 300),
                                 20000 + 9000 * k + rng.integers(0, 60, 80),
                                 60000 + rng.integers(0, 40, 60)))
        ends = starts + rng.integers(120, 260, starts.size)
        both = sorted(zip(starts.tolist(), ends.tolist()))
        both += both[100:130] * 2       # duplicates, twice more each
        frags += [(chrom, l, r) for l, r in sorted(both)]
    return frags


@pytest.fixture
def write_pe(tmp_path, make_alignments):
    """``write_pe(fmt, name, frags)`` writes the fragments as a
    coordinate-sorted BAMPE, BEDPE or FRAG file and returns its path. In
    the BAM the first mate is the left one of every other pair and the
    right one of the others, so fragments arrive out of start order; in
    the FRAG file every third fragment has a count of 2."""
    def _write(fmt, name, frags):
        if fmt == "BAMPE":
            recs = []
            for i, (chrom, l, r) in enumerate(frags):
                first, second = (99, 147) if i % 2 else (163, 83)
                recs.append(dict(name="f%d" % i, ref=chrom, pos=l, flag=first,
                                 next_ref=chrom, next_pos=r - 36, tlen=r - l))
                recs.append(dict(name="f%d" % i, ref=chrom, pos=r - 36,
                                 flag=second, next_ref=chrom, next_pos=l,
                                 tlen=l - r))
            return make_alignments(recs, refs=REFS, name=name + ".bam")
        path = tmp_path / (name + ".txt")
        with open(path, "w") as f:
            for i, (chrom, l, r) in enumerate(frags):
                f.write("%s\t%d\t%d" % (chrom, l, r))
                f.write("\tBC%d\t%d\n" % (i % 5, 1 + (i % 3 == 0))
                        if fmt == "FRAG" else "\n")
        return str(path)
    return _write


@pytest.mark.parametrize("fmt", ["BAMPE", "BEDPE", "FRAG"])
@pytest.mark.parametrize("control", [True, False])
@pytest.mark.parametrize("more", [
    [],
    ["--keep-dup", "all", "-B", "--SPMR"],
    ["--keep-dup", "2", "--broad"],
    ["--nolambda", "--call-summits"],
    ["--scale-to", "large", "-B"],
    ["--slocal", "150", "--llocal", "3000", "--threads", "1"],
    ["--llocal", "0", "-p", "0.01"],
])
def test_callpeak_output_is_the_same_with_the_stream(fmt, control, more,
                                                     tmp_path, write_pe,
                                                     macs3_argparser,
                                                     monkeypatch):
    args = ["-f", fmt, "-g", "300000",
            "-t", write_pe(fmt, "treat", synthetic_fragments(1))]
    if control:
        args += ["-c", write_pe(fmt, "control", synthetic_fragments(2)[::2])]
    args += more
    assert run_callpeak(macs3_argparser, tmp_path / "stored", args,
                        monkeypatch, False) is None
    treat, ctrl = run_callpeak(macs3_argparser, tmp_path / "streamed", args,
                               monkeypatch, True)
    assert isinstance(treat, PEStream)
    assert control == isinstance(ctrl, PEStream)
    assert_same_outputs(str(tmp_path / "stored"), str(tmp_path / "streamed"))


YEAST = "yeast_500k_SRR1822137"


def ctcf(fmt, ext):
    return ["-f", fmt, "-t", "CTCF_PE_ChIP_chr22_50k." + ext,
            "-c", "CTCF_PE_CTRL_chr22_50k." + ext, "-g", "52000000"]


# the test directory's subsets: yeast ATAC-seq on 17 chromosomes (its BEDPE
# and FRAG files are sorted) and CTCF ChIP-seq with a control on chr22
@pytest.mark.parametrize("args", [
    ["-f", "BEDPE", "-t", YEAST + ".bedpe.gz", "-g", "12000000", "-B"],
    ["-f", "BEDPE", "-t", YEAST + ".bedpe.gz", "-c", YEAST + ".bedpe.gz",
     "-g", "12000000", "-p", "0.2", "--keep-dup", "all"],
    ["-f", "FRAG", "-t", YEAST + ".frag.gz", "-g", "12000000",
     "--call-summits"],
    ctcf("BAMPE", "bam") + ["-B"],
    ctcf("BEDPE", "bedpe.gz") + ["--broad"],
])
def test_callpeak_on_the_test_subsets_is_the_same_with_the_stream(
        args, test_dir, tmp_path, macs3_argparser, monkeypatch):
    args = [str(test_dir / a) if (test_dir / a).is_file() else a
            for a in args]
    assert run_callpeak(macs3_argparser, tmp_path / "stored", args,
                        monkeypatch, False) is None
    treat, control = run_callpeak(macs3_argparser, tmp_path / "streamed",
                                  args, monkeypatch, True)
    assert isinstance(treat, PEStream)
    assert ("-c" in args) == isinstance(control, PEStream)
    assert_same_outputs(str(tmp_path / "stored"), str(tmp_path / "streamed"))


@pytest.mark.parametrize("args", [
    ["-f", "FRAG", "-t", YEAST + ".frag.gz", "-g", "12000000"],
    ctcf("BAMPE", "bam") + ["-B"],
])
def test_macs3_command_takes_sorted_input_one_chromosome_at_a_time(
        args, test_dir, tmp_path, macs3_argparser, monkeypatch, run_macs3):
    # through the command, where the peak caller may use worker processes
    args = [str(test_dir / a) if (test_dir / a).is_file() else a
            for a in args]
    run_callpeak(macs3_argparser, tmp_path / "stored", args, monkeypatch,
                 False)
    (tmp_path / "streamed").mkdir()
    done = run_macs3(["callpeak"] + args + ["--outdir", tmp_path / "streamed",
                                            "-n", "t"])
    assert done.returncode == 0, done.stderr
    assert "one chromosome at a time" in done.stderr
    assert_same_outputs(str(tmp_path / "stored"), str(tmp_path / "streamed"))


def test_callpeak_reads_an_unsorted_bam_into_a_track(test_dir, tmp_path,
                                                     macs3_argparser,
                                                     monkeypatch):
    # the yeast BAM is in read-name order
    args = ["-f", "BAMPE", "-t", str(test_dir / (YEAST + ".bam")),
            "-g", "12000000"]
    run_callpeak(macs3_argparser, tmp_path / "stored", args, monkeypatch,
                 False)
    assert run_callpeak(macs3_argparser, tmp_path / "streamed", args,
                        monkeypatch, True) is None
    assert_same_outputs(str(tmp_path / "stored"), str(tmp_path / "streamed"))


def test_callpeak_reads_ungrouped_bedpe_into_a_track(tmp_path, write_pe,
                                                     macs3_argparser,
                                                     monkeypatch):
    # chr1 in two parts with the other chromosomes between them. (The
    # FRAG and BAM parsers hand over a block of the file grouped by
    # chromosome, so only a larger file than this shows them the same.)
    frags = synthetic_fragments(3)
    chr1 = [f for f in frags if f[0] == "chr1"]
    path = write_pe("BEDPE", "ungrouped",
                    chr1[:200] + [f for f in frags if f[0] != "chr1"]
                    + chr1[200:])
    args = ["-f", "BEDPE", "-t", path, "-g", "300000"]
    run_callpeak(macs3_argparser, tmp_path / "stored", args, monkeypatch,
                 False)
    assert run_callpeak(macs3_argparser, tmp_path / "streamed", args,
                        monkeypatch, True) is None
    assert_same_outputs(str(tmp_path / "stored"), str(tmp_path / "streamed"))


def test_callpeak_reads_an_ungrouped_control_into_a_track(tmp_path, write_pe,
                                                          macs3_argparser,
                                                          monkeypatch):
    # the treatment is still taken one chromosome at a time
    frags = synthetic_fragments(2)
    chr1 = [f for f in frags if f[0] == "chr1"]
    control = write_pe("BEDPE", "ungrouped",
                       chr1[:200] + [f for f in frags if f[0] != "chr1"]
                       + chr1[200:])
    args = ["-f", "BEDPE", "-g", "300000", "-c", control,
            "-t", write_pe("BEDPE", "treat", synthetic_fragments(1))]
    run_callpeak(macs3_argparser, tmp_path / "stored", args, monkeypatch,
                 False)
    treat, ctrl = run_callpeak(macs3_argparser, tmp_path / "streamed", args,
                               monkeypatch, True)
    assert isinstance(treat, PEStream)
    assert isinstance(ctrl, PETrackI)
    assert_same_outputs(str(tmp_path / "stored"), str(tmp_path / "streamed"))


@pytest.mark.parametrize("more", [["--keep-dup", "auto"], ["--down-sample"],
                                  "second treatment", "second control",
                                  "barcodes"])
def test_options_that_need_every_fragment_use_a_track(more, tmp_path,
                                                      write_pe,
                                                      macs3_argparser):
    fmt = "FRAG" if more == "barcodes" else "BEDPE"
    t = write_pe(fmt, "t", synthetic_fragments(1))
    c = write_pe(fmt, "c", synthetic_fragments(2))
    args = ["-f", fmt, "-t", t, "-c", c]
    if more == "second treatment":
        args = ["-f", fmt, "-t", t, t, "-c", c]
    elif more == "second control":
        args += [c]
    elif more == "barcodes":
        barcodes = tmp_path / "barcodes.txt"
        barcodes.write_text("BC0\nBC1\n")
        args += ["--barcodes", barcodes]
    else:
        args += more
    ns = macs3_argparser.parse_args(
        ["callpeak"] + [str(a) for a in args] + ["--outdir", str(tmp_path),
                                                 "-n", "t", "--verbose", "0"])
    options = opt_validate_callpeak(ns)
    assert callpeak_cmd.load_frag_streams(options, ExitStack()) is None
    treat, control = callpeak_cmd.load_frag_files_options(options)
    assert not isinstance(treat, PEStream)


# ------------------------------------
# what callpeak leaves in the temporary directory
# ------------------------------------

def ungrouped(frags):
    """chr1 in two parts with the other chromosomes between them."""
    chr1 = [f for f in frags if f[0] == "chr1"]
    return chr1[:200] + [f for f in frags if f[0] != "chr1"] + chr1[200:]


class PeakDetectThatFails:
    def __init__(self, **kwargs):
        pass

    def call_peaks(self):
        raise RuntimeError("stopped while calling peaks")


@pytest.mark.parametrize("failure", ["no common chromosome",
                                     "control cannot be read",
                                     "ungrouped control cannot be read",
                                     "peak calling",
                                     "writing the output"])
def test_callpeak_that_fails_leaves_no_temporary_files(failure, tmp_path,
                                                       write_pe,
                                                       macs3_argparser,
                                                       monkeypatch):
    # The kept pileups must go when the call raises, not when the
    # interpreter exits: a process that calls callpeak again would fill
    # the temporary directory. Each failure comes after at least one
    # stream has files there.
    treat = synthetic_fragments(1)
    control = synthetic_fragments(2)
    raised = SystemExit
    if failure == "no common chromosome":
        treat = [f for f in treat if f[0] == "chr1"]
        control = [f for f in control if f[0] != "chr1"]
    elif failure == "control cannot be read":
        # an end before its start, after two chromosomes are in files
        control = control + [("chr3", 500, 400)]
    elif failure == "ungrouped control cannot be read":
        # the stream stops at the second part of chr1; the track that
        # then reads the file stops at its last line
        control = ungrouped(control) + [("chr1", 500, 400)]
    elif failure == "peak calling":
        monkeypatch.setattr(callpeak_cmd, "PeakDetect", PeakDetectThatFails)
        raised = RuntimeError
    else:
        raised = IsADirectoryError
    tempdir = tmp_path / "tmp"
    tempdir.mkdir()
    args = ["-f", "BEDPE", "-g", "300000", "--tempdir", tempdir,
            "-t", write_pe("BEDPE", "treat", treat),
            "-c", write_pe("BEDPE", "control", control)]
    for i in range(2):          # twice in one interpreter
        outdir = tmp_path / ("out%d" % i)
        if failure == "writing the output":
            (outdir / "t_peaks.xls").mkdir(parents=True)
        with pytest.raises(raised):
            run_callpeak(macs3_argparser, outdir, args, monkeypatch, True)
        assert os.listdir(tempdir) == []


@pytest.mark.parametrize("not_grouped", [None, "treatment", "control"])
def test_callpeak_that_succeeds_leaves_no_temporary_files(not_grouped,
                                                          tmp_path, write_pe,
                                                          macs3_argparser,
                                                          monkeypatch):
    # also when a file is not grouped by chromosome: its stream is given
    # up and the file is read into a track
    treat = synthetic_fragments(1)
    control = synthetic_fragments(2)
    if not_grouped == "treatment":
        treat = ungrouped(treat)
    elif not_grouped == "control":
        control = ungrouped(control)
    tempdir = tmp_path / "tmp"
    tempdir.mkdir()
    args = ["-f", "BEDPE", "-g", "300000", "--tempdir", tempdir,
            "-t", write_pe("BEDPE", "treat", treat),
            "-c", write_pe("BEDPE", "control", control)]
    loaded = run_callpeak(macs3_argparser, tmp_path / "out", args,
                          monkeypatch, True)
    if not_grouped == "treatment":
        assert loaded is None
    else:
        assert isinstance(loaded[0], PEStream)
        assert isinstance(loaded[1], PEStream) == (not_grouped is None)
    assert os.listdir(tempdir) == []
    assert "t_peaks.narrowPeak" in os.listdir(tmp_path / "out")
