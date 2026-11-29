"""Paired-end fragments taken one chromosome at a time.

``callpeak`` reads a paired-end input (BAMPE, BEDPE or FRAG) into a
``PETrackI`` or ``PETrackII``, which holds every fragment until the peaks
are called. A ``PEStream`` stands in for that track when the fragments of
each chromosome come together in the input, as they do in every
coordinate-sorted file. It holds the fragments of the chromosomes in work
and no others.

The parser hands a ``PEStream`` the fragments in file order, as it hands
them to a track. A chromosome is complete when the next one starts. It
then goes through the track class itself: ``finalize``, ``filter_dup``,
``pileup_a_chromosome`` and ``pileup_a_chromosome_c``, the last two with
scale factor 1 and baseline 0. Those unscaled pileups are kept in files
of the temporary directory (``PileupStorage``) and the fragments are
released.

The scale factors and the genome background that ``PeakDetect`` works
out depend on the totals of the whole input, known after the last
chromosome. ``CallerFromAlignments`` then asks the stream for each
chromosome's pileups with them, as it asks a track, and gets the same
arrays: the kept values times the scale factor, raised to the baseline,
with equal neighbours merged where the track's sweep merges them.

A treatment keeps its fragment pileup and, without a control, its one
``--llocal`` window: about 16 to 19 bytes per fragment in those files. A
control keeps the pileup of each window it will be asked for, up to
three: about 90 bytes per fragment.

This code is free software; you can redistribute it and/or modify it
under the terms of the BSD License (see the file LICENSE included with
the distribution).
"""

import atexit
import os
import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from MACS3.Signal.CallerStorage import PileupStorage
from MACS3.Signal.PairedEndTrack import PETrackI, PETrackII
from MACS3.Signal.PileupV2 import over_two_pv_array
from MACS3.Utilities.Execution import resolve_execution_policy
from MACS3.Utilities.Threads import MIN_THREADED_SIZE

# A pileup file holds three arrays, [pos, treat, ctrl]; a kept pileup is
# two, [p, v], and this stands for the third.
_NO_ARRAY = np.empty(0, dtype="f4")


class NotGroupedError(ValueError):
    """A chromosome's fragments come in two parts with another chromosome
    between them, so the input cannot be taken one chromosome at a time."""


def rescale(pv: list, scale_factor, baseline_value, merge: bool) -> list:
    """Return the ``[p, v]`` a pileup sweep gives with ``scale_factor`` and
    ``baseline_value``, from the ``[p, v]`` it gives with 1 and 0.

    A sweep multiplies its sum, as a float32, by the float32 scale factor
    and raises the product to the baseline; so does this. ``merge`` is
    whether that sweep joins neighbours of equal value: the sweeps of
    count-weighted fragments (``PETrackII``) do, those of unit-weight
    fragments (``PETrackI``) keep every breakpoint.
    """
    p, v = pv
    scale = np.float32(scale_factor)
    floor = np.float32(baseline_value)
    if scale == 1 and floor <= 0:
        return [p, v]
    v = v * scale
    v[v < floor] = floor
    if merge and v.shape[0] > 1:
        keep = np.empty(v.shape[0], dtype=bool)
        np.not_equal(v[1:], v[:-1], out=keep[:-1])
        keep[-1] = True
        p = p[keep]
        v = v[keep]
    return [p, v]


class PEStream:
    """Stand-in for a paired-end track that keeps unscaled pileups, not
    fragments.

    Parameters
    ----------
    counted : bool
        The fragments carry counts and barcodes (FRAG input), so each
        chromosome goes through a ``PETrackII``; otherwise a ``PETrackI``.
    windows : list
        The window widths ``pileup_a_chromosome_c`` will be asked for, in
        order: the ``ds`` that ``PeakDetect`` passes to
        ``CallerFromAlignments``.
    max_dup : int, optional
        Cap on fragments with the same ends, applied to each chromosome
        as ``PETrackI.filter_dup`` applies it; negative for no cap.
    buffer_size : int, optional
        Buffer size of the track a chromosome is collected in.
    reference_lengths : dict, optional
        Chromosome lengths from a BAM header, which ``PETrackI`` needs
        for its windows.
    treatment : bool, optional
        Keep the fragment pileup that ``pileup_a_chromosome`` returns. A
        control, which is only asked for windows, is made with False.
    execution_policy, threads : optional
        The invocation's thread budget, as for a track. Half of it, rounded
        down, is the number of chromosomes piled up at a time on threads
        while the parser reads on. With a budget of one, and for a
        chromosome of fewer than ``MIN_THREADED_SIZE`` fragments, the
        pileup is done on the reading thread.

    Notes
    -----
    ``total``, ``length`` and ``average_template_length`` are those of
    the fragments as read until ``filter_dup`` is called, and those of the
    fragments kept afterwards, as a track's are.

    Examples
    --------
    .. code-block:: python

        from MACS3.IO.Parser import BAMPEParser
        from MACS3.Signal.PairedEndStream import PEStream

        parser = BAMPEParser("sorted.bam")
        stream = PEStream(False, [10000], max_dup=1,
                          reference_lengths=parser.get_references()[1])
        parser.build_petrack(petrack=stream)
        stream.finalize()
        stream.filter_dup(1)
        p, v = stream.pileup_a_chromosome(b"chr1")
        stream.destroy()
    """

    def __init__(self, counted: bool, windows: list, max_dup: int = -1,
                 buffer_size: int = 100000, *, reference_lengths=None,
                 treatment: bool = True, execution_policy=None,
                 threads=None):
        self.execution_policy = resolve_execution_policy(
            threads, execution_policy=execution_policy)
        self.counted = counted
        self.treatment = treatment
        self.windows = list(windows)
        self.max_dup = -1 if counted else max_dup
        self.buffer_size = buffer_size
        self.reference_lengths = reference_lengths or {}
        self.filtered = False
        self.read_total = 0
        self.read_length = 0
        self.kept_total = 0
        self.kept_length = 0
        self._counts = {}       # chromosome -> fragments kept
        # the fragment pileup of a treatment, then one for each window
        self._kept = [PileupStorage(self.execution_policy)
                      for _ in range(int(treatment) + len(self.windows))]
        self._barcodes = {}
        self._track = None      # the chromosome being read
        self._chrom = None
        self._seen = set()
        self._lock = threading.Lock()
        workers = self.execution_policy.threads // 2
        self._pool = ThreadPoolExecutor(workers) if workers else None
        self._free = threading.Semaphore(max(workers, 1))
        self._pending = []
        self._owner = os.getpid()
        atexit.register(self._destroy_at_exit)

    # ------------------------------------------------------------------
    # what a parser calls
    # ------------------------------------------------------------------
    def _track_of(self, chromosome: bytes):
        if chromosome != self._chrom:
            self._hand_over()
            if chromosome in self._seen:
                raise NotGroupedError(
                    "fragments of %s come again after another chromosome"
                    % chromosome.decode(errors="replace"))
            self._seen.add(chromosome)
            self._chrom = chromosome
            self._track = (PETrackII if self.counted else PETrackI)(
                buffer_size=self.buffer_size,
                execution_policy=self.execution_policy)
        return self._track

    def add_loc_arrays(self, chromosome: bytes, starts, *more):
        """Take a block of fragments of one chromosome, as
        ``PETrackI.add_loc_arrays`` or ``PETrackII.add_loc_arrays`` does."""
        if len(starts) > 0:
            self._track_of(chromosome).add_loc_arrays(chromosome, starts,
                                                      *more)

    def add_loc(self, chromosome: bytes, *fragment):
        """Take one fragment, as the track's ``add_loc`` does."""
        self._track_of(chromosome).add_loc(chromosome, *fragment)

    def barcode_id(self, barcode: bytes) -> int:
        """Return the id of ``barcode`` for ``add_loc_arrays``. The ids
        are not kept with the fragments."""
        return self._barcodes.setdefault(barcode, len(self._barcodes))

    def set_rlengths(self, rlengths: dict) -> bool:
        """Accepted from the parsers, which set the reference lengths
        after reading; the stream needs them from the start
        (``reference_lengths``)."""
        return True

    # ------------------------------------------------------------------
    # a complete chromosome
    # ------------------------------------------------------------------
    def _hand_over(self):
        track, chrom = self._track, self._chrom
        self._track = self._chrom = None
        if track is None:
            return
        if self._pool is None or track.size[chrom] < MIN_THREADED_SIZE:
            # as for a track: a chromosome this small is done sooner here
            # than the GIL is handed to another thread
            self._pile_up(track, chrom)
            return
        self._raise_failed()
        self._free.acquire()    # waits while enough chromosomes are in work
        self._pending.append(self._pool.submit(self._pile_up_on_thread,
                                               track, chrom))

    def _raise_failed(self):
        pending = []
        for future in self._pending:
            if future.done():
                future.result()
            else:
                pending.append(future)
        self._pending = pending

    def _pile_up_on_thread(self, track, chrom: bytes):
        try:
            self._pile_up(track, chrom)
        finally:
            self._free.release()

    def _pile_up(self, track, chrom: bytes):
        """Sort, cap and pile up one chromosome with the track's own
        methods, keep the pileups and release the fragments."""
        n = 0
        track.set_rlengths(self.reference_lengths)
        track.finalize()
        read_total, read_length = track.total, track.length
        kept_total = kept_length = 0
        if chrom in track.locations:
            if self.max_dup >= 0:
                track.filter_dup(self.max_dup)
            n = track.locations[chrom].shape[0]
            kept_total, kept_length = track.total, track.length
            pileups = []
            if self.treatment:
                pileups.append(track.pileup_a_chromosome(chrom, 1.0, 0.0))
            for d in self.windows:
                pileups.append(track.pileup_a_chromosome_c(chrom, [d], [1.0],
                                                           0.0))
            track.destroy()
            for storage, (p, v) in zip(self._kept, pileups):
                with self._lock:
                    storage.ensure()
                storage.write(chrom, [p, v, _NO_ARRAY])
                if chrom not in storage.files:
                    raise OSError("cannot keep the pileup of %s in the "
                                  "temporary directory"
                                  % chrom.decode(errors="replace"))
        with self._lock:
            self.read_total += read_total
            self.read_length += read_length
            self.kept_total += kept_total
            self.kept_length += kept_length
            if n:
                self._counts[chrom] = n

    def _kept_pileup(self, k: int, chrom: bytes) -> list:
        arrays = self._kept[k].read(chrom)
        if arrays is None:
            raise OSError("cannot read back the pileup of %s from the "
                          "temporary directory"
                          % chrom.decode(errors="replace"))
        return arrays[:2]

    # ------------------------------------------------------------------
    # what callpeak, PeakDetect and CallerFromAlignments call
    # ------------------------------------------------------------------
    def finalize(self):
        """Pile up the last chromosome and wait for those in work. The
        totals are complete afterwards."""
        self._hand_over()
        if self._pool is not None:
            self._pool.shutdown(wait=True)
            self._pool = None
        self._raise_failed()

    @property
    def total(self) -> int:
        return self.kept_total if self.filtered else self.read_total

    @property
    def length(self) -> int:
        return self.kept_length if self.filtered else self.read_length

    @property
    def average_template_length(self) -> float:
        # The float32 a track holds: finalize divides in single
        # precision, filter_dup in double.
        if self.total == 0:
            return 0.0
        if self.filtered:
            return float(np.float32(self.kept_length / self.kept_total))
        return float(np.float32(self.read_length) /
                     np.float32(self.read_total))

    @property
    def kept_average_template_length(self) -> float:
        """``average_template_length`` as it is once ``filter_dup`` has
        been called with the stream's cap, whether or not it has been:
        what the windows of a control read next depend on."""
        if self.max_dup < 0 or self.kept_total == 0:
            return self.average_template_length
        return float(np.float32(self.kept_length / self.kept_total))

    def filter_dup(self, maxnum: int = -1):
        """Report the fragments kept under the duplicate cap from here on.

        The cap is applied to each chromosome on the way in, so
        ``maxnum`` must be the ``max_dup`` the stream was made with.
        """
        if maxnum < 0:
            return
        if maxnum != self.max_dup:
            raise ValueError("the stream was read with a duplicate cap of "
                             "%d, not %d" % (self.max_dup, maxnum))
        self.filtered = True

    def get_chr_names(self) -> set:
        """Return the names of the chromosomes that have fragments."""
        return set(self._counts)

    def n_locations(self, chrom: bytes) -> int:
        """Return the number of fragments kept on ``chrom``."""
        return self._counts.get(chrom, 0)

    def pileup_a_chromosome(self, chrom: bytes, scale_factor=1.0,
                            baseline_value=0.0) -> list:
        """Return what the track's ``pileup_a_chromosome`` returns."""
        if not self.treatment:
            raise ValueError("the stream of a control keeps no fragment "
                             "pileup")
        return rescale(self._kept_pileup(0, chrom), scale_factor,
                       baseline_value, self.counted)

    def pileup_a_chromosome_c(self, chrom: bytes, ds: list,
                              scale_factor_s: list,
                              baseline_value=0.0) -> list:
        """Return what the track's ``pileup_a_chromosome_c`` returns:
        the maximum over the windows ``ds``, each scaled and raised to
        the baseline. ``ds`` must be the ``windows`` the stream was made
        with."""
        prev_pileup = None

        if list(ds) != self.windows:
            raise ValueError("the stream kept the windows %s, not %s"
                             % (self.windows, list(ds)))
        assert len(ds) == len(scale_factor_s), \
            "ds and scale_factor_s must have the same length!"
        for i in range(len(scale_factor_s)):
            tmp_pileup = rescale(
                self._kept_pileup(int(self.treatment) + i, chrom),
                scale_factor_s[i], baseline_value, self.counted)
            if prev_pileup:
                prev_pileup = over_two_pv_array(prev_pileup, tmp_pileup,
                                                func="max")
            else:
                prev_pileup = tmp_pileup
        return prev_pileup

    def destroy(self):
        """Remove the kept pileups; safe to call again. Call it after the
        peak caller's workers have finished."""
        if self._pool is not None:
            self._pool.shutdown(wait=True, cancel_futures=True)
            self._pool = None
        for storage in self._kept:
            storage.destroy()
        self._track = self._chrom = None
        atexit.unregister(self._destroy_at_exit)

    def _destroy_at_exit(self):
        if self._owner == os.getpid():
            self.destroy()
