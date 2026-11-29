# Time-stamp: <2025-07-24 12:10:27 Tao Liu>

"""Description: MACS 3 call peak main executable

This code is free software; you can redistribute it and/or modify it
under the terms of the BSD License (see the file LICENSE included with
the distribution).
"""

# ------------------------------------
# python modules
# ------------------------------------

import sys
from contextlib import ExitStack
from math import ceil
from time import strftime
import tempfile

# ------------------------------------
# MACS3 python modules
# ------------------------------------
from MACS3.Utilities.Chromosome import check_chromosome_names
from MACS3.Utilities.Constants import MACS_VERSION, MAX_PAIRNUM
from MACS3.Utilities.Track import require_nonempty_track
from MACS3.Utilities.OptValidator import validate_execution_options
from MACS3.Utilities.OptValidator import opt_validate_callpeak
from MACS3.Signal.Prob import binomial_cdf_inv
from MACS3.Signal.PeakModel import PeakModel, NotEnoughPairsException
from MACS3.Signal.PeakDetect import PeakDetect
from MACS3.Signal.PairedEndStream import PEStream, NotGroupedError
from MACS3.IO.OutputWriter import model2r_script

# ------------------------------------
# Main function
# ------------------------------------


def check_names(treat, control, error_stream):
    """check common chromosome names"""
    check_chromosome_names(treat.get_chr_names(), control.get_chr_names(),
                           error_stream)


def run(args):
    """The Main function/pipeline for MACS.

    """
    # Parse options...
    options = opt_validate_callpeak(args)
    try:
        # the temporary files of a stream are removed when the run ends,
        # also when it ends with an error
        with ExitStack() as cleanup:
            _run(options, cleanup)
    except ValueError as exc:
        options.error("%s", exc)
        sys.exit(1)


def _run(options, cleanup):
    """Run with validated command-line options. ``cleanup`` is the
    ``ExitStack`` that removes what the run leaves in the temporary
    directory."""
    options.info(options.execution_policy.describe())
    options.debug("CPU limits: %s; detection notes: %s",
                  options.execution_policy.availability.limits,
                  options.execution_policy.availability.notes)
    # end of parsing commandline options
    info = options.info
    warn = options.warn
    debug = options.debug
    error = options.error

    # 0 output arguments
    info("\n"+options.argtxt)
    options.PE_MODE = options.format in ('BAMPE', 'BEDPE', 'FRAG')
    if options.PE_MODE:
        tag = 'fragment'        # call things fragments not tags
    else:
        tag = 'tag'

    tempfile.tempdir = options.tempdir

    # 1 Read tag files
    info("#1 read %s files...", tag)
    if options.PE_MODE:
        # one chromosome at a time when the input and the options allow
        # it, otherwise every fragment in memory
        (treat, control) = (load_frag_streams(options, cleanup) or
                            load_frag_files_options(options))
    else:
        (treat, control) = load_tag_files_options(options)
    require_nonempty_track(treat, options.format, "treatment")
    if control is not None:
        require_nonempty_track(control, options.format, "control")
        check_names(treat, control, error)

    info("#1 %s size = %.1f", tag, options.tsize)
    tagsinfo = "# %s size is determined as %d bps\n" % (tag, options.tsize)

    t0 = treat.total
    tagsinfo += "# total %ss in treatment: %d\n" % (tag, t0)
    info("#1  total %ss in treatment: %d", tag, t0)

    # subset of fragments for FRAG format and given barcodes
    if options.format == "FRAG" and options.barcodefile:
        info("#1 extract fragments with given barcodes")
        barcodes_set = set()
        with open(options.barcodefile, "r") as bfhd:
            for l in bfhd:
                barcodes_set.add(l.rstrip().encode())
        treat = treat.subset(barcodes_set)
        require_nonempty_track(treat, options.format, "treatment after barcode selection")
        info("#   extracted %d fragments in treatment", treat.total)
        if control is not None:
            control = control.subset(barcodes_set)
            require_nonempty_track(control, options.format, "control after barcode selection")
            info("#   extracted %d fragments in control", control.total)

    # handle duplicates
    if options.keepduplicates != "all":
        if options.keepduplicates == "auto":
            info("#1 calculate max duplicate %ss in single position based on binomial distribution...", tag)
            treatment_max_dup_tags = cal_max_dup_tags(options.gsize, t0)
            info("#1  max_dup_tags based on binomial = %d" % (treatment_max_dup_tags))
        else:
            info("#1 user defined the maximum %ss...", tag)
            treatment_max_dup_tags = int(options.keepduplicates)
        if options.PE_MODE:
            info("#1 filter out redundant fragments by allowing at most %d identical fragment(s)", treatment_max_dup_tags)
        else:
            info("#1 filter out redundant tags at the same location and the same strand by allowing at most %d tag(s)", treatment_max_dup_tags)

        treat.filter_dup(treatment_max_dup_tags)
        t1 = treat.total
        require_nonempty_track(treat, options.format, "treatment after duplicate filtering")
        info("#1  %ss after filtering in treatment: %d", tag, t1)
        tagsinfo += "# %ss after filtering in treatment: %d\n" % (tag, t1)
        if options.PE_MODE:
            tagsinfo += "# maximum duplicate fragments in treatment = %d\n" % (treatment_max_dup_tags)
        else:
            tagsinfo += "# maximum duplicate tags at the same position in treatment = %d\n" % (treatment_max_dup_tags)
        info("#1  Redundant rate of treatment: %.2f", float(t0 - t1) / t0)
        tagsinfo += "# Redundant rate in treatment: %.2f\n" % (float(t0-t1)/t0)
    else:
        t1 = t0

    if control is not None:
        c0 = control.total
        tagsinfo += "# total %ss in control: %d\n" % (tag, c0)
        info("#1  total %ss in control: %d", tag, c0)

        if options.keepduplicates != "all":
            if options.keepduplicates == "auto":
                info("#1  for control, calculate max duplicate %ss in single position based on binomial distribution...", tag)
                control_max_dup_tags = cal_max_dup_tags(options.gsize, c0)
                info("#1  max_dup_tags based on binomial = %d" % (control_max_dup_tags))
            else:
                info("#1 user defined the maximum %ss...", tag)
                control_max_dup_tags = int(options.keepduplicates)
            if options.PE_MODE:
                info("#1 filter out redundant fragments by allowing at most %d identical fragment(s)", control_max_dup_tags)
            else:
                info("#1 filter out redundant tags at the same location and the same strand by allowing at most %d tag(s)", control_max_dup_tags)
            control.filter_dup(control_max_dup_tags)
            #control.separate_dups(treatment_max_dup_tags) # changed 5-29; changed back since we don't need to call addbackdup+refinepeak anymore
            c1 = control.total
            require_nonempty_track(control, options.format, "control after duplicate filtering")

            info("#1  %ss after filtering in control: %d", tag, c1)
            tagsinfo += "# %ss after filtering in control: %d\n" % (tag, c1)
            if options.PE_MODE:
                tagsinfo += "# maximum duplicate fragments in control = %d\n" % (control_max_dup_tags)
            else:
                tagsinfo += "# maximum duplicate tags at the same position in control = %d\n" % (control_max_dup_tags)

            info("#1  Redundant rate of control: %.2f" % (float(c0-c1)/c0))
            tagsinfo += "# Redundant rate in control: %.2f\n" % (float(c0-c1)/c0)
        else:
            c1 = c0
    info("#1 finished!")

    # 2 Build Model
    info("#2 Build Peak Model...")

    if options.nomodel:
        info("#2 Skipped...")
        if options.PE_MODE:
            options.d = options.tsize
        else:
            options.d = options.extsize
            info("#2 Use %d as fragment length" % (options.d))
        if options.shift > 0:
            info("#2 Sequencing ends will be shifted towards 3' by %d bp(s)" % options.shift)
        elif options.shift < 0:
            info("#2 Sequencing ends will be shifted towards 5' by %d bp(s)" % (options.shift * -1))
        options.scanwindow=2*options.d  # remove the effect of --bw
    else:
        peakmodel = PeakModel(treatment=treat,
                              max_pairnum=MAX_PAIRNUM,
                              opt=options,
                              execution_policy=options.execution_policy
                              )
        try:
            peakmodel.build()
            info("#2 finished!")
            debug("#2  Summary Model:")
            debug("#2   min_tags: %d" % (peakmodel.min_tags))
            debug("#2   d: %d" % (peakmodel.d))
            debug("#2   scan_window: %d" % (peakmodel.scan_window))
            info("#2 predicted fragment length is %d bps" % peakmodel.d)
            info("#2 alternative fragment length(s) may be %s bps" % ','.join(map(str, peakmodel.alternative_d)))
            info("#2.2 Generate R script for model : %s" % (options.modelR))
            model2r_script(peakmodel, options.modelR, options.name)
            options.d = peakmodel.d
            options.scanwindow = 2*options.d
            if options.d <= 2*options.tsize:
                warn("#2 Since the d (%.0f) calculated from paired-peaks are smaller than 2*tag length, it may be influenced by unknown sequencing problem!" % (options.d))
                if options.onauto:
                    options.d = options.extsize
                    options.scanwindow = 2 * options.d
                    warn("#2 MACS will use %d as EXTSIZE/fragment length d. NOTE: if the d calculated is still acceptable, please do not use --fix-bimodal option!" % (options.d))
                else:
                    warn("#2 You may need to consider one of the other alternative d(s): %s" %  ','.join(map(str,peakmodel.alternative_d)))
                    warn("#2 You can restart the process with --nomodel --extsize XXX with your choice or an arbitrary number. Nontheless, MACS will continute computing.")

        except NotEnoughPairsException:
            if not options.onauto:
                sys.exit(1)
            warn("#2 Skipped...")
            options.d = options.extsize
            options.scanwindow = 2 * options.d
            warn("#2 Since --fix-bimodal is set, MACS will use %d as fragment length" % (options.d))

    # 3 Call Peaks
    info("#3 Call peaks...")
    if options.nolambda:
        info("# local lambda is disabled!")

    if control and options.PE_MODE:
        c1 = c1 * 2             # in PE_MODE, PE data has to be doubled since both ends will be counted for calculating background noise.

    # decide the scaling to balance the depth between treatment and control
    if control:
        if options.downsample:
            # use random sampling to balance treatment and control
            info("#3 User prefers to use random sampling instead of linear scaling.")
            if t1 > c1:
                info("#3 MACS is random sampling treatment %ss...", tag)
                if options.seed < 0:
                    warn("#3 Your results may not be reproducible due to the random sampling!")
                else:
                    info("#3 Random seed (%d) is used." % options.seed)
                treat.sample_num(c1, options.seed)
                info("#3 %d Tags from treatment are kept", treat.total)
            elif c1 > t1:
                info("#3 MACS is random sampling control %ss...", tag)
                if options.seed < 0:
                    warn("#3 Your results may not be reproducible due to the random sampling!")
                else:
                    info("#3 Random seed (%d) is used." % options.seed)
                control.sample_num(t1, options.seed)
                info("#3 %d %ss from control are kept", control.total, tag)
            # set options.tocontrol although it would;t matter now
            options.tocontrol = False
        else:
            if options.scaleto == "large":
                if t1 > c1:
                    # treatment has more tags than control, since tolarge is
                    # true, we will scale control to treatment.
                    options.tocontrol = False
                else:
                    # treatment has less tags than control, since tolarge is
                    # true, we will scale treatment to control.
                    options.tocontrol = True
            else:
                if t1 > c1:
                    # treatment has more tags than control, since tolarge is
                    # false, we will scale treatment to control.
                    options.tocontrol = True
                else:
                    # treatment has less tags than control, since tolarge is
                    # false, we will scale control to treatment.
                    options.tocontrol = False

    peakdetect = PeakDetect(treat=treat,
                            control=control,
                            opt=options
                            )
    peakdetect.call_peaks()

    # filter out low FE peaks
    peakdetect.peaks.filter_fc(fc_low=options.fecutoff)

    #4 output
    #4.1 peaks in XLS
    info("#4 Write output xls file... %s" % (options.peakxls))
    ofhd_xls = open(options.peakxls, "w")
    ofhd_xls.write("# This file is generated by MACS version %s\n" % (MACS_VERSION))
    ofhd_xls.write(options.argtxt+"\n")
    ofhd_xls.write(tagsinfo)
    if options.shift > 0:
        ofhd_xls.write("# Sequencing ends will be shifted towards 3' by %d bp(s)\n" % (options.shift))
    elif options.shift < 0:
        ofhd_xls.write("# Sequencing ends will be shifted towards 5' by %d bp(s)\n" % (options.shift * -1))

    ofhd_xls.write("# d = %d\n" % (options.d))
    if control and not options.nolambda and (
            peakdetect.sregion != options.smalllocal or
            peakdetect.lregion != options.largelocal):
        ofhd_xls.write("# Effective local windows: slocal=%d, llocal=%d\n" %
                       (peakdetect.sregion, peakdetect.lregion))
    try:
        ofhd_xls.write("# alternative fragment length(s) may be %s bps\n" % ','.join(map(str,peakmodel.alternative_d)))
    except:
        # when --nomodel is used, there is no peakmodel object. Simply skip this line.
        pass
    if options.nolambda:
        ofhd_xls.write("# local lambda is disabled!\n")
    # pass write method so we can print too, and include name
    peakdetect.peaks.write_to_xls(ofhd_xls, name=options.name.encode())
    ofhd_xls.close()

    #4.2 peaks in BED
    if options.log_pvalue is not None:
        score_column = "pscore"
    elif options.log_qvalue is not None:
        score_column = "qscore"
    # 4.2 peaks in narrowPeak
    if not options.broad:
        info("#4 Write peak in narrowPeak format file... %s" % (options.peakNarrowPeak))
        ofhd_bed = open(options.peakNarrowPeak, "w")
        peakdetect.peaks.write_to_narrowPeak(ofhd_bed, name_prefix=b"%s_peak_", name=options.name.encode(), score_column=score_column, trackline=options.trackline)
        ofhd_bed.close()
        # 4.2-2 summits in BED
        info("#4 Write summits bed file... %s" % (options.summitbed))
        ofhd_summits = open(options.summitbed, "w")
        peakdetect.peaks.write_to_summit_bed(ofhd_summits,
                                             name_prefix="%s_peak_".encode(),
                                             name=options.name.encode(),
                                             description=("Summits for %s (Made with MACS v3, "
                                                          + strftime("%x") +
                                                          ")").encode(),
                                             score_column=score_column,
                                             trackline=options.trackline)
        ofhd_summits.close()
    # 4.2 broad peaks in bed12 or gappedPeak
    else:
        info("#4 Write broad peak in broadPeak format file... %s" % (options.peakBroadPeak))
        ofhd_bed = open(options.peakBroadPeak, "w")
        peakdetect.peaks.write_to_broadPeak(ofhd_bed, name_prefix=b"%s_peak_", name=options.name.encode(), description=options.name.encode(), score_column=score_column, trackline=options.trackline)
        ofhd_bed.close()
        info("#4 Write broad peak in bed12/gappedPeak format file... %s" % (options.peakGappedPeak))
        ofhd_bed = open(options.peakGappedPeak, "w")
        peakdetect.peaks.write_to_gappedPeak(ofhd_bed, name_prefix=b"%s_peak_", name=options.name.encode(), description=options.name.encode(), score_column=score_column, trackline=options.trackline)
        ofhd_bed.close()

    info("Done!")


def cal_max_dup_tags(genome_size, tags_number, p=1e-5):
    """Calculate the maximum duplicated tag number based on genome
    size, total tag number and a p-value based on binomial
    distribution. Brute force algorithm to calculate reverse CDF no
    more than MAX_LAMBDA(100000).

    """
    return binomial_cdf_inv(1-p, tags_number, 1.0/genome_size)


def load_frag_files_options(options):
    """From the options, load treatment fragments and control fragments (if available).

    """
    validate_execution_options(options)
    options.info("#1 read treatment fragments...")

    tp = options.parser(options.tfile[0], buffer_size=options.buffer_size,
                        execution_policy=options.execution_policy)
    if options.format == "FRAG" and options.maxcount:
        treat = tp.build_petrack(max_count=options.maxcount)
    else:
        treat = tp.build_petrack()
    if len(options.tfile) > 1:
        # multiple input
        for tfile in options.tfile[1:]:
            tp = options.parser(tfile, buffer_size=options.buffer_size,
                        execution_policy=options.execution_policy)
            if options.format == "FRAG" and options.maxcount:
                treat = tp.append_petrack(treat, max_count=options.maxcount)
            else:
                treat = tp.append_petrack(treat)
    treat.finalize()

    options.tsize = tp.d
    if options.cfile:
        options.info("#1.2 read input fragments...")
        cp = options.parser(options.cfile[0], buffer_size=options.buffer_size,
                        execution_policy=options.execution_policy)
        if options.format == "FRAG" and options.maxcount:
            control = cp.build_petrack(max_count=options.maxcount)
        else:
            control = cp.build_petrack()
        control_d = cp.d
        if len(options.cfile) > 1:
            # multiple input
            for cfile in options.cfile[1:]:
                cp = options.parser(cfile, buffer_size=options.buffer_size,
                        execution_policy=options.execution_policy)
                if options.format == "FRAG" and options.maxcount:
                    control = cp.append_petrack(control, max_count=options.maxcount)
                else:
                    control = cp.append_petrack(control)
        control.finalize()
    else:
        control = None
    options.info("#1 mean fragment size is determined as %.1f bp from treatment" % options.tsize)
    if control is not None:
        options.info("#1 note: mean fragment size in control is %.1f bp -- value ignored" % control_d)
    return (treat, control)


def stream_windows(options, treat):
    """The window widths PeakDetect will ask of a paired-end control
    read after ``treat``, in its order: the fragment size, ``--slocal``
    and ``--llocal``, the last two raised to the mean fragment length of
    the treatment, after its duplicate cap, where they are below it."""
    if options.nolambda:
        return []
    d = treat.kept_average_template_length
    slocal = options.smalllocal
    llocal = options.largelocal
    if slocal and slocal < d:
        slocal = ceil(d)
    if llocal and llocal < d:
        llocal = ceil(d)
    windows = [options.tsize]
    if slocal:
        windows.append(slocal)
    if llocal and llocal > slocal:
        windows.append(llocal)
    return windows


def load_frag_stream(options, filename, treatment, windows, cleanup):
    """Read one paired-end file chromosome by chromosome into a
    ``PEStream``; returns it and the mean fragment size of the file.
    ``cleanup`` destroys the stream when the run ends."""
    parser = options.parser(filename, buffer_size=options.buffer_size,
                            execution_policy=options.execution_policy)
    stream = PEStream(
        options.format == "FRAG", windows,
        max_dup=(-1 if options.keepduplicates == "all"
                 else int(options.keepduplicates)),
        buffer_size=options.buffer_size,
        reference_lengths=(parser.get_references()[1]
                           if options.format == "BAMPE" else None),
        treatment=treatment, execution_policy=options.execution_policy)
    cleanup.callback(stream.destroy)
    try:
        if options.format == "FRAG" and options.maxcount:
            parser.build_petrack(max_count=options.maxcount, petrack=stream)
        else:
            parser.build_petrack(petrack=stream)
        stream.finalize()
    except BaseException:
        # at once, not at the end of the run: a file that is not grouped
        # by chromosome is read again into a track
        stream.destroy()
        raise
    return stream, parser.d


def load_frag_streams(options, cleanup):
    """What ``load_frag_files_options`` does, with each file taken one
    chromosome at a time (``PEStream``), so that only the fragments of
    the chromosomes in work are in memory. Each stream is destroyed
    when ``cleanup``, an ``ExitStack``, is closed.

    Returns None, for the caller to use ``load_frag_files_options``, when
    the options need every fragment at once: several files for the
    treatment or the control, ``--keep-dup auto``, ``--down-sample`` or
    barcode selection. Also when the treatment turns out not to be
    grouped by chromosome; it is then read a second time. A control
    that is not grouped by chromosome is read a second time into a
    track, beside the treatment's stream.
    """
    validate_execution_options(options)
    if (len(options.tfile) > 1 or (options.cfile and len(options.cfile) > 1)
            or options.keepduplicates == "auto" or options.downsample
            or (options.format == "FRAG" and options.barcodefile)):
        return None
    options.info("#1 read treatment fragments...")
    if options.cfile or options.nolambda or not options.largelocal:
        windows = []
    else:
        # without a control the treatment gives its own local lambda
        windows = [options.largelocal]
    try:
        treat, options.tsize = load_frag_stream(options, options.tfile[0],
                                                True, windows, cleanup)
    except NotGroupedError as error:
        options.info("#1 the treatment is not grouped by chromosome (%s); "
                     "reading every fragment into memory" % error)
        return None
    control = None
    if options.cfile:
        options.info("#1.2 read input fragments...")
        try:
            control, control_d = load_frag_stream(
                options, options.cfile[0], False,
                stream_windows(options, treat), cleanup)
        except NotGroupedError as error:
            options.info("#1.2 the control is not grouped by chromosome "
                         "(%s); reading its fragments into memory" % error)
            cp = options.parser(options.cfile[0],
                                buffer_size=options.buffer_size,
                                execution_policy=options.execution_policy)
            if options.format == "FRAG" and options.maxcount:
                control = cp.build_petrack(max_count=options.maxcount)
            else:
                control = cp.build_petrack()
            control.finalize()
            control_d = cp.d
    options.info("#1 taken one chromosome at a time; the pileups wait in %s"
                 % tempfile.gettempdir())
    options.info("#1 mean fragment size is determined as %.1f bp from treatment" % options.tsize)
    if control is not None:
        options.info("#1 note: mean fragment size in control is %.1f bp -- value ignored" % control_d)
    return (treat, control)


def load_tag_files_options(options):
    """From the options, load treatment tags and control tags (if available).

    """
    validate_execution_options(options)
    options.info("#1 read treatment tags...")
    tp = options.parser(options.tfile[0], buffer_size=options.buffer_size,
                        execution_policy=options.execution_policy)
    if not options.tsize:           # override tsize if user specified --tsize
        ttsize = tp.tsize()
        options.tsize = ttsize
    treat = tp.build_fwtrack()
    if len(options.tfile) > 1:
        # multiple input
        for tfile in options.tfile[1:]:
            tp = options.parser(tfile, buffer_size=options.buffer_size,
                        execution_policy=options.execution_policy)
            treat = tp.append_fwtrack(treat)
    treat.finalize()

    if options.cfile:
        options.info("#1.2 read input tags...")
        control = options.parser(options.cfile[0], buffer_size=options.buffer_size,
                        execution_policy=options.execution_policy).build_fwtrack()
        if len(options.cfile) > 1:
            # multiple input
            for cfile in options.cfile[1:]:
                cp = options.parser(cfile, buffer_size=options.buffer_size,
                        execution_policy=options.execution_policy)
                control = cp.append_fwtrack(control)
        control.finalize()
    else:
        control = None
    options.info("#1 tag size is determined as %d bps" % options.tsize)
    return (treat, control)
