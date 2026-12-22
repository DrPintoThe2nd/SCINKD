#!/usr/bin/env python3
"""Re-chunk a FASTA stream into fixed-size, fixed-width FASTA records.

Reads FASTA (or headerless sequence) on stdin, ignores the original headers,
and writes new records of --chromosome-size bases, wrapped at --line-width, to
stdout. Each record has a header made of a prefix and a "chromosome" number,
e.g. >split_chr001. The input is streamed, so the whole genome is never held in
memory (see "Memory use" below).

  * Reads the original multi-FASTA directly and skips header lines. Input
    line width does not matter; this script re-wraps the sequence.
  * Works on bytes instead of text, which is faster on large genomes.
  * --stats FILE writes a small key=value summary, and the script checks its
    own base accounting at the end and exits non-zero if it does not add up.
  * Sequence is simply concatenated across contigs and cut every
    --chromosome-size bases; k-mers that would span an original contig
    junction or a record cut are not treated specially.

Memory use
  Memory depends on two sizes, not on the size of the genome:

  * Input line length. The input is read one line at a time, and a line is
    read whole. While a line is being processed the script holds several
    copies of it (the raw line, the stripped line, and the copy appended to the
    buffer), so memory grows with the line length. For FASTA wrapped at 60-80
    columns this is negligible. If a contig is on a single line, the line is
    the whole contig and memory is a multiple of its length.
  * Record size (--chromosome-size). Sequence is buffered until a full record
    is available, then the record is copied several times while it is cut into
    lines and written, so memory grows with --chromosome-size.

  With wrapped input and the default 1 Mb records, the peak is on the order of
  15-20 MB. For very long input lines the amount depends on the data and the
  system; check the peak memory recorded in the timing report (python_peak_kb)
  and adjust the Slurm memory request accordingly.
"""

import argparse
import os
import sys


def write_record(out, header, seq, width):
    """Write one FASTA record with the sequence wrapped at `width` columns.
    Lines of a record are joined and written together.
    """
    out.write(header)
    out.write(b"\n")
    out.write(b"\n".join(seq[i:i + width] for i in range(0, len(seq), width)))
    out.write(b"\n")


def main():
    """Parse the command line, read FASTA from stdin, and write the re-chunked
    records to stdout (plus an optional stats file).
    """
    parser = argparse.ArgumentParser(
        description="Re-chunk FASTA into fixed-size records with new headers."
    )
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--chromosome-size", type=int, required=True)
    parser.add_argument("--line-width", type=int, default=80)
    parser.add_argument("--stats", help="write key=value summary to this file")
    args = parser.parse_args()

    size, width = args.chromosome_size, args.line_width
    if size <= 0:
        parser.error("--chromosome-size must be positive")
    if width <= 0:
        parser.error("--line-width must be positive")

    out = sys.stdout.buffer
    prefix = args.prefix.encode()

    # The buffer holds sequence that has been read but not yet written. Counters
    # below are only used for the end-of-run accounting check and the stats file.
    buf = bytearray()
    records = 0    # records written
    contigs = 0    # input headers seen
    bases_in = 0   # input bases
    written = 0    # sequence bases written

    for raw in sys.stdin.buffer:
        line = raw.strip()  # also removes \r and skips blank lines below

        if not line:
            continue

        # Header line (62 is '>'): the original header is discarded.
        if line[0] == 62:
            contigs += 1
            continue

        buf += line
        bases_in += len(line)

        # Write every full record in the buffer.
        while len(buf) >= size:
            records += 1
            chunk = bytes(buf[:size])
            del buf[:size]
            write_record(out, b">%s_chr%03d" % (prefix, records), chunk, width)
            written += size

    # Write the last, shorter record
    if buf:
        records += 1
        write_record(out, b">%s_chr%03d" % (prefix, records), bytes(buf), width)
        written += len(buf)

    out.flush()

    if records == 0:
        sys.exit("ERROR: no sequence found in input")

    # Self-check: every input base is written exactly once.
    if written != bases_in:
        sys.exit(f"ERROR: accounting mismatch: wrote {written}, read {bases_in}")

    # Summary read back by run_rechunk.sh (record and base counts)
    if args.stats:
        with open(args.stats, "w") as handle:
            handle.write(
                f"records={records}\ncontigs={contigs}\nbases_in={bases_in}\n"
                f"bases_written={written}\n"
                f"chromosome_size={size}\nline_width={width}\n"
            )


if __name__ == "__main__":
    try:
        main()
    except BrokenPipeError:
        # Python flushes stdout again at exit; point it at /dev/null so that
        # does not raise a second BrokenPipeError.
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        sys.exit(
            "ERROR: output pipe closed early, so the next stage (bgzip) exited. "
            "Look for its error message above; likely causes are a full "
            "scratch disk or the memory limit."
        )
