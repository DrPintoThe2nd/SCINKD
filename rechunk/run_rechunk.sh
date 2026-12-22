#!/usr/bin/env bash
#SBATCH --job-name=run_rechunk
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --gres=lscratch:100
#SBATCH --time=04:00:00
#SBATCH --output=run-rechunk-%j.out
#SBATCH --error=run-rechunk-%j.err

# Re-chunk a genome FASTA into fixed-size records, then bgzip it.
# Since large records can overwhelm Meryl, every record is capped at CHROMOSOME_SIZE
# bases with LINE_WIDTH bases per line. The original contig/chromosome
# boundaries are not preserved.
#
# Resource sizing:
#   CPUs:    Python is single-threaded; the rest go to bgzip decompression and compression.
#   Memory:  a few MB for bgzip, plus Python, which holds several copies of the
#            longest input line and of one output record (see rechunk_fasta.py).
#            For FASTA wrapped at 60-80 columns the default 4G is plenty. If
#            contigs are on a single line, memory grows with contig length, so
#            raise --mem and check python_peak_kb in the timing file (see README).
#   Compression: If disk space becomes a concern: raise BGZIP_LEVEL (try 2-4 first). 
#                If runtime grows, add CPUs or lower the level again.

set -euo pipefail

# Wall-clock start of the whole script, used for total_seconds in timing.txt
JOB_START=$(date +%s)

# ----------------------------------------------------------------------------
# Parameters (each can be overridden with an environment variable)
# ----------------------------------------------------------------------------

# Input FASTA: any gzip file or plain FASTA.
INPUT="${INPUT:-/data/senthilkumars2/Anniella_stebbinsi_HiFi_2024.asm.hic.hap1.fasta.gz}"

# SLURM_SUBMIT_DIR falls back to the current directory so the script can also
# be run outside Slurm. The Python script defaults to the submission directory.
SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
PYTHON_SCRIPT="${PYTHON_SCRIPT:-$SUBMIT_DIR/rechunk_fasta.py}"
JOB_ID="${SLURM_JOB_ID:-local$$}"

# Final outputs are copied to DURABLE_DIR, a job-specific folder inside
# DURABLE_ROOT (the submission directory by default).
DURABLE_ROOT="${DURABLE_ROOT:-$SUBMIT_DIR}"
DURABLE_DIR="${JOB_OUTPUT_DIR:-$DURABLE_ROOT/$JOB_ID}"

# Working files are written to WORKDIR, then copied to DURABLE_DIR. If WORKDIR
# is not set, a fresh temporary directory is created on node-local scratch
# ($LSCRATCH, or /lscratch/$SLURM_JOB_ID) or in $TMPDIR (default /tmp), and it
# is deleted when the script exits. A WORKDIR you set yourself is never deleted.
WORKDIR="${WORKDIR:-}"
OWN_WORKDIR=0

CHROMOSOME_SIZE="${CHROMOSOME_SIZE:-1000000}"  # bases per output record
LINE_WIDTH="${LINE_WIDTH:-80}"                 # bases per FASTA line
PREFIX="${PREFIX:-split}"                      # headers: >PREFIX_chr001, >PREFIX_chr002, ...

# Optional: re-read the output and cross-check it against the input.
# This reads the data several times and is slow, so it is off by default.
VALIDATE="${VALIDATE:-0}"

# CPUs to use: set CPUS (e.g. from a workflow manager's thread count), else
# the Slurm allocation, else 1.
CPUS="${CPUS:-${SLURM_CPUS_PER_TASK:-1}}"
# Python is the bottleneck of the stream, so bgzip decompression and
# compression do not each need every CPU.
DECOMP_THREADS="${DECOMP_THREADS:-$(( CPUS > 1 ? 2 : 1 ))}"
COMPRESS_THREADS="${COMPRESS_THREADS:-$(( CPUS > 3 ? CPUS - 2 : 1 ))}"

# bgzip compression level (1-9; bgzip's default is 6). On the Anniella genome,
# level 1 was ~5.7x faster than level 6 (9 s vs 52 s) but results in a ~18% larger file.
# Change this to trade speed for compression ratio.
BGZIP_LEVEL="${BGZIP_LEVEL:-1}"

# ----------------------------------------------------------------------------
# Check commands, files, and parameters
# ----------------------------------------------------------------------------

required=(bgzip python awk grep /usr/bin/time)
[[ "$VALIDATE" == "1" ]] && required+=(md5sum tr)
for command in "${required[@]}"; do
    command -v "$command" >/dev/null || {
        echo "ERROR: command not found: $command" >&2
        exit 1
    }
done

[[ -f "$INPUT" ]] || {
    echo "ERROR: input FASTA not found: $INPUT" >&2
    exit 1
}

[[ -f "$PYTHON_SCRIPT" ]] || {
    echo "ERROR: Python script not found: $PYTHON_SCRIPT" >&2
    echo "Set PYTHON_SCRIPT to the full path of rechunk_fasta.py." >&2
    exit 1
}

[[ "$VALIDATE" == "0" || "$VALIDATE" == "1" ]] || {
    echo "ERROR: VALIDATE must be 0 or 1" >&2
    exit 1
}

for var in CHROMOSOME_SIZE LINE_WIDTH; do
    [[ "${!var}" =~ ^[1-9][0-9]*$ ]] || {
        echo "ERROR: $var must be a positive integer" >&2
        exit 1
    }
done

# ----------------------------------------------------------------------------
# Output names: every output file starts with NAME, which defaults to
# <input stem>.split<CHROMOSOME_SIZE>. Set OUTPUT_NAME to choose it explicitly
# (e.g. from a workflow manager that needs exact output paths).
# ----------------------------------------------------------------------------

STEM="$(basename "$INPUT")"
STEM="${STEM%.gz}"; STEM="${STEM%.bgzip}"; STEM="${STEM%.bgz}"
STEM="${STEM%.fasta}"; STEM="${STEM%.fa}"; STEM="${STEM%.fna}"
NAME="${OUTPUT_NAME:-${STEM}.split${CHROMOSOME_SIZE}}"

if [[ -z "$WORKDIR" ]]; then
    if [[ -n "${LSCRATCH:-}" ]]; then
        scratch_base="$LSCRATCH"
    elif [[ -d "/lscratch/$JOB_ID" ]]; then
        scratch_base="/lscratch/$JOB_ID"
    else
        scratch_base="${TMPDIR:-/tmp}"
    fi
    WORKDIR="$(mktemp -d "$scratch_base/rechunk.XXXXXX")"
    OWN_WORKDIR=1
fi
mkdir -p "$WORKDIR"

# On any failure, report scratch usage and which stage exited non-zero
# (/usr/bin/time -v writes an "Exit status" line into each .time file).
# A WORKDIR created by this script is deleted on exit, as before.
on_exit() {
    local status=$?
    if [[ $status -ne 0 ]]; then
        echo "ERROR: failed with exit status $status" >&2
        df -h "$WORKDIR" >&2 || true
        du -sh "$WORKDIR" >&2 || true
        grep -H "Exit status" "$WORKDIR"/*.time >&2 2>/dev/null || true
    fi
    if [[ "$OWN_WORKDIR" == 1 ]]; then rm -rf "$WORKDIR"; fi
    return 0
}
trap on_exit EXIT

COMPRESSED="$WORKDIR/$NAME.fa.gz"
STATS="$WORKDIR/$NAME.stats"        # record/base counts written by the Python script
TIMING="$WORKDIR/$NAME.timing.txt"  # wall time and peak memory of the stream
STREAM_TIME="$WORKDIR/$NAME.stream.time"
DECOMP_TIME="$WORKDIR/$NAME.decompress.time"
PYTHON_TIME="$WORKDIR/$NAME.python.time"
COMPRESS_TIME="$WORKDIR/$NAME.compress.time"

if [[ -e "$COMPRESSED" ]]; then
    echo "ERROR: output already exists: $COMPRESSED" >&2
    echo "Choose another WORKDIR or remove the file deliberately." >&2
    exit 1
fi

echo "Input: $INPUT"
echo "Record size: $CHROMOSOME_SIZE (line width $LINE_WIDTH)"
echo "Validate: $VALIDATE"
echo "CPUs: $CPUS (decompress $DECOMP_THREADS, compress $COMPRESS_THREADS)"

# ----------------------------------------------------------------------------
# Stream: decompress | re-chunk (Python) | compress
# ----------------------------------------------------------------------------

# Write the input FASTA to stdout, decompressing it if needed. If a file name
# is given as the first argument, that program's peak memory is recorded in it
# (via /usr/bin/time -v).
emit_sequence() {
    local -a timer=()
    [[ -n "${1:-}" ]] && timer=(/usr/bin/time -v -o "$1")
    case "$INPUT" in
        *.gz|*.bgz|*.bgzip) ${timer[@]+"${timer[@]}"} bgzip -dc -@ "$DECOMP_THREADS" "$INPUT" ;;
        *)                  ${timer[@]+"${timer[@]}"} cat "$INPUT" ;;
    esac
}

# The Python script drops the original headers, writes new ones, cuts the
# sequence into CHROMOSOME_SIZE records wrapped at LINE_WIDTH, and writes STATS
# after checking its own base accounting.
#
# Each stage is wrapped in /usr/bin/time -v to record its exact peak memory
# (Slurm's MaxRSS does not capture this pipeline). The shell 'time' keyword
# times the whole stream and writes to stream.time; the pipeline's own error
# messages still go to the normal stderr.
echo "Re-chunking and compressing (streamed)"
exec 3>&2
SECONDS=0
TIMEFORMAT=$'real=%R\nuser=%U\nsys=%S'
{ time {
    emit_sequence "$DECOMP_TIME" \
        | /usr/bin/time -v -o "$PYTHON_TIME" python "$PYTHON_SCRIPT" \
            --prefix "$PREFIX" \
            --chromosome-size "$CHROMOSOME_SIZE" \
            --line-width "$LINE_WIDTH" \
            --stats "$STATS" \
        | /usr/bin/time -v -o "$COMPRESS_TIME" \
            bgzip -l "$BGZIP_LEVEL" -@ "$COMPRESS_THREADS" -c > "$COMPRESSED"
  } 2>&3
} 2> "$STREAM_TIME"
exec 3>&-
STREAM_SECONDS=$SECONDS

# ----------------------------------------------------------------------------
# Validation
# ----------------------------------------------------------------------------

# Checks that always run. 'pipefail' has already stopped the script if any stage
# of the stream failed, and the Python script exits with an error (before
# writing STATS) if its base counts do not add up. Here we only confirm that the
# stats file exists. The compressed file is not re-read here; the optional
# VALIDATE=1 block below does that.
[[ -s "$STATS" ]] || {
    echo "ERROR: stats file missing or empty: $STATS" >&2
    exit 1
}
cat "$STATS"

stat_value() { awk -F= -v key="$1" '$1 == key {print $2}' "$STATS"; }

# Reported at the end of the script
HEADER_COUNT="$(stat_value records)"
TOTAL_BP="$(stat_value bases_in)"

# Optional full validation (VALIDATE=1): re-reads INPUT and COMPRESSED.
VALIDATION_SECONDS=0   # stays 0 when VALIDATE=0
if [[ "$VALIDATE" == "1" ]]; then
    echo "Validating output"
    SECONDS=0

    # The checks are independent and read-only, so they run as background
    # jobs. Each is wrapped in ( ... ) & so that 'wait' returns the status of
    # the whole pipeline (honouring pipefail). Every job is waited on before
    # any failure is acted on, so all failing checks get reported.

    # 1. Record count, total bases, and maximum line length, in one pass.
    (
        bgzip -dc -@ "$DECOMP_THREADS" "$COMPRESSED" | awk \
            -v w="$LINE_WIDTH" -v records="$HEADER_COUNT" -v written="$(stat_value bases_written)" '
            /^>/ { h++; next }
            { total += length($0); if (length($0) > w) bad++ }
            END {
                if (h != records)     { print "ERROR: header count " h " != " records > "/dev/stderr"; exit 1 }
                if (total != written) { print "ERROR: base count " total " != " written > "/dev/stderr"; exit 1 }
                if (bad > 0)          { print "ERROR: " bad " lines exceed " w " bases" > "/dev/stderr"; exit 1 }
            }'
    ) &
    pid_counts=$!

    # 2. If seqkit is installed, check that it can parse the output.
    pid_seqkit=""
    if command -v seqkit >/dev/null; then
        ( bgzip -dc -@ "$DECOMP_THREADS" "$COMPRESSED" | seqkit seq -v > /dev/null ) &
        pid_seqkit=$!
    fi

    # 3 and 4. Compare input and output sequence, ignoring headers and line
    #    breaks, by md5 of each stream. The hashes are written to WORKDIR and
    #    compared after both jobs finish.
    ( emit_sequence | grep -v '^>' | tr -d '\r\n' | md5sum > "$WORKDIR/before.md5" ) &
    pid_before=$!
    ( bgzip -dc -@ "$DECOMP_THREADS" "$COMPRESSED" | grep -v '^>' | tr -d '\r\n' | md5sum > "$WORKDIR/after.md5" ) &
    pid_after=$!

    # 'cmd || ...' keeps 'set -e' from exiting at the first failure.
    validation_failed=0
    wait "$pid_counts" || { echo "ERROR: record count / base count / line width check failed" >&2; validation_failed=1; }
    if [[ -n "$pid_seqkit" ]]; then
        wait "$pid_seqkit" || { echo "ERROR: seqkit could not parse the output" >&2; validation_failed=1; }
    fi
    wait "$pid_before" || { echo "ERROR: could not hash the input sequence" >&2; validation_failed=1; }
    wait "$pid_after"  || { echo "ERROR: could not hash the output sequence" >&2; validation_failed=1; }

    if [[ "$validation_failed" -eq 0 ]] && ! cmp -s "$WORKDIR/before.md5" "$WORKDIR/after.md5"; then
        echo "ERROR: sequence differs between input and output" >&2
        validation_failed=1
    fi
    [[ "$validation_failed" -eq 0 ]] || exit 1

    echo "Validated: record count, base count, line width"
    [[ -z "$pid_seqkit" ]] || echo "Validated: seqkit parses the output"
    echo "Validated: sequence content identical to input"
    VALIDATION_SECONDS=$SECONDS
    echo "Validation took ${VALIDATION_SECONDS}s"
fi

# ----------------------------------------------------------------------------
# Outputs
# ----------------------------------------------------------------------------

# Largest "Maximum resident set size" (kB) in a /usr/bin/time -v report
peak_kb() { awk -F': *' '/Maximum resident set size/ {print $2}' "$1" 2>/dev/null || true; }

# timing.txt summarizes the run: total wall time from script start (includes the
# stream and validation, but not the final copy to DURABLE_DIR), validation_seconds
# (the optional VALIDATE=1 block; 0 when off), the stream's wall time (stream.time
# is the 'time' keyword's real/user/sys) and the peak memory of each stage.
# total is roughly stream + validation plus a few seconds of setup.
TOTAL_SECONDS=$(( $(date +%s) - JOB_START ))
{
    echo "total_seconds=$TOTAL_SECONDS"
    echo "validation_seconds=$VALIDATION_SECONDS"
    echo "rechunk_and_compress_seconds=$STREAM_SECONDS"
    cat "$STREAM_TIME"
    echo "decompress_peak_kb=$(peak_kb "$DECOMP_TIME")"
    echo "python_peak_kb=$(peak_kb "$PYTHON_TIME")"
    echo "compress_peak_kb=$(peak_kb "$COMPRESS_TIME")"
} > "$TIMING"

mkdir -p "$DURABLE_DIR"

echo "Scratch usage before copying results:"
du -sh "$WORKDIR"
df -h "$WORKDIR"

# stream.time is not copied: timing.txt already contains it.
outputs=("$COMPRESSED" "$STATS" "$TIMING" "$DECOMP_TIME" "$PYTHON_TIME" "$COMPRESS_TIME")
cp -a -- "${outputs[@]}" "$DURABLE_DIR/"

echo "Durable outputs and timing reports copied to: $DURABLE_DIR"

echo "Workflow completed successfully"
echo "FASTA records: $HEADER_COUNT"
echo "Total input bases: $TOTAL_BP"
