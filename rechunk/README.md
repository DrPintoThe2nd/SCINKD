# FASTA re-chunking

This workflow:

- Decompresses the input FASTA in small blocks
- Re-chunks it into uniform records of `CHROMOSOME_SIZE` bases, with `LINE_WIDTH` bases per line
- Re-compresses the result with bgzip

Every record is capped at a fixed size to avoid large input sequences
overwhelming Meryl. Original contig/chromosome boundaries are not preserved.

The sequence is **streamed** from input to compressed output:

```text
decompress input | rechunk_fasta.py | bgzip > genome.split1000000.fa.gz
```

No uncompressed copy of the genome is ever written. The whole input is
processed.

## Project files and inputs

Keep these files together in one directory:

- `run_rechunk.sh` — Slurm batch script.
- `rechunk_fasta.py` — reads FASTA on stdin, drops the original headers, and
  writes fixed-size, fixed-width records with new headers.
- `environment.yml` — Conda/Mamba environment (`splitting_env`).

The default input is:

```text
/data/senthilkumars2/Anniella_stebbinsi_HiFi_2024.asm.hic.hap1.fasta.gz
```

Change the `INPUT` default in the script or pass it at submission. The input
can be any gzip file (or plain FASTA); no index is needed.

## Setup and job submission

1. Connect to Biowulf and start an interactive session.
2. Initialize Conda/Mamba using your account's setup, e.g. `source myconda`.
3. `cd` to the directory containing the scripts. The script looks for
   `rechunk_fasta.py` here and writes durable output here by default.
4. Create and activate the environment:

   ```bash
   mamba env create -f environment.yml
   mamba activate splitting_env
   ```

5. Submit:

   ```bash
   sbatch run_rechunk.sh
   ```

Examples:

```bash
# Custom input
sbatch --export=ALL,INPUT=/path/to/genome.fasta.gz run_rechunk.sh

# 2 Mb records
sbatch --export=ALL,INPUT=/path/to/genome.fasta.gz,CHROMOSOME_SIZE=2000000 \
  run_rechunk.sh

# Full validation pass
sbatch --export=ALL,INPUT=/path/to/genome.fasta.gz,VALIDATE=1 \
  run_rechunk.sh
```

## Options

| Variable | Default | Description |
|---|---:|---|
| `INPUT` | Anniella assembly | Input FASTA (`.gz`/`.bgz` or plain) |
| `CHROMOSOME_SIZE` | 1,000,000 | Bases per output record |
| `LINE_WIDTH` | 80 | FASTA line width |
| `PREFIX` | `split` | Headers are `>PREFIX_chr001`, `>PREFIX_chr002`, ... |
| `VALIDATE` | 0 | `1` = re-read the output and cross-check it |
| `CPUS` | `$SLURM_CPUS_PER_TASK`, else 1 | CPUs to use (set this from a workflow manager's thread count) |
| `DECOMP_THREADS` | 2 (1 CPU: 1) | bgzip decompression threads |
| `COMPRESS_THREADS` | CPUs − 2 (fewer than 4 CPUs: 1) | bgzip compression threads |
| `BGZIP_LEVEL` | 1 | bgzip compression level (1-9). On the Anniella genome, level 1 took 9 s instead of 52 s for the stream, with a ~18% larger file (603 MB vs 513 MB) |
| `OUTPUT_NAME` | `<stem>.split<CHROMOSOME_SIZE>` | Name (without extension) for every output file |
| `PYTHON_SCRIPT` | `$SLURM_SUBMIT_DIR/rechunk_fasta.py` | Path to the Python script |
| `WORKDIR`, `DURABLE_ROOT`, `JOB_OUTPUT_DIR` | see below | Scratch and durable locations |

The Python step is single-threaded and is usually the pipeline bottleneck, so
giving bgzip all CPUs mostly leaves them idle.

## Resources

Default Slurm request: 8 CPUs, 4 GB RAM, 100 GB local scratch, 4 hours. Adjust 
as needed. 

- **CPUs:** one for Python, two for decompression, the rest for compression.
- **Memory:** a few MB for bgzip, plus Python, whose memory depends on two
  sizes and not on genome size:
  - *Longest input line.* Python reads whole lines and holds several copies of
    the current line at once, so memory grows with the line length. For FASTA
    wrapped at 60-80 columns this is negligible. If contigs are on a single
    line, the longest line is a whole contig, and memory is a multiple of that
    contig's length.
  - *Record size (`CHROMOSOME_SIZE`).* Sequence is buffered until a full record
    is available, then copied several times while it is written, so memory
    grows with `CHROMOSOME_SIZE`.

  With wrapped input and default settings, Python peaks at roughly 15-20 MB, so
  the 4 GB request is far more than needed. Inputs with very long lines need
  more, and how much depends on your data and system, so treat the first
  request as a starting point and adjust it. To check whether a contig is on
  one line, look at the `.fai` file: column 4 (bases per line) close to column 2
  (contig length) means it is. For such inputs, start with a generous `--mem`,
  then read `python_peak_kb` in `NAME.timing.txt` and set later requests from
  that, with some margin. If a job runs out of memory, Slurm ends it with
  `OUT_OF_MEMORY` (see the `.err` file); resubmit with a larger `--mem`.
  `VALIDATE=1` also passes the input through `grep`, which needs memory for
  long lines too.
- **Scratch:** See `Scratch usage before copying results` output. 
- **Time:** 4 hours leaves a wide margin for larger genomes and for `VALIDATE=1`.

## Checks

Always on (no re-read of the data): the pipeline aborts if any stage fails
(`pipefail`); the Python script verifies its own base accounting and exits
non-zero on mismatch; and the script checks that the stats file was written.
The compressed output is not re-read unless you set `VALIDATE=1`.

`VALIDATE=1` adds, by re-reading the compressed output (and `INPUT`): record
count, base count, and line width in one pass; `seqkit seq -v` if seqkit is
installed; and an md5 comparison of the input and output sequence with headers
and newlines removed. This reads the data several times, so use it for new
genomes or after changing the code, not for every production run.

Timing is split so each cost is visible. `NAME.timing.txt` records:

- `total_seconds`: wall-clock time from the start of the script until
  `timing.txt` is written. It excludes the final copy to the durable directory.
- `rechunk_and_compress_seconds` (and `real`/`user`/`sys`): the streamed
  decompress, re-chunk and compress step.
- `validation_seconds`: the optional `VALIDATE=1` block (0 when off). Its checks
  run in parallel, so this is roughly the time of the slowest check, not their
  sum.

`total_seconds` should equal the stream plus validation, plus a few seconds of
setup.

If a stage fails, the script prints the scratch disk usage (`df -h`, `du -sh`)
and each stage's `Exit status` from its `.time` file to the `.err` file. If
`bgzip` exits early (for example because scratch is full), `rechunk_fasta.py`
reports that its output pipe closed instead of printing a traceback; look for
`bgzip`'s own message just above it.

## Directory layout

`SLURM_SUBMIT_DIR` is where `sbatch` was run. By default it is `DURABLE_ROOT`,
and durable results go to `$DURABLE_ROOT/$SLURM_JOB_ID`. `WORKDIR` defaults to
a fresh temporary directory on node-local scratch (`$LSCRATCH` or `/lscratch/$SLURM_JOB_ID`), or in `$TMPDIR` (default `/tmp`) outside Slurm. The default directory is deleted when the script exits; a `WORKDIR` you set yourself is kept. 
Output names use the
input stem: `NAME` = `<stem>.split<CHROMOSOME_SIZE>`.

```text
submit_dir/                              # SLURM_SUBMIT_DIR / DURABLE_ROOT
├── README.md
├── environment.yml
├── rechunk_fasta.py
├── run_rechunk.sh
├── run-rechunk-JOBID.out
├── run-rechunk-JOBID.err
└── JOBID/                               # Durable directory
    ├── NAME.fa.gz                       # re-chunked, bgzipped FASTA
    ├── NAME.stats                       # record/base counts
    ├── NAME.timing.txt                  # summary: total/validation/stream wall time, peak memory
    ├── NAME.decompress.time             # /usr/bin/time -v report per stage
    ├── NAME.python.time
    └── NAME.compress.time

/lscratch/JOBID/rechunk.XXXXXX/          # Temporary WORKDIR (deleted on exit)
├── NAME.fa.gz, NAME.stats, NAME.timing.txt
├── NAME.decompress.time, NAME.python.time, NAME.compress.time
└── NAME.stream.time                     # whole-stream real/user/sys (already in NAME.timing.txt, not copied)
```

## Use from a workflow manager (e.g. Snakemake)

All inputs are environment variables, and all outputs share the `NAME` prefix,
so several genomes can write to one folder. For a predictable output path set
`INPUT`, `OUTPUT_NAME`, `JOB_OUTPUT_DIR` and `PYTHON_SCRIPT` (the default
`PYTHON_SCRIPT` is relative to the submission directory), plus `CPUS`. Example rule:

```python
rule rechunk:
    input:  "genomes/{genome}.fasta.gz"
    output: "rechunked/{genome}.split1000000.fa.gz"
    threads: 4
    resources: mem_mb=4000, runtime=240
    shell:
        "INPUT={input} OUTPUT_NAME={wildcards.genome}.split1000000 "
        "JOB_OUTPUT_DIR=rechunked PYTHON_SCRIPT=$PWD/rechunk_fasta.py CPUS={threads} "
        "bash run_rechunk.sh"
```

`#SBATCH` lines are ignored by Snakemake; use `threads`/`resources` as above.
Pass `CPUS={threads}` so the script uses the rule's thread count outside Slurm.
Scratch needs no setup: the script creates and removes its own temporary
`WORKDIR` (see Directory layout).