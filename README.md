# Stickleback

Stickleback maps a **known inserted sequence** to its position in a reference template.

- **Illumina:** `stickleback_illumina.py` reads single-end or paired-end FASTQ directly.
- **Nanopore/long reads:** the older `stickleback.0.x.py` scripts use SAM input. They are retained separately.

This README focuses on the Illumina mapper. For coding deletions, see [Smelt](https://github.com/QVEU/InDel_Toolkit).

## Install

Use Linux or macOS with [Conda/Miniforge](https://github.com/conda-forge/miniforge):

~~~bash
git clone https://github.com/QVEU/stickleback.git
cd stickleback
conda env create -f environment.yml
conda activate stickleback
python stickleback_illumina.py --help
python -m pytest -q
~~~

The environment includes Python 3.12, edlib for approximate query matching, pigz for gzip decompression, pytest, and dependencies for the legacy scripts. Mamba and Micromamba can use the same file:

~~~bash
micromamba create -f environment.yml
micromamba activate stickleback
~~~

On **Linux x86-64**, reproduce the validated package builds exactly with `conda create -n stickleback --file conda-linux-64.lock.txt` instead of the YAML creation command. The lock includes package hashes. Use the YAML on macOS or other architectures.

A Python 3.12 virtual environment is also supported:

~~~bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pytest -q
~~~

The pip installation uses Python's gzip reader unless pigz is installed separately. Update Conda dependencies with `conda env update -f environment.yml --prune`. Record exact installed builds with `conda list --explicit > environment-linux-64.lock.txt`, using your actual platform in the filename. The YAML gives version bounds; an explicit export is platform-specific.

## Quick start: included example

The repository contains tiny plain-text paired FASTQs, a synthetic reference, the query, and expected results. No alignment or data download is needed.

~~~bash
python stickleback_illumina.py \
  -1 examples/R1.fastq -2 examples/R2.fastq \
  -q AGCGGGAGACCGGGGTCTCTGAGCG -t examples/template.fasta \
  -o results/example --procs 1
~~~

Expected: **5 read pairs**, one each classified as `placed`, `ambiguous`, `discordant`, `unplaced`, and `noQuery`. The sites file contains:

~~~csv
insPos_v,orientation,minD,count
101,+,0,1
~~~

The exact expected CSV is `examples/expected_sites.csv`; `examples/truth.tsv` describes every pair.

## Common uses

### Paired-end reads

~~~bash
python stickleback_illumina.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -q AGCGGGAGACCGGGGTCTCTGAGCG -t template.fasta \
  -o results/sample --procs 4
~~~

Replace the query with your inserted handle. Both files must contain matching read IDs in the same order. Illumina comments and `/1` / `/2` suffixes are handled. Each pair contributes at most one count.

### Single-end reads

~~~bash
python stickleback_illumina.py \
  -1 examples/R1.fastq \
  -q AGCGGGAGACCGGGGTCTCTGAGCG -t examples/template.fasta \
  -o results/single_end --procs 1
~~~

Leave out `-2`; output counts then refer to reads.

### Circular plasmid template

~~~bash
python stickleback_illumina.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -q AGCGGGAGACCGGGGTCTCTGAGCG -t plasmid.fasta \
  -o results/plasmid --circular
~~~

Use this only when the reference represents a circular molecule. It enables junctions across the reference origin.

### Allow sequencing errors in the query

~~~bash
python stickleback_illumina.py \
  -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  -q AGCGGGAGACCGGGGTCTCTGAGCG -t template.fasta \
  -o results/fuzzy --max-dist 2
~~~

This allows up to two substitutions/insertions/deletions **within the query match**. Flanks still require exact unique k-mer matches. Exact query matches take precedence. If edlib reports tied best locations or orientations, the read is `ambiguous`; no arbitrary tie is chosen. Alternative alignments not reported by edlib are not exhaustively enumerated.

### Slurm

~~~bash
mkdir -p OUT
sbatch stickleback_illumina.sbatch sample_R1.fastq.gz sample_R2.fastq.gz \
  AGCGGGAGACCGGGGTCTCTGAGCG template.fasta results/sample --circular
~~~

The existing batch script activates the `stickleback` Conda environment. Set `STICKLEBACK_ENV` for a different environment name.

## How it works

1. Index template k-mers on both strands; retain only unique k-mers without `N`.
2. Find the inserted query in either orientation.
3. Use the immediate left and/or right flanks to locate the junction.
4. Combine mate evidence and count each pair once.

A read with multiple exact query occurrences, opposite query orientations, or tied best fuzzy matches is `ambiguous`. This status also prevents its mate from turning the pair into a single-site call. Palindromic queries cannot establish insert orientation and are therefore ambiguous when matched.

Input validation rejects malformed FASTQ records, mismatched sequence/quality lengths, multiple FASTA records, and invalid parameter ranges. Lowercase bases are normalized. Empty reads are allowed. Decompression failures stop the run rather than producing a successful partial count.

Use a single-record, nonempty A/C/G/T/N template FASTA and a nonempty A/C/G/T query. FASTQ sequences may contain A/C/G/T/N. Query matches within an uninserted reference can generate calls; the program warns if the query occurs in the template.

## Output

`-o results/sample` writes:

| File | Contents |
|---|---|
| `results/sample_sites.csv` | Counts by insertion position, orientation, and query edit distance |
| `results/sample_summary.txt` | Total reads/pairs, classifications, mate-level counts, distinct sites, and runtime |

| Sites column | Meaning |
|---|---|
| `insPos_v` | 1-based position immediately after the insert on the forward template |
| `orientation` | `+` for the query in template orientation, `-` for its reverse complement |
| `minD` | Query edit distance; 0 for exact matching. When both mates agree, the smaller distance is reported |
| `count` | Number of pairs, or reads in single-end mode |

For example, `insPos_v=101` means insertion between reference bases 100 and 101. On a linear template of length L, terminal insertions can be at **1 or L+1**. On a circular template, the origin is represented as **1**.

| Summary status | Meaning |
|---|---|
| `placed` | One consistent insertion site |
| `unplaced` | Query found, but no usable unique flank |
| `discordant` | Flanks or mates disagree on site/orientation |
| `ambiguous` | Query occurrence/orientation is not unique under the matching rules |
| `noQuery` | No accepted query match |

These categories sum to the total number of reads/pairs. Pair precedence is ambiguous, then discordant, then placed, then unplaced, then noQuery. Counts are not PCR-deduplicated molecule counts.

In R, weight plots by `count`, for example `geom_histogram(aes(insPos_v, weight = count))`.

### Changes from earlier Illumina versions

The sites CSV columns and coordinate convention are unchanged. The summary adds `ambiguous` counters. Reads with multiple query copies or tied best matches are excluded from site counts, including when the other mate is placeable. This corrects the case where reversing the same two-insert read changed the reported site. Multiple template FASTA records and malformed FASTQs now fail explicitly. Runs with such inputs may therefore produce different counts or stop earlier than older versions.

## Options and performance

| Option | Default | Use |
|---|---|---|
| `--flank K` | 16 | Exact flank length; must be 1..template length |
| `--max-dist N` | 0 | Maximum query edit distance; less than query length |
| `--circular` | off | Enable origin-spanning template junctions |
| `--procs N` | automatic | Mapper processes; 1 runs in the parent process |
| `--threads N` | 2 | pigz threads per input file |
| `--progress N` | 5,000,000 | Reporting interval; 0 disables progress output |

Automatic process count uses `SLURM_CPUS_PER_TASK` or detected CPUs, minus one, capped at eight. The parent parses FASTQ and limits outstanding blocks, so memory does not grow with total file length. More workers add index copies and queued blocks; they do not necessarily improve throughput once parsing or decompression is limiting.

Start with one worker and compare four workers on a representative sample. Exact matching is faster than fuzzy matching. A seed prefilter avoids unnecessary edlib calls. Input validation uses compiled regular expressions to avoid Python loops over every quality character. See [PERFORMANCE.md](PERFORMANCE.md) for measured results.

## Tests and larger synthetic datasets

~~~bash
python -m pytest -q
~~~

The suite exercises known insertion coordinates, linear/circular templates, strand orientation, paired counting, worker equivalence, fuzzy matching, ambiguous query copies/ties, input errors, gzip failures, and the included quick start. edlib is required for the complete suite.

Generate a larger paired dataset with truth labels:

~~~bash
python benchmark/simulate_reads.py --out results/simulated --n-pairs 10000 --seed 11 \
  --query AGCGGGAGACCGGGGTCTCTGAGCG

python stickleback_illumina.py \
  -1 results/simulated/R1.fastq.gz -2 results/simulated/R2.fastq.gz \
  -q AGCGGGAGACCGGGGTCTCTGAGCG -t results/simulated/template.fasta \
  -o results/simulated/calls --procs 1

python benchmark/compare_sites.py --truth results/simulated/truth.csv \
  --sites results/simulated/calls_sites.csv
~~~

The generator includes difficult and deliberately unplaceable reads. The scorer compares aggregated sites, not read-level sensitivity/specificity. See [benchmark/README.md](benchmark/README.md) for categories and interpretation.

## Legacy Nanopore scripts

~~~bash
python stickleback.0.3.py input.sam QUERY_SEQUENCE template.fasta \
  MINIMUM_READ_LENGTH MAXIMUM_READ_LENGTH
~~~

The read-length limits are optional positional arguments supplied together. These older SAM-based algorithms are not covered by the Illumina fixes or its regression suite.
