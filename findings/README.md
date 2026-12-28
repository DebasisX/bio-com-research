# Ancestral reconstruction under a memory limit

[Read the full study](RESEARCH.md) · [Research-Findings.pdf](Research-Findings.pdf) · [Research-Findings.docx](Research-Findings.docx)

**When does it pay to summarize every observation?** In a simulated stream, keeping eight groups of evidence reduced errors by **37.87%** compared with keeping eight randomly sampled observations. A group carries more information and costs more bytes than a single observation. The practical case for this approach is a growing stream where a tree-based estimate is required and retaining every observation becomes expensive.

## What the evidence supports

The primary comparison used 8,192 fresh simulated streams with 64, 128, 256 or 512 observations. Every method answered **4,169,728 of 8,192,000 sites (50.9%)**. Methods could choose different sites at the same quota. The table ranks them by errors among the sites they answered.

| Method | Errors | Error rate | Accuracy |
|---|---:|---:|---:|
| Full UPGMA | 45,097 | 1.0815% | 98.9185% |
| Full neighbor joining | 45,723 | 1.0965% | 98.9035% |
| Streaming vote | 46,188 | 1.1077% | 98.8923% |
| **Eight groups, 32 draws** | **46,958** | **1.1262%** | **98.8738%** |
| Eight groups, one tree | 47,161 | 1.1310% | 98.8690% |
| Eight sampled observations, neighbor joining | 75,585 | 1.8127% | 98.1873% |

- **Statistical evidence.** The 32-draw method beat two of five alternatives after Holm adjustment. It avoided 28,627 errors versus eight sampled observations and 203 versus one fitted tree. Voting made 770 fewer errors than the 32-draw method. [Paired tests and intervals](data/paired/primary.csv)
- **Coverage matters.** When forced to answer every site, the 32-draw method reached 78.3425% accuracy. On difficult streams it answered just 1.8% of sites and missed 7.29% of those answers. [Rates by size and difficulty](data/paired/rates.csv)
- **Memory depends on scale.** At 64 observations the sketch used slightly more memory than either full-tree implementation. At 128 it used less than both. At 512 the median peak was 32.03 MiB versus 47.14 MiB for UPGMA and 55.45 MiB for neighbor joining. These are separate measurements from the accuracy study. [Repeated measurements](data/scaling/repeat_summary.csv)
- **Choice of method.** For symbol predictions alone, voting was faster and smaller at 64 observations and had lower pooled error. Full UPGMA had the lowest pooled error on these equal-depth trees. The [research report](RESEARCH.md) explains the model assumptions, the cost of averaging, published benchmarks and where the original calibration breaks down.

All results here use synthetic four-symbol strings. The full-tree baselines are local implementations. No head-to-head result against IQ-TREE, FastML or PAML is implied.

## Evidence and reproducibility

| Study | Download with code and run instructions | Browse the evidence |
|---|---|---|
| Original 64-observation comparison | [Ancestry-Benchmark.zip](archives/Ancestry-Benchmark.zip) | [Replay checks](data/benchmark/reproduction.csv) · [Timing](data/benchmark/performance.csv) · [Offline HTML](reports/Ancestry-Benchmark.html) |
| Memory scaling, 64 to 4,096 observations | [Memory-Scaling.zip](archives/Memory-Scaling.zip) | [First runs](data/scaling/scaling.csv) · [Repeats](data/scaling/repeat_summary.csv) · [Pilot accuracy](data/scaling/accuracy.csv) |
| Paired study and 768 additional stress streams | [Paired-Study.zip](archives/Paired-Study.zip) | [Plan](data/paired/plan.md) · [Stream counts](data/paired/counts.csv.gz) · [Results](data/paired/) · [Offline HTML](reports/Paired-Study.html) |

The paired study is the main evidence for accuracy. The original and scaling studies preserve the earlier results, including failed runs. Download the HTML files and open them locally. The archives preserve their original study notes and use [this source revision](https://github.com/DebasisX/bio-com-research/tree/22cfcf0e26f59d6e42b4d584ffd2d7463c379d73).

### Check the published numbers

From the repository root, run the following with Python 3 and its standard library. This verifies [file checksums](SHA256SUMS), compares the extracted files to the archives, checks the 52,224 method–stream records and recounts the primary errors and differences.

```sh
python3 findings/verify.py
```

### Recalculate the paired tests

Use a fresh extraction. The statistical audit used Python 3.12, NumPy 2.3.5 and SciPy 1.17.0.

```sh
python3 -m zipfile -e findings/archives/Paired-Study.zip paired-check
cd paired-check/Paired-Study
python3 audit_test.py
python3 analysis.py
```

To regenerate the simulated streams as well, run `sh run.sh` in a separate fresh extraction of the paired study on Linux with a C++17 compiler and about 5 GiB free. Each archive has its own README. Peak memory and timing depend on the machine and runtime.
