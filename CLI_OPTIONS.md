# CLANS Command-Line Options & Build Guide

Complete reference of all command-line arguments, configuration file (`clans.conf`) settings, BLAST+/legacy BLAST execution, intermediate `tmpblasthsp` caching, and the compilation/test procedure.

To print a concise option summary directly from the JAR:

```bash
java -jar target/clans.jar -help
```

---

## 1. Compilation & Testing Procedure

### Requirements
- **JDK:** Java 21 or newer (`java -version`, `javac -version`)
- **Build tool:** Apache Maven 3.8+ (`mvn -version`)
- **External sequence search tools (only required when running BLAST from FASTA / adding sequences):**
  - Default: NCBI **BLAST+** (`blastp` and `makeblastdb` in `PATH`, or provided via `-blastpath` / `-formatdbpath`)
  - Optional legacy mode (`-blastpgp`): legacy NCBI BLAST (`blastpgp` and `formatdb` in `PATH`, with `BLASTMAT` configured if needed)

### Build an executable fat-JAR (`target/clans.jar`)

```bash
mvn clean package
```

This compiles all sources in `src/`, executes all JUnit 5 unit and regression tests in `tests/java/`, and packages a self-contained runnable JAR at `target/clans.jar` (`Main-Class: clans.Main`).

### Common build & verification commands

| Command | Purpose |
| --- | --- |
| `mvn clean package` | Full clean build, run tests, and package `target/clans.jar` |
| `mvn test` | Compile and run all JUnit 5 tests (regression, determinism, CLI unit tests) |
| `mvn -DskipTests clean package` | Build `target/clans.jar` quickly without running tests |
| `java -jar target/clans.jar -help` | Verify the packaged JAR and print CLI option summary |
| `java -Xmx8g -jar target/clans.jar ...` | Run CLANS with increased heap memory for large datasets |

> **Note:** Settings defined in `clans.conf` (or `-conf <file>`) use the exact same option syntax as CLI flags (comments begin with `#`). Command-line arguments passed after configuration loading override `clans.conf` values.

---

## 2. General, Help & Input/Output Options

| Option | Aliases | Type / Values | Default | Description |
| --- | --- | --- | --- | --- |
| `-help` | `--help`, `-?`, `?` | flag | — | Prints a concise summary of all available options and exits (`0`). |
| `-conf <file>` | `-c` | file path | `clans.conf` | Path to a configuration file loaded before CLI overrides. |
| `-infile <file>` | `-i`, `-in` | FASTA path | `stdin` | Input protein sequence file (FASTA) to cluster via all-vs-all BLAST. |
| `-load <file>` | `-l` | `.clans` path | `null` | Load an existing `.clans` file (skips BLAST search; sets `-docalc F`). Passing a single bare filename without `-` acts like `-load <file>`. |
| `-saveto <file>` | — | `.clans` path | `null` | Output `.clans` file path when running headless (`-infile -nographics T`, `-load` + `-rounds`, or `-olddata` + `-newseqs` + `-nographics T`). |
| `-docalc <T\|F>` | — | boolean | `T` | `T` runs BLAST/clustering computations (or headless actions); `F` opens GUI directly without running initial BLAST. |
| `-nographics <T\|F>` | — | boolean | `F` | `T` runs without opening Swing windows (headless BLAST and/or `-saveto` export); `F` launches the GUI. |
| `-verbose <n>` | `-v` | int | `1` | Console output verbosity level (`0` minimal, higher prints more diagnostics). |

---

## 3. Clustering, Fruchterman-Reingold Physics & Headless Analysis

| Option | Aliases | Type / Values | Default | Description |
| --- | --- | --- | --- | --- |
| `-cpu <n>` | — | int (`>= 1`) | `1` | Number of worker threads / CPUs for BLAST searches and Fruchterman-Reingold layout iterations. |
| `-gpu [T\|F]` | — | optional boolean | `F` | Enables optional CUDA GPU acceleration (`T` or bare `-gpu`). Automatically falls back to the multi-threaded CPU engine with a warning if no CUDA library or NVIDIA GPU is available. |
| `-rounds <n>` | `-dorounds` | int | `-1` | Number of layout iterations (`-1` = unlimited in GUI; `>= 0` required with `-load` + `-saveto` for headless clustering; optional with headless `-newseqs` + `-saveto`). |
| `-fixmomentum <T\|F>` | — | boolean | `T` | **`T` (default):** preserves previous-round movement vectors properly (`movementsLastIteration`). Pass **`-fixmomentum F`** to restore legacy zeroed-momentum behavior for strict bit-compatibility with original `clans_orig.jar`. |
| `-initialize <T\|F>` | — | boolean | `F` | `T` randomly re-initializes sequence coordinates before headless rounds. |
| `-savepos <T\|F>` | — | boolean | `F` | Saves intermediate 3D coordinates per round to `<input_file>.savepos`. |
| `-clusterConvex <T\|F>` | — | boolean | `F` | Computes convex clusters after headless rounds and stores them as sequence groups in `-saveto`. |
| `-minClusterSeqNum <n>` | `-min` | int | `2` | Minimum sequences required per convex cluster (used when `-clusterConvex T`). |
| `-stdevCutoff <x>` | `-std` | float | `0.5` | Standard-deviation cutoff for convex clustering (used when `-clusterConvex T`). |
| `-eval <x>` | `-e` | double | `10` | Maximum BLAST E-value accepted when collecting HSPs (clamps `-pval` down if `eval < pval`). |
| `-pval <x>` | `-p` | double | `0.1` | Maximum normalized P-value cutoff (`evalue / eff_space`) for HSP edges. |
| `-scval <x>` | `-sc` | float | `-1` | Minimum bit-score per alignment column cutoff (`>= 0` disables E/P-value filtering and uses normalized scores). |

---

## 4. BLAST+ (Default), Legacy `blastpgp`, Threading & `tmpblasthsp` Cache

| Option | Aliases | Type / Values | Default | Description |
| --- | --- | --- | --- | --- |
| `-blastpgp [T\|F]` | `-legacyblast` | optional boolean | `F` | Switches CLANS to legacy BLAST (`blastpgp` + `formatdb -p T`, passing `-a <cpu>`). Passing bare `-blastpgp` equals `-blastpgp T`. Overridden only if `-blastpath` / `-formatdbpath` are explicitly supplied. |
| `-mt_mode <0\|1\|2>` | `-mtmode` | int (`0`, `1`, `2`) | `1` | BLAST+ threading mode passed to `blastp` alongside `-num_threads <cpu>`: `0` = auto split by db/queries, **`1` = split by queries (default)**, `2` = split by database. |
| `-blastpath "<cmd>"` | `-blast` | string | `"blastp "` | BLAST executable and optional fixed flags (in legacy `-blastpgp` mode defaults to `"blastpgp"`). |
| `-formatdbpath "<cmd>"` | `-fdb` | string | `"makeblastdb -dbtype prot"` | Database formatting executable and args (in legacy `-blastpgp` mode defaults to `"formatdb -p T"`). |
| `-blastblocks <n>` | `-bb` | int | `50` | Number of query sequences batched per BLAST invocation block (enables incremental checkpointing). |
| `-addblastvb <T\|F>` | — | boolean | `T` | When `N > 250`, automatically appends `-num_descriptions N -num_alignments N` (BLAST+) or `-v N -b N` (legacy), unless already specified in `-blastpath`. |
| `-tmpblasthsp <file>` | `-blastsavefile` | file path | `tmpblasthsp_<basename>.txt` | Explicit path to the intermediate BLAST HSP cache/checkpoint file. |
| `-readblast <T\|F>` | — | boolean | `T` | `T` reads/resumes previously completed queries from the `tmpblasthsp` file; `F` resets/overwrites the cache file and recalculates all BLAST searches from scratch. |
| `-referencedb "<dbs>"` | `-refdb` | space-separated paths | empty | Reference database(s) for PSI-BLAST profile generation (typically used with `-blastpgp` or `psiblast`). |
| `-cmd "<prefix>"` | — | string | `""` | Command prefix prepended to external BLAST/formatter calls (e.g., `"nice -n 10"`). |
| `-lowmem <T\|F>` | — | boolean | `F` | Retained compatibility flag for lower-memory temporary file handling. |
| `-skipcheckdone <T\|F>` | — | boolean | `T` | Legacy flag controlling `DONE` marker scanning in `FileHandling2.checkblast`. |

### How `tmpblasthsp_<basename>.txt` caching works
- **Project isolation:** Unless `-tmpblasthsp` is specified, CLANS derives a dataset-specific cache file name in the working directory:
  - `-infile /path/to/kinases.fasta` &rarr; `tmpblasthsp_kinases.txt`
  - `-olddata base.clans -newseqs extra.fasta` &rarr; `tmpblasthsp_base+extra.txt`
  - Default `stdin` &rarr; `tmpblasthsp_stdin.txt`
- **Safe concurrent execution:** Transient database files, query batches, and XML outputs use unique process-scoped prefixes (`.clanstmp_<pid>_...`) cleaned up automatically in `finally`, so multiple CLANS jobs can run simultaneously in the same directory without clobbering one another.
- **Resuming vs clean recompute:** With `-readblast T` (default), completed queries marked `# done for:sequenceX` are skipped on restart. With `-readblast F`, the target cache file is cleanly reset before starting fresh searches.

---

## 5. Adding Sequences & Sequence Enrichment (`-olddata` + `-newseqs`)

| Option | Aliases | Type / Values | Default | Description |
| --- | --- | --- | --- | --- |
| `-olddata <file>` | — | `.clans` path | `""` | Existing `.clans` project to load or extend with `-newseqs`. |
| `-newseqs <file>` | — | FASTA path | `""` | FASTA file containing new sequences to append to `-olddata` (supports `-cpu > 1`). |
| `-exhaustive <0\|1\|2>` | — | int (`0`, `1`, `2`) | `1` | Search scope when adding sequences: `0` = one-way (`new -> all` + mirrored edges), `1` = backvalidation (`new -> all` plus reverse search for hit old sequences), `2` = full all-vs-all recomputation. |
| `-enrichseqs <T\|F>` | — | boolean | `F` | Enriches `-newseqs` with homologous hits found in `-referencedb` prior to adding. |
| `-gatherseqseval <x>` | — | double | `1e-10` | E-value threshold for collecting homologs during `-enrichseqs`. |
| `-rmseqseval <x>` | — | double | `1e-25` | Redundancy similarity cutoff (E-value) when filtering enriched sequences. |
| `-maxenrichseqsnum <n>` | — | int | `-1` (`unlimited`) | Maximum number of enriched sequences kept (`-1` = no cap). |

---

## 6. Practical Examples

### Standard BLAST+ run (16 threads, `-mt_mode 1` default)
```bash
java -Xmx8g -jar target/clans.jar -infile proteins.fasta -cpu 16
```

### Force fresh BLAST+ recomputation to a custom cache path
```bash
java -jar target/clans.jar -infile proteins.fasta -cpu 8 -readblast F -tmpblasthsp /scratch/proteins_hsp.txt -nographics T
```

### Legacy `blastpgp` + `formatdb` mode
```bash
java -jar target/clans.jar -infile proteins.fasta -blastpgp -cpu 8
```

### Headless clustering from `.clans` with legacy momentum disabled
```bash
java -jar target/clans.jar -load tests/data/0_tiny.clans -rounds 500 -cpu 4 -fixmomentum F -saveto out_legacy.clans
```

### Headless clustering with optional CUDA GPU acceleration (`-gpu T`)
```bash
java -Xmx8g -jar target/clans.jar -load project.clans -rounds 5000 -gpu T -cpu 16 -saveto project_gpu.clans
```

### Multi-threaded sequence addition in headless mode (`BLAST+` or `-blastpgp`)
```bash
java -Xmx8g -jar target/clans.jar -olddata project.clans -newseqs new_batch.fasta -cpu 8 -exhaustive 1 -rounds 200 -nographics T -saveto project_updated.clans
```

---

## 7. Building & CUDA JNI Native Library

- Standard Java + Maven build (packages pre-built `native/linux-x86_64/libclans_cuda.so` when present, and automatically compiles `src/main/cuda/clans_fr.cu` if `/usr/bin/nvcc` is installed via the `cuda` Maven profile):
  ```bash
  mvn clean package
  ```
- Force or skip the CUDA profile explicitly:
  ```bash
  mvn clean package -Pcuda      # compile libclans_cuda.so with nvcc and bundle into target/clans.jar
  mvn clean package -P-cuda     # Java build only (bundles any pre-built native libraries in src/main/resources)
  ```
