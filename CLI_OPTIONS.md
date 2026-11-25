# CLANS Command-Line Options & Build Guide

Complete reference of all command-line arguments, configuration file (`clans.conf`) settings, BLAST+/legacy BLAST execution, intermediate `tmpblasthsp` caching, and the compilation/test procedure.

To print a concise option summary directly from the JAR:

```bash
java -jar target/clans.jar -help
```

---

## 1. Compilation & Testing Procedure (Linux & Windows)

### Requirements
- **JDK:** Java 21 or newer (`java -version`, `javac -version`) with JNI headers (`<JAVA_HOME>/include/`).
- **Build tool:** Apache Maven 3.8+ (`mvn -version`)
- **Optional CUDA GPU acceleration (`-gpu T`):** NVIDIA CUDA Toolkit (`nvcc`), CUDA-capable GPU driver at runtime, plus on **Windows** Visual Studio C++ Build Tools (`cl.exe` via *x64 Native Tools Command Prompt for VS*).
- **External sequence search tools (only required when running BLAST from FASTA / adding sequences):**
  - Default: NCBI **BLAST+** (`blastp` and `makeblastdb` in `PATH`, or provided via `-blastpath` / `-formatdbpath`)
  - Optional legacy mode (`-blastpgp`): legacy NCBI BLAST (`blastpgp` and `formatdb` in `PATH`, with `BLASTMAT` configured if needed)

### Build an executable fat-JAR (`target/clans.jar`)

**Linux (Bash):**
```bash
mvn clean package
```

**Windows (PowerShell or Command Prompt):**
```powershell
mvn clean package
```

This compiles all sources in `src/` (including the `material-ui-swing` Look & Feel and `MANIFEST.MF` `Add-Opens` entries for Java 21), executes all JUnit 5 unit and regression tests in `tests/java/`, and packages a self-contained runnable JAR at `target/clans.jar` (`Main-Class: clans.Main`). On Linux when `/usr/bin/nvcc` exists, Maven also compiles `libclans_cuda.so` automatically. For detailed CUDA compilation and standalone native recompilation on Linux and Windows, see [Section 7](#7-building--cuda-jni-native-library-linux--windows).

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
| `-infile_bitscores <file>` | `-bitscores` | TSV path | `null` | Pairwise similarity/bitscore input (`id1<TAB>id2<TAB>score`, `score >= 0`, higher = stronger, e.g. HHsearch). Automatically skips a header line if line 1 has non-numeric text in the score column. Skips BLAST, registers all IDs with empty sequence stubs, and derives monotonic synthetic E-values (default: `2^(-score)` for `max <= 900` or `10^(-(300/max)*score)` above `900`; customizable via `-max_score` and `-threshold_score`). |
| `-max_score <double>` | `-maxscore` | double (`> 0`) | unset (`-1`) | Optional upper score cap for `-infile_bitscores`. Any input score above `max_score` is clamped to `max_score`. |
| `-threshold_score <double>` | `-thresholdscore` | double (`> 0`) | unset (`-1`) | Optional anchor score for `-infile_bitscores` mapped to synthetic E-value `0.001`. Scores in `(0, threshold_score]` scale linearly in E-value from `0.1` down to `0.001` (retaining weak connections under default `-pval 0.1`), while scores in `(threshold_score, max_score]` scale log-linearly down to `1e-300`. Must satisfy `max_score >= threshold_score` when both are given. |
| `-import_descriptions <file>` | `-descriptions`, `-desc` | TSV path | `null` | Attaches or replaces sequence descriptions (`id<TAB>description`, also available in GUI via `File -> Import sequence descriptions...`). Matches existing sequences by ID token (`-infile`, `-infile_bitscores`, `-load`, or `-olddata`); with `-load ... -nographics T -saveto ...`, defaults to `-rounds 0` so descriptions are saved without altering coordinates. |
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

### Cluster external HHsearch / bitscore pairs (`-infile_bitscores`) and attach descriptions
```bash
# Cluster id1<TAB>id2<TAB>score (default mapping) + attach id<TAB>description
java -Xmx8g -jar target/clans.jar -infile_bitscores hhsearch_scores.tsv -import_descriptions seq_descriptions.tsv -eval 1e-3 -pval 1e-4 -rounds 1000 -nographics T -saveto hhsearch_clustered.clans

# Custom anchored mapping: cap scores > 120, map score 20 -> E=0.001, scale < 20 linearly to E=0.1 (header auto-skipped):
java -Xmx8g -jar target/clans.jar -infile_bitscores custom_scores.tsv -max_score 120 -threshold_score 20 -rounds 1000 -nographics T -saveto anchored.clans

# Or launch the GUI directly from bitscores + descriptions:
java -Xmx4g -jar target/clans.jar -infile_bitscores hhsearch_scores.tsv -import_descriptions seq_descriptions.tsv

# Attach or update descriptions inside an existing .clans project headlessly (0 layout rounds):
java -jar target/clans.jar -load hhsearch_clustered.clans -import_descriptions updated_desc.tsv -nographics T -saveto hhsearch_annotated.clans
```

---

## 7. Building & CUDA JNI Native Library (Linux & Windows)

CLANS runs `-gpu T` via JNI (`clans.algorithms.fr.CudaFruchtermanReingold`). At runtime it tries loading the native library in two steps:
1. `System.loadLibrary("clans_cuda")` — looks for `libclans_cuda.so` (Linux) or `clans_cuda.dll` (Windows) in `-Djava.library.path`, `LD_LIBRARY_PATH` (Linux), or `PATH` / the working directory (Windows).
2. Bundled resource inside `target/clans.jar` — extracts `/native/linux-x86_64/libclans_cuda.so` or `/native/windows-x86_64/clans_cuda.dll` to a temporary file.

If neither is found (or no NVIDIA driver/GPU is present), `-gpu T` prints a warning and falls back safely to the multi-threaded CPU engine (`-cpu`).

### A. Linux — Maven & `nvcc` build

1. **Full build (auto-detects `/usr/bin/nvcc` via Maven profile `cuda`):**
   ```bash
   mvn clean package
   ```
   - Force CUDA compilation with `nvcc`:
     ```bash
     mvn clean package -Pcuda
     ```
   - Java-only build (skips `nvcc`, still bundles any prebuilt native binaries placed in `src/main/resources/native/`):
     ```bash
     mvn clean package -P-cuda
     ```

2. **Compile or recompile `libclans_cuda.so` manually from `src/main/cuda/clans_fr.cu`:**
   Use this if `nvcc` is in a non-default path (e.g., `/usr/local/cuda/bin/nvcc`), if you want to target a specific GPU compute capability (e.g., `sm_80` for A100, `sm_89` for Ada/RTX 40xx, `sm_90` for H100), or if you already have `target/clans.jar` and only want to compile the GPU library:
   ```bash
   mkdir -p src/main/resources/native/linux-x86_64
   nvcc -O3 -cudart static \
     -gencode=arch=compute_70,code=sm_70 \
     -gencode=arch=compute_80,code=sm_80 \
     -gencode=arch=compute_86,code=sm_86 \
     -gencode=arch=compute_89,code=sm_89 \
     --shared -Xcompiler -fPIC \
     -I"$JAVA_HOME/include" -I"$JAVA_HOME/include/linux" \
     src/main/cuda/clans_fr.cu \
     -o src/main/resources/native/linux-x86_64/libclans_cuda.so
   ```
   Then either:
   - **Bundle into `target/clans.jar`:** run `mvn package -P-cuda` (or `mvn test-compile package -P-cuda`), **or**
   - **Use alongside an existing `clans.jar` without rebuilding Java:** copy `libclans_cuda.so` next to `clans.jar` and run:
     ```bash
     java -Djava.library.path=. -Xmx16g -jar clans.jar -load project.clans -gpu T
     ```

   > **Note (GPU machine without JDK headers):** If the GPU node only has a JRE (missing `$JAVA_HOME/include/jni.h`), copy the `include/` directory from a Linux JDK 21 installation (specifically `jni.h` and `linux/jni_md.h`) and pass `-I/path/to/jdk-include -I/path/to/jdk-include/linux` to `nvcc`.

### B. Windows — Maven & CUDA DLL (`clans_cuda.dll`) build

1. **Java-only build (PowerShell or CMD, JDK 21+ & Maven 3.8+):**
   ```powershell
   mvn clean package
   ```
   `pom.xml`'s `cuda` profile only triggers on Linux (`/usr/bin/nvcc`), so Windows builds `target/clans.jar` cleanly out of the box (and bundles `clans_cuda.dll` if you place it in `src\main\resources\native\windows-x86_64\clans_cuda.dll` before packaging).

2. **Compile `clans_cuda.dll` with CUDA Toolkit + Visual Studio MSVC:**
   Open **"x64 Native Tools Command Prompt for VS"** (so `cl.exe` and the Windows SDK are on `PATH`, with NVIDIA CUDA Toolkit installed and `JAVA_HOME` pointing to JDK 21):
   ```bat
   mkdir src\main\resources\native\windows-x86_64
   nvcc -O3 -cudart static ^
     -gencode=arch=compute_70,code=sm_70 ^
     -gencode=arch=compute_80,code=sm_80 ^
     -gencode=arch=compute_86,code=sm_86 ^
     -gencode=arch=compute_89,code=sm_89 ^
     --shared ^
     -I"%JAVA_HOME%\include" -I"%JAVA_HOME%\include\win32" ^
     src\main\cuda\clans_fr.cu ^
     -o src\main\resources\native\windows-x86_64\clans_cuda.dll
   ```
   *(Add `-allow-unsupported-compiler` if your installed Visual Studio version is newer than the CUDA Toolkit's official cutoff, or narrow `-gencode` to your local GPU architecture such as `-arch=sm_86` for faster compilation.)*

   Then either:
   - **Bundle into `target\clans.jar`:** run `mvn package` (Maven packages everything inside `src\main\resources` into the fat-JAR so `java -jar target\clans.jar -gpu T` finds `clans_cuda.dll` automatically), **or**
   - **Use alongside an existing `clans.jar`:** place `clans_cuda.dll` in the same directory as `clans.jar` (or in a folder on `PATH`) and run:
     ```powershell
     java -Djava.library.path=. -Xmx16g -jar clans.jar -load project.clans -gpu T
     ```

### C. Recompiling Java classes alone (when `target/clans.jar` dependencies haven't changed)

If you modify only Java sources (`.java`) and want a fast rebuild without re-downloading plugins or touching native code:
```bash
mvn compile jar:jar shade:shade
```
Or to skip tests temporarily after editing a single source:
```bash
mvn package -DskipTests -P-cuda
```
