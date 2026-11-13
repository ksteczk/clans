# CLANS (Modernized Java 21 / High-Performance Edition)

CLANS (*Cluster Analysis of Sequences*) is a Java application for visualizing and clustering protein sequences in 2D/3D using the Fruchterman-Reingold force-directed layout algorithm over pairwise BLAST/PSI-BLAST sequence similarities.

## Quick Start

### Compile & Test (Linux & Windows — requires JDK 21+ and Maven 3.8+)

```bash
mvn clean package
```

- Runs the JUnit 5 regression, Material UI, and CLI test suite (`mvn test`) and builds the runnable fat-JAR at `target/clans.jar`.
- Bundles the `material-ui-swing` (`MaterialLiteTheme`) Look & Feel and automatically declares `Add-Opens` in `MANIFEST.MF` so `java -jar target/clans.jar` works on Java 21 without extra JVM flags.
- **Linux with CUDA Toolkit (`/usr/bin/nvcc`):** The Maven `cuda` profile activates automatically, compiles `src/main/cuda/clans_fr.cu` into `src/main/resources/native/linux-x86_64/libclans_cuda.so`, and embeds it in `target/clans.jar`.
- **Windows / Java-only build:** If `nvcc` is not present on Linux (or on Windows), Maven skips CUDA compilation (`-P-cuda`) and packages any prebuilt native libraries found under `src/main/resources/native/`.
- To compile or recompile only the CUDA JNI library (`libclans_cuda.so` on Linux or `clans_cuda.dll` on Windows using *x64 Native Tools Command Prompt for VS* + `nvcc`) and either embed it into `target/clans.jar` or use it beside an existing JAR via `-Djava.library.path=.`, see **Section 1 & Section 7** in [CLI_OPTIONS.md](CLI_OPTIONS.md).
- To print all available CLI flags:

```bash
java -jar target/clans.jar -help
```

## Key Features & Modernization Highlights

- **High-performance Fruchterman-Reingold engine:** Decoupled from Swing, built on flat primitive Structure-of-Arrays (SoA) and Compressed Sparse Row (CSR) adjacency structures with a persistent worker thread pool (`-cpu`) and optional CUDA GPU acceleration (`-gpu T`, with automatic safe fallback to CPU).
- **Corrected momentum physics enabled by default (`-fixmomentum T`):** Preserves previous-round movement vectors (pass `-fixmomentum F` to restore legacy zeroing behavior).
- **BLAST+ (`blastp` + `makeblastdb`) default backend:** Multi-threaded using `-num_threads <cpu> -mt_mode 1` (configurable via `-mt_mode 0|1|2`), with `-blastpgp` to switch back to legacy `blastpgp` + `formatdb`.
- **Project-isolated BLAST caching:** Automatically writes intermediate HSP checkpoints to `tmpblasthsp_<basename>.txt` (overridable via `-tmpblasthsp <file>`) with process-isolated temporary files.
- **Multi-threaded sequence addition (`-olddata` + `-newseqs`):** Works reliably with `-cpu > 1` and supports headless `-saveto` export.

See [CLI_OPTIONS.md](CLI_OPTIONS.md) for full documentation of all command-line flags, `clans.conf` usage, cache behavior, and build details.
