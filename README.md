# CLANS (v0.2.0)

Fork of [proteinevolution/clans](https://github.com/proteinevolution/clans) — **CLANS** (*Cluster Analysis of Sequences*), originally created by **Tancred Frickey** and **Andrei Lupas**.

CLANS is a Java application for visualizing and clustering protein sequences (or arbitrary pairwise similarity graphs) in 2D/3D using the Fruchterman–Reingold force-directed layout algorithm.

> **Citation:**
> Frickey, T., & Lupas, A. (2004). CLANS: a Java application for visualizing protein families based on pairwise similarity. *Bioinformatics*, 20(18), 3702–3704. https://doi.org/10.1093/bioinformatics/bth444

---

## Precompiled Version

A ready-to-run cross-platform fat-JAR is provided at [dist/clans.jar](dist/clans.jar) (built with Java 8 bytecode compatibility and `MANIFEST.MF` `Add-Opens` attributes, so it runs directly on **Java 8 through Java 21+** on both Linux and Windows):

```bash
# Launch GUI
java -Xmx4g -jar dist/clans.jar

# Print all CLI options
java -jar dist/clans.jar -help
```

`dist/clans.jar` bundles precompiled native CUDA JNI libraries for both **Linux** (`libclans_cuda.so`, CUDA 11.8) and **Windows** (`clans_cuda.dll`, CUDA 13.5). If no compatible NVIDIA driver/GPU is present, CLANS automatically falls back to the multi-threaded CPU engine.

---

## Summary of Changes in This Fork

- **Layout engines & CUDA:** Decoupled from Swing (`SoA` + `CSR` adjacency structures, persistent worker pool via `-cpu`), corrected momentum carry-over (`-fixmomentum T` by default; `-fixmomentum F` restores legacy behavior), optional CUDA GPU acceleration (`-gpu T` in CLI and `Misc -> Use CUDA GPU acceleration` in the GUI), 5 iterative CPU/GPU layout engines (`F-R`, `ForceAtlas2 / LinLog`, `Graph-UMAP`, `Graph t-SNE`, `Graph-AnchorMap`) selectable via `-layout`, the `Layout` menu, or the clickable HUD engine pill, and a default GUI refresh interval of 100 iterations.
- **BLAST+ and caching:** Uses NCBI BLAST+ (`blastp` + `makeblastdb`, `-mt_mode 1`) by default (`-blastpgp` switches back to legacy BLAST), isolates `tmpblasthsp_<basename>.txt` checkpoints per dataset, and supports multi-threaded incremental sequence addition (`-olddata` + `-newseqs`).
- **External similarity & metadata import:** Added `-infile_bitscores` (`id1<TAB>id2<TAB>score`, optional `-max_score` and `-threshold_score` mapping, automatic header skipping) and `-import_descriptions` / `File -> Import sequence descriptions...` (`id<TAB>description`).
- **Visualization & figure export:** Added `File -> Generate image...` (antialiased transparent PNG and Vector PDF 1.4 export with external legend band, outline controls, and fast live preview), adaptive/superfamily quantile edge color scaling, edge opacity presets, and a FlatLaf "Scientific Studio" interface (Light default with live Dark theme toggle, right-hand scrollable Inspector sidebar, and floating `Round` + clickable `CPU`/`GPU` viewport HUD pills).
- **Documentation & tests:** Full CLI reference in [CLI_OPTIONS.md](CLI_OPTIONS.md), extended guide in [CLANS_Encyclopedia.pdf](CLANS_Encyclopedia.pdf) (XeLaTeX sources in [docs/clans_encyclopedia/](docs/clans_encyclopedia/)), and JUnit 5 unit/regression tests under [tests/java/](tests/java/).

---

## Building from Source (Linux & Windows)

### Requirements
- **JDK 21+** (`java -version`, `javac -version`) — main sources compile to Java 8 bytecode (`--release 8`), while the JUnit 5 test suite targets Java 21.
- **Apache Maven 3.8+** (`mvn -version`)
- **Runtime search tools (optional, only for FASTA BLAST runs):** NCBI BLAST+ (`blastp`, `makeblastdb`) or legacy BLAST (`blastpgp`, `formatdb`).

### Build & Test
```bash
mvn clean package
```

This compiles all sources, runs the JUnit 5 test suite (`mvn test`), and packages a self-contained executable JAR at `target/clans.jar`.

- To skip tests during quick local rebuilds:
  ```bash
  mvn -DskipTests package
  ```
- **CUDA native libraries (optional):**
  - On Linux, if `/usr/bin/nvcc` is present, `mvn package` automatically compiles `src/main/resources/native/linux-x86_64/libclans_cuda.so` (pass `-P-cuda` for a Java-only build).
  - On Windows (or custom Linux CUDA paths/architectures), see **Section 7** of [CLI_OPTIONS.md](CLI_OPTIONS.md) for `nvcc` commands to compile `clans_cuda.dll` / `libclans_cuda.so` and bundle it into `target/clans.jar`.

---

## Acknowledgments

CLANS was originally developed by **Tancred Frickey** and **Andrei Lupas** at the Max Planck Institute for Biology (Tübingen), with further community contributions in [proteinevolution/clans](https://github.com/proteinevolution/clans). This fork builds directly on their work.
