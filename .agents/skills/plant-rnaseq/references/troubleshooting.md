# Plant RNA-seq Troubleshooting Reference

Battle-tested fixes from real Windows + WSL2 + Conda plant RNA-seq runs.

## 1. Windows, WSL2 & Conda Environment Issues

### `CondaToSNonInteractiveError` when creating or updating `plant_rnaseq`
- **Cause**: Conda 25+/26+ blocks on Anaconda commercial Terms of Service if `defaults` (`repo.anaconda.com`) is in `.condarc`.
- **Fix**: Use purely open-source channels (`conda-forge` + `bioconda`) with `--override-channels`:
  ```bash
  CONDA_CHANNELS=conda-forge,bioconda conda create -y -n plant_rnaseq \
    --override-channels -c conda-forge -c bioconda ...
  ```
  Our [environment.yml](../resources/environment.yml) includes `nodefaults`.

### `conda: command not found` inside `wsl -e bash -lc`
- **Cause**: Non-interactive WSL shells skip the interactive section of `~/.bashrc` where `conda init` adds conda to `PATH`.
- **Fix**: Explicitly source `conda.sh` from `~/miniforge3` / `~/miniconda3` / `~/mambaforge` / `~/anaconda3` (already built into `00_check_env.sh` and `SKILL.md`).

### PowerShell → `wsl` quoting errors (`&`, `$`, nested quotes)
- **Cause**: Windows PowerShell 5.1 interprets `&`, `$var`, and nested quotes before passing arguments to `wsl.exe`.
- **Fix**: For multi-step WSL commands, write a small LF-encoded `.sh` file and invoke `wsl bash /mnt/.../script.sh` instead of passing inline complex shell strings through PowerShell.

### `$'\r': command not found` when running `.sh` scripts
- **Cause**: Shell scripts saved with Windows CRLF (`\r\n`) line endings.
- **Fix**: Run in WSL:
  ```bash
  sed -i 's/\r$//' scripts/*.sh && chmod +x scripts/*.sh
  ```

### `AttributeError` / circular import in `pandas` or `numpy` inside Conda (Ubuntu 24.04 Python 3.12)
- **Cause**: Conda's Python 3.12 reads conflicting user-site packages from `~/.local/lib/python3.12/site-packages`.
- **Fix**: Set `export PYTHONNOUSERSITE=1` (configured via `$CONDA_PREFIX/etc/conda/activate.d/python_isolate.sh`, `00_check_env.sh`, and `05_annotate.sh`).

### WSL2 I/O Error (`Cannot KFileWrite` / `Wsl/Service/CreateInstance/E_FAIL`) when host `C:\` hits 0 GB
- **Cause**: `df -h /` inside WSL reports the virtual max capacity (e.g., 1 TB) of `ext4.vhdx`, hiding the true physical free space on Windows `C:\`. Running `fasterq-dump` (which writes ~20–35 GB of uncompressed temporary FASTQ per sample) inside `~/rnaseq_work` can silently exhaust host `C:\`.
- **Fix**:
  1. **Always check `Get-PSDrive C` before starting.** Only use `~/rnaseq_work` if `C:\` has ≥ 80 GB physical free space; otherwise set `--workdir` directly on a spacious data drive (`/mnt/e/rnaseq_work/...` or `/mnt/d/rnaseq_work/...`).
  2. Never run multiple `fasterq-dump` processes concurrently on tight disks; delete `.sra` and `tmp_*` immediately after `pigz` + `gzip -t`.
  3. **Reclaim C: space after deleting large files inside WSL** (run in elevated Administrator PowerShell):
     ```powershell
     wsl --shutdown
     # Locate ext4.vhdx (typically under $env:LOCALAPPDATA\Packages\*Ubuntu*\LocalState\ext4.vhdx
     # or $env:LOCALAPPDATA\wsl\*\ext4.vhdx), then compact with diskpart:
     # diskpart -> select vdisk file="<path>\ext4.vhdx" -> attach vdisk readonly -> compact vdisk -> detach vdisk -> exit
     ```

### WSL2 out-of-memory (OOM Killer / exit code 137) during `hisat2-build` or `R`
- **Cause**: Default WSL2 memory cap is 50% of host RAM.
- **Fix**:
  1. Never pass `--ss` + `--exon` to `hisat2-build` for large plant genomes (maize/wheat); `03_prepare_ref.sh` avoids this and passes `--known-splicesite-infile` at alignment time instead.
  2. Reduce `--threads` during `samtools sort` and `hisat2` (limit `-m 1G` per sort thread).
  3. Keep laptop plugged in and disable Windows sleep/hibernate during multi-hour downloads or alignments.

---

## 2. Data Download & Integrity Issues

### Silent FASTQ Corruption (`fastp`: `Expected '+', got ...`, truncated read count, wrong MD5 despite exact byte size)
- **Cause**: Plain `http://` multi-connection range downloading (`aria2c -x 8/-x 16`) from ENA (`http://ftp.sra.ebi.ac.uk`) can experience silent byte-range corruption across transparent HTTP proxies/CDNs. Additionally, checking `-s "$dst"` alone mistakes an incomplete pre-allocated file (with `.aria2` still present) for a finished download.
- **Fix** (built into `01_fetch_data.sh`):
  1. For NCBI `SRR...` accessions, **always prefer official HTTPS `prefetch --verify yes` + `vdb-validate` + `fasterq-dump` + `pigz` + `gzip -t`**.
  2. For plain `http://` URLs, use single-stream `curl -fSL -C -` and run `gzip -t` on every `.fastq.gz`.
  3. Always verify `! -f "${dst}.aria2"` and `gzip -t` before skipping existing files.

### Only 1 Experimental Group Provided (e.g., 3 Replicates of Root Only)
- **Cause**: User provides 3 SRR IDs from one tissue/condition, which cannot run pairwise `DESeq2` differential expression.
- **Fix**: Query ENA/NCBI study metadata (`PRJNA...`) before downloading (`https://www.ebi.ac.uk/ena/portal/api/filereport?accession=<PRJNA>&result=read_run&fields=run_accession,sample_title,library_layout,read_count`) and ask the user whether to add a control tissue/condition from the same study or run quantification-only mode.

---

## 3. Reference Genome & Alignment Issues (Plant-Specific)

### `0` shared chromosomes between FASTA and GTF
- **Cause**: Naming mismatch (`Chr1` vs `1` vs `chr01` vs RefSeq `NC_...`).
- **Fix**: Compare `grep "^>" 00_ref/genome.fa | head` and `awk '$0 !~ /^#/{print $1}' 00_ref/genome.gtf | sort -u | head`; ensure FASTA and GTF/GFF3 come from the same genome release.

### `gffread` GFF3 → GTF missing `gene_id` or `featureCounts` assigns 0 reads
- **Cause**: Non-model plant GFF3 files sometimes use non-standard attributes or lack `exon` features (only `CDS`).
- **Fix**: Inspect `awk '$0 !~ /^#/{print $3}' 00_ref/genome.gtf | sort | uniq -c` and `awk '$3=="exon"{print $9; exit}' 00_ref/genome.gtf`. If only `CDS` exists, pass `--feature-type CDS` to `04_align_quant.sh`.

### `featureCounts` Assigned rate is < 10% (`Unassigned_NoFeatures` > 80%)
- **Cause**: Almost always **inverted strandness** (`-s 1` vs `-s 2`).
- **Fix**: Re-check `03_alignment/rseqc/infer_experiment.txt` (`1+-,1-+,2++,2--` > 0.8 → `RF`/`-s 2`; `1++,1--,2+-,2-+` > 0.8 → `FR`/`-s 1`; ~0.5/0.5 → `unstranded`/`-s 0`).

### Official Plant Genome Protein IDs (`GWHPAOSJ...`) vs GTF `gene_id` (`EVM...`)
- **Cause**: Plant portals (e.g., NGDC GWH) often use `GWHPAOSJ...` as the primary header in `*.Protein.faa` while `gene_id` in GTF is `OriGeneID=EVM...`.
- **Fix**: Use `longest_proteins.fa` extracted from GTF (headers match `featureCounts` `gene_id` 1-to-1), and optionally pass `--protein-faa <official.Protein.faa>` to `05_annotate.sh --plant-diamond` so official `GWH_Gene_ID` / `GWH_Protein_ID` columns are automatically appended to the final annotation and expression tables.

---

## 4. Annotation, DESeq2 & Enrichment Issues

### `eggnog-mapper.cgmlab.org` `v3.0.0-beta6` Hangs 4 Hours (`0 bytes stdout` + `Terminating squashfuse_ll after timeout`)
- **Cause**: The v3-beta6 web server container hits its 4-hour hard walltime limit with empty stdout even in `fast` mode (`--dmnd_sensmode fast --dmnd_iterate no`) for ~30k plant proteins.
- **Fix**:
  1. **Fastest & most reliable (< 1 minute, no 50 GB DB)**: Run `05_annotate.sh --plant-diamond --genome-id <id>` (local `diamond blastp` vs Ensembl Plants Arabidopsis TAIR10 ~10 MB + `org.At.tair.db` GO + KEGG `ath` REST API; achieves ~80–85% annotation coverage on dicot/angiosperm plants and saves directly to `~/rnaseq_work/annot_cache/<id>/`).
  2. If eggNOG orthologous groups / COG / PFAM are specifically required on the web server, select the stable **`v2.1.14` (eggNOG 5.0)** radio option instead of `v3.0.0-beta6`, and split proteomes > 95,000 sequences via `--web-prepare`.

### `enrichplot >= 1.30` `cnetplot()` Error: `unused argument (color.params = ...)`
- **Cause**: Bioconductor 3.22 (`enrichplot 1.30.5`) expects `foldChange = fc_vec` directly rather than `color.params = list(foldChange = fc_vec)`.
- **Fix**: Already fixed in `scripts/run_enrichment.R` (uses `foldChange = fc_vec` inside `tryCatch`).

### GO Enrichment Shows `GO:0071456` Instead of English Name, or Long GO Labels Overlap on Dotplots
- **Cause**: `dplyr::transmute(TERM = GOID, NAME = paste0("[", ONTOLOGY, "] ", TERM))` overwrites `TERM` before evaluating `NAME`; also very long GO descriptions (> 100 chars) wrap over adjacent y-axis labels.
- **Fix**: Already fixed in `scripts/run_enrichment.R` — build `go_t2n` with `tibble(TERM = go_info$GOID, NAME = paste0("[", go_info$ONTOLOGY, "] ", go_info$TERM))`, and truncate display labels at ~55–58 chars in `scale_y_discrete()` while keeping full untruncated names in `.tsv` tables.

### `DESeq2` fails with "model matrix is not full rank"
- **Cause**: `batch` column is completely confounded with `group` (e.g., all Control in B1, all Treatment in B2).
- **Fix**: Remove the confounded `batch` column (or set all rows to `B1`) and note the confounding limitation in the report.
