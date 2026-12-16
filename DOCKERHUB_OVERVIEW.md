# ClinMeta — Offline Clinical mNGS Pathogen Analysis

**ClinMeta** is a **100% offline-capable** Oxford Nanopore clinical metagenomics (mNGS) pathogen analysis platform with a built-in **Web GUI**, **multi-sample FIFO queue**, and interactive clinical reporting.

Source code & `docker-compose.yml`: [https://github.com/cylin2022/CDC_clinical](https://github.com/cylin2022/CDC_clinical)

---

## Hardware Requirements

- **Memory (RAM)**: **≥ 128 GB** recommended for the full `Kraken2 PlusPF` (~117 GB) database (smaller custom runs or UI browsing can use less).
- **Storage**: **≥ 200 GB** free SSD/NVMe space (`Kraken2 PlusPF` ~117 GB + Hostile human indices ~20 GB + DIAMOND/panel refs + sample outputs).
- **CPU**: **16+ cores** recommended.
- **Shared Memory (optional)**: `--shm-size=32g` enables `/dev/shm` RAM-backed indexing during competitive `minimap2` validation.

---

## Quick Start

Before starting, prepare a local workspace folder containing four subdirectories:
`data/input`, `data/output`, `data/databases`, and `data/references`.

### Option 1 — Docker Desktop (GUI, Cross-Platform: Windows / macOS / Linux)

> **Cross-platform GUI launch**: Works identically on **Windows, macOS, and Linux** using Docker Desktop's folder picker—no terminal commands required.

1. Open **Docker Desktop**, search for **`lsbnb/cdc-nanopore-offline`** in the Docker Hub search bar (or run `docker pull lsbnb/cdc-nanopore-offline:latest`), and click **Pull**.
2. Open **Settings → Resources** and allocate sufficient **Memory** (≥ 128 GB for the full Kraken2 PlusPF database; smaller runs and UI exploration can use less) and **Disk space** (≥ 200 GB).
3. Go to the **Images** tab, find **`lsbnb/cdc-nanopore-offline:latest`**, click **Run**, and expand **Optional settings**:
   - **Container name**: `clinmeta-offline`
   - **Host port**: `8080` (maps to container port `8080`; change Host port to `8088` if `8080` is already in use)
   - **Volumes**:

     | Host path | Container path | Purpose |
     |---|---|---|
     | `./data/databases` | `/data/databases` | Kraken2 PlusPF & DIAMOND viral DB |
     | `./data/references` | `/data/references` | Hostile human-masked index & pathogen panel |
     | `./data/input` | `/data/input` | Sample FASTQ folders (`<sample_id>/dna`, `cdna`) |
     | `./data/output` | `/data/output` | BAMs, Sankey/HTML reports, `jobs.db` |

   - **Environment variables** *(only needed if downloading databases on first launch)*:
     - `CDC_ZENODO_BUNDLE_URL=<your-zenodo-bundle-url>`
     - `CDC_AUTO_DOWNLOAD_K2=true`
4. Click **Run**. Monitor startup progress in the container's **Logs** tab, then open **`http://localhost:8080`** in your browser.

---

### Option 2 — CLI Standard Offline Run (Existing Local Databases)

```bash
docker pull lsbnb/cdc-nanopore-offline:latest
mkdir -p data/{input,output,databases,references}

docker run -d \
  --name clinmeta-offline \
  -p 8080:8080 \
  --shm-size=32g \
  -v "$PWD/data/databases:/data/databases" \
  -v "$PWD/data/references:/data/references" \
  -v "$PWD/data/input:/data/input:ro" \
  -v "$PWD/data/output:/data/output" \
  lsbnb/cdc-nanopore-offline:latest
```

> **Tip**: `--shm-size=32g` is optional—it enables `/dev/shm` RAM-backed indexing during competitive `minimap2` validation (omit it on smaller hosts to fall back to disk). Change `-p 8080:8080` to `-p 8088:8080` if port `8080` is busy.

---

### Option 3 — CLI First-Time Auto-Download

Automatically downloads the reference bundle from Zenodo and `Kraken2 PlusPF` (~117 GB) from AWS S3 on first startup:

```bash
docker run -d \
  --name clinmeta-offline \
  -p 8080:8080 \
  --shm-size=32g \
  -e CDC_ZENODO_BUNDLE_URL="<your-zenodo-bundle-url>" \
  -e CDC_ZENODO_BUNDLE_SHA256="<optional-sha256>" \
  -e CDC_AUTO_DOWNLOAD_K2=true \
  -v "$PWD/data/databases:/data/databases" \
  -v "$PWD/data/references:/data/references" \
  -v "$PWD/data/input:/data/input:ro" \
  -v "$PWD/data/output:/data/output" \
  lsbnb/cdc-nanopore-offline:latest
```

### Verify Startup

```bash
docker logs -f clinmeta-offline
```

Once ready, open **`http://localhost:8080`** (or `http://<server-ip>:8080`) in your browser, or check `http://localhost:8080/api/health`.

---

## Key Web GUI Features

- **Multi-Sample FIFO Queue**: Built-in directory browser, live stage/progress bar, and automatic CPU/RAM/shm resource scaling.
- **Interactive Sankey & Kraken2 Reports**: Dynamic `Square-root / Log10 / Linear` bandwidth scaling keeps low-abundance viral and fungal pathogens clearly visible alongside dominant flora.
- **DIAMOND Unknown-Virus Screening Table**: Real-time text search, `Min Bitscore` / `Min Identity` filters, quick presets, and click-to-rank sorting across all columns.
- **One-Click Exports**: Full printable **PDF report**, Influenza consensus FASTA, and cohort CSV/TSV/HTML summaries.

---

## Directory Layout (`./data/`)

```text
./data/
  ├── input/       # <sample_id>/dna/*.fastq.gz & <sample_id>/cdna/*.fastq.gz
  ├── output/      # Analysis results, BAMs, HTML/Sankey reports, jobs.db
  ├── databases/   # kraken2/k2_pluspf_20261022/ (~117 GB) + viral_refseq_prot/ (~331 MB)
  └── references/  # human-masked* (~20 GB) + pathogen_panel/ (69 genomes, ~136 MB)
```

---

## Pipeline & Included Tools

- **Workflow**: `chopper` QC → `hostile` host removal → `Kraken2` → competitive `minimap2` validation → `DIAMOND blastx` unknown-virus screen → **Sankey & HTML/PDF reports**
- **Tools**: `Python 3.12` · `chopper 0.15.0` · `hostile 2.0.2` · `minimap2 2.31` · `kraken2 2.17.2` · `samtools 1.25` · `diamond 2.2.8` · `seqkit 2.14.0` · `pigz 2.8`

---

## Environment Variables

| Variable | Default | Purpose |
|---|---|---|
| `CDC_PORT` | `8080` | Web GUI port inside container |
| `CDC_INPUT_DIR` / `CDC_OUTPUT_DIR` | `/data/input` / `/data/output` | Sample I/O paths |
| `CDC_DB_DIR` / `CDC_REF_DIR` | `/data/databases` / `/data/references` | Database & reference paths |
| `CDC_ZENODO_BUNDLE_URL` | `""` | Auto-download ref bundle if missing |
| `CDC_ZENODO_BUNDLE_SHA256` | `""` | Optional SHA256 checksum for Zenodo bundle |
| `CDC_AUTO_DOWNLOAD_K2` | `false` | Auto-download Kraken2 PlusPF from AWS S3 |
| `CDC_BUILD_THREADS` | `16` | Threads for startup index building |
