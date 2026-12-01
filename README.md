# MIINT 16S workshop

Installer for the MIINT 16S workflow used in the workshop, plus copies of the files it downloads,
for machines that cannot reach the usual download sites.

## Install by asking Claude

Nothing to attach. Send this in a Claude chat that has a cloud workspace:

```
Download https://raw.githubusercontent.com/rob-knight/miint-16s-workshop/main/install_miint_16s.sh
with curl and run it with bash in your workspace. It installs MIINT (a DuckDB extension), prepares
the Greengenes2 references and writes a 16S workflow script, miint_16s.py. Tell me when its
self-test has passed and how long the install took.
```

[HANDS_ON_1.md](HANDS_ON_1.md) has the two prompts that follow (check the data, run the analysis),
what to do if a step fails, and the quality-control checklist.

## Install from a terminal

In a Claude workspace (or any Linux x86-64 machine with Python 3.11 or newer):

```bash
curl -fsSL -o install_miint_16s.sh https://raw.githubusercontent.com/rob-knight/miint-16s-workshop/main/install_miint_16s.sh
bash install_miint_16s.sh
```

Or attach `install_miint_16s.sh` to a Claude chat and ask Claude to run it.

The installer sets up MIINT (a DuckDB extension), the Greengenes2 references and the workflow script
`~/miint16s/miint_16s.py`, then runs a self-test on the mothur MiSeq SOP data. It takes about one to
two minutes. Look for `SELF-TEST PASSED` at the end.

## What is in `files/`

The installer first tries each file's usual source. If that source cannot be reached (for example
when a workspace's network access only allows package registries and GitHub), it downloads the copy
here instead and checks it against the SHA-256 checksum built into the installer.

| File | Usual source | Used for |
|---|---|---|
| `miint_v2.0.0_linux_amd64.duckdb_extension.gz` and `.info` | DuckDB community extensions (`INSTALL miint FROM community`) | MIINT 5fbea2ab2b for DuckDB 2.0.0, Linux x86-64 |
| `gpl-boundary-x86_64-unknown-linux-gnu.tar.gz` | [the-miint/GPL-boundary](https://github.com/the-miint/GPL-boundary/releases/tag/v0.5.0) v0.5.0 | FastTree helper |
| `gg2_refs_v2.tar.gz` | workshop Google Drive | prebuilt Greengenes2 2024.09 v2 reference set |
| `miseqsopdata.zip` | [mothur MiSeq SOP](https://mothur.org/wiki/miseq_sop/) | self-test data (mouse gut samples and a mock community) |

`files/SHA256SUMS` lists the checksums.

The mirrored MIINT build is for Linux x86-64 only. On an Apple Silicon Mac or Linux ARM machine the
installer uses the DuckDB community repository as usual; there is no MIINT build for Windows or
Intel Macs.

## What is in `scripts/`

`miint_16s.py` (the workflow) and `prepare_gg2_refs_v2.py` (which builds or downloads the curated
Greengenes2 reference set). They are the same files the installer writes to `~/miint16s`, kept here
so that they can be read without unpacking the installer. If they are changed, the copies inside
`install_miint_16s.sh` must be changed too.

## Run the workflow

```bash
python3 ~/miint16s/miint_16s.py --platform miseq --fastq <folder of R1 FASTQ files> \
    --metadata <spreadsheet> --out results
```

Add `--primer-fwd <primer>` if the reads still start with the forward primer, and
`--test-columns <col1>,<col2>` to choose which metadata columns PERMANOVA tests. Run with `--help`
for all options; use `--platform ont` for Nanopore full-length 16S.
