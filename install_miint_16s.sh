#!/usr/bin/env bash
# MIINT 16S workshop setup: MIINT + Greengenes2 references + workflow.
# Tested 2026-11-30 in a Claude cloud workspace (Linux x86-64, 2 cores, 7 GB RAM, Python 3.13).
#
# Usage:  bash install_miint_16s.sh [--refs auto|prebuilt|scratch] [--no-selftest]
#   --refs auto      (default) use a prebuilt Greengenes2 reference set if one can be found: a file
#                    named gg2_refs_v2.tar.gz next to this installer or attached to the chat, or the
#                    workshop copy on Google Drive. Otherwise build it from the Greengenes2 release.
#   --refs prebuilt  require a prebuilt set; stop with an error if none is found.
#   --refs scratch   always build from the Greengenes2 release (about 25 min on 16 cores; much
#                    longer on a small machine).
# Environment variables do the same: GG2_REFS_SOURCE=auto|prebuilt|scratch, and
# GG2_REFS_URL=<path or URL> to name a specific prebuilt archive. RUN_SELFTEST=0 skips the self-test.
#
# Workshop mirror: if the DuckDB community repository, the FastTree helper's GitHub release, Google
# Drive or the mothur download site cannot be reached (for example from a Claude workspace whose
# network access is limited to package registries and GitHub), the files are fetched instead from
# $MIINT_MIRROR (default: the files/ folder of github.com/rob-knight/miint-16s-workshop) and checked
# against the SHA-256 checksums below. The mirrored MIINT build is for Linux x86-64 with DuckDB 2.0.0.
#
# Installs into $MIINT_HOME (default ~/miint16s):
#   miint_16s.py         the workflow (MiSeq or ONT 16S, FASTQ + metadata -> diversity)
#   prepare_gg2_refs_v2.py  builds the Greengenes2 v2 reference files
#   gg2_refs/            Greengenes2 2024.09 v2 references (~0.3 GB); ~/gg2_refs links to it
#   selftest/            a run on the mothur MiSeq SOP data, checked against its mock community
#
# Then tell Claude, for example:
#   "Run ~/miint16s/miint_16s.py --platform miseq --fastq <folder> --metadata <sheet> --out results"
#   (or --platform ont for Nanopore full-length 16S)
set -euo pipefail
MIINT_HOME="${MIINT_HOME:-$HOME/miint16s}"
RUN_SELFTEST="${RUN_SELFTEST:-1}"
REFS_SOURCE="${GG2_REFS_SOURCE:-auto}"
while [ $# -gt 0 ]; do
  case "$1" in
    --refs) REFS_SOURCE="${2:-}"; shift; [ $# -gt 0 ] && shift ;;
    --refs=*) REFS_SOURCE="${1#--refs=}"; shift ;;
    --no-selftest) RUN_SELFTEST=0; shift ;;
    -h|--help) sed -n '2,/^set -euo/p' "${BASH_SOURCE[0]}" | sed '$d' | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "Unknown option: $1 (try --help)"; exit 2 ;;
  esac
done
case "$REFS_SOURCE" in
  auto|prebuilt|scratch) ;;
  *) echo "--refs (or GG2_REFS_SOURCE) must be auto, prebuilt or scratch, not '$REFS_SOURCE'"; exit 2 ;;
esac
INSTALLER_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
START_DIR="$PWD"
mkdir -p "$MIINT_HOME"
cd "$MIINT_HOME"
log() { echo "[$(date +%T)] $*"; }

# ---------------------------------------------------------------- workshop mirror on GitHub
MIINT_MIRROR="${MIINT_MIRROR:-https://raw.githubusercontent.com/rob-knight/miint-16s-workshop/main/files}"
mirror_sha256() {
  case "$1" in
    miint_v2.0.0_linux_amd64.duckdb_extension.gz)   echo dac4c0cc544d85c0a59f981cb37742208083927b7e62a26acadcbc74e1e3808b ;;
    miint_v2.0.0_linux_amd64.duckdb_extension.info) echo 681fe6a316e8d844ab6911c08a77b7398299d39f3e7de9afef2e8c54b2dae203 ;;
    gpl-boundary-x86_64-unknown-linux-gnu.tar.gz)   echo 788da7d7eb71e1deb6ea8dfec12cecd3b24520aedbffeb65e21a5867cc59d98f ;;
    miseqsopdata.zip)                               echo 728f7544824f8ca0223618b18bb60fce6a5dc20ae3d476267dbd5cf5594a35d4 ;;
    gg2_refs_v2.tar.gz)                             echo 4464e990f38e676f75c629ded0f08157b5c1da42a4cabd7945ac95a1dc3380d0 ;;
  esac
}
# fetch_mirror NAME DEST: download one file from the workshop mirror and check its checksum
fetch_mirror() {
  log "  downloading $1 from $MIINT_MIRROR"
  curl -fsSL --retry 3 -o "$2" "$MIINT_MIRROR/$1" || { echo "Could not download $MIINT_MIRROR/$1"; return 1; }
  if [ "$(sha256sum "$2" | cut -d' ' -f1)" != "$(mirror_sha256 "$1")" ]; then
    rm -f "$2"; echo "Checksum mismatch for $1 from $MIINT_MIRROR"; return 1
  fi
}

# ---------------------------------------------------------------- 1. Python packages + MIINT
log "Python packages"
# DuckDB 2.0 (needed for the current MIINT build) requires Python >= 3.11
if ! python3 -c 'import sys; sys.exit(sys.version_info < (3, 11))'; then
  echo "python3 is $(python3 --version 2>&1); DuckDB 2.0 needs Python 3.11 or newer."
  echo "One way: pip install uv && uv python install 3.12 && uv venv -p 3.12 ~/miint_venv, then rerun this"
  echo "script with ~/miint_venv/bin first on PATH."
  exit 1
fi
PIP="python3 -m pip install -q"
python3 -m pip install --help 2>/dev/null | grep -q -- --break-system-packages && PIP="$PIP --break-system-packages"
# MIINT has no build for DuckDB 2.0.1 yet; 2.0.0 works.
$PIP "duckdb==2.0.0" scikit-bio pandas openpyxl matplotlib
log "MIINT extension and its FastTree helper"
# MIINT_COMMUNITY_REPO (testing only) installs from another repository URL instead of 'community'
if ! python3 - <<'PY'
import os, sys
import duckdb
repo = os.environ.get("MIINT_COMMUNITY_REPO")
try:
    duckdb.connect().sql(f"FORCE INSTALL miint FROM '{repo}'" if repo else "INSTALL miint FROM community")
except duckdb.Error as e:
    print("  could not install MIINT from the DuckDB community repository:", str(e).splitlines()[0])
    sys.exit(1)
PY
then
  log "  using the workshop copy of MIINT instead"
  read -r plat dver < <(python3 -c "import duckdb; print(duckdb.connect().execute('PRAGMA platform').fetchone()[0], 'v' + duckdb.__version__)")
  if [ "$plat" != linux_amd64 ] || [ "$dver" != v2.0.0 ]; then
    echo "The workshop copy of MIINT is for linux_amd64 with DuckDB v2.0.0; this machine has $plat with DuckDB $dver."
    exit 1
  fi
  ext_dir="$HOME/.duckdb/extensions/$dver/$plat"
  mkdir -p "$ext_dir"
  fetch_mirror miint_v2.0.0_linux_amd64.duckdb_extension.gz "$ext_dir/miint.duckdb_extension.gz"
  gunzip -f "$ext_dir/miint.duckdb_extension.gz"
  # the .info file records that this build came from the community repository, so DuckDB accepts
  # its community signature when it is loaded
  fetch_mirror miint_v2.0.0_linux_amd64.duckdb_extension.info "$ext_dir/miint.duckdb_extension.info"
fi
if ! python3 - <<'PY'
import sys
import duckdb
c = duckdb.connect()
c.sql("LOAD miint")
print("  MIINT", c.execute("SELECT miint_version()").fetchall()[0][0])
try:
    r = c.execute("SELECT install_gpl_boundary()").fetchall()[0][0]
    print("  gpl-boundary:", r["message"])
except duckdb.Error as e:
    print("  could not install the FastTree helper (gpl-boundary) from GitHub:", str(e).splitlines()[0])
    sys.exit(1)
assert c.execute("SELECT phylogeny_fasttree_available()").fetchall()[0][0], "FastTree helper missing"
PY
then
  log "  using the workshop copy of the FastTree helper instead"
  [ "$(uname -s)/$(uname -m)" = Linux/x86_64 ] || { echo "The workshop copy of gpl-boundary is for Linux x86-64 only."; exit 1; }
  gpl_dir="${XDG_CACHE_HOME:-$HOME/.cache}/miint/bin"
  mkdir -p "$gpl_dir"
  tmp_tgz="$(mktemp)"
  fetch_mirror gpl-boundary-x86_64-unknown-linux-gnu.tar.gz "$tmp_tgz"
  tar -xzf "$tmp_tgz" -C "$gpl_dir" ./gpl-boundary
  rm -f "$tmp_tgz"
  chmod +x "$gpl_dir/gpl-boundary"
  python3 -c "
import duckdb
c = duckdb.connect(); c.sql('LOAD miint')
assert c.execute('SELECT phylogeny_fasttree_available()').fetchall()[0][0], 'FastTree helper missing'
print('  gpl-boundary: workshop copy installed')"
fi

# ---------------------------------------------------------------- 2. workflow files
log "writing workflow scripts"
cat > "$MIINT_HOME/miint_16s.py" <<'__EOF_MIINT__'
#!/usr/bin/env python3
"""MIINT 16S workflow: per-sample FASTQ files + a metadata spreadsheet -> diversity results.

Two platforms:
  miseq  Illumina amplicons (any primers). Forward reads trimmed to a fixed length (default
         150 nt) -> quality filter -> per-sample dereplication -> MAFFT -> Deblur -> de novo
         chimera removal -> features with >= 10 reads study-wide -> positive filter and
         taxonomy against Greengenes2 -> tree: each feature attached to the Greengenes2 tree at
         the common ancestor of its tied best hits (default), or --tree denovo for a de novo
         MAFFT + FastTree tree, midpoint-rooted.
  ont    Nanopore full-length 16S. Length/quality filter -> optional per-sample subsample ->
         minimap2 (map-ont) to one Greengenes2 sequence per species -> best-scoring hits
         (ties split with Woltka OGU) -> GG2 taxonomy and the GG2 tree sheared to the hits.

Then, for both: rarefaction, alpha diversity (observed features, Shannon [log2], Faith's PD),
beta diversity (unweighted and weighted normalized UniFrac, Bray-Curtis, Jaccard), PCoA,
PERMANOVA on categorical metadata columns, and PCoA plots.

Example:
  python3 miint_16s.py --platform miseq --fastq 'data/*_R1_001.fastq.gz' \
      --metadata metadata.xlsx --refs ~/gg2_refs --out results
"""
import argparse
import glob
import io
import os
import re
import sys
import time

import duckdb
import pandas as pd

# 16S identity thresholds for naming a taxon at each rank (Yarza et al. 2014, Nat Rev Microbiol)
RANK_IDENTITY = [("s__", 0.987), ("g__", 0.945), ("f__", 0.865), ("o__", 0.820),
                 ("c__", 0.785), ("p__", 0.750)]

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]", "K": "[GT]",
         "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "[ACGTN]"}

MAX_SECONDARY = 100  # reference hits kept per feature when looking for tied best hits (miseq)

timings = []


def lineage_consensus(lineages, min_fraction):
    """Lineage that at least min_fraction of the tied best hits agree on, rank by rank.

    1.0 is a strict lowest common ancestor. The default is lower because one stray reference
    among the tied hits would otherwise pull a feature back to class or domain."""
    split = [[p.strip() for p in x.split(";")] for x in lineages if isinstance(x, str)]
    if not split:
        return None
    n, out, current = len(split), [], split
    for rank in range(max(len(s) for s in split)):
        counts = {}
        for s in current:
            if len(s) > rank:
                counts[s[rank]] = counts.get(s[rank], 0) + 1
        if not counts:
            break
        top = sorted(counts, key=lambda k: (-counts[k], k))[0]
        if counts[top] / n < min_fraction:
            break
        out.append(top)
        current = [s for s in current if len(s) > rank and s[rank] == top]
    return "; ".join(out) if out else None


def graft_features_on_gg2(c, refs, out):
    """Tree whose tips are the features: each feature hangs from the GG2 node that is the common
    ancestor of all references tied for its best hit. The pendant branch is 1 - identity of the
    best hit. A feature with a single best reference replaces that tip (it hangs from the tip's
    parent with the tip's branch length plus 1 - identity). Uses the tables features, ties and best."""
    import pandas as pd
    c.sql(f"CREATE OR REPLACE TABLE gg2_tree AS SELECT * FROM '{refs}/gg2_reps_tree.parquet'")
    c.sql("""CREATE OR REPLACE TABLE keep AS SELECT DISTINCT reference AS name FROM ties
             SEMI JOIN features USING (feature_id) ORDER BY 1""")
    t = c.execute("SELECT node_index, name, branch_length, parent_index FROM shear_tree('gg2_tree', 'keep')").df()
    parent = dict(zip(t.node_index, t.parent_index))
    blen = dict(zip(t.node_index, t.branch_length.fillna(0.0)))
    tip = {n: i for i, n in zip(t.node_index, t.name) if isinstance(n, str)}

    def path(n):
        out = [n]
        while pd.notna(parent.get(n)):
            n = int(parent[n])
            out.append(n)
        return out

    ties = c.execute("""SELECT t.feature_id, t.reference, b.identity FROM ties t
                        JOIN best b USING (feature_id) SEMI JOIN features USING (feature_id)
                        ORDER BY 1, 2""").df()
    nxt = int(t.node_index.max()) + 1
    rows = []
    for fid, g in ties.groupby("feature_id", sort=True):
        nodes = [tip[r] for r in g.reference if r in tip]
        if not nodes:
            continue
        pend = max(0.0, 1.0 - float(g.identity.iloc[0]))
        if len(set(nodes)) == 1:
            n = nodes[0]
            attach, length = parent[n], blen[n] + pend
        else:
            common = set(path(nodes[0]))
            for n in nodes[1:]:
                common &= set(path(n))
            attach = next(n for n in path(nodes[0]) if n in common)
            length = pend
        rows.append(dict(node_index=nxt, name=fid, branch_length=length, parent_index=int(attach)))
        nxt += 1
    new = pd.DataFrame(rows)
    full = pd.concat([t.assign(name=None), new], ignore_index=True)  # reference tips lose their names
    full["is_tip"] = ~full.node_index.isin(set(full.parent_index.dropna().astype(int)))
    c.register("graft_df", full)
    c.sql("""CREATE OR REPLACE TABLE grafted AS SELECT node_index::BIGINT AS node_index, name::VARCHAR AS name,
                branch_length::DOUBLE AS branch_length, NULL::BIGINT AS edge_id,
                parent_index::BIGINT AS parent_index, is_tip::BOOLEAN AS is_tip FROM graft_df""")
    c.sql("CREATE OR REPLACE TABLE keep AS SELECT feature_id AS name FROM features ORDER BY 1")
    c.sql("CREATE OR REPLACE TABLE tree AS SELECT * FROM shear_tree('grafted', 'keep')")
    c.sql(f"COPY (SELECT * FROM tree ORDER BY node_index) TO '{out}/tree.nwk' (FORMAT NEWICK, EDGE_IDS false)")
    n_tips = c.execute("SELECT count(*) FROM tree WHERE is_tip").fetchall()[0][0]
    n_feat = c.execute("SELECT count(*) FROM features").fetchall()[0][0]
    print(f"  {n_tips} of {n_feat} features placed on the GG2 tree")
    if n_tips < n_feat:
        c.sql("DELETE FROM features WHERE feature_id NOT IN (SELECT name FROM tree WHERE is_tip)")
        c.sql("DELETE FROM ft WHERE feature_id NOT IN (SELECT feature_id FROM features)")


def step(name):
    """Context manager that logs and times a workflow step."""
    class _Step:
        def __enter__(self):
            self.t = time.time()
            print(f"[{time.strftime('%H:%M:%S')}] {name} ...", flush=True)

        def __exit__(self, *exc):
            dt = time.time() - self.t
            timings.append((name, round(dt, 1)))
            print(f"[{time.strftime('%H:%M:%S')}]   done in {dt:.1f}s", flush=True)
    return _Step()


def sample_name(path):
    """Derive a sample name from a FASTQ file name."""
    base = os.path.basename(path)
    base = re.sub(r"\.(fastq|fq|fasta|fa|fna)(\.gz|\.bz2|\.zst)?$", "", base, flags=re.I)
    for pat in (r"_S\d+_L\d{3}_R[12]_\d{3}$", r"_S\d+_R[12]_\d{3}$", r"_L\d{3}_R[12]_\d{3}$",
                r"[._]R[12](_\d{3})?$", r"_[12]$"):
        new = re.sub(pat, "", base)
        if new != base:
            return new
    return base


def is_reverse(path):
    base = os.path.basename(path)
    return bool(re.search(r"([._]R2([._]|$))|(_2\.(fastq|fq))", base, flags=re.I))


def read_metadata(path):
    ext = path.lower().rsplit(".", 1)[-1]
    if ext in ("xlsx", "xlsm", "xls"):
        md = pd.read_excel(path, dtype=str)
    elif ext == "csv":
        md = pd.read_csv(path, dtype=str)
    else:
        md = pd.read_csv(path, sep="\t", dtype=str, comment=None)
        # QIIME 2 style "#q2:types" row
        if len(md) and str(md.iloc[0, 0]).startswith("#q2:"):
            md = md.iloc[1:]
    md.columns = [str(c).strip() for c in md.columns]
    return md.apply(lambda s: s.str.strip() if s.dtype == object else s)


def pick_sample_column(md, names, requested):
    if requested:
        if requested not in md.columns:
            sys.exit(f"--sample-column {requested!r} not in metadata columns {list(md.columns)}")
        return requested
    best, hits = None, -1
    for col in md.columns:
        n = len(set(md[col].dropna()) & set(names))
        if n > hits:
            best, hits = col, n
    if hits <= 0:
        sys.exit("No metadata column matches the sample names derived from the FASTQ files, "
                 f"e.g. {sorted(names)[:5]}. Use --sample-column, or rename files.")
    return best


def trim_taxonomy(taxon, identity):
    """Cut a GG2 lineage back to the deepest rank the alignment identity supports."""
    if taxon is None or identity is None:
        return "Unassigned"
    for prefix, th in RANK_IDENTITY:
        if identity >= th:
            keep_upto = prefix
            break
    else:
        return "d__" + taxon.split("d__", 1)[1].split(";")[0] if "d__" in taxon else "Unassigned"
    parts = [p.strip() for p in taxon.split(";")]
    out = []
    for p in parts:
        out.append(p)
        if p.startswith(keep_upto):
            break
    return "; ".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--platform", choices=["miseq", "ont"], required=True)
    ap.add_argument("--fastq", required=True, help="directory, glob, or comma-separated files")
    ap.add_argument("--metadata", required=True, help=".xlsx, .csv or .tsv; one row per sample")
    ap.add_argument("--sample-column", help="metadata column holding sample names (auto-detected)")
    ap.add_argument("--refs", default=os.path.expanduser("~/gg2_refs"), help="prepare_gg2_refs_v2.py output")
    ap.add_argument("--out", default="miint_results")
    ap.add_argument("--trim-length", type=int, default=150, help="miseq: read length after trimming")
    ap.add_argument("--primer-fwd", help="miseq: forward primer (IUPAC) at the start of each read; reads "
                    "without it are dropped and it is removed before trimming, e.g. CCTACGGGNGGCWGCAG (341F)")
    ap.add_argument("--test-columns", help="comma-separated metadata columns for the quick PERMANOVA "
                    "(default: every categorical column with 2-20 groups)")
    ap.add_argument("--min-length", type=int, default=1200, help="ont: minimum read length")
    ap.add_argument("--max-length", type=int, default=1800, help="ont: maximum read length")
    ap.add_argument("--min-quality", type=int, default=10, help="ont: minimum mean read quality")
    ap.add_argument("--min-identity", type=float, default=0.80, help="ont: minimum alignment identity")
    ap.add_argument("--max-reads-per-sample", type=int, default=5000,
                    help="ont: random subsample per sample to bound run time (0 = all reads)")
    ap.add_argument("--min-feature-reads", type=int, default=10, help="drop features with fewer reads study-wide")
    ap.add_argument("--depth", type=int, help="rarefaction depth (default: keep >= 85%% of samples)")
    ap.add_argument("--permutations", type=int, default=999)
    ap.add_argument("--threads", type=int, default=0, help="0 = all cores")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--mafft-threads", type=int, default=1,
                    help="miseq: threads for the MAFFT steps. 1 (default) gives the same result every run; "
                    "more is faster but alignments, and so feature counts, vary slightly between runs")
    ap.add_argument("--tree", choices=["gg2", "denovo"], default="gg2",
                    help="miseq: 'gg2' (default) attaches each feature to the Greengenes2 tree at the common "
                    "ancestor of its tied best hits, so UniFrac does not depend on a de novo alignment and "
                    "uses the same tree as the ont path; 'denovo' builds a MAFFT + FastTree tree, "
                    "midpoint-rooted")
    ap.add_argument("--tie-consensus", type=float, default=0.8,
                    help="miseq: a feature is named at each rank only if at least this fraction of the "
                    "reference species tied for best hit agree (1.0 = strict lowest common ancestor)")
    ap.add_argument("--reuse", action="store_true",
                    help="reuse the feature table and tree in OUT/work.duckdb; rerun only diversity steps")
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    t_start = time.time()
    c = duckdb.connect(os.path.join(a.out, "work.duckdb"))
    c.sql("LOAD miint")
    if a.threads:
        c.sql(f"SET threads={a.threads}")
    refs = os.path.abspath(a.refs)
    n_threads = c.execute("SELECT current_setting('threads')").fetchall()[0][0]
    needed = (["gg2_reps_tax.parquet", "gg2_reps_sr.mmi"] if a.platform == "miseq"
              else ["gg2_reps_tax.parquet", "gg2_reps_tree.parquet", "gg2_reps_ont.mmi"])
    if a.platform == "miseq" and a.tree == "gg2":
        needed.append("gg2_reps_tree.parquet")
    for f in needed:
        if not os.path.exists(os.path.join(refs, f)):
            sys.exit(f"Missing {f} in {refs}; run prepare_gg2_refs_v2.py first.")

    # ---------------------------------------------------------------- inputs
    if os.path.isdir(a.fastq):
        files = sorted(f for f in glob.glob(os.path.join(a.fastq, "*"))
                       if re.search(r"\.(fastq|fq)(\.gz)?$", f, re.I))
    elif "," in a.fastq:
        files = [f.strip() for f in a.fastq.split(",")]
    else:
        files = sorted(glob.glob(a.fastq))
    rev = [f for f in files if is_reverse(f)]
    files = [f for f in files if not is_reverse(f)]
    if not files:
        sys.exit(f"No FASTQ files found for {a.fastq!r}")
    if rev:
        print(f"Using forward reads only; ignoring {len(rev)} reverse-read files.")
    fmap = pd.DataFrame({"filepath": [os.path.abspath(f) for f in files],
                         "file_sample": [sample_name(f) for f in files]})
    md = read_metadata(a.metadata)
    scol = pick_sample_column(md, set(fmap.file_sample), a.sample_column)
    md = md.rename(columns={scol: "sample_id"}).drop_duplicates("sample_id")
    fmap = fmap.merge(md[["sample_id"]], left_on="file_sample", right_on="sample_id", how="left")
    unmatched_files = fmap[fmap.sample_id.isna()].file_sample.tolist()
    fmap = fmap.dropna(subset=["sample_id"])
    no_fastq = sorted(set(md.sample_id) - set(fmap.sample_id))
    print(f"Metadata sample column: {scol!r}. {len(fmap)} FASTQ files matched to metadata.")
    if unmatched_files:
        print(f"  {len(unmatched_files)} files had no metadata row and were skipped: {unmatched_files[:10]}")
    if no_fastq:
        print(f"  {len(no_fastq)} metadata rows had no FASTQ file: {no_fastq[:10]}")
    fmap[["sample_id", "filepath"]].to_csv(os.path.join(a.out, "sample_files.tsv"), sep="\t", index=False)
    c.register("fmap_df", fmap[["sample_id", "filepath"]])
    c.sql("CREATE OR REPLACE TABLE fmap AS SELECT * FROM fmap_df")
    file_list = "[" + ",".join(f"'{p}'" for p in fmap.filepath) + "]"

    # ---------------------------------------------------------------- platform-specific
    if a.platform == "miseq":
        tax_sql = """SELECT f.feature_id, f.sequence, b.reference AS gg2_best_hit, b.identity, t.taxon
                     FROM features f LEFT JOIN best b USING (feature_id)
                     LEFT JOIN '{refs}/gg2_reps_tax.parquet' t ON t.feature_id = b.reference
                     ORDER BY f.feature_id"""
    else:
        tax_sql = """SELECT f.feature_id, NULL AS sequence, f.feature_id AS gg2_best_hit, b.identity, t.taxon
                     FROM features f LEFT JOIN best b USING (feature_id)
                     LEFT JOIN '{refs}/gg2_reps_tax.parquet' t ON t.feature_id = f.feature_id
                     ORDER BY f.feature_id"""

    if a.reuse:
        print("Reusing the feature table, features and tree in", os.path.join(a.out, "work.duckdb"))
    elif a.platform == "miseq":
        L = a.trim_length
        if a.primer_fwd:
            # reads must start with the primer (up to 3 extra leading bases allowed); it is removed
            pat = "^[ACGTN]{0,3}" + "".join(IUPAC[b] for b in a.primer_fwd.upper())
            src = f"""(SELECT m.sample_id, r.sequence1, r.qual1,
                          length(regexp_extract(r.sequence1, '{pat}')) AS cut
                       FROM read_fastx({file_list}, include_filepath := true) r
                       JOIN fmap m ON r.filepath = m.filepath)"""
            seq = f"substr(sequence1, cut + 1, {L})"
            qual = f"qual1[cut + 1:cut + {L}]"
            keep = "cut > 0 AND length(sequence1) - cut >= " + str(L)
            label = f"read, remove primer {a.primer_fwd}, trim to {L} nt, quality filter"
        else:
            src = f"""(SELECT m.sample_id, r.sequence1, r.qual1 FROM read_fastx({file_list}, include_filepath := true) r
                       JOIN fmap m ON r.filepath = m.filepath)"""
            seq, qual, keep = f"substr(sequence1, 1, {L})", f"qual1[1:{L}]", f"length(sequence1) >= {L}"
            label = f"read, trim to {L} nt, quality filter"
        with step(label):
            c.sql(f"""CREATE OR REPLACE TABLE qc AS
                SELECT sample_id, {seq} AS sequence1 FROM {src}
                WHERE {keep} AND NOT contains({seq}, 'N') AND (filter_read({seq}, {qual})).passed""")
            n_in = c.execute(f"SELECT count(*) FROM read_fastx({file_list})").fetchall()[0][0]
            n_ok = c.execute("SELECT count(*) FROM qc").fetchall()[0][0]
            print(f"  {n_ok} of {n_in} reads ({100 * n_ok / max(n_in, 1):.1f}%) kept")
        with step("dereplicate per sample (min size 2)"):
            c.sql("""CREATE OR REPLACE TABLE derep AS
                SELECT sample_id, md5(sequence1) AS read_id, sequence1, count(*) AS abundance
                FROM qc GROUP BY ALL HAVING count(*) >= 2
                ORDER BY sample_id, abundance DESC, read_id""")
        with step("MAFFT per sample"):
            # align_mafft is not repeatable with more than one thread, and it is sensitive to row order
            c.sql(f"SET threads={a.mafft_threads}")
            c.sql("""CREATE OR REPLACE TABLE aln_raw AS
                SELECT sample_id, read_id, aligned_sequence FROM align_mafft('derep', sample_id := 'sample_id')""")
            c.sql(f"SET threads={n_threads}")
            c.sql("""CREATE OR REPLACE TABLE aln AS
                SELECT a.sample_id, a.read_id, a.aligned_sequence, d.abundance
                FROM aln_raw a JOIN derep d USING (sample_id, read_id)
                ORDER BY a.sample_id, d.abundance DESC, a.read_id""")
        with step("Deblur per sample"):
            c.sql("""CREATE OR REPLACE TABLE den AS
                SELECT * FROM deblur('aln', sample_id := 'sample_id', sequence_col := 'aligned_sequence')
                WHERE abundance > 0""")
        with step("de novo chimera removal per sample"):
            c.sql("""CREATE OR REPLACE TABLE chim AS
                SELECT sample_id, read_id, flag FROM detect_chimera_uchime_denovo('den',
                  sample_id := 'sample_id', sequence_col := 'sequence', count_col := 'abundance')""")
            c.sql(f"""CREATE OR REPLACE TABLE ft_raw AS
                SELECT d.sample_id, md5(d.sequence) AS feature_id, any_value(d.sequence) AS sequence,
                       sum(d.abundance)::DOUBLE AS value
                FROM den d JOIN chim USING (sample_id, read_id)
                WHERE chim.flag <> 'Y'
                GROUP BY d.sample_id, md5(d.sequence)
                ORDER BY 1, 2""")
            c.sql(f"""CREATE OR REPLACE TABLE features AS
                SELECT feature_id, any_value(sequence) AS sequence FROM ft_raw GROUP BY 1
                HAVING sum(value) >= {a.min_feature_reads}
                ORDER BY 1""")
        with step("positive filter + taxonomy (minimap2 sr vs GG2 species representatives)"):
            c.sql("""CREATE OR REPLACE TABLE fq AS SELECT feature_id AS read_id, sequence AS sequence1
                     FROM features ORDER BY 1""")
            c.sql(f"""CREATE OR REPLACE TABLE hits AS
                SELECT read_id AS feature_id, reference, tag_as, tag_nm, cigar
                FROM align_minimap2('fq', index_path := '{refs}/gg2_reps_sr.mmi', preset := 'sr',
                                    max_secondary := {MAX_SECONDARY})""")
            c.sql(f"""CREATE OR REPLACE TABLE best AS
                WITH h AS (SELECT *, {L} - coalesce(list_sum(list_transform(
                             regexp_extract_all(cigar, '(\\d+)S', 1), lambda x: x::INT)), 0) AS qaln
                           FROM hits)
                SELECT feature_id, reference, 1 - tag_nm / qaln AS identity, qaln / {L} AS qcov
                FROM h QUALIFY row_number() OVER (PARTITION BY feature_id ORDER BY tag_as DESC, reference) = 1""")
            # every reference that ties for the best alignment score; taxonomy is their common lineage
            c.sql("""CREATE OR REPLACE TABLE ties AS
                SELECT DISTINCT feature_id, reference FROM hits
                QUALIFY tag_as = max(tag_as) OVER (PARTITION BY feature_id)
                ORDER BY 1, 2""")
            n_before = c.execute("SELECT count(*) FROM features").fetchall()[0][0]
            c.sql("DELETE FROM features WHERE feature_id NOT IN (SELECT feature_id FROM best WHERE qcov >= 0.8)")
            n_after = c.execute("SELECT count(*) FROM features").fetchall()[0][0]
            print(f"  {n_before} features; {n_before - n_after} removed by the positive filter (no 16S hit)")
            c.sql("""CREATE OR REPLACE TABLE ft AS SELECT sample_id, feature_id, value
                     FROM ft_raw SEMI JOIN features USING (feature_id) ORDER BY 1, 2""")
        if a.tree == "gg2":
            with step("tree: features attached to the GG2 tree at the common ancestor of their tied best hits"):
                graft_features_on_gg2(c, refs, a.out)
        else:
            with step("de novo tree: MAFFT + FastTree, midpoint-rooted"):
                from skbio import TreeNode
                c.sql("""CREATE OR REPLACE TABLE fseq AS SELECT feature_id AS read_id, sequence AS sequence1
                         FROM features ORDER BY 1""")
                c.sql(f"SET threads={a.mafft_threads}")
                c.sql("""CREATE OR REPLACE TABLE fmsa_raw AS
                         SELECT read_id AS name, aligned_sequence AS sequence FROM align_mafft('fseq')""")
                c.sql(f"SET threads={n_threads}")
                c.sql("CREATE OR REPLACE TABLE fmsa AS SELECT * FROM fmsa_raw ORDER BY name")
                tree_sql = f"""COPY (SELECT * FROM phylogeny_fasttree('fmsa', seq_type := 'nucleotide', model := 'gtr',
                          seed := {a.seed})) TO '{a.out}/tree_unrooted.nwk' (FORMAT NEWICK, EDGE_IDS false)"""
                try:
                    c.sql(tree_sql)
                except duckdb.Error as e:
                    if "gpl-boundary" not in str(e):
                        raise
                    print("  FastTree helper (gpl-boundary) not installed yet; downloading it once ...")
                    c.execute("SELECT install_gpl_boundary()").fetchall()
                    c.sql(tree_sql)
                tree = TreeNode.read(os.path.join(a.out, "tree_unrooted.nwk"))
                tree = tree.root_at_midpoint()
                tree.write(os.path.join(a.out, "tree.nwk"))
                c.sql(f"CREATE OR REPLACE TABLE tree AS SELECT * FROM read_newick('{a.out}/tree.nwk')")

    else:  # ont
        with step(f"read + filter ({a.min_length}-{a.max_length} nt, mean Q >= {a.min_quality})"):
            cap = (f"QUALIFY row_number() OVER (PARTITION BY sample_id ORDER BY hash(read_id, {a.seed})) "
                   f"<= {a.max_reads_per_sample}") if a.max_reads_per_sample else ""
            c.sql(f"""CREATE OR REPLACE TABLE qc AS
                SELECT m.sample_id, m.sample_id || ':' || r.read_id AS read_id, r.sequence1
                FROM read_fastx({file_list}, include_filepath := true) r
                JOIN fmap m ON r.filepath = m.filepath
                WHERE (filter_read(r.sequence1, r.qual1, {a.min_length}, {a.max_length}, 0, 100, 5,
                                   {a.min_quality})).passed
                {cap}""")
            n = c.execute("SELECT count(*), count(DISTINCT sample_id) FROM qc").fetchall()[0]
            print(f"  {n[0]} reads kept from {n[1]} samples"
                  + (f" (at most {a.max_reads_per_sample} per sample)" if a.max_reads_per_sample else ""))
        with step("minimap2 map-ont vs GG2 species representatives"):
            c.sql(f"""CREATE OR REPLACE TABLE hits AS
                SELECT read_id, flags, reference, tag_as, tag_nm, cigar
                FROM align_minimap2('qc', index_path := '{refs}/gg2_reps_ont.mmi', preset := 'map-ont',
                                    max_secondary := 20)""")
        with step("keep best-scoring hits per read; Woltka OGU counts"):
            c.sql(f"""CREATE OR REPLACE TABLE best_hits AS
                WITH h AS (
                  SELECT h.*, q.sample_id, length(q.sequence1) AS rlen,
                         length(q.sequence1) - coalesce(list_sum(list_transform(
                             regexp_extract_all(h.cigar, '(\\d+)[SH]', 1), lambda x: x::INT)), 0) AS qaln
                  FROM hits h JOIN qc q USING (read_id))
                SELECT read_id, sample_id, flags, reference, 1 - tag_nm / qaln AS identity
                FROM h
                WHERE qaln / rlen >= 0.8 AND 1 - tag_nm / qaln >= {a.min_identity}
                QUALIFY tag_as = max(tag_as) OVER (PARTITION BY read_id)""")
            n = c.execute("SELECT count(DISTINCT read_id) FROM best_hits").fetchall()[0][0]
            tot = c.execute("SELECT count(*) FROM qc").fetchall()[0][0]
            print(f"  {n} of {tot} reads ({100 * n / max(tot, 1):.1f}%) aligned with >= 80% coverage "
                  f"and >= {a.min_identity:.0%} identity")
            c.sql("""CREATE OR REPLACE TABLE ft AS
                SELECT sample_id, feature_id, value FROM woltka_ogu('best_hits', 'read_id', sample_id := 'sample_id')""")
            c.sql(f"""CREATE OR REPLACE TABLE features AS
                SELECT feature_id FROM ft GROUP BY 1 HAVING sum(value) >= {a.min_feature_reads}""")
            c.sql("DELETE FROM ft WHERE feature_id NOT IN (SELECT feature_id FROM features)")
            c.sql("""CREATE OR REPLACE TABLE best AS
                SELECT reference AS feature_id, avg(identity) AS identity FROM best_hits GROUP BY 1""")
        with step("GG2 tree sheared to observed features"):
            c.sql(f"CREATE OR REPLACE TABLE gg2_tree AS SELECT * FROM '{refs}/gg2_reps_tree.parquet'")
            c.sql("CREATE OR REPLACE TABLE keep AS SELECT feature_id AS name FROM features")
            c.sql("CREATE OR REPLACE TABLE tree AS SELECT * FROM shear_tree('gg2_tree', 'keep')")
            c.sql(f"COPY (SELECT * FROM tree) TO '{a.out}/tree.nwk' (FORMAT NEWICK, EDGE_IDS false)")

    # ---------------------------------------------------------------- shared outputs
    with step("taxonomy table and feature table files"):
        tax = c.execute(tax_sql.format(refs=refs)).df()
        if a.platform == "miseq":
            # ASVs are error-corrected, so alignment identity reflects divergence from the reference
            # a short read can match many reference species equally well: name it only as far as
            # the tied best hits agree, then apply the identity thresholds
            if not c.execute("SELECT count(*) FROM duckdb_tables() WHERE table_name = 'ties'").fetchall()[0][0]:
                # --reuse on a work.duckdb made before ties were recorded: fall back to the single best hit
                c.sql("CREATE TABLE ties AS SELECT feature_id, reference FROM best")
            tl = c.execute(f"""SELECT t.feature_id, x.taxon FROM ties t
                               JOIN '{refs}/gg2_reps_tax.parquet' x ON x.feature_id = t.reference
                               ORDER BY 1, 2""").df()
            grp = tl.groupby("feature_id").taxon
            tax["n_tied_best_hits"] = tax.feature_id.map(grp.size()).fillna(0).astype(int)
            tax["ties_capped"] = tax.n_tied_best_hits > MAX_SECONDARY
            cons = grp.agg(lambda s: lineage_consensus(list(s), a.tie_consensus)).to_dict()
            tax["consensus_of_tied_hits"] = [cons.get(f) for f in tax.feature_id]
            tax["taxonomy"] = [trim_taxonomy(t, i) for t, i in zip(tax.consensus_of_tied_hits, tax.identity)]
        else:
            # raw ONT read identity mostly reflects sequencing error, so identity thresholds would
            # cut every lineage short; report the matched reference's lineage down to genus
            tax["taxonomy"] = [("; ".join(p for p in t.split("; ") if not p.startswith("s__"))
                                if isinstance(t, str) else "Unassigned") for t in tax.taxon]
        tax.rename(columns={"taxon": "gg2_lineage_of_best_hit"}).to_csv(
            os.path.join(a.out, "taxonomy.tsv"), sep="\t", index=False)
        c.sql(f"COPY (SELECT * FROM ft ORDER BY 1, 2) TO '{a.out}/feature_table_long.tsv' (HEADER, DELIMITER '\t')")
        biom_path = os.path.join(a.out, "feature_table.biom")
        if os.path.exists(biom_path):  # the BIOM writer refuses to overwrite
            os.remove(biom_path)
        c.sql(f"COPY (SELECT sample_id, feature_id, value FROM ft) TO '{biom_path}' (FORMAT BIOM)")
        wide = c.execute("SELECT * FROM ft").df().pivot_table(index="feature_id", columns="sample_id",
                                                               values="value", fill_value=0)
        wide.to_csv(os.path.join(a.out, "feature_table.tsv"), sep="\t")
        depth_df = c.execute("SELECT sample_id, sum(value) AS reads, count(*) AS features FROM ft GROUP BY 1 ORDER BY 2, 1").df()
        depth_df.to_csv(os.path.join(a.out, "sample_depths.tsv"), sep="\t", index=False)
        # genus-level summary for barplots
        g = tax[["feature_id", "taxonomy"]].copy()
        g["genus"] = g.taxonomy.str.extract(r"(g__[^;]+)")[0]
        g["genus"] = g.genus.fillna("genus unresolved (" + g.taxonomy.str.split("; ").str[-1] + ")")
        gt = (c.execute("SELECT * FROM ft").df().merge(g, on="feature_id")
              .groupby(["sample_id", "genus"]).value.sum().reset_index())
        gt["relative_abundance"] = gt.value / gt.groupby("sample_id").value.transform("sum")
        gt.pivot_table(index="genus", columns="sample_id", values="relative_abundance", fill_value=0) \
          .to_csv(os.path.join(a.out, "genus_relative_abundance.tsv"), sep="\t")

    depths = depth_df.reads.sort_values().to_numpy()
    if a.depth:
        depth = a.depth
        why = "set with --depth"
    else:
        # keep the most reads overall (depth x samples kept), never dropping more than half the samples
        n = len(depths)
        cands = [(int(d) * int((depths >= d).sum()), int(d)) for d in depths if (depths >= d).sum() >= n / 2]
        depth = max(cands)[1] if cands else int(depths[0])
        why = "most reads retained while keeping at least half the samples; override with --depth"
    kept = int((depths >= depth).sum())
    dropped = depth_df[depth_df.reads < depth].sample_id.tolist()
    print(f"Rarefaction depth {depth} ({why}): {kept} of {len(depths)} samples kept.")
    if dropped:
        print(f"  dropped (too few reads): {dropped[:15]}{' ...' if len(dropped) > 15 else ''}")
    if kept < 3:
        sys.exit("Fewer than 3 samples at this depth; set --depth lower.")

    with step(f"rarefy to {depth} and alpha diversity"):
        c.sql(f"""CREATE OR REPLACE TABLE ft_even AS
                  SELECT * FROM rarefy_feature_table('ft', depth := {depth}, seed := {a.seed})""")
        c.sql("""CREATE OR REPLACE TABLE alpha AS
            WITH p AS (SELECT sample_id, value / sum(value) OVER (PARTITION BY sample_id) AS p FROM ft_even)
            SELECT sample_id, count(*) AS observed_features, -sum(p * log2(p)) AS shannon
            FROM p GROUP BY 1""")
        c.sql("""CREATE OR REPLACE TABLE alpha AS
            SELECT a.*, f.faith_pd FROM alpha a
            JOIN (SELECT sample_id, faith_pd FROM unifrac_faith_pd('ft_even', 'tree')) f USING (sample_id)""")

    metrics = {
        "unweighted_unifrac": "SELECT sample_a, sample_b, distance FROM unifrac_distances('ft_even', 'tree', variant := 'unweighted')",
        "weighted_normalized_unifrac": "SELECT sample_a, sample_b, distance FROM unifrac_distances('ft_even', 'tree', variant := 'weighted_normalized')",
        "bray_curtis": "SELECT sample_a, sample_b, distance FROM community_distances('ft_even', 'bray_curtis')",
        "jaccard": "SELECT sample_a, sample_b, distance FROM community_distances('ft_even', 'jaccard')",
    }
    with step("beta diversity + PCoA"):
        for m, q in metrics.items():
            c.sql(f"CREATE OR REPLACE TABLE dm_{m} AS {q}")
            c.sql(f"COPY dm_{m} TO '{a.out}/distance_{m}.tsv' (HEADER, DELIMITER '\t')")
            c.sql(f"""COPY (SELECT * FROM pcoa('dm_{m}', n_dims := 3, seed := {a.seed}))
                      TO '{a.out}/pcoa_{m}.tsv' (HEADER, DELIMITER '\t')""")

    # metadata: categorical columns with 2..20 groups among the rarefied samples
    samples = set(c.execute("SELECT DISTINCT sample_id FROM ft_even").df().sample_id)
    mdk = md[md.sample_id.isin(samples)].copy()
    if a.test_columns:
        cats = [col.strip() for col in a.test_columns.split(",") if col.strip() in mdk.columns
                and mdk[col.strip()].nunique() >= 2]
    else:
        cats = [col for col in mdk.columns if col != "sample_id"
                and 2 <= mdk[col].nunique(dropna=True) <= min(20, len(mdk) - 1)
                and mdk[col].notna().all()]
    alpha_df = c.execute("SELECT * FROM alpha ORDER BY sample_id").df().merge(md, on="sample_id", how="left")
    alpha_df.to_csv(os.path.join(a.out, "alpha_diversity.tsv"), sep="\t", index=False)

    perm = []
    if cats:
        with step(f"PERMANOVA ({a.permutations} permutations) on {cats}"):
            c.register("md_df", mdk[["sample_id"] + cats])
            c.sql("CREATE OR REPLACE TABLE md AS SELECT * FROM md_df")
            for m in metrics:
                r = c.execute(f"""SELECT '{m}' AS metric, variable, n_groups, f_stat, p_value
                    FROM permanova('dm_{m}', 'md', variables := {cats!r}, n_permutations := {a.permutations},
                                   seed := {a.seed})""").df()
                perm.append(r)
        pd.concat(perm).to_csv(os.path.join(a.out, "permanova.tsv"), sep="\t", index=False)
    else:
        print("No categorical metadata columns with 2-20 groups; skipping PERMANOVA.")

    with step("PCoA plots"):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        # colour by the categorical column with the fewest groups (easiest to read)
        color_by = min(cats, key=lambda col: mdk[col].nunique()) if cats else None
        fig, axes = plt.subplots(1, len(metrics), figsize=(4.2 * len(metrics), 4))
        for ax, m in zip(axes, metrics):
            pc = pd.read_csv(os.path.join(a.out, f"pcoa_{m}.tsv"), sep="\t")
            pc = pc.pivot_table(index="sample_id", columns="axis", values="coordinate").reset_index()
            pc = pc.merge(mdk, on="sample_id", how="left")
            axs = [col for col in pc.columns if isinstance(col, (int, float)) or str(col).isdigit()][:2]
            if color_by:
                cmap = plt.cm.tab10 if mdk[color_by].nunique() <= 10 else plt.cm.tab20
                for i, (grp, sub) in enumerate(pc.groupby(color_by)):
                    ax.scatter(sub[axs[0]], sub[axs[1]], s=22, label=str(grp), color=cmap(i % cmap.N))
            else:
                ax.scatter(pc[axs[0]], pc[axs[1]], s=22)
            ax.set_title(m.replace("_", " "), fontsize=10)
            base = 1 if int(min(axs)) == 0 else 0  # MIINT numbers axes from 0
            ax.set_xlabel(f"PC{int(axs[0]) + base}")
            ax.set_ylabel(f"PC{int(axs[1]) + base}")
        if color_by:
            axes[-1].legend(title=color_by, fontsize=7, title_fontsize=8, loc="best")
        fig.tight_layout()
        fig.savefig(os.path.join(a.out, "pcoa.png"), dpi=150)

    total = time.time() - t_start
    timings.append(("TOTAL", round(total, 1)))
    # a --reuse run keeps the original run's timings.tsv (which has the read-processing steps)
    tname = "timings_reuse.tsv" if a.reuse else "timings.tsv"
    pd.DataFrame(timings, columns=["step", "seconds"]).to_csv(os.path.join(a.out, tname), sep="\t", index=False)
    print(f"\nFinished in {total / 60:.1f} min. Results in {os.path.abspath(a.out)}")
    print(f"  {len(tax)} features, {kept} samples at depth {depth}")
    if perm:
        print(pd.concat(perm).to_string(index=False))


if __name__ == "__main__":
    main()
__EOF_MIINT__
cat > "$MIINT_HOME/prepare_gg2_refs_v2.py" <<'__EOF_MIINT__'
#!/usr/bin/env python3
"""Prepare Greengenes2 2024.09 reference files for the MIINT 16S workflow -- version 2.

Differences from v1 (prepare_gg2_refs.py), which kept one backbone sequence per species, or one
per genus where GG2 gives no species name:

  1. Coverage. v1 represented e.g. all ~3,900 unnamed Escherichia sequences (E. coli has no species
     name in GG2 2024.09) and all Salmonella (labelled S. bongori) by a single sequence each. v2
     starts from the v1 set and adds representatives, round by round, until every backbone
     sequence is within --identity (default 99%) of a representative with the same lineage down to
     genus.
  2. Contamination. Some genome-derived backbone entries carry a 16S gene from another organism
     (e.g. G004555055, labelled Alloprevotella, whose 16S is identical to E. coli). Representatives
     that are >= 99% identical (over >= 90% of their length) to a representative of a different
     family, and are not at least as similar to their own family, are removed. They are listed in
     removed_contaminants.tsv.
  3. Check. With --zymo, the ZymoBIOMICS mock 16S sequences are aligned to the final set and every
     strain must hit its own genus (zymo_check.tsv); the build fails otherwise.

Usage:
  python prepare_gg2_refs_v2.py OUT_DIR [--source auto|prebuilt|scratch] [--prebuilt PATH_OR_URL]
                                [--src DIR_WITH_DOWNLOADS] [--zymo DIR_WITH_16S_FASTA]
                                [--identity 0.99] [--no-index]

Where the reference set comes from (--source, or the GG2_REFS_SOURCE environment variable):
  auto      (default) use a prebuilt gg2_refs_v2.tar.gz if one can be found, otherwise build from
            the Greengenes2 release. A prebuilt set is looked for, in this order: the --prebuilt
            path; a file named gg2_refs_v2.tar.gz in OUT_DIR, the current folder, this script's
            folder, the home folder, ~/Downloads or an uploads folder; then the --prebuilt URL, the
            GG2_REFS_URL environment variable, and the workshop copy on Google Drive.
  prebuilt  use a prebuilt set and stop with an error if none can be found or downloaded.
  scratch   always build from the Greengenes2 release (about 25 min on 16 cores; much longer on a
            small machine). Never looks for a prebuilt set.

Creates in OUT_DIR the same files as v1 (gg2_reps.parquet, gg2_reps_tax.parquet,
gg2_reps_tree.parquet, gg2_reps_ont.mmi, gg2_reps_sr.mmi) plus build_report.txt,
removed_contaminants.tsv and zymo_check.tsv. --no-index skips the two minimap2 indexes (build them
later with --index-only).
"""
import argparse
import glob
import hashlib
import io
import os
import re
import shutil
import sys
import tarfile
import time
import urllib.request
import zipfile

import duckdb
import numpy as np
import pandas as pd

BASE = "https://ftp.microbio.me/greengenes_release/2024.09/"
FILES = {"seqs": "2024.09.backbone.full-length.fna.qza", "tax": "2024.09.backbone.tax.qza",
         "tree": "2024.09.phylogeny.id.nwk.qza"}
ZYMO_GENUS = {"Bacillus subtilis": "g__Bacillus", "Enterococcus faecalis": "g__Enterococcus",
              "Escherichia coli": "g__Escherichia", "Lactobacillus fermentum": "g__Limosilactobacillus",
              "Listeria monocytogenes": "g__Listeria", "Pseudomonas aeruginosa": "g__Pseudomonas",
              "Salmonella enterica": "g__Salmonella", "Staphylococcus aureus": "g__Staphylococcus"}
# Prebuilt v2 reference set (the output of this script, without the two minimap2 indexes)
PREBUILT_NAME = "gg2_refs_v2.tar.gz"
PREBUILT_SHA256 = "4464e990f38e676f75c629ded0f08157b5c1da42a4cabd7945ac95a1dc3380d0"  # build of 30 Nov 2026
PREBUILT_DRIVE_ID = os.environ.get("GG2_DRIVE_ID", "10Ui6c5c2X3ltajMVe97k05P05bV_oGHS")  # workshop copy on Google Drive; empty = none
PREBUILT_MIRROR = os.environ.get("GG2_MIRROR_URL", "")  # workshop copy on GitHub, set by install_miint_16s.sh
PREBUILT_REQUIRED = ["gg2_reps.parquet", "gg2_reps_tax.parquet", "gg2_reps_tree.parquet"]
PREBUILT_OPTIONAL = ["rep_rounds.parquet", "build_report.txt", "removed_contaminants.tsv", "zymo_check.tsv"]
report = []


def step(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    report.append(line)


def connect(threads=0):
    c = duckdb.connect()
    c.sql("LOAD miint")
    if threads:
        c.sql(f"SET threads={threads}")
    return c


def qza_member(path, suffix):
    z = zipfile.ZipFile(path)
    return z, next(n for n in z.namelist() if n.endswith(suffix))


IDENT_SQL = """
  WITH a AS (
    SELECT h.read_id AS q, h.reference AS r, h.tag_as AS score, h.tag_nm AS nm, length(q.sequence1) AS qlen,
           length(q.sequence1) - coalesce(list_sum(list_transform(
               regexp_extract_all(h.cigar, '(\\d+)[SH]', 1), lambda x: x::INT)), 0) AS aln
    FROM {hits} h JOIN {query} q USING (read_id))
  SELECT q, r, score, 1 - nm / aln AS ident, aln / qlen AS cov FROM a WHERE aln > 0"""


def align(c, query, subject, out, max_secondary):
    c.sql(f"""CREATE OR REPLACE TABLE _h AS SELECT * FROM align_minimap2('{query}', subject_table := '{subject}',
              preset := 'map-ont', max_secondary := {max_secondary})""")
    c.sql(f"CREATE OR REPLACE TABLE {out} AS " + IDENT_SQL.format(hits="_h", query=query))
    c.sql("DROP TABLE _h")


def prebuilt_urls(explicit):
    """URLs to try for a prebuilt set: the one given, then the workshop copy on Google Drive."""
    urls = [explicit] if explicit else []
    if PREBUILT_DRIVE_ID:
        urls += [f"https://drive.usercontent.google.com/download?id={PREBUILT_DRIVE_ID}&export=download&confirm=t",
                 f"https://drive.google.com/uc?export=download&id={PREBUILT_DRIVE_ID}"]
    if PREBUILT_MIRROR:
        urls.append(PREBUILT_MIRROR)
    return urls


def find_local_prebuilt(out):
    """A gg2_refs_v2.tar.gz already on this machine, e.g. attached to the chat or downloaded by hand."""
    here = os.path.dirname(os.path.abspath(__file__))
    home = os.path.expanduser("~")
    folders = [out, os.path.dirname(out), os.getcwd(), here, home, os.path.join(home, "Downloads"), "/mnt/user-data/uploads"]
    for folder in folders:
        p = os.path.join(folder, PREBUILT_NAME)
        if os.path.isfile(p):
            return p
    for p in sorted(glob.glob(f"/mnt/user-data/uploads/*/{PREBUILT_NAME}") + glob.glob(f"/mnt/user-data/uploads/*/*/{PREBUILT_NAME}")):
        if os.path.isfile(p):
            return p
    return None


def download_prebuilt(url, dest, timeout=60):
    """Download url to dest. Raises unless the result is a gzip file (a sign-in page is not)."""
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (prepare_gg2_refs_v2)"})
    part = dest + ".part"
    with urllib.request.urlopen(req, timeout=timeout) as r, open(part, "wb") as f:
        shutil.copyfileobj(r, f, 1 << 20)
    with open(part, "rb") as f:
        magic = f.read(2)
    if magic != b"\x1f\x8b":
        os.remove(part)
        raise ValueError("the download is not a .tar.gz file (no access, or a sign-in page)")
    os.replace(part, dest)


def install_prebuilt(archive, out):
    """Unpack a prebuilt set into out. Only the expected files are written, by base name."""
    with tarfile.open(archive, "r:gz") as tar:
        members = {os.path.basename(m.name): m for m in tar.getmembers() if m.isfile()}
        missing = [n for n in PREBUILT_REQUIRED if n not in members]
        if missing:
            raise ValueError(f"{os.path.basename(archive)} lacks {', '.join(missing)}")
        for name in PREBUILT_REQUIRED + PREBUILT_OPTIONAL:
            if name in members:
                with tar.extractfile(members[name]) as fin, open(os.path.join(out, name), "wb") as fout:
                    shutil.copyfileobj(fin, fout, 1 << 20)
    h = hashlib.sha256()
    with open(archive, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    if h.hexdigest() != PREBUILT_SHA256:
        step("note: this prebuilt set is not the build of 30 Nov 2026 (different checksum); using it anyway")


def get_prebuilt(a, out):
    """Find or download a prebuilt set and unpack it into out. Returns a description, or None."""
    explicit = a.prebuilt
    is_url = bool(explicit) and re.match(r"^https?://", explicit) is not None
    if explicit and not is_url:
        if not os.path.isfile(explicit):
            sys.exit(f"--prebuilt {explicit}: no such file")
        candidates = [os.path.abspath(explicit)]
    elif is_url:
        candidates = []  # an explicit URL is tried before anything found on this machine
    else:
        local = find_local_prebuilt(out)
        candidates = [local] if local else []
    for path in candidates:
        try:
            install_prebuilt(path, out)
            return path
        except Exception as e:  # unreadable or incomplete archive: say so and keep looking
            step(f"could not use {path}: {e}")
    urls = prebuilt_urls(explicit if is_url else None)
    if not urls:
        step("no prebuilt reference set on this machine, and no download address is set")
    for url in urls:
        dest = os.path.join(out, PREBUILT_NAME)
        try:
            step(f"downloading the prebuilt reference set from {url.split('?')[0]}")
            download_prebuilt(url, dest)
            install_prebuilt(dest, out)
            os.remove(dest)
            return url
        except Exception as e:
            step(f"  not available: {e}")
            if os.path.exists(dest):
                os.remove(dest)
    return None


def build_index(out_dir):
    c = connect()
    c.sql(f"CREATE TABLE reps AS SELECT * FROM '{out_dir}/gg2_reps.parquet'")
    for preset, name in [("map-ont", "gg2_reps_ont.mmi"), ("sr", "gg2_reps_sr.mmi")]:
        step(f"minimap2 index {name}")
        c.sql(f"SELECT * FROM save_minimap2_index('reps', '{out_dir}/{name}', preset := '{preset}')").fetchall()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("--source", default=os.environ.get("GG2_REFS_SOURCE") or "auto",
                    help="auto (default): use a prebuilt set if one can be found, else build from the "
                    "Greengenes2 release; prebuilt: require a prebuilt set; scratch: always build")
    ap.add_argument("--prebuilt", default=os.environ.get("GG2_REFS_URL") or None,
                    help=f"path or URL of a prebuilt {PREBUILT_NAME} (default: look on this machine, "
                    "then try the workshop copy on Google Drive)")
    ap.add_argument("--src", help="folder holding the three GG2 2024.09 .qza files (downloaded if absent)")
    ap.add_argument("--zymo", help="folder of ZymoBIOMICS *16S*.fasta files for the final check")
    ap.add_argument("--identity", type=float, default=0.99)
    ap.add_argument("--max-rounds", type=int, default=8)
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--no-index", action="store_true")
    ap.add_argument("--index-only", action="store_true")
    a = ap.parse_args()
    if a.source not in ("auto", "prebuilt", "scratch"):
        sys.exit(f"--source (or GG2_REFS_SOURCE) must be auto, prebuilt or scratch, not {a.source!r}")
    out = os.path.abspath(a.out)
    os.makedirs(out, exist_ok=True)
    if a.index_only:
        build_index(out)
        return
    if a.source != "scratch":
        got = get_prebuilt(a, out)
        if got:
            step(f"using the prebuilt reference set from {got.split('?')[0]}")
            if not a.no_index:
                build_index(out)
            step("done")
            open(f"{out}/build_report.txt", "a").write("\n".join(report) + "\n")
            return
        if a.source == "prebuilt":
            sys.exit(f"No prebuilt reference set could be found or downloaded. Put {PREBUILT_NAME} next to this "
                     "script (or pass --prebuilt PATH_OR_URL), or rerun with --source scratch to build it.")
        step("no prebuilt reference set available; building from the Greengenes2 release "
             "(about 25 min on 16 cores, much longer on a small machine)")
    src = os.path.abspath(a.src or out)
    os.makedirs(src, exist_ok=True)
    for f in FILES.values():
        if not os.path.exists(f"{src}/{f}"):
            step(f"downloading {f}")
            urllib.request.urlretrieve(BASE + f, f"{src}/{f}")

    c = duckdb.connect(f"{out}/_work.duckdb")  # resumable: finished rounds are kept here
    c.sql("LOAD miint")
    if a.threads:
        c.sql(f"SET threads={a.threads}")
    have = {r[0] for r in c.execute("SELECT table_name FROM information_schema.tables").fetchall()}
    if "progress" not in have:
        load_backbone(c, src, out)
        c.sql("CREATE TABLE progress (rnd INTEGER, left_ INTEGER)")
    run_rounds(c, a)
    finish(c, a, src, out)


def load_backbone(c, src, out):
    step("loading backbone sequences and taxonomy")
    z, m = qza_member(f"{src}/{FILES['seqs']}", "data/dna-sequences.fasta")
    tmp_fa = f"{out}/_backbone.fasta"
    with z.open(m) as fin, open(tmp_fa, "wb") as fout:
        while chunk := fin.read(1 << 24):
            fout.write(chunk)
    z, m = qza_member(f"{src}/{FILES['tax']}", "data/taxonomy.tsv")
    tax = pd.read_csv(io.BytesIO(z.read(m)), sep="\t").iloc[:, :2]
    tax.columns = ["read_id", "taxon"]
    c.register("tax_df", tax)
    c.sql(f"""CREATE TABLE bb AS
        SELECT f.read_id, upper(f.sequence1) AS sequence1, t.taxon,
               regexp_extract(t.taxon, '^(.*g__[^;]*)') AS genus_key,
               regexp_extract(t.taxon, 'f__[^;]*') AS family,
               CASE WHEN t.taxon LIKE '%s__' THEN regexp_extract(t.taxon, '^(.*g__[^;]*)') ELSE t.taxon END AS grp
        FROM read_fastx('{tmp_fa}') f JOIN tax_df t USING (read_id)
        WHERE length(f.sequence1) BETWEEN 1200 AND 2000""")
    os.remove(tmp_fa)
    n_bb = c.execute("SELECT count(*) FROM bb").fetchall()[0][0]
    # identical sequences with the same genus are represented by one candidate
    c.sql("""CREATE TABLE cand AS SELECT * FROM bb
             QUALIFY row_number() OVER (PARTITION BY genus_key, md5(sequence1) ORDER BY read_id) = 1""")
    n_cand = c.execute("SELECT count(*) FROM cand").fetchall()[0][0]
    step(f"{n_bb:,} backbone sequences 1200-2000 nt; {n_cand:,} distinct per genus")
    c.sql("""CREATE TABLE reps AS SELECT read_id, sequence1, taxon, genus_key, family, 0 AS round FROM bb
             QUALIFY row_number() OVER (PARTITION BY grp ORDER BY length(sequence1) DESC, read_id) = 1""")
    c.sql("CREATE TABLE todo AS SELECT read_id, sequence1, genus_key, grp FROM cand WHERE read_id NOT IN (SELECT read_id FROM reps)")
    step(f"round 0 (v1 rule): {c.execute('SELECT count(*) FROM reps').fetchall()[0][0]:,} representatives")


def run_rounds(c, a):

    done = c.execute("SELECT max(rnd), arg_max(left_, rnd) FROM progress").fetchall()[0]
    if done[0] is not None and done[1] == 0:
        return
    new_round = done[0] or 0
    if done[0]:
        step(f"resuming after round {done[0]}")
    for rnd in range((done[0] or 0) + 1, a.max_rounds + 1):
        c.sql(f"CREATE OR REPLACE TABLE subj AS SELECT read_id, sequence1 FROM reps WHERE round = {new_round}")
        c.sql("CREATE OR REPLACE TABLE q AS SELECT read_id, sequence1 FROM todo")
        t0 = time.time()
        align(c, "q", "subj", "hh", 5)
        # covered: a representative from the same lineage-to-genus within the identity threshold
        c.sql(f"""DELETE FROM todo WHERE read_id IN (
                    SELECT hh.q FROM hh JOIN todo t ON t.read_id = hh.q JOIN reps r ON r.read_id = hh.r
                    WHERE r.genus_key = t.genus_key AND hh.ident >= {a.identity} AND hh.cov >= 0.9)""")
        left = c.execute("SELECT count(*) FROM todo").fetchall()[0][0]
        if left == 0:
            c.sql(f"INSERT INTO progress VALUES ({rnd}, 0)")
            step(f"round {rnd}: all sequences covered ({time.time() - t0:.0f} s)")
            break
        # new representatives: the longest uncovered sequence of each group
        c.sql(f"""INSERT INTO reps SELECT t.read_id, t.sequence1, b.taxon, t.genus_key, b.family, {rnd} FROM todo t
                  JOIN bb b USING (read_id)
                  QUALIFY row_number() OVER (PARTITION BY t.grp ORDER BY length(t.sequence1) DESC, t.read_id) = 1""")
        c.sql(f"DELETE FROM todo WHERE read_id IN (SELECT read_id FROM reps WHERE round = {rnd})")
        added = c.execute(f"SELECT count(*) FROM reps WHERE round = {rnd}").fetchall()[0][0]
        step(f"round {rnd}: {left:,} sequences not yet covered; added {added:,} representatives "
             f"({time.time() - t0:.0f} s)")
        c.sql(f"INSERT INTO progress VALUES ({rnd}, {left})")
        c.sql("CHECKPOINT")
        new_round = rnd
    else:
        left = c.execute("SELECT count(*) FROM todo").fetchall()[0][0]
        step(f"stopped after {a.max_rounds} rounds with {left:,} candidate sequences not covered")


def finish(c, a, src, out):
    n_reps = c.execute("SELECT count(*) FROM reps").fetchall()[0][0]
    step(f"{n_reps:,} representatives before the contamination check")

    # ---- contamination check: all representatives against each other
    step("aligning representatives against each other")
    c.sql("CREATE OR REPLACE TABLE subj AS SELECT read_id, sequence1 FROM reps")
    align(c, "subj", "subj", "aa", 20)
    c.sql("""CREATE OR REPLACE TABLE aa2 AS SELECT aa.*, rq.family AS fq, rr.family AS fr FROM aa
             JOIN reps rq ON rq.read_id = aa.q JOIN reps rr ON rr.read_id = aa.r
             WHERE aa.q <> aa.r AND aa.cov >= 0.9""")
    bad = c.execute("""
        WITH other AS (SELECT q, max(ident) AS other_family_ident, arg_max(r, ident) AS closest_other,
                              arg_max(fr, ident) AS closest_other_family
                       FROM aa2 WHERE fq <> fr AND fq <> 'f__' AND fr <> 'f__' AND ident >= 0.99 GROUP BY q),
             own AS (SELECT q, max(ident) AS own_family_ident FROM aa2 WHERE fq = fr GROUP BY q)
        SELECT o.q AS read_id, r.taxon, o.other_family_ident, own.own_family_ident, o.closest_other,
               o.closest_other_family
        FROM other o JOIN reps r ON r.read_id = o.q LEFT JOIN own USING (q)
        WHERE own.own_family_ident IS NULL OR own.own_family_ident < o.other_family_ident - 0.01
        ORDER BY o.other_family_ident DESC""").df()
    bad.to_csv(f"{out}/removed_contaminants.tsv", sep="\t", index=False)
    c.register("bad_df", bad[["read_id"]])
    c.sql("DELETE FROM reps WHERE read_id IN (SELECT read_id FROM bad_df)")
    n_reps = c.execute("SELECT count(*) FROM reps").fetchall()[0][0]
    step(f"removed {len(bad)} representatives whose 16S matches another family better than their own "
         f"(removed_contaminants.tsv); {n_reps:,} remain")

    c.sql(f"COPY (SELECT read_id, sequence1 FROM reps ORDER BY read_id) TO '{out}/gg2_reps.parquet' (COMPRESSION zstd)")
    c.sql(f"COPY (SELECT read_id AS feature_id, taxon FROM reps ORDER BY read_id) TO '{out}/gg2_reps_tax.parquet' (COMPRESSION zstd)")
    c.sql(f"COPY (SELECT read_id, round FROM reps ORDER BY read_id) TO '{out}/rep_rounds.parquet' (COMPRESSION zstd)")

    # ---- Zymo check
    if a.zymo:
        files = sorted(glob.glob(os.path.join(a.zymo, "*16S*.fasta")))
        parts = [f"SELECT '{' '.join(os.path.basename(f).split('_')[:2])}' AS sp, upper(sequence1) AS sequence1 "
                 f"FROM read_fastx('{f}')" for f in files]
        c.sql("CREATE OR REPLACE TABLE zq AS SELECT sp || '|' || row_number() OVER () AS read_id, sequence1 FROM ("
              + " UNION ALL ".join(parts) + ")")
        c.sql("CREATE OR REPLACE TABLE subj AS SELECT read_id, sequence1 FROM reps")
        align(c, "zq", "subj", "zh", 20)
        z = c.execute("""SELECT split_part(zh.q, '|', 1) AS species, zh.q AS copy, zh.r AS best_hit, zh.ident, zh.cov,
                                regexp_extract(r.taxon, 'g__[^;]*') AS genus, r.taxon
                         FROM zh JOIN reps r ON r.read_id = zh.r
                         QUALIFY row_number() OVER (PARTITION BY zh.q ORDER BY zh.score DESC, zh.ident DESC) = 1""").df()
        z["expected_genus"] = z.species.map(ZYMO_GENUS)
        z["ok"] = [g.startswith(e) for g, e in zip(z.genus, z.expected_genus)]
        z.to_csv(f"{out}/zymo_check.tsv", sep="\t", index=False)
        summ = z.groupby("species").agg(copies=("ok", "size"), correct_genus=("ok", "sum"),
                                         min_identity=("ident", "min"), genera=("genus", lambda s: ",".join(sorted(set(s)))))
        step("Zymo mock 16S copies vs v2 representatives:\n" + summ.to_string())
        if not z.ok.all():
            step("ZYMO CHECK FAILED")
            open(f"{out}/build_report.txt", "a").write("\n".join(report) + "\n")
            sys.exit(1)
    rep_ids = set(r[0] for r in c.execute("SELECT read_id FROM reps").fetchall())
    c.close()

    # ---- tree (streamed, as in v1)
    step("streaming the full GG2 tree")
    z, m = qza_member(f"{src}/{FILES['tree']}", "data/tree.nwk")
    data = z.read(m)
    n_nodes = data.count(b"(") + data.count(b",") + 1
    par = np.full(n_nodes, -1, dtype=np.int64)
    blen = np.full(n_nodes, np.nan, dtype=np.float64)
    names = {}
    cur, nxt = 0, 1
    for mt in re.finditer(rb"'(?:[^']|'')*'|[(),;]|:[^(),;']*|[^(),:;']+", data):
        tok = mt.group()
        ch = tok[:1]
        if ch == b"(":
            par[nxt] = cur
            cur, nxt = nxt, nxt + 1
        elif ch == b",":
            par[nxt] = par[cur]
            cur, nxt = nxt, nxt + 1
        elif ch == b")":
            cur = par[cur]
        elif ch == b":":
            blen[cur] = float(tok[1:])
        elif ch == b";":
            break
        else:
            name = tok.strip().strip(b"'").decode()
            if name in rep_ids:
                names[cur] = name
    del data
    assert nxt == n_nodes, (nxt, n_nodes)
    step(f"{n_nodes:,} nodes; {len(names):,} of {len(rep_ids):,} representatives found as tips")
    mark = np.zeros(n_nodes, bool)
    frontier = np.fromiter(names.keys(), dtype=np.int64)
    while frontier.size:
        mark[frontier] = True
        frontier = par[frontier]
        frontier = np.unique(frontier[frontier >= 0])
        frontier = frontier[~mark[frontier]]
    keep_idx = np.nonzero(mark)[0]
    n_children = np.bincount(par[par >= 0], minlength=n_nodes)
    sub = pd.DataFrame({
        "node_index": keep_idx,
        "name": [names.get(int(i)) for i in keep_idx],
        "branch_length": blen[keep_idx],
        "parent_index": np.where(par[keep_idx] >= 0, par[keep_idx], -1),
        "is_tip": n_children[keep_idx] == 0,
    })
    del par, blen, n_children
    c = connect(a.threads)
    c.register("sub_df", sub)
    c.sql("""CREATE TABLE sub AS SELECT node_index::BIGINT AS node_index, name::VARCHAR AS name,
                branch_length::DOUBLE AS branch_length, NULL::BIGINT AS edge_id,
                CASE WHEN parent_index < 0 THEN NULL ELSE parent_index END::BIGINT AS parent_index,
                is_tip::BOOLEAN AS is_tip FROM sub_df""")
    c.sql(f"CREATE TABLE keep AS SELECT read_id AS name FROM '{out}/gg2_reps.parquet'")
    c.sql(f"""COPY (SELECT * FROM shear_tree('sub', 'keep', ignore_missing := true))
              TO '{out}/gg2_reps_tree.parquet' (COMPRESSION zstd)""")
    n_tips = c.execute(f"SELECT count(*) FROM '{out}/gg2_reps_tree.parquet' WHERE is_tip").fetchall()[0][0]
    step(f"tree has {n_tips:,} tips")
    c.close()
    if not a.no_index:
        build_index(out)
    step("done")
    open(f"{out}/build_report.txt", "a").write("\n".join(report) + "\n")
    os.remove(f"{out}/_work.duckdb")


if __name__ == "__main__":
    main()
__EOF_MIINT__
chmod +x "$MIINT_HOME/miint_16s.py"

# ---------------------------------------------------------------- 3. Greengenes2 references
# v2 references: ~48,000 GG2 backbone sequences (every backbone sequence within ~99% of one from its
# own genus where possible), contaminated genome 16S sequences removed. prepare_gg2_refs_v2.py decides
# where they come from (see --refs at the top of this file): a prebuilt gg2_refs_v2.tar.gz (~12 MB)
# on this machine or on the workshop Google Drive, or a build from the GG2 release (~0.3 GB download;
# ~25 min on 16 cores, proportionally longer on fewer).
if [ ! -s "$MIINT_HOME/gg2_refs/gg2_reps_sr.mmi" ] || [ ! -s "$MIINT_HOME/gg2_refs/gg2_reps_ont.mmi" ]; then
  mkdir -p "$MIINT_HOME/gg2_refs"
  # a prebuilt archive next to this installer, or in the folder it was run from, is used first
  if [ -z "${GG2_REFS_URL:-}" ]; then
    for d in "$INSTALLER_DIR" "$START_DIR"; do
      if [ -f "$d/gg2_refs_v2.tar.gz" ]; then GG2_REFS_URL="$d/gg2_refs_v2.tar.gz"; break; fi
    done
  fi
  [ -n "${GG2_REFS_URL:-}" ] && export GG2_REFS_URL
  export GG2_MIRROR_URL="${GG2_MIRROR_URL:-$MIINT_MIRROR/gg2_refs_v2.tar.gz}"
  log "Greengenes2 2024.09 v2 references (source: $REFS_SOURCE)"
  python3 "$MIINT_HOME/prepare_gg2_refs_v2.py" "$MIINT_HOME/gg2_refs" --source "$REFS_SOURCE" \
      --src "$MIINT_HOME/gg2_downloads"
fi
# miint_16s.py looks in ~/gg2_refs unless told otherwise with --refs
if [ ! -e "$HOME/gg2_refs" ]; then
  ln -s "$MIINT_HOME/gg2_refs" "$HOME/gg2_refs"
  log "linked ~/gg2_refs to $MIINT_HOME/gg2_refs"
fi

# ---------------------------------------------------------------- 4. self-test
if [ "$RUN_SELFTEST" = "1" ]; then
  log "self-test: mothur MiSeq SOP data (19 mouse samples + mock community)"
  mkdir -p "$MIINT_HOME/selftest" && cd "$MIINT_HOME/selftest"
  if [ ! -d MiSeq_SOP ]; then
    if ! curl -fsSL -o sop.zip "${MOTHUR_SOP_URL:-https://mothur.s3.us-east-2.amazonaws.com/wiki/miseqsopdata.zip}" \
         || ! unzip -tq sop.zip >/dev/null 2>&1; then
      log "  could not download the MiSeq SOP data from mothur; using the workshop copy"
      fetch_mirror miseqsopdata.zip sop.zip
    fi
    unzip -q -o sop.zip && rm sop.zip
  fi
  python3 - <<'PY'
import pandas as pd
t = pd.read_csv("MiSeq_SOP/mouse.time.design", sep="\t").rename(columns={"group": "sample_id"})
t = pd.concat([t, pd.DataFrame([{"sample_id": "Mock", "time": "mock"}])])
t.to_excel("metadata.xlsx", index=False)
PY
  python3 "$MIINT_HOME/miint_16s.py" --platform miseq --fastq 'MiSeq_SOP/*.fastq' \
      --metadata metadata.xlsx --refs "$MIINT_HOME/gg2_refs" --out selftest_results > selftest.log 2>&1 \
    || { tail -30 selftest.log; echo "SELF-TEST FAILED"; exit 1; }
  python3 - <<'PY'
import pandas as pd
p = pd.read_csv("selftest_results/permanova.tsv", sep="\t")
ft = pd.read_csv("selftest_results/feature_table_long.tsv", sep="\t")
tax = pd.read_csv("selftest_results/taxonomy.tsv", sep="\t")
mock = {}
seq, name = [], None
for line in open("MiSeq_SOP/HMP_MOCK.v35.fasta"):
    line = line.strip()
    if line.startswith(">"):
        if name: mock[name] = "".join(seq).replace("-", "").replace(".", "").upper()
        name, seq = line[1:], []
    else:
        seq.append(line)
mock[name] = "".join(seq).replace("-", "").replace(".", "").upper()
m = ft[ft.sample_id == "Mock"].merge(tax[["feature_id", "sequence"]], on="feature_id")
exact = m[m.sequence.apply(lambda s: any(s in v for v in mock.values()))].value.sum() / m.value.sum()
ok = exact > 0.95 and (p.p_value <= 0.01).all()
print(f"  mock reads in exact mock sequences: {exact:.1%}; PERMANOVA p (time): {sorted(set(p.p_value))}")
print("  SELF-TEST", "PASSED" if ok else "FAILED")
raise SystemExit(0 if ok else 1)
PY
  cd "$MIINT_HOME"
fi

log "All done. Contents of $MIINT_HOME:"
ls -1 "$MIINT_HOME"