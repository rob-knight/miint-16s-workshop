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
