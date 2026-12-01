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
