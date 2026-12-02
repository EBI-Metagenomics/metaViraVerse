#!/usr/bin/env python3
"""
Build a final GFF by merging annotations from multiple sources into a base GFF.

Sources
-------
-i / --input            Base GFF (e.g. viruses_reps.gff)
--bacphlip FILE [FILE]  BacPhlip TSV output (one or more)
                          Adds bacphlip_virulent and bacphlip_temperate to
                          non-CDS (sequence-level) records.
--hmmer FILE [FILE]     HMMER --tblout files, plain or .gz (one or more)
                          Adds {prefix}_accession and {prefix}_description to
                          CDS records, where prefix = filename without .tbl/.gz,
                          lowercased.  First (best-scoring) hit per protein is used.
--gff FILE [FILE]       Additional GFF files (one or more)
                          Adds new attributes to CDS records only; existing
                          attributes in the base GFF are never overwritten.
--metadata FILE         Metadata TSV with a sequence_id (or ID) and a checkv_quality
                          column (filtered metadata from choose_sequences.py, or the
                          final viruses metadata from collect_metadata.py).
                          Sets checkv_quality on non-CDS (sequence-level) records
                          and enables --hq-output.
--hq-output FILE        Second GFF with only the records of sequences whose CheckV
                          quality is Complete or High-quality (needs --metadata).
--stats FILE            Protein annotation statistics of --output (TSV, see below).
--hq-stats FILE         The same for --hq-output.
--function-names FILE [FILE]
                        Tables naming the functions of database identifiers, used
                          in the top-functions column: the HMMER summaries
                          (<DB>_summary.tsv[.gz], from summarise_annotations.py) or
                          the database metadata TSVs (<DB>.tsv). The database is the
                          file name without _summary/.tsv/.gz, lowercased; the
                          identifier column is 'accession' or 'ID'; the name column
                          is the first one whose name contains description,
                          function, definition, name, product or annotation.
--top-functions N       Number of functions in the top-functions column (default 20).

Annotation statistics (columns: database, percentage_annotated, top_<N>_functions,
total_proteins, annotated_proteins): one row with the number of proteins (CDS records), the
number annotated by any database and the percentage ('Total'), then one row per database, by
decreasing percentage. A protein counts as annotated when it has any attribute other than
gene-calling bookkeeping (ID, mge_location, locus_tag, inference, Name, gene, Note,
Parent) or a product other than e.g. 'hypothetical protein'. Attributes are grouped into
databases: <db>_accession / <db>_description -> <db> (so the MGnify 'pfam' attribute and
the HMMER 'pfam_accession' are both 'pfam'), and related fields such as dbcan_* /
substrate_dbcan-*, antismash_* / nearest_MiBIG*, defense_finder_*, the AMR-tool fields
(amr_tool*, amrfinderplus_*, drug_*, element_*) are counted together. The MGnify
'cog' attribute holds COG functional categories (letters) and is reported as
'cog_category', apart from the COG identifiers of 'cog_accession' ('cog').

The last column lists the most frequent functions of each database, ';'-separated, as
"<name> [<identifier>] (<% of all proteins>)", or "<identifier> (<%>)" when no name is
known (product: "<product> (<%>)"). Identifiers come from <db>_accession, the plain <db>
attribute (comma-separated values are counted separately) or, for grouped databases,
one attribute (see _DB_FUNCTION_ATTRS). The 'any' row has 'missing' there.

Attributes with an empty or '-' value are not written.
All input files may be plain text or gzip-compressed.
"""

import argparse
import csv
import gzip
import hashlib
import os
import sys
from collections import Counter, defaultdict
from urllib.parse import unquote

# Attributes removed from sequence-level (non-CDS) records.
# These fields are now carried by the metadata TSV produced by collect_metadata.py.
_SEQ_ATTRS_TO_REMOVE = {
    "taxonomy",
    "checkv_quality",
    "checkv_viral_genes",
    "checkv_kmer_freq",
    "checkv_miuvig_quality",
    "checkv_provirus",
    "virify_quality",
}

# CheckV quality values kept in the high-quality GFF
HQ_CHECKV_QUALITIES = {"Complete", "High-quality"}

# Attribute values treated as empty: such attributes are not written
_EMPTY_VALUES = {"", "-"}

# Missing values in the metadata table (no CheckV result for the sequence)
_MISSING_VALUES = {"", "-", "NA", "missing", "not-provided"}

# CDS attributes that are not functional annotations (gene calling / bookkeeping)
_NON_ANNOTATION_ATTRS = {"ID", "mge_location", "locus_tag", "inference", "Name", "gene", "Note", "Parent"}

# product values that carry no function
_UNINFORMATIVE_PRODUCTS = {"hypothetical protein", "putative protein", "uncharacterized protein", "unknown function"}

# attribute-name prefixes counted as one database (checked in order, case-sensitive)
_DB_PREFIX_GROUPS = [
    ("substrate_dbcan", "dbcan"),
    ("dbcan_", "dbcan"),
    ("antismash_", "antismash"),
    ("nearest_MiBIG", "antismash"),
    ("defense_finder_", "defense_finder"),
    ("gecco_", "gecco"),
    ("viphog", "viphog"),
    ("amrfinderplus_", "amr_tools"),
    ("amr_tool", "amr_tools"),
    ("drug_", "amr_tools"),
    ("element_", "amr_tools"),
]

# plain attributes reported under another database name
_DB_RENAMES = {"cog": "cog_category"}   # COG functional category letters (MGnify), not COG IDs

# the attribute holding the "function" of grouped databases (others use <db>_accession or <db>)
_DB_FUNCTION_ATTRS = {
    "dbcan": "dbcan_prot_family",
    "antismash": "antismash_product",
    "defense_finder": "defense_finder_subtype",
    "gecco": "gecco_bgc_type",
    "viphog": "viphog",
    "amr_tools": "drug_class",
}

# names of the COG functional categories
COG_CATEGORIES = {
    "A": "RNA processing and modification", "B": "Chromatin structure and dynamics",
    "C": "Energy production and conversion", "D": "Cell cycle control, cell division, chromosome partitioning",
    "E": "Amino acid transport and metabolism", "F": "Nucleotide transport and metabolism",
    "G": "Carbohydrate transport and metabolism", "H": "Coenzyme transport and metabolism",
    "I": "Lipid transport and metabolism", "J": "Translation, ribosomal structure and biogenesis",
    "K": "Transcription", "L": "Replication, recombination and repair",
    "M": "Cell wall/membrane/envelope biogenesis", "N": "Cell motility",
    "O": "Posttranslational modification, protein turnover, chaperones",
    "P": "Inorganic ion transport and metabolism",
    "Q": "Secondary metabolites biosynthesis, transport and catabolism",
    "R": "General function prediction only", "S": "Function unknown", "T": "Signal transduction mechanisms",
    "U": "Intracellular trafficking, secretion, and vesicular transport", "V": "Defense mechanisms",
    "W": "Extracellular structures", "X": "Mobilome: prophages, transposons",
    "Y": "Nuclear structure", "Z": "Cytoskeleton",
}

# identifier and name columns of --function-names tables
_NAME_TABLE_ID_COLUMNS = ("accession", "ID")
_NAME_TABLE_NAME_HINTS = ("description", "function", "definition", "name", "product", "annotation")

# database names shown in the annotation statistics: upper case, except these
DB_DISPLAY_NAMES = {
    "kofam_all": "KOfam_all",
    "kofam_prokaryote": "KOfam_prokaryote",
    "kofam_eukaryote": "KOfam_eukaryote",
    "eggnog": "EggNOG",
    "amrfinder": "AMRFinder",
    "ontology_term": "ontology_term",
    "pathofact2": "PathoFact2",
    "methmmdb": "MetHMMDB",
    "antismash": "antiSMASH",
    "nfixdb": "NFixDB",
    "defense_finder": "DefenseFinder",
    "amr_tools": "AMR_tools",
    "mobileog": "mobileOG",
    "viphog": "ViPhOGs",
}

# databases left out of the annotation statistics tables (they still count in the 'any' row)
DB_HIDDEN = {"product", "mobile_element_type", "dbxref", "ec_number"}


def db_display_name(db):
    """Name of a database in the annotation statistics tables."""
    return DB_DISPLAY_NAMES.get(db, db.upper())


# column names of the annotation statistics tables, in file order ({n}: --top-functions)
STATS_COLUMNS = ["database", "percentage_annotated", "top_{n}_functions", "total_proteins", "annotated_proteins"]


# ── helpers ───────────────────────────────────────────────────────────────────

def open_file(path):
    """Open a plain or gzip-compressed file for reading as text."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def parse_attrs(attrs_str):
    """Return (dict, ordered-key-list) from a GFF column-9 string."""
    attrs, order = {}, []
    for part in attrs_str.rstrip(";").split(";"):
        part = part.strip()
        if "=" in part:
            k, v = part.split("=", 1)
            if k not in attrs:
                order.append(k)
            attrs[k] = v
    return attrs, order


def attrs_to_str(attrs, order):
    """Serialise attrs back to a GFF column-9 string (original key order first)."""
    parts = []
    seen = set()
    for k in list(order) + [k for k in attrs if k not in order]:
        if k in seen or k not in attrs:
            continue
        seen.add(k)
        if str(attrs[k]).strip() in _EMPTY_VALUES:
            continue
        parts.append(f"{k}={attrs[k]}")
    return ";".join(parts)


# ── loaders ───────────────────────────────────────────────────────────────────

def load_bacphlip(paths):
    """Return seq_id → {bacphlip_virulent: …, bacphlip_temperate: …}."""
    result = {}
    for path in paths:
        with open_file(path) as f:
            for line in f:
                if "Virulent" in line and "Temperate" in line:
                    continue  # skip header
                row = line.rstrip("\n").split("\t")
                if len(row) < 3:
                    continue
                seq_id = row[0].strip()
                if seq_id:
                    result[seq_id] = {
                        "bacphlip_virulent":  round(float(row[1].strip()), 2),
                        "bacphlip_temperate": round(float(row[2].strip()), 2),
                    }
    return result


def _hmmer_prefix(path):
    """PVOG.tbl.gz → pvog,  myhits.tbl → myhits."""
    base = os.path.basename(path)
    for ext in (".gz", ".tbl"):
        if base.endswith(ext):
            base = base[: -len(ext)]
    return base.lower()


def load_hmmer(paths):
    """Return protein_id → {f'{prefix}_accession': …, f'{prefix}_description': …}.

    Only the first (best-scoring) hit per protein per file is kept.
    Multiple files contribute independent prefixed keys that are all merged.
    """
    result = defaultdict(dict)
    for path in paths:
        prefix = _hmmer_prefix(path)
        seen = set()
        with open_file(path) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                cols = line.split()
                if len(cols) < 3:
                    continue
                target = cols[0]
                if target in seen:
                    continue
                seen.add(target)
                result[target][f"{prefix}_accession"]    = cols[2]
                result[target][f"{prefix}_description"] = " ".join(cols[18:]) if len(cols) > 18 else ""
    return result


def load_checkv_quality(path):
    """Return sequence ID → checkv_quality from a metadata TSV (missing values skipped).

    The ID column is ``sequence_id`` (choose_sequences.py metadata) or ``ID``
    (final *-all-metadata.tsv from collect_metadata.py).
    """
    result = {}
    with open_file(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames or []
        id_col = next((c for c in ("sequence_id", "ID") if c in fields), None)
        if id_col is None or "checkv_quality" not in fields:
            sys.exit(f"ERROR: {path} needs a 'sequence_id' or 'ID' column and a 'checkv_quality' column")
        for row in reader:
            if row[id_col] == id_col:
                continue  # repeated header of a concatenated table
            quality = (row["checkv_quality"] or "").strip()
            if quality not in _MISSING_VALUES:
                result[row[id_col].strip()] = quality
    return result


def open_output(path):
    """Open an output file for writing; gzip when the path ends with .gz."""
    if path == "-":
        return sys.stdout
    if path.endswith(".gz"):
        return gzip.open(path, "wt")
    return open(path, "w")


def write_md5(path):
    md5 = hashlib.md5(open(path, "rb").read()).hexdigest()
    md5_path = path + ".md5"
    with open(md5_path, "w") as f:
        f.write(f"{md5}  {path}\n")
    print(f"md5 written to {md5_path}", file=sys.stderr)


def annotation_db(key, value):
    """Database a CDS attribute belongs to, or None when it is not a functional annotation."""
    if key in _NON_ANNOTATION_ATTRS or str(value).strip() in _EMPTY_VALUES:
        return None
    if key == "product":
        return None if str(value).strip().lower() in _UNINFORMATIVE_PRODUCTS else "product"
    if key in _DB_RENAMES:
        return _DB_RENAMES[key]
    for prefix, db in _DB_PREFIX_GROUPS:
        if key.startswith(prefix):
            return db
    for suffix in ("_accession", "_description"):
        if key.endswith(suffix):
            key = key[: -len(suffix)]
            break
    return key.lower()


def protein_functions(attrs):
    """Return {db: set(identifier)} of a CDS record's attributes (see the top-functions column).

    <db>_description attributes are skipped: for HMMER hits they hold the protein's own
    description from the FASTA header, not the function of the database entry.
    """
    result = defaultdict(set)
    for key, value in attrs.items():
        db = annotation_db(key, value)
        if db is None or key.endswith("_description"):
            continue
        value = unquote(str(value)).strip()
        if db == "product":
            result[db].add(value)
            continue
        if db in _DB_FUNCTION_ATTRS and key != _DB_FUNCTION_ATTRS[db]:
            continue
        for ident in value.split(","):
            ident = ident.strip()
            if ident.startswith("ko:"):
                ident = ident[3:]
            if ident and ident not in _EMPTY_VALUES and ident.lower() not in ("n/a", "none", "na"):
                result[db].add(ident)
    return result


def load_function_names(paths):
    """Return {db: {identifier: name}} from summary / metadata tables (see --function-names)."""
    names = defaultdict(dict)
    for path in paths:
        base = os.path.basename(path)
        for ext in (".gz", ".tsv", "_summary"):
            if base.endswith(ext):
                base = base[: -len(ext)]
        db = base.lower()
        with open_file(path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            fields = reader.fieldnames or []
            id_col = next((c for c in _NAME_TABLE_ID_COLUMNS if c in fields), None)
            name_col = next((c for hint in _NAME_TABLE_NAME_HINTS for c in fields
                             if hint in c.lower() and c != id_col), None)
            if id_col is None or name_col is None:
                print(f"WARNING: no identifier/name columns in {path} ({', '.join(fields)}); skipped",
                      file=sys.stderr)
                continue
            for row in reader:
                ident = (row.get(id_col) or "").strip()
                name = (row.get(name_col) or "").strip()
                if ident and name and name not in _MISSING_VALUES and ident != id_col:
                    names[db].setdefault(ident, name)
        print(f"Function names loaded for {db}: {len(names[db])} (column '{name_col}' of {path})",
              file=sys.stderr)
    for letter, name in COG_CATEGORIES.items():
        names["cog_category"].setdefault(letter, name)
    return names


def function_label(db, ident, names):
    """Display label of one function: '<name> [<id>]', or '<id>' without a name, or the product."""
    if db == "product":
        label = ident
    else:
        name = names.get(db, {}).get(ident)
        label = f"{name} [{ident}]" if name and name != ident else ident
    if db == "mobileog":
        label = label.replace("|NA", "")
    return label.replace(";", ",").replace("\t", " ")


def format_pct(pct):
    """'x.xx%', or '<0.01%' for a non-zero percentage that rounds to 0.00."""
    return "<0.01%" if 0 < pct < 0.005 else f"{pct:.2f}%"


class AnnotationStats:
    """Number of proteins annotated overall and per database, and the most frequent functions."""

    def __init__(self, names=None, top=20):
        self.total = 0
        self.annotated = 0
        self.per_db = Counter()
        self.functions = defaultdict(Counter)   # db -> identifier -> proteins
        self.names = names or {}
        self.top = top

    def add(self, attrs):
        self.total += 1
        dbs = {annotation_db(k, v) for k, v in attrs.items()} - {None}
        if dbs:
            self.annotated += 1
        self.per_db.update(dbs)
        for db, idents in protein_functions(attrs).items():
            self.functions[db].update(idents)

    def _pct(self, n):
        return round(100 * n / self.total, 2) if self.total else 0.0

    def top_functions(self, db):
        """'name [id] (x.xx%); ...' of the most frequent functions of a database."""
        ranked = sorted(self.functions.get(db, {}).items(), key=lambda item: (-item[1], item[0]))
        parts = [f"{function_label(db, ident, self.names)} ({format_pct(100 * n / self.total)})"
                 for ident, n in ranked[: self.top]]
        return "; ".join(parts) if parts else "missing"

    def rows(self):
        """'any' first, then the databases by decreasing percentage (ties by name), with their
        display names (db_display_name); databases in DB_HIDDEN are left out."""
        rows = [("any", self.total, self.annotated, self._pct(self.annotated), "missing")]
        for db, n in sorted(self.per_db.items(), key=lambda item: (-item[1], item[0])):
            if db in DB_HIDDEN:
                continue
            rows.append((db_display_name(db), self.total, n, self._pct(n), self.top_functions(db)))
        return rows

    def write(self, path):
        with open(path, "w") as f:
            f.write("\t".join(c.format(n=self.top) for c in STATS_COLUMNS) + "\n")
            for db, total, n, pct, top in self.rows():
                f.write(f"{db}\t{pct:.2f}\t{top}\t{total}\t{n}\n")
        print(f"Annotation stats written to {path} ({self.annotated}/{self.total} proteins annotated)",
              file=sys.stderr)


def load_extra_gffs(paths):
    """Return protein_id → {attr_key: attr_val, …} from CDS lines of extra GFFs."""
    result = defaultdict(dict)
    for path in paths:
        with open_file(path) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 9 or cols[2] != "CDS":
                    continue
                attrs, _ = parse_attrs(cols[8])
                prot_id = attrs.get("ID", "").strip()
                if prot_id:
                    for k, v in attrs.items():
                        if k != "ID":
                            result[prot_id][k] = v
    return result


# ── main ──────────────────────────────────────────────────────────────────────

def parse_args():
    parser = argparse.ArgumentParser(
        description="Merge annotations from multiple sources into a base GFF.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("-i", "--input", required=True,
                        help="Base GFF file (plain or .gz).")
    parser.add_argument("-o", "--output", default="final.gff",
                        help="Output GFF file (default: final.gff).")
    parser.add_argument("--bacphlip", nargs="+", default=[],
                        help="BacPhlip TSV file(s).")
    parser.add_argument("--hmmer", nargs="+", default=[],
                        help="HMMER --tblout file(s), plain or .gz.")
    parser.add_argument("--gff", nargs="+", default=[],
                        help="Additional GFF file(s) to merge attributes from.")
    parser.add_argument("--metadata", required=False,
                        help="Metadata TSV with sequence_id (or ID) and checkv_quality columns.")
    parser.add_argument("--hq-output", required=False,
                        help="Output GFF with only Complete/High-quality (CheckV) sequences; needs --metadata.")
    parser.add_argument("--stats", required=False,
                        help="Write protein annotation statistics of --output to this TSV.")
    parser.add_argument("--hq-stats", required=False,
                        help="Write protein annotation statistics of --hq-output to this TSV; needs --hq-output.")
    parser.add_argument("--function-names", nargs="+", default=[],
                        help="HMMER summary (<DB>_summary.tsv[.gz]) or database metadata (<DB>.tsv) tables "
                             "naming database identifiers, for the top-functions column.")
    parser.add_argument("--top-functions", type=int, default=20,
                        help="Number of functions in the top-functions column (default: 20).")
    parser.add_argument("--compress-output", action="store_true",
                        help="Gzip-compress the output file(s) and write md5 checksum file(s).")
    args = parser.parse_args()
    if args.hq_output and not args.metadata:
        parser.error("--hq-output requires --metadata")
    if args.hq_stats and not args.hq_output:
        parser.error("--hq-stats requires --hq-output")
    return args


def main():
    args = parse_args()

    # ── load annotation sources ───────────────────────────────────────────────
    bacphlip = load_bacphlip(args.bacphlip)       if args.bacphlip else {}
    hmmer    = load_hmmer(args.hmmer)             if args.hmmer    else {}
    extra    = load_extra_gffs(args.gff)          if args.gff      else {}
    checkv   = load_checkv_quality(args.metadata) if args.metadata else {}
    hq_ids   = {seq_id for seq_id, q in checkv.items() if q in HQ_CHECKV_QUALITIES}

    print(f"BacPhlip sequences loaded : {len(bacphlip)}", file=sys.stderr)
    print(f"HMMER protein hits loaded : {len(hmmer)}",    file=sys.stderr)
    print(f"Extra-GFF proteins loaded : {len(extra)}",    file=sys.stderr)
    print(f"CheckV qualities loaded   : {len(checkv)} ({len(hq_ids)} Complete/High-quality)", file=sys.stderr)

    # ── resolve output paths (add .gz suffix if compressing) ─────────────────
    def resolve(path):
        if path and args.compress_output and path != "-" and not path.endswith(".gz"):
            return path + ".gz"
        return path

    out_path = resolve(args.output)
    hq_path  = resolve(args.hq_output)

    out = open_output(out_path)
    hq  = open_output(hq_path) if hq_path else None

    # ── process base GFF line by line ─────────────────────────────────────────
    bacphlip_annotated = hmmer_annotated = extra_annotated = checkv_annotated = 0
    hq_sequences = set()
    names = load_function_names(args.function_names) if (args.stats or args.hq_stats) else {}
    stats = AnnotationStats(names, args.top_functions)
    hq_stats = AnnotationStats(names, args.top_functions)

    try:
        with open_file(args.input) as f:
            for line in f:
                raw = line.rstrip("\n")

                # comments and directives: kept in both outputs, except
                # sequence-region directives of non-high-quality sequences
                if raw.startswith("#") or not raw.strip():
                    out.write(raw + "\n")
                    if hq:
                        parts = raw.split()
                        if parts[:1] != ["##sequence-region"] or (len(parts) > 1 and parts[1] in hq_ids):
                            hq.write(raw + "\n")
                    continue

                cols = raw.split("\t")
                if len(cols) < 9:
                    out.write(raw + "\n")
                    continue

                feat_type = cols[2]
                attrs, order = parse_attrs(cols[8])
                record_id = attrs.get("ID", "").strip()

                if feat_type != "CDS":
                    # sequence-level record: drop taxonomy/checkV attrs from the input GFF
                    for k in _SEQ_ATTRS_TO_REMOVE:
                        attrs.pop(k, None)

                    # sequence-level record: CheckV quality from this pipeline's CheckV run
                    quality = checkv.get(cols[0])
                    if quality:
                        attrs["checkv_quality"] = quality
                        checkv_annotated += 1

                    # sequence-level record: add BacPhlip scores
                    bp = bacphlip.get(record_id, {})
                    for k, v in bp.items():
                        if k not in attrs:
                            attrs[k] = v
                    if bp:
                        bacphlip_annotated += 1

                else:
                    # CDS: add HMMER hits
                    hm = hmmer.get(record_id, {})
                    existing_product = attrs.get("product", "").lower()
                    for k, v in hm.items():
                        if k not in attrs:
                            # skip description when it matches the existing product
                            if k.endswith("_description") and v.lower() == existing_product:
                                continue
                            attrs[k] = v
                    if hm:
                        hmmer_annotated += 1

                    # CDS: add new attrs from extra GFFs (no overwrite)
                    ex = extra.get(record_id, {})
                    for k, v in ex.items():
                        if k not in attrs:
                            attrs[k] = v
                    if ex:
                        extra_annotated += 1

                cols[8] = attrs_to_str(attrs, order)
                record = "\t".join(cols) + "\n"
                out.write(record)
                is_hq = hq is not None and cols[0] in hq_ids
                if is_hq:
                    hq.write(record)
                    hq_sequences.add(cols[0])
                if feat_type == "CDS":
                    stats.add(attrs)
                    if is_hq:
                        hq_stats.add(attrs)

    finally:
        for handle in (out, hq):
            if handle is not None and handle is not sys.stdout:
                handle.close()

    # ── optional md5 ─────────────────────────────────────────────────────────
    if args.compress_output:
        for path in (out_path, hq_path):
            if path and path != "-":
                write_md5(path)

    # ── annotation statistics ────────────────────────────────────────────────
    if args.stats:
        stats.write(args.stats)
    if args.hq_stats:
        hq_stats.write(args.hq_stats)

    print(f"BacPhlip annotations added : {bacphlip_annotated}", file=sys.stderr)
    print(f"HMMER annotations added    : {hmmer_annotated}",    file=sys.stderr)
    print(f"Extra-GFF annotations added: {extra_annotated}",    file=sys.stderr)
    print(f"CheckV qualities added     : {checkv_annotated}",   file=sys.stderr)
    print(f"Output written to          : {out_path}",           file=sys.stderr)
    if hq_path:
        print(f"High-quality sequences     : {len(hq_sequences)}", file=sys.stderr)
        print(f"High-quality output        : {hq_path}",          file=sys.stderr)


if __name__ == "__main__":
    main()
