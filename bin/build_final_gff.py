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

Attributes with an empty or '-' value are not written.
All input files may be plain text or gzip-compressed.
"""

import argparse
import csv
import gzip
import hashlib
import os
import sys
from collections import defaultdict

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
    parser.add_argument("--compress-output", action="store_true",
                        help="Gzip-compress the output file(s) and write md5 checksum file(s).")
    args = parser.parse_args()
    if args.hq_output and not args.metadata:
        parser.error("--hq-output requires --metadata")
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
                if hq and cols[0] in hq_ids:
                    hq.write(record)
                    hq_sequences.add(cols[0])

    finally:
        for handle in (out, hq):
            if handle is not None and handle is not sys.stdout:
                handle.close()

    # ── optional md5 ─────────────────────────────────────────────────────────
    if args.compress_output:
        for path in (out_path, hq_path):
            if path and path != "-":
                write_md5(path)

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
