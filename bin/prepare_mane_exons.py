#!/usr/bin/env python3
"""
Build the exon BED for rareseek's coverage report (--exon_bed) from a MANE release.

One row per coding exon (CDS plus the stop codon) of every MANE Select and MANE Plus Clinical
transcript, on the contigs of the reference (.fai). The 4th column carries everything the
report needs, separated by "|" (mosdepth keeps only the first four BED columns):

    SYMBOL|HGNC_ID|REFSEQ_NM|ENSEMBL_ENST|EXON_NUMBER|MANE_STATUS

e.g. chr7  117480024  117480147  CFTR|HGNC:1884|NM_000492.4|ENST00000003084.11|1|MANE_Select

Exon numbers are the transcript's own (UTR-only exons count), as in HGVS/clinical reports.
Coordinates are 0-based half-open (BED); exons are not padded (the pipeline can pad them).

Inputs (NCBI MANE release, e.g. https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/):
    MANE.GRCh38.vX.ensembl_genomic.gtf.gz  and  MANE.GRCh38.vX.summary.txt.gz

Usage:
    prepare_mane_exons.py --gtf MANE...ensembl_genomic.gtf.gz --summary MANE...summary.txt.gz \
        --fai reference.fa.fai --output mane_exons.bed
"""

import argparse
import gzip
import re
import sys


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_summary(path):
    """ENST (versioned) -> (HGNC ID, RefSeq NM, MANE status with underscores)."""
    by_enst = {}
    with open_text(path) as handle:
        header = handle.readline().lstrip("#").rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            by_enst[row["Ensembl_nuc"]] = (
                row["HGNC_ID"] or "NA",
                row["RefSeq_nuc"] or "NA",
                row["MANE_status"].replace(" ", "_"),
            )
    return by_enst


def read_contigs(fai):
    with open(fai) as handle:
        return {line.split("\t")[0] for line in handle if line.strip()}


ATTR = re.compile(r'(\S+) "?([^";]*)"?;')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gtf", required=True, help="MANE ensembl_genomic GTF (.gtf or .gtf.gz)")
    parser.add_argument("--summary", required=True, help="MANE summary (.txt or .txt.gz)")
    parser.add_argument("--fai", required=True, help="reference .fai: only its contigs are kept")
    parser.add_argument("--output", required=True, help="output BED")
    args = parser.parse_args()

    summary = read_summary(args.summary)
    contigs = read_contigs(args.fai)

    # (transcript, exon number) -> [chrom, start, end, gene]; CDS and stop codon of one exon merged
    exons = {}
    skipped_contigs = set()
    for line in open_text(args.gtf):
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9 or fields[2] not in ("CDS", "stop_codon"):
            continue
        chrom, start, end = fields[0], int(fields[3]) - 1, int(fields[4])
        if chrom not in contigs:
            skipped_contigs.add(chrom)
            continue
        attrs = dict(ATTR.findall(fields[8]))
        key = (attrs["transcript_id"], int(attrs["exon_number"]))
        if key in exons:
            exons[key][1] = min(exons[key][1], start)
            exons[key][2] = max(exons[key][2], end)
        else:
            exons[key] = [chrom, start, end, attrs["gene_name"]]

    missing = set()
    rows = []
    for (enst, exon_number), (chrom, start, end, gene) in exons.items():
        if enst not in summary:
            missing.add(enst)
            continue
        hgnc, refseq, status = summary[enst]
        name = "|".join([gene, hgnc, refseq, enst, str(exon_number), status])
        rows.append((chrom, start, end, name))

    order = {}
    with open(args.fai) as handle:
        for index, line in enumerate(handle):
            order[line.split("\t")[0]] = index
    rows.sort(key=lambda row: (order[row[0]], row[1], row[2], row[3]))

    with open(args.output, "w") as out:
        for row in rows:
            out.write("%s\t%d\t%d\t%s\n" % row)

    transcripts = {name.split("|")[3] for _, _, _, name in rows}
    genes = {name.split("|")[1] for _, _, _, name in rows}
    print(f"{len(rows)} coding exons, {len(transcripts)} transcripts, {len(genes)} genes -> {args.output}", file=sys.stderr)
    if skipped_contigs:
        print(f"Skipped contigs not in the reference: {len(skipped_contigs)} (e.g. {sorted(skipped_contigs)[0]})", file=sys.stderr)
    if missing:
        print(f"WARNING: {len(missing)} GTF transcripts not in the summary, skipped", file=sys.stderr)


if __name__ == "__main__":
    main()
