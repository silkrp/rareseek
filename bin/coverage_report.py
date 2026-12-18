#!/usr/bin/env python3
"""
Per-sample gene/exon coverage report for rareseek (PANEL_COVERAGE), from a mosdepth run over the
exon BED (--by exons, --thresholds, --quantize 0:<report threshold>: with labels LOW / OK).

Exons come from the mosdepth outputs themselves, so the coordinates reported are the ones that
were measured (padded, if the pipeline padded the exon BED). Each exon's name is
    SYMBOL|HGNC_ID|REFSEQ_NM|ENSEMBL_ENST|EXON_NUMBER|MANE_STATUS
as written by prepare_mane_exons.py.

Panels: zero or more gene-list files (one HGNC ID or gene symbol per line; first column used if
there are several; optional "# name:" and "# version:" header lines). With none, every gene in
the exon BED is reported as "All genes". With several, the first is treated as the main panel
and genes of later panels (sub-panels) that are not in it are flagged.

Outputs (<prefix> = sample ID):
    <prefix>.coverage_genes.tsv             one row per transcript of the panel genes
    <prefix>.coverage_exons.tsv             one row per exon of those transcripts
    <prefix>.<panel>.coverage_gaps.tsv/.bed stretches below the report threshold, per panel
    <prefix>.coverage_summary.tsv           one row per panel (for MultiQC)
TSV coordinates are 1-based, inclusive; BED coordinates 0-based, half-open.
"""

import argparse
import bisect
import gzip
import os
import re
import sys


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def pct(part, whole):
    return "%.2f" % (100.0 * part / whole) if whole else "NA"


# ---------------------------------------------------------------- inputs

def read_exons(thresholds_path, regions_path):
    """Exons with per-threshold base counts (thresholds.bed.gz) and mean depth (regions.bed.gz)."""
    exons = []
    with open_text(thresholds_path) as handle:
        header = handle.readline().lstrip("#").rstrip("\n").split("\t")
        levels = [int(column.rstrip("X")) for column in header[4:]]
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            name = fields[3].split("|")
            if len(name) != 6:
                sys.exit(f"ERROR: exon name '{fields[3]}' is not SYMBOL|HGNC|REFSEQ|ENST|EXON|STATUS")
            exons.append({
                "chrom": fields[0], "start": int(fields[1]), "end": int(fields[2]),
                "gene": name[0], "hgnc": name[1], "refseq": name[2], "enst": name[3],
                "exon": name[4], "status": name[5],
                "at": dict(zip(levels, (int(count) for count in fields[4:]))),
            })
    with open_text(regions_path) as handle:
        means = [float(line.rstrip("\n").split("\t")[-1]) for line in handle if not line.startswith("#")]
    if len(means) != len(exons):
        sys.exit("ERROR: regions and thresholds files have different numbers of exons")
    for exon, mean in zip(exons, means):
        exon["bp"] = exon["end"] - exon["start"]
        exon["mean"] = mean
        # gene key: the HGNC ID, or the symbol for genes without one
        exon["key"] = exon["hgnc"] if exon["hgnc"].startswith("HGNC:") else "SYMBOL:" + exon["gene"]
    return exons, levels


def read_intervals(path, label=None):
    """Sorted, merged intervals per contig, optionally only rows whose 4th column is `label`."""
    by_chrom = {}
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if label is not None and (len(fields) < 4 or fields[3] != label):
                continue
            by_chrom.setdefault(fields[0], []).append((int(fields[1]), int(fields[2])))
    merged = {}
    for chrom, intervals in by_chrom.items():
        intervals.sort()
        out = []
        for start, end in intervals:
            if out and start <= out[-1][1]:
                out[-1] = (out[-1][0], max(out[-1][1], end))
            else:
                out.append((start, end))
        merged[chrom] = (out, [start for start, _ in out])
    return merged


def overlaps(index, chrom, start, end):
    """Pieces of the indexed intervals that fall inside [start, end)."""
    if chrom not in index:
        return []
    intervals, starts = index[chrom]
    i = max(bisect.bisect_right(starts, start) - 1, 0)
    pieces = []
    while i < len(intervals) and intervals[i][0] < end:
        lo, hi = max(intervals[i][0], start), min(intervals[i][1], end)
        if lo < hi:
            pieces.append((lo, hi))
        i += 1
    return pieces


def read_panel(path):
    """Panel name, version and entries (HGNC IDs or symbols), in file order."""
    name = re.sub(r"\.(txt|tsv|csv|list)$", "", os.path.basename(path))
    version = "NA"
    entries = []
    with open_text(path) as handle:
        for line in handle:
            text = line.strip()
            if not text:
                continue
            if text.startswith("#"):
                match = re.match(r"#\s*(name|version)\s*:\s*(.+)", text, re.IGNORECASE)
                if match:
                    if match.group(1).lower() == "name":
                        name = match.group(2).strip()
                    else:
                        version = match.group(2).strip()
                continue
            entry = re.split(r"[\t,]", text)[0].strip()
            if entry and entry not in entries:
                entries.append(entry)
    return {"name": name, "version": version, "entries": entries, "file": os.path.basename(path)}


def short_list(items, limit=20):
    """Comma-separated, at most `limit` items, then a count of the rest."""
    items = list(items)
    if not items:
        return "-"
    if len(items) <= limit:
        return ", ".join(items)
    return ", ".join(items[:limit]) + f" (+{len(items) - limit} more)"


def slug(text):
    return re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_").lower() or "panel"


# ---------------------------------------------------------------- report

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--prefix", required=True, help="sample ID, used for output names")
    parser.add_argument("--thresholds", required=True, help="mosdepth <prefix>.thresholds.bed.gz")
    parser.add_argument("--regions", required=True, help="mosdepth <prefix>.regions.bed.gz")
    parser.add_argument("--quantized", required=True, help="mosdepth <prefix>.quantized.bed.gz")
    parser.add_argument("--low-label", default="LOW", help="quantize label of the bin below the report threshold")
    parser.add_argument("--targets", required=True, help="capture target BED")
    parser.add_argument("--report-threshold", type=int, required=True, help="depth below which bases are gaps (e.g. 20)")
    parser.add_argument("--panels", nargs="*", default=[], help="gene-list files; first = main panel")
    args = parser.parse_args()

    exons, levels = read_exons(args.thresholds, args.regions)
    if args.report_threshold not in levels:
        sys.exit(f"ERROR: report threshold {args.report_threshold}x is not among the mosdepth thresholds {levels}")
    low = read_intervals(args.quantized, args.low_label)
    targets = read_intervals(args.targets)

    for exon in exons:
        exon["gaps"] = overlaps(low, exon["chrom"], exon["start"], exon["end"])
        exon["gap_bp"] = sum(hi - lo for lo, hi in exon["gaps"])
        exon["targeted_bp"] = sum(hi - lo for lo, hi in overlaps(targets, exon["chrom"], exon["start"], exon["end"]))

    by_hgnc, by_symbol, by_symbol_upper = {}, {}, {}
    for exon in exons:
        if exon["hgnc"].startswith("HGNC:"):
            by_hgnc.setdefault(exon["hgnc"], set()).add(exon["key"])
        by_symbol.setdefault(exon["gene"], set()).add(exon["key"])
        by_symbol_upper.setdefault(exon["gene"].upper(), set()).add(exon["key"])

    keys = {exon["key"] for exon in exons}

    def resolve(entry):
        if entry in keys:
            return {entry}
        if entry.upper().startswith("HGNC:"):
            return by_hgnc.get("HGNC:" + entry.split(":", 1)[1])
        return by_symbol.get(entry) or by_symbol_upper.get(entry.upper())

    # Panels -> HGNC IDs; no panel = every gene
    panels = [read_panel(path) for path in args.panels]
    if not panels:
        panels = [{"name": "All genes", "version": "NA", "file": "",
                   "entries": sorted({exon["key"] for exon in exons}), "all": True}]
    used_slugs = set()
    for panel in panels:
        panel["genes"], panel["not_found"] = [], []
        for entry in panel["entries"]:
            hits = resolve(entry)
            if hits:
                panel["genes"].extend(key for key in sorted(hits) if key not in panel["genes"])
            else:
                panel["not_found"].append(entry)
        base = slug(panel["name"])
        panel["slug"], n = base, 2
        while panel["slug"] in used_slugs:
            panel["slug"], n = f"{base}_{n}", n + 1
        used_slugs.add(panel["slug"])
    main_genes = set(panels[0]["genes"])
    for panel in panels[1:]:
        panel["outside_main"] = [key for key in panel["genes"] if key not in main_genes]

    membership = {}
    for panel in panels:
        for key in panel["genes"]:
            membership.setdefault(key, []).append(panel["name"])
    reported = [exon for exon in exons if exon["key"] in membership]
    threshold = args.report_threshold

    # Exons
    level_cols = [f"pct_{level}x" for level in levels]
    with open(f"{args.prefix}.coverage_exons.tsv", "w") as out:
        out.write("\t".join(["gene", "hgnc_id", "refseq", "ensembl", "mane_status", "exon", "chrom", "start", "end",
                             "bp", "mean_depth", *level_cols, f"bp_below_{threshold}x", "pct_targeted", "panels"]) + "\n")
        for e in reported:
            out.write("\t".join([e["gene"], e["hgnc"], e["refseq"], e["enst"], e["status"], e["exon"], e["chrom"],
                                 str(e["start"] + 1), str(e["end"]), str(e["bp"]), "%.2f" % e["mean"],
                                 *[pct(e["at"][level], e["bp"]) for level in levels], str(e["gap_bp"]),
                                 pct(e["targeted_bp"], e["bp"]), ";".join(membership[e["key"]])]) + "\n")

    # Transcripts (one row per transcript of each panel gene, MANE Select first)
    transcripts = {}
    for e in reported:
        transcripts.setdefault(e["enst"], []).append(e)
    ordered = sorted(transcripts.values(), key=lambda t: (t[0]["gene"], t[0]["status"] != "MANE_Select", t[0]["enst"]))
    with open(f"{args.prefix}.coverage_genes.tsv", "w") as out:
        out.write("\t".join(["gene", "hgnc_id", "refseq", "ensembl", "mane_status", "exons", "coding_bp", "mean_depth",
                             *level_cols, f"exons_below_{threshold}x", f"bp_below_{threshold}x", "pct_targeted",
                             "status", "panels"]) + "\n")
        for t in ordered:
            first, bp = t[0], sum(e["bp"] for e in t)
            gap_bp = sum(e["gap_bp"] for e in t)
            out.write("\t".join([first["gene"], first["hgnc"], first["refseq"], first["enst"], first["status"],
                                 str(len(t)), str(bp), "%.2f" % (sum(e["mean"] * e["bp"] for e in t) / bp),
                                 *[pct(sum(e["at"][level] for e in t), bp) for level in levels],
                                 str(sum(1 for e in t if e["gap_bp"])), str(gap_bp),
                                 pct(sum(e["targeted_bp"] for e in t), bp), "gaps" if gap_bp else "complete",
                                 ";".join(membership[first["key"]])]) + "\n")

    # Per panel: gaps and summary. Panel totals use the union of its exons, so an exon shared by
    # a gene's MANE Select and Plus Clinical transcripts counts once.
    summary_rows = []
    for panel in panels:
        genes = set(panel["genes"])
        panel_exons = [e for e in reported if e["key"] in genes]
        union = {}
        for e in panel_exons:
            union.setdefault(e["chrom"], []).append((e["start"], e["end"]))
        total_bp = 0
        merged_by_chrom = {}
        for chrom, intervals in union.items():
            intervals.sort()
            merged = []
            for start, end in intervals:
                if merged and start <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], end))
                else:
                    merged.append((start, end))
            merged_by_chrom[chrom] = merged
            total_bp += sum(end - start for start, end in merged)
        low_bp = sum(hi - lo for chrom, merged in merged_by_chrom.items()
                     for start, end in merged for lo, hi in overlaps(low, chrom, start, end))

        gap_rows = []
        for e in panel_exons:
            for lo, hi in e["gaps"]:
                targeted = sum(b - a for a, b in overlaps(targets, e["chrom"], lo, hi))
                gap_rows.append((e, lo, hi, "yes" if targeted == hi - lo else "no" if targeted == 0 else "partly"))
        gap_rows.sort(key=lambda row: (row[0]["gene"], row[0]["enst"], int(row[0]["exon"]), row[1]))
        stem = f"{args.prefix}.{panel['slug']}.coverage_gaps"
        with open(stem + ".tsv", "w") as tsv, open(stem + ".bed", "w") as bed:
            tsv.write("\t".join(["gene", "hgnc_id", "refseq", "ensembl", "mane_status", "exon", "chrom", "start",
                                 "end", "length", "depth", "targeted"]) + "\n")
            for e, lo, hi, targeted in gap_rows:
                tsv.write("\t".join([e["gene"], e["hgnc"], e["refseq"], e["enst"], e["status"], e["exon"], e["chrom"],
                                     str(lo + 1), str(hi), str(hi - lo), f"<{threshold}x", targeted]) + "\n")
                bed.write(f"{e['chrom']}\t{lo}\t{hi}\t{e['gene']}|{e['refseq']}|exon{e['exon']}\n")

        genes_with_gaps = sorted({e["gene"] for e, _, _, _ in gap_rows})
        summary_rows.append([
            args.prefix, panel["name"], panel["version"],
            str(len(panel["entries"])), str(len(genes)), short_list(panel["not_found"]),
            short_list(sorted({e["gene"] for e in exons if e["key"] in panel.get("outside_main", [])})),
            str(total_bp), pct(total_bp - low_bp, total_bp), str(len(gap_rows)), str(low_bp),
            short_list(genes_with_gaps),
        ])
        if panel["not_found"]:
            print(f"WARNING: {args.prefix}: {len(panel['not_found'])} gene(s) of panel '{panel['name']}' not in the "
                  f"exon BED: {', '.join(panel['not_found'])}", file=sys.stderr)
        if panel.get("outside_main"):
            print(f"WARNING: {args.prefix}: sub-panel '{panel['name']}' has gene(s) not in the main panel "
                  f"'{panels[0]['name']}': {summary_rows[-1][6]}", file=sys.stderr)

    with open(f"{args.prefix}.coverage_summary.tsv", "w") as out:
        out.write("\t".join(["sample", "panel", "version", "genes_listed", "genes_found", "not_found",
                             "not_in_main_panel", "bp", f"pct_{threshold}x", "gaps", f"bp_below_{threshold}x",
                             "genes_with_gaps"]) + "\n")
        for row in summary_rows:
            out.write("\t".join(row) + "\n")


if __name__ == "__main__":
    main()
