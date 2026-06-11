#!/usr/bin/env python3
"""
01_inspect_vcf.py  —  Stage 1 inspection of the HCC1395 VEP-annotated somatic VCF.

GOAL (what an interviewer should see you reasoning about):
  Before we generate a single peptide, we must understand the raw material:
    - How many somatic variants are there?
    - How many actually carry a VEP (CSQ) annotation we can act on?
    - What CONSEQUENCE TYPES are present (missense, frameshift, ...)? These decide
      which variants can produce a neoantigen at all.
    - Where do the two numbers we will FILTER on later live, namely:
        * VAF  (variant allele frequency)  -> a proxy for tumor clonality / purity
        * transcript expression (TPM-like) -> "is this mutated transcript even made?"

DESIGN CHOICE: this script DISCOVERS fields from the VCF header instead of
hard-coding names. Different annotation pipelines name these fields differently,
and silently assuming the wrong field is a classic, hard-to-spot bug.

Usage:
    python scripts/01_inspect_vcf.py \
        --vcf data/HCC1395_inputs/annotated.expression.vcf.gz
"""

import argparse
import sys
from collections import Counter

import pysam


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
def parse_csq_format(header):
    """
    VEP packs many sub-fields into one INFO field called CSQ. The ORDER of those
    sub-fields is written into the CSQ header description, e.g.:

        Description="Consequence annotations from Ensembl VEP. Format:
                     Allele|Consequence|IMPACT|SYMBOL|Gene|...|"

    We parse that 'Format: A|B|C|...' string so we know which '|'-separated slot
    holds the Consequence term. Returns a list of sub-field names, or None.
    """
    if "CSQ" not in header.info:
        return None
    desc = header.info["CSQ"].description
    if "Format:" not in desc:
        return None
    fmt = desc.split("Format:")[1].strip()
    return [x.strip() for x in fmt.split("|")]


def print_header_fields(records, title):
    """Pretty-print a set of header meta-records (INFO or FORMAT)."""
    print(f"\n{title} fields available ({len(records)}):")
    print(f"  {'ID':<14}{'Number':<8}{'Type':<10}Description")
    print("  " + "-" * 78)
    for rec in records.values():
        desc = (rec.description or "").replace("\n", " ")
        if len(desc) > 60:
            desc = desc[:57] + "..."
        print(f"  {rec.name:<14}{str(rec.number):<8}{str(rec.type):<10}{desc}")


def looks_like_vaf(name, desc):
    """Heuristic: is this FORMAT field the variant allele frequency?"""
    name_u = name.upper()
    desc_l = (desc or "").lower()
    return name_u in {"AF", "VAF"} or "allele frequency" in desc_l


def looks_like_expression(name, desc):
    """Heuristic: is this FORMAT field a (per-sample) expression value?"""
    name_u = name.upper()
    desc_l = (desc or "").lower()
    # TX = transcript-level, GX = gene-level (vatools vcf-expression-annotator)
    return name_u in {"TX", "GX"} or "expression" in desc_l


def show_example_for_format_field(vcf_path, field, samples):
    """
    Find the first record where some sample carries a value for `field`,
    and print one concrete sample row. Re-opens the file so we always start
    from the top (cheap for a teaching-size VCF).
    """
    vf = pysam.VariantFile(vcf_path)
    for rec in vf:
        for s in samples:
            try:
                val = rec.samples[s].get(field)
            except KeyError:
                val = None
            if val not in (None, (), (None,)):
                locus = f"{rec.chrom}:{rec.pos} {rec.ref}>{','.join(map(str, rec.alts or []))}"
                print(f"    e.g. {locus}")
                for s2 in samples:
                    v2 = rec.samples[s2].get(field)
                    print(f"         sample {s2:<28} {field} = {v2}")
                vf.close()
                return
    vf.close()
    print(f"    (no sample carried a value for {field})")


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Inspect a VEP-annotated somatic VCF.")
    ap.add_argument(
        "--vcf",
        default="data/HCC1395_inputs/annotated.expression.vcf.gz",
        help="Path to the VEP/expression-annotated somatic VCF (bgzipped).",
    )
    args = ap.parse_args()

    try:
        vf = pysam.VariantFile(args.vcf)
    except Exception as e:
        sys.exit(f"ERROR: could not open {args.vcf}\n  {e}")

    samples = list(vf.header.samples)
    print("=" * 80)
    print(f"Inspecting: {args.vcf}")
    print(f"Samples in VCF ({len(samples)}): {samples}")
    print("=" * 80)

    # --- CSQ format layout -------------------------------------------------
    csq_fields = parse_csq_format(vf.header)
    if csq_fields is None:
        print("\nWARNING: no CSQ field found in header — is this VEP-annotated?")
        consequence_idx = None
    else:
        print(f"\nCSQ sub-fields ({len(csq_fields)}): {csq_fields}")
        consequence_idx = (
            csq_fields.index("Consequence") if "Consequence" in csq_fields else None
        )

    # --- Single pass over all variant records ------------------------------
    total = 0
    with_csq = 0
    protein_altering = 0
    consequence_counts = Counter()

    # Consequence terms that can create a novel peptide (neoantigen-relevant).
    PROTEIN_ALTERING = {
        "missense_variant",
        "frameshift_variant",
        "inframe_insertion",
        "inframe_deletion",
        "stop_lost",
        "start_lost",
        "protein_altering_variant",
    }

    for rec in vf:
        total += 1
        csq = rec.info.get("CSQ")
        if not csq:
            continue
        with_csq += 1

        # CSQ is a tuple: one entry per (transcript) annotation.
        if isinstance(csq, str):
            csq = (csq,)

        rec_is_protein_altering = False
        if consequence_idx is not None:
            for entry in csq:
                parts = entry.split("|")
                if consequence_idx >= len(parts):
                    continue
                # VEP joins multiple terms on one transcript with '&'
                for term in parts[consequence_idx].split("&"):
                    if term:
                        consequence_counts[term] += 1
                        if term in PROTEIN_ALTERING:
                            rec_is_protein_altering = True
        if rec_is_protein_altering:
            protein_altering += 1

    vf.close()

    # --- Report: counts ----------------------------------------------------
    print("\n" + "-" * 80)
    print("VARIANT COUNTS")
    print("-" * 80)
    print(f"  Total variants:                 {total}")
    print(f"  Variants carrying a CSQ:        {with_csq}")
    print(f"  Variants with >=1 protein-altering consequence: {protein_altering}")

    print("\nConsequence types (counted per transcript annotation, '&' split):")
    for term, n in consequence_counts.most_common():
        flag = "  <-- neoantigen-relevant" if term in PROTEIN_ALTERING else ""
        print(f"  {term:<35}{n:>8}{flag}")

    # --- Report: header fields --------------------------------------------
    print("\n" + "-" * 80)
    print("HEADER FIELDS (INFO / FORMAT)")
    print("-" * 80)
    print_header_fields(vf.header.info, "INFO")
    print_header_fields(vf.header.formats, "FORMAT")

    # --- Locate VAF + expression fields, with a concrete sample row -------
    print("\n" + "-" * 80)
    print("WHERE ARE VAF AND EXPRESSION?")
    print("-" * 80)

    vaf_fields = [
        f.name for f in vf.header.formats.values()
        if looks_like_vaf(f.name, f.description)
    ]
    expr_fields = [
        f.name for f in vf.header.formats.values()
        if looks_like_expression(f.name, f.description)
    ]

    print(f"\nLikely VAF FORMAT field(s):        {vaf_fields or 'NONE FOUND'}")
    for f in vaf_fields:
        show_example_for_format_field(args.vcf, f, samples)

    print(f"\nLikely expression FORMAT field(s): {expr_fields or 'NONE FOUND'}")
    for f in expr_fields:
        show_example_for_format_field(args.vcf, f, samples)

    print("\nDone.")


if __name__ == "__main__":
    main()
