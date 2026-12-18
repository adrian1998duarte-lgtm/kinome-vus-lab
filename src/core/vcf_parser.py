"""Clinical VCF (.vcf) genomic-to-protein missense parser via MyVariant.info batch API.

Supports standard VCF v4.x files (hg38 default or hg19) with CHROM, POS, ID, REF, ALT columns.
Resolves genomic SNVs -> canonical gene symbol + protein missense substitution (ref, pos, alt)
using MyVariant.info public REST batch endpoint (SnpEff / ClinVar / dbNSFP HGVS protein).
"""

from __future__ import annotations

import re
from typing import Any

import requests

from src.core.spatial_and_clinical import AA3_TO_AA1

HEADERS = {"User-Agent": "KinomeVUSWeb/2.2 (VCF Genomic Annotator)"}
HGVSP_3_RE = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
HGVSP_1_RE = re.compile(r"p\.([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$")


def is_vcf_content(text: str, filename: str = "") -> bool:
    if filename.lower().endswith(".vcf"):
        return True
    for line in text.splitlines()[:25]:
        if line.startswith("##fileformat=VCF") or line.startswith("#CHROM\tPOS"):
            return True
    return False


def parse_vcf_to_protein_variants(
    vcf_text: str,
    assembly: str = "hg38",
    max_snvs: int = 500,
) -> tuple[list[tuple[str, str, int, str]], list[str]]:
    """Parse VCF SNVs (chunked for large files up to 500 SNVs) and resolve to (gene, ref_aa, pos_aa, alt_aa)."""
    hgvs_ids: list[str] = []
    warnings: list[str] = []

    for raw in vcf_text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 5:
            cols = re.split(r"\s+", line)
        if len(cols) < 5:
            continue
        chrom, pos_s, _vid, ref, alts = cols[0], cols[1], cols[2], cols[3].upper(), cols[4].upper()
        if not pos_s.isdigit():
            continue
        chrom_clean = chrom if chrom.lower().startswith("chr") else f"chr{chrom}"
        if chrom_clean.lower() == "chrmt":
            chrom_clean = "chrM"
        for alt in alts.split(","):
            alt = alt.strip()
            if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT" and ref != alt:
                hgvs_ids.append(f"{chrom_clean}:g.{pos_s}{ref}>{alt}")
                if len(hgvs_ids) >= max_snvs:
                    break
        if len(hgvs_ids) >= max_snvs:
            break

    if not hgvs_ids:
        return [], ["No single-nucleotide variants (SNVs) found in uploaded VCF."]

    url = (
        f"https://myvariant.info/v1/variant"
        f"?assembly={assembly}"
        f"&fields=clinvar.gene.symbol,clinvar.hgvs.protein,snpeff.ann,dbnsfp.genename,dbnsfp.hgvsp"
    )
    hits: list[Any] = []
    chunk_size = 200
    for i in range(0, len(hgvs_ids), chunk_size):
        chunk = hgvs_ids[i : i + chunk_size]
        try:
            resp = requests.post(
                url,
                json={"ids": chunk},
                headers={**HEADERS, "Content-Type": "application/json"},
                timeout=30,
            )
            resp.raise_for_status()
            batch_hits = resp.json()
            if isinstance(batch_hits, list):
                hits.extend(batch_hits)
        except requests.RequestException as exc:
            warnings.append(f"MyVariant batch chunk {i // chunk_size + 1} failed ({exc}); partial results returned.")

    parsed: list[tuple[str, str, int, str]] = []
    seen = set()

    for hit in hits:
        if not isinstance(hit, dict) or hit.get("notfound"):
            q = hit.get("query", "unknown") if isinstance(hit, dict) else "unknown"
            warnings.append(f"VCF {q}: not annotated in MyVariant ({assembly}).")
            continue

        gene = None
        prot_candidates: list[str] = []

        # 1. Try ClinVar gene & protein HGVS
        cv = hit.get("clinvar", {})
        if isinstance(cv, dict):
            g_obj = cv.get("gene")
            if isinstance(g_obj, dict) and g_obj.get("symbol"):
                gene = str(g_obj["symbol"]).upper()
            elif isinstance(g_obj, list) and g_obj and isinstance(g_obj[0], dict):
                gene = str(g_obj[0].get("symbol", "")).upper()
            hp = cv.get("hgvs", {}).get("protein") if isinstance(cv.get("hgvs"), dict) else None
            if isinstance(hp, str):
                prot_candidates.append(hp)
            elif isinstance(hp, list):
                prot_candidates.extend(str(x) for x in hp)

        # 2. Fallback to SnpEff missense annotations
        se = hit.get("snpeff", {})
        anns = se.get("ann", []) if isinstance(se, dict) else []
        if isinstance(anns, dict):
            anns = [anns]
        for a in anns:
            if not isinstance(a, dict):
                continue
            if "missense" in str(a.get("effect", "")).lower():
                if not gene and a.get("gene_name"):
                    gene = str(a["gene_name"]).upper()
                if a.get("hgvs_p"):
                    prot_candidates.append(str(a["hgvs_p"]))

        # 3. Fallback to dbNSFP
        db = hit.get("dbnsfp", {})
        if isinstance(db, dict):
            if not gene and db.get("genename"):
                gn = db["genename"]
                gene = str(gn[0] if isinstance(gn, list) else gn).upper()
            dhp = db.get("hgvsp")
            if isinstance(dhp, str):
                prot_candidates.append(dhp)
            elif isinstance(dhp, list):
                prot_candidates.extend(str(x) for x in dhp)

        if not gene:
            warnings.append(f"VCF {hit.get('query')}: no coding missense gene mapped.")
            continue

        matched = None
        for cand in prot_candidates:
            c_clean = cand.strip()
            m3 = HGVSP_3_RE.search(c_clean)
            if m3:
                r3, p_str, a3 = m3.groups()
                if r3 in AA3_TO_AA1 and a3 in AA3_TO_AA1 and r3 != a3:
                    matched = (gene, AA3_TO_AA1[r3], int(p_str), AA3_TO_AA1[a3])
                    break
            m1 = HGVSP_1_RE.search(c_clean)
            if m1:
                r1, p_str, a1 = m1.groups()
                if r1 != a1:
                    matched = (gene, r1, int(p_str), a1)
                    break

        if matched and matched not in seen:
            seen.add(matched)
            parsed.append(matched)
        elif not matched:
            warnings.append(f"VCF {hit.get('query')} ({gene}): non-missense or synonymous variant skipped.")

    return parsed, warnings
