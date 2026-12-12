"""3D Spatial Phosphosite Engine & Commercial-Safe Clinical/Drug Clients.

100% Commercial-Safe data sources:
- UniProtKB REST API (CC BY 4.0): canonical gene resolution & Ser/Thr/Tyr (pY) sites
- AlphaFold DB v6 PDB structures (CC BY 4.0): true 3D Euclidean distances in Angstroms
- CIViC GraphQL API v2 (CC0 / MIT): expert-curated clinical oncology variant evidence
- Open Targets GraphQL API v4 (CC0 1.0 / Apache 2.0): FDA/clinical drugs per kinase/target
- MyVariant.info hg38 (Public Domain ClinVar + gnomAD summary AF)
"""

from __future__ import annotations

import json
import math
import re
import time
from pathlib import Path
from typing import Any

import requests

HEADERS = {"User-Agent": "KinomeVUSWeb/1.0 (Precision Oncology Proteogenomics)"}

AA1_TO_AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
    "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
    "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
    "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
}
AA3_TO_AA1 = {v: k for k, v in AA1_TO_AA3.items()}


def resolve_gene_to_uniprot(gene_symbol: str, cache_dir: Path) -> dict[str, Any] | None:
    """Resolve any human gene symbol to its canonical reviewed Swiss-Prot UniProt accession."""
    gene = gene_symbol.strip().upper()
    cache_path = cache_dir / f"gene_map_{gene}.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    url = (
        f"https://rest.uniprot.org/uniprotkb/search"
        f"?query=gene_exact:{gene}%20AND%20organism_id:9606%20AND%20reviewed:true"
        f"&format=json&size=1&fields=accession,gene_names,protein_name"
    )
    resp = requests.get(url, headers=HEADERS, timeout=20)
    resp.raise_for_status()
    results = resp.json().get("results", [])
    if not results:
        return None

    r0 = results[0]
    pname = (
        r0.get("proteinDescription", {})
        .get("recommendedName", {})
        .get("fullName", {})
        .get("value", gene)
    )
    out = {"gene": gene, "uniprot": r0["primaryAccession"], "protein_name": pname}
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(out), encoding="utf-8")
    return out


def fetch_alphafold_pdb(uniprot: str, cache_dir: Path) -> str | None:
    """Fetch and cache AlphaFold DB v6 3D PDB structure (CC BY 4.0)."""
    pdb_path = cache_dir / f"AF-{uniprot}-F1-model_v6.pdb"
    if pdb_path.exists():
        return pdb_path.read_text(encoding="utf-8")

    # Check prediction metadata first to get exact current PDB URL
    pred_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}"
    pr = requests.get(pred_url, headers=HEADERS, timeout=20)
    if pr.status_code == 404:
        return None
    pr.raise_for_status()
    plist = pr.json()
    if not plist or not plist[0].get("pdbUrl"):
        return None

    pdb_url = plist[0]["pdbUrl"]
    r = requests.get(pdb_url, headers=HEADERS, timeout=30)
    if r.status_code == 404:
        return None
    r.raise_for_status()
    pdb_path.parent.mkdir(parents=True, exist_ok=True)
    pdb_path.write_text(r.text, encoding="utf-8")
    return r.text


def parse_pdb_residue_coords(pdb_text: str | None) -> dict[int, dict[str, Any]]:
    """Extract per-residue CA and functional sidechain (CB/OH/OG/CA) 3D coordinates + pLDDT."""
    if not pdb_text:
        return {}
    coords: dict[int, dict[str, Any]] = {}
    for line in pdb_text.splitlines():
        if not line.startswith("ATOM  "):
            continue
        atom_name = line[12:16].strip()
        if atom_name not in ("CA", "CB", "OG", "OG1", "OH"):
            continue
        try:
            resseq = int(line[22:26].strip())
            x = float(line[30:38].strip())
            y = float(line[38:46].strip())
            z = float(line[46:54].strip())
            bfac = float(line[60:66].strip())
        except ValueError:
            continue
        entry = coords.setdefault(resseq, {"plddt": bfac})
        if atom_name == "CA":
            entry["ca"] = (x, y, z)
            entry["plddt"] = bfac
        elif atom_name in ("OG", "OG1", "OH"):
            entry["phos_atom"] = (x, y, z)
        elif atom_name == "CB":
            entry["cb"] = (x, y, z)
    return coords


def _euclidean(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def compute_3d_spatial_neighbors(
    mut_pos: int,
    unified_sites: dict[int, dict[str, Any]],
    coords: dict[int, dict[str, Any]],
    max_angstroms: float = 8.0,
) -> list[dict[str, Any]]:
    """Find all high-confidence phosphosites (S/T/Y) within `max_angstroms` in 3D folded space."""
    if mut_pos not in coords:
        return []
    m_rec = coords[mut_pos]
    m_pt = m_rec.get("cb") or m_rec.get("ca")
    if not m_pt:
        return []

    neighbors = []
    for sp, site in unified_sites.items():
        if not site.get("is_high_confidence"):
            continue
        if sp not in coords:
            continue
        s_rec = coords[sp]
        s_pt = s_rec.get("phos_atom") or s_rec.get("cb") or s_rec.get("ca")
        if not s_pt:
            continue
        dist = 0.0 if mut_pos == sp else _euclidean(m_pt, s_pt)
        if dist <= max_angstroms:
            lin_dist = abs(mut_pos - sp)
            neighbors.append({
                "site_pos": sp,
                "site_aa": site["aa"],
                "distance_angstroms": round(dist, 2),
                "linear_distance": lin_dist,
                "is_long_range_3d": lin_dist > 7,
                "confidence_class": site["confidence_class"],
                "site_confidence": site["site_confidence"],
                "top_kinase": site.get("top_kinase_name") or ("Tyrosine Kinase (UniProt pY)" if site["aa"] == "Y" else ""),
                "is_tyrosine": site["aa"] == "Y",
                "is_novel_kinome": site.get("is_novel_kinome", False),
                "site_plddt": round(s_rec.get("plddt", 0.0), 1),
            })

    neighbors.sort(key=lambda x: x["distance_angstroms"])
    return neighbors


def detect_denovo_phosphosite(pos: int, ref: str, alt: str, sequence: str) -> dict[str, Any] | None:
    """Detect whether a mutation introduces a brand-new S/T/Y residue inside a canonical kinase motif."""
    if ref in ("S", "T", "Y") or alt not in ("S", "T", "Y"):
        return None
    idx = pos - 1
    n = len(sequence)
    if not (0 <= idx < n):
        return None

    prev3 = sequence[idx - 3] if idx >= 3 else ""
    prev2 = sequence[idx - 2] if idx >= 2 else ""
    prev1 = sequence[idx - 1] if idx >= 1 else ""
    next1 = sequence[idx + 1] if idx + 1 < n else ""
    next2 = sequence[idx + 2] if idx + 2 < n else ""
    next3 = sequence[idx + 3] if idx + 3 < n else ""

    motifs = []
    if alt in ("S", "T"):
        if next1 == "P":
            motifs.append("De novo S/T-P motif (CDK / MAPK / GSK3)")
        if next1 == "Q":
            motifs.append("De novo S/T-Q motif (ATM / ATR DNA damage)")
        if prev3 in ("R", "K"):
            motifs.append("De novo R/K-X-X-S/T basophilic motif (AKT / PKA / CHEK / CAMK)")
        if next3 in ("D", "E") and (next1 in ("D", "E") or next2 in ("D", "E")):
            motifs.append("De novo S/T-X-X-D/E acidophilic motif (CK2)")
    elif alt == "Y":
        if prev1 in ("D", "E") or prev2 in ("D", "E") or prev3 in ("D", "E"):
            motifs.append("De novo acidic Tyrosine motif (SRC / RTK kinase substrate)")
        if next3 in ("M", "I", "L", "V"):
            motifs.append("De novo Y-X-X-Φ motif (SH2 / PI3K / RTK docking)")

    if not motifs:
        return None

    w_start = max(0, idx - 7)
    w_end = min(n, idx + 8)
    mut_window = sequence[w_start:idx] + f"[{alt}]" + sequence[idx + 1:w_end]
    return {
        "created_residue": alt,
        "motifs": motifs,
        "mutated_window": mut_window,
    }


def fetch_gnomad_and_clinvar_variant(
    gene: str,
    ref1: str,
    pos: int,
    alt1: str,
    cache_dir: Path,
) -> dict[str, Any]:
    """Query MyVariant.info (hg38) for ClinVar status + gnomAD Exome/Genome allele frequencies."""
    key = f"{gene}_{ref1}{pos}{alt1}"
    cache_path = cache_dir / f"myvar_hg38_{key}.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    ref3 = AA1_TO_AA3.get(ref1, "")
    alt3 = AA1_TO_AA3.get(alt1, "")
    hgvs_frag = f"p.{ref3}{pos}{alt3}"

    result: dict[str, Any] = {
        "clinvar_id": None,
        "clinvar_significance": "Not in ClinVar",
        "conditions": [],
        "gnomad_exome_af": None,
        "gnomad_genome_af": None,
        "max_gnomad_af": None,
        "pm2_rare": True,
        "bs1_common": False,
        "source_license": "Public Domain (ClinVar) + MIT/Open Summary (gnomAD via MyVariant)",
    }

    try:
        url = (
            f"https://myvariant.info/v1/query"
            f"?q=clinvar.gene.symbol:{gene}%20AND%20clinvar.hgvs.protein:*{hgvs_frag}*"
            f"&assembly=hg38"
            f"&fields=clinvar.variant_id,clinvar.rcv.clinical_significance,"
            f"clinvar.rcv.conditions.name,gnomad_exome.af.af,gnomad_genome.af.af"
            f"&size=3"
        )
        r = requests.get(url, headers=HEADERS, timeout=15)
        r.raise_for_status()
        hits = r.json().get("hits", [])
        if hits:
            h = hits[0]
            cv = h.get("clinvar", {})
            result["clinvar_id"] = cv.get("variant_id")
            rcv = cv.get("rcv", [])
            if isinstance(rcv, dict):
                rcv = [rcv]
            sigs = []
            conds = []
            for item in rcv:
                if isinstance(item, dict):
                    cs = item.get("clinical_significance")
                    if isinstance(cs, str):
                        sigs.append(cs)
                    c = item.get("conditions")
                    if isinstance(c, dict) and c.get("name"):
                        conds.append(c["name"])
                    elif isinstance(c, list):
                        for ci in c:
                            if isinstance(ci, dict) and ci.get("name"):
                                conds.append(ci["name"])
            if sigs:
                result["clinvar_significance"] = "; ".join(sorted(set(sigs)))
            result["conditions"] = sorted({c for c in conds if c.lower() not in ("not provided", "not specified")})[:4]

            ge = h.get("gnomad_exome", {}).get("af", {}).get("af") if isinstance(h.get("gnomad_exome"), dict) else None
            gg = h.get("gnomad_genome", {}).get("af", {}).get("af") if isinstance(h.get("gnomad_genome"), dict) else None
            if isinstance(ge, (int, float)):
                result["gnomad_exome_af"] = float(ge)
            if isinstance(gg, (int, float)):
                result["gnomad_genome_af"] = float(gg)

            afs = [x for x in (result["gnomad_exome_af"], result["gnomad_genome_af"]) if x is not None]
            if afs:
                mx = max(afs)
                result["max_gnomad_af"] = mx
                result["pm2_rare"] = mx < 1e-4
                result["bs1_common"] = mx >= 1e-2
    except Exception:
        pass

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(result), encoding="utf-8")
    return result


def fetch_civic_evidence(gene: str, variant_label: str, cache_dir: Path) -> dict[str, Any]:
    """Query live CIViC GraphQL v2 API (CC0/MIT) for exact variant + gene oncology context."""
    cache_path = cache_dir / f"civic_{gene}_{variant_label}.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    q = """
    query($g: String!, $v: String) {
      exact: browseVariants(featureName: $g, variantName: $v, first: 3) {
        nodes { id name featureName evidenceItemCount link diseases { name } therapies { name } }
      }
      gene_top: browseVariants(featureName: $g, first: 5) {
        totalCount
        nodes { id name evidenceItemCount diseases { name } therapies { name } }
      }
    }
    """
    out: dict[str, Any] = {
        "exact_match": None,
        "gene_total_variants": 0,
        "gene_diseases": [],
        "gene_therapies": [],
        "license": "CC0 / MIT (CIViC v2 API)",
    }
    try:
        r = requests.post(
            "https://civicdb.org/api/graphql",
            json={"query": q, "variables": {"g": gene, "v": variant_label}},
            headers=HEADERS,
            timeout=15,
        )
        r.raise_for_status()
        data = r.json().get("data", {})
        exact_nodes = data.get("exact", {}).get("nodes", [])
        for n in exact_nodes:
            if str(n.get("name", "")).upper() == variant_label.upper():
                out["exact_match"] = {
                    "id": n["id"],
                    "name": n["name"],
                    "evidence_count": n.get("evidenceItemCount", 0),
                    "url": f"https://civicdb.org{n.get('link', '')}",
                    "diseases": [d["name"] for d in n.get("diseases", [])[:5]],
                    "therapies": [t["name"] for t in n.get("therapies", [])[:5]],
                }
                break

        gtop = data.get("gene_top", {})
        out["gene_total_variants"] = gtop.get("totalCount", 0)
        ds, th = set(), set()
        for n in gtop.get("nodes", []):
            for d in n.get("diseases", []):
                ds.add(d["name"])
            for t in n.get("therapies", []):
                th.add(t["name"])
        out["gene_diseases"] = sorted(ds)[:6]
        out["gene_therapies"] = sorted(th)[:6]
    except Exception:
        pass

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(out), encoding="utf-8")
    return out


def fetch_opentargets_drugs(target_symbol: str, cache_dir: Path) -> dict[str, Any]:
    """Query live Open Targets GraphQL v4 API (CC0 1.0) for approved/clinical drugs targeting a kinase or gene."""
    sym = target_symbol.strip().upper()
    if not sym:
        return {"target": "", "drug_count": 0, "drugs": [], "license": "CC0 1.0 (Open Targets)"}

    cache_path = cache_dir / f"opentargets_{sym}.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    q = """
    query($q: String!) {
      search(queryString: $q, entityNames: ["target"], page: {index: 0, size: 1}) {
        hits {
          id
          name
          object {
            ... on Target {
              approvedSymbol
              drugAndClinicalCandidates {
                count
                rows {
                  maxClinicalStage
                  drug { id name }
                  diseases { disease { name } }
                }
              }
            }
          }
        }
      }
    }
    """
    out: dict[str, Any] = {
        "target": sym,
        "ensembl_id": None,
        "drug_count": 0,
        "drugs": [],
        "license": "CC0 1.0 / Apache 2.0 (Open Targets Platform v4)",
    }
    try:
        r = requests.post(
            "https://api.platform.opentargets.org/api/v4/graphql",
            json={"query": q, "variables": {"q": sym}},
            headers=HEADERS,
            timeout=15,
        )
        r.raise_for_status()
        hits = r.json().get("data", {}).get("search", {}).get("hits", [])
        if hits:
            obj = hits[0].get("object", {})
            if obj.get("approvedSymbol", "").upper() == sym:
                out["ensembl_id"] = hits[0].get("id")
                dc = obj.get("drugAndClinicalCandidates", {})
                out["drug_count"] = dc.get("count", 0)
                seen = set()
                drugs = []
                for row in dc.get("rows", []):
                    d = row.get("drug") or {}
                    name = d.get("name")
                    if not name or name in seen:
                        continue
                    seen.add(name)
                    dis = [x["disease"]["name"] for x in (row.get("diseases") or []) if x.get("disease")][:2]
                    drugs.append({
                        "name": name,
                        "chembl_id": d.get("id"),
                        "stage": row.get("maxClinicalStage") or "Clinical",
                        "indications": dis,
                    })
                    if len(drugs) >= 8:
                        break
                out["drugs"] = drugs
    except Exception:
        pass

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(out), encoding="utf-8")
    return out


def compute_acmg_research_tags(
    is_structured: bool,
    impact_type: str,
    spatial_3d_hits: list[dict[str, Any]],
    denovo_hit: dict[str, Any] | None,
    gnomad_info: dict[str, Any],
    am_score: float | None,
) -> list[dict[str, str]]:
    """Produce transparent, research-only ACMG/AMP-aligned evidence hints (NOT a clinical diagnosis)."""
    tags = []

    if is_structured and (
        impact_type in ("DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC", "MOTIF_KEY_POSITION")
        or any(h["distance_angstroms"] <= 6.0 for h in spatial_3d_hits)
    ):
        tags.append({
            "code": "PM1 (Research Hypothesis)",
            "level": "moderate",
            "reason": "Structured-domain (pLDDT>=70) functional phosphosite / kinase motif / <6A 3D pocket (validated OR=4.70-5.46).",
        })

    if gnomad_info.get("bs1_common"):
        tags.append({
            "code": "BS1 (Common Population Variant)",
            "level": "benign",
            "reason": f"High gnomAD allele frequency ({gnomad_info['max_gnomad_af']:.4g}); likely benign polymorphism.",
        })
    elif gnomad_info.get("pm2_rare"):
        af = gnomad_info.get("max_gnomad_af")
        af_txt = "absent in gnomAD" if af is None else f"gnomAD AF={af:.2e} (<1e-4)"
        tags.append({
            "code": "PM2_Supporting",
            "level": "supporting",
            "reason": f"Ultra-rare or absent in population databases ({af_txt}).",
        })

    if am_score is not None and am_score >= 0.564:
        tags.append({
            "code": "PP3 (Computational Concordance)",
            "level": "supporting",
            "reason": f"AlphaMissense pathogenicity score = {am_score:.3f} (>=0.564).",
        })
    elif (am_score is not None and am_score < 0.564) and is_structured and impact_type in (
        "DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC", "MOTIF_KEY_POSITION"
    ):
        tags.append({
            "code": "SIGNALLING_BLINDSPOT_ALERT",
            "level": "warning",
            "reason": f"AlphaMissense scored {am_score:.3f} (<0.564), yet variant disrupts a structured high-confidence kinase switch.",
        })

    if denovo_hit:
        tags.append({
            "code": "DE_NOVO_PHOSPHO_MOTIF",
            "level": "info",
            "reason": "; ".join(denovo_hit["motifs"]),
        })

    return tags
