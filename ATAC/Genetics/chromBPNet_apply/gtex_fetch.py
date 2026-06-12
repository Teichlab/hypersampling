#!/usr/bin/env python3

import argparse
import csv
import json
import re
import time
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
import requests


BASE_URL = "https://gtexportal.org/api/v2"
SINGLE_EQTL_ENDPOINT = BASE_URL + "/association/singleTissueEqtl"
DYN_EQTL_ENDPOINT = BASE_URL + "/association/dyneqtl"
GENE_ENDPOINT = BASE_URL + "/reference/gene"


GENOTYPE_COLORS = {
    0: "blue",    # homozygous reference
    1: "purple",  # heterozygous
    2: "red",     # homozygous alternate
}


def log(msg):
    print(msg, flush=True)


def split_items(values):
    """
    Parse CLI list values.

    Accepts:
      --variants a b c
      --variants a,b,c
      --variants @variants.txt
    """
    out = []

    if not values:
        return out

    for value in values:
        if value is None:
            continue

        value = str(value).strip()

        if not value:
            continue

        if value.startswith("@"):
            path = value[1:]
            with open(path, "r") as handle:
                for line in handle:
                    line = line.strip()

                    if not line or line.startswith("#"):
                        continue

                    for part in re.split(r"[\s,]+", line):
                        part = part.strip()
                        if part:
                            out.append(part)

            continue

        for part in value.split(","):
            part = part.strip()
            if part:
                out.append(part)

    seen = set()
    deduped = []

    for x in out:
        if x not in seen:
            deduped.append(x)
            seen.add(x)

    return deduped


def safe_path_component(value, fallback="unknown"):
    if value is None or str(value).strip() == "":
        value = fallback

    value = str(value).strip()
    value = value.replace(":", "_")
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    value = re.sub(r"_+", "_", value)
    value = value.strip("._-")

    return value or fallback


def normalize_variant_id(raw_variant, genome_build_suffix="b38"):
    """
    Convert common hg38 inputs to GTEx variant IDs.

    Accepted:
      3_194579238_G_T
      chr3_194579238_G_T
      3_194579238_G_T_b38
      chr3_194579238_G_T_b38

    rsIDs are left unchanged, but dyneqtl usually needs GTEx chr_pos_ref_alt_build IDs.
    """
    v = str(raw_variant).strip()

    if not v:
        raise ValueError("Empty variant ID")

    if v.lower().startswith("rs"):
        return v

    parts = v.split("_")

    if len(parts) not in (4, 5):
        raise ValueError(
            "Variant '{}' is not in chr_pos_ref_alt[_build] form. "
            "Example: chr3_194579238_G_T_b38 or 3_194579238_G_T".format(raw_variant)
        )

    chrom = parts[0]

    if not chrom.startswith("chr"):
        chrom = "chr" + chrom

    if len(parts) == 4:
        parts = [chrom, parts[1], parts[2], parts[3], genome_build_suffix]
    else:
        parts = [chrom, parts[1], parts[2], parts[3], parts[4]]

    return "_".join(parts)


def folder_variant_name(gtex_variant_id, keep_gtex_variant_folder=False):
    if keep_gtex_variant_folder:
        return safe_path_component(gtex_variant_id)

    v = str(gtex_variant_id)

    if v.startswith("chr"):
        v = v[3:]

    v = re.sub(r"_b\d+$", "", v)

    return safe_path_component(v)


def parse_variant_id(gtex_variant_id):
    parts = str(gtex_variant_id).split("_")

    if len(parts) >= 5 and parts[0].startswith("chr"):
        return {
            "chromosome": parts[0],
            "position": int(parts[1]) if parts[1].isdigit() else parts[1],
            "ref": parts[2],
            "alt": parts[3],
            "genome_build": parts[4],
        }

    return {
        "chromosome": None,
        "position": None,
        "ref": None,
        "alt": None,
        "genome_build": None,
    }


def genotype_label(dosage, ref, alt):
    if pd.isna(dosage):
        return None

    try:
        d = int(dosage)
    except Exception:
        return str(dosage)

    if ref and alt:
        return {
            0: ref + "/" + ref,
            1: ref + "/" + alt,
            2: alt + "/" + alt,
        }.get(d, str(dosage))

    return {
        0: "homozygous_ref",
        1: "heterozygous",
        2: "homozygous_alt",
    }.get(d, str(dosage))


def json_safe(obj):
    if obj is None:
        return None

    if isinstance(obj, dict):
        return {str(k): json_safe(v) for k, v in obj.items()}

    if isinstance(obj, (list, tuple)):
        return [json_safe(x) for x in obj]

    if hasattr(obj, "item"):
        try:
            return obj.item()
        except Exception:
            pass

    try:
        if pd.isna(obj):
            return None
    except Exception:
        pass

    return obj


def request_json(session, url, params=None, json_body=None, method="GET", retries=4, timeout=90):
    for attempt in range(retries):
        if method.upper() == "POST":
            response = session.post(url, params=params, json=json_body, timeout=timeout)
        else:
            response = session.get(url, params=params, timeout=timeout)

        if response.status_code in (429, 500, 502, 503, 504) and attempt < retries - 1:
            time.sleep(2 ** attempt)
            continue

        if not response.ok:
            raise RuntimeError(
                "GTEx request failed: HTTP {}\nURL: {}\nResponse: {}".format(
                    response.status_code,
                    response.url,
                    response.text[:2000],
                )
            )

        return response.json()

    raise RuntimeError("Request failed after retries")


def get_paging_info(payload):
    return (
        payload.get("pagingInfo")
        or payload.get("paging_info")
        or payload.get("paging")
        or {}
    )


def paginated_get(session, url, params, items_per_page=100000):
    rows = []
    page = 0

    while True:
        p = dict(params)
        p["page"] = page
        p["itemsPerPage"] = items_per_page

        payload = request_json(session, url, params=p)

        page_rows = payload.get("data", [])

        if page_rows is None:
            page_rows = []

        rows.extend(page_rows)

        paging = get_paging_info(payload)
        n_pages = paging.get("numberOfPages")

        if n_pages is not None:
            if page + 1 >= int(n_pages):
                break
        else:
            if len(page_rows) < items_per_page:
                break

        page += 1

    return rows


def normalise_dyneqtl_response(payload):
    """
    dyneqtl generally returns a single Eqtl object.
    Be defensive about wrappers.
    """
    if not isinstance(payload, dict):
        raise ValueError("Unexpected dyneqtl response type: {}".format(type(payload)))

    if "genotypes" in payload or "gencodeId" in payload or "geneSymbol" in payload:
        return payload

    wrapped = payload.get("data")

    if isinstance(wrapped, dict):
        return wrapped

    if isinstance(wrapped, list) and len(wrapped) > 0 and isinstance(wrapped[0], dict):
        return wrapped[0]

    raise ValueError("Unexpected dyneqtl response shape: {}".format(list(payload.keys())))


def gene_key(value):
    if value is None:
        return None

    v = str(value).strip()

    if not v:
        return None

    if v.upper().startswith("ENSG"):
        return v.split(".")[0].upper()

    return v.upper()


def association_matches_gene_filter(row, requested_gene_keys):
    if not requested_gene_keys:
        return True

    candidates = set()

    for field in ("geneSymbol", "gencodeId", "geneId"):
        val = row.get(field)
        key = gene_key(val)

        if key:
            candidates.add(key)

        if val and str(val).upper().startswith("ENSG"):
            candidates.add(str(val).upper())

    return bool(candidates.intersection(requested_gene_keys))


def resolve_genes(session, gene_inputs, genome_build="GRCh38/hg38", gencode_version=None):
    """
    Resolve HGNC symbols or Ensembl IDs to versioned GENCODE IDs using /reference/gene.
    Returns dict keyed by original input.
    """
    resolved = {}

    if not gene_inputs:
        return resolved

    params = {
        "geneId": gene_inputs,
        "genomeBuild": genome_build,
        "itemsPerPage": 100000,
    }

    if gencode_version:
        params["gencodeVersion"] = gencode_version

    try:
        records = paginated_get(
            session,
            GENE_ENDPOINT,
            params=params,
            items_per_page=100000,
        )
    except Exception as exc:
        log("WARNING: Could not resolve genes with /reference/gene: {}".format(exc))
        records = []

    by_key = {}

    for rec in records:
        for field in ("geneSymbol", "gencodeId", "geneId"):
            key = gene_key(rec.get(field))

            if key and key not in by_key:
                by_key[key] = rec

        gid = rec.get("gencodeId") or rec.get("geneId")

        if gid:
            by_key[str(gid).upper()] = rec
            by_key[str(gid).split(".")[0].upper()] = rec

    for g in gene_inputs:
        key = gene_key(g)
        rec = by_key.get(key)

        if rec is None and str(g).upper() in by_key:
            rec = by_key[str(g).upper()]

        if rec is None:
            if re.match(r"^ENSG\d+\.\d+$", str(g), re.IGNORECASE):
                rec = {
                    "geneSymbol": g,
                    "gencodeId": g,
                    "inputGene": g,
                    "resolution": "input_versioned_gencode",
                }
            else:
                rec = {
                    "geneSymbol": g,
                    "gencodeId": None,
                    "inputGene": g,
                    "resolution": "unresolved",
                }
        else:
            rec = dict(rec)
            rec["inputGene"] = g
            rec["resolution"] = "reference_gene"

        resolved[g] = rec

    return resolved


def fetch_significant_associations(session, variants, tissues, dataset_id, items_per_page):
    params = {
        "variantId": variants,
        "tissueSiteDetailId": tissues,
        "datasetId": dataset_id,
    }

    return paginated_get(
        session,
        SINGLE_EQTL_ENDPOINT,
        params=params,
        items_per_page=items_per_page,
    )


def fetch_dyneqtl(session, variant_id, tissue_id, gencode_id, dataset_id):
    params = {
        "variantId": variant_id,
        "tissueSiteDetailId": tissue_id,
        "gencodeId": gencode_id,
        "datasetId": dataset_id,
    }

    payload = request_json(session, DYN_EQTL_ENDPOINT, params=params)

    return normalise_dyneqtl_response(payload), payload


def build_point_dataframe(result, assoc, variant_id, tissue_input, dataset_id, gene_record=None):
    assoc = assoc or {}
    gene_record = gene_record or {}

    expr_values = result.get("data", []) or []
    genotypes = result.get("genotypes", []) or []

    if len(expr_values) != len(genotypes):
        raise ValueError(
            "Expression/genotype length mismatch for {} {} {}: {} vs {}".format(
                variant_id,
                tissue_input,
                assoc.get("gencodeId")
                or result.get("gencodeId")
                or gene_record.get("gencodeId"),
                len(expr_values),
                len(genotypes),
            )
        )

    v = parse_variant_id(variant_id)

    gencode_id = (
        result.get("gencodeId")
        or assoc.get("gencodeId")
        or gene_record.get("gencodeId")
    )

    gene_symbol = (
        result.get("geneSymbol")
        or assoc.get("geneSymbol")
        or gene_record.get("geneSymbol")
        or gencode_id
    )

    tissue_site = (
        result.get("tissueSiteDetailId")
        or assoc.get("tissueSiteDetailId")
        or tissue_input
    )

    ontology_id = result.get("ontologyId") or assoc.get("ontologyId")
    snp_id = result.get("snpId") or assoc.get("snpId")

    rows = []

    for i, pair in enumerate(zip(expr_values, genotypes)):
        expr, dosage = pair

        rows.append(
            {
                "point_index": i,
                "variant_id": variant_id,
                "snp_id": snp_id,
                "chromosome": v["chromosome"],
                "position": v["position"],
                "ref": v["ref"],
                "alt": v["alt"],
                "genome_build": v["genome_build"],
                "tissue_site_detail_id": tissue_site,
                "ontology_id": ontology_id,
                "gene_symbol": gene_symbol,
                "gencode_id": gencode_id,
                "normalized_expression": expr,
                "alt_allele_dosage": dosage,
                "genotype": genotype_label(dosage, v["ref"], v["alt"]),
                "dataset_id": dataset_id,
                "static_p_value": assoc.get("pValue"),
                "static_nes": assoc.get("nes"),
                "dynamic_p_value": result.get("pValue"),
                "dynamic_nes": result.get("nes"),
                "dynamic_se": result.get("error"),
                "dynamic_t_statistic": result.get("tStatistic"),
                "dynamic_maf": result.get("maf"),
                "dynamic_p_value_threshold": result.get("pValueThreshold"),
                "homo_ref_count": result.get("homoRefCount"),
                "het_count": result.get("hetCount"),
                "homo_alt_count": result.get("homoAltCount"),
            }
        )

    return pd.DataFrame(rows)


def result_summary_without_arrays(result):
    excluded = set(["data", "genotypes"])
    return {k: v for k, v in result.items() if k not in excluded}


def fmt_stat(value, digits=3):
    if value is None:
        return "NA"

    try:
        if pd.isna(value):
            return "NA"
    except Exception:
        pass

    try:
        return "{:.{}g}".format(float(value), digits)
    except Exception:
        return str(value)


def fmt_pvalue(value):
    if value is None:
        return "NA"

    try:
        if pd.isna(value):
            return "NA"
    except Exception:
        pass

    try:
        return "{:.2e}".format(float(value))
    except Exception:
        return str(value)


def deterministic_jitter(n, width=0.18):
    """
    Deterministic low-amplitude jitter so plots are reproducible.
    """
    vals = []

    if n <= 1:
        return [0.0] * n

    for i in range(n):
        # Deterministic pseudo-random sequence in [-0.5, 0.5]
        x = ((i * 37) % 101) / 100.0 - 0.5
        vals.append(x * width)

    return vals


def plot_genotype_boxplot(data_df, out_pdf):
    """
    Generate one 300 dpi PDF boxplot in a result directory.

    X-axis: genotype
    Y-axis: normalized expression
    Overlay: raw expression points with low alpha

    Colours:
      hom ref = blue
      het = purple
      hom alt = red
    """
    required = {
        "alt_allele_dosage",
        "genotype",
        "normalized_expression",
        "variant_id",
        "gene_symbol",
        "gencode_id",
        "tissue_site_detail_id",
    }

    missing = required - set(data_df.columns)

    if missing:
        raise ValueError("Cannot plot; data frame missing columns: {}".format(missing))

    d = data_df.copy()
    d = d.dropna(subset=["alt_allele_dosage", "normalized_expression"])

    if d.empty:
        raise ValueError("Cannot plot; no non-missing genotype/expression points")

    d["alt_allele_dosage"] = d["alt_allele_dosage"].astype(int)

    dosage_table = (
        d[["alt_allele_dosage", "genotype"]]
        .drop_duplicates()
        .sort_values("alt_allele_dosage")
    )

    dosages = list(dosage_table["alt_allele_dosage"])
    labels = list(dosage_table["genotype"])

    values = []

    for dosage in dosages:
        y = d.loc[
            d["alt_allele_dosage"] == dosage,
            "normalized_expression",
        ].astype(float).values

        values.append(y)

    fig, ax = plt.subplots(figsize=(5.2, 5.0))

    bp = ax.boxplot(
        values,
        labels=labels,
        showfliers=False,
        patch_artist=True,
        widths=0.55,
    )

    for patch, dosage in zip(bp["boxes"], dosages):
        color = GENOTYPE_COLORS.get(int(dosage), "grey")
        patch.set_facecolor(color)
        patch.set_alpha(0.25)
        patch.set_edgecolor(color)
        patch.set_linewidth(1.5)

    for median in bp["medians"]:
        median.set_color("black")
        median.set_linewidth(1.5)

    for whisker in bp["whiskers"]:
        whisker.set_color("black")
        whisker.set_linewidth(1.0)

    for cap in bp["caps"]:
        cap.set_color("black")
        cap.set_linewidth(1.0)

    for x_pos, dosage in enumerate(dosages, start=1):
        y = d.loc[
            d["alt_allele_dosage"] == dosage,
            "normalized_expression",
        ].astype(float).values

        jitter = deterministic_jitter(len(y), width=0.22)
        x = [x_pos + j for j in jitter]

        ax.scatter(
            x,
            y,
            color=GENOTYPE_COLORS.get(int(dosage), "grey"),
            alpha=0.25,
            s=12,
            linewidths=0,
        )

    variant_id = d["variant_id"].iloc[0]
    gene_symbol = d["gene_symbol"].iloc[0]
    gencode_id = d["gencode_id"].iloc[0]
    tissue_id = d["tissue_site_detail_id"].iloc[0]
    ontology_id = d["ontology_id"].iloc[0] if "ontology_id" in d.columns else None

    nes = None
    pval = None

    if "dynamic_nes" in d.columns:
        nes = d["dynamic_nes"].dropna().iloc[0] if not d["dynamic_nes"].dropna().empty else None

    if "dynamic_p_value" in d.columns:
        pval = d["dynamic_p_value"].dropna().iloc[0] if not d["dynamic_p_value"].dropna().empty else None

    if nes is None and "static_nes" in d.columns:
        nes = d["static_nes"].dropna().iloc[0] if not d["static_nes"].dropna().empty else None

    if pval is None and "static_p_value" in d.columns:
        pval = d["static_p_value"].dropna().iloc[0] if not d["static_p_value"].dropna().empty else None

    tissue_name = str(tissue_id).replace("_", " ")

    if ontology_id is not None and not pd.isna(ontology_id):
        tissue_line = "{} ({})".format(tissue_name, ontology_id)
    else:
        tissue_line = tissue_name

    title = (
        "{}\n"
        "{} ({})\n"
        "{}\n"
        "NES={}, p={}"
    ).format(
        variant_id,
        gene_symbol,
        gencode_id,
        tissue_line,
        fmt_stat(nes),
        fmt_pvalue(pval),
    )

    ax.set_title(title, fontsize=10)
    ax.set_xlabel("Genotype", fontsize=11)
    ax.set_ylabel("Normalized expression", fontsize=11)

    ax.grid(axis="y", alpha=0.25)
    ax.set_axisbelow(True)

    fig.tight_layout()
    fig.savefig(out_pdf, dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_result_folder(
    outdir,
    keep_gtex_variant_folder,
    variant_id,
    tissue_input,
    result,
    assoc,
    data_df,
    dataset_id,
    gene_record=None,
    source="significant_association",
    make_plot=True,
):
    assoc = assoc or {}
    gene_record = gene_record or {}

    tissue_site = (
        result.get("tissueSiteDetailId")
        or assoc.get("tissueSiteDetailId")
        or tissue_input
    )

    ontology_id = result.get("ontologyId") or assoc.get("ontologyId")

    gencode_id = (
        result.get("gencodeId")
        or assoc.get("gencodeId")
        or gene_record.get("gencodeId")
    )

    gene_symbol = (
        result.get("geneSymbol")
        or assoc.get("geneSymbol")
        or gene_record.get("geneSymbol")
        or gencode_id
    )

    variant_folder = folder_variant_name(
        variant_id,
        keep_gtex_variant_folder=keep_gtex_variant_folder,
    )

    tissue_folder = safe_path_component(tissue_site)
    gene_folder = safe_path_component(gene_symbol or gencode_id)

    folder = Path(outdir) / variant_folder / tissue_folder / gene_folder
    folder.mkdir(parents=True, exist_ok=True)

    data_path = folder / "data.csv"
    metadata_path = folder / "metadata.json"
    plot_path = folder / "plot.pdf"

    data_df.to_csv(data_path, index=False)

    plot_status = "not_requested"
    plot_message = ""

    if make_plot:
        try:
            plot_genotype_boxplot(data_df, plot_path)
            plot_status = "ok"
        except Exception as exc:
            plot_status = "failed"
            plot_message = str(exc)
            log("  Plot failed: {}".format(exc))

    metadata = {
        "created_at": datetime.utcnow().isoformat(timespec="seconds") + "Z",
        "source": source,
        "api": {
            "base_url": BASE_URL,
            "single_tissue_eqtl_endpoint": SINGLE_EQTL_ENDPOINT,
            "dynamic_eqtl_endpoint": DYN_EQTL_ENDPOINT,
            "reference_gene_endpoint": GENE_ENDPOINT,
        },
        "input": {
            "variant_id": variant_id,
            "tissue_id": tissue_input,
            "dataset_id": dataset_id,
            "gene_input": gene_record.get("inputGene"),
        },
        "resolved": {
            "variant_id": variant_id,
            "variant_fields": parse_variant_id(variant_id),
            "tissue_site_detail_id": tissue_site,
            "ontology_id": ontology_id,
            "tissue_display_name": str(tissue_site).replace("_", " ")
            if tissue_site
            else None,
            "gene_symbol": gene_symbol,
            "gencode_id": gencode_id,
            "snp_id": result.get("snpId") or assoc.get("snpId"),
        },
        "counts": {
            "n_points": int(data_df.shape[0]),
            "homo_ref_count": result.get("homoRefCount"),
            "het_count": result.get("hetCount"),
            "homo_alt_count": result.get("homoAltCount"),
        },
        "static_association": assoc if assoc else None,
        "dynamic_eqtl_summary": result_summary_without_arrays(result),
        "gene_resolution": gene_record if gene_record else None,
        "plot": {
            "plot_pdf": str(plot_path),
            "status": plot_status,
            "message": plot_message,
            "dpi": 300,
            "genotype_colours": {
                "homozygous_reference": "blue",
                "heterozygous": "purple",
                "homozygous_alternate": "red",
            },
        },
        "output": {
            "folder": str(folder),
            "data_csv": str(data_path),
            "metadata_json": str(metadata_path),
            "plot_pdf": str(plot_path),
        },
        "notes": [
            "data.csv contains one row per aligned GTEx dyneqtl expression/genotype point.",
            "GTEx dyneqtl output does not expose sample IDs for these plotted points; point_index is positional within this association.",
            "Genotypes are represented as ALT allele dosage: 0, 1, or 2.",
            "plot.pdf shows genotype on the x-axis and normalized expression on the y-axis.",
        ],
    }

    with open(metadata_path, "w") as handle:
        json.dump(json_safe(metadata), handle, indent=2, sort_keys=True)

    return {
        "variant_id": variant_id,
        "tissue_site_detail_id": tissue_site,
        "ontology_id": ontology_id,
        "gene_symbol": gene_symbol,
        "gencode_id": gencode_id,
        "source": source,
        "n_points": int(data_df.shape[0]),
        "data_csv": str(data_path),
        "metadata_json": str(metadata_path),
        "plot_pdf": str(plot_path),
        "plot_status": plot_status,
        "dynamic_p_value": result.get("pValue"),
        "dynamic_nes": result.get("nes"),
        "static_p_value": assoc.get("pValue") if assoc else None,
        "static_nes": assoc.get("nes") if assoc else None,
        "status": "ok",
        "message": "",
    }


def main():
    parser = argparse.ArgumentParser(
        description=(
            "GTEx eQTL command-line helper: significant associations plus "
            "per-genotype expression data and genotype boxplots."
        )
    )

    parser.add_argument(
        "--variants",
        "--variant-id",
        nargs="+",
        required=True,
        help=(
            "Variant ID(s), e.g. chr3_194579238_G_T_b38 or 3_194579238_G_T. "
            "Use @file for a list."
        ),
    )

    parser.add_argument(
        "--tissues",
        "--tissue-id",
        nargs="+",
        required=True,
        help=(
            "GTEx tissue IDs or ontology IDs, e.g. Heart_Left_Ventricle or "
            "UBERON:0006566. Use @file for a list."
        ),
    )

    parser.add_argument(
        "--genes",
        nargs="*",
        default=None,
        help=(
            "Optional HGNC gene symbols or Ensembl/GENCODE IDs. "
            "Filters significant associations by default. Use @file for a list."
        ),
    )

    parser.add_argument(
        "--dataset-id",
        default="gtex_v10",
        help="GTEx dataset ID. Default: gtex_v10",
    )

    parser.add_argument(
        "--outdir",
        default="./gtex",
        help="Output root directory. Default: ./gtex",
    )

    parser.add_argument(
        "--genome-build-suffix",
        default="b38",
        help="Variant build suffix to append when missing. Default: b38",
    )

    parser.add_argument(
        "--items-per-page",
        type=int,
        default=100000,
        help="GTEx pagination size. Default: 100000",
    )

    parser.add_argument(
        "--keep-gtex-variant-folder",
        action="store_true",
        help=(
            "Use full GTEx variant ID as the variant folder name instead of "
            "stripping chr/_b38."
        ),
    )

    parser.add_argument(
        "--calculate-missing-genes",
        action="store_true",
        help=(
            "When --genes is supplied, also run dyneqtl for requested "
            "gene/variant/tissue combinations absent from significant eQTL results."
        ),
    )

    parser.add_argument(
        "--no-plots",
        action="store_true",
        help="Do not generate plot.pdf files.",
    )

    parser.add_argument(
        "--gencode-version",
        default=None,
        help="Optional GENCODE version for /reference/gene, e.g. v26. Usually leave unset.",
    )

    parser.add_argument(
        "--genome-build",
        default="GRCh38/hg38",
        help="Genome build for /reference/gene. Default: GRCh38/hg38",
    )

    args = parser.parse_args()

    raw_variants = split_items(args.variants)
    tissues = split_items(args.tissues)
    genes = split_items(args.genes)

    if not raw_variants:
        raise SystemExit("No variants supplied")

    if not tissues:
        raise SystemExit("No tissues supplied")

    variants = []

    for raw in raw_variants:
        variants.append(
            normalize_variant_id(
                raw,
                genome_build_suffix=args.genome_build_suffix,
            )
        )

    log("Variants: {}".format(", ".join(variants)))
    log("Tissues: {}".format(", ".join(tissues)))

    if genes:
        log("Gene filter: {}".format(", ".join(genes)))

    log("Dataset: {}".format(args.dataset_id))
    log("Output root: {}".format(args.outdir))

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    session = requests.Session()

    gene_filter_keys = set([gene_key(g) for g in genes if gene_key(g)])

    resolved_genes = {}

    if genes and args.calculate_missing_genes:
        log("Resolving requested genes with /reference/gene ...")

        resolved_genes = resolve_genes(
            session,
            genes,
            genome_build=args.genome_build,
            gencode_version=args.gencode_version,
        )

        for g, rec in resolved_genes.items():
            log(
                "  {} -> {} ({})".format(
                    g,
                    rec.get("gencodeId"),
                    rec.get("geneSymbol"),
                )
            )

    log("Fetching significant single-tissue eQTL associations ...")

    associations = fetch_significant_associations(
        session,
        variants=variants,
        tissues=tissues,
        dataset_id=args.dataset_id,
        items_per_page=args.items_per_page,
    )

    log("Fetched {} significant association rows".format(len(associations)))

    if gene_filter_keys:
        before = len(associations)

        associations = [
            a for a in associations
            if association_matches_gene_filter(a, gene_filter_keys)
        ]

        log("After gene filtering: {} / {} association rows".format(len(associations), before))

    manifest_rows = []
    completed_keys = set()

    for idx, assoc in enumerate(associations, start=1):
        variant_id = assoc.get("variantId")
        tissue_id = assoc.get("tissueSiteDetailId")
        gencode_id = assoc.get("gencodeId")
        gene_symbol = assoc.get("geneSymbol") or gencode_id

        if not variant_id or not tissue_id or not gencode_id:
            manifest_rows.append(
                {
                    "variant_id": variant_id,
                    "tissue_site_detail_id": tissue_id,
                    "gene_symbol": gene_symbol,
                    "gencode_id": gencode_id,
                    "source": "significant_association",
                    "status": "failed",
                    "message": (
                        "Missing variantId, tissueSiteDetailId, or gencodeId "
                        "in association row"
                    ),
                }
            )
            continue

        key = (variant_id, tissue_id, gencode_id)
        completed_keys.add(key)

        label = "[{}/{}] {} | {} | {}".format(
            idx,
            len(associations),
            variant_id,
            tissue_id,
            gene_symbol,
        )

        log(label)

        try:
            result, raw_payload = fetch_dyneqtl(
                session,
                variant_id,
                tissue_id,
                gencode_id,
                args.dataset_id,
            )

            data_df = build_point_dataframe(
                result,
                assoc,
                variant_id,
                tissue_id,
                args.dataset_id,
            )

            row = write_result_folder(
                outdir=outdir,
                keep_gtex_variant_folder=args.keep_gtex_variant_folder,
                variant_id=variant_id,
                tissue_input=tissue_id,
                result=result,
                assoc=assoc,
                data_df=data_df,
                dataset_id=args.dataset_id,
                source="significant_association",
                make_plot=not args.no_plots,
            )

            manifest_rows.append(row)

            log("  wrote {} points -> {}".format(row["n_points"], row["data_csv"]))

            if not args.no_plots:
                log("  wrote plot -> {}".format(row["plot_pdf"]))

        except Exception as exc:
            log("  FAILED: {}".format(exc))

            manifest_rows.append(
                {
                    "variant_id": variant_id,
                    "tissue_site_detail_id": tissue_id,
                    "gene_symbol": gene_symbol,
                    "gencode_id": gencode_id,
                    "source": "significant_association",
                    "status": "failed",
                    "message": str(exc),
                }
            )

    if genes and args.calculate_missing_genes:
        dynamic_jobs = []

        for variant_id in variants:
            for tissue_id in tissues:
                for input_gene, rec in resolved_genes.items():
                    gencode_id = rec.get("gencodeId")

                    if not gencode_id:
                        manifest_rows.append(
                            {
                                "variant_id": variant_id,
                                "tissue_site_detail_id": tissue_id,
                                "gene_symbol": rec.get("geneSymbol") or input_gene,
                                "gencode_id": None,
                                "source": "dynamic_only",
                                "status": "failed",
                                "message": (
                                    "Could not resolve requested gene to a "
                                    "versioned GENCODE ID"
                                ),
                            }
                        )
                        continue

                    key = (variant_id, tissue_id, gencode_id)

                    if key not in completed_keys:
                        dynamic_jobs.append((variant_id, tissue_id, input_gene, rec))
                        completed_keys.add(key)

        if dynamic_jobs:
            log(
                "Running dyneqtl for {} requested gene/variant/tissue combinations "
                "not found in significant associations ...".format(len(dynamic_jobs))
            )

        for idx, job in enumerate(dynamic_jobs, start=1):
            variant_id, tissue_id, input_gene, rec = job
            gencode_id = rec.get("gencodeId")
            gene_symbol = rec.get("geneSymbol") or input_gene

            log(
                "[dynamic {}/{}] {} | {} | {}".format(
                    idx,
                    len(dynamic_jobs),
                    variant_id,
                    tissue_id,
                    gene_symbol,
                )
            )

            try:
                result, raw_payload = fetch_dyneqtl(
                    session,
                    variant_id,
                    tissue_id,
                    gencode_id,
                    args.dataset_id,
                )

                data_df = build_point_dataframe(
                    result,
                    None,
                    variant_id,
                    tissue_id,
                    args.dataset_id,
                    gene_record=rec,
                )

                row = write_result_folder(
                    outdir=outdir,
                    keep_gtex_variant_folder=args.keep_gtex_variant_folder,
                    variant_id=variant_id,
                    tissue_input=tissue_id,
                    result=result,
                    assoc=None,
                    data_df=data_df,
                    dataset_id=args.dataset_id,
                    gene_record=rec,
                    source="dynamic_only",
                    make_plot=not args.no_plots,
                )

                manifest_rows.append(row)

                log("  wrote {} points -> {}".format(row["n_points"], row["data_csv"]))

                if not args.no_plots:
                    log("  wrote plot -> {}".format(row["plot_pdf"]))

            except Exception as exc:
                log("  FAILED: {}".format(exc))

                manifest_rows.append(
                    {
                        "variant_id": variant_id,
                        "tissue_site_detail_id": tissue_id,
                        "gene_symbol": gene_symbol,
                        "gencode_id": gencode_id,
                        "source": "dynamic_only",
                        "status": "failed",
                        "message": str(exc),
                    }
                )

    manifest_path = outdir / "manifest.csv"
    run_metadata_path = outdir / "run_metadata.json"

    if manifest_rows:
        manifest_df = pd.DataFrame(manifest_rows)
        manifest_df.to_csv(manifest_path, index=False)
    else:
        with open(manifest_path, "w", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=[
                    "variant_id",
                    "tissue_site_detail_id",
                    "gene_symbol",
                    "gencode_id",
                    "source",
                    "status",
                    "message",
                ],
            )
            writer.writeheader()

    run_metadata = {
        "created_at": datetime.utcnow().isoformat(timespec="seconds") + "Z",
        "dataset_id": args.dataset_id,
        "input_variants": raw_variants,
        "normalized_variants": variants,
        "input_tissues": tissues,
        "input_genes": genes,
        "calculate_missing_genes": bool(args.calculate_missing_genes),
        "plots_enabled": not args.no_plots,
        "outdir": str(outdir.resolve()),
        "manifest_csv": str(manifest_path),
        "api": {
            "base_url": BASE_URL,
            "single_tissue_eqtl_endpoint": SINGLE_EQTL_ENDPOINT,
            "dynamic_eqtl_endpoint": DYN_EQTL_ENDPOINT,
            "reference_gene_endpoint": GENE_ENDPOINT,
        },
        "summary": {
            "significant_associations_after_filter": len(associations),
            "manifest_rows": len(manifest_rows),
            "ok_rows": sum(1 for r in manifest_rows if r.get("status") == "ok"),
            "failed_rows": sum(1 for r in manifest_rows if r.get("status") == "failed"),
        },
    }

    with open(run_metadata_path, "w") as handle:
        json.dump(json_safe(run_metadata), handle, indent=2, sort_keys=True)

    log("")
    log("Done.")
    log("Manifest: {}".format(manifest_path))
    log("Run metadata: {}".format(run_metadata_path))


if __name__ == "__main__":
    main()