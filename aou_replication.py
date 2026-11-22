# !! AoU-CONTROLLED — DO NOT DOWNLOAD TO LOCAL PC !!
"""All of Us v9 Alzheimer disease case-control associations on the Researcher Workbench."""

from pathlib import Path
import json
import math
import re
import shutil
import subprocess
import uuid
from urllib.request import Request, urlopen

import hail as hl
import numpy as np


# GRCh38 chromosome 1, REF, ALT and exposure effect allele. Proxies are in
# decreasing reference r² order, then prespecified reference rank and rsID.
ORIGINAL = (
    ("rs11205277", 149920979, "A", "G", "G"),
    ("rs45548131", 149927497, "G", "A", "A"),
    ("rs12723224", 150126312, "G", "A", "A"),
    ("rs11205354", 150276693, "C", "A", "A"),
    ("rs6670974", 150323220, "G", "A", "A"),
    ("rs146199089", 150341981, "G", "A", "A"),
)
PROXIES = (
    ("rs11584613", 150323605, "A", "C", "C"),
    ("rs12136332", 150333521, "C", "T", "T"),
    ("rs67733549", 150339186, "G", "A", "A"),
    ("rs3850841", 150343815, "G", "A", "A"),
    ("rs36023386", 150346796, "T", "G", "G"),
    ("rs7519691", 150347152, "A", "G", "G"),
    ("rs7522820", 150347425, "T", "C", "C"),
    ("rs12137967", 150359039, "G", "A", "A"),
    ("rs12121966", 150367040, "T", "C", "C"),
    ("rs2173376", 150383214, "C", "T", "T"),
    ("rs68097764", 150395604, "C", "T", "T"),
    ("rs12134306", 150404696, "G", "A", "A"),
    ("rs36029278", 150409359, "A", "G", "G"),
    ("rs12741448", 150410545, "G", "A", "A"),
    ("rs9651184", 150410805, "C", "T", "T"),
    ("rs11205368", 150412038, "A", "G", "G"),
    ("rs36122812", 150412419, "G", "A", "A"),
    ("rs11589873", 150413955, "T", "C", "C"),
    ("rs11588184", 150415239, "G", "A", "A"),
    ("rs11588185", 150415257, "G", "A", "A"),
    ("rs56321241", 150416553, "G", "T", "T"),
    ("rs12128653", 150384366, "A", "G", "G"),
    ("rs11205366", 150392799, "C", "T", "T"),
    ("rs11589632", 150415310, "C", "T", "T"),
    ("rs12126958", 150317171, "G", "A", "A"),
    ("rs7542510", 150306392, "C", "T", "T"),
    ("rs1050818", 150294139, "A", "C", "C"),
)
SCENARIOS = ("primary_AD", "AD_one_record", "age_ge65", "EHR_span_ge365",
             "controls_without_MCI", "ADRD_repeated", "first_recorded_AD_washout")


def verify_workspace_bucket(bucket):
    """Resolve controlled storage from the active Verily workspace before any EHR write."""
    wb = shutil.which("wb") or str(Path.home() / ".local" / "bin" / "wb")
    metadata = "http://metadata.google.internal/computeMetadata/v1/instance/attributes/terra-workspace-id"
    with urlopen(Request(metadata, headers={"Metadata-Flavor": "Google"}), timeout=5) as response:
        workspace_id = response.read(256).decode().strip()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,127}", workspace_id):
        raise ValueError("An active Verily workspace is required")
    cmd = [wb, "resource", "list", "--type=GCS_BUCKET", "--stewardship=CONTROLLED",
           "--workspace=" + workspace_id, "--format=JSON"]
    resources = json.loads(subprocess.run(cmd, capture_output=True, text=True,
                                          check=True, timeout=45).stdout)
    allowed = {r["bucketName"] for r in resources if r.get("resourceType") == "GCS_BUCKET"
               and r.get("stewardshipType") == "CONTROLLED"}
    if bucket.removeprefix("gs://").rstrip("/") not in allowed:
        raise ValueError("The EHR destination is outside this workspace's controlled storage")


def clinical_cohort(cdr, billing_project, workspace_bucket, maximum_bytes_billed=10 * 1024**3):
    """Build an EHR Hail Table in an authorized v9 workspace, keyed by s."""
    from google.cloud import bigquery

    if not re.fullmatch(r"[a-z][a-z0-9-]*\.[A-Za-z0-9_]+", cdr):
        raise ValueError("Use the fully qualified project.dataset for the v9 CDR")
    if not re.fullmatch(r"gs://[a-z0-9._-]+/?", workspace_bucket):
        raise ValueError("A workspace bucket, without a subdirectory, is required")
    if "aou-datasets" in workspace_bucket:
        raise ValueError("The EHR intermediate must stay in your controlled workspace bucket")
    verify_workspace_bucket(workspace_bucket)
    client = bigquery.Client(project=billing_project)
    fields = {field.name for field in client.get_table(cdr + ".person").schema}
    if "sex_at_birth_source_concept_id" not in fields:
        raise ValueError("The required v9 sex-at-birth source field is missing")
    years = [expr for name, expr in (("year_of_birth", "p.year_of_birth"),
                                     ("birth_datetime", "EXTRACT(YEAR FROM p.birth_datetime)"))
             if name in fields]
    if not years:
        raise ValueError("The generalized birth year is unavailable")
    birth = years[0] if len(years) == 1 else "COALESCE(" + ", ".join(years) + ")"
    sql = Path(__file__).with_name("aou_phenotype.sql").read_text(encoding="utf-8")
    sql = sql.replace("{{CDR}}", cdr).replace("{{BIRTH_YEAR}}", birth)
    job = client.query(sql, job_config=bigquery.QueryJobConfig(maximum_bytes_billed=maximum_bytes_billed))
    records = job.result(page_size=5000)
    names = [field.name for field in records.schema]
    bools = {"any_dementia", "any_mci", "first_ad_washout_ok"}
    fields = dict.fromkeys(names, hl.tint32)
    fields.update(s=hl.tstr, age=hl.tfloat64, sex=hl.tfloat64)
    fields.update(dict.fromkeys(bools, hl.tbool))
    path = workspace_bucket.rstrip("/") + "/sv2a_ehr_" + uuid.uuid4().hex + ".tsv"
    # OUTPUT CLASSIFICATION: AoU-CONTROLLED — KEEP ON WORKBENCH
    with hl.hadoop_open(path, "w") as handle:
        handle.write("\t".join(names) + "\n")
        for row in records:
            if row["sex"] not in (0, 1):
                continue
            values = [str(row[k]).lower() if k in bools else str(row[k]) for k in names]
            handle.write("\t".join(values) + "\n")
    return hl.import_table(path, types=fields, key="s")


def column_name(value):
    value = value.strip().lstrip("\ufeff").strip()
    if len(value) >= 2 and value[0] in ("'", '"') and value[0] == value[-1]:
        value = value[1:-1].strip()
    return value.lower()


def keyed_tsv(path, field, no_header=False):
    """Read a v9 tab-delimited resource and normalize its participant key."""
    ht = hl.import_table(path, no_header=no_header, impute=False,
                         missing=["", "NA", "NaN", "nan", "."])
    aliases = {s: column_name(s) for s in ht.row.dtype.fields}
    if len(aliases) != len(set(aliases.values())):
        raise ValueError("Ambiguous v9 metadata column names")
    ht = ht.rename({k: v for k, v in aliases.items() if k != v})
    value = ht[field].replace(r"^\s+|\s+$", "")
    quoted = (value.startswith('"') & value.endswith('"')) | (value.startswith("'") & value.endswith("'"))
    ht = ht.key_by(s=hl.if_else(quoted, value[1:-1], value).replace(r"^\s+|\s+$", ""))
    if ht.aggregate(hl.agg.count_where(~hl.or_else(ht.s.matches(r"^[1-9][0-9]{0,17}$"), False))):
        raise ValueError("Unrecognized sample key format")
    if ht.count() != ht.select().distinct().count():
        raise ValueError("Duplicate sample keys in metadata")
    return ht


def eligible_samples(ehr, ancestry, metrics, flagged, related, issue1, issue8):
    """Join v9 resources keyed by s; retain the phenotype fields for all seven definitions."""
    if ehr.count() != ehr.select().distinct().count():
        raise ValueError("Duplicate EHR sample keys")
    ht = ehr.annotate(ancestry=ancestry[ehr.key], metric=metrics[ehr.key])
    ht = ht.filter(ht.ancestry.ancestry_pred_other.lower() == "eur")
    for excluded in (flagged, related, issue1, issue8):
        ht = ht.anti_join(excluded)
    pc = ht.ancestry.pca_features
    if pc.dtype == hl.tstr:
        pc = pc.replace(r"[\[\]\s]", "").split(",")
    ht = ht.annotate(batch=ht.metric.site_id, pcs=pc[:10].map(lambda x: hl.float64(x)))
    keep = (hl.is_finite(ht.age) & hl.literal({0., 1.}).contains(ht.sex)
            & hl.is_defined(ht.batch) & (hl.len(ht.pcs) == 10)
            & hl.all(lambda v: hl.is_defined(v) & hl.is_finite(v), ht.pcs))
    return ht.filter(keep).drop("ancestry", "metric")


def workbench_inputs(cdr, billing_project, workspace_bucket, v9_root, maximum_bytes_billed=10 * 1024**3):
    """Prepare v9 inputs from an authorized release root ending in /v9."""
    root = v9_root.rstrip("/")
    if not root.startswith("gs://") or not root.endswith("/v9"):
        raise ValueError("Specify the v9 Controlled Tier release root")
    ehr = clinical_cohort(cdr, billing_project, workspace_bucket, maximum_bytes_billed)
    base = root + "/wgs/short_read/snpindel"
    ancestry = keyed_tsv(base + "/aux/ancestry/ancestry_preds.tsv", "research_id")
    metrics = keyed_tsv(base + "/aux/qc/genomics_metrics.tsv", "research_id")
    flagged = keyed_tsv(base + "/aux/qc/flagged_samples.tsv", "s")
    related = keyed_tsv(base + "/aux/relatedness/relatedness_flagged_samples.tsv", "sample_id")
    issues = []
    for number in (1, 8):
        path = root + f"/known_issues/v9_known_issue_{number}_wgs.txt"
        with hl.hadoop_open(path) as source:
            fields = [column_name(x) for x in source.readline(8193).rstrip("\r\n").split("\t")]
        if len(fields) == 1 and fields[0].isdecimal():
            issues.append(keyed_tsv(path, "f0", no_header=True))
        else:
            ids = set(fields) & {"research_id", "s", "person_id", "sample_id.s", "sample_id"}
            if len(ids) != 1:
                raise ValueError("Unrecognized v9 exclusion-list format")
            issues.append(keyed_tsv(path, ids.pop()))
    samples = eligible_samples(ehr, ancestry, metrics, flagged, related, *issues)
    return base + "/acaf_threshold/splitMT/hail.mt", samples


def target_calls(split_mt_path, samples):
    """Read exact biallelic rows from the v9 ACAF split MatrixTable."""
    reference = [hl.Struct(locus=hl.Locus("chr1", pos, reference_genome="GRCh38"),
                           alleles=[ref, alt], rsid=name, effect_allele=ea)
                 for name, pos, ref, alt, ea in ORIGINAL + PROXIES]
    indices = hl.Table.parallelize(reference, key=["locus", "alleles"])
    mt = hl.read_matrix_table(split_mt_path)
    intervals = [hl.Interval(r.locus, r.locus, includes_start=True, includes_end=True)
                 for r in reference]
    mt = hl.filter_intervals(mt, intervals)
    mt = mt.annotate_rows(target=indices[mt.row_key])
    mt = mt.filter_rows(hl.is_defined(mt.target))
    return mask_calls(mt, samples)


def mask_calls(mt, samples):
    mt = mt.annotate_cols(person=samples[hl.str(mt.s)])
    mt = mt.filter_cols(hl.is_defined(mt.person))
    ft_pass = hl.is_missing(mt.FT) | (mt.FT == "PASS") | (mt.FT == ".")
    use_gt = hl.is_defined(mt.GT) & (mt.GT.ploidy == 2) & ft_pass & (mt.GQ >= 20)
    mt = mt.select_entries(GT=hl.or_missing(use_gt, mt.GT))
    dosage = hl.if_else(mt.target.effect_allele == mt.alleles[1], mt.GT.n_alt_alleles(),
                        2 - mt.GT.n_alt_alleles())
    mt = mt.annotate_entries(dosage=hl.float64(dosage))
    site_pass = hl.is_missing(mt.filters) | hl.all(lambda x: x == "PASS", mt.filters)
    return mt.select_rows(rsid=mt.target.rsid, effect_allele=mt.target.effect_allele,
                          site_pass=site_pass).select_cols("person")


def cohort_labels(mt, scenario):
    if scenario not in SCENARIOS:
        raise ValueError("Unknown outcome definition")
    p = mt.person
    case = (p.ad_dates >= 2) & (p.ad_span_days >= 30)
    control = (p.ad_dates == 0) & ~p.any_dementia
    if scenario == "AD_one_record":
        case = p.ad_dates >= 1
    elif scenario == "ADRD_repeated":
        case = (p.dementia_dates >= 2) & (p.dementia_span_days >= 30)
    elif scenario == "first_recorded_AD_washout":
        case &= p.first_ad_washout_ok
    elif scenario == "controls_without_MCI":
        control &= ~p.any_mci
    age = 65 if scenario == "age_ge65" else 60
    days = 365 if scenario == "EHR_span_ge365" else 730
    mt = mt.annotate_cols(case=hl.int32(case), eligible=(p.age >= age) & (p.ehr_span_days >= days) & (case | control))
    return mt.filter_cols(mt.eligible)


def passing_variants(mt):
    """Restore structurally filtered entries as missing for the call-rate denominators."""
    mt = mt.unfilter_entries()
    called = hl.is_defined(mt.GT)
    mt = mt.annotate_rows(
        case_ac=hl.agg.filter(mt.case == 1, hl.agg.call_stats(mt.GT, mt.alleles).AC),
        control_ac=hl.agg.filter(mt.case == 0, hl.agg.call_stats(mt.GT, mt.alleles).AC),
        case_rate=hl.agg.filter(mt.case == 1, hl.agg.fraction(called)),
        control_rate=hl.agg.filter(mt.case == 0, hl.agg.fraction(called)),
        control_hwe=hl.agg.filter(mt.case == 0, hl.agg.hardy_weinberg_test(mt.GT).p_value))
    minor_count = hl.min(mt.case_ac[0] + mt.control_ac[0], mt.case_ac[1] + mt.control_ac[1])
    passed = (mt.site_pass & (mt.case_rate >= .98) & (mt.control_rate >= .98)
              & (hl.abs(mt.case_rate - mt.control_rate) <= .02)
              & hl.is_finite(mt.control_hwe) & (mt.control_hwe >= 1e-6)
              & (hl.min(mt.case_ac) >= 10) & (hl.min(mt.control_ac) >= 10)
              & (minor_count >= 20))
    return mt.filter_rows(passed)


def select_variants(passing):
    """Only rs6670974 has a prespecified substitution list."""
    names = [r[0] for r in ORIGINAL]
    if "rs6670974" not in passing:
        names[names.index("rs6670974")] = next((r[0] for r in PROXIES if r[0] in passing), None)
    return [snp for snp in names if snp in passing]


def covariates(mt):
    p = mt.person
    age = (p.age - 75.) / 10.
    values = [hl.float64(1), age, age**2, p.sex]
    centers = sorted(mt.aggregate_cols(hl.agg.collect_as_set(p.batch)))
    if not set(centers).issubset({"bi", "bcm", "uw"}):
        raise ValueError("Unrecognized v9 sequencing center")
    values.extend(hl.float64(p.batch == center) for center in centers[1:])
    values.extend(p.pcs[j] for j in range(10))
    cross = mt.aggregate_cols(hl.agg.array_agg(lambda x: hl.agg.sum(x),
                                              hl.array([a*b for a in values for b in values])))
    gram = np.asarray(cross).reshape(len(values), len(values))
    chosen = []
    for j in range(len(values)):
        idx = chosen + [j]
        block = gram[np.ix_(idx, idx)]
        diag = np.sqrt(np.maximum(np.diag(block), 1e-300))
        if np.linalg.matrix_rank(block/np.outer(diag, diag), tol=1e-10) == len(idx):
            chosen.append(j)
    if 0 not in chosen:
        raise ValueError("The intercept could not be estimated")
    return [values[i] for i in chosen]


def analyze(matrix, scenarios=SCENARIOS):
    """Return aggregate variant coefficients for MR, including Firth checks."""
    summaries = []
    for scenario in scenarios:
        mt = passing_variants(cohort_labels(matrix, scenario))
        population = mt.aggregate_cols(hl.agg.counter(mt.case))
        passing = mt.aggregate_rows(hl.agg.collect(mt.rsid))
        if len(passing) != len(set(passing)):
            raise ValueError("Duplicate variant rows")
        for name in select_variants(set(passing)):
            one = mt.filter_rows(mt.rsid == name)
            one = one.filter_cols(hl.agg.all(hl.is_defined(one.GT)))
            counts = one.aggregate_cols(hl.agg.counter(one.case))
            if min(counts.get(0, 0), counts.get(1, 0)) < 50:
                continue
            covs = covariates(one)
            for method in ("wald", "firth"):
                fits = hl.logistic_regression_rows(method, one.case, one.dosage, covs,
                    max_iterations=100, tolerance=1e-8, pass_through=["rsid", "effect_allele"])
                result = fits.collect()[0]
                ok = (result.fit is not None and result.fit.converged and not result.fit.exploded
                      and result.beta is not None and math.isfinite(result.beta)
                      and result.p_value is not None and 0 <= result.p_value <= 1)
                se = result.standard_error if method == "wald" else None
                if method == "wald":
                    ok = ok and se is not None and math.isfinite(se) and se > 0
                summaries.append(dict(scenario=scenario, rsid=name, ea=result.effect_allele,
                                      test=method, beta=result.beta if ok else None,
                                      se=se if ok else None, p=result.p_value if ok else None,
                                      eligible_cases=population[1], eligible_controls=population[0],
                                      n_case=counts[1], n_control=counts[0], converged=bool(ok)))
    return summaries


def regional_associations(split_mt_path, samples, variants):
    """Run primary-AD Wald fits for one batch of harmonized external variants.

    Each input row has GRCh38 position and canonical effect_allele/other_allele.
    rsid may be absent. Batch by position when querying the full cis window.
    """
    keys = set()
    rows = []
    for v in variants:
        pos = int(v["position"])
        effect, other = v["effect_allele"], v["other_allele"]
        pair = tuple(sorted((effect, other)))
        if not (148903318 <= pos <= 150918572 and pair in
                {("A", "C"), ("A", "G"), ("C", "T"), ("G", "T")}):
            raise ValueError("Expected a nonpalindromic biallelic SNP in the SV2A cis window")
        if (pos, pair) in keys:
            raise ValueError("Duplicate regional variant")
        keys.add((pos, pair))
        rows.append(hl.Struct(locus=hl.Locus("chr1", pos, reference_genome="GRCh38"),
            allele_a=pair[0], allele_b=pair[1], rsid=v.get("rsid"), effect_allele=effect))
    if not rows:
        raise ValueError("No regional targets")
    schema = hl.tstruct(locus=hl.tlocus("GRCh38"), allele_a=hl.tstr, allele_b=hl.tstr,
                        rsid=hl.tstr, effect_allele=hl.tstr)
    lookup = hl.Table.parallelize(rows, schema=schema, key=["locus", "allele_a", "allele_b"])
    positions = [row.locus.position for row in rows]
    ends = [hl.Locus("chr1", f(positions), reference_genome="GRCh38") for f in (min, max)]
    mt = hl.filter_intervals(hl.read_matrix_table(split_mt_path),
                             [hl.Interval(*ends, includes_start=True, includes_end=True)])
    mt = mt.filter_rows(hl.len(mt.alleles) == 2)
    pair = hl.sorted(mt.alleles)
    mt = mt.annotate_rows(target=lookup[mt.locus, pair[0], pair[1]])
    mt = mt.filter_rows(hl.is_defined(mt.target))
    matched = mt.rows()
    matched = matched.key_by("locus", pair=hl.sorted(matched.alleles)).select()
    if matched.count() != matched.distinct().count():
        raise ValueError("Duplicate regional genotype row")
    mt = passing_variants(cohort_labels(mask_calls(mt, samples), "primary_AD"))
    mt = mt.filter_rows((hl.sum(mt.case_ac) >= 100) & (hl.sum(mt.control_ac) >= 100))
    # With all eligible columns present, Hail mean-imputes missing x within each SNP.
    fit = hl.logistic_regression_rows("wald", mt.case, mt.dosage, covariates(mt),
            max_iterations=100, tolerance=1e-8, pass_through=["rsid", "effect_allele"])
    fit = fit.filter(fit.fit.converged & ~fit.fit.exploded & hl.is_finite(fit.beta)
                     & hl.is_finite(fit.standard_error) & (fit.standard_error > 0)
                     & hl.is_finite(fit.p_value) & (fit.p_value >= 0) & (fit.p_value <= 1))
    return fit.select("rsid", "effect_allele", "beta", se=fit.standard_error, p=fit.p_value)

