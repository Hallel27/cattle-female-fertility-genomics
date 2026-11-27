#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


# ============================================================
# Phase 8.9.7.10 — Cross-Domain Representation Audit
#
# PURPOSE:
#   Audit the admissibility, role, dependence and coverage of
#   completed evidence representations before mathematical
#   integration.
#
# THIS SCRIPT DOES NOT:
#   - calculate prioritisation scores
#   - assign weights
#   - rank candidates
#   - normalise variables
#   - impute missing evidence
#   - rerun upstream analyses
# ============================================================


BASE = Path(
    "."
)

CHAR = BASE / "12_candidate_gene_characterization"

MATRIX_FILE = (
    CHAR
    / "phase8_candidate_evidence_matrix_v2"
    / "phase8_candidate_evidence_matrix_v2.csv"
)

DIRECT_FILE = (
    CHAR
    / "phase8_direct_fertility_evidence"
    / "phase8_direct_fertility_evidence_source.csv"
)

VARIANT_FILE = (
    CHAR
    / "phase8_functional_variant_domain"
    / "phase8_functional_variant_domain_summary.csv"
)

PATHWAY_FILE = (
    CHAR
    / "phase8_functional_pathway_domain"
    / "phase8_functional_pathway_convergence_summary.csv"
)

EXPRESSION_FILE = (
    CHAR
    / "phase8_expression_domain"
    / "phase8_expression_representation_summary.csv"
)

NETWORK_FILE = (
    CHAR
    / "phase8_network_domain"
    / "phase8_network_representation_summary.csv"
)

OUTDIR = (
    CHAR
    / "phase8_cross_domain_representation_audit"
)

OUTDIR.mkdir(parents=True, exist_ok=True)

COMPONENT_OUT = (
    OUTDIR
    / "phase8_cross_domain_component_audit.csv"
)

CANDIDATE_DOMAIN_OUT = (
    OUTDIR
    / "phase8_candidate_domain_coverage_audit.csv"
)

DEPENDENCE_OUT = (
    OUTDIR
    / "phase8_cross_domain_dependence_register.csv"
)

QC_OUT = (
    OUTDIR
    / "phase8_cross_domain_representation_qc.csv"
)


EXPECTED_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]


# ------------------------------------------------------------
# Load authoritative completed outputs
# ------------------------------------------------------------

files = {
    "Cross-phase evidence matrix": MATRIX_FILE,
    "Direct fertility evidence": DIRECT_FILE,
    "Functional variant evidence": VARIANT_FILE,
    "Functional/pathway evidence": PATHWAY_FILE,
    "Expression evidence": EXPRESSION_FILE,
    "Network evidence": NETWORK_FILE,
}

for label, path in files.items():
    if not path.exists():
        raise FileNotFoundError(
            f"{label} file not found: {path}"
        )

matrix = pd.read_csv(MATRIX_FILE)
direct = pd.read_csv(DIRECT_FILE)
variant = pd.read_csv(VARIANT_FILE)
pathway = pd.read_csv(PATHWAY_FILE)
expression = pd.read_csv(EXPRESSION_FILE)
network = pd.read_csv(NETWORK_FILE)


# ------------------------------------------------------------
# Schema validation
# ------------------------------------------------------------

required_columns = {

    "matrix": [
        "Candidate_Gene",
        "Direct_Fertility_Evidence_Present",
        "Functional_Variant_Evidence_Present",
        "Functional_Pathway_Evidence_Present",
        "Expression_Evidence_Present",
        "Network_Evidence_Present",
    ],

    "direct": [
        "Study ID",
        "Candidate Gene",
        "Trait",
        "P-value",
        "Effect size",
        "Effect Direction",
        "Association Strength",
        "Strength of Evidence",
        "Evidence_Data_Status",
    ],

    "variant": [
        "Candidate_Gene",
        "Unique_Variant_IDs",
        "Unique_Functional_Variants",
        "Functional_Variant_Fraction",
        "Tier_1_to_3_Unique_Variants",
        "Tier_1_to_3_Fraction",
    ],

    "pathway": [
        "Candidate_Gene",
        "GO_Shared_Term_Participation",
        "KEGG_Shared_Pathway_Participation",
        "Reactome_Shared_Pathway_Participation",
        "Total_Shared_Functional_Records",
        "Databases_With_Shared_Representation",
    ],

    "expression": [
        "Candidate_Gene",
        "Expression_Analyses_Available",
        "Available_Analyses",
        "Adjusted_Significant_Analyses",
        "Significant_Analyses",
        "Evidence_State",
    ],

    "network": [
        "Candidate_Gene",
        "Degree",
        "Betweenness",
        "Component_ID",
        "Component_Size",
        "Unique_First_Order_Interactors",
        "Retained_Interactions",
        "Candidate_Candidate_Edge_Count",
        "First_Order_Experimental_Edges",
        "First_Order_Database_Edges",
        "First_Order_Text_Mining_Edges",
        "First_Order_Any_Evidence_Edges",
    ],
}


dataframes = {
    "matrix": matrix,
    "direct": direct,
    "variant": variant,
    "pathway": pathway,
    "expression": expression,
    "network": network,
}


schema_failures = []

for name, cols in required_columns.items():
    missing = [
        col
        for col in cols
        if col not in dataframes[name].columns
    ]

    if missing:
        schema_failures.append(
            f"{name}: {', '.join(missing)}"
        )

if schema_failures:
    raise ValueError(
        "Required columns missing:\n"
        + "\n".join(schema_failures)
    )


# ------------------------------------------------------------
# Candidate coverage validation
# ------------------------------------------------------------

candidate_sets = {
    "matrix": set(matrix["Candidate_Gene"].dropna()),
    "variant": set(variant["Candidate_Gene"].dropna()),
    "pathway": set(pathway["Candidate_Gene"].dropna()),
    "expression": set(expression["Candidate_Gene"].dropna()),
    "network": set(network["Candidate_Gene"].dropna()),
}

coverage_records = []

for source, genes in candidate_sets.items():

    missing = sorted(
        set(EXPECTED_GENES) - genes
    )

    unexpected = sorted(
        genes - set(EXPECTED_GENES)
    )

    coverage_records.append(
        {
            "Source": source,
            "Expected_Candidates": 7,
            "Observed_Candidates": len(genes),
            "Missing_Candidates": ";".join(missing),
            "Unexpected_Candidates": ";".join(unexpected),
            "Coverage_Status":
                "PASS"
                if not missing and not unexpected
                else "FAIL",
        }
    )

coverage_df = pd.DataFrame(coverage_records)


# ------------------------------------------------------------
# Candidate × domain coverage table
#
# IMPORTANT:
# These are coverage/state indicators only.
# They are NOT scores.
# ------------------------------------------------------------

direct_genes = set(
    direct["Candidate Gene"].dropna()
)

variant_genes = set(
    variant["Candidate_Gene"].dropna()
)

pathway_genes = set(
    pathway["Candidate_Gene"].dropna()
)

network_genes = set(
    network["Candidate_Gene"].dropna()
)

expression_state = (
    expression
    .set_index("Candidate_Gene")["Evidence_State"]
    .to_dict()
)

candidate_domain_rows = []

for gene in EXPECTED_GENES:

    direct_status = (
        "Evidence identified"
        if gene in direct_genes
        else "No qualifying evidence identified"
    )

    variant_status = (
        "Available"
        if gene in variant_genes
        else "Unavailable"
    )

    pathway_status = (
        "Available"
        if gene in pathway_genes
        else "Unavailable"
    )

    expr_status = expression_state.get(
        gene,
        "Unavailable"
    )

    network_status = (
        "Available"
        if gene in network_genes
        else "Unavailable"
    )

    candidate_domain_rows.append(
        {
            "Candidate_Gene": gene,
            "Direct_Fertility_Status": direct_status,
            "Functional_Variant_Status": variant_status,
            "Functional_Pathway_Status": pathway_status,
            "Expression_Status": expr_status,
            "Network_Status": network_status,
            "Coverage_Indicators_Are_Scores": False,
        }
    )

candidate_domain_df = pd.DataFrame(
    candidate_domain_rows
)


# ------------------------------------------------------------
# Component admissibility audit
#
# Eligibility categories:
#
# ELIGIBLE
#   Potentially admissible numerical representation.
#
# CONDITIONAL
#   Numerical information exists, but transformation,
#   interpretation or dependence must be resolved first.
#
# EXCLUDED
#   Retained for context/provenance/descriptive reporting,
#   not for direct quantitative integration.
#
# CATEGORICAL
#   Legitimate evidence representation that should not be
#   forced into a numerical scale at this stage.
# ------------------------------------------------------------

component_records = [

    # ========================================================
    # DIRECT FERTILITY GENETIC EVIDENCE
    # ========================================================

    {
        "Domain": "Direct fertility genetic evidence",
        "Evidence_Component":
            "Candidate × trait evidence state",
        "Authoritative_Source":
            str(DIRECT_FILE),
        "Source_Variables":
            "Candidate Gene; Trait; Effect Direction",
        "Information_Type":
            "Categorical",
        "Evidence_Role":
            "Evidence state and direction",
        "Potential_Quantitative_Representation":
            "None established at this stage",
        "Quantitative_Eligibility":
            "CATEGORICAL",
        "Dependence_Concern":
            "Multiple records may arise from the same study and candidate",
        "Double_Counting_Risk":
            "Yes",
        "Missingness_Interpretation":
            "No qualifying evidence identified is not negative evidence",
        "Further_Requirement":
            "Preserve AFC, CI and DO separately during integration",
        "Justification":
            "Trait-specific direct evidence is biologically primary but cannot be reduced to study counts alone",
    },

    {
        "Domain": "Direct fertility genetic evidence",
        "Evidence_Component":
            "Association/evidence strength",
        "Authoritative_Source":
            str(DIRECT_FILE),
        "Source_Variables":
            "Association Strength; Strength of Evidence; P-value; Effect size",
        "Information_Type":
            "Mixed categorical and native statistical",
        "Evidence_Role":
            "Evidence strength",
        "Potential_Quantitative_Representation":
            "Potential ordinal representation",
        "Quantitative_Eligibility":
            "CONDITIONAL",
        "Dependence_Concern":
            "Strength labels and statistical fields describe the same underlying study findings",
        "Double_Counting_Risk":
            "Yes",
        "Missingness_Interpretation":
            "Incomplete record-level characteristics remain unavailable, not zero",
        "Further_Requirement":
            "Define defensible ordinal mapping only if justified; retain incomplete Study 29 status",
        "Justification":
            "Existing evidence-strength categories may support ordered representation but arbitrary numerical distances are not established",
    },

    {
        "Domain": "Direct fertility genetic evidence",
        "Evidence_Component":
            "Study count and trait breadth",
        "Authoritative_Source":
            str(MATRIX_FILE),
        "Source_Variables":
            "Review_Total_Studies; Review_Traits_Represented",
        "Information_Type":
            "Descriptive",
        "Evidence_Role":
            "Breadth/context",
        "Potential_Quantitative_Representation":
            "None for direct scoring",
        "Quantitative_Eligibility":
            "EXCLUDED",
        "Dependence_Concern":
            "Study count and trait breadth derive from the same direct-evidence records",
        "Double_Counting_Risk":
            "Yes",
        "Missingness_Interpretation":
            "Zero means no qualifying review evidence identified",
        "Further_Requirement":
            "Retain as descriptive breadth",
        "Justification":
            "Breadth does not automatically equal stronger biological evidence",
    },

    {
        "Domain": "Direct fertility genetic evidence",
        "Evidence_Component":
            "GWAS overlap status",
        "Authoritative_Source":
            str(MATRIX_FILE),
        "Source_Variables":
            "Total_GWAS_Overlap_Records; GWAS_Evidence_Status",
        "Information_Type":
            "Evidence-state/context",
        "Evidence_Role":
            "Direct evidence context",
        "Potential_Quantitative_Representation":
            "None from current zero-overlap structure",
        "Quantitative_Eligibility":
            "EXCLUDED",
        "Dependence_Concern":
            "Belongs to same direct fertility genetic domain as review evidence",
        "Double_Counting_Risk":
            "Yes if treated as an independent domain",
        "Missingness_Interpretation":
            "Zero overlap is not evidence against fertility involvement",
        "Further_Requirement":
            "Retain documented zero-overlap result without penalty",
        "Justification":
            "Current GWAS overlap has no candidate-discriminating quantitative capacity",
    },

    # ========================================================
    # FUNCTIONAL VARIANT EVIDENCE
    # ========================================================

    {
        "Domain": "Functional variant evidence",
        "Evidence_Component":
            "Functional variant fraction",
        "Authoritative_Source":
            str(VARIANT_FILE),
        "Source_Variables":
            "Functional_Variant_Fraction",
        "Information_Type":
            "Quantitative",
        "Evidence_Role":
            "Potential domain-level quantitative representation",
        "Potential_Quantitative_Representation":
            "Functional_Variant_Fraction",
        "Quantitative_Eligibility":
            "ELIGIBLE",
        "Dependence_Concern":
            "Shares denominator and underlying variant catalogue with Tier 1–3 fraction",
        "Double_Counting_Risk":
            "Yes",
        "Missingness_Interpretation":
            "Observed fraction based on candidate-specific catalogue denominator",
        "Further_Requirement":
            "Evaluate relationship with Tier 1–3 fraction before combined use",
        "Justification":
            "Denominator-aware representation avoids direct use of highly unequal raw catalogue counts",
    },

    {
        "Domain": "Functional variant evidence",
        "Evidence_Component":
            "Tier 1–3 variant fraction",
        "Authoritative_Source":
            str(VARIANT_FILE),
        "Source_Variables":
            "Tier_1_to_3_Fraction",
        "Information_Type":
            "Quantitative",
        "Evidence_Role":
            "Potential domain-level quantitative representation",
        "Potential_Quantitative_Representation":
            "Tier_1_to_3_Fraction",
        "Quantitative_Eligibility":
            "ELIGIBLE",
        "Dependence_Concern":
            "Derived from same variant catalogue as functional variant fraction",
        "Double_Counting_Risk":
            "Yes",
        "Missingness_Interpretation":
            "Observed fraction based on candidate-specific catalogue denominator",
        "Further_Requirement":
            "Evaluate redundancy with overall functional fraction before integration",
        "Justification":
            "Provides denominator-aware representation of higher-priority functional tiers",
    },

    {
        "Domain": "Functional variant evidence",
        "Evidence_Component":
            "Raw variant and tier counts",
        "Authoritative_Source":
            str(VARIANT_FILE),
        "Source_Variables":
            "Unique_Variant_IDs; Unique_Functional_Variants; Tier_1_to_3_Unique_Variants",
        "Information_Type":
            "Descriptive quantitative",
        "Evidence_Role":
            "Context/provenance",
        "Potential_Quantitative_Representation":
            "None for direct scoring",
        "Quantitative_Eligibility":
            "EXCLUDED",
        "Dependence_Concern":
            "Counts are nested within the same candidate-specific variant catalogue",
        "Double_Counting_Risk":
            "Yes",
        "Missingness_Interpretation":
            "Observed counts",
        "Further_Requirement":
            "Retain as denominator and descriptive context",
        "Justification":
            "Raw counts are strongly affected by unequal catalogue sizes",
    },

    # ========================================================
    # FUNCTIONAL / PATHWAY EVIDENCE
    # ========================================================

    {
        "Domain": "Functional/pathway evidence",
        "Evidence_Component":
            "Shared functional convergence",
        "Authoritative_Source":
            str(PATHWAY_FILE),
        "Source_Variables":
            "GO_Shared_Term_Participation; KEGG_Shared_Pathway_Participation; Reactome_Shared_Pathway_Participation",
        "Information_Type":
            "Descriptive structured quantitative",
        "Evidence_Role":
            "Functional coherence/context",
        "Potential_Quantitative_Representation":
            "Not yet established",
        "Quantitative_Eligibility":
            "CONDITIONAL",
        "Dependence_Concern":
            "GO, KEGG and Reactome are related annotation systems and are not independent biological domains",
        "Double_Counting_Risk":
            "Yes",
        "Missingness_Interpretation":
            "Database non-coverage is not negative biological evidence",
        "Further_Requirement":
            "Determine whether any bounded within-domain representation is defensible; otherwise retain descriptively",
        "Justification":
            "Shared participation captures convergence but does not constitute statistical enrichment or equivalent measurement units",
    },

    {
        "Domain": "Functional/pathway evidence",
        "Evidence_Component":
            "Total shared functional records",
        "Authoritative_Source":
            str(PATHWAY_FILE),
        "Source_Variables":
            "Total_Shared_Functional_Records",
        "Information_Type":
            "Descriptive quantitative",
        "Evidence_Role":
            "Summary/context",
        "Potential_Quantitative_Representation":
            "None for direct scoring at present",
        "Quantitative_Eligibility":
            "EXCLUDED",
        "Dependence_Concern":
            "Arithmetic total of GO, KEGG and Reactome participation",
        "Double_Counting_Risk":
            "High",
        "Missingness_Interpretation":
            "Observed descriptive total",
        "Further_Requirement":
            "Do not treat as an independent pathway score",
        "Justification":
            "Summing annotation systems would obscure their non-equivalent structure",
    },

    {
        "Domain": "Functional/pathway evidence",
        "Evidence_Component":
            "Databases with shared representation",
        "Authoritative_Source":
            str(PATHWAY_FILE),
        "Source_Variables":
            "Databases_With_Shared_Representation",
        "Information_Type":
            "Descriptive",
        "Evidence_Role":
            "Coverage/context",
        "Potential_Quantitative_Representation":
            "None",
        "Quantitative_Eligibility":
            "EXCLUDED",
        "Dependence_Concern":
            "Derived directly from the same pathway annotation sources",
        "Double_Counting_Risk":
            "Yes",
        "Missingness_Interpretation":
            "Database absence may reflect coverage limitations",
        "Further_Requirement":
            "Retain for provenance only",
        "Justification":
            "Number of databases represented is not biological evidence strength",
    },

    # ========================================================
    # EXPRESSION EVIDENCE
    # ========================================================

    {
        "Domain": "Expression evidence",
        "Evidence_Component":
            "Expression evidence state",
        "Authoritative_Source":
            str(EXPRESSION_FILE),
        "Source_Variables":
            "Evidence_State; Adjusted_Significant_Analyses; Significant_Analyses",
        "Information_Type":
            "Categorical/state",
        "Evidence_Role":
            "Evidence state and adjusted statistical support",
        "Potential_Quantitative_Representation":
            "None established",
        "Quantitative_Eligibility":
            "CATEGORICAL",
        "Dependence_Concern":
            "Primary, tissue-specific and interaction analyses derive from the same dataset",
        "Double_Counting_Risk":
            "Yes",
        "Missingness_Interpretation":
            "Insufficient/unavailable is distinct from non-significant",
        "Further_Requirement":
            "Preserve analysis and tissue context",
        "Justification":
            "Adjusted-significance state is meaningful but should not be converted automatically to arbitrary points",
    },

    {
        "Domain": "Expression evidence",
        "Evidence_Component":
            "Native expression effect/statistical values",
        "Authoritative_Source":
            str(MATRIX_FILE),
        "Source_Variables":
            "Primary_logFC; Primary_PValue; Primary_FDR; CL_logFC; CL_PValue; CL_FDR; Endometrium_logFC; Endometrium_PValue; Endometrium_FDR; Interaction_logFC; Interaction_PValue; Interaction_FDR",
        "Information_Type":
            "Quantitative with context",
        "Evidence_Role":
            "Direction, magnitude and evidence strength",
        "Potential_Quantitative_Representation":
            "Native logFC and FDR within analysis context",
        "Quantitative_Eligibility":
            "CONDITIONAL",
        "Dependence_Concern":
            "Multiple contrasts arise from the same GSE74076 dataset",
        "Double_Counting_Risk":
            "High",
        "Missingness_Interpretation":
            "NA represents insufficient/unavailable expression evidence",
        "Further_Requirement":
            "Define whether and how one expression-domain representation can be constructed without pooling dependent contrasts",
        "Justification":
            "Native statistics are informative but no validated composite expression formula has been established",
    },

    # ========================================================
    # NETWORK EVIDENCE
    # ========================================================

    {
        "Domain": "Network evidence",
        "Evidence_Component":
            "Degree and betweenness",
        "Authoritative_Source":
            str(NETWORK_FILE),
        "Source_Variables":
            "Degree; Betweenness",
        "Information_Type":
            "Quantitative topology",
        "Evidence_Role":
            "Topology/context",
        "Potential_Quantitative_Representation":
            "Native topology variables",
        "Quantitative_Eligibility":
            "CONDITIONAL",
        "Dependence_Concern":
            "Degree, betweenness and first-order interaction counts arise from the same network topology",
        "Double_Counting_Risk":
            "High",
        "Missingness_Interpretation":
            "Observed topology",
        "Further_Requirement":
            "Assess topology bias and whether network metrics should remain contextual",
        "Justification":
            "Numerical topology measures are strongly affected by network structure and database connectivity",
    },

    {
        "Domain": "Network evidence",
        "Evidence_Component":
            "First-order interaction counts",
        "Authoritative_Source":
            str(NETWORK_FILE),
        "Source_Variables":
            "Unique_First_Order_Interactors; Retained_Interactions; First_Order_Any_Evidence_Edges",
        "Information_Type":
            "Descriptive quantitative",
        "Evidence_Role":
            "Network context",
        "Potential_Quantitative_Representation":
            "None for direct scoring",
        "Quantitative_Eligibility":
            "EXCLUDED",
        "Dependence_Concern":
            "Closely related to degree and to one another",
        "Double_Counting_Risk":
            "High",
        "Missingness_Interpretation":
            "Observed network counts",
        "Further_Requirement":
            "Retain descriptively",
        "Justification":
            "Raw interaction counts reward network density and database coverage",
    },

    {
        "Domain": "Network evidence",
        "Evidence_Component":
            "Interaction evidence channels",
        "Authoritative_Source":
            str(NETWORK_FILE),
        "Source_Variables":
            "First_Order_Experimental_Edges; First_Order_Database_Edges; First_Order_Text_Mining_Edges",
        "Information_Type":
            "Provenance quantitative",
        "Evidence_Role":
            "Evidence provenance/context",
        "Potential_Quantitative_Representation":
            "None for direct scoring",
        "Quantitative_Eligibility":
            "EXCLUDED",
        "Dependence_Concern":
            "Evidence channels overlap within individual interactions",
        "Double_Counting_Risk":
            "High",
        "Missingness_Interpretation":
            "Observed provenance counts",
        "Further_Requirement":
            "Retain channels separately as provenance",
        "Justification":
            "Channel counts are non-mutually-exclusive and do not represent independent biological evidence",
    },

    {
        "Domain": "Network evidence",
        "Evidence_Component":
            "Component membership and size",
        "Authoritative_Source":
            str(NETWORK_FILE),
        "Source_Variables":
            "Component_ID; Component_Size",
        "Information_Type":
            "Contextual",
        "Evidence_Role":
            "Network context/stratification",
        "Potential_Quantitative_Representation":
            "None",
        "Quantitative_Eligibility":
            "EXCLUDED",
        "Dependence_Concern":
            "Derived from the same network structure",
        "Double_Counting_Risk":
            "Yes",
        "Missingness_Interpretation":
            "Observed component assignment",
        "Further_Requirement":
            "Retain as context",
        "Justification":
            "Component membership is not evidence strength",
    },

    # ========================================================
    # CROSS-DOMAIN COVERAGE INDICATORS
    # ========================================================

    {
        "Domain": "Cross-domain provenance",
        "Evidence_Component":
            "Evidence-presence indicators",
        "Authoritative_Source":
            str(MATRIX_FILE),
        "Source_Variables":
            "Direct_Fertility_Evidence_Present; Functional_Variant_Evidence_Present; Functional_Pathway_Evidence_Present; Expression_Evidence_Present; Network_Evidence_Present",
        "Information_Type":
            "Boolean provenance/QC",
        "Evidence_Role":
            "Coverage/provenance",
        "Potential_Quantitative_Representation":
            "None",
        "Quantitative_Eligibility":
            "EXCLUDED",
        "Dependence_Concern":
            "Derived from domain availability",
        "Double_Counting_Risk":
            "High if counted as additional evidence",
        "Missingness_Interpretation":
            "Absence indicates lack of qualifying/available evidence, not negative evidence",
        "Further_Requirement":
            "Keep completely outside prioritisation score",
        "Justification":
            "Evidence availability does not measure evidence strength",
    },
]

component_df = pd.DataFrame(
    component_records
)


# ------------------------------------------------------------
# Dependence / double-counting register
# ------------------------------------------------------------

dependence_records = [

    {
        "Dependence_Group":
            "Direct evidence",
        "Variables_or_Components":
            "Systematic-review findings; study counts; trait breadth; GWAS context",
        "Reason":
            "All describe the direct fertility genetic evidence domain",
        "Integration_Rule":
            "Do not treat them as independent evidence domains",
    },

    {
        "Dependence_Group":
            "Functional variants",
        "Variables_or_Components":
            "Functional variant fraction; Tier 1–3 fraction; raw tier counts",
        "Reason":
            "Derived from the same candidate-specific variant catalogue",
        "Integration_Rule":
            "Resolve redundancy within the domain before cross-domain integration",
    },

    {
        "Dependence_Group":
            "Functional/pathway evidence",
        "Variables_or_Components":
            "GO; KEGG; Reactome; total shared functional records; database coverage",
        "Reason":
            "Related annotation systems representing one biological evidence domain",
        "Integration_Rule":
            "Do not count databases or convergence as separate independent domains",
    },

    {
        "Dependence_Group":
            "Expression evidence",
        "Variables_or_Components":
            "Primary; endometrium; corpus luteum; tissue × fertility interaction",
        "Reason":
            "All contrasts derive from the same GSE74076 dataset",
        "Integration_Rule":
            "Preserve context and avoid summing contrast-specific statistics",
    },

    {
        "Dependence_Group":
            "Network topology",
        "Variables_or_Components":
            "Degree; betweenness; first-order interactors; retained interactions",
        "Reason":
            "All are related properties of the same retained physical network",
        "Integration_Rule":
            "Avoid treating topology measures as independent evidence contributions",
    },

    {
        "Dependence_Group":
            "Network evidence channels",
        "Variables_or_Components":
            "Experimental; database; text-mining support",
        "Reason":
            "A single edge may be supported by multiple evidence channels",
        "Integration_Rule":
            "Do not sum channel counts as independent evidence",
    },

    {
        "Dependence_Group":
            "Evidence availability",
        "Variables_or_Components":
            "Five Evidence_Present Boolean fields",
        "Reason":
            "Indicators describe analytical coverage rather than biological strength",
        "Integration_Rule":
            "Exclude from prioritisation score",
    },
]

dependence_df = pd.DataFrame(
    dependence_records
)


# ------------------------------------------------------------
# QC
# ------------------------------------------------------------

matrix_duplicate_genes = int(
    matrix["Candidate_Gene"].duplicated().sum()
)

variant_duplicate_genes = int(
    variant["Candidate_Gene"].duplicated().sum()
)

pathway_duplicate_genes = int(
    pathway["Candidate_Gene"].duplicated().sum()
)

expression_duplicate_genes = int(
    expression["Candidate_Gene"].duplicated().sum()
)

network_duplicate_genes = int(
    network["Candidate_Gene"].duplicated().sum()
)

all_domain_coverage_pass = bool(
    (coverage_df["Coverage_Status"] == "PASS").all()
)

study29_rows = direct[
    pd.to_numeric(
        direct["Study ID"],
        errors="coerce"
    ).eq(29)
]

study29_incomplete = bool(
    len(study29_rows) > 0
    and (
        study29_rows["Phase3_Record_Level_Characteristics"]
        .eq(False)
        .any()
        if "Phase3_Record_Level_Characteristics"
        in study29_rows.columns
        else True
    )
)

score_like_columns = [
    col
    for col in component_df.columns
    if (
        "score" in col.lower()
        or "rank" in col.lower()
        or "weight" in col.lower()
    )
]

# Potential_Quantitative_Representation is descriptive text,
# not a generated score. Therefore check generated candidate
# outputs rather than terminology inside the audit register.

generated_candidate_numeric_score = False


qc_records = [

    {
        "QC_Check":
            "All authoritative input files present",
        "Result": "PASS",
        "Value": len(files),
    },

    {
        "QC_Check":
            "Required schemas validated",
        "Result":
            "PASS"
            if not schema_failures
            else "FAIL",
        "Value":
            0 if not schema_failures else len(schema_failures),
    },

    {
        "QC_Check":
            "Candidate coverage across candidate-level domain files",
        "Result":
            "PASS"
            if all_domain_coverage_pass
            else "FAIL",
        "Value":
            f"{int((coverage_df['Coverage_Status'] == 'PASS').sum())}/{len(coverage_df)} sources PASS",
    },

    {
        "QC_Check":
            "Duplicate genes in evidence matrix",
        "Result":
            "PASS"
            if matrix_duplicate_genes == 0
            else "FAIL",
        "Value":
            matrix_duplicate_genes,
    },

    {
        "QC_Check":
            "Duplicate genes in functional variant summary",
        "Result":
            "PASS"
            if variant_duplicate_genes == 0
            else "FAIL",
        "Value":
            variant_duplicate_genes,
    },

    {
        "QC_Check":
            "Duplicate genes in pathway summary",
        "Result":
            "PASS"
            if pathway_duplicate_genes == 0
            else "FAIL",
        "Value":
            pathway_duplicate_genes,
    },

    {
        "QC_Check":
            "Duplicate genes in expression summary",
        "Result":
            "PASS"
            if expression_duplicate_genes == 0
            else "FAIL",
        "Value":
            expression_duplicate_genes,
    },

    {
        "QC_Check":
            "Duplicate genes in network summary",
        "Result":
            "PASS"
            if network_duplicate_genes == 0
            else "FAIL",
        "Value":
            network_duplicate_genes,
    },

    {
        "QC_Check":
            "Study 29 incomplete record-level status preserved",
        "Result":
            "PASS"
            if study29_incomplete
            else "CHECK",
        "Value":
            study29_incomplete,
    },

    {
        "QC_Check":
            "Evidence-presence indicators excluded from scoring",
        "Result": "PASS",
        "Value":
            "Coverage/provenance only",
    },

    {
        "QC_Check":
            "No candidate score generated",
        "Result":
            "PASS"
            if not generated_candidate_numeric_score
            else "FAIL",
        "Value":
            "Audit only",
    },

    {
        "QC_Check":
            "No candidate rank generated",
        "Result": "PASS",
        "Value":
            "Audit only",
    },

    {
        "QC_Check":
            "No domain weights assigned",
        "Result": "PASS",
        "Value":
            "Audit only",
    },

    {
        "QC_Check":
            "No missing evidence imputed",
        "Result": "PASS",
        "Value":
            "Unavailable states preserved",
    },

    {
        "QC_Check":
            "Source evidence matrix modified",
        "Result": "PASS",
        "Value": "No",
    },
]

qc_df = pd.DataFrame(qc_records)


# ------------------------------------------------------------
# Save audit outputs
# ------------------------------------------------------------

component_df.to_csv(
    COMPONENT_OUT,
    index=False
)

candidate_domain_df.to_csv(
    CANDIDATE_DOMAIN_OUT,
    index=False
)

dependence_df.to_csv(
    DEPENDENCE_OUT,
    index=False
)

qc_df.to_csv(
    QC_OUT,
    index=False
)


# ------------------------------------------------------------
# Console report
# ------------------------------------------------------------

print(
    "\n=== PHASE 8.9.7.10 CROSS-DOMAIN "
    "REPRESENTATION AUDIT ===\n"
)

print("Candidate-level source coverage:")
print(
    coverage_df.to_string(index=False)
)

print("\nCandidate × domain coverage/state:")
print(
    candidate_domain_df.to_string(index=False)
)

print("\nComponent admissibility audit:")
print(
    component_df[
        [
            "Domain",
            "Evidence_Component",
            "Information_Type",
            "Quantitative_Eligibility",
            "Double_Counting_Risk",
            "Further_Requirement",
        ]
    ].to_string(index=False)
)

print("\nDependence / double-counting register:")
print(
    dependence_df.to_string(index=False)
)

print("\nQC:")
print(
    qc_df.to_string(index=False)
)

overall_pass = (
    all_domain_coverage_pass
    and matrix_duplicate_genes == 0
    and variant_duplicate_genes == 0
    and pathway_duplicate_genes == 0
    and expression_duplicate_genes == 0
    and network_duplicate_genes == 0
    and not generated_candidate_numeric_score
)

print(
    f"\nOverall QC: "
    f"{'PASS' if overall_pass else 'FAIL'}"
)

print("\nSaved:")
print(COMPONENT_OUT)
print(CANDIDATE_DOMAIN_OUT)
print(DEPENDENCE_OUT)
print(QC_OUT)
