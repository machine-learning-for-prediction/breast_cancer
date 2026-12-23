STAMP = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")

ROOT = Path(
    os.getenv("RUN", f"Breast_cancer_{STAMP}")
)
ROOT.mkdir(parents=True, exist_ok=False)

DATA = ROOT / "data"
OUT = ROOT / "results"
LOCAL = ROOT / "LOCAL"

for folder in (DATA, OUT, LOCAL):
    folder.mkdir()

SEED = 202603
BOOTSTRAPS = 200

USED = {}
SOURCES = []
AUDIT = []
DATA_INDEX = []

STUDIES = {
    "T": "brca_tcga_pan_can_atlas_2018",
    "M": "brca_metabric",
    "P": "brca_cptac_2020",
}

RNA_FILES = {
    "T": "data_mrna_seq_v2_rsem.txt",
    "M": "data_mrna_illumina_microarray.txt",
}

PROTEIN_FILE = (
    "data_protein_quantification_zscores_ref_all_samples.txt"
)
GTEX_FILE = (
    "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"
)
GENE_INFO_FILE = "Homo_sapiens.gene_info.gz"

CRITICAL_TISSUE_PATTERNS = [
    "heart", "brain", "liver", "kidney", "lung", "pancreas",
    "colon", "small intestine", "stomach", "nerve",
]

CONTROLS = ["ERBB2", "CCND1", "FGFR1", "MYC", "RPS6KB1"]
FOCUS = ["TAF2", "DSCC1", "MYC", "GRB7", "ERBB2", "UTP23", "TBCE"]

MISSING_STRINGS = {
    "", "NA", "N/A", "NAN", "NULL", "NONE", "---",
    "UNKNOWN", "NOT AVAILABLE", "[NOT AVAILABLE]",
    "NOT REPORTED", "NOT DETERMINED", "NOT CLASSIFIED",
}

METRIC_COLUMNS = [
    "n", "amp", "neutral", "freq", "rho", "p",
    "delta", "group_p", "median_difference",
]

ROBUSTNESS_COLUMNS = [
    "partial_rho", "adjusted_n", "partial_state",
    "tested_subtypes", "positive_fraction", "subtype_state",
    "subtype_rhos", "check",
]

SURVIVAL_COLUMNS = [
    "gene", "cohort", "penalty", "n", "events", "parameters",
    "state", "hr", "lo", "hi", "p", "q",
    "expression_PH_p", "error",
]

LOCAL_COLUMNS = [
    "gene", "comparator", "peers", "n", "discordant",
    "residual_CNA_fraction", "residual_rho",
    "state", "reason", "cohort",
]
