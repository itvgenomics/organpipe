"""How the values of the config file are read. Shared by check_config.py and create_snakemake_config.py."""

import math


def as_text(value):
    """Return a config value as text, with every kind of blank value as "".

    A blank field can arrive as None (`field:` in YAML), "" (`field: ""`, as written by the
    config generator), NaN (an empty CSV cell) or only spaces. YAML reads unquoted Yes/No
    as booleans, so they are turned back into "Yes" and "No".
    """
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return ""
    if isinstance(value, bool):
        return "Yes" if value else "No"
    text = str(value)
    return text if text.strip() else ""


def read_layout(config):
    """Layout of the short reads: "paired" (_R1/_R2 files) or "single" (one file of single-end or merged reads).

    The field is optional, so the configs written before it existed keep their paired reads.
    """
    return as_text(config.get("read_layout")).strip().lower() or "paired"


# Fields that choose the annotation tools of chloroplasts, used when `annotation` is "yes", and their
# value when blank. The fields are optional. run_cpgavas2 and run_chloe are "yes" when blank, so the
# configs written before they existed keep both tools; Plasnotator came later, and is "no" when blank,
# so those configs do not start downloading its references.
CHLORO_ANNOTATOR_DEFAULTS = {"run_plasnotator": "no", "run_cpgavas2": "yes", "run_chloe": "yes"}
CHLORO_ANNOTATOR_FIELDS = list(CHLORO_ANNOTATOR_DEFAULTS)
# The tools, in the order in which they are chosen for the plots and the nhmmer search: the first that runs
CHLORO_ANNOTATORS = [field[len("run_"):] for field in CHLORO_ANNOTATOR_FIELDS]


def chloro_annotator(config, field):
    """Whether a chloroplast annotation tool runs (run_plasnotator, run_cpgavas2 or run_chloe): "yes", "no"
    or another value to report."""
    return as_text(config.get(field)).strip().lower() or CHLORO_ANNOTATOR_DEFAULTS[field]


# Sets of reference plastomes that come with Plasnotator, downloaded by OrganPipe with plasnotator-references.
# The first one is used when plasnotator_references is blank.
PLASNOTATOR_REFERENCE_SETS = ["plasnotator", "refseq_land_plants"]


def plasnotator_references(config):
    """Reference plastomes of Plasnotator: the name of a set of PLASNOTATOR_REFERENCE_SETS, in lowercase,
    or the path of a directory of GenBank files as written in the config."""
    value = as_text(config.get("plasnotator_references")).strip()
    if not value:
        return PLASNOTATOR_REFERENCE_SETS[0]
    return value.lower() if value.lower() in PLASNOTATOR_REFERENCE_SETS else value
