##########################################################################
##################### WORKFLOW VARIABLES AND CODE ########################
##########################################################################

from snakemake.exceptions import WorkflowError
from snakemake.utils import min_version
from snakemake.utils import validate
from pathlib import Path
from collections import Counter, defaultdict
from operator import itemgetter
from functools import partial
import yaml
import json
import sys
import os
import re
import numpy as np
import pandas as pd
import polars as pl
from more_itertools import last, one
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio import Entrez

SRC = Path(workflow.basedir).parent / "src"
sys.path.append(SRC.as_posix())

from multi_seq_probes import group_probes, NoGrouping

ENVS = Path(workflow.basedir) / "envs"
SCHEMAS_DIR = Path(workflow.basedir) / "schemas"

# Read inputs
probes_path = Path(lookup("args/probes", within=config))
outdir = Path(lookup("args/output", within=config))
path_samples = Path(lookup("args/input", within=config))
probe_pattern = lookup("args/probe_pattern", within=config)
multi_probes = lookup("args/multi_probes", within=config)
max_threads = lookup("args/threads", within=config)
interseeds_use = lookup("args/interseeds", within=config)
reasm = lookup("args/reasm", within=config)
use_ploidy = lookup("args/use_ploidy", within=config)

blosum62 = Path(workflow.source_path(lookup("blosum62", within=config)))

# Check reference chloroplasts use for Filtering step
cp_refs_map = Path(workflow.source_path(lookup("cp_refs_map", within=config)))
use_ref_cps = lookup("args/use_ref_cps", within=config)
ref_cps = lookup("args/ref_cps", within=config)

if use_ref_cps:
    kp2seqid = pl.read_csv(cp_refs_map, glob=False)
    kps = set(ref_cps.split(","))
    if len(extra := (set(kps) - set(kp2seqid["1kp"]))) > 0:
        raise ValueError(
            f"""Error: cps_seqids db does not contain: {extra}. Make sure to use only valid entries(1kp).
                Use --no-ref-cps if you do not want to download any cp for filtering"""
        )
    seqids = kp2seqid.filter(pl.col("1kp").is_in(kps))["seqid"].to_list()

# Regex Patterns
SEED_PAT = lookup("regex_patterns/seed_pat", within=config)
SAUTE_PRE_FIX_PAT = lookup("regex_patterns/saute_pre_fix_pat", within=config)
SAUTE_POST_FIX_PAT = lookup("regex_patterns/saute_post_fix_pat", within=config)
COMP_FINAL_PAT = lookup("regex_patterns/comp_final_pat", within=config)
TARGET_COLLAPSE_PAT = lookup("regex_patterns/saute_target_pat", within=config)

## Read Workflow parameters:
pipeline = lookup("pipeline", within=config)
scf_ext = lookup("scaffolds_extension", within=pipeline)
seeds_filt_params = lookup("homolog_filtering/seeds", within=pipeline)
homologs_filt_params = lookup("homolog_filtering/homologs", within=pipeline)
reg_sep = lookup("region_separation", within=pipeline)

# Validate probes
probes = SeqIO.to_dict(SeqIO.parse(probes_path, "fasta"))
probes_list = list(probes.keys())
PROBES = pd.DataFrame({"probe_name": probes_list})
validate(PROBES, schema=(SCHEMAS_DIR / "probes.yaml").resolve())

# Validate Sample table
with open(SCHEMAS_DIR / "sample_table.yaml") as file:
    sample_schema = yaml.safe_load(file)

# Build dtypes from the sample schema
dtype_map = {"string": str, "integer": "Int64", "number": float}
dtypes = {
    col: dtype_map.get(spec.get("type", "string"), str)
    for col, spec in sample_schema["properties"].items()
}
sample_table = pd.read_csv(path_samples, sep="\t", dtype=dtypes)
validate(sample_table, schema=(SCHEMAS_DIR / "sample_table.yaml").resolve())


# Make paths absolute if they are not already, using the base of the sample table
def adjust_rel_path(path: str, base: Path) -> Path:
    """If path is not an absolute, make it absolute using base"""
    return Path(path) if Path(path).is_absolute() else base / path


sample_table["path_forward"] = sample_table["path_forward"].apply(
    partial(adjust_rel_path, base=path_samples.parent)
)
sample_table["path_reverse"] = sample_table["path_reverse"].apply(
    partial(adjust_rel_path, base=path_samples.parent)
)

has_ploidy = sample_table.eval("ploidy > 0").any()
if use_ploidy and not has_ploidy:
    raise WorkflowError(
        "Ploidy information is expected but no useful ploidy information was found in the sample table."
    )
elif not use_ploidy and has_ploidy:
    sample_table["ploidy"] = 0

sample_list = sample_table["sample"].to_list()

# Compute number of homologs expected according to ploidy information
copies_per_ploidy = lookup("saute/expected_homologs_per_ploidy", within=pipeline)
homologs = np.where(
    sample_table["ploidy"] % 2 == 0,
    sample_table["ploidy"] * copies_per_ploidy / 2,
    (sample_table["ploidy"] + 1) * copies_per_ploidy / 2,
).astype(int)
homologs[homologs == 0] = lookup("saute/max_variants", within=pipeline)
sample_table["homologs"] = homologs

# Check grouping of the probe set
# Multi-seq probe set
if multi_probes:
    try:
        probe_hier = {
            probe: [rec.id for rec in recs]
            for probe, recs in group_probes(
                list(probes.values()), probe_pattern
            ).items()
        }
        probes_list = list(probe_hier.keys())
    except NoGrouping as e:
        e.add_note(
            "Either this is a single-probe set or the pattern is not appropiate for multi-probe"
        )
        raise
else:
    pat = re.compile(probe_pattern)
    try:
        probes_list = [pat.search(probe)[1] for probe in probes]
    except TypeError:
        names = [probe.id for probe in probes if not pat.search(probe.id)]
        raise Exception(
            f"Error: pattern {probe_pattern} does not match all probes:\n{"\n".join(names)}"
        )


pathvars:
    rundir=outdir.as_posix(),
    workdir="<rundir>/workflow",
    logs="<rundir>/logs",


wildcard_constraints:
    sample=r"\w+",
    probe=r"\w+",
    cluster=r"\d+",
