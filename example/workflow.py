import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_hmftools_purple import PurpleReference, purple

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
fit = gwf.task(
    purple(
        tumor="T", normal="N",
        amber={"b_allele_frequencies": "data/baf.tsv.gz", "tumor_segments": "data/baf.pcf",
               "quality_control": "data/amber.qc"},
        cobalt={"read_depth_ratios": "data/ratios.tsv.gz", "tumor_segments": "data/tumor.pcf",
                "normal_segments": "data/normal.pcf"},
        fasta="data/chr21.fa", fai="data/chr21.fa.fai", sequence_dict="data/chr21.dict",
        gc_profile="data/gc.cnp",
        reference=PurpleReference("data/ensembl_gene_data.csv", "data/ensembl_trans_exon_data.csv"),
        resources=profile["resources"],
        image=os.environ.get("PURPLE_SIF"),
    ),
    key="example",
)
