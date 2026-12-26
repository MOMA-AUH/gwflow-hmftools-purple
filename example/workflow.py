import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_hmftools_purple import PurpleReference, PurpleVariants, purple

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
        variants=PurpleVariants(
            somatic={"vcf": "data/somatic.vcf.gz", "tbi": "data/somatic.vcf.gz.tbi"},
            germline={"vcf": "data/germline.vcf.gz", "tbi": "data/germline.vcf.gz.tbi"},
            structural={f"{kind}_{key}": f"data/{kind}_sv.vcf.gz{suffix}"
                        for kind in ("somatic", "germline") for key, suffix in (("vcf", ""), ("tbi", ".tbi"))},
            driver_panel="data/drivers.tsv", somatic_hotspots="data/somatic.hotspots.vcf",
            germline_hotspots="data/germline.hotspots.vcf",
        ),
        resources=profile["resources"],
        image=os.environ.get("PURPLE_SIF"),
    ),
    key="example",
)
segments = fit.outputs["purple_segments"]
circos = fit.outputs["plot_circos"]
chromosome_arms = fit.outputs["chromosome_arm_copy_numbers"]
germline_events = fit.outputs["germline_amp_del"]
