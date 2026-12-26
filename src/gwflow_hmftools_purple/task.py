import json
import re
import shlex
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import PurpleReference, PurpleVariants
from .resources import job_budget


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


def _stage_variants(variants, tumor, staged, outputs):
    if not isinstance(variants, PurpleVariants):
        raise TypeError("variants must be PurpleVariants")
    outputs["chromosome_arm_copy_numbers"] = f"{tumor}.purple.chromosome_arm.tsv"
    outputs["purple_segments"] = f"{tumor}.purple.segment.tsv"
    outputs["germline_amp_del"] = f"{tumor}.purple.germline_amp_del.tsv"
    staged["drivers.tsv"] = variants.driver_panel
    for key, suffix in (
        ("circos", "circos"), ("input", "input"), ("copy_number", "copynumber"),
        ("minor_allele", "map"), ("purity_range", "purity.range"),
        ("clonality", "somatic.clonality"), ("rainfall", "somatic.rainfall"),
        ("variant_copy_number", "somatic"),
    ):
        outputs[f"plot_{key}"] = f"plot/{tumor}.{suffix}.png"
    flags = ["-driver_gene_panel", "drivers.tsv", "-circos", "/opt/conda/envs/runtime/bin/circos"]
    for mode in ("somatic", "germline"):
        hotspots = getattr(variants, mode + "_hotspots")
        path = mode + (".vcf.gz" if str(hotspots).endswith(".gz") else ".vcf")
        staged[path] = hotspots
        flags.extend([f"-{mode}_hotspots", path])
        outputs[mode + "_drivers"] = f"{tumor}.purple.driver.catalog.{mode}.tsv"
        for is_sv in (False, True):
            key = mode + ("_sv" if is_sv else "")
            calls = variants.structural if is_sv else getattr(variants, mode)
            prefix = mode + "_" if is_sv else ""
            suffix = {"somatic_sv": "sv", "germline_sv": "sv.germline"}.get(key, key)
            vcf = f"calls/{key}.vcf.gz"
            flags.extend([f"-{key}_vcf", vcf])
            for kind, ext in (("vcf", ""), ("tbi", ".tbi")):
                if not isinstance(calls, Mapping) or calls.get(prefix + kind) is None:
                    raise ValueError(f"{key} requires {prefix + kind}")
                staged[vcf + ext] = calls[prefix + kind]
                name = f"{tumor}.purple.{suffix}.vcf.gz{ext}"
                if len(name) > 255:
                    raise ValueError("PURPLE output filename exceeds 255 bytes")
                outputs[key + "_" + kind] = name
    return flags


@task_template
def purple(
    *,
    tumor: str,
    normal: str,
    amber: Mapping,
    cobalt: Mapping,
    fasta: str | Path,
    fai: str | Path,
    sequence_dict: str | Path,
    gc_profile: str | Path,
    reference: PurpleReference,
    resources: Mapping,
    variants: PurpleVariants | None = None,
    image: str | Path | None = None,
) -> Task:
    """Fit paired GRCh38 purity and copy numbers from named AMBER and COBALT outputs."""
    for role, name, suffix in (("tumor", tumor, ".purple.somatic.clonality.tsv"),
                               ("normal", normal, ".cobalt.ratio.pcf")):
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", name):
            raise ValueError(f"Invalid {role} sample name")
        if len(name + suffix) > 255:
            raise ValueError(f"{role} filename exceeds 255 bytes")
    if tumor == normal:
        raise ValueError("tumor and normal must have distinct sample names")
    if not isinstance(reference, PurpleReference):
        raise TypeError("reference must be a PurpleReference")
    for tool, fileset, keys in (
        ("amber", amber, ("b_allele_frequencies", "tumor_segments", "quality_control")),
        ("cobalt", cobalt, ("read_depth_ratios", "tumor_segments", "normal_segments")),
    ):
        if not isinstance(fileset, Mapping):
            raise TypeError(f"{tool} must be a mapping of named outputs")
        for key in keys:
            if fileset.get(key) is None:
                raise ValueError(f"{tool} requires {key}")
    options, heap_mib = job_budget(resources)
    staged = {
        f"amber/{tumor}.amber.baf.tsv.gz": amber["b_allele_frequencies"],
        f"amber/{tumor}.amber.baf.pcf": amber["tumor_segments"],
        f"amber/{tumor}.amber.qc": amber["quality_control"],
        f"cobalt/{tumor}.cobalt.ratio.tsv.gz": cobalt["read_depth_ratios"],
        f"cobalt/{tumor}.cobalt.ratio.pcf": cobalt["tumor_segments"],
        f"cobalt/{normal}.cobalt.ratio.pcf": cobalt["normal_segments"],
        "reference.fa": fasta,
        "reference.fa.fai": fai,
        "reference.dict": sequence_dict,
        "gc_profile.cnp": gc_profile,
        "ensembl/ensembl_gene_data.csv": reference.gene_data,
        "ensembl/ensembl_trans_exon_data.csv": reference.trans_exon_data,
    }
    outputs = {
        "purity": f"{tumor}.purple.purity.tsv",
        "somatic_copy_numbers": f"{tumor}.purple.cnv.somatic.tsv",
        "gene_copy_numbers": f"{tumor}.purple.cnv.gene.tsv",
        "purple_qc": f"{tumor}.purple.qc",
    }
    extra = _stage_variants(variants, tumor, staged, outputs) if variants is not None else []
    chart_flags = [] if variants is not None else ["-no_charts"]
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=_image(image), **options)
    target << shlex.join([
        "micromamba", "run", "-p", "/opt/conda/envs/runtime",
        "purple", f"-Xmx{heap_mib}m", "-tumor", tumor, "-reference", normal,
        "-amber_dir", "amber", "-cobalt_dir", "cobalt",
        "-ref_genome", "reference.fa", "-ref_genome_version", "38",
        "-gc_profile", "gc_profile.cnp", "-ensembl_data_dir", "ensembl",
        *extra, "-threads", str(options["cores"]), *chart_flags, "-output_dir", "./",
    ])
    for key, filename in outputs.items():
        task.retain(key, source=target.output(filename), path=filename)
    return task
