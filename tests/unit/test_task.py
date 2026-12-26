import shlex
import unittest
from pathlib import Path

from gwflow_hmftools_purple import PurpleReference, purple


def build(**changes):
    args = dict(
        tumor="Case-T", normal="Case-N",
        amber={"b_allele_frequencies": "alleles.gz", "tumor_segments": "baf.pcf",
               "quality_control": "qc"},
        cobalt={"read_depth_ratios": "ratios.gz", "tumor_segments": "tumor.pcf",
                "normal_segments": "normal.pcf"},
        fasta="g.fa", fai="g.fai", sequence_dict="g.dict", gc_profile="gc.cnp",
        reference=PurpleReference(Path("cache/genes.csv"), "cache/exons.csv"),
        resources={"cores": 2, "memory": "4GiB", "walltime": "00:20:00"},
        image="/local/purple.sif",
    )
    return purple(**(args | changes))


class PurpleTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for name in ("", "T/name", "-flag", "T N", "T;echo", "T" * 250):
            with self.subTest(name=name), self.assertRaises(ValueError):
                build(tumor=name)
        with self.assertRaisesRegex(ValueError, "distinct"):
            build(normal="Case-T")
        with self.assertRaisesRegex(TypeError, "PurpleReference"):
            build(reference="cache")
        with self.assertRaisesRegex(ValueError, "quality_control"):
            build(amber={"tumor_segments": "s", "b_allele_frequencies": "b"})
        with self.assertRaisesRegex(ValueError, "normal_segments"):
            build(cobalt={"tumor_segments": "s", "read_depth_ratios": "r"})
        with self.assertRaisesRegex(ValueError, "absolute"):
            build(image="purple.sif")
        with self.assertRaisesRegex(ValueError, "memory"):
            build(resources={"cores": 1, "walltime": "00:20:00"})

    def test_staged_inputs_and_results(self):
        task = build()
        target = task.targets["process"]
        self.assertEqual(target.stage_as, {
            "amber/Case-T.amber.baf.tsv.gz": "alleles.gz",
            "amber/Case-T.amber.baf.pcf": "baf.pcf",
            "amber/Case-T.amber.qc": "qc",
            "cobalt/Case-T.cobalt.ratio.tsv.gz": "ratios.gz",
            "cobalt/Case-T.cobalt.ratio.pcf": "tumor.pcf",
            "cobalt/Case-N.cobalt.ratio.pcf": "normal.pcf",
            "reference.fa": "g.fa", "reference.fa.fai": "g.fai", "reference.dict": "g.dict",
            "gc_profile.cnp": "gc.cnp",
            "ensembl/ensembl_gene_data.csv": Path("cache/genes.csv"),
            "ensembl/ensembl_trans_exon_data.csv": "cache/exons.csv",
        })
        self.assertCountEqual(target.inputs, target.stage_as.values())
        self.assertCountEqual(task.inputs, target.inputs)
        self.assertEqual({key: path for key, (_, path) in task.retained.items()}, {
            "purity": "Case-T.purple.purity.tsv",
            "somatic_copy_numbers": "Case-T.purple.cnv.somatic.tsv",
            "gene_copy_numbers": "Case-T.purple.cnv.gene.tsv",
            "purple_qc": "Case-T.purple.qc",
        })

    def test_command_uses_requested_budget_and_staged_files(self):
        target = build().targets["process"]
        self.assertEqual(target.image, "/local/purple.sif")
        self.assertEqual(target.options, {"cores": 2, "memory": "4096m", "walltime": "00:20:00"})
        self.assertEqual(shlex.split(target.spec), [
            "micromamba", "run", "-p", "/opt/conda/envs/runtime", "purple", "-Xmx3072m",
            "-tumor", "Case-T", "-reference", "Case-N", "-amber_dir", "amber",
            "-cobalt_dir", "cobalt", "-ref_genome", "reference.fa", "-ref_genome_version", "38",
            "-gc_profile", "gc_profile.cnp", "-ensembl_data_dir", "ensembl",
            "-threads", "2", "-no_charts", "-output_dir", "./",
        ])

    def test_variant_inputs_and_outputs(self):
        from gwflow_hmftools_purple import PurpleVariants

        def calls(prefix):
            return {"vcf": prefix + ".gz", "tbi": prefix + ".idx"}

        sv = {f"{kind}_{key}": value for kind in ("somatic", "germline")
              for key, value in calls(kind).items()}
        variants = PurpleVariants(calls("S"), calls("G"), sv, "panel", "s.vcf", "g.vcf")
        task = build(variants=variants)
        self.assertEqual(len(task.inputs), 23)
        self.assertIn("somatic_drivers", task.retained)
        self.assertIn("germline_drivers", task.retained)
        self.assertIn("somatic_sv_vcf", task.retained)
        for name, suffix in (("chromosome_arm_copy_numbers", "chromosome_arm"),
                             ("germline_amp_del", "germline_amp_del")):
            self.assertEqual(task.retained[name][1], f"Case-T.purple.{suffix}.tsv")
        for name, suffix in (("circos", "circos"), ("input", "input"), ("copy_number", "copynumber"),
                             ("minor_allele", "map"), ("purity_range", "purity.range"),
                             ("clonality", "somatic.clonality"), ("rainfall", "somatic.rainfall"),
                             ("variant_copy_number", "somatic")):
            self.assertEqual(task.retained[f"plot_{name}"][1], f"plot/Case-T.{suffix}.png")
        self.assertEqual(task.retained["purple_segments"][1], "Case-T.purple.segment.tsv")
        self.assertEqual(len(task.retained), 25)
        self.assertNotIn("-no_charts", task.targets["process"].spec)
        cmd = shlex.split(task.targets["process"].spec)
        self.assertIn("-driver_gene_panel", cmd)
        self.assertIn("-germline_sv_vcf", cmd)
        del sv["germline_tbi"]
        with self.assertRaisesRegex(ValueError, "germline_tbi"):
            build(variants=variants)
