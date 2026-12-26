"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwf.backends.local import get_socket_path

ROOT = Path(__file__).resolve().parents[2]
GWFLOW = Path(sys.prefix, "bin", "gwflow")
TASK = "purple__example"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def check_fit(directory):
    def read(suffix):
        with (directory / f"T.purple.{suffix}").open() as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    fit, = read("purity.tsv")
    assert fit["runMode"] == "TUMOR_GERMLINE"
    assert 0 < float(fit["purity"]) <= 1 and 0 < float(fit["ploidy"]) <= 8
    segments = read("cnv.somatic.tsv")
    left, right = [row for row in segments if int(row["depthWindowCount"]) > 0]
    assert int(left["end"]) == 30_000_000 and int(right["start"]) == 30_000_001
    assert float(left["copyNumber"]) < float(right["copyNumber"])
    gene, = read("cnv.gene.tsv")
    assert (gene["gene"], gene["chromosome"]) == ("TEST21", "chr21")
    assert gene["minCopyNumber"] == right["copyNumber"]
    with (directory / "T.purple.qc").open() as stream:
        qc = dict(csv.reader(stream, delimiter="\t"))
    assert qc["QCStatus"] == "PASS" and int(qc["CopyNumberSegments"]) == len(segments)
    driver, = read("driver.catalog.somatic.tsv")
    assert (driver["gene"], driver["driver"]) == ("TEST21", "MUTATION")
    assert read("driver.catalog.germline.tsv") == []
    for kind in ("somatic", "germline", "sv", "sv.germline"):
        path = directory / f"T.purple.{kind}.vcf.gz"
        with gzip.open(str(path) + ".tbi", "rb") as stream:
            assert stream.read(4) == b"TBI\x01"
        with gzip.open(path, "rt") as stream:
            text = stream.read()
            assert "#CHROM" in text
            if kind == "somatic":
                assert "PURPLE_CN=" in text and "33599202" in text
    tracks = read("segment.tsv")
    assert tracks and all(row["chromosome"] == "chr21" for row in tracks)
    assert any(int(row["bafCount"]) and float(row["observedTumorRatio"]) > 0 for row in tracks)
    assert any(row["chromosome"] == "21" and row["arm"] == "Q" for row in read("chromosome_arm.tsv"))
    with (directory / "T.purple.germline_amp_del.tsv").open() as stream:
        assert {"gene", "germlineStatus", "reportedStatus"} <= set(stream.readline().split())
    for suffix in ("circos", "input", "copynumber", "map", "purity.range",
                   "somatic.clonality", "somatic.rainfall", "somatic"):
        path = directory / "plot" / f"T.{suffix}.png"
        with path.open("rb") as stream:
            assert stream.read(8) == b"\x89PNG\r\n\x1a\n", path
            assert stream.read(8).endswith(b"IHDR"), path
            assert all(int.from_bytes(stream.read(4), "big") > 0 for _ in range(2)), path
    return len(segments)


def exercise(work):
    results = work / "results" / TASK

    def run():
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "600")
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"]

    first = run()
    segments = check_fit(results)
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert check_fit(results) == segments
    assert run() == first
    # Change an input and require a fresh fit using the updated annotation.
    genes = work / "data/ensembl_gene_data.csv"
    genes.write_text(genes.read_text().replace(",q22,", ",q23,"))
    assert status()["next_action"] == "run"
    second = run()
    assert first != second
    assert "q23" in (results / "T.purple.cnv.gene.tsv").read_text()
    return {"initial_attempt": first, "changed_attempt": second, "segments": segments}


def setup(work, image):
    for name in ("workflow.py", "profile.toml", "prepare.py"):
        shutil.copy(ROOT / "example" / name, work)
    subprocess.run([sys.executable, "prepare.py"], check=True)
    package = files("gwflow_hmftools_purple")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-hmftools-purple"),
        "sif_sha256": sha,
        "image_registry_ref": manifest.get("runtime", {}).get("registry_ref"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--image", required=True, type=Path, help="Path to the cluster's Apptainer runtime SIF")
    parser.add_argument("--workdir", required=True, type=Path, help="Empty or new scratch directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The fixture requires Python assertions enabled")
    if platform.system() != "Linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 12):
        parser.error("Use native x86-64 Linux with Python 3.12")
    image = args.image.resolve(strict=True)
    if not image.is_file():
        parser.error("--image must name a local SIF file")
    if not os.access(GWFLOW, os.X_OK) or not shutil.which("apptainer"):
        parser.error("Install gwflow in the active Python environment and put apptainer on PATH")
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error("--workdir must be empty")
    os.chdir(work)
    evidence = setup(work, image)
    if evidence["image_registry_ref"]:
        os.environ.pop("PURPLE_SIF", None)
        cache = work / "image-cache"
        os.environ["GWFLOW_IMAGE_CACHE"] = str(cache)
    else:
        os.environ["PURPLE_SIF"] = str(image)
    gwflow("config", "set", "backend", "local")
    with (work / "workers.log").open("w") as log:
        worker = subprocess.Popen([GWFLOW, "-b", "local", "workers", "-n", "2", "--max-memory", "4g"],
                                  stdout=log, stderr=subprocess.STDOUT)
        try:
            socket = get_socket_path(str(work))
            deadline = time.monotonic() + 30
            while not socket.is_socket():
                if worker.poll() is not None or time.monotonic() > deadline:
                    raise RuntimeError(f"Local worker startup failed. See {work / 'workers.log'}")
                time.sleep(0.1)
            evidence.update(exercise(work))
            if evidence["image_registry_ref"]:
                cached, = cache.glob("*.sif")
                with cached.open("rb") as stream:
                    evidence["cached_sif_sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
                assert evidence["cached_sif_sha256"] == evidence["sif_sha256"], cached
        finally:
            worker.terminate()
            worker.wait(timeout=30)
    (work / "fixture-evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(f"Fixture passed. Results and logs are in {work}")


if __name__ == "__main__":
    main()
