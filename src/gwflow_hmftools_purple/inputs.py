from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class PurpleReference:
    """GRCh38 HMF Ensembl cache files used for gene copy numbers."""

    gene_data: str | Path
    trans_exon_data: str | Path

    def __post_init__(self):
        for name in ("gene_data", "trans_exon_data"):
            path = getattr(self, name)
            if not isinstance(path, (str, Path)) or not Path(path).name:
                raise ValueError(f"{name} must be a file path")


@dataclass(frozen=True)
class PurpleVariants:
    """Paired PAVE and ESVEE outputs with driver and hotspot references."""

    somatic: Mapping
    germline: Mapping
    structural: Mapping
    driver_panel: str | Path
    somatic_hotspots: str | Path
    germline_hotspots: str | Path

    def __post_init__(self):
        for name in ("driver_panel", "somatic_hotspots", "germline_hotspots"):
            path = getattr(self, name)
            if not isinstance(path, (str, Path)) or not Path(path).name:
                raise ValueError(f"{name} must be a file path")
