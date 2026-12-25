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
