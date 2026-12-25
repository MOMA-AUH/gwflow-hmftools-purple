"""Generate small artificial paired profiles for testing PURPLE file handling."""

import gzip
from pathlib import Path

data = Path("data")
data.mkdir()
# Use GRCh38 chromosome 21 coordinates with a synthetic reference sequence.
length = 46_709_983
with (data / "chr21.fa").open("w") as fasta:
    fasta.write(">chr21\n")
    line = "ACGT" * 25
    fasta.write((line + "\n") * (length // 100))
    fasta.write(line[:length % 100] + "\n")
(data / "chr21.fa.fai").write_text(f"chr21\t{length}\t7\t100\t101\n")
(data / "chr21.dict").write_text(f"@HD\tVN:1.6\n@SQ\tSN:chr21\tLN:{length}\n")

# Simulate a shift in depth and allele balance halfway through the long arm.
start, split, end = 15_000_000, 30_000_000, 45_000_000
with gzip.open(data / "ratios.tsv.gz", "wt") as ratios, (data / "gc.cnp").open("w") as gc:
    ratios.write("chromosome\tposition\treferenceReadDepth\ttumorReadDepth\treferenceGCRatio\t"
                 "tumorGCRatio\treferenceGCDiploidRatio\treferenceGCContent\ttumorGCContent\n")
    for pos in range(start, end, 1000):
        ratio = 0.8 if pos < split else 1.2
        ratios.write(f"chr21\t{pos+1}\t40\t{int(40*ratio)}\t1\t{ratio}\t1\t0.5\t0.5\n")
        gc.write(f"chr21\t{pos}\t0.5\t1\t1\n")

with gzip.open(data / "baf.tsv.gz", "wt") as baf:
    baf.write("chromosome\tposition\ttumorBAF\ttumorModifiedBAF\ttumorDepth\tnormalBAF\t"
              "normalModifiedBAF\tnormalDepth\n")
    for pos in range(start, end, 10000):
        value = 0.625 if pos < split else 0.5
        baf.write(f"chr21\t{pos+501}\t{value}\t{value}\t40\t0.5\t0.5\t40\n")
(data / "amber.qc").write_text("QCStatus\tPASS\nContamination\t0.0000\n"
                               "ConsanguinityProportion\t0.0000\nUniparentalDisomy\tNONE\n")
header = "Chromosome\tStart\tEnd\tMeanRatio\n"
(data / "normal.pcf").write_text(header + f"chr21\t{start+1}\t{end}\t1\n")
for name, left, right in [("tumor", 0.8, 1.2), ("baf", 0.625, 0.5)]:
    (data / f"{name}.pcf").write_text(
        header + f"chr21\t{start+1}\t{split}\t{left}\nchr21\t{split+1}\t{end}\t{right}\n"
    )

# PURPLE iterates over all chromosomes even for a single-chromosome fixture.
genes = ['GeneId,GeneName,Chromosome,Strand,GeneStart,GeneEnd,KaryotypeBand,Synonyms']
exons = ['GeneId,CanonicalTranscriptId,Strand,TransId,TransName,BioType,TransStart,TransEnd,'
         'ExonRank,ExonStart,ExonEnd,ExonPhase,ExonEndPhase,CodingStart,CodingEnd']
for index, chrom in enumerate((*range(1, 23), 'X', 'Y'), 1):
    gene = f'ENSGTEST{index}'
    genes.append(f'{gene},TEST{chrom},{chrom},1,33599150,33599349,q22,')
    exons.append(f'{gene},{index},1,{index},ENSTTEST{index},protein_coding,'
                 '33599150,33599349,1,33599150,33599349,0,0,33599150,33599347')
(data / 'ensembl_gene_data.csv').write_text('\n'.join(genes) + '\n')
(data / 'ensembl_trans_exon_data.csv').write_text('\n'.join(exons) + '\n')
