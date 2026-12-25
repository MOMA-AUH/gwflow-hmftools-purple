"""Generate small artificial paired profiles for testing PURPLE file handling."""

import gzip
import subprocess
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

# Minimal synthetic call sets for exercising variant inputs and driver output.

header = (
    "##fileformat=VCFv4.2\n##contig=<ID=chr21,length=46709983>\n"
    '##FILTER=<ID=PASS,Description="Passed">\n'
    '##INFO=<ID=TIER,Number=1,Type=String,Description="Tier">\n'
    '##INFO=<ID=IMPACT,Number=.,Type=String,Description="Impact">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tN\tT\n'
)
for kind in ("somatic", "germline", "somatic_sv", "germline_sv"):
    path = data / f"{kind}.vcf"
    body = ""
    if kind == "somatic":
        body = ("chr21\t33599202\t.\tC\tG\t200\tPASS\tTIER=HOTSPOT;"
                "IMPACT=TEST21,ENSTTEST21,missense_variant,MISSENSE,false,c.53C>G,p.Test,,MISSENSE,1"
                "\tGT:AD:DP\t0/0:40,0:40\t0/1:25,15:40\n")
    path.write_text(header + body)
    subprocess.run(["bgzip", path], check=True)
    subprocess.run(["tabix", "-p", "vcf", str(path) + ".gz"], check=True)
for mode in ("somatic", "germline"):
    (data / f"{mode}.hotspots.vcf").write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr21\t33599202\t.\tC\tG\t.\tPASS\t.\n")
(data / "drivers.tsv").write_text('gene\treportMissense\treportNonsense\treportSplice\treportDeletion\treportHetDeletion\thetDeletionThreshold\treportLoh\treportDisruption\treportAmplification\tamplificationRatio\treportSomaticHotspot\tlikelihoodType\treportGermlineVariant\treportGermlineHotspot\treportGermlineDisruption\treportGermlineDeletion\treportGermlineAmplification\tadditionalReportedTranscripts\treportPGX\treportHighExpression\treportNovelSpliceJunction\nTEST21\tTRUE\tTRUE\tTRUE\tTRUE\tFALSE\t0.6\tFALSE\tTRUE\tFALSE\t3\tTRUE\tTSG\tNONE\tNONE\tNONE\tNONE\tFALSE\t\tFALSE\tFALSE\tFALSE\n')
