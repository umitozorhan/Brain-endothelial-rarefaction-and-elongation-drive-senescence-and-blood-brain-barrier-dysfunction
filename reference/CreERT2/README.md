# Custom Cell Ranger reference: refdata-gex-mm10-2020-A_CreErt2_onlyExon-2023

Built with Cell Ranger 7.0.0 `mkref` (`make_CreErt2_customref.sh`) from the 10x Genomics
`refdata-gex-mm10-2020-A` `genome.fa` and `genes.gtf`, with:

- `CreERT2.fa` appended to `genome.fa`: one contig, `CreERT2`, 2,158 bp
- `CreERT2.gtf` appended to `genes.gtf`: gene `CreERT2` (exon 1-2158, CDS 22-2007,
  start codon 22-24, stop codon 2008-2010)

The contig is the last exon of the Slco1c1-CreERT2 transgene transcript (CreERT2 coding
sequence and 3' UTR with polyadenylation signal). The Slco1c1-derived 5' UTR and first exon
were not included because they are homologous to the endogenous Slco1c1 gene and caused
false mapping.

## Rebuild

```bash
cp refdata-gex-mm10-2020-A/fasta/genome.fa .
cp refdata-gex-mm10-2020-A/genes/genes.gtf .
cat CreERT2.fa >> genome.fa
cat CreERT2.gtf >> genes.gtf
cellranger mkref --genome=refdata-gex-mm10-2020-A_CreErt2_onlyExon-2023 \
    --fasta=genome.fa --genes=genes.gtf
```

`make_CreErt2_customref.sh` is the SLURM script used on the Lübeck cluster.
