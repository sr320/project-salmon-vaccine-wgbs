# data

Raw whole-genome bisulfite sequencing (WGBS) reads from Atlantic salmon (*Salmo salar*) parr sampled before and after vaccination, plus a sample metadata table.

> **Draft.** Items marked **TODO** could not be determined from the files themselves and need to be filled in by someone who knows the experiment.

## Contents

| File | Description |
|---|---|
| `Metadata.tsv` | Sample sheet: library, read, condition, timepoint, replicate (one row per FASTQ file) |
| `SsParr*_1.fastq.gz` | Read 1 of each paired-end library |
| `SsParr*_2.fastq.gz` | Read 2 of each paired-end library |
| `genome/` | Reference files, not tracked in git: Ssal_v3.1 genome (`GCF_905237065.1_Ssal_v3.1_genomic.fna.gz`) and NCBI checksums, its Bismark index (`bismark/`), the NCBI RefSeq gene models (`*_genomic.gtf.gz`), and NCBI `gene2go` rows for *Salmo salar*, taxid 8030 (`gene2go_8030.tsv.gz`, downloaded 2026-11-28) |

Total size is about 31 GB. The FASTQ files are too large for GitHub and should not be committed (they are excluded by the repository `.gitignore`).

## Experimental design

Four libraries: two conditions with two biological replicates each.

| Library | Condition | Timepoint | Replicate |
|---|---|---|---|
| `SsParrT0_1` | Before vaccination | 0 ATUs | 1 |
| `SsParrT0_2` | Before vaccination | 0 ATUs | 2 |
| `SsParrVac_1` | After vaccination | 600 ATUs | 1 |
| `SsParrVac_2` | After vaccination | 600 ATUs | 2 |

ATU = accumulated thermal units (degree-days) since vaccination.

**TODO:** tissue sampled, vaccine used, whether each library is one fish or a pool, whether the same fish were sampled at both timepoints, fish source and rearing conditions, sampling dates.

## File naming

```
SsParr{T0|Vac}_{replicate}_{read}.fastq.gz
```

- `Ss` = *Salmo salar*, `Parr` = life stage
- `T0` = before vaccination, `Vac` = after vaccination (600 ATUs)
- first number = biological replicate (1 or 2)
- second number = read of the pair (1 = R1, 2 = R2)

So `SsParrVac_2_1.fastq.gz` is R1 of post-vaccination replicate 2.

## Sequencing files

Paired-end, 2 × 151 bp, Illumina (instrument `LH00714`; quality scores are binned). Read counts are read pairs; R1 and R2 counts match for every library.

| Library | Read pairs | Flowcell | Lane | Index (i7+i5) |
|---|---:|---|---:|---|
| `SsParrT0_1` | 77,603,127 | 22MGM5LT4 (run 97) | 1 | TGTCGGAT+TGGTGAGC |
| `SsParrT0_2` | 68,776,693 | 22MG7GLT4 (run 94) | 6 | CGCTGGTC+ATACGATA |
| `SsParrVac_1` | 69,143,094 | 22MG7GLT4 (run 94) | 6 | ATTGGATA+AGGTAGCC |
| `SsParrVac_2` | 70,172,391 | 22MG7GLT4 (run 94) | 6 | GATGGTAC+CTTGAACT |

Flowcell, lane, and index are the values seen in the headers of the first 100,000 reads of each R1 file (one flowcell and lane per file; the index shown is the dominant one, at 98% or more of reads).

Each library is roughly 21 to 23 Gb of sequence, about 7× to 8× raw coverage of the ~3 Gb Atlantic salmon genome before trimming, deduplication, and mapping losses.

**TODO:** library prep kit and conversion method, sequencing facility, where the raw data are archived (e.g. SRA/ENA accession or lab storage URL), whether unmethylated lambda DNA was spiked in as a conversion control (the reads suggest it was; see note 6).

### Checksums (MD5)

```
2ccbc4fdf95ad060948cbf72d856a5f9  SsParrT0_1_1.fastq.gz
09bb5ebf63d6735d51e18d5806f2c135  SsParrT0_1_2.fastq.gz
636630d2825135867e61f7669716773a  SsParrT0_2_1.fastq.gz
6075c2f59477ba7ab88e096c2060fad3  SsParrT0_2_2.fastq.gz
4b76167847b3814c7354208f555a2891  SsParrVac_1_1.fastq.gz
7875b9e02461f016458e68d80752236e  SsParrVac_1_2.fastq.gz
57da1e5e2e4a55899319d1053ffca602  SsParrVac_2_1.fastq.gz
88ff9496b3b39b3af584ed7e661e61d9  SsParrVac_2_2.fastq.gz
```

These were computed on the local copies on 2026-11-25. They have not been compared against checksums from the sequencing provider.

## Metadata.tsv

Tab-delimited, 8 data rows, one per FASTQ file. Group by `Library` to get the 4 samples.

| Column | Description |
|---|---|
| `SampleID` | FASTQ file name without `.fastq.gz` (includes the read number) |
| `Library` | Library the file belongs to; R1 and R2 of a pair share this value |
| `Read` | `R1` or `R2` |
| `Condition` | `Before vaccination` or `After vaccination` |
| `Timepoint` | `0 ATUs` or `600 ATUs` |
| `Replicate` | Biological replicate, 1 or 2 |

The file was cleaned on 2026-11-25: Windows line endings and a leading space in the `After vaccination` values were removed, a final newline was added, `Library` and `Read` columns were added, and `replicate` was renamed `Replicate`. The original had one row per file with nothing linking the two reads of a pair.

## Notes

From a review of the files on 2026-11-25:

1. **Batch is partly confounded with condition.** `SsParrT0_1` was sequenced on a different flowcell and run than the other three libraries. With two replicates per group, a run effect on that library cannot be separated from biological variation.
2. **Reads are directional and converted as expected.** In the first 100,000 reads of each file, cytosine makes up about 2% of R1 bases and about 21% of R2 bases, consistent with a directional bisulfite-type library.
3. **R2 has a 5′ artifact.** R2 reads frequently begin with a `GGGAG`/`GGGA`-like motif, and at least some carry adapter sequence shortly after. Check the per-base content plots in FastQC and expect to hard-trim the 5′ end of R2 (and likely the 3′ end of R1) in addition to adapter trimming. The right number of bases depends on the library kit (TODO above).
4. **Small design.** n = 2 per group limits differential methylation analysis to large, consistent effects.
5. **FASTQ files are git-ignored.** The repository `.gitignore` excludes `data/*.fastq.gz`; only this README and `Metadata.tsv` are meant to be tracked.
6. **Lambda phage DNA is present, probably as a spike-in.** In random 400,000-pair subsets of `SsParrT0_1` and `SsParrT0_2`, 0.15% and 0.05% of pairs aligned to the lambda genome (NC_001416.1) with Bismark. Methylation on the lambda reads is 0.24% at CpG, 0.27% at CHG and 0.40% at CHH (23,218 CHH calls), against about 85% CpG methylation in salmon. That is what an unmethylated spike-in looks like, and it puts conversion at about 99.6%. Other common sources were negligible: salmon mitochondria (NC_001960.1) 0.02–0.03%, phiX and *E. coli* under 0.01%. The Vac libraries were not checked. **TODO:** confirm with whoever made the libraries that lambda was added.

## Results summary

Analysis run 2026-11-25 to 2026-11-28 with the scripts in `code/` (02 to 07); outputs are in `output/`. The live dashboard is at <https://sr320.github.io/project-salmon-vaccine-wgbs/>.

### Data quality

| Library | Unique mapping | Duplicates removed | CpG methylation | CHH methylation | Mean reads per covered CpG |
|---|---:|---:|---:|---:|---:|
| `SsParrT0_1` | 73.9% | 4.9% | 85.2% | 0.4% | 4.9 |
| `SsParrT0_2` | 72.0% | 14.8% | 83.5% | 0.4% | 4.5 |
| `SsParrVac_1` | 72.2% | 13.9% | 82.5% | 0.4% | 4.6 |
| `SsParrVac_2` | 71.4% | 15.6% | 82.0% | 0.4% | 4.6 |

- Reads were trimmed for adapters and the adaptase tail (15 bp from the R2 5′ end and the R1 3′ end), then aligned to Ssal_v3.1 with Bismark 0.24.0. Pairs were allowed to be up to 1,000 bp apart (`--maxins 1000`): 14–17% of fragments in three libraries are longer than Bismark's 500 bp default, which had cut `SsParrT0_2` mapping to 61.7%.
- Bisulfite conversion is about 99.6% in every library (CHG and CHH methylation 0.3–0.4%).
- M-bias led to ignoring 4 bases at the R1 5′ end, 8 at the R2 5′ end and 1 at the R2 3′ end during methylation extraction.
- `SsParrT0_1` differs from the others beyond its separate sequencing run: shorter inserts (mean 233 bp against about 400 bp) and far fewer PCR duplicates.
- Coverage is the main limitation. Of the genome's 49.0 million CpGs, 77–79% are covered in each library but only 32–33% have 5 or more reads, and just 6.35 million (13%) have 5 or more reads in all four libraries.

### Differential methylation (DSS, Vac against T0)

- **Sample structure.** The first principal component (48% of variance) separates the T0 pair from the Vac pair. `SsParrT0_1` does not stand apart, and the two T0 libraries are the most correlated pair, so the sequencing-run effect is not dominant (though it cannot be ruled out).
- **Calls.** 699 DMRs (444 lower and 255 higher methylation after vaccination; median 261 bp, 7 CpGs, 31-point difference) and 474 single CpGs (difference over 25 points). Genome-wide, Vac is slightly lower: 69–70% of tested CpGs are above 80% methylation, against 73–76% in T0.
- **Chance level.** Rerunning DSS on the two other ways to pair the four libraries (each mixing T0 and Vac) gave 264 and 225 DMRs and 43 and 80 single CpGs. About a third of the 699 DMRs are therefore expected by chance (estimated FDR 0.35), falling to 0.15 for the 84 DMRs with a difference of at least 40 points. Single-CpG calls held up better (about 1 in 8 by chance).
- **Genes.** 456 genes (394 protein-coding) have a DMR in their body or 2 kb upstream. DMRs are enriched in promoters (2.75×), but the label-swap DMRs are equally enriched, so this is not a vaccine effect. The 84 strongest DMRs touch 62 genes, including some with immune roles, all with lower methylation after vaccination: interferon-induced very large GTPase 1, *calcoco2*/NDP52 and FLT3 (promoters) and TRIM39.
- **Pathways.** No GO term is enriched among DMR genes (goseq, corrected for tested CpGs per gene, FDR < 0.10), and no immune term is near the top. One label-swap set produced three channel/transporter terms at FDR 0.05, a reminder of how easily this design yields chance terms.

### Interpretation

Vaccination is associated with a modest, mostly hypomethylating shift at a few hundred regions, of which roughly two-thirds exceed what this design produces by chance. The changes do not converge on a detectable pathway. With two fish per group, about 5 reads per CpG, and one T0 library on a different run, individual DMRs and genes are candidates for targeted validation (for example, bisulfite amplicon sequencing in more fish), not established effects.
