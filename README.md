# Cross-Test Somatic Benchmark

Evaluate SNV and indel calls from a primary sample tested against an alternative tissue or cell-line comparator. The benchmark reports pseudo-true-positive and pseudo-false-positive counts and densities for one cross-test call set per sample.

## Requirements

- Bash and `bcftools`
- R with the `ggplot2` package

## Inputs

Generate the cross-test VCF upstream by running your somatic caller with the primary sample as the sample under test and the designated alternative tissue or cell line as the normal comparator. Use sorted, bgzip-compressed VCFs on the same reference assembly with consistent contig names. Germline reference VCFs should contain the intended variant alleles.

| Required argument | Meaning |
| --- | --- |
| `--sample` | Sample ID used in output filenames |
| `--callable` | Positive integer count of callable bases for this cross-test call set |
| `--cross` | VCF of calls from the primary sample versus the designated comparator |
| `--germS` | VCF of germline alleles from the primary sample |
| `--germT` | VCF of germline alleles from the same comparator used to generate `--cross` |
| `--fpref` | Inclusive VCF of germline alleles that could be present in the primary sample |
| `--out` | Output directory |

Use `--filter PASS` to restrict the cross-test VCF to passing calls. The germline references are used as supplied. Use `--ref` with an indexed reference FASTA to left-align indels before matching.

## Usage

```bash
bash run_sm.sh \
  --sample SAMPLE \
  --callable 2500000000 \
  --cross cross_test.vcf.gz \
  --germS primary_germline.vcf.gz \
  --germT comparator_germline.vcf.gz \
  --fpref germline_background.vcf.gz \
  --out results \
  --filter PASS \
  --ref reference.fa
```

Replace the example callable-base count with the count for your cross-test run. Use a fresh output directory for each run.

## Benchmark Definitions

The pipeline splits multiallelic records and matches exact alleles by chromosome, position, REF, and ALT. SNVs and indels are counted separately. Each cross-test record contributes independently, including repeated records for the same allele. Reference alleles are used as membership sets.

| Metric | Calculation |
| --- | --- |
| Total cross-test calls | Records in the processed `--cross` VCF for the variant class |
| Pseudo-TP | Cross-test calls matching alleles present in `--germS` and absent from `--germT` |
| Pseudo-FP | Cross-test calls whose alleles are absent from `--fpref` |
| Call density | The corresponding count divided by `--callable` |

Pseudo-TP and pseudo-FP are separate reference-based proxies. A cross-test call can contribute to both when its allele is absent from the background reference but qualifies as pseudo-TP. An incomplete background can inflate pseudo-FP density.

## Outputs

| Output | Contents |
| --- | --- |
| `tables/<sample>.x.tsv` | Callable bases and total, pseudo-TP, and pseudo-FP counts by variant class |
| `tables/<sample>.snv_xy.tsv`, `tables/<sample>.ind_xy.tsv` | Pseudo-FP and pseudo-TP calls per callable base |
| `tables/<sample>.cross_call_density.tsv` | Total observed cross-test calls per callable base by variant class |
| `plots/<sample>.snv_tp_vs_fp.pdf`, `plots/<sample>.ind_tp_vs_fp.pdf` | Pseudo-TP versus pseudo-FP densities |
| `plots/<sample>.cross_call_density_snv.pdf`, `plots/<sample>.cross_call_density_ind.pdf` | Total observed cross-test call densities |
| `vcf/`, `tmp/` | Normalized and split VCFs, germline comparison results, and intermediate overlaps |

## License

For academic research use.
