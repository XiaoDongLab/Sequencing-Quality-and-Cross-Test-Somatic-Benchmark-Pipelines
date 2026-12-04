#!/usr/bin/env bash
set -euo pipefail

usage() {
cat <<'EOF2'

Single-sample cross-test somatic benchmark

Required:
  --sample      Sample ID
  --callable    Callable bases
  --cross       Cross-test calls for the primary sample versus the comparator
  --germS       Primary-sample germline VCF
  --germT       Comparator germline VCF
  --fpref       Germline background VCF (cross calls absent here count as pseudo-FP)
  --out         Output directory

Optional:
  --filter      FILTER selection for --cross only, e.g. PASS
  --ref         Reference FASTA for left-alignment
  -h, --help    Show this message

Example:
  bash run_sm.sh \
    --sample ID \
    --callable 2500000000 \
    --cross cross.vcf.gz \
    --germS gS.vcf.gz \
    --germT gT.vcf.gz \
    --fpref ref_for_fp.vcf.gz \
    --out outdir \
    --filter PASS \
    --ref reference.fa

Note:
  Replace the example --callable value with the callable-base count
  for the cross-test call set.

EOF2
}

sample=""
callable=""
cross=""
germS=""
germT=""
fpref=""
out=""
flt=""
ref=""

if [[ $# -eq 0 ]]; then usage; exit 1; fi

while [[ $# -gt 0 ]]; do
  case "$1" in
    --sample)   sample="$2"; shift 2 ;;
    --callable) callable="$2"; shift 2 ;;
    --cross)    cross="$2"; shift 2 ;;
    --germS)    germS="$2"; shift 2 ;;
    --germT)    germT="$2"; shift 2 ;;
    --fpref)    fpref="$2"; shift 2 ;;
    --out)      out="$2"; shift 2 ;;
    --filter)   flt="$2"; shift 2 ;;
    --ref)      ref="$2"; shift 2 ;;
    -h|--help)  usage; exit 0 ;;
    *) echo "Unknown parameter: $1"; usage; exit 1 ;;
  esac
done

missing=0
[[ -z "$sample"   ]] && echo "Missing --sample"   && missing=1
[[ -z "$callable" ]] && echo "Missing --callable" && missing=1
[[ -z "$cross"    ]] && echo "Missing --cross"    && missing=1
[[ -z "$germS"    ]] && echo "Missing --germS"    && missing=1
[[ -z "$germT"    ]] && echo "Missing --germT"    && missing=1
[[ -z "$fpref"    ]] && echo "Missing --fpref"    && missing=1
[[ -z "$out"      ]] && echo "Missing --out"      && missing=1

if [[ "$missing" -eq 1 ]]; then
  echo ""
  usage
  exit 1
fi

if [[ ! "$callable" =~ ^[1-9][0-9]*$ ]]; then
  echo "--callable must be a positive integer." >&2
  exit 1
fi

need() { command -v "$1" >/dev/null 2>&1 || { echo "Missing: $1" >&2; exit 2; }; }
need bcftools
need Rscript

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
plot_script="$script_dir/plot_sm.R"

[[ -f "$plot_script" ]] || { echo "Missing: $plot_script" >&2; exit 2; }

mkdir -p "$out"/{vcf,tmp,tables,plots}

vview() {
  local in="$1" filter="$2"
  if [[ -n "$filter" ]]; then
    bcftools view -f "$filter" "$in"
  else
    bcftools view "$in"
  fi
}

vnorm() {
  local in="$1" outvcf="$2" filter="${3:-}"
  if [[ -n "$ref" ]]; then
    vview "$in" "$filter" | bcftools norm -f "$ref" -m -any -Oz -o "$outvcf"
  else
    vview "$in" "$filter" | bcftools norm -m -any -Oz -o "$outvcf"
  fi
  bcftools index -t "$outvcf"
}

vsplt() {
  local in="$1" snv="$2" ind="$3"
  bcftools view -v snps -Oz -o "$snv" "$in"
  bcftools index -t "$snv"
  bcftools view -v indels -Oz -o "$ind" "$in"
  bcftools index -t "$ind"
}

cnt_vcf_records() {
  bcftools view -H "$1" | awk 'END { print NR + 0 }'
}

select_records() {
  local calls="$1" reference="$2" mode="$3" output="$4"
  local keys="$output.reference.tsv"
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$reference" > "$keys" || return
  # Use allele membership so repeated call records receive the same classification.
  bcftools view -Ov "$calls" | awk -F '\t' -v mode="$mode" '
    FILENAME == ARGV[1] { alleles[$1, $2, $3, $4] = 1; next }
    /^#/ { print; next }
    (($1, $2, $4, $5) in alleles) == (mode == "present") { print }
  ' "$keys" - > "$output"
}

vnorm "$cross" "$out/vcf/$sample.cross.vcf.gz" "$flt"
vnorm "$germS" "$out/vcf/$sample.gS.vcf.gz"
vnorm "$germT" "$out/vcf/$sample.gT.vcf.gz"
vnorm "$fpref" "$out/vcf/$sample.fpref.vcf.gz"

vsplt "$out/vcf/$sample.cross.vcf.gz" "$out/vcf/$sample.cross.snv.vcf.gz" "$out/vcf/$sample.cross.ind.vcf.gz"
vsplt "$out/vcf/$sample.fpref.vcf.gz" "$out/vcf/$sample.fpref.snv.vcf.gz" "$out/vcf/$sample.fpref.ind.vcf.gz"

select_records "$out/vcf/$sample.gS.vcf.gz" "$out/vcf/$sample.gT.vcf.gz" absent "$out/tmp/$sample.guniq.vcf"
bcftools view -Oz -o "$out/vcf/$sample.guniq.vcf.gz" "$out/tmp/$sample.guniq.vcf"
bcftools index -t "$out/vcf/$sample.guniq.vcf.gz"

vsplt "$out/vcf/$sample.guniq.vcf.gz" "$out/vcf/$sample.guniq.snv.vcf.gz" "$out/vcf/$sample.guniq.ind.vcf.gz"

count_cross_records() {
  local kind="$1" reference="$2" mode="$3" metric="$4"
  local selected="$out/tmp/$sample.$kind.$metric.vcf"
  select_records "$out/vcf/$sample.cross.$kind.vcf.gz" "$out/vcf/$sample.$reference.$kind.vcf.gz" "$mode" "$selected" || return
  cnt_vcf_records "$selected"
}

ct_snv_tp=$(count_cross_records snv guniq present tp)
ct_ind_tp=$(count_cross_records ind guniq present tp)

ct_snv_fp=$(count_cross_records snv fpref absent fp)
ct_ind_fp=$(count_cross_records ind fpref absent fp)

ct_snv_tot=$(cnt_vcf_records "$out/vcf/$sample.cross.snv.vcf.gz")
ct_ind_tot=$(cnt_vcf_records "$out/vcf/$sample.cross.ind.vcf.gz")

xT="$out/tables/$sample.x.tsv"

{
  echo -e "id\tcb\tct_snv_tot\tct_snv_tp\tct_snv_fp\tct_ind_tot\tct_ind_tp\tct_ind_fp"
  echo -e "$sample\t$callable\t$ct_snv_tot\t$ct_snv_tp\t$ct_snv_fp\t$ct_ind_tot\t$ct_ind_tp\t$ct_ind_fp"
} > "$xT"

Rscript "$plot_script" "$xT" "$out"

echo "OK"
