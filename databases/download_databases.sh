#!/usr/bin/env bash
# Download the pySCENIC cisTarget ranking databases (hg38, RefSeq r80) into this folder and check
# them against the SHA-1 sums published by the Aerts lab. Files already present with the right
# checksum are skipped. The .feather files are git-ignored (160-343 MB each, ~1.5 GB in total).
#
#   bash databases/download_databases.sh            # ChIP-seq track databases only (what the notebook uses)
#   bash databases/download_databases.sh --all      # also the motif databases (rankings + scores)
set -euo pipefail
cd "$(dirname "$0")"

BASE=https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80

# folder  sha1  url
CHIPSEQ=(
"chipseq 00202106e2531c803834f6a4e94fcb77842ee407 $BASE/tc_v1/gene_based/encode_20190621__ChIP_seq_transcription_factor.hg38__refseq-r80__10kb_up_and_down_tss.max.genes_vs_tracks.rankings.feather"
"chipseq 064e2df3369f15a393550f5746a20837ce517b78 $BASE/tc_v1/gene_based/encode_20190621__ChIP_seq_transcription_factor.hg38__refseq-r80__500bp_up_and_100bp_down_tss.max.genes_vs_tracks.rankings.feather"
)
MOTIFS=(
"cistarget 60fe44626b5752d31bac611af6e813b1f53fa9be $BASE/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
"cistarget d9d4e927b80b2b35344aec0a9fc0a82ae9d76759 $BASE/mc_v10_clust/gene_based/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
"cistarget bcce6502f62847a42de6f1bd9356513b7e2c437d $BASE/mc_v10_clust/gene_based/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.scores.feather"
"cistarget 9dc52c1d0e2d8694cfb5210265c5db882f644cf0 $BASE/mc_v10_clust/gene_based/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.scores.feather"
)

FILES=("${CHIPSEQ[@]}")
[[ "${1:-}" == "--all" ]] && FILES+=("${MOTIFS[@]}")

for entry in "${FILES[@]}"; do
    read -r dir sha url <<< "$entry"
    out="$dir/$(basename "$url")"
    mkdir -p "$dir"
    if [[ -f "$out" ]] && echo "$sha  $out" | sha1sum -c --quiet - 2>/dev/null; then
        echo "ok (already present): $out"
        continue
    fi
    echo "downloading: $out"
    curl -fL --retry 3 -o "$out.part" "$url"
    echo "$sha  $out.part" | sha1sum -c --quiet - || { echo "checksum mismatch: $out" >&2; exit 1; }
    mv "$out.part" "$out"
done
