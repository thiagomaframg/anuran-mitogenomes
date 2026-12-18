#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
protein_args=(--protein-pending)
if [[ "${1:-}" == "--with-protein" ]]; then protein_args=(); shift; fi
python3 -m boundary_curator analyze \
  --fasta artemis_ready/mitogenomas_12amostras_curadoria_Artemis_20261007/079_Sphaenorhynchus_palustris.fasta \
  --genbank artemis_ready/mitogenomas_12amostras_curadoria_Artemis_20261007/079_Sphaenorhynchus_palustris.gb \
  --out boundary_curator/runs/079_v2 \
  --compare-with boundary_curator/runs/079 \
  --cache-from boundary_curator/runs/079 \
  --target-taxon 'Sphaenorhynchus palustris' \
  --core-nt /data/databases/core_nt_set26/core_nt \
  --taxid-list boundary_curator/references/amphibia_taxids.txt \
  --discover-references --discovery-mode quick-sample --discovery-volumes 8 --discovery-workers 2 --discovery-timeout 150 \
  --max-discovered-references 48 \
  --protein-db /data/databases/clustered_nr_10-26/clustered_nr \
  "${protein_args[@]}" \
  --reference-genbank references/ncbi_lophiohylini_and_seeds.gb \
  --reference-genbank references/co784_mitofinder/OR398489.1.gb \
  --reference-genbank references/co784_mitofinder/OP572192.1.gb \
  --reference-genbank boundary_curator/references/Sphaenorhynchus_MK266724_MK266722.gb \
  --threads 8 "$@"
