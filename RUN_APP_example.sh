SIGNATURE_CAMPAIGN="e3_all1972_caliper_complete_20260928"
SIGNATURE_MAC_RESULT="$HOME/protein_signature_results/$SIGNATURE_CAMPAIGN/result"
SIGNATURE_MAC_LOG_DIR="$HOME/protein_signature_app_logs"

mkdir -p "$SIGNATURE_MAC_LOG_DIR"
cd "/Users/PThorpe001/github_repos/protein-signature-analysis"
conda run --no-capture-output --name protein_signature_analysis \
  protein-signature-app --resource "$SIGNATURE_MAC_RESULT" \
  --port 8505 --address localhost \
  2>&1 | tee "$SIGNATURE_MAC_LOG_DIR/app_$(date -u +%Y%m%dT%H%M%SZ).log"



# Newer data:

RESOURCE_DIR="$HOME/orthofinder_results_sequence_sidecars/results_feb26_motif_expression_v0_11_4"
APP_LOG_DIR="$HOME/orthofinder_results_app_logs"

mkdir -p "$APP_LOG_DIR"

ls -lh "$RESOURCE_DIR/run_manifest.json" "$RESOURCE_DIR/duckdb/orthofinder_results.duckdb"

orthofinder-interrogation-app --resource-dir "$RESOURCE_DIR" --server-port 8522 --log-file "$APP_LOG_DIR/motif_expression_v0_11_4.log"

Open http://localhost:8522.