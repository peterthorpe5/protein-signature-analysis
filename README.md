# Protein Signature Analysis

[![CI](https://github.com/peterthorpe5/protein-signature-analysis/actions/workflows/ci.yml/badge.svg)](https://github.com/peterthorpe5/protein-signature-analysis/actions/workflows/ci.yml)
[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-3776AB.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

`protein-signature-analysis` is a standalone, protein-agnostic workflow for finding
sequence, domain, fold and structural features that are common in—and statistically
associated with—a reviewed protein type. It publishes an immutable, file-first scientific
result bundle plus a Streamlit application for interrogation and optional family expansion.

## Start with the app

Version 0.6.0 includes an optional combined viewer. **Find across results** looks up
one protein or HOG across the sources you connect. Use **Find a task** to search
the 12 signature pages, 35 E3 pages and 17 OrthoFinder pages by name. Select
a specific match to open its native evidence, ranking, expression or cluster view.

- [Install and open the combined viewer](docs/combined_app.md) for one or more
  independent releases, including the optional model geometry controls.
- To open a signature campaign alone, install the app extra and run
  `protein-signature-app --resource /path/to/completed_result`.
- For an independent signature workbench, use
  `protein-signature-app --workbench-config /path/to/workbench.toml`.

The [example suite profile](configs/suite.example.toml) covers review directories,
taxonomy, RNA-seq and separate research profiles. A missing resource leaves that
workspace out of the menu. Identical HOG numbers can refer to different families
in different runs.

## Protein research workbench on Stefan and Sabrina

Version 0.3.0 adds a guided **Protein research workbench**: choose seeds from protein
FASTA or a completed result, map exact DeepClust membership or search global representatives,
retrieve complete families, screen members against seeds, align sequences, infer trees,
scan local Pfam domains and inspect frozen signature evidence. New server jobs and expanded
campaign starters stay outside immutable reference results.

Version 0.5.0 includes the 0.4.0 local LoL-align structural comparisons, an immutable-input
[structural rerun](docs/STRUCTURAL_RERUN.md), offline JBrowse MSA and Nightingale,
bounded ESMFold requests, InterProScan and eggNOG predictions, and portable DeepClust
imports. The reference result and the new jobs remain separate.

The 0.5.0 workbench brings over the published HOG workflows from E3 v0.23.10:
choose released members, browse their features, and carry exact sequences and
species metadata between tools. Review alignment identity, infer a tree from a
saved matrix, or audit stricter DIAMOND subclusters against their centroids.
Jobs can start on the app host or wait for the server worker. See the
[family analysis and execution guide](docs/FAMILY_RESEARCH.md).

Start with the [Stefan and Sabrina setup and Mac launch commands](docs/SERVER_WORKBENCH.md).
The workbench also runs without a copied signature result.

The bundled default profile is a detailed core plant/human E3-system hierarchy. E3 is a use
case, not an architectural assumption: a custom YAML profile can describe any protein family,
mechanism, complex role or control set.

> A signature is prioritisation and hypothesis-generation evidence. It is not proof of
> catalytic activity, binding, ubiquitination, degradation, selectivity or in-vivo function.

## What the package answers

- Which exact amino-acid k-mers, Pfam domains, domain architectures, folds, structural
  clusters and imported pocket features recur in a named protein class?
- Which of those features are enriched against an explicit biological background?
- Which findings preserve their direction and significance in homology-safe held-out data?
- Which folds or structural neighbourhoods distinguish one type from its controls?
- Can an independently validated classifier discriminate the class, and which features
  drive each prediction according to genuine SHAP values?
- Where was evidence not assessed, unavailable, sample-limited or contradictory?

## Design at a glance

```mermaid
flowchart TD
    A["Reviewed or evidence-supported labels"] --> B["Homology and redundancy blocks"]
    C["Pfam and external features"] --> D["Discovery feature matrix"]
    E["Models and structural alignments"] --> D
    B --> F["Frozen discovery / validation split"]
    F --> D
    D --> G["Fisher tests + two FDR levels"]
    D --> H["Elastic-net model + SHAP"]
    G --> I["Numbered TSV/XLSX + PNG/SVG/PDF"]
    H --> I
    I --> J["Parquet + DuckDB + optional app"]
```

The workflow consumes supplied OrthoFinder output and never launches OrthoFinder. Direct raw
2.5.5 and 3.x layouts require OrthoFinder's exact completed-run log marker. The adapter also
recognises the E3 predecessor's log-less, reused Stage 04 layout only when its complete outer
manifest, reviewed-archive authority and five-file validation ledger all agree by size and
SHA-256. A published `orthofinder-results` resource remains the preferred, richer route.

## Implemented evidence layers

| Layer | Native behaviour | Important boundary |
|---|---|---|
| Amino-acid sequence | Exact, overlapping protein-level k-mer presence | This is not a de-novo probabilistic motif model |
| Domains | Coordinate-resolved Pfam/other-domain hits, extracted domain sequence and ordered architecture | Domain scans are supplied; absence is distinct from not assessed |
| Folds | Imported fold identifiers as categorical features | A common fold alone does not establish function |
| Structures | Supplied models, AlphaFold DB acquisition, supplied pairwise alignments, or cached all-versus-all Foldseek | AlphaFold DB retrieval does not run structure prediction locally |
| Structural clusters | Thresholded, bilateral-coverage connected components | Components are frozen in discovery; validation members are projected only through discovery edges |
| Prior E3 structural work | Checksum-verified import of global US-align/TM-align and pocket evidence | Existing within-group pocket analysis remains a separate authority |
| Association | Independence-block Fisher exact tests, Wilson intervals and Benjamini–Hochberg FDR | Association is not causation and depends on the supplied control design |
| Explainable modelling | Group-aware elastic-net logistic regression, held-out metrics, permutation importance and SHAP | A corroborating model, never a replacement for hypothesis-tested association |

External MEME/STREME/FIMO, HMMER, conservation, disorder or experimentally curated motif
calls can be supplied through the generic `features.tsv` contract. Definitions must be
prespecified or learned only on the frozen discovery cohort to enter confirmatory inference;
all-data-derived definitions remain explicitly exploratory. Version 0.2.0 does not silently
invoke those tools or describe an imported feature as natively calculated.

## Quick start: executable offline example

The example is synthetic and small enough to run without network access or Foldseek.

```bash
git clone https://github.com/peterthorpe5/protein-signature-analysis.git
cd protein-signature-analysis

conda env create --file environment.yml
conda activate protein_signature_analysis
python -m pip install --no-deps --editable '.[app,dev]'

protein-signatures validate --config examples/minimal_e3/campaign.yaml
./run_protein_signature_analysis.sh \
  --config examples/minimal_e3/campaign.yaml \
  --output-dir "${PWD}/example_result" \
  --workflow-state-dir "${PWD}/example_workflow_state" \
  --profile local \
  --threads 2

protein-signature-app --resource example_result
```

`environment.yml` uses only `conda-forge`, `bioconda` and the terminal `nodefaults` channel.
It installs `gawk` for Foldseek compatibility, Snakemake 9 and its Slurm executor through
Conda; Kaleido remains in the pip subsection because it is not taken from the Conda channels.

The application opens at `http://localhost:8501` by default. Plotly PDF downloads use
Kaleido and require Chrome/Chromium. If neither is already installed, run
`plotly_get_chrome` once inside the environment before launching the app. Pipeline PDFs do
not depend on Chrome.

## Start a real campaign from explicit inputs

The production launcher creates or synchronises a named Conda environment. For a defensible
analysis, first use it to write and validate the campaign YAML without starting the run:

Minimum inputs are a protein FASTA and an evidence-bearing label-assignment TSV. A useful
association study also needs reviewed target and background proteins. A complete structural
study should additionally supply AlphaFold accessions, existing models or a completed
structural resource.

```bash
./start_from_inputs.sh \
  --work-dir /data/signature_campaigns/e3_1000 \
  --campaign-id e3_1000_2026_09 \
  --profile e3 \
  --sequences-fasta /data/authorities/e3_1000.faa \
  --label-assignments /data/authorities/e3_labels.reviewed.tsv \
  --domains /data/authorities/interproscan_pfam.tsv \
  --alphafold-accessions /data/authorities/alphafold_accessions.tsv \
  --enable-alphafold \
  --orthofinder-resource /data/orthofinder/published_result \
  --enable-foldseek \
  --threads 24 \
  --initialise-only
```

Review `/data/signature_campaigns/e3_1000/campaign.yaml` before analysis. In particular,
pre-specify the comparisons, FDR, discovery/validation fraction, k-mer bounds, structural
TM-score and bilateral-coverage thresholds, and explainable-model settings. Use
[configs/campaign.example.yaml](configs/campaign.example.yaml) as the annotated reference.
Then run that exact reviewed YAML through the packaged Snakemake workflow. For a local
workstation or an already allocated single Slurm job:

```bash
./run_protein_signature_analysis.sh \
  --config /data/signature_campaigns/e3_1000/campaign.yaml \
  --output-dir /data/signature_campaigns/e3_1000/result \
  --workflow-state-dir /data/signature_campaigns/e3_1000/workflow_state \
  --profile local \
  --threads 24 \
  --memory-mb 64000 \
  --runtime-minutes 1440
```

For logout-safe cluster execution from a login node, submit the durable Snakemake controller:

```bash
./submit_protein_signature_workflow_slurm.sh \
  --config /data/signature_campaigns/e3_1000/campaign.yaml \
  --work-dir /data/signature_campaigns/e3_1000 \
  --account barton \
  --partition barton \
  --threads 24 \
  --memory-mb 64000 \
  --runtime-minutes 1440 \
  --max-jobs 10 \
  --dry-run

# Remove --dry-run after inspecting the exact sbatch command.
```

Snakemake has explicit validation, atomic analysis and independent verification rules. The
analysis itself remains a single transaction so a failed job cannot expose a partly valid
result. `workflow_state/` retains controller, rule and scheduler state; the immutable
scientific result remains `result/`. See [Snakemake and Slurm](docs/SNAKEMAKE_SLURM.md).

When `campaign.yaml` already exists, `start_from_inputs.sh` treats it as the sole
configuration authority and requires `--resume`; config-defining options such as `--profile`,
`--domains` or `--enable-foldseek` are rejected rather than silently ignored. The dedicated
Snakemake launcher consumes that YAML directly. If a result exists, pass `--resume`; it is
reused only when completion, checksums, run identity and original input authorities verify.
A partial or changed result is never continued or overwritten. Omit `--initialise-only` on
the first start-from-inputs invocation only when the generated defaults have already been
reviewed and are intentionally accepted.

For a completed OrthoFinder result directory, replace `--orthofinder-resource` in the
initialisation command with `--orthofinder-results`. The two options are intentionally
mutually exclusive. Direct raw layout support is restricted to OrthoFinder 2.5.5 and 3.x and
requires OrthoFinder's exact `OrthoFinder run completed` log marker. A checksum-bound reused
workflow stage may instead provide the three verified sibling authorities documented in
[the precursor boundary](docs/ORTHOFINDER_PRECURSOR.md). This package never executes
OrthoFinder.

Verify a copied result independently with:

```bash
protein-signatures verify --resource /data/signature_campaigns/e3_1000/result
```

## Apply validated signatures to a new proteome

After a reference campaign, `protein-signatures query-signatures` reads its frozen
`signatures` and `comparisons` tables and evaluates new FASTA proteins or supplied
orthogroups. It scans exact amino-acid k-mers natively; domain, fold, custom and
structural features can be supplied as explicit assessment TSVs. Missing
assessments remain unknown. `project-structural-signatures` maps supplied new
pairwise alignments onto discovery-frozen structural clusters and emits positive
evidence only. The result is a checksum-bound candidate table, not a class
probability or an automatic functional assignment. See
[Query new proteomes and orthogroups](docs/QUERY_NEW_PROTEOMES.md) for commands,
input columns and interpretation.

## Evidence-led production proposals for any protein type

The package can create conservative, provisional target labels and outcome-blind matched
controls without manually editing every protein row. This is a production data route, not
the synthetic smoke route. It is deliberately abstention-aware: weak, contradictory,
domain-only or structurally ineligible records remain outside target and control cohorts.

The generic launcher accepts any protein classification profile plus a matching versioned
evidence-rules YAML. The built-in `e3` profile and `e3` rules are defaults only:

```bash
./run_evidence_signature_workflow.sh \
  --work-dir /data/signature_campaigns/my_protein_type \
  --campaign-id my_protein_type_2026_09 \
  --sequences-fasta /data/authorities/proteins.faa \
  --profile /data/authorities/my_profile.yaml \
  --evidence-rules /data/authorities/my_evidence_rules.yaml \
  --protein-metadata /data/authorities/protein_metadata.tsv \
  --domains /data/authorities/pfam_domains.tsv \
  --structures /data/authorities/structures.tsv \
  --external-annotations /data/authorities/annotations.tsv \
  --orthofinder-resource /data/orthofinder/published_resource \
  --threads 24
```

Without `--accept-provisional-evidence-labels`, Snakemake stops after publishing the
checksummed `evidence_label_bundle/`. Inspect its TSV/XLSX decision, conflict, matching and
circularity-exclusion audits. To permit an unattended provisional analysis, rerun the exact
command with `--accept-provisional-evidence-labels`. This switch does not claim that a human
has reviewed the classifications; the marker, app and reports retain
`PROVISIONAL_HYPOTHESIS_GENERATION` throughout.

Evidence resolution uses, as configured by the ruleset:

- exact-protein trusted labels and annotations;
- independently assessed Pfam/domain architecture;
- optional curated seed assignments and catalogues;
- one-generation, unanimous OrthoFinder-group propagation with compatible required domains;
- structural availability/quality as an eligibility and matching covariate, never as the
  feature that defines a structural signature; and
- deterministic homology/redundancy-block control matching by species, structure state,
  sequence length and domain complexity before any outcome signature is inspected.

Domains used to create a target label are recorded in `label_definition_features.tsv` and
removed from `domains.for_signature_analysis.tsv`. They therefore cannot reappear as a
tautological confirmatory association or SHAP feature. Ambiguous proteins, all proteins with
any unresolved target-like evidence, input candidates when prohibited by the rules, and all
members of a target homology/redundancy block are excluded from the clean-control pool.

Exact generic schemas, policy semantics and interpretation guidance are in
[Evidence-led labels and controls](docs/EVIDENCE_LED_LABELS.md). The public rules schema is
[configs/evidence_rules.schema.json](configs/evidence_rules.schema.json).

## Completed E3 end-to-end workflow hand-off

The completed `E3_project_draft` run root is a supported precursor. Do **not** point this
package at `10_integrated_resource/final_results`: those are candidate-prioritisation
deliverables, not the sequence or structural authority. The bridge resolves and verifies
Stages 04, 05, 06, 09, 09b and the final Stage 11 completion marker.

For the completed all-1972/top-1,000 structural campaign:

```bash
RUN_ROOT="/gpfs/uod-scale-01/cluster/gjb_lab/pthorpe001/2026_E3_protac/analysis/e3_end_to_end_runs/grant_aligned_corrected_expression_structural_all1972_v0_16_0_20260909"
SIGNATURE_WORK="/gpfs/uod-scale-01/cluster/gjb_lab/pthorpe001/2026_E3_protac/analysis/protein_signature_runs/e3_all1972_v0_1_0_20260914"

./run_completed_e3_workflow.sh \
  --phase prepare \
  --run-root "${RUN_ROOT}" \
  --work-dir "${SIGNATURE_WORK}" \
  --campaign-id "e3_all1972_signatures_20260914" \
  --minimum-mean-plddt 50 \
  --submit-slurm \
  --slurm-account barton \
  --slurm-partition barton \
  --slurm-memory 32G \
  --slurm-time 04:00:00 \
  --threads 18 \
  --slurm-dry-run
```

Inspect the printed `sbatch` command, then repeat without `--slurm-dry-run`. This runs the
completed-E3 Snakemake DAG through its `review_ready` target. An existing checksum-valid
`prepared_inputs/` bundle is verified and reused. The rule safely creates
`reviewed_label_assignments.tsv` when absent or adopts an existing copy without replacing it.
The observed all-1972 preparation used about 4 GiB peak RSS; 32 GiB retains ample headroom.
Scheduler logs are written to `${SIGNATURE_WORK}/slurm_logs/`.

The Slurm worker also creates and validates a per-job scratch directory. It tries an explicit
`--slurm-scratch-base`, then `SLURM_TMPDIR`, `TMPDIR`, `/tmp/${USER}` and finally
`${SIGNATURE_WORK}/workflow_state/tmp`. Each candidate must be an ordinary writable directory
with at least 10 GiB free by default. The selected job directory is exported as `TMPDIR`,
`TMP` and `TEMP`, so Foldseek and Python temporary files use it automatically. Selection and
capacity are recorded in `slurm_logs/protein_signature_scratch_JOBID.tsv`; successful jobs
remove their per-job scratch, while failed jobs retain it when the underlying scheduler does.
For a cluster-specific location or larger capacity guard, add for example:

```bash
  --slurm-scratch-base "/scratch/${USER}" \
  --slurm-min-scratch-free-gib 25
```

The persistent work-directory fallback means the workflow can still run when the cluster
does not define or provide a node-local temporary directory.

This produces exact FASTA, Pfam assessment, structure and curation-review authorities under
`prepared_inputs/`. All generated label assignments are deliberately `UNMAPPED`; upstream
E3-family fields are hints only. Snakemake, rather than a manual `cp`, stages this editable
authority:

```bash
REVIEWED_LABELS="${SIGNATURE_WORK}/reviewed_label_assignments.tsv"
# Review and edit ${REVIEWED_LABELS}. The DAG never overwrites it.

./run_completed_e3_workflow.sh \
  --phase approve \
  --work-dir "${SIGNATURE_WORK}" \
  --curator "Peter Thorpe" \
  --review-note "Reviewed E3 subclasses, component roles and controls"
```

Approval first validates complete protein coverage, the controlled E3 profile, at least one
reviewed-positive analysis target, the profile-resolved matched background for every populated
target, and label/component-role compatibility. It then records the curator, UTC time and
exact reviewed-file SHA-256 in an immutable marker. Any subsequent edit invalidates the gate.

After approval, one command runs review verification, campaign initialisation, campaign
revalidation, the atomic analysis and independent result verification through Snakemake:

```bash
./run_completed_e3_workflow.sh \
  --phase all \
  --run-root "${RUN_ROOT}" \
  --work-dir "${SIGNATURE_WORK}" \
  --campaign-id "e3_all1972_signatures_20260914" \
  --threads 24 \
  --submit-slurm \
  --slurm-account barton \
  --slurm-partition barton \
  --slurm-memory 128G \
  --slurm-time 2-00:00:00
```

`--phase initialise` is available when a deliberate stop after validated `campaign.yaml` is
preferred. `--phase all` is idempotent: it reuses only an unchanged, checksum-valid completed
result. If invoked before approval it runs only through `review_ready`, reports the human
checkpoint and exits successfully; resubmit the same command after approval.

### Automated all-class software smoke test

To test the complete implementation before scientific curation, use a **new** work directory
and a campaign ID containing `smoke` or `test`. One submitted command then runs preparation,
synthetic-label generation, test-only approval, initialisation, analysis and verification:

```bash
RUN_ROOT="/gpfs/uod-scale-01/cluster/gjb_lab/pthorpe001/2026_E3_protac/analysis/e3_end_to_end_runs/grant_aligned_corrected_expression_structural_all1972_v0_16_0_20260909"
SIGNATURE_TEST_WORK="/gpfs/uod-scale-01/cluster/gjb_lab/pthorpe001/2026_E3_protac/analysis/protein_signature_runs/e3_all1972_automated_smoke_test_v0_1_0_20260915"

./run_completed_e3_workflow.sh \
  --phase all \
  --run-root "${RUN_ROOT}" \
  --work-dir "${SIGNATURE_TEST_WORK}" \
  --campaign-id "e3_all1972_automated_smoke_test_20260915" \
  --automated-test-labels \
  --test-target-label ALL \
  --test-samples-per-class 20 \
  --minimum-mean-plddt 50 \
  --submit-slurm \
  --slurm-account barton \
  --slurm-partition barton \
  --slurm-memory 128G \
  --slurm-time 2-00:00:00 \
  --threads 24
```

`ALL` exercises all 73 E3 default comparisons, including F-box. It creates 65 terminal
target-label cohorts and the 14 profile-defined matched-control cohorts; inherited membership
also exercises parent-class comparisons. Selection is restricted to structure-eligible
proteins and assigns whole HOG/exact-sequence/redundancy blocks to only one synthetic label,
with separate discovery and validation blocks. Discovery cohorts contain enough samples and
independent groups to exercise model fitting and SHAP. Small held-out cohorts may correctly
report insufficient validation power.

These labels are random deterministic software fixtures, not inferred E3 annotations. Every
positive row says `SYNTHETIC_TEST_ONLY`, the label/approval files contain
`AUTOMATED_TEST_ONLY`, their checksums are bound together, and the wrapper refuses a normal
scientific campaign directory or ID. Results from this route **must not be interpreted
biologically** and never replace the human-reviewed production route above. A single
housekeeping family is deliberately not used as background because its conserved fold would
confound “protein type” with “one unusually narrow control family”.

The label generator itself is profile-agnostic and can test any supplied FASTA and custom
profile. It accepts optional structure eligibility, raw OrthoFinder 2.5.5/3 results, a
published `orthofinder-results` resource and near-redundancy clusters:

```bash
protein-signatures create-automated-test-labels \
  --sequences-fasta /data/proteins.faa \
  --profile /data/custom_profile.yaml \
  --target-label ALL \
  --output-labels /testing/AUTOMATED_TEST_ONLY.labels.tsv \
  --marker /testing/AUTOMATED_TEST_ONLY.labels.json \
  --samples-per-class 20
```

See [the completed-workflow hand-off guide](docs/E3_WORKFLOW_HANDOFF.md) for the source map,
review gate, scheduler pattern and interpretation boundaries.

### Full provisional E3 run with automated evidence labels

After the synthetic smoke test completes, use a new production work directory. The following
single Slurm submission prepares or reuses the precursor inputs, proposes supported E3
subclasses and component roles, constructs matched controls, runs all signature analyses and
verifies the final result:

```bash
RUN_ROOT="/gpfs/uod-scale-01/cluster/gjb_lab/pthorpe001/2026_E3_protac/analysis/e3_end_to_end_runs/grant_aligned_corrected_expression_structural_all1972_v0_16_0_20260909"
SIGNATURE_PRODUCTION_WORK="/gpfs/uod-scale-01/cluster/gjb_lab/pthorpe001/2026_E3_protac/analysis/protein_signature_runs/e3_all1972_evidence_labels_v0_1_0_20260915"

./run_completed_e3_workflow.sh \
  --phase all \
  --run-root "${RUN_ROOT}" \
  --work-dir "${SIGNATURE_PRODUCTION_WORK}" \
  --campaign-id "e3_all1972_evidence_labels_20260915" \
  --evidence-led-labels \
  --evidence-rules e3 \
  --accept-provisional-evidence-labels \
  --minimum-mean-plddt 50 \
  --submit-slurm \
  --slurm-account barton \
  --slurm-partition barton \
  --slurm-memory 128G \
  --slurm-time 2-00:00:00 \
  --threads 24
```

Add `--seed-catalogue /absolute/path/e3_seed_catalogue.tsv`,
`--seed-assignments /absolute/path/reviewed_seed_labels.tsv` and/or
`--external-annotations /absolute/path/external_annotations.tsv` when those authorities are
available. Omit `--accept-provisional-evidence-labels` on a first pass if you want the DAG to
stop after the auditable label bundle.

The six profile labels ending in `other_reviewed` remain eligible only through exact trusted
assignments; catch-all membership is not guessed from the absence of a more specific rule.
All other 67 automatically inferable E3 targets, including F-box, have built-in rules. All
73 default comparisons remain available when trusted catch-all assignments are supplied.

## Preparing the supplied E3 seed catalogue

The catalogue preparer converts the sequence-bearing TSV into FASTA and review templates.
It deliberately does **not** promote noisy associated categories to reviewed E3 labels.

```bash
protein-signatures prepare-catalogue \
  --catalogue e3_seed_catalogue.tsv \
  --output-dir e3_seed_starter \
  --id-column seed_id \
  --sequence-column protein_sequence \
  --name-column associated_seed_protein_names \
  --proposed-category-column associated_seed_categories
```

Every generated assignment is `UNMAPPED` and excluded from analysis until the copied
`label_assignments.REVIEW_REQUIRED.tsv` is curated deliberately. Canonical-looking UniProt
accessions are also emitted to an AlphaFold review template.

## Required input principles

1. FASTA identifiers are the campaign authority and are never normalised implicitly.
2. `REVIEWED_POSITIVE` assignments enter reviewed analyses. Checksum-bound
   `EVIDENCE_SUPPORTED_POSITIVE` assignments enter only the explicitly accepted provisional
   evidence route; proposed, ambiguous and unmapped rows remain ineligible.
3. Targets and controls must be separate in every comparison.
4. Pfam assessment must distinguish `ASSESSED_WITH_HIT`, `ASSESSED_NO_HIT`,
   `NOT_ASSESSED` and `FAILED`.
5. Local coordinate files are checksum-verified and copied into the portable result.
6. Every OrthoFinder identity retains `(run_id, group_type, hierarchy_node, group_id)`.
7. TSV is the scientific text-exchange format; comma-separated scientific inputs are not
   accepted.

Exact headers, types and examples are in [Input contracts](docs/INPUT_CONTRACTS.md). A
complete configuration example is [configs/campaign.example.yaml](configs/campaign.example.yaml),
and [configs/schema.json](configs/schema.json) documents schema version 1.

## E3 defaults

The bundled `e3` profile currently contains 118 controlled labels and generates 73 separate
target-versus-reference comparisons. Each default resolves to one of 14 prespecified
mechanism- or component-role-specific control labels; none silently reuses the generic
fallback. Production users must curate those reference memberships before looking at
signatures and document the matching variables. Parent and child target sets can overlap, so
these hypotheses are correlated; the study-wide FDR is provided for broad profile surveys.
The profile keeps catalytic mechanism, multiprotein system and component role separate.

| Stratum | Included distinctions |
|---|---|
| RING | H2, HC/HCa/HCb and other canonical subclasses, TRIM-like, MARCH and reviewed other RING |
| U-box | PUB/ARM, CHIP-like, UFD2/E4-like and other reviewed U-box |
| HECT | Plant UPL, NEDD4, HERC, UBE3, HECTD, HUWE and other reviewed HECT |
| RBR/RCR/RNF213 | Ariadne, Parkin, HOIP, HHARI, MYCBP2-like RCR and RNF213 RZ-finger |
| Cullin–RING | CRL1–5 and CRL7 roles, RBX/Elongin BC, receptor families and CUL9 |
| Other systems | APC/C components plus specific SUMO, NEDD8 and UFM1 mechanisms or roles |
| Uncertain records | Non-catalytic components, putative proteins, pseudoenzymes, ambiguous PHD/RING-like and unresolved records |
| Controls | Fourteen mechanism/role-matched references plus exploratory and technical alternatives |

F-box is therefore a substrate-receptor role within CRL1/SCF, whereas U-box is a distinct
RING-like catalytic E3 mechanism. The vocabulary is versioned and extensible; assignments
still require evidence-bearing review. Structural evidence is mandatory for this bundled
profile, while custom profiles may opt out. Inspect the live policy with:

```bash
protein-signatures describe-profile --profile e3 > e3_profile.json
```

See [E3 profile guide](docs/E3_PROFILE.md) for the exact interpretation and custom-profile
instructions.

## Structural workflow

There are four composable routes:

1. **Supply a structure inventory.** `structures.tsv` can carry model provenance,
   confidence, coordinate checksums and reviewed fold calls with the exact classification
   authority release and evidence reference.
2. **Acquire AlphaFold DB models.** Enable `alphafold` and provide an exact
   protein-to-UniProt accession table. Responses are HTTPS-restricted to EBI, retried,
   cached and checksummed; sequence agreement and mean PDB B-factor/pLDDT are recorded.
   Downloaded low-confidence, confidence-unavailable and sequence-unverified models remain
   in the provenance tables and cache, but only an exact sequence match at or above the
   configured mean-pLDDT threshold is analysis-eligible.
3. **Run Foldseek.** Enable `foldseek` to query every usable local model against the campaign
   collection. Pre-flight and runtime both require `maximum_hits` (1,000 by default) to be at
   least the candidate-model count, preventing silent result-cap truncation. The configured
   E-value still filters the retained edge graph, so it is not an unfiltered matrix. The
   command is constructed without a shell, the tool version and parameters enter a cache key,
   and only a checksum-valid completed cache is reused.
4. **Import the predecessor structural result.** A completed
   `e3_structural_alignment` resource contributes global alignments, supported pocket
   features and group summaries after its manifest is verified.

Structural clusters use a minimum TM score and minimum coverage for both proteins. To avoid
structural leakage, discovery-to-discovery edges define the cluster. A validation protein
may join only by a passing edge to the frozen discovery component; validation-to-validation
edges cannot create or merge a signature cluster. Components are also isolated by declared
comparison universe, coverage denominator, tool and tool version, so disconnected campaigns
cannot be stitched into one apparent fold. Supplied universe membership and completed-search
query inventories define assessed absences; retained hits alone never do.

See [Structural runbook](docs/CLUSTER_RUNBOOK.md) for the 1,000-cluster hand-off.

## What “common” and “associated” mean

- **Common** is descriptive: the fraction of independent target blocks carrying a feature,
  reported with a two-sided 95% Wilson interval.
- **Associated** is comparative: a two-sided Fisher exact test contrasts feature presence
  in target and background independence blocks.
- `q_value` controls Benjamini–Hochberg FDR within one comparison, partition and feature
  family.
- `study_q_value` additionally corrects across every configured comparison in the same
  partition and feature family.
- Discovery significance creates a candidate. Its prefix records inferential scope:
  `DECISION_CANDIDATE__` for study-wide biological discoveries,
  `EXPLORATORY_LOCAL_ONLY__` for local-FDR-only discoveries,
  `EXPLORATORY_ALL_DATA_DERIVATION__` for definitions derived from the full campaign,
  or `QC_TECHNICAL_NON_BIOLOGICAL__` for availability features. The suffix records
  held-out support as `VALIDATED_STUDY_WIDE`, `VALIDATED_WITHIN_COMPARISON`,
  `DISCOVERY_ONLY`, `DIRECTION_DISCORDANT` or `NO_VALIDATION_DATA`.

An independence block is the connected closure of supplied OrthoFinder membership, exact
sequence identity and optional near-redundancy clusters. A block contributes at most one
presence/absence vote. Blocks containing both target and background members are excluded
from that comparison and counted explicitly.

The two FDR columns answer different questions. Use the within-comparison value for a
predeclared single class; prefer the study-wide value when surveying many E3 subclasses.
Full rationale and equations are in [Methods](docs/METHODS.md).

## Mandatory explainable modelling and SHAP

Every campaign attempts one model for every comparison. `explainable_ml.enabled: false` is
rejected. Comparisons without enough samples, independent groups or variable features
publish an explicit non-fitted status instead of fabricating a model or plot.

Eligible comparisons use:

- label-blind round-robin feature selection across evidence types;
- inverse-block-size and class-balanced elastic-net logistic regression;
- `StratifiedGroupKFold` hyperparameter selection with partition blocks kept intact;
- a final model fitted only on discovery data;
- untouched validation ROC AUC, average precision, balanced accuracy, MCC and Brier score;
- held-out permutation importance where both validation classes exist; and
- genuine `shap.LinearExplainer` values using an independent discovery-data masker.

SHAP is reported in the linear model's additive log-odds space. Each fitted comparison
publishes native SHAP beeswarm and global bar plots plus deterministic waterfall plots for
the most confident explained proteins. Every graphic is available as PNG, SVG and PDF, is
listed in `ml_plot_inventory`, checksummed in the result manifest, displayed in the app and
offered for download. Correlated features should be interpreted as a set; SHAP explains
this fitted model and does not establish a biological mechanism.

The implementation follows the official
[`LinearExplainer`](https://shap.readthedocs.io/en/latest/generated/shap.LinearExplainer.html),
[`beeswarm`](https://shap.readthedocs.io/en/latest/generated/shap.plots.beeswarm.html),
[`bar`](https://shap.readthedocs.io/en/latest/generated/shap.plots.bar.html) and
[`waterfall`](https://shap.readthedocs.io/en/latest/generated/shap.plots.waterfall.html)
interfaces.

## Result bundle

```text
result/
├── COMPLETED.json
├── manifest.json
├── run_metadata.json
├── protein_signatures.duckdb
├── analysis/
│   ├── 00_run_information/     # reading guide and complete report inventory
│   │   └── results_summary.html # self-contained campaign overview
│   ├── 01_proteins_and_curation/
│   ├── 02_homology_and_partitions/
│   ├── 03_sequence_and_domains/
│   ├── 04_structures_and_folds/
│   ├── 05_association_statistics/
│   ├── 06_explainable_models/ # includes native SHAP graphics
│   └── 99_final_results/       # decision-facing table/figure copies
├── assets/structures/          # portable coordinate models when supplied
└── tables/
    ├── associations.tsv
    ├── associations.parquet/       # bounded part-*.parquet dataset
    ├── signatures.tsv
    ├── signatures.parquet/
    ├── ml_plot_inventory.tsv
    ├── ml_plot_inventory.parquet/
    ├── features.tsv.gz         # compressed when a canonical table is very large
    └── features.parquet/       # many bounded parts; no monolithic workbook
```

Manageable canonical tables have a human-facing TSV and formatted, filterable Excel workbook
in their numbered analysis stage. Very large tables retain complete Parquet and TSV.GZ
authorities plus a compact summary/index workbook; they are not expanded into impractical
hundred-sheet Excel files. Static scientific figures are emitted as PNG, SVG and PDF. Start
with `analysis/00_run_information/results_summary.html` and
`report_inventory.tsv`, or open `99_final_results` for the principal decision tables and
figures.

The root `tables/` directory remains the machine authority in TSV/TSV.GZ and typed,
partitioned Parquet datasets. Each `<name>.parquet/` directory contains deterministic
`part-*.parquet` files of at most one million rows. The physical DuckDB contains every
canonical table and a `signature_evidence` view. The app
queries only this published database in read-only mode. Original inputs are not required to
view a portable result, but computational resume verifies that they are still byte-identical.

After scientific analysis, all 31 tables are written to an atomic checksum-bound checkpoint
in bounded batches. If reporting, DuckDB construction or final publication is interrupted,
`--resume` verifies that checkpoint and continues without repeating feature derivation,
association testing or explainable modelling.

See the [bounded checkpoint and reporting update handover](docs/UPDATE_BOUNDED_CHECKPOINT_REPORTING_20260917.txt)
for the production restart procedure and expected progress messages.

See [Output contracts](docs/OUTPUT_CONTRACTS.md) for every table.

## Application

```bash
./run_protein_signature_app.sh --resource /data/signature_campaigns/e3_1000/result
```

The eleven pages cover campaign overview, candidate signatures, explainable prediction and
SHAP graphics, protein/Pfam evidence, class roles, structures/folds, a model and alignment
explorer, orthology/partitions, a complete canonical-data browser, data quality/provenance,
and a searchable glossary. Explicit feature-assessment
states, association denominators and structure eligibility/comparison-universe fields remain
browsable. Every canonical dataset has a bounded preview and complete Parquet plus TSV or
TSV.GZ storage. Manageable tables also have complete formatted Excel downloads. The feature
page can export a filtered subset of up to 250,000 rows as matching TSV and formatted Excel,
without loading the complete feature relation into application memory. Visible tables have
matching TSV and formatted Excel downloads with a column dictionary. Interactive plots can
be downloaded as PNG, vector PDF or standalone HTML; published static plots retain their
original PNG/SVG/PDF files. The model explorer colours exact 1-based intervals from
significant, positively enriched features on 2D sequence tracks and exact-matching PDB Cα
traces. It can accept optional provenance-bearing residue annotations such as future pocket
results without modifying the completed bundle. Pairwise sequence alignment is clearly
separate from the published aggregate structural-alignment scores. See
[Model explorer and annotation format](docs/APP_STRUCTURE_EXPLORER.md) for limitations and
portable model instructions. The app opens only checksum-verified results and restricts
read-only queries to canonical tables.

Every page has question-mark panels explaining its purpose, methods, terms and the
thresholds saved with the selected result. Table headings have field-definition tooltips,
with an adjacent expandable dictionary for every visible column and status code. The
searchable glossary includes every canonical field, controlled state and displayed
summary field; newly generated Excel workbooks use the same definitions. ROC/AUC, average
precision (AP), MCC, balanced accuracy and Brier score have interpretation help and a
pure-block target-prevalence reference. Missing historical limits are marked **Not
recorded**. The signature chart has a selectable logarithmic q-value view with explicit
display capping for recorded zeros. A separate validation SHAP chart ranks individual
features without the aggregated other-features remainder. Both read existing results;
no cluster rerun is required. The data-quality page loads only the selected audit preview (at most 5,000
rows), with complete audit files available in the canonical-data browser. See
[App critical review and help changes](docs/APP_CRITICAL_REVIEW_20261005.md) for the
page-by-page evaluation, remaining scientific limitations and verification results.
See [Mac and cluster update commands](docs/APP_UPDATE_COMMANDS_20261005.md) for applying
the overlay, committing and pushing, updating the cluster, transferring a verified
result and launching the app.

## Custom protein types

Set `campaign.profile` to a custom YAML path and either use its `profile_defaults` policy or
declare exact comparisons in the campaign YAML. The smallest useful profile has one root,
one target label and one reviewed background label. See
[configs/profile.example.yaml](configs/profile.example.yaml).

Custom feature types are accepted through `features.tsv` with explicit assessment,
definition-digest and derivation-scope fields. `DISCOVERY_DERIVED` attests label-blind
derivation on the exact discovery cohort; label-aware discovery features must use the
audit-only `DISCOVERY_SUPERVISED` scope. FDR families and round-robin model selection are
keyed by `feature_type`, so use stable, scientifically meaningful type names.

## Reproducibility and failure behaviour

- Inputs and copied assets receive SHA-256 checksums.
- Configuration paths are resolved before the run identity is calculated.
- Partitions, feature ordering, model seeds and SHAP plot jitter are deterministic.
- Caches are content/tool/parameter keyed and completion marked.
- Publication occurs in a sibling staging directory followed by one atomic rename.
- Existing outputs are never overwritten.
- Domain, AlphaFold and structural assessment tables keep missing, failed and not-assessed
  states distinct. All generic input rows are preserved in `feature_assessments`; only
  assessed-positive, confirmatory-eligible rows enter the canonical inference features.
- Shell-facing external calls use argument vectors rather than interpolated shell commands.

## Development and quality gates

```bash
conda activate protein_signature_analysis
./run_tests.sh
```

The quality gate compiles the package, enforces Ruff and PEP 8, checks Google-style
docstrings, runs the complete unit/integration/app suite with branch coverage and requires
at least 95% coverage. CI runs on Python 3.11 and 3.12.

## Documentation

- [Architecture](docs/ARCHITECTURE.md)
- [Input contracts](docs/INPUT_CONTRACTS.md)
- [Output contracts](docs/OUTPUT_CONTRACTS.md)
- [Methods and statistics](docs/METHODS.md)
- [Scientific boundaries](docs/SCIENTIFIC_BOUNDARIES.md)
- [OrthoFinder precursor boundary](docs/ORTHOFINDER_PRECURSOR.md)
- [Structural precursor boundary](docs/STRUCTURAL_PRECURSOR.md)
- [E3 profile guide](docs/E3_PROFILE.md)
- [Structural cluster runbook](docs/CLUSTER_RUNBOOK.md)
- [Release QA and validated boundaries](RELEASE_QA.md)
- [Contributing](CONTRIBUTING.md)
- [Security](SECURITY.md)

## Licence and citation

The code is released under the [MIT License](LICENSE). Citation metadata is provided in
[`CITATION.cff`](CITATION.cff). Cite the exact package release, campaign manifest and all
external evidence/tool authorities used in a scientific analysis.
