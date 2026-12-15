# Changelog

## 0.6.0 - 2026-12-14

- Open E3 and OrthoFinder in the signature viewer using optional companion
  wheels. Find any connected page by task or return to the shared search.
- Search for exact protein and group IDs across independent results, review
  labelled matches and open a specific protein, group dossier, expression
  profile or OrthoFinder cluster with its original identity.
- Inspect matching signature models with the E3 WhatRes controls. Add local
  help to the result viewer and research workbench.
- Validate launch profiles and sidecars before serving. Retain the original
  campaign, workbench, analysis and batch entry points.

## 0.5.0 - 2026-11-12

- Port the shared research workflows from E3 Python app v0.23.10. Search released
  HOGs by exact run and hierarchy, align all available sequences or an explicit
  subset, and browse recorded features by member in Nightingale.
- Hand off exact unaligned inputs and sequence-bound species context from HOGs,
  retrieval, screening, alignment and audited subclusters. Keep released names
  and reviewed NCBI taxon IDs distinct.
- Review reference and column metrics, inspect pairwise identity with its exact
  comparable-residue counts, and infer FastTree from saved alignments. Export
  Newick, Auspice v2 divergence JSON and reviewed species-display mappings.
- Run stricter DIAMOND DeepClust on the app host, normal worker or configured
  SSH analysis host. Audit every assignment by exact centroid realignment,
  compare complete partitions and export the displayed network as GraphML.
- Start specific queued jobs from the app, supply a private contact for EBI
  InterProScan, and preview retention cleanup of owned job scratch.
- Cumulative upgrade from 0.3.0: includes the LoL-align, offline viewers and
  portable model, annotation and DeepClust tools from 0.4.0.

## 0.4.0 - 2026-11-11

- Add LoL-align via a capability-checked Foldseek build for explicit monomer pairs.
- Rerun original US-align/TM-align pairs in a separate directory with original model
  SHA-256 checks, original/new evidence columns, local correspondence and transforms.
- Add offline JBrowse MSA and Nightingale with the E3 v0.23.1 example, compact sizing
  and direct handoffs from selected seeds and completed jobs.
- Add an opt-in, bounded ESMFold API route, exact FASTA and portable request exports,
  and sequence-checked viewing of models made on another machine.
- Add local and optional EBI InterProScan, local eggNOG-mapper, exact residue
  coordinate validation and explicit per-protein no-hit records.
- Import portable DeepClust result Parquet files and reuse their exact FASTA.
- Add Stefan and Sabrina launcher profiles with distinct Mac ports and per-workspace
  logs, temporary files and caches. Reuse existing read-only DeepClust mounts.

## 0.3.0 - 2026-10-22

- Add a generic guided protein research workbench and a separate durable server queue.
- Integrate exact DeepClust mapping, indexed complete retrieval, global representative
  similarity searches and individually audited member-to-seed screening.
- Add bounded MAFFT alignment/conservation, interactive phylograms with FastTree,
  local Pfam HMMER scans and frozen-signature evidence checks with unknown states.
- Export exact-sequence-deduplicated expansion inputs, original-ID provenance and
  unreviewed curation templates without changing completed campaigns or assigning functions.
- Add an independent de.NBI environment, E3 profile-path import, diagnostics and a Mac
  SSH/tmux launcher using the relocated Miniforge and large data disk.
- Preserve result-only viewer launch and add workbench-only launch without a reference result.
- Add focused fixture, corruption, queue, CLI, UI, viewer and launcher tests.

- Add optional discovery-only, prevalence-ranked k-mer vocabulary selection for
  longer exact strings with balanced length budgets, deterministic tie-breaking
  and a separate raw-candidate safeguard. Preserve strict selection by default
  and log the retained counts and excluded eligible candidates.
- Add a model and alignment explorer for comparison-ranked enrichment, positional
  blue-to-red sequence and rotatable Cα views, exact-sequence model checks,
  optional provenance-bearing pocket/residue TSV overlays, and linked external
  protein/structural tools. Add searchable glossary and contextual page help.
- Make all visible app tables downloadable as TSV and Excel with column
  definitions and safe identifier formatting; export interactive plots as
  PNG, PDF and standalone HTML on demand.
- Expand coverage-first control searches until all caliper-compatible candidates
  have been considered when target blocks remain unmatched. Version the E3
  evidence rules at 1.2.0 without changing existing bounded-policy runs.
- Restrict automated-evidence associations and explainable models to target
  blocks with at least one control and controls allocated to those blocks for
  each comparison. Keep all provisional assignments in the evidence authority
  and record excluded blocks in the campaign metadata.
- Add a generic candidate-query command for frozen, held-out validated
  signatures on new proteomes or overlapping orthogroups. Assess exact k-mers
  from FASTA, combine explicit domain/structural feature calls, preserve unknown
  assessments and publish checksum-bound TSV evidence without assigning class
  probabilities.
- Project supplied query-to-reference structure alignments onto original
  discovery cluster members with frozen thresholds, tool and coverage scope;
  emit positive evidence only and keep absent retained hits unknown.
- Add a versioned, bounded coverage-first control allocation policy for new E3
  evidence proposals, with per-target and per-background matching coverage
  audits. Existing custom rules default to their original target-greedy policy.

## 0.2.0 - 2026-09-17

- Add an atomic, checksum-bound analytical checkpoint after feature association
  and explainable modelling. Unchanged resumed campaigns now reuse all 31
  canonical Parquet tables instead of repeating feature derivation and 73 E3
  comparisons when reporting or final publication was interrupted.
- Stream canonical Parquet and TSV/TSV.GZ output in bounded 50,000-row batches,
  split Parquet datasets into deterministic parts of at most one million rows,
  and use deterministic gzip, per-table and million-row progress messages,
  strict Arrow schemas and tamper-checked input authorities.
- Build the physical DuckDB directly from checkpoint Parquet tables and publish
  the same verified files, avoiding whole-table Python, pandas and Arrow copies.
- Generate formatted Excel workbooks only for manageable tables. Very large
  relations retain complete Parquet and TSV.GZ authorities plus a compact
  summary/index workbook; the 119-million-row feature relation is never
  represented as an unusable monolithic Excel workbook.
- Add bounded, parameterised feature filtering in the application with matched
  TSV and formatted-Excel downloads of up to 250,000 selected rows.
- Process human table reports one at a time, close every static figure promptly,
  aggregate the large feature table through DuckDB, and add precise progress
  logging throughout checkpointing, report creation and DuckDB construction.
- Add a self-contained HTML campaign summary covering table sizes, evidence
  coverage, comparison completion, evidence classes and the top prioritised
  signatures.

- Represent universally assessed amino-acid k-mer denominators with one shared
  immutable campaign-protein universe instead of materialising one full set per
  feature. Validation now checks large positive-membership collections without
  copying them, preserving identical association denominators while preventing
  the all-species campaign's 20.46-billion-membership allocation.
- Ignore only recognised macOS `._*` AppleDouble sidecars and `.DS_Store` files
  when verifying an evidence-label bundle, log every ignored path and continue
  to reject every other undeclared file.
- Derive the completed-E3 Snakemake `e3_memory_mb` resource from the submitted
  `--slurm-memory` request; direct execution can set the same recorded resource
  explicitly with `--memory-mb`.
- Replace structural-cluster membership's repeated full-universe scans with
  bounded edge indexes while preserving discovery components, held-out
  projection, support counts, best scores, cluster identities and deterministic
  output. Add progress logs for the formerly silent post-Foldseek stage.
- Add allocation-time Slurm scratch discovery with explicit, `SLURM_TMPDIR`,
  `TMPDIR`, node `/tmp` and persistent-work-directory fallbacks; validate real
  writability and free space, export `TMPDIR`/`TMP`/`TEMP`, record provenance,
  clean successful job scratch and retain failed-job scratch for diagnosis.
- Make both evidence-led Snakemake DAGs compatible with atomic bundle
  publication by explicitly allowing removal of the empty output directory that
  Snakemake creates before the rule command. Existing files, non-empty
  directories and symbolic links remain protected.
- Import the structural precursor's explicit `REFERENCE` diagonal rows as
  assessment-universe membership rather than invalid pairwise comparisons. The
  rows remain checksum-bound, are validated against their group summaries and
  sentinel metrics, are counted in run metadata, and never enter association or
  structural-clustering evidence.
- Cross-check imported structural universes against `aligned_accession_count`
  rather than `selected_accession_count`, because selected proteins without
  usable coordinates were never members of the structural comparison universe.
- Reconcile raw OrthoFinder group members with campaign FASTA accessions using
  exact identifiers, controlled UniProt accession/entry aliases and the
  documented single `sample@@identifier` qualifier. Ambiguous mappings fail
  closed rather than selecting one identifier silently.
- Add regression coverage for the completed-E3 prepared-accession versus raw
  OrthoFinder identifier contract used by automated smoke and evidence-led runs.

## 0.1.0 - 2026-09-11

- Establish the standalone, protein-agnostic analysis engine and read-only
  Protein Signature Explorer.
- Add an extensible E3 ubiquitin-ligase profile covering mechanistic classes,
  complex-component roles, major subclasses and explicit unresolved states.
- Add a checksum-complete published-resource adapter plus raw-layout adapters tested with
  exactly OrthoFinder 2.5.5 and OrthoFinder 3.x; raw fallback requires OrthoFinder's official
  completion-log marker and the package never launches OrthoFinder.
- Add amino-acid k-mer, domain, fold, structure-cluster and pocket-feature
  association analyses with discovery and held-out group partitions. K-mer vocabularies are
  defined only on discovery sequences and projected unchanged onto validation proteins.
- Add machine-checkable generic-feature definition/cohort provenance, explicit per-feature
  assessment universes and an audit ledger; supervised-discovery and all-data-derived
  definitions have honest controlled audit-only scopes.
- Add typed TSV/Parquet publication, a physical DuckDB, checksums, validation
  records and an immutable run manifest.
- Add deterministic Foldseek command construction and result parsing for
  optional fold-library or structure-cluster evidence, with executable/version and
  candidate-universe pre-flight checks that do not run a search; `maximum_hits` cannot
  truncate all-versus-all campaigns.
- Separate retained structure provenance from controlled analysis eligibility; low-confidence,
  confidence-unavailable and sequence-unverified AlphaFold downloads cannot enter Foldseek or
  structure features.
- Add controlled fold/comparison states, strict payload consistency, explicit comparison
  universes and coverage scopes, cluster-local predecessor pockets, and complete structural
  assessment-universe ledgers.
- Add mandatory group-aware elastic-net modelling, held-out evaluation, numeric
  SHAP explanations, and native SHAP PNG/SVG/PDF graphics for every fitted model.
- Add numbered file-first analysis reports with TSV/formatted-XLSX table pairs,
  PNG/SVG/PDF figures, a report inventory and `99_final_results` mirror.
- Add a canonical-data app page with complete, manifested TSV/XLSX downloads for all 26
  result tables, alongside PDF downloads for every app plot.
- Lock app and published OrthoFinder-resource DuckDB connections against external file,
  extension and persistent-secret access.
- Add a Python 3.12 macOS launcher smoke job and tracked secret/transient-filename gate.
- Add a checksum-verifying `protein-signatures verify` command.
- Add a review-before-run shell launcher with safe existing-config semantics and Conda
  synchronisation, a synthetic E3 example and comprehensive tests.
- Add a checksum-gated bridge and phased launcher for completed E3 end-to-end workflow runs,
  converting exact Stage 05 sequences, Stage 06 Pfam assessments and Stage 09 AlphaFold assets
  while importing Stage 09b structural evidence and refusing automatic label promotion; Stage 09
  mean pLDDT now gates model eligibility without hiding low-confidence or unassessed coordinates.
- Allow campaign initialisation to set Foldseek's complete-search hit limit explicitly.
- Accept the completed end-to-end Stage 09b aggregate `datasets` manifest while retaining
  strict cross-checks against the outer stage checksum inventory; standalone structural
  component manifests remain supported.
- Accept the predecessor's intentionally log-less reused Stage 04 OrthoFinder publication
  only when its complete stage manifest, reviewed-archive authority, exact five-file
  validation ledger and current file checksums all agree; direct raw results still require
  OrthoFinder's official completion marker.
- Preserve Stage 05 composite DeepClust cluster identifiers as bounded, TSV-safe provenance
  and serialise their review-cell collections as deterministic JSON arrays; canonical HOG,
  orthogroup and protein identifiers retain their stricter validation contracts.
- Stream only projected predecessor Parquet columns in bounded DuckDB batches and publish the
  prepared FASTA incrementally, avoiding the former whole-table and whole-FASTA duplicate
  allocations during completed-E3 preparation.
- Add validated direct Slurm submission for completed-E3 prepare, initialise, full-DAG and
  run phases, non-recursive workers, dry-run output and persistent job-specific stdout/stderr
  paths; accept scheduler allocations that safely exceed the requested CPU count.
- Add a generic Snakemake 9 workflow with explicit validation, atomic analysis and independent
  result/input verification rules; provide local and Slurm-executor profiles plus a durable,
  lock-protected Slurm controller patterned after the E3 production workflow.
- Add a completed-E3 Snakemake DAG spanning preparation, no-clobber review staging,
  checksum-bound curator approval verification, campaign initialisation, atomic analysis and
  independent final verification. The all-`UNMAPPED` template cannot be approved, and every
  populated analysis target must have its profile-resolved matched background.
- Add an isolated, fully automated software-smoke route that deterministically exercises all
  profile-default comparisons without human label review. It uses structure-eligible proteins,
  keeps whole HOG/exact-sequence/redundancy blocks exclusive to one label, checksum-binds
  synthetic labels to test-only approval and prohibits scientific interpretation.
- Make the synthetic-label generator profile-agnostic for arbitrary FASTA, custom profile,
  structure, OrthoFinder 2.5.5/3, published OrthoFinder-resource and redundancy inputs; the E3
  default covers all 73 comparisons (including F-box) through terminal targets and all 14
  profile-defined matched controls.
- Add `gawk`, the strict `nodefaults` channel, Snakemake and its Slurm executor plugin to the
  Conda environment; retain Kaleido as a pip-installed dependency for channel compatibility.
- Add generic, versioned evidence-led production labelling with trusted exact annotations,
  Pfam corroboration, conservative one-generation OrthoFinder propagation, explicit
  abstention and complete decision audits.
- Add outcome-blind control matching at joined homology/redundancy-block level by species,
  structure eligibility, length and domain complexity; exclude all target-like and upstream
  candidate proteins from the clean-control pool.
- Prevent label leakage by recording every label-defining Pfam feature and removing it from
  the confirmatory domain and SHAP input authority while retaining explicit assessment
  coverage.
- Add generic and completed-E3 Snakemake routes that stop after the evidence bundle by
  default, or run the complete provisional campaign only after an explicit acceptance flag.
- Publish label, matching, exclusion, class-coverage and unresolved-record audits as TSV,
  formatted XLSX, canonical Parquet/DuckDB tables, static figures and app downloads.
