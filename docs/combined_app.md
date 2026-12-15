# Using the combined Protein Signature Analysis app

## Pick a starting point

| Question | Where to start | Data to connect |
| --- | --- | --- |
| Which target or background class contains my protein? | Protein & Pfam | Completed signature campaign |
| Which signatures reproduce on held-out proteins? | Signature explorer, then Explainable prediction | Campaign with the relevant evidence |
| Why did a family receive its rank? | Find across results → Explain rank | E3 release with memberships and published ranks |
| Which tissues and species support a family? | Group RNA-seq or Expression | E3 expression tables |
| How do the models and pockets compare? | Protein feature browser, 3D structures & pockets or 3D alignment | E3 structures and relevant review folders |
| Which groups contain this gene? | Find a gene / protein, then Explore one cluster | Published OrthoFinder result |
| How conserved is a motif? | Protein motif conservation | OrthoFinder resource and its sequence sidecar |
| How does species coverage differ between families? | Compare clusters or Selection coverage tree | OrthoFinder groups and any reviewed taxonomy sidecars |
| How do I start a separate analysis? | Choose the appropriate Protein research workbench | A profile for the correct worker and a separate writable workspace |

**Workspace** switches between releases. **Find a task** searches all connected pages.
**Find across results** returns to your latest shared lookup. Temporary form selections
and uploads reset when switching workspaces. Save input files or export results before
switching. Jobs saved on disk remain with the corresponding worker.

## Install in a separate environment

Use Python 3.11 or 3.12. From the repository root, build the two pinned wheels once.
The Mac handover includes these wheels, so its installer skips this build.

```bash
conda create --name protein_signature_suite python=3.12 pip --yes
conda activate protein_signature_suite
bash scripts/build_suite_wheels.sh
python -m pip install --editable '.[app,dev,suite]' dist/companions/*.whl
python -m pip check
```

The builder fetches the commits listed below, uses their Git archives and applies the
small integration patches in temporary copies. If both repositories are on disk, pass
`--e3-repo /path/to/E3_project_draft --orthofinder-repo /path/to/orthofinder-results`.
Local revisions must contain the pinned commits. Existing working files are ignored.
The script still needs the Python build requirements. Keep the previous standalone
environments for their own launchers. The normal signature `app` extra works independently.

| Package | Pinned source | Local distribution |
| --- | --- | --- |
| E3 | [9e2e475](https://github.com/peterthorpe5/E3_project_draft/tree/9e2e475043df0274a1135534715a70fb170de450/e3_python_app) | 0.24.0+psa.1 |
| OrthoFinder | [aa3c4bc](https://github.com/peterthorpe5/orthofinder-results/tree/aa3c4bcc8cc75e96b9d4d54c2d57ff800d007775) | 0.13.0+psa.1 |

The apps run in one Streamlit process. The packages keep their own Python modules,
resources, read-only openers, validators and optional worker commands. Each wheel
contains its upstream licence. The local version suffix identifies the embedding
changes. E3 uses the shared Plotly 6 and Kaleido 1 renderer. Install Chrome or Chromium
on the app host to enable static Plotly exports. Set `BROWSER_PATH` to the executable
if automatic discovery fails. A standalone E3 environment may use an older renderer.

## Connect results

Start with the sources you have. Omit unused options. The `--resource` option always
means the published **signature campaign**, including the manifest and completed marker.
An E3 database or OrthoFinder resource belongs under its own option.

```bash
protein-signature-app \
  --resource "$HOME/results/signatures" \
  --e3-release "$HOME/e3_app_cache/grant_aligned_all1972_domains37_rnaseq_tpm0p5_20261208" \
  --orthofinder-resource "$HOME/results/orthofinder" \
  --address 127.0.0.1 --port 8501
```

- Add `--validate-only` to check the configured sources without starting a server.
  The server is intended for a trusted local user. Keep the loopback address.
- E3 accepts the DuckDB itself or a release root. The shortcut recognises
  `10_integrated_resource/duckdb/e3_integrated_resource.duckdb`,
  `duckdb/e3_integrated_resource.duckdb` and a database directly in the root. It looks
  for `plant_pocket_review` and `pocket_review` under
  `human_plant_structural_extension` and then under the root. Choose an explicit file
  and review paths if more than one release is present.
- For OrthoFinder, choose the output created by **orthofinder-results** or its
  `duckdb/orthofinder_results.duckdb`. Raw OrthoFinder output needs publishing first.
  Prefer the complete folder for its manifest, reports and evidence files. The launcher
  recognises a bundled `evidence/protein_sequences.parquet`.
- To attach a master Parquet, E3 workflow directory, separate expression database,
  review paths, taxonomy, sequence sidecar or research profiles, copy
  [suite.example.toml](../configs/suite.example.toml) outside Git and edit the copy.
  Relative paths are resolved against the TOML file. A tilde expands to your home
  directory. Remove unused sections. Supply a source once, in TOML or on the command line.

```bash
protein-signature-app --suite-config "$HOME/suite.toml" --validate-only
protein-signature-app --suite-config "$HOME/suite.toml" --address 127.0.0.1
```

Add `--workbench-config` for a signature workbench. E3 and OrthoFinder research settings
belong in their respective sections. Keep job directories, logs and caches outside all
published releases. Existing profiles and workers still govern job submission, SSH and
remote services. Check the data-sharing prompts before sending any sequences. Connecting
a source does not install WhatRes, model weights or local executables, launch a worker,
or supply missing measurements.

## Interpret an exact search

Enter one complete protein ID or HOG / OG ID. Results are separated by source.
The campaign returns proteins and recorded memberships. E3 reports matching group IDs
using recorded membership fields. Its own search also offers wider searches by names
and aliases. OrthoFinder uses its exact identifier and alias lookup for proteins and
returns groups with run, type and hierarchy information. Check species, accessions and
sequence identities before relating independent releases. Matching text alone cannot
establish an orthology mapping. A zero count describes this lookup only.

Choose the intended record when there are multiple matches. **Explain rank** opens
the E3 dossier for that group. **Group RNA-seq** reuses the same ID in the connected
E3 release. The OrthoFinder cluster button carries the full composite key. The shared
TSV contains the displayed rows only, with the source and release label. The first 200
records of each source are shown. Use the native pages for more detailed searches and
exports. The app preserves the recorded ranks, expression rules and campaign partitions.

When E3 is connected, **Model & alignment explorer** can pass a matching signature
model to the whole-model and residue WhatRes controls. A current AlphaFold retrieval
remains opt-in. Set `E3_WHATRES_DIR` in the environment on the app host before launch.
Pocket summaries require mapped pockets on the matching E3 model. A sequence match
alone cannot transfer those pockets. Model confidence, geometry and enrichment have
different meanings and remain separate.

## Checks before a release

Run `bash run_tests.sh` with all three packages installed. The combined tests build
a small synthetic OrthoFinder resource via its publisher and a synthetic E3 database,
then exercise navigation, lookups and the original application. The complete project
gate includes the signature analysis and workbench code. Companion code remains subject
to each upstream repository’s own tests. Recheck all routes and exports when updating
either pinned version.
