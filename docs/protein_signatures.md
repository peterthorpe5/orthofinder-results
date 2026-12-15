# Protein signatures inside OrthoFinder

[Viewer setup and example](../README.md#protein-signatures) · [Upstream code and reference](https://github.com/peterthorpe5/protein-signature-analysis/tree/b7822f13d2b9db910a2ea95e300f33baeb614ece)

The full viewer hosts the native Protein Signature Analysis 0.5.0 pages. The optional `signatures` extra installs that exact Git revision, including its data profiles, viewer assets, workbench and command-line tools. This avoids maintaining two copies of the statistical engine. The OrthoFinder **Protein research workbench** predates this integration and still uses its original profile and queue.

Choose **Protein signatures** in the sidebar and then **Signature view**. The selected campaign ID and OrthoFinder run are deliberately shown separately. A result produced on one protein universe does not become evidence for a different one just because it is displayed next to it.

| View | How to use it |
| --- | --- |
| Overview | Check the campaign, classes, data availability and comparison counts. |
| Signature explorer | Choose a comparison and feature type. Read the target and background denominators before comparing frequencies or associations. |
| Explainable prediction | Inspect evaluation splits and metrics before interpreting feature importance or SHAP contributions. |
| Protein & Pfam | Inspect which assayed proteins actually carry a feature and where domains occur. |
| Classes & roles | Check label status, evidence and component roles. Unknown is not a reviewed negative. |
| Structures & folds | Check structure availability, reliability, alignment coverage and similarity together. |
| Model & alignment explorer | Inspect the individual models and aligned region behind an apparent hit. |
| Orthology & partitions | Check the run, node, group and train/test partition, including whether related proteins span partitions. |
| Protein research workbench | Select seeds, retrieve families, analyse sequences, use research tools and review jobs. Requires a signature profile for execution. |
| Canonical data & downloads | Export the actual filtered tables and check source identifiers. |
| Data quality & provenance | Inspect missing input types, release versions and warnings before drawing conclusions. |
| Glossary & help | Open the upstream definitions and contextual help. |

## Transfer a complete HOG

Create a signature workbench profile. Use an **absolute** path outside the two publications and outside any existing workbench. A minimal profile lets you check the handover even without external databases:

```toml
workspace = "/absolute/path/to/signature_jobs"
```

Use the same profile for the viewer and worker. Replace paths below; set `RESOURCE_DIR` as in the [quick start](../README.md#start-the-viewer).

```bash
PROFILE="$HOME/signature_workbench.toml"
protein-signature-workbench --config "$PROFILE" --action doctor
orthofinder-interrogation-app --resource-dir "$RESOURCE_DIR" \
  --signature-workbench-config "$PROFILE" --server-port 8522
```

In a second terminal with the same environment active:

```bash
protein-signature-workbench --config "$HOME/signature_workbench.toml" --action worker
```

1. In **Protein motif conservation → Protein & group explorer**, choose a group. **Open complete HOG in Protein signatures** transfers its node and ID. Alternatively, use **Find groups → Preview selected group membership** or enter the exact node and HOG in **Protein signatures → Use an OrthoFinder HOG**.
2. **Use as discovery seeds** starts at *Find families*. **Analyse the complete family** starts at *Analyse family*. The latter uses your HOG, not an expanded nearest-neighbour set. No worker job is submitted just by selecting a HOG.
3. Review the source and settings, then submit your chosen job. Check **Jobs & results** for the output, diagnostics and downstream tools. The snapshot pairs the FASTA with a TSV of exact run/node/group, original species, reviewed metadata where available and sequence SHA-256.
4. For a subset, explicitly export the filtered FASTA from the motif page and use it as a new input. The automatic route transfers **all** members or fails. It rejects missing sequences, ambiguous cross-species IDs, incomplete queries and oversized inputs. The automatic route requires a HOG, not a flat legacy orthogroup.

Use `protein-signature-workbench --help` for the native profile, discovery, local or remote retrieval, queue, recovery, structure and subcluster commands. A worker needs the configured external tools for its task, for example DIAMOND/DeepClust, MAFFT, FastTree, InterProScan or structural search software. A profile alone does not install them. Keep the normal OrthoFinder `--research-config` and `orthofinder-protein-workbench` for the original workbench.

## Create or interrogate a campaign

`orthofinder-signatures` forwards the native campaign parser and execution paths, including their named arguments. Use it in place of `protein-signatures` when working with a schema-5 OrthoFinder publication. The upstream reader recognises schemas 3–4. The wrapper admits 5 only in the command process and retains the native checks on completeness, checksums, required relations, database schema and run ID. The dependency is not modified on disk.

| Task | Commands |
| --- | --- |
| Prepare and curate | `prepare-catalogue`, `prepare-e3-workflow`, `describe-profile`, `initialise` |
| Build or audit labels | `create-evidence-labels`, `verify-evidence-labels`; `create-automated-test-labels` is for software checks only |
| Run and verify | `validate`, `run-all` (including `--resume`), `verify` |
| Apply frozen evidence | `query-signatures` for new sequences or groups; `project-structural-signatures` for external structural alignments |
| Orchestrate review | Use `orthofinder-signatures --help` for all E3 preparation, stage, approval, verification, initialisation and workflow marker commands. Explicit review steps remain explicit. |

For a new study supply the FASTA and label assignments for the actual target and background. To use OrthoFinder partitions, configure the same FASTA identifiers in the campaign YAML:

```yaml
inputs:
  orthofinder:
    resource_dir: /absolute/path/to/completed/resource
    results_dir: null
    group_type: HOG
    hierarchy_node: N0
    run_id: ""
```

Merge this block into the existing `inputs` mapping. Do not replace your other inputs. Add the exact `run_id` if you need an explicit identity check. The bundled demo does not share IDs with your real run. The [upstream guide](https://github.com/peterthorpe5/protein-signature-analysis/blob/b7822f13d2b9db910a2ea95e300f33baeb614ece/README.md) documents custom profiles, source formats, the Snakemake DAG and Slurm launchers. Those orchestration files live in the upstream checkout, outside the Python wheel.

## Run approved commands from the viewer

Use `--signature-jobs /absolute/path/to/jobs.toml` on the full launcher. A minimal file is:

```toml
[jobs]
"Describe the E3 profile" = ["describe-profile", "--profile", "e3"]
"Validate campaign" = ["validate", "--config", "/work/study/campaign.yaml"]
"Build campaign" = ["run-all", "--config", "/work/study/campaign.yaml", "--output-dir", "/work/results/study", "--threads", "4"]
"Verify result" = ["verify", "--resource", "/work/results/study"]
```

Replace the example paths before use. The launcher checks the argument lists with the pinned parser and freezes them at startup. Open **Run a signature campaign or query**, inspect the exact command and press **Run configured job**. The app starts a separate process, waits for it and displays the exit status and last 16 KiB of diagnostics. No shell expansion is used. Use absolute paths in the TOML, and keep all output paths and caches outside existing resources. Use the CLI or cluster scheduler for lengthy work. Relaunch with `--signature-resource` after verifying a new result.

## Interpret a signal

Start with support: how many eligible proteins in each class were assayed? A frequent feature can also be frequent in controls. Read the direction of enrichment, effect size, adjusted significance and held-out agreement. Check whether a feature defined the class labels in the first place. Inspect homologous partitions and imbalance before trusting a high classifier score. SHAP describes a model's contribution relative to a baseline, not a biological mechanism. Missing structures, failed alignments and unavailable annotations are unknowns.

The six small synthetic inputs in [signature_demo](../examples/signature_demo) come from the pinned revision's `examples/minimal_e3` under its [MIT licence](../examples/signature_demo/LICENSE). Tests build the result in a temporary folder. No campaign result is distributed.
