# OrthoFinder Results

[![Test, lint and measure coverage](https://github.com/peterthorpe5/orthofinder-results/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/peterthorpe5/orthofinder-results/actions/workflows/ci.yml)
[![Measured Python coverage](docs/coverage.svg)](#testing-and-coverage)

**Start with an OrthoFinder run and follow a protein family from membership to sequence, expression, evolutionary distance and signature evidence.** Version 0.14.0 reads existing completed resources. The database schema is still 5.

[Start the viewer](#start-the-viewer) · [Terminal N](#does-this-family-conserve-a-terminal-n) · [Reference overhangs](#is-there-a-c-terminal-extension) · [Protein signatures](#protein-signatures) · [Interpret results](#read-the-results) · [Build a resource](docs/resource_guide.md) · [Critical review](docs/code_review.md)

## Start the viewer

Choose the data you already have:

| I have… | What to open |
| --- | --- |
| A completed resource containing `run_manifest.json` and `duckdb/orthofinder_results.duckdb` | Give `--resource-dir` the outer directory. Preserve the original directory structure. |
| Only raw OrthoFinder `Results_*` files | Follow [inspect, build and validate](docs/resource_guide.md#inspect-before-running) first. Request `--include-protein-sequences` when building for conservation. |
| An older result without protein sequences | Supply `--terminal-motif-parquet` from that exact run. See [sequence sources](#sequence-sources). |
| A completed Protein Signature Analysis campaign | Use the full viewer with **both** `--resource-dir` and `--signature-resource`. These are different publications. |
| No signature campaign | All OrthoFinder pages remain available. Try the [small worked example](#protein-signatures) to learn the signature pages. |

Use Python 3.11–3.13. From a clean checkout:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e '.[app,signatures]'
```

Git is needed for the pinned signature package. Use `'.[app]'` for a lighter installation if you only need OrthoFinder. The optional research tools have their own data and executable requirements. PDF plot generation needs Chrome or Chromium available to Kaleido.

### Example: a Mac with the February resource

If the `orthofinder_014` Conda environment and the February resource are already installed, run
`./run_app.sh --motif` from the repository root. Use `./run_app.sh` for the full app or
`./run_app.sh --check` to check the data path. Both viewers include the same sequence and
RNA-seq evidence downloads. The launcher accepts `OF_RESOURCE_DIR` for a different resource.

On macOS with Python 3.12 the project selects the Biopython 1.86 wheel. If an existing
environment reports `duplicate LC_RPATH` while importing `Bio.Align`, `Bio.PDB` or
`Bio.Nexus`, run these commands in that environment from the repository root:

```bash
python -m pip install --only-binary=:all: --no-cache-dir --force-reinstall --no-deps "biopython==1.86"
python -m pip check
python -m pytest -q tests/test_maintenance.py::test_biopython_extensions
```

The last command loads the native extensions; checking package versions alone cannot
detect this failure. The error occurs before the viewer opens your resource.

Set the path once. To check your installation without starting Streamlit:

```bash
ROOT="$HOME/orthofinder_results_sequence_sidecars"
RESOURCE_DIR="$ROOT/results_feb26_motif_expression_v0_11_4"
APP_LOG_DIR="$HOME/orthofinder_results_app_logs"
mkdir -p "$APP_LOG_DIR"
orthofinder-motif-conservation-app --resource-dir "$RESOURCE_DIR" --validate-only
```

For a meeting, start the focused viewer. Open [localhost:8522](http://localhost:8522) if a browser does not open automatically.

```bash
orthofinder-motif-conservation-app \
  --resource-dir "$RESOURCE_DIR" \
  --server-port 8522 \
  --log-file "$APP_LOG_DIR/conservation.log"
```

Stop it with **Ctrl+C** before reusing that port. The full app runs the identical conservation query and adds search, trees, comparisons, workbenches and campaigns:

```bash
orthofinder-interrogation-app \
  --resource-dir "$RESOURCE_DIR" \
  --server-port 8522 \
  --log-file "$APP_LOG_DIR/interrogation.log"
```

The viewer version can be newer than the data. The version embedded in the folder name describes the original publication. Keep caches, logs, job workspaces and new campaigns outside that folder. Use the [de.NBI guide](docs/denbi.md) for a server installation and SSH tunnel.

### Sequence sources

The February motif/expression publication includes protein sequences. For an older schema-4 run **without** embedded sequences, add a matching sidecar:

```bash
orthofinder-motif-conservation-app \
  --resource-dir "$ROOT/results_feb26_dispersion_benchmark_v0_9_0" \
  --terminal-motif-parquet "$ROOT/results_feb26_terminal_motif_sequences_v0_10_1.parquet" \
  --server-port 8522
```

An explicit Parquet file takes precedence over a bundled `evidence/protein_sequences.parquet` and then the embedded `protein_sequences` relation. A missing explicit path is an error; remove the flag to use the resource's own evidence. Check the supplied SHA-256 against `shasum -a 256 "$SIDECAR"` after setting `SIDECAR` to the local file. Matching column names cannot prove a sidecar came from the right run. The build log and checksum file are for provenance. The viewer does not need them at launch.

## How the workflow fits together

```mermaid
flowchart TD
  R["Raw OrthoFinder run"] --> B["Inspect and publish"]
  F["FASTA, taxonomy and optional expression"] --> B
  B --> D["Completed DuckDB resource"]
  D --> H["Choose authority, node and group"]
  H --> C["Measure conservation"]
  H --> T["Inspect trees and distances"]
  C --> E["Inspect proteins and RNA-seq"]
  H --> W["Transfer a complete HOG"]
  W --> J["Independent family workspace"]
  P["Curated campaign inputs"] --> A["Run signature analysis"]
  D -->|"Optional orthology"| A
  A --> S["Verify signature result"]
  S --> V["Explore evidence and models"]
  V --> J
```

The key for a HOG is **run + group type + species-tree node + group ID**. A root HOG at N0 and a descendant HOG at N1 can share proteins. Do not add their counts or assume that similar labels define identical families. Legacy orthogroups are a separate, flat authority. The app reads the complete database; the offline HTML report is a bounded preview.

## Does this family conserve a terminal N?

1. Choose **Check C-terminal N** on Summary or open the focused viewer. Leave regex off, the suffix set to `N` and the group authority at **HOG / N0** for a first pass.
2. Choose the primary lineage or exact species. Check which species have usable sequences. With reviewed taxonomy, only reviewed descendants enter the primary set. Without matching taxonomy, use exact labels. An empty primary selection is an error.
3. Set independent thresholds. Defaults: at least **two proteins**, **two assessed species**, **80% of assessed primary proteins** and **80% of assessed primary species**. A species qualifies for the numerator if **any** of its assessed paralogues matches.
4. Use required species for individual checks, required clades for at least one matching descendant **per clade**, and excluded clades to reject groups with a matching descendant. These controls examine the whole sampled group. They do not add species to the primary denominator. If an excluded clade is poorly sampled, absence of a match is weak evidence.
5. **Motif candidates** ranks qualifying groups. Compare the displayed count with the total before interpreting a plot or export. **Taxonomic conservation** shows the species matrix. **Protein & group explorer** shows individual IDs, descriptions, matched text, terminal residues and FASTA. Use **RNA-seq explorer** to inspect transcript evidence where available.

```mermaid
flowchart TD
  A["Distinct species and protein within a group"] --> B{"Usable sequence?"}
  B -->|"No"| M["Unavailable: report separately"]
  B -->|"Yes"| S["Normalise and apply search"]
  S --> Q["Evaluate required and excluded taxa"]
  S --> P{"In primary set?"}
  P -->|"Yes"| F["Count assessed proteins and matches"]
  P -->|"Yes"| G["Count assessed species and species with a hit"]
  P -->|"No"| O["Retain as comparison evidence"]
  F --> T["Apply both thresholds and minima"]
  G --> T
  Q --> T
  T --> L["Rank all passing groups"]
  L --> V["Preview selected groups"]
  L --> D["Export all or a rank range"]
```

### Check the proteins behind each result

In **Motif candidates**, select a row under **Qualifying groups**. Compare the last 20 residues with the matched text. Turn on **Only non-matches and unavailable proteins** to investigate exceptions or **Show full sequences** to check the entire protein. If the table stops before the rank you need, clear the selection and enter that rank below the table.

**Download evidence** includes **all passing groups** by default, even when **Maximum groups** limits the screen. The ZIP includes the ranked groups, per-species counts, individual protein calls and full sequences (TSV and FASTA), plus the search settings. For large exports you can specify an inclusive rank range. The separate **Displayed groups** buttons export just the visible summary.

When expression is available, select **Show RNA-seq values for the whole group** to inspect individual measurements. The ZIP includes one context table per unit by default. A measured zero is retained. A missing value or mixed-unit median stays blank. Join the protein and expression tables by **group, species and protein ID**, never protein ID alone. See the [file and interpretation guide](docs/motif_expression.md#audit-a-motif-search).

### Worked example

| Species | Protein calls | Assessed | Match |
| --- | --- | ---: | ---: |
| A | `…AAN`, `…TTN` | 2 | 2 |
| B | `…KQN`, `…NRS` | 2 | 1 |
| C | `…PAN`, unavailable | 1 | 1 |

The primary protein fraction is **4/5 = 80%**, the primary species fraction is **3/3 = 100%**, and sequence coverage is **5/6 = 83.3%**. This group passes at 80%, including equality. With 81% required for proteins it fails. If both proteins in B lacked the motif, A and C could still match but species breadth would fall to 2/3. A group represented in only two of 60 species can score 100% on both fractions. Raise the minimum species count when breadth matters.

### Which pattern should I enter?

| Setting | Example | Meaning |
| --- | --- | --- |
| Exact (default) | `N` | Final residue must be asparagine. `NRS` fails. |
| Exact | `GG` | The last two residues must both be glycine. |
| Regex → C-terminus only | `[NQ]` | Either N or Q as the last residue. |
| Regex → C-terminus only | `N\|GS` | Either suffix; both alternatives are anchored. |
| Regex → Anywhere | `N[^P][ST]` | An N, a non-P residue, then S or T at any position. This can be internal. |

Exact mode accepts 1–100 canonical residues, normalising case. Regex is opt-in. Check the **location**: the first radio option is anywhere. Use uppercase letters for DuckDB RE2. The app evaluates the complete expression, rejects unsupported constructs and patterns that match the empty string, and shows the first match in anywhere mode. No lookbehind or backreferences. Leading/trailing spaces and terminal stop markers are stripped from sequences. Missing or stop-only entries are unavailable, not failed matches.

The [actual query](src/orthofinder_interrogation_app/terminal_motif.py) deduplicates membership by group, species and protein at one run/node, joins sequences by **species and protein**, and uses `ends_with(clean_sequence, ?)` or `regexp_matches(clean_sequence, ?)`. Percentages use unrounded ratios. The [page](src/orthofinder_interrogation_app/terminal_motif_page.py) passes the selected taxa and both thresholds to that query.

### Is there a C-terminal extension?

In **Protein & group explorer**, choose a HOG and inspect the final 20 amino acids alongside **Matches search**. Turn on **Compare C-terminal extensions against a reference**, choose a well-supported reference protein and set a tail length (1–200). Filter proteins if the alignment budget is exceeded. The reference can stay fixed while the comparison set changes. Export the evidence table with the reference and protein IDs.

- **Overhang** means query residues follow the residue paired to the reference's final residue. For reference `MALWQEN` and query `MALWQENPG` the overhang is `PG`, length 2. The query fails exact `N`.
- **Flush end** means zero trailing residues. An internal insertion can increase length while leaving the end flush.
- **Reference end unpaired**, **Ambiguous alignment**, **Unsupported residues** or **No sequence** leave the length unknown. Do not replace a blank with zero.

[Implementation](src/orthofinder_interrogation_app/extensions.py): global pairwise alignment, BLOSUM62, gap open −10, extension −0.5. More than 32 optimal paths, or inconsistent terminal placements, produce an ambiguous call. The interactive budget is 8 million reference-by-query residue pairs per selection. This is a reference-relative observation; check transcript completeness, isoform selection, orthology and the alignment before claiming an evolutionary gain. It never changes the motif statistics.

## Protein signatures

The [integration guide](docs/protein_signatures.md) covers the 12 native views, job arguments, workbench, external tools and interpretation. The integration uses a [pinned release of Protein Signature Analysis](https://github.com/peterthorpe5/protein-signature-analysis/tree/b7822f13d2b9db910a2ea95e300f33baeb614ece). Its reviewed labels and evidence remain separate from the currently open OrthoFinder run.

Run this small **synthetic example** once in a new output directory. Use the same shell variables as above. Copy the inputs outside the checkout so the analysis cache stays with the example.

```bash
DEMO="$(mktemp -d "$HOME/signature_demo.XXXXXXXX")"
cp -R examples/signature_demo "$DEMO/inputs"
orthofinder-signatures validate --config "$DEMO/inputs/campaign.yaml"
orthofinder-signatures run-all --config "$DEMO/inputs/campaign.yaml" \
  --output-dir "$DEMO/result" --threads 2
orthofinder-signatures verify --resource "$DEMO/result"
orthofinder-interrogation-app --resource-dir "$RESOURCE_DIR" \
  --signature-resource "$DEMO/result" --server-port 8522
```

Go to **Protein signatures → Signature view**. Start with **Data quality & provenance**, then **Signature explorer**. For real data replace `"$DEMO/result"` with the completed campaign. To analyse a HOG directly, configure the separate [family workbench](docs/protein_signatures.md#transfer-a-complete-hog) instead. You can run family jobs without a completed campaign.

## Read the results

| Question | Where to look | Interpretation and next check |
| --- | --- | --- |
| Which groups contain my gene? | Find a gene / protein → Explore one cluster | Check species and exact ID first. Aliases can be ambiguous. A HOG can contain paralogues; one match does not imply 1:1 orthology. |
| Is this an E3 family? | Focus protein clusters | A hit means a seed is present. Check which member matched, the organism and review status. Other members do not inherit the seed's function. Use [your own catalogue](src/orthofinder_interrogation_app/data/README.md) for another question. |
| Is a motif broadly conserved? | Protein motif conservation | Compare protein fraction, species fraction, species count and missingness together. Inspect non-matches and the actual tails. Conservation is not evidence of binding, ubiquitination or degradation. |
| Is there transcript support? | RNA-seq explorer | Inspect mapping status before abundance. The February panel covers 12 plants and human. Outside the panel, ambiguous mappings and absent records are unknown. A measured zero is different. Compare compatible units and experiments; RNA abundance does not establish protein abundance. |
| Are the sequences unusually divergent? | Calibrated dispersion → Compare clusters | Branch-length distance sums the path between two leaves. Median describes central divergence; SD describes heterogeneity. Compare the same statistic with matched controls. Pairwise distances share proteins; the group is the replicate. See [benchmark assumptions](docs/dispersion_benchmark.md). |
| What does the plot show? | Explore one cluster | The phylogram uses branch lengths. A network shows selected links and a 2D projection can distort distances. Check stress and the distance table. Missing distances are not zeros. |
| Where are the gaps? | Taxonomic search → Selection coverage tree | Distinguish sampled absence, unresolved labels and unsampled taxa. The [reviewed February map](src/orthofinder_interrogation_app/data/results_feb26_ncbi_taxonomy_mapping_20260907.tsv) covers 60 workflow labels, 59 reviewed. |
| Can I take this further? | Protein research workbench or Protein signatures | The first uses the [OrthoFinder worker](docs/workbench_user_guide.md). The second uses the signature campaign viewer and its own worker. Keep their TOML profiles, queues and workspaces separate. |

For a reproducible motif result, keep the evidence ZIP with its `search.json`. This records the run, group authority, node, primary and comparison species, pattern, mode, thresholds and ranks. The separate Protein & group explorer downloads follow the selected member filters. Downloadable plots require a local browser for PDF rendering.

## Troubleshooting

| Symptom | First check |
| --- | --- |
| Missing resource or sidecar | Run `ls -lh "$RESOURCE_DIR/duckdb/orthofinder_results.duckdb"`. Quote the path on one line. When copying with rsync, write the destination as `"$ROOT/"`, without a backslash before its space separator. |
| No results | Confirm the node and search location. Relax one threshold at a time; inspect missing sequences and excluded lineages. At the same settings, compare exact N with terminal regex `N$`. |
| No expression view | Confirm the resource includes expression tables. A sequence sidecar alone cannot supply expression data. See [motif and RNA-seq](docs/motif_expression.md). |
| An optional tool is missing | Check the matching workbench's diagnostics. Use a separate worker for queued jobs. The core viewer does not require a DeepClust database. |
| A port is busy | Stop the old viewer or choose a different `--server-port`. Omitting the flag lets the launcher find an available port. |
| The CLI differs from this guide | Run `which orthofinder-interrogation-app` and `python -m pip show orthofinder-results` in the environment you installed into. |
| A query is slow | Start with N0. Results are ranked after filtering; lowering the display limit reduces rendering cost but does not eliminate the sequence scan. |

## Testing and coverage

The **coverage badge is a measured snapshot** of the Python packages at release time. The adjacent CI badge reflects the latest run on `main`. Open a run for measured statements and branch outcomes per Python version. The gate requires **≥95.01% combined coverage**, calculated as (covered statements + taken branch outcomes) / (statements + branch outcomes). This is not a promise that every module, branch or third-party dependency exceeds 95%.

```bash
python -m pip install -e '.[app,dev,signatures]'
./run_tests.sh
python scripts/coverage_badge.py --report coverage.json --badge docs/coverage.svg
```

Refresh the badge after a successful release run. Commit the small SVG, not generated reports, caches or campaign data. Integration tests build a synthetic campaign; scheduler tests require Bash, rsync and a SHA-256 utility. CI also runs the Node test. See [critical evaluation](docs/code_review.md), [release history](CHANGELOG.md), [migration provenance](MIGRATION_PROVENANCE.md) and [licence](LICENSE).

### If GitHub cannot allocate a Mac

Pushes and pull requests normally use Apple Silicon (`macos-latest`). If GitHub reports
a runner capacity problem **before the first step starts**, open **Actions → CI →
Run workflow**, select the same branch and choose `macos-26-intel`. This starts a new
run with all three Linux jobs and the same native module, conservation and launcher
checks on an Intel Mac. It does not verify Apple Silicon or change the earlier run.

For a prolonged shortage, set the Actions repository variable `CI_MACOS_RUNNER` to
`macos-26-intel` for subsequent pushes and pull requests. Delete the variable to
restore the default. A manual choice takes precedence. If a test actually fails,
inspect its log on the affected architecture.
