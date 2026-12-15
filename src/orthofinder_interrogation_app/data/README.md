# Focus-protein authorities

`e3_seed_catalogue.tsv` is the default, replaceable focus profile. It is the
exact 1,000-record reviewed project handover supplied on 2026-09-09, including
its seed/sequence identifiers, associated names, categories, organisms,
review states and source metadata. Its SHA-256 checksum is
`10945b7cae2212f3bc425bd80a37481c96f3194742724bdabe41c0148e73db52`.

The superseded 43,066-record list is archived in Git. To reproduce legacy analyses,
restore a copy outside this checkout and check the SHA-256 digest
`9e5ba99e751651be37e9abbaee445ef931e414c0c0ea3f70d7553eeecebcf8f7`:

```bash
git show aa3c4bcc8cc75e96b9d4d54c2d57ff800d007775:src/orthofinder_interrogation_app/data/default_e3_focus_proteins.tsv.gz > "$HOME/legacy_e3.tsv.gz"
shasum -a 256 "$HOME/legacy_e3.tsv.gz"
```

The generic OrthoFinder engine does not classify proteins as E3 ligases. It only
maps exact identifiers from the selected focus authority to the immutable
OrthoFinder membership tables. A match is evidence that a cluster contains a
listed seed, not proof that every cluster member has E3 function.

To use another project list, copy `custom_focus_proteins.template.tsv`, edit it
as UTF-8 TSV, and select it in the application or pass it with the named
`--focus-proteins` option. The required heading may be `seed_id`,
`protein_identifier` or `accession`. The optional `enabled` field accepts
true/false, yes/no or 1/0. Rich catalogue rows use explicit seed fields first
and associated metadata only as a declared fallback; this is not heuristic
annotation transfer.

## Conditional Results_Feb26 taxonomy mapping

`results_feb26_ncbi_taxonomy_mapping_20260907.tsv` is the packaged 60-label
species-to-taxonomy authority for the current study. It is byte-identical to
the provenance example under `examples/` and has SHA-256 checksum
`7d576f19355f4c44842a812a387060279bc830025b482e45d7f8942e98de7bdc`.

The application selects this mapping automatically only when the opened
resource has exactly the same 60 workflow species labels. It contains 59
`REVIEWED` decisions. `Leismania_major` remains `UNMAPPED` because its apparent
misspelling of *Leishmania major* must be confirmed against the original FASTA
provenance before it can support descendant or exclusivity claims. Any other
dataset receives a fresh label-derived review template; this file is never a
global species list.

## Arabidopsis dispersion comparison authority

`arabidopsis_dispersion_benchmarks.tsv` is the default, replaceable marker
authority for calibrated dispersion analyses. It contains 112 exact reviewed
Arabidopsis protein identifiers: 13 housekeeping-reference candidates and 99
R/NLR candidates. Its SHA-256 checksum is
`33f30fcb31966dfde4136a8140bb9db00ada078b7e0ed01da6be73301b9a8b6f`.

The housekeeping panel contains five stable-expression references drawn from
Czechowski et al. (2005) plus eight conventional core-cellular reference
candidates. The R/NLR panel is the exact intersection of the Col-0/Araport11 loci
listed in Van de Weyer et al. (2019), supplementary table S3a, with reviewed
Arabidopsis proteins in UniProt release 2026_03. Source title, DOI, table, release,
class and subclass remain attached to every marker row.

These labels define comparison panels and hypotheses; they do not assert that a
matched cluster is compact or dispersed. The pipeline tests that proposition from
the selected OrthoFinder dataset and preserves unmatched markers in a complete
audit. To use another species or panel, copy the TSV, retain its exact headings,
replace the records with reviewed protein identifiers and pass it through
`--benchmark-proteins`. The package never transfers Arabidopsis classifications to
another dataset by identifier spelling or taxonomic inference.

## RNA-seq species scope

`expression_species_scope.tsv` is the production RNA-seq inclusion authority. It contains
the 12 focal plant species recorded in the E3 project
`species_manifest_results_feb26.tsv` plus *Homo sapiens* as the requested comparison:

- *Arabidopsis thaliana*, *Brachypodium distachyon*, *Glycine max*, *Hordeum vulgare*,
  *Medicago truncatula* and *Oryza sativa*;
- *Populus trichocarpa*, *Solanum lycopersicum*, *Solanum tuberosum*, *Sorghum bicolor*,
  *Triticum aestivum* and *Zea mays*; and
- *Homo sapiens*.

This file controls only the optional Expression Atlas integration. All species in the
completed OrthoFinder run remain available to group membership, taxonomy, phylogeny,
sequence-motif and conservation analyses. A protein from a species outside this panel is
`NOT_ASSESSED` for RNA-seq; it is not a zero-expression observation and is not counted as an
identifier-mapping failure.

The Slurm wrapper uses this packaged authority by default and records the filtered manifest
in the completed resource provenance. An explicitly reviewed replacement can be supplied
through `ORTHOFINDER_EXPRESSION_SPECIES_SCOPE`; it must retain the `species_label` column.
