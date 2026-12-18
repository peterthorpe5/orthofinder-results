"""Download the sequence evidence behind a ranked motif search, including hidden groups."""

from __future__ import annotations

import csv
import json
import logging
import re
from collections.abc import Iterator, Mapping
from io import TextIOWrapper
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, TextIO
from urllib.parse import quote
from zipfile import ZIP_DEFLATED, ZipFile

import duckdb

from orthofinder_results import __version__
from orthofinder_results.errors import InputValidationError

from .expression import BoundedExpressionRows, expression_available, expression_dimensions
from .resource import connect_read_only
from .terminal_motif import MotifQuery, _member_statement, _selected_membership, _summary_statement

_LOGGER = logging.getLogger(__name__)
_BATCH_SIZE = 2048
_CONTEXT_PREVIEW = 2000
_INVALID_FASTA = re.compile(r"[\s>\x00-\x1f\x7f]")
_RNA_FIELDS = (
    "rna_mapping_status",
    "rna_evidence_status",
    "rna_gene_ids",
    "rna_gene_names",
    "rna_contexts",
    "rna_units",
    "rna_median",
)
_PROTEIN_FIELDS = (
    "group_id",
    "species_label",
    "member_id",
    "internal_id",
    "primary_species",
    "in_protein_denominator",
    "call",
    "sequence_length",
    "terminal_residue",
    "c_terminal_20_aa",
    "matched_sequence",
    "sequence_flags",
    "fasta_id",
    "source_fasta",
    "raw_header",
    "sequence",
)
_SPECIES_FIELDS = (
    "group_id",
    "species_label",
    "primary_species",
    "members",
    "assessed",
    "matching",
    "non_matching",
    "unavailable",
    "mixed_calls",
    "match_fraction",
)


def evidence_call(*, row: Mapping[str, Any]) -> str:
    """Distinguish absent sequence evidence from an assessed non-match.

    Args:
        row: A member classified by the motif query.

    Returns:
        A three-state call, independent of the primary species selection.
    """
    if not row["sequence_available"]:
        return "Unavailable"
    return "Match" if row["motif_match"] else "No match"


def sequence_flags(*, sequence: str) -> str:
    """Identify termini and internal stops that merit a manual check.

    Args:
        sequence: The cleaned protein, or an empty string for missing evidence.

    Returns:
        Semicolon-separated observations. These never change the motif call.
    """
    flags = []
    if "*" in sequence:
        flags.append("Internal stop")
    if sequence.endswith("X"):
        flags.append("Terminal X")
    return "; ".join(flags)


def _rows(*, cursor: duckdb.DuckDBPyConnection) -> Iterator[dict[str, Any]]:
    """Read a query in bounded batches without collecting the proteome in Python.

    Args:
        cursor: Executed DuckDB query with named columns.

    Yields:
        One record at a time in SQL result order.
    """
    fields = [item[0] for item in cursor.description]
    while batch := cursor.fetchmany(_BATCH_SIZE):
        for values in batch:
            yield dict(zip(fields, values, strict=True))


def _write_protein(*, row: Mapping[str, Any], primary: bool, fasta: TextIO) -> dict[str, Any]:
    """Write an available protein and prepare its corresponding TSV row.

    Args:
        row: Species-scoped group membership with its complete sequence call.
        primary: Whether this species belongs to the primary selection.
        fasta: Open text stream for the combined FASTA.

    Returns:
        A record keyed to the FASTA identifier, left blank for unavailable sequences.
    """
    sequence = row["sequence"] or ""
    call = evidence_call(row=row)
    fasta_id = ""
    if row["sequence_available"]:
        if _INVALID_FASTA.search(sequence):
            raise InputValidationError(
                f"Invalid FASTA sequence for {row['species_label']} / {row['member_id']}."
            )
        fasta_id = "|".join(
            quote(str(row[key]), safe="") for key in ("group_id", "species_label", "member_id")
        )
        fasta.write(f">{fasta_id} call={call.replace(' ', '_')} primary={int(primary)}\n")
        for index in range(0, len(sequence), 80):
            fasta.write(sequence[index : index + 80] + "\n")
    return {
        "group_id": row["group_id"],
        "species_label": row["species_label"],
        "member_id": row["member_id"],
        "internal_id": row["internal_id"],
        "primary_species": primary,
        "in_protein_denominator": primary and row["sequence_available"],
        "call": call,
        "sequence_length": row["sequence_length"],
        "terminal_residue": sequence[-1:],
        "c_terminal_20_aa": sequence[-20:],
        "matched_sequence": row["matched_sequence"],
        "sequence_flags": sequence_flags(sequence=sequence),
        "fasta_id": fasta_id,
        "source_fasta": row["source_fasta"],
        "raw_header": row["raw_header"],
        "sequence": sequence,
        **{key: row[key] for key in _RNA_FIELDS if key in row},
    }


def _write_members(
    *, connection: duckdb.DuckDBPyConnection, query: MotifQuery, directory: Path
) -> tuple[int, int, int]:
    """Write one member stream plus species totals, including mixed paralogue calls.

    Args:
        connection: Private read-only connection containing the temporary group selection.
        query: Same search used for the summary.
        directory: Private staging directory, removed on success or failure.

    Returns:
        Numbers of members, assessed proteins and matches, across all sampled species.
    """
    primary = set(query.primary_species())
    statement, parameters = _member_statement(query=query, group_id=None)
    rows = _rows(cursor=connection.execute(statement, parameters))
    totals = [0, 0, 0]
    with (
        (directory / "proteins.tsv").open("w", encoding="utf-8", newline="") as proteins,
        (directory / "species.tsv").open("w", encoding="utf-8", newline="") as species,
        (directory / "proteins.fasta").open("w", encoding="utf-8", newline="") as fasta,
    ):
        fields = _PROTEIN_FIELDS
        if expression_available(resource=query.resource):
            fields += _RNA_FIELDS
        protein_writer = csv.DictWriter(
            proteins, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        protein_writer.writeheader()
        species_writer = csv.writer(species, delimiter="\t", lineterminator="\n")
        species_writer.writerow(_SPECIES_FIELDS)
        for (group, label), members in groupby(
            rows, key=lambda row: (row["group_id"], row["species_label"])
        ):
            focal = label in primary
            count = assessed = matches = 0
            for member in members:
                protein_writer.writerow(_write_protein(row=member, primary=focal, fasta=fasta))
                count += 1
                assessed += int(member["sequence_available"])
                matches += int(member["motif_match"])
            species_writer.writerow(
                (
                    group,
                    label,
                    focal,
                    count,
                    assessed,
                    matches,
                    assessed - matches,
                    count - assessed,
                    0 < matches < assessed,
                    matches / assessed if assessed else None,
                )
            )
            totals[0] += count
            totals[1] += assessed
            totals[2] += matches
    return totals[0], totals[1], totals[2]


def _write_groups(
    *,
    connection: duckdb.DuckDBPyConnection,
    query: MotifQuery,
    directory: Path,
    total_groups: int,
    first_rank: int,
    last_rank: int,
) -> tuple[int, int, int]:
    """Freeze passing groups once, checking their count against the displayed search.

    Args:
        connection: Private connection with the published database opened read-only.
        query: Biological criteria shared with the results table.
        directory: Private destination for the summary.
        total_groups: Expected number passing before the display limit.
        first_rank: First rank requested, counting from one.
        last_rank: Final rank requested, inclusive.

    Returns:
        Expected member, sequence and match totals for the requested range.
    """
    statement, bindings = _summary_statement(query=query)
    connection.execute(
        "CREATE TEMP TABLE motif_hits AS " + statement + " LIMIT ? OFFSET ?",
        [*bindings, last_rank - first_rank + 1, first_rank - 1],
    )
    count, total, members, assessed, matching = connection.execute(
        "SELECT count(*), max(qualifying_group_count), sum(total_member_count),"
        " sum(sequence_count), sum(matching_sequence_count) FROM motif_hits"
    ).fetchone()
    if total != total_groups or count != last_rank - first_rank + 1:
        raise InputValidationError("The qualifying groups changed. Refresh the search and retry.")
    cursor = connection.execute("SELECT * FROM motif_hits ORDER BY group_rank")
    with (directory / "groups.tsv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow([item[0] for item in cursor.description])
        while batch := cursor.fetchmany(_BATCH_SIZE):
            writer.writerows(batch)
    return members, assessed, matching


def _rna_contexts(
    *, connection: duckdb.DuckDBPyConnection, query: MotifQuery, group_id: str | None, unit: str
) -> duckdb.DuckDBPyConnection:
    """Read underlying values only for unique species-scoped gene mappings.

    Args:
        connection: Read-only connection, with motif_hits during export.
        query: Selected run, membership system and node.
        group_id: Exact group for a bounded preview, or None for all export ranks.
        unit: One exact expression unit from the resource.

    Returns:
        Executed cursor for one unit, retaining the original context and provenance.
    """
    membership, parameters = _selected_membership(query=query, group_id=group_id)
    limit = ""
    if group_id is not None:
        limit = (
            " ORDER BY e.species_label, e.member_id, e.experiment_accession,"
            f" e.expression_context, e.sample_or_condition LIMIT {_CONTEXT_PREVIEW + 1}"
        )
    return connection.execute(
        f"WITH membership AS ({membership}) SELECT m.group_id, e.* FROM membership m"
        " JOIN expression_member_mapping a USING (run_id, species_label, member_id)"
        " JOIN expression_context e USING (run_id, species_label, member_id)"
        " WHERE a.mapping_status = 'MAPPED_UNIQUE' AND a.matched_gene_ids = e.gene_id"
        f" AND e.expression_unit = ?{limit}",
        [*parameters, unit],
    )


def preview_rna_values(*, query: MotifQuery, group_id: str, unit: str) -> BoundedExpressionRows:
    """Show context-level measurements for one qualifying group without pooling units.

    Args:
        query: Active motif search definition.
        group_id: Selected group label at this node.
        unit: One exact unit, such as TPM or FPKM.

    Returns:
        Original values, metadata and a flag if more contexts exist than shown.
    """
    try:
        with connect_read_only(database_path=query.resource.database_path) as connection:
            cursor = _rna_contexts(connection=connection, query=query, group_id=group_id, unit=unit)
            rows = tuple(_rows(cursor=cursor))
    except duckdb.Error as error:
        raise InputValidationError(f"Could not read RNA-seq values: {error}") from error
    return BoundedExpressionRows(
        rows=rows[:_CONTEXT_PREVIEW],
        truncated=len(rows) > _CONTEXT_PREVIEW,
        maximum_rows=_CONTEXT_PREVIEW,
    )


def _archive_rna_values(
    *, archive: ZipFile, connection: duckdb.DuckDBPyConnection, query: MotifQuery
) -> dict[str, int]:
    """Stream the original Atlas contexts directly into separate TSVs by unit.

    Args:
        archive: Open ZIP containing the sequence evidence.
        connection: Private connection holding the selected group IDs.
        query: Run, grouping system and hierarchy node for the selected members.

    Returns:
        Numbers of exported observations per unit, excluding header rows.
    """
    counts = {}
    for unit in expression_dimensions(resource=query.resource)["units"]:
        cursor = _rna_contexts(connection=connection, query=query, group_id=None, unit=unit)
        name = f"rna_seq_{quote(unit, safe='')}.tsv"
        counts[unit] = 0
        with (
            archive.open(name, "w", force_zip64=True) as binary,
            TextIOWrapper(binary, encoding="utf-8", newline="") as output,
        ):
            writer = csv.writer(output, delimiter="\t", lineterminator="\n")
            writer.writerow([item[0] for item in cursor.description])
            while batch := cursor.fetchmany(_BATCH_SIZE):
                writer.writerows(batch)
                counts[unit] += len(batch)
    return counts


def motif_evidence_zip(
    *,
    query: MotifQuery,
    total_groups: int,
    first_rank: int = 1,
    last_rank: int | None = None,
    include_rna_values: bool = True,
) -> bytes:
    """Prepare a self-contained audit of every passing group or an explicit rank range.

    Args:
        query: Search definition used to obtain the screen results.
        total_groups: Qualifying population before the display cap.
        first_rank: One-based first group to include.
        last_rank: Inclusive final group; omitted means through the final hit.
        include_rna_values: Include every available context, in a separate TSV per unit.

    Returns:
        A ZIP containing group, species and protein TSVs, FASTA and search settings.

    Raises:
        InputValidationError: Invalid range, changed data, unsafe sequence or failed export.
    """
    end = total_groups if last_rank is None else last_rank
    if not 1 <= first_rank <= end <= total_groups:
        raise InputValidationError("Choose a valid rank range within the qualifying groups.")
    _LOGGER.info(
        "Preparing motif evidence for %s: ranks %d–%d of %d",
        query.resource.run_id,
        first_rank,
        end,
        total_groups,
    )
    try:
        with (
            TemporaryDirectory(prefix="orthofinder-motif-") as scratch,
            connect_read_only(database_path=query.resource.database_path) as connection,
        ):
            directory = Path(scratch)
            expected = _write_groups(
                connection=connection,
                query=query,
                directory=directory,
                total_groups=total_groups,
                first_rank=first_rank,
                last_rank=end,
            )
            observed = _write_members(connection=connection, query=query, directory=directory)
            if expected != observed:
                raise InputValidationError("Protein counts disagree with the group summary.")
            has_rna = expression_available(resource=query.resource)
            settings = {
                "app_version": __version__,
                "run_id": query.resource.run_id,
                "schema_version": query.resource.schema_version,
                "sequence_source": query.sidecar_path.name if query.sidecar_path else "embedded",
                "group_type": query.group_type,
                "hierarchy_node": query.hierarchy_node.strip() if query.group_type == "HOG" else "",
                "mode": query.search.mode,
                "expression": query.search.expression,
                "effective_expression": query.search.query_expression,
                "minimum_protein_fraction": query.threshold,
                "minimum_species_fraction": query.minimum_lineage_fraction,
                "minimum_proteins": query.minimum_proteins,
                "minimum_species": query.minimum_species,
                "primary_species": query.primary_species(),
                "required_species": query.required_species,
                "required_lineages": query.required_lineages,
                "excluded_species": query.excluded_species,
                "qualifying_groups": total_groups,
                "first_rank": first_rank,
                "last_rank": end,
                "members": observed[0],
                "fasta_records": observed[1],
                "matching_sequences": observed[2],
                "rna_available": has_rna,
                "rna_contexts_requested": has_rna and include_rna_values,
            }
            target = directory / "evidence.zip"
            with ZipFile(target, "w", compression=ZIP_DEFLATED, compresslevel=3) as archive:
                for name in ("groups.tsv", "species.tsv", "proteins.tsv", "proteins.fasta"):
                    archive.write(directory / name, arcname=name)
                if has_rna and include_rna_values:
                    settings["rna_rows_by_unit"] = _archive_rna_values(
                        archive=archive, connection=connection, query=query
                    )
                archive.writestr("search.json", json.dumps(settings, indent=2) + "\n")
            _LOGGER.info("Checked %d memberships and %d FASTA records", *observed[:2])
            return target.read_bytes()
    except (duckdb.Error, OSError) as error:
        _LOGGER.exception("Could not prepare the motif evidence download")
        raise InputValidationError(f"Could not prepare motif evidence: {error}") from error
