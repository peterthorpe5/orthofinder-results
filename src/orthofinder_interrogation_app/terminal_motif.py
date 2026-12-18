"""Validated protein-sequence motif queries over complete OrthoFinder groups."""

from __future__ import annotations

import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any, Sequence

import duckdb

from orthofinder_results.errors import InputValidationError

from .expression import expression_available
from .models import ResourceIdentity
from .resource import connect_read_only

DEFAULT_MOTIF = "N"
DEFAULT_THRESHOLD = 0.80
EXACT_C_TERMINAL = "EXACT_C_TERMINAL"
REGEX_ANYWHERE = "REGEX_ANYWHERE"
REGEX_C_TERMINAL = "REGEX_C_TERMINAL"
SEARCH_MODES = frozenset({EXACT_C_TERMINAL, REGEX_ANYWHERE, REGEX_C_TERMINAL})
GROUP_TYPES = frozenset({"HOG", "LEGACY_ORTHOGROUP"})
MAX_MOTIF_LENGTH = 100
MAX_REGEX_LENGTH = 500
MAX_RESULT_ROWS = 20_000
_CANONICAL_MOTIF = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")
_CONTROL_CHARACTERS = re.compile(r"[\x00-\x1f\x7f]")
REQUIRED_COLUMNS = frozenset({"internal_id", "species_label", "member_id", "sequence"})
EMBEDDED_SEQUENCE_RELATION = "protein_sequences"


@dataclass(frozen=True)
class SequenceSearch:
    """One validated exact or regular-expression protein search."""

    mode: str
    expression: str
    query_expression: str

    @property
    def display_label(self) -> str:
        """Return a concise description for plots and exports.

        Returns:
            A concise description for plots and exports.
        """

        labels = {
            EXACT_C_TERMINAL: "exact C-terminal motif",
            REGEX_ANYWHERE: "regular expression anywhere",
            REGEX_C_TERMINAL: "C-terminal regular expression",
        }
        return f"{labels[self.mode]} {self.expression}"


def validate_motif(*, motif: str) -> str:
    """Return a normalised exact amino-acid suffix.

    Args:
        motif: User-supplied one-letter amino-acid sequence.

    Returns:
        Upper-case canonical motif.

    Raises:
        InputValidationError: If the motif is empty, too long or non-canonical.
    """

    if not isinstance(motif, str):
        raise InputValidationError("The C-terminal motif must be text.")
    normalised = "".join(motif.split()).upper()
    if not normalised:
        raise InputValidationError("Enter at least one terminal amino-acid residue.")
    if len(normalised) > MAX_MOTIF_LENGTH:
        raise InputValidationError(f"Terminal motifs are limited to {MAX_MOTIF_LENGTH} residues.")
    if _CANONICAL_MOTIF.fullmatch(normalised) is None:
        raise InputValidationError(
            "Use canonical one-letter amino-acid codes only: ACDEFGHIKLMNPQRSTVWY."
        )
    return normalised


def validate_sequence_search(*, expression: str, mode: str) -> SequenceSearch:
    """Validate an exact suffix or an explicitly enabled regular expression.

    Args:
        expression: Exact amino-acid suffix or regular expression.
        mode: One of the supported sequence-search modes.

    Returns:
        Immutable validated search definition.

    Raises:
        InputValidationError: If the mode or expression is invalid.
    """

    if mode not in SEARCH_MODES:
        raise InputValidationError(f"Unsupported sequence-search mode: {mode}")
    if mode == EXACT_C_TERMINAL:
        motif = validate_motif(motif=expression)
        return SequenceSearch(mode=mode, expression=motif, query_expression=motif)
    if not isinstance(expression, str):
        raise InputValidationError("The regular expression must be text.")
    pattern = expression.strip()
    if not pattern:
        raise InputValidationError("Enter a regular expression after enabling regex search.")
    if len(pattern) > MAX_REGEX_LENGTH:
        raise InputValidationError(
            f"Regular expressions are limited to {MAX_REGEX_LENGTH} characters."
        )
    if _CONTROL_CHARACTERS.search(pattern) is not None:
        raise InputValidationError("Regular expressions must not contain control characters.")
    # Anchor the entire alternation. In "N|GS$" only the second branch is anchored.
    query_expression = pattern.removesuffix(r"\Z") + "$" if pattern.endswith(r"\Z") else pattern
    if mode == REGEX_C_TERMINAL and (
        "|" in query_expression
        or not query_expression.endswith("$")
        or query_expression.endswith(r"\$")
    ):
        query_expression = f"(?:{query_expression})$"
    try:
        with duckdb.connect() as connection:
            empty = connection.execute(
                "SELECT regexp_matches('', ?)", [query_expression]
            ).fetchone()
    except duckdb.Error as error:
        raise InputValidationError(f"Invalid regular expression (DuckDB RE2): {error}") from error
    if empty and empty[0]:
        raise InputValidationError("The pattern must consume at least one residue.")
    return SequenceSearch(
        mode=mode,
        expression=pattern,
        query_expression=query_expression,
    )


def validate_sequence_sidecar(*, path: Path) -> Path:
    """Validate the sequence Parquet schema without loading its sequences.

    Args:
        path: Sequence Parquet file to inspect.

    Returns:
        Absolute path to the validated Parquet file.
    """

    source = Path(path).expanduser().resolve()
    if not source.is_file() or source.stat().st_size == 0:
        raise InputValidationError(f"Sequence sidecar is missing or empty: {source}")
    details = source.stat()
    _validate_sequence_sidecar_cached(
        source_text=str(source),
        size_bytes=details.st_size,
        modified_ns=details.st_mtime_ns,
    )
    return source


@lru_cache(maxsize=8)
def _validate_sequence_sidecar_cached(
    *, source_text: str, size_bytes: int, modified_ns: int
) -> tuple[str, ...]:
    """Inspect one unchanged Parquet schema once per application process.

    Args:
        source_text: Resolved source path used as a cache key.
        size_bytes: Source length in bytes used to invalidate cached data.
        modified_ns: Modification timestamp in nanoseconds used to invalidate cached data.

    Returns:
        Sorted column names in the validated Parquet file.
    """

    del size_bytes, modified_ns
    connection = duckdb.connect()
    try:
        description = connection.execute(
            "DESCRIBE SELECT * FROM read_parquet(?)", [source_text]
        ).fetchall()
        if REQUIRED_COLUMNS.issubset(row[0] for row in description):
            _check_sequence_keys(connection=connection, sidecar=source_text)
    except duckdb.Error as error:
        raise InputValidationError(
            f"Sequence sidecar is not readable Parquet: {source_text}: {error}"
        ) from error
    finally:
        connection.close()
    columns = {str(row[0]) for row in description}
    missing = sorted(REQUIRED_COLUMNS - columns)
    if missing:
        raise InputValidationError("Sequence sidecar lacks required columns: " + "; ".join(missing))
    return tuple(sorted(columns))


def _check_sequence_keys(
    *, connection: duckdb.DuckDBPyConnection, sidecar: str | None = None
) -> None:
    """Ensure a membership row cannot silently multiply in the sequence join.

    Args:
        connection: DuckDB connection used for the cached validation.
        sidecar: Parquet path, or None for the embedded relation.

    Raises:
        InputValidationError: The sequence authority is ambiguous or empty.

    Returns:
        None. The connection remains open for the caller.
    """
    source = "read_parquet(?)" if sidecar else "protein_sequences"
    count, invalid = connection.execute(
        f"SELECT count(*), bool_or(n > 1 OR nullif(trim(species_label), '') IS NULL "
        f"OR nullif(trim(member_id), '') IS NULL) FROM (SELECT species_label, member_id, "
        f"count(*) n FROM {source} GROUP BY species_label, member_id)",
        [sidecar] if sidecar else [],
    ).fetchone()
    if not count or invalid:
        raise InputValidationError(
            "Expected at least one sequence and unique, non-empty species / member IDs."
        )


def sequence_authority_available(
    *, resource: ResourceIdentity, sidecar_path: Path | None = None
) -> bool:
    """Return whether embedded or explicitly supplied protein sequences are available.

    Args:
        resource: Validated identity of the completed OrthoFinder run.
        sidecar_path: Explicit sequence Parquet path; None selects embedded evidence.

    Returns:
        True if embedded or explicitly supplied protein sequences are available.
    """

    if sidecar_path is not None:
        return sidecar_path.is_file() and sidecar_path.stat().st_size > 0
    return EMBEDDED_SEQUENCE_RELATION in resource.relations


def motif_species(
    *,
    sidecar_path: Path | None = None,
    resource: ResourceIdentity | None = None,
) -> tuple[str, ...]:
    """Return exact species labels represented by the active sequence authority.

    Args:
        sidecar_path: Explicit sequence Parquet path; None selects embedded evidence.
        resource: Validated identity of the completed OrthoFinder run.

    Returns:
        Exact species labels represented by the active sequence authority.
    """

    if sidecar_path is not None:
        source = validate_sequence_sidecar(path=sidecar_path)
        details = source.stat()
        return _motif_species_cached(
            source_text=str(source),
            size_bytes=details.st_size,
            modified_ns=details.st_mtime_ns,
        )
    if resource is None or EMBEDDED_SEQUENCE_RELATION not in resource.relations:
        raise InputValidationError(
            "No embedded protein-sequence relation or external sequence sidecar is available."
        )
    details = resource.database_path.stat()
    _embedded_sequence_columns_cached(
        database_path=str(resource.database_path),
        size_bytes=details.st_size,
        modified_ns=details.st_mtime_ns,
    )
    return _embedded_motif_species_cached(
        database_path=str(resource.database_path),
        size_bytes=details.st_size,
        modified_ns=details.st_mtime_ns,
    )


@lru_cache(maxsize=8)
def _motif_species_cached(
    *, source_text: str, size_bytes: int, modified_ns: int
) -> tuple[str, ...]:
    """Return species once per unchanged sidecar.

    Args:
        source_text: Resolved source path used as a cache key.
        size_bytes: Source length in bytes used to invalidate cached data.
        modified_ns: Modification timestamp in nanoseconds used to invalidate cached data.

    Returns:
        Species once per unchanged sidecar.
    """

    del size_bytes, modified_ns
    connection = duckdb.connect()
    try:
        rows = connection.execute(
            "SELECT DISTINCT species_label FROM read_parquet(?) "
            "WHERE species_label <> '' ORDER BY species_label",
            [source_text],
        ).fetchall()
    finally:
        connection.close()
    return tuple(str(row[0]) for row in rows)


@lru_cache(maxsize=8)
def _embedded_motif_species_cached(
    *, database_path: str, size_bytes: int, modified_ns: int
) -> tuple[str, ...]:
    """Return species from one unchanged embedded sequence relation.

    Args:
        database_path: Path to the completed DuckDB database.
        size_bytes: Source length in bytes used to invalidate cached data.
        modified_ns: Modification timestamp in nanoseconds used to invalidate cached data.

    Returns:
        Species from one unchanged embedded sequence relation.
    """

    del size_bytes, modified_ns
    connection = connect_read_only(database_path=Path(database_path))
    try:
        rows = connection.execute(
            "SELECT DISTINCT species_label FROM protein_sequences "
            "WHERE species_label <> '' ORDER BY species_label"
        ).fetchall()
    finally:
        connection.close()
    return tuple(str(row[0]) for row in rows)


def motif_hierarchy_nodes(*, resource: ResourceIdentity) -> tuple[str, ...]:
    """Return HOG hierarchy nodes present in the completed resource.

    Args:
        resource: Validated identity of the completed OrthoFinder run.

    Returns:
        HOG hierarchy nodes present in the completed resource.
    """

    details = resource.database_path.stat()
    return _motif_hierarchy_nodes_cached(
        database_path=str(resource.database_path),
        size_bytes=details.st_size,
        modified_ns=details.st_mtime_ns,
        run_id=resource.run_id,
    )


@lru_cache(maxsize=8)
def _motif_hierarchy_nodes_cached(
    *, database_path: str, size_bytes: int, modified_ns: int, run_id: str
) -> tuple[str, ...]:
    """Return hierarchy nodes once per unchanged resource.

    Args:
        database_path: Path to the completed DuckDB database.
        size_bytes: Source length in bytes used to invalidate cached data.
        modified_ns: Modification timestamp in nanoseconds used to invalidate cached data.
        run_id: Exact run identifier used to scope the group keys.

    Returns:
        Hierarchy nodes once per unchanged resource.
    """

    del size_bytes, modified_ns
    connection = connect_read_only(database_path=Path(database_path))
    try:
        rows = connection.execute(
            "SELECT DISTINCT hierarchy_node FROM group_statistics "
            "WHERE run_id = ? AND group_type = 'HOG' AND hierarchy_node <> '' "
            "ORDER BY hierarchy_node",
            [run_id],
        ).fetchall()
    except duckdb.Error as error:
        raise InputValidationError(f"Could not retrieve HOG hierarchy levels: {error}") from error
    finally:
        connection.close()
    return tuple(str(row[0]) for row in rows)


@dataclass(frozen=True, kw_only=True)
class MotifQuery:
    """The biological criteria shared by the display and the uncapped evidence export.

    The display limit is deliberately separate. Each required lineage contains the
    resolved species labels for one clade; labels in excluded_species form a union.
    """

    resource: ResourceIdentity
    search: SequenceSearch
    sidecar_path: Path | None = None
    threshold: float = DEFAULT_THRESHOLD
    minimum_species: int = 2
    minimum_proteins: int = 2
    analysis_species: Sequence[str] = ()
    required_species: Sequence[str] = ()
    minimum_lineage_fraction: float = 0.0
    required_lineages: Sequence[Sequence[str]] = ()
    excluded_species: Sequence[str] = ()
    group_type: str = "HOG"
    hierarchy_node: str = "N0"

    def primary_species(self) -> tuple[str, ...]:
        """Resolve the denominator labels for both selection and evidence.

        Returns:
            Unique primary labels or all species from the active sequence source.
        """
        return _normalise_species(
            values=self.analysis_species,
            fallback=motif_species(resource=self.resource, sidecar_path=self.sidecar_path),
        )


def motif_group_summary(
    *,
    resource: ResourceIdentity,
    sidecar_path: Path | None = None,
    motif: str,
    threshold: float = DEFAULT_THRESHOLD,
    minimum_species: int = 2,
    minimum_proteins: int = 2,
    analysis_species: Sequence[str] = (),
    required_species: Sequence[str] = (),
    minimum_lineage_fraction: float = 0.0,
    required_lineages: Sequence[Sequence[str]] = (),
    excluded_species: Sequence[str] = (),
    group_type: str = "HOG",
    hierarchy_node: str = "N0",
    maximum_rows: int = 5_000,
    search_mode: str = EXACT_C_TERMINAL,
) -> tuple[dict[str, Any], ...]:
    """Summarise sequence-pattern conservation for OrthoFinder groups.

    Qualification uses sequence-bearing proteins from ``analysis_species``.
    All sampled members remain in the returned evidence so independent
    comparison lineages can be inspected without entering the denominator.

    Args:
        resource: Validated identity of the completed OrthoFinder run.
        sidecar_path: Explicit sequence Parquet path; None selects embedded evidence.
        motif: Exact suffix or expression in the specified search mode.
        threshold: Minimum fraction of assessed proteins matching the search, inclusive.
        minimum_species: Minimum distinct primary species with sequence evidence.
        minimum_proteins: Minimum primary proteins with sequence evidence.
        analysis_species: Labels defining the denominator; omitted means all available species.
        required_species: Each named species must contain a matching protein.
        minimum_lineage_fraction: Minimum fraction of assessed primary species with a hit.
        required_lineages: Groups of descendant labels; each group needs at least one hit.
        excluded_species: Species in which a matching protein disqualifies the group.
        group_type: Membership authority, HOG or LEGACY_ORTHOGROUP.
        hierarchy_node: Species-tree node for HOGs, or an empty string for flat groups.
        maximum_rows: Upper bound on rows returned after all filters.
        search_mode: Exact C-terminal, terminal regex or whole-protein regex matching.

    Returns:
        Ranked groups, with whole-group and primary counts, sequence coverage, matching fractions
        and the total before truncation.
    """

    query = MotifQuery(
        resource=resource, sidecar_path=sidecar_path,
        search=validate_sequence_search(expression=motif, mode=search_mode),
        threshold=threshold,
        minimum_species=minimum_species,
        minimum_proteins=minimum_proteins,
        analysis_species=analysis_species,
        required_species=required_species,
        minimum_lineage_fraction=minimum_lineage_fraction,
        required_lineages=required_lineages,
        excluded_species=excluded_species,
        group_type=group_type,
        hierarchy_node=hierarchy_node,
    )
    return ranked_motif_groups(query=query, maximum_rows=maximum_rows)


def ranked_motif_groups(
    *, query: MotifQuery, maximum_rows: int, offset: int = 0
) -> tuple[dict[str, Any], ...]:
    """Read a bounded preview without changing the qualifying population.

    Args:
        query: Search, resource and resolved taxonomic criteria.
        maximum_rows: Number of top-ranked groups to display.
        offset: Number of higher-ranked groups to skip for an individual preview.

    Returns:
        Ranked records containing the total count before the display limit.
    """
    if not 1 <= maximum_rows <= MAX_RESULT_ROWS:
        raise InputValidationError(
            f"Maximum result rows must be between 1 and {MAX_RESULT_ROWS:,}."
        )
    if offset < 0:
        raise InputValidationError("Group offset must not be negative.")
    statement, parameters = _summary_statement(query=query)
    connection = connect_read_only(database_path=query.resource.database_path)
    try:
        rows = connection.execute(
            statement + " LIMIT ? OFFSET ?", [*parameters, maximum_rows, offset]
        ).fetchall()
        columns = tuple(item[0] for item in connection.description)
    except duckdb.Error as error:
        raise InputValidationError(f"Sequence motif query failed: {error}") from error
    finally:
        connection.close()
    return tuple(dict(zip(columns, row, strict=True)) for row in rows)


_SEQUENCE_FIELDS = (
    "upper(rtrim(trim(s.sequence), '*')) AS clean_sequence,"
    " coalesce(length(rtrim(trim(s.sequence), '*')), 0) > 0 AS sequence_available"
)


def _summary_statement(*, query: MotifQuery) -> tuple[str, list[Any]]:
    """Construct the common ranked query before any display or export range.

    Args:
        query: Resolved search and group criteria.

    Returns:
        Parameterised DuckDB statement and ordered bindings.
    """
    sequence_relation, sequence_parameters, _columns = _sequence_relation(
        resource=query.resource, sidecar_path=query.sidecar_path
    )
    _validate_summary_filters(
        threshold=query.threshold, minimum_species=query.minimum_species,
        minimum_proteins=query.minimum_proteins, group_type=query.group_type,
    )
    selected_species = query.primary_species()
    if not 0 <= query.minimum_lineage_fraction <= 1:
        raise InputValidationError("Species fraction must be between zero and one.")
    lineages = [_normalise_species(values=group, fallback=()) for group in query.required_lineages]
    lineage_predicates = " AND list_has_any(matching_labels, ?::VARCHAR[])" * len(lineages)
    required = _normalise_species(values=query.required_species, fallback=(), allow_empty=True)
    table_name = _membership_table(group_type=query.group_type)
    hierarchy_clause = " AND hierarchy_node = ?" if query.group_type == "HOG" else ""
    predicate_sql = _match_predicate_sql(search=query.search)
    parameters: list[Any] = [query.resource.run_id]
    if query.group_type == "HOG":
        parameters.append(query.hierarchy_node.strip())
    parameters.extend(sequence_parameters)
    parameters.extend(
        [
            query.search.query_expression,
            list(selected_species),
            query.minimum_species,
            query.minimum_proteins,
            query.threshold,
            query.minimum_lineage_fraction,
            list(required),
            list(query.excluded_species),
            *[list(group) for group in lineages],
        ]
    )
    # Attach only the published one-row-per-group coverage, after qualification.
    # Never join one-to-many RNA-seq observations to the conservation calculation.
    evidence = "SELECT * FROM ranked"
    if expression_available(resource=query.resource):
        evidence = (
            "SELECT r.*, e.expression_observed_member_count AS rna_observed_members,"
            " e.expression_observed_species_count AS rna_observed_species,"
            " e.selected_expression_units AS rna_units"
            " FROM ranked r LEFT JOIN expression_group_summary e ON e.group_id = r.group_id"
            " AND e.run_id = ? AND e.group_type = ? AND coalesce(e.hierarchy_node, '') = ?"
        )
        node = query.hierarchy_node.strip() if query.group_type == "HOG" else ""
        parameters.extend((query.resource.run_id, query.group_type, node))
    statement = (
        "WITH membership AS ("
        f" SELECT DISTINCT group_id, species_label, member_id FROM {table_name}"
        f" WHERE run_id = ?{hierarchy_clause}"
        "), joined AS ("
        " SELECT m.group_id, m.species_label, m.member_id,"
        f"   {_SEQUENCE_FIELDS}"
        f" FROM membership AS m LEFT JOIN {sequence_relation} AS s"
        " ON s.species_label = m.species_label AND s.member_id = m.member_id"
        "), classified AS ("
        " SELECT *, CASE WHEN sequence_available THEN "
        f"   {predicate_sql} ELSE FALSE END AS motif_match,"
        "   species_label IN (SELECT unnest(?)) AS analysis_species"
        " FROM joined"
        "), summarised AS ("
        " SELECT group_id, count(*) AS total_member_count,"
        "   count(*) FILTER (WHERE sequence_available) AS sequence_count,"
        "   count(*) FILTER (WHERE NOT sequence_available) AS unavailable_sequence_count,"
        "   count(DISTINCT species_label) AS species_count,"
        "   count(DISTINCT species_label) FILTER (WHERE sequence_available)"
        "     AS assessed_species_count,"
        "   count(*) FILTER (WHERE motif_match) AS matching_sequence_count,"
        "   count(DISTINCT species_label) FILTER (WHERE motif_match)"
        "     AS matching_species_count,"
        "   count(*) FILTER (WHERE analysis_species) AS analysis_member_count,"
        "   count(*) FILTER (WHERE analysis_species AND sequence_available)"
        "     AS analysis_sequence_count,"
        "   count(*) FILTER (WHERE analysis_species AND NOT sequence_available)"
        "     AS analysis_unavailable_sequence_count,"
        "   count(DISTINCT species_label) FILTER (WHERE analysis_species)"
        "     AS analysis_species_count,"
        "   count(DISTINCT species_label)"
        "     FILTER (WHERE analysis_species AND sequence_available)"
        "     AS analysis_assessed_species_count,"
        "   count(*) FILTER (WHERE analysis_species AND motif_match)"
        "     AS analysis_matching_sequence_count,"
        "   min(right(clean_sequence, 20)) FILTER (WHERE analysis_species AND motif_match)"
        "     AS example_matching_tail,"
        "   min(right(clean_sequence, 20)) FILTER (WHERE analysis_species"
        "     AND sequence_available AND NOT motif_match) AS example_nonmatching_tail,"
        "   count(DISTINCT species_label)"
        "     FILTER (WHERE analysis_species AND motif_match)"
        "     AS analysis_matching_species_count,"
        "   string_agg(DISTINCT species_label, '; ' ORDER BY species_label)"
        "     AS represented_species,"
        "   string_agg(DISTINCT species_label, '; ' ORDER BY species_label)"
        "     FILTER (WHERE sequence_available) AS assessed_species,"
        "   string_agg(DISTINCT species_label, '; ' ORDER BY species_label)"
        "     FILTER (WHERE motif_match) AS matching_species,"
        "   string_agg(DISTINCT species_label, '; ' ORDER BY species_label)"
        "     FILTER (WHERE analysis_species AND sequence_available)"
        "     AS analysis_assessed_species,"
        "   string_agg(DISTINCT species_label, '; ' ORDER BY species_label)"
        "     FILTER (WHERE analysis_species AND motif_match)"
        "     AS analysis_matching_species,"
        " coalesce(list(DISTINCT species_label) FILTER (WHERE motif_match), [])"
        "     AS matching_labels"
        " FROM classified GROUP BY group_id"
        "), qualifying AS ("
        " SELECT * EXCLUDE(matching_labels), count(*) OVER () AS qualifying_group_count,"
        " analysis_matching_species_count::DOUBLE / nullif(analysis_assessed_species_count, 0)"
        "   AS analysis_species_match_fraction,"
        " sequence_count::DOUBLE / total_member_count AS sequence_coverage,"
        " matching_sequence_count::DOUBLE / nullif(sequence_count, 0)"
        "   AS matching_fraction,"
        " analysis_sequence_count::DOUBLE / nullif(analysis_member_count, 0)"
        "   AS analysis_sequence_coverage,"
        " analysis_matching_sequence_count::DOUBLE / nullif(analysis_sequence_count, 0)"
        "   AS analysis_matching_fraction"
        " FROM summarised WHERE analysis_assessed_species_count >= ?"
        " AND analysis_sequence_count >= ?"
        " AND analysis_matching_sequence_count::DOUBLE"
        "       / nullif(analysis_sequence_count, 0) >= ?"
        " AND analysis_matching_species_count::DOUBLE"
        "       / nullif(analysis_assessed_species_count, 0) >= ?"
        " AND list_has_all(matching_labels, ?::VARCHAR[])"
        " AND NOT list_has_any(matching_labels, ?::VARCHAR[])"
        f"{lineage_predicates}"
        "), ranked AS (SELECT row_number() OVER (ORDER BY analysis_matching_species_count DESC,"
        " analysis_matching_fraction DESC, analysis_sequence_count DESC, group_id) AS group_rank,"
        f" * FROM qualifying) {evidence} ORDER BY group_rank"
    )
    return statement, parameters


def motif_group_members(
    *,
    resource: ResourceIdentity,
    sidecar_path: Path | None = None,
    motif: str,
    group_id: str,
    group_type: str = "HOG",
    hierarchy_node: str = "N0",
    search_mode: str = EXACT_C_TERMINAL,
) -> tuple[dict[str, Any], ...]:
    """Return sequence-level pattern calls for one selected group.

    Args:
        resource: Validated identity of the completed OrthoFinder run.
        sidecar_path: Explicit sequence Parquet path; None selects embedded evidence.
        motif: Exact suffix or expression in the specified search mode.
        group_id: Exact group label within this run, authority and node.
        group_type: Membership authority, HOG or LEGACY_ORTHOGROUP.
        hierarchy_node: Species-tree node for HOGs, or an empty string for flat groups.
        search_mode: Exact C-terminal, terminal regex or whole-protein regex matching.

    Returns:
        One record per distinct species and protein, with sequence availability, matched text and
        the cleaned sequence.
    """

    query = MotifQuery(
        resource=resource, sidecar_path=sidecar_path, group_type=group_type,
        hierarchy_node=hierarchy_node,
        search=validate_sequence_search(expression=motif, mode=search_mode),
    )
    statement, parameters = _member_statement(query=query, group_id=group_id)
    connection = connect_read_only(database_path=resource.database_path)
    try:
        rows = connection.execute(statement, parameters).fetchall()
        columns = tuple(item[0] for item in connection.description)
    except duckdb.Error as error:
        raise InputValidationError(f"Could not retrieve group motif members: {error}") from error
    finally:
        connection.close()
    return tuple(dict(zip(columns, row, strict=True)) for row in rows)


def _selected_membership(
    *, query: MotifQuery, group_id: str | None
) -> tuple[str, list[Any]]:
    """Select each scoped membership once for both sequence and expression queries.

    Args:
        query: Run and grouping authority.
        group_id: One exact ID, or None for the current export's motif_hits table.

    Returns:
        A deduplicated membership statement and its parameters.
    """
    table = _membership_table(group_type=query.group_type)
    parameters: list[Any] = [query.resource.run_id]
    conditions = ["run_id = ?"]
    if query.group_type == "HOG":
        conditions.append("hierarchy_node = ?")
        parameters.append(query.hierarchy_node.strip())
    if group_id is None:
        conditions.append("group_id IN (SELECT group_id FROM motif_hits)")
    else:
        conditions.append("group_id = ?")
        parameters.append(group_id)
    return (
        f"SELECT DISTINCT run_id, group_id, species_label, member_id FROM {table}"
        f" WHERE {' AND '.join(conditions)}",
        parameters,
    )


def _member_statement(
    *, query: MotifQuery, group_id: str | None
) -> tuple[str, list[Any]]:
    """Build the same deduplicated protein calls for inspection and bulk export.

    Args:
        query: Resource, grouping and validated search definition.
        group_id: Single group ID, or None to join the export's temporary motif_hits table.

    Returns:
        SQL and positional bindings. Bulk results are ordered by group and species.
    """
    sequence_relation, sequence_parameters, columns = _sequence_relation(
        resource=query.resource, sidecar_path=query.sidecar_path
    )
    header = "coalesce(s.raw_header, '')" if "raw_header" in columns else "''"
    source = "coalesce(s.source_fasta, '')" if "source_fasta" in columns else "''"
    membership, parameters = _selected_membership(query=query, group_id=group_id)
    order = "group_id" if group_id is None else "motif_match DESC"
    extra = joins = ""
    if expression_available(resource=query.resource):
        extra = (
            ", coalesce(a.mapping_status, 'NOT_ASSESSED') AS rna_mapping_status"
            ", CASE WHEN a.mapping_status = 'MAPPED_UNIQUE'"
            " THEN coalesce(e.evidence_status, 'NO_EXPRESSION_RECORDS')"
            " ELSE coalesce(a.mapping_status, 'NOT_ASSESSED') END AS rna_evidence_status"
            ", a.matched_gene_ids AS rna_gene_ids, a.matched_gene_names AS rna_gene_names"
            ", e.context_count AS rna_contexts, e.selected_expression_units AS rna_units"
            ", CASE WHEN e.expression_unit_count = 1 AND e.context_count > 0"
            " THEN e.median_context_expression_value END AS rna_median"
        )
        joins = (
            " LEFT JOIN expression_member_mapping a USING (run_id, species_label, member_id)"
            " LEFT JOIN expression_member_summary e ON e.run_id = m.run_id"
            " AND e.species_label = m.species_label AND e.member_id = m.member_id"
            " AND a.mapping_status = 'MAPPED_UNIQUE' AND e.mapping_status = 'MAPPED_UNIQUE'"
        )
    parameters.extend(sequence_parameters)
    parameters.append(query.search.query_expression)
    parameters.extend(_matched_text_parameters(search=query.search))
    statement = (
        f"WITH membership AS ({membership}), joined AS ("
        " SELECT m.*, s.internal_id,"
        f" {header} AS raw_header, {source} AS source_fasta, {_SEQUENCE_FIELDS}{extra}"
        f" FROM membership AS m{joins} LEFT JOIN {sequence_relation} AS s"
        " ON s.species_label = m.species_label AND s.member_id = m.member_id"
        ") SELECT * EXCLUDE (run_id, clean_sequence),"
        " CASE WHEN sequence_available THEN length(clean_sequence) END AS sequence_length,"
        " CASE WHEN sequence_available THEN "
        f" {_match_predicate_sql(search=query.search)} ELSE FALSE END AS motif_match,"
        " CASE WHEN sequence_available THEN "
        f" {_matched_text_sql(search=query.search)} ELSE '' END AS matched_sequence,"
        " clean_sequence AS sequence"
        f" FROM joined ORDER BY {order}, species_label, member_id"
    )
    return statement, parameters


def _sequence_relation(
    *, resource: ResourceIdentity, sidecar_path: Path | None
) -> tuple[str, list[Any], frozenset[str]]:
    """Return a controlled embedded or external sequence relation for one query.

    Args:
        resource: Validated identity of the completed OrthoFinder run.
        sidecar_path: Explicit sequence Parquet path; None selects embedded evidence.

    Returns:
        A controlled embedded or external sequence relation for one query.
    """

    if sidecar_path is not None:
        source = validate_sequence_sidecar(path=sidecar_path)
        details = source.stat()
        columns = _validate_sequence_sidecar_cached(
            source_text=str(source),
            size_bytes=details.st_size,
            modified_ns=details.st_mtime_ns,
        )
        return "read_parquet(?)", [str(source)], frozenset(columns)
    if EMBEDDED_SEQUENCE_RELATION not in resource.relations:
        raise InputValidationError(
            "No embedded protein-sequence relation or external sequence sidecar is available."
        )
    details = resource.database_path.stat()
    columns = _embedded_sequence_columns_cached(
        database_path=str(resource.database_path),
        size_bytes=details.st_size,
        modified_ns=details.st_mtime_ns,
    )
    return '"protein_sequences"', [], frozenset(columns)


@lru_cache(maxsize=8)
def _embedded_sequence_columns_cached(
    *, database_path: str, size_bytes: int, modified_ns: int
) -> tuple[str, ...]:
    """Validate columns in one unchanged embedded protein-sequence relation.

    Args:
        database_path: Path to the completed DuckDB database.
        size_bytes: Source length in bytes used to invalidate cached data.
        modified_ns: Modification timestamp in nanoseconds used to invalidate cached data.

    Returns:
        Sorted column names in the embedded sequence table.
    """

    del size_bytes, modified_ns
    connection = connect_read_only(database_path=Path(database_path))
    try:
        description = connection.execute("DESCRIBE protein_sequences").fetchall()
        if REQUIRED_COLUMNS.issubset(row[0] for row in description):
            _check_sequence_keys(connection=connection)
    finally:
        connection.close()
    columns = {str(row[0]) for row in description}
    missing = sorted(REQUIRED_COLUMNS - columns)
    if missing:
        raise InputValidationError(
            "Embedded protein-sequence relation lacks required columns: " + "; ".join(missing)
        )
    return tuple(sorted(columns))


def _validate_summary_filters(
    *,
    threshold: float,
    minimum_species: int,
    minimum_proteins: int,
    group_type: str,
) -> None:
    """Reject unsafe or contradictory sequence-summary controls.

    Args:
        threshold: Minimum fraction of assessed proteins matching the search, inclusive.
        minimum_species: Minimum distinct primary species with sequence evidence.
        minimum_proteins: Minimum primary proteins with sequence evidence.
        group_type: Membership authority, HOG or LEGACY_ORTHOGROUP.

    Returns:
        None. Invalid input raises an exception.
    """

    if not 0.0 <= threshold <= 1.0:
        raise InputValidationError("Matching threshold must be between zero and one.")
    if not 1 <= minimum_species <= 100_000:
        raise InputValidationError("Minimum species must be between 1 and 100,000.")
    if not 1 <= minimum_proteins <= 10_000_000:
        raise InputValidationError("Minimum proteins must be between 1 and 10,000,000.")
    if group_type not in GROUP_TYPES:
        raise InputValidationError(f"Unsupported OrthoFinder group type: {group_type}")


def _normalise_species(
    *, values: Sequence[str], fallback: Sequence[str], allow_empty: bool = False
) -> tuple[str, ...]:
    """Return unique non-empty species labels or a validated fallback.

    Args:
        values: Values (Sequence[str]).
        fallback: Default labels used when the selection is omitted.
        allow_empty: Whether an empty result is permitted.

    Returns:
        Unique non-empty species labels or a validated fallback.
    """

    normalised = tuple(sorted({str(value).strip() for value in values if str(value).strip()}))
    if normalised:
        return normalised
    fallback_values = tuple(
        sorted({str(value).strip() for value in fallback if str(value).strip()})
    )
    if fallback_values or allow_empty:
        return fallback_values
    raise InputValidationError("At least one analysis species is required.")


def _membership_table(*, group_type: str) -> str:
    """Return the allow-listed membership relation for a group type.

    Args:
        group_type: Membership authority, HOG or LEGACY_ORTHOGROUP.

    Returns:
        The allow-listed membership relation for a group type.
    """

    tables = {
        "HOG": "hog_memberships",
        "LEGACY_ORTHOGROUP": "legacy_orthogroup_memberships",
    }
    try:
        return tables[group_type]
    except KeyError as error:
        raise InputValidationError(f"Unsupported OrthoFinder group type: {group_type}") from error


def _match_predicate_sql(*, search: SequenceSearch) -> str:
    """Return a fixed SQL fragment for the validated search mode.

    Args:
        search: Validated pattern, matching mode and query expression.

    Returns:
        A fixed SQL fragment for the validated search mode.
    """

    if search.mode == EXACT_C_TERMINAL:
        return "ends_with(clean_sequence, ?)"
    return "regexp_matches(clean_sequence, ?)"


def _matched_text_sql(*, search: SequenceSearch) -> str:
    """Return a fixed SQL fragment extracting the first sequence match.

    Args:
        search: Validated pattern, matching mode and query expression.

    Returns:
        A fixed SQL fragment extracting the first sequence match.
    """

    if search.mode == EXACT_C_TERMINAL:
        return "CASE WHEN ends_with(clean_sequence, ?) THEN right(clean_sequence, ?) ELSE '' END"
    return "regexp_extract(clean_sequence, ?, 0)"


def _matched_text_parameters(*, search: SequenceSearch) -> list[Any]:
    """Return parameters corresponding to the fixed match-extraction SQL.

    Args:
        search: Validated pattern, matching mode and query expression.

    Returns:
        Parameters corresponding to the fixed match-extraction SQL.
    """

    if search.mode == EXACT_C_TERMINAL:
        return [search.query_expression, len(search.query_expression)]
    return [search.query_expression]
