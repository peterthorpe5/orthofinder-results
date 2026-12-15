"""Conservation boundary, missing-data, lineage and extension regression tests."""

from __future__ import annotations

from pathlib import Path

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from streamlit.testing.v1 import AppTest

from orthofinder_interrogation_app import app, launcher
from orthofinder_interrogation_app import terminal_motif as motif
from orthofinder_interrogation_app.extensions import extension_evidence
from orthofinder_interrogation_app.resource import open_resource
from orthofinder_results.errors import InputValidationError


@pytest.fixture
def sequences(tmp_path: Path) -> Path:
    """Create proteins including a stop-only record, paralogues and an internal N."""
    rows = [
        ("A", "alpha_1", "  maan** "),
        ("A", "alpha_2", "MTTN"),
        ("B", "beta_1", "MNNN"),
        ("A", "literal%member", "MYN"),
        ("C", "gamma_1", "MGN"),
        ("A", "a3", "MAN"),
        ("B", "b3", "MNRS"),
        ("C", "c3", "*"),
    ]
    path = tmp_path / "proteins.parquet"
    pq.write_table(
        table=pa.Table.from_pylist(
            [
                dict(
                    internal_id=str(i),
                    species_label="Species_" + species,
                    member_id=key,
                    sequence=seq,
                )
                for i, (species, key, seq) in enumerate(rows)
            ]
        ),
        where=path,
    )
    return path


def test_filters_precede_limit(application_resource: Path, sequences: Path) -> None:
    """The second-ranked hit survives when the first fails a comparison constraint."""
    resource = open_resource(path=application_resource)
    options = dict(resource=resource, sidecar_path=sequences, motif="N", maximum_rows=1)
    (first,) = motif.motif_group_summary(**options)
    assert first["group_id"] == "N0.HOG1" and first["qualifying_group_count"] == 2
    for criteria in (
        {"required_lineages": (("Species_C",), ("Species_A", "Species_B"))},
        {"required_species": ("Species_C",)},
        {"excluded_species": ("Species_B",)},
    ):
        (hit,) = motif.motif_group_summary(**options, **criteria)
        assert hit["group_id"] == "N0.HOG2" and hit["qualifying_group_count"] == 1
    assert not motif.motif_group_summary(**options, hierarchy_node="N1")
    with pytest.raises(InputValidationError, match="fraction"):
        motif.motif_group_summary(**options, minimum_lineage_fraction=1.1)
    for mode in (motif.REGEX_C_TERMINAL, motif.REGEX_ANYWHERE):
        rows = motif.motif_group_members(
            resource=resource,
            sidecar_path=sequences,
            group_id="N0.HOG3",
            motif="N|GS$",
            search_mode=mode,
        )
        calls = {r["member_id"]: r for r in rows}
        assert calls["a3"]["motif_match"]
        assert calls["b3"]["motif_match"] == (mode == motif.REGEX_ANYWHERE)
        assert not calls["c3"]["sequence_available"]
    summary = motif.motif_group_summary(
        **{**options, "maximum_rows": 3}, threshold=0.5, minimum_lineage_fraction=0.5
    )[-1]
    assert summary["analysis_species_match_fraction"] == 0.5
    assert summary["analysis_sequence_coverage"] == pytest.approx(2 / 3)


def test_eighty_percent_is_inclusive(application_resource: Path, sequences: Path) -> None:
    """Four out of five is sufficient at exactly 80%; species breadth is independent."""
    resource = open_resource(path=application_resource)
    with duckdb.connect(database=str(resource.database_path)) as conn:
        conn.execute(
            "INSERT INTO hog_memberships SELECT run_id, group_type, hierarchy_node, "
            "'boundary', legacy_orthogroup_id, gene_tree_parent_clade, species_label, member_id, "
            "source_file, source_row FROM hog_memberships WHERE group_id='N0.HOG1' "
            "OR member_id IN ('gamma_1','b3','c3')"
        )
    options = dict(resource=resource, sidecar_path=sequences, motif="N")
    results = motif.motif_group_summary(**options, threshold=0.8, minimum_lineage_fraction=1)
    row = next(r for r in results if r["group_id"] == "boundary")
    assert row["analysis_sequence_count"] == 5
    assert row["analysis_matching_sequence_count"] == 4
    assert row["analysis_unavailable_sequence_count"] == 1
    assert row["analysis_matching_species_count"] == 3
    assert "boundary" not in {
        r["group_id"] for r in motif.motif_group_summary(**options, threshold=0.80001)
    }


def test_unsafe_calls(sequences: Path) -> None:
    """Reject duplicate keys and invalid, empty or unsupported RE2 expressions."""
    table = pq.read_table(sequences)
    pq.write_table(table=pa.concat_tables([table, table]), where=sequences)
    with pytest.raises(InputValidationError, match="unique"):
        motif.validate_sequence_sidecar(path=sequences)
    for expression in ("N*", "$", "A|", "(?<=N)S"):
        with pytest.raises(InputValidationError):
            motif.validate_sequence_search(expression=expression, mode=motif.REGEX_C_TERMINAL)
    assert (
        motif.validate_sequence_search(
            expression=r"N\Z", mode=motif.REGEX_C_TERMINAL
        ).query_expression
        == "N$"
    )


def test_extension_uses_aligned_end() -> None:
    """Internal insertions, terminal tails and ambiguous placements are distinct."""
    members = [
        dict(member_id=str(i), species_label="sample", sequence=seq)
        for i, seq in enumerate(
            [
                "MALWQEN",
                "MALWQENPG",
                "MALWDQEN",
                "MALWQ",
                "MALWQENN",
                "",
                "MALW*QE",
            ]
        )
    ]
    rows = extension_evidence(reference=members[0], members=members, width=3)
    assert rows[0]["Overhang length (aa)"] == 0
    assert rows[1]["Overhang"] == "PG" and rows[1]["C-terminal tail"] == "NPG"
    assert rows[2]["State"] == "Flush end"
    assert rows[3]["State"] == "Reference end unpaired"
    assert rows[4]["State"] == "Ambiguous alignment"
    assert rows[5]["State"] == "No sequence"
    assert rows[6]["State"] == "Unsupported residues"
    for ref in (members[5], members[6], {"sequence": "A" * 2000000}):
        with pytest.raises(InputValidationError):
            extension_evidence(reference=ref, members=members)


def test_dedicated_view(
    application_resource: Path, sequences: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The focused app requires sequence evidence and uses the same live filters."""
    args = ["--resource-dir", str(application_resource), "--validate-only"]
    assert launcher.motif_main(argv=args) == 2
    assert launcher.motif_main(argv=[*args, "--terminal-motif-parquet", str(sequences)]) == 0
    monkeypatch.setenv(launcher.RESOURCE_ENVIRONMENT_VARIABLE, str(application_resource))
    monkeypatch.setenv(launcher.MODE_ENV, "motif")
    monkeypatch.setenv(launcher.TERMINAL_MOTIF_ENVIRONMENT_VARIABLE, str(sequences))
    test = AppTest.from_file(str(app.__file__), default_timeout=30).run()
    assert not test.exception and not test.sidebar.radio
    assert test.text_input[0].value == "N"
    test.segmented_control[0].set_value("Protein & group explorer").run()
    next(t for t in test.toggle if "extensions" in t.label).set_value(True).run()
    assert not test.exception and not test.error
    assert any("Overhang" in t.value.columns for t in test.dataframe)
    next(m for m in test.multiselect if "Primary species" in m.label).set_value([]).run()
    assert "at least one primary" in test.error[0].value
