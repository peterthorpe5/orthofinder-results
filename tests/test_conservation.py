"""Conservation boundary, missing-data, lineage and extension regression tests."""

from __future__ import annotations

import csv
import json
from io import BytesIO, StringIO
from pathlib import Path
from zipfile import ZipFile

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from Bio import SeqIO
from streamlit.testing.v1 import AppTest

from orthofinder_interrogation_app import app, launcher, motif_evidence
from orthofinder_interrogation_app import terminal_motif as motif
from orthofinder_interrogation_app.expression import (
    expression_member_evidence,
    expression_selected_member_evidence,
)
from orthofinder_interrogation_app.extensions import extension_evidence
from orthofinder_interrogation_app.motif_evidence import motif_evidence_zip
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


def _table(*, archive: ZipFile, name: str) -> list[dict[str, str]]:
    """Read a tabular export as a user would.

    Args:
        archive: Open evidence download.
        name: Exact filename inside the archive.

    Returns:
        Records with original identifiers and text intact.
    """
    return list(csv.DictReader(StringIO(archive.read(name).decode()), delimiter="\t"))


def test_all_passing_groups(
    application_resource: Path, sequences: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Export beyond the display limit, preserving exceptions and unavailable members.

    Args:
        application_resource: Synthetic HOG memberships.
        sequences: Corresponding Parquet including a stop-only sequence.
        monkeypatch: Forces a batch boundary between consecutive paralogues.

    Returns:
        None. Checks all tables, FASTA, rank slicing and stale search protection.
    """
    monkeypatch.setattr(motif_evidence, "_BATCH_SIZE", 1)
    resource = open_resource(path=application_resource)
    query = motif.MotifQuery(
        resource=resource,
        sidecar_path=sequences,
        search=motif.validate_sequence_search(expression="n", mode=motif.EXACT_C_TERMINAL),
        threshold=0.5,
        minimum_lineage_fraction=0.5,
    )
    (preview,) = motif.ranked_motif_groups(query=query, maximum_rows=1)
    assert preview["qualifying_group_count"] == 3
    assert preview["example_matching_tail"] == "MAAN"
    data = motif_evidence_zip(query=query, total_groups=3)
    with ZipFile(BytesIO(data)) as archive:
        assert archive.testzip() is None
        settings = json.loads(archive.read("search.json"))
        assert settings["qualifying_groups"] == 3 and settings["fasta_records"] == 7
        assert settings["expression"] == "N" and settings["minimum_protein_fraction"] == 0.5
        groups = _table(archive=archive, name="groups.tsv")
        assert [r["group_id"] for r in groups] == ["N0.HOG1", "N0.HOG2", "N0.HOG3"]
        assert groups[-1]["example_nonmatching_tail"] == "MNRS"
        proteins = _table(archive=archive, name="proteins.tsv")
        assert len(proteins) == 8
        by_id = {row["member_id"]: row for row in proteins}
        assert by_id["alpha_1"]["sequence"] == "MAAN"
        assert by_id["b3"]["call"] == "No match"
        assert by_id["b3"]["in_protein_denominator"] == "True"
        assert by_id["b3"]["terminal_residue"] == "S"
        assert by_id["c3"]["call"] == "Unavailable" and not by_id["c3"]["fasta_id"]
        assert by_id["c3"]["in_protein_denominator"] == "False"
        fasta = StringIO(archive.read("proteins.fasta").decode())
        records = SeqIO.to_dict(SeqIO.parse(fasta, "fasta"))
        assert len(records) == 7
        assert {key: str(rec.seq) for key, rec in records.items()} == {
            row["fasta_id"]: row["sequence"] for row in proteins if row["sequence"]
        }
        species = _table(archive=archive, name="species.tsv")
        assert species[-1]["match_fraction"] == "" and species[-1]["unavailable"] == "1"
        assert species[-2]["match_fraction"] == "0.0"
    part = motif_evidence_zip(query=query, total_groups=3, first_rank=2, last_rank=2)
    with ZipFile(BytesIO(part)) as archive:
        (group,) = _table(archive=archive, name="groups.tsv")
        assert group["group_rank"] == "2" and group["group_id"] == "N0.HOG2"
        assert {r["group_id"] for r in _table(archive=archive, name="proteins.tsv")} == {"N0.HOG2"}
    with pytest.raises(InputValidationError, match="rank range"):
        motif_evidence_zip(query=query, total_groups=3, first_rank=0)
    with pytest.raises(InputValidationError, match="changed"):
        motif_evidence_zip(query=query, total_groups=2)


def test_expression_evidence(
    expression_application_resource: Path, sequences: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Ensure RNA-seq measurements retain units and never inflate motif counts.

    Args:
        expression_application_resource: Schema-5 fixture with expression and mapping rows.
        sequences: Protein sequences for the fixture.
        monkeypatch: Reduces the context preview to one row.

    Returns:
        None. Checks missing evidence, mixed units and the full context export.
    """
    database = expression_application_resource / "duckdb/orthofinder_results.duckdb"
    with duckdb.connect(database=str(database)) as conn:
        conn.execute(
            "CREATE TABLE protein_sequences AS SELECT *, member_id || ' description' raw_header,"
            " 'source.faa' source_fasta FROM read_parquet(?)",
            [str(sequences)],
        )
        conn.execute(
            "INSERT INTO hog_memberships SELECT * FROM hog_memberships WHERE member_id='alpha_1'"
        )
        conn.execute(
            "INSERT INTO expression_context SELECT * REPLACE ('FPKM' AS expression_unit, "
            "0.0 AS expression_value, 'E-TEST-2' AS experiment_accession) "
            "FROM expression_context WHERE member_id='alpha_2'"
        )
        conn.execute(
            "UPDATE expression_member_summary SET expression_unit_count=2, "
            "selected_expression_units='FPKM;TPM' WHERE member_id='alpha_2'"
        )
        conn.execute(
            "INSERT INTO expression_member_mapping VALUES "
            "('test_run','Species_C','gamma_1','AMBIGUOUS',1,2,'G1;G2','', '', 'tie'),"
            "('test_run','Species_A','a3','MAPPED_UNIQUE',1,1,'GENEC','Gene C','','one gene')"
        )
        conn.execute(
            "INSERT INTO expression_context SELECT * REPLACE ('Species_B' AS species_label)"
            " FROM expression_context WHERE member_id='alpha_1'"
        )
    query = motif.MotifQuery(
        resource=open_resource(path=expression_application_resource),
        search=motif.validate_sequence_search(expression="N|GS", mode=motif.REGEX_C_TERMINAL),
        threshold=0.5,
        minimum_lineage_fraction=0.5,
    )
    (preview,) = motif.ranked_motif_groups(query=query, maximum_rows=1)
    assert preview["rna_observed_members"] == 2 and preview["analysis_sequence_count"] == 3
    scope = dict(resource=query.resource, group_type="HOG", hierarchy_node="N0")
    for table in (
        expression_member_evidence(**scope, group_id="N0.HOG1"),
        expression_selected_member_evidence(**scope, group_ids=("N0.HOG1",)).rows,
    ):
        by_id = {row["member_id"]: row for row in table}
        assert by_id["alpha_1"]["median_context_expression_value"] == 5.0
        for statistic in ("minimum", "maximum", "median"):
            assert by_id["alpha_2"][f"{statistic}_context_expression_value"] is None
    monkeypatch.setattr(motif_evidence, "_CONTEXT_PREVIEW", 1)
    check = motif_evidence.preview_rna_values(query=query, group_id="N0.HOG1", unit="TPM")
    assert check.truncated and len(check.rows) == 1
    with ZipFile(BytesIO(motif_evidence_zip(query=query, total_groups=3))) as archive:
        settings = json.loads(archive.read("search.json"))
        assert settings["sequence_source"] == "embedded"
        assert settings["effective_expression"] == "(?:N|GS)$"
        assert settings["rna_rows_by_unit"] == {"TPM": 3, "FPKM": 1}
        proteins = _table(archive=archive, name="proteins.tsv")
        assert len(proteins) == 8
        rows = {row["member_id"]: row for row in proteins}
        assert rows["alpha_1"]["rna_median"] == "5.0"
        assert rows["alpha_1"]["source_fasta"] == "source.faa"
        assert rows["alpha_2"]["rna_units"] == "FPKM;TPM"
        assert rows["alpha_2"]["rna_median"] == ""
        assert rows["beta_1"]["rna_evidence_status"] == "NOT_MAPPED"
        assert rows["gamma_1"]["rna_evidence_status"] == "AMBIGUOUS"
        assert rows["literal%member"]["rna_evidence_status"] == "NOT_ASSESSED"
        assert rows["a3"]["rna_evidence_status"] == "NO_EXPRESSION_RECORDS"
        (zero,) = _table(archive=archive, name="rna_seq_FPKM.tsv")
        assert float(zero["expression_value"]) == 0
        assert zero["member_id"] == "alpha_2" and zero["experiment_accession"] == "E-TEST-2"
        tpm = _table(archive=archive, name="rna_seq_TPM.tsv")
        assert len(tpm) == 3 and {r["expression_unit"] for r in tpm} == {"TPM"}
        assert {r["organism_part"] for r in tpm} == {"leaf", "root"}
        assert {r["group_id"] for r in tpm} == {"N0.HOG1"}
    data = motif_evidence_zip(query=query, total_groups=3, first_rank=2)
    with ZipFile(BytesIO(data)) as archive:
        assert not _table(archive=archive, name="rna_seq_TPM.tsv")
    small = motif_evidence_zip(query=query, total_groups=3, include_rna_values=False)
    with ZipFile(BytesIO(small)) as archive:
        assert not any(name.startswith("rna_seq_") for name in archive.namelist())
        assert "rna_median" in _table(archive=archive, name="proteins.tsv")[0]


def test_evidence_controls(
    expression_application_resource: Path, sequences: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Check that selecting a row changes the preview and ranks scope the ZIP.

    Args:
        expression_application_resource: Completed resource with RNA-seq measurements.
        sequences: Protein sequences for the fixture.
        monkeypatch: Configures the focused viewer.

    Returns:
        None. Checks preview filters, measurement display and the export buttons.
    """
    monkeypatch.setenv(launcher.RESOURCE_ENVIRONMENT_VARIABLE, str(expression_application_resource))
    monkeypatch.setenv(launcher.MODE_ENV, "motif")
    monkeypatch.setenv(launcher.TERMINAL_MOTIF_ENVIRONMENT_VARIABLE, str(sequences))
    test = AppTest.from_file(str(app.__file__), default_timeout=30).run()
    assert not test.exception and not test.error
    assert any("all 2 qualifying groups" in b.label for b in test.get("download_button"))
    assert test.dataframe[0].value.iloc[0]["Members with RNA-seq"] == 2
    assert next(box for box in test.checkbox if "RNA-seq values" in box.label).value
    test.session_state[test.dataframe[0].key] = {"selection": {"rows": [0]}}
    test.run()
    assert not test.exception
    assert "C-terminal 20 aa" in test.dataframe[1].value
    next(t for t in test.toggle if t.label == "Show full sequences").set_value(True).run()
    assert "MAAN" in set(test.dataframe[1].value["Sequence"])
    next(t for t in test.toggle if t.label.startswith("Show RNA-seq")).set_value(True).run()
    assert not test.exception and not test.error
    assert set(test.dataframe[-1].value["expression_value"]) == {1.0, 2.0, 8.0}
    assert {
        "Displayed proteins · TSV",
        "Displayed proteins · Excel",
        "RNA-seq preview · TSV",
        "RNA-seq preview · Excel",
    }.issubset({button.label for button in test.get("download_button")})
    next(t for t in test.toggle if "Only non-matches" in t.label).set_value(True).run()
    assert any("Every member" in item.value for item in test.info)
    next(t for t in test.toggle if "smaller range" in t.label).set_value(True).run()
    next(n for n in test.number_input if n.label == "First rank").set_value(2).run()
    assert any("ranks 2–2 of 2" in b.label for b in test.get("download_button"))
    next(n for n in test.number_input if n.label.startswith("Last rank")).set_value(1).run()
    assert any("Last rank must" in item.value for item in test.warning)
    assert not any("Download evidence" in b.label for b in test.get("download_button"))
    test.session_state[test.dataframe[0].key] = {"selection": {"rows": [1]}}
    test.run()
    assert not test.exception and not test.error
    assert any("No uniquely mapped" in item.value for item in test.info)


def test_scoped_legacy_export(application_resource: Path) -> None:
    """Keep comparison proteins and mixed paralogues without counting them twice.

    Args:
        application_resource: Database with a legacy orthogroup.

    Returns:
        None. Checks exact identifiers, duplicate removal and denominator membership.
    """
    database = application_resource / "duckdb/orthofinder_results.duckdb"
    with duckdb.connect(database=str(database)) as conn:
        conn.execute(
            "CREATE TABLE protein_sequences AS SELECT * FROM (VALUES "
            "('1','Species_A','p|1 aa','MAN'), ('2','Species_A','p2','M*AX'),"
            "('3','Species_C','p|1 aa','MNNR'),('4','Species_B','beta_1','MN'))"
            " t(internal_id,species_label,member_id,sequence)"
        )
        conn.execute(
            "INSERT INTO legacy_orthogroup_memberships "
            "SELECT 'test_run','LEGACY_ORTHOGROUP','','OG4','OG4','N0',"
            "species_label,member_id,'og.tsv',5 FROM protein_sequences WHERE internal_id!='4'"
        )
        conn.execute(
            "INSERT INTO legacy_orthogroup_memberships SELECT * "
            "FROM legacy_orthogroup_memberships WHERE member_id='p2'"
        )
    query = motif.MotifQuery(
        resource=open_resource(path=application_resource),
        search=motif.validate_sequence_search(expression="N", mode=motif.REGEX_ANYWHERE),
        group_type="LEGACY_ORTHOGROUP",
        analysis_species=("Species_A",),
        minimum_species=1,
        threshold=0.5,
        minimum_lineage_fraction=1.0,
        required_species=("Species_C",),
        required_lineages=(("Species_C", "Species_B"),),
        excluded_species=("Species_B",),
    )
    with ZipFile(BytesIO(motif_evidence_zip(query=query, total_groups=1))) as archive:
        (group,) = _table(archive=archive, name="groups.tsv")
        assert group["analysis_matching_fraction"] == "0.5"
        assert group["matching_sequence_count"] == "2"
        assert json.loads(archive.read("search.json"))["hierarchy_node"] == ""
        assert "rna_median" not in _table(archive=archive, name="proteins.tsv")[0]
        species = _table(archive=archive, name="species.tsv")
        assert species[0]["mixed_calls"] == "True"
        assert species[1]["primary_species"] == "False"
        a1, a2, c1, missing = sorted(
            _table(archive=archive, name="proteins.tsv"),
            key=lambda row: (row["species_label"], row["member_id"] == "p2"),
        )
        assert a1["fasta_id"] == "OG4|Species_A|p%7C1%20aa"
        assert a2["sequence_flags"] == "Internal stop; Terminal X"
        assert c1["fasta_id"] != a1["fasta_id"] and c1["matched_sequence"] == "N"
        assert c1["in_protein_denominator"] == "False"
        assert missing["call"] == "Unavailable"
        assert "Species_B" not in archive.read("proteins.fasta").decode()
    with pytest.raises(InputValidationError, match="offset"):
        motif.ranked_motif_groups(query=query, maximum_rows=1, offset=-1)


def test_rank_outside_preview(
    application_resource: Path, sequences: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Inspect a qualifying group beyond the page without enlarging the table.

    Args:
        application_resource: Database to populate beyond the minimum display limit.
        sequences: Matching protein sidecar.
        monkeypatch: Configures the focused viewer.

    Returns:
        None. Checks the last rank against the expected protein IDs.
    """
    database = application_resource / "duckdb/orthofinder_results.duckdb"
    with duckdb.connect(database=str(database)) as conn:
        conn.execute(
            "INSERT INTO hog_memberships SELECT run_id, group_type, hierarchy_node,"
            " 'copy' || i, legacy_orthogroup_id, gene_tree_parent_clade, species_label,"
            " member_id, source_file, source_row FROM hog_memberships CROSS JOIN range(9) t(i)"
            " WHERE group_id='N0.HOG1'"
        )
    monkeypatch.setenv(launcher.RESOURCE_ENVIRONMENT_VARIABLE, str(application_resource))
    monkeypatch.setenv(launcher.MODE_ENV, "motif")
    monkeypatch.setenv(launcher.TERMINAL_MOTIF_ENVIRONMENT_VARIABLE, str(sequences))
    test = AppTest.from_file(str(app.__file__), default_timeout=30).run()
    next(n for n in test.number_input if n.label == "Maximum groups").set_value(10).run()
    assert not test.exception and len(test.dataframe[0].value) == 10
    assert any("all 11 qualifying" in b.label for b in test.get("download_button"))
    next(n for n in test.number_input if "beyond" in n.label).set_value(11).run()
    assert not test.exception and not test.error
    assert set(test.dataframe[1].value["Protein ID"]) == {"literal%member", "gamma_1"}
    assert not any("RNA-seq values" in item.label for item in test.checkbox)


def test_invalid_protein_export(application_resource: Path, sequences: Path) -> None:
    """Reject broken FASTA records rather than adding an apparent extra protein.

    Args:
        application_resource: Completed synthetic OrthoFinder database.
        sequences: Matching sidecar used to populate the sequence relation.

    Returns:
        None. The export must reject an embedded FASTA header.
    """
    database = application_resource / "duckdb/orthofinder_results.duckdb"
    with duckdb.connect(database=str(database)) as conn:
        conn.execute(
            "CREATE TABLE protein_sequences AS SELECT * FROM read_parquet(?)", [str(sequences)]
        )
        conn.execute(
            "UPDATE protein_sequences SET sequence=? WHERE member_id='alpha_1'",
            ["MFN\n>unexpected\nMAN"],
        )
    query = motif.MotifQuery(
        resource=open_resource(path=application_resource),
        search=motif.validate_sequence_search(expression="N", mode=motif.EXACT_C_TERMINAL),
    )
    with pytest.raises(InputValidationError, match="Invalid FASTA"):
        motif_evidence_zip(query=query, total_groups=2)
    with pytest.raises(InputValidationError, match="Could not read RNA-seq"):
        motif_evidence.preview_rna_values(query=query, group_id="N0.HOG1", unit="TPM")
