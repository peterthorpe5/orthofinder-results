"""Integration against real, synthetic campaigns; no release data required."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from orthofinder_interrogation_app import app, launcher, signature_page, signatures
from orthofinder_results.errors import InputValidationError

pytest.importorskip("protein_signature_app")


@pytest.fixture(scope="module")
def campaign(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Build the actual upstream toy example in an isolated scratch directory."""
    root = tmp_path_factory.mktemp("signature")
    source = Path(__file__).resolve().parents[1] / "examples/signature_demo"
    shutil.copytree(src=source, dst=root / "inputs")
    result = root / "result"
    assert (
        signatures.main(
            argv=[
                "run-all",
                "--config",
                str(root / "inputs/campaign.yaml"),
                "--output-dir",
                str(result),
                "--threads",
                "1",
            ]
        )
        == 0
    )
    return result


def test_all_native_views(
    campaign: Path, application_resource: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Open every embedded native page against an independently verified campaign."""
    env = signatures.validate_settings(
        resource=application_resource, result=campaign, profile=None, jobs=None
    )
    monkeypatch.setenv(launcher.SIGNATURE_ENV, env[launcher.SIGNATURE_ENV])
    monkeypatch.setenv(launcher.RESOURCE_ENVIRONMENT_VARIABLE, str(application_resource))
    test = AppTest.from_file(str(app.__file__), default_timeout=90).run()
    next(b for b in test.button if b.label == "Explore protein signatures").click().run()
    for page in signature_page.PAGES:
        assert not test.exception and not test.error, page
        test.selectbox(key="signature-app-page").set_value(page).run()
        assert not test.exception and not test.error, page
        assert any("minimal_e3_fbox_demo" in c.value for c in test.caption)
        assert test.session_state["signature-app-page"] == page


def test_schema_five_compatibility(schema3_resource: Path, tmp_path: Path) -> None:
    """Validate a real schema-5 publication; retain upstream checks on altered outputs."""
    from protein_signatures import orthofinder_resource

    source = Path(__file__).resolve().parents[1] / "examples/signature_demo"
    inputs = tmp_path / "inputs"
    shutil.copytree(src=source, dst=inputs)
    config = inputs / "campaign.yaml"
    config.write_text(
        config.read_text().replace(
            "resource_dir: null", f"resource_dir: {json.dumps(str(schema3_resource))}"
        )
    )
    assert json.loads((schema3_resource / "run_manifest.json").read_text())["schema_version"] == 5
    commands = ["validate", "--config", str(config)]
    # The two independent examples have no common IDs by default.
    assert signatures.main(argv=commands) != 0
    for path in inputs.iterdir():
        if path.suffix in {".faa", ".tsv"}:
            path.write_text(path.read_text().replace("fbox01", "protA"))
    assert signatures.main(argv=commands) == 0
    assert 5 not in orthofinder_resource.SUPPORTED_RESOURCE_SCHEMAS
    with (schema3_resource / "duckdb/orthofinder_results.duckdb").open("ab") as handle:
        handle.write(b"changed")
    assert signatures.main(argv=commands) != 0


def test_operator_settings(
    tmp_path: Path, application_resource: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Freeze approved commands, rejecting unknown jobs, bad arguments and unsafe roots."""
    profile = tmp_path / "profile.toml"
    jobs = tmp_path / "jobs.toml"
    profile.write_text(f'workspace = "{tmp_path}/jobs"\n')
    jobs.write_text('[jobs]\nProfile = ["describe-profile", "--profile", "e3"]\n')
    options = dict(resource=application_resource, result=None, profile=profile, jobs=jobs)
    env = signatures.validate_settings(**options)
    monkeypatch.setenv(launcher.JOBS_ENV, env[launcher.JOBS_ENV])
    assert signatures.run_job(name="Profile")[0] == 0
    with pytest.raises(InputValidationError):
        signatures.run_job(name="Other")
    for invalid in (
        "",
        "[jobs]\na=2",
        "[jobs]\na=['unknown']",
        f"[jobs]\na=['run-all','--config','example','--output-dir','{application_resource}/sub']",
    ):
        jobs.write_text(invalid)
        with pytest.raises(InputValidationError):
            signatures.validate_settings(**options)
    profile.write_text(f'workspace = "{application_resource}/jobs"')
    with pytest.raises(InputValidationError, match="outside"):
        signatures.validate_settings(**options)
    error = launcher.main(
        argv=[
            "--resource-dir",
            str(application_resource),
            "--signature-workbench-config",
            str(profile),
            "--validate-only",
        ]
    )
    assert error == 2
    monkeypatch.setattr(signatures, "version", lambda _: "0.4.0")
    assert signatures.main(argv=["validate"]) == 2
    test = AppTest.from_file(str(app.__file__), default_timeout=45)
    monkeypatch.setenv(launcher.RESOURCE_ENVIRONMENT_VARIABLE, str(application_resource))
    test.run().sidebar.radio[0].set_value("Protein signatures").run()
    assert any("pip install" in c.value for c in test.info)


def test_handover(
    tmp_path: Path, application_resource: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Carry a complete local family and its checksums to the native workbench."""
    import hashlib

    import pyarrow as pa
    import pyarrow.parquet as pq

    sidecar = tmp_path / "seq.parquet"
    pq.write_table(
        table=pa.table(
            {
                "internal_id": ["0_0", "0_1", "1_0"],
                "species_label": ["Species_A", "Species_A", "Species_B"],
                "member_id": ["alpha_1", "alpha_2", "beta_1"],
                "sequence": ["MFRVVKANTYIN", "MQGGGQQQQQGN", "MWLKSTEDGKWN"],
            }
        ),
        where=sidecar,
    )
    profile = tmp_path / "profile.toml"
    profile.write_text(f'workspace = "{tmp_path}/work"')
    monkeypatch.setenv(launcher.RESOURCE_ENVIRONMENT_VARIABLE, str(application_resource))
    monkeypatch.setenv(launcher.TERMINAL_MOTIF_ENVIRONMENT_VARIABLE, str(sidecar))
    monkeypatch.setenv(launcher.PROFILE_ENV, str(profile))
    test = AppTest.from_file(str(app.__file__), default_timeout=60).run()
    test.sidebar.radio[0].set_value("C-terminal motif conservation").run()
    test.segmented_control[0].set_value("Protein & group explorer").run()
    next(b for b in test.button if "Open complete HOG" in b.label).click().run()
    assert not test.exception
    next(b for b in test.button if "Analyse the complete family" in b.label).click().run()
    assert not test.exception and not test.error
    fasta, context = test.session_state["wb-hog-snapshot"]
    assert fasta.count(b">") == 3
    assert b"N0.HOG1" in context and b"Species_A" in context
    assert hashlib.sha256(b"MFRVVKANTYIN").hexdigest().encode() in context
    next(b for b in test.button if "Use as discovery seeds" in b.label).click().run()
    assert test.session_state["wb-seeds"] == fasta
    test.text_input(key="signature-hog-id").set_value("N0.HOG2").run()
    next(b for b in test.button if "Use as discovery seeds" in b.label).click().run()
    assert any("No family transferred" in item.value for item in test.error)
