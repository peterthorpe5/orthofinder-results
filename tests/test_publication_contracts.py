"""Exercise named CLI boundaries before any publication can start."""

import pytest

from orthofinder_results.cli import main

RUN = "--results-dir input --output-dir out --run-id fixture"
TREE = "--resource-dir resource --taxonomy-map map"


@pytest.mark.parametrize(
    ("action", "arguments", "message"),
    [
        (
            "inspect",
            "--results-dir in --inspection-output out --include-protein-sequences",
            "--include-protein-sequences",
        ),
        (
            "report",
            "--resource-dir in --report-output out --include-protein-sequences",
            "--include-protein-sequences",
        ),
        ("run", RUN + " --report-output wrong", "Report-only"),
        ("run", RUN + " --focus-proteins wrong", "--focus-proteins"),
        ("run", RUN + " --benchmark-proteins wrong", "--benchmark-proteins"),
        ("e3-precursor", RUN + " --benchmark-proteins wrong", "--benchmark-proteins"),
        ("coverage-tree", "", "--resource-dir"),
        ("coverage-tree", TREE + " --coverage-max-groups 0", "--coverage-max-groups"),
        ("coverage-tree", TREE + " --coverage-max-nodes 5001", "--coverage-max-nodes"),
        ("coverage-tree", TREE + " --results-dir invalid", "not valid"),
        ("coverage-tree", TREE + " --include-protein-sequences", "--include-protein-sequences"),
        *[
            (task, RUN + " --expression-aliases a.tsv", "--expression-manifest")
            for task in ("run", "e3-precursor", "dispersion-benchmark")
        ],
        *[
            (task, options, message)
            for task in ("e3-precursor", "dispersion-benchmark")
            for options, message in (
                ("", "required"),
                (RUN + " --alignment-dir wrong", "not valid"),
                (RUN + " --distance-group-type LEGACY_ORTHOGROUP", "HOG"),
                (RUN + " --distance-hierarchy-node N2", "N0"),
                (RUN + " --distance-source ALIGNED_SEQUENCE", "RESOLVED_GENE_TREE"),
                (RUN + " --distance-max-groups 1", "--distance-max-groups"),
            )
        ],
        ("dispersion-benchmark", RUN + " --benchmark-controls-per-group 51", "50"),
        ("dispersion-benchmark", RUN + " --benchmark-bootstrap-resamples 99", "100"),
    ],
)
def test_rejects_conflicting_publication(
    action: str, arguments: str, message: str, capsys: pytest.CaptureFixture[str]
) -> None:
    """Report the offending combination without opening any input or creating output."""
    with pytest.raises(SystemExit) as exit_status:
        main(argv=["--action", action, *arguments.split()])
    assert exit_status.value.code == 2
    assert message in capsys.readouterr().err.split("error: ")[-1]
