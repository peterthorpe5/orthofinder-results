"""Launch-time contracts for the pinned Protein Signature Analysis package."""

from __future__ import annotations

import json
import logging
import os
import subprocess
import sys
import tempfile
import tomllib
from collections.abc import Sequence
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from orthofinder_results.errors import InputValidationError

from .launcher import JOBS_ENV, PROFILE_ENV, SIGNATURE_ENV

LOGGER = logging.getLogger(__name__)
INSTALL = "Install the integration with: python -m pip install -e '.[app,signatures]'"


def check_installation() -> None:
    """Require the release whose renderer and schema contracts are tested.

    Returns:
        None.
    """
    try:
        if version("protein-signature-analysis") == "0.5.0":
            return
    except PackageNotFoundError:
        pass
    raise InputValidationError(INSTALL)


def main(argv: Sequence[str] | None = None) -> int:
    """Run the native campaign CLI with schema 5 support in this process only.

    Args:
        argv: Named command-line options, or None to use the process arguments.

    Returns:
        Process exit status, with zero indicating success.
    """
    try:
        check_installation()
    except InputValidationError as error:
        LOGGER.error("%s", error)
        return 2
    from protein_signatures import cli, orthofinder_resource

    original = orthofinder_resource.SUPPORTED_RESOURCE_SCHEMAS
    try:
        # Schema 5 adds sequence/expression data. The reader still verifies every
        # manifest, output digest, required relation, schema and run identifier.
        orthofinder_resource.SUPPORTED_RESOURCE_SCHEMAS = original | {5}
        return cli.main(argv=argv)
    finally:
        orthofinder_resource.SUPPORTED_RESOURCE_SCHEMAS = original


def read_jobs(*, path: Path, protected: Sequence[Path]) -> dict[str, list[str]]:
    """Validate operator-defined argument vectors with the native CLI parser.

    Args:
        path: TOML file containing the allowed command arguments.
        protected: Completed resource directories that must remain read-only.

    Returns:
        Argument vectors keyed by the names available in the viewer.
    """
    from protein_signatures.cli import build_parser

    data = tomllib.loads(path.read_text(encoding="utf-8"))
    jobs = data.get("jobs")
    if not isinstance(jobs, dict) or not jobs or set(data) != {"jobs"}:
        raise InputValidationError("Define a non-empty [jobs] table.")
    for name, argv in jobs.items():
        if (
            not name.strip()
            or not isinstance(argv, list)
            or not argv
            or not all(isinstance(arg, str) and "\0" not in arg for arg in argv)
        ):
            raise InputValidationError(f"Expected named argument strings for {name}.")
        try:
            command = build_parser().parse_args(argv)
        except SystemExit as error:
            raise InputValidationError(f"Invalid signature job: {name}") from error
        for key, value in vars(command).items():
            if isinstance(value, Path) and key.startswith(
                ("output", "marker", "prepared_dir", "approval_marker", "campaign_dir")
            ):
                destination = value.expanduser().resolve()
                if any(destination.is_relative_to(root) for root in protected):
                    raise InputValidationError(f"{name}: keep outputs outside completed resources.")
    return jobs


def validate_settings(
    *, resource: Path, result: Path | None, profile: Path | None, jobs: Path | None
) -> dict[str, str]:
    """Validate optional inputs once and freeze named jobs for the viewer process.

    Args:
        resource: Completed OrthoFinder directory to protect against writes.
        result: Optional completed signature campaign directory.
        profile: Operator-supplied signature workbench profile.
        jobs: Optional TOML file of approved campaign commands.

    Returns:
        Environment overrides for the validated signature integration.
    """
    if result is profile is jobs is None:
        return {}
    check_installation()
    settings = {}
    protected = [resource.resolve()]
    try:
        if profile:
            from protein_signatures.workbench.config import load_config

            profile = profile.expanduser().resolve()
            config = load_config(path=profile)
            settings[PROFILE_ENV] = str(profile)
            if config.resource:
                configured = Path(config.resource).expanduser().resolve()
                if result and result.expanduser().resolve() != configured:
                    raise InputValidationError("Profile and explicit signature results disagree.")
                result = configured
        if result:
            from protein_signatures.publication import verify_completed_result

            result = result.expanduser().resolve()
            verify_completed_result(result_dir=result)
            protected.append(result)
            settings[SIGNATURE_ENV] = str(result)
        if profile:
            workspace = Path(config.workspace).expanduser().resolve()
            if any(workspace.is_relative_to(p) or p.is_relative_to(workspace) for p in protected):
                raise InputValidationError("Use a separate signature workspace outside results.")
        if jobs:
            settings[JOBS_ENV] = json.dumps(
                read_jobs(path=jobs.expanduser().resolve(), protected=protected)
            )
    except Exception as error:
        raise InputValidationError(f"Invalid signature configuration: {error}") from error
    return settings


def run_job(*, name: str) -> tuple[int, str]:
    """Run one frozen command without a shell and return a bounded diagnostic tail.

    Args:
        name: Name (str).

    Returns:
        Process exit code and the final 16 KiB of decoded diagnostic output.
    """
    jobs = json.loads(os.environ.get(JOBS_ENV, "{}"))
    if name not in jobs:
        raise InputValidationError("Select a configured signature command.")
    LOGGER.info("Starting signature job %s", name)
    with tempfile.TemporaryFile() as output:
        result = subprocess.run(
            [sys.executable, "-m", __name__, *jobs[name]],
            check=False,
            stdout=output,
            stderr=subprocess.STDOUT,
            stdin=subprocess.DEVNULL,
        )
        output.seek(max(0, output.tell() - 16_384))
        return result.returncode, output.read().decode("utf-8", errors="replace")


if __name__ == "__main__":
    raise SystemExit(main())
