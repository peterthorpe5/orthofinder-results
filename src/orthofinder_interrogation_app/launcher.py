"""Named launcher for the standalone Streamlit application."""

from __future__ import annotations

import argparse
import logging
import os
import socket
import subprocess
import sys
from importlib.util import find_spec
from pathlib import Path
from typing import Sequence

from orthofinder_results.errors import InputValidationError, OrthoFinderResultsError
from orthofinder_results.io_utils import configure_logging

from .distance_data import default_cache_directory
from .resource import open_resource

_LOGGER = logging.getLogger("orthofinder_interrogation_app.launcher")
RESOURCE_ENVIRONMENT_VARIABLE = "ORTHOFINDER_RESULTS_RESOURCE"
LOG_ENVIRONMENT_VARIABLE = "ORTHOFINDER_RESULTS_APP_LOG"
TAXONOMY_ENVIRONMENT_VARIABLE = "ORTHOFINDER_RESULTS_TAXONOMY"
EXPECTED_TAXA_ENVIRONMENT_VARIABLE = "ORTHOFINDER_RESULTS_EXPECTED_TAXA"
FOCUS_ENVIRONMENT_VARIABLE = "ORTHOFINDER_RESULTS_FOCUS_PROTEINS"
CACHE_ENVIRONMENT_VARIABLE = "ORTHOFINDER_RESULTS_CACHE"
TERMINAL_MOTIF_ENVIRONMENT_VARIABLE = "ORTHOFINDER_RESULTS_TERMINAL_MOTIF_PARQUET"
MODE_ENV = "ORTHOFINDER_RESULTS_APP_MODE"
SIGNATURE_ENV = "ORTHOFINDER_RESULTS_SIGNATURE_RESOURCE"
PROFILE_ENV = "ORTHOFINDER_RESULTS_SIGNATURE_PROFILE"
JOBS_ENV = "ORTHOFINDER_RESULTS_SIGNATURE_JOBS"
RESEARCH_ENVIRONMENT_VARIABLE = "ORTHOFINDER_RESEARCH_CONFIG"
DEFAULT_PORT = 8501
MAX_AUTOMATIC_PORT_ATTEMPTS = 100


def build_parser(*, motif_only: bool = False) -> argparse.ArgumentParser:
    """Build the all-named-option application launcher parser.

    Args:
        motif_only: Whether to start the dedicated conservation interface.

    Returns:
        The all-named-option application launcher parser.
    """

    parser = argparse.ArgumentParser(
        prog="orthofinder-motif-conservation-app"
        if motif_only
        else "orthofinder-interrogation-app",
        description="Open a completed OrthoFinder resource in a read-only local application.",
    )
    parser.add_argument(
        "--resource-dir",
        required=True,
        type=Path,
        help="Completed resource directory or orthofinder_results.duckdb file.",
    )
    parser.add_argument("--server-address", default="127.0.0.1")
    parser.add_argument(
        "--server-port",
        type=int,
        help=(
            "Exact Streamlit port. When omitted, select the first available port from "
            f"{DEFAULT_PORT} upwards."
        ),
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        help="Optional persistent application log outside the immutable resource.",
    )
    parser.add_argument(
        "--taxonomy-map",
        type=Path,
        help="Optional reviewed taxonomy TSV sidecar; the resource is never modified.",
    )
    parser.add_argument(
        "--expected-taxa",
        type=Path,
        help="Optional reviewed expected-taxon TSV sidecar for coverage trees.",
    )
    parser.add_argument(
        "--focus-proteins",
        type=Path,
        help=(
            "Optional plain or gzip-compressed focus protein TSV. The packaged E3 "
            "authority is used when omitted."
        ),
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        help=(
            "Persistent sidecar cache for on-demand analyses. Defaults to the macOS "
            "Library cache or the Linux/XDG user cache; /tmp is never assumed."
        ),
    )
    parser.add_argument(
        "--terminal-motif-parquet",
        type=Path,
        help="Complete-proteome sequence Parquet for C-terminal motif conservation.",
    )
    parser.add_argument(
        "--headless",
        action="store_true",
        help="Do not ask Streamlit to open a browser automatically.",
    )
    if not motif_only:
        parser.add_argument(
            "--signature-resource", type=Path, help="Verified Protein Signature result directory."
        )
        parser.add_argument(
            "--signature-workbench-config", type=Path, help="Signature workbench TOML profile."
        )
        parser.add_argument(
            "--signature-jobs", type=Path, help="Operator-approved campaign commands (TOML)."
        )
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument(
        "--validate-only",
        action="store_true",
        help="Validate the resource, sidecars and research profile without binding a port "
        "or starting Streamlit. Suitable for server launch preflight checks.",
    )
    parser.add_argument(
        "--research-config",
        type=Path,
        help="Protein research TOML profile shared by the app and its worker.",
    )
    return parser


def motif_main(argv: Sequence[str] | None = None) -> int:
    """Start the dedicated conservation viewer with the full app's search engine.

    Args:
        argv: Named command-line options, or None to use the process arguments.

    Returns:
        Zero for successful validation or the viewer exit code; two for invalid input.
    """
    return main(argv=argv, motif_only=True)


def main(argv: Sequence[str] | None = None, *, motif_only: bool = False) -> int:
    """Validate the resource and launch Streamlit.

    Args:
        argv: Optional named command-line arguments.
        motif_only: Restrict the viewer to conservation and require sequences.

    Returns:
        Streamlit subprocess exit status, or two for a controlled error.
    """

    parser = build_parser(motif_only=motif_only)
    arguments = parser.parse_args(argv)
    if arguments.server_port is not None and not 1 <= arguments.server_port <= 65535:
        parser.error("--server-port must be between 1 and 65535.")
    configure_logging(log_path=arguments.log_file, verbose=arguments.verbose)
    if find_spec("streamlit") is None:
        _LOGGER.error(
            "Streamlit is not installed. Install the application dependencies with "
            "python -m pip install --editable '.[app]'."
        )
        return 2
    try:
        resource = open_resource(path=arguments.resource_dir)
        selected_port = (
            arguments.server_port or DEFAULT_PORT
            if arguments.validate_only
            else select_server_port(
                address=arguments.server_address,
                requested_port=arguments.server_port,
            )
        )
    except OrthoFinderResultsError as error:
        _LOGGER.error("Cannot launch application: %s", error)
        return 2
    environment = os.environ.copy()
    for key in (
        TERMINAL_MOTIF_ENVIRONMENT_VARIABLE,
        SIGNATURE_ENV,
        PROFILE_ENV,
        JOBS_ENV,
        LOG_ENVIRONMENT_VARIABLE,
        TAXONOMY_ENVIRONMENT_VARIABLE,
        EXPECTED_TAXA_ENVIRONMENT_VARIABLE,
        FOCUS_ENVIRONMENT_VARIABLE,
        RESEARCH_ENVIRONMENT_VARIABLE,
    ):
        environment.pop(key, None)
    environment[MODE_ENV] = "motif" if motif_only else "full"
    if not motif_only:
        from .signatures import validate_settings

        try:
            environment.update(
                validate_settings(
                    resource=resource.resource_path,
                    result=arguments.signature_resource,
                    profile=arguments.signature_workbench_config,
                    jobs=arguments.signature_jobs,
                )
            )
        except InputValidationError as error:
            _LOGGER.error("Signature settings: %s", error)
            return 2
    if arguments.research_config is not None:
        from .research.common import ResearchError, load_config

        try:
            profile = arguments.research_config.expanduser().resolve()
            research = load_config(path=profile)
            if research.workspace.is_relative_to(resource.resource_path):
                raise ResearchError("Research workspace must be outside the completed resource")
        except ResearchError as error:
            _LOGGER.error("Protein research profile is invalid: %s", error)
            return 2
        environment[RESEARCH_ENVIRONMENT_VARIABLE] = str(profile)
    environment[RESOURCE_ENVIRONMENT_VARIABLE] = str(resource.resource_path)
    cache_dir = (
        arguments.cache_dir.expanduser().resolve()
        if arguments.cache_dir is not None
        else default_cache_directory().resolve()
    )
    environment[CACHE_ENVIRONMENT_VARIABLE] = str(cache_dir)
    if arguments.log_file is not None:
        environment[LOG_ENVIRONMENT_VARIABLE] = str(arguments.log_file.expanduser().resolve())
    if arguments.taxonomy_map is not None:
        taxonomy_path = arguments.taxonomy_map.expanduser().resolve()
        if not taxonomy_path.is_file():
            _LOGGER.error("Taxonomy mapping is not a file: %s", taxonomy_path)
            return 2
        environment[TAXONOMY_ENVIRONMENT_VARIABLE] = str(taxonomy_path)
    if arguments.expected_taxa is not None:
        expected_path = arguments.expected_taxa.expanduser().resolve()
        if not expected_path.is_file():
            _LOGGER.error("Expected-taxon authority is not a file: %s", expected_path)
            return 2
        environment[EXPECTED_TAXA_ENVIRONMENT_VARIABLE] = str(expected_path)
    if arguments.focus_proteins is not None:
        focus_path = arguments.focus_proteins.expanduser().resolve()
        if not focus_path.is_file():
            _LOGGER.error("Focus protein authority is not a file: %s", focus_path)
            return 2
        environment[FOCUS_ENVIRONMENT_VARIABLE] = str(focus_path)
    motif_candidate = arguments.terminal_motif_parquet
    if motif_candidate is None and resource.resource_path.is_dir():
        bundled = resource.resource_path / "evidence" / "protein_sequences.parquet"
        if bundled.is_file():
            motif_candidate = bundled
    if motif_candidate is not None:
        from .terminal_motif import validate_sequence_sidecar

        try:
            motif_path = validate_sequence_sidecar(path=motif_candidate)
        except OrthoFinderResultsError as error:
            _LOGGER.error("Terminal-motif sequence resource is invalid: %s", error)
            return 2
        environment[TERMINAL_MOTIF_ENVIRONMENT_VARIABLE] = str(motif_path)
    elif motif_only or "protein_sequences" in resource.relations:
        from .terminal_motif import motif_species

        try:
            if not motif_species(resource=resource):
                raise InputValidationError("No species have sequence evidence.")
        except OrthoFinderResultsError as error:
            _LOGGER.error("Cannot start conservation search: %s", error)
            return 2
    if arguments.validate_only:
        print(f"VALID\t{resource.run_id}\t{resource.resource_path}")
        return 0
    app_path = Path(__file__).with_name("app.py").resolve()
    command = [
        sys.executable,
        "-m",
        "streamlit",
        "run",
        str(app_path),
        "--server.address",
        arguments.server_address,
        "--server.port",
        str(selected_port),
        "--server.headless",
        str(arguments.headless).lower(),
        "--browser.gatherUsageStats",
        "false",
    ]
    _LOGGER.info(
        "Launching read-only application: run=%s, address=%s, port=%s, cache=%s",
        resource.run_id,
        arguments.server_address,
        selected_port,
        cache_dir,
    )
    try:
        completed = subprocess.run(command, check=False, env=environment)
    except OSError as error:
        _LOGGER.error("Could not start Streamlit: %s", error)
        return 2
    return completed.returncode


def select_server_port(*, address: str, requested_port: int | None) -> int:
    """Return an exact free port or find a bounded automatic alternative.

    Args:
        address: Interface address passed to Streamlit.
        requested_port: User-requested exact port, or ``None`` for automatic selection.

    Returns:
        Available TCP port.

    Raises:
        InputValidationError: If the address is invalid or no acceptable port is free.
    """

    if requested_port is not None:
        if _port_available(address=address, port=requested_port):
            return requested_port
        raise InputValidationError(
            f"Requested port {requested_port} is already in use on {address}."
        )
    for port in range(DEFAULT_PORT, DEFAULT_PORT + MAX_AUTOMATIC_PORT_ATTEMPTS):
        if _port_available(address=address, port=port):
            if port != DEFAULT_PORT:
                _LOGGER.warning(
                    "Default port %s is unavailable; selected port %s.",
                    DEFAULT_PORT,
                    port,
                )
            return port
    raise InputValidationError(
        f"No free port was found on {address} from {DEFAULT_PORT} to "
        f"{DEFAULT_PORT + MAX_AUTOMATIC_PORT_ATTEMPTS - 1}."
    )


def _port_available(*, address: str, port: int) -> bool:
    """Return whether at least one resolved TCP address can be bound.

    Args:
        address: Network address on which the viewer will listen.
        port: Requested TCP port on the selected address.

    Returns:
        True if at least one resolved TCP address can be bound.
    """

    try:
        candidates = socket.getaddrinfo(
            address,
            port,
            type=socket.SOCK_STREAM,
            flags=socket.AI_PASSIVE,
        )
    except socket.gaierror as error:
        raise InputValidationError(f"Server address could not be resolved: {address}") from error
    for family, socket_type, protocol, _, socket_address in candidates:
        try:
            with socket.socket(family, socket_type, protocol) as probe:
                probe.bind(socket_address)
        except OSError:
            continue
        return True
    return False


if __name__ == "__main__":  # pragma: no cover - exercised through the console script
    raise SystemExit(main())
