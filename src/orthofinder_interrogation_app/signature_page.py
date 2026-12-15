"""Protein Signature Analysis screens and checksum-bound OrthoFinder handovers."""

from __future__ import annotations

import io
import json
import logging
import os
import shlex
from pathlib import Path

import streamlit as st
from Bio import SeqIO

from orthofinder_results.errors import InputValidationError

from .launcher import JOBS_ENV, PROFILE_ENV, SIGNATURE_ENV, TERMINAL_MOTIF_ENVIRONMENT_VARIABLE
from .queries import OrthoFinderQueryService
from .signatures import check_installation, run_job
from .workbench_adapter import select_group_inputs, selected_group_fasta

LOGGER = logging.getLogger(__name__)
WORKBENCH = "Protein research workbench"
PAGES = (
    "Overview",
    "Signature explorer",
    "Explainable prediction",
    "Protein & Pfam",
    "Classes & roles",
    "Structures & folds",
    "Model & alignment explorer",
    "Orthology & partitions",
    WORKBENCH,
    "Canonical data & downloads",
    "Data quality & provenance",
    "Glossary & help",
)


def open_signatures(*, run_id: str, node: str, group: str) -> None:
    """Transfer the composite HOG key, never a previously filtered subset.

    Args:
        run_id: Exact run identifier used to scope the group keys.
        node: Node (str).
        group: Group (str).

    Returns:
        None.
    """
    st.session_state.update(
        {
            "app_page": "Protein signatures",
            "signature-hog-node": node,
            "signature-hog-id": group,
            "signature-hog-run": run_id,
        }
    )


def snapshot(
    *, service: OrthoFinderQueryService, profile: Path, node: str, group: str
) -> tuple[bytes, bytes]:
    """Bind a complete local HOG to the native sequence and taxonomic context format.

    Args:
        service: Read-only query service bound to the current run.
        profile: Signature workbench profile supplied at launch.
        node: Node (str).
        group: Group (str).

    Returns:
        FASTA bytes and a TSV context binding each sequence hash to the exact HOG.
    """
    from protein_signatures.workbench.config import load_config
    from protein_signatures.workbench.hogs import HogScope, hog_snapshot

    inputs = select_group_inputs(
        service=service,
        group_type="HOG",
        hierarchy_node=node,
        group_ids=(group,),
        maximum_groups=1,
    )
    source = os.environ.get(TERMINAL_MOTIF_ENVIRONMENT_VARIABLE)
    fasta = selected_group_fasta(
        service=service, inputs=inputs, sidecar=Path(source) if source else None
    )
    members = inputs.rename(columns={"input_id": "protein_id"})
    sequences = SeqIO.to_dict(SeqIO.parse(io.StringIO(fasta), "fasta"))
    members["sequence"] = [str(sequences[key].seq) for key in members.protein_id]
    members["sequence_sha256"] = ""
    scope = HogScope(run_id=service.resource.run_id, hierarchy_node=node, group_id=group)
    return hog_snapshot(config=load_config(path=profile), scope=scope, members=members)


def _handover(*, service: OrthoFinderQueryService, profile: Path) -> None:
    """Prepare discovery seeds, or take an exact family straight to analysis.

    Args:
        service: Read-only query service bound to the current run.
        profile: Signature workbench profile supplied at launch.

    Returns:
        None.
    """
    from protein_signature_app.hog_ui import use_hog_as_seeds

    run_id = service.resource.run_id
    if st.session_state.get("signature-hog-run") != run_id:
        st.session_state.pop("signature-hog-id", None)
        st.session_state.pop("signature-hog-node", None)
        st.session_state["signature-hog-run"] = run_id
    with st.expander(
        "Use an OrthoFinder HOG", expanded=bool(st.session_state.get("signature-hog-id"))
    ):
        st.caption(f"Run: {run_id}. All members included. Check the campaign separately.")
        left, right = st.columns((1, 3))
        node = left.text_input("Node", value="N0", key="signature-hog-node").strip()
        group = right.text_input("Exact HOG ID", key="signature-hog-id").strip()
        discover = st.button("Use as discovery seeds")
        analyse = st.button("Analyse the complete family")
        if not discover and not analyse:
            return
        try:
            fasta, context = snapshot(service=service, profile=profile, node=node, group=group)
        except Exception as error:
            LOGGER.warning("Cannot transfer HOG: %s", error)
            st.error(f"No family transferred: {error}")
            return
        st.session_state["signature-app-page"] = WORKBENCH
        st.session_state["wb-hog-snapshot"] = (fasta, context)
        if discover:
            use_hog_as_seeds(fasta=fasta, context=context)
        else:
            st.session_state["wb-family-source"] = "Current released HOG snapshot"
            st.session_state["wb-stage"] = "4. Analyse family"
        st.success(f"Transferred {group} at {node} with its sequence checksums.")


def _campaigns() -> None:
    """Show the approved command and its actual exit status, without free-form execution.

    Returns:
        None. Updates the current Streamlit view.
    """
    jobs = json.loads(os.environ.get(JOBS_ENV, "{}"))
    if not jobs:
        return
    with st.expander("Run a signature campaign or query"):
        name = st.selectbox("Configured job", options=tuple(jobs))
        st.code(shlex.join(["orthofinder-signatures", *jobs[name]]), language="bash")
        if st.button("Run configured job"):
            with st.spinner("Running signature command…"):
                code, output = run_job(name=name)
            if code:
                st.error(f"Command failed (exit {code}).")
            else:
                st.success("Command completed.")
            st.code(output, language=None)


def render_signatures(*, service: OrthoFinderQueryService) -> None:
    """Embed the pinned native screens while keeping the two data authorities distinct.

    Args:
        service: Read-only query service bound to the current run.

    Returns:
        None.
    """
    st.header("Protein signatures")
    try:
        check_installation()
        from protein_signature_app import app as native
    except (InputValidationError, ImportError) as error:
        st.info(str(error))
        return
    result = os.environ.get(SIGNATURE_ENV)
    configured = os.environ.get(PROFILE_ENV)
    profile = Path(configured) if configured else None
    _campaigns()
    if profile:
        _handover(service=service, profile=profile)
    else:
        st.caption("Add --signature-workbench-config to transfer a full HOG or run family tools.")
    if not result:
        st.info(
            "Add --signature-resource pointing at a completed Protein Signature campaign "
            "to explore signatures, models, structures, partitions and exports."
        )
        if profile:
            native.render_workbench(config_path=profile)
        return
    try:
        identity = native.result_inventory_identity(resource=Path(result))
        database = native._verified_app_database(resource=result, inventory_identity=identity)
        metadata = native.load_metadata(database=database)
    except Exception as error:
        st.error(f"Cannot verify the signature campaign: {error}")
        return
    st.session_state["help-result-metadata"] = metadata
    campaign = metadata.get("campaign", {}).get("campaign", {}).get("campaign_id", "unknown")
    st.caption(f"Signature campaign: {campaign} · independent of {service.resource.run_id}")
    page = st.selectbox("Signature view", PAGES, key="signature-app-page")
    with st.expander("How to use this view"):
        st.markdown(native.PAGE_HELP[page])
    if page == "Overview":
        native._render_overview(database=database, metadata=metadata, inventory_identity=identity)
    elif page == "Orthology & partitions":
        native._render_orthology(
            database=database, metadata=metadata, workbench_enabled=profile is not None
        )
    elif page == WORKBENCH:
        native.render_workbench(config_path=profile, database=database)
    elif page == "Glossary & help":
        native._render_glossary()
    elif page == "Classes & roles":
        native._render_classes(database=database, metadata=metadata)
    elif page == "Data quality & provenance":
        native._render_quality(database=database, metadata=metadata)
    else:
        renderer = {
            "Signature explorer": native._render_signatures,
            "Explainable prediction": native._render_explainable_ml,
            "Protein & Pfam": native._render_proteins,
            "Structures & folds": native._render_structures,
            "Model & alignment explorer": native._render_model_explorer,
            "Canonical data & downloads": native._render_canonical_data,
        }[page]
        renderer(database=database)
