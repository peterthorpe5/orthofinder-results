"""Optional, bounded, reference-relative evidence for C-terminal extensions."""

from __future__ import annotations

import logging
from collections.abc import Mapping, Sequence
from itertools import islice
from typing import Any

from Bio.Align import PairwiseAligner, substitution_matrices

from orthofinder_results.errors import InputValidationError

LOGGER = logging.getLogger(__name__)
MAX_CELLS = 8_000_000
MAX_OPTIMA = 32


def extension_evidence(
    *, reference: Mapping[str, Any], members: Sequence[Mapping[str, Any]], width: int = 20
) -> list[dict[str, Any]]:
    """Locate query residues after the reference's last aligned residue.

    Args:
        reference: Species-scoped reference member with a cleaned protein sequence.
        members: Protein calls for one group; missing data remain visible.
        width: Number of trailing residues to display, between 1 and 200.

    Returns:
        One record per member. An unknown overhang is distinct from zero.

    Raises:
        InputValidationError: Invalid reference, tail length or alignment budget.
    """
    target = str(reference.get("sequence") or "")
    if not target or not 1 <= width <= 200:
        raise InputValidationError("Choose an assessed reference and a tail width of 1–200.")
    queries = [str(row.get("sequence") or "") for row in members]
    if len(target) * sum(map(len, queries)) > MAX_CELLS:
        raise InputValidationError("Alignment budget exceeded. Narrow the protein filters.")
    matrix = substitution_matrices.load("BLOSUM62")
    alphabet = set(matrix.alphabet) - {"*"}
    if set(target) - alphabet:
        raise InputValidationError("Choose a reference without gaps, stops or unsupported letters.")
    aligner = PairwiseAligner(
        mode="global", substitution_matrix=matrix, open_gap_score=-10, extend_gap_score=-0.5
    )
    results = []
    for member, sequence in zip(members, queries, strict=True):
        start = None
        if not sequence:
            state = "No sequence"
        elif set(sequence) - alphabet:
            state = "Unsupported residues"
        else:
            # More than MAX_OPTIMA paths: do not infer uniqueness from a sample.
            ends = []
            for alignment in islice(aligner.align(target, sequence), MAX_OPTIMA + 1):
                ref_blocks, blocks = alignment.aligned
                anchored = len(ref_blocks) and ref_blocks[-1][1] == len(target)
                ends.append(int(blocks[-1][1]) if anchored else None)
            if len(ends) > MAX_OPTIMA or len(set(ends)) != 1:
                state = "Ambiguous alignment"
            elif ends[0] is None:
                state = "Reference end unpaired"
            else:
                start = ends[0]
                state = "Overhang" if start < len(sequence) else "Flush end"
        results.append(
            {
                "Reference species": reference["species_label"],
                "Reference ID": reference["member_id"],
                "Species": member["species_label"],
                "Protein ID": member["member_id"],
                "C-terminal tail": sequence[-width:],
                "State": state,
                "Overhang length (aa)": len(sequence) - start if start is not None else None,
                "Overhang": sequence[start:] if start is not None else None,
            }
        )
    LOGGER.info("Compared %d tails with reference %s", len(results), reference["member_id"])
    return results
