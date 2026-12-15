"""Exact lookups with a separate, bounded evidence table for each release."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from .backend import load_metadata, query_dataframe
from .suite_config import E3, OF, SIGNATURES

LOGGER = logging.getLogger(__name__)
LIMIT = 200
PROTEIN = "Protein"
GROUP = "HOG / OG"


@dataclass(frozen=True, kw_only=True)
class Matches:
    """A preview, its release label and its complete pre-limit row count."""

    release: str
    count: int
    rows: pd.DataFrame


def _preview(*, frame: pd.DataFrame, release: str) -> Matches:
    """Separate complete SQL counts from the rows shown or downloaded.

    Args:
        frame: Bounded result with a window count.
        release: Release label displayed with this result.

    Returns:
        Preview retaining all original identifiers.
    """
    count = 0 if frame.empty else int(frame.iloc[0]["_total"])
    return Matches(release=release, count=count, rows=frame.drop(columns="_total"))


def _signature_matches(*, database: Path, term: str, group: bool) -> Matches:
    """Look up canonical proteins and any recorded run-specific memberships.

    Args:
        database: Verified signature database.
        term: Literal identifier.
        group: Whether the term describes a group.

    Returns:
        Matching protein and membership records.
    """
    field = "m.group_id" if group else "p.protein_id"
    frame = query_dataframe(
        database=database,
        sql=(
            "SELECT p.protein_id, p.sequence_length, m.species_label, m.run_id, "
            "m.group_type, m.hierarchy_node, m.group_id, count(*) OVER () AS _total "
            "FROM proteins p LEFT JOIN orthofinder_memberships m USING (protein_id) "
            f"WHERE {field} = ? ORDER BY p.protein_id, m.run_id, m.group_type, "
            "m.hierarchy_node, m.group_id LIMIT ?"
        ),
        parameters=(term, LIMIT),
    )
    metadata = load_metadata(database=database)
    campaign = metadata.get("campaign", {}).get("campaign", {})
    return _preview(frame=frame, release=campaign.get("campaign_id") or database.parent.name)


def _orthofinder_matches(*, term: str, group: bool) -> Matches:
    """Preserve the run, group type and hierarchy node for navigation.

    Args:
        term: Literal identifier.
        group: Whether the term describes a group.

    Returns:
        Matches with the original composite keys and alias evidence.
    """
    import os

    from orthofinder_interrogation_app.models import ProteinSearchFilters
    from orthofinder_interrogation_app.queries import OrthoFinderQueryService
    from orthofinder_interrogation_app.resource import connect_read_only, open_resource

    resource = open_resource(path=Path(os.environ["ORTHOFINDER_RESULTS_RESOURCE"]))
    if group:
        with connect_read_only(database_path=resource.database_path) as connection:
            frame = connection.execute(
                "SELECT run_id, group_type, hierarchy_node, group_id, member_count, "
                "species_count, count(*) OVER () AS _total FROM group_statistics "
                "WHERE run_id = ? AND group_id = ? ORDER BY group_type, hierarchy_node LIMIT ?",
                (resource.run_id, term, LIMIT),
            ).fetchdf()
        return _preview(frame=frame, release=resource.run_id)
    hits = OrthoFinderQueryService(resource=resource).search_proteins(
        filters=ProteinSearchFilters(query=term, match_mode="EXACT", maximum_rows=LIMIT)
    )
    return Matches(release=resource.run_id, count=hits.total_rows, rows=pd.DataFrame(hits.rows))


def _e3_matches(*, term: str, group: bool) -> Matches:
    """Look up stored group identities using only the E3 membership authorities.

    Args:
        term: Literal identifier.
        group: Whether the term describes a group.

    Returns:
        Distinct matching group IDs from this release.

    Raises:
        ValueError: When protein membership was not supplied.
    """
    from e3app.config import config_from_environment
    from e3app.data import open_resource
    from e3app.evidence_inspector import MEMBERSHIP
    from e3app.group_lookup import find_exact_groups
    from e3app.protein_dossier import resolve_search_groups
    from e3app.result_queries import build_search_queries, resource_schema

    config = config_from_environment()
    with open_resource(config=config) as connection:
        schema = resource_schema(connection=connection)
        if group:
            ids = find_exact_groups(connection=connection, terms=(term,), schema=schema)
        else:
            members = {k: schema[k] for k in MEMBERSHIP if k in schema}
            if not members:
                raise ValueError("This E3 release has no protein membership tables.")
            queries = build_search_queries(
                connection=connection, terms=(term,), mode="exact", schema=members
            )
            ids = resolve_search_groups(connection=connection, queries=queries, schema=members)
    path = config.source_path
    label = path.name
    if path.name == "e3_integrated_resource.duckdb":
        folder = path.parent
        if folder.name == "duckdb":
            folder = folder.parent
        if folder.name == "10_integrated_resource":
            folder = folder.parent
        label = folder.name or label
    return Matches(
        release=label,
        count=len(ids),
        rows=pd.DataFrame({"group_id": ids[:LIMIT]}),
    )


def find_matches(*, source: str, term: str, scope: str, database: Path | None) -> Matches:
    """Search one source independently, with no automatic equivalence between runs.

    Args:
        source: Selected analysis area.
        term: One identifier, supplied as a query parameter.
        scope: Protein or group.
        database: Verified campaign database when available.

    Returns:
        Matching records and their release identity.

    Raises:
        ValueError: If the term, scope or source is invalid.
    """
    value = term.strip()
    if not value or len(value) > 200 or not value.isprintable():
        raise ValueError("Enter a single identifier of up to 200 printable characters.")
    if scope not in (PROTEIN, GROUP):
        raise ValueError("Select protein or group lookup.")
    LOGGER.info("Looking up %s in %s", scope, source)
    if source == SIGNATURES and database is not None:
        return _signature_matches(database=database, term=value, group=scope == GROUP)
    if source == E3:
        return _e3_matches(term=value, group=scope == GROUP)
    if source == OF:
        return _orthofinder_matches(term=value, group=scope == GROUP)
    raise ValueError("Select an available source.")
