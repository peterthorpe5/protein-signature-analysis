"""Common task navigation, hand-offs and source-aware result inspection."""

from __future__ import annotations

import logging
import os
from pathlib import Path

import streamlit as st

from protein_signatures.exports import dataframe_to_tsv_bytes

from . import __version__
from .lookup import GROUP, PROTEIN, Matches, find_matches
from .suite_config import BROWSE, E3, OF, SIGNATURES, SUITE

LOGGER = logging.getLogger(__name__)
WORKBENCH = "Protein research workbench"
PAGE_TIPS = "Open the question-mark panels on the page and hover over table headings."
CONNECTION_TIPS = (
    PAGE_TIPS + " To connect other releases, restart with --e3-release or "
    "--orthofinder-resource in the suite environment. See docs/combined_app.md."
)
PAGES = {
    "Overview": "Check campaign size and evidence coverage",
    "Signature explorer": "Compare motifs, domains and enriched features",
    "Explainable prediction": "Interpret predictions and SHAP values",
    "Protein & Pfam": "Inspect labels and domains for one protein",
    "Classes & roles": "Compare target and background labels",
    "Structures & folds": "Review models and structural comparisons",
    "Model & alignment explorer": "Map signatures onto sequences and structures",
    "Orthology & partitions": "Check group membership and held-out blocks",
    WORKBENCH: "Open jobs, alignments and sequence analysis tools",
    "Canonical data & downloads": "Export evidence as TSV or Excel",
    "Data quality & provenance": "Inspect sources and missing evidence",
    "Glossary & help": "Explain terms and statistics",
}
AREA = "psa_suite_area"
FINDER = "psa_suite_task"
REQUEST = "psa_suite_open"
LAST = "psa_suite_previous"
RESULT = "psa_suite_results"
SOURCES = "psa_suite_sources"


def task_catalogue(*, sources: tuple[str, ...], campaign: bool) -> dict[str, tuple[str, str]]:
    """Use the installed viewers' native page keys and human-readable titles.

    Args:
        sources: Connected areas in display order.
        campaign: Whether a published signature result is available.

    Returns:
        Searchable labels mapped to their workspace and stable page ID.
    """
    tasks = {}
    if SIGNATURES in sources:
        for page, description in PAGES.items():
            if campaign or page == WORKBENCH:
                tasks[f"Signatures · {page}  —  {description}"] = (SIGNATURES, page)
    if E3 in sources:
        from e3app.page_guide import TASKS

        for page, description in TASKS.items():
            tasks[f"E3 · {page}  —  {description}"] = (E3, page)
    if OF in sources:
        from orthofinder_interrogation_app.app import _PAGE_LABELS, _PAGES

        for page in _PAGES:
            tasks[f"OrthoFinder · {_PAGE_LABELS[page]}"] = (OF, page)
    return tasks


def request_page(*, area: str, page: str = "", record: dict | None = None) -> None:
    """Defer routing until the next render, before any native widgets are built.

    Args:
        area: Destination workspace.
        page: Native page title or the default landing page.
        record: Selected membership from the same release, if any.
    """
    st.session_state[AREA] = area
    st.session_state[REQUEST] = (page, record)


def _choose_task(*, catalogue: dict[str, tuple[str, str]]) -> None:
    """Apply a selection from the searchable task catalogue.

    Args:
        catalogue: Labels and native routes for this session.
    """
    selected = st.session_state.get(FINDER)
    if selected in catalogue:
        area, page = catalogue[selected]
        request_page(area=area, page=page)
        st.session_state[FINDER] = None


def _activate(*, area: str) -> None:
    """Separate transient workbench state and route an optional exact selection.

    Args:
        area: The active workspace selected in the sidebar.
    """
    state = st.session_state
    if state.get(LAST) != area:
        for key in list(state):
            if not key.startswith("psa_suite_"):
                del state[key]
        state[LAST] = area
    page, record = state.pop(REQUEST, ("", None))
    if area == BROWSE and record:
        state["psa_suite_protein"] = record["protein_id"]
    if not page:
        return
    LOGGER.info("Opening %s / %s", area, page)
    if area == SIGNATURES:
        state["signature-app-page"] = page
        if record:
            state["signature-exact-protein"] = record["protein_id"]
    elif area == E3:
        from e3app.page_guide import open_group_expression, open_page

        if record and page == "Expression":
            from e3app.config import config_from_environment
            from e3app.resource_browser import source_identity

            open_group_expression(
                group_id=record["group_id"],
                identity=source_identity(config=config_from_environment()),
            )
        else:
            if record:
                state["signature_e3_group"] = record["group_id"]
            open_page(title=page)
    elif area == OF:
        from orthofinder_interrogation_app.app import _navigate_to, _open_group_in_explorer
        from orthofinder_interrogation_app.models import GroupKey

        if record:
            _open_group_in_explorer(
                key=GroupKey(
                    **{
                        field: str(record[field])
                        for field in ("run_id", "group_type", "hierarchy_node", "group_id")
                    }
                )
            )
        else:
            _navigate_to(page=page)


def navigation(*, campaign: bool, workbench: bool) -> str:
    """Render the fixed suite controls for all connected data sources.

    Args:
        campaign: A verified signature resource is configured.
        workbench: An independent signature workbench is configured.

    Returns:
        Selected workspace.
    """
    connected = os.environ.get(SUITE, "").split(",")
    sources = tuple(source for source in (E3, OF) if source in connected)
    if campaign or workbench:
        sources = (SIGNATURES, *sources)
    st.session_state[SOURCES] = sources
    catalogue = task_catalogue(sources=sources, campaign=campaign)
    with st.sidebar.container(key="psa_suite_nav"):
        st.caption(f"PROTEIN SIGNATURE ANALYSIS  /  {__version__}")
        area = st.selectbox(
            "Workspace",
            (BROWSE, *sources),
            key=AREA,
            help="Switching clears temporary selections and uploads. Saved jobs and the "
            "last shared lookup remain available.",
        )
        st.selectbox(
            "Find a task",
            list(catalogue),
            key=FINDER,
            index=None,
            placeholder="RNA-seq, Pfam, trees…",
            on_change=_choose_task,
            kwargs={"catalogue": catalogue},
            help="Search every connected page by name or task. The prefix identifies the source.",
        )
        if area != BROWSE:
            st.button(
                "Find across results",
                key="psa_suite_return",
                width="stretch",
                on_click=request_page,
                kwargs={"area": BROWSE},
                help="Return to the last shared lookup without running it again.",
            )
    _activate(area=area)
    return area


def render_companion(*, area: str) -> None:
    """Run only the selected viewer within the current Streamlit server.

    Args:
        area: Companion selected by the operator and user.

    Raises:
        ValueError: If the requested viewer is unknown.
    """
    if area == E3:
        from e3app.streamlit_app import render_app

        render_app(embedded=True)
    elif area == OF:
        from orthofinder_interrogation_app.app import main

        main(embedded=True)
    else:
        raise ValueError("Unknown companion.")


def _show_hits(*, source: str, matches: Matches) -> None:
    """Show labelled, bounded results and pass a selected native key onwards.

    Args:
        source: Owning application.
        matches: One independently retrieved preview.
    """
    rows = matches.rows
    noun = "record" if matches.count == 1 else "records"
    st.caption(f"{matches.release}  ·  Showing {len(rows):,} of {matches.count:,} {noun}")
    if rows.empty:
        st.info("No matching records in this lookup. Try the source’s own search for aliases.")
        return
    visible = rows.dropna(axis="columns", how="all")
    st.dataframe(
        visible,
        hide_index=True,
        width="stretch",
        column_config={
            field: st.column_config.Column(
                field.replace("_", " ").capitalize().replace(" id", " ID"),
                help=f"Published {source} field · {field}",
            )
            for field in visible.columns
        },
    )
    if source == E3:
        actions = (("Explain rank", "Protein & HOG search"), ("Group RNA-seq", "Expression"))
    elif source == OF:
        actions = (("Explore cluster", "Cluster explorer"),)
    else:
        actions = (("Inspect protein", "Protein & Pfam"),)
    fields = [
        name
        for name in ("protein_id", "group_id", "group_type", "hierarchy_node", "run_id")
        if name in rows
    ]
    choices = rows[fields].fillna("").astype(str).drop_duplicates().to_dict(orient="records")
    labels = {
        f"{index} · " + " · ".join(filter(None, row.values())): row
        for index, row in enumerate(choices, start=1)
    }
    selected = st.selectbox(
        f"Open a {source} record",
        list(labels),
        key=f"psa_match_{source}",
        index=0 if len(labels) == 1 else None,
        placeholder="Choose the matching record",
        help="Choose the exact protein or group, including its run and hierarchy where available.",
    )
    with st.container(horizontal=True):
        for label, page in actions:
            st.button(
                label,
                key=f"open_{source}_{page}",
                disabled=selected is None,
                on_click=request_page,
                kwargs={"area": source, "page": page, "record": labels.get(selected)},
            )
        st.download_button(
            "Download shown rows (TSV)",
            key=f"save_{source}",
            file_name=f"{source.replace(' ', '_')}_matches.tsv",
            data=dataframe_to_tsv_bytes(frame=rows.assign(source=source, release=matches.release)),
            mime="text/tab-separated-values",
            on_click="ignore",
        )


def render_lookup(*, database: Path | None) -> None:
    """Offer task shortcuts and exact searches across independent data sources.

    Args:
        database: Verified signature campaign, if connected.
    """
    sources = st.session_state[SOURCES]
    searchable = tuple(s for s in sources if s != SIGNATURES or database is not None)
    st.markdown(
        """<style>
        .st-key-suite_card_Protein {border-top: 4px solid #147b74;}
        .st-key-suite_card_E3 {border-top: 4px solid #4478bd;}
        .st-key-suite_card_OrthoFinder {border-top: 4px solid #8556ac;}
        .st-key-psa_search button[kind="primaryFormSubmit"] {
          background: #116860; border-color: #116860; color: white;}
        </style>""",
        unsafe_allow_html=True,
    )
    st.title("Find across results")
    st.caption("Search the connected releases or choose an analysis below.")
    with st.container(border=True):
        requested = st.session_state.pop("psa_suite_protein", None)
        previous = st.session_state.get(RESULT, (PROTEIN, "", {}))
        if requested:
            previous = (PROTEIN, requested, {})
        with st.form("psa_search", border=False):
            mode, entry, go = st.columns([2, 4, 1.4], vertical_alignment="bottom")
            scope = mode.selectbox(
                "Look for",
                (PROTEIN, GROUP),
                index=int(previous[0] == GROUP),
                key="psa_lookup_type",
                help="Use a protein identifier or one complete hierarchical or legacy group ID.",
            )
            term = entry.text_input(
                "Exact identifier",
                value=previous[1],
                key="psa_lookup_term",
                placeholder="e.g. Q5E916 or N0.HOG0003902",
                max_chars=200,
                help="Paste one ID with the original spelling and leading zeroes.",
            )
            submitted = go.form_submit_button("Search", type="primary", width="stretch")
        with st.popover("❓ What does a match mean?"):
            st.markdown(
                "**Signatures** uses published protein IDs and membership records. "
                "**E3** looks for group membership and group IDs. **OrthoFinder** also "
                "checks supported aliases. Follow a match to inspect the underlying evidence."
            )
            st.write(
                "A HOG number belongs to one run and hierarchy. Two runs can reuse the "
                "same number for different proteins. Check members and sequences before "
                "comparing results. Counts refer to records in each source."
            )
            st.write(
                "A missing match can reflect naming or coverage. Each preview shows up to "
                "200 records. Open the original page for full queries and downloads."
            )
    if requested:
        submitted, term, scope = True, requested, PROTEIN
    if submitted and not term.strip():
        st.session_state.pop(RESULT, None)
        st.warning("Enter one protein or group identifier before searching.")
    elif submitted:
        results = {}
        for source in searchable:
            try:
                with st.spinner(f"Checking {source}…"):
                    results[source] = find_matches(
                        source=source, term=term, scope=scope, database=database
                    )
            except Exception as error:
                LOGGER.exception("Lookup failed for %s", source)
                results[source] = str(error)
            st.session_state.pop(f"psa_match_{source}", None)
        st.session_state[RESULT] = (scope, term.strip(), results)
    if RESULT in st.session_state:
        applied, value, results = st.session_state[RESULT]
        st.subheader(f"{applied} matches · {value}")
        for source, result in results.items():
            with st.container(border=True):
                st.markdown(f"**{source}**")
                if isinstance(result, str):
                    st.warning(f"Lookup unavailable. {result}")
                else:
                    _show_hits(source=source, matches=result)
    st.subheader("Start an analysis")
    shortcuts = {
        SIGNATURES: ("Overview", "Signature explorer", "Model & alignment explorer", WORKBENCH)
        if database
        else (WORKBENCH,),
        E3: (
            "Computational recommendations",
            "Protein & HOG search",
            "Expression",
            "Protein feature browser",
        ),
        OF: ("Find a protein", "Find groups", "Compare clusters", "RNA-seq explorer"),
    }
    descriptions = {
        SIGNATURES: "Inspect signatures, sequence features and model evidence.",
        E3: "Explain ranks and review expression, confidence and pockets.",
        OF: "Explore clusters, species coverage, trees and distances.",
    }
    for column, source in zip(st.columns(len(sources)), sources, strict=True):
        with column.container(border=True, key=f"suite_card_{source.split()[0]}"):
            st.subheader(source)
            st.caption(descriptions[source])
            for page in shortcuts[source]:
                st.button(
                    page,
                    key=f"landing_{source}_{page}",
                    width="stretch",
                    on_click=request_page,
                    kwargs={"area": source, "page": page},
                )


def render_geometry(*, protein_id: str, payload: bytes, filename: str) -> None:
    """Pass the exact selected model bytes to the E3 geometry controls.

    Args:
        protein_id: Current signature protein.
        payload: Uncompressed model from the existing model viewer.
        filename: Original format-bearing filename.
    """
    if E3 in st.session_state.get(SOURCES, ()):
        from e3app.whatres import WhatResTarget
        from e3app.whatres_ui import render_whatres

        target = WhatResTarget(label=protein_id, content=payload, filename=filename)
        render_whatres(models=(target,), key="signature_geometry")


def related_protein(*, protein_id: str) -> None:
    """Offer the same exact ID for a fresh lookup in the connected sources.

    Args:
        protein_id: Identifier confirmed in the current campaign inventory.
    """
    st.button(
        "Find this protein across results",
        key="psa_related",
        on_click=request_page,
        kwargs={"area": BROWSE, "record": {"protein_id": protein_id}},
        disabled=len(protein_id) > 200 or not protein_id.isprintable(),
        help="Look up this published ID separately in each connected release. "
        "Check the species and membership of each result.",
    )
