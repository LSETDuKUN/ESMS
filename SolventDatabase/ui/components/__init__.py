"""Stage 5 UI 可复用组件包。"""

from .molecule_card import render_molecule_detail_card, render_staged_candidate_card
from .property_table import format_property_dataframe_zh, render_property_section
from .status_explainer import (
    IMPORT_STATUS_INFO,
    MOLECULE_ROLE_INFO,
    PAGE_STATE_INFO,
    QUALITY_FLAG_INFO,
    SCREENING_OUTCOME_INFO,
    explain_import_status,
    explain_molecule_role,
    explain_quality_flags,
    explain_screening_outcome,
    format_readable_error,
    render_page_state_banner,
    render_screening_status_dictionary,
)
from .structure_viewer import (
    mol_to_png_bytes,
    mol_to_svg,
    render_2d_structure,
    render_uploaded_vs_canonical_structures,
)

__all__ = [
    "SCREENING_OUTCOME_INFO",
    "IMPORT_STATUS_INFO",
    "MOLECULE_ROLE_INFO",
    "QUALITY_FLAG_INFO",
    "PAGE_STATE_INFO",
    "explain_screening_outcome",
    "explain_import_status",
    "explain_molecule_role",
    "explain_quality_flags",
    "format_readable_error",
    "render_page_state_banner",
    "render_screening_status_dictionary",
    "mol_to_svg",
    "mol_to_png_bytes",
    "render_2d_structure",
    "render_uploaded_vs_canonical_structures",
    "format_property_dataframe_zh",
    "render_property_section",
    "render_molecule_detail_card",
    "render_staged_candidate_card",
]
