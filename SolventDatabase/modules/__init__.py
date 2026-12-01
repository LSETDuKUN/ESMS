"""SolventDatabase 核心功能模块包。"""

from .csv_io import read_csv_safe, write_csv_safe
from .data_validator import (
    evaluate_screening_eligibility,
    infer_provenance_tier,
    load_property_dictionary,
    normalize_property_name,
    parse_quality_flags,
    standardize_property_unit,
    validate_record,
)
from .database import SolventDatabaseManager
from .descriptor_calculator import (
    DESCRIPTOR_COLUMNS,
    calculate_3d_vdw_volume,
    calculate_descriptors,
    get_pca_feature_columns,
)
from .descriptor_scaler import standardize_descriptors
from .duplicate_checker import DuplicateRegistry, merge_semicolon_tags
from .fingerprint_calculator import (
    build_fingerprint_datasets,
    calculate_morgan_fingerprint,
    compute_tanimoto_similarity,
    search_similar_molecules,
)
from .functional_group import (
    build_functional_group_matrix,
    identify_functional_groups,
    verify_rule_examples,
)
from .import_pipeline import PubChemImportPipeline
from .import_report import ImportReportBundle
from .molecule_search import PubChemMoleculeSearcher
from .property_collector import (
    PILOT_MOLECULE_IDS,
    STAGE3_2_P0_PROPERTIES,
    STAGE3_2_P1_PROPERTIES,
    PropertyCollectionManager,
)
from .pubchem_client import PubChemClient
from .safe_storage import (
    REVIEW_HISTORY_COLUMNS,
    AuditTrailLogger,
    acquire_db_write_lock,
    compute_file_sha256,
    create_db_backup,
    restore_db_backup,
    snapshot_core_db_hashes,
    write_csv_atomic,
)
from .screening_admission import (
    EVIDENCE_GRADE_RANK,
    AdmissionTaskSpec,
    ScreeningAdmissionEngine,
    assign_evidence_grade,
)
from .stage2_pipeline import Stage2DescriptorPipeline
from .stage3_2_1_auditor import (
    TARGET_ADMISSION_POLICIES,
    Stage321ReadOnlyAuditor,
    classify_record_provenance_tier,
    evaluate_strict_screening_eligibility,
)
from .stage3_2_2_repair import Stage322ControlledRepairRunner
from .structure_parser import inspect_chemical_state, parse_molecule

__all__ = [
    "read_csv_safe",
    "write_csv_safe",
    "parse_molecule",
    "inspect_chemical_state",
    "DESCRIPTOR_COLUMNS",
    "calculate_descriptors",
    "calculate_3d_vdw_volume",
    "get_pca_feature_columns",
    "standardize_descriptors",
    "calculate_morgan_fingerprint",
    "compute_tanimoto_similarity",
    "build_fingerprint_datasets",
    "search_similar_molecules",
    "identify_functional_groups",
    "verify_rule_examples",
    "build_functional_group_matrix",
    "validate_record",
    "standardize_property_unit",
    "load_property_dictionary",
    "normalize_property_name",
    "evaluate_screening_eligibility",
    "infer_provenance_tier",
    "parse_quality_flags",
    "AdmissionTaskSpec",
    "ScreeningAdmissionEngine",
    "assign_evidence_grade",
    "EVIDENCE_GRADE_RANK",
    "Stage322ControlledRepairRunner",
    "PropertyCollectionManager",
    "PILOT_MOLECULE_IDS",
    "STAGE3_2_P0_PROPERTIES",
    "STAGE3_2_P1_PROPERTIES",
    "DuplicateRegistry",
    "merge_semicolon_tags",
    "SolventDatabaseManager",
    "PubChemClient",
    "REVIEW_HISTORY_COLUMNS",
    "AuditTrailLogger",
    "acquire_db_write_lock",
    "compute_file_sha256",
    "create_db_backup",
    "restore_db_backup",
    "snapshot_core_db_hashes",
    "write_csv_atomic",
    "PubChemMoleculeSearcher",
    "PubChemImportPipeline",
    "ImportReportBundle",
    "Stage2DescriptorPipeline",
    "Stage321ReadOnlyAuditor",
    "evaluate_strict_screening_eligibility",
    "classify_record_provenance_tier",
    "TARGET_ADMISSION_POLICIES",
]
