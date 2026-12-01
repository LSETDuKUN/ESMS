"""Stage 5 UI 后端桥接服务层（严格复用 modules/ 核心科研逻辑，不在页面中复制算法）。"""

import os
from pathlib import Path

from .molecule_service import (
    IMPORT_STATUS_VALUES,
    MOLECULE_IMPORT_QUEUE_COLUMNS,
    MOLECULE_IMPORT_TEMPLATE_COLUMNS,
    MoleculeWorkbenchService,
    parse_mol_or_sdf_content,
)


def get_active_workbench_service() -> MoleculeWorkbenchService:
    """根据环境变量 `SOLVENT_DB_BASE_DIR`（测试沙盒）或默认项目根目录构建工作台服务实例。"""
    override = os.environ.get("SOLVENT_DB_BASE_DIR", "").strip()
    root = Path(override) if override else Path(__file__).resolve().parent.parent.parent
    return MoleculeWorkbenchService(base_dir=root)


__all__ = [
    "IMPORT_STATUS_VALUES",
    "MOLECULE_IMPORT_QUEUE_COLUMNS",
    "MOLECULE_IMPORT_TEMPLATE_COLUMNS",
    "MoleculeWorkbenchService",
    "get_active_workbench_service",
    "parse_mol_or_sdf_content",
]
