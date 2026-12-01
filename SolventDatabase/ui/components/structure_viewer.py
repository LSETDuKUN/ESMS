"""RDKit 二维分子结构预览与上传原图/规范化重绘对比组件 (Stage 5.1 & 5.2)。

缓存策略（任务书 9.3 节）：
- RDKit 二维结构矢量图 (SVG) 与位图 (PNG) 仅依赖确定性的结构字符串，使用 `@st.cache_data` 安全缓存；
- 支持保留 ChemDraw 导出的原始二维坐标 (`preserve_coords=True`) 与 RDKit 标准重排二维坐标并排对比核验。
"""

from __future__ import annotations

from io import BytesIO

import streamlit as st
from rdkit import Chem
from rdkit.Chem import AllChem, Draw
from rdkit.Chem.Draw import rdMolDraw2D


def _build_mol_for_drawing(
    smiles_or_inchi: str = "",
    mol_block: str = "",
    preserve_coords: bool = False,
) -> Chem.Mol | None:
    if mol_block and mol_block.strip():
        mol = Chem.MolFromMolBlock(mol_block, sanitize=True, removeHs=False)
        if mol is None:
            return None
        mol = Chem.RemoveHs(mol)
        if not preserve_coords or mol.GetNumConformers() == 0:
            AllChem.Compute2DCoords(mol)
        return mol

    text = (smiles_or_inchi or "").strip()
    if not text:
        return None
    if text.startswith("InChI="):
        mol = Chem.inchi.MolFromInchi(text, sanitize=True, removeHs=True)
    else:
        mol = Chem.MolFromSmiles(text, sanitize=True)
    if mol is None:
        return None
    mol = Chem.RemoveHs(mol)
    AllChem.Compute2DCoords(mol)
    return mol


@st.cache_data(show_spinner=False, max_entries=512)
def mol_to_svg(
    smiles_or_inchi: str = "",
    mol_block: str = "",
    width: int = 340,
    height: int = 240,
    preserve_coords: bool = False,
) -> str:
    """将 SMILES/InChI 或 MolBlock 渲染为高清透明背景 SVG 矢量图。"""
    mol = _build_mol_for_drawing(
        smiles_or_inchi=smiles_or_inchi,
        mol_block=mol_block,
        preserve_coords=preserve_coords,
    )
    if mol is None:
        return ""
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = drawer.drawOptions()
    opts.addStereoAnnotation = True
    opts.padding = 0.08
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


@st.cache_data(show_spinner=False, max_entries=512)
def mol_to_png_bytes(
    smiles_or_inchi: str = "",
    mol_block: str = "",
    width: int = 420,
    height: int = 300,
    preserve_coords: bool = False,
) -> bytes:
    """将分子结构导出为 300 DPI 级别 PNG 字节流，用于网页显示或论文插图下载。"""
    mol = _build_mol_for_drawing(
        smiles_or_inchi=smiles_or_inchi,
        mol_block=mol_block,
        preserve_coords=preserve_coords,
    )
    if mol is None:
        return b""
    img = Draw.MolToImage(mol, size=(width, height))
    buf = BytesIO()
    img.save(buf, format="PNG")
    return buf.getvalue()


def render_2d_structure(
    smiles_or_inchi: str = "",
    mol_block: str = "",
    caption: str = "",
    width: int = 340,
    height: int = 240,
    preserve_coords: bool = False,
    download_key: str = "",
) -> None:
    """在 Streamlit 容器中展示二维化学结构图，并可选提供 PNG 下载按钮。"""
    png_data = mol_to_png_bytes(
        smiles_or_inchi=smiles_or_inchi,
        mol_block=mol_block,
        width=width,
        height=height,
        preserve_coords=preserve_coords,
    )
    if not png_data:
        st.warning("无法生成二维结构图（当前记录缺少可解析的 SMILES 或 MOL 结构）。")
        return

    st.image(png_data, caption=caption or None, width=width)
    if download_key:
        st.download_button(
            label="📥 下载二维结构 PNG",
            data=png_data,
            file_name=f"{download_key}.png",
            mime="image/png",
            key=f"dl_png_{download_key}",
        )


def render_uploaded_vs_canonical_structures(
    uploaded_molblock: str,
    canonical_smiles: str,
    key_prefix: str = "cmp",
) -> None:
    """并排对比上传的 ChemDraw 原始结构图与 RDKit 规范化重绘二维结构图（满足验收标准 4.6）。"""
    col1, col2 = st.columns(2)
    with col1:
        st.markdown("**① 上传原始结构 (MOL/SDF 原始二维坐标)**")
        render_2d_structure(
            mol_block=uploaded_molblock,
            caption="ChemDraw / SDF 原始导入构型",
            width=300,
            height=220,
            preserve_coords=True,
            download_key=f"{key_prefix}_uploaded",
        )
    with col2:
        st.markdown("**② RDKit 规范化重绘结构 (Canonical SMILES)**")
        render_2d_structure(
            smiles_or_inchi=canonical_smiles,
            caption="本地 RDKit 标准化重绘（含立体构型标注）",
            width=300,
            height=220,
            preserve_coords=False,
            download_key=f"{key_prefix}_rdkit",
        )
