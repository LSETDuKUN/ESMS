"""页面 06：化学空间与实验性质可视化画廊 (Visualization) — 只读浏览已有 Stage 4 图表，Stage 5.5 深化交互。"""

from __future__ import annotations

import streamlit as st

from ui.components.status_explainer import render_page_state_banner
from ui.services.molecule_service import MoleculeWorkbenchService


def render_visualization_page(service: MoleculeWorkbenchService) -> None:
    st.title("🎨 化学空间与物性覆盖可视化 (Visualization)")
    st.caption("只读展示已生成的 Stage 4 高分辨率科研图表；交互式着色切换与温度区间改进图将在 Stage 5.5 集成。")
    render_page_state_banner(
        "Idle",
        "只读浏览 `exports/stage4_visualization/` 下已有图表文件，不会触发任何重算或文件修改。",
    )

    vis_dir = service.db_manager.export_dir / "stage4_visualization"
    png_files = sorted(vis_dir.rglob("*.png")) if vis_dir.exists() else []
    if not png_files:
        st.info(
            "当前 `exports/stage4_visualization/` 下暂无已导出的 PNG 图表。"
            "可在命令行执行 `.\\.venv\\Scripts\\python.exe main.py --stage4` 生成，或等待 Stage 5.5 页面内交互式生成。"
        )
        return

    st.markdown(f"**共发现 `{len(png_files)}` 幅已生成科研图表（300 DPI PNG）：**")
    cols = st.columns(2)
    for idx, p in enumerate(png_files):
        with cols[idx % 2]:
            with st.container(border=True):
                rel_name = str(p.relative_to(vis_dir)).replace("\\", "/")
                st.markdown(f"**`{rel_name}`**")
                st.image(p.read_bytes(), width="stretch")
                st.download_button(
                    f"📥 下载 {p.name}",
                    data=p.read_bytes(),
                    file_name=p.name,
                    mime="image/png",
                    key=f"dl_vis_{idx}_{p.stem}",
                )


if __name__ == "__main__":
    from ui.services import get_active_workbench_service

    render_visualization_page(get_active_workbench_service())
