"""Standardized PCA on complete cases in the current molecular sample."""
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from .descriptor_statistics import descriptor_sample, plt, save
from .csv_io import write_csv_safe


def chemical_space(db,out,color_by):
    mol, values, selected = descriptor_sample(db)
    inputs = values[selected].dropna(axis=1,how="all")
    inputs = inputs.loc[:,inputs.nunique()>1].dropna()
    inputs = inputs.loc[:,inputs.nunique()>1]
    if min(inputs.shape)<2:
        return ["可用分子或非恒定描述符不足两个，无法估计二维 PCA。"]
    z = StandardScaler().fit_transform(inputs)
    model = PCA(svd_solver="full")
    coords = model.fit_transform(z)
    pct = model.explained_variance_ratio_
    scores = mol.loc[inputs.index,["Name","Functional_Groups","Target_Tags","Molecule_Status"]].copy()
    scores["PC1"], scores["PC2"] = coords[:,0], coords[:,1]
    weights = pd.DataFrame(model.components_[:2].T,index=inputs.columns,columns=["PC1","PC2"])
    write_csv_safe(scores.reset_index(),out/"pca_scores.csv")
    write_csv_safe(weights.reset_index(names="Descriptor"),out/"pca_loadings.csv")
    write_csv_safe(pd.DataFrame({"Component":range(1,len(pct)+1),"Explained_Fraction":pct}),out/"pca_explained_variance.csv")
    fig, ax = plt.subplots(figsize=(10,6))
    for i,(label,group) in enumerate(scores.groupby(color_by)):
        ax.scatter(group.PC1,group.PC2,label=label,color=plt.get_cmap("tab20")(2*i%20),s=48)
    # Offset labels in display coordinates and reserve occupied rectangles.
    ax.margins(.18)
    ax.set(xlabel=f"PC1 score ({pct[0]:.1%}, unitless)",ylabel=f"PC2 score ({pct[1]:.1%}, unitless)",
           title=f"Standardized descriptor space | n = {len(scores)} molecules")
    ax.legend(bbox_to_anchor=(1.02,1),loc="upper left",fontsize=8)
    fig.canvas.draw()
    boxes=[]
    for mid,r in scores.iterrows():
        for dx,dy in [(4,5),(4,-12),(-30,6),(-30,-12),(8,16),(-24,20)]:
            label=ax.annotate(mid,(r.PC1,r.PC2),xytext=(dx,dy),textcoords="offset points",fontsize=7)
            box=label.get_window_extent(fig.canvas.get_renderer())
            if not any(box.overlaps(b) for b in boxes):
                break
            if (dx,dy)!=(-24,20):
                label.remove()
        boxes.append(box)
    save(fig,out,"pca_score_plot")
    fig,ax=plt.subplots(figsize=(8,5))
    weights.plot.barh(ax=ax,color=["#0072B2","#D55E00"])
    ax.set(xlabel="Principal-axis coefficient (unitless)",ylabel="Descriptor",
           title=f"Contributions to standardized PCA axes | n = {len(scores)}")
    ax.axvline(0,color="black",lw=.6)
    save(fig,out,"pca_loading_plot")
    notes=[f"PCA 使用 {len(scores)} 个完整样本和 {len(weights)} 个非恒定描述符，在该样本重新拟合 StandardScaler。排除配置列：{', '.join(set(selected)-set(inputs)) or '无'}。"]
    for i,pc in enumerate(weights):
        top=weights[pc].abs().nlargest(3).index
        notes.append(f"- {pc} 解释 {pct[i]:.1%} 方差。绝对轴系数最大的描述符为 "+ "、".join(f"{k} ({weights.at[k,pc]:+.3f})" for k in top)+"。")
    return notes
