"""Stage 4 descriptor sample, correlations and publication figures."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from .csv_io import read_csv_safe, write_csv_safe


def save(fig, out, stem):
    out.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "svg"):
        fig.savefig(out / f"{stem}.{extension}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def descriptor_sample(db):
    config = yaml.safe_load((db.config_dir / "descriptors.yaml").read_text(encoding="utf-8-sig"))
    specs = config["core_2d_descriptors"]
    raw = read_csv_safe(db.data_dir / "processed/descriptors_raw.csv").set_index("Molecule_ID", verify_integrity=True)
    mol = db.load_molecules_db().set_index("Molecule_ID", verify_integrity=True)
    mol = mol[mol.Molecule_Status.isin(["Candidate","Reference"])]
    names = [s["name"] for s in specs + config.get("extended_3d_descriptors", []) if s["name"] in raw]
    values = raw.reindex(mol.index)[names].apply(pd.to_numeric, errors="coerce").replace([np.inf,-np.inf],np.nan)
    return mol, values, [s["name"] for s in specs if s["pca_include"]]


def correlations(db,out):
    mol, values, _ = descriptor_sample(db)
    valid = values.nunique() > 1
    usable = values.loc[:,valid]
    write_csv_safe(values.reset_index(),out/"descriptor_sample.csv")
    present = usable.notna().astype(int)
    counts = present.T @ present
    write_csv_safe(counts.reset_index(names="Descriptor"),out/"correlation_sample_counts.csv")
    pairs = []
    for method in ("pearson","spearman"):
        matrix = usable.corr(method=method, min_periods=3)
        write_csv_safe(matrix.reset_index(names="Descriptor"),out/f"descriptor_correlation_{method}.csv")
        fig, ax = plt.subplots(figsize=(10,8))
        im = ax.imshow(matrix,vmin=-1,vmax=1,cmap="RdBu_r")
        ax.set_xticks(range(len(matrix)),matrix.columns,rotation=55,ha="right",fontsize=8)
        ax.set_yticks(range(len(matrix)),matrix.index,fontsize=8)
        ax.set_title(f"{method.title()} descriptor correlation | n = {len(mol)} molecules")
        fig.colorbar(im,ax=ax,label="Correlation coefficient (unitless)")
        for i, a in enumerate(matrix):
            for b in matrix.columns[i+1:]:
                if abs(matrix.at[a,b]) >= .9:
                    pairs.append((method,a,b,matrix.at[a,b],counts.at[a,b]))
        save(fig,out,"descriptor_correlation_"+method)
    write_csv_safe(pd.DataFrame(pairs,columns=["Method","Descriptor_A","Descriptor_B","Coefficient","N"]),out/"high_correlations.csv")
    return [f"描述符分析纳入 {len(mol)} 个 Candidate / Reference 分子。逐对使用有效样本，样本数见 correlation_sample_counts.csv。",
            f"零方差列：{', '.join(values.columns[values.nunique()==1]) or '无'}。共 {len(pairs)} 个相关系数达到 |r| ≥ 0.90（两种方法分列）。",
            *[f"- {a} 与 {b}：Pearson r = {r:.3f}（n={n}）。" for method,a,b,r,n in pairs if method=="pearson"]]
