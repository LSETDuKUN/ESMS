"""Coordinate independent Stage 4 analyses and report their sample boundaries."""
import hashlib
from .descriptor_statistics import correlations
from .chemical_space import chemical_space
from .property_coverage import property_coverage
from .property_visualization import visualize
from .target_screening import targets


def run_analysis(db,args):
    out=db.export_dir/"stage4_visualization"
    out.mkdir(parents=True,exist_ok=True)
    def hashes():
        return {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(db.data_dir.glob("*.csv"))}
    before=hashes()
    notes=["# Stage 4 分子化学空间与实验性质分析"]
    if args.stage4 or args.analyze_descriptors:
        notes+=["## 描述符相关性",*correlations(db,out)]
    if args.stage4 or args.pca:
        notes+=["## PCA 化学空间",*chemical_space(db,out,args.pca_color),
                "轴系数符号表示当前坐标方向。样本较小，结构空间中的接近不能直接推断实验性能。"]
    if args.stage4 or args.property_coverage:
        notes+=["## 实验性质覆盖与补查优先级",*property_coverage(db,out,args)]
    modes=[args.visualize_screening] if args.visualize_screening else targets(db) if args.stage4 else []
    for mode in modes:
        source=args.screening_dir or db.export_dir/"stage3_3_screening"/mode
        dest=out/mode
        dest.mkdir(parents=True,exist_ok=True)
        notes += [f"## {mode}",*visualize(db,dest,mode,source.resolve())]
    if before!=hashes():
        raise RuntimeError("原始数据表校验失败")
    notes+=["## 数据保全","运行前后 SHA-256 一致。",*[f"- {k}  `{v}`" for k,v in before.items()]]
    if args.stage4:
        (out/"stage4_analysis_report.md").write_text("\n\n".join(notes)+"\n",encoding="utf-8")
    return "\n".join(notes)
