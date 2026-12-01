"""Experimental coverage using the same target queries as Stage 3.3."""
from copy import copy
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from .target_screening import screen, targets
from .descriptor_statistics import plt, save
from .csv_io import write_csv_safe

STATES = ["MISSING_DATA","INSUFFICIENT_EVIDENCE","CONDITION_MISMATCH","ADMITTED"]
COLORS = ["#eeeeee","#CC79A7","#E69F00","#0072B2"]


def property_coverage(db,out,args):
    frames=[]
    for mode,config in targets(db).items():
        query=copy(args)
        query.screen,query.export,query.metric,query.pareto_mode=mode,False,None,None
        _,matrix,_,_=screen(db,query)
        experimental=[p for p,s in config["metrics"].items() if s.get("type","Experimental")=="Experimental"]
        frame=matrix[matrix.Property_Name.isin(experimental)].copy()
        frame["Mode"]=mode
        frames.append(frame)
    data=pd.concat(frames,ignore_index=True)
    data["State"]=data.Outcome.replace({"PERFORMANCE_DISQUALIFIED":"ADMITTED"})
    data["Priority"]=data.State.map(STATES.index)
    cells=data.sort_values("Priority").drop_duplicates(["Mode","Entity_ID","Property_Name"],keep="last")
    write_csv_safe(data.drop(columns="Priority"),out/"coverage_evidence.csv")
    cells=cells.copy()
    cells["Metric"]=cells.Mode+" / "+cells.Property_Name
    matrix=cells.pivot(index="Entity_ID",columns="Metric",values="Priority")
    names=db.load_molecules_db().set_index("Molecule_ID").Name.to_dict()
    fig,ax=plt.subplots(figsize=(13,7))
    cmap=ListedColormap(COLORS).with_extremes(bad="#555555")
    ax.imshow(matrix,cmap=cmap,vmin=-.5,vmax=3.5,aspect="auto")
    ax.set_yticks(range(len(matrix)),[f"{k}  {names.get(k,'formulation')}" for k in matrix.index],fontsize=8)
    ax.set_xticks(range(len(matrix.columns)),[c.replace(" / ","\n") for c in matrix.columns],rotation=52,ha="right",fontsize=8)
    ax.set_title(f"Experimental evidence by screening task | n = {len(matrix)} entities")
    ax.legend(handles=[Patch(color=c,label=s) for c,s in zip(COLORS+["#555555"],STATES+["NOT APPLICABLE"])],
              loc="lower left",bbox_to_anchor=(0,1.07),ncol=3,fontsize=8)
    save(fig,out,"property_coverage_heatmap")
    counts=pd.crosstab(cells.Metric,cells.State).reindex(columns=STATES,fill_value=0)
    counts["Eligible_Entities"]=counts.sum(axis=1)
    counts["Coverage"]=counts.ADMITTED/counts.Eligible_Entities
    counts=counts.sort_values(["Coverage","Eligible_Entities"],ascending=[True,False])
    write_csv_safe(counts.reset_index(),out/"property_coverage.csv")
    notes=["按目标与测量对象分别统计实验指标。同一对象有多条记录时，优先展示有效数据，其次为条件不匹配、证据不足、缺失。未适用的对象留空。",
           "补查顺序按有效覆盖率从低到高；同覆盖率优先涉及对象多的任务。"]
    for metric,row in counts.iterrows():
        notes.append(f"- {metric}：有效 {int(row.ADMITTED)}/{int(row.Eligible_Entities)}；需检索缺失 {int(row.MISSING_DATA)}，核验来源 {int(row.INSUFFICIENT_EVIDENCE)}，补查匹配条件 {int(row.CONDITION_MISMATCH)}。")
    (out/"literature_priorities.md").write_text("\n\n".join(notes),encoding="utf-8")
    return notes
