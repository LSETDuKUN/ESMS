"""Screening figures split by actual reported measurement conditions."""
from itertools import combinations
import json
import numpy as np
import pandas as pd
from .descriptor_statistics import plt, save
from .csv_io import read_csv_safe, write_csv_safe
from .multiobjective_screening import pareto
from .target_screening import targets


def visualize(db,out,mode,source):
    matrix=read_csv_safe(source/"screening_results.csv")
    matrix["Numeric_Value"]=pd.to_numeric(matrix.Numeric_Value,errors="coerce")
    if "Unresolved_Conflict" in matrix:
        matrix["Unresolved_Conflict"]=matrix.Unresolved_Conflict.str.lower()=="true"
    metrics=targets(db)[mode]["metrics"]
    notes=[f"筛选快照：{source.relative_to(db.base_dir) if source.is_relative_to(db.base_dir) else source}。"]
    # Reconstruct measured T/P keys even for older saved Stage 3.3 exports.
    matrix["Cohort"]=[json.dumps([c,t,p]) for c,t,p in zip(matrix.Cohort,matrix.Temperature_C,matrix.Pressure_kPa)]
    accepted=matrix[matrix.Status=="ADMITTED"]
    for prop,subset in accepted.groupby("Property_Name"):
        groups=list(subset.groupby("Cohort"))
        fig,axes=plt.subplots(len(groups),1,figsize=(9,2.7*len(groups)),squeeze=False,layout="constrained")
        for ax,(key,g) in zip(axes.flat,groups):
            labels=g.Entity_ID+" / "+g.Property_ID
            ax.scatter(range(len(g)),g.Numeric_Value,color="#0072B2")
            ax.set_xticks(range(len(g)),labels,rotation=22,ha="right",fontsize=7)
            ax.set_ylabel(f"{prop}\n({g.Standard_Unit.iloc[0]})")
            c,t,p=json.loads(key)
            method=json.loads(c)[1] or "unreported method"
            ax.set_title(f"{method} | T: {t or 'NR'} °C | P: {p or 'NR'} kPa | n = {g.Entity_ID.nunique()}",fontsize=9)
        save(fig,out,"scatter_"+prop)
    configs={p:metrics[p]["direction"] for p in matrix.Property_Name.unique()}
    frontier=pareto(matrix,configs)
    write_csv_safe(frontier,out/"pareto_assessment.csv")
    notes.append("完整指标前沿：" + ("存在同条件对照。" if (frontier.Pareto_Status=="NONDOMINATED").any() else
                 "缺少同条件完整对象。具体到每个对象的缺项、冲突或条件差异见 pareto_assessment.csv。"))
    # Choose the pair with most comparable entities, irrespective of measured values.
    best=None
    for a,b in combinations([p for p,d in configs.items() if d!="describe"],2):
        local=pareto(matrix,{a:configs[a],b:configs[b]})
        comparable=local[local.Pareto_Status!="INSUFFICIENT_COMPARABLE_CANDIDATES"]
        for key,g in comparable.groupby("Explanation"):
            if best is None or len(g)>len(best[2]):
                best=(a,b,g)
    if best is None:
        notes.append("任意两个有方向的指标均缺少至少两个同条件完整对象，暂停平行坐标及局部前沿绘图。")
        if {"Boiling_Point","Melting_Point"} <= set(configs):
            phase=accepted[accepted.Property_Name.isin(["Melting_Point","Boiling_Point"])]
            panels=[]
            for entity,group in phase.groupby("Entity_ID"):
                if len(group)==2 and group.Property_Name.nunique()==2:
                    panels.append(group.set_index("Property_Name").loc[["Melting_Point","Boiling_Point"]])
            if panels:
                fig,axes=plt.subplots(1,len(panels),figsize=(4*len(panels),4),squeeze=False,layout="constrained")
                for ax,profile in zip(axes.flat,panels):
                    ax.plot([0,1],profile.Numeric_Value,marker="o",color="#0072B2")
                    ticks=[]
                    for prop,r in profile.iterrows():
                        method=json.loads(json.loads(r.Cohort)[0])[1] or "method NR"
                        ticks.append(f"{prop}\n{r.Pressure_kPa or 'NR'} kPa\n{method}\n{r.Property_ID}")
                    ax.set_xticks([0,1],ticks,fontsize=8)
                    ax.set_title(profile.Entity_ID.iloc[0]+" | n = 1")
                    ax.set_ylabel("Reported transition temperature (°C)")
                    ax.margins(x=.2)
                save(fig,out,"phase_parallel_profiles")
                write_csv_safe(pd.concat(panels).reset_index(),out/"phase_profile_records.csv")
                notes.append("另绘单分子熔点与沸点平行坐标，各用原始摄氏温标并独立分面。仅展示每轴恰有一条准入记录的对象；不据此比较分子或推断运行温区。")
        for prop in configs:
            count=accepted.loc[accepted.Property_Name==prop,"Entity_ID"].nunique()
            if count<2:
                notes.append(f"- {prop} 仅 {count} 个对象有可用值。")
        return notes
    a,b,group=best
    rows=accepted[accepted.Entity_ID.isin(group.Entity_ID)&accepted.Property_Name.isin([a,b])]
    write_csv_safe(rows,out/"parallel_source_records.csv")
    wide=rows.drop_duplicates(["Entity_ID","Property_Name"]).pivot(index="Entity_ID",columns="Property_Name",values="Numeric_Value")[[a,b]]
    units=rows.set_index("Property_Name").Standard_Unit.to_dict()
    span=wide.max()-wide.min()
    normalized=(wide-wide.min())/span.where(span!=0,1)
    fig,ax=plt.subplots(figsize=(8,4))
    for mid,r in normalized.iterrows():
        ax.plot([0,1],r,marker="o",label=mid)
    ax.set_xticks([0,1],[f"{p}\n{wide[p].min():g} – {wide[p].max():g} {units[p]}" for p in [a,b]])
    ax.set(ylabel="Within-cohort min–max scale (unitless)",title=f"Matched experimental conditions | n = {len(wide)}")
    ax.legend(bbox_to_anchor=(1.02,1),loc="upper left")
    save(fig,out,"parallel_coordinates")
    fig,ax=plt.subplots(figsize=(7,4))
    for mid,r in wide.iterrows():
        state=group.set_index("Entity_ID").at[mid,"Pareto_Status"]
        ax.scatter(r[a],r[b],label=f"{mid}  {state}",color="#0072B2" if state=="NONDOMINATED" else "#999999")
    ax.set(xlabel=f"{a} ({units[a]})",ylabel=f"{b} ({units[b]})",title=f"Local Pareto comparison | n = {len(wide)}")
    ax.legend(bbox_to_anchor=(1.02,1),loc="upper left")
    save(fig,out,"local_pareto")
    notes.append(f"局部图选择同条件对象最多的指标对 {a}、{b}，n={len(wide)}。坐标按本组极值缩放，仅作组内比较。")
    return notes
