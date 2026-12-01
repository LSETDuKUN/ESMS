"""Registered molecule correction UI, including an explicit preview step."""
import streamlit as st
from ui.services.source_correction import FIELDS, STATES, TYPES, correction, lookup_doi, tokens


def render_correction(service, row):
    mid=row["Molecule_ID"]
    with st.expander("管理分子信息与文献来源"):
        st.caption("修改 CAS 时将用 PubChem 重新比对 InChIKey。结构和计算描述符只读。")
        fields={}
        for field in FIELDS:
            key=f"correct_{mid}_{field}"
            if field=="Molecule_Status":
                options=["Candidate","Reference","Excluded"]
                fields[field]=st.selectbox(field,options,index=options.index(row[field]),key=key)
            else:
                fields[field]=st.text_input(field,value=row[field],key=key)
        action=st.selectbox("文献关联操作",["keep","add","replace","unlink"],
                            format_func={"keep":"仅修改分子信息","add":"添加文献","replace":"更正 DOI 或来源核验信息","unlink":"撤销此分子的来源关联"}.get,key=f"action_{mid}")
        old,doi,kind,state="","","Literature_DOI","Pending_DOI_Check"
        if action in {"replace","unlink"}:
            sources=service.db_manager.load_sources().set_index("Source_ID")
            old=st.selectbox("原来源",tokens(row["Source_ID"]),format_func=lambda sid:f"{sid} · {sources.at[sid,'DOI_or_URL']}",key=f"old_{mid}")
        meta=None
        if action in {"replace","add"}:
            doi=st.text_input("拟关联 DOI",value=sources.at[old,"DOI_or_URL"] if old else "",key=f"doi_{mid}_{old}")
            if st.button("查询 Crossref 元数据",key=f"lookup_{mid}"):
                try:
                    st.session_state[f"meta_{mid}"]=(doi,lookup_doi(doi))
                except ValueError as exc:
                    st.error(str(exc))
            cached=st.session_state.get(f"meta_{mid}")
            if cached and cached[0]==doi:
                meta=cached[1]
                st.json(meta)
            kind=st.selectbox("文献类型",TYPES,key=f"kind_{mid}")
            state=st.selectbox("本次文献核验结论",STATES[:-1],key=f"state_{mid}")
            st.caption("DOI_Resolved 表示检索成功。确认关联请选 Relevance_Confirmed；核对原文后可选一手或二手来源。具体性质证据须在性质记录中另行核验。")
        reviewer=st.text_input("更正审核人",key=f"reviewer_{mid}")
        reason=st.text_input("更正依据（核验文献时填写页码、表号或定位说明）",key=f"reason_{mid}")
        kwargs=dict(old=old,action=action,doi=doi,kind=kind,state=state,metadata=meta,reviewer=reviewer,reason=reason)
        pending=f"correction_preview_{mid}"
        try:
            if st.button("预演并查看差异",key=f"preview_{mid}"):
                st.session_state[pending]=correction(service,mid,fields,**kwargs)
            if pending in st.session_state:
                preview=st.session_state[pending]
                st.dataframe(preview["changes"],hide_index=True)
                if st.button("确认上述差异并备份提交",key=f"apply_{mid}"):
                    correction(service,mid,fields,**kwargs,confirmation=preview["token"])
                    del st.session_state[pending]
                    st.session_state["mol_lib_msg"]="更正已完成，备份及审核历史已保存。"
                    st.rerun()
        except (ValueError,OSError,RuntimeError) as exc:
            st.error(str(exc))
