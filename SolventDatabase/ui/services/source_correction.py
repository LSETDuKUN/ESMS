"""DOI metadata and reviewed corrections of registered molecular provenance."""
import hashlib
import json
import re
from urllib.parse import quote
from urllib.request import urlopen

import pandas as pd

from modules.structure_parser import validate_cas_checksum
from modules.csv_io import read_csv_safe
from modules.safe_storage import acquire_db_write_lock, commit_tables

FIELDS = ("Name","Aliases","CAS","Target_Tags","Molecule_Status","Notes")
STATES = ("Pending_DOI_Check","DOI_Resolved","Relevance_Confirmed","Verified_Primary","Verified_Secondary","Rejected")
TYPES = ("Literature_DOI","Primary_Article","Review","Secondary_Literature")


def normalize_doi(value):
    value = re.sub(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)","",value.strip(),flags=re.I).lower()
    if not re.fullmatch(r"10\.\d{4,9}/[^\s|]+",value):
        raise ValueError("DOI 格式无效")
    return value


def lookup_doi(value):
    doi = normalize_doi(value)
    result = dict(DOI=doi, Status="Pending_DOI_Check")
    try:
        with urlopen("https://api.crossref.org/works/"+quote(doi,safe=""), timeout=10) as response:
            m = json.load(response)["message"]
        if normalize_doi(m["DOI"]) != doi:
            raise ValueError("返回 DOI 不匹配")
        result.update(Status="DOI_Resolved",Title=" ".join(m.get("title",[])),
                      Authors=[" ".join(filter(None,[a.get("given"),a.get("family")])) or a.get("name","") for a in m.get("author",[])],
                      Year=m.get("issued",{}).get("date-parts",[[None]])[0][0],
                      Journal=" ".join(m.get("container-title",[])),Document_Type=m.get("type",""))
    except (OSError,KeyError,ValueError,IndexError,TypeError) as exc:
        result["Lookup_Error"] = str(exc)
    return result


def tokens(value):
    return [v.strip() for v in value.split("; ") if v.strip()]


def correction(service, mid, fields, *, old="", action="keep", doi="", kind="Literature_DOI",
               state="Pending_DOI_Check", metadata=None, reviewer="", reason="", confirmation=None):
    """Preview by default; recompute the exact diff under lock before applying."""
    if set(fields)-set(FIELDS) or action not in {"keep","add","replace","unlink"}:
        raise ValueError("不支持的字段或操作")
    root = service.data_dir
    with acquire_db_write_lock(root):
        paths = [root/"molecules.csv",root/"sources.csv",service.queue_path]
        mol,src = [read_csv_safe(p) for p in paths[:2]]
        queue = service.load_import_queue()
        frames = [mol,src,queue]
        prior = [frame.copy() for frame in frames]
        idx, = mol.index[mol.Molecule_ID==mid]
        links = tokens(mol.at[idx,"Source_ID"])
        if action in {"replace","unlink"} and old not in links:
            raise ValueError("所选来源未关联该分子")
        if action in {"keep","add"}:
            old=""
        if not reviewer.strip() or not reason.strip():
            raise ValueError("请填写审核人及更正依据")
        if "CAS" in fields and fields["CAS"] != mol.at[idx,"CAS"]:
            client=service.resolver.searcher.client
            cas=fields["CAS"]
            if not validate_cas_checksum(cas):
                raise ValueError("CAS 格式无效")
            ids=client.get_cids_by_name(cas).get("cids",[])
            if len(ids)!=1 or [r["InChIKey"] for r in client.get_compound_identities(ids).get("records",[])] != [mol.at[idx,"InChIKey"]]:
                raise ValueError("CAS 与现有 InChIKey 未能唯一匹配")
        for key,val in fields.items():
            if (key=="Name" and not val.strip()) or (key=="Molecule_Status" and val not in {"Candidate","Reference","Excluded"}):
                raise ValueError(f"{key} 无效")
            mol.at[idx,key]=val.strip()
            if key in {"CAS","Name","Aliases","Target_Tags","Molecule_Status"} and prior[0].at[idx,key]!=val.strip():
                queue_field = {"CAS":"Resolved_CAS","Name":"Resolved_Name","Aliases":"Resolved_Aliases"}.get(key,key)
                queue.loc[queue.Committed_Molecule_ID==mid,queue_field]=val.strip()
        source_id=""
        if action in {"replace","add"}:
            doi=normalize_doi(doi)
            if kind not in TYPES or state not in STATES or state=="Rejected":
                raise ValueError("请通过解除关联撤销来源")
            if state!="Pending_DOI_Check" and not (metadata and metadata.get("DOI")==doi and metadata.get("Status")=="DOI_Resolved"):
                raise ValueError("请先核查该 DOI 元数据")
            if state=="Verified_Primary" and (kind!="Primary_Article" or "review" in str((metadata or {}).get("Document_Type","")).lower()):
                raise ValueError("仅经原文核对的一手研究可标记 Verified_Primary")
            if state=="Verified_Secondary" and kind not in {"Review","Secondary_Literature"}:
                raise ValueError("二手来源类型不匹配")
            # Verification here includes molecule-specific relevance. Never mutate another entity's evidence.
            used=set(src.Source_ID)
            n=len(src)+1
            while f"SRC_{n:03}" in used:
                n+=1
            source_id=f"SRC_{n:03}"
            src.loc[len(src)]={c:"" for c in src.columns}
            src.loc[src.index[-1],["Source_ID","Source_Name","DOI_or_URL","Source_Type","Verification_Status","Source_Reliability","Raw_Location","Notes"]]=[
                source_id,(metadata or {}).get("Title") or doi,doi,kind,state,
                {"Verified_Primary":"Primary_Literature","Verified_Secondary":"Secondary_Literature"}.get(state,"Unassessed"),
                mid,json.dumps(metadata or {},ensure_ascii=False)]
        if action!="keep":
            origin=mol.at[idx,"Record_Origin"]
            if old:
                old_doi=src.loc[src.Source_ID==old,"DOI_or_URL"].item()
                groups=[]
                for group in tokens(origin):
                    parts=[p for p in group.split("|") if p.casefold()!=("DOI:"+old_doi).casefold()]
                    if parts:
                        groups.append("|".join(parts))
                origin="; ".join(groups)
                links.remove(old)
            if source_id:
                links.append(source_id)
                origin="; ".join(filter(None,[origin,"DOI:"+doi]))
            if not links:
                fallback="SRC_007" if mol.at[idx,"PubChem_CID"] and "PubChem_CID:" in origin else "SRC_LOCAL"
                if fallback not in set(src.Source_ID):
                    raise ValueError("身份来源未注册")
                links.append(fallback)
            mol.loc[idx,["Record_Origin","Source_ID"]]=[origin,"; ".join(links)]
            if old:
                mask=(queue.Committed_Molecule_ID==mid)&(queue.Committed_Source_ID==old)
                queue.loc[mask,"Committed_Source_ID"]=source_id or links[0]
                queue.loc[mask,"Source_DOI"]=doi if source_id else ""
                references=mol.Source_ID.map(lambda val: old in tokens(val)).any() or (queue.Committed_Source_ID==old).any()
                for path in [root/"properties.csv",root/"formulations.csv",service.prop_review_queue_path]:
                    if path.exists():
                        frame=read_csv_safe(path)
                        for col in ("Source_ID","Committed_Source_ID"):
                            if col in frame:
                                references |= frame[col].map(lambda val: old in tokens(val)).any()
                if not references and old.startswith("SRC_") and src.loc[src.Source_ID==old,"Source_Type"].item() in TYPES:
                    src.loc[src.Source_ID==old,"Verification_Status"]="Rejected"
        changes=[]
        for path,before,after,key in zip(paths,prior,frames,["Molecule_ID","Source_ID","Queue_ID"]):
            for i,row in after.iterrows():
                for col,value in row.items():
                    previous=before.at[i,col] if i in before.index else ""
                    if value!=previous:
                        changes.append(dict(File=path.name,ID=row[key],Field=col,Before=previous,After=value))
        if not changes:
            raise ValueError("没有待提交的变更")
        raw=json.dumps([changes,reviewer,reason],ensure_ascii=False)
        token=hashlib.sha256(raw.encode()).hexdigest()
        result={"changes":changes,"token":token}
        if confirmation is None:
            return result
        if token!=confirmation:
            raise ValueError("预演已过期，请重新检查差异")
        entry=dict(Reviewer=reviewer,Target_Module="Molecule_Correction",Entity_ID=mid,Action_Type=action,
                   Changed_Fields="; ".join(sorted({c["Field"] for c in changes})),Review_Reason=reason,
                   Before_Summary=json.dumps([{**{k:c[k] for k in ("File","ID","Field")},"value":c["Before"]} for c in changes],ensure_ascii=False),
                   After_Summary=json.dumps(changes,ensure_ascii=False))
        tables={p:f for p,f,b in zip(paths,frames,prior) if not f.equals(b)}
        tables[service.audit_logger.audit_path]=service.audit_logger.with_entries([entry])
        result["backup"]=str(commit_tables(root,tables,"stage5_2_1_correction"))
        return result
