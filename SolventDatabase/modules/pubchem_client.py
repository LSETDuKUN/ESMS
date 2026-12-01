"""PubChem PUG REST API 客户端模块。

设计要点：
1. 严格遵守 PubChem 官方动态限流规范（默认请求间隔 >= 0.25s，不超过 4 req/s）。
2. 仅从 PubChem 获取分子身份信息（CID、名称、分子式、SMILES、InChI、InChIKey 及同义词/CAS），
   不拉取也不依赖外部估算描述符，所有结构描述符统一交由本地 RDKit 计算。
3. 明确区分“未找到记录 (HTTP 404 / PUGREST.NotFound)”与“网络或服务端异常”。
"""

from __future__ import annotations

import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from typing import Any

from .structure_parser import validate_cas_checksum

PUBCHEM_BASE_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
CAS_REGEX = re.compile(r"^\d{2,7}-\d{2}-\d$")


class PubChemClient:
    """轻量级、带限流与重试机制的 PubChem PUG REST 客户端。"""

    def __init__(
        self,
        base_url: str = PUBCHEM_BASE_URL,
        min_interval_sec: float = 0.25,
        timeout_sec: float = 15.0,
        max_retries: int = 2,
    ) -> None:
        self.base_url = base_url.rstrip("/")
        self.min_interval_sec = min_interval_sec
        self.timeout_sec = timeout_sec
        self.max_retries = max_retries
        self._last_request_ts: float = 0.0

    def _throttle(self) -> None:
        elapsed = time.monotonic() - self._last_request_ts
        if elapsed < self.min_interval_sec:
            time.sleep(self.min_interval_sec - elapsed)

    def _request_json(
        self, url: str, post_data: dict[str, str] | None = None
    ) -> dict[str, Any]:
        """执行 HTTP GET/POST 请求并解析 JSON，区分 not_found 与 error。"""
        encoded_body: bytes | None = None
        headers = {
            "Accept": "application/json",
            "User-Agent": "SolventDatabase-ElectrolytePlatform/1.5 (Python-urllib)",
        }
        if post_data is not None:
            encoded_body = urllib.parse.urlencode(post_data).encode("utf-8")
            headers["Content-Type"] = "application/x-www-form-urlencoded"

        last_err = ""
        for attempt in range(self.max_retries + 1):
            self._throttle()
            req = urllib.request.Request(
                url,
                data=encoded_body,
                headers=headers,
                method="POST" if encoded_body is not None else "GET",
            )
            try:
                with urllib.request.urlopen(req, timeout=self.timeout_sec) as resp:
                    self._last_request_ts = time.monotonic()
                    payload = json.loads(resp.read().decode("utf-8"))
                    return {"status": "ok", "data": payload, "error": ""}
            except urllib.error.HTTPError as http_err:
                self._last_request_ts = time.monotonic()
                body_text = ""
                try:
                    body_text = http_err.read().decode("utf-8", errors="replace")
                except Exception:
                    pass

                if http_err.code == 404 or "PUGREST.NotFound" in body_text:
                    return {"status": "not_found", "data": {}, "error": "PubChem 未找到匹配记录"}

                if http_err.code in {429, 500, 502, 503, 504} and attempt < self.max_retries:
                    time.sleep(0.8 * (attempt + 1))
                    last_err = f"HTTP {http_err.code}: {body_text[:200]}"
                    continue

                return {
                    "status": "error",
                    "data": {},
                    "error": f"PubChem HTTP {http_err.code}: {body_text[:200] or http_err.reason}",
                }
            except Exception as exc:
                self._last_request_ts = time.monotonic()
                last_err = f"网络或连接异常 ({type(exc).__name__}): {exc}"
                if attempt < self.max_retries:
                    time.sleep(0.6 * (attempt + 1))
                    continue

        return {"status": "error", "data": {}, "error": last_err}

    def get_cids_by_name(self, name_or_cas: str) -> dict[str, Any]:
        """按分子英文名、同义词或 CAS 号查询候选 CID 列表。"""
        q = (name_or_cas or "").strip()
        if not q:
            return {"status": "error", "cids": [], "error": "查询名称或 CAS 为空"}
        encoded = urllib.parse.quote(q, safe="")
        url = f"{self.base_url}/compound/name/{encoded}/cids/JSON"
        res = self._request_json(url)
        if res["status"] != "ok":
            return {"status": res["status"], "cids": [], "error": res["error"]}

        cids = res["data"].get("IdentifierList", {}).get("CID", []) or []
        cids_int = [int(c) for c in cids if int(c) > 0]
        if not cids_int:
            return {"status": "not_found", "cids": [], "error": "返回 CID 列表为空"}
        return {"status": "ok", "cids": cids_int, "error": ""}

    def get_cids_by_smiles(self, smiles: str) -> dict[str, Any]:
        """使用 POST 方式按 SMILES 精确查询 PubChem CID（避免 #、/、@ 等特殊字符 URL 编码歧义）。"""
        s = (smiles or "").strip()
        if not s:
            return {"status": "error", "cids": [], "error": "查询 SMILES 为空"}
        url = f"{self.base_url}/compound/smiles/cids/JSON"
        res = self._request_json(url, post_data={"smiles": s})
        if res["status"] != "ok":
            return {"status": res["status"], "cids": [], "error": res["error"]}

        cids = res["data"].get("IdentifierList", {}).get("CID", []) or []
        cids_int = [int(c) for c in cids if int(c) > 0]
        if not cids_int:
            return {"status": "not_found", "cids": [], "error": "返回 CID 列表为空"}
        return {"status": "ok", "cids": cids_int, "error": ""}

    def get_compound_identities(self, cids: list[int]) -> dict[str, Any]:
        """根据 CID 列表获取基础身份属性（兼容 PubChem PUG REST 新旧 SMILES 字段名）。"""
        clean_cids = [int(c) for c in cids if int(c) > 0]
        if not clean_cids:
            return {"status": "error", "records": [], "error": "CID 列表为空"}

        cid_csv = ",".join(str(c) for c in clean_cids)
        props = "Title,IUPACName,MolecularFormula,IsomericSMILES,CanonicalSMILES,InChI,InChIKey"
        url = f"{self.base_url}/compound/cid/{cid_csv}/property/{props}/JSON"
        res = self._request_json(url)
        if res["status"] != "ok":
            return {"status": res["status"], "records": [], "error": res["error"]}

        raw_list = res["data"].get("PropertyTable", {}).get("Properties", []) or []
        retrieved_at = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        normalized: list[dict[str, Any]] = []
        for item in raw_list:
            # 兼容 PUG REST 返回 IsomericSMILES / SMILES / CanonicalSMILES / ConnectivitySMILES
            iso_smiles = (
                item.get("IsomericSMILES")
                or item.get("SMILES")
                or item.get("CanonicalSMILES")
                or item.get("ConnectivitySMILES")
                or ""
            )
            conn_smiles = (
                item.get("CanonicalSMILES")
                or item.get("ConnectivitySMILES")
                or iso_smiles
            )
            cid_val = int(item.get("CID", 0))
            normalized.append(
                {
                    "CID": cid_val,
                    "Title": str(item.get("Title") or "").strip(),
                    "IUPACName": str(item.get("IUPACName") or "").strip(),
                    "MolecularFormula": str(item.get("MolecularFormula") or "").strip(),
                    "PubChem_SMILES": str(iso_smiles).strip(),
                    "PubChem_Connectivity_SMILES": str(conn_smiles).strip(),
                    "InChI": str(item.get("InChI") or "").strip(),
                    "InChIKey": str(item.get("InChIKey") or "").strip(),
                    "PubChem_URL": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid_val}",
                    "Retrieved_At_UTC": retrieved_at,
                }
            )
        return {"status": "ok", "records": normalized, "error": ""}

    def get_synonyms_and_cas(self, cid: int, max_aliases: int = 8) -> dict[str, Any]:
        """获取指定 CID 的常用别名与经校验位验证的首个 CAS 号（辅助补全元数据）。"""
        url = f"{self.base_url}/compound/cid/{int(cid)}/synonyms/JSON"
        res = self._request_json(url)
        if res["status"] != "ok":
            return {"cas": "", "aliases": []}

        info_list = res["data"].get("InformationList", {}).get("Information", []) or []
        synonyms: list[str] = info_list[0].get("Synonym", []) if info_list else []

        detected_cas = ""
        short_aliases: list[str] = []
        for syn in synonyms:
            s = str(syn).strip()
            if not detected_cas and CAS_REGEX.match(s) and validate_cas_checksum(s):
                detected_cas = s
                continue
            # 过滤过长系统编号（如 EINECS、UNII、DTXSID 等数据库内码），保留简洁化学别名
            if (
                2 <= len(s) <= 45
                and not CAS_REGEX.match(s)
                and not s.upper().startswith(("DTXSID", "CHEMBL", "UNII-", "EINECS", "EC ", "NSC", "MFCD"))
                and len(short_aliases) < max_aliases
            ):
                short_aliases.append(s)

        return {"cas": detected_cas, "aliases": short_aliases}
