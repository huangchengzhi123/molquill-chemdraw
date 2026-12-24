"""A separate, explicit name lookup for public compounds. Neither drawing nor MCP calls this."""

import json
import re
from urllib.error import HTTPError
from urllib.parse import quote
from urllib.request import Request, urlopen

from rdkit import Chem

from . import __version__
from .chemistry import canonical, parse_smiles


def pubchem(query: str) -> list[dict]:
    query = query.strip()
    if not query or len(query) > 180 or not query.isprintable() or query in {".", ".."}:
        raise ValueError("Supply one public compound name or cid:number")
    if re.fullmatch(r"cid:[1-9][0-9]{0,10}", query, re.I):
        key = "cid/" + query[4:]
    else:
        key = "name/" + quote(query, safe="")
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
        + key
        + "/property/SMILES,Title,MolecularFormula,InChIKey/JSON"
    )
    request = Request(
        url, headers={"User-Agent": f"MolQuill/{__version__} (public compound lookup)"}
    )
    try:
        with urlopen(request, timeout=15) as response:
            raw = response.read(1_000_001)
    except HTTPError as exc:
        raise ValueError(
            f"PubChem returned HTTP {exc.code}. Check the name or use an exact CID."
        ) from None
    if len(raw) > 1_000_000:
        raise ValueError("Too many results. Supply an exact CID.")
    hits = []
    for row in json.loads(raw)["PropertyTable"]["Properties"]:
        smi = row.get("SMILES") or row.get("IsomericSMILES")
        if not smi:
            continue
        mol = parse_smiles(smi)
        if Chem.MolToInchiKey(mol) != row.get("InChIKey"):
            raise ValueError("PubChem structure and InChIKey disagree")
        hits.append(
            {
                "title": row.get("Title"),
                "cid": row["CID"],
                "formula": row["MolecularFormula"],
                "smiles": canonical(mol),
                "inchikey": row["InChIKey"],
                "url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{row['CID']}",
            }
        )
    if not hits:
        raise ValueError("No confirmed PubChem hits")
    return hits
