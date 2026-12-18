#!/usr/bin/env python3
"""Busca de mitogenomas de anuros no GenBank (E-utilities). Saída: search.json nesta pasta."""
import json
import time
import urllib.parse
import urllib.request
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "mitogenome-tree-search"  # sem e-mail nem dados pessoais

FAMILIES = ("Hylidae Bufonidae Leptodactylidae Dendrobatidae Aromobatidae Centrolenidae Hylodidae "
            "Cycloramphidae Odontophrynidae Alsodidae Batrachylidae Ceratophryidae Brachycephalidae "
            "Craugastoridae Strabomantidae Eleutherodactylidae Hemiphractidae Rhinodermatidae "
            "Allophrynidae Telmatobiidae Microhylidae Pelodryadidae Phyllomedusidae Pelodryadinae Phyllomedusinae").split()
# gêneros das amostras, sem restrição de tamanho próxima de mitogenoma completo
GENERA = ("Sphaenorhynchus Phyllodytes Nyctimantis Trachycephalus Chiasmocleis Dasypops "
          "Stereocyclops Thoropa Scinax Boana Dendropsophus Itapotihyla Aparasphenodon Corythomantis Argenteohyla "
          "Osteopilus Agalychnis Phasmahyla Phrynomedusa Myersiohyla").split()


def get(page, **params):
    url = BASE + page + "?" + urllib.parse.urlencode({**params, "tool": TOOL})
    for attempt in range(4):
        time.sleep(0.5 + 2 * attempt)
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return json.load(r)
        except Exception as e:  # limite de requisições ou falha transitória
            error = e
    raise error


out = {"date": date.today().isoformat(), "searches": {}}
queries = {f: f"{f}[Organism] AND mitochondrion[filter] AND 11000:30000[SLEN]" for f in FAMILIES}
queries |= {g: f"{g}[Organism] AND mitochondrion[filter] AND 4000:30000[SLEN]" for g in GENERA}
for key, q in queries.items():
    s = get("esearch.fcgi", db="nuccore", term=q, retmax=500, retmode="json")["esearchresult"]
    ids, rows = s.get("idlist", []), []
    for i in range(0, len(ids), 150):
        res = get("esummary.fcgi", db="nuccore", id=",".join(ids[i:i + 150]), retmode="json")["result"]
        rows += [[res[u]["accessionversion"], res[u]["organism"], res[u]["slen"], res[u]["title"],
                  res[u]["createdate"]] for u in res["uids"]]
    out["searches"][key] = {"query": q, "count": int(s["count"]), "rows": rows}
    print(key, s["count"], len(rows), flush=True)
(HERE / "search.json").write_text(json.dumps(out, indent=1))
