"""Tabelas comparativas com os GenBank atuais (2026-12-24): figures/comparative/analyze.py sem alterá-lo.

Troca só a pasta de saída (../comparative), os alinhamentos (figures/phylogeny/run1_20261224/genes, mesmos 38 táxons e
parâmetros da versão anterior) e a topologia do codeml (run5/aa_pmsf_best.treefile, podada para as 12 amostras).
Uso: python -I manuscript/20261224/scripts/comparative_run5.py   (ambiente conda mitocurator)
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "manuscript" / "20261224" / "comparative"
OUT.mkdir(parents=True, exist_ok=True)
path = ROOT / "figures" / "comparative" / "analyze.py"
src = path.read_text()
for old, new, n in (('PHY / "nt12.treefile"', "TOPO", 2), ("HERE = Path(__file__).resolve().parent\n", "HERE = OUT\n", 1),
                    ("ROOT = HERE.parents[1]\n", "", 1),
                    ('PHY = ROOT / "figures/phylogeny/run1"', 'PHY = ROOT / "figures/phylogeny/run1_20261224"', 1)):
    assert src.count(old) == n, old
    src = src.replace(old, new)
exec(compile(src, str(path), "exec"),
     {"__file__": str(path), "__name__": "analyze", "OUT": OUT, "ROOT": ROOT,
      "TOPO": ROOT / "figures" / "phylogeny" / "run5" / "aa_pmsf_best.treefile"})
