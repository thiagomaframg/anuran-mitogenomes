"""Refaz as tabelas comparativas com o ω (codeml M0) na topologia da árvore principal de 92 táxons.

Executa figures/comparative/analyze.py sem alterá-lo, trocando só a pasta de saída (../comparative) e a árvore usada
para a topologia (run4/aa_pmsf_best.treefile, podada para as 12 amostras). Os alinhamentos continuam os de run1/genes.
Uso: python -I manuscript/20261204/scripts/comparative_run4.py   (ambiente conda mitocurator)
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "manuscript" / "20261204" / "comparative"
OUT.mkdir(parents=True, exist_ok=True)
path = ROOT / "figures" / "comparative" / "analyze.py"
src = path.read_text()
old_tree = 'PHY / "nt12.treefile"'
assert src.count(old_tree) == 2 and src.count("HERE = Path(__file__).resolve().parent\n") == 1
src = src.replace(old_tree, "TOPO").replace("HERE = Path(__file__).resolve().parent\n", "HERE = OUT\n")
src = src.replace("ROOT = HERE.parents[1]\n", "")
exec(compile(src, str(path), "exec"),
     {"__file__": str(path), "__name__": "analyze", "OUT": OUT, "ROOT": ROOT,
      "TOPO": ROOT / "figures" / "phylogeny" / "run4" / "aa_pmsf_best.treefile"})
