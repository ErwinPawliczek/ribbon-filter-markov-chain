"""Repo paths and the shared loader for the Table A cells (data/targets.json)."""
from pathlib import Path
import json
ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

def load_table_a():
    """Rows (w, smash, log2m, T, delta, eps_pct, lo_pct, hi_pct): measured eps* (%) with its 95% CI.
    eps = m/n - 1; n = delta-quantile of the 'add until first failure' count (see data/TARGETS.md)."""
    T = json.load(open(DATA / "targets.json"))["eps"]
    return [(r["w"], r["smash"], r["log2m"], r["T"], r["delta"],
             100 * r["eps_star"], 100 * r["eps_lo"], 100 * r["eps_hi"]) for r in T]
