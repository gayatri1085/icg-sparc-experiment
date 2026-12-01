"""Command line: python -m icg_sparc.run --data data/rotmod --out results"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon

from .model import fit_galaxy, load_rotmod

PILOT = ["NGC3198", "DDO154", "UGC02885", "NGC2403",
         "IC2574", "UGC00128", "NGC5585", "NGC7793"]


def summarise(rows):
    if not rows:
        return {"n_galaxies": 0}
    col = lambda k: np.array([row[k] for row in rows], dtype=float)
    a, b, i, m = map(col, ("alpha", "chi2_baryon", "chi2_icg", "chi2_mond"))
    out = {
        "n_galaxies": len(rows),
        "alpha_mean": a.mean(), "alpha_median": np.median(a),
        "alpha_std": a.std(), "alpha_cov": a.std() / abs(a.mean()),
        "n_negative_alpha": int((a < 0).sum()),
        "chi2_baryon_mean": b.mean(), "chi2_icg_mean": i.mean(),
        "chi2_mond_mean": m.mean(),
        "chi2_baryon_median": np.median(b), "chi2_icg_median": np.median(i),
        "chi2_mond_median": np.median(m),
        "fraction_icg_beats_baryon": np.mean(i < b),
        "fraction_icg_beats_mond": np.mean(i < m),
    }
    if len(rows) >= 6 and np.any(b != i):
        out["wilcoxon_p_icg_better_than_baryon"] = wilcoxon(
            b, i, alternative="greater").pvalue
    return {k: (v.item() if hasattr(v, "item") else v) for k, v in out.items()}


def run(data, out, pilot=False, **kwargs):
    files = sorted(Path(data).glob("*_rotmod.dat"))
    if pilot:
        files = [f for f in files if f.name.replace("_rotmod.dat", "") in PILOT]
        missing = set(PILOT) - {f.name.replace("_rotmod.dat", "") for f in files}
        if missing:
            raise SystemExit(f"Missing pilot galaxies: {sorted(missing)}")
    if not files:
        raise SystemExit(f"No *_rotmod.dat files in {data}")
    rows, skipped = [], {}
    for f in files:
        name = f.name.replace("_rotmod.dat", "")
        try:
            rows.append({"galaxy": name, **fit_galaxy(load_rotmod(f), **kwargs)})
        except ValueError as exc:
            skipped[name] = str(exc)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    if rows:
        with open(out / "per_galaxy.csv", "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    summary = {**summarise(rows), "skipped": skipped,
               "settings": {"pilot": pilot, **kwargs}}
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", default="data/rotmod")
    p.add_argument("--out", default="results")
    p.add_argument("--pilot", action="store_true", help="eight galaxies in the paper")
    p.add_argument("--threshold", type=float, default=4.0)
    p.add_argument("--ups-disk", type=float, default=0.5)
    p.add_argument("--ups-bul", type=float, default=0.7)
    p.add_argument("--no-clip", dest="clip", action="store_false",
                   help="fit all residuals, allowing negative alpha")
    print(json.dumps(run(**vars(p.parse_args())), indent=2))


if __name__ == "__main__":
    main()
