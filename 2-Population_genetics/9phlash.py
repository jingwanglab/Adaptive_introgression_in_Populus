#!/usr/bin/env python3
"""
Usage:
  python run_phlash_lineage.py /full/path/to/lineage_dir /path/to/output_dir [--mutation-rate 3.7e-8]

"""

import os
import sys
import pickle
import phlash

def main():
    if len(sys.argv) < 3:
        print("Usage: python run_phlash_lineage.py <lineage_dir> <output_dir> [--mutation-rate 3.7e-8]")
        sys.exit(1)

    lineage_dir = sys.argv[1]
    output_dir = sys.argv[2]

    mutation_rate = 3.7e-8  
    if "--mutation-rate" in sys.argv:
        try:
            idx = sys.argv.index("--mutation-rate")
            mutation_rate = float(sys.argv[idx + 1])
        except Exception:
            print("Invalid --mutation-rate usage. Example: --mutation-rate 3.7e-8")
            sys.exit(1)

    os.makedirs(output_dir, exist_ok=True)

    contigs = []
    for indiv in os.listdir(lineage_dir):
        indiv_dir = os.path.join(lineage_dir, indiv)
        if os.path.isdir(indiv_dir):

            for file in os.listdir(indiv_dir):
                if file.endswith(".psmcfa"):
                    psmcfa_path = os.path.join(indiv_dir, file)
                    contigs.append(psmcfa_path)

    if not contigs:
        print(f"No .psmcfa files found in {lineage_dir}")
        sys.exit(1)

    lineage_name = os.path.basename(lineage_dir.rstrip("/"))
    out_file = os.path.join(output_dir, f"{lineage_name}_phlash.pkl")
    tmp_file = out_file + ".tmp"

    print(f"Running phlash for lineage {lineage_name}, {len(contigs)} individuals")
    try:
        posterior = phlash.psmc(contigs, mutation_rate=mutation_rate,niter=2000,overlap=500)

        with open(tmp_file, "wb") as fh:
            pickle.dump(posterior, fh)
        os.replace(tmp_file, out_file)
        print(f"Saved results to {out_file}")

    except Exception as e:
        if os.path.exists(tmp_file):
            try:
                os.remove(tmp_file)
            except Exception:
                pass
        print("ERROR running phlash for lineage", lineage_name)
        raise

if __name__ == "__main__":
    main()

