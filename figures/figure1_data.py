import csv
import sys
from multiprocessing import Pool
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from proof_check import cell

if __name__ == "__main__":
    reps = {100: 20000, 200: 20000, 500: 12000, 1000: 8000, 2000: 6000, 5000: 4000, 10000: 3000}
    jobs = [("bell", 0.5, round(p * n), n - round(p * n), r) for p in (0.1, 0.25, 0.5) for n, r in reps.items()]
    with Pool(10) as pool:
        rows = pool.map(cell, jobs, chunksize=1)
    with open(here / "figure1.csv", "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["sick", "well", "excess", "error", "formula", "share", "rule"])
        for _, _, a, b, x, s, z, q, u in rows:
            out.writerow([a, b, round(x, 6), round(s, 6), round(z, 6), round(q, 5), u])
