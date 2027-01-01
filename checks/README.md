# Checks

The scripts behind the page [How FindMechanism was checked](https://strawberryhunter.github.io/findmechanism/verification.html).

| File | What it does |
|---|---|
| `states.py` | Runs reactions that were not learned through the program and checks every state; then GFN2-xTB |
| `qc.py` | Minimum, transition state search and both sides of it, with [tblite](https://tblite.readthedocs.io) |
| `summary.py` | Counts the results |
| `inputs.py` | Writes all input files, reads them back and compares them with the plan |
| `measured.py`, `measured.tsv` | 95 measured barriers of negative ions in water, and which of them were used for the rule |
| `ions.tsv` | 102 reactions, most of them with ions, for `inputs.py` |
| `results.csv.gz` | One line for every reaction that was calculated |

```bash
pip install numpy rdkit tblite
python3 checks/states.py out.jsonl 0 1000
python3 checks/summary.py out.jsonl
```

One reaction takes about half a minute on one core. Start several parts for more processors: `states.py out_5.jsonl 5 1000`.
