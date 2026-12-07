"""
This file scores spec_parser.py against the correct answers from Table 1
of OpenMFDA+ urinalysis paper

To run: py eval_parser.py --sheet calcium=CALCIUM.pdf --sheet ketone=Ketone.pdf --runs 5 --csv results.csv
"""

import argparse
import csv
import json
from collections import Counter

from spec_parser import DEFAULT_MODEL, parse_spec, to_input_dict

# Correct answers from Table 1 of the paper
GROUND_TRUTH = {
    # albumin R2 is 25 in the paper but 225 in urinalysis_dicts.py so unsure about that
    "albumin":        {"sample": 6,   "R1": 215, "R2": 25,  "H2O": 10},
    "caffeine":       {"sample": 3,   "R1": 162, "R2": 162},
    "calcium":        {"sample": 2,   "R1": 25,  "H2O": 225},
    "cocaine":        {"sample": 9,   "R1": 130, "R2": 55},
    "ethyl":          {"sample": 4,   "R1": 210, "R2": 90},
    "ketone":         {"sample": 50,  "R1": 50},
    "nitrite":        {"sample": 100, "R1": 50,  "R2": 50},
    "salicylic_acid": {"sample": 3,   "R1": 150, "R2": 75,  "H2O": 10},
}


"""
takes in the: 
- parser's answer for one run (pred)
- the correct answer from GROUND_TRUTH (truth)
- tolerance so 2.0 for example is considered same as 2
"""
def score(pred, truth, tol=1e-6):
    keys = set(pred) | set(truth) # every input name in either answer, so extras count against it
    correct = sum(1 for k in truth if k in pred and abs(pred[k] - truth[k]) <= tol)
    exact = correct == len(truth) and len(pred) == len(truth) # all right and no extras
    return exact, correct, len(keys)

"""
Looks at which assays to test and where their PDFs are, how many times to run, which Groq
model, the connection to Groq and returns a results row
"""
def evaluate(sheets, runs, model, client=None):
    rows = []
    for assay, path in sheets.items():
        truth = GROUND_TRUTH[assay]
        preds, exacts, correct, total = [], 0, 0, 0 # running totals for this sheet
        for r in range(runs):
            try:
                pred = to_input_dict(parse_spec(path, model=model, client=client))
            except Exception as e:
                pred = {"error": str(e)} # a crashed run is recorded
            preds.append(pred)
            if "error" in pred:
                total += len(truth) # counts as 0 correct
                continue
            e, c, t = score(pred, truth)
            exacts += e # True counts as 1
            correct += c
            total += t

        # find the most common answer (same as the vote in spec_parser)
        keys = [json.dumps(p, sort_keys=True) for p in preds]
        top, n = Counter(keys).most_common(1)[0]

        # one row of the results CSV
        rows.append({
            "assay": assay, "model": model, "runs": runs,
            "truth": json.dumps(truth), "most_common_pred": top,
            "exact": exacts / runs, "per_input": correct / total if total else 0,
            "agreement": n / runs,
            "all_preds": json.dumps(preds), # every run's answer, to see what went wrong
        })
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", action="append", required=True, help="assay=path.pdf") # can be used more than once
    ap.add_argument("--runs", type=int, default=5)
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--csv", help="write results to this CSV")
    args = ap.parse_args()

    # splits calcium=CALCIUM.pdf into the assay name and the file path
    sheets = {}
    for s in args.sheet:
        assay, path = s.split("=", 1)
        if assay not in GROUND_TRUTH:
            raise SystemExit(f"Unknown assay '{assay}'. Options: {list(GROUND_TRUTH)}") # catches typos
        sheets[assay] = path

    # calls function
    rows = evaluate(sheets, args.runs, args.model)

    # formatting and output
    for r in rows:
        print(f"{r['assay']:15} exact {r['exact']:.0%}  per-input {r['per_input']:.0%}  "
              f"agreement {r['agreement']:.0%}")
        print(f"{'':15} truth {r['truth']}")
        print(f"{'':15} pred  {r['most_common_pred']}")

    # saves results to a CSV
    if args.csv:
        with open(args.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {args.csv}")


if __name__ == "__main__":
    main()