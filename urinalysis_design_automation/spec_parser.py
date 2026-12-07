"""
This file reads an assay spec sheet (PDF) with an LLM and returns
the OpenMFDA+ inputs and their volumes in uL

To run: py spec_parser.py sheet.pdf --runs 3 --out spec.json
"""

import argparse
import json
import os
import sys
import time


"""
This function reads the .env file and inserts the API key where the Groq
package can find it

Also used to strip the API key input of spaces, junk, etc so it's using the right key
"""
def load_env_file(path=None):
    path = path or os.path.join(os.path.dirname(os.path.abspath(__file__)), ".env")
    if not os.path.exists(path):
        return
    with open(path, encoding="utf-8-sig") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            key, value = line.split("=", 1)
            key = key.strip()
            value = value.strip().strip('"').strip("'")
            if key and key not in os.environ:
                os.environ[key] = value


load_env_file()


DEFAULT_MODEL = "openai/gpt-oss-120b"

# These are the input names in the same order that is used in OpenMFDA+ in urinalysis_dicts.py
INPUT_ORDER = ["sample", "R1", "R2", "R3", "R4", "H2O"]

# Prompt that is sent to the AI model (AI-generated with context)
SYSTEM_PROMPT = """You extract microfluidic device inputs from assay specification sheets.

A continuous-flow microfluidic chip will mix the assay's solutions at fixed volume
ratios. Your job is to find exactly which solutions are combined in the final
reaction and the volume of each, in microliters (uL).

Rules:
1. Report only volumes that are combined in the reaction itself. Ignore reagent
   preparation and reconstitution (e.g. "reconstitute with 2.4 ml buffer"),
   sample preparation, standard-curve preparation, plate layout, storage, and
   kit contents.
2. For analyzer parameter sheets (e.g. Beckman Coulter AU systems): use the
   Sample Volume, R1 Volume and R2 Volume. A nonzero "Dilution" value next to a
   sample or reagent is water/diluent added by the analyzer; report it as a
   separate input with role "diluent". Skip any volume that is 0.
3. For hand-pipetted kit protocols (e.g. 96-well plate kits): use the volumes
   added to each SAMPLE well in the assay procedure (not standard wells).
4. Role must be one of: sample, reagent, diluent. Number reagents in the order
   the sheet adds them (R1 first).
5. For each input, quote the shortest piece of sheet text that shows the volume
   and give the page number, so a human can check it.
6. If something is ambiguous, still give your best answer and explain in notes.
Answer with only a JSON object matching this schema:"""

# This is the exact format that every answer must return in written as a JSON schema
OUTPUT_SCHEMA = {
    "type": "object",
    "properties": {
        "assay": {"type": "string", "description": "Short analyte name, e.g. calcium"},
        "inputs": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "label": {"type": "string", "description": "Name used on the sheet"},
                    "role": {"type": "string", "enum": ["sample", "reagent", "diluent"]},
                    "volume_uL": {"type": "number"},
                    "evidence": {"type": "string", "description": "Short quote from the sheet"},
                    "page": {"type": "integer"},
                },
                "required": ["label", "role", "volume_uL", "evidence"],
            },
        },
        "notes": {"type": "string"},
    },
    "required": ["assay", "inputs"],
}


def _pdf_text(pdf_path, volume_pages_only=False):
    """
    Extract text page by page

    volume_pages_only keeps only pages that mention a volume (uL or mL), to
    save time, but it falls back to all pages if none match
    """
    import re
    from pypdf import PdfReader
    reader = PdfReader(pdf_path)
    # uses different symbols, ignores case and spaces to find ul values
    vol = re.compile(r"\d+(?:\.\d+)?\s*(?:µ|μ|u)l\b|\d+(?:\.\d+)?\s*ml\b", re.I)
    pages = []
    for i, page in enumerate(reader.pages, start=1):
        text = page.extract_text() or ""
        if volume_pages_only and not vol.search(text):
            continue
        pages.append(f"--- Page {i} ---\n{text}") # labels page nums
    if volume_pages_only and not pages: # fall back logic
        return _pdf_text(pdf_path)
    return "\n\n".join(pages)

"""
takes in the:
- PDF of the spec sheet
- exact Groq model
- client to connect to Groq
- temperature to set how random the answers return
- how many extra tries to make if Groq is busy so 4 + 1 = 5 total runs worst case
"""
def parse_spec(pdf_path, model=DEFAULT_MODEL, client=None, temperature=1.0, retries=4):

    if client is None:
        from groq import Groq
        client = Groq()  # reads GROQ_API_KEY
    # schema instructions for formatting are included in prompt
    system = SYSTEM_PROMPT + "\n" + json.dumps(OUTPUT_SCHEMA)
    user = "Extract the device inputs from this assay specification sheet as JSON.\n\n" + _pdf_text(pdf_path, volume_pages_only=True)
    for attempt in range(retries + 1):
        try:
            # actual call that goes to Groq's servers over internet
            response = client.chat.completions.create(
                model=model,
                temperature=temperature,
                response_format={"type": "json_object"},
                messages=[{"role": "system", "content": system},
                          {"role": "user", "content": user}],
            )
            return json.loads(response.choices[0].message.content) # return statement
        except Exception as e:
            msg = str(e)
            # 429/413 indicate that the per-minute limit hit
            # waiting usually clears it (gives up after 5 tries)
            if attempt < retries and ("429" in msg or "413" in msg or "rate" in msg.lower()):
                wait = 20 * (attempt + 1) # multiples of 20 in time
                print(f"  rate limited, waiting {wait}s...")
                time.sleep(wait)
                continue
            raise


def to_input_dict(result):
    # this function converts the LLM answer into an OpenMFDA+ input_dict format
    out = {}
    reagent_count = 0
    for item in result["inputs"]:
        vol = float(item["volume_uL"])
        if vol <= 0:
            continue
        role = item["role"]
        if role == "sample":
            key = "sample"
        elif role == "diluent":
            key = "H2O"
        else:
            reagent_count += 1
            key = f"R{reagent_count}"
        out[key] = out.get(key, 0) + vol # 0 as fallback
    ordered = {k: out[k] for k in INPUT_ORDER if k in out}
    return ordered

    # one assumption: when there are several dilutions that have values (nonzero), they are summed into one H20 input


def parse_spec_vote(pdf_path, runs=3, model=DEFAULT_MODEL):
    # This Run the parser several times and takes the most common answer

    raws = []     # the model's full answers (quotes, pages, notes)
    answers = []  # the converted answers in format

    for i in range(runs):
        raw = parse_spec(pdf_path, model=model)
        raws.append(raw)
        answers.append(to_input_dict(raw)) # adds to the list

    # find the answer that shows up the most
    best = None # default
    best_count = 0 # default
    for answer in answers:
        count = answers.count(answer) # how many runs gave this exact answer
        if count > best_count:
            best = answer
            best_count = count

    return best, best_count / runs, raws


def main():
    ap = argparse.ArgumentParser(description="Extract OpenMFDA+ inputs from an assay sheet")
    ap.add_argument("pdf")
    ap.add_argument("--runs", type=int, default=3, help="number of runs for majority vote")
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--assay", help="override the assay name")
    ap.add_argument("--out", help="write spec JSON for main_auto.py")
    args = ap.parse_args()

    # fallback if key not found
    if not os.environ.get("GROQ_API_KEY"):
        sys.exit("Set GROQ_API_KEY in .env first")

    # calls function
    winner, agreement, raws = parse_spec_vote(args.pdf, runs=args.runs, model=args.model)
    assay = (args.assay or raws[0].get("assay", "assay")).lower().replace(" ", "_")

    print(f"Assay: {assay}")
    print(f"Inputs (uL): {winner}")
    print(f"Agreement across {args.runs} runs: {agreement:.0%}")

    # formatting and output
    for item in raws[0]["inputs"]:
        print(f"  {item['role']:8} {item['volume_uL']:>8} uL  p.{item.get('page', '?')}  \"{item['evidence']}\"")
    if raws[0].get("notes"):
        print(f"Notes: {raws[0]['notes']}")

    if args.out:
        spec = {"assay": assay, "input_dict_uL": winner, "agreement": agreement,
                "model": args.model, "source_pdf": os.path.basename(args.pdf),
                "raw_runs": raws}
        with open(args.out, "w") as f:
            json.dump(spec, f, indent=2)
        print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()