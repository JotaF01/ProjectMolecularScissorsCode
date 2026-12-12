import csv
from pathlib import Path
from dfa import PatternDFA

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
SITES = [
    ("EcoRI","GAATTC"),
    ("BamHI", "GGATCC"),
    ("HincII", "GTYRAC"),
]

def load_plasmid(fasta_path):
    sequence = []
    with open(fasta_path) as handle:
        for line in handle:
            if line.startswith(">"):
                continue
            sequence.append(line.strip().upper())
    return "".join(sequence)

def find_sites(dfa,plasmid):
    size = len(plasmid)
    k = len(dfa.site)
    ring = plasmid + plasmid[:k-1]

    hits = []
    state = dfa.start
    for end, base in enumerate(ring, start=1):
        state = dfa.delta[(state, base)]
        start = end - k + 1
        if state == dfa.final and start <= size:
            hits.append(start)
    return hits

def describe(plasmid, start, k):
    if start + k -1 >len(plasmid):
        return"(junction)"
    return plasmid[start -1:start -1 + k]

def write_trace(machines, plasmid, out_path):
    current = {name: dfa.start for name, dfa in machines.items()}
    with open(out_path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["position","base", *machines])
        for position, base in enumerate(plasmid, start=1):
            for name, dfa in machines.items():
                current[name] = dfa.delta[(current[name], base)]
            writer.writerow([position, base, *(f"q{current[n]}" for n in machines)])

if __name__=="__main__":
    plasmid = load_plasmid(DATA_DIR/"pUC19.fasta")
    machines = {name: PatternDFA(site) for name, site in SITES}
    report = [f"pUC19 length: {len(plasmid)} bp",""]

    for name, site in SITES:
        dfa = machines[name]
        hits = find_sites(dfa, plasmid)
        bases = [describe(plasmid, h, len(site)) for h in hits]
        report.append(f"{name}({site}): {len(hits)} site(s) at {hits}{bases}")

    (DATA_DIR/"puc19results.txt").write_text("\n".join(report)+"\n")
    print("\n".join(report))
    write_trace(machines,plasmid, DATA_DIR / "puc19trace.csv")
    print(f"\n State trace saved: puc19trace.csv ({len(plasmid)}rows)")
