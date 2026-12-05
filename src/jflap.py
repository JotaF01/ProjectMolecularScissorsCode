import xml.etree.ElementTree as ET

def load_jff(path, alphabet="ACGT"):

    automaton = ET.parse(path).getroot().find("automaton")

    states = []
    start = None
    finals = set()

    for s in automaton.iter("state"):
        q = int(s.get("id"))
        states.append(q)

        if s.find("initial") is not None:
            start = q
        if s.find("final") is not None:
            finals.add(q)
    delta = {}

    for t in automaton.iter("transition"):
        origin = int(t.findtext("from"))
        symbol = t.findtext("read")
        target = int(t.findtext("to"))

        if(origin, symbol) in delta:
            raise ValueError(f"Not DFA: two transitions for ({origin}, {symbol})")
        delta[(origin, symbol)] = target

    expected = len(states) * len(alphabet)
    if len(delta) != expected:
        raise ValueError(f"Not completed DFA: There are {len(delta)} transitions, required{expected}")

    return delta, start, finals

if __name__ =="__main__":
    from dfa import SiteDFA

    delta, start, finals = load_jff("../jflap/EcoRIScannerDFA.jff")
    ecori =SiteDFA("GAATTC")

    print("JFLAP transitions:", len(delta))
    print("Same initial state:", start == ecori.start)
    print("Same Final States:", finals == {ecori.final})
    print("Same delta:", delta == ecori.delta)
