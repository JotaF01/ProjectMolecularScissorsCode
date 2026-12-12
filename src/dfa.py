class SiteDFA:

    def __init__(self, site, alphabet="ACGT"):
        self.site = site
        self.alphabet = alphabet
        self.start = 0
        self.final = len(site)
        self.delta = {}

        for i in range(len(site) +1):
            for a in alphabet:
                self.delta[(i, a)] = self._next_state(i, a)

    def _next_state(self, i, a):
        text = self. site[:i] + a
        for k in range(len(text), 0, -1):
            if text.endswith(self.site[:k]):
                return k
        return 0

    def accepts(self, word):
        q = self.start
        for a in word:
            q = self.delta[(q, a)]
        return q == self.final


if __name__=="__main__":
    ecori = SiteDFA("GAATTC")
    print(ecori.accepts("GAATTC"))
    print(ecori.accepts("AAGAATTC"))
    print(ecori.accepts("GAATT"))
    print(ecori.accepts("GAATTCA"))


def show_cases(dfa, cases):
    for word, expected in cases:
        got = dfa.accepts(word)
        print(f"{word:10} expected={expected} got={got}")

def show_table(dfa):
    print("   A  C  G  T")
    for state in range(len(dfa.delta)//4):
        targets = []
        for a in "ACGT":
            targets.append("q" + str(dfa.delta[(state, a)]))
        print(f"q{state}  " + "  ".join(targets))

if __name__=="__main__":
    bamhi = SiteDFA("GGATCC")

    show_cases(bamhi, [
        ("GGATCC", True),
        ("TTGGATCC", True),
        ("GGATC", False),
        ("GAATTC", False),
    ])
    print()
    show_table(bamhi)

IUPAC_CODES = {
    "A":{"A"}, "C":{"C"},"G":{"G"},"T":{"T"},
    "R":{"A","G"},
    "Y":{"C","T"},
}

class PatternDFA:

    def __init__(self,site,alphabet="ACGT"):
        self.site = site
        self.alphabet = alphabet
        self.positions = [IUPAC_CODES[letter]for letter in site]
        self.subsets = []
        self.delta = {}
        self._build()

    def _nfa_move(self,subset,base):
        result = {0}
        for state in subset:
            if state < len(self.site)and base in self.positions[state]:
                result.add(state + 1)
        return frozenset(result)

    def _build(self):
        ids = {}
        queue = [frozenset({0})]
        ids[queue[0]] = 0

        for subset in queue:
            current = ids[subset]
            for base in self.alphabet:
                nxt = self._nfa_move(subset,base)
                if nxt not in ids:
                    ids[nxt] = len(queue)
                    queue.append(nxt)
                self.delta[(current,base)] = ids[nxt]

        self.subsets = queue
        self.start = 0
        for subset in queue:
            if len(self.site) in subset:
                self.final = ids[subset]

    def accepts(self,word):
        state = self.start
        for base in word:
            state = self.delta[(state,base)]
        return state == self.final

if __name__=="__main__":
    hincii = PatternDFA("GTYRAC")

    show_cases(hincii, [
        ("GTCAAC", True),
        ("GTCGAC", True),
        ("GTTAAC", True),
        ("GTTGAC", True),
        ("AGTCAAC", True),
        ("GTGCAC", False),
    ])

    print()
    for state, subset in enumerate(hincii.subsets):
        print(f"q{state} = {sorted(subset)}")
    print()
    show_table(hincii)
