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
    for state in range(len(dfa.site)+1):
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