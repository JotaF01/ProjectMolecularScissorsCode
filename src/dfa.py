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