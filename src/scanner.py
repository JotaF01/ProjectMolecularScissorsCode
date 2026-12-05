from dfa import SiteDFA
def scan(dfa, sequence):

    sequence = sequence.replace(" ", "").replace("\n", "").upper()

    site_length = len(dfa.site)
    state = dfa.start
    found = []

    for index in range(len(sequence)):
        base = sequence[index]
        state = dfa.delta[(state, base)]

        if state == dfa.final:
            end = index + 1
            start = end - site_length + 1
            found.append(start)

    return found

if __name__ == "__main__":
    ecori = SiteDFA("GAATTC")

    print(scan(ecori, "AAGAATTCTT"))
    print(scan(ecori, "GAATTCGAATTC"))
    print(scan(ecori, " acgt gaattc"))
    print(scan(ecori, "ACGTACGT"))