Jesus Ramirez Ardila

Theory of Computing

December 5, 2026


# Project Molecular Scissors Code

Restriction enzymes are proteins that cut DNA in specific places. Each enzyme looks for 
a short sequence, for example EcoRI cuts at GAATTC. In the end, this is a pattern matching problem with only four letters A, C, 
G and T. 

A DFA reads each base only once and never goes back, so it is a very efficient way to 
scan long sequences.

**Question**

Can a DFA built from restriction enzyme patterns find every cut site in real plasmid 
(pUC19) as accurately as NEBcutter, and which DNA features, such as hairpins, require 
more than finite memory? 

## Draft components

M = (Q,Σ,δ,qo,F) 
Σ = { A, C, G, T} 
Q = {q0, q1, .. , q6} 
Start q0, F={q6} 
Key transitions = any G goes to q1, because it can start a new site, any other wrong letter 
goes back to q0. 

## How to run this program

Requires Python 3.10 or newer.

```bash
pip install -r requirements.txt
python -m pytest -v
```
To run the tests.

## Project Files

The project consists of several files that work together to implement and validate the EcoRI recognition scanner. The EcoRIScannerDFA.jff file contains the DFA designed in JFLAP and provides a graphical representation of the automaton. The DNA scanning functionality is implemented in scanner.py, which reads a sequence only once and reports the starting positions of all detected sites. To ensure correctness, test_ecori.py includes 15 test covering the main functionality of the project.

## Use of AI tools

I used Claude (Anthropic) as a guide during development of the project and to help me debug errors.
