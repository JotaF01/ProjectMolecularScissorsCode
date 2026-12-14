Jesus Ramirez Ardila

Theory of Computing

December 12, 2026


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
For EcoRI and BamHI, Q = {q0, q1, .. , q6} 
For HincII, Q = {q0, q1, .. , q7}
Start q0.

Accepting states are q6 for EcoRI and BamHI, and q7 for HincII.

Key transitions = any G goes to q1, because it can start a new site, any other wrong letter 
goes back to q0. 

## How to run this program

Requires Python 3.10 or newer.

```bash
pip install -r requirements.txt
python -m pytest -v
cd src
python run_puc19.py
```
To run the tests.

## Project Files

The project consists of several files that work together to implement and validate the restriction enzyme scanners.:

- BamHIScannerDFA.jff
- HincIIScannerDFA.jff
- dfa.py
- jflap.py
- run_puc19.py
- test_enzymes.py

## Data

To test the automata, I used the pUC19 plasmid sequence obtained from NCBI GenBank. The sequence was scanned with EcoRI, BamHI, and HincII DFAs, and th results were saved for analysis.

The EcoRI site was found at position 396, the BamHI 417 and the HincII 429. These positions matched the results from NEBcutter, showing that the automata correctly identifed the restriction sites in the DNA sequence.

## Use of AI tools

I used Claude (Anthropic) as a support tool to brainstorm the topic, discuss ideas and organize my options, also used as a guide during the development of the project and to help me debug errors in the code.