# goeburst_py
`goeburst_py` is a Lightweight tool based on goeBURST algorithm to assign MLST clonal complexes and founder STs directly. 
`goeburst_py` takes standard `mlst` output tables and assigns every isolate to its clonal complex and founder ST in a single command. It runs with Python 3 alone, without Java desktop interface, third-party packages, or external database setup.

## Usage
```bash
python3 goeburst.py mlst_output.tsv
```
Exclude specific isolates (one isolate name per line):
```bash
python3 goeburst.py --exclude exclude_list.txt mlst_output.tsv
```

## Input & Output
- **Input**: Tab-separated `mlst` isolate table (`name`, `species`, `ST`, and allele calls such as `arcC(3) aroE(3) ...`).
- **Output**: `<input>.cc.tsv` (`name`, `ST`, `CC`, `founder`) saved alongside the input file, plus a size-sorted CC summary printed to the terminal.
