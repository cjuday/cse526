# PhyloExplain

Requires Python 3.12 or later. Run these commands from the `phyloexplain` folder in PowerShell.

## Setup

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

## Run

Run the included sample alignment:

```powershell
.\.venv\Scripts\python.exe pipeline.py data/toy.fasta --output outputs/toy
```

The sample contains five synthetic DNA sequences for testing.

To use your own alignment:

```powershell
.\.venv\Scripts\python.exe pipeline.py "path/to/alignment.fasta" --output outputs/my_alignment
```

Input must be an aligned DNA FASTA file with at least three sequences, unique sequence IDs, and equal sequence lengths.

## Run checks

```powershell
.\.venv\Scripts\python.exe verify.py
```

## Output

The selected output folder contains:

- `distances.csv` — pairwise sequence distances.
- `comparable_sites.csv` — number of sites compared for each sequence pair.
- `upgma.nwk` and `nj.nwk` — trees in Newick format.
- `upgma.png` and `nj.png` — tree images.
- `run.json` — input checksum, settings, and library versions.
