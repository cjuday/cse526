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
.\.venv\Scripts\python.exe verify_bootstrap.py
```

## Bootstrap analysis and viewer

Five prepared TreeBASE DNA alignments are included in `data/biological`.

```powershell
.\.venv\Scripts\python.exe week3.py data/biological --replicates 100 --seed 42 --output outputs/week3
Start-Process viewer.html
```

Select an alignment and method. Compare the plain, numerical-support, and
explanation views. Select an internal node in the explanation view to inspect
its support. Long sequence labels show their full names on hover.

The viewer uses equal horizontal spacing to show topology. NJ is displayed with
an arbitrary root and uses unrooted split support. UPGMA uses rooted clade support.
Bootstrap percentages describe resampling frequency under the selected method.

The Week 3 output folder contains the viewer, supported Newick trees,
`results.json`, and `summary.csv`. The source records and preprocessing details
are in `data/manifest.json`. Original source trees are supplied reconstructions.
The prepared inputs reuse the benchmark's equal-length processed DNA sequences;
no MAFFT realignment was performed. Original homology and alignment methods need
further curation before biological conclusions.

To reproduce data selection, download and process the recorded archive:

```powershell
.\.venv\Scripts\python.exe prepare_data.py
```

`questionnaire.md` contains pilot tasks and scoring instructions. Participant
evaluation has not yet been conducted. `task_answer_key.csv` provides concrete
support-frequency questions and answers for the generated trees; keep the answer
column hidden from participants.

## Output

The selected output folder contains:

- `distances.csv` — pairwise sequence distances.
- `comparable_sites.csv` — number of sites compared for each sequence pair.
- `upgma.nwk` and `nj.nwk` — trees in Newick format.
- `upgma.png` and `nj.png` — tree images.
- `run.json` — input checksum, settings, and library versions.
