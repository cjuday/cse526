# PhyloExplain Week 2

Python 3.12 pipeline for aligned DNA, pairwise distances, UPGMA, and neighbor joining.

## Run on this computer

From the course workspace in PowerShell:

```powershell
.\phyloexplain\run.ps1
.\phyloexplain\run.ps1 -Verify
```

The launcher detects a project virtual environment or the current Codex runtime automatically. Outputs appear in `phyloexplain/outputs/toy` regardless of the terminal's current folder.

## Run with a standard Python installation

From this folder:

```powershell
python -m venv .venv
.venv/Scripts/python -m pip install -r requirements.txt
.venv/Scripts/python verify.py
.venv/Scripts/python pipeline.py data/toy.fasta --output outputs/toy
```

Replace `data/toy.fasta` with your aligned DNA FASTA. At least three unique IDs and equal nonzero sequence lengths are required. Align biological sequences with MAFFT before using this pipeline.

Outputs include `distances.csv`, `comparable_sites.csv`, UPGMA/NJ Newick files and PNG images, and `run.json` with the input SHA-256 and settings.

## Methods and verification

Distance is the fraction of mismatches among columns containing A/C/G/T in both sequences. Gaps and ambiguous bases are excluded separately for each pair. A pair with zero comparable sites is rejected. Different pairs can consequently use different numbers of columns, recorded in `comparable_sites.csv`.

UPGMA uses cluster-size-weighted average distances and produces a rooted ultrametric tree. NJ uses the Q criterion and limb-length equations and produces an unrooted tree displayed with an arbitrary root. Negative NJ branches are retained. Newick text alone may not preserve rootedness in every viewer; consult the method metadata. Ties use the first pair in active-cluster order.

Verification covers a known additive NJ example, hand-calculated sequence distances, missing comparable sites, and 70 deterministic random matrices with 3–9 leaves. NJ patristic distances are compared with Biopython. UPGMA is compared with an independent oracle that recalculates all original leaf-pair averages. Biopython 1.88's UPGMA implementation averages cluster distances equally, which differs from cluster-size-weighted UPGMA when cluster sizes differ.

The included five-sequence alignment is synthetic test data. Its provenance is in `data/source.json`. Biological dataset collection, MAFFT execution, bootstrap support, and the interactive interface are pending. No empirical evolutionary conclusions can be drawn from this synthetic example.

## Week 2 progress

Implemented aligned-DNA FASTA validation, pairwise p-distances with documented gap handling, UPGMA, and neighbor joining. Verified NJ against Biopython and UPGMA against independent leaf-pair averages, including toy and deterministic random cases. Exported distance matrices, Newick trees, images, and run metadata using a synthetic example. Biological alignment collection and bootstrap analysis are next.
