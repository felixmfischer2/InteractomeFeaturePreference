# Interactome Feature Profile (IFP) calculation

Code accompanying the manuscript:

> **Shared physicochemical properties between RNA-binding proteins and those encoded by target mRNAs**
> **Repository status: This repository currently contains the core IFP calculation underlying the initial submission. Additional analyses from the manuscript will be added here during revision. Each stage of development is archived as a separate versioned release (see badge/links below); the version corresponding to the initial submission is preserved and citable independent of later additions.**

This repository contains the code used to compute the Interactome Feature
Profile (IFP) for each mRNA in an eCLIP-derived mRNA–RBP interactome, as
described in the Methods section of the manuscript.

## What this code does

For each mRNA, the IFP is a z-score describing how the mean physicochemical
property (e.g. polarity, from a given amino-acid scale) of its bound RNA-binding
proteins (RBPs) compares to a null distribution of randomly assembled RBP sets
of the same size. RBPs for the null distribution are sampled according to
their empirical binding promiscuity in the eCLIP dataset (i.e. how many mRNAs
each RBP is observed to bind).

Steps performed by `calculate_IFP.py`:

1. Load the eCLIP mRNA–RBP interactome, the reference set of amino-acid
   scales, and MANE Select protein sequences.
2. Compute each RBP's mean scale value from its amino acid sequence.
3. Estimate each RBP's binding promiscuity from the interactome.
4. For every distinct number of bound RBPs (L) observed across mRNAs, draw
   100,000 random RBP sets of size L (weighted by promiscuity) and compute
   the mean/std of their scale values — this is the permutation null
   distribution for that L.
5. For each mRNA, z-score its observed mean RBP scale value against the null
   distribution matching its number of binders. This z-score is the IFP.

## Repository contents

| File | Description |
|---|---|
| `calculate_IFP.py` | Main analysis script (see docstring at the top of the file for full details) |
| `build_MANE_dict_subset.py` | Helper script documenting how `eCLIP_RBP_MANE_sequences.pkl` was derived from the full MANE Select dataset (provided for provenance/reproducibility; not needed to run the main analysis) |
| `README.md` | This file |
| `requirements.txt` | Python package dependencies |

## Input data

This script requires three input files (pickled Python objects), described
below. These are provided alongside this code (see **Data availability**
below for where to obtain/cite them).

| File | Format | Description |
|---|---|---|
| `eCLIP_interactome.pkl` | `dict {mRNA_id: [RBP_name, ...]}` | Binary eCLIP mRNA–RBP interaction data: for each mRNA, the list of RBPs bound to it (irrespective of binding site — 5' UTR / CDS / 3' UTR) |
| `reference_scales.pkl` | `dict {scale_name: {amino_acid: value or None}}` | 602 amino-acid physicochemical scales used in the manuscript. `None` marks amino acids undefined for a given scale (e.g. Gly/Pro in some sidechain scales) |
| `eCLIP_RBP_MANE_sequences.pkl` | `dict {protein_name: {'protein': amino_acid_sequence, ...}}` | Protein sequence annotations for the ~150 RBPs present in `eCLIP_interactome.pkl`. Sequences are sourced from MANE Select ([Morales et al., *Nature* 2022](https://doi.org/10.1038/s41586-022-04558-8)). This is a subset of the full MANE Select dataset (~20,000 protein-coding genes), restricted to only the RBPs used in this analysis to keep the repository lightweight — see `build_MANE_dict_subset.py` |

Set the paths to these files at the top of `calculate_IFP.py`:

```python
MANE_DICT_FILE = "eCLIP_RBP_MANE_sequences.pkl"
CLIP_INTERACTOME_FILE = "eCLIP_interactome.pkl"
REFERENCE_SCALES_FILE = "reference_scales.pkl"
```

## Usage

```bash
pip install -r requirements.txt
python calculate_IFP.py
```

The scale(s) used for the IFP calculation are set via `SCALE_NAMES` near the
top of the script (default: `["PR"]`, the polarity scale used as the primary
example in the manuscript). Any subset of the 602 scales in
`reference_scales.pkl` can be substituted here.

Console output reports progress through the permutation step and the
per-mRNA IFP calculation.

## Output

`ifp`: a NumPy array of shape `(n_mRNAs, n_scales)`. Row order follows
`CLIP_mRNA.keys()`; column order follows `SCALE_NAMES`.

## Runtime

The permutation step (100,000 draws per distinct number of RBP binders
observed in the dataset) is the main computational cost. Once the
permutation parameters are computed for a given interactome, IFPs for a
*different* amino-acid scale can be recomputed cheaply by re-running only
the per-protein scale precomputation and `compute_ifp()` — see the
manuscript Methods for details.

## Dependencies

See `requirements.txt`. Tested with Python 3.10+.

## Data availability

[Add details on where `eCLIP_interactome.pkl`, `reference_scales.pkl`, and
`eCLIP_RBP_MANE_sequences.pkl` are archived — e.g. this same Zenodo record, or
a separate accession — and their DOI/accession number, matching the Data
Availability Statement in the manuscript.]

## Citation

If you use this code, please cite:

[Add full manuscript citation once available/published, plus this
repository's Zenodo DOI, e.g.:]

> [Author list]. Shared physicochemical properties between RNA-binding
> proteins and those encoded by target mRNAs. *Cell* (year). DOI: [DOI]
>
> Code archived at Zenodo: DOI: [10.5281/zenodo.XXXXXXX]


## Contact

Felix Fischer (felix.fischer@univie.ac.at), University of Vienna
