"""
build_MANE_dict_subset.py

One-time helper script (not part of the main analysis pipeline).

The full MANE Select dataset (Morales, J., Pujar, S., Loveland, J.E. et al.
A joint NCBI and EMBL-EBI transcript set for clinical genomics and research.
Nature 604, 310-315 (2022), https://doi.org/10.1038/s41586-022-04558-8)
covers ~20,000 protein-coding genes and is too large to distribute in this
repository. calculate_IFP.py only ever needs the protein sequences of the
~150 RBPs that appear in the eCLIP interactome (eCLIP_interactome.pkl).

This script subsets a full local MANE_dict.pkl down to just those entries
and saves a small "eCLIP_RBP_MANE_sequences.pkl" suitable for the repository
(this is the file distributed alongside calculate_IFP.py).

Run this once, locally, against your full MANE_dict.pkl. Only the resulting
subset file needs to be committed to the repo / uploaded to Zenodo.
"""

import pickle

# ---------------------------------------------------------------------------
# Paths (edit as needed)
# ---------------------------------------------------------------------------
FULL_MANE_DICT_FILE = None        # path to your full, local MANE_dict.pkl
CLIP_INTERACTOME_FILE = "eCLIP_interactome.pkl"
OUTPUT_FILE = "eCLIP_RBP_MANE_sequences.pkl"


def main():
    with open(FULL_MANE_DICT_FILE, "rb") as f:
        mane_dict = pickle.load(f)

    with open(CLIP_INTERACTOME_FILE, "rb") as f:
        clip_mrna = pickle.load(f)

    # Collect the set of unique RBPs (proteins) referenced anywhere in the interactome
    rbps_used = set()
    for mrna in clip_mrna:
        for protein in clip_mrna[mrna]:
            rbps_used.add(protein)

    print(f"{len(rbps_used)} unique RBPs referenced in the interactome")

    # Subset the full MANE_dict down to only the RBPs used in this analysis
    missing = []
    mane_dict_subset = {}
    for protein in rbps_used:
        if protein in mane_dict:
            mane_dict_subset[protein] = mane_dict[protein]
        else:
            missing.append(protein)

    if missing:
        print(f"WARNING: {len(missing)} RBP(s) not found in MANE_dict and will be missing from the subset:")
        print(missing)

    with open(OUTPUT_FILE, "wb") as f:
        pickle.dump(mane_dict_subset, f)

    print(f"Saved {len(mane_dict_subset)} entries to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
