"""
calculate_IFP.py

IFP calculation as used in the manuscript:
"Shared physicochemical properties between RNA-binding proteins and those
encoded by target mRNAs"

Overview
--------
For each mRNA in an eCLIP-derived mRNA-RBP interactome, this script computes
the Interactome Feature Profile (IFP): a z-score describing how the mean
physicochemical scale value (e.g. polarity) of an mRNA's bound RBPs compares
to a null distribution of randomly assembled RBP sets of the same size,
sampled according to each RBP's empirical binding promiscuity.

Pipeline
--------
1. Load the eCLIP mRNA-RBP interactome, a reference set of amino-acid scales,
   and MANE Select protein sequences.
2. For every RBP in the dataset, compute its mean scale value from its amino
   acid sequence (calc_polarity_score).
3. Estimate each RBP's binding promiscuity from the interactome (its share of
   all observed mRNA-RBP interactions) to use as a sampling probability.
4. For every distinct number of bound RBPs (L) observed across mRNAs, draw
   N random RBP sets of size L (weighted by promiscuity) and compute the
   mean/std of their scale values -> permutation null distribution per L.
5. For each mRNA, z-score its observed mean RBP scale value against the
   null distribution for its number of binders -> IFP.

Required input files (paths are set in the "Input files" section below)
-------------------------------------------------------------------------
- eCLIP_interactome.pkl : dict {mRNA_id: [list of interacting RBP names]}
    Binary eCLIP interaction data: for each mRNA (key), which RBPs bind it
    (values), irrespective of binding site (5' UTR / CDS / 3' UTR).
- reference_scales.pkl  : dict {scale_name: {amino_acid: value or None}}
    602 amino-acid physicochemical scales used in the manuscript. A value of
    None marks amino acids not defined for a given scale (e.g. Gly/Pro in
    some sidechain scales).
- eCLIP_RBP_MANE_sequences.pkl : dict {protein_name: {'protein': amino_acid_sequence, ...}}
    Protein sequence annotations for the ~150 RBPs present in the eCLIP
    interactome (eCLIP_interactome.pkl). Sequences are sourced from MANE
    Select (Morales, J., Pujar, S., Loveland, J.E. et al. A joint NCBI and
    EMBL-EBI transcript set for clinical genomics and research. Nature 604,
    310-315 (2022). https://doi.org/10.1038/s41586-022-04558-8). This file is
    a subset of the full MANE Select dataset (~20,000 protein-coding genes),
    restricted to only the RBPs used in this analysis to keep the repository
    lightweight; see build_MANE_dict_subset.py for how this subset was
    generated.

Output
------
- ifp : np.ndarray, shape (n_mRNAs, n_scales)
    Rows follow the iteration order of CLIP_mRNA.keys(); columns follow the
    order of SCALE_NAMES.

Runtime note
------------
Permutation sampling (N=100,000 draws per distinct binder count L) is the
main cost. Once permut_params/num_binders are computed, IFPs for a
*different* scale can be recomputed cheaply by re-running only the scale
precomputation and compute_ifp() (see manuscript Methods).
"""

import pickle
import numpy as np


# ---------------------------------------------------------------------------
# Input files (edit paths as needed)
# ---------------------------------------------------------------------------
MANE_DICT_FILE = "eCLIP_RBP_MANE_sequences.pkl"  # protein sequences for the RBPs used in this analysis
                                                  # (subset of MANE Select; see docstring above)
CLIP_INTERACTOME_FILE = "eCLIP_interactome.pkl"
REFERENCE_SCALES_FILE = "reference_scales.pkl"

# Scale(s) used to compute the IFP. Any subset of reference_scales' keys can
# be selected here; permutation parameters only need to be recomputed if the
# set of mRNAs/interactome changes, not if only the scale changes.
SCALE_NAMES = ["PR"]

# Number of permutation draws per distinct binder count L
N_PERMUTATIONS = 100_000


# ---------------------------------------------------------------------------
# Load input data
# ---------------------------------------------------------------------------
with open(MANE_DICT_FILE, "rb") as file:
    MANE_dict = pickle.load(file)

with open(CLIP_INTERACTOME_FILE, "rb") as f:
    CLIP_mRNA = pickle.load(f)

with open(REFERENCE_SCALES_FILE, "rb") as f:
    reference_scales = pickle.load(f)

SCALES = [reference_scales[name] for name in SCALE_NAMES]


# ---------------------------------------------------------------------------
# Core functions
# ---------------------------------------------------------------------------
def compute_ifp(CLIP_mRNA, context='', FULL=False):
    """Compute the z-scored IFP for every mRNA in CLIP_mRNA, using the
    precomputed permutation null distribution (permut_params, num_binders)
    and per-protein scale values (all_protein_SCALE) from the global scope.

    Parameters
    ----------
    CLIP_mRNA : dict {mRNA_id: [list of interacting RBP names]}
    context : str, optional
        Label for the mRNA region analyzed (e.g. 'full_length_mRNA', 'CDS',
        'UTR'). Not used in the computation itself; kept for bookkeeping /
        logging when this function is called for different region subsets.
    FULL : bool, optional
        Flag indicating whether CLIP_mRNA represents full-length mRNA
        interactions (as opposed to a region-restricted subset). Not used in
        the computation itself; kept for bookkeeping alongside `context`.

    Returns
    -------
    np.ndarray, shape (n_mRNAs, n_scales)
    """
    IFPs = []
    for i in range(len(CLIP_mRNA)):
        print(f'IFP calculation... {i}')
        interacting_proteins = CLIP_mRNA[list(CLIP_mRNA.keys())[i]]  # interacting proteins of current mRNA

        mean_SCALE = []
        for I, S in enumerate(SCALES):
            mean_SCALE.append(mean_protein_aa_comp_precomputed(interacting_proteins, all_protein_SCALE[:, I], all_protein_aa_comp_index))

        tmp_z_vector_SCALE = []

        L = len(interacting_proteins)
        index = num_binders.index(L)

        random_background_SCALE_mean = permut_params[index, 0]  # permutation mean per scale, for this L
        random_background_SCALE_std = permut_params[index, 1]   # permutation std per scale, for this L

        for I, S in enumerate(SCALES):
            tmp_z_vector_SCALE.append(calc_z_score(random_background_SCALE_mean[I], random_background_SCALE_std[I], mean_SCALE[I]))
        IFPs.append(tmp_z_vector_SCALE)

    IFPs = np.array(IFPs)
    return IFPs


def generate_permuted_interactomes_calc_feature(CLIP_mRNA):
    """Precompute per-protein scale values, binding promiscuity, and the
    permutation null-distribution parameters (mean/std per scale) needed by
    compute_ifp().

    Returns
    -------
    all_protein_aa_comp_index : dict {protein_name: row index in all_protein_SCALE}
    all_protein_SCALE : np.ndarray, shape (n_proteins, n_scales)
    protein_promiscuity : dict {protein_name: empirical binding probability}
    permut_params : np.ndarray, shape (n_distinct_binder_counts, 2, n_scales)
        Permutation mean (index 0) and std (index 1) per scale, per distinct
        number of binders L.
    num_binders : list of int
        Distinct binder counts L, in the same order as permut_params rows.
    """
    CLIP_proteins = {}
    for mRNA in CLIP_mRNA:
        for protein in CLIP_mRNA[mRNA]:
            if protein not in CLIP_proteins:
                CLIP_proteins[protein] = []

    # Precompute each protein's mean scale value from its amino acid sequence
    all_protein_aa_comp_index = {}  # protein : row index in all_protein_SCALE
    all_protein_SCALE = []

    for i, protein in enumerate(CLIP_proteins):
        all_protein_aa_comp_index[protein] = i
        aa_seq = MANE_dict[protein]['protein']
        tmp = []
        for s in SCALES:
            tmp.append(calc_polarity_score(aa_seq, s))
        all_protein_SCALE.append(np.array(tmp))
    all_protein_SCALE = np.array(all_protein_SCALE)

    # Protein binding promiscuity, used as sampling probability in the permutation test
    protein_promiscuity = get_promiscuity_probability_protein(CLIP_mRNA)
    # Bring promiscuity values into the same protein order as all_protein_SCALE
    protein_promiscuity_p = []
    for protein in all_protein_aa_comp_index:
        protein_promiscuity_p.append(protein_promiscuity[protein])
    protein_promiscuity_p = np.array(protein_promiscuity_p)

    # Precompute permutation null-distribution parameters (mean/std per scale, per L)
    permut_params, num_binders = precompute_permutation_samples(
        CLIP_mRNA, protein_promiscuity_p, all_protein_aa_comp_index, all_protein_SCALE, N=N_PERMUTATIONS
    )

    return all_protein_aa_comp_index, all_protein_SCALE, protein_promiscuity, permut_params, num_binders


def get_promiscuity_probability_protein(CLIP_mRNA_data):
    """Empirical probability of drawing a given RBP, based on its binding
    promiscuity: its share of all observed mRNA-RBP interactions in the
    eCLIP dataset (binary interactions, i.e. bound/not bound per pair)."""
    all_protein_count = {}
    for mRNA in CLIP_mRNA_data:
        for protein in CLIP_mRNA_data[mRNA]:
            if protein not in all_protein_count:
                all_protein_count[protein] = 1
            else:
                all_protein_count[protein] += 1

    all_protein_probability = {}
    for protein in all_protein_count:
        all_protein_probability[protein] = all_protein_count[protein] / sum(all_protein_count.values())

    return all_protein_probability


def precompute_permutation_samples(CLIP_mRNA, protein_promiscuity_p, all_protein_aa_comp_index, all_protein_SCALE, N=10000):
    """For every distinct number of interacting RBPs (L) observed across
    mRNAs in CLIP_mRNA, draw N random RBP sets of size L (weighted by
    protein_promiscuity_p) and compute the mean/std of their scale values.
    This builds the permutation null distribution used for z-scoring in
    compute_ifp().

    Requires protein_promiscuity_p to be precomputed and aligned with the
    protein order in all_protein_aa_comp_index / all_protein_SCALE.
    """
    Num_RBP_binders = []
    for mRNA in CLIP_mRNA:
        binders = len(CLIP_mRNA[mRNA])
        Num_RBP_binders.append(binders)

    Num_RBP_binders = list(set(Num_RBP_binders))
    permutation_parameters = []  # [mean, std] per L
    for L in Num_RBP_binders:
        random_SCALE = []
        for q in range(N):
            tmp = np.random.choice(list(all_protein_aa_comp_index.keys()), size=L, p=protein_promiscuity_p)

            random_SCALE_tmp = []
            for I, S in enumerate(SCALES):
                random_SCALE_tmp.append(mean_protein_aa_comp_precomputed(tmp, all_protein_SCALE[:, I], all_protein_aa_comp_index))
            random_SCALE.append(random_SCALE_tmp)

        random_background_SCALE_mean = np.mean(random_SCALE, axis=0)
        random_background_SCALE_std = np.std(random_SCALE, axis=0)
        permutation_parameters.append(np.array([random_background_SCALE_mean, random_background_SCALE_std]))

    return np.array(permutation_parameters), Num_RBP_binders


def mean_protein_aa_comp_precomputed(interactome, ALL_PROTEIN_COMP, all_protein_aa_comp_index):
    """Mean scale value across a list of interacting proteins (interactome),
    looked up from precomputed per-protein scale values."""
    indices = []
    for protein in interactome:
        indices.append(all_protein_aa_comp_index[protein])

    interactome_matrix = ALL_PROTEIN_COMP[indices]
    return np.mean(interactome_matrix, axis=0)


def calc_polarity_score(aa_seq, scale):
    """Length-normalized sum of per-residue scale values ('FACTOR I' scale,
    or any custom amino-acid scale with the same {aa: value} format).
    Residues with an undefined value in the scale (e.g. Gly, Pro in some
    sidechain scales) are excluded from both the sum and the normalization
    length. Selenocysteine ('U') is skipped, as it is not covered by
    standard amino-acid scales."""
    score = 0
    CORRECTION = 0  # number of amino acids with an undefined (None) value in this scale
    for aa in aa_seq:
        if aa == 'U':
            continue
        if scale[aa] is None:
            CORRECTION += 1
            continue
        score += scale[aa]

    return score / (len(aa_seq) - CORRECTION)


def calc_z_score(m, s, x):
    """Standard z-score of x against a distribution with mean m and std s."""
    return (x - m) / s


# ---------------------------------------------------------------------------
# Run IFP calculation
# ---------------------------------------------------------------------------
print("Permuting interactomes ...")
all_protein_aa_comp_index, all_protein_SCALE, protein_promiscuity, permut_params, num_binders = generate_permuted_interactomes_calc_feature(CLIP_mRNA)
print("Done")

print(f"Starting IFP calculation for {len(CLIP_mRNA)} mRNAs")
ifp = compute_ifp(CLIP_mRNA, context='full_length_mRNA', FULL=True)
print("Done")
