import click
from collections import OrderedDict
import numpy as np
import pandas as pd
from scipy import linalg, stats
from Bio import Phylo
from Bio.File import as_handle
from Bio.Phylo import NewickIO
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.backends.backend_pdf import PdfPages
import os
import json
import warnings
from io import StringIO

import bounded_coalescent


## Custom click to allow grouping arguments
class CustomOption(click.Option):
    def __init__(self, *args, **kwargs):
        kwargs.update({"show_default": True})
        self.help_group = kwargs.pop("help_group", None)
        super(CustomOption, self).__init__(*args, **kwargs)


class CustomCommand(click.Command):
    def format_options(self, ctx, formatter):
        """Writes all the options into the formatter if they exist."""
        opts = OrderedDict()
        for param in self.get_params(ctx):
            rv = param.get_help_record(ctx)
            if rv is not None:
                if hasattr(param, "help_group") and param.help_group:
                    opts.setdefault(str(param.help_group), []).append(rv)
                else:
                    opts.setdefault("Options", []).append(rv)

        for name, opts_group in opts.items():
            with formatter.section(name):
                formatter.write_dl(opts_group)


def get_random_seed():
    r = os.urandom(4)
    return int.from_bytes(r, byteorder="big")


def random_streams(seed):
    """Keep each simulation stage on an independent, reproducible stream."""
    names = ("parameters", "tree", "methylation", "fission", "observation")
    children = np.random.SeedSequence(seed).spawn(len(names))
    return {name: np.random.default_rng(child) for name, child in zip(names, children)}


class LabelPreservingNewickParser(NewickIO.Parser):
    """Keep numeric internal/root labels instead of interpreting them as support."""

    def process_clade(self, clade):
        # Biopython normally converts numeric internal names to confidence values.
        # Finalize the parent relationship without that optional conversion.
        if hasattr(clade, "parent"):
            parent = clade.parent
            parent.clades.append(clade)
            del clade.parent
            return parent


def read_newick_tree(source):
    """Read exactly one tree, preserving tip, internal, and root labels."""
    with as_handle(source) as handle:
        trees = list(LabelPreservingNewickParser(handle).parse())
    if len(trees) != 1:
        raise ValueError("The Newick input must contain exactly one tree")
    return trees[0]


def validate_tree(tree, origin_to_lca=0.0):
    """Require an explicit stem and branch lengths for a binary crown."""
    if tree.root.branch_length is None:
        raise ValueError("The tree must specify a stem length on its root; use ':0' for a zero-length stem")
    for clade in tree.find_clades():
        length = clade.branch_length
        if length is None or not np.isfinite(length) or length < 0:
            raise ValueError("Every tree branch must have an explicit finite, nonnegative length")
        if clade.clades and len(clade.clades) != 2:
            raise ValueError("The tree must be binary: each internal node must have exactly two children")
    if not any(clade is not tree.root and clade.branch_length > 0 for clade in tree.find_clades()):
        raise ValueError("The tree must have at least two tips and a positive crown height")
    if not 0 <= origin_to_lca <= tree.root.branch_length:
        raise ValueError("origin_to_lca must be finite, nonnegative and within the Newick root branch")


def generate_random_tree(samples, eff_pop_size, time, seed, *, generation_time=0.3,
                         origin_to_mrca_bounds=None, max_attempts=10000, r_library=None, rscript="Rscript",
                         origin_to_lca=0.0):
    """Sample a bounded crown and residual stem at a fixed origin age in years."""
    newick, metadata = bounded_coalescent.sample_tree(
        samples, eff_pop_size, generation_time, time, origin_to_mrca_bounds, seed,
        max_attempts, r_library, rscript, origin_to_lca=origin_to_lca,
    )
    tree = read_newick_tree(StringIO(newick))
    validate_tree(tree, origin_to_lca)
    depths = tree.depths()
    tip_ages = np.array([depths[tip] for tip in tree.get_terminals()])
    if len(tip_ages) != samples or not np.allclose(tip_ages, time, rtol=1e-12, atol=0):
        raise ValueError("Bounded sampler output did not preserve the tip count or total origin-to-tip age")
    if not np.isclose(tree.root.branch_length, metadata["stem_duration_years"], rtol=1e-12, atol=0):
        raise ValueError("The bounded sampler's stem was not preserved through Newick output")
    return tree, metadata


def generate_state_var(S):
    return [(k, m) for m in range(S + 1) for k in range(S + 1) if k + m <= S]


def resolve_hemi_rates(mu, gamma, nu, zeta):
    """Use the XML generator's defaults for transitions out of a hemimethylated cell."""
    nu = mu if nu is None else nu
    zeta = gamma if zeta is None else zeta
    for name, rate in (("mu", mu), ("gamma", gamma), ("nu", nu), ("zeta", zeta)):
        if not np.isfinite(rate) or rate < 0:
            raise ValueError(f"{name} must be finite and nonnegative")
    return nu, zeta


def generate_rate_matrix(S, lam, mu, gamma, stateVar=None, *, nu=None, zeta=None):
    nu, zeta = resolve_hemi_rates(mu, gamma, nu, zeta)
    if stateVar is None:
        stateVar = generate_state_var(S)

    if S == 1:
        # Columns are source states U, H, M. A single diploid cell can switch
        # either allele but has no other niche cell to replace.
        single_cell = np.array([
            [-2 * mu, zeta, 0],
            [2 * mu, -(nu + zeta), 2 * gamma],
            [0, nu, -2 * gamma],
        ], dtype=float)
        # k + 2*m counts methylated alleles, indexing U, H and M as 0, 1 and 2.
        order = [k + 2 * m for k, m in stateVar]
        return single_cell[np.ix_(order, order)]

    RateMatrix = np.zeros((len(stateVar), len(stateVar)))

    for down, (k_down, m_down) in enumerate(stateVar):
        for across, (k, m) in enumerate(stateVar):
            if k == k_down - 1 and m == m_down:
                RateMatrix[down, across] = (S - m - k) * (k * lam / (S - 1) + 2 * mu)
            elif k == k_down and m == m_down - 1:
                RateMatrix[down, across] = m * (S - m - k) * lam / (S - 1)
            elif k == k_down + 1 and m == m_down - 1:
                RateMatrix[down, across] = k * (m * lam / (S - 1) + nu)
            elif k == k_down + 1 and m == m_down:
                RateMatrix[down, across] = k * ((S - m - k) * lam / (S - 1) + zeta)
            elif k == k_down and m == m_down + 1:
                RateMatrix[down, across] = m * (S - m - k) * lam / (S - 1)
            elif k == k_down - 1 and m == m_down + 1:
                RateMatrix[down, across] = m * (k * lam / (S - 1) + 2 * gamma)
    # Each source column loses probability at the sum of its outgoing rates.
    np.fill_diagonal(RateMatrix, -RateMatrix.sum(axis=0))

    return RateMatrix


def multinomial_rvs(counts, p, rng=None):
    if rng is None:
        rng = np.random.default_rng()
    if not isinstance(counts, (np.ndarray)):
        counts = np.full(p[0, ...].shape, counts)

    out = np.zeros(np.shape(p), dtype=int)
    ps = np.cumsum(p[::-1, ...], axis=0)[::-1, ...]
    # Conditional probabilities
    with np.errstate(divide="ignore", invalid="ignore"):
        condp = p / ps
    condp[np.isnan(condp)] = 0.0

    for i in range(p.shape[0] - 1):
        binsample = rng.binomial(counts, condp[i, ...])
        out[i, ...] = binsample
        counts -= binsample

    out[-1, ...] = counts

    return out

def wrangle_states(stateHyper, stateDict):
    # Wrangle the outputted daughter crypt back into the 2d state format
    stateOutIdx = np.array([stateDict[(s[0], s[1])] for s in stateHyper.T])
    stateOut = np.zeros((len(stateDict.keys()), stateHyper.shape[1]), dtype = int)
    stateOut[stateOutIdx, np.arange(stateOut.shape[1])] = 1
    return stateOut

def fission_crypt(stateNode, rng=None, fissionmodel='simple'):
    if rng is None:
        rng = np.random.default_rng()

    if fissionmodel == 'simple':
        stateOut1 = stateNode
        stateOut2 = stateNode

    elif fissionmodel == 'double':
        # Calculate S from the number of states, given there are
        # (S+1)(S+2)/2 states
        S = int(0.5 * (np.sqrt(8 * stateNode.shape[0] + 1) - 3))

        # Regenerate the state variables and invert into a dict
        stateVar = generate_state_var(S)
        stateDict = {val:idx for idx, val in enumerate(stateVar)}

        # Double the number of m, k and w stem cells at each site 
        # and then distribute these according to the multivariate
        # hypergeometric distribution
        stateIdx = np.argmax(stateNode, axis = 0)
        stateHyper1 = np.empty((3, stateIdx.shape[0]), dtype = int)
        stateHyper2 = np.empty((3, stateIdx.shape[0]), dtype = int)
        for i, idx in enumerate(stateIdx):
            k, m = stateVar[idx]
            counts = 2 * np.array([k, m, S - k - m])

            stateHyper1[:, i] = rng.multivariate_hypergeometric(counts, 
                                                        S, method='count')
            stateHyper2[:, i] = counts - stateHyper1[:, i]
        
        # Wrangle the outputted daughter crypts back into the 2d state format
        stateOut1 = wrangle_states(stateHyper1, stateDict)
        stateOut2 = wrangle_states(stateHyper2, stateDict)

    elif fissionmodel == 'hyper':
        # Calculate S from the number of states, given there are
        # (S+1)(S+2)/2 states
        S = int(0.5 * (np.sqrt(8 * stateNode.shape[0] + 1) - 3))

        # Regenerate the state variables and invert into a dict
        stateVar = generate_state_var(S)
        stateDict = {val:idx for idx, val in enumerate(stateVar)}

        # At each site distribute m, k and w stem cells according to the 
        # multivariate hypergeometric distribution to S // 2 stem cells
        # (if S is even, else daughter 1 recieves  S // 2 + 1 )
        stateIdx = np.argmax(stateNode, axis = 0)
        stateHyper1 = np.empty((3, stateIdx.shape[0]), dtype = int)
        stateHyper2 = np.empty((3, stateIdx.shape[0]), dtype = int)
        for i, idx in enumerate(stateIdx):
            k, m = stateVar[idx]
            counts = np.array([k, m, S - k - m])

            if (S % 2) == 0:
                interHyper1 = rng.multivariate_hypergeometric(counts, 
                                                            S // 2, method='count')
                interHyper2 = counts - interHyper1

                stateHyper1[:, i] = 2 * interHyper1
                stateHyper2[:, i] = 2 * interHyper2
            else:
                S1 = S // 2 + 1

                interHyper1 = rng.multivariate_hypergeometric(counts, 
                                            S1, method='count')
                interHyper2 = counts - interHyper1

                stateHyper1[:, i] = 2 * interHyper1 - multinomial_rvs(1, interHyper1, rng)
                stateHyper2[:, i] = 2 * interHyper2 + multinomial_rvs(1, interHyper2, rng)

        # Wrangle the outputted daughter crypts back into the 2d state format
        stateOut1 = wrangle_states(stateHyper1, stateDict)
        stateOut2 = wrangle_states(stateHyper2, stateDict)

        if rng.random() < 0.5:
            stateOut1, stateOut2 = stateOut2, stateOut1

    elif fissionmodel == 'bud':
        # Calculate S from the number of states, given there are
        # (S+1)(S+2)/2 states
        S = int(0.5 * (np.sqrt(8 * stateNode.shape[0] + 1) - 3))

        # Regenerate the state variables and invert into a dict
        stateVar = generate_state_var(S)
        stateDict = {val:idx for idx, val in enumerate(stateVar)}

        # At each site distribute m, k and w stem cells with one cell 
        # going to daughter 1 and the rest going to daughter 2
        stateIdx = np.argmax(stateNode, axis = 0)
        stateHyper1 = np.empty((3, stateIdx.shape[0]), dtype = int)
        stateHyper2 = np.empty((3, stateIdx.shape[0]), dtype = int)
        for i, idx in enumerate(stateIdx):
            k, m = stateVar[idx]
            counts = np.array([k, m, S - k - m])

            interHyper1 = rng.multivariate_hypergeometric(counts, 
                                        1, method='count')

            stateHyper1[:, i] = S * interHyper1
            stateHyper2[:, i] = counts

        # Wrangle the outputted daughter crypts back into the 2d state format
        stateOut1 = wrangle_states(stateHyper1, stateDict)
        stateOut2 = wrangle_states(stateHyper2, stateDict)

        if rng.random() < 0.5:
            stateOut1, stateOut2 = stateOut2, stateOut1

    else:
        raise ValueError("fissionmodel must be: 'simple', 'double', 'hyper' or 'bud")
    
    return stateOut1, stateOut2

def evolve_state(RateMatrix, state, dt, rng=None):
    if rng is None:
        rng = np.random.default_rng()

    probStates = linalg.expm(RateMatrix * dt) @ state
    stateNode = multinomial_rvs(1, probStates, rng)

    return stateNode

def convert_state_beta(state, S, stateVar=None):
    if stateVar is None:
        stateVar = generate_state_var(S)

    methState = np.zeros((2 * S + 1, state.shape[1]))
    for index, (k, m) in enumerate(stateVar):
        methState[k + 2 * m, :] += state[index, :]

    betaOut = np.linspace(0, 1, 2 * S + 1) @ methState

    return betaOut


def beta_convert_params(mu, kappa):
    """
    Convert mean/dispersion parameterization of a beta distribution to the ones scipy supports

    """

    if np.any(kappa <= 0):
        raise Exception("kappa must be greater than 0")
    elif np.any(mu <= 0) or np.any(mu >= 1):
        raise Exception("mu must be between 0 and 1")

    alpha = kappa * mu
    beta = kappa * (1 - mu)

    return alpha, beta


def rescale_beta(beta, delta, eta):
    # Linear transform of beta values from between
    # 0 and 1 to between delta and eta
    return (eta - delta) * beta + delta


def add_noise(beta, delta, eta, kappa, rng=None):
    beta_rescale = rescale_beta(beta, delta, eta)
    a, b = beta_convert_params(beta_rescale, kappa)

    return stats.beta.rvs(a, b, random_state=rng)


def all_parents(tree):
    parents = {}
    for clade in tree.find_clades(order="level"):
        for child in clade:
            parents[child] = clade
    return parents

def evolve_branch_with_fission(
    RateMatrix,
    state,
    branch_length,
    rng,
    fission_rate=0.0,
    fissionmodel="simple",
    fission_rng=None,
):
    """
    Evolve `state` along a branch of length `branch_length`, with an
    exponential waiting-time process for crypt fission at rate `fission_rate`.

    At each fission, apply `fission_crypt` and randomly keep one daughter.
    """
    if fission_rng is None:
        fission_rng = rng

    if (branch_length <= 0
        or fission_rate is None
        or fission_rate <= 0
        or fissionmodel == "simple"):
        # No internal fissions; just evolve once along the whole branch
        return evolve_state(RateMatrix, state, branch_length, rng)

    t = 0.0
    current_state = state

    while True:
        # Time to next fission ~ Exp(fission_rate)
        wait_time = fission_rng.exponential(1.0 / fission_rate)

        if t + wait_time >= branch_length:
            # No more fissions before the end of the branch
            dt = branch_length - t
            if dt > 0:
                current_state = evolve_state(RateMatrix, current_state, dt, rng)
            break

        # Evolve to the fission time
        current_state = evolve_state(RateMatrix, current_state, wait_time, rng)

        # Fission, keep one daughter at random
        current_state, _ = fission_crypt(current_state, fission_rng, fissionmodel)

        t += wait_time

    return current_state


def simulate_beta(
    tree,
    S,
    lam,
    mu,
    gamma,
    delta,
    eta,
    kappa,
    N,
    fissionmodel="simple",
    fission_rate=0.0,
    rng=None,
    fission_rng=None,
    observation_rng=None,
    *,
    origin_to_lca=0.0,
    nu=None,
    zeta=None,
    warn_on_founder_split=True,
):
    """
    Simulate fCpG beta values on a tree.

    Parameters
    ----------
    tree : Bio.Phylo tree
    S : int
        Stem cell population size per crypt.
    lam, mu, gamma : float
        Cell replacement rate and per-allele switching rates in fully
        unmethylated and fully methylated cells, respectively.
    nu, zeta : float, optional
        Methylation and demethylation rates in hemimethylated cells throughout
        the tree. Their respective defaults are mu and gamma.
    delta, eta, kappa : float
        Observation/noise parameters (as before).
    N : int
        Number of CpG loci.
    fissionmodel : {'simple','double','hyper','bud'}
        Model for how stem cells are partitioned at each crypt fission.
    fission_rate : float
        Rate of crypt fission along branches (per unit branch length).
        If 0, reduces to the previous behaviour (fissions only at nodes).
    rng, fission_rng, observation_rng : numpy.random.Generator, optional
        Independent generators for methylation, fission, and observation noise.
    origin_to_lca : float
        Years at the start of the root branch spent as a single founder cell.
        At the LCA its state is copied into all S niche cells.
    warn_on_founder_split : bool
        Warn when a supplied root branch is split into founder and crypt phases.
    """
    validate_tree(tree, origin_to_lca)
    if rng is None:
        rng = np.random.default_rng()
    if fission_rng is None:
        fission_rng = np.random.default_rng()
    if observation_rng is None:
        observation_rng = np.random.default_rng()

    stateVar = generate_state_var(S)
    RateMatrix = generate_rate_matrix(S, lam, mu, gamma, stateVar, nu=nu, zeta=zeta)

    lca_to_mrca = tree.root.branch_length - origin_to_lca
    founder_probabilities = np.array([0.5, 0.0, 0.5])  # U, H, M at the origin
    if origin_to_lca > 0:
        if warn_on_founder_split:
            warnings.warn(
                f"Using the first {origin_to_lca:g} years of the {tree.root.branch_length:g}-year "
                "root branch for single-cell evolution without crypt fission. "
                f"The remaining {lca_to_mrca:g} years use the crypt model.",
                stacklevel=2,
            )
        founder_matrix = generate_rate_matrix(1, 0.0, mu, gamma, nu=nu, zeta=zeta)
        founder_probabilities = linalg.expm(founder_matrix * origin_to_lca) @ founder_probabilities

    # Error-free expansion maps a single founder to (0,0), (S,0) or (0,S).
    # Each site draws one shared state for all S cells at the LCA.
    lca_probabilities = np.zeros((len(stateVar), N))
    lca_probabilities[[0, S, -1], :] = founder_probabilities[:, None]

    lca_state = multinomial_rvs(1, lca_probabilities, rng)
    tree.root.fcpgs = evolve_branch_with_fission(
        RateMatrix,
        lca_state,
        lca_to_mrca,
        rng,
        fission_rate=fission_rate,
        fissionmodel=fissionmodel,
        fission_rng=fission_rng,
    )
    tree.root.daughter1, tree.root.daughter2 = fission_crypt(tree.root.fcpgs, fission_rng, fissionmodel)

    # Only tips need generated labels. Preserve all supplied labels, including '0'.
    used_names = {clade.name for clade in tree.find_clades() if clade.name is not None}
    n = 0
    for clade in tree.get_terminals():
        if clade.name is None:
            while str(n) in used_names:
                n += 1
            clade.name = f"{n}"
            used_names.add(clade.name)
            n += 1

    parent_dict = all_parents(tree)
    traversed_clades = list()

    for clade in tree.find_clades():
        if clade is not tree.root:
            # Find the parent clade
            parent_clade = parent_dict[clade]

            # Choose which daughter state this branch descends from
            state = (
                parent_clade.daughter1
                if parent_clade in traversed_clades
                else parent_clade.daughter2
            )

            # Evolve along the branch (potentially with internal fissions)
            clade.fcpgs = evolve_branch_with_fission(
                RateMatrix,
                state,
                clade.branch_length,
                rng,
                fission_rate=fission_rate,
                fissionmodel=fissionmodel,
                fission_rng=fission_rng,
            )
            clade.beta = convert_state_beta(clade.fcpgs, S, stateVar)
            clade.betaNoisy = add_noise(clade.beta, delta, eta, kappa, observation_rng)

            # Node fission at this clade to seed its children
            clade.daughter1, clade.daughter2 = fission_crypt(clade.fcpgs, fission_rng, fissionmodel)

            traversed_clades.append(parent_clade)

    return tree


def file_exists_callback(ctx, param, value):
    if value and not os.path.isfile(value):
        raise click.BadParameter(f"The provided tree file ({value}) does not exist")
    return value


def range_to_numeric_callback(ctx, param, value):
    """Parse ranges here; draw only after the master seed is initialized."""
    if value is not None:
        try:
            low, high = map(float, value.split(","))
        except (TypeError, ValueError) as error:
            raise click.BadParameter("The parameter should be formatted as 'min,max'") from error
        if not np.all(np.isfinite([low, high])) or not 0 <= low <= high:
            raise click.BadParameter("Random parameter ranges must be finite and satisfy 0 <= min <= max")
        value = (low, high)
    return value


def simulate_fcpgs(
    N,
    S,
    lam,
    mu,
    gamma,
    delta,
    eta,
    kappa,
    random_tree,
    tree_file,
    seed,
    samples,
    eff_pop_size,
    time,
    root_limits,
    directory,
    fissionmodel,
    fission_rate,
    output,
    no_tree,
    *,
    random_parameters=None,
    nu=None,
    zeta=None,
    origin_to_lca=0.0,
    generation_time=0.3,
    origin_to_mrca_bounds=None,
    max_tree_attempts=10000,
    r_library=None,
    rscript="Rscript",
):
    seed = get_random_seed() if seed is None else seed
    arguments = locals().copy()
    streams = random_streams(seed)

    # Resolve ranges in a fixed order, independently of CLI option order.
    random_parameters = random_parameters or {}
    parameters = dict(lam=lam, mu=mu, delta=delta, eta=eta, kappa=kappa)
    for name in parameters:
        bounds = random_parameters.get(name)
        if bounds is not None:
            parameters[name] = round(float(streams["parameters"].uniform(*bounds)), 5)
    lam, mu, delta, eta, kappa = (parameters[name] for name in ("lam", "mu", "delta", "eta", "kappa"))
    if random_parameters.get("metbias") is not None:
        metbias = round(float(streams["parameters"].uniform(*random_parameters["metbias"])), 5)
        gamma = round(mu * metbias, 5)
        arguments["metbias"] = metbias
    # Resolve defaults after drawing mu and applying the methylation bias to gamma.
    nu, zeta = resolve_hemi_rates(mu, gamma, nu, zeta)
    arguments.update(parameters, gamma=gamma, nu=nu, zeta=zeta)

    if fissionmodel not in ("simple", "double", "hyper", "bud"):
        raise ValueError("fissionmodel must be: 'simple', 'double', 'hyper' or 'bud'")
    if not np.isfinite(fission_rate) or fission_rate < 0:
        raise ValueError("fission_rate must be finite and nonnegative")

    if random_tree:
        if root_limits is not None:
            raise ValueError("root_limits used a uniform stem draw and has been retired. Use --origin_to_mrca_bounds min,max (or origin_to_mrca_bounds in Python) for allowed stem durations; the stem is no longer uniform")
        tree_seed = int(streams["tree"].integers(1, 2**31))
        arguments["tree_seed"] = tree_seed
        tree, coalescent_metadata = generate_random_tree(
            samples, eff_pop_size, time, tree_seed, generation_time=generation_time,
            origin_to_mrca_bounds=origin_to_mrca_bounds, max_attempts=max_tree_attempts,
            r_library=r_library, rscript=rscript, origin_to_lca=origin_to_lca,
        )
        arguments["coalescent"] = coalescent_metadata
        arguments["tree_time"] = coalescent_metadata["crown_height_years"]
        arguments["root_height"] = coalescent_metadata["stem_duration_years"]
    else:
        if not tree_file:
            raise ValueError("Provide a tree_file or activate --random_tree")
        tree = read_newick_tree(tree_file)

    validate_tree(tree, origin_to_lca)
    arguments["lca_to_mrca_years"] = tree.root.branch_length - origin_to_lca
    if not output:
        output = f"{S}_{lam}_{mu}_{gamma}_{kappa}_{samples}"
        if nu != mu or zeta != gamma:
            output += f"_nu{nu}_zeta{zeta}"
    arguments["output"] = output
    directory = f"{directory}/{output}"
    os.makedirs(directory, exist_ok=True)

    tree.ladderize()  # Flip branches so deeper clades are displayed at top
    tree.rooted = True

    if not no_tree:
        with PdfPages(f"{directory}/{output}Tree.pdf") as export_pdf:
            fig, ax = plt.subplots()
            Phylo.draw(tree, axes=ax, do_show=False)
            plt.tick_params(
                axis="y",  # changes apply to the x-axis
                which="both",  # both major and minor ticks are affected
                left=False,  # ticks along the bottom edge are off
                right=False,  # ticks along the top edge are off
                labelleft=False,
            )  # labels along the bottom edge are off
            plt.ylabel("")
            ax.spines["right"].set_visible(False)
            ax.spines["top"].set_visible(False)
            ax.spines["left"].set_visible(False)
            export_pdf.savefig()
            plt.close()

    tree = simulate_beta(
        tree,
        S,
        lam,
        mu,
        gamma,
        delta,
        eta,
        kappa,
        N,
        fissionmodel,
        fission_rate=fission_rate,
        rng=streams["methylation"],
        fission_rng=streams["fission"],
        observation_rng=streams["observation"],
        origin_to_lca=origin_to_lca,
        nu=nu,
        zeta=zeta,
        warn_on_founder_split=not random_tree,
    )

    # Save imported trees too, with their labels and explicit stem intact.
    Phylo.write(tree, f"{directory}/{output}.tree", "newick", format_branch_length="%.17g")

    df = pd.DataFrame({})

    for clade in tree.get_terminals():
        df[clade.name] = clade.betaNoisy

    df.to_csv(f"{directory}/{output}Beta.csv")

    with PdfPages(f"{directory}/{output}SimulatedClustermap.pdf") as export_pdf:
        sns.clustermap(df, cmap="vlag")
        export_pdf.savefig()
        plt.close()

    with PdfPages(f"{directory}/{output}BetaHist.pdf") as export_pdf:
        for col in df:
            fig, ax = plt.subplots()
            plt.hist(df[col], np.linspace(0, 1, 51), density=True, alpha=0.4)
            plt.xlabel("Fraction methylated")
            plt.ylabel("Probability density")
            sns.despine()
            plt.tight_layout()
            export_pdf.savefig()
            plt.close()

    with open(f"{directory}/{output}Parameters.json", "w") as fp:
        json.dump(arguments, fp, indent=1)


@click.command(cls=CustomCommand)
@click.option("--nSites", "-n", "N", default=1000, help="Number of fCpGs to simulate", type=int, cls=CustomOption, help_group="Model parameters")
@click.option("--nCells", "-S", "S", default=5, help="Number of stem cells to consider", type=int, cls=CustomOption, help_group="Model parameters")
@click.option("--lam", default=1.3, help="Fixed lambda parameter value", type=float, cls=CustomOption, help_group="Model parameters")
@click.option("--mu", default=0.03, help="Fixed mu parameter value", type=float, cls=CustomOption, help_group="Model parameters")
@click.option("--gamma", default=0.03, help="Fixed gamma parameter value", type=float, cls=CustomOption, help_group="Model parameters")
@click.option("--nu", type=float, help="Hemimethylated to fully methylated rate per year throughout the tree (defaults to mu).", cls=CustomOption, help_group="Model parameters")
@click.option("--zeta", type=float, help="Hemimethylated to unmethylated rate per year throughout the tree (defaults to gamma).", cls=CustomOption, help_group="Model parameters")
@click.option("--delta", default=0.05, help="Fixed delta parameter value", type=float, cls=CustomOption, help_group="Model parameters")
@click.option("--eta", default=0.93, help="Fixed eta parameter value", type=float, cls=CustomOption, help_group="Model parameters")
@click.option("--kappa", default=100, help="Fixed kappa parameter value", type=float, cls=CustomOption, help_group="Model parameters")
@click.option( "--fission_rate", default=0.0, help="Crypt fission rate per unit branch length", type=float, cls=CustomOption, help_group="Model parameters")
@click.option("--rlam", help="Randomly choose a fixed lambda parameter value (min,max)", type=str, callback=range_to_numeric_callback, cls=CustomOption, help_group="Random parameters")
@click.option("--rmu", help="Randomly choose a fixed mu parameter value (min,max)", type=str, callback=range_to_numeric_callback, cls=CustomOption, help_group="Random parameters")
@click.option("--metbias", help="Randomly choose a mu/gamma ratio (min,max)", type=str, callback=range_to_numeric_callback, cls=CustomOption, help_group="Random parameters")
@click.option("--rdelta", help="Randomly choose a fixed delta parameter value (min,max)", type=str, callback=range_to_numeric_callback, cls=CustomOption, help_group="Random parameters")
@click.option("--reta", help="Randomly choose a fixed eta parameter value (min,max)", type=str, callback=range_to_numeric_callback, cls=CustomOption, help_group="Random parameters")
@click.option("--rkappa", help="Randomly choose a fixed kappa parameter value (min,max)", type=str, callback=range_to_numeric_callback, cls=CustomOption, help_group="Random parameters")
@click.option("--random_tree", default=False, help="Use a random tree", is_flag=True, cls=CustomOption, help_group="Phylogenetic tree")
@click.option("--tree_file", help="Tree file in Newick format to use", type=str, callback=file_exists_callback, cls=CustomOption, help_group="Phylogenetic tree")
@click.option("--samples", default=10, help="Number of samples (leaves) in the simulated tree", type=int, cls=CustomOption, help_group="Phylogenetic tree")
@click.option("--eff_pop_size", default=10_000, help="Haploid effective crypt population size Ne", type=float, cls=CustomOption, help_group="Phylogenetic tree")
@click.option("--generation_time", default=0.3, help="Fixed years per effective crypt generation; pairwise time scale = Ne * generation_time", type=float, cls=CustomOption, help_group="Phylogenetic tree")
@click.option("--time", default=30, help="Total origin-to-tip age H in years, including the stem", type=float, cls=CustomOption, help_group="Phylogenetic tree")
@click.option("--origin_to_lca", default=0.0, help="Years of single-cell evolution at the start of the root branch, before crypt expansion and fission.", type=float, cls=CustomOption, help_group="Phylogenetic tree")
@click.option("--origin_to_mrca_bounds", default=None, help="Minimum and maximum years from the origin to the sampled crypts' MRCA, including the origin-to-LCA phase. Enter min,max with 0 <= min < max <= time.", type=str, cls=CustomOption, help_group="Phylogenetic tree")
@click.option("--root_limits", default=None, help="Retired uniform-stem option; use --origin_to_mrca_bounds with the new bounds interpretation", type=str, cls=CustomOption, help_group="Phylogenetic tree")
@click.option("--max_tree_attempts", default=10000, help="Maximum direct upper-bounded draws for stem interval filtering", type=click.IntRange(min=1), cls=CustomOption, help_group="Phylogenetic tree")
@click.option("--r_library", default=None, help="Library containing the pinned, patched BoundedCoalescent package", type=click.Path(exists=True), cls=CustomOption, help_group="Phylogenetic tree")
@click.option("--rscript", default="Rscript", help="Rscript executable for the bounded coalescent backend", type=str, cls=CustomOption, help_group="Phylogenetic tree")
@click.option("--seed", help="Set a seed. A random seed will be set if none provided", type=click.IntRange(min=0), cls=CustomOption, help_group="Other")
@click.option("--directory", default=".", help="Alternative root directory for the output", type=click.Path(exists=True), cls=CustomOption, help_group="Other")
@click.option("--fissionmodel", default="simple", help="Fission model used when a branch divides (simple, double, hyper, bud)", type=str, cls=CustomOption, help_group="Other")
@click.option("--output", required=False, help="Prefix that output files will carry", type=str, cls=CustomOption, help_group="Other")
@click.option("--no_tree", default=False, help="Whether to avoid plotting the phylogenetic tree", is_flag=True, cls=CustomOption, help_group="Other")
def main(N, S, lam, mu, gamma, delta, eta, kappa, rlam, rmu, metbias, rdelta, reta, rkappa, random_tree, tree_file, seed, samples, eff_pop_size, time, root_limits, directory, fissionmodel, fission_rate, output, no_tree, generation_time, origin_to_mrca_bounds, max_tree_attempts, r_library, rscript, origin_to_lca, nu, zeta):
    random_parameters = dict(lam=rlam, mu=rmu, metbias=metbias, delta=rdelta, eta=reta, kappa=rkappa)
    try:
        simulate_fcpgs(N, S, lam, mu, gamma, delta, eta, kappa, random_tree,
                       tree_file, seed, samples, eff_pop_size, time, root_limits,
                       directory, fissionmodel, fission_rate, output, no_tree,
                       random_parameters=random_parameters, generation_time=generation_time,
                       origin_to_mrca_bounds=origin_to_mrca_bounds, max_tree_attempts=max_tree_attempts,
                       r_library=r_library, rscript=rscript, origin_to_lca=origin_to_lca,
                       nu=nu, zeta=zeta)
    except ValueError as error:
        raise click.ClickException(str(error)) from error


if __name__ == "__main__":
    main()
