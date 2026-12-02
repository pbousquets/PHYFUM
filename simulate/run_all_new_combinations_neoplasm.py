"""Run the original rate grid with bounded neoplasm timing and two niche sizes."""

import json
from itertools import product
from pathlib import Path

import numpy as np
from tqdm import tqdm

from flipflopphylogenysimulate import simulate_fcpgs


def main():
    directory = Path("neoplasm_simulations")
    origin_age = 70
    founder_lengths = (5, 20)
    niche_sizes = (3, 6)
    lambdas = (0.5, 0.75, 1.0, 1.25, 1.5)

    # Keep the same pairing of methylation and demethylation rates as the original batch.
    rate_multipliers = zip(1 / np.linspace(10, 500, 10), 1 / np.linspace(8, 450, 10))
    rate_combinations = [
        (lam, float(round(lam * mu_multiplier, 5)), float(round(lam * gamma_multiplier, 5)))
        for mu_multiplier, gamma_multiplier in rate_multipliers
        for lam in lambdas
    ]

    conditions = product(rate_combinations, niche_sizes, founder_lengths)
    total = len(rate_combinations) * len(niche_sizes) * len(founder_lengths)
    for (lam, mu, gamma), niche_size, founder_length in tqdm(conditions, total=total):
        stem_bounds = (founder_length + 5, origin_age - 5)
        output = f"sim_S{niche_size}_lam{lam}_mu{mu}_gamma{gamma}_A{founder_length}"
        parameters_file = directory / output / f"{output}Parameters.json"

        # The simulator writes the parameters last, so unfinished runs can be retried.
        try:
            with parameters_file.open() as parameters:
                json.load(parameters)
        except (FileNotFoundError, json.JSONDecodeError):
            pass
        else:
            continue

        simulate_fcpgs(
            N=2000, S=niche_size, lam=lam, mu=mu, gamma=gamma, delta=0.04, eta=0.92,
            kappa=100, random_tree=True, tree_file=None, seed=None, samples=5,
            eff_pop_size=100, time=origin_age, root_limits=None, origin_to_lca=founder_length,
            origin_to_mrca_bounds=stem_bounds, directory=str(directory), fissionmodel="simple",
            fission_rate=0.0, output=output, no_tree=False,
        )


if __name__ == "__main__":
    main()
