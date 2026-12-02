"""
This function will run the simulator for all the combinations we considered for the parameters.

Calls the simulation function directly; Click remains available for CLI runs.
"""

from flipflopphylogenysimulate import simulate_fcpgs
from os import path
import itertools
import tqdm

N = 2000
delta = 0.05
eta = 0.93

eff_pop_size = 5
time = 35
# Allowed stem interval under bounded sampling; the stem is not uniform.
origin_to_mrca_bounds = "5,30"
seed = None
random_tree = False
no_tree = True
directory = "simulation_datasets/"

cells = [3, 10, 20]
Lambdas = [0.1, 1.0, 10.0]
mus = [0.001, 0.01, 0.1]
gammas = [0.001, 0.01, 0.1]
kappas = [20, 50, 100]
samples = [4, 9]


runs = list(itertools.product(*[cells, Lambdas, mus, gammas, kappas, samples]))
for S, lam, mu, gamma, kappa, sample in tqdm.tqdm(runs):
    output = f"sim_{S}_{lam}_{mu}_{gamma}_{kappa}_{sample}"

    if path.exists(f"{directory}/{output}"):
        continue

    tree_file = f"{directory}/test_{sample}samples/test_{sample}samples.tree"
    simulate_fcpgs(
        N=N, S=S, lam=lam, mu=mu, gamma=gamma, delta=delta, eta=eta,
        kappa=kappa, random_tree=random_tree, tree_file=tree_file,
        seed=seed, samples=sample, eff_pop_size=eff_pop_size,
        time=time, root_limits=None, origin_to_mrca_bounds=origin_to_mrca_bounds, generation_time=0.3,
        directory=directory,
        fissionmodel="simple", fission_rate=0.0, output=output, no_tree=no_tree,
    )


