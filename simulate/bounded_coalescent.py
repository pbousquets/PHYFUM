"""Seeded bridge to the validated, numerically patched BoundedCoalescent R package.

All dates are in years. Ne is haploid and g is years per generation, so the
package's pairwise time scale is c = Ne*g. Only upper-bounded coalescent draws
are proposed; a lower MRCA-height cutoff is enforced with finite rejection.
"""

import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np


REVISION = "ce23385190a730874d57d5435d49306b9d914f63"
NUMERICAL_PATCH = "positive-uniformization-v1"
ASSETS = Path(__file__).resolve().parent / "bounded_coalescent"
DEFAULT_R_LIBRARY = Path(sys.prefix) / "lib" / "phyfum-r-library"


def validate_constraints(samples, effective_size, generation_time, total_age, origin_to_mrca_bounds=None,
                         *, origin_to_lca=0.0):
    """Translate fixed origin age and optional stem bounds into a crown interval."""
    if isinstance(samples, bool) or not isinstance(samples, (int, np.integer)) or samples < 2:
        raise ValueError("samples must be an integer of at least two")
    for name, value in (("eff_pop_size", effective_size), ("generation_time", generation_time), ("time", total_age)):
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive")
    scale = effective_size * generation_time
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("The pairwise time scale eff_pop_size * generation_time must be finite and positive")
    if origin_to_mrca_bounds is None:
        lower, upper = 0.0, float(total_age)
    else:
        try:
            values = origin_to_mrca_bounds.split(",") if isinstance(origin_to_mrca_bounds, str) else origin_to_mrca_bounds
            lower, upper = map(float, values)
        except (TypeError, ValueError) as error:
            raise ValueError("origin_to_mrca_bounds must contain two numbers: 'min,max'") from error
        if not np.all(np.isfinite([lower, upper])):
            raise ValueError("origin_to_mrca_bounds must be finite")
        if lower == upper:
            raise ValueError("Exact stem lengths (equal origin_to_mrca_bounds) are unsupported; provide a nonzero interval")
        if not 0 <= lower < upper <= total_age:
            raise ValueError("origin_to_mrca_bounds must satisfy 0 <= min < max <= time")
    if not 0 <= origin_to_lca < upper:
        raise ValueError("origin_to_lca must be finite, nonnegative and below the maximum stem "
                         "duration to leave a positive crown sampling interval")
    # The entire founder phase must fit before the crypts' MRCA.
    lower = max(lower, origin_to_lca)
    return {
        "samples": int(samples), "effective_population_size": float(effective_size),
        "generation_duration_years": float(generation_time), "pairwise_time_scale_years": float(scale),
        "population_convention": "haploid", "time_units": "years",
        "requested_total_age_years": float(total_age), "origin_to_mrca_bounds_years": [lower, upper],
        "crown_bounds_years": [float(total_age - upper), float(total_age - lower)],
    }


def run_backend(request, r_library=None, rscript="Rscript", timeout=120):
    """Run one seeded R process without sharing any methylation RNG state."""
    executable = shutil.which(rscript)
    if executable is None:
        raise ValueError("Rscript was not found; install R and run python simulate/install_bounded_coalescent.py")
    payload = dict(request, library=str(Path(r_library or DEFAULT_R_LIBRARY).resolve()),
                   revision=REVISION, numerical_patch=NUMERICAL_PATCH)
    try:
        result = subprocess.run(
            [executable, "--vanilla", str(ASSETS / "driver.R"), payload["library"]], input=json.dumps(payload),
            capture_output=True, text=True, check=False, timeout=timeout,
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        raise ValueError(f"BoundedCoalescent backend could not finish: {error}") from error
    if result.returncode:
        raise ValueError(f"BoundedCoalescent backend failed: {result.stderr.strip()}")
    try:
        return json.loads(result.stdout)
    except json.JSONDecodeError as error:
        raise ValueError("BoundedCoalescent returned invalid JSON") from error


def sample_tree(samples, effective_size, generation_time, total_age, origin_to_mrca_bounds, seed,
                max_attempts=10000, r_library=None, rscript="Rscript", *, origin_to_lca=0.0):
    """Return a Newick tree and diagnostics without rescaling its crown branches."""
    contract = validate_constraints(samples, effective_size, generation_time, total_age, origin_to_mrca_bounds,
                                    origin_to_lca=origin_to_lca)
    if isinstance(max_attempts, bool) or not isinstance(max_attempts, (int, np.integer)) or max_attempts <= 0:
        raise ValueError("max_tree_attempts must be a positive integer")
    request = dict(contract, mode="sample", seed=int(seed), count=1, max_attempts=int(max_attempts))
    response = run_backend(request, r_library, rscript)
    draw = response.pop("draws")[0]
    diagnostics = dict(contract, **response, **{key: value for key, value in draw.items() if key != "newick"})
    return draw["newick"], diagnostics
