import csv
from collections import OrderedDict
from itertools import chain
from math import ceil, floor, isfinite

import click
from createXML import createXML
from readInputMethylation import readMethylation

"""
This script is intended to be used for the FlipFlop model. It can create the XML file needed to run the model in BEAST.
It only needs the beta values of the fCpGs in a data frame in comma-separated format. Rows represent each fCpG, columns
represent each sample
"""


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


def read_sample_ages(age_file, sample_names):
    """Read ages in years for the samples in the beta dataset."""
    beta_names = set(sample_names)
    ages = {}
    rows = csv.reader(age_file, strict=True)
    try:
        first_row = next((row for row in rows if row), [])
        if "SampleName" in first_row or "Age" in first_row:
            if any(first_row.count(name) != 1 for name in ("SampleName", "Age")):
                raise ValueError("The CSV header must have exactly one SampleName column and one Age column.")
            name_column, age_column = first_row.index("SampleName"), first_row.index("Age")
            records = rows
        else:
            # For a headerless file, the first two columns are sample name and age.
            name_column, age_column = 0, 1
            records = chain((first_row,), rows)
        for row in records:
            if not row:
                continue
            if len(row) <= name_column or not row[name_column].strip():
                raise ValueError(f"Line {rows.line_num} must contain a sample name.")
            name = row[name_column]
            if name not in beta_names:
                continue
            if name in ages:
                raise ValueError(f"Duplicate sample name {name!r} on line {rows.line_num}.")
            raw_age = row[age_column] if age_column < len(row) else ""
            try:
                age = float(raw_age)
            except ValueError:
                age = float("nan")
            if not isfinite(age) or age <= 0:
                raise ValueError(f"Age for {name!r} on line {rows.line_num} must be a finite positive number of years.")
            ages[name] = age
        missing = sorted(beta_names - ages.keys())
        if missing:
            raise ValueError("Missing ages for beta samples " + ", ".join(map(repr, missing)) + ".")
    except (csv.Error, ValueError) as error:
        raise click.BadParameter(str(error), param_hint="--ages-file") from error
    return ages


@click.command(cls=CustomCommand)
@click.option("--age", cls=CustomOption, help="Shared sample age in years. Use either --age or --ages-file.", type=float, help_group="Inputs")
@click.option("--ages-file", cls=CustomOption, help="Per-sample ages in years as a CSV. Use SampleName and Age headers, or sample name and age as the first two columns without a header.", type=click.File(encoding="utf-8-sig"), help_group="Inputs")
@click.option("--input", cls=CustomOption, required=True, help="Methylation array beta values in CSV format", type=str, help_group="Inputs")
@click.option("--stemCells", "stemCells", cls=CustomOption, default=3, help="Prior for the stemCells parameter", type=int, help_group="Priors")
@click.option("--delta", cls=CustomOption, default=0.2, help="Prior for the delta parameter", type=float, help_group="Priors")
@click.option("--eta", cls=CustomOption, default=0.7, help="Prior for the eta parameter", type=float, help_group="Priors")
@click.option("--kappa", cls=CustomOption, default=50, help="Prior for the kappa parameter", type=float, help_group="Priors")
@click.option("--mu", cls=CustomOption, default=0.1, help="Prior for the mu parameter", type=float, help_group="Priors")
@click.option("--gamma", cls=CustomOption, default=0.1, help="Prior for the gamma parameter", type=float, help_group="Priors")
@click.option("--lambda", "Lambda", cls=CustomOption, default=1, help="Prior for the lambda parameter", type=float, help_group="Priors")
@click.option("--four-rates", cls=CustomOption, is_flag=True, help="Estimate four independent methylation/demethylation rates (mu, nu, gamma, zeta), plus lambda. Default: nu=mu and zeta=gamma remain tied.", help_group="Substitution model")
@click.option("--nu", cls=CustomOption, default=None, type=click.FloatRange(min=0), help="Initial nu value for --four-rates; defaults to the initial mu value.", help_group="Substitution model")
@click.option("--zeta", cls=CustomOption, default=None, type=click.FloatRange(min=0), help="Initial zeta value for --four-rates; defaults to the initial gamma value.", help_group="Substitution model")
@click.option("--popSize", "popSize", cls=CustomOption, default=1, help="Prior for constant population size", type=float, help_group="Priors")
@click.option("--mrca-sampling", cls=CustomOption, is_flag=True, default=False, help="Add a reflected MRCA-height proposal bounded by the fixed LCA.", help_group="Tree operators")
@click.option("--neoplasm", cls=CustomOption, is_flag=True, help="Use single-founder evolution and sample the LCA through shared neoplasm timing.", help_group="Neoplasm model")
@click.option("--lca-fraction", cls=CustomOption, default=None, type=click.FloatRange(0, 1), help="Initial q=(LCA-MRCA)/(origin-MRCA); defaults to 0.5. Requires --neoplasm.", help_group="Neoplasm model")
@click.option("--prior-coordinate", cls=CustomOption, default=None, type=click.Choice(["height", "branch", "fraction"]), help="Coordinate for the broad uniform LCA prior: height (default), branch or fraction. Determines the timing Jacobian. Requires --neoplasm.", help_group="Neoplasm model")
@click.option("--origin-frequencies", cls=CustomOption, default=None, nargs=3, type=float, help="Origin probabilities U H M, summing to one; defaults to 0.5 0 0.5. Requires --neoplasm.", help_group="Neoplasm model")
@click.option("--mle", cls=CustomOption, default=False, help="Whether MLE estimation is used", is_flag=True, help_group="MLE estimation module")
@click.option("--mle-steps", "mle_steps", cls=CustomOption, default=100, help="Number of power posteriors to use for MLE", type=click.INT, help_group="MLE estimation module")
@click.option(
    "--mle-iterations", "mle_iterations", cls=CustomOption, help="Number of MCMC iterations to run in each step. Defaults to MCMC --iterations / --mle-steps.", type=click.INT, help_group="MLE estimation module"
)
@click.option("--mle-sampling", "mle_sampling", cls=CustomOption, help="Sampling period for the power-posterior MCMC samplers. Defaults to --iterations / 1000", type=click.INT, help_group="MLE estimation module")
@click.option("--mle-ps", "mle_ps", cls=CustomOption, default=False, help="Activates/deactivates the analysis of the MLE samples to estimate the MLE using Path Sampling", is_flag=True, help_group="MLE estimation module")
@click.option(
    "--mle-ss", "mle_ss", cls=CustomOption, default=False, help="Activates/deactivates the analysis of the MLE samples to estimate the MLE using Stepping Stone", is_flag=True, help_group="MLE estimation module"
)
@click.option("--hme", cls=CustomOption, default=False, help="Activates/deactivates the estimation of the MLE using the Harmonic Mean Estimate", is_flag=True, help_group="MLE estimation module")
@click.option("--iterations", cls=CustomOption, default=750_000, help="Number of MCMC iterations (chain length)", type=int, help_group="Extra parameters")
@click.option("--precision", cls=CustomOption, default=3, help="Number of significant digits to consider when rounding the values", type=int, help_group="Extra parameters")
@click.option("--sampling", cls=CustomOption, default=75, help="Frequency of sampling in the log file", type=int, help_group="Extra parameters")
@click.option("--screenSampling", "screenSampling", cls=CustomOption, default=75, help="Frequency of sampling to print in the screen", type=int, help_group="Extra parameters")
@click.option("--stripRownames", "stripRownames", cls=CustomOption, default=False, help="Whether the input contains row names or not (they need to be removed)", is_flag=True, help_group="Extra parameters")
@click.option("--output", cls=CustomOption, default="test", help="Output prefix for the analysis files (XML, trees, logs...)", type=str, help_group="Extra parameters")

# DM we need to add the following options
# --mle Activates/deactivates sampling for Marginal Likelihood Estimation using Path Sampling and/or Stepping Stone. Binary. Default=False
# --mle.steps Number of power posteriors to use for MLE. Integer. Default = 100. Feel free to use another separator between mle and steps if it makes it more "Pythonic"
# --mle.iterations Number of MCMC iterations to run in each step. Integer. Default = --iterations / --mle.steps (ceiling if necessary)
# --mle.sampling Sampling period for the power-posterior MCMC samplers. Integer. Default = mle.iterations / 1000 (flooring if necessary)
# --mle.ps Activates/deactivates the analysis of the MLE samples to estimate the MLE using Path Sampling. Binary. Default=False. If set true, sets --mle true automatically (or not allowed if --mle is not true)
# --mle.ss Activates/deactivates the analysis of the MLE samples to estimate the MLE using Stepping Stone. Binary. Default=False. If set true, sets --mle true automatically (or not allowed if --mle is not true)
# --hme Activates/deactivates the estimation of the MLE using the Harmonic Mean Estimate (BAD). Binary. Default=False. IT DOES NOT REQUIRE OR ACTIVATE --mle


def main(
    input: str,
    age: float,
    stemCells: int,
    delta: float,
    eta: float,
    kappa: float,
    mu: float,
    gamma: float,
    Lambda: float,
    mle_iterations: int,
    mle_sampling: int,
    popSize: float = 1,
    iterations: int = 20_000,
    precision: int = 3,
    sampling: int = 200,
    screenSampling: int = 200,
    output: str = "test",
    stripRownames: bool = True,
    mle: bool = False,
    mle_steps: int = 100,
    mle_ps: bool = False,
    mle_ss: bool = False,
    hme: bool = False,
    four_rates: bool = False,
    nu: float = None,
    zeta: float = None,
    mrca_sampling: bool = False,
    neoplasm: bool = False,
    lca_fraction: float = None,
    prior_coordinate: str = None,
    origin_frequencies=None,
    ages_file=None,
) -> None:
    if (age is None) == (ages_file is None):
        raise click.UsageError("Specify exactly one of --age and --ages-file.")
    if not four_rates and (nu is not None or zeta is not None):
        raise click.UsageError("--nu and --zeta require --four-rates.")
    try:
        myobj = readMethylation(input, precision, stripRownames, require_sample_names=ages_file is not None)
    except ValueError as error:
        raise click.BadParameter(str(error), param_hint="--input") from error
    sample_ages = read_sample_ages(ages_file, myobj.sample_names) if ages_file is not None else None
    # Validate model options before creating output files.
    try:
        XMLfile = createXML(age=age, stemCells=stemCells, delta=delta, eta=eta, kappa=kappa,
                            mu=mu, gamma=gamma, Lambda=Lambda, popSize=popSize,
                            four_rates=four_rates, nu=nu, zeta=zeta, mrca_sampling=mrca_sampling,
                            neoplasm=neoplasm, lca_fraction=lca_fraction,
                            prior_coordinate=prior_coordinate, origin_frequencies=origin_frequencies,
                            sample_ages=sample_ages)
    except ValueError as error:
        raise click.UsageError(str(error))
    myobj.parseSamples()

    if mle_ps or mle_ss or hme:
        mle = True

    if mle:
        mle_iterations = ceil(iterations // mle_steps) if mle_iterations is None else mle_iterations
        mle_sampling = floor(mle_iterations // 1000) if mle_sampling is None else mle_sampling

    XMLfile.addSamples(myobj)
    XMLfile.buildDoc(output, iterations=iterations, sampling=sampling, screenSampling=screenSampling, mle=mle, mle_ss=mle_ss, mle_ps=mle_ps, hme=hme, mle_iterations=mle_iterations, mle_sampling=mle_sampling)
    XMLfile.printDocument(output)


if __name__ == "__main__":
    main()
