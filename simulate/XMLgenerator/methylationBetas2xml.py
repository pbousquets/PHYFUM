import click
from createXML import createXML
from readInputMethylation import readMethylation
from collections import OrderedDict
from math import ceil, floor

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


@click.command(cls=CustomCommand)
@click.option("--log-frequencies", cls=CustomOption, is_flag=True, help="Log equilibrium probabilities of niche states as pi.k<K>.m<M> in the main log.", help_group="Substitution model")
@click.option("--noLCA", "no_lca", cls=CustomOption, is_flag=True, help="Use equilibrium frequencies at the MRCA without an origin branch.", help_group="Substitution model")
@click.option("--age", cls=CustomOption, help="Sample age in years. Required unless --noLCA is used.", type=float, help_group="Inputs")
@click.option("--input", cls=CustomOption, required=True, help="Methylation array beta values in CSV format", type=str, help_group="Inputs")
@click.option("--stemCells", "stemCells", cls=CustomOption, default=3, help="Initial value for the stemCells parameter", type=int, help_group="Init")
@click.option("--delta", cls=CustomOption, default=0.2, help="Initial value for the delta parameter", type=float, help_group="Init")
@click.option("--eta", cls=CustomOption, default=0.7, help="Initial value for the eta parameter", type=float, help_group="Init")
@click.option("--kappa", cls=CustomOption, default=50, help="Initial value for the kappa parameter", type=float, help_group="Init")
@click.option("--mu", cls=CustomOption, default=0.1, help="Initial value for the mu parameter", type=float, help_group="Init")
@click.option("--gamma", cls=CustomOption, default=0.1, help="Initial value for the gamma parameter", type=float, help_group="Init")
@click.option("--lambda", "Lambda", cls=CustomOption, default=1, help="Initial value for the lambda parameter", type=float, help_group="Init")
@click.option("--popSize", "popSize", cls=CustomOption, default=1, help="Initial value for constant population size", type=float, help_group="Init")
@click.option("--four-rates", cls=CustomOption, is_flag=True, help="Estimate four independent methylation/demethylation rates (mu, nu, gamma, zeta), plus lambda. Default: nu=mu and zeta=gamma remain tied.", help_group="Substitution model")
@click.option("--nu", cls=CustomOption, default=None, type=click.FloatRange(min=0), help="Initial nu value for --four-rates; defaults to the initial mu value.", help_group="Substitution model")
@click.option("--zeta", cls=CustomOption, default=None, type=click.FloatRange(min=0), help="Initial zeta value for --four-rates; defaults to the initial gamma value.", help_group="Substitution model")
@click.option("--popSize", "popSize", cls=CustomOption, default=1, help="Initial value for a constant population size", type=float, help_group="Priors")
@click.option("--mrca-sampling", cls=CustomOption, is_flag=True, default=False, help="Add a reflected MRCA-height proposal bounded by the fixed LCA.", help_group="Tree operators")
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
    no_lca: bool = False,
    log_frequencies: bool = False,
) -> None:
    if age is None and not no_lca:
        raise click.UsageError("--age is required unless --noLCA is used.")
    if no_lca and mrca_sampling:
        raise click.UsageError("--mrca-sampling requires a fixed LCA and cannot be used with --noLCA.")
    if not four_rates and (nu is not None or zeta is not None):
        raise click.UsageError("--nu and --zeta require --four-rates.")
    myobj = readMethylation(input, precision, stripRownames)
    myobj.parseSamples()

    if mle_ps or mle_ss or hme:
        mle = True

    if mle:
        mle_iterations = ceil(iterations // mle_steps) if mle_iterations is None else mle_iterations
        mle_sampling = floor(mle_iterations // 1000) if mle_sampling is None else mle_sampling

    XMLfile = createXML(age=age, stemCells=stemCells, delta=delta, eta=eta, kappa=kappa,
                        mu=mu, gamma=gamma, Lambda=Lambda, popSize=popSize,
                        four_rates=four_rates, nu=nu, zeta=zeta, mrca_sampling=mrca_sampling, no_lca=no_lca,
                        log_frequencies=log_frequencies)
    XMLfile.addSamples(myobj)
    XMLfile.buildDoc(output, iterations=iterations, sampling=sampling, screenSampling=screenSampling,
                     mle=mle, mle_steps=mle_steps, mle_ss=mle_ss, mle_ps=mle_ps, hme=hme,
                     mle_iterations=mle_iterations, mle_sampling=mle_sampling)
    XMLfile.printDocument(output)


if __name__ == "__main__":
    main()
