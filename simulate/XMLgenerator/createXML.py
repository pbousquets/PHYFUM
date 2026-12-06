import re
import math
from typing import List

from yattag import Doc
from yattag import indent

from readInputMethylation import readMethylation


class createXML:
    """
    This class builds the actual XML file
    """

    def __init__(self, age: float, stemCells: int = 3, delta: float = 0.2,
                 eta: float = 0.7, kappa: float = 50, mu: float = 0.1,
                 gamma: float = 0.1, Lambda: float = 1, popSize=1, normalize=False,
                 four_rates: bool = False, nu: float = None, zeta: float = None,
                 mrca_sampling: bool = False, neoplasm: bool = False,
                 lca_fraction: float = None, prior_coordinate: str = None,
                 origin_frequencies=None, sample_ages=None) -> None:
        if not four_rates and (nu is not None or zeta is not None):
            raise ValueError("nu and zeta require four_rates=True")
        if not neoplasm and any(value is not None for value in
                                (lca_fraction, prior_coordinate, origin_frequencies)):
            raise ValueError("lca_fraction, prior_coordinate and origin_frequencies require neoplasm=True")
        if neoplasm and mrca_sampling:
            raise ValueError("neoplasm and mrca_sampling cannot be combined: the reflected MRCA move requires a fixed LCA")
        self.neoplasm = neoplasm
        self.lcaFraction = 0.5 if lca_fraction is None else lca_fraction
        self.priorCoordinate = "height" if prior_coordinate is None else prior_coordinate
        self.originFrequencies = tuple((0.5, 0, 0.5) if origin_frequencies is None else origin_frequencies)
        self.sampleAges = sample_ages
        self.startingRootHeight = None
        if sample_ages is not None:
            age = max(sample_ages.values())
            youngest_age = min(sample_ages.values())
            # Heights are measured back from the most recent sample (the maximum age).
            # Start halfway between the oldest tip height and the origin.
            oldest_tip_height = age - youngest_age
            self.startingRootHeight = age - youngest_age * 0.5
            if not oldest_tip_height < self.startingRootHeight < age:
                raise ValueError("Sample ages must leave room for a starting root height between the oldest tip and the origin.")
        if neoplasm:
            if not math.isfinite(age) or age <= 0 or age * 0.5 == 0:
                raise ValueError("Neoplasm age must be finite and positive with a representable starting root height")
            if self.startingRootHeight is None:
                self.startingRootHeight = age * 0.5
            if not math.isfinite(self.lcaFraction) or not 0 <= self.lcaFraction <= 1:
                raise ValueError("lca_fraction must be finite and between 0 and 1")
            if self.priorCoordinate not in ("height", "branch", "fraction"):
                raise ValueError("prior_coordinate must be height, branch or fraction")
            if (len(self.originFrequencies) != 3
                    or any(not math.isfinite(v) or v < 0 for v in self.originFrequencies)
                    or not math.isclose(sum(self.originFrequencies), 1.0, abs_tol=1e-8)):
                raise ValueError("origin_frequencies must contain three finite nonnegative values summing to one")
        self.age = age
        self.mrcaSampling = mrca_sampling
        self.lcaBranch = 1 if age > 1 else age * 0.1
        self.stemCells = stemCells
        self.delta = delta
        self.eta = eta
        self.kappa = kappa
        self.mu = mu
        self.gamma = gamma
        # Start the new rates at their original equivalents, but emit independent parameters.
        # An empty mapping preserves the original XML and its parser-level rate ties.
        self.extraRates = {}
        if four_rates:
            self.extraRates = {"nu": mu if nu is None else nu,
                               "zeta": gamma if zeta is None else zeta}
        self.Lambda = Lambda
        self.popSize = popSize
        self.normalize = "true" if normalize else "false"
        self.doc, self.tag, self.text, self.line = Doc().ttl()
        self.doc.asis('<?xml version="1.0" standalone="yes"?>')

    def addSamples(self, readMet: readMethylation):
        self.sequences: List[str] = readMet.samples
        self.names: List[str] = readMet.sample_names

    def buildDoc(
        self,
        output: str,
        iterations: int = 750000,
        sampling: int = 75,
        screenSampling: int = 75,
        mle: bool = False,
        mle_ss: bool = False,
        mle_ps: bool = False,
        hme: bool = False,
        mle_steps: int = 100,
        mle_iterations: int = None,
        mle_sampling: int = None,
    ) -> None:
        with self.tag("beast"):

            self.newSection("The list of taxa to be analysed (can also include dates/ages).")
            with self.tag("taxa"):
                self.doc.attr(id="taxa")
                for name in self.names:
                    with self.tag("taxon", id=f"{name}"):
                        age = self.age if self.sampleAges is None else self.sampleAges[name]
                        self.doc.stag("date", value=f"{age}", direction="forwards", units="years")

            self.newSection("The list of sequences to be analysed")
            with self.tag("afalignment", id="alignment"):
                for i, name in enumerate(self.names):
                    with self.tag("afsequence"):
                        self.doc.stag("taxon", idref=f"{name}")
                        self.text(self.sequences[i])
                with self.tag("stemCells"):
                    self.doc.stag("parameter", id="alignment.stemCells", value=self.stemCells)

            self.newSection("Initialize the error model")
            with self.tag("AFsequenceErrorModel", id="errorModel"):
                with self.tag("stemCells"):
                    self.doc.stag("parameter", idref="alignment.stemCells")
                with self.tag("deltaOffset"):
                    self.doc.stag("parameter", id="errorModel.deltaOffset", value=self.delta, lower="0.0", upper="1.0")
                with self.tag("etaOffset"):
                    self.doc.stag("parameter", id="errorModel.etaOffset", value=self.eta, lower="0.0", upper="1.0")
                with self.tag("kappaScale"):
                    self.doc.stag("parameter", id="errorModel.kappaScale", value=self.kappa, lower="0.0")

            self.newSection("A prior assumption that the population size has remained constant")
            self.newSection("throughout the time spanned by the genealogy", addNewline=False)
            with self.tag("constantSize", id="constant", units="years"):
                with self.tag("populationSize"):
                    self.doc.stag("parameter", id="constant.popSize", value=f"{self.popSize}", lower="0.0")

            self.newSection("Generate a random starting tree under the coalescent process")
            starting_attributes = {"height": str(self.startingRootHeight)} if self.startingRootHeight is not None else {}
            with self.tag("coalescentSimulator", id="startingTree", **starting_attributes):
                self.doc.stag("taxa", idref="taxa")
                self.doc.stag("constantSize", idref="constant")

            self.newSection("Generate a tree model")
            with self.tag("treeModel", id="treeModel"):
                self.doc.stag("coalescentSimulator", idref="startingTree")
                with self.tag("rootHeight"):
                    self.doc.stag("parameter", id="treeModel.rootHeight")
                with self.tag("nodeHeights", internalNodes="true"):
                    self.doc.stag("parameter", id="treeModel.internalNodeHeights")
                with self.tag("nodeHeights", internalNodes="true", rootNode="true"):
                    self.doc.stag("parameter", id="treeModel.allInternalNodeHeights")

            self.newSection("Generate a coalescent likelihood")
            with self.tag("coalescentLikelihood", id="coalescent"):
                with self.tag("model"):
                    self.doc.stag("constantSize", idref="constant")
                with self.tag("populationTree"):
                    self.doc.stag("treeModel", idref="treeModel")

            self.newSection("The strict clock (uniform rates across branches)")
            with self.tag("strictClockCenancestorBranchRates", id="branchRates"):
                with self.tag("rate"):
                    self.doc.stag("parameter", id="clock.rate", value="1")

            self.newSection("The substitution model")
            with self.tag("flipflopModel", id="flipflopSubstitutionModel", normalize=self.normalize):
                self.doc.stag("afalignment", idref="alignment")
                with self.tag("stemCells"):
                    self.doc.stag("parameter", idref="alignment.stemCells")
                with self.tag("mu"):
                    self.doc.stag("parameter", id="flipflop.mu", value=self.mu, lower="0.0")
                with self.tag("gamma"):
                    self.doc.stag("parameter", id="flipflop.gamma", value=self.gamma, lower="0.0")
                with self.tag("lambda"):
                    self.doc.stag("parameter", id="flipflop.lambda", value=self.Lambda, lower="0.0")
                for rate, value in self.extraRates.items():
                    with self.tag(rate):
                        self.doc.stag("parameter", id=f"flipflop.{rate}", value=value, lower="0.0")

            self.newSection("The site model")
            with self.tag("siteModel", id="siteModel"):
                with self.tag("substitutionModel"):
                    self.doc.stag("flipflopModel", idref="flipflopSubstitutionModel")

            if self.neoplasm:
                self.addNeoplasmTiming()
            self.newSection("The cenancestor frequency")
            self.addCenancestorFrequency()

            self.newSection("The cenancestor treelikelihood")
            timing_attributes = {} if self.neoplasm else {"heightRules": "true"}
            with self.tag("cenancestorTreeLikelihood", id="treeLikelihood", useAmbiguities="false", **timing_attributes):
                self.doc.stag("afalignment", idref="alignment")
                self.doc.stag("treeModel", idref="treeModel")
                self.doc.stag("siteModel", idref="siteModel")
                self.doc.stag("flipflopNeoplasmCenancestorFrequency" if self.neoplasm else "flipflopCenancestorFrequency",
                              idref="cenancestorFrequencyModel")
                self.doc.stag("AFsequenceErrorModel", idref="errorModel")
                if not self.neoplasm:
                    with self.tag("cenancestorHeight"):
                        self.doc.stag("parameter", id="lca.height", value=f"{self.age}")
                    with self.tag("cenancestorBranch"):
                        self.doc.stag("parameter", id="lca.branch", value=f"{self.lcaBranch}", upper=f"{self.age}", lower="0.0")
                self.doc.stag("strictClockCenancestorBranchRates", idref="branchRates")

            self.newSection("Set the operators")
            with self.tag("operators", id="operators", optimizationSchedule="default"):

                ## error model
                self.newSection("Error model", addNewline=False)
                with self.tag("scaleOperator", scaleFactor="0.9", weight="1.125"):
                    self.doc.stag("parameter", idref="errorModel.deltaOffset")
                with self.tag("scaleOperator", scaleFactor="0.9", weight="1.125"):
                    self.doc.stag("parameter", idref="errorModel.etaOffset")
                with self.tag("scaleOperator", scaleFactor="0.9", weight="1.125"):
                    self.doc.stag("parameter", idref="errorModel.kappaScale")

                ## flipflop model
                self.newSection("flipflop model", addNewline=False)
                with self.tag("scaleOperator", scaleFactor="0.9", weight="0.5"):
                    self.doc.stag("parameter", idref="flipflop.mu")
                with self.tag("scaleOperator", scaleFactor="0.9", weight="0.5"):
                    self.doc.stag("parameter", idref="flipflop.gamma")
                with self.tag("scaleOperator", scaleFactor="0.9", weight="0.5"):
                    self.doc.stag("parameter", idref="flipflop.lambda")
                # Nu follows mu and zeta follows gamma; both use these scale settings.
                for rate in self.extraRates:
                    with self.tag("scaleOperator", scaleFactor="0.9", weight="0.5"):
                        self.doc.stag("parameter", idref=f"flipflop.{rate}")

                ## Demography
                self.newSection("Demography", addNewline=False)
                with self.tag("scaleOperator", scaleFactor="0.2", weight="3.0"):
                    self.doc.stag("parameter", idref="constant.popSize")

                if self.neoplasm:
                    self.newSection("LCA allocation and joint tree/stem scaling", addNewline=False)
                    with self.tag("randomWalkOperator", windowSize="0.15", weight="2.5",
                                  boundaryCondition="reflecting", autoOptimize="false"):
                        self.doc.stag("parameter", idref="lca.fraction")
                    with self.tag("uniformOperator", weight="0.5"):
                        self.doc.stag("parameter", idref="lca.fraction")
                    with self.tag("neoplasmTreeScale", scaleFactor="0.8", weight="1.5"):
                        self.doc.stag("neoplasmTiming", idref="neoplasm.timing")

                ## Tree
                self.newSection("Tree", addNewline=False)
                with self.tag("subtreeSlide", size="2.5", gaussian="true", weight="15.0"):
                    self.newSection("2.5 years. They will be automatically optimized by BEAST though", addNewline=False)
                    self.doc.stag("treeModel", idref="treeModel")
                with self.tag("narrowExchange", weight="15.0"):
                    self.doc.stag("treeModel", idref="treeModel")
                with self.tag("wideExchange", weight="3.0"):
                    self.doc.stag("treeModel", idref="treeModel")
                with self.tag("wilsonBalding", weight="3.0"):
                    self.doc.stag("treeModel", idref="treeModel")
                with self.tag("scaleOperator", scaleFactor="0.25", weight="3.0"):
                    self.doc.stag("parameter", idref="treeModel.rootHeight")
                if self.mrcaSampling:
                    # The root parameter supplies the live oldest-child lower bound.
                    self.newSection("Reflected root-height move between the oldest child and the fixed LCA", addNewline=False)
                    with self.tag("randomWalkOperator", windowSize="2.5", weight="3.0",
                                  boundaryCondition="reflecting", upper=f"{self.age}", autoOptimize="true"):
                        self.doc.stag("parameter", idref="treeModel.rootHeight")
                with self.tag("uniformOperator", weight="30.0"):
                    self.doc.stag("parameter", idref="treeModel.internalNodeHeights")
                with self.tag("upDownOperator", scaleFactor="0.25", weight="1.5"):
                    with self.tag("up"):
                        self.doc.stag("parameter", idref="flipflop.mu")
                        self.doc.stag("parameter", idref="flipflop.gamma")
                        self.doc.stag("parameter", idref="flipflop.lambda")
                        # Scale every independent rate together when rescaling tree time.
                        for rate in self.extraRates:
                            self.doc.stag("parameter", idref=f"flipflop.{rate}")
                    with self.tag("down"):
                        self.doc.stag("parameter", idref="treeModel.allInternalNodeHeights")
                        # self.doc.stag("parameter", idref="lca.height")

            self.newSection("Define MCMC")
            with self.tag("mcmc", id="mcmc", chainLength=f"{iterations}", autoOptimize="true", operatorAnalysis=f"{output}.ops"):
                with self.tag("posterior", id="posterior"):
                    with self.tag("prior", id="prior"):
                        self.newSection("Error model", addNewline=False)
                        with self.tag("betaPrior", shape="95.0", shapeB="5.0"):
                            self.doc.stag("parameter", idref="errorModel.etaOffset")
                        with self.tag("betaPrior", shape="5.0", shapeB="95.0"):
                            self.doc.stag("parameter", idref="errorModel.deltaOffset")
                        with self.tag("logNormalPrior", mean="4.56", stdev="0.3"):
                            self.newSection("Rounded from calculating the logscale mean and stdev for mean=100 and stdev=30", addNewline=False)
                            self.doc.stag("parameter", idref="errorModel.kappaScale")

                        self.newSection("Substitution model", addNewline=False)
                        with self.tag("halfNormalPrior", mean="0.0", stdev="0.05"):
                            self.doc.stag("parameter", idref="flipflop.mu")
                        with self.tag("halfNormalPrior", mean="0.0", stdev="0.05"):
                            self.doc.stag("parameter", idref="flipflop.gamma")
                        with self.tag("halfNormalPrior", mean="0.0", stdev="1"):
                            self.doc.stag("parameter", idref="flipflop.lambda")
                        # Match nu to mu's prior and zeta to gamma's (currently identical).
                        for rate in self.extraRates:
                            with self.tag("halfNormalPrior", mean="0.0", stdev="0.05"):
                                self.doc.stag("parameter", idref=f"flipflop.{rate}")

                        self.newSection("Demography", addNewline=False)
                        if mle:
                            with self.tag("logNormalPrior", mean="100", stdev="2.148", meanInRealSpace="true"):
                                self.doc.stag("parameter", idref="constant.popSize")
                        else:
                            with self.tag("oneOnXPrior"):
                                self.doc.stag("parameter", idref="constant.popSize")

                        self.newSection("Tree", addNewline=False)
                        self.doc.stag("coalescentLikelihood", idref="coalescent")

                        if self.neoplasm:
                            self.newSection("Timing support and coordinate Jacobian, counted once", addNewline=False)
                            self.doc.stag("neoplasmTiming", idref="neoplasm.timing")
                            # Broad placeholder prior in the explicitly selected coordinate.
                            target = {"height": "lca.height", "branch": "lca.branch",
                                      "fraction": "lca.fraction"}[self.priorCoordinate]
                            upper = 1.0 if self.priorCoordinate == "fraction" else self.age
                            with self.tag("uniformPrior", lower="0.0", upper=str(upper)):
                                self.doc.stag("parameter" if self.priorCoordinate == "fraction"
                                              else "neoplasmTimingParameter", idref=target)
                        else:
                            self.newSection("Cenancestor Prior on the height, since it is easier to have a meaningful prior on it (time of the initial development of the BE fragment)", addNewline=False)
                            with self.tag("uniformPrior", lower="0.0", upper=f"{self.age}"):
                                self.doc.stag("parameter", idref="lca.branch")

                    with self.tag("likelihood", id="likelihood"):
                        self.doc.stag("cenancestorTreeLikelihood", idref="treeLikelihood")

                self.doc.stag("operators", idref="operators")

                self.newSection("write log to screen")
                with self.tag("log", id="screenLog", logEvery=f"{screenSampling}"):
                    with self.tag("column", label="Posterior", dp="4", width="12"):
                        self.doc.stag("posterior", idref="posterior")
                    with self.tag("column", label="Prior", dp="4", width="12"):
                        self.doc.stag("prior", idref="prior")
                    with self.tag("column", label="Likelihood", dp="4", width="12"):
                        self.doc.stag("likelihood", idref="likelihood")

                self.newSection("write log to file")
                with self.tag("log", id="filelog", logEvery=f"{sampling}", fileName=f"{output}.log", overwrite="false"):
                    self.doc.stag("posterior", idref="posterior")
                    self.doc.stag("prior", idref="prior")
                    self.doc.stag("likelihood", idref="likelihood")
                    self.doc.stag("parameter", idref="errorModel.deltaOffset")
                    self.doc.stag("parameter", idref="errorModel.etaOffset")
                    self.doc.stag("parameter", idref="errorModel.kappaScale")
                    self.doc.stag("parameter", idref="flipflop.mu")
                    self.doc.stag("parameter", idref="flipflop.gamma")
                    self.doc.stag("parameter", idref="flipflop.lambda")
                    for rate in self.extraRates:
                        self.doc.stag("parameter", idref=f"flipflop.{rate}")
                    self.doc.stag("parameter", idref="alignment.stemCells")
                    self.doc.stag("parameter", idref="treeModel.rootHeight")
                    self.doc.stag("neoplasmTimingParameter" if self.neoplasm else "parameter", idref="lca.height")
                    self.doc.stag("neoplasmTimingParameter" if self.neoplasm else "parameter", idref="lca.branch")
                    if self.neoplasm:
                        self.doc.stag("parameter", idref="lca.fraction")
                        self.doc.stag("neoplasmTimingParameter", idref="founder.duration")
                    self.doc.stag("parameter", idref="constant.popSize")
                    self.doc.stag("parameter", idref="clock.rate")
                    self.doc.stag("coalescentLikelihood", idref="coalescent")

                self.newSection("write tree log to file")
                with self.tag("logTree", id="treeFileLog", logEvery=f"{sampling}", nexusFormat="true", fileName=f"{output}.trees", sortTranslationTable="true"):
                    self.doc.stag("treeModel", idref="treeModel")

            with self.tag("report"):
                with self.tag("property", name="timer"):
                    self.doc.stag("mcmc", idref="mcmc")

            if mle:
                self.newSection("Power-posterior sampling for MLE estimation")
                # pathScheme and alpha do not need to be configurable for now, buy we can also have variables for them with the current ones as default
                with self.tag("marginalLikelihoodEstimator", id="MLE", chainLength=f"{mle_iterations}", pathSteps=f"{mle_steps}", pathScheme="betaquantile", alpha="0.30"):
                    with self.tag("samplers"):
                        self.doc.stag("mcmc", idref="mcmc")
                    with self.tag("pathLikelihood", id="pathLikelihood"):
                        with self.tag("source"):
                            self.doc.stag("posterior", idref="posterior")
                        with self.tag("destination"):
                            self.doc.stag("prior", idref="prior")
                    with self.tag("log", id="MLELog", logEvery=f"{mle_sampling}", fileName=f"{output}.MLE.log"):
                        self.doc.stag("pathLikelihood", idref="pathLikelihood")

                if mle_ps:
                    self.newSection("MLE estimation using path sampling")
                    with self.tag("pathSamplingAnalysis", fileName=f"{output}.MLE.log"):
                        self.doc.stag("likelihoodColumn", name="pathLikelihood.delta")
                        self.doc.stag("thetaColumn", name="pathLikelihood.theta")

                if mle_ss:
                    self.newSection("MLE estimation using stepping-stone sampling")
                    with self.tag("steppingStoneSamplingAnalysis", fileName=f"{output}.MLE.log"):
                        self.doc.stag("likelihoodColumn", name="pathLikelihood.delta")
                        self.doc.stag("thetaColumn", name="pathLikelihood.theta")

                if hme:
                    self.newSection('"MLE" estimation using the harmonic mean estimator')
                    with self.tag("harmonicMeanAnalysis", fileName=f"{output}.log"):
                        self.doc.stag("likelihoodColumn", name="likelihood")

    def addNeoplasmTiming(self) -> None:
        """Use one timing model for founder evolution, likelihood, priors and logs."""
        with self.tag("neoplasmTiming", id="neoplasm.timing", priorCoordinate=self.priorCoordinate):
            self.doc.stag("treeModel", idref="treeModel")
            self.doc.stag("afalignment", idref="alignment")  # Infer the fixed origin from sample ages.
            with self.tag("lcaFraction"):
                self.doc.stag("parameter", id="lca.fraction", value=str(self.lcaFraction), lower="0", upper="1")
        for identifier, quantity in (("lca.height", "height"), ("lca.branch", "branch"),
                                     ("founder.duration", "duration")):
            with self.tag("neoplasmTimingParameter", id=identifier, quantity=quantity):
                self.doc.stag("neoplasmTiming", idref="neoplasm.timing")

    def addCenancestorFrequency(self) -> None:
        """Emit explicit probabilities in the state space required by each model."""
        if self.neoplasm:
            model = "flipflopNeoplasmCenancestorFrequency"
            identifier = "origin.frequencies"
            frequencies = self.originFrequencies
        else:
            model = "flipflopCenancestorFrequency"
            identifier = "cenancestor.frequencies"
            # Regular frequencies already describe the whole niche at the LCA.
            state_count = int((self.stemCells + 1) * (self.stemCells + 2) / 2)
            frequencies = [0.5] + [0.0] * (state_count - 2) + [0.5]
        with self.tag(model, id="cenancestorFrequencyModel"):
            self.doc.stag("afalignment", idref="alignment")
            if self.neoplasm:
                self.doc.stag("neoplasmTiming", idref="neoplasm.timing")
            with self.tag("frequencies"):
                self.doc.stag("parameter", id=identifier,
                              value=" ".join(str(value) for value in frequencies))
            if self.neoplasm:
                # Sharing rate Parameters couples founder and niche evolution.
                for rate in ["mu", "gamma"] + list(self.extraRates):
                    with self.tag(rate):
                        self.doc.stag("parameter", idref=f"flipflop.{rate}")

    def newSection(self, text: str, addNewline: str = True) -> None:
        init = "\n" if addNewline else ""
        self.doc.asis(f"{init}<!-- {text} -->")

    def printDocument(self, output: str) -> None:
        text = self.__formatDoc()
        with open(f"{output}.xml", "w") as outfile:
            outfile.write(text)

    def __formatDoc(self) -> str:
        text = indent(self.doc.getvalue(), indentation="    ", newline="\n", indent_text=True, blank_is_text=True)  # Pretty format
        text = re.sub("\n\n", "\n", text)  # Remove unwanted extra spaces that the package includes
        return re.sub(" />", "/>", text)  # Remove final space before closure in single tag

    def __str__(self) -> str:
        return self.__formatDoc()
