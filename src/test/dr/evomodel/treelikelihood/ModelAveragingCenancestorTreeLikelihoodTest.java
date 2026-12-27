/*
 * ModelAveragingCenancestorTreeLikelihoodTest.java
 *
 * This file is part of PHYFUM.
 */

package test.dr.evomodel.treelikelihood;

import dr.evolution.alignment.Patterns;
import dr.evolution.datatype.AFsequence;
import dr.evolution.io.NewickImporter;
import dr.evolution.tree.Tree;
import dr.evolution.util.Taxa;
import dr.evolution.util.Taxon;
import dr.evomodel.branchratemodel.StrictClockCenancestorBranchRates;
import dr.evomodel.operators.DivisionModelOperator;
import dr.evomodel.operators.DivisionModelOperator.Mode;
import dr.evomodel.sitemodel.GammaSiteModel;
import dr.evomodel.substmodel.FlipFlopModel;
import dr.evomodel.substmodel.FrequencyModel;
import dr.evomodel.tree.TreeModel;
import dr.evomodel.treelikelihood.CenancestorTreeLikelihood;
import dr.evomodel.treelikelihood.ModelAveragingCenancestorTreeLikelihood;
import dr.evomodel.treelikelihood.TipStatesModel;
import dr.inference.model.Model;
import dr.inference.model.Parameter;
import dr.inference.model.Variable;
import dr.inference.operators.OperatorFailedException;
import dr.math.MathUtils;
import junit.framework.TestCase;

import java.util.ArrayList;
import java.util.List;

/**
 * Tests model switching in the complete cenancestor tree likelihood.
 */
public class ModelAveragingCenancestorTreeLikelihoodTest extends TestCase {

    private static final String[] FIXED_MODEL_NAMES =
            new String[]{"identity", "budding", "fission", "split"};

    public void testEachModelMatchesFixedTreeLikelihood() throws Exception {
        for (int model = 0; model < FIXED_MODEL_NAMES.length; model++) {
            final CenancestorTreeLikelihood fixedLikelihood =
                    createFixedLikelihood(FIXED_MODEL_NAMES[model]);
            final AveragingLikelihood averaging = createAveragingLikelihood(model);

            assertEquals("division model " + model,
                    fixedLikelihood.getLogLikelihood(),
                    averaging.likelihood.getLogLikelihood(), 1.0E-12);
        }
    }

    public void testLikelihoodRestoresAfterRejectedModelChange() throws Exception {
        for (boolean storePartials : new boolean[]{true, false}) {
            final AveragingLikelihood averaging =
                    createAveragingLikelihood(0, storePartials);
            final double identityLogLikelihood = averaging.likelihood.getLogLikelihood();

            averaging.likelihood.storeModelState();
            averaging.divisionModel.setParameterValue(0, 1.0);
            final double buddingLogLikelihood = averaging.likelihood.getLogLikelihood();
            assertTrue(identityLogLikelihood != buddingLogLikelihood);

            averaging.likelihood.restoreModelState();

            assertEquals(0.0, averaging.divisionModel.getParameterValue(0), 0.0);
            assertEquals(identityLogLikelihood,
                    averaging.likelihood.getLogLikelihood(), 0.0);
        }
    }

    /** Check all directed transitions against the replay formula and reject each proposed state. */
    public void testDivisionModelOperators() throws Exception {
        // Signed, one-based coefficient index for selector order C, B, D, S.
        final int[][] pair = {{0,3,1,2}, {-3,0,-5,-6}, {-1,5,0,4}, {-2,6,-4,0}};
        final double[] b = {0.1, 0.2, 0.3, 0.4, -0.05, -0.15};
        final double[] k = {0.95, 0.9, 0.85, 0.8, 0.75, 0.7};
        MathUtils.setSeed(47261L);
        for (boolean store : new boolean[]{true, false}) {
            for (int from = 0; from < 4; from++) {
                final ModelAveragingCenancestorTreeLikelihood likelihood =
                        createAveragingLikelihood(from, store, true).likelihood;
                final TreeModel tree = likelihood.getTreeModel();
                final double ll = likelihood.getLogLikelihood();
                final double rate = likelihood.getLambdaParameter().getValue(0);
                final double[] heights = new double[tree.getNodeCount()];
                for (int i = 0; i < heights.length; i++) heights[i] = tree.getNodeHeight(tree.getNode(i));
                for (Mode mode : Mode.values()) {
                    final DivisionModelOperator move = new DivisionModelOperator(likelihood, mode, 1.0,
                            mode == Mode.SELECTOR ? null : b, mode == Mode.JOINT ? k : null);
                    // Start with the source bit set and require all four bits at the end.
                    int seen = 1 << from;
                    for (int attempt = 0; attempt < 100 && seen != 15; attempt++) {
                        likelihood.storeModelState();
                        final double logHastings = move.doOperation();
                        final int to = likelihood.getDivisionModel();
                        assertTrue(to != from);
                        seen |= 1 << to;
                        final int entry = pair[from][to];
                        final int index = Math.abs(entry) - 1;
                        final double multiplier = mode != Mode.JOINT ? 1 : entry > 0 ? k[index] : 1 / k[index];
                        final double delta = mode == Mode.SELECTOR ? 0 :
                                -Math.signum(entry) * b[index] / (rate * Math.sqrt(multiplier));
                        assertEquals(Math.log(multiplier), logHastings, 1e-14);
                        assertEquals(rate * multiplier, likelihood.getLambdaParameter().getValue(0), 1e-14);
                        assertEquals(1.0 - delta, likelihood.getCenancestorBranch(), 1e-12);
                        for (int i = 0; i < heights.length; i++) {
                            final double shift = tree.isExternal(tree.getNode(i)) ? 0 : delta;
                            assertEquals(heights[i] + shift, tree.getNodeHeight(tree.getNode(i)), 1e-12);
                        }
                        final double changed = likelihood.getLogLikelihood();
                        assertTrue(Double.isFinite(changed));
                        likelihood.makeDirty();
                        assertEquals(changed, likelihood.getLogLikelihood(), 1e-10);
                        likelihood.restoreModelState();
                        assertEquals(from, likelihood.getDivisionModel());
                        assertEquals(rate, likelihood.getLambdaParameter().getValue(0), 0.0);
                        assertEquals(1.0, likelihood.getCenancestorBranch(), 1e-12);
                        for (int i = 0; i < heights.length; i++) {
                            assertEquals(heights[i], tree.getNodeHeight(tree.getNode(i)), 0.0);
                        }
                        likelihood.makeDirty();
                        assertEquals(ll, likelihood.getLogLikelihood(), 1e-10);
                    }
                    assertEquals(15, seen);
                }
            }
        }
    }

    /** Require a complete, finite calibration for exactly the coordinates that move. */
    public void testDivisionModelCoefficients() throws Exception {
        final ModelAveragingCenancestorTreeLikelihood likelihood =
                createAveragingLikelihood(0, true, true).likelihood;
        final double[] b = new double[6];
        final double[] k = {1, 1, 1, 1, 1, 1};
        assertInvalidMove(likelihood, Mode.SELECTOR, b, null);
        assertInvalidMove(likelihood, Mode.HEIGHTS, null, null);
        assertInvalidMove(likelihood, Mode.HEIGHTS, b, k);
        assertInvalidMove(likelihood, Mode.JOINT, b, null);
        assertInvalidMove(likelihood, Mode.JOINT, null, k);
        assertInvalidMove(likelihood, Mode.JOINT, new double[5], k);
        assertInvalidMove(likelihood, Mode.JOINT, b, new double[7]);
        for (double invalid : new double[]{0, -1, Double.NaN, Double.POSITIVE_INFINITY}) {
            k[5] = invalid;
            assertInvalidMove(likelihood, Mode.JOINT, b, k);
        }
        b[0] = Double.NaN;
        assertInvalidMove(likelihood, Mode.HEIGHTS, b, null);
    }

    /** Invalid operator settings must fail at construction, before starting the chain. */
    private void assertInvalidMove(ModelAveragingCenancestorTreeLikelihood likelihood, Mode mode,
                                   double[] b, double[] k) {
        try {
            new DivisionModelOperator(likelihood, mode, 1.0, b, k);
            fail("Expected invalid coefficients for " + mode);
        } catch (IllegalArgumentException expected) {
            // The XML parser reports this validation error to the user.
        }
    }

    /** Reject invalid tip, origin and rate proposals before writing to any of the coordinates. */
    public void testDivisionModelProposalBounds() throws Exception {
        final ModelAveragingCenancestorTreeLikelihood likelihood =
                createAveragingLikelihood(0, true, true).likelihood;
        for (double height : new double[]{2.0, -2.0, 0.0}) {
            final double[] b = {height, height, height, 0, 0, 0};
            final double[] k = height == 0 ? new double[]{3, 3, 3, 1, 1, 1} : null;
            final DivisionModelOperator move = new DivisionModelOperator(likelihood,
                    k == null ? Mode.HEIGHTS : Mode.JOINT, 1, b, k);
            try {
                move.doOperation();
                fail("Expected an invalid proposal");
            } catch (OperatorFailedException expected) {
                assertEquals(0, likelihood.getDivisionModel());
                assertEquals(0.95, likelihood.getLambdaParameter().getValue(0), 0.0);
                assertEquals(1.0, likelihood.getCenancestorBranch(), 1e-12);
            }
        }
    }

    private CenancestorTreeLikelihood createFixedLikelihood(String divisionModel)
            throws Exception {
        final Components components = createComponents();
        return new CenancestorTreeLikelihood(
                components.patterns, components.treeModel, components.siteModel,
                components.branchRates, components.errorModel,
                new Parameter.Default("cenancestorHeight", 3.0, 0.0, 100.0),
                new Parameter.Default("cenancestorBranch", 1.0, 0.0, 100.0), null,
                divisionModel, false, false, true, true, false, false);
    }

    private AveragingLikelihood createAveragingLikelihood(int model) throws Exception {
        return createAveragingLikelihood(model, true);
    }

    private AveragingLikelihood createAveragingLikelihood(int model, boolean storePartials)
            throws Exception {
        return createAveragingLikelihood(model, storePartials, false);
    }

    /** Use a fixed origin for proposal tests and the original fixed stem for equivalence tests. */
    private AveragingLikelihood createAveragingLikelihood(int model, boolean storePartials,
                                                          boolean heightRules) throws Exception {
        final Components components = createComponents();
        final Parameter divisionModel = new Parameter.Default((double) model);
        final ModelAveragingCenancestorTreeLikelihood likelihood =
                new ModelAveragingCenancestorTreeLikelihood(
                        components.patterns, components.treeModel, components.siteModel,
                        components.branchRates, components.errorModel,
                        new Parameter.Default("cenancestorHeight", 3.0, 0.0, 100.0),
                        new Parameter.Default("cenancestorBranch", 1.0, 0.0, 100.0), null,
                        divisionModel, false, false, storePartials, true, false, heightRules);
        return new AveragingLikelihood(likelihood, divisionModel);
    }

    private Components createComponents() throws Exception {
        final int stemCells = 2;
        final AFsequence dataType = new AFsequence(6);
        final Taxa taxa = new Taxa();
        for (int i = 0; i < 3; i++) {
            taxa.addTaxon(new Taxon("C" + i));
        }

        final String[] sequences = new String[]{
                "0.1, 0.4, 0.14, 0.12",
                "0.2, 0.3, 0.13, 0.42",
                "0.6, 0.36, 0.1, 0.62"
        };
        final List<int[]> states = new ArrayList<int[]>();
        for (String sequence : sequences) {
            states.add(new AFsequence(sequence).getSequence());
        }

        final Patterns patterns = new Patterns(dataType, taxa);
        for (int site = 0; site < states.get(0).length; site++) {
            final int[] pattern = new int[states.size()];
            for (int taxon = 0; taxon < states.size(); taxon++) {
                pattern[taxon] = states.get(taxon)[site];
            }
            patterns.addPattern(pattern);
        }

        final Tree tree = new NewickImporter(
                "(C0:2.0,(C1:1.0,C2:1.0):1.0);").importTree(null);
        final TreeModel treeModel = new TreeModel(tree);

        final Parameter stemCellParameter = new Parameter.Default((double) stemCells);
        final TipStatesModel errorModel = new DeterministicTipPartials();

        final double[] frequencies = new double[]{
                1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0,
                1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0
        };
        final FrequencyModel frequencyModel = new FrequencyModel(dataType, frequencies);
        final FlipFlopModel substitutionModel = new FlipFlopModel(
                "test", dataType, stemCellParameter,
                new Parameter.Default(0.05), new Parameter.Default("lambda", 0.95, 0.0, 2.0),
                new Parameter.Default(0.05), false, true, frequencyModel);
        final GammaSiteModel siteModel = new GammaSiteModel(substitutionModel);
        final StrictClockCenancestorBranchRates branchRates =
                new StrictClockCenancestorBranchRates(new Parameter.Default(1.0));

        return new Components(patterns, treeModel, siteModel, errorModel, branchRates);
    }

    private static final class Components {
        private final Patterns patterns;
        private final TreeModel treeModel;
        private final GammaSiteModel siteModel;
        private final TipStatesModel errorModel;
        private final StrictClockCenancestorBranchRates branchRates;

        private Components(Patterns patterns, TreeModel treeModel, GammaSiteModel siteModel,
                           TipStatesModel errorModel,
                           StrictClockCenancestorBranchRates branchRates) {
            this.patterns = patterns;
            this.treeModel = treeModel;
            this.siteModel = siteModel;
            this.errorModel = errorModel;
            this.branchRates = branchRates;
        }
    }

    private static final class DeterministicTipPartials extends TipStatesModel {

        private DeterministicTipPartials() {
            super("deterministicTipPartials", null, null);
        }

        public Type getModelType() {
            return Type.PARTIALS;
        }

        public void getTipPartials(int nodeIndex, double[] partials) {
            for (int i = 0; i < partials.length; i++) {
                partials[i] = 0.1 + ((nodeIndex + i) % 7) * 0.1;
            }
        }

        public void getTipStates(int nodeIndex, int[] tipStates) {
            throw new IllegalArgumentException("This model emits only tip partials");
        }

        protected void taxaChanged() {
        }

        protected void handleModelChangedEvent(Model model, Object object, int index) {
            fireModelChanged();
        }

        protected void handleVariableChangedEvent(Variable variable, int index,
                                                  Parameter.ChangeType type) {
            fireModelChanged();
        }

        protected void storeState() {
        }

        protected void restoreState() {
        }

        protected void acceptState() {
        }
    }

    private static final class AveragingLikelihood {
        private final ModelAveragingCenancestorTreeLikelihood likelihood;
        private final Parameter divisionModel;

        private AveragingLikelihood(ModelAveragingCenancestorTreeLikelihood likelihood,
                                    Parameter divisionModel) {
            this.likelihood = likelihood;
            this.divisionModel = divisionModel;
        }
    }
}
