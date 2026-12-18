package test.dr.evomodel.flipflop;

import dr.evolution.alignment.Patterns;
import dr.evolution.datatype.AFsequence;
import dr.evolution.io.NewickImporter;
import dr.evolution.util.Taxa;
import dr.evolution.util.Taxon;
import dr.evomodel.branchratemodel.StrictClockCenancestorBranchRates;
import dr.evomodel.sitemodel.GammaSiteModel;
import dr.evomodel.substmodel.FlipFlopModel;
import dr.evomodel.substmodel.FrequencyModel;
import dr.evomodel.substmodel.GeneralFrequencyModel;
import dr.evomodel.tree.TreeModel;
import dr.evomodel.treelikelihood.*;
import dr.inference.model.Parameter;
import junit.framework.TestCase;

public class TestNoLCATreeLikelihood extends TestCase {
    // Exact left null vector of the six-state generator in TestFlipFlopFourRates.
    private static final double[] PI = {400./2125, 330./2125, 429./2125, 120./2125, 312./2125, 534./2125};
    private final Parameter cells = new Parameter.Default(2.0);
    private final Parameter mu = new Parameter.Default(0.3);
    private final Parameter gamma = new Parameter.Default(0.2);
    private final Parameter nu = new Parameter.Default(0.4);
    private final Parameter zeta = new Parameter.Default(0.5);
    private final Parameter lambda = new Parameter.Default(0.7);
    private final Parameter delta = new Parameter.Default(0.05);
    private final AFsequence type = new AFsequence(6);
    private final Taxa taxa = new Taxa();
    private Patterns patterns;
    private TreeModel tree;
    private FlipFlopModel model;

    protected void setUp() throws Exception {
        taxa.addTaxon(new Taxon("A"));
        taxa.addTaxon(new Taxon("B"));
        patterns = new Patterns(type, taxa);
        patterns.addPattern(new int[]{20, 120}, 2);
        tree = new TreeModel(new NewickImporter("(A:1,B:1);").importTree(taxa));
        model = substitution(false);
    }

    private FlipFlopModel substitution(boolean normalize) {
        return new FlipFlopModel("flipflop", type, cells, gamma, lambda, mu, nu, zeta, normalize,
                false, new FrequencyModel(type, new double[]{.1,.1,.1,.2,.2,.3}));
    }

    private FlipFlopErrorModel tips() {
        return new FlipFlopErrorModel(taxa, new Taxa(), cells, delta,
                new Parameter.Default(.95), new Parameter.Default(30.0));
    }

    private static class CountingCore extends GeneralLikelihoodCore {
        int initializations, nodes, matrices;
        CountingCore() { super(6); }

        @Override
        public void initialize(int n, int p, int c, boolean integrate) {
            initializations++;
            nodes = n;
            super.initialize(n, p, c, integrate);
        }

        @Override
        public void setNodeMatrix(int node, int category, double[] matrix) {
            matrices++;
            super.setNodeMatrix(node, category, matrix);
        }
    }

    public void testRootSumAndRealBranchesOnly() {
        CountingCore core = new CountingCore();
        FlipFlopErrorModel error = tips();
        GammaSiteModel site = new GammaSiteModel(model);
        TreeLikelihood ll = new TreeLikelihood(patterns, tree, site, null, error,
                false, false, true, false, false, core);
        double actual = ll.getLogLikelihood();
        assertSame(core, ll.getLikelihoodCore());
        assertEquals(1, core.initializations);
        assertEquals(3, core.nodes);
        assertEquals(2, core.matrices);

        double[] a = new double[6], b = new double[6], p = new double[36];
        error.getTipPartials(0, a);
        error.getTipPartials(1, b);
        model.getTransitionProbabilities(1.0, p);
        double sum = 0;
        for (int i = 0; i < 6; i++) {
            assertEquals(PI[i], model.getFrequencyModel().getFrequency(i), 1e-10);
            for (int j = 0; j < 6; j++) {
                for (int k = 0; k < 6; k++) {
                    sum += PI[i] * p[i*6+j] * a[j] * p[i*6+k] * b[k];
                }
            }
        }
        assertEquals(2 * Math.log(sum), actual, 1e-10);
        assertEquals(actual, ll.getPatternLogLikelihoods()[0], 1e-10);
        TreeLikelihood original = new TreeLikelihood(patterns, tree, site, null, tips(),
                false, false, true, true, false);
        TreeLikelihood automatic = new TreeLikelihood(patterns, tree, site, null, tips(),
                false, false, true, true, false, null);
        assertEquals(original.getLikelihoodCore().getClass(), automatic.getLikelihoodCore().getClass());
        assertEquals(actual, original.getLogLikelihood(), 1e-10);
        assertEquals(actual, automatic.getLogLikelihood(), 1e-10);
    }

    private double stemLikelihood(String rule, double length, double[] weights) {
        Parameter height = new Parameter.Default(1 + length);
        Parameter stem = new Parameter.Default(length);
        height.addBounds(new Parameter.DefaultBounds(100, 0, 1));
        stem.addBounds(new Parameter.DefaultBounds(100, 0, 1));
        return new CenancestorTreeLikelihood(patterns, tree, new GammaSiteModel(model, .8, 3),
                new StrictClockCenancestorBranchRates(new Parameter.Default(1.0)), tips(),
                height, stem, new GeneralFrequencyModel(type, weights.clone()), rule,
                false, false, true, true, true, true).getLogLikelihood();
    }

    public void testStationaryStemEquivalence() {
        for (boolean normalize : new boolean[]{false, true}) {
            model = substitution(normalize);
            String[] rules = {"identity", "budding", "fission", "split"};
            LikelihoodCore[] cores = {new GeneralLikelihoodCore(6), new BuddingCenancestorLikelihoodCore(6),
                    new FissionCenancestorLikelihoodCore(6), new SplitFissionCenancestorLikelihoodCore(6)};
            for (int i = 0; i < rules.length; i++) {
                TreeLikelihood ll = new TreeLikelihood(patterns, tree, new GammaSiteModel(model, .8, 3),
                        null, tips(), false, false, true, true, true, cores[i]);
                if (cores[i] instanceof CenancestorLikelihoodCore) {
                    ((CenancestorLikelihoodCore) cores[i]).overridableInitialization();
                }
                double actual = ll.getLogLikelihood();
                for (double length : new double[]{1, 10}) {
                    assertEquals(rules[i], stemLikelihood(rules[i], length, PI), actual, 1e-9);
                }
                // At zero, ComplexSubstitutionModel floors negative roundoff to 1e-9.
                // Separate that legacy P(0) error from the exact identity calculation.
                double[] root = ll.getRootPartials();
                double[] zero = new double[36];
                model.getTransitionProbabilities(0, zero);
                double identitySum = 0, legacySum = 0;
                for (int a = 0; a < 6; a++) {
                    identitySum += PI[a] * root[a];
                    for (int b = 0; b < 6; b++) {
                        legacySum += PI[a] * zero[6*a+b] * root[b];
                    }
                }
                assertEquals(2 * Math.log(identitySum), actual, 1e-9);
                assertEquals(2 * Math.log(legacySum), stemLikelihood(rules[i], 0, PI), 1e-9);
                double clonal = stemLikelihood(rules[i], .01, new double[]{.5,0,0,0,0,.5});
                assertTrue(Math.abs(clonal - actual) > 1e-5);
            }
        }
    }

    public void testRateChangesAndRollback() {
        TreeLikelihood ll = new TreeLikelihood(patterns, tree, new GammaSiteModel(model), null, tips(),
                false, false, true, true, false, new GeneralLikelihoodCore(6));
        double initial = ll.getLogLikelihood();
        Parameter[] rates = {mu, nu, gamma, zeta, lambda};
        for (Parameter rate : rates) {
            ll.storeModelState();
            rate.setParameterValue(0, rate.getParameterValue(0) * 1.4);
            double changed = ll.getLogLikelihood();
            assertTrue(Math.abs(changed - initial) > 1e-6);
            double[] pi = model.getFrequencyModel().getFrequencies();
            double mass = 0;
            for (int j = 0; j < 6; j++) {
                assertTrue(pi[j] >= 0);
                mass += pi[j];
                double residual = 0;
                for (int i = 0; i < 6; i++) residual += pi[i] * model.getAmat()[i][j];
                assertEquals(0, residual, 1e-10);
            }
            assertEquals(1, mass, 1e-10);
            ll.makeDirty();
            assertEquals(changed, ll.getLogLikelihood(), 1e-10);
            ll.restoreModelState();
            ll.makeDirty();
            assertEquals(initial, ll.getLogLikelihood(), 1e-10);
            for (int i = 0; i < 6; i++) assertEquals(PI[i], model.getFrequencyModel().getFrequency(i), 1e-10);
        }
        ll.storeModelState();
        for (Parameter rate : rates) rate.setParameterValue(0, rate.getParameterValue(0) / 2);
        tree.setNodeHeight(tree.getRoot(), 2);
        assertEquals(initial, ll.getLogLikelihood(), 1e-10);
        ll.acceptModelState();
        delta.setParameterValue(0, .08);
        double changed = ll.getLogLikelihood();
        assertTrue(Math.abs(changed - initial) > 1e-6);
        ll.makeDirty();
        assertEquals(changed, ll.getLogLikelihood(), 1e-10);
    }
}
