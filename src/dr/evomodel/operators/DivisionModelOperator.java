/*
 * DivisionModelOperator.java
 *
 * This file is part of PHYFUM.
 * See the NOTICE file distributed with this work for additional
 * information regarding copyright ownership and licensing.
 *
 * PHYFUM is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as
 * published by the Free Software Foundation; either version 2
 * of the License, or (at your option) any later version.
 *
 * PHYFUM is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU Lesser General Public License for more details.
 */

package dr.evomodel.operators;

import dr.evolution.tree.MutableTree;
import dr.evolution.tree.NodeRef;
import dr.evomodel.tree.TreeModel;
import dr.evomodel.treelikelihood.ModelAveragingCenancestorTreeLikelihood;
import dr.inference.model.Bounds;
import dr.inference.model.Variable;
import dr.inference.operators.OperatorFailedException;
import dr.inference.operators.SimpleMCMCOperator;
import dr.math.MathUtils;

import java.util.Locale;

import static dr.evomodel.treelikelihood.ModelAveragingCenancestorLikelihoodCore.*;

/** A symmetric division-model switch, optionally translating heights and scaling lambda. */
public final class DivisionModelOperator extends SimpleMCMCOperator {

    public enum Mode { SELECTOR, HEIGHTS, JOINT }

    // Forward order in the calibration and XML. Selector codes run in a different order.
    private static final int[][] PAIRS = {
            {IDENTITY, FISSION}, {IDENTITY, SPLIT_FISSION}, {IDENTITY, BUDDING},
            {FISSION, SPLIT_FISSION}, {FISSION, BUDDING}, {SPLIT_FISSION, BUDDING}
    };

    private final ModelAveragingCenancestorTreeLikelihood likelihood;
    private final Mode mode;
    private final Variable<Double> lambda;
    private final double[][] shift = new double[MODEL_COUNT][MODEL_COUNT];
    private final double[][] scale = new double[MODEL_COUNT][MODEL_COUNT];

    /** Validate the fixed coefficients and derive each reverse move from its forward move. */
    public DivisionModelOperator(ModelAveragingCenancestorTreeLikelihood likelihood, Mode mode,
                                 double weight, double[] b, double[] k) {
        if (likelihood == null || mode == null) {
            throw new IllegalArgumentException("A division-model likelihood and mode are required");
        }
        if (!Double.isFinite(weight) || weight <= 0) {
            throw new IllegalArgumentException("Operator weight must be finite and positive");
        }
        setWeight(weight);
        this.likelihood = likelihood;
        this.mode = mode;
        checkCoefficients("b", b, mode != Mode.SELECTOR);
        checkCoefficients("k", k, mode == Mode.JOINT);
        if (mode == Mode.SELECTOR) {
            lambda = null;
            return;
        }
        lambda = likelihood.getLambdaParameter();
        if (lambda == null || lambda.getSize() != 1) {
            throw new IllegalArgumentException("The replacement rate lambda must be scalar");
        }
        for (int i = 0; i < PAIRS.length; i++) {
            final int from = PAIRS[i][0], to = PAIRS[i][1];
            final double multiplier = mode == Mode.JOINT ? k[i] : 1.0;
            if (!Double.isFinite(b[i]) || !Double.isFinite(multiplier)
                    || multiplier <= 0 || !Double.isFinite(1.0 / multiplier)) {
                throw new IllegalArgumentException("Each b must be finite and each k finite, positive and invertible");
            }
            // A longer stem means younger internal nodes at fixed origin height.
            shift[from][to] = -b[i];
            shift[to][from] = b[i];
            scale[from][to] = multiplier;
            scale[to][from] = 1.0 / multiplier;
        }
    }

    /** A mode must supply exactly the coefficients it uses, one per unordered pair. */
    private void checkCoefficients(String name, double[] values, boolean required) {
        if (required && (values == null || values.length != PAIRS.length)) {
            throw new IllegalArgumentException(mode + " requires six " + name + " values");
        }
        if (!required && values != null) {
            throw new IllegalArgumentException(mode + " does not use " + name + " values");
        }
    }

    /** Choose uniformly among the other three models. The reverse selection probability is identical. */
    @Override
    public double doOperation() throws OperatorFailedException {
        final int from = likelihood.getDivisionModel();
        final int draw = MathUtils.nextInt(MODEL_COUNT - 1);
        final int to = draw < from ? draw : draw + 1;
        double logJacobian = 0.0;
        if (mode != Mode.SELECTOR) {
            final double rate = lambda.getValue(0);
            final double multiplier = scale[from][to];
            final double proposed = rate * multiplier;
            if (!(rate > 0 && proposed > 0) || !Double.isFinite(proposed)) {
                throw new OperatorFailedException("Height translation requires positive finite rates");
            }
            if (mode == Mode.JOINT) {
                final Bounds<Double> bounds = lambda.getBounds();
                if (proposed < bounds.getLowerLimit(0) || proposed > bounds.getUpperLimit(0)) {
                    throw new OperatorFailedException("Proposed lambda is outside its bounds");
                }
            }
            // The geometric mean is unchanged by reversal. For heights alone use the current lambda.
            final double denominator = mode == Mode.HEIGHTS ? rate : Math.sqrt(rate) * Math.sqrt(proposed);
            translateHeights(shift[from][to] / denominator);
            if (mode == Mode.JOINT) {
                lambda.setValue(0, proposed);
                // The height block of the Jacobian is the identity. Only lambda contributes.
                logJacobian = Math.log(multiplier);
            }
        }
        likelihood.getDivisionModelParameter().setParameterValue(0, to);
        return logJacobian;
    }

    /** Check all translated branches before editing, keeping tips fixed even for dated samples. */
    private void translateHeights(double delta) throws OperatorFailedException {
        final TreeModel tree = likelihood.getTreeModel();
        final double rootHeight = tree.getNodeHeight(tree.getRoot()) + delta;
        if (!Double.isFinite(rootHeight) || !likelihood.isValidCenancestorPosition(rootHeight)) {
            throw new OperatorFailedException("Proposed root violates the cenancestor bounds");
        }
        for (int i = 0; i < tree.getInternalNodeCount(); i++) {
            final NodeRef parent = tree.getInternalNode(i);
            final double height = tree.getNodeHeight(parent) + delta;
            for (int j = 0; j < tree.getChildCount(parent); j++) {
                final NodeRef child = tree.getChild(parent, j);
                final double lower = tree.getNodeHeight(child) + (tree.isExternal(child) ? 0.0 : delta);
                if (!(height > lower)) {
                    throw new OperatorFailedException("Proposed branch has nonpositive length");
                }
            }
        }
        // Defer tree events until the root and all other internal nodes have moved together.
        tree.beginTreeEdit();
        try {
            for (int i = 0; i < tree.getInternalNodeCount(); i++) {
                final NodeRef node = tree.getInternalNode(i);
                tree.setNodeHeight(node, tree.getNodeHeight(node) + delta);
            }
        } finally {
            tree.endTreeEdit();
        }
        // Additional node bounds can only be evaluated against their translated neighbours.
        // BEAST restores the stored tree if this check rejects the proposal.
        try {
            tree.checkTreeIsValid();
        } catch (MutableTree.InvalidTreeException e) {
            throw new OperatorFailedException(e.getMessage());
        }
    }

    /** Give the three independently weighted moves distinct rows in the operator log. */
    @Override
    public String getOperatorName() {
        return "divisionModel(" + mode.name().toLowerCase(Locale.ROOT) + ")";
    }

    /** Pair coefficients stay fixed during inference. */
    @Override
    public String getPerformanceSuggestion() {
        return "";
    }
}
