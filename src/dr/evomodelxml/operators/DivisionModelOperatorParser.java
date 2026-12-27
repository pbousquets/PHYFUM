/*
 * DivisionModelOperatorParser.java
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

package dr.evomodelxml.operators;

import dr.evomodel.operators.DivisionModelOperator;
import dr.evomodel.treelikelihood.ModelAveragingCenancestorTreeLikelihood;
import dr.inference.operators.MCMCOperator;
import dr.xml.AbstractXMLObjectParser;
import dr.xml.AttributeRule;
import dr.xml.ElementRule;
import dr.xml.XMLObject;
import dr.xml.XMLParseException;
import dr.xml.XMLSyntaxRule;

import java.util.Locale;

/** Parse one independently weighted variant of the division-model operator. */
public final class DivisionModelOperatorParser extends AbstractXMLObjectParser {

    private static final String MODE = "mode";
    private static final String B = "b";
    private static final String K = "k";
    private final XMLSyntaxRule[] rules = {
            AttributeRule.newDoubleRule(MCMCOperator.WEIGHT),
            AttributeRule.newStringRule(MODE),
            AttributeRule.newDoubleArrayRule(B, true),
            AttributeRule.newDoubleArrayRule(K, true),
            new ElementRule(ModelAveragingCenancestorTreeLikelihood.class)
    };

    /** Identify the XML element used by all three moves. */
    @Override
    public String getParserName() {
        return "divisionModelOperator";
    }

    /** Read the coefficients explicitly so a missing calibration cannot silently change the move. */
    @Override
    public Object parseXMLObject(XMLObject xo) throws XMLParseException {
        final DivisionModelOperator.Mode mode;
        try {
            mode = DivisionModelOperator.Mode.valueOf(xo.getStringAttribute(MODE).toUpperCase(Locale.ROOT));
        } catch (IllegalArgumentException exception) {
            throw new XMLParseException("divisionModelOperator mode must be selector, heights or joint");
        }
        final ModelAveragingCenancestorTreeLikelihood likelihood =
                (ModelAveragingCenancestorTreeLikelihood) xo.getChild(ModelAveragingCenancestorTreeLikelihood.class);
        try {
            return new DivisionModelOperator(likelihood, mode, xo.getDoubleAttribute(MCMCOperator.WEIGHT),
                    xo.hasAttribute(B) ? xo.getDoubleArrayAttribute(B) : null,
                    xo.hasAttribute(K) ? xo.getDoubleArrayAttribute(K) : null);
        } catch (IllegalArgumentException exception) {
            throw new XMLParseException(exception.getMessage());
        }
    }

    /** Document the orientation of the six entries in both arrays. */
    @Override
    public String getParserDescription() {
        return "Switch the division model. Heights requires b and joint requires b and k, in order " +
                "C-D, C-S, C-B, D-S, D-B, S-B (Cloning, Double-split, Split-double, Budding).";
    }

    /** Expose the operator type to the enclosing BEAST schedule. */
    @Override
    public Class getReturnType() {
        return DivisionModelOperator.class;
    }

    /** Mode-specific requirements are checked by the operator constructor. */
    @Override
    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }
}
