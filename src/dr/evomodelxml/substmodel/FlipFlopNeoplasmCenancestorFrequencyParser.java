package dr.evomodelxml.substmodel;

import dr.evolution.alignment.PatternList;
import dr.evolution.datatype.DataType;
import dr.evomodel.substmodel.FlipFlopNeoplasmCenancestorFrequencyModel;
import dr.evomodel.tree.NeoplasmTimingModel;
import dr.inference.model.Parameter;
import dr.xml.*;

/** XML interface for single-cell evolution before clonal niche expansion. */
public class FlipFlopNeoplasmCenancestorFrequencyParser extends AbstractXMLObjectParser {
    public static final String FREQUENCY_MODEL = "flipflopNeoplasmCenancestorFrequency";
    public static final String FREQUENCIES = "frequencies";
    public static final String METHYLATED_PROPORTION = "methylatedProportion";

    public String getParserName() {
        return FREQUENCY_MODEL;
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {
        PatternList patterns = (PatternList) xo.getChild(PatternList.class);
        DataType dataType = patterns.getDataType();
        Parameter mu = parameter(xo, "mu");
        Parameter gamma = parameter(xo, "gamma");
        Parameter nu = xo.hasChildNamed("nu") ? parameter(xo, "nu") : mu;
        Parameter zeta = xo.hasChildNamed("zeta") ? parameter(xo, "zeta") : gamma;

        // Enforce the timing contract even without strict XML validation.
        if (xo.hasChildNamed("elapsedTime") || xo.hasChildNamed("originHeight")
                || xo.hasChildNamed("cenancestorHeight")) {
            throw new XMLParseException("Neoplasm frequencies require neoplasmTiming; "
                    + "place originHeight inside neoplasmTiming and set the LCA through lcaFraction");
        }
        NeoplasmTimingModel timing = (NeoplasmTimingModel) xo.getChild(NeoplasmTimingModel.class);
        if (timing == null) {
            throw new XMLParseException("Neoplasm frequencies require neoplasmTiming");
        }

        boolean hasFrequencies = xo.hasChildNamed(FREQUENCIES);
        boolean hasProportion = xo.hasChildNamed(METHYLATED_PROPORTION);
        boolean hasProportionAttribute = xo.hasAttribute(METHYLATED_PROPORTION);
        if (hasProportion && (hasFrequencies || hasProportionAttribute)) {
            throw new XMLParseException("A methylatedProportion parameter cannot be combined with origin frequencies or the proportion attribute");
        }
        if (!hasFrequencies && !hasProportion && !hasProportionAttribute) {
            throw new XMLParseException("Specify three origin frequencies (U,H,M) or methylatedProportion");
        }
        try {
            if (hasProportion) {
                FlipFlopNeoplasmCenancestorFrequencyModel model = FlipFlopNeoplasmCenancestorFrequencyModel.fromMethylatedProportion(dataType,
                        parameter(xo, METHYLATED_PROPORTION), timing, mu, gamma, nu, zeta);
                return model;
            }
            Parameter frequencies = hasFrequencies ? parameter(xo, FREQUENCIES) : new Parameter.Default(3);
            if (hasProportionAttribute) {
                double p = xo.getDoubleAttribute(METHYLATED_PROPORTION);
                if (!Double.isFinite(p) || p < 0 || p > 1) {
                    throw new IllegalArgumentException("methylatedProportion must be between 0 and 1");
                }
                // Match the existing parser's attribute scheme: initialize the supplied
                // parameter, but keep just three origin states instead of niche states.
                frequencies.setDimension(3);
                frequencies.setParameterValueQuietly(0, 1 - p);
                frequencies.setParameterValueQuietly(1, 0);
                frequencies.setParameterValue(2, p);
            }
            if (xo.getAttribute("normalize", false)) {
                double sum = 0;
                for (double value : frequencies.getParameterValues()) {
                    if (!Double.isFinite(value) || value < 0) {
                        throw new IllegalArgumentException("Origin frequencies must be finite and nonnegative");
                    }
                    sum += value;
                }
                if (!Double.isFinite(sum) || sum <= 0) {
                    throw new IllegalArgumentException("Origin frequencies must have a positive finite sum");
                }
                for (int i = 0; i < frequencies.getDimension(); i++) {
                    frequencies.setParameterValue(i, frequencies.getParameterValue(i) / sum);
                }
            }
            FlipFlopNeoplasmCenancestorFrequencyModel model = new FlipFlopNeoplasmCenancestorFrequencyModel(dataType, frequencies,
                    timing, mu, gamma, nu, zeta);
            return model;
        } catch (IllegalArgumentException error) {
            throw new XMLParseException(error.getMessage());
        }
    }

    private static Parameter parameter(XMLObject xo, String name) throws XMLParseException {
        return (Parameter) xo.getElementFirstChild(name);
    }

    public String getParserDescription() {
        return "Evolve origin frequencies (unmethylated, hemimethylated, methylated) through a single-cell "
                + "phase, then expand clonally to the alignment's niche size over the duration "
                + "originHeight - cenancestorHeight supplied by the required neoplasmTiming model. "
                + "Rates are absolute; omitted nu/zeta share mu/gamma.";
    }

    public Class getReturnType() {
        return FlipFlopNeoplasmCenancestorFrequencyModel.class;
    }

    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            new ElementRule(PatternList.class),
            new ElementRule(FREQUENCIES, new XMLSyntaxRule[]{new ElementRule(Parameter.class)}, true),
            new ElementRule(METHYLATED_PROPORTION, new XMLSyntaxRule[]{new ElementRule(Parameter.class)}, true),
            AttributeRule.newDoubleRule(METHYLATED_PROPORTION, true),
            AttributeRule.newBooleanRule("normalize", true),
            new ElementRule(NeoplasmTimingModel.class),
            new ElementRule("mu", new XMLSyntaxRule[]{new ElementRule(Parameter.class)}),
            new ElementRule("gamma", new XMLSyntaxRule[]{new ElementRule(Parameter.class)}),
            new ElementRule("nu", new XMLSyntaxRule[]{new ElementRule(Parameter.class)}, true),
            new ElementRule("zeta", new XMLSyntaxRule[]{new ElementRule(Parameter.class)}, true)
    };
}
