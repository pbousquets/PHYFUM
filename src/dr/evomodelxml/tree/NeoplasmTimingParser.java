package dr.evomodelxml.tree;

import dr.evolution.alignment.PatternList;
import dr.evomodel.tree.NeoplasmTimingModel;
import dr.evomodel.tree.TreeModel;
import dr.evolution.util.Date;
import dr.inference.model.Parameter;
import dr.xml.*;

/** A single source of fixed origin and derived LCA times for all partitions. */
public class NeoplasmTimingParser extends AbstractXMLObjectParser {
    public String getParserName() { return "neoplasmTiming"; }
    public Object parseXMLObject(XMLObject xo) throws XMLParseException {
        Parameter origin;
        if (xo.hasChildNamed("originHeight")) {
            origin = (Parameter) xo.getElementFirstChild("originHeight");
        } else {
            PatternList patterns = (PatternList) xo.getChild(PatternList.class);
            if (patterns == null) throw new XMLParseException("neoplasmTiming requires originHeight or an alignment with sample ages");
            origin = inferOriginHeight(patterns);
        }
        String coordinate = xo.getAttribute("priorCoordinate", "height");
        if (!coordinate.equals("height") && !coordinate.equals("branch") && !coordinate.equals("fraction")) {
            throw new XMLParseException("priorCoordinate must be height, branch or fraction");
        }
        try {
            return new NeoplasmTimingModel((TreeModel) xo.getChild(TreeModel.class), origin,
                    (Parameter) xo.getElementFirstChild("lcaFraction"), !coordinate.equals("fraction"));
        } catch (IllegalArgumentException e) { throw new XMLParseException(e.getMessage()); }
    }
    /** Infer once from this alignment's ages, avoiding BEAST's global taxon date cache. */
    private static Parameter inferOriginHeight(PatternList patterns) throws XMLParseException {
        final String guidance = "; supply an explicit originHeight instead";
        final int count;
        try {
            count = patterns.getTaxonCount();
        } catch (RuntimeException error) {
            throw new XMLParseException("Cannot infer originHeight without alignment taxa" + guidance);
        }
        if (count == 0) {
            throw new XMLParseException("Cannot infer originHeight from an empty taxon list" + guidance);
        }
        Date reference = null;
        double maximumAge = 0;
        for (int i = 0; i < count; i++) {
            Date date = patterns.getTaxon(i).getDate();
            if (date == null || date.isBackwards() || !Double.isFinite(date.getTimeValue())
                    || date.getTimeValue() < 0 || !Double.isFinite(date.getOrigin())) {
                throw new XMLParseException("Cannot infer originHeight: sample " + patterns.getTaxonId(i)
                        + " must have a finite nonnegative forwards age" + guidance);
            }
            if (reference != null && (date.getUnits() != reference.getUnits()
                    || date.getOrigin() != reference.getOrigin())) {
                throw new XMLParseException("Cannot infer originHeight: sample ages must use the same units and origin"
                        + guidance);
            }
            reference = date;
            maximumAge = Math.max(maximumAge, date.getTimeValue());
        }
        // The dates are fixed input metadata; the LCA fraction remains a live parameter.
        return new Parameter.Default(maximumAge);
    }

    public String getParserDescription() {
        return "LCA fraction (C-R)/(H-R). Include once in the prior: height (default) or branch coordinates add log(H-R); fraction coordinates do not.";
    }
    public Class getReturnType() { return NeoplasmTimingModel.class; }
    public XMLSyntaxRule[] getSyntaxRules() { return new XMLSyntaxRule[]{
        new ElementRule(TreeModel.class), new ElementRule(PatternList.class, true),
        new ElementRule("originHeight", new XMLSyntaxRule[]{new ElementRule(Parameter.class)}, true),
        new ElementRule("lcaFraction", new XMLSyntaxRule[]{new ElementRule(Parameter.class)}),
        AttributeRule.newStringRule("priorCoordinate", true)
    }; }
}
