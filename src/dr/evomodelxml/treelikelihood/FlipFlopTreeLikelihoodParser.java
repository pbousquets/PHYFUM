package dr.evomodelxml.treelikelihood;

import dr.evolution.alignment.PatternList;
import dr.evolution.datatype.AFsequence;
import dr.evomodel.branchratemodel.BranchRateModel;
import dr.evomodel.branchratemodel.CenancestorBranchRateModel;
import dr.evomodel.sitemodel.SiteModel;
import dr.evomodel.substmodel.FlipFlopModel;
import dr.evomodel.tree.TreeModel;
import dr.evomodel.treelikelihood.*;
import dr.xml.*;

import static dr.evomodelxml.treelikelihood.CenancestorTreeLikelihoodParser.*;
import static dr.evomodelxml.substmodel.FlipFlopModelParser.FREQUENCIES;

/** Integrate over the flip-flop equilibrium distribution at the sampled tree's root. */
public class FlipFlopTreeLikelihoodParser extends AbstractXMLObjectParser {
    public String getParserName() {
        return "flipflopTreeLikelihood";
    }

    public String getParserDescription() {
        return "Flip-flop likelihood with crypt division and an equilibrium MRCA, without an origin branch.";
    }

    public Class getReturnType() {
        return TreeLikelihood.class;
    }

    // Resolve the actual definition even when the site or substitution model is shared by idref.
    private static XMLObject definition(XMLObject parent, Object model) throws XMLParseException {
        for (int i = 0; i < parent.getChildCount(); i++) {
            if (parent.getChild(i) == model) {
                Object child = parent.getRawChild(i);
                if (child instanceof Reference) return ((Reference) child).getReferenceObject();
                if (child instanceof XMLObject) return (XMLObject) child;
            }
        }
        throw new XMLParseException("Cannot resolve flip-flop site or substitution model definition");
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {
        PatternList patterns = (PatternList) xo.getChild(PatternList.class);
        TreeModel tree = (TreeModel) xo.getChild(TreeModel.class);
        SiteModel site = (SiteModel) xo.getChild(SiteModel.class);
        FlipFlopErrorModel tips = (FlipFlopErrorModel) xo.getChild(FlipFlopErrorModel.class);
        BranchRateModel clock = (BranchRateModel) xo.getChild(BranchRateModel.class);
        if (!(patterns.getDataType() instanceof AFsequence) ||
                !(site.getSubstitutionModel() instanceof FlipFlopModel) ||
                patterns.getStateCount() != site.getSubstitutionModel().getDataType().getStateCount()) {
            throw new XMLParseException("Expected afalignment and flipflopModel with matching state counts");
        }
        if (tips.getPatternList() != null) {
            throw new XMLParseException("Each partition needs its own AFsequenceErrorModel");
        }
        if (clock instanceof CenancestorBranchRateModel || xo.hasAttribute(HEIGHT_RULES)) {
            throw new XMLParseException("Use an ordinary clock without heightRules or an origin branch");
        }
        // Also reject unexpected children in non-strict mode (including origin parameters).
        for (int i = 0; i < xo.getChildCount(); i++) {
            Object child = xo.getChild(i);
            if (child != patterns && child != tree && child != site && child != tips && child != clock) {
                throw new XMLParseException("Unexpected element in flipflopTreeLikelihood: " + xo.getChildName(i));
            }
        }
        XMLObject substitution = definition(xo, site).getChild("substitutionModel");
        if (substitution == null || definition(substitution, site.getSubstitutionModel()).hasChildNamed(FREQUENCIES)) {
            throw new XMLParseException("Use flipflopModel without frequencies so the rates determine equilibrium");
        }

        int states = patterns.getStateCount();
        LikelihoodCore core;
        String division = xo.getAttribute(DIVISION_MODEL, IDENTITY);
        switch (division) {
            case IDENTITY: core = new GeneralLikelihoodCore(states); break;
            case BUDDING: core = new BuddingCenancestorLikelihoodCore(states); break;
            case FISSION: core = new FissionCenancestorLikelihoodCore(states); break;
            case SPLIT: core = new SplitFissionCenancestorLikelihoodCore(states); break;
            default: throw new XMLParseException("Unknown divisionModel: " + division);
        }

        TreeLikelihood likelihood = new TreeLikelihood(patterns, tree, site, clock, tips,
                xo.getAttribute(USE_AMBIGUITIES, false), false, xo.getAttribute(STORE_PARTIALS, true),
                true, xo.getAttribute(FORCE_RESCALING, false), core);
        // Fission tables must be ready before the first two-child pruning operation.
        if (core instanceof CenancestorLikelihoodCore) {
            ((CenancestorLikelihoodCore) core).overridableInitialization();
        }
        return likelihood;
    }

    public XMLSyntaxRule[] getSyntaxRules() {
        return new XMLSyntaxRule[]{
                new ElementRule(PatternList.class), new ElementRule(TreeModel.class),
                new ElementRule(SiteModel.class), new ElementRule(FlipFlopErrorModel.class),
                new ElementRule(BranchRateModel.class, true),
                AttributeRule.newBooleanRule(USE_AMBIGUITIES, true),
                AttributeRule.newBooleanRule(STORE_PARTIALS, true),
                AttributeRule.newBooleanRule(FORCE_RESCALING, true),
                new StringAttributeRule(DIVISION_MODEL, "Crypt division model",
                        new String[]{IDENTITY, BUDDING, FISSION, SPLIT}, true)
        };
    }
}
