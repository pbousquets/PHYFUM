package test.dr.evomodel.flipflop;

import dr.evolution.alignment.Patterns;
import dr.evolution.datatype.AFsequence;
import dr.evolution.io.NewickImporter;
import dr.evolution.util.Taxa;
import dr.evolution.util.Taxon;
import dr.evomodel.tree.TreeModel;
import dr.evomodel.treelikelihood.*;
import dr.evomodelxml.sitemodel.GammaSiteModelParser;
import dr.evomodelxml.substmodel.FlipFlopModelParser;
import dr.evomodelxml.treelikelihood.FlipFlopTreeLikelihoodParser;
import dr.inference.model.Parameter;
import dr.inference.model.ParameterParser;
import dr.xml.*;
import junit.framework.TestCase;
import java.io.StringReader;
import javax.xml.parsers.DocumentBuilderFactory;

public class TestFlipFlopTreeLikelihoodParser extends TestCase {
    private void register(XMLParser parser, String name, Object value) throws Exception {
        XMLObject xml = new XMLObject(DocumentBuilderFactory.newInstance().newDocumentBuilder()
                .newDocument().createElement(name));
        xml.setNativeObject(value);
        parser.getObjectStore().put(name, xml);
    }

    private TreeLikelihood parse(boolean inline, String attributes, String extra, String frequencies,
                                 boolean reuse) throws Exception {
        XMLParser parser = new XMLParser(false, true);
        parser.addXMLObjectParser(new ParameterParser());
        parser.addXMLObjectParser(new FlipFlopModelParser());
        parser.addXMLObjectParser(new GammaSiteModelParser());
        parser.addXMLObjectParser(new FlipFlopTreeLikelihoodParser());
        Taxa taxa = new Taxa();
        taxa.addTaxon(new Taxon("A"));
        taxa.addTaxon(new Taxon("B"));
        Patterns patterns = new Patterns(new AFsequence(6), taxa);
        patterns.addPattern(new int[]{20, 120});
        register(parser, "patterns", patterns);
        register(parser, "tree", new TreeModel(new NewickImporter("(A:1,B:1);").importTree(taxa)));
        register(parser, "tips", new FlipFlopErrorModel(taxa, new Taxa(), new Parameter.Default(2.0),
                new Parameter.Default(0.05), new Parameter.Default(0.95), new Parameter.Default(30.0)));
        String model = "<flipflopModel id='model'><patterns idref='patterns'/>"
                + "<stemCells><parameter value='2'/></stemCells><mu><parameter value='0.3'/></mu>"
                + "<gamma><parameter value='0.2'/></gamma><lambda><parameter value='0.7'/></lambda>"
                + frequencies + "</flipflopModel>";
        String site = "<siteModel id='site'><substitutionModel>"
                + (inline ? model : "<flipflopModel idref='model'/>") + "</substitutionModel></siteModel>";
        String likelihood = "<flipflopTreeLikelihood id='ll' " + attributes + ">"
                + "<patterns idref='patterns'/><tree idref='tree'/><tips idref='tips'/>"
                + (inline ? site : "<siteModel idref='site'/>") + extra + "</flipflopTreeLikelihood>";
        parser.parse(new StringReader("<beast>" + (inline ? "" : model + site) + likelihood
                + (reuse ? likelihood.replace("id='ll'", "id='second'") : "") + "</beast>"), false);
        return (TreeLikelihood) parser.getObjectStore().get("ll").getNativeObject();
    }

    public void testDivisionCores() throws Exception {
        String[] rules = {"", "identity", "budding", "fission", "split"};
        Class<?>[] cores = {GeneralLikelihoodCore.class, GeneralLikelihoodCore.class,
                BuddingCenancestorLikelihoodCore.class, FissionCenancestorLikelihoodCore.class,
                SplitFissionCenancestorLikelihoodCore.class};
        for (int i = 0; i < rules.length; i++) {
            String attr = i == 0 ? "" : "divisionModel='" + rules[i] + "'";
            TreeLikelihood ll = parse(i % 2 == 0, attr, "", "", false);
            assertEquals(TreeLikelihood.class, ll.getClass());
            assertEquals(cores[i], ll.getLikelihoodCore().getClass());
            assertTrue(Double.isFinite(ll.getLogLikelihood()));
        }
    }

    private void reject(boolean inline, String attr, String child, String frequencies,
                        boolean reuse, String expected) throws Exception {
        try {
            parse(inline, attr, child, frequencies, reuse);
            fail("Accepted " + expected);
        } catch (XMLParseException e) {
            assertTrue(e.getMessage(), e.getMessage().contains(expected));
        }
    }

    public void testInvalidInputs() throws Exception {
        for (boolean inline : new boolean[]{false, true}) {
            reject(inline, "", "", "<frequencies><parameter value='1'/></frequencies>", false, "frequencies");
        }
        reject(false, "divisionModel='other'", "", "", false, "divisionModel");
        reject(false, "heightRules='true'", "", "", false, "heightRules");
        reject(false, "", "<cenancestorBranch/>", "", false, "cenancestorBranch");
        reject(false, "", "<cenancestorHeight/>", "", false, "cenancestorHeight");
        reject(false, "", "<cenancestorFrequency/>", "", false, "cenancestorFrequency");
        reject(false, "", "", "", true, "partition");
    }
}
