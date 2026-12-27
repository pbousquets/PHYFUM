import dr.evolution.alignment.Patterns;
import dr.evolution.datatype.AFsequence;
import dr.evolution.io.NewickImporter;
import dr.evolution.tree.NodeRef;
import dr.evolution.util.Taxa;
import dr.evolution.util.Taxon;
import dr.evomodel.branchratemodel.StrictClockCenancestorBranchRates;
import dr.evomodel.sitemodel.GammaSiteModel;
import dr.evomodel.substmodel.FlipFlopModel;
import dr.evomodel.substmodel.FrequencyModel;
import dr.evomodel.substmodel.GeneralFrequencyModel;
import dr.evomodel.tree.TreeModel;
import dr.evomodel.treelikelihood.FlipFlopErrorModel;
import dr.evomodel.treelikelihood.ModelAveragingCenancestorLikelihoodCore;
import dr.evomodel.treelikelihood.ModelAveragingCenancestorTreeLikelihood;
import dr.inference.model.Likelihood;
import dr.inference.model.Model;
import dr.inference.model.Parameter;

import java.io.BufferedReader;
import java.io.File;
import java.io.InputStreamReader;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Set;
import java.util.logging.Level;
import java.util.logging.Logger;
import javax.xml.parsers.DocumentBuilderFactory;
import org.apache.commons.math.optimization.GoalType;
import org.apache.commons.math.optimization.SimpleScalarValueChecker;
import org.apache.commons.math.optimization.direct.NelderMead;
import org.w3c.dom.Document;
import org.w3c.dom.Element;
import org.w3c.dom.NodeList;

/** Conditional modes and posterior-draw replay for five-tip simulations. No MCMC is started. */
public final class DivisionModelProbe {
    private static final String CODES = "CBDS"; // PHYFUM's integer selector order
    private static final int TIPS = 5;
    private static final double ORIGIN = 45.0;
    private final TreeModel tree;
    private final Parameter lambda, selector;
    private final ModelAveragingCenancestorTreeLikelihood likelihood;
    private final double population;
    // Index 0 is lambda. The other entries follow TreeModel's internal node order.
    private final double[] start = new double[TIPS];
    private final int[] parent = new int[TIPS];
    private final int root;

    // Verify the actual parameter definition, ignoring idref elements.
    private static void checkValue(Document xml, String id, double expected) {
        NodeList parameters = xml.getElementsByTagName("parameter");
        for (int i = 0; i < parameters.getLength(); i++) {
            Element p = (Element) parameters.item(i);
            if (id.equals(p.getAttribute("id")) && Double.parseDouble(p.getAttribute("value")) == expected) return;
        }
        throw new IllegalArgumentException("Unexpected or missing " + id);
    }

    // Read the study alignment with the same AFsequence conversion used by PHYFUM.
    private static Patterns readPatterns(String file, AFsequence type, int size) throws Exception {
        DocumentBuilderFactory factory = DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
        Document xml = factory.newDocumentBuilder().parse(new File(file));
        checkValue(xml, "alignment.stemCells", size);
        checkValue(xml, "luca_height", ORIGIN);
        checkValue(xml, "clock.rate", 1);
        Element rates = (Element) xml.getElementsByTagName("flipflopModel").item(0);
        Element origin = (Element) xml.getElementsByTagName("flipflopCenancestorFrequency").item(0);
        Element like = (Element) xml.getElementsByTagName("cenancestorTreeLikelihood").item(0);
        if (!"false".equals(rates.getAttribute("normalize")) ||
            !"0.5".equals(origin.getAttribute("methylatedProportion")) ||
            !"true".equals(like.getAttribute("heightRules"))) {
            throw new IllegalArgumentException("Unexpected study model in " + file);
        }
        NodeList sequences = xml.getElementsByTagName("afsequence");
        if (sequences.getLength() != TIPS) throw new IllegalArgumentException("Expected five tips");
        Taxa taxa = new Taxa();
        Set<String> seen = new HashSet<>();
        int[][] states = new int[TIPS][];
        for (int i = 0; i < TIPS; i++) {
            Element seq = (Element) sequences.item(i);
            String name = ((Element)seq.getElementsByTagName("taxon").item(0)).getAttribute("idref");
            if (name.isEmpty() || !seen.add(name)) throw new IllegalArgumentException("Invalid taxon " + name);
            taxa.addTaxon(new Taxon(name));
            states[i] = new AFsequence(seq.getTextContent().trim()).getSequence();
            if (states[i].length == 0 || states[i].length != states[0].length)
                throw new IllegalArgumentException("Empty or unequal sequence lengths");
        }
        Patterns data = new Patterns(type, taxa);
        for (int j = 0; j < states[0].length; j++) {
            int[] pattern = new int[TIPS];
            for (int i = 0; i < TIPS; i++) pattern[i] = states[i][j];
            data.addPattern(pattern);
        }
        return data;
    }

    // Initialize from either a complete draw or a constructed summary state.
    private DivisionModelProbe(String[] row, AFsequence type, Patterns data, int size) throws Exception {
        tree = new TreeModel(new NewickImporter(row[2]).importTree(null));
        if (tree.getExternalNodeCount() != TIPS || tree.getInternalNodeCount() != TIPS - 1)
            throw new IllegalArgumentException("Expected a bifurcating tree with five tips");
        root = tree.getRoot().getNumber() - TIPS + 1;
        for (int i = 1; i < TIPS; i++) {
            NodeRef node = tree.getInternalNode(i - 1);
            start[i] = tree.getNodeHeight(node);
            parent[i] = tree.isRoot(node) ? 0 : tree.getParent(node).getNumber() - TIPS + 1;
        }
        start[0] = Double.parseDouble(row[4]);
        population = Double.parseDouble(row[10]);
        lambda = new Parameter.Default(start[0]);
        selector = new Parameter.Default((double)CODES.indexOf(row[11]));
        Parameter cells = new Parameter.Default((double)size);
        FlipFlopErrorModel errors = new FlipFlopErrorModel(null, null, cells,
                parameter(row[7]), parameter(row[8]), parameter(row[9]));
        int states = type.getStateCount();
        double[] pi = new double[states], ancestor = new double[states];
        Arrays.fill(pi, 1.0 / states);
        ancestor[0] = ancestor[states - 1] = 0.5;
        FlipFlopModel rates = new FlipFlopModel("ff", type, cells, parameter(row[6]), lambda,
                parameter(row[5]), false, false, new FrequencyModel(type, pi));
        likelihood = new ModelAveragingCenancestorTreeLikelihood(data, tree, new GammaSiteModel(rates),
                new StrictClockCenancestorBranchRates(new Parameter.Default(1.0)), errors,
                new Parameter.Default("luca_height", ORIGIN, 0.0, 100.0),
                new Parameter.Default("luca_branch", 1.0, 0.0, ORIGIN),
                new GeneralFrequencyModel(type, ancestor), selector, false, false, true, true, false, true);
    }

    // Convert a continuous input to a scalar BEAST parameter.
    private static Parameter parameter(String value) {
        return new Parameter.Default(Double.parseDouble(value));
    }

    // Compute the part of the log posterior that changes with model, lambda and node heights.
    private double score(double[] x) {
        if (x[0] <= 0 || !Double.isFinite(x[0])) return Double.NEGATIVE_INFINITY;
        for (int i = 1; i < TIPS; i++) {
            double upper = parent[i] == 0 ? ORIGIN : x[parent[i]];
            if (x[i] <= 0 || x[i] >= upper || !Double.isFinite(x[i])) return Double.NEGATIVE_INFINITY;
        }
        if (lambda.getParameterValue(0) != x[0]) lambda.setParameterValue(0, x[0]);
        for (int i = 1; i < TIPS; i++) tree.setNodeHeight(tree.getInternalNode(i - 1), x[i]);
        double[] t = Arrays.copyOfRange(x, 1, TIPS);
        Arrays.sort(t);
        // Constant population, five contemporaneous tips. Successive coalescent hazards
        // are 10, 6, 3, 1 divided by N. Lambda has a unit half-normal prior.
        double hazard = (4*t[0] + 3*t[1] + 2*t[2] + t[3]) / population;
        return likelihood.getLogLikelihood() - x[0]*x[0]/2 - hazard;
    }

    // Profile lambda and all internal heights, holding topology and nuisance parameters fixed.
    private double[] mode(char model) throws Exception {
        selector.setParameterValue(0, CODES.indexOf(model));
        NelderMead optimizer = new NelderMead();
        optimizer.setMaxEvaluations(1000);
        optimizer.setConvergenceChecker(new SimpleScalarValueChecker(1e-11, 1e-5));
        double[] steps = new double[TIPS];
        steps[0] = start[0] * 0.03;
        for (int i = 1; i < TIPS; i++) {
            double upper = parent[i] == 0 ? ORIGIN : start[parent[i]];
            steps[i] = Math.min((upper - start[i])*0.25, start[i]*0.035);
        }
        optimizer.setStartConfiguration(steps);
        // A finite penalty keeps the simplex convergence check defined outside the tree bounds.
        return optimizer.optimize(x -> Math.max(-1e100, score(x)), GoalType.MAXIMIZE, start.clone()).getPoint();
    }

    // Translate either the root or all internal heights. Include log(k) for the rate Jacobian.
    private double proposal(double[] src, double scale, double shift, boolean rootOnly) {
        double[] x = src.clone();
        x[0] *= scale;
        double dt = shift / Math.sqrt(src[0]*x[0]);
        for (int i = 1; i < TIPS; i++) if (!rootOnly || i == root) x[i] += dt;
        return score(x) + Math.log(scale);
    }

    // Evaluate both optimized directions or just the logged direction, with symmetric selection.
    private void compare(String[] row, boolean replay) throws Exception {
        String pair = row[3];
        double k = Double.parseDouble(row[12]), b = Double.parseDouble(row[13]);
        if (k <= 0 || !Double.isFinite(k) || !Double.isFinite(b) || !Double.isFinite(score(start)))
            throw new IllegalArgumentException("Invalid calibration or starting state");
        double initialLL = likelihood.getLogLikelihood();
        // Return the replayed log likelihood for the full audit before summarizing in R.
        if (replay && Math.abs(start[root] - Double.parseDouble(row[15])) > 1e-7)
            throw new IllegalArgumentException("Root mismatch for draw " + row[0]);
        double[][] modes = replay ? null : new double[][]{mode(pair.charAt(0)), mode(pair.charAt(1))};
        for (int j = 0; j < 2; j++) {
            char from = pair.charAt(j), to = pair.charAt(1-j);
            if (replay && from != row[11].charAt(0)) continue;
            double[] src = replay ? start : modes[j];
            double scale = j == 0 ? k : 1/k;
            double shift = j == 0 ? -b : b;
            selector.setParameterValue(0, CODES.indexOf(from));
            double base = score(src);
            selector.setParameterValue(0, CODES.indexOf(to));
            double bare = score(src);
            double rate = proposal(src, scale, 0, false);
            double rootRate = proposal(src, scale, shift, true);
            double times = proposal(src, 1, shift, false);
            double joint = proposal(src, scale, shift, false);
            if (!Double.isFinite(base) || !Double.isFinite(bare) || Math.abs(score(src)-bare) > 1e-6)
                throw new IllegalStateException("Failed to restore the reference score");
            StringBuilder out = new StringBuilder(row[0] + "\t" + from + "\t" + to + "\t" + initialLL);
            for (double v : src) out.append('\t').append(v);
            for (double v : new double[]{base, bare-base, rate-base, rootRate-base, times-base, joint-base})
                out.append('\t').append(v);
            System.out.println(out);
        }
    }

    // Mark one parental cell H and all others U. For a daughter containing j marked copies,
    // the probability that both sampled cells are marked is j(j-1)/(S(S-1)). Multiply
    // by S equivalent possible marked parents to recover the probability of sharing a parent.
    private static void checkCollision(int cells) {
        int states = (cells + 1) * (cells + 2) / 2;
        double[] identity = new double[states * states];
        for (int i = 0; i < states; i++) identity[i*states+i] = 1;
        double[] marked = new double[states], other = new double[states];
        Arrays.fill(other, 1);
        // With zero M cells, the state index is exactly the H count.
        for (int j = 0; j <= cells; j++) marked[j] = j*(j-1.0)/(cells*(cells-1.0));
        for (int code : new int[]{0, 2, 3}) {
            ModelAveragingCenancestorLikelihoodCore core = new ModelAveragingCenancestorLikelihoodCore(
                    states, new Parameter.Default((double)code));
            core.initialize(3, 1, 1, true);
            core.overridableInitialization();
            core.setNodePartials(0, marked);
            core.setNodePartials(1, other);
            core.createNodePartials(2);
            core.setNodeMatrix(0, 0, identity);
            core.setNodeMatrix(1, 0, identity);
            core.calculatePartials(0, 1, 2);
            double[] result = new double[states];
            core.getPartials(2, result);
            double expected = code == 0 ? 0 : code == 2 ? 1.0/(2*cells-1)
                    : (cells+cells%2)/(cells*(cells-1.0));
            if (!Double.isFinite(result[1]) || Math.abs(result[1]*cells - expected) > 1e-12)
                throw new IllegalStateException("Parent-sharing probability mismatch for " + CODES.charAt(code));
        }
    }

    // Average the number of divisions on an origin-to-tip path, including the root.
    private double meanDepth() {
        int total = 0;
        for (int tip = 0; tip < TIPS; tip++) {
            NodeRef node = tree.getExternalNode(tip);
            while (!tree.isRoot(node)) {
                total++;
                node = tree.getParent(node);
            }
        }
        return (double)total / TIPS;
    }

    // For the fixed-duration pair-survival calculation, the rate displacement is additive.
    // The inverse flips its sign on the same topology. The triangular Jacobian has unit determinant.
    private double pathProposal(double shift, double depth, double heightShift) {
        double[] x = start.clone();
        x[0] += depth * shift / ORIGIN;
        if (x[0] <= 0) return Double.NEGATIVE_INFINITY;
        double dt = heightShift / Math.sqrt(start[0]*x[0]);
        for (int i = 1; i < TIPS; i++) x[i] += dt;
        return score(x);
    }

    // Cross the proposed and six-cell multipliers with three height choices on the same draw.
    // The third height choice is estimated from independent target-size rate settings.
    private void compareSizes(String[] row) {
        String pair = row[3];
        boolean forward = pair.charAt(0) == row[11].charAt(0);
        char to = pair.charAt(forward ? 1 : 0);
        double[] k = {Double.parseDouble(row[12]), Double.parseDouble(row[16]), Double.parseDouble(row[18])};
        double[] b = {Double.parseDouble(row[13]), Double.parseDouble(row[17]), Double.parseDouble(row[19])};
        for (int i = 0; i < k.length; i++) {
            if (!(k[i] > 0) || !Double.isFinite(k[i]) || !Double.isFinite(b[i]))
                throw new IllegalArgumentException("Invalid size calibration");
            if (forward) b[i] = -b[i];
            else k[i] = 1/k[i];
        }
        double base = score(start), initialLL = likelihood.getLogLikelihood();
        double depth = meanDepth();
        if (!Double.isFinite(base) || Math.abs(start[root] - Double.parseDouble(row[15])) > 1e-7)
            throw new IllegalArgumentException("Invalid size test source " + row[0]);
        selector.setParameterValue(0, CODES.indexOf(to));
        double bare = score(start);
        StringBuilder out = new StringBuilder(row[0] + "\t" + row[11] + "\t" + to + "\t" + initialLL);
        for (double v : start) out.append('\t').append(v);
        out.append('\t').append(base).append('\t').append(depth).append('\t').append(bare-base);
        for (double height : b) {
            for (double scale : new double[]{1, k[1], k[0]})
                out.append('\t').append(proposal(start, scale, height, false)-base);
        }
        out.append('\t').append(proposal(start, k[2], b[2], false)-base);
        out.append('\t').append(pathProposal(b[0], depth, b[0])-base);
        out.append('\t').append(pathProposal(b[0], depth, b[2])-base);
        if (!Double.isFinite(bare) || Math.abs(score(start)-bare) > 1e-6)
            throw new IllegalStateException("Failed to restore destination score " + row[0]);
        System.out.println(out);
    }

    // Score a constructed same-model state on an archived alignment without optimizing it.
    private void scoreState(String index) {
        if (!Double.isFinite(score(start))) throw new IllegalArgumentException("Invalid state " + index);
        System.out.println(index + "\t" + likelihood.getLogLikelihood());
    }

    // This standalone process owns these registries. Drop references to each completed draw.
    private static void releaseDraw() {
        Model.FULL_MODEL_SET.clear();
        Model.CONNECTED_MODEL_SET.clear();
        Likelihood.FULL_LIKELIHOOD_SET.clear();
        Likelihood.CONNECTED_LIKELIHOOD_SET.clear();
        Parameter.FULL_PARAMETER_SET.clear();
        Parameter.CONNECTED_PARAMETER_SET.clear();
    }

    // Reuse the immutable alignment across consecutive draws, rebuilding the tree and model.
    public static void main(String[] args) throws Exception {
        Logger.getLogger("").setLevel(Level.SEVERE);
        boolean replay = args.length == 1 && args[0].equals("draw");
        boolean state = args.length == 1 && args[0].equals("state");
        boolean sizeTest = args.length == 1 && args[0].equals("size");
        String lastXML = null;
        Patterns patterns = null;
        AFsequence type = null;
        int size = 0;
        BufferedReader reader = new BufferedReader(new InputStreamReader(System.in));
        for (String line; (line = reader.readLine()) != null;) {
            String[] row = line.split("\t");
            // A draw with an explicit cell count can replay any of the six calibrated pairs.
            // Older draw files have 16 fields and were all generated at six cells.
            boolean sizedDraw = replay && row.length == 17;
            if ((!sizedDraw && row.length != (sizeTest ? 21 : state ? 12 : replay ? 16 : 14))
                    || row[11].length() != 1 || !CODES.contains(row[11])
                    || (!state && !(sizedDraw ? row[3].matches("CD|CS|CB|DS|DB|SB")
                                              : row[3].equals("CD") || row[3].equals("DS")))
                    || ((replay || sizeTest) && !row[3].contains(row[11])))
                throw new IllegalArgumentException("Unexpected probe input");
            int cells = sizeTest ? Integer.parseInt(row[20]) : sizedDraw ? Integer.parseInt(row[16]) : 6;
            if (sizeTest && size != cells) checkCollision(cells);
            if (!row[1].equals(lastXML) || size != cells) {
                size = cells;
                type = new AFsequence((size + 1) * (size + 2) / 2);
                patterns = readPatterns(row[1], type, size);
                lastXML = row[1];
            }
            DivisionModelProbe probe = new DivisionModelProbe(row, type, patterns, size);
            if (state) probe.scoreState(row[0]);
            else if (sizeTest) probe.compareSizes(row);
            else probe.compare(row, replay);
            releaseDraw();
        }
    }
}
