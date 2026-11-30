import com.comsol.model.*;
import com.comsol.model.util.*;
import java.io.*;
import java.util.Locale;

/**
 * Runs one COMSOL 5.6 variant of the 25 kV AC model and exports node/midpoint
 * values of u0..u3 and i0..i3 to CSV.
 *
 * Expected working directory:
 *   ac.mph       - copy of "Отраб ОТС ПеремТок 2путн с ОП.mph"
 *   variant.txt  - with_op | without_op | with_op_kvzm_0_5
 *
 * Build:
 *   comsolcompile RunOneAc.java
 *
 * Run (one fresh COMSOL process per variant, otherwise the 450 MB model may
 * exceed the default batch heap):
 *   comsolbatch -inputfile RunOneAc.class -nosave
 *
 * The resulting CSVs are copied to docs/comsol/.
 */
public class RunOneAc {
    static final String DEFAULT_MODEL = "ac.mph";

    public static void main(String[] args) throws Exception {
        String modelPath = DEFAULT_MODEL;
        File modelFile = new File("model.txt");
        if (modelFile.exists()) {
            BufferedReader mr = new BufferedReader(new InputStreamReader(
                    new FileInputStream(modelFile), "UTF-8"));
            String m = mr.readLine();
            if (m != null && m.trim().length() > 0) modelPath = m.trim();
            mr.close();
        }

        String variant = "with_op";
        File variantFile = new File("variant.txt");
        if (variantFile.exists()) {
            BufferedReader br = new BufferedReader(new InputStreamReader(
                    new FileInputStream(variantFile), "UTF-8"));
            String line = br.readLine();
            if (line != null && line.trim().length() > 0) variant = line.trim();
            br.close();
        }

        boolean withOp = !variant.startsWith("without_op");
        double kvzm = variant.equals("with_op_kvzm_0_5") ? 0.5 : 1.0;
        System.out.println("=== variant " + variant + " ===");
        Model model = ModelUtil.load("Model", modelPath);
        model.param().set("k_vzm", Double.toString(kvzm));
        if (!withOp) {
            // Remove the return-wire conductors from the system.
            model.param().set("relRR_OP_same", "0");
            model.param().set("relRR_OP_differ", "0");
            model.param().set("relOP_OP", "0");
            model.physics("g2").active(false);
            model.physics("g3").active(false);
            // OP-to-rail MPS currents must not be injected into RR1/RR2.
            model.physics("g0").feature("flux5").active(false);
            model.physics("g1").feature("flux5").active(false);
            // Current variables for RR1/RR2 must not reference disabled u2/u3.
            model.component("comp1").variable("var4").set("i0",
                    "(u0x-Eks)*Y0+(u1x-Eks)*Y01");
            model.component("comp1").variable("var4").set("i1",
                    "(u0x-Eks)*Y01+(u1x-Eks)*Y1");
        }
        model.study("std1").run();
        export(model, variant + "_nodes.csv", withOp, "range(8,0.1,52)", 441, 8.0);
        export(model, variant + "_mid.csv", withOp, "range(8.05,0.1,51.95)", 440, 8.05);
        System.out.println("done " + variant);
    }

    static void export(Model model, String out, boolean withOp, String points, int n, double x0)
            throws Exception {
        model.result().dataset("cpt1").set("pointx", points);
        String[] names = withOp
                ? new String[] {"u0", "i0", "u1", "i1", "u2", "i2", "u3", "i3"}
                : new String[] {"u0", "i0", "u1", "i1"};
        String[] all = withOp
                ? new String[] {"u0", "i0", "u1", "i1", "u2", "i2", "u3", "i3"}
                : new String[] {"u0", "i0", "u1", "i1", "u0", "i0", "u1", "i1"};
        // pev3 has eight expressions; for the no-OP variant the unused
        // u2..i3 expressions must still be replaced by valid ones.
        for (int i = 0; i < all.length; i++) {
            model.result().numerical("pev3").setIndex("expr", "abs(" + all[i] + ")", i);
        }
        double[][] data = new double[n][names.length];
        for (int i = 0; i < names.length; i++) {
            model.result().numerical("pev3").setIndex("expr", "abs(" + names[i] + ")", 0);
            double[][] vals = model.result().numerical("pev3").getReal();
            for (int j = 0; j < n; j++) {
                data[j][i] = vals[j][0];
            }
        }
        PrintWriter pw = new PrintWriter(new OutputStreamWriter(
                new FileOutputStream(out), "UTF-8"));
        pw.print("x");
        for (int i = 0; i < names.length; i++) pw.print("," + names[i]);
        pw.println();
        for (int j = 0; j < n; j++) {
            pw.print(String.format(Locale.US, "%.6f", x0 + 0.1 * j));
            for (int i = 0; i < names.length; i++) {
                pw.print(String.format(Locale.US, ",%.12g", data[j][i]));
            }
            pw.println();
        }
        pw.close();
        System.out.println("wrote " + out);
    }
}
