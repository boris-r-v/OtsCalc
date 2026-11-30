import com.comsol.model.*;
import com.comsol.model.util.*;
import java.io.*;
import java.util.Locale;

/**
 * Exports U/I for the six-track 25 kV COMSOL model.
 *
 * Expected working directory:
 *   ac6.mph  - copy of "Отраб ОТС ПеремТок числен 6путн сетки _3.mph"
 *
 * The `_4` model has k_R_mps = 1/1. Keep it explicitly at 1 for
 * reproducibility; setting 1/1e9 (as in the older `_3` file) makes all MPS
 * almost open and breaks the comparison. The model also has
 * std1.useparam=on with an empty list; turn it off before running.
 *
 * Build:
 *   comsolcompile RunSixAc.java
 *
 * Run:
 *   comsolbatch -inputfile RunSixAc.class -nosave
 *
 * Outputs: six_tr0_nodes.csv ... six_tr5_mid.csv. Copy them to docs/comsol/.
 */
public class RunSixAc {
    static final String MODEL = "ac6.mph";

    public static void main(String[] args) throws Exception {
        Model model = ModelUtil.load("Model", MODEL);

        // Physical MPS resistances; see the note above.
        model.component("comp1").variable("var1").set("k_R_mps", "1");
        model.study("std1").feature("stat").set("useparam", "off");
        model.study("std1").run();

        export(model, 0, "six_tr0", "range(138,0.1,180)", 421, 138.0);
        export(model, 1, "six_tr1", "range(138,0.1,180)", 421, 138.0);
        export(model, 2, "six_tr2", "range(138,0.1,180)", 421, 138.0);
        export(model, 3, "six_tr3", "range(152.5,0.1,159.5)", 71, 152.5);
        export(model, 4, "six_tr4", "range(170.5,0.1,184.5)", 141, 170.5);
        export(model, 5, "six_tr5", "range(170.5,0.1,184.5)", 141, 170.5);
        System.out.println("done");
    }

    static void export(Model model, int t, String prefix, String points, int n, double x0)
            throws Exception {
        model.result().dataset("cpt1").set("pointx", points);
        String uName = "u" + t;
        String iName = "i" + t;
        double[] u = get(model, uName, n);
        double[] i = get(model, iName, n);
        write(prefix + "_nodes.csv", uName, iName, u, i, x0, 0.1);

        // n-1 midpoints.
        model.result().dataset("cpt1").set("pointx",
                "range(" + (x0 + 0.05) + ",0.1," + (x0 + 0.1 * (n - 1) - 0.05) + ")");
        double[] um = get(model, uName, n - 1);
        double[] im = get(model, iName, n - 1);
        write(prefix + "_mid.csv", uName, iName, um, im, x0 + 0.05, 0.1);
    }

    static double[] get(Model model, String name, int n) {
        model.result().numerical("pev3").setIndex("expr", "abs(" + name + ")", 0);
        double[][] vals = model.result().numerical("pev3").getReal();
        double[] out = new double[n];
        for (int j = 0; j < n; j++) out[j] = vals[j][0];
        return out;
    }

    static void write(String file, String un, String in, double[] u, double[] i,
                      double x0, double dx) throws Exception {
        PrintWriter pw = new PrintWriter(new OutputStreamWriter(
                new FileOutputStream(file), "UTF-8"));
        pw.println("x," + un + "," + in);
        for (int j = 0; j < u.length; j++) {
            pw.println(String.format(Locale.US, "%.6f,%.12g,%.12g",
                    x0 + dx * j, u[j], i[j]));
        }
        pw.close();
        System.out.println("wrote " + file);
    }
}
