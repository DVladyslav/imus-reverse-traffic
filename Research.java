import ua.stetsenkoinna.petriobj.*;
import ua.stetsenkoinna.pnml.PnmlParser;
import org.apache.commons.math3.distribution.FDistribution;
import org.apache.commons.math3.distribution.TDistribution;

import java.io.File;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.Locale;

// Дослідження моделі реверсивного руху
public class Research {

    // ---------- параметри дослідження ----------
    static final double A1 = 12, A2 = 9, TAU = 2, T_RED = 55; // задані умовою
    static final double START_G1 = 44, START_G2 = 56;         // початкова точка
    static final double DELTA = 2;                            // інтервал варіювання обох факторів, с
    static final double STEP = 2 * DELTA;                     // крок базового фактора, с (більший за інтервал варіювання Δ)
    static final double T_MOD = 1000000;                      // тривалість прогону, с
    static final double EPS = 0.5;                            // точність вимірювання W, с
    static final double BETA = 0.95;                          // довірча ймовірність
    static final double ALPHA = 0.05;                         // рівень значущості критеріїв
    static final int PILOT_RUNS = 50;                         // кількість пробних прогонів
    static final int N = 4;                                   // кількість експериментів у плані
    static final int MAX_PLANS = 6;                           
    static final int MAX_TRIALS = 10;                         

    static final Locale UA = Locale.forLanguageTag("uk-UA");
    static File model;
    static int p;                // кількість прогонів в одному експерименті
    static PrintWriter runsCsv;  // усі прогони

    public static void main(String[] args) throws Exception {
        model = new File(args[0]);
        File dir = model.getAbsoluteFile().getParentFile();

        pilot(new File(dir, "6_1_pilot.csv"));
        transient_(new File(dir, "6_2_transient.csv"));

        runsCsv = csv(new File(dir, "6_5_runs.csv"));
        runsCsv.println("Етап;T_g1, с;T_g2, с;Прогін;W, с");
        PrintWriter plans = csv(new File(dir, "6_3_plans.csv"));
        PrintWriter descent = csv(new File(dir, "6_4_descent.csv"));

        double c1 = START_G1, c2 = START_G2;
        for (int k = 1; k <= MAX_PLANS; k++) {
            double[] x1 = {-1, 1, -1, 1};
            double[] x2 = {-1, -1, 1, 1};
            double[] y = new double[N];   
            double[] d = new double[N];  
            for (int j = 0; j < N; j++) {
                double[] w = experiment("план " + k, c1 + x1[j] * DELTA, c2 + x2[j] * DELTA);
                y[j] = mean(w);
                d[j] = variance(w, y[j]);
            }
            double yCenter = mean(experiment("план " + k + ", центр", c1, c2));

            double b0 = 0, b1 = 0, b2 = 0, b12 = 0;
            for (int j = 0; j < N; j++) {
                b0 += y[j] / N;
                b1 += y[j] * x1[j] / N;
                b2 += y[j] * x2[j] / N;
                b12 += y[j] * x1[j] * x2[j] / N;
            }
            double[] b = {b0, b1, b2, b12};

            double dSum = 0, dMax = 0;
            for (double v : d) { dSum += v; dMax = Math.max(dMax, v); }
            double g = dMax / dSum;
            double gCr = cochranCritical(N, p - 1);
            double dMean = dSum / N;

            int df = N * (p - 1);
            double tCr = studentCritical(df);
            double[] t = new double[4];
            boolean[] sig = new boolean[4];
            int L = 0;
            for (int i = 0; i < 4; i++) {
                t[i] = Math.abs(b[i]) * Math.sqrt(N * p / dMean);
                sig[i] = t[i] > tCr;
                if (sig[i]) L++;
            }

            double dAd = Double.NaN, f = Double.NaN, fCr = Double.NaN;
            if (L < 4) {
                double sum = 0;
                for (int j = 0; j < N; j++) {
                    double yReg = (sig[0] ? b0 : 0) + (sig[1] ? b1 * x1[j] : 0)
                            + (sig[2] ? b2 * x2[j] : 0) + (sig[3] ? b12 * x1[j] * x2[j] : 0);
                    sum += (y[j] - yReg) * (y[j] - yReg);
                }
                dAd = sum / (N - L);
                f = dAd / dMean;
                if (f >= 1) fCr = fisherCritical(N - L, df);
            }

            plans.println("План " + k);
            plans.println("Центр плану;T_g1 = " + f(c1, 0) + " с;T_g2 = " + f(c2, 0) + " с");
            plans.println("Інтервал варіювання;Δ = " + f(DELTA, 0) + " с");
            plans.println("Кількість прогонів у точці;p = " + p);
            plans.println();
            plans.println("Матриця планування і результати експериментів");
            plans.println("№;x0;x1;x2;x1x2;T_g1, с;T_g2, с;y, с;D");
            for (int j = 0; j < N; j++) {
                plans.println((j + 1) + ";+1;" + sign(x1[j]) + ";" + sign(x2[j]) + ";" + sign(x1[j] * x2[j]) + ";"
                        + f(c1 + x1[j] * DELTA, 0) + ";" + f(c2 + x2[j] * DELTA, 0) + ";" + f(y[j], 2) + ";" + f(d[j], 3));
            }
            plans.println();
            plans.println("W у центрі плану (для спуску);T_g1 = " + f(c1, 0) + " с;T_g2 = " + f(c2, 0) + " с;" + f(yCenter, 2));
            plans.println();
            plans.println("Коефіцієнти рівняння регресії");
            plans.println(";b0;b1;b2;b12");
            plans.println("Значення;" + f(b0, 3) + ";" + f(b1, 3) + ";" + f(b2, 3) + ";" + f(b12, 3));
            plans.println("t;" + f(t[0], 2) + ";" + f(t[1], 2) + ";" + f(t[2], 2) + ";" + f(t[3], 2));
            plans.println("Значущий;" + yes(sig[0]) + ";" + yes(sig[1]) + ";" + yes(sig[2]) + ";" + yes(sig[3]));
            plans.println();
            plans.println("Відтворюваність (критерій Кохрена)");
            plans.println("G;" + f(g, 3) + ";G_кр;" + f(gCr, 3) + ";ступені вільності m = p - 1;" + (p - 1)
                    + ";відтворюваний;" + yes(g < gCr));
            plans.println();
            plans.println("Значущість коефіцієнтів (критерій Стьюдента)");
            plans.println("Середня дисперсія D;" + f(dMean, 4) + ";t_кр;" + f(tCr, 3) + ";ступені вільності N(p - 1);" + df
                    + ";кількість значущих L;" + L);
            plans.println();
            plans.println("Адекватність (критерій Фішера)");
            if (L == 4) {
                plans.println("не потрібна: усі коефіцієнти значущі");
            } else if (f < 1) {
                plans.println("D_ад;" + f(dAd, 4) + ";F;" + f(f, 3) + ";F < 1;адекватне;так");
            } else {
                plans.println("D_ад;" + f(dAd, 4) + ";F;" + f(f, 3) + ";F_кр;" + f(fCr, 3)
                        + ";ступені вільності N - L, N(p - 1);" + (N - L) + "; " + df + ";адекватне;" + yes(f < fCr));
            }
            plans.println();
            plans.println();
            plans.flush();
            System.out.printf(Locale.US, "Plan %d at (%.0f; %.0f): y = %.2f %.2f %.2f %.2f, center %.2f%n", k, c1, c2, y[0], y[1], y[2], y[3], yCenter);
            System.out.printf(Locale.US, "  b = %.3f %.3f %.3f %.3f | G = %.3f (G_cr = %.3f) | t = %.2f %.2f %.2f %.2f (t_cr = %.3f) | F = %.3f%n",
                    b0, b1, b2, b12, g, gCr, t[0], t[1], t[2], t[3], tCr, f);

            descent.println("План " + k + " (центр " + f(c1, 0) + "; " + f(c2, 0) + ")");
            descent.println(";T_g1;T_g2");
            descent.println("b_i;" + f(b1, 3) + ";" + f(b2, 3));
            descent.println("Значущий;" + yes(sig[1]) + ";" + yes(sig[2]));

            if (!sig[1] && !sig[2]) {
                descent.println("Висновок;b1 і b2 незначущі: оптимум у центрі плану;" + f(c1, 0) + ";" + f(c2, 0) + ";W = " + f(yCenter, 2));
                System.out.println("  b1 and b2 are not significant: optimum reached");
                break;
            }

            double e1 = sig[1] ? b1 * DELTA : 0, e2 = sig[2] ? b2 * DELTA : 0;
            double eBase = Math.max(Math.abs(e1), Math.abs(e2));
            double r1 = -STEP * e1 / eBase, r2 = -STEP * e2 / eBase;
            double s1 = roundEven(r1), s2 = roundEven(r2);
            descent.println("b_i·Δ_i;" + f(e1, 3) + ";" + f(e2, 3));
            descent.println("δ_i;" + f(r1, 2) + ";" + f(r2, 2));
            descent.println("δ_i (округлено);" + f(s1, 0) + ";" + f(s2, 0));
            descent.println();
            descent.println(";T_g1, с;T_g2, с;W, с");
            descent.println("Центр плану;" + f(c1, 0) + ";" + f(c2, 0) + ";" + f(yCenter, 2));

            double best1 = c1, best2 = c2, bestY = yCenter;
            for (int m = 1; m <= MAX_TRIALS; m++) {
                double g1 = c1 + m * s1, g2 = c2 + m * s2;
                if (!stable(g1, g2)) {
                    descent.println("Пробний експеримент " + m + ";" + f(g1, 0) + ";" + f(g2, 0) + ";умова (2.2) не виконана");
                    break;
                }
                double w = mean(experiment("план " + k + ", крок " + m, g1, g2));
                descent.println("Пробний експеримент " + m + ";" + f(g1, 0) + ";" + f(g2, 0) + ";" + f(w, 2));
                System.out.printf(Locale.US, "  step %d: (%.0f; %.0f) W = %.2f%n", m, g1, g2, w);
                if (w < bestY) { bestY = w; best1 = g1; best2 = g2; } else break;
            }

            if (best1 == c1 && best2 == c2) {
                descent.println("Висновок;найкраща точка збігається з центром плану: оптимум;" + f(c1, 0) + ";" + f(c2, 0) + ";W = " + f(yCenter, 2));
                System.out.println("  best point is the center: optimum reached");
                break;
            }
            descent.println("Висновок;найкраща точка - центр наступного плану;" + f(best1, 0) + ";" + f(best2, 0) + ";W = " + f(bestY, 2));
            descent.println();
            descent.flush();
            c1 = best1;
            c2 = best2;
        }
        plans.close();
        descent.close();
        runsCsv.close();
        System.out.println("Saved: 6_1_pilot.csv, 6_2_transient.csv, 6_3_plans.csv, 6_4_descent.csv, 6_5_runs.csv");
    }

    static void pilot(File file) throws Exception {
        double[] w = new double[PILOT_RUNS];
        PrintWriter out = csv(file);
        out.println("Прогін;W, с");
        for (int r = 0; r < PILOT_RUNS; r++) {
            w[r] = waiting(simulate(START_G1, START_G2, T_MOD), T_MOD);
            out.println((r + 1) + ";" + f(w[r], 3));
        }
        double m = mean(w), d = variance(w, m);
        double pCheb = d / (EPS * EPS * (1 - BETA));
        p = (int) Math.ceil(pCheb);
        out.println();
        out.println("Середнє W, с;" + f(m, 3));
        out.println("Дисперсія σ²;" + f(d, 4));
        out.println("σ, с;" + f(Math.sqrt(d), 4));
        out.println("ε, с;" + f(EPS, 2));
        out.println("β;" + f(BETA, 2));
        out.println("p за Чебишевим;" + f(pCheb, 2));
        out.println("Прийнято p;" + p);
        out.close();
        System.out.printf(Locale.US, "Pilot: W = %.3f, D = %.4f, p(Chebyshev) = %.2f -> p = %d%n", m, d, pCheb, p);
    }

    static void transient_(File file) throws Exception {
        double[] times = {500, 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000, 1000000};
        PrintWriter out = csv(file);
        out.println("T, с;W (серія 1), с;W (серія 2), с;W (серія 3), с");
        for (double t : times) {
            StringBuilder line = new StringBuilder(f(t, 0));
            for (int s = 0; s < 3; s++) line.append(";").append(f(waiting(simulate(START_G1, START_G2, t), t), 2));
            out.println(line);
        }
        out.close();
        System.out.println("Run duration: done");
    }

    static double[] experiment(String stage, double g1, double g2) throws Exception {
        double[] w = new double[p];
        for (int r = 0; r < p; r++) {
            w[r] = waiting(simulate(g1, g2, T_MOD), T_MOD);
            runsCsv.println(stage + ";" + f(g1, 0) + ";" + f(g2, 0) + ";" + (r + 1) + ";" + f(w[r], 3));
        }
        return w;
    }

    // Умова (2.2) для обох напрямків
    static boolean stable(double g1, double g2) {
        double tc = g1 + g2 + 2 * T_RED;
        return g1 / TAU > tc / A1 && g2 / TAU > tc / A2;
    }

    static double waiting(PetriNet net, double tMod) {
        return (meanMark(net, "Q1") + meanMark(net, "Q2")) * tMod / (mark(net, "S1") + mark(net, "S2"));
    }

    // Один прогін моделі
    static PetriNet simulate(double g1, double g2, double tMod) throws Exception {
        PetriP.initNext(); PetriT.initNext(); ArcIn.initNext(); ArcOut.initNext();
        PetriNet net = new PnmlParser().parse(model);
        for (PetriT t : net.getListT()) {
            switch (t.getName()) {
                case "arr1" -> t.setParameter(A1);
                case "arr2" -> t.setParameter(A2);
                case "start1", "start2" -> t.setParameter(TAU);
                case "red1", "red2" -> t.setParameter(T_RED);
                case "green1" -> t.setParameter(g1);
                case "green2" -> t.setParameter(g2);
            }
        }
        ArrayList<PetriSim> list = new ArrayList<>();
        list.add(new PetriSim(net));
        PetriObjModel m = new PetriObjModel(list);
        m.setIsProtokol(false);
        m.setIsStatistics(true);
        m.go(tMod);
        return net;
    }


    static double studentCritical(int df) {
        return new TDistribution(df).inverseCumulativeProbability(1 - ALPHA / 2);
    }

    static double cochranCritical(int n, int m) {
        double fq = new FDistribution(m, (n - 1) * m).inverseCumulativeProbability(1 - ALPHA / n);
        return 1 / (1 + (n - 1) / fq);
    }

    static double fisherCritical(int df1, int df2) {
        return new FDistribution(df1, df2).inverseCumulativeProbability(1 - ALPHA);
    }


    static double roundEven(double x) { return 2 * Math.round(x / 2); } 

    static double mean(double[] a) { double s = 0; for (double v : a) s += v; return s / a.length; }

    static double variance(double[] a, double m) { double s = 0; for (double v : a) s += (v - m) * (v - m); return s / (a.length - 1); }

    static double mark(PetriNet net, String name) {
        for (PetriP pl : net.getListP()) if (pl.getName().equals(name)) return pl.getMark();
        throw new RuntimeException("No place " + name);
    }

    static double meanMark(PetriNet net, String name) {
        for (PetriP pl : net.getListP()) if (pl.getName().equals(name)) return pl.getMean();
        throw new RuntimeException("No place " + name);
    }

    static PrintWriter csv(File file) throws Exception {
        PrintWriter w = new PrintWriter(file, "UTF-8");
        w.print('\uFEFF');
        return w;
    }

    static String f(double x, int digits) { return String.format(UA, "%." + digits + "f", x); }

    static String sign(double x) { return x > 0 ? "+1" : "-1"; }

    static String yes(boolean b) { return b ? "так" : "ні"; }
}