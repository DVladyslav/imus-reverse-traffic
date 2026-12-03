import ua.stetsenkoinna.petriobj.*;
import ua.stetsenkoinna.pnml.PnmlParser;

import java.io.File;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.Locale;

// Верифікація моделі реверсивного руху
public class Verification {

    static final double T_MOD = 1000000; // час моделювання, с
    static final int RUNS = 10;          // кількість прогонів для кожного варіанту
    static final Locale UA = Locale.forLanguageTag("uk-UA");

    static File model;
    static PrintWriter csv;

    public static void main(String[] args) throws Exception {
        model = new File(args[0]);
        File dir = model.getAbsoluteFile().getParentFile();

        csv = new PrintWriter(new File(dir, "table_5_2.csv"), "UTF-8");
        csv.print('\uFEFF');
        csv.println("№;a1, с;a2, с;τ, с;T_red, с;T_g1, с;T_g2, с;N1;N2;M(Q1);M(Q2);ρ1;ρ2;W1, с;W2, с;W, с");
        System.out.println("Table 5.2");

        //  №  a1  a2  τ  T_red T_g1 T_g2
        row(1, 12, 9,  2, 55,   40,  50);  // базові значення
        row(2, 12, 9,  2, 55,   60,  50);  // довше зелене 1
        row(3, 12, 9,  2, 55,   40,  70);  // довше зелене 2
        row(4, 24, 9,  2, 55,   40,  50);  // слабший потік 1
        row(5, 12, 18, 2, 55,   40,  50);  // слабший потік 2
        row(6, 12, 9,  1, 55,   40,  50);  // менший інтервал між стартами
        row(7, 12, 9,  2, 45,   40,  50);  // коротше червоне
        row(8, 12, 9,  2, 65,   40,  50);  // довше червоне
        row(9, 24, 18, 2, 55,   40,  50);  // обидва потоки слабші
        row(10, 12, 9, 2, 55,   60,  70);  // обидва зелені довші
        csv.close();

        csv = new PrintWriter(new File(dir, "check_5_3.csv"), "UTF-8");
        csv.print('\uFEFF');
        System.out.println("Check 5.3");
        greenShare();
        weakFlow();
        unstable();
        csv.close();

        System.out.println("Saved: table_5_2.csv, check_5_3.csv");
    }

    static void row(int no, double a1, double a2, double tau, double tRed, double tg1, double tg2) throws Exception {
        double sumN1 = 0, sumN2 = 0, sumQ1 = 0, sumQ2 = 0, sumRho1 = 0, sumRho2 = 0, sumW1 = 0, sumW2 = 0, sumW = 0;

        for (int r = 0; r < RUNS; r++) {
            PetriNet net = simulate(a1, a2, tau, tRed, tg1, tg2, T_MOD);

            double n1 = mark(net, "S1"), n2 = mark(net, "S2"); // кількість автомобілів, що розпочали рух
            double q1 = mean(net, "Q1"), q2 = mean(net, "Q2"); // середня довжина черги
            double w1 = q1 * T_MOD / n1;                        // формула (3.2)
            double w2 = q2 * T_MOD / n2;
            double w = (n1 * w1 + n2 * w2) / (n1 + n2);          // формула (1.3)

            sumN1 += n1; sumN2 += n2;
            sumQ1 += q1; sumQ2 += q2;
            sumRho1 += 1 - mean(net, "lane1"); // частка часу, коли смуга зайнята
            sumRho2 += 1 - mean(net, "lane2");
            sumW1 += w1; sumW2 += w2; sumW += w;
        }

        print(String.format(UA, "%d;%.0f;%.0f;%.0f;%.0f;%.0f;%.0f;%.0f;%.0f;%.2f;%.2f;%.3f;%.3f;%.1f;%.1f;%.1f",
                no, a1, a2, tau, tRed, tg1, tg2,
                sumN1 / RUNS, sumN2 / RUNS, sumQ1 / RUNS, sumQ2 / RUNS, sumRho1 / RUNS, sumRho2 / RUNS,
                sumW1 / RUNS, sumW2 / RUNS, sumW / RUNS));
    }

    // Частки часу зеленого і червоного світла та кількості автомобілів порівняно з теорією
    static void greenShare() throws Exception {
        double sumG1 = 0, sumG2 = 0, sumN1 = 0, sumN2 = 0;
        for (int r = 0; r < RUNS; r++) {
            PetriNet net = simulate(12, 9, 2, 55, 40, 50, T_MOD);
            sumG1 += mean(net, "G1");
            sumG2 += mean(net, "G2");
            sumN1 += mark(net, "S1");
            sumN2 += mark(net, "S2");
        }
        double g1 = sumG1 / RUNS, g2 = sumG2 / RUNS;
        double red = (1 - g1 - g2) / 2; // дві червоні фази однакової тривалості
        double n1 = sumN1 / RUNS, n2 = sumN2 / RUNS;
        double tc = 40 + 50 + 2 * 55;

        print("Частка зеленого 1;" + f(g1, 3) + ";теорія T_g1/T_c;" + f(40 / tc, 3));
        print("Частка зеленого 2;" + f(g2, 3) + ";теорія T_g2/T_c;" + f(50 / tc, 3));
        print("Частка червоного;" + f(red, 3) + ";теорія T_red/T_c;" + f(55 / tc, 3));
        print("N1;" + f(n1, 0) + ";теорія T_mod/a1;" + f(T_MOD / 12, 0) + ";відхилення, %;" + f(100 * Math.abs(n1 - T_MOD / 12) / (T_MOD / 12), 2));
        print("N2;" + f(n2, 0) + ";теорія T_mod/a2;" + f(T_MOD / 9, 0) + ";відхилення, %;" + f(100 * Math.abs(n2 - T_MOD / 9) / (T_MOD / 9), 2));
    }

    // Слабкий потік (a1 = a2 = 1000 с): порівняння з формулою (5.1) W_i = (T_c - T_gi)^2 / (2 T_c)
    static void weakFlow() throws Exception {
        double sumW1 = 0, sumW2 = 0;
        for (int r = 0; r < RUNS; r++) {
            PetriNet net = simulate(1000, 1000, 2, 55, 40, 50, T_MOD);
            sumW1 += mean(net, "Q1") * T_MOD / mark(net, "S1");
            sumW2 += mean(net, "Q2") * T_MOD / mark(net, "S2");
        }
        double tc = 200;
        print("Слабкий потік W1;" + f(sumW1 / RUNS, 1) + ";формула (5.1);" + f((tc - 40) * (tc - 40) / (2 * tc), 2));
        print("Слабкий потік W2;" + f(sumW2 / RUNS, 1) + ";формула (5.1);" + f((tc - 50) * (tc - 50) / (2 * tc), 2));
    }

    // Невиконана умова (2.2): T_g1 = 30 с, T_g2 = 45 с, різний час моделювання
    static void unstable() throws Exception {
        double[] times = {10000, 100000, 1000000};
        for (double t : times) {
            double sumW1 = 0, sumW2 = 0;
            for (int r = 0; r < RUNS; r++) {
                PetriNet net = simulate(12, 9, 2, 55, 30, 45, t);
                sumW1 += mean(net, "Q1") * t / mark(net, "S1");
                sumW2 += mean(net, "Q2") * t / mark(net, "S2");
            }
            print("30/45, T_mod = " + f(t, 0) + ";W1;" + f(sumW1 / RUNS, 1) + ";W2;" + f(sumW2 / RUNS, 1));
        }
    }

    // Один прогін моделі з заданими затримками переходів; повертає мережу після моделювання
    static PetriNet simulate(double a1, double a2, double tau, double tRed, double tg1, double tg2, double tMod) throws Exception {
        // завантажуємо мережу з файлу заново, щоб кожен прогін починався з M0
        PetriP.initNext(); PetriT.initNext(); ArcIn.initNext(); ArcOut.initNext();
        PetriNet net = new PnmlParser().parse(model);

        for (PetriT t : net.getListT()) {
            switch (t.getName()) {
                case "arr1" -> t.setParameter(a1);
                case "arr2" -> t.setParameter(a2);
                case "start1", "start2" -> t.setParameter(tau);
                case "red1", "red2" -> t.setParameter(tRed);
                case "green1" -> t.setParameter(tg1);
                case "green2" -> t.setParameter(tg2);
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

    // маркування позиції в кінці моделювання
    static double mark(PetriNet net, String name) {
        for (PetriP p : net.getListP()) if (p.getName().equals(name)) return p.getMark();
        throw new RuntimeException("No place " + name);
    }

    // середнє за часом маркування позиції
    static double mean(PetriNet net, String name) {
        for (PetriP p : net.getListP()) if (p.getName().equals(name)) return p.getMean();
        throw new RuntimeException("No place " + name);
    }

    static String f(double x, int digits) {
        return String.format(UA, "%." + digits + "f", x);
    }

    static void print(String line) {
        csv.println(line);
        System.out.println(line);
    }
}
