import ua.stetsenkoinna.petriobj.*;
import ua.stetsenkoinna.pnml.PnmlParser;

import java.io.File;
import java.util.ArrayList;

// Протокол подій одного прогону моделі тривалістю 100 с
// У протоколі для кожної події: момент часу, перехід, що спрацював (Event 'arr1' тощо),
// маркування позицій після виходу маркерів (Markers output) і після входу маркерів (Markers input).
public class Protocol {
    public static void main(String[] args) throws Exception {
        System.setProperty("java.util.logging.SimpleFormatter.format", "%5$s%n");

        PetriNet net = new PnmlParser().parse(new File(args[0]));

        StringBuilder names = new StringBuilder("Places: ");
        for (PetriP p : net.getListP()) names.append(p.getName()).append("  ");
        System.out.println(names);

        ArrayList<PetriSim> list = new ArrayList<>();
        list.add(new PetriSim(net));
        PetriObjModel m = new PetriObjModel(list);
        m.setIsProtokol(true);    // друкувати кожну подію
        m.setIsStatistics(false);
        m.go(100);                // тривалість прогону 100 с
    }
}
