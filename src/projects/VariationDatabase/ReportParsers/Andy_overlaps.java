package src.projects.VariationDatabase.ReportParsers;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;

/**
 * Script to calculate overlaps between lists of ids
 * @author afejes
 * @version $Revision$
 */
public class Andy_overlaps {

	
	private Andy_overlaps() {}
	
	
	/**
	 * @param args
	 */
	public static void main(String[] args) {
		// TODO Auto-generated method stub
		Log_Buffer LB = null;
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		
		HashMap<Integer, ArrayList<String>> counts = new HashMap<Integer, ArrayList<String>>();
		
		int count_of_files = 0;
		
		String[] line = {"null","null"};
		for (String file: args) {
			LB.debug("processing " + file);
			FileIn f = new FileIn(LB,file,"", true);
			while ((line = f.get_next()) != null) {
				
//				LB.debug(line[0] + "\t" + line.toString());
				
				if (line[0].equalsIgnoreCase("") || line[0] == null ) {
	//				LB.notice("line is blank.");
					continue;
				}
				
				int id = Integer.valueOf(line[0]);
				ArrayList<String> t = null;
				if (counts.containsKey(id)) {
					t = counts.get(id);
				} else {
					t = new ArrayList<String>();
				}
				t.add(file);
				counts.put(id, t);				
			}
			count_of_files+=1;
		}
			
		Iterator<Integer> keys = counts.keySet().iterator();
		
		HashMap<Integer, ArrayList<Integer>> bycount = new HashMap<Integer, ArrayList<Integer>>();
		
		for (int k : new IterableIterator<Integer>(keys)) {
			ArrayList<String> t = counts.get(k);
			int c = t.size();
			ArrayList<Integer> bct = null;
			if (bycount.containsKey(c)) {
				bct = bycount.get(c); 
			} else {
				bct = new ArrayList<Integer>();
			}
			bct.add(k);
			bycount.put(c, bct);
		}		
		
		for (int i = count_of_files; i > 0; i--) {
			if (bycount.containsKey(i)) {
				ArrayList<Integer> t = bycount.get(i);
				LB.notice(t.size() + " SNPS in " + i + " libraries");
				FileOut fo = new FileOut(LB, "/home/afejes/AndyAML/" +i + ".snpids", false );
				for (Integer snpid: t) {
					fo.writeln(String.valueOf(snpid));
				}
				fo.close();
			}
		}
		

		
		
		LB.die();
	}

}
