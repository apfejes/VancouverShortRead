package src.projects.VariationDatabase.ReportParsers;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;

/**
 * Script to calculate overlaps between lists of ids
 * @author afejes
 * @version $Revision$
 */
public class RNA_edit_analysis {

	
	private RNA_edit_analysis() {}
	
	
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
		
		String[] line = {"null","null"};
		for (String file: args) {
			LB.debug("processing " + file);
			FileIn f = new FileIn(LB,file,"\t",true);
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
				t.add(line[1]);
				counts.put(id, t);				
			}
		}

		HashMap<Integer, ArrayList<Integer>> by_freq = new HashMap<Integer, ArrayList<Integer>>();
		
		
		Iterator<Integer> keys = counts.keySet().iterator();		
		for (int k : new IterableIterator<Integer>(keys)) {
			ArrayList<String> t = counts.get(k);
			boolean normal = false;
			int l = t.size();
			for (String s : t) {
				if (s.equalsIgnoreCase("1311") ||
						s.equalsIgnoreCase("1312") ||
						s.equalsIgnoreCase("1313") ||
						s.equalsIgnoreCase("1314") ||
						s.equalsIgnoreCase("1315") ||
						s.equalsIgnoreCase("1316") ||
						s.equalsIgnoreCase("1329") ||
						s.equalsIgnoreCase("1384")) {		//normal libraries
					//throw away those that have a normal:
					normal = true;
				}
			}
			if (!normal) {
		//		LB.notice(k + "\t" + Utilities.ArrayListToString(t));

				ArrayList<Integer> z = null;
				if (by_freq.containsKey(l)) {
					z = by_freq.get(l); 
				} else {
					z = new ArrayList<Integer>();
				}
				z.add(k);
				by_freq.put(l, z);
				//do something with it.
			}
		}
		
		
		Integer[] sizes = by_freq.keySet().toArray(new Integer[by_freq.size()]);
		Arrays.sort(sizes);
		for (int i : sizes) {
			ArrayList<Integer> k = by_freq.get(i);
			LB.notice("Size: " + i + "\t(" + k.size() + " snvs)");
			
			for (Integer j : k) {
				LB.display(j.toString() /*+ "\t" + Utilities.ArrayListToString(counts.get(j))*/);	
			}
		}
		LB.close();
	}

}
