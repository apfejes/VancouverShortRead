package src.transcriptome_analysis.SNP_Detection;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;

/**
 * 
 * @author VSRAP
 * @version $Revision$
 */
public class CoverageAnalysis {

	private CoverageAnalysis() {}
	
	
	private static final int FIFTEEN = 15;
	private static final int TWENTYTWO = 22;
	private static final int cutoff = 5;
	private static final int min_mult = 5;
	private static Log_Buffer LB;
	
	private static String[] CHR = { "1", "2", "3", "4", "5", "6", "7", "8",
			"9", "10", "11", "12", "13", "14", "15", "16", "17", "18", "19",
			"20", "21", "22", "X", "Y", "M" };
	
	
	/**
	 * @param args
	 */
	public static void main(String[] args) {
		// TODO Auto-generated method stub

		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		
		
		String path1 = args[0];
		String path2 = args[1];
		String out_path = args[2];
		if (out_path.equals("") || path2.equals("") || path1.equals("")) {
			LB.error("No path was given. Fields requried: <path1> <path2> <output path>");
		}
		
		if (args.length > 3 && args[3].equals("R")) {
			String t = path1;
			path1 = path2;
			path2 = t;
		}
		

		
		if (!out_path.endsWith("/")) {
			out_path = out_path.concat("/");
		}
		if (!path1.endsWith("/")) {
			path1 = path1.concat("/");
		}
		if (!path2.endsWith("/")) {
			path2 = path2.concat("/");
		}
		String line = null;
	
		FileOut fg = new FileOut(LB, out_path + "Genes.up", false);
		LB.notice("writing out to :" + fg.get_filename());
		FileOut fe = new FileOut(LB, out_path + "Exons.up", false);
		LB.notice("writing out to :" + fe.get_filename());
		FileOut ft = new FileOut(LB, out_path + "Transcripts.up", false);
		LB.notice("writing out to :" + ft.get_filename());
		
		fg.writeln("Genes turned on in second sample (" + path2 + ") compared to first sample (" + path1 + ")");
		ft.writeln("Transcripts turned on in second sample (" + path2 + ") compared to first sample (" + path1 + ")");
		fe.writeln("Exons turned on in second sample (" + path2  + ") compared to first sample (" + path1 + ")");
		
		for (String s : CHR) {
			
			HashMap<String, Tuple<Integer, Integer>> exons = new HashMap<String, Tuple<Integer, Integer>>();
			HashMap<String, Tuple<Integer, Integer>> genes = new HashMap<String, Tuple<Integer, Integer>>();
			HashMap<String, Tuple<Integer, Integer>> trans = new HashMap<String, Tuple<Integer, Integer>>();
			
			LB.notice("Reading first file... (" + s + ".exons)");
			BufferedReader br = null;
			try {
				br = new BufferedReader(new FileReader(path1 + s + ".exons"));
			} catch (FileNotFoundException e) {
				LB.error("Can't open file " + path1 + s + ".exons");
				LB.die();
				
			}
			assert (br != null);
			
			try {
				while ((line = br.readLine()) != null) {
					String[] fields = line.split("\t");
					if (fields[1].endsWith("-exons")) { // the entry marked -exons is actually what falls in
														// the expressed portion of the gene.
						genes.put(fields[1] + "-" + fields[0], new Tuple<Integer, Integer>(Integer.valueOf(fields[2]), 0 ));
					} else if (fields[1].endsWith("-trans")) {
						trans.put(fields[1] + "-" + fields[0], new Tuple<Integer, Integer>(Integer.valueOf(fields[2]), 0 ));
					} else {
						exons.put(fields[1] + "-" + fields[0], new Tuple<Integer, Integer>(Integer.valueOf(fields[2]), 0 ));
					}
				}
			} catch (IOException ioe) {
				System.out.println("Error reading file1");
			}
			
			LB.notice("Reading second file... (" + s + ".exons)");
			try {
				br = new BufferedReader(new FileReader(path2 + s + ".exons"));
			} catch (FileNotFoundException e) {
				System.out.println("Can't open file " + path2 + s + ".exons");
				System.exit(0);
			}	
			
			try {
				while ((line = br.readLine()) != null) {
					String[] fields = line.split("\t");
					if (fields[1].endsWith("-exons")) { // the entry marked -exons is actually what falls in
														// the expressed portion of the gene.
						Tuple<Integer, Integer> t = genes.get(fields[1] + "-" + fields[0]);
						t.set_second(Integer.valueOf(fields[2]));
						genes.put(fields[1] + "-" + fields[0],t);
						
					} else if (fields[1].endsWith("-trans")) {
						Tuple<Integer, Integer> t = trans.get(fields[1] + "-" + fields[0]);
						t.set_second(Integer.valueOf(fields[2]));
						trans.put(fields[1] + "-" + fields[0],t);
					} else {
						Tuple<Integer, Integer> t = exons.get(fields[1] + "-" + fields[0]);
						t.set_second(Integer.valueOf(fields[2]));
						exons.put(fields[1] + "-" + fields[0],t);
					}
				}
			} catch (IOException ioe) {
				System.out.println("Error reading file1");
			}
			LB.notice("writing out gene/transcript/exon lists...");
			//genes
			
			Iterator<String> keys = genes.keySet().iterator();
			if (keys.hasNext()) {
				for (String k : new IterableIterator<String>(keys)) {
					Tuple<Integer, Integer> t = genes.get(k);
					if (t.get_first() < cutoff && t.get_second() > cutoff && t.get_second() > min_mult * t.get_first()) {
						fg.writeln(k.substring(k.length()-FIFTEEN) + "\t" +
								k.substring(0,k.length()-TWENTYTWO)+ "\t" 
								+ t.get_first() + "\t" + t.get_second()); 
					}
				}
			}
			
			
			
			
			keys = trans.keySet().iterator();
			if (keys.hasNext()) {
				for (String k : new IterableIterator<String>(keys)) {
					Tuple<Integer, Integer> t = trans.get(k);
					if (t.get_first() < cutoff && t.get_second() > cutoff && t.get_second() > min_mult * t.get_first()) {
						ft.writeln(k.substring(k.length()-FIFTEEN) + "\t" +
								k.substring(0,k.length()-TWENTYTWO)+ "\t" 
								+ t.get_first() + "\t" + t.get_second());
					}
				}
			}

			
			

			
			keys = exons.keySet().iterator();
			if (keys.hasNext()) {
				for (String k : new IterableIterator<String>(keys)) {
					Tuple<Integer, Integer> t = exons.get(k);
					if (t.get_first() < cutoff && t.get_second() > cutoff && t.get_second() > min_mult * t.get_first()) {
						fe.writeln(k.substring(k.length()-FIFTEEN) + "\t" +
								k.substring(0,k.length()-16)+ "\t" 
								+ t.get_first() + "\t" + t.get_second()); 
					}
				}
			}

			
			
		}
		fg.close();
		ft.close();
		fe.close();
		LB.close();
	}
		
		


}
