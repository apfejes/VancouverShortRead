package src.projects.VariationDatabase.ReportParsers;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.ParseInput;
import src.lib.Utilities;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;


/**
 * This class parses gene lists, to create data for a visualization
 * @author afejes
 * @version $Revision: 3313 $
 */
public class GeneList {
	
	private GeneList() {}
	
	
	private static String path_lib;
	private static String[] samples;
	private static Log_Buffer LB;

	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_IN_PATH	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLES	[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		path_lib	=					pi.get(ParseInput.PARAM_IN_PATH		[ParseInput.FIELD_NAME]);
		samples		= 					pi.get(ParseInput.PARAM_SAMPLES		[ParseInput.FIELD_NAME]).split(",");
		if (!path_lib.endsWith(System.getProperty("file.separator"))) {
			path_lib = path_lib.concat(System.getProperty("file.separator")).trim();
		}
	}

	
	
	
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

		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
		HashMap<String, int[]> Genes = new HashMap<String, int[]>();
		
		int l = samples.length;
		
		for (int x = 0; x < l; x++) {

			FileIn fi = new FileIn(LB, path_lib + samples[x] + ".genes.sorted", "", false);
			LB.debug( path_lib + samples[x] + ".genes.sorted"); 
			String[] line = null;
			while ((line = fi.get_next()) != null) {
				if (!line[0].equals("")) { // ESCA-JAVA0049:
					int[] t = null;
					LB.debug("gene: " + line[0]);
					if (!Genes.containsKey(line[0])) {
						t = new int[l];
						for (int i : t) {
							t[i] = 0;
						}
					} else {
						t = Genes.get(line[0]);
						
					}
					LB.debug("before: " + Utilities.ArrayToString(t));
					
					t[x] = 1;
					LB.debug("after: " + Utilities.ArrayToString(t));
					Genes.put(line[0], t);
				} else {
					LB.error("blank line found - " + samples[x]);				
				}
			}
			fi.close();
		}

		
		
		FileOut fo = new FileOut(LB, path_lib + "summary.genes.threshold", false);		
		fo.writeln("\t" + Utilities.ArrayToString(samples));
		String[] keys = Genes.keySet().toArray(new String[Genes.size()]);
		Arrays.sort(keys);
		for (String k : keys) {
			int[] z = Genes.get(k);
			if (Utilities.ArraySum(z) > 1) {
				fo.writeln(k + "\t" + Utilities.ArrayToString(z));
			}
		}

		
		fo.close();
		LB.close();
	}
		
}
