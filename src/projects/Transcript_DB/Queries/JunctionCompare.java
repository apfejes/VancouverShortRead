package src.projects.Transcript_DB.Queries;

import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.FDR.ApplyCompare;
import src.lib.FDR.HyperbolicControl;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.PeakPairIdx;
import src.projects.VariationDatabase.libs.PSQLroutines;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.findPeaks.objects.Compare;

/** 
 * Script created to process information stored inthe Junction database - performing compares. 
 * @author afejes
 * @version $Revision: 2929 $
 */
public class JunctionCompare {
	
	private static Log_Buffer LB = null;

	private static final String ALPHA_PARAM = "alpha";
	private static final String LIBRARY_PARAM = "library";
	/** String Parameter for log transformation	 */
	public static final String LOG_TRANSF_PARAM = "log_transform";
	
	private static String outputPath;
	private static String psql_file;
	private static String[] library;
	private static float alpha;
	private static boolean log_transform;


	private JunctionCompare() {}
	
	/**
	 * Processing command line arguments for program.
	 * 
	 * @param Variables
	 *            Command line arguments: input path, output path, Species,
	 *            Chromosome(s), min indel percent, min indel observed.
	 */
	private static void parseInput(HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);

		if (Variables.containsKey("help")) {
			usage();
		}

		
		if (Variables.containsKey("psql")) {
			CommandLine.test_parameter_count(LB, "psql", Variables.get("psql"), 1);
			psql_file = Variables.get("psql");
			LB.notice(" * PSQL config file  : " + psql_file);
		} else {
			LB.error("Must specify psql config file with the -psql flag");
			usage();
		}

		if (Variables.containsKey(LIBRARY_PARAM)) {
			CommandLine.test_parameter_count(LB, LIBRARY_PARAM, Variables.get(LIBRARY_PARAM), 2);
			library = Variables.get(LIBRARY_PARAM).split(",");
			if (library.length != 2 ) {
				LB.error("Must specify the name of two libraries with the -" + LIBRARY_PARAM + " flag");
				usage();
			}
			LB.notice(" * Libraries         : " + library[0] + ", " + library[1]);
		} else {
			LB.error("Must specify the name of two libraries with the -" + LIBRARY_PARAM + " flag");
			usage();
		}	
		
		if (Variables.containsKey("output_path")) {		
			CommandLine.test_parameter_count(LB, "output_path", Variables.get("output_path"), 1);
			outputPath = Variables.get("output_path");
			if (!outputPath.endsWith(System.getProperty("file.separator"))) {
				outputPath = outputPath.concat(System.getProperty("file.separator"));
			}
		} else {
			LB.error("An output_path directory must be supplied with the -output_path flag" );
			usage();
		}	

		
		if (Variables.containsKey(ALPHA_PARAM)) {	// parameter for confidence interval
			CommandLine.test_parameter_count(LB, ALPHA_PARAM, Variables.get(ALPHA_PARAM), 1);
			alpha = Float.valueOf(Variables.get(ALPHA_PARAM));
		} else {
			alpha = 0.05f;
		}
	
		if (Variables.containsKey(LOG_TRANSF_PARAM)) { 
			log_transform = true;
			LB.notice(" * Peak ht transform    : " + log_transform);
		} else {
			log_transform = false;
		}
		
		
		
		/*remove standard ht entries. Then process whatever is left with a warning:*/

		Variables.remove("psql");	
		Variables.remove("output_path");
		Variables.remove(ALPHA_PARAM);
		Variables.remove(LIBRARY_PARAM);
		Variables.remove(LOG_TRANSF_PARAM);
		
		Iterator<String> keys = Variables.keySet().iterator();
		if (keys.hasNext()) {
			LB.error("Could not process the following flags:");
			for (String k : new IterableIterator<String>(keys)) {
				LB.error("  * " + k);
			}
			LB.die();
		}
	}

	private static void usage() {
		LB.notice("This program requires the following parameters:");
		LB.notice(" -psql          | <String> | The location of the psql configuration file to use.");
		LB.notice(" -output        | <String> | provide a valid path for the output.");
		LB.notice(" -name          | <String> | Provides an identifier at the start of each file name.");
		LB.die();
	}

	private static void getJunctionReads(PSQLroutines pr, int library_id1, int library_id2, boolean hyperbolic) {

		String q1 = "SELECT chromosome, start_position, end_position, coalesce(o1.read_count,0), coalesce(o2.read_count,0) " + 
				"FROM junctions AS j " +
				"LEFT JOIN junction_observations as o1 on " +
					"(j.junction_id = o1.junction_id and o1.library_id = " + library_id1 + ") " +
				"LEFT JOIN junction_observations as o2 on " +
					"(j.junction_id = o2.junction_id and o2.library_id = " + library_id2 + ")" ;		
		LB.notice(q1);
		ResultSet r1 = pr.select_statement(q1);
		
		
		ArrayList<PeakPairIdx> pairs = new ArrayList<PeakPairIdx>();
		ArrayList<String> pairKeys = new ArrayList<String>();
		//HashMap<Integer,String> pair_key = new HashMap<Integer,String>();
		int c = 0;
		while (PSQLutils.do_next(r1)) {
			String key = PSQLutils.get_field_String(r1,"chromosome") + ":" + 
						 PSQLutils.get_field_Integer(r1,"start_position") + ":" + 
						 PSQLutils.get_field_String(r1,"end_position"); 
			
			int v1 = PSQLutils.get_field_Integer(r1, 4);
			int v2 = PSQLutils.get_field_Integer(r1, 5);
			
			pairs.add(new PeakPairIdx(c, c, v1, v2));
			pairKeys.add(key);
			c+=1;
		}
		PSQLutils.close_resultset(r1);
		
		//convert To arrays:
		
		PeakPairIdx[] arrayPairs = pairs.toArray(new PeakPairIdx[pairs.size()]);
		String[] arrayPairKey = pairKeys.toArray(new String[pairKeys.size()]);
		
		Compare comp = null;
		if (!hyperbolic) {
			ApplyCompare ac = new ApplyCompare(LB, arrayPairs, outputPath + library[0] + "_" + library[1], 
				0 /*minimum*/, alpha, log_transform, 0);
			comp =  ac.get_compare();
		} else {
			HyperbolicControl ic = new HyperbolicControl(LB, arrayPairs,
				outputPath + library[0] + "_" + library[1], alpha, log_transform, true);
			comp = ic.get_compare();
		}
		
		PeakPairIdx[] filteredPairs = comp.get_array();

		for (PeakPairIdx ppi : filteredPairs) {
			LB.notice(arrayPairKey[ppi.get_pk_idx_1()] + "\t" +  ppi.get_height_1() + "\t" + ppi.get_height_2());
		}

	}
	
	/*private static String getLibraryName(PSQLroutines pr, int libraryId) {
		String q = "SELECT name from library where library_id = " + libraryId;
		ResultSet r = pr.select_statement(q);
		PSQLutils.do_next(r);
		return PSQLutils.get_field_String (r,"name");
	}*/
	
	private static int get_library_id(PSQLroutines pr, String name) {
			String q = "SELECT library_id from library where name = '" + name + "'";
			ResultSet r = pr.select_statement(q);
			PSQLutils.do_next(r);
			return PSQLutils.get_field_Integer (r, 1);
		}
	
	/**
	 * Main function for processing Transcriptome data.
	 * 
	 * @param args
	 */
	public static void main(String[] args) {

		LB = Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: ignore adding system out to printstream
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
		parseInput(Variables);									//interprets command line args.

		LB.addLogFile(outputPath + library[0] + "_" + library[1] + ".log");
		new CurrentVersion(LB);
		LB.Version("Junction Compare", "$Revision: 2929 $");
		PSQLroutines pr = new PSQLroutines(LB, psql_file, "TranscriptDb");
		
		//TODO: make this a input variable
		boolean hyperbolic = true;
		
		
		int library_id1 = get_library_id(pr, library[0]);
		int library_id2 = get_library_id(pr, library[1]);

		getJunctionReads(pr, library_id1, library_id2, hyperbolic);

		pr.close();
		LB.close();
	}

}
