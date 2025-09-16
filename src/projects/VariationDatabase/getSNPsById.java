package src.projects.VariationDatabase;

import java.util.ArrayList;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.HTMLOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.SNPsInRegion;
import src.projects.VariationDatabase.objects.EnsemblMaps;


// ESCA-JAVA0100: ignore too many non-final fields
/**
 * This program retrieves snp information from the database based on snp_id's,
 * which are often output by simple sql statement/queries used directly from 
 * the psql interface.
 * @author Anthony Fejes
 * @version $Revision: 3505 $
 *
 */
public class getSNPsById {
	
	private getSNPsById() {}
	
	private static String conf_file;
	private static String psql_file;
	private static String db_name;
	private static String out_file;
	private static String input_file;
	private static String library;
	private static int snpid;
	private static int min_obs;
	private static int min_cov;
	private static float min_percent;
	private static float percent_diff;
	private static float max_n_ratio;
	private static boolean sampledb;
	
	private static Log_Buffer LB = null;
	
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_FILE	[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_IN_FILE		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_LIB			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SNPID			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLEDB		[ParseInput.FIELD_NAME]);
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 		= 					pi.get(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		db_name			= 					pi.get(ParseInput.PARAM_DB_NAME			[ParseInput.FIELD_NAME]);
		conf_file 		= 					pi.get(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		out_file		= 					pi.get(ParseInput.PARAM_OUT_FILE		[ParseInput.FIELD_NAME]); 
		input_file		=					pi.get(ParseInput.PARAM_IN_FILE			[ParseInput.FIELD_NAME]);
		library			= 					pi.get(ParseInput.PARAM_LIB				[ParseInput.FIELD_NAME]);
		snpid			= Integer.valueOf(	pi.get(ParseInput.PARAM_SNPID			[ParseInput.FIELD_NAME]));
		min_cov	 		= Integer.valueOf(	pi.get(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]));
		min_obs	 		= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]));
		min_percent 	= Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]));
		percent_diff	= Float.valueOf(	pi.get(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]));
		max_n_ratio		= Float.valueOf(	pi.get(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]));
		sampledb 		= 					pi.get_flag(ParseInput.PARAM_SAMPLEDB	[ParseInput.FIELD_NAME]);	
		LB.debug("input file is: " + input_file);
		
		
		if (input_file == null && snpid == 0) {
			LB.error("Either -" + 
					ParseInput.PARAM_IN_FILE	[ParseInput.FIELD_NAME] + "or -" +
					ParseInput.PARAM_SNPID		[ParseInput.FIELD_NAME] + " must be used.");
			LB.die();
		}
	}
	


	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Get SNVs by id", "$Revision: 3505 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}

		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);

		ArrayList<Integer> l = new ArrayList<Integer>();
		Integer[] snp_id = null;


/*		LB.error("This application must be updated for min_obs_cancer and min_obs_normal");
		LB.die();
*/
		if (input_file != null) {
			FileIn fi = new FileIn(LB, input_file, "\t", true);  //must escape pipes
			while (true) {
				String[] line = fi.get_next();
				if (line == null) {
					break;
				} else {
					if (line[0].compareTo("") != 0 )  {
						l.add(Integer.valueOf(line[0].trim())); 
					}
				}
			}
			snp_id = l.toArray( new Integer[l.size()]);
		} else {
			snp_id = new Integer[1];
			snp_id[0] = snpid;
		}

		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		LB.notice("snp_id \tchr \tposition");
		LB.notice("\tlibrary \ts_cov \tcov. \tcancer");
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, sampledb);			

		int[] library_id = null;

		if (library != null) {
			library_id = new int[1];
			library_id[0] = psqlu.get_library_id(library);
		}


		FileOut full = new FileOut(LB, out_file, false);
		FileOut summary = new FileOut(LB, out_file + ".summary", false);
		HTMLOut html = new HTMLOut(LB, out_file + ".html");
		
		full.writeln(SNPsInRegion.summaryHeader());
		summary.writeln(SNPsInRegion.summaryHeader());
		html.head_standard();
		html.newtable();
		SNPsInRegion.htmlHeader(html);
		
		LB.notice("writing snps...");

		int count = 1;
		for (int si : snp_id) {
			if (count % 100 == 0) {
				LB.debug(count + " snps processed");
			}
			sir.process_snp_resultset_by_id(si, map, library_id, min_obs,
					min_cov, min_percent, max_n_ratio, percent_diff, full,
					summary, html);
			count+=1;
		}
		
		html.endtable();
		html.close();
		
		full.close();
		summary.close();
		map.close();
		sir.close();
		psqlu.close();
		ens.destroy();
		LB.close();
	}
	
	
	
	
	
}
