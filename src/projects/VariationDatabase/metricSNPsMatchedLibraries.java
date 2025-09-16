package src.projects.VariationDatabase;

import java.util.ArrayList;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Utilities;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.MatchedPair;
import src.projects.VariationDatabase.libs.PSQLutils;


/**
 * Script for comparing two SNP lists for cell lines or samples that are supposed to come from the same individual
 * @author afejes
 * @version $Revision: 3403 $
 */
public class metricSNPsMatchedLibraries {

	private metricSNPsMatchedLibraries() {}
	
	private static String psql_file;
	private static String db_name;
	private static String library;
	private static String matched;
	private static int min_obs;
	private static float min_percent;
	private static final int PERCENT = 100;
	
	private static Log_Buffer LB = null;
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_LIB		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_LIB2		[ParseInput.FIELD_NAME]);
		//matched
		
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_MINOBS		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT	[ParseInput.FIELD_NAME]);
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]); 
		db_name		= 					pi.get(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		library 	= 					pi.get(ParseInput.PARAM_LIB			[ParseInput.FIELD_NAME]);
		matched 	= 					pi.get(ParseInput.PARAM_LIB2		[ParseInput.FIELD_NAME]);
		min_obs	 	= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS		[ParseInput.FIELD_NAME]));
		min_percent = Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT	[ParseInput.FIELD_NAME]));
	}
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("meticSNPsMatchedLibraries", "$Revision: 3403 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
		PSQLutils psql = new PSQLutils(LB, psql_file, db_name);
						
		int[] values =  MatchedPair.get_overlaps(LB, psql, library, matched, min_obs, min_percent);
		LB.notice("SNVS in " + library + " : " + values[0]);
		LB.notice("SNVS in " + matched + " : " + values[2]);
		LB.notice("Overlaps : " + values[1] + " - " 
				+ Utilities.DecimalPoints(((double)values[1]/(double)(values[0]))*PERCENT, 2) + "% of " + library + " snvs, and ) "
				+ Utilities.DecimalPoints(((double)values[1]/(double)(values[2]))*PERCENT, 2) + "% of " + matched + " snvs.");
		LB.notice("SNPs Unique to " + library + ": " + (values[0]-values[1]) + "  (" + 
				Utilities.DecimalPoints(((double)(values[0]-values[1])/(double)(values[0]))*PERCENT, 2) + "%)");
		LB.notice("SNPs Unique to " + matched + ": " + (values[2]-values[1]) + "  (" + 
				Utilities.DecimalPoints(((double)(values[2]-values[1])/(double)(values[2]))*PERCENT, 2) + "%)");

		psql.close();			
		LB.close();
		
	}
	
}
