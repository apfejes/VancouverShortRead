package src.projects.VariationDatabase;

import java.util.ArrayList;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.HTMLOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.SNPsInRegion;
import src.projects.VariationDatabase.objects.EnsemblMaps;

// ESCA-JAVA0100: ignore too many fields warning.
/**
 * Retrieves all cancer snps by library name
 * @author afejes
 * @version $Revision: 3615 $
 */

public class getAllCancerSNPs {

	private getAllCancerSNPs() {}

	
	private static String psql_file;
	private static String db_name;
	private static String conf_file;
	private static String out_file;
	private static String[] samples;
	private static int min_obs_normal;
	@SuppressWarnings("unused")
	private static int min_obs_cancer;
	private static float min_percent;
	private static float percent_diff;
	private static float max_n_ratio;
	private static boolean sampledb;
	
	private static int min_cov;
	private static boolean dropNormals;
	//private static boolean drop_negative_quality;
	
	private static Log_Buffer LB = null;
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_FILE	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLES	[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINOBS_CAN		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINOBS_NOR		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DROP_NORMALS	[ParseInput.FIELD_NAME]);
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
		min_cov			= Integer.valueOf(	pi.get(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]));
		min_obs_cancer	= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS_CAN		[ParseInput.FIELD_NAME]));
		min_obs_normal	= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS_NOR		[ParseInput.FIELD_NAME]));
		min_percent 	= Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]));
		percent_diff	= Float.valueOf(	pi.get(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]));
		max_n_ratio		= Float.valueOf(	pi.get(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]));
		samples			= 					pi.get(ParseInput.PARAM_SAMPLES			[ParseInput.FIELD_NAME]).split(",");
		dropNormals		= 					pi.get_flag(ParseInput.PARAM_DROP_NORMALS[ParseInput.FIELD_NAME]);
		sampledb 		= 					pi.get_flag(ParseInput.PARAM_SAMPLEDB	[ParseInput.FIELD_NAME]);
	}
		
	
	@SuppressWarnings("deprecation")
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Get Cancer SNVs by Library", "$Revision: 3615 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}

		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);


		LB.error("THIS CODE IS DEPRECATED!  Table snpcancernormalcount has been removed, and the " +
				"method behind this query needs to be revisited.");
		LB.die();
		
		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, sampledb);		
		
		int[] library_ids = new int[samples.length];
		for (int i = 0; i < samples.length; i++) {
			library_ids[i] = psqlu.get_library_id(samples[i]);
		}

		FileOut full = new FileOut(LB, out_file, false);
		FileOut summary = new FileOut(LB, out_file + ".summary", false);
		HTMLOut html = new HTMLOut(LB, out_file + ".html");
		
		full.writeln(SNPsInRegion.fullHeader());
		summary.writeln(SNPsInRegion.summaryHeader());
		
		
		LB.notice("This query must read every single record in the observation table.  " +
				"It will not complete in a reasonale amount of time. Do not expect this query to be quick!");
		
		sir.get_cancer_snps(library_ids, map, dropNormals, min_obs_normal,
				min_cov, min_percent, max_n_ratio, percent_diff, full, summary, html);
		sir.close();
		
		full.close();
		summary.close();
		html.close();
		map.close();
		psqlu.close();
		ens.destroy();
		LB.close();
	}
	
}
