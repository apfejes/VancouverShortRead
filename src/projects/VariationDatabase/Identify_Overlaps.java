package src.projects.VariationDatabase;

import java.util.ArrayList;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.HTMLOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.SNPsInRegion;
import src.projects.VariationDatabase.libs.SpecialQueries;
import src.projects.VariationDatabase.objects.EnsemblMaps;

/**
 * IdentifyOverlaps uses the Variation Database to identify genes that may be
 * affected in more than one dataset based on SNVs/SNPs in the database.
 * 
 * @author afejes
 * @version $Revision: 3505 $
 * 
 */
// ESCA-JAVA0100: ignore warning for too many non final fields.
public class Identify_Overlaps {

	private Identify_Overlaps() {}
	
	private static String psql_file;
	private static String db_name;
	private static String conf_file;
	private static String output_path;
	private static boolean sampledb;
	
	private static int min_obs;
	private static int min_cov;
	private static float min_percent;
	private static float max_n_ratio;
	private static float percent_diff;
	private static int max_normals;
	private static int min_quality;

	
	private static String[] controls;
	private static String[] samples;
	
	private static Log_Buffer LB = null;
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_PATH		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLES		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONTROLS		[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{	
		add(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MAX_NORMALS	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MIN_QUAL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLEDB		[ParseInput.FIELD_NAME]);
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 	= 					pi.get(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		db_name 	= 					pi.get(ParseInput.PARAM_DB_NAME			[ParseInput.FIELD_NAME]);
		conf_file	= 					pi.get(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		output_path =					pi.get(ParseInput.PARAM_OUT_PATH		[ParseInput.FIELD_NAME]);
		samples 	= 					pi.get(ParseInput.PARAM_SAMPLES			[ParseInput.FIELD_NAME]).split(",");		
		controls 	= 					pi.get(ParseInput.PARAM_CONTROLS		[ParseInput.FIELD_NAME]).split(",");
		min_cov	 	= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]));
		min_obs	 	= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]));
		min_percent = Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]));
		min_quality	= Integer.valueOf(	pi.get(ParseInput.PARAM_MIN_QUAL		[ParseInput.FIELD_NAME]));
		max_normals	= Integer.valueOf(	pi.get(ParseInput.PARAM_MAX_NORMALS		[ParseInput.FIELD_NAME]));
		max_n_ratio	= Float.valueOf(	pi.get(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]));
		percent_diff= Float.valueOf(	pi.get(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]));
		sampledb 	= 					pi.get_flag(ParseInput.PARAM_SAMPLEDB	[ParseInput.FIELD_NAME]);
		
	}

	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Identify Overlaps", "$Revision: 3505 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);										//interprets command line args.
		assert(Variables != null);
		
				
		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");	// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, sampledb);
		SpecialQueries spq = new SpecialQueries(LB, psqlu);
		HTMLOut html = new HTMLOut(LB, output_path + "/identify_overlaps.html");

		html.head_standard();
		html.newtable();
		SNPsInRegion.htmlHeader(html);
	
		sir.get_common_snps(map, samples, controls, min_obs, min_cov,
				min_percent, max_n_ratio, percent_diff, output_path,
				max_normals, min_quality, html);

		html.endtable();
		
		map.close();
		spq.close();
		sir.close();
		html.close();
		psqlu.close();
		ens.destroy();
		LB.close();
	}
	
}
