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
import src.lib.objects.SNP;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.SNPsInRegion;
import src.projects.VariationDatabase.libs.SpecialQueries;
import src.projects.VariationDatabase.objects.EnsemblMaps;


// ESCA-JAVA0100: ignore too many non-final fields.
/**
 * Script written to specially test models for two siblings where no information from parents is available
 * @author afejes
 * @version $Revision: 3505 $
 */
public class Special_case_siblings {

	private Special_case_siblings() {}
	
	private static String psql_file;
	private static String db_name;
	private static String conf_file;
	private static String out_file;			//if heterozygous, two modes are run and thus two files are required
	private static String out_file2;
	private static String library1;
	private static String library2;
	private static boolean homozygous;
	private static boolean sampledb;
	private static int min_obs;
	private static int min_cov;
	private static float min_percent;
	private static float percent_diff;
	private static float max_n_ratio;

	
	
	private static Log_Buffer LB = null;
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_FILE	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_LIB		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_LIB2		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONTROLS	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLES	[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_HOMOZYGOUS		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_FILE2		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLEDB		[ParseInput.FIELD_NAME]);
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 	= 					pi.get(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		db_name 	= 					pi.get(ParseInput.PARAM_DB_NAME			[ParseInput.FIELD_NAME]);
		conf_file 	= 					pi.get(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		out_file	= 					pi.get(ParseInput.PARAM_OUT_FILE		[ParseInput.FIELD_NAME]); 
		out_file2	= 					pi.get(ParseInput.PARAM_OUT_FILE2		[ParseInput.FIELD_NAME]);
		library1 	= 					pi.get(ParseInput.PARAM_LIB				[ParseInput.FIELD_NAME]);
		library2 	= 					pi.get(ParseInput.PARAM_LIB2			[ParseInput.FIELD_NAME]);
		homozygous	= 					pi.get_flag(ParseInput.PARAM_HOMOZYGOUS	[ParseInput.FIELD_NAME]);
		if (homozygous && out_file2 == null) {
			LB.error("-" + ParseInput.PARAM_OUT_FILE2[ParseInput.FIELD_NAME] + " is not optional if -" +
					ParseInput.PARAM_HOMOZYGOUS[ParseInput.FIELD_NAME] + " is used");
			LB.die();
		}
		min_cov	 	= Integer.valueOf(	pi.get(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]));
		min_obs	 	= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]));
		min_percent = Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]));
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
		LB.Version("Special Case - Siblings", "$Revision: 3505 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);										//interprets command line args.
		assert(Variables != null);
		
		FileOut full = new FileOut(LB, out_file, false);
		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");	// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, sampledb);
		SpecialQueries spq = new SpecialQueries(LB, psqlu);
		full.writeln(SNPsInRegion.fullHeader());
		
		if (homozygous) {
			HTMLOut html = new HTMLOut(LB, out_file + ".html");
			html.head_standard();
			html.newtable();
			SNPsInRegion.htmlHeader(html);
			
			FileOut summary = new FileOut(LB, out_file + ".summary", false);
			summary.writeln(SNPsInRegion.summaryHeader());
			
			ArrayList<SNP> t = spq.get_snps_siblings_homozygous(library1, library2);		
			sir.getSNVDescriptions(map, t, min_obs, min_cov, min_percent,
					max_n_ratio, percent_diff, full, summary, html);
			
			html.endtable();
			html.close();
			summary.close();
		} else {
			FileOut fo2 = new FileOut(LB, out_file2, false);
			spq.get_snps_siblings_compound_het1(library1, library2, full, fo2, map);
			fo2.close();
		}

		full.close();
		map.close();
		spq.close();
		sir.close();
		
		psqlu.close();
		ens.destroy();
		LB.close();
	}
	
}
