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
import src.projects.VariationDatabase.Iterators.Generic_SNP_Iterator;
import src.projects.VariationDatabase.libs.PSQLroutines;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.SNPsInRegion;
import src.projects.VariationDatabase.objects.EnsemblMaps;

// ESCA-JAVA0100: ignore too many non-final fields.
/**
 * Main Class for interpreting SNPs from database, given many different forms of access
 * @author afejes
 * @version $Revision: 3674 $
 */

public class getSNPsBatch {

	private getSNPsBatch() {}
	
	private static String psql_file;
	private static String db_name;
	private static String conf_file;
	private static String input_file;
	private static String out_file;
	private static boolean sampledb;
	private static int min_obs;
	private static int min_cov;
	private static String format;
	private static float min_percent;
	private static float percent_diff;
	private static float max_n_ratio;

	private static Log_Buffer LB = null;
	
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_FILE		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_IN_FILE		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_FORMAT			[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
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
		input_file  	=					pi.get(ParseInput.PARAM_IN_FILE			[ParseInput.FIELD_NAME]);
		format			= 					pi.get(ParseInput.PARAM_FORMAT			[ParseInput.FIELD_NAME]);
		min_cov	 		= Integer.valueOf(	pi.get(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]));
		min_obs	 		= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]));
		min_percent 	= Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]));
		percent_diff	= Float.valueOf(	pi.get(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]));
		max_n_ratio		= Float.valueOf(	pi.get(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]));
		sampledb 		= 					pi.get_flag(ParseInput.PARAM_SAMPLEDB	[ParseInput.FIELD_NAME]);
	}


	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Get SNVs by region", "$Revision: 3674 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
	
		
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		PSQLroutines psqlr = new PSQLroutines(LB, psqlu);
		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, sampledb);

		FileOut full = new FileOut(LB, out_file, false);
		FileOut summary = new FileOut(LB, out_file + ".summary", false);
		HTMLOut html = new HTMLOut(LB, out_file + ".html");
		
		full.writeln(SNPsInRegion.summaryHeader());
		summary.writeln(SNPsInRegion.summaryHeader());
		html.head_standard();
		html.newtable();
		SNPsInRegion.htmlHeader(html);
		
		int count = 0;
		
		Generic_SNP_Iterator gsi = new Generic_SNP_Iterator(LB, format, input_file);
		while (gsi.hasNext()) {
			SNP s = gsi.next();
			int snp_id = psqlr.get_SNP_id(s);
			
			if (snp_id == -1) {
				full.writeln("ID-missing" + "\t" + s.get_chromosome() + "\t" 
						+ s.get_position() + s.get_new_base() + "\t"
						+ s.get_snp_cannonical() + "\tnot found in db");
				ArrayList <String> ga = SNPsInRegion.getSNVgeneAnnotations(s, map);
				for (String g:ga){
					full.writeln("\t" + g);
				}
				continue;
			}
			
			sir.process_snp_resultset_by_id(snp_id, map, null, min_obs,
					min_cov, min_percent, max_n_ratio, percent_diff, full,
					summary, html);
			if (count % 100 == 0) {
				LB.notice(count + " snps processed");
			}
			count +=1 ;
		}	
		
		html.endtable();
		html.close();
		full.close();
		summary.close();
		map.close();
		sir.close();
		ens.destroy();
		psqlr.close();
		psqlu.close();
		LB.close();
	}
	
}
