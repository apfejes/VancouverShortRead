package src.projects.VariationDatabase;

import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Utilities;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;
import src.projects.VariationDatabase.libs.Concordance;
import src.projects.VariationDatabase.libs.PSQLroutines;
import src.projects.VariationDatabase.libs.PSQLutils;

// ESCA-JAVA0100: ignore too many non final variables.
/**
 * This class looks to find the concordance between SNPs in one or more
 * libraries and those listed in the annotations table for dbsnp
 * 
 * @author afejes
 * @version $Revision: 3403 $
 */
public class metricSNPConcordance {

	private metricSNPConcordance() {}
	
	private static String psql_file;
	private static String db_name;
	private static String[] samples;
	private static int min_obs;
	private static int dbsnp_ver;
	private static float min_percent;
	private static final int PERCENT = 100;
	
	private static Log_Buffer LB = null;
	private static PSQLutils psql = null;
	private static PSQLroutines psqlr = null;
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLES	[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_MINOBS		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DBSNP_VER	[ParseInput.FIELD_NAME]);
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		db_name 	= 					pi.get(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		samples 	= 					pi.get(ParseInput.PARAM_SAMPLES		[ParseInput.FIELD_NAME]).split(",");
		dbsnp_ver	= Integer.valueOf(	pi.get(ParseInput.PARAM_DBSNP_VER	[ParseInput.FIELD_NAME]));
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
		LB.Version("QC_known_SNP_ratio", "$Revision: 3403 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
		psql = new PSQLutils(LB, psql_file, db_name);
		psqlr = new PSQLroutines(LB, psql);
		//get library ids
	
		
		
		LB.notice("Library\tin dbsnp\tnot in dbsnp\tconcordance\t[aligner details]");
		
		if (samples[0].equalsIgnoreCase("all")) {
			String Query1 = "select a.name, a.library_id, b.name as pf from library as a, platform as b " +
					"where a.platform_id = b.platform_id";
			ResultSet rs1 = psql.select_statement(Query1);
			while (PSQLutils.do_next(rs1)) {
				samples[0] = PSQLutils.get_field_String(rs1, "name");
				int library_id = PSQLutils.get_field_Integer(rs1, "library_id");
				String platform = PSQLutils.get_field_String(rs1, "pf");
				int[] aligner_ids = psqlr.test_for_multiple_aligners_string(library_id);
				int aligner_id = -1;
				if (aligner_ids.length > 1) {
					aligner_id = psqlr.query_aligner_id(aligner_ids);
				} else {
					aligner_id = aligner_ids[0];
				}
				Tuple<Integer, Integer> r = Concordance.getConcordanceSNPs(
						psql, library_id, aligner_id, min_obs, min_percent,
						dbsnp_ver);
				String aldetail = psqlr.get_aligner_details(aligner_id);
				LB.notice(samples[0] + " (" + platform + ")\t" + r.get_first() 
						+ "\t" + r.get_second()	+ "\t" + 
						Utilities.DecimalPoints(((double)r.get_first()/(double)(r.get_second()+r.get_first()))*PERCENT, 2)
						+ "%\t[" + aldetail + "]");
			}
			PSQLutils.close_resultset(rs1);
		} else {
			int aligner_id = -1;
			for (String l : samples) {
				int lib_id = psqlr.get_library_id_with_query(l);
				int[] aligner_ids = psqlr.test_for_multiple_aligners_string(lib_id);
				if (aligner_ids.length > 1) {
					aligner_id = psqlr.query_aligner_id(aligner_ids);
				} else {
					aligner_id = aligner_ids[0];
				}
				Tuple<Integer, Integer> r = Concordance.getConcordanceSNPs(
						psql, lib_id, aligner_id, min_obs, min_percent,
						dbsnp_ver);
				String aldetail = psqlr.get_aligner_details(aligner_id);
				LB.notice(l  + "\t" + r.get_first() 
						+ "\t" + r.get_second() 
						+ "\t" +
						Utilities.DecimalPoints(((double)r.get_first()/(double)(r.get_second()+r.get_first()))*PERCENT, 2)
						+ "%\t[" + aldetail + "]");
			}
		}
		psqlr.close();
		psql.close();			
		LB.close();
		
	}
	
}
