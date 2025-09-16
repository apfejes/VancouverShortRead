package src.projects.VariationDatabase;

import java.util.ArrayList;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;
import src.projects.VariationDatabase.libs.DatabaseStats;
import src.projects.VariationDatabase.libs.PSQLutils;

// ESCA-JAVA0100: ignore too many non-final fields.
/**
 * Class for simple stats on the database.
 * @author afejes
 * @version $Revision: 3403 $
 */

public class getDatabaseDetails {

	private getDatabaseDetails() {}
	
	private static String psql_file;	
	private static String db_name;
	
	private static Log_Buffer LB = null;
	
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		db_name 	= 					pi.get(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
	}
	
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Get SNVs by region", "$Revision: 3403 $");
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
		DatabaseStats dbs = new DatabaseStats(LB, psqlu);

		Tuple<Integer, Integer> stats = dbs.get_max_cnc_library();
		
		LB.notice("Number of cancer libraries in database: " + stats.get_first());
		LB.notice("Number of normal libraries in database: " + stats.get_second());
		
		stats = dbs.get_max_cnc_samples();
		
		LB.notice("Number of cancer samples in database (estimate): " + stats.get_first());
		LB.notice("Number of normal samples in database (estimate): " + stats.get_second());

		LB.notice("");
		LB.notice("SNP table stats:");
		LB.notice("Count of unique SNV in database (estimate):       " + dbs.snp_table_size());
		LB.notice("Count of SNV observations in database (estimate): " + dbs.observation_table_size());
		LB.notice("Count of SNV annotations in database (estimate):  " + dbs.annotation_table_size());
		
		LB.notice("");
		LB.notice("Insertion table stats:");
		LB.notice("Count of unique Insertions in database (estimate):      " + dbs.ins_table_size());
		LB.notice("Count of Insertion observations in database (estimate): " + dbs.ins_obs_table_size());
		LB.notice("Count of Insertion annotations in database (estimate):  " + dbs.ins_ann_table_size());
		
		LB.notice("");
		LB.notice("Deletion table stats:");
		LB.notice("Count of unique Deletions in database (estimate):       " + dbs.del_table_size());
		LB.notice("Count of Deletion observations in database (estimate):  " + dbs.del_obs_table_size());
		LB.notice("Count of Deletion annotations in database (estimate):   " + dbs.del_ann_table_size());
		
		dbs.close();
		psqlu.close();
		LB.close();
	}
	
}
