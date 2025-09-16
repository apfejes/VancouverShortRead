package src.projects.VariationDatabase.Util;

import java.sql.ResultSet;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;

/**
 * Connects records in the sample table with records in the library table using information in the second database.
 * @author fejes
 * @version $Revision: 3425 $
 */
public class ImportFromLims_connect {

	private static Log_Buffer LB = null;
	private static String psql_file = null;
	private static String sampleTable = "sample";
	private static String libraryTable = "library";
	private static String db_name = null;

	private ImportFromLims_connect() {}
	
	private static void parse_input(HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);

	
		if (Variables.containsKey("psql")) {
			CommandLine.test_parameter_count(LB, "psql", Variables.get("psql"), 1);
			psql_file = Variables.get("psql");
			LB.notice(" * PSQL conf file    : " + psql_file);
		} else {
			LB.error("Must specify psql connection configuration file with the -psql flag");
			usage();
		}
		
		if (Variables.containsKey("db_name")) {
			CommandLine.test_parameter_count(LB, "db_name", Variables.get("db_name"), 1);
			db_name = Variables.get("db_name");
			LB.notice(" * PSQL Database name: " + db_name);
		} else {
			LB.error("Must specify psql database name with the -db_name flag");
			usage();
		}
		
		Variables.remove("psql");
		Variables.remove("db_name");
		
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
		LB.notice("-psql");
		LB.notice("-db_name");
		LB.notice("-from");
		LB.notice("-to");
		LB.die();
	}
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version(" Fix - Update Chromosome Names", "$Revision: 3425 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
	
		
		
		/* get map from lims */
		
		PSQLutils psql_lims = new PSQLutils(LB, psql_file, "Lims");
		HashMap<String, String> lib_src = new HashMap<String, String>();
		String SQL_get_lims = "select l.name, s.original_source_name from metadata.library as l," +
				" metadata.source as s where l.source_id = s.id";
		ResultSet rs_get_lims = psql_lims.select_statement(SQL_get_lims);
		while (PSQLutils.do_next(rs_get_lims)) {
			lib_src.put(PSQLutils.get_field_String(rs_get_lims, "name"),
					PSQLutils.get_field_String(rs_get_lims, "original_source_name"));
		}
		PSQLutils.close_resultset(rs_get_lims);
		
		psql_lims.close();
		
		/* get map from vardb */
		PSQLutils psql_db = new PSQLutils(LB, psql_file, db_name);
		HashMap<String, Integer> sampleID = new HashMap<String, Integer>();
		String SQL_get_sample = "select original_source_name, sample_id from " + sampleTable;
		ResultSet rs_get_sample = psql_db.select_statement(SQL_get_sample);
		while (PSQLutils.do_next(rs_get_sample)) {
			sampleID.put(PSQLutils.get_field_String(rs_get_sample, "original_source_name"), 
					PSQLutils.get_field_Integer(rs_get_sample, "sample_id"));
		}
		PSQLutils.close_resultset(rs_get_sample);
		
		/* apply Map */
		
		int count_done = 0;
		int count_fail = 0;
		
		String SQL_get_lib = " select name, library_id from " + libraryTable;
		ResultSet rs_get_lib = psql_db.select_statement(SQL_get_lib);
		while (PSQLutils.do_next(rs_get_lib)) {
			String name = PSQLutils.get_field_String(rs_get_lib, "name");
			String library_id = PSQLutils.get_field_String(rs_get_lib, "library_id");

			if (name.contains("_")) {
				name = name.substring(0, name.indexOf("_"));				
			}
			
			if  (lib_src.containsKey(name)) {
				String src_name = lib_src.get(name);
				if (sampleID.containsKey(src_name)) {
					int sample_id = sampleID.get(src_name);
					String update = "update " + libraryTable + " set sample_id = " +
							sample_id + " where library_id = " + library_id;
					psql_db.run_SQL(update);
					count_done += 1;
				} else {
					LB.notice("can't find "+ src_name + " in " + sampleTable + " table");
					//needs to set the sample_id for this entry to -1 					
					String update = "update " + libraryTable + " set sample_id = -1 where library_id = " + library_id;		
					psql_db.run_SQL(update);
					count_fail += 1;
					continue;
				}
			} else {
				LB.notice("can't find " + name + " in lims.");
				//needs to set the sample_id for this entry to -1
				String update = "update " + libraryTable + " set sample_id = -1 where library_id = " + library_id;
				psql_db.run_SQL(update);
				count_fail += 1;
				continue;
			}
		}
		
		LB.notice("Passed: " + count_done + "\tFailed: "+ count_fail); 
				
		psql_db.close();
		psql_lims.close();
		LB.close();
	}
	
}
