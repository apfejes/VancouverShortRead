package src.projects.VariationDatabase.Util;

import java.sql.PreparedStatement;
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
 * A script to populate the sample table in the Variation database via import from a Lims system.
 * Entries are not connected to the library table using this query.
 * @author afejes
 * @version $Revision: 3427 $
 *
 */
public class ImportFromLims_protocol {

	private static Log_Buffer LB = null;
	private static String psql_file = null;
	private static String db_name = null;
	
	private ImportFromLims_protocol() {}
	
	private static String libraryTable = "library";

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
		LB.die();
	}
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version(" Fix - Update Chromosome Names", "$Revision: 3427 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
	
		
		PSQLutils psql_db = new PSQLutils(LB, psql_file, db_name);
		PSQLutils psql_lims = new PSQLutils(LB, psql_file, "Lims");
	
		HashMap<String, String> name_proto = new HashMap<String, String>();
		
		
		/* get info from lims database */
		String SQL_get = "SELECT l.name, p.name FROM metadata.library l, metadata.protocol p WHERE l.protocol_id = p.id";
		ResultSet rs_get = psql_lims.select_statement(SQL_get);
		while (PSQLutils.do_next(rs_get)) {			
			name_proto.put(PSQLutils.get_field_String(rs_get, 1), PSQLutils.get_field_String(rs_get, 2));
		}
		PSQLutils.close_resultset(rs_get);
		
		
		
		/*prepare update statement */
		String update = "update " + libraryTable + " set protocol = ? where library_id = ?";
		PreparedStatement put = psql_db.ps_create(update);
		
		/* for each sample, update from lims table */
		String SQL_get_db = "SELECT library_id, name FROM " + libraryTable;
		ResultSet rs_get_db = psql_db.select_statement(SQL_get_db);
		while (PSQLutils.do_next(rs_get_db)) {			
			int lib_id = PSQLutils.get_field_Integer(rs_get_db, 1);
			String lib_name = PSQLutils.get_field_String(rs_get_db, 2);
			//to fix the TCGA library names that are added in the database with a _T appended at the end.
			if (lib_name.endsWith("_T")){
				lib_name = lib_name.substring(0, lib_name.length()-2);
			}
			if (name_proto.containsKey(lib_name)) {
				PSQLutils.ps_set_param(put, 1, name_proto.get(lib_name));
				PSQLutils.ps_set_param(put, 2, lib_id);
				PSQLutils.ps_addBatch(put);
			}
		}
		PSQLutils.close_resultset(rs_get_db);
		
		String w = "BEGIN WORK";
		psql_db.run_SQL(w);
		int[] rows = PSQLutils.ps_executeBatch(put);
		int sum = 0;
	
		for (int r : rows) {
			if (r == PreparedStatement.EXECUTE_FAILED) {
				LB.error("Prepared statement threw Execute Failed Error...  Rolling Back transaction.");
				w = "ROLLBACK WORK";
				psql_db.run_SQL(w);
				LB.die();
			} else if (r == PreparedStatement.SUCCESS_NO_INFO) {
				LB.warning("Execute of prepared statement worked, but no row count available.");
			} else {
				sum += r;
			}
		}
			
		w = "COMMIT WORK";
		psql_db.run_SQL(w);
		
		LB.notice("Rows updated = " + rows.length);
				
		PSQLutils.ps_close(put);
			
		psql_db.close();
		psql_lims.close();
		LB.close();
	}
	
}
