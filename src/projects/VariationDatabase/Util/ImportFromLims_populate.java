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
 * @version $Revision: 3440 $
 *
 */
public class ImportFromLims_populate {

	private static Log_Buffer LB = null;
	private static String psql_file = null;
	private static String sampleTable = "sample";
	private static String db_name = null;
	
	private ImportFromLims_populate() {}
	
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
		LB.Version(" Fix - Update Chromosome Names", "$Revision: 3440 $");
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
		
/*		
 * 		printed using:
 * 		printColumnLists(psql_lims, "source");
 *  
		id
		lims_original_source_id
		anatomic_site
		cell_line_name
		cellular_condition
		original_source_type_id
		original_source_name
		passage_number
		pathology
		pathology_alias
		pathology_grade
		........pg.dropped.12........
		pathology_stage
		pathology_type
		sex
		stage
		strain_name
		strain_mutant
		biological_condition
		original_source_description
		xenograft_id
*/
		
		
		String SQL_put = "Insert into " + sampleTable + " (anatomic_site, cell_line_name," +
				" cellular_condition, original_source_type_id, original_source_name, passage_number," +
				" pathology, pathology_alias, pathology_grade, pathology_stage," +
				" pathology_type, sex, stage, strain_name, strain_mutant, biological_condition," +
				" original_source_description, xenograft_id) VALUES ( ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)";
		
		PreparedStatement put = psql_db.ps_create(SQL_put);
		
		String SQL_get = "select * from metadata.source";
		ResultSet rs_get = psql_lims.select_statement(SQL_get);
		while (PSQLutils.do_next(rs_get)) {			
			PSQLutils.ps_set_param(put, 1, PSQLutils.get_field_String(rs_get, "anatomic_site"));
			PSQLutils.ps_set_param(put, 2, PSQLutils.get_field_String(rs_get, "cell_line_name"));
			PSQLutils.ps_set_param(put, 3, PSQLutils.get_field_String(rs_get, "cellular_condition"));
			PSQLutils.ps_set_param(put, 4, PSQLutils.get_field_Integer(rs_get, "original_source_type_id"));
			PSQLutils.ps_set_param(put, 5, PSQLutils.get_field_String(rs_get, "original_source_name"));
			PSQLutils.ps_set_param(put, 6, PSQLutils.get_field_String(rs_get, "passage_number"));
			PSQLutils.ps_set_param(put, 7, PSQLutils.get_field_String(rs_get, "pathology"));
			PSQLutils.ps_set_param(put, 8, PSQLutils.get_field_String(rs_get, "pathology_alias"));
			PSQLutils.ps_set_param(put, 9, PSQLutils.get_field_String(rs_get, "pathology_grade"));
			PSQLutils.ps_set_param(put, 10, PSQLutils.get_field_String(rs_get, "pathology_stage"));
			PSQLutils.ps_set_param(put, 11, PSQLutils.get_field_String(rs_get, "pathology_type"));
			PSQLutils.ps_set_param(put, 12, PSQLutils.get_field_String(rs_get, "sex"));
			PSQLutils.ps_set_param(put, 13, PSQLutils.get_field_String(rs_get, "stage"));
			PSQLutils.ps_set_param(put, 14, PSQLutils.get_field_String(rs_get, "strain_name"));
			PSQLutils.ps_set_param(put, 15, PSQLutils.get_field_String(rs_get, "strain_mutant"));
			PSQLutils.ps_set_param(put, 16, PSQLutils.get_field_String(rs_get, "biological_condition"));
			PSQLutils.ps_set_param(put, 17, PSQLutils.get_field_String(rs_get, "original_source_description"));
			PSQLutils.ps_set_param(put, 18, PSQLutils.get_field_String(rs_get, "xenograft_id"));
			PSQLutils.ps_addBatch(put);
		}
		PSQLutils.close_resultset(rs_get);
		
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
		
		LB.notice("Rows inserted = " + rows.length);

		psql_db.close();
		psql_lims.close();
		LB.close();
	}

	/**
	 * prints the columns of the table.
	 * @param psqlu
	 * @param table
	 */
	@SuppressWarnings("unused")
	private static void printColumnLists(PSQLutils psqlu, String table) {
		
		
		String q = "SELECT attname FROM pg_class c join pg_attribute a on c.oid = a.attrelid " +
				"WHERE c.relname = '"+table+ "' AND a.attnum >= 0";
			
		ResultSet rs = psqlu.select_statement(q);
		
		while (PSQLutils.do_next(rs)){
			LB.debug(PSQLutils.get_field_String(rs, 1));
		}
		PSQLutils.close_resultset(rs);
	}
	
}
