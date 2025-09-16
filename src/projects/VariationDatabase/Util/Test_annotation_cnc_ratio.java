package src.projects.VariationDatabase.Util;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;

/**
 * Prints out each SNV in the database along with the count of cancer/normal libraries in which it's found.
 * @author afejes
 * @version $Revision: 3403 $
 */
public class Test_annotation_cnc_ratio {

	private Test_annotation_cnc_ratio() {}
	
	private static String psql_file;
	private static String db_name;
	private static Log_Buffer LB = null;
	private static final int BATCH_SIZE = 100000;
	private static final int PRINT_FREQ = 100000;
	
	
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
		LB.Version("Test - Annotation Cancer/NonCancer ratio", "$Revision: 3403 $");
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
		LB.notice("opening file");
		FileOut fo = new FileOut(LB, "/home/afejes/temp/cancer_normal.tsv", false);

		LB.notice("create prepared statement a");
		String Query1 = "select snp_id from snp " +
				"where snp_id >= ? and snp_id <= ? ";	
		PreparedStatement psa = psql.ps_create(Query1);
		
		LB.notice("create prepared statement b");
		String Query2 = "select normal, cancer from " +
				"(select count(*) as normal from (select distinct a.library_id " +
					"from observations as a, library as b " +
					"where a.snp_id = ? and b.cancer = false and a.library_id = b.library_id) as z) " +
					"as h, " +
				"(select count(*) as cancer from (select distinct a.library_id " +
					"from observations as a, library as b where a.snp_id = ? " +
					"and b.cancer = true and a.library_id = b.library_id) as z) as i;";
		PreparedStatement psb = psql.ps_create(Query2);	

		int start = 1;
		int end = BATCH_SIZE;
		int count = 0;
		
		String Q_max_count = "select max (snp_id) from snp"; 
		ResultSet rsmax = psql.select_statement(Q_max_count);
		PSQLutils.do_next(rsmax);
		int max_records = PSQLutils.get_field_Integer(rsmax, 1);
		PSQLutils.close_resultset(rsmax);
		
		while (start < max_records) {
			end = (end > max_records) ? max_records : end;
			
			PSQLutils.ps_set_param(psa, 2, end);			
			LB.debug("running: " + Query1 + " (with " + start + ", " + end + " )");
			ResultSet rsa = PSQLutils.ps_get_resultset(psa);	
			while (PSQLutils.do_next(rsa)) {
				count++;
				int snp_id = PSQLutils.get_field_Integer(rsa, "snp_id");
				PSQLutils.ps_set_param(psb, 1, snp_id);
				PSQLutils.ps_set_param(psb, 2, snp_id);
				ResultSet rs2 = PSQLutils.ps_get_resultset(psb);
				PSQLutils.do_next(rs2);
				fo.writeln(snp_id + "\t" +
							PSQLutils.get_field_Integer(rs2, "cancer") + "\t" +
							PSQLutils.get_field_Integer(rs2, "normal") + "\t" );
				PSQLutils.close_resultset(rs2);
				if (count % PRINT_FREQ == 0) {
					LB.notice(count + " records\t(" + snp_id + " snp_ids) - start @ " + start + " and max @ " + max_records);
				}
			}	
			PSQLutils.close_resultset(rsa);
			
			start = 1 + end;
			end += BATCH_SIZE;
		}
		
		PSQLutils.ps_close(psa);
		PSQLutils.ps_close(psb);
		fo.close();
		psql.close();
		LB.notice(count + " snp id's processed");
		LB.close();
	}

}
