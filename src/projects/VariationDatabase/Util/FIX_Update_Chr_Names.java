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
 * Script for fixing chromosome names, and compressing snp entries to remove duplicates.
 * @author afejes
 * @version $Revision: 3428 $
 */
public class FIX_Update_Chr_Names {

	private FIX_Update_Chr_Names() {}
	
	private static String psql_file;
	private static String db_name;
	private static String old_chr;
	private static String new_chr;

	private static Log_Buffer LB = null;
	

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

		if (Variables.containsKey("from")) {
			CommandLine.test_parameter_count(LB, "from", Variables.get("from"), 1);
			old_chr = Variables.get("from");
			LB.notice(" * Old chromosome    : " + old_chr);
		} else {
			LB.error("Must specify the name of the chromosome to change with the -from flag");
			usage();
		}

		if (Variables.containsKey("to")) {
			CommandLine.test_parameter_count(LB, "to", Variables.get("to"), 1);
			new_chr = Variables.get("to");
			LB.notice(" * New chromosome    : " + new_chr);
		} else {
			LB.error("Must specify the new name of the chromosome to change to with the -to flag");
			usage();
		}
		Variables.remove("psql");
		Variables.remove("from");
		Variables.remove("to");
		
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
		LB.notice("db_name");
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
		LB.Version(" Fix - Update Chromosome Names", "$Revision: 3428 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
		LB.notice(" * Converting        : " + old_chr + " to " + new_chr);

		PSQLutils psql = new PSQLutils(LB, psql_file, db_name);
		String Query1 = "select * from snp where chromosome like '" + old_chr + "'";
		ResultSet rs1 = psql.select_statement(Query1);
		int count = 0;
		int ch_chr_name = 0;
		int deleted = 0;
		while (PSQLutils.do_next(rs1)) {
			count++;
			int snp_id = PSQLutils.get_field_Integer(rs1, "snp_id");
			int position = PSQLutils.get_field_Integer(rs1, "position");
			char observed = PSQLutils.get_field_String(rs1, "observed").charAt(0);

			String Query2 = "select * from snp where chromosome  = '" + new_chr + "'" +
					" and position = " + position +
					" and observed = '" + observed + "'";
			ResultSet rs2 = psql.select_statement(Query2);
			if (PSQLutils.do_next(rs2)) {
				int new_snp_id = PSQLutils.get_field_Integer(rs2, "snp_id");
				String Q3 = "update observations set snp_id = " + new_snp_id + " where snp_id = " + snp_id;
				psql.run_SQL(Q3);
				String Q4 = "update annotation set snp_id = " + new_snp_id + " where snp_id = " + snp_id;
				psql.run_SQL(Q4);
				String Q5 = "delete from snp where snp_id = "+ snp_id;
				deleted += psql.run_SQL(Q5);
				LB.notice("Updated snp_id = " + new_snp_id + " from snp_id = " + snp_id);
			} else {
				String Q3 = "update snp set chromosome = '" + new_chr + "' where snp_id = " + snp_id;
				ch_chr_name += psql.run_SQL(Q3);	
			}
			PSQLutils.close_resultset(rs2);
		}		
		PSQLutils.close_resultset(rs1);
		psql.close();
		LB.notice("snps looked at: " + count);
		LB.notice("snps changed  : " + ch_chr_name);
		LB.notice("snps deletedd : " + deleted);
		LB.close();
	}

}
