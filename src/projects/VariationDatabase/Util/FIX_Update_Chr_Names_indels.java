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
 * A script to fix chromosome names for Indels
 * @author VSRAP
 * @version $Revision: 3403 $
 *
 */
public class FIX_Update_Chr_Names_indels {

	private FIX_Update_Chr_Names_indels() {}
	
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
		Variables.remove("db_name");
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
		LB.Version(" Fix - Update Chromosome Names, Indel", "$Revision: 3403 $");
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
		String Query1 = "select * from insertions where chromosome like '" + old_chr + "'";
		ResultSet rs1 = psql.select_statement(Query1);
		int count = 0;
		int ch_chr_name = 0;
		int deleted = 0;
		while (PSQLutils.do_next(rs1)) {
			count++;
			int ins_id = PSQLutils.get_field_Integer(rs1, "ins_id");
			int position = PSQLutils.get_field_Integer(rs1, "start_position");
			String genome = PSQLutils.get_field_String(rs1, "genome");
			String sequence = PSQLutils.get_field_String(rs1, "sequence");

			String Query2 = "select * from insertions where chromosome  = '" + new_chr + "'" +
					" and start_position = " + position +
					" and genome = '" + genome + "'" +
					" and sequence = '" + sequence + "'";
			ResultSet rs2 = psql.select_statement(Query2);
			if (PSQLutils.do_next(rs2)) {
				int new_ins_id = PSQLutils.get_field_Integer(rs2, "ins_id");
				String Q3 = "update obs_ins set ins_id = " + new_ins_id + " where ins_id = " + ins_id;
				psql.run_SQL(Q3);
				String Q4 = "update annotation_insertions set ins_id = " + new_ins_id + " where ins_id = " + ins_id;
				psql.run_SQL(Q4);
				String Q5 = "delete from insertions where ins_id = "+ ins_id;
				deleted += psql.run_SQL(Q5);
				LB.notice("Updated ins_id = " + new_ins_id + " from ins_id = " + ins_id);
			} else {
				String Q3 = "update insertions set chromosome = '" + new_chr + "' where ins_id = " + ins_id;
				ch_chr_name += psql.run_SQL(Q3);	
			}
			PSQLutils.close_resultset(rs2);
		}		
		PSQLutils.close_resultset(rs1);
		LB.notice("insertions looked at : " + count);
		LB.notice("insertions changed : " + ch_chr_name);
		LB.notice("insertions deleted : " + deleted);
		
		
		/* Deletions */
		
		Query1 = "select * from deletions where chromosome like '" + old_chr + "'";
		ResultSet rs3 = psql.select_statement(Query1);
		count = 0;
		ch_chr_name = 0;
		deleted = 0;
		while (PSQLutils.do_next(rs3)) {
			count++;
			int del_id = PSQLutils.get_field_Integer(rs3, "del_id");
			int position = PSQLutils.get_field_Integer(rs3, "start_position");
			String genome = PSQLutils.get_field_String(rs3, "genome");
			int length = PSQLutils.get_field_Integer(rs3, "length");

			String Query2 = "select * from deletions where chromosome  = '" + new_chr + "'" +
					" and start_position = " + position +
					" and genome = '" + genome + "'" +
					" and length = '" + length + "'";
			ResultSet rs2 = psql.select_statement(Query2);
			if (PSQLutils.do_next(rs2)) {
				int new_del_id = PSQLutils.get_field_Integer(rs2, "del_id");
				String Q3 = "update obs_del set del_id = " + new_del_id + " where del_id = " + del_id;
				psql.run_SQL(Q3);
				String Q4 = "update annotation_deletions set del_id = " + new_del_id + " where del_id = " + del_id;
				psql.run_SQL(Q4);
				String Q5 = "delete from deletions where del_id = "+ del_id;
				deleted += psql.run_SQL(Q5);
				LB.notice("Updated del_id = " + new_del_id + " from del_id = " + del_id);
			} else {
				String Q3 = "update deletions set chromosome = '" + new_chr + "' where del_id = " + del_id;
				ch_chr_name += psql.run_SQL(Q3);	
			}
			PSQLutils.close_resultset(rs2);
		}		
		PSQLutils.close_resultset(rs3);
		LB.notice("deletions looked at : " + count);
		LB.notice("deletions changed : " + ch_chr_name);
		LB.notice("deletions deleted : " + deleted);

		
		psql.close();
		LB.close();
	}

}
