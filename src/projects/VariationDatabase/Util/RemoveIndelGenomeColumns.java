package src.projects.VariationDatabase.Util;

import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.HashMap;
import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;
/**
 * Remove the insertions and deletions that are annotated with "human" instead of "hg18: in the genome column.
 * @author alirezak
 * @version 1.0
 */
public class RemoveIndelGenomeColumns {
	
	private static String psqlFile;

	private static Log_Buffer LB = null;
	
	private RemoveIndelGenomeColumns() {}
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psqlFile 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);

	}

	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
		PSQLutils psql = new PSQLutils(LB, psqlFile, "SNP_Database");
		String Query1 = "select * from insertions where genome = 'human'";
		ResultSet rs1 = psql.select_statement(Query1);
		int count = 0;
		int deleted = 0;
		int changed = 0; 
		psql.run_SQL("BEGIN WORK");
		psql.run_SQL("LOCK TABLE insertions");
		psql.run_SQL("LOCK TABLE obs_ins");
		psql.run_SQL("LOCK TABLE annotation_insertions");
		
		while (PSQLutils.do_next(rs1)) {
			count++;
			if (count % 10000 == 0){
				LB.debug("processed " + count + " insertions");
			}
			int ins_id = PSQLutils.get_field_Integer(rs1, "ins_id");
			int position = PSQLutils.get_field_Integer(rs1, "start_position");
			int regionStart = PSQLutils.get_field_Integer(rs1, "region_start");
			int regionEnd = PSQLutils.get_field_Integer(rs1, "region_end");
			String sequence = PSQLutils.get_field_String(rs1, "sequence");
			String chromosome = PSQLutils.get_field_String(rs1, "chromosome");

			String Query2 = "select * from insertions where chromosome  = '" + chromosome + "'" +
					" and genome = 'hg18' " +
					" and start_position = " + position +
					" and region_start = " + regionStart+
					" and region_end = " + regionEnd+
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
				String Q3 = "update insertions set genome = 'hg18' where ins_id = " + ins_id;
				changed += psql.run_SQL(Q3);	
			}
			PSQLutils.close_resultset(rs2);
		}		
		PSQLutils.close_resultset(rs1);
		LB.notice("insertions looked at : " + count);
		LB.notice("insertions changed : " + changed);
		LB.notice("insertions deleted : " + deleted);
		
		psql.run_SQL("COMMIT WORK");
		
		
		/* Deletions */
		
		
		Query1 = "select * from deletions where genome = 'human'";
		rs1 = psql.select_statement(Query1);
		count = 0;
		deleted = 0;
		changed = 0; 
		psql.run_SQL("BEGIN WORK");
		psql.run_SQL("LOCK TABLE deletions");
		psql.run_SQL("LOCK TABLE obs_del");
		psql.run_SQL("LOCK TABLE annotation_deletions");

		while (PSQLutils.do_next(rs1)) {
			count++;
			if (count % 10000 == 0){
				LB.debug("processed " + count + " deletions");
			}

			int del_id = PSQLutils.get_field_Integer(rs1, "del_id");
			int position = PSQLutils.get_field_Integer(rs1, "start_position");
			int regionStart = PSQLutils.get_field_Integer(rs1, "region_start");
			int regionEnd = PSQLutils.get_field_Integer(rs1, "region_end");
			int length = Integer.valueOf(PSQLutils.get_field_String(rs1, "length"));
			String chromosome = PSQLutils.get_field_String(rs1, "chromosome");

			String Query2 = "select * from deletions where chromosome  = '" + chromosome + "'" +
					" and genome = 'hg18' " +
					" and start_position = " + position +
					" and region_start = " + regionStart+
					" and region_end = " + regionEnd+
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
				String Q3 = "update deletions set genome = 'hg18' where del_id = " + del_id;
				changed += psql.run_SQL(Q3);	
			}
			PSQLutils.close_resultset(rs2);
		}		
		PSQLutils.close_resultset(rs1);
		LB.notice("deletions looked at : " + count);
		LB.notice("deletions changed : " + changed);
		LB.notice("deletions deleted : " + deleted);

		psql.run_SQL("COMMIT WORK");

		psql.close();
		LB.close();
	}

}
