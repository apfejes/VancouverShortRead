package src.projects.VariationDatabase.libs;

import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.UUID;

import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;


// ESCA-JAVA0118:
public class PsqlIndelLocationInsert {

	private static Log_Buffer LB = null;
	private static boolean display_version = true;
	private PSQLroutines pr = null;
	
	public PsqlIndelLocationInsert(Log_Buffer logbuffer, String psql_file, String db_name) {
		LB = logbuffer; 
		if (display_version) {
			LB.Version("PsqlIndelIndelLocationInsert", "$Revision: 3464 $");
			display_version = false;
		}
		pr = new PSQLroutines(LB, psql_file, db_name);	
	}

	
	public void close() {
		pr.close();
	}
	
	
	
	/* pass through query */
	public int get_annotation_xlat_id(String annotation_name) { return pr.get_annotation_xlat_id(annotation_name); }
	public int vacuum() { return pr.run_SQL("vacuum"); }	
	public int update_annotation_desc(int xlat_id, String desc) { return pr.update_annotation_desc(xlat_id, desc); }
	
	
	/**
	 * 
	 * @param locs
	 * @param xlat_id
	 */
	// ESCA-JAVA0138:
	public void InsertIndelLocations(ArrayList<Indel> locs, int xlat_id) {

		int snp_ins = 0;
		int obs_ins = 0;

		String insTableName = "insertions";
		String delTableName = "deletions";
		String annotInsTableName = "annotation_insertions";
		String annotDelTableName = "annotation_deletions";
		
		LB.notice(locs.size() + " Indel Locations to process");
		
		LB.notice("Create temporary table with all Indel Locations.");
		String uuid = UUID.randomUUID().toString();				//Generate random session id to be used as a random table name
		uuid = uuid.replace("-", "");
		String table_name = "tbl_" + uuid;
		//table_name="TEMP_TABLE";
		pr.delete_if_exists(table_name+"_insert");		
		pr.delete_if_exists(table_name+"_delete");
		pr.create_and_import_indel_locations(locs, table_name);

		LB.notice("indexing table insert...");
		String idx_tmp = "create index " + table_name + "_insert_gcpsrr on " + table_name 
				+ "_insert (chromosome, start_position, sequence, region_start, region_end);";
		pr.run_SQL(idx_tmp);
		idx_tmp = "create index " + table_name + "_insert_gcpco on " + table_name 
				+ "_insert (chromosome,start_position, sequence);";
		pr.run_SQL(idx_tmp);	
		idx_tmp = "create index " + table_name + "_insert_sm on " + table_name + "_insert (serial_ins_id, manual_comments);";
		pr.run_SQL(idx_tmp);
		idx_tmp = "create index " + table_name + "_insert_s on " + table_name + "_insert (serial_ins_id);";
		pr.run_SQL(idx_tmp);
		idx_tmp = "create index " + table_name + "_insert_cpid on " + table_name + "_insert (ins_id);";
		pr.run_SQL(idx_tmp);

		
		LB.notice("indexing table delete...");
		idx_tmp = "create index " + table_name + "_delete_gcprrl on " + table_name 
				+ "_delete (chromosome,start_position, region_start, region_end, length);";
		pr.run_SQL(idx_tmp);
		idx_tmp = "create index " + table_name + "_delete_gcpco on " + table_name 
				+ "_delete (chromosome,start_position, length);";
		pr.run_SQL(idx_tmp);
		idx_tmp = "create index " + table_name + "_delete_cpid on " + table_name + "_delete (del_id);";
		pr.run_SQL(idx_tmp);
		idx_tmp = "create index " + table_name + "_delete_sm on " + table_name + "_delete (serial_del_id, manual_comments);";
		pr.run_SQL(idx_tmp);
		idx_tmp = "create index " + table_name + "_delete_s on " + table_name + "_delete (serial_del_id);";
		pr.run_SQL(idx_tmp);

		
		LB.notice("Set Begin work...");
		pr.run_SQL("BEGIN WORK");
		
		LB.notice("Lock table " + insTableName + " exclusive...");
		String w = "LOCK TABLE "+insTableName;
		pr.run_SQL(w);
		
		LB.notice("looking for new insertion entries...");
		String s2 = "INSERT INTO "+ insTableName +" (chromosome, region_start, region_end, start_position, sequence) ("
				+ "SELECT DISTINCT a.chromosome, a.region_start, a.region_end, a.start_position, a.sequence FROM "
				+ table_name + "_insert as a " + "LEFT JOIN "+ insTableName + " as b on (" 
				+ " a.chromosome = b.chromosome AND a.start_position = b.start_position AND a.sequence=b.sequence ) " 
				+ "WHERE b.ins_id is null)";
		LB.debug(s2);
		snp_ins = pr.run_SQL(s2);
		LB.notice("total new insertion rows inserted :     " + snp_ins);
		
		/*
		 * Updating the ins_id column of the temporary insertion table with the insertion ids of the record in the actual insertion 
		   table. This step is required to update the replace table.
		*/ 

		LB.notice("Updating the ins_id column of the temporary insertion table with the insertion ids " +
				"of the record in the actual insertion table." );
		LB.notice("Lock table " + table_name +"_insert...");
		w = "LOCK TABLE "+ table_name +"_insert";
		pr.run_SQL(w);
		
		/* 
		  for each record of the temp_table_insertions look up the inserted record in the insertions table, 
		  retrieve the ins_id and update the serial_ins_id with it 
		*/
		String ss1 = "SELECT a.ins_id, a.chromosome, a.start_position, a.sequence  from " + table_name + "_insert as a";
		ResultSet rsq1 = pr.select_statement(ss1);
		ResultSet rsq2 = null ;
		while(PSQLutils.do_next(rsq1)){
			int insId = PSQLutils.get_field_Integer(rsq1, "ins_id");
			String c = PSQLutils.get_field_String(rsq1, "chromosome");
			int st = PSQLutils.get_field_Integer(rsq1, "start_position");
			String seq = PSQLutils.get_field_String(rsq1, "sequence");
			String ss2 = "SELECT ins_id from " + insTableName + " where " + 
						 " chromosome = " + "'" + c + "'" + " AND start_position = " + st + 
						 " AND sequence = " + "'" + seq + "'" ;
			rsq2 = pr.select_statement(ss2);
			PSQLutils.do_next(rsq2);
			
			String ss3 = "UPDATE " + table_name + "_insert as a SET serial_ins_id = " + 
						 PSQLutils.get_field_Integer(rsq2, "ins_id") +   
						 " WHERE a.ins_id = " + insId;
			pr.run_SQL(ss3);
		}
		
		PSQLutils.close_resultset(rsq1);
		if (rsq2 != null) {
			PSQLutils.close_resultset(rsq2);
		}

		LB.notice("Lock table " + annotInsTableName + " exclusive...");
		w = "LOCK TABLE " + annotInsTableName;
		pr.run_SQL(w);
		//manual comments in a is the indel id in dbsnp130		
		LB.notice ("inserting new insertion annotations...");
		String s3 = "insert into " + annotInsTableName + " (ins_id, xlat_id, notes) select a.serial_ins_id, '" + xlat_id + 
		 "', a.manual_comments from " + table_name + "_insert as a left join " + annotInsTableName + 
		 " as b on (a.serial_ins_id = b.ins_id and a.manual_comments = b.notes) where b.notes is null";
		LB.notice(s3);
		obs_ins = pr.run_SQL(s3);
		LB.notice("total new observations inserted : " + obs_ins);
		LB.notice("End (commit) work on insertions...");
		pr.run_SQL("COMMIT WORK");

		
		//now handling deletions
		LB.notice("Set Begin work...");
		pr.run_SQL("BEGIN WORK");		
		LB.notice("Lock table deletions exclusive...");
		w = "LOCK TABLE " + delTableName;
		pr.run_SQL(w);		
		LB.notice("looking for new deletion entries...");
		
		s2 = "INSERT INTO " + delTableName + " (chromosome, region_start, region_end, start_position, length) (" 
				+ "SELECT DISTINCT a.chromosome, a.region_start, a.region_end, a.start_position, a.length FROM "
				+ table_name + "_delete as a " + "LEFT JOIN " + delTableName + " as b on (" 
				+ "a.chromosome = b.chromosome AND a.start_position = b.start_position AND a.length=b.length ) " 
				+ "WHERE b.del_id is null)";
		snp_ins = pr.run_SQL(s2);	
		LB.notice("total new deletion rows inserted :     " + snp_ins);
		pr.run_SQL("COMMIT WORK");

		/*
		 * Updating the ins_id column of the temporary insertion table with the insertion ids of the record in the actual insertion 
		   table. This step is required to update the replace table.
		*/ 

		pr.run_SQL("BEGIN WORK");

		LB.notice("Lock table " + table_name +"_delete...");
		w = "LOCK TABLE "+ table_name +"_delete";
		pr.run_SQL(w);

		/* 
		  for each record of the temp_table_insertions look up the inserted record in the insertions table, retrieve the ins_id and 
			update the serial_ins_id with it 
		*/
		
		ss1 = "SELECT a.del_id, a.chromosome, a.start_position, a.length  from " + table_name + "_delete as a";
		rsq1 = pr.select_statement(ss1);
		while(PSQLutils.do_next(rsq1)){
			int delId = PSQLutils.get_field_Integer(rsq1, "del_id");
			String c = PSQLutils.get_field_String(rsq1, "chromosome");
			int st = PSQLutils.get_field_Integer(rsq1, "start_position");
			int len = PSQLutils.get_field_Integer(rsq1, "length");
			String ss2 = "SELECT del_id from " + delTableName + " where " + 
						 " chromosome = " + "'" + c + "'" + " AND start_position = " + st + 
						 " AND length = " + "'" + len + "'" ;
			rsq2 = pr.select_statement(ss2);
			PSQLutils.do_next(rsq2);	
			String ss3 = "UPDATE " + table_name + "_delete as a SET serial_del_id = " + 
						 PSQLutils.get_field_Integer(rsq2, "del_id") +   
						 " WHERE a.del_id = " + delId;
			pr.run_SQL(ss3);
		}
		
		PSQLutils.close_resultset(rsq1);
		if(rsq2 != null){
			PSQLutils.close_resultset(rsq2);
		}

		/*
		s4 = "UPDATE " + table_name + "_delete as a SET serial_del_id = (SELECT b.del_id FROM " + delTableName + " as b " + 
					"WHERE a.chromosome = b.chromosome AND a.start_position = b.start_position " + 
					"AND a.length = b.length)"; 
		pr.run_SQL(s4);
		*/
		pr.run_SQL("COMMIT WORK");
		
		LB.notice("Lock table annotation_deletions exclusive...");
		pr.run_SQL("BEGIN WORK");
		w = "LOCK TABLE " + annotDelTableName;
		pr.run_SQL(w);
		LB.notice ("inserting new delete annotations...");
		s3 = "insert into " + annotDelTableName + " (del_id, xlat_id, notes) select a.serial_del_id, '" + xlat_id + 
			 "', a.manual_comments from " + table_name + "_delete as a left join " + annotDelTableName + 
			 " as b on (a.serial_del_id = b.del_id and a.manual_comments=b.notes) where b.notes is null";		
		obs_ins = pr.run_SQL(s3);
		LB.notice("total new delete annotation inserted : " + obs_ins);
		LB.notice("End (commit) working on deletions...");
		w = "COMMIT WORK";
		pr.run_SQL(w);
		
		LB.notice("dropping temporary table...");
		String s6 = "DROP TABLE " + table_name + "_insert";
		pr.run_SQL(s6);
		s6 = "DROP TABLE " + table_name + "_delete";
		pr.run_SQL(s6);
		w = "COMMIT WORK";
		pr.run_SQL(w);
	}
}