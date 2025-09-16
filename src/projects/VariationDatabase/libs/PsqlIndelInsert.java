package src.projects.VariationDatabase.libs;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.Collections;

import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;
import src.projects.VariationDatabase.objects.Library;

// ESCA-JAVA0100:
/**
 * This library provides a simple interface to the postgres database for
 * insertion of new indel objects and their observations.
 * @version $Revision: 3461 $
 * @author 
 */
public class PsqlIndelInsert {
	private static Log_Buffer LB = null;
	private static boolean display_version = true;
	private PSQLroutines pr = null;

	private static PreparedStatement ps_insert_observations_insert;
	private static PreparedStatement ps_insert_observations_delete;
	private static PreparedStatement ps_find_new_inserts;
	private static PreparedStatement ps_find_new_deletes;
	private static PreparedStatement ps_insert_new_inserts;
	private static PreparedStatement ps_insert_new_deletes;
	private static PreparedStatement ps_get_insert_id;
	private static PreparedStatement ps_get_delete_id;

	private static PreparedStatement ps_find_new_deletes_detailed;
	private static PreparedStatement ps_find_new_inserts_detailed;
	private static PreparedStatement ps_find_new_deletes_full;
	private static PreparedStatement ps_find_new_inserts_full;

	public PsqlIndelInsert(Log_Buffer logbuffer, String psql_file, String db_name) {
		LB = logbuffer; 
		if (display_version) {
			LB.Version("PsqlIndelInsert", "$Revision: 3461 $");
			display_version = false;
		}
		pr = new PSQLroutines(LB, psql_file, db_name);	
	}

	
	public void close() {
		pr.close();
		if (ps_insert_observations_insert!= null) {
			PSQLutils.ps_close(ps_insert_observations_insert);
		}
		if (ps_insert_observations_delete!= null) {
			PSQLutils.ps_close(ps_insert_observations_delete);
		}
		if (ps_find_new_inserts != null) {
			PSQLutils.ps_close(ps_find_new_inserts);
		}
		if (ps_find_new_deletes != null) {
			PSQLutils.ps_close(ps_find_new_deletes);
		}
		if (ps_insert_new_inserts != null) {
			PSQLutils.ps_close(ps_insert_new_inserts);
		}
		if (ps_insert_new_deletes != null) {
			PSQLutils.ps_close(ps_insert_new_deletes);
		}
		if (ps_get_insert_id != null) {
			PSQLutils.ps_close(ps_get_insert_id);
		}
		if (ps_get_insert_id != null) {
			PSQLutils.ps_close(ps_get_delete_id);
		}

	}
	
	
	private void create_ps_insert_observations_insert() {
		//AL: change the query accordingly 
		if (ps_insert_observations_insert == null) {
			String psio = "INSERT INTO obs_ins " +
					"(ins_id, library_id, quality, aligner_id, pipeline_ver, ref_obs, indel_obs, manual_comment, zygosity) values "
					+ "(?, ?, ?, ?, ?, ?, ?, ?, ?)";
			ps_insert_observations_insert = pr.ps_create(psio);
		} else {
			return;
		}
	}	

	private void create_ps_insert_observations_delete() {
		if (ps_insert_observations_delete == null) {
			String psio = "INSERT INTO obs_del " +
				"(del_id, library_id, quality, aligner_id, pipeline_ver, ref_obs, indel_obs, manual_comment, zygosity) values " +
				"(?, ?, ?, ?, ?, ?, ?, ?, ?)";
			ps_insert_observations_delete = pr.ps_create(psio);
		} else {
			return;
		}
	}	

	private void create_ps_insert_new_inserts() {
		if (ps_insert_new_inserts == null) {
			String psins = "INSERT INTO insertions (chromosome, start_position, region_start, region_end, sequence)" +
					" values (?, ?, ?, ?, ?)";
			ps_insert_new_inserts = pr.ps_create(psins);
		} else {
			return;
		}
	}

	private void create_ps_insert_new_deletes() {
		if (ps_insert_new_deletes == null) {
			String psins = "INSERT INTO deletions (chromosome, start_position, region_start, region_end, length) values" +
					"(?, ?, ?, ?, ?)";
			ps_insert_new_deletes  = pr.ps_create(psins);
		} else {
			return;
		}
	}

	private void create_ps_find_new_inserts() {
		if (ps_find_new_inserts == null) {
			String psfns = "SELECT count(*) from insertions where chromosome = ? " +
				"AND start_position = ? AND sequence= ? AND region_start = ? AND region_end = ?";
			ps_find_new_inserts = pr.ps_create(psfns);
		} else {
			return;
		}
	}

	private void create_ps_find_new_deletes() {
		if (ps_find_new_deletes == null) {
			String psfns = "SELECT count(*) from deletions where chromosome = ? " +
				"AND start_position = ? AND length= ? AND region_start = ? AND region_end = ?";
			ps_find_new_deletes = pr.ps_create(psfns);
		} else {
			return;
		}
	}

	private void create_ps_find_new_inserts_detailed() {
		if (ps_find_new_inserts_detailed == null) {
			String psfns = "SELECT count(*) from insertions where chromosome = ? " +
				"AND start_position = ? AND sequence= ? AND (region_start != ? OR region_end != ? )";
				//"AND start_position = ? AND sequence= ? ";
			ps_find_new_inserts_detailed = pr.ps_create(psfns);
		} else {
			return;
		}
	}

	private void create_ps_find_new_deletes_detailed() {
		if (ps_find_new_deletes_detailed == null) {
			String psfns = "SELECT count(*) from deletions where chromosome = ? " +
				"AND start_position = ? AND length= ? AND (region_start != ? OR region_end != ? )";
				//"AND start_position = ? AND length= ? ";
			ps_find_new_deletes_detailed = pr.ps_create(psfns);
		} else {
			return;
		}
	}

	private void create_ps_find_new_inserts_full() {
		if (ps_find_new_inserts_full == null) {
			String psfns = "SELECT count(*) from insertions where chromosome = ? " +
				"AND start_position = ? AND sequence= ? AND region_start = ? AND region_end = ? ";
				//"AND start_position = ? AND sequence= ? ";
			ps_find_new_inserts_full = pr.ps_create(psfns);
		} else {
			return;
		}
	}

	private void create_ps_find_new_deletes_full() {
		if (ps_find_new_deletes_full == null) {
			String psfns = "SELECT count(*) from deletions where chromosome = ? " +
				"AND start_position = ? AND length= ? AND region_start = ? AND region_end != ? ";
				//"AND start_position = ? AND length= ? ";
			ps_find_new_deletes_full = pr.ps_create(psfns);
		} else {
			return;
		}
	}


	private void create_ps_get_insert_id() {
		if (ps_get_insert_id == null) {
			String psgsi = "SELECT ins_id from insertions where chromosome = ? " +
				"AND start_position = ? AND sequence= ? ";
			ps_get_insert_id = pr.ps_create(psgsi);
		} else {
			return;
		}
	}
	
	private void create_ps_get_delete_id() {
		if (ps_get_delete_id == null) {
			String psgsi = "SELECT del_id from deletions where chromosome = ? " +
				"AND start_position = ? AND length= ? ";
			ps_get_delete_id = pr.ps_create(psgsi);
		} else {
			return;
		}
	}
	
	
	// ESCA-JAVA0138:
	/**
	 * 
	 * @param aligner
	 * @param aligner_ver
	 * @param snp_caller
	 * @param snp_caller_ver
	 * @param min_aln_qual
	 * @param min_base_qual
	 * @return
	 */
	public int get_aligner_id(String aligner, String aligner_ver, String snp_caller,
			String snp_caller_ver, int min_aln_qual, int min_base_qual) {
		
		int aligner_id = -1;
		int aligner_p_ins = 0;
		String query0 = "SELECT aligner_id FROM aligner_param WHERE " +
					"aligner = '" 		+ aligner 		 + "' AND " + 
					"aligner_ver = '" 	+ aligner_ver	 + "' AND " +
					"snp_caller = '" 	+ snp_caller	 + "' AND " + 
					"snp_caller_ver = '"+ snp_caller_ver + "' AND " +
					"min_aln_qual_used = '" + min_aln_qual + "' AND " +
					"min_base_qual_used = '" + min_base_qual + "'";
			
		ResultSet r0 = pr.select_statement(query0);	
		
		if (!PSQLutils.do_next(r0)) {	 									//if it doesn't exist yet
			String ins0 = "INSERT INTO aligner_param (aligner, aligner_ver, snp_caller, " +
						"snp_caller_ver, min_aln_qual_used, min_base_qual_used) VALUES ('" + aligner +
						"','" + aligner_ver +
						"','" + snp_caller +
						"','" + snp_caller_ver +
						"','" + min_aln_qual +
						"','" + min_base_qual + "')";
			aligner_p_ins += 1;
			pr.run_SQL(ins0);
			String query1 = "SELECT aligner_id FROM aligner_param WHERE " +
						"aligner = '" 		+ aligner 		 + "' AND " + 
						"aligner_ver = '" 	+ aligner_ver	 + "' AND " +
						"snp_caller = '" 	+ snp_caller	 + "' AND " + 
						"snp_caller_ver = '"+ snp_caller_ver + "' AND " +
						"min_aln_qual_used = '" + min_aln_qual	 + "' AND " +
						"min_base_qual_used = '" + min_base_qual + "'";

			ResultSet r1 = pr.select_statement(query1);
			PSQLutils.do_next(r1);
			aligner_id = PSQLutils.get_field_Integer(r1,"aligner_id");
			PSQLutils.close_resultset(r1);
		} else {
			aligner_id = PSQLutils.get_field_Integer(r0,"aligner_id");
		}
		PSQLutils.close_resultset(r0);
		LB.notice("total aligner parms inserted :    " + aligner_p_ins);
		return aligner_id;

	}

	
	/**
	 * 
	 * @param platform
	 * @return
	 */
	public int get_platform_id(String platform) {
		
		int platform_id= -1;
		int rows_ins = 0;
		String query0 = "SELECT platform_id FROM platform WHERE name = '" + platform + "'";
			
		ResultSet r0 = pr.select_statement(query0);	
		if (!PSQLutils.do_next(r0)) {	 									//if it doesn't exist yet
			String ins0 = "INSERT INTO platform(name) VALUES ('" + platform + "')";
			rows_ins += 1;
			pr.run_SQL(ins0);
			String query1 = "SELECT platform_id FROM platform WHERE name = '" + platform + "'";

			ResultSet r1 = pr.select_statement(query1);
			PSQLutils.do_next(r1);
			platform_id = PSQLutils.get_field_Integer(r1,"platform_id");
			PSQLutils.close_resultset(r1);
		} else {
			platform_id = PSQLutils.get_field_Integer(r0,"platform_id");
		}
		PSQLutils.close_resultset(r0);
		LB.notice("total aligner parms inserted :    " + rows_ins);
		return platform_id;
	}

	
	
	public int get_library_id(String name, Library l) {
		LB.notice("Checking to see if a new library entry must be made...");
		int library_id = -1;
		int rows_ins = 0;
		String query2 = "SELECT library_id FROM library WHERE name = '" + name + "'";
		ResultSet r2 = pr.select_statement(query2);
		if (!PSQLutils.do_next(r2)) {	 									//if it doesn't exist yet
			String ins0 = l.insert_string_new();
			rows_ins += 1;
			pr.run_SQL(ins0);
			String query1 = "SELECT library_id FROM library WHERE name = '" + name + "'";
			ResultSet r1 = pr.select_statement(query1);
			PSQLutils.do_next(r1);
			library_id = PSQLutils.get_field_Integer(r1, "library_id");
			PSQLutils.close_resultset(r1);
		} else {
			library_id = PSQLutils.get_field_Integer(r2, "library_id");			
		}	
		PSQLutils.close_resultset(r2);
		LB.notice("total libraries inserted :        " + rows_ins);
		return library_id;
		
	}
	
	
	
	/**
	 * 
	 * @param indels
	 * @param min_aln_qual
	 * @param min_base_qual
	 * @param aligner
	 * @param aligner_ver
	 * @param snp_caller
	 * @param snp_caller_ver
	 * @param name
	 * @param reference
	 * @param read_length
	 * @param read_length_alt
	 * @param cancer
	 * @param file_location
	 * @param contact
	 * @param protocol
	 * @param cell_line
	 * @param platform 
	 * @param keywords
	 */
	
	// ESCA-JAVA0138:
	// ESCA-JAVA0076: ignore magic number "6"
	public void insertIndels(ArrayList<Indel> indels, 
			int min_aln_qual, int min_base_qual, String aligner,
			String aligner_ver, String snp_caller, String snp_caller_ver,
			String name, String reference, int read_length,
			int read_length_alt, boolean cancer, String file_location,
			String contact, String protocol, boolean cell_line,
			String platform, String keywords) {

		LB.notice(indels.size() + " indels to process");
			
		int platform_id = get_platform_id(platform);
		
		Library l = new Library(name, reference, read_length, read_length_alt,
				cancer, file_location, contact,
				protocol, cell_line, platform_id, keywords);

		int aligner_id = get_aligner_id(aligner, aligner_ver, snp_caller, snp_caller_ver, min_aln_qual, min_base_qual);
		int library_id = get_library_id(name, l);
		
		Collections.sort(indels);
		ArrayList<Indel> indels_uniq = new ArrayList<Indel>();
		Indel li = new Indel("", -1, -1, -1, -1, "", "", -1, -1, -1, Indel.DELETE, -1d, -1);
		int count_del = 0;
		for (Indel i: indels) {
			if (li.compareTo(i) != 0) {
				indels_uniq.add(i);
				li = i;
			} else {
				count_del += 1;		//do not copy over.
			}
		}
		indels.clear();
		if (count_del > 0) {
			LB.warning(count_del + " indels were filtered as duplicates");
		}
		
		
		create_ps_insert_observations_insert();
		create_ps_insert_observations_delete();
		create_ps_insert_new_inserts();
		create_ps_insert_new_deletes();
		create_ps_get_insert_id();
		create_ps_get_delete_id();
		create_ps_find_new_inserts();
		create_ps_find_new_deletes();	


		for (Indel i: indels_uniq) {
			if (i.getIndelType() == Indel.INSERT) {
				PSQLutils.ps_set_param(ps_find_new_inserts, 1, i.getChromosome());  //chromosome
				PSQLutils.ps_set_param(ps_find_new_inserts, 2, i.getIndelStart());  //start_post
				PSQLutils.ps_set_param(ps_find_new_inserts, 3, i.getIndelSeq());  //sequence
				PSQLutils.ps_set_param(ps_find_new_inserts, 4, i.getRegionStart()); //region_start
				PSQLutils.ps_set_param(ps_find_new_inserts, 5, i.getRegionEnd()); //region_end
				
				if (PSQLutils.ps_get_count(ps_find_new_inserts) == 0) {	 	
					PSQLutils.ps_set_param(ps_insert_new_inserts, 1, i.getChromosome()); //chromosome
					PSQLutils.ps_set_param(ps_insert_new_inserts, 2, i.getIndelStart()); //start_position
					PSQLutils.ps_set_param(ps_insert_new_inserts, 3, i.getRegionStart()); //region_start
					PSQLutils.ps_set_param(ps_insert_new_inserts, 4, i.getRegionEnd()); //region_end
					PSQLutils.ps_set_param(ps_insert_new_inserts, 5, i.getIndelSeq()); //sequence
					PSQLutils.ps_addBatch(ps_insert_new_inserts);
				} 
			}
			else if (i.getIndelType() == Indel.DELETE){
				PSQLutils.ps_set_param(ps_find_new_deletes, 1, i.getChromosome()); //chromosome
				PSQLutils.ps_set_param(ps_find_new_deletes, 2, i.getIndelStart()); //start_position
				PSQLutils.ps_set_param(ps_find_new_deletes, 3, i.getIndelLength()); //length
				PSQLutils.ps_set_param(ps_find_new_deletes, 4, i.getRegionStart()); //region_start				
				PSQLutils.ps_set_param(ps_find_new_deletes, 5, i.getRegionEnd()); //region_end
				
				if (PSQLutils.ps_get_count(ps_find_new_deletes) == 0) {	 	
					PSQLutils.ps_set_param(ps_insert_new_deletes, 1, i.getChromosome()); //chromosome
					PSQLutils.ps_set_param(ps_insert_new_deletes, 2, i.getIndelStart()); //start_position
					PSQLutils.ps_set_param(ps_insert_new_deletes, 3, i.getRegionStart()); //region_start
					PSQLutils.ps_set_param(ps_insert_new_deletes, 4, i.getRegionEnd()); //region_end
					PSQLutils.ps_set_param(ps_insert_new_deletes, 5, i.getIndelLength()); //length
					PSQLutils.ps_addBatch(ps_insert_new_deletes);
				} 				
			}
			else{
				LB.error("The event must be either insertion or deletion" );
				LB.die();
			}
		}
		/* executing the insertion queries*/
		LB.notice("Set 'BEGIN WORK', locking Insert table and inserting new insert rows...");
		pr.run_SQL("BEGIN WORK");
		pr.run_SQL("LOCK TABLE insertions");
		int[] rows = PSQLutils.ps_executeBatch(ps_insert_new_inserts);
		int sum = processRows(rows);
		LB.notice("total new insert rows inserted :     " + sum );		
		pr.run_SQL("COMMIT WORK");
		

		/* exectuing the deletion queries*/
		LB.notice("Set 'BEGIN WORK', locking Deletion table and inserting new deletion rows...");
		pr.run_SQL("BEGIN WORK");
		pr.run_SQL("LOCK TABLE deletions");
		rows = PSQLutils.ps_executeBatch(ps_insert_new_deletes);
		sum = processRows(rows);
		LB.notice("total new delete rows inserted :     " + sum );		
		pr.run_SQL("COMMIT WORK");
		
		for (Indel i: indels_uniq) {
			if (i.getIndelType() == Indel.INSERT) {
				PSQLutils.ps_set_param(ps_get_insert_id, 1, i.getChromosome());
				PSQLutils.ps_set_param(ps_get_insert_id, 2, i.getIndelStart());
				PSQLutils.ps_set_param(ps_get_insert_id, 3, i.getIndelSeq());
				int indel_id = PSQLutils.ps_get_count(ps_get_insert_id);
				if (indel_id == 0) {
					LB.error("insertion found without a matching ins_id, should have already been inserted/located");
					LB.die();
				}
	
				PSQLutils.ps_set_param(ps_insert_observations_insert, 1, indel_id);
				PSQLutils.ps_set_param(ps_insert_observations_insert, 2, library_id);
				PSQLutils.ps_set_param(ps_insert_observations_insert, 3, i.getQuality());
				PSQLutils.ps_set_param(ps_insert_observations_insert, 4, aligner_id);
				PSQLutils.ps_set_param(ps_insert_observations_insert, 5, snp_caller_ver);
				PSQLutils.ps_set_param(ps_insert_observations_insert, 6, i.getRefCov());
				PSQLutils.ps_set_param(ps_insert_observations_insert, 7, i.getIndelCov());
				PSQLutils.ps_set_param(ps_insert_observations_insert, 8, i.getManualComment());
				PSQLutils.ps_set_param(ps_insert_observations_insert, 9, i.getZygosity());
				PSQLutils.ps_addBatch(ps_insert_observations_insert);
			} else if (i.getIndelType() == Indel.DELETE) {
				PSQLutils.ps_set_param(ps_get_delete_id, 1, i.getChromosome());
				PSQLutils.ps_set_param(ps_get_delete_id, 2, i.getIndelStart());
				PSQLutils.ps_set_param(ps_get_delete_id, 3, i.getIndelLength());
				int indel_id = PSQLutils.ps_get_count(ps_get_delete_id);
				if (indel_id == 0) {
					LB.error("deletion found without a matching del_id, should have already been inserted/located");
					LB.die();
				}
				PSQLutils.ps_set_param(ps_insert_observations_delete, 1, indel_id);
				PSQLutils.ps_set_param(ps_insert_observations_delete, 2, library_id);
				PSQLutils.ps_set_param(ps_insert_observations_delete, 3, i.getQuality());
				PSQLutils.ps_set_param(ps_insert_observations_delete, 4, aligner_id);
				PSQLutils.ps_set_param(ps_insert_observations_delete, 5, snp_caller_ver);
				PSQLutils.ps_set_param(ps_insert_observations_delete, 6, i.getRefCov());
				PSQLutils.ps_set_param(ps_insert_observations_delete, 7, i.getIndelCov());
				PSQLutils.ps_set_param(ps_insert_observations_delete, 8, i.getManualComment());
				PSQLutils.ps_set_param(ps_insert_observations_delete, 9, i.getZygosity());
				PSQLutils.ps_addBatch(ps_insert_observations_delete);
			}
		}
		
		rows = PSQLutils.ps_executeBatch(ps_insert_observations_insert);
		sum = processRows(rows);		 
		LB.notice("total new insert observation rows inserted :     " + sum );
			
		rows = PSQLutils.ps_executeBatch(ps_insert_observations_delete);
		sum = processRows(rows);
		LB.notice("total new delete observation rows inserted :     " + sum );
		
	}


	public void checkIndels(ArrayList<Indel> indels) {

		LB.notice(indels.size() + " indels to process");
			
	
		Collections.sort(indels);
		ArrayList<Indel> indels_uniq = new ArrayList<Indel>();
		Indel li = new Indel("", -1, -1, -1, -1, "", "", -1, -1, -1, Indel.DELETE, -1d, -1);
		int count_del = 0;
		for (Indel i: indels) {
			if (li.compareTo(i) != 0) {
				indels_uniq.add(i);
				li = i;
			} else {
				count_del += 1;		//do not copy over.
			}
		}
		indels.clear();
		if (count_del > 0) {
			LB.warning(count_del + " indels were filtered as duplicates");
		}
		
		
		create_ps_find_new_inserts_detailed();
		create_ps_find_new_deletes_detailed();
		create_ps_find_new_inserts_full();
		create_ps_find_new_deletes_full();	

		int abnormalInserts = 0, abnormalDeletes = 0;
		int missingInserts = 0, missingDeletes = 0;
		for (Indel i: indels_uniq) {
			if (i.getIndelType() == Indel.INSERT) {
				/*
					this is for testing to see whether there exists indels with equal coordinates 
						(and sequence) but different region_start and region_end 
				*/
					
				PSQLutils.ps_set_param(ps_find_new_inserts_detailed, 1, i.getChromosome());  //chromosome
				PSQLutils.ps_set_param(ps_find_new_inserts_detailed, 2, i.getIndelStart());  //start_post
				PSQLutils.ps_set_param(ps_find_new_inserts_detailed, 3, i.getIndelSeq());  //sequence
				PSQLutils.ps_set_param(ps_find_new_inserts_detailed, 4, i.getRegionStart());  //sequence
				PSQLutils.ps_set_param(ps_find_new_inserts_detailed, 5, i.getRegionEnd());  //sequence
				if (PSQLutils.ps_get_count(ps_find_new_inserts_detailed) != 0) {
					//There are inserts in the data base with similar coordinates but different
					abnormalInserts ++;
					PSQLutils.ps_set_param(ps_find_new_inserts_full, 1, i.getChromosome());  //chromosome
					PSQLutils.ps_set_param(ps_find_new_inserts_full, 2, i.getIndelStart());  //start_post
					PSQLutils.ps_set_param(ps_find_new_inserts_full, 3, i.getIndelSeq());  //length
					PSQLutils.ps_set_param(ps_find_new_inserts_full, 4, i.getRegionStart());  //sequence
					PSQLutils.ps_set_param(ps_find_new_inserts_full, 5, i.getRegionEnd());  //sequence
					
					if (PSQLutils.ps_get_count(ps_find_new_inserts_full) == 0) {
						missingInserts ++; 
						//LB.notice("missing insert: " + i);
					}

				}
					
			}
			else if (i.getIndelType() == Indel.DELETE){
				/*
				this is for testing to see whether there exists indels with equal coordinates 
					(and sequence) but different region_start and region_end 
				 */
				
				PSQLutils.ps_set_param(ps_find_new_deletes_detailed, 1, i.getChromosome());  //chromosome
				PSQLutils.ps_set_param(ps_find_new_deletes_detailed, 2, i.getIndelStart());  //start_post
				PSQLutils.ps_set_param(ps_find_new_deletes_detailed, 3, i.getIndelLength());  //length
				PSQLutils.ps_set_param(ps_find_new_deletes_detailed, 4, i.getRegionStart());  //sequence
				PSQLutils.ps_set_param(ps_find_new_deletes_detailed, 5, i.getRegionEnd());  //sequence
				if (PSQLutils.ps_get_count(ps_find_new_deletes_detailed) != 0) {
				//There are deletes in the data base that with similary coordinates but different
					abnormalDeletes ++;
					//LB.notice("Abnormal insert: " + i);
					PSQLutils.ps_set_param(ps_find_new_deletes_full, 1, i.getChromosome());  //chromosome
					PSQLutils.ps_set_param(ps_find_new_deletes_full, 2, i.getIndelStart());  //start_post
					PSQLutils.ps_set_param(ps_find_new_deletes_full, 3, i.getIndelLength());  //length
					PSQLutils.ps_set_param(ps_find_new_deletes_full, 4, i.getRegionStart());  //sequence
					PSQLutils.ps_set_param(ps_find_new_deletes_full, 5, i.getRegionEnd());  //sequence
					
					if (PSQLutils.ps_get_count(ps_find_new_deletes_full) == 0) {
						missingDeletes ++; 
						//LB.notice("missing delete: " + i);
					}
				}
			}
			else{
				LB.error("The event must be either insertion or deletion" );
				LB.die();
			}
		}
		
		LB.notice("Abnormal inserts:" + abnormalInserts);
		LB.notice("Abnormal deletes:" + abnormalDeletes);
		LB.notice("Mising inserts:" + missingInserts);
		LB.notice("Missing deletes:" + missingDeletes);

	}


	private int processRows(int[] rows) {
		int sum = 0;
		for (int r : rows) {
			if (r == PreparedStatement.EXECUTE_FAILED) {
				LB.error("Prepared statement threw Execute Failed Error...  Rolling Back transaction.");
				String w = "ROLLBACK WORK";
				pr.run_SQL(w);
				LB.die();
			} else if (r == PreparedStatement.SUCCESS_NO_INFO) {
				LB.warning("Execute of prepared statement worked, but no row count available.");
			} else { 
				sum += r;
			}
		}
		return sum;
	}
}
