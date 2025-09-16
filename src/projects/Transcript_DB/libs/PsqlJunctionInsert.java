package src.projects.Transcript_DB.libs;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.HashSet;


import src.lib.ioInterfaces.Log_Buffer;
import src.projects.Transcript_DB.objects.Junction;
import src.projects.VariationDatabase.libs.PSQLroutines;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.objects.Library;


/**
 * 
 * @author afejes
 * @version $Revision: 3280 $
 */
public class PsqlJunctionInsert {
	private static Log_Buffer LB = null;
	private static boolean display_version = true;
	private PSQLroutines pr = null;

	private static PreparedStatement ps_insert_observations_junction;
	private static PreparedStatement ps_find_new_junctions;
	private static PreparedStatement ps_find_new_observation_junctions;
	private static PreparedStatement ps_insert_new_junctions;
	private static PreparedStatement ps_get_junction_id;
	
	public PsqlJunctionInsert(Log_Buffer logbuffer, String psql_file) {
		LB = logbuffer; 
		if (display_version) {
			LB.Version("Psql Junction Insert", "$Revision: 3280 $");
			display_version = false;
		}
		pr = new PSQLroutines(LB, psql_file, "Transcript_db");	
	}

	
	public void close() {
		pr.close();
		if (ps_insert_observations_junction!= null) {
			PSQLutils.ps_close(ps_insert_observations_junction);
		}
		if (ps_find_new_junctions != null) {
			PSQLutils.ps_close(ps_find_new_junctions);
		}
		if (ps_find_new_observation_junctions != null) {
			PSQLutils.ps_close(ps_find_new_observation_junctions);
		}

		if (ps_insert_new_junctions != null) {
			PSQLutils.ps_close(ps_insert_new_junctions);
		}
		if (ps_get_junction_id != null) {
			PSQLutils.ps_close(ps_get_junction_id);
		}
	}
	
	
	private void create_ps_insert_observations_junction() {
		//AL: change the query accordingly 
		if (ps_insert_observations_junction == null) {
			String psio = "INSERT INTO junction_observations " +
					"(junction_id, library_id, read_count, aligner_id, notes) values " +
					"(?, ?, ?, ?, ?)";
			ps_insert_observations_junction = pr.ps_create(psio);
		} else {
			return;
		}
	}	


	private void create_ps_insert_new_junctions() {
		if (ps_insert_new_junctions == null) {
			String psins = "INSERT INTO junctions (genome, chromosome, start_position, end_position) values " +
					"( ?, ?, ?, ?)";
			ps_insert_new_junctions = pr.ps_create(psins);
		} else {
			return;
		}
	}

	private void create_ps_find_new_junctions() {
		if (ps_find_new_junctions == null) {
			String psfns = "SELECT count(*) from junctions where genome = ? AND chromosome = ? " +
				"AND start_position = ? AND end_position= ? ";
			ps_find_new_junctions = pr.ps_create(psfns);
		} else {
			return;
		}
	}

	private void create_ps_find_new_observation_junctions() {
		if (ps_find_new_observation_junctions == null) {
			String psfns = "SELECT count(*) from junction_observations where junction_id = ? AND library_id = ? " +
				"AND aligner_id = ? ";
			ps_find_new_observation_junctions = pr.ps_create(psfns);
		} else {
			return;
		}
	}

	private void create_ps_get_junction_id() {
		if (ps_get_junction_id == null) {
			String psgsi = "SELECT junction_id from junctions where genome = ? AND chromosome = ? " +
				"AND start_position = ? AND end_position = ? ";
			ps_get_junction_id = pr.ps_create(psgsi);
		} else {
			return;
		}
	}
	
	
	// ESCA-JAVA0138:
	/**
	 * 
	 * @param aligner
	 * @param aligner_ver
	 * @return
	 */
	public int get_aligner_id(String aligner, String aligner_ver) {
		
		int aligner_id = -1;
		int aligner_p_ins = 0;
		String query0 = "SELECT aligner_id FROM aligner_param WHERE " +
					"aligner = '" 		+ aligner 		 + "' AND " + 
					"aligner_ver = '" 	+ aligner_ver + "'";
			
		ResultSet r0 = pr.select_statement(query0);	
		
		if (!PSQLutils.do_next(r0)) {	 									//if it doesn't exist yet
			String ins0 = "INSERT INTO aligner_param (aligner, aligner_ver) VALUES ('" + aligner +
						"','" + aligner_ver + "')";
			aligner_p_ins += 1;
			pr.run_SQL(ins0);
			String query1 = "SELECT aligner_id FROM aligner_param WHERE " +
						"aligner = '" 		+ aligner 		 + "' AND " + 
						"aligner_ver = '" 	+ aligner_ver	 + "'";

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

	// ESCA-JAVA0138: ignore too many parametrs
	public void insertJunctions(ArrayList <Junction> junctions, String genome,
			String aligner, String aligner_ver, 
			String name, String reference,
			int read_length, int read_length_alt,
			boolean cancer, String file_location,
			String contact, String protocol, boolean cell_line, 
			String platform, String keywords) {

		LB.notice(junctions.size() + " junctions to process");
			
		int platform_id = get_platform_id(platform);
		
		Library l = new Library(name, reference, read_length,
				read_length_alt, cancer, file_location, contact, protocol,
				cell_line, platform_id, keywords);
		
		int aligner_id = get_aligner_id(aligner, aligner_ver);
		int library_id = get_library_id(name, l);
		
		create_ps_insert_observations_junction();
		create_ps_insert_new_junctions();
		create_ps_get_junction_id();
		create_ps_find_new_junctions();
		create_ps_find_new_observation_junctions();
		
		
		LB.notice("Set 'BEGIN WORK', locking Junction table and inserting new Junction rows...");
		String w = "BEGIN WORK";
		pr.run_SQL(w);

		w = "LOCK TABLE junctions";
		pr.run_SQL(w);
		
		HashSet<String> map_unique_junctions = new HashSet<String>(junctions.size());
		HashSet<String> map_inserted_junctions= new HashSet<String>(junctions.size());
		
		for (Junction j : junctions) {
			String index = j.toString();
			if (!map_unique_junctions.contains(index)) {
				map_unique_junctions.add(index);
			}
		}
		
		for (String g: map_unique_junctions) {
			//if junction table does not contain a record with those coordinates,
			String[] details = g.split("\t");
			PSQLutils.ps_set_param(ps_find_new_junctions, 1, genome);
			PSQLutils.ps_set_param(ps_find_new_junctions, 2, details[0]);  //chromosome
			PSQLutils.ps_set_param(ps_find_new_junctions, 3, Integer.valueOf(details[1]));  //start_position
			PSQLutils.ps_set_param(ps_find_new_junctions, 4, Integer.valueOf(details[2]));//end_position
			map_inserted_junctions.add(g);
				
			if (PSQLutils.ps_get_count(ps_find_new_junctions) == 0) {	 	
				PSQLutils.ps_set_param(ps_insert_new_junctions, 1, genome);
				PSQLutils.ps_set_param(ps_insert_new_junctions, 2, details[0]); //chromosome
				PSQLutils.ps_set_param(ps_insert_new_junctions, 3, Integer.valueOf(details[1])); //start_position
				PSQLutils.ps_set_param(ps_insert_new_junctions, 4, Integer.valueOf(details[2])); //end_position
				PSQLutils.ps_addBatch(ps_insert_new_junctions);
			}				
		}
		
		/* exectuing the insertion queries*/
		int[] rows = PSQLutils.ps_executeBatch(ps_insert_new_junctions);
		int sum = 0;
		for (int r : rows) {
			if (r == PreparedStatement.EXECUTE_FAILED) {
				LB.error("Prepared statement threw Execute Failed Error...  Rolling Back transaction.");
				w = "ROLLBACK WORK";
				pr.run_SQL(w);
				LB.die();
			} else if (r == PreparedStatement.SUCCESS_NO_INFO) {
				LB.warning("Execute of prepared statement worked, but no row count available.");
			} else { 
				sum += r;
			}
		}
		LB.notice("total new junction rows inserted :     " + sum );
		
		w = "COMMIT WORK";
		pr.run_SQL(w);
		
		for (String g:map_unique_junctions) {
			String[] details = g.split("\t");
			PSQLutils.ps_set_param(ps_get_junction_id, 1, genome);
			PSQLutils.ps_set_param(ps_get_junction_id, 2, details[0]);
			PSQLutils.ps_set_param(ps_get_junction_id, 3, Integer.valueOf(details[1]));
			PSQLutils.ps_set_param(ps_get_junction_id, 4, Integer.valueOf(details[2]));
			int junction_id = PSQLutils.ps_get_count(ps_get_junction_id);
			if (junction_id == 0) {
				continue;
			}

			//for now I won't check for duplicates to speed things up
			
			//PSQLutils.ps_set_param(ps_find_new_observation_junctions, 1, junction_id);  
			//PSQLutils.ps_set_param(ps_find_new_observation_junctions, 2, library_id);  
			//PSQLutils.ps_set_param(ps_find_new_observation_junctions, 3, aligner_id);
			//if (PSQLutils.ps_get_count(ps_find_new_observation_junctions) == 0) {
				PSQLutils.ps_set_param(ps_insert_observations_junction, 1, junction_id);
				PSQLutils.ps_set_param(ps_insert_observations_junction, 2, library_id);
				PSQLutils.ps_set_param(ps_insert_observations_junction, 3, Integer.valueOf(details[3])); //read count
				PSQLutils.ps_set_param(ps_insert_observations_junction, 4, aligner_id);
				PSQLutils.ps_set_param(ps_insert_observations_junction, 5, keywords);
				PSQLutils.ps_addBatch(ps_insert_observations_junction);
			//}
		}
		
		w = "BEGIN WORK";
		pr.run_SQL(w);
		rows = PSQLutils.ps_executeBatch(ps_insert_observations_junction);
		sum = 0;
		for (int r : rows) {
			if (r == PreparedStatement.EXECUTE_FAILED) {
				LB.error("Prepared statement threw Execute Failed Error...  Rolling Back transaction.");
				w = "ROLLBACK WORK";
				pr.run_SQL(w);
				LB.die();
			} else if (r == PreparedStatement.SUCCESS_NO_INFO) {
				LB.warning("Execute of prepared statement worked, but no row count available.");
			} else {
				sum += r;
			}
		}
		w = "COMMIT WORK";
		pr.run_SQL(w);
		LB.notice("total new insert observation rows inserted :     " + sum );	
	}
}
