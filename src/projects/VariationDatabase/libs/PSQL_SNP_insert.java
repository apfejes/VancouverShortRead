package src.projects.VariationDatabase.libs;

import java.io.IOException;
import java.io.PushbackReader;
import java.io.StringReader;
import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.sql.SQLException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;

import org.postgresql.copy.CopyManager;

import src.lib.Time;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;
import src.projects.VariationDatabase.objects.Library;

/**
 * Class for performing inserts into the Variation database for SNPs.
 * @author afejes
 * @version $Revision: 3678 $
 */
public class PSQL_SNP_insert {

	private static Log_Buffer LB = null;
	private static boolean display_version = true;
	private PSQLroutines pr = null;

	private static PreparedStatement ps_insert_observations;
	private static PreparedStatement ps_find_new_snps;
	private static PreparedStatement ps_insert_new_snps;
	private static PreparedStatement ps_insert_new_snps_return_key;
	private static PreparedStatement ps_get_snp_id;
	private static PreparedStatement ps_set_sample_id;
	private static HashMap <String, Long> snpKeyToIdMap = null;

	public PSQL_SNP_insert(Log_Buffer logbuffer, String psql_file, String db_name) {
		LB = logbuffer; 
		if (display_version) {
			LB.Version("PSQL_SNP_insert", "$Revision: 3678 $");
			display_version = false;
		}
		pr = new PSQLroutines(LB, psql_file, db_name);	
	}


	public void close() {
		pr.close();
		if (ps_insert_observations != null) {
			PSQLutils.ps_close(ps_insert_observations);
		}
		if (ps_find_new_snps != null) {
			PSQLutils.ps_close(ps_find_new_snps);
		}
		if (ps_insert_new_snps != null) {
			PSQLutils.ps_close(ps_insert_new_snps);
		}
		if (ps_insert_new_snps_return_key != null) {
			PSQLutils.ps_close(ps_insert_new_snps_return_key);
		}

		if (ps_get_snp_id != null) {
			PSQLutils.ps_close(ps_get_snp_id);
		}
		if (ps_set_sample_id != null) {
			PSQLutils.ps_close(ps_set_sample_id);
		}
	}


	private void create_ps_insert_observations() {
		if (ps_insert_observations == null) {
			String psio = "INSERT INTO observations " +
			"(snp_id, library_id, coverage, canonical_obs, variation_obs, quality, Homozygous, aligner_id) " +
			"VALUES (?, ?, ?, ?, ?, ?, ?, ? )";
			ps_insert_observations = pr.ps_create(psio);
		} else {
			return;
		}
	}	

	private void create_ps_insert_new_snps() {
		if (ps_insert_new_snps == null) {
			String psins = "INSERT INTO snp (chromosome, position, canonical, observed) VALUES " +
			"( ?, ?, ?, ?)";
			ps_insert_new_snps = pr.ps_create(psins);
		} else {
			return;
		}
	}

	private void create_ps_insert_new_snps_return_key() {
		if (ps_insert_new_snps_return_key == null) {
			String psins = "INSERT INTO snp (chromosome, position, canonical, observed) VALUES " +
			"( ?, ?, ?, ?) RETURNING snp_id";
			ps_insert_new_snps_return_key = pr.ps_create(psins);
		} else {
			return;
		}
	}

	private void create_ps_find_new_snps() {
		if (ps_find_new_snps == null) {
			String psfns = "SELECT count(*) from snp where chromosome = ? AND position = ? " +
			"AND canonical = ? AND observed = ? ";
			ps_find_new_snps = pr.ps_create(psfns);
		} else {
			return;
		}
	}

	private void create_ps_get_snp_id() {
		if (ps_get_snp_id == null) {
			String psgsi = "SELECT snp_id from snp where chromosome = ? AND position = ? " +
			"AND canonical = ? AND observed = ? ";
			ps_get_snp_id = pr.ps_create(psgsi);
		} else {
			return;
		}
	}

	private void create_ps_bind_library() {
		if (ps_set_sample_id == null) {
			String psgsi = "UPDATE library set sample_id = ? where library_id = ?";
			ps_set_sample_id = pr.ps_create(psgsi);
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
	 * Get sample_id for a library Id, if found.  If not found, a null is returned.
	 * 
	 * @param library_id
	 * @return
	 */

	public int get_sample_id(int library_id) {
		String q = "select name from library where library_id = " + library_id;
		ResultSet r = pr.select_statement(q);
		String name  = null;
		if (!PSQLutils.do_next(r)) {
			return -1;
		} else {
			name = PSQLutils.get_field_String(r, "name");
		}
		PSQLutils.close_resultset(r);

		String q2 = "select sample_id from sample where original_source_name = '" + name + "'";
		ResultSet r2 = pr.select_statement(q2);
		if (!PSQLutils.do_next(r2)) {
			return -1;
		} else {
			return PSQLutils.get_field_Integer(r2, "sample_id");
		}
	}

	public void bind_library_to_sample(int library_id, int sample_id) {
		if (library_id == -1) {
			LB.warning("Invalid Library id for binding library to sample: -1");			
		}
		if (sample_id == -1) {
			LB.warning("Could not set sample id (" + sample_id + ") for library_id " + library_id );			
		}	
		create_ps_bind_library();
		PSQLutils.ps_set_param(ps_set_sample_id, 1, sample_id);
		PSQLutils.ps_set_param(ps_set_sample_id, 2, library_id);			
		PSQLutils.ps_executeUpdate(ps_set_sample_id);
	}




	/**
	 * 
	 * @param snps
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
	public void insert_SNPs_fast_using_copy(ArrayList<SNP> snps, int min_aln_qual, 
			int min_base_qual, String aligner,
			String aligner_ver, String snp_caller, String snp_caller_ver,
			String name, String reference, int read_length,
			int read_length_alt, boolean cancer, String file_location,
			String contact, String protocol, boolean cell_line,
			String platform, String keywords) {

		LB.notice(snps.size() + " snps to process");

		int platform_id = get_platform_id(platform);

		Library l = new Library(name, reference, read_length, read_length_alt,
				cancer, file_location, contact, protocol, cell_line,
				platform_id, keywords);

		int aligner_id = get_aligner_id(aligner, aligner_ver, snp_caller, snp_caller_ver, min_aln_qual, min_base_qual);
		int library_id = get_library_id(name, l);
		int sample_id = get_sample_id(library_id);

		bind_library_to_sample(library_id, sample_id);

		create_ps_insert_observations();
		create_ps_insert_new_snps_return_key();
		create_ps_get_snp_id();



		LB.notice("Set 'BEGIN WORK', locking SNP table and inserting new snp rows...");
		String w = "BEGIN WORK";
		pr.run_SQL(w);

		w = "LOCK TABLE snplock";
		pr.run_SQL(w);

		HashSet<String> map_unique_snps = new HashSet<String>(snps.size());

		for (SNP s : snps) {
			String index = s.toKey();
			if (!map_unique_snps.contains(index)) {
				map_unique_snps.add(index);
			} else {
				LB.warning("Duplicate snp found in snp file: " + s.toKey());
			}
		}
		int sum = 0;
		long t = System.currentTimeMillis();
		for (String g: map_unique_snps) {

			//if snp table does not contain a record with those coordinates,
			String[] details = g.split("\t");
			if (details.length < 4){
				LB.error("snp key has less than four fields" + g);
				continue;
			}
			if (!SNPpositionExists(g)) {

				PSQLutils.ps_set_param(ps_insert_new_snps_return_key, 1, details[0]);
				PSQLutils.ps_set_param(ps_insert_new_snps_return_key, 2, Integer.valueOf(details[1]));
				PSQLutils.ps_set_param(ps_insert_new_snps_return_key, 3, details[3].charAt(0));
				PSQLutils.ps_set_param(ps_insert_new_snps_return_key, 4, details[2].charAt(0));
				ResultSet rs = PSQLutils.ps_get_resultset(ps_insert_new_snps_return_key);
				if (PSQLutils.do_next(rs)){
					snpKeyToIdMap.put(g, PSQLutils.get_field_Long(rs, "snp_id"));
					sum ++;
					if (sum % 10000 == 0){
						LB.debug( sum + " snp positions were imported");
					}
				} else {
					LB.warning("snp_id was not returned for " + g + "\tit may not have been inserted");
				}
				PSQLutils.close_resultset(rs);
				sum++;
				//LB.debug(g + " does not exists");
			} 
		}

		int batchSize = 30000;
		w = "COMMIT WORK";
		pr.run_SQL(w);
		LB.notice("Work committed (snp table unlocked) - total new snp rows inserted :     " + sum + " in " + Time.TimeTaken(t));
		LB.notice("Importing the observations:     " + snps.size());
		t = System.currentTimeMillis();
		int c = 0;
		StringBuilder sb = new StringBuilder();
		CopyManager cpManager = pr.getCopyAPI();
		PushbackReader reader = new PushbackReader( new StringReader(""), batchSize * 8 * 20);  

		for (SNP s : snps) {
			Long snp_id = snpKeyToIdMap.get(s.get_chromosome() + "\t" + s.get_position() + "\t" + s.get_new_base() + "\t" + s.get_snp_cannonical());
			if (snp_id == null){
				LB.error("The SNP position should have been inserted in the last step but is not found now");
				LB.die();
			}
			//obs_id   | library_id | snp_id  | coverage | canonical_obs | variation_obs | quality | homozygous | aligner_id | pipeline_ver | manual_comment | date_stamp 
			sb.append(library_id).append(",")
			.append(snp_id).append(",")
			.append(s.get_total_coverage()).append(",")
			.append(s.get_coverage_ref()).append(",")
			.append(s.get_coverage_snp()).append(",")
			.append(s.get_quality()).append(",")
			.append(s.get_hetrozygous()).append(",")
			.append(aligner_id).append("\n");

			if (++c % batchSize == 0){
				LB.debug("processed " + c);
				try {
					reader.unread( sb.toString().toCharArray() );
					cpManager.copyIn("COPY observations (library_id, snp_id, coverage, canonical_obs, variation_obs, quality, homozygous, aligner_id) FROM STDIN WITH CSV ", reader );
				} catch (IOException e) {
					LB.error("An I/O exception occurred during copy statement" + e);
					e.printStackTrace();
					LB.die();
				} catch (SQLException e) {
					LB.error("An SQL exception occurred during copy statement" + e);
					e.printStackTrace();
					LB.die();
				}

				sb.delete(0,sb.length());
			}
		}

		try {
			reader.unread( sb.toString().toCharArray() );
			cpManager.copyIn("COPY observations (library_id, snp_id, coverage, canonical_obs, variation_obs, quality, homozygous, aligner_id) FROM STDIN WITH CSV ", reader );

		} catch (IOException e) {
			LB.error("An I/O exception occurred during copy statement" + e);
			e.printStackTrace();
			LB.die();
		} catch (SQLException e) {
			LB.error("An SQL exception occurred during copy statement" + e);
			e.printStackTrace();
			LB.die();
		}

		LB.notice("total new observation rows inserted :     " + c );		
	}

	/**
	 * 
	 * @param snps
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
	public void insert_SNPs_fast(ArrayList<SNP> snps, int min_aln_qual, 
			int min_base_qual, String aligner,
			String aligner_ver, String snp_caller, String snp_caller_ver,
			String name, String reference, int read_length,
			int read_length_alt, boolean cancer, String file_location,
			String contact, String protocol, boolean cell_line,
			String platform, String keywords) {

		LB.notice(snps.size() + " snps to process");

		int platform_id = get_platform_id(platform);

		Library l = new Library(name, reference, read_length, read_length_alt,
				cancer, file_location, contact, protocol, cell_line,
				platform_id, keywords);

		int aligner_id = get_aligner_id(aligner, aligner_ver, snp_caller, snp_caller_ver, min_aln_qual, min_base_qual);
		int library_id = get_library_id(name, l);
		int sample_id = get_sample_id(library_id);

		bind_library_to_sample(library_id, sample_id);

		create_ps_insert_observations();
		create_ps_insert_new_snps_return_key();
		create_ps_get_snp_id();



		LB.notice("Set 'BEGIN WORK', locking SNP table and inserting new snp rows...");
		String w = "BEGIN WORK";
		pr.run_SQL(w);

		w = "LOCK TABLE snplock";
		pr.run_SQL(w);

		HashSet<String> map_unique_snps = new HashSet<String>(snps.size());

		for (SNP s : snps) {
			String index = s.toKey();
			if (!map_unique_snps.contains(index)) {
				map_unique_snps.add(index);
			} else {
				LB.warning("Duplicate snp found in snp file: " + s.toKey());
			}
		}
		int sum = 0;
		long t = System.currentTimeMillis();
		for (String g: map_unique_snps) {

			//if snp table does not contain a record with those coordinates,
			String[] details = g.split("\t");
			if (details.length < 4){
				LB.error("snp key has less than four fields" + g);
				continue;
			}
			if (!SNPpositionExists(g)) {

				PSQLutils.ps_set_param(ps_insert_new_snps_return_key, 1, details[0]);
				PSQLutils.ps_set_param(ps_insert_new_snps_return_key, 2, Integer.valueOf(details[1]));
				PSQLutils.ps_set_param(ps_insert_new_snps_return_key, 3, details[3].charAt(0));
				PSQLutils.ps_set_param(ps_insert_new_snps_return_key, 4, details[2].charAt(0));
				ResultSet rs = PSQLutils.ps_get_resultset(ps_insert_new_snps_return_key);
				if (PSQLutils.do_next(rs)){
					snpKeyToIdMap.put(g, PSQLutils.get_field_Long(rs, "snp_id"));
					sum ++;
					if (sum % 10000 == 0){
						LB.debug( sum + " snp positions were imported");
					}
				} else {
					LB.warning("snp_id was not returned for " + g + "\tit may not have been inserted");
				}
				PSQLutils.close_resultset(rs);
				sum++;
				//LB.debug(g + " does not exists");
			} 
		}

		w = "COMMIT WORK";
		pr.run_SQL(w);
		LB.notice("Work committed (snp table unlocked) - total new snp rows inserted :     " + sum + " in " + Time.TimeTaken(t));
		LB.notice("Importing the observations:     " + snps.size());
		t = System.currentTimeMillis();
		int c = 0;
		for (SNP s : snps) {
			Long snp_id = snpKeyToIdMap.get(s.get_chromosome() + "\t" + s.get_position() + "\t" + s.get_new_base() + "\t" + s.get_snp_cannonical());
			if (snp_id == null){
				LB.error("The SNP position should have been inserted in the last step but is not found now");
				LB.die();
			}
			if (++c % 100000 == 0){
				LB.debug("processed " + c);
			}
			PSQLutils.ps_set_param(ps_insert_observations, 1, snp_id);
			PSQLutils.ps_set_param(ps_insert_observations, 2, library_id);
			PSQLutils.ps_set_param(ps_insert_observations, 3, s.get_total_coverage());
			PSQLutils.ps_set_param(ps_insert_observations, 4, s.get_coverage_ref());
			PSQLutils.ps_set_param(ps_insert_observations, 5, s.get_coverage_snp());
			PSQLutils.ps_set_param(ps_insert_observations, 6, s.get_quality());
			PSQLutils.ps_set_param(ps_insert_observations, 7, s.get_hetrozygous());
			PSQLutils.ps_set_param(ps_insert_observations, 8, aligner_id);
			PSQLutils.ps_addBatch(ps_insert_observations);
		}


		w = "BEGIN WORK";
		pr.run_SQL(w);
		t = System.currentTimeMillis();
		LB.debug("executing insert batch");
		int [] rows = PSQLutils.ps_executeBatch(ps_insert_observations);
		sum = 0;		
		LB.debug("executing insert batch done in " + Time.TimeTaken(t));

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
		LB.notice("commiting work");
		pr.run_SQL(w);
		LB.notice("total new observation rows inserted :     " + sum );		
	}


	private boolean SNPpositionExists(String snpKey) {

		if (snpKeyToIdMap == null){
			getSNPKeyToIdMap();
		}
		return snpKeyToIdMap.containsKey(snpKey);
	}

	/**
	 * setting the snp_key (ie. chr, position, obs, ref) to the snp_id 
	 */

	private void getSNPKeyToIdMap() {
		snpKeyToIdMap = new HashMap <String, Long> ();
		ResultSet rs = pr.select_statement("select count(snp_id) from snp");
		int totalSnps = 0;
		if (PSQLutils.do_next(rs)){
			totalSnps =   PSQLutils.get_field_Integer(rs, 1);
		}
		PSQLutils.close_resultset(rs);
		rs = pr.select_statement_large_query("select * from snp");
		int n = 0;
		while (PSQLutils.do_next(rs)){
			if (++n % 1000000 == 0){
				LB.debug("retreived " + n + "/" + totalSnps + " snp locations");
			}
			snpKeyToIdMap.put(PSQLutils.get_field_String(rs, "chromosome") + "\t" +
					PSQLutils.get_field_Integer(rs, "position") + "\t" +
					PSQLutils.get_field_String(rs, "observed") + "\t" +
					PSQLutils.get_field_String(rs, "canonical"), PSQLutils.get_field_Long(rs, "snp_id"));
		}

		PSQLutils.close_resultset(rs);

	}


	// ESCA-JAVA0138:
	public void insert_dbSNP(ArrayList<SNP> snps) {
		LB.notice(snps.size() + " snps to process");
		int tmp_rec_ins = 0;
		LB.notice("Create temporary table with all SNPs."); 
		String table_name = "tmp_snp_tbl_dbSNP_import";
		String q1 = "CREATE TEMPORARY TABLE " + table_name + " (" + 
		"chromosome text, " + 
		"position integer, " + 
		"canonical char, " +
		"observed char, " +
		"misc text)";
		pr.run_SQL(q1);

		boolean first = true;

		StringBuffer q_1 = new StringBuffer();
		q_1.append("INSERT INTO " + table_name + " (chromosome, position, canonical, observed, misc) VALUES ");

		for (SNP s : snps) { 
			if (first) {
				first = false;
			} else {
				q_1.append(",");
			} 
			q_1.append("('" + s.get_chromosome() + "','" +
					s.get_position() + "','" +
					s.get_snp_cannonical() + "','" +
					s.get_new_base() + "','" +
					s.get_id() + "')");
			tmp_rec_ins +=1;
		}
		int temp_rows = pr.run_SQL(q_1.toString());

		LB.notice("Pushed " + temp_rows + " rows into temporary storage");

		LB.notice("indexing table...");
		String idx_tmp = "create index " + table_name + "_cp on " + table_name + " (chromosome,position);";
		pr.run_SQL(idx_tmp);		

		LB.notice("Set Begin work...");
		String w = "BEGIN WORK";
		pr.run_SQL(w);

		LB.notice("Lock table exclusive...");
		w = "LOCK TABLE snplock";
		pr.run_SQL(w);

		LB.notice("looking for new snp entries");
		String s2 = "INSERT INTO snp (chromosome, position, canonical, observed) (" +
		"SELECT DISTINCT a.chromosome, a.position, a.canonical, a.observed FROM " + table_name + " as a " +
		"LEFT JOIN snp as b on (a.chromosome = b.chromosome AND a.position = b.position " +
		"AND a.canonical = b.canonical AND a.observed = b.observed ) " +
		"WHERE b.snp_id is null)";
		int snp_ins = pr.run_SQL(s2);
		LB.notice ("updating old observations");

		String s3 = "UPDATE annotation SET snp_id = a.snp_id, strand = True, dbSNP = 'Y', " +
		"dbSNP_id = annotation.dbSNP_id || ' ' || b.misc " +
		"FROM snp as a, " + table_name + " as b "+
		"WHERE a.chromosome = b.chromosome AND a.position = b.position " +
		"AND a.canonical = b.canonical AND a.observed = b.observed " +
		"AND annotation.snp_id = a.snp_id";
		int ann_upd = pr.run_SQL(s3);

		LB.notice ("inserting new annotations");
		String s4 = "INSERT INTO annotation (snp_id, strand, dbSNP, notes) " +
		"(SELECT a.snp_id, 'True', 'Y', b.misc " +
		"FROM " + table_name + " as b, snp as a LEFT JOIN annotation as c on (a.snp_id = c.snp_id) " +
		"WHERE a.chromosome = b.chromosome AND a.position = b.position " +
		"AND a.canonical = b.canonical AND a.observed = b.observed AND c.annotation_id IS NULL)";
		int ann_ins = pr.run_SQL(s4);

		LB.notice("End (commit) work...");
		w = "COMMIT WORK";
		pr.run_SQL(w);

		LB.notice("dropping temporary table...");
		String s5 = "DROP TABLE " + table_name;
		pr.run_SQL(s5);

		//print out information
		LB.notice("total snps inserted :             " + snp_ins);
		LB.notice("total annotations updated :       " + ann_upd);
		LB.notice("total annotations inserted :      " + ann_ins);
	}


	/**
	 * 
	 * @param snps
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
	public void insert_SNPs(ArrayList<SNP> snps, int min_aln_qual, 
			int min_base_qual, String aligner,
			String aligner_ver, String snp_caller, String snp_caller_ver,
			String name, String reference, int read_length,
			int read_length_alt, boolean cancer, String file_location,
			String contact, String protocol, boolean cell_line,
			String platform, String keywords) {

		LB.notice(snps.size() + " snps to process");

		int platform_id = get_platform_id(platform);

		Library l = new Library(name, reference, read_length, read_length_alt,
				cancer, file_location, contact, protocol, cell_line,
				platform_id, keywords);

		int aligner_id = get_aligner_id(aligner, aligner_ver, snp_caller, snp_caller_ver, min_aln_qual, min_base_qual);
		int library_id = get_library_id(name, l);
		int sample_id = get_sample_id(library_id);

		bind_library_to_sample(library_id, sample_id);

		create_ps_insert_observations();
		create_ps_insert_new_snps();
		create_ps_get_snp_id();
		create_ps_find_new_snps();



		LB.notice("Set 'BEGIN WORK', locking SNP table and inserting new snp rows...");
		String w = "BEGIN WORK";
		pr.run_SQL(w);

		w = "LOCK TABLE snplock";
		pr.run_SQL(w);

		HashSet<String> map_unique_snps = new HashSet<String>(snps.size());




		for (SNP s : snps) {
			String index = s.toKey();
			if (!map_unique_snps.contains(index)) {
				map_unique_snps.add(index);
			} else {
				LB.warning("Duplicate snp found in snp file: " + s.toKey());
			}
		}
		for (String g: map_unique_snps) {

			//if snp table does not contain a record with those coordinates,
			String[] details = g.split("\t");
			PSQLutils.ps_set_param(ps_find_new_snps, 1, details[0]);
			PSQLutils.ps_set_param(ps_find_new_snps, 2, Integer.valueOf(details[1]));
			PSQLutils.ps_set_param(ps_find_new_snps, 3, details[3].charAt(0));
			PSQLutils.ps_set_param(ps_find_new_snps, 4, details[2].charAt(0));		

			if (PSQLutils.ps_get_count(ps_find_new_snps) == 0) {				
				PSQLutils.ps_set_param(ps_insert_new_snps, 1, details[0]);
				PSQLutils.ps_set_param(ps_insert_new_snps, 2, Integer.valueOf(details[1]));
				PSQLutils.ps_set_param(ps_insert_new_snps, 3, details[3].charAt(0));
				PSQLutils.ps_set_param(ps_insert_new_snps, 4, details[2].charAt(0));
				PSQLutils.ps_addBatch(ps_insert_new_snps);
			}
		}
		int[] rows = PSQLutils.ps_executeBatch(ps_insert_new_snps);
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


		w = "COMMIT WORK";
		pr.run_SQL(w);
		LB.notice("Work committed (snp table unlocked) - total new snp rows inserted :     " + sum );

		for (SNP s : snps) {
			PSQLutils.ps_set_param(ps_get_snp_id, 1, s.get_chromosome());
			PSQLutils.ps_set_param(ps_get_snp_id, 2, s.get_position());
			PSQLutils.ps_set_param(ps_get_snp_id, 3, s.get_snp_cannonical());
			PSQLutils.ps_set_param(ps_get_snp_id, 4, s.get_new_base());
			int snp_id = PSQLutils.ps_get_count(ps_get_snp_id);

			PSQLutils.ps_set_param(ps_insert_observations, 1, snp_id);
			PSQLutils.ps_set_param(ps_insert_observations, 2, library_id);
			PSQLutils.ps_set_param(ps_insert_observations, 3, s.get_total_coverage());
			PSQLutils.ps_set_param(ps_insert_observations, 4, s.get_coverage_ref());
			PSQLutils.ps_set_param(ps_insert_observations, 5, s.get_coverage_snp());
			PSQLutils.ps_set_param(ps_insert_observations, 6, s.get_quality());
			PSQLutils.ps_set_param(ps_insert_observations, 7, s.get_hetrozygous());
			PSQLutils.ps_set_param(ps_insert_observations, 8, aligner_id);
			PSQLutils.ps_addBatch(ps_insert_observations);
		}

		w = "BEGIN WORK";
		pr.run_SQL(w);
		rows = PSQLutils.ps_executeBatch(ps_insert_observations);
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

		LB.notice("total new observation rows inserted :     " + sum );		
	}

}
