package src.projects.VariationDatabase.libs;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.UUID;
import java.util.Vector;

import org.postgresql.PGConnection;
import org.postgresql.copy.CopyManager;

import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;
import src.lib.objects.SNP;
import src.lib.objects.Variation;
import src.projects.VariationDatabase.objects.Library;
import src.projects.VariationDatabase.objects.Location;

// ESCA-JAVA0118:
// ESCA-JAVA0136:
public class PSQLroutines {

	private static Log_Buffer LB = null;
	private static boolean display_version = true;
	private PSQLutils pu = null;
	
	
	private static PreparedStatement get_snpsid_ps_location = null;
	private static PreparedStatement get_insertionid_ps_location = null;
	private static PreparedStatement get_deletionid_ps_location = null;

	public PSQLroutines(Log_Buffer logbuffer, String psql_file, String database) {
		LB = logbuffer;
		if (display_version) {
			LB.Version("PSQLroutines", "$Revision: 3701 $");
			display_version = false;
		}
		pu = new PSQLutils(LB, psql_file, database);
	}

	public CopyManager getCopyAPI(){
 
		return pu.getCopyAPI();
	}

	public PSQLroutines(Log_Buffer logbuffer, PSQLutils psqlu) {
		LB = logbuffer;
		if (display_version) {
			LB.Version("PSQLroutines", "$Revision: 3701 $");
			display_version = false;
		}
		pu = psqlu;
	}

	public void close() {
		pu.close();
		if (get_snpsid_ps_location != null) {
			PSQLutils.ps_close(get_snpsid_ps_location);
			get_snpsid_ps_location = null;
		}
		
	}

	public ResultSet select_statement_large_query(String query){
		return pu.select_statement_large_query(query);
	}
	/* pass through functions */
	public int run_SQL(String query) {
		return pu.run_SQL(query);
	}

	public ResultSet select_statement(String query) {
		return pu.select_statement(query);
	}

	public static boolean do_next(ResultSet rs) {
		return PSQLutils.do_next(rs);
	}

	/* pass through prepared Statement queries */
	public PreparedStatement ps_create(String s) {
		return pu.ps_create(s);
	}

	public static ResultSet ps_get_resultset(PreparedStatement ps) {
		return PSQLutils.ps_get_resultset(ps);
	}

	/**
	 * This function creates a temporary table with snps in it for further
	 * querying.
	 * 
	 * @param snps
	 *            list of snps to be queried
	 * @param table_name
	 *            name of temporary table
	 * 
	 * @return int Number of records placed in temp table.
	 */
	public int create_and_import_snps(ArrayList<SNP> snps, String table_name) {
		/* create temp table */
		String q1 = "CREATE TEMPORARY TABLE " + table_name + " ("
				+ "chromosome text, " + "position integer, "
				+ "canonical char, " + "observed char, " + "coverage integer, "
				+ "canonical_obs integer, " + "variation_obs integer, "
				+ "quality double precision, " + "Homozygous integer)";
		pu.run_SQL(q1);

		/* copy all snps into the table */
		boolean first = true;

		StringBuffer q_1 = new StringBuffer();
		q_1.append("INSERT INTO " + table_name
				+ " (chromosome, position, canonical, observed, coverage, "
				+ "canonical_obs, variation_obs, quality, Homozygous) VALUES ");

		for (SNP s : snps) {
			if (first) {
				first = false;
			} else {
				q_1.append(",");
			}

			q_1.append("('" + s.get_chromosome() + "','" + s.get_position()
					+ "','" + s.get_snp_cannonical() + "','"
					+ s.get_new_base() + "','" + s.get_total_coverage() + "','"
					+ s.get_coverage_ref() + "','" + s.get_coverage_snp()
					+ "','" + s.get_quality() + "','" + s.get_hetrozygous()
					+ "')");
		}
		int rows = pu.run_SQL(q_1.toString());
		return rows;
	}

	/**
	 * This function creates a temporary table with locations in it for further
	 * querying.
	 * 
	 * @param locs
	 *            list of snps to be queried
	 * @param table_name
	 *            name of temporary table
	 * 
	 * @return int Number of records placed in temp table.
	 */
	public int create_and_import_locations(ArrayList<Location> locs,
			String table_name) {
		/* create temp table */
		String q1 = "CREATE TEMPORARY TABLE " + table_name + " ("
				+ "chromosome text, " + "position integer, "
				+ "canonical char, " + "observed char, " + "notes text)";
		pu.run_SQL(q1);

		/* copy all snps into the table */
		boolean first = true;

		StringBuffer q_1 = new StringBuffer();
		q_1.append("INSERT INTO " + table_name
				+ " (chromosome, position, canonical, observed, notes) VALUES ");

		for (Location s : locs) {
			if (first) {
				first = false;
			} else {
				q_1.append(",");
			}

			q_1.append("('" + s.get_chromosome() + "','" + s.get_position()
					+ "','" + s.get_ref() + "','"
					+ s.get_alt() + "','" + 
					((s.get_id() != null) ? s.get_id() + ";" : "") 
					+ 
					((s.get_comment() != null) ? s.get_comment() : "")
					+ "')");
		}
		int rows = pu.run_SQL(q_1.toString());
		return rows;
	}

	public void create_and_import_indel_locations(
			ArrayList<Indel> locs, String table_name) {
		/* create temp table */
		String q1 = "CREATE TEMPORARY TABLE " + table_name + "_insert ("
				+ "ins_id integer, " + "serial_ins_id integer, "
				+ "chromosome text, "
				+ "region_start integer, " + "region_end integer, "
				+ "start_position integer, " + "sequence text, "
				+ "manual_comments text)";

		pu.run_SQL(q1);

		q1 = "CREATE TEMPORARY TABLE " + table_name + "_delete ("
				+ "del_id integer, " + "serial_del_id integer, "
				+ "chromosome text, "
				+ "region_start integer, " + "region_end integer, "
				+ "start_position integer, " + "length integer, "
				+ "manual_comments text)";

		pu.run_SQL(q1);


		/* copy all snps into the table */
		boolean firstIns = true;
		boolean firstDel = true;


		StringBuffer qInsert = new StringBuffer();
		qInsert.append("INSERT INTO " + table_name + "_insert "
				+ "(ins_id, chromosome, region_start, region_end, "
				+ "start_position, sequence, manual_comments) VALUES ");
		StringBuffer qDelete = new StringBuffer();
		qDelete.append("INSERT INTO " + table_name + "_delete (del_id, "
				+ "chromosome, region_start, region_end, start_position, "
				+ "length, manual_comments) VALUES ");

		int insId = 1;
		int delId = 1;

		
		// ESCA-JAVA0049:  ignore depth warning.
		for (Indel s : locs) {
			if (s.getIndelType() == Indel.DELETE) {
				if (firstDel) {
					firstDel = false;
				} else {
					qDelete.append(",");
				}

				qDelete.append("('" + delId + "','" 
						+ s.getChromosome() + "','" + s.getRegionStart()
						+ "','" + s.getRegionEnd() + "','" + s.getIndelStart()
						+ "','" + s.getIndelLength() + "','"
						+ s.getManualComment() + "')");
				delId++;
			} else if (s.getIndelType() == Indel.INSERT) {
				if (firstIns) {
					firstIns = false;
				} else {
					qInsert.append(",");
				}
				qInsert.append("('" + insId + "','"
						+ s.getChromosome() + "','" + s.getRegionStart()
						+ "','" + s.getRegionEnd() + "','" + s.getIndelStart()
						+ "','" + s.getIndelSeq() + "','"
						+ s.getManualComment() + "')");
				insId++;
			} else {
				LB.error("invalid indel type " + s.getIndelType());
			}
		}
		if (!firstDel) {
			pu.run_SQL(qDelete.toString());
		}
		if (!firstIns) {
			pu.run_SQL(qInsert.toString());
		}
	}

	public String search_SNPs(ArrayList<SNP> snps) {

		/*Generate random session id to be used as a random table name*/
		String uuid = UUID.randomUUID().toString(); 
		uuid = uuid.replace("-", "");
		String table_name = "tbl_" + uuid;
		delete_if_exists(table_name);
		int r = create_and_import_snps(snps, table_name);
		LB.notice(r + " snps imported for querying.");
		String results = null; 								// perform query

		String q = "Select a.chromosome, a.position, a.observed, a.canonical, c.dbSNP, c.dbSNP_id, d.library_id "
				+ "d.snp_id, d.coverage, d.canonical_obs, d.variation_obs, d.quality, d.Homozygous "
				+ "from " + table_name	+ " as a, snps as b "
				+ "left join annotation as c on (b.snp_id = c.snp_id) "
				+ "left join observation as d on (b.snp_id = d.snp_id)"
				+ "where a.chromosome = b.chromosome "
				+ "AND a.position = b.position "
				+ "AND a.observed = b.observed ";

		ResultSet rs = pu.select_statement(q);

		while (PSQLutils.do_next(rs)) {
			LB.notice(PSQLutils.get_field_String(rs, "chromosome")
					+ PSQLutils.get_field_String(rs, "position")
					+ PSQLutils.get_field_String(rs, "observed"));
		}

		// TODO: return results of query as a report

		return results;
	}

	public void delete_if_exists(String tbl) {
		tbl = tbl.toLowerCase();
		String query = "SELECT * FROM pg_tables as a WHERE a.tablename='" + tbl	+ "'";
		ResultSet r0 = pu.select_statement(query);
		if (!PSQLutils.do_next(r0)) { // if it doesn't exist yet
			return;
		}
		PSQLutils.close_resultset(r0);
		String query1 = "DROP TABLE " + tbl;
		int t = pu.run_SQL(query1);
		LB.notice("Dropped table " + tbl + " returned with value :" + t);
	}

	public int[] test_for_multiple_aligners_string(int lib_id) {
		
		//first, get all aligners from aligner_param:
		String qAID = "select aligner_id from aligner_param";
		Vector<Integer> aid = new Vector<Integer>();
		Vector<Integer> res = new Vector<Integer>();
		ResultSet r1 = pu.select_statement(qAID);
		while (PSQLutils.do_next(r1)) {
			aid.add(PSQLutils.get_field_Integer(r1, 1));
		}
		String qlo = "select aligner_id from observations where library_id = " + lib_id 
			+ " and aligner_id = ? limit 1";
		String qli = "select aligner_id from obs_ins where library_id = " + lib_id 
		+ " and aligner_id = ? limit 1";
		String qld = "select aligner_id from obs_del where library_id = " + lib_id 
		+ " and aligner_id = ? limit 1";
		PreparedStatement ps1 = pu.ps_create(qlo);
		PreparedStatement ps2 = pu.ps_create(qli);
		PreparedStatement ps3 = pu.ps_create(qld);
		for (Integer a : aid) {
			PSQLutils.ps_set_param(ps1, 1, a);
			ResultSet rs1 = PSQLutils.ps_get_resultset(ps1);
			if (PSQLutils.do_next(rs1)) {
				res.add(a);
				continue;
			}			
			PSQLutils.ps_set_param(ps2, 1, a);
			ResultSet rs2 = PSQLutils.ps_get_resultset(ps2);
			if (PSQLutils.do_next(rs2)) {
				res.add(a);
				continue;
			}
			PSQLutils.ps_set_param(ps3, 1, a);
			ResultSet rs3 = PSQLutils.ps_get_resultset(ps3);
			if (PSQLutils.do_next(rs3)) {
				res.add(a);
			}
		}
		int[] r = new int[res.size()]; 
		for (int i = 0; i < res.size(); i++) {
			r[i] = res.get(i);
		}
		return r;
	}

	public Library get_library_info(String library_name) {

		String query = "SELECT * FROM library WHERE name = '" + library_name + "'";
		Library n = null;
		ResultSet r1 = pu.select_statement(query);
		boolean found = PSQLroutines.do_next(r1);
		if (!found) {
			LB.error("Could not find library : " + library_name);
			LB.error("Please check that the library exists in the database.");
			LB.die();
		}
		n = new Library(PSQLutils.get_field_Integer(r1, "library_id"),
				PSQLutils.get_field_String(r1, "name"),
				PSQLutils.get_field_String(r1, "reference"),  
				PSQLutils.get_field_Integer(r1, "read_length"),
				PSQLutils.get_field_Integer(r1, "read_length_alt"),
				PSQLutils.get_field_Boolean(r1, "cancer"),   
				PSQLutils.get_field_String(r1, "file_location"), 
				PSQLutils.get_field_String(r1, "contact"),
				PSQLutils.get_field_String(r1, "protocol"), 
				PSQLutils.get_field_Boolean(r1, "cell_line"), 
				PSQLutils.get_field_String(r1, "keywords"));
		if (PSQLutils.do_next(r1)) {
			LB.error("too many rows with the same library name.");
			LB.die();
		}
		PSQLutils.close_resultset(r1);
		return n;
	}

	public int get_library_id(String library_name) {

		String query = "SELECT library_id FROM library WHERE name = '"
				+ library_name + "'";
		int id = 0;
		ResultSet r1 = pu.select_statement(query);
		boolean found = PSQLroutines.do_next(r1);
		if (!found) {
			LB.error("Could not find library : " + library_name);
			LB.error("Please check that the library exists in the database.");
			LB.die();
		}
		id = PSQLutils.get_field_Integer(r1, "library_id");
		if (PSQLutils.do_next(r1)) {
			LB.error("too many rows with the same library name.");
			LB.die();
		}
		PSQLutils.close_resultset(r1);
		return id;
	}

	public boolean set_library_info(Library l) {
		int rows = pu.run_SQL(l.update_library_string());
		if (rows == 1) {
			return true;
		} else {
			return false;
		}
	}

	public ResultSet get_library_rs(String library_name) {

		String query = "SELECT library_id FROM library WHERE name = '"
				+ library_name + "'";
		ResultSet r1 = pu.select_statement(query);
		PSQLutils.close_resultset(r1);
		return r1;
	}

	private int create_new_annotation_xlat(String annotation_name) {
		String query = "insert into annotation_XLAT (field_name) VALUES ('"
				+ annotation_name + "')";
		return pu.run_SQL(query);
	}

	public int update_annotation_desc(int xlat_id, String desc) {
		String query = "update annotation_xlat set description = '" + desc
				+ "' where xlat_id = " + xlat_id;
		return pu.run_SQL(query);
	}

	public int get_annotation_xlat_id(String annotation_name) {
		String Query4a = "select count(*) from annotation_XLAT where field_name = '"
				+ annotation_name + "'";
		LB.debug(Query4a);
		int z = pu.get_count(Query4a);
		if (z == 0) {
			LB.warning("data set " + annotation_name
							+ " does not exist in the database. Will create entry in 10 seconds...");
			LB.warning("please press control-c if you do not wish to continue");
			long t0 = System.currentTimeMillis();
			long t1 = System.currentTimeMillis();
			do {
				t1 = System.currentTimeMillis();
			} while ((t1 - t0) < (10000));
			create_new_annotation_xlat(annotation_name);
		}
		String Query4b = "select xlat_id from annotation_XLAT where field_name = '"
				+ annotation_name + "'";
		LB.debug(Query4b);
		ResultSet rs4b = pu.select_statement(Query4b);
		PSQLutils.do_next(rs4b);
		int y = PSQLutils.get_field_Integer(rs4b, "xlat_id");
		PSQLutils.close_resultset(rs4b);
		return y;
	}

	public int[] get_library_ids(String library) {

		String Query2 = "select * from library where name ='" + library + "'";
		ResultSet rs = pu.select_statement(Query2);

		ArrayList<Integer> id_list = new ArrayList<Integer>();

		while (PSQLutils.do_next(rs)) {
			id_list.add(PSQLutils.get_field_Integer(rs, "library_id"));
		}

		int[] lib_id = new int[id_list.size()];
		for (int x = 0; x < id_list.size(); x++) {
			lib_id[x] = id_list.get(x);
		}

		PSQLutils.close_resultset(rs);
		return lib_id;
	}


	public String get_aligner_details(int aligner_id) {

		String Query2 = "select aligner, aligner_ver, snp_caller, snp_caller_ver, "
				+ "min_aln_qual_used, min_base_qual_used"
				+ " from aligner_param where aligner_id = " + aligner_id;
		ResultSet rs = pu.select_statement(Query2);
		PSQLutils.do_next(rs);
		String r = PSQLutils.get_field_String(rs, "aligner") + " ("
				+ PSQLutils.get_field_String(rs, "aligner_ver") + ") - "
				+ PSQLutils.get_field_String(rs, "snp_caller") + " ("
				+ PSQLutils.get_field_String(rs, "snp_caller_ver")
				+ "), min_aln: "
				+ PSQLutils.get_field_String(rs, "min_aln_qual_used")
				+ ", min_base: "
				+ PSQLutils.get_field_String(rs, "min_base_qual_used");
		return r;
	}

	public int get_library_id_with_query(String library) {
		
		String query1 = "select count(*) from library where name='" + library
				+ "'";
		int rows = pu.get_count(query1);

		String Query2 = "select * from library where name ='" + library + "'";
		ResultSet rs = pu.select_statement(Query2);
		int lib_id = 0;

		if (rows > 1) {
			LB.notice("The library name provided has more than one record:");
			while (PSQLutils.do_next(rs)) {
				lib_id = PSQLutils.get_field_Integer(rs, "library_id");
				String name = PSQLutils.get_field_String(rs, "name");
				int platform_id = PSQLutils.get_field_Integer(rs, "platform_id");
				String sub_q_1 = "select name from platform where platform_id = "
						+ platform_id;
				ResultSet sqrs1 = pu.select_statement(sub_q_1);
				PSQLutils.do_next(sqrs1);
				String platform = PSQLutils.get_field_String(sqrs1, "name");
				PSQLutils.close_resultset(sqrs1);
				LB.notice("\t" + lib_id + "\t" + name + "\t" + platform);
			}
			LB.query("Please select the library id (first column) that matches the dataset you would like to query.");
			// open up standard input
			BufferedReader br = new BufferedReader(new InputStreamReader(
					System.in));

			LB.query("Enter the name of the library you wish to update : ");
			try {
				lib_id = Integer.valueOf(br.readLine());
				br.close();
			} catch (IOException ioe) {
				LB.error("IO error trying to read library name!");
				LB.die();
			}

		} else if (rows == 0) {
			LB.error("No rows found for library " + library
							+ ".  Please check that the name of the library is correct.");
			LB.die();

		} else {
			PSQLutils.do_next(rs);
			lib_id = PSQLutils.get_field_Integer(rs, "library_id");
		}

		PSQLutils.close_resultset(rs);
		return lib_id;
	}
	
	public int query_aligner_id(int[] aligner_ids) {

		StringBuffer q = new StringBuffer();
		q.append("select aligner_id, aligner, aligner_ver, snp_caller, snp_caller_ver, "
				+ "min_aln_qual_used, min_base_qual_used, manual_comment"
				+ " from aligner_param where aligner_id in (");
		
		boolean first = true;
		for (int i : aligner_ids) {
			if (!first) {
				q.append(", ");
			} else {
				first = false;
			}
			q.append(i);
		}
		q.append(")");
		
		ResultSet rs = pu.select_statement(q.toString());
			
		int aligner_id = 0;
		LB.notice("The library name provided has more than one aligner:");
		LB.notice("aligner\taligner_ver\tsnp_caller\tsnp_caller_ver\tmin_aln_qual_used\tmin_base_qual_used");
		while (PSQLutils.do_next(rs)) {
			aligner_id = PSQLutils.get_field_Integer(rs, "aligner_id");
			LB.notice("\t" + aligner_id + "\t"
					+ PSQLutils.get_field_String(rs, "aligner") + "\t"
					+ PSQLutils.get_field_String(rs, "aligner_ver") + "\t"
					+ PSQLutils.get_field_String(rs, "snp_caller") + "\t"
					+ PSQLutils.get_field_String(rs, "snp_caller_ver") + "\t"
					+ PSQLutils.get_field_String(rs, "min_aln_qual_used") + "\t"
					+ PSQLutils.get_field_String(rs, "min_base_qual_used") + "\t");
		}
		LB.query("Please select the aligner id (first column) that matches the dataset you would like to query.");
		// open up standard input
		BufferedReader br = new BufferedReader(new InputStreamReader(System.in));
		LB.query("Enter the name of the library you wish to update : ");
		
		try {
			aligner_id = Integer.valueOf(br.readLine());
			br.close();
		} catch (IOException ioe) {
			LB.error("IO error trying to read library name!");
			LB.die();
		}
		return aligner_id;
	}
	
	
	
	private void create_get_snpid_by_SNP() {
		String query = "select snp_id from " +
				"snp where chromosome = ? and position = ? and observed = ? and canonical= ?";
		get_snpsid_ps_location = pu.ps_create(query);
	}
	

	private void create_get_insertionid_by_insertion() {
		String query = "select ins_id from " +
				"insertions where chromosome = ? and region_start <= ? and region_end >= ?";
		get_insertionid_ps_location = pu.ps_create(query);
	}

	private void create_get_deletionid_by_deletion() {
		String query = "select del_id from " +
				"deletions where chromosome = ? and region_start <= ? and region_end >= ?";
		get_deletionid_ps_location = pu.ps_create(query);
	}

	public int get_SNP_id(SNP snp) {

		if (get_snpsid_ps_location == null) {
			create_get_snpid_by_SNP();
		}

		PSQLutils.ps_set_param(get_snpsid_ps_location, 1, snp.get_chromosome() );
		PSQLutils.ps_set_param(get_snpsid_ps_location, 2, snp.get_position());
		PSQLutils.ps_set_param(get_snpsid_ps_location, 3, snp.get_new_base());
		PSQLutils.ps_set_param(get_snpsid_ps_location, 4, snp.get_snp_cannonical());
		ResultSet rs = PSQLutils.ps_get_resultset(get_snpsid_ps_location);
		
		int snp_id = -1;
		int count = 0;
		while (PSQLutils.do_next(rs)) {
			snp_id = PSQLutils.get_field_Integer(rs,"snp_id");
			if (count > 0 ) {
				LB.warning("SNP " + snp.toString() + " found more than one snp_id!");
				break;
			}
			count += 1;
		}
		return snp_id;

	}
	

	public Vector <Integer> getVariationId(Variation v) {

		if (get_snpsid_ps_location == null) {
			create_get_snpid_by_SNP();
		}

		if (get_insertionid_ps_location == null) {
			create_get_insertionid_by_insertion();
		}

		if (get_deletionid_ps_location == null) {
			create_get_deletionid_by_deletion();
		}
		Vector <Integer> vId = new Vector <Integer> ();
		if (v.getType() == Variation.SNP) {
			PSQLutils.ps_set_param(get_snpsid_ps_location, 1, v.getChromosome() );
			PSQLutils.ps_set_param(get_snpsid_ps_location, 2, v.getPosition());
			PSQLutils.ps_set_param(get_snpsid_ps_location, 3, v.getObserved());
			PSQLutils.ps_set_param(get_snpsid_ps_location, 4, v.getReference());
			ResultSet rs = PSQLutils.ps_get_resultset(get_snpsid_ps_location);

			int snp_id = -1;
			int count = 0;
			while (PSQLutils.do_next(rs)) {
				snp_id = PSQLutils.get_field_Integer(rs,"snp_id");
				if (count > 0 ) {
					LB.error("SNP " + v.toString() + " found more than one snp_id! Halting");
					LB.die();
				}
				count += 1;
			}		
			vId.add(snp_id);
		} else if (v.getType() == Variation.INSERTION) {
			PSQLutils.ps_set_param(get_insertionid_ps_location, 1, v.getChromosome() );
			PSQLutils.ps_set_param(get_insertionid_ps_location, 2, v.getEnd() + v.getLength());
			PSQLutils.ps_set_param(get_insertionid_ps_location, 3, v.getStart() - v.getLength());
			ResultSet rs = PSQLutils.ps_get_resultset(get_insertionid_ps_location);
			while (PSQLutils.do_next(rs)) {
				vId.add(PSQLutils.get_field_Integer(rs,"ins_id"));
			}		
		} else if (v.getType() == Variation.DELETION) {
			PSQLutils.ps_set_param(get_deletionid_ps_location, 1, v.getChromosome() );
			PSQLutils.ps_set_param(get_deletionid_ps_location, 2, v.getEnd() + v.getLength());
			PSQLutils.ps_set_param(get_deletionid_ps_location, 3, v.getStart() - v.getLength());
			ResultSet rs = PSQLutils.ps_get_resultset(get_deletionid_ps_location);
			while (PSQLutils.do_next(rs)) {
				vId.add(PSQLutils.get_field_Integer(rs,"del_id"));
			}		
		} else {
			LB.error("Invalid variation type " + v.getType());
			LB.die();
		}
		return vId;
	}
}
