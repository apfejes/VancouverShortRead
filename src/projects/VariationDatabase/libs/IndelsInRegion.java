package src.projects.VariationDatabase.libs;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;

import org.ensembl.datamodel.Exon;
import org.ensembl.datamodel.Gene;
import org.ensembl.datamodel.Location;
import org.ensembl.datamodel.Transcript;


import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;
//import src.lib.objects.IndelCoordinates;
import src.lib.objects.IndelCoordinates;
import src.lib.objects.IndelDBRecord;
import src.lib.objects.IndelEnsAnnotationRecord;
import src.lib.objects.Tuple;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.objects.EnsemblMaps;



// ESCA-JAVA0136: ignore too many methods
/**
 * Class for processing indels in a specified region of the genome.
 * @author alirezak
 * @version $Revision: 3718 $
 */
public class IndelsInRegion {

	private static final int MAX_INDEL_LENGTH = 1000;
	private static final int WINDOW_SEARCH_CONST = 1000;
	private static final int MIN_LIBS_TO_USE_IN_OPT = 100;

	private static PSQLutils psqlu = null;

	private static PreparedStatement get_insertions_ps_q1 = null;
	private static PreparedStatement get_deletions_ps_q1 = null;

	private static PreparedStatement get_insertions_ps_lib = null;
	private static PreparedStatement get_deletions_ps_lib = null;

	private static PreparedStatement get_insertions_by_lib_name_ps = null;
	private static PreparedStatement get_deletions_by_lib_name_ps = null;

	private static PreparedStatement get_insertions_ps_lib_chr = null;
	private static PreparedStatement get_deletions_ps_lib_chr = null;

	private static PreparedStatement psInsCount = null;
	private static PreparedStatement psDelCount = null;

	private static PreparedStatement getInsertionDbsnpId = null;
	private static PreparedStatement getDeletionDbsnpId = null;

	private static PreparedStatement getInsertionDbsnpByCoord = null;
	private static PreparedStatement getDeletionDbsnpByCoord = null;

	private static PreparedStatement isInDbsnpInsertionPS = null;
	private static PreparedStatement isInDbsnpDeletionPS = null;

	private static HashMap<Integer, String> AlignerInfo = null;

	private static PreparedStatement getMatchingDelIdsPs = null;

	private static PreparedStatement getMatchingInsIdsPs = null;
	private static PreparedStatement getMatchingDelIdsByCoordinatePs = null;
	private static PreparedStatement getMatchingInsIdsByCoordinatePs = null;

	private static PreparedStatement ps_get_insertion = null;

	private static PreparedStatement ps_get_deletion = null;

	private static HashSet <Integer> controlLibIds = null;
	private static PreparedStatement getObsCovForLibIns = null;
	private static PreparedStatement getObsCovForLibDel = null;

	private static HashSet <Integer> cancerLibIds = null;
	private static HashMap <Integer, String> cancerLibIdNameMap = null;
	private static HashMap <Integer, String> controlLibIdNameMap = null;
	private static String curDBSNPVersion;
	
	private static PreparedStatement psGetCancerNormalLibsWithIns = null;
	private static PreparedStatement psGetCancerNormalLibsWithDel = null;
	
	/**
	 * annotated indels in the database (such as dbsnp129, etc).
	 */
	private static ArrayList <IndelCoordinates> annotIndels = null;

	//map library id's to library names
	private static HashMap<Integer, String> LibIdNameMap = null;


	private static void setLibIds() {
		cancerLibIds = new HashSet <Integer> ();
		LibIdNameMap  = new HashMap <Integer, String> ();
		cancerLibIdNameMap = new HashMap <Integer, String> ();
		String q = "select library_id, name from library where cancer = true"; 
		ResultSet libs = psqlu.select_statement(q);
		while (PSQLutils.do_next(libs)){
			cancerLibIds.add(PSQLutils.get_field_Integer(libs, "library_id"));
			LibIdNameMap.put(PSQLutils.get_field_Integer(libs, "library_id"), PSQLutils.get_field_String(libs, "name"));
			cancerLibIdNameMap.put(PSQLutils.get_field_Integer(libs, "library_id"), PSQLutils.get_field_String(libs, "name"));
		}
		PSQLutils.close_resultset(libs);

		q = "select library_id, name from library where cancer = false"; 
		libs = psqlu.select_statement(q);
		controlLibIds = new HashSet <Integer> ();
		controlLibIdNameMap = new HashMap <Integer, String> ();
		while (PSQLutils.do_next(libs)){
			int libId = PSQLutils.get_field_Integer(libs, "library_id");
			controlLibIds.add(libId);
			LibIdNameMap.put(libId, PSQLutils.get_field_String(libs, "name"));
			controlLibIdNameMap.put(libId, PSQLutils.get_field_String(libs, "name"));
		}
		PSQLutils.close_resultset(libs);
	}

	private IndelsInRegion() {		
	}

	public static void setPSQLutils(PSQLutils psqlutils){
		psqlu = psqlutils;
	}

	public static void close() {
		if (get_insertions_ps_q1 != null) {
			PSQLutils.ps_close(get_insertions_ps_q1);
			get_insertions_ps_q1 = null;
		}
		if (get_deletions_ps_q1 != null) {
			PSQLutils.ps_close(get_deletions_ps_q1);
			get_deletions_ps_q1 = null;
		}
		if (get_insertions_ps_lib != null) {
			PSQLutils.ps_close(get_insertions_ps_lib);
			get_insertions_ps_lib = null;
		}
		if (get_deletions_ps_lib != null) {
			PSQLutils.ps_close(get_deletions_ps_lib);
			get_deletions_ps_lib = null;
		}
		if (get_insertions_ps_lib_chr != null) {
			PSQLutils.ps_close(get_insertions_ps_lib_chr);
			get_insertions_ps_lib_chr = null;
		}
		if (get_deletions_ps_lib_chr != null) {
			PSQLutils.ps_close(get_deletions_ps_lib_chr);
			get_deletions_ps_lib_chr = null;
		}
		if (psDelCount != null) {
			PSQLutils.ps_close(psDelCount );
			psDelCount = null;
		}
		if (psInsCount != null) {
			PSQLutils.ps_close(psInsCount );
			psInsCount = null;
		}
		if (getDeletionDbsnpId != null) {
			PSQLutils.ps_close(getDeletionDbsnpId );
			getDeletionDbsnpId = null;
		}
		if (getInsertionDbsnpId!= null) {
			PSQLutils.ps_close(getInsertionDbsnpId);
			getInsertionDbsnpId = null;
		}
		if (getDeletionDbsnpByCoord != null) {
			PSQLutils.ps_close(getDeletionDbsnpByCoord);
			getDeletionDbsnpByCoord = null;
		}
		if (getInsertionDbsnpByCoord!= null) {
			PSQLutils.ps_close(getInsertionDbsnpByCoord);
			getInsertionDbsnpByCoord = null;
		}

		if (ps_get_insertion != null) {
			PSQLutils.ps_close(ps_get_insertion);
			ps_get_insertion = null;
		}
		if (ps_get_deletion != null) {
			PSQLutils.ps_close(ps_get_deletion);
			ps_get_deletion = null;
		}
		if (getObsCovForLibIns != null) {
			PSQLutils.ps_close(getObsCovForLibIns);
			getObsCovForLibIns = null;
		}
		if (getObsCovForLibDel != null) {
			PSQLutils.ps_close(getObsCovForLibDel);
			getObsCovForLibDel = null;
		}

		psqlu = null;
	}


	private static void createAlignerInfo() {
		String q = "select aligner_id, aligner, aligner_ver, snp_caller , snp_caller_ver from aligner_param"; 
		ResultSet libs = psqlu.select_statement(q);
		AlignerInfo = new HashMap<Integer, String>();
		while (PSQLutils.do_next(libs)) {
			String data = 
				PSQLutils.get_field_String(libs, "aligner") + "-" +
				PSQLutils.get_field_String(libs, "aligner_ver") + "\t" +
				PSQLutils.get_field_String(libs, "snp_caller") + "-" +
				PSQLutils.get_field_String(libs, "snp_caller_ver");
			AlignerInfo.put(PSQLutils.get_field_Integer(libs, "aligner_id"), data);
		}
		PSQLutils.close_resultset(libs);


	}

	/**
	 * requires three parameters:
	 * chromosome
	 * region_start
	 * region_end
	 */
	private static void create_get_insertions_ps_q1(){
		String Query1 = "select * from insertions where chromosome = ? and region_end >= ? and region_start <= ?";
		get_insertions_ps_q1 = psqlu.ps_create(Query1);
	}

	private static void createpsGetCancerNormalLibsWithIns() {
		String q = "select o.library_id from obs_ins as o, insertions as i where i.ins_id = o.ins_id and chromosome = ? and start_position = ?";
		psGetCancerNormalLibsWithIns = psqlu.ps_create(q);
		
	}

	private static void createpsGetCancerNormalLibsWithDel() {
		String q = "select library_id from obs_del as o, deletions as d where d.del_id = o.del_id and chromosome = ? and start_position = ? and length = ?";
		psGetCancerNormalLibsWithDel = psqlu.ps_create(q);
		
	}

	/**
	 * requires three parameters:
	 * chromosome
	 * region_start
	 * region_end
	 */
	private static void create_get_deletions_ps_q1(){
		String Query1 = "select * from deletions where chromosome = ? and region_end >= ? and region_start <= ?";
		get_deletions_ps_q1 = psqlu.ps_create(Query1);
	}


	private static void createPsInsCount(){
		String Query1 =	"select library_id from " +
		"obs_ins where ins_id = ?";
		psInsCount = psqlu.ps_create(Query1);
	}

	private static void createPsDelCount(){
		String Query1 =	"select library_id from " +
		"obs_del where del_id = ?";
		psDelCount = psqlu.ps_create(Query1);
	}


	private static void create_get_deletions_ps_libs(int[] library_ids){
		StringBuffer query = new StringBuffer();
		query.append("select a.length, a.chromosome, a.region_start, a.region_end, " +
				"a.start_position, a.del_id, b.zygosity, b.library_id, b.ref_obs, b.indel_obs, b.aligner_id, c.name " +
				"from deletions as a, obs_del as b, library as c  " +
				"where a.del_id = b.del_id and a.chromosome = ? and b.library_id = c.library_id " +
		"and a.region_end >= ? and a.region_start <= ? and b.library_id in (");
		query.append(library_ids[0]);
		for (int x = 1; x < library_ids.length; x++) {
			query.append(", " + library_ids[x]);
		}
		query.append(")");
		get_deletions_ps_lib = psqlu.ps_create(query.toString());
	}

	private static void create_get_deletions_ps_libs_chr(int[] library_ids){
		StringBuffer query = new StringBuffer();
		query.append("select a.length, a.chromosome, a.region_start, a.region_end, " +
				"a.start_position, a.del_id, b.zygosity, b.library_id, b.ref_obs, b.indel_obs, b.aligner_id, c.name " +
				"from deletions as a, obs_del as b, library as c  " +
				"where a.del_id = b.del_id and a.chromosome = ? and b.library_id = c.library_id " +
		"and b.library_id in (");
		query.append(library_ids[0]);
		for (int x = 1; x < library_ids.length; x++) {
			query.append(", " + library_ids[x]);
		}
		query.append(")");
		get_deletions_ps_lib_chr = psqlu.ps_create(query.toString());
	}



	private static void create_get_insertions_ps_libs(int[] library_ids){
		StringBuffer query = new StringBuffer();
		query.append("select a.sequence, a.chromosome, a.region_start, a.region_end, " +
				"a.start_position, a.ins_id, b.zygosity, b.library_id, b.ref_obs, b. indel_obs, b.aligner_id, c.name " +
				"from insertions as a, obs_ins as b, library as c " +
				"where a.ins_id = b.ins_id and a.chromosome = ? and b.library_id = c.library_id " +
		"and a.region_end >= ? and a.region_start <= ? and b.library_id in ("); 
		query.append(library_ids[0]);
		for (int x = 1; x < library_ids.length; x++) {
			query.append(", " + library_ids[x]);
		}
		query.append(")");
		get_insertions_ps_lib = psqlu.ps_create(query.toString());
	}

	private static void create_get_insertions_by_lib_name_ps(){
		String query = "select a.sequence, a.chromosome, a.region_start, a.region_end, " +
		"a.start_position, a.ins_id, b.zygosity, b.library_id, b.ref_obs, b. indel_obs, b.aligner_id " +
		"from insertions as a, obs_ins as b, library as c " +
		"where a.ins_id = b.ins_id and b.library_id = c.library_id " +
		"and c.name = ?"; 
		get_insertions_by_lib_name_ps = psqlu.ps_create(query);
	}

	private static void create_get_deletions_by_lib_name_ps(){
		String query = "select a.length, a.chromosome, a.region_start, a.region_end, " +
		"a.start_position, a.del_id, b.zygosity, b.library_id, b.ref_obs, b.indel_obs, b.aligner_id " +
		"from deletions as a, obs_del as b, library as c " +
		"where a.del_id = b.del_id and b.library_id = c.library_id " +
		"and c.name = ?"; 
		get_deletions_by_lib_name_ps = psqlu.ps_create(query);
	}

	private static void create_get_insertions_ps_libs_chr(int[] library_ids){
		StringBuffer query = new StringBuffer();
		query.append("select a.sequence, a.chromosome, a.region_start, a.region_end, " +
				"a.start_position, a.ins_id, b.zygosity, b.library_id, b.ref_obs, b. indel_obs, b.aligner_id, c.name " +
				"from insertions as a, obs_ins as b, library as c " +
				"where a.ins_id = b.ins_id and a.chromosome = ? and b.library_id = c.library_id " +
		"and b.library_id in ("); 
		query.append(library_ids[0]);
		for (int x = 1; x < library_ids.length; x++) {
			query.append(", " + library_ids[x]);
		}
		query.append(")");
		get_insertions_ps_lib_chr = psqlu.ps_create(query.toString());
	}




	public static ArrayList<Indel> getIndels(String chr, int start, int end) {
		ArrayList<Indel> i = new ArrayList<Indel>();
		i.addAll(getDeletions(chr, start, end));
		i.addAll(getInsertions(chr, start, end));
		return i;
	}

	public static ArrayList<Indel> getIndelsLibs(Log_Buffer LB, String []libNames, String chr, int start, int end) {
		if (libNames == null || libNames.length == 0){
			return getIndels(chr, start, end);
		}
		int [] libIDs = getLibraryNamesById(LB, libNames);
		if (libIDs == null || libIDs.length == 0){
			return null;
		}
		return getIndelsLibs(libIDs, chr, start, end);
	}

	private static int[] getLibraryNamesById(Log_Buffer LB, String[] libNames) {
		ArrayList <Integer> libs = new ArrayList <Integer> ();
		for (String l:libNames){
			ResultSet rs = psqlu.select_statement("select library_id from library where name = '" + l + "'");
			if (PSQLutils.do_next(rs)){
				libs.add(PSQLutils.get_field_Integer(rs, "library_id"));
			} else {
				LB.warning("library id " + l + " does not exist in the database");
			}
		}
		if (libs.size() == 0){
			return null;
		}
		int [] libIDs = new int[libs.size()];
		for (int i=0; i<libs.size(); i++){
			libIDs[i] = libs.get(i);
		}
		return libIDs;
	}

	public static ArrayList<Indel> getIndelsLibs(int[] libIDs, String chr, int start, int end) {
		if (libIDs == null || libIDs.length == 0){
			return getIndels(chr, start, end);
		}
		ArrayList<Indel> i = new ArrayList<Indel>();
		i.addAll(getDeletionsByLibs(libIDs, chr, start, end));
		i.addAll(getInsertionsByLibs(libIDs, chr, start, end));
		return i;
	}

	public static ArrayList<Indel> getIndelsLibsChr(int[] libIDs, String chr) {
		ArrayList<Indel> i = new ArrayList<Indel>();
		i.addAll(getDeletionsByLibsChr(libIDs, chr));
		i.addAll(getInsertionsByLibsChr(libIDs, chr));
		return i;
	}

	public static ArrayList<IndelCoordinates> getIndelCoordinatesByLibName(String libName) {
		ArrayList<IndelCoordinates> i = new ArrayList<IndelCoordinates>();
		i.addAll(getDeletionCoordinatesByLibName(libName));
		i.addAll(getInsertionCoordinatesByLibName(libName));
		return i;
	}


	private static ArrayList<IndelCoordinates> getDeletionCoordinatesByLibName(String libName) {

		if (get_deletions_by_lib_name_ps == null) {
			create_get_deletions_by_lib_name_ps();
		}
		PSQLutils.ps_set_param(get_deletions_by_lib_name_ps , 1, libName);
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_deletions_by_lib_name_ps );		
		ArrayList<IndelCoordinates> i = process_indel_coordinates_resultset_del(rs1);
		PSQLutils.close_resultset(rs1);
		return i;
	}

	private static ArrayList<IndelCoordinates> getInsertionCoordinatesByLibName(String libName) {

		if (get_insertions_by_lib_name_ps == null) {
			create_get_insertions_by_lib_name_ps();
		}
		PSQLutils.ps_set_param(get_insertions_by_lib_name_ps, 1, libName);
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_insertions_by_lib_name_ps);		
		ArrayList<IndelCoordinates> i = process_indel_coordinates_resultset_ins(rs1);
		PSQLutils.close_resultset(rs1);
		return i;
	}

	private static ArrayList<Indel> getDeletionsByLibs(int[] libIDs, String chr, int start, int end) {

		if (get_deletions_ps_lib == null) {
			create_get_deletions_ps_libs(libIDs);
		}
		PSQLutils.ps_set_param(get_deletions_ps_lib, 1, chr);
		PSQLutils.ps_set_param(get_deletions_ps_lib, 2, start);
		PSQLutils.ps_set_param(get_deletions_ps_lib, 3, end);
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_deletions_ps_lib);		
		ArrayList<Indel> i = process_indel_resultset_del(rs1);
		PSQLutils.close_resultset(rs1);
		return i;
	}


	private static ArrayList<Indel> getDeletionsByLibsChr(int[] libIDs, String chr) {

		if (get_deletions_ps_lib_chr == null) {
			create_get_deletions_ps_libs_chr(libIDs);
		}
		PSQLutils.ps_set_param(get_deletions_ps_lib_chr, 1, chr);
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_deletions_ps_lib_chr);		
		ArrayList<Indel> i = process_indel_resultset_del(rs1);
		PSQLutils.close_resultset(rs1);
		return i;
	}



	public static Tuple<Integer,Integer> getCountSimple(IndelCoordinates i) {
		if (i.getType() == Indel.INSERT) {
			return IndelsInRegion.getInsCountSimple(i.getId());
		} else if (i.getType() == Indel.DELETE) {
			return IndelsInRegion.getDelCountSimple(i.getId());
		} else {
			return new Tuple<Integer, Integer>(-1, -1);
		}
	}

	public static Tuple<Integer,Integer> getCountSimple(Indel i) {
		if (i.getIndelType() == Indel.INSERT) {
			return IndelsInRegion.getInsCountSimple(i.getID());
		} else if (i.getIndelType() == Indel.DELETE) {
			return IndelsInRegion.getDelCountSimple(i.getID());
		} else {
			return new Tuple<Integer, Integer>(-1, -1);
		}
	}

	private static Tuple<Integer,Integer> getDelCountSimple(int del_id) {
		if (cancerLibIds == null || controlLibIds == null) {
			setLibIds();
		}
		if (psDelCount == null) {
			createPsDelCount();
		}
		int cancer = 0, normal = 0;

		PSQLutils.ps_set_param(psDelCount, 1, del_id);
		ResultSet rs = PSQLutils.ps_get_resultset(psDelCount);
		while (PSQLutils.do_next(rs)){
			int libId = PSQLutils.get_field_Integer(rs, "library_id");
			if (cancerLibIds.contains(libId)) {
				cancer ++;
			} else {
				normal ++;
			}
		}
		PSQLutils.close_resultset(rs);

		return new Tuple<Integer, Integer>(cancer, normal);
	}

	private static Tuple<Integer,Integer> getInsCountSimple(int ins_id) {
		if (cancerLibIds == null || controlLibIds == null) {
			setLibIds();
		}
		if (psInsCount == null) {
			createPsInsCount();
		}
		int cancer = 0, normal = 0;

		PSQLutils.ps_set_param(psInsCount, 1, ins_id);
		ResultSet rs = PSQLutils.ps_get_resultset(psInsCount);
		while (PSQLutils.do_next(rs)){
			int libId = PSQLutils.get_field_Integer(rs, "library_id");
			if (cancerLibIds.contains(libId)) {
				cancer ++;
			} else {
				normal ++;
			}
		}
		PSQLutils.close_resultset(rs);

		return new Tuple<Integer, Integer>(cancer, normal);
	}

	private static ArrayList<IndelCoordinates> process_indel_coordinates_resultset_del(ResultSet rs1) {
		ArrayList<IndelCoordinates> i = new ArrayList<IndelCoordinates>();
		while (PSQLutils.do_next(rs1)) {
			i.add(new IndelCoordinates(
					PSQLutils.get_field_Integer(rs1, "del_id"),
					IndelCoordinates.DELETION,
					PSQLutils.get_field_String(rs1, "chromosome"),
					PSQLutils.get_field_Integer(rs1, "start_position"),
					PSQLutils.get_field_Integer(rs1, "region_start"),
					PSQLutils.get_field_Integer(rs1, "region_end"),
					PSQLutils.get_field_Integer(rs1, "length")
			));
		}
		return i;
	}

	private static ArrayList<IndelCoordinates> process_indel_coordinates_resultset_ins(ResultSet rs1) {
		ArrayList<IndelCoordinates> i = new ArrayList<IndelCoordinates>();
		while (PSQLutils.do_next(rs1)) {
			String s = PSQLutils.get_field_String(rs1, "sequence");
			i.add(new IndelCoordinates(
					PSQLutils.get_field_Integer(rs1, "ins_id"),
					IndelCoordinates.INSERTION,
					PSQLutils.get_field_String(rs1, "chromosome"),
					PSQLutils.get_field_Integer(rs1, "start_position"),
					PSQLutils.get_field_Integer(rs1, "region_start"),
					PSQLutils.get_field_Integer(rs1, "region_end"),
					s.length()
			));
		}
		return i;
	}

	private static ArrayList<Indel> process_indel_resultset_del(ResultSet rs1) {
		ArrayList<Indel> i = new ArrayList<Indel>();
		while (PSQLutils.do_next(rs1)) {
			i.add(new Indel(PSQLutils.get_field_String(rs1, "chromosome"),
					PSQLutils.get_field_Integer(rs1, "start_position"),
					PSQLutils.get_field_Integer(rs1, "length"),
					PSQLutils.get_field_Integer(rs1, "region_start"),
					PSQLutils.get_field_Integer(rs1, "region_end"),
					"",					//indel sequence - not available for deletions
					PSQLutils.get_field_String(rs1, "name"),		//manual comment - used to hold library ID in this case. 
					-1,					//total coverage
					PSQLutils.get_field_Integer(rs1, "ref_obs"),					//ref coverage
					PSQLutils.get_field_Integer(rs1, "indel_obs"),					//indel coverage
					Indel.DELETE,	
					0d,					//quality
					false,				//flag for pairing - unused here.
					PSQLutils.get_field_Integer(rs1, "del_id"),
					-1, -1, PSQLutils.get_field_Integer(rs1, "aligner_id"),
					PSQLutils.get_field_Integer(rs1, "zygosity")));
		}
		return i;
	}

	private static ArrayList<Indel> process_indel_resultset_ins(ResultSet rs1) {
		ArrayList<Indel> i = new ArrayList<Indel>();
		while (PSQLutils.do_next(rs1)) {
			String seq = PSQLutils.get_field_String(rs1, "sequence");
			i.add(new Indel(PSQLutils.get_field_String(rs1, "chromosome"),
					PSQLutils.get_field_Integer(rs1, "start_position"),
					seq.length(),
					PSQLutils.get_field_Integer(rs1, "region_start"),
					PSQLutils.get_field_Integer(rs1, "region_end"),
					seq,				//indel sequence
					PSQLutils.get_field_String(rs1, "name"),		//manual comment - used to hold library ID in this case. 
					-1,					//total coverage
					PSQLutils.get_field_Integer(rs1, "ref_obs"),					//ref coverage
					PSQLutils.get_field_Integer(rs1, "indel_obs"),					//indel coverage
					Indel.INSERT,	
					0d,					//quality
					false,				//flag for pairing - unused here.
					PSQLutils.get_field_Integer(rs1, "ins_id"), 
					-1, -1, PSQLutils.get_field_Integer(rs1, "aligner_id"),
					PSQLutils.get_field_Integer(rs1, "zygosity")));
		}	
		return i;
	}


	private static ArrayList<Indel> getInsertionsByLibs(int[] libIDs, String chr, int start, int end) {

		if (get_insertions_ps_lib == null) {
			create_get_insertions_ps_libs(libIDs);
		}
		PSQLutils.ps_set_param(get_insertions_ps_lib, 1, chr);
		PSQLutils.ps_set_param(get_insertions_ps_lib, 2, start);
		PSQLutils.ps_set_param(get_insertions_ps_lib, 3, end);
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_insertions_ps_lib);
		ArrayList<Indel> i = process_indel_resultset_ins(rs1);
		PSQLutils.close_resultset(rs1);
		return i;
	}


	private static ArrayList<Indel> getInsertionsByLibsChr(int[] libIDs, String chr) {

		if (get_insertions_ps_lib_chr == null) {
			create_get_insertions_ps_libs_chr(libIDs);
		}
		PSQLutils.ps_set_param(get_insertions_ps_lib_chr, 1, chr);
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_insertions_ps_lib_chr);
		ArrayList<Indel> i = process_indel_resultset_ins(rs1);
		PSQLutils.close_resultset(rs1);
		return i;
	}


	private static ArrayList<Indel> getDeletions(String chr, int start, int end) {
		ArrayList<Indel> i = new ArrayList<Indel>();
		if (get_deletions_ps_q1 == null) {
			create_get_deletions_ps_q1();
		}
		PSQLutils.ps_set_param(get_deletions_ps_q1, 1, chr);
		PSQLutils.ps_set_param(get_deletions_ps_q1, 2, start);
		PSQLutils.ps_set_param(get_deletions_ps_q1, 3, end);
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_deletions_ps_q1);
		while (PSQLutils.do_next(rs1)) {
			i.add(new Indel(PSQLutils.get_field_String(rs1, "chromosome"),
					PSQLutils.get_field_Integer(rs1, "start_position"),
					PSQLutils.get_field_Integer(rs1, "length"),
					PSQLutils.get_field_Integer(rs1, "region_start"),
					PSQLutils.get_field_Integer(rs1, "region_end"),
					"",					//indel sequence - not available for deletions
					"",					//manual comment -  
					-1,					//total coverage
					-1,					//ref coverage
					-1,					//indel coverage
					Indel.DELETE,	
					0d,					//quality
					false,				//flag for pairing - unused here.
					PSQLutils.get_field_Integer(rs1, "del_id"),
					-1, -1, -1,	-1));
		}	
		return i;
	}


	private static ArrayList<Indel> getInsertions(String chr, int start, int end) {
		ArrayList<Indel> i = new ArrayList<Indel>();
		if (get_insertions_ps_q1 == null) {
			create_get_insertions_ps_q1();
		}
		PSQLutils.ps_set_param(get_insertions_ps_q1, 1, chr);
		PSQLutils.ps_set_param(get_insertions_ps_q1, 2, start);
		PSQLutils.ps_set_param(get_insertions_ps_q1, 3, end);
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_insertions_ps_q1);
		while (PSQLutils.do_next(rs1)) {
			String seq = PSQLutils.get_field_String(rs1, "sequence");
			i.add(new Indel(PSQLutils.get_field_String(rs1, "chromosome"),
					PSQLutils.get_field_Integer(rs1, "start_position"),
					seq.length(),
					PSQLutils.get_field_Integer(rs1, "region_start"),
					PSQLutils.get_field_Integer(rs1, "region_end"),
					seq,				//indel sequence
					"",					//manual comment 
					-1,					//total coverage
					-1,					//ref coverage
					-1,					//indel coverage
					Indel.INSERT,	
					0d,					//quality
					false,				//flag for pairing - unused here.
					PSQLutils.get_field_Integer(rs1, "ins_id"), 
					-1, -1, -1,-1));
		}	
		return i;
	}

	/**
	 * Writes out indels in a summary format for use with Experimental Report
	 * 
	 * Changes here must be reflected in Indel.header()!
	 * 
	 * @param indelList
	 * @param map
	 *            EnsemblMaps object.
	 * @param chromosome
	 *            name of the chromosome
	 * @param codingOnly
	 * @return
	 */
	public static ArrayList<String> wrapAnnotationIndels(
			ArrayList<Indel> indelList, EnsemblMaps map, String chromosome,
			boolean codingOnly) {
		ArrayList<String> results  = new ArrayList<String>();
		if (AlignerInfo == null) {
			createAlignerInfo();
		}		

		for (Indel i : indelList) {
			ArrayList<Exon> ovlp = map.get_exons_region(chromosome, i.getRegionStart(), i.getRegionEnd());
			if (ovlp.isEmpty()) {
				if (!codingOnly) {						//Don't bother returning it if you only want the code disrupting indels
					results.add(i.toString());
				}
			} else {
				HashSet<String> hs = new HashSet<String>();
				for (Exon e : ovlp) {
					if (!hs.contains(e.getGene().getDisplayName())) {
						hs.add(e.getGene().getDisplayName());
					}
				}
				StringBuffer sb = new StringBuffer();
				for (String h : hs) {
					sb.append(h + "\t");
				}
				results.add(i.toString() + "\t" + AlignerInfo.get(i.getAlignerId()) + "\t" + sb.toString());	
			}

		}
		return results;
	}

	public static ArrayList<IndelEnsAnnotationRecord> getEnsAnnotationIndelRecords(Log_Buffer LB, 
			ArrayList<IndelCoordinates> indelList,	EnsemblMaps map){
		ArrayList<IndelEnsAnnotationRecord> results  = new ArrayList<IndelEnsAnnotationRecord>();
		for (IndelCoordinates i : indelList) {
			results.add(getSingleEnsAnnotationIndelRecord(LB, i, map));		
		}
		return results;
	}

	public static IndelEnsAnnotationRecord getSingleEnsAnnotationIndelRecord(Log_Buffer LB, IndelCoordinates i, 
			EnsemblMaps map){
		IndelEnsAnnotationRecord annot = getGeneOverlappingIndelInfo(LB, i, map);
		return annot;
	}


	public static ArrayList<String> getDbsnpId(Log_Buffer LB, IndelCoordinates i){
		if (i.getType() == IndelCoordinates.DELETION){
			return getDeletionDbsnpId(i.getId());
		} else if (i.getType() == IndelCoordinates.INSERTION){
			return getInsertionDbsnpId(i.getId());
		} else {
			LB.error("the indel type is unknown:" + i.getType());
			LB.die();
		}
		return null;
	}
	public static boolean isInDbsnp(Log_Buffer LB, IndelCoordinates i){
		return isInDbsnp(LB, i, "129");
	}

	public static boolean isInDbsnp(Log_Buffer LB, IndelCoordinates i, String dbsnpVer){
		if (i.getType() == IndelCoordinates.DELETION){
			return isInDbsnpDeletion(LB, i.getId(), dbsnpVer);
		} else if (i.getType() == IndelCoordinates.INSERTION){
			return isInDbsnpInsertion(LB, i.getId(), dbsnpVer); 
			//getInsertionDbsnpId(i.getId());
		} else {
			LB.error("the indel type is unknown:" + i.getType());
			LB.die();
		}
		return false;
	}

	public static ArrayList<String> annotationIndels(Log_Buffer LB, ArrayList<Indel> indelList, String chrName, 
			EnsemblMaps map, boolean codingOnly){
		ArrayList<String> results  = new ArrayList<String>();
		if (AlignerInfo == null) {
			createAlignerInfo();
		}		

		for (Indel i : indelList) {
			ArrayList <String> annot = getExonInfoOverlapingIndels(LB, i, chrName, map);
			if (annot.size() == 0 && codingOnly) {
				continue;
			}
			String dbsnpString = null;
			if (i.getIndelType() == Indel.DELETE){
				ArrayList<String> dbsnpId = getDeletionDbsnpByCoord(i);
				if (dbsnpId != null) {
					for (String id : dbsnpId) {
						if (dbsnpString == null){
							dbsnpString = id;
						} else {
							dbsnpString += "," + id;
						}
					}
				}
			} else {
				ArrayList<String> dbsnpId= getInsertionDbsnpByCoord(i);
				if (dbsnpId != null) {
					for (String id : dbsnpId) {
						if (dbsnpString == null){
							dbsnpString = id;
						} else {
							dbsnpString += "," + id;
						}
					}
				}
			}
			if (dbsnpString == null) {
				dbsnpString = "-";
			}
			results.add(i.toString() + "\t" + dbsnpString + "\t" + AlignerInfo.get(i.getAlignerId()));	
			results.addAll(annot);		
		}
		return results;
	}

	// ESCA-JAVA0173:
	private static IndelEnsAnnotationRecord getGeneOverlappingIndelInfo(Log_Buffer LB, IndelCoordinates i, EnsemblMaps map) {
		ArrayList<Exon> overlapExons = map.get_exons_region(i.getChromosome(), i.getStart(), i.getEnd());
		ArrayList<Gene> overlapGenes = EnsemblMaps.get_genes_region(i.getChromosome(), i.getStart(), i.getEnd());
		ArrayList <String> geneIds = new ArrayList <String >();
		ArrayList <String> exonIds = new ArrayList <String >();

		HashSet <String> gIds = new HashSet <String >();
		HashSet <String> eIds = new HashSet <String >();

		//LB.debug(" overlapping exons:" + overlapExons.size() + " indel:" + i.toString());
		if (overlapGenes != null && overlapGenes.size() > 0) {
			if (overlapExons != null && overlapExons.size() > 0) {
				boolean inBoundary = false;
				boolean inFrame =  (i.getLength() % 3 == 0) ? true : false;
				for (Gene g: overlapGenes) {
					if (!gIds.contains(g.getAccessionID())){
						gIds.add(g.getAccessionID());
					}
				}
				for (Exon e:overlapExons) {
					if (i.getStart() < e.getLocation().getStart() || i.getEnd() > e.getLocation().getEnd()) {
						inBoundary = true;
					}
					if (!eIds.contains(e.getAccessionID())){
						eIds.add(e.getAccessionID());
					}
				}
				geneIds.addAll(gIds);
				exonIds.addAll(eIds);
				return new IndelEnsAnnotationRecord(IndelEnsAnnotationRecord.EXON, inFrame, inBoundary, geneIds, exonIds);
			} else {
				//the indel is in introns
				for (Gene g: overlapGenes) {
					if (!gIds.contains(g.getAccessionID())){
						gIds.add(g.getAccessionID());
					}
				}
				geneIds.addAll(gIds);
				return new IndelEnsAnnotationRecord(IndelEnsAnnotationRecord.INTRON, false, false, geneIds, null);
			}
		} else {
			// the indel is in intragenic region.
			return new IndelEnsAnnotationRecord(IndelEnsAnnotationRecord.INTRAGENTIC, false, false, null, null);
		}
	}

	// ESCA-JAVA0173: LB may be used for debugging
	private static ArrayList<String> getExonInfoOverlapingIndels(Log_Buffer LB, Indel i, String chrName, EnsemblMaps map) {
		ArrayList<Exon> overlapExons = map.get_exons_region(chrName, i.getRegionStart(), i.getRegionEnd());
		ArrayList<String> res = new ArrayList<String>();
		for (Exon e:overlapExons) {
			String str = e.getGene().getDisplayName() + "\t" + e.getAccessionID() 
			+ "\t" + e.getLocation().getStart() + "\t" + e.getLocation().getEnd();
			if (i.getRegionStart() < e.getLocation().getStart() || i.getRegionEnd() > e.getLocation().getEnd()) {
				str += "\tboundary\t-";
			} else {
				str += "\tinternal";
				if (i.getIndelType() == Indel.DELETE) {
					if (i.getIndelLength() % 3 == 0) {
						str += "\tin_frame";
					} else {
						str += "\tnot_in_frame";
					}
				}
				else {
					if (i.getIndelSeq().length() % 3 == 0) {
						str += "\tin_frame";
					} else {
						str += "\tnot_in_frame";
					}
				}
			}
			res.add("\t"+str);
		}
		return res;
	}

	public static ArrayList<String> getInsertionDbsnpId(int insId) {
		if (getInsertionDbsnpId == null) {
			creategetInsertionDbsnpId();
		}
		ArrayList <String> results = new ArrayList <String> ();
		HashSet<String> unique = new HashSet<String> ();
		PSQLutils.ps_set_param(getInsertionDbsnpId, 1, insId);
		ResultSet rs = PSQLutils.ps_get_resultset(getInsertionDbsnpId);
		while (PSQLutils.do_next(rs)) {
			String s = PSQLutils.get_field_String(rs, "field_name");
			if (!s.toLowerCase().contains("dbsnp")) {
				continue;
			}
			String t = PSQLutils.get_field_String(rs, "notes");
			if (unique.contains(t)){
				continue;
			}
			unique.add(t);
			results.add(t);

		}
		if (results.size() == 0) {
			return null;
		}
		return results;
	}

	public static ArrayList<String> getInsertionDbsnpByCoord(Indel i) {
		if (getInsertionDbsnpByCoord == null) {
			creategetInsertionDbsnpByCoord();
		}
		ArrayList <String> results = new ArrayList <String> ();
		HashSet<String> unique = new HashSet<String> ();
		PSQLutils.ps_set_param(getInsertionDbsnpByCoord, 1, i.getChromosome());
		PSQLutils.ps_set_param(getInsertionDbsnpByCoord, 2, i.getIndelLength());
		ResultSet rs = PSQLutils.ps_get_resultset(getInsertionDbsnpByCoord);
		while (PSQLutils.do_next(rs)) {
			String s = PSQLutils.get_field_String(rs, "field_name");
			if (!s.toLowerCase().contains("dbsnp")) {
				continue;
			}
			String t = PSQLutils.get_field_String(rs, "notes");
			if (unique.contains(t)){
				continue;
			}
			unique.add(t);
			results.add(t);

		}
		if (results.size() == 0) {
			return null;
		}
		return results;
	}

	public static boolean isInDbsnpInsertion(Log_Buffer LB, int insId, String dbsnpVer) {
		if (isInDbsnpInsertionPS == null || !curDBSNPVersion.contentEquals(dbsnpVer)) {
			createIsInDbsnpInsertionPS(LB, dbsnpVer);
		}
		PSQLutils.ps_set_param(isInDbsnpInsertionPS, 1, insId);
		ResultSet rs = PSQLutils.ps_get_resultset(isInDbsnpInsertionPS);
		if (PSQLutils.do_next(rs)) {
			PSQLutils.close_resultset(rs);
			return true;
		}
		PSQLutils.close_resultset(rs);
		return false;
	}

	public static boolean isInDbsnpDeletion(Log_Buffer LB, int delId, String dbsnpVer) {
		if (isInDbsnpDeletionPS == null || !curDBSNPVersion.contentEquals(dbsnpVer)) {
			createIsInDbsnpDeletionPS(LB, dbsnpVer);
		}
		PSQLutils.ps_set_param(isInDbsnpDeletionPS, 1, delId);
		ResultSet rs = PSQLutils.ps_get_resultset(isInDbsnpDeletionPS);

		if (PSQLutils.do_next(rs)) {
			PSQLutils.close_resultset(rs);
			return true;
		}
		PSQLutils.close_resultset(rs);
		return false;
	}

	public static ArrayList<String> getDeletionDbsnpId(int delId) {
		if (getDeletionDbsnpId == null) {
			creategetDeletionDbsnpId();
		}
		HashSet<String> unique = new HashSet<String> ();
		ArrayList<String> results = new ArrayList <String> ();
		PSQLutils.ps_set_param(getDeletionDbsnpId, 1, delId );
		ResultSet rs = PSQLutils.ps_get_resultset(getDeletionDbsnpId);
		while (PSQLutils.do_next(rs)) {
			String s = PSQLutils.get_field_String(rs, "field_name");
			if (!s.toLowerCase().contains("dbsnp")) {
				continue;
			}
			String t = PSQLutils.get_field_String(rs, "notes");
			if (unique.contains(t)){
				continue;
			}
			results.add(t);
			unique.add(t);
		}

		if (results.size() == 0) {
			return null;
		}
		return results;
	}

	public static ArrayList<String> getDeletionDbsnpByCoord(Indel i) {
		if (getDeletionDbsnpByCoord == null) {
			creategetDeletionDbsnpByCoord();
		}
		HashSet<String> unique = new HashSet<String> ();
		ArrayList<String> results = new ArrayList <String> ();
		PSQLutils.ps_set_param(getDeletionDbsnpByCoord, 1, i.getChromosome() );
		PSQLutils.ps_set_param(getDeletionDbsnpByCoord, 2, i.getIndelStart());
		PSQLutils.ps_set_param(getDeletionDbsnpByCoord, 3, i.getIndelLength());
		ResultSet rs = PSQLutils.ps_get_resultset(getDeletionDbsnpByCoord);
		while (PSQLutils.do_next(rs)) {
			String s = PSQLutils.get_field_String(rs, "field_name");
			if (!s.toLowerCase().contains("dbsnp")) {
				continue;
			}
			String t = PSQLutils.get_field_String(rs, "notes");
			if (unique.contains(t)){
				continue;
			}
			results.add(t);
			unique.add(t);
		}

		if (results.size() == 0) {
			return null;
		}
		return results;
	}

	private static void creategetInsertionDbsnpId() {
		String query = "select a.notes, b.field_name from annotation_insertions as a, " +
		"annotation_XLAT as b where a.xlat_id = b.xlat_id and a.ins_id = ?";
		getInsertionDbsnpId = psqlu.ps_create(query);
	}


	private static void creategetDeletionDbsnpId() {

		String query = "select a.notes, b.field_name from annotation_deletions as a, " +
		"annotation_XLAT as b where a.xlat_id = b.xlat_id and a.del_id = ?";
		getDeletionDbsnpId = psqlu.ps_create(query);
	}

	private static void creategetInsertionDbsnpByCoord() {
		String query = "select a.notes, b.field_name from annotation_insertions as a, " +
		"annotation_XLAT as b, insertions as ins where a.xlat_id = b.xlat_id and a.ins_id = ins.ins_id and ins.chromosome = ? and ins.start_position = ?";
		getInsertionDbsnpByCoord = psqlu.ps_create(query);
	}


	private static void creategetDeletionDbsnpByCoord() {

		String query = "select a.notes, b.field_name from annotation_deletions as a, " +
		"annotation_XLAT as b, deletions as d where a.xlat_id = b.xlat_id and a.del_id = d.del_id and d.chromosome = ? and d.start_position = ? and d.length = ?";
		getDeletionDbsnpByCoord = psqlu.ps_create(query);
	}

	private static void createIsInDbsnpInsertionPS(Log_Buffer LB, String dbsnpVer) {
		curDBSNPVersion = dbsnpVer;
		String query = "select xlat_id from annotation_xlat where field_name = 'dbsnp"+curDBSNPVersion+"'";
		ResultSet rs = psqlu.select_statement(query);
		if (!PSQLutils.do_next(rs)){
			LB.error("annotation dbsnp"+curDBSNPVersion + " dose not exist");
			LB.die();
			return;
		}
		int xlatId = PSQLutils.get_field_Integer(rs, "xlat_id");
		PSQLutils.close_resultset(rs);
		query = "select a.ins_id from annotation_insertions as a, " +
		"annotation_XLAT as b where a.xlat_id = b.xlat_id and a.xlat_id = " + xlatId + " and a.ins_id = ? limit 1";
		isInDbsnpInsertionPS = psqlu.ps_create(query);
	}

	private static void createIsInDbsnpDeletionPS(Log_Buffer LB, String dbsnpVer) {
		curDBSNPVersion = dbsnpVer;

		String query = "select xlat_id from annotation_xlat where field_name = 'dbsnp"+curDBSNPVersion+"'";
		ResultSet rs = psqlu.select_statement(query);
		if (!PSQLutils.do_next(rs)){
			LB.error("annotation dbsnp"+curDBSNPVersion + " dose not exist");
			LB.die();
			return;
		}
		int xlatId = PSQLutils.get_field_Integer(rs, "xlat_id");
		PSQLutils.close_resultset(rs);
		query = "select a.del_id from annotation_deletions as a, " +
		"annotation_XLAT as b where a.xlat_id = b.xlat_id and a.xlat_id = " + xlatId + " and a.del_id = ? limit 1";
		isInDbsnpDeletionPS = psqlu.ps_create(query);
	}

	/**
	 * 
	 * @param setA
	 * @param setB
	 * @param matchWindow
	 * @return setA/setB (two indels a and b match if when a is extended by matchWindow at both sides it overlaps with b. 
	 * 						In the case of matching a will not be put in the output otherwise it will be.) 
	 */
	public static ArrayList<IndelCoordinates> indelSetDiff(	
			ArrayList<IndelCoordinates> setA,
			ArrayList<IndelCoordinates> setB, int matchWindow) {
		Collections.sort(setA);
		Collections.sort(setB);
		ArrayList <IndelCoordinates> res = new ArrayList<IndelCoordinates> ();
		for (IndelCoordinates i: setA){
			if (!Concordance.indelExists (i, setB, matchWindow)){
				res.add(i);
			}
		}
		return res;
	}

	/**
	 * 
	 * @param LB
	 * @param indelList
	 * @param bandWidth for matching indels
	 * @return computes the cancer/normal count and the dbsnpids for a set of 
	 * 			indelCoordinates and returns the results as a list of IndelDBRecords
	 */
	public static ArrayList<IndelDBRecord> annotateIndelList(Log_Buffer LB,
			ArrayList<IndelCoordinates> indelList, int bandWidth) {
		ArrayList <IndelDBRecord> res = new ArrayList <IndelDBRecord> ();
		int c = 0;
		for (IndelCoordinates i: indelList){
			// ESCA-JAVA0076:
			if (++c % 10000 == 0) {
				LB.debug(c + " indels annotated");
			}
			Tuple <Integer, Integer> nc = IndelsInRegion.getCancerNormalCount(i, bandWidth);
			ArrayList<String> tag = new ArrayList<String> ();

			if (IndelsInRegion.isInDbsnp(LB, i)) {
				tag.add("in_dbsnp");
			} 

			res.add(new IndelDBRecord(i, nc.get_first(), nc.get_second(), tag));
		}
		LB.debug("done");
		return res;

	}

	public static Tuple<Integer,Integer> getCancerNormalCount(IndelCoordinates i, int bandWidth) {
		if (i.getType() == Indel.INSERT) {
			return IndelsInRegion.getInsCancerNormalCount(i, bandWidth);
		} else if (i.getType() == Indel.DELETE) {
			return IndelsInRegion.getDelCancerNormalCount(i, bandWidth);
		} else {
			return new Tuple<Integer, Integer>(-1, -1);
		}
	}


	private static void creategetMatchingDelIdsPs() {
		//del_id | chromosome | region_start | region_end | start_position | length | date_stamp 
		String query = "select del_id, region_start, region_end from deletions where chromosome = ? and " +
		"region_end >= ? and region_end <= ?";

		getMatchingDelIdsPs = psqlu.ps_create(query);
	}

	private static void creategetMatchingInsIdsPs() {
		//ins_id | chromosome | region_start | region_end | start_position | length | date_stamp 
		String query = "select ins_id, region_start, region_end from insertions where chromosome = ? and " +
		"region_end >= ? and region_end <= ?";

		getMatchingInsIdsPs = psqlu.ps_create(query);
	}


	private static void creategetMatchingDelIdsByCoordinatePs() {
		//del_id | chromosome | region_start | region_end | start_position | length | date_stamp 
		String query = "select del_id from deletions where chromosome = ? and " + "start_position = ? and length = ?";
		getMatchingDelIdsByCoordinatePs = psqlu.ps_create(query);
	}

	private static void creategetMatchingInsIdsByCoordinatePs() {
		//del_id | chromosome | region_start | region_end | start_position | length | date_stamp 
//		String query = "select ins_id from insertions where chromosome = ? and " + "start_position = ?";
		String query = "select ins_id from insertions where chromosome = ? and region_end >= ? and region_start <= ?";
		getMatchingInsIdsByCoordinatePs = psqlu.ps_create(query);
	}

	private static Tuple<Integer, Integer> getDelCancerNormalCount(IndelCoordinates i, int bandWidth) {
		return getDelCancerNormalCountById(getMatchingDelIds(i, bandWidth));
	}

	private static Tuple <Integer, Integer> getDelCancerNormalCountById(ArrayList <Integer> ids){
		int c = 0, n = 0;
		for (int id:ids) {
			Tuple<Integer, Integer> nc = IndelsInRegion.getDelCountSimple(id);
			c += nc.get_first();
			n += nc.get_second();
		}
		return new Tuple <Integer, Integer> (c, n);		
	}

	public static Tuple<Integer, Integer> getInsCancerNormalCount(IndelCoordinates i, int bandWidth) {
		return getInsCancerNormalCountById(getMatchingInsIds(i, bandWidth));
	}

	private static Tuple <Integer, Integer> getInsCancerNormalCountById(ArrayList <Integer> ids){
		int c = 0, n = 0;
		for (int id:ids) {
			Tuple<Integer, Integer> nc = IndelsInRegion.getInsCountSimple(id);
			c += nc.get_first();
			n += nc.get_second();
		}
		return new Tuple <Integer, Integer> (c, n);		
	}

	public static ArrayList<Integer> getMatchingDelIds(IndelCoordinates i, int bandWidth) {
		if (getMatchingDelIdsPs== null) {
			creategetMatchingDelIdsPs();
		}
		ArrayList <Integer> results = new ArrayList <Integer> ();
		/**
		 * First limit the search by finding those indels whose end lie in the window of 
		 * the query indel extended by MAX_INDEL_LENGTH at the end.
		 * Then from this set select those that overlap with the query indel. 
		 * This is much faster than doing a rectangle query directly.
		 */
		PSQLutils.ps_set_param(getMatchingDelIdsPs, 1, i.getChromosome());
		PSQLutils.ps_set_param(getMatchingDelIdsPs, 2, i.getStart() - bandWidth);
		PSQLutils.ps_set_param(getMatchingDelIdsPs, 3, i.getEnd() + bandWidth + MAX_INDEL_LENGTH);
		ResultSet rs = PSQLutils.ps_get_resultset(getMatchingDelIdsPs);
		while (PSQLutils.do_next(rs)) {
			int start = PSQLutils.get_field_Integer(rs, "region_start");
			int end = PSQLutils.get_field_Integer(rs, "region_end");
			if ( (end >= i.getStart() - bandWidth) && (start <= i.getEnd() + bandWidth )) {
				results.add(PSQLutils.get_field_Integer(rs, "del_id"));
			}
		}

		return results;
	}

	public static ArrayList<Integer> getMatchingInsIds(IndelCoordinates i, int bandWidth) {
		if (getMatchingInsIdsPs== null) {
			creategetMatchingInsIdsPs();
		}
		/**
		 * First limit the search by finding those indels whose end lie in the window of 
		 * the query indel extended by MAX_INDEL_LENGTH at the end.
		 * Then from this set select those that overlap with the query indel. 
		 * This is much faster than doing a rectangle query directly.
		 */

		ArrayList <Integer> results = new ArrayList <Integer> ();
		PSQLutils.ps_set_param(getMatchingInsIdsPs, 1, i.getChromosome());
		PSQLutils.ps_set_param(getMatchingInsIdsPs, 2, i.getStart() - bandWidth);
		PSQLutils.ps_set_param(getMatchingInsIdsPs, 3, i.getEnd() + bandWidth + MAX_INDEL_LENGTH);
		ResultSet rs = PSQLutils.ps_get_resultset(getMatchingInsIdsPs);
		while (PSQLutils.do_next(rs)) {
			int start = PSQLutils.get_field_Integer(rs, "region_start");
			int end = PSQLutils.get_field_Integer(rs, "region_end");
			if ( (end >= i.getStart() - bandWidth) && (start <= i.getEnd() + bandWidth )) {
				results.add(PSQLutils.get_field_Integer(rs, "ins_id"));
			}
		}

		return results;
	}


	public static ArrayList<Integer> getMatchingDelIdsByCoordinate(IndelCoordinates i) {
		if (getMatchingDelIdsByCoordinatePs== null) {
			creategetMatchingDelIdsByCoordinatePs();
		}
		ArrayList <Integer> results = new ArrayList <Integer> ();
		/**
		 * First limit the search by finding those indels whose end lie in the window of 
		 * the query indel extended by MAX_INDEL_LENGTH at the end.
		 * Then from this set select those that overlap with the query indel. 
		 * This is much faster than doing a rectangle query directly.
		 */
		PSQLutils.ps_set_param(getMatchingDelIdsByCoordinatePs, 1, i.getChromosome());
		PSQLutils.ps_set_param(getMatchingDelIdsByCoordinatePs, 2, i.getPosition());
		PSQLutils.ps_set_param(getMatchingDelIdsByCoordinatePs, 3, i.getLength());
		ResultSet rs = PSQLutils.ps_get_resultset(getMatchingDelIdsByCoordinatePs);
		while (PSQLutils.do_next(rs)) {
			results.add(PSQLutils.get_field_Integer(rs, "del_id"));
		}

		return results;
	}

	public static ArrayList<Integer> getMatchingInsIdsByCoordinate(IndelCoordinates i) {
		if (getMatchingInsIdsByCoordinatePs== null) {
			creategetMatchingInsIdsByCoordinatePs();
		}
		ArrayList <Integer> results = new ArrayList <Integer> ();
		/**
		 * First limit the search by finding those indels whose end lie in the window of 
		 * the query indel extended by MAX_INDEL_LENGTH at the end.
		 * Then from this set select those that overlap with the query indel. 
		 * This is much faster than doing a rectangle query directly.
		 */
		PSQLutils.ps_set_param(getMatchingInsIdsByCoordinatePs, 1, i.getChromosome());
//		PSQLutils.ps_set_param(getMatchingInsIdsByCoordinatePs, 2, i.getPosition());
		PSQLutils.ps_set_param(getMatchingInsIdsByCoordinatePs, 2, i.getStart());
		PSQLutils.ps_set_param(getMatchingInsIdsByCoordinatePs, 3, i.getEnd());
		
		ResultSet rs = PSQLutils.ps_get_resultset(getMatchingInsIdsByCoordinatePs);
		while (PSQLutils.do_next(rs)) {
			results.add(PSQLutils.get_field_Integer(rs, "ins_id"));
		}

		return results;
	}


	/**
	 * 
	 * @param LB
	 * @param bandWidth
	 * @param maxNormals
	 * @param maxNormalTumorRatio
	 * @param outPath
	 */
	public static void storeCancerExclusiveIndels(Log_Buffer LB, int bandWidth, int maxNormals, float maxNormalTumorRatio, 
			String outPath){
		String [] chrList = {"1", "2", "3", "4", "5", "6", "7", "8", "9", "10", 
				"11", "12", "13", "14", "15", "16", "17", "18", "19", "20", "21", "22", "X", "Y", "M", "MT"};
		Utils.creatDirectory(outPath + "/insertions");
		Utils.creatDirectory(outPath + "/deletions");
		for (String chr:chrList) {
			String out = outPath + "/insertions/chr"+chr+".insertions_maxnormal-"+maxNormals + "_bandwidth-"+bandWidth
			+"_maxratio-"+maxNormalTumorRatio+".txt";
			LB.notice("storing insertions for chromosome " + chr);
			storeCancerExclusiveInsertionsByChromosome(LB, bandWidth, maxNormals, maxNormalTumorRatio, chr, out);
			LB.notice("storing insertions for chromosome " + chr + " done");
			LB.notice("storing deletions for chromosome " + chr);
			out = outPath + "/deletions/chr"+chr+".deletions_maxnormal-"+maxNormals + "_bandwidth-"+bandWidth+
			"_maxratio-"+maxNormalTumorRatio + ".txt";
			LB.notice("storing deletions for chromosome " + chr + " done");
			storeCancerExclusiveDeletionsByChromosome(LB, bandWidth, maxNormals, maxNormalTumorRatio, chr, out);

		}
	}

	private static ArrayList <IndelCoordinates> getDeletionsInLibraries(Log_Buffer LB, HashSet <String> libNames){
		
		HashSet <Integer> libIds = VariationDButils.getLibraryIDByName(libNames);
		String q = "";
		if (libIds.size() > MIN_LIBS_TO_USE_IN_OPT || libIds.size() == 0){
			q = "select o.del_id, o.library_id, chromosome, region_start, region_end, start_position, length from " +
				"deletions as d, obs_del as o where o.del_id = d.del_id";			
		} else {
			String idStr = "";
			for (int i:libIds){
				if (idStr.length() == 0){
					idStr = "" + i;
				} else {
					idStr += "," + i;
				}
			}
			q = "select o.del_id, o.library_id, chromosome, region_start, region_end, start_position, length from " +
				"deletions as d, obs_del as o where o.del_id = d.del_id and o.library_id in (" + idStr + ")";
		}
		ResultSet rs = psqlu.select_statement_large_query(q);
		ArrayList <IndelCoordinates> delList = new ArrayList <IndelCoordinates> ();
		while (PSQLutils.do_next(rs)){
			int libId = PSQLutils.get_field_Integer(rs, "library_id");
			if (!libIds.contains(libId)){
				continue;
			}
			int delId = PSQLutils.get_field_Integer(rs, "del_id");
			int start = PSQLutils.get_field_Integer(rs, "region_start");
			int end = PSQLutils.get_field_Integer(rs, "region_end");
			int position = PSQLutils.get_field_Integer(rs, "start_position");
			int length = PSQLutils.get_field_Integer(rs, "length");
			String chromosome = PSQLutils.get_field_String(rs, "chromosome");
			String lib = VariationDButils.getLibraryNameById(libId);
			delList.add(new IndelCoordinates(delId, IndelCoordinates.DELETION, chromosome, position, start, end, length, lib));
			if (delList.size() % 1000000 == 0){
				LB.debug("\tloaded " + delList.size() + " deletion coordinates");
			}
		}
		//compressing the deletions
		Collections.sort(delList, IndelCoordinates.SORT_BY_ID);
		ArrayList <IndelCoordinates> toRet = new ArrayList <IndelCoordinates> ();
		
		for (int i=0; i < delList.size();){
			int j = i+1;
			StringBuffer libs = new StringBuffer();
			libs.append(delList.get(i).getNote());
			while (j < delList.size() && delList.get(i).getId() == delList.get(j).getId()){
				libs.append("," + delList.get(j).getNote());
				j++;
			}
			delList.get(i).setNote(libs.toString()); //number of samples that has the indel.
			toRet.add(delList.get(i));
			i = j;
		}
		return toRet;
	}
	
	private static ArrayList <IndelCoordinates> getInsertionsInLibraries(Log_Buffer LB, HashSet <String> libNames){
		
		HashSet <Integer> libIds = VariationDButils.getLibraryIDByName(libNames);
		String q = "select o.ins_id, o.library_id, chromosome, region_start, region_end, start_position, sequence from " +
			"insertions as i, obs_ins as o where o.ins_id = i.ins_id";			

		if (libIds.size() <= MIN_LIBS_TO_USE_IN_OPT){
			String idStr = "";
			for (int i:libIds){
				if (idStr.length() == 0){
					idStr = "" + i;
				} else {
					idStr += "," + i;
				}
			}
			q += " and o.library_id in (" + idStr + ")";			
		}
		//q += " limit 1000";
		ResultSet rs = psqlu.select_statement_large_query(q);
		ArrayList <IndelCoordinates> insList = new ArrayList <IndelCoordinates> ();
		while (PSQLutils.do_next(rs)){
			int libId = PSQLutils.get_field_Integer(rs, "library_id");
			if (!libIds.contains(libId)){
				continue;
			}
			int insId = PSQLutils.get_field_Integer(rs, "ins_id");
			int start = PSQLutils.get_field_Integer(rs, "region_start");
			int end = PSQLutils.get_field_Integer(rs, "region_end");
			int position = PSQLutils.get_field_Integer(rs, "start_position");
			int length = PSQLutils.get_field_String(rs, "sequence").length();
			String chromosome = PSQLutils.get_field_String(rs, "chromosome");
			String lib = VariationDButils.getLibraryNameById(libId);
			insList.add(new IndelCoordinates(insId, IndelCoordinates.INSERTION, chromosome, position, start, end, length, lib));
			if (insList.size() % 1000000 == 0){
				LB.debug("\tloaded " + insList.size() + " insertions coordinates");
			}
		}
		//compressing the insertions
		Collections.sort(insList, IndelCoordinates.SORT_BY_ID);
		ArrayList <IndelCoordinates> toRet = new ArrayList <IndelCoordinates> ();
		
		for (int i=0; i < insList.size();){
			int j = i+1;
			StringBuffer libs = new StringBuffer();
			libs.append(insList.get(i).getNote());
			while (j < insList.size() && insList.get(i).getId() == insList.get(j).getId()){
				libs.append("," + insList.get(j).getNote());
				j++;
			}
			insList.get(i).setNote(libs.toString()); //number of samples that has the indel.
			toRet.add(insList.get(i));
			i = j;
		}
		return toRet;
	}

	/**
	 * Stores all the deletions events on chromosome chr that occur in cancer samples and less than maxNormal normal samples.
	 * @param LB
	 * @param bandWidth
	 * @param maxNormals
	 * @param maxNormalTumorRatio
	 * @param chromosome
	 * @param outFile
	 */
	public static void storeCancerExclusiveDeletions(Log_Buffer LB, HashSet <String> controlLibs, 
			HashSet <String> cancerLibs, int bandWidth, int maxNormals,
			float maxNormalTumorRatio,	String outFile){

		if (controlLibs == null){
			controlLibs = VariationDButils.getControlLibs();
		}
		//first retrieve control deletions
		ArrayList <IndelCoordinates> controlDels = getDeletionsInLibraries(LB, controlLibs);
		

		//first retrieve cancer deletions
		ArrayList <IndelCoordinates> cancerDels = getDeletionsInLibraries(LB, cancerLibs);

		Collections.sort(controlDels);
		Collections.sort(cancerDels);
		FileOut fo = new FileOut (LB, outFile, false);
		/* 
		 * #id     type    chromosome      position        start   end     length  cancer_count    normal_count    
		 * 		cancer_libs     cancer_lib_count
		 */

		fo.writeln("#\t" + IndelCoordinates.header() + "\tcancer_count\tnormal_count\tcancer_libs\tcontrol_libs" );
		int c = 0;
		int p = 0;
		for (IndelCoordinates i:cancerDels){
			if (++p % 1000 == 0){
				LB.debug("\tprocessed " + p + " deletion coordinates " + c + " somatic found");
			}
			ArrayList <Integer> overlapIds = null;
			if (bandWidth < 0){
				overlapIds = getMatchingIndels(LB, i, controlDels);
			} else {
				overlapIds = getOverlappingIndelIds(LB, i, controlDels, bandWidth);
			}
			if (overlapIds != null && overlapIds.size() > maxNormals ){
				continue;
			}
	
			Tuple <ArrayList <String>, ArrayList <String>> libs = getCancerNormalLibraries(i);
			if(libs != null && libs.get_first().size() != 0){
				//writing the indel record
				float r = (float) libs.get_second().size() / libs.get_first().size();
				//LB.debug(libs.get_second().size() +"\t"+ libs.get_first().size() +"\t" + r);
				if (r <= maxNormalTumorRatio){
					String canLibs = "";
					for (String l:libs.get_first()){
						if (canLibs.length() == 0){
							canLibs = l;
						} else {
							canLibs += "," + l;
						}
					}
					String contLibs = "";
					for (String l:libs.get_second()){
						if (contLibs .length() == 0){
							contLibs = l;
						} else {
							contLibs += "," + l;
						}
					}

					fo.writeln(i.toString() + "\t" + libs.get_first().size()+ "\t" + libs.get_second().size() + 
							"\t" + canLibs + "\t" + contLibs);
					c++;
				}
			}
		}
		LB.debug(c + " cancer deletions was written");
		fo.close();
	}

	/**
	 * Stores all the insertions events that occur in cancerLibs samples and less than maxNormal normal samples.
	 * @param LB
	 * @param bandWidth
	 * @param maxNormals
	 * @param maxNormalTumorRatio
	 * @param chromosome
	 * @param outFile
	 */
	public static void storeCancerExclusiveInsertions(Log_Buffer LB, HashSet <String> controlLibs, 
			HashSet <String> cancerLibs, int bandWidth, int maxNormals,
			float maxNormalTumorRatio,	String outFile){

		if (controlLibs == null){
			controlLibs = VariationDButils.getControlLibs();
		}
		//first retrieve control insertions
		ArrayList <IndelCoordinates> controlIns = getInsertionsInLibraries(LB, controlLibs);

		//first retrieve cancer insertions
		ArrayList <IndelCoordinates> cancerIns = getInsertionsInLibraries(LB, cancerLibs);

		Collections.sort(controlIns);
		Collections.sort(cancerIns);
		FileOut fo = new FileOut (LB, outFile, false);
		/* 
		 * #id     type    chromosome      position        start   end     length  cancer_count    normal_count    
		 * 		cancer_libs     cancer_lib_count
		 */

		fo.writeln("#\t" + IndelCoordinates.header() + "\tcancer_count\tnormal_count\tcancer_libs\tcontrol_libs" );
		int c = 0;
		int p = 0;
		for (IndelCoordinates i:cancerIns){
			if (++p % 1000 == 0){
				LB.debug("\tprocessed " + p + " insertions coordinates " + c + " somatic found");
			}
			ArrayList <Integer> overlapIds = null;
			if (bandWidth < 0){
				overlapIds = getMatchingIndels(LB, i, controlIns);
			} else {
				overlapIds = getOverlappingIndelIds(LB, i, controlIns, bandWidth);
			}
			if (overlapIds.size() > maxNormals ){
				continue;
			}
	
			Tuple <ArrayList <String>, ArrayList <String>> libs = getCancerNormalLibraries(i);
			if(libs != null && libs.get_first().size() != 0){
				//writing the indel record
				float r = (float) libs.get_second().size() / libs.get_first().size();
				//LB.debug(libs.get_second().size() +"\t"+ libs.get_first().size() +"\t" + r);
				if (r <= maxNormalTumorRatio){
					//LB.debug("\t*** passed ");
					String canLibs = "";
					for (String l:libs.get_first()){
						if (canLibs.length() == 0){
							canLibs = l;
						} else {
							canLibs += "," + l;
						}
					}
					String contLibs = "";
					for (String l:libs.get_second()){
						if (contLibs .length() == 0){
							contLibs = l;
						} else {
							contLibs += "," + l;
						}
					}

					fo.writeln(i.toString() + "\t" + libs.get_first().size()+ "\t" + libs.get_second().size() + 
							"\t" + canLibs + "\t" + contLibs);
					c++;
				}
			}
		}
		LB.debug(c + " cancer insertions was written");
		fo.close();
	}

	/**
	 * Stores all the insertion events on chromosome chr that occur in cancer samples and less than maxNormal normal samples.
	 * @param LB
	 * @param bandWidth
	 * @param maxNormals
	 * @param maxNormalTumorRatio
	 * @param chromosome
	 * @param outFile
	 */
	public static void storeCancerExclusiveInsertionsByChromosome(Log_Buffer LB, int bandWidth, int maxNormals, 
			float maxNormalTumorRatio,
			String chromosome, String outFile){

		//first retrieving all the indel coordinates.
		String q = "select ins_id, region_start, " +
		"region_end, start_position, sequence from insertions where chromosome = '" + chromosome + "'";
		//q += " limit 1000";
		ResultSet rs = psqlu.select_statement_large_query(q);
		ArrayList <IndelCoordinates> insList = new ArrayList <IndelCoordinates> ();
		while (PSQLutils.do_next(rs)){
			int insId = PSQLutils.get_field_Integer(rs, "ins_id");
			int start = PSQLutils.get_field_Integer(rs, "region_start");
			int end = PSQLutils.get_field_Integer(rs, "region_end");
			int position = PSQLutils.get_field_Integer(rs, "start_position");
			int length = PSQLutils.get_field_String(rs, "sequence").length();
			insList.add(new IndelCoordinates(insId, IndelCoordinates.INSERTION, chromosome, position, start, end, length));
			if (insList.size() % 1000000 == 0){
				LB.debug("\tloaded " + insList.size() + " insertion coordinates");
			}

		}
		LB.debug("loaded " + insList.size() + " indel coordinates");

		Collections.sort(insList);
		FileOut fo = new FileOut (LB, outFile, false);
		/* #id     type    chromosome      position        start   end     length  cancer_count    normal_count    cancer_libs   
			cancer_lib_count
		 */

		fo.writeln("#\t" + IndelCoordinates.header() + "\tcancer_count\tnormal_count\tcancer_libs\tcontrol_libs" );
		int c = 0, p = 0;

		for (IndelCoordinates i:insList){
			if (++p % 1000 == 0){
				LB.debug("\tprocessed " + p + " insertion coordinates " + c + " somatic found");
			}

			ArrayList <Integer> overlapIds = getOverlappingIndelIds(LB, i, insList, bandWidth);
			Tuple <ArrayList <String>, ArrayList <String>> libs = getCancerLibsWithInsById(overlapIds);
			if(libs != null && libs.get_first().size() != 0){
				//writing the indel record
				float r = (float) libs.get_second().size() / libs.get_first().size();
				if (libs.get_second().size()<= maxNormals && r <= maxNormalTumorRatio){
					String canLibs = "";
					for (String l:libs.get_first()){
						if (canLibs.length() == 0){
							canLibs = l;
						} else {
							canLibs += "," + l;
						}
					}
					String contLibs = "";
					for (String l:libs.get_second()){
						if (contLibs .length() == 0){
							contLibs = l;
						} else {
							contLibs += "," + l;
						}
					}

					fo.writeln(i.toString() + "\t" + libs.get_first().size()+ "\t" + libs.get_second().size() + 
							"\t" + canLibs + "\t" + contLibs);
					c++;
				}
			}
		}
		LB.debug(c + " cancer insertions was written");
		fo.close();
	}

	private static Tuple <ArrayList <String>, ArrayList <String>> getCancerLibsWithInsById (ArrayList <Integer> insIdList){
		ArrayList <String> cancerLibs = new ArrayList <String> ();
		ArrayList <String> controlLibs = new ArrayList <String> ();

		if (cancerLibIds == null) {
			setLibIds();
		}
		if (psInsCount == null) {
			createPsInsCount();
		}
		for (int insId : insIdList){
			PSQLutils.ps_set_param(psInsCount, 1, insId);
			ResultSet rs = PSQLutils.ps_get_resultset(psInsCount);
			while (PSQLutils.do_next(rs)){
				int libId = PSQLutils.get_field_Integer(rs, "library_id");
				if (cancerLibIdNameMap.containsKey(libId)) {
					cancerLibs.add(cancerLibIdNameMap.get(libId));
				} else if (controlLibIdNameMap.containsKey(libId)) {
					controlLibs.add(controlLibIdNameMap.get(libId));
				} 
			}
			PSQLutils.close_resultset(rs);
		}
		return new Tuple <ArrayList <String>, ArrayList <String>> (cancerLibs, controlLibs);
	}


	/**
	 * Stores all the deletions events on chromosome chr that occur in cancer samples and less than maxNormal normal samples.
	 * @param LB
	 * @param bandWidth
	 * @param maxNormals
	 * @param maxNormalTumorRatio
	 * @param chromosome
	 * @param outFile
	 */
	public static void storeCancerExclusiveDeletionsByChromosome(Log_Buffer LB, int bandWidth, int maxNormals,
			float maxNormalTumorRatio,
			String chromosome, String outFile){
		//first retrieving all the indel coordinates.
		String q = "select del_id, region_start, " +
		"region_end, start_position, length from deletions where chromosome = '" + chromosome + "'";
		//q += " limit 1000";
		ResultSet rs = psqlu.select_statement_large_query(q);
		ArrayList <IndelCoordinates> delList = new ArrayList <IndelCoordinates> ();
		while (PSQLutils.do_next(rs)){
			int delId = PSQLutils.get_field_Integer(rs, "del_id");
			int start = PSQLutils.get_field_Integer(rs, "region_start");
			int end = PSQLutils.get_field_Integer(rs, "region_end");
			int position = PSQLutils.get_field_Integer(rs, "start_position");
			int length = PSQLutils.get_field_Integer(rs, "length");
			delList.add(new IndelCoordinates(delId, IndelCoordinates.DELETION, chromosome, position, start, end, length));
			if (delList.size() % 1000000 == 0){
				LB.debug("\tloaded " + delList.size() + " deletion coordinates");
			}
		}
		LB.debug("loaded " + delList.size() + " deletion coordinates");

		Collections.sort(delList);
		FileOut fo = new FileOut (LB, outFile, false);
		/* 
		 * #id     type    chromosome      position        start   end     length  cancer_count    normal_count    
		 * 		cancer_libs     cancer_lib_count
		 */

		fo.writeln("#\t" + IndelCoordinates.header() + "\tcancer_count\tnormal_count\tcancer_libs\tcontrol_libs" );
		int c = 0;
		int p = 0;
		for (IndelCoordinates i:delList){
			if (++p % 1000 == 0){
				LB.debug("\tprocessed " + p + " deletion coordinates " + c + " somatic found");
			}
			ArrayList <Integer> overlapIds = getOverlappingIndelIds(LB, i, delList, bandWidth);
			Tuple <ArrayList <String>, ArrayList <String>> libs = getCancerLibsWithDelById(overlapIds);
			if(libs != null && libs.get_first().size() != 0){
				//writing the indel record
				float r = (float) libs.get_second().size() / libs.get_first().size();
				//LB.debug(libs.get_second().size() +"\t"+ libs.get_first().size() +"\t" + r);
				if (libs.get_second().size()<= maxNormals && r <= maxNormalTumorRatio){
					//LB.debug("\t*** passed ");
					String canLibs = "";
					for (String l:libs.get_first()){
						if (canLibs.length() == 0){
							canLibs = l;
						} else {
							canLibs += "," + l;
						}
					}
					String contLibs = "";
					for (String l:libs.get_second()){
						if (contLibs .length() == 0){
							contLibs = l;
						} else {
							contLibs += "," + l;
						}
					}

					fo.writeln(i.toString() + "\t" + libs.get_first().size()+ "\t" + libs.get_second().size() + 
							"\t" + canLibs + "\t" + contLibs);
					c++;
				}
			}
		}
		LB.debug(c + " cancer deletions was written");
		fo.close();
	}

	private static Tuple <ArrayList <String>, ArrayList <String>> getCancerLibsWithDelById (ArrayList <Integer> delIdList){
		ArrayList <String> cancerLibs = new ArrayList <String> ();
		ArrayList <String> controlLibs = new ArrayList <String> ();

		if (cancerLibIds == null) {
			setLibIds();
		}
		if (psDelCount == null) {
			createPsDelCount();
		}
		for (int delId : delIdList){
			PSQLutils.ps_set_param(psDelCount, 1, delId);
			ResultSet rs = PSQLutils.ps_get_resultset(psDelCount);
			while (PSQLutils.do_next(rs)){
				int libId = PSQLutils.get_field_Integer(rs, "library_id");
				if (cancerLibIdNameMap.containsKey(libId)) {
					cancerLibs.add(cancerLibIdNameMap.get(libId));
				} else if (controlLibIdNameMap.containsKey(libId)) {
					controlLibs.add(controlLibIdNameMap.get(libId));
				} 
			}
			PSQLutils.close_resultset(rs);
		}
		return new Tuple <ArrayList <String>, ArrayList <String>> (cancerLibs, controlLibs);
	}

	/**
	 * Returns the indel ids in the indelList that overlap the input indel coordinate. The indelList must be sorted.
	 * @param LB
	 * @param indel
	 * @param indelList
	 * @param window
	 * @return
	 */

	public static ArrayList <Integer> getMatchingIndels(Log_Buffer LB, IndelCoordinates indel,
			ArrayList<IndelCoordinates> indelList) {

		ArrayList <Integer> ids = new ArrayList <Integer> ();
		int top = 0; 
		int bot = indelList.size() - 1;
		
		while (top <= bot){
			int mid = (top + bot)/2;
			if (indelList.get(mid).compareToLocation(indel) == 0){
				for (int i = mid; i>=0; i--){
					if (indelList.get(i).compareToLocation(indel) != 0){
						break;
					}
					ids.add(indelList.get(i).getId());
				}
				for (int i = mid + 1; i < indelList.size(); i++){
					if (indelList.get(i).compareToLocation(indel) != 0){
						break;
					}
					ids.add(indelList.get(i).getId());
				}
				break;

			} else if (indelList.get(mid).compareToLocation(indel) < 0){
				top = mid + 1;
			} else {
				bot = mid - 1;
			}
		}
		return ids;
	}

	/**
	 * Returns the indel ids in the indelList that overlap the input indel coordinate. The indelList must be sorted.
	 * @param LB
	 * @param indel
	 * @param indelList
	 * @param window
	 * @return
	 */

	public static ArrayList <Integer> getOverlappingIndelIds(Log_Buffer LB, IndelCoordinates indel,
			ArrayList<IndelCoordinates> indelList, int window) {

		Tuple <Integer, Integer> searchRegion = new Tuple <Integer, Integer> (0, indelList.size() - 1);
		Tuple <Integer, Integer>  r2 = binarySearch(LB, indel.getChromosome(), indelList, "chromosome", searchRegion);
		Tuple <Integer, Integer>  r3 = binarySearch2D(LB, new Tuple <Integer, Integer> 
		(indel.getEnd() - WINDOW_SEARCH_CONST - window,	indel.getEnd() + window), indelList, "start", r2);
		return (linearSearch (new Tuple <Integer, Integer> (indel.getStart() - window, java.lang.Integer.MAX_VALUE),
				indelList, "end", r3));

	}

	private static Tuple <Integer, Integer> binarySearch (Log_Buffer LB, String key, ArrayList <IndelCoordinates> indelList, 
			String keyName, Tuple <Integer, Integer> region){
		int top = region.get_first();
		int bot = region.get_second();

		// ESCA-JAVA0064:
		String CHROMOSOME= "chromosome";

		if(top < 0 || bot < 0){
			return region;
		}
		boolean found = false;
		int mid = 0;
		while (top <= bot){
			mid = (top + bot)/2;
			if (keyName.equals(CHROMOSOME)){
				if (indelList.get(mid).getChromosome().equals(key)){
					found = true;
					break;
				} else if (indelList.get(mid).getChromosome().compareTo(key) > 0) { //mid > keyName
					bot = mid - 1;
				} else {
					top = mid + 1;
				}
			} else {
				LB.debug(keyName+".");
				LB.error(" 1. invalid keyName " + keyName);
				LB.die();
			}
		}

		if (!found) {
			return new Tuple <Integer, Integer> (-1, -1);
		}

		/* finding the region that have values equal to keyName
		 * first finding the upper boundary of the region */
		int saveMid = mid;
		int saveBot = bot;
		bot = saveMid;
		while (top <= bot){
			mid = (top + bot)/2;
			if(keyName.equals(CHROMOSOME)){
				if (indelList.get(mid).getChromosome().equals(key)){
					bot = mid - 1;
				} else if (indelList.get(mid).getChromosome().compareTo(key) > 0) { //mid > keyName
					bot = mid - 1;
				} else {
					top = mid + 1;
				}
			} else {
				LB.error(" 2. invalid keyName " + keyName);
				LB.die();
			}
		}

		int startRegion = -1;
		if(keyName.equals(CHROMOSOME)){
			if (indelList.get(mid).getChromosome().equals(key)){
				startRegion = mid;
			} else {
				startRegion = mid + 1;
			}
		} else {
			LB.error(" 4. invalid keyName " + keyName);
			LB.die();
		}

		//finding the lower boundary of the region	
		bot = saveBot;
		top = saveMid;
		while (top <= bot){
			mid = (top + bot)/2;
			if(keyName.equals(CHROMOSOME)) {
				if (indelList.get(mid).getChromosome().equals(key)){
					top = mid + 1;
				} else if (indelList.get(mid).getChromosome().compareTo(key) > 0) { //mid > keyName
					bot = mid - 1;
				} else {
					top = mid + 1;
				}
			} else {
				LB.error(" 3. invalid keyName " + keyName);
				LB.die();
			}
		}

		int endRegion = -1;
		if(keyName.equals(CHROMOSOME)){
			if (indelList.get(mid).getChromosome().equals(key)){
				endRegion = mid;
			} else {
				endRegion = mid - 1;
			}
		} else {
			LB.error(" 4. invalid keyName " + keyName);
			LB.die();
		}

		return new Tuple <Integer, Integer> (startRegion, endRegion);
	}


	/**
	 * @param LB
	 * @param keyValues
	 * @param indelList
	 * @param keyName
	 * @param searchRange
	 * @return
	 */
	private static Tuple<Integer, Integer> binarySearch2D(Log_Buffer LB, Tuple<Integer, Integer> keyValues, 
			ArrayList<IndelCoordinates> indelList, String keyName, 
			Tuple<Integer, Integer> searchRange){

		int top = searchRange.get_first();
		int bot = searchRange.get_second();

		if (top < 0 || bot < 0){
			return searchRange;
		}

		int mid = 0;
		int key = keyValues.get_first();
		while (top <= bot){
			mid = (top + bot)/2;
			if(keyName.equals("start")){
				if (indelList.get(mid).getStart() == key){
					bot = mid - 1;
				} else if (indelList.get(mid).getStart() > key) { //mid > keyName
					bot = mid - 1;
				} else {
					top = mid + 1;
				}
			} else if (keyName.equals("end")){
				if (indelList.get(mid).getEnd() == key){
					bot = mid - 1;
				} else if (indelList.get(mid).getEnd() > key) { //mid > keyName
					bot = mid - 1;
				} else {
					top = mid + 1;
				}
			} else {
				LB.error(" invalid keyName ");
				LB.die();
			}
		}
		int startRegion = -1;

		if(keyName.equals("start")){
			if (indelList.get(mid).getStart() >= key){
				startRegion = mid;
			} else {
				startRegion = mid + 1;
			}
		} else if(keyName.equals("end")){
			if (indelList.get(mid).getEnd() >= key){
				startRegion = mid;
			} else {
				startRegion = mid + 1;
			}
		}

		//finding the lower boundary of the region
		top = searchRange.get_first();
		bot = searchRange.get_second();
		key = keyValues.get_second();
		while (top <= bot){
			mid = (top + bot)/2;
			if(keyName.equals("start")){
				if (indelList.get(mid).getStart() == key){
					top = mid + 1;
				} else if (indelList.get(mid).getStart() > key) { //mid > keyName
					bot = mid - 1;
				} else {
					top = mid + 1;
				}
			} else if (keyName.equals("end")){
				if (indelList.get(mid).getEnd() == key){
					top = mid + 1;
				} else if (indelList.get(mid).getEnd() > key) { //mid > keyName
					bot = mid - 1;
				} else {
					top = mid + 1;
				}
			}
		}

		int endRegion = -1;
		if(keyName.equals("start")){
			if (indelList.get(mid).getStart() <= key){
				endRegion = mid;
			} else {
				endRegion = mid - 1;
			}
		} else if(keyName.equals("end")){
			if (indelList.get(mid).getEnd() <= key){
				endRegion = mid;
			} else {
				endRegion = mid - 1;
			}
		}
		return new Tuple <Integer, Integer> (startRegion, endRegion);
	}


	private static ArrayList <Integer> linearSearch(Tuple<Integer, Integer> key,
			ArrayList<IndelCoordinates> indelList, String keyName,
			Tuple<Integer, Integer> searchRange) {
		ArrayList <Integer> res = new ArrayList <Integer> ();
		if (searchRange.get_first() < 0 || searchRange.get_second() < 0 ) {
			return res;
		}

		int lower = key.get_first();
		int upper = key.get_second();
		for (int i = searchRange.get_first() ; i <= searchRange.get_second() ; i++){
			if (keyName.equals("start")) {
				int k = indelList.get(i).getStart();
				if (k <= upper && k >= lower) {
					//found a match
					res.add(indelList.get(i).getId());
				}
			}
			if (keyName.equals("end")) {
				int k = indelList.get(i).getEnd();
				if (k <= upper && k >= lower) {
					//found a match
					res.add(indelList.get(i).getId());
				}
			}
		}
		return res;
	}

	//methods added from indelsInRegion in Vancouver Package.
	private static void create_get_insertion_ps(){
		String ps = "select chromosome, start_position, sequence, region_start, region_end, zycocity " +
		"from insertions as a where a.ins_id = ? ";
		ps_get_insertion = psqlu.ps_create(ps);
	}

	public static Indel getInsertion(int ins_id) {
		if (ps_get_insertion == null) {
			create_get_insertion_ps();
		}

		PSQLutils.ps_set_param(ps_get_insertion, 1, ins_id);
		ResultSet rs3 = PSQLutils.ps_get_resultset(ps_get_insertion);

		PSQLutils.do_next(rs3);

		// ins_id | chromosome | region_start | region_end | start_position | sequence | date_stamp
		String seq = PSQLutils.get_field_String(rs3, "sequence");
		Indel i = new Indel(
				PSQLutils.get_field_String(rs3, "chromosome"),
				Integer.valueOf(PSQLutils.get_field_String(rs3, "start_position")),
				seq.length(),
				PSQLutils.get_field_Integer(rs3, "region_start"),
				PSQLutils.get_field_Integer(rs3, "region_end"),
				seq,
				"",0,0,0,'I',0d,
				ins_id, 0, PSQLutils.get_field_Integer(rs3, "zygosity"));

		PSQLutils.close_resultset(rs3);
		return i;	
	}

	@SuppressWarnings("unchecked")
	public static ArrayList<String> geTranscrOverlapingIndels(Indel i, EnsemblMaps map) {
		ArrayList<Exon> overlapExons = map.get_exons_region(i.getChromosome(), i.getRegionStart(), i.getRegionEnd());
		ArrayList<String> res = new ArrayList<String>();

		for (Exon e : overlapExons) {
			List<Transcript> tl = e.getTranscripts();
			StringBuffer sb = new StringBuffer();
			for (Transcript t : tl) {
				Location l = t.getLocation();
				sb.append(e.getGene().getDisplayName() + "\t" + t.getDisplayName() + "\t" + l.getStart() + "\t" + l.getEnd());
			}
			if (i.getRegionStart() < e.getLocation().getStart() || i.getRegionEnd() > e.getLocation().getEnd()) {
				sb.append("\tboundary\t-");
			} else {
				sb.append("\tinternal");
				if (i.getIndelType() == Indel.DELETE) {
					if (i.getIndelLength() % 3 == 0) {
						sb.append("\tin_frame");
					} else {
						sb.append("\tnot_in_frame");
					}
				}
				else {
					if (i.getIndelSeq().length() % 3 == 0) {
						sb.append("\tin_frame");
					} else {
						sb.append("\tnot_in_frame");
					}
				}
			}
			res.add(sb.toString());
		}
		return res;
	}

	private static void create_get_deletion_ps(){
		String ps = "select chromosome, start_position, length, region_start, region_end, zygosity " +
		"from deletions as a where a.del_id = ? ";
		ps_get_deletion = psqlu.ps_create(ps);
	}

	public static Indel getDeletion(int del_id) {
		if (ps_get_deletion == null) {
			create_get_deletion_ps();
		}

		PSQLutils.ps_set_param(ps_get_deletion, 1, del_id);
		ResultSet rs3 = PSQLutils.ps_get_resultset(ps_get_deletion);

		PSQLutils.do_next(rs3);

		// ins_id  | chromosome | region_start | region_end | start_position | length | date_stamp
		Indel i = new Indel(
				PSQLutils.get_field_String(rs3, "chromosome"),
				Integer.valueOf(PSQLutils.get_field_String(rs3, "start_position")),
				PSQLutils.get_field_Integer(rs3, "length"),
				PSQLutils.get_field_Integer(rs3, "region_start"),
				PSQLutils.get_field_Integer(rs3, "region_end"),
				"","",0,0,0,'D',0d,
				del_id, 0,PSQLutils.get_field_Integer(rs3, "region_end"));

		PSQLutils.close_resultset(rs3);
		return i;	
	}

	private static void createObsCovForLibIns() {
		String query = "select indel_obs, ref_obs, aligner_id " +
		"from obs_ins where ins_id =? and library_id = ?";
		getObsCovForLibIns = psqlu.ps_create(query);
	}

	private static void createObsCovForLibDel() {
		String query = "select indel_obs, ref_obs, aligner_id " +
		"from obs_del where del_id =? and library_id = ?";
		getObsCovForLibDel = psqlu.ps_create(query);
	}

	public static String[] getObsDetails(Indel i, int library_id) {
		if (getObsCovForLibIns == null) {
			createObsCovForLibIns();
		}
		if (getObsCovForLibDel == null) {
			createObsCovForLibDel();
		}
		if (AlignerInfo== null) {
			createAlignerInfo();
		}
		ArrayList<String> result = new ArrayList<String>();
		if (i.getIndelType() == 'I') {
			PSQLutils.ps_set_param(getObsCovForLibIns, 1, i.getID());
			PSQLutils.ps_set_param(getObsCovForLibIns, 2, library_id);
			ResultSet rs3 = PSQLutils.ps_get_resultset(getObsCovForLibIns);
			while (PSQLutils.do_next(rs3)) {  // indel_obs, ref_obs, aligner_id
				int indel_obs = PSQLutils.get_field_Integer(rs3, "indel_obs");
				int ref_obs = PSQLutils.get_field_Integer(rs3, "ref_obs");
				int alignerId = PSQLutils.get_field_Integer(rs3, "aligner_id");
				String s = (indel_obs + "/" + ref_obs + "\t" + AlignerInfo.get(alignerId));
				result.add(s);
			}
		} else if (i.getIndelType() == 'D') {
			PSQLutils.ps_set_param(getObsCovForLibDel, 1, i.getID());
			PSQLutils.ps_set_param(getObsCovForLibDel, 2, library_id);
			ResultSet rs3 = PSQLutils.ps_get_resultset(getObsCovForLibDel);
			while (PSQLutils.do_next(rs3)) {  // indel_obs, ref_obs, aligner_id
				int indel_obs = PSQLutils.get_field_Integer(rs3, "indel_obs");
				int ref_obs = PSQLutils.get_field_Integer(rs3, "ref_obs");
				int alignerId = PSQLutils.get_field_Integer(rs3, "aligner_id");
				String s = (indel_obs + "/" + ref_obs + "\t" + AlignerInfo.get(alignerId));
				result.add(s);
			}
		} else {
			return null;
		}



		return result.toArray(new String[result.size()]);
	}

	/**
	 * Filter exons that contain UTR that overlap with the input region.
	 * @param exons
	 * @param chromosome
	 * @param start
	 * @param end
	 * @return
	 */
	@SuppressWarnings("unchecked")
	private static ArrayList<Exon> filterUTRExons(ArrayList<Exon> exons, String chromosome, int start, int end){

		ArrayList<Exon> res = new ArrayList<Exon> ();
		if (chromosome.toLowerCase().startsWith("chr")){
			chromosome = chromosome.substring(3);
		}
		for (Exon ex : exons) {
			if (!ex.getLocation().getSeqRegionName().contentEquals(chromosome) || 
					ex.getLocation().getStart() > end || 
					ex.getLocation().getEnd() < start){
				//exon is not overlapping the region
				continue;
			}
			List<Transcript> transc = ex.getTranscripts();
			boolean overlapsUTR = false;
			for (Transcript t : transc) {
				List<Location> three_p = t.getThreePrimeUTR();
				if (three_p != null) {
					for (Location l_tp : three_p) {
						if (end >= l_tp.getStart() && start <= l_tp.getEnd()) {
							//the exon has a utr that overlaps the input region
							overlapsUTR = true;
							break;
						}
					}
				}
				List<Location> five_p = t.getFivePrimeUTR();
				if (five_p != null) {
					for (Location l_fp : five_p) {
						if (end >= l_fp.getStart() && start <= l_fp.getEnd()) {
							//the exon has a utr that overlaps the input region
							overlapsUTR = true;
							break;
						}
					}
				}
			}
			if(!overlapsUTR){
				res.add(ex);
			}
		}
		return res;
	}

	public static ArrayList<String> getExonInfoOverlapingIndels(Indel i, EnsemblMaps map) {
		ArrayList<Exon> overlapExons = map.get_exons_region(i.getChromosome(), i.getRegionStart(), i.getRegionEnd());
		ArrayList<Exon> UTRFilteredExons = filterUTRExons(overlapExons, i.getChromosome(), i.getRegionStart(), i.getRegionEnd());
		ArrayList<String> res = new ArrayList<String>();

		for (Exon e:UTRFilteredExons) {
			String str = e.getGene().getDisplayName() + "\t" + e.getAccessionID() 
			+ "\t" + e.getLocation().getStart() + "\t" + e.getLocation().getEnd();
			if (i.getRegionStart() < e.getLocation().getStart() || i.getRegionEnd() > e.getLocation().getEnd()) {
				str += "\tboundary\t-";
			} else {
				str += "\tinternal";
				if (i.getIndelType() == Indel.DELETE) {
					if (i.getIndelLength() % 3 == 0) {
						str += "\tin_frame";
					} else {
						str += "\tnot_in_frame";
					}
				}
				else {
					if (i.getIndelSeq().length() % 3 == 0) {
						str += "\tin_frame";
					} else {
						str += "\tnot_in_frame";
					}
				}
			}
			res.add("\t"+str);
		}
		return res;
	}

	public static ArrayList<String> annotationIndels(ArrayList<Indel> indelList,
			EnsemblMaps map, boolean codingOnly){
		ArrayList<String> results  = new ArrayList<String>();
		if (AlignerInfo == null) {
			createAlignerInfo();
		}		

		for (Indel i : indelList) {  // ESCA-JAVA0049:
			ArrayList <String> annot = getExonInfoOverlapingIndels(i, map);
			if (annot.size() == 0 && codingOnly) {
				continue;
			}
			String dbsnpString = null;
			if (i.getIndelType() == Indel.DELETE){
				ArrayList<String> dbsnpId = getDeletionDbsnpByCoord(i);
				if (dbsnpId != null) {
					for (String id : dbsnpId) {
						if (dbsnpString == null) {
							dbsnpString = id;
						} else {
							dbsnpString += "," + id;
						}
					}
				}
			} else {
				ArrayList<String> dbsnpId= getInsertionDbsnpByCoord(i);
				if (dbsnpId != null) {
					for (String id : dbsnpId) {
						if (dbsnpString == null){
							dbsnpString = id;
						} else {
							dbsnpString += "," + id;
						}
					}
				}
			}

			if (dbsnpString == null) {
				dbsnpString = "-";
			}

			Tuple <ArrayList <String>, ArrayList <String>> samplesWithIndel = getCancerNormalLibrariesWithIndel(new IndelCoordinates(-1, i.getIndelType(), 
		//			i.getChromosome(), i.getIndelStart(), i.getIndelStart(), i.getIndelStart() + i.getIndelLength() - 1, i.getIndelLength()));
					i.getChromosome(), i.getIndelStart(), i.getRegionStart(), i.getRegionEnd(), i.getIndelLength()));
			i.setCancerCount(samplesWithIndel.get_first().size());
			i.setNormalCount(samplesWithIndel.get_second().size());
			StringBuffer bf = new StringBuffer();
			for (String l:samplesWithIndel.get_first()){
				if (bf.length() == 0){
					bf.append(l);
				} else {
					bf.append("," + l);
				}
			}
			String cancerLibs = bf.toString();
			bf = new StringBuffer();
			for (String l:samplesWithIndel.get_second()){
				if (bf.length() == 0){
					bf.append(l);
				} else {
					bf.append("," + l);
				}
			}
			String normalLibs = bf.toString();
			results.add(i.toString() + "\t" + cancerLibs + "\t" + normalLibs + "\t" + dbsnpString + "\t" + AlignerInfo.get(i.getAlignerId()));	
			results.addAll(annot);		
		}
		return results;
	}

	private static void loadAnnotatedIndels (String dbsnpVer) {

		if (annotIndels != null){
			return;
		}
		String xlatIds = "";
		if (dbsnpVer != null){
			for (String d:dbsnpVer.split(",")){
				String q0 = "select xlat_id from annotation_xlat where field_name = 'dbsnp" + d + "'";
				ResultSet rsq0 = psqlu.select_statement(q0);
				if (PSQLutils.do_next(rsq0)){
					if (xlatIds.length() == 0){
						xlatIds = ""+PSQLutils.get_field_Integer(rsq0, "xlat_id");	
					} else {
						xlatIds += ","+PSQLutils.get_field_Integer(rsq0, "xlat_id");
					}
				}
			}
		}

		String q1 = null;

		if (xlatIds.length() != 0){
			q1 = "SELECT i.ins_id, i.chromosome, i.region_start, i.region_end, a.notes " +
			"FROM annotation_insertions as a , insertions as i where a.xlat_id in (" + 
			xlatIds + ") AND a.ins_id = i.ins_id";
		} else {
			q1 = "SELECT i.ins_id, i.chromosome, i.region_start, i.region_end, a.notes " +
			"FROM annotation_insertions as a , insertions as i where a.ins_id = i.ins_id";

		}

		ResultSet rsq1 = psqlu.select_statement(q1);


		annotIndels = new ArrayList <IndelCoordinates> ();
		while(PSQLutils.do_next(rsq1)){
			int id = PSQLutils.get_field_Integer(rsq1, "ins_id");
			String chr = PSQLutils.get_field_String(rsq1, "chromosome");
			int start = PSQLutils.get_field_Integer(rsq1, "region_start");
			int end = PSQLutils.get_field_Integer(rsq1, "region_end");
			String notes = PSQLutils.get_field_String(rsq1, "notes");
			annotIndels.add(new IndelCoordinates (id, IndelCoordinates.INSERTION, chr, start, end, notes));
		}

		PSQLutils.close_resultset(rsq1);

		if (xlatIds.length() != 0){
			q1 = "SELECT i.del_id, i.chromosome, i.region_start, i.region_end, a.notes " +
			"FROM annotation_deletions as a , deletions as i where a.xlat_id in (" + 
			xlatIds + ") AND a.del_id = i.del_id";
		} else {
			q1 = "SELECT i.del_id, i.chromosome, i.region_start, i.region_end, a.notes " +
			"FROM annotation_deletions as a , deletions as i where a.del_id = i.del_id";
		}

		rsq1 = psqlu.select_statement(q1);


		while(PSQLutils.do_next(rsq1)){
			int id = PSQLutils.get_field_Integer(rsq1, "del_id");
			String chr = PSQLutils.get_field_String(rsq1, "chromosome");
			int start = PSQLutils.get_field_Integer(rsq1, "region_start");
			int end = PSQLutils.get_field_Integer(rsq1, "region_end");
			String notes = PSQLutils.get_field_String(rsq1, "notes");
			annotIndels.add(new IndelCoordinates (id, IndelCoordinates.DELETION, chr, start, end, notes));
		}

		PSQLutils.close_resultset(rsq1);
		Collections.sort(annotIndels);

	}

	/**
	 * Returns the dbsnp records that overlaps the given indel 
	 * @param i
	 * @param dbsnpVer
	 * @param window
	 * @return
	 */
	private static ArrayList <String> getDbsnpConcordance(Indel i, String dbsnpVer, int window) {
		loadAnnotatedIndels(dbsnpVer);
		return Concordance.existingIndels(new IndelCoordinates(i.getID(), i.getIndelType(), 
				i.getChromosome(), i.getRegionStart(), i.getRegionEnd()), annotIndels, window);
	}

	/**
	 * annotates indel against various dbsnp versions 
	 * @param indelList
	 * @param map
	 * @param codingOnly
	 * @param dbsnpVer
	 * @param window
	 * @return
	 */
	public static ArrayList<String> annotationIndels(ArrayList<Indel> indelList,
			EnsemblMaps map, boolean codingOnly, String dbsnpVer, int window){

		ArrayList<String> results  = new ArrayList<String>();
		if (AlignerInfo == null) {
			createAlignerInfo();
		}		

		for (Indel i : indelList) {  // ESCA-JAVA0049:
			ArrayList <String> annot = getExonInfoOverlapingIndels(i, map);
			if (annot.size() == 0 && codingOnly) {
				continue;
			}
			ArrayList <String> dbsnpnotes= getDbsnpConcordance(i, dbsnpVer, window);
			String dbsnpString = "";
			if (dbsnpnotes != null){
				for (String d:dbsnpnotes){
					if (dbsnpString.length() == 0){
						dbsnpString = d;
					} else {
						dbsnpString += "," + d;
					}
				}
			}
			if (dbsnpString.length() == 0) {
				dbsnpString = "-";
			}
			results.add(i.toString() + "\t" + dbsnpString + "\t" + AlignerInfo.get(i.getAlignerId()));	
			results.addAll(annot);		
		}
		return results;
	}

	public static Tuple<ArrayList <String>, ArrayList <String>> getCancerNormalLibraries(IndelCoordinates i, int bandWidth) {
		if (i.getType() == Indel.INSERT) {
			return IndelsInRegion.getInsCancerNormalLibraries(i, bandWidth);
		} else if (i.getType() == Indel.DELETE) {
			return IndelsInRegion.getDelCancerNormalLibraries(i, bandWidth);
		} else {
			return new Tuple< ArrayList <String>, ArrayList <String> > (new ArrayList <String>(), 
					new ArrayList <String>());
		}
	}

	public static Tuple<ArrayList <String>, ArrayList <String>> getCancerNormalLibrariesWithIndel(IndelCoordinates i) {
		if (i.getType() == Indel.INSERT) {
			return IndelsInRegion.getInsCancerNormalLibrariesByCoordinate(i);
		} else if (i.getType() == Indel.DELETE) {
			return IndelsInRegion.getDelCancerNormalLibrariesByCoordinate(i);
		} else {
			return new Tuple< ArrayList <String>, ArrayList <String> > (new ArrayList <String>(), 
					new ArrayList <String>());
		}
	}

	// ESCA-JAVA0138: ignore too many parameters warning
	public static Tuple<ArrayList <String>, ArrayList <String>> getCancerNormalLibraries(char type, String chr, 
			int start, int end, int bandWidth) {
		IndelCoordinates i = new IndelCoordinates(-1, type, chr, start, end);
		return getCancerNormalLibraries(i, bandWidth);
	}

	/**
	 * Returns a list of indels that exists in a given region. 
	 * For each indel it alse returns the cancer and normal libraries that it exists in.
	 * The bandwidth parameter is for computing the normal and cancer count values;
	 * 
	 * @param LB
	 * @param chr
	 * @param start
	 * @param end
	 * @param bandWidth
	 * @param minObs
	 * @return
	 */
	public static ArrayList <Tuple <Indel, Tuple <ArrayList <String>, ArrayList <String >>> > 
	getIndelsInRegion(Log_Buffer LB, String chr, int start, int end, int bandWidth, int minObs){

		LB.debug("processing insertions in region");
		String q = "SELECT i.ins_id, i.region_start, i.region_end, i.start_position, " +
		"i.sequence, o.indel_obs, o.ref_obs, o.zygosity, l.name " +
		"FROM insertions as i, obs_ins as o, library as l where o.ins_id = i.ins_id AND chromosome = '" 
		+ chr + "' "+
		" AND i.region_start <= " + end + " AND i.region_end >= " + start + 
		" AND l.library_id = o.library_id AND o.indel_obs >=" + minObs;
		ResultSet rs = psqlu.select_statement_large_query(q);
		ArrayList <Tuple <Indel, Tuple <ArrayList <String>, ArrayList <String >>> > res = 
			new ArrayList <Tuple <Indel, Tuple <ArrayList <String>, ArrayList <String >>> >();
		while (PSQLutils.do_next(rs)){
			int St = PSQLutils.get_field_Integer(rs, "region_start");
			int En = PSQLutils.get_field_Integer(rs, "region_end");
			int position = PSQLutils.get_field_Integer(rs, "start_position");
			String sequence = PSQLutils.get_field_String(rs, "sequence");
			int altObs = PSQLutils.get_field_Integer(rs, "indel_obs");
			int refObs = PSQLutils.get_field_Integer(rs, "ref_obs");
			String libName = PSQLutils.get_field_String(rs, "name");
			int zygosity = PSQLutils.get_field_Integer(rs, "zygosity");
			int id = PSQLutils.get_field_Integer(rs, "ins_id");

			Indel i = new Indel (chr, position, sequence.length(), St, En, sequence, 
					libName, altObs + refObs, refObs, altObs, Indel.INSERT, -1, id, -1, zygosity);

			Tuple <ArrayList <String>, ArrayList <String> > cnLibs = getCancerNormalLibraries(Indel.INSERT, 
					chr, St, En, bandWidth);
			i.setCancerCount(cnLibs.get_first().size());
			i.setNormalCount(cnLibs.get_second().size());
			res.add(new Tuple <Indel, Tuple <ArrayList <String>, ArrayList <String >>> (i, cnLibs));
		}
		PSQLutils.close_resultset(rs);
		LB.debug(res.size() + " insertions were retrieved");
		q = "SELECT d.del_id, d.region_start, d.region_end, d.start_position, d.length, " +
		"o.indel_obs, o.ref_obs, o.zygosity, l.name " +
		"FROM deletions as d, obs_del as o, library as l where o.del_id = d.del_id AND chromosome = '" 
		+ chr + "' "+
		" AND d.region_start <= " + end + " AND d.region_end >= " + start + 
		" AND l.library_id = o.library_id AND o.indel_obs >=" + minObs;

		rs = psqlu.select_statement_large_query(q);

		while (PSQLutils.do_next(rs)){
			int St = PSQLutils.get_field_Integer(rs, "region_start");
			int En = PSQLutils.get_field_Integer(rs, "region_end");
			int position = PSQLutils.get_field_Integer(rs, "start_position");
			int length = PSQLutils.get_field_Integer(rs, "length");
			int altObs = PSQLutils.get_field_Integer(rs, "indel_obs");
			int refObs = PSQLutils.get_field_Integer(rs, "ref_obs");
			String libName = PSQLutils.get_field_String(rs, "name");
			int zygosity = PSQLutils.get_field_Integer(rs, "zygosity");
			int id = PSQLutils.get_field_Integer(rs, "del_id");
			Indel i = new Indel (chr, position, length, St, En, "", 
					libName, altObs + refObs, refObs, altObs, Indel.DELETE, -1, id, -1, zygosity);

			Tuple <ArrayList <String>, ArrayList <String> > cnLibs = getCancerNormalLibraries(Indel.INSERT, 
					chr, St, En, bandWidth);
			i.setCancerCount(cnLibs.get_first().size());
			i.setNormalCount(cnLibs.get_second().size());
			res.add(new Tuple <Indel, Tuple <ArrayList <String>, ArrayList <String >>> (i, cnLibs));
		}
		PSQLutils.close_resultset(rs);
		LB.debug(res.size() + " indels were retrieved");
		return res;
	}

	public static ArrayList<String> getDbsnpId(Log_Buffer LB, char type, int id){
		if (type == IndelCoordinates.DELETION){
			return getDeletionDbsnpId(id);
		} else if (type == IndelCoordinates.INSERTION){
			return getInsertionDbsnpId(id);
		} else {
			LB.error("the indel type is unknown:" + type);
			LB.die();
		}
		return null;
	}


	/**
	 * returns the concordance of a list of indels to the dbsnp annotations in the database;
	 * for each indel it returns a comma separated list of annotations (eg. dsnp129:rsxxx,dbsnp130:rsxxx)
	 * 
	 * @param LB
	 * @param indelList
	 * @return
	 */
	public static ArrayList <String> getDbsnpAnnotations(Log_Buffer LB, ArrayList <Indel> indelList) {
		ArrayList <String> res = new ArrayList <String> ();
		for (Indel i:indelList){
			String ids = "";
			ArrayList <String> dbsnpIds = getDbsnpId(LB, i.getIndelType(), i.getID());
			if (dbsnpIds != null){
				for (String s:dbsnpIds){
					if (ids.length() == 0){
						ids = s;
					} else {
						ids += "," + s;
					}
				}
			}
			res.add(ids);
		}
		return res;
	}

	/**
	 * Returns the region annotation for a list of indels. 
	 * For each indels if it is in a non-coding region it simply records "non-coding"
	 * and if the indel is in a coding region then it would return the comma separated list of exon display ids.  
	 * @param indelList
	 * @param map
	 * @return
	 */
	public static ArrayList<String> getAnnotationIndels(
			ArrayList<Indel> indelList, EnsemblMaps map) {
		ArrayList<String> results  = new ArrayList<String>();

		for (Indel i : indelList) {
			ArrayList<Exon> ovlp = map.get_exons_region(i.getChromosome(), i.getRegionStart(), i.getRegionEnd());
			if (ovlp.isEmpty()) {
				results.add("non-coding");
			} else {
				HashSet<String> hs = new HashSet<String>();
				for (Exon e : ovlp) {
					if (!hs.contains(e.getGene().getDisplayName())) {
						hs.add(e.getGene().getDisplayName());
					}
				}
				StringBuffer sb = new StringBuffer();
				for (String h : hs) {
					if (sb.length() == 0){
						sb.append(h);
					} else {
						sb.append("," + h);
					}
				}
				results.add(sb.toString());	
			}
		}
		return results;
	}


	private static Tuple<ArrayList <String>, ArrayList <String>> getInsLibrariesByInsId(int ins_id) {
		if (cancerLibIds == null || controlLibIds == null) {
			setLibIds();
		}
		if (psInsCount == null) {
			createPsInsCount();
		}
		ArrayList <String> cancer = new ArrayList <String> ();
		ArrayList <String> normal = new ArrayList <String> ();

		PSQLutils.ps_set_param(psInsCount, 1, ins_id);
		ResultSet rs = PSQLutils.ps_get_resultset(psInsCount);
		while (PSQLutils.do_next(rs)){
			int libId = PSQLutils.get_field_Integer(rs, "library_id");
			if (cancerLibIds.contains(libId)) {
				cancer.add(LibIdNameMap.get(libId));
			} else {
				normal.add(LibIdNameMap.get(libId));
			}
		}
		PSQLutils.close_resultset(rs);

		return new Tuple<ArrayList <String>, ArrayList <String>> (cancer, normal);
	}

	private static Tuple<ArrayList <String>, ArrayList <String>> getDelLibrariesByDelId(int del_id) {
		if (cancerLibIds == null || controlLibIds == null) {
			setLibIds();
		}
		if (psDelCount == null) {
			createPsDelCount();
		}
		ArrayList <String> cancer = new ArrayList <String> ();
		ArrayList <String> normal = new ArrayList <String> ();

		PSQLutils.ps_set_param(psDelCount, 1, del_id);
		ResultSet rs = PSQLutils.ps_get_resultset(psDelCount);
		while (PSQLutils.do_next(rs)){
			int libId = PSQLutils.get_field_Integer(rs, "library_id");
			if (cancerLibIds.contains(libId)) {
				cancer.add(LibIdNameMap.get(libId));
			} else {
				normal.add(LibIdNameMap.get(libId));
			}
		}
		PSQLutils.close_resultset(rs);

		return new Tuple<ArrayList <String>, ArrayList <String>> (cancer, normal);
	}


	public static Tuple<ArrayList <String>, ArrayList <String>> getInsCancerNormalLibraries(IndelCoordinates i, int bandWidth) {
		ArrayList <Integer> ids = getMatchingInsIds(i, bandWidth);
		Tuple<ArrayList <String>, ArrayList <String>> res = 
			new Tuple<ArrayList <String>, ArrayList <String>> (new ArrayList <String> (),
					new ArrayList <String> ()); 
		for (int id:ids) {
			Tuple<ArrayList <String>, ArrayList <String>> nc = IndelsInRegion.getInsLibrariesByInsId(id);
			res.get_first().addAll(nc.get_first());
			res.get_second().addAll(nc.get_second());
		}
		return res;
	}
	
	public static Tuple<ArrayList <String>, ArrayList <String>> getInsCancerNormalLibraries(IndelCoordinates i) {
		if (psGetCancerNormalLibsWithIns == null){
			createpsGetCancerNormalLibsWithIns(); 
		}
		PSQLutils.ps_set_param(psGetCancerNormalLibsWithIns, 1, i.getChromosome());
		PSQLutils.ps_set_param(psGetCancerNormalLibsWithIns, 2, i.getPosition());
		ResultSet rs = PSQLutils.ps_get_resultset(psGetCancerNormalLibsWithIns);
		ArrayList <String> cancerLibs = new ArrayList <String> ();
		ArrayList <String> controlLibs = new ArrayList <String> ();
		
		while (PSQLutils.do_next(rs)){
			int libId = PSQLutils.get_field_Integer(rs, "library_id");
			String libName = VariationDButils.getLibraryNameById(libId);
			try {
				if (VariationDButils.isCancerLibrary(libName)){
					cancerLibs.add(libName);
				} else {
					controlLibs.add(libName);
				}
			} catch (Exception e) {
			}
		}
		PSQLutils.close_resultset(rs);
		return new Tuple<ArrayList <String>, ArrayList <String>> (cancerLibs, controlLibs);
	}


	public static Tuple<ArrayList <String>, ArrayList <String>> getCancerNormalLibraries(IndelCoordinates i) {
		if (i.getType() == Indel.DELETE){
			return getDelCancerNormalLibraries(i); 
		} else if (i.getType() == Indel.INSERT){
			return getInsCancerNormalLibraries(i);
		} else {
			return null;
		}
		
	}
	public static Tuple<ArrayList <String>, ArrayList <String>> getDelCancerNormalLibraries(IndelCoordinates i) {
		if (psGetCancerNormalLibsWithDel== null){
			createpsGetCancerNormalLibsWithDel(); 
		}
		PSQLutils.ps_set_param(psGetCancerNormalLibsWithDel, 1, i.getChromosome());
		PSQLutils.ps_set_param(psGetCancerNormalLibsWithDel, 2, i.getPosition());
		PSQLutils.ps_set_param(psGetCancerNormalLibsWithDel, 3, i.getLength());
		ResultSet rs = PSQLutils.ps_get_resultset(psGetCancerNormalLibsWithDel);
		ArrayList <String> cancerLibs = new ArrayList <String> ();
		ArrayList <String> controlLibs = new ArrayList <String> ();
		
		while (PSQLutils.do_next(rs)){
			int libId = PSQLutils.get_field_Integer(rs, "library_id");
			String libName = VariationDButils.getLibraryNameById(libId);
			try {
				if (VariationDButils.isCancerLibrary(libName)){
					cancerLibs.add(libName);
				} else {
					controlLibs.add(libName);
				}
			} catch (Exception e) {
			}
		}
		PSQLutils.close_resultset(rs);
		return new Tuple<ArrayList <String>, ArrayList <String>> (cancerLibs, controlLibs);
	}



	public static Tuple<ArrayList <String>, ArrayList <String>> getDelCancerNormalLibraries(IndelCoordinates i, int bandWidth) {
		ArrayList <Integer> ids = getMatchingDelIds(i, bandWidth);
		Tuple<ArrayList <String>, ArrayList <String>> res = 
			new Tuple<ArrayList <String>, ArrayList <String>> (new ArrayList <String> (),
					new ArrayList <String> ()); 
		for (int id:ids) {
			Tuple<ArrayList <String>, ArrayList <String>> nc = IndelsInRegion.getDelLibrariesByDelId(id);
			res.get_first().addAll(nc.get_first());
			res.get_second().addAll(nc.get_second());
		}
		return res;
	}

	public static Tuple<ArrayList <String>, ArrayList <String>> getInsCancerNormalLibrariesByCoordinate(IndelCoordinates i) {
		Tuple<ArrayList <String>, ArrayList <String>> res = 
			new Tuple<ArrayList <String>, ArrayList <String>> (new ArrayList <String> (),
					new ArrayList <String> ()); 
		for (int id:getMatchingInsIdsByCoordinate(i)) {
			Tuple<ArrayList <String>, ArrayList <String>> nc = IndelsInRegion.getInsLibrariesByInsId(id);
			res.get_first().addAll(nc.get_first());
			res.get_second().addAll(nc.get_second());
		}
		return res;
	}

	public static Tuple<ArrayList <String>, ArrayList <String>> getDelCancerNormalLibrariesByCoordinate(IndelCoordinates i) {
		Tuple<ArrayList <String>, ArrayList <String>> res = 
			new Tuple<ArrayList <String>, ArrayList <String>> (new ArrayList <String> (),
					new ArrayList <String> ()); 
		for (int id:getMatchingDelIdsByCoordinate(i)) {
			Tuple<ArrayList <String>, ArrayList <String>> nc = IndelsInRegion.getDelLibrariesByDelId(id);
			res.get_first().addAll(nc.get_first());
			res.get_second().addAll(nc.get_second());
		}
		return res;
	}


}
